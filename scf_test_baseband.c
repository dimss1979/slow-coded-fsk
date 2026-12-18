#include <stdio.h>
#include <stdint.h>
#include <inttypes.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>
#include <complex.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <time.h>
#include <assert.h>
#include <stdbool.h>
#include <errno.h>
#include <getopt.h>
#include <limits.h>

#include "scf.h"
#include "scf_channel.h"

#define MSG_RAW_LEN 108 /* bytes */
#define MSG_FEC_LEN 130 /* bytes */
#define START_OFFSET 20 /* symbols */
#define CARRIER_FREQ 1900.0f /* Hz (informational; baseband has no carrier) */

#define PKT_LEN (SCF_SYNC_LEN + SCF_FEC_LEN * MSG_FEC_LEN) /* symbols */
#define RX_SYMBOLS (START_OFFSET + PKT_LEN + START_OFFSET)

#define DEFAULT_TRIALS 100
#define DEFAULT_AWGN_SIGMA 7.65f
#define DEFAULT_PROFILE_NAME "moderate"
#define DEFAULT_CW_FREQ_HZ 0.0f
#define DEFAULT_CI_DB 0.0

typedef enum {
    TEST_MODE_AWGN,
    TEST_MODE_CW,
    TEST_MODE_WATTERSON,
} test_mode;

typedef struct {
    test_mode mode;
    const scf_channel_profile *profile;
    double snr_db; /* INFINITY disables AWGN */
    double ci_db;  /* INFINITY disables CW */
    float cw_freq_hz;
    unsigned int trials;
    uint64_t seed;
    bool seed_set;
    bool quiet;
    const char *output_path;
} test_config;

static scf_packet_type test_packet_types[] = {
    {8, 16},
    {10, 20},
    {68, 100},
    {108, 130},
};

static gsl_rng *rng;

static uint8_t tx_message[MSG_RAW_LEN];
static complex float *tx_signal;
static complex float *noise;
static complex float *rx_signal;

static int wrong_len = 0;
static int wrong_msg = 0;

static uint64_t get_msec(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_REALTIME, &ts);

    return ts.tv_sec * 1000 + ts.tv_nsec / 1000000;
}

static void generate_message(uint8_t *msg)
{
    for (size_t i = 0; i < MSG_RAW_LEN; i++) {
        msg[i] = gsl_rng_get(rng);
    }
}

static void add_signal(complex float *out, complex float *in1, complex float *in2, size_t len)
{
    for (size_t i = 0; i < len; i++) {
        out[i] = in1[i] + in2[i];
    }
}

static float measure_power(complex float *signal, size_t len)
{
    double energy = 0.0f;

    for (size_t i = 0; i < len; i++) {
        energy += crealf(signal[i]) * crealf(signal[i]) + cimagf(signal[i]) * cimagf(signal[i]);
    }

    return energy / (double) len;
}

static bool write_u16le(FILE *f, uint16_t value)
{
    unsigned char bytes[2] = {
        (unsigned char)(value & 0xff),
        (unsigned char)((value >> 8) & 0xff),
    };

    return fwrite(bytes, 1, sizeof(bytes), f) == sizeof(bytes);
}

static bool write_u32le(FILE *f, uint32_t value)
{
    unsigned char bytes[4] = {
        (unsigned char)(value & 0xff),
        (unsigned char)((value >> 8) & 0xff),
        (unsigned char)((value >> 16) & 0xff),
        (unsigned char)((value >> 24) & 0xff),
    };

    return fwrite(bytes, 1, sizeof(bytes), f) == sizeof(bytes);
}

/* Upconvert the received complex baseband signal to a real 48 ksps signal
 * and write it as normalized mono 16-bit PCM WAV. */
static bool write_received_wav(const char *path, const complex float *bb,
                               size_t bb_len)
{
    size_t sample_count;
    float *audio;
    float peak = 0.0f;
    float scale;
    FILE *f;
    uint32_t data_size;
    bool ok = true;

    if (!path || !bb || bb_len == 0 || bb_len % SCF_BB_SYM_LEN != 0)
        return false;

    if (bb_len > SIZE_MAX / SCF_DEC_RATIO) {
        fprintf(stderr, "Received signal too long to upconvert\n");
        return false;
    }
    sample_count = bb_len * SCF_DEC_RATIO;
    if (sample_count > (UINT32_MAX - 36u) / 2u) {
        fprintf(stderr, "Received signal too long for WAV file\n");
        return false;
    }

    audio = malloc(sample_count * sizeof(audio[0]));
    if (!audio) {
        perror("Audio buffer allocation");
        return false;
    }

    scf_passband_tx_init(CARRIER_FREQ);
    for (size_t i = 0, pos = 0; i < bb_len; i += SCF_BB_SYM_LEN, pos += SCF_SYM_LEN)
        scf_passband_upconvert(&audio[pos], &bb[i]);

    for (size_t i = 0; i < sample_count; i++) {
        float value = fabsf(audio[i]);

        if (value > peak)
            peak = value;
    }
    scale = peak > 0.0f ? 0.98f / peak : 0.0f;

    f = fopen(path, "wb");
    if (!f) {
        perror(path);
        free(audio);
        return false;
    }

    data_size = (uint32_t)(sample_count * 2u);
    ok = ok && fwrite("RIFF", 1, 4, f) == 4;
    ok = ok && write_u32le(f, 36u + data_size);
    ok = ok && fwrite("WAVE", 1, 4, f) == 4;
    ok = ok && fwrite("fmt ", 1, 4, f) == 4;
    ok = ok && write_u32le(f, 16u);
    ok = ok && write_u16le(f, 1u); /* PCM */
    ok = ok && write_u16le(f, 1u); /* mono */
    ok = ok && write_u32le(f, (uint32_t)SCF_SRATE);
    ok = ok && write_u32le(f, (uint32_t)(SCF_SRATE * 2));
    ok = ok && write_u16le(f, 2u); /* block align */
    ok = ok && write_u16le(f, 16u);
    ok = ok && fwrite("data", 1, 4, f) == 4;
    ok = ok && write_u32le(f, data_size);

    for (size_t i = 0; ok && i < sample_count; i++) {
        float value = audio[i] * scale;
        int16_t sample;

        if (value > 1.0f)
            value = 1.0f;
        else if (value < -1.0f)
            value = -1.0f;
        sample = (int16_t)lrintf(value * 32767.0f);
        ok = write_u16le(f, (uint16_t)sample);
    }

    if (ok && ferror(f))
        ok = false;
    if (fclose(f) != 0)
        ok = false;
    free(audio);

    if (!ok)
        fprintf(stderr, "Failed to write received signal to '%s'\n", path);
    return ok;
}

static bool parse_mode(const char *arg, test_mode *mode)
{
    if (strcmp(arg, "awgn") == 0) {
        *mode = TEST_MODE_AWGN;
        return true;
    }
    if (strcmp(arg, "cw") == 0) {
        *mode = TEST_MODE_CW;
        return true;
    }
    if (strcmp(arg, "watterson") == 0) {
        *mode = TEST_MODE_WATTERSON;
        return true;
    }

    return false;
}

static bool parse_level_db(const char *arg, double *out)
{
    char *end;
    double val;

    if (strcmp(arg, "inf") == 0 || strcmp(arg, "none") == 0 ||
        strcmp(arg, "off") == 0) {
        *out = INFINITY;
        return true;
    }

    errno = 0;
    val = strtod(arg, &end);
    if (end == arg || *end != '\0' || errno == ERANGE || !isfinite(val))
        return false;
    if (val < -300.0 || val > 300.0)
        return false;

    *out = val;
    return true;
}

static bool run_test(const test_config *cfg, scf_channel_state *channel)
{
    size_t tx_len = RX_SYMBOLS * SCF_BB_SYM_LEN;
    memset(tx_signal, 0, tx_len * sizeof(tx_signal[0]));
    memset(noise, 0, tx_len * sizeof(noise[0]));

    {
        uint64_t s = gsl_rng_get(rng);
        uint8_t seedbuf[8];
        static bool packet_types_printed = false;
        for (int i = 0; i < 8; i++)
            seedbuf[i] = (uint8_t)(s >> (56 - 8 * i));
        bool init_ok = scf_packet_init(seedbuf, sizeof(seedbuf), test_packet_types,
                                      sizeof(test_packet_types) / sizeof(test_packet_types[0]));
        assert(init_ok);

        if (!packet_types_printed && !cfg->quiet) {
            for (size_t i = 0; i < sizeof(test_packet_types) / sizeof(test_packet_types[0]); i++) {
                printf("Packet type %zu: user_len=%d, fec_len=%d, duration=%d ms\n",
                       i, test_packet_types[i].user_len,
                       test_packet_types[i].fec_len,
                       test_packet_types[i].duration_ms);
            }
            packet_types_printed = true;
        }
    }

    /* TX */
    size_t tx_rand_delay = gsl_rng_uniform_int(rng, SCF_BB_SYM_LEN) + START_OFFSET * SCF_BB_SYM_LEN;
    float tx_rand_freq_offset = (gsl_rng_uniform(rng) - 0.5f) * 2.0f * 200.0f;

    scf_baseband_tx_init();
    generate_message(tx_message);
    bool tx_started = scf_tx_start(tx_message, MSG_RAW_LEN);
    assert(tx_started);

    size_t signal_i = tx_rand_delay;
    for (size_t i = 0; i < PKT_LEN; i++) {
        bool tx_ok = scf_baseband_tx(&tx_signal[signal_i]);
        assert(tx_ok);
        signal_i += SCF_BB_SYM_LEN;
    }
    {
        complex float tmp[SCF_BB_SYM_LEN];
        bool tx_ok = scf_baseband_tx(tmp);
        assert(!tx_ok);
    }

    /* Apply CFO as complex phase rotation at baseband sample rate. */
    float cfo_phase = 0.0f;
    for (size_t i = 0; i < tx_len; i++) {
        tx_signal[i] *= cexpf(I * cfo_phase);
        cfo_phase += 2.0f * M_PI * tx_rand_freq_offset * (1.0f / (float) SCF_BB_SRATE);
        if (cfo_phase > 2.0f * M_PI)
            cfo_phase -= 2.0f * M_PI;
        if (cfo_phase < -2.0f * M_PI)
            cfo_phase += 2.0f * M_PI;
    }

    float signal_power = measure_power(&tx_signal[tx_rand_delay], PKT_LEN * SCF_BB_SYM_LEN);

    /* Channel impairments. Levels are specified in dB relative to the
     * measured transmitted packet power. */
    float sigma = 0.0f;
    if (isfinite(cfg->snr_db)) {
        double noise_factor = pow(10.0, cfg->snr_db / 10.0);
        sigma = (float)sqrt((double)signal_power / (2.0 * noise_factor));
    }
    if (sigma > 0.0f)
        scf_channel_add_awgn(noise, tx_len, sigma, rng);

    float awgn_power = 0.0f;
    if (sigma > 0.0f)
        awgn_power = measure_power(&noise[tx_rand_delay], PKT_LEN * SCF_BB_SYM_LEN);

    bool cw_active = (cfg->mode == TEST_MODE_CW) && isfinite(cfg->ci_db);
    float cw_power = 0.0f;
    if (cw_active) {
        double ci_factor = pow(10.0, cfg->ci_db / 10.0);
        double cw_power_target = (double)signal_power / ci_factor;
        float cw_amp = (float)sqrt(cw_power_target);

        scf_channel_add_cw(noise, tx_len, cfg->cw_freq_hz, cw_amp, rng);
        cw_power = (float)cw_power_target;
    }

    float snr = awgn_power > 0.0f
        ? 10.0f * log10f(signal_power / awgn_power)
        : INFINITY;
    const float user_bitrate = (8.0f * MSG_RAW_LEN * SCF_BB_SRATE) / ((float)PKT_LEN * SCF_BB_SYM_LEN);
    /* Complex baseband noise spans the full SCF_BB_SRATE bandwidth; unlike a
     * real passband signal, its bandwidth is not Fs/2. */
    float channel_bandwidth = (float) SCF_BB_SRATE;
    float ebno = snr - 10.0f * log10f(user_bitrate / channel_bandwidth);
    (void)CARRIER_FREQ;
    if (!cfg->quiet) {
        printf(" snr: %f dB\n", snr);
        printf("ebno: %f dB\n", ebno);
        if (cfg->mode == TEST_MODE_CW) {
            float ci = cw_power > 0.0f
                ? 10.0f * log10f(signal_power / cw_power)
                : INFINITY;
            printf(" ci: %f dB\n", ci);
        }
    }

    if (cfg->mode == TEST_MODE_WATTERSON) {
        if (!scf_channel_apply_watterson(channel, rx_signal, tx_signal, tx_len, rng)) {
            fprintf(stderr, "Watterson channel application failed\n");
            exit(1);
        }
        for (size_t i = 0; i < tx_len; i++)
            rx_signal[i] += noise[i];
    } else {
        add_signal(rx_signal, tx_signal, noise, tx_len);
    }

    if (cfg->output_path) {
        if (!write_received_wav(cfg->output_path, rx_signal, tx_len))
            exit(1);
    }

    /* RX */
    scf_baseband_rx_init();
    bool message_is_decoded = false;
    uint64_t decoder_time_start = get_msec();

    for (size_t i = 0; i + SCF_BB_SYM_LEN <= tx_len; i += SCF_BB_SYM_LEN) {
        scf_rx_result result;
        scf_baseband_rx(&result, &rx_signal[i]);

        if (result.got_sync && !cfg->quiet) {
            printf(" +++ Sync at %zu weight %f cfo %f phase %zu, packet type %zu\n",
                result.symbol_counter, result.sync_weight, result.sync_cfo, result.sync_phase,
                result.sync_packet_type
            );
        }

        if (result.got_msg) {
            if (result.msg_len != MSG_RAW_LEN) {
                if (!cfg->quiet)
                    printf(" !!! Wrong message length %zu\n", result.msg_len);
                wrong_len++;
                continue;
            }
            if (memcmp(result.msg, tx_message, MSG_RAW_LEN)) {
                if (!cfg->quiet)
                    printf(" !!! Wrong message\n");
                wrong_msg++;
                continue;
            }
            message_is_decoded = true;
        }
    }

    uint64_t decoder_time = get_msec() - decoder_time_start;
    if (!cfg->quiet) {
        printf("%s received in %" PRIu64 " msec\n\n", message_is_decoded ? "    " : " NOT", decoder_time);
    }

    return message_is_decoded;
}

static void usage(const char *prog)
{
    double default_snr = 10.0 * log10(1.0 /
        (2.0 * (double)DEFAULT_AWGN_SIGMA * DEFAULT_AWGN_SIGMA));

    fprintf(stderr,
            "Usage: %s [options]\n"
            "  -m, --mode MODE       awgn (default), cw, watterson\n"
            "  -p, --profile NAME    Watterson profile (default: %s)\n"
            "  -L, --list-profiles   list Watterson profiles\n"
            "  -s, --snr DB          AWGN SNR in dB (default: %.2f, matching sigma %.2f);\n"
            "                        'inf' or 'none' disables AWGN\n"
            "  -c, --ci DB           CW C/I in dB (default: %.1f); 'inf' disables CW\n"
            "  -f, --cw-freq HZ      CW offset from carrier in Hz (default: %.1f)\n"
            "  -t, --trials N        test packets (default: %d)\n"
            "  -e, --seed N          RNG seed (default: time-based)\n"
            "  -o, --output FILE     write received signal as 48 kHz mono WAV\n"
            "                        (forces one trial)\n"
            "  -q, --quiet           suppress per-trial output\n"
            "  -h, --help            show help\n",
            prog, DEFAULT_PROFILE_NAME, default_snr, (double)DEFAULT_AWGN_SIGMA,
            DEFAULT_CI_DB, (double)DEFAULT_CW_FREQ_HZ, DEFAULT_TRIALS);
}

int main(int argc, char *argv[])
{
    test_config cfg;
    const char *profile_name = DEFAULT_PROFILE_NAME;
    bool list_profiles = false;
    scf_channel_state *channel = NULL;
    int opt;
    static const struct option long_options[] = {
        {"mode", required_argument, NULL, 'm'},
        {"profile", required_argument, NULL, 'p'},
        {"list-profiles", no_argument, NULL, 'L'},
        {"snr", required_argument, NULL, 's'},
        {"ci", required_argument, NULL, 'c'},
        {"cw-freq", required_argument, NULL, 'f'},
        {"trials", required_argument, NULL, 't'},
        {"seed", required_argument, NULL, 'e'},
        {"output", required_argument, NULL, 'o'},
        {"quiet", no_argument, NULL, 'q'},
        {"help", no_argument, NULL, 'h'},
        {NULL, 0, NULL, 0},
    };

    memset(&cfg, 0, sizeof(cfg));
    cfg.mode = TEST_MODE_AWGN;
    cfg.snr_db = 10.0 * log10(1.0 /
        (2.0 * (double)DEFAULT_AWGN_SIGMA * DEFAULT_AWGN_SIGMA));
    cfg.ci_db = DEFAULT_CI_DB;
    cfg.cw_freq_hz = DEFAULT_CW_FREQ_HZ;
    cfg.trials = DEFAULT_TRIALS;

    while ((opt = getopt_long(argc, argv, "m:p:Ls:c:f:t:e:o:qh",
                              long_options, NULL)) != -1) {
        switch (opt) {
        case 'm':
            if (!parse_mode(optarg, &cfg.mode)) {
                fprintf(stderr, "Unknown mode '%s' (expected awgn, cw or watterson)\n",
                        optarg);
                return 1;
            }
            break;
        case 'p':
            profile_name = optarg;
            break;
        case 'L':
            list_profiles = true;
            break;
        case 's':
            if (!parse_level_db(optarg, &cfg.snr_db)) {
                fprintf(stderr, "Invalid SNR value '%s'\n", optarg);
                return 1;
            }
            break;
        case 'c':
            if (!parse_level_db(optarg, &cfg.ci_db)) {
                fprintf(stderr, "Invalid C/I value '%s'\n", optarg);
                return 1;
            }
            break;
        case 'f': {
            char *end;
            double freq;

            errno = 0;
            freq = strtod(optarg, &end);
            if (end == optarg || *end != '\0' || errno == ERANGE ||
                !isfinite(freq) || fabs(freq) >= (double)SCF_BB_SRATE / 2.0) {
                fprintf(stderr, "Invalid CW frequency '%s'\n", optarg);
                return 1;
            }
            cfg.cw_freq_hz = (float)freq;
            break;
        }
        case 't': {
            char *end;
            unsigned long trials;

            errno = 0;
            trials = strtoul(optarg, &end, 0);
            if (end == optarg || *end != '\0' || errno == ERANGE ||
                trials == 0 || trials > UINT_MAX) {
                fprintf(stderr, "Invalid trial count '%s'\n", optarg);
                return 1;
            }
            cfg.trials = (unsigned int)trials;
            break;
        }
        case 'e': {
            char *end;
            unsigned long long seed;

            errno = 0;
            seed = strtoull(optarg, &end, 0);
            if (end == optarg || *end != '\0' || errno == ERANGE) {
                fprintf(stderr, "Invalid seed '%s'\n", optarg);
                return 1;
            }
            cfg.seed = (uint64_t)seed;
            cfg.seed_set = true;
            break;
        }
        case 'o':
            cfg.output_path = optarg;
            break;
        case 'q':
            cfg.quiet = true;
            break;
        case 'h':
            usage(argv[0]);
            return 0;
        default:
            usage(argv[0]);
            return 1;
        }
    }

    if (optind < argc) {
        fprintf(stderr, "Unexpected argument '%s'\n", argv[optind]);
        usage(argv[0]);
        return 1;
    }

    if (cfg.output_path)
        cfg.trials = 1;

    if (list_profiles) {
        scf_channel_profile_list(stdout);
        return 0;
    }

    cfg.profile = scf_channel_profile_find(profile_name);
    if (!cfg.profile) {
        fprintf(stderr, "Unknown Watterson profile '%s'\n", profile_name);
        scf_channel_profile_list(stderr);
        return 1;
    }

    size_t len = RX_SYMBOLS * SCF_BB_SYM_LEN;
    tx_signal = calloc(len, sizeof(tx_signal[0]));
    noise = calloc(len, sizeof(noise[0]));
    rx_signal = calloc(len, sizeof(rx_signal[0]));

    if (!tx_signal || !noise || !rx_signal) {
        fprintf(stderr, "Out of memory\n");
        free(tx_signal);
        free(noise);
        free(rx_signal);
        return 1;
    }

    rng = gsl_rng_alloc(gsl_rng_taus2);
    if (!rng) {
        perror("RNG initialization error\n");
        free(tx_signal);
        free(noise);
        free(rx_signal);
        return 1;
    }
    if (!cfg.seed_set)
        cfg.seed = (uint64_t)time(NULL);
    gsl_rng_set(rng, (unsigned long)cfg.seed);

    if (cfg.mode == TEST_MODE_WATTERSON) {
        channel = scf_channel_init(cfg.profile, len);
        if (!channel) {
            fprintf(stderr, "Failed to initialize Watterson channel\n");
            free(tx_signal);
            free(noise);
            free(rx_signal);
            gsl_rng_free(rng);
            return 1;
        }
        if (!cfg.quiet)
            printf("Watterson profile: %s\n", cfg.profile->name);
    }

    if (cfg.output_path && !cfg.quiet)
        printf("Writing received signal to %s\n", cfg.output_path);

    unsigned int decoded_message_cnt = 0;
    for (unsigned int i = 0; i < cfg.trials; i++) {
        if (!cfg.quiet)
            printf("Test %u\n", i);
        if (run_test(&cfg, channel)) {
            decoded_message_cnt++;
        }
    }
    float reception_probability = (float) decoded_message_cnt / (float) cfg.trials;
    printf("Packet reception probability %f\n", reception_probability);
    printf("Wrong message length: %i\n", wrong_len);
    printf("Wrong message: %i\n", wrong_msg);

    scf_channel_free(channel);
    free(tx_signal);
    free(noise);
    free(rx_signal);
    gsl_rng_free(rng);
    return 0;
}
