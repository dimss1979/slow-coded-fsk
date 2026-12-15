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

#include "scf.h"

#define MSG_RAW_LEN 108 /* bytes */
#define MSG_FEC_LEN 130 /* bytes */
#define START_OFFSET 20 /* symbols */
#define CARRIER_FREQ 1900.0f /* Hz (informational; baseband has no carrier) */

#define PKT_LEN (SCF_SYNC_LEN + SCF_FEC_LEN * MSG_FEC_LEN) /* symbols */
#define RX_SYMBOLS (START_OFFSET + PKT_LEN + START_OFFSET)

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

static void add_awgn(complex float *out, size_t len, float sigma)
{
    for (size_t i = 0; i < len; i++) {
        out[i] += gsl_ran_gaussian(rng, sigma) + I * gsl_ran_gaussian(rng, sigma);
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

static bool run_test(void)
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

        if (!packet_types_printed) {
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

    /* Channel */
    /* Complex AWGN. Baseband path has no RX band-limit filter; this noise
     * level targets roughly 50% packet reception. */
    add_awgn(noise, tx_len, 7.65f);
    float noise_power = measure_power(&noise[tx_rand_delay], PKT_LEN * SCF_BB_SYM_LEN);

    float snr = 10.0f * log10f(signal_power / noise_power);
    const float user_bitrate = (8.0f * MSG_RAW_LEN * SCF_BB_SRATE) / ((float)PKT_LEN * SCF_BB_SYM_LEN);
    /* Complex baseband noise spans the full SCF_BB_SRATE bandwidth; unlike a
     * real passband signal, its bandwidth is not Fs/2. */
    float channel_bandwidth = (float) SCF_BB_SRATE;
    float ebno = snr - 10.0f * log10f(user_bitrate / channel_bandwidth);
    (void)CARRIER_FREQ;
    printf(" snr: %f dB\n", snr);
    printf("ebno: %f dB\n", ebno);

    add_signal(rx_signal, tx_signal, noise, tx_len);

    /* RX */
    scf_baseband_rx_init();
    bool message_is_decoded = false;
    uint64_t decoder_time_start = get_msec();

    for (size_t i = 0; i + SCF_BB_SYM_LEN <= tx_len; i += SCF_BB_SYM_LEN) {
        scf_rx_result result;
        scf_baseband_rx(&result, &rx_signal[i]);

        if (result.got_sync) {
            printf(" +++ Sync at %zu weight %f cfo %f phase %zu, packet type %zu\n",
                result.symbol_counter, result.sync_weight, result.sync_cfo, result.sync_phase,
                result.sync_packet_type
            );
        }

        if (result.got_msg) {
            if (result.msg_len != MSG_RAW_LEN) {
                printf(" !!! Wrong message length %zu\n", result.msg_len);
                wrong_len++;
                continue;
            }
            if (memcmp(result.msg, tx_message, MSG_RAW_LEN)) {
                printf(" !!! Wrong message\n");
                wrong_msg++;
                continue;
            }
            message_is_decoded = true;
        }
    }

    uint64_t decoder_time = get_msec() - decoder_time_start;
    printf("%s received in %" PRIu64 " msec\n\n", message_is_decoded ? "    " : " NOT", decoder_time);

    return message_is_decoded;
}

int main(void)
{
    size_t len = RX_SYMBOLS * SCF_BB_SYM_LEN;
    tx_signal = calloc(len, sizeof(tx_signal[0]));
    noise = calloc(len, sizeof(noise[0]));
    rx_signal = calloc(len, sizeof(rx_signal[0]));

    assert(tx_signal);
    assert(noise);
    assert(rx_signal);

    rng = gsl_rng_alloc(gsl_rng_taus2);
    if (!rng) {
        perror("RNG initialization error\n");
        exit(1);
    }
    gsl_rng_set(rng, time(NULL));

    unsigned int decoded_message_cnt = 0;
    const unsigned int test_cnt = 100;
    for (unsigned int i = 0; i < test_cnt; i++) {
        printf("Test %u\n", i);
        if (run_test()) {
            decoded_message_cnt++;
        }
    }
    float reception_probability = (float) decoded_message_cnt / (float) test_cnt;
    printf("Packet reception probability %f\n", reception_probability);
    printf("Wrong message length: %i\n", wrong_len);
    printf("Wrong message: %i\n", wrong_msg);

    free(tx_signal);
    free(noise);
    free(rx_signal);
    gsl_rng_free(rng);
    return 0;
}
