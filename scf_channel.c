#include <complex.h>
#include <fftw3.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

#include <gsl/gsl_randist.h>

#include "scf_channel.h"

#define TWO_PATH(delay_ms, spread_hz) \
    { { 0.0f, 0.0f, (spread_hz), 0.0f }, \
      { (delay_ms), 0.0f, (spread_hz), 0.0f } }

static const scf_channel_tap low_quiet_taps[] =
    TWO_PATH(0.5f, 0.5f);
static const scf_channel_tap low_moderate_taps[] =
    TWO_PATH(2.0f, 1.5f);
static const scf_channel_tap low_disturbed_taps[] =
    TWO_PATH(6.0f, 10.0f);

static const scf_channel_tap mid_quiet_taps[] =
    TWO_PATH(0.5f, 0.1f);
static const scf_channel_tap mid_moderate_taps[] =
    TWO_PATH(1.0f, 0.5f);
static const scf_channel_tap mid_disturbed_taps[] =
    TWO_PATH(2.0f, 1.0f);
static const scf_channel_tap mid_disturbed_near_vertical_taps[] =
    TWO_PATH(7.0f, 1.0f);

static const scf_channel_tap high_quiet_taps[] =
    TWO_PATH(1.0f, 0.5f);
static const scf_channel_tap high_moderate_taps[] =
    TWO_PATH(3.0f, 10.0f);
static const scf_channel_tap high_disturbed_taps[] =
    TWO_PATH(7.0f, 30.0f);

static const scf_channel_tap flutter_taps[] =
    TWO_PATH(0.5f, 10.0f);

#define PROFILE(name, taps) \
    { (name), (taps), sizeof(taps) / sizeof((taps)[0]) }

static const scf_channel_profile profiles[] = {
    PROFILE("low-quiet", low_quiet_taps),
    PROFILE("low-moderate", low_moderate_taps),
    PROFILE("low-disturbed", low_disturbed_taps),
    PROFILE("mid-quiet", mid_quiet_taps),
    PROFILE("mid-moderate", mid_moderate_taps),
    PROFILE("mid-disturbed", mid_disturbed_taps),
    PROFILE("mid-disturbed-near-vertical", mid_disturbed_near_vertical_taps),
    PROFILE("high-quiet", high_quiet_taps),
    PROFILE("high-moderate", high_moderate_taps),
    PROFILE("high-disturbed", high_disturbed_taps),

    /* ITU-R F.520-2 names, kept as aliases/profiles for compatibility. */
    PROFILE("good", mid_quiet_taps),
    PROFILE("moderate", mid_moderate_taps),
    PROFILE("poor", mid_disturbed_taps),
    PROFILE("flutter", flutter_taps),
};

#define PROFILE_COUNT (sizeof(profiles) / sizeof(profiles[0]))

typedef struct {
    size_t delay_samples;
    double power;
    double spread_hz;
    double shift_hz;
    bool fading;
} channel_tap;

struct scf_channel_state {
    size_t max_samples;
    size_t fft_len;
    fftwf_complex *fft_in;
    fftwf_complex *fft_out;
    fftwf_plan fft_plan;
    channel_tap *taps;
    size_t tap_count;
};

const scf_channel_profile *scf_channel_profile_find(const char *name)
{
    if (!name)
        return NULL;

    for (size_t i = 0; i < PROFILE_COUNT; i++) {
        if (strcmp(profiles[i].name, name) == 0)
            return &profiles[i];
    }

    return NULL;
}

void scf_channel_profile_list(FILE *out)
{
    if (!out)
        return;

    fprintf(out, "Watterson HF channel profiles (two equal-power fading paths):\n");
    for (size_t i = 0; i < PROFILE_COUNT; i++) {
        const scf_channel_profile *p = &profiles[i];

        fprintf(out, "  %-28s", p->name);
        for (size_t j = 0; j < p->tap_count; j++) {
            const scf_channel_tap *t = &p->taps[j];

            fprintf(out, "%s %.1f ms / %.1f Hz",
                    j ? "," : "", t->delay_ms, t->freq_spread_hz);
        }
        fprintf(out, "\n");
    }
}

static void channel_state_free_internal(scf_channel_state *state)
{
    if (!state)
        return;

    if (state->fft_plan)
        fftwf_destroy_plan(state->fft_plan);
    if (state->fft_in)
        fftwf_free(state->fft_in);
    if (state->fft_out)
        fftwf_free(state->fft_out);
    free(state->taps);
    free(state);
}

scf_channel_state *scf_channel_init(const scf_channel_profile *profile,
                                    size_t max_samples)
{
    scf_channel_state *state;
    double total_power = 0.0;
    double min_spread = 0.0;

    if (!profile || !profile->taps || profile->tap_count == 0 || max_samples == 0) {
        fprintf(stderr, "Invalid channel profile or sample length\n");
        return NULL;
    }

    state = calloc(1, sizeof(*state));
    if (!state) {
        perror("Channel state allocation");
        return NULL;
    }
    state->max_samples = max_samples;
    state->tap_count = profile->tap_count;
    state->taps = calloc(profile->tap_count, sizeof(state->taps[0]));
    if (!state->taps) {
        perror("Channel tap allocation");
        channel_state_free_internal(state);
        return NULL;
    }

    for (size_t i = 0; i < profile->tap_count; i++) {
        const scf_channel_tap *tap = &profile->taps[i];
        channel_tap *out = &state->taps[i];
        double delay_samples;
        long long delay_rounded;
        double raw_power;

        if (!isfinite(tap->delay_ms) || tap->delay_ms < 0.0f) {
            fprintf(stderr, "Invalid channel tap delay %f ms\n", tap->delay_ms);
            goto error;
        }
        delay_samples = (double)tap->delay_ms * (double)SCF_BB_SRATE / 1000.0;
        delay_rounded = llround(delay_samples);
        if (fabs(delay_samples - (double)delay_rounded) > 1e-6) {
            fprintf(stderr,
                    "Channel tap delay %.3f ms is not a multiple of %.1f ms at %d sps\n",
                    tap->delay_ms, 1000.0 / (double)SCF_BB_SRATE, SCF_BB_SRATE);
            goto error;
        }
        if (delay_rounded < 0 || (unsigned long long)delay_rounded >= max_samples) {
            fprintf(stderr, "Channel tap delay %lld samples out of range\n",
                    delay_rounded);
            goto error;
        }

        if (!isfinite(tap->attenuation_db)) {
            fprintf(stderr, "Invalid channel tap attenuation\n");
            goto error;
        }
        raw_power = pow(10.0, -(double)tap->attenuation_db / 10.0);
        if (!isfinite(raw_power) || raw_power <= 0.0) {
            fprintf(stderr, "Channel tap attenuation out of range\n");
            goto error;
        }

        if (!isfinite(tap->freq_spread_hz) || tap->freq_spread_hz < 0.0f) {
            fprintf(stderr, "Invalid channel tap frequency spread %f Hz\n",
                    tap->freq_spread_hz);
            goto error;
        }
        if (!isfinite(tap->freq_shift_hz) ||
            fabs((double)tap->freq_shift_hz) >= (double)SCF_BB_SRATE / 2.0) {
            fprintf(stderr, "Invalid channel tap frequency shift %f Hz\n",
                    tap->freq_shift_hz);
            goto error;
        }
        if (tap->freq_spread_hz > 0.0f) {
            if (min_spread == 0.0 || tap->freq_spread_hz < min_spread)
                min_spread = tap->freq_spread_hz;
        }

        out->delay_samples = (size_t)delay_rounded;
        out->power = raw_power;
        out->spread_hz = tap->freq_spread_hz;
        out->shift_hz = tap->freq_shift_hz;
        out->fading = tap->freq_spread_hz > 0.0f;
        total_power += raw_power;
    }

    if (!isfinite(total_power) || total_power <= 0.0) {
        fprintf(stderr, "Invalid total channel tap power\n");
        goto error;
    }
    for (size_t i = 0; i < state->tap_count; i++)
        state->taps[i].power /= total_power;

    if (min_spread > 0.0) {
        double min_needed = 16.0 * (double)SCF_BB_SRATE / min_spread;
        size_t fft_len = max_samples;
        size_t pow2 = 1;

        if (min_needed > (double)fft_len) {
            if (!isfinite(min_needed) || min_needed > (double)SIZE_MAX) {
                fprintf(stderr, "Invalid channel frequency spread\n");
                goto error;
            }
            fft_len = (size_t)ceil(min_needed);
        }
        while (pow2 < fft_len) {
            if (pow2 > SIZE_MAX / 2) {
                fprintf(stderr, "Channel FFT length overflow\n");
                goto error;
            }
            pow2 <<= 1;
        }
        if (pow2 > (size_t)INT_MAX) {
            fprintf(stderr, "Channel FFT length too large\n");
            goto error;
        }

        state->fft_len = pow2;
        state->fft_in = fftwf_alloc_complex(pow2);
        state->fft_out = fftwf_alloc_complex(pow2);
        if (!state->fft_in || !state->fft_out) {
            fprintf(stderr, "Channel FFT buffer allocation failed\n");
            goto error;
        }
        state->fft_plan = fftwf_plan_dft_1d((int)pow2, state->fft_in,
                                            state->fft_out, FFTW_BACKWARD,
                                            FFTW_ESTIMATE);
        if (!state->fft_plan) {
            fprintf(stderr, "Channel FFT plan creation failed\n");
            goto error;
        }
    }

    return state;

error:
    channel_state_free_internal(state);
    return NULL;
}

void scf_channel_free(scf_channel_state *state)
{
    channel_state_free_internal(state);
}

bool scf_channel_apply_watterson(scf_channel_state *state,
                                 complex float *out,
                                 const complex float *in,
                                 size_t len,
                                 gsl_rng *rng)
{
    if (!state || !out || !in || len > state->max_samples)
        return false;

    memset(out, 0, len * sizeof(out[0]));

    for (size_t ti = 0; ti < state->tap_count; ti++) {
        const channel_tap *tap = &state->taps[ti];
        size_t delay = tap->delay_samples;

        if (delay >= len)
            continue;

        if (tap->fading) {
            size_t fft_len = state->fft_len;
            double energy = 0.0;
            double scale;

            if (!rng || !state->fft_in || !state->fft_out || !state->fft_plan)
                return false;

            for (size_t k = 0; k < fft_len; k++) {
                double bin = (k <= fft_len / 2) ? (double)k
                                                : (double)k - (double)fft_len;
                double freq = bin * (double)SCF_BB_SRATE / (double)fft_len;
                double ratio = freq / tap->spread_hz;
                double mask = exp(-ratio * ratio);
                double re = gsl_ran_gaussian(rng, 1.0);
                double im = gsl_ran_gaussian(rng, 1.0);

                state->fft_in[k] = mask * (re + I * im);
            }

            fftwf_execute(state->fft_plan);

            for (size_t i = 0; i < fft_len; i++) {
                double re = creal(state->fft_out[i]);
                double im = cimag(state->fft_out[i]);

                energy += re * re + im * im;
            }
            if (!isfinite(energy) || energy <= 0.0)
                return false;

            scale = sqrt(tap->power * (double)fft_len / energy);

            if (tap->shift_hz == 0.0) {
                for (size_t n = delay; n < len; n++) {
                    complex float gain = state->fft_out[n] * (float)scale;

                    out[n] += gain * in[n - delay];
                }
            } else {
                double phase_step = 2.0 * M_PI * tap->shift_hz /
                                    (double)SCF_BB_SRATE;

                for (size_t n = delay; n < len; n++) {
                    complex float gain = state->fft_out[n] * (float)scale *
                                         (complex float)cexp(I * phase_step * (double)n);

                    out[n] += gain * in[n - delay];
                }
            }
        } else {
            float amplitude = (float)sqrt(tap->power);

            if (tap->shift_hz == 0.0) {
                for (size_t n = delay; n < len; n++)
                    out[n] += amplitude * in[n - delay];
            } else {
                double phase_step = 2.0 * M_PI * tap->shift_hz /
                                    (double)SCF_BB_SRATE;

                for (size_t n = delay; n < len; n++) {
                    double phase = phase_step * (double)n;
                    complex float gain = (float)(amplitude * cos(phase)) +
                                         I * (float)(amplitude * sin(phase));

                    out[n] += gain * in[n - delay];
                }
            }
        }
    }

    return true;
}

void scf_channel_add_awgn(complex float *out, size_t len, float sigma,
                          gsl_rng *rng)
{
    if (!out || sigma <= 0.0f || !rng)
        return;

    for (size_t i = 0; i < len; i++) {
        float re = (float)gsl_ran_gaussian(rng, sigma);
        float im = (float)gsl_ran_gaussian(rng, sigma);

        out[i] += re + I * im;
    }
}

void scf_channel_add_cw(complex float *out, size_t len, float freq_hz,
                        float amplitude, gsl_rng *rng)
{
    double complex phasor;
    double complex step;

    if (!out || len == 0 || amplitude == 0.0f)
        return;

    phasor = (double)amplitude *
             cexp(I * (rng ? 2.0 * M_PI * gsl_rng_uniform(rng) : 0.0));
    step = cexp(I * 2.0 * M_PI * (double)freq_hz / (double)SCF_BB_SRATE);

    for (size_t i = 0; i < len; i++) {
        out[i] += (complex float)phasor;
        phasor *= step;
    }
}
