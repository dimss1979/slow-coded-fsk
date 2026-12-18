#ifndef SCF_CHANNEL_H
#define SCF_CHANNEL_H

#include <complex.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>

#include <gsl/gsl_rng.h>

#include "scf.h"

/* Watterson Gaussian-scatter HF channel model.
 *
 * A tap is one Gaussian-scatter component. At the 2 ksps baseband rate,
 * delays must be a multiple of 0.5 ms (one sample).
 */
typedef struct scf_channel_tap {
    float delay_ms;
    float attenuation_db;
    float freq_spread_hz; /* 2*sigma of the Gaussian Doppler PSD */
    float freq_shift_hz;  /* Doppler shift nu */
} scf_channel_tap;

typedef struct scf_channel_profile {
    const char *name;
    const scf_channel_tap *taps;
    size_t tap_count;
} scf_channel_profile;

typedef struct scf_channel_state scf_channel_state;

const scf_channel_profile *scf_channel_profile_find(const char *name);
void scf_channel_profile_list(FILE *out);

/* Validate profile and prepare FFTW plans/buffers for up to max_samples. */
scf_channel_state *scf_channel_init(const scf_channel_profile *profile,
                                    size_t max_samples);
void scf_channel_free(scf_channel_state *state);

/* Apply tapped-delay fading. `out` and `in` must not alias. */
bool scf_channel_apply_watterson(scf_channel_state *state,
                                 complex float *out,
                                 const complex float *in,
                                 size_t len,
                                 gsl_rng *rng);

/* Add complex AWGN with per-component standard deviation `sigma`. */
void scf_channel_add_awgn(complex float *out, size_t len, float sigma,
                          gsl_rng *rng);

/* Add a complex baseband CW tone at `freq_hz` with amplitude `amplitude`. */
void scf_channel_add_cw(complex float *out, size_t len, float freq_hz,
                        float amplitude, gsl_rng *rng);

#endif
