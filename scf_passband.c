#include <complex.h>
#include <fftw3.h>
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "scf_private.h"

#define STAGE1_FFT_LEN 2048
#define STAGE2_FFT_LEN 16384

_Static_assert(SCF_IF_SYM_LEN + SCF_FIR_LEN_STAGE1 - 1 <= STAGE1_FFT_LEN,
    "Invalid stage 1 FFT length");
_Static_assert(SCF_SYM_LEN + SCF_FIR_LEN_STAGE2 - 1 <= STAGE2_FFT_LEN,
    "Invalid stage 2 FFT length");

typedef struct {
    size_t sym_len;
    size_t fir_len;
    size_t fft_len;
    fftwf_complex *fft_in;
    fftwf_complex *fft_kernel_fd;
    fftwf_complex *fft_fd;
    fftwf_complex *fft_out;
    fftwf_plan fft;
    fftwf_plan ifft;
} scf_filter_stage_t;

/* Low-pass FIR filters for decimation and interpolation.
 * Stage 1: baseband (2 kHz) <-> IF (8 kHz), cutoff at baseband Nyquist.
 * Stage 2: IF (8 kHz) <-> passband (48 kHz), cutoff at IF Nyquist.
 */
static scf_filter_stage_t stage1_rx;
static scf_filter_stage_t stage1_tx;
static scf_filter_stage_t stage2_rx;
static scf_filter_stage_t stage2_tx;

static unsigned int filter_initialized;

static float tx_carrier_freq;
static float tx_carrier_phase;
static float rx_carrier_freq;
static float rx_carrier_phase;

/* FIR coefficients: Blackman-windowed sinc low pass filter,
 * normalized to unity DC gain.
 * norm_cutoff is cutoff_hz / sample_rate.
 */
static void fir_kernel_init(complex float *kernel, size_t fir_len, double norm_cutoff)
{
    const double half = ((double) fir_len - 1.0) / 2.0;
    const double window_step = 2.0 * M_PI / ((double) fir_len - 1.0);
    double *coeff = calloc(fir_len, sizeof(coeff[0]));
    double dc_gain = 0.0;

    assert(coeff);

    for (size_t i = 0; i < fir_len; i++) {
        double t = (double) i - half;
        double sinc = t == 0.0
            ? 1.0
            : sin(M_PI * 2.0 * norm_cutoff * t) / (M_PI * 2.0 * norm_cutoff * t);
        double window = 0.42
            - 0.5 * cos(window_step * (double) i)
            + 0.08 * cos(2.0 * window_step * (double) i);

        coeff[i] = 2.0 * norm_cutoff * sinc * window;
        dc_gain += coeff[i];
    }

    for (size_t i = 0; i < fir_len; i++) {
        kernel[i] = (float) (coeff[i] / dc_gain);
    }

    free(coeff);
}

static void scf_filter_stage_init(scf_filter_stage_t *stage, size_t sym_len,
                                  size_t fir_len, size_t fft_len,
                                  double norm_cutoff)
{
    fftwf_complex *kernel_td;

    stage->sym_len = sym_len;
    stage->fir_len = fir_len;
    stage->fft_len = fft_len;

    stage->fft_in = fftwf_alloc_complex(fft_len);
    stage->fft_kernel_fd = fftwf_alloc_complex(fft_len);
    stage->fft_fd = fftwf_alloc_complex(fft_len);
    stage->fft_out = fftwf_alloc_complex(fft_len);
    kernel_td = fftwf_alloc_complex(fft_len);
    assert(stage->fft_in && stage->fft_kernel_fd && stage->fft_fd && stage->fft_out && kernel_td);

    stage->fft = fftwf_plan_dft_1d((int) fft_len, stage->fft_in, stage->fft_fd,
                                    FFTW_FORWARD, FFTW_ESTIMATE);
    stage->ifft = fftwf_plan_dft_1d((int) fft_len, stage->fft_fd, stage->fft_out,
                                     FFTW_BACKWARD, FFTW_ESTIMATE);
    assert(stage->fft && stage->ifft);

    for (size_t i = 0; i < fft_len; i++) {
        kernel_td[i] = 0.0f;
        stage->fft_in[i] = 0.0f;
    }

    fir_kernel_init(kernel_td, fir_len, norm_cutoff);
    fftwf_execute_dft(stage->fft, kernel_td, stage->fft_kernel_fd);

    fftwf_free(kernel_td);
}

static void scf_filter_stage_reset(scf_filter_stage_t *stage)
{
    memset(stage->fft_in, 0, stage->fft_len * sizeof(stage->fft_in[0]));
}

static void scf_filter_internal(complex float *out, const complex float *in,
                                scf_filter_stage_t *stage)
{
    assert(filter_initialized);

    for (size_t i = 0; i < stage->fft_len - stage->sym_len; i++) {
        stage->fft_in[i] = stage->fft_in[i + stage->sym_len];
    }
    for (size_t i = 0; i < stage->sym_len; i++) {
        stage->fft_in[stage->fft_len - stage->sym_len + i] = in[i];
    }

    fftwf_execute_dft(stage->fft, stage->fft_in, stage->fft_fd);

    for (size_t i = 0; i < stage->fft_len; i++) {
        stage->fft_fd[i] *= stage->fft_kernel_fd[i];
    }

    fftwf_execute(stage->ifft);

    for (size_t i = 0; i < stage->sym_len; i++) {
        out[i] = stage->fft_out[stage->fft_len - stage->sym_len + i] / (float) stage->fft_len;
    }
}

static void scf_passband_filter_init(void)
{
    if (filter_initialized)
        return;

    scf_filter_stage_init(&stage1_rx, SCF_IF_SYM_LEN, SCF_FIR_LEN_STAGE1,
                          STAGE1_FFT_LEN,
                          ((double) SCF_BB_SRATE / 2.0) / (double) SCF_IF_SRATE);
    scf_filter_stage_init(&stage1_tx, SCF_IF_SYM_LEN, SCF_FIR_LEN_STAGE1,
                          STAGE1_FFT_LEN,
                          ((double) SCF_BB_SRATE / 2.0) / (double) SCF_IF_SRATE);
    scf_filter_stage_init(&stage2_rx, SCF_SYM_LEN, SCF_FIR_LEN_STAGE2,
                          STAGE2_FFT_LEN,
                          ((double) SCF_IF_SRATE / 2.0) / (double) SCF_SRATE);
    scf_filter_stage_init(&stage2_tx, SCF_SYM_LEN, SCF_FIR_LEN_STAGE2,
                          STAGE2_FFT_LEN,
                          ((double) SCF_IF_SRATE / 2.0) / (double) SCF_SRATE);

    filter_initialized = 1;
}

static void scf_passband_reset_rx(void)
{
    if (filter_initialized) {
        scf_filter_stage_reset(&stage1_rx);
        scf_filter_stage_reset(&stage2_rx);
    }
}

static void scf_passband_reset_tx(void)
{
    if (filter_initialized) {
        scf_filter_stage_reset(&stage1_tx);
        scf_filter_stage_reset(&stage2_tx);
    }
}

void scf_passband_tx_init(float freq_hz)
{
    scf_passband_filter_init();
    scf_passband_reset_tx();
    tx_carrier_freq = freq_hz;
    tx_carrier_phase = 0.0f;
    scf_baseband_tx_init();
}

void scf_passband_rx_init(float freq_hz)
{
    scf_passband_filter_init();
    scf_passband_reset_rx();
    rx_carrier_freq = freq_hz;
    rx_carrier_phase = 0.0f;
    scf_baseband_rx_init();
}

static void passband_upconvert_internal(float out[SCF_SYM_LEN],
                                        const complex float bb_symbol[SCF_BB_SYM_LEN])
{
    complex float baseband_if[SCF_IF_SYM_LEN] = {0};
    complex float baseband_if_filtered[SCF_IF_SYM_LEN] = {0};
    complex float baseband_pb[SCF_SYM_LEN] = {0};
    complex float baseband_pb_filtered[SCF_SYM_LEN] = {0};

    /* Stage 1: 2 kHz -> 8 kHz complex interpolation. */
    for (size_t i = 0; i < SCF_BB_SYM_LEN; i++) {
        baseband_if[i * SCF_STAGE1_RATIO] = bb_symbol[i];
    }
    scf_filter_internal(baseband_if_filtered, baseband_if, &stage1_tx);
    for (size_t i = 0; i < SCF_IF_SYM_LEN; i++) {
        baseband_if_filtered[i] *= (float) SCF_STAGE1_RATIO;
    }

    /* Stage 2: 8 kHz -> 48 kHz complex interpolation. */
    for (size_t i = 0; i < SCF_IF_SYM_LEN; i++) {
        baseband_pb[i * SCF_STAGE2_RATIO] = baseband_if_filtered[i];
    }
    scf_filter_internal(baseband_pb_filtered, baseband_pb, &stage2_tx);

    for (size_t i = 0; i < SCF_SYM_LEN; i++) {
        tx_carrier_phase += 2.0f * M_PI * tx_carrier_freq * (1.0f / SCF_SRATE);
        while (tx_carrier_phase > 2.0f * M_PI) {
            tx_carrier_phase -= 2.0f * M_PI;
        }

        /* Zero-stuffed interpolation by SCF_STAGE2_RATIO through a
         * unity-gain filter attenuates the envelope by
         * 1/SCF_STAGE2_RATIO. Stage 1 gain was already compensated.
         */
        complex float bb = baseband_pb_filtered[i] * (float) SCF_STAGE2_RATIO;
        out[i] = crealf(bb) * cosf(tx_carrier_phase) - cimagf(bb) * sinf(tx_carrier_phase);
    }
}

bool scf_passband_tx(float out[SCF_SYM_LEN])
{
    complex float bb_symbol[SCF_BB_SYM_LEN];

    if (!scf_baseband_tx(bb_symbol))
        return false;

    passband_upconvert_internal(out, bb_symbol);
    return true;
}

void scf_passband_upconvert(float out[SCF_SYM_LEN],
                            const complex float in[SCF_BB_SYM_LEN])
{
    assert(filter_initialized);
    passband_upconvert_internal(out, in);
}

void scf_passband_rx(scf_rx_result *result, const float in[SCF_SYM_LEN])
{
    complex float baseband_pb[SCF_SYM_LEN];
    complex float baseband_pb_filtered[SCF_SYM_LEN];
    complex float baseband_if[SCF_IF_SYM_LEN];
    complex float baseband_if_filtered[SCF_IF_SYM_LEN];
    complex float bb_symbol[SCF_BB_SYM_LEN];
    complex float carrier = cexpf(-I * rx_carrier_phase);
    complex float carrier_step = cexpf(-I * 2.0f * M_PI * rx_carrier_freq * (1.0f / (float) SCF_SRATE));

    for (size_t i = 0; i < SCF_SYM_LEN; i++) {
        baseband_pb[i] = in[i] * carrier;
        carrier *= carrier_step;
    }
    rx_carrier_phase += 2.0f * M_PI * rx_carrier_freq * ((float) SCF_SYM_LEN / (float) SCF_SRATE);
    while (rx_carrier_phase > 2.0f * M_PI) {
        rx_carrier_phase -= 2.0f * M_PI;
    }

    /* Stage 2: 48 kHz -> 8 kHz decimation. */
    scf_filter_internal(baseband_pb_filtered, baseband_pb, &stage2_rx);
    for (size_t i = 0; i < SCF_IF_SYM_LEN; i++) {
        baseband_if[i] = baseband_pb_filtered[i * SCF_STAGE2_RATIO];
    }

    /* Stage 1: 8 kHz -> 2 kHz decimation. */
    scf_filter_internal(baseband_if_filtered, baseband_if, &stage1_rx);
    for (size_t i = 0; i < SCF_BB_SYM_LEN; i++) {
        bb_symbol[i] = baseband_if_filtered[i * SCF_STAGE1_RATIO];
    }

    scf_baseband_rx(result, bb_symbol);
}
