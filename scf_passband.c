#include <complex.h>
#include <fftw3.h>
#include <assert.h>
#include <math.h>
#include <string.h>

#include "scf_private.h"

#define FIR_FFT_LEN 2048
_Static_assert(SCF_SYM_LEN + SCF_FIR_LEN_RF - 1 <= FIR_FFT_LEN, "Invalid FFT length");

/* Low-pass FIR filter for decimation and interpolation.
 * The cutoff is the Nyquist frequency of the decimated baseband.
 */
static fftwf_complex *fft_in_rx, *fft_in_tx, *fft_kernel_fd, *fft_fd, *fft_out;
static fftwf_plan fft, ifft;

static unsigned int filter_initialized;

static float tx_carrier_freq;
static float tx_carrier_phase;
static float rx_carrier_freq;
static float rx_carrier_phase;

/* FIR coefficients: Blackman-windowed sinc low pass filter,
 * normalized to unity DC gain.
 */
static void fir_kernel_init(complex float *kernel)
{
    const double bb_srate = (double) SCF_SRATE / (double) SCF_DEC_RATIO;
    const double norm_cutoff = bb_srate / 2.0 / (double) SCF_SRATE;
    const double half = (SCF_FIR_LEN_RF - 1) / 2.0;
    const double window_step = 2.0 * M_PI / (SCF_FIR_LEN_RF - 1);
    double coeff[SCF_FIR_LEN_RF];
    double dc_gain = 0.0;

    for (size_t i = 0; i < SCF_FIR_LEN_RF; i++) {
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

    for (size_t i = 0; i < SCF_FIR_LEN_RF; i++) {
        kernel[i] = coeff[i] / dc_gain;
    }
}

static void scf_filter_internal(complex float *out, const complex float *in, fftwf_complex *fft_in)
{
    assert(filter_initialized);

    for (size_t i = 0; i < FIR_FFT_LEN - SCF_SYM_LEN; i++) {
        fft_in[i] = fft_in[i + SCF_SYM_LEN];
    }
    for (size_t i = 0; i < SCF_SYM_LEN; i++) {
        fft_in[FIR_FFT_LEN - SCF_SYM_LEN + i] = in[i];
    }

    fftwf_execute_dft(fft, fft_in, fft_fd);

    for (size_t i = 0; i < FIR_FFT_LEN; i++) {
        fft_fd[i] *= fft_kernel_fd[i];
    }

    fftwf_execute(ifft);

    for (size_t i = 0; i < SCF_SYM_LEN; i++) {
        out[i] = fft_out[FIR_FFT_LEN - SCF_SYM_LEN + i] / (float) FIR_FFT_LEN;
    }
}

static void scf_passband_filter_init(void)
{
    if (filter_initialized)
        return;

    fft_in_rx = fftwf_alloc_complex(FIR_FFT_LEN);
    fft_in_tx = fftwf_alloc_complex(FIR_FFT_LEN);
    fft_kernel_fd = fftwf_alloc_complex(FIR_FFT_LEN);
    fft_fd = fftwf_alloc_complex(FIR_FFT_LEN);
    fft_out = fftwf_alloc_complex(FIR_FFT_LEN);
    assert(fft_in_rx && fft_in_tx && fft_kernel_fd && fft_fd && fft_out);

    fft = fftwf_plan_dft_1d(FIR_FFT_LEN, fft_in_rx, fft_fd, FFTW_FORWARD, FFTW_ESTIMATE);
    ifft = fftwf_plan_dft_1d(FIR_FFT_LEN, fft_fd, fft_out, FFTW_BACKWARD, FFTW_ESTIMATE);
    assert(fft && ifft);

    fir_kernel_init(fft_in_rx);
    for (size_t i = SCF_FIR_LEN_RF; i < FIR_FFT_LEN; i++) {
        fft_in_rx[i] = 0.0f;
    }
    fftwf_execute_dft(fft, fft_in_rx, fft_kernel_fd);

    for (size_t i = 0; i < FIR_FFT_LEN; i++) {
        fft_in_rx[i] = 0.0f;
        fft_in_tx[i] = 0.0f;
    }

    filter_initialized = 1;
}

static void scf_passband_reset_rx(void)
{
    if (filter_initialized) {
        memset(fft_in_rx, 0, FIR_FFT_LEN * sizeof(fft_in_rx[0]));
    }
}

static void scf_passband_reset_tx(void)
{
    if (filter_initialized) {
        memset(fft_in_tx, 0, FIR_FFT_LEN * sizeof(fft_in_tx[0]));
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

bool scf_passband_tx(float out[SCF_SYM_LEN])
{
    complex float baseband[SCF_SYM_LEN] = {0};
    complex float baseband_filtered[SCF_SYM_LEN] = {0};
    complex float bb_symbol[SCF_BB_SYM_LEN];

    if (!scf_baseband_tx(bb_symbol))
        return false;

    for (size_t i = 0; i < SCF_BB_SYM_LEN; i++) {
        baseband[i * SCF_DEC_RATIO] = bb_symbol[i];
    }

    scf_filter_internal(baseband_filtered, baseband, fft_in_tx);

    for (size_t i = 0; i < SCF_SYM_LEN; i++) {
        tx_carrier_phase += 2.0f * M_PI * tx_carrier_freq * (1.0f / SCF_SRATE);
        while (tx_carrier_phase > 2.0f * M_PI) {
            tx_carrier_phase -= 2.0f * M_PI;
        }

        /* Zero-stuffed interpolation by SCF_DEC_RATIO through a
         * unity-gain filter attenuates the envelope by
         * 1/SCF_DEC_RATIO; compensate so the passband envelope is
         * 1.0 (constant-envelope -3 dB RMS output).
         */
        complex float bb = baseband_filtered[i] * (float) SCF_DEC_RATIO;
        out[i] = crealf(bb) * cosf(tx_carrier_phase) - cimagf(bb) * sinf(tx_carrier_phase);
    }

    return true;
}

void scf_passband_rx(scf_rx_result *result, const float in[SCF_SYM_LEN])
{
    complex float baseband[SCF_SYM_LEN];
    complex float baseband_filtered[SCF_SYM_LEN];
    complex float bb_symbol[SCF_BB_SYM_LEN];
    complex float carrier = cexpf(-I * rx_carrier_phase);
    complex float carrier_step = cexpf(-I * 2.0f * M_PI * rx_carrier_freq * (1.0f / (float) SCF_SRATE));

    for (size_t i = 0; i < SCF_SYM_LEN; i++) {
        baseband[i] = in[i] * carrier;
        carrier *= carrier_step;
    }
    rx_carrier_phase += 2.0f * M_PI * rx_carrier_freq * ((float) SCF_SYM_LEN / (float) SCF_SRATE);
    while (rx_carrier_phase > 2.0f * M_PI) {
        rx_carrier_phase -= 2.0f * M_PI;
    }

    scf_filter_internal(baseband_filtered, baseband, fft_in_rx);

    for (size_t i = 0; i < SCF_BB_SYM_LEN; i++) {
        bb_symbol[i] = baseband_filtered[i * SCF_DEC_RATIO];
    }

    scf_baseband_rx(result, bb_symbol);
}
