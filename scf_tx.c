#include <complex.h>
#include <math.h>
#include <stddef.h>
#include <string.h>
#include "scf_private.h"

#define MOD_FILTER_LEN (SCF_BB_SYM_LEN / 20)
#define FREQ_STEP ((float)SCF_BB_SRATE / SCF_BB_SYM_LEN)

static float baseband_phase;

static float mod_filter_buf[MOD_FILTER_LEN];
static float mod_filter_kernel[MOD_FILTER_LEN];
static size_t mod_filter_idx;

static uint32_t tx_packet[SCF_PKT_MAX];
static size_t tx_packet_len;
static size_t tx_packet_pos;

static float mod_filter(float x)
{
    mod_filter_buf[mod_filter_idx] = x;
    mod_filter_idx = (mod_filter_idx + 1) % MOD_FILTER_LEN;

    float y = 0.0f;
    for (size_t i = 0; i < MOD_FILTER_LEN; i++) {
        size_t pos = (mod_filter_idx + i) % MOD_FILTER_LEN;
        y += mod_filter_buf[pos] * mod_filter_kernel[i];
    }

    return y;
}

static void mod_filter_init(void)
{
    float dc_gain = 0.0f;

    for (size_t i = 0; i < MOD_FILTER_LEN; i++) {
        int mod_filter_len_i = MOD_FILTER_LEN;
        float mod_filter_len_f = (float) mod_filter_len_i;
        mod_filter_kernel[i] = sinf((M_PI * i) / mod_filter_len_f);
        dc_gain += mod_filter_kernel[i];
    }

    for (size_t i = 0; i < MOD_FILTER_LEN; i++) {
        mod_filter_kernel[i] /= dc_gain;
    }
}

void scf_baseband_tx_init(void)
{
    mod_filter_init();
    memset(mod_filter_buf, 0, sizeof(mod_filter_buf));
    mod_filter_idx = 0;

    baseband_phase = 0.0f;

    tx_packet_len = 0;
    tx_packet_pos = 0;
}

bool scf_tx_start(uint8_t *msg, size_t msg_len)
{
    size_t packet_type = scf_packet_type_count;
    for (size_t i = 0; i < scf_packet_type_count; i++) {
        if (scf_packet_user_len[i] == msg_len) {
            packet_type = i;
            break;
        }
    }

    if (packet_type >= scf_packet_type_count)
        return false;

    if (!scf_packet_encode(packet_type, msg, msg_len, tx_packet, &tx_packet_len))
        return false;

    tx_packet_pos = 0;

    return true;
}

bool scf_baseband_tx(float complex out[SCF_BB_SYM_LEN])
{
    if (tx_packet_pos >= tx_packet_len)
        return false;

    uint32_t symbol = tx_packet[tx_packet_pos];
    tx_packet_pos++;

    float freq = FREQ_STEP * ((float) symbol + 0.5f - (float) SCF_TONES / 2.0f);

    for (size_t i = 0; i < SCF_BB_SYM_LEN; i++) {
        out[i] = cosf(baseband_phase) + I * sinf(baseband_phase);

        baseband_phase += 2.0f * M_PI * mod_filter(freq) * (1.0f / SCF_BB_SRATE);
        while (baseband_phase > 2.0f * M_PI) {
            baseband_phase -= 2.0f * M_PI;
        }
        while (baseband_phase < -2.0f * M_PI) {
            baseband_phase += 2.0f * M_PI;
        }
    }

    return true;
}
