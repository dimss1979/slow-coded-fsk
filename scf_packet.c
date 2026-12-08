#include <stddef.h>
#include <stdint.h>
#include <string.h>

#include "scf_private.h"

size_t scf_packet_type_count;
size_t scf_packet_user_len[SCF_PACKET_TYPES_MAX];
size_t scf_packet_fec_len[SCF_PACKET_TYPES_MAX];

uint32_t scf_packet_sync_vector[SCF_PACKET_TYPES_MAX][SCF_SYNC_LEN];
uint32_t scf_inner_code[256][SCF_FEC_LEN];
uint8_t scf_data_scrambler[SCF_MSG_FEC_MAX];

static uint64_t xorshift64(uint64_t *state) {
    uint64_t x = *state;

    if (!x)
        x = 1;

    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;

    return x;
}

bool scf_packet_init(uint64_t seed, const scf_packet_type *types, size_t type_count)
{
    if (!types || type_count == 0 || type_count > SCF_PACKET_TYPES_MAX)
        return false;

    for (size_t i = 0; i < type_count; i++) {
        size_t user_len = types[i].user_len;
        size_t fec_len = types[i].fec_len;

        if (user_len < 1 || user_len > 254)
            return false;
        if (fec_len > SCF_MSG_FEC_MAX)
            return false;
        /* Encoded message (fec_len bytes * SCF_FEC_LEN symbols/byte) must be
         * at least as long as the sync vector, otherwise sync/data interleaving
         * breaks (block_len becomes 0). */
        if (fec_len * SCF_FEC_LEN < SCF_SYNC_LEN)
            return false;
        if (user_len >= fec_len)
            return false;
    }

    scf_packet_type_count = type_count;
    for (size_t i = 0; i < type_count; i++) {
        scf_packet_user_len[i] = types[i].user_len;
        scf_packet_fec_len[i] = types[i].fec_len;
    }

    scf_filter_init();

    uint64_t xorshift64_state = seed + 1000;
    for (size_t i = 0; i < 256; i++) {
        for (size_t j = 0; j < SCF_FEC_LEN; j++) {
            scf_inner_code[i][j] = xorshift64(&xorshift64_state) % SCF_TONES;
        }
    }

    xorshift64_state = seed + 2000;
    for (size_t i = 0; i < SCF_PACKET_TYPES_MAX; i++) {
        for (size_t j = 0; j < SCF_SYNC_LEN; j++) {
            if (i < type_count) {
                scf_packet_sync_vector[i][j] = xorshift64(&xorshift64_state) % SCF_TONES;
            } else {
                scf_packet_sync_vector[i][j] = 0;
            }
        }
    }

    xorshift64_state = seed + 3000;
    for (size_t i = 0; i < SCF_MSG_FEC_MAX; i++) {
        scf_data_scrambler[i] = xorshift64(&xorshift64_state);
    }

    return true;
}
