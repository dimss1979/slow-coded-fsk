#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include <stdio.h>

#include "scf_private.h"
#include "blake2s.h"

size_t scf_packet_type_count;
size_t scf_packet_user_len[SCF_PACKET_TYPES_MAX];
size_t scf_packet_fec_len[SCF_PACKET_TYPES_MAX];

uint32_t scf_packet_sync_vector[SCF_PACKET_TYPES_MAX][SCF_SYNC_LEN];
uint32_t scf_inner_code[256][SCF_FEC_LEN];
uint8_t scf_data_scrambler[SCF_MSG_FEC_MAX];

/* PRNG state (BLAKE2s-256 counter mode style, expanded per block) */
typedef struct {
    const uint8_t *seed;
    size_t seed_len;
    char info[128];
    uint32_t counter;
    uint8_t block[BLAKE2S_DIGEST_SIZE];
    size_t pos;
} scf_prng_t;

static void scf_prng_fill(scf_prng_t *d)
{
    blake2s_ctx ctx;
    uint8_t ctr[4];
    blake2s_init(&ctx);
    if (d->seed && d->seed_len > 0)
        blake2s_update(&ctx, d->seed, d->seed_len);
    blake2s_update(&ctx, (const uint8_t *)"|", 1);
    blake2s_update(&ctx, (const uint8_t *)d->info, strlen(d->info));
    blake2s_update(&ctx, (const uint8_t *)"|", 1);
    ctr[0] = (uint8_t)((d->counter >> 24) & 0xFF);
    ctr[1] = (uint8_t)((d->counter >> 16) & 0xFF);
    ctr[2] = (uint8_t)((d->counter >> 8) & 0xFF);
    ctr[3] = (uint8_t)(d->counter & 0xFF);
    blake2s_update(&ctx, ctr, 4);
    blake2s_final(&ctx, d->block);
    d->pos = 0;
    d->counter++;
}

static void scf_prng_init(scf_prng_t *d, const uint8_t *seed, size_t seed_len, const char *info)
{
    d->seed = seed;
    d->seed_len = seed_len;
    strncpy(d->info, info, sizeof(d->info) - 1);
    d->info[sizeof(d->info) - 1] = '\0';
    d->counter = 0;
    d->pos = BLAKE2S_DIGEST_SIZE; /* force fill */
    scf_prng_fill(d);
}

static uint8_t scf_prng_next_byte(scf_prng_t *d)
{
    if (d->pos >= BLAKE2S_DIGEST_SIZE)
        scf_prng_fill(d);
    return d->block[d->pos++];
}

/* Uniform in [0, bound) without bias using rejection sampling */
static uint32_t scf_prng_uniform_below(scf_prng_t *d, uint32_t bound)
{
    if (bound == 0) return 0;
    if (bound == 1) return 0;
    uint32_t threshold = (uint32_t)(0x100000000ULL % bound); /* 2^32 mod bound */
    for (;;) {
        uint32_t x = ((uint32_t)scf_prng_next_byte(d) << 24) |
                     ((uint32_t)scf_prng_next_byte(d) << 16) |
                     ((uint32_t)scf_prng_next_byte(d) << 8)  |
                     ((uint32_t)scf_prng_next_byte(d));
        if (x >= threshold)
            return x % bound;
    }
}

bool scf_packet_encode(size_t packet_type, const uint8_t *msg, size_t msg_len,
                       uint32_t *out, size_t *out_len)
{
    if (packet_type >= scf_packet_type_count)
        return false;
    if (msg_len != scf_packet_user_len[packet_type])
        return false;

    size_t msg_fec_len = scf_packet_fec_len[packet_type];

    uint8_t msg_fec[SCF_MSG_FEC_MAX];
    for (size_t i = 0; i < msg_len; i++) {
        msg_fec[i] = msg[i] ^ scf_data_scrambler[i];
    }
    if (scf_rs_encode(msg_fec, msg_len, msg_fec_len - msg_len))
        return false;

    size_t block_len = (SCF_FEC_LEN * msg_fec_len) / SCF_SYNC_LEN;
    size_t first_block_len = block_len + (SCF_FEC_LEN * msg_fec_len) % SCF_SYNC_LEN;
    size_t pos = 0;
    size_t sync_cnt = first_block_len;
    size_t sync_i = 0;

    for (size_t j = 0; j < SCF_FEC_LEN; j++) {
        for (size_t i = 0; i < msg_fec_len; i++) {
            out[pos] = scf_inner_code[msg_fec[i]][j];
            pos++;

            sync_cnt--;

            if (!sync_cnt) {
                out[pos] = scf_packet_sync_vector[packet_type][sync_i];
                pos++;
                sync_i++;
                sync_cnt = block_len;
            }
        }
    }

    *out_len = pos;

    return true;
}

bool scf_packet_init(const uint8_t *seed, size_t seed_len, scf_packet_type *types, size_t type_count)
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

    /* Inner code: info "inner-<tones>-<fec_len>" */
    {
        char info[128];
        snprintf(info, sizeof(info), "inner-%d-%d", SCF_TONES, SCF_FEC_LEN);
        scf_prng_t prng;
        scf_prng_init(&prng, seed, seed_len, info);
        for (size_t i = 0; i < 256; i++) {
            for (size_t j = 0; j < SCF_FEC_LEN; j++) {
                scf_inner_code[i][j] = scf_prng_uniform_below(&prng, (uint32_t)SCF_TONES);
            }
        }
    }

    /* Sync vectors per packet type: info "sync-<user_len>-<fec_len>-<tones>" */
    for (size_t i = 0; i < SCF_PACKET_TYPES_MAX; i++) {
        if (i < type_count) {
            char info[128];
            snprintf(info, sizeof(info), "sync-%zu-%zu-%d",
                     scf_packet_user_len[i], scf_packet_fec_len[i], SCF_TONES);
            scf_prng_t prng;
            scf_prng_init(&prng, seed, seed_len, info);
            for (size_t j = 0; j < SCF_SYNC_LEN; j++) {
                scf_packet_sync_vector[i][j] = scf_prng_uniform_below(&prng, (uint32_t)SCF_TONES);
            }
        } else {
            for (size_t j = 0; j < SCF_SYNC_LEN; j++) {
                scf_packet_sync_vector[i][j] = 0;
            }
        }
    }

    /* Scrambler: info "scrambler-<max>" */
    {
        char info[128];
        snprintf(info, sizeof(info), "scrambler-%d", SCF_MSG_FEC_MAX);
        scf_prng_t prng;
        scf_prng_init(&prng, seed, seed_len, info);
        for (size_t i = 0; i < SCF_MSG_FEC_MAX; i++) {
            scf_data_scrambler[i] = scf_prng_next_byte(&prng);
        }
    }

    /* Packet durations: encode a dummy packet of each type and convert the
     * encoded symbol count to airtime. Symbol length is SCF_SYM_LEN samples
     * at SCF_SRATE samples per second. */
    {
        static uint32_t encode_buf[SCF_PKT_MAX];
        uint8_t dummy[SCF_MSG_FEC_MAX] = {0};

        for (size_t i = 0; i < type_count; i++) {
            size_t encoded_len = 0;

            if (!scf_packet_encode(i, dummy, (size_t)types[i].user_len,
                                   encode_buf, &encoded_len))
                return false;

            types[i].duration_ms = (int)((uint64_t)encoded_len * SCF_SYM_LEN * 1000 / SCF_SRATE);
        }
    }

    return true;
}