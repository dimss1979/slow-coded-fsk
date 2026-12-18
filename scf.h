#ifndef SCF_H
#define SCF_H

#include <complex.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/* User-configurable parameters */

#define SCF_TONES 300 /* FSK tone count - keep below baseband symbol length */
#define SCF_BB_SRATE 2000 /* Baseband sample rate in samples per second */
#define SCF_BB_SYM_LEN 400 /* Baseband symbol length in samples */
#define SCF_STAGE1_RATIO 4 /* Baseband-to-IF decimation ratio (2 kHz -> 8 kHz) */
#define SCF_STAGE2_RATIO 6 /* IF-to-passband decimation ratio (8 kHz -> 48 kHz) */
#define SCF_DEC_RATIO (SCF_STAGE1_RATIO * SCF_STAGE2_RATIO) /* Total decimation ratio */
#define SCF_FEC_LEN 8 /* FSK symbols per inner codeword */
#define SCF_PACKET_TYPES_MAX 8 /* Maximum number of configured packet types */
#define SCF_MSG_FEC_MAX 255 /* Maximum Reed-Solomon outer codeword length */

/* Derived parameters */

#define SCF_IF_SRATE (SCF_BB_SRATE * SCF_STAGE1_RATIO) /* IF sample rate in samples per second */
#define SCF_SRATE (SCF_IF_SRATE * SCF_STAGE2_RATIO) /* IO sample rate in samples per second */
#define SCF_IF_SYM_LEN (SCF_BB_SYM_LEN * SCF_STAGE1_RATIO) /* IF symbol length in samples */
#define SCF_SYM_LEN (SCF_BB_SYM_LEN * SCF_DEC_RATIO) /* IO symbol length in samples */
#define SCF_SYNC_LEN (5 * SCF_FEC_LEN) /* Sync vector length in symbols */
#define SCF_PKT_MAX (SCF_SYNC_LEN + SCF_FEC_LEN * SCF_MSG_FEC_MAX) /* FSK packet length in symbols */

typedef struct _scf_rx_result {
    size_t symbol_counter;

    bool got_sync;
    size_t sync_phase;
    size_t sync_packet_type;
    float sync_cfo;
    float sync_weight;

    bool got_msg;
    uint8_t msg[SCF_MSG_FEC_MAX];
    size_t msg_len;
    unsigned int outer_fec_errors;
} scf_rx_result;

typedef struct _scf_packet_type {
    int user_len;    /* User payload length in bytes */
    int fec_len;     /* Reed-Solomon codeword length in bytes */
    int duration_ms; /* Filled by scf_packet_init(): airtime in milliseconds */
} scf_packet_type;

/* Always call in the beginning of the program
 * before any other SCF functions. It initializes
 * the packet encoding and decoding tables.
 *
 * `types` is an array of `type_count` packet type definitions.
 * Each type specifies (user_len, fec_len):
 *  - fec_len is the outer RS codeword length in bytes (max 255, RS limit)
 *  - fec_len * SCF_FEC_LEN must be >= SCF_SYNC_LEN, so the encoded message
 *    is not shorter than the sync vector (required for sync/data interleaving)
 *  - user_len must be in [1, 254] and strictly less than fec_len
 *
 * On success, `types[i].duration_ms` is filled in for every type with the
 * airtime in milliseconds, obtained by encoding a dummy packet of that type.
 * The array is therefore not const.
 *
 * Returns false on invalid parameters.
 *
 * `seed` points to `seed_len` bytes of seed material (arbitrary length).
 * It is expanded with SHA-256 using domain-separation info strings.
 */
bool scf_packet_init(const uint8_t *seed, size_t seed_len, scf_packet_type *types, size_t type_count);

/* Low-level API: baseband core (2 ksps complex). No frequency argument. */
void scf_baseband_tx_init(void);
void scf_baseband_rx_init(void);

/* TX: start message transmission (shared by both API levels) */
bool scf_tx_start(uint8_t *msg, size_t msg_len);

/* TX: generate one baseband FSK symbol. Returns false when packet is exhausted. */
bool scf_baseband_tx(float complex out[SCF_BB_SYM_LEN]);

/* RX: decode one baseband FSK symbol. Result is filled according to outcome. */
void scf_baseband_rx(scf_rx_result *result, const float complex in[SCF_BB_SYM_LEN]);

/* High-level API: passband (48 ksps real). Calls the baseband API internally. */
void scf_passband_tx_init(float freq_hz);
void scf_passband_rx_init(float freq_hz);

/* TX: generate one passband FSK symbol. Returns false when packet is exhausted. */
bool scf_passband_tx(float out[SCF_SYM_LEN]);

/* Upconvert one complex baseband symbol to a real passband symbol.
 * Call scf_passband_tx_init() first. */
void scf_passband_upconvert(float out[SCF_SYM_LEN], const float complex in[SCF_BB_SYM_LEN]);

/* RX: decode one passband FSK symbol. Result is filled according to outcome. */
void scf_passband_rx(scf_rx_result *result, const float in[SCF_SYM_LEN]);

#endif
