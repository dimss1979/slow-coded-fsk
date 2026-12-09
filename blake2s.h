#ifndef BLAKE2S_H
#define BLAKE2S_H

#include <stddef.h>
#include <stdint.h>

#define BLAKE2S_DIGEST_SIZE 32

typedef struct {
    uint32_t h[8];
    uint32_t t[2];
    uint8_t buf[64];
    size_t buflen;
} blake2s_ctx;

void blake2s_init(blake2s_ctx *ctx);
void blake2s_update(blake2s_ctx *ctx, const void *data, size_t len);
void blake2s_final(blake2s_ctx *ctx, uint8_t out[BLAKE2S_DIGEST_SIZE]);

void blake2s(const void *data, size_t len, uint8_t out[BLAKE2S_DIGEST_SIZE]);

#endif
