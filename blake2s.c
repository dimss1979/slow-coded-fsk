#include <stddef.h>
#include <stdint.h>
#include <string.h>

#include "blake2s.h"

static const uint32_t blake2s_iv[8] = {
    0x6A09E667UL, 0xBB67AE85UL, 0x3C6EF372UL, 0xA54FF53AUL,
    0x510E527FUL, 0x9B05688CUL, 0x1F83D9ABUL, 0x5BE0CD19UL
};

static const uint8_t blake2s_sigma[10][16] = {
    { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9,10,11,12,13,14,15},
    {14,10, 4, 8, 9,15,13, 6, 1,12, 0, 2,11, 7, 5, 3},
    {11, 8,12, 0, 5, 2,15,13,10,14, 3, 6, 7, 1, 9, 4},
    { 7, 9, 3, 1,13,12,11,14, 2, 6, 5,10, 4, 0,15, 8},
    { 9, 0, 5, 7, 2, 4,10,15,14, 1,11,12, 6, 8, 3,13},
    { 2,12, 6,10, 0,11, 8, 3, 4,13, 7, 5,15,14, 1, 9},
    {12, 5, 1,15,14,13, 4,10, 0, 7, 6, 3, 9, 2, 8,11},
    {13,11, 7,14,12, 1, 3, 9, 5, 0,15, 4, 8, 6, 2,10},
    { 6,15,14, 9,11, 3, 0, 8,12, 2,13, 7, 1, 4,10, 5},
    {10, 2, 8, 4, 7, 6, 1, 5,15,11, 9,14, 3,12,13, 0}
};

static uint32_t rotr32(uint32_t x, unsigned n)
{
    return (x >> n) | (x << (32 - n));
}

static uint32_t load32(const uint8_t *p)
{
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

static void store32(uint8_t *p, uint32_t v)
{
    p[0] = (uint8_t)(v & 0xFF);
    p[1] = (uint8_t)((v >> 8) & 0xFF);
    p[2] = (uint8_t)((v >> 16) & 0xFF);
    p[3] = (uint8_t)((v >> 24) & 0xFF);
}

static void blake2s_g(uint32_t v[16], int a, int b, int c, int d, uint32_t x, uint32_t y)
{
    v[a] = v[a] + v[b] + x;
    v[d] = rotr32(v[d] ^ v[a], 16);
    v[c] = v[c] + v[d];
    v[b] = rotr32(v[b] ^ v[c], 12);
    v[a] = v[a] + v[b] + y;
    v[d] = rotr32(v[d] ^ v[a], 8);
    v[c] = v[c] + v[d];
    v[b] = rotr32(v[b] ^ v[c], 7);
}

static void blake2s_compress(blake2s_ctx *ctx, const uint8_t block[64], uint32_t inc, int last)
{
    uint32_t m[16];
    uint32_t v[16];
    size_t i;

    for (i = 0; i < 16; i++)
        m[i] = load32(block + i * 4);

    for (i = 0; i < 8; i++)
        v[i] = ctx->h[i];
    for (i = 0; i < 8; i++)
        v[i + 8] = blake2s_iv[i];

    ctx->t[0] += inc;
    if (ctx->t[0] < inc)
        ctx->t[1]++;

    v[12] ^= ctx->t[0];
    v[13] ^= ctx->t[1];
    if (last)
        v[14] = ~v[14];

    for (i = 0; i < 10; i++) {
        const uint8_t *s = blake2s_sigma[i];
        blake2s_g(v, 0, 4,  8, 12, m[s[0]],  m[s[1]]);
        blake2s_g(v, 1, 5,  9, 13, m[s[2]],  m[s[3]]);
        blake2s_g(v, 2, 6, 10, 14, m[s[4]],  m[s[5]]);
        blake2s_g(v, 3, 7, 11, 15, m[s[6]],  m[s[7]]);
        blake2s_g(v, 0, 5, 10, 15, m[s[8]],  m[s[9]]);
        blake2s_g(v, 1, 6, 11, 12, m[s[10]], m[s[11]]);
        blake2s_g(v, 2, 7,  8, 13, m[s[12]], m[s[13]]);
        blake2s_g(v, 3, 4,  9, 14, m[s[14]], m[s[15]]);
    }

    for (i = 0; i < 8; i++)
        ctx->h[i] ^= v[i] ^ v[i + 8];
}

void blake2s_init(blake2s_ctx *ctx)
{
    size_t i;
    for (i = 0; i < 8; i++)
        ctx->h[i] = blake2s_iv[i];
    /* Parameter block: digest_length=32, key_length=0, fanout=1, depth=1 */
    ctx->h[0] ^= 0x01010000 ^ BLAKE2S_DIGEST_SIZE;
    ctx->t[0] = 0;
    ctx->t[1] = 0;
    ctx->buflen = 0;
    memset(ctx->buf, 0, sizeof(ctx->buf));
}

void blake2s_update(blake2s_ctx *ctx, const void *data, size_t len)
{
    const uint8_t *p = (const uint8_t *)data;

    if (len == 0)
        return;

    /* If there is buffered data, fill the block and compress if more follows. */
    if (ctx->buflen > 0) {
        size_t space = 64 - ctx->buflen;
        if (len > space) {
            memcpy(ctx->buf + ctx->buflen, p, space);
            blake2s_compress(ctx, ctx->buf, 64, 0);
            ctx->buflen = 0;
            p += space;
            len -= space;
        } else {
            memcpy(ctx->buf + ctx->buflen, p, len);
            ctx->buflen += len;
            return;
        }
    }

    /* Compress full blocks directly from input, leaving the last block buffered. */
    while (len > 64) {
        blake2s_compress(ctx, p, 64, 0);
        p += 64;
        len -= 64;
    }

    memcpy(ctx->buf, p, len);
    ctx->buflen = len;
}

void blake2s_final(blake2s_ctx *ctx, uint8_t out[BLAKE2S_DIGEST_SIZE])
{
    size_t i;
    memset(ctx->buf + ctx->buflen, 0, 64 - ctx->buflen);
    blake2s_compress(ctx, ctx->buf, (uint32_t)ctx->buflen, 1);
    for (i = 0; i < 8; i++)
        store32(out + i * 4, ctx->h[i]);
}

void blake2s(const void *data, size_t len, uint8_t out[BLAKE2S_DIGEST_SIZE])
{
    blake2s_ctx ctx;
    blake2s_init(&ctx);
    blake2s_update(&ctx, data, len);
    blake2s_final(&ctx, out);
}
