/* Two independent scalar results per call. For the affine case each lane
 * executes three products and three additions, in binary32 store order. */
#include "binary32.h"

#include <inttypes.h>
#include <stdio.h>
#include <time.h>

enum operation { ADD, MULTIPLY, AFFINE };
enum method { CURRENT, WIDE, INTEGER };
typedef struct operands { uint32_t v[7][2]; } operands_t;

static uint32_t next_bits(uint32_t *state)
{
    *state = *state * 1664525u + 1013904223u;
    return *state;
}

static inline uint64_t join(uint32_t x, uint32_t y)
{
    return (uint64_t)x | ((uint64_t)y << 32);
}

static inline word2 load_pair(const uint32_t *p)
{
    const word2 x = {expand32(p[0]), expand32(p[1])};
    return x;
}

X87_INLINE uint32_t current(const operands_t *p, unsigned lane, enum operation op)
{
    float x[7];
    for (unsigned i = 0; i < (op == AFFINE ? 7u : 2u); ++i)
        memcpy(&x[i], &p->v[i][lane], sizeof(float));
    float value;
    if (op == ADD) value = x87_add_float(x[0], x[1]);
    else {
        value = x87_multiply_float(x[0], x[1]);
        if (op == AFFINE) {
            value = x87_add_float(value, x87_multiply_float(x[2], x[3]));
            value = x87_add_float(value, x87_multiply_float(x[4], x[5]));
            value = x87_add_float(value, x[6]);
        }
    }
    uint32_t result;
    memcpy(&result, &value, sizeof(result));
    return result;
}

X87_INLINE uint64_t evaluate(const operands_t *p, enum operation op, enum method method)
{
    if (method == CURRENT) return join(current(p, 0, op), current(p, 1, op));
    uint64_t product;
    if (method == WIDE && op == MULTIPLY && multiply_pair(p->v, &product)) return product;
    const bool integer = method == INTEGER;
    word2 r = binary32(load_pair(p->v[0]), load_pair(p->v[1]), op != ADD, integer);
    if (op == AFFINE) {
        const word2 y = binary32(load_pair(p->v[2]), load_pair(p->v[3]), true, integer);
        const word2 z = binary32(load_pair(p->v[4]), load_pair(p->v[5]), true, integer);
        r = binary32(r, y, false, integer);
        r = binary32(r, z, false, integer);
        r = binary32(r, load_pair(p->v[6]), false, integer);
    }
    return join(pack32(r[0]), pack32(r[1]));
}

/* Compile the same nine kernels for verification and timing. */
typedef uint64_t (*kernel_t)(const operands_t *);
#define KERNEL(name, op, method) \
    static uint64_t name(const operands_t *p) { return evaluate(p, op, method); }

KERNEL(current_add, ADD, CURRENT)
KERNEL(wide_add, ADD, WIDE)
KERNEL(int_add, ADD, INTEGER)
KERNEL(current_mul, MULTIPLY, CURRENT)
KERNEL(wide_mul, MULTIPLY, WIDE)
KERNEL(int_mul, MULTIPLY, INTEGER)
KERNEL(current_affine, AFFINE, CURRENT)
KERNEL(wide_affine, AFFINE, WIDE)
KERNEL(int_affine, AFFINE, INTEGER)
#undef KERNEL

static const kernel_t kernels[][3] = {
    {current_add, wide_add, int_add},
    {current_mul, wide_mul, int_mul},
    {current_affine, wide_affine, int_affine}
};

/* Compare finite operand pairs independently via the extended engine. */
static uint32_t extended(uint32_t a, uint32_t b, enum operation op)
{
    const x87_ctx_t ctx = x87_ctx_make(X87_PREC_64, X87_ROUND_NEAREST);
    float x, y;
    memcpy(&x, &a, sizeof(x));
    memcpy(&y, &b, sizeof(y));
    const x87_float80_t u = x87_from_f32(x), v = x87_from_f32(y);
    const x87_float80_t r = op == ADD ? x87_add(ctx, u, v) : x87_mul(ctx, u, v);
    const float f = x87_to_f32(ctx, r);
    uint32_t bits;
    memcpy(&bits, &f, sizeof(bits));
    return bits;
}

static int verify_points(void)
{
    static const uint32_t edges[] = {
        0, 0x80000000u, 1, 0x007fffffu, 0x00800000u, 0x2bffffffu, 0x2c000000u,
        0x33000000u, 0x33000001u, 0x3f7ffffeu, 0x3f800000u, 0x3f800001u,
        0x537fffffu, 0x53800000u, 0x7f7fffffu, 0x7f800000u, 0x7f800001u, 0xffc12345u
    };
    enum { count = 65536, n = sizeof(edges) / sizeof(edges[0]) };
    /* Opposite overflows must yield the x87 indefinite NaN. The other
     * columns check a product just above a subnormal tie and signed zero. */
    static const uint32_t m0[16] = {
        0x7f7fffffu, 0, 0x80000000u, 0,
        0xff7fffffu, 0, 0x80000000u, 0,
        0, 0x1f800001u, 0x80000000u, 0,
        0, 0, 0x80000000u, 0
    };
    uint32_t p0[3] = {0x40000000u, 0x40000000u, 0x1f800001u};
    transform_point(p0, m0, p0);
    if (p0[0] != 0xffc00000u || p0[1] != 0x00200001u || p0[2] != 0x80000000u) {
        fprintf(stderr, "point boundary failed: %08x %08x %08x\n", p0[0], p0[1], p0[2]);
        return 1;
    }
    /* Each output exercises a different rounding boundary. An unrounded
     * first product leaves -2^-46 in X. Y is a tie above 1, Z is a tie
     * above its odd successor. Keep signaling NaNs out of the unused lane. */
    static const uint32_t rounding[16] = {
        0x3f7ffffeu, 0, 0x3f800000u, 0x7f800001u,
        0xbf800000u, 0x3f800000u, 0, 0x7f800001u,
        0, 0x33800000u, 0x33800000u, 0x7f800001u,
        0, 0, 0, 0x7f800001u
    };
    uint32_t p1[3] = {0x3f800001u, 0x3f800000u, 0x3f800000u};
    transform_point(p1, rounding, p1);
    if (p1[0] != 0 || p1[1] != 0x3f800000u || p1[2] != 0x3f800002u) {
        fprintf(stderr, "point rounding failed: %08x %08x %08x\n", p1[0], p1[1], p1[2]);
        return 1;
    }
    static const uint32_t signs[16] = {
        0x80000000u, 0x3f800000u, 0x3f800000u, 0,
        0x80000000u, 0xbf800000u, 0xb3000001u, 0,
        0x80000000u, 0x80000000u, 0x32800000u, 0,
        0x80000000u, 0x80000000u, 0, 0
    };
    uint32_t p2[3] = {0x3f800000u, 0x3f800000u, 0x3f800000u};
    transform_point(p2, signs, p2);
    if (p2[0] != 0x80000000u || p2[1] != 0 || p2[2] != 0x3f7fffffu) {
        fprintf(stderr, "point cancellation failed: %08x %08x %08x\n", p2[0], p2[1], p2[2]);
        return 1;
    }
    uint32_t seed = 317;
    uint64_t hash = 0;
    for (unsigned i = 0; i < count; ++i) {
        uint32_t data[19], out[4] = {0, 0, 0, 0x12345678u};
        uint32_t *m = data, *v = data + 16;
        for (unsigned j = 0; j < 19; ++j) {
            const uint32_t x = next_bits(&seed);
            if (i % 4u == 0) data[j] = x;
            else if (i % 4u == 1) data[j] = edges[(x >> 8) % n] ^ (x & 0x80000000u);
            else data[j] = (x & 0x807fffffu) | ((88u + (x >> 24) % 79u) << 23);
        }
        if (i % 4u == 3) {
            v[1] = v[0] ^ 0x80000000u;
            m[4] = m[0];
            m[8] = m[12] = 0;
            m[1] = m[5] = m[9] = m[13] = 0x80000000u;
        }
        transform_point(out, m, v);
        for (unsigned c = 0; c < 3; ++c) {
            const operands_t p = {{{m[c], 0}, {v[0], 0}, {m[4 + c], 0}, {v[1], 0},
                                   {m[8 + c], 0}, {v[2], 0}, {m[12 + c], 0}}};
            const uint32_t ref = current(&p, 0, AFFINE);
            if (out[c] != ref) {
                fprintf(stderr, "point=%u column=%u ref=%08x actual=%08x\n", i, c, ref, out[c]);
                return 1;
            }
            hash = hash * 37u + out[c];
        }
        for (unsigned r = 0; r < 4; ++r) m[4 * r + 3] = 0x7f800001u;
        transform_point(v, m, v);
        if (out[3] != 0x12345678u || memcmp(out, v, 3 * sizeof(uint32_t))) {
            fprintf(stderr, "point=%u invalid store or aliasing\n", i);
            return 1;
        }
    }
    printf("points=%u xyz=%016" PRIx64 "\n", count, hash);
    return 0;
}

static int verify(void)
{
    static const uint32_t edges[] = {
        0, 1, 2, 3, 0x003fffffu, 0x00400000u, 0x007fffffu, 0x00800000u, 0x00800001u,
        0x00800003u, 0x00ffffffu, 0x01000000u, 0x1f800000u, 0x20000000u,
        0x32800000u, 0x33000000u, 0x33000001u, 0x337fffffu, 0x33800000u,
        0x33800001u, 0x33c00000u, 0x3effffffu, 0x3f000000u, 0x3f000001u,
        0x3f7fffffu, 0x3f800000u, 0x3f800001u, 0x3f800002u, 0x3fffffffu,
        0x40000000u, 0x7f000000u, 0x7f7fffffu, 0x7f800000u, 0x7f800001u, 0x7fc12345u
    };
    enum { n = sizeof(edges) / sizeof(edges[0]), pairs = 4 * n * n, count = pairs + 262144 };
    /* Lane 0 rounds just above a subnormal midpoint. In lane 1 the first
     * product rounds to 1 before subtracting 1. An FMA would leave -2^-46. */
    static const operands_t boundary = {{
        {0x1f800001u, 0x3f800001u}, {0x1f800001u, 0x3f7ffffeu},
        {0, 0xbf800000u}, {0, 0x3f800000u}, {0, 0}, {0, 0}, {0, 0}
    }};
    for (int method = CURRENT; method <= INTEGER; ++method) {
        if (kernels[MULTIPLY][method](&boundary) != join(0x00200001u, 0x3f800000u) ||
            kernels[AFFINE][method](&boundary) != join(0x00200001u, 0)) {
            fprintf(stderr, "rounding boundary failed: method=%d\n", method);
            return 1;
        }
    }
    /* Both lanes at the limits of the packed product path. */
    static const uint32_t limits[] = {0x1fffffffu, 0x20000000u, 0x20000001u, 0x5effffffu, 0x5f000000u};
    for (unsigned i = 0; i < sizeof(limits) / sizeof(limits[0]); ++i) {
        const operands_t p = {{{limits[i], limits[i] | 0x80000000u}, {limits[i], 0x5effffffu}}};
        if (wide_mul(&p) != current_mul(&p)) {
            fprintf(stderr, "multiply boundary failed: %08x\n", limits[i]);
            return 1;
        }
    }
    uint32_t seed = 19;
    uint64_t hash[3] = {0};
    for (unsigned i = 0; i < count; ++i) {
        operands_t p;
        for (unsigned j = 0; j < 7; ++j) {
            for (unsigned k = 0; k < 2; ++k) {
                uint32_t x = next_bits(&seed);
                if ((i & 3u) == 1u) x = (x & 0x807fffffu) | ((117u + (x >> 24) % 21u) << 23);
                if ((i & 3u) == 2u && !(j & 1u)) x &= 0x807fffffu;
                p.v[j][k] = x;
            }
        }
        if (i < pairs) {
            p.v[0][0] = edges[i % n] | ((i / (n * n)) << 31);
            p.v[1][0] = edges[(i / n) % n] | ((i / (2 * n * n)) << 31);
        }
        if ((i & 3u) == 3u) p.v[1][1] = p.v[0][1] ^ 0x80000000u;
        for (int op = ADD; op <= AFFINE; ++op) {
            const uint64_t ref = kernels[op][CURRENT](&p);
            const uint64_t wide = kernels[op][WIDE](&p);
            const uint64_t integer = kernels[op][INTEGER](&p);
            if (ref != wide || ref != integer) {
                fprintf(stderr, "case=%u op=%d ref=%016" PRIx64 " wide=%016" PRIx64 " int=%016" PRIx64 "\n",
                        i, op, ref, wide, integer);
                for (unsigned j = 0; j < 7; ++j) fprintf(stderr, "%08x %08x\n", p.v[j][0], p.v[j][1]);
                return 1;
            }
            if (op != AFFINE) {
                for (unsigned k = 0; k < 2; ++k) {
                    const uint32_t a = p.v[0][k], b = p.v[1][k];
                    if ((a & 0x7fffffffu) < 0x7f800000u && (b & 0x7fffffffu) < 0x7f800000u &&
                        extended(a, b, (enum operation)op) != (uint32_t)(ref >> (32u * k))) {
                        fprintf(stderr, "extended mismatch: %08x %08x op=%d\n", a, b, op);
                        return 1;
                    }
                }
            }
            hash[op] = hash[op] * 37u + wide;
        }
    }
    printf("cases/op=%u add=%016" PRIx64 " mul=%016" PRIx64 " affine=%016" PRIx64 "\n",
           2u * count, hash[0], hash[1], hash[2]);
    return 0;
}

static int benchmark(void)
{
    enum { size = 256, batches = 8192, lanes = 2 * size * batches };
    static const char *const names[] = {"add", "mul", "affine"};
    static const char *const methods[] = {"current", "wide", "integer"};
    operands_t data[size];
    uint32_t seed = 123;
    for (unsigned i = 0; i < size; ++i)
        for (unsigned j = 0; j < 7; ++j)
            for (unsigned k = 0; k < 2; ++k) {
                const uint32_t x = next_bits(&seed);
                data[i].v[j][k] = (x & 0x807fffffu) | ((121u + (x >> 24) % 13u) << 23);
            }
    puts("operation,method,ns_per_lane,checksum");
    for (int op = ADD; op <= AFFINE; ++op) {
        uint64_t expected = 0;
        for (int method = CURRENT; method <= INTEGER; ++method) {
            const kernel_t run = kernels[op][method];
            const clock_t start = clock();
            uint64_t hash = 0;
            for (unsigned batch = 0; batch < batches; ++batch) {
                for (unsigned i = 0; i < size; ++i) {
                    const operands_t *p = &data[(i + batch) % size];
                    hash = hash * 37u + run(p);
                }
            }
            const clock_t elapsed = clock() - start;
            if (elapsed <= 0) return 1;
            const uint64_t ps = (uint64_t)elapsed * UINT64_C(1000000000000) / CLOCKS_PER_SEC / lanes;
            printf("%s,%s,%" PRIu64 ".%03u,%016" PRIx64 "\n", names[op], methods[method],
                   ps / 1000u, (unsigned)(ps % 1000u), hash);
            if (method == CURRENT) expected = hash;
            else if (hash != expected) return 1;
        }
    }
    return 0;
}

int main(int argc, char **argv)
{
    if (argc == 1) return verify() || verify_points();
    if (argc == 2 && !strcmp(argv[1], "--bench")) return benchmark();
    return 2;
}
