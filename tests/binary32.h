/* Experimental RN-even binary32 arithmetic and point transforms. Keep
 * rounded values in binary64 encoding between instructions. */
#ifndef LIBX87_TEST_BINARY32_H
#define LIBX87_TEST_BINARY32_H

#include <libx87/x87.h>
#include <float.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>
#if defined(__AVX2__)
#include <immintrin.h>
#endif

_Static_assert(sizeof(float) == 4 && sizeof(double) == 8 && FLT_RADIX == 2 &&
               FLT_MANT_DIG == 24 && DBL_MANT_DIG == 53, "Requires binary32 and binary64");

typedef uint64_t word2 __attribute__((vector_size(16)));
typedef double real2 __attribute__((vector_size(16)));

#define SIGN64 UINT64_C(0x8000000000000000)
#define EXP64  UINT64_C(0x7ff0000000000000)
/* Apply the same exponent bias to all encodings. Infinity and NaN payloads
 * then have exponent +128, finite even if evaluated speculatively. */
#define INF32_WIDE (UINT64_C(1151) << 52)
#define UNIT64 UINT64_C(0x0010000000000000)
#define FRAC64 (UNIT64 - 1)

static inline word2 select_bits(word2 mask, word2 a, word2 b)
{
    return (a & mask) | (b & ~mask);
}

static inline uint64_t expand32(uint32_t x)
{
    const uint64_t sign = (uint64_t)(x >> 31) << 63;
    const uint32_t m = x & 0x7fffffffu;
    if (m < 0x00800000u) {
        if (!m) return sign;
        const unsigned shift = (unsigned)__builtin_clz(m) - 8u;
        return sign | (((uint64_t)(896u - shift) << 52) + ((uint64_t)m << (29u + shift)));
    }
    return sign | (((uint64_t)m << 29) + (UINT64_C(896) << 52));
}

static inline uint32_t pack32(uint64_t x)
{
    const uint32_t sign = (uint32_t)(x >> 63) << 31;
    const uint64_t m = x & ~SIGN64;
    const unsigned e = (unsigned)(m >> 52);
    if (e < 897u) {
        if (!e) return sign;
        return sign | (uint32_t)(((m & FRAC64) | UNIT64) >> (926u - e));
    }
    return sign | ((uint32_t)(m >> 29) - (896u << 23));
}

/* Round directly to multiples of 2^-149. Rounding to 24 bits first
 * would double-round some products just below the normal boundary. */
static inline uint64_t round_tiny(uint64_t x)
{
    const unsigned e = (unsigned)((x & ~SIGN64) >> 52);
    if (e < 873u) return x & SIGN64;
    const unsigned shift = 926u - e;
    const uint64_t sig = (x & FRAC64) | UNIT64;
    const uint64_t half = UINT64_C(1) << (shift - 1u);
    const uint64_t rounded = (sig + half - 1u + ((sig >> shift) & 1u)) >> shift;
    return (x & SIGN64) | expand32((uint32_t)rounded);
}

static inline word2 round_normal(word2 x)
{
    return (x + 0x0fffffffu + ((x >> 29) & 1u)) & ~UINT64_C(0x1fffffff);
}

static inline word2 round32(word2 x)
{
    const word2 m = x & ~SIGN64;
    const word2 rounded = round_normal(m);
    const word2 overflow = (word2)(rounded >= INF32_WIDE);
    word2 result = (x & SIGN64) | select_bits(overflow, (word2){INF32_WIDE, INF32_WIDE}, rounded);
    const word2 tiny = (word2)(m < (UINT64_C(897) << 52)) & (word2)(m != 0u);
    if (tiny[0]) result[0] = round_tiny(x[0]);
    if (tiny[1]) result[1] = round_tiny(x[1]);
    return result;
}

/* At most 48 significant bits in a product. An exponent gap of 26 or
 * more cannot change the nearest binary32, even below a power of two.
 * Zero the negligible term before adding so the hardware sum is exact. */
X87_INLINE word2 exact_binary64(word2 a, word2 b, bool multiply, bool fix_zero)
{
    /* Keep the unmasked operands exclusive to the product. If the compiler
     * evaluates both operations, even the unused sum must be exact. */
    if (multiply) return (word2)((real2)a * (real2)b);

    const word2 ea = a & EXP64, eb = b & EXP64;
    const uint64_t gap = UINT64_C(26) << 52;
    a &= (word2)((real2)(ea + gap) > (real2)eb);
    b &= (word2)((real2)(eb + gap) > (real2)ea);
    const real2 z = (real2)a + (real2)b;
    word2 bits = (word2)z;
    if (fix_zero) {
        /* Downward host rounding can make exact cancellation negative. */
        bits = select_bits((word2)(z == (real2){0.0, 0.0}), a & b & SIGN64, bits);
    }
    return bits;
}

typedef uint32_t pair32 __attribute__((vector_size(8)));
typedef uint32_t quad32 __attribute__((vector_size(16)));

static inline word2 expand_magnitudes(pair32 m)
{
    return (__builtin_convertvector(m, word2) << 29) + (UINT64_C(896) << 52);
}

/* Exponents [-63, 62] guarantee a normal product, including a possible
 * rounding carry. Pack the rounded magnitude and XOR the signs only once. */
static inline bool multiply_pair(const uint32_t values[2][2], uint64_t *out)
{
    quad32 v;
    memcpy(&v, values, sizeof(v));
    const quad32 m = v & 0x7fffffffu;
    const quad32 outside = (quad32)(m - 0x20000000u >= 0x3f000000u);
    const word2 reject = (word2)outside;
    if (reject[0] | reject[1]) return false;

    const pair32 a = {m[0], m[1]}, b = {m[2], m[3]};
    const word2 p = exact_binary64(expand_magnitudes(a), expand_magnitudes(b), true, false);
    const word2 r = round_normal(p) >> 29;
    const pair32 sign = {(v[0] ^ v[2]) & 0x80000000u, (v[1] ^ v[3]) & 0x80000000u};
    const pair32 result = sign | (__builtin_convertvector(r, pair32) - (896u << 23));
    *out = (uint64_t)result[0] | ((uint64_t)result[1] << 32);
    return true;
}

static inline word2 integer_product(word2 a, word2 b)
{
    const word2 ma = a & ~SIGN64, mb = b & ~SIGN64;
    const word2 product = (((ma & FRAC64) | UNIT64) >> 29) * (((mb & FRAC64) | UNIT64) >> 29);
    const word2 carry = product >> 47;
    const word2 e = (ma >> 52) + (mb >> 52) - 1024u + carry;
    const word2 sig = select_bits((word2)(carry != 0u), product << 5, product << 6);
    const word2 nonzero = (word2)(ma != 0u) & (word2)(mb != 0u);
    return ((a ^ b) & SIGN64) | (((e << 52) + sig) & nonzero);
}

static inline word2 integer_sum(word2 a, word2 b)
{
    const word2 swap = (word2)((a & ~SIGN64) < (b & ~SIGN64));
    const word2 hi = select_bits(swap, b, a), lo = select_bits(swap, a, b);
    const word2 exp = (hi & EXP64) >> 52;
    const word2 gap = exp - ((lo & EXP64) >> 52);
    const word2 big = ((hi & FRAC64) | UNIT64) & (word2)(exp != 0u);
    const word2 small_sig = ((lo & FRAC64) | UNIT64) & (word2)(gap < 26u) & (word2)((lo & ~SIGN64) != 0u);
    const word2 aligned = small_sig >> (gap & 63u);
    const word2 sum = select_bits((word2)((a ^ b) >= SIGN64), big - aligned, big + aligned);
    /* Normalize the carry or the leading zeros left after cancellation. */
    const word2 shift = {(unsigned)__builtin_clzll(sum[0] | 1u) - 10u,
                         (unsigned)__builtin_clzll(sum[1] | 1u) - 10u};
    const word2 magnitude = ((exp - shift) << 52) + ((sum << shift) >> 1);
    return select_bits((word2)(sum == 0u), a & b & SIGN64, (hi & SIGN64) | magnitude);
}

static inline uint64_t special32(uint64_t a, uint64_t b, bool multiply)
{
    const uint64_t ma = a & ~SIGN64, mb = b & ~SIGN64;
    const uint64_t quiet = UNIT64 >> 1;
    if (ma > INF32_WIDE || mb > INF32_WIDE) return (ma > INF32_WIDE ? a : b) | quiet;
    if (multiply) {
        if (ma && mb) return ((a ^ b) & SIGN64) | INF32_WIDE;
    } else if (ma != mb || a == b) {
        return ma == INF32_WIDE ? a : b;
    }
    return SIGN64 | INF32_WIDE | quiet;
}

X87_INLINE word2 binary32(word2 a, word2 b, bool multiply, bool integer)
{
    const word2 special = (word2)((a & ~SIGN64) >= INF32_WIDE) | (word2)((b & ~SIGN64) >= INF32_WIDE);
    word2 result = round32(integer ? (multiply ? integer_product(a, b) : integer_sum(a, b))
                                  : exact_binary64(a, b, multiply, true));
    if (special[0]) result[0] = special32(a[0], b[0], multiply);
    if (special[1]) result[1] = special32(a[1], b[1], multiply);
    return result;
}

/* A point is three words. The matrix has four rows of four words.
 * Only columns 0..2 participate in the transform. */
static inline quad32 outside_point_range(quad32 x)
{
    const quad32 m = x & 0x7fffffffu;
    return (quad32)(m != 0u) & (quad32)(m - 0x2c000000u >= 0x27800000u);
}

typedef float float_pair __attribute__((vector_size(8)));

X87_INLINE word2 point_operand(pair32 x, bool bounded)
{
    if (bounded) return (word2)__builtin_convertvector((float_pair)x, real2);
    return (word2){expand32(x[0]), expand32(x[1])};
}

X87_INLINE word2 point_step(word2 a, word2 b, bool multiply, bool bounded)
{
    if (!bounded) return binary32(a, b, multiply, false);
    return round_normal(exact_binary64(a, b, multiply, false));
}

X87_INLINE void transform_columns(uint32_t out[3], const uint32_t m[16],
                                  const uint32_t in[3], bool bounded)
{
    word2 v[3];
    for (unsigned i = 0; i < 3; ++i)
        v[i] = point_operand((pair32){in[i], in[i]}, bounded);

    for (unsigned c = 0; c < 3; c += 2) {
        word2 row[4];
        for (unsigned i = 0; i < 4; ++i) {
            const uint32_t *p = &m[4 * i + c];
            row[i] = point_operand((pair32){p[0], c == 0 ? p[1] : p[0]}, bounded);
        }
        const word2 x = point_step(row[0], v[0], true, bounded);
        const word2 y = point_step(row[1], v[1], true, bounded);
        const word2 z = point_step(row[2], v[2], true, bounded);
        word2 sum = point_step(x, y, false, bounded);
        sum = point_step(sum, z, false, bounded);
        sum = point_step(sum, row[3], false, bounded);
        if (bounded) {
            /* No underflow here. The sum can be -0 only if all four
             * terms are -0, so correct the sign just once after cancellation. */
            const word2 zero = (word2)((real2)sum == (real2){0.0, 0.0});
            sum = select_bits(zero, x & y & z & row[3] & SIGN64, sum);
            const pair32 bits = (pair32)__builtin_convertvector((real2)sum, float_pair);
            out[c] = bits[0];
            if (c == 0) out[1] = bits[1];
        } else {
            out[c] = pack32(sum[0]);
            if (c == 0) out[1] = pack32(sum[1]);
        }
    }
}

#if defined(__AVX2__) || defined(__aarch64__)
/* AVX2 holds all four doubles in one register. AArch64 uses two
 * independent NEON registers. The fourth matrix column is never used. */
typedef float real32x4 __attribute__((vector_size(16)));

/* Clear W before widening, even if it contains a signaling NaN. */
static inline real32x4 point_row(const uint32_t *p)
{
    quad32 row;
    memcpy(&row, p, sizeof(row));
    row &= (quad32){UINT32_MAX, UINT32_MAX, UINT32_MAX, 0};
    return (real32x4)row;
}

typedef double real4 __attribute__((vector_size(32)));
typedef uint64_t word4 __attribute__((vector_size(32)));
typedef int64_t delta4 __attribute__((vector_size(32)));

/* Round four exact results in parallel. Keep the binary64 exponent so
 * the next operation needs neither a store nor another conversion. */
X87_INLINE void round_point_terms(word4 *bits)
{
    const word4 x = *bits;
    *bits = (x + 0x0fffffffu + ((x >> 29) & 1u)) & ~UINT64_C(0x1fffffff);
}

/* Widen only after checking the complete point. All conversions are exact. */
X87_INLINE void transform_bounded(uint32_t out[3], const uint32_t m[16], const uint32_t in[3])
{
    const real32x4 xyz = (real32x4)(quad32){in[0], in[1], in[2], 0};
    word4 term[4];
    for (unsigned i = 0; i < 4; ++i) {
        const real32x4 row = point_row(m + 4 * i);
#if defined(__AVX2__)
        const real4 wide = _mm256_cvtps_pd(row);
#else
        const real4 wide = __builtin_convertvector(row, real4);
#endif
        term[i] = (word4)wide;
    }
    for (unsigned i = 0; i < 3; ++i) {
        term[i] = (word4)((real4)term[i] * (double)xyz[i]);
        round_point_terms(&term[i]);
    }
    /* A single signed exponent difference selects both operands.
     * Removing a term 26 bits smaller keeps the binary64 add exact. */
    word4 sum = term[0];
    for (unsigned i = 1; i < 4; ++i) {
        const int64_t gap = INT64_C(26) << 52;
        const delta4 diff = (delta4)((sum & EXP64) - (term[i] & EXP64));
        const word4 a = sum & (word4)(diff > -gap);
        const word4 b = term[i] & (word4)(diff < gap);
        sum = (word4)((real4)a + (real4)b);
        round_point_terms(&sum);
    }
    /* Cancellation may produce -0 in downward rounding. With no
     * underflow, only four negative zeros may yield a negative zero. */
    const word4 zero = (word4)((sum & ~SIGN64) == 0u);
    sum &= ~zero | (term[0] & term[1] & term[2] & term[3]);
    const real32x4 result = __builtin_convertvector((real4)sum, real32x4);
    memcpy(out, &result, 3 * sizeof(uint32_t));
}

#else
/* Keep float conversions behind the range check. Widening normal inputs
 * and narrowing already rounded results are exact in all rounding modes. */
static __attribute__((noinline)) void transform_bounded(uint32_t out[3], const uint32_t m[16], const uint32_t in[3])
{
    transform_columns(out, m, in, true);
}
#endif

static __attribute__((noinline)) void transform_full(uint32_t out[3], const uint32_t m[16], const uint32_t in[3])
{
    transform_columns(out, m, in, false);
}

static inline void transform_point(uint32_t out[3], const uint32_t m[16], const uint32_t in[3])
{
    /* Nonzero inputs in [2^-39, 2^40) give rounded products divisible by
     * 2^-101. Sums stay on this grid even with cancellation, and below 2^83.
     * Hence every intermediate is normal or zero. */
    quad32 reject = outside_point_range((quad32){in[0], in[1], in[2], 0});
    for (unsigned i = 0; i < 4; ++i) {
        quad32 row;
        memcpy(&row, m + 4 * i, sizeof(row));
        reject |= outside_point_range(row);
    }
    if (reject[0] | reject[1] | reject[2])
        transform_full(out, m, in);
    else
        transform_bounded(out, m, in);
}

#endif /* LIBX87_TEST_BINARY32_H */
