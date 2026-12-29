/* libx87/detail/fast.h -- Inline integer fast paths for nearest-even
 * x87 arithmetic and all four store rounding modes on normals and zeros.
 *
 * Included by <libx87/x87.h> after x87_float80_t is defined.
 * Each helper returns true if it handled the operation exactly (setting
 * *inexact_out when non-NULL and a non-zero remainder was rounded), or false
 * for any operand/result outside the normal/zero domain so the caller falls
 * back to the general implementation.
 */
#ifndef LIBX87_DETAIL_FAST_H
#define LIBX87_DETAIL_FAST_H

#include <stdbool.h>
#include <stdint.h>
#include <string.h>

#if defined(_MSC_VER)
#include <intrin.h>
#endif

typedef struct x87_fast_u128 {
    uint64_t hi;
    uint64_t lo;
} x87_fast_u128_t;

X87_INLINE x87_fast_u128_t x87_fast_u128_make(uint64_t hi, uint64_t lo)
{
    x87_fast_u128_t r;
    r.hi = hi;
    r.lo = lo;
    return r;
}

X87_INLINE x87_fast_u128_t x87_fast_mul64(uint64_t a, uint64_t b)
{
#if defined(_MSC_VER) && defined(_M_X64)
    x87_fast_u128_t r;
    r.lo = _umul128(a, b, &r.hi);
    return r;
#elif defined(__SIZEOF_INT128__) && (defined(__x86_64__) || defined(__aarch64__))
    __extension__ typedef unsigned __int128 x87_u128_native;
    const x87_u128_native p = (x87_u128_native)a * (x87_u128_native)b;
    return x87_fast_u128_make((uint64_t)(p >> 64), (uint64_t)p);
#else
    const uint64_t a_lo = (uint32_t)a, a_hi = a >> 32;
    const uint64_t b_lo = (uint32_t)b, b_hi = b >> 32;
    const uint64_t ll = a_lo * b_lo, lh = a_lo * b_hi, hl = a_hi * b_lo, hh = a_hi * b_hi;
    const uint64_t mid = (ll >> 32) + (uint32_t)lh + (uint32_t)hl;
    return x87_fast_u128_make(hh + (lh >> 32) + (hl >> 32) + (mid >> 32),
                              (mid << 32) | (uint32_t)ll);
#endif
}

X87_INLINE int x87_fast_clz64(uint64_t v) /* v != 0 */
{
#if defined(_MSC_VER) && defined(_M_X64)
    unsigned long idx;
    _BitScanReverse64(&idx, v);
    return 63 - (int)idx;
#elif defined(_MSC_VER)
    unsigned long idx;
    if (_BitScanReverse(&idx, (unsigned long)(v >> 32))) return 31 - (int)idx;
    _BitScanReverse(&idx, (unsigned long)v);
    return 63 - (int)idx;
#elif defined(__GNUC__) || defined(__clang__)
    return __builtin_clzll(v);
#else
    int n = 0;
    while ((v & (UINT64_C(1) << 63)) == 0u) {
        v <<= 1;
        ++n;
    }
    return n;
#endif
}

/* (hi:lo) / divisor where (divisor >> 63) == 1 and hi < divisor.
 * Exact 64-bit quotient and remainder under all host FP rounding modes. */
X87_INLINE uint64_t x87_fast_div128(uint64_t hi, uint64_t lo, uint64_t divisor,
                                       uint64_t *rem_out)
{
#if defined(_MSC_VER) && !defined(__clang__) && defined(_M_X64) && _MSC_VER >= 1920
    return _udiv128(hi, lo, divisor, rem_out);
#elif (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
    uint64_t q, r;
    __asm__("divq %4" : "=a"(q), "=d"(r) : "a"(lo), "d"(hi), "rm"(divisor));
    *rem_out = r;
    return q;
#else
    /* Two 64/32 steps with 32-bit digits (Knuth Algorithm D). */
    const uint64_t base = UINT64_C(1) << 32;
    const uint64_t d1 = divisor >> 32;
    const uint64_t d0 = divisor & UINT64_C(0xffffffff);
    const uint64_t n1 = lo >> 32;
    const uint64_t n0 = lo & UINT64_C(0xffffffff);
    uint64_t q1 = hi / d1;
    uint64_t rhat = hi - q1 * d1;
    while (q1 >= base || q1 * d0 > (rhat << 32) + n1) {
        --q1;
        rhat += d1;
        if (rhat >= base) break;
    }
    const uint64_t partial = (hi << 32) + n1 - q1 * divisor;
    uint64_t q0 = partial / d1;
    rhat = partial - q0 * d1;
    while (q0 >= base || q0 * d0 > (rhat << 32) + n0) {
        --q0;
        rhat += d1;
        if (rhat >= base) break;
    }
    *rem_out = (partial << 32) + n0 - q0 * divisor;
    return (q1 << 32) | q0;
#endif
}

X87_INLINE x87_fast_u128_t x87_fast_shr_jam(x87_fast_u128_t v, int count)
{
    if (count == 0) return v;
    if (count < 64) {
        return x87_fast_u128_make(
            v.hi >> count,
            (v.lo >> count) | (v.hi << (64 - count)) |
            (uint64_t)((v.lo << (64 - count)) != 0u));
    }
    if (count == 64) {
        return x87_fast_u128_make(0u, v.hi | (uint64_t)(v.lo != 0u));
    }
    if (count < 128) {
        return x87_fast_u128_make(
            0u,
            (v.hi >> (count - 64)) |
            (uint64_t)(((v.hi << (128 - count)) | v.lo) != 0u));
    }
    return x87_fast_u128_make(0u, (uint64_t)((v.hi | v.lo) != 0u));
}

/* condition ? yes : no without a jump, for conditions that are close to random.
 * MSVC makes jumps of most selections; GCC and Clang do better with one. */
X87_INLINE uint64_t x87_fast_select(bool condition, uint64_t yes, uint64_t no)
{
#if defined(_MSC_VER) && !defined(__clang__)
    return no ^ ((yes ^ no) & (0u - (uint64_t)condition));
#else
    return condition ? yes : no;
#endif
}

X87_INLINE bool x87_fast_is_normal(x87_float80_t v)
{
    return (unsigned)((v.se & 0x7fffu) - 1u) < 0x7ffeu && (v.sig >> 63) != 0u;
}

X87_INLINE bool x87_fast_is_zero(x87_float80_t v)
{
    return (v.se & 0x7fffu) == 0u && v.sig == 0u;
}

X87_INLINE bool x87_fast_is_simple(x87_float80_t v)
{
    return x87_fast_is_normal(v) || x87_fast_is_zero(v);
}

X87_INLINE bool x87_fast_round_pack(unsigned prec, unsigned sign, int exp, uint64_t sig, uint64_t rest,
                                    x87_float80_t *out, bool *inexact_out)
{
    if (exp <= 0) return false;
    if (prec == X87_PREC_64) {
        const uint64_t half = UINT64_C(1) << 63;
        sig += (uint64_t)(rest > half) | ((uint64_t)(rest == half) & sig);
    } else {
        /* Round the full product or aligned sum once. The lower word breaks
         * ties even when the high word ends exactly on a midpoint. */
        if (prec != X87_PREC_24 && prec != X87_PREC_53) return false;
        const uint64_t unit = UINT64_C(1) << (64u - prec);
        const uint64_t mask = unit - 1u;
        const uint64_t up = (uint64_t)((sig & unit) != 0u) | (uint64_t)(rest != 0u);
        rest |= sig & mask;
        sig = (sig + (mask >> 1) + up) & ~mask;
    }
    const uint64_t carry = (uint64_t)(sig == 0u);
    sig |= carry << 63;
    exp += (int)carry;
    if (exp >= 0x7fff) return false;
    out->sig = sig;
    out->se = (uint16_t)((unsigned)exp | (sign << 15));
    if (inexact_out && rest != 0u) *inexact_out = true;
    return true;
}

/* Test the exponent before the fraction. Clang can turn a test of all
 * magnitude bits against zero into a floating comparison affected by DAZ. */
X87_INLINE bool x87_fast_load_f32(float v, x87_float80_t *out)
{
    uint32_t bits;
    memcpy(&bits, &v, sizeof(bits));
    const uint32_t exp = (bits >> 23) & 0xffu;
    if (exp == 0u) {
        if ((bits & 0x7fffffu) != 0u) return false;
        out->sig = 0u;
        out->se = (uint16_t)((bits >> 31) << 15);
        return true;
    }
    if (exp == 0xffu) return false;
    out->sig = (uint64_t)((bits & 0x7fffffu) | 0x800000u) << 40;
    out->se = (uint16_t)((exp - 127u + 0x3fffu) | ((bits >> 31) << 15));
    return true;
}

X87_INLINE bool x87_fast_load_f64(double v, x87_float80_t *out)
{
    uint64_t bits;
    memcpy(&bits, &v, sizeof(bits));
    const uint32_t exp = (uint32_t)((bits >> 52) & 0x7ffu);
    if (exp == 0u) {
        if ((bits & UINT64_C(0x000fffffffffffff)) != 0u) return false;
        out->sig = 0u;
        out->se = (uint16_t)((bits >> 63) << 15);
        return true;
    }
    if (exp == 0x7ffu) return false;
    out->sig = ((bits & UINT64_C(0xfffffffffffff)) | (UINT64_C(1) << 52)) << 11;
    out->se = (uint16_t)((exp - 1023u + 0x3fffu) | (uint32_t)((bits >> 63) << 15));
    return true;
}

X87_INLINE bool x87_fast_narrow(uint8_t round, x87_float80_t v, int bits, int bias, int maximum,
                                uint64_t *mantissa_out, int *exp_out, bool *inexact_out)
{
    if (!x87_fast_is_normal(v)) return false;
    int biased = (int)(v.se & 0x7fffu) - 0x3fff + bias;
    if (biased <= 0) return false;
    uint64_t kept = v.sig >> (64 - bits);
    const uint64_t rest = v.sig << bits;
    if (round == X87_ROUND_NEAREST) {
        const uint64_t half = UINT64_C(1) << 63;
        kept += (uint64_t)(rest > half) | ((uint64_t)(rest == half) & kept);
    } else if (rest != 0u && round == ((v.se & 0x8000u) ? X87_ROUND_DOWN : X87_ROUND_UP)) {
        ++kept;
    }
    if (kept >> bits) {
        kept >>= 1;
        ++biased;
    }
    if (biased >= maximum) return false;
    *mantissa_out = kept;
    *exp_out = biased;
    if (inexact_out && rest != 0u) *inexact_out = true;
    return true;
}

X87_INLINE bool x87_fast_store_f32(uint8_t round, x87_float80_t v, float *out, bool *inexact_out)
{
    if (x87_fast_is_zero(v)) {
        const uint32_t bits = (uint32_t)(v.se >> 15) << 31;
        memcpy(out, &bits, sizeof(bits));
        return true;
    }
    uint64_t mantissa;
    int exp;
    if (!x87_fast_narrow(round, v, 24, 127, 0xff, &mantissa, &exp, inexact_out)) return false;
    const uint32_t bits = ((uint32_t)(v.se >> 15) << 31) |
                          ((uint32_t)exp << 23) |
                          (uint32_t)(mantissa & 0x7fffffu);
    memcpy(out, &bits, sizeof(bits));
    return true;
}

X87_INLINE bool x87_fast_store_f64(uint8_t round, x87_float80_t v, double *out, bool *inexact_out)
{
    if (x87_fast_is_zero(v)) {
        const uint64_t bits = (uint64_t)(v.se >> 15) << 63;
        memcpy(out, &bits, sizeof(bits));
        return true;
    }
    uint64_t mantissa;
    int exp;
    if (!x87_fast_narrow(round, v, 53, 1023, 0x7ff, &mantissa, &exp, inexact_out)) return false;
    const uint64_t bits = ((uint64_t)(v.se >> 15) << 63) |
                          ((uint64_t)exp << 52) |
                          (mantissa & UINT64_C(0xfffffffffffff));
    memcpy(out, &bits, sizeof(bits));
    return true;
}

/* The leading bit of a product is in position 126 or 127. */
X87_INLINE bool x87_fast_normalize(unsigned prec, unsigned sign, int exp, uint64_t hi, uint64_t lo,
                                   x87_float80_t *out, bool *inexact_out)
{
    const unsigned carry = (unsigned)(hi >> 63);
    const uint64_t sig = x87_fast_select(carry != 0u, hi, (hi << 1) | (lo >> 63));
    const uint64_t rest = x87_fast_select(carry != 0u, lo, lo << 1);
    return x87_fast_round_pack(prec, sign, exp + (int)carry, sig, rest, out, inexact_out);
}

X87_INLINE bool x87_fast_add(unsigned prec, x87_float80_t a, x87_float80_t b, unsigned neg_b,
                             x87_float80_t *out, bool *inexact_out)
{
    const uint16_t a_se = a.se;
    const uint16_t b_se = (uint16_t)(b.se ^ (neg_b << 15));
    if (!x87_fast_is_normal(a) || !x87_fast_is_normal(b)) {
        if (!x87_fast_is_simple(a) || !x87_fast_is_simple(b)) return false;
        if (x87_fast_is_zero(a) && x87_fast_is_zero(b)) {
            out->sig = 0u;
            out->se = (uint16_t)(a_se & b_se & 0x8000u);
            return true;
        }
        /* Adding zero still rounds an extended operand to the selected precision. */
        const uint16_t se = a.sig ? a_se : b_se;
        return x87_fast_round_pack(prec, se >> 15, se & 0x7fff, a.sig | b.sig, 0u, out, inexact_out);
    }

    const int a_exp = (int)(a_se & 0x7fffu);
    const int b_exp = (int)(b_se & 0x7fffu);
    const uint64_t a_sig = a.sig;
    const uint64_t b_sig = b.sig;
    const bool swap = (a_exp < b_exp) | ((a_exp == b_exp) & (a_sig < b_sig));
    const uint64_t big_sig = x87_fast_select(swap, b_sig, a_sig);
    const uint64_t lesser_sig = x87_fast_select(swap, a_sig, b_sig);
    const int big_exp = (int)x87_fast_select(swap, (uint64_t)b_exp, (uint64_t)a_exp);
    const int lesser_exp = (int)x87_fast_select(swap, (uint64_t)a_exp, (uint64_t)b_exp);
    const unsigned sign = (unsigned)x87_fast_select(swap, b_se, a_se) >> 15;
    const int gap = big_exp - lesser_exp;

    /* Even below a power of two, a gap above 65 is less than half an ulp. */
    if (prec == X87_PREC_64 && gap > 65) {
        out->sig = big_sig;
        out->se = swap ? b_se : a_se;
        if (inexact_out) *inexact_out = true;
        return true;
    }
    x87_fast_u128_t aligned;
    if (gap < 64) {
        aligned.hi = lesser_sig >> gap;
        aligned.lo = (lesser_sig << 1) << (63 - gap);
    } else {
        aligned = x87_fast_shr_jam(x87_fast_u128_make(lesser_sig, 0u), gap);
    }
    if (((a_se ^ b_se) & 0x8000u) == 0u) {
        const uint64_t sum = big_sig + aligned.hi;
        const bool carry = sum < big_sig;
        const uint64_t sig = x87_fast_select(carry, (UINT64_C(1) << 63) | (sum >> 1), sum);
        /* The shifted-out bit is the midpoint and any lower bit breaks the tie. */
        const uint64_t rest = x87_fast_select(carry, (sum << 63) | (uint64_t)(aligned.lo != 0u), aligned.lo);
        return x87_fast_round_pack(prec, sign, big_exp + (int)carry, sig, rest, out, inexact_out);
    }

    uint64_t lo = 0u - aligned.lo;
    uint64_t hi = big_sig - aligned.hi - (uint64_t)(aligned.lo != 0u);
    if ((hi | lo) == 0u) {
        out->sig = 0u;
        out->se = 0u;
        return true;
    }
    const int shift = hi ? x87_fast_clz64(hi) : 64 + x87_fast_clz64(lo);
    if (shift >= 64) {
        hi = lo << (shift - 64);
        lo = 0u;
#if defined(_MSC_VER) && !defined(__clang__)
    } else { /* no jump for shift == 0 */
        hi = (hi << shift) | ((lo >> 1) >> (63 - shift));
#else
    } else if (shift > 0) {
        hi = (hi << shift) | (lo >> (64 - shift));
#endif
        lo <<= shift;
    }
    return x87_fast_round_pack(prec, sign, big_exp - shift, hi, lo, out, inexact_out);
}

X87_INLINE bool x87_fast_mul(unsigned prec, x87_float80_t a, x87_float80_t b,
                             x87_float80_t *out, bool *inexact_out)
{
    const unsigned sign = (unsigned)((a.se ^ b.se) >> 15);
    if (!x87_fast_is_normal(a) || !x87_fast_is_normal(b)) {
        if (!x87_fast_is_simple(a) || !x87_fast_is_simple(b)) return false;
        out->sig = 0u;
        out->se = (uint16_t)(sign << 15);
        return true;
    }
    const int exp = (int)(a.se & 0x7fffu) + (int)(b.se & 0x7fffu) - 0x3fff;
    const x87_fast_u128_t p = x87_fast_mul64(a.sig, b.sig);
    return x87_fast_normalize(prec, sign, exp, p.hi, p.lo, out, inexact_out);
}

/* The order of two normal or zero values. */
X87_INLINE bool x87_fast_compare(x87_float80_t a, x87_float80_t b, x87_rel_t *out)
{
    if (!x87_fast_is_simple(a) || !x87_fast_is_simple(b)) return false;
    const unsigned a_exp = a.se & 0x7fffu, b_exp = b.se & 0x7fffu;
    const bool negative = (a.se >> 15) != 0u;
    if (((a.se ^ b.se) & 0x8000u) != 0u && (a.sig | b.sig) != 0u) {
        *out = negative ? X87_LESS : X87_GREATER;
    } else if (a_exp == b_exp && a.sig == b.sig) {
        *out = X87_EQUAL;
    } else {
        const bool bigger = a_exp > b_exp || (a_exp == b_exp && a.sig > b.sig);
        *out = (bigger != negative) ? X87_GREATER : X87_LESS;
    }
    return true;
}

X87_INLINE bool x87_fast_div(unsigned prec, x87_float80_t a, x87_float80_t b,
                             x87_float80_t *out, bool *inexact_out)
{
    const unsigned sign = (unsigned)((a.se ^ b.se) >> 15);
    if (!x87_fast_is_normal(b)) return false;
    if (!x87_fast_is_normal(a)) {
        if (!x87_fast_is_zero(a)) return false;
        out->sig = 0u;
        out->se = (uint16_t)(sign << 15);
        return true;
    }
    const bool halve = a.sig >= b.sig; /* so that the quotient stays below 2^64 */
    const int exp = (int)(a.se & 0x7fffu) - (int)(b.se & 0x7fffu) + 0x3ffe + (int)halve;
    const uint64_t hi = a.sig >> (unsigned)halve;
    const uint64_t lo = x87_fast_select(halve, a.sig << 63, 0u);
    uint64_t rem;
    const uint64_t q = x87_fast_div128(hi, lo, b.sig, &rem);
    /* At 64 bits a quotient cannot tie. At lower precisions only stickiness is needed. */
    const uint64_t rest = x87_fast_select(rem > b.sig - rem, (UINT64_C(1) << 63) | 1u, (uint64_t)(rem != 0u));
    return x87_fast_round_pack(prec, sign, exp, q, rest, out, inexact_out);
}

/* Floor sqrt(N) and rounding bits, for 2^126 <= N < 2^128. Keep the
 * estimate integer-only so even inexact roots leave the host fenv alone. */
X87_INLINE uint64_t x87_fast_sqrt_parts(uint64_t sig, unsigned odd, uint64_t *rest)
{
    const uint64_t hi = odd ? sig : (sig >> 1);
    const uint64_t lo = odd ? 0u : (sig << 63);

    /* x = hi / 2^64 in [1/4, 1). Seed 1/sqrt(x) at bin midpoints:
     * round(128 / sqrt((i + 0.5) / 64)), i = 16..63. The initial relative
     * error is below 2%. Four Newton steps r *= (3 - x*r*r)/2 in Q2.62
     * leave only a few low bits to correct against the exact square. */
    static const uint8_t seeds[48] = {
        252, 245, 238, 232, 226, 221, 216, 211, 207, 203, 199, 195,
        192, 189, 185, 182, 180, 177, 174, 172, 169, 167, 165, 163,
        161, 159, 157, 155, 154, 152, 150, 149, 147, 146, 144, 143,
        141, 140, 139, 137, 136, 135, 134, 133, 132, 131, 130, 129,
    };
    uint64_t r = (uint64_t)seeds[(hi >> 58) - 16u] << 55;
    for (unsigned i = 0; i < 3u; ++i) {
        const uint64_t xr = x87_fast_mul64(hi, r).hi;
        const uint64_t xrr = x87_fast_mul64(xr, r).hi; /* Q4.60 */
        r = x87_fast_mul64(r, (UINT64_C(3) << 60) - xrr).hi << 3;
    }
    /* Retain the low product bits in the final refinement. */
    {
        const uint64_t xr = x87_fast_mul64(hi, r).hi;
        const x87_fast_u128_t prod = x87_fast_mul64(xr, r);
        const uint64_t xrr = (prod.hi << 2) | (prod.lo >> 62);
        const x87_fast_u128_t step = x87_fast_mul64(r, (UINT64_C(3) << 62) - xrr);
        r = (step.hi << 1) | (step.lo >> 63);
    }
    const x87_fast_u128_t root = x87_fast_mul64(hi, r);
    uint64_t q = (root.hi >> 62) ? UINT64_MAX : ((root.hi << 2) | (root.lo >> 62));
    x87_fast_u128_t square = x87_fast_mul64(q, q);
    while (square.hi > hi || (square.hi == hi && square.lo > lo)) {
        --q;
        square = x87_fast_mul64(q, q);
    }
    uint64_t rem_lo = lo - square.lo;
    uint64_t rem_hi = hi - square.hi - (uint64_t)(lo < square.lo);
    while (q < UINT64_MAX) {
        const uint64_t step_hi = q >> 63;
        const uint64_t step_lo = (q << 1) | 1u;
        if (rem_hi < step_hi || (rem_hi == step_hi && rem_lo < step_lo)) break;
        rem_hi -= step_hi + (uint64_t)(rem_lo < step_lo);
        rem_lo -= step_lo;
        ++q;
    }
    /* sqrt(N) > q + 1/2 iff the integer remainder exceeds q. */
    *rest = (rem_hi || rem_lo > q) ? ((UINT64_C(1) << 63) | 1u) : (uint64_t)(rem_lo != 0u);
    return q;
}

X87_INLINE bool x87_fast_sqrt(unsigned prec, x87_float80_t a, x87_float80_t *out, bool *inexact_out)
{
    if ((a.se & 0x8000u) != 0u || !x87_fast_is_normal(a)) return false;
    const int e = (int)a.se - 0x3fff;
    const unsigned odd = (unsigned)e & 1u;
    uint64_t rest;
    const uint64_t q = x87_fast_sqrt_parts(a.sig, odd, &rest);
    return x87_fast_round_pack(prec, 0u, (e - (int)odd) / 2 + 0x3fff, q, rest, out, inexact_out);
}

#endif /* LIBX87_DETAIL_FAST_H */
