/* libx87/cert.h -- Certified hardware binary64 / double-double fast paths for
 * 80-bit x87 software emulation.
 *
 * Rounding requirements:
 *   Every certified helper computes a hardware IEEE-754 value together with a
 *   mathematically rigorous upper bound on |X_x87 - value| under FE_TONEAREST
 *   with FP contraction disabled (-ffp-contract=off -fno-fast-math / /fp:strict;
 *   do not combine with -frounding-math on LLVM). A result is accepted ONLY
 *   when the entire interval [value - bound, value + bound] lies strictly
 *   between adjacent binary64 (or binary32) rounding midpoints in the normal
 *   range, or when err == 0.0: hi + lo is then the x87 value itself, and the
 *   store rounds it as the hardware does, ties and signed zeros included.
 *   Any non-default rounding mode, extreme or subnormal value, non-exact
 *   cancellation near zero, or midpoint boundary returns false so the caller
 *   falls back to the 80-bit software engine.
 *   Keep FE_TONEAREST and gradual underflow for the entire calculation.
 *   A rejected DD intermediate carries a NaN error bound through subsequent
 *   operations to the store.
 */
#ifndef LIBX87_CERT_H
#define LIBX87_CERT_H

#include <fenv.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>

#if defined(_MSC_VER) && (defined(_M_ARM64) || defined(_M_ARM64EC))
#include <intrin.h>
#endif

#ifdef __cplusplus
extern "C" {
#endif

#if defined(_MSC_VER)
#define X87_CERT_INLINE static __forceinline
#define X87_CERT_COLD_NOINLINE __declspec(noinline)
#elif defined(__clang__) || defined(__GNUC__)
#define X87_CERT_INLINE static inline __attribute__((always_inline))
#define X87_CERT_COLD_NOINLINE __attribute__((noinline, cold))
#else
#define X87_CERT_INLINE static inline
#define X87_CERT_COLD_NOINLINE
#endif

#if defined(__aarch64__) || defined(_M_ARM64)
#include <arm_neon.h>
#define X87_CERT_NEON 1
#else
#define X87_CERT_NEON 0
#endif

#if defined(__SSE2__) || defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 2)
#include <emmintrin.h>
#if defined(__FMA__)
#include <immintrin.h>
#define X87_CERT_SSE2_FMA 1
#else
#define X87_CERT_SSE2_FMA 0
#endif
#define X87_CERT_SSE2 1
#else
#define X87_CERT_SSE2 0
#define X87_CERT_SSE2_FMA 0
#endif

/* Strictly greater than 2^-64 (~5.42101e-20) and 2^-53 (~1.11022e-16). */
#define X87_CERT_U64_GUARD 6.5e-20
#define X87_CERT_U53_GUARD 1.5e-16
#define X87_CERT_MIDPOINT_SAFETY (1.0 - 1.0e-7)
#define X87_CERT_F64_FAST_HALF_ULP 2.7e-17 /* < 2^-55 (~2.7755e-17) */
#define X87_CERT_F64_MIN 1.0e-290
#define X87_CERT_F64_MAX 1.0e290
#define X87_CERT_F64_IN_MIN 1.0e-130
#define X87_CERT_F64_IN_MAX 1.0e130
#define X87_CERT_F32_MIN 1.0e-34
#define X87_CERT_F32_MAX 1.0e34
#define X87_CERT_F32_IN_MIN 1.0e-34f
#define X87_CERT_F32_IN_MAX 1.0e34f
/* Longest vector the certified dot products accept. */
#define X87_CERT_DOT_MAX_COUNT 2048

/* hi + lo, exactly (an error-free transformation result). */
typedef struct x87_cert_pair {
    double hi;
    double lo;
} x87_cert_pair_t;

/* hi + lo with a rigorous bound: |X_x87 - (hi + lo)| <= err. */
typedef struct x87_cert_dd {
    double hi;
    double lo;
    double err;
} x87_cert_dd_t;

/* Running compensated sum of products: x87 adds them in the same order. */
typedef struct x87_cert_dot {
    double hi;
    double lo;
    double mag;
} x87_cert_dot_t;

X87_CERT_INLINE x87_cert_pair_t x87_cert_pair_make(double hi, double lo)
{
    x87_cert_pair_t r;
    r.hi = hi;
    r.lo = lo;
    return r;
}

X87_CERT_INLINE x87_cert_dd_t x87_cert_dd_make(double hi, double lo, double err)
{
    x87_cert_dd_t r;
    r.hi = hi;
    r.lo = lo;
    r.err = err;
    return r;
}

/* Certified error bounds require round-to-nearest and gradual underflow.
 * Check both in one read. The control mode must hold for the whole expression. */
X87_CERT_INLINE bool x87_cert_round_nearest(void)
{
#if defined(__wasm__)
    return true;
#elif defined(__aarch64__) || defined(_M_ARM64) || defined(_M_ARM64EC)
#if defined(_MSC_VER)
    const uint64_t fpcr = (uint64_t)_ReadStatusReg(ARM64_FPCR);
#else
    uint64_t fpcr;
    __asm__ __volatile__("mrs %0, fpcr" : "=r"(fpcr));
#endif
    /* FPCR: FZ, RMode, AH and FIZ (the last two are RES0 before FEAT_AFP). */
    return (fpcr & 0x01c00003u) == 0u;
#elif defined(__arm__) && defined(__ARM_FP)
    uint32_t fpscr;
    __asm__ __volatile__("vmrs %0, fpscr" : "=r"(fpscr));
    return (fpscr & 0x01c00000u) == 0u;
#elif X87_CERT_SSE2
    /* MXCSR: FTZ, RC and DAZ. */
    return (_mm_getcsr() & 0xe040u) == 0u;
#else
    return fegetround() == FE_TONEAREST;
#endif
}

/* Test the magnitude bits so DAZ cannot admit a subnormal as zero.
 * For safe inputs, a * b and fma(a, b, -p) stay in range for TwoProd. */
X87_CERT_INLINE bool x87_cert_input_safe(double x)
{
    const double min_value = X87_CERT_F64_IN_MIN, max_value = X87_CERT_F64_IN_MAX;
    uint64_t bits, lower, upper;
    memcpy(&bits, &x, sizeof(bits));
    memcpy(&lower, &min_value, sizeof(lower));
    memcpy(&upper, &max_value, sizeof(upper));
    bits &= UINT64_C(0x7fffffffffffffff);
    return bits == 0 || bits - lower <= upper - lower;
}

X87_CERT_INLINE bool x87_cert_input_safe_f32(float x)
{
    const float min_value = X87_CERT_F32_IN_MIN, max_value = X87_CERT_F32_IN_MAX;
    uint32_t bits, lower, upper;
    memcpy(&bits, &x, sizeof(bits));
    memcpy(&lower, &min_value, sizeof(lower));
    memcpy(&upper, &max_value, sizeof(upper));
    bits &= 0x7fffffffu;
    return bits == 0 || bits - lower <= upper - lower;
}

/* Knuth TwoSum: exact in R whenever a + b does not overflow. */
X87_CERT_INLINE x87_cert_pair_t x87_cert_two_sum(double a, double b)
{
    const double s = a + b;
    const double bb = s - a;
    const double err = (a - (s - bb)) + (b - bb);
    return x87_cert_pair_make(s, err);
}

/* Renormalize (hi, lo) without corrupting exact -0.0 when lo == 0.0. */
X87_CERT_INLINE x87_cert_pair_t x87_cert_renorm(double hi, double lo)
{
    if (lo == 0.0) return x87_cert_pair_make(hi, 0.0);
    return x87_cert_two_sum(hi, lo);
}

/* Dekker/FMA TwoProd: exact in R for normal non-overflowing products. */
X87_CERT_INLINE x87_cert_pair_t x87_cert_two_prod(double a, double b)
{
    const double p = a * b;
    const double err = fma(a, b, -p);
    return x87_cert_pair_make(p, err);
}

/* Exact distance from a normal non-zero double `x` to its nearest rounding
 * midpoint (0.25 * ulp(x) if |x| is a power of 2, else 0.5 * ulp(x)). */
X87_CERT_INLINE double x87_cert_half_ulp_f64(double x)
{
    uint64_t bits;
    memcpy(&bits, &x, sizeof(bits));
    const uint64_t exp = (bits >> 52) & UINT64_C(0x7ff);
    const uint64_t is_pow2 = ((bits & UINT64_C(0x000fffffffffffff)) == 0u) ? 1u : 0u;
    const uint64_t half_bits = (exp - 53u - is_pow2) << 52;
    double half_ulp;
    memcpy(&half_ulp, &half_bits, sizeof(half_ulp));
    return half_ulp;
}

/* Exact distance from a normal non-zero float `f` to its nearest binary32
 * rounding midpoint, returned exactly as double. */
X87_CERT_INLINE double x87_cert_half_ulp_f32(float f)
{
    uint32_t bits;
    memcpy(&bits, &f, sizeof(bits));
    const uint32_t exp = (bits >> 23) & 0xffu;
    const uint32_t is_pow2 = ((bits & 0x007fffffu) == 0u) ? 1u : 0u;
    const uint64_t d_exp = (uint64_t)exp + (1023u - 127u) - 24u - is_pow2;
    const uint64_t half_bits = d_exp << 52;
    double half_ulp;
    memcpy(&half_ulp, &half_bits, sizeof(half_ulp));
    return half_ulp;
}

/* Whether every value within `err` of |x| + off rounds to |x|, `half` being the
 * distance from x to its nearest midpoint. Above a power of two the midpoint is
 * twice as far. */
X87_CERT_INLINE bool x87_cert_rounds_back(double off, double err, double half, bool is_pow2)
{
    const double above = is_pow2 ? 2.0 * half : half;
    return off + err < above * X87_CERT_MIDPOINT_SAFETY && err - off < half * X87_CERT_MIDPOINT_SAFETY;
}

/* Certify that store_double(X_x87) == *out when |X_x87 - (hi + lo)| <= err. */
X87_CERT_INLINE bool x87_cert_to_double(double hi, double lo, double err, double *out)
{
    if (!x87_cert_round_nearest() || !(err >= 0.0)) return false;
    if (hi == 0.0 && lo == 0.0 && err == 0.0) {
        *out = hi;
        return true;
    }
    const x87_cert_pair_t r = x87_cert_renorm(hi, lo);
    const double a = fabs(r.hi);
    if (!(a >= X87_CERT_F64_MIN && a <= X87_CERT_F64_MAX)) {
        return false;
    }
    /* hi + lo is the x87 value: r.hi is its nearest double, ties to even. */
    if (err == 0.0) {
        *out = r.hi;
        return true;
    }
    const double dist = fabs(r.lo) + err;
    if (dist < X87_CERT_F64_FAST_HALF_ULP * a) {
        *out = r.hi;
        return true;
    }
    uint64_t bits;
    memcpy(&bits, &r.hi, sizeof(bits));
    if (x87_cert_rounds_back(r.hi < 0.0 ? -r.lo : r.lo, err, x87_cert_half_ulp_f64(r.hi), (bits << 12) == 0u)) {
        *out = r.hi;
        return true;
    }
    return false;
}

X87_CERT_INLINE bool x87_cert_dd_to_double(x87_cert_dd_t v, double *out)
{
    return x87_cert_to_double(v.hi, v.lo, v.err, out);
}

/* Certify that store_float(X_x87) == *out when |X_x87 - val| <= err. */
X87_CERT_INLINE bool x87_cert_to_float(double val, double err, float *out)
{
    if (!x87_cert_round_nearest() || !(err >= 0.0)) return false;
    if (val == 0.0 && err == 0.0) {
        *out = (float)val;
        return true;
    }
    const double a = fabs(val);
    if (!(a >= X87_CERT_F32_MIN && a <= X87_CERT_F32_MAX)) {
        return false;
    }
    const float f = (float)val;
    if (err == 0.0) {
        *out = f;
        return true;
    }
    /* Rounding is monotonic: when both ends give f, so does everything between.
     * The guard covers the roundings of the ends. Unlike a test against the
     * smallest half ulp, this one is almost never false. */
    const double reach = err + 2.0 * X87_CERT_U53_GUARD * a;
    if ((float)(val - reach) == f && (float)(val + reach) == f) {
        *out = f;
        return true;
    }
    uint32_t bits;
    memcpy(&bits, &f, sizeof(bits));
    if (x87_cert_rounds_back(a - fabs((double)f), err, x87_cert_half_ulp_f32(f), (bits << 9) == 0u)) {
        *out = f;
        return true;
    }
    return false;
}

X87_CERT_INLINE bool x87_cert_dd_to_float(x87_cert_dd_t v, float *out)
{
    if (!(v.err >= 0.0)) return false;
    const x87_cert_pair_t r = x87_cert_renorm(v.hi, v.lo);
    return x87_cert_to_float(r.hi, fabs(r.lo) + v.err, out);
}

/* ── Certified double-double arithmetic mirroring 80-bit x87 ────────────── */

/* Bounds can underflow along with a product or quotient. Reject unsafe
 * operands before scaling, while we can still distinguish them from exact
 * zero. A factor whose interval touches zero also has no certifiable sign
 * when multiplied by zero. NaN propagates even through scaling by zero. */
X87_CERT_INLINE x87_cert_dd_t x87_cert_dd_rejected(void)
{
    return x87_cert_dd_make(0.0, 0.0, (double)NAN);
}

X87_CERT_INLINE bool x87_cert_dd_scale_safe(x87_cert_dd_t v)
{
    if (v.hi == 0.0) return v.lo == 0.0 && v.err == 0.0;
    return x87_cert_input_safe(v.hi) && v.err >= 0.0 && fabs(v.hi) > fabs(v.lo) + v.err;
}

X87_CERT_INLINE x87_cert_dd_t x87_cert_dd_exact(double a)
{
    return x87_cert_dd_make(a, 0.0, 0.0);
}

X87_CERT_INLINE x87_cert_dd_t x87_cert_dd_neg(x87_cert_dd_t a)
{
    return x87_cert_dd_make(-a.hi, -a.lo, a.err);
}

/* Bound on the x87 rounding of a value within `err` of hi + lo, where hi is the
 * double nearest to hi + lo. Rounding to nearest moves a value no further than
 * its distance to any 64-bit number. One is hi + grid: grid is lo rounded to a
 * multiple of 2^-62 of hi's binade (2^-63 when lo takes the sum with hi / 1024
 * below that binade). The bound is 0 when the value is hi + grid itself. */
X87_CERT_INLINE double x87_cert_rounding(double hi, double lo, double err)
{
    const double step = hi * (1.0 / 1024.0);
    const double grid = (lo + step) - step;
    const double half = X87_CERT_U64_GUARD * fabs(hi);
    const double near = fabs(lo - grid) + err;
    return near < half ? near : half;
}

X87_CERT_INLINE x87_cert_dd_t x87_cert_dd_mul_f64(double a, double b)
{
    if (!x87_cert_input_safe(a) || !x87_cert_input_safe(b)) return x87_cert_dd_rejected();
    const x87_cert_pair_t p = x87_cert_two_prod(a, b);
    return x87_cert_dd_make(p.hi, p.lo, x87_cert_rounding(p.hi, p.lo, 0.0));
}

/* The x87 product itself (err == 0): the exact product rounded to its 64 bits.
 * Slower than x87_cert_dd_mul_f64; for products that the next operation mostly
 * cancels, where a bound decides nothing. */
X87_CERT_INLINE x87_cert_dd_t x87_cert_dd_mul_f64_rounded(double a, double b)
{
    if (!x87_cert_input_safe(a) || !x87_cert_input_safe(b)) return x87_cert_dd_rejected();
    const x87_cert_pair_t p = x87_cert_two_prod(a, b);
    uint64_t bits;
    memcpy(&bits, &p.hi, sizeof(bits));
    /* A power of two with a negative rest: the product is in the binade below. */
    const bool below = (bits << 12) == 0u && ((p.hi > 0.0 && p.lo < 0.0) || (p.hi < 0.0 && p.lo > 0.0));
    bits &= UINT64_C(0x7ff0000000000000);
    /* 1.5 * 2^52 units, a unit being the last of the 64 bits. p.hi is an even
     * number of units, so ties go to even as in the x87. */
    double step;
    memcpy(&step, &bits, sizeof(step));
    step *= below ? 1.5 / 4096.0 : 1.5 / 2048.0;
    return x87_cert_dd_make(p.hi, (p.lo + step) - step, 0.0);
}

X87_CERT_INLINE x87_cert_dd_t x87_cert_dd_add(x87_cert_dd_t a, x87_cert_dd_t b)
{
    const x87_cert_pair_t s = x87_cert_two_sum(a.hi, b.hi);
    const x87_cert_pair_t t = x87_cert_two_sum(s.lo, a.lo);
    const x87_cert_pair_t u = x87_cert_two_sum(t.hi, b.lo);
    const x87_cert_pair_t r = x87_cert_renorm(s.hi, u.hi);
    const double err = (a.err + b.err) + (fabs(t.lo) + fabs(u.lo));
    return x87_cert_dd_make(r.hi, r.lo, (err + x87_cert_rounding(r.hi, r.lo, err)) * (1.0 + 1.0e-12));
}

X87_CERT_INLINE x87_cert_dd_t x87_cert_dd_sub(x87_cert_dd_t a, x87_cert_dd_t b)
{
    return x87_cert_dd_add(a, x87_cert_dd_neg(b));
}

X87_CERT_INLINE x87_cert_dd_t x87_cert_dd_add_f64(x87_cert_dd_t a, double b)
{
    const x87_cert_pair_t s = x87_cert_two_sum(a.hi, b);
    const x87_cert_pair_t t = x87_cert_two_sum(s.lo, a.lo);
    const x87_cert_pair_t r = x87_cert_renorm(s.hi, t.hi);
    const double err = a.err + fabs(t.lo);
    return x87_cert_dd_make(r.hi, r.lo, (err + x87_cert_rounding(r.hi, r.lo, err)) * (1.0 + 1.0e-12));
}

X87_CERT_INLINE x87_cert_dd_t x87_cert_dd_sub_f64(x87_cert_dd_t a, double b)
{
    return x87_cert_dd_add_f64(a, -b);
}

/* Product of two x87_cert_dd values. */
X87_CERT_INLINE x87_cert_dd_t x87_cert_dd_mul(x87_cert_dd_t a, x87_cert_dd_t b)
{
    if (!x87_cert_dd_scale_safe(a) || !x87_cert_dd_scale_safe(b)) return x87_cert_dd_rejected();
    const x87_cert_pair_t p = x87_cert_two_prod(a.hi, b.hi);
    const double t0 = a.hi * b.lo;
    const double t1 = a.lo * b.hi;
    const double cross = t0 + t1;
    const x87_cert_pair_t r = x87_cert_renorm(p.hi, p.lo + cross);
    const double mag_a = fabs(a.hi) + fabs(a.lo);
    const double mag_b = fabs(b.hi) + fabs(b.lo);
    const double approx_err = fabs(a.lo * b.lo)
                            + (3.0 * X87_CERT_U53_GUARD) * (fabs(p.lo) + fabs(t0) + fabs(t1));
    const double prop_err = a.err * mag_b + b.err * mag_a + a.err * b.err;
    const double err = prop_err + approx_err;
    const double total = (err + x87_cert_rounding(r.hi, r.lo, err)) * (1.0 + 1.0e-12);
    return x87_cert_dd_make(r.hi, r.lo, total);
}

X87_CERT_INLINE x87_cert_dd_t x87_cert_dd_mul_by_f64(x87_cert_dd_t a, double b)
{
    if (!x87_cert_dd_scale_safe(a) || !x87_cert_input_safe(b)) return x87_cert_dd_rejected();
    const x87_cert_pair_t p = x87_cert_two_prod(a.hi, b);
    const double t = a.lo * b;
    const x87_cert_pair_t r = x87_cert_renorm(p.hi, p.lo + t);
    const double approx_err = (2.0 * X87_CERT_U53_GUARD) * (fabs(p.lo) + fabs(t));
    const double err = a.err * fabs(b) + approx_err;
    const double total = (err + x87_cert_rounding(r.hi, r.lo, err)) * (1.0 + 1.0e-12);
    return x87_cert_dd_make(r.hi, r.lo, total);
}

/* Quotient a / b where b is an exact non-zero safe double. */
static inline x87_cert_dd_t x87_cert_dd_div_f64(x87_cert_dd_t a, double b)
{
    if (!x87_cert_dd_scale_safe(a) || !x87_cert_input_safe(b) || b == 0.0) return x87_cert_dd_rejected();
    const double q_hi = a.hi / b;
    const double rem_hi = fma(-q_hi, b, a.hi);
    const double rem = rem_hi + a.lo;
    const double q_lo = rem / b;
    const x87_cert_pair_t r = x87_cert_renorm(q_hi, q_lo);
    const double inv_b = 1.0 / fabs(b);
    const double approx_err = (2.0 * X87_CERT_U53_GUARD) * ((fabs(rem_hi) + fabs(a.lo)) * inv_b + fabs(q_lo));
    const double err = a.err * inv_b + approx_err;
    const double total = (err + x87_cert_rounding(r.hi, r.lo, err)) * (1.0 + 1.0e-12);
    return x87_cert_dd_make(r.hi, r.lo, total);
}

/* 1.0 / b to ~106 bits (requires b != 0 and x87_cert_input_safe(b)). */
static inline x87_cert_dd_t x87_cert_dd_recip_f64(double b)
{
    if (!x87_cert_input_safe(b) || b == 0.0) return x87_cert_dd_rejected();
    const double q_hi = 1.0 / b;
    const double rem = fma(-q_hi, b, 1.0);
    const double q_lo = rem / b;
    const x87_cert_pair_t r = x87_cert_renorm(q_hi, q_lo);
    const double approx_err = (2.0 * X87_CERT_U53_GUARD) * fabs(q_lo);
    const double total = (approx_err + x87_cert_rounding(r.hi, r.lo, approx_err)) * (1.0 + 1.0e-12);
    return x87_cert_dd_make(r.hi, r.lo, total);
}

/* Certified num / den where den is a non-zero x87_cert_dd with den.err < 0.05 * |den.hi|. */
static inline bool x87_cert_dd_div_scalar_by_dd(double num, x87_cert_dd_t den, x87_cert_dd_t *out)
{
    if (!x87_cert_round_nearest()) return false;
    const double ad = fabs(den.hi);
    if (!x87_cert_input_safe(num) || !(ad >= X87_CERT_F64_IN_MIN && ad <= X87_CERT_F64_IN_MAX) ||
        !(den.err >= 0.0) || !(den.err + fabs(den.lo) < 0.05 * ad)) {
        return false;
    }
    const double q_hi = num / den.hi;
    if (!x87_cert_input_safe(q_hi)) return false;
    const double rem = fma(-q_hi, den.hi, num) - q_hi * den.lo;
    const double q_lo = rem / den.hi;
    const x87_cert_pair_t r = x87_cert_renorm(q_hi, q_lo);
    const double inv_d = 1.0 / ad;
    const double prop = (fabs(num) * den.err) * (inv_d * inv_d * 1.15);
    const double approx = (4.0 * X87_CERT_U53_GUARD) * (fabs(q_lo) + fabs(q_hi * den.lo) * inv_d)
                        + fabs(q_lo * den.lo) * inv_d * 2.0;
    const double err = prop + approx;
    const double total = (err + x87_cert_rounding(r.hi, r.lo, err)) * (1.0 + 1.0e-12);
    *out = x87_cert_dd_make(r.hi, r.lo, total);
    return true;
}

/* Certified sqrt(a) for positive safe normal a with a.err < 0.25 * a.hi. */
static inline bool x87_cert_dd_sqrt(x87_cert_dd_t a, x87_cert_dd_t *out)
{
    if (!x87_cert_round_nearest()) return false;
    if (!(a.hi >= X87_CERT_F64_IN_MIN && a.hi <= X87_CERT_F64_IN_MAX) ||
        !(a.err >= 0.0) || a.err >= 0.25 * a.hi) {
        return false;
    }
    const double s_hi = sqrt(a.hi);
    const double rem_hi = fma(-s_hi, s_hi, a.hi);
    const double rem = rem_hi + a.lo;
    const double denom = 2.0 * s_hi;
    const double s_lo = rem / denom;
    const x87_cert_pair_t r = x87_cert_renorm(s_hi, s_lo);
    const double inv_2s = 1.0 / denom;
    const double quad = (fabs(rem) * fabs(rem)) * (inv_2s / a.hi);
    const double approx_err = quad + (2.0 * X87_CERT_U53_GUARD) * ((fabs(rem_hi) + fabs(a.lo)) * inv_2s + fabs(s_lo));
    const double err = a.err / (1.5 * s_hi) + approx_err;
    const double total = (err + x87_cert_rounding(r.hi, r.lo, err)) * (1.0 + 1.0e-12);
    *out = x87_cert_dd_make(r.hi, r.lo, total);
    return true;
}

/* Certified 3-term dot product of binary32 vectors.
 * Every float*float product (48 bits) is exact in binary64 and x87, so no
 * TwoProd is needed. */
X87_CERT_INLINE bool x87_cert_dd_dot3_f32(float a0, float b0, float a1, float b1, float a2, float b2,
                                          x87_cert_dd_t *out)
{
    if (!x87_cert_round_nearest()) return false;
    if (!x87_cert_input_safe_f32(a0) || !x87_cert_input_safe_f32(b0) ||
        !x87_cert_input_safe_f32(a1) || !x87_cert_input_safe_f32(b1) ||
        !x87_cert_input_safe_f32(a2) || !x87_cert_input_safe_f32(b2)) {
        return false;
    }
    const double p0 = (double)a0 * (double)b0;
    const double p1 = (double)a1 * (double)b1;
    const double p2 = (double)a2 * (double)b2;
    const x87_cert_pair_t s01 = x87_cert_two_sum(p0, p1);
    const x87_cert_pair_t s = x87_cert_two_sum(s01.hi, p2);
    const x87_cert_pair_t r = x87_cert_renorm(s.hi, s01.lo + s.lo);
    const double mag = fabs(p0) + fabs(p1) + fabs(p2);
    const double err = (3.5 * X87_CERT_U64_GUARD) * mag;
    *out = x87_cert_dd_make(r.hi, r.lo, err);
    return true;
}

/* Certified 3-term dot product a0*b0 + a1*b1 + a2*b2 with exact double inputs. */
X87_CERT_INLINE bool x87_cert_dd_dot3(double a0, double b0, double a1, double b1, double a2, double b2,
                                      x87_cert_dd_t *out)
{
    if (!x87_cert_round_nearest()) return false;
    if (!x87_cert_input_safe(a0) || !x87_cert_input_safe(b0) ||
        !x87_cert_input_safe(a1) || !x87_cert_input_safe(b1) ||
        !x87_cert_input_safe(a2) || !x87_cert_input_safe(b2)) {
        return false;
    }
    const x87_cert_pair_t p0 = x87_cert_two_prod(a0, b0);
    const x87_cert_pair_t p1 = x87_cert_two_prod(a1, b1);
    const x87_cert_pair_t p2 = x87_cert_two_prod(a2, b2);
    const x87_cert_pair_t s01 = x87_cert_two_sum(p0.hi, p1.hi);
    const x87_cert_pair_t s = x87_cert_two_sum(s01.hi, p2.hi);
    const double lo = ((s01.lo + s.lo) + (p0.lo + p1.lo)) + p2.lo;
    const x87_cert_pair_t r = x87_cert_renorm(s.hi, lo);
    const double mag = fabs(p0.hi) + fabs(p1.hi) + fabs(p2.hi);
    const double err = (5.0 * X87_CERT_U64_GUARD) * mag;
    *out = x87_cert_dd_make(r.hi, r.lo, err);
    return true;
}

/* Certified 4-term dot product a0*b0 + a1*b1 + a2*b2 + a3*b3. */
X87_CERT_INLINE bool x87_cert_dd_dot4(double a0, double b0, double a1, double b1,
                                      double a2, double b2, double a3, double b3,
                                      x87_cert_dd_t *out)
{
    if (!x87_cert_round_nearest()) return false;
    if (!x87_cert_input_safe(a0) || !x87_cert_input_safe(b0) ||
        !x87_cert_input_safe(a1) || !x87_cert_input_safe(b1) ||
        !x87_cert_input_safe(a2) || !x87_cert_input_safe(b2) ||
        !x87_cert_input_safe(a3) || !x87_cert_input_safe(b3)) {
        return false;
    }
    const x87_cert_pair_t p0 = x87_cert_two_prod(a0, b0);
    const x87_cert_pair_t p1 = x87_cert_two_prod(a1, b1);
    const x87_cert_pair_t p2 = x87_cert_two_prod(a2, b2);
    const x87_cert_pair_t p3 = x87_cert_two_prod(a3, b3);
    const x87_cert_pair_t s01 = x87_cert_two_sum(p0.hi, p1.hi);
    const x87_cert_pair_t s23 = x87_cert_two_sum(p2.hi, p3.hi);
    const x87_cert_pair_t s = x87_cert_two_sum(s01.hi, s23.hi);
    const double lo = ((s01.lo + s23.lo) + s.lo) + ((p0.lo + p1.lo) + (p2.lo + p3.lo));
    const x87_cert_pair_t r = x87_cert_renorm(s.hi, lo);
    const double mag = fabs(p0.hi) + fabs(p1.hi) + fabs(p2.hi) + fabs(p3.hi);
    const double err = (6.0 * X87_CERT_U64_GUARD) * mag;
    *out = x87_cert_dd_make(r.hi, r.lo, err);
    return true;
}

/* ── Certified Dot2 for general length-N vectors ───────────────────────── */

/* Adds l * r; false if a term is unsafe (a zero term must still be finite). */
X87_CERT_INLINE bool x87_cert_dot_add(x87_cert_dot_t *sum, double l, double r)
{
    /* A zero factor permits any finite partner. DAZ must not turn a
     * nonzero term into a zero term before the range checks. */
    uint64_t a, b;
    memcpy(&a, &l, sizeof(a));
    memcpy(&b, &r, sizeof(b));
    a &= UINT64_C(0x7fffffffffffffff);
    b &= UINT64_C(0x7fffffffffffffff);
    if (!a || !b) return (a | b) < UINT64_C(0x7ff0000000000000);
    if (!x87_cert_input_safe(l) || !x87_cert_input_safe(r)) return false;
    const x87_cert_pair_t p = x87_cert_two_prod(l, r);
    const x87_cert_pair_t s = x87_cert_two_sum(sum->hi, p.hi);
    sum->hi = s.hi;
    sum->lo = (sum->lo + s.lo) + p.lo;
    sum->mag += fabs(p.hi);
    return true;
}

X87_CERT_INLINE x87_cert_dd_t x87_cert_dot_finish(const x87_cert_dot_t *sum, int count)
{
    const x87_cert_pair_t res = x87_cert_renorm(sum->hi, sum->lo);
    const double err = (double)(count + 4) * X87_CERT_U64_GUARD * sum->mag;
    return x87_cert_dd_make(res.hi, res.lo, err);
}

/* sum(left[i] * right[i]) accumulated from i = 0 upwards. */
static inline bool x87_cert_dd_dot_forward(const double *left, const double *right, int count,
                                           x87_cert_dd_t *out)
{
    if (count < 0 || count > X87_CERT_DOT_MAX_COUNT) return false;
    if (!x87_cert_round_nearest()) return false;
    x87_cert_dot_t sum = {0.0, 0.0, 0.0};
    for (int i = 0; i < count; ++i) {
        if (!x87_cert_dot_add(&sum, left[i], right[i])) return false;
    }
    *out = x87_cert_dot_finish(&sum, count);
    return true;
}

/* sum(left[i] * right[i]) accumulated from i = count - 1 downwards. */
static inline bool x87_cert_dd_dot_backward(const double *left, const double *right, int count,
                                            x87_cert_dd_t *out)
{
    if (count < 0 || count > X87_CERT_DOT_MAX_COUNT) return false;
    if (!x87_cert_round_nearest()) return false;
    x87_cert_dot_t sum = {0.0, 0.0, 0.0};
    for (int i = count - 1; i >= 0; --i) {
        if (!x87_cert_dot_add(&sum, left[i], right[i])) return false;
    }
    *out = x87_cert_dot_finish(&sum, count);
    return true;
}

/* sum(left[indices[i]] * right[indices[i]]) accumulated in index order. */
static inline bool x87_cert_dd_dot_indexed(const double *left, const double *right,
                                           const int *indices, int count, x87_cert_dd_t *out)
{
    if (count < 0 || count > X87_CERT_DOT_MAX_COUNT) return false;
    if (!x87_cert_round_nearest()) return false;
    x87_cert_dot_t sum = {0.0, 0.0, 0.0};
    for (int i = 0; i < count; ++i) {
        const int idx = indices[i];
        if (!x87_cert_dot_add(&sum, left[idx], right[idx])) return false;
    }
    *out = x87_cert_dot_finish(&sum, count);
    return true;
}

#if X87_CERT_NEON
/* True if every lane of the mask is set. */
X87_CERT_INLINE bool x87_cert_neon_all(uint64x2_t mask)
{
    return vminvq_u32(vreinterpretq_u32_u64(mask)) != 0u;
}

/* Lane-wise x87_cert_half_ulp_f64(abs_value) * X87_CERT_MIDPOINT_SAFETY,
 * computed inside SIMD registers (no GPR moves). */
X87_CERT_INLINE float64x2_t x87_cert_neon_midpoint_limit(float64x2_t abs_value)
{
    const uint64x2_t bits = vreinterpretq_u64_f64(abs_value);
    const uint64x2_t exp_b = vandq_u64(bits, vdupq_n_u64(UINT64_C(0x7ff0000000000000)));
    const uint64x2_t is_pow2 = vceqq_u64(
        vandq_u64(bits, vdupq_n_u64(UINT64_C(0x000fffffffffffff))), vdupq_n_u64(0u));
    const uint64x2_t shift = vaddq_u64(vdupq_n_u64(UINT64_C(53) << 52),
                                       vandq_u64(is_pow2, vdupq_n_u64(UINT64_C(1) << 52)));
    return vmulq_f64(vreinterpretq_f64_u64(vsubq_u64(exp_b, shift)),
                     vdupq_n_f64(X87_CERT_MIDPOINT_SAFETY));
}

/* Lane-wise lo <= |x| <= hi. */
X87_CERT_INLINE uint64x2_t x87_cert_neon_in_range(float64x2_t abs_x, double lo, double hi)
{
    return vandq_u64(vcgeq_f64(abs_x, vdupq_n_f64(lo)), vcleq_f64(abs_x, vdupq_n_f64(hi)));
}

/* 2-wide ARM64 NEON certified axpy pair: target[0..1] += source[0..1] * factor.
 * Caller guarantees factor != 0.0 && x87_cert_input_safe(factor). */
X87_CERT_INLINE bool x87_cert_neon_add_scaled_pair(double *target, const double *source, float64x2_t fv)
{
    if (!x87_cert_round_nearest()) return false;
    const float64x2_t sv = vld1q_f64(source);
    const float64x2_t tv = vld1q_f64(target);
    const float64x2_t abs_s = vabsq_f64(sv);
    const float64x2_t abs_t = vabsq_f64(tv);
    const uint64x2_t t_ok = vcleq_f64(abs_t, vdupq_n_f64(1.0e280));
    const float64x2_t p_hi = vmulq_f64(sv, fv);
    const float64x2_t s_hi = vaddq_f64(p_hi, tv);

    const uint64x2_t s_zero = vceqq_f64(sv, vdupq_n_f64(0.0));
    if (x87_cert_neon_all(vandq_u64(s_zero, t_ok))) {
        vst1q_f64(target, s_hi);
        return true;
    }

    const float64x2_t p_lo = vfmaq_f64(vnegq_f64(p_hi), sv, fv);
    const float64x2_t s_bb = vsubq_f64(s_hi, p_hi);
    const float64x2_t s_lo = vaddq_f64(vsubq_f64(p_hi, vsubq_f64(s_hi, s_bb)),
                                       vsubq_f64(tv, s_bb));
    const float64x2_t lo = vaddq_f64(s_lo, p_lo);
    const float64x2_t r_hi = vaddq_f64(s_hi, lo);
    const float64x2_t r_lo = vsubq_f64(lo, vsubq_f64(r_hi, s_hi));

    const float64x2_t abs_r = vabsq_f64(r_hi);
    const float64x2_t err = vaddq_f64(
        vmulq_f64(vdupq_n_f64(2.01 * X87_CERT_U64_GUARD), vaddq_f64(vabsq_f64(p_hi), vabsq_f64(s_hi))),
        vmulq_f64(vdupq_n_f64(1.01 * X87_CERT_U53_GUARD), vaddq_f64(vabsq_f64(s_lo), vabsq_f64(p_lo))));
    const float64x2_t limit = x87_cert_neon_midpoint_limit(abs_r);

    const uint64x2_t s_nz_ok = x87_cert_neon_in_range(abs_s, X87_CERT_F64_IN_MIN, X87_CERT_F64_IN_MAX);
    const uint64x2_t r_ok = x87_cert_neon_in_range(abs_r, X87_CERT_F64_MIN, X87_CERT_F64_MAX);
    const uint64x2_t c_ok = vcltq_f64(vaddq_f64(vabsq_f64(r_lo), err), limit);
    const uint64x2_t lane_ok = vorrq_u64(s_zero, vandq_u64(s_nz_ok, vandq_u64(r_ok, c_ok)));
    if (x87_cert_neon_all(vandq_u64(t_ok, lane_ok))) {
        vst1q_f64(target, vbslq_f64(s_zero, s_hi, r_hi));
        return true;
    }
    return false;
}

/* 2-wide ARM64 NEON certified elimination pair: target[0..1] += source[0..1] * factor
 * where most sums cancel. The products are the x87's own, as in
 * x87_cert_dd_mul_f64_rounded, so a sum may cancel down to their rounding.
 * Caller guarantees factor != 0.0 && x87_cert_input_safe(factor). */
X87_CERT_INLINE bool x87_cert_neon_eliminate_pair(double *target, const double *source, float64x2_t fv)
{
    if (!x87_cert_round_nearest()) return false;
    const float64x2_t zero = vdupq_n_f64(0.0);
    const float64x2_t sv = vld1q_f64(source);
    const float64x2_t tv = vld1q_f64(target);
    const uint64x2_t s_zero = vceqq_f64(sv, zero);
    const float64x2_t p_hi = vmulq_f64(sv, fv);
    const float64x2_t p_rest = vfmaq_f64(vnegq_f64(p_hi), sv, fv);
    /* p_lo: p_rest to a multiple of the last of the product's 64 bits. The product
     * is in the binade below p_hi if that is a power of two and p_rest opposes it. */
    const float64x2_t power = vreinterpretq_f64_u64(vandq_u64(vreinterpretq_u64_f64(p_hi),
                                                                    vdupq_n_u64(UINT64_C(0x7ff0000000000000))));
    const uint64x2_t opposed = vcltzq_s64(vreinterpretq_s64_u64(veorq_u64(vreinterpretq_u64_f64(p_hi),
                                                                      vreinterpretq_u64_f64(p_rest))));
    const uint64x2_t below = vandq_u64(vceqq_f64(vabsq_f64(p_hi), power), opposed);
    const float64x2_t step = vmulq_f64(power, vbslq_f64(below, vdupq_n_f64(1.5 / 4096.0), vdupq_n_f64(1.5 / 2048.0)));
    const float64x2_t p_lo = vsubq_f64(vaddq_f64(p_rest, step), step);
    const float64x2_t s_hi = vaddq_f64(p_hi, tv);
    const float64x2_t s_bb = vsubq_f64(s_hi, p_hi);
    const float64x2_t s_lo = vaddq_f64(vsubq_f64(p_hi, vsubq_f64(s_hi, s_bb)), vsubq_f64(tv, s_bb));
    const float64x2_t lo = vaddq_f64(s_lo, p_lo);
    const float64x2_t l_bb = vsubq_f64(lo, s_lo);
    const float64x2_t lost = vabsq_f64(vaddq_f64(vsubq_f64(s_lo, vsubq_f64(lo, l_bb)), vsubq_f64(p_lo, l_bb)));
    const float64x2_t sum = vaddq_f64(s_hi, lo);
    const float64x2_t r_lo = vsubq_f64(lo, vsubq_f64(sum, s_hi));
    /* A zero keeps its sign: s_hi where nothing was added. */
    const float64x2_t r_hi = vbslq_f64(vceqq_f64(lo, zero), s_hi, sum);
    /* x87_cert_rounding */
    const float64x2_t abs_r = vabsq_f64(r_hi);
    const float64x2_t g_step = vmulq_f64(r_hi, vdupq_n_f64(1.0 / 1024.0));
    const float64x2_t grid = vsubq_f64(vaddq_f64(r_lo, g_step), g_step);
    const float64x2_t near = vaddq_f64(vabsq_f64(vsubq_f64(r_lo, grid)), lost);
    const float64x2_t err = vaddq_f64(lost, vminq_f64(near, vmulq_f64(vdupq_n_f64(X87_CERT_U64_GUARD), abs_r)));
    const float64x2_t dist = vaddq_f64(vabsq_f64(r_lo), vmulq_f64(err, vdupq_n_f64(1.0 + 1.0e-12)));
    const uint64x2_t t_ok = vcleq_f64(vabsq_f64(tv), vdupq_n_f64(1.0e280));
    const uint64x2_t s_ok = x87_cert_neon_in_range(vabsq_f64(sv), X87_CERT_F64_IN_MIN, X87_CERT_F64_IN_MAX);
    const uint64x2_t r_ok = x87_cert_neon_in_range(abs_r, X87_CERT_F64_MIN, X87_CERT_F64_MAX);
    const uint64x2_t exact = vceqq_f64(err, zero);
    const uint64x2_t stored = vorrq_u64(exact, vcltq_f64(dist, x87_cert_neon_midpoint_limit(abs_r)));
    const uint64x2_t gone = vandq_u64(exact, vceqq_f64(r_hi, zero));
    const uint64x2_t lane_ok = vorrq_u64(s_zero, vandq_u64(s_ok, vorrq_u64(gone, vandq_u64(r_ok, stored))));
    if (!x87_cert_neon_all(vandq_u64(t_ok, lane_ok))) return false;
    vst1q_f64(target, r_hi);
    return true;
}

/* 2-wide ARM64 NEON certified scale pair: row[0..1] *= recip. */
X87_CERT_INLINE bool x87_cert_neon_scale_pair_by_dd(double *row, x87_cert_dd_t recip)
{
    if (!x87_cert_round_nearest() || !x87_cert_dd_scale_safe(recip)) return false;
    const float64x2_t vv = vld1q_f64(row);
    const float64x2_t abs_v = vabsq_f64(vv);
    const float64x2_t rhi_v = vdupq_n_f64(recip.hi);
    const float64x2_t p_hi = vmulq_f64(rhi_v, vv);
    const uint64x2_t v_zero = vceqq_f64(vv, vdupq_n_f64(0.0));

    if (x87_cert_neon_all(v_zero)) {
        vst1q_f64(row, p_hi);
        return true;
    }

    const float64x2_t rlo_v = vdupq_n_f64(recip.lo);
    const float64x2_t p_lo = vfmaq_f64(vnegq_f64(p_hi), rhi_v, vv);
    const float64x2_t t = vmulq_f64(rlo_v, vv);
    const float64x2_t lo = vaddq_f64(p_lo, t);
    const float64x2_t res_hi = vaddq_f64(p_hi, lo);
    const float64x2_t res_bb = vsubq_f64(res_hi, p_hi);
    const float64x2_t res_lo = vaddq_f64(vsubq_f64(p_hi, vsubq_f64(res_hi, res_bb)),
                                         vsubq_f64(lo, res_bb));

    const float64x2_t abs_res = vabsq_f64(res_hi);
    const float64x2_t approx = vmulq_f64(vdupq_n_f64(2.0 * X87_CERT_U53_GUARD),
                                         vaddq_f64(vabsq_f64(p_lo), vabsq_f64(t)));
    const float64x2_t err = vmulq_f64(
        vaddq_f64(vaddq_f64(vmulq_f64(vdupq_n_f64(recip.err), abs_v), approx),
                  vmulq_f64(vdupq_n_f64(X87_CERT_U64_GUARD), abs_res)),
        vdupq_n_f64(1.0 + 1.0e-12));
    const float64x2_t limit = x87_cert_neon_midpoint_limit(abs_res);

    const uint64x2_t v_ok = x87_cert_neon_in_range(abs_v, X87_CERT_F64_IN_MIN, X87_CERT_F64_IN_MAX);
    const uint64x2_t r_ok = x87_cert_neon_in_range(abs_res, X87_CERT_F64_MIN, X87_CERT_F64_MAX);
    const uint64x2_t c_ok = vcltq_f64(vaddq_f64(vabsq_f64(res_lo), err), limit);
    if (x87_cert_neon_all(vorrq_u64(v_zero, vandq_u64(v_ok, vandq_u64(r_ok, c_ok))))) {
        vst1q_f64(row, vbslq_f64(v_zero, p_hi, res_hi));
        return true;
    }
    return false;
}
#endif

#if X87_CERT_SSE2
/* True if every lane of the comparison mask is set. */
X87_CERT_INLINE bool x87_cert_sse2_all(__m128d mask)
{
    return _mm_movemask_pd(mask) == 3;
}

X87_CERT_INLINE __m128d x87_cert_sse2_abs(__m128d x)
{
    return _mm_andnot_pd(_mm_set1_pd(-0.0), x);
}

/* Exact TwoProd residual (a * b - p_hi) in SSE2 (FMA3 when available, else Dekker split). */
X87_CERT_INLINE __m128d x87_cert_sse2_two_prod_lo(__m128d a, __m128d b, __m128d p_hi)
{
#if X87_CERT_SSE2_FMA
    return _mm_fmsub_pd(a, b, p_hi);
#else
    const __m128d split = _mm_set1_pd(134217729.0); /* 2^27 + 1 */
    const __m128d ca = _mm_mul_pd(split, a);
    const __m128d a_hi = _mm_sub_pd(ca, _mm_sub_pd(ca, a));
    const __m128d a_lo = _mm_sub_pd(a, a_hi);
    const __m128d cb = _mm_mul_pd(split, b);
    const __m128d b_hi = _mm_sub_pd(cb, _mm_sub_pd(cb, b));
    const __m128d b_lo = _mm_sub_pd(b, b_hi);
    const __m128d r0 = _mm_sub_pd(_mm_mul_pd(a_hi, b_hi), p_hi);
    const __m128d r1 = _mm_add_pd(r0, _mm_mul_pd(a_hi, b_lo));
    const __m128d r2 = _mm_add_pd(r1, _mm_mul_pd(a_lo, b_hi));
    return _mm_add_pd(r2, _mm_mul_pd(a_lo, b_lo));
#endif
}

/* Lane-wise x87_cert_half_ulp_f64(abs_value) * X87_CERT_MIDPOINT_SAFETY in pure SSE2. */
X87_CERT_INLINE __m128d x87_cert_sse2_midpoint_limit(__m128d abs_value)
{
    const __m128i bits = _mm_castpd_si128(abs_value);
    const __m128i exp_b = _mm_and_si128(bits, _mm_set1_epi64x((long long)UINT64_C(0x7ff0000000000000)));
    const __m128i frac = _mm_and_si128(bits, _mm_set1_epi64x((long long)UINT64_C(0x000fffffffffffff)));
    const __m128i eq32 = _mm_cmpeq_epi32(frac, _mm_setzero_si128());
    const __m128i is_pow2 = _mm_and_si128(eq32, _mm_shuffle_epi32(eq32, _MM_SHUFFLE(2, 3, 0, 1)));
    const __m128i shift = _mm_add_epi64(
        _mm_set1_epi64x((long long)(UINT64_C(53) << 52)),
        _mm_and_si128(is_pow2, _mm_set1_epi64x((long long)(UINT64_C(1) << 52))));
    return _mm_mul_pd(_mm_castsi128_pd(_mm_sub_epi64(exp_b, shift)),
                      _mm_set1_pd(X87_CERT_MIDPOINT_SAFETY));
}

/* Lane-wise lo <= |x| <= hi. */
X87_CERT_INLINE __m128d x87_cert_sse2_in_range(__m128d abs_x, double lo, double hi)
{
    return _mm_and_pd(_mm_cmpge_pd(abs_x, _mm_set1_pd(lo)),
                      _mm_cmple_pd(abs_x, _mm_set1_pd(hi)));
}

/* 2-wide x86-64 SSE2/FMA certified axpy pair: target[0..1] += source[0..1] * factor.
 * Caller guarantees factor != 0.0 && x87_cert_input_safe(factor). */
X87_CERT_INLINE bool x87_cert_sse2_add_scaled_pair(double *target, const double *source, __m128d fv)
{
    if (!x87_cert_round_nearest()) return false;
    const __m128d sv = _mm_loadu_pd(source);
    const __m128d tv = _mm_loadu_pd(target);
    const __m128d abs_s = x87_cert_sse2_abs(sv);
    const __m128d abs_t = x87_cert_sse2_abs(tv);
    const __m128d t_ok = _mm_cmple_pd(abs_t, _mm_set1_pd(1.0e280));
    const __m128d p_hi = _mm_mul_pd(sv, fv);
    const __m128d s_hi = _mm_add_pd(p_hi, tv);

    const __m128d s_zero = _mm_cmpeq_pd(sv, _mm_setzero_pd());
    if (x87_cert_sse2_all(_mm_and_pd(s_zero, t_ok))) {
        _mm_storeu_pd(target, s_hi);
        return true;
    }

    const __m128d p_lo = x87_cert_sse2_two_prod_lo(sv, fv, p_hi);
    const __m128d s_bb = _mm_sub_pd(s_hi, p_hi);
    const __m128d s_lo = _mm_add_pd(_mm_sub_pd(p_hi, _mm_sub_pd(s_hi, s_bb)),
                                    _mm_sub_pd(tv, s_bb));
    const __m128d lo = _mm_add_pd(s_lo, p_lo);
    const __m128d r_hi = _mm_add_pd(s_hi, lo);
    const __m128d r_lo = _mm_sub_pd(lo, _mm_sub_pd(r_hi, s_hi));

    const __m128d abs_r = x87_cert_sse2_abs(r_hi);
    const __m128d err = _mm_add_pd(
        _mm_mul_pd(_mm_set1_pd(2.01 * X87_CERT_U64_GUARD),
                   _mm_add_pd(x87_cert_sse2_abs(p_hi), x87_cert_sse2_abs(s_hi))),
        _mm_mul_pd(_mm_set1_pd(1.01 * X87_CERT_U53_GUARD),
                   _mm_add_pd(x87_cert_sse2_abs(s_lo), x87_cert_sse2_abs(p_lo))));
    const __m128d limit = x87_cert_sse2_midpoint_limit(abs_r);

    const __m128d s_nz_ok = x87_cert_sse2_in_range(abs_s, X87_CERT_F64_IN_MIN, X87_CERT_F64_IN_MAX);
    const __m128d r_ok = x87_cert_sse2_in_range(abs_r, X87_CERT_F64_MIN, X87_CERT_F64_MAX);
    const __m128d c_ok = _mm_cmplt_pd(_mm_add_pd(x87_cert_sse2_abs(r_lo), err), limit);
    const __m128d lane_ok = _mm_or_pd(s_zero, _mm_and_pd(s_nz_ok, _mm_and_pd(r_ok, c_ok)));
    if (x87_cert_sse2_all(_mm_and_pd(t_ok, lane_ok))) {
        const __m128d out = _mm_or_pd(_mm_and_pd(s_zero, s_hi), _mm_andnot_pd(s_zero, r_hi));
        _mm_storeu_pd(target, out);
        return true;
    }
    return false;
}

/* a where the mask is set, else b. */
X87_CERT_INLINE __m128d x87_cert_sse2_select(__m128d mask, __m128d a, __m128d b)
{
    return _mm_or_pd(_mm_and_pd(mask, a), _mm_andnot_pd(mask, b));
}

/* 2-wide x86-64 SSE2/FMA certified elimination pair: target[0..1] += source[0..1] * factor
 * where most sums cancel. The products are the x87's own, as in
 * x87_cert_dd_mul_f64_rounded, so a sum may cancel down to their rounding.
 * Caller guarantees factor != 0.0 && x87_cert_input_safe(factor). */
X87_CERT_INLINE bool x87_cert_sse2_eliminate_pair(double *target, const double *source, __m128d fv)
{
    if (!x87_cert_round_nearest()) return false;
    const __m128d zero = _mm_set1_pd(0.0);
    const __m128d sv = _mm_loadu_pd(source);
    const __m128d tv = _mm_loadu_pd(target);
    const __m128d s_zero = _mm_cmpeq_pd(sv, zero);
    const __m128d p_hi = _mm_mul_pd(sv, fv);
    const __m128d p_rest = x87_cert_sse2_two_prod_lo(sv, fv, p_hi);
    /* p_lo: p_rest to a multiple of the last of the product's 64 bits. The product
     * is in the binade below p_hi if that is a power of two and p_rest opposes it. */
    const __m128d power = _mm_and_pd(p_hi, _mm_castsi128_pd(_mm_set_epi32(0x7ff00000, 0, 0x7ff00000, 0)));
    const __m128d opposed = _mm_cmplt_pd(_mm_or_pd(_mm_and_pd(_mm_xor_pd(p_hi, p_rest), _mm_set1_pd(-0.0)),
                                                _mm_set1_pd(1.0)), _mm_setzero_pd());
    const __m128d below = _mm_and_pd(_mm_cmpeq_pd(x87_cert_sse2_abs(p_hi), power), opposed);
    const __m128d step = _mm_mul_pd(power, x87_cert_sse2_select(below, _mm_set1_pd(1.5 / 4096.0),
                                                                _mm_set1_pd(1.5 / 2048.0)));
    const __m128d p_lo = _mm_sub_pd(_mm_add_pd(p_rest, step), step);
    const __m128d s_hi = _mm_add_pd(p_hi, tv);
    const __m128d s_bb = _mm_sub_pd(s_hi, p_hi);
    const __m128d s_lo = _mm_add_pd(_mm_sub_pd(p_hi, _mm_sub_pd(s_hi, s_bb)), _mm_sub_pd(tv, s_bb));
    const __m128d lo = _mm_add_pd(s_lo, p_lo);
    const __m128d l_bb = _mm_sub_pd(lo, s_lo);
    const __m128d lost = x87_cert_sse2_abs(_mm_add_pd(_mm_sub_pd(s_lo, _mm_sub_pd(lo, l_bb)), _mm_sub_pd(p_lo, l_bb)));
    const __m128d sum = _mm_add_pd(s_hi, lo);
    const __m128d r_lo = _mm_sub_pd(lo, _mm_sub_pd(sum, s_hi));
    /* A zero keeps its sign: s_hi where nothing was added. */
    const __m128d r_hi = x87_cert_sse2_select(_mm_cmpeq_pd(lo, zero), s_hi, sum);
    /* x87_cert_rounding */
    const __m128d abs_r = x87_cert_sse2_abs(r_hi);
    const __m128d g_step = _mm_mul_pd(r_hi, _mm_set1_pd(1.0 / 1024.0));
    const __m128d grid = _mm_sub_pd(_mm_add_pd(r_lo, g_step), g_step);
    const __m128d near = _mm_add_pd(x87_cert_sse2_abs(_mm_sub_pd(r_lo, grid)), lost);
    const __m128d err = _mm_add_pd(lost, _mm_min_pd(near, _mm_mul_pd(_mm_set1_pd(X87_CERT_U64_GUARD), abs_r)));
    const __m128d dist = _mm_add_pd(x87_cert_sse2_abs(r_lo), _mm_mul_pd(err, _mm_set1_pd(1.0 + 1.0e-12)));
    const __m128d t_ok = _mm_cmple_pd(x87_cert_sse2_abs(tv), _mm_set1_pd(1.0e280));
    const __m128d s_ok = x87_cert_sse2_in_range(x87_cert_sse2_abs(sv), X87_CERT_F64_IN_MIN, X87_CERT_F64_IN_MAX);
    const __m128d r_ok = x87_cert_sse2_in_range(abs_r, X87_CERT_F64_MIN, X87_CERT_F64_MAX);
    const __m128d exact = _mm_cmpeq_pd(err, zero);
    const __m128d stored = _mm_or_pd(exact, _mm_cmplt_pd(dist, x87_cert_sse2_midpoint_limit(abs_r)));
    const __m128d gone = _mm_and_pd(exact, _mm_cmpeq_pd(r_hi, zero));
    const __m128d lane_ok = _mm_or_pd(s_zero, _mm_and_pd(s_ok, _mm_or_pd(gone, _mm_and_pd(r_ok, stored))));
    if (!x87_cert_sse2_all(_mm_and_pd(t_ok, lane_ok))) return false;
    _mm_storeu_pd(target, r_hi);
    return true;
}

/* 2-wide x86-64 SSE2/FMA certified scale pair: row[0..1] *= recip. */
X87_CERT_INLINE bool x87_cert_sse2_scale_pair_by_dd(double *row, x87_cert_dd_t recip)
{
    if (!x87_cert_round_nearest() || !x87_cert_dd_scale_safe(recip)) return false;
    const __m128d vv = _mm_loadu_pd(row);
    const __m128d abs_v = x87_cert_sse2_abs(vv);
    const __m128d rhi_v = _mm_set1_pd(recip.hi);
    const __m128d p_hi = _mm_mul_pd(rhi_v, vv);
    const __m128d v_zero = _mm_cmpeq_pd(vv, _mm_setzero_pd());

    if (x87_cert_sse2_all(v_zero)) {
        _mm_storeu_pd(row, p_hi);
        return true;
    }

    const __m128d rlo_v = _mm_set1_pd(recip.lo);
    const __m128d p_lo = x87_cert_sse2_two_prod_lo(rhi_v, vv, p_hi);
    const __m128d t = _mm_mul_pd(rlo_v, vv);
    const __m128d lo = _mm_add_pd(p_lo, t);
    const __m128d res_hi = _mm_add_pd(p_hi, lo);
    const __m128d res_bb = _mm_sub_pd(res_hi, p_hi);
    const __m128d res_lo = _mm_add_pd(_mm_sub_pd(p_hi, _mm_sub_pd(res_hi, res_bb)),
                                      _mm_sub_pd(lo, res_bb));

    const __m128d abs_res = x87_cert_sse2_abs(res_hi);
    const __m128d approx = _mm_mul_pd(_mm_set1_pd(2.0 * X87_CERT_U53_GUARD),
                                      _mm_add_pd(x87_cert_sse2_abs(p_lo), x87_cert_sse2_abs(t)));
    const __m128d err = _mm_mul_pd(
        _mm_add_pd(_mm_add_pd(_mm_mul_pd(_mm_set1_pd(recip.err), abs_v), approx),
                   _mm_mul_pd(_mm_set1_pd(X87_CERT_U64_GUARD), abs_res)),
        _mm_set1_pd(1.0 + 1.0e-12));
    const __m128d limit = x87_cert_sse2_midpoint_limit(abs_res);

    const __m128d v_ok = x87_cert_sse2_in_range(abs_v, X87_CERT_F64_IN_MIN, X87_CERT_F64_IN_MAX);
    const __m128d r_ok = x87_cert_sse2_in_range(abs_res, X87_CERT_F64_MIN, X87_CERT_F64_MAX);
    const __m128d c_ok = _mm_cmplt_pd(_mm_add_pd(x87_cert_sse2_abs(res_lo), err), limit);
    if (x87_cert_sse2_all(_mm_or_pd(v_zero, _mm_and_pd(v_ok, _mm_and_pd(r_ok, c_ok))))) {
        const __m128d out = _mm_or_pd(_mm_and_pd(v_zero, p_hi), _mm_andnot_pd(v_zero, res_hi));
        _mm_storeu_pd(row, out);
        return true;
    }
    return false;
}
#endif

#ifdef __cplusplus
}
#endif

#endif /* LIBX87_CERT_H */
