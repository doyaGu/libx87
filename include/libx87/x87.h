/* libx87/x87.h -- Portable pure-C IEEE-754 80-bit extended-precision
 * arithmetic and Intel x87 transcendental engine (zero external dependencies).
 *
 * Values use an explicit 64-bit significand and 16-bit sign/exponent,
 * independent of host `long double`. Two API layers share one engine:
 *   1. Stateless fast-value API (`x87_ctx_t`): passed by value with zero side
 *      effects and C11/C17 `_Generic` register helpers (`x87_load`, `x87_store`).
 *   2. Stateful x87 context (`x87_state_t`): owns precision, rounding,
 *      accumulated 6-bit IEEE-754/x87 exception flags, and optional 32-bit x86
 *      hardware x87 execution.
 */
#ifndef LIBX87_X87_H
#define LIBX87_X87_H

#include <stdbool.h>
#include <stdint.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Preserve ABI layout under caller packing directives. */
#pragma pack(push, 8)

typedef struct x87_float80 {
    uint64_t sig; /* 64-bit significand (bit 63 = explicit integer bit) */
    uint16_t se;  /* bit 15 = sign, bits 14..0 = biased exponent (bias 0x3fff) */
} x87_float80_t;

typedef enum x87_prec {
    X87_PREC_24 = 24,
    X87_PREC_53 = 53,
    X87_PREC_64 = 64
} x87_prec_t;

typedef enum x87_round {
    X87_ROUND_NEAREST = 0, /* Round to nearest even */
    X87_ROUND_DOWN    = 1, /* Round toward -infinity */
    X87_ROUND_UP      = 2, /* Round toward +infinity */
    X87_ROUND_TO_ZERO = 3  /* Round toward zero */
} x87_round_t;

typedef enum x87_rel {
    X87_LESS      = -1,
    X87_EQUAL     =  0,
    X87_GREATER   =  1,
    X87_UNORDERED =  2
} x87_rel_t;

typedef enum x87_exc {
    X87_EXC_INVALID   = 0x01,
    X87_EXC_DENORMAL  = 0x02,
    X87_EXC_DIVBYZERO = 0x04,
    X87_EXC_OVERFLOW  = 0x08,
    X87_EXC_UNDERFLOW = 0x10,
    X87_EXC_INEXACT   = 0x20
} x87_exc_t;

typedef struct x87_ctx {
    uint8_t prec;   /* x87_prec_t: 24, 53, or 64 */
    uint8_t round;  /* x87_round_t: 0..3 */
    bool fast_64rn; /* prec == 64 && round == X87_ROUND_NEAREST */
} x87_ctx_t;

typedef struct x87_state {
    x87_ctx_t ctx;
    unsigned flags;
    bool fast_inexact;
    bool native_arithmetic;
    bool native_transcendental;
} x87_state_t;

/* The inline paths must become straight-line code in the caller. As calls they
 * pass values in memory: MSVC then reads 16 bytes at once right after sig and se
 * were written one by one, and the processor waits for both writes. For the same
 * reason values go to and come from the general functions field by field: passing
 * the operand itself would give it an address, and returning either result as a
 * whole makes MSVC 2022 merge the two in a 16-byte copy. */
#if defined(_MSC_VER)
#define X87_INLINE static __forceinline
#elif defined(__GNUC__)
#define X87_INLINE static inline __attribute__((always_inline))
#else
#define X87_INLINE static inline
#endif

/* ── Value construction, encoding & sign operations ─────────────────────── */

X87_INLINE x87_float80_t x87_from_bits(uint16_t se, uint64_t sig)
{
    x87_float80_t r;
    r.sig = sig;
    r.se = se;
    return r;
}

X87_INLINE x87_float80_t x87_from_bytes(const uint8_t bytes[10])
{
    uint64_t sig = 0u;
    for (unsigned i = 0u; i < 8u; ++i) {
        sig |= (uint64_t)bytes[i] << (i * 8u);
    }
    const uint16_t se = (uint16_t)((unsigned)bytes[8] | ((unsigned)bytes[9] << 8));
    return x87_from_bits(se, sig);
}

X87_INLINE void x87_to_bytes(x87_float80_t value, uint8_t bytes[10])
{
    for (unsigned i = 0u; i < 8u; ++i) {
        bytes[i] = (uint8_t)(value.sig >> (i * 8u));
    }
    bytes[8] = (uint8_t)(value.se & 0xffu);
    bytes[9] = (uint8_t)(value.se >> 8);
}

X87_INLINE x87_float80_t x87_abs(x87_float80_t a)
{
    a.se = (uint16_t)(a.se & 0x7fffu);
    return a;
}

X87_INLINE x87_float80_t x87_neg(x87_float80_t a)
{
    a.se = (uint16_t)(a.se ^ 0x8000u);
    return a;
}

X87_INLINE x87_ctx_t x87_ctx_make(x87_prec_t prec, x87_round_t round)
{
    x87_ctx_t ctx;
    ctx.prec = (uint8_t)prec;
    ctx.round = (uint8_t)round;
    ctx.fast_64rn = (prec == X87_PREC_64 && round == X87_ROUND_NEAREST);
    return ctx;
}

X87_INLINE x87_ctx_t x87_ctx_default(void)
{
    return x87_ctx_make(X87_PREC_64, X87_ROUND_NEAREST);
}

X87_INLINE x87_ctx_t x87_ctx_from_cw(uint16_t cw)
{
    const unsigned pc = cw & 0x0300u;
    const x87_prec_t prec = (pc == 0x0000u) ? X87_PREC_24
                          : (pc == 0x0200u) ? X87_PREC_53
                          : X87_PREC_64;
    return x87_ctx_make(prec, (x87_round_t)((cw >> 10) & 3u));
}

/* Construct a 64-bit context following the host <fenv.h> rounding mode. */
x87_ctx_t x87_ctx_from_fenv(void);

/* ── Fast inline paths & optional native x86-32 paths ───────────────────── */

#include "detail/fast.h"
#if defined(_M_IX86) || defined(__i386__)
#include "detail/native.h"
#endif

/* ── General software implementations (stateless, no flag output) ───────── */

x87_float80_t x87_from_f32_slow(float v);
x87_float80_t x87_from_f64_slow(double v);
x87_float80_t x87_from_i32(int32_t v);
x87_float80_t x87_from_i64(int64_t v);
x87_float80_t x87_from_u32(uint32_t v);
x87_float80_t x87_from_u64(uint64_t v);
float x87_to_f32_slow(x87_ctx_t ctx, x87_float80_t a);
double x87_to_f64_slow(x87_ctx_t ctx, x87_float80_t a);

x87_float80_t x87_add_slow(x87_ctx_t ctx, x87_float80_t a, x87_float80_t b, unsigned neg_b);
x87_float80_t x87_mul_slow(x87_ctx_t ctx, x87_float80_t a, x87_float80_t b);
x87_float80_t x87_div_slow(x87_ctx_t ctx, x87_float80_t a, x87_float80_t b);
x87_float80_t x87_sqrt_slow(x87_ctx_t ctx, x87_float80_t a);
x87_rel_t x87_compare_slow(x87_float80_t a, x87_float80_t b);
x87_float80_t x87_round_int(x87_ctx_t ctx, x87_float80_t a);
x87_float80_t x87_scale(x87_ctx_t ctx, x87_float80_t a, x87_float80_t exp_val);

/* x87 constants (rounded according to RC, independent of PC). */
x87_float80_t x87_ln2(x87_ctx_t ctx);
x87_float80_t x87_log2e(x87_ctx_t ctx);
x87_float80_t x87_pi(x87_ctx_t ctx);
x87_float80_t x87_l2t(x87_ctx_t ctx);
x87_float80_t x87_lg2(x87_ctx_t ctx);

/* Intel x87 transcendentals & MSVC CRT asin/acos. */
x87_float80_t x87_sin_ex(x87_ctx_t ctx, x87_float80_t a, bool *out_of_range);
x87_float80_t x87_cos_ex(x87_ctx_t ctx, x87_float80_t a, bool *out_of_range);
x87_float80_t x87_tan_ex(x87_ctx_t ctx, x87_float80_t a, bool *out_of_range);
x87_float80_t x87_sin(x87_ctx_t ctx, x87_float80_t a);
x87_float80_t x87_cos(x87_ctx_t ctx, x87_float80_t a);
x87_float80_t x87_tan(x87_ctx_t ctx, x87_float80_t a);
x87_float80_t x87_atan2(x87_ctx_t ctx, x87_float80_t y, x87_float80_t x);
x87_float80_t x87_asin(x87_ctx_t ctx, x87_float80_t a);
x87_float80_t x87_acos(x87_ctx_t ctx, x87_float80_t a);
x87_float80_t x87_f2xm1(x87_ctx_t ctx, x87_float80_t a);
x87_float80_t x87_fyl2x(x87_ctx_t ctx, x87_float80_t x, x87_float80_t y);
x87_float80_t x87_exp(x87_ctx_t ctx, x87_float80_t a);

/* ── Stateless inline fast-path entry points ────────────────────────────── */

X87_INLINE x87_float80_t x87_from_f32(float v)
{
    x87_float80_t r;
    if (x87_fast_load_f32(v, &r)) return x87_from_bits(r.se, r.sig);
    r = x87_from_f32_slow(v);
    return x87_from_bits(r.se, r.sig);
}

X87_INLINE x87_float80_t x87_from_f64(double v)
{
    x87_float80_t r;
    if (x87_fast_load_f64(v, &r)) return x87_from_bits(r.se, r.sig);
    r = x87_from_f64_slow(v);
    return x87_from_bits(r.se, r.sig);
}

X87_INLINE float x87_to_f32(x87_ctx_t ctx, x87_float80_t a)
{
    float r;
    if (ctx.round == X87_ROUND_NEAREST && x87_fast_store_f32(a, &r, NULL)) return r;
    return x87_to_f32_slow(ctx, x87_from_bits(a.se, a.sig));
}

X87_INLINE double x87_to_f64(x87_ctx_t ctx, x87_float80_t a)
{
    double r;
    if (ctx.round == X87_ROUND_NEAREST && x87_fast_store_f64(a, &r, NULL)) return r;
    return x87_to_f64_slow(ctx, x87_from_bits(a.se, a.sig));
}

X87_INLINE x87_rel_t x87_compare(x87_float80_t a, x87_float80_t b)
{
    x87_rel_t r;
    if (x87_fast_compare(a, b, &r)) return r;
    return x87_compare_slow(x87_from_bits(a.se, a.sig), x87_from_bits(b.se, b.sig));
}

X87_INLINE x87_float80_t x87_add(x87_ctx_t ctx, x87_float80_t a, x87_float80_t b)
{
    x87_float80_t r;
    if (ctx.round == X87_ROUND_NEAREST && x87_fast_add(ctx.prec, a, b, 0u, &r, NULL))
        return x87_from_bits(r.se, r.sig);
    r = x87_add_slow(ctx, x87_from_bits(a.se, a.sig), x87_from_bits(b.se, b.sig), 0u);
    return x87_from_bits(r.se, r.sig);
}

X87_INLINE x87_float80_t x87_sub(x87_ctx_t ctx, x87_float80_t a, x87_float80_t b)
{
    x87_float80_t r;
    if (ctx.round == X87_ROUND_NEAREST && x87_fast_add(ctx.prec, a, b, 1u, &r, NULL))
        return x87_from_bits(r.se, r.sig);
    r = x87_add_slow(ctx, x87_from_bits(a.se, a.sig), x87_from_bits(b.se, b.sig), 1u);
    return x87_from_bits(r.se, r.sig);
}

X87_INLINE x87_float80_t x87_mul(x87_ctx_t ctx, x87_float80_t a, x87_float80_t b)
{
    x87_float80_t r;
    if (ctx.round == X87_ROUND_NEAREST && x87_fast_mul(ctx.prec, a, b, &r, NULL))
        return x87_from_bits(r.se, r.sig);
    r = x87_mul_slow(ctx, x87_from_bits(a.se, a.sig), x87_from_bits(b.se, b.sig));
    return x87_from_bits(r.se, r.sig);
}

X87_INLINE x87_float80_t x87_div(x87_ctx_t ctx, x87_float80_t a, x87_float80_t b)
{
    x87_float80_t r;
    if (ctx.round == X87_ROUND_NEAREST && x87_fast_div(ctx.prec, a, b, &r, NULL))
        return x87_from_bits(r.se, r.sig);
    r = x87_div_slow(ctx, x87_from_bits(a.se, a.sig), x87_from_bits(b.se, b.sig));
    return x87_from_bits(r.se, r.sig);
}

X87_INLINE x87_float80_t x87_sqrt(x87_ctx_t ctx, x87_float80_t a)
{
    x87_float80_t r;
    if (ctx.round == X87_ROUND_NEAREST && x87_fast_sqrt(ctx.prec, a, &r, NULL))
        return x87_from_bits(r.se, r.sig);
    r = x87_sqrt_slow(ctx, x87_from_bits(a.se, a.sig));
    return x87_from_bits(r.se, r.sig);
}

/* Round-trip through memory (FSTP m32/m64 + FLD). */
X87_INLINE x87_float80_t x87_round_f32(x87_ctx_t ctx, x87_float80_t a)
{
    return x87_from_f32(x87_to_f32(ctx, a));
}

X87_INLINE x87_float80_t x87_round_f64(x87_ctx_t ctx, x87_float80_t a)
{
    return x87_from_f64(x87_to_f64(ctx, a));
}

/* ── Stateful x87 API (accumulated exception flags & optional native x87) ─ */

void x87_state_init(x87_state_t *st, x87_prec_t prec, x87_round_t round);
/* Native x86-32 instructions update hardware status only. The state
 * accumulates software exceptions, including any software fallbacks. */
void x87_state_init_native(x87_state_t *st, x87_prec_t prec, x87_round_t round,
                           bool native_arithmetic, bool native_transcendental);
void x87_state_set_precision(x87_state_t *st, x87_prec_t prec);
void x87_state_set_rounding(x87_state_t *st, x87_round_t round);
unsigned x87_state_get_exceptions(const x87_state_t *st);
void x87_state_clear_exceptions(x87_state_t *st);
void x87_state_raise_exceptions(x87_state_t *st, unsigned flags);

x87_float80_t x87_state_load_f32_slow(x87_state_t *st, float v);
x87_float80_t x87_state_load_f64_slow(x87_state_t *st, double v);
x87_float80_t x87_state_load_i32(x87_state_t *st, int32_t v);
float x87_state_store_f32_slow(x87_state_t *st, x87_float80_t a);
double x87_state_store_f64_slow(x87_state_t *st, x87_float80_t a);
float x87_state_return_f32(x87_state_t *st, x87_float80_t a);
double x87_state_return_f64(x87_state_t *st, x87_float80_t a);

x87_float80_t x87_state_add_slow(x87_state_t *st, x87_float80_t a, x87_float80_t b, unsigned neg_b);
x87_float80_t x87_state_mul_slow(x87_state_t *st, x87_float80_t a, x87_float80_t b);
x87_float80_t x87_state_div_slow(x87_state_t *st, x87_float80_t a, x87_float80_t b);
x87_float80_t x87_state_sqrt_slow(x87_state_t *st, x87_float80_t a);
x87_rel_t x87_state_compare(x87_state_t *st, x87_float80_t a, x87_float80_t b, bool quiet);
x87_float80_t x87_state_round_int(x87_state_t *st, x87_float80_t a);
x87_float80_t x87_state_scale(x87_state_t *st, x87_float80_t a, x87_float80_t exp_val);

x87_float80_t x87_state_ln2(const x87_state_t *st);
x87_float80_t x87_state_log2e(const x87_state_t *st);
x87_float80_t x87_state_pi(const x87_state_t *st);
x87_float80_t x87_state_l2t(const x87_state_t *st);
x87_float80_t x87_state_lg2(const x87_state_t *st);

x87_float80_t x87_state_sin(x87_state_t *st, x87_float80_t a, bool *out_of_range);
x87_float80_t x87_state_cos(x87_state_t *st, x87_float80_t a, bool *out_of_range);
x87_float80_t x87_state_tan(x87_state_t *st, x87_float80_t a, bool *out_of_range);
x87_float80_t x87_state_atan2(x87_state_t *st, x87_float80_t y, x87_float80_t x);
x87_float80_t x87_state_asin(x87_state_t *st, x87_float80_t a);
x87_float80_t x87_state_acos(x87_state_t *st, x87_float80_t a);
x87_float80_t x87_state_f2xm1(x87_state_t *st, x87_float80_t a);
x87_float80_t x87_state_fyl2x(x87_state_t *st, x87_float80_t x, x87_float80_t y);
x87_float80_t x87_state_exp(x87_state_t *st, x87_float80_t a);

X87_INLINE bool x87_state_use_native(const x87_state_t *st)
{
#if defined(_M_IX86) || defined(__i386__)
    return st->ctx.fast_64rn && x87_native_control_matches();
#else
    (void)st;
    return false;
#endif
}

X87_INLINE x87_float80_t x87_state_load_f32(x87_state_t *st, float v)
{
#if defined(_M_IX86) || defined(__i386__)
    if (st->native_arithmetic && x87_state_use_native(st)) return x87_native_load_f32(v);
#endif
    x87_float80_t r;
    if (st->ctx.fast_64rn && x87_fast_load_f32(v, &r)) return x87_from_bits(r.se, r.sig);
    r = x87_state_load_f32_slow(st, v);
    return x87_from_bits(r.se, r.sig);
}

X87_INLINE x87_float80_t x87_state_load_f64(x87_state_t *st, double v)
{
#if defined(_M_IX86) || defined(__i386__)
    if (st->native_arithmetic && x87_state_use_native(st)) return x87_native_load_f64(v);
#endif
    x87_float80_t r;
    if (st->ctx.fast_64rn && x87_fast_load_f64(v, &r)) return x87_from_bits(r.se, r.sig);
    r = x87_state_load_f64_slow(st, v);
    return x87_from_bits(r.se, r.sig);
}

X87_INLINE float x87_state_store_f32(x87_state_t *st, x87_float80_t a)
{
#if defined(_M_IX86) || defined(__i386__)
    if (st->native_arithmetic && x87_state_use_native(st)) return x87_native_store_f32(a);
#endif
    float r;
    if (st->ctx.fast_64rn && x87_fast_store_f32(a, &r, &st->fast_inexact)) return r;
    return x87_state_store_f32_slow(st, x87_from_bits(a.se, a.sig));
}

X87_INLINE double x87_state_store_f64(x87_state_t *st, x87_float80_t a)
{
#if defined(_M_IX86) || defined(__i386__)
    if (st->native_arithmetic && x87_state_use_native(st)) return x87_native_store_f64(a);
#endif
    double r;
    if (st->ctx.fast_64rn && x87_fast_store_f64(a, &r, &st->fast_inexact)) return r;
    return x87_state_store_f64_slow(st, x87_from_bits(a.se, a.sig));
}

X87_INLINE x87_float80_t x87_state_add(x87_state_t *st, x87_float80_t a, x87_float80_t b)
{
#if defined(_M_IX86) || defined(__i386__)
    if (st->native_arithmetic && x87_state_use_native(st)) return x87_native_add(a, b);
#endif
    x87_float80_t r;
    if (st->ctx.round == X87_ROUND_NEAREST && x87_fast_add(st->ctx.prec, a, b, 0u, &r, &st->fast_inexact))
        return x87_from_bits(r.se, r.sig);
    r = x87_state_add_slow(st, x87_from_bits(a.se, a.sig), x87_from_bits(b.se, b.sig), 0u);
    return x87_from_bits(r.se, r.sig);
}

X87_INLINE x87_float80_t x87_state_sub(x87_state_t *st, x87_float80_t a, x87_float80_t b)
{
#if defined(_M_IX86) || defined(__i386__)
    if (st->native_arithmetic && x87_state_use_native(st)) return x87_native_sub(a, b);
#endif
    x87_float80_t r;
    if (st->ctx.round == X87_ROUND_NEAREST && x87_fast_add(st->ctx.prec, a, b, 1u, &r, &st->fast_inexact))
        return x87_from_bits(r.se, r.sig);
    r = x87_state_add_slow(st, x87_from_bits(a.se, a.sig), x87_from_bits(b.se, b.sig), 1u);
    return x87_from_bits(r.se, r.sig);
}

X87_INLINE x87_float80_t x87_state_mul(x87_state_t *st, x87_float80_t a, x87_float80_t b)
{
#if defined(_M_IX86) || defined(__i386__)
    if (st->native_arithmetic && x87_state_use_native(st)) return x87_native_mul(a, b);
#endif
    x87_float80_t r;
    if (st->ctx.round == X87_ROUND_NEAREST && x87_fast_mul(st->ctx.prec, a, b, &r, &st->fast_inexact))
        return x87_from_bits(r.se, r.sig);
    r = x87_state_mul_slow(st, x87_from_bits(a.se, a.sig), x87_from_bits(b.se, b.sig));
    return x87_from_bits(r.se, r.sig);
}

/* Keep the exact product of two binary32 inputs in an extended register. */
X87_INLINE x87_float80_t x87_state_mul_f32(x87_state_t *st, float a, float b)
{
    x87_float80_t x, y;
    if (!st->native_arithmetic && st->ctx.prec != X87_PREC_24 &&
        x87_fast_load_f32(a, &x) && x87_fast_load_f32(b, &y)) {
        const unsigned sign = (x.se ^ y.se) & 0x8000u;
        if (!x.sig || !y.sig) return x87_from_bits((uint16_t)sign, 0u);
        /* The 24-bit significands occupy the high bits of each 32-bit word. */
        const uint64_t product = (x.sig >> 32) * (y.sig >> 32);
        const unsigned carry = (unsigned)(product >> 63);
        const unsigned exp = (x.se & 0x7fffu) + (y.se & 0x7fffu) - 0x3fffu + carry;
        return x87_from_bits((uint16_t)(sign | exp), product << (1u - carry));
    }
    x = x87_state_load_f32(st, a);
    y = x87_state_load_f32(st, b);
    return x87_state_mul(st, x, y);
}

X87_INLINE x87_float80_t x87_state_div(x87_state_t *st, x87_float80_t a, x87_float80_t b)
{
#if defined(_M_IX86) || defined(__i386__)
    if (st->native_arithmetic && x87_state_use_native(st)) return x87_native_div(a, b);
#endif
    x87_float80_t r;
    if (st->ctx.round == X87_ROUND_NEAREST && x87_fast_div(st->ctx.prec, a, b, &r, &st->fast_inexact))
        return x87_from_bits(r.se, r.sig);
    r = x87_state_div_slow(st, x87_from_bits(a.se, a.sig), x87_from_bits(b.se, b.sig));
    return x87_from_bits(r.se, r.sig);
}

X87_INLINE x87_float80_t x87_state_sqrt(x87_state_t *st, x87_float80_t a)
{
#if defined(_M_IX86) || defined(__i386__)
    if (st->native_arithmetic && x87_state_use_native(st)) return x87_native_sqrt(a);
#endif
    x87_float80_t r;
    if (st->ctx.round == X87_ROUND_NEAREST && x87_fast_sqrt(st->ctx.prec, a, &r, &st->fast_inexact))
        return x87_from_bits(r.se, r.sig);
    r = x87_state_sqrt_slow(st, x87_from_bits(a.se, a.sig));
    return x87_from_bits(r.se, r.sig);
}

/* ── Single-rounding binary32 scalar operations ─────────────────────────── */

float x87_add_float(float first, float second);
float x87_multiply_float(float first, float second);

/* ── Hardware x87 control-word utilities (safe fallback on non-x86-32) ──── */

uint16_t x87_hw_read_cw(void);
uint16_t x87_hw_enter_extended(void);
void x87_hw_leave_extended(uint16_t saved_precision);

/* ── Register-style vector helper ───────────────────────────────────────── */

typedef struct x87_vec3 {
    x87_float80_t k[3];
} x87_vec3_t;

#pragma pack(pop)

#ifdef __cplusplus
}
#endif

/* C11/C17 type-generic register load/store macros. */
#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L && !defined(__cplusplus)

#define x87_load(value) _Generic((value), \
    float:    x87_from_f32,               \
    double:   x87_from_f64,               \
    int32_t:  x87_from_i32,               \
    int64_t:  x87_from_i64,               \
    uint32_t: x87_from_u32,               \
    uint64_t: x87_from_u64)(value)

/* Select on the unevaluated element type and evaluate the pointer once. */
#define X87_DEFINE_LOAD3(suffix, type)                                       \
    static inline x87_vec3_t x87_load3_##suffix(const volatile type *p)      \
    {                                                                        \
        x87_vec3_t v;                                                        \
        for (unsigned i = 0; i < 3u; ++i) v.k[i] = x87_from_##suffix(p[i]); \
        return v;                                                            \
    }
X87_DEFINE_LOAD3(f32, float)
X87_DEFINE_LOAD3(f64, double)
X87_DEFINE_LOAD3(i32, int32_t)
X87_DEFINE_LOAD3(i64, int64_t)
X87_DEFINE_LOAD3(u32, uint32_t)
X87_DEFINE_LOAD3(u64, uint64_t)
#undef X87_DEFINE_LOAD3

#define x87_load3(p) _Generic((p)[0], \
    float:    x87_load3_f32,          \
    double:   x87_load3_f64,          \
    int32_t:  x87_load3_i32,          \
    int64_t:  x87_load3_i64,          \
    uint32_t: x87_load3_u32,          \
    uint64_t: x87_load3_u64)(p)

#define x87_store(ctx, out, value) \
    ((void)(*(out) = _Generic((out), float *: x87_to_f32, double *: x87_to_f64)((ctx), (value))))

#endif /* C11+ _Generic */

#endif /* LIBX87_X87_H */
