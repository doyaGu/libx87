/* ext80.c -- IEEE-754 80-bit extended-precision arithmetic, conversions,
 * rounding, exception flags, and single-rounding binary32 helpers.
 */
#include "ext80_internal.h"

#include <fenv.h>

/* ── Host fenv context ──────────────────────────────────────────────────── */

x87_ctx_t x87_ctx_from_fenv(void)
{
    x87_round_t mode = X87_ROUND_NEAREST;
    switch (fegetround()) {
#ifdef FE_DOWNWARD
    case FE_DOWNWARD: mode = X87_ROUND_DOWN; break;
#endif
#ifdef FE_UPWARD
    case FE_UPWARD: mode = X87_ROUND_UP; break;
#endif
#ifdef FE_TOWARDZERO
    case FE_TOWARDZERO: mode = X87_ROUND_TO_ZERO; break;
#endif
    default: break;
    }
    return x87_ctx_make(X87_PREC_64, mode);
}

/* ── Universal IEEE-754 / x87 round-and-pack ────────────────────────────── */

static inline x87_float80_t ext80_round_pack_inline(x87_ctx_t ctx, uint32_t sign, int exp,
                                                    uint64_t sig, uint64_t rest, unsigned *flags)
{
    const uint64_t step = (ctx.prec == X87_PREC_64) ? UINT64_C(1)
                        : (ctx.prec == X87_PREC_53) ? (UINT64_C(1) << 11)
                        : (UINT64_C(1) << 40);
    const uint64_t mask = ~(step - UINT64_C(1));
    const uint64_t half = UINT64_C(1) << 63;

    if (X87_UNLIKELY(exp <= 0)) {
        bool is_tiny = (exp < 0);
        if (!is_tiny) {
            const uint64_t u_sig = sig & mask;
            uint64_t u_rest = rest;
            if (ctx.prec == X87_PREC_53) {
                u_rest = (sig << 53) | (uint64_t)(rest != 0u);
            } else if (ctx.prec == X87_PREC_24) {
                u_rest = (sig << 24) | (uint64_t)(rest != 0u);
            }
            bool u_up = false;
            if (ctx.round == X87_ROUND_NEAREST) {
                u_up = (u_rest > half) || (u_rest == half && (u_sig & step) != 0u);
            } else if (ctx.round == X87_ROUND_DOWN) {
                u_up = (sign != 0u) && (u_rest != 0u);
            } else if (ctx.round == X87_ROUND_UP) {
                u_up = (sign == 0u) && (u_rest != 0u);
            }
            is_tiny = !(u_up && (u_sig + step) == 0u);
        }

        const x87_u128_t shifted = u128_shr_jam(u128_make(sig, rest), 1 - exp);
        sig = shifted.hi;
        rest = shifted.lo;
        uint64_t r_sig = sig & mask;
        uint64_t r_rest = rest;
        if (ctx.prec == X87_PREC_53) {
            r_rest = (sig << 53) | (uint64_t)(rest != 0u);
        } else if (ctx.prec == X87_PREC_24) {
            r_rest = (sig << 24) | (uint64_t)(rest != 0u);
        }
        bool up = false;
        if (ctx.round == X87_ROUND_NEAREST) {
            up = (r_rest > half) || (r_rest == half && (r_sig & step) != 0u);
        } else if (ctx.round == X87_ROUND_DOWN) {
            up = (sign != 0u) && (r_rest != 0u);
        } else if (ctx.round == X87_ROUND_UP) {
            up = (sign == 0u) && (r_rest != 0u);
        }
        if (up) r_sig += step;
        if (r_rest != 0u) {
            x87_raise(flags, X87_EXC_INEXACT | (is_tiny ? (unsigned)X87_EXC_UNDERFLOW : 0u));
        }
        if ((r_sig & X87_IBIT) != 0u) {
            return x87_from_bits((uint16_t)((sign << 15) | 1u), r_sig);
        }
        return x87_from_bits((uint16_t)(sign << 15), r_sig);
    }

    uint64_t r_sig = sig & mask;
    uint64_t r_rest = rest;
    if (ctx.prec == X87_PREC_53) {
        r_rest = (sig << 53) | (uint64_t)(rest != 0u);
    } else if (ctx.prec == X87_PREC_24) {
        r_rest = (sig << 24) | (uint64_t)(rest != 0u);
    }
    bool up = false;
    if (ctx.round == X87_ROUND_NEAREST) {
        up = (r_rest > half) || (r_rest == half && (r_sig & step) != 0u);
    } else if (ctx.round == X87_ROUND_DOWN) {
        up = (sign != 0u) && (r_rest != 0u);
    } else if (ctx.round == X87_ROUND_UP) {
        up = (sign == 0u) && (r_rest != 0u);
    }
    if (up) {
        r_sig += step;
        if (r_sig == 0u) {
            r_sig = X87_IBIT;
            ++exp;
        }
    }
    if (X87_UNLIKELY(exp >= 0x7fff)) {
        x87_raise(flags, X87_EXC_OVERFLOW | X87_EXC_INEXACT);
        const bool to_inf = (ctx.round == X87_ROUND_NEAREST) ||
                            (ctx.round == X87_ROUND_UP && sign == 0u) ||
                            (ctx.round == X87_ROUND_DOWN && sign != 0u);
        if (to_inf) {
            return x87_from_bits((uint16_t)((sign << 15) | 0x7fffu), X87_IBIT);
        }
        return x87_from_bits((uint16_t)((sign << 15) | 0x7ffeu), UINT64_MAX & mask);
    }
    if (r_rest != 0u) {
        x87_raise(flags, X87_EXC_INEXACT);
    }
    return x87_from_bits((uint16_t)((sign << 15) | (uint32_t)exp), r_sig);
}

x87_float80_t x87_round_pack_f(x87_ctx_t ctx, uint32_t sign, int exp,
                               uint64_t sig, uint64_t rest, unsigned *flags)
{
    return ext80_round_pack_inline(ctx, sign, exp, sig, rest, flags);
}

/* ── Conversions ────────────────────────────────────────────────────────── */

x87_float80_t x87_from_f32_f(float v, unsigned *flags)
{
    uint32_t bits;
    memcpy(&bits, &v, sizeof(bits));
    const uint32_t sign = bits >> 31;
    const uint32_t exp = (bits >> 23) & 0xffu;
    const uint32_t frac = bits & 0x7fffffu;
    if (exp == 0xffu) {
        if (frac == 0u) return x87_from_bits((uint16_t)((sign << 15) | 0x7fffu), X87_IBIT);
        if ((frac & 0x400000u) == 0u) x87_raise(flags, X87_EXC_INVALID);
        return x87_from_bits((uint16_t)((sign << 15) | 0x7fffu),
                             X87_IBIT | X87_QBIT | ((uint64_t)frac << 40));
    }
    if (exp == 0u) {
        if (frac == 0u) return x87_from_bits((uint16_t)(sign << 15), 0u);
        x87_raise(flags, X87_EXC_DENORMAL);
        uint64_t sig = (uint64_t)frac << 40;
        const int lz = x87_clz64(sig);
        sig <<= lz;
        const int e = 0x3fff - 126 - lz;
        return x87_from_bits((uint16_t)((sign << 15) | (uint32_t)e), sig);
    }
    return x87_from_bits((uint16_t)((sign << 15) | (exp - 127u + 0x3fffu)),
                         ((uint64_t)frac | UINT64_C(0x800000)) << 40);
}

x87_float80_t x87_from_f64_f(double v, unsigned *flags)
{
    uint64_t bits;
    memcpy(&bits, &v, sizeof(bits));
    const uint32_t sign = (uint32_t)(bits >> 63);
    const uint32_t exp = (uint32_t)((bits >> 52) & 0x7ffu);
    const uint64_t frac = bits & UINT64_C(0xfffffffffffff);
    if (exp == 0x7ffu) {
        if (frac == 0u) return x87_from_bits((uint16_t)((sign << 15) | 0x7fffu), X87_IBIT);
        if ((frac & (UINT64_C(1) << 51)) == 0u) x87_raise(flags, X87_EXC_INVALID);
        return x87_from_bits((uint16_t)((sign << 15) | 0x7fffu),
                             X87_IBIT | X87_QBIT | (frac << 11));
    }
    if (exp == 0u) {
        if (frac == 0u) return x87_from_bits((uint16_t)(sign << 15), 0u);
        x87_raise(flags, X87_EXC_DENORMAL);
        uint64_t sig = frac << 11;
        const int lz = x87_clz64(sig);
        sig <<= lz;
        const int e = 0x3fff - 1022 - lz;
        return x87_from_bits((uint16_t)((sign << 15) | (uint32_t)e), sig);
    }
    return x87_from_bits((uint16_t)((sign << 15) | (exp - 1023u + 0x3fffu)),
                         (frac | (UINT64_C(1) << 52)) << 11);
}

x87_float80_t x87_from_f32_slow(float v)
{
    return x87_from_f32_f(v, NULL);
}

x87_float80_t x87_from_f64_slow(double v)
{
    return x87_from_f64_f(v, NULL);
}

x87_float80_t x87_from_i32(int32_t v)
{
    if (v == 0) return x87_from_bits(0u, 0u);
    const uint32_t sign = (v < 0) ? 1u : 0u;
    const uint64_t mag = (v < 0) ? (uint64_t)(-(int64_t)v) : (uint64_t)v;
    const int lz = x87_clz64(mag);
    return x87_from_bits((uint16_t)((sign << 15) | (uint32_t)(0x3fff + 63 - lz)), mag << lz);
}

x87_float80_t x87_from_i64(int64_t v)
{
    if (v == 0) return x87_from_bits(0u, 0u);
    const uint32_t sign = (v < 0) ? 1u : 0u;
    const uint64_t mag = (v < 0) ? (uint64_t)(0u - (uint64_t)v) : (uint64_t)v;
    const int lz = x87_clz64(mag);
    return x87_from_bits((uint16_t)((sign << 15) | (uint32_t)(0x3fff + 63 - lz)), mag << lz);
}

x87_float80_t x87_from_u32(uint32_t v)
{
    if (v == 0u) return x87_from_bits(0u, 0u);
    const uint64_t mag = (uint64_t)v;
    const int lz = x87_clz64(mag);
    return x87_from_bits((uint16_t)(0x3fff + 63 - lz), mag << lz);
}

x87_float80_t x87_from_u64(uint64_t v)
{
    if (v == 0u) return x87_from_bits(0u, 0u);
    const int lz = x87_clz64(v);
    return x87_from_bits((uint16_t)(0x3fff + 63 - lz), v << lz);
}

static uint64_t x87_narrow_ieee_f(x87_ctx_t ctx, x87_float80_t a,
                                  int sig_bits, int bias, int max_exp,
                                  unsigned *flags)
{
    const uint32_t sign = (uint32_t)(a.se >> 15);
    const int exp_bits = sig_bits - 1;
    const uint64_t frac_mask = (UINT64_C(1) << exp_bits) - UINT64_C(1);
    const uint64_t sign_shift = (uint64_t)sign << (sig_bits == 53 ? 63 : 31);
    const uint64_t qbit = UINT64_C(1) << (exp_bits - 1);

    if (x87_is_unsupported(a)) {
        x87_raise(flags, X87_EXC_INVALID);
        const uint64_t neg_sign = UINT64_C(1) << (sig_bits == 53 ? 63 : 31);
        return neg_sign | ((uint64_t)max_exp << exp_bits) | qbit;
    }
    if (x87_is_zero(a)) {
        return sign_shift;
    }
    if ((a.se & 0x7fffu) == 0x7fffu) {
        if ((a.sig & ~X87_IBIT) != 0u) {
            if (x87_is_snan(a)) x87_raise(flags, X87_EXC_INVALID);
            const uint64_t payload = (a.sig >> (64 - sig_bits)) & frac_mask;
            return sign_shift | ((uint64_t)max_exp << exp_bits) | qbit | payload;
        }
        return sign_shift | ((uint64_t)max_exp << exp_bits);
    }

    /* Notice: ext80 subnormals (exp == 0, sig != 0) underflow binary32/64
     * without raising DENORMAL, matching SoftFloat3e extF80_to_f32/f64. */
    int exp_n = (int)(a.se & 0x7fffu);
    uint64_t sig = a.sig;
    if (exp_n == 0) {
        exp_n = 1;
        if ((sig & X87_IBIT) == 0u) {
            const int lz = x87_clz64(sig);
            sig <<= lz;
            exp_n -= lz;
        }
    }
    int biased = exp_n - 0x3fff + bias;

    uint64_t kept = 0u;
    uint64_t rest = 0u;
    const uint64_t half = UINT64_C(1) << 63;
    const bool is_tiny_pre = (biased <= 0);
    bool is_tiny_post = (biased < 0);
    if (is_tiny_pre) {
        if (!is_tiny_post) {
            uint64_t u_kept = sig >> (64 - sig_bits);
            const uint64_t u_rest = sig << sig_bits;
            bool u_up = false;
            if (ctx.round == X87_ROUND_NEAREST) {
                u_up = (u_rest > half) || (u_rest == half && (u_kept & 1u) != 0u);
            } else if (ctx.round == X87_ROUND_DOWN) {
                u_up = (sign != 0u) && (u_rest != 0u);
            } else if (ctx.round == X87_ROUND_UP) {
                u_up = (sign == 0u) && (u_rest != 0u);
            }
            if (u_up) ++u_kept;
            is_tiny_post = ((u_kept >> sig_bits) == 0u);
        }
        const int total_shift = (64 - sig_bits) + (1 - biased);
        if (total_shift < 64) {
            kept = sig >> total_shift;
            rest = sig << (64 - total_shift);
        } else if (total_shift == 64) {
            kept = 0u;
            rest = sig;
        } else if (total_shift < 128) {
            const int s = total_shift - 64;
            kept = 0u;
            rest = (sig >> s) | (uint64_t)((sig << (64 - s)) != 0u);
        } else {
            kept = 0u;
            rest = (uint64_t)(sig != 0u);
        }
        biased = 0;
    } else {
        kept = sig >> (64 - sig_bits);
        rest = sig << sig_bits;
    }

    bool up = false;
    if (ctx.round == X87_ROUND_NEAREST) {
        up = (rest > half) || (rest == half && (kept & 1u) != 0u);
    } else if (ctx.round == X87_ROUND_DOWN) {
        up = (sign != 0u) && (rest != 0u);
    } else if (ctx.round == X87_ROUND_UP) {
        up = (sign == 0u) && (rest != 0u);
    }
    if (up) ++kept;

    if (is_tiny_pre) {
        if (rest != 0u) {
            x87_raise(flags, X87_EXC_INEXACT | (is_tiny_post ? (unsigned)X87_EXC_UNDERFLOW : 0u));
        }
        if ((kept >> exp_bits) != 0u) {
            biased = 1;
            kept &= frac_mask;
        }
        return sign_shift | ((uint64_t)biased << exp_bits) | kept;
    }

    if ((kept >> sig_bits) != 0u) {
        kept >>= 1;
        ++biased;
    }
    if (biased >= max_exp) {
        x87_raise(flags, X87_EXC_OVERFLOW | X87_EXC_INEXACT);
        const bool to_inf = (ctx.round == X87_ROUND_NEAREST) ||
                            (ctx.round == X87_ROUND_UP && sign == 0u) ||
                            (ctx.round == X87_ROUND_DOWN && sign != 0u);
        if (to_inf) {
            return sign_shift | ((uint64_t)max_exp << exp_bits);
        }
        return sign_shift | ((uint64_t)(max_exp - 1) << exp_bits) | frac_mask;
    }
    if (rest != 0u) {
        x87_raise(flags, X87_EXC_INEXACT);
    }
    return sign_shift | ((uint64_t)biased << exp_bits) | (kept & frac_mask);
}

float x87_to_f32_f(x87_ctx_t ctx, x87_float80_t a, unsigned *flags)
{
    const uint32_t bits = (uint32_t)x87_narrow_ieee_f(ctx, a, 24, 127, 0xff, flags);
    float r;
    memcpy(&r, &bits, sizeof(r));
    return r;
}

double x87_to_f64_f(x87_ctx_t ctx, x87_float80_t a, unsigned *flags)
{
    const uint64_t bits = x87_narrow_ieee_f(ctx, a, 53, 1023, 0x7ff, flags);
    double r;
    memcpy(&r, &bits, sizeof(r));
    return r;
}

float x87_to_f32_slow(x87_ctx_t ctx, x87_float80_t a)
{
    return x87_to_f32_f(ctx, a, NULL);
}

double x87_to_f64_slow(x87_ctx_t ctx, x87_float80_t a)
{
    return x87_to_f64_f(ctx, a, NULL);
}

/* ── Core arithmetic: add / sub / mul / div / sqrt / compare ────────────── */

static inline x87_float80_t ext80_add_normals(x87_ctx_t ctx, uint16_t a_se, uint16_t b_se,
                                              int a_exp, uint64_t a_sig,
                                              int b_exp, uint64_t b_sig, unsigned *flags)
{
    const bool swap = (a_exp < b_exp) || (a_exp == b_exp && a_sig < b_sig);
    const uint64_t big_sig = swap ? b_sig : a_sig;
    const uint64_t lesser_sig = swap ? a_sig : b_sig;
    const int big_exp = swap ? b_exp : a_exp;
    const int gap = big_exp - (swap ? a_exp : b_exp);
    const uint32_t sign = (uint32_t)((swap ? b_se : a_se) >> 15);

#if defined(__SIZEOF_INT128__) && (defined(__x86_64__) || defined(__aarch64__))
    __extension__ typedef unsigned __int128 nu128;
    if (((a_se ^ b_se) & 0x8000u) == 0u) {
        nu128 aligned;
        if (gap < 64) {
            aligned = ((nu128)lesser_sig << 63) >> gap;
        } else if (gap < 127) {
            const int s = gap - 63;
            aligned = (nu128)(lesser_sig >> s) | (nu128)((lesser_sig << (64 - s)) != 0u);
        } else {
            aligned = (nu128)1u;
        }
        const nu128 sum = ((nu128)big_sig << 63) + aligned;
        const uint64_t hi = (uint64_t)(sum >> 64);
        const uint64_t lo = (uint64_t)sum;
        const uint64_t carry = hi >> 63;
        const uint64_t sig = carry ? hi : ((hi << 1) | (lo >> 63));
        const uint64_t rest = carry ? lo : (lo << 1);
        return ext80_round_pack_inline(ctx, sign, big_exp + (int)carry, sig, rest, flags);
    }

    if (gap == 0 && big_sig == lesser_sig) {
        return x87_from_bits((uint16_t)(ctx.round == X87_ROUND_DOWN ? 0x8000u : 0u), 0u);
    }
    nu128 aligned;
    if (gap < 64) {
        aligned = ((nu128)lesser_sig << 64) >> gap;
    } else if (gap < 128) {
        const int s = gap - 64;
        aligned = (nu128)(lesser_sig >> s) | (nu128)(s > 0 && (lesser_sig << (64 - s)) != 0u);
    } else {
        aligned = (nu128)1u;
    }
    const nu128 diff = ((nu128)big_sig << 64) - aligned;
    const uint64_t d_hi = (uint64_t)(diff >> 64);
    const uint64_t d_lo = (uint64_t)diff;
    const int shift = d_hi ? x87_clz64(d_hi) : 64 + x87_clz64(d_lo);
    const nu128 norm = diff << shift;
    return ext80_round_pack_inline(ctx, sign, big_exp - shift, (uint64_t)(norm >> 64), (uint64_t)norm, flags);
#else
    if (((a_se ^ b_se) & 0x8000u) == 0u) {
        const x87_u128_t aligned = u128_shr_jam(u128_make(lesser_sig >> 1, lesser_sig << 63), gap);
        const uint64_t lo = (big_sig << 63) + aligned.lo;
        const uint64_t hi = (big_sig >> 1) + aligned.hi + (uint64_t)(lo < (big_sig << 63));
        const uint64_t carry = hi >> 63;
        const uint64_t sig = carry ? hi : ((hi << 1) | (lo >> 63));
        const uint64_t rest = carry ? lo : (lo << 1);
        return ext80_round_pack_inline(ctx, sign, big_exp + (int)carry, sig, rest, flags);
    }

    if (gap == 0 && big_sig == lesser_sig) {
        return x87_from_bits((uint16_t)(ctx.round == X87_ROUND_DOWN ? 0x8000u : 0u), 0u);
    }
    const x87_u128_t aligned = u128_shr_jam(u128_make(lesser_sig, 0u), gap);
    uint64_t lo = 0u - aligned.lo;
    uint64_t hi = big_sig - aligned.hi - (uint64_t)(aligned.lo != 0u);
    const int shift = hi ? x87_clz64(hi) : 64 + x87_clz64(lo);
    if (shift >= 64) {
        hi = lo << (shift - 64);
        lo = 0u;
    } else if (shift > 0) {
        hi = (hi << shift) | (lo >> (64 - shift));
        lo <<= shift;
    }
    return ext80_round_pack_inline(ctx, sign, big_exp - shift, hi, lo, flags);
#endif
}

x87_float80_t x87_add_f(x87_ctx_t ctx, x87_float80_t a, x87_float80_t b,
                        unsigned neg_b, unsigned *flags)
{
    if (x87_fast_is_normal(a) && x87_fast_is_normal(b)) {
        const uint16_t b_se = (uint16_t)(b.se ^ (neg_b << 15));
        return ext80_add_normals(ctx, a.se, b_se,
                                 (int)(a.se & 0x7fffu), a.sig,
                                 (int)(b_se & 0x7fffu), b.sig, flags);
    }
    if (x87_is_unsupported(a) || x87_is_unsupported(b)) {
        x87_raise(flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    if (x87_is_nan(a) || x87_is_nan(b)) {
        return x87_propagate_nan_f(a, b, flags);
    }

    b.se = (uint16_t)(b.se ^ (neg_b << 15));

    const bool a_inf = x87_is_inf(a);
    const bool b_inf = x87_is_inf(b);
    if (a_inf || b_inf) {
        if (a_inf && b_inf && ((a.se ^ b.se) & 0x8000u) != 0u) {
            x87_raise(flags, X87_EXC_INVALID);
            return x87_default_nan();
        }
        if ((!a_inf && x87_is_denormal(a)) || (!b_inf && x87_is_denormal(b))) {
            x87_raise(flags, X87_EXC_DENORMAL);
        }
        return a_inf ? a : b;
    }

    const bool a_zero = x87_is_zero(a);
    const bool b_zero = x87_is_zero(b);
    if (a_zero && b_zero) {
        const uint32_t s = (ctx.round == X87_ROUND_DOWN)
            ? (uint32_t)((a.se | b.se) & 0x8000u)
            : (uint32_t)((a.se & b.se) & 0x8000u);
        return x87_from_bits((uint16_t)s, 0u);
    }
    if (a_zero) {
        int e;
        uint64_t s;
        x87_norm_finite_f(b, &e, &s, flags);
        return ext80_round_pack_inline(ctx, (uint32_t)(b.se >> 15), e, s, 0u, flags);
    }
    if (b_zero) {
        int e;
        uint64_t s;
        x87_norm_finite_f(a, &e, &s, flags);
        return ext80_round_pack_inline(ctx, (uint32_t)(a.se >> 15), e, s, 0u, flags);
    }

    int a_exp, b_exp;
    uint64_t a_sig, b_sig;
    x87_norm_finite_f(a, &a_exp, &a_sig, flags);
    x87_norm_finite_f(b, &b_exp, &b_sig, flags);
    return ext80_add_normals(ctx, a.se, b.se, a_exp, a_sig, b_exp, b_sig, flags);
}

x87_float80_t x87_mul_f(x87_ctx_t ctx, x87_float80_t a, x87_float80_t b, unsigned *flags)
{
    if (x87_fast_is_normal(a) && x87_fast_is_normal(b)) {
        const uint32_t sign = (uint32_t)((a.se ^ b.se) >> 15);
        const x87_u128_t p = u128_mul64(a.sig, b.sig);
        const uint64_t carry = p.hi >> 63;
        const uint64_t sig = carry ? p.hi : ((p.hi << 1) | (p.lo >> 63));
        const uint64_t rest = carry ? p.lo : (p.lo << 1);
        return ext80_round_pack_inline(ctx, sign,
            (int)(a.se & 0x7fffu) + (int)(b.se & 0x7fffu) - 0x3fff + (int)carry, sig, rest, flags);
    }
    if (x87_is_unsupported(a) || x87_is_unsupported(b)) {
        x87_raise(flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    if (x87_is_nan(a) || x87_is_nan(b)) {
        return x87_propagate_nan_f(a, b, flags);
    }
    const uint32_t sign = (uint32_t)((a.se ^ b.se) >> 15);
    const bool a_inf = x87_is_inf(a);
    const bool b_inf = x87_is_inf(b);
    const bool a_zero = x87_is_zero(a);
    const bool b_zero = x87_is_zero(b);
    if (a_inf || b_inf) {
        if (a_zero || b_zero) {
            x87_raise(flags, X87_EXC_INVALID);
            return x87_default_nan();
        }
        if ((!a_inf && x87_is_denormal(a)) || (!b_inf && x87_is_denormal(b))) {
            x87_raise(flags, X87_EXC_DENORMAL);
        }
        return x87_from_bits((uint16_t)((sign << 15) | 0x7fffu), X87_IBIT);
    }
    if (a_zero || b_zero) {
        if ((!a_zero && x87_is_denormal(a)) || (!b_zero && x87_is_denormal(b))) {
            x87_raise(flags, X87_EXC_DENORMAL);
        }
        return x87_from_bits((uint16_t)(sign << 15), 0u);
    }
    int a_exp, b_exp;
    uint64_t a_sig, b_sig;
    x87_norm_finite_f(a, &a_exp, &a_sig, flags);
    x87_norm_finite_f(b, &b_exp, &b_sig, flags);
    const x87_u128_t p = u128_mul64(a_sig, b_sig);
    const uint64_t carry = p.hi >> 63;
    const uint64_t sig = carry ? p.hi : ((p.hi << 1) | (p.lo >> 63));
    const uint64_t rest = carry ? p.lo : (p.lo << 1);
    return ext80_round_pack_inline(ctx, sign, a_exp + b_exp - 0x3fff + (int)carry, sig, rest, flags);
}

x87_float80_t x87_div_f(x87_ctx_t ctx, x87_float80_t a, x87_float80_t b, unsigned *flags)
{
    if (x87_fast_is_normal(a) && x87_fast_is_normal(b)) {
        const uint32_t sign = (uint32_t)((a.se ^ b.se) >> 15);
        int exp = (int)(a.se & 0x7fffu) - (int)(b.se & 0x7fffu) + 0x3fff;
        uint64_t hi, lo;
        if (a.sig >= b.sig) {
            hi = a.sig >> 1;
            lo = a.sig << 63;
        } else {
            hi = a.sig;
            lo = 0u;
            --exp;
        }
        uint64_t rem;
        const uint64_t q = u128_div64(hi, lo, b.sig, &rem);
        const uint64_t half = UINT64_C(1) << 63;
        const uint64_t rest = (rem == 0u) ? 0u
                            : (rem > b.sig - rem) ? (half | 1u)
                            : (rem == b.sig - rem) ? half : 1u;
        return ext80_round_pack_inline(ctx, sign, exp, q, rest, flags);
    }
    if (x87_is_unsupported(a) || x87_is_unsupported(b)) {
        x87_raise(flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    if (x87_is_nan(a) || x87_is_nan(b)) {
        return x87_propagate_nan_f(a, b, flags);
    }
    const uint32_t sign = (uint32_t)((a.se ^ b.se) >> 15);
    const bool a_inf = x87_is_inf(a);
    const bool b_inf = x87_is_inf(b);
    const bool a_zero = x87_is_zero(a);
    const bool b_zero = x87_is_zero(b);
    if (a_inf) {
        if (b_inf) {
            x87_raise(flags, X87_EXC_INVALID);
            return x87_default_nan();
        }
        if (x87_is_denormal(b)) x87_raise(flags, X87_EXC_DENORMAL);
        return x87_from_bits((uint16_t)((sign << 15) | 0x7fffu), X87_IBIT);
    }
    if (b_inf) {
        if (x87_is_denormal(a)) x87_raise(flags, X87_EXC_DENORMAL);
        return x87_from_bits((uint16_t)(sign << 15), 0u);
    }
    if (b_zero) {
        if (a_zero) {
            x87_raise(flags, X87_EXC_INVALID);
            return x87_default_nan();
        }
        x87_raise(flags, X87_EXC_DIVBYZERO);
        return x87_from_bits((uint16_t)((sign << 15) | 0x7fffu), X87_IBIT);
    }
    if (a_zero) {
        if (x87_is_denormal(b)) x87_raise(flags, X87_EXC_DENORMAL);
        return x87_from_bits((uint16_t)(sign << 15), 0u);
    }

    int a_exp, b_exp;
    uint64_t a_sig, b_sig;
    x87_norm_finite_f(a, &a_exp, &a_sig, flags);
    x87_norm_finite_f(b, &b_exp, &b_sig, flags);
    int exp = a_exp - b_exp + 0x3fff;
    uint64_t hi, lo;
    if (a_sig >= b_sig) {
        hi = a_sig >> 1;
        lo = a_sig << 63;
    } else {
        hi = a_sig;
        lo = 0u;
        --exp;
    }
    uint64_t rem;
    const uint64_t q = u128_div64(hi, lo, b_sig, &rem);
    const uint64_t half = UINT64_C(1) << 63;
    const uint64_t rest = (rem == 0u) ? 0u
                        : (rem > b_sig - rem) ? (half | 1u)
                        : (rem == b_sig - rem) ? half : 1u;
    return ext80_round_pack_inline(ctx, sign, exp, q, rest, flags);
}

x87_float80_t x87_sqrt_f(x87_ctx_t ctx, x87_float80_t a, unsigned *flags)
{
    if (x87_is_unsupported(a)) {
        x87_raise(flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    if (x87_is_nan(a)) return x87_quiet_nan_f(a, flags);
    if (x87_is_zero(a)) return a;
    if ((a.se & 0x8000u) != 0u) {
        x87_raise(flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    if (x87_is_inf(a)) return a;

    int exp_n;
    uint64_t sig;
    x87_norm_finite_f(a, &exp_n, &sig, flags);
    const int e_unb = exp_n - 0x3fff;
    const unsigned odd = (unsigned)e_unb & 1u;
    const int res_exp = (e_unb - (int)odd) / 2 + 0x3fff;
    uint64_t rest;
    const uint64_t q = x87_fast_sqrt_parts(sig, odd, &rest);
    return x87_round_pack_f(ctx, 0u, res_exp, q, rest, flags);
}

x87_rel_t x87_compare_f(x87_float80_t a, x87_float80_t b, bool quiet, unsigned *flags)
{
    if (x87_is_unsupported(a) || x87_is_unsupported(b) ||
        x87_is_snan(a) || x87_is_snan(b)) {
        x87_raise(flags, X87_EXC_INVALID);
        return X87_UNORDERED;
    }
    if (x87_is_nan(a) || x87_is_nan(b)) {
        if (!quiet) x87_raise(flags, X87_EXC_INVALID);
        return X87_UNORDERED;
    }
    if (x87_is_denormal(a) || x87_is_denormal(b)) {
        x87_raise(flags, X87_EXC_DENORMAL);
    }

    const bool az = x87_is_zero(a);
    const bool bz = x87_is_zero(b);
    if (az && bz) return X87_EQUAL;
    const uint32_t sa = (uint32_t)(a.se >> 15);
    const uint32_t sb = (uint32_t)(b.se >> 15);
    if (az) return sb ? X87_GREATER : X87_LESS;
    if (bz) return sa ? X87_LESS : X87_GREATER;
    if (sa != sb) return sa ? X87_LESS : X87_GREATER;

    const bool ai = x87_is_inf(a);
    const bool bi = x87_is_inf(b);
    if (ai || bi) {
        if (ai && bi) return X87_EQUAL;
        const bool a_bigger = ai;
        return (a_bigger ^ (sa != 0u)) ? X87_GREATER : X87_LESS;
    }

    int ae, be;
    uint64_t as, bs;
    x87_norm_finite_f(a, &ae, &as, NULL);
    x87_norm_finite_f(b, &be, &bs, NULL);
    if (ae == be && as == bs) return X87_EQUAL;
    const bool a_bigger = (ae > be) || (ae == be && as > bs);
    return (a_bigger ^ (sa != 0u)) ? X87_GREATER : X87_LESS;
}

x87_float80_t x87_round_int_f(x87_ctx_t ctx, x87_float80_t a, unsigned *flags)
{
    if (x87_is_unsupported(a)) {
        x87_raise(flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    if (x87_is_nan(a)) return x87_quiet_nan_f(a, flags);
    if (x87_is_inf(a) || x87_is_zero(a)) return a;

    const uint32_t sign = (uint32_t)(a.se >> 15);
    int exp_n;
    uint64_t sig;
    x87_norm_finite_f(a, &exp_n, &sig, flags);
    const int e_unb = exp_n - 0x3fff;
    if (e_unb >= 63) return a;

    if (e_unb < 0) {
        x87_raise(flags, X87_EXC_INEXACT);
        bool up = false;
        if (ctx.round == X87_ROUND_NEAREST) {
            up = (e_unb == -1) && ((sig & ~X87_IBIT) != 0u);
        } else if (ctx.round == X87_ROUND_DOWN) {
            up = (sign != 0u);
        } else if (ctx.round == X87_ROUND_UP) {
            up = (sign == 0u);
        }
        return up ? x87_from_bits((uint16_t)((sign << 15) | 0x3fffu), X87_IBIT)
                  : x87_from_bits((uint16_t)(sign << 15), 0u);
    }

    const int frac_bits = 63 - e_unb;
    const uint64_t step = UINT64_C(1) << frac_bits;
    const uint64_t half = step >> 1;
    const uint64_t frac = sig & (step - UINT64_C(1));
    uint64_t res = sig & ~(step - UINT64_C(1));
    if (frac != 0u) x87_raise(flags, X87_EXC_INEXACT);
    bool up = false;
    if (ctx.round == X87_ROUND_NEAREST) {
        up = (frac > half) || (frac == half && (res & step) != 0u);
    } else if (ctx.round == X87_ROUND_DOWN) {
        up = (sign != 0u) && (frac != 0u);
    } else if (ctx.round == X87_ROUND_UP) {
        up = (sign == 0u) && (frac != 0u);
    }
    int out_exp = exp_n;
    if (up) {
        res += step;
        if (res == 0u) {
            res = X87_IBIT;
            ++out_exp;
        }
    }
    return x87_from_bits((uint16_t)((sign << 15) | (uint32_t)out_exp), res);
}

x87_float80_t x87_scale_f(x87_ctx_t ctx, x87_float80_t a, x87_float80_t exp_val, unsigned *flags)
{
    if (x87_is_unsupported(a) || x87_is_unsupported(exp_val)) {
        x87_raise(flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    if (x87_is_nan(a) || x87_is_nan(exp_val)) {
        return x87_propagate_nan_f(a, exp_val, flags);
    }
    const uint32_t sign = (uint32_t)(a.se >> 15);
    if (x87_is_inf(exp_val)) {
        const bool neg_inf = (exp_val.se & 0x8000u) != 0u;
        if (x87_is_inf(a)) {
            if (neg_inf) {
                x87_raise(flags, X87_EXC_INVALID);
                return x87_default_nan();
            }
            return a;
        }
        if (x87_is_zero(a)) {
            if (!neg_inf) {
                x87_raise(flags, X87_EXC_INVALID);
                return x87_default_nan();
            }
            return a;
        }
        if (x87_is_denormal(a)) x87_raise(flags, X87_EXC_DENORMAL);
        return neg_inf ? x87_from_bits((uint16_t)(sign << 15), 0u)
                       : x87_from_bits((uint16_t)((sign << 15) | 0x7fffu), X87_IBIT);
    }
    if (x87_is_inf(a) || x87_is_zero(a)) {
        if (x87_is_denormal(exp_val)) x87_raise(flags, X87_EXC_DENORMAL);
        return a;
    }
    if (x87_is_zero(exp_val)) {
        if (x87_is_denormal(a)) {
            int ae;
            uint64_t as;
            x87_norm_finite_f(a, &ae, &as, flags);
            const x87_ctx_t full_ctx = x87_ctx_make(X87_PREC_64, (x87_round_t)ctx.round);
            return x87_round_pack_f(full_ctx, sign, ae, as, 0u, flags);
        }
        return a;
    }

    int sc_exp;
    uint64_t sc_sig;
    x87_norm_finite_f(exp_val, &sc_exp, &sc_sig, flags);
    const int sc_unb = sc_exp - 0x3fff;
    int64_t k = 0;
    if (sc_unb >= 0) {
        if (sc_unb >= 20) {
            k = (exp_val.se & 0x8000u) ? -100000 : 100000;
        } else {
            const uint64_t mag = sc_sig >> (63 - sc_unb);
            k = (exp_val.se & 0x8000u) ? -(int64_t)mag : (int64_t)mag;
        }
    }
    int a_exp;
    uint64_t a_sig;
    x87_norm_finite_f(a, &a_exp, &a_sig, flags);
    const int64_t new_exp = (int64_t)a_exp + k;
    const int clamped_exp = (new_exp > 0x7fff) ? 0x7fff
                          : (new_exp < -100) ? -100
                          : (int)new_exp;
    const x87_ctx_t full_ctx = x87_ctx_make(X87_PREC_64, (x87_round_t)ctx.round);
    return x87_round_pack_f(full_ctx, sign, clamped_exp, a_sig, 0u, flags);
}

/* ── Public stateless wrappers ──────────────────────────────────────────── */

x87_float80_t x87_add_slow(x87_ctx_t ctx, x87_float80_t a, x87_float80_t b, unsigned neg_b)
{
    return x87_add_f(ctx, a, b, neg_b, NULL);
}

x87_float80_t x87_mul_slow(x87_ctx_t ctx, x87_float80_t a, x87_float80_t b)
{
    return x87_mul_f(ctx, a, b, NULL);
}

x87_float80_t x87_div_slow(x87_ctx_t ctx, x87_float80_t a, x87_float80_t b)
{
    return x87_div_f(ctx, a, b, NULL);
}

x87_float80_t x87_sqrt_slow(x87_ctx_t ctx, x87_float80_t a)
{
    return x87_sqrt_f(ctx, a, NULL);
}

x87_rel_t x87_compare_slow(x87_float80_t a, x87_float80_t b)
{
    return x87_compare_f(a, b, false, NULL);
}

x87_float80_t x87_round_int(x87_ctx_t ctx, x87_float80_t a)
{
    return x87_round_int_f(ctx, a, NULL);
}

x87_float80_t x87_scale(x87_ctx_t ctx, x87_float80_t a, x87_float80_t exp_val)
{
    return x87_scale_f(ctx, a, exp_val, NULL);
}

/* ── Single-rounding binary32 scalar operations (RN) ────────────────────── */

static uint32_t f32_propagate_nan(uint32_t a, uint32_t b)
{
    const bool a_nan = (a & 0x7fffffffu) > 0x7f800000u;
    return (a_nan ? a : b) | 0x00400000u;
}

static uint32_t f32_round_pack_rn(uint32_t sign, int exp, uint64_t sig, uint64_t rest)
{
    /* sig has MSB at bit 63, represents [1, 2) * 2^(exp - 127). */
    uint64_t kept = 0u;
    uint64_t r = 0u;
    const bool tiny = (exp <= 0);
    if (tiny) {
        const int shift = 40 + (1 - exp);
        if (shift < 64) {
            kept = sig >> shift;
            r = (sig << (64 - shift)) | (uint64_t)(rest != 0u);
        } else if (shift == 64) {
            kept = 0u;
            r = sig | (uint64_t)(rest != 0u);
        } else if (shift < 128) {
            const int s = shift - 64;
            kept = 0u;
            r = (sig >> s) | (uint64_t)(((sig << (64 - s)) | rest) != 0u);
        } else {
            kept = 0u;
            r = (uint64_t)((sig | rest) != 0u);
        }
        exp = 0;
    } else {
        kept = sig >> 40;
        r = (sig << 24) | (uint64_t)(rest != 0u);
    }
    const uint64_t half = UINT64_C(1) << 63;
    if (r > half || (r == half && (kept & 1u) != 0u)) {
        ++kept;
    }
    if (tiny) {
        if ((kept >> 23) != 0u) {
            return (sign << 31) | (UINT32_C(1) << 23) | (uint32_t)(kept & 0x7fffffu);
        }
        return (sign << 31) | (uint32_t)kept;
    }
    if ((kept >> 24) != 0u) {
        kept >>= 1;
        ++exp;
    }
    if (exp >= 0xff) {
        return (sign << 31) | 0x7f800000u;
    }
    return (sign << 31) | ((uint32_t)exp << 23) | (uint32_t)(kept & 0x7fffffu);
}

static void f32_norm(uint32_t bits, int *exp_out, uint64_t *sig_out)
{
    int exp = (int)((bits >> 23) & 0xffu);
    uint64_t sig = (uint64_t)(bits & 0x7fffffu) << 40;
    if (exp == 0) {
        const int lz = x87_clz64(sig);
        sig <<= lz;
        exp = 1 - lz;
    } else {
        sig |= X87_IBIT;
    }
    *exp_out = exp;
    *sig_out = sig;
}

float x87_add_float(float first, float second)
{
    uint32_t a, b;
    memcpy(&a, &first, sizeof(a));
    memcpy(&b, &second, sizeof(b));
    const uint32_t a_mag = a & 0x7fffffffu;
    const uint32_t b_mag = b & 0x7fffffffu;
    uint32_t out_bits;
    if (a_mag > 0x7f800000u || b_mag > 0x7f800000u) {
        out_bits = f32_propagate_nan(a, b);
    } else if (a_mag == 0x7f800000u || b_mag == 0x7f800000u) {
        if (a_mag == 0x7f800000u && b_mag == 0x7f800000u && ((a ^ b) & 0x80000000u) != 0u) {
            out_bits = 0xffc00000u;
        } else {
            out_bits = (a_mag == 0x7f800000u) ? a : b;
        }
    } else if (a_mag == 0u && b_mag == 0u) {
        out_bits = a & b & 0x80000000u;
    } else if (a_mag == 0u) {
        out_bits = b;
    } else if (b_mag == 0u) {
        out_bits = a;
    } else {
        int ae, be;
        uint64_t as, bs;
        f32_norm(a, &ae, &as);
        f32_norm(b, &be, &bs);
        const bool swap = (ae < be) || (ae == be && as < bs);
        const uint64_t big_sig = swap ? bs : as;
        const uint64_t lesser_sig = swap ? as : bs;
        const int big_exp = swap ? be : ae;
        const int gap = big_exp - (swap ? ae : be);
        const uint32_t sign = (swap ? b : a) >> 31;
        if (((a ^ b) & 0x80000000u) == 0u) {
            const x87_u128_t al = u128_shr_jam(u128_make(lesser_sig >> 1, lesser_sig << 63), gap);
            const uint64_t lo = (big_sig << 63) + al.lo;
            const uint64_t hi = (big_sig >> 1) + al.hi + (uint64_t)(lo < (big_sig << 63));
            const uint64_t carry = hi >> 63;
            const uint64_t sig = carry ? hi : ((hi << 1) | (lo >> 63));
            const uint64_t rest = carry ? lo : (lo << 1);
            out_bits = f32_round_pack_rn(sign, big_exp + (int)carry, sig, rest);
        } else if (gap == 0 && big_sig == lesser_sig) {
            out_bits = 0u;
        } else {
            const x87_u128_t al = u128_shr_jam(u128_make(lesser_sig, 0u), gap);
            uint64_t lo = 0u - al.lo;
            uint64_t hi = big_sig - al.hi - (uint64_t)(al.lo != 0u);
            const int shift = hi ? x87_clz64(hi) : 64 + x87_clz64(lo);
            if (shift >= 64) {
                hi = lo << (shift - 64);
                lo = 0u;
            } else if (shift > 0) {
                hi = (hi << shift) | (lo >> (64 - shift));
                lo <<= shift;
            }
            out_bits = f32_round_pack_rn(sign, big_exp - shift, hi, lo);
        }
    }
    float res;
    memcpy(&res, &out_bits, sizeof(res));
    return res;
}

float x87_multiply_float(float first, float second)
{
    uint32_t a, b;
    memcpy(&a, &first, sizeof(a));
    memcpy(&b, &second, sizeof(b));
    const uint32_t a_mag = a & 0x7fffffffu;
    const uint32_t b_mag = b & 0x7fffffffu;
    const uint32_t sign = (a ^ b) >> 31;
    uint32_t out_bits;
    if (a_mag > 0x7f800000u || b_mag > 0x7f800000u) {
        out_bits = f32_propagate_nan(a, b);
    } else if (a_mag == 0x7f800000u || b_mag == 0x7f800000u) {
        if (a_mag == 0u || b_mag == 0u) {
            out_bits = 0xffc00000u;
        } else {
            out_bits = (sign << 31) | 0x7f800000u;
        }
    } else if (a_mag == 0u || b_mag == 0u) {
        out_bits = sign << 31;
    } else {
        int ae, be;
        uint64_t as, bs;
        f32_norm(a, &ae, &as);
        f32_norm(b, &be, &bs);
        const x87_u128_t p = u128_mul64(as, bs);
        const uint64_t carry = p.hi >> 63;
        const uint64_t sig = carry ? p.hi : ((p.hi << 1) | (p.lo >> 63));
        const uint64_t rest = carry ? p.lo : (p.lo << 1);
        out_bits = f32_round_pack_rn(sign, ae + be - 127 + (int)carry, sig, rest);
    }
    float res;
    memcpy(&res, &out_bits, sizeof(res));
    return res;
}
