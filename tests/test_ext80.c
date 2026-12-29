/* test_ext80.c -- Core 80-bit extended-precision arithmetic, precision/rounding
 * modes, conversions, 10-byte serialization, and special encodings.
 */
#include <fenv.h>
#include <libx87/x87.h>

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static bool eq80(x87_float80_t a, x87_float80_t b)
{
    return a.se == b.se && a.sig == b.sig;
}

static int check_layout_and_bytes(void)
{
    int failures = 0;
    _Static_assert(offsetof(x87_float80_t, sig) == 0u, "unexpected significand offset");
    _Static_assert(offsetof(x87_float80_t, se) == 8u, "unexpected sign/exponent offset");

    const x87_ctx_t ctx = x87_ctx_default();
    const x87_float80_t one = x87_load(1);
    const x87_float80_t inc = x87_from_bits(0x3fc0u, UINT64_C(0x8000000000000000));
    const x87_float80_t live_sum = x87_add(ctx, one, inc);
    failures += live_sum.sig != UINT64_C(0x8000000000000001);
    failures += x87_to_f64(ctx, live_sum) != 1.0;
    failures += !eq80(x87_sub(ctx, live_sum, one), inc);

    uint8_t bytes[10];
    x87_to_bytes(live_sum, bytes);
    failures += (bytes[0] != 1u || bytes[7] != 0x80u || bytes[8] != 0xffu || bytes[9] != 0x3fu);
    failures += !eq80(x87_from_bytes(bytes), live_sum);
    return failures;
}

static int check_precision_and_rounding(void)
{
    int failures = 0;
    const x87_prec_t precs[3] = { X87_PREC_24, X87_PREC_53, X87_PREC_64 };
    const x87_round_t rounds[4] = {
        X87_ROUND_NEAREST, X87_ROUND_DOWN, X87_ROUND_UP, X87_ROUND_TO_ZERO
    };
    const x87_float80_t one = x87_from_i32(1);
    const x87_float80_t two = x87_from_i32(2);
    const x87_float80_t three = x87_from_i32(3);
    const x87_float80_t four = x87_from_i32(4);

    for (int pi = 0; pi < 3; ++pi) {
        const unsigned bits = (unsigned)precs[pi];
        const x87_ctx_t ctx_rn = x87_ctx_make(precs[pi], X87_ROUND_NEAREST);
        const x87_ctx_t ctx_rd = x87_ctx_make(precs[pi], X87_ROUND_DOWN);
        const x87_ctx_t ctx_ru = x87_ctx_make(precs[pi], X87_ROUND_UP);
        const x87_ctx_t ctx_rz = x87_ctx_make(precs[pi], X87_ROUND_TO_ZERO);

        x87_float80_t inc = one;
        inc.se = (uint16_t)(inc.se - (uint16_t)(bits + 1u));
        x87_float80_t next = one;
        next.sig += UINT64_C(1) << (64u - bits);

        failures += !eq80(x87_add(ctx_rn, one, inc), one);
        failures += !eq80(x87_add(ctx_ru, one, inc), next);
        failures += !eq80(x87_add(ctx_rd, one, inc), one);
        failures += !eq80(x87_add(ctx_rz, one, inc), one);

        const x87_float80_t third = x87_div(ctx_rn, one, three);
        const uint64_t expected_sig = (bits == 24u) ? UINT64_C(0xaaaaab0000000000)
                                    : (bits == 53u) ? UINT64_C(0xaaaaaaaaaaaaa800)
                                    : UINT64_C(0xaaaaaaaaaaaaaaab);
        failures += (third.se != 0x3ffdu || third.sig != expected_sig);

        for (int ri = 0; ri < 4; ++ri) {
            const x87_ctx_t c = x87_ctx_make(precs[pi], rounds[ri]);
            failures += !eq80(x87_add(c, one, one), two);
            failures += !eq80(x87_sub(c, two, one), one);
            failures += !eq80(x87_mul(c, two, two), four);
            failures += !eq80(x87_div(c, four, two), two);
            failures += !eq80(x87_sqrt(c, four), two);
            const double d_s2 = x87_to_f64(c, x87_sqrt(c, two));
            failures += !(d_s2 > 1.41421 && d_s2 < 1.41422);
        }

        const x87_float80_t t_rd = x87_div(ctx_rd, one, three);
        const x87_float80_t t_ru = x87_div(ctx_ru, one, three);
        failures += (x87_compare(t_rd, t_ru) != X87_LESS);
    }
    return failures;
}

static int check_conversions_and_generic(void)
{
    int failures = 0;
    const x87_ctx_t ctx = x87_ctx_default();

    /* Random round-trip for all non-NaN f32 and f64 values */
    uint64_t s = UINT64_C(0x23865a73a429bc17);
    for (unsigned i = 0; i < 8192u; ++i) {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;

        const uint32_t f32_bits = (uint32_t)s;
        if ((f32_bits & 0x7f800000u) != 0x7f800000u) {
            float fv, out_fv;
            memcpy(&fv, &f32_bits, sizeof(fv));
            x87_store(ctx, &out_fv, x87_load(fv));
            uint32_t out_bits;
            memcpy(&out_bits, &out_fv, sizeof(out_bits));
            failures += (out_bits != f32_bits);
        }

        if ((s & UINT64_C(0x7ff0000000000000)) != UINT64_C(0x7ff0000000000000)) {
            double dv, out_dv;
            memcpy(&dv, &s, sizeof(dv));
            x87_store(ctx, &out_dv, x87_load(dv));
            uint64_t out_bits;
            memcpy(&out_bits, &out_dv, sizeof(out_bits));
            failures += (out_bits != s);
        }
    }

    /* Integer conversions (i32, i64, u32, u64) */
    failures += !eq80(x87_load((int32_t)0), x87_from_bits(0u, 0u));
    failures += !eq80(x87_load((int32_t)INT32_MIN), x87_from_bits(0xc01eu, UINT64_C(0x8000000000000000)));
    failures += !eq80(x87_load((int64_t)INT64_MIN), x87_from_bits(0xc03eu, UINT64_C(0x8000000000000000)));
    failures += !eq80(x87_load((uint64_t)UINT64_MAX), x87_from_bits(0x403eu, UINT64_MAX));
    failures += !eq80(x87_load((uint32_t)UINT32_MAX), x87_from_bits(0x401eu, UINT64_C(0xffffffff00000000)));

    /* x87_load3 */
    const float v3[3] = { 1.0f, -2.5f, 3.25f };
    const x87_vec3_t r3 = x87_load3(v3);
    failures += (x87_to_f32(ctx, r3.k[0]) != 1.0f);
    failures += (x87_to_f32(ctx, r3.k[1]) != -2.5f);
    failures += (x87_to_f32(ctx, r3.k[2]) != 3.25f);

    /* round_int & scale */
    failures += !eq80(x87_round_int(ctx, x87_load(1.5)), x87_load(2));
    failures += !eq80(x87_round_int(ctx, x87_load(-1.5)), x87_load(-2));
    failures += !eq80(x87_scale(ctx, x87_load(1), x87_load(3)), x87_load(8));
    failures += !eq80(x87_scale(ctx, x87_load(8), x87_load(-3)), x87_load(1));

    /* x87_ctx_from_cw */
    const x87_ctx_t cw24 = x87_ctx_from_cw(0x007fu);
    const x87_ctx_t cw53 = x87_ctx_from_cw(0x067fu);
    const x87_ctx_t cw64 = x87_ctx_from_cw(0x037fu);
    failures += (cw24.prec != X87_PREC_24 || cw24.round != X87_ROUND_NEAREST);
    failures += (cw53.prec != X87_PREC_53 || cw53.round != X87_ROUND_DOWN);
    failures += (cw64.prec != X87_PREC_64 || cw64.round != X87_ROUND_NEAREST || !cw64.fast_64rn);

    return failures;
}

static int check_specials_and_unsupported(void)
{
    int failures = 0;
    const x87_ctx_t ctx = x87_ctx_default();
    const x87_float80_t zero = x87_from_i32(0);
    const x87_float80_t one = x87_from_i32(1);
    const x87_float80_t inf = x87_div(ctx, one, zero);
    failures += (inf.se != 0x7fffu || inf.sig != UINT64_C(0x8000000000000000));

    const x87_float80_t nan = x87_div(ctx, zero, zero);
    failures += (x87_compare(nan, one) != X87_UNORDERED);
    failures += (x87_compare(one, x87_from_i32(2)) != X87_LESS);
    failures += (x87_compare(x87_from_i32(2), one) != X87_GREATER);
    failures += (x87_compare(one, one) != X87_EQUAL);
    failures += (x87_compare(zero, x87_neg(zero)) != X87_EQUAL);

    /* Unsupported unnormal encoding: exp != 0, bit 63 == 0 -> default NaN */
    const x87_float80_t unnormal = x87_from_bits(0x3fffu, UINT64_C(0x4000000000000000));
    const x87_float80_t dnan = x87_from_bits(0xffffu, UINT64_C(0xc000000000000000));
    failures += !eq80(x87_add(ctx, unnormal, one), dnan);
    failures += !eq80(x87_mul(ctx, unnormal, one), dnan);
    failures += !eq80(x87_div(ctx, unnormal, one), dnan);
    failures += !eq80(x87_sqrt(ctx, unnormal), dnan);
    failures += (x87_compare(unnormal, one) != X87_UNORDERED);
    const double invalid = x87_to_f64(ctx, unnormal);
    const float invalid_f = x87_to_f32(ctx, unnormal);
    uint64_t bits64;
    uint32_t bits32;
    memcpy(&bits64, &invalid, sizeof(bits64));
    memcpy(&bits32, &invalid_f, sizeof(bits32));
    failures += bits64 != UINT64_C(0xfff8000000000000);
    failures += bits32 != UINT32_C(0xffc00000);

    return failures;
}

static uint64_t xorshift64(uint64_t *s)
{
    uint64_t x = *s;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *s = x;
    return x;
}

/* Verify that integer fast paths (div128, sqrt, q126_recip_1_2, pi/2 reduce)
 * produce bit-identical results regardless of the host FPU rounding mode. */
static int check_host_rounding_invariance(void)
{
    const int modes[4] = { FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO };
    const x87_ctx_t ctxs[3] = {
        x87_ctx_make(X87_PREC_64, X87_ROUND_NEAREST),
        x87_ctx_make(X87_PREC_53, X87_ROUND_DOWN),
        x87_ctx_make(X87_PREC_24, X87_ROUND_UP),
    };
    const int saved = fegetround();
    int failures = 0;

    uint64_t seed = UINT64_C(0x9e3779b97f4a7c15);
    x87_float80_t a_vals[256];
    x87_float80_t b_vals[256];
    for (int i = 0; i < 256; ++i) {
        const uint64_t r1 = xorshift64(&seed);
        const uint64_t r2 = xorshift64(&seed);
        const uint16_t e1 = (uint16_t)(0x3ff0u + (r1 & 0x1fu));
        const uint16_t e2 = (uint16_t)(0x3ff0u + (r2 & 0x1fu));
        a_vals[i] = x87_from_bits(e1, r1 | UINT64_C(0x8000000000000000));
        b_vals[i] = x87_from_bits(e2, r2 | UINT64_C(0x8000000000000000));
    }
    /* Include exact boundaries near 1.0, 2.0, powers of 2, and pi multiples. */
    a_vals[0] = x87_from_bits(0x3fffu, UINT64_C(0x8000000000000000));
    b_vals[0] = x87_from_bits(0x3fffu, UINT64_C(0x8000000000000001));
    a_vals[1] = x87_from_bits(0x3fffu, UINT64_C(0xffffffffffffffff));
    b_vals[1] = x87_from_bits(0x3fffu, UINT64_C(0x8000000000000000));
    a_vals[2] = x87_from_bits(0x4000u, UINT64_C(0xffffffffffffffff));
    b_vals[2] = x87_from_bits(0x3fffu, UINT64_C(0xffffffffffffffff));
    /* Worst-case Knuth Algorithm D corner: q1 == 2^32 + 1 before clamping. */
    a_vals[3] = x87_from_bits(0x3fffu, UINT64_C(0x80000000fffffffe));
    b_vals[3] = x87_from_bits(0x3fffu, UINT64_C(0x80000000ffffffff));
    a_vals[4] = x87_from_bits(0x3fffu, UINT64_C(0x80000000ffffffff));
    b_vals[4] = x87_from_bits(0x3fffu, UINT64_C(0x8000000100000000));

    for (int ci = 0; ci < 3; ++ci) {
        const x87_ctx_t ctx = ctxs[ci];
        for (int i = 0; i < 256; ++i) {
            fesetround(FE_TONEAREST);
            const x87_float80_t ref_div  = x87_div(ctx, a_vals[i], b_vals[i]);
            const x87_float80_t ref_sqrt = x87_sqrt(ctx, a_vals[i]);
            const x87_float80_t ref_sin  = x87_sin(ctx, a_vals[i]);
            const x87_float80_t ref_cos  = x87_cos(ctx, a_vals[i]);
            const x87_float80_t ref_tan  = x87_tan(ctx, a_vals[i]);
            const x87_float80_t ref_atan = x87_atan2(ctx, a_vals[i], b_vals[i]);
            const x87_float80_t ref_log  = x87_fyl2x(ctx, a_vals[i], b_vals[i]);

            for (int m = 1; m < 4; ++m) {
                fesetround(modes[m]);
                failures += !eq80(x87_div(ctx, a_vals[i], b_vals[i]), ref_div);
                failures += !eq80(x87_sqrt(ctx, a_vals[i]), ref_sqrt);
                failures += !eq80(x87_sin(ctx, a_vals[i]), ref_sin);
                failures += !eq80(x87_cos(ctx, a_vals[i]), ref_cos);
                failures += !eq80(x87_tan(ctx, a_vals[i]), ref_tan);
                failures += !eq80(x87_atan2(ctx, a_vals[i], b_vals[i]), ref_atan);
                failures += !eq80(x87_fyl2x(ctx, a_vals[i], b_vals[i]), ref_log);
            }
        }
    }
    fesetround(saved);
    return failures;
}

/* Exercise both sides of every reciprocal-square-root seed boundary.
 * In round-down mode q must satisfy q^2 <= N < (q+1)^2. */
static int check_sqrt_boundaries(void)
{
    const x87_ctx_t down = x87_ctx_make(X87_PREC_64, X87_ROUND_DOWN);
    int failures = 0;
    for (unsigned bin = 16u; bin <= 64u; ++bin) {
        for (int side = -1; side <= 1; ++side) {
            if ((bin == 16u && side < 0) || (bin == 64u && side >= 0)) continue;
            const bool odd = bin > 32u || (bin == 32u && side >= 0);
            const uint64_t base = (uint64_t)bin << (odd ? 58 : 59);
            const uint64_t sig = side < 0 ? base - 1u : base + (unsigned)side;
            const x87_float80_t a = x87_from_bits(odd ? 0x4000u : 0x3fffu, sig);
            const uint64_t hi = odd ? sig : sig >> 1;
            const uint64_t lo = odd ? 0u : sig << 63;
            const x87_float80_t root = x87_sqrt(down, a);
            const x87_fast_u128_t sq = x87_fast_mul64(root.sig, root.sig);
            failures += root.se != 0x3fffu || sq.hi > hi || (sq.hi == hi && sq.lo > lo);
            if (root.sig != UINT64_MAX) {
                const x87_fast_u128_t next = x87_fast_mul64(root.sig + 1u, root.sig + 1u);
                failures += next.hi < hi || (next.hi == hi && next.lo <= lo);
            }
            const uint64_t rem = lo - sq.lo;
            const bool up = hi - sq.hi > (uint64_t)(lo < sq.lo) || rem > root.sig;
            const x87_float80_t rn = x87_sqrt(x87_ctx_default(), a);
            failures += rn.se != root.se || rn.sig != root.sig + (uint64_t)up;
        }
    }
    return failures;
}

static unsigned row_calls;
static const float *next_row(void)
{
    static const float rows[][3] = {{1, 2, 3}, {4, 5, 6}, {7, 8, 9}};
    return rows[row_calls++ % 3u];
}

static int check_side_effects(void)
{
    const x87_vec3_t row = x87_load3(next_row());
    int failures = (row_calls != 1u);
    for (int i = 0; i < 3; ++i) failures += !eq80(row.k[i], x87_from_i32(i + 1));

    fenv_t saved;
    if (feholdexcept(&saved) != 0) return failures + 1;
    const x87_ctx_t ctx = x87_ctx_default();
    const x87_float80_t two = x87_from_i32(2);
    const x87_float80_t three = x87_from_i32(3);
    volatile x87_float80_t result = x87_sqrt(ctx, two);
    failures += fetestexcept(FE_ALL_EXCEPT) != 0;
    result = x87_sqrt(x87_ctx_make(X87_PREC_53, X87_ROUND_DOWN), two);
    failures += fetestexcept(FE_ALL_EXCEPT) != 0;
    result = x87_atan2(ctx, two, three);
    failures += fetestexcept(FE_ALL_EXCEPT) != 0;
    (void)result;
    fesetenv(&saved);
    return failures;
}

/* Compare one operation at a time so sticky flags cannot hide a missing exception. */
static int check_inline_pair(x87_state_t initial, x87_float80_t a, x87_float80_t b)
{
    int failures = 0;
    for (unsigned op = 0; op < 5; ++op) {
        x87_state_t fast = initial, general = initial;
        const x87_float80_t value = op == 0 ? x87_add(initial.ctx, a, b)
                                  : op == 1 ? x87_sub(initial.ctx, a, b)
                                  : op == 2 ? x87_mul(initial.ctx, a, b)
                                  : op == 3 ? x87_div(initial.ctx, a, b)
                                            : x87_sqrt(initial.ctx, a);
        const x87_float80_t x = op == 0 ? x87_state_add(&fast, a, b)
                              : op == 1 ? x87_state_sub(&fast, a, b)
                              : op == 2 ? x87_state_mul(&fast, a, b)
                              : op == 3 ? x87_state_div(&fast, a, b)
                                        : x87_state_sqrt(&fast, a);
        const x87_float80_t y = op < 2 ? x87_state_add_slow(&general, a, b, op)
                              : op == 2 ? x87_state_mul_slow(&general, a, b)
                              : op == 3 ? x87_state_div_slow(&general, a, b)
                                        : x87_state_sqrt_slow(&general, a);
        failures += !eq80(value, y) || !eq80(x, y) ||
                    x87_state_get_exceptions(&fast) != x87_state_get_exceptions(&general);
    }
    return failures;
}

static int check_precision_rounding(void)
{
    const x87_prec_t precisions[] = { X87_PREC_24, X87_PREC_53, X87_PREC_64 };
    const uint64_t top = UINT64_C(1) << 63;
    const unsigned gaps[] = { 0, 1, 23, 24, 25, 52, 53, 54, 63, 64, 65, 66, 127, 128, 129, 512 };
    int failures = 0;
    for (unsigned mode = 0; mode < 12; ++mode) {
        x87_state_t st;
        x87_state_init(&st, precisions[mode % 3], (x87_round_t)(mode / 3));
        const x87_float80_t zero = x87_from_i32(0);
        const x87_float80_t tiny = x87_from_bits(1, top);
        const x87_float80_t huge = x87_from_bits(0x7ffe, UINT64_MAX);
        failures += check_inline_pair(st, huge, tiny);
        failures += check_inline_pair(st, tiny, tiny);
        failures += check_inline_pair(st, huge, huge);
        if (st.ctx.prec < 64) {
            /* A nonzero tail beyond the 128-bit accumulator breaks a tie. */
            const uint64_t half = top >> st.ctx.prec;
            for (unsigned parity = 0; parity < 2; ++parity) {
                const uint64_t mid = top + (1 + 2 * parity) * half;
                for (unsigned i = 0; i < 3; ++i) {
                    const x87_float80_t a = x87_from_bits(0x3fff, mid - 1 + i);
                    failures += check_inline_pair(st, a, zero);
                    failures += check_inline_pair(st, a, tiny);
                    failures += check_inline_pair(st, tiny, a);
                }
            }
        }
        uint64_t seed = 37;
        for (unsigned i = 0; i < 4096; ++i) {
            const unsigned gap = gaps[i % (sizeof(gaps) / sizeof(gaps[0]))];
            xorshift64(&seed);
            const x87_float80_t a = x87_from_bits((uint16_t)(0x4000u | ((seed >> 32) & 0x8001u)), top | seed);
            xorshift64(&seed);
            const x87_float80_t b = x87_from_bits((uint16_t)(((a.se & 0x7fffu) - gap) | (seed & 0x8000u)), top | seed);
            failures += check_inline_pair(st, a, b);
        }
    }
    return failures;
}

/* The inline paths against the general functions, over close and special values. */
static int check_inline_paths(void)
{
    static const uint16_t exps[8] = {0u, 1u, 0x3ffeu, 0x3fffu, 0x3fffu, 0x4000u, 0x7ffeu, 0x7fffu};
    static const uint64_t sigs[6] = {0u, 1u, UINT64_C(1) << 63, (UINT64_C(1) << 63) | 1u,
                                     UINT64_C(3) << 62, UINT64_MAX};
    x87_state_t st;
    x87_state_init(&st, X87_PREC_64, X87_ROUND_NEAREST);
    int failures = 0;
    for (unsigned i = 0u; i < 96u * 96u; ++i) {
        const unsigned p = i / 96u, q = i % 96u;
        const x87_float80_t a = x87_from_bits((uint16_t)(exps[p / 12u] | ((p & 1u) << 15)), sigs[p / 2u % 6u]);
        const x87_float80_t b = x87_from_bits((uint16_t)(exps[q / 12u] | ((q & 1u) << 15)), sigs[q / 2u % 6u]);
        failures += x87_compare(a, b) != x87_compare_slow(a, b);
        failures += check_inline_pair(st, a, b);
    }
    if (failures != 0) fprintf(stderr, "inline paths: %d differ\n", failures);
    return failures;
}

/* The same on random values close in size, half of them with few significant bits:
 * carries, cancellations and ties. The exceptions must agree as well. */
static int check_inline_rounding(void)
{
    x87_state_t st;
    x87_state_init(&st, X87_PREC_64, X87_ROUND_NEAREST);
    uint64_t seed = UINT64_C(0x9e3779b97f4a7c15);
    int failures = 0;
    for (unsigned i = 0u; i < 200000u; ++i) {
        x87_float80_t v[2];
        for (unsigned k = 0u; k < 2u; ++k) {
            const uint64_t random = xorshift64(&seed) * UINT64_C(0x2545f4914f6cdd1d);
            const uint64_t kept = (i & 1u) ? UINT64_MAX : ~(UINT64_MAX >> (1u + (seed >> 8) % 63u));
            const uint64_t ones = (i & 6u) ? 0u : UINT64_MAX >> (seed >> 14) % 64u;
            v[k] = x87_from_bits((uint16_t)((0x3fffu + (k ? seed % 70u : 0u)) | ((seed >> 20) & 0x8000u)),
                                 (UINT64_C(1) << 63) | (random & kept) | ones);
        }
        const x87_float80_t a = v[(i >> 3) & 1u], b = v[(~i >> 3) & 1u];
        failures += check_inline_pair(st, a, b);
    }
    if (failures != 0) fprintf(stderr, "inline rounding: %d differ\n", failures);
    return failures;
}

int main(void)
{
    int failures = 0;
    failures += check_layout_and_bytes();
    failures += check_precision_and_rounding();
    failures += check_conversions_and_generic();
    failures += check_specials_and_unsupported();
    failures += check_host_rounding_invariance();
    failures += check_sqrt_boundaries();
    failures += check_side_effects();
    failures += check_inline_paths();
    failures += check_inline_rounding();
    failures += check_precision_rounding();
    if (failures != 0) {
        fprintf(stderr, "test_ext80: %d failure(s)\n", failures);
        return 1;
    }
    printf("test_ext80: OK\n");
    return 0;
}
