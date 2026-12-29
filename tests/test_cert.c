/* test_cert.c -- Standalone 0-ULP / 0-bit verification of <libx87/cert.h>
 * against <libx87/x87.h> across all IEEE-754 rounding modes, adversarial
 * midpoints, power-of-2 boundaries, signed zeros, subnormals, dot products,
 * and ARM64 NEON certified pairs.
 */
#include <libx87/cert.h>
#include <libx87/x87.h>

#include <fenv.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static uint64_t rng_s = UINT64_C(0x9e3779b97f4a7c15);

static uint64_t rng_u64(void)
{
    uint64_t x = rng_s;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    rng_s = x;
    return x * UINT64_C(2685821657736338717);
}

static double rng_unit(void)
{
    return ((double)(rng_u64() >> 11) * (1.0 / 9007199254740992.0)) * 2.0 - 1.0;
}

static double rng_wide(void)
{
    const uint64_t r = rng_u64();
    const unsigned kind = (unsigned)(r & 15u);
    if (kind == 0u) return 0.0;
    if (kind == 1u) return -0.0;
    if (kind == 2u) return 1.0;
    if (kind == 3u) return -1.0;
    if (kind == 4u) {
        const int e = (int)((r >> 8) % 60u) - 30;
        const double p = ldexp(1.0, e);
        return ((r >> 16) & 1u) ? -p : p;
    }
    if (kind == 5u) {
        const int e = (int)((r >> 24) % 40u) - 20;
        const double base = ldexp(1.0 + (double)((r >> 16) & 0xffu) / 256.0, e);
        const double u = ldexp(1.0, e - 52);
        return base + 0.5 * u;
    }
    const int scale = (int)((r >> 4) % 40u) - 20;
    return ldexp(rng_unit(), scale);
}

static bool same_f64_bits(double a, double b)
{
    uint64_t ba, bb;
    memcpy(&ba, &a, sizeof(ba));
    memcpy(&bb, &b, sizeof(bb));
    /* Ignore NaN payloads but distinguish opposite signs of zero. */
    const uint64_t infinity = UINT64_C(0x7ff0000000000000);
    const uint64_t magnitude = UINT64_C(0x7fffffffffffffff);
    return ba == bb || ((ba & magnitude) > infinity && (bb & magnitude) > infinity);
}

static bool same_f32_bits(float a, float b)
{
    uint32_t ba, bb;
    memcpy(&ba, &a, sizeof(ba));
    memcpy(&bb, &b, sizeof(bb));
    return ba == bb || ((ba & 0x7fffffffu) > 0x7f800000u && (bb & 0x7fffffffu) > 0x7f800000u);
}

static int check_rounding_guard(void)
{
    const int saved = fegetround();
    const int modes[] = {
        FE_TONEAREST,
#ifdef FE_DOWNWARD
        FE_DOWNWARD,
#endif
#ifdef FE_UPWARD
        FE_UPWARD,
#endif
#ifdef FE_TOWARDZERO
        FE_TOWARDZERO,
#endif
    };
    int failures = 0;
    for (size_t i = 0; i < sizeof(modes) / sizeof(modes[0]); ++i) {
#if defined(__wasm__)
        /* WebAssembly still rounds to nearest after any fesetround request. */
        const int mode = FE_TONEAREST;
#else
        const int mode = modes[i];
#endif
        const int result = fesetround(modes[i]);
        if ((result != 0 && modes[i] == mode) || fegetround() != mode) {
            fprintf(stderr, "FAIL setting rounding mode %d\n", modes[i]);
            ++failures;
        }
        const bool expected = mode == FE_TONEAREST;
        double d = 0.0;
        float f = 0.0f;
        const x87_cert_dd_t zero = x87_cert_dd_exact(-0.0);
        if (x87_cert_round_nearest() != expected ||
            x87_cert_to_double(1.0, 0.0, ldexp(1.0, -60), &d) != expected ||
            x87_cert_to_float(1.0, ldexp(1.0, -60), &f) != expected ||
            x87_cert_dd_to_double(zero, &d) != expected ||
            x87_cert_dd_to_float(zero, &f) != expected) {
            fprintf(stderr, "FAIL cert_round_nearest for mode %d\n", modes[i]);
            ++failures;
        }
    }
    failures += fesetround(saved) != 0;
    return failures;
}

static int check_intermediate_bounds(void)
{
    double d;
    float f;
    int failures = 0;
    x87_cert_dot_t dot = {0.0, 0.0, 0.0};
    failures += !x87_cert_dot_add(&dot, -0.0, 1e300);
    failures += !x87_cert_dot_add(&dot, 1e-300, 0.0);
    failures += x87_cert_dot_add(&dot, 0.0, (double)INFINITY);
    failures += x87_cert_dot_add(&dot, (double)NAN, -0.0);
    const double a = ldexp(1.0, -400), b = ldexp(1.0, 400);
    const x87_cert_dd_t square = x87_cert_dd_mul_f64(a, a);
    const x87_cert_dd_t tiny = x87_cert_dd_div_f64(square, b);
    const x87_cert_dd_t recovered = x87_cert_dd_div_f64(tiny, a);
    failures += x87_cert_dd_to_double(recovered, &d) && d != a * a;
    /* A rejected intermediate must survive further addition and zero scaling. */
    const x87_cert_dd_t rejected = x87_cert_dd_add_f64(tiny, 1.0);
    failures += x87_cert_dd_to_double(rejected, &d);
    failures += x87_cert_dd_to_float(x87_cert_dd_mul_by_f64(rejected, 0.0), &f);
#if X87_CERT_NEON || X87_CERT_SSE2
    double zeros[2] = {0.0, -0.0};
#if X87_CERT_NEON
    failures += x87_cert_neon_scale_pair_by_dd(zeros, tiny);
#else
    failures += x87_cert_sse2_scale_pair_by_dd(zeros, tiny);
#endif
    failures += !same_f64_bits(zeros[0], 0.0) || !same_f64_bits(zeros[1], -0.0);
#endif
    failures += x87_cert_dd_to_double(x87_cert_dd_mul_by_f64(
        x87_cert_dd_mul_by_f64(square, a), b), &d) && d != a * a;
    failures += x87_cert_dd_to_double(x87_cert_dd_mul(
        x87_cert_dd_mul(square, x87_cert_dd_exact(a)), x87_cert_dd_exact(b)), &d) && d != a * a;

    /* The x87 sum rounds to 1, but the DD approximation is slightly larger. */
    const x87_cert_dd_t one = x87_cert_dd_exact(1.0);
    const x87_cert_dd_t diff = x87_cert_dd_sub(one, x87_cert_dd_add_f64(one, ldexp(1.0, -65)));
    const x87_cert_dd_t z = x87_cert_dd_mul_by_f64(diff, 0.0);
    failures += x87_cert_dd_to_double(z, &d) && !same_f64_bits(d, 0.0);
    failures += x87_cert_dd_to_float(z, &f) && !same_f32_bits(f, 0.0f);
    failures += x87_cert_dd_to_double(x87_cert_dd_mul(x87_cert_dd_exact(0.0), diff), &d)
                && !same_f64_bits(d, 0.0);
    failures += !x87_cert_dd_to_double(x87_cert_dd_mul_by_f64(one, -0.0), &d)
                || !same_f64_bits(d, -0.0);
    return failures;
}

static int check_certified_ops(void)
{
    fesetround(FE_TONEAREST);
    const x87_ctx_t ctx = x87_ctx_default();

    for (int trial = 0; trial < 20000; ++trial) {
        const double a = rng_wide();
        const double b = rng_wide();
        const double c = rng_wide();

        /* Certified a * b + c */
        if (x87_cert_input_safe(a) && x87_cert_input_safe(b) && x87_cert_input_safe(c)) {
            const x87_cert_dd_t dd = x87_cert_dd_add_f64(x87_cert_dd_mul_f64(a, b), c);
            double got_d;
            if (x87_cert_dd_to_double(dd, &got_d)) {
                const double exp_d = x87_to_f64(ctx, x87_add(ctx, x87_mul(ctx, x87_load(a), x87_load(b)),
                                                             x87_load(c)));
                if (!same_f64_bits(got_d, exp_d)) {
                    fprintf(stderr, "FAIL cert fma64\n");
                    return 1;
                }
            }
            float got_f;
            if (x87_cert_dd_to_float(dd, &got_f)) {
                const float exp_f = x87_to_f32(ctx, x87_add(ctx, x87_mul(ctx, x87_load(a), x87_load(b)),
                                                            x87_load(c)));
                if (!same_f32_bits(got_f, exp_f)) {
                    fprintf(stderr, "FAIL cert fma32\n");
                    return 1;
                }
            }
        }

        /* Certified 1 / sqrt(a^2 + b^2 + c^2) */
        x87_cert_dd_t dot_dd, sq_dd, inv_dd;
        if (x87_cert_dd_dot3(a, a, b, b, c, c, &dot_dd) &&
            x87_cert_dd_sqrt(dot_dd, &sq_dd) &&
            x87_cert_dd_div_scalar_by_dd(1.0, sq_dd, &inv_dd)) {
            double got;
            if (x87_cert_dd_to_double(inv_dd, &got)) {
                const x87_float80_t xa = x87_load(a), xb = x87_load(b), xc = x87_load(c);
                const x87_float80_t sum = x87_add(ctx, x87_add(ctx, x87_mul(ctx, xa, xa),
                                                               x87_mul(ctx, xb, xb)),
                                                  x87_mul(ctx, xc, xc));
                const double exp = x87_to_f64(ctx, x87_div(ctx, x87_load(1.0), x87_sqrt(ctx, sum)));
                if (!same_f64_bits(got, exp)) {
                    fprintf(stderr, "FAIL cert inv_sqrt_dot3\n");
                    return 1;
                }
            }
        }
    }

    /* DotN (forward, backward, indexed) & NEON axpy/scale */
    double left[33], right[33], dst[33];
    int idx[33];
    for (int trial = 0; trial < 500; ++trial) {
        for (int i = 0; i < 33; ++i) {
            left[i] = (trial % 3 == 0 && (i & 1)) ? 0.0 : rng_wide();
            right[i] = rng_wide();
            dst[i] = rng_wide();
            idx[i] = 32 - i;
        }
        x87_cert_dd_t df, db, di;
        double got;
        if (x87_cert_dd_dot_forward(left, right, 33, &df) && x87_cert_dd_to_double(df, &got)) {
            x87_float80_t s = x87_load(0.0);
            for (int i = 0; i < 33; ++i) s = x87_add(ctx, s, x87_mul(ctx, x87_load(left[i]), x87_load(right[i])));
            if (!same_f64_bits(got, x87_to_f64(ctx, s))) {
                fprintf(stderr, "FAIL cert dot_forward\n");
                return 1;
            }
        }
        if (x87_cert_dd_dot_backward(left, right, 33, &db) && x87_cert_dd_to_double(db, &got)) {
            x87_float80_t s = x87_load(0.0);
            for (int i = 32; i >= 0; --i) s = x87_add(ctx, s, x87_mul(ctx, x87_load(left[i]), x87_load(right[i])));
            if (!same_f64_bits(got, x87_to_f64(ctx, s))) {
                fprintf(stderr, "FAIL cert dot_backward\n");
                return 1;
            }
        }
        if (x87_cert_dd_dot_indexed(left, right, idx, 33, &di) && x87_cert_dd_to_double(di, &got)) {
            x87_float80_t s = x87_load(0.0);
            for (int i = 0; i < 33; ++i) {
                const int k = idx[i];
                s = x87_add(ctx, s, x87_mul(ctx, x87_load(left[k]), x87_load(right[k])));
            }
            if (!same_f64_bits(got, x87_to_f64(ctx, s))) {
                fprintf(stderr, "FAIL cert dot_indexed\n");
                return 1;
            }
        }

#if X87_CERT_NEON
        const double fac = rng_wide();
        if (fac != 0.0 && x87_cert_input_safe(fac)) {
            double pair_t[2] = { dst[0], dst[1] };
            const double orig_t[2] = { dst[0], dst[1] };
            const double pair_s[2] = { left[0], left[1] };
            if (x87_cert_neon_add_scaled_pair(pair_t, pair_s, vdupq_n_f64(fac))) {
                for (int lane = 0; lane < 2; ++lane) {
                    const double exp = x87_to_f64(ctx,
                        x87_add(ctx, x87_mul(ctx, x87_load(pair_s[lane]), x87_load(fac)),
                                x87_load(orig_t[lane])));
                    if (!same_f64_bits(pair_t[lane], exp)) {
                        fprintf(stderr, "FAIL cert neon_add_scaled_pair\n");
                        return 1;
                    }
                }
            }

            const x87_cert_dd_t recip = x87_cert_dd_recip_f64(fac);
            double row[2] = { right[0], right[1] };
            const double orig_r[2] = { right[0], right[1] };
            if (x87_cert_neon_scale_pair_by_dd(row, recip)) {
                const x87_float80_t xr = x87_div(ctx, x87_load(1.0), x87_load(fac));
                for (int lane = 0; lane < 2; ++lane) {
                    const double exp = x87_to_f64(ctx, x87_mul(ctx, x87_load(orig_r[lane]), xr));
                    if (!same_f64_bits(row[lane], exp)) {
                        fprintf(stderr, "FAIL cert neon_scale_pair_by_dd\n");
                        return 1;
                    }
                }
            }
        }
#elif X87_CERT_SSE2
        const double fac = rng_wide();
        if (fac != 0.0 && x87_cert_input_safe(fac)) {
            double pair_t[2] = { dst[0], dst[1] };
            const double orig_t[2] = { dst[0], dst[1] };
            const double pair_s[2] = { left[0], left[1] };
            if (x87_cert_sse2_add_scaled_pair(pair_t, pair_s, _mm_set1_pd(fac))) {
                for (int lane = 0; lane < 2; ++lane) {
                    const double exp = x87_to_f64(ctx,
                        x87_add(ctx, x87_mul(ctx, x87_load(pair_s[lane]), x87_load(fac)),
                                x87_load(orig_t[lane])));
                    if (!same_f64_bits(pair_t[lane], exp)) {
                        fprintf(stderr, "FAIL cert sse2_add_scaled_pair\n");
                        return 1;
                    }
                }
            }

            const x87_cert_dd_t recip = x87_cert_dd_recip_f64(fac);
            double row[2] = { right[0], right[1] };
            const double orig_r[2] = { right[0], right[1] };
            if (x87_cert_sse2_scale_pair_by_dd(row, recip)) {
                const x87_float80_t xr = x87_div(ctx, x87_load(1.0), x87_load(fac));
                for (int lane = 0; lane < 2; ++lane) {
                    const double exp = x87_to_f64(ctx, x87_mul(ctx, x87_load(orig_r[lane]), xr));
                    if (!same_f64_bits(row[lane], exp)) {
                        fprintf(stderr, "FAIL cert sse2_scale_pair_by_dd\n");
                        return 1;
                    }
                }
            }
        }
#endif
    }
    return 0;
}

/* A number of `bits` significant bits (1 to 53), 2^-4 <= |x| < 2^4. */
static double rng_short(int bits)
{
    const uint64_t r = rng_u64();
    const uint64_t top = (r >> 11) | (UINT64_C(1) << 52);
    const double m = (double)(top & ~((UINT64_C(1) << (53 - bits)) - 1u));
    const double x = ldexp(m, (int)(r & 7u) - 56);
    return (r & 8u) ? -x : x;
}

/* Results that fit 64 bits, exact ties of a store, and sums that cancel down to
 * the product's rounding: decided, and equal to the engine's bit for bit. */
static int check_exact_results(void)
{
    const x87_ctx_t ctx = x87_ctx_default();
    int short_sums = 0, cancelled = 0;
    const int trials = 40000;
    for (int trial = 0; trial < trials; ++trial) {
        /* Three kinds: products of floats, short numbers near ties, full doubles. */
        const int kind = trial % 3;
        const double a = rng_short(kind == 0 ? 24 : 53);
        const double b = rng_short(kind == 0 ? 24 : kind == 1 ? 3 : 53);
        const double c = rng_short(kind == 0 ? 24 : 53);
        const x87_float80_t xp = x87_mul(ctx, x87_load(a), x87_load(b));
        const x87_float80_t xs = x87_add(ctx, xp, x87_load(c));
        const x87_float80_t xd = x87_sub(ctx, xp, x87_load(a * b));
        const x87_cert_dd_t products[2] = {x87_cert_dd_mul_f64(a, b), x87_cert_dd_mul_f64_rounded(a, b)};
        for (int way = 0; way < 2; ++way) {
            const x87_cert_dd_t s = x87_cert_dd_add_f64(products[way], c);
            const x87_cert_dd_t t = x87_cert_dd_add(x87_cert_dd_exact(c), products[way]);
            const x87_cert_dd_t d = x87_cert_dd_sub_f64(products[way], a * b);
            double got;
            float gotf;
            const bool decided = x87_cert_dd_to_double(s, &got);
            if (decided && !same_f64_bits(got, x87_to_f64(ctx, xs))) return 1;
            if (kind != 2) short_sums += decided;
            if (x87_cert_dd_to_double(t, &got) && !same_f64_bits(got, x87_to_f64(ctx, xs))) return 1;
            if (x87_cert_dd_to_float(s, &gotf) && !same_f32_bits(gotf, x87_to_f32(ctx, xs))) return 1;
            const bool rest = x87_cert_dd_to_double(d, &got);
            if (rest && !same_f64_bits(got, x87_to_f64(ctx, xd))) return 1;
            if (way == 1) cancelled += rest;
            if (x87_cert_dd_to_float(d, &gotf) && !same_f32_bits(gotf, x87_to_f32(ctx, xd))) return 1;
        }
    }
    printf("exact results: %d of %d short sums, %d of %d cancelled sums decided\n",
           short_sums, 2 * (trials - trials / 3), cancelled, trials);
    return cancelled != trials || short_sums < (2 * (trials - trials / 3)) / 100 * 99;
}

/* Quotients, roots and products of short numbers fit 64 bits: no error, and the
 * engine's value. */
static int check_unrounded_operations(void)
{
    const x87_ctx_t ctx = x87_ctx_default();
    for (int trial = 0; trial < 20000; ++trial) {
        const double a = rng_short(20), b = rng_short(20), c = rng_short(10);
        const double ab = a * b, root = fabs(a);
        const x87_float80_t xq = x87_div(ctx, x87_load(ab), x87_load(b));
        const x87_float80_t xr = x87_sqrt(ctx, x87_load(a * a));
        const x87_float80_t xm = x87_mul(ctx, x87_mul(ctx, x87_load(a), x87_load(b)), x87_load(c));
        const x87_cert_dd_t exact = x87_cert_dd_exact(ab);
        const double power = ldexp(1.0, trial % 40 - 20);
        x87_cert_dd_t v[6];
        v[0] = x87_cert_dd_div_f64(exact, b);
        if (!x87_cert_dd_div_scalar_by_dd(ab, x87_cert_dd_exact(b), &v[1])) return 1;
        if (!x87_cert_dd_sqrt(x87_cert_dd_exact(a * a), &v[2])) return 1;
        v[3] = x87_cert_dd_mul_by_f64(exact, c);
        v[4] = x87_cert_dd_mul(exact, x87_cert_dd_exact(c));
        v[5] = x87_cert_dd_recip_f64(power);
        const x87_float80_t want[6] = {xq, xq, xr, xm, xm, x87_load(1.0 / power)};
        for (int i = 0; i < 6; ++i) {
            if (v[i].lo != 0.0 || v[i].err != 0.0 || !same_f64_bits(v[i].hi, x87_to_f64(ctx, want[i]))) {
                fprintf(stderr, "FAIL cert unrounded operation %d\n", i);
                return 1;
            }
        }
        if (v[2].hi != root) return 1;
    }
    return 0;
}

/* Stores of values around powers of two: half a unit above one is twice half a
 * unit below it. */
static int check_stores_at_powers(void)
{
    const x87_ctx_t ctx = x87_ctx_default();
    int decided = 0;
    const int trials = 40000;
    for (int trial = 0; trial < trials; ++trial) {
        const double power = ldexp((trial & 1) ? 1.0 : -1.0, (int)(rng_u64() % 41u) - 20);
        const double part = rng_short(53) * rng_unit(); /* up to 16 units of the last place */
        const double a = power * ldexp(part, (trial & 2) ? -24 : -53), b = 1.0 + ldexp(rng_unit(), -3);
        const x87_float80_t x = x87_add(ctx, x87_load(power), x87_mul(ctx, x87_load(a), x87_load(b)));
        const x87_cert_dd_t v = x87_cert_dd_add_f64(x87_cert_dd_mul_f64(a, b), power);
        double d = 0.0;
        float f = 0.0f;
        const bool ok_d = x87_cert_dd_to_double(v, &d), ok_f = x87_cert_dd_to_float(v, &f);
        if ((ok_d && !same_f64_bits(d, x87_to_f64(ctx, x))) || (ok_f && !same_f32_bits(f, x87_to_f32(ctx, x)))) {
            fprintf(stderr, "FAIL cert store at a power of two: %a %a %a\n", power, a, b);
            return 1;
        }
        decided += ok_d + ok_f;
    }
    printf("stores at powers of two: %d of %d decided\n", decided, 2 * trials);
    return decided < 2 * trials / 100 * 99;
}

/* One step of an elimination: the target nearly cancels the product. */
static int check_elimination(void)
{
    int decided = 0;
    const int trials = 60000;
    const x87_ctx_t ctx = x87_ctx_default();
    const double odd[8] = {0.0, -0.0, 4.9e-324, 1e-200, 1e200, 1e290, (double)INFINITY, (double)NAN};
    for (int trial = 0; trial < trials; ++trial) {
        const int kind = trial % 6;
        const double factor = kind == 1 ? rng_short(1 + trial % 9) : kind == 5 ? rng_unit() * 1e-129 : rng_short(53);
        double source[2], target[2], want[2];
        for (int i = 0; i < 2; ++i) {
            const uint64_t r = rng_u64();
            source[i] = kind == 5 ? rng_unit() * 1e-129 : rng_short(kind == 1 ? 1 + trial % 11 : 53);
            target[i] = -(source[i] * factor);
            if (kind == 2) target[i] *= 1.0 + (double)(r % 9u) * 0x1p-52;
            if (kind == 3) target[i] += rng_unit() * (r & 1u ? 1.0 : 1e-12);
            if (kind == 4 && (r & 1u)) source[i] = odd[r >> 1 & 7u];
            if (kind == 4 && (r & 16u)) target[i] = odd[r >> 5 & 7u];
            want[i] = x87_to_f64(ctx, x87_add(ctx, x87_mul(ctx, x87_load(source[i]), x87_load(factor)),
                                              x87_load(target[i])));
        }
        if (factor == 0.0 || !x87_cert_input_safe(factor)) continue;
#if X87_CERT_NEON
        const bool ok = x87_cert_neon_eliminate_pair(target, source, vdupq_n_f64(factor));
#elif X87_CERT_SSE2
        const bool ok = x87_cert_sse2_eliminate_pair(target, source, _mm_set1_pd(factor));
#else
        bool ok = true;
        for (int i = 0; i < 2; ++i) {
            const x87_cert_dd_t product = x87_cert_dd_mul_f64_rounded(source[i], factor);
            const x87_cert_dd_t sum = x87_cert_dd_add_f64(product, target[i]);
            if (!x87_cert_dd_to_double(sum, &target[i])) ok = false;
        }
#endif
        if (ok && (!same_f64_bits(target[0], want[0]) || !same_f64_bits(target[1], want[1]))) {
            fprintf(stderr, "FAIL cert elimination, kind %d: %a %a, not %a %a\n", kind,
                    target[0], target[1], want[0], want[1]);
            return 1;
        }
        if (kind < 3) decided += ok;
    }
    printf("eliminations: %d of %d cancelled pairs decided\n", decided, trials / 2);
    return decided != trials / 2;
}

/* A store near a rounding midpoint is decided when the bound ends before it, and only then. */
static int check_stores_at_midpoints(void)
{
    for (int trial = 0; trial < 40000; ++trial) {
        const float f = (float)ldexp(1.0 + rng_unit(), (int)(rng_u64() % 41u) - 20);
        const float next = nextafterf(f, (trial & 1) ? 0.0f : INFINITY);
        const double middle = 0.5 * ((double)f + (double)next);
        const double sign = (trial & 2) ? -1.0 : 1.0;
        const double dist = fabs((double)next - (double)f) * ldexp(0.5 + 0.4 * rng_unit(), -1 - (int)(rng_u64() % 8u));
        const double val = sign * (middle + (f < next ? -dist : dist));
        float out;
        if (!x87_cert_to_float(val, dist * 0.999, &out) || out != (float)sign * f ||
            x87_cert_to_float(val, dist * 1.001, &out)) {
            fprintf(stderr, "FAIL cert store near a midpoint: %a, %a away\n", val, dist);
            return 1;
        }
    }
    return 0;
}

static int check_subnormal_inputs(bool gradual)
{
    /* Runtime inputs on both sides of the normal boundary, with both signs. */
    static const volatile struct {
        uint32_t single;
        uint64_t wide;
        uint16_t se32, se64;
        uint64_t sig32, sig64;
        unsigned flags;
    } cases[] = {
        {0, 0, 0, 0, 0, 0, 0},
        {1, 1, 0x3f6a, 0x3bcd, UINT64_C(0x8000000000000000), UINT64_C(0x8000000000000000), X87_EXC_DENORMAL},
        {0x007fffffu, UINT64_C(0x000fffffffffffff), 0x3f80, 0x3c00,
         UINT64_C(0xfffffe0000000000), UINT64_C(0xfffffffffffff000), X87_EXC_DENORMAL},
        {0x00800000u, UINT64_C(0x0010000000000000), 0x3f81, 0x3c01,
         UINT64_C(0x8000000000000000), UINT64_C(0x8000000000000000), 0}
    };
    int failures = 0;
    for (unsigned i = 0; i < 2 * sizeof(cases) / sizeof(cases[0]); ++i) {
        const unsigned k = i / 2;
        const unsigned sign = (i & 1u) << 15;
        const uint32_t single = cases[k].single | (sign << 16);
        const uint64_t wide = cases[k].wide | ((uint64_t)sign << 48);
        float f;
        double d;
        memcpy(&f, &single, sizeof(f));
        memcpy(&d, &wide, sizeof(d));
        const x87_float80_t a = x87_from_f32(f), b = x87_from_f64(d);
        x87_state_t st;
        x87_state_init(&st, X87_PREC_64, X87_ROUND_NEAREST);
        const x87_float80_t x = x87_state_load_f32(&st, f);
        const unsigned single_flags = x87_state_get_exceptions(&st);
        x87_state_clear_exceptions(&st);
        const x87_float80_t y = x87_state_load_f64(&st, d);
        if (a.se != (cases[k].se32 | sign) || a.sig != cases[k].sig32 ||
            b.se != (cases[k].se64 | sign) || b.sig != cases[k].sig64 ||
            x.se != a.se || x.sig != a.sig || y.se != b.se || y.sig != b.sig ||
            single_flags != cases[k].flags || x87_state_get_exceptions(&st) != cases[k].flags) {
            fprintf(stderr, "FAIL subnormal load, case %u\n", i);
            ++failures;
        }
        /* Only signed zero lies inside the allowed input range here. */
        if (x87_cert_input_safe_f32(f) != (k == 0) ||
            x87_cert_input_safe(d) != (k == 0)) {
            fprintf(stderr, "FAIL certified input range, case %u\n", i);
            ++failures;
        }
        x87_cert_dot_t sum = {1.0, 0.0, 1.0};
        if (x87_cert_dot_add(&sum, d, 1.0) != (k == 0) ||
            x87_cert_dot_add(&sum, 1.0, d) != (k == 0) ||
            sum.hi != 1.0 || sum.lo != 0.0 || sum.mag != 1.0) {
            fprintf(stderr, "FAIL dot product zero term, case %u\n", i);
            ++failures;
        }
    }
    double d = 7.0;
    float f = 7.0f;
    if (x87_cert_round_nearest() != gradual ||
        x87_cert_to_double(-0.0, 0.0, 0.0, &d) != gradual ||
        x87_cert_to_float(-0.0, 0.0, &f) != gradual ||
        !same_f64_bits(d, gradual ? -0.0 : 7.0) || !same_f32_bits(f, gradual ? -0.0f : 7.0f)) {
        fprintf(stderr, "FAIL certified signed zero, gradual=%d\n", gradual);
        ++failures;
    }
    const uint64_t bits = cases[1].wide;
    double tiny;
    memcpy(&tiny, &bits, sizeof(tiny));
    d = 7.0;
    f = 7.0f;
    if (x87_cert_to_double(tiny, 0.0, 0.0, &d) || x87_cert_to_float(tiny, 0.0, &f) ||
        d != 7.0 || f != 7.0f) {
        fprintf(stderr, "FAIL certified subnormal store, gradual=%d\n", gradual);
        ++failures;
    }
#if X87_CERT_NEON || X87_CERT_SSE2
    /* Zero terms must not hide a flushed source or destination lane. */
    if (!gradual) {
        const double source[] = {tiny, 0.0};
        double target[] = {0.0, tiny};
#if X87_CERT_NEON
        const bool accepted = x87_cert_neon_add_scaled_pair(target, source, vdupq_n_f64(1.0));
#else
        const bool accepted = x87_cert_sse2_add_scaled_pair(target, source, _mm_set1_pd(1.0));
#endif
        if (accepted || !same_f64_bits(target[0], 0.0) || !same_f64_bits(target[1], tiny)) {
            fprintf(stderr, "FAIL certified pair with flushing enabled\n");
            ++failures;
        }
    }
#endif
    return failures;
}

#if X87_CERT_NEON
static uint64_t read_fpcr(void)
{
#if defined(_MSC_VER)
    return (uint64_t)_ReadStatusReg(ARM64_FPCR);
#else
    uint64_t fpcr;
    __asm__ __volatile__("mrs %0, fpcr" : "=r"(fpcr) : : "memory");
    return fpcr;
#endif
}

static void write_fpcr(uint64_t fpcr)
{
#if defined(_MSC_VER)
    _WriteStatusReg(ARM64_FPCR, (int64_t)fpcr);
#else
    __asm__ __volatile__("msr fpcr, %0" : : "r"(fpcr) : "memory");
#endif
}
#endif

static int check_gradual_underflow(void)
{
    int (*volatile check)(bool) = check_subnormal_inputs;
    int failures = 0;
#if X87_CERT_NEON
    const uint64_t saved = read_fpcr();
    const uint64_t flush = UINT64_C(1) << 24;
    for (unsigned i = 0; i < 2; ++i) {
        const uint64_t control = (saved & ~flush) | (i ? flush : 0);
        write_fpcr(control);
        failures += read_fpcr() != control;
        failures += check(i == 0);
        failures += read_fpcr() != control;
    }
    write_fpcr(saved);
#elif X87_CERT_SSE2 && !defined(__wasm__)
    const unsigned saved = _mm_getcsr();
    const unsigned modes[] = {0, 0x40u, 0x8000u, 0x8040u};
    for (size_t i = 0; i < sizeof(modes) / sizeof(modes[0]); ++i) {
        const unsigned control = (saved & ~0x8040u) | modes[i];
        _mm_setcsr(control);
        failures += _mm_getcsr() != control;
        failures += check(i == 0);
        failures += ((_mm_getcsr() ^ control) & ~63u) != 0u;
    }
    _mm_setcsr(saved);
#else
    failures += check(true);
#endif
    return failures;
}

int main(void)
{
    int failures = 0;
    failures += check_rounding_guard();
    failures += check_gradual_underflow();
    failures += check_intermediate_bounds();
    failures += check_certified_ops();
    failures += check_exact_results();
    failures += check_unrounded_operations();
    failures += check_stores_at_powers();
    failures += check_elimination();
    failures += check_stores_at_midpoints();
    if (failures != 0) {
        fprintf(stderr, "test_cert: %d failure(s)\n", failures);
        return 1;
    }
    printf("test_cert: OK\n");
    return 0;
}
