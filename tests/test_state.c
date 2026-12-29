/* test_state.c -- Stateful x87_state_t exception flags, isolation, quiet vs.
 * signaling compare, x87_add_float/x87_multiply_float, and rpcndr macro safety.
 */
#define small char
#include <libx87/x87.h>
#undef small

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static bool eq80(x87_float80_t a, x87_float80_t b)
{
    return a.se == b.se && a.sig == b.sig;
}

/* Check both sides of the word boundary, including halfway and sticky bits. */
static int check_add_alignment(void)
{
    int failures = 0;
    const x87_float80_t one = x87_from_i32(1);
    const uint64_t top = UINT64_C(1) << 63;
    for (unsigned gap = 62; gap <= 66; ++gap) {
        for (unsigned bit = 0; bit <= 1; ++bit) {
            const x87_float80_t v = x87_from_bits((uint16_t)(one.se - gap), top | bit);
            for (unsigned neg = 0; neg <= 1; ++neg) {
                x87_state_t fast, slow;
                x87_state_init(&fast, X87_PREC_64, X87_ROUND_NEAREST);
                slow = fast;
                const x87_float80_t sum = x87_state_add(&fast, neg ? x87_neg(v) : v, one);
                failures += !eq80(sum, x87_state_add_slow(&slow, one, v, neg));
                failures += x87_state_get_exceptions(&fast) != x87_state_get_exceptions(&slow);
            }
        }
    }
    return failures;
}

static const x87_prec_t precisions[] = { X87_PREC_24, X87_PREC_53, X87_PREC_64 };

/* Round the register to memory, then reload with a clean exception state. */
static int check_stores(x87_state_t fast, x87_float80_t a)
{
    x87_state_t slow = fast;
    int failures = 0;
    const float f = x87_state_store_f32(&fast, a), f_ref = x87_state_store_f32_slow(&slow, a);
    failures += memcmp(&f, &f_ref, sizeof(f)) != 0;
    failures += x87_state_get_exceptions(&fast) != x87_state_get_exceptions(&slow);
    x87_state_clear_exceptions(&fast);
    x87_state_clear_exceptions(&slow);
    failures += !eq80(x87_state_load_f32(&fast, f), x87_state_load_f32_slow(&slow, f_ref));
    failures += x87_state_get_exceptions(&fast) != x87_state_get_exceptions(&slow);

    x87_state_clear_exceptions(&fast);
    x87_state_clear_exceptions(&slow);
    const double d = x87_state_store_f64(&fast, a), d_ref = x87_state_store_f64_slow(&slow, a);
    failures += memcmp(&d, &d_ref, sizeof(d)) != 0;
    failures += x87_state_get_exceptions(&fast) != x87_state_get_exceptions(&slow);
    x87_state_clear_exceptions(&fast);
    x87_state_clear_exceptions(&slow);
    failures += !eq80(x87_state_load_f64(&fast, d), x87_state_load_f64_slow(&slow, d_ref));
    failures += x87_state_get_exceptions(&fast) != x87_state_get_exceptions(&slow);
    return failures;
}

static int check_float_conversions(void)
{
    /* Include signed zero, the smallest subnormal and the normal boundary
     * of each memory format, as well as values halfway between stores. */
    const uint64_t top = UINT64_C(1) << 63;
    const int exponents[] = { -1075, -1074, -1023, -1022, -150, -149, -127, -126, 0, 127, 128, 1023, 1024 };
    const uint64_t tails[] = { 0, 1, 0x400u, UINT64_C(1) << 39, UINT64_MAX };
    int failures = 0;
    for (unsigned mode = 0; mode < 12; ++mode) {
        x87_state_t st;
        x87_state_init(&st, precisions[mode % 3], (x87_round_t)(mode / 3));
        failures += check_stores(st, x87_from_bits(0x8000u, 0));
        for (unsigned i = 0; i < sizeof(exponents) / sizeof(exponents[0]); ++i) {
            for (unsigned j = 0; j < sizeof(tails) / sizeof(tails[0]); ++j) {
                const x87_float80_t v = x87_from_bits((uint16_t)(0x3fff + exponents[i]), top | tails[j]);
                failures += check_stores(st, v);
                failures += check_stores(st, x87_neg(v));
            }
        }
    }
    return failures;
}

static int check_float_products(void)
{
    const uint32_t bits[] = { 0u, 0x80000000u, 1u, 0x00800000u, 0x3f800001u,
                              0xbfffffffu, 0x7f7fffffu, 0x7f800000u, 0x7fc00001u };
    const unsigned count = (unsigned)(sizeof(bits) / sizeof(bits[0]));
    int failures = 0;
    for (unsigned i = 0; i < count; ++i) {
        for (unsigned j = 0; j < count; ++j) {
            float a, b;
            memcpy(&a, &bits[i], sizeof(a));
            memcpy(&b, &bits[j], sizeof(b));
            for (unsigned mode = 0; mode < 12; ++mode) {
                x87_state_t fast, slow;
                x87_state_init(&fast, precisions[mode % 3], (x87_round_t)(mode / 3));
                slow = fast;
                const x87_float80_t x = x87_state_load_f32_slow(&slow, a);
                const x87_float80_t y = x87_state_load_f32_slow(&slow, b);
                failures += !eq80(x87_state_mul_f32(&fast, a, b), x87_state_mul_slow(&slow, x, y));
                failures += x87_state_get_exceptions(&fast) != x87_state_get_exceptions(&slow);
            }
        }
    }
    return failures;
}

static int check_exp_limits(void)
{
    int failures = 0;
    const x87_float80_t inf = x87_from_bits(0x7fffu, UINT64_C(1) << 63);
    const x87_float80_t huge = x87_from_bits(0x7ffeu, UINT64_MAX);
    const x87_float80_t zero = x87_from_i32(0);
    for (int mode = 0; mode < 4; ++mode) {
        x87_state_t st;
        x87_state_init(&st, X87_PREC_64, (x87_round_t)mode);
        failures += !eq80(x87_state_exp(&st, inf), inf);
        failures += !eq80(x87_state_exp(&st, x87_neg(inf)), zero);
        failures += x87_state_get_exceptions(&st) != 0u;
        const x87_float80_t high = mode == X87_ROUND_DOWN || mode == X87_ROUND_TO_ZERO ? huge : inf;
        const x87_float80_t low = mode == X87_ROUND_UP ? x87_from_bits(0u, 1u) : zero;
        failures += !eq80(x87_state_exp(&st, huge), high);
        failures += !eq80(x87_exp(st.ctx, huge), high);
        failures += x87_state_get_exceptions(&st) != (X87_EXC_OVERFLOW | X87_EXC_INEXACT);
        x87_state_clear_exceptions(&st);
        failures += !eq80(x87_state_exp(&st, x87_neg(huge)), low);
        failures += !eq80(x87_exp(st.ctx, x87_neg(huge)), low);
        failures += x87_state_get_exceptions(&st) != (X87_EXC_UNDERFLOW | X87_EXC_INEXACT);
    }
    return failures;
}

#if defined(_MSC_VER) && defined(_M_IX86)
/* Capture ST(0) before the caller can narrow it to float or double. */
static int check_extended_return(void)
{
    x87_state_t context;
    const x87_float80_t value = x87_from_bits(0xbfffu, UINT64_C(0x8000000000000001));
    volatile uint8_t single[10], wide[10];
    x87_state_init(&context, X87_PREC_64, X87_ROUND_NEAREST);
    __asm {
        lea ecx, value
        push dword ptr [ecx+12]
        push dword ptr [ecx+8]
        push dword ptr [ecx+4]
        push dword ptr [ecx]
        lea eax, context
        push eax
        call x87_state_return_f32
        fstp tbyte ptr [single]
        call x87_state_return_f64
        fstp tbyte ptr [wide]
        add esp, 20
    }
    uint8_t expected[10];
    x87_to_bytes(value, expected);
    for (int i = 0; i < 10; ++i) {
        if (single[i] != expected[i] || wide[i] != expected[i]) return 1;
    }
    return 0;
}
#endif

int main(void)
{
    int failures = 0;
    x87_state_t st, other;
    x87_state_init(&st, X87_PREC_64, X87_ROUND_NEAREST);
    x87_state_init(&other, X87_PREC_24, X87_ROUND_UP);

    const x87_float80_t zero = x87_state_load_i32(&st, 0);
    const x87_float80_t one = x87_state_load_i32(&st, 1);
    const x87_float80_t three = x87_state_load_i32(&st, 3);

    /* Exercise both ST(0) return helpers on MSVC Win32 and their portable fallbacks. */
    failures += x87_state_return_f32(&st, x87_from_f32(-1.25f)) != -1.25f;
    failures += x87_state_return_f64(&st, x87_from_f64(1.0000000000000002)) != 1.0000000000000002;
    failures += x87_state_get_exceptions(&st) != 0u;

    /* Division by zero sets DIVBYZERO on st only, not on other */
    const x87_float80_t inf = x87_state_div(&st, one, zero);
    failures += (inf.se != 0x7fffu || inf.sig != UINT64_C(0x8000000000000000));
    failures += ((x87_state_get_exceptions(&st) & X87_EXC_DIVBYZERO) == 0u);
    failures += ((x87_state_get_exceptions(&other) & X87_EXC_DIVBYZERO) != 0u);
    x87_state_clear_exceptions(&st);
    failures += (x87_state_get_exceptions(&st) != 0u);

    /* Fast path inexact accumulation */
    (void)x87_state_div(&st, one, three);
    failures += (x87_state_get_exceptions(&st) != (unsigned)X87_EXC_INEXACT);
    x87_state_clear_exceptions(&st);

    /* 0 / 0 sets INVALID */
    const x87_float80_t nan = x87_state_div(&st, zero, zero);
    failures += ((x87_state_get_exceptions(&st) & X87_EXC_INVALID) == 0u);
    x87_state_clear_exceptions(&st);

    /* Quiet vs signaling compare on QNaN */
    failures += (x87_state_compare(&st, nan, one, true) != X87_UNORDERED);
    failures += (x87_state_get_exceptions(&st) != 0u);
    failures += (x87_state_compare(&st, nan, one, false) != X87_UNORDERED);
    failures += ((x87_state_get_exceptions(&st) & X87_EXC_INVALID) == 0u);
    x87_state_clear_exceptions(&st);

    /* Overflow on store_f32 */
    const x87_float80_t huge = x87_from_bits(0x7ffeu, UINT64_MAX);
    const float ovf = x87_state_store_f32(&st, huge);
    uint32_t ovf_bits;
    memcpy(&ovf_bits, &ovf, sizeof(ovf_bits));
    failures += (ovf_bits != 0x7f800000u);
    failures += ((x87_state_get_exceptions(&st) & (X87_EXC_OVERFLOW | X87_EXC_INEXACT)) !=
                 (unsigned)(X87_EXC_OVERFLOW | X87_EXC_INEXACT));
    x87_state_clear_exceptions(&st);

    /* Subnormal input raises DENORMAL */
    const float sub_f32 = ldexpf(1.0f, -140);
    (void)x87_state_load_f32(&st, sub_f32);
    failures += (x87_state_get_exceptions(&st) != (unsigned)X87_EXC_DENORMAL);
    x87_state_clear_exceptions(&st);

    /* fyl2x special exception flags: log2(0) -> DIVBYZERO, log2(-1) -> INVALID */
    (void)x87_state_fyl2x(&st, zero, one);
    failures += ((x87_state_get_exceptions(&st) & X87_EXC_DIVBYZERO) == 0u);
    x87_state_clear_exceptions(&st);
    (void)x87_state_fyl2x(&st, x87_neg(one), one);
    failures += ((x87_state_get_exceptions(&st) & X87_EXC_INVALID) == 0u);
    x87_state_clear_exceptions(&st);

    /* Constants do not raise INEXACT */
    (void)x87_state_ln2(&st);
    (void)x87_state_log2e(&st);
    (void)x87_state_pi(&st);
    failures += (x87_state_get_exceptions(&st) != 0u);

    /* raise_exceptions */
    x87_state_raise_exceptions(&st, X87_EXC_UNDERFLOW);
    failures += (x87_state_get_exceptions(&st) != (unsigned)X87_EXC_UNDERFLOW);
    x87_state_clear_exceptions(&st);

    /* x87_add_float and x87_multiply_float single-rounding checks */
    failures += (x87_add_float(1.0f, 2.0f) != 3.0f);
    failures += (x87_multiply_float(1.5f, -4.0f) != -6.0f);
    failures += !isnan(x87_multiply_float(0.0f, INFINITY));
    failures += !eq80(x87_state_exp(&st, zero), one);
    failures += check_add_alignment();
    failures += check_float_conversions();
    failures += check_float_products();
    failures += check_exp_limits();
#if defined(_MSC_VER) && defined(_M_IX86)
    failures += check_extended_return();
#endif

    /* Hardware control word enter/leave round-trip */
    const uint16_t saved = x87_hw_enter_extended();
    x87_hw_leave_extended(saved);

    if (failures != 0) {
        fprintf(stderr, "test_state: %d failure(s)\n", failures);
        return 1;
    }
    printf("test_state: OK\n");
    return 0;
}
