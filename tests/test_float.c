/* test_float.c -- Single-rounding addition and multiplication. */
#include <libx87/x87.h>

#include <fenv.h>
#include <inttypes.h>
#include <stdio.h>
#include <string.h>

#if defined(__aarch64__) || defined(_M_ARM64)
#if defined(_MSC_VER) && !defined(__clang__)
#include <intrin.h>
#include <arm64intr.h>
#endif
#elif defined(__x86_64__) || defined(_M_X64) || defined(_M_IX86) || defined(__SSE2__)
#include <xmmintrin.h>
#endif

static float from_bits(uint32_t bits)
{
    float value;
    memcpy(&value, &bits, sizeof(value));
    return value;
}

static uint32_t bits_of(float value)
{
    uint32_t bits;
    memcpy(&bits, &value, sizeof(bits));
    return bits;
}

static int check(uint32_t a, uint32_t b, uint32_t expected, bool multiply)
{
    const float x = from_bits(a), y = from_bits(b);
    const uint32_t actual = bits_of(multiply ? x87_multiply_float(x, y) : x87_add_float(x, y));
    if (actual == expected) return 0;
    fprintf(stderr, "%08x %c %08x expected=%08x actual=%08x\n", a, multiply ? '*' : '+', b, expected, actual);
    return 1;
}

static int check_cases(void)
{
    /* Expected encodings use integer arithmetic in units of 2^-149.
     * NaNs retain the first payload with the quiet bit set. */
    static const struct {
        uint32_t a, b, sum, product;
    } cases[] = {
        /* Ordinary arithmetic and zero signs */
        {0x3f800000u, 0x40000000u, 0x40400000u, 0x40000000u},
        {0x3fc00000u, 0xc0800000u, 0xc0200000u, 0xc0c00000u},
        {0x00000000u, 0x80000000u, 0x00000000u, 0x80000000u},
        {0x80000000u, 0x80000000u, 0x80000000u, 0x00000000u},
        {0x80000000u, 0xc0000000u, 0xc0000000u, 0x00000000u},
        {0x3f800000u, 0xbf800000u, 0x00000000u, 0xbf800000u},
        /* Alignment, cancellation and carry across powers of two */
        {0x3f800000u, 0xb3000000u, 0x3f800000u, 0xb3000000u},
        {0x3f800000u, 0xb3000001u, 0x3f7fffffu, 0xb3000001u},
        {0x3f800000u, 0xbf7fffffu, 0x33800000u, 0xbf7fffffu},
        {0x3fffffffu, 0x33800000u, 0x40000000u, 0x33ffffffu},
        {0x7f000000u, 0x00000001u, 0x7f000000u, 0x34800000u},
        {0x7f7fffffu, 0x72ffffffu, 0x7f7fffffu, 0x7f800000u},
        {0x7f7fffffu, 0x73000000u, 0x7f800000u, 0x7f800000u},
        {0x7f7fffffu, 0x3f800001u, 0x7f7fffffu, 0x7f800000u},
        {0xff7fffffu, 0x40000000u, 0xff7fffffu, 0xff800000u},
        /* Gradual underflow and products that must round only once */
        {0x00000001u, 0x00000001u, 0x00000002u, 0x00000000u},
        {0x00800000u, 0x807fffffu, 0x00000001u, 0x80000000u},
        {0x007fffffu, 0x00000001u, 0x00800000u, 0x00000000u},
        {0x80000001u, 0x3f000000u, 0x3f000000u, 0x80000000u},
        {0x00000003u, 0x3f000000u, 0x3f000000u, 0x00000002u},
        {0x00ffffffu, 0x3f000000u, 0x3f000000u, 0x00800000u},
        {0x1f800001u, 0x1f800001u, 0x20000001u, 0x00200001u},
        {0x1f800003u, 0x1f800001u, 0x20000002u, 0x00200001u},
        {0x00800000u, 0x3f7fffffu, 0x3f7fffffu, 0x00800000u},
        {0x00800001u, 0xbf7fffffu, 0xbf7fffffu, 0x80800000u},
        /* Infinity, indefinite results and the first NaN payload */
        {0x00000000u, 0x7f800000u, 0x7f800000u, 0xffc00000u},
        {0xff800000u, 0x80000000u, 0xff800000u, 0xffc00000u},
        {0x7f800000u, 0xff800000u, 0xffc00000u, 0xff800000u},
        {0x7f800000u, 0x7f800000u, 0x7f800000u, 0x7f800000u},
        {0x7f800000u, 0xbf800000u, 0x7f800000u, 0xff800000u},
        {0x7f812345u, 0xffc0abcdu, 0x7fc12345u, 0x7fc12345u},
        {0xffc0abcdu, 0x7f812345u, 0xffc0abcdu, 0xffc0abcdu},
        {0x3f800000u, 0xff812345u, 0xffc12345u, 0xffc12345u},
        {0x7f800000u, 0x7f800001u, 0x7fc00001u, 0x7fc00001u},
    };
    for (unsigned i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        if (check(cases[i].a, cases[i].b, cases[i].sum, false) ||
            check(cases[i].a, cases[i].b, cases[i].product, true)) return 1;
    }

    /* Neither accumulation nor multiply-add may defer the first rounding. */
    const float half = from_bits(0x33800000u);
    const float sum = x87_add_float(1.0f, half);
    const float product = x87_multiply_float(from_bits(0x3f800001u), from_bits(0x3f7ffffeu));
    if (bits_of(x87_add_float(sum, half)) != 0x3f800000u ||
        bits_of(x87_add_float(product, -1.0f)) != 0u) {
        fprintf(stderr, "incorrect intermediate rounding\n");
        return 1;
    }
    return 0;
}

/* Cross-check all finite exponent pairs against the extended engine.
 * Products use at most 48 bits. Sums that can affect binary32 rounding
 * fit in 64 bits, even when the smaller term breaks a tie. */
static int check_exponents(void)
{
    const x87_ctx_t ctx = x87_ctx_make(X87_PREC_64, X87_ROUND_NEAREST);
    for (uint32_t i = 0; i < 255; ++i) {
        for (uint32_t j = 0; j < 255; ++j) {
            const uint32_t a = (i << 23) | ((i * 7919u + j * 65537u) & 0x7fffffu);
            const uint32_t b = (j << 23) | ((j * 8191u + i) & 0x7fffffu);
            const x87_float80_t x = x87_from_f32(from_bits(a));
            const x87_float80_t y = x87_from_f32(from_bits(b));
            const float sum = x87_to_f32(ctx, x87_add(ctx, x, y));
            const float diff = x87_to_f32(ctx, x87_sub(ctx, x, y));
            const float product = x87_to_f32(ctx, x87_mul(ctx, x, y));
            if (check(a, b, bits_of(sum), false) ||
                check(a, b | 0x80000000u, bits_of(diff), false) ||
                check(a, b, bits_of(product), true)) return 1;
        }
    }
    return 0;
}

static uint32_t nearest(uint32_t n, uint32_t d)
{
    const uint32_t q = n / d, r = n % d;
    return q + (uint32_t)(2 * r > d || (2 * r == d && (q & 1u)));
}

static int check_signed(uint32_t a, uint32_t b, uint32_t expected, bool multiply)
{
    const uint32_t sign = 0x80000000u;
    return check(a, b, expected, multiply) ||
           check(a | sign, multiply ? b : b | sign, expected | sign, multiply);
}

static int sweep(void)
{
    /* All subnormals and all values in the lowest normal binade. */
    for (uint32_t i = 0; i < 0x1000000u; ++i)
        if (check_signed(i, 0x3f000000u, nearest(i, 2), true)) return 1;

    for (uint32_t i = 0; i < 0x800000u; ++i) {
        const uint32_t a = 0x3f800000u + i;
        if (check_signed(a, 0x337fffffu, a, false) ||
            check_signed(a, 0x33800000u, a + (a & 1u), false) ||
            check_signed(a, 0x33800001u, a + 1, false)) return 1;

        /* A larger addend can carry the sum across 2. In units of
         * 2^-30 the three addends are 2^23 + 63, 2^23 + 64 and 2^23 + 65. */
        for (uint32_t j = 0; j < 3; ++j) {
            const uint32_t sum = ((0x800000u + i) << 7) + 0x800000u + 63u + j;
            const uint32_t expected = sum < 0x80000000u ? 0x3f000000u + nearest(sum, 128)
                                                        : 0x3f800000u + nearest(sum, 256);
            if (check(a, 0x3c00003fu + j, expected, false)) return 1;
        }

        /* Multiplication by 1.5 crosses the binade boundary at 2. */
        const uint32_t n = (0x800000u + i) * 3;
        const uint32_t product = n < 0x2000000u ? 0x3f000000u + nearest(n, 2) : 0x3f800000u + nearest(n, 4);
        if (check_signed(a, 0x3fc00000u, product, true)) return 1;
    }
    return 0;
}

/* Call through a volatile pointer so LTO cannot reuse a previous result
 * when the input bits are identical but the host rounding mode changes. */
typedef int (*float_check_t)(void);

#if defined(__aarch64__) || defined(_M_ARM64)

static uint64_t read_fpcr(void)
{
#if defined(_MSC_VER) && !defined(__clang__)
    return (uint64_t)_ReadStatusReg(ARM64_FPCR);
#else
    uint64_t value;
    __asm__ volatile("mrs %0, fpcr" : "=r"(value) : : "memory");
    return value;
#endif
}

static uint64_t read_fpsr(void)
{
#if defined(_MSC_VER) && !defined(__clang__)
    return (uint64_t)_ReadStatusReg(ARM64_FPSR);
#else
    uint64_t value;
    __asm__ volatile("mrs %0, fpsr" : "=r"(value) : : "memory");
    return value;
#endif
}

static void write_fp_state(uint64_t control, uint64_t status)
{
#if defined(_MSC_VER) && !defined(__clang__)
    _WriteStatusReg(ARM64_FPCR, (__int64)control);
    _WriteStatusReg(ARM64_FPSR, (__int64)status);
    __isb(0xf);
#else
    __asm__ volatile("msr fpcr, %0\n\tmsr fpsr, %1\n\tisb"
                     : : "r"(control), "r"(status) : "memory");
#endif
}

static int check_modes(float_check_t volatile run)
{
    const uint64_t control = read_fpcr(), status = read_fpsr();
    const uint64_t mode_mask = UINT64_C(15) << 22;
    unsigned failures = 0;
    for (unsigned i = 0; i < 32; ++i) {
        /* RMode[23:22], FZ[24], DN[25]. Seed IOC, OFC and IXC on pass two. */
        const uint64_t mode = (control & ~mode_mask) | ((uint64_t)(i & 15u) << 22);
        const uint64_t flags = i < 16 ? 0 : 0x15u;
        write_fp_state(mode, flags);
        const uint64_t before = read_fpcr(), initial = read_fpsr();
        const int result = run();
        const uint64_t after = read_fpcr(), final_status = read_fpsr();
        write_fp_state(control, status);
        if (before != mode || initial != flags || result || after != mode || final_status != flags) {
            fprintf(stderr, "mode %u: FPCR expected=%" PRIx64 " before=%" PRIx64 " after=%" PRIx64
                    " FPSR expected=%" PRIx64 " before=%" PRIx64 " after=%" PRIx64 " result=%d\n",
                    i, mode, before, after, flags, initial, final_status, result);
            ++failures;
        }
    }
    printf("ARM64 FPCR/FPSR: 32 states, %u failures\n", failures);
    return failures != 0;
}

#elif defined(__x86_64__) || defined(_M_X64) || defined(_M_IX86) || defined(__SSE2__)

static int check_modes(float_check_t volatile run)
{
    const unsigned saved = _mm_getcsr();
    unsigned failures = 0;
    for (unsigned i = 0; i < 32; ++i) {
        /* RC[14:13], FTZ[15], DAZ[6]. Repeat with IE, ZE and UE set. */
        const unsigned mode = ((i & 7u) << 13) | ((i & 8u) << 3);
        const unsigned flags = i < 16 ? 0u : 0x15u;
        const unsigned expected = (saved & ~0xe07fu) | mode | flags;
        _mm_setcsr(expected);
        const unsigned before = _mm_getcsr();
        const int result = run();
        const unsigned after = _mm_getcsr();
        _mm_setcsr(saved);
        if (before != expected || result || after != expected) {
            fprintf(stderr, "mode %u: MXCSR expected=%x before=%x after=%x result=%d\n",
                    i, expected, before, after, result);
            ++failures;
        }
    }
    printf("x86 MXCSR: 32 states, %u failures\n", failures);
    return failures != 0;
}

#else

static int check_modes(float_check_t run)
{
    return run();
}

#endif

int main(void)
{
    fenv_t saved;
    if (feholdexcept(&saved)) return 2;
    const int cases = check_modes(check_cases);
    const int exponents = check_exponents();
    const int boundaries = sweep();
    const int flags = fetestexcept(FE_ALL_EXCEPT);
    if (fesetenv(&saved) || flags) {
        fprintf(stderr, "floating-point environment failure: flags=%x\n", (unsigned)flags);
        return 1;
    }
    if (cases || exponents || boundaries) return 1;
    puts("test_float: OK");
    return 0;
}
