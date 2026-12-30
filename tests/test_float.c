/* test_float.c -- Single-rounding addition and multiplication. */
#include <libx87/x87.h>

#include <fenv.h>
#include <stdio.h>
#include <string.h>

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

int main(void)
{
    fenv_t saved;
    if (feholdexcept(&saved)) return 2;
    const int cases = check_cases();
    const int flags = fetestexcept(FE_ALL_EXCEPT);
    if (fesetenv(&saved) || flags) {
        fprintf(stderr, "floating-point environment failure: flags=%x\n", (unsigned)flags);
        return 1;
    }
    if (cases) return 1;
    puts("test_float: OK");
    return 0;
}
