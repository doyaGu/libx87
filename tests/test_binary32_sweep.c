/* Exhaust the binary32 significand at rounding boundaries, using integer
 * quotients in the target binade for the independently rounded values. */
#include "binary32.h"

#include <fenv.h>
#include <stdio.h>

static uint32_t nearest(uint32_t n, uint32_t d)
{
    const uint32_t q = n / d, r = n % d;
    return q + (uint32_t)(2 * r > d || (2 * r == d && (q & 1u)));
}

static int check(uint32_t a, uint32_t b, uint32_t expected, bool multiply)
{
    const uint32_t sign = 0x80000000u;
    const word2 x = {expand32(a), expand32(a | sign)};
    const word2 y = {expand32(b), expand32(multiply ? b : b | sign)};
    const word2 h = binary32(x, y, multiply, false);
    const word2 i = binary32(x, y, multiply, true);
    const uint32_t neg = expected | sign;
    if (pack32(h[0]) != expected || pack32(h[1]) != neg ||
        pack32(i[0]) != expected || pack32(i[1]) != neg) {
        fprintf(stderr, "%08x %c %08x expected=%08x hybrid=%08x/%08x integer=%08x/%08x\n",
                a, multiply ? '*' : '+', b, expected, pack32(h[0]), pack32(h[1]), pack32(i[0]), pack32(i[1]));
        return 1;
    }
    return 0;
}

static int sweep(void)
{
    /* All subnormals and all values in the lowest normal binade. */
    for (uint32_t i = 0; i < 0x1000000u; ++i)
        if (check(i, 0x3f000000u, nearest(i, 2), true)) return 1;

    for (uint32_t i = 0; i < 0x800000u; ++i) {
        const uint32_t a = 0x3f800000u + i;
        if (check(a, 0x337fffffu, a, false) ||
            check(a, 0x33800000u, a + (a & 1u), false) ||
            check(a, 0x33800001u, a + 1, false)) return 1;

        /* Multiplication by 1.5 crosses the binade boundary at 2. */
        const uint32_t n = (0x800000u + i) * 3;
        const uint32_t product = n < 0x2000000u ? 0x3f000000u + nearest(n, 2) : 0x3f800000u + nearest(n, 4);
        if (check(a, 0x3fc00000u, product, true)) return 1;
        const uint32_t values[2][2] = {{a, a | 0x80000000u}, {0x3fc00000u, 0x3fc00000u}};
        const uint64_t expected = ((uint64_t)(product | 0x80000000u) << 32) | product;
        uint64_t pair;
        if (!multiply_pair(values, &pair) || pair != expected) {
            fprintf(stderr, "packed multiplication failed for %08x\n", a);
            return 1;
        }
    }
    return 0;
}

int main(void)
{
    fenv_t saved;
    if (feholdexcept(&saved)) return 2;
    const int result = sweep();
    const int flags = fetestexcept(FE_ALL_EXCEPT);
    if (fesetenv(&saved) || flags) {
        fprintf(stderr, "floating-point environment failure: flags=%x\n", (unsigned)flags);
        return 1;
    }
    if (!result) puts("verified 100663296 signed results and 16777216 packed products");
    return result;
}
