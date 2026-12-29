/* Independently verify the integer oracle with exact MPFR intermediates.
 * Round every product and sum to binary32, including subnormal stores. */
#include "binary32_vectors.h"

#include <mpfr.h>

static mpfr_t left, right, result;
static unsigned conversions, nan_results;

static void load_operand(mpfr_ptr x, uint32_t bits)
{
    const uint32_t exp = (bits >> 23) & 255u;
    const uint32_t frac = bits & 0x7fffffu;
    if (exp == 255u) {
        if (frac) mpfr_set_nan(x);
        else mpfr_set_inf(x, 1);
    } else {
        const uint32_t sig = exp ? 0x800000u | frac : frac;
        const int power = exp ? (int)exp - 150 : -149;
        if (mpfr_set_ui_2exp(x, sig, power, MPFR_RNDN)) abort();
    }
    if (bits >> 31) mpfr_neg(x, x, MPFR_RNDN);
}

static uint32_t calculate(uint32_t a, uint32_t b, int multiply)
{
    load_operand(left, a);
    load_operand(right, b);
    const int inexact = multiply ? mpfr_mul(result, left, right, MPFR_RNDN)
                                 : mpfr_add(result, left, right, MPFR_RNDN);
    if (inexact) {
        fprintf(stderr, "inexact MPFR intermediate for %08x and %08x\n", a, b);
        abort();
    }
    if (mpfr_nan_p(result)) {
        /* MPFR has no payload. Apply the x87 propagation rule explicitly. */
        ++nan_results;
        if (mpfr_nan_p(left)) return a | 0x00400000u;
        if (mpfr_nan_p(right)) return b | 0x00400000u;
        return 0xffc00000u;
    }
    ++conversions;
    const float value = mpfr_get_flt(result, MPFR_RNDN);
    uint32_t bits;
    memcpy(&bits, &value, sizeof(bits));
    return bits;
}

static int verify(const uint32_t *p, unsigned pairs, unsigned points)
{
    for (unsigned i = 0; i < pairs; ++i, p += 4) {
        for (int mul = 0; mul <= 1; ++mul) {
            const uint32_t actual = calculate(p[0], p[1], mul);
            if (actual != p[2 + mul]) {
                fprintf(stderr, "pair %u: %08x %c %08x expected=%08x mpfr=%08x\n",
                        i, p[0], mul ? '*' : '+', p[1], p[2 + mul], actual);
                return 1;
            }
        }
    }
    for (unsigned i = 0; i < points; ++i, p += 22) {
        for (unsigned c = 0; c < 3; ++c) {
            uint32_t sum = calculate(p[c], p[16], 1);
            for (unsigned k = 1; k < 3; ++k) {
                const uint32_t product = calculate(p[4 * k + c], p[16 + k], 1);
                sum = calculate(sum, product, 0);
            }
            sum = calculate(sum, p[12 + c], 0);
            if (sum != p[19 + c]) {
                fprintf(stderr, "point %u column %u: expected=%08x mpfr=%08x\n", i, c, p[19 + c], sum);
                return 1;
            }
        }
    }
    return 0;
}

int main(int argc, char **argv)
{
    if (argc != 2) return 2;
    FILE *file = fopen(argv[1], "rb");
    uint32_t *data = NULL;
    unsigned pairs, points;
    if (!file || read_vectors(file, &data, &pairs, &points)) {
        fprintf(stderr, "invalid binary32 reference file: %s\n", argv[1]);
        if (file) fclose(file);
        free(data);
        return 2;
    }
    fclose(file);
    mpfr_inits2(640, left, right, result, (mpfr_ptr)0);
    const int rc = verify(data, pairs, points);
    printf("MPFR %s, 640 bits: %u conversions, %u NaN results\n", mpfr_get_version(), conversions, nan_results);
    mpfr_clears(left, right, result, (mpfr_ptr)0);
    free(data);
    return rc;
}
