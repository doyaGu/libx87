/* Standalone prototype verification. Generate the input with binary32_reference.py.
 * Expected values never pass through a host floating-point conversion. */
#include "binary32.h"
#include "binary32_vectors.h"
#if defined(__aarch64__)
#include "binary32_arm64.h"
#endif

#include <fenv.h>
#include <stdio.h>
#include <stdlib.h>

static int check_pairs(const uint32_t *p, unsigned count)
{
    unsigned packed = 0;
    for (unsigned i = 0; i < count; i += 2, p += 8) {
        const word2 a = {expand32(p[0]), expand32(p[4])};
        const word2 b = {expand32(p[1]), expand32(p[5])};
        for (unsigned mul = 0; mul < 2; ++mul) {
            const word2 hybrid = binary32(a, b, mul != 0, false);
            const word2 integer = binary32(a, b, mul != 0, true);
            for (unsigned k = 0; k < 2; ++k) {
                const uint32_t *q = p + 4 * k;
                const uint32_t ref = q[2 + mul];
                const uint32_t h = pack32(hybrid[k]), n = pack32(integer[k]);
                if (ref != h || ref != n) {
                    fprintf(stderr, "pair %u: %08x %c %08x expected=%08x hybrid=%08x integer=%08x\n",
                            i + k, q[0], mul ? '*' : '+', q[1], ref, h, n);
                    return 1;
                }
            }
        }
        const uint32_t values[2][2] = {{p[0], p[4]}, {p[1], p[5]}};
        uint64_t product;
        if (multiply_pair(values, &product)) {
            if ((uint32_t)product != p[3] || (uint32_t)(product >> 32) != p[7]) {
                fprintf(stderr, "packed multiplication failed at pair %u\n", i);
                return 1;
            }
            ++packed;
        }
    }
    if (!packed || packed == count / 2) {
        fprintf(stderr, "incomplete packed multiplication coverage\n");
        return 1;
    }
    return 0;
}

static int check_points(const uint32_t *p, unsigned count)
{
    for (unsigned i = 0; i < count; ++i, p += 22) {
        uint32_t out[4] = {0, 0, 0, 0x12345678u};
        uint32_t v[3] = {p[16], p[17], p[18]};
        transform_point(out, p, v);
        transform_point(v, p, v);
        uint32_t full[3];
        transform_full(full, p, p + 16);
        for (unsigned c = 0; c < 3; ++c) {
            const uint32_t ref = p[19 + c];
            if (v[c] != ref || out[c] != ref || full[c] != ref) {
                fprintf(stderr, "point %u column %u: expected=%08x out=%08x in-place=%08x full=%08x\n",
                        i, c, ref, out[c], v[c], full[c]);
                return 1;
            }
        }
        if (out[3] != 0x12345678u) {
            fprintf(stderr, "point %u: store past Z\n", i);
            return 1;
        }
    }
    return 0;
}

static int check_vectors(const uint32_t *data, unsigned pairs, unsigned points)
{
    return check_pairs(data, pairs) || check_points(data + 4 * pairs, points);
}

int main(int argc, char **argv)
{
    if (argc != 2) {
        fprintf(stderr, "usage: %s vectors.bin\n", argv[0]);
        return 2;
    }
    FILE *file;
#if defined(_MSC_VER)
    if (fopen_s(&file, argv[1], "rb")) file = NULL;
#else
    file = fopen(argv[1], "rb");
#endif
    uint32_t *data = NULL;
    unsigned pairs, points;
    if (!file || read_vectors(file, &data, &pairs, &points)) {
        fprintf(stderr, "invalid binary32 reference file: %s\n", argv[1]);
        if (file) fclose(file);
        free(data);
        return 2;
    }
    fclose(file);
    /* The verifier owns this process. Save and restore its environment,
     * keeping all flag checks outside the prototype under test. */
    fenv_t saved;
    if (feholdexcept(&saved)) {
        fprintf(stderr, "cannot save floating-point environment\n");
        free(data);
        return 2;
    }
#if defined(__aarch64__)
    const int result = check_arm64(check_vectors, data, pairs, points);
#else
    const int result = check_vectors(data, pairs, points);
#endif
    const int flags = fetestexcept(FE_ALL_EXCEPT);
    if (fesetenv(&saved) || flags) {
        fprintf(stderr, "floating-point environment failure: flags=%x\n", (unsigned)flags);
        free(data);
        return 1;
    }
    if (!result) printf("verified %u pairs and %u points\n", pairs, points);
    free(data);
    return result;
}
