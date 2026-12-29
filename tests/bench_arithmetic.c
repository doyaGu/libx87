/* Dependent multiply/add latency and independent register operations. */
#include <libx87/x87.h>

#include <inttypes.h>
#include <stdio.h>
#include <time.h>

static void measure(x87_prec_t precision)
{
    enum { count = 4096, batches = 1024 };
    static x87_float80_t a[count], b[count], result[count];
    const char *names[] = { "add", "sub", "mul", "div", "sqrt" };
    const x87_ctx_t ctx = x87_ctx_make(precision, X87_ROUND_NEAREST);
    const double ns = 1e9 / CLOCKS_PER_SEC / (count * batches);
    const x87_float80_t scale = x87_from_f32(0.753124f), offset = x87_from_f32(0.00789f);
    x87_float80_t value = scale;
    clock_t start = clock();
    for (unsigned i = 0; i < count * batches; ++i)
        value = x87_add(ctx, offset, x87_mul(ctx, scale, value));
    printf("%u,mul_add,%.3f,%04x:%016" PRIx64 "\n", (unsigned)precision,
           (double)(clock() - start) * ns / 2, (unsigned)value.se, value.sig);

    uint32_t seed = 37;
    for (unsigned i = 0; i < count; ++i) {
        seed = seed * 1664525u + 1013904223u;
        a[i] = x87_from_f32((float)((seed >> 8) + 1u) / 16777216.0f);
        seed = seed * 1664525u + 1013904223u;
        b[i] = x87_from_f32((float)((seed >> 8) + 1u) / 16777216.0f);
    }
    for (unsigned op = 0; op < sizeof(names) / sizeof(names[0]); ++op) {
        uint64_t hash = 0;
        start = clock();
        for (unsigned batch = 0; batch < batches; ++batch) {
            switch (op) {
            case 0:
                for (unsigned i = 0; i < count; ++i)
                    result[i] = x87_add(ctx, a[(i + batch) % count], b[i]);
                break;
            case 1:
                for (unsigned i = 0; i < count; ++i)
                    result[i] = x87_sub(ctx, a[(i + batch) % count], b[i]);
                break;
            case 2:
                for (unsigned i = 0; i < count; ++i)
                    result[i] = x87_mul(ctx, a[(i + batch) % count], b[i]);
                break;
            case 3:
                for (unsigned i = 0; i < count; ++i)
                    result[i] = x87_div(ctx, a[(i + batch) % count], b[i]);
                break;
            default:
                for (unsigned i = 0; i < count; ++i)
                    result[i] = x87_sqrt(ctx, a[(i + batch) % count]);
                break;
            }
            const x87_float80_t sample = result[hash % count];
            hash = hash * 37 + sample.sig + sample.se;
        }
        printf("%u,%s,%.3f,%016" PRIx64 "\n", (unsigned)precision, names[op],
               (double)(clock() - start) * ns, hash);
    }
}

int main(void)
{
    puts("precision,operation,ns_per_op,checksum");
    measure(X87_PREC_24);
    measure(X87_PREC_53);
    measure(X87_PREC_64);
    return 0;
}
