/* The test process owns FPCR/FPSR. Keep the arithmetic under test outside
 * the register accessors, including when using link-time optimization. */
#ifndef LIBX87_TEST_BINARY32_ARM64_H
#define LIBX87_TEST_BINARY32_ARM64_H

#include <inttypes.h>
#include <stdio.h>

static uint64_t read_fpcr(void)
{
    uint64_t value;
    __asm__ volatile("mrs %0, fpcr" : "=r"(value) : : "memory");
    return value;
}

static uint64_t read_fpsr(void)
{
    uint64_t value;
    __asm__ volatile("mrs %0, fpsr" : "=r"(value) : : "memory");
    return value;
}

static void write_fp_state(uint64_t control, uint64_t status)
{
    __asm__ volatile("msr fpcr, %0\n\tmsr fpsr, %1\n\tisb"
                     : : "r"(control), "r"(status) : "memory");
}

typedef int (*binary32_check_t)(const uint32_t *, unsigned, unsigned);

static int check_arm64(binary32_check_t check, const uint32_t *data, unsigned pairs, unsigned points)
{
    /* Each call must run again even when all input bits are identical. */
    binary32_check_t volatile run = check;
    const uint64_t control = read_fpcr(), status = read_fpsr();
    const uint64_t mode_mask = UINT64_C(15) << 22;
    unsigned failures = 0;
    for (unsigned i = 0; i < 32; ++i) {
        /* RMode[23:22], FZ[24], DN[25]. Seed IOC, OFC and IXC on pass two. */
        const uint64_t mode = (control & ~mode_mask) | ((uint64_t)(i & 15u) << 22);
        const uint64_t flags = i < 16 ? 0 : 0x15u;
        write_fp_state(mode, flags);
        const uint64_t before = read_fpcr(), initial = read_fpsr();
        const int result = run(data, pairs, points);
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

#endif /* LIBX87_TEST_BINARY32_ARM64_H */
