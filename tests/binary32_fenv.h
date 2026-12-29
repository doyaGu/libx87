/* Only the test driver changes the host floating-point environment. */
#ifndef LIBX87_TEST_BINARY32_FENV_H
#define LIBX87_TEST_BINARY32_FENV_H

#include <inttypes.h>
#include <stdio.h>

/* Call through a volatile pointer so LTO cannot reuse a previous result
 * when the input bits are identical but the host rounding mode changes. */
typedef int (*binary32_check_t)(const uint32_t *, unsigned, unsigned);

#if defined(__aarch64__)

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

static int check_modes(binary32_check_t volatile run, const uint32_t *data, unsigned pairs, unsigned points)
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

#elif defined(__x86_64__) || defined(_M_X64)

#include <xmmintrin.h>

static int check_modes(binary32_check_t volatile run, const uint32_t *data, unsigned pairs, unsigned points)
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
        const int result = run(data, pairs, points);
        const unsigned after = _mm_getcsr();
        _mm_setcsr(saved);
        if (before != expected || result || after != expected) {
            fprintf(stderr, "mode %u: MXCSR expected=%x before=%x after=%x result=%d\n",
                    i, expected, before, after, result);
            ++failures;
        }
    }
    printf("x86-64 MXCSR: 32 states, %u failures\n", failures);
    return failures != 0;
}

#else

static int check_modes(binary32_check_t run, const uint32_t *data, unsigned pairs, unsigned points)
{
    return run(data, pairs, points);
}

#endif

#endif /* LIBX87_TEST_BINARY32_FENV_H */
