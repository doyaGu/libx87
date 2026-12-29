# libx87 (C)

Self-contained, zero-dependency pure-C IEEE-754 80-bit extended-precision
arithmetic and Intel x87 transcendental engine, plus certified hardware
binary64/double-double fast paths.

Values use an explicit 64-bit significand and 16-bit sign/exponent
(`x87_float80_t`), completely independent of host `long double`. Serialize with
`x87_to_bytes`/`x87_from_bytes` for the 10-byte little-endian x87 memory format;
struct tail padding is never serialized.

> The `c` branch is a standalone, MIT-licensed C implementation. The arithmetic
> was developed independently. The transcendental functions follow the operation
> order and use polynomial coefficients documented in the Bochs FPU sources by
> Stanislav Shwartsman. See `src/trans.c` for details.
> The original C++11 wrapper over Bochs SoftFloat3e lives on `main`.

## Features

- **Exact 80-bit IEEE-754 extended arithmetic**: all 3 x87 precision controls
  (24-, 53-, and 64-bit significands) and all 4 rounding modes (nearest-even,
  down, up, toward zero), including subnormals, pseudo-denormals, signed zeros,
  infinities, QNaN/SNaN payload propagation, IEEE-754 tininess-after-rounding,
  and x87 unsupported encodings.
- **Intel x87 transcendentals (bit for bit as Intel processors)**: `fsin`, `fcos`,
  `fptan` (with Intel Pentium 66-bit $\pi/2$ range reduction and $|x| \ge 2^{63}$
  C2 out-of-range reporting), `fpatan` (`atan2`), `f2xm1`, `fyl2x`, `frndint`,
  `fscale`, `exp`, MSVC CRT `asin`/`acos`, and rounding-aware constants
  (`ln2`, `log2e`, `pi`, `l2t`, `lg2`).
- **Two layered C APIs** in `<libx87/x87.h>` (library builds as C11/C17; public
  headers compile cleanly under strict C99/C11/C17 and C++11+):
  - **Stateless fast-value API (`x87_ctx_t`)**: passed by value with zero side
    effects. Inline arithmetic handles normal and zero operands at 24, 53
    and 64 bits with nearest-even rounding. Binary32 and binary64 stores
    support all four rounding modes. C11/C17 also provides `_Generic`
    register helpers (`x87_load`, `x87_store`, `x87_load3`).
  - **Stateful context API (`x87_state_t`)**: owns precision, rounding,
    accumulated 6-bit IEEE-754/x87 exception flags (`INVALID`, `DENORMAL`,
    `DIVBYZERO`, `OVERFLOW`, `UNDERFLOW`, `INEXACT`), quiet vs. signaling
    comparisons, and optional 32-bit x86 hardware x87 execution. When native
    execution is enabled, instructions executed in hardware update the hardware
    status word only. `x87_state_get_exceptions` reports software exceptions,
    including those from operations that fall back to software. Use
    `x87_state_init` for complete software exception tracking.
- **Certified hardware fast paths** in `<libx87/cert.h>`: rigorous
  double-double error bounds (scalar + ARM64 NEON + x86-64 SSE2/FMA) that
  accept a hardware binary64/binary32 result only when the entire error interval
  lies strictly clear of rounding midpoints, guaranteeing 0-ULP identity with
  the 80-bit engine.
- **Single-rounding binary32 helpers**: `x87_add_float` and `x87_multiply_float`.

## Quick Start

### Stateless API (C11/C17)

```c
#include <libx87/x87.h>

x87_ctx_t ctx = x87_ctx_default(); /* 64-bit precision, nearest-even */
x87_float80_t q = x87_div(ctx, x87_load(1), x87_load(3));
double result;
x87_store(ctx, &result, q);
```

### Stateful API (with Exception Flags)

```c
#include <libx87/x87.h>

x87_state_t st;
x87_state_init(&st, X87_PREC_64, X87_ROUND_NEAREST);
x87_float80_t q = x87_state_div(&st, x87_state_load_i32(&st, 1),
                                     x87_state_load_i32(&st, 3));
double result = x87_state_store_f64(&st, q);
unsigned exc = x87_state_get_exceptions(&st); /* X87_EXC_INEXACT */
```

## Build, Test & Install

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DLIBX87_BUILD_TESTS=ON
cmake --build build --parallel
ctest --test-dir build --output-on-failure
cmake --install build --prefix /your/prefix
```

### CMake Options

| Option | Default | Description |
|---|---|---|
| `LIBX87_BUILD_TESTS` | `ON` (top-level) / `OFF` (subproject) | Build and register the CTest unit and compatibility suites |
| `LIBX87_BUILD_BINARY32_TESTS` | `OFF` | Add the experimental binary32 tests to the test build (GCC or Clang and Python 3) |
| `LIBX87_INSTALL` | `ON` (top-level) / `OFF` (subproject) | Generate `cmake --install`, CMake config package, and `libx87.pc` rules |
| `LIBX87_ENABLE_LTO` | `ON` | Enable Release IPO/LTO on Apple (`ld64`) and MSVC toolchains |

Consume via `add_subdirectory`, `FetchContent` (`GIT_TAG c`),
`find_package(libx87 CONFIG REQUIRED)`, or `pkg-config libx87`, and link against
`libx87::x87`.

Keep `FE_TONEAREST` and gradual underflow throughout certified calculations.
On x86 and Arm, `x87_cert_round_nearest()` rejects modes that flush subnormal
inputs or results to zero. The software engine needs no control mode changes.
If a store or vector operation returns `false`, recompute the expression with
the software engine. Unsafe intermediate products and quotients propagate
a rejected error bound, including when later operations would rescale them.

When using `<libx87/cert.h>`, compile the consumer translation unit with unfused
IEEE-754 arithmetic (`-ffp-contract=off -fno-fast-math` on GCC/Clang,
`/fp:strict` on MSVC; avoid `-frounding-math` on LLVM).

### Binary32 arithmetic and point transforms

The prototype lives entirely under `tests/`. Each multiplication and addition
rounds to binary32 with ties to even, including intermediate point coordinates.
The test driver changes and restores the floating-point environment. The
arithmetic itself must preserve the caller's control and status bits.

```sh
cmake -S . -B build-binary32 -DCMAKE_BUILD_TYPE=Release -DLIBX87_BUILD_TESTS=ON -DLIBX87_BUILD_BINARY32_TESTS=ON
cmake --build build-binary32 --config Release --parallel
ctest --test-dir build-binary32 -C Release --output-on-failure
```

Python generates the reference vectors using integer arithmetic. CTest checks
the results under 32 MXCSR states on x86-64 or 32 FPCR/FPSR states on AArch64.
Separate tests sweep rounding boundaries and compare against the x87 software
engine. The macOS workflow also checks the vectors with 640-bit MPFR. MPFR
does not preserve NaN payloads, so the verifier checks those bits separately
using the x87 propagation rule.

## Accuracy & Performance

The measurements below are from `a51fd82`, before the switch to integer
estimates for square roots and reciprocals. The current software paths avoid
changing the host floating-point exception flags during those estimates.

- **Accuracy**: Differentially verified against Bochs SoftFloat3e (`main`
  branch) with **0 bit/flag failures** across all 12 `(PC × RC)` combinations
  and all 4 host `fesetround()` modes for core arithmetic, conversions, and
  6-bit exception flags. The transcendentals (`fsin`, `fcos`, `fptan`,
  `fpatan`, `f2xm1`, `fyl2x`) follow the steps and intermediate roundings of
  Intel processors, as documented by the Bochs emulator, and give **the same
  bits and exception flags** as the instructions of an Intel Core i7-14700KF
  (64 million arguments an instruction, all 4 rounding modes). AMD processors
  differ from Intel in the last bit of some results.
- **Performance** (Apple Silicon arm64, AppleClang 21, `-O3 -flto=thin
  -ffp-contract=off -fno-fast-math`, median ns/op across 1024-element arrays):

| Operation | `main` (C++ SoftFloat3e) | `c` (Pure C) | Speedup |
|---|---:|---:|---:|
| `add` / `mul` / `div` (64-bit RN) | 3.27 / 1.76 / 4.00 ns | **2.76 / 1.48 / 3.68 ns** | **1.09–1.19×** |
| `sqrt` (64-bit RN) | 10.45 ns | **5.45 ns** | **1.92×** |
| `add` / `mul` / `div` (53-bit RN) | 4.08 / 5.96 / 6.58 ns | **3.93 / 2.72 / 4.36 ns** | **1.04–2.19×** |

The transcendentals since they follow the processor's steps (Apple M6, same
options): `sin` / `cos` / `tan` 48 / 49 / 79 ns, `atan2` / `fyl2x` 55 / 45 ns,
`f2xm1` / `exp` 43 / 70 ns, `asin` / `acos` 86 / 87 ns.

## License

MIT — see [LICENSE](LICENSE).
