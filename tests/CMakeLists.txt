function(libx87_configure_test target)
    target_link_libraries(${target} PRIVATE libx87::x87)
    if (MSVC)
        target_compile_options(${target} PRIVATE /W4 /WX /fp:strict)
    else ()
        target_compile_options(${target} PRIVATE
            -Wall -Wextra -Wpedantic -Werror
            -Wconversion -Wshadow -Wdouble-promotion
            -ffp-contract=off -fno-fast-math
        )
    endif ()
endfunction()

add_executable(libx87_bench_arithmetic EXCLUDE_FROM_ALL bench_arithmetic.c)
libx87_configure_test(libx87_bench_arithmetic)

# Standalone arithmetic experiment using the GCC/Clang vector extensions.
if (CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    add_executable(libx87_bench_binary32 EXCLUDE_FROM_ALL bench_binary32.c)
    target_compile_features(libx87_bench_binary32 PRIVATE c_std_17)
    libx87_configure_test(libx87_bench_binary32)

    # Generate the reference file on the host with tests/binary32_reference.py.
    add_executable(libx87_test_binary32 EXCLUDE_FROM_ALL test_binary32.c)
    target_compile_features(libx87_test_binary32 PRIVATE c_std_17)
    libx87_configure_test(libx87_test_binary32)
endif ()

foreach (name ext80 transcendentals state cert)
    add_executable(libx87_test_${name} test_${name}.c)
    target_compile_features(libx87_test_${name} PRIVATE c_std_17)
    set_target_properties(libx87_test_${name} PROPERTIES C_EXTENSIONS OFF)
    libx87_configure_test(libx87_test_${name})
    add_test(NAME libx87_${name} COMMAND libx87_test_${name})
endforeach ()

# Verify public headers compile cleanly in strict C99 (without _Generic) and
# tolerate Windows rpcndr.h macros such as `#define small char`.
add_executable(libx87_test_c99_compat test_c99_compat.c)
set_target_properties(libx87_test_c99_compat PROPERTIES
    C_STANDARD 99
    C_STANDARD_REQUIRED ON
    C_EXTENSIONS OFF
)
libx87_configure_test(libx87_test_c99_compat)
add_test(NAME libx87_c99_compat COMMAND libx87_test_c99_compat)

# Optional C++ header compatibility check when a C++ compiler is available.
include(CheckLanguage)
check_language(CXX)
if (CMAKE_CXX_COMPILER)
    enable_language(CXX)
    add_executable(libx87_test_cpp_compat test_cpp_compat.cpp)
    set_target_properties(libx87_test_cpp_compat PROPERTIES
        CXX_STANDARD 11
        CXX_STANDARD_REQUIRED ON
        CXX_EXTENSIONS OFF
    )
    target_link_libraries(libx87_test_cpp_compat PRIVATE libx87::x87)
    if (MSVC)
        target_compile_options(libx87_test_cpp_compat PRIVATE /W4 /WX /fp:strict)
    else ()
        target_compile_options(libx87_test_cpp_compat PRIVATE
            -Wall -Wextra -Wpedantic -Werror
            -ffp-contract=off -fno-fast-math
        )
    endif ()
    add_test(NAME libx87_cpp_compat COMMAND libx87_test_cpp_compat)
endif ()

# Hardware x87 native path verification on 32-bit x86 targets.
include(CheckCSourceCompiles)
check_c_source_compiles("
#if !defined(_M_IX86) && !defined(__i386__)
#error not x86-32
#endif
int main(void) { return 0; }" LIBX87_TARGET_IS_X86_32)

if (LIBX87_TARGET_IS_X86_32)
    add_executable(libx87_test_native test_native.c)
    target_compile_features(libx87_test_native PRIVATE c_std_11)
    set_target_properties(libx87_test_native PROPERTIES C_EXTENSIONS OFF)
    libx87_configure_test(libx87_test_native)
    add_test(NAME libx87_native COMMAND libx87_test_native)
endif ()
