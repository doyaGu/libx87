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

option(LIBX87_BUILD_BINARY32_TESTS "Verify the experimental binary32 arithmetic and point transforms" OFF)
if (LIBX87_BUILD_BINARY32_TESTS)
    if (NOT CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
        message(FATAL_ERROR "The binary32 tests require GCC or Clang vector extensions")
    endif ()
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    set(vectors "${CMAKE_CURRENT_BINARY_DIR}/binary32.bin")
    add_custom_command(OUTPUT "${vectors}"
        COMMAND Python3::Interpreter "${CMAKE_CURRENT_SOURCE_DIR}/binary32_reference.py" "${vectors}"
        DEPENDS binary32_reference.py
        VERBATIM
    )
    add_executable(libx87_test_binary32 test_binary32.c "${vectors}")
    add_executable(libx87_test_binary32_sweep test_binary32_sweep.c)
    add_executable(libx87_bench_binary32 bench_binary32.c)
    foreach (target libx87_test_binary32 libx87_test_binary32_sweep libx87_bench_binary32)
        target_compile_features(${target} PRIVATE c_std_17)
        set_target_properties(${target} PROPERTIES C_EXTENSIONS OFF)
        libx87_configure_test(${target})
    endforeach ()
    add_test(NAME libx87_binary32 COMMAND libx87_test_binary32 "${vectors}")
    add_test(NAME libx87_binary32_sweep COMMAND libx87_test_binary32_sweep)
    # Without --bench, compare every result against the existing software engine.
    add_test(NAME libx87_binary32_x87 COMMAND libx87_bench_binary32)
endif ()

foreach (name ext80 float transcendentals state cert)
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
