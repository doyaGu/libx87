/* test_transcendentals.c -- Verification of Intel x87 transcendentals
 * (fsin, fcos, fptan, fpatan, f2xm1, fyl2x, exp, MSVC CRT asin/acos, constants).
 */
#include <libx87/x87.h>

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static bool eq80(x87_float80_t a, x87_float80_t b)
{
    return a.se == b.se && a.sig == b.sig;
}

static bool same_f64(double a, double b)
{
    if (isnan(a) && isnan(b)) return true;
    uint64_t ba, bb;
    memcpy(&ba, &a, sizeof(ba));
    memcpy(&bb, &b, sizeof(bb));
    return ba == bb;
}

static uint64_t rng_state = UINT64_C(0x5a17cafe12345678);
static double rng_unit(void)
{
    uint64_t x = rng_state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    rng_state = x;
    return ((double)((x * UINT64_C(2685821657736338717)) >> 11) * (1.0 / 9007199254740992.0)) * 2.0 - 1.0;
}

static int check_msvc_crt_asin_acos(void)
{
    /* Exact reference bit patterns from msvcrt.dll _CIasin/_CIacos (also in libx87 main). */
    struct unit_case {
        double x;
        uint16_t asin_se[2];
        uint64_t asin_sig[2];
        uint16_t acos_se[2];
        uint64_t acos_sig[2];
    };
    static const struct unit_case cases[] = {
        { 0.5,   {0x3ffeu, 0x3ffeu}, {UINT64_C(0x860a91c16b9b3000), UINT64_C(0x860a91c16b9b2df2)},
                 {0x3fffu, 0x3fffu}, {UINT64_C(0x860a91c16b9b3000), UINT64_C(0x860a91c16b9b2b3c)} },
        { -0.25, {0xbffdu, 0xbffdu}, {UINT64_C(0x815f4e705c3e6800), UINT64_C(0x815f4e705c3e67b9)},
                 {0x3fffu, 0x3fffu}, {UINT64_C(0xe967ae3e38786000), UINT64_C(0xe967ae3e38785c23)} },
        { 0.75,  {0x3ffeu, 0x3ffeu}, {UINT64_C(0xd91a98ae3406e000), UINT64_C(0xd91a98ae3406de8e)},
                 {0x3ffeu, 0x3ffeu}, {UINT64_C(0xb9051c960ecaa800), UINT64_C(0xb9051c960ecaa5db)} },
        { 1.0,   {0x3fffu, 0x3fffu}, {UINT64_C(0xc90fdaa22168c000), UINT64_C(0xc90fdaa22168c235)},
                 {0x0000u, 0x0000u}, {0u, 0u} },
        { -1.0,  {0xbfffu, 0xbfffu}, {UINT64_C(0xc90fdaa22168c000), UINT64_C(0xc90fdaa22168c235)},
                 {0x4000u, 0x4000u}, {UINT64_C(0xc90fdaa22168c000), UINT64_C(0xc90fdaa22168c235)} },
    };

    const x87_ctx_t ctxs[2] = {
        x87_ctx_make(X87_PREC_64, X87_ROUND_NEAREST),
        x87_ctx_make(X87_PREC_53, X87_ROUND_NEAREST)
    };
    int failures = 0;
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        const x87_float80_t x = x87_from_f64(cases[i].x);
        for (int p = 0; p < 2; ++p) {
            const x87_float80_t as = x87_asin(ctxs[p], x);
            const x87_float80_t ac = x87_acos(ctxs[p], x);
            failures += !eq80(as, x87_from_bits(cases[i].asin_se[p], cases[i].asin_sig[p]));
            failures += !eq80(ac, x87_from_bits(cases[i].acos_se[p], cases[i].acos_sig[p]));
        }
    }
    const x87_float80_t dnan = x87_from_bits(0xffffu, UINT64_C(0xc000000000000000));
    failures += !eq80(x87_asin(ctxs[0], x87_from_i32(2)), dnan);
    failures += !eq80(x87_acos(ctxs[0], x87_from_i32(-2)), dnan);
    return failures;
}

/* Results and exception flags of an Intel Core i7-14700KF's own instructions. */
static int check_hardware_results(void)
{
    enum op { T_SIN, T_COS, T_TAN, T_ATAN2, T_FYL2X, T_F2XM1 };
    static const x87_round_t modes[4] = {X87_ROUND_NEAREST, X87_ROUND_DOWN,
                                         X87_ROUND_UP, X87_ROUND_TO_ZERO};
    /* operation, index of the rounding mode, flags, ST(0), ST(1), result */
    static const struct {
        enum op op;
        int mode;
        unsigned flags;
        x87_float80_t a, b, result;
    } cases[] = {
        {T_SIN, 0, 0x20u, {UINT64_C(0x98e430bb1511f2d2), 0xc004u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x800776e99e166848), 0xbffeu}},
        {T_SIN, 0, 0x20u, {UINT64_C(0xa5430e1349d55000), 0xc002u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xc92e6ac93fe6a414), 0x3ffeu}},
        {T_SIN, 0, 0x20u, {UINT64_C(0xc4325f892f78d800), 0x3ff3u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xc4325f3c5c30c6df), 0x3ff3u}},
        {T_SIN, 0, 0x20u, {UINT64_C(0xb1199e0e00000000), 0xbfffu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xfb87020ea65803d0), 0xbffeu}},
        {T_SIN, 0, 0x20u, {UINT64_C(0xb1dcc5b000000000), 0x4002u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xfe2235f0357ba424), 0xbffeu}},
        {T_SIN, 0, 0x20u, {UINT64_C(0xdbec7b60bf131a0d), 0x4011u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x8a5a000000000000), 0x3fd0u}},
        {T_SIN, 1, 0x20u, {UINT64_C(0xa95ef50000000000), 0x4003u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xbb22a9a0b3a659ca), 0x3ffeu}},
        {T_SIN, 1, 0x20u, {UINT64_C(0xd1a474dbcedce3b8), 0x3ffeu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xbafbdd283ef411e4), 0x3ffeu}},
        {T_SIN, 2, 0x20u, {UINT64_C(0x9d054400db800000), 0xc00au}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xcf7d837f26b37a0c), 0x3ffeu}},
        {T_SIN, 2, 0x20u, {UINT64_C(0x9bcdcb0000000000), 0xbff3u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x9bcdcad986bda09a), 0xbff3u}},
        {T_SIN, 3, 0x20u, {UINT64_C(0xd11661e22f4672a2), 0xbfecu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xd11661e22dd2820f), 0xbfecu}},
        {T_SIN, 3, 0x20u, {UINT64_C(0xbcd0e60000000000), 0x3ffdu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xb890b0f996a29719), 0x3ffdu}},
        {T_COS, 0, 0x20u, {UINT64_C(0xbecda50000000000), 0x4002u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xcd2889ea7879d6c0), 0x3ffeu}},
        {T_COS, 0, 0x20u, {UINT64_C(0xa203880000000000), 0x4000u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xd1cfadee8cf174b8), 0xbffeu}},
        {T_COS, 0, 0x20u, {UINT64_C(0xe4bf70a78c000000), 0xc002u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xa2b560588dc3c049), 0xbffcu}},
        {T_COS, 0, 0x20u, {UINT64_C(0xaaa3df30d1cc9800), 0xbfffu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xf116f346a3c059aa), 0x3ffcu}},
        {T_COS, 0, 0x20u, {UINT64_C(0xf6e0000000000000), 0xbfeeu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xffffffff88f65e00), 0x3ffeu}},
        {T_COS, 0, 0x20u, {UINT64_C(0xfb1396e811bd3000), 0xbffdu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xe1d4b936b68ac089), 0x3ffeu}},
        {T_COS, 1, 0x20u, {UINT64_C(0xc8e2152161690800), 0x3ffeu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xb5254dd5b2ce0c63), 0x3ffeu}},
        {T_COS, 1, 0x20u, {UINT64_C(0xef38834a03089000), 0xc001u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xbd1e5238566c778b), 0x3ffdu}},
        {T_COS, 2, 0x20u, {UINT64_C(0xd0ad4a0ad90b8800), 0x4001u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xf8c9204f9bd88750), 0x3ffeu}},
        {T_COS, 2, 0x20u, {UINT64_C(0x8777680000000000), 0x4000u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x84e79a93b9425057), 0xbffeu}},
        {T_COS, 3, 0x20u, {UINT64_C(0xef5fd4a780bf0000), 0xbffeu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x980187e94823322d), 0x3ffeu}},
        {T_COS, 3, 0x20u, {UINT64_C(0xca80310000000000), 0xc000u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xffef706a5e901eb3), 0xbffeu}},
        {T_TAN, 0, 0x20u, {UINT64_C(0xc7df3d227a359fef), 0xbffeu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xfda1957617401199), 0xbffeu}},
        {T_TAN, 0, 0x20u, {UINT64_C(0xd9107a0000000000), 0x3ffbu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xd9e17e327053572e), 0x3ffbu}},
        {T_TAN, 0, 0x20u, {UINT64_C(0x885f071153fa7000), 0x3fffu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xe7539f82c09fe485), 0x3fffu}},
        {T_TAN, 0, 0x20u, {UINT64_C(0xa3fbcbcaab9473c1), 0x4000u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xa77c30d934b7adb0), 0xbffeu}},
        {T_TAN, 0, 0x20u, {UINT64_C(0x985e03aedd51632a), 0x4007u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xfcc0000000000000), 0xbfc8u}},
        {T_TAN, 0, 0x20u, {UINT64_C(0xe17874733c73c800), 0xbffdu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xf145bda41a1584ff), 0xbffdu}},
        {T_TAN, 1, 0x20u, {UINT64_C(0xfab7258374047000), 0x4002u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x9cbf59745d5041e5), 0xbffau}},
        {T_TAN, 1, 0x20u, {UINT64_C(0xf82f91e0213d4fb7), 0x4006u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x8740000000000000), 0xbfc8u}},
        {T_TAN, 2, 0x20u, {UINT64_C(0xa7bb500000000000), 0xbfffu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xf033d687320e5846), 0xc000u}},
        {T_TAN, 2, 0x20u, {UINT64_C(0x826234e399870000), 0x3ffeu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x8ef6dfe08b9991ca), 0x3ffeu}},
        {T_TAN, 3, 0x20u, {UINT64_C(0x8e80000000000000), 0xc002u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x92136c1e59b0045a), 0x3ffeu}},
        {T_TAN, 3, 0x20u, {UINT64_C(0xc42bc1fcc98e7800), 0xbfe8u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xc42bc1fcc990de5c), 0xbfe8u}},
        {T_ATAN2, 0, 0x20u, {UINT64_C(0xd976fb0000000000), 0x3ffeu}, {UINT64_C(0xa6c25db99dfd2800), 0xbff6u}, {UINT64_C(0xc44f0ac57fcac68f), 0xbff6u}},
        {T_ATAN2, 0, 0x20u, {UINT64_C(0x86bc2e2a70000000), 0xc001u}, {UINT64_C(0xae00000000000000), 0xc003u}, {UINT64_C(0xe189bd3950e1394c), 0xbfffu}},
        {T_ATAN2, 0, 0x20u, {UINT64_C(0x93c48b0000000000), 0x3ffdu}, {UINT64_C(0xdd597d7a5a4c273c), 0x4006u}, {UINT64_C(0xc8e521116c30b54d), 0x3fffu}},
        {T_ATAN2, 0, 0x20u, {UINT64_C(0x94e0000000000000), 0xbffcu}, {UINT64_C(0x872c001959ca9800), 0x4003u}, {UINT64_C(0xca29cc99a639a0f2), 0x3fffu}},
        {T_ATAN2, 0, 0x20u, {UINT64_C(0xafc10407d462c000), 0x3ffcu}, {UINT64_C(0xb0e937222f6d4cd0), 0xc003u}, {UINT64_C(0xc811888ecf9bfa03), 0xbfffu}},
        {T_ATAN2, 0, 0x20u, {UINT64_C(0xcd9626ebd87497c4), 0xc002u}, {UINT64_C(0xfdf8610000000000), 0x4002u}, {UINT64_C(0x9015423cb3182dda), 0x4000u}},
        {T_ATAN2, 1, 0x20u, {UINT64_C(0xeefbe6c56f000000), 0x4001u}, {UINT64_C(0xd684aa0000000000), 0x4000u}, {UINT64_C(0xd7fedd46643e0083), 0x3ffdu}},
        {T_ATAN2, 1, 0x20u, {UINT64_C(0xd459070000000000), 0xc001u}, {UINT64_C(0x826f4df25aa00000), 0xc003u}, {UINT64_C(0xfa898aff6a2b4138), 0xbfffu}},
        {T_ATAN2, 2, 0x20u, {UINT64_C(0x8b9fad876ac788e4), 0x3ffeu}, {UINT64_C(0xc2b354f8cb2cab13), 0x3ff2u}, {UINT64_C(0xb27dd97af2aaf7e4), 0x3ff3u}},
        {T_ATAN2, 2, 0x20u, {UINT64_C(0xf6c4cee101ed96b2), 0x3ffbu}, {UINT64_C(0xbb82f70d00000000), 0x4000u}, {UINT64_C(0xc3cd027a326ff21e), 0x3fffu}},
        {T_ATAN2, 3, 0x20u, {UINT64_C(0xa0538d5463000000), 0x4005u}, {UINT64_C(0x8459c4e84bb05a38), 0x4002u}, {UINT64_C(0xd295ac69511a477c), 0x3ffbu}},
        {T_ATAN2, 3, 0x20u, {UINT64_C(0xd498c43908735800), 0x3ffeu}, {UINT64_C(0xcc80000000000000), 0xc010u}, {UINT64_C(0xc90fb95dc91ebde0), 0xbfffu}},
        {T_FYL2X, 0, 0x20u, {UINT64_C(0xd960000000000000), 0x3fffu}, {UINT64_C(0xc38df3cd10c7ad12), 0x400au}, {UINT64_C(0x956971f06736438a), 0x400au}},
        {T_FYL2X, 0, 0x20u, {UINT64_C(0xecbff06000000000), 0x3ff8u}, {UINT64_C(0xc8629a2cc6960290), 0x4002u}, {UINT64_C(0x991d239bffb08acd), 0xc005u}},
        {T_FYL2X, 0, 0x20u, {UINT64_C(0xf6b6830000000000), 0x4002u}, {UINT64_C(0xec78bae800000000), 0x4002u}, {UINT64_C(0xe951eb8ba95c9e19), 0x4004u}},
        {T_FYL2X, 0, 0x20u, {UINT64_C(0xffffffffffff2efe), 0x3ffeu}, {UINT64_C(0x9792eb4a4723e800), 0xbffdu}, {UINT64_C(0xb288c42711e02aa9), 0x3fcdu}},
        {T_FYL2X, 0, 0x20u, {UINT64_C(0xe8c7bc0000000000), 0x4011u}, {UINT64_C(0xa3164a0000000000), 0x3fffu}, {UINT64_C(0xc04486158e3a8cad), 0x4003u}},
        {T_FYL2X, 0, 0x20u, {UINT64_C(0xffff85900b76a18f), 0x3ffeu}, {UINT64_C(0xd302c73d60bf3431), 0xc002u}, {UINT64_C(0x919908c7cee2f0dc), 0x3ff2u}},
        {T_FYL2X, 1, 0x20u, {UINT64_C(0xc5d353a000000000), 0x4001u}, {UINT64_C(0xdbd4c04e44ff4a85), 0xc003u}, {UINT64_C(0x906f03e163359bca), 0xc005u}},
        {T_FYL2X, 1, 0x20u, {UINT64_C(0xc03f991915df7489), 0x4005u}, {UINT64_C(0xf0d980f038dd252f), 0xbffcu}, {UINT64_C(0xc64debe64dcaee89), 0xbfffu}},
        {T_FYL2X, 2, 0x20u, {UINT64_C(0xfffffffffffffff2), 0x3ffeu}, {UINT64_C(0xd9e942754761ad6a), 0xc003u}, {UINT64_C(0x898a7d2597b86cf3), 0x3fc8u}},
        {T_FYL2X, 2, 0x20u, {UINT64_C(0x8cd1833ac3bed800), 0x3ffdu}, {UINT64_C(0xa525e90000000000), 0xbff4u}, {UINT64_C(0x99c73e089b12914b), 0x3ff5u}},
        {T_FYL2X, 3, 0x20u, {UINT64_C(0xe35982ce547d7308), 0x3febu}, {UINT64_C(0xda86f97189cd5808), 0x3ffcu}, {UINT64_C(0x82eb7d7c0df96dfd), 0xc001u}},
        {T_FYL2X, 3, 0x20u, {UINT64_C(0xdec5480000000000), 0x4000u}, {UINT64_C(0xa7329bab62bf7995), 0xc00fu}, {UINT64_C(0x966dd51a39110852), 0xc010u}},
        {T_F2XM1, 0, 0x20u, {UINT64_C(0xe0c8cb0000000000), 0xbffcu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x9088b291f8225d27), 0xbffcu}},
        {T_F2XM1, 0, 0x20u, {UINT64_C(0x928af00000000000), 0x3ffau}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xcdb0f60e2aae1363), 0x3ff9u}},
        {T_F2XM1, 0, 0x20u, {UINT64_C(0xde21e1f09dbeb000), 0xbffdu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x84f9b29ebc8ea512), 0xbffdu}},
        {T_F2XM1, 0, 0x20u, {UINT64_C(0xff2ef38cea62d6ff), 0x3ffdu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xd346fddd0c38119f), 0x3ffdu}},
        {T_F2XM1, 0, 0x20u, {UINT64_C(0x94c693e11c42a000), 0xbff5u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xce2a71607a1e9f45), 0xbff4u}},
        {T_F2XM1, 0, 0x20u, {UINT64_C(0xb3497344b6d46800), 0x3ff0u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xf88c51b0f1275808), 0x3fefu}},
        {T_F2XM1, 1, 0x20u, {UINT64_C(0xc12f88aa7a00c620), 0x3ffcu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x8f0e4c4491f6b524), 0x3ffcu}},
        {T_F2XM1, 1, 0x20u, {UINT64_C(0xccba0fe4ce53ff51), 0x3ffdu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xa385675e81454407), 0x3ffdu}},
        {T_F2XM1, 2, 0x20u, {UINT64_C(0x843a000000000000), 0x3ffbu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xbb77ed2a157c6465), 0x3ffau}},
        {T_F2XM1, 2, 0x20u, {UINT64_C(0x82ddd635181a67d7), 0x3ffdu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xc67ba83de7b416e5), 0x3ffcu}},
        {T_F2XM1, 3, 0x20u, {UINT64_C(0xdc7b4aa492351000), 0xbffdu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x84209d062611b68c), 0xbffdu}},
        {T_F2XM1, 3, 0x20u, {UINT64_C(0x8371580000000000), 0xbffau}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xb434ea725fee3d3b), 0xbff9u}},
        {T_SIN, 0, 0x20u, {UINT64_C(0x9000000000000000), 0x4000u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xc72fce16871d4abc), 0x3ffeu}},
        {T_SIN, 0, 0x32u, {UINT64_C(0x0000000000000001), 0x0000u}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x0000000000000001), 0x0000u}},
        {T_SIN, 0, 0x20u, {UINT64_C(0xfffffffffffffffe), 0x403du}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x8a55548462a2b1ac), 0x3ffeu}},
        {T_COS, 0, 0x20u, {UINT64_C(0xc90fdaa22168c235), 0x3fffu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x8000000000000000), 0xbfbeu}},
        {T_TAN, 0, 0x20u, {UINT64_C(0xc90fdaa22168c235), 0x3ffeu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0x8000000000000000), 0x3fffu}},
        {T_ATAN2, 0, 0x20u, {UINT64_C(0xc000000000000000), 0x4001u}, {UINT64_C(0xe000000000000000), 0x4001u}, {UINT64_C(0xdcb72d3c62e28c02), 0x3ffeu}},
        {T_ATAN2, 0, 0x32u, {UINT64_C(0x8000000000000000), 0x3fffu}, {UINT64_C(0x0000000000000001), 0x0000u}, {UINT64_C(0x0000000000000001), 0x0000u}},
        {T_ATAN2, 0, 0x20u, {UINT64_C(0x8000000000000000), 0xffffu}, {UINT64_C(0x8000000000000000), 0x7fffu}, {UINT64_C(0x96cbe3f9990e91a8), 0x4000u}},
        {T_FYL2X, 0, 0x20u, {UINT64_C(0x8000000000000001), 0x3fffu}, {UINT64_C(0x8000000000000000), 0x3fffu}, {UINT64_C(0xb8aa3b295c17f0bb), 0x3fc0u}},
        {T_FYL2X, 0, 0x20u, {UINT64_C(0xe000000000000000), 0x3ffeu}, {UINT64_C(0x8000000000000000), 0x3fffu}, {UINT64_C(0xc544c055fde99333), 0xbffcu}},
        {T_F2XM1, 0, 0x20u, {UINT64_C(0xffffffffffffffff), 0x3ffeu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xffffffffffffffff), 0x3ffeu}},
        {T_F2XM1, 0, 0x20u, {UINT64_C(0xc000000000000000), 0x3fffu}, {UINT64_C(0x0000000000000000), 0x0000u}, {UINT64_C(0xc000000000000000), 0x3fffu}},
    };

    int failures = 0;
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        const x87_float80_t a = cases[i].a, b = cases[i].b;
        x87_state_t st;
        x87_state_init(&st, X87_PREC_64, modes[cases[i].mode]);
        x87_float80_t r = {0};
        switch (cases[i].op) {
        case T_SIN: r = x87_state_sin(&st, a, NULL); break;
        case T_COS: r = x87_state_cos(&st, a, NULL); break;
        case T_TAN: r = x87_state_tan(&st, a, NULL); break;
        case T_ATAN2: r = x87_state_atan2(&st, b, a); break;
        case T_FYL2X: r = x87_state_fyl2x(&st, a, b); break;
        case T_F2XM1: r = x87_state_f2xm1(&st, a); break;
        }
        const unsigned flags = (unsigned)x87_state_get_exceptions(&st);
        if (!eq80(r, cases[i].result) || flags != cases[i].flags) {
            fprintf(stderr, "FAIL hardware case %d: got %04x:%016llx flags %02x\n", (int)i,
                    (unsigned)r.se, (unsigned long long)r.sig, flags);
            ++failures;
        }
    }
    return failures;
}

static int check_constants(void)
{
    int failures = 0;
    const x87_ctx_t rn = x87_ctx_make(X87_PREC_64, X87_ROUND_NEAREST);
    const x87_ctx_t rd = x87_ctx_make(X87_PREC_64, X87_ROUND_DOWN);
    const x87_ctx_t ru = x87_ctx_make(X87_PREC_64, X87_ROUND_UP);
    const x87_ctx_t rz = x87_ctx_make(X87_PREC_64, X87_ROUND_TO_ZERO);

    failures += !eq80(x87_ln2(rn), x87_from_bits(0x3ffeu, UINT64_C(0xb17217f7d1cf79ac)));
    failures += !eq80(x87_ln2(rd), x87_from_bits(0x3ffeu, UINT64_C(0xb17217f7d1cf79ab)));
    failures += !eq80(x87_log2e(rn), x87_from_bits(0x3fffu, UINT64_C(0xb8aa3b295c17f0bc)));
    failures += !eq80(x87_log2e(rz), x87_from_bits(0x3fffu, UINT64_C(0xb8aa3b295c17f0bb)));
    failures += !eq80(x87_pi(rn), x87_from_bits(0x4000u, UINT64_C(0xc90fdaa22168c235)));
    failures += !eq80(x87_pi(rd), x87_from_bits(0x4000u, UINT64_C(0xc90fdaa22168c234)));
    failures += !eq80(x87_l2t(rn), x87_from_bits(0x4000u, UINT64_C(0xd49a784bcd1b8afe)));
    failures += !eq80(x87_l2t(ru), x87_from_bits(0x4000u, UINT64_C(0xd49a784bcd1b8aff)));
    failures += !eq80(x87_lg2(rn), x87_from_bits(0x3ffdu, UINT64_C(0x9a209a84fbcff799)));
    failures += !eq80(x87_lg2(rd), x87_from_bits(0x3ffdu, UINT64_C(0x9a209a84fbcff798)));
    return failures;
}

static int check_specials_and_accuracy(void)
{
    int failures = 0;
    const x87_ctx_t ctx = x87_ctx_default();
    const x87_float80_t zero = x87_from_i32(0);
    const x87_float80_t one = x87_from_i32(1);
    const x87_float80_t two = x87_from_i32(2);

    bool oor = true;
    failures += (!eq80(x87_sin_ex(ctx, zero, &oor), zero) || oor);
    oor = true;
    failures += (!eq80(x87_cos_ex(ctx, zero, &oor), one) || oor);
    oor = true;
    failures += (!eq80(x87_tan_ex(ctx, zero, &oor), zero) || oor);

    const double big = ldexp(1.25, 63);
    oor = false;
    failures += (!same_f64(x87_to_f64(ctx, x87_sin_ex(ctx, x87_load(big), &oor)), big) || !oor);
    oor = false;
    failures += (!same_f64(x87_to_f64(ctx, x87_cos_ex(ctx, x87_load(-big), &oor)), -big) || !oor);
    oor = false;
    failures += (!same_f64(x87_to_f64(ctx, x87_tan_ex(ctx, x87_load(big), &oor)), big) || !oor);

    failures += !same_f64(x87_to_f64(ctx, x87_sin(ctx, x87_load(-0.0))), -0.0);
    failures += !same_f64(x87_to_f64(ctx, x87_tan(ctx, x87_load(-0.0))), -0.0);
    failures += !eq80(x87_f2xm1(ctx, zero), zero);
    failures += !eq80(x87_fyl2x(ctx, two, two), two);
    failures += !eq80(x87_fyl2x(ctx, one, two), zero);
    failures += !eq80(x87_fyl2x(ctx, one, x87_neg(two)), x87_neg(zero));
    failures += !eq80(x87_exp(ctx, zero), one);
    failures += (x87_to_f64(ctx, x87_atan2(ctx, one, zero)) != 1.5707963267948966);
    failures += !eq80(x87_atan2(ctx, zero, one), zero);

    /* fyl2x near x == 1 (1 + 2^-40, 1 - 2^-40) */
    {
        const double xp = 1.0 + ldexp(1.0, -40);
        const double xm = 1.0 - ldexp(1.0, -40);
        const double lp = x87_to_f64(ctx, x87_fyl2x(ctx, x87_load(xp), x87_load(3.5)));
        const double lm = x87_to_f64(ctx, x87_fyl2x(ctx, x87_load(xm), x87_load(-2.25)));
        const double lp_ref = 3.5 * log2(xp);
        const double lm_ref = -2.25 * log2(xm);
        if (fabs(lp - lp_ref) > 1e-15 * fabs(lp_ref) ||
            fabs(lm - lm_ref) > 1e-15 * fabs(lm_ref)) {
            fprintf(stderr, "FAIL fyl2x near 1: lp=%.17g ref=%.17g lm=%.17g ref=%.17g\n",
                    lp, lp_ref, lm, lm_ref);
            return 1;
        }
    }

    for (int t = 0; t < 2000; ++t) {
        const double x = rng_unit() * 100.0;
        const x87_float80_t ex = x87_load(x);
        const double s = x87_to_f64(ctx, x87_sin(ctx, ex));
        const double c = x87_to_f64(ctx, x87_cos(ctx, ex));
        const double tn = x87_to_f64(ctx, x87_tan(ctx, ex));
        const double s_ref = sin(x);
        const double c_ref = cos(x);
        const double t_ref = tan(x);
        if (fabs(s - s_ref) > 1e-14 || fabs(c - c_ref) > 1e-14 ||
            fabs((s * s + c * c) - 1.0) > 1e-14) {
            fprintf(stderr, "FAIL sincos x=%.17g\n", x);
            return 1;
        }
        if (fabs(c_ref) > 1e-4 && fabs(tn - t_ref) > 1e-13 * (1.0 + fabs(t_ref))) {
            fprintf(stderr, "FAIL tan x=%.17g got=%.17g ref=%.17g\n", x, tn, t_ref);
            return 1;
        }

        const double y = rng_unit() * 10.0;
        const double a2 = x87_to_f64(ctx, x87_atan2(ctx, x87_load(y), ex));
        if (fabs(a2 - atan2(y, x)) > 1e-14) {
            fprintf(stderr, "FAIL atan2 y=%.17g x=%.17g\n", y, x);
            return 1;
        }

        const double u = rng_unit() * 0.999999;
        const double as = x87_to_f64(ctx, x87_asin(ctx, x87_load(u)));
        const double ac = x87_to_f64(ctx, x87_acos(ctx, x87_load(u)));
        if (fabs(as - asin(u)) > 1e-14 || fabs(ac - acos(u)) > 1e-14) {
            fprintf(stderr, "FAIL asin/acos u=%.17g\n", u);
            return 1;
        }

        const double earg = rng_unit() * 50.0;
        const double ev = x87_to_f64(ctx, x87_exp(ctx, x87_load(earg)));
        const double ev_ref = exp(earg);
        if (fabs(ev - ev_ref) > 1e-13 * fabs(ev_ref)) {
            fprintf(stderr, "FAIL exp x=%.17g\n", earg);
            return 1;
        }

        const double lx = exp(rng_unit() * 20.0);
        const double ly = rng_unit() * 5.0;
        const double lv = x87_to_f64(ctx, x87_fyl2x(ctx, x87_load(lx), x87_load(ly)));
        const double lv_ref = ly * log2(lx);
        if (fabs(lv - lv_ref) > 1e-13 * (1.0 + fabs(lv_ref))) {
            fprintf(stderr, "FAIL fyl2x x=%.17g y=%.17g got=%.17g ref=%.17g\n",
                    lx, ly, lv, lv_ref);
            return 1;
        }
    }
    return failures;
}

int main(void)
{
    int failures = 0;
    failures += check_msvc_crt_asin_acos();
    failures += check_constants();
    failures += check_hardware_results();
    failures += check_specials_and_accuracy();
    if (failures != 0) {
        fprintf(stderr, "test_transcendentals: %d failure(s)\n", failures);
        return 1;
    }
    printf("test_transcendentals: OK\n");
    return 0;
}
