/* trans.c -- Intel x87 constants and transcendentals (fsin, fcos, fptan, fpatan,
 * f2xm1, fyl2x, exp, and MSVC CRT asin/acos), bit for bit as Intel processors
 * compute them.
 */
#include "ext80_internal.h"

/* ── x87 constants (rounded by RC, independent of PC, never set INEXACT) ── */

x87_float80_t x87_ln2(x87_ctx_t ctx)
{
    const uint64_t sig = UINT64_C(0xb17217f7d1cf79ac) -
                         (uint64_t)(ctx.round == X87_ROUND_DOWN || ctx.round == X87_ROUND_TO_ZERO);
    return x87_from_bits(0x3ffeu, sig);
}

x87_float80_t x87_log2e(x87_ctx_t ctx)
{
    const uint64_t sig = UINT64_C(0xb8aa3b295c17f0bc) -
                         (uint64_t)(ctx.round == X87_ROUND_DOWN || ctx.round == X87_ROUND_TO_ZERO);
    return x87_from_bits(0x3fffu, sig);
}

x87_float80_t x87_pi(x87_ctx_t ctx)
{
    const uint64_t sig = UINT64_C(0xc90fdaa22168c235) -
                         (uint64_t)(ctx.round == X87_ROUND_DOWN || ctx.round == X87_ROUND_TO_ZERO);
    return x87_from_bits(0x4000u, sig);
}

x87_float80_t x87_l2t(x87_ctx_t ctx)
{
    const uint64_t sig = UINT64_C(0xd49a784bcd1b8afe) +
                         (uint64_t)(ctx.round == X87_ROUND_UP);
    return x87_from_bits(0x4000u, sig);
}

x87_float80_t x87_lg2(x87_ctx_t ctx)
{
    const uint64_t sig = UINT64_C(0x9a209a84fbcff799) -
                         (uint64_t)(ctx.round == X87_ROUND_DOWN || ctx.round == X87_ROUND_TO_ZERO);
    return x87_from_bits(0x3ffdu, sig);
}

/* ── The internal format of the transcendentals ─────────────────────────── */

/* Intel processors evaluate these instructions with fixed tables and short
 * polynomials, and round every step to one of two widths: 67 bits truncated or
 * 64 bits to nearest. The last bit of the result depends on each of these
 * roundings, so the steps below are the processor's, not the most accurate ones.
 * The sequence of steps and the polynomials' coefficients are those that the
 * Bochs emulator's FPU sources (Stanislav Shwartsman) document; the tables are
 * the functions' values at the stated points, rounded to 67 bits.
 */
#if defined(_MSC_VER) && !defined(__clang__)
#define WIDE_INLINE static __forceinline
#elif defined(__GNUC__) || defined(__clang__)
#define WIDE_INLINE static inline __attribute__((always_inline))
#else
#define WIDE_INLINE static inline
#endif

/* A wide_t is (-1)^neg * m / 2^127 * 2^exp with bit 127 of m set, or 0 with
 * m = 0. The exponent has no limits, so nothing here overflows or underflows. */
typedef struct wide {
    x87_u128_t m;
    int exp;
    uint32_t neg;
} wide_t;

/* 67 bits: the upper 64 and the last three. */
#define WIDE(neg, exp, hi, last) { { UINT64_C(hi), (uint64_t)(last) << 61 }, (exp), (neg) }
#define WIDE_LOW_67 (~UINT64_C(0) << 61)

/* sin(c), c = 2^e * 1.b1b2 1 (binary), e = -1 then -2, to 67 bits */
static const wide_t SIN_C[8] = {
    WIDE(0, -1, 0x88868625b4e1dbb2, 2), WIDE(0, -1, 0xa2759c0e79c35582, 3),
    WIDE(0, -1, 0xb9dbb406f52bbedd, 6), WIDE(0, -1, 0xce5b54dde73256b0, 6),
    WIDE(0, -2, 0x8e1beb2635c3b28c, 0), WIDE(0, -2, 0xac8de4fd17acb97c, 4),
    WIDE(0, -2, 0xca535f4faa36252c, 3), WIDE(0, -2, 0xe74e971ea528f6d0, 2),
};

/* cos(c) */
static const wide_t COS_C[8] = {
    WIDE(0, -1, 0xd88e820b1526311d, 7), WIDE(0, -1, 0xc5d882d2ee48030c, 4),
    WIDE(0, -1, 0xb00c2937ab1efa8d, 5), WIDE(0, -1, 0x978089932107218e, 2),
    WIDE(0, -1, 0xf5f10a7bb77d3dfa, 0), WIDE(0, -1, 0xf105fa4d66b607a6, 4),
    WIDE(0, -1, 0xeb29f839f201fd13, 6), WIDE(0, -1, 0xe462dfc670d421ab, 2),
};

/* atan(k / 32) */
static const wide_t ATAN_K[33] = {
    WIDE(0, 0, 0x0000000000000000, 0), WIDE(0, -6, 0xffeaaddd4bb12542, 4),
    WIDE(0, -5, 0xffaaddb967ef4e36, 6), WIDE(0, -4, 0xbf70c13017887460, 5),
    WIDE(0, -4, 0xfeadd4d5617b6e32, 6), WIDE(0, -3, 0x9eb77746331362c3, 2),
    WIDE(0, -3, 0xbdcbda5e72d81134, 4), WIDE(0, -3, 0xdc86ba9493051023, 0),
    WIDE(0, -3, 0xfadbafc96406eb15, 3), WIDE(0, -2, 0x8c5fad185f8bc130, 6),
    WIDE(0, -2, 0x9b13b9b83f5e5e69, 6), WIDE(0, -2, 0xa9856cca8e6a4eda, 5),
    WIDE(0, -2, 0xb7b0ca0f26f78473, 4), WIDE(0, -2, 0xc59269ca50d92b6d, 5),
    WIDE(0, -2, 0xd327761e611fe5b6, 2), WIDE(0, -2, 0xe06da64a764f7c67, 6),
    WIDE(0, -2, 0xed63382b0dda7b45, 3), WIDE(0, -2, 0xfa06e85aa0a0be5c, 3),
    WIDE(0, -1, 0x832bf4a6d9867e2a, 2), WIDE(0, -1, 0x892aecdfde9547b5, 0),
    WIDE(0, -1, 0x8f005d5ef7f59f9b, 3), WIDE(0, -1, 0x94ac72c9847186f6, 1),
    WIDE(0, -1, 0x9a2f80e671bdda20, 2), WIDE(0, -1, 0x9f89fdc4f4b7a1ed, 0),
    WIDE(0, -1, 0xa4bc7d1934f70924, 1), WIDE(0, -1, 0xa9c7abdc4830f5c8, 5),
    WIDE(0, -1, 0xaeac4c38b4d8c080, 1), WIDE(0, -1, 0xb36b31c91f043691, 3),
    WIDE(0, -1, 0xb8053e2bc2319e73, 6), WIDE(0, -1, 0xbc7b5deae98af280, 7),
    WIDE(0, -1, 0xc0ce85b8ac526640, 4), WIDE(0, -1, 0xc4ffaffabf8fbd54, 4),
    WIDE(0, -1, 0xc90fdaa22168c234, 6),
};

/* 2^c - 1, c = +-2^e * 1.b1b2b3b4 1 (binary): e = -1 then -2, then the negative ones */
static const wide_t EXP2M1_C[64] = {
    WIDE(0, -2, 0xdbf6478ca345de44, 1), WIDE(0, -2, 0xebfd6ac84cf917ed, 7),
    WIDE(0, -2, 0xfc5e66d9e9cc420b, 5), WIDE(0, -1, 0x868d99b4492ec80e, 2),
    WIDE(0, -1, 0x8f1ae991577362b9, 4), WIDE(0, -1, 0x97d829fde4e4f8b9, 7),
    WIDE(0, -1, 0xa0c667b5de564b29, 5), WIDE(0, -1, 0xa9e6b5579fdbf43e, 6),
    WIDE(0, -1, 0xb33a2b84f15faf6c, 0), WIDE(0, -1, 0xbcc1e904bc1d2247, 6),
    WIDE(0, -1, 0xc67f12e57d14b4a2, 1), WIDE(0, -1, 0xd072d4a07897b8d1, 0),
    WIDE(0, -1, 0xda9e603db3285708, 6), WIDE(0, -1, 0xe502ee78b3ff6273, 7),
    WIDE(0, -1, 0xefa1bee615a27772, 0), WIDE(0, -1, 0xfa7c1819e90d82e9, 0),
    WIDE(0, -3, 0xc85c3f13360c4d4e, 4), WIDE(0, -3, 0xd5b157e4a7fc3251, 4),
    WIDE(0, -3, 0xe32b9b417619616a, 4), WIDE(0, -3, 0xf0cb70c4ea392100, 0),
    WIDE(0, -3, 0xfe91412b2006e82f, 7), WIDE(0, -2, 0x863ebb2a1512db8e, 0),
    WIDE(0, -2, 0x8d483da3a00aee4a, 1), WIDE(0, -2, 0x94655e1afa7bcce5, 6),
    WIDE(0, -2, 0x9b96533fbba1ac76, 3), WIDE(0, -2, 0xa2db5459ecc83822, 3),
    WIDE(0, -2, 0xaa34994bb241d8a5, 7), WIDE(0, -2, 0xb1a25a92f8ffa4a5, 4),
    WIDE(0, -2, 0xb924d14b28d6e038, 5), WIDE(0, -2, 0xc0bc372edb81160e, 7),
    WIDE(0, -2, 0xc868c6999863f8ee, 0), WIDE(0, -2, 0xd02aba89952e6103, 4),
    WIDE(1, -2, 0x99dc77daadddb6ed, 4), WIDE(1, -2, 0xa1890ea52deb7916, 2),
    WIDE(1, -2, 0xa90b8c94ad825991, 2), WIDE(1, -2, 0xb064d8962d35952c, 6),
    WIDE(1, -2, 0xb795d4a3ec32fec3, 7), WIDE(1, -2, 0xbe9f5de08d1d607b, 6),
    WIDE(1, -2, 0xc5824cb1a600915e, 2), WIDE(1, -2, 0xcc3f74d9be900b36, 2),
    WIDE(1, -2, 0xd2d7a591bfcf4bff, 3), WIDE(1, -2, 0xd94ba9a1d8322da8, 3),
    WIDE(1, -2, 0xdf9c4779d7329c47, 1), WIDE(1, -2, 0xe5ca41490348ac34, 5),
    WIDE(1, -2, 0xebd655156d2204cb, 7), WIDE(1, -2, 0xf1c13cd2c2e5dfdf, 4),
    WIDE(1, -2, 0xf78bae78a6437f73, 6), WIDE(1, -2, 0xfd365c1887f9f119, 0),
    WIDE(1, -3, 0xa79288058190c7e4, 4), WIDE(1, -3, 0xb0cc3d99e994f21a, 2),
    WIDE(1, -3, 0xb9ec8276ba5994e7, 7), WIDE(1, -3, 0xc2f39cc39b9b9cfb, 3),
    WIDE(1, -3, 0xcbe1d1e6bf08c8b9, 7), WIDE(1, -3, 0xd4b76686f5be22c9, 3),
    WIDE(1, -3, 0xdd749e8dc0074eeb, 2), WIDE(1, -3, 0xe619bd29576e821a, 5),
    WIDE(1, -3, 0xeea704ceb32cd335, 5), WIDE(1, -3, 0xf71cb73b870a6635, 5),
    WIDE(1, -3, 0xff7b15783cbdc93e, 2), WIDE(1, -2, 0x83e12fecf3ecd83b, 3),
    WIDE(1, -2, 0x87f96b021a2c09e6, 3), WIDE(1, -2, 0x8c065b75a7e8c42a, 2),
    WIDE(1, -2, 0x9008206ae6b7c307, 4), WIDE(1, -2, 0x93fed8af42541128, 5),
};

/* log2(c), c = 1.b1b2b3b4b5 1 (binary): a short head and the rest to 67 bits */
static const wide_t LOG2_HEAD[32] = {
    WIDE(0, -6, 0xb73cb42e17000000, 0), WIDE(0, -4, 0x8759c4fd15000000, 0),
    WIDE(0, -4, 0xde4212056d000000, 0), WIDE(0, -3, 0x99574f13c5000000, 0),
    WIDE(0, -3, 0xc2615e8178000000, 0), WIDE(0, -3, 0xea4f726193000000, 0),
    WIDE(0, -2, 0x88983ed698000000, 0), WIDE(0, -2, 0x9b89267526000000, 0),
    WIDE(0, -2, 0xae00d1cfdf000000, 0), WIDE(0, -2, 0xc0052b18b1000000, 0),
    WIDE(0, -2, 0xd19bb053fb000000, 0), WIDE(0, -2, 0xe2c97d694b000000, 0),
    WIDE(0, -2, 0xf393550f3b000000, 0), WIDE(0, -1, 0x81fed45cbd000000, 0),
    WIDE(0, -1, 0x8a064fd50f000000, 0), WIDE(0, -1, 0x91e20ea139000000, 0),
    WIDE(0, -1, 0x9993e355a5000000, 0), WIDE(0, -1, 0xa11d83f4c3000000, 0),
    WIDE(0, -1, 0xa8808c3845000000, 0), WIDE(0, -1, 0xafbe7fa0f0000000, 0),
    WIDE(0, -1, 0xb6d8cb53b1000000, 0), WIDE(0, -1, 0xbdd0c7c9a8000000, 0),
    WIDE(0, -1, 0xc4a7ba5837000000, 0), WIDE(0, -1, 0xcb5ed69566000000, 0),
    WIDE(0, -1, 0xd1f73f9c71000000, 0), WIDE(0, -1, 0xd8720935e6000000, 0),
    WIDE(0, -1, 0xded038e634000000, 0), WIDE(0, -1, 0xe512c6e54a000000, 0),
    WIDE(0, -1, 0xeb3a9f0197000000, 0), WIDE(0, -1, 0xf148a17070000000, 0),
    WIDE(0, -1, 0xf73da38d9d000000, 0), WIDE(0, -1, 0xfd1a708bbe000000, 0),
};

/* log2(c) - LOG2_HEAD */
static const wide_t LOG2_REST[32] = {
    WIDE(1, -47, 0xdd67591d81dee7ef, 3), WIDE(1, -50, 0xca9861168a8ccdbd, 1),
    WIDE(0, -45, 0xbba63b2c5a6e5197, 5), WIDE(0, -44, 0xe1a1f51f2c075a74, 6),
    WIDE(0, -46, 0xecbf748923b9d8ea, 3), WIDE(1, -45, 0xd206e169535fb8bf, 3),
    WIDE(0, -43, 0xb75cb09705a795a4, 7), WIDE(0, -43, 0xdecd991336c9607e, 7),
    WIDE(1, -43, 0x978605ff4edf5f97, 2), WIDE(1, -45, 0xeaf354527d82c821, 2),
    WIDE(0, -48, 0xa13af881af2f3d8b, 3), WIDE(1, -44, 0x9530302356a22199, 7),
    WIDE(1, -43, 0xb2df3ae61ed0b8ee, 6), WIDE(1, -43, 0xd0198d79737f530a, 3),
    WIDE(0, -43, 0xa873c2b4a5462c09, 2), WIDE(0, -43, 0xf90101d98c353102, 4),
    WIDE(1, -44, 0xd64de51b7e816f78, 0), WIDE(0, -42, 0xaa9670761d14aac4, 7),
    WIDE(0, -42, 0x8f8dde949378b226, 5), WIDE(0, -42, 0x9aeb8cb1ac05ccd6, 0),
    WIDE(1, -43, 0xd6c4d041f03952bb, 2), WIDE(0, -44, 0xb9027aaddfc8671f, 6),
    WIDE(0, -42, 0xf8b406ea2c7d91aa, 6), WIDE(1, -42, 0xa0a1013b6eaceb92, 0),
    WIDE(1, -43, 0xfc25f0ce5cabbd2d, 4), WIDE(0, -42, 0x86bd7a6ed4e1b093, 3),
    WIDE(1, -45, 0xc9257490fbf64c96, 3), WIDE(1, -42, 0xce9ca011c6f3f54f, 4),
    WIDE(0, -42, 0xa0efe3ebe1990555, 3), WIDE(0, -45, 0xa00fdd5533f1de29, 5),
    WIDE(0, -42, 0x9507d6dc1f27ef48, 4), WIDE(0, -44, 0x8cd8a4a2e7b5d39e, 5),
};

/* sin(r) = r + r * (A1 r^2 + A2 r^4 + ...), |r| < 1/4 */
static const wide_t SIN_A[6] = {
    WIDE(1, -3, 0xaaaaaaaaaaaaaaaa, 5), WIDE(0, -7, 0x88888888888887c6, 5),
    WIDE(1, -13, 0xd00d00d00cee78ee, 4), WIDE(0, -19, 0xb8ef1d29ea12adae, 0),
    WIDE(1, -26, 0xd7322245df40a65e, 0), WIDE(0, -33, 0xb0607e04c29abc9b, 0),
};

/* cos(r) - 1 = B1 r^2 + B2 r^4 + ... */
static const wide_t COS_B[6] = {
    WIDE(1, -2, 0xffffffffffffffff, 6), WIDE(0, -5, 0xaaaaaaaaaaaaa84e, 7),
    WIDE(1, -10, 0xb60b60b60b431437, 2), WIDE(0, -16, 0xd00d00ceb6ab3e59, 7),
    WIDE(1, -22, 0x93f275ec3ea69260, 0), WIDE(0, -29, 0x8f49e4906a29835f, 0),
};

/* the same for |d| <= 1/16 */
static const wide_t SIN_U[4] = {
    WIDE(1, -3, 0xaaaaaaaaaaaaaa88, 5), WIDE(0, -7, 0x8888888888747fb6, 6),
    WIDE(1, -13, 0xd00d00c164089d35, 6), WIDE(0, -19, 0xb8eae2dcc1e64248, 0),
};

/* cos(d) - 1 */
static const wide_t COS_V[4] = {
    WIDE(1, -2, 0xffffffffffffff45, 0), WIDE(0, -5, 0xaaaaaaaaaa739f5c, 6),
    WIDE(1, -10, 0xb60b60a1e6365ce2, 3), WIDE(0, -16, 0xd007311aadc77fe2, 0),
};

/* atan(z) = z + z^3 * (A1 + A2 z^2 + ...), |z| <= 1/64 */
static const wide_t ATAN_A[4] = {
    WIDE(1, -2, 0xaaaaaaaaaaaaa6be, 0), WIDE(0, -3, 0xccccccccc8411602, 6),
    WIDE(1, -3, 0x924923c0ca7586f7, 0), WIDE(0, -4, 0xe3707e826711365e, 0),
};

/* the same for |z| < 1/16 */
static const wide_t ATAN_B[6] = {
    WIDE(1, -2, 0xaaaaaaaaaaaaaaa8, 3), WIDE(0, -3, 0xcccccccccccc2d6e, 3),
    WIDE(1, -3, 0x9249249241f94892, 3), WIDE(0, -4, 0xe38e3897cdecc592, 1),
    WIDE(1, -4, 0xba2dc17bc1625ddd, 0), WIDE(0, -4, 0x9c8077c7c78e4b54, 0),
};

/* exp(s) - 1 = s + A1 s^2 + A2 s^3 + ..., |s| <= ln(2) / 64 */
static const wide_t EXP_A[6] = {
    WIDE(0, -1, 0x8000000000000000, 0), WIDE(0, -3, 0xaaaaaaaaaaaaab09, 7),
    WIDE(0, -5, 0xaaaaaaaaa72ffffa, 4), WIDE(0, -7, 0x8888888884a19da1, 4),
    WIDE(0, -10, 0xb60b87ba72039d4a, 0), WIDE(0, -13, 0xd00d311271e9e463, 0),
};

/* the same for |s| < ln(2) / 4 */
static const wide_t EXP_B[11] = {
    WIDE(0, -1, 0x8000000000000000, 0), WIDE(0, -3, 0xaaaaaaaaaaaaaab1, 6),
    WIDE(0, -5, 0xaaaaaaaaaaaaaab1, 3), WIDE(0, -7, 0x888888888887b6c4, 1),
    WIDE(0, -10, 0xb60b60b60b5fa85e, 4), WIDE(0, -13, 0xd00d00d02c768832, 4),
    WIDE(0, -16, 0xd00d00d02ba36db1, 2), WIDE(0, -19, 0xb8ef1b1c07098e75, 3),
    WIDE(0, -22, 0x93f27c1de83ac10d, 3), WIDE(0, -26, 0xd7516cb681f3819d, 0),
    WIDE(0, -29, 0x8f8b6d2ba1a25135, 0),
};

/* log2((2 + u) / (2 - u)) = u / ln(2) + A1 u^3 + A2 u^5 + ... */
static const wide_t LOG_A[3] = {
    WIDE(0, -4, 0xf6384ee1d0250f82, 1), WIDE(0, -6, 0x93bb6280c94ba617, 5),
    WIDE(0, -9, 0xd310f370f269e25c, 0),
};

/* the same series of u / ln(2), relative to its first term */
static const wide_t LOG_B[6] = {
    WIDE(0, -5, 0xa3fe9ffd641da2e9, 1), WIDE(0, -9, 0xbd19a0fd6304e869, 2),
    WIDE(0, -12, 0x81ca80c364dbadb8, 2), WIDE(0, -16, 0xc20114d2c4f925f7, 1),
    WIDE(0, -19, 0x9883cd9da50f448d, 0), WIDE(0, -23, 0xfb5ba9d4787fdcc4, 0),
};

static const wide_t WIDE_ONE = WIDE(0, 0, 0x8000000000000000, 0);
static const wide_t WIDE_MINUS_ONE = WIDE(1, 0, 0x8000000000000000, 0);
static const wide_t WIDE_PI = WIDE(0, 1, 0xc90fdaa22168c234, 6);
static const wide_t WIDE_PI_HALF = WIDE(0, 0, 0xc90fdaa22168c234, 6);
static const wide_t WIDE_LN2 = WIDE(0, -1, 0xb17217f7d1cf79ab, 6);
static const wide_t WIDE_INV_LN2 = WIDE(0, 0, 0xb8aa3b295c17f0bb, 6);
static const wide_t WIDE_2_INV_LN2 = WIDE(0, 1, 0xb8aa3b295c17f0bb, 6);

WIDE_INLINE wide_t wide_make(uint32_t neg, int exp, uint64_t hi, uint64_t lo)
{
    wide_t r;
    r.m = u128_make(hi, lo);
    r.exp = exp;
    r.neg = neg;
    return r;
}

WIDE_INLINE bool wide_is_zero(wide_t a) { return a.m.hi == 0u; }

WIDE_INLINE wide_t wide_xor_sign(wide_t a, uint32_t neg)
{
    a.neg ^= neg;
    return a;
}

/* Truncated to 67 bits. */
WIDE_INLINE wide_t wide_chop67(wide_t a)
{
    a.m.lo &= WIDE_LOW_67;
    return a;
}

/* To nearest, ties to even: first to 113 bits, then to 64. */
WIDE_INLINE wide_t wide_round64(wide_t a)
{
    /* What the first rounding brings to the tie or beyond it ends at the tie: up
     * when hi is odd. So the limits are the middle of the 113-bit steps beside it;
     * the tie itself is an even step and takes both middles. */
    const uint64_t odd = a.m.hi & 1u;
    const uint64_t hi = a.m.hi + (uint64_t)(a.m.lo > X87_IBIT + 0x4000u - odd * 0x8001u);
    const uint64_t over = (uint64_t)(hi < a.m.hi);
    return wide_make(a.neg, a.exp + (int)over, hi | (over << 63), 0u);
}

/* Exact product of two values of up to 67 bits: 128 bits, the last one sticky. */
WIDE_INLINE wide_t wide_product(wide_t a, wide_t b)
{
    const uint64_t a3 = a.m.lo >> 61, b3 = b.m.lo >> 61;
    x87_u128_t p = u128_mul64(a.m.hi, b.m.hi);
    x87_u128_t t = u128_add(u128_mul64(b.m.hi, a3), u128_mul64(a.m.hi, b3));
    t = u128_add(t, u128_make(0u, (a3 * b3) >> 3));
    const uint64_t dropped = (t.lo | (a3 * b3)) & 7u;
    p = u128_add(p, u128_make(t.hi >> 3, (t.lo >> 3) | (t.hi << 61)));
    const int low = (int)((p.hi >> 63) ^ 1u); /* the product is below 2 */
    p.hi = (p.hi << low) | ((p.lo >> 63) & (uint64_t)low);
    p.lo = (p.lo << low) | (uint64_t)(dropped != 0u);
    return wide_make(a.neg ^ b.neg, a.exp + b.exp + 1 - low, p.hi, p.lo);
}

/* Exact sum of two values of up to 67 bits: 128 bits, the last one sticky. */
WIDE_INLINE wide_t wide_sum(wide_t a, wide_t b)
{
    if (wide_is_zero(a)) return b;
    if (wide_is_zero(b)) return a;
    if (a.exp < b.exp || (a.exp == b.exp && u128_lt(a.m, b.m))) {
        const wide_t t = a;
        a = b;
        b = t;
    }
    const int gap = a.exp - b.exp;
    if (a.neg == b.neg) {
        const x87_u128_t s = u128_add(a.m, u128_shr_jam(b.m, gap));
        const int carry = (int)u128_lt(s, a.m);
        const uint64_t lo = (s.lo >> carry) | ((s.hi << 63) & (0u - (uint64_t)carry)) | (s.lo & 1u);
        return wide_make(a.neg, a.exp + carry, (s.hi >> carry) | ((uint64_t)carry << 63), lo);
    }
    const x87_u128_t d = u128_sub(a.m, u128_shr_jam(b.m, gap));
    if (d.hi == 0u && d.lo == 0u) return wide_make(0u, 0, 0u, 0u);
    const int shift = d.hi != 0u ? x87_clz64(d.hi) : 64 + x87_clz64(d.lo);
    const x87_u128_t n = u128_shl(d, shift);
    return wide_make(a.neg, a.exp - shift, n.hi, n.lo);
}

/* 64 bits of r * 2^64 / d for r < d; r becomes the rest. d has up to 67 bits. */
WIDE_INLINE uint64_t wide_div_step(x87_u128_t *r, x87_u128_t d)
{
    uint64_t q, rest;
    if (r->hi >= d.hi) {
        q = UINT64_MAX;
        rest = r->lo + d.hi;
        if (rest < d.hi) { /* 2^64 or more: larger than anything subtracted below */
            *r = u128_sub(u128_make(rest, 0u), u128_mul64(q, d.lo));
            return q;
        }
    } else {
        q = u128_div64(r->hi, r->lo, d.hi, &rest);
    }
    const x87_u128_t have = u128_make(rest, 0u), take = u128_mul64(q, d.lo);
    x87_u128_t left = u128_sub(have, take);
    if (u128_lt(have, take)) {
        bool negative;
        do {
            --q;
            const x87_u128_t next = u128_add(left, d);
            negative = !u128_lt(next, left);
            left = next;
        } while (negative);
    }
    *r = left;
    return q;
}

/* Quotient of two values of up to 67 bits: 128 bits, the last one sticky. */
WIDE_INLINE wide_t wide_quotient(wide_t a, wide_t b)
{
    x87_u128_t r = a.m;
    int exp = a.exp - b.exp;
    if (u128_lt(a.m, b.m)) --exp;
    else r = u128_make(r.hi >> 1, (r.lo >> 1) | (r.hi << 63));
    const uint64_t hi = wide_div_step(&r, b.m);
    const uint64_t lo = wide_div_step(&r, b.m);
    return wide_make(a.neg ^ b.neg, exp, hi, lo | (uint64_t)((r.hi | r.lo) != 0u));
}

WIDE_INLINE wide_t mul67(wide_t a, wide_t b) { return wide_chop67(wide_product(a, b)); }
WIDE_INLINE wide_t add67(wide_t a, wide_t b) { return wide_chop67(wide_sum(a, b)); }
WIDE_INLINE wide_t div67(wide_t a, wide_t b) { return wide_chop67(wide_quotient(a, b)); }
WIDE_INLINE wide_t add64(wide_t a, wide_t b) { return wide_round64(wide_sum(a, b)); }
WIDE_INLINE wide_t div64(wide_t a, wide_t b) { return wide_round64(wide_quotient(a, b)); }

/* Only 64 bits of the right factor take part in these two. */
WIDE_INLINE wide_t mul64(wide_t a, wide_t b)
{
    b.m.lo = 0u;
    return wide_round64(wide_product(a, b));
}

WIDE_INLINE wide_t square67(wide_t a)
{
    wide_t b = a;
    b.m.lo = 0u;
    return mul67(a, b);
}

/* c[0] + x * (c[step] + x * (c[2 * step] + ...)) of `count` coefficients. */
WIDE_INLINE wide_t wide_poly(wide_t x, const wide_t *c, int count, int step)
{
    wide_t p = c[(count - 1) * step];
    for (int i = count - 2; i >= 0; --i) p = add64(mul67(x, p), c[i * step]);
    return p;
}

/* The only rounding that follows the control word: to 64 bits in its mode. The
 * instructions report an underflow for every subnormal result, also when this
 * rounding is exact. */
static x87_float80_t wide_finish(x87_ctx_t ctx, wide_t a, unsigned *flags)
{
    if (wide_is_zero(a)) return x87_from_bits((uint16_t)(a.neg << 15), 0u);
    const x87_ctx_t full_ctx = x87_ctx_make(X87_PREC_64, (x87_round_t)ctx.round);
    const x87_float80_t r = x87_round_pack_f(full_ctx, a.neg, a.exp + 0x3fff, a.m.hi, a.m.lo, flags);
    if ((r.se & 0x7fffu) == 0u) x87_raise(flags, X87_EXC_UNDERFLOW);
    return r;
}

/* ── Argument reduction by the processor's 66-bit pi / 2 ────────────────── */

/* |x| = n * (pi / 2) +- r with 0 <= r <= pi / 4: returns n mod 4 and r with its
 * sign. x is sig / 2^63 * 2^exp, below 2^63. */
static uint32_t wide_reduce(int exp, uint64_t sig, wide_t *r)
{
    if (exp < -1) {
        *r = wide_make(0u, exp, sig, 0u);
        return 0u;
    }
    /* In units of 2^-65: pi / 2 is P, x is an integer below 2^129 / 2. */
    const x87_u128_t P = U128_C(0x0000000000000003, 0x243f6a8885a308d3);
    const x87_u128_t half = U128_C(0x0000000000000001, 0x921fb54442d18469);
    const x87_u128_t x = u128_shl(u128_make(0u, sig), exp + 2);
    /* 2 / pi rounded down: the estimate is never above and at most 1 or 2 below. */
    uint64_t n = exp > 0 ? u128_mul64(sig, UINT64_C(0xa2f9836e4e441529)).hi >> (63 - exp) : 0u;
    x87_u128_t rest = u128_mul64(n, P.lo);
    rest.hi += n * P.hi;
    rest = u128_sub(x, rest);
    while (u128_le(P, rest)) {
        rest = u128_sub(rest, P);
        ++n;
    }
    uint32_t neg = 0u;
    if (u128_lt(half, rest)) {
        rest = u128_sub(P, rest);
        neg = 1u;
        ++n;
    }
    /* Never 0: P is odd and above every sig, so it does not divide sig * 2^k. */
    const int shift = rest.hi != 0u ? x87_clz64(rest.hi) : 64 + x87_clz64(rest.lo);
    rest = u128_shl(rest, shift);
    *r = wide_make(neg, 62 - shift, rest.hi, rest.lo);
    return (uint32_t)(n & 3u);
}

/* |r| >= 1/4: r = c + d with c from the tables, p = sin(d), q = cos(d) - 1. */
static int wide_near_table(wide_t r, wide_t *p, wide_t *q)
{
    const uint64_t c = (r.m.hi & (UINT64_C(7) << 61)) | (UINT64_C(1) << 60);
    const wide_t d = add67(r, wide_make(1u, r.exp, c, 0u));
    const wide_t e = mul67(d, d);
    *p = add64(d, mul67(mul67(e, wide_poly(e, SIN_U, 4, 1)), d));
    *q = mul64(e, wide_poly(e, COS_V, 4, 1));
    return (r.exp == -2 ? 4 : 0) | (int)((r.m.hi >> 61) & 3u);
}

/* ── fsin / fcos ────────────────────────────────────────────────────────── */

static x87_float80_t x87_sincos_f(x87_ctx_t ctx, x87_float80_t a, bool is_cos,
                                  bool *out_of_range, unsigned *flags)
{
    if (out_of_range) *out_of_range = false;
    if (x87_is_unsupported(a)) {
        x87_raise(flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    if (x87_is_nan(a)) return x87_quiet_nan_f(a, flags);
    if (x87_is_inf(a)) {
        x87_raise(flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    const x87_float80_t one = x87_from_bits(0x3fffu, X87_IBIT);
    if (x87_is_zero(a)) return is_cos ? one : a;

    const uint32_t x_sign = is_cos ? 0u : (uint32_t)(a.se >> 15);
    int exp_n;
    uint64_t sig;
    x87_norm_finite_f(a, &exp_n, &sig, flags);
    const int exp = exp_n - 0x3fff;

    if (exp >= 63) {
        if (out_of_range) *out_of_range = true;
        return a;
    }
    x87_raise(flags, X87_EXC_INEXACT);
    if (exp < -68) { /* 1 and x in every rounding mode */
        if (is_cos) return one;
        return wide_finish(ctx, wide_make(x_sign, exp, sig, 0u), flags);
    }

    wide_t r;
    const uint32_t n = wide_reduce(exp, sig, &r) + (uint32_t)is_cos;
    const bool cosine = (n & 1u) != 0u;
    const uint32_t neg = x_sign ^ ((n >> 1) & 1u) ^ (cosine ? 0u : r.neg);
    r.neg = 0u;
    wide_t head, tail;
    if (r.exp >= -2) {
        wide_t p, q;
        const int c = wide_near_table(r, &p, &q);
        if (cosine) {
            head = COS_C[c];
            tail = add67(mul67(SIN_C[c], wide_xor_sign(p, 1u)), mul67(COS_C[c], q));
        } else {
            head = SIN_C[c];
            tail = add67(mul67(SIN_C[c], q), mul67(COS_C[c], p));
        }
    } else {
        const wide_t s = square67(r), t = square67(s);
        const wide_t *c = cosine ? COS_B : SIN_A;
        const wide_t odd = mul67(s, wide_poly(t, c, 3, 2));
        const wide_t even = mul67(t, wide_poly(t, c + 1, 3, 2));
        head = cosine ? WIDE_ONE : r;
        tail = cosine ? add67(odd, even) : mul67(r, add64(odd, even));
    }
    return wide_finish(ctx, wide_xor_sign(wide_sum(head, tail), neg), flags);
}

x87_float80_t x87_sin_f(x87_ctx_t ctx, x87_float80_t a, bool *out_of_range, unsigned *flags)
{
    return x87_sincos_f(ctx, a, false, out_of_range, flags);
}

x87_float80_t x87_cos_f(x87_ctx_t ctx, x87_float80_t a, bool *out_of_range, unsigned *flags)
{
    return x87_sincos_f(ctx, a, true, out_of_range, flags);
}

/* ── fptan ──────────────────────────────────────────────────────────────── */

x87_float80_t x87_tan_f(x87_ctx_t ctx, x87_float80_t a, bool *out_of_range, unsigned *flags)
{
    if (out_of_range) *out_of_range = false;
    if (x87_is_unsupported(a)) {
        x87_raise(flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    if (x87_is_nan(a)) return x87_quiet_nan_f(a, flags);
    if (x87_is_inf(a)) {
        x87_raise(flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    if (x87_is_zero(a)) return a;

    const uint32_t x_sign = (uint32_t)(a.se >> 15);
    int exp_n;
    uint64_t sig;
    x87_norm_finite_f(a, &exp_n, &sig, flags);
    const int exp = exp_n - 0x3fff;

    if (exp >= 63) {
        if (out_of_range) *out_of_range = true;
        return a;
    }
    x87_raise(flags, X87_EXC_INEXACT);
    if (exp < -68) { /* x in every rounding mode */
        return wide_finish(ctx, wide_make(x_sign, exp, sig, 0u), flags);
    }

    wide_t r, sine, cosine;
    const uint32_t n = wide_reduce(exp, sig, &r);
    const uint32_t neg = x_sign ^ r.neg ^ (n & 1u);
    r.neg = 0u;
    if (r.exp >= -2) {
        wide_t p, q;
        const int c = wide_near_table(r, &p, &q);
        sine = add67(SIN_C[c], add67(mul67(COS_C[c], p), mul67(SIN_C[c], q)));
        cosine = add67(COS_C[c], add67(mul67(SIN_C[c], wide_xor_sign(p, 1u)), mul67(COS_C[c], q)));
    } else {
        const wide_t s = square67(r);
        sine = add67(r, mul67(r, mul64(s, wide_poly(s, SIN_A, 6, 1))));
        cosine = add67(WIDE_ONE, mul67(s, wide_poly(s, COS_B, 6, 1)));
    }
    const wide_t tangent = (n & 1u) != 0u ? wide_quotient(cosine, sine) : wide_quotient(sine, cosine);
    return wide_finish(ctx, wide_xor_sign(tangent, neg), flags);
}

/* ── fpatan ─────────────────────────────────────────────────────────────── */

x87_float80_t x87_atan2_f(x87_ctx_t ctx, x87_float80_t y, x87_float80_t x, unsigned *flags)
{
    if (x87_is_unsupported(y) || x87_is_unsupported(x)) {
        x87_raise(flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    if (x87_is_nan(y) || x87_is_nan(x)) return x87_propagate_nan_f(y, x, flags);

    const uint32_t sy = (uint32_t)(y.se >> 15);
    const uint32_t sx = (uint32_t)(x.se >> 15);
    const bool yz = x87_is_zero(y), xz = x87_is_zero(x);
    const bool yi = x87_is_inf(y), xi = x87_is_inf(x);

    if (yz || xz || yi || xi) {
        if (x87_is_denormal(y) || x87_is_denormal(x)) x87_raise(flags, X87_EXC_DENORMAL);
        wide_t angle;
        if (yi && xi) angle = sx ? add67(WIDE_PI_HALF, ATAN_K[32]) : ATAN_K[32];
        else if (yz || xi) angle = sx ? WIDE_PI : wide_make(0u, 0, 0u, 0u);
        else angle = WIDE_PI_HALF;
        return wide_finish(ctx, wide_xor_sign(angle, sy), flags);
    }

    int ey, ex;
    uint64_t my, mx;
    x87_norm_finite_f(y, &ey, &my, flags);
    x87_norm_finite_f(x, &ex, &mx, flags);
    x87_raise(flags, X87_EXC_INEXACT);

    /* v / u <= 1 is |y / x| or, swapped, |x / y|: then the angle from pi / 2. */
    const bool swap = ey > ex || (ey == ex && my > mx);
    const int gap = swap ? ey - ex : ex - ey;
    const wide_t u = wide_make(0u, 0, swap ? my : mx, 0u);
    const wide_t v = wide_make(0u, -gap, swap ? mx : my, 0u);
    const uint32_t neg = sx ^ sy ^ (uint32_t)swap;

    /* 32 v = k u + r, k to nearest; below 2 no k and r are needed. */
    uint64_t k = 0u, rest = 0u;
    uint32_t rest_neg = 0u;
    if (gap <= 5) {
        k = u128_div64(gap < 5 ? v.m.hi >> (59 + gap) : 0u, v.m.hi << (5 - gap), u.m.hi, &rest);
        if (rest > (u.m.hi >> 1)) {
            rest = u.m.hi - rest;
            rest_neg = 1u;
            ++k;
        }
    }

    wide_t f, g;
    if (k > 1u) {
        const int shift = rest != 0u ? x87_clz64(rest) : 0;
        const int k_shift = x87_clz64(k);
        const wide_t r = wide_make(rest_neg, -shift, rest << shift, 0u);
        const wide_t kv = mul67(v, wide_make(0u, 63 - k_shift, k << k_shift, 0u));
        const wide_t z = div67(r, add67(wide_make(0u, 5, u.m.hi, 0u), kv));
        const wide_t c = mul64(z, z), h = mul67(c, c);
        const wide_t p = add67(mul67(h, ATAN_A[2]), ATAN_A[0]);
        const wide_t q = mul67(c, add64(mul67(h, ATAN_A[3]), ATAN_A[1]));
        f = ATAN_K[k];
        g = add67(z, mul67(mul67(z, c), add64(p, q)));
    } else {
        f = div67(v, u);
        g = wide_make(0u, 0, 0u, 0u);
        if (f.exp >= -40) {
            const wide_t c = mul64(f, f), h = mul67(c, c);
            const wide_t p = add67(mul67(h, add64(mul67(h, ATAN_B[4]), ATAN_B[2])), ATAN_B[0]);
            const wide_t q = mul67(add67(mul67(h, add64(mul67(h, ATAN_B[5]), ATAN_B[3])), ATAN_B[1]), c);
            g = mul67(mul67(f, c), add64(p, q));
        }
    }
    f = wide_xor_sign(f, neg);
    g = wide_xor_sign(g, neg);
    if (!sx && !swap) return wide_finish(ctx, wide_sum(f, g), flags);
    const wide_t from = wide_xor_sign(swap ? WIDE_PI_HALF : WIDE_PI, sy);
    return wide_finish(ctx, wide_sum(from, add67(f, g)), flags);
}

/* ── MSVC CRT x87 asin / acos ───────────────────────────────────────────── */

enum x87_unit_domain_e { UNIT_INSIDE, UNIT_ENDPOINT, UNIT_NAN, UNIT_OUTSIDE };

static enum x87_unit_domain_e classify_unit_domain(x87_state_t *rt, x87_float80_t a)
{
    const double rounded = x87_state_store_f64(rt, a);
    uint64_t bits;
    memcpy(&bits, &rounded, sizeof(bits));
    const uint32_t exp = (uint32_t)((bits >> 52) & 0x7ffu);
    const uint64_t frac = bits & UINT64_C(0xfffffffffffff);
    if (exp < 0x3ffu) return UNIT_INSIDE;
    if (exp == 0x3ffu && frac == 0u) return UNIT_ENDPOINT;
    if (exp == 0x7ffu && frac != 0u) return UNIT_NAN;
    return UNIT_OUTSIDE;
}

/* Use one CRT sequence for software and native execution. Classification
 * uses the rounded binary64 value, but unsupported encodings must be caught
 * first: quieting the original significand alone could produce a finite value. */
static x87_float80_t x87_crt_arc(x87_state_t *st, x87_float80_t a, bool cosine)
{
    if (x87_is_unsupported(a)) {
        x87_raise(&st->flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    x87_state_t rt = *st;
    rt.ctx = x87_ctx_make((x87_prec_t)st->ctx.prec, X87_ROUND_NEAREST);
    x87_state_clear_exceptions(&rt);
    x87_float80_t res;
    switch (classify_unit_domain(&rt, a)) {
    case UNIT_INSIDE: {
        const x87_float80_t one = x87_from_bits(0x3fffu, X87_IBIT);
        const x87_float80_t plus = x87_state_add(&rt, one, a);
        const x87_float80_t minus = x87_state_sub(&rt, one, a);
        const x87_float80_t root = x87_state_sqrt(&rt, x87_state_mul(&rt, plus, minus));
        res = cosine ? x87_state_atan2(&rt, root, a) : x87_state_atan2(&rt, a, root);
        break;
    }
    case UNIT_ENDPOINT:
        if (cosine) {
            res = (a.se & 0x8000u) ? x87_pi(rt.ctx) : x87_from_bits(0u, 0u);
        } else {
            res = x87_from_bits((uint16_t)((a.se & 0x8000u) | 0x3fffu), x87_pi(rt.ctx).sig);
        }
        break;
    case UNIT_NAN:
        x87_raise(&st->flags, x87_state_get_exceptions(&rt));
        return x87_quiet_nan_f(a, &st->flags);
    default:
        x87_raise(&st->flags, X87_EXC_INVALID | x87_state_get_exceptions(&rt));
        return x87_default_nan();
    }
    if (st->ctx.prec != X87_PREC_53 || st->ctx.round != X87_ROUND_NEAREST) {
        res = x87_state_load_f64(&rt, x87_state_store_f64(&rt, res));
    }
    x87_raise(&st->flags, x87_state_get_exceptions(&rt));
    return res;
}

x87_float80_t x87_state_asin(x87_state_t *st, x87_float80_t a)
{
    return x87_crt_arc(st, a, false);
}

x87_float80_t x87_state_acos(x87_state_t *st, x87_float80_t a)
{
    return x87_crt_arc(st, a, true);
}


/* ── f2xm1 ──────────────────────────────────────────────────────────────── */

x87_float80_t x87_f2xm1_f(x87_ctx_t ctx, x87_float80_t a, unsigned *flags)
{
    if (x87_is_unsupported(a)) {
        x87_raise(flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    if (x87_is_nan(a)) return x87_quiet_nan_f(a, flags);
    if (x87_is_zero(a)) return a;
    const uint32_t sign = (uint32_t)(a.se >> 15);
    if (x87_is_inf(a)) return sign ? x87_from_bits(0xbfffu, X87_IBIT) : a;

    int exp_n;
    uint64_t sig;
    x87_norm_finite_f(a, &exp_n, &sig, flags);
    const int exp = exp_n - 0x3fff;
    const wide_t x = wide_make(sign, exp, sig, 0u);
    x87_raise(flags, X87_EXC_INEXACT);

    if (exp >= 0) { /* above 1, where Intel defines no result, x comes back */
        if (exp != 0 || sig != X87_IBIT) return a;
        return sign ? x87_from_bits(0xbffeu, X87_IBIT) : a;
    }
    if (exp < -68) return wide_finish(ctx, wide_product(WIDE_LN2, x), flags);
    if (exp >= -2) {
        /* x = c + r, 2^x - 1 = (2^c - 1) + 2^c * (2^r - 1) */
        const int i = (int)(sign << 5) | (exp == -2 ? 16 : 0) | (int)((sig >> 59) & 15u);
        const uint64_t c = (sig & (~UINT64_C(0) << 59)) | (UINT64_C(1) << 58);
        const wide_t s = mul64(WIDE_LN2, wide_sum(x, wide_make(sign ^ 1u, exp, c, 0u)));
        const wide_t t = mul67(s, s);
        const wide_t p = mul67(s, mul67(t, wide_poly(t, EXP_A + 1, 3, 2)));
        const wide_t q = add64(s, mul67(t, wide_poly(t, EXP_A, 3, 2)));
        const wide_t power = add64(EXP2M1_C[i], WIDE_ONE);
        return wide_finish(ctx, wide_sum(EXP2M1_C[i], mul67(power, add64(p, q))), flags);
    }
    const wide_t s = mul67(WIDE_LN2, x);
    const wide_t t = mul67(s, mul64(WIDE_LN2, x));
    const wide_t p = mul67(s, mul64(t, wide_poly(t, EXP_B + 1, 5, 2)));
    const wide_t q = mul67(t, mul64(t, wide_poly(t, EXP_B + 2, 5, 2)));
    return wide_finish(ctx, wide_sum(s, add64(mul67(t, EXP_B[0]), add64(p, q))), flags);
}

/* ── fyl2x: y * log2(x) ─────────────────────────────────────────────────── */

/* log2(x) for x = sig / 2^63 * 2^exp, not 1. */
static wide_t wide_log2(int exp, uint64_t sig)
{
    if ((exp == -1 && sig > UINT64_C(0xe000000000000000)) ||
        (exp == 0 && sig < UINT64_C(0x9000000000000000))) {
        const wide_t x = wide_make(0u, exp, sig, 0u);
        const wide_t top = mul67(WIDE_2_INV_LN2, add64(x, WIDE_MINUS_ONE));
        const wide_t u = div67(top, add67(x, WIDE_ONE));
        const wide_t v = mul64(u, u), w = mul67(v, v);
        const wide_t p = mul67(v, wide_poly(w, LOG_B, 3, 2));
        const wide_t q = mul67(w, wide_poly(w, LOG_B + 1, 3, 2));
        return add67(u, mul67(u, add64(p, q)));
    }
    const wide_t m = wide_make(0u, 0, sig, 0u);
    const int i = (int)((sig >> 58) & 31u);
    const uint64_t c = (sig & (~UINT64_C(0) << 58)) | (UINT64_C(1) << 57);
    const wide_t r = add64(m, wide_make(1u, 0, c, 0u));
    const wide_t u = div64(add64(r, r), add64(m, wide_make(0u, 0, c, 0u)));
    wide_t n = wide_make(exp < 0, 0, 0u, 0u);
    if (exp != 0) {
        const uint64_t size = (uint64_t)(exp < 0 ? -exp : exp);
        const int shift = x87_clz64(size);
        n = wide_make(exp < 0, 63 - shift, size << shift, 0u);
    }
    const wide_t v = mul67(u, u);
    const wide_t p = add64(mul67(WIDE_INV_LN2, u), mul67(mul67(v, wide_poly(v, LOG_A, 3, 1)), u));
    return add67(add64(n, LOG2_HEAD[i]), add67(LOG2_REST[i], p));
}

x87_float80_t x87_fyl2x_f(x87_ctx_t ctx, x87_float80_t x, x87_float80_t y, unsigned *flags)
{
    if (x87_is_unsupported(x) || x87_is_unsupported(y)) {
        x87_raise(flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    if (x87_is_nan(x) || x87_is_nan(y)) {
        return x87_propagate_nan_f(x, y, flags);
    }

    const uint32_t sx = (uint32_t)(x.se >> 15);
    const uint32_t sy = (uint32_t)(y.se >> 15);
    const uint32_t neg_sy = sy ^ 1u;
    const bool x_zero = x87_is_zero(x);
    const bool y_zero = x87_is_zero(y);
    const bool x_inf = x87_is_inf(x);
    const bool y_inf = x87_is_inf(y);

    if (x_inf) {
        if (sx) {
            x87_raise(flags, X87_EXC_INVALID);
            return x87_default_nan();
        }
        if (y_zero) {
            x87_raise(flags, X87_EXC_INVALID);
            return x87_default_nan();
        }
        if (!y_inf && x87_is_denormal(y)) x87_raise(flags, X87_EXC_DENORMAL);
        return x87_from_bits((uint16_t)((sy << 15) | 0x7fffu), X87_IBIT);
    }
    if (y_inf) {
        if (sx && !x_zero) {
            x87_raise(flags, X87_EXC_INVALID);
            return x87_default_nan();
        }
        if (x87_is_denormal(x)) x87_raise(flags, X87_EXC_DENORMAL);
        if ((x.se & 0x7fffu) == 0x3fffu && x.sig == X87_IBIT) {
            x87_raise(flags, X87_EXC_INVALID);
            return x87_default_nan();
        }
        const uint32_t inf_sign = ((x.se & 0x7fffu) < 0x3fffu) ? neg_sy : sy;
        return x87_from_bits((uint16_t)((inf_sign << 15) | 0x7fffu), X87_IBIT);
    }
    if (x_zero) {
        if (y_zero) {
            x87_raise(flags, X87_EXC_INVALID);
            return x87_default_nan();
        }
        x87_raise(flags, X87_EXC_DIVBYZERO);
        return x87_from_bits((uint16_t)((neg_sy << 15) | 0x7fffu), X87_IBIT);
    }
    if (sx) {
        x87_raise(flags, X87_EXC_INVALID);
        return x87_default_nan();
    }

    int ex, ey;
    uint64_t mx, my;
    x87_norm_finite_f(x, &ex, &mx, flags);

    if (y_zero) {
        const uint32_t z_sign = (ex < 0x3fff) ? neg_sy : sy;
        return x87_from_bits((uint16_t)(z_sign << 15), 0u);
    }

    x87_norm_finite_f(y, &ey, &my, flags);

    if (ex == 0x3fff && mx == X87_IBIT) {
        return x87_from_bits((uint16_t)(sy << 15), 0u);
    }

    x87_raise(flags, X87_EXC_INEXACT);

    const wide_t factor = wide_make(sy, ey - 0x3fff, my, 0u);
    return wide_finish(ctx, wide_product(wide_log2(ex - 0x3fff, mx), factor), flags);
}

/* ── exp ────────────────────────────────────────────────────────────────── */

x87_float80_t x87_state_exp(x87_state_t *st, x87_float80_t a)
{
    if (x87_is_unsupported(a)) {
        x87_raise(&st->flags, X87_EXC_INVALID);
        return x87_default_nan();
    }
    if (x87_is_nan(a)) return x87_quiet_nan_f(a, &st->flags);
    const bool negative = (a.se & 0x8000u) != 0u;
    if (x87_is_inf(a)) return negative ? x87_from_bits(0u, 0u) : a;

    /* At |x| >= 2^14, exp(x) is beyond either end of the ext80 range,
     * even allowing for subnormals. Round as FSCALE would, without first
     * overflowing x * log2(e) and then subtracting infinities. */
    if ((a.se & 0x7fffu) >= 0x3fffu + 14u) {
        const x87_ctx_t full = x87_ctx_make(X87_PREC_64, (x87_round_t)st->ctx.round);
        return x87_round_pack_f(full, 0u, negative ? -100 : 0x7fff, X87_IBIT, 0u, &st->flags);
    }
    const x87_float80_t t = x87_state_mul(st, a, x87_state_log2e(st));
    const x87_float80_t k = x87_state_round_int(st, t);
    const x87_float80_t frac = x87_state_sub(st, t, k);
    const x87_float80_t one = x87_from_bits(0x3fffu, X87_IBIT);
    const x87_float80_t y = x87_state_add(st, x87_state_f2xm1(st, frac), one);
    return x87_state_scale(st, y, k);
}

/* ── Public stateless wrappers ──────────────────────────────────────────── */

x87_float80_t x87_sin_ex(x87_ctx_t ctx, x87_float80_t a, bool *out_of_range)
{
    return x87_sin_f(ctx, a, out_of_range, NULL);
}

x87_float80_t x87_cos_ex(x87_ctx_t ctx, x87_float80_t a, bool *out_of_range)
{
    return x87_cos_f(ctx, a, out_of_range, NULL);
}

x87_float80_t x87_tan_ex(x87_ctx_t ctx, x87_float80_t a, bool *out_of_range)
{
    return x87_tan_f(ctx, a, out_of_range, NULL);
}

x87_float80_t x87_sin(x87_ctx_t ctx, x87_float80_t a)
{
    return x87_sin_f(ctx, a, NULL, NULL);
}

x87_float80_t x87_cos(x87_ctx_t ctx, x87_float80_t a)
{
    return x87_cos_f(ctx, a, NULL, NULL);
}

x87_float80_t x87_tan(x87_ctx_t ctx, x87_float80_t a)
{
    return x87_tan_f(ctx, a, NULL, NULL);
}

x87_float80_t x87_atan2(x87_ctx_t ctx, x87_float80_t y, x87_float80_t x)
{
    return x87_atan2_f(ctx, y, x, NULL);
}

x87_float80_t x87_asin(x87_ctx_t ctx, x87_float80_t a)
{
    x87_state_t st = {ctx, 0u, false, false, false};
    return x87_state_asin(&st, a);
}

x87_float80_t x87_acos(x87_ctx_t ctx, x87_float80_t a)
{
    x87_state_t st = {ctx, 0u, false, false, false};
    return x87_state_acos(&st, a);
}

x87_float80_t x87_f2xm1(x87_ctx_t ctx, x87_float80_t a)
{
    return x87_f2xm1_f(ctx, a, NULL);
}

x87_float80_t x87_fyl2x(x87_ctx_t ctx, x87_float80_t x, x87_float80_t y)
{
    return x87_fyl2x_f(ctx, x, y, NULL);
}

x87_float80_t x87_exp(x87_ctx_t ctx, x87_float80_t a)
{
    x87_state_t st = {ctx, 0u, false, false, false};
    return x87_state_exp(&st, a);
}
