"""Generate independent binary32 test vectors. Run with the output path as argument.

Finite operands are signed integers in units of 2**-149. No floating-point
conversion or libx87 operation participates in calculating expected values.
"""
import struct
import sys

SIGN = 0x80000000
INF = 0x7f800000
QUIET = 0x00400000
ONE = 0x3f800000


def units(bits):
    exponent, fraction = divmod(bits & ~SIGN, 1 << 23)
    value = ((1 << 23) + fraction) << (exponent - 1) if exponent else fraction
    return -value if bits & SIGN else value


def rounded(value, scale, zero_sign):
    """Round value / 2**scale in minimum-subnormal units, ties to even."""
    if not value:
        return zero_sign
    sign = SIGN if value < 0 else 0
    magnitude = abs(value)
    spacing = max(0, magnitude.bit_length() - scale - 24)
    divisor = 1 << (scale + spacing)
    q, r = divmod(magnitude, divisor)
    if 2 * r > divisor or (2 * r == divisor and q % 2):
        q += 1
    return sign | min(INF, (spacing << 23) + q)


def op(a, b, multiply):
    # Preserve the first NaN payload and use the x87 indefinite for invalid operations.
    x, y = a & ~SIGN, b & ~SIGN
    if x > INF or y > INF:
        return (a if x > INF else b) | QUIET
    if x == INF or y == INF:
        if multiply:
            if not x or not y:
                return 0xffc00000
            return ((a ^ b) & SIGN) | INF
        if x == y and a != b:
            return 0xffc00000
        return a if x == INF else b
    if multiply:
        return rounded(units(a) * units(b), 149, (a ^ b) & SIGN)
    return rounded(units(a) + units(b), 0, a & b & SIGN)


def point(m, v):
    for c in range(3):
        x, y, z = (op(m[4 * i + c], v[i], True) for i in range(3))
        xy = op(x, y, False)
        xyz = op(xy, z, False)
        yield op(xyz, m[12 + c], False)


def words():
    # Fixed integer stream, independent of Python's random module.
    state = 0x12345678
    while True:
        state = (1664525 * state + 1013904223) & 0xffffffff
        yield state


def pairs():
    # A speculative sum on either of these products raises inexact.
    yield 1, 0x1f800001
    yield 1, 0x9f800001
    # Every finite exponent separation, including subnormal powers of two.
    for gap in range(277):
        tiny = (254 - gap) << 23 if gap < 254 else 1 << (276 - gap)
        for v in (tiny, tiny + 1, tiny | SIGN):
            yield 0x7f000000, v
            yield v, 0xff000000
    edges = (0, 1, 2, 3, 0x3fffff, 0x400000, 0x7fffff, 0x800000,
             0x800001, 0xffffff, 0x1f800001, 0x1fffffff, 0x20000000,
             ONE - 1, ONE, ONE + 1, 0x5effffff, 0x5f000000, INF - 1,
             INF, INF + 1, INF + QUIET - 1, INF + QUIET, INF + 0x412345)
    for a in edges:
        for b in edges:
            for sa in (0, SIGN):
                for sb in (0, SIGN):
                    yield a | sa, b | sb

    for e in range(1, 255):
        base = e << 23
        # Neighbors of half an ULP on both sides of powers of two, including
        # cancellation, the carry into the next binade and overflow.
        for gap in (23, 24, 25, 26, 27):
            power = e - gap
            half = power << 23 if power > 0 else 1 << max(0, 22 + power)
            for a in (base, base + 1, base + 0x7fffff):
                for b in (half - 1, half, half + 1):
                    yield a, b
                    yield a, b | SIGN
                    yield b, a | SIGN
        # An odd significand times 1.5 gives an exact halfway product.
        for a in (base + 1, base + 3):
            for b in (0x3fbfffff, 0x3fc00000, 0x3fc00001):
                yield a, b
                yield a | SIGN, b
        for n in range(24):
            yield base + (1 << n), base | SIGN
        # Every possible normal exponent pairing, with variable significands.
        for f in range(1, 255):
            yield base | ((e * 7919 + f * 65537) & 0x7fffff), (f << 23) | ((f * 8191 + e) & 0x7fffff)

    # A single product can round differently if precision is reduced
    # before storing a subnormal. Vary both exponent and significand.
    for k in range(1, 24):
        for a in (0x1f800001, 0x1f800003, 0x1fffffff):
            b = ((65 - k) << 23) | (1 << (k - 1))
            for delta in (-1, 0, 1):
                yield a, b + delta
                yield b + delta, a | SIGN
    # Subnormal half-steps, signed underflow, and the carry to minimum normal.
    for k in range(24):
        for a in ((1 << k) - 1, 1 << k, (1 << k) + 1, (2 << k) - 1):
            for b in (0x3effffff, 0x3f000000, 0x3f000001):
                yield a, b
                yield a | SIGN, b
    stream = words()
    for _ in range(32768):
        yield next(stream), next(stream)


def points():
    # Exercise every participating operand at and just outside both range limits.
    for index in range(19):
        for x in (0, SIGN, 1, 0x7fffff, 0x800000, 0x2bffffff, 0x2c000000,
                  0x2c000001, 0x537fffff, 0x53800000, INF - 1, INF, INF + 1):
            data = [ONE] * 19
            data[index] = x
            yield data
    # Products just above a subnormal tie, overflow cancellation and -0.
    yield [INF - 1, 0, SIGN, 0, (INF - 1) | SIGN, 0, SIGN, 0,
           0, 0x1f800001, SIGN, 0, 0, 0, SIGN, 0, 0x40000000, 0x40000000, 0x1f800001]
    # Fused arithmetic or deferred stores change these results.
    for e in range(88, 167):
        a = e << 23
        for delta in (-1, 0, 1):
            half = ((e - 24) << 23) + delta
            yield [a + 1, a, a + 1, INF + 1, a | SIGN, half, half, INF + 1,
                   0, 0, 0, INF + 1, 0, 0, 0, INF + 1, ONE - 2, ONE, ONE]
    stream = words()
    for i in range(32768):
        data = [next(stream) for _ in range(19)]
        if i % 4:
            data = [(x & 0x807fffff) | ((88 + (x >> 24) % 79) << 23) for x in data]
            data[3:16:4] = [INF + 1] * 4
            if i % 4 == 2:
                data[4:7] = data[:3]
                data[17] = data[16] ^ SIGN
            if i % 4 == 3:
                data[0:3] = [ONE + 1, ONE, ONE + 1]
                data[4:7] = [ONE | SIGN, 0x33800000, 0x33800000]
                data[16:18] = [ONE - 2, ONE]
        yield data


def generate(path):
    with open(path, 'wb') as file:
        file.write(bytes(12))
        n = 0
        for a, b in pairs():
            file.write(struct.pack('<4I', a, b, op(a, b, False), op(a, b, True)))
            n += 1
        if n % 2:
            file.write(struct.pack('<4I', ONE, ONE, 0x40000000, ONE))
            n += 1
        count = 0
        for data in points():
            file.write(struct.pack('<22I', *data, *point(data[:16], data[16:])))
            count += 1
        file.seek(0)
        file.write(struct.pack('<4sII', b'B32A', n, count))
    print('pairs=%d points=%d' % (n, count))


if __name__ == '__main__':
    generate(sys.argv[1])
