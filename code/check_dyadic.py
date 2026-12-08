"""Dyadic reconstruction and finite-depth witnesses. Standard library only."""

from itertools import product
from math import isqrt

PRIMES = ((1, 2), (3, 2), (5, 2), (1, 6))
ROWS = ((0, 1, 1, 1), (0, 1, 1, -1), (0, 1, -1, 1), (1, 0, 1, 1))
OFFSETS = (32, 96, 128, -64)


def add(s, t, q):
    return (s + t) * pow(1 - s * t, -1, q) % q


def scale(s, k, q):
    u = 0
    while k:
        if k & 1:
            u = add(u, s, q)
        s = add(s, s, q)
        k >>= 1
    return u


def log(s, n):
    """Lift one binary digit at a time in the cyclic ratio group."""
    k = 0
    for r in range(2, n + 1):
        if scale(2, k, 1 << r) != s % (1 << r):
            k += 1 << (r - 2)
    assert scale(2, k, 1 << n) == s % (1 << n)
    return k


def root(x, n):
    """Find the unique 1 mod 4 square root through n bits."""
    u = 1
    for j in range(2, n):
        if (u * u - x) % (1 << (j + 2)):
            u += 1 << j
    assert (u * u - x) % (1 << (n + 1)) == 0
    return u


def target(d, n):
    x, y = root(1 + d, n + 1), root(1 - d, n + 1)
    return ((x - y) // 2) * pow((x + y) // 2, -1, 1 << n) % (1 << n)


def witness(n):
    q = 1 << n
    t = [target(d, n) for d in OFFSETS]
    a, b, c, d = [log(s, n) for s in t]
    assert not any(k % 8 for k in (a, b, c, d))
    # R^t w = (a,b,c,d)
    w2, w3 = (b + a - d) // 2, (b + a - c) // 2
    w = (b - w2 - w3, w2, w3, a)
    assert [sum(x * y for x, y in zip(col, w)) for col in zip(*ROWS)] == [a, b, c, d]
    u = [0] * 4
    exponents = []
    for (x, y), row, v in zip(PRIMES, ROWS, w):
        s = 2 * x * y * pow(x * x - y * y, -1, q) % q
        k = log(s, n)
        assert v % 2 == 0
        mod = q // 4
        m = (v // 2 * pow(k // 2, -1, mod) % mod) or mod
        exponents.append(m)
        r = scale(s, m, q)
        u = [add(t0, coeff * r, q) for t0, coeff in zip(u, row)]
    assert u == t
    return exponents


def height_check():
    # Enumerate true rational norm-one candidates via their integer numerators.
    count = 0
    for e in range(1, 301, 2):
        vals = set()
        for x in range(1, e):
            y = isqrt(e * e - x * x)
            if x * x + y * y == e * e:
                vals.update((2 * x * y, -2 * x * y))
        power = 1 << (3 * e * e).bit_length()
        for a, b, c in product(vals, repeat=3):
            assert ((a + b - c) % power == 0) == (a + b == c)
            count += 1
    return count


if __name__ == "__main__":
    for n in range(2, 12):
        q = 1 << n
        assert {scale(2, k, q) for k in range(q // 2)} == set(range(0, q, 2))
    assert [x * x + y * y for x, y in PRIMES] == [5, 13, 29, 37]
    assert len({(1 + j * 32) % 512 for j in range(-4, 5)}) == 9
    for n in range(2, 65):
        m = witness(n)
        if n in (8, 16, 32, 64):
            print(f"n={n}, exponents={m}")
    print(f"63 levels passed. Checked {height_check()} signed defects.")
