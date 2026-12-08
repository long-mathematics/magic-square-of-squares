"""Exact checks for equal-pair directions. Uses only Python's standard library."""

from fractions import Fraction as Q
from itertools import product


def cheb(n, x):
    a, b = 1, x
    for _ in range(n):
        a, b = b, 2 * x * b - a
    return a


def cover_checks():
    # Check both determinant identities by interpolation, including the
    # normalization of the discriminant as minus the matrix determinant.
    for x, y in product(range(6), repeat=2):
        r, s = 1 - x * x, 1 - y * y
        for mixed in (False, True):
            if mixed:
                p, q, l = 2 * (1 + x), 1 + x, 1
                a, b, c = 1, y - 1, 2 * (1 - y)
                f = (x - y + 1) ** 2 + 4 * (1 + x) * (1 - y)
                A, B = 2 * (1 + x), 2 * (1 - y)
                assert 4 * f == (A + 3 * B - 2) ** 2 - 8 * B * (B - 1)
            else:
                p, q, l = 1, x, 1
                a, b, c = 2 * (1 + y), 0, 2 * (1 - y)
                f = 4 * x * x + y * y - 1
            assert (s * q - r * b) ** 2 - (s * p - r * a) * (s * l - r * c) == r * s * f
    for z in range(16):
        x, y = cheb(3, z), cheb(4, z)
        r = z * z
        assert 4 * x * x + y * y - 1 == 4 * r * (16 * r**3 - 16 * r * r - 4 * r + 5)
        assert 4 * y * y + x * x - 1 == (4 * r - 3) * (
            64 * r**3 - 76 * r * r + 17 * r - 1
        )
        assert (y - x + 1) ** 2 + 4 * (1 + y) * (1 - x) == (
            64 * z**8
            - 192 * z**7
            - 112 * z**6
            + 336 * z**5
            + 104 * z**4
            - 192 * z**3
            - 55 * z * z
            + 36 * z
            + 12
        )
        assert (-y - x + 1) ** 2 + 4 * (1 - y) * (1 - x) == r * (
            64 * z**6 + 192 * z**5 - 112 * z**4 - 336 * z**3 + 8 * z * z + 144 * z + 41
        )
        for eps in (-1, 1):
            root = 8 * z**4 - 12 * eps * z**3 - 16 * z * z - 3 * eps * z - 17 + 3 * eps
            delta = (eps * y - x + 1) ** 2 + 4 * (1 + eps * y) * (1 - x)
            remainder = (
                -8 * (78 * z**3 + 64 * z * z + 6 * z + 23)
                if eps == 1
                else 8 * (90 * z**3 - 76 * z * z + 15 * z - 50)
            )
            assert delta - root**2 == remainder
            assert ((1 - z * z) * (8 * z**3 - 4 * z) * (4 * z * z - 1)) ** 2 == (
                1 - y * y
            ) * (1 - x * x)
    # Derivatives at r=3/4 for the infinite family, sampled for regression.
    for n in range(2, 101, 2):
        if n % 3 == 0:
            continue
        x = Q(1, 2)
        a, b, da, db = 1, x, 0, 1
        for _ in range(n):
            a, b, da, db = b, 2 * x * b - a, db, 2 * b + 2 * x * db - da
        assert a == -Q(1, 2) and abs(da) == n


def mul(u, v):
    # Powers reduced by t^3=t^2+3t-1.
    a, b, c = u
    d, e, f = v
    j = b * f + c * e
    return (
        a * d - j - c * f,
        a * e + b * d + 3 * j + 2 * c * f,
        a * f + b * e + c * d + j + 4 * c * f,
    )


def det(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def norm(v):
    return det([mul(v, w) for w in ((1, 0, 0), (0, 1, 0), (0, 0, 1))])


def h(x):
    return x**3 - 12 * x * x + 32 * x - 16


def elliptic_checks():
    theta = (8, 2, -2)
    assert abs(det([(1, 0, 0), theta, mul(theta, theta)])) == 8
    assert norm((0, -1, 0)) == norm((2, 0, -1)) == 1
    for x in range(5):
        assert norm((x - 8, -2, 2)) == h(x)
        if x != 1:
            assert (1 - x) ** 3 * h(Q(1, 1 - x)) == 16 * x**3 - 16 * x * x - 4 * x + 5
    left = {
        ((a - 8 * b * b) % 4, -2 * b * b % 4, 2 * b * b % 4)
        for a, b in product(range(4), repeat=2)
        if a % 2 or b % 2
    }
    right = {
        tuple(c % 4 for c in mul((0, -1, 0), mul(v, v)))
        for v in product(range(4), repeat=3)
    }
    assert not left & right
    for p, count in [(3, 1), (5, 8)]:
        assert (
            1 + sum((y * y - h(x)) % p == 0 for x, y in product(range(p), repeat=2))
            == count
        )


if __name__ == "__main__":
    cover_checks()
    elliptic_checks()
    print("Pair determinants, 3344 curves, cubic descent and torsion checks passed.")
