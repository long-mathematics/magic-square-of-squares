"""Exact finite checks for the Eisenstein cover and its elliptic 2-descent."""

from itertools import product

ONE, T, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
BASIS = ONE, T, Z
THETA = (1, -2, 2)
EPS = (-66, 1, 26)
DELTA = (1, 3, 0)


def mul(u, v):
    """Multiply in the basis 1, t, z with z = (t^2 + 5)/2."""
    a, b, c = u
    d, e, f = v
    j = b * f + c * e
    return (
        a * d - 5 * b * e - 4 * j + 3 * c * f,
        a * e + b * d - 2 * j - 3 * c * f,
        a * f + c * d + 2 * b * e + j + c * f,
    )


def det(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def norm(u):
    return det([mul(u, v) for v in BASIS])


def trace(u):
    return sum(mul(u, v)[i] for i, v in enumerate(BASIS))


def f(t):
    return t**3 - t**2 + 9 * t + 3


def h(x):
    return x**3 + x**2 - 33 * x - 129


def check_field():
    assert det([[trace(mul(u, v)) for v in BASIS] for u in BASIS]) == -888
    assert abs(det([ONE, THETA, mul(THETA, THETA)])) == 16
    for x in range(4):
        assert norm((x, -1, 0)) == f(x)
        assert norm((x - 1, 2, -2)) == h(x)
    for p, roots in [(3, [0, 1]), (5, [2]), (7, [])]:
        assert [t for t in range(p) if f(t) % p == 0] == roots
    for v, n in [
        ((0, 8, 1), 2),
        ((7, -2, 3), 2),
        ((0, -1, 0), 3),
        ((13, -4, 6), 3),
        ((-7, -6, 2), 5),
        (EPS, 1),
        (DELTA, 4),
    ]:
        assert norm(v) == n


def check_classes():
    # For k = 4, 8, 16 reduce a - b^2 theta modulo k.
    for eta, k in [(EPS, 4), (mul(EPS, DELTA), 8), (DELTA, 16)]:
        residues = {
            ((a - b * b) % k, 2 * b * b % k, -2 * b * b % k)
            for a, b in product(range(k), repeat=2)
            if a % 2 or b % 2
        }
        for u in product(range(k), repeat=3):
            candidate = tuple(x % k for x in mul(eta, mul(u, u)))
            assert candidate not in residues, (eta, k, u)
    for p, count in [(5, 6), (7, 11)]:
        assert (
            1 + sum((y * y - h(x)) % p == 0 for x, y in product(range(p), repeat=2))
            == count
        )


def check_cover():
    # Polynomial identities verified by interpolation at enough distinct inputs.
    for u in range(9):
        a, b = u**4 - 14 * u**2 + 1, 2 * u * (u**2 - 3)
        g = u**8 - 16 * u**6 + 126 * u**4 + 80 * u**2 + 1
        assert a * a + 3 * b * b == g
        j, k = u * u - 1, u * u + 1
        assert (
            4 * j**4 + 12 * j**3 * k - 15 * j * j * k * k - 12 * j * k**3 + 12 * k**4
            == g
        )
    for t, x in product(range(5), range(5)):
        quartic = 9 * t**4 + 18 * t**3 + 42 * t * t + 18 * t + 1
        q = (x * x - 36) * t * t - (36 * x + 72) * t + 156 - 4 * x
        assert (x * t * t - 18 * t - 2) ** 2 - 4 * quartic == t * t * q
        rhs = x**3 + 42 * x * x + 288 * x + 1728
        assert ((x * x - 36) * t - 18 * x - 36) ** 2 - 4 * rhs == (x * x - 36) * q
        z = -3 * x - 15
        assert z**3 + 42 * z * z + 288 * z + 1728 == -27 * h(x)
    for t in range(1, 256, 2):
        for sign, r in [(1, 192), (-1, 64)]:
            x = sign * t * t
            assert (x**4 - 16 * x**3 + 126 * x**2 + 80 * x + 1) % 256 == r


if __name__ == "__main__":
    check_cover()
    check_field()
    check_classes()
    print(
        "Eisenstein cover, cubic arithmetic, three local obstructions and torsion checks passed."
    )
