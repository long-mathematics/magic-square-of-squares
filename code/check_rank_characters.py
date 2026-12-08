"""Elementary arithmetic and polynomial certificates for rank-three-characters.md."""

from itertools import combinations, product
from math import gcd


def trim(v):
    while v and not v[-1]:
        v.pop()
    return v


def remainder(u, v, p):
    a = [c % p for c in u]
    while len(trim(a)) >= len(v):
        c = a[-1] * pow(v[-1], -1, p)
        k = len(a) - len(v)
        for j, b in enumerate(v):
            a[j + k] = (a[j + k] - c * b) % p
    return a


def repeated_degree(poly, p):
    u = [c % p for c in poly]
    assert u[-1]
    v = trim([(j * c) % p for j, c in enumerate(u)][1:])
    while v:
        u, v = v, remainder(u, v, p)
    return len(u) - 1


def check_curves():
    for a, b, d, m in (
        (3, -4, 2, 8),
        (6, -7, -1, 16),
        (-5, 4, 2, 8),
        (34, 33, 3, 64),
        (-68, 1024, 2, 3),
    ):
        squares = {j * j % m for j in range(m)}
        for u, v in product(range(m), repeat=2):
            if gcd(u, v, m) == 1:
                assert (
                    d * u**4 + a * u * u * v * v + (b // d) * v**4
                ) % m not in squares
    for a, b, cases in (
        (0, -1, ((3, 4), (5, 8))),
        (3, -4, ((3, 4), (7, 4))),
        (6, -7, ((3, 4), (5, 4))),
        (34, 33, ((5, 4), (7, 4))),
        (-5, 4, ((5, 8), (7, 8))),
        (10, 9, ((5, 8), (7, 8))),
    ):
        for p, n in cases:
            assert (16 * b * b * (a * a - 4 * b)) % p
            assert (
                1
                + sum(
                    (y * y - x * (x * x + a * x + b)) % p == 0
                    for x, y in product(range(p), repeat=2)
                )
                == n
            )
    assert all(x * (x + 1) * (x + 9) == y * y for x, y in [(3, 12), (-3, 6)])
    print("Five descent obstructions and twelve good-prime counts passed.")


def check_mixed():
    f, g = (-1, 4, -12, 8), (-1, -4, -12, 16)
    fg = [0] * 7
    for j, a in enumerate(f):
        for k, b in enumerate(g):
            fg[j + k] += a * b
    octic = [1, 0, 80, 0, 126, 0, -16, 0, 1]
    assert repeated_degree(fg, 7) == repeated_degree(octic, 7) == 0
    for x in range(15):
        # Discriminants divided by 4 of the two quadratic equations in t.
        assert (2 * x * x - 1) ** 2 - (1 - 8 * x * x * (1 + x)) * (
            1 - 8 * x * x * (1 - x)
        ) == 4 * x * x * (16 * x**4 - 15 * x * x + 3)
        a = 1 - 8 * x * x + 8 * x**3
        b = 2 + 2 * x * x - 4 * x**3
        c = 4 - 8 * x * x
        assert b * b - a * c == 4 * x * x * (
            4 * x**4 + 12 * x**3 - 15 * x * x - 12 * x + 12
        )
        num = 4 * x * x * (2 * x - 3)
        den = 8 * x**3 - 8 * x * x + 1
        assert a == den
        assert num**2 + (den - num) ** 2 + 2 * x * num * (den - num) == sum(
            k * x**i for i, k in enumerate(fg)
        )
        u, v = x * x - 1, x * x + 1
        assert (
            4 * u** 4
            + 12 * u** 3 * v
            - 15 * u * u * v * v
            - 12 * u * v** 3
            + 12 * v** 4
            == sum(k * x**i for i, k in enumerate(octic))
        )
    print("Quadratic reductions and both mixed-branch squarefreeness tests passed.")


def check_signs():
    rows = [(1,) + r for r in product((-1, 1), repeat=3)]

    def det(u, v, w):
        a, b, c = u
        d, e, f = v
        g, h, i = w
        return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)

    for triple in combinations(rows, 3):
        minors = [abs(det(*(r[:j] + r[j + 1 :] for r in triple))) for j in range(4)]
        assert set(minors) <= {0, 4}
        assert sum(bool(i) for i in minors) in (2, 4)
    print("All 56 triples of distinct full directions passed.")


def check_products():
    from fractions import Fraction

    for r, s, g in product((-1, 1), repeat=3):
        t = Fraction(2 * s, 1 - 2 * r + 2 * s)
        u, v = g * r, g * s
        k = (1 + u * t * t - v * (1 - t) ** 2) * (-1 + 2 * u - v) + (1 + u - v) * (
            -((1 + t) ** 2) + 2 * u * t * t - v * (1 - t) ** 2
        )
        assert k.denominator % 2 and k.numerator % 8 in (2, 4, 6)
    for x in range(1, 10):
        h = 8 * x**3 - 8 * x * x + 1
        num = 4 * x * x * (2 * x - 3)
        w = 16 * x**3 - 12 * x * x - 4 * x - 1
        val = -(num + 2 * x * x * h) + 2 * x * (h - 2 * num) * (1 - x)
        assert val**2 == (2 * x * w) ** 2
    print("Mixed-branch product congruences and fourth-power identity passed.")


if __name__ == "__main__":
    check_curves()
    check_products()
    check_mixed()
    check_signs()
