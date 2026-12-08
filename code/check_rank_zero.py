"""Elementary checks for notes/rank-three-zero.md. No external dependencies."""

from fractions import Fraction
from math import gcd


def valuation(n, p):
    assert n
    v = 0
    while n % p == 0:
        v += 1
        n //= p
    return v


def multiply(u, v):
    x, y = u
    a, b = v
    return x * a - y * b, x * b + y * a


def without(n, p):
    return abs(n) // p ** valuation(n, p)


def check_vector(r, s):
    d = r * r + s * s
    v = (Fraction(r * r - s * s, d), Fraction(2 * r * s, d))
    powers = [(Fraction(1), Fraction(0))]
    for j in range(1, 46):
        powers.append(multiply(powers[-1], v))
        c, z = powers[-1]
        assert c.denominator == z.denominator == d**j
        assert c.numerator % 2 == 1
        assert valuation(z.numerator, 2) == valuation(2 * r * s, 2) + valuation(j, 2)
    for j in range(1, 46):
        for m in range(1, 22, 2):
            if gcd(m, j) == 1:
                assert gcd(powers[m][1].numerator, powers[j][0].numerator) == 1
    for k in range(1, 16, 2):
        c, z = powers[k]
        f = 4 * c * c - 1
        g = 4 * c * c - 3
        assert powers[3 * k] == (c * g, z * f)
        assert f.denominator == g.denominator == d ** (2 * k)
        assert f.numerator % 8 == 3 and g.numerator % 8 == 1
        assert gcd(without(f.numerator, 3), z.numerator) == 1
        assert gcd(without(g.numerator, 3), c.numerator) == 1
        for m in range(1, 22):
            if gcd(m, 3 * k) != 1:
                continue
            t = powers[m][1].numerator
            assert gcd(without(f.numerator, 3), t) == 1
            assert gcd(without(g.numerator, 3), t) == 1
            if f.numerator % 3 == 0:
                assert valuation(t, 3) < valuation(powers[3 * k][1].numerator, 3)


def check_curves():
    # Both sides have degree at most three, so four evaluations suffice.
    for z in range(4):
        x = 2 * z - 1
        assert x * (x - 1) * (x + 1) == 4 * (1 - z) * z * (1 - 2 * z)
        x = 4 * z
        assert x * (x - 1) * (x - 4) == 16 * z * (1 - z) * (1 - 4 * z)


if __name__ == "__main__":
    check_curves()
    examples = [(r, s) for r in range(2, 23) for s in range(1, r)
                if gcd(r, s) == 1 and (r + s) % 2]
    for pair in examples:
        check_vector(*pair)
    print(f"Two elliptic identities and {len(examples)} rational unit vectors checked.")
