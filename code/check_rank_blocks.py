"""Exact interpolation certificates for the balanced 1123 elimination.

Run with Python 3. No extra packages are required. The identities checked here
are polynomial, so the degree bounds in the note make finite checks sufficient.
"""

from fractions import Fraction as Q
from itertools import permutations, product


def check(test):
    if not test:
        raise ArithmeticError("polynomial certificate failed")


def equations(x, y, z):
    a, b, c, d = y * z, x * y / z, x * z, x * y
    minus = lambda t: t - 1 / t
    plus = lambda t: t + 1 / t
    return tuple(
        x * y * z * f
        for f in (
            minus(a) + minus(b) - minus(c),
            minus(a) - minus(b) + minus(d),
            plus(a) + plus(b) - 2 - plus(x),
        )
    )


def coefficients(y, z):
    # Recover the three rows in ascending powers of x.
    fm, fp, ft = (equations(Q(x), y, z) for x in (-1, 1, 2))
    for a, b, c in zip(fm, fp, ft):
        linear = (b - a) / 2
        quadratic = (c - b - linear) / 3
        yield b - linear - quadratic, linear, quadratic


def determinant(rows):
    total = 0
    for i, j, k in permutations(range(3)):
        odd = ((i > j) + (j > k) + (i > k)) % 2
        total += (-1) ** odd * rows[0][i] * rows[1][j] * rows[2][k]
    return total


def certify():
    # Degrees in y and z are separately at most 6 on both sides.
    for y, z in product(map(Q, range(2, 9)), repeat=2):
        rows = list(coefficients(y, z))
        expected = (
            -y
            * z
            * (y + 1)
            * (y - z)
            * (z + 1)
            * (y * z - 1)
            * (y * z - 2 * y + 2 * z - 1)
        )
        check(determinant(rows) == expected)

    # Degrees after clearing the substitution are at most (2, 4) in (x, z).
    for x, z in product(map(Q, range(1, 4)), map(Q, range(3, 8))):
        y = (2 * z - 1) / (2 - z)
        first, _, third = equations(x, y, z)
        p = (2 * z - 1) * x * x + 4 * (z + 1) * x - z + 2
        q = (2 * z - 1) * x * x + 4 * (z * z - 1) * x + z * z - 2 * z
        check((2 - z) ** 2 * first == (z - 1) * (z * z - z + 1) * p)
        check((2 - z) ** 2 * third == (z - 1) * (z + 1) * q)
        check(q - p == (z - 2) * (z + 1) * (4 * x + 1))
    print("Verified the determinant and all three elimination identities.")


def sign_normalization():
    for a, b, c, d in product((-1, 1), repeat=4):
        g, sx, sy, sz = a * c * d, a * b, b * c, b * d
        check((sy * sz, sx * sy * sz, sx * sz, sx * sy) == (g * a, g * b, g * c, g * d))
    print("Verified all 16 offset sign assignments.")


if __name__ == "__main__":
    sign_normalization()
    certify()
