"""Uniform inequalities for three prime groups and a single intermediate entry.

Run with python3 code/check_small_intermediate.py. See the companion note for
the affine coefficient encoding and the interpretation of the intervals.
"""

from fractions import Fraction
from itertools import product
from math import gcd

from audit_schwarz_p2qr import impossible
from check_p3qr import unsigned_bounds, weighted_signatures


WIDTH = 64
UNIQUE_ROWS = ((-1, 1, -1, 0), (-1, 1, 1, -1))
OTHER_ROWS = {
    ((-1, 0, 1, -1), (-1, 1, -1, 1)),
    ((-1, 0, 1, 1), (-1, 1, -1, 1)),
}
EXCEPTIONAL_ROW = (-WIDTH, -WIDTH, -WIDTH, -1)


def coefficients(value):
    """Recover A,B from 64*A+B. Every inequality has |B| <= 8."""
    slope = (value + WIDTH // 2) % WIDTH - WIDTH // 2
    assert abs(slope) <= 8
    return (value - slope) // WIDTH, slope


def interval_bounds(bounds, upper):
    """Use X=P^k, Q, R and 0 < m/k <= upper."""
    result = set()
    for (x, y, z), rhs, strict in bounds:
        if strict:
            a, b = coefficients(x)
            low = min(Fraction(a), a + b * upper)
            den = low.denominator
            result.add(((low.numerator, den*y, den*z), rhs**den, True))
        else:
            # The floor on P transfers to P^k, where k >= ceil(1/upper).
            kmin = -(-upper.denominator // upper.numerator)
            result.add(((x, y, z), rhs**kmin if x else rhs, False))
    return result


def half_interval_bounds(bounds):
    """Use X=P^(k-2m), Y=P^m, Q, R, with 0 < 2m < k."""
    result = set()
    for (x, y, z), rhs, strict in bounds:
        if strict:
            a, b = coefficients(x)
            result.add(((a, 2*a+b, y, z), rhs, True))
        elif x:
            result.add(((-1, 0, 0, 0), rhs, False))
            result.add(((0, -1, 0, 0), rhs, False))
        else:
            result.add(((0, 0, y, z), rhs, False))
    return result


def impossible_four(bounds):
    """Eliminate the R variable exactly, then use the three-variable routine."""
    positive = [c for c in bounds if c[0][-1] > 0]
    negative = [c for c in bounds if c[0][-1] < 0]
    reduced = {(a[:-1], b, s) for a, b, s in bounds if not a[-1]}
    for (a, left, s), (b, right, t) in product(positive, negative):
        divisor = gcd(a[-1], b[-1])
        u, v = -b[-1] // divisor, a[-1] // divisor
        exponents = tuple(u*i + v*j for i, j in zip(a[:-1], b[:-1]))
        rhs = left**u * right**v
        if not any(exponents):
            if rhs < 1 or (rhs == 1 and (s or t)):
                return True
        else:
            reduced.add((exponents, rhs, s or t))
    return impossible(reduced)


def main():
    forms = weighted_signatures(1, WIDTH)
    multi = {m for m in forms if any(0 in row for row in m[1:])}
    assert (len(forms), len(multi)) == (134, 120)
    inputs = {m: unsigned_bounds(m, (WIDTH, 1, 1)) for m in multi}
    expected = {(EXCEPTIONAL_ROW, *UNIQUE_ROWS)}
    for upper in (Fraction(1, 3), Fraction(5, 11)):
        survivors = {m for m, b in inputs.items()
                     if not impossible(interval_bounds(b, upper))}
        assert survivors == expected
        print(f"0 < m/k <= {upper}: exactly one matrix passes interval bounds.")
    # These three integer exponent vectors give P^(2k-6m) < 8.
    bounds = inputs[next(iter(expected))]
    for v in ((4*WIDTH-4, -2, -2), (-2, -2, 2), (-2*WIDTH, 4, 0)):
        assert (v, Fraction(2), True) in bounds

    survivors = {m for m, b in inputs.items()
                 if not impossible_four(half_interval_bounds(b))}
    assert survivors == expected | {(EXCEPTIONAL_ROW, *rows) for rows in OTHER_ROWS}
    print("0 < m/k < 1/2: exactly three matrices pass the four-variable bounds.")


if __name__ == "__main__":
    main()
