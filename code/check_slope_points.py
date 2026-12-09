"""Verify rational points giving rank jumps on specialized slope curves."""

from fractions import Fraction
from itertools import combinations
import json
from math import gcd, isqrt, prod
from pathlib import Path

from check_slope_descent import BinaryBasis, square_class


def quartic_model(branches):
    """Return the two positive roots in a scaled model y^2=x(x-a)(x-b)."""
    differences = [branches[0] - b for b in branches[1:]]
    factor = prod(differences)
    roots = sorted(-factor // d for d in differences)
    a, b = roots[1] - roots[0], roots[2] - roots[0]
    common = gcd(a, b)
    for n in range(2, isqrt(common) + 1):
        square = n*n
        while common % square == 0:
            a //= square
            b //= square
            common //= square
    return a, b


def add(p, q, a, b):
    if p is None:
        return q
    if q is None:
        return p
    x, y = p
    z, w = q
    if x == z and y == -w:
        return None
    if x == z:
        slope = (3*x*x - 2*(a+b)*x + a*b) / (2*y)
    else:
        slope = (w-y) / (z-x)
    new_x = slope*slope + a + b - x - z
    return new_x, slope*(x-new_x)-y


def check_elliptic_points():
    u, v = 237, 317
    cells = sorted({0, u, -u, v, -v, u-v, v-u, u+v, -u-v})
    models = [quartic_model(quartet) for quartet in combinations(cells, 4)]
    records = json.loads(Path(__file__).with_name("slope-points-237-317.json").read_text())
    assert len(models) == 126 and len(set(models)) == len(records) == 54
    assert set(models) == {(a, b) for a, b, x, y in records}
    for a, b, x, y in records:
        x, y = Fraction(x), Fraction(y)
        assert y*y == x*(x-a)*(x-b)
        p = x, y
        multiple = add(p, add(p, p, a, b), a, b)
        for _ in range(3):
            multiple = add(multiple, multiple, a, b)
        assert multiple is not None  # [24] annihilates all possible rational torsion.
    print("237:317 has positive rank on all 126 four-entry quotients.")


def check_jump(u, v, edge, x, y, places, max_order=None):
    branches = sorted([0, edge, u+v, -u-v, v-u, u-v])
    assert y*y == prod(x-r for r in branches)
    differences = [branches[0]-r for r in branches[1:]]
    factor = prod(differences)
    roots = [-factor // d for d in differences]
    rows = []
    for root in roots:
        row = [root-b for b in roots]
        row[row.index(0)] = prod(value for value in row if value)
        rows.append(row)
    rows.append([-b for b in roots])  # A sextic point at infinity has z=0.
    den = x - branches[0]
    # Multiply each affine coordinate z-b by den^2 to remove its denominator.
    rows.append([(factor-b*den)*den for b in roots])
    basis = BinaryBasis()
    largest_order = 0
    for row in rows:
        bits = 0
        for value in row[:4]:
            value = Fraction(value)
            assert value
            representative = value.numerator * value.denominator
            for place in places:
                bits = (bits << 3) | square_class(representative, place)
            if max_order is not None:
                assert value.denominator == 1
                n, order = value.numerator, 0
                while n % 17 == 0:
                    n //= 17
                    order += 1
                largest_order = max(largest_order, order)
        basis.add(bits)
    assert len(basis.pivots) == 6
    if max_order is not None:
        assert largest_order == max_order


def check_genus_two_jumps():
    check_jump(26, 51, 26, Fraction(-25, 3), Fraction(824000, 27), (-1, 2))
    check_jump(26, 51, 51, 27, 18720, (-1, 2))
    m = Fraction(1, 9)
    f, g = 1-2*m-m*m, 1+m*m
    u = Fraction(6561, 4) * (2*f*f-g*g)
    v = Fraction(6561, 4) * (3*g*g-2*f*f)
    assert (u, v) == (241, 3121)
    check_jump(241, 3121, 241, 3844, 17658216528, (-1, 17), 0)
    check_jump(241, 3121, 3121, 9604, 650383791792, (-1, 17), 1)
    print("Both midpoint Jacobians have rank at least two at 26:51 and 241:3121.")
    print("The 17-adic certificate at 241:3121 persists modulo 17^2.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    check_elliptic_points()
    check_genus_two_jumps()
