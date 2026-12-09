"""Certify the genus-seven rank lower bound on the conic parameter s = 1/21."""

from fractions import Fraction
from math import isqrt, prod

from check_slope_descent import BinaryBasis, require, square_class


def check_point(roots, x):
    value = Fraction(prod(x - root for root in roots))
    require(value >= 0, "point has negative squared ordinate")
    require(isqrt(value.numerator)**2 == value.numerator and
            isqrt(value.denominator)**2 == value.denominator,
            "squared ordinate is not a rational square")


def kummer_value(roots, x, index):
    root = roots[index]
    if root == x:
        return prod(root - other for other in roots if other != root)
    return x - root


def main():
    a = Fraction(9240, 48841)
    s = Fraction(1, 21)
    require(a == 4*s*(1-s*s)/(1+s*s)**2, "unexpected axial parameter")
    D, A = a.denominator, a.numerator

    # x = D*T on the genus-two quintic, whose leading coefficient is one.
    require(isqrt(D)**2 == D, "scaling would twist the quintic")
    roots = sorted((-D, -D-A, -D+A, D-A, D+A))
    points = [*roots[:4], 0, -33329]
    genus_two = BinaryBasis()
    for x in points:
        check_point(roots, x)
        vector = 0
        for index in range(4):
            value = kummer_value(roots, x, index)
            for prime in (2, 7, 13, 193, 277):
                vector = (vector << 3) | square_class(value, prime)
        genus_two.add(vector)
    require(len(genus_two.pivots) == 6, "genus-two lower bound failed")

    # Affine change x = D²*(X+1)/16 + 3557400 on E2; its slope is (D/4)².
    roots = (-58190055, 3557400, 54632655)
    base_roots = (-1, -(1-a)**2, -(1+a)**2)
    mapped = sorted(Fraction(D*D, 16)*(x+1)+3557400 for x in base_roots)
    require(mapped == list(roots), "incorrect elliptic model change")
    points = [roots[0], roots[1], -20517420, -1778700, 94799320,
              Fraction(123027116905, 841)]
    elliptic = BinaryBasis()
    for x in points:
        check_point(roots, x)
        value = Fraction(kummer_value(roots, x, 0))
        # The numerator times the denominator represents the same squareclass.
        representative = value.numerator * value.denominator
        vector = 0
        for prime in (2, 3, 5, 7, 193, 277):
            vector = (vector << 1) | (square_class(representative, prime) & 1)
        elliptic.add(vector)
    require(len(elliptic.pivots) == 6, "elliptic lower bound failed")

    print("Six independent genus-two Kummer classes: rank >= 2.")
    print("Six independent elliptic Kummer classes: rank >= 4.")
    print("Genus-seven Jacobian rank >= 2*2 + 4 = 8 at a = 9240/48841.")


if __name__ == "__main__":
    main()
