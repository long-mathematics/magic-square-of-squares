"""Finite checks for the zero-counting research note. Python 3, standard library."""
from itertools import product
from math import gcd
from check_boundary_ties import LAM, ROWS

assert __debug__, "Run with assertions enabled"


def degrees():
    tests = 0
    for row in LAM:
        support = [i for i, c in enumerate(row) if c]
        for tail in product((1, -1), repeat=2):
            signs = dict(zip(support, (1,) + tail))
            for orientation in (1, -1):
                minima = []
                leading_counts = []
                for s in product((1, -1), repeat=4):
                    orders = [2 * orientation * signs[i] * s[i] for i in support]
                    minima.append(min(orders))
                    leading_counts.append(orders.count(min(orders)))
                assert sorted(minima) == [-2] * 14 + [2] * 2
                assert -sum(minima) == 24
                assert sorted(leading_counts) == [1] * 6 + [2] * 6 + [3] * 4
            tests += 1
    assert tests == 16
    print("16 sign tests, 32 factors, normalized degree 24n per factor")


def cyclotomic():
    # In characteristic zero the numerators below are polynomials
    # of degree at most 3, while Phi_35 has degree 24.
    assert sum(gcd(k, 35) == 1 for k in range(35)) == 24
    for s in product((1, -1), repeat=4):
        for row in LAM:
            coeff = [a * b for a, b in zip(row, s)]
            assert any(coeff) and any(coeff[::-1])  # aligned sums after clearing powers
            for i, weight in enumerate(row):
                if weight:
                    assert sum(c != 0 for j, c in enumerate(coeff) if j != i) == 2
    for order in (35, 7, 5):
        # A signed equality would imply equality of squares.
        assert len({(2 * j) % order for j in range(4)}) == 4
    print("Order 35 and both possible order drops keep the four squares distinct")


def add(x, y):
    return tuple((a + b) % 5 for a, b in zip(x, y))


def scale(n, x):
    return tuple(n * a % 5 for a in x)


def mul(x, y):
    # F_5[t]/(t^3+t+1), ascending powers.
    coeff = [0] * 5
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            coeff[i+j] += a*b
    for k in (4, 3):
        coeff[k-3] -= coeff[k]
        coeff[k-2] -= coeff[k]
    return tuple(a % 5 for a in coeff[:3])


def field125():
    assert all((i**3+i+1) % 5 for i in range(5))
    zero, one = (0, 0, 0), (1, 0, 0)
    field = list(product(range(5), repeat=3))
    squares = {mul(x, x) for x in field}
    fourth = {mul(x, x) for x in squares if x != zero}
    assert (len(squares), len(fourth)) == (63, 31)
    inverse = {x: next(y for y in field if mul(x, y) == one)
               for x in field if x != zero}

    def linear(row, values, omit=None):
        z = zero
        for i, a in enumerate(row):
            if a and i != omit:
                z = add(z, scale(a, values[i]))
        return z

    def passes(v):
        w = [inverse[x] for x in v]
        for row in LAM:
            for i, weight in enumerate(row):
                if weight and scale(weight, linear(row, v, i)) not in squares:
                    return False
            if mul(linear(row, v), linear(row, w)) not in squares:
                return False
        return True

    counts = []
    for s in ROWS:
        choices = [[scale(e, x) for x in fourth] for e in s[1:]]
        # Necessary pair tests with slot 1, used only to reduce enumeration.
        # -1 is square, so -(1+B) serves for 1+B.
        for i, e in enumerate((-1, 2, 2)):
            choices[i] = [x for x in choices[i]
                          if all(add(scale(c, one), scale(-1, x)) in squares
                                 for c in (1, e))]
        hits = [(one,) + v for v in product(*choices) if passes((one,) + v)]
        counts.append(len(hits))
        # Every permitted pair sum is nonzero at each surviving tuple.
        vanishing = []
        for v in hits:
            assert all(linear(row, v, i) != zero
                       for row in LAM for i, a in enumerate(row) if a)
            w = [inverse[x] for x in v]
            assert all(linear(row, w) != zero for row in LAM)
            vanishing.append(tuple(i for i, row in enumerate(LAM)
                                   if linear(row, v) == zero))
        if hits:
            single = (1,) if s[1] == 1 else (0,)
            assert sorted(vanishing) == sorted([single, (0, 1, 2, 3)] * 3)
    assert counts == [0, 0, 6, 6, 0, 6, 0, 6]
    print("F_125, normalized signed tuples in row order:", counts)


if __name__ == "__main__":
    degrees()
    cyclotomic()
    field125()
