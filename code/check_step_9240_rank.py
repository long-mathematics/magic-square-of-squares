"""Verify the 2-Selmer dimension and a nontrivial Cassels pairing for E1.

Run with Python 3.9+ from the repository root. All arithmetic is exact.
"""

from fractions import Fraction
from functools import reduce
from itertools import combinations
from math import gcd, isqrt, prod
from operator import xor

from check_slope_descent import BinaryBasis, require, sample_abscissas, square_class


ROOTS = (-121988985002231655, -25154205509248200, 147143190511479855)
PLACES = (-1, 2, 3, 5, 7, 11, 13, 17, 193, 199, 241, 277, 44221)
D = (554, -831, -6)
H = (858, -55, -390)

# Coefficients in (t, u_j, u_k) on the conic omitting u_i.
TANGENTS = ((-988833961885, -26869, 6266), (78957093215, -139, 3324),
            (2942552305, 36, 269))

# At each prime these give X, t and approximations to u_i, where
# d_i*u_i^2 = X - r_i*t^2. The verifier proves the precision by Hensel's lemma.
LOCAL_POINTS = {
    2: (57, 1, -780, 545, -499),
    3: (6, 1, -6, -11, 7),
    5: (1, 5, 12, 2, 2),
    7: (1, 7, -6, -5, -20),
    11: (1, 11, 49, -30, 25),
    13: (2, 1, 4, 6, 3),
    17: (4, 1, 1, 8, 2),
    193: (1, 193, -15958, 12445, -8477),
    199: (0, 1, 70, 99, 94),
    241: (1, 241, 42, 92, 47),
    277: (-121988985002229993, 1, -7903, -36432, 4811),
    44221: (0, 1, 12679, 16948, 19720),
}


def valuation(n, p):
    if not n:
        return float("inf")
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def check_model():
    a = Fraction(9240, 48841)
    old_roots = (1 / (1+a)**2, 1, 1 / (1-a)**2)
    scale = Fraction(2300065681, 4)
    shift = Fraction(-5692769425061964961, 16)
    require(tuple(scale**2*x + shift for x in old_roots) == ROOTS,
            "change of Weierstrass model failed")
    for p in PLACES[1:]:
        require(all(p % q for q in range(2, isqrt(p)+1)), "composite place")
    for r, s in combinations(ROOTS, 2):
        delta = s-r
        for p in PLACES[1:]:
            while delta % p == 0:
                delta //= p
        require(delta == 1, "missing bad prime")
    for i, tangent in enumerate(TANGENTS):
        j, k = (i+1) % 3, (i+2) % 3
        diagonal = (ROOTS[j]-ROOTS[k], D[j], -D[k])
        # The dual conic equation says this line is tangent at a rational point.
        require(gcd(*tangent) == 1 and
                sum(Fraction(v*v, c) for v, c in zip(tangent, diagonal)) == 0,
                "invalid primitive tangent")


def local_image(p, width):
    expected = 1 if p == -1 else 3 if p == 2 else 2
    basis = BinaryBasis()
    for x in sample_abscissas(ROOTS, p):
        factors = [x-r for r in ROOTS]
        if x in ROOTS:
            factors[ROOTS.index(x)] = prod(v for v in factors if v)
        classes = [square_class(v, p) for v in factors]
        if reduce(xor, classes) == 0:
            basis.add(classes[0] | (classes[1] << width))
        if len(basis.pivots) == expected:
            return basis
    raise ValueError(f"incomplete Kummer image at {p}")


def check_selmer():
    for d in (D, H):
        require(prod(d) == isqrt(prod(d))**2, "invalid squareclass triple")
        for entry in d:
            reduced = abs(entry)
            for p in PLACES[1:]:
                while reduced % p == 0:
                    reduced //= p
            require(reduced == 1, "squareclass outside the allowed support")
    columns = [0] * (2*len(PLACES))
    offset = 0
    for p in PLACES:
        width = 1 if p == -1 else 3 if p == 2 else 2
        basis = local_image(p, width)
        for d in (D, H):
            image = square_class(d[0], p) | (square_class(d[1], p) << width)
            require(basis.reduce(image) == 0, "pairing input fails local test")
        for i, prime in enumerate(PLACES):
            for coord in (0, 1):
                image = square_class(prime, p) << (coord*width)
                columns[2*i+coord] |= basis.reduce(image) << offset
        offset += 2*width
    constraints = BinaryBasis()
    for column in columns:
        constraints.add(column)
    require(len(columns) == 26 and len(constraints.pivots) == 21,
            "unexpected Selmer constraints")


def hilbert(a, b, p):
    if p < 0:
        return -1 if a < 0 and b < 0 else 1
    v, w = valuation(a, p), valuation(b, p)
    u, t = a // p**v, b // p**w
    if p == 2:
        parity = ((u-1)//2)*((t-1)//2) + v*((t*t-1)//8) + w*((u*u-1)//8)
    else:
        parity = v*w*((p-1)//2) + w*(pow(u, (p-1)//2, p) != 1)
        parity += v*(pow(t, (p-1)//2, p) != 1)
    return -1 if parity % 2 else 1


def finite_pairing(p, row):
    X, t, *u = row
    precision = []
    for r, d, estimate in zip(ROOTS, D, u):
        # Hensel at estimate gives a square root of (X-r*t²)/d at this precision.
        residual = valuation(d*estimate**2 - (X-r*t*t), p) - valuation(d, p)
        slope = valuation(2*estimate, p)
        require(residual > 2*slope, f"Hensel lifting failed at {p}")
        precision.append(residual - slope)
    value = 1
    for i, (constant, left, right) in enumerate(TANGENTS):
        j, k = (i+1) % 3, (i+2) % 3
        approx = constant*t + left*u[j] + right*u[k]
        digits = min(precision[j] + valuation(left, p),
                     precision[k] + valuation(right, p))
        require(approx and digits >= valuation(approx, p) + (3 if p == 2 else 1),
                f"tangent value has insufficient precision at {p}")
        value *= hilbert(approx, H[i], p)
    return value


def real_pairing():
    # Positive real roots on the intersection. Unit-width rational enclosures
    # are already adequate to certify all three tangent signs.
    X = (ROOTS[0] + ROOTS[1]) // 2
    floors = [isqrt((X-r) // d) for r, d in zip(ROOTS, D)]
    value = 1
    for i, (c, left, right) in enumerate(TANGENTS):
        approx = c + left*floors[(i+1) % 3] + right*floors[(i+2) % 3]
        require(abs(approx) > abs(left) + abs(right), "uncertain real sign")
        value *= hilbert(approx, H[i], -1)
    return value


def main():
    check_model()
    check_selmer()
    require(set(LOCAL_POINTS) == set(PLACES[1:]), "missing local evaluation")
    signs = {-1: real_pairing()}
    signs.update((p, finite_pairing(p, row)) for p, row in LOCAL_POINTS.items())
    require([p for p in PLACES if signs[p] < 0] == [2, 11, 13],
            "unexpected local Cassels symbols")
    print("26 global generators, 21 conditions: 2-Selmer dimension 5.")
    print("Negative local Cassels factors at 2, 11, 13. Global pairing = -1.")
    print("Full rational 2-torsion and pairing rank >= 2 give Selmer corank <= 1.")


if __name__ == "__main__":
    main()
