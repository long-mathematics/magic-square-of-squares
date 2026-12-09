"""Search the axial two-conic parameter box for square products of the four missing cells.

Run with ordinary Python 3.9+ as python code/check_corner_product_box.py 1100.  Enumeration
uses exact fraction ordering and integers only. The modular filters may retain
false positives. An integer square root tests every surviving product.
"""
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, lcm, prod
from sys import argv

PRIMES = (11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,
          71,73,79,83,89,97,101,103,107,109,113,127,131,137)


def conic_parameters(bound):
    steps = []
    for n in range(2, bound+1):
        for m in range(1, n):
            if (m+n)**2 >= 2*n*n:
                break
            if gcd(m, n) != 1:
                continue
            numerator = 4*m*n*(n*n-m*m)
            denominator = (n*n+m*m)**2
            common = gcd(numerator, denominator)
            steps.append((Fraction(m,n), numerator//common, denominator//common))
    # The step strictly increases on (0,sqrt(2)-1).
    return sorted(steps)


def local_masks(steps, p):
    residues = []
    classes = [0]*(p+1)
    for j, (_, numerator, denominator) in enumerate(steps):
        r = p if denominator%p == 0 else numerator*pow(denominator,-1,p)%p
        residues.append(r)
        classes[r] |= 1 << j
    # An index in class p has a denominator divisible by p. Keep it without
    # imposing a modular condition, including when the first denominator is bad.
    squares = {a*a%p for a in range(p)}
    masks = []
    for u in range(p):
        allowed = classes[p]
        for v in range(p):
            if (1-(u-v)**2)*(1-(u+v)**2) % p in squares:
                allowed |= classes[v]
        masks.append(allowed)
    masks.append((1 << len(steps))-1)
    return residues, masks


def check(bound):
    steps = conic_parameters(bound)
    known_steps = {(a,b) for _, a, b in steps}
    filters = [local_masks(steps,p) for p in PRIMES]
    ceiling = len(steps)
    admissible = tested = found = 0
    for i, (first, a, b) in enumerate(steps):
        # Since U increases, the upper bound 1-U for V decreases.
        while ceiling and steps[ceiling-1][1]*b >= (b-a)*steps[ceiling-1][2]:
            ceiling -= 1
        stop = min(i,ceiling)
        admissible += stop
        common = gcd(a,2*b)
        if 3*a < 2*b and (a//common, 2*b//common) in known_steps:
            admissible -= 1  # V=U/2 gives repeated cells.
        possible = (1 << stop)-1
        for residues, masks in filters:
            possible &= masks[residues[i]]
            if not possible:
                break
        while possible:
            bit = possible & -possible
            possible ^= bit
            second, c, d = steps[bit.bit_length()-1]
            U, V, E = a*d, c*b, b*d
            assert 0 < V < U and U+V < E
            if U == 2*V:
                continue
            C, D = U-V, U+V
            P = (E*E-C*C)*(E*E-D*D)
            tested += 1
            if isqrt(P)**2 == P:
                found += 1
                print('Square product', first, second, U, V, E)
    return len(steps), admissible, tested, found


def direct_check(bound):
    # Use all fractions before reducing and deduplicating. Test every pair
    # directly as a rational square, without modular or interval pruning.
    parameters = {Fraction(m,n) for n in range(1,bound+1)
                  for m in range(1,n) if (m+n)**2 < 2*n*n}
    steps = [4*t*(1-t*t)/(1+t*t)**2 for t in sorted(parameters)]
    admissible = found = 0
    for x, y in combinations(steps,2):
        v, u = min(x,y), max(x,y)
        if u+v >= 1 or u == 2*v:
            continue
        admissible += 1
        product = (1-(u-v)**2)*(1-(u+v)**2)
        if (isqrt(product.numerator)**2 == product.numerator
                and isqrt(product.denominator)**2 == product.denominator):
            found += 1
    return len(steps), admissible, found


def check_gcd_criterion():
    # Exercise the parity argument independently, including positive cases.
    def is_square(n):
        return isqrt(n)**2 == n

    for corners in combinations(range(1, 50, 2), 4):
        if any(gcd(*triple) != 1 for triple in combinations(corners, 3)):
            continue
        overlap = prod(gcd(x, y) for x, y in combinations(corners, 2))
        assert all(map(is_square, corners)) == (is_square(prod(corners)) and is_square(overlap))

    def conic_roots(r):
        return [(1-r*r+sign*2*r)/(1+r*r) for sign in (-1, 1)]

    # These inputs have primitive overlap products 23, 1 and 25.
    for n, k, expected in [(4, 24, 23), (4, 25, 1), (8, 27, 25)]:
        roots = conic_roots(Fraction(1, n)) + conic_roots(Fraction(1, k))
        e = lcm(*(r.denominator for r in roots))
        E = e*e
        A = int(e*roots[1])**2-E
        B = int(e*roots[3])**2-E
        corners = [E+s*A+t*B for s in (-1, 1) for t in (-1, 1)]
        overlap = prod(gcd(x, y) for x, y in combinations(corners, 2))
        assert overlap == gcd(E, A*A-B*B)*gcd(A, E*E-B*B)*gcd(B, E*E-A*A) == expected
        assert prod(corners) == (E*E-A*A-B*B)**2 - 4*A*A*B*B


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    check_gcd_criterion()
    bound = int(argv[1]) if len(argv) > 1 else 1100
    for small in (12, 27, 45):
        nsteps, pairs, _, matches = check(small)
        assert direct_check(small) == (nsteps, pairs, matches)
    counts = check(bound)
    print('Parameters, admissible pairs, integer square tests, square products')
    print(*counts)
    expected = {500: (31529, 119759675, 19, 0),
                1100: (152477, 2807360843, 752, 0)}
    if bound in expected:
        assert counts == expected[bound]
