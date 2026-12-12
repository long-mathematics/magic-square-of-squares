#!/usr/bin/env python3
"""Project the four partial cases of notes/partial-square-gcd.md."""
from itertools import product
from math import isqrt, prod
import sys

from square_gcd_lines import TRIPLES

# Columns give the eight triples in the order A B C D R- R+ S- S+.
# '1' requires a square gcd. A dash leaves the gcd unrestricted.
CASES = {
    "ab": ("11--1111", [7, 13, 23, 41, 31, 47, 233]),
    "cd": ("--111111", [13, 5, 41, 37, 53, 29, 61, 17]),
    "s":  ("1111111-", [13, 5, 37, 53, 17, 61, 29, 101]),
    "r":  ("11111-11", [5, 17, 13, 31, 193, 37, 29]),
}
EXCEPTIONS = [(5, -12), (1517, 156)]


def project(p, case, fixed=None):
    """Return possible directions of X, or of Y if X is fixed."""
    lines = [(1, j) for j in range(p)] + [(0, 1)]
    roots = [[] for _ in range(p)]
    for j in range(p):
        roots[j*j % p].append(j)
    triples = [t for t, flag in zip(TRIPLES, CASES[case][0]) if flag == "1"]
    inv2 = (p+1)//2

    def feasible(X, Y):
        x, y = X
        h, k = Y
        e = (x*x+y*y)*(h*h+k*k) % p
        E = e*e % p
        m, n = (x*h-y*k) % p, (y*h+x*k) % p
        u, v = (x*h+y*k) % p, (y*h-x*k) % p
        l1, r1 = (m*m-n*n-2*m*n) % p, (m*m-n*n+2*m*n) % p
        l2, r2 = (u*u-v*v-2*u*v) % p, (u*u-v*v+2*u*v) % p
        a, b = (r1*r1-E) % p, (r2*r2-E) % p
        if E == a == b == 0:
            return False
        diagonal = case != "ab"
        if diagonal:
            a, b = (a+b)*inv2 % p, (a-b)*inv2 % p
            free = ((E-a) % p, (E+a) % p, (E-b) % p, (E+b) % p)
        else:
            free = ((E-a-b) % p, (E-a+b) % p, (E+a-b) % p, (E+a+b) % p)
        if any(not roots[c] for c in free):
            return False
        for g, j, f, q in product(*(roots[c] for c in free)):
            if diagonal:
                z = (l1, g, l2, f, e, q, r2, j, r1)
            else:
                z = (g, l1, j, l2, e, r2, f, r1, q)
            for first, mid, last in triples:
                t, s = 2*z[mid], z[first]+z[last]
                if not roots[(t+s) % p] or not roots[(t-s) % p]:
                    break
            else:
                return True
        return False

    if fixed is not None:
        return [j for j, Y in enumerate(lines) if feasible(fixed, Y)]
    return [j for j, X in enumerate(lines) if any(feasible(X, Y) for Y in lines)]


def main(case):
    primes = [p for p in range(3, 700, 2) if all(p % i for i in range(2, isqrt(p)+1))
              and (p < 300 or (case != "ab" and p % 8 == 1))]
    if case == "fixed":
        for x, y in EXCEPTIONS:
            forced = [p for p in primes if set(project(p, "r", (x,y))) <= {0,p}]
            lower = 2*prod(forced)*(x*x+y*y)
            print((x, y), forced, lower)
            assert lower > 10**26
        return
    rows = {p: project(p, case) for p in primes}
    prefix = CASES[case][1]
    order = prefix + sorted((p for p in primes if p not in prefix),
                            key=lambda p: len(rows[p])/(p+1))
    print(len(order))
    for p in order:
        print(p, len(rows[p]), *rows[p])


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in [*CASES, "fixed"]:
        raise SystemExit("usage: python3 code/partial_square_gcd.py ab|cd|r|s|fixed")
    main(sys.argv[1])
