#!/usr/bin/env python3
"""Generate the projective lines in notes/square-gcd-sieve.md.

The square test is literal, including zero. No sign-orbit or distribution
assumption enters the computation. With --small emit a smaller test instance
and enumerate its survivors directly, reporting them on stderr.
"""
from itertools import product
from math import gcd, isqrt
import sys

PREFIX = (7, 13, 23, 233, 19, 43, 41, 3, 137, 31, 47)
TRIPLES = ((1, 4, 7), (3, 4, 5), (0, 4, 8), (2, 4, 6),
           (0, 1, 2), (6, 7, 8), (0, 3, 6), (2, 5, 8))


def directions(p):
    """Return directions [1:j], with j=p denoting [0:1]."""
    lines = [(1, j) for j in range(p)] + [(0, 1)]
    roots = [[] for _ in range(p)]
    for i in range(p):
        roots[i*i % p].append(i)
    squares = {i*i % p for i in range(p)}

    def feasible(x, y, h, k):
        # Gaussian products (x+i*y)(h+i*k) and (x+i*y)(h-i*k)
        e = (x*x+y*y)*(h*h+k*k) % p
        m, n = (x*h-y*k) % p, (y*h+x*k) % p
        u, v = (x*h+y*k) % p, (y*h-x*k) % p
        am, ap = (m*m-n*n-2*m*n) % p, (m*m-n*n+2*m*n) % p
        bm, bp = (u*u-v*v-2*u*v) % p, (u*u-v*v+2*u*v) % p
        E = e*e % p
        a, b = (ap*ap-E) % p, (bp*bp-E) % p
        if E == a == b == 0:
            return False
        corners = ((E-a-b) % p, (E-a+b) % p, (E+a-b) % p, (E+a+b) % p)
        if any(c not in squares for c in corners):
            return False
        for mm, mp, pm, pp in product(*(roots[c] for c in corners)):
            z = (mm, am, mp, bm, e, bp, pm, ap, pp)
            for left, mid, right in TRIPLES:
                t, s = 2*z[mid], z[left]+z[right]
                if (t+s) % p not in squares or (t-s) % p not in squares:
                    break
            else:
                return True
        return False

    answer = [j for j, (x, y) in enumerate(lines)
              if any(feasible(x, y, h, k) for h, k in lines)]
    assert 0 in answer and p in answer
    assert set(answer) == {p-j for j in answer}
    return answer


def main():
    small = sys.argv[1:] == ["--small"]
    if not small and sys.argv[1:]:
        raise SystemExit("usage: python3 code/square_gcd_lines.py [--small]")
    primes = list(PREFIX[:4]) if small else [
        p for p in range(3, 300, 2) if all(p % i for i in range(2, isqrt(p)+1))]
    rows = {p: directions(p) for p in primes}
    order = primes if small else list(PREFIX) + sorted(
        (p for p in primes if p not in PREFIX), key=lambda p: len(rows[p])/(p+1))
    print(len(order))
    for p in order:
        print(p, len(rows[p]), *rows[p])
    if small:
        count = 0
        bound = 10**6
        for x in range(1, isqrt(bound)+1, 2):
            for y in range(4, isqrt(bound-x*x)+1, 4):
                if gcd(x, y) != 1:
                    continue
                if all((y*pow(x, -1, p) % p if x % p else p) in rows[p] for p in order):
                    print("candidate", x, y, x*x+y*y, file=sys.stderr)
                    count += 1
        print("direct", count, file=sys.stderr)


if __name__ == "__main__":
    main()
