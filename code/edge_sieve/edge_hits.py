#!/usr/bin/env python3
"""Convert exponent lists to honest integer offsets or check exact solutions."""
from functools import cache
from math import isqrt, prod, gcd
from sys import argv, stdin

@cache
def prime_gaussian(p):
    for x in range(1, isqrt(p)+1, 2):
        y = isqrt(p-x*x)
        if x*x+y*y == p:
            return x, y
    raise ValueError(p)

def offset(factors, which):
    a, b = 1, 0
    for p, k, c, d in factors:
        n = (c, d)[which]
        x, y = prime_gaussian(p)
        for m in range(2*k):
            z = y if m < k+n else -y
            a, b = a*x-b*z, a*z+b*x
    return abs(2*a*b)

def decode(fields):
    e, *data = map(int, fields)
    assert data and len(data) % 4 == 0
    factors = list(zip(*[iter(data)]*4, strict=True))
    assert len({p for p, *_ in factors}) == len(factors)
    assert prod(p**k for p, k, *_ in factors) == e
    assert all(max(abs(c), abs(d)) == k for _, k, c, d in factors)
    c, d = sorted(offset(factors, j) for j in range(2))
    assert 0 < c < d < e*e and (c+d)%2 == 0
    return e, c, d

def exact(e, c, d):
    a, b = (c+d)//2, (c-d)//2
    cells = [e*e+t for t in (a, -c, b, -d, 0, d, -b, c, -a)]
    roots = list(map(isqrt, cells))
    if len(set(cells)) == 9 and gcd(*roots)==1 and all(x*x==y for x,y in zip(roots,cells)):
        print("solution", e, *roots)

if __name__ == "__main__":
    count = 0
    for line in stdin:
        parts = line.split()
        if parts and parts[0]=="hit":
            count += 1
            q = decode(parts[1:])
            if "--offsets" in argv:
                print(*q)
            else:
                exact(*q)
    if "--offsets" not in argv:
        print("checked", count)
