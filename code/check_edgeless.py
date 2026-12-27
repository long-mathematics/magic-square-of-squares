"""All sixteen oriented rows with empty graphs. Standard Python 3."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt, prod

assert __debug__, "Run with assertions enabled"
signs = [(1,)+s for s in product((1, -1), repeat=3)]
rows = [(-1, -1, 1, 0), (-1, 1, 0, 1), (2, 0, -1, -1), (0, 2, -1, 1)]


def insert(basis, bits):
    while bits:
        lead = bits.bit_length()
        if lead not in basis:
            basis[lead] = bits
            return
        bits ^= basis[lead]


def symbol_rank(numbers):
    # All classes are rational. -1 is trivial over K, so use split primes.
    basis = {}
    for p in range(5, 10000, 4):
        if any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        if any(x % p == 0 for x in numbers):
            continue
        insert(basis, sum(1 << j for j, x in enumerate(numbers)
                          if pow(x, (p-1)//2, p) == p-1))
        if len(basis) == len(numbers):
            return p
    raise AssertionError("Not enough characters")


def valuation_rank(numbers):
    basis = {}
    for p in range(2, 100):
        if any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        bits = 0
        for j, x in enumerate(numbers):
            while x % p == 0:
                x //= p
                bits ^= 1 << j
        insert(basis, bits)
    for j, x in enumerate(numbers):
        for i, y in enumerate(numbers):
            if i == j:
                continue
            while (d := gcd(x, y)) > 1:
                x //= d
        if isqrt(x)**2 != x:  # some prime occurs oddly only here
            insert(basis, 1 << j)
    return len(basis)


def residues(m, s):
    V = [Q(s[j])*prod(Q(m-l, m+l)**4 for l, r in enumerate(signs, 1)
                   if s[j] != r[j]) for j in range(4)]
    result = []
    for row in rows:
        indices = [j for j in range(4) if row[j]]
        for j, k in combinations(indices, 2):
            i, = set(indices)-{j, k}
            result.append(row[i]*(row[j]*V[j]+row[k]*V[k]))
        result.append(sum(row[j]*V[j] for j in indices)
                      *sum(row[j]/V[j] for j in indices))
    return result


def direct(m, s):
    # Independent leading coefficients, expanding Z_j at u=i*m
    # in the real local parameter u/i - m.
    Z = [Q(2*m)**(-s[j])*prod(Q(m-l, m+l)**r[j]
         for l, r in enumerate(signs, 1) if l != m) for j in range(4)]
    out = []
    for row in rows:
        indices = [j for j in range(4) if row[j]]
        for flip in list(reversed(indices))+[None]:
            sigma = [-a if j == flip else a for j, a in enumerate(s)]
            coeff = Q(1)
            for sign in (1, -1):
                powers = {j: 2*sign*sigma[j]*s[j] for j in indices}
                coeff *= sum(row[j]*sigma[j]*Z[j]**(2*sign*sigma[j])
                             for j in indices if powers[j] == min(powers.values()))
            out.append(coeff)
    return out


def check():
    moments = [sum(m*sum(a*b for a, b in zip(s, row))
               for m, s in enumerate(signs, 1)) for row in rows]
    assert moments == [-28, -56, 84, -28]
    for m, s in enumerate(signs, 1):
        r = residues(m, s)
        assert len(r) == 16 and all(r)
        for a, b in zip(r, direct(m, s), strict=True):
            z = a/b
            w = abs(z.numerator*z.denominator)
            assert w and isqrt(w)**2 == w
        numbers = [abs(x.numerator*x.denominator) for x in r]+[2]
        assert valuation_rank(numbers) == 17
        print(m, "rank 17 by valuations and split primes through", symbol_rank(numbers))


if __name__ == "__main__":
    check()
