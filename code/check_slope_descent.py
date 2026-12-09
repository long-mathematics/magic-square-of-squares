"""Certify genus-two Jacobian rank upper bounds for twelve rational offset ratios.

Run with Python 3.8 or later. The integer indices select six roots from the
nine sorted offsets. At each place the program generates enough explicit
divisor classes to fill the local Kummer image. It then computes the global
intersection of their inverse images by binary linear algebra.
"""
from functools import reduce
from itertools import combinations
from math import prod
from operator import xor


CASES = {
    (3, 86): ((0, 1, 2, 4, 7, 8), 1),
    (19, 60): ((0, 1, 2, 4, 7, 8), 1),
    (26, 51): ((0, 1, 2, 3, 4, 6), 1),
    (29, 65): ((0, 1, 3, 5, 7, 8), 0),
    (29, 94): ((1, 2, 3, 5, 6, 7), 0),
    (33, 97): ((1, 2, 3, 5, 6, 7), 0),
    (38, 63): ((0, 1, 2, 6, 7, 8), 0),
    (41, 60): ((0, 1, 2, 6, 7, 8), 0),
    (53, 85): ((0, 1, 2, 3, 4, 7), 1),
    (60, 71): ((0, 1, 2, 3, 5, 7), 1),
    (60, 79): ((0, 1, 2, 3, 7, 8), 1),
    (80, 97): ((1, 2, 3, 5, 6, 7), 0),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def quintic_roots(branches):
    """Move the first branch to infinity and translate the smallest new root to zero."""
    differences = [branches[0] - r for r in branches[1:]]
    D = prod(differences)
    roots = [-D // d for d in differences]
    return tuple(a - min(roots) for a in roots)


def prime_divisors(n):
    n = abs(n)
    factors = set()
    p = 2
    while p * p <= n:
        if n % p == 0:
            factors.add(p)
            while n % p == 0:
                n //= p
        p = 3 if p == 2 else p + 2
    if n > 1:
        factors.add(n)
    return factors


def square_class(n, p):
    """Encode a local squareclass in one, two or three bits according to its place."""
    require(n != 0, 'zero has no squareclass')
    if p == -1:
        return int(n < 0)
    parity = 0
    while n % p == 0:
        n //= p
        parity ^= 1
    if p == 2:
        # The two unit characters are (-1)^((u-1)/2) and (-1)^((u^2-1)/8).
        return parity | (int(n % 4 == 3) << 1) | (int(n % 8 in (3, 5)) << 2)
    return parity | (int(pow(n % p, (p - 1) // 2, p) == p - 1) << 1)


class BinaryBasis:
    def __init__(self):
        self.pivots = {}

    def reduce(self, value):
        for j in sorted(self.pivots, reverse=True):
            if value & (1 << j):
                value ^= self.pivots[j]
        return value

    def add(self, value):
        reduced = self.reduce(value)
        if reduced:
            self.pivots[reduced.bit_length() - 1] = reduced


def sample_abscissas(roots, p):
    """Try branch points, then integers in a bounded collection of root disks."""
    yield from roots
    if p < 0:
        return
    depth = 1
    for a, b in combinations(roots, 2):
        delta, level = b - a, 0
        while delta % p == 0:
            delta //= p
            level += 1
        depth = max(depth, level + 1)
    digits = 3 if p == 2 else 1
    for k in range(depth + digits + 1):
        for root in roots:
            for unit in range(1, min(p**digits, 60)):
                if unit % p:
                    yield root + unit * p**k


def local_basis(roots, p, width):
    """The fifth squareclass is determined by the first four."""
    basis = BinaryBasis()
    expected = 2 if p == -1 else 6 if p == 2 else 4
    for x in sample_abscissas(roots, p):
        factors = [x - r for r in roots]
        if x in roots:
            j = roots.index(x)
            factors[j] = prod(a for a in factors if a != 0)
        data = [square_class(a, p) for a in factors]
        if reduce(xor, data) != 0:
            continue
        basis.add(sum(a << (i * width) for i, a in enumerate(data[:4])))
        if len(basis.pivots) == expected:
            return basis
    raise ValueError(f'local basis incomplete at {p}')


def rank_bound(branches):
    return rank_bound_for_roots(quintic_roots(branches))


def rank_bound_for_roots(roots):
    """Bound the rank for the split monic quintic with these five roots."""
    support = {-1, 2}
    for a, b in combinations(roots, 2):
        support.update(prime_divisors(b - a))
    places = sorted(support)
    # Each column represents one generator of S-units in one of four coordinates.
    columns = [0] * (4 * len(places))
    offset = 0
    for p in places:
        width = 1 if p == -1 else 3 if p == 2 else 2
        basis = local_basis(roots, p, width)
        for i, unit in enumerate(places):
            local = square_class(unit, p)
            for j in range(4):
                remainder = basis.reduce(local << (j * width))
                columns[4 * i + j] |= remainder << offset
        offset += 4 * width
    constraints = BinaryBasis()
    for col in columns:
        constraints.add(col)
    dim = len(columns) - len(constraints.pivots)
    return len(columns), len(constraints.pivots), dim - 4


def main():
    for (u, v), (indices, expected) in sorted(CASES.items()):
        available = sorted({0, u, -u, v, -v, u + v, -u - v, u - v, v - u})
        require(len(available) == 9 and len(set(indices)) == 6, 'invalid subset')
        branches = tuple(available[i] for i in indices)
        generators, constraints, upper = rank_bound(branches)
        require(upper == expected and 0 <= upper <= 1, 'unexcluded rank')
        print(f'{u}:{v} {branches}, {generators} global generators, '
              f'{constraints} independent constraints, rank <= {upper}.')


if __name__ == '__main__':
    main()
