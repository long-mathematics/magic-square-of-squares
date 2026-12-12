"""Verify the finite part of notes/balanced-directions.md using only Python."""
from itertools import combinations, permutations, product
from math import prod


def determinant(matrix):
    return sum((-1)**sum(p[i] > p[j] for i, j in combinations(range(4), 2))
               * prod(row[col] for row, col in zip(matrix, p))
               for p in permutations(range(4)))


# Each relation omits the coordinate with its own index.
RELATIONS = ((0, -2, 1, -1), (-2, 0, 1, 1), (1, -1, 0, -1), (1, 1, -1, 0))
LABELS = ((1, 0), (0, 1), (1, 1), (1, -1))


def triple(s, t):
    # Reverse the representative of t if necessary so only one sign differs.
    if sum(x != y for x, y in zip(s, t)) == 3:
        t = tuple(-y for y in t)
    j, = [i for i in range(4) if s[i] != t[i]]
    return tuple(x*y for x, y in zip(s, RELATIONS[j]))


def quadratic(u, v, a, b):
    return sum((sum(u)*y + sum(v)*x)*(i*a + j*b)**2
               for x, y, (i, j) in zip(u, v, LABELS))


def check():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    for j, row in enumerate(RELATIONS):
        assert row[j] == 0 and row.count(0) == 1
        assert all(sum(d*t[i] for d, t in zip(row, LABELS)) == 0 for i in (0, 1))
    rows = [(1,)+v for v in product((1, -1), repeat=3)]
    halves = [[v for v in rows if prod(v) == sign] for sign in (1, -1)]
    dependent = zero = tested = 0
    for (s, t), (u, v) in product(*(combinations(H, 2) for H in halves)):
        box = s, t, u, v
        if not determinant(box):
            columns = list(zip(*box))
            assert any(abs(sum(a*b for a, b in zip(x, y))) == 4
                       for x, y in combinations(columns, 2))
            dependent += 1
            continue
        matchings = [(triple(s, u), triple(t, v)), (triple(s, v), triple(t, u))]
        if any(not sum(L) for pair in matchings for L in pair):
            zero += 1
            continue
        for a, b in product(range(16), repeat=2):
            if (a | b) & 1:
                assert any(quadratic(L, M, a, b) % 16 for L, M in matchings)
        tested += 1
    assert (dependent, zero, tested) == (12, 11, 13)
    print(f'36 balanced sets: {dependent} dependent, {zero} zero constant, '
          f'{tested} eliminated modulo 16 on all 192 primitive residue pairs.')


if __name__ == '__main__':
    check()
