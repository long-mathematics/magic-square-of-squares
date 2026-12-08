"""Finite sign and coefficient checks for notes/rank-three-one-direction.md."""
from itertools import combinations, product


def check_congruences():
    checked = 0
    for corner in (False, True):
        bound = 12 if corner else 9
        for eps in (-1, 1):
            c0, c1 = (2, -eps) if corner else (1, eps)
            for h, g in product(range(1-bound, bound), repeat=2):
                if not 0 < abs(h*g) < bound or (corner and g % 2):
                    continue
                # Coefficients of A modulo bar(pi)^2, from V and bar(V).
                gb, gbarb = -c1, -c0
                gu = gb + eps*gbarb
                gbaru = gbarb + eps*gb + h*g
                diff = gu*gbaru - gb*gbarb
                assert diff == eps*(3-(1 if corner else 2)*h*g)
                assert 0 < abs(diff) < 25
                checked += 1
    return checked


def check_rows():
    # Orient each full row to have first coordinate +1.
    rows = [(1,)+r for r in product((-1, 1), repeat=3)]
    counts = [0, 0]
    for u, v in combinations(rows, 2):
        agree = [i for i in range(4) if u[i] == v[i]]
        differ = [i for i in range(4) if u[i] != v[i]]
        # Orientation fixes alpha+beta=1. On a differing coordinate the
        # sign fixes alpha-beta, so the span contains only u and v.
        for w in rows:
            s = w[differ[0]]*u[differ[0]]
            if all(w[i] == u[i] for i in agree) and all(
                    w[i] == s*u[i] for i in differ):
                assert w in (u,v)
        counts[int(len(agree)==2)] += 1
    assert counts == [16, 12]
    return counts


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    print('Signed quotient cases:', check_congruences())
    print('Full row pairs (3+1, 2+2):', check_rows())
