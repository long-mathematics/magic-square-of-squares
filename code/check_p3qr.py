"""Exact weighted classification for a primitive center root p^3 q r.

Run with ordinary Python 3. See notes/p3qr.md.
"""

from fractions import Fraction
from itertools import permutations, product
from math import gcd, isqrt

from audit_schwarz_p2qr import canonical, impossible, signatures


WIDTHS = (3, 1, 1)
SIGNS = [(1,) + tail for tail in product((-1, 1), repeat=3)]


def weighted_signatures(m, width=3):
    """Replace the distinguished and extreme magnitudes in a normalized row."""
    return {canonical((tuple(-m if x == -1 else -width for x in p), q, r))
            for p, q, r in signatures()}


def row_vector(plus, power, minus, degree):
    return tuple(power if i == plus else -degree if i == minus else 0 for i in range(3))


def unsigned_bounds(matrix, widths=WIDTHS):
    bounds = set()
    floors = [5] * 3

    def add(vector, rhs=1):
        bounds.add((tuple(vector), Fraction(rhs), True))

    for i, k in enumerate(widths):
        exceptional = [j for j, x in enumerate(matrix[i]) if abs(x) < k]
        if not exceptional:
            continue
        o = exceptional[0]
        h = k - abs(matrix[i][o])
        if o < 2:
            add([2 * (k + 2*h) if s == i else -2 * width
                 for s, width in enumerate(widths)], 2)
        else:
            floors[i] = 17
            sign = 1 if matrix[i][0] == matrix[i][1] else -1
            add([4*h if s == i else -abs(row[0] - sign * row[1])
                 for s, row in enumerate(matrix)], 2)

    for omitted in range(4):
        cols = [j for j in range(4) if j != omitted]
        for u, v in product((-1, 1), repeat=2):
            rows = [[row[j] * s for j, s in zip(cols, (1, u, v))] for row in matrix]
            add([2*max(min(row), -max(row)) for row in rows], 2 if omitted < 2 else 3)
            for i, j, k in permutations(range(3)):
                if abs(rows[i][0]) != widths[i] or len(set(rows[i])) != 1:
                    continue
                pair = [l for l, n in enumerate(rows[j]) if abs(n) == widths[j]]
                if len(pair) != 2:
                    continue
                left, right = pair
                if rows[j][left] != rows[j][right]:
                    continue
                level = 2*abs(rows[k][left] - rows[k][right])
                if not level:
                    continue
                h = widths[j] - abs(rows[j][3-left-right])
                if omitted < 2 and 1-omitted in (cols[left], cols[right]):
                    floors[j] = max(floors[j], 73 if level % 4 == 0 else 17)
                    add(row_vector(j, 2*h, k, level), Fraction(9, 73))
                else:
                    add(row_vector(j, 8*h, k, level), 4)

    for i, floor in enumerate(floors):
        bounds.add((tuple(-int(t == i) for t in range(3)), Fraction(1, floor), False))
    return bounds


def isolated_bounds(matrix, signs):
    bounds = set()
    # Relative residues of the four offsets a,b,a+b,a-b at each exception.
    multipliers = ((0, 1, 1, -1), (1, 0, 1, 1), (1, -1, 0, 2), (1, 1, 2, 0))
    for i, row in enumerate(matrix):
        omitted = next((j for j in range(4) if abs(row[j]) < WIDTHS[i]), None)
        if omitted is None:
            continue
        h = WIDTHS[i] - abs(row[omitted])
        columns = [j for j in range(4) if j != omitted]
        orient = [1 if row[j] > 0 else -1 for j in columns]
        residual = [tuple(r[j]*s for j, s in zip(columns, orient)) for r in matrix]
        ratio = [multipliers[omitted][j] * signs[j] * s for j, s in zip(columns, orient)]
        for target in range(3):
            if target == i:
                continue
            other = 3-i-target
            a, b, c = residual[other]
            t = (b-c, c-a, a-b)
            divisor = gcd(*t)
            if divisor:
                comparisons = [tuple(x//divisor for x in t)]
            else:
                comparisons = [(1,-1,0), (1,0,-1), (0,1,-1)]
            for t in comparisons:
                exponent = abs(sum(n*r for n,r in zip(t,residual[target])))
                twos = abs(sum(n for n,scalar in zip(t, ratio) if abs(scalar) == 2))
                negative = sum(n for n,scalar in zip(t, ratio) if scalar < 0) % 2
                if not exponent:
                    continue
                def add(power, degree, rhs):
                    bounds.add((row_vector(i, power, target, degree), Fraction(rhs), True))
                if twos == 1:
                    add(2*h, 2*exponent, Fraction(9, 73))
                elif twos == 0:
                    add(4*h, exponent, 2)
                    if exponent % 2 == 0 and not negative:
                        add(8*h, exponent, 4)
                    if exponent % 3 == 0:
                        add(2*h, exponent//3, 3)
    return bounds


def cap(i, n, upper):
    s = 1 if upper else -1
    return (tuple(s*int(j == i) for j in range(3)), Fraction(n)**s, False)


def survives_small_primes(bounds):
    # This case has p <= 15 and q <= 181, and the q exception is an edge.
    assert impossible(bounds | {cap(0, 16, False)})
    assert impossible(bounds | {cap(1, 182, False)})
    for p in (5, 13):
        for q in range(17, 182, 8):
            if any(q % j == 0 for j in range(2, isqrt(q)+1)):
                continue
            fixed = {cap(i, n, up) for i,n in enumerate((p,q)) for up in (True,False)}
            if not impossible(bounds | fixed):
                return True
    return False


def kernel_magnitudes(matrix):
    columns = list(zip(*matrix))

    def determinant(a, b, c):
        return sum(a[j] * (b[(j+1)%3] * c[(j+2)%3] - b[(j+2)%3] * c[(j+1)%3])
                   for j in range(3))

    cofactor = [abs(determinant(*(columns[:j] + columns[j+1:]))) for j in range(4)]
    divisor = gcd(*cofactor)
    assert divisor
    return sorted(value//divisor for value in cofactor)


def unsigned_survivors(m, verbose=False):
    forms = weighted_signatures(m)
    assert len(forms) == 134
    possible = sorted(M for M in forms if not impossible(unsigned_bounds(M)))
    paired = [M for M in possible if all(0 not in row for row in M[1:])]
    for M in paired:
        assert kernel_magnitudes(M) == ([2,2,3,3] if m == 1 else [5,5,6,6])
    two_exceptions = [M for M in possible if M not in paired]
    assert (len(possible), len(two_exceptions)) == ((5,1) if m == 1 else (13,9))
    if verbose:
        print(f"|j|={m}: {len(forms)} classes, {len(possible)} after inequalities,"
              f" {len(two_exceptions)} after the single-direction theorem.")
    return two_exceptions


def survivors(m, verbose=False):
    result = {}
    finite = 0
    for M in unsigned_survivors(m, verbose):
        base = unsigned_bounds(M)
        for signs in SIGNS:
            bounds = base | isolated_bounds(M, signs)
            if impossible(bounds):
                continue
            if abs(M[0][1]) < 3 and M[1][2] == 0:
                finite += 1
                if not survives_small_primes(bounds):
                    continue
            result.setdefault(M, []).append(signs)
    if verbose:
        print(f"{finite} finite sign cases exhausted. Remaining: {len(result)} matrices,"
              f" {sum(map(len,result.values()))} sign cases.")
    return result


def main():
    assert not survivors(1, True)
    final = survivors(2, True)
    expected = [('--+0','-+-+'), ('--++','-+-0'), ('--++','-+0-'),
                ('-0+-','-+-+'), ('-0++','-+-+'), ('-+-0','-++-')]
    seen = []
    for (p, q, r), signs in final.items():
        assert p == (-3,-3,-3,-2)
        key = tuple(''.join('-0+'[x+1] for x in row) for row in (q,r))
        seen.append(key)
        assert signs == ([s for s in SIGNS if s[1] == -1] if key in expected[:3] else SIGNS)
        print(*key, len(signs))
    assert seen == expected


if __name__ == '__main__':
    main()
