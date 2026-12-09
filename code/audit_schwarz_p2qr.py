"""Independent weighted-signature and exact inequality check for p^2 q r.

Run with Python 3. Optional argument: Schwarz's coupled-p2qr-scan/class_table.h.
No imports from the upstream implementation. See audits/schwarz-p2qr.md.
"""

from fractions import Fraction
from itertools import permutations, product
from math import gcd
from pathlib import Path
import sys


K = (2, 1, 1)
FINAL = """
I0:0000/0011/0101
I0:0000/0101/0110
I2:0000/*001/01*1
I2:0000/*001/010*
I2:0000/*011/01*1
I2:0000/*011/011*
I2:0000/0011/01*0
I2:0000/0011/010*
I2:0000/0011/0101
I2:0000/01*0/01*1
I2:0000/010*/011*
I2:0000/0101/*001
I2:0000/0101/*011
I2:0000/0101/00*1
I2:0000/0101/01*0
I2:0000/0101/0110
""".split()
LAST = "I2:0000/01*0/011*"


def normrow(v):
    sign = -1 if next(x for x in v if x) > 0 else 1
    return tuple(sign * x for x in v)


def canonical(matrix):
    """First row already negative. Sort the other rows after normalizing."""
    images = []
    for x, y in product((0, 1), repeat=2):
        cols = (x, 1 - x, 2 + y, 3 - y)
        rows = [normrow([row[j] for j in cols]) for row in matrix]
        images.append((rows[0], *sorted(rows[1:])))
    return min(images)


def signatures():
    rows = {normrow(v) for v in product((-1, 0, 1), repeat=4) if v.count(0) <= 1}
    result = set()
    for m, q, r in product(range(4), rows, rows):
        p = tuple(-1 if j == m else -2 for j in range(4))
        matrix = p, q, r
        if len(set(zip(*matrix))) != 4:
            continue
        # A coherent triple has a single nonzero sign in each retained row.
        if any(all(not {-1, 1} <= set(row[:o] + row[o + 1:]) for row in (q, r))
               for o in range(4)):
            continue
        result.add(canonical(matrix))
    return result


def impossible(bounds):
    """Eliminate three log variables. Each constraint is (exponents, RHS, strict)."""
    for _ in range(3):
        pos = [t for t in bounds if t[0][-1] > 0]
        neg = [t for t in bounds if t[0][-1] < 0]
        out = {(a[:-1], b, s) for a, b, s in bounds if not a[-1]}
        for (a, b, s), (c, d, t) in product(pos, neg):
            g = gcd(a[-1], c[-1])
            x, y = -c[-1] // g, a[-1] // g
            v = tuple(x * i + y * j for i, j in zip(a[:-1], c[:-1]))
            # A negative monomial power of bases > 1 is strictly below one.
            if all(i <= 0 for i in v) and b >= 1 and d >= 1 and any(v):
                continue
            rhs = b**x * d**y
            if not any(v):
                if rhs < 1 or (rhs == 1 and (s or t)):
                    return True
            else:
                out.add((v, rhs, s or t))
        bounds = out
    return False


def bounds_for(matrix, widths=K):
    """Weighted inequalities for exception gaps of one in three prime rows."""
    bounds = set()
    floors = [5] * 3

    def add(v, b=1):
        bounds.add((tuple(v), Fraction(b), True))

    for i, k in enumerate(widths):
        if all(abs(x) == k for x in matrix[i]):
            continue
        o = next(j for j, x in enumerate(matrix[i]) if abs(x) != k)
        if o < 2:
            add([2 * (k + 2) if s == i else -2 * a for s, a in enumerate(widths)], 2)
        else:
            floors[i] = 17
            sign = 1 if matrix[i][0] == matrix[i][1] else -1
            add([4 if s == i else -abs(row[0] - sign * row[1])
                 for s, row in enumerate(matrix)], 2)

    for o in range(4):
        cols = [j for j in range(4) if j != o]
        for u, v in product((-1, 1), repeat=2):
            rows = [[row[j] * s for j, s in zip(cols, [1, u, v])] for row in matrix]
            add([2 * max(min(row), -max(row)) for row in rows], 2 if o < 2 else 3)
            for i, j, k in permutations(range(3)):  # aligned, divisor, remaining
                if abs(rows[i][0]) != widths[i] or len(set(rows[i])) != 1:
                    continue
                pair = [h for h in range(3) if abs(rows[j][h]) == widths[j]]
                if len(pair) != 2:
                    continue
                left, right = pair
                if rows[j][left] != rows[j][right]:
                    continue
                level = 2 * abs(rows[k][left] - rows[k][right])
                if not level:
                    continue
                skew = o < 2 and 1 - o in (cols[left], cols[right])
                if skew:
                    floors[j] = max(floors[j], 73 if level % 4 == 0 else 17)
                    add([2 if t == j else -level if t == k else 0 for t in range(3)],
                        Fraction(9, 73))
                else:
                    add([8 if t == j else -level if t == k else 0 for t in range(3)], 4)

    for i, b in enumerate(floors):
        bounds.add((tuple(-int(t == i) for t in range(3)), Fraction(1, b), False))
    return bounds


def excluded(matrix):
    return impossible(bounds_for(matrix))


def parse(line):
    marker, rows = line.split(":")
    return tuple(tuple((0 if x == "*" else 2 * int(x) - 1)
                       * (1 if i or j == int(marker[1]) else 2) for j, x in enumerate(row))
                 for i, row in enumerate(rows.split("/")))


def main():
    all_forms = signatures()
    remaining = {m for m in all_forms if not excluded(m)}
    final = {canonical(parse(code)) for code in FINAL}
    assert len(all_forms) == 134 and len(remaining) == 17 and len(final) == 16
    assert remaining == final | {canonical(parse(LAST))}
    print("134 classes, 117 eliminated by inequalities. The separate axis case is", LAST)
    if len(sys.argv) > 1:
        from ast import literal_eval
        table = {}
        for line in Path(sys.argv[1]).read_text().splitlines():
            if not line.startswith('  {"I'):
                continue
            code = line.split('"')[1]
            data = line[line.index("{{"):-2].replace("{", "(").replace("}", ")")
            assert literal_eval(data) == parse(code)
            matrix = canonical(parse(code))
            assert matrix not in table
            table[matrix] = (code, "false" in line)
        assert all_forms == set(table)
        assert set(FINAL) == {code for code, keep in table.values() if keep}
        print("All 134 matrices and all 16 survivor labels agree with class_table.h.")


if __name__ == "__main__":
    main()
