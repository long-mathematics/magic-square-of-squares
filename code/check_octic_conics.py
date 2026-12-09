"""Check candidate conic sections for the nine eight-line double planes."""
from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt


def primitive(vector):
    content = gcd(*vector)
    first = next(value for value in vector if value)
    divisor = content if first > 0 else -content
    return tuple(value // divisor for value in vector)


def intersection(first, second):
    a, b, c = first
    d, e, f = second
    return primitive((b*f-c*e, c*d-a*f, a*e-b*d))


def determinant(rows):
    """Fraction-free elimination on a square integer matrix."""
    matrix = [list(row) for row in rows]
    size = len(matrix)
    sign, previous = 1, 1
    for col in range(size-1):
        if matrix[col][col] == 0:
            new = next((i for i in range(col+1, size) if matrix[i][col]), None)
            if new is None:
                return 0
            matrix[new], matrix[col] = matrix[col], matrix[new]
            sign = -sign
        pivot = matrix[col][col]
        for i in range(col+1, size):
            for j in range(col+1, size):
                numerator = matrix[i][j]*pivot - matrix[i][col]*matrix[col][j]
                matrix[i][j] = numerator // previous
        previous = pivot
    return sign * matrix[-1][-1]


def unique_kernel(rows):
    """Return a primitive vector spanning a one-dimensional kernel, if present."""
    minors = []
    for col in range(len(rows)+1):
        minor = [row[:col]+row[col+1:] for row in rows]
        minors.append((-1)**col * determinant(minor))
    return primitive(minors) if any(minors) else None


def monomials(point):
    x, y, z = point
    return x*x, 2*x*y, 2*x*z, y*y, 2*y*z, z*z


def adjugate(conic):
    a, b, c, d, e, f = conic
    return d*f-e*e, c*e-b*f, b*e-c*d, a*f-c*c, b*c-a*e, a*d-b*b


def smooth(conic):
    return sum(x*y for x, y in zip(conic[:3], adjugate(conic)[:3])) != 0


def finite_factors(a, b, c):
    """Return primitive finite irreducible factors of a*s²+b*s+c with multiplicity."""
    assert (a, b, c) != (0, 0, 0)
    if a == 0:
        return [primitive((b, c))] if b else []
    discriminant = b*b - 4*a*c
    if discriminant >= 0:
        root = isqrt(discriminant)
        if root*root == discriminant:
            return [primitive((2*a, b+root)), primitive((2*a, b-root))]
    return [primitive((a, b, c))]


def check(omitted):
    labels = set(product((-1, 0, 1), repeat=2)) - {omitted}
    lines = [(1, -i, -j) for i, j in labels]
    nodes = {intersection(p, q) for p, q in combinations(lines, 2)}
    candidates = set()

    # Passing through the pencil center [1:0:0] kills the first coefficient.
    for points in combinations(nodes, 4):
        tail = unique_kernel([monomials(p)[1:] for p in points])
        if tail and smooth((0,)+tail):
            candidates.add((0,)+tail)

    for tangents in combinations(lines, 5):
        dual = unique_kernel([monomials(line) for line in tangents])
        if dual and smooth(dual):
            conic = primitive(adjugate(dual))
            if conic[0] == 0:
                candidates.add(conic)

    for _, p, q, r, s, t in candidates:
        multiplicities = Counter()
        for i, j in labels:
            multiplicities.update(finite_factors(
                t + 2*q*j, 2*(s + p*j + q*i), r + 2*p*i
            ))
        assert any(count % 2 for count in multiplicities.values())
    return len(nodes), len(candidates)


if __name__ == "__main__":
    for omitted in product((-1, 0, 1), repeat=2):
        counts = check(omitted)
        expected = ((20, 1160), (16, 373), (18, 654))[sum(map(abs, omitted))]
        assert counts == expected
        print(omitted, counts)
