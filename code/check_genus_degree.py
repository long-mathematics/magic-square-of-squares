"""Check the two slope determinants used in notes/genus-degree.md.

Usage: python3 code/check_genus_degree.py /path/to/new24_exact.json
Standard library only. The input is Carlson's pinned tensor file. Coefficients
of univariate polynomials run from low to high degree.
"""

import argparse
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

DIGEST = "5f7b4a7c29d571491b01251af45932cadddef6e846efffbf7fbd4de9ff0639f5"


def power_and_derivative(a, n, p):
    return (pow(a, n, p), n * pow(a, n - 1, p) % p if n else 0)


def column(tensor, x, y, p):
    """N, N_x, N_y, N_u at fixed x and y, leaving u as indeterminate."""
    X, Y = x**3 - x, y**3 - y
    v = [[0] * 25 for _ in range(3)]
    for k in range(25):
        d = 24 - k
        nx, ny = 12 - k // 2, 12 - d // 2
        xx, dx = power_and_derivative(X, nx, p)
        yy, dy = power_and_derivative(Y, ny, p)
        w = xx * yy
        wx = dx * (3 * x**2 - 1) * yy
        wy = (3 * y**2 - 1) * dy * xx
        for ab, c in tensor[str(k)].items():
            a, b = map(int, ab.split(","))
            assert a + b + 3 * (nx + ny) <= 78
            x0, x1 = power_and_derivative(x, a, p)
            y0, y1 = power_and_derivative(y, b, p)
            v[0][d] += w * c * x0 * y0
            v[1][d] += c * (wx * x0 + w * x1) * y0
            v[2][d] += c * (wy * y0 + w * y1) * x0
    v.append([(a + 1) * v[0][a + 1] for a in range(24)])
    return [[t % p for t in row] for row in v]


def trim(v):
    while v and v[-1] == 0:
        v.pop()
    return v


def multiply(x, y, p):
    res = [0] * (len(x) + len(y) - 1)
    for j, a in enumerate(x):
        for k, b in enumerate(y):
            res[j + k] += a * b
    return trim([t % p for t in res])


def subtract(x, y, p):
    v = x + [0] * max(0, len(y) - len(x))
    for j, b in enumerate(y):
        v[j] = (v[j] - b) % p
    return trim(v)


def determinant(columns, p):
    if len(columns) == 1:
        return columns[0][0]
    v = []
    for i, col in enumerate(columns):
        minor = [c[1:] for j, c in enumerate(columns) if j != i]
        term = multiply(col[0], determinant(minor, p), p)
        v = subtract(v, term if i % 2 else [-a for a in term], p)
    return v


def resultant(a, b, p):
    """Euclidean recursion from the product over the roots of b."""
    res = 1
    while len(b) > 1:
        if not a:
            return 0
        m, n = len(a) - 1, len(b) - 1
        inv = pow(b[-1], -1, p)
        while len(a) >= len(b):
            factor = inv * a[-1] % p
            a = subtract(a, [0] * (len(a) - len(b)) + [factor * t for t in b], p)
        if not a:
            return 0
        res = (res * (-1) ** (m * n) * pow(b[-1], m - len(a) + 1, p)) % p
        a, b = b, a
    return res * pow(b[0], len(a) - 1, p) % p if b else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tensor_file", type=Path)
    raw = parser.parse_args().tensor_file.read_bytes()
    if sha256(raw).hexdigest() != DIGEST:
        raise ValueError("unexpected tensor file")
    tensors = json.loads(raw.split(b"\n", 1)[1])["tensors"]
    for p, x, y, expected in (
        (1000000007, 2, 6, 351509611),
        (67108859, 3, 9, 49803434),
    ):
        assert all(p % a for a in range(2, isqrt(p) + 1))
        columns = [column(tensors[f"pp_{j}"], x, y, p) for j in range(1, 10)]
        a, b = (determinant(columns[i : i + 4], p) for i in (0, 4))
        assert len(a) == len(b) == 95
        r = resultant(a, b, p)
        assert r == expected != 0
        print(f"p={p}, (x,y)=({x},{y}), degrees 94,94, resultant={r}")
    assert 2 * 78 * 24 - 18 * 12**2 - 18**2 == 828
    assert 828 * 24 == 4 * 4968


if __name__ == "__main__":
    main()
