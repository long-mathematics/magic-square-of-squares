#!/usr/bin/env python3
"""Audit the Auel–Singer v1 intersection matrix. Requires NumPy.

Usage: python code/audit_auel_singer.py [path/to/IntersectionMatrix.m]
Without a path, fetch only the pinned text data. No Magma code is executed.
"""
from collections import Counter
import hashlib
from pathlib import Path
import re
import sys
import urllib.request

import numpy as np

URL = ("https://raw.githubusercontent.com/BenSinger2005/"
       "A-Geometric-Approach-to-3-x-3-Magic-Squares-of-Squares/"
       "558c99945561bc3eb7a07c01c2ce72798b9cfea7/IntersectionMatrix.m")
SHA = "9e019c79166b152939bb1d57e8f03ff720d5ba88a1b2e39fc15efda57b0af075"


def check(ok):
    if not ok:
        raise ValueError("certificate check failed")


def inertia(k):
    """Exact integer congruences on a nonsingular principal submatrix."""
    w = k.astype(object)  # Python's unbounded integers
    pos = neg = 0
    old = 1
    while w.size:
        i = next((a for a, x in enumerate(w.diagonal()) if x), None)
        if i is None:
            check(w.any())
            i, j = next(zip(*w.nonzero()))
            w[i, :] += w[j, :]
            w[:, i] += w[:, j]
        if i:
            w[[0, i], :] = w[[i, 0], :]
            w[:, [0, i]] = w[:, [i, 0]]
        pivot = w[0, 0]
        check(pivot != 0)
        pos += (pivot > 0)
        neg += (pivot < 0)
        # A positive multiple of the Schur complement. Check every division.
        s = 1 if pivot > 0 else -1
        t = abs(pivot) * w[1:, 1:] - s * np.outer(w[0, 1:], w[0, 1:])
        check(not (t % old).any())
        w, old = t // old, abs(pivot)
    return pos, neg


def certify(a, b):
    """Eliminate the -2I block. Find a column basis mod p, certify over Z."""
    s = 2 * a + b @ b.T
    # The input is fixed and small. Residue products are at most 2**32.
    p = 65537
    r = s % p
    cols = []
    for j in range(len(s)):
        k = len(cols)
        candidates = np.flatnonzero(r[k:, j])
        if not len(candidates):
            continue
        i = k + candidates[0]
        r[[k, i]] = r[[i, k]]
        r[k] = (r[k] * pow(int(r[k, j]), -1, p)) % p
        rows = np.flatnonzero(r[:, j])
        rows = rows[rows != k]
        r[rows] = (r[rows] - np.outer(r[rows, j], r[k])) % p
        cols.append(j)
    # Guess relations with denominator dividing 4, then verify every column
    # over the integers. The modular rank alone would only give a lower bound.
    x = (4 * r[:len(cols)] + p // 2) % p - p // 2
    check(int(abs(s).max()) * len(cols) * p < 2**62)
    check(np.array_equal(s[:, cols] @ x, 4 * s))
    pos, neg = inertia(s[np.ix_(cols, cols)])
    check(pos + neg == len(cols))
    return pos, neg + len(b.T), len(s) - len(cols)


def main():
    if len(sys.argv) == 2:
        data = Path(sys.argv[1]).read_bytes()
    elif len(sys.argv) == 1:
        with urllib.request.urlopen(URL, timeout=45) as response:
            data = response.read()
    else:
        raise SystemExit(__doc__)
    check(hashlib.sha256(data).hexdigest() == SHA)
    m = np.array(re.findall(rb"-?\d+", data), dtype=np.int64).reshape(1204, 1204)
    check(np.array_equal(m, m.T))
    check(np.array_equal(m[948:, 948:], -2 * np.eye(256, dtype=np.int64)))
    a, b = m[:948, :948], m[:948, 948:]
    check(np.isin(b, [0, 1]).all())
    entries = a[np.triu_indices(len(a), 1)]
    check(Counter(map(int, entries[entries < 0])) == {-1: 1024, -2: 512, -4: 512})
    print("Negative pairs: 1024 of -1, 512 of -2, 512 of -4.")
    ids = np.array([449, 450, 807, 961, 333]) - 1
    block = m[np.ix_(ids, ids)]
    v = np.array([[2, 2, 0, 1, 0], [0, 0, 2, 0, 1]])
    check(np.array_equal(v @ block @ v.T, [[2, 1], [1, 16]]))
    print("Five-class witness on rows 449, 450, 807, 961, 333:", block, sep="\n")

    # A conflict is attached to two curve-node incidences at a unique node.
    hit = (a == -1).astype(np.int64)
    i, j = np.where(np.triu(hit, 1))
    check(np.all((b[i] * b[j]).sum(axis=1) == 1))
    degree = (hit @ b) * b
    check(Counter(map(int, degree[b == 1])) == {0: 6144, 2: 512, 4: 256})
    d = (degree == 4).astype(np.int64)
    check(np.all(((d[i] + d[j]) * b[i] * b[j]).sum(axis=1) == 1))
    check((np.flatnonzero(d.sum(axis=1)) + 1).tolist()
          == list(range(449, 465)) + list(range(665, 713)))
    check(np.all(np.isin(d.sum(axis=1), [0, 4])))
    print("Unique minimum incidence cover: 256 flags on 64 curves.")

    # Conditional replay of Bąk §9.4–9.5. Each flagged incidence is modeled
    # as two transverse branches, all others as simple. No curve equations
    # or intersection lengths are presumed to have been checked here.
    mult, parity = b + d, b - d
    delta2 = mult @ mult.T - parity @ parity.T
    check((delta2 % 2 == 0).all())
    fixed = a + delta2 // 2
    np.fill_diagonal(fixed, a.diagonal() - 2 * d.sum(axis=1))
    check(np.all(fixed[np.triu_indices(len(a), 1)] >= 0))
    for label, u, w, target in [
        ("Posted", a, b, (63, 455, 686)),
        ("Conditional repair", fixed, mult, (1, 423, 780)),
    ]:
        result = certify(u, w)
        check(result == target)
        print(f"{label}: inertia (+, -, 0) = {result}, rank {sum(result[:2])}")


if __name__ == "__main__":
    main()
