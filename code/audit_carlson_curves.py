"""Independent exact checks for Carlson's two classification preprints.

Usage: python audit_carlson_curves.py new24_exact.json [--slopes -2 7 153]
Needs python-flint 0.9.0 and NumPy. See audits/carlson-curves.md.
"""

import argparse
from fractions import Fraction as F
import json, random, hashlib
from flint import fmpz_mpoly_ctx, nmod_poly
from pathlib import Path


def tensors(file):
    raw = Path(file).read_bytes()
    assert (
        hashlib.sha256(raw).hexdigest()
        == "5f7b4a7c29d571491b01251af45932cadddef6e846efffbf7fbd4de9ff0639f5"
    )
    data = json.loads(raw.split(b"\n", 1)[1])["tensors"]
    ring = fmpz_mpoly_ctx.get(("x", "y", "u"))
    x, y, u = ring.gens()
    for i in range(1, 10):
        total = ring.constant(0)
        for k in range(25):
            q = ring.from_dict(
                {
                    tuple(map(int, ab.split(","))) + (24 - k,): v
                    for ab, v in data[f"pp_{i}"][str(k)].items()
                }
            )
            total += (
                q * (x**3 - x) ** (12 - k // 2) * (y**3 - y) ** (12 - (24 - k) // 2)
            )
        yield total


def minors(ns, c):
    rng = random.Random(20261202)
    x, y, u = ns[0].context().gens()
    restricted = [
        tuple(
            w.compose(x, c * (x - 2) + 5, u)
            for w in (n, n.derivative(0) + u * n.derivative(1), n.derivative(2))
        )
        for n in ns
    ]
    for _ in range(3):
        mat = [[rng.randint(-9, 9) for _ in range(3)] for _ in range(9)]
        (a, b, c1), (d, e, f), (g, h, i) = [
            [sum(mat[k][j] * restricted[k][l] for k in range(9)) for j in range(3)]
            for l in range(3)
        ]
        yield a * (e * i - f * h) - b * (d * i - f * g) + c1 * (d * h - e * g)


def ntt(a, p, root):
    """Radix-two transform of each column, using bounded signed int64 products."""
    import numpy as np

    n = len(a)
    perms = [0]
    for j in range(n.bit_length() - 1):
        perms += [i + (n >> (j + 1)) for i in perms]
    a = a[perms].copy()
    m = 1
    while m < n:
        step = pow(root, n // (2 * m), p)
        ws = np.array([pow(step, i, p) for i in range(m)], dtype=np.int64)[
            None, :, None
        ]
        b = a.reshape(n // (2 * m), 2 * m, -1)
        q = (ws * b[:, m:]) % p
        b[:, m:] = (b[:, :m] - q) % p
        b[:, :m] = (b[:, :m] + q) % p
        m *= 2
    return a


def modcheck(ms):
    import numpy as np

    p = 998244353
    n = 65536
    root = pow(3, (p - 1) // n, p)
    assert pow(root, n // 2, p) == p - 1
    # Evaluate at x=3*root**j, avoiding degree drops at x=1,-1.
    # Interpolation recovers R(3x), preserving gcd degrees.
    vals = []
    for m in ms:
        a = np.zeros((n, 72), dtype=np.int64)
        for (i, j, k), coef in m.terms():
            assert j == 0 and i <= 233 and k <= 71
            a[i, k] = int(coef) * pow(3, i, p) % p
        vals.append(ntt(a, p, root))
    out = np.zeros((n, 2), dtype=np.int64)
    for i, row in enumerate(zip(*vals)):
        f, g, h = [nmod_poly(v.tolist(), p) for v in row]
        for j, other in enumerate((g, h)):
            assert f.degree() == other.degree() == 71
            out[i, j] = int(f.resultant(other))
    coefs = (ntt(out, p, pow(root, -1, p)) * pow(n, -1, p)) % p
    f, g = [nmod_poly(v.tolist(), p) for v in coefs.T]
    d = f.gcd(g)
    degrees = (
        f.degree(),
        g.degree(),
        d.degree(),
        33086 - max(f.degree(), g.degree()) + d.degree(),
    )
    assert degrees == (30164, 30164, 24262, 27184), degrees
    print("Resultants, affine gcd and projective gcd:", degrees)


def regularity(n):
    r = n.context()
    x, y, u = r.gens()
    # u exponent l means dx^(24-l) dy^l.
    assert n.degrees()[2] <= 24
    d = n.to_dict()
    assert all(
        i + j <= 78
        and max(i, j) <= 64
        and (i + j) % 2 == 0
        and d.get((j, i, 24 - l)) == v
        for (i, j, l), v in d.items()
    )
    margins = []
    for m in [n, n.compose(x, y - x, u - 1)]:
        for c in (-1, 0, 1) if m == n else (-2, 0, 2):
            margins.append(min(2 * j + l - 24 for i, j, l in m.compose(x, y + c, u)))
        # Exceptional above the pencil y=constant (or x+y=constant).
        margins.append(min(72 + 3 * l - 2 * i for i, j, l in m))
    for a, b in [(0, 0), (1, 1), (1, -1)]:
        m = n.compose(x + a, y + b, u)
        lift = r.from_dict({(i + j, j, l): v for (i, j, l), v in m.terms()})
        margins.append(min(2 * i + l - 48 for i, j, l in lift.compose(x, y, u + y)))
    h = r.from_dict({(78 - i - j, j, l): v for (i, j, l), v in d.items()})
    margins.append(min(i + l - 18 for i, j, l in h.compose(x, y, u + y)))
    assert margins == [0] * 12, margins


def rational(first):
    x, y, u = first.context().gens()
    E, A, B = x + y, y - x, 2
    v, w, t = 2 * (1 - u), 2 * (1 + u), 2 * (x * u - y)
    top = (
        E**2 * v**4
        - A**2 * w**4
        - B**2 * t**4
        - 3 * (A**2 + B**2) * w**2 * t**2
        - 4 * A * B * w * t * (w**2 + t**2)
        + 3 * E**2 * w**2 * t**2
    )
    D = (x**3 - x) * (y**3 - y) * (E**3 - 4 * E)
    lhs = E**6 * first
    rhs = (top * D) ** 6
    assert lhs and lhs * rhs.leading_coefficient() == rhs * lhs.leading_coefficient()
    a, p, u = x, y, u
    b = a * p - u
    q = (
        (a * p - b) ** 4
        - a**2 * p**4
        - b**2
        - 3 * (a**2 + b**2) * p**2
        + 4 * a * b * p * (1 + p**2)
        + 3 * p**2
    )
    assert q == 2 * a * p * u * (p**2 - 1) + (u**2 - 1) * (u**2 - 3 * p**2)
    v = p * (p**2 - u**2)
    d = u**2 - 1
    assert (v.derivative(1) + a * v.derivative(2)) * d - v * a * d.derivative(2) == -q
    for sign in [-1, 1]:
        # Branch lines on 4(a² +/- ab + b²)=3 via tangency discriminants.
        tangent = 0
        for i in range(-1, 2):
            for j in range(-1, 2):
                if i == j == 0:
                    continue
                # The dual conic is i² - sign*i*j + j² = 1.
                tangent += int(i * i - sign * i * j + j * j == 1)
        assert tangent == 6
    print("Quartic sixth power, first integral and conic tangencies passed.")


def line_counts():
    from itertools import product, combinations
    from collections import Counter
    import math

    cells = [(1, i, j) for i, j in product((-1, 0, 1), repeat=2)]

    def meet(v, w):
        p = [
            v[(l + 1) % 3] * w[(l + 2) % 3] - v[(l + 2) % 3] * w[(l + 1) % 3]
            for l in range(3)
        ]
        scale = math.gcd(*p)
        if next(q for q in p if q) < 0:
            scale = -scale
        return tuple(q // scale for q in p)

    pts = Counter(meet(v, w) for v, w in combinations(cells, 2))
    assert Counter(pts.values()) == Counter({3: 8, 1: 12})
    table = Counter()
    for line in cells + [(0, 1, 0), (0, 0, 1), (0, 1, 1), (0, 1, -1)]:
        others = [v for v in cells if v != line]
        b = len({meet(line, v) for v in others})
        # Branch vectors are a partition, so the rank modulo ones is b-1.
        r = b - 1
        table[(b, 2 ** (len(others) - 1 - r), 1 + 2 ** (r - 2) * (b - 4))] += 1
    assert table == Counter(
        {(6, 4, 17): 4, (5, 8, 5): 4, (4, 16, 1): 1, (3, 64, 0): 2, (5, 16, 5): 2}
    )
    print("Lines by (branch points, components, genus):", dict(table))


CHAINS = {
    "A": [(0, 47), (23, 1), (24, 0)],
    "B": [(0, 65), (32, 1), (33, 0)],
    "C": [(0, 66), (1, 63), (29, 7), (36, 0)],
    "D": [(0, 19), (1, 16), (17, 0)],
    "E": [(0, 2), (2, 0)],
    "F": [(0, 1), (1, 0)],
    "G": [(0, 55), (2, 52), (52, 2), (56, 0)],
}


def boundary(points):
    low = []
    for i, j in sorted(points):
        if low and low[-1][1] <= j:
            continue
        while len(low) > 1:
            a, b = low[-2]
            c, d = low[-1]
            if (c - a) * (j - d) > (d - b) * (i - c):
                break
            low.pop()
        low.append((i, j))
    return low


def charts(c):
    for h, g, ch in [(0, 12, "A"), (1, 3, "B"), (-1, 3, "B")]:
        yield F(h), g, [(None, ch)]
        yield F(2 * c - 5 + h, c), g, [(F(0), ch)]
    for h in (2, -2):
        yield F(2 * c - 5 + h, c + 1), 12, [(F(-1), "A")]
    yield F(2 * c - 5, c + 1), 3, [(F(-1), "C"), (F(1), "F")]
    yield F(2 * c - 5, c - 1), 0, [(F(1), "D"), (F(-1), "E")]
    yield F(2 * c - 3, c - 1), 0, [(F(1), "F"), (F(5 * c - 6, c - 2), "E")]
    yield F(2 * c - 7, c - 1), 0, [(F(1), "F"), (F(c + 4, 8 - 3 * c), "E")]
    yield None, 0, [(F(c), "G")]


def check_lower(m, c):
    ring = m.context()
    x, y, u = ring.gens()
    terms = [(i, k, int(v)) for (i, j, k), v in m.terms()]
    count = 0
    for s, g, centers in charts(c):
        count += 142 * g
        for v, label in centers:
            if s is None:
                shifted = ring.from_dict(
                    {(233 - i, 0, k): val for i, k, val in terms}
                ).compose(x, y, u + c + (5 - 2 * c) * x)
            else:
                d = s.denominator
                f = v.denominator if v is not None else 1
                ds = [d ** (233 - i) for i in range(234)]
                fs = [f ** (71 - k) for k in range(72)]
                t = ring.from_dict(
                    {
                        (i, 0, k if v is not None else 71 - k): val * ds[i] * fs[k]
                        for i, k, val in terms
                    }
                )
                shifted = t.compose(
                    x + s.numerator, y, u + (v.numerator if v is not None else 0)
                )
            chain = boundary((i - g, k) for i, j, k in shifted)
            assert chain == CHAINS[label], (c, s, label, chain)
            count += sum((e - a) * (b + d) for (a, b), (e, d) in zip(chain, chain[1:]))
    assert count == 27184


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so every assertion is active.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file")
    parser.add_argument("--slopes", type=int, nargs="+", default=[-2, 7, 153])
    args = parser.parse_args()
    ns = list(tensors(args.file))
    rational(ns[0])
    line_counts()
    for n in ns:
        regularity(n)
    print("Regularity passed for 9 tensors on all 18 divisors by symmetry.")
    for c in dict.fromkeys([-2] + args.slopes):
        ms = list(minors(ns, c))
        if c == -2:
            modcheck(ms)
        for m in ms:
            check_lower(m, c)
        print(f"Slope {c}: all three minors give all tabulated chains and total 27184.")


if __name__ == "__main__":
    main()
