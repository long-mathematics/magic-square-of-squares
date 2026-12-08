"""Recompute the shorter slope certificate. See audits/carlson-curves.md."""

from concurrent.futures import ProcessPoolExecutor
from argparse import ArgumentParser
from flint import fmpz_poly as Poly
from audit_carlson_curves import tensors, minors, charts, CHAINS, boundary


def shift(row, a):
    return Poly(row)(Poly([a, 1])).coeffs() if a else row


def lower(m, c, index, limits):
    fixed, moving, direction, infinity = limits
    # Rows are labelled by u-degree and indexed by x-degree.
    rows = [[0] * 234 for _ in range(72)]
    for (i, j, k), v in m.terms():
        assert not j and i <= 233 and k <= 71
        rows[k][i] = v
    count = 0
    for s, g, centers in charts(c):
        count += 142 * g
        if s is None:
            if index >= infinity:
                continue
            # Reverse x. For u -> u + (5-2c)x, shift homogeneous slices.
            # Only x powers through 56 can affect chain G.
            tab = [[0] * 72 for _ in range(57)]
            for d in range(57 + 71):
                row = [
                    rows[k][233 - (d - k)] if 0 <= d - k <= 56 else 0
                    for k in range(min(71, d) + 1)
                ]
                for k, v in enumerate(shift(row, 5 - 2 * c)):
                    if 0 <= d - k <= 56:
                        tab[d - k][k] = v
        else:
            if centers[0][0] is None:
                needed = fixed
            elif [label for _, label in centers] == ["F", "E"]:
                needed = direction
            else:
                needed = moving
            if index >= needed:
                continue
            # Determine every lattice point at or below the claimed boundary.
            cap = max(CHAINS[key][-1][0] for _, key in centers) + g
            powers = [s.denominator ** (233 - i) for i in range(234)]
            tab = [[0] * 72 for _ in range(cap + 1)]
            for k, row in enumerate(rows):
                raw = (
                    [v * w for v, w in zip(row, powers)] if s.denominator != 1 else row
                )
                for i, z in enumerate(shift(raw, s.numerator)[: cap + 1]):
                    tab[i][k] = z
        for v, key in centers:
            pts = []
            if v is not None:
                powers = [v.denominator ** (71 - k) for k in range(72)]
            for i, row in enumerate(tab):
                if v is None:
                    r = row[::-1]
                else:
                    raw = (
                        [z * w for z, w in zip(row, powers)]
                        if v.denominator != 1
                        else row
                    )
                    r = shift(raw, v.numerator)
                j = next((j for j, x in enumerate(r) if x), None)
                if j is not None:
                    pts.append((i - g, j))
            chain = boundary(pts)
            assert chain == CHAINS[key], (c, s, key, chain)
            count += sum((e - a) * (b + d) for (a, b), (e, d) in zip(chain, chain[1:]))
    if index < fixed:
        assert count == 27184


def init(path):
    global ns
    ns = list(tensors(path))


def worker(item):
    index, c, limits = item
    for m in minors(ns, c):
        lower(m, c, index, limits)
    return c


def slopes():
    result = []
    for a in range(2, 278):
        for c in [a, -a]:
            if c == 2:
                continue
            points = list(charts(c))
            if len({q for q, _, _ in points}) == 13:
                result.append(c)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    p = ArgumentParser(description=__doc__)
    p.add_argument("file")
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument(
        "--original",
        action="store_true",
        help="Recompute all 544 original specializations",
    )
    p.add_argument("--limit", type=int)
    args = p.parse_args()
    limits = (240, 473, 544, 311) if args.original else (193, 234, 305, 264)
    n = limits[2] if args.limit is None else args.limit
    assert 1 <= n <= limits[2]
    cs = slopes()[:n]
    assert len(set(cs)) == n
    with ProcessPoolExecutor(args.jobs, initializer=init, initargs=(args.file,)) as ex:
        for i, c in enumerate(
            ex.map(worker, ((i, c, limits) for i, c in enumerate(cs))), 1
        ):
            print(i, c, "OK", flush=True)
