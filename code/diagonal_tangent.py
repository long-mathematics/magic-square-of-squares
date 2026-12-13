"""Two linear systems for the diagonal of an edge curve.

python3 code/diagonal_tangent.py 1547 192
./edge_local | python3 code/diagonal_tangent.py --census 1000
Only the census needs the auxiliary table. No external packages.
"""
from collections import Counter
from itertools import product
from math import gcd, isqrt, prod
import sys

from check_edge_descent import checks, factor, leg, passes, survives, table


def xor(items):
    result = 0
    for t in items:
        result ^= t
    return result


def system(x, y):
    """Bit zero is the constant. Each higher bit is a variable."""
    assert x > 0 and y > 0 and x % 2 and y % 4 == 0 and gcd(x, y) == 1
    m, n, L = x*x-y*y, 2*x*y, x*x+y*y
    dprimes, tests = checks(x, y)
    d = {p: 1 << (j+1) for j, p in enumerate(dprimes)}
    rows = []

    def nonresidue(t, p):
        assert t % p
        return int(leg(t, p) == -1)

    def symbol(a, p):
        return xor(bit for t, bit in a.items() if nonresidue(t, p))

    for p, sign in tests:
        rows.append((f"first mod {p}", symbol(d, p) ^ (sign < 0)))

    D = {p: (e & 1) ^ d.get(p, 0) for p, e in factor(n).items()}
    h = {p: D[p] for p in factor(x)}
    free = sorted(p for p in (factor(abs(m)).keys() | factor(L).keys()) if p % 4 == 1)
    for j, p in enumerate(free, start=len(d)+1):
        h[p] = 1 << j
    for p, e in factor(abs(m)).items():
        if p % 4 == 3 and e % 2:
            h[p] = symbol(D, p)

    rows.append(("h mod 4", xor(bit for p, bit in h.items() if p % 4 == 3)))
    rows.append(("2/h", xor(bit for p, bit in h.items() if p % 8 in (3, 5))))
    for q in factor(y):
        if q > 2:
            rows.append((f"tangent mod {q}", symbol(h, q)))
    for q in factor(x):
        hD = {p: h.get(p, 0) ^ D.get(p, 0) for p in h.keys() | D.keys()}
        assert not hD[q]
        rows.append((f"tangent mod {q}", symbol({p: e for p, e in hD.items() if e}, q)))
    return rows, dprimes, free


def contradiction(rows):
    """Give a subset whose XOR is 1, or None if the equations are consistent."""
    pivots = {}
    for i, (_, row) in enumerate(rows):
        proof = 1 << i
        while row > 1:
            j = row.bit_length()-1
            if j not in pivots:
                pivots[j] = row, proof
                break
            row ^= pivots[j][0]
            proof ^= pivots[j][1]
        if row == 1:
            ids = [j for j in range(len(rows)) if (proof >> j) & 1]
            assert xor(rows[j][1] for j in ids) == 1
            return [rows[j][0] for j in ids]
    return None


def divisors(primes):
    for subset in product(*[(1, p) for p in primes]):
        yield prod(subset)


def brute(x, y):
    """Independent enumeration, using the actual integers d, D and h."""
    m, n, L = x*x-y*y, 2*x*y, x*x+y*y
    for d in divisors(p for p in factor(x*y) if p % 8 in (1, 7)):
        if any(leg(d, p) != 1 for p in factor(L)):
            continue
        if any(p % 4 == 1 and leg(d, p) != leg(2, p) for p in factor(abs(m))):
            continue
        D = prod(p for p, e in factor(n//d).items() if e % 2)
        inert = prod(p for p, e in factor(abs(m)).items()
                     if p % 4 == 3 and e % 2 and leg(D, p) == -1)
        for z in divisors(p for p in (factor(abs(m)).keys() | factor(L).keys()) if p % 4 == 1):
            h = gcd(x, D)*inert*z
            if h % 8 != 1:
                continue
            if any(p > 2 and leg(h, p) != 1 for p in factor(y)):
                continue
            if all(leg(h*D//gcd(h, D)**2, p) == 1 for p in factor(x)):
                return True
    return False


def census(bound):
    diagonal, full = table()
    counts, survivors = Counter(), []
    for x in range(1, bound+1, 2):
        for y in range(4, bound+1, 4):
            if gcd(x, y) > 1 or not passes(x, y, diagonal):
                continue
            L = x*x+y*y
            if isqrt(L)**2 == L or any(
                p % 8 == 5 and v % 2 for p, v in factor(L).items()
            ):
                continue
            first = survives(x, y)
            both = contradiction(system(x, y)[0]) is None
            assert both == brute(x, y)
            assert not both or first
            for k in ("diagonal", "full") if passes(x, y, full) else ("diagonal",):
                counts[k, 0] += 1
                counts[k, 1] += first
                counts[k, 2] += both
                if both and k == "full":
                    survivors.append((x, y))
    result = [[counts[k, i] for i in range(3)] for k in ("diagonal", "full")]
    print("local, first, both", result)
    print("remaining from full local list", len(survivors), survivors[:20])
    if bound == 1000:
        assert result == [[16587, 8384, 2702], [84, 45, 7]]
        assert survivors == [(231, 16), (289, 320), (371, 920), (409, 112),
                             (563, 920), (827, 336), (895, 336)]
    assert passes(1547, 192, full)
    assert factor(2430073) == {2430073: 1}
    assert survives(1547, 192) and not brute(1547, 192)
    assert contradiction(system(1547, 192)[0])


def individual(x, y):
    if x <= 0 or y <= 0 or x % 2 != 1 or y % 2 or gcd(x, y) != 1:
        raise SystemExit("Use positive coprime x odd, y even.")
    L = x*x + y*y
    if isqrt(L)**2 == L:
        print("Square norm. The diagonal has t = 1. No distinctness conclusion.")
        return
    for p, v in factor(L).items():
        if p % 8 == 5 and v % 2:
            print("Norm obstruction at", p)
            return
    rows, variables, free = system(x, y)
    print("d primes", variables, "free primes in h", free)
    for name, mask in rows:
        print(name, bin(mask))
    proof = contradiction(rows)
    print("XOR contradiction", proof) if proof else print("No contradiction from these rows.")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    if sys.argv[1] == "--census":
        census(int(sys.argv[2]))
    else:
        individual(int(sys.argv[1]), int(sys.argv[2]))
