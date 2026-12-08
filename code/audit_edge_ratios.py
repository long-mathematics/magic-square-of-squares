"""Independent arithmetic checks for Carlson, aiXiv 2612.02330.
No external packages, floating-point products, or input tables of bad classes.
"""

from math import gcd, isqrt, prod, lcm
from fractions import Fraction

Q = (
    7,
    17,
    23,
    31,
    41,
    47,
    73,
    79,
    89,
    103,
    113,
    127,
    137,
    151,
    167,
    191,
    193,
    199,
    223,
    233,
    239,
    257,
    263,
    271,
    281,
    311,
    313,
    337,
    353,
    439,
    457,
    521,
    599,
    607,
)
SEEDS = (
    (357, 20),
    (53, 340),
    (185, 308),
    (435, 92),
    (457, 100),
    (399, 164),
    (95, 476),
    (153, 428),
    (433, 148),
    (31, 564),
    (555, 196),
    (421, 540),
    (511, 460),
)


def prime(p):
    return p > 1 and all(p % a for a in range(2, isqrt(p) + 1))


def forbidden(p):
    """Evaluate the five homogeneous forms on P^1, including infinity."""
    sq = {i * i % p for i in range(p)}

    def passes(x):
        # Infinity has F0=1, F8=x² and all three others (x²+1)/2.
        b = (x * x + 1) * pow(2, -1, p) % p
        if b in sq:
            return True
        for t in range(p):
            h = b * (t * t + 1) % p
            if (
                h in sq
                and (h - 2 * x * t) % p in sq
                and (h + 2 * x * t) % p in sq
                and (x * x + t * t) % p in sq
                and (1 + x * x * t * t) % p in sq
            ):
                return True
        return False

    return {x for x in range(p) if not passes(x)}


def check_families():
    assert len(set(Q)) == 34 and all(prime(q) for q in Q)
    bad = {q: forbidden(q) for q in Q}
    assert sum(map(len, bad.values())) == 484
    for q, table in bad.items():
        assert not table.intersection({0, 1, q - 1})
        for t in table:
            assert {(-t) % q, pow(t, -1, q), (t + 1) * pow(t - 1, -1, q) % q} <= table
    # Check the radical certificate in Section 5.4.
    M = prod(Q)
    N = (1 + 187 * 8 * M) ** 2 + (8 * M) ** 2
    factors = set(Q) | {2, 3, 19, 197}
    assert all(prime(p) for p in factors)
    assert len(str(N)) == 155 and prod(factors) ** 2 > N
    for p in factors:
        a = 5 if p == 2 else 2
        assert (N - 1) % p == 0 and pow(a, N - 1, N) == 1
        assert gcd(pow(a, (N - 1) // p, N) - 1, N) == 1

    def passes(m, n):
        return all(
            n % q == 0 or (m * pow(n, -1, q)) % q not in table
            for q, table in bad.items()
        )

    period = lcm(2, *(q - 1 if q % 4 == 1 else q + 1 for q in Q))
    for x, y in SEEDS:
        norm = x * x + y * y
        assert x % 2 == 1 and y % 8 == 4 and prime(norm) and norm % 8 == 1
        assert passes(x + y, abs(x - y)) and passes(max(x, y), min(x, y))
        # Verify the period in projective coordinates without huge integers.
        for q in Q:
            u, v = 1, 0
            for bit in bin(period + 1)[2:]:
                u, v = (u * u - v * v) % q, 2 * u * v % q
                if bit == "1":
                    u, v = (u * x - v * y) % q, (v * x + u * y) % q
            assert (u or v) and (u * y - v * x) % q == 0
    print("34 primes, 484 classes, 13 seeds, 155-digit certificate verified")
    print("Universal exponent step for the listed primes:", period)


def intervals(limit=10**7):
    """Outward integer rounding at each factor, then an explicit omitted tail."""
    scale = 10**20
    sieve = bytearray(b"\1") * (limit + 1)
    for j in range(2, isqrt(limit) + 1):
        if sieve[j]:
            sieve[j * j :: j] = bytes((limit - j * j) // j + 1)
    lo, hi = [scale] * 3, [scale] * 3
    for p in range(5, limit + 1, 8):
        if not sieve[p]:
            continue
        t = p * p
        for j, (u, w) in enumerate(
            ((t, t + 1), (t * (t - 1), (t + 1) ** 2), (t - 1, t + 1))
        ):
            lo[j] = lo[j] * u // w
            hi[j] = (hi[j] * u + w - 1) // w
    tail = Fraction(1, limit**2) + Fraction(1, 8 * limit)
    low = [Fraction(x, scale) * (1 - c * tail) for x, c in zip(lo, (1, 3, 2))]
    high = [Fraction(x, scale) for x in hi]
    bounds = [(low[0] - high[1] / 2, high[0] - low[1] / 2), (low[2] / 2, high[2] / 2)]
    for label, (a, b), cut in zip(("kappa", "kappa_B"), bounds, (52097, 45331)):
        assert b < Fraction(cut, 100000)
        l = (a * 10**9).__floor__()
        h = (b * 10**9).__ceil__()
        print(f"{label} in [0.{l:09d}, 0.{h:09d}]")
    return bounds


if __name__ == "__main__":
    check_families()
    intervals()
