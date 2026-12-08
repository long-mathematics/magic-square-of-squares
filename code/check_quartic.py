"""Exact checks for notes/quartic-reciprocity.md. Standard library only."""

from itertools import product
from math import gcd, isqrt, prod
from random import Random


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def v2(n):
    assert n
    return (n & -n).bit_length() - 1


def split(q):
    for v in range(2, isqrt(q) + 1, 2):
        u = isqrt(q - v * v)
        if u * u + v * v == q:
            return u, v
    raise ValueError(q)


def leg(x, p):
    r = pow(x, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def quartic(x, p):
    assert p % 8 == 1 and leg(x, p) == 1
    r = pow(x, (p - 1) // 4, p)
    assert r in (1, p - 1)
    return 1 if r == 1 else -1


def signature_check():
    # Enumerate actual residues of a,b rather than assuming a given ratio.
    for p in (17, 41, 73, 89, 97):
        sq = {i * i % p for i in range(p)}
        sig = set()
        for a, b in product(sq, repeat=2):
            if not (a and b and (a + b) % p in sq and (a - b) % p in sq):
                continue
            if not (a + b) % p or not (a - b) % p:
                continue
            t = b * pow(a, -1, p) % p
            sig.add(tuple(quartic(x, p) for x in (t, 1 + t, 1 - t)))
        expected = {(-1, 1, -1), (-1, -1, 1)}
        if p == 17:
            expected = set()
        if p == 73:
            expected = {x for x in product((-1, 1), repeat=3) if prod(x) == -1}
        assert sig == expected
        print(p, "Q(2) =", quartic(2, p), "unit signatures", sorted(sig))


def mul(z, w):
    a, b = z
    c, d = w
    return a * c - b * d, a * d + b * c


def gp(z, n):
    w = (1, 0)
    for _ in range(n):
        w = mul(w, z)
    return w


def gaussian_checks():
    rng = Random(8461)
    primes = [q for q in range(5, 600, 4) if prime(q)]
    samples = signatures = lifted = 0
    for _ in range(3500):
        factors = rng.sample(primes, rng.randrange(2, 7))
        e, z, g = 1, (1, 0), 1
        vals = []
        for q in factors:
            u, v = split(q)
            k = rng.randrange(1, 7)
            n = rng.choice([k, -k, rng.randint(-k, k)])
            e *= q**k
            g *= q ** (k - abs(n))
            z = mul(z, mul(gp((u, v), k + n), gp((u, -v), k - n)))
            if n:
                rn, im = gp((u, v if n > 0 else -v), 4 * abs(n))
                h = v2(v) + 2 + v2(n)
                assert v2(im) == h
                assert (rn - q ** (2 * abs(n))) % 2**h == 0
                vals.append(h)
                lifted += 1
        if not vals:
            continue
        z = mul(z, rng.choice([(1, 0), (0, 1), (-1, 0), (0, -1)]))
        U, V = z
        x, y = U + V, U - V
        s = 2 * U * V
        assert gcd(x, y) == g and x * x == e * e + s and y * y == e * e - s
        assert v2(s) >= min(vals)
        assert (v2(s) == min(vals)) == bool(vals.count(min(vals)) % 2)
        for q in factors:
            assert (s % q == 0) == (g % q == 0)
            if q % 8 == 1 and s % q:
                u, v = split(q)
                i = u * pow(v, -1, q) % q
                for root in (i, -i):
                    assert quartic(s, q) == quartic(2 * root, q) * leg(g, q)
                    signatures += 1
        samples += 1
    print(
        samples,
        "Gaussian pairs,",
        signatures,
        "quartic tests,",
        lifted,
        "dyadic powers",
    )


def gap_checks():
    count = 0
    for k in range(1, 129):
        for m in range(v2(k) + 1, 12):
            # Divide all offsets by 2^(h(p)+2). The remaining unit phase
            # can be normalized so b equals k modulo 2^m for this test.
            mod = 1 << m
            for a in range(mod):
                if (a + k) % mod not in (k % mod, -k % mod):
                    continue
                if (a - k) % mod not in (k % mod, -k % mod):
                    continue
                d = 1 << (m if m >= v2(k) + 3 else v2(k) + 1)
                assert a % d == 0
                count += 1
    print(count, "admissible bit patterns passed")
    ps = (1000037, 1000117, 1000133)
    e = prod(ps) * 17**4
    assert all(prime(p) and p % 8 == 5 and p**10 >= 8 * e * e for p in ps)
    assert all(f**4 < 3 * e * e for f in (*ps, 17**4))
    print("Excluded center root:", e)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    signature_check()
    gaussian_checks()
    gap_checks()
