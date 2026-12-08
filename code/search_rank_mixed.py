"""Search the two mixed 1122 curves through a specified Gaussian norm.

For each u, a Python integer represents all possible v by its bits.
Odd-prime square filters are necessary conditions only. The survivors
are tested by exact squaring. Run with assertions enabled.
"""

from math import gcd, isqrt
from sys import argv


def forms(u, v, sign):
    a, b = u * u, v * v
    m = sign * (a * a - 6 * a * b + b * b)
    n = (a + b) ** 2
    f = 8 * m**3 - 12 * m * m * n + 4 * m * n * n - n**3
    g = 16 * m**3 - 12 * m * m * n - 4 * m * n * n - n**3
    h = 4 * m**4 + 12 * m**3 * n - 15 * m * m * n * n - 12 * m * n**3 + 12 * n**4
    return -f, -g, h


def square(t):
    return t >= 0 and isqrt(t) ** 2 == t


def primes(limit):
    return [
        p
        for p in range(3, limit + 1, 2)
        if all(p % j for j in range(3, isqrt(p) + 1, 2))
    ]


def masks(p, width, sign, positive):
    # Homogeneity allows us to use the same table for every nonzero u mod p.
    # Keeping u=v=0 mod p is safe, and the exact pass tests coprimality.
    sq = {i * i % p for i in range(p)}

    def accept(i, j):
        f, g, h = forms(i, j, sign)
        return (f % p in sq and g % p in sq) if positive else h % p in sq

    # The periodic pattern has p low bits and repeats beyond the search limit.
    repeat = ((1 << (((width + p - 1) // p) * p)) - 1) // ((1 << p) - 1)
    pattern = sum(1 << j for j in range(p) if accept(1, j))
    table = [repeat * sum(1 << j for j in range(p) if accept(0, j))]
    for i in range(1, p):
        mask = sum(1 << ((i * j) % p) for j in range(p) if (pattern >> j) & 1)
        table.append(mask * repeat)
    return table


def run(bound, sign, positive, verbose=True):
    top = isqrt(bound)
    width = isqrt(bound // 2) + 1
    sieves = [(p, masks(p, width, sign, positive)) for p in primes(151)]
    # v starts at one, has parity opposite to u, and v<u.
    odd = ((1 << (width + (width % 2))) - 1) // 3 * 2
    candidates = 0
    hits = []
    for u in range(2, top + 1):
        vmax = min(u - 1, isqrt(bound - u * u))
        allowed = ((1 << (vmax + 1)) - 2) & (odd if u % 2 == 0 else ~odd)
        for p, mask in sieves:
            allowed &= mask[u % p]
            if not allowed:
                break
        while allowed:
            bit = allowed & -allowed
            allowed -= bit
            v = bit.bit_length() - 1
            if gcd(u, v) != 1:
                continue
            candidates += 1
            f, g, h = forms(u, v, sign)
            if (square(f) and square(g)) if positive else square(h):
                hits.append((u, v))
    if verbose:
        print(
            f"norm <= {bound}, sign={sign:+}, sigma={'+' if positive else '-'}, survivors={candidates}, hits={hits}",
            flush=True,
        )
    return hits


def direct(bound, sign, positive):
    result = []
    for u in range(2, isqrt(bound) + 1):
        for v in range(1, u):
            if u * u + v * v > bound or gcd(u, v) != 1 or (u - v) % 2 == 0:
                continue
            f, g, h = forms(u, v, sign)
            if (square(f) and square(g)) if positive else square(h):
                result.append((u, v))
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    bound = int(argv[1]) if len(argv) > 1 else 10**11
    for sign in (-1, 1):
        for positive in (False, True):
            for p in primes(151):
                residues = {i * i % p for i in range(p)}
                table = masks(p, p + 1, sign, positive)
                for i, j in ((i, j) for i in range(p) for j in range(p + 1)):
                    f, g, h = forms(i, j, sign)
                    ok = (
                        (f % p in residues and g % p in residues)
                        if positive
                        else h % p in residues
                    )
                    assert (table[i] >> j) & 1 == ok
            assert run(10000, sign, positive, False) == direct(10000, sign, positive)
            run(bound, sign, positive)
