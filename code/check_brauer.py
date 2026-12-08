"""Exact finite-field checks of the anti-invariant Frobenius polynomials."""

from functools import lru_cache
from itertools import product


class Field:
    """F_p[x]/(x^n + ax + b), for n=2 or 3. Use the prime field for n=1."""

    def __init__(self, p, n):
        self.p, self.n, self.q = p, n, p**n
        if n == 1:
            self.a = self.b = 0
        else:
            self.a, self.b = next(
                (a, b)
                for a, b in product(range(p), repeat=2)
                if all((i**n + a * i + b) % p for i in range(p))
            )
        self.d = [[x // p**j % p for j in range(n)] for x in range(self.q)]
        self.chi = [-1] * self.q
        for i in range(1, self.q):
            self.chi[self.mul(i, i)] = 1
        self.chi[0] = 0
        assert sum(self.chi) == 0
        self.fr = [self.power(i, p) for i in range(self.q)]

    def mul(self, x, y):
        n, p = self.n, self.p
        c = [0] * (2 * n - 1)
        for i, u in enumerate(self.d[x]):
            for j, v in enumerate(self.d[y]):
                c[i + j] += u * v
        for j in range(2 * n - 2, n - 1, -1):
            c[j - n] -= c[j] * self.b
            c[j - n + 1] -= c[j] * self.a
        return sum((c[i] % p) * p**i for i in range(n))

    def power(self, x, m):
        u = 1
        while m:
            if m % 2:
                u = self.mul(u, x)
            x = self.mul(x, x)
            m //= 2
        return u

    def translate(self, x, k):
        return x - x % self.p + (x + k) % self.p

    def row(self, x):
        # chi(x-v) in increasing order of v, using digitwise subtraction.
        p = self.p
        indices = [0]
        for digit in reversed(self.d[x]):
            indices = [i * p + (digit - j) % p for i in indices for j in range(p)]
        return [self.chi[i] for i in indices]


@lru_cache(None)
def traces(p, n):
    F = Field(p, n)
    base = [a * b for a, b in zip(F.chi, F.row(1))]
    total = [0, 0]
    seen = set()
    for s in range(F.q):
        if s in seen:
            continue
        orbit = {s, F.fr[s], F.fr[F.fr[s]]}
        seen.update(orbit)
        factor = len(orbit) * F.chi[F.translate(s, -1)] * F.chi[p - 1]
        for a in (1, 2):
            u, v = F.translate(s, a), F.translate(s, -a)
            A, C = F.row(F.mul(u, u)), F.row(F.mul(v, v))
            total[a - 1] += factor * sum(x * y * z for x, y, z in zip(base, A, C))
    assert len(seen) == F.q
    return tuple(total)


def polynomial(p, a):
    u, v, w = [traces(p, n)[a - 1] for n in (1, 2, 3)]
    assert (u * u - v) % 2 == 0
    b = (u * u - v) // 2
    assert (u * b - u * v + w) % 3 == 0
    c = (u * b - u * v + w) // 3
    if a == 1:
        assert b and abs(c) == abs(p * b)
        eps = c // (p * b)
        return [1, -u, b, -c, eps * p**3 * u, -eps * p**5]
    assert c
    return [1, -u, b, -c, b * p**2, -u * p**4, p**6]


def evaluate(poly, x):
    value = 0
    for c in poly:
        value = x * value + c
    return value


def check():
    # Each tuple gives q-power traces for q=p,p^2,p^3, then det(pI-F).
    expected = {
        (13, 1): ((7, 77, 1183), 2**7 * 13**3),
        (17, 1): ((3, -539, -16413), 2**10 * 17**3),
        (11, 2): ((2, -266, -2254), 2**9 * 11**4),
        (17, 2): ((-14, -506, -2894), 2**11 * 17**4),
    }
    for (p, a), (target, det) in expected.items():
        sums = tuple(traces(p, n)[a - 1] for n in range(1, 4))
        assert sums == target
        coeffs = polynomial(p, a)
        assert evaluate(coeffs, p) == det
        print(f"a={a}, p={p}, traces={sums}, P={coeffs}, P(p)={det}")


if __name__ == "__main__":
    check()
