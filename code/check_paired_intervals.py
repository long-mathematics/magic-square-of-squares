"""Exact checks for paired-intervals.md. Standard Python 3.10+, no search software."""
import json
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt
from pathlib import Path

DATA = Path(__file__).with_name("paired_intervals.json")
# Mixed, light edges, light corners. W squared is 4 times the discriminant.
LIMITS = (25**4, 25**4, 25**6)


def require(condition, message):
    if not condition:
        raise ValueError(message)


@cache
def series(mode, length):
    """F^2 = a^2 + b*s + c*s^2. For mixed pairs F*G = 6*(1-s)."""
    a, b, c = [(1, -6, 1), (1, 0, 4), (2, 0, 1)][mode]
    F, G = [a], [6 if mode == 0 else 0]
    for i in range(1, length+1):
        target = b if i == 1 else c if i == 2 else 0
        value = Fraction(target - sum(F[j]*F[i-j] for j in range(1, i)), 2*a)
        F.append(int(value) if value.denominator == 1 else value)
        if mode == 0:
            G.append((-6 if i == 1 else 0) - sum(F[j]*G[i-j] for j in range(1, i+1)))
        else:
            G.append(0)
    return F, G


def product_poly(P, Q):
    out = defaultdict(int)
    for (m, i), c in P.items():
        for (n, j), d in Q.items():
            out[m+n, i+j] += c*d
    return {key: value for key, value in out.items() if value}


def linear(*terms):
    out = defaultdict(int)
    for c, P in terms:
        for key, v in P.items():
            out[key] += c*v
    return {key: value for key, value in out.items() if value}


def squared(mode):
    """Build W^2 from 2*x = X + 1/X, 2*y = X*s + 1/(X*s)."""
    x = {(1, 0): 1, (-1, 0): 1}
    y = {(1, 1): 1, (-1, -1): 1}
    unit = {(0, 0): 1}
    xx, yy = product_poly(x, x), product_poly(y, y)
    if mode:
        return linear((1 if mode == 1 else 4, xx), (4 if mode == 1 else 1, yy),
                      (-4, unit))
    return linear((1, xx), (1, yy), (-6, product_poly(x, y)),
                  (12, x), (-12, y), (20, unit))


def verify_multiplier(h, mode, k, a):
    """Verify the expansion and size requirements, then return A^2 W^2 - B^2."""
    r = len(a)-1
    require(type(k) is int and all(type(c) is int for c in a), "nonintegral data")
    require(1 <= k and 0 <= r <= h-k-2 and any(a), "bad degrees")
    A = {i: a[abs(i)] for i in range(-r, r+1) if a[abs(i)]}
    F, G = series(mode, 2*h+2)

    def coeff(H, j):
        return sum(c*H[j-i] for i, c in A.items() if j >= i)

    require(all(coeff(F, j) == 0 for j in range(h-k+1, h+k+1)), "AF gap")
    require(all(coeff(G, j) == coeff(G, -j) for j in range(1, k)), "AG gap")
    P = {i: coeff(F, i) for i in range(-r, h-k+1)}
    R = {i: coeff(G, -abs(i)) for i in range(-r, r+1)}
    require(all(int(v) == v for v in [*P.values(), *R.values()]), "denominator")
    B = {(0, i): int(c) for i, c in R.items() if c}
    for i, c in P.items():
        if c:
            B[1, i] = B[-1, -i] = int(c)
    size = 10*sum(map(abs, A.values())) + sum(map(abs, B.values()))
    require(size < LIMITS[mode]**k, "insufficient size bound")
    A2 = {(0, i): c for i, c in A.items()}
    return linear((1, product_poly(product_poly(A2, A2), squared(mode))),
                  (-1, product_poly(B, B)))


def sample_slopes(h):
    """All ties for exponents m*N - i*g with -2 <= m <= 2, and open gaps."""
    cuts = sorted({Fraction(j, d) for d in range(1, 5) for j in range(d+1)})
    for left, right in zip(cuts, cuts[1:]):
        yield h+left
        yield h+(left+right)/2


def leading(H, slope, sign_x, sign_s):
    n, g = slope.numerator, slope.denominator
    levels = defaultdict(int)
    for (m, i), c in H.items():
        levels[m*n-i*g] += sign_x**(m % 2) * sign_s**(i % 2) * c
    degree = max((j for j in levels if levels[j]), default=None)
    return 0 if degree is None else abs(levels[degree])


def no_split_square(d):
    """Conservative test excluding p^2 | d for every prime p = 1 mod 4."""
    if not d:
        return False
    for p in (2, 3, 7, 11, 19, 23, 31, 43, 47, 59, 67, 71, 79, 83):
        while d % p == 0:
            d //= p
    p = 5
    while p*p <= d and p <= 5000:
        if d % (p*p) == 0:
            return False
        while d % p == 0:
            d //= p
        p += 4
    # If trial division stopped early, refuse to certify a large cofactor.
    return d < p*p


def large_denominators():
    tables = json.loads(DATA.read_text())
    count = cases = 0
    for h in range(6, 101):
        require(len(tables[str(h)]) == 3, "missing placement")
        for mode, certificates in enumerate(tables[str(h)]):
            polys = [verify_multiplier(h, mode, k, a) for k, a in certificates]
            count += len(polys)
            signs = list(product([1, -1], repeat=2)) if not mode else [(1, 1)]
            for slope, (u, v) in product(sample_slopes(h), signs):
                d = gcd(*(leading(H, slope, u, v) for H in polys))
                require(no_split_square(d), (slope, mode, u, v, d))
                cases += 1
    print(f"{count} multipliers, {cases} leading coefficient checks")


def small_denominators():
    # D = (a^2 + b^2)^2 < 25^6, so a < 125. Both signs of z are covered.
    count = 0
    for a in range(2, 125):
        for b in range(1+a % 2, a, 2):
            D = (a*a+b*b)**2
            if D >= max(LIMITS) or gcd(a, b) != 1:
                continue
            z_num = D-8*a*a*b*b
            for g in range(1, 6):
                if D**g >= max(LIMITS):
                    break
                # V[j] = D^j T_j(z_num / D)
                V = [1, z_num]
                for j in range(2, 101*g):
                    V.append(2*z_num*V[-1] - D*D*V[-2])
                for n in range(6*g, 101*g):
                    if gcd(n, g) != 1:
                        continue
                    x, y, d = V[n], V[n-g]*D**g, D**n
                    values = [4*x*x+y*y-d*d]
                    if D**g < LIMITS[1]:
                        values.append(x*x+4*y*y-d*d)
                    if D**g < LIMITS[0]:
                        values.extend((u-v+d)**2 + 4*(d+u)*(d-v)
                                      for u, v in product((x, -x), (y, -y)))
                    for t in values:
                        require(t < 0 or isqrt(t)**2 != t, (a, b, n, g, t))
                        count += 1
    print(f"{count} discriminant tests, no squares")


if __name__ == "__main__":
    large_denominators()
    small_denominators()
