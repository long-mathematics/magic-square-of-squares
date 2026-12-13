"""Exact numerical inequalities in notes/determinant-search.md (standard Python)."""
from fractions import Fraction as Q
from math import comb, isqrt

if not __debug__:
    raise SystemExit("Assertions must be enabled")

def hx(d):
    return sum(comb(6, j)*comb(d+2-j, 2) for j in range(min(d, 6)+1))

def castelnuovo(d):
    # d <= 2**(r-1) for the proper span P^r, and d<=21 if r=8 here.
    r = (d-1).bit_length()+1
    if d == 1:
        return 0
    m, b = divmod(d-1, r-1)
    return comb(m, 2)*(r-1)+m*b

def surface(d, n, t, alpha, extra):
    r = isqrt(2*n)
    loss = Q(comb(r+2, 3), n)
    gap = alpha*(r-loss)+t*Q(12, 25)-d
    cost = 2*alpha+extra
    assert n > 0 and gap > 0 and cost < Q(37, 100)
    print("D", d, "N", n, "r", r, "height gap", gap, "cost", cost)

def curve(d, alpha):
    j = 256
    n = comb(j+2, 2)-comb(j+2-d, 2)
    gap = alpha*Q(n-1, 2)-j
    assert gap > 0 and alpha < Q(37, 100)
    print("curve degree", d, "N", n, "height gap", gap)

if __name__ == "__main__":
    assert all(hx(d) == 32*d*d-96*d+112 for d in range(4, 501))
    genera = [castelnuovo(d) for d in range(1, 22)]
    print("genus bounds", genera)
    assert all(2*g < 2+3*d for d, g in enumerate(genera, 1))
    large, small = Q(1849, 10000), Q(947, 10000)
    assert Q(12, 25)*Q(3, 8) == Q(18, 100)
    surface(4000, hx(4000)-256*240**2, 240, large, 0)
    surface(500, hx(500)+2*hx(499)+hx(498), 0, small, Q(18, 100))
    curve(22, min(large, small))
    curve(12, Q(17, 100))
