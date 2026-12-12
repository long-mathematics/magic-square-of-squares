#!/usr/bin/env python3
"""Exact checks of selected inequalities in notes/tower-bound.tex.

Run with ordinary Python 3.10 or later, without -O. This is a check of the
numerical margins. It does not verify the geometric or arithmetic theorems.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb


def check_grid():
    # In coordinates x=(E-A-B,E-A,E), we have A=x3-x2, B=x2-x1.
    forms = [(-j, j-i, 1+i) for i, j in product((-1, 0, 1), repeat=2)]
    assert max(abs(c) for f in forms for c in f) <= 3
    for f, g in combinations(forms, 2):
        assert any(f[a]*g[b] != g[a]*f[b] for a, b in combinations(range(3), 2))
    assert max(sum(sum(c*d for c, d in zip(x, f)) % 3 == 0 for f in forms)
               for x in product(range(3), repeat=3) if any(x)) == 3
    # A root valuation v1 >= v2 >= v3 >= 0 contributes excess
    # (2v1+2v2-1)-(v1+v2+v3) = (v1-1)+(v2-v3).
    # For general orders, write v_i=a*e_i+r_i. The grouping loss is
    # a-1+sum(r_i), at most 3(a-1). A single form costs at most 2(a-1).
    assert 9*200 + 9*8*200**2 < 10**7
    assert 1-Q(27, 100) > Q(1, 10**6)
    assert (2+Q(1, 10**4)-Q(1, 10**6))*(1-Q(6, 10**9)) > 2+Q(1, 10**6)


def check_curves():
    assert 828*24 == 4*4968
    # r=an <= n+2g, with 2g/(2g-2) <= 2.
    assert 4968+2 <= 4970
    # H^0 dimension minus the Riemann-Hurwitz jet cost is at least
    # (10^4/4970-1)n^3 + 1 - (n-1)(n-2)/2. Its leading term exceeds n^3.
    assert Q(10**4, 4970)-1 > 1
    for n in (4, 5, 8, 10, 128, 256, 1024, 10**6):
        for m in (3, n*n+2):
            k = 10**4 * n*n
            j = k*(m-2)-n*n
            dim = comb(j+2, 2)-comb(j-n+2, 2)
            assert dim > k*(n*(m-2)-Q(n, 4970))
            assert Q(j, k) == m-2-Q(1, 10**4)
        for g in (max(2, 1+(n+2*4968-1)//(2*4968)), (n-1)*(n-2)//2):
            r = ((2*g+n)//n)*n
            assert 2*g+1 <= r <= min(n*n, 4970*(2*g-2))


def check_concentration():
    R = 10**7  # Lower endpoint. All upper estimates below decrease with R.
    eps, tau = Q(1, 10**9), Q(1, 10**10)
    # Use s>=R^100 and 1/A<=1/R^6 as cheap lower and upper bounds.
    for m in (2, 3):
        for w in (0, m):  # Gain is affine in sum of the coordinate weights.
            available = (1-2*eps-Q(1, R**6))*(w+Q(1, 10**6))
            cost = (1+eps)*(w+Q(m, R**3))
            assert available-cost > Q(1, 10**7)
        assert m*tau <= eps and tau+tau/(8*m) <= eps/2
        assert 2*(2*m+1)*Q(1, R**4) < eps/2  # Translation loss / A
        assert Q(2*m, R**4) < tau/(8*m)
        # log of the volume ratio is <= m^2/s^3, which is < log(2).
        assert Q(m*m, R**3) < Q(1, 2)
        assert tau*10**14/(64*m) > 52
        # Multiply the tail estimate by R^45. Use e<3 and mv+1>=s.
        scaled_tail = 2*(Q(6*m, R**7)+(32*m/tau)**2/R**55)
        assert scaled_tail < 1
        # Divide both sides of the dimension estimate by D^m N_+.
        assert Q(3*9**m, R**(43-m)) < (tau/(2*m))**m/2


def check_tower():
    # Bounds at the top of the towers, without constructing them.
    # log2(10)<10/3 follows from 10^3<2^10.
    assert 10**3 < 2**10
    assert 7*10**14*Q(10, 3) < 3*10**15
    assert 2*3*10**15+10 < 10**16
    assert 10**16+100 < 10**17
    # T_i(u+1)>T_i(u)^(10^15) for i>=3, u>=100.
    assert 2**100 > 15*Q(10, 3)
    # The separate six-level bound absorbs (15n)^(4*10^16)
    # into sqrt(L) using 15n <= N^2.
    assert 2*4*10**16 < 10**20//2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that the checks are active.")
    for check in (check_grid, check_curves, check_concentration, check_tower):
        check()
        print(check.__name__, "OK")
