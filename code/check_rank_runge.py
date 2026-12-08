"""Exact finite Runge computation for the single-column paired case.

Run with a SageMath-enabled Python. See notes/rank-three-one-direction.md.
"""
from math import gcd, isqrt
from sage.all import QQ, PolynomialRing

P = PolynomialRing(QQ, 'z')
z = P.gen()
T = [P(1), z]
for j in range(2, 23):
    T.append(2*z*T[-1]-T[-2])


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def cheb_bound(f):
    total = 0
    while f:
        j = f.degree()
        a = f.leading_coefficient()/T[j].leading_coefficient()
        total += abs(a)
        f -= a*T[j]
    return total


def norm_bound(delta):
    n = delta.degree()//2
    R = P(delta.leading_coefficient().sqrt()*z**n)
    for j in range(n-1,-1,-1):
        R += (delta-R*R)[n+j]/(2*R.leading_coefficient())*z**j
    F = delta-R*R
    check(F and F.degree()<n, 'polynomial part')
    # Deal separately with w=R, including roots with small denominators.
    for a in F.roots(QQ, multiplicities=False):
        check(not (0<abs(a)<1 and ((1+a)/2).is_square() and ((1-a)/2).is_square()),
              'admissible rational root of the remainder')
    b = int(R.denominator())
    check(b.bit_count()==1, 'clearing denominator')
    B = int((b*(5+cheb_bound(R))).floor())
    e = 2*(n-int(F.degree()))
    lo, hi = 0, isqrt(B)+1
    while hi-lo>1:
        mid = (lo+hi)//2
        if mid**e <= B:
            lo = mid
        else:
            hi = mid
    check(lo**e<=B<(lo+1)**e, 'integer root')
    return lo


def candidates(limit):
    # Denominator of z is (a^2+b^2)^2, and the sign of z is handled by the
    # independent signs in each discriminant. Use a>b>0 by circle symmetries.
    for a in range(2,isqrt(limit)+1):
        aa = a*a
        for b in range(1+a%2,min(a,isqrt(limit-aa)+1),2):
            if gcd(a,b)==1:
                bb = b*b
                yield (aa+bb)**2-8*aa*bb, (aa+bb)**2


def multiple(num, den, n, m):
    # Homogeneous T_j(num/den) times den^j for j=n,m.
    a,b = 1,num
    d = den*den
    c = num if m==1 else None
    for j in range(2,n+1):
        a,b = b,2*num*b-d*a
        if j==m:
            c = b
    return b,c*den**(n-m),den**n


def evaluate(x,y,d):
    return [4*x*x+y*y-d*d, x*x+4*y*y-d*d]+[
        (a-b+d)**2+4*(d+a)*(d-b) for a in (x,-x) for b in (y,-y)]


def test(n,m):
    deltas = evaluate(T[n],T[m],P(1))
    limits = [norm_bound(f) for f in deltas]
    masks = []
    for p in (7,11,19,23,31,43,47,59,67,71,79,83,103,107,127,131,139,151):
        squares = {i*i%p for i in range(p)}
        inv = [0]+[pow(i,-1,p) for i in range(1,p)]
        table = [sum(1<<j for j,t in enumerate(evaluate(*multiple(a,1,n,m)))
                     if t%p in squares) for a in range(p)]
        masks.append((p,inv,table))
    examined = 0
    for u,v in candidates(max(limits)):
        examined += 1
        bits = 63
        for p,inv,table in masks:
            # p is inert and a,b are coprime, so v is invertible.
            bits &= table[u*inv[v%p]%p]
            if not bits:
                break
        if not bits:
            continue
        for j,t in enumerate(evaluate(*multiple(u,v,n,m))):
            if bits & (1<<j) and v<=limits[j]**2:
                check(t<0 or isqrt(t)**2!=t, (n,m,j,u,v))
    return max(limits),examined


if __name__=='__main__':
    cases = total = largest = 0
    for n in range(5,23):
        for m in range(3*n//4+1,n):
            if gcd(n,m)!=1:
                continue
            bound, size = test(n,m)
            cases += 1
            total += size
            largest = max(largest,bound)
            print((n,m),bound,size,flush=True)
    print('Ratios:',cases,'largest norm:',largest,'candidates:',total)
