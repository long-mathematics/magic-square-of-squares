"""Check the Chebyshev computations in notes/rank-three-gap.md."""
from fractions import Fraction as Q
from itertools import product
from math import gcd


def add(*terms):
    out = {}
    for a in terms:
        for k,v in a.items():
            out[k] = out.get(k,0)+v
    return {k:v for k,v in out.items() if v}


def scale(a,f):
    return {k:v*a for k,v in f.items()}


def mul(a,b):
    return add(*({k:Q(v*w,2)} for i,v in a.items() for j,w in b.items()
                  for k in [i+j,abs(i-j)]))


def T(n,c=1):
    return {n:Q(c)}


def verify(F,R,n):
    rest = add(F,scale(-1,mul(R,R)))
    j = max(rest)
    assert j < n
    lead = rest[j]*2**max(0,j-1)
    assert lead.denominator.bit_count()==1
    odd = abs(lead.numerator)
    while odd%2==0:
        odd //= 2
    assert odd in (1,3,7,11,13,17)
    return rest


def check(n,m):
    d = 2*m-n
    for a,b in [(1,4),(2,1)]:
        F = add(scale(a*a,mul(T(n),T(n))),scale(b,mul(T(m),T(m))),T(0,-1))
        R = T(n,a) if d<0 else add(T(n,a),T(d,Q(b,2*a)))
        rest = verify(F,R,n)
        if d>0:
            assert rest==add(T(0,Q(b,2)-1),T(2*(n-m),Q(-b,2)),
                             scale(Q(-b*b,4*a*a),mul(T(d),T(d))))
    for s,t in product((-1,1),repeat=2):
        x,y = T(n,s),T(m,t)
        u = add(x,scale(-1,y),T(0))
        F = add(mul(u,u),scale(4,mul(add(x,T(0)),add(T(0),scale(-1,y)))))
        R = add(x,scale(-3,y),T(0,3))
        if d>0:
            R = add(R,T(d,-4*s))
            assert add(F,scale(-1,mul(R,R)))==add(
                T(0,-8),T(m,12*t),T(2*(n-m),4),scale(-24*s*t,mul(T(d),T(m))),
                T(d,24*s),scale(-16,mul(T(d),T(d))))
            e = 3*m-2*n
            if e>=0:
                R = add(R,T(e,(-6 if e==0 else -12)*t))
        rest = verify(F,R,n)
        if 2*n==3*m:
            assert rest[2]*2==(-104 if t<0 else -56)
        if 2*n<3*m:
            j=max(4*m-2*n,3*n-3*m)
            assert max(rest)==j
            assert rest[j]==-44*(j==4*m-2*n)+12*s*t*(j==3*n-3*m)


if __name__=='__main__':
    count=0
    for n in range(2,81):
        for m in range(1,n):
            if gcd(n,m)==1 and 3*n>4*m and n!=2*m:
                check(n,m)
                count+=1
    print('Chebyshev checks passed for',count,'coprime ratios.')
