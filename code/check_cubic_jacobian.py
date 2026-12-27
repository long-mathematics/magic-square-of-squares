"""Independent exact computation for y^2=1−t^8 over K=Q(i). Run with Python+SymPy.

Given the rank-zero argument and standard uniqueness of reduced Mumford
representations, no reliance on the details of Cantor's group law is needed
for completeness: the 128 distinct reduced pairs attain the size bound.
Factoring is only used to find explicit linear divisors. Remaining cubic
pairs are rejected by a direct witness over Q_17 even without irreducibility.
"""
from math import gcd
from itertools import product
from collections import Counter
from sympy import I, Poly, QQ_I, Symbol, cancel

assert __debug__, "Run without -O"
X=Symbol("X")
def P(f):
    return Poly(f,X,domain=QQ_I)

# X=1/(1−t), Y=y X^4 gives Y^2=F(X)
F=P(X**8-(X-1)**8)
zero=P(1),P(0)

def reduction_bound():
    for p,expected in [(5,(8,0,-20,16)), (13,(8,0,-52,144))]:
        def chi(n):
            s=pow(n%p,(p-1)//2,p)
            return -1 if s==p-1 else s
        d=next(j for j in range(2,p) if chi(j)==-1)
        # Quartic y²=1−u⁴ has two rational points at infinity.
        elliptic=p+2+sum(chi(1-x**4) for x in range(p))
        # Genus-two curve B:v²=u^5−u.
        c1=sum(chi(x**5-x) for x in range(p))
        c2=0
        for a,b in product(range(p),repeat=2):
            # chi over F_{p^2} is chi of norm.
            u,v=a*a+d*b*b, 2*a*b
            u,v=u*u+d*v*v-1, 2*u*v
            r,s=a*u+d*b*v,a*v+b*u
            c2+=chi(r*r-d*s*s)
        jb=1+(1+p)*c1+(c1*c1+c2)//2+p*p
        assert (elliptic,c1,c2,jb)==expected
        print('p, E, c1, c2, J_B, J_H',p,elliptic,c1,c2,jb,elliptic*jb)
    assert gcd(128,1152)==128 and 1152%5!=0 and 128%13!=0

def add(A,B):
    u,v=A
    a,b=B
    if A==zero:return B
    if B==zero:return A
    s,t,g=u.gcdex(a)
    h,w,d=(P(1),P(0),g) if (v+b).is_zero else g.gcdex(v+b)
    U=(u*a).exquo(d*d)
    V=(h*s*u*b+h*t*a*v+w*(v*b+F)).exquo(d).rem(U)
    while U.degree()>3:
        U=(F-V*V).exquo(U).monic()
        V=(-V).rem(U)
    return U,V

def enumerate_pairs():
    G=[(u.monic(),P(0)) for u,_ in F.factor_list()[1]]
    G+=[(P(X-1),P(1)),(P(X),P(I))]
    S={zero}
    for g in G:
        for a in list(S):
            b=add(a,g)
            while b not in S:
                S.add(b)
                assert len(S)<=128
                b=add(b,g)
    assert len(S)==128
    for U,V in S:
        assert U.LC()==1 and V.degree()<U.degree()<=3
        assert (F-V*V).rem(U).is_zero
    counts=Counter(U.degree() for U,V in S)
    assert counts=={0:1,1:7,2:25,3:95}
    print('reduced pairs by degree', counts)
    return S

def reject(S):
    bad=Counter()
    for U,V in S:
        if U.degree()<3:continue
        if any(R.degree()==1 and U.rem(R).is_zero for R,_ in U.factor_list()[1]):
            continue
        t=P(cancel(U.as_expr().subs(X,1/(1-X))*(1-X)**3)).monic()
        assert t.degree()==3
        bad[t]+=1
    assert len(bad)==16 and set(bad.values())=={2}
    for t in sorted(bad,key=str):
        den,W=t.clear_denoms(convert=True)
        assert int(den)%17!=0
        # Hensel: simple root for the embedding i -> 4 mod 17
        q=W.as_expr().subs(I,4)
        roots=[a for a in range(17) if q.subs(X,a)%17==0
               and q.diff(X).subs(X,a)%17 and pow(1+a**4,8,17)==16]
        assert roots
        print('t-polynomial, witness',t.as_expr(),roots[0])
    print('32 cubic pairs rejected over Q_17')

if __name__=='__main__':
    reduction_bound()
    reject(enumerate_pairs())
