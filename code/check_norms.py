"""Exact algebra and count checks for simultaneous-norms.md and norm-curves.md."""
from itertools import product
from math import comb,prod
import sympy as s

def levels():
    a,z,x,y,T=s.symbols("a z x y T")
    S=1+x+y
    P=x*y
    zz=S**3/P
    aa=S*(x+y+P)/P
    F=z**2+4*(1-a)*z+2*a**2
    G=s.cancel(z**2*F.subs(z,a**3/z))
    D=-4*z**2+(a*a+18*a-27)*z-4*a**3
    assert s.cancel((1+x**4+y**4)-(P/S)**2*F.subs({z:zz,a:aa}))==0
    assert s.cancel((1+x**4+y**4)*(1+x**-4+y**-4)
                    -(F*G/(a*z)**2).subs({z:zz,a:aa}))==0
    assert s.cancel(s.discriminant(T**3-T**2+a*T/z-1/z,T)-D/z**3)==0
    assert s.expand(s.resultant(F,G,z)-a**7*(a-4)*(a-2)**2*(a*a-8*a+4))==0
    assert s.expand(s.resultant(F,D,z)-2*a*a*(((a-5)**2-8)**2+8))==0
    assert s.expand((F*G-8*F**2).subs(a,2))==0
    assert s.cancel(aa-1-(1+x)*(1+y)*(x+y)/P)==0
    print('level, discriminant, two resultants and exceptional level passed')

def signs():
    rows=[(1,)+t for t in product([1,-1],repeat=3)]
    triples=[(-1,-1,1,0),(-1,1,0,1),(2,0,-1,-1),(0,2,-1,1)]
    for lam in triples:
        J=[j for j,c in enumerate(lam) if c]
        for tail in product((1,-1),repeat=2):
            sig=(1,)+tail
            sizes=[0]*4
            for row in rows:
                sgn=[row[j]*sig[i] for i,j in enumerate(J)]
                if sum(sgn)<0:sgn=[-a for a in sgn]
                sizes[0 if min(sgn)>0 else 1+sgn.index(-1)]+=1
            assert sizes==[2]*4
    for p,n in ((5,4),(17,16),(41,32)):
        assert 1+sum((x**3+x-y*y)%p==0 for x in range(p) for y in range(p))==n
    for p in (5,13):
        assert 1+sum((x**3-x-y*y)%p==0 for x in range(p) for y in range(p))==8
    for a,b,c,d in product((1,-1),repeat=4):
        assert any(abs(v)==3 for v in (2*a-c,2*a-d,2*b-c,2*b+d))
    t,z=s.symbols('t z')
    X=2*(z+1)/t**2
    Y=2*X/t
    assert s.cancel(Y**2-X**3+4*X+8*(z+1)*(z*z-1-t**4)/t**6)==0
    print('16 projections, finite reductions of boundary elliptic curve passed')

def algebra():
    A,Y,Z,a,b,E=s.symbols('A Y Z a b E')
    vals=[2*A+u*Y+v*Z for u,v in product((1,-1),repeat=2)]
    P=prod(vals)
    assert s.expand(P-((4*A**2-Y**2-Z**2)**2-4*Y**2*Z**2))==0
    assert s.expand(s.expand(P).subs({A**2:E**2-a**2,Y**2:E**2-(a+b)**2,
                                      Z**2:E**2-(a-b)**2})-16*E**2*b**2)==0
    assert s.cancel(sum(t/x for t,x in zip([1,-1,-1,1],vals))-16*A*Y*Z/P)==0
    t,v=s.symbols('t v')
    x,y=a*t**2,a*t*v
    assert s.expand((y*y-x**3-a*b*x).subs(v**2,a*t**4+b))==0
    print('gap and elliptic identities passed')

def counts():
    for bound,step,A,B,expect in [(100000,16,5,4,4805487021600),
                                   (32000,16,2,1,917846888640),
                                   (40000,8,5,4,2042139132000)]:
        ps=[p for p in s.primerange(2,bound+1) if p%step==1 and pow(2,(p-1)//4,p)==1]
        count=480*sum(comb(sum(p<q and q*B<=A*p for q in ps),5) for p in ps)
        assert count==expect
        print(bound,len(ps),count)

if __name__=='__main__':
    levels()
    signs()
    algebra()
    counts()
