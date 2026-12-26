"""Exact controls for the four-step radical note. Python 3.10+, standard library.
Tests on local squares or integer sizes. No proper global grid is assumed.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, prod

AX = ((1,0),(0,1))
DG = ((1,1),(1,-1))
DIR = AX + DG
rows = [(1,2,4,1),(3,1,2,1),(1,4,2,1),(3,2,1,1),
        (4,-2,1,1),(3,4,2,2),(1,-2,3,1)]
ALL = set(product(range(-1,2),repeat=2))
mid = {(0,0)}
axes = {(x,y) for x,y in ALL if abs(x)+abs(y)==1}
corners = ALL-mid-axes
sets = [mid|axes, mid|corners,
        mid|corners|{(1,0),(-1,0)}, mid|corners|{(0,1),(0,-1)}, ALL]

def form(t,u,v):
    x,y=DIR[abs(t)-1]
    return (1 if t>0 else -1)*(x*u+y*v)

def direction(x,y):
    g=gcd(x,y)
    if x<0 or (x==0 and y<0):
        g=-g
    return (x//g,y//g)

def combinatorics():
    assert len({tuple(sorted([abs(i),abs(j)])) for i,j,_,_ in rows[:6]})==6
    for i,j,t,m in rows:
        for x,y in AX:
            assert form(i,x,y)-form(j,x,y)==m*form(t,x,y)
    u_ext={(2,1),(2,-1)}
    v_ext={(1,2),(1,-2)}
    for W,extra in zip(sets,[set(),set(),u_ext,v_ext,u_ext|v_ext]):
        assert {direction(x-i,y-j) for (x,y),(i,j) in combinations(W,2)}==set(DIR)|extra
    # Direct reduction of the grid lines for the four classes of Section 4.
    patterns=Counter()
    for p in (5,7,11,13,17,19,23,29,31,37,41,43,73):
        for E in (0,1):
            for u,v in product(range(p),repeat=2):
                if not u and not v: continue
                kill={i for i in range(1,5) if form(i,u,v)%p==0}
                Z={(i,j) for i,j in ALL if (E+i*u+j*v)%p==0}
                assert len(Z)<=3 and len(kill)<=1
                if not kill or len(Z)<2: continue
                t=next(iter(kill))
                group=('A' if t<=2 else 'C') if E else ('WA' if t<=2 else 'WC')
                assert len(Z)==(2 if group=='C' else 3)
                cnt=[len(W&Z)-2 if W&Z else 0 for W in sets]
                got=cnt[0],cnt[1],F(sum(cnt[2:4]),2),cnt[4]
                assert got==dict(A=(-1,0,F(1,2),1),C=(0,0,-1,0),
                                 WA=(1,-1,0,1),WC=(-1,1,1,1))[group]
                patterns[group]+=1
    print("Zero patterns",dict(patterns))

def away():
    """Evaluate the two roots directly over finite residue fields."""
    cases=Counter()
    for p in (5,7,11,13,17,19,23,29,31,37,41,43,47,73,97):
        roots={a*a%p:a for a in range(p)}
        units=[r for r in range(p) if (1+r)%p in roots and (1-r)%p in roots]
        for r,s in product(units,repeat=2):
            a=roots[(1+r)%p]*roots[(1-r)%p]%p
            c=roots[(1+s)%p]*roots[(1-s)%p]%p
            for m in (1,2):
                t=(r-s)*pow(m,-1,p)%p
                if t not in units: continue
                for rr,ss in product((a,-a),(c,-c)):
                    count=0
                    for real in (ss,-ss):
                        z=((rr-real)**2+(r-s)**2)%p
                        if p-1 in roots:
                            h=roots[p-1]
                            assert ((rr-real+h*(r-s))%p==0)==(z==0)
                            assert ((rr-real-h*(r-s))%p==0)==(z==0)
                        count+=int(z==0)
                    assert count==(1+int((r*r-1)%p==0) if t==0 else 0)
                    cases[count]+=1
    assert len(cases)==3
    print("Noncenter orientation counts",dict(cases))

def val(n,p):
    assert n
    n=abs(n)
    out=0
    while n%p==0:
        n//=p
        out+=1
    return out

def rootmod(n,p,N):
    """Lift a nonzero square with even order, retaining spare digits."""
    k=val(n,p)
    if k%2: return None
    unit=n//p**k
    a=next((j for j in range(1,p) if (j*j-unit)%p==0),None)
    if a is None: return None
    power=p
    for _ in range(1,N):
        a+=((unit-a*a)//power*pow(2*a,-1,p)%p)*power
        power*=p
    return a*p**(k//2)

def at_center():
    """Lift each of three opposite pairs, evaluate all four terms directly."""
    counts=Counter()
    for p in (17,41):
        N=32
        M=p**N
        i=rootmod(-1,p,N)
        for k in (1,2,3):
            E=p**(2*k)
            pool=list(range(1,p))+[a*p**j for j in range(2,2*k+3)
                                    for a in range(1,9)]
            def phase(r):
                if not r or abs(r)==E: return None
                x=rootmod(E+r,p,N)
                y=rootmod(E-r,p,N)
                if x is None or y is None: return None
                return ((x*y+i*r)%M,(x*y-i*r)%M)
            for t in pool:
                B=phase(t)
                if B is None: continue
                delta=val(t,p)
                for m in (1,2):
                    for s in range(1,p):
                        r=s+m*t
                        A,C=phase(r),phase(s)
                        if A is None or C is None: continue
                        for a,ainv in (A,(-A[1],-A[0])):
                            hs=[]
                            for c,cinv in (C,(-C[1],-C[0])):
                                nums=[a-c,cinv-ainv,-m*B[0],m*B[1]]
                                orders=[val(n%M,p)-2*k for n in nums]
                                assert sum(nums)%M==0
                                loss=2*k+min(orders)
                                hs.append(loss)
                                if loss:
                                    assert sorted(orders[:2])==[delta-2*k,delta+2*k]
                                    assert val((a-c)%M,p)-val(c%M,p)==delta
                                    if delta==2*k:
                                        assert sorted(orders)==[0,0,0,4*k]
                                assert len(set(orders))>1
                                x=val(a%M,p)-2*k
                                y=val(c%M,p)-2*k
                                assert 2*k*abs(x-y)==4*k*k-x*y
                            assert sorted(hs)==[0,min(delta,2*k)]
                            counts['unit' if delta==0 else 'below' if delta<2*k
                                   else 'equal' if delta==2*k else 'above']+=1
    assert len(counts)==4
    print("Center lifts",dict(counts))

def dyadic():
    count=0
    for x,y in product(range(1,128,2),repeat=2):
        if (x*x-1)%64 or (y*y-1)%64:continue
        for r,s in product(range(0,128,8),repeat=2):
            n=(x-y)**2+(r-s)**2
            if not n:continue
            q=F(val(n,2),2)
            assert q==1 or q>=2
            for m in (1,2):
                cost=F(int(q!=val(m,2)),2)
                assert q-cost>=val(m,2)+(F(1,2) if m==1 else 0)
            count+=1
    print("Dyadic tests",count)

def arch():
    count=0
    for E in range(5,58):
        for u in range(2,E):
            for v in range(1,min(u,E-u)):
                if u==2*v:continue
                for W in sets:
                    L=sorted(E+i*u+j*v for i,j in W)
                    g=gcd(u,v)
                    V=max((y-x)*prod(L)//(g*x*y) for x,y in combinations(L,2))
                    assert (2*E*g*V)**2>=u*u*prod(L)*v**(len(W)-2)
                    count+=1
    print("Integer archimedean controls",count)

def rank_and_weights():
    count=0
    for n in product(range(10),repeat=3):
        if not any(n):continue
        z=[s for s in product((-1,1),repeat=3) if sum(x*y for x,y in zip(n,s))==0]
        assert any(all(s[i]!=s[j] for s in z) for i,j in combinations(range(3),2))
        count+=len(z)
    assert F(2,1)/F(3,8)-1==F(13,3)
    assert (1-2*F(3,8))/F(3,8)==F(2,3)
    matrix=[(3,-2,-1,0,-2,-1),(3,-1,-1,-2,0,-1),
            (5,F(-1,2),-2,-1,0,-3),(7,0,-1,0,0,-5)]
    def combine(weights,den):
        return [sum(F(w)*c for w,c in zip(weights,col))/den for col in zip(*matrix)]
    assert combine([7,4,6,0],21)==[3,-1,F(-23,21),F(-2,3),F(-2,3),F(-29,21)]
    assert combine([7,0,4,1],16)==[3,-1,-1,F(-1,4),F(-7,8),F(-3,2)]
    witness=[15,2,0,11,10,21]
    assert all(sum(v*t for v,t in zip(row,witness))==0 for row in matrix)
    # exp(119)<3**119, so the integer comparison below is sufficient.
    assert 24**84 * 3**119 < 4**(19*21)
    print("Annihilated sign triples",count,"and both exact combinations passed")

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Run with assertions enabled")
    combinatorics()
    away()
    at_center()
    dyadic()
    arch()
    rank_and_weights()
