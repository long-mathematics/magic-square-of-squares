"""Finite checks for Three tied valuations. Python 3, no dependencies."""
from itertools import product, combinations
from fractions import Fraction as Q

ROWS = [(1,)+a for a in product((1,-1),repeat=3)]
LAM = [(-1,-1,1,0),(-1,1,0,1),(2,0,-1,-1),(0,2,-1,1)]
assert __debug__, "Do not run with -O"


def wall_check():
    # Reduce c_k (c_i + c_j t^4) at a signed tie.
    for i, j in combinations(range(4), 2):
        hits = [L for L in LAM if L[i]*L[j]]
        assert len(hits) == 2
        det = hits[0][i]*hits[1][j]-hits[1][i]*hits[0][j]
        assert abs(det) in (1, 2)
    for d in (2,3):
        L = next(L for L in LAM if abs(L[0])==2 and L[d])
        a,b = [L[j] for j in range(4) if j!=d and L[j]]
        assert abs(a*a-b*b) == 3


def pairs(V):
    a,b,c,d=V
    return (a+b,a-b,2*(c+d),2*(c-d),a-c,2*a-c,
            a-d,2*a-d,b-c,2*b-c,b+d,2*b+d)


def flips(V):
    for L in LAM:
        for i in range(4):
            if L[i]:
                yield L[i]*sum(L[j]*V[j] for j in range(4) if j!=i)


def finite(p):
    sq = {a*a%p for a in range(p)}
    fourth = {a**4%p for a in range(1,p)}
    out=[]
    for s in ROWS:
        surviving=set()
        for zero in range(5):  # 0 all units, i means slot i has larger valuation
            for vals in product(fourth,repeat=3):
                V=tuple((j!=zero)*e*a for j,(e,a) in enumerate(zip(s,(1,)+vals),1))
                ok=all(a%p in sq for a in pairs(V))
                assert ok==all(a%p in sq for a in flips(V))
                if ok:
                    surviving.add(zero)
        predicted=set()
        if s[0]==s[2]==s[3]: predicted.add(2)
        if s[1]==s[2]==-s[3]: predicted.add(1)
        assert surviving==predicted
        out.append(''.join(map(str,sorted(surviving))) or '-')
    # A unique minimum would force 2 square.
    for j in range(4):
        V=tuple(int(i==j) for i in range(4))
        assert not all(a%p in sq for a in flips(V))
    print(p,out)


def ordp(a,p):
    a=abs(a)
    assert a
    e=0
    while a.numerator%p==0:
        e+=1
        a/=p
    while a.denominator%p==0:
        e-=1
        a*=p
    return e


def quadratic_five():
    # F_5[t]/(t^2 - 2), represented by pairs, without dependencies.
    F = list(product(range(5),repeat=2))
    def sq(x):
        a,b=x
        return ((a*a+2*b*b)%5,2*a*b%5)
    S={sq(x) for x in F}
    G={sq(x) for x in S if x!=(0,0)}
    def sub(n,x):
        return ((n-x[0])%5,-x[1]%5)
    def add(n,x):
        return ((n+x[0])%5,x[1])
    signs={(1,0),(4,0)}
    assert len(G)==6 and signs.issubset(G)
    assert {x for x in G if sub(1,x) in S and add(1,x) in S}==signs
    assert {x for x in G if sub(1,x) in S and sub(2,x) in S}==signs
    for B,C,D in product((1,-1),repeat=3):
        assert 1==C or 1==D or B==C or B==-D
    print("F_25 gives signs and a connected graph.")


def exception():
    # For exceptional slot 1 or 2 use q_j=e_j times the leading W_j.
    # In either pair order i<j the coefficient is (lambda_i/lambda_j) q_i q_j.
    for d in (0,1):
        hits=[L for L in LAM if L[d]]
        assert len(hits)==3
        J=[i for i in range(4) if i!=d]
        sol=[]
        for u,v in product((1,-1),repeat=2):
            q=dict(zip(J,(1,u,v)))
            coeffs=set()
            for L in hits:
                i,j=[x for x in J if L[x]]
                assert abs(L[i])==abs(L[j])
                coeffs.add(L[i]*L[j]*q[i]*q[j])
            if len(coeffs)==1: sol.append((u,v))
        assert sol==[(1,-1) if d==0 else (1,1)]


def old_example():
    for m,s in enumerate(ROWS,1):
        U=[]
        for i in range(4):
            u=Q(1)
            for k,r in enumerate(ROWS,1):
                if s[i]!=r[i]: u*=Q(m-k,m+k)**4
            U.append(u)
        assert all(flips([a*b for a,b in zip(U,s)]))
        obstruction=[]
        for p in (3,5,7,11,13):
            v=tuple(ordp(z,p) for z in U)
            if sorted(v)[1]!=sorted(v)[2]:
                obstruction.append((p,v))
        assert obstruction
        print(m,obstruction[0])


def locally_split_data():
    # One common number field suffices to split all nonzero rational tests.
    # This checks formal leading data only, with no claim of a curve.
    for s in ROWS:
        U=[Q(16)**j for j in range(4)]
        V=[t*u for t,u in zip(s,U)]
        assert all(flips(V))
        for L in LAM:
            assert sum(t*a for t,a in zip(L,V))*sum(t/a for t,a in zip(L,V))
    print("All 16 oriented rows pass the nonvanishing checks, up to reversal.")


if __name__=="__main__":
    wall_check()
    exception()
    quadratic_five()
    for p in (5,13): finite(p)
    old_example()
    locally_split_data()
