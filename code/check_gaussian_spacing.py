"""Finite controls for the Gaussian spacing argument. Python 3.10+, SymPy."""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import gcd, lcm, isqrt, prod
from collections import defaultdict, Counter
import sympy as sp

def norm(x):
    return x[0]**2+x[1]**2

def add(x, y):
    return (x[0]+y[0], x[1]+y[1])

def neg(x):
    return (-x[0], -x[1])

def mul(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c

def divexact(x, y):
    t = mul(x, (y[0], -y[1]))
    n = norm(y)
    assert t[0] % n == t[1] % n == 0
    return t[0]//n, t[1]//n

def ggcd(x, y):
    while norm(y):
        t = mul(x, (y[0], -y[1]))
        n = norm(y)
        q = tuple((a+n//2)//n for a in t)
        x, y = y, add(x, neg(mul(q, y)))
    return x

def square_unit(x):
    n = isqrt(norm(x))
    if n*n != norm(x):
        return False
    for t in x:
        if (n+t)%2 == 0 and all(2*isqrt((n+a)//2)**2 == n+a for a in (t,-t)):
            return True
    return False

def short_relations():
    states = {m for m in combinations_with_replacement(range(6),3)
              if gcd(*m)==1 and any(sum(a*b for a,b in zip(m,w))%6==0
                                   for w in product((-1,1),repeat=3))}
    def mod9(m):
        for v in (0,3,6):
            for eps in product((-1,1),repeat=3):
                if sum(h*s*(1-5*v*j) for h,s,j in zip(m,eps,(-1,0,1)))%9==0:
                    return True
        return False
    bad={m for m in states if not mod9(m)}
    assert bad=={(1,1,4),(1,2,5),(2,5,5),(4,5,5)}
    assert states-bad=={(0,1,1),(0,1,5),(1,1,2),(1,2,3),
                        (1,3,4),(1,4,5),(2,3,5),(3,4,5)}
    print("Short patterns",sorted(states),"excluded at 9",sorted(bad))
    assert Fraction(3,2)-Fraction(5,24)-Fraction(2,32)>Fraction(9,8)
    assert (12-Fraction(1,2)-3*Fraction(5,6))/8==Fraction(9,8)
    assert 1-Fraction(33,32)*Fraction(31,32)==Fraction(1,1024)
    assert (18*31+40,12*31+89,6*31+31)==(598,461,217)
    assert 2**461+2**217+10<2**462

def check_345():
    # Two tests. One works in the smooth group by repeated addition.
    # The second uses homogeneous division-polynomial coordinates and
    # the homogenized third summation polynomial, including infinity.
    for p,coeffs,expect in [(19,[(4,3,5)],9),(43,[(3,4,5),(3,5,4)],25)]:
        roots={a*a%p:a for a in range(p)}
        pairs=[(u,v) for u,v in product(range(p),repeat=2)
               if all((1+i*u+j*v)%p in roots
                      for i,j in product((-1,0,1),repeat=2))]
        assert len(pairs)==expect
        for u,v in pairs:
            c=-u*u
            def addp(P,Q):
                if P is None: return Q
                if Q is None: return P
                x,y=P
                z,w=Q
                if x==z:
                    if (y+w)%p==0: return None
                    m=(3*x*x+c)*pow(2*y,-1,p)%p
                else:
                    m=(w-y)*pow(z-x,-1,p)%p
                X=(m*m-x-z)%p
                return X,(m*(x-X)-y)%p
            def times(P,k):
                R=None
                for _ in range(k):
                    R=addp(R,P)
                return R
            def signed(P,k):
                return P if P is None else (P[0],k*P[1]%p)
            def kummer(P,n):
                x,y=P
                # psi[6] calculated from the even recursion with m=3.
                a=2*y
                b=3*x**4+6*c*x*x-c*c
                dx=2*(x**6+5*c*x**4-5*c*c*x*x-c**3)
                d=a*dx
                psi=[0,1,a,b,d,d*a**3-b**3,b*a*(d*a**3-b**3-dx*dx)]
                D=psi[n]**2%p
                N=(x*D-psi[n-1]*psi[n+1])%p
                assert N or D
                return N,D
            pts=[]
            for j in (-1,0,1):
                x=(1+j*v)%p
                assert x
                pts.append((x,roots[(x**3+c*x)%p]))
            for triple in coeffs:
                for m in {triple, triple[::-1]}:
                    Q=[times(P,k) for P,k in zip(pts,m)]
                    for s,t in product((-1,1),repeat=2):
                        assert addp(addp(Q[0],signed(Q[1],s)),signed(Q[2],t)) is not None
                    coords=[kummer(P,k) for P,k in zip(pts,m)]
                    for P,(N,D) in zip(Q,coords):
                        assert (D==0 if P is None else (P[0]*D-N)%p==0)
                    (a,r),(b,s),(d,t)=coords
                    assert ((a*b*t+a*d*s+b*d*r-c*r*s*t)**2
                            -4*a*b*d*(a*s*t+b*r*t+d*r*s))%p!=0
        print("345 excluded mod",p,"for",expect,"pairs and middle", [m[1] for m in coeffs])

def symbolic():
    a,b,k,q=sp.symbols("a b k q")
    # Real numerator in the chord formula and product with the conjugate.
    r=(a**3-a)-(b**3-b)-(a-b)*(a+b)**2
    assert sp.expand(r+(a-b)*(a*b+1))==0
    assert sp.expand(r**2+4*(a**3-a)*(b**3-b)-(a*b-1)**2*(a+b)**2)==0
    for t in (0,1,-1):
        # The line has values y at a and w at -b. Verify the
        # square identity modulo y^2=a^3-a and w^2=-b^3+b.
        y,w=sp.symbols("y w")
        lhs=(a-t)*(-b-t)*(r-2*y*w-t*(a+b)**2)
        rhs=((t+b)*y+(a-t)*w)**2
        pol=sp.expand(lhs-rhs).subs({y**2:a**3-a,w**2:-b**3+b})
        assert sp.expand(pol)==0
    s=2*((1-q)+(k**3-q*k)) - 2*(1+k)*(1-k)**2
    assert sp.expand(s-2*(1+k)*(k-q))==0
    assert sp.expand(s-2*(1-k)**2-2*((3-q)*k-(1+q)))==0
    print("CM and progression chord identities checked")

def examples():
    # Pair two progressions of squares by scaling to the same difference.
    # The central entry in between is generally NOT square.
    families=defaultdict(list)
    for m in range(2,331):
        for n in range(1,m):
            if gcd(m,n)!=1 or (m+n)%2==0:
                continue
            u=4*m*n*(m*m-n*n)
            d=prod(int(p) for p,v in sp.factorint(u).items() if v%2)
            families[d].append((isqrt(u//d),m*m+n*n))
    for d,rows in families.items():
        for (b,x),(c,y) in combinations(rows,2):
            w=lcm(b,c)
            u=d*w*w
            A,C=sorted([(x*w//b)**2,(y*w//c)**2],reverse=True)
            if not (A>C>u) or (A+C)%2:
                continue
            E,v=(A+C)//2,(A-C)//2
            if gcd(E,u,v)==1:
                yield E,u,v

def check(E,u,v,stats):
    A,C=E+v,E-v
    t=prod(isqrt(x) for x in (A-u,A,A+u,C-u,C,C+u))
    assert t*t==A*C*(A*A-u*u)*(C*C-u*u)
    # Explicit real and imaginary parts of the signed CM sum.
    n=(-v*(A*C+u*u),-t)
    den=(2*u*E**2,0)
    g=ggcd(n,den)
    n,den=divexact(n,g),divexact(den,g)
    assert norm(ggcd(n,den))==1
    W=gcd(A,u)*gcd(C,u)
    assert norm(den)*W**2==(2*E*u)**2
    assert norm(n)*W**2==(A*C-u*u)**2
    for j in [n,add(n,den),add(n,neg(den))]:
        assert square_unit(j)
        assert norm(j)%2==1
    assert gcd(*den)%2==0
    for p in sp.factorint(E):
        if p==2 or u%p==0:
            continue
        if v*(u*u-v*v)%p:
            assert gcd(*den)%p
            stats['one prime']+=1
        else:
            stats['collision']+=1
    stats['paired progressions']+=1
    stats['square midpoints']+=int(isqrt(E)**2==E)

if __name__=="__main__":
    short_relations()
    check_345()
    symbolic()
    stats=Counter()
    for data in examples():
        check(*data,stats)
    assert stats["paired progressions"]>50 and stats["one prime"]>0
    print(dict(stats))

