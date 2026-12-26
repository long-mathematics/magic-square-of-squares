"""Exact local controls for the block factorization. Python 3.10+, no dependencies."""
from itertools import product
from math import prod, isqrt
from collections import Counter
from fractions import Fraction as Q

def forms(A,C,D):
    return (2*A-C-D,2*A+C-D,2*A-C+D,2*A+C+D)

def lifts(n,p):
    """All unit roots, lifted exactly. Coprime factors of p handled first."""
    x=n
    m=0
    while x%p==0:
        if not x:
            return []
        x//=p
        m+=1
    if m%2: return []
    a=next((a for a in range(1,p) if (a*a-x)%p==0),None)
    if a is None: return []
    M=p
    for _ in range(6):
        M*=M
        a=(a-(a*a-x)*pow(2*a,-1,M))%M
    r=a*p**(m//2)
    return [r,-r]

def val(x,p):
    assert x
    k=0
    while x%p==0:
        x//=p
        k+=1
    return k

def center():
    counts=Counter()
    for p in [17,41,73]:
        I=lifts(-1,p)[0]
        for k in range(1,5):
            E=p**(2*k)
            for j in range(4):
                for m in [0,2,4,6,8,10,12]:
                    for coeff in range(1,9):
                        r=coeff*p**m
                        a,b=[(1,r),(r,1),(r-1,1),(1+r,1)][j]
                        ts=[a,a+b,a-b]
                        if 0 in ts or min(val(a,p),val(b,p))!=0: continue
                        if not all(lifts(E+t,p) and lifts(E-t,p) for t in ts+[b]): continue
                        for R in product(*(lifts(E**2-t*t,p) for t in ts)):
                            orders=[min(4*k,val(z+I*t,p))-2*k for z,t in zip(R,ts)]
                            # Independent endpoint interpolation from the orders.
                            w=[Q(0)]*4
                            for s in product([-1,1],repeat=3):
                                i=int(s[0]!=s[1])+2*int(s[0]!=s[2])
                                w[i]+=prod(Q(2*k+x*y,4*k) for x,y in zip(orders,s))
                            assert sum(w)==1
                            assert all((2*k*z).denominator==1 for z in w)
                            exps=[val(z,p) for z in forms(*R)]
                            remain=[x-4*k*t for x,t in zip(exps,w)]
                            assert min(remain)>=0 and sum(remain)==2*val(b,p)
                            assert max(remain)==2*val(b,p)
                            if val(b,p):
                                assert w[remain.index(max(remain))]==1
                            counts['interior' if max(w)<1 else
                                   'omitted' if val(b,p) else 'ordinary']+=1
    assert len(counts)==3
    return dict(counts)

def outer():
    counts=Counter()
    for q in (7,17,23,31,41):
        for h in [0,1,2]:
            for extra in range(5):
                if h==extra==0: continue
                for j in range(1,9):
                    a=1-j*q**(2*h)
                    b=q**(2*h+extra)
                    if any((2-j*q**(2*h)+s*b)%q==0 for s in (-1,0,1)): continue
                    ts=(a,a+b,a-b)
                    args=[1-t*t for t in ts]
                    if any(x==0 or val(x,q)!=2*h for x in args) and not extra: continue
                    for R in product(*(lifts(z,q) for z in args)):
                        assert sorted(val(z,q) for z in forms(*R))==[h,h,h,h+2*extra]
                        counts[h,extra>0]+=1
    assert len(counts)==5
    return dict(counts)

def primes(N):
    return [p for p in range(3,N,2) if all(p%k for k in range(2,isqrt(p)+1))]

def quartic():
    # Find leading residues by enumerating all signed unit fourth powers.
    counts=Counter()
    for p in primes(700):
        if p%4!=1: continue
        I=next(t for t in range(p) if (t*t+1)%p==0)
        fourth={pow(t,4,p) for t in range(1,p)}
        allowed={t:[s for s in (-1,1) if s*2*I*t%p in fourth] for t in range(p)}
        # Rescale so 2 I a = 1. The fourth-power tests are invariant.
        a=pow(2*I,-1,p)
        for b in range(1,p):
            c,d=(a+b)%p,(a-b)%p
            if not allowed[b]: continue
            for s,t in product(allowed[c],allowed[d]):
                idx=int(s==-1)+2*int(t==-1)
                residues=[z*pow(n,-1,p)%p for z,n in
                          zip(forms(I*a,I*s*c,I*t*d),(1,2,2,4))]
                assert residues[idx]==0
                # Direct power series of R=sign*I*(offset - E^2/(2 offset)+...).
                residues[idx]=(-I*pow(a,-1,p)+I*pow(2*c,-1,p)+I*pow(2*d,-1,p))*pow((1,2,2,4)[idx],-1,p)%p
                assert prod(residues)%p==b*b%p
                assert residues[1]*pow(residues[2],-1,p)%p in fourth
                same=residues[2]*pow(residues[3],-1,p)%p in fourth
                assert same==(idx in (0,3) or p%8==1)
                counts[p%8,idx]+=1
    assert len(counts)==8
    return sum(counts.values())

def character():
    # Use actual elements of F_q[i], including the split algebra.
    count=0
    for q in primes(150):
        def mul(u,v):
            a,b=u
            c,d=v
            return ((a*c-b*d)%q,(a*d+b*c)%q)
        def power(x,n):
            y=(1,0)
            while n:
                if n&1: y=mul(y,x)
                x=mul(x,x)
                n//=2
            return y
        n=q-(-1)**((q-1)//2)
        for a,b in product(range(q),repeat=2):
            norm=(a*a+b*b)%q
            if not norm: continue
            r=mul(mul((a,b),(a,b)),(pow(norm,-1,q),0))
            leg=pow(norm,(q-1)//2,q)
            assert power(r,n//2)==(leg,0)
            if n%8==0:
                z=power(r,4)
                if z==(1,0): assert leg==1
                if z==(q-1,0): assert leg==(-1)**(n//8)%q
            count+=1
    return count

def dyadic():
    count=0
    for e in range(1,64,8):
        E=e*e
        for a,b in product(range(0,512,16),repeat=2):
            R=[(E-t*t*pow(E,-1,512)//2)%256 for t in (a,a+b,a-b)]
            assert all((r*r+t*t-E*E)%512==0 for r,t in zip(R,(a,a+b,a-b)))
            vals=forms(*R)
            for j in (1,2,3):
                assert vals[j]//(2 if j!=3 else 4)%32==E%32
            count+=1
    for bits in product(range(2),repeat=4):
        if sum(bits)%2: continue
        # A bit marks a block whose norm is 5 mod 8.
        w=[(1+4*b)**4%32 for b in bits]
        for L in (1,17):
            for E in (1,17):
                if not (L*w[1]%32==L*w[2]%32==L*w[3]*w[1]%32==E): continue
                assert bits[0]==bits[3]==0
                assert L==(E+16*((bits[1]+bits[3])%2))%32
    return count

def arch():
    count=0
    for E in range(3,100):
        for a in range(1,E):
            for b in range(1,E-a):
                A,C,D=[E*E-t*t for t in (a,a+b,a-b)]
                # (sqrt C + sqrt D)^2 < 4 A and (sqrt C-sqrt D)^2 <= 2 A
                assert 4*A-C-D>0 and (4*A-C-D)**2-4*C*D==16*E**2*b*b
                assert C+D<=2*A
                count+=1
    return count

def dyadic_angles():
    # Direct complex powering over the ring modulo 32.
    def times(z,w):
        a,b=z
        c,d=w
        return ((a*c-b*d)%32,(a*d+b*c)%32)
    count=0
    for a,b in product(range(32),repeat=2):
        norm=a*a+b*b
        if norm%2==0: continue
        r=times(times((a,b),(a,b)),(pow(norm,-1,32),0))
        r2=times(r,r)
        r4=times(r2,r2)
        assert r4==(1,(norm**4-1)%32)
        if r2[1]%16==0:
            assert norm%8==1
        count+=1
    return count

def reciprocity():
    # Work in additive bits for the signs of Jacobi symbols.
    # Each h[j] records (f2/Nj). Build every matrix allowed by (8),
    # and apply both conditions of (7) for each factor independently.
    ok=0
    for b in product(range(2),repeat=4):
        for h in product(range(2),repeat=4):
            rows=[h,h,tuple((x^(b[i] if i in (1,2) else 0))
                            for i,x in enumerate(h))]
            if any(t[0]^t[1]^t[2]^t[3] for t in rows):
                continue
            for eta in product(range(2),repeat=3):
                if any((t[1]^t[3])!=(eta[j] if j in (0,2) else 0)
                       or (t[2]^t[3])!=(eta[j] if j in (1,2) else 0)
                       for j,t in enumerate(rows)): continue
                assert eta==(0,0,b[1]) and b[1]==b[2]
                ok+=1
    assert ok>0
    return ok

def matching():
    # Compare the simultaneous dyadic and quartic constraints from
    # both projections to the explicit matching on all eight labels.
    V=[(1,s,t,w) for s,t,w in product((-1,1),repeat=3)]
    edges=[]
    for i,(u,v,c,d) in enumerate(V):
        mate=(1,-v,c,d) if c==d else (1,-v,-c,-d)
        j=V.index(mate)
        if i<j: edges.append((i,j))
    assert len(edges)==4 and len(set(sum(edges,())))==8
    ok=0
    for bits in product(range(2),repeat=8):
        valid=sum(bits)%2==0
        for switch in (0,1):
            b=[0]*4
            for (u,v,c,d),x in zip(V,bits):
                a=u
                if switch: a,d=v,-d
                b[int(a!=c)+2*int(a!=d)]^=x
            valid &= b[1]==b[2] and b[3]==0
        assert valid==all(bits[i]==bits[j] for i,j in edges)
        if valid: ok+=1
    assert ok==16
    return ok,256-ok

def twists():
    # q=5 mod 8 at the center. Recover the sign using only a
    # nonzero fourth power times a squared gcd in the residue field.
    count=0
    for p in primes(140):
        if p%8!=5: continue
        fourth={pow(x,4,p) for x in range(1,p)}
        for a in range(1,p):
            for g in range(1,p):
                s=pow(g,(p-1)//2,p)
                assert ((a in fourth)==(s*a*pow(g,-2,p)%p in fourth))
                count+=1
    return count

def linear_bounds():
    # Reassemble the two supporting inequalities in B,A,C and the error.
    a,b=Q(1,4),Q(1,28)
    assert (3*a+7*b,2*a,a+b)==(1,Q(1,2),Q(2,7))
    assert a+5*b==Q(3,7)
    # The constant term 2 log(24) + log(4) + 2 is at most
    # (9-3/2) log(4) since exp(2)<9.  The slope in d is smaller.
    assert (24**2*4*9)**2 < 4**15 and Q(26,7)+Q(3,2)<9
    assert Q(1,16)>Q(3,64)
    return 'passed'


def local_targets():
    # Recover the local roots without Newton division in Z_2[i].
    # Use angles in the Cayley parametrization and lift one digit at a time.
    tests=0
    rows=[(1,)+s for s in product([-1,1],repeat=3)]
    for p in [2,3,5,7,13,17]:
        M=p**52
        def mul(z,w):
            return ((z[0]*w[0]-z[1]*w[1])%M,(z[0]*w[1]+z[1]*w[0])%M)
        def conj(z):
            return z[0],-z[1]%M
        def power(z,k):
            if k<0: return power(conj(z),-k)
            a=(1,0)
            for _ in range(k): a=mul(a,z)
            return a
        def cayley(t):
            w=pow(1+t*t,-1,M)
            return (1-t*t)*w%M,2*t*w%M
        def inverse_sine(y,k):
            shift=val(2*k,p)
            t=0
            for j in range(10,52-shift):
                t=next(r for r in (t+h*p**j for h in range(p))
                       if (power(cayley(r),k)[1]-y)%p**(j+shift+1)==0)
            return cayley(t)
        U=[inverse_sine(d*p**20,1) for d in [3,1,4,2]]
        Z=[]
        for row in rows:
            v=(1,0)
            for u,s in zip(U,row): v=mul(v,power(u,s))
            z=inverse_sine(v[1],32)
            assert power(z,32)==v
            Z.append(z)
        for u,col in zip(U,zip(*rows)):
            w=(1,0)
            for z,s in zip(Z,col): w=mul(w,power(z,4*s))
            assert (w[0]-u[0])%p**45==0 and (w[1]-u[1])%p**45==0
            tests+=1
    return tests


if __name__ == '__main__':
    for test in [center,outer,quartic,character,dyadic,dyadic_angles,reciprocity,matching,twists,arch,linear_bounds,local_targets]:
        print(test.__name__,test())
