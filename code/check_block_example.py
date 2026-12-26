"""Certified near miss with eight ordinary prime blocks. Standard library."""
from math import prod, gcd
from itertools import product
from fractions import Fraction

# Each prime has a Lucas witness and the distinct prime factors of p-1.
GAUSS = [(9998826241, -152960640), (10000001761, 1740000), (9998784001, 156386880), (9995160481, 311049120), (9999672481, -80931360), (9999729121, 73773600), (9997391521, 228407520), (9992656321, 383040000)]
CERT = {
    3: (2, (2,)),
    5: (2, (2,)),
    13: (2, (2, 3)),
    7: (3, (2, 3)),
    113: (3, (2, 7)),
    2939: (2, (2, 13, 113)),
    11: (2, (2, 5)),
    97: (5, (2, 3)),
    19207: (5, (2, 3, 11, 97)),
    28351: (6, (2, 3, 5, 7)),
    230663737: (5, (2, 3, 113, 28351)),
    99999923155099399681: (11, (2, 3, 5, 2939, 19207, 230663737)),
    79: (3, (2, 3, 13)),
    181: (2, (2, 3, 5)),
    1087: (3, (2, 3, 181)),
    43: (3, (2, 3, 7)),
    173: (2, (2, 43)),
    347: (2, (2, 173)),
    17351: (11, (2, 5, 347)),
    63211: (7, (2, 3, 5, 7, 43)),
    1318565905163543: (5, (2, 7, 79, 1087, 17351, 63211)),
    100000038247603101121: (11, (2, 3, 5, 79, 1318565905163543)),
    23: (5, (2, 11)),
    131: (2, (2, 5, 13)),
    29: (2, (2, 7)),
    109: (6, (2, 3)),
    6323: (2, (2, 29, 109)),
    17: (3, (2,)),
    103: (5, (2, 3, 17)),
    88993: (5, (2, 3, 103)),
    72025950593: (3, (2, 6323, 88993)),
    144051901187: (2, (2, 72025950593)),
    100000138354889702401: (7, (2, 3, 5, 23, 131, 144051901187)),
    883: (2, (2, 3, 7)),
    73: (5, (2, 3)),
    233: (3, (2, 29)),
    34019: (2, (2, 73, 233)),
    953: (3, (2, 7, 17)),
    396449: (3, (2, 13, 953)),
    1093: (5, (2, 3, 7, 13)),
    4373: (2, (2, 1093)),
    8747: (2, (2, 4373)),
    99999984595996925761: (7, (2, 3, 5, 883, 34019, 396449, 8747)),
    37: (2, (2, 3)),
    331: (3, (2, 3, 5, 11)),
    48989: (2, (2, 37, 331)),
    197: (2, (2, 7)),
    41: (6, (2, 5)),
    739: (3, (2, 3, 41)),
    291167: (5, (2, 197, 739)),
    521: (3, (2, 5, 13)),
    16673: (3, (2, 521)),
    2434259: (2, (2, 73, 16673)),
    99999999612300144961: (11, (2, 3, 5, 48989, 291167, 2434259)),
    277: (5, (2, 3, 23)),
    1601: (3, (2, 5)),
    12809: (3, (2, 1601)),
    256181: (2, (2, 5, 12809)),
    20982760987: (2, (2, 3, 11, 17, 73, 256181)),
    3651000411739: (3, (2, 3, 29, 20982760987)),
    100000025037432392641: (11, (2, 3, 5, 103, 277, 3651000411739)),
    641: (3, (2, 5)),
    3847: (5, (2, 3, 641)),
    199: (3, (2, 3, 11)),
    19: (2, (2, 3)),
    191: (19, (2, 5, 19)),
    383: (5, (2, 191)),
    3697: (5, (2, 3, 7, 11)),
    809923973: (2, (2, 11, 13, 383, 3697)),
    1289398965017: (3, (2, 199, 809923973)),
    100000007219355243841: (46, (2, 3, 5, 7, 3847, 1289398965017)),
    239: (7, (2, 7, 17)),
    210407: (5, (2, 7, 19, 113)),
    2269: (2, (2, 3, 7)),
    63533: (3, (2, 7, 2269)),
    2741225328706723: (3, (2, 3, 11, 13, 239, 210407, 63533)),
    99999899991221255041: (47, (2, 3, 5, 19, 2741225328706723)),
}


def check_primes():
    good = {2}
    for p, (a, primes) in CERT.items():
        assert p > 2 and set(primes) <= good and pow(a,p-1,p)==1
        r=p-1
        for q in primes:
            assert r>=1 and (p-1)%q==0 and gcd(p,pow(a,(p-1)//q,p)-1)==1
            while r%q==0: r//=q
        assert r==1
        good.add(p)
    norms = [x*x+y*y for x,y in GAUSS]
    assert len(set(norms))==8 and set(norms)<=good
    assert all(p%480==1 for p in norms)
    assert 10**7*(max(norms)-min(norms))<24*min(norms)
    return norms


def mul(z,w):
    x,y=z
    a,b=w
    return x*a-y*b,x*b+y*a


def example():
    norms=check_primes()
    e=prod(norms)
    E=e*e
    rows=[(1,)+s for s in product([-1,1],repeat=3)]
    assert all(sum(a*b for a,b in zip(v,w))==8*(v==w)
               for v,w in product(list(zip(*rows)),repeat=2))
    roots=[e]
    steps=[]
    for column in zip(*rows):
        z=(1,0)
        for (x,y),s in zip(GAUSS,column):
            assert (x-1)%480==0 and y%480==0
            z=mul(z,(x,s*y))
        for p,(x,y),s in zip(norms,GAUSS,column):
            I=-x*pow(y,-1,p)%p
            assert (I*I+1)%p==0
            assert ((z[0]+s*I*z[1])%p==0 and (z[0]-s*I*z[1])%p!=0)
        A,B=mul(z,z)
        x,y=A+B,A-B
        t=x*x-E
        assert x>0 and y>0 and x%4==y%4==1
        assert y*y==E-t and 0<t<E and t%480==0 and gcd(t,e)==1
        steps.append(t)
        roots.extend([x,y])
    assert len(set(roots))==9 and gcd(*roots)==1
    a,b,c,d=steps
    assert a>b>0 and a+b<E
    errors=(c-a-b,d-a+b)
    assert all(x%480==0 and 10**7*x>100*E and 10**7*x<106*E for x in errors)
    # Compare the moving congruences directly in the split local ring.
    passes=[0,0]
    for i,((x,y),p,s) in enumerate(zip(GAUSS,norms,rows)):
        m=p**4
        I=-x*pow(y,-1,p)%p
        for power in (2,4):
            mod=p**power
            I=(I-(I*I+1)*pow(2*I,-1,mod))%mod
        assert (I*I+1)%m==0
        rhos=[(a+I*b)*pow(a-I*b,-1,m)%m for l,(a,b) in enumerate(GAUSS) if l!=i]
        others=rows[:i]+rows[i+1:]
        for k,lam in enumerate([(-1,-1,1,0),(-1,1,0,1)]):
            z=sum(lam[j]*s[j]*prod(pow(q,-2*s[j]*r[j],m)
                                   for q,r in zip(rhos,others)) for j in range(4))
            assert (z*(x-I*y)**4*(e//p)**2+2*I*errors[k])%m==0
            assert (z%m==0)==(errors[k]%m==0)
            passes[k]+=int(z%m==0)
    assert max(passes)<=3
    print('Center fourth-power tests passed per defect:',passes)
    print('Lucas certificates:',len(CERT))
    print('Center root:',e)
    print('Normalized steps:',[float(Fraction(v,E)) for v in steps])
    print('Normalized nonzero errors:',[float(Fraction(v,E)) for v in errors])


if __name__=='__main__':
    example()
