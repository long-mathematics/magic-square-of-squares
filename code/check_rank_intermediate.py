"""Verify Laurent certificates for twelve of the sixteen p^2 q r patterns.

Use Python with SageMath 10.9. See notes/rank-three-intermediate.md.
The JSON is untrusted input. Each term [i,j,k,c] denotes c X^i Y^j Z^k.
"""
from itertools import product
import json
from math import gcd
from pathlib import Path

from sage.all import QQ, QuadraticField, PolynomialRing, matrix
from audit_schwarz_p2qr import FINAL, parse

# Surviving signatures in order of the pinned Schwarz classification, zero-based.
# C,E give the position of -1 in the first row. All other entries there are -2.
TYPES = [
    ("C", "--++", "-+-+"),  # 0
    ("C", "-+-+", "-++-"),  # 1
    ("E", "0--+", "-+0+"),  # 2
    ("E", "0--+", "-+-0"),  # 3
    ("E", "0-++", "-+0+"),  # 4
    ("E", "0-++", "-++0"),  # 5
    ("E", "--++", "-+0-"),  # 6
    ("E", "--++", "-+-0"),  # 7
    ("E", "--++", "-+-+"),  # 8
    ("E", "-+0-", "-+0+"),  # 9
    ("E", "-+-0", "-++0"),  # 10
    ("E", "-+-+", "0--+"),  # 11
    ("E", "-+-+", "0-++"),  # 12
    ("E", "-+-+", "--0+"),  # 13
    ("E", "-+-+", "-+0-"),  # 14
    ("E", "-+-+", "-++-"),  # 15
]
OTHER = {1: (4,4,3,3), 9: (1,1,4,0), 10: (1,1,0,2), 15: (3,3,4,4)}
TRIPLES = [(1,1,-1,0), (1,-1,0,-1), (2,0,-1,-1), (0,2,-1,1)]
W = PolynomialRing(QQ, 'x,y,z,r', order='degrevlex')
x,y,z,r = W.gens()


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def signatures(i):
    pos, second, third = TYPES[i]
    first = (-1,-2,-2,-2) if pos == 'C' else (-2,-2,-1,-2)
    rows = [first] + [tuple('-0+'.index(t)-1 for t in row) for row in (second,third)]
    check(tuple(rows)==parse(FINAL[i]), 'matrix label mismatch')
    h = matrix(QQ,rows).right_kernel_matrix()
    check(h.nrows()==1, 'rank')
    v = (h.denominator()*h[0]).list()
    g = gcd(*map(int,v))
    weights = tuple(abs(int(t)//g) for t in v)
    if i in OTHER:
        check(weights==OTHER[i], 'external argument has wrong relation')
    return list(zip(*rows)), weights


def equations(columns, signs):
    return [{tuple(s*a for a in v): s*c*b for c,b,v in zip(row,signs,columns)
             if c for s in (1,-1)} for row in TRIPLES]


def integrality(F, polys, widths):
    # All translates inside the box. For each possible pole, match the entire
    # forbidden half of the box by an integral combination of these translates.
    ranges = lambda w: product(*(range(-a,a+1) for a in w))
    mons = list(ranges(widths))
    ix = {v:i for i,v in enumerate(mons)}
    R = []
    for f in F:
        limits = [w-max(abs(u[i]) for u in f) for i,w in enumerate(widths)]
        for v in ranges(limits):
            R.append({ix[tuple(a+b for a,b in zip(v,u))]:c for u,c in f.items()})

    def mat(rows):
        entries = {(i,j):c for i,row in enumerate(rows) for j,c in row.items()}
        return matrix(QQ,len(rows),len(mons),entries,sparse=True)

    A = mat(R)
    B = mat([{ix[u]:c for u,c in f.items()} for f in polys])
    for k,s in product(range(3), (-1,1)):
        ids = [i for i,u in enumerate(mons) if s*u[k]>0]
        U = A.matrix_from_columns(ids).transpose()
        V = B.matrix_from_columns(ids).transpose()
        coeffs = U.solve_right(V)
        check(coeffs.denominator()==1 and U*coeffs==V, 'integral rewrite')


def powers(p):
    # A cyclic list of the entire square subgroup. The explicit set comparison
    # makes finding a generator a convenience only.
    C = {((a*a-b*b)%p,(2*a*b)%p) for a,b in product(range(p), repeat=2)
         if (a*a+b*b)%p==1}
    for a,b in C:
        u,v = 1,0
        L = []
        while (u,v) not in L:
            L.append((u,v))
            u,v = (a*u-b*v)%p,(a*v+b*u)%p
        if set(L)==C:
            return L
    raise ValueError('no generator')


PRIMES = {p:powers(p) for p in (7,11,19,23,31,43)}


def values(columns, signs, polys):
    remaining = []
    for f in polys:
        bound = sum(map(abs,f.values()))
        remaining.append({(a,b) for a in range(-32*(bound//32),bound+1,32)
                          for b in range(-24*(bound//24),bound+1,24)
                          if a*a+b*b<=bound*bound})
    for p,L in PRIMES.items():
        if all(len(t)==1 for t in remaining):
            break
        n = len(L)
        hits = [set() for _ in polys]
        for i,j,k in product(range(n), repeat=3):
            a,b,c,d = [s*L[(i*u+j*v+k*w)%n][1] for s,(u,v,w) in zip(signs,columns)]
            if (a+b-c)%p or (a-b-d)%p:
                continue
            for f,H in zip(polys,hits):
                re = im = 0
                for (u,v,w),t in f.items():
                    m,l = L[(i*u+j*v+k*w)%n]
                    re += t*m
                    im += t*l
                H.add((re%p,im%p))
        remaining = [{(a,b) for a,b in S if (a%p,b%p) in H} for S,H in zip(remaining,hits)]
    for S in remaining:
        check((0,0) in S and all(b==0 for a,b in S), 'nonreal candidate or missing identity')
    return list(product(*[sorted(a for a,b in S) for S in remaining]))


def ordinary(f, direction=1):
    # Clear negative powers by one Laurent monomial, which is invertible.
    low = [min(direction*u[j] for u in f) for j in range(3)]
    return W({tuple(direction*a-b for a,b in zip(u,low))+(0,):c for u,c in f.items()})


def exclude(F, polys, constants):
    gens = [ordinary(f) for f in F[:2]] + [r*x*y*z-1]
    for f,c in zip(polys,constants):
        d = f.copy()
        d[(0,0,0)] = d.get((0,0,0),0)-c
        gens += [ordinary(d,1),ordinary(d,-1)]
    I = W.ideal(gens)
    G = I.groebner_basis()
    for q,label in ((x,'X'),(x*z,'XZ')):
        if (q*q-1).reduce(G)==0:
            return label
    f = I.elimination_ideal([y,z,r]).gens()[0]
    check(f and f.reduce(G)==0, 'elimination failed')
    P = f.univariate_polynomial()
    roots = P.roots(QuadraticField(-1,'i'),multiplicities=False)
    check(all(t.norm()!=1 or t**4==1 for t in roots), 'unexcluded Gaussian root')
    return 'eliminant of degree '+str(P.degree())


def main():
    data = json.loads(Path(__file__).with_name('intermediate_certificates.json').read_text())
    total = 0
    for i in range(len(TYPES)):
        columns, weights = signatures(i)
        if i in OTHER:
            print(i,weights,'separate angle argument',flush=True)
            continue
        counts = {}
        for tail in product((1,-1), repeat=3):
            signs = (1,)+tail
            key = str(i)+'_'+''.join('p' if b==1 else 'm' for b in signs)
            polys = []
            for terms in data.pop(key):
                check(all(len(t)==4 and all(type(a)==int for a in t) for t in terms),'invalid term')
                f = {(a,b,c):v for a,b,c,v in terms}
                check(len(f)==len(terms) and sum(f.values())==0,'polynomial normalization')
                polys.append(f)
            F = equations(columns,signs)
            check(all(len(f)==6 for f in F), 'colliding Laurent terms')
            integrality(F,polys,(5,4,4) if i in (0,8) else (4,3,3))
            for constants in values(columns,signs,polys):
                result = exclude(F,polys,constants)
                counts[result] = counts.get(result,0)+1
                total += 1
        print(i,weights,counts,flush=True)
    check(not data and total==98,'unexpected certificate count')
    print('All 96 Laurent sign cases and 98 value systems passed.')


if __name__ == '__main__':
    main()
