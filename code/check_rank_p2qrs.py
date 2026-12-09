"""Exact rank-three exclusion for center root p^2 q r s, with distinct primes.

Run with SageMath-enabled Python. The JSON supplies candidate certificates.
The height part checks exact rational inequalities and the Laurent part uses
the same finite-order and Groebner routines as the three-prime certificate.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
import json
from math import gcd, prod
from pathlib import Path

from sage.all import QQ, matrix, vector
from audit_schwarz_p2qr import FINAL, parse
from check_rank_intermediate import check, equations, values, exclude

POSITIONS = range(4)
AXES = [(1,0,0), (0,1,0), (0,0,1)]


def canonical(rows):
    """Normalize row signs and exchange the two corners and the two edges."""
    def image(a, b):
        order = (a,1-a,2+b,3-b)
        permuted = [tuple(row[i] for i in order) for row in rows]
        normalized = [min(row, tuple(-t for t in row)) for row in permuted]
        return normalized[0], *sorted(normalized[1:])
    return min(image(a,b) for a,b in product(range(2), repeat=2))


def determinant(a,b,c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3])
               for i in range(3))


def kernel(rows):
    for triple in combinations(rows, 3):
        h = tuple((-1)**i * determinant(*(r[:i]+r[i+1:] for r in triple))
                  for i in POSITIONS)
        common = gcd(*h)
        if common:
            if all(sum(t*v for t,v in zip(h,r))==0 for r in rows):
                return tuple(t//common for t in h)
            return None
    return None


def matrices():
    simple = [r for r in product((-1,0,1), repeat=4)
              if r.count(0)<=1 and next(x for x in r if x)<0]
    result = set()
    for exceptional in (0,2):
        doubled = tuple(-1 if j==exceptional else -2 for j in POSITIONS)
        for rest in combinations_with_replacement(simple,3):
            rows = (doubled,)+rest
            if len(set(zip(*rows)))==4 and kernel(rows):
                result.add(canonical(rows))
    return sorted(result)


def two_triples(rows):
    subsets = []
    for omitted in POSITIONS:
        kept = [j for j in POSITIONS if j!=omitted]
        for u,v in product((1,-1), repeat=2):
            subset = {i for i,r in enumerate(rows)
                      if abs(r[kept[0]])==max(map(abs,r))
                      and all(r[j]==s*r[kept[0]] for j,s in zip(kept,(1,u,v)))}
            subsets.append(subset)
    return any(len(a|b)==len(rows) for a,b in combinations(subsets,2))


def angle_exclusion(rows):
    h = tuple(map(abs,kernel(rows)))
    shape = sorted(h)
    if shape in ([0,1,1,1], [0,1,1,2], [1,1,1,1], [1,1,2,2]):
        return True
    if shape==[3,3,4,4]:
        exceptions = {j for r in rows for j in POSITIONS if abs(r[j])<max(map(abs,r))}
        return len(exceptions)==1
    return shape==[0,1,1,4] and h[:2]==(1,1)


def height_bounds(rows):
    """Each key is the exponent vector of a product bounded by its value."""
    ks = [max(map(abs,r)) for r in rows]
    bounds = {}

    def add(exponents, bound):
        key = tuple(exponents)
        if key not in bounds or bounds[key]>bound:
            bounds[key] = Fraction(bound)

    for omitted in POSITIONS:
        subset = [j for j in POSITIONS if j!=omitted]
        for signs in product((1,-1), repeat=2):
            powers = []
            for r,k in zip(rows,ks):
                exps = [s*r[j] for j,s in zip(subset,(1,)+signs)]
                exponent = 2*max(min(exps),-max(exps))
                if omitted<2 and abs(r[omitted])<k and len(set(exps))==1 and abs(exps[0])==k:
                    exponent += 4*(k-abs(r[omitted]))
                powers.append(exponent)
            add(powers, 2 if omitted<2 else 3)

    multipliers = [(0,1,1,-1), (1,0,1,1), (1,-1,0,2), (1,1,2,0)]
    floors = [5]*4
    for i,(r,k) in enumerate(zip(rows,ks)):
        missing = [j for j in POSITIONS if abs(r[j])<k]
        if not missing:
            continue
        omitted, = missing
        ell = k-abs(r[omitted])
        if omitted>=2:
            floors[i] = 17
        for a,b in combinations([j for j in POSITIONS if j!=omitted],2):
            sign = r[a]//r[b]
            diff = [abs(v[a]-sign*v[b]) for v in rows]
            ms = multipliers[omitted]
            if abs(ms[a])==abs(ms[b]):
                diff[i] = -4*ell
                add([-v for v in diff],2)
                diff[i] = -2*ell
                add([-v for v in diff],1)
            else:
                diff[i] = -ell
                add([-2*v for v in diff],9)
    for i,k in enumerate(floors):
        add([-int(i==j) for j in POSITIONS],Fraction(1,k))
    return bounds


def verify_height(rows, certificate):
    bounds = height_bounds(rows)
    terms = [(tuple(z[:4]),z[4]) for z in certificate]
    check(all(len(z)==5 and all(type(x)==int for x in z) and z[4]>0 for z in certificate),
          'height certificate format')
    check(all(sum(key[i]*n for key,n in terms)==0 for i in POSITIONS),'height exponents')
    check(prod(bounds[key]**n for key,n in terms)<1,'height contradiction')


def read_polys(terms):
    result = []
    for polynomial in terms:
        check(all(len(t)==4 and all(type(x)==int for x in t) for t in polynomial),'term format')
        f = {tuple(t[:3]):t[3] for t in polynomial}
        check(f and len(f)==len(polynomial) and sum(f.values())==0,'normalization at identity')
        result.append(f)
    check(result,'empty certificate')
    return result


def integrality(eqs, polys, directions, widths):
    def tuples(limits):
        return product(*(range(-j,j+1) for j in limits[:3]))

    def dot(u,v):
        return sum(a*b for a,b in zip(u,v))

    def inside(u,limits):
        return all(abs(dot(d,u))<=j for d,j in zip(directions,limits))

    mons = [u for u in tuples(widths) if inside(u,widths)]
    index = {m:i for i,m in enumerate(mons)}
    relations = []
    for f in eqs:
        room = [j-max(abs(dot(d,u)) for u in f) for d,j in zip(directions,widths)]
        for shift in tuples(room):
            if inside(shift,room):
                relations.append({index[tuple(t+v for t,v in zip(u,shift))]:c
                                  for u,c in f.items()})

    def mat(rows):
        entries = {(i,j):v for i,row in enumerate(rows) for j,v in row.items()}
        return matrix(QQ,len(rows),len(mons),entries,sparse=True)

    A = mat(relations)
    B = mat([{index[u]:v for u,v in f.items()} for f in polys])
    for d,sign in product(directions,(-1,1)):
        support = [i for i,u in enumerate(mons) if sign*dot(d,u)>0]
        U = A.matrix_from_columns(support).T
        V = B.matrix_from_columns(support).T
        solution = U.solve_right(V)
        # Center primes are odd, and all variables are already units at 2.
        denominator = int(solution.denominator())
        check(denominator & (denominator-1) == 0 and U*solution==V,
              'half-space rewrite over the dyadic rationals')


def verify_laurent(rows, table, counts):
    widths = [4,3,3] if len(rows)==3 else [4,4,4,9]
    directions = AXES.copy()
    independent = rows[-3:]
    check(matrix(QQ,independent).rank()==3,'independent groups')
    if len(rows)==4:
        extra = matrix(QQ,independent).solve_left(vector(QQ,rows[0]))
        check(extra.denominator()==1,'integral exponents of the fourth group')
        directions.append(tuple(map(int,extra)))
    columns = list(zip(*independent))
    for mask in range(8):
        signs = (1,)+tuple(-1 if mask>>j&1 else 1 for j in range(3))
        eqs = equations(columns,signs)
        check(all(len(f)==6 for f in eqs),'collision in triple exponents')
        polys = read_polys(table[str(mask)])
        integrality(eqs,polys,directions,widths)
        for constants in values(columns,signs,polys):
            counts[exclude(eqs,polys,constants)] += 1


def main():
    data = json.loads(Path(__file__).with_name('p2qrs_certificates.json').read_text())
    height = data['height']
    old = {canonical(parse(t)) for t in FINAL}
    todo = set()
    counts = Counter()
    all_rows = matrices()
    for i,rows in enumerate(all_rows):
        size = len(set(rows))
        if two_triples(rows):
            reason = 'two aligned triples'
        elif angle_exclusion(rows):
            reason = 'angle'
        elif str(i) in height:
            verify_height(rows,height.pop(str(i)))
            reason = 'height'
        else:
            groups = canonical(tuple(dict.fromkeys(rows))) if size==3 else rows
            reason = 'previous Laurent or angle' if groups in old else 'new Laurent'
            if groups not in old:
                todo.add(groups)
        counts[(size,reason)] += 1
    check(len(all_rows)==446 and not height,'enumeration and height coverage')
    print('Class counts:',sorted(counts.items()),flush=True)
    exact = Counter()
    for i,rows in enumerate(sorted(todo,key=lambda r:(len(r),r))):
        table = data['laurent'].pop(str(rows))
        verify_laurent(rows,table,exact)
        print('Verified group pattern',i+1,'of',len(todo),flush=True)
    check(not data['laurent'] and len(todo)==22,'Laurent coverage')
    check(exact == {'X':207,'eliminant of degree 4':1},'unexpected elimination totals')
    print('Value systems:',exact)


if __name__=='__main__':
    main()
