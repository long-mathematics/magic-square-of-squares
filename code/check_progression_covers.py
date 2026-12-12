#!/usr/bin/env python3
"""A coset enumeration for notes/progression-covers.md, standard library only.

python3 code/check_progression_covers.py
python3 code/check_progression_covers.py --gap > /tmp/grid.g  # optional GAP input

Words use integers 0..8 for the involutory meridians. A stored edge
i --g--> j asserts equality of the corresponding cosets H w_i g = H w_j.
Only deductions from the relators, the subgroup and g^2=1 identify cosets.
"""
from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import combinations, product
import argparse

CELLS = list(product((-1, 0, 1), repeat=2))


def cancel(word):
    """Free and cyclic cancellation of a relator in involutions."""
    result = []
    for a in word:
        if result and result[-1] == a:
            result.pop()
        else:
            result.append(a)
    while len(result) > 1 and result[0] == result[-1]:
        result = result[1:-1]
    return tuple(result)


def presentation(k):
    """Project with B-kA=1, x=A, y=E. Sweep x from left to right."""
    m = [-a-k*b for a, b in CELLS]
    c = [-b for a, b in CELLS]
    assert len(set(m)) == 9
    events = defaultdict(set)
    for i, j in combinations(range(9), 2):
        x = Fraction(c[j]-c[i], m[i]-m[j])
        events[x, m[i]*x+c[i]].update((i, j))
    assert Counter(map(len, events.values())) == {2: 12, 3: 8}
    order = sorted(range(9), key=lambda i: -m[i])
    meridian = [(i,) for i in range(9)]
    relations = [tuple(order)]   # projective product
    first_triple = None
    for _, meeting in sorted(events.items()):
        block = sorted(meeting, key=order.index)
        start = order.index(block[0])
        assert order[start:start+len(block)] == block
        if first_triple is None and len(block) == 3:
            first_triple = tuple(sorted(block))
        # A full twist conjugates each meridian by the block product.
        # It suffices to impose the commutation for all but the last.
        total = sum((meridian[j] for j in block), ())
        for i in block[:-1]:
            w = meridian[i]
            relations.append(total+w+total[::-1]+w[::-1])
        # Transport by a half twist, tracking indices of the original lines.
        prefix = ()
        for i in block:
            w = meridian[i]
            meridian[i] = prefix+w+prefix[::-1]
            prefix += w
        order[start:start+len(block)] = block[::-1]
    assert order == sorted(range(9), key=lambda i: m[i])
    assert first_triple is not None and len(relations) == 29
    return sorted(map(cancel, relations), key=len), first_triple


def enumerate_cosets(relations, subgroup):
    parent = []
    graph = []

    def create():
        i = len(graph)
        parent.append(i)
        graph.append([-1]*9)
        return i

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def impose(i, letter, j):
        """An involution edge, or equality for letter -1."""
        queue = deque([(i, letter, j)])
        while queue:
            a, g, b = queue.popleft()
            a, b = root(a), root(b)
            if g == -1:
                if a == b:
                    continue
                a, b = min(a, b), max(a, b)
                parent[b] = a
                for h, t in enumerate(graph[b]):
                    if t != -1:
                        queue.append((a, h, t))
            else:
                # If an edge already exists its endpoints must agree.
                for u, v in ((a, b), (b, a)):
                    t = graph[u][g]
                    if t == -1:
                        graph[u][g] = v
                    elif root(t) != v:
                        queue.append((t, -1, v))

    def close_loop(i, word):
        # Read the relator from both ends of the loop at coset i.
        a = b = root(i)
        left, right = 0, len(word)
        while left < right and graph[a][word[left]] != -1:
            a = root(graph[a][word[left]])
            left += 1
        while left < right and graph[b][word[right-1]] != -1:
            b = root(graph[b][word[right-1]])
            right -= 1
        # New records name the successive cosets along the missing segment.
        while left+1 < right:
            j = create()
            impose(a, word[left], j)
            a = j
            left += 1
        if left < right:
            impose(a, word[left], b)
        elif a != b:
            impose(a, -1, b)

    create()
    for g in subgroup:
        impose(0, g, 0)
    i = 0
    while i < len(graph):
        if root(i) == i:
            for word in relations:
                if root(i) != i:
                    break
                close_loop(i, word)
            if root(i) == i:
                for g in range(9):
                    if graph[i][g] == -1:
                        impose(i, g, create())
        i += 1

    # The deductions above give the upper bound. As a separate consistency
    # check, verify the whole action and every relator at every surviving row.
    reps = [i for i in range(len(graph)) if root(i) == i]
    for i in reps:
        for g, j in enumerate(graph[i]):
            assert j != -1 and root(graph[root(j)][g]) == i
        for word in relations:
            j = i
            for g in word:
                j = root(graph[j][g])
            assert i == j
    assert all(root(graph[0][g]) == 0 for g in subgroup)
    return len(graph), len(reps)


def gap_input(relations):
    print("F:=FreeGroup(9);; s:=GeneratorsOfGroup(F);;")
    print("r:=", [[i+1 for i in word] for word in relations], ";;")
    print("G:=F/Concatenation(List(s,x->x^2),List(r,w->Product(w,j->s[j])));;")
    print("ct:=CosetTable(G,TrivialSubgroup(G):max:=3000000);;")
    print('Print(Length(ct[1]),"\\n");')


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gap", action="store_true", help="emit full-group GAP input")
    args = parser.parse_args()
    for k in (5, -5):
        rels, generators = presentation(k)
        if args.gap:
            gap_input(rels)
        else:
            total, index = enumerate_cosets(rels, generators)
            assert index == 2048
            print(f"k={k}, triple={generators}, records={total}, index={index}, "
                  f"upper bound={16*index}")
    if args.gap:
        print("QUIT;")
