# The seven independent double covers from the eight progressions

**12 December 2026 · Proposed proof with a finite calculation, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [Coset enumeration](../code/check_progression_covers.py) · [Arithmetic restrictions](eight-progressions.md)

Let $X$ be the projective surface of roots $x_{ij}$ of the nine entries $E+ia+jb$, with $i,j\in\lbrace -1,0,1\rbrace$. Its smooth locus $X^{\rm sm}$ is obtained by deleting just the 256 nodes. It includes smooth points with repeated entries. This distinction is important when applying the result to descent.

**Theorem.** Over the complex numbers,

$$
\pi_1(X^{\rm sm})\simeq(\mathbf Z/2\mathbf Z)^7.
$$

The seven generators of the character group can be given over the rationals. In an integer solution the entries form eight arithmetic progressions. After choosing the root signs as below, the gcds of the roots in these progressions determine the seven character values. Every connected finite geometric étale cover of this smooth locus is a quotient of their joint cover. A smooth projective compactification of any such cover has irregularity zero. In particular this route cannot give a nonconstant map to a fixed curve of positive genus. Covers allowed to ramify along curves of repeated or zero entries need separate analysis.

## Seven characters

The eight triples $L$ are the three rows, three columns and two diagonals in the **coefficient grid** $(i,j)$. For consecutive root coordinates $u,v,w$ on such a triple,

$$
u^2+w^2=2v^2.
$$

Use the linear forms

$$
F_L=\frac{2v+u+w}{4},\quad F'_L=\frac{2v-u-w}{4}.
$$

Their product is $((u-w)/4)^2$. They vanish simultaneously precisely at $u=v=w=0$. Each triple gives 32 nodes there. Indeed the three corresponding lines in the entry plane meet at one point where the six remaining entries are nonzero. Their roots give $2^5$ projective sign choices. Locally the other roots lift uniquely on each such sheet, leaving the ordinary quadratic cone $u^2+w^2=2v^2$. At an intersection of only two cell lines the two corresponding roots are local coordinates. See [Auel and Singer, Section 1](https://arxiv.org/pdf/2609.09351v1#page=6) for the surface and the projection.

Fix one triple $L_0$. The seven functions $F_L/F_{L_0}$ have even orders along all divisors in $X^{\rm sm}$. Locally trivialize the linear forms using a nonzero coordinate. At a zero of either form its partner is a unit, so the zero has even order. After adjoining a square root and normalizing, the cover is étale there as well.

On the resolution, $F_L$ in a local trivialization has order one on each exceptional curve belonging to $L$, by blowing up the vertex of the cone. At a node of any other triple the order is even by the same unit argument. The parity at any one node of $L\ne L_0$ therefore detects the exponent of exactly one ratio. The seven classes are independent even over the complex numbers. They give a connected étale cover of degree 128 and a surjection from the fundamental group onto $(\mathbf Z/2\mathbf Z)^7$.

## A group of order at most 32,768

Write $B$ for the complement of the nine lines $E+ia+jb=0$ in the projective plane. Above $B$ the surface is a connected Galois cover with group

$$
V=(\mathbf Z/2\mathbf Z)^9/\langle (1,\ldots,1)\rangle .
$$

Indeed small loops about the lines change individual signs. Let $G$ be the quotient of $\pi_1(B)$ obtained by imposing that every line meridian has square one. There is an exact sequence

$$
1\to\pi_1(X^{\rm sm})\to G\to V\to 1.
$$

To see this, first take the kernel of the sign map on $\pi_1(B)$. It is the group of the unbranched cover. Restoring the divisors above the lines kills the meridians about those divisors. Near a general point the map is locally squaring in one coordinate, so these are precisely lifts of the squares of downstairs meridians. Allowing all lifts gives the normal closure downstairs, including conjugation by paths changing the sheet. Adding or removing finitely many smooth points of a complex surface does not change its fundamental group. The nodes stay deleted throughout.

Here is a reproducible upper bound for the order of $G$. We give the details of the presentation and of the calculation so that a group order reported by software need not be taken on trust. We use the meridian description and Zariski–van Kampen method in [Cogolludo-Agustín, Chapter 2](https://riemann.unizar.es/~jicogo/papers/pau-bm.pdf#page=29), including Proposition 1.2 for restoring a divisor, and the [line arrangement discussion](https://riemann.unizar.es/~jicogo/papers/pau-bm.pdf#page=48).

### Generators and crossings

Number the cells from 0 to 8 in lexicographic order of $(i,j)$. Set $b-ka=1$, $x=a$, $y=E$ with $k=5$. The nine affine lines are

$$
y=-(i+kj)x-j.
$$

They have distinct slopes, so the chosen line at infinity contains no intersection point. Start with meridians ordered by increasing $y$ at large negative $x$. Their indices are $0,3,6,1,4,7,2,5,8$. These generators are involutions in $G$. Their ordered product is one by the projective relation on a generic fiber.

Sweep $x$ from left to right. Each event reverses a consecutive block of two or three strands. Crossings with the same $x$ occur in disjoint disks, so their local twists act on disjoint blocks. For current meridians $a_1,\ldots,a_l$ in a block put $T=a_1\cdots a_l$. The loop about the event makes a full twist. Its action conjugates the meridians by $T$ or its inverse. Impose that $T$ commute with the first $l-1$ meridians, which implies commutation with the last. For transport to the other side of the event, reverse the block and replace the meridian on strand $j$ by

$$
(a_1\cdots a_{j-1})a_j(a_1\cdots a_{j-1})^{-1}.
$$

This is the half twist obtained from the adjacent move $(a,b)\mapsto(aba^{-1},a)$. The other direction of the half twist gives the same transport modulo the full twist relations. There are 12 double and eight triple crossings, hence 29 relators including the projective relation, in addition to the involutions. It suffices that these are valid relations on a generating set.

### A subgroup and the index calculation

The first triple for $k=5$ consists of strands $6,4,2$. Earlier double crossings only conjugate by commuting elements. Thus the subgroup generated by these three original involutions $a,b,c$ in crossing order has $t=abc$ central. As $c=bat$ and $c^2=1$, we have $(ab)^2=t^2$. Conjugating by $a$ inverts $(ab)^2$, so $t^2$ has order at most two. Modulo $t^2$ the generators commute. The subgroup has order at most 16.

The [standalone verifier](../code/check_progression_covers.py) enumerates right cosets of this subgroup in the presented group. It starts at the subgroup, with the three generators fixing it. Each edge labeled by an involution can be traversed in either direction. Trace each relator from both ends of a loop at an existing coset. Create fresh records for successive prefixes in any gap and join the last edge. If the path is already complete, identify its endpoints. Whenever two edges with the same origin and label have different destinations, identify those destinations and propagate their edges.

Each record names a genuine coset, with repetitions allowed. Each identification follows from the subgroup or a relator, or from equality after acting by a generator. Thus no two genuinely distinct cosets are identified. Once every surviving record has every outgoing edge, every word reaches a record. This gives the upper bound. The verifier also checks each involution and all 29 relators on the entire final table.

| Projection parameter | First triple, sorted | Records created | Final index |
| ---: | --- | ---: | ---: |
| 5 | 2, 4, 6 | 17,258 | 2,048 |
| −5 | 2, 5, 8 | 17,328 | 2,048 |

Either calculation gives $|G|\le16\cdot2048=32768$. Since $|V|=256$, the upper bound for $|\pi_1(X^{\rm sm})|$ is 128. The seven independent characters achieve it. This proves the theorem on the fundamental group.

## Consequences for descent

By the correspondence between finite étale covers over the complex numbers and finite topological covers, every connected finite geometric cover étale on this locus comes from a subgroup of the computed group. In particular the 127 nontrivial double covers correspond to the nonempty even subsets of the eight triples, by taking products of the ratios. For any connected finite cover the fundamental group is finite. Inclusion into a smooth projective compactification induces a surjection on fundamental groups by general position. Its first Betti number is zero, so Hodge decomposition gives irregularity zero. This also precludes a nonconstant rational map to a positive-genus curve, since after resolving indeterminacy the pullback of a nonzero holomorphic differential would be nonzero.

At a primitive square with distinct entries choose signed roots congruent to 1 modulo 4. For each triple $L$ let $g_L$ be the positive gcd of its three roots, and let $d_L$ be the choice of sign of $g_L$ congruent to 1 modulo 4. The [elementary calculation](eight-progressions.md#the-squareclass-of-a-triple) gives

$$
[F_L/F_{L_0}]=[d_L/d_{L_0}]\quad\text{in }\mathbf Q^\times/\mathbf Q^{\times2}.
$$

The eight positive gcds are pairwise coprime. Thus a rational point with these normalized signs lifts to the particular joint cover above if and only if every $g_L$ is a square. Other squareclasses specify twists and cannot simply be discarded. The result does not classify finite covers of the smaller open surface where all collisions and zeros are removed.

## Reproduction

Run from the repository root. The first command uses the Python standard library. The next two give an independent enumeration of the full group in GAP, using the same generated relators.

```sh
python3 code/check_progression_covers.py
python3 code/check_progression_covers.py --gap > grid.g
gap -q grid.g
```

The two full-group orders computed with GAP 4.15.1 were both 32,768. The code checks the finite group calculation. The presentation, the seven characters and the geometric interpretation require the preceding argument.
