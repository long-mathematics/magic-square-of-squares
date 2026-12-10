# Auel and Singer on the geometry of the magic-square surface

**Audit date** 8 December 2026 · **Version reviewed** [arXiv:2609.09351v1](https://arxiv.org/pdf/2609.09351v1) · **Scope** Theorems 1–3, with a computational check of the evidence for Theorem 3. This is a targeted audit. It does not verify every projection, curve equation or Magma computation in Sections 3–4.

**The posted matrix cannot be an intersection matrix on a smooth projective surface.** Its rank is indeed 518, but its pairing has 63 positive directions. The proposed lower bound of 518 therefore loses its supporting calculation. The automorphism theorem, the Hodge bound of 544 and the torsion-freeness argument have independent proofs. None of these results settles whether a square with nine distinct positive square entries exists.

## Attribution and evidence

[JorisT78’s issue of 1 October 2026](https://github.com/BenSinger2005/A-Geometric-Approach-to-3-x-3-Magic-Squares-of-Squares/issues/1) identified the signature conflict and supplied a six-class witness. [Kacper Bąk, Section 9, pp. 30–32](https://aixiv.online/pdf/2612.01669#page=30) traced errors to node multiplicities, provided a local correction and computed a corrected matrix of rank 424 under stated assumptions. Bąk’s separate Theorem D claims a geometric Picard number of 426. That recent preprint describes AI-assisted work without human refereeing. The calculation here does not verify Theorem D.

This audit gives a five-class certificate, a way to **recover the unique smallest set of suspect incidences directly from the matrix** under a local-error model, and an independent exact check of both matrix signatures. These checks use Singer’s [pinned data](https://github.com/BenSinger2005/A-Geometric-Approach-to-3-x-3-Magic-Squares-of-Squares/blob/558c99945561bc3eb7a07c01c2ce72798b9cfea7/IntersectionMatrix.m). The arithmetic does not use the conclusions of either preprint as premises.

## A five-class certificate

Write $M$ for the deposited matrix, with one-based indices. Its principal block on $(449,450,807,961,333)$ is

$$
\begin{pmatrix}
-16&16&0&0&0\\
16&-16&0&1&0\\
0&0&0&0&8\\
0&1&0&-2&1\\
0&0&8&1&-16
\end{pmatrix}.
$$

In these coordinates take $v=(2,2,0,1,0)$ and $w=(0,0,2,0,1)$. Their Gram matrix is

```math
\begin{pmatrix}2&1\\1&16\end{pmatrix}.
```

The first diagonal entry is positive and the determinant is 31. This is a positive definite plane. The Hodge index theorem permits at most one positive direction on the span of any collection of divisor classes on a smooth projective surface. This contradiction needs neither irreducibility of the listed curves nor a numerical eigenvalue computation.

## Recovering the suspect incidences

The [accompanying Magma code, lines 45–117](https://github.com/BenSinger2005/A-Geometric-Approach-to-3-x-3-Magic-Squares-of-Squares/blob/558c99945561bc3eb7a07c01c2ce72798b9cfea7/PicardRankCodeSquareOfSquares.m#L45-L117) orders 948 curve classes first and 256 exceptional classes last. Write

```math
M=\begin{pmatrix}A&B\\ B^t&-2I_{256}\end{pmatrix}.
```

Here $B$ records membership at a node as 0 or 1. The code uses actual multiplicities in the subtraction for pairs of curves, yet it uses binary membership when pairing curves with exceptional classes. The diagonal is computed from the downstairs arithmetic genus. [Section 5, pp. 39–40](https://arxiv.org/pdf/2609.09351v1#page=39) assumes simple incidence and distinct tangent directions at common nodes.

**Local-error model.** Assume each pair of distinct records represents curves with no common component. Suppose a negative pairing of two records sharing exactly one node can only arise from a faulty incidence of one of the two curves at that node. This is a deliberately limited diagnostic model. An error in an unrelated intersection length or a shared component could invalidate it.

**Proposition.** Under this model at least 256 curve–node incidences must be suspect. There is exactly one size-256 cover of the conflicts from entries equal to $-1$. Its flags lie on rows 449–464 and 665–712, with four flags on each row.

**Proof.** Form a graph on the 6,912 pairs $(i,p)$ with $B_{ip}=1$. Each of the 1,024 unordered pairs with $A_{ij}=-1$ has exactly one common node $p$. Join $(i,p)$ to $(j,p)$. The script checks the following integer counts directly.

| Degree | Number of vertices |
|---:|---:|
| 0 | 6,144 |
| 2 | 512 |
| 4 | 256 |

A vertex covers at most four edges. Covering 1,024 edges with 256 vertices requires every chosen vertex to have degree four. There are exactly 256 such vertices. Each edge has exactly one endpoint of degree four, so these vertices do cover the graph. This proves both minimality and uniqueness. The row ranges follow by grouping the selected vertices by curve. $\square$

The same test works for other incidence datasets. If a graph has $m$ edges and maximum degree $d>0$, every cover has size at least $\lceil m/d\rceil$. When there are exactly $m/d$ vertices of degree $d$ and they cover all edges, they form the unique minimum cover. Here the recovery uses only the $-1$ conflicts. The 512 entries equal to $-2$ and 512 equal to $-4$ provide additional checks on the repair.

## Replaying the proposed repair

Let $D$ be the binary matrix of flags just recovered. **Assume** that each flagged incidence has two transverse branches separated by resolution and every other incidence is simple. Put $N=B+D$ and $P=B-D$, so $P$ is $N$ reduced modulo two. Bąk’s [Lemma 9.2](https://aixiv.online/pdf/2612.01669#page=31) gives the local contribution on the resolution for two reduced curve germs without a common component. For intersection length $L$ downstairs and multiplicities $m,n$, it is

$$
L-\frac{mn+(m\bmod 2)(n\bmod 2)}{2}.
$$

The code subtracts $mn$ from $L$. Thus the corrected off-diagonal curve block is obtained by adding $(NN^t-PP^t)/2$ to $A$ off the diagonal. Replace $B$ by $N$. Each separated ordinary double point lowers the arithmetic genus by one and the adjunction self-intersection by two, so set the new diagonal to $A_{ii}-2\sum_p D_{ip}$. The script confirms that no negative off-diagonal entries remain.

| Matrix | Positive | Negative | Zero | Rank |
|---|---:|---:|---:|---:|
| Posted | 63 | 455 | 686 | 518 |
| Conditional repair | 1 | 423 | 780 | 424 |

The signatures are exact statements about these two arrays. The repaired array passes a necessary test. Identifying it as the geometric pairing still requires checking the curve records, local branches, intersection lengths, degrees and arithmetic genera. Even a verified rank-424 span could be a proper subspace of the full Néron–Severi group.

## What survives and what extends

Let $V$ be the projective surface of the nine square roots and $\pi:X\to V$ the minimal resolution. Work over the complex numbers.

- **Theorem 2.** As a cross-check on [pp. 12–14](https://arxiv.org/pdf/2609.09351v1#page=12), the smooth complete intersection of six quadrics has total Chern class $(1+H)^9/(1+2H)^6=1-3H+12H^2$ through degree two. Its degree is 64, hence $K^2=576$ and $e=768$. With $q=0$, Noether’s formula gives $p_g=111$, then $b_2=766$ and $h^{1,1}=544$. The paper’s nodal smoothing argument transfers the topological invariants. The Hodge bound follows independently of the pairing.
- **Proposition 5.1.** The assertion on [p. 38](https://arxiv.org/pdf/2609.09351v1#page=38) about invariance of Picard groups under algebraically closed field extension needs qualification in general. Here $q=0$ makes the connected Picard variety trivial. One can first use the exponential sequence over $\mathbb C$ to inject the Picard group into torsion-free integral cohomology, then use injectivity of scalar extension for line bundles to deduce geometric torsion-freeness. No lattice rank calculation is needed.
- **Theorem 1.** Lifting automorphisms to a resolution by itself gives only one direction of [the assertion on p. 9](https://arxiv.org/pdf/2609.09351v1#page=9). The reverse direction follows because $`K_X=\pi^*\mathcal O_V(3)`$ and the canonical morphism is $`\pi`$ followed by an embedding. Thus every automorphism descends. Torsion-freeness forces preservation of the unique cube root $`\pi^*\mathcal O_V(1)`$. The diagonal quadrics and their Gale-dual grid then yield the sign changes and eight square symmetries in the paper. The disputed matrix never enters this reasoning.

**Extension to dominant rational transformations.** Every dominant rational self-map of $V$ is one of those 2,048 automorphisms. Indeed, lift it birationally to a dominant rational map $f:X\dashrightarrow X$. Pullbacks of regular two-forms extend across the finite indeterminacy set on the smooth surface. In characteristic zero dominance makes this pullback injective, hence invertible on the finite-dimensional space of canonical forms. On a dense open set the canonical map intertwines $f$ with the induced projective transformation, since the common Jacobian factor cancels in projective coordinates. The latter preserves the closed canonical image, isomorphic to $V$. Hence the original map agrees rationally with an automorphism of $V$. After squaring the roots only rotations and reflections remain.

For a rational self-map with curve image, resolve the map to the normalization of that curve. Positive genus would supply a nonzero regular one-form on a blowup of $X$, contrary to $q=0$. Consequently only genus zero can occur. If one also accepts [Carlson’s genus-zero classification, Theorem 1.1](https://aixiv.online/pdf/2612.00004#page=2), all such images give repeated entries. This last deduction depends on a separate recent preprint. The argument does not cover multivalued correspondences or general arithmetic algorithms.

## Reproduction

Run [the audit script](../code/audit_auel_singer.py) with Python 3 and NumPy from the repository root.

```sh
python code/audit_auel_singer.py
```

An optional argument supplies a local copy of the pinned matrix. The script verifies the SHA-256 digest and reads only integer data. For each block matrix it removes $-2I$ by congruence and uses $S=2A+BB^t$ with the corresponding blocks. Elimination modulo 65,537 proposes a column list $I$ and coefficient matrix $Y$. The script verifies $S_{:,I}Y=4S$ over the integers, with a bound against integer overflow. It then verifies nonsingularity and inertia of $S_{I,I}$ by exact symmetric elimination with arbitrary-precision integers. The column identity bounds the rank from above and the nonsingular principal block bounds it from below. The exceptional block adds 256 negative directions. No floating-point threshold is used.
