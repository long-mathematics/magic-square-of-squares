# Eliminating two circle variables in a bounded search

**12 December 2026 · Proposed algorithm and proof, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [Exact reference implementation](../code/two_factor_search.py)

**Theorem.** Given a bound $B\ge2$, all primitive magic squares of nine distinct positive integer squares of center root $e\le B$ can be listed deterministically in

```math
O\big(B^{9/10}(\log B)^{O(1)}\big)
```

bit operations. If each opposite pair of roots is coprime, the exponent $9/10$ can be replaced by $3/4$.

The algorithm uses only the Gaussian factorization, a small set of sign directions and equations of bounded degree. It imposes no restrictions on prime exponents in the first estimate. It does not rely on a general finiteness theorem. The exponents describe asymptotic cost. The constants and number of small factors matter greatly for a concrete search.

## 1. Twenty-four factors suffice

Normalize the center to 1 and use the [Gaussian construction](gaussian-descent.md#2-the-gaussian-encoding) with the [choice of signs at 2](rank-three-characters.md#from-prime-valuations-to-angles). There are rational unit-circle phases $U_j$ with imaginary parts

```math
d=(a,b,a+b,a-b),\qquad
U_j=\prod_{p\mid e}(\pi_p/\overline{\pi_p})^{2n_{pj}}.
```

Here $p=\pi_p\overline{\pi_p}$ splits and for $p^k\parallel e$ all four magnitudes of the row $n_p$ are at most $k$, with at least three equal to $k$. Each phase is a square on the rational circle, with real part 1 modulo 4. We require the four absolute offsets to be nonzero and pairwise distinct.

Use the eight sign vectors with all coordinates $\pm1$ and the sixteen vectors with one zero and the other coordinates $\pm1$, taking vectors up to overall negation. Call them full and zero directions, respectively. Even a row with an intermediate entry $j$ is a sum of two such vectors with nonnegative integer weights. Give weight $|j|$ to its full sign vector and weight $k-|j|$ to the corresponding zero direction. These weights total $k$. A full row just contributes $k$ to its own direction. Overall negation is absorbed by conjugating the prime.

Collect these prime powers into one Gaussian integer $\alpha_v$ per direction $v$. Choose the associate with positive odd real part. Indeed for odd norm one coordinate is odd and one even, and the unit factor disappears in the phase. Then

```math
\Phi(\alpha)=(\alpha/\overline\alpha)^2,\qquad
U_j=\prod_v\Phi(\alpha_v)^{v_j},\qquad
e=\prod_v \mathrm{N}(\alpha_v).
```

Each $\alpha_v$ has coprime coordinates. Two different factors can share a rational prime, which the enumeration permits.

## 2. The two-variable lemma

Fix two distinct directions $r,s$ from the list. Let $C_j$ be arbitrary rational circle points, viewed as complex numbers of modulus one. On the complex torus set

```math
U_j=C_j t^{r_j}u^{s_j},\qquad d_j=(U_j-U_j^{-1})/(2i).
```

Impose the two equations $d_1+d_2=d_3$ and $d_1-d_2=d_4$. **Every solution with distinct nonzero absolute offsets on the unit circles is isolated even over the complex numbers. There are at most eight such parameter pairs.**

After clearing $tu$ the equations have bidegree at most $(2,2)$. Thus the assertion on the number follows by the intersection bound on $\mathbf P^1\times\mathbf P^1$, removing common components. We prove isolation.

Suppose an irreducible curve of solutions contains such a point. Work on the smooth projective normalization. Two constant offsets would make all offsets constant, so all phases would be constant, impossible by independence of $r,s$. Reversing a phase replaces its offset by its negative, which we track in the equations. Any two offsets determine the others by linear forms. Any three satisfy a linear relation with all three coefficients nonzero.

If all four phases are constants of modulus one times the same variable or its inverse, no curve is possible. As that variable moves on the unit circle, the mean square of each offset is $1/2$, contradicting

```math
d_3^2+d_4^2=2d_1^2+2d_2^2.
```

We will also use a pole observation. At a pole of any offset, at least three have maximal pole order since any two determine the other two. When exactly three do, their leading coefficients are in the ratios of the three ordinary offsets when the fourth is set to zero. Their magnitudes are proportional to $1,1,1$ if the missing offset is a corner ($a$ or $b$) and $1,1,2$ if it is an edge ($a+b$ or $a-b$). In particular two of these three phases cannot use the same monomial up to inversion. After orienting the phases to have the same monomial, their ratio is a constant of modulus one. It would have to be real by the leading coefficients, hence $\pm1$, repeating an absolute offset.

### Two full directions

After inversions, the monomials are $tu$ and $t/u$, both occurring. If one occurs three times, the three-term offset relation fixes that monomial to finitely many possibilities unless the relation is an identity. An identity would give three rational unit vectors with a linear relation of coefficient magnitudes $2,1,1$ or $1,1,1$. In the first case equality in the triangle inequality repeats an absolute offset. In the second the determinant of two of the signed unit vectors would be $\pm\sqrt3/2$, impossible for rational vectors. Thus three offsets are constant on the proposed curve, a contradiction.

If the split is two and two, each pair of offsets is an invertible real linear transformation of the cosine and sine of its monomial. Failure of invertibility would give phases equal up to sign after orientation. The two sets of cosine and sine coordinates must therefore be related by a fixed real linear map. For infinitely many values on the complex conic $x^2+y^2=1$ this map would preserve the quadratic form. It would be orthogonal, so the two monomials would agree up to inversion and a fixed circle constant. The mean-square contradiction applies.

### One full and one zero direction

Orient so that the full exponent is always 1. The monomials are $t$ once and $tu$ or $t/u$ on the other three columns. If only one of the latter types occurs, apply the same three-term argument as above. Otherwise both types occur, one twice. If $u$ is constant use the mean-square contradiction. At a zero or pole of $u$, the function $t$ must be a unit. Otherwise the maximal pole order is the sum of the two absolute orders and is attained at most twice. Consequently exactly three offsets have maximal poles, two from identical monomials. The pole observation rules this out.

### Two zero directions

If the two zeros are in the same column, its offset is a nonzero constant. On the other three columns the monomials are $tu$ and $t/u$ after inversions. Two use the same monomial, which must vary. Their relation with the constant offset is impossible by taking the constant Laurent coefficient.

Suppose the omitted columns differ. The single-coordinate monomials are $t$ and $u$, after inversions. The other two involve both variables. If these coincide up to inversion, make both $tu$ by possibly reversing a parameter. This monomial must vary. At one of its poles the absolute orders of $t,u,tu$ cannot all be equal and positive, because $|a|=|b|=|a+b|$ is impossible for nonzero integers $a,b$. At least three offsets must have maximal pole order, so precisely three do, including the pair with monomial $tu$. This is impossible.

The last list is $t,u,tu,t/u$. A constant parameter would give a single constant offset and three varying offsets with no constant term in the other parameter. A three-term relation including the constant offset excludes this. Thus both parameters vary. Their zeros and poles are disjoint, since simultaneous nonzero orders would give a unique largest absolute order.

At a pole of $t$, orient the three active columns to have $t$ exponent 1. Their leading coefficients, up to individual signs and a common factor, are

```math
A u_0,\qquad B,\qquad C/u_0,
```

where $u_0$ is the value of $u$ there and $A,B,C$ have modulus one. The product of the first and third magnitudes equals the square of the second. Thus the missing offset is a corner. The signed ratios are fixed and each is $\pm1$, determining $u_0$ uniquely. At a zero of $t$ the three coefficients are reciprocated up to a common factor, giving the very same $u_0$. Hence $u$ takes this value at two distinct points and has degree at least two. Interchanging $t,u$ proves the same for $t$.

The curve must now have bidegree at least $(2,2)$. For both equations to contain it they would have to be proportional, which is impossible because the four monomials are distinct up to inversion and the two offset relations are independent. This proves isolation.

## 3. How much can be left unknown?

Give each direction weight $\log\mathrm N(\alpha_v)$. Let $F$ and $Z$ be the sums for full and zero directions, so $F+Z=\log e$.

For any zero direction $s$ take its two completions to full directions. Up to signs the completions are $r$ and $2s-r$. Thus we can omit **all three factors** and absorb them into the two variables of Section 2. The average omitted weight over the sixteen triples is

$$
F/4+Z/16,
$$

since each full direction occurs four times. Alternatively omit a pair of zero directions. Their average combined weight is $Z/8$. The larger average is at least $(F+Z)/10$, with equality when $Z=4F$. In the coprime-pair case $Z=0$.

For each of the sixteen triples and the 120 zero-direction pairs, enumerate tuples of all remaining factors with product of norms at most $B^{9/10}$. Some choice covers every possible solution by the preceding paragraph. For the coprime-pair case just use the sixteen triples, with all zero-direction factors equal to 1 and product bound $B^{3/4}$. In a triple choose a full vector and the zero vector as basis. The third vector is an **integral** linear combination, so both variables are products of integral powers of circle squares. In particular they retain the real part 1 modulo 4.

## 4. Exact recovery and complexity

For a tuple of remaining factors, compute $C_j$ from Section 1 using just those factors. Parametrize $t$ by $(1+iX)/(1-iX)$ and $u$ by $(1+iY)/(1-iY)$. Neither parameter needs to give $-1$ by the normalization at 2. Clear $(1+X^2)(1+Y^2)$ to get two rational polynomials of bidegree at most $(2,2)$.

Discard common components by dividing by the polynomial gcd and ignoring its zeros. If one equation is identically zero, there are no isolated points. Take a resultant to find the first coordinate and specialize the equations to find the second. Keep only rational roots satisfying both original equations. A rational output with distinct, nonzero absolute offsets cannot have been lost on a common component, by Section 2. Check that $1\pm d_j$ are positive rational squares. The least common multiple of the reduced root denominators recovers the primitive center root. Check it against $B$, multiply the entries by its square, and remove duplicate outputs.

There are $O(T)$ Gaussian integers of norm at most $T$. For any fixed number $k$ of factors the number of tuples with product of norms at most $T$ is $O(T(1+\log T)^{k-1})$. One can group the norms between consecutive powers of two and sum by total exponent. The enumeration uses the same bound up to logarithms by recursively listing possible lattice points inside each remaining disk. All integer and rational data in one solve have $O(\log B)$ bits, since the degrees and number of variables are fixed. Fixed-degree gcds, resultants and rational root finding cost polynomial time in the bit length. For the last step one may use [Lenstra, Lenstra and Lovász, *Factoring polynomials with rational coefficients*](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Lovasz/LovaszLenstraLenstrafactor.pdf). This proves the asserted time bounds.

## 5. A modular filter and reproducibility

At an auxiliary prime $p\equiv3\bmod4$ the group of squares on the norm-one circle is cyclic of order $m=(p+1)/2$. No center prime is inert, so all phases reduce at $p$. Tabulate all quadruples of exponents in this group satisfying both offset equations. For each pair $r,s$ project the table modulo the subgroup generated by $r,s$ in $(\mathbf Z/m)^4$. The exponents of the known factors must give a class in this projected table. This test is necessary even when some entries coincide after reduction.

The [reference code](../code/two_factor_search.py) uses SageMath 10.9. Its self-test removes two explicitly chosen factors from a repeated-entry square with normalized $a=0$ and $b=-24/25$. Across all 276 pairs of directions it checks the modular tests, computes the Jacobian and verifies exact recovery in all 247 nonsingular cases. The final distinctness test rejects the witness. It also tests removal of a common component while retaining an isolated point.

~~~sh
sage -python code/two_factor_search.py
sage -python code/two_factor_search.py --bound 50
sage -python code/two_factor_search.py --bound 50 --full-only
~~~

The small unrestricted run has 154,216 residual tuples, 47,280 exact solves and 109,879 isolated rational lifts before final checks. No solution survives. This run tests the implementation. It does not extend the [reported search to center root 10¹⁵](https://labs.ofertiber.com/magic-square/).

## Related work

The prime representation and restrictions on rows are shared with [Schwarz's Gaussian block approach](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/d35c18fd28ed6606e3d0c26c833c2fc2f8c73491/research/prime-support/block-balance.md). The [earlier projection calculation](projected-phases.md) eliminated one full phase for selected three-group matrices. [Tiber's search](https://labs.ofertiber.com/magic-square/research?doc=ALGORITHM_SPEED.md) generates opposite pairs at candidate centers. Here the exponent bound comes from omitting two variables and enumerating products of the remaining norms. We make no priority claim.
