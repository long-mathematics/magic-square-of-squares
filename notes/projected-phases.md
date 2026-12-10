# Eliminating a full Gaussian phase

**Proposed result · 8 December 2026.** The bivariate calculation below excludes all ten matrices left by the unsigned reduction for a center root $e=p^3qr$. It also excludes every center root $e=p^4qr$ and thirteen matrices for $e=p^2q^2r$ with both repeated primes carrying an intermediate entry. All primes in each shape are distinct. The proof works at every center height. The matrices in this note remain impossible if each of the three phases is supported on a nonempty disjoint group of split primes with the specified row direction. The census reducing a center shape to these matrices has its own hypotheses.

| Input | Matrices | Signed systems | Resultants | Maximum resultant degree |
|---|---:|---:|---:|---:|
| $p^3qr$, after unsigned inequalities and the single-direction theorem | 10 | 80 | 82 | 74 |
| $p^2q^2r$, selected matrices with a full row | 13 | 104 | 111 | 116 |
| $p^4qr$, after unsigned inequalities and the single-direction theorem | 15 | 120 | 133 | 98 |

The ten matrices in the first line comprise one with exceptional magnitude one and nine with magnitude two. The computation treats all eight offset signatures for each of them. See the [weighted census and its extension to three prime powers](p3qr.md).

## The next three-prime shape

For $e=p^4qr$, the two simple rows again have endpoint entries. If the $p$ row also has only endpoint entries, rank three is excluded by the endpoint theorem. An entry of magnitude two gives width two after dividing that row by two and using $p^2$ as base, so the [scaled $`(2,1,1)`$ theorem](p2q2r.md#reduction-when-at-most-one-repeated-prime-has-an-intermediate-entry) applies. This leaves exceptional magnitudes one and three.

For each of those two magnitudes the same switches give 134 matrices. Apply the [unsigned bounds](p3qr.md#1-weights-and-the-first-inequalities) with widths $(4,1,1)$. Their pole orders use the actual width $k$ and gap $k-|n|$ throughout. Four matrices survive at magnitude one and nineteen at magnitude three. Four in each list have both remaining rows full. This would give a single nonfull direction of reduced width four, whereas the [single-direction relation](rank-three-five-factors.md#the-remaining-cases-at-equality) requires that width to be at least twelve. At magnitude one there are no further matrices. At magnitude three, each of the fifteen other survivors has a full row. The 120 sign certificates in the third line of the table finish the exclusion.

The same argument gives the $(4,1,1)$ exclusion for three single-prime-power bases with these scaled rows. The argument for the height inequalities uses the same prime-power divisibility as in the $(3,1,1)$ case. The projected equations below only use the disjoint support of the two remaining phases.

## Removing one variable

Use the four signed offsets $a,b,c=a+b,d=a-b$. For a matrix with three prime groups, its four columns give monomials in three rational unit-circle phases. Each phase is a product of powers of $(\pi/\bar\pi)^2$ on its own group of primes. It has infinite order and is itself a square on the rational circle. The normalized offsets are the signed imaginary parts of the four monomials. Gaussian units, choice of conjugate and physical symmetries are accounted for by taking all sign choices with the first positive. See the [Gaussian factorization](gaussian-descent.md#2-the-gaussian-encoding) and [the phase convention](rank-three-intermediate.md#2-three-phases-with-disjoint-supports).

Choose a full row with signs $t_j$ and common absolute exponent $k$. Invert each column monomial for which $t_j=-1$. Its imaginary part changes sign, which multiplies the corresponding offset sign by $t_j$. The four oriented monomials now have the form $T V_j$ with a common phase $T$ (the chosen group phase raised to $k$) and $V_j=X^{u_j}Y^{v_j}$ in the other two group phases. Denote the adjusted signs by $s_j$. Put
```math
A=s_aV_a+s_bV_b-s_cV_c,\qquad B=s_aV_a-s_bV_b-s_dV_d.
```
The magic equations say that $TA$ and $TB$ are both real. Consequently
```math
H(X,Y)=A B^*-B A^*=0,\qquad V_j^*=V_j^{-1}.
```
This deduction covers $A=0$ or $B=0$. The equation is a necessary condition with integer Laurent coefficients. It removes the entire full group even if that group contains several primes.

## Four checks of integrality

For each signed matrix we supply a Laurent polynomial $S(X,Y)$ with integer coefficients and $S(1,1)=0$. For each of $X,X^{-1},Y,Y^{-1}$ separately, the checker subtracts Laurent multiples of $H$ to remove every positive degree in that variable. To see exactly what this verifies, regard $H,S$ as polynomials with integer positive and negative degrees in the chosen variable, with Laurent coefficients in the transverse variable. At the highest positive degree of the current $S$, divide its coefficient by the leading coefficient of $H$ and check that the quotient is Laurent with coefficients in $\mathbb Z[1/2]$. Subtract the corresponding translate of $H$ and descend to the next degree. The checker can discard nonpositive layers since subsequent rewrites only use the next positive layer.

Thus $S(X,Y)$ at a hypothetical solution belongs to $\mathbb Z[i]$. At an odd Gaussian prime with nonzero valuation of $X$, the phase $Y$ is a unit by disjoint prime support. The appropriate rewrite makes the value integral there. The same holds with $X,Y$ exchanged. At all other primes, including the prime above 2, the original integer Laurent expression is integral.

For discovery we used exact linear algebra on finite sets of Laurent monomials to impose the four division conditions, and lattice reduction to find small coefficients. The certificates and divisions may be checked independently of this search.

## The square test and the resultant

Write $S(X,Y)=a_0+i b_0$. The coefficient one-norm of $S$ bounds its complex absolute value. A squared phase $(\pi/\bar\pi)^2$ has real part $1\bmod32$ and imaginary part $0\bmod8$ in the 2-adic integers. These congruences persist in all products and inverses. At the inert prime 3, a square in the norm-one subgroup of order four reduces to $1$ or $-1$. Hence
```math
32\mid a_0,\qquad 24\mid b_0.
```
For each inert auxiliary prime $7,11,19,23,31,43,47,59,67,71,79$ the checker may also reduce $H$ and $S$. It enumerates all pairs of squares in the norm-one subgroup and retains every value of $S$ above $H=0$. Intersecting these lists with the bounded Gaussian integers leaves only the constants tested below.

For a permitted $a_0+i b_0$, clear the Laurent denominators in $H$ and in $S-a_0$ by monomials. Write the latter polynomial as $f=m(S-a_0)$. At a hypothetical point, $f$ vanishes if $b_0=0$. Otherwise $f^2+b_0^2m^2$ vanishes, covering either sign of $b_0$. In every case its resultant with the cleared $H$ in the variable $Y$ is nonzero. Any surviving value of $X\in\mathbb Q(i)$ would have minimal polynomial of degree at most two over $\mathbb Q$. The checker factors the resultant over $\mathbb Q$ and finds every Gaussian rational root of those factors. Every such root either has norm different from one or satisfies $X^4=1$. Both outcomes contradict the prescribed nonempty prime support of $X$.

## Reproduction

Run the [weighted census](../code/check_p3qr.py) with ordinary Python, and the [projected-phase checker](../code/check_projected_phases.py) with SageMath-enabled Python. Each [certificate record](../code/projected_phase_certificates.json) gives the three literal rows, the four original signs and a list of terms $[i,j,c]$ representing $cX^iY^j$.

~~~sh
python3 code/check_p3qr.py
sage -python code/check_projected_phases.py
~~~

For widths three and four the projected-phase checker rebuilds the unsigned census, checks its counts and matches the surviving matrices to the complete sign records. The [two-repeated-prime census](../code/check_p2q2r.py) checks the thirteen projected matrices for its branch.
