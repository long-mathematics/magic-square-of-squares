# The remaining elliptic rank at $a=9240/48841$

**9 December 2026.** The $2^\infty$-Selmer corank of the remaining [fixed-step elliptic factor](corner-product-fibers.md) is one unconditionally. Applying the October 2026 pointwise $2$-converse, under the project's announced-result assumption, gives Mordell–Weil rank exactly one. All three elliptic factors thus have positive rank on this step. The genus-seven Jacobian has rank at least ten, using the earlier lower bounds on its other factors.

## The curve and its Selmer corank

Write $a=9240/48841$, $L=(1-a)^2$ and $M=(1+a)^2$. The remaining curve is
```math
E_1:\quad y^2=(x-1)(x-1/L)(x-1/M).
```
The three displayed roots give full rational two-torsion. A global minimal model is $y^2=x^3+Ax+B$ with
```math
A=-18582582515286923692913800779050025,\qquad
B=-451514177034912954598041560020498167357543773205000 .
```
Its conductor is $1069650693001553461999200$. Its root number is $-1$. Among finite places the negative local signs occur at $2,3,7,11,13,17,193,241$. Their product is $+1$ and the real place has sign $-1$.

The $2$-Selmer dimension is five. The Cassels pairing on it has rank two. For example, a basis from PARI/GP 2.17.3 gives the matrix over $\mathbf F_2$
```math
\begin{pmatrix}
0&1&0&0&0\\[0pt]
1&0&1&1&0\\[0pt]
0&1&0&0&0\\[0pt]
0&1&0&0&0\\[0pt]
0&0&0&0&0
\end{pmatrix}.
```
The rank-two minor in the upper left and the repeated rows certify its rank.

The [independent split-descent verifier](../code/check_step_9240_rank.py) computes the dimension from local squareclasses and detects a nonzero pairing directly. It orders the three integral roots by size. Squareclasses with support in the bad primes and the sign yield 26 binary coordinates for the first two Kummer factors. The real and finite local Kummer conditions impose 21 independent constraints. In the resulting five-dimensional Selmer group the classes $(554,-831,-6)$ and $(858,-55,-390)$ pair nontrivially. Cassels' formula multiplies local Hilbert symbols of the second triple against tangent forms on the covering conics of the first triple. The local products equal $-1$ at $2,11,13$, and $+1$ at every other place. This forces pairing rank at least two. Its kernel contains the two independent torsion classes (the rational torsion group is $(\mathbf Z/2)^2$), and the rank of an alternating form is even, so the pairing rank is exactly two. [Shukla and Stoll, *The Cassels–Tate pairing on 2-Selmer groups of elliptic curves*](https://arxiv.org/abs/2302.01640)

At an odd prime outside the listed support, all three conics in Cassels' construction have smooth reduction. Their primitive tangent lines remain nonzero tangents, since the diagonal coefficients and root differences are units. A primitive local point projects to a primitive point on each conic, since vanishing of the common coordinate and two radical coordinates modulo the prime would force the third radical coordinate to vanish as well. At a point reducing to the tangency, a tangent line cuts out twice the tangent point on the smooth conic over the local integers, so any nonzero tangent value has even valuation there. Away from the tangency the value is a unit. Since the second squareclass triple consists of units, each local Hilbert symbol at these primes is $+1$.

To pass from the pairing to the *full* Selmer group, let $`G=\mathop{\mathrm{Sha}}\nolimits(E_1/\mathbf Q)`$ and $`r=\mathop{\mathrm{rank}}\nolimits E_1(\mathbf Q)`$. The Kummer exact sequence gives $\dim_{\mathbf F_2}G[2]=5-2-r$. The pairing rank is $\dim_{\mathbf F_2}G[2]/2G[4]=2$. The order-two subgroup of the divisible part of $G[2^\infty]$ lies in $2G[4]$, so its dimension is at most $1-r$. Adding $r$ gives $`\mathop{\mathrm{corank}}\nolimits_{\mathbf Z_2}\mathop{\mathrm{Sel}}\nolimits_{2^\infty}(E_1/\mathbf Q)\le1`$. The established $2$-parity theorem over $\mathbf Q$ makes this corank odd because the global root number is $-1$. Thus it equals one. This argument allows an infinite divisible part of $G$ and does not require a rational generator. [Dokchitser and Dokchitser, *On the Birch–Swinnerton-Dyer quotients modulo squares*](https://arxiv.org/abs/math/0610290) · [PARI documentation on the Cassels pairing and rank bounds](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

## Passage to Mordell–Weil rank

Theorem 1.1 of the announced pointwise $2$-converse applies to a rational elliptic curve with a rational two-torsion point and $2^\infty$-Selmer corank zero or one. For $E_1$ both hypotheses have now been checked. The theorem gives Mordell–Weil rank one, analytic rank one and finite $G$. In fact $G[2^\infty]\cong(\mathbf Z/2)^2$. Indeed $r=1$ gives $\dim G[2]=2$, and the pairing calculation then gives $2G[4]=0$. In particular every element of $2$-power order has order at most two. [OpenAI, *A pointwise 2-converse for elliptic curves with rational two-torsion*, Theorem 1.1, October 7 edition](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/A-pointwise-2-converse-for-elliptic-curves-with-rational-two-torsion-October-7-2026/paper.pdf)

The short GP computation below recovers the model, conductor, local signs, rational torsion and pairing rank. Setting the debug level to three before the final command also prints the $2$-Selmer dimension and the pairing matrix. Different bases can give a different matrix with the same rank.

~~~gp
a = 9240/48841;
u = 1/(1-a)^2; v = 1/(1+a)^2;
E = ellminimalmodel(ellinit([0, -1-u-v, 0, u+v+u*v, -u*v]));
print(E[1..5]);
N = ellglobalred(E)[1]; primes = factor(N)[,1]~;
print([N, primes, apply(p -> ellrootno(E,p), primes), ellrootno(E)]);
print(elltors(E)[1..2]);
setrand(1); print(ellrank(E));
~~~

The last line gives $`[1,1,2,[\,]]`$. The argument above uses the computed Selmer dimension and the third entry reporting the pairing rank. The empty point list supplies no rational generator.
