# Audit of Carlson's edge-ratio paper

**8 December 2026 · Independent arithmetic checks and a family extension.** We used [Drew Carlson, *Edge ratios of 3 × 3 magic squares of squares*, aiXiv 2612.02330](https://aixiv.online/pdf/2612.02330), dated 7 December 2026, and the [pinned TeX source](https://github.com/drew2apps/magic-square-of-squares-lean/blob/e0b37ddd8f8e8353c0dac4898ad3455e600e99b5/papers/edge-ratios/Carlson_edge_ratios.tex). The numbering below is from that version.

## A numerical correction to the abstract and Theorem D

The paper reports a proportion **at least** 0.52097, or 0.45331 using Theorem B alone. These are good rounded approximations, but the claimed lower bounds do not follow by rounding the displayed products upward. The more precise numbers in the paper on p. 30 already indicate this issue.

For the products in Theorems 7.6 and 7.7 we obtained the following rigorous enclosures.

| Quantity | Lower endpoint | Upper endpoint |
|---|---:|---:|
| $\kappa=\Pi_1-\Pi_2/2$ | 0.520966911 | 0.520966941 |
| $\kappa_B$ | 0.453308133 | 0.453308145 |

Thus one can use **at least 0.5209669** and **at least 0.4533081** respectively, assuming the exact density formulas. This corrects a numerical inference. The density of *all* exclusions could still be higher. The denominator here counts admissible partner classes ordered by $N$, not all ratios or all squares.

**Verification.** For $t=p^2$ the three product factors are $t/(t+1)$, $t(t-1)/(t+1)^2$ and $(t-1)/(t+1)$. They differ from 1 by at most $1/p^2,3/p^2,2/p^2$ respectively. The third product is $2\kappa_B$. Our [independent script](../code/audit_edge_ratios.py) rounds down and up using integer arithmetic after every multiplication for primes $p\equiv5\bmod8$ through $L=10^7$. For the omitted terms,

$$
\sum_{n>L,\ n\equiv5\bmod8} n^{-2}\le L^{-2}+1/(8L).
$$

This follows by retaining the first term and integrating with spacing 8. The product of $1-u_j$ lies between $1-\sum u_j$ and 1 for $0\le u_j\le1$. Interval subtraction uses the opposite endpoints. No floating-point estimate or assumption on prime distribution enters the bounds.

## Two simplifications

**Theorem A, pp. 8–10.** For coprime $m,n$, condition P5 already implies P2. No odd prime congruent to 3 modulo 4 divides $b=m^2+n^2$. By P5, the odd part of $b$ is therefore $1\bmod8$. For opposite parity this forces $4\mid mn$. For two odd inputs $v_2(b)=1$ and $b\equiv2\bmod16$. Thus the paper's global local-solubility criterion can be written with P5 alone. At 2 its sufficiency follows by setting $X=1$ for opposite parity or $X=0$ for odd inputs. This observation does not eliminate the need for the odd-place analysis. The parity test remains useful before factorization.

**Lemma 2.7, pp. 7–8.** Its symmetry of T1 holds algebraically over every odd residue ring. In homogeneous coordinates $(u:v)$ define

$$
F_0=m^2v^2+n^2u^2,\quad F_8=n^2v^2+m^2u^2,\quad F_4=(m^2+n^2)(u^2+v^2)/2,\quad L,U=F_4\mp2mnuv.
$$

Simultaneously replace $(m,n)$ by $(m+n,m-n)$ and $(u,v)$ by $(u+v,u-v)$. Direct expansion sends the ordered tuple $(F_0,F_8,F_4,L,U)$ to $4(L,U,F_4,F_0,F_8)$. Both linear transformations are invertible when 2 is a unit, preserve primitive pairs, and square to twice the identity. Sign changes and coordinate swaps likewise permute the forms or leave them unchanged. Hence existence of a primitive local solution is invariant, including at infinity. This also proves the symmetry for tests modulo odd prime powers without enumerating the bad classes. Over a composite ring one must use primitive pairs up to units, not divide by a nonunit.

## Strengthening Corollary 5.9

**Every exponent works in the paper's family.** With the paper's seed and multiplier write $x+iy=\pi_0\alpha^k$. Since $\alpha\equiv1\bmod 8M$, the *signed* coordinates keep the seed residues. Passing to absolute values and ordering changes only signs and permutations in the projective tests. The previous identity therefore removes the open-octant restriction. The ratio is $(|x|+|y|):\big||x|-|y|\big|$ and its partner is $\max(|x|,|y|):\min(|x|,|y|)$. The paper's primitivity and norm arguments still apply. Neither coordinate is zero since $x$ is odd and $y\equiv4\bmod8$.

**A construction using just one seed, with no auxiliary large prime.** More generally take any primitive $z=x+iy$ with $x$ odd, $y\equiv4\bmod8$, and nonsquare norm $N$ supported on primes $1\bmod8$. Suppose it passes the projective five-form tests at a finite set $Q$ of odd primes. Set

```math
H=\mathop{\mathrm{lcm}}\nolimits\big(\{2\}\cup\{q-(-1/q):q\in Q\}\big),\qquad z_j=z^{1+jH},\quad j=0,1,\ldots,
```

where $(-1/q)$ is the Legendre symbol. Then the ratios from $z_j$ and their partners still pass all these tests and are excluded by Carlson's sign law, **conditional on Theorem B**.

1. The exponent is odd. The binomial theorem preserves the parity of the real coordinate and the imaginary coordinate modulo 8. The norm remains nonsquare and has unchanged prime support. Gaussian primitivity persists because no split prime and its conjugate both divide $z$, and its norm is odd.
2. At an inert $q$, the nonzero element $z\bmod q$ satisfies $z^{q+1}=N$, a nonzero scalar. At a split $q$, work in $\mathbb F_q\times\mathbb F_q$. Raising to an exponent congruent to 1 modulo $q-1$ fixes both components, even a zero component. Thus $z_j$ has the same projective residue as $z$ at every test prime. Sign changes and ordering are covered by the symmetry above.
3. The primitive norms $N^{1+jH}$ strictly increase, so the reduced partner ratios are distinct. The parity of the imaginary coordinate gives the negative sign in Theorem B.

For the paper's 34 primes, $H=540078739200$. The seed $357+20i$ suffices. This progression is large but explicit. It generates **excluded ratios**, not solutions. More generally the same argument works whenever the extra tests are invariant under projective scaling, signs and coordinate interchange at those primes.

## Reproduction and limits

Run `python3 code/audit_edge_ratios.py`. The script reconstructs all 484 forbidden classes at the stated 34 primes, checks their symmetries, verifies all 13 seed pairs and partners, and checks the 155-digit prime certificate in §5.4 using the stated radical bound. It also checks the projective exponent step and the product intervals above. It does not independently establish the Cassels–Tate pairing, the analytic equidistribution argument, the Lean results or completeness of any census outside the specified tests.
