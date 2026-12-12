# An obstruction from the parity of four Gaussian signs

**12 December 2026 · Proposed proof, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [Exact finite check](../code/check_balanced_directions.py)

**Result.** In a primitive magic square of nine distinct positive squares, at least three different sign directions of the **same parity** must occur among the endpoints defined below. This applies in every rank. In particular, if every opposite pair of roots is coprime and the valuation matrix has four distinct directions, the split by parity must be 4 to 0 or 3 to 1 in some order. A split of 2 to 2 is impossible, at every center height.

The [earlier two-group argument](rank-three-one-direction.md#1-two-groups-with-aligned-triples) requires an actual exceptional entry for its contradiction. Here the obstruction works also when all rows are full. It uses two products of real numbers and a check modulo 16. It does not require a conjecture on rational points.

## Directions

Use the [Gaussian representation](gaussian-descent.md#2-the-gaussian-encoding) and normalize the center to one. The signed offsets are $d=(a,b,a+b,a-b)$. All have 2-adic valuation at least three because the original roots are odd. Use rational unit phases

$$
U_j=R_j+i d_j,\qquad R_j\equiv1\pmod4.
$$

Choose between $U_j$ and $-\overline U_j$ to arrange the indicated sign of the real part. Above each $p^k\parallel e$ of the primitive center root $e$, choose one of the two Gaussian primes and write $2n_{pj}$ for its valuation on $U_j$. There are no other finite primes at which a phase fails to be a unit. As in the cited representation, $|n_{pj}|\le k$, with at least three equalities.

A sign direction is a vector of four signs modulo simultaneous negation. Its parity is the product of the signs. There are four directions of each parity. A full row contributes the direction of $n_p/k$. If one coordinate has smaller magnitude, complete it in **both** ways by a sign, keeping the other three signs. These are its two endpoints. In fact $n_p/k$ is a convex combination of their representatives. Reversing a column sign for every prime at once preserves the result, possibly interchanging the two parities.

Suppose there were at most two endpoints of each parity in the union over all primes. Enlarge the union if necessary to a set $S$ of two directions of each parity. There are $\binom{4}{2}^2=36$ such sets.

## A rational product that must be integral

Take opposite-parity directions in $S$. Representatives $s,t$ can be chosen to differ in precisely one coordinate $j$. In order of the omitted coordinate use the following relation vectors on $d$.

$$
(0,-2,1,-1),\quad(-2,0,1,1),\quad(1,-1,0,-1),\quad(1,1,-1,0).
$$

Write $\lambda$ for that relation, $L_i=\lambda_i s_i$, and $T_L=L\cdot R$. Then

$$
T_L=\sum_i L_i U_i^{s_i}=\sum_i L_i U_i^{-s_i},
$$

since $\lambda\cdot d=0$. Global negation only changes the overall sign of $T_L$. We have $0<|T_L|<\lVert\lambda\rVert_1\le4$. The strict upper bound follows from $|R_i|<1$. For nonvanishing, a zero sum with three unit coefficients would give an equilateral triangle with rational coordinates, impossible by its area. With magnitudes $2,1,1$, equality in the triangle inequality would force equal absolute offsets.

Match the two positive-parity directions with the two negative-parity directions in either order to obtain $L,M$. We claim

$$
T_L T_M\in\mathbf Z.
$$

At a full row, one triple has three aligned signs, so its valuation is at least $2k$ by one of the two expressions above. The other valuation is at least $-2k$. At a nonfull row with both endpoints in the same matched pair, that pair omits the varying coordinate and the same proof works. If the endpoints are in different pairs, let the row be $k(\alpha s+(1-\alpha)t)$ with $s$ in the first pair and $t$ in the second. Use the expression for $T_L$ oriented to agree with $s$ on its triple. Each nonzero summand has valuation at least $2k(\alpha-(1-\alpha))$. Orient $T_M$ to agree with $t$ to get the opposite lower bound. The product is integral there as well. All other primes are automatic. This proves the claim even for intermediate exponents.

Now $R_i^2=1-d_i^2$ and $v_2(R_i+1)=1$, so $R_i\equiv1\pmod{32}$. Set $L_0=\sum L_i$, $M_0=\sum M_i$. The integer $T_LT_M-L_0M_0$ is divisible by 32, with absolute value strictly less than 32. Therefore for **both** matchings

$$
T_L T_M=L_0M_0. \tag{1}
$$

A zero on the right is already impossible.

## The dyadic check

Write $h=\min(v_2(a),v_2(b))\ge3$ and $(a,b)=2^h(u,v)$ with at least one 2-adic unit. Put $V=(u^2,v^2,(u+v)^2,(u-v)^2)$. Then

$$
R_i-1=-2^{2h-1}V_i-(R_i-1)^2/2.
$$

Since $v_2(R_i-1)\ge 2h-1$, after division by $2^{2h-1}$ the last term is zero modulo 16, including at $h=3$. The product of two linear increments also vanishes after this division modulo 16. Thus (1) forces

$$
L_0(M\cdot V)+M_0(L\cdot V)\equiv0\pmod{16}.
$$

The [checker](../code/check_balanced_directions.py) generates the entire list of 36 sets. For 12 sets, two columns of the four sign representatives are equal up to a common sign. The same equality persists in every convex combination and hence for all valuation rows. The two corresponding phases agree up to inversion and a Gaussian unit. Their real parts are 1 modulo 4 and their imaginary parts vanish modulo 8, so the unit is 1. This would repeat an absolute offset. For 11 more sets, a matching has zero constant product. For the last 13 sets, none of the $16^2-8^2=192$ primitive residue pairs satisfies both congruences. This exhausts the balanced case.

## A quantitative version

For any of the 24 independent sets $S$, even if some endpoints are outside $S$, give a full row weight $2k$ and a nonfull row with exceptional entry $n$ the two weights $k+n,k-n$ at its positive and negative completions. Let $m_p$ be the total weight outside $S$ at $p$, and put $B_S=\prod p^{m_p}$. Then

$$
B_S>2^{h-3}.
$$

Indeed, the same valuation bounds show that $B_S^2T_LT_M$ is integral. If only one endpoint is covered, orient one triple to it and bound the second by $-2k$. If neither is covered use $-4k$ for the product. The finite check proves that at least one difference in (1) is nonzero. Multiplying that difference by $B_S^2$ gives a nonzero integer divisible by $2^{2h-1}$ of magnitude less than $32 B_S^2$. This proves the inequality.

Run `python3 code/check_balanced_directions.py`. The restriction leaves unbalanced sets, including the four independent rows $(1,1,1,1),(1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1)$. These are possible sign data only. The calculation neither exhibits nor rules out a square with those data.
