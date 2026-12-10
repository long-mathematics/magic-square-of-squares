# The second cubic cover and all dyadic classes

**Research note · 8 December 2026.** Every rational point on the [genus-two curve](genus-two-descent.md) has one of five explicitly determined images in $J(\mathbb Q)/2J(\mathbb Q)$. All five already occur at small rational points. This gives a list of twists for elliptic-cover calculations, without asserting that the known points exhaust any twist.

## 1. Definitions and result

Use $t=1-2x$ and
```math
w^2=H(t)G(t),\qquad H=t^3-t+1,\qquad G=2t^3-3t^2-2t+4.
```
Write $K_2=\mathbb Q(b)$ where $b^3-b^2+b-2=0$. Then
```math
\beta=(1-b-b^2)/2,\qquad G(\beta)=0,\qquad
W_2(t)=(t-\beta)H(t),\qquad d(t)=W_2(t)/W_2(1).
```
The use of a ratio removes the fixed norm class of $W_2(1)$, whose norm is $1/2$. A twist written with the unnormalized quantity should use the actual $W_2(t_0)$ in the indicated row. The three bits are exponents modulo two in the ordered basis $(b-1,2b,5(b+1))$. Write $D_1,D_2,D_3$ for the point differences of [Section 3 of the descent note](genus-two-descent.md#3-three-independent-classes), in that order. The Abel–Jacobi base point has $t=1,w=1$.

| Dyadic condition on $t$ | Bits of $d(t)$ | Known abscissas $t_0$ in this class | Class of the point difference |
|---|---|---|---|
| $t\equiv1\pmod4$ | 000 | $1,5$ | $0$ |
| $t\equiv3\pmod4$ | 100 | $-1,3$ | $D_1$ |
| $t\equiv0\pmod{16}$ | 110 | $0$ | $D_2$ |
| $t\equiv14\pmod{16}$ | 011 | $-2$ | $D_3$ |
| $v_2(t)=-1$ | 101 | $1/2$ | $D_2+D_3$ |

The hypotheses in the table refer to rational points, so the final row includes only the locally admissible subdisks specified below. Neither cubic has a rational root. The two points at infinity are not rational since the leading coefficient is 2.

## 2. Which dyadic disks can contain points?

For $t$ odd the product $HG$ is $1\bmod8$. For $t=2s$ we have
```math
G(2s)/4=4s^3-3s^2-s+1,
```
an odd integer for integral $s$. Reducing $H(2s)G(2s)/4$ modulo eight for $s=0,\ldots,7$ gives $1,7,7,5,5,3,3,1$. The even integral possibilities are therefore exactly $0,14\bmod16$.

If $v_2(t)\le-2$ then $v_2(HG)=6v_2(t)+1$ is odd. For $v_2(t)=-1$ put $T=2t$ and
```math
H_*=T^3-4T+8,\qquad G_*=T^3-3T^2-4T+16.
```
Then $`HG=H_*G_*/32`$ and $`H_*`$ is odd. The product is a nonzero square in $`\mathbb Q_2`$ precisely when for some positive odd $`j`$
```math
G_*(T)\equiv2^j H_*(T)\pmod{2^{j+3}}.
```
In fact $`j=v_2(G_*)`$, the valuation $j-5$ must be even, and the remaining unit must be $1\bmod8$. Each $j$ gives exactly one odd residue class of $T$, since the difference has a simple root at $1\bmod2$. For $j=1,3,5,7$ these are $1\bmod16$, $39\bmod64$, $15\bmod256$ and $175\bmod1024$. The isolated local branch point $G_*=0$ cannot have rational $t$.

## 3. Why local agreement fixes the global class

For a rational point $P$ with coordinate $t$, the normalized second component of the descent map of $P-P_0$ is
```math
\frac{t-\beta}{1-\beta}G(t)\equiv d(t)\pmod{K_2^{\times2}},
```
because $HG$ is a square. The [global descent calculation](genus-two-descent.md#2-the-global-upper-bound) shows that these norm-square classes are determined by localization at two. In fact the unramified quadratic completion $L$ alone suffices. The other completion is $\mathbb Q_2$, and if a ratio is square in $L$ its norm from $L$ is square, so the total square norm forces its component in $\mathbb Q_2$ to be square as well.

At $L$ the valuation of $\beta$ is one. Indeed $b$ reduces to the quadratic factor $b^2+b+1$ modulo two in $L$, while it reduces to zero at the linear prime. At the latter $v_2(\beta)=-1$ and $N(\beta)=-2$, so $-1+2v_L(\beta)=1$. In particular $t-\beta$ is a unit for odd $t$. For even $t$ it has valuation one, since $N(t-\beta)=G(t)/2$ has valuation one and the linear component again has valuation $-1$.

For odd $t$ choose $`t_0\in\{1,3,5,-1\}`$ in the same class modulo eight. For even $t$ choose $0$ or $-2$ in the same class modulo sixteen. In both cases $(t-\beta)/(t_0-\beta)$ and $H(t)/H(t_0)$ are $1\bmod8$ in $L$, hence squares by Hensel’s lemma. For a half-integral point,
```math
16W_2(t)=(T-2\beta)(T^3-4T+8)\equiv -3-2\beta\pmod8,
```
since $T$ is odd and $v_L(\beta)=1$. This is a unit independent of the subdisk. Comparison with $t_0=1/2$ therefore gives a square ratio in this case as well.

The following witnesses complete the calculation. In each row $d(t_0)$ is exactly the basis product indicated by the bits times $r^2$.

| $t_0$ | Bits | $r$ |
|---|---|---|
| $-2$ | 011 | $(1+b-b^2)/2$ |
| $-1$ | 100 | $1-b$ |
| $0$ | 110 | $(-1+b-b^2)/2$ |
| $1$ | 000 | $-1$ |
| $3$ | 100 | $-5(b+1)$ |
| $5$ | 000 | $11-22b$ |
| $1/2$ | 101 | $-b/4$ |

The second components of $D_1,D_2,D_3$ are $100,110,011$, independent over $\mathbb F_2$. They therefore determine the full point-difference class modulo two. The [PARI/GP checker](../code/genus_two_descent.gp) verifies the witnesses by exact arithmetic, along with the local residue calculations.
