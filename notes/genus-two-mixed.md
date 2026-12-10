# Two elliptic rank bounds over the degree-nine compositum

**Result.** For the two classes $t\equiv-2\pmod{16}$ and $v_2(t)=-1$ on the [genus-two curve](genus-two-descent.md), the mixed elliptic covers below have Mordell–Weil rank at most 6 and 7 respectively over a field of degree nine. The bounds are unconditional. A [full 2-descent](genus-two-full.md) improves the second bound to five. They leave open which rational parameters occur on these covers.

## 1. Combining the cubic fields

Use $H(t)=t^3-t+1$, $G(t)=2t^3-3t^2-2t+4$ and $v^2=H(t)G(t)$. Take
```math
K=\mathbb Q(a,u),\qquad H(a)=0,\quad u^3-u^2+u-2=0,\quad b=(1-u-u^2)/2.
```
Then $G(b)=0$. Define the quadratics
```math
U(t)=H(t)/(t-a),\qquad V(t)=G(t)/(t-b).
```
The [first](genus-two-descent.md#4-a-direct-cubic-field-test-for-every-rational-point) and [second](genus-two-second-field.md) square-class tables fix the classes of $(t-a)G(t)$ and $(t-b)H(t)$ in each case. Their product is $(t-a)^2(t-b)^2U(t)V(t)$. Hence $U(t)V(t)$ has the same square class in $K$ as $U(k)V(k)$, where $k=-2$ or $1/2$ respectively.

Put $d=U(k)V(k)/s_k^2$. For reproducibility the following vectors give $s_k$ in the ordered basis $(1,a,a^2,u,au,a^2u,u^2,au^2,a^2u^2)$.
```math
s_{-2}=(-2,-2,2,3,-2,-3,0,0,2),\qquad
s_{1/2}=(-4,1,8,0,-5,-4,4,-1,0)/8.
```
Then $q^2=dU(t)/V(t)$ has a solution $q\in K$. Write
```math
J_0=\mathop{\mathrm{disc}}\nolimits(U),\qquad J_2=\mathop{\mathrm{disc}}\nolimits(V),\qquad
J_1=\mathop{\mathrm{disc}}\nolimits(U-V)-J_0-J_2,
```
using the binary quadratic discriminant. The discriminant of $q^2 V-dU$ as a quadratic in $t$ must be a square, say
```math
z^2=J_2q^4+dJ_1q^2+d^2J_0.
```
This remains valid if the leading coefficient vanishes. Thus $X=J_2q^2$, $Y=J_2qz$ yield a point on
```math
E:\quad Y^2=X(X^2+BX+C),\qquad
B=dJ_1,\qquad C=d^2J_0J_2.
```
Set $D=B^2-4C$. The dual curve is $E':Y^2=X(X^2-2BX+D)$. The chosen scalings make both models integral.

## 2. The two descent images

Use the [standard 2-isogeny descent](https://www.math.kent.edu/~yu/research/comp.pdf#page=3). The maps $\alpha,\alpha'$ to square classes send a point to its nonzero abscissa, the origin to 1 and $(0,0)$ to $C,D$ respectively. Their kernels are the images of the isogenies from the opposite curves. Globally
```math
\mathop{\mathrm{rank}}\nolimits E(K)=\dim\alpha(E(K))+\dim\alpha'(E'(K))-2.
```
Here and below dimensions are over $\mathbb F_2$. At a dyadic place of degree $f$ the two local dimensions sum to $2+f$. Indeed the two isogenies compose to doubling. The sum of the dimensions of their cokernels is the dimension of the cokernel of doubling plus $2-\dim E[2]$ over the field in question. The Mordell–Weil theorem gives the global formula and the open formal subgroup gives the local one.

For the first curve only primes dividing $C$ can have odd valuation in the image. At any other place a negative abscissa valuation makes $X^3$ the unique term of lowest valuation, while a positive one makes $CX$ that term. Both force even valuation. For the dual use $D$ instead. The [PARI/GP certificate](../code/genus_two_mixed.gp) proves that $K$ has signature $(1,4)$ and class number one, with certified units. Thus on each side we use the sign, four fundamental units and generators of the indicated prime ideals.

## 3. Local restrictions

At the real place $B,C,D>0$, so on $E'$ negative abscissas are impossible. At odd places in the support of $CD$ the following table gives the valuations in the order $(B,C,D)$.

| Rational prime | Number of places | Valuations | Image forced trivial |
|---|---|---|---|
| 5 | 2 | $(0,0,2)$ | $\alpha$ |
| 5 | 2 | $(1,2,2)$ | $\alpha$ |
| 23 or 83 | 5 in total | $(0,1,0)$ | $\alpha'$ |

At all four places over 5 in the table $C$ is square locally. For the first row, a unit abscissa gives a square class by
```math
4Y^2=X\big((2X+B)^2-D\big)
```
unless $2X+B$ vanishes modulo the prime. In that case $X$ reduces to $-B/2$, verified to be a square unit. For nonunit abscissas, either $X^2$ or $C$ dominates the quadratic factor and the dominant term is square.

In the second row the same dominance argument applies unless $X$ has valuation one. In that case the quadratic factor divided by 25 is a unit because its reduction as a quadratic in $X/5$ has nonsquare discriminant $D/25$. This gives odd valuation on the right side of the curve equation, impossible.

For the last row use $Y^2=X((X-B)^2-4C)$ on $E'$. The bracket is a square unless $X$ reduces to $B$. In that event $X$ is a unit and the bracket has valuation one, again impossible. The exceptional image $D$ is square here since $D\equiv B^2$ at the prime.

At 2 there are two unramified completions. The certificate gives explicit local abscissas on each side. It tests the ordinates for local solubility and computes the following ranks, including the images of $(0,0)$.

| $k$ | Local degree | $\dim\alpha$ | $\dim\alpha'$ |
|---|---|---|---|
| $-2$ | 3 | 2 | 3 |
| $-2$ | 6 | 1 | 7 |
| $1/2$ | 3 | 2 | 3 |
| $1/2$ | 6 | 2 | 6 |

Each row attains the local dimension sum, so the columns span both local images. For example, in degree six for $k=-2$ the first side needs just the abscissa $-8a+10a^2+16u+16au-14a^2u$. The other side uses $D$ and six abscissas listed in the certificate.

## 4. Binary linear algebra

At each place record valuation parity and the unit class in the residue multiplicative group modulo squares, using modulus 8 at 2 and the prime ideal at odd places. This detects square classes by Hensel's lemma. At a dyadic place multiply the global columns by a basis of the left nullspace of the local columns. Stack these blocks with the trivial-image and real-sign conditions above.

| $k$ | Ambient dimensions | Constraint ranks | Remaining dimensions at most | Rank bound |
|---|---|---|---|---|
| $-2$ | $(14,11)$ | $(11,6)$ | $(3,5)$ | 6 |
| $1/2$ | $(13,11)$ | $(9,6)$ | $(4,5)$ | 7 |

Reproduce the calculation with the following command from the repository root.

~~~sh
gp -fq -s 128M code/genus_two_mixed.gp
~~~

The ranks lie below the field degree, as required for the usual elliptic Chabauty strategy. A proof of uniqueness in these classes would still need control of the local Mordell–Weil images or another argument.
