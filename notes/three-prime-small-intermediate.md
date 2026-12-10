# A lower bound for the intermediate index with three prime groups

Suppose a primitive magic square of nine distinct positive squares has center root $e=P^kQR$, where $P=p^a,Q=q^b,R=r^c$ are powers of three distinct primes. In the Gaussian valuation matrix divide the corresponding rows by $a,b,c$. Assume the last two rows have entries in $`\{0,\pm1\}`$ and the first has three entries of magnitude $k$ and one of magnitude $m$, with $0<m<k$. Then
```math
\boxed{m/k>1/3.}
```
There are additional restrictions below $1/2$. Orient the first row negatively and order the columns as the corners $A,B$ followed by the edges $A+B,A-B$. Up to the usual symmetries the first row must be $(-k,-k,-k,-m)$ when $m/k<1/2$. Only the following last two rows can occur.

| Range | $Q$-row | $R$-row |
|---|---|---|
| $1/3<m/k<1/2$ | $(-1,1,-1,0)$ | $(-1,1,1,-1)$ |
| $5/11<m/k<1/2$ | $(-1,0,1,-1)$ | $(-1,1,-1,1)$ |
| $5/11<m/k<1/2$ | $(-1,0,1,1)$ | $(-1,1,-1,1)$ |

The listed patterns satisfy a relaxation of necessary inequalities. Their existence as magic squares is open in this calculation.

## Uniform reduction

The [Gaussian row classification](../audits/schwarz-p2qr.md) enumerates 134 patterns. Its counting uses the position of the intermediate entry, its strictly positive magnitude and its strict separation from the extremes, so the same list applies for every $0<m<k$. A coherent triple in its preliminary filter would give a common-factor lower bound of at least $P^{2m}>3$. Fourteen patterns have both other rows full. For all fourteen the [single nonfull direction theorem](rank-three-one-direction.md) requires $m/k>2/3$.

For the other 120 use the unsigned inequalities in [the weighted three-prime proof, Section 1](p3qr.md#1-weights-and-the-first-inequalities). Each upper bound in variables $P,Q,R$ has the form
```math
P^{Ak+Bm}Q^uR^v\lt C,\qquad A,B,u,v\in\mathbb Z.
```
Indeed each distinguished-row index after orientation is $\pm k$ or $\pm m$. Their ordering is fixed for $0<m<k$. The common-factor exponent $2\max(\min j,-\max j)$ and pair difference $2|j_l-j_r|$ are consequently linear. The other distinguished exponents are constant multiples of $k$ or $k-m$. Inspection of the displayed bounds gives $|B|\le8$.

The floor $5$, $17$ or $73$ on each underlying prime applies also to its prime-power base. For the skew pair comparison use the floor $73$ if $4\mid 2|j_l-j_r|$ holds for all $k,m$ and $17$ otherwise. A pair in the first row consisting of one extreme and one exception has difference $k\pm m$, so its uniform floor uses only evenness of $2(k\pm m)$. All other pair levels are independent of parity or are multiples of $4k$. These are precisely the floors returned by evaluating at $k=64,m=1$. At those indices the exponent $64A+B$ determines $A$ and $B$ uniquely since $|B|\le8$. This lets the [checker](../code/check_small_intermediate.py) reuse the existing inequality generator directly. The prime-power transfer is proved in [Section 4 of the weighted proof](p3qr.md#4-three-prime-powers-with-scaled-rows). In particular it uses that a divisor base is a power of one prime.

On $0<m/k\le u_0$, set $X=P^k$. Each inequality implies the weaker bound
```math
X^{\min(A,A+Bu_0)}Q^uR^v\lt C.
```
If $P\ge f$ then $X\ge f^{\lceil1/u_0\rceil}$. The checker clears denominators and applies integer Fourier–Motzkin elimination to the logarithms, comparing rational right-hand sides exactly. At $u_0=5/11$ there is only one surviving pattern, the first in the table. Three of its inequalities are
```math
P^{4(k-m)}<2Q^2R^2,\qquad R^2<2P^{2m}Q^2,\qquad Q^4<2P^{2k}.
```
Substitution gives $P^{2(k-3m)}<8$. Since $P\ge5$, this requires $k\le3m$. If $k=3m$, replacing $P$ by $P^m$ gives exactly the [scaled $`P^3QR`$ case](p3qr.md#4-three-prime-powers-with-scaled-rows) with intermediate index one. That case was excluded, proving the strict lower bound.

For $0<2m<k$, instead introduce $X=P^{k-2m}$ and $Y=P^m$. The upper bounds become $X^A Y^{2A+B}Q^uR^v<C$. Write $P\ge f$. The integral exponents give $X,Y\ge f$. Allowing the four positive variables to vary independently gives a necessary system. Eliminating the four logarithms leaves exactly the three matrices in the table. No claim about the ratio $1/2$ is needed here.

Run `python3 code/check_small_intermediate.py` to verify both reductions and the three displayed inequalities.
