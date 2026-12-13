# No curve of degree at most ten through a distinct square

**12 December 2026 · Proposed proof with a finite check, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [Integer verifier](../code/check_short_curves.py)

**Theorem.** Let $X\subset\mathbf P^8$ be the projective surface of the nine **roots**. If a geometrically integral curve on $X$ defined over $\mathbf Q$ contains a rational point with nine distinct nonzero squared entries, its degree is at least 12.

The point may be singular on the curve. The argument works directly with the center hyperplane and does not use the classification of curves of genus at most one. It restricts the curves that would have to be investigated if we found an equation through every rational point.

## 1. The poles of the four phases

Take the smooth projective normalization $C$ and write $\delta$ for the degree of the original curve. Use center root $e$ and opposite roots $x_j,y_j$, where $j$ indexes the four offsets. Over $K=\mathbf Q(i)$ set

$$
z_j=\frac{x_j+y_j+i(x_j-y_j)}{2e},\qquad U_j=z_j^2,\qquad f_j=\frac{U_j-U_j^{-1}}{2i}.
$$

Thus $x_j^2+y_j^2=2e^2$, and the four $f_j$ are the normalized offsets

$$
(a,b,c,d)=(a,b,a+b,a-b).
$$

At real points the $z_j$ have modulus one. Conjugating coefficients sends $z_j$ to its inverse as a rational function. No two $f_j$ are equal up to sign, and none is identically zero. For $\delta\le10$ none is constant either. A constant would put the image under squaring on a [line through the given point](lines-through-solutions.md). Each component over such a line has covering degree at least 64, hence root degree at least 32 since squaring uses quadrics.

The zeros of $e$ on the normalization, counted with multiplicity, have total degree $\delta$. Consider one such zero of order $k$ and its four orders

$$
n_j=\mathrm{ord}(z_j),\qquad |n_j|\le k.
$$

The bound follows from the formula and its inverse. Call a column **active** there if $|n_j|=k$. At least three are active. Indeed, after trivializing the root coordinates locally, a smaller order in absolute value requires both roots in that pair to vanish. Two such pairs would force every coordinate to vanish, since any two offsets determine all four. The $z_j$ have no other zeros or poles.

An orbit of $s$ points under Galois over $K$ has the same order row at all its points. Its complex conjugate has the opposite row, so the two orbits are disjoint. Use one representative row $n$ per such pair and give the pair weight $sk$. Then

$$
\sum sk=\delta/2,\qquad
\deg(z^h)=\sum s\left|n\cdot h\right|,\qquad z^h=\prod_j z_j^{h_j}.
$$

The degree in the second formula is that of a map to the projective line, zero for a constant. In particular the four map degrees are $m_j=\sum s|n_j|$.

### An orbit of size one

At a $K$-rational zero the missing column must be a corner, $a$ or $b$. If the first corner entry is nonzero, normalize it to 1 in the plane of squared entries. The other corner ratio $t$ and $1+t,1-t$ are squares in $K$. We show $t=0$. The alternative case already has the first corner missing.

On $Y^2=X^3-X$, the rational points over $\mathbf Q$ are the four points killed by 2, by the [elementary elliptic descent](rank-three-characters.md#elliptic-certificates). Every $K$-point $P$ is killed by 4. Indeed $P+\bar P$ and $\iota(P-\bar P)$ are rational, using $\iota(X,Y)=(-X,iY)$. If $t\ne0,\pm1$, then $t,t-1,t+1$ are squares in $K$, so a point with abscissa $t$ is twice a $K$-point. Explicitly take square roots $r,u,v$ of these three numbers. The point with coordinates

$$
(t+ru+rv+uv,-(r+u)(r+v)(u+v))
$$

doubles to a point with abscissa $t$ by the tangent formula. This contradicts the preceding exponent bound. The choices $t=\pm1$ require a square root of 2 in $K$ and are also impossible.

## 2. Independence at a pole

The order columns measure multiplicative independence modulo constants. A product with zero divisor is constant on the projective curve.

**Claim.** At a place with precisely three active columns those three columns in the entire order matrix have rank three. In every case the whole matrix has rank at least three.

First suppose there are three active columns. Orient each of their $U_j$ to have a pole, using $U\mapsto-1/U$, which preserves the offset. Negating a phase changes the offset sign. We may thus take the three leading offset coefficients proportional to $(1,1,2)$ if an edge is missing, or $(1,1,1)$ if a corner is missing. Write $W_j$ for the resulting phases. Their leading coefficients have the same ratios as the oriented offsets.

If the active rank were at most two, the ratios of those phases would generate a group of rank at most one modulo constants. This follows by taking the kernel of the nonzero order at the place in question. Consequently the three phases are a common factor times constants of modulus one times powers of a single function $T$ which is a unit at this place. To see the assertion about constants, take a generator of the group of ratios modulo constants and represent it by a product of ratios. Evaluate at any point over the given rational square, where every phase has modulus one. If the rank of the ratios is zero, take all exponents zero.

Two equal exponents would give a constant phase ratio. It would be real by the leading terms and thus $\pm1$, repeating an absolute offset. For three different exponents the leading magnitudes, after common scaling, are three powers of the same positive number. They are all equal or all different. This excludes $(1,1,2)$.

When a corner is missing, number the phases so that twice the first oriented offset is the sum of the other two. Put $R=W_2/W_1$, $S=W_3/W_1$. Both tend to 1 and

$$
2-R-S=W_1^{-2}(2-R^{-1}-S^{-1}). \tag{1}
$$

Under the rank assumption, $R,S$ are distinct powers of $T/T_0$ where $T_0$ is the value at the place. The two parenthetical Laurent expressions on opposite sides of (1) have the same order of vanishing by inversion at 1. Neither is identically zero. But $W_1^{-2}$ vanishes. This proves the first assertion.

If all rows have four active columns and rank at most two, there are at most two independent sign rows after dividing by $k$. The phases would lie on a translate of a torus with these two directions. In rank one add any independent full sign row. Indeed every character perpendicular to both rows is constant, and these characters cut out exactly the image of the two monomials in the [two-variable lemma](two-factor-search.md#2-the-two-variable-lemma), by integer diagonalization. Take the translating constants to be the phases at the given rational square. The lemma makes this point isolated in the intersection with the offset equations, whereas the phase image is a nonconstant curve. This finishes the claim.

In particular there must be at least three pairs of orbits. This alone proves $\delta\ge6$.

## 3. Degrees forced by differences

At a row missing column $j$ put $v=2(k-|n_j|)$. The missing offset has pole order at most $2|n_j|$. Two active offsets with equal oriented leading terms differ by a nonzero constant multiple of the missing offset. Consequently the corresponding ratio of oriented phases differs from 1 to order at least $v$, by

$$
(W_i-W_i^{-1})-(W_l-W_l^{-1})=(W_i-W_l)(1+1/(W_iW_l)).
$$

Take the square roots of the oriented phases in the form $Z_i=\xi_i z_i^{\sigma_i}$, with $\xi_i$ a fourth root of unity and $\sigma_i=-n_i/k$ on the active labels. Then $Z_i/Z_l$ takes the value $1$ or $-1$ to order at least $v$. The same sign occurs at all $s$ conjugates over $K$, and also on the opposite orbit because complex conjugation inverts these functions. The independence just proved makes the ratio nonconstant. Thus

$$
\deg(Z_i/Z_l)\ge 2sv. \tag{2}
$$

Use (2) for all three pairs when a corner is missing, and for the two corners when an edge is missing.

For a missing corner there is a stronger test. In the order of (1), $R-1$ and $S-1$ vanish to order at least $v$. Since

$$
2-R^{-1}-S^{-1}=-(2-R-S)-(R-1)^2/R-(S-1)^2/S,
$$

equation (1) gives order at least $2v$ for $2-R-S$. Thus $RS-1$ also vanishes to order at least $2v$. Taking a square root as above yields

$$
\deg(Z_2 Z_3/Z_1^2)\ge 4sv. \tag{3}
$$

Here the first label is the active corner, followed by the two edges. All degrees in (2) and (3) are computed by the order formula of Section 1, since the units $\xi_i$ do not affect degrees.

## 4. The short list

The [integer verifier](../code/check_short_curves.py) uses partitions of $\delta/2$ with at least three parts. For each part it tries all factorizations $sk$ and all rows in $[-k,k]^4$ satisfying Section 1, taking the first active coordinate positive to identify opposite rows. It keeps all orderings for equal weights. The test requires nonconstant columns, the ranks of Section 2 and inequalities (2) and (3).

| Weights | Assignments left |
| --- | ---: |
| $1,1,1$ | 0 |
| $1,1,1,1$ or $1,1,2$ | 0 |
| $1,1,1,1,1$ or $1,1,3$ | 0 |
| $1,1,1,2$ | 192 |
| $1,2,2$ | 192 |

In the last two cases name the missing corner of the first row $a$ and the other $b$, allowing interchange in what follows. An edge is always a signed sum of the two corners.

## 5. The real circle

On a real oval of the normalization, each $z_j$ maps to the unit circle. Write $w_j$ for its signed winding number. Any specified target value has at least $|w_j|$ preimages on the oval, as is seen by lifting arguments to the real line.

If $m_b$ is odd, some real oval maps onto the entire circle by $z_b$. Indeed a regular unit target has an odd number of real preimages by conjugation, so some oval has odd winding number. At each of the four values $z_b$ with $b=\pm1$, we have

$$
|a|+|b|\le1.
$$

Hence $a=0$ to order at least two, since $1-|b|$ vanishes at least quadratically there. The zeros of $(z^2-z^{-2})/(2i)$ in $z$ are simple. Thus these are ramification points of $z_a$.

A degree-one map has no such points. A degree-two map to the circle has at most two ramification points on a single real oval. At a real ramification point the entire fiber has been used. The local map folds, so one side of its image value is missed on that oval by compactness. The image is therefore a proper closed arc and each such value is an endpoint. This rules out the **$1,1,1,2$** case, where the verifier gives $m_a\le2$ and $m_b=5$.

We will also need the inequalities

$$
2|w_b|\le m_a,\qquad 2|w_a|\le m_b,\qquad
\max(|w_c|,|w_d|)\le\min(m_a,m_b). \tag{4}
$$

The first follows from the same four targets and the $4m_a$ zeros of $a$, counted with multiplicities. Interchange the corners for the second. For the last, use

$$
4ia=(U_c+U_d)(1-1/(U_cU_d)),\qquad
4ib=(U_c-U_d)(1+1/(U_cU_d)).
$$

Interchanging the corners can change an edge sign, without affecting the bound. For either offset the two factors account for at least $2|w_c-w_d|+2|w_c+w_d|$ zeros on the oval, including both contributions at a simultaneous zero. This proves (4).

## 6. The weights 1, 2, 2

Here the verifier gives $k=1$ throughout, orbit sizes $1,2,2$, the last two rows full, and $m_a=4$, $m_b=5$. In each case it supplies an integer monomial $T=z^h$ with orders $1,0,0$ at the three listed orbits. The only other orders are their negatives. Thus $T$ has degree one and identifies the normalization with the projective line. Under this identification conjugation sends the parameter to $1/\overline T$, so the real oval is $|T|=1$.

We check how each two-point orbit is situated. For each of them choose a rational function $R_l(T)$ of degree two, $l=2,3$, with its zeros in the listed orbit and poles in the opposite orbit. Then, up to constants,

$$
z_j=T^{n_{1j}}R_2(T)^{n_{2j}} R_3(T)^{n_{3j}} .
$$

At $T=0$ the ratios of the three active oriented $Z_j$ are constant to first order by Section 3. The two logarithmic derivatives of these ratios are independent linear combinations of $R_2'/R_2,R_3'/R_3$. Indeed the three active columns have rank three, and after orientation their first coordinates agree. Both logarithmic derivatives of the $R_l$ vanish there. The argument at infinity uses the local coordinate $1/T$ and gives the same conclusion. A degree-two function ramified at zero and infinity is a Möbius transformation of $T^2$, by sending its two branch values to zero and infinity. Its two zeros lie on the same side of the unit circle. They cannot lie on the circle since their conjugates would then be poles at the same points.

By the argument principle, the signed winding vector must therefore have the form

$$
w=\epsilon_1 n_1+2\epsilon_2 n_2+2\epsilon_3 n_3,\qquad \epsilon_j\in\lbrace-1,1\rbrace .
$$

In 128 cases every choice fails (4). In the other 64 the order rows imply a constant relation

$$
U_j=\lambda U_a^{2r}U_b^s,\qquad r,s\in\lbrace-1,1\rbrace
$$

for one of the edges, whose offset is $u a+v b$ with $u,v$ signs. Since $m_b$ is odd, there is a point with $b=1$. There $U_b=i$, $U_j=vi$ and $U_a=\pm1$, forcing $\lambda=vs$. On a real arc with $a\ne0$, write $U_a=\exp(iA)$ and $U_b=\exp(iB)$. The offset relation becomes

$$
u\sin A=v(\sin(B+2rsA)-\sin B)=2vrs\sin A\cos(B+rsA).
$$

This makes $U_b U_a^{rs}$ constant on the arc and hence on the curve, impossible since $m_a\ne m_b$. This exhausts the list.

## Reproduction and scope

Run `python3 code/check_short_curves.py` with Python 3.10 or later. The checker uses 87,552 ordered patterns. It checks the finite implications in Sections 4–6 using integer determinants, absolute values and small exponent vectors. The pole, degree and real-circle arguments are mathematical parts of the proof. The theorem leaves curves of higher degree and makes no assertion that the set of rational points is empty.
