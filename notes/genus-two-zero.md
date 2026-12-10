# The zero residue class on the genus-two curve

**Research note · 8 December 2026.** Write

$$
H(t)=t^3-t+1,\qquad G(t)=2t^3-3t^2-2t+4.
$$

**Theorem.** The only rational points of $w^2=H(t)G(t)$ with $t\in16\mathbb Z_2$ are $(0,\pm2)$.

The argument uses an elliptic curve over a cubic number field. Its rank is one. At a quadratic place above two, the logarithms of the global points and the variation in a rational parameter have distinct directions modulo two.

## 1. The lift

Let $K=\mathbb Q(\beta)$ with $G(\beta)=0$. This is the second field in [the squareclass calculation](genus-two-descent.md#2-the-global-upper-bound). Its two places above two are unramified of degrees one and two, with $v_2(\beta)=-1,1$ respectively. We normalize all dyadic valuations by $v_2(2)=1$.

For $P=(t,w)$ consider $[P-(0,2)]$. The normalized second component of descent is the squareclass of

$$
(1-t/\beta)\frac{G(t)}4\ \sim\ (1-t/\beta)H(t).
$$

Indeed the norm of $1-t/\beta$ is $G(t)/4$, and $H(t)G(t)$ is a square. If $t\in16\mathbb Z_2$, the expression on the right is $1\bmod8$ at both dyadic places. It is therefore a local square at both. By the injectivity on the global candidate space proved in the linked calculation, it is a square in $K$.

Put $d=-\beta$, $h=H(\beta)$ and $c=dh$. Then $P$ lifts to $W^2=d(t-\beta)H(t)$. Set $X=c/(t-\beta)$ and $Y=cW/(t-\beta)^2$. This gives

$$
E:\quad Y^2=B(X)=X^3+dH'(\beta)X^2+3\beta dcX+dc^2.
$$

The two lifts at $t=0$ give $\pm T$ where $T=(h,h)$.

## 2. A certified upper bound of one for the rank

Here are details of the [PARI/GP certificate](../code/genus_two_zero.gp). We use the standard odd-degree descent map with kernel $2E(K)$, as in [Stoll, §4, Lemmas 4.1, 4.3 and 4.4](https://doi.org/10.4064/aa98-3-4), with genus one. For $L=K(\eta)$, $B(\eta)=0$, the map sends a finite point to $X-\eta$ modulo squares. The absolute polynomial of $\eta$ has degree nine. In particular $E(K)[2]=0$. The field $L$ has signature $(1,4)$ and class number one, certified by `bnfcertify`.

At both dyadic places, $L/K$ is unramified of degree three. Since the norm of $X-\eta$ is $Y^2$, its valuation at either prime of $L$ is even. At odd places $B$ is integral. Its discriminant has valuation four at the degree-one place $\mathfrak p_5$ with $\beta\equiv3\bmod5$, valuation one at three places over 23, and zero elsewhere away from two.

For clarity, at any odd place with discriminant valuation at most one, the image has even valuations. If $X$ has negative valuation, $v(B(X))=3v(X)$ forces $v(X)$ even. If $X$ is integral and the reduction of $B$ is separable, only a simple root congruent to $X$ could contribute, and the norm forces its valuation even. A discriminant of valuation one yields a simple linear factor and a ramified quadratic factor with distinct residual roots from each other. Indeed the cubic cannot reduce to a cube of a linear polynomial, since translating that root to zero would make its discriminant divisible by the square of the prime. Hensel factorization then separates the simple root, and the quadratic discriminant has valuation one. At most one factor contributes and both residue degrees are one, proving the claim.

There are two primes of $L$ over $\mathfrak p_5$. Thus seven squareclasses suffice to span the global candidates before imposing the local conditions. They are $-1$, four fundamental units and generators of these two prime ideals.

At a finite place $v$ let $m_v$ be the number of irreducible factors of $B$ over $K_v$. The local image has dimension $m_v-1$, plus $[K_v:\mathbb Q_2]$ at a dyadic place. The checker verifies the following bases by testing that $B(X)$ is a local square and that the images of the listed abscissas are independent.

| Place of $K$ | Residue degrees in $L$ over $\mathbb Q$ | Local dimension | Abscissas $X$ |
|---|---|---:|---|
| Degree one over 2 | 3 | 1 | $-5/8$ |
| Degree two over 2 | 6 | 2 | $3\beta-7,\ \beta/2$ |
| $\mathfrak p_5$ | 1, 2 | 1 | $-100$ |

For each completion of $L$ we encode the valuation parity and the squareclass of the remaining unit. Unit residues modulo 8 suffice at these unramified dyadic places, and residues modulo the prime suffice at odd places, by Hensel's lemma. The program uses discrete logarithms of these finite unit groups modulo squares. If $A_v$ has the local basis columns and $M_v$ has the seven global columns, membership imposes $R_v M_v e=0$ on the exponent vector $e$, where the rows of $R_v$ span the left kernel of $A_v$. The stacked constraints have rank six over $\mathbb F_2$. Thus $\dim E(K)/2E(K)\le1$.

## 3. A logarithm over the quadratic completion

Work at the degree-two place above two and let $\mathcal O$ be its ring of integers. Write $\beta=2u$, so $4u^3-3u^2-u+1=0$ and $\bar u^2+\bar u+1=0$ in $\mathbb F_4$. In particular $\bar u\notin\mathbb F_2$.

The coefficients of $X^2,X,1$ in $B$ have valuations $1,3,3$ and $T$ reduces to $(1,1)$, a smooth point. Use the logarithm for $dX/(2Y)$ and formal parameter $z=-X/Y$. Doubling $T$ gives $v_2(z(2T))=1$ and $z(2T)/2\equiv1\bmod2$, checked by exact arithmetic. Since inversion sends $z$ to $-z$, the formal logarithm is odd. The invariant differential has integral power series and leading coefficient one. Thus for $z\in2\mathcal O$ the terms after $z$ in the logarithm lie in $8\mathcal O$, since their degrees are odd and at least three. In particular

$$
\log T=\tfrac12\log(2T)\equiv1\pmod2.
$$

The abelian logarithm on the full local group is obtained by multiplying into the formal group and dividing the logarithm by the same integer. This is possible because the local group is compact and the formal subgroup is open. Hence $T$ has infinite order. The rank bound proves that all logarithms of $E(K)$ lie on the line $\mathbb Q_2\log T$.

## 4. Variation along the rational parameter

For $t\in16\mathbb Z_2$ choose the lift $Q(t)$ with the sign giving $Q(0)=T$. Explicitly,

$$
X=\frac h{1-t/\beta},\qquad
Y=\frac{h\sqrt{(1-t/\beta)H(t)}}{(1-t/\beta)^2},
$$

where the square root is $1\bmod4$. At a rational point both signs give global points of $E(K)$ by Section 1. The variation of the logarithm is

$$
\log(Q(t)-T)=\int_0^t\frac{ds}{2\beta\sqrt{(1-s/\beta)H(s)}}.
$$

Here the integral denotes termwise integration. To justify the identity throughout the disc, use $t=16v$. The binomial series for the square root converges as a power series in $v$ on the closed unit disc, with $X-h$ divisible by 8 and $Y-h$ divisible by 4. The reciprocal chord slope $r=(X-h)/(Y+h)$ lies in $4\mathcal O$ and is analytic there. Writing $A_2=dH'(\beta)$ and $M=1-r^2(A_2+X+h)$, the addition formula gives

$$
z(Q(t)-T)=\frac{r M}{M-r^2h-r^3h}.
$$

Indeed the line through $-T$ and $Q(t)$ has slope $1/r$ and $X(Q(t)-T)=M/r^2$. The displayed denominator is a unit throughout the disc, including at zero. Thus the formal logarithm composes to a single convergent power series. Its derivative is the pullback of $dX/(2Y)$ by translation invariance, and its constant term is zero.

To bound the integral, put $A(s)=(1-s/\beta)H(s)-1$. Its constant term is zero and all coefficients have valuation at least $-1$. The coefficient of $s^n$ for $n\ge1$ in $(1+A(s))^{-1/2}$ has valuation at least $1-3n$. In fact the $`k`$ th binomial coefficient is $(-1)^k\binom{2k}{k}/4^k$, with even central binomial coefficient for $k\ge1$, and only $k\le n$ contribute. After integration and division by the leading term, each correction has valuation at least

$$
1-3n+4n-v_2(n+1)=1+n-v_2(n+1)\ge1.
$$

Consequently for nonzero $t$ in the disc,

$$
\log(Q(t)-T)\in\frac{t}{2\beta}(1+2\mathcal O).
$$

After scaling by $4/t\in\mathbb Q_2^\times$ the result is a unit reducing to $1/\bar u$, outside $\mathbb F_2$. Every unit on the line $\mathbb Q_2\log T$ reduces to 1. This contradicts globality and leaves only $t=0$.

Run `gp -fq code/genus_two_zero.gp` from the repository root to reproduce the field, rank and formal-parameter computations.
