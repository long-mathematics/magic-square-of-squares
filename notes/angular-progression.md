# Three phases in arithmetic progression of their imaginary parts

**12 December 2026 · Proposed proof, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [Exact checks](../code/check_angular_progression.py)

Write $e^2=E$ and use **normalized** offsets $a,b,c=a+b,d=a-b$. For each label $j$, let the two signed roots $x_j,y_j$ of $E(1+j),E(1-j)$ be 1 modulo 4. Define

$$
z_j=\frac{x_j+y_j+i(x_j-y_j)}{2e},\qquad U_j=z_j^2=R_j+ij.
$$

Here $ij$ denotes $i$ times the offset. The $z_j,U_j$ have absolute value one. In a primitive square all roots are odd, all primes of $e$ are 1 modulo 4, and $8$ divides each offset in $\mathbf Z_2$. We have $R_j\equiv1\bmod32$. Put $g_j=\gcd(x_j,y_j)$. The reduced common denominator of the coordinates of $z_j$ is $e/g_j$. See the [Gaussian encoding](gaussian-descent.md#2-the-gaussian-encoding).

## 1. A second difference at every height

Let $A,C,D$ be the angles of $U_a,U_c,U_d$. Since $\sin C+\sin D=2\sin A$,

$$
\tan\frac{A+C}{2}+\tan\frac{A+D}{2}=2\tan\frac{C+D}{2}.
$$

Indeed the three tangents are $(R_a-R_c)/b$, $(R_d-R_a)/b$ and $(R_d-R_c)/(2b)$. The sine and cosine of each half sum are rational, using the $z_j$, so $1+t^2$ is a rational square for each tangent $t$. There is a second progression with $a,b$ exchanged and $d$ negated.

For the multiplicative form put

$$
X=U_c/U_a,\qquad Y=U_d/U_a.
$$

The imaginary-part equation says $U_a(X+Y-2)$ is real. Equating this expression to its conjugate gives

$$
XY-1=(X-1)(Y-1)\frac{U_c U_d-1}{U_c U_d+1}. \tag{1}
$$

All factors are nonzero by distinctness. For a Gaussian number at 2 write $v_2$ for the minimum of the two coordinate valuations. The following are exact equalities.

$$
v_2(X-1)=v_2(Y-1)=v_2(b),\qquad
v_2(XY-1)=v_2(a)+2v_2(b). \tag{2}
$$

For the first, the real difference $R_c-R_a=-(c-a)(c+a)/(R_c+R_a)$ has strictly higher order than $c-a=b$, and likewise for $d$. Similarly $U_c-U_d^{-1}$ has order $v_2(2a)$ from its imaginary coordinate. The denominator on the right of (1) has order one. These orders add in (1) since after removing each power of 2 the indicated factors are units in $\mathbf Z_2[i]$.

A related identity gives

$$
v_2\left(\frac{U_c}{U_a U_b}-1\right)=v_2(a)+v_2(b)+v_2(c)-1.
$$

Indeed put $x=U_a$, $y=U_b$, $z=U_c$. The equality of imaginary parts yields

$$
(z-xy)(zxy+1)=-z(x-1)(y-1)(xy-1).
$$

Use $2ic=(xy-1)(x+y)/(xy)$, with $x+y$ and $zxy+1$ both twice a unit. These identities require no restriction on rank.

## 2. A family of relations

Suppose now that there are coprime signed integers $\alpha,\beta$ such that

$$
X^\alpha Y^\beta=1. \tag{3}
$$

In terms of [valuation relations](rank-three-characters.md#from-prime-valuations-to-angles), the coefficients in the order $a,b,c,d$ are $(-\alpha-\beta,0,\alpha,\beta)$ with the displayed signs. None of $\alpha,\beta,\alpha+\beta$ can vanish since two phases would coincide. Set

$$
\delta=\beta-\alpha,\qquad l=(\alpha+\beta)/2,\qquad g=g_b .
$$

**Theorem.** Under (3) all the following conditions are necessary.

* Both coefficients and $l$ are odd. In fact $v_2(\delta)=v_2(a)+v_2(b)\ge6$.
* Every prime $r\mid g$ satisfies $v_r(\delta)=v_r(Eb)\ge2v_r(g)$. Hence $64g^2\mid\delta$.
* Every prime divisor $N$ of $\alpha\beta l$ is $1$ or $-1$ modulo 8. There is also the character test (6) below.
* If $\alpha\beta>0$, then $|l|\ge97$. Every prime of $e$ where the three Gaussian indices for $a,c,d$ are not all equal has exponent divisible by $|l|$.
* If $\alpha\beta<0$, then $\max(|\alpha|,|\beta|)\ge113$. Every such prime has exponent divisible by this maximum.

There are at least two primes of the indicated kind. Thus these restrictions are independent of a search range for $e$. They concern a specific shape of the relation. They do not exclude general rank three or rank four.

## 3. One common parameter

Choose integers $m,n$ with $m\beta-n\alpha=1$. Then $q=X^mY^n$ satisfies

$$
X=q^\beta,\qquad Y=q^{-\alpha}.
$$

It has infinite order. Indeed it is congruent to 1 modulo 8 and nontrivial in $\mathbf Q(i)$. It is the square of a rational circle point $w$ whose real coordinate is odd at 2 and imaginary coordinate divisible by 4, using the $z_j$. Let $D_0$ be its reduced positive denominator.

At 2 the order of $q^k-1$ is $v_2(q-1)+v_2(k)$ for $k\ne0$, by factoring an odd power and then doubling. The coordinate of least valuation in $q-1$ is imaginary. Thus (2) forces both coefficients odd and gives the asserted valuation of $\delta$. In particular $\delta\ne0$.

At a prime $r\mid e$, write $k=v_r(e)$ and $n_j$ for half the valuation of $U_j$ at a chosen Gaussian prime above $r$. Then $|n_j|=k-v_r(g_j)$, with at least three absolute values equal to $k$. Write $t$ for the valuation of $w$ there, so $|t|=v_r(D_0)$. We have

$$
n_c=n_a+\beta t,\qquad n_d=n_a-\alpha t.
$$

All prime factors of $D_0$ divide $e$. If $t\ne0$ the three displayed indices for $a,c,d$ are distinct, with minimum $-k$ and maximum $k$. Consequently

$$
2k=\max(|\alpha|,|\beta|,|\alpha+\beta|)\cdot|t|. \tag{4}
$$

For equal signs $a$ is the middle index, so $g_a=D_0^{\min(|\alpha|,|\beta|)}$. For opposite signs $a$ is extreme, $g_a=1$ and $D_0$ is a square since the maximum in (4) is odd. These statements use that at $t=0$ all three indices agree at an extreme. They give the exponent divisibilities in the theorem.

There must be at least two primes dividing $D_0$. Otherwise all primes outside $D_0$ have one aligned triple, and the single prime in $D_0$ has an exceptional index with the other three aligned after choosing their signs. This contradicts the [two-group obstruction](rank-three-one-direction.md#1-two-groups-with-aligned-triples). If there is no outside prime either, the valuation matrix has rank one, [also impossible](valuation-rank.md).

### The exact valuation at a prime of the omitted pair

Let $r\mid g$. Then the three indices for $a,c,d$ are extreme. Thus $t=0$ and they agree. Choose the Gaussian place where the phases have poles. In

$$
2i(c-a)=(U_c-U_a)(1+1/(U_c U_a))
$$

the last factor is a unit. The analogous formula holds for $d-a$. Division by $U_a$ shows that $X-1,Y-1$ both have order $u=v_r(Eb)>0$. In particular $q\equiv1\bmod r$ at this place. For the odd split prime $r$ we have $v_r(q^j-1)=v_r(q-1)+v_r(j)$ there by binomial expansion. Coprimality forces $v_r(q-1)=u$. The last quotient in (1) is a unit, so $XY-1=q^\delta-1$ has order $2u$. This proves $v_r(\delta)=u$. The divisibility $r^{2v_r(g)}\mid Eb$ follows by subtracting the squares in pair $b$.

## 4. Odd divisors of the three indices

Write $w=(x+iy)/D_0$, with $x$ odd, $4\mid y$ and $\gcd(x,y)=1$. For any positive odd $N$ dividing $\alpha$, $\beta$ or $l$ form the integer

$$
S_N=\mathrm{Im}((x+iy)^N)/y.
$$

It is nonzero because $w$ has infinite order. It is prime to $D_0$ by coprimality of the two conjugate Gaussian factors at odd primes. The binomial expansion gives

$$
S_N\equiv N D_0^{N-1}\pmod {16}
$$

since $x^2\equiv D_0^2\bmod16$. The same formula holds modulo any odd prime dividing $y$.

Take any prime $p\mid S_N$. Then $q^N=1$ in the norm-one group over $\mathbf F_p$. In the split case the ring is $\mathbf F_p\times\mathbf F_p$ with conjugation interchanging coordinates. In the inert case use $\mathbf F_{p^2}$. In both cases the group is cyclic of order $p-\chi_p(-1)$, where $\chi_p$ denotes the Legendre symbol.

Put $F=X+Y-2$. The relation $U_a^2=\bar F/F$ holds over $\mathbf Q(i)$ since $F\ne0$ by the strict triangle inequality for distinct phases. We claim that all the phases are units at $p$ and that

$$
U_a^2\equiv-q^j,\qquad b\equiv0\pmod p \tag{5}
$$

for some integer $j$.

* If $q\ne1$ in the residue group, either $X=1$, $Y=1$ or $X=Y$. These alternatives use $N\mid\beta$, $N\mid\alpha$ or $N\mid l$, respectively. They cannot give $X=Y=1$ by coprimality. Thus $F$ is a unit, a nonzero multiple by 1 or 2 of a difference $q^k-1$. Its conjugate divided by it is $-q^{-k}$. In each case at least two of the three phases coincide and the imaginary-part progression forces $b=0$ modulo $p$.
* If $q=1$ after reduction, then $p\mid y$, hence $p\mid N$ by the binomial formula. Since $\delta$ is prime to the odd part of $\alpha\beta l$, the Laurent polynomial $(q^\beta+q^{-\alpha}-2)/(q-1)$ has nonzero value $\delta$ at 1 modulo $p$. Cancel the factor $q-1$ in the ratio with its conjugate to get $U_a^2\equiv-1$. Both $X,Y$ reduce to 1.

In either computation $U_a,U_c,U_d$ are units by the equations for their squares or ratios. Thus $p\nmid e$ by the extremal-index property of Section 3, and the reduction of every phase and offset is legitimate.

As $q$ has odd order here and $U_a^2=z_a^4$, (5) shows that $-1$ is a fourth power in the group. The group therefore has order divisible by 8. Thus $p\equiv\pm1\bmod8$. This holds for every prime factor of $S_N$. The congruence modulo 16 now gives $N\equiv\pm1\bmod8$.

## 5. A character test modulo sixteen

Write $\chi_2(t)=(-1)^{(t^2-1)/8}$ for odd $t$, and put

$$
\tau(t)=(-1)^{(t^2-1)/16}\qquad(t\equiv\pm1\bmod8).
$$

On its domain $\tau$ is multiplicative and is positive exactly at $\pm1\bmod16$. For each $N$ as in Section 4 we obtain the necessary Jacobi-symbol identity

$$
\boxed{\left(\frac{N}{g}\right)=\tau(N)\chi_2(D_0)^{(N-1)/2}.} \tag{6}
$$

The symbol with denominator one is one. For instance if $g=1$ and $D_0\equiv1\bmod8$, every prime factor of $\alpha\beta l$ must be $1$ or $-1$ modulo 16.

To prove (6), at $p\mid S_N$ consider a rational circle point with odd real numerator, even imaginary numerator and reduced denominator $H$ prime to $p$. Its quadratic character in the norm-one group is $\chi_p(H)$. Indeed up to sign it can be written $\pi/\bar\pi$ with $\pi=u+iv$, $H=u^2+v^2$ by the primitive Pythagorean parametrization. In the split case take the character in one coordinate. In the inert case raise $\pi^{1-p}$ to $(p+1)/2$ and use the norm $\pi^{p+1}$. The overall sign has character one.

The order of $z_a$ has 2-part exactly 8 by (5). Thus its character is $\tau(p)$, according as the group order is or is not divisible by 16. The order of $z_b$ divides 4, so its character is one. Also $w^2=q$ has odd order here, so the character of $w$ is one. Consequently

$$
\chi_p(e/g_a)=\tau(p),\qquad \chi_p(e/g)=1,\qquad \chi_p(D_0)=1.
$$

Section 3 gives $\chi_p(g_a)=1$. Hence $\chi_p(g)=\tau(p)$. Multiplying with multiplicities and using quadratic reciprocity, since all primes of $g$ are 1 modulo 4, gives

$$
\tau(S_N)=\left(\frac{|S_N|}{g}\right)=\left(\frac{N}{g}\right).
$$

The last equality uses $q=1\bmod r$ for every $r\mid g$, whence $r\mid y$, and the binomial congruence of Section 4. Finally $\tau(S_N)=\tau(N)\chi_2(D_0)^{(N-1)/2}$ by the same congruence modulo 16. This proves (6).

## 6. Size of the indices and reproduction

Interchange $\alpha,\beta$ and reverse both signs if necessary so that $\beta>|\alpha|$. For positive $\alpha$ take $l\le200$ and for negative $\alpha$ take $\beta\le200$. In these ranges $0<\delta<400$, so $64g^2\mid\delta$ forces $g=1$. For negative $\alpha$ we already know $\chi_2(D_0)=1$. The [verifier](../code/check_angular_progression.py) gives the first pairs passing the stated arithmetic conditions.

| Sign of $\alpha$ | $\chi_2(D_0)$ | First pair $(\alpha,\beta)$ | Index |
| --- | --- | --- | --- |
| Positive | Either | $(1,193)$ | $l=97$ |
| Negative | Positive | $(-79,113)$ | $\beta=113$ |

These are possibilities in the coefficient test only. No solutions are known. For positive $\alpha$ the bound requires at least two distinct primes raised to powers of at least 97 in $e$. For negative $\alpha$ it requires at least two raised to powers of at least 113.

```sh
python3 code/check_angular_progression.py
```

The script also tests the character calculations on 10,888 finite-field circle elements, the integer congruences for 6,300 choices of a Pythagorean point and an odd index, and the local valuation identities on 3,968 examples at 2. The general restrictions follow from the proof.
