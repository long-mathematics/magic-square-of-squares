# Quartic characters and powers of two in the four opposite pairs

> **12 December 2026.** The [eight-progression argument](eight-progressions.md) now forces the quartic product in Section 1 to equal $+1$ in every case. It also gives a character test at every center prime.

**Research note · 8 December 2026.** The four pairs in a primitive magic square cannot choose their common divisors independently. We derive two restrictions. A quartic character test couples different odd primes in the center. A calculation modulo powers of two forces some of those primes into a corner pair. Together with the [second-difference bound](prime-bounds.md), the latter excludes infinite families of centers.

## Setup

Use the [signed Gaussian representation](gaussian-descent.md) with center $e^2$ and offsets $(a,b,a+b,a-b)$. For each signed offset $s$ put

$$
x_s^2=e^2+s,\qquad y_s^2=e^2-s,\qquad
g_s=\gcd(x_s,y_s),\qquad (A,B,C,D)=(g_a,g_b,g_{a+b},g_{a-b}).
$$

All roots are odd. Each $g_s$ divides $e$, and the center primes are $1\bmod4$. For $p\mid e$ we have $p\mid s$ exactly when $p\mid g_s$. Two vanishing offsets modulo $p$ would force $p\mid a,b$ and hence divide every root. Thus $A,B,C,D$ are pairwise coprime. Moreover **every prime of $CD$ is $1\bmod8$**. Indeed if $a\equiv\pm b\bmod p$, then $a$ and $2a$ are both nonzero squares modulo $p$, so 2 is a square.

The Gaussian integer

$$
z_s=(x_s+y_s)/2+i(x_s-y_s)/2
$$

has norm $e^2$ and $2is=z_s^2-\bar z_s^2$. Its coordinate gcd is $g_s$ because the roots are odd. The primitive factor $z_s/g_s$ is a unit times a Gaussian square. It and its conjugate have no common Gaussian prime, and their product is a square. This also follows from the factorization used in the [Schwarz project’s block-balance argument](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/main/research/prime-support/block-balance.md). The deductions below make no priority claim.

## 1. A quartic test relating different primes

For $p\mid e$ with $p\equiv1\bmod8$ let $L_p$ denote the Legendre symbol and $`Q_p(s)=s^{(p-1)/4}\bmod p\in\{1,-1\}`$ on nonzero squares. Fix $I^2=-1$ modulo $p$. For $p\nmid s$ we have

$$
\boxed{Q_p(s)=Q_p(2I)L_p(g_s).}
$$

In fact $s\equiv x_s^2$ and $2I=(1+I)^2$. Under reduction $i\mapsto I$ one of $z_s,\bar z_s$ vanishes because their product is $e^2$, but they cannot both vanish. Consequently $2Is$ is $\pm g_s^2$ times a nonzero fourth power. The sign disappears because $Q_p(-1)=1$. This also explains why the formula is independent of the choice of $I$. The same argument would lose a sign for $p\equiv5\bmod8$.

### A global reciprocity identity

If $p\mid C$, then $b\equiv-a$ and $a-b\equiv2a$, so

$$
L_p(A)=L_p(B),\qquad L_p(D)=Q_p(2)L_p(A).
$$

For $p\mid D$ interchange $C,D$. Multiplication with prime multiplicities and ordinary quadratic reciprocity give the Jacobi-symbol identity

$$
\boxed{\prod_{p\mid CD} Q_p(2)^{v_p(CD)}
=\left(\frac{A}{CD}\right)=\left(\frac{B}{CD}\right).}
$$

The factors $(D/C)(C/D)$ cancel since $C,D$ are coprime and $1\bmod4$. A denominator of 1 contributes 1. If $p\mid A$ and $p\equiv1\bmod8$, the other offsets are $b,b,-b$ modulo $p$, so $L_p(B)=L_p(C)=L_p(D)$. The analogous equality holds for $p\mid B$.

In particular, if **either** $A$ or $B$ has every prime $5\bmod8$ to even exponent, the product on the left must equal $+1$. For example, take that factor to be $A$. By reciprocity $(A/CD)=(CD/A)$. Each prime $1\bmod8$ in $A$ sees $C$ and $D$ with equal signs, and the remaining primes have even exponents. Thus a negative product requires distinct primes $5\bmod8$ in the two corner gcds, each to odd exponent.

### Center primes that divide none of the four gcds

For such a prime $p\equiv1\bmod8$ set $t=b/a\bmod p$. All of $t,1+t,1-t$ are nonzero squares. The three quartic signs equal

$$
(Q_p(t),Q_p(1+t),Q_p(1-t))=(L_p(AB),L_p(AC),L_p(AD)).
$$

The [exact enumeration](../code/check_quartic.py) gives the following small cases.

| $p$ | $Q_p(2)$ | Possible triples |
|---|---|---|
| 17 | $-1$ | None |
| 41, 97 | $-1$ | $(-,+,-)$ or $(-,-,+)$ |
| 89 | $+1$ | $(-,+,-)$ or $(-,-,+)$ |
| 73 | $+1$ | All four triples with product $-1$ |

For $p=41,89,97$ the condition forces $L_p(AB)=L_p(CD)=-1$. There must be **two different other center primes** that are quadratic nonresidues modulo $p$, one occurring to odd exponent in $AB$ and another in $CD$. For $p=73$ there must be at least one since $L_p(ABCD)=-1$.

For $p=17,41,97$, if every other center prime is a square modulo $p$, then $p$ must divide a **corner** gcd. The table rules out four unit offsets, and the edge equations above would require $Q_p(2)=1$. These tests apply for arbitrary exponents and arbitrary center size.

## 2. A forced corner and a bound on its common divisor

For each prime $q\mid e$, write $q=u_q^2+w_q^2$ with $w_q$ even and put $h(q)=v_2(w_q)$. The representation is unique up to signs once the even coordinate is specified. Write $k_q=v_q(e)$ where the subscript on the valuation denotes the prime. Use $\pi_q=u_q+i w_q$. The Gaussian factorization gives integers $|n_{q,s}|\le k_q$ such that

$$
\frac{z_s^2}{e^2}=\pm\prod_{q\mid e}U_q^{n_{q,s}},
\qquad U_q=\frac{\pi_q^4}{q^2},
\qquad v_q(g_s)=k_q-|n_{q,s}|.
$$

For every nonzero integer $n$,

```math
v_2(\mathop{\mathrm{Im}}\nolimits U_q^n)=h(q)+2+v_2(n).
```

Indeed $`\mathop{\mathrm{Im}}\nolimits U_q=4u_q w_q(u_q^2-w_q^2)/q^2`$ and its real part is odd in the 2-adic integers. An odd power preserves the valuation by the binomial expansion, and each squaring adds one by the double-angle identity. Conjugation handles negative exponents. Also $U_q\equiv1\bmod 2^{h(q)+2}$ componentwise since its real part differs from 1 by $-8u_q^2w_q^2/q^2$.

**Theorem.** Fix $p^k\parallel e$ with at least one other center prime. Define

$$
t=v_2(k),\qquad m=\min_{q\mid e,\ q\ne p}h(q)-h(p).
$$

If $m>t$, then $p$ divides exactly one corner gcd. Write $\ell$ for its exponent there and put

```math
d=\begin{cases}2^m & m\ge t+3,\\2^{t+1}&m=t+1\text{ or }t+2.\end{cases}
```

Then $\ell\ge k\bmod d$, where the remainder is between 1 and $d-1$. In particular,

```math
p^{k+4(k\bmod d)}<\sqrt8\,e.
```

**Proof.** Work modulo $2^H$ with $H=h(p)+m+2$. Other prime factors of the Gaussian product are 1 modulo this power. For each $p$-unit offset, $n_{p,s}=\pm k$, so $s$ is congruent to $\pm S$ with $`S=e^2\mathop{\mathrm{Im}}\nolimits U_p^k`$ of valuation $w=h(p)+t+2<H$.

Both corners cannot be units at $p$. Otherwise both $a\pm b$ would have valuation at least $w+1$, yet at least one must be a unit at $p$ and have valuation $w$. Interchange the corners if necessary so that $p\mid a$. Then $b,a+b,a-b$ all have valuation $w$, forcing $2^{w+1}\mid a$. If $H\ge w+3$, then $a$ belongs to the intersection of $`\{0,-2b\}`$ and $`\{0,2b\}`$ modulo $2^H$. Since $4b$ is nonzero there, $2^H\mid a$.

The power formula therefore forces $d\mid n_{p,a}$, allowing zero. Thus $|n_{p,a}|\le d\lfloor k/d\rfloor$, as claimed. Finally $v_p(a)\ge2\ell$ because $p^\ell$ divides both roots and $e$. Apply the [corner inequality](prime-bounds.md). $\square$

In particular a power-of-two exponent $k$ with $m>t$ forces $\ell=k$. The same holds for any $k<2^m$ if $m\ge t+3$. In either case $`p^{5k}<\sqrt8\,e`$.

## 3. A family excluded at every height

The lowest bit has a useful version without a unique minimizing prime. We have $h(q)=1$ exactly for $q\equiv5\bmod8$. Modulo 16 the normalized product above gives

$$
\frac{s}{8}\equiv\sum_{q\mid e,\ q\equiv5\ (8)} (k_q-v_q(g_s))\pmod2.
$$

The real parts are odd, the imaginary parts are multiples of 8 and $e^2$ is odd. If $e\equiv5\bmod8$, the sum of the $k_q$ in this display is odd. Since $C,D$ contain no such primes, $(a+b)/8$ and $(a-b)/8$ are odd. Exactly one of $a/8,b/8$ is even. Its pair gcd must therefore contain at least one prime $p\equiv5\bmod8$ to odd exponent.

Combined with the reciprocity identity, this gives an additional restriction when $e\equiv5\bmod8$. If the quartic product in §1 is negative, both corner gcds contain primes $5\bmod8$ to odd exponent. The counts of these primes in $A,B$ have opposite parity by the bit formula. Thus the two coprime gcds require at least **three distinct** such primes between them.

**Exclusion.** Suppose $e\equiv5\bmod8$ and every $p\equiv5\bmod8$ dividing $e$ satisfies $`p^{v_p(e)+4}\ge\sqrt8\,e`$. The preceding forced prime contradicts the corner inequality. This is an exclusion of center roots without any assumed bound on their size.

For instance take $e=p_1p_2p_3 M$ with the three primes distinct, $5\bmod8$, and all prime factors of $M$ congruent to $1\bmod8$. If $`\min(p_i)^5\ge\sqrt8\,e`$, the center is impossible. For fixed $M$ and the three primes in $[X,2X]$, it suffices that $X^2\ge8\sqrt8 M$. The [prime number theorem in arithmetic progressions](https://math.mit.edu/classes/18.785/2021fa/ProblemSet9.pdf#page=7) supplies such triples for all sufficiently large $X$.

One example is

$$
e=1000037\cdot1000117\cdot1000133\cdot17^4=83544972599287618800397.
$$

Each individual prime-power block $P$ passes $P^4<3e^2$, so that earlier size bound alone does not remove this example.

### How many candidates does this remove?

For every sufficiently large $Y$, the exclusion removes at least a constant times **$Y/(\log Y)^{3/4}$ distinct center roots** in $(Y/2,Y]$, each of which passes the individual block bound above. This is a lower bound on a subfamily, without a claim of positive density among all eligible centers.

Take squarefree $M\le Y^{0.01}$ supported on primes $1\bmod8$. Choose primes $p_1,p_2,p_3$ congruent to $5\bmod8$ with

```math
Y^{0.30}\lt p_1\le Y^{0.31},\qquad
Y^{0.32}\lt p_2\le Y^{0.33},\qquad
\frac{Y}{2Mp_1p_2}\lt p_3\le\frac{Y}{Mp_1p_2}.
```

Then $Y^{0.35}/2<p_3\le Y^{0.38}$. For sufficiently large $Y$ these three ranges are disjoint, so every product is counted once. All three fifth powers exceed $\sqrt8 Y$, while every prime block is at most $Y^{0.38}$. The prime number theorem in arithmetic progressions supplies $\gg Y/(Mp_1p_2\log Y)$ choices of $p_3$, uniformly since the interval’s upper endpoint tends to infinity uniformly. Each of the first two prime intervals contributes a reciprocal sum bounded below by a positive constant, by partial summation. This gives $\gg Y/(M\log Y)$ products for each $M$.

To sum over $M$, set $Z=Y^{0.01}$ and temporarily permit all squarefree products of primes $q\le Z$ congruent to $1\bmod8$. Their total weight $\sum_M 1/M=\prod_q(1+1/q)$ has order $(\log Z)^{1/4}$ by [Williams, Theorem 1](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf) and convergence of $\prod_q(1-1/q^2)$ to a positive number. Under this normalized weight the mean of $\log M$ is $\sum_q (\log q)/(q+1)\sim(\log Z)/4$ by partial summation. Thus at least half the weight has $M\le Z$ for large $Z$, by Markov’s inequality. This gives the stated bound.

## Reproduction and remaining gap

Run `python3 code/check_quartic.py` from the repository root. The script exhausts the displayed residue tables and tests 3,497 nontrivial Gaussian pairs, 10,060 quartic comparisons counting both embeddings, 13,142 dyadic power valuations and 1,409 allowed bit patterns. The synthetic tests concern individual pairs and congruences. They do not construct a magic square.

The inequalities can leave many small prime blocks unrestricted, and the character relations permit assignments in which several primes divide the same corner gcd. A proof of nonexistence still needs to rule out these configurations or descend from them.
