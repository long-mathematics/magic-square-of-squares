# At least three independent Gaussian valuation rows are necessary

**Research note · 8 December 2026.** This is an extension of two arguments in the Schwarz project, [composite block balance](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/d35c18fd28ed6606e3d0c26c833c2fc2f8c73491/research/prime-support/composite-blocks.md) and the [coupled edge equations in §10](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/220c912a01186b406128abb6b6e74fc4d9cc4f2f/research/prime-support/two-block-exponent-one.md). We give details of how the argument works for composite groups of primes, including a short way to eliminate both corner cases. No priority claim is intended.

For the four [Gaussian representatives](gaussian-descent.md) of a primitive square write

$$
z_j/e=\eta_j\prod_{p\mid e}(\pi_p/\bar\pi_p)^{n_{pj}},
\qquad \eta_j\in\mu_4,\qquad \pi_p\bar\pi_p=p.
$$

**Proposition.** The integer matrix $(n_{pj})$ has rank at least three over $\mathbb Q$. This restricts the possible directions of the rows even with arbitrarily many primes in $e$.

## 1. Why low rank would give two groups of primes

Every row has absolute maximum $k_p=v_p(e)$, attained in at least three of the four columns. Call a column with smaller absolute value exceptional in that row. No two columns can be equal up to sign, since the corresponding $z_j/e$ would differ by a Gaussian unit, possibly after conjugation, giving repeated absolute offsets. Nor can a column vanish.

One row direction is therefore impossible. If the rank is two, choose independent rows $v,w$ and divide each by its maximum absolute value. They must have different exceptional columns, one each. Otherwise at least three columns would be extreme in both rows, and two would agree up to sign on both, hence on the row space. On the two common extreme columns the relative signs must differ, for the same reason.

In any combination $\alpha v+\beta w$ with both coefficients nonzero, exactly one common extreme column attains $|\alpha|+|\beta|$. The other common column gives $||\alpha|-|\beta||$ and each remaining column has a strict loss. Hence this cannot be a row of the matrix. The prime powers partition into two nonempty groups with products $P,Q$, each group having a common normalized row up to sign. Write $P>Q$ after exchanging the groups. In particular each group has an exceptional label divisible as an offset by every prime in the group.

## 2. Aligned triples and the corner contradiction

Choose the side of each Gaussian prime so the row signs within each group agree. Put
$A=\prod_{p\mid P}\pi_p^{4k_p}$ and $B=\prod_{q\mid Q}\pi_q^{4k_q}$.
We have $|A|=P^2,\ |B|=Q^2$, and each product is coprime to its conjugate.

For the three nonexceptional labels of $P$, align the squared encodings as $A W_j$ by replacing any encoding $Z=z_j^2$ by $-\bar Z$ as needed, preserving its imaginary part. Then $W_j$ are Gaussian integers of absolute value $Q^2$. With $L$ the signed linear relation on that triple, $A L(W)$ is real. Coprimality implies

```math
L(W)=h\bar A,\qquad h\in\mathbb Z\setminus\{0\}.
```

Indeed $\bar A\mid L(W)$ and the quotient is real. Nonvanishing follows from the equal-length vector argument in [§3 of Gaussian descent](gaussian-descent.md#3-obstruction-to-deleting-a-common-layer). Thus $P^2\le4Q^2$, and symmetrically $Q^2\le4P^2$. In particular **either** quotient has absolute value at most 16.

Suppose a group's exception is a corner. Name that group $P$ for this paragraph, regardless of size, with exception $a$. Its three other signed offsets can be taken as $b-a,b,b+a$ by changing an encoding's sign where needed. The relation is now the second difference $\Delta W=W_-+W_+-2W_0=h\bar A$. Choose $p\mid P$ and abbreviate $\pi=\pi_p$. We have $p^2\mid a$ by the root gcd. Reducing
$`2i\mathop{\mathrm{Im}}\nolimits(A W_j)=A W_j-\bar A\bar W_j`$
modulo $\bar\pi^2$ shows that $W_\pm\equiv W_0\bmod\bar\pi^2$. These are units there. Expanding their inverses to first order gives

$$
\Delta(1/W)\equiv -\Delta W/W_0^2\equiv0\pmod{\bar\pi^4}.
$$

Since $\bar W_j=Q^4/W_j$, conjugation gives $\pi^4\mid\Delta W$. Hence $p^4\mid h$, contrary to $0<|h|\le16$. Both groups must have edge exceptions.

## 3. Coupling the edges for composite groups

Return to $P>Q$. Every prime in the groups is $1\bmod8$ because an edge exception makes $a$ and $2a$ nonzero squares modulo that prime, and the prime splits. Choose Gaussian primes with odd real coordinate. The imaginary coordinate is then divisible by four, and the fourth power is $1\bmod16$ componentwise. Every residual squared encoding of either group is $\pm1\bmod16$ since its prime factors come in fourth powers and rational even powers, up to a sign.

Negate $b$ if needed to make $a+b$ the $P$-exception. By conjugating the entire choice of primes of the second group if needed, the common corner encodings after alignment are $s_a AB,s_b A\bar B$ with signs $s_a,s_b$. The edges have encodings $B C_P,A C_Q$ where $|C_P|=P^2$, $|C_Q|=Q^2$. The two relations give

$$
C_Q-s_aB+s_b\bar B=h\bar A,\qquad
C_P-s_aA+s_b\bar A=k\bar B.
$$

In the second relation use $-s_b\bar A B$ for the corner $b$. Absorb $s_a$ into the two residuals and quotients. Writing $\epsilon=-s_a s_b$ gives

$$
C_Q=B+\epsilon\bar B+\delta\bar A,\qquad
C_P=A+\epsilon\bar A+\nu\bar B.
$$

Both quotients are nonzero, with $|\delta|P^2<3Q^2$ and $|\nu|Q^2<3P^2$. Equality in either triangle bound would identify absolute offsets. Both quotients are odd by reduction modulo two. Thus $|\delta|=1$ and $|\nu|<9$. Modulo 16 the second relation gives $\nu\equiv\pm1$ or $\pm3$, hence $`|\nu|\in\{1,3\}`$.

For completeness, let $u,v$ be the real coordinates of $A/P^2,B/Q^2$ when $\epsilon=1$, and the imaginary coordinates otherwise. Set $\lambda=P^2/Q^2,\ T=\lambda^2,\ D=v^2,\ \mu=\nu/\delta$. Both coordinates of $B$ are nonzero by coprimality with its conjugate. The two squared lengths read

$$
1=T+4D+4\epsilon\delta\lambda uv,\qquad
T=\nu^2+4Tu^2+4\epsilon\nu\lambda uv.
$$

Subtract $\mu$ times the first equation from the second, then use the square of the first cross term to eliminate $u^2$. This yields

$$
4(\mu-1)D(4D+T-\mu-2)=(T-1)^2.
$$

Since $T>1$ and $D>0$, the choices $1,-1,-3$ fail. For $\mu=3$ the discriminant in $T$ is $64D(3D-2)$. Thus $3v^2-2$ is a rational square. Parametrizing $v=(1-t^2)/(1+t^2)$ using the other rational coordinate gives $y^2=t^4-10t^2+1$ for a nonzero rational $t$.

This last impossibility is the elliptic descent in [Schwarz, §10, equations (39)–(40)](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/220c912a01186b406128abb6b6e74fc4d9cc4f2f/research/prime-support/two-block-exponent-one.md). To summarize the check, $X=(y+1)/t^2$ satisfies $(X^2-1)t^2=2(X-5)$. The point $((X-1)/2,t(X^2-1)/4)$ lies on $Y^2=x(x-2)(x+1)$. The usual 2-isogeny descent images have sizes four and one. The full first image is supplied by the rational 2-torsion. On the dual $Y^2=x(x^2+2x+9)$, negative classes are impossible and class 3 requires a primitive square $3r^4+2r^2s^2+3s^4$, impossible modulo nine. Thus the rank is zero. The curve has four points over both $\mathbb F_5$ and $\mathbb F_7$, so rational torsion consists only of the four known points. The resulting $X=1,-1,5$ are all impossible for $t\ne0$. This finishes the rank proof.

[The rank checker](../code/check_rank.py) samples the row argument on small integer rows, checks the elimination on a grid, and exhausts the modulo-nine and finite-field calculations. The row and elimination arguments above establish their general versions.

## What this leaves

A rational square would require rank three or four, regardless of center size. The [finite-depth witnesses](dyadic-reconstruction.md#4-even-a-fixed-separated-2-adic-point-survives-every-finite-depth) have rank four, so rank alone does not make those local tests decisive.
