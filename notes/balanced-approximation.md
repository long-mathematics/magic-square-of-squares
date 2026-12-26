# Near balance and simultaneous real and local approximation

26 December 2026 · AI-generated working proof · Unrefereed

The [block restrictions](block-factors.md) use exact global equations. The following construction explains why controlling the size of the eight blocks plus congruences at fixed auxiliary primes is insufficient by itself.

Choose $0<B<A$, $A+B<1$ with $A,B,A+B,A-B$ distinct. Fix a finite set $S$ of rational primes and a real $K>0$. There are arbitrarily large squarefree $e$, each the product of eight distinct primes $p_s\equiv1\bmod 32$, and positive integer roots of **all nine** numbers

$$
 E=e^2,\qquad E\pm t_j\quad(1\le j\le4)
$$

with the following properties. Set $H=\log e$ and $\Delta=(t_3-t_1-t_2,t_4-t_1+t_2)$.

* The nine squares are distinct and primitive. Every $t_j$ is coprime to $e$. The projective Gaussian valuation rows are the eight different sign directions, giving rank four. The ratio of the largest block to the smallest is $1+O(\exp(-c H^{1/3}))$ for some $c>0$.
* The vector $t/E$ tends to $(A,B,A+B,A-B)$ with error $O(\exp(-c H^{1/3}))$. Both defects satisfy $0<\Delta_i/E\ll\exp(-c H^{1/3})$.
* For every $p\in S$ both defects vanish modulo a power of $p$ exceeding $H^K$. In fact the normalized offsets converge $p$-adically to a fixed local solution with all nine entries nonzero and distinct.

This is an approximation theorem. Neither addition equation is an equality in the constructed grids. It neither supplies a magic square nor proves that one cannot exist.

## Local phases

Enlarge $S$ to include 2. Let $V$ be the matrix of the eight rows $s=(1,\pm1,\pm1,\pm1)$, so $V^{\mathsf T}V=8I_4$. At $p\in S$ take $h=p^{20}$ and local offsets $d=(3h,h,4h,2h)$. The entries $1\pm d_j$ are distinct nonzero squares in $\mathbf Q_p$. Use the algebra $\mathbf Z_p[\mathrm i]$, allowing a split algebra. Take

$$
 U_j=\sqrt{1-d_j^2}+\mathrm i d_j,\qquad
 z_s^{32}=\prod_j U_j^{s_j}
$$

with roots near 1. These choices exist by Hensel lifting. The first radicands differ from 1 by multiples of $p^{40}$. In the second equation the error at 1 has order at least 20 and $2v_p(32)\le10$. Newton iteration gives $z_s\equiv1\bmod p^{15}$, also in the ramified dyadic algebra by the same valuation estimate. Each $z_s$ has norm one, since its norm is a 32nd root of unity sufficiently near 1. Put $\rho(z)=z/\bar z$. Then

$$
 \prod_s\rho(z_s)^{2s_j}= U_j.
$$

Indeed $\rho(z_s)=z_s^2$, and taking eighth powers proves the identity by the column orthogonality. The near-1 choices remove the eighth-root ambiguity, since $1+p^{15}\mathbf Z_p[\mathrm i]$ has no nontrivial 2-power torsion by successive squaring.

## Choosing actual primes

Let $X$ tend to infinity, $w=\exp(- (\log X)^{1/3})$ and $Y=(A,B,A+B+w,A-B+w)$. Put

$$
 \theta_j=\arcsin Y_j,\qquad
 \phi_s=\frac1{32}\sum_j s_j\theta_j .
$$

For each row choose a Gaussian prime $\pi_s$ in the open disc about $X\exp(\mathrm i\phi_s)$ of radius $Xw/10000$, congruent to the local $z_s$ modulo $p^{m_p}$ at all $p\in S$, where $m_p=\lceil (K+1)\log\log X/\log p\rceil$. The Chinese remainder class is invertible. Its modulus ideal has norm $O_S((\log X)^{2(K+1)|S|})$.

For existence use [Mitsui's prime number theorem as stated by Wataru Kai, Theorem 1.2.1](https://arxiv.org/pdf/2209.11816). For a convex open region of size $O(X)$ and an invertible class of ideal modulus of norm bounded by a fixed power of $\log X$, the log-norm weighted prime-element sum has a main term proportional to area divided by the ideal totient and error $O(X^2\exp(-c'\sqrt{\log X}))$ in the Gaussian field. Our main term is at least a positive constant times $X^2 w^2/(\log X)^{2(K+1)|S|}$ and dominates this error. Prime elements on the axes cost only $O(X\log X)$. Off the axes, each odd prime norm has at most eight associates and conjugates in total. Thus we may choose eight different rational prime norms even when discs overlap. The dyadic congruences give $p_s=\mathrm N(\pi_s)\equiv1\bmod32$ for large $X$.

## Verification

Put $e=\prod_s p_s$ and take $\alpha_j$ to be the product of $\pi_s$ for $s_j=1$ and $\bar\pi_s$ for $s_j=-1$, one choice per row. Write $\alpha_j^2=a_j+\mathrm i b_j$. Then $a_j^2+b_j^2=E$ and $t_j=2a_j b_j$ gives roots $a_j\pm b_j$. The phases satisfy

$$
 \frac{\alpha_j^4}{E}=\prod_s\rho(\pi_s)^{2s_j}.
$$

The argument of $\alpha_j$ is within $16w/10000$ of $\theta_j/4$ using the chosen arguments of the factors. For large $X$ the roots are positive, and they are $1\bmod4$ by the dyadic conditions. The normalized step error from $Y_j$ is at most $64w/10000$ by the sine Lipschitz bound. Each normalized defect is therefore between $w/2$ and $2w$. All four steps are positive and distinct for large $X$. The chosen split valuations of these phases are $2s_j$ at $\pi_s$, so all slots are ordinary there and the grid is primitive. The eight norms are $X^2(1+O(w))$ and $H=16\log X+O(w)$.

The same phase formula in the finite residue algebras gives $t_j/E\equiv d_j\bmod p^{m_p}$. This proves the asserted simultaneous divisibilities since $(\log X)^{K+1}>H^K$ eventually. The constrained auxiliary primes are fixed in advance. They do not include the eight growing center primes.

## A check with exact integers

[The example checker](../code/check_block_example.py) verifies a separate finite instance. It uses eight explicit Gaussian primes congruent to 1 modulo 480 with largest-to-smallest norm ratio below $1.0000024$. Each of the four opposite pairs is exact, both errors are divisible by 480 and their ratios to the central square lie strictly between $0.0000100$ and $0.0000106$. This example uses the zero-offset residue class at the auxiliary primes. The theorem above uses distinct local limiting entries. All prime claims in the checker use recursive Lucas certificates.

## The moving center primes

The construction does not approximate the congruences at the center itself. In fact for **each** nonzero defect at least five of the eight center primes must fail the following test, once $X$ is large. The test uses the individual prime block only as a modulus.

For a row $s$, write $\rho_r=\pi_r/\bar\pi_r$. For either $\lambda=(-1,-1,1,0)$ or $(-1,1,0,1)$ let $\Delta=\lambda\cdot t$. Then

$$
 p_s^4\mid\Delta\quad\Longleftrightarrow\quad
 \sum_j\lambda_j s_j\prod_{r\ne s}\rho_r^{-2s_jr_j}
 \equiv0\pmod{\pi_s^4}. \tag{1}
$$

Indeed $W_j=\prod_r\rho_r^{2r_j}$ has $\pi_s$-order $2s_j$. Multiply $2\mathrm i\Delta/E=\sum_j\lambda_j(W_j-W_j^{-1})$ by $\rho_s^2$. The left multiplier $2\mathrm i\rho_s^2/E$ is a local unit. On the right the positive-order terms vanish modulo $\pi_s^4$ and the other terms give the negative of the displayed sum.

The product of the fourth powers of any four of the comparable primes is $(1+O(w))E$. It exceeds either absolute defect for large $X$, proving the failure count. Conversely if the test passes for every block then $e^4\mid\Delta$, forcing $\Delta=0$ since $|\Delta|<3E$. Thus exact solutions would have to meet both tests at all eight growing primes. The lower bound on failures uses the known nonvanishing in the approximation construction. It supplies no proof of nonvanishing on arbitrary blocks.
