# Quartic matching and a sieve at the center primes

26 December 2026 · AI-generated research note · Unrefereed

Consider four exact opposite pairs of positive squares $E\pm t_j$ around $E=e^2$, all nine squares distinct. Use the slot order $(u,v,+,-)$, with $0<t_v<t_u$ and positive offsets. Assume **ordinariness**, meaning $\gcd(e,\prod_j t_j)=1$. Use roots signed to be $1\bmod4$ as in [the axial factorization](block-factors.md). An even $e$ would force all offsets even, contrary to ordinariness. Every center prime splits since the two endpoint squares are nonzero negatives of one another modulo that prime. Write

$$
 W_j=(R_j+\mathrm i t_j)/E,\qquad
 R_j=x_jy_j,\quad x_j^2=E+t_j,\quad y_j^2=E-t_j,\qquad
 \rho(z)=z/\bar z.
$$

At a chosen $\pi_p$ above $p^k\parallel e$ put $s_{pj}=\operatorname{ord}_{\pi_p}(W_j)/(2k)$. Thus $s_{pj}=\pm1$ and $W_j=\prod_{p^k\parallel e}\rho(\pi_p)^{2ks_{pj}}$. Group the prime powers by the eight rows up to overall sign, giving block products $B_s$ (empty product 1). For either $\lambda=(-1,-1,1,0)$ or $(-1,1,0,1)$ the test at $p$ is

$$
 \sum_j\lambda_j s_{pj}\prod_{\substack{r^h\parallel e\\ r\ne p}}
 \rho(\pi_r)^{-2h s_{pj}s_{rj}}=0\pmod{\pi_p^{4k}}. \tag{1}
$$

By multiplying $2\mathrm i\lambda\cdot t/E=\sum_j\lambda_j(W_j-W_j^{-1})$ by $\rho(\pi_p)^{2k}$ this is equivalent to $p^{4k}\mid\lambda\cdot t$. The multiplier of the defect is a local unit. Passing both tests everywhere forces the two integer defects to vanish since $e^4>3E$. Conversely both exact relations imply all tests. We write $u=t_u,v=t_v$.

## 1. A quartic obstruction at every height

Suppose all center primes are $1\bmod8$. For a square unit modulo $p$ put $Q_p(z)=z^{(p-1)/4}\pmod p\in\{1,-1\}$, and use $Q_N(z)=\prod_{p^k\parallel N}Q_p(z)^k$ when defined.

**Theorem.** If (1) holds everywhere for both relations then the two products in each of the following pairs have equal $Q_{B_s}(2)$.

* Among rows with $s_+=s_-$, match rows by flipping $s_v$ alone.
* Among rows with $s_+=-s_-$, match rows by flipping $s_u$ alone.

In particular the rule still has content when every prime is $1\bmod16$. It applies to arbitrary block sizes and multiplicities. The [previous matching](block-factors.md) modulo 8 is automatic under the present hypothesis.

### Proof

Take $(a,b)=(u,v)$ or $(v,u)$, $c=a+b$, $d=a-b$ with $W_{-j}=W_j^{-1}$. Project to $(a,c,d)$ and orient the sign on $a$ positively. Write $N_0,N_1,N_2,N_3$ for the products in the classes $(++),(-+),(+-),(--)$ of the last two signs. Let $L$ be the product of the two gcds of the three roots in the outer progressions of step $b$ around $E\pm a$.

We use [equations (4)–(7) and the table in §4 of the axial proof](block-factors.md). In its notation, with $m=(1,2,2,4)$ and the signs $(\epsilon_i,\delta_i)$ just listed,

$$
 2R_a-\epsilon_i R_c-\delta_i R_d=\xi m_i L N_i^4 f_i^2,\qquad
 \prod_i f_i=b/L^2,\qquad \xi=\pm1 .
$$

Write $\chi_p$ for the quadratic character. For $p\mid N_i$, the three forms other than $i$, divided by their respective $m_j$, have the following classes modulo fourth powers.

| $i$ | 0th form | 1st | 2nd | 3rd |
|---|---:|---:|---:|---:|
| 0 | — | $1/2$ | $1/2$ | $1/2$ |
| 1 | $1$ | — | $1$ | $1/4$ |
| 2 | $1$ | $1$ | — | $1/4$ |
| 3 | $2$ | $1/2$ | $1/2$ | — |

Indeed flipping one sign from the aligned form gives a fourth power before division, and flipping both gives twice a fourth power. All entries are squares and $-1$ is a fourth power. In particular $L$ is a square modulo **each** $p\mid e$. Applying $Q_p$ to the table gives

$$
 \chi_p(f_j)=Q_p(L)\,Q_p(2)^{[i=0\ \mathrm{or}\ 3]}\qquad(0\le j\le3). \tag{2}
$$

For the omitted index use $\chi_p(\prod f_j)=\chi_p(b)=1$, since $E+b$ is a square and $p\nmid b$.

Set $D=N_1N_3$. Each prime $q\mid f_2$ is $\pm1\bmod8$. At such a prime the signs on $a,c$ agree in class 2, so $\chi_q(D)=1$ by (7) of the axial proof. Also $\chi_q(e)=1$ by $W_b=\pm1$ and (5) there. Quadratic reciprocity gives $(f_2/D)=(f_2/e)=1$ in Jacobi notation. Multiplication of (2) gives

$$
 Q_D(L)Q_{N_3}(2)=1,\qquad Q_e(L)Q_{N_0N_3}(2)=1. \tag{3}
$$

**Eliminating both outer gcd characters.** For $N=D$ take a Gaussian integer $\beta$ of norm $D$ with $\rho(\beta)^4=W_a/W_c$. For $N=e$ use $\beta$ of norm $e$ with $\rho(\beta)^2=W_b$. These follow by retaining just the primes with opposite signs in the first case and all primes in the second. At every $q\mid L$, the real numerators for $a,c$ vanish and $a=c\bmod q$, while $W_b=\pm1$. Hence $\rho(\beta)^4=1\bmod q$ in either case. Moreover $q\equiv\pm1\bmod16$ by the axial proof. For clarity, $2E$ is a square modulo $q$, so $q\equiv\pm1\bmod8$. The fourth powers $W_a/W_c=1$ and $W_aW_c=-1$ at $q$ have Gaussian parameters of norms $D,e/D$. Raising to $(q-\chi_q(-1))/8$ and using $\chi_q(e)=1$ gives the stronger restriction.

Rotate $\beta$ by a unit to be primary, preserving $\rho(\beta)^4$. For each Gaussian prime $\varpi$ the quartic symbol of a unit $z$ is the fourth root of unity reducing to $z^{(\mathrm N\varpi-1)/4}$ modulo $\varpi$. Use the Gaussian quartic symbol $[\,\cdot\,/\,\cdot\,]_4$ with denominator extended multiplicatively. By [biquadratic reciprocity, Theorem 3.14](https://websites.math.leidenuniv.nl/algebra/cft.pdf), for the primary associate $q^*=\pm q$,

$$
 [q/\beta]_4=[q^*/\beta]_4=[\beta/q^*]_4=1 .
$$

The sign of $q$ disappears since every prime norm in $\beta$ is $1\bmod8$. The reciprocity sign is trivial since the rational denominator has norm $q^2\equiv1\bmod8$. Here are the two evaluations of the last symbol.

* If $q\equiv-1\bmod16$, Frobenius acts by conjugation. The symbol reduces to $\beta^{(q^2-1)/4}=\rho(\beta)^{-(q+1)/4}=1$.
* If $q\equiv1\bmod16$, reduce the product of the two symbols at the conjugate primes above $q$ in one residue field. Conjugation inverts fourth roots of unity, giving $\rho(\beta)^{(q-1)/4}=1$.

Multiplying with multiplicities yields $[L/\beta]_4=1$. Since $L$ is a square at every center prime, its quartic symbols there are real and independent of the Gaussian orientation. Thus $Q_D(L)=Q_e(L)=1$. This step needs no assumption that each individual $q\mid L$ is a square at every center prime.

Equation (3) now gives $Q_{N_0}(2)=Q_{N_3}(2)=1$. Classes 0 and 3 each combine the two rows differing in $s_b$. Interchanging the axes inverts $W_d$, giving exactly the other two pairs. This proves the theorem.

### A further restriction on the center

**Corollary.** Under the hypotheses of §1, $e\equiv1\bmod16$ and $L_b\equiv\pm1\bmod32$ for both axes. Thus the earlier conditional requirement of two outer primes when $e\equiv9\bmod16$ can be replaced by an exclusion of that case.

For the same $L$ use a Gaussian parameter of norm $e$ for $W_a$ instead of $W_b$. Its fourth power of $\rho$ now equals $W_a^2=-1$ at $q\mid L$. Both evaluations above give $[\beta/q^*]_4=(-1)^{(q-\chi_q(-1))/16}$. Yet $[L/\beta]_4$ is still $Q_e(L)=1$ since $L$ is a square at each center prime. Thus an even total multiplicity of the primes $15,17\bmod32$ occurs in $L$. All its other primes are $\pm1\bmod32$, so $L\equiv\pm1\bmod32$.

By [the axial congruence (1)](block-factors.md) we have $L\equiv\pm(E+b)\bmod32$, and $32\mid b$ when all center primes are $1\bmod8$. Hence $E\equiv1\bmod32$ since it is an odd square. As $e\equiv1\bmod8$, this gives $e\equiv1\bmod16$.

## 2. Which signatures can auxiliary congruences distinguish?

Take one prime $p_s\equiv1\bmod16$ in each row $s=(1,\pm1,\pm1,\pm1)$. Write $Q_{p_s}(2)=(-1)^{b_s}$ with $b_s\in\{0,1\}$. Among 256 labelled signatures exactly **64** pass the dyadic addition equations to arbitrary precision with freely chosen local Gaussian parameters. All 64 occur in the [real and auxiliary approximation theorem](balanced-approximation.md) with the weakened norm condition $1\bmod16$. Exactly **16** obey §1. Hence 48 signatures realizable even with arbitrarily close prime sizes and simultaneous auxiliary approximation are excluded by the global argument. These are counts of signs, with no probability interpretation.

To verify the signature convention, rotate $\pi=x+\mathrm i y$ of norm $p$ so that $x$ is odd. Then $4\mid y$, $x\equiv\pm1\bmod8$ and
$Q_p(2)=(-1)^{y/4}$. Indeed $I=-x/y\bmod p$ has $Q_p(I)=1$ and $(1+I)^2=2I$. By quadratic reciprocity $\chi_p(y)=1$ since $p\equiv x^2\bmod |y|$ and $\chi_p(2)=1$. Also $\chi_p(y-x)=(2/|y-x|)$ by $p\equiv2x^2\bmod |y-x|$, giving the formula.

Put $U=\rho(1+4\mathrm i)^2$. Its imaginary coordinate is $16\bmod64$ and its real coordinate is $1\bmod64$. The map $h\mapsto U^h$ for $h\in\mathbf Z_2$ parameterizes the norm-one elements with imaginary coordinate in $16\mathbf Z_2$ and real coordinate $1\bmod4$. Indeed successive squaring increases the valuation of the imaginary part by one each time, and the real part is uniquely determined by the imaginary part on this branch. This gives a unique exponent by lifting one bit at a time. Moreover $\operatorname{Im}U^h\equiv16h\bmod64$. The formula
$\operatorname{Im}\rho(x+\mathrm i y)^2=4xy(x^2-y^2)/(x^2+y^2)^2$ shows that its exponent has parity $b_s$.

Thus the four exponents are $V^{\mathsf T}k$ where $V$ has rows $s$ and $k_s\equiv b_s\bmod2$. The image of $V^{\mathsf T}$ over $\mathbf Z_2$ is the vectors of common parity, by subtracting rows to obtain twice the last three coordinate vectors and using the all-ones row. The allowed exponents modulo 4 are therefore $h=V^{\mathsf T}b$ or $h+2\mathbf1$, and **every** lift of either is possible.

The addition equations on imaginary parts modulo 64 require common parity zero and
$h_3-h_1-h_2=h_4-h_1+h_2\bmod4$, since adding $2\mathbf1$ toggles both even defects by 2. Equivalently the total bit count is even and the number of bits set on $s_3\ne s_4$ is even. This gives two independent even-parity conditions on groups of four. Matching strengthens these to four even-parity conditions on pairs.

For sufficiency choose the representative with both defects zero modulo 4. Choose distinct positive integers $A'>2B'>0$ congruent to its first two coordinates modulo 4. Prescribe local imaginary parts $16(A',B',A'+B',A'-B')$. The corresponding exponents reduce to the required representative, so solve for $k$ above and use $z_s=(1+4\mathrm i)^{k_s}$ in $\mathbf Z_2[\mathrm i]$, defined by continuity. Their norms are $17^{k_s}\equiv1\bmod16$ and their imaginary coordinates are $4b_s\bmod8$. Use these residue classes at 2 in the [prime selection argument](balanced-approximation.md#choosing-actual-primes), leaving all odd auxiliary primes and the real discs unchanged. The classes are units, the modulus still has polylogarithmic norm and the roots remain $1\bmod4$. [Mitsui's theorem in Kai, Theorem 1.2.1](https://arxiv.org/pdf/2209.11816) thus gives actual distinct prime norms with ratio tending to one, all opposite pairs exact and both nonzero defects as small as in that theorem. In particular, assigning all bits zero also gives approximations passing §1.

## 3. Exclusions with explicit bounds on block products

**Computer-assisted proposition.** Suppose every center prime is $1\bmod16$ and all eight rows occur. Order the eight **block products** as $B_{(1)}<\dots<B_{(8)}$. Passing (1) for both relations at every prime requires all of the following.

| Assumption on size ratio | Necessary bound |
|---|---:|
| None | $B_{(7)}>12000$ |
| None | $B_{(8)}>20000$ |
| $B_{(8)}/B_{(1)}\le 2$ | $B_{(8)}>32000$ |
| $B_{(8)}/B_{(1)}\le 5/4$ | $B_{(8)}>40000$ |

These ranges include repeated prime factors inside a block. The first row leaves the largest block unrestricted. The proof uses a single projected relation after the initial local test, independently of the matching theorem.

### Local filter and projection

At every center prime $p$ the four $2\mathrm i t_j$ are nonzero fourth powers modulo a prime above $p$. This follows by subtracting the conjugate fourth powers in $2\mathrm i t_j=\alpha_j^4-\bar\alpha_j^4$ where $W_j=\alpha_j^4/E$, using that $-1$ is a fourth power. Hence $v/u$ and $1\pm v/u$ are nonzero fourth powers modulo $p$. Call a prime $1\bmod16$ admitting such a ratio eligible. The smallest is 113. The only possible composite blocks through 40000 are

$$
 113^2,\quad113\cdot193,\quad113\cdot241,\quad113\cdot257,\quad193^2 .
$$

Project the rows to the first three slots. This gives four pairs of rows, one per projective triple. Select one block of product $n$ as the anchor and leave its partner unevaluated. Conjugate whole columns so their common projective triple is $(+++)$ and orient all primes so that the other three triples have one minus each. This only changes the signs of coefficients in the relation. For $j=1,2,3$ let $\beta_j$ be the product of oriented Gaussian prime powers in the pair with a minus at $j$, and $\beta_0$ the product for the anchor pair. Then the oriented phases are

$$
 W'_j=\prod_{h=0}^3\rho(\beta_h)^2\cdot\rho(\beta_j)^{-4}.
$$

For some $c_j=\pm1$ the sum $\sum c_j W'_j$ is real. Multiplying by $E$ shows that $\beta_0^4 H$ is real, where

$$
 H=\sum_{j=1}^3 c_j\bar\beta_j^4 \prod_{1\le h\le3,\ h\ne j}\beta_h^4 .
$$

The three summands have equal absolute value. They cannot sum to zero since a ratio would be a primitive cube root of unity in $\mathbf Q(\mathrm i)$. As in [Schwarz's composite-block lemma](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/main/research/prime-support/composite-blocks.md), coprimality of $\beta_0$ with its conjugate gives $H=\bar\beta_0^4 m$ with $m$ a nonzero rational integer. We use two necessary conditions independent of the omitted partner.

1. $\mathrm N(H)$ is a square.
2. If $\gamma$ is the oriented Gaussian factor of norm $n$ in $\beta_0$, then $\gamma^4\mid\bar H$. Divide by the unit $\prod_{h=1}^3\bar\beta_h^4$ modulo $\gamma^4$ to obtain
   $$
   \sum_{j=1}^3 c_j\rho(\beta_j)^4=0\pmod{\gamma^4}. \tag{4}
   $$

Compute (4) in $\mathbf Z/n^4$ using a root of $-1$ for $\mathrm i$. Indeed the map from rational integers into $\mathbf Z[\mathrm i]/(\gamma^4)$ has kernel $(n^4)$ by split valuations and is onto by counting. All root choices up to overall negation suffice by simultaneous conjugation of the other factors.

### Exhaustion

For the first row of the proposition choose the anchor paired with the unrestricted block. The other seven blocks are primes because $113^2>12000$. For each other row, when all blocks are prime take the largest as anchor. If there is a composite block take it as anchor instead. There cannot be two coprime composites in any one of the three stated windows. Below 32001 all listed composites contain 113. The ratio of $193^2$ to even the largest listed multiple of 113 exceeds $5/4$. Thus in each search the three $\beta_j$ for $j>0$ are products of two distinct oriented primes. None shares a prime with the anchor.

For $M=n^4$ enumerate all such pairs and both orientations of each constituent. Replace each residue $r=\rho(\beta_j)^4$ by $\min(r,M-r)$, recording the sign. In increasing order $0<x\le y\le z<M/2$, a signed zero sum modulo $M$ requires either $x+y=z$ or $x+y+z=M$. Both imply $3x\le M$ and $2y\le M-x$. For $x+y\le M/2$ the only candidate is $z=x+y$, otherwise it is $M-x-y$. Look up every occurrence, discard repeated prime labels, then test the exact norm. The [audit](../audits/moving-primes.md) records the enumeration and independent checks. No candidate survives.

## 4. Remaining problem

At unrestricted sizes even the case of eight comparable primes with $Q_p(2)=1$ at all eight primes remains open. Equation (4) and the norm test are necessary for **every** choice of the projected pair. A uniform argument must still rule out their simultaneous satisfaction or exploit additional information in the second relation. Neither the count of signs nor a finite search implies such a result.
