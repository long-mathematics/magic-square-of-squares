# Seven square gcds and two elliptic rank tests

**12 December 2026 · Proposed computer-assisted proof, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [Local projection](../code/partial_square_gcd.py) · [Lattice check](../code/check_square_gcd.cpp) · [Rank check](../code/check_phase_ranks.gp)

**Theorem.** Let $e^2$ be the center of a primitive magic square of nine distinct positive integer squares. If at least seven of the eight progression gcds are perfect squares, then

$$
e>10^{26}.
$$

The same bound holds when the only exceptions are among $A,B$ or among $C,D$. The [earlier bound](square-gcd-sieve.md) when all eight are squares is $e>10^{36}$.

We first give a separate test on elliptic curves **without a gcd hypothesis**. It excludes the two surviving factors of the finite calculation at every partner height. The lower bound also has an independent finish using only small primes.

## A curve and its negative twist must both have positive rank

Use the [eight progressions](eight-progressions.md) on the coefficient grid $x_{ij}^2=e^2+ia+jb$. Put $c=a+b$ and $d=a-b$. For each offset $j$ in $c,d$ let $x_{+j},x_{-j}$ be the roots at those offsets, signed to be 1 modulo 4. Write

$$
z_j=(x_{+j}+x_{-j})/2+i(x_{+j}-x_{-j})/2 .
$$

Here $i$ is the imaginary unit. We have $N(z_j)=e^2$ and $\operatorname{Im}(z_j^2)=j$. Define two rational points on the unit circle by

$$
Z=r+i s=\frac{z_c z_d}{e^2},\qquad
W=u+i v=\frac{z_c\overline{z_d}}{e^2}.
$$

Then $ZW=z_c^2/e^2$ and $Z\overline W=z_d^2/e^2$. Taking the sum and difference of imaginary parts gives

$$
a/e^2=su,\qquad b/e^2=rv.
$$

All four coordinates are nonzero. Each real part is a 2-adic unit and each imaginary part is even in the 2-adic integers.

**Proposition.** For each of the following two parameters the elliptic curve $E_\lambda$ has positive rational rank.

$$
\lambda_1=r^2,\qquad \lambda_2=-s^2/r^2,\qquad
E_\lambda\ \colon\ y^2=x(x-1)(x-\lambda).
$$

The same conclusion holds with $u,v$ replacing $r,s$. Indeed, reflecting the grid to interchange the steps exchanges the two circle points. For a given circle point the second curve is the quadratic twist of the first by $-1$. The change $x'=(r^2-x)/r^2$ multiplies the cubic by $-1/r^6$.

**Proof.** Put $T=1/v^2$. Then $T$ and $T-1=u^2/v^2$ are nonzero squares. The other two required squares follow from

$$
T-r^2=\frac{1-b^2/e^4}{v^2},\qquad
T+s^2/r^2=\frac{1-a^2/e^4}{r^2v^2}.
$$

The numerators are products of opposite entries divided by $e^4$. Thus $T$ gives a rational point on each curve. Its 2-adic valuation is negative, and both parameters are 2-adically integral. The formula

$$
x(2P)=\frac{(x(P)^2-\lambda)^2}{4x(P)(x(P)-1)(x(P)-\lambda)}
$$

therefore decreases the valuation by two under every doubling. Neither point is torsion. This proves the proposition.

The rank test by itself does not enforce the common value $T$ or the individual entry conditions.

## Four projections

Use the [factorization and lattice algorithm](square-gcd-sieve.md). For a pair of central triples with square gcds, the corresponding Gaussian integers are $(XY)^2$ and $(X\overline Y)^2$ for $X,Y$ of odd real part with coprime coordinates, $N(X)N(Y)=e$. The proof for the pair $c,d$ is identical to that for $a,b$. A prime dividing both pairs would divide $e,c,d$ and hence $a,b$, since it is odd. Neither factor can be a unit since the two absolute offsets differ.

The table lists the exact cases used in the verifier. A permitted exception need not actually have a nonsquare gcd. In each case we take $X=x+iy$ with $x>0$ odd and $y\ne0$ of either sign. The bounds in the last column apply to the norm of the first factor only.

| Case | Ordered offsets | Gcds left unrestricted | Divisor of $y$ | Norm tested through |
| --- | --- | --- | ---: | ---: |
| `ab` | $a,b$ | $C,D$ | 4 | $10^{13}$ |
| `cd` | $c,d$ | $A,B$ | 4 | $10^{13}$ |
| `s` | $c,d$ | $S_+$ | 2 | $10^{14}$ |
| `r` | $c,d$ | $R_+$ | 2 | $10^{12}$ |

In the first two cases all outer gcds are squares, so every prime of $e$ is 1 modulo 8 by the [center-prime test](eight-progressions.md#a-test-at-every-center-prime). This explains the factor of 4. The other cases use only the parity of the coordinates.

At an odd prime, enumerate the projective directions of $X,Y$ and compute the known roots as in the earlier sieve. For the diagonal pair recover $a,b$ from $c,d$ by division by 2. Try all signs of the other four roots. Require $2v\pm(u+w)$ to be squares, including zero, for each of the triples $u,v,w$ whose gcd is required to be a square. This uses residues of actual signed roots throughout. In particular we do not identify the two signs of $y$ when the missing condition breaks a symmetry.

For `ab` use the 61 odd primes below 300. For each other case add the 16 primes congruent to 1 modulo 8 between 300 and 700. The following primes give the lattices. The other primes filter the short vectors.

| Case | Primes defining the lattices | Lattices | Vector tests | Survivors |
| --- | --- | ---: | ---: | ---: |
| `ab` | 7, 13, 23, 41, 31, 47, 233 | 2,822,400 | 174,452,534 | 0 |
| `cd` | 13, 5, 41, 37, 53, 29, 61, 17 | 10,080,000 | 106,081,232 | 0 |
| `s` | 13, 5, 37, 53, 17, 61, 29, 101 | 67,415,040 | 6,377,178,688 | 0 |
| `r` | 5, 17, 13, 31, 193, 37, 29 | 58,834,944 | 2,973,640,846 | 2 |

In `ab` or `cd` the factors may be exchanged. This negates the second offset of the ordered pair, which preserves the set of hypotheses. Thus both norms exceed $10^{13}$ in these cases.

For a single unrestricted outer gcd use reflections and transposition to put it at $R_+$. Apply `r` to $X$. Exchanging $X$ and $Y$ negates $d$, leaving $c$ unchanged. In the coefficient grid this transposes the two axes, sending $R_+$ to $S_+$. Thus `s` gives $N(Y)>10^{14}$. If $N(X)>10^{12}$ the theorem follows at once. This explains why it suffices to handle the two survivors of `r`.

## Two ways to finish

The two vectors are $(5,-12)$ and $(1517,156)$, of norms 169 and 2,325,625 respectively.

**Elementary finish for the bound.** Fix $X$ at the indicated vector and repeat the local test with only $Y=h+ik$ variable. At 33 primes for the first vector and 21 for the second, every allowable direction of $Y$ has $hk=0$ in the residue field. The [local program](../code/partial_square_gcd.py) prints the lists. If $P$ is the product for the chosen vector, then $P\mid hk$ and $hk\ne0$ over the integers. Hence

$$
e=N(X)(h^2+k^2)\ge2N(X)P>10^{26}.
$$

The two right-hand lower bounds even exceed $10^{67}$ and $10^{46}$, respectively. This completes the finite proof.

**Exclusion at all heights.** For the ordered pair $c,d$, the first circle point is

$$
Z=X^4/N(X)^2.
$$

Write $r=b_0/c_0$, $s=a_0/c_0$ with $b_0+i a_0=X^4$ and $c_0=N(X)^2$. For the first survivor choose $\lambda_2$ and scale the three roots of the cubic by $b_0^2$. For the second choose $\lambda_1$ and scale them by $c_0^2$. These are rational changes of coordinates. In each case one of the required ranks is zero.

| $X$ | Three roots of the integral model | [PARI/GP](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank) `ellrank` |
| --- | --- | --- |
| $5-12i$ | 0, 57121, −815673600 | `[0,0,2,[]]` |
| $1517+156i$ | 0, 29252214507641754150390625, 24606543263197284652810849 | `[0,0,4,[]]` |

The first two entries are the lower and upper rank bounds. We used PARI/GP 2.17.3. This calculation is only needed for the stronger exclusion independent of the size of $Y$.

## Reproduction

From the repository root, with assertions enabled, use Python 3.10 or later and a C++20 compiler with signed 128-bit arithmetic. OpenMP is optional.

~~~sh
g++ -O3 -std=c++20 -fopenmp code/check_square_gcd.cpp -o check_square_gcd
for mode in ab cd s r; do
    python3 code/partial_square_gcd.py "$mode" > "$mode.txt" || exit 1
    OMP_NUM_THREADS=8 ./check_square_gcd "$mode" < "$mode.txt" || exit 1
done
python3 code/partial_square_gcd.py fixed
gp -q code/check_phase_ranks.gp
~~~

The C++ program verifies the identity of each survivor in `r`. The lattice search and rank computations are finite checks. The reductions in this note give their mathematical scope. Other gcd patterns and larger first factors remain possible.
