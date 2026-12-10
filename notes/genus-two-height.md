# All genus-two points through height two quadrillion

**Bounded theorem.** Write $x=m/n$ in lowest terms with $n>0$ and let $h(x)=\max(|m|,n)$. For the [genus-two sextic](rational-points.md#genus-two), all rational points with
```math
h(x)\le H=2\cdot10^{15}
```
are the fourteen points in the table there. This is a finite exclusion. We have no upper bound on the height of a hypothetical further point.

The elliptic Chabauty arguments already settle every class except $t\equiv-2\pmod{16}$ and $2t\equiv1\pmod{16}$, where $t=1-2x$. For the second condition we use the [joint sieve](genus-two-joint-sieve.md) to discard all other half-integral possibilities.

## 1. Keep the global classes fixed

Run the joint sieve with the original six primes and six further primes, in this order.
```math
19,43,79,97,101,107,607,1117,1231,1669,1913,2423.
```
The six extra primes split completely in each cubic. We use the same finite-field procedure and check the local conditions for each **fixed pair** of global classes before taking the union. Each pair yields a Cartesian product of lists of residues, one list per prime. Duplicate products can be removed.

| Condition | Pairs after odd primes | After local tests | Distinct products | Tuples |
|---|---:|---:|---:|---:|
| $2t\equiv1\pmod{16}$ | 8 | 4 | 1 | 26,208,000 |
| $t\equiv-2\pmod{16}$ | 24 | 24 | 6 | 30,202,368 |

No surviving list contains infinity or $t=1$ modulo its prime. Thus $z=1/x=2/(1-t)$ has a finite reduction at all these primes. At two we have
```math
z\equiv4\pmod{64}\quad(2t\equiv1\bmod16),\qquad
z\equiv2/3\pmod{32}\quad(t\equiv-2\bmod16).
```
These follow from $z=4/(2-2t)$ in the first case and $z=2/(1-t)$ in the second. The modulus $M$ for each row is the product of the twelve primes and the indicated power of two. The smaller modulus is $13979790071437866905083422515936$, and both exceed $2H^2$.

## 2. Rational reconstruction

For each tuple use the Chinese remainder theorem to obtain $r\in[0,M)$ representing $z$. A point in the stated height range gives a primitive vector $(n,m)$ with $0<n\le H$, $0<|m|\le H$ and $n\equiv rm\bmod M$. The lattice of such congruences has basis $(M,0),(r,1)$ before imposing the bounds.

Apply the Euclidean algorithm to the first coordinates and perform the same row operations on the second ones. Stop at the first row $(u,v)$ with $0\le u\le H$. This and the preceding row $(u',v')$ form a lattice basis, with $u'>H$, and $v,v'$ have opposite signs or $v'=0$.

If the desired vector exists then $|v|\le |m|$. Indeed write $(n,m)=A(u',v')+B(u,v)$. With $A=0$ the claim follows immediately. With $A\ne0$ the first-coordinate bound forces $A,B$ to be nonzero of opposite signs, so their second-coordinate terms add in absolute value. Now the determinant of $(n,m),(u,v)$ is divisible by $M$ and has absolute value at most $2H^2<M$. Thus the vectors are proportional. The row $(u,v)$ is primitive *in the lattice* since it belongs to a basis. The target vector is primitive even over the integers, so the two coincide up to sign. Since $n>0$ and $u\ge0$ they must coincide. This proves the completeness of testing just that row.

The [C++ checker](../code/genus_two_height.cpp) rejects nonprimitive rows and evaluates the integer
```math
(8m^3-12m^2n+4mn^2-n^3)(16m^3-12m^2n-4mn^2-n^3).
```
This equals $n^6$ times the sextic at $x=m/n$. It is a square exactly when the sextic is a rational square. After inexpensive modular square tests the final check uses GMP integers. The CRT sums are reduced after each addition. The Euclidean remainders, absolute coefficients and quotient-times-coefficient products are bounded by $M$ by the alternating signs and the final zero-remainder coefficient $M/\gcd(M,r)$. Signed 128-bit arithmetic suffices for these operations.

The 56,410,368 tuples give just $x=1/4$ and $x=3/2$ with square values in the two open classes. Their ordinates are $\pm5/4$ and $\pm10$, respectively.

## 3. Reproduction

The [PARI/GP sieve](../code/genus_two_joint_sieve.gp) generates the residue lists from the curves. The reconstruction checker reads those lists directly. Use a 64-bit Linux system with PARI/GP, GCC and the GMP development libraries. OpenMP parallelizes the seven products and can be omitted.

~~~sh
set -eo pipefail
work=$(mktemp -d)
g++ -O3 -std=c++17 -fopenmp code/genus_two_height.cpp -lgmpxx -lgmp -o "$work/height"
MSS_HEIGHT=yes gp -fq -s 128M code/genus_two_joint_sieve.gp 2>&1 | "$work/height"
~~~

The [direct height search](../code/curve_search.gp) through $10^6$ is a separate check. It is unnecessary for this bound.
