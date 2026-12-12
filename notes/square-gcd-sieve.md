# A center-root lower bound when the eight gcds are squares

**12 December 2026 · Proposed computer-assisted proof, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [Local tables](../code/square_gcd_lines.py) · [Lattice search](../code/check_square_gcd.cpp)

**Theorem.** Suppose a primitive magic square of nine distinct positive integer squares has center $e^2$. If all eight progression gcds are perfect squares, then

$$
e>10^{36}.
$$

This includes all eight gcds equal to one. It is exactly the case where the point with the chosen root signs lifts to the [joint cover](progression-covers.md#consequences-for-descent). A [second calculation](partial-square-gcd.md) gives $10^{26}$ when at least seven gcds are squares. No lower bound of this size for unrestricted squares is claimed here.

## From the two steps to a short vector

As in the [eight-progression calculation](eight-progressions.md), put $x_{ij}^2=e^2+ia+jb$ with $i,j=-1,0,1$. Use signed roots $x_{ij}$ congruent to $1\bmod4$. Then $x_{00}=e>0$. The eight progressions are the three rows, three columns and two diagonals of this coefficient grid. For any triple of roots $u,v,w$ in progression order of their squares, both integers

$$
F=(2v+u+w)/4,\qquad F'=(2v-u-w)/4
$$

are squares by the gcd hypothesis. The same [center-prime test](eight-progressions.md#a-test-at-every-center-prime) gives $p\equiv1\bmod8$ for every $p\mid e$.

Use subscripts $-a,+a,-b,+b$ for the roots at the indicated single offsets. Consider

$$
z_a=(x_{+a}+x_{-a})/2+i(x_{+a}-x_{-a})/2
$$

and similarly $z_b$, now using $i$ for the imaginary unit. Both are Gaussian integer squares. Indeed for the first triple choose $h^2=F$, $k^2=F'$ and the signs so that $hk=(x_{+a}-x_{-a})/4$. Then $z_a=(h+ik)^2$ and $h^2+k^2=e$. The integer $k$ is even. The imaginary part $2hk$ is divisible by 4, since the real part and $e$ are odd and the norm is $e^2$. As $x_{+a}\equiv1\bmod4$, the real part is $1\bmod4$, which forces $h$ odd and $k$ even. Write

$$
z_a=\alpha^2,\qquad z_b=\beta^2,\qquad
N(\alpha)=N(\beta)=e .
$$

**Factorization.** There are Gaussian integers $X,Y$, both with odd real part, such that up to individual signs

$$
\alpha=XY,\qquad \beta=X\overline Y.
$$

In fact take $X$ to be a Gaussian gcd of $\alpha,\beta$, choosing the associate with odd real part up to sign. The quotients are coprime and of equal norm. The first divides the conjugate of the second because it divides the product of the second and its conjugate. Hence they are conjugates up to a unit, which must be a sign by parity. Put $Y=\alpha/X$.

Both $X$ and $Y$ have coprime coordinates. A rational prime dividing either Gaussian integer would divide both $\alpha,\beta$, hence all four single-offset roots and the center. The grid identities would then force it to divide all the roots. As every prime dividing $e$ is $1\bmod8$, the imaginary coordinates of $X,Y$ are divisible by 4. Neither factor has norm one, for otherwise $a=\pm b$.

Thus $N(X)N(Y)=e$ and either factor can be taken as the first. Exchanging them negates $b$ and preserves the conditions by reflection of the grid. Conjugating the first exchanges $a,b$ and negates both, also a grid symmetry. Negating the whole factor changes neither square. If $e\le10^{36}$, we may therefore take $X=x+iy$ with

$$
x,y>0,\qquad x\text{ odd},\qquad 4\mid y,\qquad
\gcd(x,y)=1,\qquad x^2+y^2\le10^{18}.
$$

We will rule out every such vector using only necessary congruences.

## Local projection

At each odd prime $p$ try every projective direction for $X$ and every projective direction for $Y$. These directions exist by coordinate primitivity. A change of either representative by a scalar multiplies the five known roots by the square of that scalar and the steps by its fourth power. The unknown roots can be scaled in the same way. Thus the test is well-defined on the directions, **even when $p\mid e$**.

Compute $e=N(X)N(Y)$, $z_a=(XY)^2$, $z_b=(X\overline Y)^2$ in the residue field using pairs of coordinates. The known roots are the real part plus or minus the imaginary part in each case, and give the steps $a,b$ by subtracting $e^2$ from the corresponding positive-offset squares. Discard the all-zero plane vector $(e^2,a,b)$. Try every choice of the four remaining corner roots, testing that $2v\pm(u+w)$ are squares on all eight triples. Zero counts as a square. In particular reduction at a triple of three zeros is allowed.

Keep a direction of $X$ if at least one choice of $Y$ and the remaining signs passes. We use all 61 odd primes below 300. The first eleven primes give these numbers of directions.

| Prime | 7 | 13 | 23 | 233 | 19 | 43 | 41 | 3 | 137 | 31 | 47 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Directions | 2 | 4 | 6 | 26 | 6 | 10 | 10 | 2 | 26 | 10 | 14 |

## Enumerating the lattices

Start with the basis $(1,0),(0,4)$. For each of these eleven primes intersect successively with one retained direction modulo the prime. The direction is a linear equation $\ell=0$. For current basis $u,v$ suppose $\ell(u)\ne0$ after swapping if necessary. The prime is new, so the basis remains independent modulo that prime. A basis of the intersection is

$$
p u,\qquad v+h u,\qquad h\equiv-\ell(v)/\ell(u)\pmod p.
$$

Reduction of a vector to zero at one of these primes can make it occur more than once. The primitivity test discards any such duplicates. The eleven choices give 5,451,264,000 lattices of determinant $D=39128430458870844$.

After each step reduce the basis by swaps and subtraction of the nearest integer multiple until

$$
A=\lVert u\rVert^2\le\lVert v\rVert^2,\qquad |2J|\le A,\qquad J=u\cdot v.
$$

Then $u$ is shortest. For $mu+tv$ with $|t|\ge2$ the component perpendicular to $u$ has squared length at least $4D^2/A\ge3A$. For $|t|=1$ the nearest vector has squared length $\lVert v\rVert^2$.

For $B=10^{18}$ discard a lattice if $A>B$. On the line $t=0$ only $\pm u$ can be primitive. Otherwise, up to simultaneous negation, enumerate $t>0$ with

$$
t^2D^2\le BA.
$$

Start at the integer $m$ nearest $-tJ/A$, then move in either direction while the squared norm is at most $B$. This covers the full interval by convexity. Retain the sign with positive first coordinate and require positive second coordinate and odd first coordinate. Test the remaining 50 primes and coordinate coprimality.

**Integer ranges.** Coordinates use signed 64-bit integers, and dot products, determinants and squared comparisons use signed 128-bit integers. At each stage of determinant $d$ a reduced basis has lengths at most $2d$, by $A\ge1$ and $D^2=A\lVert v\rVert^2-J^2$ with $D$ replaced by $d$. This bound persists during refinement by a prime $p$ to determinant $pd$, since $|h|\le p/2$ and reduction shortens vectors. Intermediate subtraction terms have length at most $4pd$. Here $pd<4\cdot10^{16}$. In the final enumeration $t\le6$ whenever the line meets the disk, by $A\le2D/\sqrt3$. Even the first failing test fits in signed 128-bit arithmetic. The small test below uses $B=10^6$ and determinant 8,372.

## Result and reproduction

The full run tests 47,423,313,841 vectors including possible repetitions. None survives. This proves the stated bound within the square-gcd case.

An audit run used the same local sets generated independently by the [root sign rule](eight-progressions.md#the-squareclass-of-a-triple). We reordered the first eleven primes, changed the choice of pivot, and checked every pair of coefficients in the box $t^2D^2\le BA$, $m^2D^2\le B\lVert v\rVert^2$ for $t>0$. The latter inequality follows by taking the determinant with $v$. Compiled with Clang and signed overflow checks, it gave the same total and zero survivors. The verifier below uses the direct sign enumeration and nearest-vector method.

Run the following from the repository root with Python 3.10 or newer and a C++20 compiler supporting signed 128-bit arithmetic. OpenMP is optional. The first program uses the standard library and emits one row per prime after the row count. A slope $j$ means $[1:j]$, with $p$ denoting $[0:1]$.

~~~sh
python3 code/square_gcd_lines.py > lines.txt
g++ -O3 -std=c++20 -fopenmp code/check_square_gcd.cpp -o check_square_gcd
OMP_NUM_THREADS=8 ./check_square_gcd < lines.txt
~~~

Equivalently run each of the following batches once. They partition all 74,880 initial choices for the first six primes into consecutive groups of 4,680.

~~~sh
for j in $(seq 0 15); do
    OMP_NUM_THREADS=8 ./check_square_gcd "$j" 16 < lines.txt || exit 1
done
~~~

The following separate test compares a direct search with the lattice method on the first four primes for $B=10^6$. They give the identical 134 vectors.

~~~sh
python3 code/square_gcd_lines.py --small > small.txt 2> direct.log
./check_square_gcd --small < small.txt > lattice.log
grep '^candidate ' direct.log | sort > direct.txt
grep '^candidate ' lattice.log | sort > lattice.txt
diff -u direct.txt lattice.txt
~~~

The theorem leaves two possibilities for a primitive solution. Its center root exceeds the bound, or at least one of the eight gcds has a prime divisor to an odd power.
