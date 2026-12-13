# A bound for four coprime opposite pairs

**12 December 2026 · Proposed computer-assisted proof, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [Code and independent checks](../code/coprime_projection/) · [Two-factor search](two-factor-search.md)

**Theorem.** In a magic square of nine distinct positive integer squares, suppose the two roots in **each** of the four opposite pairs are coprime. If the center is $e^2$, then

$$
e>10^{22}.
$$

There is no condition on the four outer progression gcds and no squarefreeness hypothesis on $e$. Primitivity refers to the gcd across all nine roots. The theorem imposes a separate condition on each pair. The proof gives a stronger inequality on the factors left after deleting any two occupied sign directions.

## 1. Group the prime powers

Use [Gaussian factorization](gaussian-descent.md#2-the-gaussian-encoding). In the normalization with center one, let $U_j$ be the four rational unit-circle phases with imaginary parts $a,b,a+b,a-b$, respectively. The phases have real part 1 modulo 4 in the 2-adic integers. For each $p^f\parallel e$ the four Gaussian exponents are all $\pm f$, since the opposite pairs are coprime. Such a row gives one of eight directions $r\in\lbrace 1,-1\rbrace^4$ up to overall negation. The rows have rank four by the [short-relation argument](rank-three-characters.md#statement). In particular at least four directions occur.

Collect all powers in a direction into one Gaussian integer $\alpha_r$, conjugating to account for the overall sign. The [phase formula](two-factor-search.md#1-twenty-four-factors-suffice) is

$$
\Phi(\alpha)=(\alpha/\bar\alpha)^2,\qquad U_j=\prod_r \Phi(\alpha_r)^{r_j},\qquad e=\prod_r N(\alpha_r).
$$

The occupied factors have coprime coordinates and pairwise coprime norms greater than one. Units do not change the phase. By allowing either orientation of each row we may take every factor to have positive odd real part and positive even imaginary part.

There is a short list of forbidden primes. At a prime of $e$ none of the four integral offsets can vanish modulo $p$, since then both roots in that pair would be divisible by $p$. Their ratios to the first are squares. For $p\equiv1\bmod8$ they are even fourth powers by the [quartic calculation](quartic-reciprocity.md), since the four gcds are one. Thus for some $t\ne 0,\pm1$ the values $t,1+t,1-t$ must all be fourth powers at $p\equiv1\bmod8$, or squares at $p\equiv5\bmod8$. Among split primes through 2,000 this excludes exactly

```text
5 13 17 41 73 89 97 233 281 313 337 353 457 569 881 1153
```

The smallest possible norm is therefore at least 29.

## 2. Eliminate two directions

Omit any two occupied directions $r,s$. Write the remaining norms in increasing order $n_1,\ldots,n_k$, where $2\le k\le6$. We prove

$$
n_1\cdots n_k n_k^2>10^{22}.
$$

Omitting the two largest then proves the theorem. A counterexample to this stronger inequality would have $29 n_k^3\le10^{22}$, so $n_k\le7012410$.

Fix an auxiliary prime $p\equiv3\bmod4$ and put $m=(p+1)/4$. Each $\Phi$ reduces to a square in the norm-one group in $\mathbf F_{p^2}$, whose subgroup of squares is cyclic of order $2m$. Write $v_j$ for the discrete logarithm of $U_j$ in that subgroup. They all have the same parity since all the coefficients in their sums are signs. The local possibilities can be enumerated exactly by requiring that their imaginary parts have the two stated sum and difference relations. Zero residues and repeated offsets are allowed.

Multiply the $j$-th logarithm by $r_j$ and group the indices according to $r_js_j$. Within each group subtracting two oriented logarithms cancels both missing factors. There are two cases.

* With groups of sizes 2 and 2, take the difference in each.
* With groups of sizes 3 and 1, take two differences in the triple, with the same signed index first.

These two forms give a matrix $P$ with two rows. Since the logarithms have common parity, $Pv/2$ is well defined modulo $m$. For the remaining directions $w_i$ define $c_i=P w_i/2$. Thus we need

$$
Pv/2\equiv\sum_i c_i\log\Phi(\alpha_{w_i})\pmod m .
$$

All the coefficients are integral, so only logarithms modulo $m$ are needed on the right. Only the two omitted directions map to zero. The remaining axes up to sign and their multiplicities are

| Split | $(1,0)$ | $(0,1)$ | $(1,1)$ | $(1,-1)$ |
| --- | ---: | ---: | ---: | ---: |
| Two pairs | 2 | 2 | 1 | 1 |
| One triple | 2 | 2 | 2 | 0 |

One can check this by inserting the eight sign rows with first coordinate 1. Since the occupied rows have rank four, at least two nonparallel axes must occur after projection.

## 3. Enumerating the finite test

The [C++ sieve](../code/coprime_projection/check_coprime_projection.cpp) enumerates all ordered coefficient tuples up to transformations that also permute the allowed projection maps. For two pairs these are sign changes and interchange of the two outputs. For a triple they are changing the anchor, interchanging the other indices and simultaneous negation. Independently, signed maps on four inputs are reduced by the symmetries of the offset relations. Swapping $a,b$ negates the fourth offset, negating $b$ swaps the last two, and simultaneous negation negates all four. These symmetries preserve the local conditions, including parity. Thus one tuple representative can be tested against the complete set of map representatives. It suffices to use 12 maps for two pairs and 24 for one triple.

For each prime and projected residue pair a bit mask records which maps attain it on at least one local quadruple. A fixed tuple of factors and coefficients needs a **single map** surviving all 48 primes. The sieve intersects the masks. Permitting extra combinations of maps and tuples can only weaken this test.

The implementation packs an integer pair as $x+4096y$. With at most six coefficients of magnitude one and $m\le255$, both coordinates of a dot product have absolute value at most $6(m-1)$. Adding $6m$ to each gives two nonnegative coordinates smaller than 4096. There is no carry. Products in the enumeration bound use signed 128-bit arithmetic. The stored product before recursion fits in a signed 64-bit integer, checked at each extension.

## 4. Result and checks

The computation used 480,703 primitive Gaussian integers of 354,175 distinct norms. For each tuple the last column counts coefficient tuples after the indicated symmetries, with all projection maps tested together.

| $k$ | Factor tuples | Two-pair coefficients | Triple coefficients | Tests |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 462,653,488 | 6 | 2 | 3,701,227,904 |
| 3 | 4,932,974,083 | 42 | 16 | 286,112,496,814 |
| 4 | 8,427,423,555 | 204 | 72 | 2,325,968,901,180 |
| 5 | 3,891,623,086 | 720 | 240 | 3,735,958,162,560 |
| 6 | 579,959,322 | 1,440 | 480 | 1,113,521,898,240 |

There were **zero survivors** in 7,465,262,686,698 tests. No bound on the sizes of the omitted factors was used to reject a tuple.

The [Python verifier](../code/coprime_projection/verify.py) expands the symmetry orbits, checks that each possible omitted pair is covered, and independently recomputes the forbidden primes, logarithm tables and every projection mask from the actual two offsets. There are 264,076 local quadruples and 2,967,140 mask cells. The [independent tuple count](../code/coprime_projection/independent.cpp) uses integer norms with multiplicity $2^{\omega(n)-1}$ for primitive representations. Indeed each prime power chooses one of two conjugate prime factors, with simultaneous conjugation identifying two choices. It gives the same counts in all five rows. These are consistency checks on a finite computation, not a formal proof certificate.

## Reproduction

From the repository root, use GNU C++20 with OpenMP and Python 3. The reference run used GCC 15.2. Keep assertions enabled.

```sh
cd code/coprime_projection
g++ -O3 -std=c++20 -march=native -fopenmp check_coprime_projection.cpp -o cp_check
g++ -O3 -std=c++20 -march=native -fopenmp dump.cpp -o dump
g++ -O3 -std=c++20 -march=native -fopenmp independent.cpp -o independent
./dump | python3 verify.py
./independent 22 > counts22.log
./cp_check 22 48 > one-run.out
python3 verify_counts.py counts22.log one-run.out
```

The first search argument is the base-10 exponent of the bound on the residual product times the square of the largest remaining norm. The second is the number of auxiliary primes. For a short test use `./cp_check 14 48`. For the reported split run, replace the last two lines by

```sh
mkdir -p logs
for i in $(seq 0 63)
do
    ./cp_check 22 48 64 "$i" > "logs/$i.done" || exit 1
done
python3 verify_counts.py counts22.log logs/*.done
```

The last two arguments specify the number of parts and a zero-based index. They partition the ordered work blocks by their index modulo the number of parts. For exponent 22 there were 7,378,997 blocks. A 16-part run at exponent 14 agreed with an unpartitioned run. The published [counts by part](../code/coprime_projection/parts.tsv) give the number of factor tuples for each $k$ and the number of survivors.
