# Searching by the two edge offsets

**12 December 2026 · Proposed computer-assisted proof, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [Source and checks](../code/edge_sieve/)

**Result.** A magic square of nine distinct positive integer squares must have center root and center entry satisfying

$$
e>2\cdot10^{15},\qquad e^2>4\cdot10^{30}.
$$

The search starts at one. It is independent of the [MagicNumbers search by Ofer Tiber Labs](https://labs.ofertiber.com/magic-square/research), which reports the exclusion through center root $10^{15}$. There is no coprimality condition on individual opposite pairs. We can assume the entire grid is primitive since removing a common divisor from its roots decreases the center root.

## 1. Generate the edges

Write $E=e^2$. The entries are $E$, $E\pm a$, $E\pm b$, $E\pm c$ and $E\pm d$ with $c=a+b$, $d=a-b$. All four absolute offsets must be distinct and nonzero. Knowing the edge offsets $c,d$ determines the corners. We can negate either edge offset and interchange them since this preserves the set of entries.

The [Gaussian encoding](gaussian-descent.md#2-the-gaussian-encoding) shows that all primes of $e$ split in the Gaussian integers. For each offset $j$, take the signed odd roots $X_j,Y_j$ of $E+j,E-j$ to be 1 modulo 4. Write

$$
z_j=(X_j+Y_j)/2+i(X_j-Y_j)/2,\qquad N(z_j)=E .
$$

For $p^k\parallel e$ choose $\pi_p=x+iy$ of norm $p$ with $x$ positive odd and $y$ positive even. Then

$$
z_j^2/E=\prod_{p\mid e}\Phi(\pi_p)^{n_{pj}},\qquad
\Phi(\pi)=(\pi/\bar{\pi})^2,\qquad |n_{pj}|\le k.
$$

Indeed the exponents of $`\pi_p,\bar{\pi}_p`$ in $z_j$ are $`k+n_{pj},k-n_{pj}`$. Its real part is odd, so the remaining unit is a sign before squaring. The imaginary part of $z_j^2/E$ is $j/E$. In particular each edge is specified by an exponent vector. Distinct vectors up to negation give distinct absolute offsets. For equality the two rational phases, each with real part 1 modulo 4 at 2, would have to be equal or conjugate. Unique factorization then recovers the vectors up to negation.

At most one of the four offsets is divisible by $p$, since any two would force all the roots to vanish modulo $p$. Divisibility is equivalent to $|n_{pj}|\lt k$. For each $p$ we therefore take

$$
\max(|n_{pc}|,|n_{pd}|)=k .
$$

We use two additional elementary bounds.

* Every prime power $P=p^k\parallel e$ satisfies $P\lt 2K$ where $K=e/P$. Indeed choose three offsets with extreme exponents and align their squared encodings as $\pi_p^{4k}W_j$ by replacing some $z_j^2$ by $-\bar z_j^2$. For their three-term linear relation $H$, we get $H(W)=h\bar{\pi}_p^{4k}$ with $h$ a nonzero integer and $|h|P^2<4K^2$. See the [aligned triple argument](rank-three-one-direction.md#1-two-groups-with-aligned-triples) and its [nonvanishing proof](gaussian-descent.md#3-obstruction-to-deleting-a-common-layer). Thus $P^2<2e$. A single prime power is impossible, and $e=1$ supplies no positive distinct pairs.
* A nonextreme edge exponent requires $p\equiv1\bmod 8$ and $p^3\lt 2e$. Indeed if $p$ divides $a\pm b$, both $a$ and $2a$ are nonzero squares modulo $p$, so 2 is a square. Also both roots of that edge pair are divisible by $p$, so the offset has valuation $r\ge2$. The [first-difference bound](prime-bounds.md#edge-proof) gives $p^{k+r}<\sqrt2 e$.

For the requested interval $L\le e\le B$, call a prime **flexible** if $p\equiv1\bmod8$ and $p^3\le2B$. At its power $p^k$ take all $8k$ exponent pairs satisfying the maximum condition. At every other power take just the four pairs $(\pm k,\pm k)$.

## 2. Covering all possible pairs

Order the prime powers by increasing value, with distinct prime bases. The first $g$ powers form a prefix of product $K$. The remaining power $P$ is the largest. Given the prefix with last power $v$, the tail range is exactly

$$
\max(v,\lfloor(L-1)/K\rfloor)\lt P\le\min(\lfloor B/K\rfloor,2K-1).
$$

Testing the largest power suffices for $P^2<2e$. In the [search program](../code/edge_sieve/edge_sieve.cu), `Run::visit` extends a prefix of product $K_0$ by $v$ only when $K_0v^2\le B$. A further prefix extension requires $K_0v^3\le B$. This recursion includes every possible increasing sequence. For efficiency the primary sieve admits tails repeating a prime base from the prefix. The secondary sieve discards such tails.

Let $M$ be the product of the prefix choice counts, and let $\delta=2^{g-1}$. Normalize the tail at $p^k$ by sign changes of the two whole vectors and by exchange. The following table gives the number of prefix assignments **per tail choice**, after excluding a zero vector and two equal vectors up to sign.

| Mode | Tail | Assignments |
| --- | --- | ---: |
| 0 | $(k,k)$ | $M/2-\delta$ |
| 1 | $(0,k)$ at a flexible prime | $M/2-\delta$ if all prefix primes are flexible, otherwise $M/2$ |
| 2 | $(j,k)$ at a flexible prime, $0\lt j\lt k$ | $M$ for each $j$ |

In mode 0 the remaining symmetry exchanges the vectors. Its $2^g$ fixed assignments have equal edges and are removed. In mode 1 the symmetry negates the first vector. Its fixed assignments have a zero edge, possible precisely when every prefix prime is flexible, again giving $2^g$. Mode 2 has trivial stabilizer.

The code stores a digit and a bit for each prefix power. The digit selects an orbit of size two under the remaining involution, or a pair of individually fixed choices. The bit chooses the member. In modes 0 and 1 the first nonfixed digit needs no bit since we choose one orientation for the whole tuple. Fixed choices occur at digit zero when they exist, so the all-fixed assignments are removed by skipping the first $\delta$ numbers when applicable. Mode 2 retains every bit.

## 3. The corner tests

For an auxiliary prime $r\equiv3\bmod4$ the center is a unit. Put $C=c/E$ and $D=d/E$ modulo $r$. All four values

$$
1+(\pm C\pm D)/2
$$

must be squares, including zero. These are precisely the normalized corner entries. We use the 32 primes listed in `primes` in the source. A failure at any one is decisive.

The norm-one subgroup of $\mathbf F_{r^2}^\times$ is cyclic of order $r+1$. Its subgroup of squares has order $2m$ where $m=(r+1)/4$. All the phases are in this latter subgroup. Adding $m$ to one logarithm reverses the corresponding imaginary part, permuting the corner tests. It therefore suffices to store the logarithms modulo $m$ and use a table indexed by the two sums of logarithms.

For the first six primes $m$ is at most 32. For each prefix log pair $(u,v)$, a 32-bit mask stores the answers for all shifts $(u+t,v+t)$ in mode 0 and $(u,v+t)$ in mode 1. The shift $t$ is the tail exponent $k$ times its prime logarithm. Six shifts fit in six 5-bit fields. The CUDA instruction `__funnelshift_r` uses the low five bits of each shift argument. The low bit of its result reads the specified bit of the mask. Mode 2 uses distinct shifts and reads the zero-shift bit at the resulting pair. For survivors the secondary sieve recomputes the assignments and tests the remaining primes with ordinary tables.

Each job is a rectangle of assignment numbers and tail indices. Its width $w$ is a power of two up to 128. Each block covers $w$ assignments and up to $512(128/w)$ tails. Thread $t$ takes assignment index $t\bmod w$ inside the block and runs over tails starting at $\lfloor t/w\rfloor$ with stride $128/w$. The last block on each axis discards the excess indices. The block number modulo the number of blocks along the first axis gives that axis index. The quotient gives the other. Thus each rectangle is covered once.

### Integer bounds

The program supports $B\le10^{16}$. Write $q_j$ for the $j$-th prime congruent to 1 modulo 4. A prefix of length $g$ needs $(q_1\cdots q_g)q_g\le B$. Already at $g=10$ the left side is 90,877,094,771,099,585. Every exponent is at most 11. Each extra unit of exponent at a flexible prime costs at least a factor 17, so $k\le 2^{k-1}$ gives

$$
\log_2 M\le 3g+\left\lfloor\log_{17}\frac{10^{16}}{q_1\cdots q_g q_g}\right\rfloor\le27 .
$$

The last inequality is checked for $1\le g\le9$. For a modulus $m$, even the sum of ten signed log contributions is bounded in absolute value by $110(m-1)$ before reduction. The fixed positive multiples of $m$ in the code suffice. Power comparisons use 64-bit integers or 128-bit products. The square-root cutoff is corrected by integer comparisons. A batch has at most $2^{36}$ primary tests. Counters are 64-bit. A CUDA failure or either output buffer overflowing aborts the run.

## 4. Results and independent checks

The full sieve through $2\cdot10^{15}$ left **zero candidates**. The 23,864 batches contained 1,797,269,335 jobs. The count of distinct pairs below refers to unordered positive absolute edge offsets at the indicated centers. The count does not require that the four corners already be squares.

| Quantity | Count |
| --- | ---: |
| Candidate center roots | 12,286,716,605,499 |
| Primary tests | 1,576,977,092,450,753 |
| Of these, repeated prime bases | 2,116,208,063,104 |
| Distinct candidate edge pairs | 1,574,860,884,387,649 |
| Passed the six primary primes before removing repeated bases | 12,597,068,928 |
| Largest primary output in one batch, capacity 33,554,432 | 7,188,100 |
| Passed all 32 primes with distinct prime bases | 0 |

The [independent count](../code/edge_sieve/count_independent.cpp) obtains the assignment counts by subtracting the fixed assignments before dividing by the orbit sizes. It counts repeated prime bases separately by listing all higher powers of each prefix prime in the allowed tail range. The number of tail choices and total tests agreed with the search in each of 26 rows indexed by the number of prime powers and the tail mode. See the [counts by row](../code/edge_sieve/counts-2e15.txt) and [batch digest](../code/edge_sieve/summary-2e15.txt). After `plan` the columns are the number of powers, mode, tail choices across all prefixes, primary tests, repeated-base choices, repeated-base tests and maximum tests per job.

The [table audit](../code/edge_sieve/audit_edge_sieve.cu) reads the uploaded data back in a separate run. It checks every digit option, enumerates the prime powers again by smallest prime factor and compares each logarithm with direct Gaussian multiplication modulo the auxiliary prime, up to the permitted sign. It checks the local tables by Euler's criterion, each relevant shift bit and the tail indices. It found agreement on 1,256 digit entries, 1,871,605 prime powers, 59,891,360 logarithms, 726,425 local table entries, 184,402 shift bits and 1,875,776 tail choices.

An [independent CPU implementation](../code/edge_sieve/check_edges_integer.cpp) starts with the largest power, multiplies ordinary Gaussian integers and pairs distinct positive integer offsets. It uses no logarithm or shift tables. We shortened the prime list to get nonempty survivor sets. The complete sorted lists of triples $(e,|c|,|d|)$ with the offsets ordered agreed in every case.

| Inclusive center-root interval | Pairs | Primes tested | Survivors |
| --- | ---: | ---: | ---: |
| $1$ to $10^8$ | 19,971,429 | 6 | 57 |
| $1$ to $10^8$ | 19,971,429 | 7 | 4 |
| $5\cdot10^8$ to $10^9$ | 135,267,244 | 6 | 502 |
| $5\cdot10^8$ to $10^9$ | 135,267,244 | 7 | 32 |
| $1$ to $10^9$ | 260,366,469 | 8 | 1 |

These checks address distinct possible errors. They do not constitute a second independent execution of the full sieve or a formal proof certificate.

## Reproduction

The reference run used an NVIDIA RTX 3090, CUDA 13.1 and GNU C++ 15.2 with assertions enabled. Use an appropriate architecture for the target GPU. Python 3.10 or later is needed for the scripts. From the repository root run

```sh
cd code/edge_sieve
nvcc -O3 -std=c++20 -arch=sm_86 edge_sieve.cu -o edge_sieve
nvcc -O3 -std=c++20 -arch=sm_86 audit_edge_sieve.cu -o audit_edge_sieve
g++ -O3 -std=c++20 -march=native -fopenmp count_independent.cpp -o count_independent
g++ -O3 -std=c++20 -march=native check_edges_integer.cpp -o check_edges_integer
bash check_small.sh
B=2000000000000000
./audit_edge_sieve "$B"
./count_independent "$B" > counts
./edge_sieve "$B" > scan.log
python3 verify_log.py "$B" counts scan.log
python3 edge_hits.py < scan.log
```

The [log verifier](../code/edge_sieve/verify_log.py) expects all prefix lengths, consecutive batches starting at zero, the exact plan, consistent cumulative totals and, for the full 32 primes, zero survivors. Its SHA-256 digest is over the six integer fields after `batch`, written in decimal separated by single spaces with a final newline per batch. Wall-clock times are excluded. The [integer decoder](../code/edge_sieve/edge_hits.py) reconstructs all entries of any surviving candidate and tests them for exact squareness.
