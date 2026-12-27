# Disconnected reductions at five

27 December 2026 · AI-assisted research note · Unrefereed

[Theorem 5 of the boundary draft](boundary-ties.tex) excludes, in genus at most one, configurations whose aligned ratios are units at a place above 5 and whose reduced cancellation graphs are all connected. This note examines what survives when the reduced graphs are disconnected. The immediate target is the case where every ratio is a unit and every reduced graph is edgeless. **That case remains open.** The results below show why local arguments cannot settle it and isolate what a global argument must supply.

* **Local data at 5.** In residue degree three the 24 edgeless unit rows all carry aligned cancellations. From residue degree four on, edgeless unit rows with no cancellation of any kind are abundant: 416 per row in degree four and 1,000,752 per row in degree six. No argument local at the marks can finish the edgeless case.
* **Degree-one places.** Among split primes $p<1500$, a degree-one place above $p$ at which all four ratios are units is impossible for $p\in\{5,13,17,41,89,233\}$. For $p=97$ it forces a connected reduced graph, so Theorem 5 applies when every mark has such a place.
* **Without connectivity.** At $p=5$, a genus-one active vertex whose attachment magnitudes are all divisible by 5 carries a constant signed ratio and sees at most eight of the sixteen directions. Aligned cancellations give first-order conditions analogous to edges. For the degree-three data, no combination of them yields a quadratic differential regular at all three conjugate points.
* **Pairs in genus zero.** The genus-zero argument needs only that slots 1 and 2 lie in one reduced component, as the draft notes. For each of the other five pairs it fails exactly at edge values of the ratio, where both tests through the pair become identically square.

## 1. Setting

Use §§7–9 of the boundary draft. Fix a place over $p\ge5$ at which all $U_j$ are units at every geometric mark, on a curve of genus at most one with all sixteen directions. The reduction to residue curves at the start of the proof of Theorem 5 does not use connectivity. All four $|h_j|$ agree on the skeleton. The locus $\{h=0\}$ is a subgraph $\Gamma_0$, and each component of its complement carries one oriented row and constant reductions of the aligned ratios. At an active vertex $x\in\Gamma_0$ the reduced $Z_j$ live on the residue curve $Y_x$. Their divisors are supported on the attachment points $y$, with orders $s^{(y)}_jm_y$, and the sixteen square equations hold on $Y_x$. After extracting a common power of Frobenius, write $\omega_j=d\log W_j$. Let $a_x$ count the attachment points with $p\nmid m_y$.

## 2. Local data at 5

Normalize $V_1=1$ with $s_1=+1$ and take $V_j\in s_j(\mathbf F_q^\times)^4$. Impose the twelve one-flip tests and the four aligned products, all as squares with zero allowed. The table counts tuples per row before quotienting by Frobenius, as in the [zero-counting draft](zero-counting.md#3-the-first-residue-field-beyond-the-sign-test-at-5).

| $q$ | Surviving tuples per row | Edgeless | Edgeless, no aligned cancellation |
|---:|---:|---:|---:|
| 5 | 0 | 0 | 0 |
| 25 | 8 | 0 | 0 |
| 125 | 0 or 6 (24 in all) | 0 or 6 | 0 |
| 625 | 1,896 | 578 | 416 |
| 3,125 | 8,770 or 12,290 | 8,170 or 11,505 | 7,350 or 10,485 |
| 15,625 | 1,140,656 | 1,030,248 | 1,000,752 |

The last column excludes vanishing sums $\sum\lambda_tV_t$ and $\sum\lambda_t/V_t$ alike. Part of the abundance is structural. When $q=p^{2k}$, every element of $\mathbf F_{p^k}$ is a square in $\mathbf F_q$, so all tuples with entries in $\mathbf F_{p^k}$ survive: $12^3=1{,}728$ per row at $q=625$ and $62^3=238{,}328$ per row at $q=15{,}625$. The rest survive at roughly the rate of sixteen independent square conditions: $902{,}328$ further tuples per row at $q=15{,}625$, against $3906^3/2^{16}\approx909{,}300$. In degree three all survivors have a vanishing aligned sum, as the draft found.

**The order-35 example.** Its reductions at 5 have order 7 and lie in $\mathbf F_{5^6}$. There every reduced graph is edgeless and no aligned sum vanishes. For every row and every choice of the reduction of $\zeta$, only 7 to 9 of the sixteen tests are squares in $\mathbf F_{5^6}$. A mark carrying these data therefore has residue degree at least 12 at every place above 5. Above 7 the same count, 8 to 12 squares in $\mathbf F_{7^4}$, forces residue degree at least 4 over $\mathbf F_{49}$.

## 3. Degree-one places at other primes

The same enumeration over $\mathbf F_p$, for the 116 split primes $5\le p<1500$, sorts them as follows.

| Unit rows over $\mathbf F_p$ | Primes |
|---|---|
| None | 5, 13, 17, 41, 89, 233 |
| All connected | 97 |
| All with an edge, some disconnected | 73 (64 of 256), 281 (all 32) |
| Some edgeless | the other 107 |

The first row extends the cases 5 and 13 of §6 of the draft, under the all-unit hypothesis: no mark has a degree-one place above these primes at which all four ratios are units. Suppose all $U_j$ are units at a place over 97 and every mark has a degree-one place there. Then Theorem 5 applies, so genus zero is excluded and genus one forces $97\mid n$. These are statements about single marks.

## 4. What survives without connectivity

**Proposition 1.** Take $p=5$ and let $x$ be an active vertex with $g(Y_x)=1$ and $a_x=0$. Then there are slots $j\ne k$ and signs $e_j,e_k$ such that $W_j^{e_j}/W_k^{e_k}$ reduces to a constant on $Y_x$. Every row attached at $x$ satisfies $s_js_k=e_je_k$, so at most eight of the sixteen directions attach at $x$. In particular such a vertex cannot be the only active vertex.

*Proof.* With $a_x=0$ every $\omega_t$ is regular, so $\omega_t=c_t\Omega$. By the Cartier argument in the last paragraph of §9 of the draft, the $c_t$ are $\mathbf F_5$-multiples of one constant. As $\mathbf F_5$ has three classes up to sign, two of the $\omega_t$ agree up to sign. The count (6) of §8 applies with $a=0$. If $b>0$, a usable sign exists because the $\omega_t$ are not all zero, and $N\le 8b/5<4b\le N$. Hence $b=0$. Then $W_j^{e_j}/W_k^{e_k}$ has trivial divisor and zero logarithmic differential, so it is constant, and no attachment point has opposite orders. $\square$

The proof is the last step of §9 of the draft with the connectivity hypothesis removed. Connectivity was used there only to make $x$ the unique active vertex.

**Lemma 2 (triple edges).** At an attachment point $y$ of row $s$, suppose a reduced aligned sum $\sum_{t\in T}\lambda_tV_t$ vanishes while $\sum_{t\in T}\lambda_t/V_t$ does not. Then the differential

$$
 \eta_y=\sum_{t\in T}\lambda_tV_t\,s_t\omega_t,
$$

with the constant coefficients taken at $y$, is regular at $y$ and vanishes there. The same holds with $V_t$ replaced by $1/V_t$ when the reciprocal sum vanishes instead.

*Proof.* In the aligned test, $G=T_1^{-1}\sum_tc_tA_t$, where $T_1=W_1^{s_1}$, $A_t=W_1^{s_1}/W_t^{s_t}$ and $c_tU_t=\lambda_tV_t$, and $F$ has leading coefficient $\sum\lambda_t/V_t\ne0$. The order of $FG$ at $y$ equals the order of $\sum c_tA_t$, so it is even and at least 2. Differentiating, $\sum_t\lambda_tV_t\,d\log A_t$ vanishes at $y$. Since $d\log A_t=s_1\omega_1-s_t\omega_t$ and $\sum_t\lambda_tV_t=0$, this differential equals $-\eta_y$. $\square$

For an edge $jk$ the analogous statement is that $s_j\omega_j-s_k\omega_k$ vanishes at $y$. Its coefficient vector does not depend on the data at $y$, which is why edges add up to the global regularity of $\omega_j^2-\omega_k^2$. For a triple edge the vector $(\lambda_tV_t)$ changes with the point. When $p\nmid m_y$, a quadratic differential $\sum a_t\omega_t^2$ with $\sum a_t=0$ is regular at $y$ exactly when $\sum_{t\ge2}a_t\,d\log A_t(y)=0$; when $p\mid m_y$ it is regular there automatically. The conditions of Lemma 2 force this only for $(a_2,a_3,a_4)$ in the span of the triple-edge vectors at $y$.

**Proposition 3.** For each of the four rows with degree-three edgeless data and each of the two Frobenius orbits of surviving tuples, the spans at the three conjugate points intersect in zero, over every extension of $\mathbf F_{125}$. Thus if the three conjugate data occur at attachment points of one vertex, the triple-edge conditions make no nonzero sum-zero combination $\sum a_t\omega_t^2$ regular at all three.

This is a finite computation in [check_disconnected.py](../code/check_disconnected.py). One orbit in each row has one vanishing aligned sum, with spans of dimension one. The other has all four vanishing, with spans of dimension two.

**Pairs in genus zero.** At a rational active vertex, the argument of §9 uses a pair $jk$ connected at every attachment point to get $\omega_j=\pm\omega_k$. The first paragraph of §9, valid for every pair, then gives $b=0$, so $W_j^{e_j}/W_k^{e_k}=r$ is constant. It finishes with a triple through $jk$ whose constant product $PQ=(\alpha^2+\beta^2+\alpha\beta(r+1/r))/\gamma^2$ avoids $\{0,1\}$. For pair 12 the two products sum to 4, so one avoids $\{0,1\}$ in characteristic at least 5. For every other pair both products lie in $\{0,1\}$ at one value of $e_je_k(r+1/r)$, or two values for pair 34. These are exactly the edge values of the ratio, and the same holds in characteristic 5.

| Pair | 13 | 14 | 23 | 24 | 34 |
|---|---|---|---|---|---|
| Bad $e_je_k(r+1/r)$ | $2$ | $2$ | $2$ | $-2$ | $\pm2$ |

At these values both tests through the pair are identically squares on $Y_x$, so they carry no information. The genus-zero criterion therefore extends from pair 12 to another pair only after the degenerate identity is excluded separately.

## 5. Status

Under the unit hypothesis at 5 with edgeless reduced data, the obstruction must come from one of three kinds of active vertex:

1. rational vertices, where $a_x>0$ automatically;
2. genus-one vertices with $a_x>0$;
3. genus-one vertices with $a_x=0$ that see at most eight directions.

On their residue curves, edgeless data supply no differential relation, and residue degree four already admits edgeless data without cancellation. What is needed is a zero count for the sixteen tests on the residue curve. This is the characteristic-five form of the [global zero count](zero-count-limits.md), with two new features: attachment multiplicities $m_y>1$ and $p$-th powers.

## Reproduction

From the repository root:

```sh
gcc -O3 -o unit_rows code/unit_rows.c
for f in 1 2 3 4 5 6; do ./unit_rows 5 $f; done
for p in 13 17 41 73 89 97 233 281; do ./unit_rows $p 1; done
python3 -B code/check_disconnected.py
python3 -B code/audit_boundary_ties.py
```

The C program builds $\mathbf F_q$ from its own modulus search and Zech logarithms, and the case $q=15625$ takes about four minutes. The Python checks use SymPy. The audit script contains the order-35 reductions at 5 and 7 and an independent $\mathbf F_{125}$ enumeration.

[Global zero count](zero-count-limits.md) · [Boundary draft](boundary-ties.pdf) · [Audit](../audits/boundary-ties.md)
