# Audit of the joint radical inequality

26 December 2026 · [Proof](../notes/joint-radical.md) · [Local and integer tests](../code/check_joint_radical.py) · [Polynomial conversion](../code/four_term_pullback.py)

## Findings

The revised proof passed a second algebraic derivation of the local counts, an exact check of the elimination and independent computational checks of the underlying identities. The same AI system conducted the proof and audit. There was no separate human or agent referee and no formal verification of these deductions. The scope of the audit is the working argument in this commit.

**One material correction.** A preliminary count removed a prime from the radical when the order of its step equaled the order of the center entry. This was wrong. In the matching orientation the four orders, sorted, are $0,0,0,4k$. The prime remains in the radical even though it contributes no height at that place. The final proof keeps the weights $W_A,W_C$, adds a second five-cell test and proves the exponent $64/21$. The $7/2$ exponent requires negligible simple center overlap under this argument. The rank argument was rederived using a kernel vector, allowing one zero coordinate on a simple row.

| Check | Outcome and scope |
|---|---|
| Joint finite inequality | The sum of separate radical counts must lose three copies of the radical of the common step divisor. The reduced slope controls that loss. No external height theorem is used. |
| Rank-deficient alternative | The first six rows of the table suffice. The diagonal pair has coefficient 2 and misses the extra dyadic saving. Counting that saving on all six pairs would be unjustified. |
| Asymptotic claims | Require the sharp four-term estimate. The joint exponent and slope bound also use the marked-line inequality. The pullbacks can exclude curves. No grid has been eliminated solely by bounding it above by an unspecified constant. |
| Computable equation | The separate minimal-exception theorem concerns equations at rational slopes. The code converts a given equation. It does not supply the source equation, the height constant or its rational points. |

## Independent derivations and attempts to falsify the estimates

1. At an ordinary split center prime write the two ordered pairs of valuations as $(2k,-2k)$ up to order. Subtracting opposite-order entries gives two poles of depth $2k$. For matching orders, the ratio of the two differences has order $\pm4k$ and their sum has order $v_p(t)-2k$. This independently gives the two orders in the proof, including the equality case above. The identity for $1-a/c$ uses the loss at **both** conjugate primes with weight one half. Its positive finite part is $h(a/c)+\log|1-a/c|$. Using the opposite sign on the archimedean term would invalidate (7).
2. At noncenter primes one has a quadratic with common trace parameter $f(a)$. Both residue choices occur at a repeated root precisely over a zero cell. A prime dividing both axial steps has no such zero cell. A diagonal prime can kill one isolated corner without being a double prime. We tested the four zero patterns for the double primes and simple center collisions separately. In the content estimate two selected zeros contribute at most half the total order, while a third selected zero costs up to half the minimum order.
3. For the rank bound the diagonal deficits can total $H$. Small off-diagonal entries alone would allow a coordinate kernel. With a kernel of largest normalized coordinate $x$, the small-$x$ proof uses $3x^2-4x+1=(1-x)(1-3x)$. For $x\ge1/3$, every simple zero of the first coordinate requires the same three-term signed relation on the other coordinates. With three positive coefficients one must equal the sum of the other two. With two positives they must be equal, and with one positive no assignment works. A kernel with only the first coordinate nonzero would require a Gaussian unit in that slot. Thus no case has been discarded by assuming all coordinates are nonzero.
4. A separate linear optimization over the zero patterns led to weights $7,4,6$ on the first three constraints in (12). The exact combination divided by 21 has coefficients $(3,-1,-23/21,-2/3,-2/3)$ on $(B,A,C,W_A,W_C)$. Dropping $2C/21$ weakens the lower bound. The equality witness in the proof checks the limit of this elimination. The second combination divided by 16 has coefficients $(3,-1,-1,-1/4,-7/8)$, giving the stated special case when $W_A+W_C=o(H)$.
5. The map to the four-term plane must be dominant, as an inequality with a polynomial exception is silent on configurations contained in that exception. The inverse reconstruction uses the last ratio for $b^2$ and the first for $ac$, followed by a quadratic for $a$. The sign norm in Section 6 includes both roots for each phase. Only after multiplying all eight conjugates can one replace all root squares and obtain a rational equation.

## Reproduction

Run from the repository root with Python 3.10 or later. The second check also uses SymPy.

```sh
python3 -B code/check_joint_radical.py
python3 -B code/four_term_pullback.py --self-test
```

The first run enumerated 1,448 zero patterns with multiplicities and 4,824 finite-residue cases for the two orientations, including 128 doubles. It lifted the three opposite pairs of a row modulo $17^{32}$ and $41^{32}$, checking 9,744 choices covering the four ranges of $v_p(t)$ relative to $2k$. The 336 equality cases retain the radical prime. It also tested 16,256 dyadic cases, 68,625 archimedean estimates on integer configurations, 324 annihilated sign triples and the exact rational combinations. The checks impose local or partial conditions. They do not test a complete proper grid, and the archimedean tests need no square condition.

The second run tested all seven maps using the identities for the sum of the first two entries and the negative of the fourth. It independently evaluated the eight sign choices over the split field modulo 97 for a linear polynomial, and exercised a rational quadratic input. These are test polynomials. No actual universal exceptional polynomial was computed.

## Scope of the priority search

Searches included public preprint indexes and the project repositories of Long, Dzoba and Schwarz for magic squares of squares, Gaussian rank, prime support, center powers, radical bounds, sharp higher $abc$ and marked-line heights. This is a scoped search. No first-discovery claim is made.

* [Dzoba's rank paper](https://www.alphaxiv.org/abs/2612.low-genus-curves-rank-magic-squares-of-squares) and [B56, S44](https://github.com/dzoba/magic-squares/blob/6d8c412d036a9f320d82308a0896311c30f1a512/squares-of-squares/ancillary/B/B56-sol2-denom-s-GAUSSIAN-RANK-THREE-EXPONENTS.md) already address phase rank three and the mass on large denominators. [Schwarz's project](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/main/research/prime-support/hourglass-sunit.md) studies Gaussian and prime-support restrictions on three offsets. [Bąk](https://aixiv.online/abs/2612.02222) concerns marked elliptic rank, which is a different rank condition.
* The earlier [endpoint argument](../notes/rational-points.md), [Gaussian measure](../notes/gaussian-section.md) and [mixed-rank radical calculation](../notes/gaussian-spacing.pdf) are prior project work. Combining the concentration bound at width one with (5) would already give an asymptotic rank restriction, with an additional geometric exception. Section 2 gives a numerical four-term alternative at every height directly from the kernel.
* [Long's exceptional equations](https://hexagonmath.org/2612.01455v1), [Carlson's classification](https://aixiv.online/abs/2612.02329v2) and the [prior repository review of Lavault](rank-strata.md) set the general finiteness context. No new claim of general finiteness is intended. These results do not make a computable exceptional equation automatically small enough for the degree-seven criterion.
* The relevant external statements are OpenAI's [sharp higher theorem](https://math.mit.edu/~drew/abc/index.html), the [minimal-exception definitions and theorem](https://math.mit.edu/~drew/abc/logs/MinimalFourTermException.lean), and Sernau's [sharp Mordell statement](https://github.com/lsernau/abc-lean/blob/6b1a33c1a329/src/Theorems/SharpMordell.lean) and [genus-zero interpretation](https://github.com/lsernau/abc-lean/blob/6b1a33c1a329/src/New/Curves/SharpMordell/Main.lean). See also [the verification record](https://math.mit.edu/~drew/abc-lean/). The Lean developments were not replayed here.

I found no matching statement of the fourteen-tuple joint test, the four-term $10/9$ alternative for Gaussian dependence, or the $64/21$ bound with each shared prime counted once in these sources.
