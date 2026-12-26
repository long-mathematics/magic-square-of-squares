# Audit of the fourfold sign and prime counts

26 December 2026 · [Working proof](../notes/fourfold.md) · [Independent calculations](../code/check_fourfold.py)

I checked the argument by a second derivation and independently implemented the finite enumerations. The same AI system wrote and audited the note. There was no separate referee, human review or formal verification. The checks below exercise necessary conditions. They do not establish the existence or nonexistence of a grid.

## What is proved at which level

| Claim | Inputs and limitations |
|---|---|
| Formulas (2), (3), (4) and the three-way alternative in §6 | At every height, retaining the measured quantities $D,J$ or $S_0$ where stated. The inputs are elementary and include the earlier joint test. |
| Inequality (6) and the elliptic refinement (7) | Surface intersection theory, fixed divisor heights and Riemann–Roch. For each tolerance there is a proper exceptional equation and a height cutoff. No numerical equation or cutoff is supplied. |
| Formula (1) with $\mathcal R$ | Same geometric qualification. No sharp $abc$ or marked-line inequality is assumed. |
| Five-prime sign concentration | The same qualification and sharp four-term $abc$ to force $D=o(H)$. |
| Exponents for the ordinary radical | Also require the sharp marked-line bound to force $J=o(H)$. All qualifications on heights and exceptional equations remain. |

The geometric exceptional set is additional to the pullbacks in the [previous calculation](joint-radical.md). Its degree is not covered by the $56N$ estimate for those pullbacks. In light of the existing general finiteness argument, an asymptotic statement alone cannot certify any exclusion below an unknown cutoff. The point of these calculations is the finite alternatives and the explicit dependence between necessary conditions using fewer inputs.

## Adversarial checks

1. **Zero and fractional rows.** The signs define eight bins only after quotienting by simultaneous negation. An edge midpoint has two different endpoints of opposite parity. It is invalid to round it to a vertex or discard a simple prime whose step valuation is exactly two. I reconstructed the two endpoint weights and tested each even character and the independent absolute-value identity. The factor in the height is $k$, from orders $2k$ weighted by one half at a split prime. A distribution giving equal weight to the four vertices of one parity makes all six pair moments zero and $|T|=H$. This falsifies a deduction of fourfold balance from pairwise balance alone.
2. **Orbit sizes.** For each of two split residue fields the script locates every triple intersection directly from the nine forms. It extracts all projective roots above it and acts on them by the sign changes for $\mathrm i$ and $\sqrt2$. This is the action of the characteristic-zero square classes on the labels, not a claim that the finite-field Frobenius generates a group of order four. At a central diagonal, killing only the $\mathrm i$ action would double the claimed weight and invalidate the count. Only the axial nodes have 16 orbits. The 256 smooth signed points used for the common divisor are a different set from the 256 nodes.
3. **Local orders.** A triple is resolved by blowing up its three zero roots. For the common divisor the blowup coordinates are signed differences of normalized roots. At 2 the sign congruence can lose one power, as witnessed by $3^2\equiv1\pmod8$ but $3\not\equiv\pm1\pmod8$. The loss is bounded for the one dyadic place. No other collision set counts 2 or 3. For outer nodes the proof uses a lower bound on the divisor height, since real proximity can add to it.
4. **Intersection signs.** Independently eliminating the conic rows of the intersection matrix gives diagonal $-4$ and off-diagonal $2$ for adjacent vertices, zero for other distinct vertices, on the 16 strict branches after orthogonal projection. The eigenvalue on a character of size $s$ is $-4+2(4-2s)=4-4s$. Multiplication by the squared character length 16 gives $-64$ and $-192$ for sizes 2 and 4. Dividing by $64$ and dualizing yields coefficients $1$ and $1/3$. The node coefficients are likewise reciprocals, so the smaller Galois orbits are more restrictive. The computational check instead builds all 128 boundary conics and multiplies out the original form.
5. **Relations and rank.** On each conic at most one abscissa pencil has a base point before resolution. The other maps are constant on each connected component above that conic. For strict boundary curves and two different steps, one needs the whole pullback when using a deck involution. On a single sheet cancellation need not hold. The elliptic enhancement is unnecessary for the 200-prime assertion. It forces the stated mixed distribution by the equality case of the Gram estimate. It gives no relation in the independent case.
6. **Two corrections during the audit.** The last certificate in §2 has a surplus of $10W_C/16$. The proof now records its sign. In the five-prime conclusion a fifth prime may share one majority class, so the quarter weight refers to a class total. Both corrections preserve the inequalities. The support check enumerates subsets of distinct bins and edges. Repetitions only use additional primes, and the quantitative proof counts those primes separately.
7. **Threshold and quantifiers.** Solving the five tight equations and the transposed system over the rationals gives independent certificates for both the constant and its $\sqrt2$ coefficient. The square of $(268+20\sqrt2)/21$ is about $199.05753$. A count of 199 therefore forces a positive gap before tolerances. Separate minimization over integer orbit counts also gives 200. The minima of 21 simple center hits and 142 common primes are separate necessary conditions in the limiting regime. The program does not assume that all minima are achieved by the same vector. The four groups used in (8) are disjoint, and a prime dividing all steps counts once. No large lower bound on the number of repeated primes follows without the near-equality hypothesis.

## Reproduction

From the repository root run the following with assertions enabled. The new script uses only Python 3.10 or newer and its standard library. The older pullback test uses SymPy.

```sh
python3 -B code/check_fourfold.py
python3 -B code/check_joint_radical.py
python3 -B code/four_term_pullback.py --self-test
python3 -B code/check_rank_strata.py
```

The new run passed 25,344 interpolated weight and height cases, the boundary incidence and Gram tests modulo 97 and 193, ten prime-power sign lifts and 55,454 supports of size one to five. The minima were $21,142,200$ in the order above. The earlier runs passed as well, including 336 center equality cases, seven pullback tests on trial polynomials and 28 distinct pairing characters. No universal exceptional polynomial was evaluated.

## Priority and scope

I searched for Gaussian rank, common-center phases, prime support, sign and Hadamard patterns, coupled radicals and recent finiteness results. I compared the following material.

* [Auel and Singer](https://arxiv.org/abs/2609.09351) study the signed surface and its resolution. [Carlson](https://aixiv.online/abs/2612.02329v2) classifies the low-genus curves. The surface, its nodes and boundary curves are prior work.
* [Dzoba's rank paper](https://www.alphaxiv.org/abs/2612.low-genus-curves-rank-magic-squares-of-squares) and the source at commit [6d8c412](https://github.com/dzoba/magic-squares/tree/6d8c412d036a9f320d82308a0896311c30f1a512/squares-of-squares) are particularly close. [B46, S130](https://github.com/dzoba/magic-squares/blob/6d8c412d036a9f320d82308a0896311c30f1a512/squares-of-squares/ancillary/B/B46-sol2-denom-s-AXIAL-GRAM-POSITIVE-CONE.md) gives the six-mark and gcd inequality. [B62, S119](https://github.com/dzoba/magic-squares/blob/6d8c412d036a9f320d82308a0896311c30f1a512/squares-of-squares/ancillary/B/B62-sol2-denom-s-MIXED-GRAM-RIGIDITY.md) gives the mixed projector and a four-class sign law for opposite spacing. [B56, S44](https://github.com/dzoba/magic-squares/blob/6d8c412d036a9f320d82308a0896311c30f1a512/squares-of-squares/ancillary/B/B56-sol2-denom-s-GAUSSIAN-RANK-THREE-EXPONENTS.md) treats Gaussian rank three. [B67, S131](https://github.com/dzoba/magic-squares/blob/6d8c412d036a9f320d82308a0896311c30f1a512/squares-of-squares/ancillary/B/B67-sol2-denom-s-TWO-POINT-ELLIPTIC-GCD-CRITERION.md) treats elliptic gcds. The eight classes here concern the four Gaussian signs at primes of the center. We take $H$ to be the log of the central root.
* [Bąk](https://aixiv.online/abs/2612.02222) studies the two directional ranks. [Schwarz's project](https://github.com/uwe-schwarz/magic-squares-of-squares) includes Gaussian local exponents and prime support. The [earlier project notes](../RESEARCH.md) already treat valuations, quartic reciprocity, sign directions, the eight-mark estimate, the signed boundary distribution in phase rank three and the basic joint radical bound.
* [Long](https://hexagonmath.org/2612.01455v1) and [Lavault](https://hexagonmath.org/2612.08411v1) concern general finiteness. For Lavault I relied on the [previous project review](rank-strata.md) since the landing page and PDF did not reopen in this search. No result from that preprint is used here. The [sharp higher statement](https://math.mit.edu/~drew/abc/index.html) and [marked-line sources](joint-radical.md) are used only in the explicitly qualified consequences. I did not replay the external Lean developments.

I did not locate the same joint orbit and fourfold inequality, repeated-prime threshold or five-prime alternative in these comparisons. This is a scoped priority check and makes no first-discovery claim.
