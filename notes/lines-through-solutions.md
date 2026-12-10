# Every line through a valid square lifts to genus at least 49

**8 December 2026.** This observation combines the parity of primitive roots with the line arrangement in [Auel–Singer](https://arxiv.org/pdf/2609.09351) and the covering method of [Carlson, §5](https://aixiv.online/pdf/2612.02329). It does not require the recent all-curves classification.

## Statement

Use projective coordinates $(E:A:B)$ for the plane of entries $E+iA+jB$, with $`i,j\in\{-1,0,1\}`$. Let $P$ represent a square of nine distinct positive rational squares. On **every** projective line through $P$, each geometric component of the inverse image under coordinatewise squaring has normalization of genus **49, 129 or 321**. In particular, no such line can support infinitely many inequivalent rational solutions.

## Proof

Clear denominators in the roots and divide by their gcd. By [parity](gaussian-descent.md), at $P$ the coordinate $E$ is odd and both $A,B$ are multiples of 8.

The nine cell lines $E+iA+jB=0$ have 20 distinct intersection points. Consider any such point $Q$. Its coordinates $(A_Q,B_Q)$ are proportional to $(j-j',i'-i)$ for the two meeting lines, up to overall sign. Reduce this pair to coprime integers. The remaining coordinate $E_Q=-iA_Q-jB_Q$ is then integral. Each of $|A_Q|,|B_Q|$ is at most two, and they cannot both be two.

For any two different intersection points $Q,R$, a line joining them has integer equation $hE+uA+vB=0$, where $h=A_Q B_R-B_Q A_R$. Thus $|h|\le5$, since the largest possible absolute coordinates are 2 and 1 in either order. If this line passed through $P$, reduction modulo 8 would give $8\mid h$, hence $h=0$. But then the line contains $(1:0:0)$ and $Q$. It is exactly the equality line $(i-i')A+(j-j')B=0$ of two entries, since that line contains both points. This contradicts distinctness at $P$.

Therefore a line through $P$ meets at most one vertex of the arrangement. It cannot be a cell line. The nine restricted linear forms have $r=9,8,7$ distinct zeros according as there is no vertex, a double point, or a triple point. Over an algebraic closure, proportional forms differ by squares of constants. The remaining $r-1$ ratios to a reference form are independent modulo squares, by their valuations at their own zeros. On each connected component the cover of the line has degree $2^{r-1}$ and ramification index two at exactly those $r$ points. Riemann–Hurwitz gives

$$
2g-2=2^{r-1}(-2+r/2),\qquad g=1+2^{r-3}(r-4).
$$

The resulting genera are 321, 129 and 49. Faltings' theorem on the normalizations gives finiteness on each fixed rational line. One can extend the field finitely to define all components. Singular points contribute only finitely many more points. A line containing two distinct rational points is already rational.

## Implications for a transformation

Any infinite construction must escape every fixed finite union of lines in the entry plane. For example, holding $A/B$ fixed, holding $A/E$ fixed, or preserving any one rational linear relation among $E,A,B$ cannot generate infinitely many primitive solutions up to symmetry. For a fixed nondegenerate $A/B$, the line passes through $(1:0:0)$, the common point of the equality lines. It contains no cell-line vertex if it passes through a valid square, because any such vertex together with $(1:0:0)$ would force a collision. Thus that case has genus 321.

There are infinitely many lines through a point. Finiteness on each line supplies no bound on the number of solutions over all lines and does not produce a smaller square.

## Finite check

The [arrangement script](../code/audit_btva.py) independently enumerates the 69 distinct joins of pairs of vertices. Their primitive $E$-coefficients have absolute value at most five. The eight joins for which this coefficient vanishes are exactly the eight distinct collision lines.
