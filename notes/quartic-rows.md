# Disconnected rows in the four Gaussian projections

26 December 2026 · AI-assisted research note · Unrefereed

Use the [boundary notation and cancellation graph](cubic-boundary.md#5-a-restriction-in-every-degree-for-curves-carrying-prime-values). Degrees here are over $K=\mathbf Q(\mathrm i)$. Put $F=K(\sqrt2)$ and $M_0=F(\sqrt3)$.

**Results for a quartic residue field $M$.**

* If $\sqrt2\in M$, then $M=M_0$ and the graph is connected. Thus **every disconnected quartic row lies over a field without $\sqrt2$**.
* For a disconnected row, both $E_{\pm1}:y^2=x^3\pm x$ have rank at least two over $M$. Over each quadratic intermediate field at least one of these curves has positive rank.
* For a disconnected row, either the graph has no edges or it has the edge $34$. In the latter case the row supplies five consecutive squares centered at a nonzero fourth power. There are only **finitely many** such rows across all quartic fields. We do not enumerate this finite set. Section 7 gives an exact equivalence for its nonemptiness.

The [full-support example](edgeless-boundary.md) realizes sixteen edgeless rows of equal degree on one high-genus curve. Section 6 gives infinitely many degree-eight tuples with an edge. The exclusion in §3 works in arbitrarily high degree under explicit hypotheses on a subfield. The finiteness in §5 extends to degrees through seven. The arguments use no unproved conjecture. In particular the edgeless quartic case with the required ranks remains open.

## 1. Equations

At a point with orders $s_j=\pm1$ set $W_j=Z_j^2$, $U_j=\operatorname{res}(W_1^{s_1}/W_j^{s_j})$ and $V_j=s_jU_j$. Normalize $(V_j)$ by $V_1$ to $(1,B,C,D)$. These entries are signed fourth powers, hence squares. By [the one-flip tests](norm-curves.md#3-the-four-triples-rule-out-linear-and-quadratic-boundary-points) the following entries must be squares, allowing zero.

| Pair | Tests |
|---|---|
| $12$ | $1+B,\ 1-B$ |
| $34$ | $2(C+D),\ 2(C-D)$ |
| $13$ | $1-C,\ 2-C$ |
| $14$ | $1-D,\ 2-D$ |
| $23$ | $B-C,\ 2B-C$ |
| $24$ | $B+D,\ 2B+D$ |

An edge means at least one entry in the pair vanishes. Signs on the tests themselves do not matter since $\mathrm i\in K$. We count normalized residue data and their choices of signs and roots up to conjugacy. No higher order coefficients of the functions are counted.

## 2. Two simultaneous squares over a quadratic extension of the eighth cyclotomic field

**Lemma.** Suppose $F\subseteq L$, $[L:F]$ is odd and $E_1(L),E_{-1}(L)$ have rank zero. If $[M:L]\le2$ then
$$
 t\in M^\times,\qquad 1+t^4,\ 1-t^4\in M^2
 \quad\Longrightarrow\quad t^8=1.
$$
This includes $L=F$ by the [small elliptic curve calculation](norm-curves.md#weighted-contradiction) and the isomorphism of the two curves over $F$.

**Torsion observation.** For either base $k=K,F$, neither curve gains torsion over any odd-degree extension $L/k$. The 2-power division fields have 2-power degree since all 2-torsion is rational and the kernel of reduction modulo 2 in the matrix group modulo $2^m$ is a 2-group. For an odd prime $\ell$, a point $P$ of order $\ell$ together with $[\mathrm i]P$, where $[\mathrm i](x,y)=(-x,\mathrm i y)$, would either give all $\ell$-torsion or span an eigenline. The first case contradicts the Weil pairing since $[k(\zeta_\ell):k]=\ell-1$ by ramification. In the second case the eigenvalues are distinct, and the eigenline is Galois stable over $k$. The field $k(P)$ is cyclic of odd degree since Galois acts by scalars on the line. Complex conjugation gives the other eigenline over another cyclic odd-degree extension of $k$. Their compositum again contradicts the Weil pairing.

Thus under the lemma's hypotheses $E_{\pm1}(L)=E_{\pm1}(F)$. For $c=\pm1$ write $J_c:y^2=1-c t^4$ with origin $(0,1)$. These are isomorphic to $E_{\pm1}$ over $F$ by the earlier calculation and rotation by an eighth root of unity. Their finite $L$-coordinates $t$ are exactly zero and the eighth roots of unity. For later use the affine $x$-coordinates of $E_{-1}(F)$ are
$$
 0,\quad\pm1,\quad\pm\mathrm i,\quad \pm1\pm\sqrt2
$$
with independent signs. Direct substitution gives sixteen points including infinity, the known upper bound. Multiply the list by $\mathrm i$ for $E_1$.

**Exceptional cases.** Take $M/L$ quadratic, with conjugation denoted by a prime. If $t\in L$, either a square is already present in $L$ or the product $1-t^8$ is square there. In the second case apply the list for $J_1$ to $t^2$. This gives $t^{16}=1$, and a primitive sixteenth root is impossible in an odd extension of $F$.

Assume henceforth $t\notin L$ and $t^8\ne1$. Put $p=tt'$ and $s=t^2+t'^2$. If $p^2=1$, the norm of $1-t^4$ is $-(t^2-t^{-2})^2$. Its square root is anti-invariant and must also be in $L$, a contradiction. If $p^2=-1$, use the norm $(t^2+t^{-2})^2$ of $1+t^4$ in the same way.

If $t'=-t$, then $u=t^2$ is a nonsquare in $L$. Each $1\pm u^2$ lies in $L^2$ or $uL^2$. In the second case $u$ is an $x$-coordinate on $E_{\pm1}(L)$ respectively, using $\mathrm i$ for the minus sign. The two lists have only $0,\pm1,\pm\mathrm i$ in common, all squares in $F$. If exactly one is in $uL^2$, the other is $4\pm2\sqrt2$ by the lists. Neither is square in $F$, as its norm down from the real quadratic subfield is 8 and a real element square in $F$ is a square or negative square in that subfield. It stays nonsquare in $L$. If both lie in $L^2$, then $1-u^4$ is square in $L$, so $u^8=1$. The only remaining possibility $u^4=-1$ gives $1\pm\mathrm i$, neither square in $F$ by the odd valuation in $K$ at $1+\mathrm i$ even after dividing by 2. This excludes $t'=-t$.

**Two traces.** For each $c$ take $P=(t,y)$ on $J_c$. The Jacobi quartic addition law gives the first coordinate of $P+P'$ as
$$
 z_c=\frac{t y'+t'y}{1+c p^2}.
$$
The denominator is nonzero. If $z_c=0$, squaring $t y'=-t'y$ gives $(t^2-t'^2)(1+cp^2)=0$, already excluded. Hence $a=z_c^2\in\{1,-1,\mathrm i,-\mathrm i\}$ since the sum lies over $L$. Squaring the addition law and eliminating $yy'$ gives
$$
 (s-a(1-cp^2))^2=4p^2(1-ca^2).
$$
Thus $s$ is a common root of the two monic sextics
$$
 R_c(S)=\prod_{a^2=c}(S-a(1-cp^2))
 \prod_{a^2=-c}\left((S-a(1-cp^2))^2-8p^2\right).
$$
Each splits into linear expressions in $S$ over $F[p]$. Equating one root from each list gives a nonzero polynomial of degree at most two in $p$, so $p\in F$ by odd degree. The resultant in $S$ is
$$
 2^{26}p^8(p^4-4)^2(4p^4-1)^2(p^4+1)^6(p^8+194p^4+1)^2.
$$
The last factor cannot vanish since the discriminant in $p^4$ is $112^2\cdot3$ and $\sqrt3\notin F$. Direct substitution gives the table, also checked by the [verifier](../code/check_quartic_rows.py).

| $p^2$ | Possible $s^2$ |
|---|---|
| $2,-2$ | $p^2/2$ |
| $1/2,-1/2$ | $p^2/2$ |
| $\mathrm i,-\mathrm i$ | $2p^2,-2p^2,18p^2$ |

In each case $s\in K$ and $p$ changes sign over $K$. But $s+2p=(t+t')^2$ is square in $L$ and hence in $F$. Its norm $s^2-4p^2$ must be square in $K$. The first two lines fail at 7. In the last line $-2p^2$ and $18p^2$ as values of $s^2$ fail at 3 and 7 respectively. For $s^2=2p^2$, the roots of $X^2-sX+p^2$ are fourth roots of unity, so $t^8=1$. This proves the lemma.

## 3. Consequences for all four triples

Under §2 the pair $12$ gives $B=\pm1$. The pair $34$ gives $D/C=\pm1$ by the same lemma, since $2C$ is a square. Of the four cross tests $1-C,1-D,B-C,B+D$, both $1\pm C$ must occur up to sign. Thus $C=\pm1$ as well. The corresponding weighted cross tests force 3 square. Consequently **all rows in this case are connected and $M_0\subseteq M$**, by the [graph computation](cubic-boundary.md#5-a-restriction-in-every-degree-for-curves-carrying-prime-values). In particular if $[M:K]=4$ and $\sqrt2\in M$, the only field possible is $M_0$.

There is a complementary criterion. If $K\subseteq L$, $\sqrt2\notin L$ and $E_{\pm1}(L)=E_{\pm1}(K)$, a row over an extension of degree at most two over $L$ would require $M=L(\sqrt2)$. Indeed, the argument for [two simultaneous squares](norm-curves.md#two-simultaneous-squares-in-degree-two) uses only the two point lists over $K$ and nonsquareness of $\mathrm i$. They hold over $L$ as well. More explicitly, for $t^4=\pm B$ use the sign making it a fourth power. For $t\in L$ the product or one square as above gives $t^8=1$ since $J_1(L)$ has only $t=0$ or $t^4=1$ at finite points. Otherwise the trace on $J_{-1}$ has first coordinate zero or infinity. This forces $p^2=1$ or $t'=-t$. The norm calculation or the two $x$-coordinate lists for $u=t^2$ give $t^8=1$ as in §2. One of $1\pm t^4$ is 2.

In particular, if $[L:K]$ is odd and both ranks vanish over $L$, then there is **no row** over any $M/L$ of degree at most two. For the only remaining candidate $L(\sqrt2)$ the ranks still vanish. Indeed twisting $E_{\pm1}$ by 2 gives $E_{\pm4}$, isomorphic to $E_{\mp1}$ over $K$ since $(1+\mathrm i)^4=-4$. Apply §2 over the odd extension $L(\sqrt2)/F$ to force $\sqrt3\in L(\sqrt2)$, impossible by degree.

## 4. Rank tests without the eighth roots of unity

Now let $[M:K]=4$ with $\sqrt2\notin M$. A row requires **both** $E_{\pm1}$ to have rank at least two over $M$.

Here are details controlling torsion. The 2-primary torsion of $E_{\pm1}$ stays as over $K$. For $E_1$ any halving of nonzero 2-torsion requires a square root of $\mathrm i$ or $-\mathrm i$ by the usual test that each difference of the $x$-coordinate and a cubic root must be a square. On $E_{-1}$ halving $(\pm1,0)$ requires $\sqrt2$. All halves of $(0,0)$ are already rational over $K$, at $x=\pm\mathrm i$, and halving these requires $\sqrt{\mathrm i}$ or $\sqrt{-\mathrm i}$.

At a prime over 5, a residue degree dividing four occurs since the local degrees sum to four. The order over $\mathbf F_{5^4}$ is 640 for both curves. Hence only 5 can occur in odd torsion. At a prime over 13 the corresponding order over $\mathbf F_{13^4}$ is 28800. The 5-primary part there has order 25 and exponent 5. Indeed Frobenius at 13 commutes with $[\mathrm i]$, so on the two distinct eigenlines modulo 5 its fourth power is the identity. Therefore any odd torsion over $M$ is killed by 5.

Use $J_c\simeq E_{4c}$ with $X=2(y+1)/t^2,\ Y=2X/t$. If an eigenpoint $Q$ of order 5 is present, then $[\mathrm i]Q=\pm2Q$. The duplication formula gives, for $A=4c$,
$$
 5X^4+2AX^2+A^2=0,\qquad
 b=t(Q)^4=\frac{16X^2}{(X^2+A)^2}=c(1\pm2\mathrm i).
$$
The two values have valuations one at distinct primes above 5. Thus each $t(Q)$ generates a cyclic quartic extension with unique quadratic subfield $K(\sqrt b)$. The two eigenlines give different values of $b$, since at most four points of order 5 can have a given $X^2$ here. Hence both lines cannot occur, and all nonzero 5-torsion over $M$ consists of eigenpoints.

A simultaneous point has $t\ne0$ and $t^8\ne1$ since otherwise 2 would be square or $t$ would generate $F$. It is not among the 2-primary points on either $J_c$. Translation by 2-torsion on $J_c$ takes $t$ to $\pm t$ or to $\pm a/t$ with $a^2=c$, as follows from the translations in the earlier note by scaling. These preserve both square conditions. At an eigenpoint the other test $1+c b=2\pm2\mathrm i$ is nonsquare in $M$ since its valuation at $1+\mathrm i$ is odd in $K$ while $b$ is a unit at that prime. Indeed a square root of an element of $K$ would have to lie in the unique quadratic subfield, so only the trivial class and the class of $b$ can become squares.

Only $J_1$ has additional 2-primary translations. Modulo 2-torsion use the point $(1,0)$ on $J_1$, which doubles to $(0,-1)$ by the quartic law. Translation sends $t$ to $y/(1+t^2)$. At this translate the plus test becomes
$$
 \frac{2(1+b)}{(1+t^2)^2}.
$$
Again $2(1+b)$ has odd valuation at $1+\mathrm i$ and cannot become a square. This proves that both simultaneous points have infinite order. The endomorphism $[\mathrm i]$ makes each positive rank even.

Finally, for any quadratic intermediate field $L/K$ both torsion groups equal those over $K$. The same reduction argument applies and the eigenpoints require degree four. If both ranks vanish over $L$, the complementary criterion of §3 contradicts $\sqrt2\notin M$. This proves the intermediate-field test.

## 5. Rows with at least one edge

Suppose $\sqrt2\notin M$, with no restriction on degree for now. The edge $12$ is impossible. A weighted cross cancellation would make a ratio of squares equal to $\pm2$, also impossible. If $C=1$, the tests $1-D$ and $2(C-D)$ force $D=1$. Likewise $D=1$ forces $C=1$. If $C=B$, use $B+D$ and $2(C+D)$ to get $D=-B$, and conversely. Thus any edge forces $34$, and the only nonempty graphs are that single edge or a triangle on $134$ or $234$.

If $D=C$, the tests at $23,24$ give $1\pm C/B$ and $2\pm C/B$ square. If $D=-C$, those at $13,14$ give $1\pm C$ and $2\pm C$ square. Changing the sign of the middle value if necessary gives a nonzero fourth power $t^4$ with
$$
 t^4-2,\quad t^4-1,\quad t^4,\quad t^4+1,\quad t^4+2
$$
all squares. This uses $\mathrm i\in K$.

**Finiteness across fields.** Let $Y$ be the smooth projective curve given by adjoining to $K(t)$ the four square roots of $t^4+j$ for $j=\pm1,\pm2$. It is geometrically integral of degree 16 over the line by the disjoint simple zeros. There are sixteen branch values with inertia two and none at infinity. Thus $2g-2=-32+128=96$.

Its geometric gonality is exactly 16. Each individual sign involution has 32 fixed points over its four branch values. For a function $f$ of degree $d<16$ the maps $f$ and $f\circ\iota$ must coincide since otherwise the pullback of the diagonal has degree $2d<32$. Thus $f$ descends through all four involutions, impossible for that degree. The curve has a rational point at infinity. By the Frey gonality criterion there are only finitely many points of degree at most seven over $K$. For completeness, infinitely many effective rational divisors of a fixed degree $d\le7$ would give infinitely many classes since $d$ is below gonality. By Mordell–Lang their image in the Jacobian has closure containing a translate of a positive-dimensional abelian subvariety. Pairing classes symmetric about a fixed center in that translate gives infinitely many effective divisors of degree $2d$ in one class, also impossible.

The field of such a point inside $M$ has degree at least four over $K$ by the previous simultaneous-square results, since the only smaller possibility requires $\sqrt2$. If $[M:K]\le7$, the point must therefore generate $M$. Over each of these finitely many fields the possible $B,C,D$ are finite separately by Faltings. Indeed each signed fourth-power ratio to slot 1 satisfies two square tests on a genus-five curve, the degree-four cover given by the two square roots with eight disjoint simple branch values and no branching at infinity.

It remains to justify finiteness in degrees through seven for fields containing $F$. Over $F$ the simultaneous curve
$$
 X:\quad y^2=1-t^4,\quad z^2=1+t^4
$$
has genus five and its Jacobian has rank zero. Indeed the two elliptic quotients and $H:w^2=1-t^8$ via $w=yz$ have independent pullbacks by the sign characters, and their genera sum to five. The earlier [splitting of $J_H$](cubic-boundary.md#2-a-bound-of-128-on-the-jacobian) proves rank zero already over $F$.

The curve has gonality four. The two individual sign flips each have eight fixed points, so the diagonal argument again applies. Thus points of degree at most three over $F$ are finite by the degree-three Abel map and the finite Jacobian. In the only new case $[M:F]=3$, a disconnected row supplies such a point with $t^8\ne1$. Indeed if none exists the argument of §3 forces all ratios to be signs. Since $X(F)$ has no such point, the point generates $M$ over $F$, giving only finitely many fields. Faltings again gives finiteness of the remaining ratios. The connected case in these degrees consists only of sign tuples over $M_0$ by [the converse constraint](cubic-boundary.md#6-excluding-the-field-of-the-sharp-example-on-surviving-curves) and §3.

## 6. The cutoff at seven is sharp

There are infinitely many different disconnected normalized tuples with an edge occurring at genuine degree-eight boundary points of the full lifted cover. This prevents an unrestricted exclusion by single-row arithmetic, even retaining the four aligned equations and the local expansions where leading sums vanish.

Start with rational points on
$$
 z^2=2t^4-1.
$$
There are infinitely many. The smooth genus-one curve maps to $y^2=x^3-2x$ via $(2t^2,2tz)$, sending $(1,1)$ to $(2,2)$. This image has infinite order since its double has coordinate $9/4$ by duplication, contradicting Nagell–Lutz for a torsion point. Taking $(1,1)$ as origin and translating the target by the negative of its image makes the map an isogeny, so both ranks are positive.

Take $s=(1,1,1,1)$ and $(B,C,D)=(t^4,1,1)$, omitting $t=0,\pm1$. The graph is exactly the triangle on $134$. All twelve tests split over
$$
 M_t=K(\sqrt{1-B},\sqrt{1+B},\sqrt{2B+1})
$$
since $2B-1=z^2$. The four aligned products $\left(\sum\lambda_j U_j\right)\left(\sum\lambda_j/U_j\right)$ in order $+,-,u,v$ are $1,1,0,4$. The inverse $1/t$ gives a point of $Y$ over $M_t$ by dividing the relevant squares by $t^4$. Finiteness on $Y$ through degree seven proves $[M_t:K]=8$ for all but finitely many of these parameters.

For example the classical value $t=13$ gives $z=239$. The three squareclasses are independent even over $K$, witnessed by odd valuations over $5,14281,11$ respectively in the three radicands. None of the other radicands has a valuation there. In this example $\sqrt2\notin M_t$ as well.

**Realization on a curve.** Use a parameter $u$ and $Z_1=(u-\mathrm i)/(u+\mathrm i)$. Put $v=u-\mathrm i$, $d=(1,1/t,1,1)$ and $b=(0,1,3,9)$. As in the [earlier interpolation](cubic-boundary.md#4-all-sixteen-rows-at-degree-four), take norm-one $g_j\in K(u)$ with $g_1=1$ and prescribe
$$
 g_j=d_j(1+\mathrm i b_j v^5+O(v^6)),\qquad
 g_j=1+\mathrm i b_j/u+O(u^{-2})\quad\text{at infinity}.
$$
For $j>1$ write $g_j=H_j/\bar H_j$, prescribing the first jet expansion above through degree five for $H_j$ at $\mathrm i$, the constant 1 through degree five at $-\mathrm i$, and a monic leading term with subleading coefficient $\mathrm i b_j/2$. The Chinese remainder theorem gives these polynomials in sufficiently large degree.

Set $Z_j=Z_1g_j^2$, $W_j=Z_j^2$. The chosen fourth roots are $Z_1^{(\epsilon-\delta)/2}g_j^\epsilon/g_k^\delta$ for the signed ratios. Adjoin all sixteen lengths over $\mathbf Q(u)$. At infinity $W_j=1+4\mathrm i(b_j-1)/u+O(u^{-2})$. Every radicand has a nonzero square constant term except for the zero-sum sign choices on the weighted rows, where the first term is $16(\sum_j\lambda_j(b_j-1))^2/u^2$ with dot products $-12,6$. Thus the field embeds in $\mathbf Q((1/u))$, with a rational place and no new constants. The map to the lifted image is birational because $Z_1$ recovers $u$ after extension to $K$. One can ensure genus at least three by also prescribing $g_2=1$ and $g_3=u-20\mathrm i$ modulo $((u-20\mathrm i)^4-2)^2$, via the same prescription of $H_j$ and conjugate jets. As in the earlier construction the aligned $123$ radicand then has at least eight simple zeros.

At $\mathrm i$ one has $W_j=W_1d_j^4(1+4\mathrm i b_j v^5+O(v^6))$. The aligned $u$-row has leading term $16(-12)^2v^{10}$. The other aligned radicands have the nonzero constant terms above. For a one-flip equation the potential leading term of order $-4$ is, up to a square unit and $v^{-4}$, the corresponding test in §1. If it cancels, both aligned pair sums cancel to relative order at least five because their coefficients have equal absolute value and the corresponding $d_j$ are equal. The radicand then has constant term $\lambda_i^2$ for flipped slot $i$. Thus all sixteen roots lift in $M_t((v))$.

The resulting place has order vector $s$ and residue field contained in $M_t$. Conversely §1 forces the three displayed square roots in its residue field. The residue degree is therefore exactly $[M_t:K]$.

This construction imposes no prime specialization, no common-support condition and no addition equations. It leaves open the [global low-genus problem](cubic-boundary.md#5-a-restriction-in-every-degree-for-curves-carrying-prime-values), the actual exceptional set in degrees four through seven, and the edgeless case.

## 7. Exact remaining problem for a quartic row with an edge

A disconnected degree-four row with an edge exists on some curve in the lifted cover **if and only if** $Y$ has a closed point of degree four over $K$ with finite nonzero coordinate $a$ and $a^8\ne1$.

Necessity is §5 and the field-generation argument there. Conversely let the point have residue field $M$. By §2, $\sqrt2\notin M$. Take $B=a^{-4}$ and $C=D=1$ as in §6. Multiplication by $a^4$ in the four tests $1\pm B,2B\pm1$ gives squares by the equations of $Y$, so all tests and the aligned products split in $M$. In particular $B\ne\pm1$ and $2B\ne\pm1$, since the latter would make 2 square.

Here are details ensuring this converse realizes an actual boundary place, even if $a$ alone does not generate $M$. Choose a primitive element $\alpha$ for $M/K$ and shift by a rational multiple of $\mathrm i$ so its monic polynomial $P$ is coprime to $\bar P$. Only finitely many shifts cause a collision between conjugate root sets. Use $Z_1=P/\bar P$, and $g_j$ as in §6 with $d=(1,a,1,1)$ in the residue field at $P$. It suffices to prescribe $g_2=a\bmod P$, and $g_3,g_4=1+\mathrm i b_j P^5\bmod P^6$ respectively. Indeed every cancelling pair involves only slots $1,3,4$, as does the vanishing aligned product. The same interpolation for $H_j$ works by using the indicated residues at $P$ and 1 modulo $\bar P^6$. At infinity prescribe $g_j=1+\mathrm i h b_j/u+O(u^{-2})$ with $h\in\mathbf Q$ chosen outside a finite set. The first coefficients of the two zero-sum tests before multiplication are affine in $h$ with nonzero slopes proportional to $-12,8$. This ensures nonzero rational square leading coefficients after multiplication.

Thus the normalization has a place over $P$ of residue field $M$ with all orders one. On restricting to the lifted image the orders stay one by primitivity, and the residue field cannot shrink by the degree-four lower bound. The cancellation graph is the triangle on $134$. This equivalence concerns one row on an unrestricted curve. Simultaneous occurrence on a low-genus curve is a further requirement.

[Audit and priority](../audits/quartic-rows.md) · [Exact checks](../code/check_quartic_rows.py) · [Independent Fermat check](../code/check_fermat_lifts.py)
