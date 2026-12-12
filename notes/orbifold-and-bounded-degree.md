# The nine-line orbifold and the role of the ground field

> **12 December 2026.** The [effective enumeration paper](../paper/) gives a separate conditional procedure over number fields using the prescribed-constant form of effective Vojta.

Two conclusions use different fields of definition. Over $\mathbf Q$, truncated Vojta for an explicit surface and boundary would imply that the primitive magic squares project into a proper closed subset. Combined with Carlson's classification and Faltings' theorem, this gives finiteness up to scaling. Over varying totally real multiquadratic fields of degree at most **eight**, the nondegenerate positive squares are unconditionally Zariski dense on the magic-squares surface.

## Even contact on the resolved line arrangement

Write $\ell_{ij}=E+iA+jB$ for $`i,j\in\{-1,0,1\}`$ on $\mathbf P^2$. The projective surface $V$ of the nine roots is the finite cover of this plane given by taking square roots of the eight ratios to the center form. It is geometrically integral. The nine lines have eight triple intersections, twelve double intersections and no higher concurrence. Blow up the eight triple points to obtain $Y$, write $L$ for the pullback of a line, $F_t$ for the eight exceptional curves and $D_{ij}$ for the strict transforms. The reduced divisor $D=\sum_{ij}D_{ij}+\sum_tF_t$ has simple normal crossings. With $\Delta=D/2$,

$$
K_Y=-3L+\sum_tF_t,\qquad
\sum_{ij}D_{ij}=9L-3\sum_tF_t,\qquad
K_Y+\Delta=\tfrac32L .
$$

In particular the last divisor is big and nef. [Surface construction and intersections](../audits/varilly-alvarado.md)

For a primitive integer root vector, $E,A,B$ are integers with greatest common divisor one. Indeed a common prime would divide all nine squares and hence every root. The values of the nine forms are integer squares. Remove a fixed finite set of primes so that the distinct lines and their intersection pattern have good reduction and the indicated blowups give a normal-crossings model. At each remaining prime $p$ all line intersection orders of the section $[E:A:B]$ are even. Unit changes in projective trivializations preserve these orders.

If the section reduces to a triple point, choose two of the incident linear forms as local parameters. The order of the exceptional divisor on the lifted section is the minimum of their orders, hence even. Each of the three strict-transform orders is the original order minus this exceptional order. The other components have order zero there. Away from the triple points the blowup leaves the line orders unchanged. Thus every individual component of $D$ has even contact order at every good prime. These are multiplicity-two Darmon points, which also satisfy the Campana condition in Abramovich and Várilly-Alvarado's convention.

The truncated counting function of $D$ at such points is bounded by half its ordinary counting function away from the bad places. With $K_Y+D/2$ big, the truncated Vojta conjecture gives bounded height outside a proper closed set after the exceptional set in the conjecture is enlarged as in Corollary 3.3. Northcott gives finitely many remaining points outside it. A proper closed subset of $Y$, together with finitely many points, has proper image in the plane, and its inverse image in $V$ is proper. On each curve there, Carlson's classification removes the geometric genus-zero and genus-one curves from the open locus with nonzero center and distinct entries. Faltings gives finitely many rational points on the normalizations of the remaining curves defined over $\mathbf Q$. Singularities and intersections with distinct Galois conjugates contribute finitely many more. This argument allows isolated rational squares and gives no numerical test excluding them. [Abramovich and Várilly-Alvarado, Lemma 3.2 and Corollary 3.3](https://arxiv.org/pdf/1608.05651#page=6) · [Carlson, Theorem 1.1 and Corollary 1.3](https://aixiv.online/pdf/2612.02329#page=2)

## Dense positive squares in degree at most eight

Normalize $E=1$, and put

$$
f(t)=\frac{4t(1-t^2)}{(1+t^2)^2},\qquad
1\pm f(t)=\left(\frac{1-t^2\pm2t}{1+t^2}\right)^2 .
$$

For a first construction, independently choose $a=f(s)$ and $b=f(t)$ for rational $s,t$ in a sufficiently small positive real interval. The center and four axial entries are already rational squares. All four corner values $1\pm a\pm b$ are positive and their four roots generate a totally real multiquadratic extension of degree at most $16$. Outside the finitely many lines where entries coincide the squares are distinct. These pairs are dense in the coefficient plane, since the Cartesian product of two infinite sets is Zariski dense.

To lower the degree, choose infinitely many distinct $0<a<1/4$ in this family with $v_2(a)\ge3$, for example by using $s=2/(2n+1)$ for large $n$. For each $a$ consider the smooth elliptic curve and rational point

$$
E_a:\ y^2=x(x+2)(x-a),\qquad P=(-1,\sqrt{1+a}).
$$

Here $P$ has infinite order. Its tangent has slope $-1/(2\sqrt{1+a})$, whence $x(2P)=a+1/[4(1+a)]$ has $2$-adic valuation $-2$. On this integral-at-two model the duplication formula is

$$
x(2Q)=\frac{(x(Q)^2+2a)^2}{4x(Q)(x(Q)+2)(x(Q)-a)} .
$$

Whenever $v_2(x(Q))<0$, the valuation on the right is $v_2(x(Q))-2$. Thus the successive doubles have distinct abscissas.

For every odd multiple $Q$ of $P$, the split-cubic descent map gives the same squareclasses of $x(Q),x(Q)+2,x(Q)-a$ as at $P$, namely $(-1,1,-1)$. Indeed the maps associated with the three roots are homomorphisms into $\mathbf Q^\times/\mathbf Q^{\times2}$, and an odd multiple has the same image as its generator. No odd multiple is a torsion point. Putting $b=x(Q)+1$ makes $1-b$, $1+b$ and $1+a-b$ rational squares. [Split-cubic divisibility criterion](https://arxiv.org/abs/1702.02255)

There are infinitely many distinct such $b$ arbitrarily close to zero. In the compact real group $E_a(\mathbf R)$ the distinct multiples $2nP$ have a convergent subsequence. Differences of two terms tending to the same limit approach the identity, and infinitely many distinct differences can be chosen since $P$ has infinite order. Adding $P$ gives odd multiples approaching $P$. Each abscissa has at most two preimages, so their $b$ values form an infinite set approaching zero. Taking $0<|b|<\min(a/3,1-a)$ ensures that all nine entries are positive and pairwise distinct.

The center, all four axial entries and the corner $1+a-b$ are now rational squares. Adjoining the square roots of the other three corners suffices, so the field is totally real, multiquadratic and of degree at most eight. For infinitely many distinct $a$ this produces infinitely many distinct $b$. A polynomial vanishing on all such pairs vanishes on each of infinitely many vertical lines and must be zero. Their image is Zariski dense in the plane. Since $V$ is an irreducible surface finite over that plane, the chosen lifts are Zariski dense on $V$ as well. This conclusion ranges over fields. It gives no density assertion over any fixed field.

For a concrete smaller field, Bremner's seven-square example has the other entries $360721=137\cdot2633$ and $222121=151\cdot1471$. The nine entries are distinct and positive, and the eight line sums all equal $541875$. Adjoining the two square roots makes the entire array a square of squares over a totally real biquadratic field. The two squareclasses are independent since only the first has odd valuation at $137$ and only the second has odd valuation at $151$. [Bremner, On squares of squares, p. 290](https://matwbn.icm.edu.pl/ksiazki/aa/aa88/aa8837.pdf#page=2)
