# Curves arising from simultaneous square norms

26 December 2026 · AI-assisted research note · Unrefereed

We use the [sixteen square tests](simultaneous-norms.md#1-the-tests) with a prime in each of the eight projective sign classes. These results concern the larger set defined by the norm conditions alone. The exact addition equations are never imposed.

* On each fixed admissible rational level of the invariant in §1, the double cover of the normalized unit projection has genus 13. This implies finiteness for the six contributing primes at that level.
* Assuming non-density over $K=\mathbf Q(\mathrm i)$ for the general-type surfaces in §2, the number of labelled configurations with primes in $[X/C,X]$ is
  $$
  O_C\!\left(\frac{X^{1/4}}{(\log X)^8}\right) \qquad (C>1\text{ fixed}).
  $$
  The reduction uses qualitative Bombieri–Lang for surfaces and Faltings. No assumption on the quartic character of 2 is needed. The estimate is ineffective as presented.

The remaining curves and isolated points have not been determined. The estimate allows infinitely many survivors.

## 1. A family of genus 13 curves

In one unit triple choose the all-plus test. Set $x=\rho(\beta_1/\beta_3)$, $y=\rho(\beta_2/\beta_3)$. We need

$$
 w^2=(1+x^4+y^4)(1+x^{-4}+y^{-4}),\qquad
 a=(1+x+y)(1+x^{-1}+y^{-1}).
$$

Both $w$ and $a$ are rational, and $x,y$ have norm one over $\mathbf Q$. The value $a$ is a unit at 2, since $x,y$ are units at $1+\mathrm i$ and $1+x+y$ reduces to 1. Moreover $a=1$ forces $(1+x)(1+y)(x+y)=0$ and $a=9$ forces $x=y=1$. These violate the disjoint nonempty prime supports of the $\beta_j$. In particular $a\notin\{0,1,2,4,9\}$.

For fixed rational $a$ outside this list the base
$$
 (1+x+y)(x+y+xy)=a xy
$$
is a smooth curve of bidegree $(2,2)$ in $(\mathbf P^1)^2$. On the torus a singularity would force all three squared coordinates of the homogeneous triple $(1,x,y)$ equal, by differentiating the product of its sum and reciprocal sum. This gives $a=1$ or 9. On the boundary the six points are $(0,0),(\infty,\infty),(0,-1),(-1,0),(\infty,-1),(-1,\infty)$, all smooth by the linear terms or simultaneous inversion. Positive bidegree gives connectedness by intersection, hence genus one by adjunction.

Write $S=1+x+y$, $P=xy$, $z=S^3/P$. The normalized triple $(1,x,y)/S$ has elementary symmetric functions $1,a/z,1/z$. Thus $z$ has degree six, since off the cubic discriminant and zero and infinity the six orderings of the roots give six different pairs by taking ratios. Inversion sends $z$ to $a^3/z$. The fourth power sum gives
$$
 1+x^4+y^4=\frac{P^2}{S^2}F(z),\qquad F(z)=z^2+(4-4a)z+2a^2.
$$
Consequently $w^2=F(z)G(z)/(az)^2$ with $G(z)=z^2F(a^3/z)$. Put $D(z)=-4z^2+(a^2+18a-27)z-4a^3$, so the cubic discriminant is $D(z)/z^3$. Direct elimination gives
$$
 \begin{aligned}
 \operatorname{Res}(F,G)&=a^7(a-4)(a-2)^2(a^2-8a+4),\\
 \operatorname{Res}(F,D)&=2a^2\left(((a-5)^2-8)^2+8\right).
 \end{aligned}
$$
The discriminant of $F$ is $8(a^2-4a+2)$. Thus the four zeros of $FG$ are distinct and avoid the branch values of the degree-six map by reciprocity under inversion. The orders at zero and infinity of $FG/(az)^2$ are even. This gives 24 simple branch points on the elliptic base, hence a connected double cover of genus 13 by Riemann–Hurwitz.

Faltings gives only finitely many $K$-points for each fixed admissible $a$. The primes in the three pairs are recovered from the valuations of $x,y$, with the common valuations identifying the third pair. This argument leaves the omitted pair free.

**Why a geometric shortcut fails.** At $a=2$ the base is still elliptic and $FG=8(z^2-4z+8)^2$. Over $\overline{\mathbf Q}$ the normalization splits into two elliptic curves each meeting all six boundary directions. Geometric low genus cannot be excluded simply because a curve reaches all six directions. Here it was essential to exclude $a=2$ arithmetically.

## 2. A conditional reduction to finitely many curves

Work in the norm-one torus over $\mathbf Q$ with four coordinates $Z_j$ as in the [first note](simultaneous-norms.md), $W_j=Z_j^2$. Adjoin in that torus fourth roots of all $W_j^\epsilon/W_k^\delta$ for distinct slots and signs $\epsilon,\delta$. These roots exist for the configurations in question by the even differences $\epsilon s_{pj}-\delta s_{pk}$ in the exponents of $Z$. Also include the rational square roots of the squared lengths of the signed sums in (1) divided by $E^2$. With $c_j=\lambda_j\sigma_j$ these equations are
$$
 w_{\lambda,\sigma}^2=
 \left(\sum c_j W_j^{\sigma_j}\right)
 \left(\sum c_j W_j^{-\sigma_j}\right).
$$
This defines a finite cover over the four-dimensional torus over $\mathbf Q$. The extra variables belong to the cover throughout, including on the curves below. The norm-one torus splits over $K$, and the rational $w$ coordinates need no splitting.

For each unit triple and choice of signs, divide by the phase in the last slot and use two of the chosen fourth roots $x,y$. The projection lands on
$$
 w^2=(c_1 x^4+c_2 y^4+c_3)(c_1 x^{-4}+c_2 y^{-4}+c_3),\qquad c_j=\pm1. \tag{3}
$$
A smooth projective model over $K$ is of general type. Indeed, over the algebraic closure all signs can be absorbed by scaling the coordinates by eighth roots of unity. Blow up the three coordinate vertices in $\mathbf P^2$ to get the degree-six del Pezzo surface $S$. Modulo squares the branch equation is the product of the Fermat quartic and its transform by coordinatewise inversion. They are smooth on $S$, with classes $4H$ and $4(2H-\sum E_j)$ for the line and exceptional classes. They have no common boundary points. In the torus their intersections have $(x^4,y^4)$ equal to the two primitive cube roots in either order, giving 32 transverse intersections. The branch sum is $-4K_S$. The double cover has only ordinary double points. The canonical class on its crepant resolution pulls back from $-K_S$, hence is big. This is the classical double-cover construction.

**Arithmetic input.** Assume the $K$-points on each of these smooth projective models are not Zariski dense. We require this for each sign twist since the eighth roots need not belong to $K$. Over the smooth torus chart one can lift to the resolution, and the finitely many singular points can simply be added. Therefore the image in each $(x,y)$ plane lies on a fixed proper algebraic subset. We do not invoke any similar statement on a fourfold.

Take the Zariski closure of the lifted configurations. On each irreducible component over $\overline{\mathbf Q}$ let $\omega_j=d\log W_j$ in its function field. Algebraic dependence for the unit triple $i,j,k$ gives
$$
 (\sigma_i\omega_i-\sigma_k\omega_k)\wedge
 (\sigma_j\omega_j-\sigma_k\omega_k)=0
$$
for all four sign choices. Multiplying by each of the three pair characters and summing over signs isolates the three pair wedges. The triples $123,124$ give every pair except $34$. If $\omega_1\ne0$, this implies that the span has dimension at most one. If $W_1$ is constant there are only finitely many configurations on the component, since its nonzero valuations recover all eight primes. The coordinates are finite over the four phases. In characteristic zero the differential rank gives the transcendence degree, proving that the closure has dimension at most one. This reduction uses just the two unit triples. The weighted ones impose additional tests, including the gap in the first note.

We count rational points on this closure over $\mathbf Q$, keeping real and imaginary coordinates for the norm-one variables. A geometric curve not defined over $\mathbf Q$ has rational points only in intersections with its distinct conjugates. Discard finitely many such points and singularities, and take the smooth projective normalizations. By Faltings only genus zero or one curves can contribute infinitely many points. A genus-one curve with a rational point contributes at most a power of $\log X$ by Mordell–Weil and the canonical height, since $Z_1$ is nonconstant and has logarithmic height $O(\log X)$. For instance choose a rational origin, then a sufficiently large multiple of the pole divisor of $Z_1$ minus the origin has positive degree and its height is bounded below. We now treat a genus-zero curve with a rational point using a parameter $(m:n)\in\mathbf P^1(\mathbf Q)$.

## 3. The four triples rule out linear and quadratic boundary points

**Boundary theorem.** Let $s\in\{\pm1\}^4$ be any oriented row. At a point of a smooth lifted curve over $K$ with $\operatorname{ord}(Z_j)=s_j$ for all four slots, the residue field $M$ has degree at least three over $K$. This assertion needs no non-density hypothesis.

Write $U_j$ for the residue of $W_1^{s_1}/W_j^{s_j}$. Thus $U_1=1$ and every $U_j$ is a nonzero fourth power in $M$. In any triple $i,j,k$ use $\sigma=s$ on $j,k$ and flip $i$. On dividing by the phase of $k$, take
$$
 x^4=W_i^{\sigma_i}/W_k^{\sigma_k},\qquad y^4=W_j^{\sigma_j}/W_k^{\sigma_k}.
$$
The chosen roots are on the lifted curve. Here $x$ has order $-1$ and $y$ is a unit. Multiply the square equation by $x^{-4}$ and reduce. The square of the residue of $w/x^2$ equals $c_i(c_j U_j/U_k+c_k)$. Since $-1$ and $U_k$ are squares, we obtain
$$
 \boxed{\lambda_i(\lambda_j s_j U_j+\lambda_k s_k U_k)\in M^2} \tag{4}
$$
with zero permitted. This calculation applies equally to the weighted triples. Taking $j,k=1,2$ in the two unit triples gives both $1+t^4$ and $1-t^4$ square in $M$, where $t^4=U_2$.

### Small elliptic curves

Here are the arithmetic details used below. Write $E_A:Y^2=X^3+AX$. Both $E_1$ and $E_{-1}$ have rank zero over $K$. Over $\mathbf Q$ this follows by the usual 2-isogeny descent to $E_{-4A}$. The two squareclass images have product of sizes $2^{r+2}$ and the nonzero $X$-classes are supported on signed divisors of the respective coefficients, with class $A$ at $(0,0)$ on $E_A$. For $A=1$ the images are contained in $\{1\}$ and $\{\pm1,\pm2\}$, and for $A=-1$ in $\{\pm1\}$ and $\{1,2\}$, by positivity for positive coefficients. The $-1$ twists have the same equations, giving rank zero over $K$ by the two eigenspaces.

For $E_1$ the orders at split primes 5 and 17 are 4 and 16. Prime-to-residue-characteristic torsion injects at each. Thus $E_1(K)$ consists of its four points of order dividing two. For $E_{-1}$ the orders at split primes 5 and 13 are both 8. The point at infinity, the three points with $Y=0$, and the four points at $X=\pm\mathrm i$ exhaust this bound. In particular $1-r^4$ square in $K$ for $r\ne0$ implies $r^4=1$, by using $(r^2,\mathrm i r\sqrt{1-r^4})$ on $E_{-1}$ and the fact that $\pm\mathrm i$ are nonsquares in $K$.

The smooth quartic $C_+:z^2=1+t^4$ is isomorphic to $E_{-4}$ via $X=2(z+1)/t^2$, $Y=2X/t$, and hence to $E_1$ over $K$ since $(1+\mathrm i)^4=-4$. Its four $K$-points lie over zero and infinity. This is the Gaussian Fermat–Hilbert obstruction.

### Two simultaneous squares in degree two

Suppose $[M:K]\le2$ and $t\ne0$ with both squares as above. If $t\in K$, $1+t^4$ is a nonsquare in $K$. Either $1-t^4$ is square in $K$, giving $t^4=1$, or the two nonsquares become squares in the same quadratic extension. Their product $1-t^8$ is then square in $K$, so $t^8=1$.

Otherwise let $\tau$ generate the quadratic Galois group and $P=(t,z)\in C_+(M)$. Use $(0,1)$ as origin. Then $P^\tau=T-P$ for $T\in C_+(K)=C_+[2]$. The involution changing the sign of $z$ is also of the form $P\mapsto T_0-P$, since its fibers on the $t$-line give linearly equivalent degree-two divisors. Thus $t^\tau$ comes from translation by a point of order dividing two. The three nonidentity translations are
$$
 (-t,-z),\qquad (1/t,-z/t^2),\qquad (-1/t,z/t^2).
$$
Indeed these are distinct fixed-point-free involutions, including at zero and infinity. Any automorphism of an elliptic curve with nonidentity linear part has a fixed point over the algebraic closure since a nonzero endomorphism is surjective.

If $t^\tau=\pm1/t$, the norm of $1-t^4$ is $-(t^2-t^{-2})^2$. This is a square in $K$, so the anti-invariant $t^2-t^{-2}$ belongs to $K$ and vanishes. Otherwise $t^\tau=-t$ and $u=t^2$ is a nonsquare in $K$. Each $1\pm u^2$ lies in $K^2$ or $uK^2$. If $1+u^2=u h^2$ use $(u,uh)$ on $E_1$. If $1-u^2=u h^2$ use $(u,\mathrm i uh)$ on $E_{-1}$. Either gives $u^4=1$. If both are squares in $K$, then $1-u^4$ is also, with the same conclusion.

In every case $t^8=1$, so one of $1\pm t^4$ equals 2. Necessarily $M=K(\sqrt2)=\mathbf Q(\zeta_8)$.

### Weighted contradiction

Over this $M$, $E_1$ still has rank zero since its 2-twist $E_4$ is isomorphic to $E_{-1}$ over $K$. Reduction at 17 and 41, which split completely, gives orders 16 and 32. Hence $C_+(M)$ has at most 16 points. There are four over zero and infinity, eight over $t^4=1$ and four over $t^4=-1$. This exhausts the bound. The same restriction on nonzero finite $t$ applies to $1-t^4$ by multiplying $t$ by $\zeta_8$.

Apply (4) to pairs $1,3$ and $1,4$ in the unit triples. It follows that all $U_j=\pm1$. Now the two weighted triples in (4) require
$$
 2s_1U_1-s_3U_3,\quad 2s_1U_1-s_4U_4,\quad
 2s_2U_2-s_3U_3,\quad 2s_2U_2+s_4U_4
$$
to be squares. Neither $3$ nor $-3$ is a square in $M$, as its only quadratic subfields are generated by square roots of $-1,2,-2$. The first two expressions force $s_3U_3=s_4U_4$ and the last two force $s_3U_3=-s_4U_4$. This proves the boundary theorem.

**Cubic extension of the result.** The [cubic lemma](cubic-boundary.md) now raises the lower bound to **four**, using just the two unit tests in degree three. The same note constructs degree-four branches on a high-genus curve and gives additional restrictions in every degree on curves with infinitely many prime configurations.

## 4. Degree and prime values on rational components

Fix a rational parameterization of the normalization over $\mathbf Q$. Factor the four $Z_j$ as quotients of coprime homogeneous forms over $K$, keeping all distinct irreducible factors $f$ and their order vectors $b_f$. Scale factors to primitive Gaussian forms. For coprime integers $(m,n)$, outside a fixed finite set of Gaussian primes at most one factor vanishes modulo a given prime, by the pairwise resultants. Exclude also primes dividing the constants. For sufficiently large $X$ none of the eight comparable primes lies over this finite set.

At the prime $\pi_p$ over any of the eight center primes the valuation vector is a sign row, and at its conjugate it is the opposite row. Thus there is a factor for each of the 16 oriented rows. Its order vector is exactly that row, since the positive integer multiplying the vector divides 1. By §3 and the [cubic lemma](cubic-boundary.md) each such factor has degree at least four over $K$. In particular $Z_1$ has degree $d\ge32$, counting the eight positive rows alone. With the absolute logarithmic height and $T=\max(|m|,|n|)$,
$$
 d\log T+O(1)=h(Z_1)=\tfrac12\log e\le4\log X .
$$
The height equality on the right uses one pole of order one above each prime and absolute value one at both complex embeddings. The factor $1/2$ is important. For $d>32$ the $O(X^{8/d})$ count of parameters is already sufficient.

For $d=32$, the numerator and denominator of $Z_1$ each have eight quartic factors, one for each indicated oriented row. Complex conjugation interchanges numerator and denominator because $Z_1\overline{Z_1}=1$ as functions of a rational parameter. For the eight numerator factors take the binary octics $F_s=f_s\bar f_s$. They are irreducible over $\mathbf Q$ because the conjugate factors are distinct, are pairwise coprime, and have integer coefficients. At good primes, $F_s(m,n)$ has exactly one prime factor, the corresponding $p_s$, with exponent one. Indeed every good divisor of $f_s(m,n)$ contributes its order vector to the tuple, and conversely the prime for that row must come from this unique factor.

At a fixed bad prime the order of $Z_1(m,n)$ is zero for large $X$. The minimum of the orders of its coprime numerator and denominator is bounded by a fixed resultant valuation on primitive inputs, using the two affine charts. Thus both orders are bounded, allowing also for the fixed leading constants. Consequently each $F_s(m,n)$ equals $p_s$ times one of finitely many positive integers.

Here are details for the logarithmic saving. Sieve the box $|m|,|n|\le T_0$ with $T_0\asymp X^{1/8}$ large enough to include the parameters. Outside a finite set, let $\nu(p)$ count the projective roots of the product of the eight octics modulo $p$. The fraction of forbidden classes modulo $p$ is
$$
 g(p)=\frac{1+(p-1)\nu(p)}{p^2}.
$$
Each octic contributes the number of degree-one primes above $p$ in its root field away from the discriminant, index and leading coefficient. Omit primes in the resultants and any small primes with $g(p)=1$. By [Mertens' theorem for number fields](https://arxiv.org/pdf/2007.10313), removing the convergent higher-degree tails,
$$
 \sum_{p<z}g(p)=8\log\log z+c+O(1/\log z).
$$
This gives sieve dimension eight and a product of order $(\log z)^{-8}$. For squarefree $d'$ supported on the retained primes the Chinese remainder theorem and the box count give error $O(65^{\omega(d')}(T_0+d'))$ since at most $65p$ classes are forbidden at $p$. Use the [fundamental lemma, Corollary 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) with level $T_0^{1/2}$ and $z=T_0^{1/(2s)}$ for fixed sufficiently large $s$. The total error is at most $T_0^{3/2+o(1)}$. All required primes exceed $z$ by comparability, and the fixed multipliers are excluded from the sieve. This gives $O(T_0^2/(\log T_0)^8)$ parameters. Valuations recover each configuration up to bounded choices. Summing over the fixed finite collection proves the stated conditional bound.

## 5. Limits of the reduction

Even the smallest remaining rational components would require simultaneous prime values up to fixed multipliers of eight irreducible binary octics. The argument does not exhibit such a component or preclude one. Genus-one components and isolated points also require analysis. The external non-density input here is explicitly conditional. Neither that input nor any effective exceptional equation was used in the finite ranges, the error gap or the two-curve count of the [first note](simultaneous-norms.md).

[Original audit](../audits/simultaneous-norms.md) · [Cubic boundary audit and priority](../audits/cubic-boundary.md)
