# An infinite family of odd slopes with exactly 256 rational points

**Theorem.** Suppose $p,q,r,s$ are distinct primes greater than three satisfying
```math
p\equiv37\pmod {96},\qquad q\equiv77\pmod {96},\qquad
r=(q-3p)/2,\qquad s=(q+3p)/4,\qquad q>3p.
```
Put $u=3p$ and $v=q$. Then $E:y^2=x(x-u^2)(x-v^2)$ has Mordell–Weil rank zero. The fixed-slope curve $C_{u:v}$ has exactly its 256 rational points at scale zero. For all sufficiently large $B$, there are $\gg B^2/(\log B)^4$ distinct slopes of this family with $v\le B$.

A square would give a point on $E$ with abscissa $x=t^{-2}$, since $x$, $x-u^2$ and $x-v^2$ would all be nonzero rational squares. The integer steps in a primitive square force $t\in8\mathbf Z_2$. At any point with $v_2(x)<0$ the duplication identity
```math
x(2P)=\frac{(x(P)^2-u^2v^2)^2}{4x(P)(x(P)-u^2)(x(P)-v^2)}
```
reduces the valuation by two, giving infinitely many distinct multiples. Thus rank zero excludes the slope at every center height. [The sign-orbit count](nonabelian-slope-descent.md) · [Fixed-slope coordinates and integrality](slope-jacobian.md)

## The descent

Use the split $2$-descent homomorphism $E(\mathbf Q)/2E(\mathbf Q)\hookrightarrow(\mathbf Q^\times/\mathbf Q^{\times2})^2$ with coordinates $(d_1,d_2)=(x,x-u^2)$ at a non-branch point. The third squareclass $x-v^2$ equals $d_1d_2$. At a zero factor use the derivative of the cubic in its place. The identity has both classes trivial. [Poonen, *The weak Mordell–Weil theorem*, section on rational two-torsion](https://math.mit.edu/~poonen/f01/weakmw.pdf#page=8)

Consider first a non-branch point. The real equation forces $x>0$. At any prime where $x$ has a pole all three factors have valuation $v(x)$, which must therefore be even. At any odd prime outside $3pqrs$ the roots are distinct modulo that prime. An integral point can then have at most one factor of positive valuation, and that valuation must be even. At 2, if $x$ has positive valuation, then $x-u^2$ and $x-v^2$ are units, so $v_2(x)$ is even as well.

At 3 the two squareclasses have even valuation. Indeed, $v_3(u)=1$ and $3\nmid v$. When $x$ is a unit, so is $x-u^2$. If $v_3(x)=1$, then $x(x-u^2)$ is a square in $\mathbf Q_3$, whereas $x-v^2$ is a unit congruent to $-1$ modulo 3. This is impossible. If $v_3(x)\ge2$, both $x$ and $x-u^2$ have valuation at least two and at least one has valuation exactly two. Their valuations must have the same parity because $x-v^2$ is a unit.

At $p$ the squareclass of $x-v^2$ is trivial. If $v_p(x)\le0$, then $(x-u^2)/x\in1+p\mathbf Z_p$ is a square, so the equation forces $x-v^2$ to be a square. If $v_p(x)>0$, then $x-v^2$ is congruent to $-v^2$ modulo $p$, a nonzero square since $p\equiv1\bmod4$. Likewise at $q$ the class of $x-u^2$ is trivial. At either $\ell=r,s$ one has $u^2\equiv v^2\not\equiv0\bmod\ell$, and $x$ must be a locally trivial class. Indeed if $v_\ell(x-u^2)>0$ then $x\equiv u^2\bmod\ell$. Otherwise $(x-v^2)/(x-u^2)\in1+\ell\mathbf Z_\ell$, so the equation again gives the assertion.

These tests leave possible classes of the form
```math
d_1=p^a q^b,\qquad d_2=(-1)^e2^f p^a r^c s^d,
```
with exponents in $`\{0,1\}`$. The equal $p$-exponents result from $d_1d_2$ being square at $p$.

Write $\lambda=(q/p)$ for the Legendre symbol. We have $r\equiv7\bmod24$ and $s\equiv23\bmod24$. Quadratic reciprocity gives

| Symbol | At $r$ | At $s$ |
|---|---:|---:|
| $p$ | $-\lambda$ | $\lambda$ |
| $q$ | $\lambda$ | $-\lambda$ |

For the first row use $r\equiv q/2$ and $s\equiv q/4$ modulo $p$, where $(2/p)=-1$. For the second use $q\equiv3p\bmod r$ and $q\equiv-3p\bmod s$, with $(3/r)=(-3/s)=-1$. Since $d_1$ is square at both $r$ and $s$, whichever sign $\lambda$ takes we obtain $a=b=0$. Thus $d_1=1$.

Now $d_2$ must be square at both $p$ and $q$. At both primes $-1$ is a square and $2$ is a nonsquare. Transposing the table via reciprocity shows that one prime tests $f+c=0$ modulo two and the other tests $f+d=0$. Hence $f=c=d$. Only $(1,(-1)^e(2rs)^f)$ remains. The three finite points of order two have classes $(1,-1),(1,-2rs),(1,2rs)$ in root order $0,u^2,v^2$, since $v^2-u^2=8rs$. The full image thus has order four. The Mordell–Weil theorem and the four rational points of order dividing two give $`\mathop{\mathrm{rank}}\nolimits E(\mathbf Q)=0`$.

## Infinitely many such prime tuples

Set $p=37+96m$ and $q=173+96n$. The other two forms become $r=31+48n-144m$ and $s=71+24n+72m$. The four linear parts are nonzero and pairwise nonproportional. Modulo 2 or 3 all four constants are units. Modulo any prime $\ell\ge5$ at most four affine lines are forbidden, and these cannot cover $\mathbf F_\ell^2$. Thus the prime tuple has positive local density at every prime.

Apply the Green–Tao linear equations in primes theorem in a box of sidelength proportional to $B$ where $4p<q<5p$, $p\asymp B$ and $q\le B$. Such boxes have positive normalized area. All four forms have positive values comparable to $B$. The system has complexity at most two because the three other forms can be placed in three singleton classes, each with a different linear direction. The theorem gives $\gg B^2/(\log B)^4$ simultaneous prime tuples in this region. There $p/2<r<p<s<2p<q$, so the primes are distinct. Since $(3p,q)=1$, each pair $(p,q)$ gives a distinct reduced slope. No distribution theorem for the moving symbol $(q/p)$ is required. [Green and Tao, *Linear equations in primes*, Main Theorem and the unconditional complexity-two case](https://arxiv.org/abs/math/0606088)

For example $(p,q,r,s)=(37,173,31,71)$ and $(37,557,223,167)$ give the slopes $111:173$ and $111:557$. The symbols $(q/p)$ in these examples are $+1$ and $-1$, respectively. The theorem uses the additive factorization of $v^2-u^2$ and establishes the point count on this infinite family. The rank and cardinality at other slopes remain separate questions.
