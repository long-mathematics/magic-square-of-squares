# A genus-two quotient determines at most one scale

Fix coprime integers $0<u<v$ with $v\ne2u$. Put $`L=\{u,v,u+v,v-u\}`$ and $S=L\cup(-L)$. A square at this slope has normalized entries $1$ and $1+ct$ for $c\in S$, with $t\in\mathbf Q^\times$. One can choose $t>0$ by symmetry. In a primitive square all roots are odd and both integer steps are divisible by $8$. Division by the odd central square gives $t\in8\mathbf Z_2$. [Fixed-slope coordinates and parity proof](slope-jacobian.md)

Consider the smooth projective genus-two curve and its Jacobian
```math
H:\qquad W^2=Z\prod_{c\in L}(1-c^2 Z),\qquad J_H=\mathop{\mathrm{Jac}}\nolimits(H).
```
Its five finite roots are distinct. **If $`\mathop{\mathrm{rank}}\nolimits J_H(\mathbf Q)\le1`$, at most one positive rational scale $t$ can give a magic square at this slope.** A rational point on $H$ can identify the only possible $t^2$ without computing Mordell–Weil generators.

## A single zero for the square of the scale

Let $f(T)=\prod_{c\in L}(1-c^2T^2)$, and let $D$ be the smooth projective model of $y^2=f(T)$. The map
```math
D\longrightarrow H,\qquad (T,y)\longmapsto(T^2,Ty)
```
sends $Q_0=(0,1)$ to $P_0=(0,0)$. The pullbacks of $dZ/W$ and $`Z\,dZ/W`$ are $`2\,dT/y`$ and $`2T^2\,dT/y`$. Choose a nonzero differential $\omega=(\alpha+\gamma Z)dZ/W$ that annihilates $\log J_H(\mathbf Q)$ in $`\mathop{\mathrm{Lie}}\nolimits J_H(\mathbf Q_2)`$. Such a differential exists if the rank is at most one. More generally the following calculations apply whenever any such annihilator is known.

On the branch through $Q_0$, put $T=4X$ and expand
```math
\frac1{y(4X)}=\prod_{c\in L}(1-16c^2X^2)^{-1/2}
              =\sum_{n\ge0} b_{2n}X^{2n}.
```
Here $b_0=1$ and $b_{2n}\in2\mathbf Z_2$ for $n\ge1$ because the coefficient of $X^{2n}$ in an individual factor is $4^n\binom{2n}{n}c^{2n}$. On $X\in2\mathbf Z_2$ these power series converge. Integration from $Q_0$ on this branch computes the pairing of the Jacobian logarithm with the corresponding differential. The justification at bad reduction uses the smooth chart in coordinates $y=1+2Y$, $T=4X$. The model $Y^2+Y=(f(4X)-1)/4$ is smooth at $(0,0)$ modulo $2$, and its formal neighborhood maps to the formal group of the Jacobian. [Formal-integral justification](slope-jacobian.md#two-independent-logarithms-on-the-hyperelliptic-quotients)

For $t\in8\mathbf Z_2$ write $z=(t/4)^2\in4\mathbf Z_2$. The relevant primitives are $tU(z)$ and $t^3V(z)/3$, where
```math
U(z)=\sum_{n\ge0}\frac{b_{2n}}{2n+1}z^n,\qquad
V(z)=\sum_{n\ge0}\frac{3b_{2n}}{2n+3}z^n.
```
Every denominator is odd and both constants equal one. Hence $D_0(z)=V(z)/U(z)$ belongs to $1+2z\mathbf Z_2[[z]]$. At a square the product $f(t)$ is a rational square, and the sign giving the branch through $Q_0$ is available. The resulting point on $H$ is rational, so integrating the pullback of $\omega$ gives
```math
0=\alpha\,tU(z)+\gamma\,\frac{t^3}{3}V(z).
```
For nonzero $t$ both $\alpha$ and $\gamma$ must be nonzero. Rearranging gives
```math
-\frac{3\alpha}{16\gamma}=\Phi(z),\qquad \Phi(z)=zD_0(z).
```

The map $\Phi$ is an isometry on $4\mathbf Z_2$. Indeed $\Phi(z)=z+\sum_{m\ge2}a_m z^m$ with $a_m\in2\mathbf Z_2$. For distinct $z_1,z_2\in4\mathbf Z_2$, each divided difference $(z_1^m-z_2^m)/(z_1-z_2)$ is integral. The series of correction terms converges to an even element, so $(\Phi(z_1)-\Phi(z_2))/(z_1-z_2)$ is a unit. In particular there is at most one possible value of $z$, and thus of $t^2$.

There is also a local exclusion test. Since $D_0(z)\equiv1\bmod8$, a valid scale would satisfy
```math
v_2(\alpha/\gamma)=2v_2(t)\ge6,\qquad
2^{-v_2(\alpha/\gamma)}\alpha/\gamma\equiv5\pmod8.
```
The valuation must be even, and the residue $5$ comes from $-1/3$ times the square of an odd unit. A certified annihilator violating any of these conditions excludes the slope. Rank zero excludes it outright by taking $\gamma=0$.

## Deciding a slope from a rational point of the quotient

Suppose the rank bound is known, and exhibit $(Z_0,W_0)\in H(\mathbf Q)$ with $Z_0\ne0$ equal to the square of an element $t_0\in8\mathbf Z_2$. One can check this using the parity of $v_2(Z_0)$, the bound $v_2(Z_0)\ge6$, and the requirement that its odd unit be $1\bmod8$. A choice of sign gives $W_0/t_0=y(t_0)$ on the branch used above, because $(W_0/t_0)^2=f(t_0)$. Changing the sign of $W_0$ preserves rationality. Functoriality of the logarithm therefore gives the same vanishing integral at $t_0$, even if $t_0$ itself is irrational. By the isometry every valid scale must satisfy **$t^2=Z_0$**.

If $Z_0$ is negative or is not a rational square, this excludes the slope. Otherwise take $t=\sqrt{Z_0}>0$ in $\mathbf Q$ and check the eight numbers $1+ct$ for $c\in S$ for positivity and rational square roots. Success constructs a square and any failure excludes the slope. This argument needs the rank upper bound and the rational point with the specified local coordinate. It imposes no height bound on a putative square.

## Enlarging the disk when both slope coefficients are odd

Suppose $u,v$ are odd. The factors with $c=u+v,v-u$ are $1$ modulo $4$ as polynomials, and $u^2\equiv v^2\bmod 8$. Hence
```math
f(T)\equiv(1-u^2T^2)^2\pmod4.
```
On the open set where $h(T)=1-u^2T^2$ is a unit, set $y=h(T)(1+2Y)$. The resulting integral chart
```math
Y^2+Y=\frac{f(T)/h(T)^2-1}{4}
```
is smooth at $(T,Y)=(0,0)$ modulo $2$. The right side lies in $T^2\mathbf Z_2[[T^2]]$ at the origin, so formal implicit solution gives $Y\in T^2\mathbf Z_2[[T^2]]$. Consequently the inverse of $y$ on this branch has an even series $\sum_{n\ge0}e_n T^{2n}$ with $e_0=1$ and every $e_n\in\mathbf Z_2$. The smooth chart now computes the logarithms on the entire disk $t\in2\mathbf Z_2$.

Use $Z=t^2$ directly and put
```math
U_1(Z)=\sum_{n\ge0}\frac{e_n Z^n}{2n+1},\qquad
V_1(Z)=\sum_{n\ge0}\frac{3e_n Z^n}{2n+3}.
```
The primitives divided by $t$ and $t^3/3$ are $U_1$ and $V_1$. Both series are integral with constant one. The coefficient of $Z$ in $\Phi_1(Z)=ZV_1(Z)/U_1(Z)$ is one. For $Z_1,Z_2\in4\mathbf Z_2$ every divided difference of a term of degree at least two lies in $4\mathbf Z_2$. Thus $\Phi_1$ is an isometry on $4\mathbf Z_2$. Any nonzero rational point of $H$ represented on this disk by $Z=t^2\ne0$ has nonzero Jacobian logarithm relative to $P_0$, since its pairing with $dZ/W$ is $\pm2tU_1(t^2)\ne0$. If $J_H$ has rank at most one, the annihilating differential forces
```math
-3\alpha/\gamma=\Phi_1(t^2).
```
In particular all rational points of $H$ with nonzero coordinate equal to a square from $2\mathbf Z_2$ have the same $Z$ in this case.

## An infinite family of slopes and two rank-one exclusions

For odd $u,v$ take $t_0=2/u$. Direct multiplication gives
```math
f(t_0)=\left(\frac{4v^2-u^2}{u^3}\right)^2\,3(4v^2-9u^2).
```
Whenever $3(4v^2-9u^2)$ is a nonzero rational square, $t_0$ supplies a rational point on $H$ with nonzero logarithm. The known point has $v_2(t_0)=1$, while a magic square requires $v_2(t)\ge3$. The isometry therefore proves **any magic square on this slope forces $`\mathop{\mathrm{rank}}\nolimits J_H(\mathbf Q)\ge2`$**. This furnishes an obstruction even in rank one. The proposed scale $t_0$ also gives the negative entry $1-ut_0=-1$.

Infinitely many distinct admissible slopes satisfy the square condition. For odd coprime positive $m,n$ with $m^2>3n^2$, reduce the fraction
```math
\frac vu=\frac{3(m^2+3n^2)}{2(m^2-3n^2)},\qquad
3\bigl(4(v/u)^2-9\bigr)=\left(\frac{18mn}{m^2-3n^2}\right)^2 .
```
The unreduced numerator and denominator both have $2$-adic valuation two, so the reduced $u,v$ are odd. Taking $n=1$ and increasing odd $m\ge5$ gives distinct $v/u>3/2$, and equality with $2$ would require $m^2=21n^2$. The rank lower bound conditional on a magic square holds on this whole family. To exclude a given member, an upper bound of one suffices.

For $(m,n)=(25,3),(55,3)$ the resulting slopes are $299:489$ and $1499:2289$, respectively. The positive roots of $3(4v^2-9u^2)$ are $675$ and $1485$. A split $2$-descent proves that $J_H$ has rank exactly one in each case, combining the upper bounds below with the nonzero logarithms. **Both slopes are excluded at every scale.**

For comparison the same descent excludes $5:318$ by rank zero. At $1:318$ it proves that at most one positive scale is possible. Both comparisons use the initial $8\mathbf Z_2$ disk. For the descent put $X=1/Z$, $Y'=W/Z^3$, giving the monic model $Y'^2=X\prod_{c\in L}(X-c^2)$. Its rational $2$-torsion has dimension four. The upper bound in the final column is the number of binary generators minus the number of independent constraints minus four. [Split descent and local-image dimensions](slope-ranks.md) · [Descent verifier](../code/check_slope_descent.py)

| Slope $u:v$ | Binary generators | Independent constraints | Rank upper bound |
|---|---:|---:|---:|
| $299:489$ | 56 | 51 | 1 |
| $1499:2289$ | 60 | 55 | 1 |
| $5:318$ | 52 | 48 | 0 |
| $1:318$ | 48 | 43 | 1 |

The [subsequent range certificate](slope-bound-330.md) excludes $1:318$ as well, using a different quotient. The following Python calculation reproduces the table from the repository root.

~~~python
import sys
sys.path.insert(0, "code")
from check_slope_descent import rank_bound_for_roots

for u, v in ((299, 489), (1499, 2289), (5, 318), (1, 318)):
    offsets = (u, v, u+v, v-u)
    roots = sorted([0] + [c*c for c in offsets])
    print((u, v), rank_bound_for_roots(roots))
~~~
