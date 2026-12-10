# A local obstruction from second differences

**8 December 2026.** This is a necessary condition on a primitive solution, obtained while trying to remove a prime from the center. The proof uses only the [opposite-pair setup](gaussian-descent.md) and local arithmetic. It does not require a conjecture on rational points.

## Statement

Write the nine entries as $e^2+ia+jb$ for $`i,j\in\{-1,0,1\}`$, in the magic ordering. Let $p^k\parallel e$ and $r=v_p(d)>0$ for one of the four offsets. Then

| Offset $d$ | Necessary inequality |
|---|---|
| $a$ or $b$ (corner pair) | $`p^{k+2r}<2\sqrt{2}\,e`$ |
| $a+b$ or $a-b$ (edge pair) | $`p^{k+r}<\sqrt{2}\,e`$ |

There is at most one such offset for a given $p$. Both roots of its pair are divisible by $p$, so $r\ge2$. In particular, if $p$ divides a corner offset and its two roots have a common factor $p^\ell$ with $\ell\le k$, then $`p^{k+4\ell}<2\sqrt2\,e`$. This limits how much of a center prime can cancel within that pair.

## Corner proof

Take $d=a$ by symmetry. For $j=-1,0,1$ write $s_j=b+ja$ and choose integer roots

$$
x_j^2=e^2+s_j,\qquad y_j^2=e^2-s_j.
$$

All are units at $p$ since $p\nmid b$. Choose signs so that $x_j\equiv x_0$ and $y_j\equiv y_0$ modulo $p^r$. This is possible since each difference of squares is divisible by $p^r$ and the two factors cannot both be divisible by the odd prime $p$.

Let $\Delta f=f_1+f_{-1}-2f_0$. Expanding the identity $\Delta(x^2)=0$ at $x_0$ gives

$$
2x_0\Delta x=-(x_1-x_0)^2-(x_{-1}-x_0)^2.
$$

Consequently $p^{2r}$ divides both $\Delta x$ and $\Delta y$. Since $p\equiv1\bmod4$, choose a square root $I$ of $-1$ in the $p$-adic integers with $I y_0\equiv x_0\bmod p$. The three $W_j=x_j+I y_j$ are units and $W_j-W_0$ is divisible by $p^r$. In the identity

$$
\frac1{W_j}=\frac1{W_0}-\frac{W_j-W_0}{W_0^2}
 +\frac{(W_j-W_0)^2}{W_0^2 W_j},
$$

the second difference is divisible by $p^{2r}$. As $x_j-I y_j=2e^2/W_j$, the ordinary positive integer

```math
T=(\Delta x)^2+(\Delta y)^2=2e^2\Delta W\,\Delta(1/W)
```

is divisible by $p^{2k+4r}$. The three distinct real vectors $(x_j,y_j)$ have the same length $\sqrt{2}e$. Their second difference cannot vanish, since the midpoint of two distinct vectors on a circle is inside it. Its length is strictly below $4\sqrt2 e$, with equality impossible for distinct endpoints. All roots are odd, so $4\mid T$. Together these give $4p^{2k+4r}\le T<32e^2$.

## Exact leading term

There is no hidden cancellation at $p$. In the following congruences put $x=x_0$. For $u=\pm a$ expand the two signed roots at $s=b$ through degree two. For example the first root is $x+u/(2x)-u^2/(8x^3)$ modulo $p^{3r}$, as squaring verifies. The second uses $y_0$ and $-u$. The constant, linear and quadratic coefficients of $W(b+u)$ reduce modulo $p$ to $2x,1/x,-1/(4x^3)$, using $I y_0\equiv x$. Inverting the series gives quadratic coefficient $3/(16x^5)$. Thus

$$
\frac{\Delta W}{a^2}\equiv-\frac{1}{2x^3},\qquad
\frac{\Delta(1/W)}{a^2}\equiv\frac{3}{8x^5}\pmod p.
$$

It follows that $v_p(T)=2k+4r$ and the positive integer $D=T/(4p^{2k+4r})$ satisfies

$$
D\equiv-\frac{3(e/p^k)^2(a/p^r)^4}{32x^8}\pmod p.
$$

Here $p\ge5$, so the residue is nonzero. Moreover $D$ is a sum of two integer squares. Indeed $T/4$ is one, and division by the square of a split prime preserves that property by the two-squares theorem. The Legendre symbol of $D$ is that of $-6$. For $p=17$ this is $-1$ and the positive sums of two squares below 5 are $1,2,4$, all residues. Hence in that case $D\ge5$, giving $`17^{k+2r}<\sqrt{8/5}\,e`$.

## Edge proof

Take two offsets $s,t$ equal to $a,b$ when $p\mid a-b$, or $a,-b$ when $p\mid a+b$. Then $v_p(s-t)=r$. Align the signs of the two root vectors as before. Now use their first difference. Both $W_s-W_t$ and $1/W_s-1/W_t$ are divisible by $p^r$. The squared length of the difference is positive, divisible by $4p^{2k+2r}$ and strictly less than $8e^2$. The vectors cannot be antipodal because the signed offsets are distinct. This proves the second bound.

## Two forced cases

For $p=5,13$ dividing $e$, one corner offset must vanish modulo $p$. Otherwise $t=b/a$ modulo $p$ is a nonzero square, and $1+t,1-t$ must both be squares, allowing zero. This follows by dividing the square residues $b,a+b,a-b$ by the square residue $a$. The nonzero squares are respectively $`\{1,4\}`$ and $`\{1,3,4,9,10,12\}`$, and neither list admits such a $t$. Thus $e>p^{k+4}/\sqrt8$ in these cases.

[Exact tests](../code/check_valuations.py) exercise the leading term on local root triples. They do not assume any global solution exists. The argument leaves unrestricted centers with other prime configurations.
