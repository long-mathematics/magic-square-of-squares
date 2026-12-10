# A local lifting criterion for any axial step

Write an axial $0<a<1$ as $A/D$ in lowest terms. The numbers $D,D-A,D+A$ are squares. Indeed the denominators of $1\pm a$ are $D$, and the two fractions are in lowest terms. An axial $a$ lies in $8\mathbf Z_2$, as follows by applying the primitive sum-of-two-squares argument to the roots of $1\pm a$.

Suppose $b$ is axial and its four-corner product is a square. The [positivity argument](cover-9240.md#descent-from-the-genus-seven-curve) applies unchanged. All four corners $c=1\pm a\pm b$ are positive and are $1\bmod8$ in $\mathbf Z_2$. Define $S$ to contain the following odd primes:

* all primes dividing $D$;
* primes $p\equiv1\bmod8$ for which $v_p(A)$ is odd;
* primes $p\equiv1\bmod8$ dividing either $D-A$ or $D+A$.

**Each corner has positive squarefree representative supported on $S$.** Outside $2D$, a pole of $b$ gives an even valuation in each corner, since the ratio to its corresponding axial square $1\pm b$ is $1\bmod p$. For integral $b$, one corner vanishing on its own gives an even valuation by the square product. The only collisions among the four zeros $\pm(1-a),\pm(1+a)$ occur at primes dividing $2DA(D-A)(D+A)$.

At an odd prime $p\mid A$, the only collision disks have $h=1\pm b$ divisible by $p$. Its order $k$ is even by axiality, and the opposite axial entry is $2\bmod p$. Put $n=v_p(a)$. For $k<n$ both $h\pm a$ have order $k$. For $k=n$ at least one has order $n=k$, and the square product forces the other order even. For $k>n$ both orders equal $n$, and $(h^2-a^2)/a^2\equiv-1\bmod p$. The other two corners have product $4\bmod p$. Hence an odd corner valuation requires odd $n$ and both $2$ and $-1$ square modulo $p$, forcing $p\equiv1\bmod8$.

At an odd $p\mid D\pm A$, put $r=1\pm a$ for the vanishing sign. Its valuation $n$ is positive and even, and $2-r$ reduces to the nonzero square $2$. The only repeated zero is at $b=0\bmod p$. If $v_p(b)>n$ both small corners have even order $n$. At equality one has order $n$, forcing the other order even. If $0<v_p(b)<n$, then $(r^2-b^2)/b^2\equiv-1\bmod p$ and the other pair has nonzero square product modulo $p$. Again $2$ and $-1$ must be squares modulo $p$ for any odd valuation to survive.

**Local characters.** Every prime in $S$ is $1\bmod4$. For $p\mid D$ this follows since $A$ and $-A$ are both nonzero squares modulo $p$. Consequently a corner's squarefree representative $d$ is $1\bmod4$. Its squareclass at $2$ requires $d\equiv1\bmod8$, equivalent here to the Kronecker character $(2/d)=1$.

Additional characters $(d/p)=1$ hold at every $p\mid A$ with $p\equiv3,5\bmod8$, and at $p\mid A$ with $p\equiv7\bmod8$ and odd $v_p(A)$. Indeed all corners are local squares at these primes. In the first two classes $2$ is a nonsquare, so the collision disks above are impossible. In the last class $k=n$ is impossible by parity and $k>n$ is impossible since $-1$ is a nonsquare. For $k<n$ each $h\pm a$ is $h$ times a unit congruent to one, hence a square. Away from the collision disks the corners reduce to nonzero axial squares. The pole case follows by the same ratio argument.

Form the binary matrix on columns $s\in S$ by mapping the signs $(2/s)$ and $(s/p)$ from these local tests to bits, with $-1$ giving one. **Full column rank forces all corners to be rational squares.** This proves that every rational point on the genus-seven curve lifts to the untwisted degree-eight cover for this $a$. The criterion is sufficient and can be checked using only factorizations of the step data.

## Steps with three positive elliptic ranks

On the full cover, selecting the two roots of $1\pm b$ and of $r\pm b$ with $r=1+a$ or $1-a$ gives $w^2=(1-b^2)(r^2-b^2)$. A nonzero axial $b$ would give the point $(r^2/b^2,r^2w/b^3)$ on $Y^2=X(X-1)(X-r^2)$. This point has negative 2-adic abscissa valuation, since $r$ is a unit and $b\in8\mathbf Z_2$. Repeated doubling decreases that valuation by two, proving infinite order. Consequently rank zero of this cover quotient excludes every nonzero $b$ on the cover. Combined with the local criterion, it also excludes them on the genus-seven curve.

Here the sign selects $r=1\pm a$, and $d$ is the positive squarefree part of $a$. All the displayed rows pass the full-column-rank test and have a rank-zero cover quotient, unconditionally.

| Conic parameter | $a$ | $d$ | $S$ | Sign |
|---|---|---:|---|:---:|
| $1/4$ | $240/289$ | 15 | $17$ | $-$ |
| $1/10$ | $3960/10201$ | 110 | $17,101$ | $+$ |
| $7/29$ | $160776/198025$ | 4466 | $5,89,193$ | $-$ |
| $7/36$ | $1256976/1809025$ | 8729 | $5,17,269$ | $+$ |

At **$a=240/289$ all three original factors have positive rank unconditionally**. On the global minimal model of $E_0$ the rational point $(74762,16452092)$ has infinite order. On the displayed split model of $E_2$ the point $(0,1-a^2)$ has infinite order by the [dyadic tangent calculation](rank-one-step-families.md#the-original-ranks-and-the-lifting-question). The remaining $E_1$ has conductor $209557857600$ and root number $-1$. SageMath's million-term central-derivative evaluation returns $30.4960204197574384$ with error less than $0.160$. Analytic rank one gives Mordell–Weil rank one by Gross–Zagier–Kolyvagin. This step belongs to the rank-one congruent-number squareclass $15$. For example $P=(-9,36)$ on $E_{15}:y^2=x^3-225x$ gives $240/289=15/x(2P)$. [SageMath derivative and error bounds](https://doc.sagemath.org/html/en/reference/arithmetic_curves/sage/schemes/elliptic_curves/lseries_ell.html#sage.schemes.elliptic_curves.lseries_ell.Lseries_ell.deriv_at1)

At the other three steps, all three original factors have positive rank under the project's announced pointwise $`2`$-converse assumption. For each factor the verifier either exhibits a nontorsion point or checks the PARI descent upper bound of one and root number $`-1`$. In the latter case the Selmer corank bound and the converse identify analytic and algebraic rank, which the sign forces to be one. The Selmer argument is explained in the [rank-one calculation at 9240/48841](step-9240-rank.md). Standard PARI descent also gives ranks $`1,1,2,2`$ for the corresponding congruent-number curves in the order of the table.

Run the [executable certificate](../code/check_cover_step_examples.py) from the repository root with `sage -python code/check_cover_step_examples.py`. The computations prove the four individual cases. They do not count the steps at which all three original factors have positive rank in any one squareclass.
