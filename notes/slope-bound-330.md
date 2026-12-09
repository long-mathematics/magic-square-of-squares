# The exact rational point count through slope height 330

For every reduced ratio $0<u<v\le330$ with $v\ne2u$, the genus-321 curve at that slope has exactly 256 rational points. These are the sign choices at $T=0$. The [point-count formula](nonabelian-slope-descent.md) translates an all-height exclusion into this equality. The [earlier certificate](uniform-rank.md) covers 30,718 slopes through denominator 317. Here we verify all 2,386 further slopes with $318\le v\le330$, bringing the total to 33,104.

The first test takes four offsets in two pairs having the same sum. The products of entries in these pairs force a nontorsion point on an elliptic curve determined by their two distances. This test gives a rank-zero witness for 2,354 of the new slopes. Of the 32 others, 29 have a genus-two character quotient with certified Jacobian rank at most one. A square on such a slope would give two independent $2$-adic logarithms. For the three remaining slopes an additional elliptic curve from three paired distances has rank zero. The reductions and local arguments are given in the [elliptic and genus-two tests](uniform-rank.md). These are certificates for entire slope fibers, with unrestricted center height.

| $v$ | Reduced slopes | Requiring a second test |
|---:|---:|---:|
| 318 | 104 | 2 |
| 319 | 280 | 3 |
| 320 | 128 | 1 |
| 321 | 212 | 3 |
| 322 | 132 | 0 |
| 323 | 288 | 4 |
| 324 | 108 | 0 |
| 325 | 240 | 4 |
| 326 | 162 | 5 |
| 327 | 216 | 2 |
| 328 | 160 | 2 |
| 329 | 276 | 4 |
| 330 | 80 | 2 |

At denominator 321 the three surviving numerators are 280, 305 and 316. For $316:321$ the pairs with sum $-316$ include $( -316,0)$, $(-321,5)$ and $(-637,321)$, with distances 316, 326 and 958. The differences of the latter two squared distances from $316^2$ are 6420 and 817908. The elliptic curve $Y^2=X(X-6420)(X-817908)$ has rank upper bound zero by PARI/GP descent. At $280:321$ and $305:321$ the tests use pairs with sum zero. All three are included in the [witness data](../code/slope-witnesses-318-330.json).

Run `python3 code/check_slope_range.py --jobs 4` from the repository root to verify the entire range through 330. The following Python commands check just the extension using the [range verifier](../code/check_slope_range.py) and PARI/GP. The equality of sets checks that every slope surviving the first test has a verified second certificate.

~~~python
from collections import Counter
import json
from pathlib import Path
import sys

sys.path.insert(0, 'code')
from check_slope_range import check_witness, primary_screen

count, survivors = primary_screen((318, 330))
rows = json.loads(Path('code/slope-witnesses-318-330.json').read_text())
assert count == 2386 and len(rows) == len(survivors) == 32
assert survivors == {(u, v) for u, v, data in rows}
assert Counter(data[0] for u, v, data in rows) == {1: 3, 4: 29}
for u, v, data in rows:
    check_witness(u, v, data)
print('All 2,386 additional slopes excluded.')
~~~
