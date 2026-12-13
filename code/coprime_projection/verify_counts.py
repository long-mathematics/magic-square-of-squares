"""Validate a complete run against representation multiplicities.

python3 verify_counts.py counts22.log one-run.out
python3 verify_counts.py counts22.log logs/*.done

The files must cover the same interval and use 48 auxiliary primes.
This checks count and output consistency. It does not rerun the local tests.
"""
from pathlib import Path
from sys import argv

if not __debug__:
    raise SystemExit("Enable assertions")

if len(argv) < 3:
    raise SystemExit(__doc__)
rows = Path(argv[1]).read_text().splitlines()
assert len(rows) == 5
counts = {}
for line in rows:
    k, a = map(int, line.split())
    counts[k] = a
assert counts == {2: 462653488, 3: 4932974083, 4: 8427423555, 5: 3891623086, 6: 579959322}
templates = {2: 8, 3: 58, 4: 276, 5: 960, 6: 1920}
acc = dict.fromkeys(counts, 0)
parts = set()
for name in argv[2:]:
    path = Path(name)
    assert path.stem not in parts
    parts.add(path.stem)
    out = path.read_text().splitlines()
    assert len(out) == 6 and out[5] == "survivors 0", name
    for i, line in enumerate(out[:5], start=2):
        k, a, b = map(int, line.split())
        assert k == i and a >= 0 and b == a * templates[k]
        acc[k] += a
if len(parts) > 1:
    assert parts == {str(j) for j in range(len(parts))}
assert acc == counts
print("files", len(parts), "tuples", sum(acc.values()),
      "templates tested", sum(acc[k]*templates[k] for k in acc),
      "survivors 0")
