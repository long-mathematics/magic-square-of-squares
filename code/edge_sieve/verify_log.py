#!/usr/bin/env python3
"""Check one complete edge-sieve log against an independent count.

python3 verify_log.py B counts scan.log [L [number_of_primes]]

No batch skips, all prefix lengths. For 32 primes require zero survivors.
This checks accounting and output integrity. It does not repeat the sieve.
"""
from pathlib import Path
from sys import argv
from hashlib import sha256
from edge_hits import decode

if not __debug__ or not 4 <= len(argv) <= 6:
    raise SystemExit(__doc__)
B = int(argv[1])
L = int(argv[4]) if len(argv) > 4 else 1
n = int(argv[5]) if len(argv) > 5 else 32
assert 1 <= L <= B <= 10**16 and 6 <= n <= 32
expected = {}
centers = raw = repeats = peak = 0
*plans, totals = Path(argv[2]).read_text().splitlines()
for line in plans:
    kind, *fields = line.split()
    assert kind == "plan"
    k, mode, items, pairs, invalid, repeated, maximum = map(int, fields)
    assert 2 <= k <= 11 and 0 <= mode < 3
    assert 0 <= invalid <= items and 0 <= repeated <= pairs
    assert 1 <= maximum <= min(2**36, pairs)
    if mode == 0:
        centers += items-invalid
    raw += pairs
    repeats += repeated
    peak = max(peak, maximum)
    assert (k, mode) not in expected
    expected[k, mode] = (items, pairs)
assert totals == (f"centers {centers} all {raw} pairs {raw-repeats} "
                  f"repeated {repeats} max {peak}")
observed = {}
count = done = jobs = blocks = primary = final = pending = biggest = 0
digest = sha256()
finished = False
with Path(argv[3]).open() as stream:
    fields = next(stream).split()
    assert fields[:-1] == f"range {L} {B} layers 1 10 auxiliaries {n} first 0 last".split()
    last = int(fields[-1])
    for line in stream:
        assert not finished
        kind, *fields = line.split()
        if kind == "hit":
            assert not observed
            e, _, _ = decode(fields)
            assert L <= e <= B
            pending += 1
        elif kind == "batch":
            assert not observed and len(fields) == 9
            j, q, b, c, h, s = map(int, fields[:6])
            assert j == count and 0 < q <= 2**18 and q <= b <= 10**8
            assert 0 < c <= 2**36 and 0 <= s <= h <= min(c, 2**25)
            assert s == pending and s <= 2**20
            # The digest deliberately ignores hardware-dependent times.
            digest.update(f"{j} {q} {b} {c} {h} {s}\n".encode())
            pending = 0
            count += 1
            jobs += q
            blocks += b
            done += c
            primary += h
            final += s
            biggest = max(h, biggest)
            assert done == int(fields[-1])
        elif kind == "plan":
            k, mode, items, pairs = map(int, fields)
            assert (k, mode) not in observed
            observed[k, mode] = (items, pairs)
        else:
            assert kind == "totals" and len(fields) == 6
            assert list(map(int, fields[:5])) == [count, raw, done, primary, final]
            finished = True
assert finished and count < last and done == raw and not pending
assert observed == expected
if n == 32:
    assert not final
print(totals)
print("batches", count, "jobs", jobs, "blocks", blocks)
print("primary", primary, "peak", biggest, "final", final)
print("batch digest", digest.hexdigest())
