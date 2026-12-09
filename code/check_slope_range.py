"""Verify the elliptic and genus-two rank witnesses through denominator 330."""
import argparse
from ast import literal_eval
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import json
from math import gcd
import os
from pathlib import Path
import subprocess

from check_slope_descent import rank_bound

HERE = Path(__file__).resolve().parent
BOUND = 330


def gp(*, script=None, command=None, environment=None):
    args = ["gp", "-fq", "-s", "160M"]
    if script:
        args.append(str(HERE / script))
    result = subprocess.run(
        args, input=command, text=True, capture_output=True, check=True,
        env={**os.environ, **(environment or {})},
    )
    if result.stderr.strip():
        raise RuntimeError(result.stderr)
    return result.stdout.strip()


def primary_screen(bounds):
    lo, hi = bounds
    output = gp(script="check_slope_ranks.gp", environment={
        "MSS_SLOPE_FROM": str(lo), "MSS_SLOPE_TO": str(hi),
    })
    lines = output.splitlines()
    assert len(lines) == hi - lo + 1
    total, remaining = 0, set()
    for v, line in zip(range(lo, hi + 1), lines):
        denominator, count, values = line.split(" ", 2)
        admissible = {u for u in range(1, v) if gcd(u, v) == 1 and v != 2*u}
        assert int(denominator) == v and int(count) == len(admissible)
        survivors = literal_eval(values)
        assert survivors == sorted(set(survivors)) and set(survivors) <= admissible
        total += len(admissible)
        remaining.update((u, v) for u in survivors)
    return total, remaining


def elliptic_model(branches):
    differences = [b - branches[0] for b in branches[1:]]
    if len(differences) == 2:
        a, b = differences
        return [0, -a-b, 0, a*b, 0]
    common = gcd(*differences)
    a, b, c = [d // common for d in differences]
    factor = a*b*c
    return [0, a*b+a*c+b*c, 0, factor*(a+b+c), factor**2]


def check_witness(u, v, witness):
    kind, *data = witness
    cells = sorted({0, u, -u, v, -v, u+v, -u-v, v-u, u-v})
    if kind == 4:
        indices, expected = data
        assert len(indices) == 6 and indices == sorted(set(indices))
        assert set(indices) <= set(range(9))
        rank = rank_bound(tuple(cells[i] for i in indices))[-1]
        assert 0 <= rank == expected <= 1
        return
    if kind == 3:
        (branches,) = data
        assert len(branches) == 4 and set(branches) <= set(cells)
        assert branches == sorted(set(branches))
    else:
        assert kind in (1, 2, 6)
        midpoint, selected = data
        distances = {0} | {b - a for a, b in combinations(cells, 2) if a+b == midpoint}
        assert len(selected) == (4 if kind == 2 else 3)
        assert selected == sorted(set(selected)) and set(selected) <= distances
        branches = [d*d for d in selected]
    model = elliptic_model(branches)
    if kind == 6:
        assert (u, v) == (237, 317) and model == [0, -803912, 0, 71258759680, 0]
        result = gp(script="check_slope_central.gp")
        assert "Certified L(E,1)>" in result
        print(result, flush=True)
    else:
        result = gp(command=f"print(ellrank(ellinit({model}))[2])\n")
        assert result == "0", (u, v, model, result)


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1, help="parallel PARI processes")
    jobs = parser.parse_args().jobs
    rows = json.loads((HERE / "slope-witnesses-317.json").read_text())
    rows.extend(json.loads((HERE / "slope-witnesses-318-330.json").read_text()))
    witnesses = {(u, v): data for u, v, data in rows}
    assert len(witnesses) == len(rows)
    blocks = [(lo, min(lo + 9, BOUND)) for lo in range(1, BOUND + 1, 10)]
    total, remaining = 0, set()
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for count, survivors in pool.map(primary_screen, blocks):
            total += count
            remaining.update(survivors)
    assert remaining == set(witnesses) and total == 33104
    for (u, v), data in witnesses.items():
        check_witness(u, v, data)
    kinds = Counter(data[0] for data in witnesses.values())
    assert total - len(witnesses) == 32760 and kinds[4] == 303 and kinds[6] == 1
    print(f"{total} admissible slopes excluded. Primary elliptic {total-len(witnesses)}, "
          f"additional elliptic descent {kinds[1]+kinds[2]+kinds[3]}, "
          f"genus-two descent {kinds[4]}, analytic elliptic {kinds[6]}.")


if __name__ == "__main__":
    main()
