#!/usr/bin/env bash
# Run in the same directory as the compiled binaries and Python scripts.
set -euo pipefail
export LC_ALL=C
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
check_interval() {
    local B=$1 L=$2 n=$3 expected=$4
    ./edge_sieve "$B" "$L" 0 1000 "$n" > "$scratch/gpu.log"
    ./count_independent "$B" "$L" > "$scratch/counts"
    python3 verify_log.py "$B" "$scratch/counts" "$scratch/gpu.log" "$L" "$n"
    python3 edge_hits.py --offsets < "$scratch/gpu.log" | sort > "$scratch/hits"
    ./check_edges_integer "$B" "$L" "$n" | sort > "$scratch/integer"
    cmp "$scratch/hits" "$scratch/integer"
    test "$(wc -l < "$scratch/hits")" -eq "$expected"
}
check_interval 100000000 1 6 57
check_interval 100000000 1 7 4
check_interval 1000000000 500000000 6 502
check_interval 1000000000 500000000 7 32
check_interval 1000000000 1 8 1
printf '%s\n' 'All five survivor lists match.'
