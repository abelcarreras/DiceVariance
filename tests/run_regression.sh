#!/usr/bin/env bash
# Run DiceVar on each example case and compare the final variance with its
# reference value.
#
# usage: run_regression.sh <DiceVar binary> <examples dir> <reference file> [rel_tol (default 1e-12)]
#
# The reference file lists "<case> <variance>" pairs ('#' starts a comment);
# <case> is a subdirectory of <examples dir> holding FCIDUMP and dets.bin.
# Cases without such a directory are skipped.
# Exit code: 0 all run cases passed, 1 some case failed, 77 no case was run.
set -u

if [[ $# -lt 3 ]]; then
    echo "usage: $0 <DiceVar binary> <examples dir> <reference file> [rel_tol]" >&2
    exit 2
fi

bin="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
examples=$2
reffile=$3
rtol=${4:-1e-12}

ran=0
failed=0
while read -r name ref _; do
    [[ -z "${name:-}" || "$name" == \#* ]] && continue
    dir="$examples/$name"
    if [[ ! -f "$dir/FCIDUMP" || ! -f "$dir/dets.bin" ]]; then
        echo "SKIP  $name  (no FCIDUMP/dets.bin in $dir)"
        continue
    fi
    ran=$((ran + 1))

    out=$(cd "$dir" && "$bin" < /dev/null 2>&1)
    status=$?
    if [[ $status -ne 0 ]]; then
        echo "FAIL  $name  (exit code $status)"
        echo "$out" | tail -n 5 | sed 's/^/      /'
        failed=1
        continue
    fi

    value=$(echo "$out" | awk -F': *' '/^Final variance:/ {print $2}')
    total=$(echo "$out" | awk '$1 == "total" {print $2}')
    if [[ -z "$value" ]]; then
        echo "FAIL  $name  (no 'Final variance' in output)"
        failed=1
        continue
    fi

    # relative difference and verdict, computed in double precision by awk
    read -r verdict rdiff < <(awk -v a="$value" -v b="$ref" -v t="$rtol" 'BEGIN {
        d = a - b; if (d < 0) d = -d
        s = b;     if (s < 0) s = -s
        r = (s > 0) ? d / s : d
        printf "%s %.2e\n", (r <= t) ? "PASS" : "FAIL", r
    }')
    printf "%s  %-8s variance %s  reference %s  rel.diff %s  time %ss\n" \
        "$verdict" "$name" "$value" "$ref" "$rdiff" "${total:-?}"
    [[ "$verdict" == "PASS" ]] || failed=1
done < "$reffile"

if [[ $ran -eq 0 ]]; then
    echo "No test case found in $examples"
    exit 77
fi
exit $failed
