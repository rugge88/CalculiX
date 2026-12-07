#!/bin/bash
# Run all U1 user-beam decks and compare the .dat output against the
# committed references.
#
# Usage:   test/run_userbeam_tests.sh [/path/to/CalculiX]
# Default binary: ../build/CalculiX relative to the repo root.
#
# Comparison: token-wise; a token pair passes if equal as text or
# within atol=1e-6 OR rtol=1e-4 (round-off noise on some decks is
# machine dependent; userbeam3 eigenvector components deviate at
# round-off level even between machines).

set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/.." && pwd)"
CCX="${1:-$REPO/build/CalculiX}"

if [ ! -x "$CCX" ]; then
    echo "CalculiX binary not found: $CCX" >&2
    echo "usage: $0 [/path/to/CalculiX]" >&2
    exit 2
fi

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

pass=0; fail=0; failed=""
for inp in "$HERE"/userbeam*.inp; do
    b="$(basename "$inp" .inp)"
    [ -f "$HERE/$b.dat.ref" ] || continue
    mkdir -p "$WORK/$b"
    cp "$inp" "$WORK/$b/"
    (cd "$WORK/$b" && "$CCX" "$b" >ccx.log 2>&1)
    if [ ! -f "$WORK/$b/$b.dat" ]; then
        echo "FAIL $b (no .dat produced)"
        fail=$((fail+1)); failed="$failed $b"
        continue
    fi
    if python3 - "$WORK/$b/$b.dat" "$HERE/$b.dat.ref" <<'EOF'
import sys
atol, rtol = 1e-6, 1e-4
a = open(sys.argv[1]).read().split()
b = open(sys.argv[2]).read().split()
if len(a) != len(b):
    sys.exit(1)
for x, y in zip(a, b):
    if x == y:
        continue
    try:
        fx, fy = float(x), float(y)
    except ValueError:
        sys.exit(1)
    if abs(fx - fy) > atol + rtol * abs(fy):
        sys.exit(1)
sys.exit(0)
EOF
    then
        echo "PASS $b"
        pass=$((pass+1))
    else
        echo "FAIL $b"
        fail=$((fail+1)); failed="$failed $b"
    fi
done

echo "----"
echo "userbeam suite: $pass passed, $fail failed"
[ "$fail" -eq 0 ] || { echo "failed decks:$failed"; exit 1; }
