#!/bin/bash
# Run all US45 NLGEOM benchmark decks (both formulation modes) and
# compare the .dat output against the committed references.
#
# Usage:   test/run_us45nl_tests.sh [/path/to/CalculiX]
# Default binary: ../build/CalculiX relative to the repo root.
#
# The suite is dual-mode by construction: us45nl<name>.inp runs the
# TOTAL formulation (default), us45nl<name>_ul.inp runs the same
# deck with the explicit updated-Lagrangian opt-in (CONSTANTS=2,
# mode 1, *DEPVAR,4). Buckling decks have no _ul twin (the UL gate
# excludes the eigenvalue pass).
#
# Comparison: token-wise; a token pair passes if equal as text or
# within atol=1e-6 OR rtol=1e-4 (round-off noise on some decks is
# machine dependent; the annulus reference deviates by ~1e-8 abs on
# one ~1e-4 value even between machines, covered by atol).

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
for inp in "$HERE"/us45nl*.inp; do
    b="$(basename "$inp" .inp)"
    [ -f "$HERE/$b.dat.ref" ] || continue
    mkdir -p "$WORK/$b"
    cp "$inp" "$WORK/$b/"
    (cd "$WORK/$b" && "$CCX" "$b" >ccx.log 2>&1)
    if [ ! -f "$WORK/$b/$b.dat" ]; then
        echo "FAIL $b (no .dat produced; see $WORK/$b/ccx.log)"
        fail=$((fail+1)); failed="$failed $b"; continue
    fi
    if python3 - "$HERE/$b.dat.ref" "$WORK/$b/$b.dat" <<'EOF'
import sys
ATOL = 1e-6
RTOL = 1e-4
def toks(path):
    return [ln.rstrip('\n').split() for ln in open(path)]
a, b = toks(sys.argv[1]), toks(sys.argv[2])
if len(a) != len(b):
    print(f"line count {len(a)} vs {len(b)}"); sys.exit(1)
# global scale of the deck: near-zero components carry round-off
# noise whose magnitude scales with the physical size of the
# solution (e.g. uz ~ 1e-5 noise on the 2*pi ring deck with
# |u| ~ 10), so a pure per-token rtol is too strict for them
scale = 0.0
for row in a:
    for t in row:
        try:
            scale = max(scale, abs(float(t)))
        except ValueError:
            pass
for i, (ra, rb) in enumerate(zip(a, b)):
    if len(ra) != len(rb):
        print(f"line {i+1}: token count"); sys.exit(1)
    for x, y in zip(ra, rb):
        if x == y:
            continue
        try:
            fx, fy = float(x), float(y)
        except ValueError:
            print(f"line {i+1}: text differs: {x!r} vs {y!r}"); sys.exit(1)
        tol = max(ATOL, RTOL * max(abs(fx), abs(fy), scale))
        if abs(fx - fy) > tol:
            print(f"line {i+1}: {x} vs {y}"); sys.exit(1)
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
echo "us45nl dual-mode suite: $pass passed, $fail failed"
[ "$fail" -eq 0 ] || { echo "failed decks:$failed"; exit 1; }
exit 0
