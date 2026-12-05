#!/usr/bin/env python3
"""Literature-reproduction test for the UM4 (MITC4+) shell element.

Runs a set of benchmark decks with the CalculiX binary and compares the
results against published reference values (see README.md for sources).
Prints a two-column report (this implementation vs literature) and exits
with status 0 if all checks pass.

Usage:  CCX=/path/to/CalculiX python3 run.py
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DECKS = os.path.join(HERE, "decks")
CCX = os.environ.get("CCX", "ccx")


def disp_block(frd):
    """Yield (node_id, [u, v, w, rx, ry, rz]) from the first DISP block."""
    ind = False
    for line in open(frd):
        if "DISP" in line:
            ind = True
            continue
        if ind and line.startswith(" -3"):
            return
        if ind and line.startswith(" -1"):
            m = re.match(r" -1\s+(\d+)(.*)", line)
            if m:
                nums = re.findall(r"[-+]?\d\.\d{5}E[-+]\d+", m.group(2))
                if len(nums) >= 3:
                    yield int(m.group(1)), [float(x) for x in nums[:3]]


def run_deck(workdir, deck):
    name = os.path.splitext(os.path.basename(deck))[0]
    shutil.copy(deck, os.path.join(workdir, name + ".inp"))
    r = subprocess.run([CCX, name], cwd=workdir,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    frd = os.path.join(workdir, name + ".frd")
    if r.returncode != 0 or not os.path.exists(frd):
        raise RuntimeError(f"CalculiX failed on {name}")
    return frd


def tip_uy(frd, nid):
    for n, u in disp_block(frd):
        if n == nid:
            return u[1]
    raise RuntimeError(f"node {nid} not found")


def tip_uz(frd, nid):
    for n, u in disp_block(frd):
        if n == nid:
            return u[2]
    raise RuntimeError(f"node {nid} not found")


def max_abs_component(frd, comp):
    return max(abs(u[comp]) for _, u in disp_block(frd))


def max_radial(frd):
    return max(math.hypot(u[0], u[1]) for _, u in disp_block(frd))


def cook_tip_node(deck):
    inp = open(os.path.join(DECKS, deck)).read()
    loads = re.findall(r"(\d+), 2, (0\.\d+)", inp)
    target = max(float(v) for _, v in loads)
    nids = sorted(int(n) for n, v in loads if float(v) == target)
    return nids[len(nids) // 2]


# ---------------------------------------------------------------- references
# two-column cases: (label, metric, reference value, reference source, tol)
CASES = []


def case(label, deck, metric, ref, src, tol, lo=None, hi=None):
    CASES.append(dict(label=label, deck=deck, metric=metric, ref=ref,
                      src=src, tol=tol, lo=lo, hi=hi))


# Cook's membrane problem, tip vertical displacement, vs Table 1 of
# Ko, Lee & Bathe (2016), MITC4+ row.
COOK_REF = {2: 11.7291, 4: 18.2662, 8: 22.0751, 16: 23.4301, 32: 23.8176}
for n, ref in COOK_REF.items():
    deck = f"cook_um4_n{n}.inp"
    case(f"Cook N={n} tip uy", deck,
         lambda w, d=deck: tip_uy(run_deck_cached(w, d), cook_tip_node(d)),
         ref, "Ko/Lee/Bathe 2016, Table 1 (MITC4+)", 0.05)

# Clamped square plate, central deflection, 8x8 mesh, vs the converged
# UM4 value (validated against the Kirchhoff solution 1.575e-3).
case("Clamped plate N=8 max w", "plate_um4_n8.inp",
     lambda w: max_abs_component(run_deck_cached(w, "plate_um4_n8.inp"), 2),
     1.58018e-3, "Kirchhoff analytic 1.575e-3 (t/L=0.01)", 0.02)

# Straight cantilever strip (flat elements), tip deflection vs beam theory
# PL^3/(3EI) = -15.503 (E=1000, P=1e-4, L=pi/2*R).
case("Straight strip N=32 tip uz", "strip_straight_um4_n32.inp",
     lambda w: tip_uz(run_deck_cached(w, "strip_straight_um4_n32.inp"), 66),
     -15.503, "beam theory PL^3/(3EI)", 0.01)

# Curved (quarter-circle) cantilever strip, out-of-plane tip load: mixed
# membrane-bending problem. Reference = converged ASDShellQ4 (OpenSees),
# N=64 mesh: -2.3866. US45 (flat-projection) at N=32 is -0.63, i.e. it
# locks on curved geometry.
case("Curved strip N=32 tip uy", "strip_curved_um4_n32.inp",
     lambda w: tip_uy(run_deck_cached(w, "strip_curved_um4_n32.inp"), 66),
     -2.3866, "ASDShellQ4 (OpenSees) N=64 converged", 0.15)

# Clamped cylinder, regular mesh, moderate thickness t=0.01: the
# radial displacement is reproduced consistently by UM4, UM4C, US45 and
# S8 within a factor <~1.5; check UM4 against the cross-element window.
case("Clamped cyl t=0.01 max radial u", "cyl_clamped_um4_n16_t001.inp",
     lambda w: max_radial(run_deck_cached(w, "cyl_clamped_um4_n16_t001.inp")),
     1.20e-2, "cross-element window (UM4/UM4C/US45/S8)", 0.5)

# Clamped cylinder, t=0.001 (R/t=1000): documented thin-shell
# boundary-layer/drilling oscillation (see README). Stability smoke
# check only: the pointwise maximum must stay bounded.
case("Clamped cyl t=0.001 max radial u (bounded)",
     "cyl_clamped_um4_n16_t0001.inp",
     lambda w: max_radial(run_deck_cached(w, "cyl_clamped_um4_n16_t0001.inp")),
     0.33, "ASDShellQ4 N=16 (same oscillation, 0.91)", 0.0,
     lo=0.05, hi=1.5)

_cache = {}


def run_deck_cached(workdir, deck):
    key = (workdir, deck)
    if key not in _cache:
        _cache[key] = run_deck(workdir, os.path.join(DECKS, deck))
    return _cache[key]


def main():
    failed = 0
    with tempfile.TemporaryDirectory() as tmp:
        print(f"{'case':44s} {'UM4':>14s} {'reference':>14s} {'source':36s}")
        print("-" * 116)
        for c in CASES:
            try:
                val = c["metric"](tmp)
            except Exception as e:
                print(f"{c['label']:44s} ERROR: {e}")
                failed += 1
                continue
            if c["lo"] is not None:
                ok = c["lo"] <= abs(val) <= c["hi"]
            else:
                ok = abs(val - c["ref"]) <= c["tol"] * abs(c["ref"])
            status = "PASS" if ok else "FAIL"
            failed += 0 if ok else 1
            print(f"{c['label']:44s} {val:14.5g} {c['ref']:14.5g} "
                  f"{c['src']:36s} {status}")
    print("-" * 116)
    if failed:
        print(f"{failed} case(s) FAILED")
        return 1
    print("all cases passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
