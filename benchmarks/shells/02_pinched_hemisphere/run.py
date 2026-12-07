#!/usr/bin/env python3
"""Benchmark 02 - Pinched hemisphere NAFEMS 3DNLG-9 (NLGEOM).

Confronta la curva P vs spostamento radiale nei punti A (sotto carico,
-x) e B (+y) con la curva di riferimento NAFEMS R0024 / Abaqus S4R.
Scrive out/*.vtk, data/curves.csv, img/curve.png.

Uso: CCX=/path/to/CalculiX python3 run.py
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
import ccxout  # noqa: E402
import gen  # noqa: E402

DECKS = os.path.join(HERE, "decks")
OUT = os.path.join(HERE, "out")
DATA = os.path.join(HERE, "data")
IMG = os.path.join(HERE, "img")
CCX = os.environ.get("CCX", "CalculiX")
MESHES = (8, 12, 16)
ELTYPES = tuple(os.environ.get("ELTYPES", "S8R,S3").split(","))
PMAX = 100.0
P_LEVELS = (2, 40, 60, 100)  # P=2: rif. Belytschko 0.0924; 40/60/100: livelli NAFEMS 3DNLG-9
REF_P, REF_UX = 2.0, 0.0924  # Belytschko et al. / MITC: P=2 per punto, u_radiale in A
NAFEMS_REF = {40: (-3.26, 2.32), 60: (-4.34, 2.82), 100: (-5.90, 3.41)}  # A(ux), B(uy), Abaqus S4R


def parse_dat_curves(dat):
    """Ritorna lista di (time, {node:(u,v,w)}) da tutti i blocchi del .dat."""
    with open(dat) as f:
        txt = f.read()
    out = []
    for m in re.finditer(r"displacements \(vx,vy,vz\) for set \S+ and time\s+(\S+)\n(.*?)(?=\n\n|\Z)", txt, re.S):
        t = float(m.group(1))
        d = {}
        for line in m.group(2).splitlines():
            p = line.split()
            if len(p) == 4:
                try:
                    d[int(p[0])] = (float(p[1]), float(p[2]), float(p[3]))
                except ValueError:
                    pass
        if d:
            out.append((t, d))
    return out


def main():
    for d in (DECKS, OUT, DATA, IMG):
        os.makedirs(d, exist_ok=True)
    all_curves = {}
    for el in ELTYPES:
        for n in MESHES:
            curves = []
            nodeA = nodeB = None
            for P in P_LEVELS:
                name = "pinched_%s_n%d_P%g" % (el, n, P)
                txt, nodeA, nodeB = gen.build(n, el, P)
                wd = os.path.join(OUT, name)
                os.makedirs(wd, exist_ok=True)
                with open(os.path.join(wd, name + ".inp"), "w") as f:
                    f.write(txt)
                r = subprocess.run([CCX, name], cwd=wd, capture_output=True, text=True)
                if r.returncode != 0:
                    print("FALLITO %s" % name)
                    continue
                d = ccxout.dat_disp_last(os.path.join(wd, name + ".dat"))
                if nodeA in d:
                    curves.append((P / PMAX, d))
            all_curves[(el, n)] = (nodeA, nodeB, curves)
            wd = os.path.join(OUT, "pinched_%s_n%d_P%g" % (el, n, PMAX))
            ccxout.frd_to_vtk(os.path.join(wd, "pinched_%s_n%d_P%g.frd" % (el, n, PMAX)),
                              os.path.join(OUT, "pinched_%s_n%d.vtk" % (el, n)))
    with open(os.path.join(DATA, "curves.csv"), "w") as f:
        f.write("elemento,n,P,ux_A,uy_B\n")
        for (el, n), (nodeA, nodeB, curves) in sorted(all_curves.items()):
            for t, d in curves:
                P = t * PMAX
                ua = d.get(nodeA, (0, 0, 0))[0]
                ub = d.get(nodeB, (0, 0, 0))[1]
                f.write("%s,%d,%.6E,%.8E,%.8E\n" % (el, n, P, ua, ub))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for (el, n), (nodeA, nodeB, curves) in sorted(all_curves.items()):
        Ps = [t * PMAX for t, _ in curves]
        axes[0].plot(Ps, [d[nodeA][0] for _, d in curves], "o-", ms=3, label="%s n=%d" % (el, n))
        axes[1].plot(Ps, [d[nodeB][1] for _, d in curves], "o-", ms=3, label="%s n=%d" % (el, n))
    axes[0].set_title("punto A (sotto carico, -x)")
    axes[1].set_title("punto B (+y)")
    for ax in axes:
        ax.set_xlabel("P")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
    fig.suptitle("Pinched hemisphere 3DNLG-9 - curva P-spostamento (ccx NLGEOM)")
    fig.tight_layout()
    fig.savefig(os.path.join(IMG, "curve.png"), dpi=130)
    for (el, n), (nodeA, nodeB, curves) in sorted(all_curves.items()):
        if curves:
            t, d = curves[-1]
            print("%s n=%2d  Pmaxraggiunto=%7.1f  |ux_A|=% .5f  uy_B=% .5f" % (
                el, n, t * PMAX, abs(d[nodeA][0]), d[nodeB][1]))
            for tt, dd in curves:
                P = tt * PMAX
                if abs(P - REF_P) < 1e-9:
                    err = abs(abs(dd[nodeA][0]) - REF_UX) / REF_UX * 100
                    print("    -> a P=%g: |ux_A|=%.5f  rif=%.4f  errore=%.2f%%" % (
                        P, abs(dd[nodeA][0]), REF_UX, err))
                if P in NAFEMS_REF:
                    ra, rb = NAFEMS_REF[P]
                    print("    -> a P=%g (NAFEMS): ux_A=% .4f (rif % .2f)  uy_B=% .4f (rif % .2f)" % (
                        P, dd[nodeA][0], ra, dd[nodeB][1], rb))


if __name__ == "__main__":
    main()
