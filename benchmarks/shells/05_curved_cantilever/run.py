#!/usr/bin/env python3
"""Benchmark 05 - Curved cantilever, transverse end load (NAFEMS 3DNLG-5).

Spostamenti del tip a P=300/450/600 vs riferimento NAFEMS R0024
(40.43/48.67/53.58 per componente). Scrive out/*.vtk, data/results.csv,
img/curve.png.

Uso: CCX=/path/to/CalculiX python3 run.py
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
import ccxout  # noqa: E402
import gen  # noqa: E402

OUT = os.path.join(HERE, "out")
DATA = os.path.join(HERE, "data")
IMG = os.path.join(HERE, "img")
CCX = os.environ.get("CCX", "CalculiX")
MESHES = ((8, 1), (16, 2), (32, 4))
ELTYPES = ("S8R", "S3")
P_LEVELS = (300.0, 450.0, 600.0)
REF = {300.0: 40.43, 450.0: 48.67, 600.0: 53.58}


def main():
    for d in (OUT, DATA, IMG):
        os.makedirs(d, exist_ok=True)
    rows = []
    for el in ELTYPES:
        for na, nw in MESHES:
            for P in P_LEVELS:
                name = "curved_%s_na%d_nw%d_P%g" % (el, na, nw, P)
                txt, tip = gen.build(na, nw, el, P)
                wd = os.path.join(OUT, name)
                os.makedirs(wd, exist_ok=True)
                with open(os.path.join(wd, name + ".inp"), "w") as f:
                    f.write(txt)
                r = subprocess.run([CCX, name], cwd=wd, capture_output=True, text=True)
                if r.returncode != 0:
                    print("FALLITO %s" % name)
                    continue
                d = ccxout.dat_disp_last(os.path.join(wd, name + ".dat"))
                mid = tip[len(tip) // 2]
                if mid not in d:
                    print("nodo tip mancante in %s" % name)
                    continue
                u = d[mid]
                w = (u[0]**2 + u[1]**2 + u[2]**2) ** 0.5
                err = abs(w - REF[P]) / REF[P] * 100.0
                rows.append((el, na, nw, P, u[0], u[1], u[2], w, err))
                ccxout.frd_to_vtk(os.path.join(wd, name + ".frd"),
                                  os.path.join(OUT, name + ".vtk"))
    with open(os.path.join(DATA, "results.csv"), "w") as f:
        f.write("elemento,na,nw,P,ux,uy,uz,w,err_%_vs_NAFEMS\n")
        for r in rows:
            f.write("%s,%d,%d,%.6E,%.6E,%.6E,%.6E,%.6E,%.4f\n" % r)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 5))
    for el in ELTYPES:
        for na, nw in MESHES:
            xs = [r[3] for r in rows if r[0] == el and r[1] == na and r[2] == nw]
            ys = [r[7] for r in rows if r[0] == el and r[1] == na and r[2] == nw]
            if xs:
                ax.plot(xs, ys, "o-", ms=4, label="%s %dx%d" % (el, na, nw))
    ax.plot(P_LEVELS, [REF[p] for p in P_LEVELS], "ks--", label="NAFEMS R0024")
    ax.set_xlabel("P")
    ax.set_ylabel("|u| al tip")
    ax.set_title("3DNLG-5 curved cantilever - ccx NLGEOM")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(IMG, "curve.png"), dpi=130)
    print("%-4s %3s %2s %6s %9s %9s %9s %9s %7s" % ("el", "na", "nw", "P", "ux", "uy", "uz", "|u|", "err%"))
    for r in rows:
        print("%-4s %3d %2d %6.0f %9.3f %9.3f %9.3f %9.3f %6.2f%%" % (r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8]))


if __name__ == "__main__":
    main()
