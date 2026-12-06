#!/usr/bin/env python3
"""Benchmark 04 - Pinched cylinder (MacNeal-Harder, lineare).

u_z al nodo caricato vs riferimento -1.8248e-5, convergenza mesh S8R/S8/S3.
Scrive out/*.vtk, data/convergence.csv, img/convergence.png.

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
MESHES = (8, 16, 32, 64)
ELTYPES = ("S8R", "S3", "US45", "S4R", "UM4")
W_REF = -1.8248e-5


def main():
    for d in (OUT, DATA, IMG):
        os.makedirs(d, exist_ok=True)
    rows = []
    for el in ELTYPES:
        for n in MESHES:
            name = "pinched_cyl_%s_n%d" % (el, n)
            txt, nload = gen.build(n, el)
            wd = os.path.join(OUT, name)
            os.makedirs(wd, exist_ok=True)
            with open(os.path.join(wd, name + ".inp"), "w") as f:
                f.write(txt)
            r = subprocess.run([CCX, name], cwd=wd, capture_output=True, text=True)
            if r.returncode != 0:
                print("FALLITO %s" % name)
                rows.append((el, n, None, None))
                continue
            d = ccxout.dat_disp_last(os.path.join(wd, name + ".dat"))
            uz = d[nload][2]
            err = abs(uz - W_REF) / abs(W_REF) * 100.0
            rows.append((el, n, uz, err))
            ccxout.frd_to_vtk(os.path.join(wd, name + ".frd"),
                              os.path.join(OUT, name + ".vtk"))
    with open(os.path.join(DATA, "convergence.csv"), "w") as f:
        f.write("elemento,n,uz,err_%_vs_-1.8248e-5\n")
        for el, n, uz, err in rows:
            f.write("%s,%d,%s,%s\n" % (el, n, "%.8E" % uz if uz else "NA",
                                       "%.4f" % err if err is not None else "NA"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 5))
    for el in ELTYPES:
        xs = [r[1] for r in rows if r[0] == el and r[2] is not None]
        ys = [r[2] / W_REF for r in rows if r[0] == el and r[2] is not None]
        ax.plot(xs, ys, "o-", label=el)
    ax.axhline(1.0, color="k", ls="--", lw=1, label="rif -1.8248e-5")
    ax.set_xlabel("elementi per bordo (ottavo di modello)")
    ax.set_ylabel("uz / uz_rif")
    ax.set_title("Pinched cylinder - convergenza (ccx)")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(IMG, "convergence.png"), dpi=130)
    print("%-5s %4s %14s %10s" % ("elem", "n", "uz", "err %"))
    for el, n, uz, err in rows:
        print("%-5s %4d %14.6E %9.3f%%" % (el, n, uz, err) if uz is not None
              else "%-5s %4d  FALLITO" % (el, n))


if __name__ == "__main__":
    main()
