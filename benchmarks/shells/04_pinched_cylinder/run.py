#!/usr/bin/env python3
"""Benchmark 04 - Pinched cylinder (MacNeal-Harder), modello INTERO.

u_z al nodo caricato (P=1) vs riferimento -1.8248e-5.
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
MESHES = ((8, 16), (16, 32), (24, 48))
ELTYPES = tuple(os.environ.get("ELTYPES", "S8R,US45").split(","))
W_REF = -1.8248e-5


def main():
    for d in (OUT, DATA, IMG):
        os.makedirs(d, exist_ok=True)
    rows = []
    for el in ELTYPES:
        for nx, nt in MESHES:
            name = "cyl_full_%s_%dx%d" % (el, nx, nt)
            txt, nload = gen.build(nx, nt, el, 1.0)
            wd = os.path.join(OUT, name)
            os.makedirs(wd, exist_ok=True)
            with open(os.path.join(wd, name + ".inp"), "w") as f:
                f.write(txt)
            r = subprocess.run([CCX, name], cwd=wd, capture_output=True, text=True)
            if r.returncode != 0:
                print("FALLITO %s" % name)
                rows.append((el, nx, nt, None, None))
                continue
            d = ccxout.dat_disp_last(os.path.join(wd, name + ".dat"))
            uz = d[nload][2]
            err = abs(uz - W_REF) / abs(W_REF) * 100.0
            rows.append((el, nx, nt, uz, err))
            ccxout.frd_to_vtk(os.path.join(wd, name + ".frd"),
                              os.path.join(OUT, name + ".vtk"))
    with open(os.path.join(DATA, "convergence.csv"), "w") as f:
        f.write("elemento,nx,nt,uz,err_%_vs_-1.8248e-5\n")
        for el, nx, nt, uz, err in rows:
            f.write("%s,%d,%d,%s,%s\n" % (el, nx, nt, "%.8E" % uz if uz else "NA",
                                          "%.4f" % err if err is not None else "NA"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 5))
    for el in ELTYPES:
        xs = [r[1] for r in rows if r[0] == el and r[3] is not None]
        ys = [r[3] / W_REF for r in rows if r[0] == el and r[3] is not None]
        if xs:
            ax.plot(xs, ys, "o-", label=el)
    ax.axhline(1.0, color="k", ls="--", lw=1, label="rif -1.8248e-5")
    ax.set_xlabel("divisioni assiali (nx)")
    ax.set_ylabel("uz / uz_rif")
    ax.set_title("Pinched cylinder FULL - convergenza (ccx)")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(IMG, "convergence.png"), dpi=130)
    print("%-5s %4s %4s %14s %10s" % ("elem", "nx", "nt", "uz", "err %"))
    for el, nx, nt, uz, err in rows:
        print("%-5s %4d %4d %14.6E %9.3f%%" % (el, nx, nt, uz, err) if uz is not None
              else "%-5s %4d %4d  FALLITO" % (el, nx, nt))


if __name__ == "__main__":
    main()
