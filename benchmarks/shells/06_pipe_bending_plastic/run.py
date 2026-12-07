#!/usr/bin/env python3
"""Benchmark 06 - Pipe bending elastoplastic collapse (3DNLG-8 style).

Curva M vs rotazione del tip; confronto con M_y = sy*pi*R^2*t e
M_p = 4*sy*R^2*t (thin-wall, perfectly plastic).
Scrive out/*.vtk, data/curve.csv, img/curve.png.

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
R, T, SY = gen.R, gen.T, gen.SY
MY = SY * 3.141592653589793 * R**2 * T
MP = 4.0 * SY * R**2 * T
M_LEVELS = [2000, 4000, 6000, 8000, 9817, 11000, 12500, 13500, 15000]
ELTYPES = ("S8R", "S3")


def tip_rotation(dat, nt=16):
    d = ccxout.dat_disp_last(dat)
    # nodi tip: cn(nx,0) e cn(nx, nt//2)
    nx = 16
    nt = 24
    j0 = nx * nt + 0 + 1
    j2 = nx * nt + (nt // 2) + 1
    if j0 in d and j2 in d:
        return (d[j2][2] - d[j0][2]) / (2 * R)
    return None


def main():
    for d in (OUT, DATA, IMG):
        os.makedirs(d, exist_ok=True)
    allc = {}
    for el in ELTYPES:
        pts = []
        for M in M_LEVELS:
            name = "pipe_%s_M%g" % (el, M)
            txt, tip = gen.build(16, 24, el, M)
            wd = os.path.join(OUT, name)
            os.makedirs(wd, exist_ok=True)
            with open(os.path.join(wd, name + ".inp"), "w") as f:
                f.write(txt)
            r = subprocess.run([CCX, name], cwd=wd, capture_output=True, text=True)
            if r.returncode != 0:
                print("FALLITO %s" % name)
                continue
            th = tip_rotation(os.path.join(wd, name + ".dat"))
            if th is not None:
                pts.append((M, th))
            ccxout.frd_to_vtk(os.path.join(wd, name + ".frd"),
                              os.path.join(OUT, name + ".vtk"))
        allc[el] = pts
    with open(os.path.join(DATA, "curve.csv"), "w") as f:
        f.write("elemento,M,theta_tip\n")
        for el, pts in sorted(allc.items()):
            for M, th in pts:
                f.write("%s,%.6E,%.8E\n" % (el, M, th))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 5))
    for el, pts in sorted(allc.items()):
        ax.plot([p[1] for p in pts], [p[0] for p in pts], "o-", ms=4, label=el)
    ax.axvline(MY, color="gray", ls=":", label="M_y=%.0f" % MY)
    ax.axvline(MP, color="k", ls="--", label="M_p=%.0f" % MP)
    ax.set_xlabel("rotazione tip (rad)")
    ax.set_ylabel("M (momento)")
    ax.set_title("Pipe bending elastoplastic - curva M-theta (ccx)")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(IMG, "curve.png"), dpi=130)
    print("M_y=%.0f  M_p=%.0f" % (MY, MP))
    for el, pts in sorted(allc.items()):
        for M, th in pts:
            print("%s  M=%8.0f  theta=% .6f" % (el, M, th))


if __name__ == "__main__":
    main()
