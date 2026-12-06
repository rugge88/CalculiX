#!/usr/bin/env python3
"""Benchmark 01 - Scordelis-Lo roof (lineare).

Genera i deck in decks/, li esegue con ccx, confronta uz al punto medio
del bordo libero con il riferimento -0.3024 (MacNeal & Harder 1985).
Scrive out/*.vtk (postprocessabile ovunque), data/convergence.csv,
img/convergence.png e stampa il report a due colonne.

Uso: CCX=/path/to/CalculiX python3 run.py
"""
import os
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
W_REF = -0.3024
MESHES = (8, 16, 24, 32)
ELTYPES = tuple(os.environ.get("ELTYPES", "S8R,US45").split(","))
MODE = "full"  # modello intero: no piani di simmetria su shell ccx


def gen_decks():
    os.makedirs(DECKS, exist_ok=True)
    for el in ELTYPES:
        for n in MESHES:
            path = os.path.join(DECKS, "scordelis_%s_n%d.inp" % (el, n))
            txt, outnode = gen.build(n, el)
            with open(path, "w") as f:
                f.write(txt)
    return outnode


def main():
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(DATA, exist_ok=True)
    os.makedirs(IMG, exist_ok=True)
    outnodes = {}
    os.makedirs(DECKS, exist_ok=True)
    for el in ELTYPES:
        for n in MESHES:
            txt, outnodes[(el, n)] = gen.build(n, el, MODE)
            with open(os.path.join(DECKS, "scordelis_%s_n%d.inp" % (el, n)), "w") as f:
                f.write(txt)
    rows = []
    for el in ELTYPES:
        for n in MESHES:
            name = "scordelis_%s_n%d" % (el, n)
            outnode = outnodes[(el, n)]
            src = os.path.join(DECKS, name + ".inp")
            wd = os.path.join(OUT, name)
            os.makedirs(wd, exist_ok=True)
            with open(os.path.join(wd, name + ".inp"), "w") as f:
                f.write(open(src).read())
            r = subprocess.run([CCX, name], cwd=wd, capture_output=True, text=True)
            if r.returncode != 0:
                print("FALLITO %s (returncode %d)" % (name, r.returncode))
                rows.append((el, n, None, None))
                continue
            d = ccxout.dat_disp_last(os.path.join(wd, name + ".dat"))
            uz = d[outnode][2]
            err = abs(uz - W_REF) / abs(W_REF) * 100.0
            rows.append((el, n, uz, err))
            ccxout.frd_to_vtk(os.path.join(wd, name + ".frd"),
                              os.path.join(OUT, name + ".vtk"))
    with open(os.path.join(DATA, "convergence.csv"), "w") as f:
        f.write("elemento,n,uz,err_%_vs_-0.3024\n")
        for el, n, uz, err in rows:
            f.write("%s,%d,%s,%s\n" % (el, n, "%.8E" % uz if uz else "NA",
                                       "%.4f" % err if err is not None else "NA"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 5))
    for el in ELTYPES:
        xs = [r[1] for r in rows if r[0] == el and r[2] is not None]
        ys = [r[2] for r in rows if r[0] == el and r[2] is not None]
        ax.plot(xs, ys, "o-", label=el)
    ax.axhline(W_REF, color="k", ls="--", lw=1, label="riferimento -0.3024")
    ax.set_xlabel("elementi per bordo (quarto di modello)")
    ax.set_ylabel("uz al punto medio del bordo libero")
    ax.set_title("Scordelis-Lo roof - convergenza (ccx)")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(IMG, "convergence.png"), dpi=130)
    print("%-5s %4s %14s %10s" % ("elem", "n", "uz", "err %"))
    for el, n, uz, err in rows:
        print("%-5s %4d %14.6f %9.3f%%" % (el, n, uz, err) if uz is not None
              else "%-5s %4d  FALLITO" % (el, n))


if __name__ == "__main__":
    main()
