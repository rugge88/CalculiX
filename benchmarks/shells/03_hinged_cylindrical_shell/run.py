#!/usr/bin/env python3
"""Benchmark 03 - Hinged cylindrical shell snap-through (Sze et al. 2004).

Controllo di spostamento w al nodo centrale (ccx non ha Riks), si legge la
reazione P=RF3. Confronta la curva P-w con Sze et al. 2004 (Tabella 9a).
Scrive out/*.vtk, data/curve.csv, img/curve.png.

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

OUT = os.path.join(HERE, "out")
DATA = os.path.join(HERE, "data")
IMG = os.path.join(HERE, "img")
CCX = os.environ.get("CCX", "CalculiX")
MESHES = (8, 12, 16)
ELTYPES = ("S8R",)  # S3 sul pannello intero: matrice singolare (meccanismo, no drilling)
W_LEVELS = tuple(range(2, 42, 2))  # curva P-w fino a P ben oltre 3000 N (rif. Sze et al. 2004)


def parse_rf(dat, node):
    with open(dat) as f:
        txt = f.read()
    blocks = re.split(r"forces \(fx,fy,fz\)", txt)
    for line in blocks[-1].splitlines():
        p = line.split()
        if len(p) >= 4:
            try:
                if int(p[0]) == node:
                    return float(p[3])
            except ValueError:
                pass
    return None


def main():
    for d in (OUT, DATA, IMG):
        os.makedirs(d, exist_ok=True)
    allc = {}
    for el in ELTYPES:
        for n in MESHES:
            pts = []
            for w in W_LEVELS:
                name = "hinged_%s_n%d_w%g" % (el, n, w)
                txt, nc = gen.build(n, el, w)
                wd = os.path.join(OUT, name)
                os.makedirs(wd, exist_ok=True)
                with open(os.path.join(wd, name + ".inp"), "w") as f:
                    f.write(txt)
                r = subprocess.run([CCX, name], cwd=wd, capture_output=True, text=True)
                if r.returncode != 0:
                    continue
                rf = parse_rf(os.path.join(wd, name + ".dat"), nc)
                if rf is not None:
                    pts.append((w, rf))
            allc[(el, n)] = pts
            wmax = W_LEVELS[-1]
            wd = os.path.join(OUT, "hinged_%s_n%d_w%g" % (el, n, wmax))
            frd = os.path.join(wd, "hinged_%s_n%d_w%g.frd" % (el, n, wmax))
            if os.path.exists(frd):
                ccxout.frd_to_vtk(frd, os.path.join(OUT, "hinged_%s_n%d.vtk" % (el, n)))
    with open(os.path.join(DATA, "curve.csv"), "w") as f:
        f.write("elemento,n,w,P\n")
        for (el, n), pts in sorted(allc.items()):
            for w, P in pts:
                f.write("%s,%d,%.6E,%.8E\n" % (el, n, w, P))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 5))
    for (el, n), pts in sorted(allc.items()):
        if pts:
            ax.plot([p[0] for p in pts], [p[1] for p in pts], "o-", ms=3, label="%s n=%d" % (el, n))
    ax.set_xlabel("w prescribed al centro (mm)")
    ax.set_ylabel("P = reazione (N)")
    ax.set_title("Hinged cylindrical shell - snap-through (ccx, controllo di spostamento)")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(IMG, "curve.png"), dpi=130)
    for (el, n), pts in sorted(allc.items()):
        if pts:
            pmax = min(pts, key=lambda p: p[1])
            print("%s n=%2d  |P|max=%.1f N a w=%.1f mm, punti=%d" % (el, n, -pmax[1], pmax[0], len(pts)))


if __name__ == "__main__":
    main()
