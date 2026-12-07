#!/usr/bin/env python3
"""Deck CalculiX: hinged cylindrical shell (snap-through), Sze et al. 2004.

Pannello cilindrico R=2540, lunghezza 2L=508 (x in [-254,254]), semi-angolo
0.1 rad (theta in [-0.1,0.1]), spessore h=12.7, E=3102.75, nu=0.3.
Pannello INTERO: bordi reali incernierati (dof 1-3 = 0) su x=+-254 e
theta=+-0.1 (vincoli sufficienti da soli, niente simmetria su shell).

Controllo di spostamento: w prescribed in -z al nodo centrale;
si legge la reazione RF3 = P. ccx non ha Riks -> run separati per w.

Uso: gen.py --n 16 --eltype S8R --w 20 --out hinged_full_S8R_n16_w20.inp
"""
import argparse
import math

R = 2540.0
L = 254.0
TH = 0.1
H = 12.7
E = 3102.75
NU = 0.3


def build(n, eltype, w):
    nx = nt = n  # n pari: il nodo centrale cade su (0,0)

    def cn(i, j):
        return i * (nt + 1) + j + 1

    ncor = (nx + 1) * (nt + 1)

    def mx(i, j):
        return ncor + i * (nt + 1) + j + 1

    def mt(i, j):
        return ncor + nx * (nt + 1) + i * nt + j + 1

    def xyz(i, j):
        x = -L + 2.0 * L * i / nx
        th = -TH + 2.0 * TH * j / nt
        return (x, R * math.sin(th), R * math.cos(th))

    lines = ["*HEADING", "hinged cylindrical shell snap-through FULL n=%d %s w=%g" % (n, eltype, w), "*NODE"]
    for i in range(nx + 1):
        for j in range(nt + 1):
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % ((cn(i, j),) + xyz(i, j)))
    hexmode = eltype in ("UM6", "UM7")
    quad4 = False
    if hexmode:  # strato esterno a R+h/2 per continuum-shell UM6/UM7
        base = (nx + 1) * (nt + 1)
        for i in range(nx + 1):
            for j in range(nt + 1):
                x = -L + 2.0 * L * i / nx
                th = -TH + 2.0 * TH * j / nt
                r = R + H / 2.0
                lines.append("%8d, %14.8E, %14.8E, %14.8E" % (base + cn(i, j), x, r * math.sin(th), r * math.cos(th)))
    if eltype in ("S8", "S8R") and not hexmode:  # nodi midside solo per elementi a 8 nodi
        for i in range(nx):
            for j in range(nt + 1):
                x = -L + 2.0 * L * (i + 0.5) / nx
                th = -TH + 2.0 * TH * j / nt
                lines.append("%8d, %14.8E, %14.8E, %14.8E" % (mx(i, j), x, R * math.sin(th), R * math.cos(th)))
        for i in range(nx + 1):
            for j in range(nt):
                x = -L + 2.0 * L * i / nx
                th = -TH + 2.0 * TH * (j + 0.5) / nt
                lines.append("%8d, %14.8E, %14.8E, %14.8E" % (mt(i, j), x, R * math.sin(th), R * math.cos(th)))
    if hexmode:
        base = (nx + 1) * (nt + 1)
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for i in range(nx):
            for j in range(nt):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d" % (
                    eid, cn(i, j), cn(i + 1, j), cn(i + 1, j + 1), cn(i, j + 1),
                    base + cn(i, j), base + cn(i + 1, j), base + cn(i + 1, j + 1), base + cn(i, j + 1)))
    elif eltype in ("S8", "S8R"):
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for i in range(nx):
            for j in range(nt):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d" % (
                    eid, cn(i, j), cn(i + 1, j), cn(i + 1, j + 1), cn(i, j + 1),
                    mx(i, j), mt(i + 1, j), mx(i, j + 1), mt(i, j)))
    elif eltype == "S3":
        lines.append("*ELEMENT, TYPE=S3, ELSET=EALL")
        eid = 0
        for i in range(nx):
            for j in range(nt):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d" % (eid, cn(i, j), cn(i + 1, j), cn(i + 1, j + 1)))
                eid += 1
                lines.append("%8d, %8d, %8d, %8d" % (eid, cn(i, j), cn(i + 1, j + 1), cn(i + 1, j)))
    else:
        raise ValueError(eltype)

    def nset(name, ids):
        lines.append("*NSET, NSET=%s" % name)
        for k in range(0, len(ids), 16):
            ch = ids[k:k + 16]
            lines.append(", ".join(str(x) for x in ch) + ("," if k + 16 < len(ids) else ""))

    base = (nx + 1) * (nt + 1) if hexmode else 0
    def both(nid):
        return [nid, base + nid] if hexmode else [nid]
    nset("NXL", [n for j in range(nt + 1) for n in both(cn(0, j))])     # bordo x=-L incernierato
    nset("NXR", [n for j in range(nt + 1) for n in both(cn(nx, j))])    # bordo x=+L incernierato
    nset("NT0", [n for i in range(nx + 1) for n in both(cn(i, 0))])     # bordo theta=-0.1 incernierato
    nset("NTH", [n for i in range(nx + 1) for n in both(cn(i, nt))])    # bordo theta=+0.1 incernierato
    nc = cn(nx // 2, nt // 2)  # nodo centrale (0,0)
    nset("NC", both(nc))
    lines += ["*MATERIAL, NAME=EL", "*ELASTIC", "%14.8E, %14.8E" % (E, NU)]
    if hexmode:
        lines += ["*USER ELEMENT, TYPE=%s, NODES=8, MAXDOF=3, INTEGRATIONPOINTS=20" % eltype,
                  "*USER SECTION, ELSET=EALL, MATERIAL=EL, CONSTANTS=1", "%14.8E" % H]
    else:
        lines += ["*SHELL SECTION, ELSET=EALL, MATERIAL=EL", "%14.8E" % H]
    lines += [
        "*BOUNDARY", "NXL, 1, 3", "NXR, 1, 3", "NT0, 1, 3", "NTH, 1, 3",
        "*STEP, NLGEOM", "*STATIC", "0.1, 1.0, 1.0E-6, 1.0",
        "*BOUNDARY", "NC, 3, 3, %14.8E" % (-w),
        "*NODE PRINT, NSET=NC", "U, RF",
        "*NODE FILE", "U",
        "*END STEP",
    ]
    return "\n".join(lines) + "\n", nc


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--eltype", default="S8R", choices=["S8R", "S3", "UM6", "UM7"])
    ap.add_argument("--w", type=float, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    txt, nc = build(a.n, a.eltype, a.w)
    with open(a.out, "w") as f:
        f.write(txt)
    print("scritto %s (centro=%d)" % (a.out, nc))
