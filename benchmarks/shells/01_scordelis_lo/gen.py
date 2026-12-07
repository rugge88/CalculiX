#!/usr/bin/env python3
"""Genera il deck CalculiX del benchmark Scordelis-Lo roof.

Geometria (MacNeal & Harder 1985): segmento cilindrico R=25, lunghezza 50,
angolo 80 deg, spessore t=0.25, E=4.32e8, nu=0, carico q=90 in -z.

Modalita':
- --mode full (default, raccomandato in ccx): modello intero, solo diaframmi
  a x=0 e x=50 (uy=uz=0). Nessun piano di simmetria: su shell ccx le BC di
  simmetria lasciano libere le rotazioni dei knots e rendono il modello soft.
- --mode quarter: quarto storico con simmetrie (da NON usare in ccx, soft).

Uso: gen.py --n 16 --eltype S8R --mode full --out scordelis_S8R_n16.inp
"""
import argparse
import math

R = 25.0
T = 0.25
E = 4.32e8
NU = 0.0
Q = 90.0
TH = math.radians(40.0)


def build(n, eltype, mode="full", layers=1):
    if mode == "full":
        nx, nth = n, 2 * n
        L = 50.0
        th0, th1 = -TH, TH
    else:
        nx, nth = n, n
        L = 25.0
        th0, th1 = 0.0, TH

    def cn(i, j):
        return i * (nth + 1) + j + 1

    ncor = (nx + 1) * (nth + 1)

    def mx(i, j):
        return ncor + i * (nth + 1) + j + 1

    def mt(i, j):
        return ncor + nx * (nth + 1) + i * nth + j + 1

    def th(j):
        return th0 + (th1 - th0) * j / nth

    lines = ["*HEADING", "Scordelis-Lo roof %s n=%d %s" % (mode, n, eltype), "*NODE"]
    for i in range(nx + 1):
        x = L * i / nx
        for j in range(nth + 1):
            t = th(j)
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % (cn(i, j), x, R * math.sin(t), R * math.cos(t)))
    for i in range(nx):
        for j in range(nth + 1):
            x = L * (i + 0.5) / nx
            t = th(j)
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % (mx(i, j), x, R * math.sin(t), R * math.cos(t)))
    for i in range(nx + 1):
        x = L * i / nx
        for j in range(nth):
            t = th(j) + (th(j + 1) - th(j)) / 2.0
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % (mt(i, j), x, R * math.sin(t), R * math.cos(t)))

    if eltype in ("S8", "S8R"):
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for i in range(nx):
            for j in range(nth):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d" % (
                    eid, cn(i, j), cn(i + 1, j), cn(i + 1, j + 1), cn(i, j + 1),
                    mx(i, j), mt(i + 1, j), mx(i, j + 1), mt(i, j)))
    elif eltype == "S3":
        lines.append("*ELEMENT, TYPE=S3, ELSET=EALL")
        eid = 0
        for i in range(nx):
            for j in range(nth):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d" % (eid, cn(i, j), cn(i + 1, j), cn(i + 1, j + 1)))
                eid += 1
                lines.append("%8d, %8d, %8d, %8d" % (eid, cn(i, j), cn(i + 1, j + 1), cn(i, j + 1)))
    elif eltype in ("US45", "UM4"):
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for i in range(nx):
            for j in range(nth):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d, %8d" % (
                    eid, cn(i, j), cn(i + 1, j), cn(i + 1, j + 1), cn(i, j + 1)))
    elif eltype == "S4R":
        lines.append("*ELEMENT, TYPE=S4R, ELSET=EALL")
        eid = 0
        for i in range(nx):
            for j in range(nth):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d, %8d" % (
                    eid, cn(i, j), cn(i + 1, j), cn(i + 1, j + 1), cn(i, j + 1)))
    elif eltype in ("C3D8", "C3D8R", "C3D8I", "UM6", "UM7"):
        noff = ncor + nx * (nth + 1) + (nx + 1) * nth  # offset primo strato solido
        for k in range(layers + 1):  # strati k=0..layers, da R-t/2 a R+t/2
            r = R - T / 2.0 + T * k / layers
            for i in range(nx + 1):
                x = L * i / nx
                for j in range(nth + 1):
                    t = th(j)
                    lines.append("%8d, %14.8E, %14.8E, %14.8E" % (noff + k * ncor + cn(i, j), x, r * math.sin(t), r * math.cos(t)))
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for k in range(layers):
            for i in range(nx):
                for j in range(nth):
                    eid += 1
                    lines.append("%8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d" % (
                        eid, noff + k * ncor + cn(i, j), noff + k * ncor + cn(i + 1, j), noff + k * ncor + cn(i + 1, j + 1), noff + k * ncor + cn(i, j + 1),
                        noff + (k + 1) * ncor + cn(i, j), noff + (k + 1) * ncor + cn(i + 1, j), noff + (k + 1) * ncor + cn(i + 1, j + 1), noff + (k + 1) * ncor + cn(i, j + 1)))
    else:
        raise ValueError(eltype)

    def nset(name, ids):
        lines.append("*NSET, NSET=%s" % name)
        for k in range(0, len(ids), 16):
            ch = ids[k:k + 16]
            lines.append(", ".join(str(x) for x in ch) + ("," if k + 16 < len(ids) else ""))

    nset("NX0", [cn(0, j) for j in range(nth + 1)])
    nset("NXL", [cn(nx, j) for j in range(nth + 1)])
    outnode = cn(nx // 2, nth)  # x=L/2, theta=+40 (punto medio bordo libero)
    if mode == "quarter":
        nset("NTH0", [cn(i, 0) for i in range(nx + 1)])
        outnode = cn(nx, nth)
    nset("NOUT", [outnode])
    if eltype in ("C3D8", "C3D8R", "C3D8I", "UM6", "UM7"):
        noff = ncor + nx * (nth + 1) + (nx + 1) * nth
        nset("NX0T", [noff + k * ncor + cn(0, j) for k in range(layers + 1) for j in range(nth + 1)])
        nset("NXLT", [noff + k * ncor + cn(nx, j) for k in range(layers + 1) for j in range(nth + 1)])
        if mode == "quarter":
            nset("NTH0T", [noff + k * ncor + cn(i, 0) for k in range(layers + 1) for i in range(nx + 1)])
        if mode == "full":
            outnode = noff + layers * ncor + cn(nx // 2, nth)
    lines += ["*NSET, NSET=NOUT", "%d" % outnode,
              "*MATERIAL, NAME=EL", "*ELASTIC", "%14.8E, %14.8E" % (E, NU)]
    if eltype in ("US45", "UM4"):
        lines += ["*USER ELEMENT, TYPE=%s, NODES=4, INTEGRATION POINTS=12, MAXDOF=6" % eltype,
                  "*USER SECTION, ELSET=EALL, MATERIAL=EL, CONSTANTS=1", "%14.8E" % T]
    elif eltype in ("UM6", "UM7"):
        lines += ["*USER ELEMENT, TYPE=%s, NODES=8, MAXDOF=3, INTEGRATIONPOINTS=20" % eltype,
                  "*USER SECTION, ELSET=EALL, MATERIAL=EL, CONSTANTS=1", "%14.8E" % T]
    elif eltype in ("C3D8", "C3D8R", "C3D8I"):
        lines += ["*SOLID SECTION, ELSET=EALL, MATERIAL=EL"]
    else:
        lines += ["*SHELL SECTION, ELSET=EALL, MATERIAL=EL", "%14.8E" % T]
    bnd = ["NX0, 2, 3", "NXL, 2, 3"]
    if mode == "quarter":
        bnd += ["NTH0, 2, 2"]
    if eltype in ("C3D8", "C3D8R", "C3D8I", "UM6", "UM7"):
        bnd += ["NX0T, 2, 3", "NXLT, 2, 3"]  # diaframmi su tutti gli strati
        if mode == "quarter":
            bnd += ["NTH0T, 2, 2"]
    lines += ["*BOUNDARY"] + bnd + ["*STEP", "*STATIC", "*CLOAD"]
    dx = L / nx
    dth = (th1 - th0) / nth
    two_layer = eltype in ("C3D8", "C3D8R", "C3D8I", "UM6", "UM7")
    nlay = layers + 1 if two_layer else 1
    loadnodes = [cn(i, j) for i in range(nx + 1) for j in range(nth + 1)]
    if two_layer:
        noff = ncor + nx * (nth + 1) + (nx + 1) * nth
        for k in range(1, layers + 1):
            loadnodes += [noff + k * ncor + cn(i, j) for i in range(nx + 1) for j in range(nth + 1)]
    for nid in loadnodes:
        if nid <= ncor:
            i, j = divmod(nid - 1, nth + 1)
        else:
            noff = ncor + nx * (nth + 1) + (nx + 1) * nth
            i, j = divmod(nid - 1 - noff, nth + 1) if nid - 1 - noff < (layers + 1) * ncor else (0, 0)
        lx = dx / 2.0 if (i == 0 or i == nx) else dx
        arc = R * dth / 2.0 if (j == 0 or j == nth) else R * dth
        f = -Q * lx * arc / nlay
        lines.append("%8d, 3, %14.8E" % (nid, f))
    lines += ["*NODE PRINT, NSET=NOUT", "U", "*NODE FILE", "U", "*END STEP"]
    return "\n".join(lines) + "\n", outnode


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--eltype", default="S8R",
                    choices=["S8R", "S8", "S3", "S4R", "US45", "UM4", "C3D8", "C3D8R", "C3D8I", "UM6", "UM7"])
    ap.add_argument("--mode", default="full", choices=["full", "quarter"])
    ap.add_argument("--layers", type=int, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    txt, outnode = build(a.n, a.eltype, a.mode, a.layers)
    with open(a.out, "w") as f:
        f.write(txt)
    print("scritto %s (nodo uscita %d)" % (a.out, outnode))
