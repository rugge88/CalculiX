#!/usr/bin/env python3
"""Deck CalculiX: pinched cylinder con diaframmi rigidi (MacNeal-Harder).

R=300, L=600, t=3, E=3e6, nu=0.3. Ottavo di modello: x in [0,300]
(diaframma a x=300), phi in [0,90 deg]. Simmetria ux=0 a x=0, uy=0 a
phi=0, uz=0 a phi=90; diaframma uy=uz=0 a x=300.
Carico: -0.25 in z (dof 3) al nodo (x=0, phi=0). Riferimento: u_z = -1.8248e-5.

Uso: gen.py --n 16 --eltype S8R --out pinched_cyl_S8R_n16.inp
"""
import argparse
import math

R = 300.0
LHALF = 300.0
T = 3.0
E = 3.0e6
NU = 0.3
P = -0.25  # quarto del pinch unitario sull'ottavo


def build(n, eltype):
    nx = nt = n
    pmax = math.radians(90.0)

    def cn(i, j):
        return i * (nt + 1) + j + 1

    ncor = (nx + 1) * (nt + 1)

    def mx(i, j):
        return ncor + i * (nt + 1) + j + 1

    def mt(i, j):
        return ncor + nx * (nt + 1) + i * nt + j + 1

    lines = ["*HEADING", "pinched cylinder eighth model n=%d %s" % (n, eltype), "*NODE"]
    for i in range(nx + 1):
        x = LHALF * i / nx
        for j in range(nt + 1):
            p = pmax * j / nt
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % (cn(i, j), x, R * math.sin(p), R * math.cos(p)))
    for i in range(nx):
        for j in range(nt + 1):
            x = LHALF * (i + 0.5) / nx
            p = pmax * j / nt
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % (mx(i, j), x, R * math.sin(p), R * math.cos(p)))
    for i in range(nx + 1):
        x = LHALF * i / nx
        for j in range(nt):
            p = pmax * (j + 0.5) / nt
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % (mt(i, j), x, R * math.sin(p), R * math.cos(p)))
    if eltype in ("S8", "S8R"):
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for i in range(nx):
            for j in range(nt):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d" % (
                    eid, cn(i, j), cn(i + 1, j), cn(i + 1, j + 1), cn(i, j + 1),
                    mx(i, j), mt(i + 1, j), mx(i, j + 1), mt(i, j)))
    elif eltype == "S4R":
        lines.append("*ELEMENT, TYPE=S4R, ELSET=EALL")
        eid = 0
        for i in range(nx):
            for j in range(nt):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d, %8d" % (
                    eid, cn(i, j), cn(i + 1, j), cn(i + 1, j + 1), cn(i, j + 1)))
    elif eltype == "UM4":
        lines.append("*ELEMENT, TYPE=UM4, ELSET=EALL")
        eid = 0
        for i in range(nx):
            for j in range(nt):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d, %8d" % (
                    eid, cn(i, j, nt), cn(i + 1, j, nt),
                    cn(i + 1, j + 1, nt), cn(i, j + 1, nt)))
    elif eltype in ("US45", "UM4"):
        lines.append("*ELEMENT, TYPE=US45, ELSET=EALL")
        eid = 0
        for i in range(nx):
            for j in range(nt):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d, %8d" % (
                    eid, cn(i, j), cn(i + 1, j), cn(i + 1, j + 1), cn(i, j + 1)))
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

    nset("NXD", [cn(nx, j) for j in range(nt + 1)])   # diaframma x=300
    nset("NX0", [cn(0, j) for j in range(nt + 1)])    # simmetria x=0
    nset("NPH0", [cn(i, 0) for i in range(nx + 1)])   # simmetria phi=0
    nset("NPH90", [cn(i, nt) for i in range(nx + 1)])  # simmetria phi=90
    nload = cn(0, 0)
    nset("NOUT", [nload])
    lines += [
        "*MATERIAL, NAME=EL", "*ELASTIC", "%14.8E, %14.8E" % (E, NU),
    ]
    if eltype in ("US45", "UM4"):
        lines += ["*USER ELEMENT, TYPE=%s, NODES=4, INTEGRATION POINTS=12, MAXDOF=6" % eltype,
                  "*USER SECTION, ELSET=EALL, MATERIAL=EL, CONSTANTS=1", "%14.8E" % T]
    else:
        lines += ["*SHELL SECTION, ELSET=EALL, MATERIAL=EL", "%14.8E" % T]
    lines += ["*BOUNDARY", "NXD, 2, 3", "NX0, 1, 1", "NPH0, 2, 2", "NPH90, 3, 3",
              "*STEP", "*STATIC",
              "*CLOAD", "%8d, 3, %14.8E" % (nload, P),
              "*NODE PRINT, NSET=NOUT", "U",
              "*NODE FILE", "U",
              "*END STEP",
    ]
    return "\n".join(lines) + "\n", nload


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--eltype", default="S8R", choices=["S8R", "S8", "S3", "US45", "S4R", "UM4"])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    txt, nload = build(a.n, a.eltype)
    with open(a.out, "w") as f:
        f.write(txt)
    print("scritto %s (carico nodo %d)" % (a.out, nload))
