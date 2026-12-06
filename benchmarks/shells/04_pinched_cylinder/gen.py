#!/usr/bin/env python3
"""Deck CalculiX: pinched cylinder con diaframmi rigidi (MacNeal-Harder).

R=300, L=600, t=3, E=3e6, nu=0.3. Modello INTERO (360 deg, x 0..600):
raccomandato in ccx (no piani di simmetria su shell). Diaframmi a x=0 e
x=600 (uy=uz=0). Carico -P in z al nodo (x=300, phi=0).
Riferimento: u_z = -1.8248e-5 per P=1.

Uso: gen.py --n 16 --nt 32 --eltype S8R --p 1 --out cyl_S8R.inp
"""
import argparse
import math

R = 300.0
L = 600.0
T = 3.0
E = 3.0e6
NU = 0.3


def build(nx, nt, eltype, p=1.0):
    def cn(i, j):
        return i * nt + (j % nt) + 1

    ncor = (nx + 1) * nt

    def mx(i, j):
        return ncor + i * nt + (j % nt) + 1

    def mt(i, j):
        return ncor + nx * nt + i * nt + (j % nt) + 1

    hexmode = eltype in ("C3D8", "C3D8R", "C3D8I", "UM6", "UM7")
    lines = ["*HEADING", "pinched cylinder FULL nx=%d nt=%d %s P=%g" % (nx, nt, eltype, p), "*NODE"]
    for i in range(nx + 1):
        x = L * i / nx
        for j in range(nt):
            ph = 2 * math.pi * j / nt
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % (cn(i, j), x, R * math.sin(ph), R * math.cos(ph)))
    if hexmode:  # strato esterno R+t/2
        for i in range(nx + 1):
            x = L * i / nx
            for j in range(nt):
                ph = 2 * math.pi * j / nt
                r = R + T / 2.0
                lines.append("%8d, %14.8E, %14.8E, %14.8E" % (ncor + cn(i, j), x, r * math.sin(ph), r * math.cos(ph)))
    if not hexmode:
        for i in range(nx):
            for j in range(nt):
                x = L * (i + 0.5) / nx
                ph = 2 * math.pi * j / nt
                lines.append("%8d, %14.8E, %14.8E, %14.8E" % (mx(i, j), x, R * math.sin(ph), R * math.cos(ph)))
    if not hexmode:
        for i in range(nx + 1):
            for j in range(nt):
                x = L * i / nx
                ph = 2 * math.pi * (j + 0.5) / nt
                lines.append("%8d, %14.8E, %14.8E, %14.8E" % (mt(i, j), x, R * math.sin(ph), R * math.cos(ph)))
    if hexmode:
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for i in range(nx):
            for j in range(nt):
                eid += 1
                j2 = (j + 1) % nt
                lines.append("%8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d" % (
                    eid, cn(i, j), cn(i + 1, j), cn(i + 1, j2), cn(i, j2),
                    ncor + cn(i, j), ncor + cn(i + 1, j), ncor + cn(i + 1, j2), ncor + cn(i, j2)))
    elif eltype in ("S8", "S8R"):
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for i in range(nx):
            for j in range(nt):
                eid += 1
                j2 = (j + 1) % nt
                lines.append("%8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d" % (
                    eid, cn(i, j), cn(i, j2), cn(i + 1, j2), cn(i + 1, j),
                    mt(i, j), mx(i, j2), mt(i + 1, j), mx(i, j)))
    elif eltype == "S3":
        lines.append("*ELEMENT, TYPE=S3, ELSET=EALL")
        eid = 0
        for i in range(nx):
            for j in range(nt):
                j2 = (j + 1) % nt
                eid += 1
                lines.append("%8d, %8d, %8d, %8d" % (eid, cn(i, j), cn(i, j2), cn(i + 1, j2)))
                eid += 1
                lines.append("%8d, %8d, %8d, %8d" % (eid, cn(i, j), cn(i + 1, j2), cn(i + 1, j)))
    elif eltype in ("US45", "UM4", "S4R"):
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for i in range(nx):
            for j in range(nt):
                eid += 1
                j2 = (j + 1) % nt
                lines.append("%8d, %8d, %8d, %8d, %8d" % (eid, cn(i, j), cn(i, j2), cn(i + 1, j2), cn(i + 1, j)))
    else:
        raise ValueError(eltype)

    def nset(name, ids):
        lines.append("*NSET, NSET=%s" % name)
        for k in range(0, len(ids), 16):
            ch = ids[k:k + 16]
            lines.append(", ".join(str(x) for x in ch) + ("," if k + 16 < len(ids) else ""))

    def both(nid):
        return [nid, ncor + nid] if hexmode else [nid]
    nset("NX0", [n for j in range(nt) for n in both(cn(0, j))])
    nset("NXL", [n for j in range(nt) for n in both(cn(nx, j))])
    nload = cn(nx // 2, 0)
    nset("NOUT", [nload])
    lines += ["*MATERIAL, NAME=EL", "*ELASTIC", "%14.8E, %14.8E" % (E, NU)]
    if eltype in ("US45", "UM4"):
        lines += ["*USER ELEMENT, TYPE=%s, NODES=4, INTEGRATION POINTS=12, MAXDOF=6" % eltype,
                  "*USER SECTION, ELSET=EALL, MATERIAL=EL, CONSTANTS=1", "%14.8E" % T]
    elif hexmode:
        if eltype.startswith("C3D"):
            lines += ["*SOLID SECTION, ELSET=EALL, MATERIAL=EL"]
        else:
            lines += ["*USER ELEMENT, TYPE=%s, NODES=8, MAXDOF=3, INTEGRATIONPOINTS=20" % eltype,
                      "*USER SECTION, ELSET=EALL, MATERIAL=EL, CONSTANTS=1", "%14.8E" % T]
    else:
        lines += ["*SHELL SECTION, ELSET=EALL, MATERIAL=EL", "%14.8E" % T]
    lines += ["*BOUNDARY", "NX0, 2, 3", "NXL, 2, 3",
              "*STEP", "*STATIC",
              "*CLOAD"]
    for n in both(nload):
        lines.append("%8d, 3, %14.8E" % (n, -p / (2.0 if hexmode else 1.0)))
    lines += ["*NODE PRINT, NSET=NOUT", "U",
              "*NODE FILE", "U", "*END STEP"]
    return "\n".join(lines) + "\n", nload


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=16, help="divisioni assiali")
    ap.add_argument("--nt", type=int, default=32, help="divisioni circonferenziali")
    ap.add_argument("--eltype", default="S8R", choices=["S8R", "S8", "S3", "S4R", "US45", "UM4", "C3D8", "C3D8R", "C3D8I", "UM6", "UM7"])
    ap.add_argument("--p", type=float, default=1.0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    txt, nload = build(a.n, a.nt, a.eltype, a.p)
    with open(a.out, "w") as f:
        f.write(txt)
    print("scritto %s (carico nodo %d)" % (a.out, nload))
