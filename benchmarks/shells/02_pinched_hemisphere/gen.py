#!/usr/bin/env python3
"""Deck CalculiX del benchmark NAFEMS 3DNLG-9: semisfera pinched.

Semisfera R=10 con foro di 18 deg al polo, spessore t=0.04,
E=6.825e7, nu=0.3. Quarto di modello: alpha in [18,90] deg (polare),
phi in [0,90] deg (azimutale). Quattro carichi puntuali radiali alternati
sull'equatore; nel quarto: -P in x a phi=0 (punto A), +P in y a phi=90 (punto B).

Uso: gen.py --n 16 --eltype S8R --pmax 400 --out pinched_S8R_n16.inp
"""
import argparse
import math

R = 10.0
AMIN = math.radians(18.0)
T = 0.04
E = 6.825e7
NU = 0.3


def build(n, eltype, pmax):
    na = n   # divisioni in alpha
    np_ = n  # divisioni in phi
    amax = math.radians(90.0)
    pmax_a = math.radians(90.0)

    def cn(i, j):  # i: alpha, j: phi
        return i * (np_ + 1) + j + 1

    ncor = (na + 1) * (np_ + 1)

    def ma(i, j):  # midside in alpha fra (i,j),(i+1,j)
        return ncor + i * (np_ + 1) + j + 1

    def mp(i, j):  # midside in phi fra (i,j),(i,j+1)
        return ncor + na * (np_ + 1) + i * np_ + j + 1

    def xyz(a, p):
        return (R * math.sin(a) * math.cos(p), R * math.sin(a) * math.sin(p), R * math.cos(a))

    lines = ["*HEADING", "NAFEMS 3DNLG-9 pinched hemisphere, quarto, n=%d, %s, Pmax=%g" % (n, eltype, pmax), "*NODE"]
    for i in range(na + 1):
        a = AMIN + (amax - AMIN) * i / na
        for j in range(np_ + 1):
            p = pmax_a * j / np_
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % ((cn(i, j),) + xyz(a, p)))
    for i in range(na):
        for j in range(np_ + 1):
            a = AMIN + (amax - AMIN) * (i + 0.5) / na
            p = pmax_a * j / np_
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % ((ma(i, j),) + xyz(a, p)))
    for i in range(na + 1):
        a = AMIN + (amax - AMIN) * i / na
        for j in range(np_):
            p = pmax_a * (j + 0.5) / np_
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % ((mp(i, j),) + xyz(a, p)))

    if eltype in ("S8", "S8R"):
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for i in range(na):
            for j in range(np_):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d" % (
                    eid, cn(i, j), cn(i, j + 1), cn(i + 1, j + 1), cn(i + 1, j),
                    mp(i, j), ma(i, j + 1), mp(i + 1, j), ma(i, j)))
    elif eltype == "S3":
        lines.append("*ELEMENT, TYPE=S3, ELSET=EALL")
        eid = 0
        for i in range(na):
            for j in range(np_):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d" % (eid, cn(i, j), cn(i, j + 1), cn(i + 1, j + 1)))
                eid += 1
                lines.append("%8d, %8d, %8d, %8d" % (eid, cn(i, j), cn(i + 1, j + 1), cn(i + 1, j)))
    else:
        raise ValueError(eltype)

    def nset(name, ids):
        lines.append("*NSET, NSET=%s" % name)
        for k in range(0, len(ids), 16):
            ch = ids[k:k + 16]
            lines.append(", ".join(str(x) for x in ch) + ("," if k + 16 < len(ids) else ""))

    nset("NPH0", [cn(i, 0) for i in range(na + 1)])    # piano y=0: uy=0
    nset("NPH90", [cn(i, np_) for i in range(na + 1)])  # piano x=0: ux=0
    nodeA = cn(na, 0)    # equatore, phi=0
    nodeB = cn(na, np_)  # equatore, phi=90
    nset("NOUT", [nodeA, nodeB])
    lines += [
        "*MATERIAL, NAME=EL", "*ELASTIC", "%14.8E, %14.8E" % (E, NU),
        "*SHELL SECTION, ELSET=EALL, MATERIAL=EL", "%14.8E" % T,
        "*BOUNDARY", "NPH0, 2, 2", "NPH90, 1, 1",
        "*STEP", "*STATIC, NLGEOM, INC=50",
        "*CLOAD",
        "%8d, 1, %14.8E" % (nodeA, -pmax),
        "%8d, 2, %14.8E" % (nodeB, pmax),
        "*NODE PRINT, NSET=NOUT", "U",
        "*NODE FILE", "U",
        "*END STEP",
    ]
    return "\n".join(lines) + "\n", nodeA, nodeB


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--eltype", default="S8R", choices=["S8R", "S8", "S3"])
    ap.add_argument("--pmax", type=float, default=400.0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    txt, na_, nb_ = build(a.n, a.eltype, a.pmax)
    with open(a.out, "w") as f:
        f.write(txt)
    print("scritto %s (A=%d, B=%d)" % (a.out, na_, nb_))
