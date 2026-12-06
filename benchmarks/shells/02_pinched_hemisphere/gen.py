#!/usr/bin/env python3
"""NAFEMS 3DNLG-9 pinched hemisphere, modello INTERO (no simmetria, raccomandato ccx).

R=10, foro 18 deg al polo, t=0.04, E=6.825e7, nu=0.3. Quattro carichi
puntuali radiali alternati sull'equatore (phi=0:-x, 90:+y, 180:+x, 270:-y).

Uso: gen.py --n 16 --eltype S8R --p 100 --out pinched_full_S8R_P100.inp
"""
import argparse, math

R = 10.0
AMIN = math.radians(18.0)
T = 0.04
E = 6.825e7
NU = 0.3


def build(n, eltype, p):
    na = n
    np_ = 4 * n  # phi 0..360
    def cn(i, j):
        return i * np_ + (j % np_) + 1
    ncor = (na + 1) * np_
    def ma(i, j):
        return ncor + i * np_ + (j % np_) + 1
    def mp(i, j):
        return ncor + na * np_ + i * np_ + (j % np_) + 1
    def xyz(a, ph):
        return (R * math.sin(a) * math.cos(ph), R * math.sin(a) * math.sin(ph), R * math.cos(a))
    lines = ["*HEADING", "3DNLG-9 pinched hemisphere FULL n=%d %s P=%g" % (n, eltype, p), "*NODE"]
    for i in range(na + 1):
        a = AMIN + (math.pi / 2 - AMIN) * i / na
        for j in range(np_):
            ph = 2 * math.pi * j / np_
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % ((cn(i, j),) + xyz(a, ph)))
    hexmode = eltype in ("UM6", "UM7", "C3D8", "C3D8R", "C3D8I")
    quad4 = eltype in ("S4", "S4R")
    if not hexmode and not quad4:  # nodi midside solo per shell S8/S8R/S6
        for i in range(na):
            for j in range(np_):
                a = AMIN + (math.pi / 2 - AMIN) * (i + 0.5) / na
                ph = 2 * math.pi * j / np_
                lines.append("%8d, %14.8E, %14.8E, %14.8E" % ((ma(i, j),) + xyz(a, ph)))

        for i in range(na + 1):
            a = AMIN + (math.pi / 2 - AMIN) * i / na
            for j in range(np_):
                ph = 2 * math.pi * (j + 0.5) / np_
                lines.append("%8d, %14.8E, %14.8E, %14.8E" % ((mp(i, j),) + xyz(a, ph)))
    else:  # strato superiore a R+t/2 per elementi continuum-shell UM6/UM7
        ncor = (na + 1) * np_
        for i in range(na + 1):
            a = AMIN + (math.pi / 2 - AMIN) * i / na
            for j in range(np_):
                ph = 2 * math.pi * j / np_
                r = R + T / 2.0
                lines.append("%8d, %14.8E, %14.8E, %14.8E" % (
                    ncor + cn(i, j), r * math.sin(a) * math.cos(ph), r * math.sin(a) * math.sin(ph), r * math.cos(a)))
    if hexmode:
        ncor = (na + 1) * np_
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for i in range(na):
            for j in range(np_):
                eid += 1
                j2 = (j + 1) % np_
                lines.append("%8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d" % (
                    eid, cn(i, j), cn(i + 1, j), cn(i + 1, j2), cn(i, j2),
                    ncor + cn(i, j), ncor + cn(i + 1, j), ncor + cn(i + 1, j2), ncor + cn(i, j2)))
    elif quad4:
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for i in range(na):
            for j in range(np_):
                eid += 1
                j2 = (j + 1) % np_
                lines.append("%8d, %8d, %8d, %8d, %8d" % (eid, cn(i, j), cn(i, j2), cn(i + 1, j2), cn(i + 1, j)))
    elif eltype in ("S8", "S8R"):
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for i in range(na):
            for j in range(np_):
                eid += 1
                j2 = (j + 1) % np_
                lines.append("%8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d" % (
                    eid, cn(i, j), cn(i, j2), cn(i + 1, j2), cn(i + 1, j),
                    mp(i, j), ma(i, j2), mp(i + 1, j), ma(i, j)))
    elif eltype == "S3":
        lines.append("*ELEMENT, TYPE=S3, ELSET=EALL")
        eid = 0
        for i in range(na):
            for j in range(np_):
                j2 = (j + 1) % np_
                eid += 1
                lines.append("%8d, %8d, %8d, %8d" % (eid, cn(i, j), cn(i, j2), cn(i + 1, j2)))
                eid += 1
                lines.append("%8d, %8d, %8d, %8d" % (eid, cn(i, j), cn(i + 1, j2), cn(i + 1, j)))
    else:
        raise ValueError(eltype)
    # nodi equatore caricati: A phi=0 (-x), B phi=90 (+y), C phi=180 (+x), D phi=270 (-y)
    nA = cn(na, 0); nB = cn(na, np_ // 4); nC = cn(na, np_ // 2); nD = cn(na, 3 * np_ // 4)
    def nset(name, ids):
        lines.append("*NSET, NSET=%s" % name)
        for k in range(0, len(ids), 16):
            ch = ids[k:k + 16]
            lines.append(", ".join(map(str, ch)) + ("," if k + 16 < len(ids) else ""))
    nset("NOUT", [nA, nB])
    # vincoli modi rigidi (carico auto-equilibrato): si impongono solo
    # componenti di spostamento nulle per simmetria/antisimmetria, cosi'
    # le reazioni sono nulle e non si irrigidisce la struttura:
    # uy=0 sui piani di simmetria phi=0,180; ux=0 su phi=90,270;
    # uz=0 sui piani di antisimmetria phi=45,135
    base = (na + 1) * np_ if hexmode else 0
    def both(nid):
        return [nid, base + nid] if hexmode else [nid]
    nset("NPH0", [n for i in range(na + 1) for n in both(cn(i, 0)) + both(cn(i, np_ // 2))])
    nset("NPH90", [n for i in range(na + 1) for n in both(cn(i, np_ // 4)) + both(cn(i, 3 * np_ // 4))])
    nset("NPH45", [n for i in range(na + 1) for n in both(cn(i, np_ // 8)) + both(cn(i, 5 * np_ // 8))])
    lines += ["*MATERIAL, NAME=EL", "*ELASTIC", "%14.8E, %14.8E" % (E, NU)]
    if hexmode:
        if eltype.startswith("C3D"):
            lines += ["*SOLID SECTION, ELSET=EALL, MATERIAL=EL"]
        else:
            lines += ["*USER ELEMENT, TYPE=%s, NODES=8, MAXDOF=3, INTEGRATIONPOINTS=20" % eltype,
                      "*USER SECTION, ELSET=EALL, MATERIAL=EL, CONSTANTS=1", "%14.8E" % T]
    else:
        lines += ["*SHELL SECTION, ELSET=EALL, MATERIAL=EL", "%14.8E" % T]
    lines += ["*BOUNDARY",
              "NPH0, 2, 2",
              "NPH90, 1, 1",
              "NPH45, 3, 3",
              "*STEP, NLGEOM", "*STATIC", "0.05, 1.0, 1.0E-6, 1.0",
              "*CLOAD"]
    for nid, dof, val in ((nA, 1, -p), (nB, 2, p), (nC, 1, p), (nD, 2, -p)):
        for n in both(nid):
            lines.append("%8d, %d, %14.8E" % (n, dof, val / (2.0 if hexmode else 1.0)))
    lines += ["*NODE PRINT, NSET=NOUT", "U",
              "*NODE FILE", "U", "*END STEP"]
    return "\n".join(lines) + "\n", nA, nB


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--eltype", default="S8R", choices=["S8R", "S8", "S3", "S4", "S4R", "UM6", "UM7", "C3D8", "C3D8R", "C3D8I"])
    ap.add_argument("--p", type=float, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    txt, nA, nB = build(a.n, a.eltype, a.p)
    with open(a.out, "w") as f:
        f.write(txt)
    print("scritto %s (A=%d B=%d)" % (a.out, nA, nB))
