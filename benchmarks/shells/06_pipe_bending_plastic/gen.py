#!/usr/bin/env python3
"""Deck CalculiX: tubo dritto sotto momento flettente puro, collasso plastico
(NAFEMS 3DNLG-8 style). Plasticita' perfetta von Mises + NLGEOM.

Tubo: raggio medio R, spessore t, lunghezza L, asse x. Estremo x=0 incastrato
in traslazione; momento M about z applicato come momenti nodali (dof 6)
sull'estremo x=L. Si legge la rotazione media del tip -> curva M-theta.
Riferimenti analitici thin-wall: M_y = sy*pi*R^2*t, M_p = 4*sy*R^2*t.

Uso: gen.py --n 8 --nt 16 --eltype S8R --m 12000 --out pipe_S8R_m12000.inp
"""
import argparse
import math

R = 5.0
T = 0.5
L = 20.0
E = 2.0e5
NU = 0.3
SY = 250.0


def build(nx, nt, eltype, m, layers=1):
    def cn(i, j):
        return i * nt + (j % nt) + 1

    ncor = (nx + 1) * nt

    def mx(i, j):
        return ncor + i * nt + (j % nt) + 1

    def mt(i, j):
        return ncor + nx * nt + i * nt + (j % nt) + 1

    hexmode = eltype in ("C3D8", "C3D8R", "C3D8I", "UM6", "UM7")
    lines = ["*HEADING", "pipe bending plastic nx=%d nt=%d %s M=%g" % (nx, nt, eltype, m), "*NODE"]
    r0 = R - T / 2.0 if hexmode else R
    for i in range(nx + 1):
        x = L * i / nx
        for j in range(nt):
            p = 2 * math.pi * j / nt
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % (cn(i, j), x, r0 * math.cos(p), r0 * math.sin(p)))
    if hexmode:  # strati k=1..layers sfalsati, da R-t/2+t/layers a R+t/2
        for k in range(1, layers + 1):
            r = R - T / 2.0 + T * k / layers
            for i in range(nx + 1):
                x = L * i / nx
                for j in range(nt):
                    p = 2 * math.pi * j / nt
                    lines.append("%8d, %14.8E, %14.8E, %14.8E" % (ncor + (k - 1) * ncor + cn(i, j), x, r * math.cos(p), r * math.sin(p)))
    if not hexmode:
        for i in range(nx):
            for j in range(nt):
                x = L * (i + 0.5) / nx
                p = 2 * math.pi * j / nt
                lines.append("%8d, %14.8E, %14.8E, %14.8E" % (mx(i, j), x, R * math.cos(p), R * math.sin(p)))
    if not hexmode:
        for i in range(nx + 1):
            for j in range(nt):
                x = L * i / nx
                p = 2 * math.pi * (j + 0.5) / nt
                lines.append("%8d, %14.8E, %14.8E, %14.8E" % (mt(i, j), x, R * math.cos(p), R * math.sin(p)))
    if hexmode:
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        def off(k):
            return 0 if k == 0 else ncor + (k - 1) * ncor
        for k in range(layers):
            for i in range(nx):
                for j in range(nt):
                    eid += 1
                    j2 = (j + 1) % nt
                    lines.append("%8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d" % (
                        eid, off(k) + cn(i, j), off(k) + cn(i, j2), off(k) + cn(i + 1, j2), off(k) + cn(i + 1, j),
                        off(k + 1) + cn(i, j), off(k + 1) + cn(i, j2), off(k + 1) + cn(i + 1, j2), off(k + 1) + cn(i + 1, j)))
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
    else:
        raise ValueError(eltype)

    def nset(name, ids):
        lines.append("*NSET, NSET=%s" % name)
        for k in range(0, len(ids), 16):
            ch = ids[k:k + 16]
            lines.append(", ".join(str(x) for x in ch) + ("," if k + 16 < len(ids) else ""))

    def all_lay(nid):
        if not hexmode:
            return [nid]
        return [nid] + [ncor + (k - 1) * ncor + nid for k in range(1, layers + 1)]
    nset("NFIX", [n for j in range(nt) for n in all_lay(cn(0, j))])
    nset("NTIP", [n for j in range(nt) for n in all_lay(cn(nx, j))])
    nset("NROT", [cn(nx, 0), cn(nx, nt // 2)])
    lines += ["*MATERIAL, NAME=ST", "*ELASTIC", "%14.8E, %14.8E" % (E, NU),
              "*PLASTIC", "%14.8E, 0.0" % SY]
    if hexmode:
        if eltype.startswith("C3D"):
            lines += ["*SOLID SECTION, ELSET=EALL, MATERIAL=ST"]
        else:
            lines += ["*USER ELEMENT, TYPE=%s, NODES=8, MAXDOF=3, INTEGRATIONPOINTS=20" % eltype,
                      "*USER SECTION, ELSET=EALL, MATERIAL=ST, CONSTANTS=1", "%14.8E" % T,
                      "*DEPVAR", "7"]
    else:
        lines += ["*SHELL SECTION, ELSET=EALL, MATERIAL=ST", "%14.8E" % T]
    lines += ["*BOUNDARY", "NFIX, 1, 3" if hexmode else "NFIX, 1, 6",
              "*STEP, NLGEOM", "*STATIC", "0.1, 1.0, 1.0E-6, 1.0",
              "*CLOAD"]
    # momento M about z come coppia di forze F_z = M*y/sum(y^2) sul tip
    ys = [R * math.cos(2 * math.pi * j / nt) for j in range(nt)]
    s2 = sum(y * y for y in ys)
    nlay = layers + 1 if hexmode else 1
    for j in range(nt):
        for n in all_lay(cn(nx, j)):
            lines.append("%8d, 3, %14.8E" % (n, m * ys[j] / s2 / nlay))
    lines += ["*NODE FILE", "U", "*NODE PRINT, NSET=NROT", "U", "*END STEP"]
    return "\n".join(lines) + "\n", [cn(nx, j) for j in range(nt)]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=8)
    ap.add_argument("--nt", type=int, default=16)
    ap.add_argument("--eltype", default="S8R", choices=["S8R", "S3", "C3D8", "C3D8R", "C3D8I", "UM6", "UM7"])
    ap.add_argument("--m", type=float, required=True)
    ap.add_argument("--layers", type=int, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    txt, tip = build(a.n, a.nt, a.eltype, a.m, a.layers)
    with open(a.out, "w") as f:
        f.write(txt)
    print("scritto %s (tip nodes %d..%d)" % (a.out, tip[0], tip[-1]))
