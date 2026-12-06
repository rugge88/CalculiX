#!/usr/bin/env python3
"""Deck CalculiX: curved cantilever under transverse end load (NAFEMS 3DNLG-5).

Piastra a quarto di corona nel piano x-y: raggio centerline R=100,
larghezza radiale b=10, spessore t=1 (in z). E=1e7, nu=0.
Incastro totale (dof 1-6) all'estremo theta=0; carico -P in z al tip
(theta=90 deg), distribuito sui nodi del bordo.

Uso: gen.py --na 8 --nw 1 --eltype S8R --p 300 --out curved_S8R_p300.inp
"""
import argparse
import math

R = 100.0
B = 10.0
T = 1.0
E = 1.0e7
NU = 0.0


def build(na, nw, eltype, p):
    r0 = R - B / 2.0
    thmax = math.radians(90.0)

    def cn(i, j):  # i: angolo, j: radiale
        return i * (nw + 1) + j + 1

    ncor = (na + 1) * (nw + 1)

    def ma(i, j):  # midside in angolo
        return ncor + i * (nw + 1) + j + 1

    def mr(i, j):  # midside radiale
        return ncor + na * (nw + 1) + i * nw + j + 1

    lines = ["*HEADING", "3DNLG-5 curved cantilever na=%d nw=%d %s P=%g" % (na, nw, eltype, p), "*NODE"]
    for i in range(na + 1):
        th = thmax * i / na
        for j in range(nw + 1):
            r = r0 + B * j / nw
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % (cn(i, j), r * math.cos(th), r * math.sin(th), 0.0))
    for i in range(na):
        for j in range(nw + 1):
            th = thmax * (i + 0.5) / na
            r = r0 + B * j / nw
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % (ma(i, j), r * math.cos(th), r * math.sin(th), 0.0))
    for i in range(na + 1):
        th = thmax * i / na
        for j in range(nw):
            r = r0 + B * (j + 0.5) / nw
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % (mr(i, j), r * math.cos(th), r * math.sin(th), 0.0))
    if eltype in ("S8", "S8R"):
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for i in range(na):
            for j in range(nw):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d" % (
                    eid, cn(i, j), cn(i + 1, j), cn(i + 1, j + 1), cn(i, j + 1),
                    ma(i, j), mr(i + 1, j), ma(i, j + 1), mr(i, j)))
    elif eltype == "S3":
        lines.append("*ELEMENT, TYPE=S3, ELSET=EALL")
        eid = 0
        for i in range(na):
            for j in range(nw):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d" % (eid, cn(i, j), cn(i + 1, j), cn(i + 1, j + 1)))
                eid += 1
                lines.append("%8d, %8d, %8d, %8d" % (eid, cn(i, j), cn(i + 1, j + 1), cn(i, j + 1)))
    else:
        raise ValueError(eltype)

    def nset(name, ids):
        lines.append("*NSET, NSET=%s" % name)
        for k in range(0, len(ids), 16):
            ch = ids[k:k + 16]
            lines.append(", ".join(str(x) for x in ch) + ("," if k + 16 < len(ids) else ""))

    nset("NCLAMP", [cn(0, j) for j in range(nw + 1)])
    tiplist = [cn(na, j) for j in range(nw + 1)]
    nset("NTIP", tiplist)
    lines += [
        "*MATERIAL, NAME=EL", "*ELASTIC", "%14.8E, %14.8E" % (E, NU),
        "*SHELL SECTION, ELSET=EALL, MATERIAL=EL", "%14.8E" % T,
        "*BOUNDARY", "NCLAMP, 1, 6",
        "*STEP, NLGEOM", "*STATIC",
        "*CLOAD",
    ]
    for nid in tiplist:
        lines.append("%8d, 3, %14.8E" % (nid, -p / len(tiplist)))
    lines += ["*NODE PRINT, NSET=NTIP", "U", "*NODE FILE", "U", "*END STEP"]
    return "\n".join(lines) + "\n", tiplist


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--na", type=int, default=8)
    ap.add_argument("--nw", type=int, default=1)
    ap.add_argument("--eltype", default="S8R", choices=["S8R", "S3"])
    ap.add_argument("--p", type=float, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    txt, tip = build(a.na, a.nw, a.eltype, a.p)
    with open(a.out, "w") as f:
        f.write(txt)
    print("scritto %s" % a.out)
