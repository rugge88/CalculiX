#!/usr/bin/env python3
"""Genera il deck CalculiX del benchmark Scordelis-Lo roof.

Geometria (MacNeal & Harder 1985): segmento cilindrico R=25, lunghezza 50,
angolo 80 deg (+-40 deg), spessore t=0.25. Si modella un quarto per
simmetria: x in [0,25], theta in [0,40 deg].

Uso: gen.py --n 16 --eltype S8R --out scordelis_S8R_n16.inp
"""
import argparse
import math

R = 25.0
LHALF = 25.0
THMAX = math.radians(40.0)
T = 0.25
E = 4.32e8
NU = 0.0
Q = 90.0


def corner_node(i, j, nt):
    return i * (nt + 1) + j + 1


def mid_node_x(i, j, nt):
    # midside tra (i,j) e (i+1,j)
    return (nt + 1) * (i + 1) * 0 + 0  # placeholder, riassegnato sotto


def build(n, eltype):
    nt = n
    nx = n
    ncorner = (nx + 1) * (nt + 1)
    # midside nodes per S8/S6: prima i nodi di bordo in x (tra (i,j)-(i+1,j)),
    # poi quelli in theta (tra (i,j)-(i,j+1))
    nx_mid = nx * (nt + 1)
    nt_mid = (nx + 1) * nt
    nnode = ncorner + nx_mid + nt_mid

    def mx(i, j):  # midside orizzontale (direzione x) fra (i,j),(i+1,j)
        return ncorner + i * (nt + 1) + j + 1

    def mt(i, j):  # midside in theta fra (i,j),(i,j+1)
        return ncorner + nx_mid + i * nt + j + 1

    lines = ["*HEADING", "Scordelis-Lo roof benchmark, quarto di modello, n=%d, %s" % (n, eltype)]
    lines += ["*NODE"]
    for i in range(nx + 1):
        x = LHALF * i / nx
        for j in range(nt + 1):
            th = THMAX * j / nt
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % (corner_node(i, j, nt), x, R * math.sin(th), R * math.cos(th)))
    for i in range(nx):
        for j in range(nt + 1):
            x = LHALF * (i + 0.5) / nx
            th = THMAX * j / nt
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % (mx(i, j), x, R * math.sin(th), R * math.cos(th)))
    for i in range(nx + 1):
        x = LHALF * i / nx
        for j in range(nt):
            th = THMAX * (j + 0.5) / nt
            lines.append("%8d, %14.8E, %14.8E, %14.8E" % (mt(i, j), x, R * math.sin(th), R * math.cos(th)))

    if eltype in ("S8", "S8R"):
        lines += ["*ELEMENT, TYPE=%s, ELSET=EALL" % eltype]
        eid = 0
        for i in range(nx):
            for j in range(nt):
                eid += 1
                n1 = corner_node(i, j, nt)
                n2 = corner_node(i + 1, j, nt)
                n3 = corner_node(i + 1, j + 1, nt)
                n4 = corner_node(i, j + 1, nt)
                lines.append("%8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d" % (
                    eid, n1, n2, n3, n4, mx(i, j), mt(i + 1, j), mx(i, j + 1), mt(i, j)))
    elif eltype == "S3":
        lines += ["*ELEMENT, TYPE=S3, ELSET=EALL"]
        eid = 0
        for i in range(nx):
            for j in range(nt):
                n1 = corner_node(i, j, nt)
                n2 = corner_node(i + 1, j, nt)
                n3 = corner_node(i + 1, j + 1, nt)
                n4 = corner_node(i, j + 1, nt)
                eid += 1
                lines.append("%8d, %8d, %8d, %8d" % (eid, n1, n2, n3))
                eid += 1
                lines.append("%8d, %8d, %8d, %8d" % (eid, n1, n3, n4))
    elif eltype == "S4R":
        lines.append("*ELEMENT, TYPE=S4R, ELSET=EALL")
        eid = 0
        for i in range(nx):
            for j in range(nt):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d, %8d" % (
                    eid, corner_node(i, j, nt), corner_node(i + 1, j, nt),
                    corner_node(i + 1, j + 1, nt), corner_node(i, j + 1, nt)))
    elif eltype == "UM4":
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for i in range(nx):
            for j in range(nt):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d, %8d" % (
                    eid, corner_node(i, j, nt), corner_node(i + 1, j, nt),
                    corner_node(i + 1, j + 1, nt), corner_node(i, j + 1, nt)))
    elif eltype in ("US45", "UM4"):
        lines += ["*ELEMENT, TYPE=US45, ELSET=EALL"]
        eid = 0
        for i in range(nx):
            for j in range(nt):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d, %8d" % (
                    eid, corner_node(i, j, nt), corner_node(i + 1, j, nt),
                    corner_node(i + 1, j + 1, nt), corner_node(i, j + 1, nt)))
    elif eltype in ("C3D8R", "UM7"):
        # solid-shell: due strati di nodi a r+-t/2, un elemento nello spessore
        ntop = (nx + 1) * (nt + 1)

        def ctop(i, j):
            return ncorner + ntop + corner_node(i, j, nt)
        # aggiungi nodi top (dopo i midside S8) in coda
        base = ncorner + nx_mid + nt_mid
        for i in range(nx + 1):
            x = LHALF * i / nx
            for j in range(nt + 1):
                th = THMAX * j / nt
                r = R + T / 2.0
                lines.append("%8d, %14.8E, %14.8E, %14.8E" % (base + corner_node(i, j, nt), x, r * math.sin(th), r * math.cos(th)))

        def cbot(i, j):
            return corner_node(i, j, nt)

        def ctop2(i, j):
            return base + corner_node(i, j, nt)
        lines.append("*ELEMENT, TYPE=%s, ELSET=EALL" % eltype)
        eid = 0
        for i in range(nx):
            for j in range(nt):
                eid += 1
                lines.append("%8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d, %8d" % (
                    eid, cbot(i, j), cbot(i + 1, j), cbot(i + 1, j + 1), cbot(i, j + 1),
                    ctop2(i, j), ctop2(i + 1, j), ctop2(i + 1, j + 1), ctop2(i, j + 1)))
    else:
        raise ValueError(eltype)

    def nset(name, ids):
        lines.append("*NSET, NSET=%s" % name)
        for k in range(0, len(ids), 16):
            chunk = ids[k:k + 16]
            lines.append(", ".join(str(x) for x in chunk) + ("," if k + 16 < len(ids) else ""))
    nset("NX0", [corner_node(0, j, nt) for j in range(nt + 1)])
    nset("NXL", [corner_node(nx, j, nt) for j in range(nt + 1)])
    nset("NTH0", [corner_node(i, 0, nt) for i in range(nx + 1)])
    outnode = corner_node(nx, nt, nt)
    base_top = ncorner + nx_mid + nt_mid if eltype in ("C3D8R", "UM7") else 0
    if eltype in ("C3D8R", "UM7"):
        nset("NX0T", [base_top + corner_node(0, j, nt) for j in range(nt + 1)])
        nset("NXLT", [base_top + corner_node(nx, j, nt) for j in range(nt + 1)])
        nset("NTH0T", [base_top + corner_node(i, 0, nt) for i in range(nx + 1)])
        outnode = base_top + corner_node(nx, nt, nt)
    lines += ["*NSET, NSET=NOUT", "%d" % outnode,
              "*MATERIAL, NAME=EL", "*ELASTIC", "%14.8E, %14.8E" % (E, NU)]
    if eltype in ("US45", "UM4"):
        lines += ["*USER ELEMENT, TYPE=%s, NODES=4, INTEGRATION POINTS=12, MAXDOF=6" % eltype,
                  "*USER SECTION, ELSET=EALL, MATERIAL=EL, CONSTANTS=1", "%14.8E" % T]
    elif eltype == "UM7":
        lines += ["*USER ELEMENT, TYPE=UM7, NODES=8, MAXDOF=3, INTEGRATIONPOINTS=20",
                  "*USER SECTION, ELSET=EALL, MATERIAL=EL, CONSTANTS=1", "%14.8E" % T]
    elif eltype in ("C3D8R", "UM7"):
        lines += ["*SOLID SECTION, ELSET=EALL, MATERIAL=EL"]
    else:
        lines += ["*SHELL SECTION, ELSET=EALL, MATERIAL=EL", "%14.8E" % T]
    bnd = ["NX0, 2, 3", "NXL, 1, 1", "NTH0, 2, 2"]
    if eltype in ("C3D8R", "UM7"):
        bnd += ["NX0T, 2, 3", "NXLT, 1, 1", "NTH0T, 2, 2"]
    lines += ["*BOUNDARY"] + bnd + ["*STEP", "*STATIC", "*CLOAD"]
    dx = LHALF / nx
    dth = THMAX / nt
    loadnodes = []
    if eltype in ("C3D8R", "UM7"):
        loadnodes = [corner_node(i, j, nt) for i in range(nx + 1) for j in range(nt + 1)]
        loadnodes += [base_top + corner_node(i, j, nt) for i in range(nx + 1) for j in range(nt + 1)]
    else:
        loadnodes = [corner_node(i, j, nt) for i in range(nx + 1) for j in range(nt + 1)]
    for nid in loadnodes:
        i, j = divmod(nid - 1, nt + 1) if nid <= ncorner else divmod(nid - 1 - base_top, nt + 1)
        lx = dx / 2.0 if (i == 0 or i == nx) else dx
        arc = R * dth / 2.0 if (j == 0 or j == nt) else R * dth
        f = -Q * lx * arc / (2.0 if eltype in ("C3D8R", "UM7") else 1.0)
        lines.append("%8d, 3, %14.8E" % (nid, f))
    lines += ["*NODE PRINT, NSET=NOUT", "U", "*END STEP"]
    return "\n".join(lines) + "\n", outnode


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--eltype", default="S8R", choices=["S8R", "S8", "S3", "US45", "C3D8R", "S4R", "UM4", "UM7"])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    txt, outnode = build(a.n, a.eltype)
    with open(a.out, "w") as f:
        f.write(txt)
    print("scritto %s (nodo uscita %d)" % (a.out, outnode))
