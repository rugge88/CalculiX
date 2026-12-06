#!/usr/bin/env python3
"""Generate the UM6 (continuum-shell) benchmark decks.

Geometry/load conventions follow the existing UM5/S8/C3D20 decks:
- cylthick: R_i=0.07, R_o=0.09, L=0.4, p=4.0 internal, MIDR ring at
  z=0.25, mid-thickness; same *PLASTIC curve (10 -> 20 @ 0.1).
- cook: same in-plane mesh/loads as cook_um5_n16.inp, expanded to
  one solid layer of thickness h=1.0 (z = -0.5 .. +0.5), half the
  consistent edge load on each face.
- strip_plast: same as strip_plast_um5_n32x4.inp but with 4 solid
  layers through the thickness (t=0.01).
"""
import os
import math
import re

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "decks")


def cylthick():
    nth, nz, nr = 64, 16, 8
    ri, ro, L, p = 0.07, 0.09, 0.4, 4.0
    dz, dr = L / nz, (ro - ri) / nr
    dth = 2.0 * math.pi / nth

    def nid(it, iz, ir):
        return 1 + (it % nth) + nth * (iz + (nz + 1) * ir)

    lines = ["*NODE, NSET=NALL"]
    for ir in range(nr + 1):
        r = ri + ir * dr
        for iz in range(nz + 1):
            z = iz * dz
            for it in range(nth):
                th = it * dth
                lines.append(f"{nid(it,iz,ir)}, {r*math.cos(th):.12f}, "
                              f"{r*math.sin(th):.12f}, {z:.12f}")
    lines.append("*USER ELEMENT, TYPE=UM7, NODES=8, MAXDOF=3, "
                 "INTEGRATIONPOINTS=20")
    lines.append("*ELEMENT, TYPE=UM7, ELSET=EALL")
    eid = 0
    for ir in range(nr):
        for iz in range(nz):
            for it in range(nth):
                eid += 1
                bot = [nid(it, iz, ir), nid(it + 1, iz, ir),
                       nid(it + 1, iz + 1, ir), nid(it, iz + 1, ir)]
                top = [nid(it, iz, ir + 1), nid(it + 1, iz, ir + 1),
                       nid(it + 1, iz + 1, ir + 1), nid(it, iz + 1, ir + 1)]
                lines.append(f"{eid}, " + ", ".join(map(str, bot + top)))
    lines += ["*USER SECTION, ELSET=EALL, MATERIAL=EL, CONSTANTS=1",
              "1.0",
              "*MATERIAL, NAME=EL",
              "*ELASTIC",
              "1000.0, 0.3",
              "*DENSITY",
              "1.0",
              "*DEPVAR",
              "7",
              "*PLASTIC",
              "10.0, 0.0",
              "20.0, 0.1"]
    # BCs: same symmetry pattern as the UM5 deck
    lines.append("*BOUNDARY")
    for it, dof in ((0, 2), (nth // 4, 1), (nth // 2, 2),
                    (3 * nth // 4, 1)):
        for ir in range(nr + 1):
            for iz in range(nz + 1):
                lines.append(f"{nid(it,iz,ir)}, {dof}, {dof}, 0.")
    for it in range(nth):
        for ir in range(nr + 1):
            lines.append(f"{nid(it,0,ir)}, 3, 3, 0.")
    # consistent nodal forces of the internal pressure on r=ri
    chord = 2.0 * ri * math.sin(dth / 2.0)
    a_face = chord * dz
    lines += ["*STEP", "*STATIC", "0.1, 1.0, 1e-05, 0.1", "*CLOAD"]
    fnode = p * a_face / 4.0
    for it in range(nth):
        thc = (it + 0.5) * dth
        fx, fy = fnode * math.cos(thc), fnode * math.sin(thc)
        for iz in range(nz + 1):
            for it2 in (it, (it + 1) % nth):
                n = nid(it2, iz, 0)
                lines.append(f"{n}, 1,{fx:.12e}")
                if abs(fy) > 1e-18:
                    lines.append(f"{n}, 2,{fy:.12e}")
    # MIDR: mid-thickness ring at z=0.25
    lines.append("*NSET, NSET=MIDR")
    mid = []
    for it in range(nth):
        mid.append(str(nid(it, nz // 2, nr // 2)))
    for i in range(0, len(mid), 8):
        lines.append(", ".join(mid[i:i + 8]))
    lines += ["*NODE PRINT, NSET=MIDR", "U", "*NODE FILE", "U",
              "*END STEP"]
    open(f"{OUT}/cylthick_press_um7.inp", "w").write("\n".join(lines)
                                                     + "\n")


def cook():
    src = open(f"{OUT}/cook_um5_n16.inp").read()
    nodes = {}
    for m in re.finditer(r"^(\d+),\s*([-\d.]+),\s*([-\d.]+),\s*"
                         r"([-\d.]+)\s*$", src, re.M):
        nodes[int(m.group(1))] = (float(m.group(2)), float(m.group(3)))
    npl = max(nodes)
    h = 1.0
    lines = ["*NODE, NSET=NALL"]
    for nid_, (x, y) in sorted(nodes.items()):
        lines.append(f"{nid_}, {x:.10f}, {y:.10f}, {-h/2:.10f}")
    for nid_, (x, y) in sorted(nodes.items()):
        lines.append(f"{nid_+npl}, {x:.10f}, {y:.10f}, {h/2:.10f}")
    lines.append("*USER ELEMENT, TYPE=UM7, NODES=8, MAXDOF=3, "
                 "INTEGRATIONPOINTS=20")
    lines.append("*ELEMENT, TYPE=UM7, ELSET=EALL")
    elems = []
    for m in re.finditer(r"^(\d+),\s*(\d+),\s*(\d+),\s*(\d+),\s*"
                         r"(\d+)\s*$", src, re.M):
        e, q1, q2, q3, q4 = map(int, m.groups())
        if max(q1, q2, q3, q4) <= npl:
            elems.append((e, q1, q2, q3, q4))
    for e, q1, q2, q3, q4 in elems:
        # the shell quads are counterclockwise seen from +z: use the
        # same order for the bottom face at z = -h/2 (positive detJ)
        bot = [q1, q2, q3, q4]
        top = [q + npl for q in bot]
        lines.append(f"{e}, " + ", ".join(map(str, bot + top)))
    lines += ["*USER SECTION, ELSET=EALL, MATERIAL=EL, CONSTANTS=1",
              "1.0",
              "*MATERIAL, NAME=EL",
              "*ELASTIC",
              "1.0, 0.333333333333",
              "*DENSITY",
              "1.0",
              "*DEPVAR",
              "7",
              "*PLASTIC",
              "100., 0."]
    fix = [n for n, (x, y) in nodes.items() if abs(x) < 1e-9]
    lines.append("*NSET, NSET=NFIX")
    lines += [str(n) for n in sorted(fix)]
    lines += [str(n + npl) for n in sorted(fix)]
    lines.append("*BOUNDARY")
    lines.append("NFIX, 1, 3, 0.")
    # tip edge loads: in-plane consistent loads of the UM5 deck,
    # split half per face
    loads = re.findall(r"^(\d+), 2, ([\d.]+)\s*$",
                       src.split("*CLOAD")[1], re.M)
    lines += ["*STEP", "*STATIC", "*CLOAD"]
    for nid_, f in loads:
        f = float(f)
        for nn in (int(nid_), int(nid_) + npl):
            lines.append(f"{nn}, 2, {f/2:.10f}")
    lines += ["*NODE FILE", "U", "*END STEP"]
    open(f"{OUT}/cook_um7_n16.inp", "w").write("\n".join(lines) + "\n")


def strip():
    # NOT in the run.py suite: the solid tip displacement BC is
    # conditioning-dominated (pushing only mid-thickness tip nodes
    # creates huge local through-thickness shear; pushing the whole
    # tip face forbids the section rotation and makes the problem
    # shear-dominated). A tip MPC (rigid rotation) would be needed.
    nx, ny, nzl = 32, 4, 4
    L, b, t = 1.0, 0.1, 0.01
    dx, dy, dz = L / nx, b / ny, t / nzl

    def nid(ix, iy, iz):
        return 1 + ix + (nx + 1) * (iy + (ny + 1) * iz)

    lines = ["*NODE, NSET=NALL"]
    for iz in range(nzl + 1):
        z = -t / 2 + iz * dz
        for iy in range(ny + 1):
            y = -b / 2 + iy * dy
            for ix in range(nx + 1):
                lines.append(f"{nid(ix,iy,iz)}, {ix*dx:.12f}, "
                             f"{y:.12f}, {z:.12f}")
    lines.append("*USER ELEMENT, TYPE=UM7, NODES=8, MAXDOF=3, "
                 "INTEGRATIONPOINTS=20")
    lines.append("*ELEMENT, TYPE=UM7, ELSET=EALL")
    eid = 0
    for iz in range(nzl):
        for iy in range(ny):
            for ix in range(nx):
                eid += 1
                bot = [nid(ix, iy, iz), nid(ix + 1, iy, iz),
                       nid(ix + 1, iy + 1, iz), nid(ix, iy + 1, iz)]
                top = [nid(ix, iy, iz + 1), nid(ix + 1, iy, iz + 1),
                       nid(ix + 1, iy + 1, iz + 1),
                       nid(ix, iy + 1, iz + 1)]
                lines.append(f"{eid}, " + ", ".join(map(str, bot + top)))
    lines += ["*USER SECTION, ELSET=EALL, MATERIAL=EL, CONSTANTS=1",
              "0.01",
              "*MATERIAL, NAME=EL",
              "*ELASTIC",
              "1000.0, 0.0",
              "*DENSITY",
              "1.0",
              "*DEPVAR",
              "7",
              "*PLASTIC",
              "10.0, 0.0"]
    clamp, tip = [], []
    for iy in range(ny + 1):
        for iz in range(nzl + 1):
            clamp.append(nid(0, iy, iz))
            tip.append(nid(nx, iy, iz))
    lines.append("*NSET, NSET=CLAMP")
    for i in range(0, len(clamp), 8):
        lines.append(", ".join(map(str, clamp[i:i + 8])))
    lines.append("*NSET, NSET=TIP")
    for i in range(0, len(tip), 8):
        lines.append(", ".join(map(str, tip[i:i + 8])))
    lines += ["*BOUNDARY", "CLAMP, 1, 3, 0.",
              "*STEP", "*STATIC", "0.1, 1.5, 0.1, 0.1",
              "*BOUNDARY", "TIP, 3, 3, -1.5",
              "*NODE PRINT, NSET=TIP", "RF", "*NODE FILE", "U",
              "*END STEP"]
    open(f"{OUT}/strip_plast_um7_n32x4.inp", "w").write("\n".join(lines)
                                                        + "\n")


cylthick()
cook()
strip()
print("decks written")
