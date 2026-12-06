#!/usr/bin/env python3
"""Independent numerical verification of the UM6 membrane locking.

Reproduces the Cook's membrane case `decks/cook_um6_n16.inp` (N=16, one
solid layer, E=1, nu=1/3) with a plain 8-node trilinear hexahedron (the
UM6 displacement formulation, full 3D, 2x2x2 Gauss) and compares the tip
uy against:

- the regression-lock value of test/um4/run.py (8.5327),
- the native C3D8-with-incompatible-modes reference (22.44),
- the MITC4+ shell reference at N=16 (23.410).

The same mesh is then rerun with Wilson incompatible modes (EAS-type
internal modes, statically condensed per element), in the 3-mode
(xi*eta, eta*zeta, zeta*xi) and 6-mode (+ 1-xi^2, 1-eta^2, 1-zeta^2)
variants, to quantify how much of the locking the enhanced formulation
removes.

Run:  python3 verify_um6_locking.py
"""
import os
import re

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

DECKS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "decks")
DECK = "cook_um6_n16.inp"

GP = [-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0)]
W = [1.0, 1.0]
# C3D8/UM6 node order: bottom face (zeta=-1) CCW, then top face (zeta=+1)
NODE_COORD = [(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1),
              (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)]

# Wilson incompatible modes (zero at all nodes) with d m / d(r,s,t)
MODES = {
    "rs": (lambda r, s, t: r * s,
           (lambda r, s, t: s, lambda r, s, t: r, lambda r, s, t: 0.0)),
    "st": (lambda r, s, t: s * t,
           (lambda r, s, t: 0.0, lambda r, s, t: t, lambda r, s, t: s)),
    "tr": (lambda r, s, t: t * r,
           (lambda r, s, t: t, lambda r, s, t: 0.0, lambda r, s, t: r)),
    "r2": (lambda r, s, t: 1 - r * r,
           (lambda r, s, t: -2 * r, lambda r, s, t: 0.0,
            lambda r, s, t: 0.0)),
    "s2": (lambda r, s, t: 1 - s * s,
           (lambda r, s, t: 0.0, lambda r, s, t: -2 * s,
            lambda r, s, t: 0.0)),
    "t2": (lambda r, s, t: 1 - t * t,
           (lambda r, s, t: 0.0, lambda r, s, t: 0.0,
            lambda r, s, t: -2 * t)),
}
MODES_3 = ["rs", "st", "tr"]
MODES_6 = MODES_3 + ["r2", "s2", "t2"]


def parse_deck(path):
    txt = open(path).read()
    nodes, elems, loads = {}, [], {}
    sect = None
    for line in txt.splitlines():
        s = line.strip()
        if not s or s.startswith("**"):
            continue
        if s.startswith("*"):
            sect = s.split(",")[0].upper()
            continue
        if sect == "*NODE":
            f = s.split(",")
            nodes[int(f[0])] = [float(f[1]), float(f[2]), float(f[3])]
        elif sect == "*ELEMENT":
            f = [int(v) for v in s.split(",")]
            elems.append(f[1:9])
        elif sect == "*CLOAD":
            f = s.split(",")
            if int(f[1]) == 2:
                loads[int(f[0])] = loads.get(int(f[0]), 0.0) + float(f[2])
    m = re.search(r"\*NSET, NSET=NFIX\n((?:\d+\n)+)", txt)
    nfix = set(int(x) for x in m.group(1).split())
    return nodes, elems, nfix, loads


def shape(r, s, t):
    n = np.array([0.125 * (1 + r * a) * (1 + s * b) * (1 + t * c)
                  for a, b, c in NODE_COORD])
    dN = np.array([
        [0.125 * a * (1 + s * b) * (1 + t * c) for a, b, c in NODE_COORD],
        [0.125 * (1 + r * a) * b * (1 + t * c) for a, b, c in NODE_COORD],
        [0.125 * (1 + r * a) * (1 + s * b) * c for a, b, c in NODE_COORD]])
    return n, dN


def bmat(dN_dx):
    B = np.zeros((6, 24))
    for i in range(8):
        B[0, 3 * i] = dN_dx[0, i]
        B[1, 3 * i + 1] = dN_dx[1, i]
        B[2, 3 * i + 2] = dN_dx[2, i]
        B[3, 3 * i] = dN_dx[1, i]
        B[3, 3 * i + 1] = dN_dx[0, i]
        B[4, 3 * i + 1] = dN_dx[2, i]
        B[4, 3 * i + 2] = dN_dx[1, i]
        B[5, 3 * i] = dN_dx[2, i]
        B[5, 3 * i + 2] = dN_dx[0, i]
    return B


def C_iso(E, nu):
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    C = np.full((3, 3), lam)
    C[np.diag_indices(3)] += 2 * mu
    full = np.zeros((6, 6))
    full[:3, :3] = C
    full[3, 3] = full[4, 4] = full[5, 5] = mu
    return full


def elem_stiffness(xe, C, mode_keys):
    nmod = len(mode_keys)
    Kuu = np.zeros((24, 24))
    Kua = np.zeros((24, 3 * nmod)) if nmod else None
    Kaa = np.zeros((3 * nmod, 3 * nmod)) if nmod else None
    for i in range(2):
        for j in range(2):
            for k in range(2):
                r, s, t = GP[i], GP[j], GP[k]
                w = W[i] * W[j] * W[k]
                _, dN = shape(r, s, t)
                J = xe.T @ dN.T
                detJ = np.linalg.det(J)
                dN_dx = np.linalg.inv(J) @ dN  # 3x8
                B = bmat(dN_dx)
                Kuu += B.T @ C @ B * detJ * w
                if nmod:
                    Ba = np.zeros((6, 3 * nmod))
                    for m, key in enumerate(mode_keys):
                        dm = MODES[key][1]
                        dmdx = np.linalg.inv(J) @ np.array(
                            [[dm[0](r, s, t)], [dm[1](r, s, t)],
                             [dm[2](r, s, t)]])
                        for d in range(3):
                            col = 3 * m + d
                            if d == 0:
                                Ba[0, col], Ba[3, col], Ba[5, col] = \
                                    dmdx[0, 0], dmdx[1, 0], dmdx[2, 0]
                            elif d == 1:
                                Ba[1, col], Ba[3, col], Ba[4, col] = \
                                    dmdx[1, 0], dmdx[0, 0], dmdx[2, 0]
                            else:
                                Ba[2, col], Ba[4, col], Ba[5, col] = \
                                    dmdx[2, 0], dmdx[1, 0], dmdx[0, 0]
                    Kua += B.T @ C @ Ba * detJ * w
                    Kaa += Ba.T @ C @ Ba * detJ * w
    if nmod:
        return Kuu - Kua @ np.linalg.solve(Kaa, Kua.T)
    return Kuu


def solve(nodes, elems, nfix, loads, mode_keys, E=1.0, nu=1.0 / 3.0):
    C = C_iso(E, nu)
    ndof = 3 * max(nodes)
    rows, cols, vals = [], [], []
    for el in elems:
        xe = np.array([nodes[n] for n in el])
        Ke = elem_stiffness(xe, C, mode_keys)
        dofs = [3 * (n - 1) + d for n in el for d in range(3)]
        for a in range(24):
            for b in range(24):
                rows.append(dofs[a])
                cols.append(dofs[b])
                vals.append(Ke[a, b])
    K = sp.coo_matrix((vals, (rows, cols)), shape=(ndof, ndof)).tocsr()
    F = np.zeros(ndof)
    for n, v in loads.items():
        F[3 * (n - 1) + 1] = v
    fixed = [3 * (n - 1) + d for n in nfix for d in range(3)]
    free = np.setdiff1d(np.arange(ndof), fixed)
    u = np.zeros(ndof)
    u[free] = spla.spsolve(K[free][:, free], F[free])
    return u


def tip_node(loads):
    target = max(loads.values())
    nids = sorted(n for n, v in loads.items() if v == target)
    return nids[len(nids) // 2]


def main():
    nodes, elems, nfix, loads = parse_deck(os.path.join(DECKS, DECK))
    tip = tip_node(loads)
    print(f"deck={DECK}  nodes={len(nodes)}  elems={len(elems)}  "
          f"nfix={len(nfix)}  total load={sum(loads.values()):.6f}")
    print(f"tip node {tip} at {tuple(nodes[tip])}\n")

    u = solve(nodes, elems, nfix, loads, [])
    print(f"plain trilinear hex (UM6 formulation) : "
          f"tip uy = {u[3 * (tip - 1) + 1]:8.4f}   [run.py lock: 8.5327]")
    u = solve(nodes, elems, nfix, loads, MODES_3)
    print(f"+ 3 Wilson modes (rs, st, tr)         : "
          f"tip uy = {u[3 * (tip - 1) + 1]:8.4f}")
    u = solve(nodes, elems, nfix, loads, MODES_6)
    print(f"+ 6 Wilson modes (+ r2, s2, t2)       : "
          f"tip uy = {u[3 * (tip - 1) + 1]:8.4f}")
    print("\nreferences at N=16: C3D8+incompatible 22.44 | MITC4+ 23.410 | "
          "converged 23.9642")


if __name__ == "__main__":
    main()
