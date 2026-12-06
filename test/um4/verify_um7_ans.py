#!/usr/bin/env python3
"""M1 prototype gate: ANS membrane enhancement for UM7 on Cook N=16.

Extends verify_um6_locking.py: the plain trilinear hex (8.5327) gets an
ANS (assumed natural strain, MITC-style tying) interpolation of the
in-plane membrane strains (eps11, eps22, gamma12) in the local shell
frame at each Gauss point. Transverse shear and thickness strain stay
compatible. Gate: Cook N=16 tip uy >= 20.0 (C3D8I 22.44, MITC4+ 23.41).

Variants selectable via argv[1]: shear-only, mem-only, full, full4
(full 4-point tying for gamma12).

Run:  python3 verify_um7_ans.py [variant]
"""
import os
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from verify_um6_locking import (parse_deck, shape, bmat, C_iso, GP, W,
                                NODE_COORD)

DECKS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "decks")
DECK = "cook_um6_n16.inp"


def frame_at(J):
    e1 = J[:, 0] / np.linalg.norm(J[:, 0])
    e3 = np.cross(J[:, 0], J[:, 1])
    e3 /= np.linalg.norm(e3)
    e2 = np.cross(e3, e1)
    return np.column_stack([e1, e2, e3])  # columns = local axes


def strain_transform(E):
    """6x6 Voigt transform: eps_local = T eps_global (xx,yy,zz,xy,yz,zx)."""
    T = np.zeros((6, 6))
    for a in range(3):
        for b in range(3):
            T[a, b] = E[0, a] * E[0, b] if a == b else 0.0
    T[0, 0] = E[0, 0] ** 2
    T[0, 1] = E[0, 1] ** 2
    T[0, 2] = E[0, 2] ** 2
    T[1, 0] = E[1, 0] ** 2
    T[1, 1] = E[1, 1] ** 2
    T[1, 2] = E[1, 2] ** 2
    T[2, 0] = E[2, 0] ** 2
    T[2, 1] = E[2, 1] ** 2
    T[2, 2] = E[2, 2] ** 2
    T[0, 1] = 2 * E[0, 0] * E[0, 1]
    T[0, 2] = 2 * E[0, 0] * E[0, 2]
    T[1, 2] = 2 * E[1, 0] * E[1, 2]
    # shear rows (engineering): gamma_xy = 2 eps_xy
    T[3, 3] = E[0, 0] * E[1, 0] + E[0, 1] * E[1, 1] + E[0, 2] * E[1, 2]
    # full 3x3 tensor transform for shear:
    for a in range(3):
        for b in range(3):
            T[3, 3] += 0  # placeholder, done properly below
    T = np.zeros((6, 6))
    C = E  # rows = local axes components
    # eps'_ij = E_ai E_bj eps_ab
    T[0, 0] = C[0, 0] * C[0, 0]; T[0, 1] = C[0, 1] * C[0, 1]; T[0, 2] = C[0, 2] * C[0, 2]
    T[1, 0] = C[1, 0] * C[1, 0]; T[1, 1] = C[1, 1] * C[1, 1]; T[1, 2] = C[1, 2] * C[1, 2]
    T[2, 0] = C[2, 0] * C[2, 0]; T[2, 1] = C[2, 1] * C[2, 1]; T[2, 2] = C[2, 2] * C[2, 2]
    T[0, 1] = 2 * C[0, 0] * C[0, 1]; T[0, 2] = 2 * C[0, 0] * C[0, 2]; T[1, 2] = 2 * C[1, 0] * C[1, 2]
    # gamma'_xy = 2 eps'_xy = 2 C_0a C_1b eps_ab ; Voigt col j maps eps_jj or gamma
    T[3, 0] = 2 * C[0, 0] * C[1, 0]; T[3, 1] = 2 * C[0, 1] * C[1, 1]; T[3, 2] = 2 * C[0, 2] * C[1, 2]
    T[3, 3] = C[0, 0] * C[1, 1] + C[0, 1] * C[1, 0]
    T[3, 4] = C[0, 1] * C[1, 2] + C[0, 2] * C[1, 1]
    T[3, 5] = C[0, 2] * C[1, 0] + C[0, 0] * C[1, 2]
    T[4, 0] = 2 * C[1, 0] * C[2, 0]; T[4, 1] = 2 * C[1, 1] * C[2, 1]; T[4, 2] = 2 * C[1, 2] * C[2, 2]
    T[4, 3] = C[1, 0] * C[2, 1] + C[1, 1] * C[2, 0]
    T[4, 4] = C[1, 1] * C[2, 2] + C[1, 2] * C[2, 1]
    T[4, 5] = C[1, 2] * C[2, 0] + C[1, 0] * C[2, 2]
    T[5, 0] = 2 * C[2, 0] * C[0, 0]; T[5, 1] = 2 * C[2, 1] * C[0, 1]; T[5, 2] = 2 * C[2, 2] * C[0, 2]
    T[5, 3] = C[2, 0] * C[0, 1] + C[2, 1] * C[0, 0]
    T[5, 4] = C[2, 1] * C[0, 2] + C[2, 2] * C[0, 1]
    T[5, 5] = C[2, 2] * C[0, 0] + C[2, 0] * C[0, 2]
    return T


def bmat_local_at(xe, r, s, t, E, variant):
    """B in GLOBAL voigt at (r,s,t), with ANS on local membrane strains."""
    _, dN = shape(r, s, t)
    J = xe.T @ dN.T
    detJ = np.linalg.det(J)
    dN_dx = np.linalg.inv(J) @ dN
    Bg = bmat(dN_dx)  # global
    fr = frame_at(J)
    T = strain_transform(fr)
    Bl = T @ Bg  # local strains = T * global strains
    # tying points in-plane: A(0,1) B(0,-1) C(1,0) D(-1,0)
    pts = {"A": (0.0, 1.0), "B": (0.0, -1.0), "C": (1.0, 0.0), "D": (-1.0, 0.0)}
    loc = {}
    for k, (rt, st) in pts.items():
        _, dNt = shape(rt, st, t)
        Jt = xe.T @ dNt.T
        dN_dxt = np.linalg.inv(Jt) @ dNt
        loc[k] = T @ bmat(dN_dxt)
    Ba = Bl.copy()
    if variant in ("shear-only", "full", "full4"):
        # gamma12 (local row 3): tie at A/B in s, C/D in r
        if variant == "full4":
            row = (0.5 * (1 + s) * loc["A"][3] + 0.5 * (1 - s) * loc["B"][3]
                   + 0.5 * (1 + r) * loc["C"][3] + 0.5 * (1 - r) * loc["D"][3]) / 2.0
        else:
            row = 0.5 * (1 + s) * loc["A"][3] + 0.5 * (1 - s) * loc["B"][3]
        Ba[3] = row
    if variant in ("mem-only", "full", "full4"):
        # eps11 tied at C/D in r; eps22 tied at A/B in s
        Ba[0] = 0.5 * (1 + r) * loc["C"][0] + 0.5 * (1 - r) * loc["D"][0]
        Ba[1] = 0.5 * (1 + s) * loc["A"][1] + 0.5 * (1 - s) * loc["B"][1]
    # back to global: eps_global = T^-1 eps_local ; B_global_ans = T^{-1} Ba
    return np.linalg.inv(T) @ Ba, detJ


def elem_stiffness_ans(xe, C, variant):
    K = np.zeros((24, 24))
    for i in range(2):
        for j in range(2):
            for k in range(2):
                r, s, t = GP[i], GP[j], GP[k]
                w = W[i] * W[j] * W[k]
                B, detJ = bmat_local_at(xe, r, s, t, None, variant)
                K += B.T @ C @ B * detJ * w
    return K


def solve(nodes, elems, nfix, loads, variant, E=1.0, nu=1.0 / 3.0):
    C = C_iso(E, nu)
    ndof = 3 * max(nodes)
    rows, cols, vals = [], [], []
    for el in elems:
        xe = np.array([nodes[n] for n in el])
        Ke = elem_stiffness_ans(xe, C, variant)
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
    variant = sys.argv[1] if len(sys.argv) > 1 else "full"
    nodes, elems, nfix, loads = parse_deck(os.path.join(DECKS, DECK))
    tip = tip_node(loads)
    for v in ([variant] if variant != "all" else
              ["plain", "shear-only", "mem-only", "full", "full4"]):
        if v == "plain":
            from verify_um6_locking import solve as solve_plain, MODES_3
            u = solve_plain(nodes, elems, nfix, loads, [])
        else:
            u = solve(nodes, elems, nfix, loads, v)
        print(f"variant {v:11s}: tip uy = {u[3 * (tip - 1) + 1]:8.4f}")
    print("gate: >= 20.0 | refs: C3D8I 22.44, MITC4+ 23.410, converged 23.9642")


if __name__ == "__main__":
    main()
