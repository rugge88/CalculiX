#!/usr/bin/env python3
"""M1 gate, MITC4+ membrane variant: port of um4_Bm (Ko, Lee & Bathe 2016)
onto the 8-node hex (UM7 kinematics): mid-surface quad per element,
assumed membrane strain from 4 triangular subdomains, compatible
transverse shear + thickness strain. Cook N=16 gate >= 20.

Run:  python3 verify_um7_mitc4p.py
"""
import os

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from verify_um6_locking import parse_deck, shape, bmat, C_iso, GP, W

DECKS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "decks")
DECK = "cook_um6_n16.inp"


def cross(a, b):
    return np.array([a[1] * b[2] - a[2] * b[1],
                     a[2] * b[0] - a[0] * b[2],
                     a[0] * b[1] - a[1] * b[0]])


def center(X):
    """um4_center: area-weighted center of the quad (gam weights)."""
    x21, x31, x41 = X[1] - X[0], X[2] - X[0], X[3] - X[0]
    x32, x42 = X[2] - X[1], X[3] - X[1]
    A1 = 0.5 * np.linalg.norm(cross(x21, x41))  # tri (1,2,4)
    A2 = 0.5 * np.linalg.norm(cross(x32, x42))  # tri (2,3,4)
    A3 = 0.5 * np.linalg.norm(cross(x21, x31))  # tri (1,2,3)
    A4 = 0.5 * np.linalg.norm(cross(x31, x41))  # tri (1,3,4)
    gam = np.zeros(4)
    dd = A1 + A2
    gam[0] = (1 + A1 / dd) / 6
    gam[2] = (1 + A2 / dd) / 6
    dd = A3 + A4
    gam[1] = (1 + A3 / dd) / 6
    gam[3] = (1 + A4 / dd) / 6
    return gam


def tri_et(X, gam):
    """um4_tri_et: ET(3,12,4) covariant transported strain coeffs."""
    ET = np.zeros((3, 12, 4))
    X5 = np.sum(gam[:, None] * X, axis=0)
    tri = [(0, 1), (2, 3), (1, 2), (3, 0)]  # (p,q) 0-based, matches Fortran data tri
    tying = [(0.0, -1.0), (0.0, 1.0), (-1.0, 0.0), (1.0, 0.0)]
    for t in range(4):
        p, q = tri[t]
        g1t = X[p] - X5
        g2t = X[q] - X5
        # Fortran um4_tri_et evaluates the quad base vectors at (0,0)
        dNr = np.array([-0.25, 0.25, 0.25, -0.25])
        dNs = np.array([-0.25, -0.25, 0.25, 0.25])
        g1q = X.T @ dNr
        g2q = X.T @ dNs
        nrm = cross(g1q, g2q)
        nrm /= np.linalg.norm(nrm)
        At = np.column_stack([g1t, g2t, nrm])
        Ainv = np.linalg.inv(At.T)
        Cm = np.array([[g1q @ Ainv[:, 0], g1q @ Ainv[:, 1]],
                       [g2q @ Ainv[:, 0], g2q @ Ainv[:, 1]]])
        Etr = np.zeros((3, 12))
        for nt in range(4):
            for k in range(3):
                Etr[0, 3 * nt + k] += -g1t[k] * gam[nt]
                Etr[1, 3 * nt + k] += -g2t[k] * gam[nt]
                Etr[2, 3 * nt + k] += -0.5 * (g1t[k] + g2t[k]) * gam[nt]
        for k in range(3):
            Etr[0, 3 * p + k] += g1t[k]
            Etr[1, 3 * q + k] += g2t[k]
            Etr[2, 3 * q + k] += 0.5 * g1t[k]
            Etr[2, 3 * p + k] += 0.5 * g2t[k]
        for n in range(12):
            ET[0, n, t] = (Cm[0, 0] ** 2 * Etr[0, n]
                           + 2 * Cm[0, 0] * Cm[0, 1] * Etr[2, n]
                           + Cm[0, 1] ** 2 * Etr[1, n])
            ET[1, n, t] = (Cm[0, 0] * Cm[1, 0] * Etr[0, n]
                           + (Cm[0, 0] * Cm[1, 1] + Cm[0, 1] * Cm[1, 0])
                           * Etr[2, n]
                           + Cm[0, 1] * Cm[1, 1] * Etr[1, n])
            ET[2, n, t] = (Cm[1, 0] ** 2 * Etr[0, n]
                           + 2 * Cm[1, 0] * Cm[1, 1] * Etr[2, n]
                           + Cm[1, 1] ** 2 * Etr[1, n])
    return ET


def bm_quad(X, ET, r, s):
    """um4_Bm: assumed membrane B (3,12) in the quad local cartesian frame."""
    EAB = (0.25 * (ET[:, :, 0] + ET[:, :, 1] + ET[:, :, 2] + ET[:, :, 3])
           + 0.5 * (ET[:, :, 3] - ET[:, :, 2]) * r
           + 0.5 * (ET[:, :, 1] - ET[:, :, 0]) * s)
    dNr = np.array([-0.25 * (1 - s), 0.25 * (1 - s),
                    0.25 * (1 + s), -0.25 * (1 + s)])
    dNs = np.array([-0.25 * (1 - r), -0.25 * (1 + r),
                    0.25 * (1 + r), 0.25 * (1 - r)])
    g1 = X.T @ dNr
    g2 = X.T @ dNs
    nrm = cross(g1, g2)
    nrm /= np.linalg.norm(nrm)
    Aq = np.column_stack([g1, g2, nrm])
    Ainv = np.linalg.inv(Aq.T)
    a1, a2, b1, b2 = Ainv[0, 0], Ainv[0, 1], Ainv[1, 0], Ainv[1, 1]
    T = np.array([[a1 * a1, 2 * a1 * a2, a2 * a2],
                  [b1 * b1, 2 * b1 * b2, b2 * b2],
                  [2 * a1 * b1, 2 * (a1 * b2 + a2 * b1), 2 * a2 * b2]])
    Eloc = T @ EAB  # (3,12)
    return Eloc, g1, g2


def elem_stiffness_mitc4p(xe, C):
    """Hex stiffness with MITC4+ assumed membrane (mid-surface quad)."""
    Xq = 0.5 * (xe[:4] + xe[4:])  # mid-plane quad nodes
    gam = center(Xq)
    ET = tri_et(Xq, gam)
    K = np.zeros((24, 24))
    for i in range(2):
        for j in range(2):
            for k in range(2):
                r, s, t = GP[i], GP[j], GP[k]
                w = W[i] * W[j] * W[k]
                _, dN = shape(r, s, t)
                J = xe.T @ dN.T
                detJ = np.linalg.det(J)
                B = bmat(np.linalg.inv(J) @ dN)  # global compatible (6,24)
                # MITC4+ membrane in quad frame -> global
                Eloc, g1, g2 = bm_quad(Xq, ET, r, s)  # (3,12)
                # expand quad (4 nodes) to hex (8 nodes): u_q = (u_bot+u_top)/2
                Bm = np.zeros((3, 24))
                for nd in range(4):
                    for k in range(3):
                        Bm[:, 3 * nd + k] = 0.5 * Eloc[:, 3 * nd + k]
                        Bm[:, 3 * (nd + 4) + k] = 0.5 * Eloc[:, 3 * nd + k]
                # um4_Bm's T converts covariant natural strains to
                # cartesian components directly (global xy for a flat
                # shell): no extra rotation needed
                Bg = Bm  # (3,24) global xx, yy, xy
                Ba = B.copy()
                Ba[0] = Bg[0]   # e_xx
                Ba[1] = Bg[1]   # e_yy
                Ba[3] = Bg[2]   # g_xy
                K += Ba.T @ C @ Ba * detJ * w
    return K


def solve(nodes, elems, nfix, loads, E=1.0, nu=1.0 / 3.0):
    C = C_iso(E, nu)
    ndof = 3 * max(nodes)
    rows, cols, vals = [], [], []
    for el in elems:
        xe = np.array([nodes[n] for n in el])
        Ke = elem_stiffness_mitc4p(xe, C)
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
    u = solve(nodes, elems, nfix, loads)
    print(f"MITC4+ membrane hex: tip uy = {u[3 * (tip - 1) + 1]:8.4f}")
    print("gate >= 20.0 | refs: plain 8.5327, C3D8I 22.44, MITC4+ 23.410, "
          "converged 23.9642")


if __name__ == "__main__":
    main()
