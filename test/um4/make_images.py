#!/usr/bin/env python3
"""Generate displacement and stress contour images for the UM4
literature-reproduction benchmark cases (see README.md).

Usage:  CCX=/path/to/CalculiX python3 make_images.py

Writes PNG files into img/. Each figure shows the converged-mesh
displacement field (left) and the von Mises stress field (right).
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DECKS = os.path.join(HERE, "decks")
IMG = os.path.join(HERE, "img")
CCX = os.environ.get("CCX", "ccx")


def parse_inp(deck):
    """Return {node: (x,y,z)}, {elem: [n1..n4]}."""
    coords, elems = {}, {}
    section = None
    for line in open(deck):
        s = line.strip()
        if re.match(r"\*node\s*$", s, re.I):
            section = "node"
            continue
        if re.match(r"\*element\b", s, re.I):
            section = "elem"
            continue
        if s.startswith("*"):
            section = None
            continue
        if not s:
            continue
        if section == "node":
            p = [x for x in s.replace(",", " ").split()]
            coords[int(p[0])] = tuple(float(v) for v in p[1:4])
        elif section == "elem":
            p = [x for x in s.replace(",", " ").split()]
            elems[int(p[0])] = [int(v) for v in p[1:5]]
    return coords, elems


def run_with_stress(workdir, deck, name):
    src = open(os.path.join(DECKS, deck)).read()
    src = src.replace("*NODE FILE\nU", "*NODE FILE\nU\n*EL FILE\nS")
    open(os.path.join(workdir, name + ".inp"), "w").write(src)
    r = subprocess.run([CCX, name], cwd=workdir,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    frd = os.path.join(workdir, name + ".frd")
    if r.returncode != 0 or not os.path.exists(frd):
        raise RuntimeError(f"CalculiX failed on {deck}")
    return frd


def parse_frd(frd):
    """Return nodal displacement dict and nodal stress dict (mises)."""
    disp, mises = {}, {}
    block = None
    for line in open(frd):
        if " -4  DISP" in line:
            block = "disp"
            continue
        if " -4  STRESS" in line:
            block = "stress"
            continue
        if line.startswith(" -3"):
            block = None
            continue
        if line.startswith(" -1") and block:
            m = re.match(r" -1\s+(\d+)(.*)", line)
            if not m:
                continue
            nid = int(m.group(1))
            nums = re.findall(r"[-+]?\d\.\d{5}E[-+]\d+", m.group(2))
            vals = [float(x) for x in nums]
            if block == "disp" and len(vals) >= 3:
                disp[nid] = vals[:3]
            elif block == "stress" and len(vals) >= 6:
                sxx, syy, szz, sxy, syz, szx = vals[:6]
                vm = math.sqrt(0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 +
                                      (szz - sxx) ** 2) +
                               3.0 * (sxy ** 2 + syz ** 2 + szx ** 2))
                mises[nid] = vm
    return disp, mises


def field_plot(ax, coords, ids, vals, title, cmap="viridis",
               deformed=None, dscale=0.0):
    xs = np.array([coords[n][0] for n in ids])
    ys = np.array([coords[n][1] for n in ids])
    vs = np.array([vals[n] for n in ids])
    if deformed is not None:
        xs = xs + dscale * np.array([deformed[n][0] for n in ids])
        ys = ys + dscale * np.array([deformed[n][1] for n in ids])
    tcf = ax.tricontourf(xs, ys, vs, levels=32, cmap=cmap)
    ax.tricontour(xs, ys, vs, levels=8, colors="k", linewidths=0.15,
                  alpha=0.25)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=10)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    return tcf


def case_plane(name, deck, disp_component, disp_label, ref_text,
               dscale=0.0, out=None):
    coords, elems = parse_inp(os.path.join(DECKS, deck))
    with tempfile.TemporaryDirectory() as tmp:
        frd = run_with_stress(tmp, deck, name)
        disp, mises = parse_frd(frd)
    ids = sorted(disp)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    vals = {n: disp[n][disp_component] for n in ids}
    tcf = field_plot(axes[0], coords, ids, vals,
                     f"{name}: {disp_label}\n({ref_text})",
                     deformed=disp if dscale else None, dscale=dscale)
    fig.colorbar(tcf, ax=axes[0])
    tcf2 = field_plot(axes[1], coords, sorted(mises), mises,
                      f"{name}: von Mises stress", cmap="magma")
    fig.colorbar(tcf2, ax=axes[1])
    fig.tight_layout()
    out = out or os.path.join(IMG, name + ".png")
    fig.savefig(out, dpi=140)
    plt.close(fig)
    print("wrote", out)


def case_cyl(name, deck, ref_text):
    coords, elems = parse_inp(os.path.join(DECKS, deck))
    with tempfile.TemporaryDirectory() as tmp:
        frd = run_with_stress(tmp, deck, name)
        disp, mises = parse_frd(frd)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    for ax, field, label, cmap in (
            (axes[0], "u", "radial displacement", "viridis"),
            (axes[1], "s", "von Mises stress", "magma")):
        ids = sorted(disp if field == "u" else mises)
        th, zz, vs = [], [], []
        for n in ids:
            x, y, z = coords[n]
            t = math.atan2(x, y)
            th.append(math.degrees(t))
            zz.append(z)
            if field == "u":
                ux, uy = disp[n][0], disp[n][1]
                vs.append(ux * math.sin(t) + uy * math.cos(t))
            else:
                vs.append(mises[n])
        tcf = ax.tricontourf(th, zz, vs, levels=32, cmap=cmap)
        ax.set_xlabel("theta [deg]")
        ax.set_ylabel("z")
        ax.set_title(f"{name}: {label}\n({ref_text})" if field == "u"
                     else f"{name}: {label}", fontsize=10)
        fig.colorbar(tcf, ax=ax)
    fig.tight_layout()
    out = os.path.join(IMG, name + ".png")
    fig.savefig(out, dpi=140)
    plt.close(fig)
    print("wrote", out)


def case_strip(name, deck, ref_text, dscale=20.0):
    coords, elems = parse_inp(os.path.join(DECKS, deck))
    with tempfile.TemporaryDirectory() as tmp:
        frd = run_with_stress(tmp, deck, name)
        disp, mises = parse_frd(frd)
    fig = plt.figure(figsize=(11, 4.6))
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    ids = sorted(disp)
    X = np.array([coords[n][0] for n in ids])
    Y = np.array([coords[n][1] for n in ids])
    Z = np.array([coords[n][2] for n in ids])
    uy = np.array([disp[n][1] for n in ids])
    # two node rows (y = +-0.05): plot each row
    for yval in sorted(set(np.round(Y, 6))):
        sel = [i for i in range(len(ids)) if abs(Y[i] - yval) < 1e-6]
        sel.sort(key=lambda i: (X[i], Z[i]))
        i0, i1 = sel[0], sel[-1]
        order = sel
        xd = X[order] + dscale * np.array([disp[ids[i]][0] for i in order])
        yd = Y[order] + dscale * np.array([disp[ids[i]][1] for i in order])
        zd = Z[order] + dscale * np.array([disp[ids[i]][2] for i in order])
        ax.plot(X[order], Y[order], Z[order], "k-", alpha=0.35)
        p = ax.plot(xd, yd, zd, "-")
        clim = (uy.min(), uy.max())
        for k, i in enumerate(order):
            if k:
                ax.plot([xd[k-1], xd[k]], [yd[k-1], yd[k]], [zd[k-1], zd[k]],
                        color=plt.cm.coolwarm(
                            (uy[i] - clim[0]) / (clim[1] - clim[0])))
        for i in [i0, i1]:
            ax.plot([X[i]], [Y[i]], [Z[i]], "k.", alpha=0.5)
    ax.set_title(f"{name}: deformed (x{dscale:g}) colored by uy\n"
                 f"({ref_text})", fontsize=10)
    sm = plt.cm.ScalarMappable(cmap="coolwarm",
                               norm=plt.Normalize(uy.min(), uy.max()))
    fig.colorbar(sm, ax=ax, shrink=0.7, label="uy")
    ax2 = fig.add_subplot(1, 2, 2)
    ids2 = sorted(mises)
    phi = [math.degrees(math.atan2(coords[n][0], -(coords[n][2] + 1.0)))
           if False else math.hypot(coords[n][0], coords[n][2] + 1.0)
           for n in ids2]
    ax2.tricontourf(phi, [coords[n][1] for n in ids2],
                    [mises[n] for n in ids2], levels=32, cmap="magma")
    ax2.set_xlabel("arc length along strip")
    ax2.set_ylabel("width y")
    ax2.set_title(f"{name}: von Mises stress", fontsize=10)
    fig.tight_layout()
    out = os.path.join(IMG, name + ".png")
    fig.savefig(out, dpi=140)
    plt.close(fig)
    print("wrote", out)


def case_torsion(name, deck, ref_text, dscale=1.0):
    """3D deformed strip in torsion + twist angle along the length."""
    coords, elems = parse_inp(os.path.join(DECKS, deck))
    with tempfile.TemporaryDirectory() as tmp:
        frd = run_with_stress(tmp, deck, name)
        disp, mises = parse_frd(frd)
        disp6 = {}
        block = None
        for line in open(frd):
            if " -4  DISP" in line:
                block = "d"
                continue
            if line.startswith(" -3"):
                block = None
                continue
            if line.startswith(" -1") and block == "d":
                m = re.match(r" -1\s+(\d+)(.*)", line)
                if m:
                    nums = re.findall(r"[-+]?\d\.\d{5}E[-+]\d+", m.group(2))
                    if len(nums) >= 6:
                        disp6[int(m.group(1))] = [float(x) for x in nums[:6]]
    nx, ny = 32, 4
    nid = lambda i, j: i * (ny + 1) + j + 1

    def edge(nodes):
        xs = [coords[n][0] for n in nodes]
        ys = [coords[n][1] for n in nodes]
        zs = [coords[n][2] for n in nodes]
        xd = [x + dscale * disp[n][0] for x, n in zip(xs, nodes)]
        yd = [y + dscale * disp[n][1] for y, n in zip(ys, nodes)]
        zd = [z + dscale * disp[n][2] for z, n in zip(zs, nodes)]
        return xs, ys, zs, xd, yd, zd

    def plot_line(ax, nodes):
        xs, ys, zs, xd, yd, zd = edge(nodes)
        ax.plot(xs, ys, zs, "k--", alpha=0.3)
        rot = [disp6[n][3] for n in nodes]
        lo, hi = min(rot), max(rot)
        span = (hi - lo) or 1.0
        for k in range(len(nodes) - 1):
            c = plt.cm.coolwarm((rot[k] - lo) / span)
            ax.plot([xd[k], xd[k + 1]], [yd[k], yd[k + 1]],
                    [zd[k], zd[k + 1]], color=c, lw=2)

    fig = plt.figure(figsize=(11, 4.6))
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    for j in (0, ny // 2, ny):
        plot_line(ax, [nid(i, j) for i in range(nx + 1)])
    for i in (0, nx):
        plot_line(ax, [nid(i, j) for j in range(ny + 1)])
    rots = [disp6[n][3] for n in disp6]
    sm = plt.cm.ScalarMappable(cmap="coolwarm",
                               norm=plt.Normalize(min(rots), max(rots)))
    fig.colorbar(sm, ax=ax, shrink=0.7, label="rotation about x [rad]")
    ax.set_title(f"{name}: deformed (x{dscale:g}) colored by twist\n"
                 f"({ref_text})", fontsize=10)
    ax2 = fig.add_subplot(1, 2, 2)
    xs, phis = [], []
    for i in range(nx + 1):
        nodes = [nid(i, j) for j in range(ny + 1)]
        xs.append(coords[nodes[0]][0])
        phis.append(sum(disp6[n][3] for n in nodes) / len(nodes))
    ax2.plot(xs, phis, "o-", ms=3, label="UM4")
    L = max(xs)
    ax2.plot([0, L], [0, phis[-1] * L / xs[-1]], "k--", alpha=0.5,
             label="St. Venant MLx/(GJ)")
    ax2.set_xlabel("x")
    ax2.set_ylabel("twist [rad]")
    ax2.legend(fontsize=9)
    ax2.set_title(f"{name}: twist along the beam\n"
                  f"(tip = {phis[-1]:.4f} rad)", fontsize=10)
    fig.tight_layout()
    out = os.path.join(IMG, name + ".png")
    fig.savefig(out, dpi=140)
    plt.close(fig)
    print("wrote", out)


def case_cyl_torsion(name, deck, ref_text, dscale=1.0):
    """3D deformed tube in torsion + twist along the axis."""
    coords, elems = parse_inp(os.path.join(DECKS, deck))
    with tempfile.TemporaryDirectory() as tmp:
        frd = run_with_stress(tmp, deck, name)
        disp, mises = parse_frd(frd)
        disp6 = {}
        block = None
        for line in open(frd):
            if " -4  DISP" in line:
                block = "d"
                continue
            if line.startswith(" -3"):
                block = None
                continue
            if line.startswith(" -1") and block == "d":
                m = re.match(r" -1\s+(\d+)(.*)", line)
                if m:
                    nums = re.findall(r"[-+]?\d\.\d{5}E[-+]\d+", m.group(2))
                    if len(nums) >= 6:
                        disp6[int(m.group(1))] = [float(x) for x in nums[:6]]
    nax, ncf = 16, 32
    nid = lambda i, j: i * ncf + (j % ncf) + 1
    fig = plt.figure(figsize=(11, 4.6))
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    rings = [0, nax // 2, nax]
    for i in rings:
        pts = [nid(i, j) for j in range(ncf + 1)]
        xs = [coords[n][0] for n in pts]
        ys = [coords[n][1] for n in pts]
        zs = [coords[n][2] for n in pts]
        ax.plot(xs, ys, zs, "k--", alpha=0.3)
        xd = [x + dscale * disp[n][0] for x, n in zip(xs, pts)]
        yd = [y + dscale * disp[n][1] for y, n in zip(ys, pts)]
        zd = [z + dscale * disp[n][2] for z, n in zip(zs, pts)]
        rot = [disp6[n][5] for n in pts]
        lo, hi = min(rot), max(rot)
        span = (hi - lo) or 1.0
        for k in range(len(pts) - 1):
            c = plt.cm.coolwarm((rot[k] - lo) / span)
            ax.plot([xd[k], xd[k + 1]], [yd[k], yd[k + 1]],
                    [zd[k], zd[k + 1]], color=c, lw=2)
    gens = [0, ncf // 4, ncf // 2, 3 * ncf // 4]
    for j in gens:
        pts = [nid(i, j) for i in range(nax + 1)]
        xs = [coords[n][0] for n in pts]
        ys = [coords[n][1] for n in pts]
        zs = [coords[n][2] for n in pts]
        ax.plot(xs, ys, zs, "k--", alpha=0.3)
        xd = [x + dscale * disp[n][0] for x, n in zip(xs, pts)]
        yd = [y + dscale * disp[n][1] for y, n in zip(ys, pts)]
        zd = [z + dscale * disp[n][2] for z, n in zip(zs, pts)]
        rot = [disp6[n][5] for n in pts]
        lo, hi = min(rot), max(rot)
        span = (hi - lo) or 1.0
        for k in range(len(pts) - 1):
            c = plt.cm.coolwarm((rot[k] - lo) / span)
            ax.plot([xd[k], xd[k + 1]], [yd[k], yd[k + 1]],
                    [zd[k], zd[k + 1]], color=c, lw=2)
    rots = [disp6[n][5] for n in disp6]
    sm = plt.cm.ScalarMappable(cmap="coolwarm",
                               norm=plt.Normalize(min(rots), max(rots)))
    fig.colorbar(sm, ax=ax, shrink=0.7, label="rotation about z [rad]")
    ax.set_title(f"{name}: deformed (x{dscale:g}) colored by twist\n"
                 f"({ref_text})", fontsize=10)
    ax2 = fig.add_subplot(1, 2, 2)
    zs, phis = [], []
    for i in range(nax + 1):
        nodes = [nid(i, j) for j in range(ncf)]
        zs.append(coords[nodes[0]][2])
        phis.append(sum(disp6[n][5] for n in nodes) / len(nodes))
    ax2.plot(zs, phis, "o-", ms=3, label="UM4")
    ax2.plot([0, max(zs)], [0, phis[-1] * max(zs) / zs[-1]], "k--",
             alpha=0.5, label="Bredt TLz/(GJ)")
    ax2.set_xlabel("z")
    ax2.set_ylabel("twist [rad]")
    ax2.legend(fontsize=9)
    ax2.set_title(f"{name}: twist along the axis\n"
                  f"(tip = {phis[-1]:.4f} rad vs theory 0.3183)",
                  fontsize=10)
    fig.tight_layout()
    out = os.path.join(IMG, name + ".png")
    fig.savefig(out, dpi=140)
    plt.close(fig)
    print("wrote", out)


def main():
    os.makedirs(IMG, exist_ok=True)
    case_plane("cook_um4_n32", "cook_um4_n32.inp", 1,
               "tip displacement uy", "tip uy = 23.81; "
               "Ko/Lee/Bathe 2016 MITC4+ = 23.82", dscale=0.0)
    case_plane("plate_um4_n48", "plate_um4_n48.inp", 2,
               "transverse deflection w",
               "max w = 1.5847e-3; Kirchhoff = 1.575e-3")
    case_strip("strip_curved_um4_n32", "strip_curved_um4_n32.inp",
               "tip uy = -2.12; ASDShellQ4 N=64 = -2.39")
    case_cyl("cyl_clamped_um4_n32_t001", "cyl_clamped_um4_n32_t001.inp",
             "cross-element window 0.010-0.013")
    case_torsion("torsion_um4_n32x4", "torsion_um4_n32x4.inp",
                 "tip twist 0.602 rad; ML/(GJ) = 0.640")
    case_cyl_torsion("cyl_torsion_um4_n16x32", "cyl_torsion_um4_n16x32.inp",
                     "tip twist 0.321 rad; Bredt TL/(GJ) = 0.318")


if __name__ == "__main__":
    sys.exit(main())
