#!/usr/bin/env python3
"""Benchmark figure generator for the US45 NLGEOM test decks.

Renders, for every test/us45nl*.inp deck (run with '*NODE FILE U'
and '*EL FILE S' appended before *END STEP):
  panel 1: undeformed (gray) + deformed mesh, colored by |u|
  panel 2: deformed mesh colored by von Mises stress (frd nodal)
  panel 3: Newton convergence: residual force per iteration (log)
  panel 4: displacement components of the key node vs time
Buckling decks (eigenvalue steps) show the first mode and the
computed factors instead of panels 3/4.

Pure numpy + Pillow (no matplotlib dependency).
"""
import os
import sys
import numpy as np
from PIL import Image, ImageDraw, ImageFont

RUNDIR = sys.argv[1] if len(sys.argv) > 1 else '.'
OUTDIR = sys.argv[2] if len(sys.argv) > 2 else 'figs'

DECKS = [
    ('us45nlrollup', 'Roll-up, end moment (kappa*L=2); tip (-5.453,-7.082) vs analytic (-5.454,-7.081)'),
    ('us45nlrightangle', 'Right-angle cantilever (Belytschko & Hsieh); tip ux -9.43'),
    ('us45nllshape', 'L-shaped plate (Belytschko & Levy); tip ux -6.01'),
    ('us45nlannulus', 'Slit annular plate (Simo & Fox); end z 17.32'),
    ('us45nltwist', 'Twisted beam 90 deg (MacNeal & Harder); tip uy 0.171'),
    ('us45nltwist1inc', 'Twist in a SINGLE increment (path independence); = 20-inc result to 2e-4'),
    ('us45nlvlasov', 'Vlasov non-uniform torsion, open semicircular section; phi(L) 0.822'),
    ('us45nlpostbuck', 'Post-buckling of an imperfect column (displacement control)'),
    ('us45nlringclose', 'Semi-ring closure by imposed rotation (kappa*L=pi, elastica)'),
    ('us45nlringclose2pi', 'FULL RING closure, kappa*L=2*pi (elastica); tip ux -10.000001, ry=2pi'),
    ('us45nleulerbuckle', 'Euler column buckling (pinned-pinned); factors vs analytic 1.02808*(1,4,9)'),
    ('us45nlplatebuckle', 'Plate buckling, uniaxial compression; factor vs analytic 3.28987'),
]

FONT = {}


def font(sz):
    if sz not in FONT:
        FONT[sz] = ImageFont.load_default(size=sz)
    return FONT[sz]


def parse_frd(path):
    nodes = {}
    quads = []
    blocks = []   # (kind, {node: values})
    with open(path) as f:
        lines = f.readlines()
    i = 0
    n = len(lines)
    in_nodes = False
    in_elems = False
    while i < n:
        ln = lines[i]
        if ln.startswith('    2C'):
            in_nodes = True
            in_elems = False
            i += 1
            continue
        if ln.startswith('    3C'):
            in_nodes = False
            in_elems = True
            i += 1
            continue
        if ln.startswith(' -3') or ln.startswith('9999'):
            in_nodes = False
            in_elems = False
            i += 1
            continue
        if ln.startswith(' -1') and in_nodes:
            # node line: " -1  id  x y z"
            nid = int(ln[3:13])
            x = float(ln[13:25])
            y = float(ln[25:37])
            z = float(ln[37:49])
            nodes[nid] = (x, y, z)
            i += 1
            continue
        if ln.startswith(' -2') and in_elems:
            # connectivity line: 4 node numbers in 10-char fields
            nums = [int(ln[j:j + 10]) for j in (3, 13, 23, 33)]
            quads.append(nums)
            i += 1
            continue
        if ln.startswith(' -4'):
            kind = ln[3:3 + 12].strip()
            i += 1
            # skip -5 header lines
            while i < n and lines[i].startswith(' -5'):
                i += 1
            vals = {}
            while i < n and lines[i].startswith(' -1'):
                dl = lines[i]
                nid = int(dl[3:13])
                rest = dl[13:].rstrip('\n')
                v = []
                for k in range(0, len(rest), 12):
                    try:
                        v.append(float(rest[k:k + 12]))
                    except ValueError:
                        break
                vals[nid] = v
                i += 1
            blocks.append((kind, vals))
            continue
        i += 1
    return nodes, quads, blocks


def parse_cvg(path):
    rows = []
    if not os.path.exists(path):
        return rows
    with open(path) as f:
        for ln in f:
            p = ln.split()
            if len(p) >= 8 and p[0].isdigit():
                try:
                    rows.append((int(p[0]), int(p[1]), int(p[3]),
                                 float(p[5]), float(p[6])))
                except ValueError:
                    pass
    return rows


def parse_sta_times(path):
    times = []
    if not os.path.exists(path):
        return times
    with open(path) as f:
        for ln in f:
            p = ln.split()
            if len(p) >= 6 and p[0].isdigit():
                try:
                    times.append(float(p[4]))
                except ValueError:
                    pass
    return times


def pca_plane(coords):
    c = coords - coords.mean(axis=0)
    _, _, vt = np.linalg.svd(c, full_matrices=False)
    return c @ vt[0], c @ vt[1]


def jet(t):
    t = max(0.0, min(1.0, t))
    stops = [(0.0, (0, 0, 143)), (0.125, (0, 0, 255)),
             (0.375, (0, 255, 255)), (0.625, (255, 255, 0)),
             (0.875, (255, 0, 0)), (1.0, (128, 0, 0))]
    for (t0, c0), (t1, c1) in zip(stops, stops[1:]):
        if t <= t1:
            f = 0 if t1 == t0 else (t - t0) / (t1 - t0)
            return tuple(int(a + (b - a) * f) for a, b in zip(c0, c1))
    return stops[-1][1]


def von_mises(s):
    sxx, syy, szz, sxy, syz, szx = s[:6]
    return np.sqrt(0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2
                          + (szz - sxx) ** 2)
                   + 3 * (sxy ** 2 + syz ** 2 + szx ** 2))


def draw_mesh(img, box, x0, coords, quads, colors, undef=None,
              ucolors=None):
    d = ImageDraw.Draw(img, 'RGBA')
    px0, py0, px1, py1 = box
    W = px1 - px0
    H = py1 - py0
    allpts = coords
    if undef is not None:
        allpts = np.vstack([coords, undef])
    xmin, ymin = allpts.min(axis=0)
    xmax, ymax = allpts.max(axis=0)
    sx = (W - 30) / max(xmax - xmin, 1e-12)
    sy = (H - 30) / max(ymax - ymin, 1e-12)
    s = min(sx, sy)

    def P(pt):
        return (px0 + 15 + (pt[0] - xmin) * s,
                py0 + 15 + (ymax - pt[1]) * s)

    if undef is not None:
        for q in quads:
            pts = [P(undef[nid - 1]) for nid in q]
            d.line(pts + [pts[0]], fill=(120, 120, 120, 160), width=1)
    for qi, q in enumerate(quads):
        pts = [P(coords[nid - 1]) for nid in q]
        col = colors[qi]
        d.polygon(pts, fill=col + (235,), outline=(40, 40, 40, 255))
    return d


def colorbar(img, box, vmin, vmax, label):
    d = ImageDraw.Draw(img)
    px0, py0, px1, py1 = box
    for j in range(py0, py1):
        t = 1 - (j - py0) / max(py1 - py0 - 1, 1)
        d.line([(px0, j), (px0 + 14, j)], fill=jet(t))
    d.text((px0 + 18, py0 - 4), f"{vmax:.3g}", fill=(0, 0, 0),
           font=font(13))
    d.text((px0 + 18, py1 - 10), f"{vmin:.3g}", fill=(0, 0, 0),
           font=font(13))
    d.text((px0 - 4, py1 + 6), label, fill=(40, 40, 40),
           font=font(13))


def log_plot(img, box, ys, inc_ids, title):
    d = ImageDraw.Draw(img)
    px0, py0, px1, py1 = box
    d.rectangle(box, outline=(80, 80, 80))
    ys = np.array([max(y, 1e-30) for y in ys])
    lmax = np.log10(ys.max())
    lmin = max(np.log10(ys.min()), lmax - 12)
    W = px1 - px0 - 20

    def Y(v):
        return py1 - 10 - (np.log10(max(v, 1e-30)) - lmin) \
            / max(lmax - lmin, 1e-12) * (py1 - py0 - 25)

    xprev = None
    for k, (y, inc) in enumerate(zip(ys, inc_ids)):
        x = px0 + 10 + k / max(len(ys) - 1, 1) * W
        if xprev is not None and inc == inc_ids[k - 1]:
            d.line([(xprev, Y(ys[k - 1])), (x, Y(y))],
                   fill=(30, 90, 200), width=2)
        d.ellipse([x - 2, Y(y) - 2, x + 2, Y(y) + 2],
                  fill=(30, 90, 200))
        if k > 0 and inc != inc_ids[k - 1]:
            d.line([(x, py0 + 8), (x, py1 - 10)],
                   fill=(200, 60, 60, 160))
        xprev = x
    for dec in range(int(lmin), int(lmax) + 1):
        yy = Y(10.0 ** dec)
        if py0 + 12 < yy < py1 - 8:
            d.text((px0 + 4, yy - 7), f"1e{dec}", fill=(90, 90, 90),
                   font=font(11))
    d.text((px0 + 6, py0 - 18), title, fill=(0, 0, 0), font=font(14))


def xy_plot(img, box, xs, series, title, xlab):
    d = ImageDraw.Draw(img)
    px0, py0, px1, py1 = box
    d.rectangle(box, outline=(80, 80, 80))
    if not xs:
        return
    xs = np.array(xs)
    allv = np.concatenate([v for _, v, _ in series])
    vmin, vmax = allv.min(), allv.max()
    W = px1 - px0 - 20
    Hh = py1 - py0 - 25

    def X(t):
        return px0 + 10 + (t - xs.min()) / max(xs.max() - xs.min(),
                                               1e-12) * W

    def Y(v):
        return py1 - 10 - (v - vmin) / max(vmax - vmin, 1e-12) * Hh
    cols = [(200, 30, 30), (30, 130, 30), (30, 60, 200),
            (160, 30, 160)]
    for si, (lab, v, _) in enumerate(series):
        pts = [(X(t), Y(y)) for t, y in zip(xs, v)]
        d.line(pts, fill=cols[si % 4], width=2)
    ly = py0 + 4
    for si, (lab, _, _) in enumerate(series):
        d.text((px1 - 150, ly), lab, fill=cols[si % 4],
               font=font(13))
        ly += 16
    d.text((px0 + 6, py0 - 18), title, fill=(0, 0, 0), font=font(14))
    d.text((px1 - 60, py1 - 2), xlab, fill=(60, 60, 60),
           font=font(12))


def make_figure(deck, caption):
    name = deck
    frd = os.path.join(RUNDIR, name + '.frd')
    nodes, quads, blocks = parse_frd(frd)
    nids = sorted(nodes)
    idx = {nid: k for k, nid in enumerate(nids)}
    X0 = np.array([nodes[nid] for nid in nids])

    is_buckling = 'buckle' in name
    disp_blocks = [b for b in blocks if b[0] == 'DISP']
    stress_blocks = [b for b in blocks if b[0] == 'STRESS']

    img = Image.new('RGB', (1500, 1080), 'white')
    d = ImageDraw.Draw(img)
    d.text((20, 12), name, fill=(0, 0, 0), font=font(26))
    d.text((20, 46), caption, fill=(60, 60, 60), font=font(15))
    boxes = [(20, 90, 730, 560), (770, 90, 1480, 560),
             (20, 640, 730, 1020), (770, 640, 1480, 1020)]

    # panel 1: deformed by |u|
    if disp_blocks:
        disp = disp_blocks[-1][1]
        U = np.array([disp[nid][:3] for nid in nids])
        Xd = X0 + U
        umag = np.linalg.norm(U, axis=1)
        uq = np.array([umag[[idx[q_] for q_ in q]].mean()
                       for q in quads])
        u_min, u_max = uq.min(), uq.max()
        colors = [jet((v - u_min) / max(u_max - u_min, 1e-12))
                  for v in uq]
        ux, uy = pca_plane(Xd)
        u0x, u0y = pca_plane(X0)
        draw_mesh(img, boxes[0], 0, np.stack([ux, uy], axis=1),
                  quads, colors,
                  undef=np.stack([u0x, u0y], axis=1))
        d2 = ImageDraw.Draw(img)
        d2.text((boxes[0][0] + 4, boxes[0][1] - 18),
                'deformed shape (color: |u|; gray: undeformed)',
                fill=(0, 0, 0), font=font(14))
        colorbar(img, (boxes[0][2] - 60, boxes[0][1] + 30,
                       boxes[0][2] - 44, boxes[0][1] + 160),
                 u_min, u_max, '|u|')

    # panel 2: von Mises
    if stress_blocks:
        sv = stress_blocks[-1][1]
        vm = np.array([von_mises(sv[nid]) for nid in nids])
        vmq = np.array([vm[[idx[q_] for q_ in q]].mean()
                        for q in quads])
        s_min, s_max = vmq.min(), vmq.max()
        colors = [jet((v - s_min) / max(s_max - s_min, 1e-12))
                  for v in vmq]
        ux, uy = pca_plane(X0 + np.array(
            [disp_blocks[-1][1][nid][:3] for nid in nids]))
        draw_mesh(img, boxes[1], 0, np.stack([ux, uy], axis=1),
                  quads, colors)
        d2 = ImageDraw.Draw(img)
        d2.text((boxes[1][0] + 4, boxes[1][1] - 18),
                'deformed shape (color: von Mises stress)',
                fill=(0, 0, 0), font=font(14))
        colorbar(img, (boxes[1][2] - 60, boxes[1][1] + 30,
                       boxes[1][2] - 44, boxes[1][1] + 160),
                 s_min, s_max, 'vM')

    if is_buckling:
        # eigenvalues from the .dat + mode info text
        d2 = ImageDraw.Draw(img)
        txt = []
        datp = os.path.join(RUNDIR, name + '.dat')
        if os.path.exists(datp):
            for ln in open(datp):
                if 'BUCKLING' in ln.upper() or 'EIGENVALUE' \
                        in ln.upper() or ln.strip().startswith(
                        'NO STEP'):
                    txt.append(ln.strip())
            # factors lines
            for ln in open(datp):
                p = ln.split()
                if len(p) == 2:
                    try:
                        m = int(p[0])
                        v = float(p[1])
                        txt.append(f"mode {m:2d}: factor {v:.6g}")
                    except ValueError:
                        pass
        seen = set()
        lines = [t for t in txt if not (t in seen or seen.add(t))][:9]
        d2.text((boxes[2][0] + 8, boxes[2][1] + 10),
                'eigenvalue step (no Newton iterations);'
                ' buckling factors:', fill=(0, 0, 0), font=font(15))
        d2.text((boxes[2][0] + 8, boxes[2][1] + 40),
                "\n".join(lines), fill=(0, 0, 0), font=font(14))
        # mode shape evolution: plot |u| of modes 1..n in panel 4?
        if len(disp_blocks) > 1:
            xs = list(range(1, len(disp_blocks) + 1))
            fmax = []
            for kind, vals in disp_blocks:
                uu = np.array([vals[nid][:3] for nid in nids])
                fmax.append(np.linalg.norm(uu, axis=1).max())
            xy_plot(img, boxes[3], xs,
                     [('max|u| of mode', fmax, None)],
                     'mode shapes (frd modes)', 'mode')
        else:
            d2.text((boxes[3][0] + 8, boxes[3][1] + 20),
                    'single mode in frd', fill=(120, 120, 120),
                    font=font(14))
    else:
        # panel 3: convergence
        rows = parse_cvg(os.path.join(RUNDIR, name + '.cvg'))
        if rows:
            ys = [r[3] for r in rows if r[3] > 0]
            incs = [r[1] for r in rows if r[3] > 0]
            log_plot(img, (boxes[2][0] + 40, boxes[2][1] + 30,
                           boxes[2][2] - 10, boxes[2][3] - 20),
                     ys, incs,
                     'Newton convergence: residual force per '
                     'iteration (red: new increment)')
        # panel 4: key node displacement history
        times = parse_sta_times(os.path.join(RUNDIR, name + '.sta'))
        if disp_blocks and len(disp_blocks) >= 1:
            Uall = np.array([[b[1][nid][:3] for nid in nids]
                             for b in disp_blocks])
            key = np.linalg.norm(Uall[-1], axis=1).argmax()
            kk = nids[key]
            us = Uall[:, key, :]
            xs = times[:len(us)] if len(times) >= len(us) \
                else list(range(1, len(us) + 1))
            xy_plot(img, boxes[3], xs,
                     [('ux', us[:, 0], None), ('uy', us[:, 1], None),
                      ('uz', us[:, 2], None)],
                     f'displacement history of node {kk} '
                     f'(max-|u| node)', 'time')
    os.makedirs(OUTDIR, exist_ok=True)
    out = os.path.join(OUTDIR, name + '.png')
    img.save(out)
    print('wrote', out)


for deck, cap in DECKS:
    try:
        make_figure(deck, cap)
    except Exception as e:
        print('FAILED', deck, e)
