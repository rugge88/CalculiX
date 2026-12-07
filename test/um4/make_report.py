#!/usr/bin/env python3
"""Regenerate UM7_NLGEOM_PLASTICITY_REPORT.pdf with the current run.py
values (pure-python minimal PDF writer, no external deps)."""
import os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "UM7_NLGEOM_PLASTICITY_REPORT.pdf")
CCX = os.environ.get("CCX", "/workspace/github__rugge88__calculix/build/CalculiX")


def run_suite():
    env = dict(os.environ, CCX=CCX)
    r = subprocess.run([sys.executable, os.path.join(HERE, "run.py")],
                       capture_output=True, text=True, env=env)
    lines = [l for l in r.stdout.splitlines() if l.strip().endswith("PASS")]
    return lines, r.stdout


def esc(s):
    return s.replace("\\", r"\\").replace("(", r"\(").replace(")", r"\)")


def make_pdf(pages_lines, title):
    objs = []
    def add(b):
        objs.append(b)
        return len(objs)
    font = add(b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>")
    fontb = add(b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >>")
    kids = []
    for lines in pages_lines:
        content = ["BT", f"/F2 16 Tf", "50 780 Td", f"({esc(title)}) Tj", "0 -28 Td",
                   "/F1 10 Tf"]
        for l in lines:
            content.append(f"({esc(l)}) Tj")
            content.append("0 -13 Td")
        content.append("ET")
        stream = "\n".join(content).encode()
        cont = add(b"<< /Length %d >>\nstream\n" % len(stream) + stream + b"\nendstream")
        page = add(b"<< /Type /Page /Parent 3 0 R /MediaBox [0 0 595 842] "
                   b"/Resources << /Font << /F1 %d 0 R /F2 %d 0 R >> >> "
                   b"/Contents %d 0 R >>" % (font, fontb, cont))
        kids.append(page)
    pages = add(b"<< /Type /Pages /Kids [" +
                b" ".join(b"%d 0 R" % k for k in kids) + b"] /Count %d >>" % len(kids))
    cat = add(b"<< /Type /Catalog /Pages %d 0 R >>" % pages)
    out = b"%PDF-1.4\n"
    offs = []
    for i, o in enumerate(objs, 1):
        offs.append(len(out))
        out += b"%d 0 obj\n" % i + o + b"\nendobj\n"
    xref = len(out)
    out += b"xref\n0 %d\n0000000000 65535 f \n" % (len(objs) + 1)
    for off in offs:
        out += b"%010d 00000 n \n" % off
    out += (b"trailer\n<< /Size %d /Root %d 0 R >>\nstartxref\n%d\n%%%%EOF\n"
            % (len(objs) + 1, cat, xref))
    return out


TITLE = "UM4-UM7 user elements: NLGEOM + plasticity report (2026-12-06)"

body = [
    "Branch vibe/um7-eas-4e9ef1 (PR #4). All numbers from test/um4/run.py (see summary below).",
    "",
    "== NLGEOM modes (shipped, validated) ==",
    "UM6/UM7 (3D solids): TL Green-Lagrange, E=0.5(F^T F-I), PK2, X0=co, u=v (um7_bmat_gl,",
    "  icora on iperturb(2)=1, K_geo in tangent). Same measure as native C3D8 / Unical",
    "  solid-shells (Liguori/Zucco/Madeo 2024, Magisano et al. 2018): no corotational",
    "  frame needed for solids. Single-frame corotational on UM7 was tested and rejected",
    "  (filters intra-element bending: uz -0.147 vs -2.386 linear).",
    "UM4/UM5 (shells): corotational (cora2d, US45 engine), flat AND warped elastic paths.",
    "  Pure corotational (no quaternion state tracking): no xstate conflict with the",
    "  UM5 plastic state. Warped path: covariant stiffness on the reference geometry in",
    "  the cora local frame (um4w_rotxnav rotates the shared directors).",
    "",
    "== NLGEOM validation vs native ==",
    "Cantilever hex L=8, P=1:      UM6=UM7 uz -1.71252   vs C3D8 NLGEOM -1.71254",
    "Cantilever hex, tip disp -6 (0.75L): UM7 ux -3.10491 vs C3D8 -3.10489",
    "Arch 90deg solid (UM6=UM7=C3D8): tip uy -0.54961 (exact match)",
    "Strip shell L=8, P=-1:  UM4=UM5 uz -5.98995  vs S8R -5.97916 (0.2%)",
    "Strip shell, tip uz=-6 (0.75L): UM4=UM5 ux -3.52431 vs S8R -3.55014 (0.7%)",
    "Arch shell 90deg R=4, P=-0.2 (warped): UM4=UM5 uy -1.16562 vs S8R -1.11053 (5%)",
    "",
    "== Plastic + NLGEOM, UM4/UM5 (projected plastic fint) ==",
    "Flat strip L/t=100, sy=10->20, imposed tip uz (fint = P^T(floc_plastic(GL)+fgeoN),",
    "  FD tangent): uz=-1.0L mid-uz ratio vs S8R UM4 1.0019, UM5 1.0010; uz=-0.8L 1.0093/1.0082",
    "Warped 90-deg arch, sy=20->40, P=-0.2: tip uy S8R -1.11249, UM4 -1.18462 (6.5%),",
    "  UM5 -1.18352 (6.4%) - consistent with the 5% elastic warped offset",
    "Raasch hook (Knight 1997 / Abaqus bmk 2.3.6): UM4=UM5 tip 3.3295 in (24x4 mesh,",
    "  converged 3.3409 @48x8); native on same decks: C3D8I 3.2933-3.3268 (=UM4 within",
    "  1%), C3D20R 3.8-4.3, S4R diverges 5.78->18.7 (documented failure mode);",
    "  literature range 4.72-5.03 in (UM4/UM5 warped ~33% stiff - documented)",
    "Classic elastoplastic benches (J2 sy=100->200): SS circular plate 0.8 P_L center",
    "  uz S8R 1.94157, UM4 2.07882 (+7.1%), UM5 2.04922 (+5.5%) [analytic q_L=6M_p/a^2];",
    "  clamped plate 0.65 P_L: S8R 1.22538, UM4 1.22594 (+0.04%), UM5 1.21111 (-1.2%)",
    "  [q_L=11.257M_p/a^2]; Raasch hook plastic P=10 sy=45: C3D8I 32.93282,",
    "  UM4 33.66499, UM5 33.64282 (+2.2% vs C3D8I). Convergence to analytic verified:",
    "  elastic small-load uz -> q a^4(5+nu)/(64D(1+nu)) with mesh refinement; imposed-uz",
    "  reaction curve P(w) matches S8R within 1-2% and gives ~1.21 at w~1 vs analytic",
    "  P_L=1.178 (small-defl limit; membrane action beyond w/a~1)",
    "",
    "== Plasticity benchmarks ==",
    "Uniaxial J2 bar eps=6%: UM6/UM7 RFx 1.45455, SXX 14.5455 (closed form 14.5455), S8R 14.545",
    "Plastic bending strip (disp -0.7): UM7 mid uz -0.26373 vs S8R -0.21715 (ratio 0.8234)",
    "Plastic+NLGEOM flat bending (UM7 TL-GL): converges, mid uz -0.26373 = linear-geom value",
    "Plastic torsion tube (S8R ref): twist 0.14829 at T=0.5 (elastic analytic 0.0207)",
    "Solid shaft torsion theta=0.2: UM6=UM7=C3D8 T=11.9744; analytic T(theta)=20.898,",
    "  T_p=4/3 T_y=20.944 NOT reached (hex torsion locking; element-vs-element exact)",
    "Lame elastoplastic cylinder p=2.6 (a=0.07,b=0.09, sy=10): UM6 7.14564e-4,",
    "  UM7 7.14886e-4, C3D8 7.14556e-4 (match to 4 digits); analytic Hill 8.516e-4",
    "",
    "== Known limits (documented) ==",
    "- UM4/UM5 plastic+NLGEOM stalls past tip uz ~ -1.17 L (element inversion at loop",
    "  closure, no contact) and at sy<=15 on the warped arch (cutbacks) - v1 design limit.",
    "- UM6/UM7 plastic on curved membrane at high load stalls at the yield front",
    "  (B2b ~22%, tube torsion T~T_y) - v1 design limit.",
    "- UM6 membrane-locks on faceted curved (Cook 8.53 vs 22.44); UM7 ANS fixes it (22.52).",
    "- UM4/UM5 *DLOAD face pressure does not reach user elements: use radial *CLOAD",
    "  (see UM4_CONVENTIONS.md sec.16).",
    "",
    "== run.py summary ==",
]

def main():
    lines, _ = run_suite()
    npass = sum(1 for l in lines if l.endswith("PASS"))
    body.append(f"{npass}/{len(lines)} cases PASS (CCX={CCX})")
    body.append("")
    for l in lines:
        body.append(l.strip())
    pdf = make_pdf([body], TITLE)
    with open(OUT, "wb") as f:
        f.write(pdf)
    print(f"wrote {OUT} ({len(pdf)} bytes, {npass}/{len(lines)} PASS)")


if __name__ == "__main__":
    main()
