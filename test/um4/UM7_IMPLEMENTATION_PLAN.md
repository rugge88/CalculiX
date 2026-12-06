# UM7 implementation plan (UM6 + ANS anti-locking)

Date: 2026-12-06. Branch: `vibe/um7-eas-4e9ef1` (PR #4).
Basis: `UM6_LOCKING_VERIFICATION.md` (locking reproduced: Cook N=16
8.5327; Wilson modes only 9.1) and `UM7_ANS_EAS_LITERATURE.md`.

> Correction (2026-12-06, later same day): the 8.5327 "UM6 lock" value
> was an artifact of a transposed Jacobian in `um6_bmat` (see v2
> section below). With the corrected B, UM6 = native C3D8 (Cook 22.49,
> B2b 5.769e-4); the historical 8.5327/6.35e-3 references are superseded.

## 1. Design decision

**UM7 = UM6 with ANS (assumed natural strain / MITC-type) interpolation of
the in-plane membrane strains (and transverse shear) in a local shell
frame at each Gauss point.** Pure assumed-strain modification of the
B-matrix — NOT a mixed EAS with extra fields:

- no new state variables: `*DEPVAR 7` and the per-point state layout of
  UM6 are unchanged;
- the layered 3D J2 flow-theory update (`um6_flow_eps`) and its exact
  consistent tangent carry over unchanged; the element tangent is simply
  `int B_ans^T Ct B_ans`;
- no B-bar (already tried and removed on UM6: stalls Newton at the plastic
  front — `UM4_CONVENTIONS.md` section 12).

Rationale: verification showed Wilson/EAS internal modes do not cure the
trapezoidal / membrane-curvature locking of faceted curved geometry
(8.53 -> 9.1), while ANS/MITC reaches the 22-23 range (C3D8I 22.44, UM4
MITC4+ 23.41). Literature: Bathe & Dvorkin 1984/85/86, Park & Stanley 1986,
Alves de Sousa & Valente 2008, Schwarze & Reese 2011.

## 2. Kinematics

- 8-node trilinear hex, 24 dofs, C3D8 node order (same as UM6).
- Quadrature unchanged: 2x2 in-plane Gauss x 5 Simpson layers
  (`INTEGRATIONPOINTS=20`, `kk=(gp-1)*5+layer`).
- Local shell frame per in-plane Gauss point from the covariant in-plane
  basis (g1, g2) and normal g3 — same approach as the UM4 warped path
  (`um4w_sub.f`: averaged nodal directors, orthonormalized frame).
- ANS: membrane strains eps_11, eps_22, gamma_12 (and transverse shear
  gamma_13, gamma_23) computed at tying points (edge/face midpoints,
  Bathe-Dvorkin MITC4 style — the scheme already used by UM4 in
  `um4_Bs_ANS` / `um4_Bm`) and interpolated to the Gauss points in the
  local frame; thickness strain eps_33 stays compatible (continuum
  element, no thickness locking issue at these aspect ratios).

## 3. Files

| file | change |
|---|---|
| `src/um7_sub.f` | NEW: `um7_shp`, `um7_frame`, `um7_bmat_ans`, `um7_K`, `um7_fint`; calls `um6_flow_eps` for the constitutive update |
| `src/e_c3d_um7.f` | NEW: element driver (copy of `e_c3d_um6.f`, TYPE=UM7) |
| `src/resultsmech_um7.f` | NEW: stress/strain recovery with the same ANS B-matrix |
| `src/e_c3d_u.f` | dispatch `lakonl(2:3).eq.'M7'` -> `e_c3d_um7` |
| `src/resultsmech_u.f` | dispatch UM7 -> `resultsmech_um7` |
| `src/mastruct.c` | UM7 branch like UM6 (hexa8 topology) |
| `src/frd.c` | UM7 output branch like UM6 |
| `src/mafillsmcs.f` | include UM7 in the user-element condition |
| `src/Makefile.inc` | add um7_sub.f / e_c3d_um7.f / resultsmech_um7.f (CMake globs src/*.f automatically) |
| `test/um4/decks/` | new UM7 decks: `cook_um7_n16.inp`, `cylthick_press_um7.inp`, `tensplast_um7.inp`, `bendpl_um7_n32x4.inp` |
| `test/um4/run.py` | UM7 cases next to the UM6 ones |
| `test/um4/README.md`, `UM4_CONVENTIONS.md` | UM7 section (13) |

Deck usage:
```
*USER ELEMENT, TYPE=UM7, NODES=8, MAXDOF=3, INTEGRATIONPOINTS=20
*DEPVAR
7
```

## 4. Tests and acceptance criteria

| test | target |
|---|---|
| 3D constant-strain patch, membrane patch, bending patch | exact |
| element K vs FD of fint (curved, plastic) | rel err < 1e-4 (like tmain48: 4e-11) |
| consistent tangent vs FD | 4 digits (like tmain49) |
| zero-energy (hourglass) modes | none (full 2x2 in-plane integration) |
| Cook N=16, UM7 tip uy | >= ~20 (UM6: 8.53, C3D8I: 22.44, MITC4+: 23.41) |
| B2b elastic cylinder 32x8x4 | no longer ~5x stiff |
| uniaxial bar eps=6% (flow theory closed form) | RFx = 1.4545 (same as UM6) |
| B2b thick cylinder 64x16x8 plastic | within UM6 accuracy of S8 family (u_r ~ 6.35e-3) |
| UM6 regression cases | unchanged (UM6 code untouched) |

## 5. Risks and mitigations

- **Hourglassing**: none expected with full 2x2x2 in-plane integration and
  ANS evaluated at tying points (no reduced integration anywhere).
- **Newton convergence at the plastic front**: ANS touches only kinematics;
  verify iteration count on plastic B2b stays ~2-3 per increment (UM5
  behavior); if it degrades, drop the shear ANS first (keep membrane ANS).
- **Warped geometry**: local frame from averaged nodal directors (UM4
  precedent); test on the shallow-arc / cylinder decks.
- **Shear locking in bending**: ANS on transverse shear via MITC tying
  (same as UM4 `um4_Bs_ANS`); through-thickness resolution still required.

## 6. Milestones

1. **M1** — Python prototype: extend `verify_um6_locking.py` with ANS
   membrane B-matrix; Cook N=16 must reach >= ~20 before writing Fortran.
2. **M2** — Fortran UM7 wired end-to-end (dispatch + driver + sub);
   elastic Cook + B2b pass; patch tests + K-vs-FD unit tests.
3. **M3** — Plastic suite (tensplast, cylthick, bendpl) + full
   `test/um4/run.py` regression green.
4. **M4** — Docs (README UM7 section, UM4_CONVENTIONS section 13), PR #4
   updated, CI green.

## M1 result (2026-12-06) — GATE PASSED

`verify_um7_mitc4p.py` (Python port of `um4_Bm` MITC4+ assumed membrane,
mid-surface quad per hex, compatible transverse shear/thickness):
Cook N=16 tip uy = **22.5174** (gate >= 20.0; plain UM6 8.5327, C3D8I
22.44, MITC4+ 23.410, converged 23.9642). Within 0.4% of C3D8I.
Note: `um4_Bm`'s T-matrix already yields cartesian (global xy) strains
for a flat shell — no extra frame rotation. Simple edge-midpoint tying
variants (`verify_um7_ans.py`) only reach ~8-9: not sufficient.

## M2 result (2026-12-06) — UM7 WORKS IN CCX

Built ccx locally (micromamba toolchain: gfortran 16.2, conda-forge
lapack/arpack/spooles, CMake). UM7 wired as TYPE=UM7:
- Cook N=16: **tip uy = 22.5174** (gate >= 20; UM6 8.5327, C3D8I 22.44,
  MITC4+ 23.410) — identical to the M1 Python prototype.
- Uniaxial bar eps=6% (plastic): RFx = **1.45455** exact (flow theory
  intact under the ANS membrane).
- Full test/um4/run.py suite: all cases PASS, UM6 lock unchanged.
Build fix needed: um4w_mod module moved to top of um4w_sub.f (gfortran
cannot USE a module defined later in the same file); mastruct.c user-
element type lists extended with M7.

## NLGEOM status (verified 2026-12-06) — NOT supported, by design of the user-element interface

Test: `cook_um7_n16.inp` with `*STEP, NLGEOM` runs without error but gives
tip uy = 22.5174, **identical to the linear run** — NLGEOM is a no-op.

Code-level reason: in `src/mafillsm.f` user elements are called as
`call e_c3d_u(co, ...)` with the REFERENCE coordinates only (plus `vold`
displacements); native elements compute the current geometry `co+v`
internally in `e_c3d`, user elements do not get it. `e_c3d_um7` reads
only `co`, so the kinematics stay small-strain. (Same limitation as
UM4/UM5/UM6: "linear static only" in README.md.)

Path to enable NLGEOM on UM7 (future task, NOT in this PR): build the
element geometry from `co + vold` (updated Lagrangian) or use a
corotational frame inside the element — template: branch
`vibe/us45-nlgeom-corr` (PR #2, US45 corotational NLGEOM). Validation
would need a large-displacement case (e.g. Cook with larger load or an
inflated panel) where NLGEOM and linear results must differ.

## M3 result (2026-12-06)

Plastic suite run with locally built ccx: C1 uniaxial PASS (1.45455 exact),
C7 cycle converges, regression green. Limitations found and documented in
UM7_TEST_PLAN.md: plastic B2b on curved geometry stalls at ~22% load with
the ANS membrane (UM6 converges); solid bending-plastic strip not
applicable (same as UM6); membrane ANS currently mapped in global xy —
curved shells need the warped-path frame (v2).

## v2 warped status (2026-12-06, updated after bug fixes)

`um7_bmat_ans` switches on the mid-surface quad normal: flat
horizontal (|nrm_z|~1) uses the proven global mapping; warped/curved
uses the covariant local-frame path (frame e1=g1/|g1|, e2=nrm x e1 at
(xi,eta), Tm conversion from the duals at (xi,eta), full B rotated
global<->local) following the um4w convention.

Two real bugs were found and fixed while aligning the warped path with
the literature (both verified against native C3D8 and by rotation
invariance of Cook):
- `um7_bmat_ans` warped path: the 6x6 strain rotation T was wrong
  (normal block = identity, wrong shear couplings, uninitialized
  entries) and the back-rotation used T^T; the correct inverse of the
  engineering-strain rotation is T(Q^T), not T^T (shear components
  carry the factor 2, so T is not orthogonal in the standard metric).
  Fixed and unit-verified (T(Q) @ T(Q^T) = I, exact rotation of
  eps_l = T eps_g).
- `um6_bmat`: the Jacobian was assembled transposed
  (jac(i,j) = dN(a,i)*X(a,j) = dx_j/dxi_i), so the B assembly used a
  row of J^-1 instead of the column -> wrong B for any element with
  non-symmetric J (sheared/warped hexes; invisible on axis-aligned
  cubes). Fixed to jac(i,j) = X(a,i)*dN(a,j). After the fix UM6
  reproduces native C3D8 exactly (Cook 22.49, B2b 5.769e-04).

Verified with local ccx after the fixes:
- Cook N=16 UM7 = 22.5174 (flat path, unchanged); rotation invariance
  of the warped path: Cook rotated 30 deg about x gives 22.5174 exact.
- Elastic B2b 64x16x8: UM7 u_r = 5.771e-4 = UM6 = native C3D8 5.769e-4
  (S8 shell 5.962e-3, C3D20 4.680e-3). On this faceted mesh every
  element is planar, so the 2017 distortion correction (below) equals
  the compatible bilinear term and the ANS membrane does not unlock the
  thick-cylinder membrane response; UM7 == C3D8 there is expected.

Literature (see UM7_ANS_EAS_LITERATURE.md): the correct curved-shell
formulation is fully covariant in natural coordinates with the
strain transformation to the local shell Cartesian frame via the dual
basis at the evaluation point (Ko, Lee & Bathe 2016, Comput. Struct.
169, Eqs. 13-19; Dvorkin & Bathe 1984). The 2017 follow-up (Ko, Lee &
Bathe, "A new MITC4+ shell element", Comput. Struct. 182, 404-418)
fixes the membrane tying positions in 3D for distorted curved meshes -
likely the remaining gap on the cylinder. TODO v2: align the tying/
conversion exactly with the 2017 paper and re-run B2b.

## v2 alignment with literature (2026-12-06, exact equations verified)

From Ko, Lee & Bathe 2016 (Comput. Struct. 169, 57-68, PDF fetched from
MIT and checked):
- Eq. (15): triangle covariant strains transported to the quad natural
  frame via ẽ_ij = e_kl (g_i·g~^k)(g_j·g~^l)  -> matches `um4_tri_et`.
- Eq. (19): assumed membrane strain ẽ_ij(r,s) = 1/4 Σ ẽ^(t) − 1/2(ẽ^D−ẽ^C) r
  − 1/2(ẽ^B−ẽ^A) s, no rs term  -> matches the EAB construction.
- The whole formulation stays in the natural covariant frame; the
  constitutive law is applied via the local frame at each Gauss point;
  2x2x2 Gauss over the distorted shape. Our flat path (Cook 22.5174) and
  warped path follow this.

For the 8-node SOLID (UM7's actual type), the dedicated reference is:
- Ko & Bathe 2018, "A new 8-node element for analysis of
  three-dimensional solids" (3D-MITC8), Comput. Struct. 202, 85-104:
  assumed strain field from a truss idealization of the hex. This is the
  principled v2 target for UM7 warped/3D.
- Ko, Lee & Bathe 2017, "A new MITC4+ shell element", Comput. Struct.
  182, 404-418: improved 3D tying positions for distorted curved meshes.

Literature check (2017 paper, PDF from MIT, Eqs. 17-26): the five
tying points (A)-(E) and the Choi-Paik field Eq. (18)-(19) are
exactly what `um4_tri_et`/`EAB` implement. The 2017 novelty is the
assumed bilinear shear term ~e_m^bil_rs built from the distortion
vector xd with constants B1..B5 = (cr^2, cs^2, 2 cr cs, -cr, -cs)/d
(Eq. 21-26); by the patch-test condition Eq. (22) it equals the
compatible xd.ud term whenever the element is planar (xd.n = 0), so
for faceted curved meshes (B2b) 2017 = 2016 and the remaining B2b gap
is NOT the tying positions. Next literature target for genuinely warped
elements: the 2017 Eq. (21)-(26) distortion term, or the 3D-MITC8
assumed strain field (Ko & Bathe 2018) for the solid. TODO: implement
the 2017 distortion term in the warped path and re-run B2b + a warped
benchmark + full suite.
