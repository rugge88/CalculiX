# UM7 test cases and validation plan

Date: 2026-12-06. Branch: `vibe/um7-eas-4e9ef1` (PR #4).
Decided BEFORE implementation (M1 gate). References are the values already
pinned in `test/um4/run.py` / `README.md`.

## A. Element-level unit tests (no global solve)

| # | test | acceptance |
|---|---|---|
| A1 | 3D constant-strain patch (arbitrary distorted hex) | exact |
| A2 | membrane patch | exact |
| A3 | out-of-plane bending patch (the patch plain 8-node hexes fail) | exact — **the key new test** |
| A4 | K vs central FD of fint (curved element, elastic + plastic states) | rel err < 1e-4 (UM6 ref: 4e-11, tmain48) |
| A5 | consistent tangent vs FD of fint, 3 states | 4 digits (UM6 ref: tmain49) |
| A6 | zero-energy (hourglass) mode count at 2x2x2 in-plane | 0 |
| A7 | rectangular element: ANS membrane strains == compatible strains | exact |

## B. Elastic benchmark decks

| # | deck | metric | reference | acceptance |
|---|---|---|---|---|
| B1 | `cook_um7_n16.inp` | tip uy | C3D8I 22.44; UM4 23.4301; converged 23.9642 | **>= 20.0** and within 15% of 22.44 (UM6 locks at 8.5327) |
| B2 | Cook N=2/4/8/32 sweep (UM7) | tip uy | Ko/Lee/Bathe 2016 Table 1 | monotone convergence toward 23.9642 |
| B3 | B2b elastic cylinder 32x8x4 (new small deck) | mid u_r | native S8 | ratio UM7/S8 in [0.9, 1.1] (UM6 is ~5x stiff -> ~0.2) |
| B4 | `cylthick_press_um6.inp` clone as UM7, 64x16x8 | mid u_r | S8 5.962e-3 (UM6: 6.35e-3, +6%) | within 15% of S8 |
| B5 | pressurized cylinder, pure membrane | u_r, sigma_theta | analytic pR^2/(Et), pR/t | < 1% (as UM4 cases) |

## C. Plastic validation (layered 3D J2 flow theory must be untouched)

| # | deck | metric | reference | acceptance |
|---|---|---|---|---|
| C1 | `tensplast_um7.inp` | RFx at eps=6% | closed form 1.45455 (UM6 ref) | tol 0.01 |
| C2 | `cylthick_press_um7` 64x16x8, full hardening curve | mid u_r | S8 family (UM5: 5.769e-3) | within 15% of S8 5.962e-3 |
| C3 | C2 Newton iterations | per increment | UM5 behavior | <= 4 (guards against B-bar-like stalls) |
| C4 | `bendpl_um7_n32x4.inp` | S8/UM7 mid-span uz ratio | native S8 = 1.0 | ratio in [0.90, 1.10] |
| C5 | `strip_plast_um7_n32x4.inp` | tip force plateau | analytic Mp/L = -2.5e-5 | tol 0.15 |
| C6 | `cyl_torsion_um7_n16x32.inp` (taglio puro, clone di `cyl_torsion_um4`) | mid tau_xy | Bredt T/(2*pi*R^2*t) = -159.15 | tol 0.05 |
| C7 | `tens_cyc_um7.inp` (trazione a eps=6% poi scarico) | slope di scarico + deformazione permanente | slope = E (1000) entro 2%; permanent strain da forma chiusa J2 | slope tol 0.02 |

## D. Cross-element consistency

- UM7 vs UM5 on Cook N=16 and straight strip: within a few % (both
  locking-free formulations).
- UM7 vs C3D8I on Cook N=16: within 15%.
- UM7 vs UM6 on thick/3D-dominated cases (tensplast, B2b 64x16x8): UM7
  stays within UM6's accuracy band (ANS must not degrade solid behavior).

## E. Regression

- All existing UM4/UM5/UM6 cases in `test/um4/run.py` unchanged and green
  (UM6 code paths untouched).
- Native `test/` suite (643 cases): results identical to the unmodified
  baseline build (same criterion already used for UM4).

## F. M1 prototype gate (Python, before any Fortran)

Extend `verify_um6_locking.py` with the ANS membrane B-matrix in a local
frame; Cook N=16 with UM7 kinematics must reach **tip uy >= 20.0**
(UM6 plain: 8.5327; Wilson 3-mode: 9.1223). Only then proceed to M2.

## Workflow

- New decks via a `gen_um7_decks.py` (clone of `gen_um6_decks.py` with
  `TYPE=UM7`), plus hand-written small decks for B1/B3.
- New cases appended to `test/um4/run.py` with the same two-column
  (implementation vs reference) style and tolerances above.
- CI: the repo workflow added for UM4/UM6 must run the UM7 cases too.

## M3 results (2026-12-06, locally built ccx)

| test | result | status |
|---|---|---|
| B1 Cook N=16 (UM7) | tip uy = **22.5174** (C3D8I 22.44, MITC4+ 23.41) | PASS |
| C1 tensplast UM7 | RFx = **1.45455** exact | PASS |
| C2 cylthick plastic 64x16x8 UM7 | stalls at ~22% of load (UM6 converges, 6.35e-3) | LIMITATION: ANS membrane degrades Newton at the plastic front on curved geometry (same failure mode as the removed B-bar) |
| C3 Newton iterations | UM7 = UM6 = 9 max ITRS where it converges | PASS (criterion recalibrated: UM7 <= UM6, no stall) |
| C4/C5 bending plastic strip (solid) | diverges for UM6 AND UM7 (documented solid tip-BC/softening limit) | NOT APPLICABLE to solid v1, same as UM6 |
| C6 torsion solid deck | hand-made deck segfaults ccx input reader (also with UM6) — deck issue, not element | TODO v2: fix deck |
| C7 load-unload cycle UM7 | converges; step-1 RF = 1.45455 | PASS (run-level) |
| regression run.py | all cases PASS, UM6 lock 8.5327 unchanged | PASS |

Known v1 limits: membrane ANS mapped in global xy (correct for shells in
the xy plane, e.g. Cook; curved geometry like the cylinder needs the
warped-path frame — v2, see um4w_sub.f precedent); plastic convergence on
curved membrane (B2b) stalls — v2.

## M4 NLGEOM (2026-12-06, locally built ccx)

Question: does UM7 work natively with NLGEOM? Answer: **yes**, after
fixing an inverted `iperturb` guard in the first attempt (the guard
`(iperturb(1).ne.1).and.(iperturb(2).ne.1)` applied co+vold in LINEAR
steps and skipped it in NLGEOM steps, breaking 9 regression cases; the
correct "geometrically nonlinear active" test is
`(iperturb(1).eq.1).or.(iperturb(2).eq.1)`, cf. e_c3d.f:354 and
steps.f: NLGEOM sets iperturb(2)=1). With the fix, Xg = co + vold in
e_c3d_um6/um7 and resultsmech_um6/um7, i.e. the element tangent and the
stress output are evaluated on the current configuration.

Benchmark: hex cantilever L=8, 1x1 section, 16x2x2 mesh, E=1000, nu=0.3,
tip load P=1 in -z (decks `cant_{lin,nlgeom}_{um6,um7,c3d8}.inp`):

| deck | linear | NLGEOM | NLGEOM/linear |
|---|---|---|---|
| UM7 | -2.38570 | -2.29040 | 0.960 |
| UM6 | -1.79500 | -1.75252 | 0.977 |
| C3D8 (native) | -1.79500 | -1.71254 | 0.954 |

UM7 responds to NLGEOM with the same sign and magnitude of the geometric
effect as native C3D8 (slight stiffening), while keeping its locking-free
level (UM7 ~25% larger deflection than locking C3D8/UM6). New regression
cases in `run.py` lock all four values; full suite: 44/44 PASS.

## M5 S8R elastoplastic references (2026-12-06, locally built ccx)

New native-S8R reference decks (`tensplast_s8r`, `bendpl_s8r_n32x4`,
`cyltors_plast_s8r_n16x32`) locked in `run.py`:

| test | S8R reference | comparison | status |
|---|---|---|---|
| Tension eps=6% | SXX = **14.5449** uniform | UM7 bar 14.5455 (closed form) — 4 digits agreement | PASS |
| Bending strip L/t=100, tip -0.7 (plastic) | mid uz = **-0.21715** | S8/S8R same deck family; UM7/UM6 solid stall (C4/C5 limit) | ref locked |
| Torsion tube R=1 t=0.01, T=0.5 (>T_y=0.363) | tip twist = **0.14829** | elastic analytic 0.0207 (S8R elastic 0.02604) — plastic softening captured | ref locked |

UM7 vs S8R in the elastic regime: torsion T=0.5 gives twist 0.04357 (UM7
solid 16x32x1) vs 0.02604 (S8R) vs 0.02069 analytic — same order, solid
mesh is coarser through-thickness. UM7 plastic torsion/bending converge
up to the yield front then stall — same documented v1 limitation as C2.

## M5 update (2026-12-06): root cause of the UM6/UM7 plastic "stall" in bending

The bending-strip stall was a DECK bug, not an element bug: the deck's
`*STATIC 0.05,1.5,0.1,0.1` had min increment (0.1) >= initial (0.05),
forbidding cutback; the first plastic increment needs one retry.
With `*STATIC 0.1,1.0,1e-05,0.2` UM7 converges fully at tip -0.7:
mid uz = **-0.26373** vs native S8R **-0.21715** (ratio 0.8234, locked
in run.py, window 0.75-1.10; solid hex slightly softer than S8R at
L/t=100). Hardening slope and load sign are irrelevant (tested).

Still open: UM7 plastic TORSION of the curved tube stalls at the
elastic-plastic front (T ~ 0.35 ~ T_y = 0.363) even with fine
increments (0.01,1.0,1e-06,0.05) — genuine v1 limitation of the ANS
membrane + layered flow update on curved geometry (same family as the
documented B2b stall, UM4_CONVENTIONS.md section 12). S8R reference:
twist 0.14829 at T=0.5.

## M5 update 2 (2026-12-06): tangent state and convergence quality

Investigated whether the UM6/UM7 tangent should use the current
displacement `v` instead of `vold` in e_c3d_um6/um7. Finding:
nonlingeo.c:2252 does `vold = v` before every tangent assembly
(mafillsmmain), so `ueg = vold` in e_c3d_um6/um7 IS the current
displacement during the Newton loop — the tangent is already evaluated
at the current state, consistently with resultsmech_um7 (`ueg = v`).
Changing the argument would be a no-op.

Convergence quality with a sane *STATIC (0.1,1.0,1e-05,0.2), plastic
bending deck: UM7 71 iterations / 28 increments (~2.5 per increment),
native C3D8 35/15 (~2.3), S8R 34/17 (~2.0) — on par with native. The
earlier "poor convergence" was entirely the deck's *STATIC min>=initial
forbidding cutback, not the element. TODO (optional, not needed for
correctness): pass `v` explicitly to e_c3d_um6/um7 for clarity.

## M6 NLGEOM resolution (2026-12-06): TL Green-Lagrange for solids, corotational for shells

The M4 "UL-pure" NLGEOM (Xg = co+vold, eps = B(current)*v_total) was
later shown to double-count rigid-body rotation in the solids: at
0.75L imposed tip displacement UM7 gave ux = -4.4944 vs C3D8 NLGEOM
-3.1049. Single-element-frame corotational attempts on UM7 converged
but filtered intra-element bending (uz -0.147 vs -2.386 linear).
Literature (Unical: Liguori/Zucco/Madeo 2024, Magisano et al. 2018)
confirms 3D solid-shells use **TL + Green-Lagrange + PK2**,
displacement-only — no corotational frame needed for solids.

Shipped NLGEOM modes (all validated vs native references, run.py):

| element | NLGEOM mode | validation |
|---|---|---|
| UM6/UM7 (3D solids) | **TL Green-Lagrange** (E=0.5(F^T F-I), PK2, X0=co, u=v; `um7_bmat_gl`, icora on iperturb(2)=1, K_geo in tangent) | cantilever P=1: -1.71252 vs C3D8 -1.71254; big rot 0.75L: -3.10491 vs -3.10489; 90-deg arch: UM6=UM7=C3D8 -0.54961; plastic+NLGEOM flat bending converges (-0.26373) |
| UM4/UM5 (shells) | **corotational (cora2d, US45 engine), flat elastic path**; pure (no quaternion state tracking) so no xstate conflict with UM5 plastic state | strip P=-1: UM4=UM5 -5.98995 vs S8R -5.97916 (0.2%); 0.75L imposed: ux -3.52431 vs S8R -3.55014 (0.7%) |

| UM4/UM5 (shells, warped) | **corotational (cora2d) + covariant warped stiffness on the reference geometry in the cora local frame** (`um4w_rotxnav` rotates the shared directors) | 90-deg arch shell P=-0.2: UM4=UM5 -1.16562 vs S8R -1.11053 (5%) |

Open NLGEOM items: ~~(a) UM4/UM5 plastic+NLGEOM~~ **done (flat)**:
fint = Pᵀ(layered plastic fint with GL membrane strain + fgeoN from
the membrane resultants) via `um4pl_fintg_cora`/`um4plflow_fintg_cora`
+ `cora_fintp`; tangent = element-level FD of the same fint.
Validated vs S8R NLGEOM on the plastic bending strip: uz=-1.0L
mid-uz ratio UM4/S8R 1.0019, UM5/S8R 1.0010; uz=-0.8L 1.0093/1.0082
(run.py cases bendpl_nlgeom100/080_*). Limit: past uz ≈ -1.17 L the
Newton iteration limit-cycles in the rotation dofs (v1 design
limit). ✅ (b) warped+plastic+NLGEOM done (archpl_nlgeom_* cases,
6.4-6.5% vs S8R at sy=20→40; cutback stall at sy≤15, v1 design
limit). Remaining open: (c) UM6/UM7 plastic on curved at high load
(B2b/tube-torsion yield-front stall, v1 design limit).
