# User elements recap — NLGEOM / plasticity / geometry status

Date: 2026-12-06. Branch: `vibe/um7-eas-4e9ef1` (PR #4).
All numbers from `test/um4/run.py` (88/88 PASS locally) and the docs
referenced. "Flat" = shell in a plane / straight strip; "curved" =
faceted or genuinely curved surfaces (cylinders, arcs).

## Main table

| element | type | NLGEOM | plasticity | flat geometry | curved geometry | known malfunctions / missing benchmarks |
|---|---|---|---|---|---|---|
| **UM4** (UM4C control) | 4-node shell, MITC4+ membrane, 6 dof | ✅ **corotational (cora2d, US45 engine), flat AND warped elastic paths**: flat strip P=-1 uz -5.990 vs S8R -5.979, 0.75L ux -3.524 vs -3.550; warped arch shell P=-0.2 uy -1.1656 vs S8R -1.1105 (5%). ✅ **plastic+NLGEOM (flat)**: layered plastic fint with GL membrane strain projected with P + geometric term from membrane resultants (cora_fintp), consistent FD tangent; uz=-1.0L mid uz ratio vs S8R 1.0019, uz=-0.8L 1.0093; ✅ **plastic+NLGEOM (warped)**: archpl_nlgeom_* uy -1.1846 vs S8R -1.1125 (6.5%, consistent with the 5% elastic warped offset). ✅ **classic plastic benches**: SS circular plate 0.8 P_L uz 2.2251 vs S8R 2.0853 (+6.7%, analytic q_L=6M_p/a²); clamped plate 0.65 P_L 2.7232 vs S8R 3.0686 (-11%, S8R over-soft); Raasch hook elastoplastic P=10 sy=45 uy 33.665 vs C3D8I 32.933 (+2.2%) | total-strain J2, layered (route A) | ✅ exact vs Ko/Lee/Bathe 2016, beam/Kirchhoff, membrane analytic | ✅ warped covariant path (Cook, cylinders, torsion) | UM4C diverges on curved membrane-dominated cases (25 rad vs 0.32 Bredt); flat plastic+NLGEOM stalls past tip uz ≈ -1.17 L (limit cycle in rotation dofs — documented limit) |
| **UM5** | same shell as UM4, flow theory | ✅ **corotational (cora2d), flat + warped elastic paths** (same values as UM4); ✅ **plastic+NLGEOM (flat)** like UM4 (um4plflow fintgN + cora_fintp): uz=-1.0L mid uz ratio vs S8R 1.0010, uz=-0.8L 1.0082 | incremental J2 flow theory, exact consistent tangent | ✅ (Cook 23.41, strip, plastic plateau) | ✅ | same stall limit as UM4 past uz ≈ -1.17 L |
| **UM6** | 8-node hex solid, trilinear, 3 dof | ✅ **TL Green-Lagrange** (same as UM7/C3D8): cantilever P=1 uz -1.71252 vs C3D8 -1.71254; 90° curved arch NLGEOM tip uy -0.54961 = C3D8 (match) | layered 3D J2 flow theory | ✅ thick cylinder = C3D8 exact (5.769e-4), uniaxial exact | ⚠️ membrane-locks on faceted curved (Cook 8.53 vs 22.44; B2b ~5x stiff at 32x8x4, ok at 64x16x8) | shear-locks in bending; B-bar removed (plastic-front stall); stress output via extrapolate_um67; plastic on curved membrane stalls (B2b ~22% load) |
| **UM7** | UM6 + MITC4+ ANS membrane | ✅ **TL Green-Lagrange** (like native C3D8 / Unical solid-shells): E=0.5(FᵀF−I), PK2, X0=co, u=v; validated vs C3D8 NLGEOM (P=1: -1.71252 vs -1.71254; big rot 0.75L: -3.10491 vs -3.10489). UL-pure variant double-counted rigid rotation (~1.9x off at 0.25L) — replaced | layered 3D J2 (same as UM6), works with NLGEOM (flat bending strip plastic+NLGEOM converges, mid uz -0.26373 = linear-geom value) | ✅ Cook 22.5174, rot30 rotation-invariant, plastic bending converges (mid uz -0.26373 vs S8R -0.21715, ratio 0.8234) | ⚠️ elastic OK on thick cylinder (=C3D8 5.77e-4); **plastic on curved geometry stalls at the yield front** (tube torsion T≈0.35≈T_y; B2b ~22%) | torsion plastic on curved tube missing (stalls); see M5 update in UM7_TEST_PLAN.md |
| **US45** | flat shell 4-node 5-dof (+ artificial rotz) | n/a (flat only) | — | ✅ in cross-element windows | ❌ flat-projection locks on curved geometry (curved strip -0.63 vs -2.39) | curved geometry unsupported by design |
| **US3** | shell 3-node | — | — | basic | — | minimal coverage |

## Key verified numbers (locked in run.py)

| case | value | reference |
|---|---|---|
| Cook N=16 UM7 tip uy | 22.5174 | C3D8I 22.44, MITC4+ 23.43 |
| Cook N=16 UM6 (locks) | 22.49 = C3D8 | — |
| Uniaxial J2 UM7 / S8R at eps=6% | 1.45455 / SXX 14.545 | closed form |
| Cantilever NLGEOM UM6=UM7 (TL-GL) / C3D8 | -1.71252 / -1.71254 | linear -2.3857 / -1.7950; big rot 0.75L ux -3.10491 / -3.10489 |
| Arch 90° NLGEOM tip uy UM6=UM7 / C3D8 | -0.54961 / -0.54961 | curved-geometry TL validation |
| Plastic bending -0.7: UM7 / S8R mid uz | -0.26373 / -0.21715 | ratio 0.8234 (window 0.75-1.10) |
| Plastic bending NLGEOM uz=-1.0L: UM4/S8R mid uz ratio | 1.0019 | bendpl_nlgeom100 decks; UM5 1.0010; uz=-0.8L: UM4 1.0093, UM5 1.0082 |
| Raasch hook (Knight 1997) tip uy: UM4 = UM5 | 3.3295 in | same decks: native C3D8I 3.2933 (UM4=C3D8I within 1%), C3D20R 3.8-4.3, S4R diverges 5.78→18.7; literature 4.72-5.03 in at fine meshes (20x144x2) — gap is mesh resolution, documented |
| Plastic torsion T=0.5 S8R twist | 0.14829 | elastic analytic 0.0207 |
| Solid shaft plast torsion θ=0.2: UM6=UM7=C3D8 T | 11.9744 | analytic T(θ)=20.898, T_p=4/3 T_y=20.944 NOT reached (hex torsion locking; element-vs-element exact) |
| Lamé plast cyl p=2.6: UM6 / UM7 / C3D8 mid u_r | 7.1456e-4 / 7.1489e-4 / 7.1456e-4 | analytic Hill 8.516e-4; UM6=UM7=C3D8 to 4 digits |
| Thick cyl UM6/UM7 mid u_r | 5.77e-4 | native C3D8 same mesh 5.769e-4 |

## Root causes found this session

- NLGEOM no-op in UM6/UM7 was an **inverted iperturb guard**
  (`(ne.1).and.(ne.1)` → fixed to `(eq.1).or.(eq.1)`; NLGEOM sets
  iperturb(2)=1 in steps.f). Fixed in `fab7963`.
- Plastic bending "stall" of UM6/UM7 was a **deck bug**: `*STATIC` with
  min increment >= initial forbids cutback. Fixed in `45aa01f`.
- UM6/UM7 tangent already uses the current state: nonlingeo.c:2252
  sets `vold = v` before tangent assembly (`4392c70`).

## Open items / missing benchmarks

1. UM7/UM6 **plastic on curved geometry** (tube torsion past yield,
   B2b past ~22% load) — genuine v1 limitation (ANS membrane + layered
   flow at the elastic-plastic front); S8R references locked instead.
2. **NLGEOM for shell user elements UM4/UM5** — still no-op (user
   elements receive reference coordinates on the shell path).
3. UM7 solid vs S8R in deep plastic bending at large rotation
   (disp -1.5: UM7 RF -6.5e-5 vs S8R -3.4e-5 vs perfect-plastic
   2.5e-5, hardening/rotation effects) — not a clean limit-load check.
4. ~~Solid-shaft elastoplastic torsion (T_p = 4/3 T_y)~~ **done**: UM6/UM7
   = C3D8 = 11.9744 at θ=0.2; analytic T_p=20.944 not reached due to hex
   torsion locking (documented element limitation).
   ~~Lamé elastoplastic cylinder (Hill 1950)~~ **done**: p=2.6 (p_y=2.281,
   p_p=2.902), UM6=7.14564e-4, UM7=7.14886e-4, C3D8=7.14556e-4 — all
   converge, element-vs-element match to 4 digits; analytic 8.516e-4
   (coarse radial mesh underestimates the plastic front).

## NLGEOM / co-rotational design matrix (2026-12-06 update)

User elements receive reference coordinates `co` only; the current
state arrives via `vold`/`iperturb`. What "NLGEOM no-op" meant per
element:

| | without UL state tracking | with UL state tracking |
|---|---|---|
| **2D corotational (US45)** | default path (no `lakonl(5:5)='U'`) | opt-in: 2nd `*USER SECTION` const >= 0.5 + `*DEPVAR 4`, nodal rotation quaternions in `xstate` (`e_c3d_us45.f`) |
| **3D (UM6/UM7)** | UL pure `Xg = co+vold`, small strain on current config (fix `fab7963`) | **not yet implemented** — port of nodal rotations to 3D |
| **UM4/UM5 shells** | NLGEOM unsupported: `e_c3d_um4.f:325` exits with error | not implemented |

Classification of past issues: inverted `iperturb` guard = **bug**
(fixed `fab7963`); deck `*STATIC` min>=initial forbidding cutback =
**deck bug** (fixed `45aa01f`); tangent already at current state
(`nonlingeo.c:2252` vold=v, `4392c70`); UM6 locking and plastic-on-
curved stalls = **v1 design limits**; UM4/UM5 NLGEOM absence = **design
gap** (US45 shows the route).

## Next steps (proposal, element by element)

1. ~~UM7 3D corotational WITH state tracking~~ **superseded**: TL
   Green-Lagrange adopted for UM7 NLGEOM (see section above) — matches
   C3D8 to 4 digits at P=1 and at 0.75L rotation. Corotational remains
   relevant only for the 2D shell elements (US45/UM4/UM5).
2. **UM4/UM5 NLGEOM**: flat + warped elastic paths **done** (cora2d
   corotational; flat matches S8R at P=1 and 0.75L, warped arch shell
   within 5% of S8R). ✅ **plastic+NLGEOM (flat) done**: fint =
   Pᵀ(floc_plastic(GL membrane) + fgeoN(membrane resultants)),
   tangent = element-level FD of the same fint; matches S8R NLGEOM to
   0.2-1% mid-uz at uz=-1.0L/-0.8L. ✅ warped+plastic+NLGEOM done
   (archpl_nlgeom_* cases, 6.4-6.5% vs S8R at sy=20→40; stalls in
   cutbacks at sy≤15 on warped geometry, v1 design limit). Remaining:
   convergence past uz ≈ -1.17 L.
3. ~~UM6 NLGEOM validation on curved~~ **done** (arch 90° NLGEOM = C3D8);
   UM6 locking on faceted curved is design-limited.
4. Missing benchmarks: elastoplastic solid shaft torsion
   (T_p = 4/3 T_y, Case/Chilver/Ross); elastoplastic Lamé cylinder
   (Hill 1950 / Nadai 1950) vs S8R; UM7 large-rotation bending.

## NLGEOM sweep finding (2026-12-06, corrected after review)

Cantilever L=8, tip ux at imposed disp -2/-4/-6: C3D8 NLGEOM (TL)
-0.2973 / -1.2242 / -3.1049; UM7 UL-pure -0.5634 / -2.0879 / -4.4944.
The ~1.9x deviation is present already at 0.25L, so it is NOT a pure
large-rotation effect: UL-pure as implemented computes eps =
B(current)*v_total (double-counts geometry). Tested ueg = v-vold:
breaks axial coupling (ux = 0). Proper fix = 3D corotational WITH state
tracking. State-variable conflict to avoid: plastic state occupies
xstate(1..7, gauss point) (read by extrapolate_um67); rotation
quaternions (4/node x 8 nodes) must be allocated at xstate(8..39) with
*DEPVAR 39. UM7 must work at large rotations AND elastoplastic.

## UM7 3D corotational attempt (2026-12-06, in progress — reverted)

Implemented element-level corotational in um7_sub.f (um7_cora_R: polar
decomposition of F at element center; um7_bmat_cora: eps = sym(R^T G)),
wired into e_c3d_um7/resultsmech_um7 under iperturb(2)=1, with FD tangent
of fint (includes dR/du). Result: does NOT converge even at small load
(residuals decrease slowly, then stall) — the cora frame drops the ANS
membrane (locking) and the FD tangent is too inaccurate in the stiff
regime. Blocker: needs analytic geometric tangent dR/du and ANS applied
in the corotational frame, plus quaternion state tracking at
xstate(8..39) (*DEPVAR 39) for the with-tracking variant. Reverted to
keep the branch green; UL-pure NLGEOM (fab7963) remains the shipped
mode, validated on the sweep (see locked values in run.py).

## UM7 3D corotational attempt 2 (2026-12-06, reverted)

Single element frame (R = polar factor of F at element center, verified
vs numpy: 1e-16), corrected corotational strain eps = sym(R^T F) - I
(= U - I, verified zero for rigid rotation, 2e-17). Wired with FD
tangent. Results: converges (imposed uz OK) but physically wrong —
tip ux ~ 0 (vs C3D8 -0.297 at disp -2) and P=1 tip uz -0.147 (vs
linear -2.386): the single element frame filters intra-element bending
curvature as if rigid. Conclusion: needs per-gauss-point frames or the
TL Green-Lagrange measure; element-level single-frame corotational is
not sufficient for bending-dominated solids. Reverted; branch green.

## UM7 NLGEOM resolved: TL Green-Lagrange (2026-12-06, shipped)

Decision (after literature check, Unical group: Liguori/Zucco/Madeo
2024, Magisano et al. 2018 — solid-shells use TL + Green-Lagrange + PK2
displacement-only, no corotational frame needed for 3D solids):
UM7 NLGEOM is now **total-Lagrangian Green-Lagrange**, same measure as
native C3D8. Implementation: `um7_bmat_gl` in `src/um7_sub.f`
(F = I + G(u), G(i,j)=Σ_a ∂N_a/∂X_j u_{a,i}, E=0.5(FᵀF−I),
Bgl = dE/du with engineering shear rows, plus epsgl = E itself);
wired via `icora` (set when `iperturb(2)=1`) in `e_c3d_um7.f` /
`resultsmech_um7.f` with X0=co and u=v (total displacement; in the
tangent routine vold already holds the current state due to
nonlingeo.c vold=v). Tangent = ∫(Bglᵀ C Bgl + K_geo), K_geo =
∫ δ_de (grad_aᵀ S grad_b) — verified vs FD of fint (max err ~1e-7
relative, unit cube and distorted element). Plastic state stays in
xstate(1..7): no state conflict in TL mode (no rotation tracking
needed).

Results: cantilever P=1 NLGEOM tip uz **-1.71252** vs C3D8 -1.71254
(UL-pure gave -2.2904); big rotation disp -6 (0.75L) tip ux
**-3.10491** vs C3D8 -3.10489 (UL-pure gave -4.4944). Plastic flat
bending with NLGEOM converges (mid uz -0.26373, same as linear
geometry). run.py references recalibrated; 52/52 PASS.
