# UM4 (MITC4+) shell element — literature-reproduction test

This directory contains a self-contained benchmark suite for the `UM4`
user shell element (MITC4+ formulation, Ko/Lee/Bathe 2016; `UM4C` is the
control variant with displacement-based membrane, i.e. MITC4 membrane
behavior). Run it with a built CalculiX binary:

```sh
CCX=/path/to/CalculiX python3 run.py
```

The script runs the decks in `decks/`, extracts the metrics, prints a
two-column report (this implementation vs literature/reference) and
exits non-zero if a check fails.

## Two-column summary

| case | UM4 (this impl.) | reference | source |
|---|---|---|---|
| Cook N=2/4/8/16/32, tip uy | 11.437 / 18.101 / 22.006 / 23.410 / 23.812 | 11.729 / 18.266 / 22.075 / 23.430 / 23.818 | [Ko, Lee & Bathe 2016, Table 1](https://web.mit.edu/kjb/www/Principal_Publications/The_MITC4_plus_shell_element_and_its_performance.pdf) (MITC4+ row) |
| Clamped square plate, t/L=0.01, N=8 | 1.5802e-3 | 1.575e-3 (analytic) | Kirchhoff solution |
| Straight cantilever strip N=32 | -15.500 | -15.503 | beam theory PL³/3EI |
| Curved (quarter-circle) strip N=32 | -2.123 | -2.387 | ASDShellQ4 (OpenSees), N=64 converged |
| Cantilever strip in torsion N=32x4, tip twist | 0.6015 | 0.640 | St. Venant ML/(GJ), b x t section (end effects ~6%) |
| Thin-walled tube in torsion (closed cylinder) N=16x32, tip twist | 0.3214 | 0.3183 | Bredt TL/(GJ), J = 2*pi*R^3*t |
| Clamped cylinder t=0.01, N=16, max radial u | 0.0134 | 0.010–0.013 | cross-element window (UM4/UM4C/US45/S8) |
| Clamped cylinder t=0.001, N=16, max radial u | 0.326 (bounded) | 0.33 / 0.91 | see "documented phenomenon" below |
| Cantilever strip N=32x2, mode 1 frequency | 0.32155 | 0.3210 | beam theory (1.875)^2*sqrt(EI/(rho*A*L^4)) |
| Shallow-arc strip N=32x2 (warped), mode 1 frequency | 0.32105 | 0.3210 | beam theory (1.875)^2*sqrt(EI/(rho*A*L^4)) |
| Pressurized cyl N=16x32 mid radial u_r | 0.009952 | 0.01 | membrane analytic pR^2/(Et) |
| Pressurized cyl N=16x32 mid sigma_theta | 9.9516 | 10.0 | membrane analytic pR/t |
| Pressurized cyl N=16x32 mid eps_theta | 0.0099516 | 0.01 | membrane analytic pR/(Et) |
| Pressurized cyl N=16x32 mid eps_z | -0.0029855 | -0.003 | membrane analytic -nu*pR/(Et) |
| Cyl in torsion N=16x32 mid tau (STRESS sxy) | -160.17 | -159.15 | Bredt T/(2*pi*R^2*t) |
| Cyl in torsion N=16x32 mid gamma (TOSTRAIN exy) | -0.32035 | -0.31831 | Bredt tau/G |

## Stress and strain recovery (nodal output)

`*EL FILE S` / `*EL FILE E` now produce correct nodal stresses and
strains for both the flat and the warped (curved) UM4 path:

- `resultsmech_um4.f` computes the integration point strains with the
  SAME strain-displacement matrices as the element stiffness (MITC4+
  assumed membrane `um4_Bm` + ANS shear `um4_Bs_ANS` on the flat path;
  covariant kernel `um4w_sub.f` with averaged nodal directors,
  transformed to the local orthonormal frame at each Gauss point, on
  the warped path), so the recovered stresses are consistent with the
  stiffness actually used;
- `extrapolate_us45.f` / `extrapolateshell_us45.f` now perform a true
  bilinear 2x2-Gauss-point extrapolation to the corner nodes (with
  limitation to the Gauss point range) instead of the upstream stub,
  which stored zeros (this also fixes the US45 element).

Validation (two-column cases in `run.py`): open-ended pressurized
cylinder (pure membrane, analytic) checks displacement, stress AND
strain simultaneously - u_r = pR^2/(Et), sigma_theta = pR/t,
sigma_z = 0, eps_theta = pR/(Et), eps_z = -nu*eps_theta - and the
torsion cylinder checks tau and gamma against Bredt. The
pressurized-cylinder deck (with `*EL FILE S,E`) is also part of the
native `test/` regression suite with a checked-in `.frd.ref`.

## Mass matrix and modal analysis

`*FREQUENCY` steps work with UM4. The flat path uses the validated
consistent mass matrix of the flat shell (`us4_M`: rho*h translations,
rho*h^3/12 local rotations). The warped (covariant) path builds a
consistent covariant mass matrix (`um4w_mass` in `src/um4w_sub.f`):

M = rho * int_A [ h*|u_m|^2 + (h^3/12)*|u_b|^2 ] dA,  u_b,i = w_i x Vn_i

where Vn_i is the averaged nodal director. The translation-rotation
coupling integrates to zero over the thickness (int of zeta d zeta = 0),
and the rotational block reduces to (rho*h^3/12)*N_i*N_j*C_i^T C_j with
C_i = -skew(Vn_i). Two validations are in `run.py`:

- flat cantilever strip, mode 1: 0.32155 rad/s vs beam theory 0.3210 (0.15%);
- shallow-arc cantilever strip (warped path, `um4w_mass`), mode 1:
  0.32105 rad/s vs the same beam theory (0.015%).

A unit test comparing `um4w_mass` against the reference consistent mass
`us4_M` on a flat element matches to 2e-9 on all non-drilling dofs; the
drilling rotary inertia is exactly zero by construction (the covariant
kinematics w x Vn has no thickness-scaled drilling inertia), unlike the
lumped rho*h^3/12 the old warped draft assigned to every rotation.

## Documented phenomenon: thin-shell oscillations on the clamped cylinder

At small thickness (R/t >= 1000) the clamped-cylinder benchmark under
`p = p0 cos(2θ)` develops a short-wavelength oscillation superimposed on
the smooth solution, and pointwise displacement maxima become an
unreliable metric. This is **not an implementation defect of UM4**; it is
documented behavior for this class of problems:

1. **Boundary layers at the clamped edge.** Bathe, Iosilevich & Chapelle
   (2000) analyze exactly this benchmark and report: *"some numerical
   instabilities especially pronounced for the displacement-based
   elements can be observed at the clamped end. These instabilities are
   due to the presence of boundary layers"* and recommend graded meshes
   refined over the boundary-layer width `2·sqrt(t)·sqrt(pi)` and error
   measures in the strain-energy (s-) norm instead of pointwise
   displacements.
   Source: [An evaluation of the MITC shell elements](https://web.mit.edu/kjb/www/Principal_Publications/An_Evaluation_of_the_MITC_Shell_Elements.pdf),
   Computers & Structures 75 (2000) 1–30, Section 3.1.1 and concluding remarks.

2. **The drilling degree of freedom on thin curved shells.** UM4 (like
   all 6-dof-per-node shells) carries an artificial drilling stiffness,
   because the rotation about the shell normal has no physical stiffness
   in the shell formulation. On curved topologies the drill rotation is
   resisted only by the bending stiffness of adjacent elements, which
   vanishes as t³ when the shell becomes thin. Erhart & Borrvall (2013)
   document the resulting spurious modes and the sensitivity to the
   drilling stabilization parameter.
   Source: [Drilling rotation constraint for shell elements in implicit
   and explicit analyses](https://lsdyna.ansys.com/wp-content/uploads/2022/11/drilling-rotation-constraint-for-shell-elements-in-implicit-and-explicit-analyses.pdf),
   9th European LS-DYNA Conference, 2013.

3. **Independent cross-check.** The same oscillation, with almost
   identical field shape and amplitude, is produced by ASDShellQ4 — a
   mature, independent 4-node warped MITC4 shell element with
   Hughes–Brezzi drilling treatment — on the identical deck. Elements
   without a drilling dof (e.g. the S8 expansion in CalculiX) or with
   5-dof formulations (the MITC elements of the references) do not
   show it.
   Source: [ASDShellQ4 element documentation](https://opensees.github.io/OpenSeesDocumentation/user/manual/model/elements/ASDShellQ4.html),
   OpenSees documentation.

The `t=0.001` cylinder case in `run.py` is therefore a *stability smoke
check* (the maximum radial displacement must remain within a bounded
window) rather than an accuracy check. The MITC4+ paper itself measures
convergence on these problems with the s-norm against fine-mesh MITC9
references and uses meshes graded in the boundary layer, which is the
recommended way to assess accuracy for thin shells.
Reference formulation: [The MITC4+ shell element and its performance](https://web.mit.edu/kjb/www/Principal_Publications/The_MITC4_plus_shell_element_and_its_performance.pdf),
Computers & Structures 169 (2016) 57–68.

## Cross-element check: UM4 vs native S8 with plasticity

UM4 (total-strain J2, layered plane stress) is cross-checked
against the native CalculiX **S8** element, which ccx expands to a
20-node brick and treats with full 3D incremental J2 plasticity -
the most independent reference available in this code base
(there is no other MITC4+ elastoplastic open-source implementation
to compare against). Material: E = 1000, nu = 0.3, sigma_y = 10
with linear hardening H = 100 (sigma_y = 20 at eps_pl = 0.1).

**Case A - uniaxial tension strip (mechanically equivalent).**
Tip displacement control to eps = 0.12, N = b*t*sigma(eps):

| model | N |
|---|---|
| analytic (hardening curve) | 0.020000 |
| S8 (32x4) | 0.020000 (exact) |
| UM4 (single column) | 0.020000 (exact) |

UM4 with 2+ element columns does not converge for this
membrane-dominated plastic problem (see limitations below).

**Case B - thin cantilever in plastic bending (equivalent), tip
delta = -1.5 (deep plastic), L/t = 100.** Metric: mid-span uz
(tip is prescribed, so the interior deflection carries the
information):

| model | mid-span uz |
|---|---|
| UM4 | -0.5068 |
| S8 | -0.5231 |

ratio S8/UM4 = **1.032** (regression-checked in `run.py`).

**Case B2 - thicker walls (expected NOT to coincide).** Same
cantilever with t = 0.1 and proportionally larger tip motion,
driving the shell toward its validity limit:

| L/t | UM4 | S8 | S8/UM4 |
|---|---|---|---|
| 10 | -0.05110 | -0.05295 | 1.036 |
| 5 | -0.03802 | -0.03742 | 0.984 |
| 2 | diverges (out of shell validity) | -0.0183 | n/a |

For moderately thick walls (L/t >= 5) the two formulations still
agree within ~2-4%. At L/t = 2 the shell assumptions break down:
the UM4 layered shell no longer converges while the 3D-expanded
S8 completes - the results genuinely do not coincide there. The
same happens for the tension case above and for shallow-arch
membrane plasticity: the total-strain plane-stress formulation
loses ellipticity in non-proportional/membrane-dominated plastic
states where 3D flow plasticity remains stable. Use hardening and
small increments there, or a 3D element.

**Case B2b - pressurized thick cylinder (elasto-plastic).**
Closed cylinder R = 0.08, t = 0.02 (R/t = 4), E = 1000,
nu = 0.3, J2 with hardening (sigma_y = 10 -> 20 at eps_pl = 0.1),
internal pressure p = 4 (sigma_theta = p*R/t = 15.7, i.e. plastic
membrane). Symmetry boundary conditions (u_y = 0 on the
theta = 0/180 generator lines, u_x = 0 on the theta = 90/270
lines, u_z on four nodes of the z = 0 ring - do NOT pin a single
node: a one-node in-plane pin creates a local plastic hinge and
diverges also with stock S8). Coherent nodal radial loads
(corner weights = facet area / 4). Decks:
`cylthick_press_{um4,s8,c3d20}.inp`.

| model | mid-length u_r | note |
|---|---|---|
| S8 (stock ccx) | 5.962e-03 | axisymmetric to 0.0% spread |
| C3D20 (stock ccx, 2 elems/radial) | 4.680e-03 | reference |
| thin-membrane theory | ~6.1e-03 | overpredicts (R/t = 4) |

S8/C3D20 = **1.27**: for R/t = 4 the shell overpredicts the
radial expansion by ~27% (missing radial stress in the yield
function + plane stress). At p = 5 (sigma_theta = 20 = end of
the hardening curve) both shell formulations hit the membrane
limit point, while the 3D model redistributes through the
thickness and converges.

UM4 on this deck diverges at the onset of plastic flow (t ~ 0.5,
same limitation as the L/t = 2 cantilever: layered total-strain
plane-stress shell in a load-controlled curved membrane-plastic
state). Element-level Newton with the exact deformation-theory
continuum tangent converges (verified in a standalone driver up
to the full load), so the limitation is the known loss of
ellipticity of total-strain (Hencky/deformation) plasticity in
non-proportional states - cf. Stoeren & Rice 1975; Simo & Hughes
1998, ch. 7 - not an implementation bug: results that converge
are correct to the reference values (see `run.py`).

**Would shear-deformable shells fix the thick-wall gap?** Only
partially. UM4 is already shear deformable (Mindlin/ANS transverse
shear), but its shear stays elastic and its stress state is
plane stress (sigma_zz = 0, sigma_r effects absent). For
moderately thick walls the dominant error sources are (a) the
missing transverse-shear plasticity and (b) the plane-stress
yield condition; adding shear plasticity + a sigma_33 term would
close most of the gap for L/t ~ 5-10. For genuinely thick walls
(L/t < ~3, or R/t < ~5 under pressure where the radial stress
participates in yielding) no shell formulation of this type is
adequate: use 3D solids (as S8-expansion effectively does).

**Hardening.** All cross-check cases use the piecewise-linear
`*PLASTIC` hardening curve; the return mapping follows it exactly
(unit test: linear hardening sigma(eps) reproduced to 14 digits;
perfect plasticity and pure shear also exact).

## Images (displacement and von Mises stress at convergence)

Regenerate with `CCX=/path/to/CalculiX python3 make_images.py` (writes to `img/`):

| case | image |
|---|---|
| Cook's membrane problem, N=32 (converged: tip uy = 23.81 vs paper 23.82) | ![Cook](img/cook_um4_n32.png) |
| Clamped square plate, N=48 (max w = 1.5847e-3 vs Kirchhoff 1.575e-3) | ![Plate](img/plate_um4_n48.png) |
| Curved cantilever strip, N=32 (tip uy = -2.12 vs ASDShellQ4 -2.39) | ![Strip](img/strip_curved_um4_n32.png) |
| Clamped cylinder t=0.01, N=32 (max radial u in cross-element window) | ![Cylinder](img/cyl_clamped_um4_n32_t001.png) |
| Cantilever strip in torsion N=32x4 (twist = 0.602 rad vs St. Venant 0.640) | ![Torsion strip](img/torsion_um4_n32x4.png) |
| Thin-walled tube in torsion N=16x32 (twist = 0.321 rad vs Bredt 0.318) | ![Tube torsion](img/cyl_torsion_um4_n16x32.png) |

## Native regression-suite integration

The same decks (except the deliberately oscillatory thin-cylinder case
`cyl_clamped_um4_n16_t0001.inp`, which stays a bounded smoke check in
`run.py` only) are also integrated with the repository's native test
convention: they live directly in `test/` with machine-generated
`<name>.frd.ref` / empty `<name>.dat.ref` reference files, so the native
`test/compare` script (numeric diff via `datcheck.pl`/`frdcheck.pl`,
relative tolerance 1e-3 of the block maximum) covers the UM4 element
like any other CalculiX test case.

## Element usage

```
*USER ELEMENT, TYPE=UM4, NODES=4, MAXDOF=6, INTEGRATIONPOINTS=12
*ELEMENT, TYPE=UM4, ELSET=EALL
...
*USER SECTION, ELSET=EALL, MATERIAL=EL, CONSTANTS=1
<thickness>
```

`UM4` = MITC4+ assumed membrane strain (recommended);
`UM4C` = displacement-based membrane (MITC4 control variant).
See `BUILD_MICROMAMBA.md` in the repository root for build instructions.

## Material nonlinearity: J2 elastoplasticity (total-strain, layered)

If the material of a `UM4` element has a `*PLASTIC` card, the element
switches to an elastoplastic layered path:

- **Formulation**: total-strain (Hencky/deformation-theory) J2
  plane-stress radial return on the total strain at each layer.
  The internal-force path (`resultsmech_um4`) already receives the
  CalculiX integration-point state arrays (`xstate`/`xstateini`, see
  `src/resultsmech_um4.f`), but the stiffness path
  (`e_c3d_um4`) currently does not, so the shipped formulation is
  total-strain (no internal variables). For monotonic proportional
  loading the total-strain theory coincides with the incremental J2
  theory; **unloading and cyclic loading are not represented** (the
  response follows the secant/total-theory curve). See the
  flow-theory roadmap below - the plumbing needed for incremental
  plasticity is smaller than previously assumed.
- **Through-thickness integration**: 5-point Simpson (t = -1, -0.5,
  0, +0.5, +1) for the membrane+bending part; transverse shear and the
  drilling penalty stay elastic.
- **Hardening**: the piecewise-linear `*PLASTIC` curve (CalculiX
  stores it as sigma, eps_pl pairs), first temperature level only;
  thermal loading combined with `*PLASTIC` is rejected with an error.
- **Consistent tangent**: the returned stress provides the consistent
  elastoplastic tangent, so Newton convergence is quadratic while the
  layer set is fixed.
- **Internal forces**: the nodal force vector is the true layered
  integral of B^T sigma (not K_t * u), which is what makes the
  plastic-hinge reaction plateau exact.

Validation (`run.py`, two-column):

| case | UM4 | reference |
|---|---|---|
| Plastic cantilever strip N=32x4, tip pushed to delta = -1.5 | tip force -2.59e-05 | plastic limit load Mp/L = sigma_y*b*t^2/(4L) = 2.5e-05 (perfect plasticity, sigma_y = 10) |

The ~4% overshoot is the discretized (5-layer Simpson) plastic
section moment. The elastic limit is reproduced exactly: with
`*PLASTIC, 1e10` the reactions are bit-identical to the linear
elastic driver, and the layered elastic stiffness equals the
analytic one to < 1e-12 (unit test).

### Warped elements

For warped (covariant-path) elements the internal force vector is
the layered `um4pl_fintg_warped` integral (consistent with the
layered tangent `um4pl_Kw`, verified by a finite-difference unit
test). Validated against the pressurized-cylinder analytic solution
run through the plastic path (`cyl_press_elpl_um4_n16x32.inp`:
u_r, sigma_theta, eps_theta within 0.5%). Note that the layered
formulation couples membrane and bending through the thickness,
so on strongly membrane-coupled problems (e.g. a shallow arch
driven into the membrane-plastic regime with perfect plasticity)
it differs from the thin-shell-decoupled elastic covariant path
and may hit physical limit/snap-back points; use hardening there.

Native-suite decks: `strip_plast_um4_n32x4` (flat, plastic hinge)
and `arc_elpl_um4_n32x4` (warped, plastic path, elastic regime)
with generated `.frd.ref`/`.dat.ref`.

Implementation conventions (dof layouts, `plicon` curve order,
`xstiff` flow, GP numbering, drilling regularization) are
documented in `UM4_CONVENTIONS.md` at the repository root.

## Roadmap: incremental (flow-theory) plasticity for UM4

The documented divergences (cantilever L/t = 2, pressurized thick
cylinder B2b under load control) all stem from the deformation
(Hencky) theory losing ellipticity in non-proportional plastic
states, where the incremental (flow) theory used by Abaqus/ADINA
and by CalculiX's own solid elements remains stable. Unlike
stated in earlier revisions of this document, flow theory IS
feasible within this fork - including for the user element.
Every plumbing point verified in the source:

- CalculiX allocates per-integration-point state for every
  element: `xstate(nstate_,mi(1),ne)`; `nstate_` is driven by the
  `*DEPVAR` card on the material (`src/allocation.f`).
- `*USER ELEMENT, ..., INTEGRATIONPOINTS=n` feeds the state
dimension: `src/allocation.f:1134` does
`mi(1)=max(mi(1),iuel(2,id))` (12 in our decks).
- The UM4 internal-force/stress path already receives
  `xstateini` (start-of-increment) and `xstate` (current)
  (`src/resultsmech_um4.f:78`) - so the flow-theory stress
  update fits the EXISTING results path.
- The ONLY gap is the stiffness path: in `src/mafillsm.f` the
  user-element branch (`call e_c3d_u`, line ~278) does not pass
  `nstate_,xstateini,xstate` - which are already in scope there
  (the native `call e_c3d` seven lines above passes them). The
  twin call for dynamics is `src/mafilldmss.f:298`.

Two routes, in increasing order of cleanliness:

1. **Self-managed history (no dispatch change).** Keep
   `eps_pl` per (element, gp, layer) in a private Fortran module
   (pattern: `um4w_mod` in `src/um4w_sub.f`). `e_c3d_um4` already
   receives `istep`, `iinc`, `dtime`, `reltime`, `vold`: detect a
   new increment by the `(istep,iinc)` pair, snapshot the state,
   iterate on it, commit when the increment counter advances,
   restore the snapshot on a cutback (same `iinc`, changed
   `dtime`). Cost: ~1-2 days plus validation. Risk: commit/rollback
   logic must be exact (restart files would also need the module
   state serialized).

2. **Plumb `xstate` through the dispatch (recommended).** In
   `src/mafillsm.f` add `nstate_,xstateini,xstate` to the
   `e_c3d_u` argument list (mirror of the native `e_c3d` call
   above it) and the same in `src/mafilldmss.f`; extend
   `e_c3d_u.f` and `e_c3d_um4.f` signatures accordingly. Then
   implement the standard CalculiX flow: in the stress update
   (already receiving `xstateini`/`xstate`) do the elastic
   predictor from the start-of-increment state, radial return
   per layer with the isotropic hardening slope, and write the
   updated `xstate`; the stiffness path reads the same state
   for the consistent (algorithmic) tangent - positive definite
   for hardening, removing the quasi-Newton workarounds. Storage
   per element: 12 IP slots (from `*USER ELEMENT`) x `nstate_`
   (from `*DEPVAR`, e.g. 4 -> 48 slots, enough for 4 gp x 5
   layers x scalars). Cost: about a week including unit tests
   and reference regeneration.

Acceptance tests for the switch: the whole `run.py` suite must
stay green (converged results are unchanged by construction, only
the iteration paths change, so `.frd.ref` of the elpl decks must
be regenerated); and the two currently diverging cases -
`bendpl` at L/t = 2 and `cylthick_press_um4` (B2b) - must converge
to the S8/C3D20 references. Unloading/cyclic response would then
be physically represented for the first time.
