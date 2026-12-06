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

## UM5: incremental (flow-theory) J2 plasticity (route B, implemented)

UM5 is the same MITC4+ shell as UM4 (same ansatz, same warped
covariant path, same mass matrix, same output mapping) with the
total-strain (Hencky) plasticity replaced by an incremental
flow-theory update: backward-Euler (closest-point) radial return
per (gp, layer) with piecewise-linear isotropic hardening, exact
consistent (algorithmic) tangent. UM4 is kept unchanged, so the
two theories can be compared side by side on identical decks.

### Usage

```
*USER ELEMENT, TYPE=UM5, ELEMENT=U1, NODES=4,
  INTEGRATIONPOINTS=20, MAXDOF=6      ** 20 = 4 gp x 5 Simpson layers
*SHELL SECTION, ELSET=..., MATERIAL=...
1.,                          ** thickness (same card as UM4)
*DEPVAR
4                            ** state per (gp, layer): (epl1, epl2, gam12pl, epleff)
```

Guards error out (exit 201) if `INTEGRATIONPOINTS < 20` or
`*DEPVAR < 4`, or with thermal loading.

### State layout (see UM4_CONVENTIONS.md)

State is stored in the native ccx arrays `xstate/xstateini`
(`xstate(nstate_, mi(1), ne)`), tuple `kk = (gp-1)*5 + layer`,
`gp` in the internal warped order `kgp = (ii-1)*2 + jj` over the
2x2 Gauss loop, Simpson layers 1..5 at t = -1,-0.5,0,+0.5,+1.
The stiffness path (`e_c3d_um4`) reads `xstateini` only; the
internal-force path (`resultsmech_um4`) reads `xstateini` and
writes the updated `xstate`; the output loop reads `xstate` with
the frd-order maps `kmap=(1,3,4,2)` (gp) and `lmap=(5,3,1)`
(thickness levels t=+1,0,-1 -> layers). ccx itself commits
`xstate -> xstateini` at the end of each increment
(`nonlingeo.c`), so no commit/rollback logic lives in the
element.

### Constitutive update (`um4pl_flow_eps`)

Trial stress from the stored plastic strain, then Newton on the
4 unknowns (sig(1:3), lam) of the backward-Euler system

```
R(1:3) = sig - sigtr + lam*Ce*m(sig)      (flow rule)
R(4)   = q(sig) - sy(epleff + lam)        (yield surface)
```

with the analytic Hessian of q and a line search (lam >= 0).
The consistent tangent is the exact BE one,

```
R    = (Ce^-1 + lam*dm/dsig)^-1
Ct   = R - (R m)(m R)/(m R m + H')
```

which reduces to the textbook `Ce - (Ce m)(m Ce)/(m Ce m + H')`
as lam -> 0. Two earlier attempts were wrong and are worth
recording: (a) a bisection on q(sig - lam*Ce*m) = sy(...) at
FIXED trial direction diverges for hoop-like trial states,
where the convex residual has no root along that direction (the
scan minimizer + direction iteration fix this); (b) the
textbook tangent above is only exact for a frozen direction;
with the true BE map it overpredicts d(sig)/d(eps) badly for
large lam (verified: element stiffness vs finite differences
of the internal forces, rel. err 30-100% before the R-fix,
5e-5 after).

A further ccx-level bug found this way: the total-strain
(elastoplastic) stiffness branch in `e_c3d_um4` did not check
the element type, so UM5 elements received the UM4
deformation-theory stiffness while the internal forces came
from the flow update - a textbook K/F mismatch that produced a
Newton two-cycle exactly at plastic onset (thick cylinder
diverged at t ~ 0.645 = sigma_theta = sigma_y). Fixed by
gating the branch on `lakonl(2:3).eq.'M4'`.

### Validation

| case | UM5 | reference | source |
|---|---|---|---|
| equibiaxial J2 hardening, eps=1.7544e-3 | sigma = 10.1754 | 10.1754 (hand calc) | unit test tmain44 |
| Cook membrane N=16 (elastic regime) | 23.410 | 23.430 | Ko/Lee/Bathe 2016, Table 1 (MITC4+) | `cook_um5_n16.inp` |
| straight cantilever tip deflection (elastic regime) | -15.500 | -15.503 | beam theory PL^3/(3EI), hand calc | `strip_straight_um5_n32.inp` |
| perfect plasticity, bending-like state | q capped at 10.00000 | sy = 10 | unit test tmain45 |
| consistent tangent vs d(sigma)/d(eps), 3 states | matches FD to 4-5 digits | FD | unit test tmain47 |
| warped element K vs FD of fint (cyl patch, plastic) | rel err 5e-5 | FD | unit test tmain46 |
| plastic cantilever limit load (beam-type hand calc) | plateau F = -2.760e-5 | Mp/L = -2.5e-5 | `strip_plast_um5_n32x4.inp` |
| plastic bending L/t=100: S8/UM5 mid-span uz | 1.036 | 1 (native S8, 3D J2) | `bendpl_um5_n32x4.inp` |
| thick pressurized cylinder (B2b acceptance) | u_r = 5.769e-3, sigma_theta = 15.65, axisymmetric to 0.00% | S8 5.962e-3 (ratio 0.968), C3D20 4.680e-3, analytic pR/t = 15.7 | `cylthick_press_um5.inp` |

UM4 keeps its documented behavior on the same decks
(`cylthick_press_um4` still diverges at the plastic onset of
the load-controlled curved membrane: the deformation theory
and its quasi-PSD tangent are the limiting factor there; UM5
converges cleanly with 2-3 Newton iterations per increment).
The UM5 cylinder converges through the full hardening curve
(p = 4, sigma_theta = 15.7 between sigma_y = 10 and 20) and
lands 3.2% below the native S8 shell (both plane-stress
layered; the 3D C3D20 reference, which redistributes through
the thickness, gives a further 21% less).

## UM6: continuum-shell user element (8-node hex, 3 dof, flow theory)

UM6 is the continuum-shell counterpart of UM5: an 8-node
trilinear hexahedron with 3 translational dofs per node (24
dofs), the same layered 3D J2 **flow-theory** update as UM5 but
in full 3D stress (radial return, exact per hardening segment)
with the exact consistent tangent
`Ct = Ce - lam*Ce*(dm/dsig)*Ce - (Ce m)(m^T Ce)/(m^T Ce m + H')`
(the plane-stress R-form of UM5 does not apply in 3D).
Quadrature: 2x2 in-plane Gauss x 5 Simpson layers (20 points,
`kk=(gp-1)*5+layer`); state `(epl11,epl22,epl33,gpl12,gpl23,
gpl13,epleff)` with `*DEPVAR 7`, the same
`xstateini`/`xstate` discipline as UM5 (section 11 of
UM4_CONVENTIONS.md; UM6 layout in section 12).

### Usage

```
*USER ELEMENT, TYPE=UM6, NODES=8, MAXDOF=3, INTEGRATIONPOINTS=20
*ELEMENT, TYPE=UM6, ELSET=EALL
1, n1, n2, n3, n4, n5, n6, n7, n8   (C3D8 order: 1-4 bottom face
                                     zeta=-1, 5-8 top, CCW from
                                     +zeta, positive detJ!)
*USER SECTION, ELSET=EALL, MATERIAL=EL, CONSTANTS=1
<h>                                  (unused by UM6)
*MATERIAL, NAME=EL
*ELASTIC / *DENSITY / *PLASTIC
*DEPVAR
7
```

### Validation

| case | UM6 | reference | source |
|---|---|---|---|
| uniaxial bar, eps=6% (flow theory, closed form) | RFx = 1.4545 | 1.4546 = sigma*A, sigma=14.5455 | `tensplast_um6.inp` |
| element K vs FD of fint (cyl patch, plastic, -O3) | 4e-11 | FD | unit test tmain48 |
| consistent tangent vs FD, 3 states | 4 digits | FD | unit test tmain49 (formulas verified symbolically with sympy) |
| K matrix vs independent Python integration (curved element) | 2e-7 rel | independent assembly | full-matrix dump check |
| thick pressurized cylinder (B2b), 64x16x8 | u_r = 6.35e-3 | S8 5.962e-3 (+6%), C3D20 4.680e-3, UM5 5.769e-3 | `cylthick_press_um6.inp` |
| Cook membrane N=16 | 8.53 (locks) | native C3D8 (incomp. modes) 22.44, MITC4+ 23.43 | `cook_um6_n16.inp` (regression lock) |

### Documented limitations (v1)

- **Membrane locking on curved geometry**: the plain trilinear
  displacement formulation locks on faceted meshes (no ANS, no
  incompatible modes). The elastic B2b cylinder is ~5x stiff at
  32x8x4; at 64x16x8 it converges into the S8/UM5 shell family.
  ccx's native C3D8 contains incompatible modes (Cook: 22.44 vs
  UM6 8.53) — an EAS/ANS extension is the natural next step.
- **Shear locking in bending**: as any linear hex; bending-dominated
  problems need adequate through-thickness resolution.
- **B-bar removed**: a mean-dilatation B-bar was implemented and
  verified element-exactly but degraded Newton convergence at the
  plastic front (B2b stalls at ~3/4 load with it, converges
  without it) and changed the elastic response by <0.5% at nu=0.3.
  v1 ships the plain displacement formulation.
- **Element stress output**: not implemented (`sti` not filled);
  displacements/reactions are complete. `extrapolateshell.f`
  skips UM6.
- **Solid tip-BC conditioning**: displacement-controlled bending
  tests need a tip MPC (rigid rotation); pushing the whole tip
  face makes the problem shear-dominated. The plastic strip case
  is therefore not in the suite (deck generator documents it).

## UM7: UM6 + MITC4+ assumed membrane (anti-locking)

`UM7` is the UM6 continuum-shell hex with the MITC4+ assumed membrane
strain (Ko/Lee/Bathe 2016, reusing `um4_center`/`um4_tri_et`/`um4_Bm` on
the mid-surface quad) in place of the compatible membrane rows of the
B-matrix. Purely kinematic change: layered 3D J2 flow theory, exact
tangent and `*DEPVAR 7` state of UM6 are unchanged.

Verified with a locally built ccx (micromamba toolchain, see
`BUILD_MICROMAMBA.md`): Cook N=16 tip uy = **22.5174** (UM6 locks at
8.5327; native C3D8I 22.44; MITC4+ 23.410; converged 23.9642), uniaxial
plastic bar RFx = 1.45455 (closed form), full `run.py` suite green.
Usage: `*USER ELEMENT, TYPE=UM7, NODES=8, MAXDOF=3, INTEGRATIONPOINTS=20`.

Known limit: **linear static only — NLGEOM is a no-op** (user elements
receive reference coordinates only; see
`UM7_IMPLEMENTATION_PLAN.md`, "NLGEOM status").
