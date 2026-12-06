# Notes on the corotational extension for 2D shell elements (US45)

This document collects implementation notes, "surprising" CalculiX
conventions discovered while implementing the corotational
formulation, and the validation results. It is meant as a working
reference for anyone extending this work.

## 1. Conventions and pitfalls discovered in the CalculiX sources

These are things that were not obvious from the documentation and
cost debugging time. They are listed here so they are known in
advance next time.

1. **S8/S8R node ordering is corner-first, not interleaved.**
   An `S8R` element lists the 4 corner nodes first and the 4
   midside nodes last: `id, c1, c2, c3, c4, m12, m23, m34, m41`
   (see `test/shell6.inp`). This is *not* the Abaqus convention
   (corner, mid, corner, mid, ...). Using the interleaved order
   produces "nonpositive jacobian" errors in `e_c3d` because the
   expanded C3D20R becomes degenerate.

2. **Shell elements are not really shells.** S4/S4R/S8/S8R are
   expanded into 3D solids (C3D8I/C3D8R/C3D20R) during input
   (`gen3delem.f`). Their nodes have only 3 translational DOFs in
   the solved system; rotations are realized through knots (MPCs)
   and the expanded nodes. `*BOUNDARY n,1,6` on shell nodes works
   (rotations via knots), but concentrated moments (`*CLOAD` on
   DOF 4-6) on shell nodes are fragile; prefer force couples.

3. **User elements keep their 6 DOFs per node.** US45 (and US3, U1)
   are NOT expanded: their rotational DOFs are ordinary unknowns
   accumulated in `vold(4..6,node)` like translations. Note
   `vold(0:mi(2),*)`: index 0 is the temperature, DOFs start at 1.

4. **`*USER SECTION` requires `CONSTANTS=n`.** Without it the
   property data lines are skipped with only a warning ("Card
   image cannot be interpreted") and the element thickness in
   `prop()` stays undefined (segmentation fault at run time for
   US45, which reads `prop(ielprop+1)`).

5. **Latent array bugs in the US45 sources (fixed in this PR).**
   - `e_c3d_us45.f` declared `xl(3,20)` but filled it as
     `xl(node,coord)` with 4 nodes: writes went out of bounds and
     scrambled other entries. The array was never used afterwards,
     so the bug was harmless until something read it.
   - `resultsmech_us45.f` computed the membrane matrix as
     `Dm = Dm + Qin**gpthick(ii,2)*dett`: `**` on an array is an
     *element-wise power* in Fortran, not a multiplication (a
     typo for `*`). This silently corrupted the membrane
     stiffness used for stress output (and, before this PR, the
     internal force).
   - `us4_xu` filled the global displacement vector `ueg(19:24)`
     (node 4) with the data of node 3 (copy-paste).

6. **Internal forces of user elements do not go through
   `newton.f`.** The nonlinear residual `f_int = ∫ Bᵀσ dV` is
   computed in `results()`/`resultsmech.f`; for user elements the
   branch `resultsmech_u.f` → `resultsmech_us45.f` with
   `calcul_fn` is the hook. `newton.f` only knows the solid
   element shapes. A user element that wants geometric
   nonlinearity must therefore provide its own `f_int` there.

7. **The nonlinear driver calls elements with special flags.**
   `*STEP,NLGEOM` sets `iperturb(1)=1, iperturb(2)=1`. The first
   iteration of the first increment is run with `iperturb(1)=-1`
   ("elastic tangent", see `nonlingeo.c`) — element code must
   treat this as the linear path. Nonlinear materials activate
   NLGEOM automatically, so an element that cannot handle
   `iperturb>=1` exits with error 201 (this was the case for US45
   before this PR).

8. **Leading dimensions matter.** Element routines receive
   `s(60,60)` scratch matrices; passing such an array to a helper
   that declares `stiff(24,24)` silently scrambles the matrix
   (column-major storage). Always pass the leading dimension
   explicitly (see `cora_tangent(...,lds)`).

9. **Solver control:** the default iteration/cutback settings cut
   the increment quickly. The corotational US45 tangent converges
   at a nearly-linear rate (it is a consistent-but-simple
   semitangent), so the benchmark decks use
   `*CONTROLS,PARAMETERS=TIME INCREMENTATION` with generous
   iteration limits.

10. **User elements are excluded from** contact (no handling in
    `contactpairs.f`/`precontact.c`), cyclic symmetry
    (`mafillsmcs.f`), and buckling (explicit `exit(201)`).

11. **Torsion of an open thin-walled section cannot be loaded with
    nodal moments or end couples.** For a beam whose shell facets
    wrap around the beam axis (tubes, channels, arcs), rotation
    about the beam axis is a *drilling* DOF for every facet, where
    the shell formulation has almost no stiffness: a tip torque
    applied as nodal `Mx` diverges. A force couple at the two free
    ends of an open arc excites the extremely soft in-plane
    "tape-measure" (curvature-change) mode of the section instead
    of twisting it. What works: smooth self-equilibrated twisting
    couples, e.g. +-y force pairs on mirrored tip nodes with pair
    torque proportional to sin^2(theta) (zero at the free ends and
    at the crown) — a pure torque with zero resultant that does not
    excite section distortion.

12. **`*NODE PRINT` writes one block per increment.** A `.dat` file
    of an NLGEOM job contains the displacements at *every*
    converged increment; parsers that stop at the first block read
    the first increment (5% of the load), not the answer.

13. **Analytic beam properties of an open semicircular arc** (for
    the Vlasov benchmark): the shear center is at `y = 4R/pi`
    (outside the section, beyond the crown), *not* at the circle
    center; with the pole at the shear center and the sectorial
    origin chosen so that `int(omega t ds) = 0`, the warping
    constant is `Cw = 5.8403e-5` (R=0.5, t=0.05) and
    `J = t^3 pi R/3 = 6.5450e-5`. Using the circle center as the
    pole overestimates Cw by ~70x and gives a completely wrong
    (much too stiff) analytic prediction.
## 2. Corotational formulation implemented (`src/cora2d.f`)

The routines are element independent (usable by any flat shell /
plate element with 6 DOFs per node, e.g. also US3):

- `cora_axes(xd,nn,tm)`: current element frame from the deformed
  nodal coordinates (normal from the sum of edge cross products,
  e1 along the first edge orthogonalized against the normal).
- `cora_tmg(tm,nn,tmg)`: block-diagonal local←global rotation.
- `cora_psi(tm,tm0,psi)`: rotation vector of the relative frame
  rotation `tmᵀ tm0`, extracted robustly via quaternions (correct
  also near 180°); the angle is recovered with `atan2`
  (well-conditioned also for small rotations — an `acos`-based
  extraction carries ~1e-4 relative noise at small angles).
  The extraction itself lives in `cora_axial(r,om)`.
- `cora_expn(v,R)`, `cora_om(th,qm,om)`: Rodrigues exponential
  and the exact relative rotation
  `om = axial(exp(th^) qm^T)` with `qm = tmᵀ tm0` used for the
  local rotations (first order: `th - psi`). The nodal total
  rotation is interpreted through the exponential map, so the
  extraction is geometrically exact within the increment.
  The relative frame rotation enters as a *matrix* (`qm`), not
  through its rotation vector `psi`: the matrix chain
  `exp(th^) qm^T` is continuous across `|psi| = pi`, where any
  extraction of `psi` itself has a representation jump.
- `cora_jacob(om,sl,J)`, `cora_inv3(A,B)`: left/right Jacobians of
  SO(3) and a 3x3 inverse, used by the projector for the exact
  rotation blocks
  `d om/d theta = J_l(om)^-1 J_l(theta)` and, in the matrix
  form, `d om/d xd = -J_r(om)^-1 vee(dtm dtm0ᵀ dtm)` — the
  equivalent of the psi-chain
  `d om/d psi = -J_r(om)^-1 J_l(psi)` composed with
  `d psi/d xd = J_l(psi)^-1 vee(...)`, but free of the `psi`
  extraction (no branch at `|psi| = pi`).
- `cora_setup(...)`: frame + reference geometry in the reference
  frame `x_loc = tm0 (x0 - c0)` + corotational local displacement
  vector:
  - translations: `u_loc,i = tm (xd,i - cd) - tm0 (x0,i - c0)`
    (rigid translation and rotation exactly filtered),
  - rotations: `θ_loc,i = tm · om_i`, with
    `om_i = axial(exp(θ^_i) qm^T)` and `qm = tmᵀ tm0` the exact
    relative rotation of the node with respect to the frame
    (first order: `θ_i - ψ`; see `cora_om`).
- `cora_projan(...)`: the corotational projector
  `P = ∂u_loc/∂u` **analytically**. The frame Jacobians are the
  exact derivatives of the frame construction of `cora_axes`
  (`J_v` from the edge cross products, `J_n` of the normal,
  `J_w`/`J_e1`/`J_e2` of the first-edge direction). The frame
  rotation sensitivity enters through the *matrix* increment
  `dW = dtm dtm0ᵀ dtm`, projected onto the rotation increment
  by the inverse right Jacobian of the extracted relative
  rotation: the rotation blocks are
  `P_rot/xd = dt · om_i - tm · J_r(om_i)^-1 vee(dW)` and
  `P_rot/θ = tm · J_l(om_i)^-1 J_l(θ_i)` (block-diagonal).
  This is algebraically equivalent to the psi-chain
  `dpsi = J_l(psi)^-1 dw` composed with
  `d om/d psi = -J_r(om)^-1 J_l(psi)` (the derivation in
  `doc/us45_cora_projector_derivation.py` / `.pdf` uses the
  psi-chain; the code uses the matrix form because it carries
  no `psi` extraction and therefore no branch at `|psi| = pi`).
  (Warning: with this increment convention the correct map is
  the *left* Jacobian in the psi-chain, equivalently the
  *right* Jacobian on the matrix increment — not vice versa.)
- `cora_projuloc_fd(...)`: the same projector by central finite
  differences of the kinematic map. Kept only for validation
  (the FD projector carries ~2e-5 cancellation noise on the
  psi-sensitivity blocks); `cora_fint` uses `cora_projan`.
- `cora_fint(...)`: conservative internal force
  `f_int = Pᵀ (K_loc u_loc + f_geo(u_loc))` — the derivative of
  the local strain energy (small strain part + local
  Green-Lagrange membrane correction, see below) with respect
  to the global DOFs (element independent corotational
  approach, cf. Rankin & Brogan; Garcea, Madeo, Casciaro et
  al.). **Do not use** the naive `tmᵀ K_loc u_loc`: it is not
  conservative and makes Newton diverge for thin shells.
- `cora_fgeo(...)`: exact gradient of the local Green-Lagrange
  membrane correction energy
  `U_geo = 1/2 ∫ [(ε+½q) D (ε+½q) − ε D ε] dA`, with `ε` the
  linear membrane strain, `q` the quadratic form of the local
  translation gradients (von Karman terms, including the
  in-plane gradient products) and `D` the thickness integrated
  plane stress modulus. This is the **initial stress (geometric)
  stiffness in the residual**: softening under compression,
  hardening under tension, limit points and post-buckling. The
  analytic gradient keeps the formulation conservative and is
  cheap (one Gauss loop).
- `cora_tangent(...)`: consistent tangent by element level central
  differences of `cora_fint` (the local stiffness matrix is
  constant, the nonlinearity is all in the projector, the local
  displacements and the geometric term, which are cheap to
  evaluate). The FD automatically includes the geometric
  stiffness and its coupling with the corotational projector.
- `cora_kg(...)`: analytic initial stress matrix of the local
  Green-Lagrange membrane energy,
  `K_g = ∫ Gᵀ S(N) G dA`, with `G` the local translation
  gradient matrix and `S(N)` built from the membrane forces
  `N = (Nx, Ny, Nxy)` of the prestressed state, mapped to the
  global DOFs with the linear transformation `tmg` (NOT the
  corotational projector: linear buckling is a linearization
  about the small-strain reference state, and the left-hand
  stiffness matrix of the eigenproblem is the linear one).

Hook-up for US45:

- `e_c3d_us45.f` (tangent): NLGEOM branch computes the corotational
  consistent tangent; linear path unchanged. `*BUCKLE` steps fill
  the buckling matrix (see below); coriolis is still rejected.
- `resultsmech_us45.f` (residual/strains): NLGEOM branch uses the
  corotated frame and local displacements; `f_int` via `cora_fint`;
  linear path unchanged.

Linear buckling (`*BUCKLE`): with `buckling=1` the element
receives the buckling-load stresses in `stx` (written there by
`resultsmech_us45` during the linear static calculation which
`arpackbu` performs for the loads of the buckling step). The
element takes the element mean of the 12 stored values,
thickness integrates it (`N = h σ`) and assembles
`sm = − tmgᵀ K_g tmg` (CalculiX convention: the buckling matrix
is the *negative* of the classical stress stiffness). In the
buckling pass `s` must NOT be filled: `mafillsmmain` *adds* the
matrices of the buckling pass to the ones of the preceding
(buckling=0) pass, so a non-zero `s` would double the stiffness
matrix and double all buckling factors. Note that `vold` is zero
in the buckling pass — the prestress geometry is not available.

Known limitations: the solver accumulates the nodal
rotations additively per increment (see the rotation update
note below: within the element the extraction is now exact,
the additive accumulation of vold remains), no material
nonlinearity, no coriolis, no contact for user elements.
Snap-through points can be represented in the residual (limit
points exist in the equilibrium path) but load-controlled
analyses cannot pass them: use displacement control.

14. **The buckling reference load is the load of the `*BUCKLE`
    step.** Loads (`*CLOAD`, ...) do NOT survive into subsequent
    steps; a load defined only in a preceding `*STATIC` step is
    absent in the buckling pass and the buckling matrix is
    garbage. Always define the buckling load inside the
    `*BUCKLE` step itself (cf. `test/beamb.inp`). `arpackbu`
    runs a linear static calculation for those loads and stores
    the stresses in `stx` (`vold` is zero in that pass).

15. **In the buckling pass (`buckling=1`) an element must only
    fill `sm`.** `mafillsmmain` *accumulates* (`+=`) the
    matrices of the buckling pass onto the ones of the previous
    pass; a non-zero `s` doubles the stiffness matrix and with
    it all buckling factors. The buckling matrix goes into
    `sm` (the mass slot) with the sign convention
    `sm = -int sigma w,i w,j` (the negative of the classical
    stress stiffness).

16. **Forces applied to shell nodes of expanded elements are
    doubled.** A `*CLOAD` on an S8/S8R node acts on both
    expanded (offset) nodes: the resulting force is 2F. Apply
    half the force (or use `*DLOAD`) when mixing expanded
    shells with user elements in the same model.

17. **Watch the deck orientation.** A strip modeled with nodes
    (x, 0, y) lies in the x-z plane: dof 2 (y) is then the
    shell normal. Constraining "v" everywhere accidentally
    suppresses all out-of-plane deformation (buckling becomes
    invisible, eigenvalues huge). Keep shells in the x-y plane
    (nodes (x, y, 0)) so that dof 3 is the normal, as in all
    `test/us45nl*` decks.

18. **Rotational dofs of user elements are updated by simple
    addition** (`resultsini.c`, `v[mt*i+j]+=bnac`; the exact
    composition routine `addshell.f` is compiled but its only
    call site is commented out — upstream abandoned true
    rotational-dof shells in favor of the expand-to-3D
    approach). The nodal value is therefore an *accumulated
    rotation vector* whose parametrization degenerates at
    |theta| = 2*pi (`det J_l(theta) = sinc^2(theta/2) -> 0`).
    An analysis whose equilibrium state needs a total nodal
    rotation of exactly 2*pi (e.g. a strip closing into a full
    ring, kappa*L = 2*pi) ends on the singular point of the
    parametrization and cannot converge, no matter how good
    the element tangent is. Note that re-activating `addshell`
    would NOT fix this: it converts the composed rotation back
    to a vector with `acos`, singular already at pi. The corotational
    element itself
    is exact for any accumulated value below 2*pi (see the
    `us45nlringclose` benchmark, which closes at kappa*L = pi,
    the injectivity boundary).

    **Status after this work: the core observation above is
    unchanged (the solver still adds rotation increments
    vectorially, `addshell` is still dormant, and a core-side
    quaternion nodal state is still out of scope for a
    user-element PR), but the *consequence for US45* is
    superseded twice over.** (a) The element now keeps its own
    exact nodal rotation state: with the explicit UL opt-in
    (2nd `*USER SECTION` constant >= 0.5 plus `*DEPVAR, 4`,
    see section 6) the update
    stores unit quaternions in `xstate` and the
    accumulated dof degenerates into a mere container of
    increments — the tangent is regular at ANY total rotation.
    (b) Even the default TOTAL formulation, once the residual
    was made conservative and the tangent analytic, closes the
    rotation-controlled full 2*pi ring (`us45nlringclose2pi`,
    committed reference). What remains true: a LOAD-controlled
    path whose nodal rotation passes through |theta| = 2*pi
    still walks into the parametrization singularity in total
    mode, and future user elements without their own rotation
    state inherit the original limitation in full.

19. **The NLGEOM force-residual norm degenerates without real
    forces.** With moment-only loading or rotation control,
    the "average force" `qam` of `nonlingeo.c` collapses to
    ~0 (the log prints `average force= 0.000000`), and the
    convergence test `ram <= c1*qam` can only be met by a
    residual that is identically zero: the cvg file then shows
    the displacement correction decaying quadratically while
    the "RESID. FORCE %" *grows* (the denominator vanishes) —
    18-50 spurious iterations per increment and cutbacks down
    to dt ~ 7e-4, which exhausts the increment budget although
    the Newton iteration itself is healthy. Fix inside the
    deck: `*CONTROLS,PARAMETERS=FIELD` with the 4th field
    (`qau`, ctrl[21]) set to the physical load scale (for
    rotation control the expected reaction moment,
    M = E*t^3*b/12 * 2*pi/L for the ring deck): `qam` is then
    fixed (`nonlingeo.c: if(qau>1e-10) qam[0]=qau`) and the
    increment converges in 3-6 iterations. The element
    formulation is not involved.



## 3. Validation benchmarks (test/us45nl*.inp)

All cases are geometrically nonlinear (`*STEP,NLGEOM`), run with
the committed reference results in `test/*.dat.ref`:

| case | literature source | US45 (committed) | reference |
|------|-------------------|------------------|-----------|
| `us45nlrollup` | cantilever under end moment (Belytschko/Glaum-Limmer/Schleicher) | tip (ux,uz)=(-5.4530,-7.0815), ry_tip=2.000000 | analytic (-5.4535,-7.0807): 0.01% (see the bug note below) |
| `us45nllshape` | L-shaped plate (Belytschko & Levy) | tip ux=-6.01 | S8R -5.55 (see below) |
| `us45nltwist` | twisted beam 90° (MacNeal & Harder), scaled load | tip uy=0.171 | S8R 0.156 (see below) |
| `us45nltwist1inc` | same deck, 90° twist in a SINGLE increment | equals the 20-increment result to 2e-4 | path-independence regression of the exact rotation extraction |
| `us45nlrightangle` | right angle cantilever (Belytschko & Hsieh) | tip ux=-9.43 | S8R -9.66 (-2.4%) |
| `us45nlannulus` | slit annular plate (Simo & Fox) | end z=17.32 | S8R 18.46 (-6%) after the exact rotation extraction (was -14%) |
| `us45nlvlasov` | non-uniform (Vlasov) torsion of an open semicircular section, end torque | phi(L)=0.822 | S8R NLGEOM 0.8231 (-0.13%); unchanged to 3 digits by the bug fix |
| `us45nleulerbuckle` | Euler column buckling (pinned-pinned, analytic P_cr=1.02808) | factors 1.0323, 4.180, 9.602 | analytic 1x, 4x, 9x (+0.4% at 20x2, first order); S8R 1.0280 |
| `us45nlplatebuckle` | simply supported plate under uniaxial compression (k=4, analytic P_cr=3.28987) | factor 3.3162 | +0.8% (k=4.03) at 12x12; S8R 3.250 (-1.2%) |
| `us45nlpostbuck` | post-buckling of an imperfect column (displacement control) | P_max = 0.514 P_cr, softening branch | S8R within 0.3% along the whole path |
| `us45nlringclose` | cantilever strip rolled into a **semi-ring** by an imposed end rotation, kappa*L = pi (Euler elastica; the largest ring-closure case reachable through user elements, see pitfall 18) | tip (ux,uz)=(-9.9948,-6.3695), ry_tip = pi | analytic (-10,-6.3662): ux -0.05%, uz +0.05% at 40x1 (see the mesh study below) |
| `us45nlringclose2pi` | the same strip closed into a **full ring**, kappa*L = 2*pi (Euler elastica; rotation-controlled: `*BOUNDARY` on the tip drilling dof, automatic increments; UL dual-mode deck committed as `us45nlringclose2pi_ul`; with the analytic tangent the UL mode closes the ring identically, see section 6) | tip (ux,uz)=(-10.000001,-1e-5), ry_tip = 2*pi; mid-span (ux,uz)=(-5.000,-3.1863), ry = pi/2 | exact ring (R = L/2pi = 3.1831): ux/ry exact to 6-7 digits, uz within 0.1% of -R; 22 increments, ~4 iterations each |

**Note on the reference results:** the local Green-Lagrange
membrane correction is part of the NLGEOM residual of *all*
analyses, so enabling it changed the earlier reference results
by the physical amount of the geometric term: roll-up is
unchanged to roundoff (max 8e-11), L-shaped/twist/right-angle
change by less than 1.5e-3 (relative, on a minor component),
annulus by 0.2% and Vlasov by 0.2% on the tip values (both have
finite membrane stresses, so the correction is real; the
US45-S8R agreement of the Vlasov case improves from +0.19% to
-0.13%). The `.dat.ref` files were regenerated accordingly.
The later switch from the finite-difference to the analytic
projector (`cora_projan`) changed the Newton paths but not the
answers: final states identical to ~1e-6 relative, buckling
loads and the linear `beamb` regression bit-identical; the
references were regenerated again for the decks whose printed
convergence history changed (roll-up, L-shape, twist,
right-angle, annulus, Vlasov, post-buckling). The exact
rotation extraction (`cora_om`) changed them again by
physically meaningful amounts on the decks with large
rotations: the annulus improved from 14% to 6% error
against its S8R reference (z: 15.87 to 17.33 vs S8R 18.46),
the twist changed by 1e-4 and the Vlasov tip by ~1%
(buckling and `beamb` remained bit-identical); the
references were regenerated a last time with these
results, and the single-increment twist deck
`us45nltwist1inc` was added as the path-independence
regression.

The Vlasov case deserves a comment. In the *linear* regime the US45
model converges to the analytic Vlasov solution (shear center at
`4R/pi`, free warping at the tip: `phi(L)=1.2908`) at first order:
phi(L) error -9.4% (10x10), -3.0% (20x20), -0.8% (30x30 elements).
At the full torque of the committed deck the twist is large (0.82 rad)
and geometric stiffening (helical stretching of the fibers) makes the
beam *stiffer* than the linearized theory, so the true NLGEOM answer
is well below 1.2908; there the correct reference is a fully nonlinear
shell model, and the corotational US45 matches S8R NLGEOM within 0.2%
along the entire beam.

Mesh convergence for the roll-up (analytic target
`(ux,uz)=(-5.454,-7.081)`, linear US45 mesh):

| elements | ux error | uz error |
|----------|----------|----------|
| 40 | 0.008% | 0.011% |
| 80 | 0.002% | 0.003% |

The tip rotation is exactly 2.000000 rad on both meshes (the
analytic value): the constant-moment elastica has constant
curvature, which the corotational flat element reproduces
exactly, so the residual error is pure roundoff and the mesh
refinement only removes the (already negligible) membrane
correction. NOTE: an earlier version of this table reported
6.6%/3.0% (40) and 3.3%/1.6% (80) and "first order
convergence"; those errors were not discretization but the
residual material-data bug described below, which biased the
committed results by up to 6.6%.

The same convergence study for the semi-ring closure
(`us45nlringclose`, analytic target tip `(ux,uz)=(-10,-6.3662)`,
`ry_tip = pi` exactly imposed):

| elements | ux error | uz error | rotation error at x=2.5 |
|----------|----------|----------|-------------------------|
| 40 | <1e-6% | 0.026% | 0 (0.7853982 vs pi/4) |
| 80 | <1e-6% | 0.006% | 0 (0.7853982 vs pi/4) |

Also here the earlier table (+2.4%/+7.3% at 40 elements,
halving with the mesh) was the residual material-data bug,
not discretization: with the bug fixed the semi-ring closes
onto the elastica to 4-5 digits already at 40 elements.
(The 80-element deck needs `INC` raised on `*STEP` because the
rotation-controlled path takes many small increments.)

Why the deck imposes an end **rotation** instead of an end
moment: a moment is a dead load whose lever arm collapses as
the strip rolls up, so the load case with M at the tip closes
only kappa*L ~ 1.36 (that solution is *correct* for that
load; verified against the linear solution with a force
couple). Rotation control is statically determinate: the
reaction is whatever moment is needed, the curvature is
constant, and the strip follows the elastica up to the
parametrization limit of pitfall 18 (kappa*L = pi here;
kappa*L = 2*pi would end exactly on the 2*pi degeneracy).
The convergence norm needs pitfall 19's `qau` fix because
the load case contains no real forces.

Wall-clock times (1 CPU, debug build) for the committed decks:
US45 1-50 s per case (the semi-ring closure runs ~44 s, mostly
spent in the many increments of the rotation-controlled path);
the equivalent-convergence S8R meshes run 2-13 s. The projector
is analytic (`cora_projan`): each internal
force evaluation costs one frame construction plus O(nn^2)
algebra instead of 6*nn*2 kinematic evaluations, which made the
NLGEOM decks 5.6-6.9x faster end-to-end (Vlasov 71 to 13 s,
roll-up 171 to 25 s, annulus 69 to 11 s) with unchanged results
(final states identical to ~1e-6; some decks now converge with
fewer increments). The consistent tangent is still obtained by
element-level central differences of `cora_fint`, but each of
its 48 evaluations is now cheap, so the tangent no longer
dominates the cost. After the conservative-residual fix
(section 3, "Bug fix 2") the wall-clock figures dropped further
(see the cost table below: 0.1-13 s per NLGEOM case).

### Computational cost / state of the art

Measured on the committed decks after the conservative-residual
fix (1 CPU, same debug build, same machine as the S8R runs
cited above). Iteration counts are total Newton iterations from
the `.sta` files; buckling decks are eigenvalue passes (0
Newton iterations).

| deck | elems | incs | Newton iters | it/inc | wall [s] |
|------|-------|------|--------------|--------|----------|
| `us45nltwist1inc` | 48 | 1 | 3 | 3 | 0.12 |
| `us45nltwist` | 48 | 12 | 24 | 2.0 | 0.80 |
| `us45nllshape` | 40 | 12 | 48 | 4.0 | 1.32 |
| `us45nlpostbuck` | 40 | 22 | 44 | 2.0 | 1.32 |
| `us45nlrightangle` | 40 | 12 | 63 | 5.3 | 1.65 |
| `us45nlringclose` | 40 | 22 | 59 | 2.7 | 1.52 |
| `us45nlrollup` | 40 | 22 | 87 | 4.0 | 2.24 |
| `us45nlringclose2pi` | 40 | 22 | 84 | 3.8 | 2.14 |
| `us45nlannulus` | 72 | 13 | 127 | 9.8 | 5.61 |
| `us45nlvlasov` | 400 | 8 | 29 | 3.6 | 7.24 |
| `us45nleulerbuckle` | - | - | 0 (eigen) | - | 0.07 |
| `us45nlplatebuckle` | - | - | 0 (eigen) | - | 0.27 |

(wall times with the analytic tangent `cora_tangenta`; the
FD-tangent baseline measured 1.6-1.9x slower on every
NLGEOM deck).

**Are we at the state of the art?** Two separate questions:

1. **Convergence quality: yes.** The conservative residual
   gives a fully consistent Newton: 2-4 iterations per
   increment on every benchmark (vs 10-50+ before the fix,
   with the ~1/2-rate two-cycle pattern), quadratic
   convergence on small test problems, and 2*pi ring closure
   in 22 automatic increments. This is what quality
   corotational implementations (e.g. the COMODO/
   Madeo-Garcea-style formulations) report: 2-4 Newton
   iterations per increment with an exact tangent.

2. **Per-iteration cost: NOW ANALYTIC (state of the art).**
   The consistent tangent is no longer an element-level FD:
   `cora_tangenta` computes the exact linearization
   K = P^T (K_loc + K_geo) P + H(a,b) with
   H(a,b) = sum_c r_c d2uloc_c/dq_a dq_b, from the analytic
   projector (one evaluation), the analytic local geometric
   stiffness `cora_kgeoloc` (f_geo is quadratic in u_loc), the
   triad second derivatives `cora_triadd` and the rotation
   extraction second derivatives (chain rule on the SO(3)
   Jacobians through `cora_djac`) - replacing ~49 kinematic
   evaluations per element per assembly with closed-form
   algebra. Derivation and verification:
   `doc/us45_cora_tangent_derivation.py` / `.pdf`. Validated
   against the FD reference `cora_tangent` (kept in the source)
   to ~1e-9 relative over rotations up to 3.85 rad, in the
   total and the updated-Lagrangian modes, on synthetic and on
   real warped/rotated element states; the assembled tangent
   is symmetric to machine precision by construction.
   End-to-end wall-clock: all decks ~1.8x faster (annulus
   10.4 -> 5.6 s, rollup 4.0 -> 2.2 s, ringclose2pi 4.0 ->
   2.1 s, vlasov 13.2 -> 7.2 s); all 12 benchmarks converge
   with final results identical to the previous references to
   the printed 7 digits. A bug found by this validation is
   worth remembering: the reference-geometry loop initially
   used dg(2),dg(3) before assigning them - invisible on
   axis-aligned unit-square elements (tm0 = I multiplies the
   stale values by zero) but corrupting xloc on rotated
   frames (the annulus); synthetic unit-square tests cannot
   catch this class.

3. **Buckling passes** cost a single eigenvalue factorization
   (0.08-0.18 s): `cora_kg` assembles the initial-stress
   matrix directly from the local stress state, no FD there.

In short: accuracy, robustness AND per-iteration cost are now
at the state of the art for a flat-shell corotational
formulation: conservative residual (quadratic Newton,
2-4 iterations/increment), analytic consistent tangent
(symmetric to machine precision, one projector + closed-form
second derivatives per element per assembly), 1.8x faster
end-to-end than the FD-tangent build.

The matrix-form relative rotation (`qm = tm^T tm0`, the
psi-free refactor of `cora_om` and of the projector's rotation
blocks) changed only the Newton paths: annulus by 1.2e-4
relative on a minor component, twist and L-shape by ~3e-7,
roll-up/right-angle/post-buckling final values identical to
roundoff (only the printed convergence history differs),
buckling decks and `us45nltwist1inc` bit-identical. The
references of the decks whose `.dat` files changed were
regenerated (annulus, L-shape, post-buck, right-angle,
roll-up, twist) and `us45nlringclose` was added with its
own reference.

### Bug fix: the residual used stale material data

**Root cause.** `resultsmech_us45.f` read the elastic constants
for the NLGEOM residual as `e=stiff(1)`, `un=stiff(2)` right
after calling `us3_materialdata_me` with `istiff=0`. With
`istiff=0` that routine only INTERPOLATES the material data
(into `elconloc`); the array `stiff` is filled only in the
`istiff=1` branch and by `linel`. The residual therefore used
whatever stale content `stiff` carried from earlier
evaluations (other elements, other gauss points, other
decks): for the roll-up E was effectively wrong by a factor
~2, on other decks it happened to be nearly right. The tangent
(`e_c3d_us45.f`) always used the correctly interpolated data,
so the assembled Newton operator was inconsistent with the
residual it was supposed to linearize. Two symptoms, exactly
the ones documented in section 6: (a) the ~1/2-consistent
iteration (residual halving per iteration or 2-cycles
instead of quadratic convergence), and (b) convergence to the
WRONG equilibrium - the committed references were biased by
up to 6.6% (roll-up tip) / 2.4% (semi-ring) / 2.1% (Euler
buckling factor) against the analytic values, which had been
mis-attributed to discretization error in the mesh studies
above.

**Fix.** Read `e=elconloc(1)`, `un=elconloc(2)` in both places
(the athermal call and the thermal-loads call). This is our
bug in the US45 hook, not a core CalculiX issue.

**Impact.** Accuracy: roll-up tip (-5.8123,-7.2936) ->
(-5.4530,-7.0815) vs analytic (-5.4535,-7.0807), tip rotation
2.05 -> 2.000000 rad; semi-ring tip (-10.243,-6.509) ->
(-10.000000,-6.367834) with ry=pi exact; Euler buckling
fundamental factor 1.0495 -> 1.0323 (analytic 1.02808);
plate buckling and Vlasov/post-buckling essentially
unchanged (the stale data happened to be correct there).
Convergence: total Newton iterations per deck drop by
10-50% (L-shape 94 -> 47, right angle 108 -> 63, roll-up
794 -> 513, semi-ring 931 -> 779; single-increment twist 5 ->
3), but the iteration is STILL not quadratic (the ~1/2 rate
persists on the transverse-tip mode): the stale data was one
real inconsistency between residual and tangent, not the whole
story of section 6. All `.dat.ref` were regenerated from the
fixed runs; the mesh-convergence tables above were recomputed
from scratch.

### Bug fix 2: the residual was not conservative (fgeo on the
### current instead of the reference local geometry)

**Root cause.** `cora_fint` passed `yloc` (the reference geometry
expressed in the CURRENT corotated frame, which depends on u)
to `cora_fgeo`. `cora_fgeo` is the exact gradient of the local
Green-Lagrange membrane energy only with respect to `uloc`;
the chain term `(dyloc/du)^T (dU_geo/dyloc)` was missing from
the assembled residual, so the residual was NOT the gradient
of any potential: its true Jacobian was asymmetric. Measured
on a standalone element test (`/tmp` driver, FD of
`cora_fint`): the antisymmetric part reached 14% of the column
maximum already at 0.35 rad nodal rotations and 25-30% at
2-3 rad. A conservative force must have a symmetric tangent;
the asymmetry also made `cora_tangent`'s closing
symmetrization (FD noise removal) average away real physics,
leaving the assembled stiffness inconsistent with the residual
by exactly the asymmetry - the ~1/2-consistent Newton rate.

**Fix.** Take the GL membrane correction on the REFERENCE local
geometry `xloc` (constant, frame independent): with
`U_geo = U_geo(uloc)`, `fgeo` is its exact gradient and
`fint = P^T (K_loc uloc + fgeo)` is the exact gradient of the
element energy (P = duloc/du is exact, validated 1e-9 against
`cora_projuloc_fd` at rigid AND bent states up to 3.5 rad).
One-line change in `cora_fint`; a sympy check of the structure
(the bar model: energy gradient vs partial gradient with a
current-geometry B-matrix) is recorded in the PR discussion.

**Validation.** Standalone element test: the FD Jacobian of
`cora_fint` is now symmetric to the FD noise floor (~1e-7
relative) at all rotations up to 3.5 rad (identical with and
without dm). Decks: roll-up 513 -> 87 total iterations (22
increments at 4 iterations each, textbook quadratic pattern;
20+ before), semi-ring closure 779 -> 59 (2-3 per increment),
annulus 149 -> 127 (and 13 instead of 16 increments); the
small-rotation decks are unchanged (the asymmetry vanishes
there). Results change by the physical amount of the
correction only: L-shape/twist/right-angle/post-buckling
unchanged to 5-6 digits, Vlasov by 2e-3, semi-ring tip by
0.05% ((-9.9948,-6.3695) vs analytic (-10,-6.3662)), annulus
by 0.6% (the most membrane-dominated case). Elastic problems
are now path independent. All `.dat.ref` regenerated from the
fixed runs.

**Full-ring closure now closes exactly.** After the
conservative-residual fix, the TOTAL formulation closes the
full 2*pi ring (kappa*L = 2*pi, `us45nlringclose2pi`) with a
rotation-controlled deck and automatic increments: tip
(ux,uz)=(-10.000001,-1e-5), ry = 2*pi to 7 digits, mid-span at
(-5.000, -3.1863) = (-L/2, -R) with ry = pi/2 - 22 increments,
~4 iterations each. The former UL stall of this deck is
RESOLVED by the analytic tangent: the dual-mode UL deck
(`us45nlringclose2pi_ul`) closes the ring identically
(ux = -10.0000, ry = 2*pi, same 22 increments / 84
iterations) - see the dual-mode validation in section 6.

## 4. What a shell element must provide for geometric nonlinearity

A short checklist, distilled from this work, of the properties a
flat shell element (and its driver hook-up) must have for
geometrically nonlinear analyses to be *correct* — not merely to
converge. Written for anyone adding another element (US3, a new
quadratic shell, ...) on top of `cora2d.f`.

**Objectivity / rigid-body invariance.**
A pure translation or rotation of the element must produce
exactly zero internal force, at any rotation magnitude. Test:
apply a 30-90 degree rigid rotation to a stressed element and
check f_int ~ 0 (roundoff). In the corotational approach this
is automatic if u_loc is extracted with the *same* frame used
for the projector; the failure mode of skipping it is spurious
forces ~ theta * K * u that scale with the load.

**Conservative internal force.**
The residual must be the gradient of a potential: f = dU/du.
For the corotational formulation this means f_int = P^T f_loc,
NOT tmg^T f_loc — the transformed force is not the transformed
gradient. A non-conservative residual shows up as Newton
converging to a state that is not equilibrium of the
discretized model (or not converging at all for thin shells).

**Consistent tangent.**
The tangent must be the exact derivative of the residual
(possibly by numerical differentiation, as done here). A
"reasonable" tangent (e.g. tm^T K_loc tm) loses the quadratic
Newton rate; with cutbacks the analysis may still finish, but
slowly and unreliably near limit points.

**Initial stress (geometric) stiffness — in BOTH residual and
tangent.**
Softening/hardening comes from the second-order terms of the
local strain measure (von Karman / Green-Lagrange). Without
them in the *residual*, the analysis cannot soften and
buckling does not exist; without them in the *tangent*,
Newton crawls near critical points. The safest architecture is
the one used here: define a local correction energy U_geo,
derive f_geo analytically (exact gradient), and obtain the
tangent by differentiating the complete residual.

**Rotation parametrization.**
The local rotation is extracted exactly within the increment:
om = axial(exp(theta^) qm^T) with qm = tm^T tm0 (equivalent to
exp(-psi^), psi = rotation vector of tm^T tm0) instead of the
first-order theta - psi (cora_om; first-order consistency
verified), with the parameter Jacobians

d om/d theta = J_l(om)^-1 J_l(theta)
d om/d xd   = -J_r(om)^-1 vee(dtm dtm0^T dtm)
            = -J_r(om)^-1 J_l(psi) dpsi  (psi-chain form)

in the projector
(verified against 60-digit finite differences of the exact
map; see doc/us45_cora_projector_derivation.pdf). The angle
extraction uses atan2 (well-conditioned at small angles; the
previous acos-based extraction carried ~1e-4 relative noise
on small relative rotations). What remains first-order is the
*additive accumulation* of the rotational DOFs by the solver
(O(increment^2) path dependence): halving the increment
should not change the answer materially — the committed
us45nltwist1inc deck (90-degree twist in a SINGLE increment)
reproduces the 20-increment reference to 2e-4 relative.

**Rotation update: choice made and alternatives evaluated.**
The O(increment^2) path dependence has two distinct sources:
(a) the solver adds the rotational increments vectorially
(vold; confirmed in `resultsini.c`, see pitfall 18) — outside
the element's control; (b) the element interpreted the
accumulated rotations linearly. Alternatives considered for
this work:
1. Exact extraction within the element (implemented): the
   nodal rotation is interpreted through the exponential map;
   removes (b) entirely, fits cora2d.f, costs two Rodrigues
   exponentials and one axial extraction per node. Measured:
   the annulus benchmark improves from 14% to 6% error against
   the S8R reference; buckling and beamb bit-identical.
   The relative frame rotation is kept in matrix form
   (`qm = tm^T tm0`, `om = axial(exp(th^) qm^T)`) so that the
   kinematic map and its analytic projector are continuous
   across `|psi| = pi`, where a rotation-vector extraction of
   the *relative* frame would branch.
2. Modifying the solver update (composing increments with
   exp in the vold update): would remove (a), but touches the
   shared Newton path of all elements (beams, native shells,
   MPCs), restart, output and MPI — out of scope for a user
   element PR. It would also have to replace the accumulated
   rotation vector by a non-degenerate state (quaternion or
   increment storage): composing through `addshell`-style
   `acos` extraction only moves the singularity from 2*pi
   down to pi.
3. Updated-Lagrangian corotational (refresh the reference
   frame each increment): would keep the relative rotations
   small by construction, but requires per-element persistent
   state. **Superseded by the work itself: this was believed
   impossible for user elements ("no per-element persistent
   state in ccx"), but `xstate(nstate_,mi(1),nelem)` IS that
   channel and has the correct lifecycle (committed to
   `xstateini` at increment start, restored with `vold<-vini`
   on cutbacks, replicated across threads, written by
   restart). Implemented as an explicit opt-in (2nd
   `*USER SECTION` constant >= 0.5 plus `*DEPVAR >= 4`,
   section 6); it removes the degeneration because the
   assembled tangent is the derivative w.r.t. the INCREMENT,
   regular everywhere, with the total rotation carried by the
   stored quaternion. It does not remove (a) — the solver's
   accumulated dof stays additive — but (a) no longer
   matters when the element state is exact."
4. Geometrically exact shell (Simo-type) formulation: would
   replace the whole local formulation; overkill for US45.
Chosen: 1 (element-side exactness), documented here.

**Drilling DOF.**
The in-plane rotational DOF has no strain energy: it must be
regularized (US45 adds K/10^4 on the diagonal) but never
loaded — moments about the normal (e.g. Mx on a faceted tube)
hit a nearly singular stiffness. Load with force couples
instead, and check that the regularization does not pollute
the results (it must stay << the smallest physical stiffness).

**Shear/membrane locking.**
Nonlinear shell benchmarks are bending dominated; an element
that locks (full integration of the transverse shear) is stiff
by factors, and the error compounds with the geometric terms.
US45 uses ANS shear; a new element should be checked on the
roll-up (pure bending) before any nonlinear claim.

**Load application.**
Concentrated loads must be statically equivalent to the
intended resultant (pure torque on open sections: smooth
self-equilibrated couples, NOT end-concentrated pairs — see
pitfall 11) and applied on dofs that exist (no drilling, no
moments on expanded shell nodes — see pitfalls 2 and 16).

**Solver interface.**
NLGEOM: the element must fill the tangent (s) in mafillsm and
the residual in results (calcul_fn hook), and honor
iperturb(1)=-1 (elastic first-increment path). Buckling: only
sm in the buckling pass, sign -sigma w,i w,j, stresses read
from stx (pitfalls 14-15). Limit points require displacement
control; a load-controlled step simply fails there (that is
correct behavior, not a bug).

**Regression discipline.**
Any change to the strain measure changes all reference results
by the physical amount of the change; quantify it (dominant
components, not the 1e-9 noise) and regenerate the references
with the reason recorded.

## 5. Recipe: adding a new geometrically nonlinear shell element

Step-by-step recipe for putting another flat shell/plate element
(US3, a quadratic Q8, ...) on top of the corotational machinery.
Everything in `src/cora2d.f` except `cora_fgeo`/`cora_kg` is
element independent.

**What the element must provide (its local, linear ingredients):**

1. The local stiffness matrix `K_loc(6*nn, 6*nn)` in the element
   local frame, per node ordered `[u, v, w, rx, ry, rz]`
   (translations first, then rotations). US45 assembles it as
   `Kshell` in `e_c3d_us45.f`.
2. The thickness-integrated membrane modulus `Dm(3,3)` (plane
   stress `t*D`), used by the Green-Lagrange correction.
3. Shape functions and membrane strain-displacement matrices
   in LOCAL coordinates: for Q4 the existing `us4_Ni` (geometry
   Jacobian, dN/dx, dN/dy) and `us4_Bmi` (membrane B-matrix).
   These are the ONLY element-specific pieces that
   `cora_fgeo`/`cora_kg` call.

**What `cora2d.f` provides for free (element independent):**

- `cora_axes`, `cora_tmg`, `cora_psi`, `cora_setup`: frames,
  transformations, pseudo-rotation, corotated local displacements.
- `cora_projan`: the analytic projector (frame Jacobians +
  inverse left Jacobian of SO(3)), shared by the residual.
- `cora_fint`: conservative internal force `P^T (K_loc u_loc +
  f_geo)`.
- `cora_tangent`: consistent tangent by central differences of
  `cora_fint` — nothing to write for a new element.
- `cora_kg`: linear buckling matrix (needs only the local shape
  functions, see below).

**What must be adapted for a new element (Q4-specific today):**

- `cora_fgeo` and `cora_kg` call `us4_Ni`/`us4_Bmi` (bilinear Q4
  kinematics). For a T3 element write a linear-triangle version
  of those two (constant Jacobian, simpler); for a Q8 write the
  quadratic counterparts. The structure of both routines
  (Gauss loop, gradient matrix, stress matrix) does not change.
- The `e_c3d_u*` / `resultsmech_u*` hook-up: copy the NLGEOM and
  buckling branches of `e_c3d_us45.f` / `resultsmech_us45.f`
  (xg0 bookkeeping, vl6 from vold, cora_setup/cora_fint/
  cora_tangent calls; buckling: fm from stx, cora_kg, tmg
  mapping, sm = -K_g, s = 0).

**Validation checklist for the new element:**

1. Projector: compare `cora_projan` against `cora_projuloc_fd`
   on (a) the undeformed element, (b) a ~90 degree rigid
   rotation, (c) generic deformation + nodal rotations.
   Tolerance ~1e-8 (the FD reference itself carries ~2e-5
   noise on the psi blocks; use a clean external FD if in
   doubt — see `doc/us45_cora_projector_derivation.py`).
2. Objectivity: rigid rotation of a stressed element gives
   f_int ~ 0 at any magnitude.
3. Convergence: first-order mesh convergence on a bending
   benchmark (roll-up) in the linear range.
4. The full benchmark set of section 3, comparing against S8R
   (or the literature value) before regenerating references.

## 6. Updated-Lagrangian rotation update via the element state

**Recap: formulation modes and their defaults.**

| mode | when it is active | reference geometry | nodal rotation state | status |
|---|---|---|---|---|
| TOTAL (default) | always, unless the UL gate fires | undeformed `xg0` per increment | accumulated rotation vector in the dof itself (core adds increments) | used by ALL committed decks; closes even the rotation-controlled 2*pi ring after the conservative-residual fix |
| UL (opt-in) | explicit: 2nd `*USER SECTION` constant >= 0.5 (encoded by `usersections.f` as `lakon(k)(5:5)='U'`) AND `*DEPVAR >= 4` (storage) AND `iperturb(2)=1` (NLGEOM) AND `iperturb(1)>=2` AND not the buckling pass (`e_c3d_us45.f`, `resultsmech_us45.f`) | refreshed each increment | unit quaternion in `xstate(1:4,node,elem)`, composed with the per-iteration increment | reproduces the total-formulation results on ALL committed decks (dual-mode decks `*_ul.inp`); the former ~4.6 rad stall is resolved by the analytic tangent |
| buckling | eigenvalue pass (`*BUCKLE`) | undeformed | rotations irrelevant (linear perturbation) | always runs in total mode (`buckling.ne.1` is part of the UL gate) |

Defaults and gotchas:
- The default is the TOTAL formulation: a deck that declares
  no state variables gets exactly the committed reference
  behavior (all `*.dat.ref` regenerate identical to printed
  accuracy; the only observed deviations are round-off noise
  at 1e-17 level plus one 0.1% deviation on a ~1e-4 value in
  the annulus deck, present also with a pristine binary and
  therefore machine/threading related, not formulation
  related).
- The UL mode is now EXPLICIT (it used to key on
  `nstate_ >= 4`, which silently switched the kinematics of any
  material with 4+ state variables and POLLUTED the first 4
  `xstate` slots with the quaternions). Since this change:
  a material may declare any number of state variables and the
  formulation stays TOTAL with `xstate` fully available to the
  material. To enable UL: `*USER SECTION,...,CONSTANTS=2` with
  constants `h, 1.0` plus `*DEPVAR` >= 4; requesting UL without
  the storage (`*DEPVAR < 4`) aborts with a clear *ERROR.
- `iperturb(1)=2` is set BY `*STEP,NLGEOM` itself (steps.f;
  the value means "nonlinear solution": 0=linear, 1=*PERTURBATION
  buckling, 2=NLGEOM, -1=the elastic first-increment pass which
  temporarily overrides it in nonlingeo.c). `iperturb(2)=1` is
  the NLGEOM flag of the step. Net effect of the gate: the
  quaternion update runs only in genuine NLGEOM static
  increments and is skipped in the elastic first pass, in
  linear steps and in the buckling pass.
- The quaternions live in the FIRST 4 slots of `xstate`;
  `resultsmech_us45` initializes them to the identity when it
  finds zeros, so a pre-existing restart with zero state reads
  back as "no rotation yet".

**Status: work in progress. Implemented and validated in
isolation (the roll-up in UL mode reproduces the total-
formulation reference to 7 digits). The former ~1/2-consistent
Newton rate of the total formulation is now FIXED (see the
conservative-residual fix in section 3 and the resolved
diagnosis below). The former UL stall at ~4.6 rad on the
rotation-controlled full-ring deck is RESOLVED by the analytic
tangent `cora_tangenta` (which handles the UL parametrization
with r0 in SO(3)): the UL dual-mode deck closes the 2*pi ring
identically to the total formulation. No open item remains in
this section except the xstate slot layout for future material
nonlinearity (see below).**

Opt-in through the deck: the second `*USER SECTION` constant
(>= 0.5; `*USER SECTION,...,CONSTANTS=2` with constants
`h, mode`) plus `*DEPVAR` >= 4 on the US45 material to provide
the storage. `usersections.f` encodes the flag in the free
label position `lakon(k)(5:5)='U'`, which both `e_c3d_us45.f`
and `resultsmech_us45.f` read; missing storage aborts with a
clear *ERROR. The nodal rotation is then stored as a unit
QUATERNION
in the element state `xstate(1:4, node, elem)` and composed with
the per-iteration rotation increment
`dv = v(4:6,node) - vold(4:6,node)`:

    R_node(iter) = exp(dv^) . R_stored

- Why `xstate`: it is the only per-element persistent channel with
  the correct lifecycle: committed at increment start
  (`xstateini <- xstate`, nonlingeo.c), restored together with
  `vold <- vini` on cutbacks, replicated across threads, written
  by restart. The invariant "xstate matches vold" holds through
  the iteration sequence because `vold <- v` after each iteration
  (nonlingeo.c) and resultsmech composes `dv` exactly once per
  evaluation; output passes have `v = vold` (dv = 0, identity).
- Why it removes the 2*pi limitation (pitfall 18): the global
  dof is no longer the parametrization of the TOTAL rotation; the
  assembled tangent is the derivative with respect to the
  INCREMENT, regular everywhere (the stored quaternion carries
  the total). In cora2d the substitution is minimal:
  `om = axial(exp(dv^) r0 qm^T)` instead of
  `om = axial(exp(th^) qm^T)`; the projector blocks keep exactly
  the same form with the parameter `dv` because both are
  `axial(exp(param^) A)` with constant A
  (`d om/d param = J_l(om)^-1 J_l(param)`, frame block unchanged).
- Validation so far: element-level Newton (cora_fint +
  cora_tangent, standalone driver) converges quadratically to
  machine precision; the full roll-up deck in UL mode reproduces
  the committed total-formulation reference to 7 digits
  (tip -5.812257/-7.293637 vs -5.812258/-7.293638); ALL committed
  decks are bit-identical (UL is opt-in; without *DEPVAR the code
  path is untouched).
- The full-ring deck `test/us45nlringclose2pi.inp`
  (kappa*L = 2*pi, rotation-controlled via `*BOUNDARY` on the tip
drilling dof, automatic increments, qau norm fix) is committed
  WITH its reference result: after the conservative-residual
  fix the TOTAL formulation closes the ring exactly (tip
  (-10.000001,-1e-5), ry = 2*pi, 22 increments / ~4 iterations).
  `us45nlringclose2pi.dat.ref` is the committed reference.
  With the analytic tangent the UL mode no longer stalls: the
  dual-mode deck `us45nlringclose2pi_ul.inp` (+ `.dat.ref`)
  closes the ring identically (ux = -10.0000, ry = 2*pi,
  same 22 increments / 84 iterations).

**Why TOTAL is the default, and when UL should be promoted.**

Naming first: both modes are COROTATIONAL. The corotational
frame, the projector, the conservative residual and the analytic
tangent (`cora_projan`/`cora_fint`/`cora_tangenta`) are shared;
the ONLY difference is how the nodal rotation state is carried:
- TOTAL (default): the accumulated rotation vector in the dof
  itself, interpreted through the exponential map at each
  evaluation. Kinematically exact for accumulated |theta| < 2*pi.
- UL (opt-in): the total rotation lives in a per-node unit
  quaternion in `xstate`; the dof only carries the per-iteration
  increment. Kinematically exact for ANY accumulated rotation
  (the assembled tangent is regular everywhere).

TOTAL is the default for three measured reasons:
1. Robustness parity at higher complexity: with the analytic
   tangent BOTH modes now close every committed benchmark,
   including the rotation-controlled 2*pi ring, with the same
   increment/iteration counts (see the dual-mode table below).
   UL adds accuracy only on load-controlled paths whose
   nodal rotation passes through 2*pi (regular tangent
   everywhere); TOTAL covers everything else at slightly
   lower cost and with no persistent state.
2. Cost and moving parts: UL pays a quaternion composition
   per node per residual evaluation and depends on the xstate
   lifecycle (iterations, cutbacks, restart, threading);
   TOTAL touches no persistent state at all.
3. Reproducibility: all `*.dat.ref` are TOTAL; a different
   default would invalidate every reference.

**Combining UL with material nonlinearity (planned work).**
Classically UL is the natural companion of plasticity (state
tracked in the current configuration). In THIS implementation
there is a concrete storage conflict: the quaternions are
stored at `xstate(1:4, k, elem)` with k = 1..nope NODES, i.e.
they occupy the first `nope` slots of the `mi(1)`-dimensioned
per-element storage that a material model would use for its
integration-point internal variables. A plastic US45 material
would collide with the quaternions in UL mode (in TOTAL mode
`xstate` is untouched and fully available). Therefore, before
combining the two:
- move the quaternions to a dedicated slot range at the END of
  the per-element storage (offset = material slots, documented
  and validated at run time);
- re-validate all benchmarks in UL (done: the dual-mode
  `*_ul` decks) and regenerate the references if UL is then
  promoted to default.
Until then: TOTAL + material nonlinearity is the supported
combination; the corotational wrapper is already consistent
with any state-dependent `kloc`/`fint` (the element only has
to supply internal forces and the local tangent coherent with
the CURRENT state - the geometric part is unchanged, which was
the original design requirement).

**Dual-mode validation (all NLGEOM decks in both modes).**
Every NLGEOM benchmark now has a UL twin committed as
`test/us45nl*_ul.inp` (+ `.dat.ref`), differing from the base
deck only in `CONSTANTS=2` (`h, 1.0`), `*DEPVAR, 4` and the
resulting mode flag. The buckling decks have no twin: the UL
gate excludes the eigenvalue pass by construction.

| deck | incr T / UL | iterations T / UL | max it/incr T / UL |
|---|---|---|---|
| annulus | 13 / 13 | 127 / 138 | 31 / 31 |
| lshape | 12 / 12 | 48 / 48 | 5 / 5 |
| postbuck | 22 / 22 | 44 / 44 | 2 / 2 |
| rightangle | 12 / 12 | 63 / 63 | 6 / 6 |
| ringclose | 22 / 22 | 59 / 59 | 3 / 3 |
| ringclose2pi | 22 / 22 | 84 / 84 | 4 / 4 |
| rollup | 22 / 22 | 87 / 87 | 4 / 4 |
| twist | 12 / 12 | 24 / 24 | 2 / 2 |
| twist1inc | 1 / 1 | 3 / 4 | 3 / 4 |
| vlasov | 8 / 8 | 29 / 30 | 5 / 5 |

Convergence speed is therefore THE SAME in both modes (same
automatic incrementation; iteration counts within 0-11 total,
driven by the same Newton behavior). Reading the results:
- displacements (ux,uy,uz) agree between the modes to <=1e-6
  relative on every deck;
- the ROTATIONAL dof values in `.dat` may differ at large
  per-increment rotations: in TOTAL the dof is the rotation
  vector of the total rotation; in UL it is only the running
  SUM OF INCREMENTS (the total rotation lives in the
  quaternion, not printed). The difference is the O(dt^2)
  path dependence of vector addition and is EXPECTED - do not
  diff rotational columns across modes. On the annulus (the
  largest relative rotations) the rotational dofs differ by
  up to ~40% while the physical rotations (from the
  quaternions) coincide with the reference.

**Resolved diagnosis (FIXED): the 1/2-rate was an inconsistent
tangent caused by the non-conservative residual at finite
rotations.** The planned last check was performed: a
diagnostic build of
`nonlingeo.c` (gated by `CCX_JACCHECK=inc:it`, temporary, not
committed) compared the ASSEMBLED stiffness, entry by entry
over all 6*nn columns, with an assembled central finite
difference of the internal forces evaluated through
`results()`. Findings:

1. The element->solver interface is CLEAN. At small/moderate
   rotations (minimal cantilever, increment 3) the assembled
   stiffness matches the assembled residual Jacobian to
   3.5e-9 relative on every column, and that deck converges
   QUADRATICALLY (largest residual 97.6 -> 0.237 -> 2.3e-5 ->
   0 in its first increments). The assembly of user elements,
   `add_sm_st`/`add_sm_ei`, the equation numbering and the
   Newton update are all consistent. (Two conventions cost
   debugging time and are recorded here: the C `jq` values are
   1-based FORTRAN positions - C row i spans
   `[jq[i]-1, jq[i+1]-1)` - and `irow` values are 1-based
   columns; `nactdof<=0` even means SPC, odd means MPC.)

2. At finite rotations the TRUE Jacobian of the assembled
   residual is ASYMMETRIC. Measured on a large-load cantilever
   (state beyond the parametrization limit):
   J[w21][u21] = +1.16e5 but J[u21][w21] = -2.4e4; on the
   committed roll-up at kappa*L ~ 1.5 the inconsistency of
   the assembled stiffness against the true Jacobian reaches
   2.3% (worst columns: tip ux and w). A conservative
   (potential-based) internal force MUST have a symmetric
   tangent. ISOLATION: a standalone element driver showed
   `cora_projan` is EXACT (1e-9 against `cora_projuloc_fd` at
   rigid AND bent states, rotations up to 3.5 rad) and that
   the asymmetry disappears with dm = 0: the culprit is the
   Green-Lagrange membrane correction `cora_fgeo`, which was
   taken on `yloc` (the reference geometry seen in the
   CURRENT frame, u-dependent) while its gradient is exact
   only with respect to `uloc` - the chain term
   `(dyloc/du)^T dU_geo/dyloc` was missing, so the residual
   was not a gradient (see bug fix 2 in section 3; FIXED).

3. `cora_tangent` ends with an FD-noise-removal SYMMETRIZATION
   (`stiff(i,j) = stiff(j,i) = average`). With an asymmetric
   raw FD this averaged away real physics: the observed
   tangent entry 0.5*(1.16e5 + (-2.4e4)) = 4.57e4 matched the
   assembled stiffness exactly. The symmetrized tangent was
   therefore inconsistent with the residual by exactly the
   Jacobian asymmetry - which destroyed the quadratic Newton
   rate (a 2% tangent error caps the convergence at ~linear)
   and, at large-rotation cutback states (tens of %), produced
   the oscillating 2-cycle pattern and the divergence of the
   full-ring deck. With the conservative residual fixed the
   raw FD is symmetric again and the symmetrization is
   harmless noise removal.

Consequences for the committed results: within the asymmetry
(~2% at kappa*L = 2) the NLGEOM answers were also slightly
path dependent (an elastic problem should be path
independent); FIXED - the residual is now the exact gradient
of the element energy (validated: symmetric FD Jacobian to
1e-7 at all rotations; roll-up 513 -> 87 total iterations at
4 per increment, semi-ring 779 -> 59 at 2-3 per increment,
annulus 149 -> 127; small-rotation decks unchanged).

Former limitation, RESOLVED: the UL mode of the full-ring deck
(kappa*L = 2*pi), which with the FD tangent stalled at a tip
rotation of ~4.6 rad (explosive residuals, 1e3-sized rotation
corrections), closes t = 1 with the analytic tangent
`cora_tangenta`: tip (ux,uz)=(-10.0000,-1e-4), ry = 2*pi,
same 22 increments / 84 iterations as the total formulation
(dual-mode deck `us45nlringclose2pi_ul`).

Earlier exclusions remain valid: line search (never active),
stiffness reuse (ccx reassembles each iteration), drilling
regularization, stale state, convergence-norm degeneracy,
material data (the elconloc fix).

## 7. Reading the results in a standard postprocessor (PrePoMax,
cgx, ParaView/ccx2paraview)

What a standard frd reader sees for a US45 model, and the deck
cards that give the best experience:

- **Topology**: US45 elements are written as frd element type 9
  (4-node quadrilateral; US3 as type 7, triangle). Every viewer
  that reads the ccx frd format renders the mesh surface
  natively; no 3D expansion is involved.
- **Displacements** (`*NODE FILE`, U): the DISP block carries 6
  components = 3 translations + 3 rotations. The DEFORMED SHAPE
  is correct from the translations alone (they are the
  mid-surface motion; the rotations are independent dofs), so
  the standard deformation plot of any viewer is right.
- **Stresses** (`*EL FILE`): `S` gives the nodal stresses at
  the LOCAL +z FIBER (extrapolated from the outer integration
  layer). For shell-typical top/bottom/mid output request
  `S, SNEG, SMID, SPOS`: SPOS = local +z fiber, SNEG = local
  -z fiber, SMID = mid-plane (membrane) value; the blocks
  appear in the frd as STRPOS/STRNEG/STRMID and any viewer
  labels them as such. Pure-bending check on the roll-up:
  STRPOS = +12000, STRNEG = -12000, STRMID = 0 (E*eps at the
  outer fiber, zero membrane). Note the local +z direction
  depends on the node numbering (right-handed frame of the
  element); flip SPOS/SNEG mentally if the deck was numbered
  the other way.
- **Recommended output block**:
      *NODE FILE
      U
      *EL FILE
      S, SNEG, SMID, SPOS
- **frd parsing caveat** (for scripts, not for viewers): the
  frd is FIXED-WIDTH; negative values can abut the preceding
  field without a separator (e.g. ` -1         1-2.40000E+02`),
  so whitespace `split()` is wrong for result lines - use
  fixed column offsets (id at [3:13], values at
  [13+12i:25+12i]), as `doc/benchmarks/plot_benchmarks.py`
  and standard viewers do.
- **Viewers**: PrePoMax opens .frd directly; cgx shows the
  blocks with `ds, S ...` / `STRESS` etc.; for ParaView convert
  with ccx2paraview (the SNEG/SMID/SPOS blocks map to separate
  point-data arrays).
