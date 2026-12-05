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
  also near 180°).
- `cora_setup(...)`: frame + reference geometry in the reference
  frame `x_loc = tm0 (x0 - c0)` + corotational local displacement
  vector:
  - translations: `u_loc,i = tm (xd,i - cd) - tm0 (x0,i - c0)`
    (rigid translation and rotation exactly filtered),
  - rotations: `θ_loc,i = tm (θ_i - ψ)` (relative to the frame).
- `cora_projuloc(...)`: the corotational projector
  `P = ∂u_loc/∂u` by central finite differences of the (cheap)
  kinematic map.
- `cora_fint(...)`: conservative internal force
  `f_int = Pᵀ (K_loc u_loc)` — the derivative of the local strain
  energy with respect to the global DOFs (element independent
  corotational approach, cf. Rankin & Brogan; Garcea, Madeo,
  Casciaro et al.). **Do not use** the naive `tmᵀ K_loc u_loc`:
  it is not conservative and makes Newton diverge for thin
  shells.
- `cora_tangent(...)`: consistent tangent by element level central
  differences of `cora_fint` (the local stiffness matrix is
  constant, the nonlinearity is all in the projector and local
  displacements, which are cheap to evaluate).

Hook-up for US45:

- `e_c3d_us45.f` (tangent): NLGEOM branch computes the corotational
  consistent tangent; linear path unchanged.
- `resultsmech_us45.f` (residual/strains): NLGEOM branch uses the
  corotated frame and local displacements; `f_int` via `cora_fint`;
  linear path unchanged.

Known limitations: no stress-geometric stiffness (K_g, so no
snap-through/buckling), first-order (engineering) rotations per
increment, no material nonlinearity, buckling/coriolis/contact
still rejected.

## 3. Validation benchmarks (test/us45nl*.inp)

All cases are geometrically nonlinear (`*STEP,NLGEOM`), run with
the committed reference results in `test/*.dat.ref`:

| case | literature source | US45 (committed) | reference |
|------|-------------------|------------------|-----------|
| `us45nlrollup` | cantilever under end moment (Belytschko/Glaum-Limmer/Schleicher) | tip (ux,uz)=(-5.812,-7.294) | analytic (-5.454,-7.081) |
| `us45nllshape` | L-shaped plate (Belytschko & Levy) | tip ux=-5.96 | S8R -5.55 (-7%) |
| `us45nltwist` | twisted beam 90° (MacNeal & Harder), scaled load | tip uy=0.164 | S8R 0.156 (-5%) |
| `us45nlrightangle` | right angle cantilever (Belytschko & Hsieh) | tip ux=-9.38 | S8R -9.66 (+3%) |
| `us45nlannulus` | slit annular plate (Simo & Fox) | end uz=±7.9 | S8R ±9.1 (-14%) |
| `us45nlvlasov` | non-uniform (Vlasov) torsion of an open semicircular section, end torque | phi(L)=0.8247 | S8R NLGEOM 0.8231 (+0.2%) |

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
| 40 | 6.6% | 3.0% |
| 80 | 3.3% | 1.6% |

i.e. first order convergence towards the exact solution, as
expected for a linear flat shell element with a corotational
frame.

Wall-clock times (1 CPU, debug build) for the committed decks:
US45 3-40 s per case; the equivalent-convergence S8R meshes run
2-13 s. The US45 corotational cost is dominated by the numerical
projector/tangent (approx. 50 kinematic evaluations per element
per assembly); an analytic projector/tangent is the natural
follow-up optimization.
