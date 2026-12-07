# UM4/UM4C implementation conventions

Working notes for anyone touching the UM4 (MITC4+) shell element code
(`src/um4_sub.f`, `src/um4w_sub.f`, `src/um4pl_sub.f`, `src/e_c3d_um4.f`,
`src/resultsmech_um4.f`). Every item below is a convention that was
misread at least once during development and caused a real bug; check
this list before changing dof orders, material arrays or B matrices.

## 1. Fixed-form Fortran constraints

- Source is fixed-form: code must stay left of **column 72**. Silent
  truncation beyond col. 72 produces valid-looking but wrong code.
- Fortran is **case-insensitive**: `Tm/tm`, `k/K`, `m/M`, `e/E`
  collide. Never introduce a local whose name differs only in case
  from another local in the same routine.
- Assumed-size dummy arrays only allow `*` in the **last** dimension,
  e.g. `plicon(0:2*npmat_,ntmat_,*)` is legal, `plicon(*,ntmat_,*)`
  is not.

## 2. CalculiX material data layout

- `elcon(0:ncmat_,ntmat_,*)`: `elcon(1,1,imat)` = E,
  `elcon(2,1,imat)` = nu, first temperature level.
- `*PLASTIC` changes `nelcon(1,imat)` from 2 to **-51** and switches
  ccx to the nonlinear driver (`iperturb(1)=3`).
- The hardening curve in `plicon` stores **sigma FIRST**:
  `plicon(2*j-1,1,imat)` = sigma_y, `plicon(2*j,1,imat)` = eps_pl;
  `nplicon(1,imat)` = number of points. (Reading it as (eps_pl,
  sigma) silently produces a wrong yield surface.)
- `npmat_ <= 0` means NO `*PLASTIC` anywhere in the model:
  `plicon`/`nplicon` are **dummy arrays** and must not be touched
  (see the `npmat_` guard in `um4pl_active`).
- `nplicon` must be declared `(0:ntmat_,*)`.

## 3. The `xstiff` data flow (why `elconloc` matters)

`e_c3d_um4` does NOT use the `stiff` computed by its own
`materialdata_me` calls: it reads the modulus back from
`e = xstiff(1,jjj,1)`, which is written by `resultsmech_um4` through
`linel` (`xstiff(m1,ii,i)=stiff(m1)`, slots ii=1..3). Consequence:
in `resultsmech_um4`, every path that skips
`us3_materialdata_me` MUST still fill `elconloc(1)=E`,
`elconloc(2)=nu` before `call linel(...)`, otherwise `linel`
produces a garbage stiffness, `xstiff` gets corrupted and the next
Newton iteration assembles a **singular** matrix (spooles dies with
rc=255 right after "Factoring the system of equations").

## 4. Degree-of-freedom layouts (the most dangerous area)

There are THREE different 24-dof layouts in play:

1. **Global interleaved** (per node `[u(3), rot(3)]`, global
   components): `ueg`, `vold`, `v`, the solver vector, and the whole
   warped/covariant path. `ueg(j+(k-1)*6) = v(j,k)`.
2. **Local interleaved** (per node `[u(3), rot(3)]`, element frame):
   the flat B matrices `um4_Bm`, `us4_Bbi`, `um4_Bs_ANS` and the
   stiffnesses built from them (`um4_Km`, `us4_Kb`, `um4_Ks`,
   `um4pl_Kf`, `um4pl_fintg_flat`). A local vector must be filled as

   ```
   ush(6*(k-1)+j)     = tm(j,1..3) . v(1..3,k)   ! local translation
   ush(6*(k-1)+3+j)   = tm(j,1..3) . v(4..6,k)   ! local rotation
   ```

   NOT as `[u(12), rot(12)]` blocks. (A blocked fill passes the
   compiler, keeps displacements exact - the e_c3d stiffness chain is
   interleaved - and silently corrupts all flat stress recovery.)
3. **Local shell `[u(12), rot(12)]`**: nothing uses it any more; it
   is listed here only because it was the historical bug.

The flat path converts between (1) and (2) with the 24x24 rotation
`tmg` (`us4_csys`): `K_global = tmg^T K_local tmg` and
`f_global = tmg^T f_local`. The warped path works directly in (1).

## 5. Strain conventions

- Local membrane/bending strains are **engineering** components
  `(e_xx, e_yy, 2*e_xy)`; the covariant-to-cartesian conversion
  matrices (`Tm` in `um4pl_sub.f`/`um4_sub.f`) carry the factors of 2
  in the shear row/column. Do not halve or double them again.
- Warped path: covariant strains of the midsurface plus
  `t*Eb1 + t^2*Eb2` curvature terms (layer coordinate
  `t in [-1,1]`, thickness `h`), converted to the local orthonormal
  frame at each Gauss point.

## 6. Gauss points and thickness layers

- Flat recovery (`resultsmech_um4`): 12 integration points =
  4 in-plane (2x2, +/- 1/sqrt(3)) x 3 through-thickness
  (`gpthick`, t = +h/2, 0, -h/2 in `ii = 1,2,3`); in-plane GP index
  `k`, global index `k + (ii-1)*4`.
- Elastoplastic layers: **5-point Simpson** (t = -1, -0.5, 0, +0.5,
  +1, weights 1/6, 4/6, 2/6, 4/6, 1/6).
- The nodal `.frd` extrapolation (`extrapolate_us45`) uses the
  **mid-thickness** GPs 5..8 of the 12-point scheme with a bilinear
  extrapolation (coefficient matrix with a = (1+sqrt(3)/2)/2,
  b = (1+2*sqrt(3))/... see source), clamped to the GP range.

## 7. Stored stress/strain component order

`stx(1..6)` / `eme(1..6)` / `eei(1..6)` per integration point hold
local shell components
`(s_xx, s_yy, 0, s_xy, tau_1, tau_2)` and
`(e_xx, e_yy, 0, g_xy, g_1, g_2)` (membrane then transverse shear);
the `.frd` writer maps them onto the (SXX, SYY, SZZ, SXY, SYZ, SZX)
nodal records. The zero is the through-thickness normal component.

## 8. Drilling (normal rotation) regularization

- Flat path: penalty `kdmax*1e-4` added at the four drilling dofs
  `6, 12, 18, 24` of the **local interleaved** vector, where
  `kdmax = max |diag(K)|` of the assembled shell stiffness.
- Warped path: projector along the nodal directors,
  `K += kdmax*1e-2 * Vn(i,:) Vn(i,:)^T` on the rotation block of
  each node.
- Both are pure numerical regularization; they carry no physics and
  must be included in BOTH the tangent and the internal-force
  routine of a given path, otherwise Newton does not converge.

## 9. Internal forces in nonlinear paths

For a nonlinear material the nodal force vector MUST be the true
stress integral `f = sum_gp sum_layers w B^T sigma` (see
`um4pl_fintg_flat`, `um4pl_fintg_warped`). It is NOT `K_t * u`:
tangent times displacement is a different (wrong) functional as soon
as any layer yields. The elastic paths may use `K*u` only because
there tangent and secant coincide. The plasticity formulation is
total-strain (Hencky) J2: exact for monotonic proportional loading,
no unloading/cyclic response (user elements carry no `xstate`).

**Tangent choice in `um4pl_eps` (important)**: the returned tangent
is the *incremental*-theory consistent tangent evaluated at the
returned stress, `Ct = Ce - (Ce n)(n^T Ce)/(n^T Ce n + H')`, used
as a quasi-Newton tangent for the total-strain functional. Do NOT
replace it with the exact deformation-theory derivative
(`dsig/deps = c*Ce + (Ce eps) dc/deps`): that tangent is exact but
loses positive definiteness - with perfect plasticity it is
singular in the flow direction and Newton diverges (verified: the
plastic-hinge strip stops converging). The equilibrium is governed
by the exact B^T sigma internal force, so the converged results
are independent of the (robust) tangent choice.

## 10. Element definition in the input deck

```
*USER ELEMENT, TYPE=UM4, NODES=4, MAXDOF=6, INTEGRATIONPOINTS=12
*USER SECTION, ELSET=..., MATERIAL=..., CONSTANTS=1
<thickness>
```

`UM4` = MITC4+ assumed membrane strain; `UM4C` = displacement
membrane control variant (`mitcmem = .false.`, `lakonl(4:4)='C'`).
Thickness is `prop(ielprop+1)`.

## 11. UM5 state layout (incremental flow theory)

UM5 shares every convention of sections 1-10 (dof ordering,
reduced Voigt with engineering shear, gp/layer quadrature,
output mapping) and differs ONLY in the constitutive update and
in carrying a per-point history state:

- **Storage**: the native ccx arrays `xstate/xstateini`
  (`xstate(nstate_, mi(1), ne)`), sized by the deck:
  `*USER ELEMENT, TYPE=UM5, ..., INTEGRATIONPOINTS=20` ( ->
  `mi(1) = 20`, `src/allocation.f`) and `*DEPVAR 4` on the
  material ( -> `nstate_ = 4`). The layout inside is
  `xstate(comp, kk, ne)` with comp = 1..4 =
  `(epl1, epl2, gam12pl, epleff)` and tuple
  `kk = (gp-1)*5 + layer`.
- **gp order** (internal, both flat and warped paths):
  `kgp = (ii-1)*2 + jj` over `do ii=1,2 / do jj=1,2` at
  coordinates `(gp(ii), gp(jj))`. The frd output order differs
  for warped elements: out gp k -> internal `kmap=(1,3,4,2)`;
  thickness output levels t = +1, 0, -1 -> Simpson layers
  `lmap=(5,3,1)`. Flat output uses identity gp mapping with the
  same `lmap`.
- **Read/write discipline**: `e_c3d_um4` (stiffness) reads
  `xstateini` ONLY; `resultsmech_um4` with `calcul_fn=1` reads
  `xstateini` and writes the converged `xstate`; the stress
  output loop reads `xstate` and must pass a DUMMY state to the
  constitutive update (never write there). The increment commit
  `xstate -> xstateini` is done by ccx itself
  (`nonlingeo.c`); the element never commits or rolls back.
- **Constitutive update** (`um4pl_flow_eps`): backward-Euler
  closest-point projection, Newton on `(sig(1:3), lam)` with the
  analytic Hessian of q and line search; consistent tangent
  `Ct = R - (R m)(m R)/(m R m + H')` with
  `R = (Ce^{-1} + lam*dm/dsig)^{-1}`. Do NOT use the frozen-
  direction textbook tangent for large lam (it is not the
  derivative of the BE map); do NOT bisect at fixed trial
  direction (no root for hoop-like states).
- **Branch gating**: the total-strain elastoplastic stiffness
  branch in `e_c3d_um4` must stay gated on
  `lakonl(2:3).eq.'M4'`: without the gate, UM5 elements get
  the UM4 stiffness while `resultsmech_um4` computes flow-
  theory internal forces (K/F mismatch -> Newton two-cycle at
  first yield).

## 12. UM6 state layout (continuum shell, flow theory)

- **Element**: 8-node trilinear hex, 3 translational dofs per node
  (24 dofs). Deck: `*USER ELEMENT,TYPE=UM6,NODES=8,MAXDOF=3,
  INTEGRATIONPOINTS=20`; material needs `*DEPVAR 7`.
- **Quadrature**: 2x2 in-plane Gauss x 5 Simpson layers at
  `zeta = -1,-0.5,0,+0.5,+1` (weights `1/6,4/6,2/6,4/6,1/6`),
  tuple `kk = (gp-1)*5 + layer`, `gp = (ii-1)*2 + jj`
  (same discipline as UM4/UM5).
- **State** (7 doubles per point, `*DEPVAR 7`):
  `(epl11,epl22,epl33,gpl12,gpl23,gpl13,epleff)` with
  ENGINEERING shear (like the strain vector). Read/write
  discipline identical to UM5: `e_c3d_um6` (stiffness) reads
  `xstateini` only; `resultsmech_um6` with `calcul_fn=1` reads
  `xstateini`, writes `xstate`; ccx commits.
- **Anti-locking**: NONE in v1. A mean-dilatation B-bar
  (volumetric rows replaced by the detJ-weighted element mean)
  was implemented and verified element-exactly, but REMOVED
  before release: it degrades the Newton convergence of the
  layered plastic update at the elastic-plastic front (the B2b
  cylinder stalls at ~3/4 of the full load with it, converges
  without it) and changes the elastic response by < 0.5% at
  nu = 0.3. There is no ANS either: the plain trilinear
  MEMBRANE-LOCKS on faceted curved geometry (elastic B2b at
  32x8x4 is ~5x stiff; it converges to the S8 family at
  64x16x8) and SHEAR-LOCKS in bending. UM6 v1 is a thick-shell
  /continuum element for meshes with adequate resolution;
  ANS + incompatible modes (EAS) is the natural next step.
- **Constitutive update** (`um6_flow_eps`): 3D J2 backward
  Euler, radial return (exact closed form per hardening
  segment). Exact consistent tangent
  `Ct = Ce - lam*Ce*(dm/dsig)*Ce - (Ce m)(m^T Ce)/(m^T Ce m + H')`
  with `dm/dsig = hh/(2q) - m m^T/q`,
  `hh = d2f = [[2,-1,-1],[-1,2,-1],[-1,-1,2]] (+ 6 on the shear
  diagonal)`. ALL entries of hh must be written explicitly,
  INCLUDING the shear-shear off-diagonal zeros: gfortran only
  warns, and the garbage reads surface as a layout-dependent
  K-vs-fint mismatch at -O3 (cost: one day of bisection).
  Verified symbolically (sympy) and against central FD of fint.
  Note the difference vs UM5: in 3D the return is explicit in
  the trial state, so the tangent is the closed form above; the
  plane-stress R-form `(Ce^-1+lam*dm/dsig)^-1` does NOT apply.
- **Tension benchmark**: a 1-element uniaxial pull to eps = 6%
  reproduces the closed-form flow-theory reaction
  `sigma*A = 14.5455*0.1` exactly (tensplast_um6.inp): the
  quickest end-to-end check of the ccx-level plastic plumbing.
- **Element stress output**: UM6 does not fill `sti`; there is
  no per-integration-point stress in the frd file (displacement
  output is complete). `extrapolateshell.f` skips UM6 by
  default (only US3/US45/UM4/UM5 are extrapolated).

## 13. UM6 deck/node-ordering conventions (bitter experience)

- **Node ordering**: C3D8 convention, nodes 1-4 = bottom face
  (`zeta=-1`), 5-8 = top face, each face counterclockwise seen
  from `+zeta`. The Jacobian MUST be positive everywhere:
  `um6_K`/`um6_fint` SKIP points with `detJ <= 0`, so a wrong
  orientation silently gives a SINGULAR global matrix (spooles
  exits with code 255, "matrix found to be singular" only in
  spooles.out, not on stdout). CHECK the deck orientation
  before debugging anything else (see the checker in
  gen_um6_decks.py).
- **UM5 shell decks are counterclockwise** seen from +z
  (element `1, 1, 18, 19, 2` of the Cook deck), so a solid
  expansion reuses the same in-plane order directly with the
  bottom face at z = -h/2. Do not "fix" the orientation by
  reversing it.
- **frd.c element topology**: keep the branch structure
  `US45/UM4/UM5 -> quad4 (p9, 4 nodes)` and
  `UM6 -> hexa8 (p7, 8 nodes)` separate; inserting the UM6
  branch BETWEEN the `if(...UM4||UM5...)` header and its body
  empties the UM4/UM5 branch (topology never written,
  corrupted frd element records).
- **Debug builds**: gfortran >= 16 dummy-argument string-length
  checks fire on ccx's C->Fortran string interface
  (`calinput.f` 'output' 0/4, `allocont.f` 'kind1' 0/1) even
  with only `-fcheck=bounds`; do not "fix" those (pre-existing
  upstream interface), compile only the files under test with
  -fcheck instead of the whole program.

## 13. UM7 (continuum shell, MITC4+ assumed membrane)

- **Element**: same 8-node hex as UM6 (24 dofs, 2x2 Gauss x 5 Simpson
  layers, `*DEPVAR 7`, `*USER ELEMENT,TYPE=UM7,...`), but the membrane
  rows (xx, yy, gxy) of the B-matrix are replaced by the MITC4+ assumed
  membrane strain of the mid-surface quad (`um4_center`/`um4_tri_et`/
  `um4_Bm`, u_quad(i) = 0.5*(u_i + u_{i+4})). Transverse shear and
  thickness strain stay compatible. Purely kinematic: the UM6 layered
  3D J2 flow update and exact tangent are reused (`um6_flow_eps`).
- **Files**: `src/um7_sub.f` (um7_bmat_ans, um7_K, um7_fint),
  `src/e_c3d_um7.f`, `src/resultsmech_um7.f`; dispatch in `e_c3d_u.f`,
  `resultsmech_u.f`, `mastruct.c`, `frd.c`, `mafillsmcs.f`.
- **Verified** (local ccx build): Cook N=16 tip uy = 22.5174 (UM6 =
  native C3D8 22.49, C3D8I 22.44, MITC4+ 23.410); uniaxial plastic bar
  RFx = 1.45455 exact; run.py suite green.
- **v1 limits**: plastic convergence on curved membrane at high load
  (B2b, tube torsion) stalls at the yield front (v1 design limit).
  NLGEOM: **TL Green-Lagrange** (E=0.5(F^T F-I), PK2, X0=co, u=v),
  same as native C3D8 — validated vs C3D8 on flat cantilever, 90-deg
  curved arch and 0.75L big rotation (see USER_ELEMENTS_RECAP.md).

## 14. Stress/strain extrapolation to nodes for user elements

One convention for every user element, no per-element hacks:

- **Shells (US45/UM4/UM5)** - `extrapolateshell_us45.f` (frd shell
  path, `extrapolateshell.f` dispatch; mid-surface default in
  `extrapolate_us45.f` for the nodal path): the 12 integration points
  are 3 thickness layers x 4 in-plane Gauss points, ll = k + (ii-1)*4.
  `iflag` selects the layer (SPOS/SMID/SNEG = +1/0/-1); the 4 in-plane
  values are extrapolated bilinearly to the 4 corner nodes with the
  standard ccx coefficients 1/4*(1+sqrt(3)*r)*(1+sqrt(3)*s), clamped
  to the min/max of the layer's Gauss values. `inum` is incremented
  once per node (all 4 nodes of the quad).
- **3D hex user elements (UM6/UM7)** - `extrapolate_um67` (dispatched
  from `extrapolate_u.f` for lakon M6/M7): 20 integration points
  (2x2 in-plane x 5 through thickness, ll=(kgp-1)*5+it, kgp=(ii-1)*2+jj,
  zeta=tl(it)). The 5 layers of each in-plane point are collapsed to
  the bottom/top faces by a linear least-squares fit in zeta (exact for
  fields linear in zeta), then each face is extrapolated bilinearly to
  its 4 corner nodes (nodes 1-4 bottom, 5-8 top) with the same standard
  coefficients and min/max clamp. `inum` incremented once per node.
  Per-point stress/strain are produced by `um6_fint`/`um7_fint`
  (sig20/eps20) and stored by `resultsmech_um6/um7` into stx/eei.
- Verified: uniaxial plastic bar (UM7) nodal SXX = 14.5455 and
  EXX = 0.06 exactly (uniform field), locked in run.py CI cases;
  UM4 frd refs unchanged; US45NL dual-mode suite 22/22.

## 15. State slots (xstate) and no-plastic pitfalls for UM6/UM7

- **xstate layout**: US45 updated-Lagrangian (master PR #2) stores
  the nodal rotation UNIT QUATERNION as xstate(1:4, node, elem) and
  needs `*DEPVAR 4`; UM6/UM7 plasticity stores the 7-component flow
  state per INTEGRATION POINT, xstate(1:7, ip, elem) with
  INTEGRATIONPOINTS=20, and needs `*DEPVAR 7`. Same global array,
  different granularity: the two mechanisms must not be combined in
  one element, and a mixed model needs `*DEPVAR` >= max(4, 7).
- **Segfault fixed** (UM6/UM7 deck with `*DEPVAR` but no `*PLASTIC`):
  two pre-existing bugs, both in the no-plastic path:
  1. `um6_flow_eps` read `nplicon(1,imat)` unconditionally; with
     npmat_=0 the array is a dummy -> out-of-bounds read. Now guarded
     by `npmat_.le.0` (same convention as `um4pl_active`).
  2. `resultsmech_um6/um7` read `xstateini` and wrote `stx`/`eei`
     unconditionally; during the internal-force call (iout=0) those
     may be null/dummy pointers. Now: stini is read only when
     `um4pl_active==1` (else zeroed), and stx/eei are written only
     under `if(iout.gt.0)`, exactly like resultsmech_um4.
  After the fix all no-plastic UM6/UM7 decks run clean (rc=0).

## 16. Loads and rigid-body modes on user-element decks (bitter experience)

- **`*DLOAD` (face pressure) does NOT reach user elements**: a UM6/UM7
  deck loaded with `*DLOAD ... P1` runs to completion with ZERO
  displacements (the face load is silently dropped). Use nodal
  `*CLOAD` with radial components `f*(x/r, y/r)` for pressure on
  cylindrical user-element models (total = p*a*dtheta*t per node,
  split over the z node layers: t/(nz+1) each). Native elements
  (C3D8) can use `*DLOAD INNER, P1, p` on the inner-layer element set.
- **Rigid modes**: a full cylinder with only `uz=0` on the end faces
  is a MECHANISM for UM6/UM7 (displacements ~1e13, or singular matrix).
  Constrain the in-plane rigid modes like the working
  `cylthick_press_um7.inp` deck does (uy=0 on the theta=0 ring,
  ux=0 on the theta=pi/2 ring) or use a quarter model with symmetry.
- **`*BOUNDARY` per-node lines need 4 fields**: `node, firstdof,
  lastdof, value` — a 3-field line `n, 1, -0.0` is read as
  firstdof=1, lastdof=-0.0 and aborts deck reading.
- **Element orientation**: see section 13; detJ must be positive at
  all Gauss points (check with a numpy script, not just element 1).
- **NLGEOM for UM6/UM7** is TL Green-Lagrange via `icora=1`
  (`iperturb(2)=1`): X0=co, u=v in `e_c3d_um6/7` (tangent sees the
  current state because nonlingeo.c sets vold=v before assembly) and
  `resultsmech_um6/7` (u=v). Plastic state stays in xstate(1..7): no
  conflict, no rotation tracking needed in TL mode.

## 17. Plastic + NLGEOM for UM4/UM5 (corotational, flat path)

- `cora_fint` is elastic-only (`K*u` based): routing the plastic
  residual through it is wrong. The plastic+NLGEOM fint is instead
  `fint = Pᵀ (floc_plastic + fgeoN)`, where `floc_plastic` is the
  layered fint (`um4pl_fintgN_flat` / `um4plflow_fintgN_flat`) with the
  Green-Lagrange quadratic membrane correction 1/2 q added to the
  membrane strain, plus elastic shear `Ks*uloc` and the drilling
  penalty, all in the corotational local frame with `uloc` from
  `cora_setup`; `fgeoN` (`cora_fgeoN`) is the `gtᵀ(1/2 amat N)` term
  built from the per-Gauss-point membrane resultants `fngp(3,4)`
  returned by the layered fint; `P` is the projector from
  `cora_projan`. Packaged as `um4pl_fintg_cora` /
  `um4plflow_fintg_cora` (um4pl_sub.f), used by BOTH resultsmech_um4
  (residual) and e_c3d_um4 (tangent).
- Tangent: element-level central FD of that same fint (48 wrapper
  calls) — the analytic `cora_tangenta` with the plastic algorithmic
  Kf is NOT consistent enough (misses the q-plastic coupling) and the
  Newton iteration limit-cycles once plasticity engages.
- Elastic limit of the plastic+NLGEOM path = elastic corotational path
  to 5 digits (verified at sub-yield load).
- Validation vs S8R NLGEOM on the plastic bending strip (L/t=100,
  imposed tip uz): uz=-1.0L mid-uz ratio UM4/S8R 1.0019, UM5/S8R
  1.0010 (tip ux -0.981/-0.982 vs -0.977); uz=-0.8L ratios 1.0093 /
  1.0082. Locked as run.py cases bendpl_nlgeom100/080_*.
- **Limit**: past tip uz ≈ -1.17 L the iteration limit-cycles in the
  rotation dofs (residual floor ~1e-5 vs force scale ~2.5e-5). Root
  cause found by inspecting the deformed mesh (numpy detJ check):
  at that load the strip closes into a self-penetrating loop and the
  elements near the clamp INVERT (deformed detJ < 0, elements 5-8) —
  the plastic return mapping on an inverted element gives a residual
  floor. Not a derivation issue: the GL geometric identity
  dU/du = B^T N + G^T(1/2 amat N) was verified symbolically (sympy,
  residual = float noise ~1e-16) and by FD of the energy (rel 1e-10);
  the FD tangent step size and the drilling-penalty scale (elastic vs
  plastic kdmax, cf. Raasch-hook penalty sensitivity in the DKMQ24 /
  MITC4+ literature) do not change the stall; residual and tangent
  are evaluated at the same state (nonlingeo.c:2483-2509). The
  elastic path tolerates the same inversion and converges to -1.5 L.
  Elastic-based drilling scale kept anyway (more robust per
  literature). Literature reference for this benchmark class:
  Raasch hook / rolled-up cantilever (MITC4+ in geometric NL,
  Kim et al.; DKMQ24, Katili et al.) — those roll up under imposed
  MOMENT, not imposed displacement past loop closure.
- **Warped + plastic + NLGEOM done** (the former guard is removed):
  warped N-variant layered fint (`um4pl_fintgN_warped` /
  `um4plflow_fintgN_warped`) with the GL 1/2 q membrane correction
  rotated into the corotational local frame, packaged as
  `um4pl_fintgN_warped_cora` / `um4plflow_fintgN_warped_cora`
  (cora_setup -> directors rotated by tm -> warped fint ->
  cora_fintp), used by resultsmech_um4 (residual) and e_c3d_um4
  (FD tangent, 48 calls). Validated vs S8R NLGEOM on the plastic
  90-deg arch (sy=20->40, P=-0.2): tip uy S8R -1.11249, UM4 -1.18462
  (6.5%), UM5 -1.18352 (6.4%) — consistent with the ~5% elastic
  warped offset of these decks. Locked as run.py cases
  archpl_nlgeom_*. Deeper plastic flow (sy<=15) stalls in cutbacks
  on the warped geometry (documented v1 design limit, same class as
  the flat uz ~ -1.17 L stall).

## 17b. Classic elastoplastic plate/hook benchmarks (added to run.py)

- Circular plate a=1, t=0.05, E=1000, nu=0.3, J2 sy=100->200 @ ep=0.1,
  uniform load as lumped nodal *CLOAD (*DLOAD does not reach user
  elements). Analytic limit loads (von Mises, small deflection):
  SS q_L=6 M_p/a^2 (P_L=1.1781), clamped q_L=11.257 M_p/a^2
  (P_L=2.2103). At 0.80 P_L (SS): center uz S8R 1.94157, UM4 2.07882
  (+7.1%), UM5 2.04922 (+5.5%). At 0.65 P_L (clamped): S8R 1.22538,
  UM4 1.22594 (+0.04%), UM5 1.21111 (-1.2%). Decks plate_ss_*/plate_cl_*
  (Cartesian mesh clipped to the circle, outer node ring snapped onto
  r=a AND constrained - a jagged boundary with free edge nodes makes
  the plate spuriously soft, e.g. clamped case 3x off elastic
  analytic; that was a model bug, not an element issue).
- Convergence checks on the SS plate (perfect plasticity sy=100,
  N=40 mesh): elastic small load P=0.1 -> uz S8R/UM4 agree within
  ~1% and converge to the analytic w=q a^4(5+nu)/(64D(1+nu))=0.17714
  from above with mesh refinement (+7% at N=52, boundary-limited).
  Imposed center uz, reaction P(uz): S8R/UM4/UM5 within ~1-2% at
  every level (0.614/1.221/1.779/2.298/2.805/3.308 at uz=0.5..3.0);
  at moderate deflection uz~1 the load ~1.21 vs analytic small-defl
  P_L=1.178 (within ~3%; at uz/a~1+ membrane action raises capacity
  above the small-deflection limit load - expected physics, not an
  error). At imposed LOAD = 1.00 P_L with perfect plasticity UM4/UM5
  do not converge (singular tangent at the limit load - consistent
  with the analytic limit load), S8R converges slightly above it.
- Raasch hook elastoplastic (warped plastic path): same hook deck,
  *PLASTIC sy=45->135 @ ep=0.1, tip shear 10 lbf (1 lbf gives only
  ~5 psi, below yield). Tip uy: C3D8I 32.93282, UM4 33.66499,
  UM5 33.64282 (+2.2% vs C3D8I). Deeper plasticity (sy=30) gives
  UM4 40.57 vs C3D8I 33.17 (+22%, deep-flow regime); sy=20 stalls
  (v1 design limit). Decks raaschpl_*.

## 18. Raasch hook benchmark (added to run.py)

Standard benchmark (Raasch 1990 BMW; Knight AIAA-96-1369; Abaqus bmk
2.3.6): curved strip hook, arcs 14 in x 60 deg (clamped end) + 46 in x
150 deg, thickness 2 in, width 20 in, E=3300 psi, nu=0.35, 1 lbf
in-plane shear at the free end; clamp fixes ALL 6 dofs at the root
(zero displacement AND zero rotation, per NASA CR-2006-214281).
Literature tip deflection 4.72-5.03 in (Schoop curved-beam analytic
4.7189 / Wlassow 4.7561 / Knight hybrid-solid 4.9352 / C3D20R
5.02-5.035). Decks: `test/um4/decks/raasch_um4.inp`, `raasch_um5.inp`
(24x4 mesh). Results: UM4=UM5 3.3295 in, mesh-converged (48x8:
3.3409). Native cross-checks on the SAME decks: C3D8I (2 layers
through thickness) 3.2933 -> 3.3268 at 48x8, i.e. UM4/UM5 match the
native incompatible-modes solid within 1%; C3D20R gives 4.26 (24x4x1),
3.79 (48x8x1), 4.30 (24x4x2) — the literature values 4.72-5.03 need
fine meshes (Abaqus used 20x144x2 C3D20R). Native S4R on the same
decks diverges with refinement (5.78 -> 12.7 -> 18.7 in), the
documented shear-flexible failure mode of this benchmark (uncontrolled
transverse shear in twist transfer). Conclusion: on this deck UM4/UM5
behave like the native C3D8I solid, not like the failing shear-flexible
shells; the gap to the literature range is mesh/thickness resolution,
not an element-class bug. Locked as regression cases in run.py.
