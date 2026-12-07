# U1 fiber plasticity: evaluation and benchmark plan

Working plan for extending the `U1` corotational Timoshenko beam
element with cross-section fiber plasticity, covering static,
implicit-dynamic and (subject to a feasibility gate) explicit-dynamic
analysis. The benchmarks below are chosen and frozen **before** any
implementation starts; references are generated with OpenSees
(`forceBeamColumn`, corotational, Gauss-Lobatto, fiber sections).

## 1. Design evaluation (what the literature says)

Three formulation families exist for distributed-plasticity fiber
beams: displacement-based (DB), force-based/flexibility (FB) and
mixed (2/3-field, Hellinger-Reissner).

- **Static implicit**: FB and mixed are the literature standard
  (Spacone-Filippou-Taylor; Alemdar & White 2005; Saritas & Filippou).
  Exact internal equilibrium (constant N, linear M) gives one
  element per member with Gauss-Lobatto sections at the ends; no
  shear locking. DB fiber elements work but need several elements
  per member to resolve plastic hinges.
- **Implicit dynamics**: same ranking; FB/mixed state determination
  is iterative per Newton iteration, which costs, but converges.
- **Explicit dynamics**: literature and production codes
  (Gendy & Ayoub; LS-DYNA Hughes-Liu/Belytschko corotational beams)
  are essentially unanimous: displacement-based corotational with
  lumped mass. A mixed/FB element requires internal equilibrium
  iterations every step, which defeats the purpose of explicit.

### What OpenSees does (verified with openseespy 3.8.0)

- `element = transformation x integration x section` composition;
  the geometric transformation (`Corotational`) is fully decoupled
  from the element formulation and from the section — same
  architecture as our corotational U1 (frame/projector/tangent are
  kinematics-only and untouched by plasticity).
- `forceBeamColumn` + **Gauss-Lobatto** is the default for
  distributed plasticity; `dispBeamColumn` (2-point Gauss) is kept
  for simple cases.
- `Fiber` section: **uniaxial fibers plus a separate `-GJ` torsion
  term** — torsion stays decoupled from the fibers (no warping
  stress from uniaxial fiber laws). We adopt the same convention.
- Dynamics: **implicit only** (Newmark, HHT, generalized-alpha).
  No production explicit fiber element. OpenSees is therefore the
  reference for L2 benchmarks, not for explicit ones.
- Force-based elements with strain-softening require regularization
  (Scott et al.) — out of scope here (phase 1 is steel-type EPP /
  hardening, no softening).

### Chosen strategy (two phases, both reuse the corotational frame)

- **Phase 1 — U1 corotational DB element with fiber sections**,
  covering static, implicit dynamics and explicit dynamics. In the
  corotational format `f = P^T r_loc(u_loc)` and
  `K = P^T K_loc,tan P + H`, plasticity only replaces the local
  engine (`kloc_u1` -> fiber-integrated section stiffness and
  resisting forces); the projector, geometric terms and analytic
  tangent of curvature H are unchanged. State per fiber per
  integration point via `xstate` (the US45 mechanism already exists
  in the dispatcher). Lumped mass for explicit.
- **Phase 2 (only if needed) — mixed/FB variant** for
  one-element-per-member statics. Reuses the corotational frame and
  the phase-1 fiber sections. Not for explicit.

### Known caveats to address during implementation

1. The geometric stiffness `K_g`/`f_geo` was derived (sympy) as the
   exact Hessian of the geometric energy with elastic EA/EI
   coefficients; with plasticity these coefficients must be replaced
   by the current section resultants/tangent — to be redone with the
   same exact-derivation method, not by ad-hoc edits.
2. Torsion stays elastic St-Venant (declared limitation).
3. The explicit path of CalculiX must be confirmed to call user
   elements at all (gate B3.1).

## 2. Benchmark suite (frozen before implementation)

### L0 — section level (numerical unit tests, not decks)

- **B0.1** Moment-curvature of a rectangular EPP section:
  bilinear response, `M_y = sigma_y * W`, `M_p = 1.5 * M_y`,
  zero hardening slope past yield. Tolerance 1e-6.
- **B0.2** Exact N-M interaction surface of the rectangular EPP
  section (closed form), sampled on a grid. Tolerance 1e-6.

### L1 — static implicit (ccx decks vs analytic + OpenSees)

- **B1.1** Cantilever, tip load, EPP: `P_y = M_y/L`,
  `P_p = M_p/L`, plateau. DB mesh-refinement study with
  n = 2/4/8/16 elements converging monotonically to the OpenSees
  FB single-element (Lobatto 5) result. Key benchmark: prices the
  DB formulation in elements per member.
- **B1.2** Cantilever, end moment: all sections yield
  simultaneously — sensitive to the axial quadrature rule.
- **B1.3** Column under constant axial force + end moment:
  first yield exactly on the B0.2 interaction surface.
- **B1.4** Cyclic displacement history +/- 3 * v_y, 3 cycles:
  cycle closure, no numerical stress drift, dissipated energy
  within 1% of OpenSees under the same history.
- **B1.5** NLGEOM + plasticity: end moment = 1.2 * M_p produces a
  base plastic hinge and rigid-mechanism rotation at ~constant
  M_p (tests the coupling with the corotational frame);
  cross-check against a refined ccx shell model with *PLASTIC
  (von Mises), as done for the elastic case.

### L2 — implicit dynamics

- **B2.1** Elasto-plastic SDOF (tip mass, half-sine pulse):
  peak displacement and residual displacement vs the analytic EPP
  SDOF solution and vs OpenSees (Newmark).
- **B2.2** Regression: the fiber element must reproduce the
  current elastic U1 in dynamic analysis while sigma < sigma_y
  (protects against regressions of the elastic path).

### L3 — explicit dynamics

- **B3.1 (gate — do this first)**: minimal `*DYNAMIC,EXPLICIT`
  deck with a U1 element to confirm that the explicit path of
  CalculiX calls user elements. If it fails, explicit support is
  de-scoped or requires core work; the rest of the plan is
  unaffected.
- **B3.2** B2.1 repeated with `*DYNAMIC,EXPLICIT` (lumped mass,
  stable time increment), compared against the implicit result and
  the analytic solution.
- **B3.3** Energy balance: kinetic + internal + external work
  approximately constant (`ENER` output).

### Global acceptance criteria

- Quadratic Newton convergence (typically <= 6 iterations) with the
  consistent fiber tangent.
- Relative tolerances 1e-4 against the references.
- OpenSees references are frozen as `.dat.ref`-style files;
  openseespy is a local development tool, not a CI dependency.

## 3. Execution order

1. **B3.1** explicit-path gate (minimal effort, decides scope).
2. **L0** fiber section routine + B0.1, B0.2.
3. Phase-1 element: fiber sections integrated along the axis
   (Gauss-Lobatto, with plain Gauss as an option for comparison),
   `xstate` storage, consistent local tangent; benchmarks B1.1-B1.5.
4. Dynamics: consistent mass reuse (B2.1, B2.2), then explicit
   (B3.2, B3.3) if the gate passed.
5. Phase 2 (mixed/FB) only if the one-element-per-member use case
   justifies it.
