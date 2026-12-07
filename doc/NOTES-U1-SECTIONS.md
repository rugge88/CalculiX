# U1 user element: cross-section properties and buckling references

Working notes for the `U1` 3D Timoshenko beam element (user element,
`*BEAM SECTION,SECTION=GENERAL`): how to compute the section
properties entering the input deck, the element-length restriction of
the consistent shape functions, and the analytic references used by
the buckling verification decks (`userbeam7..9`).

## 1. Properties requested by the GENERAL section

```
*BEAM SECTION,ELSET=...,MATERIAL=...,SECTION=GENERAL[,TORSION=<I_T>]
 A, I11, I12, I22, k
 <1-direction vector>
```

- `A` — section area [mm²]
- `I11` — area moment of inertia for **bending in the local
  1-direction** (deflection along the user-specified 1-direction,
  curvature about the local 2-axis)
- `I12` — mixed moment of inertia; must be **0** (the local axes must
  be principal axes of the section; rotate the 1-direction otherwise)
- `I22` — area moment of inertia for bending in the local
  2-direction
- `k` — Timoshenko shear coefficient (shear stiffness `k*G*A`)
- `TORSION=I_T` — Saint-Venant torsion constant (optional; default:
  the polar moment `I_p = I11 + I22`, correct only for circular
  sections)

The polar moment `I_p = I11 + I22` is used for the rotary inertia
(frequency analyses) and, through `TORSION`, optionally for the
torsional stiffness.

## 2. Formulas for common sections

### Rectangle b x h (b along the local 1-direction)

- `A = b*h`
- `I11 = h*b^3/12` (weak plane if b < h)
- `I22 = b*h^3/12`
- `I_p = b*h*(b^2+h^2)/12`
- `k = 10(1+nu)/(12+11*nu)` (0.8497 for nu = 0.3)
- `I_T = beta*h*b^3` with beta from the Saint-Venant table
  (b = short side, h = long side):

| h/b | beta | | h/b | beta |
|-----|------|-|-----|------|
| 1.0 | 0.141 | | 3.0 | 0.263 |
| 1.5 | 0.196 | | 4.0 | 0.281 |
| 2.0 | 0.229 | | 5.0 | 0.291 |
| 2.5 | 0.249 | | 10  | 0.313 |
|     |       | | inf | 1/3   |

- `C_w = 0` (rectangle: no warping)

### Doubly symmetric I / H section (flanges b x t_f, web h_w x t_w)

- `A = 2*b*t_f + h_w*t_w`
- strong axis (through the flange centroids, along the web):
  `I = 2*[b*t_f^3/12 + b*t_f*((h_w+t_f)/2)^2] + t_w*h_w^3/12`
- weak axis: `I = 2*(t_f*b^3/12) + h_w*t_w^3/12`
- `I_T = (1/3)*sum(b_i*t_i^3)` over the three rectangles
  (thin-walled open section)
- `C_w = t_f*b^3*(h_w+t_f)^2/24` — **not modeled by U1**; keep the
  column long enough that `E*C_w*pi^2/L^2 << G*I_T` or expect the
  torsional response to be too soft
- shear coefficient: `k ~ A_web/A` for bending in the plane of the web

### Cruciform section (4 arms b x t)

- `A = 4*b*t`
- `I11 = I22 = 2*(t*b^3/12 + b*t*(t/2+b/2)^2) + 2*(b*t^3/12)`
- `I_T = (1/3)*4*b*t^3`
- `C_w = 0` (exact): the classical no-warping torsional buckling
  formula is exact for this section
- `k ~ 1.0`

### Closed thin-walled tube

- `I_T = 4*A_m^2 / closed_integral(ds/t)` (Bredt), `A_m` the area
  enclosed by the profile midline
- `k ~ 2` for a thin circular tube

## 3. Element length restriction

The consistent shape functions of the element (the fields used for
the strain recovery and the geometric stiffness) contain the
parameter

```
alpha = 12*E*I/(k*G*A*h^2)     (h = element length)
```

and degenerate for `alpha >= 1` (`1/(1-alpha)` changes sign). Keep the
element length above `sqrt(12*E*I/(k*G*A))` for **both** bending
planes, i.e. size the mesh after the LARGER of `I11`, `I22`.

## 4. Buckling references (*BUCKLE)

The geometric (initial stress) stiffness assembled by the element is

```
K_g = int N (g_v g_v^T + g_w g_w^T) dx        (flexural, von Karman)
    + int N*(I_p/A) g_phi g_phi^T dx          (Wagner, torsional)
```

with `N` the axial force of the reference (buckling) load state,
`g_v`/`g_w` the exact derivatives of the consistent transverse
displacement fields and `g_phi` the twist gradient. Analytic
references for the decks:

- Euler column, pinned-pinned: `P_cr = pi^2*E*I/L^2`;
  cantilever: `P_cr = pi^2*E*I/(4*L^2)`
- Timoshenko correction (small for slender columns):
  `P_T = P_E/(1 + P_E/(k*G*A))`
- Torsional buckling (doubly symmetric section, load through the
  centroid):
  `P_t = (G*I_T + E*C_w*pi^2/L^2)*A/I_p`;
  without warping stiffness (`C_w = 0`): `P_t = G*I_T*A/I_p`,
  independent of the wave number
- Without the Wagner term there is NO torsional buckling mode at
  all; the cruciform deck (`userbeam9`) validates it exactly.

Numerical behavior to expect in the decks:

- with the objective rotation-field `K_g` (section 6) the first
  buckling factors are within fractions of a percent of the Euler
  values already at 20 elements (e.g. `userbeam7`: 4.3202 vs
  4.318 analytic)
- the discrete spectrum contains extra modes dominated by the
  rotation degrees of freedom (nodal translations zero); they are
  legitimate eigenpairs of the chosen geometric stiffness
- a free rigid-body rotation about the beam axis is a 0/0 direction
  of the eigenproblem (zero stiffness AND zero geometric stiffness)
  and must be removed by fixing dof 4 somewhere; otherwise ARPACK
  may return arbitrary values or fail (`info=-3`)
- buckling of internally expanded elements (B32R beams) does not
  converge in `arpackbu` (all eigenvalues cluster at the shift);
  use plain solids (e.g. C3D8I, `userbeam8`) or the U1 element for
  cross-checks

## 6. Geometrically nonlinear statics (NLGEOM): corotational U1

`*STATIC,NLGEOM` uses an element-independent corotational
formulation (Rankin/Brogan type, as in `cora2d.f` for shells),
implemented in `src/cora1d.f` for the two-node U1 element:

- **frame**: `e1` along the deformed chord; `e2` the projection of
  the mean-rotated section 1-direction
  `nbar = exp((th1+th2)/2 ^) n1` onto the plane orthogonal to the
  chord; `e3 = e1 x e2`. The mean-rotation frame filters rigid body
  rotations exactly (objectivity) while keeping the relative
  torsion as a physical local rotation.
- **local dofs**: `u_loc` from the projector `P = du_loc/du`
  (analytic Jacobians, exact SO(3) chains; rigid motions give
  `u_loc = 0`).
- **internal force**: `f = P^T (K_loc u_loc + f_geo)` with `K_loc`
  the (constant) Luo stiffness and `f_geo` the exact gradient of
  the local von Kaerman energy
  `U_geo = 1/2 Int E A [(eps + q/2)^2 - eps^2] dx
  + 1/2 Int E I_p (eps + q/2) phi'^2 dx`,
  `q = v'^2 + w'^2`.
- **transverse slope field**: the LINEAR interpolation of the local
  section rotations. The slope of the consistent displacement field
  of the linear path is an auxiliary construction (its end slopes
  are not physical: for a pure bending arc it gives `v'(0) = -3*th`
  instead of `-th`); using it destroys the exact cancellation of
  the chord foreshortening `-th^2/6 + 1/2<v'^2> = O(th^4)` and the
  roll-up test closes at half the curvature. See
  `test/sympy_u1_corotational.py`, block C.
- **local geometric stiffness**: `cora_kgloc_u1`, the exact
  Hessian of `U_geo` (no finite differences), verified symbolically
  against the sympy Hessian (`sympy_u1_corotational.py`, block C2).
- **tangent**: currently consistent by exact central differences of
  `cora_fint_u1` (the local geometric part is analytic).

The same objective slope field is used by the `*BUCKLE` geometric
stiffness (`e_c3d_u1.f`), so the linearized and the fully nonlinear
geometric terms are consistent.

### Verification

`test/sympy_u1_corotational.py` (needs `sympy`) verifies
symbolically:

- A)  the analytic position Jacobians of the frame axes,
- A2) the analytic theta Jacobians of the frame (mean rotation),
- B)  the SO(3) chains behind the exact rotation blocks
  (`ni = J_l(om)^-1 J_l(th)`, `ai = J_r(om)^-1`),
- C)  objectivity of the transverse slope field choice (exact
  `O(th^2)` cancellation for the circular arc; the consistent
  displacement slope fails it),
- C2) that the implemented `f_geo` is the exact gradient and the
  implemented `K_g` the exact Hessian of `U_geo`.

`test/userbeam10.inp` (roll-up) validates the full chain in the
solver: cantilever, 20 elements, end moment `M = 2*pi*E*I11/L`;
the beam rolls up into a closed circle, the tip returns to the
clamp (displacements ~ 0) with tip rotation `2*pi` (analytic),
reproduced by the committed reference `userbeam10.dat.ref`.
