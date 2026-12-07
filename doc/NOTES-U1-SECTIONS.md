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

- the consistent `K_g` makes the FE buckling factors converge with
  O(h^2) — from below for pinned-pinned columns, from above for
  cantilevers; with 20 elements the deviation is a few percent
- the discrete spectrum contains extra modes dominated by the
  rotation degrees of freedom (nodal translations zero, internal
  transverse displacement of the interpolated field nonzero); they
  are legitimate eigenpairs of the consistent formulation
- a free rigid-body rotation about the beam axis is a 0/0 direction
  of the eigenproblem (zero stiffness AND zero geometric stiffness)
  and must be removed by fixing dof 4 somewhere; otherwise ARPACK
  may return arbitrary values or fail (`info=-3`)
- buckling of internally expanded elements (B32R beams) does not
  converge in `arpackbu` (all eigenvalues cluster at the shift);
  use plain solids (e.g. C3D8I, `userbeam8`) or the U1 element for
  cross-checks
