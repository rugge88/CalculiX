# UM6 membrane locking — independent numerical verification

Date: 2026-12-06. Branch: `vibe/um7-eas-4e9ef1` (base: `vibe/mitc4-plus-83b6ba`).

## What was verified

The membrane locking of UM6 documented in `README.md` ("Documented
limitations (v1)") and pinned by the regression case in `run.py`
(`Cook N=16 tip uy (UM6, trilinear lock)` = 8.5327) was reproduced
**independently of ccx**, with a from-scratch Python assembly of the plain
8-node trilinear hexahedron (the UM6 displacement formulation: 3 dof/node,
full 3D elasticity, 2x2x2 Gauss) on the exact deck `decks/cook_um6_n16.inp`
(578 nodes, 256 hexes, one layer z in [-0.5, 0.5], E=1, nu=1/3, unit tip
shear; tip metric = mid-height loaded node on the right edge, same rule as
`run.py::cook_tip_node`).

Script: `verify_um6_locking.py` (needs only numpy/scipy):

```sh
python3 test/um4/verify_um6_locking.py
```

## Results (Cook's membrane, N=16, tip uy)

| formulation | tip uy | note |
|---|---|---|
| plain trilinear hex (= UM6 v1) | **8.5327** | exact match with the `run.py` regression lock |
| + 3 Wilson modes (xi*eta, eta*zeta, zeta*xi), statically condensed | 9.1223 | |
| + 6 Wilson modes (+ 1-xi^2, 1-eta^2, 1-zeta^2) | 9.2278 | |
| + in-plane xi*eta mode only | 9.0351 | |
| native ccx C3D8I (incompatible modes) | 22.44 | reference from `README.md` |
| MITC4+ shell (UM4) at N=16 | 23.410 | reference from `README.md` |
| converged reference | 23.9642 | Ko/Lee/Bathe 2016 |

## Interpretation

- The locking is **confirmed**: the displacement-only trilinear hex gives
  8.53 vs ~23 expected — a factor ~2.7 too stiff at N=16.
- Classic Wilson incompatible modes give only a **marginal** improvement
  (9.1–9.2). They cure parallelogram (skew) distortion, not the
  trapezoidal / membrane-curvature locking that dominates the Cook panel
  and faceted curved shells (the B2b cylinder at 32x8x4 is ~5x stiff, see
  `UM4_CONVENTIONS.md` section 12). A naive 9-mode Taylor set made the
  condensed element unstable at 2x2x2 quadrature (singular internal block),
  so raw EAS modes are not a drop-in fix here either.
- The fix that actually reaches the ~22–23 range is **ANS** (assumed
  natural strain / MITC-type interpolation of the membrane and shear
  strains in the local shell frame) — this is what ccx's own C3D8I and the
  MITC4+ UM4 shell effectively do. See `UM7_ANS_EAS_LITERATURE.md`.

## Consequence for UM7

UM7 (UM6 + anti-locking) should target **ANS on the in-plane membrane and
transverse-shear strains in the local shell frame** (optionally plus a
small EAS set for the bending/curvature state), not plain Wilson modes.
The B-bar route was already tried on UM6 and removed (it degrades Newton
convergence at the elastic-plastic front — see `UM4_CONVENTIONS.md`).
