# Literature collection: ANS / EAS / incompatible modes for UM7

Date: 2026-12-06. Branch: `vibe/um7-eas-4e9ef1`.
Context: UM6 (continuum-shell user element, plain trilinear hex) membrane-
locks on curved/faceted geometry (Cook N=16: 8.53 vs 22.44 C3D8I / 23.41
MITC4+ — verified independently in `UM6_LOCKING_VERIFICATION.md`). UM7 is
the planned anti-locking extension: **ANS on the membrane/shear strains in
the local shell frame, optionally plus a small EAS set**.

## Foundational: incompatible modes (Wilson/EAS displacement form)

- Wilson, E.L., Taylor, R.L., Doherty, W.P., Ghaboussi, J. (1973).
  "Incompatible displacement models." In *Numerical and Computer Methods in
  Structural Mechanics* (eds. Fenves et al.), Academic Press, pp. 43–57.
  Origin of internal (non-conforming) displacement modes for Q4/hex.
- Taylor, R.L., Beresford, P.J., Wilson, E.L. (1976). "A non-conforming
  element for stress analysis." *Int. J. Numer. Meth. Engng.* 10(6):
  1211–1219. DOI: 10.1002/nme.1620100602. 3D 8-node hex with 9 internal
  modes; constant-strain patch test fix.

## EAS (enhanced assumed strain, Hu–Washizu)

- Simo, J.C., Rifai, M.S. (1990). "A class of mixed assumed strain methods
  and the method of incompatible modes." *Int. J. Numer. Meth. Engng.*
  29(8): 1595–1638. DOI: 10.1002/nme.1620290802. **The** EAS reference;
  incompatible modes as a special case; 3D brick with 9 enhanced modes.
- Simo, J.C., Armero, F. (1992). "Geometrically non-linear enhanced strain
  mixed methods and the method of incompatible modes." *Int. J. Numer.
  Meth. Engng.* 33: 1413–1449. DOI: 10.1002/nme.1620330705. Finite-strain
  EAS via enhanced deformation gradient (relevant if UM7 goes NLgeom).
- Andelfinger, U., Ramm, E. (1993). "EAS-elements for two-dimensional,
  three-dimensional, plate and shell structures and their equivalence to
  HR-elements." *Int. J. Numer. Meth. Engng.* 36(8). DOI:
  10.1002/nme.1620360805. EAS 8-node solid + plate/shell variants.
- Korelc, J., Wriggers, P. (1996). "Improved enhanced strain four node
  element with Taylor expansion of shape functions." *Int. J. Numer. Meth.
  Engng.* 39: 2337–2361. Stabilized EAS Q4 (distortion tolerance).

## ANS / MITC (mixed interpolation of tensorial components)

- Park, K.C., Stanley, G.M. (1986). "A curved C0 shell element based on
  assumed natural-coordinate strains." Lockheed LMSC report LMSC-F035235.
  Origin of the ANS concept.
- Dvorkin, E.N., Bathe, K.J. (1984). "A continuum mechanics based four-node
  shell element for general nonlinear analysis." *Eng. Comput.* 1: 77–88.
- Bathe, K.J., Dvorkin, E.N. (1985). "A four-node plate bending element
  based on Mindlin/Reissner plate theory and a mixed interpolation."
  *Int. J. Numer. Meth. Engng.* 21: 367–383. DOI: 10.1002/nme.1620210213.
  MITC4 — the tying scheme UM4 already uses for transverse shear.
- Bathe, K.J., Dvorkin, E.N. (1986). "A formulation of general shell
  elements — the use of mixed interpolation of tensorial components."
  *Int. J. Numer. Meth. Engng.* 22: 697–722. DOI: 10.1002/nme.1620220312.
  MITC for general shells; basis for ANS membrane interpolation.
- MacNeal, R.H. (1982). "Derivation of element stiffness matrices by
  assumed strain distributions." *Nucl. Eng. Des.* 70: 3–12.

## Solid-shell / 8-node brick with ANS + EAS (closest to UM6/UM7)

- Alves de Sousa, J., Fontes Valente, R.A. (2008). "Enhanced assumed strain
  (EAS) and assumed natural strain (ANS) methods for one-point quadrature
  solid-shell elements." *Int. J. Numer. Meth. Engng.* 75(2): 156–187.
  ANS+EAS combined on 8-node solid-shell.
- Schwarze, C., Reese, S. (2011). Solid-shell with ANS + EAS, reduced
  integration and hourglass control (locking-free 8-node solid-shell
  survey/benchmark).
- Betsch, P., Stein, E. (1995). "An assumed strain approach avoiding
  artificial thickness straining for a non-linear 4-node shell element."
  *Commun. Numer. Meth. Eng.* 11: 899–909. ANS for thickness strain.
- Klinkel, S., Wagner, W. (1997). "A geometrically non-linear brick
  element based on the EAS-method." *Int. J. Numer. Meth. Engng.* 40:
  4529–4545.
- Vu-Quoc, L., Tan, P. (1993-ish): minimal EAS parameter set to pass the
  out-of-plane bending patch test (8-node bricks typically pass the 3D and
  membrane patch test but fail the bending patch test — the exact failure
  mode seen here on Cook).

## What ccx itself ships (in this repo, `src/`)

- `C3D8I` (Bernhardi): 11-node hex, internal modes via `shape8hu.f` —
  Cook N=16 gives 22.44 (the reference used in `README.md`).
- `C3D8R`: reduced-integration variant (`shape8hr.f`).

## Takeaway for the UM7 design

1. Wilson/EAS internal modes alone do **not** unlock the Cook/curved
   membrane case (verified: 8.53 → 9.1). ANS/MITC interpolation of the
   in-plane membrane (and shear) strains in the local shell frame is the
   effective route — same family as UM4's `um4_Bm` / MITC4+.
2. Keep the layered 3D J2 flow-theory update of UM6 untouched; the
   enhancement acts only on the kinematics (B-matrix), so the constitutive
   tangent machinery carries over.
3. Avoid the B-bar route (already tried and removed on UM6: stalls Newton
   at the plastic front, `UM4_CONVENTIONS.md` section 12).
4. Watch hourglassing: EAS/ANS enhancements need the usual stabilization
   if reduced integration is ever introduced; with full 2x2x2 the Wilson
   modes are hourglass-free but insufficient alone.

## 2026-12-06 update (exact equations + solid-specific references)

- Ko, Lee & Bathe 2016 (Comput. Struct. 169): Eq. (15) transport
  ẽ_ij = e_kl (g_i·g~^k)(g_j·g~^l); Eq. (19) assumed membrane strain
  (no rs term). Verified against our um4_tri_et/EAB implementation.
- Ko & Bathe 2018, 3D-MITC8, Comput. Struct. 202, 85-104 — assumed strain
  8-node hex from truss idealization: the principled reference for UM7.
- Ko, Lee & Bathe 2017 (Comput. Struct. 182, 404-418): improved 3D tying
  positions for distorted curved meshes.

## 2026-12-06 update (Unical solid-shell NLGEOM: TL Green-Lagrange suffices for solids)

- Liguori, Zucco, Madeo (2024), IJNME 125(24), "A mixed hexahedral
  solid-shell FE with self-equilibrated isostatic assumed stresses for
  geometrically nonlinear problems": **Total Lagrangian + Green-Lagrange
  strain + 2nd Piola-Kirchhoff stress**, displacement-only (24 dof),
  "eliminating the need for complex finite rotation treatments in large
  displacement problems"; ANS cures trapezoidal locking, mixed/hybrid
  stress cures thickness and shear locking.
- Magisano, Liang, Garcea, Leonetti, Ruess (2018), "An 8-node
  hybrid-stress solid-shell element for geometric nonlinear analysis of
  elastic shells": same recipe — TL, Green-Lagrange, PK2, ANS+HS/EAS.
- Garcea et al. use corotational only for flat *shell* elements
  (MISS-4c) and Koiter post-buckling ROMs, not for 3D solids.

Takeaway for UM7: for the 3D solid, **second-order (Green-Lagrange)
strains in a TL framework are sufficient** — no corotational frame
needed. This validates option B (TL Green-Lagrange) as the UM7 NLGEOM
route; corotational remains relevant only for the 2D shell path
(UM4/UM5/US45).
