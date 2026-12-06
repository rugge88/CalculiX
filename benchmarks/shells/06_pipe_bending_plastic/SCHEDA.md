# SCHEDA 06 — Tubo sotto momento flettente, collasso plastico (3DNLG-8 style)

## Definizione
- Tubo R = 5, t = 0.5, L = 20, E = 2×10⁵, ν = 0.3, plasticità perfetta σ_y = 250
- Incastro a x = 0 (dof 1–6); momento M about z al tip come coppia di forze F_z = M·y/Σy²
- Analisi `*STEP, NLGEOM` + `*PLASTIC`, run separate per M
- Riferimenti thin-wall: M_y = σ_y π R² t = 9817, M_p = 4 σ_y R² t = 12500; θ_el = M L/(E I), I = π R³ t

## Risultati ccx (rotazione tip θ a M = 2000, elastico)
| elemento | mesh | θ (FE) | θ teorica | rapporto |
|---|---|---|---|---|
| S8R | 8×16 | −0.01217 | −0.00102 | ~12× too soft |
| S8R | 16×24 | −0.01226 | −0.00102 | ~12× too soft (invariante alla mesh) |
| S3  | 8×16 | −0.00442 | −0.00102 | ~4× too soft |

- S3 plastifica: θ = −0.217 a M = 6000 (hinge in forming). S8R diverge ("increment size smaller than minimum") oltre M ≈ 2000–4000 con NLGEOM+plasticità.
- Il momento come `*CLOAD` sul dof 6 non funziona in ccx (usermpc senza MPC) → si applica come coppia di forze.

## Analisi della softness (condivisa con i casi 01/04)
- Piastra piana S8R: w = −1967 vs −2000 teorica (1.6%) → ccx corretto su geometria piana.
- Gusci curvi (01: −0.41 vs −0.3024; 04: −5.8e−5 vs −1.82e−5; 06: 12× in campo elastico): **sistematicamente troppo morbidi, invariante al rifinimento** → firma del grado di libertà di drilling a rigidezza nulla su geometria curva (stesso fenomeno documentato per LS-DYNA senza DRCPSID: 0.46–0.50 su Scordelis-Lo). Gli elementi standard ccx (S3/S6/S8/S8R) condividono la formulazione degenerata senza rigidezza di drilling.
- S3 zusätzlich lock-a su piastra piana (−326 vs −2000) → S3 inaffidabile in flessione.

Artifacts: `data/curve.csv`, `img/curve.png`, `out/*.vtk`.

Nota: la softness 12x in campo elastico sul tubo (geometria curva) è la stessa firma del drilling DOF documentata in SCHEDA 01 (letteratura inclusa).

## Riproduzione
```sh
CCX=/path/to/CalculiX python3 run.py
```
