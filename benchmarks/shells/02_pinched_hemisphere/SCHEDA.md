# SCHEDA 02 — Pinched hemisphere (NAFEMS 3DNLG-9 / Belytschko, NLGEOM)

## Definizione del problema
- Semisfera R = 10 con foro di 18° al polo, t = 0.04, E = 6.825×10⁷, ν = 0.3
- Modello INTERO (4 carichi puntuali radiali alternati sull'equatore a φ=0,90,180,270°)
- Vincoli dei soli modi rigidi imponendo componenti nulle per simmetria/antisimmetria
  (uy=0 su φ=0/180, ux=0 su φ=90/270, uz=0 su φ=45/135): reazioni nulle, niente irrigidimento
- Analisi: `*STATIC` con incremento iniziale 0.05 (valori numerici sulla riga dopo la keyword),
  run separati per livello di carico (load control, ccx non ha arc-length)

## Riferimenti
- **P = 2 per punto**: |u_radiale| in A = **0.0924** (Belytschko et al. 1985; MITC3+/MITC4+; Kratos)
- Livelli NAFEMS 3DNLG-9 (Abaqus S4R, P per punto): P=40 → A=−3.26, B=2.32; P=60 → A=−4.34, B=2.82; P=100 → A=−5.90, B=3.41

## Risultati ccx (modello intero, ux_A / uy_B)
| elemento | n | P=2 (|ux_A|, rif 0.0924) | errore | P=100 (rif NAFEMS −5.90 / 3.41) |
|---|---|---|---|---|
| S8R | 8  | 0.09359 | 1.28% | −1.586 / 1.181 |
| S8R | 12 | 0.09406 | 1.80% | −1.629 / 1.196 |
| S8R | 16 | 0.09415 | 1.89% | −1.648 / 1.204 |
| S3  | 8  | 0.00018 | ~100% (locking) | −0.0088 / 0.0088 |
| S3  | 12 | 0.00037 | ~100% | −0.0186 / 0.0186 |
| S3  | 16 | 0.00064 | ~99%  | −0.0319 / 0.0319 |

Linear S8R n=16 a P=1: ux_A = −0.0468 (coerente con il rif. 0.0924 a P=2 in regime quasi-lineare).

Artifacts: `data/curves.csv`, `img/curve.png`, `out/*.vtk`, `out/*/…inp/.dat/.frd`.

## Analisi
- **S8R sul modello intero riproduce il benchmark: 0.0936–0.0941 a P=2, errore 1.3–1.9%**, stabile al rifinimento n=8→16. È il risultato atteso per un buon elemento shell a 8 nodi.
- **S3 è inutilizzabile qui**: locking di membrana in flessione (errore ~99%); il triangolo a 3 nodi non rappresenta la curvatura.
- Ai livelli NAFEMS profondi (P=40…100, spostamenti ~0.5·R) il load control di ccx con S8R converge a valori inferiori al riferimento Abaqus (−1.65 vs −5.90 a P=100): il percorso nonlinear a grandi deformazioni non è riprodotto senza arc-length; il metric standard P=2 resta pero' centrato.
- **Causa radice storica della "softness"** (run precedenti su quarto di modello): (1) righe `*BOUNDARY` malformate con più coppie nodo-dof sulla stessa riga — in ccx il quarto campo è il valore dello spostamento, non un altro nodo, quindi venivano prescritti spostamenti enormi; (2) quarto di modello con BC di simmetria solo traslazionali: su shell ccx i gradi rotazionali (drilling) restano liberi → softness. Il modello intero con vincoli di simmetria consistenti elimina entrambi i problemi.

## Nota UM6/UM7 (branch `vibe/um7-eas-4e9ef1`)
- @`4392c70`: UM7/UM6 non avevano NLGEOM (no-op per user element). @**`a3568bb`** (aggiornato): UM7/UM6 hanno **NLGEOM Total-Lagrange Green-Lagrange + PK2** (commit a50ded1/d7974b9, stessa route di C3D8 nativo; validato sul branch con sweep large-rotation vs C3D8).
- Su questo modello intero a mesh esaedrica la matrice resta **singolare** (SPOOLES) a n=8 e n=16 anche con il TL — modo a energia zero su geometria doppiamente curva con carichi puntuali. Su 01 (lineare) UM7 invariato a a3568bb (−0.2444 a n=24, no regression). Non utilizzabili su 02.

## Riproduzione
```sh
CCX=/path/to/CalculiX python3 run.py
```
