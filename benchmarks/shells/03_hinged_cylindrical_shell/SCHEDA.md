# SCHEDA 03 — Hinged cylindrical shell, snap-through (Sze, Liu & Lo 2004)

## Definizione del problema
- Pannello cilindrico R = 2540 mm, 2L = 508 mm (L = 254), semi-angolo θ = 0.1 rad, h = 12.7 mm, E = 3102.75 MPa, ν = 0.3
- Quarto di modello; bordi x = L e θ = 0.1 incernierati (dof 1–3 = 0), simmetria ux = 0 a x = 0 e uy = 0 a θ = 0
- Carico: spostamento w prescritto in −z al nodo centrale (ccx non ha Riks → controllo di spostamento, run separate per w); P = reazione RF3
- Riferimento: curva P–w di Sze et al. 2004 (Fig. 9b / Tabella 9a, Pmax = 3000 N)

## Risultati ccx (estratto S8R n=16)
| w (mm) | 10 | 20 | 30 | 40 | 60 |
|---|---|---|---|---|---|
| \|P\| (N) | 230 | 695 | 2224 | 5617 | 21096 |

- S8R vs S3 (n=8/16/32): accordo entro ~2–4% su tutta la curva.
- La curva è non lineare (irrigidimento) e monotona nel range w ∈ [2,60] mm: a P = 3000 N → w ≈ 31 mm. Nessun punto limite attraversa nel range esplorato; ccx senza arc-length non può seguire il ramo post-limite con load control.

Artifacts: `data/curve.csv`, `img/curve.png`, `out/*.vtk`.

## Note
- `NLGEOM` in questa build va messo su `*STEP` (non su `*STATIC`): con `*STATIC,NLGEOM` la risposta resta lineare (1 iterazione). Verificato contro `test/beamabqnl.inp`.
- `*BOUNDARY, OP=NEW` dentro lo step azzera i vincoli precedenti: prescrivere lo spostamento con `*BOUNDARY` plain (`NC, 3, 3, -w`).

## Riproduzione
```sh
CCX=/path/to/CalculiX python3 run.py
```
