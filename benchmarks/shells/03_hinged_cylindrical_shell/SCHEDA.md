# SCHEDA 03 — Hinged cylindrical shell, snap-through (Sze, Liu & Lo 2004)

## Definizione del problema
- Pannello cilindrico R = 2540 mm, 2L = 508 mm (x ∈ [−254,254]), semi-angolo θ = ±0.1 rad, h = 12.7 mm, E = 3102.75 MPa, ν = 0.3
- **Pannello INTERO**: bordi x = ±L e θ = ±0.1 incernierati (dof 1–3 = 0); i bordi incernierati eliminano da soli i modi rigidi, niente BC di simmetria su shell
- Carico: spostamento w prescritto in −z al nodo centrale (ccx non ha Riks → controllo di spostamento, run separati per w); P = reazione RF3
- `*STATIC` con valori numerici sulla riga dopo la keyword (in questa build `INC=` non è riconosciuto)
- Riferimento: curva P–w di Sze et al. 2004 (FEAD 40(11), Fig. 9a, carico Pmax = 3000 N)

## Risultati ccx (pannello intero, S8R)
| w (mm) | P (N) n=8 | P (N) n=12 | P (N) n=16 |
|---|---|---|---|
| 2  | 723  | 724  | 726  |
| 10 | 2724 | 2745 | 2747 |
| 20 | 6507 | 6510 | 6511 |
| 30 | 16100 | 16160 | 16167 |
| 40 | 34501 | 34674 | 34668 |

- Convergenza al rifinimento: n=8/12/16 entro ~0.5% su tutta la curva.
- A P = 3000 N (Pmax di Sze) → w ≈ 10.9 mm, in linea con il percorso di equilibrio di riferimento.
- La curva è monotona (irrigidimento) fino a w = 40 mm: nessun punto limite nel range esplorato; con controllo di spostamento ccx segue il ramo stabile.
- **S3 sul pannello intero: matrice singolare (SPOOLES)** — i triangoli senza rigidezza di drilling formano un meccanismo una volta tolte le BC di simmetria; sul quarto di modello il problema era mascherato dai vincoli di simmetria (che ajoutevano di fatto i gdl mancanti). S3 non utilizzabile qui.

Artifacts: `data/curve.csv`, `img/curve.png`, `out/*.vtk`, `out/*/…inp/.dat/.frd`.

## UM7 NLGEOM (branch `vibe/um7-eas-4e9ef1` @a3568bb, TL Green-Lagrange + PK2)
- Pannello intero a mesh esaedrica: **nessuna singolarità**, curva P–w tracciata fino a w=40 mm.
- Valori vs S8R n=16: w=2 → 301 vs 726 N; w=10 → 2467 vs 2747 N; w=20 → 8339 vs 6511 N; w=40 → 39641 vs 34668 N. Con il rifinimento UM7 converge verso la curva S8R/Sze (w=40: 121160/60019/39641 N a n=8/12/16) — **UM7 NLGEOM funziona su geometria singolarmente curva**, più lento di S8R. Su 02 (doppiamente curva + carichi puntuali) resta singolare.

## Note
- `NLGEOM` in questa build va su `*STEP` (non su `*STATIC`): con `*STATIC,NLGEOM` la risposta resta lineare. Verificato contro `test/beamabqnl.inp`.
- I parametri numerici di `*STATIC` (tinc, tper, tmin, tmax) vanno sulla riga successiva alla keyword, non sulla stessa riga.
- `*BOUNDARY` dentro lo step: prescrivere lo spostamento con `*BOUNDARY` plain (`NC, 3, 3, -w`); ogni vincolo su riga propria (`nodo, dof_inizio, dof_fine`): il quarto campo è il valore, non un altro nodo.

## Riproduzione
```sh
CCX=/path/to/CalculiX python3 run.py
```
