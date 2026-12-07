# SCHEDA 05 — Curved cantilever, transverse end load (NAFEMS 3DNLG-5)

## Definizione
- Piastra a quarto di corona nel piano x-y: centerline R = 100, larghezza radiale b = 10, spessore t = 1; E = 1.0×10⁷, ν = 0
- Incastro totale (dof 1–6) a θ = 0; carico −P in z distribuito sul bordo tip a θ = 90°
- Analisi `*STEP, NLGEOM`, run separate per P
- Riferimento NAFEMS R0024: a P = 300/450/600 → componenti tip ≈ 40.43 / 48.67 / 53.58

## Risultati ccx (|u| al tip, nodo centrale del bordo)
| elemento | mesh | P=300 | P=450 | P=600 |
|---|---|---|---|---|
| S8R | 16×2 | 33.37 | 47.47 | 59.56 |
| S8R | 32×4 | 33.32 | 47.40 | 59.48 |
| S3  | 8×1 | 13.76 | 20.41 | 26.80 |
| NAFEMS | — | 40.43 | 48.67 | 53.58 |

- S8R **invariante al rifinimento** (16×2 ≈ 32×4), scostamento ~2–18% dal riferimento; la direzione dominante è uz (−33 a P=300), le componenti in-plane restano piccole: la geometria qui adottata (corona piana, carico out-of-plane) riproduce l'ordine di grandezza ma non la partizione 3D del riferimento NAFEMS (componente per componente).
- S3 lock-a (fattore ~3 troppo rigido), coerente con il test su piastra piana.
- S8R 8×1 (una fila di elementi in larghezza) diverge: Heartsickness — da usare almeno 2 elementi in larghezza.

Artifacts: `data/results.csv`, `img/curve.png`, `out/*.vtk`.

## Riproduzione
```sh
CCX=/path/to/CalculiX python3 run.py
```
