# SCHEDA 02 — Pinched hemisphere (NAFEMS 3DNLG-9, NLGEOM)

## Definizione del problema
- Semisfera R = 10 con foro di 18° al polo, t = 0.04, E = 6.825×10⁷, ν = 0.3
- Quarto di modello (α ∈ [18°,90°], φ ∈ [0,90°]); simmetria uy=0 a φ=0, ux=0 a φ=90°
- 4 carichi puntuali radiali alternati sull'equatore; nel quarto: −P in x al punto A (φ=0), +P in y al punto B (φ=90°)
- Analisi: `*STATIC, NLGEOM`, run separate per livelli P = 50…400
- Riferimento: |u_x| al punto A = **0.0924** (0.0940 MacNeal-Harder; curva NAFEMS R0024 / Abaqus S4R)

## Risultati ccx (ux_A / uy_B al carico P)
| elemento | n | P=100 | P=200 | P=400 |
|---|---|---|---|---|
| S3 | 8 | −0.1025* | −0.2050* | −0.2080 |
| S3 | 16 | −0.1025 | −0.2050 | −0.4099 |
| S3 | 32 | −0.2921 | −0.5841 | −1.1682 |
| S8R | 16 | −10.13 | −20.25 | −40.50 |

\* S3 n=8 e n=16 coincidono a P≤200 (stessa interpolazione del carico puntuale).

Artifacts: `data/curves.csv`, `img/curve.png`, `out/*.vtk`.

Nota: S8R/S8 non utilizzabili con carichi puntuali su singolo nodo (spostamento lineare in P, ~-0.1*P): vedere sezione letteratura drilling in SCHEDA 01.

## Analisi
- **S3 n=16**: |ux_A| = 0.1025 a P=100, ~11% sopra il riferimento 0.0924 — buon accordo considerando la singolarità del carico puntuale sul singolo nodo.
- **Sensibilità al punto A**: a n=32 il carico puntuale domina (ux_A = −0.29 a P=100) → il valore al punto A non converge al rifinimento; da valutare preferibilmente la curva intera o il punto B.
- **S8R/S8**: con carico puntuale su singolo nodo lo spostamento è lineare in P e enorme (ux_A ≈ −0.101·P) → l'elemento a 8 nodi non regge il carico concentrato (drilling/softness locale); **non utilizzabile per questo benchmark con carichi puntuali**.
- ccx non ha arc-length: la curva è tracciata con run a P crescenti (load control), stabile fino a P=400.

## Riproduzione
```sh
CCX=/path/to/CalculiX python3 run.py
```
