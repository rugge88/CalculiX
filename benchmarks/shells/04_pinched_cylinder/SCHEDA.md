# SCHEDA 04 — Pinched cylinder con diaframmi (MacNeal-Harder, lineare)

## Definizione
- Cilindro R = 300, L = 600, t = 3, E = 3×10⁶, ν = 0.3; ottavo di modello (x ∈ [0,300], φ ∈ [0,90°])
- Vincoli: diaframma a x = 300 (uy = uz = 0); simmetrie ux = 0 (x=0), uy = 0 (φ=0), uz = 0 (φ=90°)
- Carico: −0.25 in z al nodo (x=0, φ=0) (quarto del pinch unitario)
- Riferimento: u_z = **−1.8248×10⁻⁵** (Belytschko et al. 1985 / MacNeal-Harder 1985)

## Risultati ccx (uz al nodo caricato)
| elemento | n=8 | n=16 | n=32 | n=64 |
|---|---|---|---|---|
| S8R | −6.165e−5 | −6.097e−5 | −5.921e−5 | −5.796e−5 |
| S8  | −4.293e−5 | −5.698e−5 | −5.772e−5 | −5.724e−5 |
| S3  | −3.539e−5 | −4.978e−5 | −5.310e−5 | −5.301e−5 |
| US45 (user shell, master) | −3.701e−5 | −5.024e−5 | −5.482e−5 | −5.672e−5 |

Artifacts: `data/convergence.csv`, `img/convergence.png`, `out/*.vtk`.

## Analisi
- Modello a **ottavo con simmetrie**: ≈ −5.3…−5.8×10⁻⁵ (~3× il rif). Modello **intero 360°** (S8R 16×32, carico P=1 al centro): **−1.785e−5 vs −1.8248e−5 (2.2%)** ✅ — la causa non è il drilling ma le BC di simmetria su shell ccx (vedi SCHEDA 01, causa radice verificata).
- MITC4 (Kratos/FieldCraft) arriva a −1.80e−5 (1.15%); ccx S8R/S8/S3/US45 non raggiungono il riferimento con mesh fino a 64×64 — US45 converge allo stesso plateau soft (−5.7e−5) di S8R: vedi sezione letteratura in SCHEDA 01.
- Verifica di consistenza: BC e carico verificati contro la definizione standard (ottavo, quarto di pinch).

## Riproduzione
```sh
CCX=/path/to/CalculiX python3 run.py
```
