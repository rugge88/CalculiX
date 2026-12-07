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
- MITC4 (Kratos/FieldCraft) arriva a −1.80e−5 (1.15%). Modello intero: S8R **−1.8227e−5 a 24×48 (0.12%)** ✅. **US45 sul modello intero NON converge**: −7.3e−7/−1.55e−6/−2.41e−6 a 8×16/16×32/24×48 (87–96% rigido) — con carico puntuale + diaframmi US45 resta lockato; il plateau −5.7e−5 sull'ottavo era invece l'artefatto di simmetria.
- **UM4 = MITC4+ (branch um7-eas) sul modello intero**: −6.997e−6 / −1.368e−5 / −1.603e−5 / −1.702e−5 / −1.780e−5 a 8×16…48×96 → **2.45% a 48×96, convergenza monotona al rif.** ✅ MITC4+ supera il lock (vs US45 bloccato a 87–96%).
- Verifica di consistenza: BC e carico verificati contro la definizione standard (ottavo, quarto di pinch).

## Riproduzione
```sh
CCX=/path/to/CalculiX python3 run.py
```
