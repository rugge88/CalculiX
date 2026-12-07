# Riepilogo S8R (elemento shell nativo ccx) sui 6 benchmark

Tutti i risultati qui sotto sono sul **modello intero senza BC di simmetria**
(metodologia in `README.md`): le prove a quarto/ottavo con simmetria sono
artefatte (drilling libero via knots) e non vanno usate come riferimento.

Build: preset `gnu-lp64`, gcc/gfortran 14 + OpenBLAS + ARPACK + SPOOLES 2.2
(statico), see README.md "Ambiente di esecuzione".

## Tabella riassuntiva

| # | Benchmark | Quantità misurata | S8R ccx (intero) | Riferimento | Errore | Stato |
|---|-----------|-------------------|------------------|-------------|--------|-------|
| 01 | Scordelis-Lo roof (lineare) | w al centro, q=90 | **−0.3018** (24×24) | −0.3024 (MacNeal-Harder) | **0.2%** | ✅ |
| 02 | Pinched hemisphere (NLGEOM) | \|u_A\| a P=2 | **0.0936–0.0941** (n=8/12/16) | 0.0924 (Belytschko/NAFEMS) | **1.3–1.9%** | ✅ |
| 02 | (livello NAFEMS P=100) | u_A | −1.65 (n=16) | −5.90 (Abaqus S4R) | non raggiunto | ⚠️ no arc-length |
| 03 | Hinged cylindrical shell (NLGEOM) | P a w=10.9 mm ≈ 3000 N; curva P–w fino a w=40 (34.7 kN) | convergente n=8/12/16 entro 0.5% | Sze et al. 2004 (Pmax=3000 N) | ✅ ramo pre-limite | ✅ |
| 04 | Pinched cylinder + diaframmi (lineare) | uz al pinch, P=1 | **−1.785e−5** (360°, 16×32) | −1.8248e−5 (MacNeal-Harder) | **2.2%** | ✅ |
| 05 | Curved cantilever (NLGEOM) | \|u\| tip a P=300/450/600 | 33.4 / 47.5 / 59.5 | 40.43 / 48.67 / 53.58 (NAFEMS 3DNLG-5) | 2–18%, invariante alla mesh | ⚠️ partizione 3D diversa |
| 06 | Tubo a momento, collasso plastico | θ tip a M=2000 (elastico) | −0.0122 | −0.00102 (thin-wall) | ~12× soft | ❌ da rifare con C3D8R |

## Dettaglio per benchmark

### 01 — Scordelis-Lo (R=25, 2L=50, 80°, t=0.25, q=90)
- Intero 24×24 S8R: **−0.3018** vs −0.3024 → 0.2%. Stesso risultato con `*DLOAD GRAV`.
- Quarto con simmetria: plateau −0.41 (soft, artefatto BC). S3: −0.39 solo a n=192 (locking). C3D8R/S4R convergono lentamente. UM4 (MITC4+) su quarto: −0.41 (stesso artefatto).

### 02 — Pinched hemisphere (R=10, foro 18°, t=0.04, E=6.825e7)
- Intero, 4 carichi puntuali alternati, vincoli modi rigidi per simmetria/antisimmetria.
- P=2: n=8 → 0.09359, n=12 → 0.09406, n=16 → 0.09415 (rif. 0.0924). Lineare P=1: −0.0468.
- P=100 (NAFEMS): −1.65 vs −5.90 — load control senza arc-length non segue il ramo profondo.
- S3: locking ~99% (inutilizzabile in flessione).

### 03 — Hinged cylindrical shell (R=2540, 2L=508, θ=±0.1, h=12.7, E=3102.75)
- Pannello intero, 4 bordi incernierati (dof 1–3), w prescritto al centro, P=RF3.
- S8R n=16: w=2→726 N, 10→2747 N, 20→6511 N, 30→16167 N, 40→34668 N. P=3000 N a w≈10.9 mm.
- n=8/12/16: |P| a w=40 = 34501/34674/34668 N (entro 0.5%). Curva monotona nel range.
- S3: matrice singolare (meccanismo, no drilling su pannello intero).

### 04 — Pinched cylinder (R=300, L=600, t=3, E=3e6, diaframmi)
- Intero 360° S8R 16×32, P=1 al centro: **−1.785e−5** vs −1.8248e−5 → 2.2%.
- Ottavo con simmetria: −5.8e−5 (~3× soft, artefatto). US45 sullo stesso ottavo: stesso plateau.

### 05 — Curved cantilever (NAFEMS 3DNLG-5, R=100, b=10, t=1, E=1e7, ν=0)
- Incastro totale a θ=0, carico −P in z distribuito al tip. Nessuna simmetria.
- S8R 16×2 ≈ 32×4 (invariante): |u| = 33.37/47.47/59.56 a P=300/450/600 vs rif. 40.43/48.67/53.58.
- Scostamento 2–18%: la geometria piana a corona + carico out-of-plane non riproduce la partizione 3D del riferimento; da rifare con geometria curva 3D se serve il match puntuale.
- S3: lock (~3× rigido). S8R 8×1 diverge (1 elemento in larghezza insufficiente).

### 06 — Tubo sotto momento (3DNLG-8 style, R=5, t=0.5, L=20, σ_y=250)
- Incastro a x=0 (`NFIX, 1, 6`), momento come coppia di forze (dof 6 non funziona su nodi shell).
- S8R elastico: θ = −0.0122 a M=2000 vs −0.00102 teorica → ~12× soft, invariante alla mesh.
- Ipotesi: i dof rotazionali 4–6 dell'incastro non sono effettivi sui nodi shell di questa build.
- Plastico: S8R diverge oltre M≈2000–4000 (NLGEOM+plasticità); S3 plastifica (cerniera).
- **Da rifare con C3D8R solida** (incastro completo) per separare effetto elemento vs effetto vincolo.

## Altri elementi shell (stessi modelli interi, binario master)

| Elemento | 01 (rif −0.3024) | 02 P=2 (rif 0.0924) | 04 (rif −1.8248e−5) | Note |
|---|---|---|---|---|
| S8R | 0.17–0.22% | 1.3–1.9% | 0.12% (24×48) | ✅ migliore dovunque |
| S8 | 0.35% (n=32) | 14.4% (n=16, in conv.) | 21.6% (24×48, in conv.) | ok, più lento di S8R |
| S4R | 77–96% (lock) | ~100% (lock) | 95–99% (lock) | ❌ lock su guscio curvo |
| S4 | — | 24% (n=16) | — | ❌ lock (full integration) |
| S3 | lock/lento | ~99% (lock) | lock | ❌ |
| US45 | 0.40% (n=32) | — | 87–96% (lock, carico puntuale) | ✅ su 01, ❌ su 04 |
| UM4 (MITC4+) | 1.26% (n=32) | — | 2.45% (48×96) | ✅ supera il lock |
| UM6/UM7 | no conv. | singolare | — | ❌ locking/singolare |

Il pattern è coerente (niente "puzza" nei dati): sugli shell curvi funzionano solo
elementi con anti-locking (S8R/S8 a integrazione ridotta, MITC4+, US45 in membrana);
S4/S4R/S3 loccano. S8R è corroborato da elementi indipendenti (US45 0.4% su 01,
UM4 2.45% su 04), quindi i suoi ottimi risultati non sono un artefatto.

## Elementi solidi C3D (1 strato nello spessore, modelli interi)

| Elemento | 01 (rif −0.3024) | 02 P=2 (rif 0.0924) | 04 (rif −1.8248e−5) | Note |
|---|---|---|---|---|
| C3D8 | 15.4% (n=32, conv. lenta) | 97.9–99.5% (lock) | 77–94% (lock) | trilineare, lock a 1 strato |
| C3D8R | 72.5% (n=32, lock) | ~100% (lock) | 95–99% (lock) | 2×2×2 reduced, lock forte a 1 strato |
| C3D8I | 350% (n=32, troppo morbido) | 62→109% (instabile) | 5.7%→118% (instabile) | modi incompatibili non stabili a 1 strato |

Conclusione: con **1 strato nello spessore** i solidi ccx non sono competitivi sui
benchmark shell sottili (R/t=100): lockano o oscillano, e costano il doppio dei nodi.
Piu' strati nello spessore migliorano ma a costo ~n×. S8R (espanso internamente in
C3D8R con knots) resta di gran lunga il migliore.

### Multi-strato (01, gen con `--layers`, spessore completo R±t/2)
| Elemento | strati | n=16 | n=24 | n=48 | S8R rif. n=48 |
|---|---|---|---|---|---|
| C3D8R | 1/2/4 | 95.3/95.3/96.5% | 92.9/93.3/93.9% | 87.8% (l=4) | 0.17% |
| C3D8 | 1/2/4 | 89.9/86.7/84.1% | 83.1/77.6/73.2% | 47.7% (l=4), 56.3% (l=2) | 0.17% |

Piu' strati aiutano lentamente (lock nel piano delle faccette, non nello spessore):
anche a n=48×4 strati C3D8 resta al 48% di errore. Non competitivi con S8R.

## Confronto sullo STESSO problema: S8R vs UM7 vs solidi (modelli interi)

### 01 Scordelis-Lo, rif. −0.3024 — errore % a n=8/16/24/32
| Elemento | n=8 | n=16 | n=24 | n=32 | nota |
|---|---|---|---|---|---|
| **S8R** | 0.22 | 0.21 | 0.19 | **0.17** | ✅ converge subito |
| UM7 (a3568bb) | 84.4 | 57.1 | 19.2 | 27.1 | ❌ non monotono, overshoot a n=32 |
| C3D8 | 84.4 | 58.0 | 23.5 | 15.4 | lock, converge lentamente |
| C3D8R | 95.4 | 86.0 | 80.0 | 72.5 | lock forte (1 strato) |
| C3D8I | 180 | 334 | 348 | 350 | ❌ instabile, troppo morbido |

### 04 Pinched cylinder, rif. −1.8248e−5 — errore % a 8×16 / 16×32 / 24×48
| Elemento | 8×16 | 16×32 | 24×48 | nota |
|---|---|---|---|---|
| **S8R** | 12.4 | 2.20 | **0.12** | ✅ |
| UM7 (a3568bb) | 93.6 | 85.8 | 77.4 | ≈ C3D8, lock residuo |
| C3D8 | 93.5 | 85.8 | 77.5 | lock |
| C3D8R | 99.4 | 98.4 | 95.9 | lock forte |
| C3D8I | 81.8 | 5.7 | 117.8 | ❌ instabile |

Su entrambi i problemi S8R è l'unico che converge al riferimento; UM7 si comporta
come il C3D8 trilineare (ANS di membrana aiuta poco qui) e i solidi a 1 strato lockano.

## Conclusione S8R
S8R nativo di ccx **è affidabile sui gusci curvi in campo elastico e NLGEOM** quando
si usa il modello intero: 01 (0.2%), 02 (1.9%), 03 (curva Sze), 04 (2.2%).
Punti deboli noti: carichi puntuali su singolo nodo a grandi deformazioni (02 a P=100),
S3 locka, incastri rotazionali su nodi shell da verificare (06).

## Riproduzione
```sh
export LD_LIBRARY_PATH=/tmp/ccxdeps/usr/lib/x86_64-linux-gnu:/tmp/ccxdeps/usr/lib/x86_64-linux-gnu/openblas-pthread
CCX=/path/to/CalculiX
cd benchmarks/shells/NN_<nome> && CCX=$CCX python3 run.py
```
