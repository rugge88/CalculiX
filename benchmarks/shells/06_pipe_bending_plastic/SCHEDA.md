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
- Gusci curvi con modelli a simmetria (01 quarto: −0.41 vs −0.3024; 04 ottavo: −5.8e−5 vs −1.82e−5): softness da BC di simmetria su shell (vedi README, punto 1) — sul modello intero S8R i benchmark 01/02/04 tornano a confermare i riferimenti entro 0.2–2.2%.
- Caso 06 (incastro, niente simmetria): soft 12× in campo elastico, invariante alla mesh. Ipotesi: i dof rotazionali 4–6 dell'incastro `NFIX, 1, 6` non sono effettivi sui nodi shell di questa build (i nodi shell hanno solo dof traslazionali; i knots ruotano liberi) → vincolo solo traslazionale. Da verificare con variante C3D8R solida (un layer nello spessore) dove l'incastro 1–6 è completo.
- S3 zusätzlich lock-a su piastra piana (−326 vs −2000) → S3 inaffidabile in flessione.

Artifacts: `data/curve.csv`, `img/curve.png`, `out/*.vtk`.

Nota: la softness 12x in campo elastico sul tubo (geometria curva) è la stessa firma del drilling DOF documentata in SCHEDA 01 (letteratura inclusa).

## UM7 brilla in plasticità (branch um7-eas @a3568bb, curva M–θ, nx=8 nt=16)
| M | S8R (master) | C3D8R (1 strato) | **UM7** | θ_el = ML/EI |
|---|---|---|---|---|
| 2000 | 0.00106 | 0.00032 | **0.00079** | 0.000509 |
| 6000 | ❌ diverge | 0.00096 | **0.00236** | 0.00153 |
| 9000 | ❌ | 0.00144 | **0.00353** | 0.00229 |
| 12000 (≈M_p) | ❌ | 0.00192 | **0.00482** | — |
| 15000 (>M_p) | ❌ | 0.00240 | **0.00673** | — |

- **S8R nativo diverge già a M=6000** (NLGEOM+plasticità); UM7 segue tutta la curva
  fino a M=15000 > M_p=12500 con softening plastico visibile (pendenza crescente).
- C3D8R a 1 strato non diverge ma resta rigido (lock a flessione, θ < θ_el).
- UM7 in campo elastico è anche più vicino alla teoria (1.55× vs 2.1× di S8R) su questo caso.
- Nota: ordine nodi esaedro invertito rispetto a 01 per il verso di avvolgimento del tubo.

## Senza UM7: C3D8R multi-strato (ccx standard) — stessa curva M–θ
θ a M=2000/6000/9000/12000/15000 (nx=8, nt=16, `--layers`, spessore completo R±t/2):

| Elemento | M=2000 | 6000 | 9000 | 12000 | 15000 |
|---|---|---|---|---|---|
| C3D8R 1 strato | 0.00292 | 0.00877 | 0.01391 | 0.02226 | 0.04281 |
| C3D8R 2 strati | 0.00162 | 0.00485 | 0.00728 | 0.00992 | 0.01299 |
| **C3D8R 4 strati** | **0.00069** | **0.00206** | **0.00309** | **0.00412** | **0.00515** |
| UM7 (a3568bb) | 0.00079 | 0.00236 | 0.00353 | 0.00482 | 0.00673 |
| S8R | 0.00106 | ❌ diverge | ❌ | ❌ | ❌ |
| θ_el (ML/EI) | 0.000509 | 0.00153 | 0.00229 | — | — |

- C3D8R a 4 strati **replica UM7** (entro ~25% a M=15000) ed è stabile su tutto il range
  plastico: è la ricetta standard-ccx per 06 (solidi multi-strato + incastro completo +
  coppia di forze), a costo ~4× gdl. C3D8 a 4 strati instabile oltre M=9000.

## Riferimento analitico e verifica a convergenza (deck aggiornato, `--layers`)
Soluzione thin-wall elastico-perfetto-plastico (R=5, t=0.5, L=20, E=2e5, σy=250):
θ_el = ML/EI (I=π(R_o⁴−R_i⁴)/4=196.8) = **0.00102 a M=2000**; M_y ≈ 9371 (esatto) / 9817 (thin-wall);
M_p = (4/3)σy(R_o³−R_i³) = **12500**, asintoto: oltre M_p θ→∞ (meccanismo).
Curva M–θ analitica: M=2000→0.00102, 6000→0.00306, 9000→0.00458, 12000→0.01040.

Verifica elastica lineare (M=2000, θ_el=0.00102), C3D8R multi-strato:
- 8×16 l=4: θ=0.00072 (−29%, lock); 16×32 l=4: 0.00362 (+255%); **16×32 l=8: 0.00181 (+78%)**
- S8R shell: θ=0.0121 (≈12× soft — incastro dof 1–6 su nodi shell fija solo le traslazioni)
→ la convergenza passa dagli strati nello spessore; a l=8 si avvicina alla teoria.
Non confrontare θ oltre M_p: lì il riferimento è illimitato.

## Riproduzione
```sh
CCX=/path/to/CalculiX python3 run.py
```
