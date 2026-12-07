# SCHEDA 01 — Scordelis-Lo roof (lineare)

## Definizione del problema
- Geometria: segmento cilindrico R = 25, lunghezza 2L = 50, angolo 80° (±40°), spessore t = 0.25; modello di un quarto per simmetria (x ∈ [0,25], θ ∈ [0,40°])
- Materiale: E = 4.32×10⁸, ν = 0
- Carichi: peso proprio q = 90 per unità di area in −z (forze nodali equivalenti, carico totale verificato = q·A_quarto)
- Vincoli: diaframma a x = 0: uy = uz = 0 (dof 2,3); simmetria a x = 25: ux = 0; simmetria alla cresta θ = 0: uy = 0; bordo a θ = 40° libero
- Quantità di interesse: uz al punto medio del bordo libero (nodo d'uscita)
- Riferimento: **uz = −0.3024** (MacNeal & Harder 1985; Abaqus S4R/S8R → −0.30202/−0.30203; COMSOL −0.302)

## Risultati ccx (elementi shell standard)
| elemento | n=8 | n=16 | n=32 | n=64 | n=192 |
|---|---|---|---|---|---|
| S8R | −0.4241 | −0.4193 | −0.4148 | −0.4123 | — |
| S8  | −0.4176 | −0.4162 | −0.4134 | −0.4119 | — |
| S3  | −0.0428 | −0.0757 | −0.1526 | −0.2693 | −0.3851 |
| US45 (user shell, master) | −0.3914 | −0.4072 | −0.4106 | −0.4117 | — |
| C3D8R (solid-shell, 1 strato) | −0.0265 | −0.0583 | −0.1620 | −0.7681 | — |
| S4R | −0.0220 | −0.0417 | −0.1595 | −0.4542 | — |
| UM4 = MITC4+ (branch vibe/um7-eas-4e9ef1) | −0.3895 | −0.4026 | −0.4070 | −0.4088 | — |

Nota su UM6/UM7 (continuum-shell 8 nodi, branch `vibe/um7-eas-4e9ef1` @4392c70): il commit `0de07fd` fixa il segfault senza *PLASTIC e la suite propria del branch (`test/um4/run.py`) passa 49/49. **Rilanciati sul modello INTERO** (bcx um7-eas, w al bordo libero medio, rif. −0.3024): S8R n=24/n=48 = −0.3018/−0.3019 (0.2%); **UM6: −0.0836/−0.2314/−0.5784 a n=12/24/48; UM7 (membrana MITC4+): −0.0845/−0.2444/−0.6980** — gli elementi user non convergono al riferimento con la mesh (sottostimano a mesh coarse, superano a n=48): locking residuo su geometria curva a faccette (coerente con le note del branch: UM6 membrane-locks / shear-locks in flessione, UM7 eredita il limite). La divergenza sul quarto (−0.076…−1.183) era in parte artefatto delle BC di simmetria, ma il problema dell'elemento resta anche sul modello intero. UM6/UM7 documentati ma esclusi dai run standard.

Artifacts: `data/convergence.csv`, `img/convergence.png`, `out/*.vtk` (mesh + campo DISP in formato VTK, leggibile da qualsiasi postprocessore).

## Analisi — CAUSA RADICE (verificata sperimentalmente)
- Modello a **quarto con piani di simmetria**: plateau −0.41. Modello **intero senza simmetrie** (24×24 S8R): **−0.3018 vs −0.3024 (0.2%)** ✅. Stesso risultato con carico `*DLOAD GRAV` (−0.4193 sul quarto = −0.4193 con CLOAD): non è il carico.
- Causa: in ccx gli shell S4/S8/S8R sono espansi in solidi (C3D8I/C3D8R) con rotazioni realizzate via knots/MPC; `*BOUNDARY` sui nodi shell fija solo le traslazioni, le rotazioni dei knots sui piani di simmetria restano libere → modi spurî soft. Aggiungere vincoli rotazionali (dof 4/5) sui piani di simmetria peggiora (−0.054, over-constraint dei knots). **Regola pratica: su shell ccx modellare a geometria intera, senza piani di simmetria.**
- Conseguenza: il "drilling soft" attribuito agli elementi era in realtà artefatto delle BC di simmetria. Stesso fenomeno sul caso 04 (cilindro intero: −1.785e−5 vs rif −1.8248e−5, 2.2% ✅; ottavo con simmetrie: −5.8e−5).
- **S3** converge lentamente e in modo non monotono verso valori più alti del riferimento (−0.385 a n=192); resta lo scostamento maggiore a mesh fini.
- Verifica di consistenza fatta: carico totale = q·A, modello semi-intero senza simmetria in x dà −0.4019 (coerente col quarto); modo rigido in z eliminato con uy=uz=0 ai diaframmi.
- Variante **UM4 = MITC4+ (branch um7-eas) sul modello INTERO**: −0.2676/−0.2913/−0.2966/−0.2986 a n=8/16/24/32 (1.26% a n=32, in convergenza) ✅ — la membrana assumed-strain MITC4+ non locka.
- Variante **US45 sul modello INTERO** (user shell corotazionale con 6 gdl reali per nodo, in master): **converge al riferimento** — −0.2683/−0.2941/−0.2994/−0.3012 a n=8/16/24/32 (0.40% a n=32) ✅. Il plateau soft −0.41 era solo l'artefatto delle BC di simmetria (gli user element non sono espansi in solidi, quindi non soffrono il drilling via knots). C3D8R (1 strato) lock-a e non converge.
- Conclusione aggiornata: su modello intero S8R e US45 raggiungono −0.3024 entro 0.2–0.4%; gli shell ccx S4/S8/S8R sono espansi in solidi con rotazioni via knots/MPC (doc/NOTES-US45-COROTATIONAL.md).

## Letteratura sul drilling DOF (contesto del finding)
- ARUP/LS-DYNA technical note 2013: gli shell standard non hanno rigidezza nel drilling DOF; su topologie curve la rotazione crea flessione negli elementi vicini, su quelle piane resta un modo singolare (si penalizza con DRCM). Stessa firma del nostro plateau.
- hao94588/scordelis-lo (README pubblico): senza irrigidimento drilling il tetto dà 0.46–0.50 invece di 0.3024, senza convergenza al rifinimento.
- Hughes & Brezzi, *On drilling degrees of freedom* (1989); review membrane element con drilling DOF (rigidezza fittizia/penalty, Allman). NASA CR-192816 valida un elemento hybrid con drilling DOF proprio sullo Scordelis-Lo.
- Gli elementi degenerati/continuo genuinamente curvi (Ahmad et al. 1970) non hanno drilling DOF indipendente (rotazioni dai gradienti nello spessore): per questo MITC4+ e Abaqus S4R/S8R danno −0.302/−0.3020. In ccx S4/S8/S8R sono espansi in solidi con rotazioni via knots/MPC (doc/NOTES-US45-COROTATIONAL.md), da cui l'accoppiamento debole del drilling.

## Riproduzione
```sh
CCX=/path/to/CalculiX python3 run.py
```
