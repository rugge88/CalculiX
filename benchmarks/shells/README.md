# Shell benchmark suite (CalculiX ccx, standard shell elements)

Confronto tra codici FEM su benchmark classici di gusci con non linearità
geometrica e/o plasticità, eseguiti con gli elementi shell standard di
CalculiX (`S3`, `S6`, `S8`, `S8R`). Nessuno di questi benchmark esiste già
in `test/` (verificato: i test `shell*.inp` sono casi generici, non
benchmark nominativi).

Ogni cartella `NN_<nome>/` contiene:

- `gen.py` — generatore del deck `.inp` (mesh parametriche, tipo elemento)
- `run.sh` — esegue ccx su tutte le varianti di mesh/elemento
- `post.py` — legge i `.dat`, produce `data/*.csv` e `img/*.png`
- `SCHEDA.md` — scheda del benchmark: geometria, carichi, risultati attesi
  di letteratura, résultats ccx, convergenza, note su eventuali scostamenti

## Lista completa dei benchmark

| # | Benchmark | Tipo | Elemento ccx | Riferimento letterario | Stato |
|---|-----------|------|--------------|------------------------|-------|
| 01 | Scordelis-Lo roof | lineare | S8/S8R/S3 | MacNeal & Harder 1985, w = -0.3024 | done: intero S8R = -0.3018 (0.2%), US45 = -0.3012 (0.4%); quarto con simmetrie soft per BC knots |
| 02 | Pinched hemisphere (foro 18°) | NLGEOM | S8R/S8/S3 | Belytschko/NAFEMS 3DNLG-9, 0.0924 a P=2 | done: modello intero S8R = 0.0941 a P=2 (1.9%); S3 locking ~99% |
| 03 | Hinged cylindrical shell (snap-through) | NLGEOM | S8R | Sze, Liu & Lo 2004, Pmax=3000 N | done: pannello intero S8R, P=3000 N a w≈10.9 mm; S3 matrice singolare |
| 04 | Pinched cylinder (diaframmi) | lineare | S8R/S8/S3 | MacNeal-Harder, -1.8248e-5 | done: intero S8R = -1.8227e-5 a 24x48 (0.12%); US45 intero non converge (lock); ottavo soft |
| 05 | Curved cantilever, end load | NLGEOM | S8R/S3 | NAFEMS 3DNLG-5, 40.43 a P=300 | done (S8R ~10-18% off, mesh-invariante; S3 lock) |
| 06 | Straight pipe, pure bending collapse | plasticità + NLGEOM | S8R/S3 | NAFEMS 3DNLG-8, M_p=4σR²t | done (parziale: soft 12x, diverge in plastico) |

## Riepilogo S8R
Vedi `S8R_RIEPILOGO.md` per la tabella consolidata di S8R su tutti i benchmark
(modello intero): 01 → 0.2%, 02 → 1.9%, 03 → curva Sze, 04 → 2.2%.
UM4=MITC4+ (branch `vibe/um7-eas-4e9ef1`) supera il lock: 01 intero 1.26% a n=32, 04 intero 2.45% a 48×96 (convergenza monotona). UM6/UM7 testati sul modello intero di 01:
non convergono al rif. (locking residuo su guscio curvo) — vedi SCHEDA 01.

## Finding principale (aggiornato)
Gli elementi shell standard di ccx (S8R) **funzionano correttamente sui gusci curvi se il modello non usa piani di simmetria**: Scordelis-Lo intero −0.3018 (0.2%), cilindro pinched intero −1.785e−5 (2.2%), semisfera pinched intera 0.0941 a P=2 (1.9% vs rif. 0.0924), pannello cilindrico incernierato intero (P=3000 N a w≈10.9 mm, curva Sze). La softness osservata sui modelli a quarto/ottavo è un artefatto delle BC di simmetria su shell (rotazioni via knots non frenate), non del drilling DOF.

## Metodologia / lezioni apprese (vincolanti per i próximos run)
1. **Mai BC di simmetria su shell in ccx**: usare il modello intero con vincoli dei soli modi rigidi. Su modelli a simmetria le rotazioni (drilling via knots) restano libere → risposta sistematicamente morbida.
2. **`*BOUNDARY`: un vincolo per riga** (`nodo, dof_inizio, dof_fine[, valore]`). Il quarto campo è il *valore* dello spostamento, non un altro nodo: più coppie sulla stessa riga prescrivono spostamenti enormi (causa radice di softness apparente in run precedenti).
3. **`*STATIC`: i valori numerici (tinc, tper, tmin, tmax) vanno sulla riga dopo la keyword**, non sulla stessa riga; `INC=` non è riconosciuto in questa build. `NLGEOM` va su `*STEP`.
4. **Modello intero a corpo libero** (carico auto-equilibrato): vincolare solo componenti nulle per simmetria/antisimmetria (reazioni nulle), es. semisfera: uy=0 su φ=0/180, ux=0 su φ=90/270, uz=0 su φ=45/135.
5. **S3 su pannelli interi con bordi incernierati**: matrice singolare (meccanismo senza rigidezza di drilling) — evitarlo o usare S8R.
6. **Confronti con la letteratura**: usare la convenzione di carico del riferimento (es. semisfera: P=2 → 0.0924 in convenzione Belytschko, NON P=100; P=100 → −5.90 in convenzione NAFEMS/Abaqus).

## CI

Il workflow `.github/workflows/shell-benchmarks.yml` builda ccx (micromamba + SPOOLES,
come `us45nl-tests.yml`) ed esegue `ci_check.py`: 01 e 04 lineari (S8R intero) e 02 a P=2
contro i riferimenti con tolleranza (1% / 2.5% / 3%).

## Ambiente di esecuzione

ccx compilato in user-space (branch `vibe/shell-benchmarks-03071a`):
toolchain gcc/gfortran 14 + OpenBLAS + ARPACK + SPOOLES 2.2 (statico),
build CMake preset `gnu-lp64`. Il percorso `micro.mamba.pm`/`conda.anaconda.org`
non è raggiungibile dalla sandbox, quindi la toolchain è stata assemblata via
`apt-get download` + estrazione locale in `/tmp/ccxdeps` (vedi
`BUILD_MICROMAMBA.md` nei branch `vibe/*` per la variante micromamba).

Per eseguire:

```sh
export LD_LIBRARY_PATH=/tmp/ccxdeps/usr/lib/x86_64-linux-gnu:/tmp/ccxdeps/usr/lib/x86_64-linux-gnu/openblas-pthread
CCX=/workspace/github__rugge88__calculix/build/gnu-lp64/CalculiX
cd benchmarks/shells/01_scordelis_lo && ./run.sh && python3 post.py
```
