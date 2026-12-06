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
| 01 | Scordelis-Lo roof | lineare | S8/S8R/S3 | MacNeal & Harder 1985, w = -0.3024 | pending |
| 02 | Pinched hemisphere (foro 18°) | NLGEOM | S8R/S8/S3 | NAFEMS 3DNLG-9 (R0024) | pending |
| 03 | Hinged cylindrical shell (snap-through) | NLGEOM | S8R/S3 | Sze, Liu & Lo 2004 | pending |
| 04 | Open cylinder radial pull / pinched cylinder | NLGEOM | S8R/S3 | Sze, Liu & Lo 2004 | pending |
| 05 | Curved cantilever, end load | NLGEOM | S8R (shell) | NAFEMS 3DNLG-5 | pending |
| 06 | Straight pipe, pure bending collapse | plasticità + NLGEOM | S8R | NAFEMS 3DNLG-8 | pending |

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
