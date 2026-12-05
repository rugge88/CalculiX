# User-space build of CalculiX (no root required)

This note describes how to build and run `ccx` (CalculiX CrunchiX) entirely in
user space, without root permissions, using **micromamba** for the toolchain
(gfortran, LAPACK, ARPACK) and a locally compiled **SPOOLES 2.2**.

It is meant for quick development iterations and for running the test suite in
`test/`.

## 1. Toolchain via micromamba

```sh
mkdir -p $HOME/mm
cd $HOME/mm
wget https://micro.mamba.pm/api/micromamba/linux-64/latest -O mm.tar.bz2
tar -xjf mm.tar.bz2 bin/micromamba   # or extract with python bz2/tarfile

export MAMBA_ROOT_PREFIX=$HOME/mm/root
./bin/micromamba create -y -p $HOME/mm/env -c conda-forge gfortran make
./bin/micromamba install -y -p $HOME/mm/env -c conda-forge lapack blas arpack

export PATH=$HOME/mm/env/bin:$PATH
```

## 2. SPOOLES 2.2 (static library)

SPOOLES 2.2 is 1998 C code: silence modern gcc errors with `-std=gnu89 -w`.

```sh
mkdir -p $HOME/deps && cd $HOME/deps
wget https://www.netlib.org/linalg/spooles/spooles.2.2.tgz
tar -xzf spooles.2.2.tgz          # extracts into the current directory
sed -i 's|CC = .*|CC = gcc|' Make.inc
sed -i 's|OPTLEVEL = .*|OPTLEVEL = -O -w -std=gnu89|' Make.inc
make -j4 lib                      # produces ./spooles.a
```

## 3. Configure and build CalculiX with CMake

```sh
cd <calculix-repo>
FC=gfortran CC=gcc cmake -B build \
  -DSPOOLES_LIBRARY_DIR=$HOME/deps/spooles.a \
  -DSPOOLES_INCLUDE_DIR=$HOME/deps \
  -DARPACK_LIBRARY_DIR=$HOME/mm/env/lib/libarpack.so \
  -DCMAKE_BUILD_TYPE=Release
cmake --build build -j$(nproc)
```

The executable is `build/CalculiX` (equivalent to `ccx`).

Notes:

- `CMakeLists.txt` globs `src/*.f`, so newly added Fortran files are picked
  up automatically (for the classic Makefile build, add the file to
  `src/Makefile.inc`).
- If CMake does not pick up ARPACK through `-DARPACK_LIBRARY_DIR`, check the
  `ARPACK_ROOT` cache variable of `cmake/FindARPACK.cmake`.

## 4. Run the regression test suite

The test cases live in `test/` (`.inp` files with `.dat.ref`/`.frd.ref`
reference results). Two scripts run them automatically (see `test/README`):

```sh
cd test
./compare        # serial
./compare_par    # parallel
```

Both produce an `error*` file listing differences from the reference results.
For a single case, run the solver directly and diff manually:

```sh
cp test/achtel2.inp /tmp/t1/ && cd /tmp/t1
/path/to/build/CalculiX achtel2
diff achtel2.dat /path/to/repo/test/achtel2.dat.ref
```

## 5. Quick element development loop

After editing files in `src/`:

```sh
cmake --build build -j$(nproc) 2>&1 | tail -5
```

and re-run the relevant `test/` case or your own benchmark deck. For the
`UM4` element (MITC4+ shell) an input deck needs:

```
*USER ELEMENT, TYPE=UM4, NODES=4, MAXDOF=6, INTEGRATIONPOINTS=12
*ELEMENT, TYPE=UM4, ELSET=ESHELl
1, 1, 2, 3, 4
*USER SECTION, ELSET=ESHELl, MATERIAL=EL, CONSTANTS=1
0.01
```

Note: user shell elements take their thickness from `*USER SECTION`
(one data constant, `CONSTANTS=1`), not from `*SHELL SECTION`, and must
declare `INTEGRATIONPOINTS=12` (4 in-plane x 3 through-thickness, as
used by the stress postprocessing routines).

(the label `UM4` is dispatched like the existing user elements `US3`/`US45`:
generic input parsing via `*USER ELEMENT`, hardcoded dispatch in
`e_c3d_u.f`, `resultsmech_u.f`, `extrapolate_u.f`, `extrapolateshell.f`,
`frd.c`, `mafillsmcs.f`).
