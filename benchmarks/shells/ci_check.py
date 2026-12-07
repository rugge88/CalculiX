#!/usr/bin/env python3
"""CI check rapido per la suite shell benchmark.

Esegue con $CCX i casi veloci (01, 04 lineari; 02 a P=2) e verifica i
risultati contro i riferimenti di letteratura entro tolleranza.

Uso: CCX=/path/to/CalculiX python3 ci_check.py
Esce con rc!=0 se un test fallisce o supera la tolleranza.
"""
import importlib.util
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
CCX = os.environ.get("CCX", "CalculiX")


def load_gen(name):
    spec = importlib.util.spec_from_file_location(
        "gen_" + name, os.path.join(HERE, name, "gen.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def last_uz(dat, node):
    txt = open(dat).read()
    blocks = re.findall(r"displacements \(vx,vy,vz\) for set \S+ and time\s+\S+\n(.*?)(?=\n\n|\Z)",
                        txt, re.S)
    for line in blocks[-1].splitlines():
        p = line.split()
        if len(p) == 4 and int(p[0]) == node:
            return float(p[3])
    raise RuntimeError("nodo %d non trovato in %s" % (node, dat))


def run(name, txt, workdir):
    os.makedirs(workdir, exist_ok=True)
    inp = os.path.join(workdir, name + ".inp")
    open(inp, "w").write(txt)
    r = subprocess.run([CCX, name], cwd=workdir, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError("ccx fallito: %s" % name)
    return os.path.join(workdir, name + ".dat")


def main():
    tmp = tempfile.mkdtemp(prefix="shellbench_ci_")
    results = []

    # 01 Scordelis-Lo, modello intero, rif -0.3024 (tol 1%)
    gen1 = load_gen("01_scordelis_lo")
    for n in (16, 24):
        txt, node = gen1.build(n, "S8R", "full")
        dat = run("sl_s8r_n%d" % n, txt, os.path.join(tmp, "b01_n%d" % n))
        uz = last_uz(dat, node)
        err = abs(uz + 0.3024) / 0.3024 * 100
        results.append(("01 S8R n=%d" % n, uz, -0.3024, err, 1.0))

    # 04 pinched cylinder, modello intero, rif -1.8248e-5 (tol 2%)
    gen4 = load_gen("04_pinched_cylinder")
    for nx, nt in ((16, 32), (24, 48)):
        txt, nload = gen4.build(nx, nt, "S8R", 1.0)
        dat = run("cyl_s8r_%dx%d" % (nx, nt), txt, os.path.join(tmp, "b04_%dx%d" % (nx, nt)))
        uz = last_uz(dat, nload)
        err = abs(uz + 1.8248e-5) / 1.8248e-5 * 100
        results.append(("04 S8R %dx%d" % (nx, nt), uz, -1.8248e-5, err, 2.5))

    # 02 hemisphere P=2, rif |ux_A| = 0.0924 (tol 3%)
    gen2 = load_gen("02_pinched_hemisphere")
    sys.path.insert(0, os.path.join(HERE, "common"))
    import ccxout
    txt, nA, nB = gen2.build(16, "S8R", 2.0)
    dat = run("hemi_s8r_n16_p2", txt, os.path.join(tmp, "b02"))
    d = ccxout.dat_disp_last(dat)
    ux = abs(d[nA][0])
    err = abs(ux - 0.0924) / 0.0924 * 100
    results.append(("02 S8R n=16 P=2", ux, 0.0924, err, 3.0))

    ok = True
    for name, val, ref, err, tol in results:
        status = "OK" if err <= tol else "FAIL"
        if err > tol:
            ok = False
        print("%-18s val=%.6E rif=%.6E err=%.2f%% (tol %.1f%%) %s" % (name, val, ref, err, tol, status))
    print("CI shell benchmarks:", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
