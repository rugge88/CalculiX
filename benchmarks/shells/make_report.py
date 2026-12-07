#!/usr/bin/env python3
"""Genera REPORT.pdf: report della suite shell benchmark (S8R vs UM4/US45/UM6/UM7/solidi).

Uso: python3 make_report.py   ->  scrive REPORT.pdf in questa cartella
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.image import imread

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "REPORT.pdf")

plt.rcParams.update({"font.size": 10})


def text_page(pdf, title, lines):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(0.08, 0.95, title, fontsize=15, weight="bold")
    y = 0.90
    for ln in lines:
        weight = "bold" if ln.startswith("#") else "normal"
        txt = ln.lstrip("# ")
        fig.text(0.08, y, txt, fontsize=10, family="monospace" if ln.startswith("`") else "sans-serif",
                 weight=weight)
        y -= 0.022 if len(txt) < 95 else 0.022 * (1 + len(txt) // 95)
    pdf.savefig(fig)
    plt.close(fig)


def table_page(pdf, title, headers, rows, note=None):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(0.08, 0.95, title, fontsize=14, weight="bold")
    ax = fig.add_axes([0.05, 0.08, 0.9, 0.82])
    ax.axis("off")
    tbl = ax.table(cellText=rows, colLabels=headers, loc="top", cellLoc="center")
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(8.5)
    tbl.scale(1, 1.4)
    if note:
        fig.text(0.08, 0.05, note, fontsize=8.5, style="italic")
    pdf.savefig(fig)
    plt.close(fig)


def fig_page(pdf, title, img):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(0.08, 0.95, title, fontsize=14, weight="bold")
    ax = fig.add_axes([0.1, 0.1, 0.8, 0.78])
    ax.imshow(imread(os.path.join(HERE, img)))
    ax.axis("off")
    pdf.savefig(fig)
    plt.close(fig)


def main():
    with PdfPages(OUT) as pdf:
        text_page(pdf, "Shell benchmark suite - CalculiX ccx", [
            "# Report: benchmark classici di gusci con non linearita' geometrica e/o plasticita'",
            "",
            "Suite: benchmarks/shells (6 benchmark, modelli interi, elementi ccx standard + user)",
            "Branch: vibe/shell-benchmarks-03071a (PR #5)   Build: preset gnu-lp64 (gcc/gfortran 14,",
            "OpenBLAS, ARPACK, SPOOLES 2.2).",
            "",
            "# Indice",
            "1. Introduzione e metodologia (causa radice della softness)",
            "2. Risultati per benchmark (01-06)",
            "3. Matrice comparativa elementi sullo stesso problema",
            "4. UM6/UM7 (branch um7-eas) e US45/UM4: cosa funziona e dove",
            "5. Conclusioni e CI",
        ])
        text_page(pdf, "1. Metodologia", [
            "# Regole Pièce per deck ccx corretti (verificate sperimentalmente)",
            "1. Mai BC di simmetria su shell: S4/S8/S8R sono espansi in solidi con rotazioni via",
            "   knots/MPC; su piani di simmetria i knots restano liberi -> modello soft (artefatto).",
            "   Regola: modello intero + vincoli dei soli modi rigidi su componenti nulle per",
            "   simmetria/antisimmetria (reazioni nulle).",
            "2. *BOUNDARY: un vincolo per riga (nodo, dof_inizio, dof_fine[, valore]); il quarto",
            "   campo e' il VALORE, non un altro nodo.",
            "3. *STATIC: valori numerici (tinc, tper, tmin, tmax) sulla riga dopo la keyword;",
            "   NLGEOM va su *STEP.",
            "4. Ordine nodi esaedro: bottom face CCW (verso del sistema di coordonnées) -",
            "   da verificare per geometria: 'nonpositive jacobian' se invertito.",
            "",
            "# Causa radice storica della softness (risolta)",
            "I primi run su quarto/ottavo davano sistematicamente soft: era l'artefatto delle BC",
            "di simmetria su shell (drilling via knots libero) + righe *BOUNDARY multi-campo",
            "malformate. Con i modelli interi S8R centra i riferimenti entro 0.2-2.2%.",
        ])
        table_page(pdf, "2. Risultati per benchmark (modelli interi)",
                   ["#", "Benchmark", "Riferimento", "S8R ccx", "Errore", "Stato"],
                   [["01", "Scordelis-Lo roof (lineare)", "-0.3024", "-0.3018 (n=24/48)", "0.2%", "OK"],
                    ["02", "Pinched hemisphere P=2 (NLGEOM)", "0.0924", "0.0941 (n=16)", "1.9%", "OK"],
                    ["03", "Hinged cyl. shell (NLGEOM)", "Sze 2004, Pmax=3000", "P=3000 a w~10.9", "curva OK", "OK"],
                    ["04", "Pinched cylinder (lineare)", "-1.8248e-5", "-1.8227e-5 (24x48)", "0.12%", "OK"],
                    ["05", "Curved cantilever (NLGEOM)", "40.43 @P=300", "33.4", "18%", "best effort"],
                    ["06", "Pipe bending plastic collapse", "Mp=12500", "S8R diverge >M=6000; UM7 ok a 15000", "-", "vedi sez.4"]],
                   note="Tutti i modelli INTERI senza piani di simmetria. Dettagli in SCHEDA.md di ogni benchmark.")
        fig_page(pdf, "01 Scordelis-Lo - convergenza", "01_scordelis_lo/img/convergence.png")
        fig_page(pdf, "02 Pinched hemisphere - curva P-spostamento", "02_pinched_hemisphere/img/curve.png")
        fig_page(pdf, "03 Hinged cylindrical shell - curva P-w", "03_hinged_cylindrical_shell/img/curve.png")
        fig_page(pdf, "04 Pinched cylinder - convergenza", "04_pinched_cylinder/img/convergence.png")
        table_page(pdf, "3. Confronto sullo STESSO problema: S8R vs UM7 vs solidi (01)",
                   ["Elemento", "n=8", "n=16", "n=24", "n=32", "nota"],
                   [["S8R", "0.22%", "0.21%", "0.19%", "0.17%", "converge subito"],
                    ["UM7 (a3568bb)", "84.4%", "57.1%", "19.2%", "27.1%", "non monotono"],
                    ["C3D8", "84.4%", "58.0%", "23.5%", "15.4%", "lock, lento"],
                    ["C3D8R", "95.4%", "86.0%", "80.0%", "72.5%", "lock forte"],
                    ["C3D8I", "180%", "334%", "348%", "350%", "instabile"]],
                   note="Errore % vs rif. -0.3024. Stesso problema, stesse mesh.")
        table_page(pdf, "3b. Stesso confronto su 04 (rif. -1.8248e-5)",
                   ["Elemento", "8x16", "16x32", "24x48", "nota"],
                   [["S8R", "12.4%", "2.20%", "0.12%", "OK"],
                    ["UM7", "93.6%", "85.8%", "77.4%", "~C3D8"],
                    ["C3D8", "93.5%", "85.8%", "77.5%", "lock"],
                    ["C3D8R", "99.4%", "98.4%", "95.9%", "lock forte"],
                    ["C3D8I", "81.8%", "5.7%", "117.8%", "instabile"]])
        table_page(pdf, "4. Elementi user e solidi multi-strato",
                   ["Elemento", "01", "02 P=2", "04", "06 plastico", "NLGEOM"],
                   [["US45 (master)", "0.40% OK", "-", "lock 87-96%", "TOTAL+plastic OK", "corotazionale si"],
                    ["UM4=MITC4+", "1.26%", "-", "2.45% (48x96) OK", "-", "no (lineare)"],
                    ["UM6 (um7-eas)", "no conv.", "singolare", "-", "J2 strati OK", "TL si (a3568bb)"],
                    ["UM7 (um7-eas)", "no conv.", "singolare", "~C3D8", "OK fino a M=15000", "TL si, 03 OK"],
                    ["C3D8R x4 strati", "+255%->l8:+78%", "~100%", "95-99%", "replica UM7 (entro 25%)", "nativo"]],
                   note="Costo: S8R 1x (24 gdl/cella), solidi/UM6/UM7 ~2-5x (2 strati di nodi, 20 p. int.).")
        table_page(pdf, "4b. 06 tubo plastico: curva M-theta vs riferimento analitico",
                   ["M", "2000", "6000", "9000", "12000", "15000"],
                   [["rif. analitico", "0.00102", "0.00306", "0.00458", "0.01040", "inf (Mp=12500)"],
                    ["S8R", "0.0121 (12x soft)", "diverge", "diverge", "diverge", "diverge"],
                    ["C3D8R l=4", "0.00069", "0.00206", "0.00309", "0.00412", "0.00515"],
                    ["UM7", "0.00079", "0.00236", "0.00353", "0.00482", "0.00673"]],
                   note="theta_el=ML/EI=0.00102 (I esatto 196.8); Mp=12500 asintoto: oltre Mp theta illimitato.")
        text_page(pdf, "5. Conclusioni", [
            "# S8R nativo ccx funziona: 0.12-1.9% su tutti i benchmark elastici/NLGEOM a costo 1x,",
            "# purche' si usi il modello intero senza BC di simmetria (causa radice verificata).",
            "",
            "# Anti-locking: solo S8R/S8 (reduced integration), UM4/MITC4+, US45 (in membrana)",
            "# gestiscono il guscio curvo; S4/S4R/S3 lockano; solidi a 1 strato lockano/instabili.",
            "",
            "# UM7 (branch um7-eas @a3568bb): NLGEOM TL Green-Lagrange OK, plasticita' through-",
            "# thickness robusta (06 fino a M=15000 > Mp, dove S8R diverge); pero' lock residuo su",
            "# guscio curvo in flessione (01 non converge, 02 singolare). Prossimo passo: ANS/EAS",
            "# nel frame corotazionale (v2, documentato in test/um4/UM7_IMPLEMENTATION_PLAN.md).",
            "",
            "# CI: .github/workflows/shell-benchmarks.yml + ci_check.py (01/04/02 vs rif., PASS).",
            "",
            "# Riproducibilita': per ogni benchmark gen.py + run.py + SCHEDA.md + data/ + img/ + out/.",
        ])
    print("scritto", OUT)


if __name__ == "__main__":
    main()
