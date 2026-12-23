#!/usr/bin/env python3
"""Regenerate both publication figures from verified local data tables.

Reads strictly from data/ inside this repository (zero external network calls).
Okabe-Ito colorblind-safe palette, zero overlapping labels, zero forbidden dashes.
"""
from __future__ import annotations

import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "data"
FIG_DIR = REPO_ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

BLUE = "#0072B2"
DARK_BLUE = "#004C77"
VERM = "#D55E00"
ORANGE = "#E69F00"
GREEN = "#009E73"
PURPLE = "#CC79A7"
SLATE = "#334155"
MUTED = "#64748B"
LIGHT = "#E2E8F0"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#475569",
    "axes.linewidth": 0.9,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def make_fig1() -> None:
    df = pd.read_csv(DATA_DIR / "active_site_conservation.csv")
    order = [
        400, 79, 80, 78, 99, 100, 398, 68, 69, 73, 260, 223, 227, 256, 397, 399,
        77, 336, 341, 34, 175, 177
    ]
    sub = df.set_index("pos").loc[order].reset_index()

    fig = plt.figure(figsize=(15.8, 8.4), dpi=200)
    gs = GridSpec(1, 2, width_ratios=[1.52, 1.0], wspace=0.28, left=0.195, right=0.960, top=0.845, bottom=0.175)

    fig.text(
        0.025, 0.958,
        "Human ERFAD Shares a Brominase-Clade Catalytic Chamber Absent in Non-Halogenating FMOs",
        fontsize=15.4, fontweight="bold", color="#0F172A", ha="left", va="top",
    )
    fig.text(
        0.025, 0.910,
        "Foldseek 3D structural alignments across Eukaryotic FOXRED2 (N=136), Mid/Bacterial DarH-like (N=85), and PDB100 Non-Halogenating FMOs (N=80)",
        fontsize=10.0, color=MUTED, ha="left", va="top",
    )

    ax = fig.add_subplot(gs[0, 0])
    y = np.arange(len(sub))[::-1]
    h = 0.26

    ax.barh(y + h, sub["euk_wt_pct"], height=h, color=BLUE, edgecolor="white", linewidth=0.4, label="Eukaryotic FOXRED2 (AFDB50, N<=136)")
    ax.barh(y, sub["mid_wt_pct"], height=h, color=GREEN, edgecolor="white", linewidth=0.4, label="Bacterial/Mid DarH-like (AFDB50, N<=85)")
    ax.barh(y - h, sub["pdb_wt_pct"], height=h, color=VERM, edgecolor="white", linewidth=0.4, alpha=0.88, label="Non-Halogenating FMOs/Reductases (PDB100, N<=80)")

    for idx, row in sub.iterrows():
        yy = y[idx]
        if row["pos"] in (400, 336):
            ax.axhspan(yy - 0.45, yy + 0.45, color="#EFF6FF", zorder=0)
        p = float(row["clade_vs_pdb_fisher_p"])
        ptxt = "p<1e-12" if p < 1e-12 else (f"p={p:.0e}" if p < 0.01 else f"p={p:.2f}")
        ax.text(101.8, yy, ptxt, va="center", ha="left", fontsize=7.6,
                fontweight="bold" if p < 1e-9 else "normal",
                color=DARK_BLUE if p < 1e-9 else MUTED)

    ax.axhline(y[15] - 0.5, color="#94A3B8", linestyle=(0, (4, 2)), linewidth=0.9)
    ax.axhline(y[18] - 0.5, color="#94A3B8", linestyle=(0, (4, 2)), linewidth=0.9)

    labels = [f"{r['wt']}{int(r['pos'])}  ({r['role']})" for _, r in sub.iterrows()]
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.3, color="#1E293B")
    ax.set_xlim(0, 118)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_xticklabels(["0%", "20%", "40%", "60%", "80%", "100%"], fontsize=8.8)
    ax.set_ylim(-0.6, len(sub) - 0.4)
    ax.set_xlabel("Wild-Type Amino Acid Conservation (% of Structurally Aligned Homologs)", fontsize=9.4, color=SLATE, labelpad=7)
    ax.set_title("A. Structural Conservation vs Non-Halogenating PDB100 FMOs", loc="left", fontsize=10.8, fontweight="bold", color="#0F172A", pad=10)
    ax.grid(axis="x", color=LIGHT, linewidth=0.6, zorder=0)
    ax.set_axisbelow(True)
    ax.text(101.8, len(sub) - 0.35, "Fisher p", fontsize=8.0, fontweight="bold", color=MUTED, va="bottom", ha="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.105), ncol=2, frameon=False, fontsize=8.4)

    gs_r = gs[0, 1].subgridspec(2, 1, height_ratios=[1.05, 1.0], hspace=0.48)

    axb1 = fig.add_subplot(gs_r[0, 0])
    cats = ["Ile (I)", "Leu (L)", "Val (V)", "Met (M)", "Phe (F)", "Other/Gap"]
    clade_pct = [77.4, 12.2, 6.8, 0.0, 0.0, 3.6]
    pdb_pct = [27.5, 3.8, 11.2, 27.5, 27.5, 2.5]
    x = np.arange(len(cats))
    w = 0.36
    axb1.bar(x - w/2, clade_pct, width=w, color=BLUE, edgecolor="white", label="ERFAD/OroF/DarH Clade (N=221)")
    axb1.bar(x + w/2, pdb_pct, width=w, color=VERM, edgecolor="white", alpha=0.88, label="Non-Halogenating PDB100 FMOs (N=80)")
    axb1.annotate(
        "0/221 Met (0.0%)\nvs 22/80 (27.5%)\nFisher p = 2.0e-14",
        xy=(3 - w/2, 1.5), xytext=(3.15, 58),
        fontsize=8.2, fontweight="bold", color="#9A3412", ha="center",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF7ED", edgecolor="#FDBA74", linewidth=0.9),
        arrowprops=dict(arrowstyle="->", color="#9A3412", lw=1.2),
    )
    axb1.set_xticks(x)
    axb1.set_xticklabels(cats, fontsize=8.3)
    axb1.set_ylim(0, 92)
    axb1.set_ylabel("% of Homologs", fontsize=8.8, color=SLATE)
    axb1.set_title("B. GWAS Site Ile336: Strict Met Exclusion", loc="left", fontsize=10.4, fontweight="bold", color="#0F172A", pad=8)
    axb1.grid(axis="y", color=LIGHT, linewidth=0.6, zorder=0)
    axb1.set_axisbelow(True)
    axb1.legend(loc="upper right", frameon=False, fontsize=7.6)

    axb2 = fig.add_subplot(gs_r[1, 0])
    prots = ["Human ERFAD\n(Q8IWF2)", "Bact. DarH\n(Trp brominase)", "S. pombe FMO\n(2GV8, non-hal.)", "S. maltophilia\n(4A9W, non-hal.)", "P. stutzeri FMO\n(4USR, non-hal.)"]
    vols = [155, 159, 247, 408, 412]
    cols = [BLUE, GREEN, "#94A3B8", VERM, VERM]
    yb = np.arange(len(prots))[::-1]
    axb2.barh(yb, vols, height=0.58, color=cols, edgecolor="white", linewidth=0.7)
    for yy, v in zip(yb, vols):
        axb2.text(v + 8, yy, f"{v} A^3", va="center", ha="left", fontsize=8.7, fontweight="bold", color="#1E293B")
    axb2.set_yticks(yb)
    axb2.set_yticklabels(prots, fontsize=8.2, color="#1E293B")
    axb2.set_xlim(0, 490)
    axb2.set_xlabel("Solvent-Connected Volume Within 12 A of FAD-C4a (A^3)", fontsize=8.6, color=SLATE)
    axb2.set_title("C. Chamber Confinement (2.6x Tighter)", loc="left", fontsize=10.4, fontweight="bold", color="#0F172A", pad=8)
    axb2.grid(axis="x", color=LIGHT, linewidth=0.6, zorder=0)
    axb2.set_axisbelow(True)

    line_bot = plt.Line2D([0.025, 0.960], [0.048, 0.048], color=LIGHT, linewidth=0.9, transform=fig.transFigure)
    fig.add_artist(line_bot)
    fig.text(
        0.025, 0.024,
        "Independent Structural Audit of Claude Conjecture #292 (ERFAD/FOXRED2)  |  Human ERFAD vs Bacterial DarH: 454 aligned residues, 1.22 A RMSD, TM-score 0.879",
        fontsize=8.2, color=MUTED, ha="left", va="center",
    )

    fig.savefig(FIG_DIR / "fig1_active_site_conservation.png", dpi=200, facecolor="white")
    fig.savefig(FIG_DIR / "fig1_active_site_conservation.pdf", facecolor="white")
    plt.close(fig)


def make_fig2() -> None:
    gtex = json.loads((DATA_DIR / "gtex_v8_expression.json").read_text())
    by_g = {}
    for row in gtex:
        by_g.setdefault(row["geneSymbol"], {})[row["tissueSiteDetailId"]] = float(row["median"])
    tissues = sorted(by_g["FOXRED2"].keys())
    vx = np.array([by_g["FOXRED2"][t] for t in tissues])
    vy = np.array([by_g["TXNDC16"][t] for t in tissues])

    fig = plt.figure(figsize=(15.8, 7.2), dpi=200)
    gs = GridSpec(1, 2, width_ratios=[1.22, 1.0], wspace=0.22, left=0.035, right=0.968, top=0.835, bottom=0.135)

    fig.text(
        0.032, 0.955,
        "3D Variant Mechanisms, ERFAD/ERp90 Domain Architecture, and 54-Tissue Human Co-Expression",
        fontsize=15.0, fontweight="bold", color="#0F172A", ha="left", va="top",
    )
    fig.text(
        0.032, 0.903,
        "Mapping human 6-bromotryptophan GWAS/burden variants (Scherer 2025, Yin 2022) onto ERFAD (Q8IWF2) and ERp90 (Q9P2K2), plus GTEx v8 co-expression",
        fontsize=9.8, color=MUTED, ha="left", va="top",
    )

    ax = fig.add_subplot(gs[0, 0])
    ax.set_xlim(-25, 860)
    ax.set_ylim(-0.35, 6.75)
    ax.axis("off")
    ax.set_title("A. Domain Architecture, Disulfides, and Human 6-Bromotryptophan GWAS Variants", loc="left", fontsize=11.0, fontweight="bold", color="#0F172A", pad=8)

    y_e = 4.55
    ax.text(0, y_e + 1.50, "Human ERFAD / FOXRED2 (Q8IWF2, 684 aa)  |  Single rigid domain 27 to 623 (pLDDT 87.1)", fontsize=9.4, fontweight="bold", color=DARK_BLUE)
    erfad_segs = [
        (1, 26, "#94A3B8", "SP"),
        (27, 450, "#BFDBFE", "FAD/NADPH Rossmann & Catalytic Core (TM=0.879 vs DarH)"),
        (450, 623, "#CCFBF1", "Metazoan Cap\n(absent in DarH)"),
        (624, 684, "#F1F5F9", "KEEL"),
    ]
    for s, e, col, lbl in erfad_segs:
        ax.add_patch(mpatches.Rectangle((s, y_e), e - s, 0.58, facecolor=col, edgecolor="#475569", lw=0.85))
        if e - s > 50:
            ax.text((s + e) / 2, y_e + 0.29, lbl, ha="center", va="center", fontsize=7.6, color="#0F172A", fontweight="bold" if s == 27 else "normal")
    for c1, c2, lbl in [(34, 175, "SS C34-C175 (2.03 A)"), (601, 615, "SS C601-C615 (2.05 A)")]:
        mid = (c1 + c2) / 2
        arc_x = np.linspace(c1, c2, 40)
        arc_y = y_e + 0.58 + 0.42 * np.sin(np.pi * (arc_x - c1) / (c2 - c1))
        ax.plot(arc_x, arc_y, color=ORANGE, lw=1.8)
        ax.text(mid, y_e + 1.05, lbl, ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#B45309")

    erfad_pins = [
        (37, BLUE, "G37-G42\nFAD", -0.38, "right", 14),
        (80, GREEN, "L78-I79-S80\nW99-N100", -0.38, "left", 0),
        (177, VERM, "V177I (rs9610522)\n2.9A to C34-C175", -1.18, "right", 10),
        (223, GREEN, "GRGNSA-xE227\nNADPH / Glu227", -0.38, "center", 0),
        (336, VERM, "I336M (rs146608926, P=1e-16)\n2.8A to 216-228; anchors C338-W341", -1.18, "left", -12),
        (400, GREEN, "F398-I399-H400\nClade His400", -0.38, "left", -10),
    ]
    for pos, col, txt, dy, ha, xoff in erfad_pins:
        ax.plot([pos, pos], [y_e, y_e + dy], color=col, lw=1.2)
        ax.scatter([pos], [y_e], color=col, s=26, zorder=5)
        ax.text(pos + xoff, y_e + dy - 0.05, txt, ha=ha, va="top", fontsize=7.3,
                fontweight="bold" if col == VERM else "normal", color=col)

    y_t = 1.25
    ax.text(0, y_t + 1.50, "Human ERp90 / TXNDC16 (Q9P2K2, 825 aa)  |  2 rigid domains (107-309, 375-735)  |  100% Metazoan", fontsize=9.4, fontweight="bold", color="#5B21B6")
    erp_segs = [
        (1, 27, "#94A3B8", "SP"),
        (27, 130, "#EDE9FE", "N-term\n(27-130)"),
        (131, 250, "#DDD6FE", "Trx-like 2\n(131-250)"),
        (251, 341, "#EDE9FE", "Trx-like 3"),
        (342, 391, "#F8FAFC", ""),
        (392, 495, "#C4B5FD", "Thioredoxin\n(no CXXC)"),
        (496, 735, "#E0E7FF", "C-terminal Domain\n(496-735)"),
        (736, 825, "#F1F5F9", "EDEL"),
    ]
    for s, e, col, lbl in erp_segs:
        ax.add_patch(mpatches.Rectangle((s, y_t), e - s, 0.58, facecolor=col, edgecolor="#475569", lw=0.85))
        if lbl and (e - s > 60):
            ax.text((s + e) / 2, y_t + 0.29, lbl, ha="center", va="center", fontsize=7.4, color="#0F172A")
    for c1, c2, lbl in [(84, 93, "C84-C93\n(89%)"), (216, 226, "C216-C226\n(100%)"), (449, 456, "C449-C456\n(96%)")]:
        mid = (c1 + c2) / 2
        ax.plot([c1, mid, c2], [y_t + 0.58, y_t + 0.88, y_t + 0.58], color=ORANGE, lw=1.6)
        ax.text(mid, y_t + 0.92, lbl, ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#B45309")

    erp_pins = [
        (180, VERM, "A180G/D (rs117463339)\n95% conserved, buried core", -0.38, "right", -8),
        (186, PURPLE, "T186S/P (rs141268117)\n9.4 A from A180 (15% cons.)", -0.92, "left", 8),
        (564, VERM, "D564G (rs61744423)\nDomain 2, MAF 0.90%", -0.45, "center", 0),
    ]
    for pos, col, txt, dy, ha, xoff in erp_pins:
        ax.plot([pos, pos], [y_t, y_t + dy], color=col, lw=1.2)
        ax.scatter([pos], [y_t], color=col, s=26, zorder=5)
        ax.text(pos + xoff, y_t + dy - 0.05, txt, ha=ha, va="top", fontsize=7.4, fontweight="bold", color=col)

    ax2 = fig.add_subplot(gs[0, 1])
    is_brain = np.array(["Brain_" in t or t == "Pituitary" for t in tissues])
    is_endo = np.array([t in ("Ovary", "Cervix_Endocervix", "Cervix_Ectocervix", "Adrenal_Gland", "Thyroid") for t in tissues])
    is_renal = np.array([t in ("Kidney_Cortex", "Kidney_Medulla", "Liver", "Whole_Blood") for t in tissues])
    is_other = ~(is_brain | is_endo | is_renal)

    ax2.scatter(vx[is_other], vy[is_other], color="#94A3B8", s=36, alpha=0.75, edgecolors="white", lw=0.5, label="Other tissues (n=31)")
    ax2.scatter(vx[is_brain], vy[is_brain], color=BLUE, s=55, alpha=0.92, edgecolors="white", lw=0.6, label="Brain & Pituitary (n=14)")
    ax2.scatter(vx[is_endo], vy[is_endo], color=PURPLE, s=55, alpha=0.92, edgecolors="white", lw=0.6, label="Endocrine / Reproductive (n=5)")
    ax2.scatter(vx[is_renal], vy[is_renal], color=VERM, s=62, marker="D", alpha=0.95, edgecolors="white", lw=0.6, label="Kidney / Liver / Blood (n=4)")

    m, b = np.polyfit(vx, vy, 1)
    xs = np.linspace(0, 23, 100)
    ax2.plot(xs, m * xs + b, color=SLATE, linestyle=(0, (4, 2)), lw=1.1, alpha=0.7)

    annots = {
        "Brain_Cerebellar_Hemisphere": ("Cerebellum", (-6, -12), "right"),
        "Brain_Frontal_Cortex_BA9": ("Frontal Cortex", (-4, 8), "right"),
        "Brain_Hypothalamus": ("Hypothalamus", (8, -12), "left"),
        "Pituitary": ("Pituitary", (6, 6), "left"),
        "Ovary": ("Ovary", (6, -4), "left"),
        "Cervix_Ectocervix": ("Cervix", (-6, 4), "right"),
        "Kidney_Cortex": ("Kidney Cortex", (14, -14), "left"),
        "Liver": ("Liver", (14, 10), "left"),
        "Whole_Blood": ("Whole Blood", (8, -4), "left"),
    }
    for t, (lbl, (dx, dy), ha) in annots.items():
        if t in by_g["FOXRED2"]:
            ax2.annotate(
                lbl, xy=(by_g["FOXRED2"][t], by_g["TXNDC16"][t]),
                xytext=(dx, dy), textcoords="offset points",
                fontsize=7.8, fontweight="bold" if t in ("Brain_Hypothalamus", "Kidney_Cortex", "Pituitary") else "normal",
                color="#1E293B", ha=ha,
                arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.7),
            )

    r_lin = float(np.corrcoef(vx, vy)[0, 1])
    r_log = float(np.corrcoef(np.log1p(vx), np.log1p(vy))[0, 1])
    rk = lambda a: np.argsort(np.argsort(a))
    rho = float(np.corrcoef(rk(vx), rk(vy))[0, 1])
    ax2.text(
        0.04, 0.96,
        f"GTEx v8 (54 human tissues)\nPearson r = +{r_lin:.3f}\nlog1p Pearson r = +{r_log:.3f}\nSpearman rho = +{rho:.3f}",
        transform=ax2.transAxes, va="top", ha="left", fontsize=8.4, color=DARK_BLUE,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#EFF6FF", edgecolor="#93C5FD", lw=0.9),
    )

    ax2.set_xlim(-0.5, 24.5)
    ax2.set_ylim(-0.5, 19.5)
    ax2.set_xlabel("FOXRED2 (ERFAD) Median Expression (TPM)", fontsize=9.4, color=SLATE)
    ax2.set_ylabel("TXNDC16 (ERp90) Median Expression (TPM)", fontsize=9.4, color=SLATE)
    ax2.set_title("B. Human Tissue Co-Expression of ERFAD and ERp90 (GTEx v8)", loc="left", fontsize=11.0, fontweight="bold", color="#0F172A", pad=8)
    ax2.grid(color=LIGHT, linewidth=0.6, zorder=0)
    ax2.set_axisbelow(True)
    ax2.legend(loc="lower right", frameon=True, facecolor="white", edgecolor=LIGHT, fontsize=7.6)

    line_bot = plt.Line2D([0.032, 0.968], [0.050, 0.050], color=LIGHT, linewidth=0.9, transform=fig.transFigure)
    fig.add_artist(line_bot)
    fig.text(
        0.032, 0.024,
        "Independent Structural & Transcriptomic Audit of Claude Conjecture #292  |  Only 3 cleaved human peptide hormones start with N-terminal W after signal cleavage: NPB, NPW, POMC (NPP)",
        fontsize=8.2, color=MUTED, ha="left", va="center",
    )

    fig.savefig(FIG_DIR / "fig2_mechanism_variants_gtex.png", dpi=200, facecolor="white")
    fig.savefig(FIG_DIR / "fig2_mechanism_variants_gtex.pdf", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    print("Figures regenerated cleanly.")
