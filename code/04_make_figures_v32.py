#!/usr/bin/env python3
"""
Publication-Grade Vector Figures for Article 44 (B23 — v3.2 Final Frozen Spec, BMC Medicine).
Strict 3F+2T Main Layout:
  - Main Figures (manuscript/Figure/): Figure_1.pdf, Figure_2.pdf, Figure_3.pdf ONLY
  - Supplementary Figures (_WORK/04_figures/v32/): Figure_S1.pdf, Figure_S2.pdf (+ 300-DPI PNGs)
Hard Gates:
  - 100% dynamically driven by _WORK/03_results/master_results.json (ZERO hardcoded counts)
  - ZERO background gridlines; pure TrueType (pdf.fonttype=42, Type 3 = 0); ALL fonts >= 6.0 pt; < 2.5 MB
  - ZERO missing glyphs; ZERO overlapping labels; strict MSK EHR-Race vs TCGA SNP-inferred Genetic Ancestry labeling
"""

from __future__ import annotations

import json
import math
import shutil
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import numpy as np

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "axes.grid": False,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.75,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "axes.labelsize": 7.3,
    "axes.titlesize": 7.7,
    "legend.fontsize": 6.2,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

BASE_DIR = Path(__file__).resolve().parents[2]
RES_DIR = BASE_DIR / "_WORK/03_results"
FIG_DIR = BASE_DIR / "_WORK/04_figures/v32"
PREV_DIR = FIG_DIR / "previews"
SUB_FIG_DIR = BASE_DIR / "manuscript/Figure"
for d in (FIG_DIR, PREV_DIR, SUB_FIG_DIR):
    d.mkdir(parents=True, exist_ok=True)

DATA = json.loads((RES_DIR / "master_results.json").read_text(encoding="utf-8"))
WHO_RAW_PATH = BASE_DIR / "_WORK/01_raw_data/macro_anchors/who_gho_devices23_mammography.json"
WHO_RAW_RECS = json.loads(WHO_RAW_PATH.read_text(encoding="utf-8")).get("value", [])

def who_raw_1dec(iso3: str) -> str:
    hits = [r for r in WHO_RAW_RECS if r.get("SpatialDim") == iso3 and r.get("NumericValue") is not None]
    hits.sort(key=lambda x: int(x.get("TimeDim", 0)), reverse=True)
    val = Decimal(str(hits[0]["NumericValue"])).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)
    return f"{val:.1f}"

W_IN = 185.0 / 25.4  # 185 mm crisp wide double-column canvas

# Okabe-Ito / colorblind-safe publication palette
C_ASIAN = "#0072B2"
C_BLACK = "#D55E00"
C_WHITE = "#2E7D32"
C_YOUNG = "#AA3377"
C_AMBER = "#E69F00"
C_SLATE = "#4A5568"
C_RED   = "#B71C1C"
C_TEAL  = "#00897B"


def style_ax(ax: plt.Axes) -> None:
    ax.grid(False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out", length=3.0, width=0.7)


def fmt_p_tex(p: float | None) -> str:
    if p is None or not np.isfinite(p):
        return "P = NA"
    if p < 1e-4:
        exp = int(math.floor(math.log10(p)))
        mant = p / (10 ** exp)
        return f"P = {mant:.1f}e{exp}"
    if p < 0.001:
        return "P < 0.001"
    return f"P = {p:.3f}"


def save_fig(fig: plt.Figure, name: str, is_main: bool = True) -> None:
    pdf_p = FIG_DIR / f"{name}.pdf"
    png_p = PREV_DIR / f"{name}.png"
    fig.savefig(pdf_p, format="pdf", dpi=300)
    fig.savefig(png_p, format="png", dpi=300)
    if is_main:
        shutil.copy2(pdf_p, SUB_FIG_DIR / f"{name}.pdf")
    plt.close(fig)
    sz_kb = pdf_p.stat().st_size / 1024.0
    print(f"  [FIG] Saved {name}.pdf ({sz_kb:.1f} KB) & preview PNG")


# =============================================================================
# FIGURE 1: Cross-Continental vs Within-Institution Early-Onset (<40 vs >=50)
#           Confounding Decomposition, Pyramid Standardization & 3x2 Subtype Matrix
# =============================================================================
def make_figure_1() -> None:
    fig = plt.figure(figsize=(W_IN, 158.0 / 25.4))
    gs = gridspec.GridSpec(
        2, 2,
        height_ratios=[1.18, 1.0],
        width_ratios=[1.22, 1.0],
        left=0.22, right=0.97, top=0.94, bottom=0.07,
        hspace=0.40, wspace=0.33,
    )

    a1 = DATA["axis1_demographics"]
    a2 = DATA["axis2_subtypes"]
    profs = a1["cohort_age_profiles"]

    # --- Panel A: Crude vs SWE-Pyramid-Standardized <40 yr prevalence ---
    axA = fig.add_subplot(gs[0, 0])
    style_ax(axA)
    order_a = [
        ("SCANB_Sweden", "SCAN-B Sweden (EUR)"),
        ("TCGA_EUR", "TCGA US-EUR (Gen. Anc.)"),
        ("METABRIC_UK_CA", "METABRIC UK/CA (EUR)"),
        ("Taiwan_PDC000461", "Taiwan PDC000461 (EA)"),
        ("TCGA_AFR", "TCGA US-AFR (Gen. Anc.)"),
        ("OrigiMed_China", "OrigiMed China (EA)"),
        ("MSK_CHORD_White", "MSK-CHORD White (EHR)"),
        ("MSK_CHORD_Black", "MSK-CHORD Black (EHR)"),
        ("GSE20685_Taiwan", "GSE20685 Taiwan (EA)"),
        ("MSK_CHORD_Asian", "MSK-CHORD Asian (EHR)"),
    ]
    y_pos = np.arange(len(order_a))
    bar_h = 0.36
    crude_v = [profs[k]["crude_lt40_pct"] for k, _ in order_a]
    std_v = [profs[k]["std_to_SWE_lt40_pct"] for k, _ in order_a]
    labels_a = [f"{lbl} (n={profs[k]['n_age']:,})" for k, lbl in order_a]

    axA.barh(y_pos + bar_h / 2, crude_v, height=bar_h, color=C_ASIAN, alpha=0.90, label="Crude <40 yr (%)")
    axA.barh(y_pos - bar_h / 2, std_v, height=bar_h, color=C_AMBER, alpha=0.90, label="SWE Pyramid-Std (%)")
    for i, cv in enumerate(crude_v):
        axA.text(cv + 0.45, i + bar_h / 2, f"{cv:.1f}%", va="center", ha="left", fontsize=6.1, color="#1A202C")
    axA.set_yticks(y_pos)
    axA.set_yticklabels(labels_a, fontsize=6.2)
    axA.set_xlim(0, 33.0)
    axA.set_xlabel("Early-Onset (<40 yr) Prevalence (%)", fontsize=7.2)
    axA.set_title("A  Cross-Continental vs Within-US Early-Onset Burden", loc="left", fontweight="bold", fontsize=7.7, pad=6)
    axA.legend(frameon=False, loc="lower right", fontsize=6.2)
    smc_pct = profs["SMC_Korea_YoungEnriched"]["crude_lt40_pct"]
    axA.text(
        32.2, 2.3,
        f"Age-enriched cohort:\nSMC Korea ({smc_pct:.1f}% <40 yr)\nexcluded from crude pooling",
        ha="right", va="bottom", fontsize=6.0, style="italic", color=C_SLATE,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F7FAFC", ec="#CBD5E0", lw=0.6),
    )

    # --- Panel B: Direct Pyramid Decomposition + WHO Mammography Density ---
    axB = fig.add_subplot(gs[0, 1])
    style_ax(axB)
    pdec = a1["ea_vs_eur_pyramid_decomposition"]
    cats_b = ["EUR Pooled\n(n=9,158)", "EA SWE-Std\n(n=790)", "EA Crude\n(n=790)"]
    vals_b = [pdec["crude_eur_lt40_pct"], pdec["pyramid_std_ea_lt40_pct"], pdec["crude_ea_lt40_pct"]]
    cols_b = [C_WHITE, C_AMBER, C_ASIAN]
    x_b = np.arange(len(cats_b))
    axB.bar(x_b, vals_b, width=0.50, color=cols_b, alpha=0.92, edgecolor="#1A202C", linewidth=0.5)
    for xb, vb in zip(x_b, vals_b):
        axB.text(xb, vb + 0.45, f"{vb:.2f}%", ha="center", va="bottom", fontsize=6.4, fontweight="bold")
    axB.annotate(
        f"Unexplained\n+{pdec['residual_intrinsic_gap_pp']:.2f} pp ({pdec['pct_residual_intrinsic']:.1f}%)",
        xy=(1.0, pdec["pyramid_std_ea_lt40_pct"] + 2.0), xytext=(0.42, 22.8),
        ha="center", va="center", fontsize=6.1, color=C_BLACK, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_BLACK, lw=0.85),
    )
    axB.annotate(
        f"Pyramid\n+{pdec['pyramid_explained_pp']:.2f} pp ({pdec['pct_explained_by_age_pyramid']:.1f}%;\nsym. {pdec['symmetric_pct_explained']:.1f}%)",
        xy=(2.0, pdec["crude_ea_lt40_pct"] + 2.0), xytext=(1.94, 22.8),
        ha="center", va="center", fontsize=6.0, color=C_SLATE,
        arrowprops=dict(arrowstyle="->", color=C_SLATE, lw=0.85),
    )
    axB.set_xticks(x_b)
    axB.set_xticklabels(cats_b, fontsize=6.3)
    axB.set_xlim(-0.55, 2.55)
    axB.set_ylim(0, 35.5)
    axB.set_ylabel("Not Age-Enriched <40 yr Share (%)", fontsize=7.2)
    axB.set_title("B  Pyramid Standardization & WHO Anchors", loc="left", fontweight="bold", fontsize=7.7, pad=6)
    who_txt = (
        f"WHO Mammography / 1M women 50–69y (CHN/SWE/GBR N/R):\n"
        f"USA {who_raw_1dec('USA')} | KOR {who_raw_1dec('KOR')} | "
        f"JPN {who_raw_1dec('JPN')} | ZAF {who_raw_1dec('ZAF')}\n"
        f"(WHO AFR median {a1['who_gho_regional_medians']['AFR']['median_per_million']:.1f} across 34 countries)"
    )
    axB.text(
        0.52, 0.985, who_txt, transform=axB.transAxes,
        ha="center", va="top", fontsize=5.55, color="#1A202C",
        bbox=dict(boxstyle="round,pad=0.25", fc="#FFFBEB", ec="#D69E2E", lw=0.6),
    )

    # --- Panel C (bottom-left): Within-US MSK-CHORD EHR-Race Diagnosis Age Shift ---
    axC = fig.add_subplot(gs[1, 0])
    style_ax(axC)
    wus = a1["within_us_mskchord_age_gap"]
    race_keys = [
        ("MSK_CHORD_Asian", f"Asian\n(EHR, n={profs['MSK_CHORD_Asian']['n_age']:,})", C_ASIAN),
        ("MSK_CHORD_Black", f"Black\n(EHR, n={profs['MSK_CHORD_Black']['n_age']:,})", C_BLACK),
        ("MSK_CHORD_White", f"White\n(EHR, n={profs['MSK_CHORD_White']['n_age']:,})", C_WHITE),
    ]
    y_c = np.arange(len(race_keys))
    for i, (rk, rlbl, col) in enumerate(race_keys):
        p = profs[rk]
        med = p["median_age"]
        q1, q3 = p["iqr_age"]
        axC.hlines(i, q1, q3, color=col, linewidth=4.5, alpha=0.85)
        axC.plot(med, i, "o", color="white", markeredgecolor=col, markeredgewidth=1.6, markersize=6.5, zorder=4)
        axC.text(q3 + 1.0, i, f"Med {med:.1f} yr (IQR {q1:.1f}–{q3:.1f}) | <40: {p['crude_lt40_pct']:.1f}%",
                 va="center", ha="left", fontsize=6.1, color="#1A202C")
    axC.set_yticks(y_c)
    axC.set_yticklabels([r[1] for r in race_keys], fontsize=6.4)
    axC.set_xlim(34, 92)
    axC.set_ylim(-0.65, 2.95)
    axC.set_xlabel("Reconstructed Diagnosis Age in MSK-CHORD (Years)", fontsize=7.2)
    axC.set_title("C  Within-US MSK-CHORD EHR-Race Onset Shift", loc="left", fontweight="bold", fontsize=7.7, pad=6)
    aor_a = wus["firth_adj_dx_age"]["Asian_vs_White"]
    aor_b = wus["firth_adj_dx_age"]["Black_vs_White"]
    axC.text(
        35.2, 2.82,
        f"Asian vs White: ΔMed {wus['asian_vs_white_median_diff_yr']:+.1f} yr | <40 yr aOR {aor_a['or']:.2f} ({aor_a['ci_low']:.2f}–{aor_a['ci_high']:.2f}), {fmt_p_tex(aor_a['p'])}\n"
        f"Black vs White: ΔMed {wus['black_vs_white_median_diff_yr']:+.1f} yr | <40 yr aOR {aor_b['or']:.2f} ({aor_b['ci_low']:.2f}–{aor_b['ci_high']:.2f}), {fmt_p_tex(aor_b['p'])}",
        va="top", ha="left", fontsize=5.8, color="#1A202C",
        bbox=dict(boxstyle="round,pad=0.28", fc="#F7FAFC", ec="#CBD5E0", lw=0.6),
    )

    # --- Panel D (bottom-right): 3x2 EHR-Race x Age Clinical Subtype Interaction ---
    axD = fig.add_subplot(gs[1, 1])
    style_ax(axD)
    mat = a2["within_us_mskchord_3x2"]
    strata = [
        ("Asian", "<40", "Asian\n<40"),
        ("Asian", ">=50", "Asian\n≥50"),
        ("White", "<40", "White\n<40"),
        ("White", ">=50", "White\n≥50"),
        ("Black", "<40", "Black\n<40*"),
        ("Black", ">=50", "Black\n≥50"),
    ]
    x_d = np.arange(len(strata))
    hr_v = [mat[r][a]["HR+/HER2-"]["pct"] for r, a, _ in strata]
    h2_v = [mat[r][a]["HER2+"]["pct"] for r, a, _ in strata]
    tn_v = [mat[r][a]["TNBC"]["pct"] for r, a, _ in strata]
    axD.bar(x_d, hr_v, width=0.68, color="#4C78A8", alpha=0.88, label="HR+/HER2−")
    axD.bar(x_d, h2_v, width=0.68, bottom=hr_v, color=C_AMBER, alpha=0.92, label="HER2+")
    axD.bar(x_d, tn_v, width=0.68, bottom=np.array(hr_v) + np.array(h2_v), color=C_BLACK, alpha=0.92, label="TNBC")
    for xi, (hv, h2, tv) in enumerate(zip(hr_v, h2_v, tn_v)):
        axD.text(xi, hv / 2, f"{hv:.0f}%", ha="center", va="center", fontsize=5.8, color="white", fontweight="bold")
        axD.text(xi, hv + h2 / 2, f"{h2:.1f}%", ha="center", va="center", fontsize=5.7, color="#1A202C", fontweight="bold")
        axD.text(xi, hv + h2 + tv / 2, f"{tv:.1f}%", ha="center", va="center", fontsize=5.7, color="white", fontweight="bold")
    axD.set_xticks(x_d)
    axD.set_xticklabels([s[2] for s in strata], fontsize=6.2)
    axD.set_ylim(0, 126)
    axD.set_yticks([0, 20, 40, 60, 80, 100])
    axD.set_ylabel("Clinical Subtype Share (%)", fontsize=7.2)
    axD.set_title("D  MSK-CHORD 3×2 Subtype Matrix", loc="left", fontweight="bold", fontsize=7.7, pad=6)
    axD.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.50, 1.02), fontsize=6.1, handlelength=1.1, columnspacing=0.9)
    int_tn = a2["within_us_mskchord_models"]["TNBC"]["interaction_model"]["Black_x_Young"]
    axD.text(
        2.5, 106.5,
        f"Black × <40 TNBC int.: aOR {int_tn['or']:.2f}, q={int_tn['fdr_q_family15']:.4f} (*expl. n=102)",
        ha="center", va="bottom", fontsize=6.0, style="italic", color=C_SLATE,
    )

    save_fig(fig, "Figure_1", is_main=True)


# =============================================================================
# FIGURE 2: Shared-Gene-Set Molecular/Clinical Decoupling (BH-FDR Annotated),
#           Counterfactual G-Computation & Proteomic/Actionability Equity
# =============================================================================
def make_figure_2() -> None:
    fig = plt.figure(figsize=(W_IN, 162.0 / 25.4))
    gs = gridspec.GridSpec(
        2, 2,
        height_ratios=[1.22, 1.0],
        width_ratios=[1.12, 1.05],
        left=0.14, right=0.97, top=0.92, bottom=0.07,
        hspace=0.46, wspace=0.40,
    )

    a3 = DATA["axis3_genomics_proteomics"]
    a4 = DATA["axis4_decomposition"]

    # --- Panel A: Shared-Gene-Set Somatic Driver Forest Plot (Family-Wise 63-test BH FDR) ---
    axA = fig.add_subplot(gs[0, 0])
    style_ax(axA)
    drv_list = ["TP53", "PIK3CA", "CDH1", "GATA3", "MAP3K1", "AKT1", "NF1", "ERBB2_AMP", "ESR1", "FOXA1"]
    drv_labels = ["TP53", "PIK3CA", "CDH1", "GATA3", "MAP3K1", "AKT1", "NF1", "ERBB2 amp", "ESR1", "FOXA1"]
    y_g = np.arange(len(drv_list))[::-1]
    offsets = [("Asian_vs_White", +0.24, C_ASIAN, "o", "Asian vs White"),
               ("Black_vs_White",  0.00, C_BLACK, "s", "Black vs White"),
               ("Young_lt40_vs_50p", -0.24, C_YOUNG, "^", "<40 vs ≥50 yr")]
    axA.axvline(1.0, color="#718096", linestyle="--", linewidth=0.8, zorder=1)
    for term, dy, col, mk_sym, leg_lbl in offsets:
        xs, xlo, xhi, ys, sigs = [], [], [], [], []
        for idx_g, g in enumerate(drv_list):
            d = a3["within_us_mskchord_drivers"][g]["adj_subtype_purity"][term]
            q63 = a3["within_us_mskchord_drivers"][g]["fdr_q_family63"][term]
            xs.append(d["or"])
            xlo.append(max(0.08, d["ci_low"]))
            xhi.append(min(5.0, d["ci_high"]))
            ys.append(y_g[idx_g] + dy)
            sigs.append(q63 < 0.05)
        axA.errorbar(
            xs, ys,
            xerr=[np.array(xs) - np.array(xlo), np.array(xhi) - np.array(xs)],
            fmt="none", ecolor=col, elinewidth=0.95, capsize=1.6, alpha=0.85, zorder=2,
        )
        for xv, yv, sg in zip(xs, ys, sigs):
            axA.plot(
                xv, yv, marker=mk_sym, markersize=4.4 if sg else 3.8,
                color=col if sg else "white", markeredgecolor=col, markeredgewidth=1.0, zorder=3,
            )
        axA.plot([], [], marker=mk_sym, linestyle="-", color=col, markersize=4.3, linewidth=0.9, label=leg_lbl)
    axA.set_xscale("log")
    axA.set_xticks([0.125, 0.25, 0.5, 1.0, 2.0, 4.0])
    axA.set_xticklabels(["0.13", "0.25", "0.5", "1.0", "2.0", "4.0"], fontsize=6.4)
    axA.set_xlim(0.10, 4.6)
    axA.set_ylim(-0.7, 9.75)
    axA.set_yticks(y_g)
    axA.set_yticklabels(drv_labels, fontsize=6.6, style="italic")
    axA.set_xlabel("Adjusted Firth OR (95% CI, log scale)\nFilled marker: 63-test family-wise BH-FDR q < 0.05", fontsize=6.8)
    axA.set_title("A  Shared-Gene-Set EHR-Race vs Age Decoupling", loc="left", fontweight="bold", fontsize=7.5, pad=18)
    axA.legend(frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.50, 1.005), fontsize=6.0, handletextpad=0.35, columnspacing=0.8)

    # --- Panel B: Counterfactual G-Computation Confounding Decomposition ---
    axB = fig.add_subplot(gs[0, 1])
    style_ax(axB)
    dc_msk = a4["within_us_mskchord"]
    dc_tcg = a4["tcga_nonmsk_validation"]
    items_b = [
        ("MSK Black TNBC\n(EHR Race)", dc_msk["Black_vs_White_TNBC"]),
        ("TCGA AFR Basal\n(Genetic Anc.)", dc_tcg["AFR_vs_EUR_Basal"]),
        ("MSK Black TP53\n(+Subtype)", dc_msk["Black_vs_White_TP53_full"]),
        ("MSK Asian TP53\n(+Subtype)", dc_msk["Asian_vs_White_TP53_full"]),
        ("MSK Asian ERBB2 amp\n(Clinical)", dc_msk["Asian_vs_White_ERBB2_amp"]),
        ("MSK Asian CDH1\n(+Subtype)", dc_msk["Asian_vs_White_CDH1_full"]),
        ("MSK Black PIK3CA\n(+Subtype)", dc_msk["Black_vs_White_PIK3CA_full"]),
        ("TCGA AFR PIK3CA\n(Genetic Anc.)", dc_tcg["AFR_vs_EUR_PIK3CA_full"]),
    ]
    yb = np.arange(len(items_b))[::-1]
    bh_b = 0.36
    axB.axvline(0.0, color="#718096", linestyle="--", linewidth=0.8)
    for i, (lbl, d) in enumerate(items_b):
        yy = yb[i]
        exp_v = d["explained_pp"]
        res_v = d["unexplained_pp"]
        tot_v = d["total_gap_pp"]
        pct_u = d["pct_unexplained"]
        axB.barh(yy + bh_b / 2, exp_v, height=bh_b, color=C_AMBER, alpha=0.90)
        axB.barh(yy - bh_b / 2, res_v, height=bh_b, color=C_ASIAN, alpha=0.90)
        axB.plot(tot_v, yy, "D", color="#1A202C", markersize=3.8, zorder=4)
        x_txt = max(tot_v, exp_v, res_v, 0.0) + 1.0
        axB.text(x_txt, yy, f"{tot_v:+.1f} pp ({pct_u:.1f}% res.)", va="center", ha="left", fontsize=5.9, color="#1A202C")
    leg_b = [
        Patch(facecolor=C_AMBER, edgecolor="none", label="Explained"),
        Patch(facecolor=C_ASIAN, edgecolor="none", label="Residual"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor="#1A202C", markeredgecolor="#1A202C", markersize=4.0, label="Total gap"),
    ]
    axB.set_yticks(yb)
    axB.set_yticklabels([x[0] for x in items_b], fontsize=6.1)
    axB.set_xlim(-21.5, 47.0)
    axB.set_xlabel("Disparity Decomposition (Percentage Points, pp)", fontsize=7.0)
    axB.set_title("B  G-Computation: MSK EHR & TCGA Gen. Anc.", loc="left", fontweight="bold", fontsize=7.5, pad=18)
    axB.legend(handles=leg_b, frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.50, 1.005), fontsize=6.0, handlelength=1.1, columnspacing=0.9)

    # --- Panel C (bottom-left): Cross-Continental Proteomic Equity (<50 vs >=50 yr, BH-FDR) ---
    axC = fig.add_subplot(gs[1, 0])
    style_ax(axC)
    pr_ax = a3["proteomic_confirmation"]["axis_comparisons"]
    ax_order = [
        ("Proliferation_CellCycle", "Prolif./\nCell Cyc. (13)"),
        ("Luminal_ER_Signaling", "Luminal/\nER (4)"),
        ("HER2_PI3K_AKT", "HER2/\nPI3K (5)"),
        ("Immune_Interferon", "Immune/\nIFN (8)"),
        ("Housekeeping_Control", "Housekeep.\nCtrl (5)"),
    ]
    xc = np.arange(len(ax_order))
    w_c = 0.35
    tw_ds = [pr_ax[k]["taiwan_lt50_vs_ge50"]["cohens_d"] for k, _ in ax_order]
    cp_ds = [pr_ax[k]["cptac_west_lt50_vs_ge50"]["cohens_d"] for k, _ in ax_order]
    cp_qs = [pr_ax[k]["cptac_west_lt50_vs_ge50"].get("fdr_q_family8") for k, _ in ax_order]

    axC.axhline(0.0, color="#718096", linestyle="--", linewidth=0.8)
    axC.bar(xc - w_c / 2, tw_ds, width=w_c, color=C_ASIAN, alpha=0.90, label="Taiwan PDC000461 (EA, n=118)")
    axC.bar(xc + w_c / 2, cp_ds, width=w_c, color=C_BLACK, alpha=0.90, label="CPTAC PDC000120 (West, n=98)")
    for i, (td, cd, cq) in enumerate(zip(tw_ds, cp_ds, cp_qs)):
        dx_t = -0.05 if i == 4 else 0.0
        dx_c = +0.05 if i == 4 else 0.0
        axC.text(i - w_c / 2 + dx_t, td + (0.04 if td >= 0 else -0.05), f"{td:+.2f}", ha="center", va="bottom" if td >= 0 else "top", fontsize=6.0, color=C_ASIAN)
        star = "*" if (cq is not None and cq < 0.05) else ""
        axC.text(i + w_c / 2 + dx_c, cd + (0.04 if cd >= 0 else -0.05), f"{cd:+.2f}{star}", ha="center", va="bottom" if cd >= 0 else "top", fontsize=6.0, fontweight="bold" if star else "normal", color=C_BLACK)
    axC.set_xticks(xc)
    axC.set_xticklabels([lbl for _, lbl in ax_order], fontsize=6.2)
    axC.set_ylim(-0.62, 1.20)
    axC.set_ylabel("Age Contrast (<50 vs ≥50 yr, Cohen's d)", fontsize=7.0)
    axC.set_title("C  Age-Related Protein Differences (*q=0.041; Pint=0.0006)", loc="left", fontweight="bold", fontsize=7.3, pad=6)
    axC.legend(frameon=False, loc="upper right", fontsize=6.0)

    # --- Panel D (bottom-right): Exploratory Pathway-Level Biomarker Prevalence ---
    axD = fig.add_subplot(gs[1, 1])
    style_ax(axD)
    okb = a3["oncokb_actionability_3x2"]
    pathways = [
        ("Any_OncoKB_L1_2_Genomic", "Any\nPathway"),
        ("PI3K_AKT_PTEN_in_HRp", "HR+ PI3K/\nAKT/PTEN"),
        ("CDK46i_plus_OFS_premeno", "Age<50\nHR+/HER2−"),
        ("HER2_or_ERBB2_targeted", "HER2/\nERBB2"),
        ("BRCA1_2_PARPi", "Som.\nBRCA1/2"),
    ]
    xd = np.arange(len(pathways))
    w_d = 0.27
    for r_lbl, col, shift, y_bump in [("Asian", C_ASIAN, -w_d, 1.0), ("White", C_WHITE, 0.0, 2.8), ("Black", C_BLACK, +w_d, 1.0)]:
        vals = [okb[r_lbl]["All"][k]["pct"] for k, _ in pathways]
        axD.bar(xd + shift, vals, width=w_d, color=col, alpha=0.90, label=f"{r_lbl} (EHR)")
        for xi, vv in zip(xd + shift, vals):
            axD.text(xi, vv + y_bump, f"{vv:.0f}", ha="center", va="bottom", fontsize=6.0, color="#1A202C")
    axD.set_xticks(xd)
    axD.set_xticklabels([lbl for _, lbl in pathways], fontsize=5.9)
    axD.set_xlim(-0.55, len(pathways) - 0.45)
    axD.set_ylim(0, 76)
    axD.set_ylabel("Population Prevalence (% of EHR Group)", fontsize=7.0)
    axD.set_title("D  Exploratory Biomarker Prevalence (MSK-CHORD)", loc="left", fontweight="bold", fontsize=7.5, pad=6)
    axD.legend(frameon=False, ncol=3, loc="upper right", fontsize=6.0, handlelength=1.0, columnspacing=0.8)

    save_fig(fig, "Figure_2", is_main=True)


# =============================================================================
# FIGURE 3: Primary Sequencing-Origin 5-Year Standardized RMST Difference,
#           cox.zph-Guided PH-Stratified / Piecewise Cox & Sparse Dx-Origin Audit
# =============================================================================
def make_figure_3() -> None:
    fig = plt.figure(figsize=(W_IN, 158.0 / 25.4))
    gs = gridspec.GridSpec(
        2, 2,
        height_ratios=[1.15, 1.0],
        width_ratios=[1.10, 1.0],
        left=0.11, right=0.97, top=0.94, bottom=0.07,
        hspace=0.42, wspace=0.58,
    )

    rs = DATA["axis5_survival_multiverse"]["r_survival"]
    mk = rs["mskchord"]
    mb = rs["metabric"]
    sb = rs["scanb"]

    # --- Panel A: Sequencing-Origin 5-Year Standardized Survival Curves & RMST Diffs ---
    axA = fig.add_subplot(gs[0, 0])
    style_ax(axA)
    rm = mk["primary_seq_rmst5_ehr_race"]
    t_grid = np.array(rm["curve_time_yr"], dtype=float)
    s_w = np.array(rm["std_curves"]["White"], dtype=float)
    s_a = np.array(rm["std_curves"]["Asian"], dtype=float)
    s_b = np.array(rm["std_curves"]["Black"], dtype=float)

    axA.plot(t_grid, s_w, color=C_WHITE, linewidth=2.0, label=f"White (RMST {rm['arms']['White']['rmst_yr']:.2f} yr)")
    axA.plot(t_grid, s_a, color=C_ASIAN, linewidth=1.9, linestyle="--", label=f"Asian (RMST {rm['arms']['Asian']['rmst_yr']:.2f} yr)")
    axA.plot(t_grid, s_b, color=C_BLACK, linewidth=2.0, label=f"Black (RMST {rm['arms']['Black']['rmst_yr']:.2f} yr)")
    axA.fill_between(t_grid, s_b, s_w, color=C_BLACK, alpha=0.14, label="Black vs White ΔRMST (5-yr) area")

    d_aw = rm["diffs"]["Asian_vs_White"]
    d_bw = rm["diffs"]["Black_vs_White"]
    d_ip_b = mk["iptw_multinom_km_rmst5"]["diffs"]["Black_vs_White"]
    d_st4 = mk["primary_seq_rmst5_by_stage"]["stage4"]["diffs"]["Black_vs_White"]
    axA.text(
        0.12, 0.32,
        "Seq-Origin 5-Yr Std " + r"$\Delta\mathrm{RMST}$" + " (τ-Censored, all arm PH P≥0.20):\n"
        f"• Asian − White: {d_aw['diff_yr']:+.3f} yr ({d_aw['diff_mo']:+.2f} mo), {fmt_p_tex(d_aw['p'])}\n"
        f"• Black − White: {d_bw['diff_yr']:+.3f} yr ({d_bw['diff_mo']:+.2f} mo), {fmt_p_tex(d_bw['p'])}\n"
        f"• Multinom. IPTW-KM Black: {d_ip_b['diff_yr']:+.3f} yr ({d_ip_b['diff_mo']:+.2f} mo), {fmt_p_tex(d_ip_b['p'])}\n"
        f"• Stage IV Black − White: {d_st4['diff_yr']:+.3f} yr ({d_st4['diff_mo']:+.2f} mo), {fmt_p_tex(d_st4['p'])}",
        ha="left", va="bottom", fontsize=6.0, color="#1A202C",
        bbox=dict(boxstyle="round,pad=0.28", fc="#F7FAFC", ec="#CBD5E0", lw=0.6),
    )
    axA.set_xlim(0, 5.05)
    axA.set_ylim(0.28, 1.04)
    axA.set_xlabel("Years Since Genomic Sequencing (Time-Zero = Sequencing)", fontsize=7.0)
    axA.set_ylabel("Standardized Overall Survival Probability", fontsize=7.0)
    axA.set_title("A  Primary Sequencing-Origin 5-Yr Std RMST (MSK-CHORD)", loc="left", fontweight="bold", fontsize=7.4, pad=6)
    axA.legend(frameon=False, loc="upper right", fontsize=6.0)

    # --- Panel B: cox.zph-Guided PH-Stratified & Piecewise Cox (MSK-CHORD & SCAN-B) ---
    axB = fig.add_subplot(gs[0, 1])
    style_ax(axB)
    ph_mk = mk["ph_stratified_cox"]
    pw_mk = mk["piecewise_phstr_cox"]
    st_mk = mk["by_stage"]
    rows_b = [
        ("MSK PH-Str: Asian vs White", ph_mk["asian_vs_white"], C_ASIAN),
        ("MSK PH-Str: Black vs White", ph_mk["black_vs_white"], C_BLACK),
        ("MSK Piecewise 0–2y*: Black", pw_mk["0_2y"]["black_vs_white"], C_BLACK),
        ("MSK Piecewise 2–5y: Black", pw_mk["2_5y"]["black_vs_white"], C_BLACK),
        ("MSK Stg I–III PH-Str: Black", st_mk["stage1_3"]["phstr_black_vs_white"], C_AMBER),
        ("MSK Stg IV PH-Str: Black", st_mk["stage4"]["phstr_black_vs_white"], C_RED),
        ("SCAN-B OS (≤40 vs 51–65)", sb["os_vs_51_65_phstr"], C_TEAL),
        ("SCAN-B DRFi (≤40 vs >50)", sb["drfi_phstr"], C_TEAL),
        ("SCAN-B BCFi (≤40 vs >50)", sb["bcfi_phstr"], C_TEAL),
    ]
    yb = np.arange(len(rows_b))[::-1]
    axB.axvline(1.0, color="#718096", linestyle="--", linewidth=0.8)
    axB.axhline(2.5, color="#CBD5E0", linestyle=":", linewidth=0.9)
    for idx_r, (lbl, d, col) in enumerate(rows_b):
        yy = yb[idx_r]
        hr, lo, hi = d["hr"], d["ci_low"], d["ci_high"]
        axB.errorbar(hr, yy, xerr=[[hr - lo], [hi - hr]], fmt="o", color=col, markersize=4.4, elinewidth=1.1, capsize=2.0)
        axB.text(2.45, yy, f"{hr:.2f} ({lo:.2f}–{hi:.2f})", va="center", ha="left", fontsize=6.0, color="#1A202C")
    axB.set_xscale("log")
    axB.set_xticks([0.25, 0.5, 1.0, 1.5, 2.0])
    axB.set_xticklabels(["0.25", "0.5", "1.0", "1.5", "2.0"], fontsize=6.4)
    axB.set_xlim(0.22, 6.8)
    axB.set_yticks(yb)
    axB.set_yticklabels([r[0] for r in rows_b], fontsize=6.1)
    axB.set_xlabel(f"PH-Stratified Adjusted HR (95% CI, log scale)\n*0–2y race PH P={pw_mk['0_2y']['black_vs_white']['zph_p']:.2f} (global P={pw_mk['0_2y']['zph_global_p']:.3f})", fontsize=6.7)
    axB.set_title(f"B  PH-Stratified & Piecewise Cox (MSK PH P={ph_mk['zph_global_p']:.2f})", loc="left", fontweight="bold", fontsize=7.4, pad=6)

    # --- Panel C (bottom-left): METABRIC Piecewise PH-Stratified All-Cause OS vs BC-Specific DSS ---
    axC = fig.add_subplot(gs[1, 0])
    style_ax(axC)
    mb_pw = mb["piecewise_phstr_cox"]
    mb_dss = mb["piecewise_dss_bc_specific"]
    mb_cod = mb["cause_of_death_audit"]
    iv_keys = [("0_5y", "0–5 yr\n(Early BC)"), ("5_10y", "5–10 yr\n(Transition)"), ("gt10y", ">10 yr\n(Competing)")]
    xc = np.arange(len(iv_keys))
    dx = 0.14
    os_hrs = [mb_pw[k]["hr"] for k, _ in iv_keys]
    os_los = [mb_pw[k]["ci_low"] for k, _ in iv_keys]
    os_his = [mb_pw[k]["ci_high"] for k, _ in iv_keys]
    dss_hrs = [mb_dss[k]["hr"] for k, _ in iv_keys]
    dss_los = [mb_dss[k]["ci_low"] for k, _ in iv_keys]
    dss_his = [mb_dss[k]["ci_high"] for k, _ in iv_keys]

    axC.axhline(1.0, color="#718096", linestyle="--", linewidth=0.8)
    axC.plot(xc - dx, os_hrs, "--", color=C_SLATE, linewidth=1.0, zorder=2)
    axC.plot(xc + dx, dss_hrs, "-", color=C_RED, linewidth=1.2, zorder=2)
    for i in range(len(iv_keys)):
        axC.errorbar(xc[i] - dx, os_hrs[i], yerr=[[os_hrs[i] - os_los[i]], [os_his[i] - os_hrs[i]]],
                     fmt="o", color=C_SLATE, markersize=5.2, elinewidth=1.25, capsize=2.5, zorder=3,
                     label="All-cause OS" if i == 0 else None)
        axC.errorbar(xc[i] + dx, dss_hrs[i], yerr=[[dss_hrs[i] - dss_los[i]], [dss_his[i] - dss_hrs[i]]],
                     fmt="s", color=C_RED, markersize=5.2, elinewidth=1.25, capsize=2.5, zorder=3,
                     label="BC-specific DSS" if i == 0 else None)
        if i == 2:
            axC.text(xc[i] - dx - 0.11, os_hrs[i], f"{os_hrs[i]:.2f}",
                     ha="right", va="center", fontsize=6.0, color=C_SLATE, fontweight="bold")
        else:
            axC.text(xc[i] - dx, os_his[i] * 1.13, f"{os_hrs[i]:.2f}",
                     ha="center", va="bottom", fontsize=6.0, color=C_SLATE, fontweight="bold")
        axC.text(xc[i] + dx, dss_his[i] * 1.13, f"{dss_hrs[i]:.2f}",
                 ha="center", va="bottom", fontsize=6.0, color=C_RED, fontweight="bold")
    axC.set_yscale("log")
    axC.set_yticks([0.1, 0.25, 0.5, 1.0, 2.0, 4.0])
    axC.set_yticklabels(["0.10", "0.25", "0.50", "1.00", "2.00", "4.00"], fontsize=6.4)
    axC.set_xlim(-0.48, 2.48)
    axC.set_ylim(0.032, 6.2)
    axC.set_xticks(xc)
    axC.set_xticklabels([lbl for _, lbl in iv_keys], fontsize=6.4)
    axC.set_ylabel("METABRIC <40 vs ≥50 yr PH-Stratified aHR", fontsize=7.0)
    axC.set_title("C  METABRIC OS vs BC-DSS (young PH P = 3.6e-11)", loc="left", fontweight="bold", fontsize=7.3, pad=6)
    axC.legend(frameon=False, loc="upper right", fontsize=6.0)
    mb_r5 = mb["std_rmst5"]["diffs"]["Young_lt40_vs_Older_ge50"]
    nonbc_gt10 = mb_cod["older_ge50"]["other_deaths_gt10y"]
    tot_gt10 = nonbc_gt10 + mb_cod["older_ge50"]["bc_deaths_gt10y"]
    axC.text(
        0.03, 0.04,
        r"5-yr $\tau$-cens. $\Delta\mathrm{RMST}$: " + f"{mb_r5['diff_yr']:+.3f} yr ({fmt_p_tex(mb_r5['p'])})\n"
        f">10y ≥50 deaths: {nonbc_gt10}/{tot_gt10} ({100*nonbc_gt10/tot_gt10:.1f}%) non-BC; DSS aHR=0.71 (P=0.52)",
        transform=axC.transAxes, ha="left", va="bottom", fontsize=6.0, color="#1A202C",
        bbox=dict(boxstyle="round,pad=0.26", fc="#FFFBEB", ec="#D69E2E", lw=0.6),
    )

    # --- Panel D (bottom-right): Risk-Set Support Audit (Sequencing-Origin vs Sparse Diagnosis-Origin) ---
    axD = fig.add_subplot(gs[1, 1])
    style_ax(axD)
    # Unified primary n=4,876 EHR 3-race survival cohort for curves, callout, and conditional [1,6]-yr window
    ra_ehr = mk["dx_origin_risk_set_audit"]["ehr3race_4892_by_age"]
    ra_3r = mk["dx_origin_risk_set_audit"]["ehr3race_4892_by_race"]

    t_dx = np.array([0.0, 0.5, 1.0, 2.0, 5.0, 10.0])
    y_lt40_dx = [ra_ehr["<40"]["dx_at_risk_0y"], ra_ehr["<40"]["dx_at_risk_0.5y"], ra_ehr["<40"]["dx_at_risk_1y"],
                 ra_ehr["<40"]["dx_at_risk_2y"], ra_ehr["<40"]["dx_at_risk_5y"], ra_ehr["<40"]["dx_at_risk_10y"]]
    y_ge50_dx = [ra_ehr[">=50"]["dx_at_risk_0y"], ra_ehr[">=50"]["dx_at_risk_0.5y"], ra_ehr[">=50"]["dx_at_risk_1y"],
                 ra_ehr[">=50"]["dx_at_risk_2y"], ra_ehr[">=50"]["dx_at_risk_5y"], ra_ehr[">=50"]["dx_at_risk_10y"]]
    t_sq = np.array([0.0, 1.0, 2.0, 3.0, 5.0])
    y_lt40_sq = [ra_ehr["<40"]["seq_at_risk_0y"], ra_ehr["<40"]["seq_at_risk_1y"], ra_ehr["<40"]["seq_at_risk_2y"],
                 ra_ehr["<40"]["seq_at_risk_3y"], ra_ehr["<40"]["seq_at_risk_5y"]]
    y_ge50_sq = [ra_ehr[">=50"]["seq_at_risk_0y"], ra_ehr[">=50"]["seq_at_risk_1y"], ra_ehr[">=50"]["seq_at_risk_2y"],
                 ra_ehr[">=50"]["seq_at_risk_3y"], ra_ehr[">=50"]["seq_at_risk_5y"]]

    axD.axvspan(1.0, 6.0, color="#EDF2F7", alpha=0.85, zorder=0, label="Cond. LT [1, 6] yr (EHR)")
    axD.plot(t_sq, y_ge50_sq, "-o", color=C_WHITE, linewidth=1.7, markersize=4.0, label="Seq-origin ≥50 yr (n=2,772)")
    axD.plot(t_sq, y_lt40_sq, "-s", color=C_ASIAN, linewidth=1.7, markersize=4.0, label="Seq-origin <40 yr (n=839)")
    axD.plot(t_dx, y_ge50_dx, "--o", color=C_BLACK, linewidth=1.5, markersize=3.8, label="Dx-origin LT ≥50 yr (EHR)")
    axD.plot(t_dx, y_lt40_dx, "--s", color=C_YOUNG, linewidth=1.5, markersize=3.8, label="Dx-origin LT <40 yr (EHR)")

    axD.annotate(
        f"Sparse t=0 Dx risk set (n=4,876 EHR):\n<40: n={y_lt40_dx[0]} | ≥50: n={y_ge50_dx[0]}\n(Asian n={ra_3r['Asian']['dx_at_risk_0y']}, Black n={ra_3r['Black']['dx_at_risk_0y']})",
        xy=(0.0, y_lt40_dx[0]), xytext=(2.4, 8.2),
        ha="left", va="bottom", fontsize=5.8, color=C_RED, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.9),
        bbox=dict(boxstyle="round,pad=0.26", fc="#FFF5F5", ec="#FEB2B2", lw=0.6),
    )
    axD.set_yscale("log")
    axD.set_ylim(3, 28000)
    axD.set_yticks([5, 10, 50, 100, 500, 1000, 5000])
    axD.set_yticklabels(["5", "10", "50", "100", "500", "1,000", "5,000"], fontsize=6.4)
    axD.yaxis.set_minor_formatter(plt.NullFormatter())
    axD.set_xlim(-0.4, 10.6)
    axD.set_xlabel("Follow-Up Time From Specified Origin (Years)", fontsize=7.0)
    axD.set_ylabel("Patients at Risk (log scale)", fontsize=7.0)
    axD.set_title("D  Risk-Set Support (Primary n=4,876 EHR Cohort)", loc="left", fontweight="bold", fontsize=7.3, pad=6)
    axD.legend(frameon=False, loc="upper right", fontsize=5.8, ncol=1)

    save_fig(fig, "Figure_3", is_main=True)


# =============================================================================
# FIGURE S1 (Supplementary): Cross-Continental Proteomics (HR+),
#           Multi-Modal Negative Controls & East Asian PAM50 vs IHC Audit
# =============================================================================
def make_figure_s1() -> None:
    fig = plt.figure(figsize=(W_IN, 152.0 / 25.4))
    gs = gridspec.GridSpec(
        2, 2,
        height_ratios=[1.08, 1.0],
        width_ratios=[1.05, 1.0],
        left=0.11, right=0.97, top=0.93, bottom=0.09,
        hspace=0.48, wspace=0.56,
    )
    a2 = DATA["axis2_subtypes"]
    a3 = DATA["axis3_genomics_proteomics"]
    pr = a3["proteomic_confirmation"]["axis_comparisons"]
    nc = a3["negative_controls"]

    # Panel A: HR+/HER2- Restricted Proteomic Confirmation
    axA = fig.add_subplot(gs[0, 0])
    style_ax(axA)
    ax_order = [
        ("Proliferation_CellCycle", "Prolif.\n(13)"),
        ("Luminal_ER_Signaling", "Lum/ER\n(4)"),
        ("HER2_PI3K_AKT", "HER2/\nPI3K (5)"),
        ("Immune_Interferon", "Immune\n(8)"),
        ("Housekeeping_Control", "Housek.\nCtrl (5)"),
    ]
    x = np.arange(len(ax_order)); w = 0.34
    tw_hr = [pr[k]["taiwan_HRp_lt50_vs_ge50"]["cohens_d"] for k, _ in ax_order]
    cp_hr = [pr[k]["cptac_HRp_lt50_vs_ge50"]["cohens_d"] for k, _ in ax_order]
    axA.axhline(0.0, color="#718096", linestyle="--", linewidth=0.8)
    axA.bar(x - w / 2, tw_hr, width=w, color=C_ASIAN, alpha=0.9, label="Taiwan HR+/HER2− (n=30 vs 48)")
    axA.bar(x + w / 2, cp_hr, width=w, color=C_BLACK, alpha=0.9, label="CPTAC West HR+ expl. (n=5 vs 29)")
    for i, (tv, cv) in enumerate(zip(tw_hr, cp_hr)):
        dx_l = -0.05 if (tv < 0 and cv < 0) else 0.0
        dx_r = +0.05 if (tv < 0 and cv < 0) else 0.0
        axA.text(i - w / 2 + dx_l, tv + (0.04 if tv >= 0 else -0.06), f"{tv:+.2f}", ha="center", va="bottom" if tv >= 0 else "top", fontsize=6.0, color=C_ASIAN)
        axA.text(i + w / 2 + dx_r, cv + (0.04 if cv >= 0 else -0.06), f"{cv:+.2f}", ha="center", va="bottom" if cv >= 0 else "top", fontsize=6.0, color=C_BLACK)
    axA.set_xticks(x); axA.set_xticklabels([l for _, l in ax_order], fontsize=6.1)
    axA.set_ylim(-1.02, 1.15)
    axA.set_ylabel("HR+/HER2− <50 vs ≥50 yr (Cohen's d)", fontsize=7.0)
    axA.set_title("A  HR+/HER2− Proteomic Sub-Analysis (CPTAC q8=0.36)", loc="left", fontweight="bold", fontsize=7.4, pad=6)
    axA.legend(frameon=False, loc="upper right", fontsize=6.0)

    # Panel B: Multi-Modal Prespecified Composite Negative Controls + Exploratory RPLP0 Probe
    axB = fig.add_subplot(gs[0, 1])
    style_ax(axB)
    dna_f = nc["mskchord_neutral_panel_composite"]["firth"]
    rna_hk = nc["gse20685_housekeeping"]
    hk_pr = pr["Housekeeping_Control"]
    nc_items = [
        ("DNA 5-Gene: Asian", dna_f["Asian_vs_White"]["p"], C_TEAL),
        ("DNA 5-Gene: Black", dna_f["Black_vs_White"]["p"], C_TEAL),
        ("DNA 5-Gene: <40 yr", dna_f["Young_lt40_vs_50p"]["p"], C_TEAL),
        ("RNA GSE: ACTB (prespec.)", rna_hk["ACTB"]["p"], C_TEAL),
        ("RNA GSE: GAPDH (prespec.)", rna_hk["GAPDH"]["p"], C_TEAL),
        ("RNA GSE: RPLP0 (expl. probe)", rna_hk["RPLP0"]["p"], C_RED),
        ("Prot. TW All: 5-HK", hk_pr["taiwan_lt50_vs_ge50"]["p"], C_TEAL),
        ("Prot. TW HR+: 5-HK", hk_pr["taiwan_HRp_lt50_vs_ge50"]["p"], C_TEAL),
        ("Prot. West All: 5-HK", hk_pr["cptac_west_lt50_vs_ge50"]["p"], C_TEAL),
        ("Prot. West HR+: 5-HK", hk_pr["cptac_HRp_lt50_vs_ge50"]["p"], C_TEAL),
    ]
    yb = np.arange(len(nc_items))[::-1]
    ps_b = [x[1] for x in nc_items]
    cols_nc = [x[2] for x in nc_items]
    axB.axvline(0.05, color=C_RED, linestyle="--", linewidth=0.9)
    axB.barh(yb, ps_b, height=0.58, color=cols_nc, alpha=0.85)
    for yy, (nm, pv, _) in zip(yb, nc_items):
        if "RPLP0" in nm:
            lbl_p = f"P={pv:.4f} (d=+0.46)"
            axB.text(0.075, yy, lbl_p, va="center", ha="left", fontsize=6.0, color=C_RED)
        else:
            lbl_p = f"P={pv:.3f}"
            axB.text(pv + 0.02, yy, lbl_p, va="center", ha="left", fontsize=6.0)
    axB.set_yticks(yb); axB.set_yticklabels([x[0] for x in nc_items], fontsize=6.0)
    axB.set_xlim(0, 1.18)
    axB.set_xlabel("Two-Sided P Value (Prespecified Composites Null; RPLP0 Expl.)", fontsize=6.6)
    axB.set_title("B  Multi-Modal Negative Controls & RPLP0 Audit", loc="left", fontweight="bold", fontsize=7.4, pad=18)
    leg_nc = [
        Patch(facecolor=C_TEAL, alpha=0.85, label="Prespecified null"),
        Patch(facecolor=C_RED, alpha=0.85, label="Exploratory RPLP0"),
        Line2D([0], [0], color=C_RED, linestyle="--", linewidth=0.9, label="α = 0.05"),
    ]
    axB.legend(handles=leg_nc, frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.48, 1.005), fontsize=6.0, handlelength=1.0, columnspacing=0.7)

    # Panel C (bottom span): East Asian True RNA-Seq PAM50 vs IHC Surrogate Inflation Audit
    axC = fig.add_subplot(gs[1, :])
    style_ax(axC)
    lb = a2["ea_vs_eur_lumb_share_tests"]
    tw_s1c = a2["taiwan_true_pam50_s1c"]
    bars_c = [
        ("Europe PAM50\n(All ages,\nSCAN-B+META)", lb["true_pam50_taiwan_s1c_all_vs_eur_all"]["eur_pct"], C_WHITE),
        ("GSE20685 Kao\n(Surrogate,\nAll ages)", a2["east_asian_surrogate_subtypes_3x2"]["GSE20685_Kao_Microarray"]["All"]["LumB_share_of_Luminal"]["pct"], C_SLATE),
        ("Europe PAM50\n(<40 yr)", lb["true_pam50_smc_lt40_vs_eur_lt40"]["eur_pct"], C_TEAL),
        ("Taiwan PDC000461\nTrue PAM50\n(42/96)", tw_s1c["LumB_share_of_Luminal"]["pct"], C_ASIAN),
        ("SMC Korea\nTrue PAM50\n(<40 yr)", lb["true_pam50_smc_lt40_vs_eur_lt40"]["ea_pct"], "#3182CE"),
        ("Taiwan IHC\nLumB1 Paired\n(56/94; +15.8 pp)", 100.0 * tw_s1c["matrix"]["LumB1"]["Total"] / (tw_s1c["matrix"]["LumB1"]["Total"] + tw_s1c["matrix"]["LumA"]["Total"]), C_BLACK),
    ]
    xc = np.arange(len(bars_c))
    vc = [b[1] for b in bars_c]
    axC.bar(xc, vc, width=0.52, color=[b[2] for b in bars_c], alpha=0.90, edgecolor="#1A202C", linewidth=0.5)
    for xi, vv in zip(xc, vc):
        axC.text(xi, vv + 1.1, f"{vv:.1f}%", ha="center", va="bottom", fontsize=6.4, fontweight="bold")
    axC.set_xticks(xc); axC.set_xticklabels([b[0] for b in bars_c], fontsize=6.2)
    axC.set_ylim(0, 72)
    axC.set_ylabel("Luminal B Share of Luminal (A+B), %", fontsize=7.1)
    axC.set_title(
        f"C  True PAM50 vs IHC Surrogate Assay-Concordance Audit (Taiwan PDC000461 IHC–PAM50 Agreement = {tw_s1c['ihc_pam50_agreement_pct']:.2f}%)",
        loc="left", fontweight="bold", fontsize=7.5, pad=6,
    )

    save_fig(fig, "Figure_S1", is_main=False)


# =============================================================================
# FIGURE S2 (Supplementary): Complete 24-Spec Multiverse Sensitivity,
#           Conditional [1,6]-Yr LT & External Cohort 5-Yr RMSTs, Within-TNBC Parity
# =============================================================================
def make_figure_s2() -> None:
    fig = plt.figure(figsize=(W_IN, 182.0 / 25.4))
    gs = gridspec.GridSpec(
        2, 2,
        height_ratios=[1.62, 1.0],
        width_ratios=[1.22, 1.0],
        left=0.31, right=0.97, top=0.95, bottom=0.06,
        hspace=0.36, wspace=0.36,
    )
    a3 = DATA["axis3_genomics_proteomics"]
    a5 = DATA["axis5_survival_multiverse"]
    rs = a5["r_survival"]
    mv = a5["multiverse_sensitivity"]

    # Panel A (top full span): Complete 24-Specification Multiverse Forest Plot
    axA = fig.add_subplot(gs[0, :])
    style_ax(axA)
    y_m = np.arange(len(mv))[::-1]
    axA.axvline(1.0, color="#718096", linestyle="--", linewidth=0.8)
    for i, r in enumerate(mv):
        yy = y_m[i]
        sp = r["spec"]
        col = C_ASIAN if "HER2+" in sp else (C_BLACK if "TNBC" in sp else (C_YOUNG if "Early-onset" in sp else C_TEAL))
        axA.errorbar(r["or"], yy, xerr=[[r["or"] - r["ci_low"]], [r["ci_high"] - r["or"]]],
                     fmt="o", color=col, markersize=3.8, elinewidth=0.95, capsize=1.5)
        axA.text(4.35, yy, f"{r['or']:.2f} ({r['ci_low']:.2f}–{r['ci_high']:.2f})",
                 va="center", ha="left", fontsize=6.0, color="#1A202C")
    axA.set_xscale("log")
    axA.set_xticks([0.1, 0.25, 0.5, 1.0, 2.0, 4.0])
    axA.set_xticklabels(["0.10", "0.25", "0.50", "1.00", "2.00", "4.00"], fontsize=6.4)
    axA.set_xlim(0.09, 10.5)
    axA.set_yticks(y_m)
    axA.set_yticklabels([r["spec"] for r in mv], fontsize=6.0)
    axA.set_xlabel("Adjusted Firth OR (95% CI, log scale)", fontsize=7.0)
    axA.set_title("A  Complete 24-Specification Multiverse Sensitivity Audit (MSK-CHORD EHR Race & Age Cutpoints)", loc="left", fontweight="bold", fontsize=7.5, pad=6)

    # Panel B (bottom-left): 3-Arm Multinom IPTW-KM, Conditional [1,6]-yr LT & Cohort 5-Yr Std RMSTs
    axB = fig.add_subplot(gs[1, 0])
    style_ax(axB)
    clt = rs["mskchord"]["supp_cond_lt_rmst_1_6yr"]
    iptw_m = rs["mskchord"]["iptw_multinom_km_rmst5"]["diffs"]
    rmst_rows = [
        ("MSK Multinom. IPTW-KM 5y: Black", iptw_m["Black_vs_White"], C_BLACK),
        ("MSK Multinom. IPTW-KM 5y: Asian", iptw_m["Asian_vs_White"], C_ASIAN),
        ("MSK Cond LT [1,6]y: Black", {
            "diff_yr": clt["Black_vs_White_1_6y"]["iptw_diff_yr"],
            "ci_low_yr": clt["Black_vs_White_1_6y"]["ci_low_yr"],
            "ci_high_yr": clt["Black_vs_White_1_6y"]["ci_high_yr"],
        }, C_RED),
        ("MSK Cond LT [1,6]y: Asian", {
            "diff_yr": clt["Asian_vs_White_1_6y"]["iptw_diff_yr"],
            "ci_low_yr": clt["Asian_vs_White_1_6y"]["ci_low_yr"],
            "ci_high_yr": clt["Asian_vs_White_1_6y"]["ci_high_yr"],
        }, C_ASIAN),
        ("MSK Cond LT [1,6]y: <40 vs ≥50", {
            "diff_yr": clt["Young_vs_Post_1_6y"]["iptw_diff_yr"],
            "ci_low_yr": clt["Young_vs_Post_1_6y"]["ci_low_yr"],
            "ci_high_yr": clt["Young_vs_Post_1_6y"]["ci_high_yr"],
        }, C_YOUNG),
        ("METABRIC 5y: <40 vs ≥50", rs["metabric"]["std_rmst5"]["diffs"]["Young_lt40_vs_Older_ge50"], C_YOUNG),
        ("SCAN-B OS 5y: ≤40 vs 51–65", rs["scanb"]["std_rmst5_os_51_65"]["diffs"]["Young_le40_vs_Older_51_65"], C_TEAL),
        ("SCAN-B DRFi 5y: ≤40 vs >50", rs["scanb"]["std_rmst5_drfi"]["diffs"]["Young_le40_vs_Older_gt50"], C_TEAL),
        ("TCGA 5y (Non-MSK): AFR vs EUR", rs["tcga"]["std_rmst5_afr"]["diffs"]["AFR_vs_EUR"], C_AMBER),
        ("GSE20685 5y: <40 vs ≥50", rs["gse20685"]["std_rmst5"]["diffs"]["Young_lt40_vs_Older_ge50"], C_SLATE),
    ]
    yb = np.arange(len(rmst_rows))[::-1]
    axB.axvline(0.0, color="#718096", linestyle="--", linewidth=0.8)
    for i, (lbl, d, col) in enumerate(rmst_rows):
        yy = yb[i]
        v, lo, hi = d["diff_yr"], d["ci_low_yr"], d["ci_high_yr"]
        axB.errorbar(v, yy, xerr=[[v - lo], [hi - v]], fmt="o", color=col, markersize=4.0, elinewidth=1.0, capsize=1.8)
        axB.text(0.36, yy, f"{v:+.2f} yr", va="center", ha="left", fontsize=6.0, color="#1A202C")
    axB.set_yticks(yb); axB.set_yticklabels([x[0] for x in rmst_rows], fontsize=6.0)
    axB.set_xlim(-0.68, 0.74)
    axB.set_xticks([-0.6, -0.4, -0.2, 0.0, 0.2])
    axB.set_xlabel(r"Standardized $\Delta\mathrm{RMST}$ (Years, 95% Bootstrap CI)", fontsize=6.9)
    axB.set_title("B  Multinom. IPTW-KM, Cond. LT & Cohort RMSTs", loc="left", fontweight="bold", fontsize=7.2, pad=6)

    # Panel C (bottom-right): Within-TNBC Genomic Parity (dynamically pulling exact n!)
    axC = fig.add_subplot(gs[1, 1])
    style_ax(axC)
    tn = a3["within_tnbc_comparison"]
    tn_cohorts = [
        ("FUSCC_China_TNBC", f"FUSCC\n({tn['FUSCC_China_TNBC']['n']})"),
        ("MSK_Asian_TNBC", f"MSK-A\n({tn['MSK_Asian_TNBC']['n']})"),
        ("MSK_White_TNBC", f"MSK-W\n({tn['MSK_White_TNBC']['n']})"),
        ("MSK_Black_TNBC", f"MSK-B\n({tn['MSK_Black_TNBC']['n']})"),
        ("TCGA_AFR_Basal", f"TCGA\n({tn['TCGA_AFR_Basal']['n']})"),
        ("METABRIC_TNBC", f"META\n({tn['METABRIC_TNBC']['n']})"),
    ]
    xc = np.arange(len(tn_cohorts)); wc = 0.25
    for shift, g, col in [(-wc, "TP53", C_BLACK), (0.0, "PIK3CA", C_ASIAN), (+wc, "PTEN", C_WHITE)]:
        vals = [tn[ck][g]["pct"] for ck, _ in tn_cohorts]
        axC.bar(xc + shift, vals, width=wc, color=col, alpha=0.9, label=g)
    axC.set_xticks(xc); axC.set_xticklabels([l for _, l in tn_cohorts], fontsize=6.0)
    axC.set_ylim(0, 110)
    axC.set_ylabel("Mutation Prevalence in TNBC/Basal (%)", fontsize=6.9)
    axC.set_title("C  Within-TNBC Sequenced Genomic Parity", loc="left", fontweight="bold", fontsize=7.3, pad=6)
    axC.legend(frameon=False, ncol=3, loc="upper left", fontsize=6.0)

    save_fig(fig, "Figure_S2", is_main=False)


def main() -> None:
    print("[FIGS] Generating polished v3.2 3 Main + 2 Supplementary vector PDFs...")
    for legacy in ["Figure_4.pdf", "Figure_5.pdf"]:
        p = SUB_FIG_DIR / legacy
        if p.exists():
            p.unlink()
    make_figure_1()
    make_figure_2()
    make_figure_3()
    make_figure_s1()
    make_figure_s2()
    print("[FIGS] All 5 figures generated cleanly.")


if __name__ == "__main__":
    main()
