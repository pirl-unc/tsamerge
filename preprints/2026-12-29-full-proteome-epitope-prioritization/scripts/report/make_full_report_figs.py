"""Generate all 15 independent, publication-grade (300 DPI) single-panel PNG figures at exact
1:1 PDF column width (FIG_W = 6.84 in, 2052 px wide at 300 DPI, embedded at 1.000x scale in
ReportLab without bbox expansion or height clamping).

Because every figure renders at exact 1.000x scale with one shared typography palette:
  - Title:  10.6 pt bold
  - Axes:    9.0 pt bold
  - Ticks:   8.2 pt
  - Legend:  8.0 pt
  - Values:  7.6 pt
every chart across the entire 29-page PDF has identical, crisp printed font sizes (~35% larger
than the old height-clamped Figure 1).

Strict Discovery -> Held-Out Blind Validation discipline:
  - Experiment 0 (Leakage Audit):
      * fig00_full_proteome_leakage_audit.png
  - Discovery Cohort ONLY (Sections 4-7, ZERO COLO829/HCC1395 peeking!):
      * fig01_discovery_transforms_combiners_coupling.png
      * fig02_discovery_rna_vs_te_netmhcpan_ba.png
      * fig03_discovery_rna_vs_te_mhcflurry_pres.png
      * fig04_discovery_proc_on_flankblind.png
      * fig05_discovery_proc_on_ensemble.png
      * fig06_discovery_pmhc_factorial.png
      * fig08_discovery_pairwise_synergy.png
      * fig09_discovery_greedy_trajectory.png
  - Experiment 5 (Cysteine Safety Audit):
      * fig11_cysteine_safety_audit.png
  - Final Held-Out Blind Validation Vault ONLY (COLO829 & HCC1395 unlocked ONCE):
      * fig12_blind_validation_full_and_ctas.png
      * fig13_blind_validation_somatic.png
  - Experiment 6 (Mechanistic Generative Cascade vs. Monolithic MS-Trained Models):
      * fig14_mechanistic_cascade_waterfall.png
      * fig15_mechanistic_factorized_deconvolution.png
      * fig16_per_allele_stability_audit.png
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
import numpy as np

PREPRINT_DIR = Path(__file__).resolve().parents[2]
RESULTS_DIR = PREPRINT_DIR / "results"
OUT_DIR = PREPRINT_DIR / "figures"

# Exact 1:1 print geometry (matches ReportLab 6.84 in column width at 1.000x scale)
FIG_W = 6.84
FONT_TITLE = 10.6
FONT_AXIS = 9.0
FONT_TICK = 8.2
FONT_LEGEND = 8.0
FONT_VALUE = 7.6

NAVY = "#0F172A"
SLATE = "#334155"
MUTED = "#94A3B8"
BLUE = "#2563EB"
TEAL = "#0D9488"
AMBER = "#D97706"
CORAL = "#DC2626"
PURPLE = "#7C3AED"
GRID = "#E2E8F0"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": FONT_TICK,
    "axes.edgecolor": "#CBD5E1",
    "axes.linewidth": 0.9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": SLATE,
    "ytick.color": NAVY,
    "axes.labelcolor": NAVY,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 300,
    "figure.constrained_layout.use": True,
    "figure.constrained_layout.h_pad": 0.05,
    "figure.constrained_layout.w_pad": 0.05,
    "figure.constrained_layout.hspace": 0.02,
})


def clean_label(s: str) -> str:
    return (
        s.replace("(Academic Only)", "(Non-Commercial)")
        .replace("(Academic Solo)", "(Solo, Non-Commercial)")
        .replace("Academic All-9 Track (+HLApollo)", "All-9 Models Track (+HLApollo)")
        .replace("log2 Sup)", "log2(1 + Supply))")
    )


def new_fig_with_legend(height: float, legend_rows: int = 2) -> tuple[plt.Figure, plt.Axes, plt.Axes]:
    """Create a 2-row constrained figure with a dedicated non-overlapping top legend band."""
    leg_h = 0.24 * legend_rows + 0.14
    plot_h = max(height - leg_h, 2.5)
    fig, (ax_leg, ax) = plt.subplots(
        2, 1,
        figsize=(FIG_W, height),
        gridspec_kw={"height_ratios": [leg_h, plot_h]},
        layout="constrained",
    )
    ax_leg.axis("off")
    return fig, ax_leg, ax


def finish_titled_legend(
    fig: plt.Figure,
    ax_leg: plt.Axes,
    ax: plt.Axes,
    title: str,
    xlabel: str,
    handles: list | None = None,
    ncol: int = 1,
) -> None:
    """Place title strictly above legend band and center full-width x-axis label underneath."""
    fig.suptitle(title, fontsize=FONT_TITLE, fontweight="bold", color=NAVY)
    if handles is None:
        handles, labels = ax.get_legend_handles_labels()
        ax_leg.legend(
            handles, labels,
            loc="center",
            ncol=ncol,
            frameon=True,
            facecolor="white",
            edgecolor="#CBD5E1",
            fontsize=FONT_LEGEND,
            borderpad=0.42,
            labelspacing=0.30,
            handlelength=1.8,
        )
    else:
        ax_leg.legend(
            handles=handles,
            loc="center",
            ncol=ncol,
            frameon=True,
            facecolor="white",
            edgecolor="#CBD5E1",
            fontsize=FONT_LEGEND,
            borderpad=0.42,
            labelspacing=0.30,
            handlelength=1.8,
        )
    fig.supxlabel(xlabel, fontsize=FONT_AXIS, fontweight="bold", color=NAVY)


def save_fig(fig: plt.Figure, name: str) -> None:
    p = OUT_DIR / name
    # Save at exact FIG_W x H (no bbox_inches='tight') so every figure embeds at 1.000x scale!
    fig.savefig(p, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"  Exported 1:1 300 DPI ({FIG_W:.2f} in) -> {p.name}", flush=True)


# ==============================================================================
# EXPERIMENT 0: LEAKAGE AUDIT (Within-(Gene, Length) Sequence AUROC, Zero RNA)
# ==============================================================================
def fig00_leakage_audit(d: dict) -> None:
    short_map = {
        "NetMHCpan 4.2 Binding Affinity": "NetMHCpan 4.2 BA",
        "MHCflurry 2.5.45 Binding Affinity": "MHCflurry 2.5.45 BA",
        "NetMHCpan 4.2 Eluted Ligand": "NetMHCpan 4.2 EL",
        "CapHLA Eluted Ligand (Smooth %Rank)": "CapHLA EL (Smooth %Rank)",
        "MHCflurry 2.5.45 Presentation (No-Flank)": "MHCflurry 2.5.45 (No-Flank)",
        "BigMHC Eluted Ligand (Smooth %Rank)": "BigMHC EL (Smooth %Rank)",
        "MHCflurry 2.5.45 Presentation (15-aa Flanks)": "MHCflurry 2.5.45 (15-aa Flanks)",
        "MHCPrime Eluted Ligand (Conformer-Transformer)": "MHCPrime EL (Conformer)",
        "MHCflurry 2.5.45 Flanked + MHCPrime (50/50)": "MHCflurry x MHCPrime (50/50)",
        "HLApollo With 10-aa Flanks (Academic Only)": "HLApollo (10-aa Flanks)",
        "MHCPrime + HLApollo Flanked (50/50)": "MHCPrime x HLApollo (50/50)",
    }
    rows = sorted(d["exp0_full_proteome_leakage_audit"], key=lambda r: r["nut_astral_seq_auroc"])
    n = len(rows)
    fig, ax_leg, ax = new_fig_with_legend(6.9, legend_rows=3)
    y = np.arange(n)
    h = 0.27

    v_a = [r["nut_astral_seq_auroc"] for r in rows]
    v_b = [r["nut_biognosys_seq_auroc"] for r in rows]
    v_c = [r["colo_hcc_seq_auroc"] for r in rows]

    ax.barh(y + h, v_a, height=h, color=BLUE, alpha=0.92, label="NUT Carcinoma MS Bioworks (Orbitrap Astral, 4 unpublished lines)")
    ax.barh(y, v_b, height=h, color=TEAL, alpha=0.90, label="NUT Carcinoma Biognosys (DIA 2023, 3 unpublished lines)")
    ax.barh(y - h, v_c, height=h, color=AMBER, alpha=0.88, label="COLO829 & HCC1395 Biognosys (DIA 2026, 2 public lines)")

    ax.set_yticks(y)
    ax.set_yticklabels([short_map.get(r["name"], clean_label(r["name"])) for r in rows], fontsize=FONT_TICK, color=NAVY)
    for tick, r in zip(ax.get_yticklabels(), rows):
        if any(k in r["name"] for k in ("50/50", "MHCPrime Eluted", "HLApollo With", "15-aa Flanks")):
            tick.set_fontweight("bold")

    lo = max(0.55, min(min(v_a), min(v_b), min(v_c)) - 0.03)
    ax.set_xlim(lo, 1.02)
    for i in range(n):
        ax.text(v_a[i] + 0.005, y[i] + h, f"{v_a[i]:.3f}", va="center", fontsize=FONT_VALUE, color=BLUE, fontweight="bold")
        ax.text(v_b[i] + 0.005, y[i], f"{v_b[i]:.3f}", va="center", fontsize=FONT_VALUE, color="#0F766E")
        ax.text(v_c[i] + 0.005, y[i] - h, f"{v_c[i]:.3f}", va="center", fontsize=FONT_VALUE, color="#B45309")

    ax.tick_params(axis="x", labelsize=FONT_TICK)
    ax.grid(axis="x", linestyle="--", color=GRID)
    finish_titled_legend(
        fig, ax_leg, ax,
        "Experiment 0: Training-Leakage Audit Across All 11.0M Rows",
        "Within-(Gene, Peptide Length) Sequence AUROC (Zero RNA, All 11.0M Rows)",
    )
    save_fig(fig, "fig00_full_proteome_leakage_audit.png")


# ==============================================================================
# EXPERIMENT 1 (DISCOVERY ONLY): TRANSFORMS, COMBINERS & ABUNDANCE COUPLING
# ==============================================================================
def fig01_discovery_transforms_combiners_coupling(tcc: dict) -> None:
    specs = [
        ("OpenVax v1 (Naive Swap):\nMHCflurry Prob x sqrt(TPM)",             "P0_V1 | OpenVax v1: MHCflurry Flanked Pres (0..1) x sqrt(TPM)"),
        ("OpenVax v1:\nNetMHCpan BA x sqrt(TPM)",                            "P0_V1 | OpenVax v1: NetMHCpan BA logistic(350,150) x sqrt(TPM)"),
        ("MHCflurry Solo:\n-log10(%Rank) x log2(1 + Supply)",                "P1_MF | -log10(%Rank+0.01) x log2(1+S)"),
        ("MHCflurry x MHCPrime\nx Linear (1 + Supply)",                      "P3_CPL | Mult: Core * Linear (1+S)"),
        ("MHCflurry Solo:\ninv_rank x log2(1 + Supply)",                     "P1_MF | inv_rank^1.0 (f=0.01) x log2(1+S)"),
        ("MHCflurry x MHCPrime\nx sqrt(Supply)",                             "P3_CPL | Mult: Core * sqrt(S) [Vaxrank]"),
        ("Additive Z: z(log Core)\n+ 0.50 z(log2(1 + Supply))",              "P3_CPL | Additive log-z: z(log Core) + 0.50*z(log2 1+S)"),
        ("MHCflurry x MHCPrime\nx (1 + Supply)^0.30",                        "P3_CPL | Mult: Core * (1+S)^0.30 [= log-add 0.30]"),
        ("MHCflurry + MHCPrime (Linear Sum)\ninv_rank x log2(1 + Supply)",   "P2_MF+MP | Arithmetic mean inv_rank (linear sum)"),
        ("MHCflurry x MHCPrime\nx Hill Supply / (Supply + 10)",              "P3_CPL | Mult: Core * Hill S/(S+10)"),
        ("MHCflurry x MHCPrime (Geomean)\ninv_rank x log2(1 + Supply)",      "P2_MF+MP | Geomean inv_rank (multiplicative)"),
        ("MHCflurry x MHCPrime x Pepsickle\nx log2(1 + Supply)",             "P3_CPL | Mult: Core * log2(1+S)^1.0"),
    ]
    ordered = [(lbl, tcc[k]) for lbl, k in specs if k in tcc]
    n = len(ordered)

    fig, ax_leg, ax = new_fig_with_legend(7.8, legend_rows=2)
    y = np.arange(n)
    h = 0.36

    v_comp = [r["nut_composite"] for _, r in ordered]
    v_ast = [r["nut_astral_auprc"] for _, r in ordered]

    ax.barh(y + h / 2, v_comp, height=h, color=BLUE, alpha=0.92, label="Discovery Composite AUPRC (MS Bioworks + Biognosys + NUT CTAs)")
    ax.barh(y - h / 2, v_ast, height=h, color=TEAL, alpha=0.90, label="NUT Carcinoma MS Bioworks (Orbitrap Astral Full Proteome)")

    ax.set_yticks(y)
    ax.set_yticklabels([lbl for lbl, _ in ordered], fontsize=FONT_TICK, color=NAVY)
    for tick, (lbl, _) in zip(ax.get_yticklabels(), ordered):
        if any(k in lbl for k in ("OpenVax v1", "Pepsickle", "(Geomean)", "sqrt(Supply)")):
            tick.set_fontweight("bold")

    ax.set_xlim(0, max(max(v_comp), max(v_ast)) + 0.072)
    for i, (_, r) in enumerate(ordered):
        ax.text(r["nut_composite"] + 0.004, y[i] + h / 2, f"{r['nut_composite']:.4f}", va="center", fontsize=FONT_VALUE, color=BLUE, fontweight="bold")
        ax.text(r["nut_astral_auprc"] + 0.004, y[i] - h / 2, f"{r['nut_astral_auprc']:.4f}", va="center", fontsize=FONT_VALUE, color="#0F766E")

    ax.tick_params(axis="x", labelsize=FONT_TICK)
    ax.grid(axis="x", linestyle="--", color=GRID)
    finish_titled_legend(
        fig, ax_leg, ax,
        "Experiment 1 (Discovery): Uncompression, Combiners & Supply Scaling",
        "Discovery Cohort AUPRC (NUT Carcinoma Only; Supply = peptide_tpm x exp(0.5 x SimpleTE))",
    )
    save_fig(fig, "fig01_discovery_transforms_combiners_coupling.png")


# ==============================================================================
# EXPERIMENT 2 (DISCOVERY ONLY): RNA vs TRANSLATION EFFICIENCY (SimpleTE vs RiboNN)
# ==============================================================================
def _plot_discovery_te(d: dict, anchor_key: str, title: str, xlabel: str, out_name: str) -> None:
    rows = d["exp2_rna_vs_te_full_proteome"][anchor_key]["rows"]
    keep_specs = [
        ("Zero RNA (pMHC Only)",                             "Zero RNA (MHC Only)"),
        ("Zero RNA + orfdata SimpleTE v3",                   "Zero RNA + orfdata SimpleTE (human, sequence-only)"),
        ("Zero RNA + RiboNN (sequence-only)",                "Zero RNA + RiboNN (sequence-only)"),
        ("Bulk Gene TPM:\nlog2(1 + Gene TPM)",               "Bulk Gene TPM: log2(1 + Gene TPM)"),
        ("Peptide TPM\n(Coding Isoform & Paralog Sum)",      "Peptide TPM (Paralog/Isoform Sum; alt_tpm for Somatic)"),
        ("Peptide TPM x SimpleTE v3\n(human, alpha = 0.5)",  "RNA x orfdata SimpleTE (human, alpha = 0.5)"),
        ("Peptide TPM x SimpleTE v3\n(human, alpha = 1.0)",  "RNA x orfdata SimpleTE (human, alpha = 1.0)"),
        ("Peptide TPM x SimpleTE v3\n(joint, alpha = 1.0)",  "RNA x orfdata SimpleTE (joint human+mouse, alpha = 1.0)"),
        ("Peptide TPM x RiboNN\n(per-tx sum, alpha = 1.0)",  "RNA x RiboNN (per-transcript sum, alpha = 1.0)"),
    ]
    rmap = {r["name"]: r for r in rows}
    ordered = [(lbl, rmap[k]) for lbl, k in keep_specs if k in rmap]
    n = len(ordered)

    fig, ax_leg, ax = new_fig_with_legend(6.5, legend_rows=2)
    y = np.arange(n)
    h = 0.36

    v_ast = [r["nut_astral_full"] for _, r in ordered]
    v_cta = [r["nut_cta"] for _, r in ordered]

    ax.barh(y + h / 2, v_cta, height=h, color=AMBER, alpha=0.88, label="NUT Carcinoma CTAs & NUTM1 (4 lines)")
    ax.barh(y - h / 2, v_ast, height=h, color=BLUE, alpha=0.92, label="NUT Carcinoma MS Bioworks (Orbitrap Astral Full Proteome, 4 lines)")

    ax.set_yticks(y)
    ax.set_yticklabels([lbl for lbl, _ in ordered], fontsize=FONT_TICK, color=NAVY)
    for tick, (lbl, _) in zip(ax.get_yticklabels(), ordered):
        if any(k in lbl for k in ("Paralog Sum", "alpha = 0.5", "RiboNN\n(per-tx")):
            tick.set_fontweight("bold")

    xmax = max(max(v_ast), max(v_cta)) * 1.26
    ax.set_xlim(0, xmax)
    pad = xmax * 0.014
    for i, (_, r) in enumerate(ordered):
        ax.text(r["nut_cta"] + pad, y[i] + h / 2, f"{r['nut_cta']:.4f}", va="center", fontsize=FONT_VALUE, color="#B45309")
        ax.text(r["nut_astral_full"] + pad, y[i] - h / 2, f"{r['nut_astral_full']:.4f}", va="center", fontsize=FONT_VALUE, color=BLUE, fontweight="bold")

    ax.tick_params(axis="x", labelsize=FONT_TICK)
    ax.grid(axis="x", linestyle="--", color=GRID)
    finish_titled_legend(fig, ax_leg, ax, title, xlabel)
    save_fig(fig, out_name)


def fig02_discovery_rna_vs_te_ba(d: dict) -> None:
    _plot_discovery_te(
        d, "netmhcpan_ba",
        "Experiment 2A (Discovery): RNA vs. SimpleTE v3 vs. RiboNN on NetMHCpan 4.2 BA",
        "Discovery AUPRC on Fixed NetMHCpan 4.2 BA (HLA-C = 0.50; NUT Carcinoma Only)",
        "fig02_discovery_rna_vs_te_netmhcpan_ba.png",
    )


def fig03_discovery_rna_vs_te_mf(d: dict) -> None:
    _plot_discovery_te(
        d, "mhcflurry_pres",
        "Experiment 2B (Discovery): RNA vs. SimpleTE v3 vs. RiboNN on MHCflurry Flanked",
        "Discovery AUPRC on Fixed MHCflurry 2.5.45 Flanked (HLA-C = 0.50; NUT Carcinoma Only)",
        "fig03_discovery_rna_vs_te_mhcflurry_pres.png",
    )


# ==============================================================================
# EXPERIMENT 3 (DISCOVERY ONLY): 13 ANTIGEN PROCESSING PREDICTORS (2-Bar Clean)
# ==============================================================================
def _plot_discovery_proc(d: dict, base_key: str, title: str, xlabel: str, out_name: str, highlight_cols: tuple) -> None:
    short_names = {
        "None (Baseline + RNA Only)": "Baseline + RNA Only\n(No Processing)",
        "MHCflurry 2.5.45 Processing (With 15-aa Flanks)": "MHCflurry 2.5.45\nProcessing (15-aa)",
        "Pepsickle Human Joint N+C Cleavage (nterm_cterm)": "Pepsickle Human\nN+C Cleavage",
        "Pepsickle Human C-Terminal Cleavage (cterm)": "Pepsickle Human\nC-Term Cleavage",
        "Pepsickle Human Internal Survival (1 - max internal)": "Pepsickle Human\nInternal Survival",
        "Pepsickle Human Legacy (cterm_max_internal)": "Pepsickle Human\nLegacy Mode",
        "NetCleave_I (C-Terminal Proteasome)": "NetCleave_I\n(C-Term Proteasome)",
        "DeepTAP Precursor Max (0-4 aa)": "DeepTAP Precursor\nMax (0-4 aa)",
        "DeepTAP Mature Peptide Only (0 aa)": "DeepTAP Mature\nPeptide (0 aa)",
        "HumanTAPSMM Precursor Max (0-4 aa)": "HumanTAPSMM\nPrecursor (0-4 aa)",
        "ERAMER ERAP1 Trimming (mean 3-4 aa)": "ERAMER ERAP1\nTrimming (3-4 aa)",
        "MEROPS Cathepsin L C-Term Junction PWM (8-aa)": "MEROPS Cathepsin L\nC-Term PWM",
        "NRDC Internal Dibasic Absence (no [KR][KR])": "NRDC Dibasic\nAbsence",
        "Mechanistic (50% Pepsickle C-Term + 50% DeepTAP)": "Pepsickle C-Term +\nDeepTAP (50/50)",
    }
    rows = d["exp3_fixed_baseline_plus_processing"][base_key]["rows"]
    base = next(r for r in rows if r["col"] is None)
    others = sorted([r for r in rows if r["col"] is not None], key=lambda r: r["nut_composite"])
    ordered = [base] + others[-10:]
    n = len(ordered)

    fig, ax_leg, ax = new_fig_with_legend(7.4, legend_rows=2)
    y = np.arange(n)
    h = 0.36

    v_comp = [r["nut_composite"] for r in ordered]
    v_ast = [r["nut_astral_full"] for r in ordered]

    ax.axvline(base["nut_composite"], color=BLUE, linestyle=":", linewidth=1.2, alpha=0.75)
    ax.axvline(base["nut_astral_full"], color=TEAL, linestyle=":", linewidth=1.2, alpha=0.75)

    ax.barh(y + h / 2, v_comp, height=h, color=BLUE, alpha=0.92, label="Discovery Composite AUPRC (MS Bioworks + Biognosys + NUT CTAs)")
    ax.barh(y - h / 2, v_ast, height=h, color=TEAL, alpha=0.90, label="NUT Carcinoma MS Bioworks (Orbitrap Astral Full Proteome)")

    lbls = [
        short_names.get(r["name"], r["name"])
        if r["col"] is None
        else f"{short_names.get(r['name'], r['name'])} (beta={r['selected_beta']:.2f})"
        for r in ordered
    ]
    ax.set_yticks(y)
    ax.set_yticklabels(lbls, fontsize=FONT_TICK, color=NAVY)
    for tick, r in zip(ax.get_yticklabels(), ordered):
        if r["col"] in highlight_cols:
            tick.set_fontweight("bold")

    xmin = max(0.0, min(min(v_comp), min(v_ast)) - 0.020)
    xmax = max(max(v_comp), max(v_ast)) + 0.038
    ax.set_xlim(xmin, xmax)
    pad = (xmax - xmin) * 0.018
    for i, r in enumerate(ordered):
        ax.text(r["nut_composite"] + pad, y[i] + h / 2, f"{r['nut_composite']:.4f}", va="center", fontsize=FONT_VALUE, color=BLUE, fontweight="bold" if r["col"] in highlight_cols else "normal")
        ax.text(r["nut_astral_full"] + pad, y[i] - h / 2, f"{r['nut_astral_full']:.4f}", va="center", fontsize=FONT_VALUE, color="#0F766E")

    ax.tick_params(axis="x", labelsize=FONT_TICK)
    ax.grid(axis="x", linestyle="--", color=GRID)
    finish_titled_legend(fig, ax_leg, ax, title, xlabel)
    save_fig(fig, out_name)


def fig04_discovery_proc_on_flankblind(d: dict) -> None:
    _plot_discovery_proc(
        d, "mhcprime_rna",
        "Experiment 3A (Discovery): Processing Added to Flank-Blind MHCPrime x RNA",
        "Discovery AUPRC on Fixed Flank-Blind MHCPrime x RNA (NUT Carcinoma Only)",
        "fig04_discovery_proc_on_flankblind.png",
        (None, "mf_flank_proc", "pep_human_nterm_cterm", "pep_human_cterm"),
    )


def fig05_discovery_proc_on_ensemble(d: dict) -> None:
    _plot_discovery_proc(
        d, "mf50_prime50_rna",
        "Experiment 3B (Discovery): Processing Added to Flanked MHCflurry x MHCPrime",
        "Discovery AUPRC on Fixed MHCflurry (50%) x MHCPrime (50%) x RNA",
        "fig05_discovery_proc_on_ensemble.png",
        (None, "pep_human_nterm_cterm", "pep_human_cterm", "mf_flank_proc", "netcleave_i"),
    )


# ==============================================================================
# EXPERIMENT 4 (DISCOVERY ONLY): 9-MODEL pMHC FACTORIAL
# ==============================================================================
def fig06_discovery_pmhc_factorial(d: dict) -> None:
    short_m = {
        "nmp42_ba": "NetMHCpan 4.2 BA",
        "mf_ba": "MHCflurry 2.5.45 BA",
        "nmp42_el": "NetMHCpan 4.2 EL",
        "caphla_el": "CapHLA EL\n(Smooth %Rank)",
        "bigmhc_el": "BigMHC EL\n(Smooth %Rank)",
        "mf_noflank": "MHCflurry\n(No-Flank)",
        "mf_flank": "MHCflurry\n(15-aa Flanks)",
        "mhcprime": "MHCPrime EL\n(Conformer)",
        "hlapollo": "HLApollo\n(10-aa Flanks)",
    }
    rows = sorted(d["exp4_pmhc_factorial_full_proteome"], key=lambda r: r["modes"]["mhc_rna"]["nut_composite"])
    n = len(rows)
    fig, ax_leg, ax = new_fig_with_legend(7.5, legend_rows=4)
    y = np.arange(n)
    h = 0.26

    m_only = [r["modes"]["mhc_only"]["nut_composite"] for r in rows]
    mr_only = [r["modes"]["mhc_rna"]["nut_composite"] for r in rows]
    mr_pep = [r["modes"]["mhc_rna_pepnc"]["nut_composite"] for r in rows]
    mr_mfp = [r["modes"]["mhc_rna_mfproc"]["nut_composite"] for r in rows]

    ax.barh(y - h, m_only, height=h, color="#94A3B8", alpha=0.88, label="pMHC Only (Zero RNA, Zero Processing)")
    ax.barh(y, mr_only, height=h, color=BLUE, alpha=0.92, label="+RNA (Peptide TPM x exp(0.5 x SimpleTE))")
    ax.barh(y + h, mr_mfp, height=h, color=CORAL, alpha=0.90, label="+RNA + MHCflurry 15-aa Processing (beta=0.75)")
    ax.scatter(mr_pep, y, color=TEAL, edgecolor="white", linewidth=0.9, s=46, zorder=5, label="+RNA + Pepsickle Joint N+C Cleavage (beta=0.25)")

    ax.set_yticks(y)
    ax.set_yticklabels([short_m.get(r["key"], clean_label(r["name"])) for r in rows], fontsize=FONT_TICK, color=NAVY)
    for tick, r in zip(ax.get_yticklabels(), rows):
        if r["key"] in ("mf_flank", "mhcprime", "hlapollo"):
            tick.set_fontweight("bold")

    xmax = max(max(mr_only), max(mr_mfp)) + 0.068
    ax.set_xlim(0, xmax)
    for i in range(n):
        ax.text(m_only[i] + 0.004, y[i] - h, f"{m_only[i]:.3f}", va="center", fontsize=FONT_VALUE, color=SLATE)
        best_mid = max(mr_only[i], mr_pep[i])
        ax.text(best_mid + 0.005, y[i], f"{mr_only[i]:.3f} / {mr_pep[i]:.3f}", va="center", fontsize=FONT_VALUE, color=BLUE, fontweight="bold")
        ax.text(mr_mfp[i] + 0.004, y[i] + h, f"{mr_mfp[i]:.3f}", va="center", fontsize=FONT_VALUE, color="#991B1B", fontweight="bold")

    ax.tick_params(axis="x", labelsize=FONT_TICK)
    ax.grid(axis="x", linestyle="--", color=GRID)
    finish_titled_legend(
        fig, ax_leg, ax,
        "Experiment 4A (Discovery): All 9 pMHC Models x RNA x Processing",
        "Discovery Composite AUPRC (NUT Carcinoma, 7.42M Rows; blue/teal = +RNA / +Pepsickle)",
    )
    save_fig(fig, "fig06_discovery_pmhc_factorial.png")


def fig08_discovery_pairwise_synergy(d: dict) -> None:
    p = d["exp5_pairwise_synergy"]
    short_names = [
        "NetMHCpan\n4.2 BA",
        "MHCflurry\nBA",
        "NetMHCpan\n4.2 EL",
        "CapHLA\n(Smooth)",
        "BigMHC\n(Smooth)",
        "MHCflurry\nNo-Flank",
        "MHCflurry\n15-aa Flanks",
        "MHCPrime\nEL",
        "HLApollo\n10-aa Flanks",
    ]
    mat = np.array(p["nut_composite"], dtype=float)
    n = len(short_names)
    vmax = float(np.nanmax(mat))
    best_i, best_j, best_v = 0, 1, -1.0
    for i in range(n):
        for j in range(i + 1, n):
            if mat[i, j] > best_v:
                best_i, best_j, best_v = i, j, mat[i, j]

    fig, ax = plt.subplots(figsize=(FIG_W, 6.7), layout="constrained")
    im = ax.imshow(mat, cmap="YlGnBu", vmin=max(0.01, float(np.nanmin(mat)) * 0.8), vmax=vmax * 1.04, aspect="equal")

    ax.set_xticks(np.arange(n))
    ax.set_yticks(np.arange(n))
    ax.set_xticklabels(short_names, fontsize=FONT_TICK, color=NAVY, rotation=32, ha="right")
    ax.set_yticklabels(short_names, fontsize=FONT_TICK, color=NAVY)

    mid = 0.55 * vmax
    for i in range(n):
        for j in range(n):
            val = mat[i, j]
            txt_col = "white" if val >= mid else NAVY
            fw = "bold" if (i == j or val >= best_v * 0.92) else "normal"
            suffix = "\n(solo)" if i == j else ""
            ax.text(j, i, f"{val:.3f}{suffix}", ha="center", va="center", fontsize=FONT_VALUE if i != j else 7.1, color=txt_col, fontweight=fw)

    for (r_idx, c_idx) in [(best_i, best_j), (best_j, best_i)]:
        ax.add_patch(Rectangle((c_idx - 0.48, r_idx - 0.48), 0.96, 0.96, fill=False, edgecolor=CORAL, linewidth=2.6))

    cbar = fig.colorbar(im, ax=ax, fraction=0.044, pad=0.03)
    cbar.set_label("NUT Carcinoma Discovery Composite AUPRC", fontsize=FONT_AXIS, fontweight="bold", color=NAVY)
    cbar.ax.tick_params(labelsize=FONT_TICK)
    b1 = short_names[best_i].replace("\n", " ")
    b2 = short_names[best_j].replace("\n", " ")
    fig.suptitle(
        f"Experiment 4B (Discovery): 9 x 9 Pairwise pMHC Synergy (7.42M Rows)\n"
        f"#1 Pair (Red): {b1} x {b2} ({best_v:.3f}); Diagonal = Solo",
        fontsize=FONT_TITLE, fontweight="bold", color=NAVY,
    )
    save_fig(fig, "fig08_discovery_pairwise_synergy.png")


def fig09_discovery_greedy_trajectory(d: dict) -> None:
    tracks = d["exp6_greedy_tracks"]
    t_open = tracks["open_source"]["trace"]
    t_all = tracks["academic_all"]["trace"]
    t_pan = tracks["pan_mammalian"]["trace"]

    fig, ax_leg, ax = new_fig_with_legend(5.5, legend_rows=3)
    steps_o = [r["step"] for r in t_open]
    steps_a = [r["step"] for r in t_all]
    steps_p = [r["step"] for r in t_pan]

    ax.plot(steps_o, [r["nut_composite"] for r in t_open], "-o", color=BLUE, linewidth=2.4, markersize=7, label="Open-Source (MHCflurry x MHCPrime): Composite")
    ax.plot(steps_o, [r["nut_astral_full"] for r in t_open], "--s", color=BLUE, linewidth=1.7, markersize=5.2, alpha=0.65, label="Open-Source: NUT Carcinoma MS Bioworks")

    ax.plot(steps_a, [r["nut_composite"] for r in t_all], "-^", color=TEAL, linewidth=2.3, markersize=7, label="All-9 Models (+HLApollo): Composite")
    ax.plot(steps_a, [r["nut_astral_full"] for r in t_all], "--d", color=TEAL, linewidth=1.7, markersize=5.2, alpha=0.65, label="All-9 Models (+HLApollo): MS Bioworks")

    ax.plot(steps_p, [r["nut_composite"] for r in t_pan], "-v", color=AMBER, linewidth=2.2, markersize=6.5, label="Pan-Mammalian (MHCflurry x NetMHCpan): Composite")
    ax.plot(steps_p, [r["nut_astral_full"] for r in t_pan], "--p", color=AMBER, linewidth=1.7, markersize=5.2, alpha=0.65, label="Pan-Mammalian: NUT Carcinoma MS Bioworks")

    ax.annotate(f"{t_open[0]['nut_composite']:.3f}", (t_open[0]["step"], t_open[0]["nut_composite"]), textcoords="offset points", xytext=(10, -10), ha="left", fontsize=FONT_VALUE, color=BLUE, fontweight="bold")
    ax.annotate(f"{t_open[1]['nut_composite']:.3f}", (t_open[1]["step"], t_open[1]["nut_composite"]), textcoords="offset points", xytext=(-4, 9), ha="center", fontsize=FONT_VALUE, color=BLUE, fontweight="bold")
    ax.annotate(f"{t_open[-1]['nut_composite']:.3f}", (t_open[-1]["step"], t_open[-1]["nut_composite"]), textcoords="offset points", xytext=(0, 8), ha="center", fontsize=FONT_VALUE, color=BLUE, fontweight="bold")
    ax.annotate(f"{t_all[2]['nut_composite']:.3f}", (t_all[2]["step"], t_all[2]["nut_composite"]), textcoords="offset points", xytext=(0, 8), ha="center", fontsize=FONT_VALUE, color="#0F766E", fontweight="bold")
    ax.annotate(f"{t_all[-1]['nut_composite']:.3f}", (t_all[-1]["step"], t_all[-1]["nut_composite"]), textcoords="offset points", xytext=(0, 8), ha="center", fontsize=FONT_VALUE, color="#0F766E", fontweight="bold")
    ax.annotate(f"{t_pan[-1]['nut_composite']:.3f}", (t_pan[-1]["step"], t_pan[-1]["nut_composite"]), textcoords="offset points", xytext=(6, 4), ha="left", fontsize=FONT_VALUE, color="#B45309", fontweight="bold")

    ax.set_xticks(range(1, 9))
    ax.set_xticklabels([f"Step {i}" for i in range(1, 9)], fontsize=FONT_TICK, fontweight="bold", color=NAVY)
    all_v = [r["nut_composite"] for r in t_open + t_all + t_pan] + [r["nut_astral_full"] for r in t_open + t_all + t_pan]
    ax.set_ylim(min(all_v) * 0.88, max(all_v) * 1.13)
    ax.set_xlim(0.7, 8.6)
    ax.set_ylabel("Discovery AUPRC (HLA-C 0.50 x RNA)", fontsize=FONT_AXIS, fontweight="bold", color=NAVY)
    ax.tick_params(axis="y", labelsize=FONT_TICK)
    ax.grid(True, linestyle="--", color=GRID)
    finish_titled_legend(
        fig, ax_leg, ax,
        "Experiment 4C (Discovery): Greedy Ensemble Selection Trajectory",
        "Greedy Forward Selection Step (Unpublished NUT Carcinoma Only)",
        ncol=2,
    )
    save_fig(fig, "fig09_discovery_greedy_trajectory.png")


# ==============================================================================
# EXPERIMENT 5: CYSTEINE BLIND-SPOT AUDIT
# ==============================================================================
def fig11_cysteine_safety_audit(vault: list[dict]) -> None:
    vmap = {r["name"]: r for r in vault}
    specs = [
        ("NetMHCpan 4.2 EL Uncompressed",                              "NetMHCpan 4.2 EL Uncompressed (inv_rank x HLA-C 0.50 x log2 Sup)"),
        ("MHCflurry x MHCPrime x Pepsickle\n(Open-Source + 10% BA)",   "MHCflurry x MHCPrime x Pepsickle (Open-Source Default)"),
        ("Three-Model\n(+HLApollo + 10% BA)",                          "MHCflurry x MHCPrime x HLApollo x Pepsickle (Three-Model)"),
        ("MHCflurry 2.5.45 Flanked Solo",                              "MHCflurry 2.5.45 Flanked Uncompressed (inv_rank x log2 Sup)"),
        ("Explicit Cysteine Rescue (50/50 BA)\n[Calibrated Winner]",   "MHCflurry x MHCPrime x Pepsickle + Cysteine Rescue (50/50 BA)"),
        ("In-Vitro Gold:\nNetMHCpan 4.2 BA",                           "NetMHCpan 4.2 BA Uncompressed (inv_rank x HLA-C 0.50 x log2 Sup)"),
        ("Explicit Cysteine Rescue (max BA)\n[Over-Boosts Cysteine]",  "MHCflurry x MHCPrime x Pepsickle + Cysteine Rescue (max BA)"),
    ]
    ordered = [(lbl, vmap[k]) for lbl, k in specs if k in vmap]
    n = len(ordered)

    fig, ax_leg, ax = new_fig_with_legend(6.2, legend_rows=3)
    y = np.arange(n)
    h = 0.35

    v1 = [r["cys_top1pct"] for _, r in ordered]
    v5 = [r["cys_top5pct"] for _, r in ordered]

    ax.axvline(1.0, color=SLATE, linestyle="--", linewidth=1.2, zorder=1, label="Neutral (1.00x = zero Cysteine penalty)")
    ax.barh(y + h / 2, v5, height=h, color=TEAL, alpha=0.88, zorder=2, label="Cysteine Relative Selection in Top 5% (NetMHCpan 4.2 BA <= 0.5%)")
    ax.barh(y - h / 2, v1, height=h, color=BLUE, alpha=0.92, zorder=2, label="Cysteine Relative Selection in Top 1% (NetMHCpan 4.2 BA <= 0.5%)")

    ax.set_yticks(y)
    ax.set_yticklabels([lbl for lbl, _ in ordered], fontsize=FONT_TICK, color=NAVY)
    for tick, (lbl, _) in zip(ax.get_yticklabels(), ordered):
        if any(k in lbl for k in ("50/50 BA", "Gold:", "Open-Source")):
            tick.set_fontweight("bold")

    ax.set_xlim(0, max(2.15, max(max(v1), max(v5)) + 0.38))
    wb = dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.88)
    for i, (_, r) in enumerate(ordered):
        ax.text(v5[i] + 0.03, y[i] + h / 2, f"{v5[i]:.2f}x", va="center", fontsize=FONT_VALUE, color="#0F766E", bbox=wb, zorder=4)
        ax.text(v1[i] + 0.03, y[i] - h / 2, f"{v1[i]:.2f}x", va="center", fontsize=FONT_VALUE, color=BLUE, fontweight="bold", bbox=wb, zorder=4)

    ax.tick_params(axis="x", labelsize=FONT_TICK)
    ax.grid(axis="x", linestyle="--", color=GRID)
    finish_titled_legend(
        fig, ax_leg, ax,
        "Experiment 5: Cysteine Blind-Spot Audit (50/50 BA Rescue vs. max BA)",
        "Relative Selection of Cysteine vs. Non-Cysteine Strong Binders (BA <= 0.50%)",
    )
    save_fig(fig, "fig11_cysteine_safety_audit.png")


# ==============================================================================
# EXPERIMENT 6: PIECE-BY-PIECE MECHANISTIC DOGMA vs. MONOLITHIC MS-TRAINED MODELS
# ==============================================================================
def fig14_mechanistic_cascade_waterfall(dogma: dict, part: dict) -> None:
    dm = dogma["models"]
    pm = part["models"]
    specs = [
        ("1. Pure In-Vitro Dual BA (Zero RNA)",                                       dm, "A00 | Supply: Zero RNA (Dual BA Only)", "mech"),
        ("2. + Peptide TPM x RiboNN\n+ Bekker-Jensen",                                dm, "A13 | Supply: RiboNN Nascent x Bekker-Jensen Multiplicative (w=0.25)", "mech"),
        ("3. + 0%-MS 20S Proteasome\n+ Coupled TAP/ERAP + NRDC",                      dm, "B16 | Proc (DOGMA COUPLED SUM k=0..4): 0%-MS 20S + TAP + ERAP1 + NRDC", "mech"),
        ("4. CHAIN 0 (100% Zero-MS):\n20S + TAP + ERAP -> 3-BA Part. + t1/2",         pm, "P03 | CHAIN 0 (0% MS): Partition(Z_mean) 3-BA + t1/2(AB) + 20S Hand", "mech_hero"),
        ("5. CHAIN 1 (Epitope Proteasome):\nPepsickle + NetCleave -> 3-BA + t1/2",    pm, "P10 | CHAIN 1 (Epi-Prot): Partition(Z_mean) + SimpleTE (Zero-GPU)", "mech_hero"),
        ("6. CHAIN 2 (ZERO MS-EL pMHC):\n15-aa Proc -> 3-BA Partition + t1/2",        pm, "P15 | CHAIN 2 (Flanked Proc): Partition(Z_mean) 3-BA + t1/2(AB) x log2^1.25", "mech_hero"),
        ("7. CHAIN 2 (Full Sum Z_tot Partition,\nNO %Rank Anywhere)",                 pm, "P14 | CHAIN 2 (Flanked Proc): Partition(Z_tot) 3-BA + t1/2(AB) [Full Sum Z_a!]", "ms_obs"),
        ("MS-Trained (Flank-Blind):\nNetMHCpan 4.2 EL x RiboNN",                      dm, "M01 | MS-Trained (Flank-Blind): NetMHCpan 4.2 EL x RiboNN", "ms"),
        ("MS-Trained (Flank-Blind):\nMHCPrime Conformer x RiboNN",                    dm, "M03 | MS-Trained (Flank-Blind): MHCPrime Conformer x RiboNN", "ms"),
        ("MS-Trained (15-aa Flanks):\nMHCflurry 2.5.45 x RiboNN",                     dm, "M04 | MS-Trained (15-aa Flanks): MHCflurry 2.5.45 x RiboNN", "ms"),
        ("MS-Trained (10-aa Flanks):\nHLApollo x RiboNN",                             dm, "M05 | MS-Trained (10-aa Flanks): HLApollo x RiboNN", "ms"),
        ("Frozen Open-Source Ensemble\n(MHCflurry x MHCPrime x Pepsickle)",           dm, "M06 | Frozen Open-Source Ensemble (SimpleTE)", "ens"),
        ("Open-Source Ensemble + RiboNN\n+ Bekker-Jensen + HLA-A/B t1/2",             pm, "P19 | Open-Source Ensemble + RiboNN + BJ + HLA-A/B-Gated t1/2 Sat", "ens"),
        ("Three-Model Ensemble + RiboNN\n+ Bekker-Jensen + HLA-A/B t1/2",             pm, "P20 | Three-Model Ensemble + RiboNN + BJ + HLA-A/B-Gated t1/2 Sat", "ens"),
    ]
    ordered = [(lbl, src[k], grp) for lbl, src, k, grp in specs if k in src]
    n = len(ordered)

    fig, ax_leg, ax = new_fig_with_legend(8.1, legend_rows=2)
    y = np.arange(n)
    h = 0.36

    v_p500 = [r["blind_p500"] / 100.0 for _, r, _ in ordered]
    v_bld = [r["blind_full"] for _, r, _ in ordered]

    ax.barh(y + h / 2, v_p500, height=h, color=TEAL, alpha=0.88, label="Held-Out Top-500 Precision (P@500, COLO829 & HCC1395, 3.58M rows)")
    ax.barh(y - h / 2, v_bld, height=h, color=BLUE, alpha=0.92, label="Held-Out Full-Proteome AUPRC (COLO829 & HCC1395, 3.58M rows)")

    sep_y = sum(1 for _, _, g in ordered if g not in ("ms", "ens")) - 0.5
    ax.axhline(sep_y, color=SLATE, linestyle="--", linewidth=1.1, alpha=0.8)

    ax.set_yticks(y)
    ax.set_yticklabels([lbl for lbl, _, _ in ordered], fontsize=FONT_TICK, color=NAVY)
    for tick, (_, _, grp) in zip(ax.get_yticklabels(), ordered):
        if grp in ("mech_hero", "ms_obs", "ens"):
            tick.set_fontweight("bold")

    ax.set_xlim(0, 1.09)
    for i, (_, r, grp) in enumerate(ordered):
        ax.text(r["blind_p500"] / 100.0 + 0.012, y[i] + h / 2, f"{r['blind_p500']:.1f}% (PRM {r['prm_rho']:+.2f})", va="center", fontsize=FONT_VALUE, color="#0F766E", fontweight="bold" if grp in ("mech_hero", "ms_obs", "ens") else "normal")
        ax.text(r["blind_full"] + 0.012, y[i] - h / 2, f"{r['blind_full']:.3f}", va="center", fontsize=FONT_VALUE, color=BLUE, fontweight="bold" if grp in ("mech_hero", "ms_obs", "ens") else "normal")

    ax.tick_params(axis="x", labelsize=FONT_TICK)
    ax.grid(axis="x", linestyle="--", color=GRID)
    finish_titled_legend(
        fig, ax_leg, ax,
        "Experiment 6A: Mechanistic Dogma Chains vs. Monolithic MS Models",
        "Held-Out Blind Full-Proteome Performance (Top-500 Precision Fraction & AUPRC)",
    )
    save_fig(fig, "fig14_mechanistic_cascade_waterfall.png")


def fig15_mechanistic_factorized_deconvolution(dogma: dict, part: dict) -> None:
    dm = dogma["models"]
    pm = part["models"]
    pts = [
        ("CHAIN 0 (100% Zero-MS)\nPRM +0.69",                         pm, "P03 | CHAIN 0 (0% MS): Partition(Z_mean) 3-BA + t1/2(AB) + 20S Hand",              TEAL,   "D", (-14, 14),  "right",  True),
        ("CHAIN 1 (Epitope Proteasome)\nPRM +0.72",                   pm, "P10 | CHAIN 1 (Epi-Prot): Partition(Z_mean) + SimpleTE (Zero-GPU)",                 TEAL,   "s", (12, 16),   "left",   True),
        ("CHAIN 2 (ZERO MS-EL pMHC)\nER Partition + t1/2, PRM +0.65", pm, "P12 | CHAIN 2 (Flanked Proc): Partition(Z_mean) 3-BA + t1/2(AB) [Prot. Z_a!]",     TEAL,   "P", (8, 30),    "center", True),
        ("CHAIN 2 + Step 5\n[MS Bias ON]",                            pm, "P17 | CHAIN 2 + Step 5 Allele-Deconfounded MS Bias (ON)",                           AMBER,  "^", (-8, -28),  "center", True),
        ("NetMHCpan 4.2 EL",                                          dm, "M01 | MS-Trained (Flank-Blind): NetMHCpan 4.2 EL x RiboNN",                       BLUE,   "o", (-10, 8),   "right",  False),
        ("MHCflurry 2.5.45\n(15-aa Flanks)",                          dm, "M04 | MS-Trained (15-aa Flanks): MHCflurry 2.5.45 x RiboNN",                      BLUE,   "s", (-10, 6),   "right",  True),
        ("HLApollo\n(10-aa Flanks)",                                  dm, "M05 | MS-Trained (10-aa Flanks): HLApollo x RiboNN",                              PURPLE, "P", (-28, 78),  "center", True),
        ("Open-Source Ensemble\n+ HLA-A/B t1/2",                      pm, "P19 | Open-Source Ensemble + RiboNN + BJ + HLA-A/B-Gated t1/2 Sat",                 CORAL,  "*", (28, -38),  "center", True),
        ("Three-Model Ensemble\n+ HLA-A/B t1/2",                      pm, "P20 | Three-Model Ensemble + RiboNN + BJ + HLA-A/B-Gated t1/2 Sat",                 CORAL,  "*", (12, 4),    "left",   True),
    ]

    fig, ax = plt.subplots(figsize=(FIG_W, 5.5), layout="constrained")
    ax.axhline(1.0, color=SLATE, linestyle="--", linewidth=1.1, alpha=0.75, label="Unbiased Cysteine Parity (1.00x)")

    xs_on = ys_on = xs_off = ys_off = None
    for lbl, src, k, col, mk, (dx, dy), ha, use_leader in pts:
        if k not in src:
            continue
        r = src[k]
        x, yv = r["blind_p500"], r["cys_5pct"]
        sz = 195 if mk == "*" else 100
        ax.scatter(x, yv, s=sz, color=col, marker=mk, edgecolor="white", linewidth=1.0, zorder=5)
        ann_kw = dict(
            textcoords="offset points", xytext=(dx, dy),
            ha=ha, va="center", fontsize=FONT_VALUE, color=NAVY,
            fontweight="bold" if any(t in lbl for t in ("CHAIN", "Ensemble")) else "normal",
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.84, pad=1.2),
        )
        if use_leader:
            ann_kw["arrowprops"] = dict(arrowstyle="-", color="#94A3B8", lw=0.8, shrinkA=2, shrinkB=5)
        ax.annotate(f"{lbl}\n({x:.1f}%, Cysteine {yv:.2f}x)", (x, yv), **ann_kw)
        if "ZERO MS-EL pMHC" in lbl:
            xs_off, ys_off = x, yv
        if "MS Bias ON" in lbl:
            xs_on, ys_on = x, yv

    if xs_off is not None and xs_on is not None:
        ax.annotate(
            "", xy=(xs_on, ys_on), xytext=(xs_off, ys_off),
            arrowprops=dict(arrowstyle="->", color=AMBER, lw=2.0, ls="--", shrinkA=10, shrinkB=10),
        )
        ax.text(
            0.5 * (xs_off + xs_on) + 2.2, 0.5 * (ys_off + ys_on) + 0.12,
            "Toggle Step 5\n(MS Bias ON/OFF)", fontsize=FONT_VALUE, color="#B45309", fontweight="bold", ha="left",
            bbox=dict(facecolor="#FFFBEB", edgecolor="#FDE68A", boxstyle="round,pad=0.25", alpha=0.92),
        )

    ax.set_xlim(33.5, 95.0)
    ax.set_ylim(-0.10, 1.35)
    ax.set_ylabel("Cysteine Relative Selection in Top 5%\n(Among Strong Binders, BA <= 0.50%)", fontsize=FONT_AXIS, fontweight="bold", color=NAVY)
    ax.tick_params(labelsize=FONT_TICK)
    ax.grid(True, linestyle="--", color=GRID)
    fig.suptitle("Experiment 6B: Mechanistic Pareto Frontier (Blind P@500 vs. Cysteine Fairness)", fontsize=FONT_TITLE, fontweight="bold", color=NAVY)
    fig.supxlabel("Held-Out Blind Top-500 Precision P@500 (%) on COLO829 & HCC1395 (3.58M Rows)", fontsize=FONT_AXIS, fontweight="bold", color=NAVY)
    save_fig(fig, "fig15_mechanistic_factorized_deconvolution.png")


def fig16_per_allele_stability_audit(dogma: dict) -> None:
    """Show exact per-allele lift of physical half-life saturation t1/2/(t1/2+1h) vs. %Rank across all HLA alleles."""
    merged: dict[str, dict] = {}
    for cohort_lbl, key in (("Blind", "per_allele_stability_blind"), ("Discovery", "per_allele_stability_nut")):
        for a, r in dogma.get(key, {}).items():
            if a not in merged:
                merged[a] = {**r, "cohort": cohort_lbl}
    rows = sorted(merged.items(), key=lambda kv: kv[1]["delta_hl_sat"])
    n = len(rows)

    fig, ax_leg, ax = new_fig_with_legend(7.8, legend_rows=2)
    y = np.arange(n)
    h = 0.36
    d_hl = [r["delta_hl_sat"] for _, r in rows]
    d_pr = [r["delta_pr20"] for _, r in rows]

    ax.axvline(0.0, color=NAVY, linewidth=1.0, alpha=0.8)
    ax.barh(y + h / 2, d_hl, height=h, color=TEAL, alpha=0.92, label="Physical Half-Life Saturation: t1/2 / (t1/2 + 1.0 h) on Same Allele")
    ax.barh(y - h / 2, d_pr, height=h, color=CORAL, alpha=0.85, label="Percentile Rank Blending: NetMHCstabpan %Rank (w = 0.20)")

    ax.set_yticks(y)
    ax.set_yticklabels([f"{a} ({r['cohort']}, n={r['n_pos_total']:,})" for a, r in rows], fontsize=FONT_TICK, color=NAVY)
    for tick, (a, _) in zip(ax.get_yticklabels(), rows):
        if a.startswith("HLA-C"):
            tick.set_color("#B45309")
            tick.set_fontweight("bold")
        elif a in ("HLA-A*01:01", "HLA-B*45:01", "HLA-A*29:02", "HLA-A*03:01", "HLA-B*18:01"):
            tick.set_fontweight("bold")

    ax.set_xlim(-0.029, 0.020)
    for i, (a, r) in enumerate(rows):
        v = r["delta_hl_sat"]
        if abs(v) >= 0.001:
            dx = 0.0006 if v >= 0 else -0.0006
            ax.text(v + dx, y[i] + h / 2, f"{v:+.4f}", va="center", ha="left" if v >= 0 else "right", fontsize=FONT_VALUE, color="#0F766E", fontweight="bold")

    ax.tick_params(axis="x", labelsize=FONT_TICK)
    ax.grid(axis="x", linestyle="--", color=GRID)
    finish_titled_legend(
        fig, ax_leg, ax,
        "Experiment 6C: Physical Half-Life Saturation & HLA-A/B Gating Rescue Stability",
        "Per-Allele AUPRC Change Over NetMHCpan 4.2 BA x RiboNN (Orange = Untrained HLA-C)",
    )
    save_fig(fig, "fig16_per_allele_stability_audit.png")


# ==============================================================================
# FINAL BLIND VALIDATION VAULT (COLO829 & HCC1395 UNLOCKED ONCE!)
# ==============================================================================
def _short_vault_name(name: str) -> str:
    rep = {
        "OpenVax v1 (Vaxrank: NetMHCpan BA logistic x sqrt TPM)": "OpenVax v1\n(NetMHCpan BA x sqrt TPM)",
        "OpenVax v1 + MHCflurry Pres (Naive Raw Prob x sqrt TPM)": "OpenVax v1 + MHCflurry\nProb (Naive Swap)",
        "LENS Priority Score (NetMHCpan BA linear 0-1000 nM x log2 TPM)": "LENS (NetMHCpan BA\nx log2(1 + TPM))",
        "pVACtools / pVACseq (Pass <=500nM, TPM>=1; Sum-of-Ranks)": "pVACtools (Pass <=500 nM;\nRank Sum)",
        "pVACseq Classic (1 / Median IC50, gated TPM >= 1)": "pVACseq Classic\n(1 / IC50, TPM >= 1)",
        "MuPeXI Priority Score (NetMHCpan EL logistic %Rank x tanh TPM)": "MuPeXI (NetMHCpan EL\nx tanh TPM)",
        "NetMHCpan 4.2 BA Uncompressed (inv_rank x HLA-C 0.50 x log2 Sup)": "NetMHCpan 4.2 BA\nUncompressed",
        "NetMHCpan 4.2 EL Uncompressed (inv_rank x HLA-C 0.50 x log2 Sup)": "NetMHCpan 4.2 EL\nUncompressed",
        "MHCflurry 2.5.45 Flanked Uncompressed (inv_rank x log2 Sup)": "MHCflurry 2.5.45 Flanked\nUncompressed",
        "MHCPrime x MHCflurry 15-aa Processing (Flank-Blind Rescue)": "MHCPrime x MHCflurry\n15-aa Processing",
        "MHCflurry x MHCPrime x Pepsickle (Open-Source Default)": "MHCflurry x MHCPrime\nx Pepsickle (Default)",
        "MHCflurry x MHCPrime x Pepsickle + Cysteine Rescue (50/50 BA)": "MHCflurry x MHCPrime x Pepsickle\n+ Cysteine Rescue (50/50 BA)",
        "MHCflurry x MHCPrime x HLApollo x Pepsickle (Three-Model)": "MHCflurry x MHCPrime\nx HLApollo x Pepsickle",
        "MHCflurry x NetMHCpan EL x Pepsickle (Pan-Mammalian)": "MHCflurry x NetMHCpan EL\nx Pepsickle (Pan-Mammalian)",
    }
    return rep.get(name, clean_label(name))


def fig12_blind_validation_vault_full_and_ctas(vault: list[dict]) -> None:
    rows = [r for r in vault if "(max BA)" not in r["name"]]
    rows = sorted(rows, key=lambda r: r["full_2line_auprc"])
    n = len(rows)

    fig, ax_leg, ax = new_fig_with_legend(8.1, legend_rows=2)
    y = np.arange(n)
    h = 0.36

    v_cta = [r["cta_auprc"] for r in rows]
    v_fp = [r["full_2line_auprc"] for r in rows]

    ax.barh(y + h / 2, v_cta, height=h, color=TEAL, alpha=0.90, label="Held-Out Stage 2B: All 487 Curated CTAs (COLO829 & HCC1395, 83 MS hits)")
    ax.barh(y - h / 2, v_fp, height=h, color=BLUE, alpha=0.92, label="Held-Out Stage 2A: Full Non-CTA Proteome (3.58M peptides; P@500 labeled)")

    ax.set_yticks(y)
    ax.set_yticklabels([_short_vault_name(r["name"]) for r in rows], fontsize=FONT_TICK, color=NAVY)
    for tick, r in zip(ax.get_yticklabels(), rows):
        if any(k in r["name"] for k in ("Open-Source Default", "Three-Model", "Cysteine Rescue", "Pan-Mammalian", "OpenVax v1 (", "LENS ", "pVACtools", "MuPeXI")):
            tick.set_fontweight("bold")

    ax.set_xlim(0, max(max(v_cta), max(v_fp)) + 0.145)
    for i, r in enumerate(rows):
        ax.text(r["cta_auprc"] + 0.005, y[i] + h / 2, f"{r['cta_auprc']:.3f}", va="center", fontsize=FONT_VALUE, color="#0F766E")
        ax.text(r["full_2line_auprc"] + 0.005, y[i] - h / 2, f"{r['full_2line_auprc']:.3f} ({r['full_p500']:.0f}%)", va="center", fontsize=FONT_VALUE, color=BLUE, fontweight="bold")

    ax.tick_params(axis="x", labelsize=FONT_TICK)
    ax.grid(axis="x", linestyle="--", color=GRID)
    finish_titled_legend(
        fig, ax_leg, ax,
        "Final Blind Validation Vault (Full Proteome & 487 CTAs): Pipelines vs. Ensembles",
        "Held-Out Blind Validation AUPRC (COLO829 & HCC1395 Mean; Frozen Rules)",
    )
    save_fig(fig, "fig12_blind_validation_full_and_ctas.png")


def fig13_blind_validation_vault_somatic(vault: list[dict]) -> None:
    rows = [r for r in vault if "(max BA)" not in r["name"]]
    rows = sorted(rows, key=lambda r: r["somatic_auprc"])
    n = len(rows)

    fig, ax_leg, ax = new_fig_with_legend(8.0, legend_rows=3)
    y = np.arange(n)
    h = 0.58

    colors_bar = []
    for r in rows:
        if any(k in r["name"] for k in ("Open-Source Default", "Three-Model", "Cysteine Rescue", "Pan-Mammalian", "Flank-Blind Rescue")):
            colors_bar.append(CORAL)
        elif "Uncompressed" in r["name"]:
            colors_bar.append(BLUE)
        else:
            colors_bar.append("#94A3B8")

    vals = [r["somatic_auprc"] for r in rows]
    ax.barh(y, vals, height=h, color=colors_bar, alpha=0.90)

    ax.set_yticks(y)
    ax.set_yticklabels([_short_vault_name(r["name"]) for r in rows], fontsize=FONT_TICK, color=NAVY)
    for tick, r in zip(ax.get_yticklabels(), rows):
        if any(k in r["name"] for k in ("Open-Source Default", "Three-Model", "Cysteine Rescue", "OpenVax v1 (", "LENS ", "pVACtools", "MuPeXI")):
            tick.set_fontweight("bold")

    ax.set_xlim(0, max(vals) + 0.23)
    for i, r in enumerate(rows):
        ax.text(
            r["somatic_auprc"] + 0.010, y[i],
            f"{r['somatic_auprc']:.3f} ({r['somatic_t5']}/{r['somatic_t10']}/{r['somatic_t20']})",
            va="center", fontsize=FONT_VALUE, color=NAVY, fontweight="bold" if colors_bar[i] == CORAL else "normal",
        )

    handles = [
        Patch(facecolor="#94A3B8", alpha=0.9, label="Published Pipeline Baselines (OpenVax v1, LENS, pVACtools, MuPeXI)"),
        Patch(facecolor=BLUE, alpha=0.9, label="Single-Model Uncompressed Inverse %Rank Baselines"),
        Patch(facecolor=CORAL, alpha=0.9, label="Frozen Discovery-Selected Recipes (Locked on NUT Carcinoma)"),
    ]
    ax.tick_params(axis="x", labelsize=FONT_TICK)
    ax.grid(axis="x", linestyle="--", color=GRID)
    finish_titled_legend(
        fig, ax_leg, ax,
        "Final Blind Validation Vault (1,362 Somatic Mutations): Pipelines vs. Ensembles",
        "Held-Out Stage 2C Somatic Mutation AUPRC (1,362 Mutations; Top-5/10/20 of 12)",
        handles=handles,
    )
    save_fig(fig, "fig13_blind_validation_somatic.png")


def main() -> None:
    global OUT_DIR
    parser = argparse.ArgumentParser(description="Generate all 15 print-native 300 DPI figures from result JSONs.")
    parser.add_argument("--results-dir", type=Path, default=RESULTS_DIR)
    parser.add_argument("--figures-dir", type=Path, default=OUT_DIR)
    args = parser.parse_args()

    res_dir = args.results_dir
    OUT_DIR = args.figures_dir
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    d = json.loads((res_dir / "full_proteome_100pct_sweep.json").read_text())
    tcc = json.loads((res_dir / "transforms_combiners_coupling_100pct.json").read_text())
    vault = json.loads((res_dir / "final_blind_validation_vault.json").read_text())
    print(f"Generating uniform 1:1 print-native ({FIG_W:.2f} in, 300 DPI) single-panel PNGs into {OUT_DIR}...", flush=True)
    fig00_leakage_audit(d)
    fig01_discovery_transforms_combiners_coupling(tcc)
    fig02_discovery_rna_vs_te_ba(d)
    fig03_discovery_rna_vs_te_mf(d)
    fig04_discovery_proc_on_flankblind(d)
    fig05_discovery_proc_on_ensemble(d)
    fig06_discovery_pmhc_factorial(d)
    fig08_discovery_pairwise_synergy(d)
    fig09_discovery_greedy_trajectory(d)
    fig11_cysteine_safety_audit(vault)
    fig12_blind_validation_vault_full_and_ctas(vault)
    fig13_blind_validation_vault_somatic(vault)
    dogma_p = res_dir / "mechanistic_dogma_deep_100pct.json"
    part_p = res_dir / "mechanistic_dogma_partition_verify.json"
    if dogma_p.exists() and part_p.exists():
        dogma = json.loads(dogma_p.read_text())
        part = json.loads(part_p.read_text())
        fig14_mechanistic_cascade_waterfall(dogma, part)
        fig15_mechanistic_factorized_deconvolution(dogma, part)
        fig16_per_allele_stability_audit(dogma)
    print("All 15 uniform 1:1 print-native 300 DPI figures exported cleanly!", flush=True)


if __name__ == "__main__":
    main()
