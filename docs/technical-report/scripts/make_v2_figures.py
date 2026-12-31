"""Generate all crisp single-panel 300-DPI PNG figures for the Living Technical Report.

Reads strictly from ``docs/technical-report/results/unified_v2_results.json`` so every
plotted value matches every table and prose claim identically. Uses plain, practitioner-
standard immunology and proteomics terminology throughout (zero internal shorthand or
invented acronyms).
"""
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch, Rectangle

ROOT = Path(__file__).resolve().parents[1]
RES_JSON = ROOT / "results" / "unified_v2_results.json"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

NAVY = "#0f172a"
BLUE = "#1d4ed8"
SKY = "#0284c7"
TEAL = "#0f766e"
AMBER = "#d97706"
RED = "#dc2626"
SLATE = "#64748b"
PURPLE = "#6d28d9"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10.0,
    "axes.titlesize": 11.8,
    "axes.labelsize": 10.0,
    "xtick.labelsize": 9.0,
    "ytick.labelsize": 9.0,
    "legend.fontsize": 8.6,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def _pin_nmp(text: str) -> str:
    return re.sub(r"NetMHCpan 4\.2(?![a-z])", "NetMHCpan 4.2c", text)


RULE_DISPLAY_MAP: dict[str, str] = {
    "OpenVax v1 (Vaxrank: NetMHCpan BA logistic x sqrt TPM)": "Vaxrank (NetMHCpan 4.2c BA logistic x sqrt TPM)",
    "OpenVax v1 + MHCflurry Pres (Naive Raw Prob x sqrt TPM)": "MHCflurry 2.5.45 raw probability x sqrt TPM",
    "LENS Priority Score (NetMHCpan BA linear x log2 TPM)": "LENS (NetMHCpan 4.2c BA linear x log2 TPM)",
    "pVACtools / pVACseq (Pass <=500nM, TPM>=1; Sum-of-Ranks)": "pVACtools / pVACseq (<=500 nM, TPM>=1, rank sum)",
    "MuPeXI Priority Score (NetMHCpan EL logistic x tanh TPM)": "MuPeXI (NetMHCpan 4.2c EL logistic x tanh TPM)",
    "NetMHCpan 4.2 BA Uncompressed (inv_rank x HLA-C 0.50 x log2 A)": "NetMHCpan 4.2c BA (No-Flank, 1/%Rank x log2 Abund.)",
    "NetMHCpan 4.2f BA (3-aa Flanks, Alanine-Pad)": "NetMHCpan 4.2f BA (3-aa Flanks, Alanine-Pad)",
    "NetMHCpan 4.2 EL Uncompressed (inv_rank x HLA-C 0.50 x log2 A)": "NetMHCpan 4.2c EL (No-Flank, 1/%Rank x log2 Abund.)",
    "NetMHCpan 4.2f EL (No-Flank, 1/%Rank x HLA-C 0.50 x log2 A)": "NetMHCpan 4.2f EL (No-Flank, 1/%Rank x log2 Abund.)",
    "NetMHCpan 4.2c EL (3-aa Flanks, X-Pad)": "NetMHCpan 4.2c EL (3-aa Flanks, DTU X-Pad)",
    "NetMHCpan 4.2f EL (3-aa Flanks, X-Pad)": "NetMHCpan 4.2f EL (3-aa Flanks, DTU X-Pad)",
    "NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad)": "NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad)",
    "MHCflurry 2.5.45 Flanked Uncompressed (inv_rank x HLA-C 0.50 x log2 A)": "MHCflurry 2.5.45 Flanked (1/%Rank x log2 Abund.)",
    "MHCPrime Uncompressed (Flank-Blind Solo)": "MHCPrime alone (flank-blind, 1/%Rank)",
    "MHCPrime x MHCflurry 15-aa Processing (Flank-Blind Rescue)": "MHCPrime x MHCflurry 2.5.45 Processing",
    "MHCflurry (50%) x MHCPrime (50%) x Pepsickle (Open-Source Default)": "MHCflurry (50%) x MHCPrime (50%) x Pepsickle",
    "MHCflurry (50%) x MHCPrime (50%) x MHCflurry Proc (Discovery Proc Alt)": "MHCflurry (50%) x MHCPrime (50%) x MHCflurry Processing",
    "Discovery Greedy Open-Source (43/43/14 +BigMHC) x Pepsickle": "MHCflurry (43%) x MHCPrime (43%) x BigMHC EL (14%) x Pepsickle",
    "Ablation: Open-Source Default + 10% Global MHCflurry BA Soft-OR": "90% MHCflurry/MHCPrime + 10% MHCflurry BA (global blend)",
    "Open-Source Default + Explicit Cysteine Rescue (50/50 NetMHCpan BA)": "MHCflurry/MHCPrime + Cysteine rescue (50/50 NetMHCpan 4.2c BA)",
    "Open-Source Default + Explicit Cysteine Rescue (max NetMHCpan BA)": "MHCflurry/MHCPrime + Cysteine rescue (max NetMHCpan 4.2c BA)",
    "Three-Model Flanked (MHCflurry x MHCPrime x NetMHCpan 4.2f Alanine-Flanked x Pepsickle)": "MHCflurry x MHCPrime x NetMHCpan 4.2f Alanine-Flanked x Pepsickle",
    "Three-Model Equal (MHCflurry x MHCPrime x HLApollo x Pepsickle)": "MHCflurry x MHCPrime x HLApollo (equal) x Pepsickle",
    "Pan-Mammalian (MHCflurry x NetMHCpan 4.2c No-Flank x Pepsickle, SimpleTE Joint)": "Pan-Mammalian: MHCflurry x NetMHCpan 4.2c No-Flank x Pepsickle",
    "Pan-Mammalian (MHCflurry x NetMHCpan 4.2f Alanine-Flanked x Pepsickle, SimpleTE Joint)": "Pan-Mammalian: MHCflurry x NetMHCpan 4.2f Alanine-Flanked x Pepsickle",
    "Pan-Mammalian (MHCflurry x NetMHCpan EL x Pepsickle, SimpleTE Joint)": "Pan-Mammalian: MHCflurry x NetMHCpan 4.2c EL x Pepsickle",
    "NetMHCpan 4.2 BA (In-Vitro Reference)": "NetMHCpan 4.2c BA (No-Flank, in-vitro reference)",
    "NetMHCpan 4.2c BA (No-Flank, In-Vitro Reference)": "NetMHCpan 4.2c BA (No-Flank, in-vitro reference)",
    "NetMHCpan 4.2f BA (No-Flank)": "NetMHCpan 4.2f BA (No-Flank)",
    "NetMHCpan 4.2c BA (3-aa Flanks)": "NetMHCpan 4.2c BA (3-aa Flanks, DTU X-Pad)",
    "NetMHCpan 4.2f BA (3-aa Flanks)": "NetMHCpan 4.2f BA (3-aa Flanks, DTU X-Pad)",
    "NetMHCpan 4.2c BA (3-aa Flanks, Alanine-Pad)": "NetMHCpan 4.2c BA (3-aa Flanks, Alanine-Pad)",
    "NetMHCpan 4.2 EL": "NetMHCpan 4.2c EL (No-Flank)",
    "NetMHCpan 4.2c EL (No-Flank)": "NetMHCpan 4.2c EL (No-Flank)",
    "NetMHCpan 4.2c EL (3-aa Flanks)": "NetMHCpan 4.2c EL (3-aa Flanks, DTU X-Pad)",
    "NetMHCpan 4.2f EL (3-aa Flanks)": "NetMHCpan 4.2f EL (3-aa Flanks, DTU X-Pad)",
    "NetMHCpan 4.2c EL (3-aa Flanks, Alanine-Pad)": "NetMHCpan 4.2c EL (3-aa Flanks, Alanine-Pad)",
    "MHCflurry 2.5.45 BA (In-Vitro + MS-Reg)": "MHCflurry 2.5.45 BA (in-vitro + MS-regularized)",
    "Open-Source Default (50/50 + Pepsickle, No Global BA)": "MHCflurry (50%) x MHCPrime (50%) x Pepsickle",
    "Ablation: +10% Global MHCflurry BA Soft-OR": "90% MHCflurry/MHCPrime + 10% MHCflurry BA (global blend)",
    "Ablation: +10% Global NetMHCpan BA Soft-OR": "90% MHCflurry/MHCPrime + 10% NetMHCpan 4.2c BA (global blend)",
    "Explicit Cysteine Rescue (50/50 NetMHCpan BA on Cys)": "MHCflurry/MHCPrime + Cysteine rescue (50/50 NetMHCpan 4.2c BA)",
    "Explicit Cysteine Rescue (max NetMHCpan BA on Cys)": "MHCflurry/MHCPrime + Cysteine rescue (max NetMHCpan 4.2c BA)",
}

MECH_DISPLAY_MAP: dict[str, str] = {
    "Chain 0 (0% MS Biochemical): RiboNN+BJ -> 20S+TAP+ERAP -> 3-BA Z_mean + t1/2(AB)": "Biochemical cascade (0% MS):\n20S + TAP + ERAP + 3-BA (mean norm.) + half-life",
    "Chain 1 (Epitope Proteasome): RiboNN+BJ -> Pep+NC+TAP+ERAP -> 3-BA Z_mean + t1/2(AB)": "Proteasome-tuned cascade:\nPepsickle + NetCleave + TAP + ERAP + 3-BA + half-life",
    "Chain 2 (Flanked Proc, Zero MS-EL pMHC): RiboNN+BJ -> MF_Proc -> 3-BA Z_mean + t1/2(AB)": "Flanked-processing cascade:\nMHCflurry Proc + 3-BA (mean norm.) + half-life",
    "Chain 2 (Z_tot Full ER Sum): RiboNN+BJ -> MF_Proc -> 3-BA Z_tot + t1/2(AB)": "Flanked-processing cascade:\nMHCflurry Proc + 3-BA (total-pool norm.) + half-life",
    "Chain 2 (Bare: RiboNN Only, No BJ, No t1/2)": "Flanked-processing cascade:\nMHCflurry Proc + 3-BA (RiboNN only)",
    "NetMHCpan 4.2 EL x RiboNN (Bare)": "NetMHCpan 4.2c EL x RiboNN",
    "NetMHCpan 4.2 EL x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)": "NetMHCpan 4.2c EL x RiboNN\n+ Bekker-Jensen + HLA-A/B half-life",
    "MHCPrime x RiboNN (Bare)": "MHCPrime x RiboNN",
    "MHCPrime x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)": "MHCPrime x RiboNN\n+ Bekker-Jensen + HLA-A/B half-life",
    "MHCflurry 2.5.45 Flanked x RiboNN (Bare)": "MHCflurry 2.5.45 Flanked x RiboNN",
    "MHCflurry 2.5.45 Flanked x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)": "MHCflurry 2.5.45 Flanked x RiboNN\n+ Bekker-Jensen + HLA-A/B half-life",
    "HLApollo (10-aa Flanks) x RiboNN (Bare)": "HLApollo (10-aa flanks) x RiboNN",
    "HLApollo (10-aa Flanks) x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)": "HLApollo (10-aa flanks) x RiboNN\n+ Bekker-Jensen + HLA-A/B half-life",
    "Open-Source Default (SimpleTE, Frozen Baseline)": "MHCflurry/MHCPrime/Pepsickle (SimpleTE v3)",
    "Open-Source Default + RiboNN + Bekker-Jensen (w=0.25)": "MHCflurry/MHCPrime/Pepsickle + RiboNN + Bekker-Jensen",
    "Open-Source Default + RiboNN + BJ + HLA-A/B t1/2": "MHCflurry/MHCPrime/Pepsickle + RiboNN\n+ Bekker-Jensen + HLA-A/B half-life",
    "Three-Model Equal (SimpleTE, Frozen Baseline)": "MHCflurry/MHCPrime/HLApollo/Pepsickle (SimpleTE v3)",
    "Three-Model Equal + RiboNN + Bekker-Jensen (w=0.25)": "MHCflurry/MHCPrime/HLApollo/Pepsickle\n+ RiboNN + Bekker-Jensen",
    "Three-Model Equal + RiboNN + BJ + HLA-A/B t1/2": "MHCflurry/MHCPrime/HLApollo/Pepsickle + RiboNN\n+ Bekker-Jensen + HLA-A/B half-life",
}

PROC_DISPLAY_MAP: dict[str, str] = {
    "Pepsickle Human Joint N+C (nterm_cterm)": "Pepsickle Human N+C cleavage",
    "Pepsickle Human C-Terminal (cterm)": "Pepsickle Human C-terminal cleavage",
    "Pepsickle Human Legacy (cterm_max_internal)": "Pepsickle Human C-term & internal",
    "NetCleave_I (C-Terminal Proteasome)": "NetCleave Class I (C-terminal)",
    "NRDC Internal Dibasic Absence": "Nardilysin (no internal dibasic)",
    "MEROPS Cathepsin L C-Term PWM": "Cathepsin L C-terminal matrix",
}


def _clean_ax(ax: Any, grid_axis: str = "x") -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, linestyle="--", alpha=0.26, color=SLATE)
        ax.set_axisbelow(True)


def _save(fig: Any, name: str) -> Path:
    out = FIG_DIR / name
    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    print(f"  Saved {out.name}", flush=True)
    return out


def make_all_figures(data: dict[str, Any]) -> list[Path]:
    paths: list[Path] = []

    # ------------------------------------------------------------------
    # Fig 01: Three-Tier Functional HLA Status Audit (All 33 Pairs)
    # Separates Lost / Near-FPR (red, 4 alleles), Low Abundance Active
    # (amber/orange, 11 alleles), and High-Abundance Active (18 alleles).
    # ------------------------------------------------------------------
    al_rows = data["exp0_qc_and_loh"]["allele_loh_audit"]
    fig, ax = plt.subplots(figsize=(10.2, 6.4))

    # Shaded status zones
    ax.add_patch(Rectangle((2.0, 0.0), 6.0, 32.0, facecolor="#fee2e2", edgecolor="none", alpha=0.72, zorder=0))
    ax.add_patch(Rectangle((2.0, 32.0), 6.0, 77.0, facecolor="#fef3c7", edgecolor="none", alpha=0.62, zorder=0))
    ax.add_patch(Rectangle((8.0, 0.0), 7.0, 109.0, facecolor="#fef3c7", edgecolor="none", alpha=0.62, zorder=0))
    ax.axvline(8.0, color=RED, linestyle="--", linewidth=1.2, zorder=2)
    ax.axhline(32.0, xmin=0.0, xmax=0.335, color=RED, linestyle="--", linewidth=1.2, zorder=2)
    ax.axvline(15.0, color=AMBER, linestyle=":", linewidth=1.25, zorder=2)

    ax.text(
        2.15,
        2.0,
        "Lost / Near-FPR Zone\n(<8% A/B & <=32% Locus)\n1.9%–3.0% of cell hits",
        fontsize=7.9,
        color="#991b1b",
        fontweight="bold",
        va="bottom",
        ha="left",
        zorder=3,
    )
    ax.text(
        2.15,
        106.0,
        "Low Abundance (Active — Kept)\n(<15% A/B, above loss floor)\n3.2%–6.7% of cell hits",
        fontsize=8.0,
        color="#92400e",
        fontweight="bold",
        va="top",
        ha="left",
        zorder=3,
    )
    ax.text(
        16.4,
        106.0,
        "Active (High Abundance)\n7.2%–68.2% of cell hits",
        fontsize=8.0,
        color=NAVY,
        fontweight="bold",
        va="top",
        ha="left",
        zorder=3,
    )

    loc_marker = {"HLA-A": "o", "HLA-B": "s", "HLA-C": "^"}
    loc_color = {"HLA-A": BLUE, "HLA-B": TEAL, "HLA-C": SLATE}
    for r in al_rows:
        xv = max(r["vs_best_ab"] * 100.0, 2.1)
        yv = r["vs_same_locus"] * 100.0
        mk = loc_marker[r["locus"]]
        if r["flagged_loh"]:
            ax.scatter(xv, yv, color=RED, marker="D", s=86, edgecolor=NAVY, linewidth=0.9, zorder=6)
        elif r["vs_best_ab"] < 0.15:
            ax.scatter(xv, yv, color=AMBER, marker=mk, s=70, edgecolor=NAVY, linewidth=0.65, alpha=0.95, zorder=5)
        else:
            ax.scatter(xv, yv, color=loc_color[r["locus"]], marker=mk, s=64, edgecolor=NAVY, linewidth=0.5, alpha=0.90, zorder=5)

    # Carefully placed non-overlapping annotations for all key alleles
    label_offsets: dict[tuple[str, str], tuple[int, int, str]] = {
        # The 4 flagged lost / near-FPR alleles
        ("PER403", "HLA-B*08:01"): (8, -2, "left"),
        ("10-15", "HLA-B*27:02"): (10, -10, "left"),
        ("COLO829", "HLA-B*08:01"): (48, -2, "left"),
        ("COLO829", "HLA-C*07:01"): (48, 8, "left"),
        # Low-abundance ACTIVE alleles (amber/orange tier)
        ("PER403", "HLA-C*07:01"): (8, -2, "left"),
        ("PER403", "HLA-C*04:01"): (8, -16, "left"),
        ("TC-797", "HLA-C*07:02"): (8, 3, "left"),
        ("14169", "HLA-C*07:02"): (8, 4, "left"),
        ("14169", "HLA-B*44:02"): (8, 3, "left"),
        ("HCC1395", "HLA-C*07:01"): (8, 3, "left"),
        ("10-15", "HLA-B*35:01"): (-6, -15, "right"),
        # Key high-abundance active reference alleles
        ("14169", "HLA-A*29:02"): (8, -4, "left"),
        ("PER403", "HLA-A*24:02"): (8, -4, "left"),
        ("COLO829", "HLA-C*03:04"): (-8, -12, "right"),
        ("HCC1395", "HLA-B*08:01"): (-8, -14, "right"),
    }
    for r in al_rows:
        key = (r["cell"], r["allele"])
        if key not in label_offsets:
            continue
        xv = max(r["vs_best_ab"] * 100.0, 2.1)
        yv = r["vs_same_locus"] * 100.0
        dx, dy, ha = label_offsets[key]
        is_low = (not r["flagged_loh"]) and (r["vs_best_ab"] < 0.15)
        txt = f"{r['cell']} {r['allele'].replace('HLA-', '')}"
        if r["flagged_loh"]:
            txt += " [Lost]"
        txt_col = "#991b1b" if r["flagged_loh"] else ("#92400e" if is_low else NAVY)
        ax.annotate(
            txt,
            (xv, yv),
            textcoords="offset points",
            xytext=(dx, dy),
            ha=ha,
            va="center",
            fontsize=8.0,
            fontweight="bold" if r["flagged_loh"] else "normal",
            color=txt_col,
            arrowprops={"arrowstyle": "-", "color": "#94a3b8", "lw": 0.75} if (abs(dy) > 8 or abs(dx) > 20) else None,
            zorder=7,
        )

    ax.set_xscale("log")
    ax.set_xlim(2.0, 125.0)
    ax.set_xticks([2, 4, 8, 15, 30, 60, 100])
    ax.set_xticklabels(["2%", "4%", "8%", "15%", "30%", "60%", "100%"])
    ax.set_ylim(0, 109)
    ax.set_yticks([0, 20, 32, 50, 75, 100])
    ax.set_yticklabels(["0%", "20%", "32%", "50%", "75%", "100%"])
    ax.set_xlabel("Top-0.1% Strong-Binder Recovery Relative to Cell Line's Strongest HLA-A/B Allele (log scale)")
    ax.set_ylabel("Recovery Relative to Strongest Allele at Same Locus (%)")
    ax.set_title("Three-Tier HLA Allele Status Separates Lost Alleles from Low-Abundance Active Alleles", fontweight="bold", pad=12, color=NAVY)
    _clean_ax(ax, "both")
    handles = [
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor=RED, markeredgecolor=NAVY, markersize=8, label="Lost / Near-FPR (4 alleles, masked)"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor=AMBER, markeredgecolor=NAVY, markersize=7.5, label="Low Abundance — Active (11 alleles, kept)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=BLUE, markeredgecolor=NAVY, markersize=7.5, label="Active HLA-A (high abundance)"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor=TEAL, markeredgecolor=NAVY, markersize=7.5, label="Active HLA-B (high abundance)"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor=SLATE, markeredgecolor=NAVY, markersize=7.5, label="Active HLA-C (high abundance)"),
    ]
    ax.legend(handles=handles, loc="lower right", frameon=True, facecolor="white", framealpha=0.96)
    paths.append(_save(fig, "fig01_allele_loh_audit.png"))

    # ------------------------------------------------------------------
    # Fig 02a: Raw vs Prevalence-Matched (@0.25%) AUPRC & Active-Allele Impact
    # ------------------------------------------------------------------
    cro = data["exp0_qc_and_loh"]["cro_forensics"]
    fig, ax = plt.subplots(figsize=(9.4, 5.8))
    y = np.arange(len(cro))[::-1]
    lbls = [
        f"{r['cell']} | {'MS Bioworks (2026)' if 'Bioworks' in r['cro'] else ('Biognosys (2023)' if '2023' in r['cro'] else 'Biognosys (2026)')}\n(prevalence={r['prevalence_pct']:.2f}%, AUROC={r['loh_auroc']:.3f})"
        for r in cro
    ]
    h = 0.34
    ax.barh(y + h / 2, [r["loh_auprc"] for r in cro], height=h, color=BLUE, label="Raw AUPRC (Active HLA Alleles)")
    ax.barh(y - h / 2, [r["loh_auprc_025"] for r in cro], height=h, color=TEAL, label="Prevalence-Matched @0.25% AUPRC")
    ax.scatter([r["germline_auprc"] for r in cro], y + h / 2, color=RED, marker="D", s=34, zorder=5, label="All Germline HLA Alleles (Raw AUPRC)")
    ax.set_yticks(y)
    ax.set_yticklabels(lbls, fontsize=8.3)
    ax.set_xlabel("Whole-Proteome AUPRC (MHCflurry 50% x MHCPrime 50% x log2(1 + Peptide TPM))")
    ax.set_title("Biognosys vs. MS Bioworks: Prevalence Base-Rate Illusion and Active-Allele Impact", fontweight="bold", pad=48, color=NAVY)
    _clean_ax(ax, "x")
    ax.set_xlim(0, 0.33)
    ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig02a_cro_raw_vs_prevalence_matched.png"))

    # ------------------------------------------------------------------
    # Fig 02b: Full-Tryptic Carryover QC Across All 3 Mass Spec Workflows
    # ------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(9.0, 4.9))
    y = np.arange(len(cro))[::-1]
    lbls_t = [
        f"{r['cell']} | {'MS Bioworks 2026' if 'Bioworks' in r['cro'] else ('Biognosys 2023' if '2023' in r['cro'] else 'Biognosys 2026')}"
        for r in cro
    ]
    h = 0.36
    ax.barh(y + h / 2, [r["pct_nonbinders_gt5"] for r in cro], height=h, color=AMBER, label="Non-Binders (>5% NetMHCpan 4.2c EL, % of all hits)")
    ax.barh(y - h / 2, [r["nb_full_tryptic_pct"] for r in cro], height=h, color=RED, label="Full-Tryptic (Prev & C-Term K/R, % of >5% non-binders)")
    ax.set_yticks(y)
    ax.set_yticklabels(lbls_t, fontsize=8.8)
    ax.set_xlabel("Percentage (%)")
    ax.set_title("Non-Binder Tail and Full-Tryptic Carryover Audit (Biognosys 2023 vs. 2026)", fontweight="bold", pad=12, color=NAVY)
    _clean_ax(ax, "x")
    ax.set_xlim(0, 88)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig02b_tryptic_carryover_qc.png"))

    # ------------------------------------------------------------------
    # Fig 03: Leakage Audit (Within-(Gene, Length) Pure Sequence AUROC)
    # ------------------------------------------------------------------
    leak = sorted(data["exp0_qc_and_loh"]["leakage_audit"], key=lambda r: r["nut_astral_seq_auroc"])
    fig, ax = plt.subplots(figsize=(9.4, 5.8))
    y = np.arange(len(leak))
    h = 0.26
    ax.barh(y + h, [r["nut_astral_seq_auroc"] for r in leak], height=h, color=BLUE, label="NUT 4 Lines | MS Bioworks Astral (2026, Unpublished)")
    ax.barh(y, [r["nut_bgs_seq_auroc"] for r in leak], height=h, color=TEAL, label="NUT 3 Lines | Biognosys DIA (2023, Unpublished)")
    ax.barh(y - h, [r["val_bgs_seq_auroc"] for r in leak], height=h, color=AMBER, label="COLO829, HCC1395 | Biognosys DIA (2026)")
    ax.set_yticks(y)
    ax.set_yticklabels([_pin_nmp(r["model"]) for r in leak], fontsize=8.6)
    ax.set_xlabel("Within-(Gene, Peptide Length) Pure Sequence AUROC (Zero RNA, Active Alleles)")
    ax.set_title("Training-Leakage Audit Across 11.1 Million Candidate Evaluations", fontweight="bold", pad=12, color=NAVY)
    ax.set_xlim(0.65, 0.99)
    _clean_ax(ax, "x")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig03_leakage_audit_within_stratum.png"))

    # ------------------------------------------------------------------
    # NEW Fig 03b: Mass Spectrometry Physicochemical Detection Biases
    # ------------------------------------------------------------------
    cb = data["exp0_qc_and_loh"]["ms_chemistry_bias"]
    fig, ax = plt.subplots(figsize=(9.2, 4.8))
    metrics = [
        ("Cysteine\n(Contains C)", "cys_rel_rate"),
        ("Hydrophilic\n(GRAVY < -1.5)", "gravy_lt_m15_rel_rate"),
        ("Methionine\n(Contains M)", "met_rel_rate"),
        ("Basic N-Term\n(P1 in Arg, Lys)", "p1_rk_rel_rate"),
    ]
    x = np.arange(len(metrics))
    w = 0.25
    wf_cols = [BLUE, TEAL, AMBER]
    for idx_c, r in enumerate(cb):
        vals = [r[k] for _, k in metrics]
        bars = ax.bar(x + (idx_c - 1) * w, vals, width=w, color=wf_cols[idx_c % len(wf_cols)], label=r["cohort"])
        for b, v in zip(bars, vals):
            ax.text(b.get_x() + b.get_width() / 2, v + 0.025, f"{v:.2f}x", ha="center", va="bottom", fontsize=7.8, color=NAVY)
    ax.axhline(1.0, color=RED, linestyle="--", linewidth=1.1, label="Unbiased Detection Rate (1.0x)")
    ax.set_xticks(x)
    ax.set_xticklabels([m[0] for m in metrics], fontsize=9.2)
    ax.set_ylabel("Relative MS Detection Rate\n(Among Strong In-Vitro Binders, BA <= 0.50%, TPM >= 1)")
    ax.set_ylim(0, 2.22)
    ax.set_title("Universal Mass Spectrometry Chemistry Biases Across Three DIA Workflows", fontweight="bold", pad=46, color=NAVY)
    _clean_ax(ax, "y")
    ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig03b_ms_chemistry_bias.png"))

    # ------------------------------------------------------------------
    # Fig 04: Score Transformation & Combiner Algebra (Discovery Only)
    # ------------------------------------------------------------------
    e1 = data["exp1_transforms_combiners_coupling"]
    pick_e1 = [
        ("MHCflurry 2.5.45 raw probability x sqrt(TPM)", "T0 | OpenVax v1 + MHCflurry Pres (Naive Prob x sqrt TPM)", RED),
        ("Vaxrank: NetMHCpan 4.2c BA logistic x sqrt(TPM)", "T0 | OpenVax v1: NetMHCpan BA logistic(350,150) x sqrt(TPM)", SLATE),
        ("NetMHCpan 4.2c BA: 1/(%Rank+0.01) x HLA-C 0.50 x log2", "T0 | NetMHCpan BA inv_rank x HLA-C 0.50 x log2(1+Abund)", SLATE),
        ("NetMHCpan 4.2c EL: 1/(%Rank+0.01) x HLA-C 0.50 x log2", "T0 | NetMHCpan EL inv_rank x HLA-C 0.50 x log2(1+Abund)", SKY),
        ("MHCflurry 2.5.45 Flanked: 1/(%Rank+0.01) x HLA-C 0.50 x log2", "T0 | MHCflurry Flanked inv_rank x HLA-C 0.50 x log2(1+Abund)", SKY),
        ("50/50 Linear sum of raw probabilities x log2(1+Abund.)", "P2_MF+MP | Linear sum raw probs x log2(1+A)", AMBER),
        ("50/50 Arithmetic mean of 1/%Rank x log2(1+Abund.)", "P2_MF+MP | Arithmetic mean inv_rank (linear sum)", AMBER),
        ("50/50 Geometric mean of 1/%Rank x Linear (1+Abund.)", "P3_CPL | Core * Linear (1+A)", RED),
        ("50/50 Geometric mean of 1/%Rank x sqrt(Abund.)", "P3_CPL | Core * sqrt(A) [Vaxrank]", AMBER),
        ("50/50 Geometric mean of 1/%Rank x log2(1+Abund.) [Selected]", "P2_MF+MP | Geomean inv_rank (multiplicative)", BLUE),
        ("Three-model geometric mean of 1/%Rank x log2(1+Abund.)", "P2_3MOD | Geomean inv_rank (multiplicative)", TEAL),
    ]
    fig, ax = plt.subplots(figsize=(9.6, 5.5))
    y = np.arange(len(pick_e1))
    vals_c = [e1[k]["discovery_composite"] for _, k, _ in pick_e1]
    vals_m = [e1[k]["nut_astral_auprc"] for _, k, _ in pick_e1]
    h = 0.36
    ax.barh(y + h / 2, vals_c, height=h, color=[c for _, _, c in pick_e1], alpha=0.92, label="Mean Discovery AUPRC (MS Bioworks + Biognosys + CTAs)")
    ax.barh(y - h / 2, vals_m, height=h, color=NAVY, alpha=0.45, label="NUT 4 Lines | MS Bioworks Proteome")
    ax.set_yticks(y)
    ax.set_yticklabels([lbl for lbl, _, _ in pick_e1], fontsize=8.4)
    ax.set_xlabel("Discovery AUPRC (Active HLA Alleles, NUT 4 Lines)")
    ax.set_title("Score Transformation, Model Combination, and Abundance Coupling (Discovery)", fontweight="bold", pad=12, color=NAVY)
    _clean_ax(ax, "x")
    ax.set_xlim(0, max(vals_c) * 1.18)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig04_transforms_combiners_coupling.png"))

    # ------------------------------------------------------------------
    # NEW Fig 04b: 12 x 7 Abundance x Peptide-MHC Heatmap (Discovery)
    # ------------------------------------------------------------------
    e2 = data["exp2_abundance_x_pmhc_ladder"]
    ab_labels = e2["abund_labels"]
    akeys = ["zero_mhc", "nmp42_ba", "nmp42_el", "mf_ba", "mf_noflank", "mf_flank", "os_ens"]
    acol_labels = ["Zero MHC", "NetMHCpan\n4.2c BA", "NetMHCpan\n4.2c EL", "MHCflurry\n2.5.45 BA", "MHCflurry\nNo-Flank", "MHCflurry\nFlanked", "50/50\nEnsemble"]
    mat_e2 = np.zeros((len(ab_labels), len(akeys)), dtype=np.float64)
    for i in range(len(ab_labels)):
        for j, ak in enumerate(akeys):
            val = e2["anchors"][ak]["rows"][i]["nut_astral_auprc"]
            mat_e2[i, j] = np.nan if val is None else float(val)
    fig, ax = plt.subplots(figsize=(10.5, 6.2))
    cmap = plt.cm.YlGnBu.copy()
    cmap.set_bad(color="#f1f5f9")
    im = ax.imshow(mat_e2, cmap=cmap, aspect="auto", vmin=0.0, vmax=float(np.nanmax(mat_e2)))
    ax.set_xticks(range(len(acol_labels)))
    ax.set_xticklabels(acol_labels, fontsize=8.2)
    ax.set_yticks(range(len(ab_labels)))
    ax.set_yticklabels(ab_labels, fontsize=8.4)
    vmax_e2 = float(np.nanmax(mat_e2))
    for i in range(len(ab_labels)):
        for j in range(len(akeys)):
            v = mat_e2[i, j]
            txt = "—" if np.isnan(v) else f"{v:.3f}"
            ax.text(j, i, txt, ha="center", va="center", fontsize=8.2, color="white" if (not np.isnan(v) and v > 0.58 * vmax_e2) else NAVY, fontweight="bold" if (not np.isnan(v) and j == 6 and i in (7, 10)) else "normal")
    cbar = fig.colorbar(im, ax=ax, fraction=0.036, pad=0.03)
    cbar.set_label("NUT MS Bioworks Proteome AUPRC")
    ax.set_title("Expression and Translation Efficiency Across Seven Peptide-MHC Anchors", fontweight="bold", pad=12, color=NAVY)
    paths.append(_save(fig, "fig04b_abundance_x_pmhc_heatmap.png"))

    # ------------------------------------------------------------------
    # Fig 05 & Fig 06: RNA vs SimpleTE v3 vs RiboNN on Fixed Anchors
    # ------------------------------------------------------------------
    e2a = e2["anchors"]
    for akey, fname, title in [
        ("nmp42_ba", "fig05_abundance_x_pmhc_netmhcpan_ba.png", "Expression and Translation Scaling on NetMHCpan 4.2c BA (Discovery)"),
        ("mf_flank", "fig06_abundance_x_pmhc_mhcflurry.png", "Expression and Translation Scaling on MHCflurry 2.5.45 Flanked (Discovery)"),
    ]:
        rows = e2a[akey]["rows"]
        fig, ax = plt.subplots(figsize=(9.2, 5.5))
        y = np.arange(len(rows))[::-1]
        h = 0.36
        ax.barh(y + h / 2, [r["discovery_composite"] for r in rows], height=h, color=BLUE, label="Mean Discovery AUPRC")
        ax.barh(y - h / 2, [r["nut_astral_auprc"] for r in rows], height=h, color=TEAL, label="NUT 4 Lines | MS Bioworks Proteome AUPRC")
        ax.set_yticks(y)
        ax.set_yticklabels([r["abundance"] for r in rows], fontsize=8.4)
        ax.set_xlabel("Discovery AUPRC (Active HLA Alleles, NUT 4 Lines)")
        ax.set_title(title, fontweight="bold", pad=28, color=NAVY)
        _clean_ax(ax, "x")
        ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95)
        paths.append(_save(fig, fname))

    # ------------------------------------------------------------------
    # Fig 07 & Fig 08: All 13 Antigen Processing Predictors (Discovery)
    # ------------------------------------------------------------------
    e3 = data["exp3_processing_sweep"]
    for bkey, fname, title in [
        ("mhcprime", "fig07_processing_on_flankblind.png", "Thirteen Antigen Processing Predictors on Flank-Blind MHCPrime (Discovery)"),
        ("mf50_prime50", "fig08_processing_on_ensemble.png", "Thirteen Antigen Processing Predictors on Flanked 50/50 Ensemble (Discovery)"),
    ]:
        rows = e3[bkey]["rows"]
        base_c = rows[0]["discovery_composite"]
        others = sorted(rows[1:], key=lambda r: r["delta_comp"])
        fig, ax = plt.subplots(figsize=(9.2, 5.4))
        y = np.arange(len(others))
        deltas = [r["delta_comp"] for r in others]
        cols = [TEAL if d > 0.001 else (RED if d < -0.001 else SLATE) for d in deltas]
        ax.barh(y, deltas, color=cols, height=0.64)
        ax.axvline(0.0, color=NAVY, linewidth=1.0)
        ax.set_yticks(y)
        ax.set_yticklabels([f"{PROC_DISPLAY_MAP.get(r['name'], r['name'])} (beta={r['selected_beta']:.2f})" for r in others], fontsize=8.4)
        ax.set_xlabel(f"Change in Mean Discovery AUPRC vs. Baseline ({base_c:.4f})")
        ax.set_title(title, fontweight="bold", pad=12, color=NAVY)
        _clean_ax(ax, "x")
        paths.append(_save(fig, fname))

    # ------------------------------------------------------------------
    # Fig 09: Eleven-Model pMHC Comparison Across Feature Sets
    # ------------------------------------------------------------------
    e4 = data["exp4_pmhc_factorial_pairwise_greedy"]
    lb = e4["locked_betas"]
    frows = sorted(e4["factorial"], key=lambda r: r["plus_abund"]["discovery_composite"])
    fig, ax = plt.subplots(figsize=(9.6, 5.9))
    y = np.arange(len(frows))
    ax.barh(y, [r["plus_abund"]["discovery_composite"] for r in frows], height=0.56, color=SKY, alpha=0.82, label="+Abundance (log2 Peptide TPM x SimpleTE)")
    ax.scatter([r["pmhc_only"]["discovery_composite"] for r in frows], y, color=SLATE, marker="o", s=46, zorder=5, label="pMHC Only (Zero RNA)")
    ax.scatter([r["plus_abund_pep"]["discovery_composite"] for r in frows], y, color=TEAL, marker="D", s=48, zorder=6, label=f"+Abundance + Pepsickle N+C (beta={lb['pepsickle_nc_beta']:.2f})")
    ax.scatter([r["plus_abund_mfproc"]["discovery_composite"] for r in frows], y, color=RED, marker="^", s=52, zorder=6, label=f"+Abundance + MHCflurry Proc (beta={lb['mf_proc_on_mhcprime_beta']:.2f})")
    ax.set_yticks(y)
    ax.set_yticklabels([_pin_nmp(r["label"]) for r in frows], fontsize=8.6)
    ax.set_xlabel("Mean Discovery AUPRC (Active HLA Alleles, NUT 4 Lines)")
    ax.set_title(f"{len(frows)}-Model Peptide-MHC Comparison Across Feature Sets (Discovery)", fontweight="bold", pad=12, color=NAVY)
    _clean_ax(ax, "x")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig09_pmhc_factorial_9models.png"))

    # ------------------------------------------------------------------
    # Fig 10: 11x11 Pairwise pMHC Synergy Heatmap
    # ------------------------------------------------------------------
    pw = e4["pairwise"]
    mat = np.array(pw["composite"], dtype=np.float64)
    plbls = [_pin_nmp(s) for s in pw["labels"]]
    fig, ax = plt.subplots(figsize=(10.2, 8.2))
    im = ax.imshow(mat, cmap="YlGnBu", vmin=float(np.min(mat)), vmax=float(np.max(mat)))
    ax.set_xticks(range(len(plbls)))
    ax.set_yticks(range(len(plbls)))
    ax.set_xticklabels(plbls, rotation=36, ha="right", fontsize=8.5)
    ax.set_yticklabels(plbls, fontsize=8.5)
    mid = 0.5 * (float(np.min(mat)) + float(np.max(mat)))
    for i in range(len(plbls)):
        for j in range(len(plbls)):
            ax.text(j, i, f"{mat[i, j]:.3f}", ha="center", va="center", fontsize=7.9, color="white" if mat[i, j] > mid + 0.03 else NAVY)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Mean Discovery AUPRC (50/50 Geometric Mean)")
    ax.set_title(f"{len(plbls)}-by-{len(plbls)} Pairwise Peptide-MHC Synergy Matrix (Discovery)", fontweight="bold", pad=12, color=NAVY)
    paths.append(_save(fig, "fig10_pairwise_synergy_matrix.png"))

    # ------------------------------------------------------------------
    # Fig 11: Stepwise Forward Selection Trajectory
    # ------------------------------------------------------------------
    tr = e4["greedy_tracks"]
    fig, ax = plt.subplots(figsize=(10.0, 5.6))
    full_m = {
        "mf_flank": "MHCflurry",
        "mhcprime": "MHCPrime",
        "hlapollo": "HLApollo",
        "nmp42_el": "NetMHCpan 4.2c EL",
        "nmp42c_el_flank": "NetMHCpan 4.2c Flank",
        "nmp42f_el_flank": "NetMHCpan 4.2f Flank",
        "mf_noflank": "MHCflurry No-Flank",
        "bigmhc_el": "BigMHC EL",
        "caphla_el": "CapHLA EL",
        "nmp42_ba": "NetMHCpan 4.2c BA",
        "mf_ba": "MHCflurry BA",
    }
    specs = [
        ("all_predictors", "All Predictors (+HLApollo)", PURPLE, "o", [12, 12, 11, 12, 11, 12, 11, 12]),
        ("open_source", "Open-Source Only", BLUE, "s", [-17, -17, -17, -17, -17, -17, -17, -17]),
        ("pan_mammalian", "Pan-Mammalian (MHCflurry + NetMHCpan 4.2c/4.2f)", TEAL, "^", [-16, 11, -16, 11, -16, 11, -16, 11]),
    ]
    for tkey, tlabel, col, mk, yoffs in specs:
        steps = tr[tkey]
        xs = [s["step"] for s in steps]
        ys = [s["discovery_composite"] for s in steps]
        ax.plot(xs, ys, marker=mk, color=col, linewidth=2.1, markersize=6.5, label=tlabel)
        for idx_s, s in enumerate(steps):
            if idx_s == 0 and tkey != "open_source":
                continue
            yoff = yoffs[idx_s % len(yoffs)]
            ax.annotate(
                f"+{full_m.get(s['added'], s['added'])}",
                (s["step"], s["discovery_composite"]),
                textcoords="offset points",
                xytext=(0, yoff),
                ha="center",
                fontsize=7.3,
                color=NAVY if idx_s == 0 else col,
                fontweight="bold",
            )
    ax.set_xlabel("Forward Selection Step (Each Added Predictor Labeled)")
    ax.set_ylabel("Mean Discovery AUPRC (Active HLA Alleles)")
    ax.set_title("Stepwise Forward Selection of Ensemble Weights (Discovery)", fontweight="bold", pad=12, color=NAVY)
    ax.set_xticks(range(1, 9))
    ax.set_xlim(0.45, 8.65)
    _clean_ax(ax, "y")
    all_ys = [s["discovery_composite"] for t in tr.values() for s in t]
    ax.set_ylim(min(all_ys) - 0.042, max(all_ys) + 0.032)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig11_greedy_selection_trajectory.png"))

    # ------------------------------------------------------------------
    # Fig 12: Cysteine Safety Audit (Discovery NUT 4 Lines)
    # ------------------------------------------------------------------
    e5 = data["exp5_cysteine_audit"]
    fig, ax = plt.subplots(figsize=(9.8, 6.6))
    y = np.arange(len(e5))[::-1]
    h = 0.36
    ax.barh(y + h / 2, [r["nut_cys_top1pct"] for r in e5], height=h, color=RED, label="Top-1% Cysteine Ratio")
    ax.barh(y - h / 2, [r["nut_cys_top5pct"] for r in e5], height=h, color=AMBER, label="Top-5% Cysteine Ratio")
    ax.axvline(1.0, color=NAVY, linestyle="--", linewidth=1.1, label="Unbiased Parity (1.0x)")
    ax.set_yticks(y)
    ax.set_yticklabels([RULE_DISPLAY_MAP.get(r["name"], _pin_nmp(r["name"])) for r in e5], fontsize=8.2)
    ax.set_xlabel("Relative Cysteine Selection Ratio (Among Strong Binders, NetMHCpan 4.2c BA <= 0.50%)")
    ax.set_title("Cysteine Bias Audit and Targeted Cysteine Rescue (Discovery)", fontweight="bold", pad=28, color=NAVY)
    _clean_ax(ax, "x")
    ax.set_xlim(0, 1.12)
    ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=3, frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig12_cysteine_safety_audit.png"))

    # ------------------------------------------------------------------
    # Fig 13: Held-Out Validation (Full Proteome & CTAs)
    # ------------------------------------------------------------------
    v_loh = data["exp6_final_blind_validation_vault"]["loh_aware_vault"]
    v_germ = {r["name"]: r for r in data["exp6_final_blind_validation_vault"]["germline_all_alleles_vault"]}
    v_by_name = {r["name"]: r for r in v_loh}
    fig, ax = plt.subplots(figsize=(10.8, 8.8))
    y = np.arange(len(v_loh))[::-1]
    h = 0.34
    ax.barh(y + h / 2, [r["full_2line_auprc"] for r in v_loh], height=h, color=BLUE, label="Active-Allele Whole Proteome AUPRC (COLO829 Active 3 + HCC1395)")
    ax.barh(y - h / 2, [r["cta_auprc"] for r in v_loh], height=h, color=TEAL, label="Active-Allele CTA AUPRC (487 CTAs)")
    ax.scatter([v_germ[r["name"]]["full_2line_auprc"] for r in v_loh], y + h / 2, color=RED, marker="D", s=30, zorder=5, label="All Germline Alleles Whole Proteome AUPRC")
    ax.set_yticks(y)
    ax.set_yticklabels([RULE_DISPLAY_MAP.get(r["name"], _pin_nmp(r["name"])) for r in v_loh], fontsize=8.1)
    ax.set_xlabel("Held-Out Validation AUPRC (COLO829 & HCC1395 | Biognosys DIA)")
    ax.set_title("Held-Out Validation on Whole Proteomes and Cancer-Testis Antigens", fontweight="bold", pad=50, color=NAVY)
    _clean_ax(ax, "x")
    ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig13_blind_validation_full_and_ctas.png"))

    # ------------------------------------------------------------------
    # Fig 14: Held-Out Validation (1,362 Somatic Mutations)
    # ------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(10.8, 8.4))
    y = np.arange(len(v_loh))[::-1]
    bars = ax.barh(y, [r["somatic_auprc"] for r in v_loh], height=0.64, color=PURPLE, alpha=0.88)
    ax.set_yticks(y)
    ax.set_yticklabels([RULE_DISPLAY_MAP.get(r["name"], _pin_nmp(r["name"])) for r in v_loh], fontsize=8.1)
    ax.set_xlabel("Held-Out Somatic Mutation-Level AUPRC (1,362 Expressed Mutations; COLO829 Active 3 Alleles)")
    ax.set_title("Held-Out Validation on Somatic Neoantigens (AUPRC & Top-5 / 10 / 20 Recall)", fontweight="bold", pad=12, color=NAVY)
    _clean_ax(ax, "x")
    for b, r in zip(bars, v_loh):
        ax.text(b.get_width() + 0.008, b.get_y() + b.get_height() / 2, f"{r['somatic_auprc']:.3f} ({r['somatic_t5']}/{r['somatic_t10']}/{r['somatic_t20']})", va="center", fontsize=8.0, color=NAVY)
    ax.set_xlim(0, max(r["somatic_auprc"] for r in v_loh) * 1.24)
    paths.append(_save(fig, "fig14_blind_validation_somatic.png"))

    # ------------------------------------------------------------------
    # NEW Fig 14b: COLO829 Germline 5 Alleles -> Active 3 Alleles Impact
    # ------------------------------------------------------------------
    r_greedy_nm = next(r["name"] for r in v_loh if r["name"].startswith("Discovery Greedy Open-Source"))
    impact_names = [
        "OpenVax v1 (Vaxrank: NetMHCpan BA logistic x sqrt TPM)",
        "MHCflurry 2.5.45 Flanked Uncompressed (inv_rank x HLA-C 0.50 x log2 A)",
        "MHCflurry (50%) x MHCPrime (50%) x Pepsickle (Open-Source Default)",
        "Open-Source Default + Explicit Cysteine Rescue (50/50 NetMHCpan BA)",
        r_greedy_nm,
        "Pan-Mammalian (MHCflurry x NetMHCpan 4.2f Alanine-Flanked x Pepsickle, SimpleTE Joint)",
        "Three-Model Flanked (MHCflurry x MHCPrime x NetMHCpan 4.2f Alanine-Flanked x Pepsickle)",
        "Three-Model Equal (MHCflurry x MHCPrime x HLApollo x Pepsickle)",
    ]
    fig, ax = plt.subplots(figsize=(10.2, 5.4))
    y = np.arange(len(impact_names))
    for i, nm in enumerate(impact_names):
        rg = v_germ[nm]
        rl = v_by_name[nm]
        xg, xl = rg["full_colo829_auprc"], rl["full_colo829_auprc"]
        ax.plot([xg, xl], [i, i], color=TEAL, linewidth=2.6, zorder=3)
        ax.scatter(xg, i, color=RED, marker="D", s=58, zorder=5, label="All 5 Germline Alleles" if i == 0 else "")
        ax.scatter(xl, i, color=BLUE, marker="o", s=74, zorder=6, label="Active 3 Alleles (B*08:01 & C*07:01 Masked)" if i == 0 else "")
        dp500 = rl["full_colo829_p500"] - rg["full_colo829_p500"]
        ax.text(
            xl + 0.008,
            i,
            f"+{xl - xg:.3f} AUPRC  ({rg['full_colo829_p500']:.1f}% -> {rl['full_colo829_p500']:.1f}% P@500, +{dp500:.1f}%)",
            va="center",
            fontsize=8.0,
            color=NAVY,
            fontweight="bold" if (xl - xg) >= 0.07 else "normal",
        )
    ax.set_yticks(y)
    ax.set_yticklabels([RULE_DISPLAY_MAP.get(nm, _pin_nmp(nm)) for nm in impact_names], fontsize=8.3)
    ax.set_xlabel("COLO829 Whole-Proteome AUPRC (Identical 1.95M Candidate Pool)")
    ax.set_title("Masking Lost HLA-B*08:01 and HLA-C*07:01 Lifts Every Model on COLO829", fontweight="bold", pad=28, color=NAVY)
    ax.set_xlim(0.03, 0.56)
    _clean_ax(ax, "x")
    ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig14b_colo829_active_allele_impact.png"))

    # ------------------------------------------------------------------
    # Fig 17: NetMHCpan 4.2c vs. 4.2f Across Flanking & Padding Modes
    # ------------------------------------------------------------------
    e8 = data["exp8_netmhc_minor_versions_and_flanks"]
    c1_rows = [r for r in e8["class1_head_to_head"] if "Active Runner-Up" not in r["name"]]
    fig, ax = plt.subplots(figsize=(10.6, 7.4))
    y = np.arange(len(c1_rows))[::-1]
    h = 0.26
    ax.barh(y + h, [r["nut_astral_auprc"] for r in c1_rows], height=h, color=BLUE, label="NUT 4 Lines | MS Bioworks Proteome AUPRC")
    ax.barh(y, [r["full_2line_auprc"] for r in c1_rows], height=h, color=TEAL, label="COLO829, HCC1395 | Biognosys Proteome AUPRC")
    ax.barh(y - h, [r["somatic_auprc"] for r in c1_rows], height=h, color=PURPLE, alpha=0.88, label="COLO829, HCC1395 | Somatic Mutation AUPRC")
    ax.set_yticks(y)
    ax.set_yticklabels([r["name"] for r in c1_rows], fontsize=8.4)
    ax.set_xlabel("AUPRC (Active HLA Alleles, 1/(%Rank + 0.01) x HLA-C 0.50 x log2 Abundance)")
    ax.set_title("NetMHCpan 4.2c vs. 4.2f Across No-Flank, DTU X-Padding, and Alanine Padding", fontweight="bold", pad=38, color=NAVY)
    _clean_ax(ax, "x")
    max_x1 = max(max(r["full_2line_auprc"], r["somatic_auprc"], r["nut_astral_auprc"]) for r in c1_rows)
    for idx_r, r in enumerate(c1_rows):
        yi = y[idx_r]
        right_edge = max(r["nut_astral_auprc"], r["full_2line_auprc"], r["somatic_auprc"])
        fp_pct = r.get("val_fp500_short_c_pct", 0.0)
        tag = f"  P@500={r['full_p500']:.1f}%, C-term FP={fp_pct:.1f}%"
        ax.text(
            right_edge + 0.008,
            yi,
            tag,
            va="center",
            fontsize=7.9,
            color="#991b1b" if fp_pct >= 15.0 else NAVY,
            fontweight="bold" if ("4.2f EL" in r["name"] and "Alanine" in r["name"]) else "normal",
        )
    ax.set_xlim(0, max_x1 * 1.48)
    ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=3, frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig17_netmhcpan_42c_vs_42f_flanks.png"))

    # ------------------------------------------------------------------
    # NEW Fig 17b: Terminal-Flank False-Positive Collapse (Class I & Class II)
    # ------------------------------------------------------------------
    c1_map = {r["name"]: r for r in e8["class1_head_to_head"]}
    c2_map = {r["name"]: r for r in e8["class2_2025_2026_monoallelic"]["models"]}
    fp_groups = [
        ("NetMHCpan 4.2c EL\n(Class I Top-500)", c1_map["NetMHCpan 4.2c EL (No-Flank)"]["val_fp500_short_c_pct"], c1_map["NetMHCpan 4.2c EL (3-aa Flanks, DTU X-Pad)"]["val_fp500_short_c_pct"], c1_map["NetMHCpan 4.2c EL (3-aa Flanks, Alanine-Pad)"]["val_fp500_short_c_pct"]),
        ("NetMHCpan 4.2f EL\n(Class I Top-500)", c1_map["NetMHCpan 4.2f EL (No-Flank)"]["val_fp500_short_c_pct"], c1_map["NetMHCpan 4.2f EL (3-aa Flanks, DTU X-Pad)"]["val_fp500_short_c_pct"], c1_map["NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad)"]["val_fp500_short_c_pct"]),
        ("NetMHCpan 4.2f BA\n(Class I Top-500)", c1_map["NetMHCpan 4.2f BA (No-Flank)"]["val_fp500_short_c_pct"], c1_map["NetMHCpan 4.2f BA (3-aa Flanks, DTU X-Pad)"]["val_fp500_short_c_pct"], c1_map["NetMHCpan 4.2f BA (3-aa Flanks, Alanine-Pad)"]["val_fp500_short_c_pct"]),
        ("NetMHCIIpan 4.3h EL\n(Class II Top-1%)", c2_map["NetMHCIIpan 4.3h EL (No-Flank)"]["fp_top1_terminal_pct"], c2_map["NetMHCIIpan 4.3h EL (3-aa Flanks, DTU X-Pad)"]["fp_top1_terminal_pct"], c2_map["NetMHCIIpan 4.3h EL (3-aa Flanks, Alanine-Pad)"]["fp_top1_terminal_pct"]),
        ("NetMHCIIpan 4.3k EL\n(Class II Top-1%)", c2_map["NetMHCIIpan 4.3k EL (No-Flank)"]["fp_top1_terminal_pct"], c2_map["NetMHCIIpan 4.3k EL (3-aa Flanks, DTU X-Pad)"]["fp_top1_terminal_pct"], c2_map["NetMHCIIpan 4.3k EL (3-aa Flanks, Alanine-Pad)"]["fp_top1_terminal_pct"]),
    ]
    fig, ax = plt.subplots(figsize=(9.8, 5.0))
    x = np.arange(len(fp_groups))
    w = 0.25
    b_nf = ax.bar(x - w, [g[1] for g in fp_groups], width=w, color=SLATE, label="No-Flank Baseline")
    b_xp = ax.bar(x, [g[2] for g in fp_groups], width=w, color=RED, label="3-aa Flanks (DTU Default X-Padding)")
    b_ta = ax.bar(x + w, [g[3] for g in fp_groups], width=w, color=TEAL, label="3-aa Flanks (Alanine -termAcon, mhctools >= 4.53.1)")
    for bars in (b_nf, b_xp, b_ta):
        for b in bars:
            v = b.get_height()
            ax.text(b.get_x() + b.get_width() / 2, v + 1.3, f"{v:.1f}%", ha="center", va="bottom", fontsize=7.9, color=NAVY, fontweight="bold" if v >= 15.0 else "normal")
    ax.set_xticks(x)
    ax.set_xticklabels([g[0] for g in fp_groups], fontsize=8.8)
    ax.set_ylabel("Protein-Terminal Share of Top-Ranked False Positives (%)")
    ax.set_ylim(0, 94)
    ax.set_title("Alanine Terminal Padding Eliminates the DTU X-Padding False-Positive Flood", fontweight="bold", pad=32, color=NAVY)
    _clean_ax(ax, "y")
    ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=3, frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig17b_terminal_fp_collapse.png"))

    # ------------------------------------------------------------------
    # Fig 18: NetMHCIIpan 4.3h vs. 4.3k Across Flanking & Padding Modes
    # (4.3b is byte-identical to 4.3h and omitted for clean 2-version parity)
    # ------------------------------------------------------------------
    c2_el = [
        r for r in e8["class2_2025_2026_monoallelic"]["models"]
        if " EL " in r["name"] and "4.3b" not in r["name"]
    ]
    fig, ax = plt.subplots(figsize=(10.4, 5.4))
    y = np.arange(len(c2_el))[::-1]
    h = 0.20
    ax.barh(y + 1.5 * h, [r["auprc"] for r in c2_el], height=h, color=BLUE, label="All 42 Class II Alleles (94,952 rows)")
    ax.barh(y + 0.5 * h, [r["by_locus"]["HLA-DR"]["auprc"] for r in c2_el], height=h, color=TEAL, label="HLA-DR (22 alleles, 8,012 ligands)")
    ax.barh(y - 0.5 * h, [r["by_locus"]["HLA-DQ"]["auprc"] for r in c2_el], height=h, color=AMBER, label="HLA-DQ (13 alleles, 407 ligands)")
    ax.barh(y - 1.5 * h, [r["by_locus"]["HLA-DP"]["auprc"] for r in c2_el], height=h, color=PURPLE, label="HLA-DP (7 alleles, 213 ligands)")
    ax.set_yticks(y)
    ax.set_yticklabels([r["name"] for r in c2_el], fontsize=8.6)
    ax.set_xlabel("Eluted-Ligand AUPRC (Post-2024 Human Mono-Allelic Mass Spectrometry Cohort)")
    ax.set_title("NetMHCIIpan 4.3h vs. 4.3k Across Flanking Modes and HLA-DR/DQ/DP Loci", fontweight="bold", pad=48, color=NAVY)
    _clean_ax(ax, "x")
    for idx_r, r in enumerate(c2_el):
        yi = y[idx_r]
        right_edge = max(
            r["auprc"],
            r["by_locus"]["HLA-DR"]["auprc"],
            r["by_locus"]["HLA-DQ"]["auprc"],
            r["by_locus"]["HLA-DP"]["auprc"],
        )
        tfp = r.get("fp_top1_terminal_pct", 0.0)
        tag = f"  P@1%={r['precision_top1pct']:.1f}%, Term FP={tfp:.1f}%"
        ax.text(
            right_edge + 0.012,
            yi,
            tag,
            va="center",
            fontsize=7.9,
            color="#991b1b" if tfp >= 25.0 else NAVY,
            fontweight="bold" if ("Alanine" in r["name"] and ("4.3h EL" in r["name"] or "4.3k EL" in r["name"])) else "normal",
        )
    ax.set_xlim(0, 1.32)
    ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig18_netmhciipan_43_versions_flanks.png"))

    # ------------------------------------------------------------------
    # Fig 18b: Seven-Tool Class II Head-to-Head + Top Ensembles (Matched 12-21 / 39 Alleles)
    # ------------------------------------------------------------------
    c2_mt = e8.get("class2_multitool_head_to_head")
    if c2_mt:
        mt_by_name = {r["name"]: r for r in c2_mt["models_matched_12_21_39alleles"]}
        ens_by_name = {r["name"]: r for r in c2_mt["ensembles_matched"]}

        c2_standings: list[tuple[str, dict[str, Any], bool]] = [
            ("CapHLA EL x HLAIIPred (Open-Source)", ens_by_name["CapHLA EL x HLAIIPred"], True),
            ("DeepMHCIIpro 1.0.2 x CapHLA EL x HLAIIPred (Open-Source)", ens_by_name["DeepMHCIIpro 1.0.2 (Alanine) x CapHLA EL x HLAIIPred"], True),
            ("DeepMHCIIpro 1.0.2 x CapHLA EL (Open-Source)", ens_by_name["DeepMHCIIpro 1.0.2 (Alanine) x CapHLA EL"], True),
            ("CapHLA Class II EL (No-Flank, Open-Source)", mt_by_name["CapHLA Class II EL (No-Flank)"], False),
            ("NetMHCIIpan 4.3k (Alanine) x CapHLA EL", ens_by_name["NetMHCIIpan 4.3k (Alanine) x CapHLA EL"], True),
            ("HLAIIPred (No-Flank, Open-Source)", mt_by_name["HLAIIPred (No-Flank)"], False),
            ("DeepMHCIIpro 1.0.2 EL (Alanine Flanks, Open-Source)", mt_by_name["DeepMHCIIpro 1.0.2 EL (3-aa Flanks, Alanine-Pad)"], False),
            ("NetMHCIIpan 4.3h EL (Alanine Flanks)", mt_by_name["NetMHCIIpan 4.3h EL (3-aa Flanks, Alanine-Pad)"], False),
            ("NetMHCIIpan 4.3k EL (Alanine Flanks)", mt_by_name["NetMHCIIpan 4.3k EL (3-aa Flanks, Alanine-Pad)"], False),
            ("MixMHC2pred 2.0.2 (Native Dash Flanks)", mt_by_name["MixMHC2pred 2.0.2 (3-aa Flanks, Native Dash)"], False),
            ("Graph-pMHC (Native End-Token Flanks)", mt_by_name["Graph-pMHC (3-aa Flanks, Native End Token)"], False),
            ("AEGIS (No-Flank, Open-Source)", mt_by_name["AEGIS (No-Flank)"], False),
        ]

        fig, ax = plt.subplots(figsize=(10.8, 7.2))
        y = np.arange(len(c2_standings))[::-1]
        h = 0.25
        ax.barh(y + h, [r["auprc"] for _, r, _ in c2_standings], height=h, color=BLUE, label="Pooled AUPRC (39 Alleles, 7,950 Ligands)")
        ax.barh(y, [r["mean_allele_auprc"] for _, r, _ in c2_standings], height=h, color=TEAL, label="Macro-Average Allele AUPRC (39 Alleles)")
        ax.barh(y - h, [r["by_locus"]["HLA-DQ"]["auprc"] for _, r, _ in c2_standings], height=h, color=AMBER, label="HLA-DQ AUPRC (13 Heterodimers)")
        ax.set_yticks(y)
        ax.set_yticklabels([lbl for lbl, _, _ in c2_standings], fontsize=8.4)
        ax.set_xlabel("Eluted-Ligand AUPRC (Matched 12–21-mers Across 39 Post-2024 Human Class II Alleles)")
        ax.set_title("Seven-Tool MHC Class II Head-to-Head and Open-Source Ensembles", fontweight="bold", pad=42, color=NAVY)
        _clean_ax(ax, "x")
        for idx_r, (lbl, r, is_ens) in enumerate(c2_standings):
            yi = y[idx_r]
            right_edge = max(r["auprc"], r["mean_allele_auprc"], r["by_locus"]["HLA-DQ"]["auprc"])
            nov = r.get("novel_auprc") or 0.0
            tag = f"  Novel={nov:.3f}, AUROC={r['auroc']:.3f}"
            is_best_nov = nov >= 0.149
            ax.text(
                right_edge + 0.012,
                yi,
                tag,
                va="center",
                fontsize=7.9,
                color=TEAL if is_best_nov else NAVY,
                fontweight="bold" if (is_best_nov or "CapHLA Class II EL" in lbl or "CapHLA EL x HLAIIPred (" in lbl) else "normal",
            )
        ax.set_xlim(0, 1.32)
        ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=3, frameon=True, facecolor="white", framealpha=0.95)
        paths.append(_save(fig, "fig18b_class2_multitool_head_to_head.png"))

        # ------------------------------------------------------------------
        # Fig 18c: Flanking & Terminal-Padding Ablation Across All Four Flank-Aware Class II Models
        # ------------------------------------------------------------------
        flank_groups = [
            (
                "DeepMHCIIpro 1.0.2 EL",
                mt_by_name["DeepMHCIIpro 1.0.2 EL (No-Flank)"],
                mt_by_name["DeepMHCIIpro 1.0.2 EL (3-aa Flanks, X-Pad)"],
                mt_by_name["DeepMHCIIpro 1.0.2 EL (3-aa Flanks, Alanine-Pad)"],
            ),
            (
                "NetMHCIIpan 4.3h EL",
                mt_by_name["NetMHCIIpan 4.3h EL (No-Flank)"],
                mt_by_name["NetMHCIIpan 4.3h EL (3-aa Flanks, DTU X-Pad)"],
                mt_by_name["NetMHCIIpan 4.3h EL (3-aa Flanks, Alanine-Pad)"],
            ),
            (
                "NetMHCIIpan 4.3k EL",
                mt_by_name["NetMHCIIpan 4.3k EL (No-Flank)"],
                mt_by_name["NetMHCIIpan 4.3k EL (3-aa Flanks, DTU X-Pad)"],
                mt_by_name["NetMHCIIpan 4.3k EL (3-aa Flanks, Alanine-Pad)"],
            ),
            (
                "MixMHC2pred 2.0.2",
                mt_by_name["MixMHC2pred 2.0.2 (No-Context)"],
                mt_by_name["MixMHC2pred 2.0.2 (3-aa Flanks, Native Dash)"],
                mt_by_name["MixMHC2pred 2.0.2 (3-aa Flanks, Alanine-Pad)"],
            ),
            (
                "Graph-pMHC",
                mt_by_name["Graph-pMHC (No-Flank)"],
                mt_by_name["Graph-pMHC (3-aa Flanks, Native End Token)"],
                mt_by_name["Graph-pMHC (3-aa Flanks, Alanine-Pad)"],
            ),
        ]
        fig, ax = plt.subplots(figsize=(10.2, 5.4))
        x = np.arange(len(flank_groups))
        w = 0.26
        b_nf = ax.bar(x - w, [g[1]["auprc"] for g in flank_groups], width=w, color=SLATE, label="No-Flank / No-Context")
        b_nat = ax.bar(x, [g[2]["auprc"] for g in flank_groups], width=w, color=BLUE, label="3-aa Flanks (Native End Token / DTU X-Pad)")
        b_ala = ax.bar(x + w, [g[3]["auprc"] for g in flank_groups], width=w, color=TEAL, label="3-aa Flanks (Alanine Terminal Padding)")

        # Highlight NetMHCIIpan 4.3k DTU X-Pad bar in red due to 79.6% terminal FP flood
        b_nat[2].set_color(RED)

        for bars, col_idx in ((b_nf, 1), (b_nat, 2), (b_ala, 3)):
            for i_bar, b in enumerate(bars):
                r_m = flank_groups[i_bar][col_idx]
                v = b.get_height()
                tfp = r_m["fp_top1_terminal_pct"]
                lbl = f"{v:.3f}\n({tfp:.0f}% FP)" if tfp >= 20.0 else f"{v:.3f}"
                ax.text(
                    b.get_x() + b.get_width() / 2,
                    v + 0.010,
                    lbl,
                    ha="center",
                    va="bottom",
                    fontsize=7.6,
                    color="#991b1b" if tfp >= 20.0 else NAVY,
                    fontweight="bold" if (tfp >= 20.0 or (i_bar >= 3 and col_idx == 2)) else "normal",
                )
        ax.set_xticks(x)
        ax.set_xticklabels([g[0] for g in flank_groups], fontsize=8.8)
        ax.set_ylabel("Matched 12–21-mer AUPRC Across 39 Class II Alleles")
        ax.set_ylim(0, 0.72)
        ax.set_title("Class II Flanking Context Lift and Terminal-Padding Sensitivity Across Four Predictors", fontweight="bold", pad=36, color=NAVY)
        _clean_ax(ax, "y")
        ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=3, frameon=True, facecolor="white", framealpha=0.95)
        paths.append(_save(fig, "fig18c_class2_flank_context_ablation.png"))

        # ------------------------------------------------------------------
        # Fig 18d: Class II Proteome Prefilter Retention vs. Speed & Coverage
        # ------------------------------------------------------------------
        pref_rows = [
            ("CapHLA Class II EL (No-Flank)", mt_by_name["CapHLA Class II EL (No-Flank)"], "2,178 pairs/s (T4 GPU) | 42/42 alleles | 12–25-mers", True),
            ("HLAIIPred (No-Flank)", mt_by_name["HLAIIPred (No-Flank)"], "111 pairs/s (M1 MPS) | 39/42 alleles | 12–25-mers", False),
            ("DeepMHCIIpro 1.0.2 EL (Alanine)", mt_by_name["DeepMHCIIpro 1.0.2 EL (3-aa Flanks, Alanine-Pad)"], "365 pairs/s (T4 GPU) | 42/42 alleles | 12–21-mers", False),
            ("NetMHCIIpan 4.3h EL (Alanine)", mt_by_name["NetMHCIIpan 4.3h EL (3-aa Flanks, Alanine-Pad)"], "Academic CPU binary | 42/42 alleles | 12–25-mers", False),
            ("NetMHCIIpan 4.3k EL (Alanine)", mt_by_name["NetMHCIIpan 4.3k EL (3-aa Flanks, Alanine-Pad)"], "Academic CPU binary | 42/42 alleles | 12–25-mers", False),
            ("MixMHC2pred 2.0.2 (Native Dash)", mt_by_name["MixMHC2pred 2.0.2 (3-aa Flanks, Native Dash)"], "1,620 pairs/s (1 CPU) | 39/42 alleles | 12–21-mers", False),
            ("Graph-pMHC (Native End Token)", mt_by_name["Graph-pMHC (3-aa Flanks, Native End Token)"], "457 pairs/s (T4 GPU) | 42/42 alleles | 12–25-mers", False),
            ("AEGIS (No-Flank)", mt_by_name["AEGIS (No-Flank)"], "4,425 pairs/s (T4 GPU) | 42/42 alleles | 12–25-mers", False),
        ]
        best_union = max(c2_mt["prefilter_unions"], key=lambda u: u["positive_recall_pct"])

        fig, ax = plt.subplots(figsize=(10.6, 5.6))
        y = np.arange(len(pref_rows))[::-1]
        h = 0.25
        ax.barh(y + h, [r["recall_decoy_10pct"] for _, r, _, _ in pref_rows], height=h, color=SKY, alpha=0.80, label="Top 10% Decoys Kept (10x reduction)")
        ax.barh(y, [r["recall_decoy_5pct"] for _, r, _, _ in pref_rows], height=h, color=TEAL, label="Top 5% Decoys Kept (20x reduction)")
        ax.barh(y - h, [r["recall_decoy_2pct"] for _, r, _, _ in pref_rows], height=h, color=BLUE, label="Top 2% Decoys Kept (50x reduction)")
        ax.axvline(best_union["positive_recall_pct"], color=AMBER, linestyle="--", linewidth=1.35, label=f"Best 3% Union ({best_union['decoy_pass_pct']:.1f}% pass): {best_union['positive_recall_pct']:.1f}%")
        ax.set_yticks(y)
        ax.set_yticklabels([lbl for lbl, _, _, _ in pref_rows], fontsize=8.6)
        ax.set_xlabel("Per-Allele Positive Ligand Recall at Fixed Ensembl 115 Decoy Cutoff (%)")
        ax.set_title("Class II Proteome Prefilter Selection: Recall at 2%–10% Decoy Cutoffs vs. Throughput", fontweight="bold", pad=44, color=NAVY)
        _clean_ax(ax, "x")
        for idx_r, (_, r, meta_txt, is_win) in enumerate(pref_rows):
            yi = y[idx_r]
            text_x = max(r["recall_decoy_10pct"], best_union["positive_recall_pct"]) + 1.8
            ax.text(
                text_x,
                yi,
                f"{r['recall_decoy_5pct']:.1f}% @5%  |  {meta_txt}",
                va="center",
                fontsize=7.6,
                color=TEAL if is_win else NAVY,
                fontweight="bold" if is_win else "normal",
            )
        ax.set_xlim(0, 154)
        ax.set_xticks([0, 20, 40, 60, 80, 100])
        ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95)
        paths.append(_save(fig, "fig18d_class2_prefilter_recall_speed.png"))

    # ------------------------------------------------------------------
    # Fig 15: Mechanistic Cascades vs. MS-Trained Models
    # ------------------------------------------------------------------
    mrows = data["exp7_mechanistic_dogma_apples_to_apples"]["models"]
    fig, ax = plt.subplots(figsize=(10.4, 8.4))
    y = np.arange(len(mrows))[::-1]
    h = 0.27
    ax.barh(y + h, [r["nut_astral_auprc"] for r in mrows], height=h, color=BLUE, label="NUT MS Bioworks Astral (Prevalence 0.29%)")
    ax.barh(y, [r["full_2line_auprc"] for r in mrows], height=h, color=TEAL, label="COLO829/HCC1395 Biognosys Raw (1.00%)")
    ax.barh(y - h, [r["full_2line_auprc_025"] for r in mrows], height=h, color=AMBER, label="COLO829/HCC1395 @0.25% Matched")
    ax.set_yticks(y)
    ax.set_yticklabels([MECH_DISPLAY_MAP.get(r["name"], _pin_nmp(r["name"])) for r in mrows], fontsize=8.2)
    ax.set_xlabel("Whole-Proteome AUPRC (Active Alleles; Raw and Prevalence-Matched @0.25%)")
    ax.set_title("Mechanistic Antigen Processing Cascades vs. MS-Trained Predictors", fontweight="bold", pad=52, color=NAVY)
    _clean_ax(ax, "x")
    ax.legend(bbox_to_anchor=(0.48, 1.01), loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig15_mechanistic_apples_to_apples.png"))

    # ------------------------------------------------------------------
    # Fig 16: Per-Allele NetMHCstabpan Half-Life Saturation Audit
    # ------------------------------------------------------------------
    s_nut = data["exp7_mechanistic_dogma_apples_to_apples"]["per_allele_stability_nut"]
    s_val = data["exp7_mechanistic_dogma_apples_to_apples"]["per_allele_stability_val"]
    combined_s = []
    for a, v in s_nut.items():
        combined_s.append((f"NUT Discovery | {a}", v["delta_hl_sat"], a.startswith("HLA-C")))
    for a, v in s_val.items():
        combined_s.append((f"COLO829/HCC1395 | {a}", v["delta_hl_sat"], a.startswith("HLA-C")))
    combined_s.sort(key=lambda x: x[1])
    fig, ax = plt.subplots(figsize=(10.2, 7.6))
    y = np.arange(len(combined_s))
    deltas = [x[1] for x in combined_s]
    cols = [RED if x[2] else (TEAL if x[1] >= 0 else AMBER) for x in combined_s]
    ax.barh(y, deltas, color=cols, height=0.68)
    ax.axvline(0.0, color=NAVY, linewidth=1.0)
    ax.set_yticks(y)
    ax.set_yticklabels([x[0] for x in combined_s], fontsize=8.8)
    ax.set_xlabel("Within-Allele AUPRC Change from Adding NetMHCstabpan 1.0a Half-Life Saturation")
    ax.set_title("Per-Allele Kinetic Stability Audit Across All Active HLA Alleles", fontweight="bold", pad=50, color=NAVY)
    _clean_ax(ax, "x")
    handles = [
        Patch(facecolor=TEAL, label="Active HLA-A/B (Positive Gain)"),
        Patch(facecolor=AMBER, label="Active HLA-A/B (Negative Change, e.g. HLA-B*18:01)"),
        Patch(facecolor=RED, label="Active HLA-C (Untrained in NetMHCstabpan 1.0a)"),
    ]
    ax.legend(handles=handles, bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig16_per_allele_stability_29active.png"))

    return paths


def main() -> None:
    data = json.loads(RES_JSON.read_text())
    paths = make_all_figures(data)
    print(f"Generated {len(paths)} crisp 300-DPI PNG figures in {FIG_DIR}", flush=True)


if __name__ == "__main__":
    main()
