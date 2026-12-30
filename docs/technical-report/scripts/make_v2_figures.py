"""Generate all 17 crisp single-panel 300-DPI PNG figures for the v2 Living Technical Report.

Reads strictly from ``docs/technical-report/results/unified_v2_results.json`` so every
plotted value matches every table and prose claim identically. Zero invented acronyms,
consistent readable typography, zero clipped axes or legend-over-title collisions.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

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


def _clean_ax(ax: Any, grid_axis: str = "x") -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, linestyle="--", alpha=0.28, color=SLATE)
        ax.set_axisbelow(True)


def _save(fig: Any, name: str) -> Path:
    out = FIG_DIR / name
    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    print(f"  Saved {out.name}", flush=True)
    return out


def _pretty_mech_name(name: str) -> str:
    return (
        name.replace("RiboNN+BJ", "RiboNN + Bekker-Jensen")
        .replace(" + BJ + ", " + Bekker-Jensen + ")
        .replace(" + BJ", " + Bekker-Jensen")
        .replace("No BJ", "No Bekker-Jensen")
        .replace("MF_Proc", "MHCflurry Processing")
        .replace("Pep+NC+TAP+ERAP", "Pepsickle + NetCleave + TAP + ERAP")
        .replace("t1/2(AB)", "HLA-A/B t1/2")
    )


def make_all_figures(data: dict[str, Any]) -> list[Path]:
    paths: list[Path] = []
    from matplotlib.patches import Patch

    # ------------------------------------------------------------------
    # Fig 01: Functional HLA LOH / Allele-Depletion Audit (all 33 alleles)
    # ------------------------------------------------------------------
    al_rows = sorted(
        data["exp0_qc_and_loh"]["allele_loh_audit"],
        key=lambda r: (not r["flagged_loh"], r["vs_best_ab"]),
    )
    fig, ax = plt.subplots(figsize=(10.6, 8.2))
    y = np.arange(len(al_rows))
    vals = [r["vs_best_ab"] * 100.0 for r in al_rows]
    labels = [f"{r['cell']} | {r['allele']}" for r in al_rows]
    cols = [
        RED if r["flagged_loh"] else (BLUE if r["locus"] == "HLA-A" else TEAL if r["locus"] == "HLA-B" else SLATE)
        for r in al_rows
    ]
    bars = ax.barh(y, vals, color=cols, height=0.70, edgecolor=NAVY, linewidth=0.3)
    ax.axvline(8.0, color=RED, linestyle="--", linewidth=1.2, label="8% Best HLA-A/B Threshold")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_xlabel("Top-0.1% Strong-Binder MS Recovery Relative to Cell Line's Best HLA-A/B Allele (%)", fontsize=10.2)
    ax.set_title("Functional HLA LOH Audit Across All 33 (Cell Line, Allele) Pairs (6 Cell Lines)", fontweight="bold", pad=12, color=NAVY, fontsize=12.4)
    _clean_ax(ax, "x")
    for b, r in zip(bars, al_rows):
        tag = f"  {r['rec01_pct']:.2f}% ({r['vs_same_locus']:.2f}x locus) [LOH]" if r["flagged_loh"] else f"  {r['rec01_pct']:.2f}%"
        ax.text(
            b.get_width() + 0.8,
            b.get_y() + b.get_height() / 2,
            tag,
            va="center",
            fontsize=8.4,
            color="#991b1b" if r["flagged_loh"] else NAVY,
            fontweight="bold" if r["flagged_loh"] else "normal",
        )
    ax.set_xlim(0, 126)
    handles = [
        Patch(facecolor=RED, edgecolor=NAVY, label="Flagged Functional LOH (<8% A/B & <=32% locus)"),
        Patch(facecolor=BLUE, edgecolor=NAVY, label="Active HLA-A"),
        Patch(facecolor=TEAL, edgecolor=NAVY, label="Active HLA-B"),
        Patch(facecolor=SLATE, edgecolor=NAVY, label="Active HLA-C"),
    ]
    ax.legend(handles=handles, loc="lower right", frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig01_allele_loh_audit.png"))

    # ------------------------------------------------------------------
    # Fig 02a: CRO Forensics — Raw vs Prevalence-Matched (@0.25%) AUPRC & LOH Lift
    # ------------------------------------------------------------------
    cro = data["exp0_qc_and_loh"]["cro_forensics"]
    fig, ax = plt.subplots(figsize=(9.2, 5.7))
    y = np.arange(len(cro))[::-1]
    lbls = [
        f"{r['cell']} | {'MS Bioworks (2026)' if 'Bioworks' in r['cro'] else ('Biognosys (2023)' if '2023' in r['cro'] else 'Biognosys (2026)')}\n(prev={r['prevalence_pct']:.2f}%, AUROC={r['loh_auroc']:.3f})"
        for r in cro
    ]
    h = 0.34
    ax.barh(y + h / 2, [r["loh_auprc"] for r in cro], height=h, color=BLUE, label="Raw AUPRC (LOH-Aware)")
    ax.barh(y - h / 2, [r["loh_auprc_025"] for r in cro], height=h, color=TEAL, label="Prevalence-Matched @0.25% AUPRC")
    ax.scatter([r["germline_auprc"] for r in cro], y + h / 2, color=RED, marker="D", s=34, zorder=5, label="Germline All-Alleles Raw AUPRC (Pre-LOH)")
    ax.set_yticks(y)
    ax.set_yticklabels(lbls, fontsize=8.3)
    ax.set_xlabel("Whole-Proteome AUPRC (MHCflurry 50% x MHCPrime 50% x log2(1 + Peptide TPM))")
    ax.set_title("Biognosys vs. MS Bioworks: Prevalence Base-Rate Illusion and Functional LOH Impact", fontweight="bold", pad=50, color=NAVY)
    _clean_ax(ax, "x")
    ax.set_xlim(0, 0.33)
    ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig02a_cro_raw_vs_prevalence_matched.png"))

    # ------------------------------------------------------------------
    # Fig 02b: Full-Tryptic Carryover QC Across All 3 Mass Spec Workflows
    # ------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8.8, 4.8))
    y = np.arange(len(cro))[::-1]
    lbls_t = [
        f"{r['cell']} | {'MS Bioworks 2026' if 'Bioworks' in r['cro'] else ('Biognosys 2023' if '2023' in r['cro'] else 'Biognosys 2026')}"
        for r in cro
    ]
    h = 0.36
    ax.barh(y + h / 2, [r["pct_nonbinders_gt5"] for r in cro], height=h, color=AMBER, label="Non-Binders (>5% NetMHCpan EL, % of all hits)")
    ax.barh(y - h / 2, [r["nb_full_tryptic_pct"] for r in cro], height=h, color=RED, label="Full-Tryptic (Prev & C-Term K/R, % of >5% non-binders)")
    ax.set_yticks(y)
    ax.set_yticklabels(lbls_t, fontsize=8.8)
    ax.set_xlabel("Percentage (%)")
    ax.set_title("Non-Binder Tail and Full-Tryptic Serum/Column Carryover Audit (Biognosys 2023 vs. 2026)", fontweight="bold", pad=12, color=NAVY)
    _clean_ax(ax, "x")
    ax.set_xlim(0, 88)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig02b_tryptic_carryover_qc.png"))

    # ------------------------------------------------------------------
    # Fig 03: Experiment 0 Leakage Audit (Within-(Gene, Length) Pure Sequence AUROC)
    # ------------------------------------------------------------------
    leak = sorted(data["exp0_qc_and_loh"]["leakage_audit"], key=lambda r: r["nut_astral_seq_auroc"])
    fig, ax = plt.subplots(figsize=(8.8, 5.2))
    y = np.arange(len(leak))
    h = 0.26
    ax.barh(y + h, [r["nut_astral_seq_auroc"] for r in leak], height=h, color=BLUE, label="NUT 4 Lines | MS Bioworks Astral (2026, Unpublished)")
    ax.barh(y, [r["nut_bgs_seq_auroc"] for r in leak], height=h, color=TEAL, label="NUT 3 Lines | Biognosys DIA (2023, Unpublished)")
    ax.barh(y - h, [r["val_bgs_seq_auroc"] for r in leak], height=h, color=AMBER, label="COLO829, HCC1395 | Biognosys DIA (2026)")
    ax.set_yticks(y)
    ax.set_yticklabels([r["model"] for r in leak], fontsize=8.8)
    ax.set_xlabel("Matched Within-(Gene, Peptide Length) Pure Sequence AUROC (Zero RNA, LOH-Aware)")
    ax.set_title("Experiment 0: Training-Leakage Audit Across All 11.0 Million Proteome Peptides", fontweight="bold", pad=12, color=NAVY)
    ax.set_xlim(0.65, 0.99)
    _clean_ax(ax, "x")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig03_leakage_audit_within_stratum.png"))

    # ------------------------------------------------------------------
    # Fig 04: Experiment 1 — Score Uncompression & Combiner Algebra (Discovery Only)
    # ------------------------------------------------------------------
    e1 = data["exp1_transforms_combiners_coupling"]
    pick_e1 = [
        ("OpenVax v1 + MHCflurry Pres (Naive Prob x sqrt TPM)", "T0 | OpenVax v1 + MHCflurry Pres (Naive Prob x sqrt TPM)", RED),
        ("OpenVax v1 (NetMHCpan BA logistic x sqrt TPM)", "T0 | OpenVax v1: NetMHCpan BA logistic(350,150) x sqrt(TPM)", SLATE),
        ("NetMHCpan BA Uncompressed (inv_rank x HLA-C 0.50 x log2)", "T0 | NetMHCpan BA inv_rank x HLA-C 0.50 x log2(1+Abund)", SLATE),
        ("NetMHCpan EL Uncompressed (inv_rank x HLA-C 0.50 x log2)", "T0 | NetMHCpan EL inv_rank x HLA-C 0.50 x log2(1+Abund)", SKY),
        ("MHCflurry Flanked Uncompressed (inv_rank x HLA-C 0.50 x log2)", "T0 | MHCflurry Flanked inv_rank x HLA-C 0.50 x log2(1+Abund)", SKY),
        ("50/50 Linear Sum Raw Probs x log2(1+Abund)", "P2_MF+MP | Linear sum raw probs x log2(1+A)", AMBER),
        ("50/50 Arithmetic Mean inv_rank x log2(1+Abund)", "P2_MF+MP | Arithmetic mean inv_rank (linear sum)", AMBER),
        ("50/50 Geomean inv_rank x Linear (1+Abund)", "P3_CPL | Core * Linear (1+A)", RED),
        ("50/50 Geomean inv_rank x sqrt(Abund)", "P3_CPL | Core * sqrt(A) [Vaxrank]", AMBER),
        ("50/50 Geomean inv_rank x log2(1+Abund) [Default]", "P2_MF+MP | Geomean inv_rank (multiplicative)", BLUE),
        ("Three-Model Geomean inv_rank x log2(1+Abund)", "P2_3MOD | Geomean inv_rank (multiplicative)", TEAL),
    ]
    fig, ax = plt.subplots(figsize=(9.2, 5.4))
    y = np.arange(len(pick_e1))
    vals_c = [e1[k]["discovery_composite"] for _, k, _ in pick_e1]
    vals_m = [e1[k]["nut_astral_auprc"] for _, k, _ in pick_e1]
    h = 0.36
    ax.barh(y + h / 2, vals_c, height=h, color=[c for _, _, c in pick_e1], alpha=0.92, label="Discovery Composite (MS Bioworks + Biognosys + CTAs)")
    ax.barh(y - h / 2, vals_m, height=h, color=NAVY, alpha=0.45, label="NUT 4 Lines | MS Bioworks Proteome")
    ax.set_yticks(y)
    ax.set_yticklabels([lbl for lbl, _, _ in pick_e1], fontsize=8.5)
    ax.set_xlabel("Discovery AUPRC (LOH-Aware NUT 4 Lines)")
    ax.set_title("Experiment 1 (Discovery): Score Uncompression, Combiner Algebra, and Abundance Coupling", fontweight="bold", pad=12, color=NAVY)
    _clean_ax(ax, "x")
    ax.set_xlim(0, max(vals_c) * 1.18)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig04_transforms_combiners_coupling.png"))

    # ------------------------------------------------------------------
    # Fig 05 & Fig 06: Experiment 2 — RNA vs SimpleTE v3 vs RiboNN on Fixed Anchors
    # ------------------------------------------------------------------
    e2 = data["exp2_abundance_x_pmhc_ladder"]["anchors"]
    for akey, fname, title in [
        ("nmp42_ba", "fig05_abundance_x_pmhc_netmhcpan_ba.png", "Experiment 2A (Discovery): Abundance & TE Scaling on Fixed NetMHCpan 4.2 BA"),
        ("mf_flank", "fig06_abundance_x_pmhc_mhcflurry.png", "Experiment 2B (Discovery): Abundance & TE Scaling on Fixed MHCflurry 2.5.45 Flanked"),
    ]:
        rows = e2[akey]["rows"]
        fig, ax = plt.subplots(figsize=(9.0, 5.5))
        y = np.arange(len(rows))[::-1]
        h = 0.36
        ax.barh(y + h / 2, [r["discovery_composite"] for r in rows], height=h, color=BLUE, label="Discovery Composite AUPRC")
        ax.barh(y - h / 2, [r["nut_astral_auprc"] for r in rows], height=h, color=TEAL, label="NUT 4 Lines | MS Bioworks Proteome AUPRC")
        ax.set_yticks(y)
        ax.set_yticklabels([r["abundance"] for r in rows], fontsize=8.4)
        ax.set_xlabel("Discovery AUPRC (LOH-Aware NUT 4 Lines)")
        ax.set_title(title, fontweight="bold", pad=28, color=NAVY)
        _clean_ax(ax, "x")
        ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95)
        paths.append(_save(fig, fname))

    # ------------------------------------------------------------------
    # Fig 07 & Fig 08: Experiment 3 — All 13 Antigen Processing Predictors (Discovery Only)
    # ------------------------------------------------------------------
    e3 = data["exp3_processing_sweep"]
    for bkey, fname, title in [
        ("mhcprime", "fig07_processing_on_flankblind.png", "Experiment 3A (Discovery): 13 Antigen Processing Predictors on Flank-Blind MHCPrime"),
        ("mf50_prime50", "fig08_processing_on_ensemble.png", "Experiment 3B (Discovery): 13 Antigen Processing Predictors on Flanked 50/50 Ensemble"),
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
        ax.set_yticklabels([f"{r['name']} (b={r['selected_beta']:.2f})" for r in others], fontsize=8.4)
        ax.set_xlabel(f"Delta Discovery Composite AUPRC vs. Baseline ({base_c:.4f})")
        ax.set_title(title, fontweight="bold", pad=12, color=NAVY)
        _clean_ax(ax, "x")
        paths.append(_save(fig, fname))

    # ------------------------------------------------------------------
    # Fig 09: Experiment 4A — 9-Model pMHC Factorial (EXACT locked betas!)
    # ------------------------------------------------------------------
    e4 = data["exp4_pmhc_factorial_pairwise_greedy"]
    lb = e4["locked_betas"]
    frows = sorted(e4["factorial"], key=lambda r: r["plus_abund"]["discovery_composite"])
    fig, ax = plt.subplots(figsize=(9.2, 5.2))
    y = np.arange(len(frows))
    ax.barh(y, [r["plus_abund"]["discovery_composite"] for r in frows], height=0.56, color=SKY, alpha=0.82, label="+Abundance (log2 Peptide TPM x SimpleTE)")
    ax.scatter([r["pmhc_only"]["discovery_composite"] for r in frows], y, color=SLATE, marker="o", s=46, zorder=5, label="pMHC Only (Zero RNA)")
    ax.scatter([r["plus_abund_pep"]["discovery_composite"] for r in frows], y, color=TEAL, marker="D", s=48, zorder=6, label=f"+Abundance + Pepsickle N+C (beta={lb['pepsickle_nc_beta']:.2f})")
    ax.scatter([r["plus_abund_mfproc"]["discovery_composite"] for r in frows], y, color=RED, marker="^", s=52, zorder=6, label=f"+Abundance + MHCflurry Proc (beta={lb['mf_proc_on_mhcprime_beta']:.2f})")
    ax.set_yticks(y)
    ax.set_yticklabels([r["label"] for r in frows], fontsize=8.8)
    ax.set_xlabel("Discovery Composite AUPRC (LOH-Aware NUT 4 Lines)")
    ax.set_title("Experiment 4A (Discovery): 9-Model pMHC Factorial (Exact Locked Processing Betas)", fontweight="bold", pad=12, color=NAVY)
    _clean_ax(ax, "x")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig09_pmhc_factorial_9models.png"))

    # ------------------------------------------------------------------
    # Fig 10: Experiment 4B — 9x9 Pairwise pMHC Synergy Heatmap
    # ------------------------------------------------------------------
    pw = e4["pairwise"]
    mat = np.array(pw["composite"], dtype=np.float64)
    plbls = pw["labels"]
    fig, ax = plt.subplots(figsize=(9.2, 7.2))
    im = ax.imshow(mat, cmap="YlGnBu", vmin=float(np.min(mat)), vmax=float(np.max(mat)))
    ax.set_xticks(range(len(plbls)))
    ax.set_yticks(range(len(plbls)))
    ax.set_xticklabels(plbls, rotation=34, ha="right", fontsize=9.0)
    ax.set_yticklabels(plbls, fontsize=9.0)
    mid = 0.5 * (float(np.min(mat)) + float(np.max(mat)))
    for i in range(len(plbls)):
        for j in range(len(plbls)):
            ax.text(j, i, f"{mat[i, j]:.3f}", ha="center", va="center", fontsize=8.6, color="white" if mat[i, j] > mid + 0.03 else NAVY)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Discovery Composite AUPRC (50/50 Geomean)")
    ax.set_title("Experiment 4B (Discovery): 9 x 9 Pairwise pMHC Synergy Matrix (LOH-Aware)", fontweight="bold", pad=12, color=NAVY)
    paths.append(_save(fig, "fig10_pairwise_synergy_matrix.png"))

    # ------------------------------------------------------------------
    # Fig 11: Experiment 4C — Greedy Selection Trajectory (EVERY Step Labeled!)
    # ------------------------------------------------------------------
    tr = e4["greedy_tracks"]
    fig, ax = plt.subplots(figsize=(10.0, 5.6))
    full_m = {
        "mf_flank": "MHCflurry",
        "mhcprime": "MHCPrime",
        "hlapollo": "HLApollo",
        "nmp42_el": "NetMHCpan EL",
        "mf_noflank": "MHCflurry No-Flank",
        "bigmhc_el": "BigMHC EL",
        "caphla_el": "CapHLA EL",
        "nmp42_ba": "NetMHCpan BA",
        "mf_ba": "MHCflurry BA",
    }
    specs = [
        ("all_predictors", "All Predictors (+HLApollo)", PURPLE, "o", [12, 12, 11, 12, 11, 12, 11, 12]),
        ("open_source", "Open-Source Only", BLUE, "s", [-17, -17, -17, -17, -17, -17, -17, -17]),
        ("pan_mammalian", "Pan-Mammalian (MHCflurry + NetMHCpan)", TEAL, "^", [-16, 11, -16, 11, -16, 11, -16, 11]),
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
    ax.set_xlabel("Greedy Forward Selection Step (Each Step Explicitly Labeled)")
    ax.set_ylabel("Discovery Composite AUPRC (LOH-Aware)")
    ax.set_title("Experiment 4C (Discovery): Honest Greedy Forward Selection Trajectory", fontweight="bold", pad=12, color=NAVY)
    ax.set_xticks(range(1, 9))
    ax.set_xlim(0.45, 8.65)
    _clean_ax(ax, "y")
    all_ys = [s["discovery_composite"] for t in tr.values() for s in t]
    ax.set_ylim(min(all_ys) - 0.042, max(all_ys) + 0.032)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig11_greedy_selection_trajectory.png"))

    # ------------------------------------------------------------------
    # Fig 12: Experiment 5 — Cysteine Safety Audit (Discovery NUT 4 Lines)
    # ------------------------------------------------------------------
    e5 = data["exp5_cysteine_audit"]
    fig, ax = plt.subplots(figsize=(9.2, 5.7))
    y = np.arange(len(e5))[::-1]
    h = 0.36
    ax.barh(y + h / 2, [r["nut_cys_top1pct"] for r in e5], height=h, color=RED, label="Top-1% Cysteine Ratio")
    ax.barh(y - h / 2, [r["nut_cys_top5pct"] for r in e5], height=h, color=AMBER, label="Top-5% Cysteine Ratio")
    ax.axvline(1.0, color=NAVY, linestyle="--", linewidth=1.1, label="Unbiased Parity (1.0x)")
    ax.set_yticks(y)
    ax.set_yticklabels([r["name"] for r in e5], fontsize=8.3)
    ax.set_xlabel("Relative Cysteine Selection Ratio (Conditioned on NetMHCpan 4.2 BA <= 0.50%)")
    ax.set_title("Experiment 5 (Discovery): Cysteine Bias Audit and Explicit Cysteine Rescue", fontweight="bold", pad=28, color=NAVY)
    _clean_ax(ax, "x")
    ax.set_xlim(0, 1.08)
    ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=3, frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig12_cysteine_safety_audit.png"))

    # ------------------------------------------------------------------
    # Fig 13: Section 9 — Final Blind Validation Vault (Full Proteome & CTAs, LOH-Aware vs Germline)
    # ------------------------------------------------------------------
    v_loh = data["exp6_final_blind_validation_vault"]["loh_aware_vault"]
    v_germ = {r["name"]: r for r in data["exp6_final_blind_validation_vault"]["germline_all_alleles_vault"]}
    fig, ax = plt.subplots(figsize=(10.5, 7.2))
    y = np.arange(len(v_loh))[::-1]
    h = 0.34
    ax.barh(y + h / 2, [r["full_2line_auprc"] for r in v_loh], height=h, color=BLUE, label="LOH-Aware Full Proteome AUPRC (COLO829 Active 3 + HCC1395)")
    ax.barh(y - h / 2, [r["cta_auprc"] for r in v_loh], height=h, color=TEAL, label="LOH-Aware CTA AUPRC (487 CTAs)")
    ax.scatter([v_germ[r["name"]]["full_2line_auprc"] for r in v_loh], y + h / 2, color=RED, marker="D", s=34, zorder=5, label="Germline Pre-LOH Full Proteome AUPRC")
    ax.set_yticks(y)
    ax.set_yticklabels([r["name"] for r in v_loh], fontsize=8.5)
    ax.set_xlabel("Held-Out Blind Validation AUPRC (COLO829 & HCC1395 | Biognosys DIA)")
    ax.set_title("Section 9: Held-Out Blind Validation Vault (Whole Proteome & CTAs, LOH-Aware vs. Germline)", fontweight="bold", pad=50, color=NAVY)
    _clean_ax(ax, "x")
    ax.legend(bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig13_blind_validation_full_and_ctas.png"))

    # ------------------------------------------------------------------
    # Fig 14: Section 9 — Final Blind Validation Vault (1,362 Somatic Mutations)
    # ------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(10.5, 6.8))
    y = np.arange(len(v_loh))[::-1]
    bars = ax.barh(y, [r["somatic_auprc"] for r in v_loh], height=0.64, color=PURPLE, alpha=0.88)
    ax.set_yticks(y)
    ax.set_yticklabels([r["name"] for r in v_loh], fontsize=8.5)
    ax.set_xlabel("Held-Out Somatic Mutation-Level AUPRC (1,362 Expressed Mutations; COLO829 Active 3 Alleles)")
    ax.set_title("Section 9: Held-Out Blind Validation on Somatic Neoantigens (AUPRC & Top-5 / 10 / 20 Recall)", fontweight="bold", pad=12, color=NAVY)
    _clean_ax(ax, "x")
    for b, r in zip(bars, v_loh):
        ax.text(b.get_width() + 0.008, b.get_y() + b.get_height() / 2, f"{r['somatic_auprc']:.3f} ({r['somatic_t5']}/{r['somatic_t10']}/{r['somatic_t20']})", va="center", fontsize=8.5, color=NAVY)
    ax.set_xlim(0, max(r["somatic_auprc"] for r in v_loh) * 1.24)
    paths.append(_save(fig, "fig14_blind_validation_somatic.png"))

    # ------------------------------------------------------------------
    # Fig 15: Section 10 — Apples-to-Apples Mechanistic Dogma vs MS-Trained Models
    # ------------------------------------------------------------------
    mrows = data["exp7_mechanistic_dogma_apples_to_apples"]["models"]
    fig, ax = plt.subplots(figsize=(10.2, 8.2))
    y = np.arange(len(mrows))[::-1]
    h = 0.27
    ax.barh(y + h, [r["nut_astral_auprc"] for r in mrows], height=h, color=BLUE, label="NUT MS Bioworks Astral (Prev. 0.29%)")
    ax.barh(y, [r["full_2line_auprc"] for r in mrows], height=h, color=TEAL, label="COLO829/HCC1395 Biognosys Raw (1.00%)")
    ax.barh(y - h, [r["full_2line_auprc_025"] for r in mrows], height=h, color=AMBER, label="COLO829/HCC1395 @0.25% Matched")
    ax.set_yticks(y)
    wrapped_m = [
        _pretty_mech_name(r["name"]).replace(": ", ":\n").replace(" (Apples-to-Apples)", "\n(Apples-to-Apples)")
        for r in mrows
    ]
    ax.set_yticklabels(wrapped_m, fontsize=8.3)
    ax.set_xlabel("Whole-Proteome AUPRC (LOH-Aware; Raw and Prevalence-Matched @0.25%)")
    ax.set_title("Section 10: Strictly Apples-to-Apples Mechanistic Dogma vs. Standalone MS Models", fontweight="bold", pad=52, color=NAVY)
    _clean_ax(ax, "x")
    ax.legend(bbox_to_anchor=(0.48, 1.01), loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95)
    paths.append(_save(fig, "fig15_mechanistic_apples_to_apples.png"))

    # ------------------------------------------------------------------
    # Fig 16: Section 10 — Per-Allele NetMHCstabpan Half-Life Saturation Lift (29 Active Alleles)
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
    ax.set_xlabel("Within-Allele AUPRC Change from Adding Same-Allele NetMHCstabpan t1/2 Saturation")
    ax.set_title("Section 10: Per-Allele Kinetic Stability Audit Across All Active Alleles (NUT + Validation)", fontweight="bold", pad=50, color=NAVY)
    _clean_ax(ax, "x")
    handles = [
        Patch(facecolor=TEAL, label="Active HLA-A/B (Positive Lift)"),
        Patch(facecolor=AMBER, label="Active HLA-A/B (Negative Delta, e.g. HLA-B*18:01)"),
        Patch(facecolor=RED, label="Active HLA-C (Untrained in NetMHCstabpan 1.0)"),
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
