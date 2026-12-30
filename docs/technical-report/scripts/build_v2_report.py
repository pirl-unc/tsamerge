"""Build the Living Technical Report (v2) in Markdown and clean technical-report PDF.

Reads strictly from ``docs/technical-report/results/unified_v2_results.json`` and embeds
all 17 crisp 300-DPI single-panel PNG figures from ``docs/technical-report/figures/``.
Designed in a modern technical-report style (clean deep-navy headings, readable serif body
prose, clickable internal Table of Contents & Roadmap links, minimalist booktabs tables,
subtle left-ruled section summaries, and plain immunology/proteomics terminology).
"""
from __future__ import annotations

import io
import json
import re
from pathlib import Path
from typing import Any
from xml.sax.saxutils import escape

from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.platypus import (
    HRFlowable,
    Image,
    KeepTogether,
    PageBreak,
    Paragraph,
    Preformatted,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

ROOT = Path(__file__).resolve().parents[1]
RES_JSON = ROOT / "results" / "unified_v2_results.json"
FIG_DIR = ROOT / "figures"
OUT_MD = ROOT / "epitope_prioritization_report.md"
OUT_PDF = ROOT / "epitope_prioritization_report.pdf"

PACKAGE_VERSION = "tsamerge 0.7.12"
REPORT_DATE = "2026-12-30"

# Balanced modern technical-report palette (between Nature monochrome and a blog post)
INK = colors.HexColor("#0f172a")
BODY_INK = colors.HexColor("#1f2937")
NAVY_ACCENT = colors.HexColor("#1e3a8a")
TEAL_ACCENT = colors.HexColor("#0f766e")
MUTED = colors.HexColor("#475569")
RULE_DARK = colors.HexColor("#1e293b")
RULE_MID = colors.HexColor("#94a3b8")
RULE_FAINT = colors.HexColor("#e2e8f0")
HEADER_BG = colors.HexColor("#f8fafc")
CODE_BG = colors.HexColor("#f8fafc")
LOH_TINT = colors.HexColor("#fff1f2")

TEXT_W_IN = 7.00  # 8.50 in letter width minus 2 x 0.75 in margins

RULE_DISPLAY_MAP: dict[str, str] = {
    "OpenVax v1 (Vaxrank: NetMHCpan BA logistic x sqrt TPM)": "Vaxrank (NetMHCpan 4.2c BA logistic x sqrt TPM)",
    "OpenVax v1 + MHCflurry Pres (Naive Raw Prob x sqrt TPM)": "MHCflurry 2.5.45 raw probability x sqrt TPM",
    "LENS Priority Score (NetMHCpan BA linear x log2 TPM)": "LENS (NetMHCpan 4.2c BA linear x log2 TPM)",
    "pVACtools / pVACseq (Pass <=500nM, TPM>=1; Sum-of-Ranks)": "pVACtools / pVACseq (<=500 nM, TPM>=1, rank sum)",
    "MuPeXI Priority Score (NetMHCpan EL logistic x tanh TPM)": "MuPeXI (NetMHCpan 4.2c EL logistic x tanh TPM)",
    "NetMHCpan 4.2 BA Uncompressed (inv_rank x HLA-C 0.50 x log2 A)": "NetMHCpan 4.2c BA (1/%Rank x HLA-C 0.50 x log2 Abund.)",
    "NetMHCpan 4.2 EL Uncompressed (inv_rank x HLA-C 0.50 x log2 A)": "NetMHCpan 4.2c EL (1/%Rank x HLA-C 0.50 x log2 Abund.)",
    "MHCflurry 2.5.45 Flanked Uncompressed (inv_rank x HLA-C 0.50 x log2 A)": "MHCflurry 2.5.45 Flanked (1/%Rank x HLA-C 0.50 x log2 Abund.)",
    "MHCPrime Uncompressed (Flank-Blind Solo)": "MHCPrime alone (flank-blind, 1/%Rank)",
    "MHCPrime x MHCflurry 15-aa Processing (Flank-Blind Rescue)": "MHCPrime x MHCflurry 2.5.45 Processing",
    "MHCflurry (50%) x MHCPrime (50%) x Pepsickle (Open-Source Default)": "MHCflurry (50%) x MHCPrime (50%) x Pepsickle",
    "MHCflurry (50%) x MHCPrime (50%) x MHCflurry Proc (Discovery Proc Alt)": "MHCflurry (50%) x MHCPrime (50%) x MHCflurry Processing",
    "Discovery Greedy Open-Source (43/43/14 +BigMHC) x Pepsickle": "MHCflurry (43%) x MHCPrime (43%) x BigMHC EL (14%) x Pepsickle",
    "Ablation: Open-Source Default + 10% Global MHCflurry BA Soft-OR": "90% MHCflurry/MHCPrime + 10% MHCflurry BA (global blend)",
    "Open-Source Default + Explicit Cysteine Rescue (50/50 NetMHCpan BA)": "MHCflurry/MHCPrime + Cysteine rescue (50/50 NetMHCpan 4.2c BA)",
    "Open-Source Default + Explicit Cysteine Rescue (max NetMHCpan BA)": "MHCflurry/MHCPrime + Cysteine rescue (max NetMHCpan 4.2c BA)",
    "Three-Model Equal (MHCflurry x MHCPrime x HLApollo x Pepsickle)": "MHCflurry x MHCPrime x HLApollo (equal) x Pepsickle",
    "Pan-Mammalian (MHCflurry x NetMHCpan EL x Pepsickle, SimpleTE Joint)": "Pan-Mammalian: MHCflurry x NetMHCpan 4.2c EL x Pepsickle",
    "NetMHCpan 4.2 BA (In-Vitro Reference)": "NetMHCpan 4.2c BA (in-vitro reference)",
    "NetMHCpan 4.2 EL": "NetMHCpan 4.2c EL",
    "MHCflurry 2.5.45 BA (In-Vitro + MS-Reg)": "MHCflurry 2.5.45 BA (in-vitro + MS-regularized)",
    "Open-Source Default (50/50 + Pepsickle, No Global BA)": "MHCflurry (50%) x MHCPrime (50%) x Pepsickle",
    "Ablation: +10% Global MHCflurry BA Soft-OR": "90% MHCflurry/MHCPrime + 10% MHCflurry BA (global blend)",
    "Ablation: +10% Global NetMHCpan BA Soft-OR": "90% MHCflurry/MHCPrime + 10% NetMHCpan 4.2c BA (global blend)",
    "Explicit Cysteine Rescue (50/50 NetMHCpan BA on Cys)": "MHCflurry/MHCPrime + Cysteine rescue (50/50 NetMHCpan 4.2c BA)",
    "Explicit Cysteine Rescue (max NetMHCpan BA on Cys)": "MHCflurry/MHCPrime + Cysteine rescue (max NetMHCpan 4.2c BA)",
}

MECH_DISPLAY_MAP: dict[str, str] = {
    "Chain 0 (0% MS Biochemical): RiboNN+BJ -> 20S+TAP+ERAP -> 3-BA Z_mean + t1/2(AB)": "Biochemical cascade (0% MS): 20S + TAP + ERAP + 3-BA (mean norm.) + half-life",
    "Chain 1 (Epitope Proteasome): RiboNN+BJ -> Pep+NC+TAP+ERAP -> 3-BA Z_mean + t1/2(AB)": "Proteasome-tuned cascade: Pepsickle + NetCleave + TAP + ERAP + 3-BA + half-life",
    "Chain 2 (Flanked Proc, Zero MS-EL pMHC): RiboNN+BJ -> MF_Proc -> 3-BA Z_mean + t1/2(AB)": "Flanked-processing cascade: MHCflurry Proc + 3-BA (mean norm.) + half-life",
    "Chain 2 (Z_tot Full ER Sum): RiboNN+BJ -> MF_Proc -> 3-BA Z_tot + t1/2(AB)": "Flanked-processing cascade: MHCflurry Proc + 3-BA (total-pool norm.) + half-life",
    "Chain 2 (Bare: RiboNN Only, No BJ, No t1/2)": "Flanked-processing cascade: MHCflurry Proc + 3-BA (RiboNN only)",
    "NetMHCpan 4.2 EL x RiboNN (Bare)": "NetMHCpan 4.2c EL x RiboNN",
    "NetMHCpan 4.2 EL x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)": "NetMHCpan 4.2c EL x RiboNN + Bekker-Jensen + HLA-A/B half-life",
    "MHCPrime x RiboNN (Bare)": "MHCPrime x RiboNN",
    "MHCPrime x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)": "MHCPrime x RiboNN + Bekker-Jensen + HLA-A/B half-life",
    "MHCflurry 2.5.45 Flanked x RiboNN (Bare)": "MHCflurry 2.5.45 Flanked x RiboNN",
    "MHCflurry 2.5.45 Flanked x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)": "MHCflurry 2.5.45 Flanked x RiboNN + Bekker-Jensen + HLA-A/B half-life",
    "HLApollo (10-aa Flanks) x RiboNN (Bare)": "HLApollo (10-aa flanks) x RiboNN",
    "HLApollo (10-aa Flanks) x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)": "HLApollo (10-aa flanks) x RiboNN + Bekker-Jensen + HLA-A/B half-life",
    "Open-Source Default (SimpleTE, Frozen Baseline)": "MHCflurry/MHCPrime/Pepsickle (SimpleTE v3)",
    "Open-Source Default + RiboNN + Bekker-Jensen (w=0.25)": "MHCflurry/MHCPrime/Pepsickle + RiboNN + Bekker-Jensen",
    "Open-Source Default + RiboNN + BJ + HLA-A/B t1/2": "MHCflurry/MHCPrime/Pepsickle + RiboNN + Bekker-Jensen + HLA-A/B half-life",
    "Three-Model Equal (SimpleTE, Frozen Baseline)": "MHCflurry/MHCPrime/HLApollo/Pepsickle (SimpleTE v3)",
    "Three-Model Equal + RiboNN + Bekker-Jensen (w=0.25)": "MHCflurry/MHCPrime/HLApollo/Pepsickle + RiboNN + Bekker-Jensen",
    "Three-Model Equal + RiboNN + BJ + HLA-A/B t1/2": "MHCflurry/MHCPrime/HLApollo/Pepsickle + RiboNN + Bekker-Jensen + HLA-A/B half-life",
}

PROC_DISPLAY_MAP: dict[str, str] = {
    "Pepsickle Human Joint N+C (nterm_cterm)": "Pepsickle Human N+C cleavage",
    "Pepsickle Human C-Terminal (cterm)": "Pepsickle Human C-terminal cleavage",
    "Pepsickle Human Legacy (cterm_max_internal)": "Pepsickle Human C-term & internal",
    "NetCleave_I (C-Terminal Proteasome)": "NetCleave Class I (C-terminal)",
    "NRDC Internal Dibasic Absence": "Nardilysin (no internal dibasic)",
    "MEROPS Cathepsin L C-Term PWM": "Cathepsin L C-terminal matrix",
}

MODEL_TOKEN_NAMES: dict[str, str] = {
    "mf_flank": "MHCflurry Flanked",
    "mhcprime": "MHCPrime",
    "bigmhc_el": "BigMHC EL",
    "hlapollo": "HLApollo",
    "nmp42_el": "NetMHCpan 4.2c EL",
    "caphla_el": "CapHLA EL",
    "mf_noflank": "MHCflurry No-Flank",
    "nmp42_ba": "NetMHCpan 4.2c BA",
    "mf_ba": "MHCflurry 2.5.45 BA",
}


def _md_esc(cell: Any) -> str:
    return str(cell).replace("|", "\\|").replace("\n", " ")


def _md_slug(heading: str) -> str:
    s = heading.lower()
    s = re.sub(r"[^a-z0-9\s-]", "", s)
    return re.sub(r"\s+", "-", s.strip())


def _pretty_weights(weights: dict[str, float]) -> str:
    parts = [f"{round(100 * w)}% {MODEL_TOKEN_NAMES.get(k, k)}" for k, w in sorted(weights.items(), key=lambda kv: -kv[1]) if w > 0]
    return " + ".join(parts)


def _scale_widths(widths: list[float], target: float = TEXT_W_IN) -> list[float]:
    tot = sum(widths)
    return [w * (target / tot) * inch for w in widths]


def _to_rl_html(text: str) -> str:
    """Convert minimal Markdown (**bold**) and math subscripts to ReportLab XML.

    Preserves literal asterisks inside HLA alleles (for example, HLA-B*08:01).
    """
    html = escape(text)
    html = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", html)
    html = html.replace("log2(", "log<sub>2</sub>(")
    html = html.replace("log10(", "log<sub>10</sub>(")
    html = html.replace("t1/2", "t<sub>1/2</sub>")
    return html


class _AnchoredDocTemplate(SimpleDocTemplate):
    """SimpleDocTemplate subclass recording exact section page numbers and PDF outlines."""

    def __init__(self, *args: Any, page_map: dict[str, int] | None = None, **kwargs: Any) -> None:
        super().__init__(*args, **kwargs)
        self.page_map: dict[str, int] = page_map if page_map is not None else {}

    def afterFlowable(self, flowable: Any) -> None:
        anchor = getattr(flowable, "_toc_anchor", None)
        title = getattr(flowable, "_toc_title", None)
        if anchor and title:
            self.page_map[anchor] = self.page
            self.canv.bookmarkPage(anchor)
            self.canv.addOutlineEntry(title, anchor, level=0)


def _draw_running_chrome(canvas: Any, doc: Any) -> None:
    """Clean running header and page number on pages 2+."""
    canvas.saveState()
    page_num = canvas.getPageNumber()
    if page_num > 1:
        y_hdr = letter[1] - 0.48 * inch
        canvas.setFont("Helvetica", 7.8)
        canvas.setFillColor(MUTED)
        canvas.drawString(0.75 * inch, y_hdr, "Full-Proteome MHC Class I Epitope Prioritization")
        canvas.drawRightString(letter[0] - 0.75 * inch, y_hdr, f"Living Technical Report ({PACKAGE_VERSION})")
        canvas.setStrokeColor(RULE_FAINT)
        canvas.setLineWidth(0.5)
        canvas.line(0.75 * inch, y_hdr - 4, letter[0] - 0.75 * inch, y_hdr - 4)
    canvas.setFont("Helvetica", 8.0)
    canvas.setFillColor(MUTED)
    canvas.drawCentredString(letter[0] / 2.0, 0.46 * inch, str(page_num))
    canvas.restoreState()


def build_report(data: dict[str, Any], *, _page_map: dict[str, int] | None = None) -> tuple[Path, Path]:
    e0 = data["exp0_qc_and_loh"]
    e1 = data["exp1_transforms_combiners_coupling"]
    e2 = data["exp2_abundance_x_pmhc_ladder"]
    e3 = data["exp3_processing_sweep"]
    e4 = data["exp4_pmhc_factorial_pairwise_greedy"]
    e5 = data["exp5_cysteine_audit"]
    e6 = data["exp6_final_blind_validation_vault"]
    e7 = data["exp7_mechanistic_dogma_apples_to_apples"]

    cro_rows = e0["cro_forensics"]
    v_loh = e6["loh_aware_vault"]
    v_germ = {r["name"]: r for r in e6["germline_all_alleles_vault"]}
    v_by_name = {r["name"]: r for r in v_loh}
    lb = e4["locked_betas"]

    r_ov1 = v_by_name["OpenVax v1 (Vaxrank: NetMHCpan BA logistic x sqrt TPM)"]
    r_ov1_mf = v_by_name["OpenVax v1 + MHCflurry Pres (Naive Raw Prob x sqrt TPM)"]
    r_mf_solo = v_by_name["MHCflurry 2.5.45 Flanked Uncompressed (inv_rank x HLA-C 0.50 x log2 A)"]
    r_os = v_by_name["MHCflurry (50%) x MHCPrime (50%) x Pepsickle (Open-Source Default)"]
    r_os_mfproc = v_by_name["MHCflurry (50%) x MHCPrime (50%) x MHCflurry Proc (Discovery Proc Alt)"]
    r_os_soft = v_by_name["Ablation: Open-Source Default + 10% Global MHCflurry BA Soft-OR"]
    r_cys50 = v_by_name["Open-Source Default + Explicit Cysteine Rescue (50/50 NetMHCpan BA)"]
    r_3mod = v_by_name["Three-Model Equal (MHCflurry x MHCPrime x HLApollo x Pepsickle)"]
    r_pan = v_by_name["Pan-Mammalian (MHCflurry x NetMHCpan EL x Pepsickle, SimpleTE Joint)"]
    r_greedy = next(r for r in v_loh if r["name"].startswith("Discovery Greedy Open-Source"))

    r_os_germ = v_germ[r_os["name"]]

    nut_msb_hits = sum(r["n_noncta_hits"] for r in cro_rows if "Bioworks" in r["cro"])
    nut_cta_hits = sum(r["n_cta_hits"] for r in cro_rows if "Bioworks" in r["cro"])
    nut_bgs_hits = sum(r["n_noncta_hits"] for r in cro_rows if "2023" in r["cro"])
    val_noncta_hits = sum(r["n_noncta_hits"] for r in cro_rows if "2026" in r["cro"] and "Biognosys" in r["cro"])
    val_cta_hits = sum(r["n_cta_hits"] for r in cro_rows if "2026" in r["cro"] and "Biognosys" in r["cro"])
    tot_rows = sum(r["n_noncta_rows"] + r["n_cta_rows"] for r in cro_rows if "2023" not in r["cro"])

    leak_by_model = {r["model"]: r for r in e0["leakage_audit"]}
    lk_nmp_ba = leak_by_model["NetMHCpan 4.2 BA"]
    lk_nmp_el = leak_by_model["NetMHCpan 4.2 EL"]
    lk_mf = leak_by_model["MHCflurry 2.5.45 Flanked"]
    lk_mp = leak_by_model["MHCPrime"]
    lk_ap = leak_by_model["HLApollo (10-aa Flanks)"]

    cro_by_key = {
        (
            r["cell"],
            "Bioworks" if "Bioworks" in r["cro"] else ("Biognosys2023" if "2023" in r["cro"] else "Biognosys2026"),
        ): r
        for r in cro_rows
    }
    cro_colo = cro_by_key[("COLO829", "Biognosys2026")]
    cro_hcc = cro_by_key[("HCC1395", "Biognosys2026")]
    nut_msb_cros = [r for r in cro_rows if "Bioworks" in r["cro"]]
    nut_msb_prev_lo = min(r["prevalence_pct"] for r in nut_msb_cros)
    nut_msb_prev_hi = max(r["prevalence_pct"] for r in nut_msb_cros)
    nut_msb_prev_mean = sum(r["prevalence_pct"] for r in nut_msb_cros) / len(nut_msb_cros)
    nut_msb_ap25_lo = min(r["loh_auprc_025"] for r in nut_msb_cros)
    nut_msb_ap25_hi = max(r["loh_auprc_025"] for r in nut_msb_cros)
    nut_msb_auc_lo = min(r["loh_auroc"] for r in nut_msb_cros)
    nut_msb_auc_hi = max(r["loh_auroc"] for r in nut_msb_cros)
    val_auc_lo = min(cro_colo["loh_auroc"], cro_hcc["loh_auroc"])
    val_auc_hi = max(cro_colo["loh_auroc"], cro_hcc["loh_auroc"])
    stab_nut_b18 = e7["per_allele_stability_nut"].get("HLA-B*18:01", {}).get("delta_hl_sat", 0.0)

    m_by_name = {r["name"]: r for r in e7["models"]}
    m_ch0 = m_by_name["Chain 0 (0% MS Biochemical): RiboNN+BJ -> 20S+TAP+ERAP -> 3-BA Z_mean + t1/2(AB)"]
    m_ch2 = m_by_name["Chain 2 (Flanked Proc, Zero MS-EL pMHC): RiboNN+BJ -> MF_Proc -> 3-BA Z_mean + t1/2(AB)"]
    m_ch2_zt = m_by_name["Chain 2 (Z_tot Full ER Sum): RiboNN+BJ -> MF_Proc -> 3-BA Z_tot + t1/2(AB)"]
    m_ch2_bare = m_by_name["Chain 2 (Bare: RiboNN Only, No BJ, No t1/2)"]
    m_mf_bare = m_by_name["MHCflurry 2.5.45 Flanked x RiboNN (Bare)"]
    m_mf_ap = m_by_name["MHCflurry 2.5.45 Flanked x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)"]
    m_mp_ap = m_by_name["MHCPrime x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)"]
    m_ap_ap = m_by_name["HLApollo (10-aa Flanks) x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)"]
    m_os_st = m_by_name["Open-Source Default (SimpleTE, Frozen Baseline)"]
    m_os_bj = m_by_name["Open-Source Default + RiboNN + Bekker-Jensen (w=0.25)"]
    m_os_stab = m_by_name["Open-Source Default + RiboNN + BJ + HLA-A/B t1/2"]
    m_3_bj = m_by_name["Three-Model Equal + RiboNN + Bekker-Jensen (w=0.25)"]
    m_3_stab = m_by_name["Three-Model Equal + RiboNN + BJ + HLA-A/B t1/2"]

    cb = e0["ms_chemistry_bias"]
    cys_lo, cys_hi = min(r["cys_rel_rate"] for r in cb), max(r["cys_rel_rate"] for r in cb)
    met_lo, met_hi = min(r["met_rel_rate"] for r in cb), max(r["met_rel_rate"] for r in cb)
    gr_lo, gr_hi = min(r["gravy_lt_m15_rel_rate"] for r in cb), max(r["gravy_lt_m15_rel_rate"] for r in cb)

    p_prime = {r["col"]: r for r in e3["mhcprime"]["rows"]}
    p_ens = {r["col"]: r for r in e3["mf50_prime50"]["rows"]}
    p_ens_base = e3["mf50_prime50"]["rows"][0]
    p_prime_base = e3["mhcprime"]["rows"][0]

    best_os_greedy = max(e4["greedy_tracks"]["open_source"], key=lambda s: s["discovery_composite"])
    os_greedy_pretty = _pretty_weights(best_os_greedy["weights"])
    os_step5_c = best_os_greedy["discovery_composite"]
    best_all_greedy = max(e4["greedy_tracks"]["all_predictors"], key=lambda s: s["discovery_composite"])
    all_greedy_pretty = _pretty_weights(best_all_greedy["weights"])
    all_step3_c = best_all_greedy["discovery_composite"]

    e5_by_name = {r["name"]: r for r in e5}
    c_nmp_ba = e5_by_name["NetMHCpan 4.2 BA (In-Vitro Reference)"]
    c_mf_ba = e5_by_name["MHCflurry 2.5.45 BA (In-Vitro + MS-Reg)"]
    c_os_pure = e5_by_name["Open-Source Default (50/50 + Pepsickle, No Global BA)"]
    c_soft = e5_by_name["Ablation: +10% Global MHCflurry BA Soft-OR"]
    c_resc = e5_by_name["Explicit Cysteine Rescue (50/50 NetMHCpan BA on Cys)"]

    # Section registry (single source of truth for clickable PDF + Markdown Table of Contents)
    SECTIONS = [
        ("sec1", "1. Introduction"),
        ("sec2", "2. Datasets and Mass Spectrometry Workflows"),
        ("sec3", "3. Functional HLA Loss, Provider QC, and Leakage Audit (Experiment 0)"),
        ("sec4", "4. Score Transformation and Abundance Coupling (Experiment 1)"),
        ("sec5", "5. Transcript Expression and Translation Efficiency Scaling (Experiment 2)"),
        ("sec6", "6. Systematic Sweep of Thirteen Antigen Processing Predictors (Experiment 3)"),
        ("sec7", "7. Nine-Model Peptide-MHC Comparison and Ensembling (Experiment 4)"),
        ("sec8", "8. Cysteine Representation Audit and Targeted Rescue (Experiment 5)"),
        ("sec9", "9. Held-Out Validation on COLO829 Melanoma and HCC1395 Breast Cancer"),
        ("sec10", "10. Mechanistic Antigen Processing Cascades Versus MS-Trained Predictors"),
        ("sec11", "11. Discussion, Synthesis, and Practical Recommendations"),
    ]
    sec_title = dict(SECTIONS)

    # ------------------------------------------------------------------
    # Balanced Modern Technical-Report Styles
    # ------------------------------------------------------------------
    emit_md = _page_map is not None
    page_map = _page_map
    md_lines: list[str] = []
    story: list[Any] = []

    s_kicker = ParagraphStyle("Kicker", fontName="Helvetica-Bold", fontSize=8.0, leading=10.5, textColor=TEAL_ACCENT, spaceAfter=4)
    s_title = ParagraphStyle("TitleTR", fontName="Helvetica-Bold", fontSize=17.0, leading=21.5, textColor=INK, spaceAfter=6)
    s_meta = ParagraphStyle("MetaTR", fontName="Helvetica", fontSize=8.6, leading=12.0, textColor=MUTED, spaceAfter=10)
    s_abs_hdr = ParagraphStyle("AbsHdr", fontName="Helvetica-Bold", fontSize=9.8, leading=12.5, textColor=NAVY_ACCENT, spaceBefore=4, spaceAfter=4, keepWithNext=True)
    s_abs = ParagraphStyle("AbsBody", fontName="Times-Roman", fontSize=9.8, leading=14.2, textColor=BODY_INK, spaceAfter=7.5)
    s_h1 = ParagraphStyle("H1TR", fontName="Helvetica-Bold", fontSize=12.2, leading=15.5, textColor=NAVY_ACCENT, spaceBefore=15, spaceAfter=5, keepWithNext=True)
    s_h2 = ParagraphStyle("H2TR", fontName="Helvetica-Bold", fontSize=10.3, leading=13.5, textColor=INK, spaceBefore=10, spaceAfter=4, keepWithNext=True)
    s_body = ParagraphStyle("BodyTR", fontName="Times-Roman", fontSize=10.0, leading=14.4, textColor=BODY_INK, spaceAfter=6.5)
    s_sum = ParagraphStyle("SumTR", fontName="Times-Roman", fontSize=9.6, leading=13.8, textColor=INK, spaceAfter=0)
    s_figcap = ParagraphStyle("FigCap", fontName="Times-Roman", fontSize=8.8, leading=12.2, textColor=MUTED, spaceBefore=4, spaceAfter=10)
    s_tblcap = ParagraphStyle("TblCap", fontName="Helvetica-Bold", fontSize=8.5, leading=11.5, textColor=INK, spaceBefore=6, spaceAfter=4, keepWithNext=True)
    s_toc_hdr = ParagraphStyle("TocHdr", fontName="Helvetica-Bold", fontSize=9.8, leading=13.0, textColor=NAVY_ACCENT, spaceBefore=4, spaceAfter=5, keepWithNext=True)
    s_toc_link = ParagraphStyle("TocLink", fontName="Helvetica-Bold", fontSize=8.2, leading=11.2, textColor=NAVY_ACCENT)
    s_toc_desc = ParagraphStyle("TocDesc", fontName="Times-Roman", fontSize=8.6, leading=11.5, textColor=BODY_INK)
    s_th = ParagraphStyle("TH", fontName="Helvetica-Bold", fontSize=7.5, leading=9.6, textColor=INK)
    s_td = ParagraphStyle("TD", fontName="Helvetica", fontSize=7.4, leading=9.6, textColor=BODY_INK)
    s_code = ParagraphStyle(
        "CodeTR",
        fontName="Courier",
        fontSize=7.0,
        leading=9.0,
        textColor=INK,
        backColor=CODE_BG,
        borderColor=RULE_FAINT,
        borderWidth=0.5,
        borderPadding=6,
        leftIndent=2,
        rightIndent=2,
    )

    s_toc_pg = ParagraphStyle("TocPg", fontName="Helvetica-Bold", fontSize=8.0, leading=11.2, textColor=MUTED, alignment=2)

    def add_header(kicker: str, title: str, meta: str) -> None:
        if emit_md:
            md_lines.append(f"# {title}\n")
            md_lines.append(f"*{kicker} | {meta}*\n")
        story.append(Paragraph(escape(kicker.upper()), s_kicker))
        story.append(Paragraph(escape(title), s_title))
        story.append(Paragraph(escape(meta), s_meta))
        story.append(HRFlowable(width="100%", thickness=1.0, color=NAVY_ACCENT, spaceBefore=0, spaceAfter=10))

    def add_h1(anchor: str) -> None:
        text = sec_title[anchor]
        if emit_md:
            md_lines.append(f"\n## {text}\n")
        p = Paragraph(f'<a name="{anchor}"/>{escape(text)}', s_h1)
        p._toc_anchor = anchor  # type: ignore[attr-defined]
        p._toc_title = text  # type: ignore[attr-defined]
        story.append(p)

    def add_h2(text: str) -> None:
        if emit_md:
            md_lines.append(f"\n### {text}\n")
        story.append(Paragraph(escape(text), s_h2))

    def add_p(text: str) -> None:
        if emit_md:
            md_lines.append(f"{text}\n")
        story.append(Paragraph(_to_rl_html(text), s_body))

    def add_abstract(paragraphs: list[str]) -> None:
        if emit_md:
            md_lines.append("\n## Summary\n")
        story.append(Paragraph("Summary", s_abs_hdr))
        for para in paragraphs:
            if emit_md:
                md_lines.append(f"{para}\n")
            story.append(Paragraph(_to_rl_html(para), s_abs))
        story.append(HRFlowable(width="100%", thickness=0.5, color=RULE_FAINT, spaceBefore=4, spaceAfter=8))

    def add_takeaway(lead: str, text: str) -> None:
        """Subtle left-ruled takeaway paragraph (clean white ground, zero bulky box)."""
        if emit_md:
            md_lines.append(f"\n> **{lead}.** {text}\n")
        tbl = Table(
            [[Paragraph(f"<b>{escape(lead)}.</b> {_to_rl_html(text)}", s_sum)]],
            colWidths=[TEXT_W_IN * inch],
        )
        tbl.setStyle(TableStyle([
            ("LINEBEFORE", (0, 0), (0, -1), 2.2, TEAL_ACCENT),
            ("LEFTPADDING", (0, 0), (-1, -1), 9.0),
            ("RIGHTPADDING", (0, 0), (-1, -1), 2.0),
            ("TOPPADDING", (0, 0), (-1, -1), 2.0),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 2.0),
        ]))
        story.append(Spacer(1, 0.03 * inch))
        story.append(tbl)
        story.append(Spacer(1, 0.10 * inch))

    def add_toc(entries: list[tuple[str, str, str]]) -> None:
        """Clickable Table of Contents & Roadmap (internal PDF links + page numbers + Markdown links)."""
        if emit_md:
            md_lines.append("\n## Contents and Roadmap\n")
            for anchor, question, finding in entries:
                title = sec_title[anchor]
                md_lines.append(f"- **[{title}](#{_md_slug(title)})** — {question} *{finding}*")
            md_lines.append("")

        story.append(Paragraph("Contents and Roadmap", s_toc_hdr))
        toc_rows = []
        for anchor, question, finding in entries:
            title = sec_title[anchor]
            pg = f"p. {page_map[anchor]}" if (page_map and anchor in page_map) else "p. 00"
            link_html = f'<a href="#{anchor}" color="#1e3a8a">{escape(title)}</a>'
            pg_html = f'<a href="#{anchor}" color="#475569">{escape(pg)}</a>'
            desc_html = f"{_to_rl_html(question)} <i>{_to_rl_html(finding)}</i>"
            toc_rows.append([Paragraph(link_html, s_toc_link), Paragraph(desc_html, s_toc_desc), Paragraph(pg_html, s_toc_pg)])
        t = Table(toc_rows, colWidths=_scale_widths([2.40, 4.18, 0.42]))
        t.setStyle(TableStyle([
            ("LINEABOVE", (0, 0), (-1, 0), 0.9, RULE_DARK),
            ("LINEBELOW", (0, -1), (-1, -1), 0.9, RULE_DARK),
            ("LINEBELOW", (0, 0), (-1, -2), 0.25, RULE_FAINT),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 3.0),
            ("RIGHTPADDING", (0, 0), (-1, -1), 3.0),
            ("TOPPADDING", (0, 0), (-1, -1), 3.8),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 3.8),
        ]))
        story.append(t)
        story.append(Spacer(1, 0.14 * inch))

    def add_table(
        caption: str,
        headers: list[str],
        rows: list[list[str]],
        col_widths_rel: list[float],
        highlight_rows: set[int] | None = None,
        compact: bool = False,
    ) -> None:
        if emit_md:
            md_lines.append(f"\n**{caption}**\n")
            md_lines.append("| " + " | ".join(_md_esc(h) for h in headers) + " |")
            md_lines.append("| " + " | ".join("---" for _ in headers) + " |")
            for r in rows:
                md_lines.append("| " + " | ".join(_md_esc(c) for c in r) + " |")
            md_lines.append("")

        tbl_data = [[Paragraph(escape(h), s_th) for h in headers]]
        for r in rows:
            tbl_data.append([Paragraph(escape(str(c)), s_td) for c in r])
        t = Table(tbl_data, colWidths=_scale_widths(col_widths_rel), repeatRows=1)
        vpad = 2.4 if compact else 3.5
        style_cmds: list[Any] = [
            ("BACKGROUND", (0, 0), (-1, 0), HEADER_BG),
            ("LINEABOVE", (0, 0), (-1, 0), 1.0, RULE_DARK),
            ("LINEBELOW", (0, 0), (-1, 0), 0.65, RULE_MID),
            ("LINEBELOW", (0, -1), (-1, -1), 1.0, RULE_DARK),
            ("LINEBELOW", (0, 1), (-1, -2), 0.25, RULE_FAINT),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 3.0),
            ("RIGHTPADDING", (0, 0), (-1, -1), 3.0),
            ("TOPPADDING", (0, 0), (-1, -1), vpad),
            ("BOTTOMPADDING", (0, 0), (-1, -1), vpad),
        ]
        if highlight_rows:
            for ridx in highlight_rows:
                style_cmds.append(("BACKGROUND", (0, ridx + 1), (-1, ridx + 1), LOH_TINT))
        t.setStyle(TableStyle(style_cmds))
        story.append(Paragraph(escape(caption), s_tblcap))
        story.append(t)
        story.append(Spacer(1, 0.13 * inch))

    def add_fig(filename: str, fig_label: str, caption: str, max_h_in: float = 6.7) -> None:
        fpath = FIG_DIR / filename
        if emit_md:
            md_lines.append(f"\n![{fig_label} | {caption}](figures/{filename})\n")
            md_lines.append(f"**{fig_label} |** {caption}\n")
        if fpath.exists():
            img = Image(str(fpath))
            max_w = TEXT_W_IN * inch
            max_h = max_h_in * inch
            ratio = min(max_w / max(img.imageWidth, 1), max_h / max(img.imageHeight, 1))
            img.drawWidth = img.imageWidth * ratio
            img.drawHeight = img.imageHeight * ratio
            story.append(KeepTogether([
                Spacer(1, 0.05 * inch),
                img,
                Paragraph(f"<b>{escape(fig_label)} |</b> {_to_rl_html(caption)}", s_figcap),
            ]))

    def add_code(block: str) -> None:
        if emit_md:
            md_lines.append(f"\n```python\n{block.strip()}\n```\n")
        story.append(Preformatted(block.strip(), s_code))
        story.append(Spacer(1, 0.10 * inch))

    # ==================================================================
    # HEADER & SUMMARY ("Tell us what you're going to tell us")
    # ==================================================================
    add_header(
        "Living Technical Report",
        "Full-Proteome MHC Class I Epitope Prioritization Across Six Cancer Cell Lines and Three Mass Spectrometry Workflows",
        f"Synchronized with {PACKAGE_VERSION} | Updated {REPORT_DATE} | 11.1 million candidate peptide-cell-line evaluations from the human Ensembl Release 115 proteome across six tumor cell lines",
    )

    add_abstract([
        f"Ranking MHC Class I epitopes across an expressed human proteome or a patient's somatic neoantigen repertoire requires combining peptide-MHC presentation predictors, transcript abundance, and antigen processing signals. Yet established ranking formulas calibrated around in-vitro binding affinity fail unexpectedly when paired with modern deep eluted-ligand models, silenced tumor HLA alleles, and mass spectrometry chemistry biases. Here we evaluate nine peptide-MHC predictors (including MHCflurry 2.5.45, NetMHCpan 4.2c, MHCPrime, BigMHC EL, CapHLA EL, and HLApollo) and thirteen antigen processing models across {tot_rows:,} candidate peptide-cell-line evaluations drawn from the human Ensembl Release 115 proteome across six tumor cell lines, spanning three independent Data-Independent Acquisition (DIA) mass spectrometry workflows ({nut_msb_hits:,} MS Bioworks Orbitrap Astral ligands, {nut_bgs_hits:,} Biognosys 2023 ligands, and {val_noncta_hits:,} Biognosys 2026 ligands), {nut_cta_hits + val_cta_hits:,} cancer-testis antigen (CTA) ligands, 40 targeted Parallel Reaction Monitoring (PRM) absolute copy-number measurements, and 1,362 expressed somatic mutations.",
        f"Locking every design choice solely on four unpublished NUT carcinoma discovery cell lines and testing directly without retuning on held-out COLO829 melanoma and HCC1395 breast cancer immunopeptidomes establishes four main results. First, auditing per-allele strong-binder recovery before model selection detects four functionally lost HLA alleles (including the COLO829 HLA-B*08:01/HLA-C*07:06 haplotype missed by genomic callers); masking them raises COLO829 accuracy from {r_os_germ['full_colo829_auprc']:.3f} to {r_os['full_colo829_auprc']:.3f} AUPRC and precision among the top 500 ranked peptides (P@500) from {r_os_germ['full_colo829_p500']:.1f}% to {r_os['full_colo829_p500']:.1f}% at unchanged prevalence. Second, transforming neural percentile ranks via 1/(%Rank + 0.01) with an HLA-C weight of 0.50 and concave logarithmic peptide abundance (log2(1 + Peptide TPM) weighted by SimpleTE v3, a lightweight CPU translation efficiency model in orfdata) quadruples standalone accuracy over raw probability products. Third, multiplying structurally complementary architectures yields large reproducible gains: a fully open-source three-model ensemble combining MHCflurry 2.5.45 Flanked (43%), MHCPrime (43%), and calibrated BigMHC EL (14%) with Pepsickle reaches {r_greedy['full_2line_auprc']:.3f} held-out whole-proteome AUPRC (P@500 = {r_greedy['full_p500']:.1f}%), {r_greedy['cta_auprc']:.3f} on CTAs, and {r_greedy['somatic_auprc']:.3f} on somatic mutations (7/9/9 top-5/10/20 recall), outperforming non-commercial HLApollo on somatic neoantigens. Fourth, removing global binding-affinity dilution and applying a targeted 50/50 NetMHCpan 4.2c BA rescue strictly to Cysteine-containing peptides triples Cysteine representation ({r_os['cys_top5pct']:.2f}x to {r_cys50['cys_top5pct']:.2f}x) while keeping whole-proteome precision essentially flat.",
    ])

    # ==================================================================
    # 1. INTRODUCTION & CLICKABLE TABLE OF CONTENTS / ROADMAP
    # ==================================================================
    add_h1("sec1")
    add_p(
        "Identifying genuine MHC Class I ligands among tens of millions of candidate 8- to 12-mer peptides is the central prioritization problem in cancer vaccine design and tumor-specific antigen discovery. Widely used neoantigen ranking pipelines, including our lab's original Vaxrank formula (logistic in-vitro binding affinity multiplied by square-root TPM), LENS, pVACtools, and MuPeXI, were built around in-vitro IC50 binding affinity predictions. Over the past five years, deep eluted-ligand presentation models trained on large-scale immunopeptidomics data (MHCflurry 2.5.45, NetMHCpan 4.2c EL, MHCPrime, BigMHC EL, CapHLA EL, and HLApollo) have substantially outperformed binding affinity alone."
    )
    add_p(
        "Simply dropping modern eluted-ligand scores into older ranking formulas, however, often performs worse than expected. Saturated presentation probabilities near 1.0 allow abundant mediocre binders to outrank true top-0.01% ligands; post-transcriptional or subclonal HLA allele silencing turns valid germline alleles into false-positive generators; and mass spectrometry chemistry systematically depletes Cysteine-containing peptides, imprinting a blind spot onto every eluted-ligand model trained on MS data."
    )
    add_p(
        "This report works through those failure modes one by one, locking every parameter on four unpublished NUT carcinoma discovery lines before evaluating once on held-out melanoma and breast cancer cohorts. Use the linked roadmap below to jump directly to any experiment or to the final production recipes."
    )

    add_toc([
        ("sec2", "How are the six cell lines, three DIA workflows, and discovery/validation splits constructed?", "Ensembl Release 115 candidate binder pools (11.1M peptide-cell-line pairs); strict Discovery vs. Held-Out split."),
        ("sec3", "Are any germline HLA alleles silenced, do MS vendors pre-filter binders, and do models memorize public data?", "4 functionally lost alleles detected; 3.4x prevalence gap explains raw AUPRC reversal; zero memorization leakage."),
        ("sec4", "How should neural pMHC scores be transformed, combined across models, and coupled with RNA?", "1/(%Rank + 0.01), HLA-C weight 0.50, geometric mean, and concave log2(1 + Abundance)."),
        ("sec5", "How much does matched RNA help, and does CPU SimpleTE v3 match neural RiboNN?", "Matched RNA adds 2x–4x AUPRC; zero-GPU orfdata SimpleTE v3 matches RiboNN to three decimals."),
        ("sec6", "Which of 13 antigen processing models add orthogonal signal beyond pMHC presentation?", "MHCflurry Processing rescues flank-blind models; Pepsickle N+C (beta = 0.15) aids flanked ensembles."),
        ("sec7", "Which peptide-MHC architectures complement each other best under Discovery-only selection?", "MHCflurry + MHCPrime (50/50), +14% BigMHC EL (open-source peak), or +HLApollo (equal 33/33/33)."),
        ("sec8", "Does a 10% global affinity blend protect Cysteine epitopes, or is targeted rescue needed?", "Global 10% blend hurts accuracy without helping Cysteine; targeted 50/50 NetMHCpan 4.2c BA restores Cysteine."),
        ("sec9", "Do all Discovery-locked rules hold without retuning on COLO829 melanoma and HCC1395 breast cancer?", f"Yes: MHCflurry/MHCPrime/BigMHC EL hits {r_greedy['full_2line_auprc']:.3f} full and {r_greedy['somatic_auprc']:.3f} somatic; active-allele masking adds +0.064."),
        ("sec10", "Can a stepwise biochemical processing cascade match end-to-end MS models given identical features?", "Flanked-processing cascade matches MHCflurry on validation with unbiased Cysteine; deep EL leads 2x on NUT."),
        ("sec11", "What are the complete takeaways, Topiary ranking recipes, and automated QC commands?", "End-to-end synthesis table, five Topiary scoring formulas, and tsamerge proteome-report CLI."),
    ])

    # ==================================================================
    # 2. DATASETS AND MASS SPECTROMETRY WORKFLOWS
    # ==================================================================
    add_h1("sec2")
    add_p(
        "All six cancer cell lines were enumerated from human Ensembl Release 115 protein-coding transcripts (245,535 transcripts encoding 160,811 unique protein sequences), retaining exact 15-amino-acid N- and C-terminal flanking sequences for every peptide occurrence. To evaluate all nine peptide-MHC models and thirteen antigen processing predictors across whole proteomes without label bias, each cell line's candidate binder pool includes every 8- to 12-mer within the top 2% of either MHCflurry 2.5.45 or NetMHCpan 4.2c EL for that cell line's germline HLA alleles, plus all MS-detected peptides (~1.85 million candidates per cell line; 11,107,011 peptide-cell-line evaluations in total). Every peptide is annotated with an explicit indicator for all 487 cancer-testis antigens in oncoref (our curated tumor antigen catalog) plus NUTM1."
    )
    add_p(
        "To prevent overfitting and post-hoc tuning, we separate our cohorts cleanly into Discovery and Validation sets (Table 1). Discovery consists of four unpublished NUT carcinoma cell lines (TC-797, 10-15, 14169, and PER403) profiled by MS Bioworks Orbitrap Astral DIA (July 2026), Biognosys DIA (October 2023; three lines), and targeted PRM heavy-isotope standards measuring absolute copies per cell across 40 peptide-cell pairs. Validation consists of held-out COLO829 melanoma and HCC1395 breast cancer cell lines profiled by Biognosys timsUltra-AIP diaPASEF (December 2026) across whole proteomes, 487 CTAs, and 1,362 expressed somatic mutations from the FDA SEQC2 reference callset (10 MS-confirmed mutant ligands). Table 2 records the exact minor and patch versions of every predictor evaluated (including DTU NetMHCpan 4.2c and NetMHCstabpan 1.0a; Class II NetMHCIIpan 4.3 is outside this Class I study) so future minor updates can be benchmarked cleanly against this exact baseline."
    )

    t1_rows = [
        ["TC-797, 10-15, 14169, PER403 | MS Bioworks | Proteome", "Discovery", "Orbitrap Astral DIA (July 2026, MSB-12946; TCEP/IAA alkylated)", f"{nut_msb_hits:,} proteome ligands (0.293%)"],
        ["TC-797, 10-15, 14169 | Biognosys | Proteome", "Discovery", "Biognosys DIA (Oct 2023, Study 4056; excludes PER403)", f"{nut_bgs_hits:,} proteome ligands (see Sec. 3.2)"],
        ["TC-797, 10-15, 14169, PER403 | MS Bioworks | CTAs", "Discovery", "Orbitrap Astral DIA (487 oncoref CTAs plus NUTM1)", f"{nut_cta_hits:,} CTA and NUTM1 ligands"],
        ["TC-797, 10-15, 14169, PER403 | MS Bioworks | PRM", "Discovery", "Heavy-isotope synthetic standards (10 peptides x 4 lines)", "40 copy-number/cell measurements"],
        ["COLO829, HCC1395 | Biognosys | Proteome", "Validation", "Bruker timsUltra-AIP diaPASEF, Spectronaut 21.3 (Dec 2026)", f"{val_noncta_hits:,} proteome ligands (0.996%)"],
        ["COLO829, HCC1395 | Biognosys | CTAs", "Validation", "Bruker timsUltra-AIP diaPASEF (487 oncoref CTAs)", f"{val_cta_hits:,} CTA ligands"],
        ["COLO829, HCC1395 | Biognosys | Mutant", "Validation", "SEQC2 expressed somatic variants (SNVs, indels, frameshifts)", "1,362 mutations (10 MS-confirmed)"],
    ]
    add_table(
        "Table 1. Mass Spectrometry Cohorts, Instrumentation, and Exact Ligand Counts Across Discovery and Validation",
        ["Cell Lines | Mass Spec Provider | Scope", "Role", "Instrument and Protocol", "Observed Ligands"],
        t1_rows,
        [2.26, 0.78, 2.38, 1.58],
    )

    t_ver_rows = [
        ["NetMHCpan 4.2c (EL & BA)", "DTU 4.2c (netmhc-bundle v1.2.1)", "Class I eluted-ligand & affinity baseline (NetMHCIIpan 4.3 not evaluated in this Class I study)"],
        ["MHCflurry 2.5.45", "OpenVax 2.5.45 (flanked & no-flank)", "Class I presentation (15-aa flanks), binding affinity, and antigen processing"],
        ["MHCPrime", "Conformer-Transformer Class I", "Flank-blind human HLA Class I eluted-ligand presentation & native %Rank"],
        ["BigMHC EL & CapHLA EL", "Calibrated via mhctools >= 4.52.13", "Class I eluted-ligand models with 10k GRCh38 Ensembl 115 reference %Rank"],
        ["HLApollo", "Genentech Class I (10-aa flanks)", "Non-commercial full-MHC Transformer with 10-aa N/C flanking context"],
        ["Pepsickle 0.1.3 & NetCleave", "Human proteasome cleavage models", "C-terminal, N+C-terminal, and internal cleavage probabilities"],
        ["NetMHCstabpan 1.0a", "DTU 1.0a (Darwin) / 1.0b (Linux)", "Class I peptide-MHC complex half-life stability (Section 10 exploratory audit)"],
        ["orfdata SimpleTE v3 & RiboNN", "orfdata 0.85.1+ / RiboNN", "CPU translation efficiency regression (human & pan-mammalian joint) vs. neural TE"],
    ]
    add_table(
        "Table 2. Exact Predictor Minor/Patch Versions Tracked in This Benchmark",
        ["Predictor / Package", "Exact Version", "Scope and Calibration Notes"],
        t_ver_rows,
        [1.82, 1.72, 3.46],
    )

    # ==================================================================
    # 3. EXPERIMENT 0: FUNCTIONAL HLA LOSS, PROVIDER QC & LEAKAGE AUDIT
    # ==================================================================
    add_h1("sec3")
    add_p(
        "Before comparing any scoring rules, we answered three data-quality questions: whether every germline HLA allele is actually expressed on the cell surface in each tumor line, why Biognosys raw AUPRC appeared much higher than MS Bioworks, and whether modern neural predictors owe their accuracy to memorizing public immunopeptidomics datasets."
    )

    add_h2("3.1 Detecting functionally lost HLA alleles before predictor selection")
    add_p(
        "Tumors frequently lose surface expression of individual HLA Class I alleles via chromosome 6p21 loss of heterozygosity (LOH) or post-transcriptional silencing. Scoring candidate peptides against an absent allele fills top ranks with guaranteed false positives. Across all 33 (cell line, allele) pairs, we measured MS recovery among strongly expressed top-0.1% predicted binders (NetMHCpan 4.2c EL <= 0.10% and Peptide TPM >= 10). To distinguish genuine allele loss from naturally lower-expressing HLA-C alleles such as miR-148a-regulated HLA-C*07, we applied one uniform rule across all six cell lines: an allele is flagged as functionally lost if its top-0.1% recovery falls below 8% of the cell line's strongest HLA-A/B allele and at or below 32% of its sister allele at the same locus."
    )
    add_p(
        "Exactly four alleles triggered this rule (Table 3, Figure 1): COLO829 HLA-B*08:01 (1.17% vs. 22.32% for sister HLA-B*40:02) and HLA-C*07:06 (1.20% vs. 12.94% for HLA-C*03:04), PER403 HLA-B*08:01 (0.21% vs. 7.36% for HLA-A*02:01), and 10-15 HLA-B*27:02 (0.39% vs. 9.77% for HLA-A*02:01, and 3.5-fold lower than both HLA-C alleles). Crucially, HCC1395 expresses the exact same HLA-B*08:01 allele at 13.43% recovery (40.7% of all HCC1395 ligands), ruling out predictor error or W6/32 antibody bias. Standard genomic LOHHLA calling on COLO829 returned INSUFFICIENT_DATA for HLA-B*08:01 (p = 0.91) and p = 0.58 for HLA-C*07, showing that comparing predicted strong binders against observed MS hits uncovers functional HLA loss missed by sequencing callers."
    )
    add_p(
        "From Section 4 onward, these four functionally lost alleles are masked to non-binder values across all predictors while keeping 100% of candidate rows intact so positive prevalence is never inflated. On COLO829 somatic mutations, predictions are re-aggregated strictly over the three active alleles (HLA-A*01:01, HLA-B*40:02, and HLA-C*03:04); all five MS-confirmed COLO829 neoantigens bind HLA-B*40:02 or HLA-A*01:01."
    )

    al_tbl = []
    al_hi = set()
    for idx, r in enumerate(e0["allele_loh_audit"]):
        if r["flagged_loh"]:
            al_hi.add(idx)
        al_tbl.append([
            r["cell"], r["allele"], f"{r['rec01_pct']:.2f}%",
            f"{r['vs_best_ab']:.2f}x", f"{r['vs_same_locus']:.2f}x",
            f"{r['total_hits']:,} ({r['hit_share_pct']:.1f}%)",
            f"P2: {r['motif_p2']} | P9: {r['motif_p9']}",
            "Lost" if r["flagged_loh"] else "Active",
        ])
    add_table(
        "Table 3. Per-Allele Top-0.1% Strong-Binder Recovery (TPM >= 10) and Functional HLA Loss Audit Across All Six Cell Lines",
        ["Cell Line", "Allele", "Top-0.1% Recovery", "vs. Best A/B", "vs. Locus", "MS Hits (%)", "Observed 9-mer Anchor Motif", "Status"],
        al_tbl,
        [0.64, 0.84, 0.78, 0.66, 0.58, 0.94, 2.04, 0.52],
        highlight_rows=al_hi,
        compact=True,
    )
    add_fig(
        "fig01_allele_loh_audit.png",
        "Figure 1",
        "Per-allele top-0.1% strong-binder recovery (TPM >= 10) normalized to each cell line's strongest HLA-A/B allele. Four of 33 (cell line, allele) pairs trigger the functional loss rule (<8% best HLA-A/B and <=32% same-locus sister allele).",
        max_h_in=7.6,
    )

    add_h2("3.2 Mass spectrometry provider comparison: prevalence illusion and 2023 tryptic carryover")
    add_p(
        "In raw AUPRC tables, weak binding-affinity baselines appear 3- to 4-fold higher on Biognosys COLO829/HCC1395 than on MS Bioworks NUT carcinoma, raising the question of whether Biognosys applies an HLA-binding pre-filter during spectral searching. Both Biognosys's protocol (Bruker timsUltra-AIP diaPASEF with Spectronaut 21.3 directDIA, non-specific 7–14 amino acid search at 1% FDR) and the observed binder tails rule out any NetMHCpan pre-filter: non-binders (>5% NetMHCpan 4.2c EL) extend smoothly out to a 99th-percentile rank of 29.6% in COLO829 and 64.0% in HCC1395."
    )
    add_p(
        f"In reality, MS Bioworks Orbitrap Astral shows cleaner discrimination than Biognosys (AUROC {nut_msb_auc_lo:.3f}–{nut_msb_auc_hi:.3f} vs. {val_auc_lo:.3f}–{val_auc_hi:.3f}; Table 4). The raw AUPRC reversal is a 3.4-fold positive base-rate (prevalence) illusion: COLO829 ({cro_colo['prevalence_pct']:.2f}% prevalence) and HCC1395 ({cro_hcc['prevalence_pct']:.2f}%) yield over three times as many identifications per proteome as NUT MS Bioworks ({nut_msb_prev_lo:.2f}%–{nut_msb_prev_hi:.2f}%, mean {nut_msb_prev_mean:.2f}%). Reweighting every cell line analytically to a matched 0.25% reference prevalence restores the true signal-to-noise ordering, placing NUT MS Bioworks Astral (@0.25% AUPRC {nut_msb_ap25_lo:.3f}–{nut_msb_ap25_hi:.3f}) well above COLO829 ({cro_colo['loh_auprc_025']:.3f} active alleles, {cro_colo['germline_auprc_025']:.3f} germline) and HCC1395 ({cro_hcc['loh_auprc_025']:.3f}; Figure 2A)."
    )
    add_p(
        "Inspecting >5% EL non-binders also uncovered an important background artifact in the older Biognosys 2023 NUT study (Study 4056): 57.0% to 73.4% of its non-binder hits are full-tryptic peptides (Lys or Arg both immediately before the N-terminus and at the C-terminus) originating largely from serum and housekeeping carryover proteins (APOB, C3, ALB, C4B, H4C11, ACTB, and VIM). Both MS Bioworks 2026 on the same cell lines (1.4%–5.2%) and Biognosys 2026 on COLO829/HCC1395 (6.2%–12.2%) are clean of tryptic carryover (Figure 2B)."
    )

    cro_tbl = []
    for r in cro_rows:
        short_cro = "MS Bioworks (2026)" if "Bioworks" in r["cro"] else ("Biognosys (2023)" if "2023" in r["cro"] else "Biognosys (2026)")
        cro_tbl.append([
            f"{r['cell']} | {short_cro}",
            f"{r['n_noncta_hits']:,} ({r['prevalence_pct']:.2f}%)",
            f"{r['pct_nonbinders_gt5']:.1f}%",
            f"{r['nb_full_tryptic_pct']:.1f}%",
            f"{r['germline_auprc']:.3f} -> {r['loh_auprc']:.3f}",
            f"{r['loh_auprc_025']:.3f}",
            f"{r['loh_auroc']:.3f}",
            f"{r['germline_p500']:.1f}% -> {r['loh_p500']:.1f}%",
        ])
    add_table(
        "Table 4. Cross-Provider Quality Control: Prevalence Base-Rate Illusion, Full-Tryptic Carryover, and Active-Allele Impact",
        ["Cell Line | Provider", "Hits (Prevalence)", ">5% EL", "Full Tryptic", "Raw AUPRC (Germline -> Active)", "@0.25%", "AUROC", "P@500 (Germline -> Active)"],
        cro_tbl,
        [1.42, 0.96, 0.50, 0.60, 1.24, 0.56, 0.52, 1.20],
    )
    add_fig(
        "fig02a_cro_raw_vs_prevalence_matched.png",
        "Figure 2A",
        "Raw versus prevalence-matched (@0.25%) whole-proteome AUPRC across all six cell lines and both MS providers, with red diamonds showing all germline alleles. Matching prevalence confirms MS Bioworks Astral's higher cleanliness, while excluding lost alleles lifts COLO829 by +0.067 AUPRC and +20.2% P@500.",
    )
    add_fig(
        "fig02b_tryptic_carryover_qc.png",
        "Figure 2B",
        "Non-binder fraction (>5% NetMHCpan 4.2c EL) and full-tryptic fraction among non-binders across all three workflows, isolating the 57%–73% tryptic carryover in Biognosys 2023 Study 4056.",
    )

    add_h2("3.3 Training-leakage check and mass spectrometry chemistry bias")
    add_p(
        f"To confirm that modern eluted-ligand predictors are not simply memorizing public cancer immunopeptidomes, we evaluated pure sequence AUROC strictly within identical (gene, peptide length) strata with zero RNA across all 11.1 million candidate evaluations (Figure 3). Every modern eluted-ligand model scored higher on our completely unpublished MS Bioworks NUT carcinoma cohort (HLApollo {lk_ap['nut_astral_seq_auroc']:.4f}, MHCPrime {lk_mp['nut_astral_seq_auroc']:.4f}, MHCflurry 2.5.45 Flanked {lk_mf['nut_astral_seq_auroc']:.4f}) than on COLO829/HCC1395 ({lk_ap['val_bgs_seq_auroc']:.4f}, {lk_mp['val_bgs_seq_auroc']:.4f}, and {lk_mf['val_bgs_seq_auroc']:.4f}), compared with {lk_nmp_ba['nut_astral_seq_auroc']:.4f} for NetMHCpan 4.2c BA and {lk_nmp_el['nut_astral_seq_auroc']:.4f} for NetMHCpan 4.2c EL. Conditioned on strong in-vitro binders (NetMHCpan 4.2c BA <= 0.50%, TPM >= 1), MS detection depleted Cysteine ({cys_lo:.2f}x–{cys_hi:.2f}x), highly hydrophilic peptides (grand average of hydropathy, GRAVY < -1.5; {gr_lo:.2f}x–{gr_hi:.2f}x), and Methionine ({met_lo:.2f}x–{met_hi:.2f}x; Table 5), while Isoleucine/Leucine proteome collisions affected at most 0.5% of identifications."
    )

    chem_tbl = [
        [r["cohort"], f"{r['cys_rel_rate']:.2f}x", f"{r['met_rel_rate']:.2f}x", f"{r['gravy_lt_m15_rel_rate']:.2f}x", f"{r['p1_rk_rel_rate']:.2f}x", f"{r['il_ambiguous_hits_pct']:.1f}%"]
        for r in cb
    ]
    add_table(
        "Table 5. Mass Spectrometry Physicochemical Detection Bias (Conditioned on NetMHCpan 4.2c BA <= 0.50%, TPM >= 1) and I/L Ambiguity",
        ["Cohort", "Cysteine", "Methionine", "GRAVY < -1.5", "P1 in {Arg, Lys}", "I/L Ambiguous Hits"],
        chem_tbl,
        [2.54, 0.80, 0.88, 0.94, 0.94, 0.90],
    )
    add_fig(
        "fig03_leakage_audit_within_stratum.png",
        "Figure 3",
        "Within-(gene, peptide length) pure sequence AUROC (zero RNA, active alleles) across all 11.1 million candidate evaluations. Deep eluted-ligand models perform strongest on completely unpublished MS Bioworks NUT carcinoma.",
    )
    add_takeaway(
        "Experiment 0 takeaway",
        "Four functionally lost HLA alleles are detected and masked across Sections 4–10 while preserving full candidate counts. Biognosys uses no NetMHCpan pre-filter (raw AUPRC differences stem from a 3.4-fold prevalence gap, and 2023 tryptic carryover was fixed by 2026), deep eluted-ligand models show zero memorization leakage, and Cysteine depletion is universal across MS workflows.",
    )

    # ==================================================================
    # 4. EXPERIMENT 1: SCORE TRANSFORMATION & ABUNDANCE COUPLING
    # ==================================================================
    add_h1("sec4")
    add_p(
        "With the four lost alleles masked, we ran Discovery optimization exclusively on the four NUT carcinoma cell lines, tracking mean Discovery AUPRC (the unweighted average AUPRC across NUT MS Bioworks whole proteome, NUT Biognosys whole proteome, and NUT MS Bioworks CTAs) alongside Spearman rank correlation against targeted PRM copy numbers per cell (PRM rho). First, we asked how peptide-MHC outputs should be transformed, combined across models, and multiplied by transcript abundance."
    )
    add_p(
        "Score transformation dominated early performance (Table 6, Figure 4). Placing raw MHCflurry 2.5.45 probabilities into the Vaxrank formula (raw probability multiplied by square-root TPM) squeezed strong binders into [0.95, 0.999] and caused NUT MS Bioworks AUPRC to drop below in-vitro NetMHCpan 4.2c BA (0.0187 vs. 0.0219). Converting those exact same predictions to inverse percentile rank, 1/(%Rank + 0.01), with an HLA-C weight of 0.50 and concave log2(1 + Abundance) raised standalone MHCflurry Flanked more than eightfold on NUT MS Bioworks (0.1572, mean Discovery AUPRC 0.2209). Across models, multiplicative geometric mean of inverse percentile ranks beat linear probability summation, arithmetic mean, and harmonic mean because it suppresses single-model false positives. Coupling presentation with concave log2(1 + Abundance) beat linear (1 + Abundance), square-root scaling, and Hill saturation across both mean Discovery AUPRC and PRM correlation (rho = +0.488)."
    )

    e1_rows = []
    for lbl, key in [
        ("Vaxrank: NetMHCpan 4.2c BA logistic(350,150) x sqrt(TPM)", "T0 | OpenVax v1: NetMHCpan BA logistic(350,150) x sqrt(TPM)"),
        ("MHCflurry 2.5.45 raw probability x sqrt(TPM)", "T0 | OpenVax v1 + MHCflurry Pres (Naive Prob x sqrt TPM)"),
        ("NetMHCpan 4.2c BA: 1/(%Rank+0.01) x HLA-C 0.50 x log2", "T0 | NetMHCpan BA inv_rank x HLA-C 0.50 x log2(1+Abund)"),
        ("NetMHCpan 4.2c EL: 1/(%Rank+0.01) x HLA-C 0.50 x log2", "T0 | NetMHCpan EL inv_rank x HLA-C 0.50 x log2(1+Abund)"),
        ("MHCflurry 2.5.45 Flanked: 1/(%Rank+0.01) x HLA-C 0.50 x log2", "T0 | MHCflurry Flanked inv_rank x HLA-C 0.50 x log2(1+Abund)"),
        ("50/50 Linear sum of raw probabilities x log2(1+Abund.)", "P2_MF+MP | Linear sum raw probs x log2(1+A)"),
        ("50/50 Arithmetic mean of 1/%Rank x log2(1+Abund.)", "P2_MF+MP | Arithmetic mean inv_rank (linear sum)"),
        ("50/50 Harmonic mean of 1/%Rank x log2(1+Abund.)", "P2_MF+MP | Harmonic mean inv_rank (1/mean %Rank)"),
        ("50/50 Geometric mean of 1/%Rank x Linear (1+Abund.)", "P3_CPL | Core * Linear (1+A)"),
        ("50/50 Geometric mean of 1/%Rank x sqrt(Abund.)", "P3_CPL | Core * sqrt(A) [Vaxrank]"),
        ("50/50 Geometric mean of 1/%Rank x Hill A/(A+10)", "P3_CPL | Core * Hill A/(A+10)"),
        ("50/50 Geometric mean of 1/%Rank x log2(1+Abund.) [Selected]", "P2_MF+MP | Geomean inv_rank (multiplicative)"),
        ("Three-model geometric mean of 1/%Rank x log2(1+Abund.)", "P2_3MOD | Geomean inv_rank (multiplicative)"),
    ]:
        r = e1[key]
        e1_rows.append([
            lbl,
            f"{r['nut_astral_auprc']:.4f}",
            f"{r['nut_astral_auprc_025']:.4f}",
            f"{r['nut_bgs_auprc']:.4f}",
            f"{r['nut_cta_auprc']:.4f}",
            f"{r['discovery_composite']:.4f}",
            f"{r['prm_rho']:+.3f}",
        ])
    add_table(
        "Table 6. Experiment 1 (Discovery Only): Score Transformation, Combination Algebra, and Abundance Coupling",
        ["Scoring Rule", "NUT MS Bioworks", "@0.25%", "NUT Biognosys", "NUT CTAs", "Mean Discovery", "PRM rho"],
        e1_rows,
        [2.72, 0.80, 0.62, 0.78, 0.66, 0.84, 0.58],
    )
    add_fig(
        "fig04_transforms_combiners_coupling.png",
        "Figure 4",
        "Discovery progression from legacy Vaxrank baselines through inverse percentile rank, multiplicative geometric mean, and concave log2(1 + Abundance) coupling.",
    )
    add_takeaway(
        "Experiment 1 takeaway",
        f"We lock inverse percentile rank 1/(%Rank + 0.01), HLA-C weight 0.50, multiplicative geometric mean across predictors, and concave log2(1 + Abundance) coupling (mean Discovery AUPRC {e1['P2_MF+MP | Geomean inv_rank (multiplicative)']['discovery_composite']:.4f} vs. {e1['T0 | OpenVax v1: NetMHCpan BA logistic(350,150) x sqrt(TPM)']['discovery_composite']:.4f} for Vaxrank).",
    )

    # ==================================================================
    # 5. EXPERIMENT 2: EXPRESSION & TRANSLATION EFFICIENCY
    # ==================================================================
    add_h1("sec5")
    add_p(
        "Next, we fixed seven peptide-MHC anchors (from zero MHC and in-vitro binding affinity through standalone eluted-ligand models and the 50/50 ensemble) and evaluated twelve abundance representations (Table 7, Figures 5 and 6). We tested how much matched RNA adds, whether summing expression across all coding transcripts that encode a peptide (Peptide TPM) improves upon bulk gene TPM, and whether SimpleTE v3 (a lightweight CPU translation efficiency regression model in our orfdata package, available in both human and joint human+mouse versions) matches the neural RiboNN model."
    )
    add_p(
        "Matched tumor RNA delivered a 2- to 4-fold AUPRC jump on every predictor. Notably, linear (1 + TPM) scaling slightly raised AUROC while cutting AUPRC roughly in half (0.094 vs. 0.221 on the 50/50 ensemble), demonstrating why AUROC alone is unreliable on imbalanced whole proteomes. Across every anchor, zero-GPU orfdata SimpleTE v3 matched GPU-trained RiboNN to three decimal places, adding +0.001 to +0.003 with matched RNA and +0.008 to +0.016 when RNA-seq is unavailable."
    )

    ab_labels = e2["abund_labels"]
    akeys = ["zero_mhc", "nmp42_ba", "nmp42_el", "mf_ba", "mf_noflank", "mf_flank", "os_ens"]
    t7_rows = []
    for idx, ab_lbl in enumerate(ab_labels):
        row = [ab_lbl]
        for ak in akeys:
            rec = e2["anchors"][ak]["rows"][idx]
            row.append("-" if rec["nut_astral_auprc"] is None else f"{rec['nut_astral_auprc']:.3f} / {rec['nut_astral_auroc']:.3f}")
        t7_rows.append(row)
    add_table(
        "Table 7. Experiment 2 (Discovery Only): Seven-Anchor by Twelve-Abundance Matrix (NUT MS Bioworks AUPRC / AUROC)",
        ["Abundance Representation", "Zero MHC", "NetMHCpan 4.2c BA", "NetMHCpan 4.2c EL", "MHCflurry BA", "MHCflurry No-Flank", "MHCflurry Flanked", "50/50 Ensemble"],
        t7_rows,
        [1.80, 0.68, 0.76, 0.76, 0.73, 0.76, 0.76, 0.75],
    )
    add_fig(
        "fig05_abundance_x_pmhc_netmhcpan_ba.png",
        "Figure 5",
        "Expression and translation efficiency scaling on a fixed in-vitro NetMHCpan 4.2c BA anchor (Discovery).",
    )
    add_fig(
        "fig06_abundance_x_pmhc_mhcflurry.png",
        "Figure 6",
        "Expression and translation efficiency scaling on a fixed MHCflurry 2.5.45 Flanked anchor (Discovery).",
    )
    add_takeaway(
        "Experiment 2 takeaway",
        "We lock concave log2(1 + Peptide TPM x exp(0.5 x SimpleTE v3)) as our default abundance factor (using mutant allele TPM for somatic variants), matching neural RiboNN accuracy with zero GPU overhead and cross-species support.",
    )

    # ==================================================================
    # 6. EXPERIMENT 3: THIRTEEN ANTIGEN PROCESSING PREDICTORS
    # ==================================================================
    add_h1("sec6")
    add_p(
        "With score algebra and abundance fixed, we evaluated thirteen antigen processing predictors covering proteasomal cleavage (Pepsickle 0.1.3 human models and NetCleave Class I), TAP peptide transport (DeepTAP and HumanTAPSMM), ERAP1 aminopeptidase trimming (ERAMER), Cathepsin L, Nardilysin internal dibasic cleavage, and MHCflurry 2.5.45 Processing across exponent weights beta in {0.05, 0.15, 0.25, 0.50, 0.75, 1.00} on both flank-blind and flanked baselines (Table 8, Figures 7 and 8)."
    )
    add_p(
        f"Antigen processing split cleanly into two regimes. On flank-blind baselines such as MHCPrime (baseline mean Discovery AUPRC {p_prime_base['discovery_composite']:.4f}), adding MHCflurry 2.5.45 Processing at beta = {p_prime['mf_flank_proc']['selected_beta']:.2f} yielded a major jump (+{p_prime['mf_flank_proc']['delta_comp']:.4f}, raising NUT MS Bioworks from {p_prime_base['nut_astral_auprc']:.4f} to {p_prime['mf_flank_proc']['nut_astral_auprc']:.4f}), followed by Pepsickle C-terminal cleavage (+{p_prime['pep_human_cterm']['delta_comp']:.4f}). On the flanked 50/50 ensemble (baseline {p_ens_base['discovery_composite']:.4f}), orthogonal Pepsickle N+C cleavage at beta = {lb['pepsickle_nc_beta']:.2f} added {p_ens['pep_human_nterm_cterm']['delta_comp']:+.4f}, whereas re-adding MHCflurry 2.5.45 Processing at beta = {lb['mf_proc_on_ens_beta']:.2f} scored {p_ens['mf_flank_proc']['delta_comp']:+.4f} on Discovery even though it is already embedded inside MHCflurry 2.5.45 Flanked. DeepTAP, HumanTAPSMM, ERAMER, and Cathepsin L were neutral or negative."
    )

    t8_rows = []
    for r_e in e3["mf50_prime50"]["rows"]:
        col = r_e["col"]
        r_p = p_prime[col]
        t8_rows.append([
            PROC_DISPLAY_MAP.get(r_e["name"], r_e["name"]),
            f"{r_p['selected_beta']:.2f}", f"{r_p['discovery_composite']:.4f} ({r_p['delta_comp']:+.4f})",
            f"{r_e['selected_beta']:.2f}", f"{r_e['nut_astral_auprc']:.4f}", f"{r_e['discovery_composite']:.4f} ({r_e['delta_comp']:+.4f})",
        ])
    add_table(
        "Table 8. Experiment 3 (Discovery Only): All Thirteen Antigen Processing Predictors on Flank-Blind MHCPrime vs. Flanked 50/50 Ensemble",
        ["Antigen Processing Predictor", "beta (MHCPrime)", "MHCPrime Mean Discovery", "beta (50/50)", "50/50 MS Bioworks", "50/50 Mean Discovery"],
        t8_rows,
        [2.16, 0.72, 1.32, 0.56, 0.80, 1.44],
    )
    add_fig(
        "fig07_processing_on_flankblind.png",
        "Figure 7",
        "Change in mean Discovery AUPRC from multiplying each of the 13 antigen processing predictors onto flank-blind MHCPrime.",
    )
    add_fig(
        "fig08_processing_on_ensemble.png",
        "Figure 8",
        "Change in mean Discovery AUPRC from multiplying each antigen processing predictor onto the flanked 50/50 MHCflurry x MHCPrime ensemble.",
    )
    add_takeaway(
        "Experiment 3 takeaway",
        f"MHCflurry 2.5.45 Processing strongly rescues flank-blind models, while DeepTAP, HumanTAPSMM, ERAMER, and Cathepsin L add no useful lift. To test whether re-adding MHCflurry Processing double-counts its internal convnet without peeking at validation data, we carry both Pepsickle N+C (beta = {lb['pepsickle_nc_beta']:.2f}) and MHCflurry Processing into Section 9.",
    )

    # ==================================================================
    # 7. EXPERIMENT 4: NINE-MODEL FACTORIAL & ENSEMBLING
    # ==================================================================
    add_h1("sec7")
    add_p(
        "We next benchmarked all nine universal peptide-MHC predictors individually across four feature configurations (Figure 9), across all 36 pairwise 50/50 geometric means (Figure 10), and through eight-step forward selection on mean Discovery AUPRC (Figure 11). Standalone accuracy tracked model capacity and flanking context, ascending from in-vitro binding affinity through NetMHCpan 4.2c EL, CapHLA EL, BigMHC EL, MHCPrime, MHCflurry 2.5.45 Flanked, and HLApollo."
    )
    add_p(
        f"Pairwise synergy peaked whenever structurally distinct architectures were combined: pairing the flanked convolutional network MHCflurry 2.5.45 with the flank-blind Conformer-Transformer MHCPrime raised mean Discovery AUPRC from 0.221 and 0.199 individually to {e4['greedy_tracks']['open_source'][1]['discovery_composite']:.4f}, beating asymmetric 67/33 and 40/60 splits. Forward selection restricted strictly to open-source predictors peaked by adding calibrated BigMHC EL ({os_greedy_pretty}, mean Discovery AUPRC {os_step5_c:.4f}), whereas allowing non-commercial HLApollo peaked at {all_greedy_pretty} ({all_step3_c:.4f})."
    )
    add_fig(
        "fig09_pmhc_factorial_9models.png",
        "Figure 9",
        f"Nine-model peptide-MHC comparison across zero-RNA, abundance, Pepsickle N+C (beta = {lb['pepsickle_nc_beta']:.2f}), and MHCflurry 2.5.45 Processing (beta = {lb['mf_proc_on_mhcprime_beta']:.2f}) on Discovery.",
    )
    add_fig(
        "fig10_pairwise_synergy_matrix.png",
        "Figure 10",
        "Nine-by-nine pairwise peptide-MHC synergy matrix (50/50 geometric mean of inverse percentile rank on mean Discovery AUPRC).",
        max_h_in=7.2,
    )
    add_fig(
        "fig11_greedy_selection_trajectory.png",
        "Figure 11",
        "Eight-step forward selection trajectory across All-Predictors, Open-Source Only, and Pan-Mammalian tracks on Discovery.",
    )
    add_takeaway(
        "Experiment 4 takeaway",
        f"Cross-architecture pairing accounts for nearly all ensemble gain. We freeze four candidate ensembles on Discovery for held-out testing in Section 9: MHCflurry + MHCPrime (50/50), {os_greedy_pretty}, equal MHCflurry + MHCPrime + HLApollo (33/33/33), and Pan-Mammalian (MHCflurry + NetMHCpan 4.2c EL with SimpleTE Joint).",
    )

    # ==================================================================
    # 8. EXPERIMENT 5: CYSTEINE REPRESENTATION AUDIT & RESCUE
    # ==================================================================
    add_h1("sec8")
    add_p(
        f"Because Experiment 0 revealed severe MS depletion of Cysteine ligands, we audited Cysteine selection ratios among strong in-vitro binders (NetMHCpan 4.2c BA <= 0.50%) across every predictor and rescue rule (Table 9, Figure 12). Every eluted-ligand model inherited heavy Cysteine suppression in the top 1% and top 5% (0.03x–0.31x). Notably, NetMHCpan 4.2c BA stayed close to unbiased ({c_nmp_ba['nut_cys_top1pct']:.2f}x top-1% and {c_nmp_ba['nut_cys_top5pct']:.2f}x top-5% on NUT; 1.01x and 1.02x on validation), whereas MHCflurry 2.5.45 BA showed noticeably stronger depletion ({c_mf_ba['nut_cys_top1pct']:.2f}x / {c_mf_ba['nut_cys_top5pct']:.2f}x)."
    )
    add_p(
        f"Crucially, adding a global 90/10 linear blend with MHCflurry BA lowered NUT MS Bioworks AUPRC by {c_soft['nut_astral_auprc'] - c_os_pure['nut_astral_auprc']:+.4f} ({c_os_pure['nut_astral_auprc']:.4f} to {c_soft['nut_astral_auprc']:.4f}) while failing to rescue Cysteine selection ({c_soft['nut_cys_top1pct']:.2f}x / {c_soft['nut_cys_top5pct']:.2f}x). Applying targeted Cysteine rescue strictly to Cysteine-containing peptides (50% eluted-ligand ensemble plus 50% Cysteine-neutral NetMHCpan 4.2c BA) doubled top-5% Cysteine selection on Discovery ({c_os_pure['nut_cys_top5pct']:.2f}x to {c_resc['nut_cys_top5pct']:.2f}x) while preserving NUT AUPRC ({c_resc['nut_astral_auprc']:.4f})."
    )

    t9_rows = [
        [RULE_DISPLAY_MAP.get(r["name"], r["name"]), f"{r['nut_astral_auprc']:.4f}", f"{r['discovery_composite']:.4f}", f"{r['nut_cys_top1pct']:.2f}x", f"{r['nut_cys_top5pct']:.2f}x"]
        for r in e5
    ]
    add_table(
        "Table 9. Experiment 5 (Discovery Only): Cysteine Selection Ratios (NetMHCpan 4.2c BA <= 0.50%) and Global Affinity Blend Ablation",
        ["Model / Rescue Rule", "NUT MS Bioworks", "Mean Discovery", "Cysteine Top-1%", "Cysteine Top-5%"],
        t9_rows,
        [3.52, 0.92, 0.92, 0.82, 0.82],
    )
    add_fig(
        "fig12_cysteine_safety_audit.png",
        "Figure 12",
        "Cysteine selection ratios among strong in-vitro binders across binding-affinity models, eluted-ligand models, global 90/10 linear blends, and targeted Cysteine rescue (Discovery).",
    )
    add_takeaway(
        "Experiment 5 takeaway",
        "We drop the counterproductive global 90/10 binding-affinity blend and isolate Cysteine protection into a targeted 50/50 NetMHCpan 4.2c BA rescue applied exclusively to Cysteine-containing peptides.",
    )

    # ==================================================================
    # 9. HELD-OUT VALIDATION ON COLO829 & HCC1395
    # ==================================================================
    add_h1("sec9")
    add_p(
        "With every transformation, weight, and rescue rule locked on the NUT carcinoma discovery cohort, we evaluated all eighteen baselines and candidate ensembles directly without retuning on the held-out COLO829 melanoma and HCC1395 breast cancer Biognosys DIA cohort across whole proteomes, 487 CTAs, and 1,362 expressed somatic mutations (Tables 10 and 11, Figures 13 and 14)."
    )
    add_p(
        f"Every Discovery decision generalized cleanly. The two-model open-source ensemble (50% MHCflurry x 50% MHCPrime x Pepsickle) achieved {r_os['full_2line_auprc']:.3f} whole-proteome AUPRC (P@500 = {r_os['full_p500']:.1f}%), {r_os['cta_auprc']:.3f} on CTAs, and {r_os['somatic_auprc']:.3f} on somatic mutations (7/9/9 top-5/10/20 recall), beating legacy Vaxrank ({r_ov1['full_2line_auprc']:.3f} full, {r_ov1['full_p500']:.1f}% P@500) by {r_os['full_2line_auprc']/max(r_ov1['full_2line_auprc'],1e-9):.1f}-fold in AUPRC and {r_os['full_p500']/max(r_ov1['full_p500'],1e-9):.1f}-fold in P@500. Adding 14% calibrated BigMHC EL (43% MHCflurry x 43% MHCPrime x 14% BigMHC EL x Pepsickle) lifted every held-out metric further, reaching {r_greedy['full_2line_auprc']:.3f} whole-proteome AUPRC (P@500 = {r_greedy['full_p500']:.1f}%), {r_greedy['cta_auprc']:.3f} on CTAs, and {r_greedy['somatic_auprc']:.3f} on somatic mutations (7/9/9), closing most of the gap to non-commercial HLApollo (equal three-model ensemble: {r_3mod['full_2line_auprc']:.3f} full, {r_3mod['full_p500']:.1f}% P@500, {r_3mod['cta_auprc']:.3f} CTAs) while outperforming it on somatic neoantigens ({r_greedy['somatic_auprc']:.3f} vs. {r_3mod['somatic_auprc']:.3f})."
    )
    add_p(
        f"Both control comparisons also came out decisively. First, 50/50 plus orthogonal Pepsickle outperformed 50/50 plus MHCflurry Processing on every validation tier ({r_os['full_2line_auprc']:.3f} vs. {r_os_mfproc['full_2line_auprc']:.3f} full, {r_os['cta_auprc']:.3f} vs. {r_os_mfproc['cta_auprc']:.3f} CTAs, and {r_os['somatic_auprc']:.3f} vs. {r_os_mfproc['somatic_auprc']:.3f} somatic), confirming that re-adding MHCflurry's own processing model overfits Discovery. Second, targeted Cysteine rescue (50/50 NetMHCpan 4.2c BA on Cysteine peptides) more than tripled top-5% Cysteine selection ({r_os['cys_top5pct']:.2f}x to {r_cys50['cys_top5pct']:.2f}x) while maintaining {r_cys50['full_2line_auprc']:.3f} whole-proteome AUPRC and {r_cys50['full_p500']:.1f}% P@500. Across all strong rules, masking COLO829's lost HLA-B*08:01/HLA-C*07:06 haplotype alone added +0.063 to +0.081 AUPRC and +15.8% to +20.4% P@500 at an identical 1.95-million-peptide denominator (Table 11)."
    )

    t10_rows = []
    for r in v_loh:
        t10_rows.append([
            RULE_DISPLAY_MAP.get(r["name"], r["name"]),
            f"{r['nut_astral_auprc']:.3f} / {r['discovery_composite']:.3f}",
            f"{r['full_2line_auprc']:.3f} ({r['full_2line_auprc_025']:.3f})",
            f"{r['full_p500']:.1f}%",
            f"{r['cta_auprc']:.3f}",
            f"{r['somatic_auprc']:.3f} ({r['somatic_t5']}/{r['somatic_t10']}/{r['somatic_t20']})",
            f"{r['cys_top1pct']:.2f} / {r['cys_top5pct']:.2f}x",
        ])
    add_table(
        "Table 10. Held-Out Validation Scoreboard (COLO829 Active 3 Alleles and HCC1395, With Matching Discovery Columns)",
        ["Ranking Rule", "NUT MS Bioworks / Mean", "Held-Out Full (@0.25%)", "P@500", "CTAs", "Somatic (Top 5/10/20)", "Cysteine 1% / 5%"],
        t10_rows,
        [2.32, 0.90, 0.90, 0.50, 0.46, 1.06, 0.86],
    )

    loh_comp_names = [
        r_ov1["name"],
        r_mf_solo["name"],
        r_os["name"],
        r_greedy["name"],
        r_cys50["name"],
        r_3mod["name"],
        r_pan["name"],
    ]
    t11_rows = []
    for nm in loh_comp_names:
        rl = v_by_name[nm]
        rg = v_germ[nm]
        t11_rows.append([
            RULE_DISPLAY_MAP.get(nm, nm),
            f"{rg['full_colo829_auprc']:.3f} -> {rl['full_colo829_auprc']:.3f} ({rl['full_colo829_auprc']-rg['full_colo829_auprc']:+.3f})",
            f"{rg['full_colo829_auprc_025']:.3f} -> {rl['full_colo829_auprc_025']:.3f}",
            f"{rg['full_colo829_p500']:.1f}% -> {rl['full_colo829_p500']:.1f}%",
            f"{rg['cta_colo829_auprc']:.3f} -> {rl['cta_colo829_auprc']:.3f}",
            f"{rg['somatic_auprc']:.3f} -> {rl['somatic_auprc']:.3f}",
        ])
    add_table(
        "Table 11. Impact of Excluding Lost HLA Alleles on COLO829 (Germline 5 Alleles to Active 3 Alleles, Same 1.95M Candidates)",
        ["Rule", "COLO829 Raw AUPRC", "COLO829 @0.25%", "COLO829 P@500", "COLO829 CTAs", "2-Line Somatic"],
        t11_rows,
        [2.24, 1.30, 0.92, 0.98, 0.78, 0.78],
    )
    add_fig(
        "fig13_blind_validation_full_and_ctas.png",
        "Figure 13",
        "Held-out validation on COLO829 and HCC1395 whole proteomes and 487 CTAs (bars show active HLA alleles; red diamonds show all germline alleles).",
        max_h_in=7.4,
    )
    add_fig(
        "fig14_blind_validation_somatic.png",
        "Figure 14",
        "Held-out validation across all 1,362 expressed somatic mutations in COLO829 (active 3 alleles) and HCC1395, annotated with mutation-level AUPRC and top-5/10/20 recall.",
        max_h_in=7.4,
    )
    add_takeaway(
        "Section 9 takeaway",
        f"Every Discovery rule holds without retuning on COLO829 and HCC1395. The three-model open-source ensemble (43% MHCflurry + 43% MHCPrime + 14% BigMHC EL + Pepsickle) leads all open-source rules ({r_greedy['full_2line_auprc']:.3f} full, {r_greedy['somatic_auprc']:.3f} somatic), adding HLApollo leads overall proteome accuracy ({r_3mod['full_2line_auprc']:.3f}), and targeted Cysteine rescue restores Cysteine selection to {r_cys50['cys_top5pct']:.2f}x at minimal precision cost.",
    )

    # ==================================================================
    # 10. MECHANISTIC ANTIGEN PROCESSING CASCADES VS. MS-TRAINED MODELS
    # ==================================================================
    add_h1("sec10")
    add_p(
        "After completing the held-out Section 9 evaluation, we ran an exploratory mechanistic study asking how closely a stepwise biochemical cascade (mRNA to RiboNN plus Bekker-Jensen baseline protein abundance, proteasome/TAP/ERAP processing, and three-predictor in-vitro binding affinity equilibrium partitioning with NetMHCstabpan 1.0a half-life) approaches monolithic MS-trained predictors. For a strictly fair comparison, every standalone MS-trained predictor was evaluated both with RiboNN alone and with the exact same Bekker-Jensen (w = 0.25) and HLA-A/B-gated NetMHCstabpan 1.0a half-life bundle supplied to the mechanistic cascades (Table 12, Figure 15)."
    )
    add_p(
        f"Four mechanistic lessons emerge cleanly. First, the pure zero-MS biochemical cascade achieved {m_ch0['nut_astral_auprc']:.3f} on NUT MS Bioworks and {m_ch0['full_2line_auprc']:.3f} on validation (unbiased Cysteine {m_ch0['cys_top5pct']:.2f}x). Substituting flanked MHCflurry 2.5.45 Processing (still with zero MS eluted-ligand pMHC training) matched standalone MHCflurry Flanked on COLO829/HCC1395 validation ({m_ch2_bare['full_2line_auprc']:.3f}, P@500 = {m_ch2_bare['full_p500']:.1f}% vs. {m_mf_bare['full_2line_auprc']:.3f}, P@500 = {m_mf_bare['full_p500']:.1f}%) while keeping Cysteine representation near neutral ({m_ch2['cys_top5pct']:.2f}x). Yet on cleaner NUT Astral immunopeptidomes with identical auxiliary features, deep eluted-ligand models still doubled the cascade (MHCflurry {m_mf_ap['nut_astral_auprc']:.3f}, MHCPrime {m_mp_ap['nut_astral_auprc']:.3f}, HLApollo {m_ap_ap['nut_astral_auprc']:.3f} vs. {m_ch2['nut_astral_auprc']:.3f}), isolating non-additive binding-groove epistasis beyond three-predictor affinity."
    )
    add_p(
        f"Second, normalizing ER peptide competition by the total candidate-pool sum heavily penalized whichever allele had the largest candidate pool: on NUT, HLA-A*02:01 dominated the pool and total-pool normalization collapsed NUT MS Bioworks from {m_ch2['nut_astral_auprc']:.3f} to {m_ch2_zt['nut_astral_auprc']:.3f}, whereas per-allele mean normalization remained stable across genotypes. Third, adding the Bekker-Jensen protein-abundance prior (w = 0.25) modestly raised whole-proteome P@500 ({m_os_st['full_p500']:.1f}% to {m_os_bj['full_p500']:.1f}%) and CTAs ({m_os_st['cta_auprc']:.3f} to {m_os_bj['cta_auprc']:.3f}), with a small dip on somatic variants ({m_os_st['somatic_auprc']:.3f} to {m_os_bj['somatic_auprc']:.3f}) where wild-type baseline protein turnover diverges from mutant expression. Fourth, adding even HLA-A/B-gated NetMHCstabpan 1.0a half-life degraded active-allele ensembles across every tier (MHCflurry/MHCPrime validation {m_os_bj['full_2line_auprc']:.3f} to {m_os_stab['full_2line_auprc']:.3f}, CTAs {m_os_bj['cta_auprc']:.3f} to {m_os_stab['cta_auprc']:.3f}; three-model + HLApollo validation {m_3_bj['full_2line_auprc']:.3f} to {m_3_stab['full_2line_auprc']:.3f}), reflecting both untrained HLA-C alleles and negative deltas on active HLA-B alleles such as HLA-B*18:01 ({stab_nut_b18:+.3f}; Figure 16)."
    )

    t12_rows = []
    for r in e7["models"]:
        t12_rows.append([
            MECH_DISPLAY_MAP.get(r["name"], r["name"]),
            f"{r['nut_astral_auprc']:.3f}",
            f"{r['full_2line_auprc']:.3f} ({r['full_2line_auprc_025']:.3f})",
            f"{r['full_p500']:.1f}%",
            f"{r['cta_auprc']:.3f}",
            f"{r['somatic_auprc']:.3f}",
            f"{r['prm_rho']:+.2f}",
            f"{r['cys_top5pct']:.2f}x",
        ])
    add_table(
        "Table 12. Fair Comparison of Mechanistic Antigen Processing Cascades Against MS-Trained Models and Ensembles",
        ["Model / Mechanistic Cascade", "NUT MS Bioworks", "Held-Out (@0.25%)", "P@500", "CTAs", "Somatic", "PRM rho", "Cysteine 5%"],
        t12_rows,
        [2.54, 0.72, 0.88, 0.48, 0.48, 0.54, 0.56, 0.60],
    )
    add_fig(
        "fig15_mechanistic_apples_to_apples.png",
        "Figure 15",
        "Mechanistic antigen processing cascades versus MS-trained predictors with identical abundance and stability features across NUT MS Bioworks, held-out raw AUPRC, and held-out @0.25% prevalence-matched AUPRC.",
        max_h_in=7.6,
    )
    add_fig(
        "fig16_per_allele_stability_29active.png",
        "Figure 16",
        "Within-allele AUPRC change from adding NetMHCstabpan 1.0a half-life saturation across all active HLA alleles in Discovery and Validation.",
        max_h_in=7.6,
    )
    add_takeaway(
        "Section 10 takeaway",
        "Flanked processing plus three-predictor affinity equilibrium narrows half the gap between biochemical dogma and deep eluted-ligand models while preserving unbiased Cysteine selection, but groove epistasis still drives a 2-fold lead on Astral immunopeptidomes. Bekker-Jensen protein abundance is a useful optional whole-proteome prior, whereas NetMHCstabpan 1.0a half-life lowers active-allele ensembles and should remain opt-in.",
    )

    # ==================================================================
    # 11. DISCUSSION, SYNTHESIS & PRACTICAL RECOMMENDATIONS
    # ==================================================================
    story.append(PageBreak())
    add_h1("sec11")
    add_p(
        "Closing the loop against the Contents and Roadmap on page 2, Table 13 summarizes each experimental lesson alongside its locked production rule and held-out validation proof. Ordered by practical impact, the largest gains in MHC Class I epitope prioritization come from four clean fundamentals: removing functionally silenced HLA alleles, converting neural percentile ranks to inverse ranks paired with concave logarithmic abundance, multiplying complementary neural architectures, and rescuing Cysteine peptides selectively with an in-vitro affinity predictor."
    )

    recap_rows = [
        ["Exp 0 (Sec. 3)", "HLA Loss & Provider QC", "Mask alleles with <8% best A/B and <=32% locus recovery; run tryptic QC; report @0.25% AUPRC", f"COLO829 AUPRC {r_os_germ['full_colo829_auprc']:.3f} -> {r_os['full_colo829_auprc']:.3f}; P@500 {r_os_germ['full_colo829_p500']:.1f}% -> {r_os['full_colo829_p500']:.1f}%"],
        ["Exp 1 (Sec. 4)", "Score Algebra", "Use 1/(%Rank + 0.01), HLA-C 0.50, geometric mean, and concave log2(1 + Abundance)", f"Solo MHCflurry jumps {r_ov1_mf['full_2line_auprc']:.3f} -> {r_mf_solo['full_2line_auprc']:.3f} held-out AUPRC (P@500 {r_ov1_mf['full_p500']:.1f}% -> {r_mf_solo['full_p500']:.1f}%)"],
        ["Exp 2 (Sec. 5)", "RNA & Translation", "Use paralog-summed Peptide TPM x exp(0.5 x SimpleTE v3) (mutant allele TPM for variants)", "2x–4x AUPRC over zero RNA; zero-GPU orfdata SimpleTE v3 matches RiboNN to 3 decimals"],
        ["Exp 3 (Sec. 6)", "Antigen Processing", "Add Pepsickle N+C (beta = 0.15) to flanked ensembles; MHCflurry Proc only for flank-blind", f"Pepsickle beats MHCflurry Proc on validation ({r_os['full_2line_auprc']:.3f} vs. {r_os_mfproc['full_2line_auprc']:.3f}; somatic {r_os['somatic_auprc']:.3f} vs. {r_os_mfproc['somatic_auprc']:.3f})"],
        ["Exp 4 (Sec. 7)", "Peptide-MHC Ensembling", "Multiply distinct architectures: 50/50, 43/43/14 (+BigMHC EL), or 33/33/33 (+HLApollo)", f"Open-source 3-model hits {r_greedy['full_2line_auprc']:.3f} full / {r_greedy['somatic_auprc']:.3f} somatic; +HLApollo hits {r_3mod['full_2line_auprc']:.3f}"],
        ["Exp 5 (Sec. 8)", "Cysteine Safety", "Drop 90/10 global BA blend; apply 50/50 NetMHCpan 4.2c BA strictly on Cysteine peptides", f"Recovers +0.011 NUT AUPRC vs. global blend; triples Cysteine top-5% ({r_os['cys_top5pct']:.2f}x -> {r_cys50['cys_top5pct']:.2f}x)"],
        ["Section 10", "Mechanistic Audit", "Keep NetMHCstabpan 1.0a half-life out of defaults; Bekker-Jensen (w = 0.25) optional", f"Bekker-Jensen lifts P@500 ({m_os_st['full_p500']:.1f}% -> {m_os_bj['full_p500']:.1f}%); half-life lowers every active-allele tier"],
    ]
    add_table(
        "Table 13. End-to-End Synthesis Linking Every Experimental Stage to Its Production Rule and Held-Out Proof",
        ["Experiment", "Dimension", "Production Rule", "Held-Out Validation Proof"],
        recap_rows,
        [0.82, 1.14, 2.52, 2.52],
    )

    story.append(PageBreak())
    add_h2("11.1 Recommended Scoring Formulas and Automated Proteome QC")
    add_p(
        f"The five recipes below implement every locked decision directly in topiary (OpenVax's epitope prediction and ranking library, v6.50+), orfdata (v0.85+), and {PACKAGE_VERSION} (our tumor-specific antigen merging and reporting toolkit). Before ranking any proteome-wide prediction table, teams can run tsamerge proteome-report to automatically generate the per-allele HLA loss audit, full-tryptic carryover check, prevalence-matched benchmark, Cysteine bias audit, multi-page PDF, and individual 300-DPI PNG figures."
    )
    add_code("""# Recommended Topiary Scoring Recipes (Active HLA Alleles, No Global BA Dilution)
# Step 0: Run `tsamerge proteome-report` or HLA expression QC to exclude functionally lost alleles.

# Shared Concave Protein Abundance and HLA-C Locus Weight
locus_w   = 0.50 if allele.startswith("HLA-C") else 1.00
abundance = log2(1.0 + peptide_tpm * exp(0.5 * simple_te_human))  # use alt_tpm for somatic mutations

# 1. Lightweight Open-Source 2-Model Ensemble (Apache 2.0 / MIT)
open_source_core = (
    locus_w
    * sqrt((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (mhcprime_pr + 0.01)))
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
)
open_source_2model = open_source_core * abundance

# 2. Best Fully Open-Source 3-Model Ensemble (+BigMHC EL; Apache 2.0 / MIT, leads somatic neoantigens)
open_source_3model = (
    locus_w
    * ((1.0 / (mhcflurry_pres_pr + 0.01)) ** 0.43)
    * ((1.0 / (mhcprime_pr + 0.01)) ** 0.43)
    * ((1.0 / (bigmhc_el_pr + 0.01)) ** 0.14)
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * abundance
)

# 3. Targeted Cysteine Rescue (recommended for vaccine design; restores Cysteine selection to 0.71x)
ba_nmp = locus_w * (1.0 / (netmhcpan_ba_pr + 0.01))  # Cysteine-neutral NetMHCpan 4.2c BA (not MHCflurry BA)
cysteine_rescue = (
    (0.50 * open_source_core + 0.50 * ba_nmp) if ("C" in peptide) else open_source_core
) * abundance

# 4. Three-Model Equal (+ non-commercial HLApollo; highest overall whole-proteome accuracy)
three_model_hlapollo = (
    locus_w
    * ((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (mhcprime_pr + 0.01)) * (1.0 / (hlapollo_pr + 0.01))) ** (1/3)
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * abundance
)

# 5. Pan-Mammalian (mouse, dog, non-human primate; SimpleTE Joint human+mouse model)
pan_mammalian = (
    locus_w
    * sqrt((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (netmhcpan_el_pr + 0.01)))
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * log2(1.0 + peptide_tpm * exp(0.5 * simple_te_joint))
)""")

    add_h2("11.2 Conclusion")
    add_p(
        f"Across {tot_rows:,} candidate peptide-cell-line evaluations from the human Ensembl Release 115 proteome, six cancer cell lines, and three independent DIA mass spectrometry workflows, accurate MHC Class I epitope prioritization rests on four reproducible pillars: early detection and masking of functionally lost HLA alleles, inverse percentile rank scaling paired with concave logarithmic peptide abundance, multiplicative ensembling across complementary neural architectures (MHCflurry 2.5.45 Flanked, MHCPrime, and calibrated BigMHC EL for fully open-source pipelines, or HLApollo where academic licensing applies), and targeted Cysteine rescue via in-vitro NetMHCpan 4.2c BA rather than global affinity dilution."
    )

    if _page_map is None:
        recorded: dict[str, int] = {}
        pass1_doc = _AnchoredDocTemplate(
            io.BytesIO(),
            page_map=recorded,
            pagesize=letter,
            leftMargin=0.75 * inch,
            rightMargin=0.75 * inch,
            topMargin=0.74 * inch,
            bottomMargin=0.72 * inch,
            title="Full-Proteome MHC Class I Epitope Prioritization (Living Technical Report)",
        )
        pass1_doc.build(story, onFirstPage=_draw_running_chrome, onLaterPages=_draw_running_chrome)
        return build_report(data, _page_map=recorded)

    OUT_MD.write_text("\n".join(md_lines) + "\n")
    doc = _AnchoredDocTemplate(
        str(OUT_PDF),
        page_map={},
        pagesize=letter,
        leftMargin=0.75 * inch,
        rightMargin=0.75 * inch,
        topMargin=0.74 * inch,
        bottomMargin=0.72 * inch,
        title="Full-Proteome MHC Class I Epitope Prioritization (Living Technical Report)",
    )
    doc.build(story, onFirstPage=_draw_running_chrome, onLaterPages=_draw_running_chrome)
    print(f"Wrote Markdown -> {OUT_MD} ({OUT_MD.stat().st_size:,} bytes)", flush=True)
    print(f"Wrote PDF      -> {OUT_PDF} ({OUT_PDF.stat().st_size:,} bytes)", flush=True)
    return OUT_MD, OUT_PDF


def main() -> None:
    data = json.loads(RES_JSON.read_text())
    build_report(data)


if __name__ == "__main__":
    main()
