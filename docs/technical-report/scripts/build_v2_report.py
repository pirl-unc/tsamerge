"""Build the Living Technical Report (v2) in Markdown and clean technical-report PDF.

Reads strictly from ``docs/technical-report/results/unified_v2_results.json`` and embeds
all 19 crisp 300-DPI single-panel PNG figures from ``docs/technical-report/figures/``.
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

PACKAGE_VERSION = "tsamerge 0.7.14"
REPORT_DATE = "2026-12-30"

# Balanced modern technical-report palette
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
GOOD_TINT = colors.HexColor("#f0fdf4")

TEXT_W_IN = 7.00  # 8.50 in letter width minus 2 x 0.75 in margins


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
    "nmp42_el": "NetMHCpan 4.2c EL (No-Flank)",
    "nmp42c_el_flank": "NetMHCpan 4.2c EL (3-aa Flanks)",
    "nmp42f_el_flank": "NetMHCpan 4.2f EL (3-aa Flanks)",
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
        canvas.drawString(0.75 * inch, y_hdr, "Full-Proteome MHC Epitope Prioritization & DTU Minor-Version Audit")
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
    e8 = data["exp8_netmhc_minor_versions_and_flanks"]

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
    r_cys50 = v_by_name["Open-Source Default + Explicit Cysteine Rescue (50/50 NetMHCpan BA)"]
    r_3mod = v_by_name["Three-Model Equal (MHCflurry x MHCPrime x HLApollo x Pepsickle)"]
    r_3mod_42f = v_by_name["Three-Model Flanked (MHCflurry x MHCPrime x NetMHCpan 4.2f Alanine-Flanked x Pepsickle)"]
    r_pan_42c = v_by_name["Pan-Mammalian (MHCflurry x NetMHCpan 4.2c No-Flank x Pepsickle, SimpleTE Joint)"]
    r_pan_42f = v_by_name["Pan-Mammalian (MHCflurry x NetMHCpan 4.2f Alanine-Flanked x Pepsickle, SimpleTE Joint)"]
    r_greedy = next(r for r in v_loh if r["name"].startswith("Discovery Greedy Open-Source"))
    r_os_germ = v_germ[r_os["name"]]

    # Exp 8 lookups
    c1_by_name = {r["name"]: r for r in e8["class1_head_to_head"]}
    c1_42c_el_nf = c1_by_name["NetMHCpan 4.2c EL (No-Flank)"]
    c1_42f_el_nf = c1_by_name["NetMHCpan 4.2f EL (No-Flank)"]
    c1_42c_el_xp = c1_by_name["NetMHCpan 4.2c EL (3-aa Flanks, DTU X-Pad)"]
    c1_42f_el_xp = c1_by_name["NetMHCpan 4.2f EL (3-aa Flanks, DTU X-Pad)"]
    c1_42c_el_ta = c1_by_name["NetMHCpan 4.2c EL (3-aa Flanks, Alanine-Pad)"]
    c1_42f_el_ta = c1_by_name["NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad)"]
    c1_42f_el_act = c1_by_name["NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad, Active Runner-Up)"]
    c1_42c_ba_nf = c1_by_name["NetMHCpan 4.2c BA (No-Flank)"]
    c1_42f_ba_nf = c1_by_name["NetMHCpan 4.2f BA (No-Flank)"]
    c1_42f_ba_ta = c1_by_name["NetMHCpan 4.2f BA (3-aa Flanks, Alanine-Pad)"]
    c1_parity = e8["class1_parity_audit"]["contrasts"]

    c2 = e8["class2_2025_2026_monoallelic"]
    c2_by_name = {r["name"]: r for r in c2["models"]}
    c2_43k_nf = c2_by_name["NetMHCIIpan 4.3k EL (No-Flank)"]
    c2_43h_xp = c2_by_name["NetMHCIIpan 4.3h EL (3-aa Flanks, DTU X-Pad)"]
    c2_43k_xp = c2_by_name["NetMHCIIpan 4.3k EL (3-aa Flanks, DTU X-Pad)"]
    c2_43h_ta = c2_by_name["NetMHCIIpan 4.3h EL (3-aa Flanks, Alanine-Pad)"]
    c2_43k_ta = c2_by_name["NetMHCIIpan 4.3k EL (3-aa Flanks, Alanine-Pad)"]
    c2_shifts = c2["version_shifts"]

    nut_msb_hits = sum(r["n_noncta_hits"] for r in cro_rows if "Bioworks" in r["cro"])
    nut_cta_hits = sum(r["n_cta_hits"] for r in cro_rows if "Bioworks" in r["cro"])
    nut_bgs_hits = sum(r["n_noncta_hits"] for r in cro_rows if "2023" in r["cro"])
    val_noncta_hits = sum(r["n_noncta_hits"] for r in cro_rows if "2026" in r["cro"] and "Biognosys" in r["cro"])
    val_cta_hits = sum(r["n_cta_hits"] for r in cro_rows if "2026" in r["cro"] and "Biognosys" in r["cro"])
    tot_rows = sum(r["n_noncta_rows"] + r["n_cta_rows"] for r in cro_rows if "2023" not in r["cro"])

    leak_by_model = {r["model"]: r for r in e0["leakage_audit"]}
    lk_nmp_ba = leak_by_model["NetMHCpan 4.2c BA (No-Flank)"]
    lk_nmp_el = leak_by_model["NetMHCpan 4.2c EL (No-Flank)"]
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
    c_nmp_ba = e5_by_name["NetMHCpan 4.2c BA (No-Flank, In-Vitro Reference)"]
    c_mf_ba = e5_by_name["MHCflurry 2.5.45 BA (In-Vitro + MS-Reg)"]
    c_os_pure = e5_by_name["Open-Source Default (50/50 + Pepsickle, No Global BA)"]
    c_soft = e5_by_name["Ablation: +10% Global MHCflurry BA Soft-OR"]
    c_resc = e5_by_name["Explicit Cysteine Rescue (50/50 NetMHCpan BA on Cys)"]

    # Section registry (single source of truth for clickable PDF + Markdown Table of Contents)
    SECTIONS = [
        ("sec1", "1. Introduction"),
        ("sec2", "2. Datasets, Mass Spectrometry Workflows, and HLA Haplotype Provenance"),
        ("sec3", "3. Functional HLA Loss, Provider QC, and Leakage Audit (Experiment 0)"),
        ("sec4", "4. Score Transformation and Abundance Coupling (Experiment 1)"),
        ("sec5", "5. Transcript Expression and Translation Efficiency Scaling (Experiment 2)"),
        ("sec6", "6. Systematic Sweep of Thirteen Antigen Processing Predictors (Experiment 3)"),
        ("sec7", "7. Eleven-Model Peptide-MHC Comparison and Ensembling (Experiment 4)"),
        ("sec8", "8. Cysteine Representation Audit and Targeted Rescue (Experiment 5)"),
        ("sec9", "9. Held-Out Validation on COLO829 Melanoma and HCC1395 Breast Cancer"),
        ("sec10", "10. Minor-Version and Flanking-Context Audit for NetMHCpan 4.2c/4.2f and NetMHCIIpan 4.3b/4.3h/4.3k"),
        ("sec11", "11. Mechanistic Antigen Processing Cascades Versus MS-Trained Predictors"),
        ("sec12", "12. Discussion, Synthesis, and Practical Recommendations"),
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
    s_title = ParagraphStyle("TitleTR", fontName="Helvetica-Bold", fontSize=16.5, leading=21.0, textColor=INK, spaceAfter=6)
    s_meta = ParagraphStyle("MetaTR", fontName="Helvetica", fontSize=8.5, leading=11.8, textColor=MUTED, spaceAfter=10)
    s_abs_hdr = ParagraphStyle("AbsHdr", fontName="Helvetica-Bold", fontSize=9.8, leading=12.5, textColor=NAVY_ACCENT, spaceBefore=4, spaceAfter=4, keepWithNext=True)
    s_abs = ParagraphStyle("AbsBody", fontName="Times-Roman", fontSize=9.8, leading=14.0, textColor=BODY_INK, spaceAfter=7.0)
    s_h1 = ParagraphStyle("H1TR", fontName="Helvetica-Bold", fontSize=12.0, leading=15.2, textColor=NAVY_ACCENT, spaceBefore=14, spaceAfter=5, keepWithNext=True)
    s_h2 = ParagraphStyle("H2TR", fontName="Helvetica-Bold", fontSize=10.2, leading=13.2, textColor=INK, spaceBefore=9.5, spaceAfter=4, keepWithNext=True)
    s_body = ParagraphStyle("BodyTR", fontName="Times-Roman", fontSize=10.0, leading=14.2, textColor=BODY_INK, spaceAfter=6.2)
    s_sum = ParagraphStyle("SumTR", fontName="Times-Roman", fontSize=9.5, leading=13.6, textColor=INK, spaceAfter=0)
    s_figcap = ParagraphStyle("FigCap", fontName="Times-Roman", fontSize=8.7, leading=12.0, textColor=MUTED, spaceBefore=4, spaceAfter=10)
    s_tblcap = ParagraphStyle("TblCap", fontName="Helvetica-Bold", fontSize=8.5, leading=11.4, textColor=INK, spaceBefore=6, spaceAfter=4, keepWithNext=True)
    s_toc_hdr = ParagraphStyle("TocHdr", fontName="Helvetica-Bold", fontSize=9.6, leading=12.0, textColor=NAVY_ACCENT, spaceBefore=2, spaceAfter=4, keepWithNext=True)
    s_toc_link = ParagraphStyle("TocLink", fontName="Helvetica-Bold", fontSize=7.8, leading=10.0, textColor=NAVY_ACCENT)
    s_toc_desc = ParagraphStyle("TocDesc", fontName="Times-Roman", fontSize=8.1, leading=10.2, textColor=BODY_INK)
    s_toc_pg = ParagraphStyle("TocPg", fontName="Helvetica-Bold", fontSize=7.8, leading=10.0, textColor=MUTED, alignment=2)
    s_th = ParagraphStyle("TH", fontName="Helvetica-Bold", fontSize=7.4, leading=9.4, textColor=INK)
    s_td = ParagraphStyle("TD", fontName="Helvetica", fontSize=7.3, leading=9.4, textColor=BODY_INK)
    s_code = ParagraphStyle(
        "CodeTR",
        fontName="Courier",
        fontSize=6.7,
        leading=8.1,
        textColor=INK,
        backColor=CODE_BG,
        borderColor=RULE_FAINT,
        borderWidth=0.5,
        borderPadding=5,
        leftIndent=2,
        rightIndent=2,
    )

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
        t = Table(toc_rows, colWidths=_scale_widths([2.44, 4.14, 0.42]))
        t.setStyle(TableStyle([
            ("LINEABOVE", (0, 0), (-1, 0), 0.9, RULE_DARK),
            ("LINEBELOW", (0, -1), (-1, -1), 0.9, RULE_DARK),
            ("LINEBELOW", (0, 0), (-1, -2), 0.25, RULE_FAINT),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 2.8),
            ("RIGHTPADDING", (0, 0), (-1, -1), 2.8),
            ("TOPPADDING", (0, 0), (-1, -1), 2.4),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 2.4),
        ]))
        story.append(t)
        story.append(Spacer(1, 0.14 * inch))

    def add_table(
        caption: str,
        headers: list[str],
        rows: list[list[str]],
        col_widths_rel: list[float],
        highlight_rows: set[int] | None = None,
        good_rows: set[int] | None = None,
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
        vpad = 2.3 if compact else 3.3
        style_cmds: list[Any] = [
            ("BACKGROUND", (0, 0), (-1, 0), HEADER_BG),
            ("LINEABOVE", (0, 0), (-1, 0), 1.0, RULE_DARK),
            ("LINEBELOW", (0, 0), (-1, 0), 0.65, RULE_MID),
            ("LINEBELOW", (0, -1), (-1, -1), 1.0, RULE_DARK),
            ("LINEBELOW", (0, 1), (-1, -2), 0.25, RULE_FAINT),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 2.8),
            ("RIGHTPADDING", (0, 0), (-1, -1), 2.8),
            ("TOPPADDING", (0, 0), (-1, -1), vpad),
            ("BOTTOMPADDING", (0, 0), (-1, -1), vpad),
        ]
        if highlight_rows:
            for ridx in highlight_rows:
                style_cmds.append(("BACKGROUND", (0, ridx + 1), (-1, ridx + 1), LOH_TINT))
        if good_rows:
            for ridx in good_rows:
                style_cmds.append(("BACKGROUND", (0, ridx + 1), (-1, ridx + 1), GOOD_TINT))
        t.setStyle(TableStyle(style_cmds))
        story.append(Paragraph(escape(caption), s_tblcap))
        story.append(t)
        story.append(Spacer(1, 0.12 * inch))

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
        "Full-Proteome MHC Epitope Prioritization Across Six Cancer Cell Lines, Three Mass Spectrometry Workflows, and DTU Minor Versions",
        f"Synchronized with {PACKAGE_VERSION} | Updated {REPORT_DATE} | 11.1M Class I proteome evaluations across six tumor cell lines plus 94,952 post-2024 human mono-allelic Class II evaluations across 42 HLA-DR/DQ/DP alleles",
    )

    add_abstract([
        f"Ranking MHC Class I and Class II epitopes across an expressed human proteome or a patient's somatic neoantigen repertoire requires combining peptide-MHC presentation predictors, transcript abundance, and antigen processing signals. Yet established ranking formulas calibrated around in-vitro binding affinity fail unexpectedly when paired with modern deep eluted-ligand models, silenced tumor HLA alleles, mass spectrometry chemistry biases, and subtle minor-version flanking differences. Here we benchmark eleven Class I peptide-MHC configurations (including MHCflurry 2.5.45, NetMHCpan 4.2c and 4.2f with and without 3-aa flanks, MHCPrime, BigMHC EL, CapHLA EL, and HLApollo) and thirteen antigen processing models across {tot_rows:,} candidate peptide-cell-line evaluations from the human Ensembl Release 115 proteome across six tumor cell lines spanning three independent Data-Independent Acquisition (DIA) workflows ({nut_msb_hits:,} MS Bioworks Orbitrap Astral ligands, {nut_bgs_hits:,} Biognosys 2023 ligands, and {val_noncta_hits:,} Biognosys 2026 ligands), {nut_cta_hits + val_cta_hits:,} cancer-testis antigen (CTA) ligands, 40 targeted Parallel Reaction Monitoring (PRM) copy-number measurements, and 1,362 expressed somatic mutations. We pair this with a dedicated post-2024 human mono-allelic MHC Class II benchmark ({c2['n_rows']:,} evaluations, {c2['n_positives']:,} MS ligands across {c2['n_alleles']} HLA-DR/DQ/DP alleles) auditing NetMHCIIpan 4.3b, 4.3h, and 4.3k across three flanking modes.",
        f"Locking every design choice solely on four unpublished NUT carcinoma discovery cell lines and testing directly without retuning on held-out COLO829 melanoma and HCC1395 breast cancer immunopeptidomes establishes five core findings. First, auditing per-allele strong-binder recovery detects four functionally lost HLA alleles (including the COLO829 HLA-B*08:01/HLA-C*07:06 haplotype missed by genomic callers); masking them raises COLO829 accuracy from {r_os_germ['full_colo829_auprc']:.3f} to {r_os['full_colo829_auprc']:.3f} AUPRC and precision among the top 500 ranked peptides (P@500) from {r_os_germ['full_colo829_p500']:.1f}% to {r_os['full_colo829_p500']:.1f}% at unchanged prevalence. Second, transforming neural percentile ranks via 1/(%Rank + 0.01) with an HLA-C weight of 0.50 and concave logarithmic peptide abundance (log2(1 + Peptide TPM) weighted by SimpleTE v3, a lightweight CPU translation efficiency model in orfdata) quadruples standalone accuracy over raw probability products. Third, multiplying structurally complementary architectures yields large reproducible gains: a fully open-source three-model ensemble combining MHCflurry 2.5.45 Flanked (43%), MHCPrime (43%), and calibrated BigMHC EL (14%) with Pepsickle reaches {r_greedy['full_2line_auprc']:.3f} held-out whole-proteome AUPRC (P@500 = {r_greedy['full_p500']:.1f}%), {r_greedy['cta_auprc']:.3f} on CTAs, and {r_greedy['somatic_auprc']:.3f} on somatic mutations (7/9/9 top-5/10/20 recall). Fourth, our minor-version and flanking audit uncovers a critical terminal-padding artifact in DTU default X-padded flanks: C-terminal protein peptides flood Top-500 false positives ({c1_42c_el_xp['val_fp500_short_c_pct']:.1f}% in NetMHCpan 4.2c and {c1_42f_el_xp['val_fp500_short_c_pct']:.1f}% in 4.2f, crashing somatic AUPRC from {c1_42f_el_nf['somatic_auprc']:.3f} to {c1_42f_el_xp['somatic_auprc']:.3f}; and {c2_43k_xp['fp_top1_terminal_pct']:.1f}% of Top-1% Class II false positives in NetMHCIIpan 4.3k). Switching terminal flanks to Alanine padding (the default in mhctools >= 4.53.1) is an unqualified Class I win across both 4.2c and 4.2f (slashing C-terminal FPs to {c1_42f_el_ta['val_fp500_short_c_pct']:.1f}%, lifting NetMHCpan 4.2f EL to {c1_42f_el_ta['full_2line_auprc']:.3f} validation AUPRC, {c1_42f_el_ta['full_p500']:.1f}% P@500, and {c1_42f_el_ta['somatic_auprc']:.3f} somatic AUPRC, and pushing Three-Model Flanked with NetMHCpan 4.2f to {r_3mod_42f['full_2line_auprc']:.3f} full, {r_3mod_42f['full_p500']:.1f}% P@500, and {r_3mod_42f['cta_auprc']:.3f} CTAs), while in Class II it reveals a version-by-padding split where NetMHCIIpan 4.3k leads on all interior peptides ({c2_43k_ta['interior_auprc']:.4f} vs. {c2_43h_ta['interior_auprc']:.4f}) and achieves peak HLA-DQ ({c2_43k_ta['by_locus']['HLA-DQ']['auprc']:.4f}), HLA-DP ({c2_43k_ta['by_locus']['HLA-DP']['auprc']:.4f}), and 0.0% terminal Top-1% FPs under Alanine padding whereas 4.3h Alanine-padded leads overall ({c2_43h_ta['auprc']:.4f}, {c2_43h_ta['precision_top1pct']:.1f}% P@1%). Fifth, targeted 50/50 flank-blind NetMHCpan 4.2c/4.2f BA rescue strictly on Cysteine-containing peptides triples Cysteine selection ({r_os['cys_top5pct']:.2f}x to {r_cys50['cys_top5pct']:.2f}x) while holding proteome precision steady.",
    ])

    # ==================================================================
    # 1. INTRODUCTION & CLICKABLE TABLE OF CONTENTS / ROADMAP
    # ==================================================================
    add_h1("sec1")
    add_p(
        "Identifying genuine MHC ligands among tens of millions of candidate proteome peptides is the central prioritization problem in cancer vaccine design and tumor-specific antigen discovery. Widely used neoantigen ranking pipelines, including our lab's original Vaxrank formula (logistic in-vitro binding affinity multiplied by square-root TPM), LENS, pVACtools, and MuPeXI, were built around in-vitro IC50 binding affinity predictions. Over the past five years, deep eluted-ligand presentation models trained on large-scale immunopeptidomics data (MHCflurry 2.5.45, NetMHCpan 4.2c/4.2f EL, MHCPrime, BigMHC EL, CapHLA EL, and HLApollo) have substantially outperformed binding affinity alone."
    )
    add_p(
        "Simply dropping modern eluted-ligand scores into older ranking formulas, however, often fails in surprising ways. Saturated presentation probabilities near 1.0 allow abundant mediocre binders to outrank true top-0.01% ligands; post-transcriptional or subclonal HLA allele silencing turns valid germline alleles into false-positive generators; mass spectrometry chemistry systematically depletes Cysteine-containing peptides; and minor-version changes in flanking-context encoding (such as DTU NetMHCpan 4.2c vs. 4.2f and NetMHCIIpan 4.3b/4.3h vs. 4.3k under X-padded versus Alanine-padded protein termini) can swing Top-500 precision by more than twenty percentage points even when flank-free outputs are numerically identical."
    )
    add_p(
        "This report works through those failure modes one by one, locking every Class I scoring decision on four unpublished NUT carcinoma discovery lines before evaluating once on held-out melanoma and breast cancer cohorts, and adding a systematic minor-version and flanking-context audit across both Class I and Class II DTU builds. Use the linked roadmap below to jump directly to any experiment or to the final production recipes."
    )

    add_toc([
        ("sec2", "Where do all cohorts, HLA alleles, cell-line haplotypes, and predictor versions come from?", "Six Class I haplotypes (23 alleles), 42 post-2024 Class II alleles, and 37-cell-line broad-archive provenance."),
        ("sec3", "Are any germline HLA alleles silenced, do MS vendors pre-filter binders, and do models memorize public data?", "4 functionally lost alleles detected; 3.4x prevalence gap explains raw AUPRC reversal; zero memorization leakage."),
        ("sec4", "How should neural pMHC scores be transformed, combined across models, and coupled with RNA?", "1/(%Rank + 0.01), HLA-C weight 0.50, geometric mean, and concave log2(1 + Abundance)."),
        ("sec5", "How much does matched RNA help, and does CPU SimpleTE v3 match neural RiboNN?", "Matched RNA adds 2x–4x AUPRC; zero-GPU orfdata SimpleTE v3 matches RiboNN to three decimals."),
        ("sec6", "Which of 13 antigen processing models add orthogonal signal beyond pMHC presentation?", "MHCflurry Processing rescues flank-blind models; Pepsickle N+C (beta = 0.15) aids flanked ensembles."),
        ("sec7", "Which peptide-MHC architectures complement each other best under Discovery-only selection?", "MHCflurry + MHCPrime (50/50), +14% BigMHC EL (open-source peak), +NetMHCpan 4.2f Flanked, or +HLApollo."),
        ("sec8", "Does a 10% global affinity blend protect Cysteine epitopes, or is targeted rescue needed?", "Global 10% blend hurts accuracy without helping Cysteine; targeted 50/50 flank-blind NetMHCpan 4.2c/4.2f BA restores Cysteine."),
        ("sec9", "Do all Discovery-locked rules hold without retuning on COLO829 melanoma and HCC1395 breast cancer?", f"Yes: MHCflurry/MHCPrime/BigMHC EL hits {r_greedy['full_2line_auprc']:.3f} full / {r_greedy['somatic_auprc']:.3f} somatic; +4.2f Flanked hits {r_3mod_42f['full_2line_auprc']:.3f}."),
        ("sec10", "How do NetMHCpan 4.2c vs. 4.2f and NetMHCIIpan 4.3b/4.3h/4.3k behave with flanks and terminal padding?", f"No-flank is identical; Alanine padding fixes Class I C-term FPs ({c1_42f_el_ta['full_2line_auprc']:.3f}, {c1_42f_el_ta['somatic_auprc']:.3f} somatic) and clarifies Class II 4.3h vs. 4.3k."),
        ("sec11", "Can a stepwise biochemical processing cascade match end-to-end MS models given identical features?", "Flanked-processing cascade matches MHCflurry on validation with unbiased Cysteine; deep EL leads 2x on NUT."),
        ("sec12", "What are the complete takeaways, Topiary ranking recipes, and automated QC commands?", "End-to-end synthesis table, six Topiary scoring formulas, and tsamerge proteome-report CLI."),
    ])

    # ==================================================================
    # 2. DATASETS, WORKFLOWS, AND HLA HAPLOTYPE PROVENANCE
    # ==================================================================
    add_h1("sec2")
    add_h2("2.1 Mass spectrometry cohorts and discovery/validation split")
    add_p(
        "All six Class I cancer cell lines were enumerated from human Ensembl Release 115 protein-coding transcripts (245,535 transcripts encoding 160,811 unique protein sequences), retaining exact 15-amino-acid N- and C-terminal flanking sequences for every peptide occurrence. To evaluate all peptide-MHC models and thirteen antigen processing predictors across whole proteomes without label bias, each cell line's candidate binder pool includes every 8- to 12-mer within the top 2% of either MHCflurry 2.5.45 or NetMHCpan 4.2c EL for that cell line's germline HLA alleles, plus all MS-detected peptides (~1.85 million candidates per cell line; 11,107,011 peptide-cell-line evaluations in total). Every peptide carries an explicit indicator for all 487 cancer-testis antigens in oncoref (our curated tumor antigen catalog) plus NUTM1."
    )
    add_p(
        "To prevent overfitting and post-hoc tuning, we separate our Class I cohorts strictly into Discovery and Validation sets (Table 1). Discovery consists of four unpublished NUT carcinoma cell lines (TC-797, 10-15, 14169, and PER403) profiled by MS Bioworks Orbitrap Astral DIA (July 2026), Biognosys DIA (October 2023; three lines), and targeted PRM heavy-isotope standards measuring absolute copies per cell across 40 peptide-cell pairs. Validation consists of held-out COLO829 melanoma and HCC1395 breast cancer cell lines profiled by Biognosys timsUltra-AIP diaPASEF (December 2026) across whole proteomes, 487 CTAs, and 1,362 expressed somatic mutations from the FDA SEQC2 reference callset (10 MS-confirmed mutant ligands). To audit MHC Class II minor builds cleanly without training contamination, we add a post-2024 human mono-allelic Class II cohort spanning 42 HLA-DR/DQ/DP alleles (94,952 peptide-allele evaluations)."
    )

    t1_rows = [
        ["TC-797, 10-15, 14169, PER403 | MS Bioworks | Proteome", "Discovery (Class I)", "Orbitrap Astral DIA (July 2026, MSB-12946; TCEP/IAA alkylated)", f"{nut_msb_hits:,} proteome ligands (0.293%)"],
        ["TC-797, 10-15, 14169 | Biognosys | Proteome", "Discovery (Class I)", "Biognosys DIA (Oct 2023, Study 4056; excludes PER403)", f"{nut_bgs_hits:,} proteome ligands (see Sec. 3.2)"],
        ["TC-797, 10-15, 14169, PER403 | MS Bioworks | CTAs", "Discovery (Class I)", "Orbitrap Astral DIA (487 oncoref CTAs plus NUTM1)", f"{nut_cta_hits:,} CTA and NUTM1 ligands"],
        ["TC-797, 10-15, 14169, PER403 | MS Bioworks | PRM", "Discovery (Class I)", "Heavy-isotope synthetic standards (10 peptides x 4 lines)", "40 copy-number/cell measurements"],
        ["COLO829, HCC1395 | Biognosys | Proteome", "Validation (Class I)", "Bruker timsUltra-AIP diaPASEF, Spectronaut 21.3 (Dec 2026)", f"{val_noncta_hits:,} proteome ligands (0.996%)"],
        ["COLO829, HCC1395 | Biognosys | CTAs", "Validation (Class I)", "Bruker timsUltra-AIP diaPASEF (487 oncoref CTAs)", f"{val_cta_hits:,} CTA ligands"],
        ["COLO829, HCC1395 | Biognosys | Mutant", "Validation (Class I)", "SEQC2 expressed somatic variants (SNVs, indels, frameshifts)", "1,362 mutations (10 MS-confirmed)"],
        ["42 Mono-Allelic Human Lines | Public MS (2025–2026)", "Class II Audit", "Four post-2024 publications (1:10 Ensembl Release 115 decoys)", f"{c2['n_positives']:,} ligands / {c2['n_rows']:,} total rows"],
    ]
    add_table(
        "Table 1. Mass Spectrometry Cohorts, Instrumentation, and Exact Ligand Counts Across Discovery, Validation, and Class II Audit",
        ["Cell Lines | Mass Spec Provider | Scope", "Role", "Instrument and Protocol", "Observed Ligands"],
        t1_rows,
        [2.22, 1.06, 2.18, 1.54],
    )

    add_h2("2.2 HLA allele provenance and cell-line haplotype architecture")
    add_p(
        "Because epitope benchmarks depend directly on accurate HLA typing and allele coverage, every allele and cell-line haplotype evaluated in this study is traced to primary genomic or published sources (Table 2). Across our six Class I cancer lines, the germline genotypes span 33 (cell line, allele) pairs and 23 unique Class I alleles: the four NUT carcinoma lines (TC-797, 10-15, 14169, and PER403) use published 4-digit Class I genotypes from our NUT carcinoma immunopeptidomics study (JITC 2026, PMID 41644270); COLO829 (CVCL_1137) uses its published 5-allele genotype (Boegel et al., PMID 26589293) verified against matched RNA-seq and whole-genome sequencing; and HCC1395 (CVCL_1249) uses concordant Cellosaurus and local DNA HLA-HD calls. Four of those 33 germline pairs are functionally lost on the cell surface in Experiment 0 (COLO829 HLA-B*08:01 and HLA-C*07:06, PER403 HLA-B*08:01, and 10-15 HLA-B*27:02) and are masked in active-allele analyses while preserving every candidate row."
    )
    add_p(
        "Baseline MHC Class II presentation is transcriptionally silent or very low across all six benchmark lines: matched RNA-seq shows CIITA transactivator expression of 0.07–0.28 TPM in NUT carcinoma (HLA-DRB1 0.01–0.44 TPM), 0.46 TPM in COLO829 (untyped Class II), and 0.90 TPM in HCC1395 (germline DRB1*01:01/15:01, DQA1*01:01/01:02, DQB1*05:01/06:02, DPB1*02:01/04:01), and none of the six lines underwent Class II immunoprecipitation. To benchmark NetMHCIIpan 4.3b, 4.3h, and 4.3k rigorously without training overlap, Section 10 evaluates 42 human mono-allelic Class II alleles sourced exclusively from four post-2024 studies: PMID 40684438 (2025; 992 ligands across 37 alleles), PMID 41534530 (2026; 4,617 ligands across 2 alleles), PMID 42155283 (2026; 2,991 ligands across 1 allele), and PMID 42433597 (2026; 32 ligands across 5 alleles), totaling 22 HLA-DR alleles (8,012 ligands), 13 HLA-DQ heterodimers (407 ligands), and 7 HLA-DP heterodimers (213 ligands) paired 1:10 with Ensembl Release 115 length-matched decoys carrying native 3-aa N- and C-terminal flanks."
    )
    add_p(
        "Looking beyond these six benchmark lines toward reusable population-scale proteome archives in topiary (OpenVax's epitope prediction toolkit) and Hitlist (our curated immunopeptidomics compendium), our broader allele architecture combines global population-spanning panels with named human cell-line haplotypes: the 54-allele Class I global panel from tsarina (global54_abc) plus the 50-allele Class II panel (29 DRB1, 5 DRB3/4/5, 11 DQA1/DQB1, and 7 DPA1/DPB1) unioned with 37 named human cell-line haplotypes (our 6 lines plus 31 high-depth Hitlist v18/v19 lines such as HAP1, A-375, JY, HeLa, THP-1, MDA-MB-231, HCT 116, SUM-159PT, U-2 OS, NCI-H1048, PANC-1, Jurkat, and U-937), totaling 84 endogenous Class I alleles (over 101 including mono-allelic panels) and 71 endogenous paired Class II heterodimers (98 with mono-allelic panels). Architecturally, per-allele predictions are stored once per unique (peptide, flanking context, allele) tuple so any patient or cell line can be assembled by lookup, whereas joint haplotype-aware models (such as MHCflurry 2.5.45 Presentation and HLApollo, where co-expressed alleles compete across the same proteome) are scored per named cell-line haplotype."
    )

    t_hap_rows = [
        ["TC-797 (Discovery)", "HLA-A*02:01, B*07:06, B*18:01, C*05:01, C*07:02 (5/5 active)", "None", "JITC 2026 (PMID 41644270)", "Silent (CIITA 0.28 TPM)"],
        ["10-15 (Discovery)", "HLA-A*02:01, A*03:01, B*27:02*, B*35:01, C*02:02, C*03:03 (5/6 active)", "HLA-B*27:02", "JITC 2026 (PMID 41644270)", "Silent (CIITA 0.07 TPM)"],
        ["14169 (Discovery)", "HLA-A*02:01, A*29:02, B*07:02, B*44:02, C*05:01, C*07:02 (6/6 active)", "None", "JITC 2026 (PMID 41644270)", "Silent (CIITA 0.10 TPM)"],
        ["PER403 (Discovery)", "HLA-A*02:01, A*24:02, B*08:01*, B*35:01, C*04:01, C*07:01 (5/6 active)", "HLA-B*08:01", "JITC 2026 (PMID 41644270)", "Silent (CIITA 0.13 TPM)"],
        ["COLO829 (Validation)", "HLA-A*01:01, B*08:01*, B*40:02, C*03:04, C*07:06* (3/5 active)", "HLA-B*08:01, C*07:06", "Boegel et al. (PMID 26589293) + WGS/RNA", "Low/untyped (CIITA 0.46 TPM)"],
        ["HCC1395 (Validation)", "HLA-A*29:02, B*08:01, B*45:01, C*06:02, C*07:01 (5/5 active)", "None", "Cellosaurus CVCL_1249 + DNA HLA-HD", "Low (CIITA 0.90 TPM; DRB1/DQ/DP typed)"],
        ["Class II Mono-Allelic", "42 alleles: 22 HLA-DR, 13 HLA-DQ, 7 HLA-DP (94,952 rows)", "N/A (mono-allelic)", "PMIDs 40684438, 41534530, 42155283, 42433597", "Direct Class II IP (2025–2026)"],
        ["Broad Archive Plan", "84 endogenous Class I (101+ w/ mono-allelic); 71 paired Class II (98 w/ mono)", "Per-haplotype QC", "tsarina global54_abc + global50-class2 + 37 lines", "Per-allele store + haplotype wave"],
    ]
    add_table(
        "Table 2. HLA Allele Provenance, Cell-Line Haplotype Status (* = Functionally Lost in Exp. 0), and Broad-Archive Scope",
        ["Cell Line / Panel", "Germline HLA Haplotype / Allele Scope", "Lost Alleles", "Primary Provenance", "Class II Status"],
        t_hap_rows,
        [1.10, 2.34, 0.88, 1.50, 1.18],
        compact=True,
    )

    add_h2("2.3 Exact predictor minor and patch versions")
    add_p(
        "Table 3 records the exact minor and patch builds of every predictor, calibration bundle, and genomics release evaluated in this report. Pinning DTU minor builds explicitly is essential because NetMHCpan 4.2c vs. 4.2f and NetMHCIIpan 4.3b/4.3h vs. 4.3k produce identical or near-identical flank-free predictions while differing sharply when flanking context is enabled (Section 10)."
    )

    t_ver_rows = [
        ["NetMHCpan 4.2c & 4.2f", "DTU 4.2c and 4.2f (EL & BA)", "Evaluated across No-Flank, 3-aa Flanks (DTU X-Pad), and 3-aa Flanks (Alanine-Pad)"],
        ["NetMHCIIpan 4.3b, 4.3h & 4.3k", "DTU 4.3b, 4.3h, and 4.3k (EL & BA)", "Evaluated on 42 post-2024 human mono-allelic Class II alleles across all 3 flanking modes"],
        ["mhctools", "OpenVax >= 4.53.1 (4.54.0 latest)", "GRCh38 Ensembl 115 %Rank calibration (BigMHC/CapHLA) + default Alanine terminal flank padding"],
        ["MHCflurry 2.5.45", "OpenVax 2.5.45 (flanked & no-flank)", "Class I presentation (15-aa flanks), binding affinity, and antigen processing"],
        ["MHCPrime", "Conformer-Transformer Class I", "Flank-blind human HLA Class I eluted-ligand presentation & native %Rank"],
        ["BigMHC EL & CapHLA EL", "Calibrated via mhctools >= 4.52.13", "Class I eluted-ligand models calibrated on 10k GRCh38 Ensembl 115 reference peptides/allele"],
        ["HLApollo", "Genentech Class I (10-aa flanks)", "Non-commercial full-MHC Transformer with 10-aa N/C flanking context"],
        ["Pepsickle 0.1.3 & NetCleave", "Human proteasome cleavage models", "C-terminal, N+C-terminal, and internal cleavage probabilities"],
        ["NetMHCstabpan 1.0a", "DTU 1.0a (Darwin) / 1.0b (Linux)", "Class I peptide-MHC complex half-life stability (Section 11 exploratory audit)"],
        ["orfdata SimpleTE v3 & RiboNN", "orfdata 0.85.1+ / RiboNN", "CPU translation efficiency regression (human & pan-mammalian joint) vs. neural TE"],
    ]
    add_table(
        "Table 3. Exact Predictor Minor and Patch Versions Tracked in This Benchmark",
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
        "Exactly four alleles triggered this rule (Table 4, Figure 1): COLO829 HLA-B*08:01 (1.17% vs. 22.32% for sister HLA-B*40:02) and HLA-C*07:06 (1.20% vs. 12.94% for HLA-C*03:04), PER403 HLA-B*08:01 (0.21% vs. 7.36% for HLA-A*02:01), and 10-15 HLA-B*27:02 (0.39% vs. 9.77% for HLA-A*02:01, and 3.5-fold lower than both HLA-C alleles). Crucially, HCC1395 expresses the exact same HLA-B*08:01 allele at 13.43% recovery (40.7% of all HCC1395 ligands), ruling out predictor error or W6/32 antibody bias. Standard genomic LOHHLA calling on COLO829 returned INSUFFICIENT_DATA for HLA-B*08:01 (p = 0.91) and p = 0.58 for HLA-C*07, showing that comparing predicted strong binders against observed MS hits uncovers functional HLA loss missed by sequencing callers."
    )
    add_p(
        "From Section 4 onward, these four functionally lost alleles are masked to non-binder values across all predictors while keeping 100% of candidate rows intact so positive prevalence is never inflated. On COLO829 somatic mutations, predictions are re-aggregated strictly over the three active alleles (HLA-A*01:01, HLA-B*40:02, and HLA-C*03:04); all five MS-confirmed COLO829 neoantigens bind HLA-B*40:02 or HLA-A*01:01. Section 10 further verifies that masking lost germline best alleles matches full per-allele active runner-up re-aggregation to within 0.001 AUPRC."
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
        "Table 4. Per-Allele Top-0.1% Strong-Binder Recovery (TPM >= 10) and Functional HLA Loss Audit Across All Six Cell Lines",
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
        f"In reality, MS Bioworks Orbitrap Astral shows cleaner discrimination than Biognosys (AUROC {nut_msb_auc_lo:.3f}–{nut_msb_auc_hi:.3f} vs. {val_auc_lo:.3f}–{val_auc_hi:.3f}; Table 5). The raw AUPRC reversal is a 3.4-fold positive base-rate (prevalence) illusion: COLO829 ({cro_colo['prevalence_pct']:.2f}% prevalence) and HCC1395 ({cro_hcc['prevalence_pct']:.2f}%) yield over three times as many identifications per proteome as NUT MS Bioworks ({nut_msb_prev_lo:.2f}%–{nut_msb_prev_hi:.2f}%, mean {nut_msb_prev_mean:.2f}%). Reweighting every cell line analytically to a matched 0.25% reference prevalence restores the true signal-to-noise ordering, placing NUT MS Bioworks Astral (@0.25% AUPRC {nut_msb_ap25_lo:.3f}–{nut_msb_ap25_hi:.3f}) well above COLO829 ({cro_colo['loh_auprc_025']:.3f} active alleles, {cro_colo['germline_auprc_025']:.3f} germline) and HCC1395 ({cro_hcc['loh_auprc_025']:.3f}; Figure 2A)."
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
        "Table 5. Cross-Provider Quality Control: Prevalence Base-Rate Illusion, Full-Tryptic Carryover, and Active-Allele Impact",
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
        f"To confirm that modern eluted-ligand predictors are not simply memorizing public cancer immunopeptidomes, we evaluated pure sequence AUROC strictly within identical (gene, peptide length) strata with zero RNA across all 11.1 million candidate evaluations (Figure 3). Every modern eluted-ligand model scored higher on our completely unpublished MS Bioworks NUT carcinoma cohort (HLApollo {lk_ap['nut_astral_seq_auroc']:.4f}, MHCPrime {lk_mp['nut_astral_seq_auroc']:.4f}, MHCflurry 2.5.45 Flanked {lk_mf['nut_astral_seq_auroc']:.4f}) than on COLO829/HCC1395 ({lk_ap['val_bgs_seq_auroc']:.4f}, {lk_mp['val_bgs_seq_auroc']:.4f}, and {lk_mf['val_bgs_seq_auroc']:.4f}), compared with {lk_nmp_ba['nut_astral_seq_auroc']:.4f} for NetMHCpan 4.2c BA and {lk_nmp_el['nut_astral_seq_auroc']:.4f} for NetMHCpan 4.2c EL. Conditioned on strong in-vitro binders (NetMHCpan 4.2c BA <= 0.50%, TPM >= 1), MS detection depleted Cysteine ({cys_lo:.2f}x–{cys_hi:.2f}x), highly hydrophilic peptides (grand average of hydropathy, GRAVY < -1.5; {gr_lo:.2f}x–{gr_hi:.2f}x), and Methionine ({met_lo:.2f}x–{met_hi:.2f}x; Table 6), while Isoleucine/Leucine proteome collisions affected at most 0.5% of identifications."
    )

    chem_tbl = [
        [r["cohort"], f"{r['cys_rel_rate']:.2f}x", f"{r['met_rel_rate']:.2f}x", f"{r['gravy_lt_m15_rel_rate']:.2f}x", f"{r['p1_rk_rel_rate']:.2f}x", f"{r['il_ambiguous_hits_pct']:.1f}%"]
        for r in cb
    ]
    add_table(
        "Table 6. Mass Spectrometry Physicochemical Detection Bias (Conditioned on NetMHCpan 4.2c BA <= 0.50%, TPM >= 1) and I/L Ambiguity",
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
        "Four functionally lost HLA alleles are detected and masked across Sections 4–11 while preserving full candidate counts. Biognosys uses no NetMHCpan pre-filter (raw AUPRC differences stem from a 3.4-fold prevalence gap, and 2023 tryptic carryover was fixed by 2026), deep eluted-ligand models show zero memorization leakage, and Cysteine depletion is universal across MS workflows.",
    )

    # ==================================================================
    # 4. EXPERIMENT 1: SCORE TRANSFORMATION & ABUNDANCE COUPLING
    # ==================================================================
    add_h1("sec4")
    add_p(
        "With the four lost alleles masked, we ran Discovery optimization exclusively on the four NUT carcinoma cell lines, tracking mean Discovery AUPRC (the unweighted average AUPRC across NUT MS Bioworks whole proteome, NUT Biognosys whole proteome, and NUT MS Bioworks CTAs) alongside Spearman rank correlation against targeted PRM copy numbers per cell (PRM rho). First, we asked how peptide-MHC outputs should be transformed, combined across models, and multiplied by transcript abundance."
    )
    add_p(
        "Score transformation dominated early performance (Table 7, Figure 4). Placing raw MHCflurry 2.5.45 probabilities into the Vaxrank formula (raw probability multiplied by square-root TPM) squeezed strong binders into [0.95, 0.999] and caused NUT MS Bioworks AUPRC to drop below in-vitro NetMHCpan 4.2c BA (0.0187 vs. 0.0219). Converting those exact same predictions to inverse percentile rank, 1/(%Rank + 0.01), with an HLA-C weight of 0.50 and concave log2(1 + Abundance) raised standalone MHCflurry Flanked more than eightfold on NUT MS Bioworks (0.1572, mean Discovery AUPRC 0.2209). Across models, multiplicative geometric mean of inverse percentile ranks beat linear probability summation, arithmetic mean, and harmonic mean because it suppresses single-model false positives. Coupling presentation with concave log2(1 + Abundance) beat linear (1 + Abundance), square-root scaling, and Hill saturation across both mean Discovery AUPRC and PRM correlation (rho = +0.488)."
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
        "Table 7. Experiment 1 (Discovery Only): Score Transformation, Combination Algebra, and Abundance Coupling",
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
        "Next, we fixed seven peptide-MHC anchors (from zero MHC and in-vitro binding affinity through standalone eluted-ligand models and the 50/50 ensemble) and evaluated twelve abundance representations (Table 8, Figures 5 and 6). We tested how much matched RNA adds, whether summing expression across all coding transcripts that encode a peptide (Peptide TPM) improves upon bulk gene TPM, and whether SimpleTE v3 (a lightweight CPU translation efficiency regression model in our orfdata package, available in both human and joint human+mouse versions) matches the neural RiboNN model."
    )
    add_p(
        "Matched tumor RNA delivered a 2- to 4-fold AUPRC jump on every predictor. Notably, linear (1 + TPM) scaling slightly raised AUROC while cutting AUPRC roughly in half (0.094 vs. 0.221 on the 50/50 ensemble), demonstrating why AUROC alone is unreliable on imbalanced whole proteomes. Across every anchor, zero-GPU orfdata SimpleTE v3 matched GPU-trained RiboNN to three decimal places, adding +0.001 to +0.003 with matched RNA and +0.008 to +0.016 when RNA-seq is unavailable."
    )

    ab_labels = e2["abund_labels"]
    akeys = ["zero_mhc", "nmp42_ba", "nmp42_el", "mf_ba", "mf_noflank", "mf_flank", "os_ens"]
    t8_rows = []
    for idx, ab_lbl in enumerate(ab_labels):
        row = [ab_lbl]
        for ak in akeys:
            rec = e2["anchors"][ak]["rows"][idx]
            row.append("-" if rec["nut_astral_auprc"] is None else f"{rec['nut_astral_auprc']:.3f} / {rec['nut_astral_auroc']:.3f}")
        t8_rows.append(row)
    add_table(
        "Table 8. Experiment 2 (Discovery Only): Seven-Anchor by Twelve-Abundance Matrix (NUT MS Bioworks AUPRC / AUROC)",
        ["Abundance Representation", "Zero MHC", "NetMHCpan 4.2c BA", "NetMHCpan 4.2c EL", "MHCflurry BA", "MHCflurry No-Flank", "MHCflurry Flanked", "50/50 Ensemble"],
        t8_rows,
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
        "With score algebra and abundance fixed, we evaluated thirteen antigen processing predictors covering proteasomal cleavage (Pepsickle 0.1.3 human models and NetCleave Class I), TAP peptide transport (DeepTAP and HumanTAPSMM), ERAP1 aminopeptidase trimming (ERAMER), Cathepsin L, Nardilysin internal dibasic cleavage, and MHCflurry 2.5.45 Processing across exponent weights beta in {0.05, 0.15, 0.25, 0.50, 0.75, 1.00} on both flank-blind and flanked baselines (Table 9, Figures 7 and 8)."
    )
    add_p(
        f"Antigen processing split cleanly into two regimes. On flank-blind baselines such as MHCPrime (baseline mean Discovery AUPRC {p_prime_base['discovery_composite']:.4f}), adding MHCflurry 2.5.45 Processing at beta = {p_prime['mf_flank_proc']['selected_beta']:.2f} yielded a major jump (+{p_prime['mf_flank_proc']['delta_comp']:.4f}, raising NUT MS Bioworks from {p_prime_base['nut_astral_auprc']:.4f} to {p_prime['mf_flank_proc']['nut_astral_auprc']:.4f}), followed by Pepsickle C-terminal cleavage (+{p_prime['pep_human_cterm']['delta_comp']:.4f}). On the flanked 50/50 ensemble (baseline {p_ens_base['discovery_composite']:.4f}), orthogonal Pepsickle N+C cleavage at beta = {lb['pepsickle_nc_beta']:.2f} added {p_ens['pep_human_nterm_cterm']['delta_comp']:+.4f}, whereas re-adding MHCflurry 2.5.45 Processing at beta = {lb['mf_proc_on_ens_beta']:.2f} scored {p_ens['mf_flank_proc']['delta_comp']:+.4f} on Discovery even though it is already embedded inside MHCflurry 2.5.45 Flanked. DeepTAP, HumanTAPSMM, ERAMER, and Cathepsin L were neutral or negative."
    )

    t9_rows = []
    for r_e in e3["mf50_prime50"]["rows"]:
        col = r_e["col"]
        r_p = p_prime[col]
        t9_rows.append([
            PROC_DISPLAY_MAP.get(r_e["name"], r_e["name"]),
            f"{r_p['selected_beta']:.2f}", f"{r_p['discovery_composite']:.4f} ({r_p['delta_comp']:+.4f})",
            f"{r_e['selected_beta']:.2f}", f"{r_e['nut_astral_auprc']:.4f}", f"{r_e['discovery_composite']:.4f} ({r_e['delta_comp']:+.4f})",
        ])
    add_table(
        "Table 9. Experiment 3 (Discovery Only): All Thirteen Antigen Processing Predictors on Flank-Blind MHCPrime vs. Flanked 50/50 Ensemble",
        ["Antigen Processing Predictor", "beta (MHCPrime)", "MHCPrime Mean Discovery", "beta (50/50)", "50/50 MS Bioworks", "50/50 Mean Discovery"],
        t9_rows,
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
    # 7. EXPERIMENT 4: ELEVEN-MODEL FACTORIAL & ENSEMBLING
    # ==================================================================
    add_h1("sec7")
    add_p(
        f"We next benchmarked all {len(e4['factorial'])} Class I peptide-MHC configurations individually across four feature sets (Figure 9), across all pairwise 50/50 geometric means (Figure 10), and through stepwise forward selection on mean Discovery AUPRC (Figure 11). Standalone accuracy tracked model capacity and flanking context cleanly, ascending from in-vitro binding affinity through CapHLA EL, NetMHCpan 4.2c EL (No-Flank), NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad), NetMHCpan 4.2c EL (3-aa Flanks, Alanine-Pad), BigMHC EL, MHCflurry 2.5.45 No-Flank, MHCPrime, HLApollo (leading MS Bioworks at 0.180), and MHCflurry 2.5.45 Flanked (leading mean Discovery AUPRC at 0.221)."
    )
    add_p(
        f"Pairwise synergy peaked whenever structurally distinct architectures were combined: pairing the flanked convolutional network MHCflurry 2.5.45 with the flank-blind Conformer-Transformer MHCPrime raised mean Discovery AUPRC to {e4['greedy_tracks']['open_source'][1]['discovery_composite']:.4f}, beating asymmetric splits. Forward selection restricted strictly to open-source predictors peaked by adding calibrated BigMHC EL ({os_greedy_pretty}, mean Discovery AUPRC {os_step5_c:.4f}), whereas allowing non-commercial HLApollo peaked at {all_greedy_pretty} ({all_step3_c:.4f}). Notice also how enabling Alanine-padded 3-aa flanks lifts both NetMHCpan 4.2c EL ({c1_42c_el_nf['discovery_composite']:.3f} to {c1_42c_el_ta['discovery_composite']:.3f}) and NetMHCpan 4.2f EL ({c1_42f_el_nf['discovery_composite']:.3f} to {c1_42f_el_ta['discovery_composite']:.3f}) across standalone and pairwise cells (detailed across Discovery, Validation, Somatic, and Class II in Section 10)."
    )
    add_fig(
        "fig09_pmhc_factorial_9models.png",
        "Figure 9",
        f"Eleven-model peptide-MHC comparison across zero-RNA, abundance, Pepsickle N+C (beta = {lb['pepsickle_nc_beta']:.2f}), and MHCflurry 2.5.45 Processing (beta = {lb['mf_proc_on_mhcprime_beta']:.2f}) on Discovery (flanked NetMHCpan 4.2c and 4.2f use Alanine terminal padding).",
    )
    add_fig(
        "fig10_pairwise_synergy_matrix.png",
        "Figure 10",
        "Eleven-by-eleven pairwise peptide-MHC synergy matrix (50/50 geometric mean of inverse percentile rank on mean Discovery AUPRC).",
        max_h_in=7.2,
    )
    add_fig(
        "fig11_greedy_selection_trajectory.png",
        "Figure 11",
        "Stepwise forward selection trajectory across All-Predictors, Open-Source Only, and Pan-Mammalian tracks on Discovery.",
    )
    add_takeaway(
        "Experiment 4 takeaway",
        f"Cross-architecture pairing accounts for nearly all ensemble gain. We freeze five candidate ensembles on Discovery for held-out testing in Section 9: MHCflurry + MHCPrime (50/50), {os_greedy_pretty}, MHCflurry + MHCPrime + NetMHCpan 4.2f Alanine-Flanked (33/33/33), equal MHCflurry + MHCPrime + HLApollo (33/33/33), and Pan-Mammalian (comparing NetMHCpan 4.2c No-Flank vs. NetMHCpan 4.2f Alanine-Flanked with SimpleTE Joint).",
    )

    # ==================================================================
    # 8. EXPERIMENT 5: CYSTEINE REPRESENTATION AUDIT & RESCUE
    # ==================================================================
    add_h1("sec8")
    add_p(
        f"Because Experiment 0 revealed severe MS depletion of Cysteine ligands, we audited Cysteine selection ratios among strong in-vitro binders (NetMHCpan 4.2c BA <= 0.50%) across every predictor and rescue rule (Table 10, Figure 12). Every eluted-ligand model inherited heavy Cysteine suppression in the top 1% and top 5% (0.03x–0.32x). Crucially, flank-blind NetMHCpan 4.2c BA and 4.2f BA stayed close to unbiased ({c_nmp_ba['nut_cys_top1pct']:.2f}x top-1% and {c_nmp_ba['nut_cys_top5pct']:.2f}x top-5% on NUT; {c1_42c_ba_nf['val_cys_top1pct']:.2f}x and {c1_42c_ba_nf['val_cys_top5pct']:.2f}x on validation), whereas enabling 3-aa flanks on NetMHCpan 4.2f BA injects MS-trained flanking signal and reduces Cysteine neutrality ({c1_42f_ba_ta['val_cys_top5pct']:.2f}x on validation), and MHCflurry 2.5.45 BA showed stronger depletion ({c_mf_ba['nut_cys_top1pct']:.2f}x / {c_mf_ba['nut_cys_top5pct']:.2f}x)."
    )
    add_p(
        f"Adding a global 90/10 linear blend with MHCflurry BA lowered NUT MS Bioworks AUPRC by {c_soft['nut_astral_auprc'] - c_os_pure['nut_astral_auprc']:+.4f} ({c_os_pure['nut_astral_auprc']:.4f} to {c_soft['nut_astral_auprc']:.4f}) while failing to rescue Cysteine selection ({c_soft['nut_cys_top1pct']:.2f}x / {c_soft['nut_cys_top5pct']:.2f}x). Applying targeted Cysteine rescue strictly to Cysteine-containing peptides (50% eluted-ligand ensemble plus 50% flank-blind NetMHCpan 4.2c BA) doubled top-5% Cysteine selection on Discovery ({c_os_pure['nut_cys_top5pct']:.2f}x to {c_resc['nut_cys_top5pct']:.2f}x) while preserving NUT AUPRC ({c_resc['nut_astral_auprc']:.4f})."
    )

    t10_rows = [
        [RULE_DISPLAY_MAP.get(r["name"], _pin_nmp(r["name"])), f"{r['nut_astral_auprc']:.4f}", f"{r['discovery_composite']:.4f}", f"{r['nut_cys_top1pct']:.2f}x", f"{r['nut_cys_top5pct']:.2f}x"]
        for r in e5
    ]
    add_table(
        "Table 10. Experiment 5 (Discovery Only): Cysteine Selection Ratios (NetMHCpan 4.2c BA <= 0.50%) and Global Affinity Blend Ablation",
        ["Model / Rescue Rule", "NUT MS Bioworks", "Mean Discovery", "Cysteine Top-1%", "Cysteine Top-5%"],
        t10_rows,
        [3.52, 0.92, 0.92, 0.82, 0.82],
        compact=True,
    )
    add_fig(
        "fig12_cysteine_safety_audit.png",
        "Figure 12",
        "Cysteine selection ratios among strong in-vitro binders across flank-blind vs. flanked binding-affinity models, eluted-ligand models, global 90/10 linear blends, and targeted Cysteine rescue (Discovery).",
    )
    add_takeaway(
        "Experiment 5 takeaway",
        "We drop the counterproductive global 90/10 binding-affinity blend and isolate Cysteine protection into a targeted 50/50 flank-blind NetMHCpan 4.2c/4.2f BA rescue applied exclusively to Cysteine-containing peptides (never using flanked BA for Cysteine rescue).",
    )

    # ==================================================================
    # 9. HELD-OUT VALIDATION ON COLO829 & HCC1395
    # ==================================================================
    add_h1("sec9")
    add_p(
        f"With every transformation, weight, and rescue rule locked on the NUT carcinoma discovery cohort, we evaluated all {len(v_loh)} baselines and candidate ensembles directly without retuning on the held-out COLO829 melanoma and HCC1395 breast cancer Biognosys DIA cohort across whole proteomes, 487 CTAs, and 1,362 expressed somatic mutations (Tables 11 and 12, Figures 13 and 14)."
    )
    add_p(
        f"Every Discovery decision generalized cleanly. The two-model open-source ensemble (50% MHCflurry x 50% MHCPrime x Pepsickle) achieved {r_os['full_2line_auprc']:.3f} whole-proteome AUPRC (P@500 = {r_os['full_p500']:.1f}%), {r_os['cta_auprc']:.3f} on CTAs, and {r_os['somatic_auprc']:.3f} on somatic mutations ({r_os['somatic_t5']}/{r_os['somatic_t10']}/{r_os['somatic_t20']} top-5/10/20 recall), beating legacy Vaxrank ({r_ov1['full_2line_auprc']:.3f} full, {r_ov1['full_p500']:.1f}% P@500) by {r_os['full_2line_auprc']/max(r_ov1['full_2line_auprc'],1e-9):.1f}-fold in AUPRC and {r_os['full_p500']/max(r_ov1['full_p500'],1e-9):.1f}-fold in P@500. Adding 14% calibrated BigMHC EL (43% MHCflurry x 43% MHCPrime x 14% BigMHC EL x Pepsickle) lifted every held-out metric further, reaching {r_greedy['full_2line_auprc']:.3f} whole-proteome AUPRC (P@500 = {r_greedy['full_p500']:.1f}%), {r_greedy['cta_auprc']:.3f} on CTAs, and {r_greedy['somatic_auprc']:.3f} on somatic mutations ({r_greedy['somatic_t5']}/{r_greedy['somatic_t10']}/{r_greedy['somatic_t20']}), outperforming non-commercial HLApollo on somatic neoantigens ({r_greedy['somatic_auprc']:.3f} vs. {r_3mod['somatic_auprc']:.3f}). Adding Alanine-padded NetMHCpan 4.2f (3-aa Flanks) into the three-model ensemble (MHCflurry x MHCPrime x NetMHCpan 4.2f Alanine-Flanked x Pepsickle) reached {r_3mod_42f['full_2line_auprc']:.3f} whole-proteome AUPRC, the highest P@500 of any tested rule ({r_3mod_42f['full_p500']:.1f}%, edging HLApollo's {r_3mod['full_p500']:.1f}%), the highest CTA AUPRC ({r_3mod_42f['cta_auprc']:.3f} vs. HLApollo's {r_3mod['cta_auprc']:.3f}), and {r_3mod_42f['somatic_auprc']:.3f} on somatic mutations ({r_3mod_42f['somatic_t5']}/{r_3mod_42f['somatic_t10']}/{r_3mod_42f['somatic_t20']}). On the two-model Pan-Mammalian recipe, swapping NetMHCpan 4.2c No-Flank for Alanine-padded NetMHCpan 4.2f held validation proteome AUPRC steady ({r_pan_42c['full_2line_auprc']:.3f} vs. {r_pan_42f['full_2line_auprc']:.3f}) while lifting NUT Discovery ({r_pan_42c['discovery_composite']:.3f} to {r_pan_42f['discovery_composite']:.3f}), CTAs ({r_pan_42c['cta_auprc']:.3f} to {r_pan_42f['cta_auprc']:.3f}), and somatic Top-20 recall (8/10 to 9/10; somatic AUPRC {r_pan_42c['somatic_auprc']:.3f} vs. {r_pan_42f['somatic_auprc']:.3f})."
    )
    add_p(
        f"Both control comparisons also came out decisively. First, 50/50 plus orthogonal Pepsickle outperformed 50/50 plus MHCflurry Processing on every validation tier ({r_os['full_2line_auprc']:.3f} vs. {r_os_mfproc['full_2line_auprc']:.3f} full, {r_os['cta_auprc']:.3f} vs. {r_os_mfproc['cta_auprc']:.3f} CTAs, and {r_os['somatic_auprc']:.3f} vs. {r_os_mfproc['somatic_auprc']:.3f} somatic), confirming that re-adding MHCflurry's own processing model overfits Discovery. Second, targeted Cysteine rescue (50/50 flank-blind NetMHCpan 4.2c BA on Cysteine peptides) more than tripled top-5% Cysteine selection ({r_os['cys_top5pct']:.2f}x to {r_cys50['cys_top5pct']:.2f}x) while maintaining {r_cys50['full_2line_auprc']:.3f} whole-proteome AUPRC and {r_cys50['full_p500']:.1f}% P@500. Across all strong rules, masking COLO829's lost HLA-B*08:01/HLA-C*07:06 haplotype alone added +0.063 to +0.081 AUPRC and +15.8% to +20.4% P@500 at an identical 1.95-million-peptide denominator (Table 12)."
    )

    t11_rows = []
    for r in v_loh:
        t11_rows.append([
            RULE_DISPLAY_MAP.get(r["name"], _pin_nmp(r["name"])),
            f"{r['nut_astral_auprc']:.3f} / {r['discovery_composite']:.3f}",
            f"{r['full_2line_auprc']:.3f} ({r['full_2line_auprc_025']:.3f})",
            f"{r['full_p500']:.1f}%",
            f"{r['cta_auprc']:.3f}",
            f"{r['somatic_auprc']:.3f} ({r['somatic_t5']}/{r['somatic_t10']}/{r['somatic_t20']})",
            f"{r['cys_top1pct']:.2f} / {r['cys_top5pct']:.2f}x",
        ])
    add_table(
        "Table 11. Held-Out Validation Scoreboard (COLO829 Active 3 Alleles and HCC1395, With Matching Discovery Columns)",
        ["Ranking Rule", "NUT MS Bioworks / Mean", "Held-Out Full (@0.25%)", "P@500", "CTAs", "Somatic (Top 5/10/20)", "Cysteine 1% / 5%"],
        t11_rows,
        [2.40, 0.88, 0.90, 0.48, 0.46, 1.04, 0.84],
        compact=True,
    )

    loh_comp_names = [
        r_ov1["name"],
        r_mf_solo["name"],
        r_os["name"],
        r_greedy["name"],
        r_cys50["name"],
        r_3mod_42f["name"],
        r_3mod["name"],
        r_pan_42f["name"],
    ]
    t12_rows = []
    for nm in loh_comp_names:
        rl = v_by_name[nm]
        rg = v_germ[nm]
        t12_rows.append([
            RULE_DISPLAY_MAP.get(nm, _pin_nmp(nm)),
            f"{rg['full_colo829_auprc']:.3f} -> {rl['full_colo829_auprc']:.3f} ({rl['full_colo829_auprc']-rg['full_colo829_auprc']:+.3f})",
            f"{rg['full_colo829_auprc_025']:.3f} -> {rl['full_colo829_auprc_025']:.3f}",
            f"{rg['full_colo829_p500']:.1f}% -> {rl['full_colo829_p500']:.1f}%",
            f"{rg['cta_colo829_auprc']:.3f} -> {rl['cta_colo829_auprc']:.3f}",
            f"{rg['somatic_auprc']:.3f} -> {rl['somatic_auprc']:.3f}",
        ])
    add_table(
        "Table 12. Impact of Excluding Lost HLA Alleles on COLO829 (Germline 5 Alleles to Active 3 Alleles, Same 1.95M Candidates)",
        ["Rule", "COLO829 Raw AUPRC", "COLO829 @0.25%", "COLO829 P@500", "COLO829 CTAs", "2-Line Somatic"],
        t12_rows,
        [2.32, 1.28, 0.90, 0.96, 0.76, 0.78],
        compact=True,
    )
    add_fig(
        "fig13_blind_validation_full_and_ctas.png",
        "Figure 13",
        "Held-out validation on COLO829 and HCC1395 whole proteomes and 487 CTAs (bars show active HLA alleles; red diamonds show all germline alleles).",
        max_h_in=7.6,
    )
    add_fig(
        "fig14_blind_validation_somatic.png",
        "Figure 14",
        "Held-out validation across all 1,362 expressed somatic mutations in COLO829 (active 3 alleles) and HCC1395, annotated with mutation-level AUPRC and top-5/10/20 recall.",
        max_h_in=7.6,
    )
    add_takeaway(
        "Section 9 takeaway",
        f"Every Discovery rule holds without retuning on COLO829 and HCC1395. The three-model open-source ensemble (43% MHCflurry + 43% MHCPrime + 14% BigMHC EL + Pepsickle) leads fully open-source rules ({r_greedy['full_2line_auprc']:.3f} full, {r_greedy['somatic_auprc']:.3f} somatic), adding Alanine-padded NetMHCpan 4.2f reaches {r_3mod_42f['full_2line_auprc']:.3f} full / {r_3mod_42f['full_p500']:.1f}% P@500 / {r_3mod_42f['cta_auprc']:.3f} CTAs, adding HLApollo reaches {r_3mod['full_2line_auprc']:.3f} overall proteome accuracy, and targeted Cysteine rescue restores Cysteine selection to {r_cys50['cys_top5pct']:.2f}x at minimal precision cost.",
    )

    # ==================================================================
    # 10. MINOR-VERSION & FLANKING-CONTEXT AUDIT (CLASS I & CLASS II)
    # ==================================================================
    story.append(PageBreak())
    add_h1("sec10")
    add_p(
        "Because DTU released multiple point builds of NetMHCpan 4.2c through 4.2f and NetMHCIIpan 4.3b through 4.3k alongside expanded support for 3-amino-acid N- and C-terminal flanking context in mhctools, we ran a controlled head-to-head audit across all 11.1 million Class I proteome evaluations, 1,362 somatic mutations, and 94,952 post-2024 human mono-allelic Class II evaluations. Critically, we evaluated three exact flanking modes side by side: (1) No-Flank, (2) 3-aa Flanks using DTU's default X-padding for missing protein terminal residues, and (3) 3-aa Flanks using Alanine terminal padding (the -termAcon convention adopted as the default in mhctools >= 4.53.1)."
    )

    add_h2("10.1 Exact flank-free parity versus sharp flanking divergence")
    add_p(
        f"In a controlled 50,000-pair Linux parity audit (10,000 TC-797 peptides across 5 alleles), flank-free NetMHCpan 4.2c and NetMHCpan 4.2f were numerically identical on every single prediction (0 of 50,000 EL or BA ranks changed, maximum difference {c1_parity['4.2c_vs_4.2f_plain_el_pr']['max_abs_diff']:.4f}; intermediate release 4.2e is also byte-identical to 4.2f in both plain and flanked modes and is therefore omitted from benchmark tables). Across all six cancer cell lines, flank-free 4.2c EL and 4.2f EL matched to four decimal places ({c1_42c_el_nf['nut_astral_auprc']:.4f} vs. {c1_42f_el_nf['nut_astral_auprc']:.4f} NUT MS Bioworks; {c1_42c_el_nf['full_2line_auprc']:.4f} vs. {c1_42f_el_nf['full_2line_auprc']:.4f} held-out validation). Once 3-aa flanking context was turned on, however, {c1_parity['4.2c_vs_4.2f_flank_el_pr']['pct_changed']:.2f}% of Class I EL ranks diverged between 4.2c and 4.2f (median shift {c1_parity['4.2c_vs_4.2f_flank_el_pr']['median_abs_diff']:.3f}%, maximum shift {c1_parity['4.2c_vs_4.2f_flank_el_pr']['max_abs_diff']:.2f}%)."
    )
    add_p(
        f"Class II exhibited the exact same bifurcation across 94,952 post-2024 human mono-allelic evaluations (42 HLA-DR/DQ/DP alleles): NetMHCIIpan 4.3b and 4.3h were byte-identical in both plain and flanked modes ({c2_shifts['4.3b_vs_4.3h_plain_el_pr']['pct_changed']:.2f}% changed), and flank-free 4.3k matched 4.3h with a 0.0000 median difference (identical {c2_43k_nf['auprc']:.4f} AUPRC and {c2_43k_nf['auroc']:.4f} AUROC). Enabling 3-aa flanks shifted {c2_shifts['4.3h_vs_4.3k_flank_el_pr']['pct_changed']:.2f}% of ranks between 4.3h and 4.3k (median shift {c2_shifts['4.3h_vs_4.3k_flank_el_pr']['median_abs_diff']:.2f}%, maximum shift {c2_shifts['4.3h_vs_4.3k_flank_el_pr']['max_abs_diff']:.2f}%)."
    )

    add_h2("10.2 Terminal X-padding false-positive flood and Alanine (-termAcon) resolution")
    add_p(
        f"Evaluating real full-proteome sequences uncovered a severe, previously undocumented artifact under DTU's default X-padding for protein termini. Although only 1.27%–1.95% of Class I proteome candidates (and 7.15%–15.89% of somatic mutant peptides, enriched for frameshift and stop-gain tails) sit within two residues of a protein N- or C-terminus, padding those missing terminal positions with X causes NetMHCpan 4.2c and 4.2f to emit extreme false-positive eluted-ligand scores for protein C-terminal peptides. Under DTU X-padding, protein C-terminal peptides accounted for {c1_42c_el_xp['val_fp500_short_c_pct']:.1f}% of all Top-500 validation false positives in NetMHCpan 4.2c EL and {c1_42f_el_xp['val_fp500_short_c_pct']:.1f}% in NetMHCpan 4.2f EL (versus {c1_42c_el_nf['val_fp500_short_c_pct']:.1f}% without flanks). This artifact dragged validation P@500 below flank-free NetMHCpan ({c1_42c_el_xp['full_p500']:.1f}% and {c1_42f_el_xp['full_p500']:.1f}% vs. {c1_42c_el_nf['full_p500']:.1f}% plain) and crashed somatic neoantigen AUPRC from {c1_42c_el_nf['somatic_auprc']:.3f} to {c1_42c_el_xp['somatic_auprc']:.3f} (4.2c) and {c1_42f_el_xp['somatic_auprc']:.3f} (4.2f; Table 13, Figure 15)."
    )
    add_p(
        f"Switching those exact ~1.3%–2.0% terminal rows to Alanine padding (mhctools >= 4.53.1 default, leaving all ~98.5% full 3+3 interior flanks untouched and verified to 0.000000 Darwin-vs-Linux numerical parity) proved an unqualified win for both Class I builds. C-terminal false positives in Top-500 dropped from {c1_42f_el_xp['val_fp500_short_c_pct']:.1f}% to {c1_42f_el_ta['val_fp500_short_c_pct']:.1f}% in NetMHCpan 4.2f EL (and from {c1_42c_el_xp['val_fp500_short_c_pct']:.1f}% to {c1_42c_el_ta['val_fp500_short_c_pct']:.1f}% in 4.2c EL). Both builds jumped from {c1_42c_el_nf['full_2line_auprc']:.3f} (plain) to {c1_42f_el_ta['full_2line_auprc']:.3f}–{c1_42c_el_ta['full_2line_auprc']:.3f} held-out validation AUPRC ({c1_42f_el_ta['full_p500']:.1f}%–{c1_42c_el_ta['full_p500']:.1f}% P@500) and {c1_42f_el_ta['cta_auprc']:.3f} CTAs. Comparing the two builds under Alanine padding, 4.2c edged 4.2f slightly on NUT Discovery ({c1_42c_el_ta['nut_astral_auprc']:.3f}/{c1_42c_el_ta['discovery_composite']:.3f} vs. {c1_42f_el_ta['nut_astral_auprc']:.3f}/{c1_42f_el_ta['discovery_composite']:.3f}), whereas 4.2f clearly outperformed 4.2c on somatic neoantigens ({c1_42f_el_ta['somatic_auprc']:.3f} [{c1_42f_el_ta['somatic_t5']}/{c1_42f_el_ta['somatic_t10']}/{c1_42f_el_ta['somatic_t20']}] vs. {c1_42c_el_ta['somatic_auprc']:.3f} [{c1_42c_el_ta['somatic_t5']}/{c1_42c_el_ta['somatic_t10']}/{c1_42c_el_ta['somatic_t20']}]), flanked BA ({c1_42f_ba_ta['somatic_auprc']:.3f} vs. 0.288 somatic; {c1_42f_ba_ta['cta_auprc']:.3f} vs. 0.174 CTAs), and lower residual C-terminal FP rate ({c1_42f_el_ta['val_fp500_short_c_pct']:.1f}% vs. {c1_42c_el_ta['val_fp500_short_c_pct']:.1f}%). Exact active-allele runner-up re-aggregation ({c1_42f_el_act['full_2line_auprc']:.4f} validation AUPRC, {c1_42f_el_act['full_p500']:.1f}% P@500) matched masked germline best ({c1_42f_el_ta['full_2line_auprc']:.4f}, {c1_42f_el_ta['full_p500']:.1f}%) to within 0.0004 AUPRC."
    )
    add_p(
        f"In MHC Class II (Table 14, Figure 16), the terminal-padding analysis uncovered a biologically distinct version-by-padding split between NetMHCIIpan 4.3b/4.3h and 4.3k. Unlike Class I, protein-terminal Class II peptides (2,340 of 94,952 rows, 2.46%) are fourfold enriched for genuine MS ligands (33.5% positive rate vs. 8.5% for interior peptides) because endosomal cathepsins readily liberate epitopes at pre-existing protein ends. On interior peptides carrying full 3+3 flanks (97.5% of the cohort), NetMHCIIpan 4.3k strictly outperformed 4.3b/4.3h ({c2_43k_ta['interior_auprc']:.4f} vs. {c2_43h_ta['interior_auprc']:.4f} interior AUPRC). On terminal rows, however, 4.3h and 4.3k respond oppositely to X- versus Alanine-padding (confirmed exact to FASTA -termAcon output). In NetMHCIIpan 4.3k, X acts as an aggressive protein-terminus booster: under DTU X-padding, 4.3k captures 80.9% of genuine terminal ligands at <=2% rank (AUROC {c2_43k_xp['auroc']:.4f}, R@10% {c2_43k_xp['recall_top10pct']:.1f}%), but simultaneously inflates 36.0% of terminal decoys to <=2% rank, flooding Top-1% false positives ({c2_43k_xp['fp_top1_terminal_pct']:.1f}% terminal FPs; e.g., C-terminal decoy AAYQKVVAGVANALAHKYH jumps from 5.74% in 4.3h to 0.02% in 4.3k), dragging Top-1% precision down to {c2_43k_xp['precision_top1pct']:.1f}% and HLA-DQ AUPRC down to {c2_43k_xp['by_locus']['HLA-DQ']['auprc']:.4f}. Switching 4.3k to Alanine padding completely eliminates Top-1% terminal FPs ({c2_43k_ta['fp_top1_terminal_pct']:.1f}%), restores P@1% to {c2_43k_ta['precision_top1pct']:.1f}%, and yields the top HLA-DQ ({c2_43k_ta['by_locus']['HLA-DQ']['auprc']:.4f}) and HLA-DP ({c2_43k_ta['by_locus']['HLA-DP']['auprc']:.4f}) AUPRC across all configurations, at the trade-off of under-scoring genuine terminal HLA-DR ligands ({c2_43k_xp['by_locus']['HLA-DR']['auprc']:.4f} to {c2_43k_ta['by_locus']['HLA-DR']['auprc']:.4f}, overall {c2_43k_xp['auprc']:.4f} to {c2_43k_ta['auprc']:.4f}). Conversely, in NetMHCIIpan 4.3b/4.3h, Alanine padding selectively rewards terminal ligands without inflating decoys (35.8% terminal positives vs. 7.1% decoys at <=2% rank), producing the highest overall Class II AUPRC ({c2_43h_ta['auprc']:.4f}) and Top-1% precision ({c2_43h_ta['precision_top1pct']:.1f}%, {c2_43h_ta['fp_top1_terminal_pct']:.1f}% terminal FPs)."
    )

    add_h2("10.3 Binding-affinity flanking caution (Cysteine neutrality)")
    add_p(
        f"Enabling 3-aa flanks on NetMHCpan 4.2f BA (-BA -context with Alanine padding) raises raw BA accuracy substantially ({c1_42f_ba_nf['nut_astral_auprc']:.3f} to {c1_42f_ba_ta['nut_astral_auprc']:.3f} NUT MS Bioworks; {c1_42f_ba_nf['full_2line_auprc']:.3f} to {c1_42f_ba_ta['full_2line_auprc']:.3f} held-out validation) because DTU's context encoder mixes MS-trained flanking processing signal into the BA output. However, that same MS flanking signal erodes Cysteine neutrality ({c1_42f_ba_nf['val_cys_top5pct']:.2f}x flank-free vs. {c1_42f_ba_ta['val_cys_top5pct']:.2f}x with 3-aa flanks on validation). Production pipelines should therefore use Alanine-padded 3-aa flanks for NetMHCpan 4.2f EL and NetMHCIIpan 4.3k EL, while keeping flank-free NetMHCpan 4.2c/4.2f BA for Cysteine-neutral rescue."
    )

    t13_rows = []
    t13_hi = set()
    t13_good = set()
    for idx, r in enumerate(e8["class1_head_to_head"]):
        if r["val_fp500_short_c_pct"] >= 20.0:
            t13_hi.add(idx)
        if "4.2f EL (3-aa Flanks, Alanine-Pad)" in r["name"]:
            t13_good.add(idx)
        t13_rows.append([
            r["name"],
            f"{r['nut_astral_auprc']:.3f} / {r['discovery_composite']:.3f}",
            f"{r['full_2line_auprc']:.3f} ({r['full_2line_auprc_025']:.3f})",
            f"{r['full_p500']:.1f}%",
            f"{r['val_fp500_short_c_pct']:.1f}%",
            f"{r['cta_auprc']:.3f}",
            f"{r['somatic_auprc']:.3f} ({r['somatic_t5']}/{r['somatic_t10']}/{r['somatic_t20']})",
            f"{r['val_cys_top5pct']:.2f}x",
        ])
    add_table(
        "Table 13. Class I Minor-Version and Flanking Audit: NetMHCpan 4.2c vs. 4.2f Across No-Flank, DTU X-Padding, and Alanine Padding",
        ["NetMHCpan Configuration", "NUT MS Bio / Mean", "Held-Out (@0.25%)", "P@500", "C-Term FP%", "CTAs", "Somatic (5/10/20)", "Cys 5%"],
        t13_rows,
        [2.12, 0.84, 0.86, 0.46, 0.54, 0.44, 1.18, 0.56],
        highlight_rows=t13_hi,
        good_rows=t13_good,
        compact=True,
    )
    add_fig(
        "fig17_netmhcpan_42c_vs_42f_flanks.png",
        "Figure 15",
        "Class I NetMHCpan 4.2c vs. 4.2f across No-Flank, DTU default X-padding, and mhctools >= 4.53.1 Alanine terminal padding, annotated with held-out P@500 and the fraction of Top-500 false positives at protein C-termini.",
        max_h_in=7.4,
    )

    t14_rows = []
    t14_hi = set()
    t14_good = set()
    for idx, r in enumerate(c2["models"]):
        if " EL " not in r["name"]:
            continue
        ridx = len(t14_rows)
        if r["fp_top1_terminal_pct"] >= 25.0:
            t14_hi.add(ridx)
        if ("4.3h EL (3-aa Flanks, Alanine-Pad)" in r["name"]) or ("4.3k EL (3-aa Flanks, Alanine-Pad)" in r["name"]):
            t14_good.add(ridx)
        t14_rows.append([
            r["name"],
            f"{r['auprc']:.4f} ({r['interior_auprc']:.4f})",
            f"{r['auroc']:.4f}",
            f"{r['precision_top1pct']:.1f}%",
            f"{r['fp_top1_terminal_pct']:.1f}%",
            f"{r['by_locus']['HLA-DR']['auprc']:.4f}",
            f"{r['by_locus']['HLA-DQ']['auprc']:.4f}",
            f"{r['by_locus']['HLA-DP']['auprc']:.4f}",
        ])
    add_table(
        "Table 14. Class II Minor-Version and Flanking Audit: NetMHCIIpan 4.3b, 4.3h, and 4.3k on 42 Post-2024 Human Mono-Allelic Alleles (94,952 Rows)",
        ["NetMHCIIpan EL Configuration", "All (Interior)", "AUROC", "P@1%", "Term FP%", "HLA-DR", "HLA-DQ", "HLA-DP"],
        t14_rows,
        [2.24, 1.00, 0.56, 0.50, 0.58, 0.70, 0.71, 0.71],
        highlight_rows=t14_hi,
        good_rows=t14_good,
        compact=True,
    )
    add_fig(
        "fig18_netmhciipan_43_versions_flanks.png",
        "Figure 16",
        "Class II NetMHCIIpan 4.3b, 4.3h, and 4.3k across No-Flank, DTU default X-padding, and Alanine terminal padding on 42 post-2024 human mono-allelic alleles, showing Overall, HLA-DR, HLA-DQ, and HLA-DP AUPRC alongside Top-1% precision and terminal false-positive share.",
        max_h_in=7.0,
    )
    add_takeaway(
        "Section 10 takeaway",
        f"For Class I, always run NetMHCpan 4.2f (or 4.2c) WITH 3-aa flanks AND Alanine terminal padding (mhctools >= 4.53.1 default), never DTU X-padding: it eliminates the 34%–50% C-terminal Top-500 FP flood and lifts NetMHCpan 4.2f EL to {c1_42f_el_ta['full_2line_auprc']:.3f} validation AUPRC ({c1_42f_el_ta['full_p500']:.1f}% P@500) and {c1_42f_el_ta['somatic_auprc']:.3f} somatic AUPRC (while keeping flank-free BA strictly for Cysteine rescue). For Class II, NetMHCIIpan 4.3k leads on all interior peptides ({c2_43k_ta['interior_auprc']:.4f} vs. {c2_43h_ta['interior_auprc']:.4f}) and Alanine padding protects Top-1% precision ({c2_43k_ta['precision_top1pct']:.1f}%, 0.0% terminal FP) and HLA-DQ/DP ({c2_43k_ta['by_locus']['HLA-DQ']['auprc']:.4f}/{c2_43k_ta['by_locus']['HLA-DP']['auprc']:.4f}), while terminal-enriched Class II HLA-DR studies should track terminal-padding behavior explicitly.",
    )

    # ==================================================================
    # 11. MECHANISTIC ANTIGEN PROCESSING CASCADES VS. MS-TRAINED MODELS
    # ==================================================================
    add_h1("sec11")
    add_p(
        "After completing the held-out Section 9 evaluation and DTU minor-version audit, we ran an exploratory mechanistic study asking how closely a stepwise biochemical cascade (mRNA to RiboNN plus Bekker-Jensen baseline protein abundance, proteasome/TAP/ERAP processing, and three-predictor in-vitro binding affinity equilibrium partitioning with NetMHCstabpan 1.0a half-life) approaches monolithic MS-trained predictors. For a strictly fair comparison, every standalone MS-trained predictor was evaluated both with RiboNN alone and with the exact same Bekker-Jensen (w = 0.25) and HLA-A/B-gated NetMHCstabpan 1.0a half-life bundle supplied to the mechanistic cascades (Table 15, Figure 17)."
    )
    add_p(
        f"Four mechanistic lessons emerge cleanly. First, the pure zero-MS biochemical cascade achieved {m_ch0['nut_astral_auprc']:.3f} on NUT MS Bioworks and {m_ch0['full_2line_auprc']:.3f} on validation (unbiased Cysteine {m_ch0['cys_top5pct']:.2f}x). Substituting flanked MHCflurry 2.5.45 Processing (still with zero MS eluted-ligand pMHC training) matched standalone MHCflurry Flanked on COLO829/HCC1395 validation ({m_ch2_bare['full_2line_auprc']:.3f}, P@500 = {m_ch2_bare['full_p500']:.1f}% vs. {m_mf_bare['full_2line_auprc']:.3f}, P@500 = {m_mf_bare['full_p500']:.1f}%) while keeping Cysteine representation near neutral ({m_ch2['cys_top5pct']:.2f}x). Yet on cleaner NUT Astral immunopeptidomes with identical auxiliary features, deep eluted-ligand models still doubled the cascade (MHCflurry {m_mf_ap['nut_astral_auprc']:.3f}, MHCPrime {m_mp_ap['nut_astral_auprc']:.3f}, HLApollo {m_ap_ap['nut_astral_auprc']:.3f} vs. {m_ch2['nut_astral_auprc']:.3f}), isolating non-additive binding-groove epistasis beyond three-predictor affinity."
    )
    add_p(
        f"Second, normalizing ER peptide competition by the total candidate-pool sum heavily penalized whichever allele had the largest candidate pool: on NUT, HLA-A*02:01 dominated the pool and total-pool normalization collapsed NUT MS Bioworks from {m_ch2['nut_astral_auprc']:.3f} to {m_ch2_zt['nut_astral_auprc']:.3f}, whereas per-allele mean normalization remained stable across genotypes. Third, adding the Bekker-Jensen protein-abundance prior (w = 0.25) modestly raised whole-proteome P@500 ({m_os_st['full_p500']:.1f}% to {m_os_bj['full_p500']:.1f}%) and CTAs ({m_os_st['cta_auprc']:.3f} to {m_os_bj['cta_auprc']:.3f}), with a small dip on somatic variants ({m_os_st['somatic_auprc']:.3f} to {m_os_bj['somatic_auprc']:.3f}) where wild-type baseline protein turnover diverges from mutant expression. Fourth, adding even HLA-A/B-gated NetMHCstabpan 1.0a half-life degraded active-allele ensembles across every tier (MHCflurry/MHCPrime validation {m_os_bj['full_2line_auprc']:.3f} to {m_os_stab['full_2line_auprc']:.3f}, CTAs {m_os_bj['cta_auprc']:.3f} to {m_os_stab['cta_auprc']:.3f}; three-model + HLApollo validation {m_3_bj['full_2line_auprc']:.3f} to {m_3_stab['full_2line_auprc']:.3f}), reflecting both untrained HLA-C alleles and negative deltas on active HLA-B alleles such as HLA-B*18:01 ({stab_nut_b18:+.3f}; Figure 18)."
    )

    t15_rows = []
    for r in e7["models"]:
        t15_rows.append([
            MECH_DISPLAY_MAP.get(r["name"], _pin_nmp(r["name"])),
            f"{r['nut_astral_auprc']:.3f}",
            f"{r['full_2line_auprc']:.3f} ({r['full_2line_auprc_025']:.3f})",
            f"{r['full_p500']:.1f}%",
            f"{r['cta_auprc']:.3f}",
            f"{r['somatic_auprc']:.3f}",
            f"{r['prm_rho']:+.2f}",
            f"{r['cys_top5pct']:.2f}x",
        ])
    add_table(
        "Table 15. Fair Comparison of Mechanistic Antigen Processing Cascades Against MS-Trained Models and Ensembles",
        ["Model / Mechanistic Cascade", "NUT MS Bioworks", "Held-Out (@0.25%)", "P@500", "CTAs", "Somatic", "PRM rho", "Cysteine 5%"],
        t15_rows,
        [2.54, 0.72, 0.88, 0.48, 0.48, 0.54, 0.56, 0.60],
        compact=True,
    )
    add_fig(
        "fig15_mechanistic_apples_to_apples.png",
        "Figure 17",
        "Mechanistic antigen processing cascades versus MS-trained predictors with identical abundance and stability features across NUT MS Bioworks, held-out raw AUPRC, and held-out @0.25% prevalence-matched AUPRC.",
        max_h_in=7.6,
    )
    add_fig(
        "fig16_per_allele_stability_29active.png",
        "Figure 18",
        "Within-allele AUPRC change from adding NetMHCstabpan 1.0a half-life saturation across all active HLA alleles in Discovery and Validation.",
        max_h_in=7.6,
    )
    add_takeaway(
        "Section 11 takeaway",
        "Flanked processing plus three-predictor affinity equilibrium narrows half the gap between biochemical dogma and deep eluted-ligand models while preserving unbiased Cysteine selection, but groove epistasis still drives a 2-fold lead on Astral immunopeptidomes. Bekker-Jensen protein abundance is a useful optional whole-proteome prior, whereas NetMHCstabpan 1.0a half-life lowers active-allele ensembles and should remain opt-in.",
    )

    # ==================================================================
    # 12. DISCUSSION, SYNTHESIS & PRACTICAL RECOMMENDATIONS
    # ==================================================================
    story.append(PageBreak())
    add_h1("sec12")
    add_p(
        "Closing the loop against the Contents and Roadmap, Table 16 summarizes each experimental lesson alongside its locked production rule and held-out validation proof. Ordered by practical impact, the largest gains in MHC epitope prioritization come from five clean fundamentals: removing functionally silenced HLA alleles, converting neural percentile ranks to inverse ranks paired with concave logarithmic abundance, multiplying complementary neural architectures, using Alanine-padded 3-aa flanks in NetMHCpan 4.2f and NetMHCIIpan 4.3k (via mhctools >= 4.53.1), and rescuing Cysteine peptides selectively with flank-blind NetMHCpan 4.2c/4.2f BA."
    )

    recap_rows = [
        ["Exp 0 (Sec. 3)", "HLA Loss & Provider QC", "Mask alleles with <8% best A/B and <=32% locus recovery; run tryptic QC; report @0.25% AUPRC", f"COLO829 AUPRC {r_os_germ['full_colo829_auprc']:.3f} -> {r_os['full_colo829_auprc']:.3f}; P@500 {r_os_germ['full_colo829_p500']:.1f}% -> {r_os['full_colo829_p500']:.1f}%"],
        ["Exp 1 (Sec. 4)", "Score Algebra", "Use 1/(%Rank + 0.01), HLA-C 0.50, geometric mean, and concave log2(1 + Abundance)", f"Solo MHCflurry jumps {r_ov1_mf['full_2line_auprc']:.3f} -> {r_mf_solo['full_2line_auprc']:.3f} held-out AUPRC (P@500 {r_ov1_mf['full_p500']:.1f}% -> {r_mf_solo['full_p500']:.1f}%)"],
        ["Exp 2 (Sec. 5)", "RNA & Translation", "Use paralog-summed Peptide TPM x exp(0.5 x SimpleTE v3) (mutant allele TPM for variants)", "2x–4x AUPRC over zero RNA; zero-GPU orfdata SimpleTE v3 matches RiboNN to 3 decimals"],
        ["Exp 3 (Sec. 6)", "Antigen Processing", "Add Pepsickle N+C (beta = 0.15) to flanked ensembles; MHCflurry Proc only for flank-blind", f"Pepsickle beats MHCflurry Proc on validation ({r_os['full_2line_auprc']:.3f} vs. {r_os_mfproc['full_2line_auprc']:.3f}; somatic {r_os['somatic_auprc']:.3f} vs. {r_os_mfproc['somatic_auprc']:.3f})"],
        ["Exp 4 (Sec. 7)", "Peptide-MHC Ensembling", "Multiply distinct architectures: 50/50, 43/43/14 (+BigMHC EL), +4.2f Flanked, or +HLApollo", f"Open-source 3-model hits {r_greedy['full_2line_auprc']:.3f} full / {r_greedy['somatic_auprc']:.3f} somatic; +4.2f Flanked {r_3mod_42f['full_2line_auprc']:.3f}; +HLApollo {r_3mod['full_2line_auprc']:.3f}"],
        ["Exp 5 (Sec. 8)", "Cysteine Safety", "Drop 90/10 global BA blend; apply 50/50 flank-blind NetMHCpan 4.2c/4.2f BA on Cysteine peptides", f"Recovers +0.011 NUT AUPRC vs. global blend; triples Cysteine top-5% ({r_os['cys_top5pct']:.2f}x -> {r_cys50['cys_top5pct']:.2f}x)"],
        ["Section 10", "DTU Versions & Flanks", "Use NetMHCpan 4.2f & NetMHCIIpan 4.3k with 3-aa Alanine-padded flanks (mhctools >= 4.53.1)", f"Slashes C-term FP% ({c1_42f_el_xp['val_fp500_short_c_pct']:.1f}% -> {c1_42f_el_ta['val_fp500_short_c_pct']:.1f}%); 4.2f hits {c1_42f_el_ta['full_2line_auprc']:.3f} full / {c1_42f_el_ta['somatic_auprc']:.3f} somatic; 4.3k leads interior ({c2_43k_ta['interior_auprc']:.4f}) & DQ/DP"],
        ["Section 11", "Mechanistic Audit", "Keep NetMHCstabpan 1.0a half-life out of defaults; Bekker-Jensen (w = 0.25) optional", f"Bekker-Jensen lifts P@500 ({m_os_st['full_p500']:.1f}% -> {m_os_bj['full_p500']:.1f}%); half-life lowers every active-allele tier"],
    ]
    add_table(
        "Table 16. End-to-End Synthesis Linking Every Experimental Stage to Its Production Rule and Held-Out Proof",
        ["Experiment", "Dimension", "Production Rule", "Held-Out Validation Proof"],
        recap_rows,
        [0.82, 1.14, 2.52, 2.52],
    )

    story.append(PageBreak())
    add_h2("12.1 Recommended Scoring Formulas and Automated Proteome QC")
    add_p(
        f"The six recipes below implement every locked decision directly in topiary (OpenVax's epitope prediction and ranking library), mhctools (>= 4.53.1, enabling Alanine terminal flank padding by default), orfdata (v0.85+), and {PACKAGE_VERSION} (our tumor-specific antigen merging and reporting toolkit). Before ranking any proteome-wide prediction table, teams can run tsamerge proteome-report to automatically generate the per-allele HLA loss audit, full-tryptic carryover check, prevalence-matched benchmark, Cysteine bias audit, multi-page PDF, and individual 300-DPI PNG figures. For broader multi-cell-line proteome archives spanning the 37 named human cell-line haplotypes and global Class I/Class II panels described in Section 2.2, keep per-allele predictions normalized per unique (peptide, flanking context, allele) tuple and score joint multi-allele haplotype models per cell-line haplotype."
    )
    add_code("""# Recommended Topiary Scoring Recipes (Active HLA Alleles, mhctools >= 4.53.1 Alanine Flanks)
# Step 0: Run `tsamerge proteome-report` or HLA expression QC to drop lost alleles.

# Shared Concave Protein Abundance and HLA-C Locus Weight
locus_w   = 0.50 if allele.startswith("HLA-C") else 1.00
abundance = log2(1.0 + peptide_tpm * exp(0.5 * simple_te_human))  # alt_tpm for variants

# 1. Lightweight Open-Source 2-Model Ensemble (Apache 2.0 / MIT)
open_source_core = (
    locus_w
    * sqrt((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (mhcprime_pr + 0.01)))
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
)
open_source_2model = open_source_core * abundance

# 2. Best Fully Open-Source 3-Model (+BigMHC EL; Apache 2.0 / MIT, leads somatic)
open_source_3model = (
    locus_w
    * ((1.0 / (mhcflurry_pres_pr + 0.01)) ** 0.43)
    * ((1.0 / (mhcprime_pr + 0.01)) ** 0.43)
    * ((1.0 / (bigmhc_el_pr + 0.01)) ** 0.14)
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * abundance
)

# 3. Targeted Cysteine Rescue (uses flank-blind NetMHCpan 4.2c/4.2f BA)
ba_nmp = locus_w * (1.0 / (netmhcpan42f_ba_pr_no_flank + 0.01))
cysteine_rescue = (
    (0.50 * open_source_core + 0.50 * ba_nmp) if ("C" in peptide) else open_source_core
) * abundance

# 4. Three-Model Flanked (+ NetMHCpan 4.2f Alanine 3-aa flanks; leads CTAs & P@500)
three_model_netmhcpan42f = (
    locus_w
    * (
        (1.0 / (mhcflurry_pres_pr + 0.01))
        * (1.0 / (mhcprime_pr + 0.01))
        * (1.0 / (netmhcpan42f_el_pr + 0.01))
    ) ** (1 / 3)
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * abundance
)

# 5. Three-Model Equal (+ non-commercial HLApollo; highest proteome AUPRC)
three_model_hlapollo = (
    locus_w
    * (
        (1.0 / (mhcflurry_pres_pr + 0.01))
        * (1.0 / (mhcprime_pr + 0.01))
        * (1.0 / (hlapollo_pr + 0.01))
    ) ** (1 / 3)
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * abundance
)

# 6. Pan-Mammalian (mouse/dog/NHP; NetMHCpan 4.2f Alanine-flanked + SimpleTE Joint)
pan_mammalian = (
    locus_w
    * sqrt((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (netmhcpan42f_el_pr + 0.01)))
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * log2(1.0 + peptide_tpm * exp(0.5 * simple_te_joint))
)""")

    add_h2("12.2 Conclusion")
    add_p(
        f"Across {tot_rows:,} candidate Class I proteome evaluations from the human Ensembl Release 115 proteome, six cancer cell lines, three independent DIA mass spectrometry workflows, and {c2['n_rows']:,} post-2024 human mono-allelic Class II evaluations across 42 HLA-DR/DQ/DP alleles, accurate MHC epitope prioritization rests on five reproducible pillars: early detection and masking of functionally lost HLA alleles, inverse percentile rank scaling paired with concave logarithmic peptide abundance, multiplicative ensembling across complementary neural architectures (MHCflurry 2.5.45 Flanked, MHCPrime, and calibrated BigMHC EL for fully open-source pipelines, or adding Alanine-padded NetMHCpan 4.2f or HLApollo where academic licensing applies), Alanine terminal flank padding in NetMHCpan 4.2f and NetMHCIIpan 4.3k (via mhctools >= 4.53.1) to eliminate C-terminal false-positive floods, and targeted Cysteine rescue via flank-blind NetMHCpan 4.2c/4.2f BA rather than global affinity dilution."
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
            title="Full-Proteome MHC Epitope Prioritization & DTU Minor-Version Audit (Living Technical Report)",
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
        title="Full-Proteome MHC Epitope Prioritization & DTU Minor-Version Audit (Living Technical Report)",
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
