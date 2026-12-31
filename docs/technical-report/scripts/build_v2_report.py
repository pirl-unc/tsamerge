"""Build the redesigned, airy, figure-led Living Technical Report in Markdown and PDF.

Reads strictly from ``docs/technical-report/results/unified_v2_results.json`` and embeds
all 23 crisp 300-DPI single-panel PNG figures from ``docs/technical-report/figures/``.
Designed with generous whitespace (0.90 in margins, spacious typography), an uncluttered
clickable Table of Contents, gentle question-led narrative prose, compact highlight tables
in the main narrative, and complete exhaustive reference tables archived in the Appendix.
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

PACKAGE_VERSION = "tsamerge 0.7.20"
REPORT_DATE = "2026-12-31"

# Clean, calm editorial palette
INK = colors.HexColor("#0f172a")
BODY_INK = colors.HexColor("#1f2937")
NAVY_ACCENT = colors.HexColor("#1e3a8a")
TEAL_ACCENT = colors.HexColor("#0f766e")
MUTED = colors.HexColor("#475569")
SUBTLE = colors.HexColor("#64748b")
RULE_DARK = colors.HexColor("#1e293b")
RULE_MID = colors.HexColor("#94a3b8")
RULE_FAINT = colors.HexColor("#e2e8f0")
HEADER_BG = colors.HexColor("#f8fafc")
CODE_BG = colors.HexColor("#f8fafc")
LOH_TINT = colors.HexColor("#fff1f2")
AMBER_TINT = colors.HexColor("#fef9c3")
GOOD_TINT = colors.HexColor("#f0fdf4")

MARGIN_X_IN = 0.88
MARGIN_Y_IN = 0.82
TEXT_W_IN = 8.50 - 2.0 * MARGIN_X_IN  # 6.74 in airy text width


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
    "Chain 0 (0% MS Biochemical): RiboNN+BJ -> 20S+TAP+ERAP -> 3-BA Z_mean + t1/2(AB)": "Biochemical cascade (0% MS): 20S + TAP + ERAP + 3-BA + half-life",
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
    """Quiet running header and centered page number on pages 2+."""
    canvas.saveState()
    page_num = canvas.getPageNumber()
    if page_num > 1:
        y_hdr = letter[1] - 0.52 * inch
        canvas.setFont("Helvetica", 7.8)
        canvas.setFillColor(SUBTLE)
        canvas.drawString(MARGIN_X_IN * inch, y_hdr, "Full-Proteome MHC Epitope Prioritization")
        canvas.drawRightString(letter[0] - MARGIN_X_IN * inch, y_hdr, f"Living Technical Report ({PACKAGE_VERSION})")
        canvas.setStrokeColor(RULE_FAINT)
        canvas.setLineWidth(0.5)
        canvas.line(MARGIN_X_IN * inch, y_hdr - 5, letter[0] - MARGIN_X_IN * inch, y_hdr - 5)
    canvas.setFont("Helvetica", 8.2)
    canvas.setFillColor(SUBTLE)
    canvas.drawCentredString(letter[0] / 2.0, 0.48 * inch, str(page_num))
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

    c2_mt = e8["class2_multitool_head_to_head"]
    c2_mt_m = {r["name"]: r for r in c2_mt["models_matched_12_21_39alleles"]}
    c2_mt_e = {r["name"]: r for r in c2_mt["ensembles_matched"]}
    c2_mt_nov = c2_mt["novelty_audit"]
    c2_mt_st = {s["study_id"]: s for s in c2_mt["by_study"]}
    c2_mt_mer = {r["name"]: r for r in c2_mt["merops_ablation"]}
    c2_mt_un = c2_mt["prefilter_unions"]
    c2_caphla = c2_mt_m["CapHLA Class II EL (No-Flank)"]
    c2_hlaii = c2_mt_m["HLAIIPred (No-Flank)"]
    c2_deep_ala = c2_mt_m["DeepMHCIIpro 1.0.2 EL (3-aa Flanks, Alanine-Pad)"]
    c2_deep_nf = c2_mt_m["DeepMHCIIpro 1.0.2 EL (No-Flank)"]
    c2_deep_xp = c2_mt_m["DeepMHCIIpro 1.0.2 EL (3-aa Flanks, X-Pad)"]
    c2_43h_m = c2_mt_m["NetMHCIIpan 4.3h EL (3-aa Flanks, Alanine-Pad)"]
    c2_43k_m = c2_mt_m["NetMHCIIpan 4.3k EL (3-aa Flanks, Alanine-Pad)"]
    c2_mix_nf = c2_mt_m["MixMHC2pred 2.0.2 (No-Context)"]
    c2_mix_dash = c2_mt_m["MixMHC2pred 2.0.2 (3-aa Flanks, Native Dash)"]
    c2_mix_ala = c2_mt_m["MixMHC2pred 2.0.2 (3-aa Flanks, Alanine-Pad)"]
    c2_mix_xp = c2_mt_m["MixMHC2pred 2.0.2 (3-aa Flanks, X-Pad)"]
    c2_graph_nf = c2_mt_m["Graph-pMHC (No-Flank)"]
    c2_graph_nat = c2_mt_m["Graph-pMHC (3-aa Flanks, Native End Token)"]
    c2_graph_ala = c2_mt_m["Graph-pMHC (3-aa Flanks, Alanine-Pad)"]
    c2_aegis = c2_mt_m["AEGIS (No-Flank)"]
    c2_ens_top2 = c2_mt_e["CapHLA EL x HLAIIPred"]
    c2_ens_top3 = c2_mt_e["DeepMHCIIpro 1.0.2 (Alanine) x CapHLA EL x HLAIIPred"]
    c2_ens_42al = c2_mt_e["DeepMHCIIpro 1.0.2 (Alanine) x CapHLA EL"]
    c2_ens_dtu = c2_mt_e["NetMHCIIpan 4.3k (Alanine) x CapHLA EL"]
    c2_best_union = max(c2_mt_un, key=lambda u: u["positive_recall_pct"])

    nut_msb_hits = sum(r["n_noncta_hits"] for r in cro_rows if "Bioworks" in r["cro"])
    nut_cta_hits = sum(r["n_cta_hits"] for r in cro_rows if "Bioworks" in r["cro"])
    nut_bgs_hits = sum(r["n_noncta_hits"] for r in cro_rows if "2023" in r["cro"])
    val_noncta_hits = sum(r["n_noncta_hits"] for r in cro_rows if "2026" in r["cro"] and "Biognosys" in r["cro"])
    val_cta_hits = sum(r["n_cta_hits"] for r in cro_rows if "2026" in r["cro"] and "Biognosys" in r["cro"])
    tot_rows = sum(r["n_noncta_rows"] + r["n_cta_rows"] for r in cro_rows if "2023" not in r["cro"])

    m_by_name = {r["name"]: r for r in e7["models"]}
    m_ch0 = m_by_name["Chain 0 (0% MS Biochemical): RiboNN+BJ -> 20S+TAP+ERAP -> 3-BA Z_mean + t1/2(AB)"]
    m_ch2 = m_by_name["Chain 2 (Flanked Proc, Zero MS-EL pMHC): RiboNN+BJ -> MF_Proc -> 3-BA Z_mean + t1/2(AB)"]
    m_ch2_zt = m_by_name["Chain 2 (Z_tot Full ER Sum): RiboNN+BJ -> MF_Proc -> 3-BA Z_tot + t1/2(AB)"]
    m_ch2_bare = m_by_name["Chain 2 (Bare: RiboNN Only, No BJ, No t1/2)"]
    m_mf_bare = m_by_name["MHCflurry 2.5.45 Flanked x RiboNN (Bare)"]
    m_mf_ap = m_by_name["MHCflurry 2.5.45 Flanked x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)"]
    m_ap_ap = m_by_name["HLApollo (10-aa Flanks) x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)"]
    m_os_st = m_by_name["Open-Source Default (SimpleTE, Frozen Baseline)"]
    m_os_bj = m_by_name["Open-Source Default + RiboNN + Bekker-Jensen (w=0.25)"]
    m_os_stab = m_by_name["Open-Source Default + RiboNN + BJ + HLA-A/B t1/2"]

    p_prime = {r["col"]: r for r in e3["mhcprime"]["rows"]}
    p_ens = {r["col"]: r for r in e3["mf50_prime50"]["rows"]}

    best_os_greedy = max(e4["greedy_tracks"]["open_source"], key=lambda s: s["discovery_composite"])
    os_greedy_pretty = _pretty_weights(best_os_greedy["weights"])
    best_all_greedy = max(e4["greedy_tracks"]["all_predictors"], key=lambda s: s["discovery_composite"])
    all_greedy_pretty = _pretty_weights(best_all_greedy["weights"])

    e5_by_name = {r["name"]: r for r in e5}
    c_nmp_ba = e5_by_name["NetMHCpan 4.2c BA (No-Flank, In-Vitro Reference)"]
    c_os_pure = e5_by_name["Open-Source Default (50/50 + Pepsickle, No Global BA)"]
    c_soft = e5_by_name["Ablation: +10% Global MHCflurry BA Soft-OR"]
    c_resc = e5_by_name["Explicit Cysteine Rescue (50/50 NetMHCpan BA on Cys)"]

    # Logical, question-driven section sequence
    SECTIONS = [
        ("sec1", "1. Introduction"),
        ("sec2", "2. Study Design, Datasets, and HLA Haplotypes"),
        ("sec3", "3. Data Quality: Active HLA Alleles, MS Workflows, and Leakage"),
        ("sec4", "4. Score Scaling, Abundance Coupling, and Translation Efficiency"),
        ("sec5", "5. Antigen Processing Predictors Beyond Presentation"),
        ("sec6", "6. Comparing and Ensembling Peptide-MHC Architectures"),
        ("sec7", "7. Protecting Cysteine Epitopes Without Diluting Precision"),
        ("sec8", "8. Held-Out Validation on Melanoma, Breast Cancer, and Somatic Mutations"),
        ("sec9", "9. DTU Minor Versions, Flanking Context, and Seven-Tool Class II Benchmark"),
        ("sec10", "10. Mechanistic Processing Cascades Versus MS-Trained Models"),
        ("sec11", "11. Practical Scoring Recipes and Conclusions"),
        ("app", "Appendix. Complete Reference Benchmark Tables"),
    ]
    sec_title = dict(SECTIONS)

    # ------------------------------------------------------------------
    # Airy, Calm Editorial Styles
    # ------------------------------------------------------------------
    emit_md = _page_map is not None
    page_map = _page_map
    md_lines: list[str] = []
    story: list[Any] = []

    s_kicker = ParagraphStyle("Kicker", fontName="Helvetica-Bold", fontSize=8.2, leading=11.0, textColor=TEAL_ACCENT, spaceAfter=6)
    s_title = ParagraphStyle("TitleTR", fontName="Helvetica-Bold", fontSize=16.8, leading=21.2, textColor=INK, spaceAfter=6)
    s_meta = ParagraphStyle("MetaTR", fontName="Helvetica", fontSize=8.6, leading=12.0, textColor=MUTED, spaceAfter=10)
    s_abs_hdr = ParagraphStyle("AbsHdr", fontName="Helvetica-Bold", fontSize=10.0, leading=12.6, textColor=NAVY_ACCENT, spaceBefore=4, spaceAfter=4, keepWithNext=True)
    s_abs = ParagraphStyle("AbsBody", fontName="Times-Roman", fontSize=9.15, leading=11.9, textColor=BODY_INK, spaceAfter=3.6)
    s_bullet = ParagraphStyle("BulletTR", fontName="Times-Roman", fontSize=8.7, leading=11.1, textColor=BODY_INK, leftIndent=13, firstLineIndent=-9, spaceAfter=2.0)
    s_h1 = ParagraphStyle("H1TR", fontName="Helvetica-Bold", fontSize=13.0, leading=16.8, textColor=NAVY_ACCENT, spaceBefore=18, spaceAfter=6, keepWithNext=True)
    s_goal = ParagraphStyle("GoalTR", fontName="Times-Italic", fontSize=9.8, leading=14.2, textColor=TEAL_ACCENT, spaceAfter=10, keepWithNext=True)
    s_h2 = ParagraphStyle("H2TR", fontName="Helvetica-Bold", fontSize=10.6, leading=14.0, textColor=INK, spaceBefore=14, spaceAfter=5, keepWithNext=True)
    s_body = ParagraphStyle("BodyTR", fontName="Times-Roman", fontSize=10.2, leading=15.2, textColor=BODY_INK, spaceAfter=8.5)
    s_sum = ParagraphStyle("SumTR", fontName="Times-Roman", fontSize=9.8, leading=14.4, textColor=INK, spaceAfter=0)
    s_figcap = ParagraphStyle("FigCap", fontName="Times-Roman", fontSize=9.0, leading=12.8, textColor=MUTED, spaceBefore=5, spaceAfter=14)
    s_tblcap = ParagraphStyle("TblCap", fontName="Helvetica-Bold", fontSize=8.6, leading=11.8, textColor=INK, spaceBefore=8, spaceAfter=5, keepWithNext=True)
    s_toc_hdr = ParagraphStyle("TocHdr", fontName="Helvetica-Bold", fontSize=10.6, leading=14.0, textColor=NAVY_ACCENT, spaceBefore=10, spaceAfter=8, keepWithNext=True)
    s_toc_title = ParagraphStyle("TocTitle", fontName="Helvetica-Bold", fontSize=9.0, leading=12.2, textColor=NAVY_ACCENT)
    s_toc_sub = ParagraphStyle("TocSub", fontName="Times-Roman", fontSize=8.6, leading=11.6, textColor=MUTED)
    s_toc_pg = ParagraphStyle("TocPg", fontName="Helvetica-Bold", fontSize=8.6, leading=12.2, textColor=SUBTLE, alignment=2)
    s_th = ParagraphStyle("TH", fontName="Helvetica-Bold", fontSize=7.8, leading=10.2, textColor=INK)
    s_td = ParagraphStyle("TD", fontName="Helvetica", fontSize=7.7, leading=10.2, textColor=BODY_INK)
    s_th_app = ParagraphStyle("THApp", fontName="Helvetica-Bold", fontSize=7.2, leading=9.2, textColor=INK)
    s_td_app = ParagraphStyle("TDApp", fontName="Helvetica", fontSize=7.1, leading=9.2, textColor=BODY_INK)
    s_code = ParagraphStyle(
        "CodeTR",
        fontName="Courier",
        fontSize=6.1,
        leading=6.9,
        textColor=INK,
        backColor=CODE_BG,
        borderColor=RULE_FAINT,
        borderWidth=0.5,
        borderPadding=4,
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

    def add_h1(anchor: str, *, page_break: bool = False) -> None:
        if page_break:
            story.append(PageBreak())
        text = sec_title[anchor]
        if emit_md:
            md_lines.append(f"\n## {text}\n")
        p = Paragraph(f'<a name="{anchor}"/>{escape(text)}', s_h1)
        p._toc_anchor = anchor  # type: ignore[attr-defined]
        p._toc_title = text  # type: ignore[attr-defined]
        story.append(p)

    def add_goal(text: str) -> None:
        if emit_md:
            md_lines.append(f"*Goal: {text}*\n")
        story.append(Paragraph(f"Goal: {_to_rl_html(text)}", s_goal))

    def add_h2(text: str) -> None:
        if emit_md:
            md_lines.append(f"\n### {text}\n")
        story.append(Paragraph(escape(text), s_h2))

    def add_p(text: str) -> None:
        if emit_md:
            md_lines.append(f"{text}\n")
        story.append(Paragraph(_to_rl_html(text), s_body))

    def add_bullets(items: list[tuple[str, str]]) -> None:
        for lead, body in items:
            if emit_md:
                md_lines.append(f"- **{lead}:** {body}")
            story.append(Paragraph(f"&bull;&nbsp; <b>{escape(lead)}:</b> {_to_rl_html(body)}", s_bullet))
        if emit_md:
            md_lines.append("")
        story.append(Spacer(1, 0.06 * inch))

    def add_takeaway(lead: str, text: str) -> None:
        if emit_md:
            md_lines.append(f"\n> **{lead}.** {text}\n")
        tbl = Table(
            [[Paragraph(f"<b>{escape(lead)}.</b> {_to_rl_html(text)}", s_sum)]],
            colWidths=[TEXT_W_IN * inch],
        )
        tbl.setStyle(TableStyle([
            ("LINEBEFORE", (0, 0), (0, -1), 2.5, TEAL_ACCENT),
            ("LEFTPADDING", (0, 0), (-1, -1), 11.0),
            ("RIGHTPADDING", (0, 0), (-1, -1), 4.0),
            ("TOPPADDING", (0, 0), (-1, -1), 4.0),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 4.0),
        ]))
        story.append(Spacer(1, 0.06 * inch))
        story.append(tbl)
        story.append(Spacer(1, 0.16 * inch))

    def add_toc(entries: list[tuple[str, str]]) -> None:
        """Clean, uncluttered clickable Contents (Section title + 1-line guiding question + page)."""
        if emit_md:
            md_lines.append("\n## Contents\n")
            for anchor, subtitle in entries:
                title = sec_title[anchor]
                md_lines.append(f"- **[{title}](#{_md_slug(title)})** — {subtitle}")
            md_lines.append("")

        story.append(Paragraph("Contents", s_toc_hdr))
        toc_rows = []
        for anchor, subtitle in entries:
            title = sec_title[anchor]
            pg = f"p. {page_map[anchor]}" if (page_map and anchor in page_map) else "p. 00"
            cell_html = (
                f'<a href="#{anchor}" color="#1e3a8a"><b>{escape(title)}</b></a><br/>'
                f'<font name="Times-Roman" size="8.6" color="#475569">{_to_rl_html(subtitle)}</font>'
            )
            pg_html = f'<a href="#{anchor}" color="#64748b">{escape(pg)}</a>'
            toc_rows.append([Paragraph(cell_html, s_toc_title), Paragraph(pg_html, s_toc_pg)])
        t = Table(toc_rows, colWidths=_scale_widths([6.24, 0.50]))
        t.setStyle(TableStyle([
            ("LINEABOVE", (0, 0), (-1, 0), 0.9, RULE_DARK),
            ("LINEBELOW", (0, -1), (-1, -1), 0.9, RULE_DARK),
            ("LINEBELOW", (0, 0), (-1, -2), 0.25, RULE_FAINT),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 3.0),
            ("RIGHTPADDING", (0, 0), (-1, -1), 3.0),
            ("TOPPADDING", (0, 0), (-1, -1), 5.2),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 5.2),
        ]))
        story.append(t)
        story.append(Spacer(1, 0.14 * inch))

    def add_table(
        caption: str,
        headers: list[str],
        rows: list[list[str]],
        col_widths_rel: list[float],
        highlight_rows: set[int] | None = None,
        amber_rows: set[int] | None = None,
        good_rows: set[int] | None = None,
        appendix: bool = False,
    ) -> None:
        if emit_md:
            md_lines.append(f"\n**{caption}**\n")
            md_lines.append("| " + " | ".join(_md_esc(h) for h in headers) + " |")
            md_lines.append("| " + " | ".join("---" for _ in headers) + " |")
            for r in rows:
                md_lines.append("| " + " | ".join(_md_esc(c) for c in r) + " |")
            md_lines.append("")

        th_style = s_th_app if appendix else s_th
        td_style = s_td_app if appendix else s_td
        tbl_data = [[Paragraph(escape(h), th_style) for h in headers]]
        for r in rows:
            tbl_data.append([Paragraph(escape(str(c)), td_style) for c in r])
        t = Table(tbl_data, colWidths=_scale_widths(col_widths_rel), repeatRows=1)
        vpad = 2.4 if appendix else 4.2
        style_cmds: list[Any] = [
            ("BACKGROUND", (0, 0), (-1, 0), HEADER_BG),
            ("LINEABOVE", (0, 0), (-1, 0), 1.0, RULE_DARK),
            ("LINEBELOW", (0, 0), (-1, 0), 0.65, RULE_MID),
            ("LINEBELOW", (0, -1), (-1, -1), 1.0, RULE_DARK),
            ("LINEBELOW", (0, 1), (-1, -2), 0.25, RULE_FAINT),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 3.4),
            ("RIGHTPADDING", (0, 0), (-1, -1), 3.4),
            ("TOPPADDING", (0, 0), (-1, -1), vpad),
            ("BOTTOMPADDING", (0, 0), (-1, -1), vpad),
        ]
        if highlight_rows:
            for ridx in highlight_rows:
                style_cmds.append(("BACKGROUND", (0, ridx + 1), (-1, ridx + 1), LOH_TINT))
        if amber_rows:
            for ridx in amber_rows:
                style_cmds.append(("BACKGROUND", (0, ridx + 1), (-1, ridx + 1), AMBER_TINT))
        if good_rows:
            for ridx in good_rows:
                style_cmds.append(("BACKGROUND", (0, ridx + 1), (-1, ridx + 1), GOOD_TINT))
        t.setStyle(TableStyle(style_cmds))
        story.append(Paragraph(escape(caption), s_tblcap))
        story.append(t)
        story.append(Spacer(1, 0.16 * inch))

    def add_fig(filename: str, fig_label: str, caption: str, max_h_in: float = 6.2) -> None:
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
                Spacer(1, 0.08 * inch),
                img,
                Paragraph(f"<b>{escape(fig_label)} |</b> {_to_rl_html(caption)}", s_figcap),
            ]))

    def add_code(block: str) -> None:
        if emit_md:
            md_lines.append(f"\n```python\n{block.strip()}\n```\n")
        story.append(Preformatted(block.strip(), s_code))
        story.append(Spacer(1, 0.12 * inch))

    # ==================================================================
    # PAGE 1: COVER & EXECUTIVE SUMMARY (Airy, High-Level, Readable Cold)
    # ==================================================================
    add_header(
        "Living Technical Report",
        "Full-Proteome MHC Epitope Prioritization Across Six Cancer Cell Lines and Three Mass Spectrometry Workflows",
        f"Synchronized with {PACKAGE_VERSION}  |  Updated {REPORT_DATE}  |  11.1M Class I candidate evaluations + 94,952 post-2024 human Class II evaluations",
    )

    if emit_md:
        md_lines.append("\n## Summary\n")
    story.append(Paragraph("Summary", s_abs_hdr))

    for para in [
        f"Choosing which candidate peptides to put in a cancer vaccine or T-cell therapy means separating a few hundred true MHC-presented ligands from millions of background proteome sequences. Modern neural presentation predictors trained on mass spectrometry immunopeptidomics outperform classic binding-affinity models, yet plugging them directly into older ranking formulas often fails in quiet, unexpected ways.",
        f"To understand what actually drives ranking accuracy, we evaluated eleven Class I peptide-MHC configurations (including MHCflurry 2.5.45, NetMHCpan 4.2c and 4.2f, MHCPrime, BigMHC EL, CapHLA EL, and HLApollo) and thirteen antigen processing tools across {tot_rows:,} Ensembl Release 115 candidate evaluations spanning six cancer cell lines, three Data-Independent Acquisition (DIA) mass spectrometry workflows, {nut_cta_hits + val_cta_hits:,} cancer-testis antigen (CTA) ligands, 40 targeted Parallel Reaction Monitoring (PRM) copy-number measurements, and 1,362 expressed somatic mutations. To benchmark MHC Class II alongside Class I on post-2024 data, we paired this with a seven-tool Class II head-to-head across {c2['n_alleles']} human mono-allelic HLA-DR, HLA-DQ, and HLA-DP alleles ({c2['n_rows']:,} evaluations), comparing CapHLA Class II, HLAIIPred, DeepMHCIIpro 1.0.2, NetMHCIIpan 4.3h and 4.3k, MixMHC2pred 2.0.2, Graph-pMHC, AEGIS, and MEROPS endolysosomal proteases.",
    ]:
        if emit_md:
            md_lines.append(f"{para}\n")
        story.append(Paragraph(_to_rl_html(para), s_abs))

    story.append(Paragraph("Six Main Findings", s_abs_hdr))
    add_bullets([
        ("Unreported functional HLA loss is common and strongly distorts benchmarks", f"Four of 33 germline cell-line alleles sit at the ~1%–3% false-positive floor (including COLO829 HLA-B*08:01 and HLA-C*07:01, intact in DNA but transcriptionally silenced in tumor RNA and missed by genomic LOH callers), while eleven lower-abundance alleles remain active. Masking only the four lost alleles lifts COLO829 accuracy from {r_os_germ['full_colo829_auprc']:.3f} to {r_os['full_colo829_auprc']:.3f} AUPRC and P@500 from {r_os_germ['full_colo829_p500']:.1f}% to {r_os['full_colo829_p500']:.1f}%."),
        ("Probability saturation breaks legacy formulas far more than model choice", f"Raw 0–1 neural presentation probabilities cluster near 1.0, allowing abundant weak binders to swamp true top-0.01% ligands ({r_ov1_mf['full_2line_auprc']:.3f} held-out AUPRC). Rescaling the exact same MHCflurry 2.5.45 outputs via inverse percentile rank, 1/(%Rank + 0.01), accounting for lower HLA-C surface expression (0.50x), and coupling with concave log2(1 + Peptide TPM) quadruples standalone accuracy to {r_mf_solo['full_2line_auprc']:.3f}."),
        ("Architectural diversity drives Class I ensemble gains, and open-source models rival proprietary leaders", f"Combining distinct architectures (flanked convolutional MHCflurry 2.5.45, flank-blind Transformer MHCPrime, and calibrated BigMHC EL, plus Pepsickle cleavage) lifts held-out accuracy from {r_mf_solo['full_2line_auprc']:.3f} to {r_greedy['full_2line_auprc']:.3f} proteome AUPRC ({r_greedy['full_p500']:.1f}% P@500) and {r_greedy['somatic_auprc']:.3f} on somatic mutations (7/9/9 top-5/10/20 recall), beating non-commercial HLApollo on somatic neoantigens ({r_3mod['somatic_auprc']:.3f}) and approaching its proteome ceiling ({r_3mod['full_2line_auprc']:.3f}; adding Alanine-flanked NetMHCpan 4.2f reaches {r_3mod_42f['full_2line_auprc']:.3f} and leads P@500 at {r_3mod_42f['full_p500']:.1f}%)."),
        ("Protein-terminal X-padding triggers severe false-positive floods in flanked DTU models", f"DTU's default X-padding for missing protein ends causes terminal peptides to dominate top false positives ({c1_42c_el_xp['val_fp500_short_c_pct']:.1f}% in NetMHCpan 4.2c, {c1_42f_el_xp['val_fp500_short_c_pct']:.1f}% in 4.2f, and {c2_43k_xp['fp_top1_terminal_pct']:.1f}% in NetMHCIIpan 4.3k). Alanine terminal padding (default in mhctools >= 4.53.1) fixes Class I unconditionally (NetMHCpan 4.2f: {c1_42f_el_ta['full_2line_auprc']:.3f} validation, {c1_42f_el_ta['somatic_auprc']:.3f} somatic) and eliminates NetMHCIIpan 4.3k Top-1% terminal false positives ({c2_43k_ta['precision_top1pct']:.1f}% P@1%, 0.0% terminal FPs)."),
        ("Open-source Class II models lead overall, strictly novel, and proteome prefilter benchmarks", f"Across 39 matched post-2024 Class II alleles (12–21-mers), open-source CapHLA Class II EL leads overall AUPRC ({c2_caphla['auprc']:.4f}), macro-allele AUPRC ({c2_caphla['mean_allele_auprc']:.4f}), and 5%-decoy recall ({c2_caphla['recall_decoy_5pct']:.1f}% at 2,178 pairs/s on a T4 GPU), while flanked DeepMHCIIpro 1.0.2 leads strictly novel unseen ligands ({c2_deep_ala['novel_auprc']:.4f} AUPRC) and Top-1% precision ({c2_deep_ala['precision_top1pct']:.1f}%, 0.0% terminal FPs). Their open-source ensemble with HLAIIPred reaches {c2_ens_top3['auprc']:.4f} overall and {c2_ens_top3['novel_auprc']:.4f} novel AUPRC ({c2_ens_top3['auroc']:.4f} AUROC), outperforming every proprietary combination, while native dash flanks lift MixMHC2pred 2.0.2 by +{c2_mix_dash['auprc'] - c2_mix_nf['auprc']:.4f} AUPRC."),
        ("MS Cysteine depletion imprints a blind spot that only targeted affinity rescue fixes", f"Every DIA workflow depletes Cysteine peptides, and MS-trained eluted-ligand models inherit that bias. Global 10% affinity blending lowers overall precision without restoring Cysteine, whereas blending flank-blind NetMHCpan 4.2f BA strictly onto Cysteine-containing peptides triples Cysteine representation ({r_os['cys_top5pct']:.2f}x to {r_cys50['cys_top5pct']:.2f}x) with minimal precision loss."),
    ])

    # ==================================================================
    # PAGE 2: INTRODUCTION & CLEAN CLICKABLE CONTENTS
    # ==================================================================
    add_h1("sec1", page_break=True)
    add_p(
        "Classic neoantigen prioritization tools, including our lab's original Vaxrank score (logistic in-vitro binding affinity multiplied by square-root TPM), LENS, pVACtools, and MuPeXI, were calibrated around in-vitro IC50 binding affinity. Modern eluted-ligand presentation models trained on large immunopeptidomics datasets capture far more of the presentation pathway, yet they introduce distinct failure modes around score saturation, silenced tumor HLA alleles, mass spectrometry chemistry bias, and flanking-sequence padding."
    )
    add_p(
        "Rather than tuning all decisions simultaneously, this report walks through the problem in logical order. We audit data quality and active HLA alleles first, lock every modeling choice on four unpublished NUT carcinoma discovery cell lines, test those locked rules once without retuning on held-out melanoma and breast cancer cohorts, and finish with a DTU minor-version flanking audit and mechanistic comparison."
    )

    add_toc([
        ("sec2", "Cohorts, mass spectrometry workflows, cell-line HLA haplotypes, and pinned predictor builds"),
        ("sec3", "Which germline HLA alleles are active, why raw provider AUPRC differs, and whether models memorize"),
        ("sec4", "How to transform neural ranks, combine predictors, and couple transcript expression with translation"),
        ("sec5", "Which of thirteen proteasome, TAP, and ERAP models add real signal beyond presentation"),
        ("sec6", "How eleven peptide-MHC models compare alone, in pairs, and under stepwise selection"),
        ("sec7", "How to protect Cysteine epitopes without weakening overall ranking precision"),
        ("sec8", "Held-out evaluation of all locked rules on COLO829 melanoma, HCC1395 breast cancer, and somatic variants"),
        ("sec9", "NetMHCpan 4.2c vs. 4.2f, flanking context, seven-tool Class II head-to-head, ensembles, and prefilter selection"),
        ("sec10", "How closely a stepwise biochemical cascade matches monolithic MS-trained predictors"),
        ("sec11", "End-to-end synthesis, copy-ready Topiary scoring recipes, and conclusions"),
        ("app", "Full 33-allele audit, provider QC, 13-model processing, 25-rule validation, DTU, 25-config Class II, and mechanistic tables"),
    ])

    # ==================================================================
    # 2. STUDY DESIGN, DATASETS, AND HLA HAPLOTYPES
    # ==================================================================
    add_h1("sec2", page_break=True)
    add_goal("Establish a transparent Discovery vs. Validation split, exact cell-line HLA haplotype provenance, and pinned predictor versions before examining any results.")

    add_h2("2.1 Discovery, validation, and Class II audit cohorts")
    add_p(
        "For all six Class I tumor cell lines, we enumerated 8- to 12-mer peptides from human Ensembl Release 115 protein-coding transcripts (245,535 transcripts, 160,811 unique proteins), preserving 15-amino-acid N- and C-terminal flanks for every occurrence. Each cell line's candidate binder pool contains every peptide in the top 2% of either MHCflurry 2.5.45 or NetMHCpan 4.2c EL across its germline HLA alleles plus all MS-detected peptides (~1.85 million candidates per line; 11.1 million total evaluations), tagged with all 487 cancer-testis antigens in oncoref plus NUTM1."
    )
    add_p(
        "All modeling decisions are locked strictly on our four unpublished NUT carcinoma discovery lines before evaluating once on held-out COLO829 melanoma and HCC1395 breast cancer immunopeptidomes (Table 1). To evaluate MHC Class II minor builds without training leakage, we add a post-2024 human mono-allelic Class II cohort across 42 HLA-DR, HLA-DQ, and HLA-DP alleles."
    )

    t1_rows = [
        ["TC-797, 10-15, 14169, PER403", "MS Bioworks", "Proteome", "Discovery", "Orbitrap Astral DIA (July 2026, MSB-12946; TCEP/IAA)", f"{nut_msb_hits:,} ligands (0.293%)"],
        ["TC-797, 10-15, 14169", "Biognosys", "Proteome", "Discovery", "Biognosys DIA (Oct 2023, Study 4056; 3 lines)", f"{nut_bgs_hits:,} ligands"],
        ["TC-797, 10-15, 14169, PER403", "MS Bioworks", "CTAs & PRM", "Discovery", "Astral DIA (487 CTAs + NUTM1) & heavy-isotope PRM", f"{nut_cta_hits:,} CTAs; 40 PRM pairs"],
        ["COLO829, HCC1395", "Biognosys", "Proteome & CTAs", "Validation", "Bruker timsUltra-AIP diaPASEF (Dec 2026)", f"{val_noncta_hits:,} ligands; {val_cta_hits:,} CTAs"],
        ["COLO829, HCC1395", "Biognosys", "Somatic Mutant", "Validation", "SEQC2 expressed variants (SNVs, indels, frameshifts)", "1,362 mutations (10 MS hits)"],
        ["42 Mono-Allelic Lines", "Public MS", "Class II Panel", "Class II Audit", "Four post-2024 studies (1:10 Ensembl 115 decoys)", f"{c2['n_positives']:,} ligands / {c2['n_rows']:,} rows"],
    ]
    add_table(
        "Table 1. Mass Spectrometry Cohorts Across Discovery, Held-Out Validation, and Class II Audit",
        ["Cell Lines", "Provider", "Scope", "Split", "Instrument and Protocol", "Observed Ligands"],
        t1_rows,
        [1.22, 0.78, 0.80, 0.74, 1.94, 1.26],
    )

    add_h2("2.2 HLA allele provenance and cell-line haplotype architecture")
    add_p(
        "Every benchmark allele traces to primary published or direct long-read typing (Table 2). The six Class I tumor lines span 33 (cell line, allele) pairs and 22 unique alleles: all four NUT carcinoma lines follow our published JITC 2026 study (PMID 41644270), COLO829 (CVCL_1137) carries A*01:01:01 (homozygous), B*08:01:04, B*40:02:01, C*03:04:01, and C*07:01:01 — confirmed concordantly by PacBio HiFi whole-genome sequencing (including seven full-length intron-spanning C*07:01:01 reads and zero C*07:06:01 reads), Kinnex full-length RNA sequencing, OptiType, T1K, and Bowen-James et al. (2025, Figure 3 HLA-HD; earlier Cellosaurus and 2015 seq2HLA records miscalled C*07:06 because C*07:01 and C*07:06 share identical exons 1–4 across the entire peptide-binding groove and differ only in exons 5–6, leaving all peptide-MHC predictions identical) — and HCC1395 (CVCL_1249) uses concordant Cellosaurus and local DNA HLA-HD calls."
    )
    add_p(
        "Because baseline Class II transcription is silent or very low across all six benchmark lines (CIITA 0.07–0.28 TPM in NUT carcinoma, 0.46 TPM in COLO829, and 0.90 TPM in HCC1395) and none underwent Class II immunoprecipitation, our Class II audit draws 42 human mono-allelic alleles strictly from four 2025–2026 studies (PMIDs 40684438, 41534530, 42155283, and 42433597): 22 HLA-DR, 13 HLA-DQ, and 7 HLA-DP alleles paired 1:10 with Ensembl Release 115 decoys carrying native 3-aa flanks."
    )
    add_p(
        "For reusable population-scale proteome archives in topiary (OpenVax's epitope prediction toolkit) and Hitlist (our curated immunopeptidomics compendium), our broader allele plan combines the tsarina global54_abc Class I and global50-class2 Class II panels with 37 named human cell-line haplotypes (our 6 lines plus 31 high-depth Hitlist v18/v19 lines: 84 endogenous Class I alleles and 71 paired Class II heterodimers). Per-allele predictions are stored once per unique (peptide, flanking context, allele) tuple, while joint multi-allele models such as MHCflurry 2.5.45 Presentation and HLApollo are scored per named cell-line haplotype."
    )

    t2_rows = [
        ["TC-797", "Discovery", "A*02:01, B*07:06, B*18:01, C*05:01, C*07:02", "None (5/5 active)", "JITC 2026 (PMID 41644270)", "Silent (CIITA 0.28 TPM)"],
        ["10-15", "Discovery", "A*02:01, A*03:01, B*27:02*, B*35:01, C*02:02, C*03:03", "B*27:02 (5/6 active)", "JITC 2026 (PMID 41644270)", "Silent (CIITA 0.07 TPM)"],
        ["14169", "Discovery", "A*02:01, A*29:02, B*07:02, B*44:02, C*05:01, C*07:02", "None (6/6 active)", "JITC 2026 (PMID 41644270)", "Silent (CIITA 0.10 TPM)"],
        ["PER403", "Discovery", "A*02:01, A*24:02, B*08:01*, B*35:01, C*04:01, C*07:01", "B*08:01 (5/6 active)", "JITC 2026 (PMID 41644270)", "Silent (CIITA 0.13 TPM)"],
        ["COLO829", "Validation", "A*01:01, B*08:01*, B*40:02, C*03:04, C*07:01*", "B*08:01, C*07:01 (3/5)", "Bowen-James 2025 + HiFi/Kinnex", "Low/untyped (0.46 TPM)"],
        ["HCC1395", "Validation", "A*29:02, B*08:01, B*45:01, C*06:02, C*07:01", "None (5/5 active)", "Cellosaurus + DNA HLA-HD", "Low (0.90 TPM; DR/DQ/DP)"],
        ["Class II Panel", "Class II Audit", "42 alleles: 22 HLA-DR, 13 HLA-DQ, 7 HLA-DP", "N/A (mono-allelic)", "4 post-2024 PMIDs", "Direct Class II IP"],
        ["Broad Archive", "Planned", "84 Class I (101+ w/ mono); 71 Class II (98 w/ mono)", "Per-haplotype QC", "tsarina panels + 37 lines", "Per-allele + haplotype"],
    ]
    add_table(
        "Table 2. HLA Allele Provenance and Cell-Line Haplotype Architecture (* = Functionally Lost in Section 3)",
        ["Cell Line / Panel", "Split", "Germline HLA-A/B/C Haplotype or Scope", "Active Status", "Primary Provenance", "Class II Status"],
        t2_rows,
        [0.84, 0.72, 1.94, 0.92, 1.24, 1.08],
    )

    add_h2("2.3 Exact predictor minor and patch versions")
    add_p(
        "Minor builds of DTU models behave identically without flanks yet diverge sharply once flanking context is enabled (Section 9). Table 3 pins every exact predictor version and calibration release used throughout this benchmark."
    )

    t3_rows = [
        ["NetMHCpan 4.2c & 4.2f", "DTU 4.2c and 4.2f (EL & BA)", "Class I tested across No-Flank, DTU X-Pad, and Alanine -termAcon flanks"],
        ["NetMHCIIpan 4.3h & 4.3k", "DTU 4.3h and 4.3k (EL & BA)", "Class II across 42 post-2024 alleles and all 3 flanking modes (4.3b == 4.3h)"],
        ["mhctools", "OpenVax >= 4.53.1 (4.55.0 tested)", "GRCh38 Ensembl 115 %Rank calibration + Alanine terminal-flank default"],
        ["MHCflurry 2.5.45", "OpenVax 2.5.45 (15-aa flanks & no-flank)", "Class I presentation, binding affinity, and antigen processing"],
        ["MHCPrime / BigMHC EL / CapHLA EL", "Open-source Class I EL models", "Native MHCPrime %Rank; BigMHC/CapHLA calibrated on 10k GRCh38 peptides"],
        ["HLApollo", "Genentech Class I (10-aa flanks)", "Non-commercial full-MHC Transformer with 10-aa N/C flanking context"],
        ["CapHLA Class II (EL & BA)", "Commit 33ebdd6c (open-source)", "Flank-blind Class II EL & BA across all 42 alleles (12–25-mers)"],
        ["DeepMHCIIpro 1.0.2", "v1.0.2 (open-source, 3-aa flanks)", "Class II EL & BA across No-Flank, X-Pad, and Alanine-Pad (42/42, 12–21-mers)"],
        ["HLAIIPred & AEGIS", "Pfizer abe39f4f / Zenodo 8210867 (open)", "Flank-blind Class II EL (HLAIIPred 39/42; AEGIS 42/42 via mhcseqs 2.63.1)"],
        ["MixMHC2pred 2.0.2", "v2.0.2 (academic, 3-aa flanks)", "Class II EL across No-Context, Native Dash, X-Pad, Alanine-Pad, and PWM (39/42)"],
        ["Graph-pMHC & MEROPS", "Commit 6af66200 (non-comm.) / CTSL, LGMN", "Class II graph network (42/42, native $ end token) & endolysosomal protease PWMs"],
        ["Pepsickle 0.1.3 & NetCleave", "Human proteasomal cleavage models", "C-terminal, N+C-terminal, and internal cleavage probabilities"],
        ["NetMHCstabpan 1.0a", "DTU 1.0a (Darwin) / 1.0b (Linux)", "Class I complex half-life stability (Section 10 audit)"],
        ["orfdata SimpleTE v3 & RiboNN", "orfdata 0.85.1+ / RiboNN", "CPU translation efficiency (human & pan-mammalian joint) vs. neural TE"],
    ]
    add_table(
        "Table 3. Exact Predictor Minor and Patch Versions Tracked in This Report",
        ["Predictor / Package", "Exact Version", "Scope and Calibration"],
        t3_rows,
        [1.92, 1.78, 3.04],
    )

    # ==================================================================
    # 3. DATA QUALITY: ACTIVE HLA ALLELES, MS WORKFLOWS & LEAKAGE
    # ==================================================================
    add_h1("sec3", page_break=True)
    add_goal("Verify that our HLA labels, mass spectrometry workflows, and public benchmarks are trustworthy before selecting any scoring model.")

    add_h2("3.1 Three-tier HLA status: separating lost alleles from low-abundance active alleles")
    add_p(
        "Tumors frequently silence individual HLA Class I alleles via chromosome 6p21 loss of heterozygosity (LOH) or transcriptional downregulation. Scoring candidate peptides against an absent allele floods top ranks with false positives. Yet a binary cutoff on raw recovery would wrongly discard genuinely expressed low-copy alleles, especially HLA-C (naturally 5%–15% of HLA-A/B surface abundance, and lower still for miR-148a-repressed HLA-C*07 alleles)."
    )
    add_p(
        "We therefore classify every (cell line, allele) pair into three tiers using two axes among expressed strong binders (NetMHCpan 4.2c EL <= 0.10%, Peptide TPM >= 10): recovery relative to the cell line's strongest HLA-A/B allele, and recovery relative to its sister allele at the same locus (Figure 1; full 33-row table in Appendix Table A1). Across all 33 pairs, these two axes partition total MS ligand share into three non-overlapping bands:"
    )
    add_p(
        "First, exactly four alleles fall into the red Lost / Near-FPR zone (<8% of best HLA-A/B AND <=32% of their same-locus sister), generating only 1.9%–3.0% of total cell MS hits (right at the ~1%–3% MS false-positive and cross-assignment floor, and 3.1x–3.5x the 1.5%–2.0% weak-binder background): COLO829 HLA-B*08:01 and HLA-C*07:01 (missed by genomic LOHHLA calling), PER403 HLA-B*08:01 (missing the canonical P5 Lys/Arg anchor), and 10-15 HLA-B*27:02 (25-fold below A*02:01 and 3.5-fold below both of its own HLA-C alleles; its residual 136 hits still retain P2 Arg, consistent with severe silencing or a ~2% subclonal fraction). Second, eleven alleles fall into the amber Low Abundance (Active) tier (<15% of best HLA-A/B while above the loss floor), accounting for 3.2%–6.7% of cell MS hits with clear canonical motifs (nine HLA-C alleles plus 14169 HLA-B*44:02 at 100% P2 Glu and 10-15 HLA-B*35:01 at 74% P2 Pro) — clearly expressed on the cell surface and retained unmasked. Third, the remaining eighteen high-abundance Active alleles generate 7.2%–68.2% of cell hits (including HCC1395 HLA-B*08:01 at 40.7%, ruling out predictor or antibody error)."
    )
    add_p(
        "Direct long-read sequencing of matched tumor and normal COLO829 cells resolves why genomic LOH callers missed the lost ancestral HLA-B*08:01:04–HLA-C*07:01:01 haplotype. In PacBio HiFi whole-genome reads matching all coding exons identically, both haplotypes remain physically intact in tumor DNA (11 vs. 9 reads for B*08:01:04 vs. B*40:02:01; 11 vs. 15 reads for C*07:01:01 vs. C*03:04:01; 0 reads for C*07:06:01). In full-length Kinnex RNA, however, HLA-B*08:01:04 drops 11.6-fold from normal to tumor (7,032 to 608 full-exon reads, a 5.9-fold drop relative to sister B*40:02:01, which shifts from 3,322 to 1,700 reads), while HLA-C*07:01:01 drops to 594 reads (0.39x of C*03:04:01 at 1,506 reads, compounded by miR-148a repression). Thus COLO829 silences its B*08:01–C*07:01 haplotype transcriptionally rather than by genomic deletion, proving why functional RNA or immunopeptidomics QC is essential alongside DNA LOH calling."
    )
    add_fig(
        "fig01_allele_loh_audit.png",
        "Figure 1",
        "Three-tier functional HLA status audit across all 33 (cell line, allele) pairs. Red diamonds mark the four Lost / Near-FPR alleles (1.9%–3.0% of cell hits, masked); amber points mark eleven Low Abundance (Active) alleles (3.2%–6.7% of hits, retained); blue, teal, and slate points mark eighteen high-abundance Active alleles (7.2%–68.2% of hits).",
        max_h_in=5.4,
    )
    add_p(
        "From Section 4 onward, we mask those four lost alleles to non-binder values while keeping 100% of candidate rows intact so positive prevalence is unchanged. On COLO829 somatic mutations, scores are re-aggregated over its three active alleles (HLA-A*01:01, HLA-B*40:02, and HLA-C*03:04); all five MS-confirmed COLO829 neoantigens bind HLA-B*40:02 or HLA-A*01:01."
    )

    add_h2("3.2 Comparing MS providers: prevalence illusion and 2023 tryptic carryover")
    add_p(
        "Raw AUPRC numbers initially looked 3- to 4-fold higher on Biognosys COLO829/HCC1395 than on MS Bioworks NUT carcinoma, raising concern that Biognosys might pre-filter spectra with NetMHCpan. Both the Spectronaut directDIA search protocol and smooth non-binder tails out to 29%–64% rank rule out any binding filter."
    )
    add_p(
        "Instead, Figure 2A reveals a 3.4-fold positive base-rate (prevalence) illusion: COLO829 and HCC1395 yield over three times as many ligand identifications per proteome (~1.0% vs. ~0.29%). Reweighting every cell line analytically to a matched 0.25% reference prevalence restores the true ordering, placing MS Bioworks Orbitrap Astral clearly above Biognosys (Appendix Table A2). Checking non-binders (>5% EL) also isolates a full-tryptic carryover artifact (57%–73% Lys/Arg-flanked background peptides) in the older Biognosys 2023 NUT study that is completely absent from both 2026 workflows (Figure 2B)."
    )
    add_fig(
        "fig02a_cro_raw_vs_prevalence_matched.png",
        "Figure 2A",
        "Raw versus prevalence-matched (@0.25%) whole-proteome AUPRC across all six cell lines and both MS providers. Matching prevalence resolves the raw AUPRC reversal and confirms MS Bioworks Astral's higher signal-to-noise.",
        max_h_in=5.2,
    )
    add_fig(
        "fig02b_tryptic_carryover_qc.png",
        "Figure 2B",
        "Non-binder tail (>5% NetMHCpan 4.2c EL) and full-tryptic carryover across all three DIA workflows, isolating background carryover in Biognosys 2023 Study 4056.",
        max_h_in=4.6,
    )

    add_h2("3.3 Training-leakage check and mass spectrometry chemistry biases")
    add_p(
        "To verify that modern deep eluted-ligand models are not memorizing public cancer immunopeptidomes, we measured pure sequence AUROC strictly within identical (gene, peptide length) strata with zero RNA across all 11.1 million candidates (Figure 3). Every modern predictor scored higher on our completely unpublished NUT carcinoma Orbitrap Astral dataset than on public COLO829 and HCC1395, ruling out memorization leakage."
    )
    add_p(
        "Finally, Figure 4 quantifies physicochemical detection biases among strong in-vitro binders (NetMHCpan 4.2c BA <= 0.50%, TPM >= 1). Across all three DIA workflows, mass spectrometry strongly depletes Cysteine-containing peptides (0.08x–0.23x), highly hydrophilic peptides (GRAVY < -1.5; 0.52x–0.72x), and Methionine (0.42x–0.73x), while Isoleucine/Leucine collisions affect at most 0.5% of identifications."
    )
    add_fig(
        "fig03_leakage_audit_within_stratum.png",
        "Figure 3",
        "Within-(gene, peptide length) pure sequence AUROC (zero RNA, active alleles). Deep eluted-ligand predictors score highest on completely unpublished MS Bioworks NUT carcinoma.",
        max_h_in=5.2,
    )
    add_fig(
        "fig03b_ms_chemistry_bias.png",
        "Figure 4",
        "Relative MS detection rates among expressed strong in-vitro binders across all three DIA workflows, highlighting universal depletion of Cysteine, hydrophilic, and Methionine peptides.",
        max_h_in=4.6,
    )
    add_takeaway(
        "Section 3 takeaway",
        "Masking four genuinely lost HLA alleles (while keeping normal low-expressing HLA-C alleles active), reporting prevalence-matched @0.25% AUPRC alongside raw metrics, and tracking universal MS Cysteine depletion give us a clean, unbiased foundation for Discovery.",
    )

    # ==================================================================
    # 4. SCORE SCALING, ABUNDANCE COUPLING & TRANSLATION EFFICIENCY
    # ==================================================================
    add_h1("sec4", page_break=True)
    add_goal("Determine how to transform neural presentation scores, combine models mathematically, and incorporate matched RNA expression and translation efficiency on Discovery.")

    add_h2("4.1 Inverse percentile rank and geometric mean replace raw probability products")
    add_p(
        "On the four NUT carcinoma discovery lines (tracking mean Discovery AUPRC across MS Bioworks proteome, Biognosys proteome, and CTAs, plus targeted PRM correlation), score transformation had a far larger impact than model choice alone (Figure 5). Dropping raw MHCflurry 2.5.45 probabilities straight into the Vaxrank formula (probability multiplied by square-root TPM) compresses strong binders into [0.95, 0.999] so abundant weak binders swamp true top-0.01% ligands."
    )
    add_p(
        "Converting the exact same predictions to inverse percentile rank, 1/(%Rank + 0.01), applying an HLA-C locus weight of 0.50, multiplying predictors via their geometric mean, and coupling with concave log2(1 + Abundance) lifted Discovery accuracy more than eightfold over raw probability products and beat linear sum, arithmetic mean, harmonic mean, square-root, and Hill couplings across both AUPRC and PRM correlation (rho = +0.488)."
    )
    add_fig(
        "fig04_transforms_combiners_coupling.png",
        "Figure 5",
        "Discovery progression from legacy Vaxrank and raw-probability products to inverse percentile rank, multiplicative geometric mean, and concave log2(1 + Abundance) coupling.",
        max_h_in=5.2,
    )

    add_h2("4.2 Matched RNA gives a 2x–4x lift, and CPU SimpleTE v3 matches neural RiboNN")
    add_p(
        "Next, we crossed seven peptide-MHC anchors against twelve expression and translation representations (Figures 6–8). Matched tumor RNA delivered a 2- to 4-fold AUPRC jump on every predictor, whereas linear (1 + TPM) scaling cut eluted-ligand AUPRC roughly in half even while nudging AUROC upward — a stark reminder not to optimize AUROC alone on imbalanced proteomes."
    )
    add_p(
        "Summing transcript abundance across all coding isoforms encoding a peptide (Peptide TPM) slightly outperformed bulk gene TPM, and multiplying by exp(0.5 x SimpleTE v3) — a zero-GPU regression model in our orfdata package available in both human and pan-mammalian joint versions — matched GPU-trained neural RiboNN to three decimal places across every single anchor."
    )
    add_fig(
        "fig04b_abundance_x_pmhc_heatmap.png",
        "Figure 6",
        "Twelve abundance representations crossed against seven peptide-MHC anchors on NUT MS Bioworks proteome AUPRC. Linear TPM creates a visible horizontal dip, while concave log2(1 + Peptide TPM x SimpleTE v3) matches RiboNN everywhere.",
        max_h_in=5.4,
    )
    add_fig(
        "fig05_abundance_x_pmhc_netmhcpan_ba.png",
        "Figure 7",
        "Expression and translation efficiency scaling on a fixed in-vitro NetMHCpan 4.2c BA anchor (Discovery).",
        max_h_in=5.0,
    )
    add_fig(
        "fig06_abundance_x_pmhc_mhcflurry.png",
        "Figure 8",
        "Expression and translation efficiency scaling on a fixed MHCflurry 2.5.45 Flanked anchor (Discovery).",
        max_h_in=5.0,
    )
    add_takeaway(
        "Section 4 takeaway",
        "We lock inverse percentile rank 1/(%Rank + 0.01), HLA-C weight 0.50, multiplicative geometric mean, and concave log2(1 + Peptide TPM x exp(0.5 x SimpleTE v3)) (using mutant allele TPM for somatic variants).",
    )

    # ==================================================================
    # 5. ANTIGEN PROCESSING PREDICTORS BEYOND PRESENTATION
    # ==================================================================
    add_h1("sec5", page_break=True)
    add_goal("Test whether dedicated proteasomal cleavage, TAP transport, and ERAP trimming models add orthogonal accuracy beyond pMHC presentation.")

    add_p(
        "Holding score algebra and abundance fixed, we swept thirteen antigen processing predictors across exponent weights beta in {0.05, 0.15, 0.25, 0.50, 0.75, 1.00} on both a flank-blind baseline (MHCPrime) and a flanked 50/50 ensemble (MHCflurry 2.5.45 Flanked x MHCPrime; Figures 9 and 10, full table in Appendix Table A3)."
    )
    add_p(
        f"Antigen processing split cleanly into two regimes. On flank-blind MHCPrime, MHCflurry 2.5.45 Processing added a huge boost (+{p_prime['mf_flank_proc']['delta_comp']:.4f} mean Discovery AUPRC at beta = {p_prime['mf_flank_proc']['selected_beta']:.2f}), followed by Pepsickle C-terminal cleavage. Once MHCflurry 2.5.45 Flanked was already in the ensemble, only independent proteasomal cleavage via Pepsickle Human N+C (beta = {lb['pepsickle_nc_beta']:.2f}) added clean orthogonal signal, while DeepTAP, HumanTAPSMM, ERAMER, and Cathepsin L were neutral or negative. Because re-adding MHCflurry Processing also scored slightly positive on Discovery despite being embedded inside MHCflurry Flanked, we carry both into held-out validation (Section 8) to check for overfitting."
    )
    add_fig(
        "fig07_processing_on_flankblind.png",
        "Figure 9",
        "Change in mean Discovery AUPRC from multiplying each of the 13 antigen processing models onto flank-blind MHCPrime.",
        max_h_in=5.1,
    )
    add_fig(
        "fig08_processing_on_ensemble.png",
        "Figure 10",
        "Change in mean Discovery AUPRC from multiplying each antigen processing model onto the flanked 50/50 MHCflurry x MHCPrime ensemble.",
        max_h_in=5.1,
    )
    add_takeaway(
        "Section 5 takeaway",
        f"Use MHCflurry 2.5.45 Processing to rescue flank-blind models, use lightweight orthogonal Pepsickle N+C (beta = {lb['pepsickle_nc_beta']:.2f}) on flanked ensembles, and omit TAP/ERAP/Cathepsin L models from default rankings.",
    )

    # ==================================================================
    # 6. COMPARING AND ENSEMBLING PEPTIDE-MHC ARCHITECTURES
    # ==================================================================
    add_h1("sec6", page_break=True)
    add_goal("Measure how eleven Class I peptide-MHC models perform alone, how much they gain from cross-architecture pairing, and which compact ensembles peak on Discovery.")

    add_p(
        "Across all eleven Class I configurations on Discovery (Figure 11), standalone accuracy rose smoothly with model capacity and flanking context — from in-vitro binding affinity through CapHLA EL, NetMHCpan 4.2c EL (No-Flank), Alanine-flanked NetMHCpan 4.2f and 4.2c EL, BigMHC EL, MHCflurry No-Flank, MHCPrime, HLApollo (leading MS Bioworks alone at 0.180), and MHCflurry 2.5.45 Flanked (leading mean Discovery AUPRC at 0.221)."
    )
    add_p(
        f"The 11-by-11 pairwise matrix (Figure 12) shows that synergy comes from combining distinct architectures rather than stacking similar ones: multiplying the flanked convolutional model MHCflurry 2.5.45 with the flank-blind Conformer-Transformer MHCPrime jumps to {e4['greedy_tracks']['open_source'][1]['discovery_composite']:.4f} mean Discovery AUPRC. Under stepwise forward selection (Figure 13), the open-source track peaked by adding 14% calibrated BigMHC EL ({os_greedy_pretty}), while allowing non-commercial HLApollo peaked at {all_greedy_pretty}."
    )
    add_fig(
        "fig09_pmhc_factorial_9models.png",
        "Figure 11",
        f"Eleven-model peptide-MHC comparison across zero-RNA, abundance, Pepsickle N+C (beta = {lb['pepsickle_nc_beta']:.2f}), and MHCflurry Processing (beta = {lb['mf_proc_on_mhcprime_beta']:.2f}) on Discovery.",
        max_h_in=5.3,
    )
    add_fig(
        "fig10_pairwise_synergy_matrix.png",
        "Figure 12",
        "Eleven-by-eleven pairwise peptide-MHC synergy matrix (50/50 geometric mean of inverse percentile rank on mean Discovery AUPRC).",
        max_h_in=6.8,
    )
    add_fig(
        "fig11_greedy_selection_trajectory.png",
        "Figure 13",
        "Stepwise forward selection trajectories across All-Predictors, Open-Source Only, and Pan-Mammalian tracks on Discovery.",
        max_h_in=5.1,
    )
    add_takeaway(
        "Section 6 takeaway",
        f"Cross-architecture pairing captures nearly all ensemble gain. We freeze five candidate ensembles on Discovery for held-out validation: MHCflurry + MHCPrime (50/50), {os_greedy_pretty}, MHCflurry + MHCPrime + NetMHCpan 4.2f Alanine-Flanked (33/33/33), MHCflurry + MHCPrime + HLApollo (33/33/33), and Pan-Mammalian.",
    )

    # ==================================================================
    # 7. PROTECTING CYSTEINE EPITOPES WITHOUT DILUTING PRECISION
    # ==================================================================
    add_h1("sec7", page_break=True)
    add_goal("Measure how strongly eluted-ligand models suppress Cysteine peptides and test whether global affinity blending or targeted rescue works better.")

    add_p(
        f"Because mass spectrometry depletes Cysteine ligands (Section 3.3), every MS-trained eluted-ligand model suppresses Cysteine-containing strong binders in its top 1% and top 5% (0.03x–0.32x; Figure 14). By contrast, flank-blind in-vitro NetMHCpan 4.2c and 4.2f BA remain nearly Cysteine-neutral ({c_nmp_ba['nut_cys_top5pct']:.2f}x on NUT; {c1_42c_ba_nf['val_cys_top5pct']:.2f}x on validation), whereas turning on 3-aa flanks in NetMHCpan 4.2f BA mixes in MS flanking bias and lowers validation Cysteine neutrality to {c1_42f_ba_ta['val_cys_top5pct']:.2f}x."
    )
    add_p(
        f"A common workaround — mixing 10% binding affinity globally into every peptide — backfired on Discovery: it lowered NUT MS Bioworks AUPRC from {c_os_pure['nut_astral_auprc']:.4f} to {c_soft['nut_astral_auprc']:.4f} while barely moving Cysteine selection ({c_soft['nut_cys_top5pct']:.2f}x). Applying a targeted 50/50 blend with flank-blind NetMHCpan 4.2c BA strictly to Cysteine-containing peptides doubled Discovery Cysteine selection ({c_os_pure['nut_cys_top5pct']:.2f}x to {c_resc['nut_cys_top5pct']:.2f}x) while leaving overall accuracy virtually untouched (Table 4)."
    )

    t4_cys = [
        [RULE_DISPLAY_MAP.get(r["name"], _pin_nmp(r["name"])), f"{r['nut_astral_auprc']:.4f}", f"{r['discovery_composite']:.4f}", f"{r['nut_cys_top1pct']:.2f}x", f"{r['nut_cys_top5pct']:.2f}x"]
        for r in [
            c_nmp_ba,
            e5_by_name["MHCflurry 2.5.45 BA (In-Vitro + MS-Reg)"],
            c_os_pure,
            c_soft,
            c_resc,
            e5_by_name["Explicit Cysteine Rescue (max NetMHCpan BA on Cys)"],
        ]
    ]
    add_table(
        "Table 4. Key Cysteine Audit Contrasts on Discovery (Full 17-Row Audit Shown in Figure 14)",
        ["Model or Rescue Rule", "NUT MS Bioworks", "Mean Discovery", "Cysteine Top-1%", "Cysteine Top-5%"],
        t4_cys,
        [3.38, 0.88, 0.88, 0.80, 0.80],
    )
    add_fig(
        "fig12_cysteine_safety_audit.png",
        "Figure 14",
        "Cysteine selection ratios among strong in-vitro binders across binding-affinity models, eluted-ligand models, global 90/10 blends, and targeted Cysteine rescue (Discovery).",
        max_h_in=5.8,
    )
    add_takeaway(
        "Section 7 takeaway",
        "Drop global 90/10 affinity dilution; apply a targeted 50/50 flank-blind NetMHCpan 4.2f BA rescue exclusively to Cysteine-containing peptides when Cysteine epitope coverage matters.",
    )

    # ==================================================================
    # 8. HELD-OUT VALIDATION ON COLO829, HCC1395 & SOMATIC MUTATIONS
    # ==================================================================
    add_h1("sec8", page_break=True)
    add_goal("Evaluate all Discovery-locked rules once without retuning on held-out COLO829 melanoma, HCC1395 breast cancer, 487 CTAs, and 1,362 somatic mutations.")

    add_p(
        f"Every Discovery choice generalized cleanly on held-out Biognosys timsUltra-AIP immunopeptidomes (Figures 15–17; Table 5 highlights the key baselines and recommended rules, while Appendix Table A4 lists all {len(v_loh)} rules). The lightweight two-model open-source ensemble (50% MHCflurry x 50% MHCPrime x Pepsickle) achieved {r_os['full_2line_auprc']:.3f} whole-proteome AUPRC ({r_os['full_p500']:.1f}% P@500), {r_os['cta_auprc']:.3f} on CTAs, and {r_os['somatic_auprc']:.3f} on somatic mutations (7/9/9 top-5/10/20 recall) — nearly four times Vaxrank's AUPRC."
    )
    add_p(
        f"Adding 14% calibrated BigMHC EL lifted every held-out metric further, reaching {r_greedy['full_2line_auprc']:.3f} whole-proteome AUPRC ({r_greedy['full_p500']:.1f}% P@500), {r_greedy['cta_auprc']:.3f} CTAs, and the top somatic score of {r_greedy['somatic_auprc']:.3f} (7/9/9), beating non-commercial HLApollo on somatic neoantigens ({r_3mod['somatic_auprc']:.3f}). Where academic licenses apply, adding Alanine-padded NetMHCpan 4.2f led P@500 ({r_3mod_42f['full_p500']:.1f}%) and CTAs ({r_3mod_42f['cta_auprc']:.3f}), while adding HLApollo led overall whole-proteome AUPRC ({r_3mod['full_2line_auprc']:.3f})."
    )
    add_p(
        f"Both Discovery controls held decisively: orthogonal Pepsickle beat re-added MHCflurry Processing on every validation tier ({r_os['full_2line_auprc']:.3f} vs. {r_os_mfproc['full_2line_auprc']:.3f} full; {r_os['somatic_auprc']:.3f} vs. {r_os_mfproc['somatic_auprc']:.3f} somatic), and targeted Cysteine rescue tripled top-5% Cysteine selection ({r_os['cys_top5pct']:.2f}x to {r_cys50['cys_top5pct']:.2f}x) with minimal cost. Masking COLO829's silenced HLA-B*08:01/C*07:01 haplotype alone lifted every strong model by +0.063 to +0.089 AUPRC and +14% to +22% P@500 at an unchanged 1.95-million-peptide denominator (Figure 17)."
    )

    hi_val_rules = [
        r_ov1,
        r_ov1_mf,
        r_mf_solo,
        r_os,
        r_greedy,
        r_cys50,
        r_3mod_42f,
        r_3mod,
        r_pan_42f,
    ]
    t5_rows = [
        [
            RULE_DISPLAY_MAP.get(r["name"], _pin_nmp(r["name"])),
            f"{r['full_2line_auprc']:.3f} ({r['full_2line_auprc_025']:.3f})",
            f"{r['full_p500']:.1f}%",
            f"{r['cta_auprc']:.3f}",
            f"{r['somatic_auprc']:.3f} ({r['somatic_t5']}/{r['somatic_t10']}/{r['somatic_t20']})",
            f"{r['cys_top5pct']:.2f}x",
        ]
        for r in hi_val_rules
    ]
    add_table(
        "Table 5. Held-Out Validation Highlights (COLO829 Active 3 Alleles & HCC1395; Full 25-Rule Table in Appendix Table A4)",
        ["Ranking Rule", "Full (@0.25%)", "P@500", "CTAs", "Somatic (5/10/20)", "Cys 5%"],
        t5_rows,
        [2.78, 0.94, 0.56, 0.52, 1.32, 0.62],
        good_rows={4, 6, 7},
    )
    add_fig(
        "fig13_blind_validation_full_and_ctas.png",
        "Figure 15",
        "Held-out validation across all 25 rules on COLO829 and HCC1395 whole proteomes and 487 CTAs (bars show active alleles; red diamonds show germline alleles).",
        max_h_in=7.2,
    )
    add_fig(
        "fig14_blind_validation_somatic.png",
        "Figure 16",
        "Held-out validation across all 1,362 expressed somatic mutations in COLO829 (active 3 alleles) and HCC1395, annotated with AUPRC and top-5/10/20 recall.",
        max_h_in=7.0,
    )
    add_fig(
        "fig14b_colo829_active_allele_impact.png",
        "Figure 17",
        "Direct impact of masking silenced HLA-B*08:01 and HLA-C*07:01 on COLO829 (same 1.95M candidates), raising every ensemble by +0.063 to +0.089 AUPRC and up to +22.0% P@500.",
        max_h_in=4.9,
    )
    add_takeaway(
        "Section 8 takeaway",
        f"Every Discovery choice holds without retuning: 43/43/14 MHCflurry/MHCPrime/BigMHC EL + Pepsickle leads open-source accuracy ({r_greedy['full_2line_auprc']:.3f} full, {r_greedy['somatic_auprc']:.3f} somatic), adding Alanine-flanked NetMHCpan 4.2f or HLApollo lifts proteome precision further, and masking lost alleles delivers the single largest cohort-level gain.",
    )

    # ==================================================================
    # 9. DTU MINOR VERSIONS, FLANKING CONTEXT, AND CLASS II BENCHMARK
    # ==================================================================
    add_h1("sec9", page_break=True)
    add_goal("Audit DTU minor versions and terminal-flank padding in Class I and Class II, then compare seven Class II predictors, open-source ensembles, and proteome prefilters across 42 post-2024 human alleles.")

    add_h2("9.1 Flank-free parity versus sharp flanking divergence")
    add_p(
        f"Without flanks, minor builds are essentially indistinguishable: in a 50,000-pair Linux parity audit, NetMHCpan 4.2c and 4.2f matched on 100% of EL and BA predictions (max diff {c1_parity['4.2c_vs_4.2f_plain_el_pr']['max_abs_diff']:.4f}; intermediate release 4.2e is also byte-identical to 4.2f in both plain and flanked modes and is omitted). In Class II, NetMHCIIpan 4.3b and 4.3h were byte-identical in both modes, and flank-free 4.3k matched 4.3h to four decimals ({c2_43k_nf['auprc']:.4f} AUPRC)."
    )
    add_p(
        f"Once 3-aa N- and C-terminal flanks are turned on, however, {c1_parity['4.2c_vs_4.2f_flank_el_pr']['pct_changed']:.1f}% of Class I ranks (4.2c vs. 4.2f) and {c2_shifts['4.3h_vs_4.3k_flank_el_pr']['pct_changed']:.1f}% of Class II ranks (4.3h vs. 4.3k) shift substantially."
    )

    add_h2("9.2 The DTU terminal X-padding trap and Alanine (-termAcon) fix")
    add_p(
        f"Testing full proteomes exposed a striking encoding artifact under DTU's default X-padding for protein termini (affecting ~1.3%–2.0% of proteome peptides and up to 15.9% of somatic mutant frameshift/stop-gain peptides). Under DTU X-padding, protein C-terminal peptides flooded Top-500 false positives ({c1_42c_el_xp['val_fp500_short_c_pct']:.1f}% in NetMHCpan 4.2c EL and {c1_42f_el_xp['val_fp500_short_c_pct']:.1f}% in 4.2f EL), pulling validation P@500 below flank-free NetMHCpan and crashing somatic AUPRC from {c1_42c_el_nf['somatic_auprc']:.3f} down to {c1_42c_el_xp['somatic_auprc']:.3f}–{c1_42f_el_xp['somatic_auprc']:.3f} (Figures 18 and 19)."
    )
    add_p(
        f"Switching those short terminal rows to Alanine padding (the default in mhctools >= 4.53.1, verified to 0.000000 Darwin-vs-Linux parity) proved an unqualified Class I win across both builds: C-terminal false positives collapsed to {c1_42f_el_ta['val_fp500_short_c_pct']:.1f}% (4.2f) and {c1_42c_el_ta['val_fp500_short_c_pct']:.1f}% (4.2c), validation AUPRC jumped to {c1_42f_el_ta['full_2line_auprc']:.3f} ({c1_42f_el_ta['full_p500']:.1f}% P@500), and somatic AUPRC climbed to {c1_42f_el_ta['somatic_auprc']:.3f} (4.2f, 3/6/9). While 4.2c and 4.2f tied on whole-proteome validation, 4.2f led on somatic neoantigens, CTAs, flanked BA, and lower residual C-terminal FP rate (Table 6; full 13-row table in Appendix Table A5). Exact active-allele runner-up re-aggregation ({c1_42f_el_act['full_2line_auprc']:.4f}) also confirmed that masking lost germline best alleles is exact within 0.0004 AUPRC."
    )

    t6_c1 = [
        [r["name"], f"{r['nut_astral_auprc']:.3f}", f"{r['full_2line_auprc']:.3f}", f"{r['full_p500']:.1f}%", f"{r['val_fp500_short_c_pct']:.1f}%", f"{r['somatic_auprc']:.3f} ({r['somatic_t5']}/{r['somatic_t10']}/{r['somatic_t20']})", f"{r['val_cys_top5pct']:.2f}x"]
        for r in [
            c1_42f_ba_nf,
            c1_42f_ba_ta,
            c1_42c_el_nf,
            c1_42c_el_xp,
            c1_42f_el_xp,
            c1_42c_el_ta,
            c1_42f_el_ta,
        ]
    ]
    add_table(
        "Table 6. Class I Summary: NetMHCpan 4.2c vs. 4.2f Across Flanking Modes (Full 13-Row Table in Appendix Table A5)",
        ["NetMHCpan 4.2c / 4.2f Configuration", "NUT Bio", "Val Full", "P@500", "C-Term FP%", "Somatic (5/10/20)", "Cys 5%"],
        t6_c1,
        [2.38, 0.62, 0.62, 0.56, 0.68, 1.24, 0.64],
        highlight_rows={3, 4},
        good_rows={6},
    )
    add_fig(
        "fig17_netmhcpan_42c_vs_42f_flanks.png",
        "Figure 18",
        "Class I NetMHCpan 4.2c vs. 4.2f across No-Flank, DTU X-padding, and Alanine -termAcon padding across NUT Discovery, Validation, and Somatic cohorts.",
        max_h_in=6.2,
    )
    add_fig(
        "fig17b_terminal_fp_collapse.png",
        "Figure 19",
        "Protein-terminal share of top-ranked false positives before and after switching from DTU X-padding to Alanine -termAcon padding in Class I and Class II.",
        max_h_in=4.7,
    )

    add_h2("9.3 Class II flanking context across NetMHCIIpan 4.3, MixMHC2pred 2.0.2, DeepMHCIIpro 1.0.2, and Graph-pMHC")
    add_p(
        f"In our 42-allele post-2024 human Class II cohort (Figure 20, Table 7), protein-terminal peptides (2.46% of rows) are biologically fourfold enriched for genuine MS ligands (33.5% vs. 8.5% interior) because endosomal cathepsins easily cleave single-ended protein termini. On the 97.5% interior peptides with full 3+3 flanks, NetMHCIIpan 4.3k cleanly beat 4.3h ({c2_43k_ta['interior_auprc']:.4f} vs. {c2_43h_ta['interior_auprc']:.4f}). At protein termini, however, 4.3h and 4.3k responded oppositely to X- versus Alanine-padding (verified exact against FASTA -termAcon). In 4.3k, X-padding aggressively boosts terminal peptides (AUROC {c2_43k_xp['auroc']:.4f}) but floods Top-1% false positives ({c2_43k_xp['fp_top1_terminal_pct']:.1f}% terminal FPs, cutting P@1% to {c2_43k_xp['precision_top1pct']:.1f}% and HLA-DQ to {c2_43k_xp['by_locus']['HLA-DQ']['auprc']:.4f}). Alanine padding eliminates 4.3k's terminal false positives (0.0%), restores P@1% ({c2_43k_ta['precision_top1pct']:.1f}%), and leads single-model HLA-DQ ({c2_43k_ta['by_locus']['HLA-DQ']['auprc']:.4f}) and HLA-DP ({c2_43k_ta['by_locus']['HLA-DP']['auprc']:.4f}) among flanked predictors, whereas 4.3h with Alanine padding achieved the higher pooled DTU AUPRC ({c2_43h_ta['auprc']:.4f})."
    )
    add_p(
        f"Extending the flanking ablation across all four flank-aware Class II architectures on the matched 12–21-mer / 39-allele intersection (87,450 rows, 7,950 ligands; Figure 21) revealed equally striking context effects outside DTU. Enabling MixMHC2pred 2.0.2's native dash (-) terminal context lifted AUPRC by +{c2_mix_dash['auprc'] - c2_mix_nf['auprc']:.4f} over context-free scoring ({c2_mix_nf['auprc']:.4f} to {c2_mix_dash['auprc']:.4f}, with only {c2_mix_dash['fp_top1_terminal_pct']:.1f}% terminal FPs), outperforming both X-padding ({c2_mix_xp['auprc']:.4f}) and Alanine padding ({c2_mix_ala['auprc']:.4f}). Graph-pMHC similarly gained +{c2_graph_nat['auprc'] - c2_graph_nf['auprc']:.4f} AUPRC from its native end-token flanks ({c2_graph_nf['auprc']:.4f} to {c2_graph_nat['auprc']:.4f}, vs. {c2_graph_ala['auprc']:.4f} under Alanine padding). In contrast, open-source DeepMHCIIpro 1.0.2 EL gained steadily from 3-aa flanks ({c2_deep_nf['auprc']:.4f} No-Flank to {c2_deep_ala['auprc']:.4f} Alanine-Pad) and stayed completely immune to X-padding false positives ({c2_deep_xp['fp_top1_terminal_pct']:.1f}% terminal FPs under both X-Pad and Alanine-Pad)."
    )

    t7_c2 = [
        [r["name"], f"{r['auprc']:.4f} ({r['interior_auprc']:.4f})", f"{r['precision_top1pct']:.1f}%", f"{r['fp_top1_terminal_pct']:.1f}%", f"{r['by_locus']['HLA-DR']['auprc']:.4f}", f"{r['by_locus']['HLA-DQ']['auprc']:.4f}", f"{r['by_locus']['HLA-DP']['auprc']:.4f}"]
        for r in [c2_43k_nf, c2_43h_xp, c2_43k_xp, c2_43h_ta, c2_43k_ta]
    ]
    add_table(
        "Table 7. NetMHCIIpan 4.3h vs. 4.3k Across Flanking Modes on All 42 Post-2024 Alleles (94,952 Rows)",
        ["NetMHCIIpan 4.3h / 4.3k EL Configuration", "All (Interior)", "P@1%", "Term FP%", "HLA-DR", "HLA-DQ", "HLA-DP"],
        t7_c2,
        [2.36, 1.04, 0.56, 0.64, 0.71, 0.71, 0.72],
        highlight_rows={2},
        good_rows={3, 4},
    )
    add_fig(
        "fig18_netmhciipan_43_versions_flanks.png",
        "Figure 20",
        "Class II NetMHCIIpan 4.3h vs. 4.3k across No-Flank, DTU X-padding, and Alanine padding across all 42 alleles and individual HLA-DR, HLA-DQ, and HLA-DP loci.",
        max_h_in=5.4,
    )
    add_fig(
        "fig18c_class2_flank_context_ablation.png",
        "Figure 21",
        "Matched 12–21-mer (39-allele) flanking and terminal-padding ablation across all four flank-aware Class II predictors: DeepMHCIIpro 1.0.2, NetMHCIIpan 4.3h and 4.3k, MixMHC2pred 2.0.2, and Graph-pMHC.",
        max_h_in=5.2,
    )

    add_h2("9.4 Seven-tool Class II head-to-head, novelty audit, ensembles, and prefilter selection")
    add_p(
        "Because DeepMHCIIpro 1.0.2 and MixMHC2pred 2.0.2 score lengths 12–21 (covering 92.3% of the 42-allele cohort) and MixMHC2pred 2.0.2 and HLAIIPred lack three rare alleles (HLA-DRB1*01:07, HLA-DRB1*16:16, and HLA-DRB4*01:04), we compared all seven Class II architectures on the strict matched intersection of 39 alleles and 12–21-mers (87,450 rows, 7,950 ligands; Table 8, Figure 22; exhaustive 25-configuration and ensemble tables in Appendix Tables A6 and A7)."
    )
    add_p(
        f"Open-source predictors led every metric. Standalone CapHLA Class II EL ranked first in pooled AUPRC ({c2_caphla['auprc']:.4f}), macro-average allele AUPRC ({c2_caphla['mean_allele_auprc']:.4f}), AUROC ({c2_caphla['auroc']:.4f}), and 5%-decoy recall ({c2_caphla['recall_decoy_5pct']:.1f}%), leading three of the four post-2024 source studies individually (2025 PMID 40684438: {c2_mt_st['pmid:40684438']['auprc_by_model']['CapHLA Class II EL']:.4f}; 2026 PMID 41534530: {c2_mt_st['pmid:41534530']['auprc_by_model']['CapHLA Class II EL']:.4f}; 2026 PMID 42155283: {c2_mt_st['pmid:42155283']['auprc_by_model']['CapHLA Class II EL']:.4f}). HLAIIPred placed second overall ({c2_hlaii['auprc']:.4f} AUPRC, {c2_hlaii['auroc']:.4f} AUROC), closely followed by flanked DeepMHCIIpro 1.0.2 EL ({c2_deep_ala['auprc']:.4f} AUPRC, highest Top-1% precision at {c2_deep_ala['precision_top1pct']:.1f}% with 0.0% terminal FPs). Among non-open tools, NetMHCIIpan 4.3h ({c2_43h_m['auprc']:.4f}) and 4.3k ({c2_43k_m['auprc']:.4f}, leading single-model HLA-DQ at {c2_43k_m['by_locus']['HLA-DQ']['auprc']:.4f}) led MixMHC2pred 2.0.2 ({c2_mix_dash['auprc']:.4f}) and Graph-pMHC ({c2_graph_nat['auprc']:.4f}), while AEGIS trailed ({c2_aegis['auprc']:.4f}, full 42/42 coverage only once mhcseqs 2.63.1 supplies IPD-MHC pseudosequences). Locus stratification exposed a pronounced HLA-DQ weakness in Graph-pMHC ({c2_graph_nat['by_locus']['HLA-DQ']['auprc']:.4f} across 13 HLA-DQ heterodimers, dropping to 0.228–0.285 on multiple HLA-DQA1*01 pairings despite strong HLA-DP performance at {c2_graph_nat['by_locus']['HLA-DP']['auprc']:.4f})."
    )
    add_p(
        f"To separate true out-of-distribution generalization from recurring human self-ligands, we cross-referenced all 8,632 post-2024 positives against pre-2025 Hitlist Class II studies. Exactly {c2_mt_nov['pct_positives_seen_prior']:.1f}% ({c2_mt_nov['n_positives_seen_prior']:,}/{c2_mt_nov['n_positives_total']:,}) of post-2024 MS ligands already appeared in earlier human Class II datasets (versus {c2_mt_nov['pct_decoys_seen_prior']:.2f}% of Ensembl 115 decoys). On the strictly novel {100.0 - c2_mt_nov['pct_positives_seen_prior']:.1f}% unseen sequences ({c2_mt_nov['n_positives_matched_strictly_novel']:,} matched positives), flanked DeepMHCIIpro 1.0.2 EL ranked first in AUPRC ({c2_deep_ala['novel_auprc']:.4f}), whereas CapHLA Class II EL ranked first in AUROC ({c2_caphla['novel_auroc']:.4f}). Combining these complementary open-source models resolved the trade-off: DeepMHCIIpro 1.0.2 (Alanine) x CapHLA EL x HLAIIPred achieved {c2_ens_top3['auprc']:.4f} pooled AUPRC, {c2_ens_top3['novel_auprc']:.4f} strictly novel AUPRC, {c2_ens_top3['auroc']:.4f} AUROC, {c2_ens_top3['precision_top1pct']:.1f}% P@1%, and {c2_ens_top3['by_locus']['HLA-DQ']['auprc']:.4f} HLA-DQ AUPRC, outperforming every academic and proprietary ensemble; CapHLA EL x HLAIIPred led pooled AUPRC ({c2_ens_top2['auprc']:.4f}) and AUROC ({c2_ens_top2['auroc']:.4f}), while DeepMHCIIpro 1.0.2 (Alanine) x CapHLA EL preserved full 42/42 allele coverage ({c2_ens_42al['auprc']:.4f} overall, {c2_ens_42al['novel_auprc']:.4f} novel). Multiplying flank-blind models by MEROPS Cathepsin L cleavage (exponent 0.15) added small consistent lifts across all three flank-blind predictors (CapHLA EL {c2_mt_mer['CapHLA EL alone']['auprc']:.4f} to {c2_mt_mer['CapHLA EL x MEROPS CTSL^0.15']['auprc']:.4f}; HLAIIPred {c2_mt_mer['HLAIIPred alone']['auprc']:.4f} to {c2_mt_mer['HLAIIPred x MEROPS CTSL^0.15']['auprc']:.4f}; AEGIS {c2_mt_mer['AEGIS alone']['auprc']:.4f} to {c2_mt_mer['AEGIS x MEROPS CTSL^0.15']['auprc']:.4f}; Appendix Table A7)."
    )
    add_p(
        f"Finally, we evaluated single-model and pairwise union prefilters for large-scale Class II proteome archives (where scoring 12–21-mers across 90 heterodimers requires ~3.15 billion pairs per model; Figure 23). CapHLA Class II EL at a top-5% per-allele decoy cutoff retained {c2_caphla['recall_decoy_5pct']:.1f}% of true MS ligands across 42/42 alleles and lengths 12–25 at 2,178 pairs/s on a single Tesla T4 GPU — exceeding every individual alternative by +7.6 to +30.4 percentage points and outperforming every 3%-union pair (best union: {c2_best_union['name']} at {c2_best_union['positive_recall_pct']:.1f}% recall and {c2_best_union['decoy_pass_pct']:.2f}% decoy pass rate). Gating slow flanked Class II models behind a CapHLA Class II EL top-5% prefilter reduces full 12–21-mer cloud proteome cost roughly tenfold while preserving two-thirds of all true MS ligands."
    )

    t8_c2_mt = [
        [
            r["name"],
            "Open" if r.get("open_source") else "Acad/NC",
            f"{r['auprc']:.4f} ({r['mean_allele_auprc']:.4f})",
            f"{r['novel_auprc']:.4f} ({r['novel_auroc']:.3f})",
            f"{r['auroc']:.4f}",
            f"{r['precision_top1pct']:.1f}%",
            f"{r['recall_decoy_5pct']:.1f}%",
            f"{r['by_locus']['HLA-DR']['auprc']:.3f}/{r['by_locus']['HLA-DQ']['auprc']:.3f}/{r['by_locus']['HLA-DP']['auprc']:.3f}",
        ]
        for r in [
            c2_ens_top2,
            c2_ens_top3,
            c2_ens_42al,
            c2_caphla,
            c2_ens_dtu,
            c2_hlaii,
            c2_deep_ala,
            c2_43h_m,
            c2_43k_m,
            c2_mix_dash,
            c2_graph_nat,
            c2_aegis,
        ]
    ]
    add_table(
        "Table 8. Seven-Tool Class II Head-to-Head and Top Ensembles (Matched 12–21-mers, 39 Alleles, 87,450 Rows; Full Tables in Appendix Tables A6–A7)",
        ["Class II Predictor or Ensemble", "Lic.", "Pooled (Macro)", "Novel (AUROC)", "AUROC", "P@1%", "R@5%", "DR / DQ / DP"],
        t8_c2_mt,
        [2.08, 0.54, 0.84, 0.82, 0.50, 0.44, 0.44, 1.08],
        good_rows={0, 1, 3, 6},
    )
    add_fig(
        "fig18b_class2_multitool_head_to_head.png",
        "Figure 22",
        "Seven-tool Class II head-to-head and top inverse-rank ensembles across 39 matched post-2024 human alleles (12–21-mers), showing pooled AUPRC, macro-allele AUPRC, HLA-DQ AUPRC, and strictly novel unseen-peptide AUPRC.",
        max_h_in=3.40,
    )
    add_fig(
        "fig18d_class2_prefilter_recall_speed.png",
        "Figure 23",
        "Class II proteome prefilter recall at 2%, 5%, and 10% per-allele Ensembl 115 decoy cutoffs paired with measured throughput, allele coverage, and length support. Dashed amber line marks the best pairwise 3% union.",
        max_h_in=2.75,
    )
    add_takeaway(
        "Section 9 takeaway",
        "For Class I, always use Alanine-padded 3-aa flanks (mhctools >= 4.53.1) with NetMHCpan 4.2f EL (and keep flank-free BA strictly for Cysteine rescue). For Class II, open-source CapHLA Class II EL leads overall accuracy and serves as the decisive top-5% proteome prefilter, DeepMHCIIpro 1.0.2 (Alanine flanks) leads strictly novel peptides and Top-1% precision, their open-source ensemble with HLAIIPred beats every proprietary combination, and native dash flanks must be enabled whenever running MixMHC2pred 2.0.2.",
    )

    # ==================================================================
    # 10. MECHANISTIC CASCADES VERSUS MS-TRAINED MODELS
    # ==================================================================
    add_h1("sec10", page_break=True)
    add_goal("Test how closely an explicit biochemical cascade (mRNA -> translation -> proteasome/TAP/ERAP -> affinity equilibrium -> stability) approaches end-to-end MS-trained models.")

    add_p(
        "To keep the comparison strictly fair, we supplied standalone MS-trained predictors with the exact same RiboNN translation efficiency, Bekker-Jensen baseline protein abundance (w = 0.25), and HLA-A/B-gated NetMHCstabpan 1.0a half-life bundle used by our stepwise mechanistic cascades (Figures 24 and 25; Table 9 summarizes key contrasts, with all 19 models in Appendix Table A8)."
    )
    add_p(
        f"A pure zero-MS biochemical cascade reached {m_ch0['full_2line_auprc']:.3f} on validation with unbiased Cysteine selection ({m_ch0['cys_top5pct']:.2f}x). Plugging in flanked MHCflurry 2.5.45 Processing (still zero MS eluted-ligand pMHC training) matched standalone MHCflurry Flanked on COLO829/HCC1395 validation ({m_ch2_bare['full_2line_auprc']:.3f} vs. {m_mf_bare['full_2line_auprc']:.3f}) while preserving near-neutral Cysteine ({m_ch2['cys_top5pct']:.2f}x). On cleaner NUT Astral data, however, end-to-end eluted-ligand models still doubled the cascade ({m_mf_ap['nut_astral_auprc']:.3f}–{m_ap_ap['nut_astral_auprc']:.3f} vs. {m_ch2['nut_astral_auprc']:.3f}), isolating non-additive binding-groove epistasis."
    )
    add_p(
        f"Three practical caveats also emerged cleanly: normalizing ER competition by total pool size penalized high-volume alleles like HLA-A*02:01 ({m_ch2['nut_astral_auprc']:.3f} down to {m_ch2_zt['nut_astral_auprc']:.3f}) whereas per-allele mean normalization stayed stable; Bekker-Jensen protein abundance offered a modest optional lift to whole-proteome P@500 ({m_os_st['full_p500']:.1f}% to {m_os_bj['full_p500']:.1f}%) and CTAs; and NetMHCstabpan 1.0a half-life lowered every active-allele ensemble (Figure 25) and should remain opt-in."
    )

    t9_mech = [
        [MECH_DISPLAY_MAP.get(r["name"], _pin_nmp(r["name"])), f"{r['nut_astral_auprc']:.3f}", f"{r['full_2line_auprc']:.3f}", f"{r['full_p500']:.1f}%", f"{r['somatic_auprc']:.3f}", f"{r['cys_top5pct']:.2f}x"]
        for r in [m_ch0, m_ch2_bare, m_mf_bare, m_os_st, m_os_bj, m_os_stab]
    ]
    add_table(
        "Table 9. Mechanistic Cascades vs. MS-Trained Models (Full 19-Model Table in Appendix Table A8)",
        ["Model or Cascade", "NUT Bio", "Val Full", "P@500", "Somatic", "Cys 5%"],
        t9_mech,
        [3.42, 0.66, 0.66, 0.64, 0.68, 0.68],
    )
    add_fig(
        "fig15_mechanistic_apples_to_apples.png",
        "Figure 24",
        "Stepwise mechanistic antigen processing cascades versus MS-trained predictors supplied with identical abundance and stability features.",
        max_h_in=6.8,
    )
    add_fig(
        "fig16_per_allele_stability_29active.png",
        "Figure 25",
        "Within-allele AUPRC change from adding NetMHCstabpan 1.0a half-life saturation across all 29 active HLA alleles in Discovery and Validation.",
        max_h_in=6.4,
    )
    add_takeaway(
        "Section 10 takeaway",
        "Flanked processing plus three-predictor affinity equilibrium narrows half the gap to MS-trained models with unbiased Cysteine selection, but binding-groove epistasis still favors deep eluted-ligand ensembles. Keep NetMHCstabpan 1.0a opt-in.",
    )

    # ==================================================================
    # 11. PRACTICAL SCORING RECIPES AND CONCLUSIONS
    # ==================================================================
    add_h1("sec11", page_break=True)
    add_goal("Pull every lesson together into one synthesis map and seven ready-to-use Topiary Class I and Class II scoring formulas.")

    add_p(
        "Table 10 summarizes the complete decision chain from initial quality control through final Class I and Class II ensemble selection. Ordered by real-world impact, the largest gains come from six simple habits: masking functionally lost HLA alleles, transforming neural ranks to 1/(%Rank + 0.01) with concave logarithmic abundance, multiplying complementary neural architectures, enabling Alanine terminal padding for DTU flanks (and native dash flanks for MixMHC2pred 2.0.2), protecting Cysteine peptides selectively, and using CapHLA Class II EL plus flanked DeepMHCIIpro 1.0.2 for Class II prefiltering and ranking."
    )

    t10_syn = [
        ["HLA & MS QC (Sec. 3)", "Mask alleles <8% A/B & <=32% same-locus; report @0.25% AUPRC", f"COLO829 {r_os_germ['full_colo829_auprc']:.3f} -> {r_os['full_colo829_auprc']:.3f}; P@500 {r_os_germ['full_colo829_p500']:.1f}% -> {r_os['full_colo829_p500']:.1f}%"],
        ["Score & RNA (Sec. 4)", "1/(%Rank + 0.01), HLA-C 0.50, geomean, log2(1 + Peptide TPM x SimpleTE)", f"Solo MHCflurry {r_ov1_mf['full_2line_auprc']:.3f} -> {r_mf_solo['full_2line_auprc']:.3f}; CPU SimpleTE matches RiboNN"],
        ["Processing (Sec. 5)", "Pepsickle N+C (beta = 0.15) on flanked ensembles; MHCflurry Proc for flank-blind", f"Pepsickle beats re-added MHCflurry Proc ({r_os['full_2line_auprc']:.3f} vs. {r_os_mfproc['full_2line_auprc']:.3f})"],
        ["Class I Ensembles (Sec. 6, 8)", "43/43/14 (+BigMHC EL) open-source, +4.2f Flanked, or +HLApollo", f"Open-source 3-model {r_greedy['full_2line_auprc']:.3f} full / {r_greedy['somatic_auprc']:.3f} somatic; +4.2f {r_3mod_42f['full_2line_auprc']:.3f}"],
        ["Cysteine (Sec. 7)", "Targeted 50/50 flank-blind NetMHCpan 4.2f BA on Cysteine peptides", f"Triples Cysteine top-5% ({r_os['cys_top5pct']:.2f}x -> {r_cys50['cys_top5pct']:.2f}x) with no global dilution"],
        ["DTU Flanks (Sec. 9.1–9.3)", "Alanine -termAcon via mhctools >= 4.53.1 (4.2f/4.3k); dash for MixMHC2pred", f"4.2f C-term FPs {c1_42f_el_xp['val_fp500_short_c_pct']:.1f}% -> {c1_42f_el_ta['val_fp500_short_c_pct']:.1f}%; MixMHC2pred +{c2_mix_dash['auprc'] - c2_mix_nf['auprc']:.4f} AUPRC"],
        ["Class II Multi-Tool (Sec. 9.4)", "CapHLA EL top-5% prefilter; DeepMHCIIpro x CapHLA EL x HLAIIPred", f"CapHLA {c2_caphla['recall_decoy_5pct']:.1f}% R@5% (2,178/s T4); 3-model open {c2_ens_top3['auprc']:.4f} / {c2_ens_top3['novel_auprc']:.4f} novel"],
        ["Mechanistic (Sec. 10)", "Bekker-Jensen (w = 0.25) optional; keep NetMHCstabpan 1.0a opt-in", f"Bekker-Jensen lifts P@500 ({m_os_st['full_p500']:.1f}% -> {m_os_bj['full_p500']:.1f}%); half-life hurts ensembles"],
    ]
    add_table(
        "Table 10. End-to-End Decision Map Linking Each Section to Its Production Rule and Empirical Proof",
        ["Stage", "Recommended Production Rule", "Validation / Audit Proof"],
        t10_syn,
        [1.46, 2.68, 2.60],
    )

    story.append(PageBreak())
    add_h2("11.1 Recommended Topiary Scoring Formulas")
    add_p(
        f"The seven formulas below implement every locked Class I and Class II choice directly in topiary, mhctools (>= 4.55.0), orfdata (v0.85+), and {PACKAGE_VERSION}. Run tsamerge proteome-report first to audit per-allele HLA loss, tryptic carryover, and Cysteine bias automatically before prioritizing candidates."
    )
    add_code("""# Recommended Topiary Scoring Recipes (Active HLA Alleles, mhctools >= 4.55.0 Alanine Flanks)
# Step 0: Run `tsamerge proteome-report` or HLA expression QC to mask lost alleles.
locus_w   = 0.50 if allele.startswith("HLA-C") else 1.00
abundance = log2(1.0 + peptide_tpm * exp(0.5 * simple_te_human))  # alt_tpm for variants
proc_w    = clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15

# 1. Lightweight Open-Source Class I 2-Model Ensemble (Apache 2.0 / MIT)
open_source_core = (
    locus_w * sqrt((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (mhcprime_pr + 0.01))) * proc_w
)
open_source_2model = open_source_core * abundance

# 2. Best Fully Open-Source Class I 3-Model (+BigMHC EL; leads somatic neoantigens)
open_source_3model = (
    locus_w * ((1.0 / (mhcflurry_pres_pr + 0.01)) ** 0.43) * ((1.0 / (mhcprime_pr + 0.01)) ** 0.43)
    * ((1.0 / (bigmhc_el_pr + 0.01)) ** 0.14) * proc_w * abundance
)

# 3. Targeted Cysteine Rescue (uses flank-blind NetMHCpan 4.2f BA)
ba_nmp = locus_w * (1.0 / (netmhcpan42f_ba_pr_no_flank + 0.01))
cysteine_rescue = (
    (0.50 * open_source_core + 0.50 * ba_nmp) if ("C" in peptide) else open_source_core
) * abundance

# 4. Class I Three-Model Flanked (+ NetMHCpan 4.2f Alanine 3-aa flanks; leads CTAs & P@500)
three_model_netmhcpan42f = (
    locus_w * ((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (mhcprime_pr + 0.01))
    * (1.0 / (netmhcpan42f_el_pr + 0.01))) ** (1 / 3) * proc_w * abundance
)

# 5. Class I Three-Model Equal (+ non-commercial HLApollo; highest proteome AUPRC)
three_model_hlapollo = (
    locus_w * ((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (mhcprime_pr + 0.01))
    * (1.0 / (hlapollo_pr + 0.01))) ** (1 / 3) * proc_w * abundance
)

# 6. Pan-Mammalian Class I (mouse/dog/NHP; NetMHCpan 4.2f Alanine-flanked + SimpleTE Joint)
pan_mammalian = (
    locus_w * sqrt((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (netmhcpan42f_el_pr + 0.01)))
    * proc_w * log2(1.0 + peptide_tpm * exp(0.5 * simple_te_joint))
)

# 7. Open-Source MHC Class II Ensemble (prefilter 12-21-mers at CapHLA EL <= 5% per allele)
# Drop hlaiipred_el_pr on rare alleles outside its 39-allele table for full 42/42 coverage.
class2_open_3model = (
    (1.0 / (caphla_el_pr + 0.05)) * (1.0 / (deepmhciipro_el_pr + 0.05))
    * (1.0 / (hlaiipred_el_pr + 0.05))
) ** (1 / 3)""")

    add_h2("11.2 Conclusion")
    add_p(
        f"Across {tot_rows:,} Class I candidate proteome evaluations from six tumor cell lines and {c2['n_rows']:,} post-2024 human mono-allelic Class II evaluations spanning seven predictor families across 42 HLA-DR/DQ/DP alleles, reliable MHC epitope prioritization rests on six clean fundamentals: auditing and masking functionally lost HLA alleles, scaling neural percentile ranks via 1/(%Rank + 0.01) paired with HLA-C locus weighting and concave logarithmic peptide abundance, multiplying complementary neural architectures, padding protein terminal flanks with Alanine in NetMHCpan 4.2f and NetMHCIIpan 4.3k (and enabling native dash flanks in MixMHC2pred 2.0.2), rescuing Cysteine epitopes selectively via flank-blind NetMHCpan 4.2f BA, and anchoring Class II pipelines on open-source CapHLA Class II EL (both as the top-5% proteome prefilter and in ensemble with flanked DeepMHCIIpro 1.0.2 and HLAIIPred)."
    )

    # ==================================================================
    # APPENDIX: COMPLETE EXHAUSTIVE REFERENCE TABLES
    # ==================================================================
    add_h1("app", page_break=True)
    add_p(
        "To keep the main report airy and figure-led, the complete reference tables backing Figures 1–25 are archived below."
    )

    # Appendix Table A1: Full 33-allele three-tier audit
    al_tbl = []
    al_hi = set()
    al_amber = set()
    for idx, r in enumerate(e0["allele_loh_audit"]):
        if r["flagged_loh"]:
            al_hi.add(idx)
            status_lbl = "Lost"
        elif r["vs_best_ab"] < 0.15:
            al_amber.add(idx)
            status_lbl = "Low (Active)"
        else:
            status_lbl = "Active"
        al_tbl.append([
            r["cell"], r["allele"], f"{r['rec01_pct']:.2f}%",
            f"{r['vs_best_ab']*100:.1f}%", f"{r['vs_same_locus']*100:.1f}%",
            f"{r['total_hits']:,} ({r['hit_share_pct']:.1f}%)",
            f"P2: {r['motif_p2']} | P9: {r['motif_p9']}",
            status_lbl,
        ])
    add_table(
        "Appendix Table A1. Complete 33-Allele Three-Tier Status Audit (Active, Low-Abundance Active, and Lost / Near-FPR; TPM >= 10)",
        ["Cell", "Allele", "Rec 0.1%", "vs. A/B", "vs. Locus", "MS Hits (%)", "Observed 9-mer Anchor Motif", "Status"],
        al_tbl,
        [0.60, 0.80, 0.64, 0.56, 0.60, 0.90, 1.92, 0.72],
        highlight_rows=al_hi,
        amber_rows=al_amber,
        appendix=True,
    )

    # Appendix Table A2: Full 9-row Provider QC
    cro_tbl = []
    for r in cro_rows:
        short_cro = "MS Bioworks (2026)" if "Bioworks" in r["cro"] else ("Biognosys (2023)" if "2023" in r["cro"] else "Biognosys (2026)")
        split_lbl = "Validation" if r["cell"] in ("COLO829", "HCC1395") else "Discovery"
        cro_tbl.append([
            r["cell"],
            short_cro,
            split_lbl,
            f"{r['n_noncta_hits']:,} ({r['prevalence_pct']:.2f}%)",
            f"{r['pct_nonbinders_gt5']:.1f}%",
            f"{r['nb_full_tryptic_pct']:.1f}%",
            f"{r['germline_auprc']:.3f} -> {r['loh_auprc']:.3f}",
            f"{r['loh_auprc_025']:.3f}",
            f"{r['loh_auroc']:.3f}",
            f"{r['germline_p500']:.1f}% -> {r['loh_p500']:.1f}%",
        ])
    add_table(
        "Appendix Table A2. Cross-Provider Quality Control Across All Six Cell Lines and Three Workflows",
        ["Cell Line", "Provider", "Split", "Hits (Prev.)", ">5% EL", "Tryptic", "Raw AUPRC (Germ -> Act)", "@0.25%", "AUROC", "P@500 (Germ -> Act)"],
        cro_tbl,
        [0.56, 0.90, 0.56, 0.84, 0.44, 0.46, 0.98, 0.56, 0.52, 0.92],
        appendix=True,
    )

    # Appendix Table A3: All 13 Antigen Processing Predictors
    t_a3 = []
    for r_e in e3["mf50_prime50"]["rows"]:
        col = r_e["col"]
        r_p = p_prime[col]
        t_a3.append([
            PROC_DISPLAY_MAP.get(r_e["name"], r_e["name"]),
            f"{r_p['selected_beta']:.2f}", f"{r_p['discovery_composite']:.4f} ({r_p['delta_comp']:+.4f})",
            f"{r_e['selected_beta']:.2f}", f"{r_e['nut_astral_auprc']:.4f}", f"{r_e['discovery_composite']:.4f} ({r_e['delta_comp']:+.4f})",
        ])
    add_table(
        "Appendix Table A3. Complete Sweep of Thirteen Antigen Processing Predictors on Discovery",
        ["Antigen Processing Predictor", "beta (Prime)", "MHCPrime Discovery", "beta (50/50)", "50/50 MS Bio", "50/50 Discovery"],
        t_a3,
        [2.08, 0.68, 1.32, 0.58, 0.78, 1.30],
        appendix=True,
    )

    # Appendix Table A4: Full 25-rule Held-Out Validation Scoreboard
    story.append(PageBreak())
    t_a4 = [
        [
            RULE_DISPLAY_MAP.get(r["name"], _pin_nmp(r["name"])),
            f"{r['nut_astral_auprc']:.3f} / {r['discovery_composite']:.3f}",
            f"{r['full_2line_auprc']:.3f} ({r['full_2line_auprc_025']:.3f})",
            f"{r['full_p500']:.1f}%",
            f"{r['cta_auprc']:.3f}",
            f"{r['somatic_auprc']:.3f} ({r['somatic_t5']}/{r['somatic_t10']}/{r['somatic_t20']})",
            f"{r['cys_top1pct']:.2f} / {r['cys_top5pct']:.2f}x",
        ]
        for r in v_loh
    ]
    add_table(
        "Appendix Table A4. Complete 25-Rule Held-Out Validation Scoreboard (COLO829 Active 3 Alleles & HCC1395)",
        ["Ranking Rule", "NUT Bio / Mean", "Held-Out (@0.25%)", "P@500", "CTAs", "Somatic (5/10/20)", "Cys 1% / 5%"],
        t_a4,
        [2.32, 0.84, 0.86, 0.46, 0.44, 1.00, 0.82],
        appendix=True,
    )

    # Appendix Table A5: Complete 13-row Class I NetMHCpan 4.2c vs 4.2f
    t_a5, a5_hi, a5_good = [], set(), set()
    for idx, r in enumerate(e8["class1_head_to_head"]):
        if r["val_fp500_short_c_pct"] >= 20.0:
            a5_hi.add(idx)
        if "4.2f EL (3-aa Flanks, Alanine-Pad)" in r["name"]:
            a5_good.add(idx)
        t_a5.append([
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
        "Appendix Table A5. Complete 13-Configuration Class I NetMHCpan 4.2c vs. 4.2f Audit",
        ["NetMHCpan Configuration", "NUT / Mean", "Held-Out (@0.25%)", "P@500", "C-Term FP%", "CTAs", "Somatic (5/10/20)", "Cys 5%"],
        t_a5,
        [2.06, 0.80, 0.84, 0.44, 0.54, 0.42, 1.10, 0.54],
        highlight_rows=a5_hi,
        good_rows=a5_good,
        appendix=True,
    )

    # Appendix Table A6: Complete 25-configuration Seven-Tool Class II Audit (Matched 12-21 / 39 alleles)
    c2_mt_sorted = sorted(c2_mt["models_matched_12_21_39alleles"], key=lambda r: -r["auprc"])
    t_a6, a6_hi, a6_good = [], set(), set()
    for idx, r in enumerate(c2_mt_sorted):
        if r["fp_top1_terminal_pct"] >= 25.0:
            a6_hi.add(idx)
        if r["name"] in ("CapHLA Class II EL (No-Flank)", "DeepMHCIIpro 1.0.2 EL (3-aa Flanks, Alanine-Pad)", "HLAIIPred (No-Flank)"):
            a6_good.add(idx)
        t_a6.append([
            r["name"],
            f"{r['auprc']:.4f} ({r['mean_allele_auprc']:.4f})",
            f"{r['novel_auprc']:.4f}" if r.get("novel_auprc") is not None else "-",
            f"{r['auroc']:.4f}",
            f"{r['precision_top1pct']:.1f}% ({r['fp_top1_terminal_pct']:.1f}%)",
            f"{r['recall_decoy_5pct']:.1f}%",
            f"{r['by_locus']['HLA-DR']['auprc']:.3f}/{r['by_locus']['HLA-DQ']['auprc']:.3f}/{r['by_locus']['HLA-DP']['auprc']:.3f}",
        ])
    add_table(
        "Appendix Table A6. Complete 25-Configuration Seven-Tool Class II Audit (Matched 12–21-mers, 39 Alleles, 87,450 Rows)",
        ["Class II Predictor Configuration", "Pooled (Macro)", "Novel", "AUROC", "P@1% (Term FP)", "R@5%", "DR / DQ / DP"],
        t_a6,
        [2.26, 0.88, 0.48, 0.48, 0.88, 0.46, 0.88],
        highlight_rows=a6_hi,
        good_rows=a6_good,
        appendix=True,
    )

    # Appendix Table A7: Top Class II Ensembles + MEROPS Endolysosomal Ablation
    t_a7_ens, a7_good = [], set()
    for idx, r in enumerate(c2_mt["ensembles_matched"][:12]):
        if r.get("open_source") and idx < 3:
            a7_good.add(idx)
        t_a7_ens.append([
            r["name"],
            "Open" if r.get("open_source") else "Acad/NC",
            f"{r['auprc']:.4f} ({r['mean_allele_auprc']:.4f})",
            f"{r['novel_auprc']:.4f} ({r['novel_auroc']:.3f})",
            f"{r['auroc']:.4f}",
            f"{r['precision_top1pct']:.1f}%",
            f"{r['recall_decoy_5pct']:.1f}%",
            f"{r['by_locus']['HLA-DR']['auprc']:.3f}/{r['by_locus']['HLA-DQ']['auprc']:.3f}/{r['by_locus']['HLA-DP']['auprc']:.3f}",
        ])
    for r in c2_mt["merops_ablation"]:
        t_a7_ens.append([
            r["name"],
            "MEROPS",
            f"{r['auprc']:.4f} ({r['mean_allele_auprc']:.4f})",
            "-",
            f"{r['auroc']:.4f}",
            f"{r['precision_top1pct']:.1f}%",
            f"{r['recall_decoy_5pct']:.1f}%",
            f"{r['by_locus']['HLA-DR']['auprc']:.3f}/{r['by_locus']['HLA-DQ']['auprc']:.3f}/{r['by_locus']['HLA-DP']['auprc']:.3f}",
        ])
    add_table(
        "Appendix Table A7. Top 12 Class II Inverse-Rank Ensembles and MEROPS Cathepsin L / Legumain Ablation (Matched 12–21-mers, 39 Alleles)",
        ["Ensemble or MEROPS Cleavage Ablation", "Type", "Pooled (Macro)", "Novel (AUROC)", "AUROC", "P@1%", "R@5%", "DR / DQ / DP"],
        t_a7_ens,
        [2.08, 0.62, 0.84, 0.80, 0.54, 0.44, 0.44, 0.98],
        good_rows=a7_good,
        appendix=True,
    )

    # Appendix Table A8: Complete 19-row Mechanistic Comparison
    t_a8 = [
        [
            MECH_DISPLAY_MAP.get(r["name"], _pin_nmp(r["name"])),
            f"{r['nut_astral_auprc']:.3f}",
            f"{r['full_2line_auprc']:.3f} ({r['full_2line_auprc_025']:.3f})",
            f"{r['full_p500']:.1f}%",
            f"{r['cta_auprc']:.3f}",
            f"{r['somatic_auprc']:.3f}",
            f"{r['prm_rho']:+.2f}",
            f"{r['cys_top5pct']:.2f}x",
        ]
        for r in e7["models"]
    ]
    add_table(
        "Appendix Table A8. Complete 19-Model Mechanistic Cascade vs. MS-Trained Comparison",
        ["Model / Mechanistic Cascade", "NUT Bio", "Held-Out (@0.25%)", "P@500", "CTAs", "Somatic", "PRM rho", "Cys 5%"],
        t_a8,
        [2.44, 0.68, 0.86, 0.46, 0.46, 0.52, 0.54, 0.58],
        appendix=True,
    )

    if _page_map is None:
        recorded: dict[str, int] = {}
        pass1_doc = _AnchoredDocTemplate(
            io.BytesIO(),
            page_map=recorded,
            pagesize=letter,
            leftMargin=MARGIN_X_IN * inch,
            rightMargin=MARGIN_X_IN * inch,
            topMargin=MARGIN_Y_IN * inch,
            bottomMargin=MARGIN_Y_IN * inch,
            title="Full-Proteome MHC Epitope Prioritization (Living Technical Report)",
        )
        pass1_doc.build(story, onFirstPage=_draw_running_chrome, onLaterPages=_draw_running_chrome)
        return build_report(data, _page_map=recorded)

    OUT_MD.write_text("\n".join(md_lines) + "\n")
    doc = _AnchoredDocTemplate(
        str(OUT_PDF),
        page_map={},
        pagesize=letter,
        leftMargin=MARGIN_X_IN * inch,
        rightMargin=MARGIN_X_IN * inch,
        topMargin=MARGIN_Y_IN * inch,
        bottomMargin=MARGIN_Y_IN * inch,
        title="Full-Proteome MHC Epitope Prioritization (Living Technical Report)",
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
