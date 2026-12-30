"""Proteome-wide epitope prediction diagnostic report generator (PDF + component PNGs).

Analyzes any proteome-wide MHC Class I presentation prediction table (for example,
outputs from ``topiary predict-proteome`` or the ``tsamerge`` unified Ensembl archive)
in either **prediction-only mode** or **MS-validated benchmark mode** (when an
immunopeptidomics detection column such as ``is_ms_hit``, ``is_ms_bioworks_astral``,
or ``is_ms_biognosys`` is present or supplied via ``ms_col``).

Outputs into ``output_dir``:
- ``proteome_report.pdf``: Multi-page scientific summary PDF embedding every figure,
  allele LOH / depletion audit table, tryptic background QC, predictor scoreboard,
  chemistry bias table, and top-ranked candidate preview.
- ``figures/*.png``: Independent 300-DPI single-panel PNG figures suitable for slides,
  blog posts, or manuscripts.
- ``proteome_report_summary.json``: Complete machine-readable summary of all metrics.
"""

from __future__ import annotations

import importlib
import json
import logging
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from xml.sax.saxutils import escape

from .scoring import normalize_hla_allele

logger = logging.getLogger(__name__)

KYTE_DOOLITTLE: dict[str, float] = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# Known predictor column mappings: (canonical_id, display_name, rank_candidates, allele_candidates, score_candidates, is_ba)
KNOWN_PREDICTOR_SPECS: tuple[tuple[str, str, tuple[str, ...], tuple[str, ...], tuple[str, ...], bool], ...] = (
    (
        "mhcflurry_pres",
        "MHCflurry Flanked",
        ("mhcflurry_pres_pr", "mf_flank_pres_pct"),
        ("mhcflurry_best_allele", "mf_flank_best_allele"),
        ("mhcflurry_pres", "mf_flank_pres"),
        False,
    ),
    (
        "mhcflurry_pres_no_flank",
        "MHCflurry No-Flank",
        ("mhcflurry_pres_pr_no_flank", "mf_noflank_pres_pct", "mf_pres_pct"),
        ("mhcflurry_best_allele_no_flank", "mf_noflank_best_allele", "mf_pres_best_allele"),
        ("mhcflurry_pres_no_flank", "mf_noflank_pres", "mf_pres"),
        False,
    ),
    (
        "mhcprime",
        "MHCPrime",
        ("mhcprime_pr", "mhcprime_pct"),
        ("mhcprime_best_allele",),
        ("mhcprime_score",),
        False,
    ),
    (
        "hlapollo",
        "HLApollo",
        ("hlapollo_pr", "hlapollo_global_pct", "hlapollo_per_allele_pct"),
        ("hlapollo_best_allele", "hlapollo_global_best_allele"),
        ("hlapollo_logit",),
        False,
    ),
    (
        "netmhcpan_el",
        "NetMHCpan EL",
        ("netmhcpan_el_pr", "netmhcpan42_el_pr", "nmp42_el_pct"),
        ("netmhcpan_best_allele", "netmhcpan_el_best_allele", "nmp42_el_best_allele"),
        ("netmhcpan_el", "nmp42_el", "nmp42_el_score"),
        False,
    ),
    (
        "bigmhc_el",
        "BigMHC EL",
        ("bigmhc_el_pr", "bigmhc_el_pct"),
        ("bigmhc_el_best_allele", "bigmhc_best_allele"),
        ("bigmhc_el",),
        False,
    ),
    (
        "caphla_el",
        "CapHLA EL",
        ("caphla_el_pr", "caphla_el_pct"),
        ("caphla_el_best_allele", "caphla_best_allele"),
        ("caphla_el",),
        False,
    ),
    (
        "netmhcpan_ba",
        "NetMHCpan BA",
        ("netmhcpan_ba_pr", "netmhcpan42_ba_pr", "nmp42_ba_pct"),
        ("netmhcpan_ba_best_allele", "nmp42_ba_best_allele", "netmhcpan_best_allele"),
        ("netmhcpan_ba", "nmp42_ba_nm"),
        True,
    ),
    (
        "mhcflurry_ba",
        "MHCflurry BA",
        ("mhcflurry_ba_pr", "mf_flank_aff_pct", "mf_aff_pct"),
        ("mhcflurry_ba_best_allele", "mf_flank_best_allele", "mf_aff_best_allele"),
        ("mhcflurry_ba", "mf_flank_aff_nm", "mf_aff_nm"),
        True,
    ),
)


@dataclass(frozen=True)
class AlleleDepletionRecord:
    """Per-allele strong-binder MS recovery and functional LOH flag."""

    allele: str
    locus: str
    n_strong_binders: int
    n_strong_binder_hits: int
    recovery_top01_pct: float
    total_hits: int
    hit_share_pct: float
    vs_best_ab_ratio: float
    vs_same_locus_ratio: float
    flagged_loh: bool
    motif_p2: str = ""
    motif_p9: str = ""


@dataclass(frozen=True)
class TrypticQcSummary:
    """Non-binder tail and full-tryptic contamination QC summary for an MS dataset."""

    total_hits: int
    n_nonbinders: int
    nonbinder_pct: float
    nonbinder_rank_cutoff: float
    p99_binder_rank: float
    c_term_kr_pct: float
    prev_aa_kr_pct: float
    full_tryptic_pct: float
    flagged_tryptic_carryover: bool
    top_nonbinder_genes: dict[str, int] = field(default_factory=dict)


@dataclass(frozen=True)
class ChemistryBiasRecord:
    """Cysteine and physicochemical MS-observability / predictor selection ratio."""

    label: str
    cys_top1_ratio: float
    cys_top5_ratio: float
    met_top5_ratio: float
    hydrophilic_top5_ratio: float
    p1_basic_top5_ratio: float


@dataclass(frozen=True)
class PredictorMetricRecord:
    """Ranking accuracy metrics for a solo predictor or ensemble rule."""

    name: str
    auprc: float
    auprc_prev_matched: float
    auroc: float
    precision_at_k: float
    precision_at_k_prev_matched: float
    cta_auprc: float | None = None
    cys_top1_ratio: float | None = None
    cys_top5_ratio: float | None = None


@dataclass(frozen=True)
class ProteomeReportResult:
    """Artifacts and metrics returned by :func:`generate_proteome_report`."""

    sample_id: str
    mode: str
    output_dir: Path
    pdf_path: Path
    summary_json_path: Path
    figure_paths: dict[str, Path]
    n_rows: int
    n_genes: int
    n_ms_hits: int
    prevalence_pct: float
    flagged_loh_alleles: tuple[str, ...]
    allele_audit: tuple[AlleleDepletionRecord, ...]
    tryptic_qc: TrypticQcSummary | None
    predictor_metrics: tuple[PredictorMetricRecord, ...]
    germline_predictor_metrics: tuple[PredictorMetricRecord, ...]
    chemistry_bias: tuple[ChemistryBiasRecord, ...]

    def to_dict(self) -> dict[str, Any]:
        """Serialize the complete report summary into plain JSON-compatible primitives."""
        return {
            "sample_id": self.sample_id,
            "mode": self.mode,
            "output_dir": str(self.output_dir),
            "pdf_path": str(self.pdf_path),
            "summary_json_path": str(self.summary_json_path),
            "figure_paths": {k: str(v) for k, v in self.figure_paths.items()},
            "n_rows": self.n_rows,
            "n_genes": self.n_genes,
            "n_ms_hits": self.n_ms_hits,
            "prevalence_pct": self.prevalence_pct,
            "flagged_loh_alleles": list(self.flagged_loh_alleles),
            "allele_audit": [asdict(r) for r in self.allele_audit],
            "tryptic_qc": asdict(self.tryptic_qc) if self.tryptic_qc is not None else None,
            "predictor_metrics": [asdict(r) for r in self.predictor_metrics],
            "germline_predictor_metrics": [asdict(r) for r in self.germline_predictor_metrics],
            "chemistry_bias": [asdict(r) for r in self.chemistry_bias],
        }


# ---------------------------------------------------------------------------
# Pure-NumPy exact evaluation metrics (no scikit-learn dependency required)
# ---------------------------------------------------------------------------

def load_report_dependencies() -> tuple[Any, Any, Any, Any]:
    """Import optional numerical, plotting, and PDF dependencies with clear guidance."""
    try:
        np = importlib.import_module("numpy")
        pd = importlib.import_module("pandas")
        matplotlib = importlib.import_module("matplotlib")
        matplotlib.use("Agg")
        plt = importlib.import_module("matplotlib.pyplot")
        reportlab_platypus = importlib.import_module("reportlab.platypus")
    except ImportError as exc:
        raise ImportError(
            "Proteome PDF/PNG reporting requires numpy, pandas, pyarrow, matplotlib, and reportlab. "
            "Install with `pip install 'tsamerge[report]'`."
        ) from exc
    return np, pd, plt, reportlab_platypus


def compute_average_precision(
    y_true: Any,
    scores: Any,
    *,
    target_prevalence: float | None = None,
) -> float:
    """Compute exact step-function average precision (AUPRC), optionally prevalence-matched.

    Parameters
    ----------
    y_true : array-like of {0, 1}
        Binary ground-truth detection indicator.
    scores : array-like of float
        Higher-is-better ranking scores.
    target_prevalence : float, optional
        If provided (e.g. ``0.0025`` for 0.25%), analytically reweights negative
        examples so the effective positive base rate equals ``target_prevalence``.

    Returns
    -------
    float
        Exact area under the precision-recall curve in ``[0.0, 1.0]``.
    """
    np = importlib.import_module("numpy")
    y = np.asarray(y_true, dtype=np.int8)
    s = np.nan_to_num(np.asarray(scores, dtype=np.float64), nan=-1e12, posinf=1e12, neginf=-1e12)
    n_pos = int(y.sum())
    if len(y) == 0 or n_pos == 0:
        return 0.0
    if n_pos == len(y):
        return 1.0

    w_neg = 1.0
    if target_prevalence is not None:
        prev = float(n_pos) / float(len(y))
        w_neg = (prev / (1.0 - prev)) / (target_prevalence / (1.0 - target_prevalence))

    order = np.argsort(-s, kind="mergesort")
    y_ord = y[order]
    s_ord = s[order]
    w_ord = np.where(y_ord == 1, 1.0, w_neg)

    # Collapse ties cleanly (standard scikit-learn step-function AUPRC definition)
    distinct_idx = np.where(np.diff(s_ord) != 0)[0]
    threshold_idxs = np.concatenate([distinct_idx, np.array([len(s_ord) - 1])])
    tps = np.cumsum(y_ord, dtype=np.float64)[threshold_idxs]
    totals = np.cumsum(w_ord, dtype=np.float64)[threshold_idxs]
    precisions = tps / np.maximum(totals, 1e-12)
    recalls = tps / float(n_pos)
    prev_recalls = np.concatenate([np.array([0.0]), recalls[:-1]])
    return float(np.sum((recalls - prev_recalls) * precisions))


def compute_auroc(y_true: Any, scores: Any) -> float:
    """Compute exact tie-aware AUROC via Mann-Whitney U rank sum in pure NumPy.

    Parameters
    ----------
    y_true : array-like of {0, 1}
        Binary ground-truth labels.
    scores : array-like of float
        Higher-is-better scores.

    Returns
    -------
    float
        Area under the ROC curve in ``[0.0, 1.0]``.
    """
    np = importlib.import_module("numpy")
    y = np.asarray(y_true, dtype=np.int8)
    s = np.nan_to_num(np.asarray(scores, dtype=np.float64), nan=-1e12, posinf=1e12, neginf=-1e12)
    n_pos = int(y.sum())
    n_neg = len(y) - n_pos
    if n_pos == 0 or n_neg == 0:
        return 0.5

    order = np.argsort(s, kind="mergesort")
    s_ord = s[order]
    y_ord = y[order]
    n = len(s_ord)
    # Assign exact average 1-based ranks in pure vectorized NumPy (only touch tied runs!)
    ranks = np.arange(1, n + 1, dtype=np.float64)
    diff = np.empty(n, dtype=bool)
    diff[0] = True
    diff[1:] = s_ord[1:] != s_ord[:-1]
    starts = np.flatnonzero(diff)
    ends = np.empty_like(starts)
    ends[:-1] = starts[1:]
    ends[-1] = n
    for idx in np.flatnonzero((ends - starts) > 1):
        s0 = int(starts[idx])
        e0 = int(ends[idx])
        ranks[s0:e0] = 0.5 * (s0 + 1 + e0)
    rank_sum_pos = float(ranks[y_ord == 1].sum())
    u_stat = rank_sum_pos - n_pos * (n_pos + 1) / 2.0
    return float(u_stat / (n_pos * n_neg))


def compute_precision_at_k(
    y_true: Any,
    scores: Any,
    k: int = 500,
    *,
    target_prevalence: float | None = None,
) -> float:
    """Compute Top-k precision (%) optionally prevalence-matched at ``target_prevalence``.

    Parameters
    ----------
    y_true : array-like of {0, 1}
        Binary ground-truth detection labels.
    scores : array-like of float
        Higher-is-better scores.
    k : int
        Number of top candidates inspected (default 500).
    target_prevalence : float, optional
        If provided, reweights negatives analytically to ``target_prevalence`` at the
        same top fraction ``k / N``.

    Returns
    -------
    float
        Precision in percent ``[0.0, 100.0]``.
    """
    np = importlib.import_module("numpy")
    y = np.asarray(y_true, dtype=np.int8)
    s = np.nan_to_num(np.asarray(scores, dtype=np.float64), nan=-1e12, posinf=1e12, neginf=-1e12)
    if len(y) == 0:
        return 0.0
    k_eff = max(1, min(int(k), len(y)))
    if target_prevalence is None:
        idx = np.argpartition(-s, k_eff - 1)[:k_eff]
        return float(100.0 * y[idx].mean())

    n_pos = int(y.sum())
    if n_pos == 0 or n_pos == len(y):
        return 0.0 if n_pos == 0 else 100.0
    prev = float(n_pos) / float(len(y))
    w_neg = (prev / (1.0 - prev)) / (target_prevalence / (1.0 - target_prevalence))
    order = np.argsort(-s, kind="mergesort")
    y_ord = y[order]
    w_ord = np.where(y_ord == 1, 1.0, w_neg)
    target_w = k_eff * (float(w_ord.sum()) / float(len(y_ord)))
    csum = np.cumsum(w_ord)
    cut = max(1, min(int(np.searchsorted(csum, target_w, side="right")), len(y_ord)))
    return float(100.0 * y_ord[:cut].sum() / max(float(csum[cut - 1]), 1e-12))


# ---------------------------------------------------------------------------
# Schema detection & LOH / QC / Chemistry audits
# ---------------------------------------------------------------------------

def detect_proteome_columns(df_or_columns: Any, *, ms_col: str | None = None) -> dict[str, Any]:
    """Detect standard peptide, expression, processing, MS, and predictor columns.

    Supports both canonical ``tsamerge`` column names and ``topiary predict-proteome`` /
    unified archive layouts.

    Parameters
    ----------
    df_or_columns : pandas.DataFrame or iterable of str
        Input proteome prediction table or its sequence of column names (for example
        from ``pyarrow.parquet.read_schema(path).names``).
    ms_col : str, optional
        Explicit binary MS detection column name. Auto-detected when omitted.

    Returns
    -------
    dict
        Resolved column mapping including a ``predictors`` dictionary keyed by
        canonical predictor ID.
    """
    cols = set(df_or_columns.columns) if hasattr(df_or_columns, "columns") else set(df_or_columns)

    def _first(candidates: Sequence[str]) -> str | None:
        for c in candidates:
            if c in cols:
                return c
        return None

    resolved_ms = ms_col if (ms_col and ms_col in cols) else _first(
        ("is_ms_bioworks_astral", "is_ms_biognosys", "is_ms_hit", "ms_hit", "is_detected", "detected")
    )
    predictors: dict[str, dict[str, Any]] = {}
    for pid, label, rank_cands, al_cands, score_cands, is_ba in KNOWN_PREDICTOR_SPECS:
        rcol = _first(rank_cands)
        if rcol is None:
            continue
        predictors[pid] = {
            "id": pid,
            "label": label,
            "rank_col": rcol,
            "allele_col": _first(al_cands),
            "score_col": _first(score_cands),
            "is_ba": is_ba,
        }

    return {
        "peptide_col": _first(("peptide", "bare_peptide", "sequence")) or "peptide",
        "gene_col": _first(("primary_gene", "gene", "gene_name", "gene_symbol")),
        "gene_id_col": _first(("primary_gene_id", "gene_id")),
        "n_flank_col": _first(("n_flank", "n_flank_15", "prev_aa")),
        "c_flank_col": _first(("c_flank", "c_flank_15", "next_aa")),
        "length_col": _first(("length", "peptide_length")),
        "tpm_col": _first(("peptide_tpm", "tpm", "alt_tpm", "bulk_gene_tpm", "gene_tpm")),
        "bulk_tpm_col": _first(("bulk_gene_tpm", "gene_tpm", "tpm")),
        "te_col": _first(("simple_te_human", "ribonn_te", "simple_te_joint", "translation_efficiency")),
        "pepsickle_col": _first(("pep_human_nterm_cterm", "pepsickle_human_nterm_cterm", "pep_human_cterm", "pepsickle_cterm")),
        "mf_proc_col": _first(("mhcflurry_proc", "mf_flank_proc")),
        "cta_col": _first(("is_cta", "cta")),
        "ms_col": resolved_ms,
        "predictors": predictors,
    }


def required_proteome_columns(
    schema: Mapping[str, Any],
    *,
    available_columns: Sequence[str] | None = None,
) -> list[str]:
    """Return the minimal deduplicated list of columns needed by a proteome report.

    Used to project Parquet files down to strictly required columns before reading,
    keeping peak memory well below 1 GB on multi-million-row full proteomes.

    Parameters
    ----------
    schema : Mapping[str, Any]
        Schema dictionary returned by :func:`detect_proteome_columns`.
    available_columns : sequence of str, optional
        Optional sequence of columns actually present in the file to filter against.

    Returns
    -------
    list[str]
        Ordered deduplicated column names required for report generation.
    """
    avail = set(available_columns) if available_columns is not None else None
    seen: set[str] = set()
    needed: list[str] = []

    def _add(col: str | None) -> None:
        if not col or col in seen:
            return
        if avail is not None and col not in avail:
            return
        seen.add(col)
        needed.append(col)

    for key in (
        "peptide_col",
        "gene_col",
        "gene_id_col",
        "n_flank_col",
        "c_flank_col",
        "length_col",
        "tpm_col",
        "bulk_tpm_col",
        "te_col",
        "pepsickle_col",
        "mf_proc_col",
        "cta_col",
        "ms_col",
    ):
        _add(schema.get(key))

    for pinfo in schema.get("predictors", {}).values():
        _add(pinfo.get("rank_col"))
        _add(pinfo.get("allele_col"))
        _add(pinfo.get("score_col"))

    return needed


def _extract_hla_locus(allele: str) -> str:
    norm = normalize_hla_allele(allele) if allele else ""
    if "*" in norm:
        return norm.split("*", 1)[0]
    return norm[:5] if norm.startswith("HLA-") else norm


def audit_allele_depletion(
    df: Any,
    *,
    allele_col: str,
    rank_col: str,
    ms_col: str,
    tpm_col: str | None = None,
    cta_col: str | None = None,
    peptide_col: str = "peptide",
    rank_cutoff: float = 0.10,
    min_tpm: float = 10.0,
    max_best_ab_ratio: float = 0.08,
    max_same_locus_ratio: float = 0.32,
) -> list[AlleleDepletionRecord]:
    """Audit per-allele strong-binder MS recovery to detect functional HLA LOH or silencing.

    An allele is flagged as severely depleted / functionally lost when its Top-0.1%
    strong-binder MS recovery (at ``TPM >= 10`` when expression is available) is both
    below ``max_best_ab_ratio`` (default 8%) of the sample's best HLA-A/B allele and at
    or below ``max_same_locus_ratio`` (default 32%) of its sister allele at the same locus.

    Parameters
    ----------
    df : pandas.DataFrame
        Proteome prediction table containing allele calls, percentile ranks, and MS labels.
    allele_col : str
        Column holding per-peptide best HLA allele calls.
    rank_col : str
        Column holding percentile ranks (lower is stronger).
    ms_col : str
        Binary MS detection column.
    tpm_col : str, optional
        Expression column in TPM for filtering to expressed proteins (``>= min_tpm``).
    cta_col : str, optional
        Optional CTA indicator column; when present, Non-CTA rows (``== 0``) are used.
    peptide_col : str
        Peptide sequence column used for 9-mer P2/P9 anchor motif verification.
    rank_cutoff : float
        Strong-binder percentile rank threshold (default ``0.10``).
    min_tpm : float
        Minimum expression TPM threshold (default ``10.0``).
    max_best_ab_ratio : float
        Maximum recovery ratio relative to best HLA-A/B allele to trigger LOH flag.
    max_same_locus_ratio : float
        Maximum recovery ratio relative to same-locus sister allele to trigger LOH flag.

    Returns
    -------
    list[AlleleDepletionRecord]
        One audit record per unique non-empty HLA allele, sorted alphabetically.
    """
    sub = df[df[cta_col] == 0] if (cta_col and cta_col in df.columns) else df
    y_all = sub[ms_col].fillna(0).astype(int)
    tot_hits = int(y_all.sum())
    alleles = sorted(a for a in sub[allele_col].dropna().astype(str).unique() if a.strip())
    if not alleles:
        return []

    sb_mask = sub[rank_col].astype(float) <= rank_cutoff
    if tpm_col and tpm_col in sub.columns:
        sb_mask = sb_mask & (sub[tpm_col].fillna(0.0).astype(float) >= min_tpm)
    sb_df = sub[sb_mask]

    raw_rows: list[dict[str, Any]] = []
    for allele in alleles:
        loc = _extract_hla_locus(allele)
        a_sb = sb_df[sb_df[allele_col].astype(str) == allele]
        a_all = sub[sub[allele_col].astype(str) == allele]
        n_sb = int(len(a_sb))
        h_sb = int(a_sb[ms_col].fillna(0).astype(int).sum()) if n_sb else 0
        rec = 100.0 * h_sb / max(n_sb, 1)
        h_all = int(a_all[ms_col].fillna(0).astype(int).sum())
        share = 100.0 * h_all / max(tot_hits, 1)
        hits9 = [
            p for p in a_all.loc[a_all[ms_col].fillna(0).astype(int) == 1, peptide_col].astype(str)
            if len(p) == 9
        ]
        p2 = ", ".join(f"{aa}:{round(100 * c / len(hits9))}%" for aa, c in Counter(p[1] for p in hits9).most_common(2)) if hits9 else "-"
        p9 = ", ".join(f"{aa}:{round(100 * c / len(hits9))}%" for aa, c in Counter(p[-1] for p in hits9).most_common(2)) if hits9 else "-"
        raw_rows.append({
            "allele": allele, "locus": loc, "n_sb": n_sb, "h_sb": h_sb,
            "rec": rec, "h_all": h_all, "share": share, "p2": p2, "p9": p9,
        })

    ab_recs = [r["rec"] for r in raw_rows if r["locus"] in ("HLA-A", "HLA-B")]
    max_ab = max(ab_recs) if ab_recs else max(r["rec"] for r in raw_rows)
    loc_max: dict[str, float] = {}
    for r in raw_rows:
        loc_max[r["locus"]] = max(loc_max.get(r["locus"], 0.0), r["rec"])

    records: list[AlleleDepletionRecord] = []
    for r in raw_rows:
        vs_ab = float(r["rec"] / max(max_ab, 1e-9)) if max_ab > 0 else 1.0
        vs_loc = float(r["rec"] / max(loc_max.get(r["locus"], 0.0), 1e-9)) if loc_max.get(r["locus"], 0.0) > 0 else 1.0
        flagged = bool(max_ab > 0 and vs_ab < max_best_ab_ratio and vs_loc <= max_same_locus_ratio)
        records.append(
            AlleleDepletionRecord(
                allele=r["allele"],
                locus=r["locus"],
                n_strong_binders=r["n_sb"],
                n_strong_binder_hits=r["h_sb"],
                recovery_top01_pct=round(r["rec"], 3),
                total_hits=r["h_all"],
                hit_share_pct=round(r["share"], 2),
                vs_best_ab_ratio=round(vs_ab, 3),
                vs_same_locus_ratio=round(vs_loc, 3),
                flagged_loh=flagged,
                motif_p2=r["p2"],
                motif_p9=r["p9"],
            )
        )
    return records


def audit_tryptic_contamination(
    df: Any,
    *,
    peptide_col: str,
    n_flank_col: str | None,
    rank_col: str,
    ms_col: str,
    gene_col: str | None = None,
    cta_col: str | None = None,
    nonbinder_rank_cutoff: float = 5.0,
) -> TrypticQcSummary:
    """Quantify non-binder fraction and full-tryptic (Prev & C-term K/R) background in MS hits.

    Parameters
    ----------
    df : pandas.DataFrame
        Proteome prediction table with MS hits and eluted-ligand percentile ranks.
    peptide_col : str
        Peptide sequence column.
    n_flank_col : str, optional
        N-terminal flanking sequence column (last character is the preceding protein residue).
    rank_col : str
        Primary eluted-ligand percentile rank column.
    ms_col : str
        Binary MS hit indicator column.
    gene_col : str, optional
        Gene symbol column for reporting top non-binder source genes.
    cta_col : str, optional
        Optional CTA indicator column (evaluates Non-CTA rows when present).
    nonbinder_rank_cutoff : float
        Percentile rank above which an MS hit is counted as a non-binder (default ``5.0``).

    Returns
    -------
    TrypticQcSummary
        Diagnostic summary flagging tryptic carryover when non-binders exceed 5% of hits
        and at least 35% of non-binders are full-tryptic (or C-term K/R >= 50% without flanks).
    """
    np = importlib.import_module("numpy")
    sub = df[df[cta_col] == 0] if (cta_col and cta_col in df.columns) else df
    hits = sub[sub[ms_col].fillna(0).astype(int) == 1]
    total_hits = int(len(hits))
    if total_hits == 0:
        return TrypticQcSummary(0, 0, 0.0, nonbinder_rank_cutoff, 0.0, 0.0, 0.0, 0.0, False, {})

    ranks = hits[rank_col].astype(float).to_numpy()
    p99 = float(np.nanpercentile(ranks, 99)) if np.any(np.isfinite(ranks)) else 0.0
    nb = hits[hits[rank_col].astype(float) > nonbinder_rank_cutoff]
    n_nb = int(len(nb))
    nb_pct = 100.0 * n_nb / total_hits

    if n_nb == 0:
        return TrypticQcSummary(total_hits, 0, 0.0, nonbinder_rank_cutoff, round(p99, 2), 0.0, 0.0, 0.0, False, {})

    c_kr = nb[peptide_col].astype(str).str[-1].isin(["K", "R"]).to_numpy()
    c_kr_pct = float(100.0 * c_kr.mean())
    if n_flank_col and n_flank_col in nb.columns:
        prev_kr = nb[n_flank_col].fillna("").astype(str).str[-1:].isin(["K", "R"]).to_numpy()
        prev_kr_pct = float(100.0 * prev_kr.mean())
        full_tryp_pct = float(100.0 * (c_kr & prev_kr).mean())
        flagged = bool(nb_pct >= 5.0 and full_tryp_pct >= 35.0)
    else:
        prev_kr_pct = 0.0
        full_tryp_pct = 0.0
        flagged = bool(nb_pct >= 5.0 and c_kr_pct >= 50.0)

    top_genes: dict[str, int] = {}
    if gene_col and gene_col in nb.columns:
        top_genes = {str(k): int(v) for k, v in nb[gene_col].value_counts().head(6).items()}

    return TrypticQcSummary(
        total_hits=total_hits,
        n_nonbinders=n_nb,
        nonbinder_pct=round(nb_pct, 2),
        nonbinder_rank_cutoff=nonbinder_rank_cutoff,
        p99_binder_rank=round(p99, 2),
        c_term_kr_pct=round(c_kr_pct, 1),
        prev_aa_kr_pct=round(prev_kr_pct, 1),
        full_tryptic_pct=round(full_tryp_pct, 1),
        flagged_tryptic_carryover=flagged,
        top_nonbinder_genes=top_genes,
    )


def mask_loh_alleles(
    df: Any,
    loh_alleles: Sequence[str],
    *,
    schema: Mapping[str, Any] | None = None,
    inplace: bool = False,
) -> Any:
    """Mask LOH alleles to non-binder values across all predictors while preserving all rows.

    Preserves the full candidate row universe so positive base rate is never distorted.
    Set ``inplace=True`` to avoid duplicating large multi-million-row DataFrames.
    """
    if not loh_alleles:
        return df
    np = importlib.import_module("numpy")
    loh_norm = {normalize_hla_allele(a) for a in loh_alleles} | set(loh_alleles)
    out = df if inplace else df.copy()
    resolved = schema if schema is not None else detect_proteome_columns(df)
    for pinfo in resolved["predictors"].values():
        acol = pinfo["allele_col"]
        if not acol or acol not in out.columns:
            continue
        m = out[acol].fillna("").astype(str).isin(loh_norm).to_numpy()
        if not m.any():
            continue
        rcol = pinfo["rank_col"]
        if rcol and rcol in out.columns:
            arr = out[rcol].to_numpy(np.float64, copy=True)
            arr[m] = 100.0
            out[rcol] = arr
        scol = pinfo["score_col"]
        if scol and scol in out.columns:
            arr = out[scol].to_numpy(np.float64, copy=True)
            arr[m] = 50000.0 if pinfo["is_ba"] else 0.0
            out[scol] = arr
        al_arr = out[acol].astype(str).to_numpy(copy=True)
        al_arr[m] = ""
        out[acol] = al_arr
    return out


def compute_abundance_factor(df: Any, *, schema: Mapping[str, Any]) -> Any:
    """Compute canonical concave abundance factor ``log2(1 + peptide_tpm * exp(0.5 * te))``."""
    np = importlib.import_module("numpy")
    tpm_col = schema.get("tpm_col")
    if not tpm_col or tpm_col not in df.columns:
        return np.ones(len(df), dtype=np.float64)
    tpm = df[tpm_col].fillna(0.0).to_numpy(np.float64)
    te_col = schema.get("te_col")
    if te_col and te_col in df.columns:
        te = df[te_col].to_numpy(np.float64)
        te_mult = np.where(np.isfinite(te), np.exp(0.5 * np.clip(te, -4.0, 4.0)), 1.0)
    else:
        te_mult = 1.0
    return np.log2(1.0 + np.maximum(tpm * te_mult, 0.0))


def _locus_weight_array(df: Any, allele_col: str | None) -> Any:
    np = importlib.import_module("numpy")
    if not allele_col or allele_col not in df.columns:
        return np.ones(len(df), dtype=np.float64)
    s = df[allele_col].fillna("").astype(str)
    return np.where((s.str.startswith("HLA-C") | s.str.startswith("C*")).to_numpy(), 0.50, 1.0)


def _inv_rank_array(df: Any, rank_col: str, floor: float = 0.01) -> Any:
    np = importlib.import_module("numpy")
    r = df[rank_col].to_numpy(np.float64)
    return np.where(np.isfinite(r), 1.0 / (np.maximum(r, 0.0) + floor), 0.0)


def build_standard_score_vectors(df: Any, *, schema: Mapping[str, Any]) -> dict[str, Any]:
    """Build uncompressed single-predictor and recommended ensemble score vectors."""
    np = importlib.import_module("numpy")
    abund = compute_abundance_factor(df, schema=schema)
    preds = schema["predictors"]
    pep_col = schema["peptide_col"]
    has_cys = df[pep_col].astype(str).str.contains("C", regex=False).to_numpy()
    pepsickle_col = schema.get("pepsickle_col")
    if pepsickle_col and pepsickle_col in df.columns:
        pep_raw = df[pepsickle_col].to_numpy(np.float64)
        pep_mult = np.where(np.isfinite(pep_raw), np.clip(pep_raw, 0.05, 1.0) ** 0.15, 0.50 ** 0.15)
    else:
        pep_mult = np.ones(len(df), dtype=np.float64)

    vectors: dict[str, Any] = {}
    ir_cache: dict[str, Any] = {}
    lw_cache: dict[str, Any] = {}
    for pid, pinfo in preds.items():
        ir = _inv_rank_array(df, pinfo["rank_col"])
        lw = _locus_weight_array(df, pinfo["allele_col"])
        ir_cache[pid] = ir
        lw_cache[pid] = lw
        vectors[pinfo["label"]] = lw * ir * abund

    # Open-Source Default: MHCflurry Flanked (50%) x MHCPrime (50%) x Pepsickle^0.15 x Abundance
    if "mhcflurry_pres" in ir_cache and "mhcprime" in ir_cache:
        core_os = (0.5 * lw_cache["mhcflurry_pres"] + 0.5 * lw_cache["mhcprime"]) * np.sqrt(
            ir_cache["mhcflurry_pres"] * ir_cache["mhcprime"]
        ) * pep_mult
        vectors["Open-Source Default (MHCflurry x MHCPrime)"] = core_os * abund
        if "bigmhc_el" in ir_cache:
            core_os3 = (
                (0.43 * lw_cache["mhcflurry_pres"] + 0.43 * lw_cache["mhcprime"] + 0.14 * lw_cache["bigmhc_el"])
                * (np.maximum(ir_cache["mhcflurry_pres"], 1e-6) ** 0.43)
                * (np.maximum(ir_cache["mhcprime"], 1e-6) ** 0.43)
                * (np.maximum(ir_cache["bigmhc_el"], 1e-6) ** 0.14)
                * pep_mult
            )
            vectors["Open-Source 3-Model (43/43/14 + BigMHC EL)"] = core_os3 * abund
        if "netmhcpan_ba" in ir_cache:
            ba_nmp = lw_cache["netmhcpan_ba"] * ir_cache["netmhcpan_ba"]
            vectors["Explicit Cysteine Rescue (50/50 NetMHCpan BA)"] = (
                np.where(has_cys, 0.50 * core_os + 0.50 * ba_nmp, core_os) * abund
            )
        if "hlapollo" in ir_cache:
            core_3 = (
                (lw_cache["mhcflurry_pres"] + lw_cache["mhcprime"] + lw_cache["hlapollo"]) / 3.0
                * ((ir_cache["mhcflurry_pres"] * ir_cache["mhcprime"] * ir_cache["hlapollo"]) ** (1.0 / 3.0))
                * pep_mult
            )
            vectors["Three-Model Equal (MHCflurry x MHCPrime x HLApollo)"] = core_3 * abund
    elif "mhcflurry_pres" in ir_cache and "netmhcpan_el" in ir_cache:
        core_pan = (0.5 * lw_cache["mhcflurry_pres"] + 0.5 * lw_cache["netmhcpan_el"]) * np.sqrt(
            ir_cache["mhcflurry_pres"] * ir_cache["netmhcpan_el"]
        ) * pep_mult
        vectors["Pan-Mammalian (MHCflurry x NetMHCpan EL)"] = core_pan * abund

    return vectors


def audit_chemistry_bias(
    df: Any,
    *,
    peptide_col: str,
    ba_rank_col: str | None,
    ms_col: str | None = None,
    cta_col: str | None = None,
    score_vectors: Mapping[str, Any] | None = None,
) -> list[ChemistryBiasRecord]:
    """Audit Cysteine, Methionine, hydrophilicity, and N-terminal Arg/Lys selection ratios."""
    np = importlib.import_module("numpy")
    sub = df[df[cta_col] == 0] if (cta_col and cta_col in df.columns) else df
    if ba_rank_col and ba_rank_col in sub.columns:
        cond = (sub[ba_rank_col].astype(float) <= 0.50).to_numpy()
    else:
        cond = np.ones(len(sub), dtype=bool)
    if int(cond.sum()) < 50:
        cond = np.ones(len(sub), dtype=bool)

    peps = sub.loc[cond, peptide_col].astype(str)
    has_c = peps.str.contains("C", regex=False).to_numpy()
    has_m = peps.str.contains("M", regex=False).to_numpy()
    p1_rk = peps.str[0].isin(["R", "K"]).to_numpy()
    gravy = np.array([sum(KYTE_DOOLITTLE.get(ch, 0.0) for ch in p) / max(len(p), 1) for p in peps], dtype=np.float64)
    hydro = gravy < -1.5

    def _ratio(mask: Any, flag: Any) -> float:
        base = float(flag.mean())
        if base <= 1e-9 or not mask.any():
            return 1.0
        return round(float(flag[mask].mean() / base), 3)

    records: list[ChemistryBiasRecord] = []
    if ms_col and ms_col in sub.columns:
        y = sub.loc[cond, ms_col].fillna(0).astype(int).to_numpy() == 1
        if y.any():
            records.append(
                ChemistryBiasRecord(
                    label="Observed Mass Spectrometry Hits",
                    cys_top1_ratio=_ratio(y, has_c),
                    cys_top5_ratio=_ratio(y, has_c),
                    met_top5_ratio=_ratio(y, has_m),
                    hydrophilic_top5_ratio=_ratio(y, hydro),
                    p1_basic_top5_ratio=_ratio(y, p1_rk),
                )
            )

    if score_vectors:
        noncta_idx = (df[cta_col] == 0).to_numpy() if (cta_col and cta_col in df.columns) else np.ones(len(df), dtype=bool)
        for label, full_sc in score_vectors.items():
            sc = np.nan_to_num(np.asarray(full_sc, dtype=np.float64)[noncta_idx][cond], nan=-1e12)
            n = len(sc)
            k1 = max(1, int(round(0.01 * n)))
            k5 = max(1, int(round(0.05 * n)))
            m1 = np.zeros(n, dtype=bool)
            m5 = np.zeros(n, dtype=bool)
            m1[np.argpartition(-sc, k1 - 1)[:k1]] = True
            m5[np.argpartition(-sc, k5 - 1)[:k5]] = True
            records.append(
                ChemistryBiasRecord(
                    label=label,
                    cys_top1_ratio=_ratio(m1, has_c),
                    cys_top5_ratio=_ratio(m5, has_c),
                    met_top5_ratio=_ratio(m5, has_m),
                    hydrophilic_top5_ratio=_ratio(m5, hydro),
                    p1_basic_top5_ratio=_ratio(m5, p1_rk),
                )
            )
    return records


def evaluate_proteome_predictors(
    df: Any,
    *,
    schema: Mapping[str, Any],
    ms_col: str,
    target_prevalence: float = 0.0025,
    top_k: int = 500,
) -> tuple[list[PredictorMetricRecord], dict[str, Any]]:
    """Evaluate all available solo predictors and ensembles against binary MS detections."""
    score_vectors = build_standard_score_vectors(df, schema=schema)
    cta_col = schema.get("cta_col")
    has_cta = bool(cta_col and cta_col in df.columns and int((df[cta_col] == 1).sum()) > 0)
    noncta = (df[cta_col] == 0).to_numpy() if has_cta else slice(None)
    cta_mask = (df[cta_col] == 1).to_numpy() if has_cta else None
    y_all = df[ms_col].fillna(0).astype(int).to_numpy()
    y_nc = y_all[noncta]

    ba_col = schema["predictors"]["netmhcpan_ba"]["rank_col"] if "netmhcpan_ba" in schema["predictors"] else None
    chem_by_label = {
        r.label: r
        for r in audit_chemistry_bias(
            df,
            peptide_col=schema["peptide_col"],
            ba_rank_col=ba_col,
            ms_col=None,
            cta_col=cta_col,
            score_vectors=score_vectors,
        )
    }

    records: list[PredictorMetricRecord] = []
    np = importlib.import_module("numpy")
    n_nc = len(y_nc)
    n_pos_nc = int(y_nc.sum())
    n_neg_nc = n_nc - n_pos_nc
    prev_nc = float(n_pos_nc) / float(max(n_nc, 1))
    w_neg_nc = (
        (prev_nc / (1.0 - prev_nc)) / (target_prevalence / (1.0 - target_prevalence))
        if (0.0 < prev_nc < 1.0)
        else 1.0
    )
    k_eff = max(1, min(int(top_k), n_nc))

    for name, sc in score_vectors.items():
        sc_nc = np.nan_to_num(np.asarray(sc[noncta], dtype=np.float64), nan=-1e12, posinf=1e12, neginf=-1e12)
        if n_nc == 0 or n_pos_nc == 0:
            ap_raw, ap_pm, auc_val, p_raw, p_pm = 0.0, 0.0, 0.5, 0.0, 0.0
        elif n_pos_nc == n_nc:
            ap_raw, ap_pm, auc_val, p_raw, p_pm = 1.0, 1.0, 0.5, 100.0, 100.0
        else:
            order = np.argsort(-sc_nc)
            s_ord = sc_nc[order]
            y_ord = y_nc[order]
            distinct = np.where(np.diff(s_ord) != 0)[0]
            t_idx = np.concatenate([distinct, np.array([n_nc - 1])])
            tps = np.cumsum(y_ord, dtype=np.float64)[t_idx]
            tots = (t_idx + 1).astype(np.float64)
            rec = tps / float(n_pos_nc)
            prev_rec = np.empty_like(rec)
            prev_rec[0] = 0.0
            prev_rec[1:] = rec[:-1]
            drec = rec - prev_rec
            ap_raw = float(np.sum(drec * (tps / tots)))
            w_tot = tps + w_neg_nc * (tots - tps)
            ap_pm = float(np.sum(drec * (tps / np.maximum(w_tot, 1e-12))))
            p_raw = float(100.0 * y_ord[:k_eff].mean())
            w_ord = np.where(y_ord == 1, 1.0, w_neg_nc)
            target_w = k_eff * (float(w_ord.sum()) / float(n_nc))
            csum = np.cumsum(w_ord)
            cut = max(1, min(int(np.searchsorted(csum, target_w, side="right")), n_nc))
            p_pm = float(100.0 * y_ord[:cut].sum() / max(float(csum[cut - 1]), 1e-12))
            blk_pos = np.empty_like(tps)
            blk_pos[0] = tps[0]
            blk_pos[1:] = tps[1:] - tps[:-1]
            blk_tot = np.empty_like(tots)
            blk_tot[0] = tots[0]
            blk_tot[1:] = tots[1:] - tots[:-1]
            blk_neg = blk_tot - blk_pos
            neg_after = float(n_neg_nc) - np.cumsum(blk_neg)
            auc_val = float(np.sum(blk_pos * (neg_after + 0.5 * blk_neg))) / (float(n_pos_nc) * float(n_neg_nc))

        cta_ap = None
        if cta_mask is not None and int(y_all[cta_mask].sum()) > 0:
            cta_ap = round(compute_average_precision(y_all[cta_mask], sc[cta_mask]), 4)
        ch = chem_by_label.get(name)
        records.append(
            PredictorMetricRecord(
                name=name,
                auprc=round(ap_raw, 4),
                auprc_prev_matched=round(ap_pm, 4),
                auroc=round(auc_val, 4),
                precision_at_k=round(p_raw, 1),
                precision_at_k_prev_matched=round(p_pm, 1),
                cta_auprc=cta_ap,
                cys_top1_ratio=ch.cys_top1_ratio if ch is not None else None,
                cys_top5_ratio=ch.cys_top5_ratio if ch is not None else None,
            )
        )
    records.sort(key=lambda r: r.auprc, reverse=True)
    return records, score_vectors


# ---------------------------------------------------------------------------
# Single-panel 300-DPI PNG figure builders (clean typography, zero squished grids)
# ---------------------------------------------------------------------------

def _apply_clean_axes(ax: Any) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle="--", alpha=0.28, color="#64748b")
    ax.set_axisbelow(True)


def render_proteome_figures(
    df_eval: Any,
    *,
    schema: Mapping[str, Any],
    sample_id: str,
    fig_dir: Path,
    allele_audit: Sequence[AlleleDepletionRecord],
    tryptic_qc: TrypticQcSummary | None,
    predictor_metrics: Sequence[PredictorMetricRecord],
    germline_metrics: Sequence[PredictorMetricRecord],
    chemistry_bias: Sequence[ChemistryBiasRecord],
    score_vectors: Mapping[str, Any],
    target_prevalence: float,
    top_k: int,
    dpi: int = 300,
) -> dict[str, Path]:
    """Generate clean, independent single-panel 300-DPI PNG figures for a proteome run."""
    np, _pd, plt, _plat = load_report_dependencies()
    fig_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.size": 10.5,
        "axes.titlesize": 12.5,
        "axes.labelsize": 10.5,
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "legend.fontsize": 9.0,
    })

    out_figs: dict[str, Path] = {}
    ms_col = schema.get("ms_col")
    cta_col = schema.get("cta_col")
    noncta = (df_eval[cta_col] == 0).to_numpy() if (cta_col and cta_col in df_eval.columns) else slice(None)

    # Figure 1: Allele LOH Audit (MS mode) OR Per-Allele Binder Load (prediction-only mode)
    if allele_audit:
        fig, ax = plt.subplots(figsize=(8.2, max(3.6, 0.55 * len(allele_audit) + 1.4)))
        recs = list(reversed(allele_audit))
        labels = [f"{r.allele} ({r.total_hits:,} hits)" for r in recs]
        vals = [r.recovery_top01_pct for r in recs]
        colors = ["#dc2626" if r.flagged_loh else ("#0284c7" if r.locus == "HLA-A" else "#0f766e" if r.locus == "HLA-B" else "#64748b") for r in recs]
        bars = ax.barh(range(len(recs)), vals, color=colors, height=0.64, edgecolor="#1e293b", linewidth=0.4)
        ax.set_yticks(range(len(recs)))
        ax.set_yticklabels(labels)
        ax.set_xlabel("MS Recovery Among Top-0.1% Strong Binders (TPM >= 10, %)")
        ax.set_title(f"{sample_id}: Per-Allele Recovery & Functional HLA LOH Audit", fontweight="bold", pad=10, loc="left", fontsize=11.0)
        _apply_clean_axes(ax)
        max_v = max(vals) if vals else 1.0
        for bar, r in zip(bars, recs):
            tag = "  [FLAGGED LOH]" if r.flagged_loh else ""
            ax.text(bar.get_width() + 0.02 * max_v, bar.get_y() + bar.get_height() / 2, f"{r.recovery_top01_pct:.2f}% ({r.vs_same_locus_ratio:.2f}x locus){tag}", va="center", fontsize=8.8, color="#991b1b" if r.flagged_loh else "#1e293b", fontweight="bold" if r.flagged_loh else "normal")
        ax.set_xlim(0, max(max_v * 1.48, 0.5))
        p1 = fig_dir / "fig01_allele_loh_audit.png"
        fig.tight_layout()
        fig.savefig(p1, dpi=dpi, bbox_inches="tight", pad_inches=0.14)
        plt.close(fig)
        out_figs["allele_audit"] = p1
    else:
        # Prediction-only per-allele strong-binder counts
        primary_pred = next(iter(schema["predictors"].values()), None)
        if primary_pred and primary_pred["allele_col"] and primary_pred["allele_col"] in df_eval.columns:
            sb = df_eval[df_eval[primary_pred["rank_col"]].astype(float) <= 0.50]
            vc = sb[primary_pred["allele_col"]].value_counts().sort_index()
            if len(vc) > 0:
                fig, ax = plt.subplots(figsize=(8.0, max(3.5, 0.55 * len(vc) + 1.3)))
                ax.barh(range(len(vc)), vc.to_numpy(), color="#0284c7", height=0.62)
                ax.set_yticks(range(len(vc)))
                ax.set_yticklabels(list(vc.index))
                ax.set_xlabel("Predicted Strong Binders (%Rank <= 0.50)")
                ax.set_title(f"{sample_id}: Predicted Strong-Binder Load ({primary_pred['label']})", fontweight="bold", pad=10, loc="left", fontsize=11.0)
                _apply_clean_axes(ax)
                p1 = fig_dir / "fig01_allele_binder_load.png"
                fig.tight_layout()
                fig.savefig(p1, dpi=dpi, bbox_inches="tight", pad_inches=0.14)
                plt.close(fig)
                out_figs["allele_audit"] = p1

    # Figure 2: Non-Binder & Full-Tryptic QC (MS mode) OR Peptide Length Distribution
    if tryptic_qc is not None and tryptic_qc.total_hits > 0:
        fig, ax = plt.subplots(figsize=(8.0, 4.2))
        metrics_labels = [
            f"Non-Binders (> {tryptic_qc.nonbinder_rank_cutoff:.0f}% Rank)",
            "C-Terminal K/R (in Non-Binders)",
            "Preceding AA K/R (in Non-Binders)",
            "Full-Tryptic (Prev & C-Term K/R)",
        ]
        metrics_vals = [
            tryptic_qc.nonbinder_pct,
            tryptic_qc.c_term_kr_pct,
            tryptic_qc.prev_aa_kr_pct,
            tryptic_qc.full_tryptic_pct,
        ]
        bar_cols = ["#b91c1c" if tryptic_qc.flagged_tryptic_carryover else "#0f766e", "#d97706", "#d97706", "#991b1b" if tryptic_qc.full_tryptic_pct >= 35.0 else "#475569"]
        bars = ax.barh(range(len(metrics_labels))[::-1], metrics_vals, color=bar_cols, height=0.58)
        ax.set_yticks(range(len(metrics_labels))[::-1])
        ax.set_yticklabels(metrics_labels)
        ax.set_xlabel("Percentage (%)")
        status = "CARRYOVER FLAGGED" if tryptic_qc.flagged_tryptic_carryover else "CLEAN"
        ax.set_title(f"{sample_id}: Non-Binder & Tryptic QC ({status})", fontweight="bold", pad=10, loc="left", fontsize=11.0)
        _apply_clean_axes(ax)
        for b, v in zip(bars, metrics_vals):
            ax.text(b.get_width() + 1.2, b.get_y() + b.get_height() / 2, f"{v:.1f}%", va="center", fontsize=9.5, fontweight="bold")
        ax.set_xlim(0, max(max(metrics_vals) * 1.22, 15.0))
        p2 = fig_dir / "fig02_tryptic_and_nonbinder_qc.png"
        fig.tight_layout()
        fig.savefig(p2, dpi=dpi, bbox_inches="tight", pad_inches=0.14)
        plt.close(fig)
        out_figs["tryptic_qc"] = p2
    else:
        lens = df_eval[schema["peptide_col"]].astype(str).str.len().value_counts().sort_index()
        fig, ax = plt.subplots(figsize=(7.2, 4.0))
        ax.bar([str(x) for x in lens.index], lens.to_numpy(), color="#0284c7", width=0.6)
        ax.set_xlabel("Peptide Length (aa)")
        ax.set_ylabel("Candidate Count")
        ax.set_title(f"{sample_id}: Candidate Peptide Length Distribution", fontweight="bold", pad=10, loc="left", fontsize=11.0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        p2 = fig_dir / "fig02_peptide_length_distribution.png"
        fig.tight_layout()
        fig.savefig(p2, dpi=dpi, bbox_inches="tight", pad_inches=0.14)
        plt.close(fig)
        out_figs["length_dist"] = p2

    # Figure 3: Predictor Ranking Benchmark (Raw & Prevalence-Matched AUPRC, plus LOH lift if present)
    if predictor_metrics:
        fig, ax = plt.subplots(figsize=(9.0, max(4.2, 0.48 * len(predictor_metrics) + 1.5)))
        recs = list(reversed(predictor_metrics))
        y_pos = np.arange(len(recs))
        raw_vals = [r.auprc for r in recs]
        pm_vals = [r.auprc_prev_matched for r in recs]
        h = 0.36
        ax.barh(y_pos + h / 2, raw_vals, height=h, color="#1d4ed8", label="Raw AUPRC")
        ax.barh(y_pos - h / 2, pm_vals, height=h, color="#0d9488", label=f"Prevalence-Matched (@{100*target_prevalence:.2f}%)")
        if germline_metrics:
            germ_map = {r.name: r.auprc for r in germline_metrics}
            g_vals = [germ_map.get(r.name, np.nan) for r in recs]
            ax.scatter(g_vals, y_pos + h / 2, color="#dc2626", marker="D", s=34, zorder=5, label="Germline All-Alleles (Pre-LOH)")
        ax.set_yticks(y_pos)
        ax.set_yticklabels([r.name for r in recs])
        ax.set_xlabel("Whole-Proteome AUPRC")
        ax.set_title(f"{sample_id}: Predictor Benchmark (Raw vs. @{100*target_prevalence:.2f}%)", fontweight="bold", pad=10, loc="left", fontsize=11.0)
        _apply_clean_axes(ax)
        ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92)
        p3 = fig_dir / "fig03_predictor_benchmark.png"
        fig.tight_layout()
        fig.savefig(p3, dpi=dpi, bbox_inches="tight", pad_inches=0.14)
        plt.close(fig)
        out_figs["predictor_benchmark"] = p3

    # Figure 4: Pairwise Predictor Top-1% Concordance Heatmap (when >= 2 solo predictors exist)
    solo_names = [p["label"] for p in schema["predictors"].values() if p["label"] in score_vectors]
    if len(solo_names) >= 2:
        k_top = max(50, int(round(0.01 * len(df_eval))))
        top_sets: list[set[int]] = []
        for sname in solo_names:
            sc = np.nan_to_num(np.asarray(score_vectors[sname], dtype=np.float64), nan=-1e12)
            idx = np.argpartition(-sc, min(k_top, len(sc) - 1))[: min(k_top, len(sc))]
            top_sets.append(set(idx.tolist()))
        n_m = len(solo_names)
        jacc = np.ones((n_m, n_m), dtype=np.float64)
        for i in range(n_m):
            for j in range(i + 1, n_m):
                inter = len(top_sets[i] & top_sets[j])
                union = max(len(top_sets[i] | top_sets[j]), 1)
                jacc[i, j] = jacc[j, i] = inter / union
        fig, ax = plt.subplots(figsize=(max(6.2, 0.78 * n_m + 1.8), max(5.2, 0.68 * n_m + 1.5)))
        im = ax.imshow(jacc, vmin=0.0, vmax=1.0, cmap="YlGnBu")
        ax.set_xticks(range(n_m))
        ax.set_yticks(range(n_m))
        ax.set_xticklabels(solo_names, rotation=32, ha="right")
        ax.set_yticklabels(solo_names)
        for i in range(n_m):
            for j in range(n_m):
                ax.text(j, i, f"{jacc[i, j]:.2f}", ha="center", va="center", fontsize=8.5, color="white" if jacc[i, j] > 0.58 else "#0f172a")
        cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cbar.set_label("Top-1% Jaccard Overlap")
        ax.set_title(f"{sample_id}: Pairwise Predictor Top-1% Concordance", fontweight="bold", pad=10, fontsize=11.0)
        p4 = fig_dir / "fig04_predictor_concordance.png"
        fig.tight_layout()
        fig.savefig(p4, dpi=dpi, bbox_inches="tight", pad_inches=0.14)
        plt.close(fig)
        out_figs["predictor_concordance"] = p4

    # Figure 5: Cysteine & MS Chemistry Bias Audit
    if chemistry_bias:
        fig, ax = plt.subplots(figsize=(8.8, max(3.8, 0.48 * len(chemistry_bias) + 1.4)))
        recs = list(reversed(chemistry_bias))
        y_pos = np.arange(len(recs))
        c1 = [r.cys_top1_ratio for r in recs]
        c5 = [r.cys_top5_ratio for r in recs]
        h = 0.36
        ax.barh(y_pos + h / 2, c1, height=h, color="#dc2626", label="Top-1% Cysteine Ratio")
        ax.barh(y_pos - h / 2, c5, height=h, color="#f59e0b", label="Top-5% Cysteine Ratio")
        ax.axvline(1.0, color="#0f172a", linestyle="--", linewidth=1.1, label="Unbiased Parity (1.0x)")
        ax.set_yticks(y_pos)
        ax.set_yticklabels([r.label for r in recs])
        ax.set_xlabel("Relative Cysteine Selection Ratio (Conditioned on BA <= 0.50%)")
        ax.set_title(f"{sample_id}: Cysteine Representation Audit", fontweight="bold", pad=10, loc="left", fontsize=11.0)
        _apply_clean_axes(ax)
        ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92)
        p5 = fig_dir / "fig05_cysteine_bias_audit.png"
        fig.tight_layout()
        fig.savefig(p5, dpi=dpi, bbox_inches="tight", pad_inches=0.14)
        plt.close(fig)
        out_figs["chemistry_bias"] = p5

    # Figure 6: Expression Decile Calibration (MS recovery vs TPM decile, OR TPM histogram)
    tpm_col = schema.get("tpm_col")
    if tpm_col and tpm_col in df_eval.columns:
        tpm_vals = df_eval[tpm_col].fillna(0.0).to_numpy(np.float64)[noncta]
        if ms_col and ms_col in df_eval.columns:
            y_nc = df_eval[ms_col].fillna(0).astype(int).to_numpy()[noncta]
            bins = [-1.0, 0.1, 1.0, 5.0, 15.0, 50.0, 150.0, 1e9]
            bin_labels = ["<0.1", "0.1-1", "1-5", "5-15", "15-50", "50-150", ">=150"]
            rates = []
            for lo, hi in zip(bins[:-1], bins[1:]):
                m = (tpm_vals > lo) & (tpm_vals <= hi)
                rates.append(float(100.0 * y_nc[m].mean()) if m.any() else 0.0)
            fig, ax = plt.subplots(figsize=(7.6, 4.1))
            ax.bar(bin_labels, rates, color="#0f766e", width=0.62)
            ax.set_xlabel("Peptide Expression Bin (TPM)")
            ax.set_ylabel("MS Detection Rate (%)")
            ax.set_title(f"{sample_id}: MS Ligand Recovery Across Expression Strata", fontweight="bold", pad=10, loc="left", fontsize=11.0)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.grid(axis="y", linestyle="--", alpha=0.28, color="#64748b")
            ax.set_axisbelow(True)
            p6 = fig_dir / "fig06_expression_stratification.png"
            fig.tight_layout()
            fig.savefig(p6, dpi=dpi, bbox_inches="tight", pad_inches=0.14)
            plt.close(fig)
            out_figs["expression_strat"] = p6
        else:
            fig, ax = plt.subplots(figsize=(7.4, 4.0))
            ax.hist(np.log2(1.0 + np.maximum(tpm_vals, 0.0)), bins=30, color="#0f766e", alpha=0.85, edgecolor="white")
            ax.set_xlabel("log2(1 + Peptide TPM)")
            ax.set_ylabel("Candidate Count")
            ax.set_title(f"{sample_id}: Candidate Peptide Expression Distribution", fontweight="bold", pad=10, loc="left", fontsize=11.0)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            p6 = fig_dir / "fig06_expression_distribution.png"
            fig.tight_layout()
            fig.savefig(p6, dpi=dpi, bbox_inches="tight", pad_inches=0.14)
            plt.close(fig)
            out_figs["expression_strat"] = p6

    return out_figs


def build_proteome_pdf(
    pdf_path: Path,
    *,
    result: ProteomeReportResult,
    top_candidates: Sequence[Mapping[str, Any]],
    target_prevalence: float,
    top_k: int,
) -> Path:
    """Assemble a polished multi-page PDF report embedding figures and summary tables."""
    colors = importlib.import_module("reportlab.lib.colors")
    pagesizes = importlib.import_module("reportlab.lib.pagesizes")
    styles_mod = importlib.import_module("reportlab.lib.styles")
    units = importlib.import_module("reportlab.lib.units")
    platypus = importlib.import_module("reportlab.platypus")

    doc = platypus.SimpleDocTemplate(
        str(pdf_path),
        pagesize=pagesizes.letter,
        leftMargin=0.65 * units.inch,
        rightMargin=0.65 * units.inch,
        topMargin=0.65 * units.inch,
        bottomMargin=0.65 * units.inch,
        title=f"{result.sample_id} Proteome Presentation Report",
    )
    ss = styles_mod.getSampleStyleSheet()
    h1 = styles_mod.ParagraphStyle("H1", parent=ss["Heading1"], fontSize=16, leading=20, textColor=colors.HexColor("#0f172a"), spaceAfter=6)
    h2 = styles_mod.ParagraphStyle("H2", parent=ss["Heading2"], fontSize=12.5, leading=16, textColor=colors.HexColor("#1e3a8a"), spaceBefore=10, spaceAfter=4)
    body = styles_mod.ParagraphStyle("Body", parent=ss["BodyText"], fontSize=9.3, leading=13, textColor=colors.HexColor("#1e293b"), spaceAfter=5)
    small = styles_mod.ParagraphStyle("Small", parent=ss["BodyText"], fontSize=8.0, leading=10.5, textColor=colors.HexColor("#475569"))

    story: list[Any] = []
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    story.append(platypus.Paragraph(f"<b>Proteome-Wide Epitope Presentation Report: {escape(result.sample_id)}</b>", h1))
    story.append(platypus.Paragraph(f"Mode: <b>{escape(result.mode)}</b> &nbsp;|&nbsp; Generated {stamp} by <code>tsamerge proteome-report</code>", small))
    story.append(platypus.Spacer(1, 0.1 * units.inch))

    # Executive summary metrics table
    summary_rows = [
        ["Metric", "Value"],
        ["Sample Identifier", result.sample_id],
        ["Total Candidate Peptides", f"{result.n_rows:,}"],
        ["Unique Genes", f"{result.n_genes:,}"],
        ["MS Detected Ligands (Prevalence)", f"{result.n_ms_hits:,} ({result.prevalence_pct:.3f}%)" if result.mode == "ms_validated" else "Prediction-only (no MS labels)"],
        ["Flagged Functional HLA LOH Alleles", ", ".join(result.flagged_loh_alleles) if result.flagged_loh_alleles else "None detected"],
    ]
    if result.tryptic_qc is not None:
        tqc = result.tryptic_qc
        status = "FLAGGED TRYPTIC CARRYOVER" if tqc.flagged_tryptic_carryover else "Clean"
        summary_rows.append([
            "Non-Binder & Tryptic Carryover QC",
            f"{status} ({tqc.nonbinder_pct:.1f}% >{tqc.nonbinder_rank_cutoff:.0f}% rank; {tqc.full_tryptic_pct:.1f}% full-tryptic)",
        ])

    tbl = platypus.Table(summary_rows, colWidths=[2.6 * units.inch, 4.5 * units.inch])
    tbl.setStyle(platypus.TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#0f172a")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 8.8),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.HexColor("#f8fafc"), colors.white]),
        ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
        ("PADDING", (0, 0), (-1, -1), 5),
    ]))
    story.append(tbl)
    story.append(platypus.Spacer(1, 0.12 * units.inch))

    # Allele LOH Audit Table
    if result.allele_audit:
        story.append(platypus.Paragraph("1. Per-Allele Strong-Binder Recovery and Functional HLA LOH Audit", h2))
        arows = [["Allele", "Locus", "Top-0.1% Rec.", "vs. Best A/B", "vs. Locus", "Hits (%)", "9-mer P2 / P9", "Status"]]
        for r in result.allele_audit:
            arows.append([
                r.allele, r.locus, f"{r.recovery_top01_pct:.2f}%",
                f"{r.vs_best_ab_ratio:.2f}x", f"{r.vs_same_locus_ratio:.2f}x",
                f"{r.total_hits:,} ({r.hit_share_pct:.1f}%)",
                f"{r.motif_p2} | {r.motif_p9}",
                "LOH" if r.flagged_loh else "Active",
            ])
        atbl = platypus.Table(arows, colWidths=[0.95*units.inch, 0.55*units.inch, 0.78*units.inch, 0.72*units.inch, 0.65*units.inch, 0.95*units.inch, 1.85*units.inch, 0.65*units.inch])
        atbl.setStyle(platypus.TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e3a8a")),
            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
            ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
            ("FONTSIZE", (0, 0), (-1, -1), 7.6),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.HexColor("#f8fafc"), colors.white]),
            ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#cbd5e1")),
            ("PADDING", (0, 0), (-1, -1), 3.5),
        ]))
        story.append(atbl)
        story.append(platypus.Spacer(1, 0.1 * units.inch))

    # Predictor Benchmark Table
    if result.predictor_metrics:
        story.append(platypus.Paragraph(
            f"2. Predictor Scoreboard (Raw AUPRC, Prevalence-Matched @{100*target_prevalence:.2f}%, AUROC, Top-{top_k} Precision)",
            h2,
        ))
        prows = [["Predictor / Recipe", "Raw AUPRC", f"@{100*target_prevalence:.2f}%", "AUROC", f"P@{top_k}", "CTA", "Cys@5%"]]
        for r in result.predictor_metrics:
            prows.append([
                r.name, f"{r.auprc:.4f}", f"{r.auprc_prev_matched:.4f}", f"{r.auroc:.4f}",
                f"{r.precision_at_k:.1f}%",
                f"{r.cta_auprc:.3f}" if r.cta_auprc is not None else "-",
                f"{r.cys_top5_ratio:.2f}x" if r.cys_top5_ratio is not None else "-",
            ])
        ptbl = platypus.Table(prows, colWidths=[2.78*units.inch, 0.80*units.inch, 0.72*units.inch, 0.65*units.inch, 0.65*units.inch, 0.65*units.inch, 0.85*units.inch], repeatRows=1)
        ptbl.setStyle(platypus.TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#0f766e")),
            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
            ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
            ("FONTSIZE", (0, 0), (-1, -1), 7.8),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.HexColor("#f8fafc"), colors.white]),
            ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#cbd5e1")),
            ("PADDING", (0, 0), (-1, -1), 3.8),
        ]))
        story.append(ptbl)
        story.append(platypus.Spacer(1, 0.1 * units.inch))

    # Embed all generated high-res single-panel PNG figures
    story.append(platypus.Paragraph("3. Diagnostic Figures (Individual 300-DPI PNGs in figures/)", h2))
    for fkey, fpath in result.figure_paths.items():
        if not fpath.exists():
            continue
        img = platypus.Image(str(fpath))
        max_w = 7.25 * units.inch
        max_h = 6.2 * units.inch
        ratio = min(max_w / max(img.imageWidth, 1), max_h / max(img.imageHeight, 1))
        img.drawWidth = img.imageWidth * ratio
        img.drawHeight = img.imageHeight * ratio
        story.append(platypus.KeepTogether([
            img,
            platypus.Paragraph(f"<i>Figure ({escape(fkey)}): {escape(fpath.name)}</i>", small),
            platypus.Spacer(1, 0.14 * units.inch),
        ]))

    # Top-ranked candidates preview
    if top_candidates:
        crows = [["Rank", "Peptide", "Gene", "Best Allele", "TPM", "Score", "MS Hit"]]
        for idx, rec in enumerate(top_candidates[:20], 1):
            crows.append([
                str(idx),
                str(rec.get("peptide", "")),
                str(rec.get("gene", "-")),
                str(rec.get("allele", "-")),
                f"{float(rec.get('tpm', 0.0)):.1f}",
                f"{float(rec.get('score', 0.0)):.1f}",
                str(rec.get("ms_hit", "-")),
            ])
        ctbl = platypus.Table(crows, colWidths=[0.48*units.inch, 1.55*units.inch, 1.1*units.inch, 1.15*units.inch, 0.8*units.inch, 1.0*units.inch, 0.72*units.inch], repeatRows=1)
        ctbl.setStyle(platypus.TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e293b")),
            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
            ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
            ("FONTSIZE", (0, 0), (-1, -1), 7.8),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.HexColor("#f8fafc"), colors.white]),
            ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#cbd5e1")),
            ("PADDING", (0, 0), (-1, -1), 3.5),
        ]))
        story.append(platypus.KeepTogether([
            platypus.Paragraph("4. Top-Ranked Candidate Peptides Preview", h2),
            ctbl,
        ]))

    story.append(platypus.Spacer(1, 0.1 * units.inch))
    story.append(platypus.Paragraph(
        "Generated automatically by tsamerge proteome-report. All component figures are written individually as 300-DPI PNGs alongside proteome_report_summary.json.",
        body,
    ))
    doc.build(story)
    return pdf_path


def generate_proteome_report(
    input_path: str | Path,
    output_dir: str | Path,
    *,
    sample_id: str | None = None,
    ms_col: str | None = None,
    exclude_alleles: Sequence[str] | None = None,
    auto_loh: bool = True,
    target_prevalence: float = 0.0025,
    top_k: int = 500,
    dpi: int = 300,
) -> ProteomeReportResult:
    """Run full diagnostic analysis on a proteome-wide prediction file and emit PDF + PNGs + JSON.

    Parameters
    ----------
    input_path : str or Path
        Path to a Parquet, TSV, or CSV proteome prediction table (for example from
        ``topiary predict-proteome`` or ``unified_full_proteome_v1``).
    output_dir : str or Path
        Destination directory where ``proteome_report.pdf``, ``figures/*.png``, and
        ``proteome_report_summary.json`` will be written.
    sample_id : str, optional
        Display identifier for the sample/cohort (defaults to the input filename stem).
    ms_col : str, optional
        Explicit binary MS detection column name. Auto-detected when omitted.
    exclude_alleles : sequence of str, optional
        Additional HLA alleles to mask as LOH/absent before ranking evaluation.
    auto_loh : bool
        When ``True`` and MS detections are present, automatically detects and masks
        severely depleted / functionally lost HLA alleles (default ``True``).
    target_prevalence : float
        Reference prevalence for prevalence-matched AUPRC and P@k (default ``0.0025``).
    top_k : int
        Top-k cutoff for precision@k evaluation (default ``500``).
    dpi : int
        Output resolution in dots per inch for component PNG figures (default ``300``).

    Returns
    -------
    ProteomeReportResult
        Structured report result with all output paths and computed diagnostics.
    """
    np, pd, _plt, _plat = load_report_dependencies()
    in_path = Path(input_path)
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir = out_dir / "figures"

    if in_path.suffix.lower() in (".parquet", ".pq"):
        pq = importlib.import_module("pyarrow.parquet")
        avail_cols = pq.read_schema(in_path).names
        pre_schema = detect_proteome_columns(avail_cols, ms_col=ms_col)
        needed_cols = required_proteome_columns(pre_schema, available_columns=avail_cols)
        df_work = pd.read_parquet(in_path, columns=needed_cols) if needed_cols else pd.read_parquet(in_path)
    elif in_path.suffix.lower() == ".csv":
        df_work = pd.read_csv(in_path)
    else:
        df_work = pd.read_csv(in_path, sep="\t")

    label = sample_id or in_path.stem.replace("_full_proteome", "")
    schema = detect_proteome_columns(df_work, ms_col=ms_col)
    resolved_ms = schema["ms_col"]
    mode = "ms_validated" if (resolved_ms is not None and int(df_work[resolved_ms].fillna(0).astype(int).sum()) > 0) else "prediction_only"

    # Choose primary EL predictor for LOH and tryptic QC (prefer NetMHCpan EL -> MHCflurry -> MHCPrime -> first)
    primary_el = None
    for pid in ("netmhcpan_el", "mhcflurry_pres", "mhcprime", "hlapollo", "bigmhc_el"):
        if pid in schema["predictors"]:
            primary_el = schema["predictors"][pid]
            break
    if primary_el is None and schema["predictors"]:
        primary_el = next(iter(schema["predictors"].values()))

    allele_audit: list[AlleleDepletionRecord] = []
    tryptic_qc: TrypticQcSummary | None = None
    flagged_loh: list[str] = []

    if mode == "ms_validated" and primary_el is not None and primary_el["allele_col"]:
        allele_audit = audit_allele_depletion(
            df_work,
            allele_col=primary_el["allele_col"],
            rank_col=primary_el["rank_col"],
            ms_col=resolved_ms,
            tpm_col=schema.get("tpm_col"),
            cta_col=schema.get("cta_col"),
            peptide_col=schema["peptide_col"],
        )
        if auto_loh:
            flagged_loh.extend(r.allele for r in allele_audit if r.flagged_loh)
        tryptic_qc = audit_tryptic_contamination(
            df_work,
            peptide_col=schema["peptide_col"],
            n_flank_col=schema.get("n_flank_col"),
            rank_col=primary_el["rank_col"],
            ms_col=resolved_ms,
            gene_col=schema.get("gene_col"),
            cta_col=schema.get("cta_col"),
        )

    if exclude_alleles:
        for al in exclude_alleles:
            norm = normalize_hla_allele(al)
            if norm not in flagged_loh:
                flagged_loh.append(norm)

    # Evaluate germline baseline BEFORE in-place LOH masking so we never duplicate a 2M-row DataFrame
    predictor_metrics: list[PredictorMetricRecord] = []
    germline_metrics: list[PredictorMetricRecord] = []
    if mode == "ms_validated" and flagged_loh:
        germline_metrics, _ = evaluate_proteome_predictors(
            df_work, schema=schema, ms_col=resolved_ms, target_prevalence=target_prevalence, top_k=top_k
        )

    df_eval = mask_loh_alleles(df_work, flagged_loh, schema=schema, inplace=True) if flagged_loh else df_work

    if mode == "ms_validated":
        predictor_metrics, score_vectors = evaluate_proteome_predictors(
            df_eval, schema=schema, ms_col=resolved_ms, target_prevalence=target_prevalence, top_k=top_k
        )
    else:
        score_vectors = build_standard_score_vectors(df_eval, schema=schema)

    ba_rank_col = schema["predictors"]["netmhcpan_ba"]["rank_col"] if "netmhcpan_ba" in schema["predictors"] else (
        schema["predictors"]["mhcflurry_ba"]["rank_col"] if "mhcflurry_ba" in schema["predictors"] else None
    )
    chemistry_bias = audit_chemistry_bias(
        df_eval,
        peptide_col=schema["peptide_col"],
        ba_rank_col=ba_rank_col,
        ms_col=resolved_ms if mode == "ms_validated" else None,
        cta_col=schema.get("cta_col"),
        score_vectors=score_vectors,
    )

    figure_paths = render_proteome_figures(
        df_eval,
        schema=schema,
        sample_id=label,
        fig_dir=fig_dir,
        allele_audit=allele_audit,
        tryptic_qc=tryptic_qc,
        predictor_metrics=predictor_metrics,
        germline_metrics=germline_metrics,
        chemistry_bias=chemistry_bias,
        score_vectors=score_vectors,
        target_prevalence=target_prevalence,
        top_k=top_k,
        dpi=dpi,
    )

    # Extract top-20 ranked candidates from best available score vector
    top_candidates: list[dict[str, Any]] = []
    primary_score_name = (
        predictor_metrics[0].name
        if predictor_metrics
        else (
            "Open-Source Default (MHCflurry x MHCPrime)"
            if "Open-Source Default (MHCflurry x MHCPrime)" in score_vectors
            else next(iter(score_vectors), None)
        )
    )
    if primary_score_name is not None:
        sc = np.nan_to_num(np.asarray(score_vectors[primary_score_name], dtype=np.float64), nan=-1e12)
        top_idx = np.argsort(-sc, kind="mergesort")[:20]
        gcol = schema.get("gene_col")
        tcol = schema.get("tpm_col")
        acol = primary_el["allele_col"] if primary_el is not None else None
        for i in top_idx:
            row = df_eval.iloc[int(i)]
            top_candidates.append({
                "peptide": str(row[schema["peptide_col"]]),
                "gene": str(row[gcol]) if (gcol and gcol in df_eval.columns) else "-",
                "allele": str(row[acol]) if (acol and acol in df_eval.columns) else "-",
                "tpm": float(row[tcol]) if (tcol and tcol in df_eval.columns and np.isfinite(row[tcol])) else 0.0,
                "score": float(sc[int(i)]),
                "ms_hit": "Yes" if (mode == "ms_validated" and int(row[resolved_ms]) == 1) else ("No" if mode == "ms_validated" else "-"),
            })

    cta_col = schema.get("cta_col")
    nc_df = df_eval[df_eval[cta_col] == 0] if (cta_col and cta_col in df_eval.columns) else df_eval
    n_ms_hits = int(nc_df[resolved_ms].fillna(0).astype(int).sum()) if mode == "ms_validated" else 0
    prev_pct = round(100.0 * n_ms_hits / max(len(nc_df), 1), 4) if mode == "ms_validated" else 0.0
    gcol_cnt = schema.get("gene_id_col") or schema.get("gene_col")
    n_genes = int(df_eval[gcol_cnt].nunique()) if (gcol_cnt and gcol_cnt in df_eval.columns) else 0

    pdf_path = out_dir / "proteome_report.pdf"
    json_path = out_dir / "proteome_report_summary.json"
    result = ProteomeReportResult(
        sample_id=label,
        mode=mode,
        output_dir=out_dir,
        pdf_path=pdf_path,
        summary_json_path=json_path,
        figure_paths=figure_paths,
        n_rows=int(len(df_eval)),
        n_genes=n_genes,
        n_ms_hits=n_ms_hits,
        prevalence_pct=prev_pct,
        flagged_loh_alleles=tuple(flagged_loh),
        allele_audit=tuple(allele_audit),
        tryptic_qc=tryptic_qc,
        predictor_metrics=tuple(predictor_metrics),
        germline_predictor_metrics=tuple(germline_metrics),
        chemistry_bias=tuple(chemistry_bias),
    )
    build_proteome_pdf(
        pdf_path,
        result=result,
        top_candidates=top_candidates,
        target_prevalence=target_prevalence,
        top_k=top_k,
    )
    json_path.write_text(json.dumps(result.to_dict(), indent=2) + "\n")
    logger.info("Generated proteome report (%s) -> %s", mode, pdf_path)
    return result
