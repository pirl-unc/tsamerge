"""Analyze the complete 42-allele post-2024 human mono-allelic Class II
multi-tool benchmark (94,952 rows: 8,632 MS ligands + 86,320 Ensembl 115
decoys across 22 HLA-DR, 13 HLA-DQ, and 7 HLA-DP alleles).

Merges the GCP T4 multi-tool parquet (NetMHCIIpan 4.3b/h/k, MixMHC2pred 2.0.2,
CapHLA EL/BA, DeepMHCIIpro 1.0.2 EL/BA, Graph-pMHC) with local MPS/CPU
backfills (42/42 AEGIS with mhcseqs, 39/42 HLAIIPred, MEROPS CTSL/LGMN),
writes `class2_2025_2026_multitool_complete.parquet`, and computes:
  1. Standalone model metrics on both full 12-25-mers and strict matched
     12-21-mer / 39-allele intersections.
  2. Flanking and protein-terminal padding ablations across all four
     flank-aware Class II predictors (NetMHCIIpan 4.3h/4.3k, MixMHC2pred 2.0.2,
     DeepMHCIIpro 1.0.2, Graph-pMHC).
  3. Prefilter retention (per-allele recall at decoy %Rank <= 2%, <= 5%, <= 10%,
     stratified by HLA-DR / HLA-DQ / HLA-DP) paired with measured throughput.
  4. Pairwise and 3-model inverse-rank ensembles (open-source and all-models),
     plus MEROPS Cathepsin L / Legumain cleavage lift on flank-blind models.

Outputs structured JSON into
`docs/technical-report/results/class2_multitool_results.json` and merges the
summary into `docs/technical-report/results/unified_v2_results.json` when
`--update-unified` is passed.
"""
from __future__ import annotations

import argparse
import json
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

CACHE_DIR = Path("/Users/iskander/data/epitope_bench_cache/netmhciipan_43_versions_v1")
GCP_PARQUET = CACHE_DIR / "class2_2025_2026_multitool_all.parquet"
GCP_TELEMETRY = CACHE_DIR / "class2_2025_2026_multitool_telemetry.json"
COMPLETE_PARQUET = CACHE_DIR / "class2_2025_2026_multitool_complete.parquet"

REPO_ROOT = Path(__file__).resolve().parents[3]
OUT_JSON = REPO_ROOT / "docs/technical-report/results/class2_multitool_results.json"
UNIFIED_JSON = REPO_ROOT / "docs/technical-report/results/unified_v2_results.json"


def _decoy_percentile_rank(
    scores: np.ndarray,
    alleles: np.ndarray,
    is_pos: np.ndarray,
    *,
    higher_is_better: bool = True,
) -> np.ndarray:
    """Compute leak-free per-allele empirical %Rank against Ensembl 115 decoys only.

    Returns values in (0, 100] where smaller %Rank = stronger predicted ligand.
    NaN inputs remain NaN.
    """
    n = len(scores)
    out = np.full(n, np.nan, dtype=np.float64)
    vals = scores.astype(np.float64)
    if not higher_is_better:
        vals = -vals
    for al in np.unique(alleles):
        m_al = alleles == al
        m_fin = m_al & np.isfinite(vals)
        if not np.any(m_fin):
            continue
        m_dec = m_fin & (is_pos == 0)
        dec_sorted = np.sort(vals[m_dec])
        n_dec = len(dec_sorted)
        if n_dec < 10:
            continue
        # Count how many decoys strictly exceed each score
        idx = np.searchsorted(dec_sorted, vals[m_fin], side="right")
        n_better = n_dec - idx
        # Mid-rank continuity floor 1/(2*n_dec) so top hits never collapse to 0.0
        pr = 100.0 * (n_better + 0.5) / (n_dec + 1.0)
        out[m_fin] = pr
    return out


def _eval_one(
    name: str,
    rank_score: np.ndarray,
    y: np.ndarray,
    alleles: np.ndarray,
    loci: np.ndarray,
    full_flank: np.ndarray,
    mask: np.ndarray,
    *,
    seen_prior: np.ndarray | None = None,
    higher_is_better: bool = True,
) -> dict[str, Any]:
    """Evaluate a single predictor or ensemble over *mask* (intersected with finite scores)."""
    m = mask & np.isfinite(rank_score)
    n_rows = int(m.sum())
    n_pos = int(y[m].sum())
    if n_rows == 0 or n_pos == 0:
        return {"name": name, "n_rows": 0, "n_pos": 0}

    s = rank_score[m].astype(np.float64)
    if not higher_is_better:
        s = -s
    ym = y[m]
    alm = alleles[m]
    locm = loci[m]
    ffm = full_flank[m]

    ap = float(average_precision_score(ym, s))
    auc = float(roc_auc_score(ym, s))

    # Interior vs protein-terminal
    ap_int = float(average_precision_score(ym[ffm], s[ffm])) if int(ym[ffm].sum()) > 0 else float("nan")
    auc_int = float(roc_auc_score(ym[ffm], s[ffm])) if int(ym[ffm].sum()) > 0 else float("nan")
    term_m = ~ffm
    ap_term = float(average_precision_score(ym[term_m], s[term_m])) if int(ym[term_m].sum()) > 0 else float("nan")

    # Strictly novel ligands (never observed in pre-2025 Hitlist Class II studies)
    ap_nov, auc_nov, n_nov_pos = float("nan"), float("nan"), 0
    if seen_prior is not None:
        nov_m = ~seen_prior[m]
        n_nov_pos = int(ym[nov_m].sum())
        if n_nov_pos >= 10:
            ap_nov = float(average_precision_score(ym[nov_m], s[nov_m]))
            auc_nov = float(roc_auc_score(ym[nov_m], s[nov_m]))

    # Top-1% precision and terminal share of Top-1% FPs
    k1 = max(1, int(round(0.01 * n_rows)))
    top1_idx = np.argpartition(-s, k1 - 1)[:k1]
    prec_top1 = float(100.0 * ym[top1_idx].mean())
    fp_top1 = top1_idx[ym[top1_idx] == 0]
    fp_top1_term = float(100.0 * (~ffm[fp_top1]).mean()) if len(fp_top1) else 0.0

    # Per-allele decoy %Rank prefilter retention (exact proteome prefilter metric)
    dec_pr = _decoy_percentile_rank(s, alm, ym, higher_is_better=True)
    rec_at: dict[str, float] = {}
    rec5_by_loc: dict[str, list[float]] = {"HLA-DR": [], "HLA-DQ": [], "HLA-DP": []}
    allele_auprcs: list[float] = []
    for al in np.unique(alm):
        ma = alm == al
        ya = ym[ma]
        sa = s[ma]
        pra = dec_pr[ma]
        if int(ya.sum()) < 2:
            continue
        allele_auprcs.append(float(average_precision_score(ya, sa)))
        al_loc = str(locm[ma][0])
        r5_al = float(100.0 * (pra[ya == 1] <= 5.0).mean())
        if al_loc in rec5_by_loc:
            rec5_by_loc[al_loc].append(r5_al)

    for cut in (1.0, 2.0, 5.0, 10.0):
        rec_at[f"r_dec_{int(cut)}pct"] = float(100.0 * (dec_pr[ym == 1] <= cut).mean())

    by_locus: dict[str, dict[str, Any]] = {}
    for loc in ("HLA-DR", "HLA-DQ", "HLA-DP"):
        ml = locm == loc
        if int(ym[ml].sum()) >= 10:
            by_locus[loc] = {
                "auprc": float(average_precision_score(ym[ml], s[ml])),
                "auroc": float(roc_auc_score(ym[ml], s[ml])),
                "n_pos": int(ym[ml].sum()),
                "n_alleles": int(len(np.unique(alm[ml]))),
                "recall_decoy_5pct": float(100.0 * (dec_pr[ml & (ym == 1)] <= 5.0).mean()),
                "mean_allele_recall_decoy_5pct": float(np.mean(rec5_by_loc[loc])) if rec5_by_loc[loc] else float("nan"),
            }

    return {
        "name": name,
        "n_rows": n_rows,
        "n_pos": n_pos,
        "n_alleles": int(len(np.unique(alm))),
        "auprc": round(ap, 4),
        "auroc": round(auc, 4),
        "median_allele_auprc": round(float(np.median(allele_auprcs)), 4) if allele_auprcs else float("nan"),
        "mean_allele_auprc": round(float(np.mean(allele_auprcs)), 4) if allele_auprcs else float("nan"),
        "interior_auprc": round(ap_int, 4),
        "interior_auroc": round(auc_int, 4),
        "terminal_auprc": round(ap_term, 4),
        "novel_auprc": round(ap_nov, 4) if np.isfinite(ap_nov) else None,
        "novel_auroc": round(auc_nov, 4) if np.isfinite(auc_nov) else None,
        "novel_n_pos": n_nov_pos,
        "precision_top1pct": round(prec_top1, 2),
        "fp_top1_terminal_pct": round(fp_top1_term, 2),
        "recall_decoy_1pct": round(rec_at["r_dec_1pct"], 2),
        "recall_decoy_2pct": round(rec_at["r_dec_2pct"], 2),
        "recall_decoy_5pct": round(rec_at["r_dec_5pct"], 2),
        "recall_decoy_10pct": round(rec_at["r_dec_10pct"], 2),
        "by_locus": {
            k: {mk: (round(mv, 4) if isinstance(mv, float) else mv) for mk, mv in v.items()}
            for k, v in by_locus.items()
        },
    }


def merge_backfills(backfill_dir: Path | None) -> tuple[pd.DataFrame, dict[str, Any]]:
    df = pd.read_parquet(GCP_PARQUET)
    telemetry = json.loads(GCP_TELEMETRY.read_text()) if GCP_TELEMETRY.is_file() else {"tools": {}}
    telemetry.setdefault("local_backfills", {})

    if backfill_dir is not None and backfill_dir.is_dir():
        for name, pq_name, meta_name, cols in [
            ("aegis", "aegis.parquet", "aegis_meta.json", ["aegis_el"]),
            ("hlaiipred", "hlaiipred.parquet", "hlaiipred_meta.json", ["hlaiipred_el"]),
            ("merops", "merops.parquet", "merops_meta.json", ["merops_ctsl", "merops_lgmn"]),
        ]:
            pq_p = backfill_dir / pq_name
            if pq_p.is_file():
                part = pd.read_parquet(pq_p)
                if len(part) != len(df):
                    raise ValueError(f"{pq_p} row count {len(part)} != {len(df)}")
                for c in cols:
                    if c in part.columns:
                        df[c] = part[c].to_numpy(dtype=np.float32)
                mp = backfill_dir / meta_name
                if mp.is_file():
                    telemetry["local_backfills"][name] = json.loads(mp.read_text())
                print(f"[merge] Merged local backfill {name}: {cols}", flush=True)

    df.to_parquet(COMPLETE_PARQUET, index=False, compression="zstd")
    print(f"[merge] Saved complete parquet: {COMPLETE_PARQUET} ({len(df):,} rows, {len(df.columns)} cols)", flush=True)
    return df, telemetry


def run_analysis(df: pd.DataFrame, telemetry: dict[str, Any]) -> dict[str, Any]:
    y = df["is_ms_hit"].to_numpy(np.int8)
    alleles = df["allele"].to_numpy(str)
    loci = np.where(
        df["nmp2_allele"].str.startswith("DRB"),
        "HLA-DR",
        np.where(df["nmp2_allele"].str.contains("DQA1"), "HLA-DQ", "HLA-DP"),
    )
    full_flank = ((df["n_flank_3"].str.len() == 3) & (df["c_flank_3"].str.len() == 3)).to_numpy()
    m_all = np.ones(len(df), dtype=bool)
    m_12_21 = df["peptide"].str.len().between(12, 21).to_numpy()
    m_39_alleles = df["mixmhc2pred_el"].notna().to_numpy() & df["hlaiipred_el"].notna().to_numpy()
    m_matched = m_12_21 & m_39_alleles

    # Annotate peptides previously observed in pre-2025 Hitlist Class II studies (leakage audit)
    seen_prior = np.zeros(len(df), dtype=bool)
    hitlist_bundle = Path("/Users/iskander/.hitlist/dataset/bundles/2026-12-29T20-12-46Z")
    if (hitlist_bundle / "mhc_ligand_ms_observations.parquet").is_file():
        obs = pd.read_parquet(hitlist_bundle / "mhc_ligand_ms_observations.parquet", columns=["peptide", "sample_id"])
        samp = pd.read_parquet(hitlist_bundle / "samples.parquet", columns=["sample_id", "pmid", "mhc_class"])
        c2_obs = obs.merge(samp[samp["mhc_class"] == "II"], on="sample_id", how="inner")
        bench_pmids = {"40684438", "41534530", "42155283", "42433597", "pmid:40684438", "pmid:41534530", "pmid:42155283", "pmid:42433597"}
        prior_peps = set(c2_obs.loc[~c2_obs["pmid"].astype(str).isin(bench_pmids), "peptide"].dropna().unique())
        seen_prior = df["peptide"].isin(prior_peps).to_numpy(dtype=bool)

    def inv_r(col: str, floor: float = 0.01) -> np.ndarray:
        v = pd.to_numeric(df[col], errors="coerce").to_numpy(np.float64)
        out = np.full_like(v, np.nan)
        fin = np.isfinite(v)
        out[fin] = 1.0 / (v[fin] + floor)
        return out

    def raw_s(col: str) -> np.ndarray:
        return pd.to_numeric(df[col], errors="coerce").to_numpy(np.float64)

    # All candidate configurations (name, score_array, higher_is_better, family, uses_flanks, open_source, max_len)
    model_specs = [
        # NetMHCIIpan 4.3 (DTU, academic)
        ("NetMHCIIpan 4.3k BA (No-Flank)", inv_r("netmhciipan43k_ba_pr_no_flank"), True, "NetMHCIIpan 4.3k", False, False, 25),
        ("NetMHCIIpan 4.3k BA (3-aa Flanks, Alanine-Pad)", inv_r("netmhciipan43k_ba_pr_termA"), True, "NetMHCIIpan 4.3k", True, False, 25),
        ("NetMHCIIpan 4.3h EL (No-Flank)", inv_r("netmhciipan43h_el_pr_no_flank"), True, "NetMHCIIpan 4.3h", False, False, 25),
        ("NetMHCIIpan 4.3k EL (No-Flank)", inv_r("netmhciipan43k_el_pr_no_flank"), True, "NetMHCIIpan 4.3k", False, False, 25),
        ("NetMHCIIpan 4.3h EL (3-aa Flanks, DTU X-Pad)", inv_r("netmhciipan43h_el_pr"), True, "NetMHCIIpan 4.3h", True, False, 25),
        ("NetMHCIIpan 4.3k EL (3-aa Flanks, DTU X-Pad)", inv_r("netmhciipan43k_el_pr"), True, "NetMHCIIpan 4.3k", True, False, 25),
        ("NetMHCIIpan 4.3h EL (3-aa Flanks, Alanine-Pad)", inv_r("netmhciipan43h_el_pr_termA"), True, "NetMHCIIpan 4.3h", True, False, 25),
        ("NetMHCIIpan 4.3k EL (3-aa Flanks, Alanine-Pad)", inv_r("netmhciipan43k_el_pr_termA"), True, "NetMHCIIpan 4.3k", True, False, 25),
        # MixMHC2pred 2.0.2 (academic)
        ("MixMHC2pred 2.0.2 (No-Context)", inv_r("mixmhc2pred_el_pr_no_flank"), True, "MixMHC2pred 2.0.2", False, False, 21),
        ("MixMHC2pred 2.0.2 (3-aa Flanks, Native Dash)", inv_r("mixmhc2pred_el_pr"), True, "MixMHC2pred 2.0.2", True, False, 21),
        ("MixMHC2pred 2.0.2 (3-aa Flanks, X-Pad)", inv_r("mixmhc2pred_el_pr_xpad"), True, "MixMHC2pred 2.0.2", True, False, 21),
        ("MixMHC2pred 2.0.2 (3-aa Flanks, Alanine-Pad)", inv_r("mixmhc2pred_el_pr_termA"), True, "MixMHC2pred 2.0.2", True, False, 21),
        ("MixMHC2pred 2.0.2 PWM Only", inv_r("mixmhc2pred_pwm_pr"), True, "MixMHC2pred 2.0.2", False, False, 21),
        # DeepMHCIIpro 1.0.2 (open-source)
        ("DeepMHCIIpro 1.0.2 BA (No-Flank)", raw_s("deepmhciipro_ba_no_flank"), True, "DeepMHCIIpro 1.0.2", False, True, 21),
        ("DeepMHCIIpro 1.0.2 BA (3-aa Flanks, X-Pad)", raw_s("deepmhciipro_ba"), True, "DeepMHCIIpro 1.0.2", True, True, 21),
        ("DeepMHCIIpro 1.0.2 EL (No-Flank)", inv_r("deepmhciipro_el_pr_no_flank") if df["deepmhciipro_el_pr_no_flank"].notna().any() else raw_s("deepmhciipro_el_no_flank"), True, "DeepMHCIIpro 1.0.2", False, True, 21),
        ("DeepMHCIIpro 1.0.2 EL (3-aa Flanks, X-Pad)", inv_r("deepmhciipro_el_pr") if df["deepmhciipro_el_pr"].notna().any() else raw_s("deepmhciipro_el"), True, "DeepMHCIIpro 1.0.2", True, True, 21),
        ("DeepMHCIIpro 1.0.2 EL (3-aa Flanks, Alanine-Pad)", inv_r("deepmhciipro_el_pr_termA") if df["deepmhciipro_el_pr_termA"].notna().any() else raw_s("deepmhciipro_el_termA"), True, "DeepMHCIIpro 1.0.2", True, True, 21),
        # Graph-pMHC (non-commercial)
        ("Graph-pMHC (No-Flank)", raw_s("graph_pmhc_el_no_flank"), True, "Graph-pMHC", False, False, 25),
        ("Graph-pMHC (3-aa Flanks, Native End Token)", raw_s("graph_pmhc_el"), True, "Graph-pMHC", True, False, 25),
        ("Graph-pMHC (3-aa Flanks, Alanine-Pad)", raw_s("graph_pmhc_el_termA"), True, "Graph-pMHC", True, False, 25),
        # CapHLA Class II (open-source)
        ("CapHLA Class II BA (No-Flank)", raw_s("caphla_ba"), True, "CapHLA", False, True, 25),
        ("CapHLA Class II EL (No-Flank)", raw_s("caphla_el"), True, "CapHLA", False, True, 25),
        # AEGIS (open-source)
        ("AEGIS (No-Flank)", raw_s("aegis_el"), True, "AEGIS", False, True, 25),
        # HLAIIPred (open-source)
        ("HLAIIPred (No-Flank)", raw_s("hlaiipred_el"), True, "HLAIIPred", False, True, 25),
    ]

    full_rows: list[dict[str, Any]] = []
    matched_rows: list[dict[str, Any]] = []
    for name, sc, hib, fam, uses_fl, is_open, max_len in model_specs:
        r_full = _eval_one(name, sc, y, alleles, loci, full_flank, m_all, seen_prior=seen_prior, higher_is_better=hib)
        r_full.update({"family": fam, "uses_flanks": uses_fl, "open_source": is_open, "max_len": max_len})
        full_rows.append(r_full)

        r_match = _eval_one(name, sc, y, alleles, loci, full_flank, m_matched, seen_prior=seen_prior, higher_is_better=hib)
        r_match.update({"family": fam, "uses_flanks": uses_fl, "open_source": is_open, "max_len": max_len})
        matched_rows.append(r_match)
        print(
            f"[MATCHED 12-21/39al] {name:48s} | AUPRC={r_match.get('auprc', 0):.4f} (nov={r_match.get('novel_auprc') or 0:.4f}, mac={r_match.get('mean_allele_auprc', 0):.4f}) "
            f"| AUROC={r_match.get('auroc', 0):.4f} | P@1%={r_match.get('precision_top1pct', 0):5.1f}% (TFP={r_match.get('fp_top1_terminal_pct', 0):4.1f}%) "
            f"| R@5%dec={r_match.get('recall_decoy_5pct', 0):5.1f}%",
            flush=True,
        )

    # ------------------------------------------------------------------
    # Architectural-diversity Class II ensembles (strictly matched 12-21 / 39 alleles)
    # Using per-allele decoy-calibrated %Rank -> inverse-rank geometric mean
    # ------------------------------------------------------------------
    ens_candidates = {
        "NetMHCIIpan 4.3k (Alanine)": (inv_r("netmhciipan43k_el_pr_termA"), True, False),
        "NetMHCIIpan 4.3h (Alanine)": (inv_r("netmhciipan43h_el_pr_termA"), True, False),
        "MixMHC2pred 2.0.2 (Dash)": (inv_r("mixmhc2pred_el_pr"), True, False),
        "DeepMHCIIpro 1.0.2 (Alanine)": (raw_s("deepmhciipro_el_termA"), True, True),
        "DeepMHCIIpro 1.0.2 (X-Pad)": (raw_s("deepmhciipro_el"), True, True),
        "Graph-pMHC (Native)": (raw_s("graph_pmhc_el"), True, False),
        "CapHLA EL": (raw_s("caphla_el"), True, True),
        "AEGIS": (raw_s("aegis_el"), True, True),
        "HLAIIPred": (raw_s("hlaiipred_el"), True, True),
    }
    inv_dec_ranks: dict[str, np.ndarray] = {}
    for k, (sc, hib, _) in ens_candidates.items():
        pr = _decoy_percentile_rank(sc, alleles, y, higher_is_better=hib)
        inv_dec_ranks[k] = 1.0 / (pr + 0.05)

    # Pick one best representative per model family for clean pairwise / 3-model ensembles
    reps = [
        ("NetMHCIIpan 4.3k (Alanine)", False),
        ("MixMHC2pred 2.0.2 (Dash)", False),
        ("DeepMHCIIpro 1.0.2 (Alanine)", True),
        ("Graph-pMHC (Native)", False),
        ("CapHLA EL", True),
        ("AEGIS", True),
        ("HLAIIPred", True),
    ]
    ens_rows: list[dict[str, Any]] = []
    # Pairwise
    for (k1, o1), (k2, o2) in combinations(reps, 2):
        sc = np.sqrt(inv_dec_ranks[k1] * inv_dec_ranks[k2])
        r = _eval_one(f"{k1} x {k2}", sc, y, alleles, loci, full_flank, m_matched, seen_prior=seen_prior, higher_is_better=True)
        r["n_models"] = 2
        r["open_source"] = bool(o1 and o2)
        ens_rows.append(r)

    # Selected key 3-model and 4-model ensembles
    triples = [
        ("DeepMHCIIpro 1.0.2 (Alanine)", "CapHLA EL", "HLAIIPred", True),
        ("DeepMHCIIpro 1.0.2 (Alanine)", "CapHLA EL", "AEGIS", True),
        ("NetMHCIIpan 4.3k (Alanine)", "MixMHC2pred 2.0.2 (Dash)", "DeepMHCIIpro 1.0.2 (Alanine)", False),
        ("NetMHCIIpan 4.3k (Alanine)", "MixMHC2pred 2.0.2 (Dash)", "Graph-pMHC (Native)", False),
        ("NetMHCIIpan 4.3k (Alanine)", "DeepMHCIIpro 1.0.2 (Alanine)", "Graph-pMHC (Native)", False),
        ("NetMHCIIpan 4.3k (Alanine)", "MixMHC2pred 2.0.2 (Dash)", "CapHLA EL", False),
        ("NetMHCIIpan 4.3k (Alanine)", "DeepMHCIIpro 1.0.2 (Alanine)", "CapHLA EL", False),
        ("MixMHC2pred 2.0.2 (Dash)", "DeepMHCIIpro 1.0.2 (Alanine)", "CapHLA EL", False),
        ("MixMHC2pred 2.0.2 (Dash)", "DeepMHCIIpro 1.0.2 (Alanine)", "Graph-pMHC (Native)", False),
    ]
    for a, b, c, is_open in triples:
        sc = (inv_dec_ranks[a] * inv_dec_ranks[b] * inv_dec_ranks[c]) ** (1.0 / 3.0)
        r = _eval_one(f"{a} x {b} x {c}", sc, y, alleles, loci, full_flank, m_matched, seen_prior=seen_prior, higher_is_better=True)
        r["n_models"] = 3
        r["open_source"] = is_open
        ens_rows.append(r)

    # 4-model grand ensemble
    sc4 = (
        inv_dec_ranks["NetMHCIIpan 4.3k (Alanine)"]
        * inv_dec_ranks["MixMHC2pred 2.0.2 (Dash)"]
        * inv_dec_ranks["DeepMHCIIpro 1.0.2 (Alanine)"]
        * inv_dec_ranks["CapHLA EL"]
    ) ** 0.25
    r4 = _eval_one(
        "NetMHCIIpan 4.3k x MixMHC2pred 2.0.2 x DeepMHCIIpro 1.0.2 x CapHLA EL",
        sc4, y, alleles, loci, full_flank, m_matched, seen_prior=seen_prior, higher_is_better=True,
    )
    r4["n_models"] = 4
    r4["open_source"] = False
    ens_rows.append(r4)
    ens_rows.sort(key=lambda r: -r.get("auprc", 0.0))

    print("\n=== TOP CLASS II ENSEMBLES (Matched 12-21 / 39 alleles) ===", flush=True)
    for r in ens_rows[:12]:
        tag = "[OPEN]" if r["open_source"] else "[ALL] "
        print(f"  {tag} {r['name']:74s} | AUPRC={r['auprc']:.4f} (nov={r.get('novel_auprc') or 0:.4f}, mac={r['mean_allele_auprc']:.4f}) | AUROC={r['auroc']:.4f} | P@1%={r['precision_top1pct']:5.1f}% | R@5%dec={r['recall_decoy_5pct']:5.1f}%", flush=True)

    # ------------------------------------------------------------------
    # MEROPS Cathepsin L / Legumain cleavage lift on flank-blind models
    # ------------------------------------------------------------------
    merops_rows: list[dict[str, Any]] = []
    if "merops_ctsl" in df.columns and df["merops_ctsl"].notna().any():
        ctsl = np.clip(pd.to_numeric(df["merops_ctsl"], errors="coerce").fillna(0.5).to_numpy(np.float64), 0.05, 1.0)
        lgmn = np.clip(pd.to_numeric(df["merops_lgmn"], errors="coerce").fillna(0.5).to_numpy(np.float64), 0.05, 1.0)
        for base_label, base_key in [
            ("CapHLA EL", "CapHLA EL"),
            ("AEGIS", "AEGIS"),
            ("HLAIIPred", "HLAIIPred"),
        ]:
            base_sc = inv_dec_ranks[base_key]
            r0 = _eval_one(f"{base_label} alone", base_sc, y, alleles, loci, full_flank, m_matched)
            r_ctsl = _eval_one(f"{base_label} x MEROPS CTSL^0.15", base_sc * (ctsl ** 0.15), y, alleles, loci, full_flank, m_matched)
            r_lgmn = _eval_one(f"{base_label} x MEROPS LGMN^0.15", base_sc * (lgmn ** 0.15), y, alleles, loci, full_flank, m_matched)
            merops_rows.extend([r0, r_ctsl, r_lgmn])

    # ------------------------------------------------------------------
    # Prefilter comparison summary (for Priority 3 90-heterodimer 12-21-mer sweep)
    # ------------------------------------------------------------------
    # Also evaluate union prefilter: e.g. CapHLA EL top 5% OR MixMHC2pred top 5%
    prefilter_unions = []
    for label, k1, k2 in [
        ("CapHLA EL (top 3%) OR MixMHC2pred 2.0.2 (top 3%)", "CapHLA EL", "MixMHC2pred 2.0.2 (Dash)"),
        ("CapHLA EL (top 3%) OR DeepMHCIIpro 1.0.2 (top 3%)", "CapHLA EL", "DeepMHCIIpro 1.0.2 (Alanine)"),
        ("MixMHC2pred 2.0.2 (top 3%) OR DeepMHCIIpro 1.0.2 (top 3%)", "MixMHC2pred 2.0.2 (Dash)", "DeepMHCIIpro 1.0.2 (Alanine)"),
        ("CapHLA EL (top 3%) OR AEGIS (top 3%)", "CapHLA EL", "AEGIS"),
    ]:
        pr1 = _decoy_percentile_rank(ens_candidates[k1][0], alleles, y, higher_is_better=True)
        pr2 = _decoy_percentile_rank(ens_candidates[k2][0], alleles, y, higher_is_better=True)
        keep = (pr1 <= 3.0) | (pr2 <= 3.0)
        mm = m_matched & np.isfinite(pr1) & np.isfinite(pr2)
        dec_pass = float(100.0 * keep[mm & (y == 0)].mean())
        pos_rec = float(100.0 * keep[mm & (y == 1)].mean())
        prefilter_unions.append({
            "name": label,
            "decoy_pass_pct": round(dec_pass, 2),
            "positive_recall_pct": round(pos_rec, 2),
        })

    # ------------------------------------------------------------------
    # Novelty / pre-2025 Hitlist overlap audit & per-study standings
    # ------------------------------------------------------------------
    novelty_audit = {
        "n_positives_total": int(y.sum()),
        "n_positives_seen_prior": int(seen_prior[y == 1].sum()),
        "pct_positives_seen_prior": round(float(100.0 * seen_prior[y == 1].mean()), 2),
        "n_positives_strictly_novel": int((~seen_prior[y == 1]).sum()),
        "n_decoys_seen_prior": int(seen_prior[y == 0].sum()),
        "pct_decoys_seen_prior": round(float(100.0 * seen_prior[y == 0].mean()), 2),
        "n_positives_matched_strictly_novel": int((~seen_prior[m_matched & (y == 1)]).sum()),
    }

    study_models = [
        ("CapHLA Class II EL", "caphla_el"),
        ("HLAIIPred", "hlaiipred_el"),
        ("DeepMHCIIpro 1.0.2 EL (Alanine)", "deepmhciipro_el_termA"),
        ("NetMHCIIpan 4.3h EL (Alanine)", "netmhciipan43h_el_termA"),
        ("NetMHCIIpan 4.3k EL (Alanine)", "netmhciipan43k_el_termA"),
        ("MixMHC2pred 2.0.2 (Dash)", "mixmhc2pred_el"),
        ("Graph-pMHC (Native)", "graph_pmhc_el"),
        ("AEGIS", "aegis_el"),
    ]
    by_study: list[dict[str, Any]] = []
    for sid, g_idx in df.groupby("study_id").groups.items():
        m_s = np.zeros(len(df), dtype=bool)
        m_s[g_idx] = True
        m_sm = m_s & m_matched
        ym_s = y[m_sm]
        scores_s: dict[str, float] = {}
        for lbl, col in study_models:
            v = pd.to_numeric(df[col], errors="coerce").to_numpy(np.float64)[m_sm]
            fin = np.isfinite(v)
            if int(ym_s[fin].sum()) >= 2:
                scores_s[lbl] = round(float(average_precision_score(ym_s[fin], v[fin])), 4)
        by_study.append({
            "study_id": str(sid),
            "reference_year": int(df.loc[g_idx, "reference_year"].iloc[0]),
            "n_rows_total": int(m_s.sum()),
            "n_positives_total": int(y[m_s].sum()),
            "n_alleles_total": int(df.loc[g_idx, "allele"].nunique()),
            "n_positives_matched": int(ym_s.sum()),
            "n_alleles_matched": int(len(np.unique(alleles[m_sm]))),
            "auprc_by_model": scores_s,
        })

    return {
        "cohort": {
            "n_rows_total": int(len(df)),
            "n_positives_total": int(y.sum()),
            "n_alleles_total": int(df["allele"].nunique()),
            "n_rows_12_21": int(m_12_21.sum()),
            "n_positives_12_21": int(y[m_12_21].sum()),
            "n_rows_matched_12_21_39alleles": int(m_matched.sum()),
            "n_positives_matched_12_21_39alleles": int(y[m_matched].sum()),
            "n_alleles_matched": int(len(np.unique(alleles[m_matched]))),
            "n_terminal_rows_total": int((~full_flank).sum()),
        },
        "novelty_audit": novelty_audit,
        "by_study": by_study,
        "telemetry": telemetry,
        "models_full_12_25": full_rows,
        "models_matched_12_21_39alleles": matched_rows,
        "ensembles_matched": ens_rows,
        "merops_ablation": merops_rows,
        "prefilter_unions": prefilter_unions,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze 42-allele multi-tool Class II benchmark.")
    parser.add_argument(
        "--backfill-dir",
        type=Path,
        default=None,
        help="Optional directory with local aegis.parquet / hlaiipred.parquet / merops.parquet backfills.",
    )
    parser.add_argument(
        "--update-unified",
        action="store_true",
        help="Also store results under exp8_netmhc_minor_versions_and_flanks.class2_multitool_head_to_head in unified_v2_results.json.",
    )
    args = parser.parse_args()

    df, telemetry = merge_backfills(args.backfill_dir)
    results = run_analysis(df, telemetry)
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n")
    print(f"\n[done] Wrote {OUT_JSON}", flush=True)

    if args.update_unified and UNIFIED_JSON.is_file():
        u = json.loads(UNIFIED_JSON.read_text())
        u["exp8_netmhc_minor_versions_and_flanks"]["class2_multitool_head_to_head"] = results
        UNIFIED_JSON.write_text(json.dumps(u, indent=2) + "\n")
        print(f"[done] Updated {UNIFIED_JSON}", flush=True)


if __name__ == "__main__":
    main()
