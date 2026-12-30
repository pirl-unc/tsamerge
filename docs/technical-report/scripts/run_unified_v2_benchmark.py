"""Unified LOH-Aware Full-Proteome Epitope Prioritization Benchmark (v2 Living Technical Report).

Ultra-lean low-memory implementation (< 1.5 GB peak RAM):
  - Processes one cell line at a time for Experiment 0 (LOH Audit, CRO Forensics, Leakage,
    MS Chemistry), Experiment 6 (Blind Validation Vault), and Experiment 7 (Post-Vault
    Apples-to-Apples Mechanistic Dogma), freeing each cell line immediately via gc.collect().
  - For Discovery sweeps (Experiments 1-5), extracts ONLY compact float32/int8 NumPy arrays
    (zero string columns kept in memory, ~600 MB total for all 4 NUT cell lines!).
  - Single-source-of-truth reading strictly from unified_full_proteome_v1/, somatic_mutants_v1/,
    mechanistic_dogma_v1/, and netmhcstabpan_v1/.
"""
from __future__ import annotations

import gc
import json
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.stats import rankdata, spearmanr

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT / "preprints" / "2026-12-29-full-proteome-epitope-prioritization" / "scripts" / "benchmark"))
from benchmark_common import MutationAggregator, default_cache_dir, default_hitlist_dir  # noqa: E402

CACHE = default_cache_dir()
UNIFIED = CACHE / "unified_full_proteome_v1"
SOMATIC = CACHE / "somatic_mutants_v1"
STAB_DIR = CACHE / "netmhcstabpan_v1"
DOGMA_DIR = CACHE / "mechanistic_dogma_v1"
NMP1_DIR = CACHE / "netmhcpan_42_versions_v1"
NMP2_DIR = CACHE / "netmhciipan_43_versions_v1"
HITLIST = default_hitlist_dir()
BJ_PATH = HITLIST / "bekker_jensen_2017_protein_abundance.csv.gz"

OUT_DIR = Path(__file__).resolve().parents[1] / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = OUT_DIR / "unified_v2_results.json"

NUT_CELLS = ("TC-797", "10-15", "14169", "PER403")
NUT_BGS_CELLS = ("TC-797", "10-15", "14169")
VAL_CELLS = ("COLO829", "HCC1395")
ALL_CELLS = NUT_CELLS + VAL_CELLS
CELL_FILE_TAG = {
    "TC-797": "TC_797", "10-15": "10_15", "14169": "14169",
    "PER403": "PER403", "COLO829": "COLO829", "HCC1395": "HCC1395",
}

KD_HYDRO = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

PRED_ALLELE_GROUPS = [
    ("mf_flank_best_allele", [("mf_flank_pres_pct", 100.0), ("mf_flank_pres", 0.0), ("mf_flank_aff_pct", 100.0), ("mf_flank_aff_nm", 50000.0)]),
    ("mf_noflank_best_allele", [("mf_noflank_pres_pct", 100.0), ("mf_noflank_pres", 0.0)]),
    ("mhcprime_best_allele", [("mhcprime_pct", 100.0), ("mhcprime_score", 0.0)]),
    ("nmp42_el_best_allele", [("nmp42_el_pct", 100.0), ("nmp42_el", 0.0)]),
    ("nmp42_ba_best_allele", [("nmp42_ba_pct", 100.0), ("nmp42_ba_nm", 50000.0)]),
    ("netmhcpan42c_el_best_allele", [("netmhcpan42c_el_pr", 100.0), ("netmhcpan42c_el", 0.0)]),
    ("netmhcpan42c_ba_best_allele", [("netmhcpan42c_ba_pr", 100.0), ("netmhcpan42c_ba", 50000.0)]),
    ("netmhcpan42c_el_no_flank_best_allele", [("netmhcpan42c_el_pr_no_flank", 100.0), ("netmhcpan42c_el_no_flank", 0.0)]),
    ("netmhcpan42c_ba_no_flank_best_allele", [("netmhcpan42c_ba_pr_no_flank", 100.0), ("netmhcpan42c_ba_no_flank", 50000.0)]),
    ("netmhcpan42f_el_best_allele", [("netmhcpan42f_el_pr", 100.0), ("netmhcpan42f_el", 0.0)]),
    ("netmhcpan42f_ba_best_allele", [("netmhcpan42f_ba_pr", 100.0), ("netmhcpan42f_ba", 50000.0)]),
    ("netmhcpan42f_el_no_flank_best_allele", [("netmhcpan42f_el_pr_no_flank", 100.0), ("netmhcpan42f_el_no_flank", 0.0)]),
    ("netmhcpan42f_ba_no_flank_best_allele", [("netmhcpan42f_ba_pr_no_flank", 100.0), ("netmhcpan42f_ba_no_flank", 50000.0)]),
    ("netmhcpan42c_el_termA_best_allele", [("netmhcpan42c_el_pr_termA", 100.0), ("netmhcpan42c_el_termA", 0.0)]),
    ("netmhcpan42c_ba_termA_best_allele", [("netmhcpan42c_ba_pr_termA", 100.0), ("netmhcpan42c_ba_termA", 50000.0)]),
    ("netmhcpan42f_el_termA_best_allele", [("netmhcpan42f_el_pr_termA", 100.0), ("netmhcpan42f_el_termA", 0.0)]),
    ("netmhcpan42f_ba_termA_best_allele", [("netmhcpan42f_ba_pr_termA", 100.0), ("netmhcpan42f_ba_termA", 50000.0)]),
    ("bigmhc_el_best_allele", [("bigmhc_el_pct", 100.0), ("bigmhc_el", 0.0)]),
    ("caphla_el_best_allele", [("caphla_el_pct", 100.0), ("caphla_el", 0.0), ("caphla_ba_nm", 50000.0)]),
    ("hlapollo_global_best_allele", [("hlapollo_global_pct", 100.0), ("hlapollo_per_allele_pct", 100.0), ("hlapollo_logit", -15.0)]),
    ("netmhcstabpan_best_allele", [("netmhcstabpan_hl", 0.01), ("netmhcstabpan_pr", 100.0)]),
]

# Minimal column list needed from unified_full_proteome_v1
MIN_COLS = [
    "peptide", "primary_gene", "primary_gene_id", "length", "is_cta",
    "bulk_gene_tpm", "peptide_tpm", "simple_te_human", "simple_te_joint", "ribonn_te",
    "mf_flank_pres", "mf_flank_pres_pct", "mf_flank_aff_nm", "mf_flank_aff_pct", "mf_flank_proc", "mf_flank_best_allele",
    "mf_noflank_pres", "mf_noflank_pres_pct", "mf_noflank_best_allele",
    "mhcprime_score", "mhcprime_pct", "mhcprime_best_allele",
    "nmp42_el", "nmp42_el_pct", "nmp42_el_best_allele",
    "nmp42_ba_nm", "nmp42_ba_pct", "nmp42_ba_best_allele",
    "netmhcpan42c_el", "netmhcpan42c_el_pr", "netmhcpan42c_el_best_allele",
    "netmhcpan42c_ba", "netmhcpan42c_ba_pr", "netmhcpan42c_ba_best_allele",
    "netmhcpan42c_el_no_flank", "netmhcpan42c_el_pr_no_flank", "netmhcpan42c_el_no_flank_best_allele",
    "netmhcpan42c_ba_no_flank", "netmhcpan42c_ba_pr_no_flank", "netmhcpan42c_ba_no_flank_best_allele",
    "netmhcpan42f_el", "netmhcpan42f_el_pr", "netmhcpan42f_el_best_allele",
    "netmhcpan42f_ba", "netmhcpan42f_ba_pr", "netmhcpan42f_ba_best_allele",
    "netmhcpan42f_el_no_flank", "netmhcpan42f_el_pr_no_flank", "netmhcpan42f_el_no_flank_best_allele",
    "netmhcpan42f_ba_no_flank", "netmhcpan42f_ba_pr_no_flank", "netmhcpan42f_ba_no_flank_best_allele",
    "netmhcpan42f_active_el_pr", "netmhcpan42f_active_el_best_allele",
    "netmhcpan42f_active_ba_pr", "netmhcpan42f_active_ba_best_allele",
    "netmhcpan42c_el_termA", "netmhcpan42c_el_pr_termA", "netmhcpan42c_el_termA_best_allele",
    "netmhcpan42c_ba_termA", "netmhcpan42c_ba_pr_termA", "netmhcpan42c_ba_termA_best_allele",
    "netmhcpan42f_el_termA", "netmhcpan42f_el_pr_termA", "netmhcpan42f_el_termA_best_allele",
    "netmhcpan42f_ba_termA", "netmhcpan42f_ba_pr_termA", "netmhcpan42f_ba_termA_best_allele",
    "netmhcpan42f_active_el_pr_termA", "netmhcpan42f_active_el_termA_best_allele",
    "netmhcpan42f_active_ba_pr_termA", "netmhcpan42f_active_ba_termA_best_allele",
    "bigmhc_el", "bigmhc_el_pct", "bigmhc_el_best_allele",
    "caphla_el", "caphla_el_pct", "caphla_el_best_allele", "caphla_ba_nm",
    "hlapollo_global_pct", "hlapollo_logit", "hlapollo_global_best_allele",
    "pep_human_cterm", "pep_human_nterm_cterm", "pep_human_internal_survival", "pep_human_cterm_max_internal",
    "netcleave_i", "tap_max_k0_4", "tap_k0", "tapsmm_max_k0_4", "eramer_mean_34", "ctsl_tot", "nrdc_dibasic",
    "is_ms_bioworks_astral", "is_ms_biognosys", "prm_copy_number_per_cell",
]


# ---------------------------------------------------------------------------
# Fast pure-NumPy single-sort metrics (low memory, zero extra copies)
# ---------------------------------------------------------------------------

def inv_r(pct: np.ndarray, floor: float = 0.01, power: float = 1.0) -> np.ndarray:
    x = np.asarray(pct, dtype=np.float32)
    out = np.where(np.isfinite(x), (1.0 / (np.maximum(x, 0.0) + floor)) ** power, 0.0)
    return out.astype(np.float32, copy=False)


def odds_smooth(prob: np.ndarray, eps: float = 1e-4) -> np.ndarray:
    p = np.clip(np.asarray(prob, dtype=np.float32), eps, 1.0 - eps)
    return np.where(np.isfinite(prob), p / (1.0 - p), 0.0).astype(np.float32, copy=False)


def neg_log_r(pct: np.ndarray, floor: float = 0.01) -> np.ndarray:
    x = np.maximum(np.asarray(pct, dtype=np.float32), 0.0) + floor
    return np.where(np.isfinite(pct), np.maximum(np.log10(100.0 / x), 0.0), 0.0).astype(np.float32, copy=False)


def logistic_norm_ic50(ic50: np.ndarray, midpoint: float = 350.0, width: float = 150.0) -> np.ndarray:
    x = np.asarray(ic50, dtype=np.float32)
    z = np.clip((x - midpoint) / width, -50.0, 50.0)
    raw = 1.0 / (1.0 + np.exp(z))
    n0 = float(1.0 / (1.0 + np.exp(-midpoint / width)))
    return np.where(np.isfinite(x), raw / n0, 0.0).astype(np.float32, copy=False)


def locus_w_arr(alleles: pd.Series, c_w: float = 0.50) -> np.ndarray:
    s = alleles.fillna("").astype(str)
    return np.where((s.str.startswith("HLA-C") | s.str.startswith("C*")).to_numpy(), c_w, 1.0).astype(np.float32)


def sigmoid(x: np.ndarray) -> np.ndarray:
    return (1.0 / (1.0 + np.exp(-np.clip(x, -15.0, 15.0)))).astype(np.float32, copy=False)


def zscore_within_allele(vals: np.ndarray, al_codes: np.ndarray, n_al: int) -> np.ndarray:
    v = np.asarray(vals, dtype=np.float64)
    fin = np.isfinite(v)
    vf = np.where(fin, v, 0.0)
    cnt = np.bincount(al_codes, weights=fin.astype(np.float64), minlength=n_al)
    s1 = np.bincount(al_codes, weights=vf, minlength=n_al)
    s2 = np.bincount(al_codes, weights=vf * vf, minlength=n_al)
    safe_cnt = np.maximum(cnt, 1.0)
    mu = s1 / safe_cnt
    sd = np.sqrt(np.maximum(s2 / safe_cnt - mu * mu, 0.0))
    valid_a = (cnt >= 20) & (sd > 1e-8)
    z = (v - mu[al_codes]) / np.where(valid_a[al_codes], sd[al_codes], 1.0)
    return np.where(fin & valid_a[al_codes], np.clip(z, -4.0, 4.0), 0.0).astype(np.float32)


def fast_metrics_one_sort(
    y_a: np.ndarray,
    s: np.ndarray,
    *,
    y_b: np.ndarray | None = None,
    need_extra: bool = True,
    target_prev: float = 0.0025,
) -> tuple[float, float, float, float, float, float, float]:
    """Compute (ap_a, ap25_a, auc_a, p500_a, p500_25_a, ap_b, ap25_b) from ONE single descending argsort."""
    sc = np.nan_to_num(np.asarray(s, dtype=np.float32), nan=-1e12, posinf=1e12, neginf=-1e12)
    n = len(sc)
    if n == 0:
        return 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0
    order = np.argsort(-sc)
    s_ord = sc[order]
    distinct = np.where(np.diff(s_ord) != 0)[0]
    t_idx = np.concatenate([distinct, np.array([n - 1])])

    def _ap(y_ord: np.ndarray, do_prev: bool) -> tuple[float, float]:
        npos = int(y_ord.sum())
        if npos == 0:
            return 0.0, 0.0
        tps = np.cumsum(y_ord, dtype=np.float64)[t_idx]
        tots = (t_idx + 1).astype(np.float64)
        rec = tps / float(npos)
        prev_rec = np.empty_like(rec)
        prev_rec[0] = 0.0
        prev_rec[1:] = rec[:-1]
        drec = rec - prev_rec
        ap_raw = float(np.sum(drec * (tps / tots)))
        if not do_prev:
            return ap_raw, 0.0
        prev = float(npos) / float(n)
        w_neg = (prev / (1.0 - prev)) / (target_prev / (1.0 - target_prev))
        w_tot = tps + w_neg * (tots - tps)
        return ap_raw, float(np.sum(drec * (tps / np.maximum(w_tot, 1e-12))))

    ya_ord = y_a[order]
    ap_a, ap25_a = _ap(ya_ord, need_extra)
    p500_a, p500_25_a, auc_a = 0.0, 0.0, 0.5
    if need_extra:
        k = min(500, n)
        p500_a = float(100.0 * ya_ord[:k].mean())
        npos = int(ya_ord.sum())
        nneg = n - npos
        if npos > 0 and nneg > 0:
            prev = float(npos) / float(n)
            w_neg = (prev / (1.0 - prev)) / (target_prev / (1.0 - target_prev))
            # Expected P@500 at target_prev via binary search on prefix
            w_ord = np.where(ya_ord == 1, 1.0, w_neg)
            eff_k = k * (float(w_ord.sum()) / float(n))
            csum = np.cumsum(w_ord)
            cut = max(1, min(int(np.searchsorted(csum, eff_k, side="right")), n))
            p500_25_a = float(100.0 * ya_ord[:cut].sum() / max(float(csum[cut - 1]), 1e-12))

            c_tot = (t_idx + 1).astype(np.float64)
            c_pos = np.cumsum(ya_ord, dtype=np.float64)[t_idx]
            blk_pos = np.empty_like(c_pos)
            blk_pos[0] = c_pos[0]
            blk_pos[1:] = c_pos[1:] - c_pos[:-1]
            blk_tot = np.empty_like(c_tot)
            blk_tot[0] = c_tot[0]
            blk_tot[1:] = c_tot[1:] - c_tot[:-1]
            blk_neg = blk_tot - blk_pos
            neg_after = float(nneg) - np.cumsum(blk_neg)
            auc_a = float(np.sum(blk_pos * (neg_after + 0.5 * blk_neg))) / (float(npos) * float(nneg))

    ap_b, ap25_b = (0.0, 0.0)
    if y_b is not None:
        ap_b, ap25_b = _ap(y_b[order], need_extra)
    return ap_a, ap25_a, auc_a, p500_a, p500_25_a, ap_b, ap25_b


def cys_selection_ratios(has_cys: np.ndarray, strong_ba: np.ndarray, score: np.ndarray) -> tuple[float, float]:
    m = strong_ba & np.isfinite(score)
    if int(m.sum()) < 200:
        return 0.0, 0.0
    c = has_cys[m]
    sc = score[m]
    base_c = float(c.mean())
    if base_c <= 1e-9:
        return 0.0, 0.0
    n = len(sc)
    k1 = max(1, int(round(0.01 * n)))
    k5 = max(1, int(round(0.05 * n)))
    i1 = np.argpartition(-sc, k1 - 1)[:k1]
    i5 = np.argpartition(-sc, k5 - 1)[:k5]
    return float(c[i1].mean() / base_c), float(c[i5].mean() / base_c)


def within_stratum_auroc(genes: np.ndarray, lengths: np.ndarray, y: np.ndarray, score: np.ndarray) -> float:
    pos_idx = np.flatnonzero(y == 1)
    if len(pos_idx) == 0:
        return 0.5
    g_codes, _ = pd.factorize(genes, sort=False)
    stratum = g_codes.astype(np.int64) * 32 + lengths.astype(np.int64)
    pos_strata = np.unique(stratum[pos_idx])
    keep = np.isin(stratum, pos_strata)
    st = stratum[keep]
    yv = y[keep].astype(np.int64)
    sv = np.nan_to_num(score[keep], nan=-1e12, posinf=1e12, neginf=-1e12)

    st_id, _ = pd.factorize(st, sort=False)
    n_st = int(st_id.max()) + 1
    n_tot = np.bincount(st_id, minlength=n_st)
    n1 = np.bincount(st_id, weights=yv, minlength=n_st)
    n0 = n_tot - n1

    order = np.lexsort((sv, st_id))
    st_o = st_id[order]
    sv_o = sv[order]
    y_o = yv[order]
    n = len(st_o)

    starts = np.zeros(n_st, dtype=np.int64)
    if n_st > 1:
        starts[1:] = np.cumsum(n_tot[:-1])
    local_pos = np.arange(n, dtype=np.float64) - starts[st_o] + 1.0

    diff = np.empty(n, dtype=bool)
    diff[0] = True
    diff[1:] = (st_o[1:] != st_o[:-1]) | (sv_o[1:] != sv_o[:-1])
    grp_starts = np.flatnonzero(diff)
    grp_ends = np.empty_like(grp_starts)
    grp_ends[:-1] = grp_starts[1:]
    grp_ends[-1] = n
    ranks = local_pos.copy()
    for gi in np.flatnonzero((grp_ends - grp_starts) > 1):
        s0, e0 = int(grp_starts[gi]), int(grp_ends[gi])
        ranks[s0:e0] = 0.5 * (local_pos[s0] + local_pos[e0 - 1])

    rsum_pos = np.bincount(st_o, weights=ranks * y_o, minlength=n_st)
    valid = (n1 > 0) & (n0 > 0)
    if not valid.any():
        return 0.5
    u = rsum_pos[valid] - n1[valid] * (n1[valid] + 1.0) / 2.0
    aucs = u / (n1[valid] * n0[valid])
    return float(np.sum(n1[valid] * aucs) / np.sum(n1[valid]))


def read_cell_df(cell: str, extra_cols: list[str] | None = None, *, with_stab: bool = False, bj_map: dict[str, float] | None = None) -> pd.DataFrame:
    """Read only requested minimal columns for one cell line (keeps RAM < 300 MB per cell)."""
    tag = CELL_FILE_TAG[cell]
    p = UNIFIED / f"{tag}_full_proteome.parquet"
    avail = set(pq.read_schema(p).names)
    want = list(dict.fromkeys(MIN_COLS + (extra_cols or [])))
    cols = [c for c in want if c in avail]
    df = pd.read_parquet(p, columns=cols)
    if with_stab:
        sp = STAB_DIR / f"{tag}_full_proteome_netmhcstabpan.parquet"
        if sp.exists():
            st = pd.read_parquet(sp, columns=["peptide", "netmhcstabpan_hl", "netmhcstabpan_pr", "netmhcstabpan_best_allele", "netmhcstabpan_on_ba_allele_hl", "netmhcstabpan_on_ba_allele_pr"])
            df = df.merge(st, on="peptide", how="left")
    if bj_map is not None:
        df["bj_z"] = df["primary_gene"].astype(str).str.upper().map(bj_map).astype(np.float32)
    return df


def apply_loh_mask_inplace(df: pd.DataFrame, loh_alleles: set[str]) -> None:
    """Mask functionally lost alleles in-place across all predictor columns (zero DataFrame duplication!)."""
    if not loh_alleles:
        return
    loh_list = list(loh_alleles)
    for al_col, targets in PRED_ALLELE_GROUPS:
        if al_col not in df.columns:
            continue
        m = df[al_col].isin(loh_list).to_numpy()
        if not m.any():
            continue
        for col, val in targets:
            if col in df.columns:
                arr = df[col].to_numpy(np.float32, copy=True)
                arr[m] = val
                df[col] = arr
        if al_col == "nmp42_ba_best_allele" and "netmhcstabpan_on_ba_allele_hl" in df.columns:
            for col, val in [("netmhcstabpan_on_ba_allele_hl", 0.01), ("netmhcstabpan_on_ba_allele_pr", 100.0)]:
                if col in df.columns:
                    arr = df[col].to_numpy(np.float32, copy=True)
                    arr[m] = val
                    df[col] = arr
        al_arr = df[al_col].astype(str).to_numpy(copy=True)
        al_arr[m] = ""
        df[al_col] = al_arr


def load_bj_map() -> dict[str, float]:
    if not BJ_PATH.exists():
        return {}
    bj = pd.read_csv(BJ_PATH)
    gcol = next((c for c in bj.columns if "gene" in c.lower()), bj.columns[0])
    vcol = next((c for c in bj.columns if any(k in c.lower() for k in ("ibaq", "copy", "abund", "log", "intensity"))), bj.columns[-1])
    s = pd.to_numeric(bj[vcol], errors="coerce")
    if float(np.nanmedian(s)) > 100:
        s = np.log10(np.maximum(s, 1.0))
    mu, sd = float(np.nanmean(s)), float(np.nanstd(s))
    z = (s - mu) / max(sd, 1e-6)
    mp: dict[str, float] = {}
    for g, zv in zip(bj[gcol].fillna("").astype(str), z):
        if np.isfinite(zv) and g:
            for tok in str(g).split(";"):
                tok = tok.strip().upper()
                if tok:
                    mp[tok] = max(mp.get(tok, -99.0), float(zv))
    return mp


def load_somatic_pair(loh_map: dict[str, set[str]]) -> tuple[dict[str, pd.DataFrame], dict[str, pd.DataFrame]]:
    bj_map = load_bj_map()
    som_raw: dict[str, pd.DataFrame] = {}
    som_loh: dict[str, pd.DataFrame] = {}
    for cell in VAL_CELLS:
        s_all = pd.read_parquet(SOMATIC / f"{cell}_somatic_all_scores.parquet")
        sp = STAB_DIR / f"{cell}_somatic_netmhcstabpan.parquet"
        if sp.exists():
            st = pd.read_parquet(sp)
            s_all = s_all.merge(st, on="peptide", how="left")
        s_all["bj_z"] = s_all["primary_gene"].astype(str).str.upper().map(bj_map).astype(np.float32)
        if "nmp42_el" not in s_all.columns and "nmp42_el_score" in s_all.columns:
            s_all["nmp42_el"] = s_all["nmp42_el_score"]
        if "mf_noflank_pres_pct" not in s_all.columns and "mf_pres_pct" in s_all.columns:
            s_all["mf_noflank_pres_pct"] = s_all["mf_pres_pct"]
            s_all["mf_noflank_pres"] = s_all["mf_pres"]
            s_all["mf_noflank_best_allele"] = s_all["mf_pres_best_allele"]
        if "mf_flank_aff_pct" not in s_all.columns and "mf_aff_pct" in s_all.columns:
            s_all["mf_flank_aff_pct"] = s_all["mf_aff_pct"]
            s_all["mf_flank_aff_nm"] = s_all["mf_aff_nm"]
        if "in_tierB" in s_all.columns:
            s_all = s_all[s_all["in_tierB"] == 1].reset_index(drop=True)
        som_raw[cell] = s_all

        if loh_map.get(cell):
            s_pa = pd.read_parquet(SOMATIC / f"{cell}_somatic_per_allele.parquet")
            pa = s_pa[~s_pa["allele"].isin(loh_map[cell])].copy()
            out = s_all.copy()
            def _reagg(val_col: str, target_cols: dict[str, str], allele_target: str) -> None:
                sub = pa.dropna(subset=[val_col]).sort_values(val_col, ascending=True).drop_duplicates("peptide", keep="first").set_index("peptide")
                peps = out["peptide"]
                for src, dst in target_cols.items():
                    if src in sub.columns:
                        out[dst] = peps.map(sub[src]).to_numpy(np.float32)
                out[allele_target] = peps.map(sub["allele"]).fillna("").astype(str).to_numpy()
            _reagg("mf_flank_pres_pct", {"mf_flank_pres_pct": "mf_flank_pres_pct", "mf_flank_pres": "mf_flank_pres"}, "mf_flank_best_allele")
            _reagg("mf_pres_pct", {"mf_pres_pct": "mf_noflank_pres_pct", "mf_pres": "mf_noflank_pres"}, "mf_noflank_best_allele")
            _reagg("mf_aff_pct", {"mf_aff_pct": "mf_flank_aff_pct", "mf_aff_nm": "mf_flank_aff_nm"}, "mf_aff_best_allele")
            _reagg("nmp42_el_pct", {"nmp42_el_pct": "nmp42_el_pct", "nmp42_el_score": "nmp42_el"}, "nmp42_el_best_allele")
            _reagg("nmp42_ba_pct", {"nmp42_ba_pct": "nmp42_ba_pct", "nmp42_ba_nm": "nmp42_ba_nm"}, "nmp42_ba_best_allele")
            for ver in ("42c", "42f"):
                for sfx in ("", "_no_flank", "_termA"):
                    if f"netmhcpan{ver}_el_pr{sfx}" in pa.columns:
                        _reagg(
                            f"netmhcpan{ver}_el_pr{sfx}",
                            {f"netmhcpan{ver}_el_pr{sfx}": f"netmhcpan{ver}_el_pr{sfx}", f"netmhcpan{ver}_el{sfx}": f"netmhcpan{ver}_el{sfx}"},
                            f"netmhcpan{ver}_el{sfx}_best_allele",
                        )
                    if f"netmhcpan{ver}_ba_pr{sfx}" in pa.columns:
                        _reagg(
                            f"netmhcpan{ver}_ba_pr{sfx}",
                            {f"netmhcpan{ver}_ba_pr{sfx}": f"netmhcpan{ver}_ba_pr{sfx}", f"netmhcpan{ver}_ba{sfx}": f"netmhcpan{ver}_ba{sfx}"},
                            f"netmhcpan{ver}_ba{sfx}_best_allele",
                        )
            _reagg("mhcprime_pct", {"mhcprime_pct": "mhcprime_pct", "mhcprime_score": "mhcprime_score"}, "mhcprime_best_allele")
            _reagg("bigmhc_el_pct", {"bigmhc_el_pct": "bigmhc_el_pct", "bigmhc_el": "bigmhc_el"}, "bigmhc_el_best_allele")
            _reagg("caphla_el_pct", {"caphla_el_pct": "caphla_el_pct", "caphla_el": "caphla_el"}, "caphla_el_best_allele")
            _reagg("caphla_ba_nm", {"caphla_ba_nm": "caphla_ba_nm"}, "caphla_ba_best_allele")
            _reagg("hlapollo_global_pct", {"hlapollo_global_pct": "hlapollo_global_pct", "hlapollo_logit": "hlapollo_logit"}, "hlapollo_global_best_allele")
            if "netmhcstabpan_best_allele" in out.columns:
                m = out["netmhcstabpan_best_allele"].isin(loh_map[cell]).to_numpy()
                out.loc[m, "netmhcstabpan_hl"] = 0.01
                out.loc[m, "netmhcstabpan_pr"] = 100.0
            if "netmhcstabpan_on_ba_allele_hl" in out.columns:
                orig_loh = s_all["nmp42_ba_best_allele"].isin(loh_map[cell]).to_numpy()
                out.loc[orig_loh, "netmhcstabpan_on_ba_allele_hl"] = np.nan
            som_loh[cell] = out
        else:
            som_loh[cell] = s_all.copy()
    return som_raw, som_loh


# ---------------------------------------------------------------------------
# Experiment 0 (Streaming: ONE cell line in RAM at a time -> < 500 MB peak!)
# ---------------------------------------------------------------------------

def run_exp0_streaming() -> dict[str, Any]:
    print("\n=== EXP 0 (STREAMING): LOH AUDIT, CRO FORENSICS, LEAKAGE & MS CHEMISTRY ===", flush=True)
    allele_rows = []
    loh_map: dict[str, set[str]] = {c: set() for c in ALL_CELLS}
    cro_rows = []

    leak_specs = [
        ("NetMHCpan 4.2c BA (No-Flank)", lambda d: inv_r(d["nmp42_ba_pct"].to_numpy(), 0.01)),
        ("MHCflurry 2.5.45 BA", lambda d: inv_r(d["mf_flank_aff_pct"].to_numpy(), 0.01)),
        ("NetMHCpan 4.2c EL (No-Flank)", lambda d: inv_r(d["nmp42_el_pct"].to_numpy(), 0.01)),
        ("NetMHCpan 4.2c EL (3-aa Flanks)", lambda d: inv_r(d["netmhcpan42c_el_pr"].to_numpy(), 0.01)),
        ("NetMHCpan 4.2f EL (3-aa Flanks)", lambda d: inv_r(d["netmhcpan42f_el_pr"].to_numpy(), 0.01)),
        ("CapHLA EL", lambda d: inv_r(d["caphla_el_pct"].to_numpy(), 0.01)),
        ("BigMHC EL", lambda d: inv_r(d["bigmhc_el_pct"].to_numpy(), 0.01)),
        ("MHCflurry 2.5.45 No-Flank", lambda d: inv_r(d["mf_noflank_pres_pct"].to_numpy(), 0.01)),
        ("MHCflurry 2.5.45 Flanked", lambda d: inv_r(d["mf_flank_pres_pct"].to_numpy(), 0.01)),
        ("MHCPrime", lambda d: inv_r(d["mhcprime_pct"].to_numpy(), 0.01)),
        ("HLApollo (10-aa Flanks)", lambda d: inv_r(d["hlapollo_global_pct"].to_numpy(), 0.01)),
        ("MHCflurry + MHCPrime (50/50)", lambda d: np.sqrt(inv_r(d["mf_flank_pres_pct"].to_numpy(), 0.01) * inv_r(d["mhcprime_pct"].to_numpy(), 0.01))),
        ("MHCPrime + HLApollo (50/50)", lambda d: np.sqrt(inv_r(d["mhcprime_pct"].to_numpy(), 0.01) * inv_r(d["hlapollo_global_pct"].to_numpy(), 0.01))),
    ]
    leak_acc: dict[str, dict[str, list[float]]] = {m: {"nut_a": [], "nut_b": [], "val_b": []} for m, _ in leak_specs}
    chem_acc: dict[str, dict[str, list[float]]] = {
        k: {"c": [], "m": [], "h": [], "p1": [], "il": []}
        for k in ("NUT 4 Lines | MS Bioworks Astral (2026)", "NUT 3 Lines | Biognosys DIA (2023)", "COLO829, HCC1395 | Biognosys DIA (2026)")
    }

    for cell in ALL_CELLS:
        df = read_cell_df(cell, extra_cols=["n_flank"])
        df_nc = df[df["is_cta"] == 0]
        df_cta = df[df["is_cta"] == 1]
        ms_primary = "is_ms_bioworks_astral" if cell in NUT_CELLS else "is_ms_biognosys"

        # 0A. Per-allele LOH audit (pre-masking)
        alleles = sorted(a for a in df_nc["nmp42_el_best_allele"].dropna().unique() if a)
        c_rows = []
        tot_h = int(df_nc[ms_primary].sum())
        for a in alleles:
            loc = a.split("*")[0]
            s01 = df_nc[(df_nc["nmp42_el_best_allele"] == a) & (df_nc["nmp42_el_pct"] <= 0.1) & (df_nc["peptide_tpm"] >= 10.0)]
            s05 = df_nc[(df_nc["nmp42_el_best_allele"] == a) & (df_nc["nmp42_el_pct"] <= 0.5) & (df_nc["peptide_tpm"] >= 1.0)]
            s_all = df_nc[df_nc["nmp42_el_best_allele"] == a]
            hits9 = s05[(s05[ms_primary] == 1) & (s05["length"] == 9)]["peptide"].tolist()
            p2 = Counter(p[1] for p in hits9).most_common(2) if hits9 else []
            p5 = Counter(p[4] for p in hits9).most_common(2) if hits9 else []
            p9 = Counter(p[-1] for p in hits9).most_common(2) if hits9 else []
            c_rows.append({
                "cell": cell, "allele": a, "locus": loc,
                "n_top01_tpm10": int(len(s01)), "hits_top01_tpm10": int(s01[ms_primary].sum()),
                "rec01_pct": float(100.0 * s01[ms_primary].mean()) if len(s01) else 0.0,
                "n_top05_tpm1": int(len(s05)), "hits_top05_tpm1": int(s05[ms_primary].sum()),
                "rec05_pct": float(100.0 * s05[ms_primary].mean()) if len(s05) else 0.0,
                "total_hits": int(s_all[ms_primary].sum()),
                "hit_share_pct": float(100.0 * s_all[ms_primary].sum() / max(1, tot_h)),
                "motif_p2": ", ".join(f"{k}:{round(100*v/len(hits9))}%" for k, v in p2),
                "motif_p5": ", ".join(f"{k}:{round(100*v/len(hits9))}%" for k, v in p5),
                "motif_p9": ", ".join(f"{k}:{round(100*v/len(hits9))}%" for k, v in p9),
            })
        max_ab = max(r["rec01_pct"] for r in c_rows if r["locus"] in ("HLA-A", "HLA-B"))
        loc_max = {loc: max(r["rec01_pct"] for r in c_rows if r["locus"] == loc) for loc in ("HLA-A", "HLA-B", "HLA-C") if any(r["locus"] == loc for r in c_rows)}
        for r in c_rows:
            r["vs_best_ab"] = float(r["rec01_pct"] / max(max_ab, 1e-9))
            r["vs_same_locus"] = float(r["rec01_pct"] / max(loc_max.get(r["locus"], 1e-9), 1e-9))
            r["flagged_loh"] = bool((r["vs_best_ab"] < 0.08) and (r["vs_same_locus"] <= 0.32))
            if r["flagged_loh"]:
                loh_map[cell].add(r["allele"])
            allele_rows.append(r)

        # 0B. CRO forensics (compute germline score before masking, then mask in-place!)
        def _std_score(d: pd.DataFrame) -> np.ndarray:
            ir_mf = inv_r(d["mf_flank_pres_pct"].to_numpy(), 0.01)
            ir_mp = inv_r(d["mhcprime_pct"].to_numpy(), 0.01)
            lw = 0.5 * locus_w_arr(d["mf_flank_best_allele"]) + 0.5 * locus_w_arr(d["mhcprime_best_allele"])
            sup = np.log2(1.0 + np.maximum(d["peptide_tpm"].fillna(0.0).to_numpy(np.float32), 0.0))
            return (lw * np.sqrt(ir_mf * ir_mp) * sup).astype(np.float32)

        s_germ = _std_score(df_nc)
        # Precompute non-binder stats BEFORE masking (on germline alleles!)
        ms_specs = [("MS Bioworks Astral DIA (2026)", "is_ms_bioworks_astral", "NUT 4 Lines | MS Bioworks Astral (2026)")] if cell in NUT_CELLS else [("Biognosys timsUltra-AIP DIA (2026)", "is_ms_biognosys", "COLO829, HCC1395 | Biognosys DIA (2026)")]
        if cell in NUT_BGS_CELLS:
            ms_specs.append(("Biognosys DIA (2023, Study 4056)", "is_ms_biognosys", "NUT 3 Lines | Biognosys DIA (2023)"))

        pre_stats = {}
        for cro_label, ms_col, _ in ms_specs:
            y = df_nc[ms_col].to_numpy(np.int8)
            hits = df_nc[y == 1]
            nb = hits[hits["nmp42_el_pct"] > 5.0]
            g_ap, g_ap25, g_auc, g_p500, g_p500_25, _, _ = fast_metrics_one_sort(y, s_germ, need_extra=True)
            pre_stats[cro_label] = {
                "n_noncta_rows": int(len(df_nc)),
                "n_noncta_hits": int(y.sum()),
                "n_cta_rows": int(len(df_cta)),
                "n_cta_hits": int(df_cta[ms_col].sum()),
                "n_genes": int(df_nc["primary_gene_id"].nunique()),
                "prevalence_pct": float(100.0 * y.mean()),
                "pct_nonbinders_gt5": float(100.0 * len(nb) / max(1, len(hits))),
                "p99_nmp42_el_pct": float(np.nanpercentile(hits["nmp42_el_pct"], 99)) if len(hits) else 0.0,
                "pct_8mers": float(100.0 * (hits["length"] == 8).mean()) if len(hits) else 0.0,
                "pct_9mers": float(100.0 * (hits["length"] == 9).mean()) if len(hits) else 0.0,
                "pct_cys_hits": float(100.0 * hits["peptide"].str.contains("C", regex=False).mean()) if len(hits) else 0.0,
                "median_tpm_hits": float(hits["peptide_tpm"].median()) if len(hits) else 0.0,
                "nb_c_kr_pct": float(nb["peptide"].str[-1].isin(["K", "R"]).mean() * 100.0) if len(nb) else 0.0,
                "nb_prev_kr_pct": float(nb["n_flank"].fillna("").str[-1:].isin(["K", "R"]).mean() * 100.0) if len(nb) else 0.0,
                "nb_full_tryptic_pct": float((nb["peptide"].str[-1].isin(["K", "R"]) & nb["n_flank"].fillna("").str[-1:].isin(["K", "R"])).mean() * 100.0) if len(nb) else 0.0,
                "nb_top_genes": nb["primary_gene"].value_counts().head(5).to_dict() if len(nb) else {},
                "germline_auprc": g_ap, "germline_auprc_025": g_ap25, "germline_auroc": g_auc,
                "germline_p500": g_p500, "germline_p500_025": g_p500_25,
            }
        del s_germ

        # Mask LOH alleles IN-PLACE on df (zero extra DataFrame copy!)
        apply_loh_mask_inplace(df, loh_map[cell])
        df_nc = df[df["is_cta"] == 0]
        s_loh = _std_score(df_nc)
        for cro_label, ms_col, chem_key in ms_specs:
            y = df_nc[ms_col].to_numpy(np.int8)
            l_ap, l_ap25, l_auc, l_p500, l_p500_25, _, _ = fast_metrics_one_sort(y, s_loh, need_extra=True)
            cro_rows.append({
                "cell": cell, "cro": cro_label, "ms_col": ms_col,
                **pre_stats[cro_label],
                "loh_auprc": l_ap, "loh_auprc_025": l_ap25, "loh_auroc": l_auc,
                "loh_p500": l_p500, "loh_p500_025": l_p500_25,
            })

            # 0D. MS Chemistry Bias on LOH-aware active strong BA binders
            sb = df_nc[(df_nc["nmp42_ba_pct"] <= 0.50) & (df_nc["peptide_tpm"] >= 1.0)]
            ysb = sb[ms_col].to_numpy(np.int8)
            peps = sb["peptide"].astype(str)
            base = float(ysb.mean())
            if base > 0:
                has_c = peps.str.contains("C", regex=False).to_numpy()
                has_m = peps.str.contains("M", regex=False).to_numpy()
                p1_rk = peps.str[0].isin(["R", "K"]).to_numpy()
                gravy = np.fromiter((sum(KD_HYDRO.get(ch, 0.0) for ch in p) / len(p) for p in peps), dtype=np.float32, count=len(peps))
                hydro = gravy < -1.5
                chem_acc[chem_key]["c"].append(float(ysb[has_c].mean() / base) if has_c.any() else np.nan)
                chem_acc[chem_key]["m"].append(float(ysb[has_m].mean() / base) if has_m.any() else np.nan)
                chem_acc[chem_key]["h"].append(float(ysb[hydro].mean() / base) if hydro.any() else np.nan)
                chem_acc[chem_key]["p1"].append(float(ysb[p1_rk].mean() / base) if p1_rk.any() else np.nan)
            hits_p = df_nc.loc[y == 1, "peptide"].astype(str)
            il_keys = hits_p.str.replace("I", "L", regex=False)
            all_il_cnt = df_nc["peptide"].astype(str).str.replace("I", "L", regex=False).value_counts()
            chem_acc[chem_key]["il"].append(float((il_keys.map(all_il_cnt) > 1).mean() * 100.0))
        del s_loh

        # 0C. Leakage Audit (streaming per cell line!)
        genes = df_nc["primary_gene_id"].to_numpy()
        lens = df_nc["length"].to_numpy()
        y_a = df_nc["is_ms_bioworks_astral"].to_numpy(np.int8) if cell in NUT_CELLS else None
        y_b = df_nc["is_ms_biognosys"].to_numpy(np.int8) if (cell in NUT_BGS_CELLS or cell in VAL_CELLS) else None
        for mname, mfn in leak_specs:
            sc = mfn(df_nc)
            if y_a is not None:
                leak_acc[mname]["nut_a"].append(within_stratum_auroc(genes, lens, y_a, sc))
            if y_b is not None:
                if cell in NUT_BGS_CELLS:
                    leak_acc[mname]["nut_b"].append(within_stratum_auroc(genes, lens, y_b, sc))
                else:
                    leak_acc[mname]["val_b"].append(within_stratum_auroc(genes, lens, y_b, sc))
        print(f"  Exp 0 finished {cell:8s} (LOH={sorted(loh_map[cell])})", flush=True)
        del df, df_nc, df_cta
        gc.collect()

    leak_rows = [
        {
            "model": mname,
            "nut_astral_seq_auroc": float(np.mean(leak_acc[mname]["nut_a"])),
            "nut_bgs_seq_auroc": float(np.mean(leak_acc[mname]["nut_b"])),
            "val_bgs_seq_auroc": float(np.mean(leak_acc[mname]["val_b"])),
            "delta_nut_minus_val": float(np.mean(leak_acc[mname]["nut_a"]) - np.mean(leak_acc[mname]["val_b"])),
        }
        for mname, _ in leak_specs
    ]
    chem_rows = [
        {
            "cohort": k,
            "cys_rel_rate": float(np.nanmean(v["c"])),
            "met_rel_rate": float(np.nanmean(v["m"])),
            "gravy_lt_m15_rel_rate": float(np.nanmean(v["h"])),
            "p1_rk_rel_rate": float(np.nanmean(v["p1"])),
            "il_ambiguous_hits_pct": float(np.mean(v["il"])),
        }
        for k, v in chem_acc.items()
    ]
    return {
        "allele_loh_audit": allele_rows,
        "loh_map": {c: sorted(v) for c, v in loh_map.items()},
        "cro_forensics": cro_rows,
        "leakage_audit": leak_rows,
        "ms_chemistry_bias": chem_rows,
    }


# ---------------------------------------------------------------------------
# Compact Discovery Array Store (~600 MB total for all 4 NUT cell lines!)
# ---------------------------------------------------------------------------

def load_nut_compact(loh_map: dict[str, set[str]]) -> dict[str, dict[str, np.ndarray]]:
    """Load ONLY compact float32/int8/bool arrays for the 4 NUT Discovery cell lines (~600 MB RAM total)."""
    nut: dict[str, dict[str, np.ndarray]] = {}
    for cell in NUT_CELLS:
        df = read_cell_df(cell)
        apply_loh_mask_inplace(df, loh_map[cell])
        d: dict[str, np.ndarray] = {}
        d["noncta"] = (df["is_cta"] == 0).to_numpy()
        d["cta"] = (df["is_cta"] == 1).to_numpy()
        d["y_a"] = df["is_ms_bioworks_astral"].to_numpy(np.int8)
        d["y_b"] = df["is_ms_biognosys"].to_numpy(np.int8) if cell in NUT_BGS_CELLS else np.zeros(len(df), dtype=np.int8)
        d["prm_m"] = df["prm_copy_number_per_cell"].notna().to_numpy()
        d["prm_y"] = df.loc[d["prm_m"], "prm_copy_number_per_cell"].to_numpy(np.float64)
        d["has_cys"] = df["peptide"].astype(str).str.contains("C", regex=False).to_numpy()
        d["strong_ba"] = (df["nmp42_ba_pct"].to_numpy(np.float32) <= 0.50)

        for col in [
            "bulk_gene_tpm", "peptide_tpm", "simple_te_human", "simple_te_joint", "ribonn_te",
            "mf_flank_pres", "mf_flank_pres_pct", "mf_flank_aff_nm", "mf_flank_aff_pct", "mf_flank_proc",
            "mf_noflank_pres_pct", "mhcprime_score", "mhcprime_pct",
            "nmp42_el", "nmp42_el_pct", "nmp42_ba_nm", "nmp42_ba_pct",
            "netmhcpan42c_el", "netmhcpan42c_el_pr", "netmhcpan42c_ba", "netmhcpan42c_ba_pr",
            "netmhcpan42c_el_no_flank", "netmhcpan42c_el_pr_no_flank", "netmhcpan42c_ba_no_flank", "netmhcpan42c_ba_pr_no_flank",
            "netmhcpan42f_el", "netmhcpan42f_el_pr", "netmhcpan42f_ba", "netmhcpan42f_ba_pr",
            "netmhcpan42f_el_no_flank", "netmhcpan42f_el_pr_no_flank", "netmhcpan42f_ba_no_flank", "netmhcpan42f_ba_pr_no_flank",
            "netmhcpan42c_el_pr_termA", "netmhcpan42c_ba_pr_termA",
            "netmhcpan42f_el_pr_termA", "netmhcpan42f_ba_pr_termA",
            "bigmhc_el_pct", "caphla_el_pct", "hlapollo_global_pct",
            "pep_human_cterm", "pep_human_nterm_cterm", "pep_human_internal_survival", "pep_human_cterm_max_internal",
            "netcleave_i", "tap_max_k0_4", "tap_k0", "tapsmm_max_k0_4", "eramer_mean_34", "ctsl_tot", "nrdc_dibasic",
        ]:
            d[col] = df[col].to_numpy(np.float32)

        for al_key, al_col in [
            ("lw_nb", "nmp42_ba_best_allele"), ("lw_ne", "nmp42_el_best_allele"),
            ("lw_42c_el", "netmhcpan42c_el_best_allele"), ("lw_42c_ba", "netmhcpan42c_ba_best_allele"),
            ("lw_42f_el", "netmhcpan42f_el_best_allele"), ("lw_42f_ba", "netmhcpan42f_ba_best_allele"),
            ("lw_42c_el_tA", "netmhcpan42c_el_termA_best_allele"), ("lw_42c_ba_tA", "netmhcpan42c_ba_termA_best_allele"),
            ("lw_42f_el_tA", "netmhcpan42f_el_termA_best_allele"), ("lw_42f_ba_tA", "netmhcpan42f_ba_termA_best_allele"),
            ("lw_42f_el_nf", "netmhcpan42f_el_no_flank_best_allele"), ("lw_42f_ba_nf", "netmhcpan42f_ba_no_flank_best_allele"),
            ("lw_mf", "mf_flank_best_allele"), ("lw_mnf", "mf_noflank_best_allele"),
            ("lw_mp", "mhcprime_best_allele"), ("lw_bm", "bigmhc_el_best_allele"),
            ("lw_cap", "caphla_el_best_allele"), ("lw_ap", "hlapollo_global_best_allele"),
        ]:
            d[al_key] = locus_w_arr(df[al_col])

        # Precompute standard SimpleTE abundance
        tpm = np.nan_to_num(d["peptide_tpm"], nan=0.0)
        te_h = np.where(np.isfinite(d["simple_te_human"]), d["simple_te_human"], 0.0)
        d["sup_st05"] = np.log2(1.0 + np.maximum(tpm * np.exp(0.5 * te_h), 0.0)).astype(np.float32)
        nut[cell] = d
        del df
        gc.collect()
    print("Loaded compact float32 Discovery arrays for all 4 NUT cell lines (< 700 MB RAM)", flush=True)
    return nut


def eval_nut_compact(nut: dict[str, dict[str, np.ndarray]], scores_by_cell: dict[str, np.ndarray], *, need_extra: bool = True) -> dict[str, float]:
    na_l, na25_l, na_auc, na_p500, nb_l, nb25_l, nc_l = [], [], [], [], [], [], []
    prm_s, prm_y = [], []
    for c in NUT_CELLS:
        d = nut[c]
        sc = scores_by_cell[c]
        nc = d["noncta"]
        ct = d["cta"]
        yb = d["y_b"][nc] if c in NUT_BGS_CELLS else None
        ap_a, ap25_a, auc_a, p500_a, _, ap_b, ap25_b = fast_metrics_one_sort(d["y_a"][nc], sc[nc], y_b=yb, need_extra=need_extra)
        cta_ap, _, _, _, _, _, _ = fast_metrics_one_sort(d["y_a"][ct], sc[ct], need_extra=False)
        na_l.append(ap_a)
        na25_l.append(ap25_a)
        na_auc.append(auc_a)
        na_p500.append(p500_a)
        nc_l.append(cta_ap)
        if c in NUT_BGS_CELLS:
            nb_l.append(ap_b)
            nb25_l.append(ap25_b)
        if need_extra and d["prm_m"].any():
            prm_s.extend(sc[d["prm_m"]].tolist())
            prm_y.extend(d["prm_y"].tolist())
    na, nb, nc_v = float(np.mean(na_l)), float(np.mean(nb_l)), float(np.mean(nc_l))
    rho = float(spearmanr(prm_s, prm_y).statistic) if (need_extra and len(prm_s) >= 5) else 0.0
    if not np.isfinite(rho):
        rho = 0.0
    return {
        "nut_astral_auprc": na, "nut_astral_auprc_025": float(np.mean(na25_l)),
        "nut_astral_auroc": float(np.mean(na_auc)), "nut_astral_p500": float(np.mean(na_p500)),
        "nut_bgs_auprc": nb, "nut_bgs_auprc_025": float(np.mean(nb25_l)),
        "nut_cta_auprc": nc_v, "discovery_composite": float((na + nb + nc_v) / 3.0),
        "prm_rho": rho,
    }


def _proc_base_compact(d: dict[str, np.ndarray], col: str) -> np.ndarray:
    if col == "mech_pepsickle_deeptap":
        p = np.clip(np.nan_to_num(d["pep_human_cterm"], nan=0.70), 0.05, 1.0)
        t = np.clip(np.nan_to_num(d["tap_max_k0_4"], nan=0.70), 0.05, 1.0)
        return np.sqrt(p * t).astype(np.float32)
    if col in ("tapsmm_max_k0_4", "eramer_mean_34", "ctsl_tot"):
        v = d[col]
        fin = np.isfinite(v)
        mu = float(np.nanmean(v)) if fin.any() else 0.0
        sd = float(np.nanstd(v)) if fin.any() else 1.0
        z = np.where(fin, np.clip((v - mu) / max(sd, 1e-6), -4.0, 4.0), 0.0)
        return sigmoid(z)
    v = d[col]
    med = float(np.nanmedian(v)) if np.any(np.isfinite(v)) else 0.5
    return np.clip(np.where(np.isfinite(v), v, med), 0.03, 1.0).astype(np.float32)


def run_exp1_compact(nut: dict[str, dict[str, np.ndarray]]) -> dict[str, Any]:
    print("\n=== EXP 1: TRANSFORMS, COMBINERS & ABUNDANCE COUPLING (DISCOVERY ONLY) ===", flush=True)
    # Define rule factories lazily so we NEVER hold 44 x 4 arrays in RAM simultaneously!
    def _eval_rule(fn) -> dict[str, float]:
        return eval_nut_compact(nut, {c: fn(nut[c]) for c in NUT_CELLS}, need_extra=True)

    def _abund(d):
        tpm = np.nan_to_num(d["peptide_tpm"], nan=0.0)
        te = np.where(np.isfinite(d["simple_te_human"]), d["simple_te_human"], 0.0)
        return np.maximum(tpm * np.exp(0.5 * te), 0.0).astype(np.float32)

    def _core_pep(d):
        lw = 0.5 * d["lw_mf"] + 0.5 * d["lw_mp"]
        pep = np.clip(np.nan_to_num(d["pep_human_nterm_cterm"], nan=0.5), 0.05, 1.0)
        return lw * np.sqrt(inv_r(d["mf_flank_pres_pct"]) * inv_r(d["mhcprime_pct"])) * (pep ** 0.15)

    specs = [
        ("T0 | OpenVax v1: NetMHCpan BA logistic(350,150) x sqrt(TPM)", lambda d: logistic_norm_ic50(d["nmp42_ba_nm"]) * np.sqrt(np.maximum(np.nan_to_num(d["peptide_tpm"], nan=0.0), 0.0))),
        ("T0 | NetMHCpan BA inv_rank x sqrt(TPM)", lambda d: inv_r(d["nmp42_ba_pct"]) * np.sqrt(np.maximum(np.nan_to_num(d["peptide_tpm"], nan=0.0), 0.0))),
        ("T0 | NetMHCpan BA inv_rank x log2(1+Abund)", lambda d: inv_r(d["nmp42_ba_pct"]) * d["sup_st05"]),
        ("T0 | NetMHCpan BA inv_rank x HLA-C 0.50 x log2(1+Abund)", lambda d: d["lw_nb"] * inv_r(d["nmp42_ba_pct"]) * d["sup_st05"]),
        ("T0 | OpenVax v1: MHCflurry BA logistic(350,150) x sqrt(TPM)", lambda d: logistic_norm_ic50(d["mf_flank_aff_nm"]) * np.sqrt(np.maximum(np.nan_to_num(d["peptide_tpm"], nan=0.0), 0.0))),
        ("T0 | MHCflurry BA inv_rank x HLA-C 0.50 x log2(1+Abund)", lambda d: d["lw_mf"] * inv_r(d["mf_flank_aff_pct"]) * d["sup_st05"]),
        ("T0 | NetMHCpan EL raw prob x sqrt(TPM)", lambda d: np.nan_to_num(d["nmp42_el"], nan=0.0) * np.sqrt(np.maximum(np.nan_to_num(d["peptide_tpm"], nan=0.0), 0.0))),
        ("T0 | NetMHCpan EL inv_rank x HLA-C 0.50 x log2(1+Abund)", lambda d: d["lw_ne"] * inv_r(d["nmp42_el_pct"]) * d["sup_st05"]),
        ("T0 | NetMHCpan 4.2c EL (3-aa Flanks) inv_rank x HLA-C 0.50 x log2(1+Abund)", lambda d: d["lw_42c_el"] * inv_r(d["netmhcpan42c_el_pr"]) * d["sup_st05"]),
        ("T0 | NetMHCpan 4.2f EL (3-aa Flanks) inv_rank x HLA-C 0.50 x log2(1+Abund)", lambda d: d["lw_42f_el"] * inv_r(d["netmhcpan42f_el_pr"]) * d["sup_st05"]),
        ("T0 | NetMHCpan 4.2f BA (3-aa Flanks) inv_rank x HLA-C 0.50 x log2(1+Abund)", lambda d: d["lw_42f_ba"] * inv_r(d["netmhcpan42f_ba_pr"]) * d["sup_st05"]),
        ("T0 | OpenVax v1 + MHCflurry Pres (Naive Prob x sqrt TPM)", lambda d: np.nan_to_num(d["mf_flank_pres"], nan=0.0) * np.sqrt(np.maximum(np.nan_to_num(d["peptide_tpm"], nan=0.0), 0.0))),
        ("T0 | MHCflurry Flanked raw prob x log2(1+Abund)", lambda d: np.nan_to_num(d["mf_flank_pres"], nan=0.0) * d["sup_st05"]),
        ("T0 | MHCflurry Flanked inv_rank x sqrt(TPM)", lambda d: inv_r(d["mf_flank_pres_pct"]) * np.sqrt(np.maximum(np.nan_to_num(d["peptide_tpm"], nan=0.0), 0.0))),
        ("T0 | MHCflurry Flanked inv_rank x HLA-C 0.50 x log2(1+Abund)", lambda d: d["lw_mf"] * inv_r(d["mf_flank_pres_pct"]) * d["sup_st05"]),
        ("P1_MF | Raw prob p x log2(1+A)", lambda d: d["lw_mf"] * np.nan_to_num(d["mf_flank_pres"], nan=0.0) * d["sup_st05"]),
        ("P1_MF | Smoothed odds(p) x log2(1+A)", lambda d: d["lw_mf"] * odds_smooth(d["mf_flank_pres"]) * d["sup_st05"]),
        ("P1_MF | -log10(%Rank+0.01) x log2(1+A)", lambda d: d["lw_mf"] * neg_log_r(d["mf_flank_pres_pct"]) * d["sup_st05"]),
        ("P1_MF | inv_rank^0.5 (f=0.01) x log2(1+A)", lambda d: d["lw_mf"] * inv_r(d["mf_flank_pres_pct"], 0.01, 0.5) * d["sup_st05"]),
        ("P1_MF | inv_rank^1.0 (f=0.005) x log2(1+A)", lambda d: d["lw_mf"] * inv_r(d["mf_flank_pres_pct"], 0.005, 1.0) * d["sup_st05"]),
        ("P1_MF | inv_rank^1.0 (f=0.01) x log2(1+A)", lambda d: d["lw_mf"] * inv_r(d["mf_flank_pres_pct"], 0.01, 1.0) * d["sup_st05"]),
        ("P1_MF | inv_rank^1.0 (f=0.02) x log2(1+A)", lambda d: d["lw_mf"] * inv_r(d["mf_flank_pres_pct"], 0.02, 1.0) * d["sup_st05"]),
        ("P1_MF | inv_rank^1.5 (f=0.01) x log2(1+A)", lambda d: d["lw_mf"] * inv_r(d["mf_flank_pres_pct"], 0.01, 1.5) * d["sup_st05"]),
        ("P2_MF+MP | Geomean inv_rank (multiplicative)", lambda d: (0.5 * d["lw_mf"] + 0.5 * d["lw_mp"]) * np.sqrt(inv_r(d["mf_flank_pres_pct"]) * inv_r(d["mhcprime_pct"])) * d["sup_st05"]),
        ("P2_MF+MP | Arithmetic mean inv_rank (linear sum)", lambda d: (0.5 * d["lw_mf"] + 0.5 * d["lw_mp"]) * 0.5 * (inv_r(d["mf_flank_pres_pct"]) + inv_r(d["mhcprime_pct"])) * d["sup_st05"]),
        ("P2_MF+MP | Harmonic mean inv_rank (1/mean %Rank)", lambda d: (0.5 * d["lw_mf"] + 0.5 * d["lw_mp"]) * (2.0 / (1.0 / np.maximum(inv_r(d["mf_flank_pres_pct"]), 1e-6) + 1.0 / np.maximum(inv_r(d["mhcprime_pct"]), 1e-6))) * d["sup_st05"]),
        ("P2_MF+MP | Min inv_rank (Worst-of-2)", lambda d: (0.5 * d["lw_mf"] + 0.5 * d["lw_mp"]) * np.minimum(inv_r(d["mf_flank_pres_pct"]), inv_r(d["mhcprime_pct"])) * d["sup_st05"]),
        ("P2_MF+MP | Max inv_rank (Best-of-2)", lambda d: (0.5 * d["lw_mf"] + 0.5 * d["lw_mp"]) * np.maximum(inv_r(d["mf_flank_pres_pct"]), inv_r(d["mhcprime_pct"])) * d["sup_st05"]),
        ("P2_MF+MP | Geomean smoothed odds", lambda d: (0.5 * d["lw_mf"] + 0.5 * d["lw_mp"]) * np.sqrt(odds_smooth(d["mf_flank_pres"]) * odds_smooth(d["mhcprime_score"])) * d["sup_st05"]),
        ("P2_MF+MP | Linear sum raw probs x log2(1+A)", lambda d: (0.5 * d["lw_mf"] + 0.5 * d["lw_mp"]) * 0.5 * (np.nan_to_num(d["mf_flank_pres"], nan=0.0) + np.nan_to_num(d["mhcprime_score"], nan=0.0)) * d["sup_st05"]),
        ("P2_MF+MP | Linear sum -log10(%Rank) x log2(1+A)", lambda d: (0.5 * d["lw_mf"] + 0.5 * d["lw_mp"]) * 0.5 * (neg_log_r(d["mf_flank_pres_pct"]) + neg_log_r(d["mhcprime_pct"])) * d["sup_st05"]),
        ("P2_3MOD | Geomean inv_rank (multiplicative)", lambda d: ((d["lw_mf"] + d["lw_mp"] + d["lw_ap"]) / 3.0) * ((inv_r(d["mf_flank_pres_pct"]) * inv_r(d["mhcprime_pct"]) * inv_r(d["hlapollo_global_pct"])) ** (1.0 / 3.0)) * d["sup_st05"]),
        ("P2_3MOD | Arithmetic mean inv_rank (linear sum)", lambda d: ((d["lw_mf"] + d["lw_mp"] + d["lw_ap"]) / 3.0) * ((inv_r(d["mf_flank_pres_pct"]) + inv_r(d["mhcprime_pct"]) + inv_r(d["hlapollo_global_pct"])) / 3.0) * d["sup_st05"]),
        ("P3_CPL | Zero RNA (Core only)", _core_pep),
        ("P3_CPL | Core * log2(1+A)^0.5", lambda d: _core_pep(d) * (d["sup_st05"] ** 0.5)),
        ("P3_CPL | Core * log2(1+A)^1.0", lambda d: _core_pep(d) * d["sup_st05"]),
        ("P3_CPL | Core * log2(1+A)^1.5", lambda d: _core_pep(d) * (d["sup_st05"] ** 1.5)),
        ("P3_CPL | Core * sqrt(A) [Vaxrank]", lambda d: _core_pep(d) * np.sqrt(_abund(d))),
        ("P3_CPL | Core * (1+A)^0.30 [Power-law]", lambda d: _core_pep(d) * ((1.0 + _abund(d)) ** 0.30)),
        ("P3_CPL | Core * Hill A/(A+10)", lambda d: _core_pep(d) * (_abund(d) / (_abund(d) + 10.0))),
        ("P3_CPL | Core * Linear (1+A)", lambda d: _core_pep(d) * (1.0 + _abund(d))),
        ("P3_CPL | Core * log2(1+TPM) [No TE]", lambda d: _core_pep(d) * np.log2(1.0 + np.maximum(np.nan_to_num(d["peptide_tpm"], nan=0.0), 0.0))),
    ]
    res = {k: _eval_rule(fn) for k, fn in specs}
    print(f"  Completed Exp 1 ({len(res)} rules). Best Core*log2(1+A): MSB={res['P3_CPL | Core * log2(1+A)^1.0']['nut_astral_auprc']:.4f}, Comp={res['P3_CPL | Core * log2(1+A)^1.0']['discovery_composite']:.4f}", flush=True)
    return res


def run_exp2_compact(nut: dict[str, dict[str, np.ndarray]]) -> dict[str, Any]:
    print("\n=== EXP 2: 7-ANCHOR x 12-ABUNDANCE LADDER (DISCOVERY ONLY) ===", flush=True)
    anchors = [
        ("zero_mhc", "Zero MHC", lambda d: np.ones(len(d["y_a"]), dtype=np.float32)),
        ("nmp42_ba", "NetMHCpan 4.2c BA (No-Flank)", lambda d: d["lw_nb"] * inv_r(d["nmp42_ba_pct"])),
        ("nmp42_el", "NetMHCpan 4.2c EL (No-Flank)", lambda d: d["lw_ne"] * inv_r(d["nmp42_el_pct"])),
        ("nmp42f_el_flank", "NetMHCpan 4.2f EL (3-aa Flanks)", lambda d: d["lw_42f_el"] * inv_r(d["netmhcpan42f_el_pr"])),
        ("mf_ba", "MHCflurry 2.5.45 BA", lambda d: d["lw_mf"] * inv_r(d["mf_flank_aff_pct"])),
        ("mf_noflank", "MHCflurry No-Flank", lambda d: d["lw_mnf"] * inv_r(d["mf_noflank_pres_pct"])),
        ("mf_flank", "MHCflurry 15-aa Flanks", lambda d: d["lw_mf"] * inv_r(d["mf_flank_pres_pct"])),
        ("os_ens", "MHCflurry + MHCPrime (50/50)", lambda d: (0.5 * d["lw_mf"] + 0.5 * d["lw_mp"]) * np.sqrt(inv_r(d["mf_flank_pres_pct"]) * inv_r(d["mhcprime_pct"]))),
    ]
    ab_specs = [
        ("1. Zero RNA (pMHC Only)", lambda d: np.ones(len(d["y_a"]), dtype=np.float32)),
        ("2a. Zero RNA + SimpleTE v3 (human)", lambda d: np.exp(0.5 * np.where(np.isfinite(d["simple_te_human"]), d["simple_te_human"], 0.0)).astype(np.float32)),
        ("2b. Zero RNA + RiboNN TE", lambda d: np.exp(0.5 * np.where(np.isfinite(d["ribonn_te"]), d["ribonn_te"], 0.0)).astype(np.float32)),
        ("3a. Bulk Gene TPM — Linear (1 + TPM)", lambda d: (1.0 + np.maximum(np.nan_to_num(d["bulk_gene_tpm"], nan=0.0), 0.0)).astype(np.float32)),
        ("3b. Bulk Gene TPM — sqrt(TPM)", lambda d: np.sqrt(np.maximum(np.nan_to_num(d["bulk_gene_tpm"], nan=0.0), 0.0)).astype(np.float32)),
        ("3c. Bulk Gene TPM — log2(1 + TPM)", lambda d: np.log2(1.0 + np.maximum(np.nan_to_num(d["bulk_gene_tpm"], nan=0.0), 0.0)).astype(np.float32)),
        ("4. Peptide TPM (Paralog Sum) — log2(1 + TPM)", lambda d: np.log2(1.0 + np.maximum(np.nan_to_num(d["peptide_tpm"], nan=0.0), 0.0)).astype(np.float32)),
        ("5a. Peptide TPM x SimpleTE v3 (human, alpha=0.5)", lambda d: d["sup_st05"]),
        ("5b. Peptide TPM x SimpleTE v3 (human, alpha=1.0)", lambda d: np.log2(1.0 + np.maximum(np.nan_to_num(d["peptide_tpm"], nan=0.0) * np.exp(1.0 * np.where(np.isfinite(d["simple_te_human"]), d["simple_te_human"], 0.0)), 0.0)).astype(np.float32)),
        ("5c. Peptide TPM x SimpleTE v3 (pan-mammal, alpha=0.5)", lambda d: np.log2(1.0 + np.maximum(np.nan_to_num(d["peptide_tpm"], nan=0.0) * np.exp(0.5 * np.where(np.isfinite(d["simple_te_joint"]), d["simple_te_joint"], 0.0)), 0.0)).astype(np.float32)),
        ("6a. Peptide TPM x RiboNN TE (alpha=0.5)", lambda d: np.log2(1.0 + np.maximum(np.nan_to_num(d["peptide_tpm"], nan=0.0) * np.exp(0.5 * np.where(np.isfinite(d["ribonn_te"]), d["ribonn_te"], 0.0)), 0.0)).astype(np.float32)),
        ("6b. Peptide TPM x RiboNN TE (alpha=1.0)", lambda d: np.log2(1.0 + np.maximum(np.nan_to_num(d["peptide_tpm"], nan=0.0) * np.exp(1.0 * np.where(np.isfinite(d["ribonn_te"]), d["ribonn_te"], 0.0)), 0.0)).astype(np.float32)),
    ]
    out: dict[str, Any] = {"abund_labels": [x[0] for x in ab_specs], "anchors": {}}
    for akey, alabel, afn in anchors:
        base_mhc = {c: afn(nut[c]) for c in NUT_CELLS}
        rows = []
        for idx, (ab_name, ab_fn) in enumerate(ab_specs):
            if akey == "zero_mhc" and idx == 0:
                rows.append({"abundance": ab_name, "nut_astral_auprc": None, "nut_astral_auroc": None, "discovery_composite": None, "nut_cta_auprc": None})
                continue
            ev = eval_nut_compact(nut, {c: base_mhc[c] * ab_fn(nut[c]) for c in NUT_CELLS}, need_extra=True)
            ev["abundance"] = ab_name
            rows.append(ev)
        out["anchors"][akey] = {"label": alabel, "rows": rows}
        print(f"  Anchor {alabel:28s} | ZeroRNA={rows[0]['nut_astral_auprc'] or 0:.4f} -> log2(PepTPM*SimpleTE0.5)={rows[7]['nut_astral_auprc']:.4f} (Comp={rows[7]['discovery_composite']:.4f})", flush=True)
    return out


def run_exp3_compact(nut: dict[str, dict[str, np.ndarray]]) -> dict[str, Any]:
    print("\n=== EXP 3: 13 ANTIGEN PROCESSING PREDICTORS ON 4 FIXED BASELINES (DISCOVERY ONLY) ===", flush=True)
    baselines = [
        ("netmhcpan_ba", "NetMHCpan 4.2c BA (No-Flank) + Abundance", lambda d: d["lw_nb"] * inv_r(d["nmp42_ba_pct"]) * d["sup_st05"]),
        ("netmhcpan42f_flank", "NetMHCpan 4.2f EL (3-aa Flanks) + Abundance", lambda d: d["lw_42f_el"] * inv_r(d["netmhcpan42f_el_pr"]) * d["sup_st05"]),
        ("mhcprime", "MHCPrime + Abundance (Flank-Blind)", lambda d: d["lw_mp"] * inv_r(d["mhcprime_pct"]) * d["sup_st05"]),
        ("mhcflurry_flank", "MHCflurry 2.5.45 Flanked + Abundance", lambda d: d["lw_mf"] * inv_r(d["mf_flank_pres_pct"]) * d["sup_st05"]),
        ("mf50_prime50", "MHCflurry (50%) x MHCPrime (50%) + Abundance", lambda d: (0.5 * d["lw_mf"] + 0.5 * d["lw_mp"]) * np.sqrt(inv_r(d["mf_flank_pres_pct"]) * inv_r(d["mhcprime_pct"])) * d["sup_st05"]),
    ]
    proc_specs = [
        ("MHCflurry 2.5.45 Processing (15-aa Flanks)", "mf_flank_proc"),
        ("Pepsickle Human Joint N+C (nterm_cterm)", "pep_human_nterm_cterm"),
        ("Pepsickle Human C-Terminal (cterm)", "pep_human_cterm"),
        ("Pepsickle Human Internal Survival", "pep_human_internal_survival"),
        ("Pepsickle Human Legacy (cterm_max_internal)", "pep_human_cterm_max_internal"),
        ("NetCleave_I (C-Terminal Proteasome)", "netcleave_i"),
        ("DeepTAP Precursor Max (0-4 aa)", "tap_max_k0_4"),
        ("DeepTAP Mature Peptide Only (0 aa)", "tap_k0"),
        ("HumanTAPSMM Precursor Max (0-4 aa)", "tapsmm_max_k0_4"),
        ("ERAMER ERAP1 Trimming (mean 3-4 aa)", "eramer_mean_34"),
        ("MEROPS Cathepsin L C-Term PWM", "ctsl_tot"),
        ("NRDC Internal Dibasic Absence", "nrdc_dibasic"),
        ("Mechanistic (Pepsickle C-Term + DeepTAP)", "mech_pepsickle_deeptap"),
    ]
    betas = (0.05, 0.15, 0.25, 0.50, 0.75, 1.00)
    out: dict[str, Any] = {}
    for bkey, blabel, bfn in baselines:
        base_sc = {c: bfn(nut[c]) for c in NUT_CELLS}
        base_ev = eval_nut_compact(nut, base_sc, need_extra=True)
        rows = [{"name": "None (Baseline + Abundance Only)", "col": None, "selected_beta": 0.0, **base_ev, "delta_comp": 0.0}]
        for pname, pcol in proc_specs:
            pbase = None if pcol == "nrdc_dibasic" else {c: _proc_base_compact(nut[c], pcol) for c in NUT_CELLS}
            best_ev, best_b = None, 0.15
            for b in betas:
                if pcol == "nrdc_dibasic":
                    sc = {c: base_sc[c] * np.where(np.nan_to_num(nut[c]["nrdc_dibasic"], nan=0.0) > 0.5, max(1.0 - 0.5 * b, 0.25), 1.0).astype(np.float32) for c in NUT_CELLS}
                else:
                    assert pbase is not None
                    sc = {c: base_sc[c] * (pbase[c] ** b) for c in NUT_CELLS}
                ev = eval_nut_compact(nut, sc, need_extra=False)
                if best_ev is None or ev["discovery_composite"] > best_ev["discovery_composite"]:
                    best_ev, best_b = ev, b
            best_sc = (
                {c: base_sc[c] * np.where(np.nan_to_num(nut[c]["nrdc_dibasic"], nan=0.0) > 0.5, max(1.0 - 0.5 * best_b, 0.25), 1.0).astype(np.float32) for c in NUT_CELLS}
                if pcol == "nrdc_dibasic"
                else {c: base_sc[c] * (pbase[c] ** best_b) for c in NUT_CELLS}  # type: ignore[index]
            )
            best_ev = eval_nut_compact(nut, best_sc, need_extra=True)
            rows.append({"name": pname, "col": pcol, "selected_beta": best_b, **best_ev, "delta_comp": float(best_ev["discovery_composite"] - base_ev["discovery_composite"])})
        out[bkey] = {"label": blabel, "rows": rows}
        top3 = sorted(rows[1:], key=lambda r: r["discovery_composite"], reverse=True)[:3]
        print(f"  [{bkey}] Base Comp={base_ev['discovery_composite']:.4f} | Top3: " + ", ".join(f"{r['col']}(b={r['selected_beta']}): {r['discovery_composite']:.4f} ({r['delta_comp']:+.4f})" for r in top3), flush=True)
    return out


def run_exp4_compact(nut: dict[str, dict[str, np.ndarray]], exp3_res: dict[str, Any]) -> dict[str, Any]:
    print("\n=== EXP 4: 9-MODEL FACTORIAL, PAIRWISE SYNERGY & GREEDY SELECTION (DISCOVERY ONLY) ===", flush=True)
    mf50_rows = {r["col"]: r for r in exp3_res["mf50_prime50"]["rows"] if r["col"]}
    prime_rows = {r["col"]: r for r in exp3_res["mhcprime"]["rows"] if r["col"]}
    pep_beta = float(mf50_rows["pep_human_nterm_cterm"]["selected_beta"])
    mfproc_prime_beta = float(prime_rows["mf_flank_proc"]["selected_beta"])
    mfproc_ens_beta = float(mf50_rows["mf_flank_proc"]["selected_beta"])

    models = [
        ("nmp42_ba", "NetMHCpan 4.2c BA (No-Flank)", "nmp42_ba_pct", "lw_nb", False),
        ("mf_ba", "MHCflurry 2.5.45 BA", "mf_flank_aff_pct", "lw_mf", True),
        ("caphla_el", "CapHLA EL", "caphla_el_pct", "lw_cap", True),
        ("nmp42_el", "NetMHCpan 4.2c EL (No-Flank)", "nmp42_el_pct", "lw_ne", False),
        ("nmp42c_el_flank", "NetMHCpan 4.2c EL (3-aa Flanks, Alanine-Pad)", "netmhcpan42c_el_pr_termA", "lw_42c_el_tA", False),
        ("nmp42f_el_flank", "NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad)", "netmhcpan42f_el_pr_termA", "lw_42f_el_tA", False),
        ("bigmhc_el", "BigMHC EL", "bigmhc_el_pct", "lw_bm", True),
        ("mf_noflank", "MHCflurry 2.5.45 No-Flank", "mf_noflank_pres_pct", "lw_mnf", True),
        ("mhcprime", "MHCPrime", "mhcprime_pct", "lw_mp", True),
        ("mf_flank", "MHCflurry 2.5.45 Flanked", "mf_flank_pres_pct", "lw_mf", True),
        ("hlapollo", "HLApollo (10-aa Flanks)", "hlapollo_global_pct", "lw_ap", False),
    ]
    ir_map = {c: {k: inv_r(nut[c][pcol]) for k, _, pcol, _, _ in models} for c in NUT_CELLS}
    lw_map = {c: {k: nut[c][lwk] for k, _, _, lwk, _ in models} for c in NUT_CELLS}
    pep_map = {c: (_proc_base_compact(nut[c], "pep_human_nterm_cterm") ** pep_beta) for c in NUT_CELLS}
    proc_map = {c: (_proc_base_compact(nut[c], "mf_flank_proc") ** mfproc_prime_beta) for c in NUT_CELLS}

    fact_rows = []
    for k, label, _, _, is_os in models:
        ev0 = eval_nut_compact(nut, {c: lw_map[c][k] * ir_map[c][k] for c in NUT_CELLS}, need_extra=False)
        ev_r = eval_nut_compact(nut, {c: lw_map[c][k] * ir_map[c][k] * nut[c]["sup_st05"] for c in NUT_CELLS}, need_extra=True)
        ev_p = eval_nut_compact(nut, {c: lw_map[c][k] * ir_map[c][k] * nut[c]["sup_st05"] * pep_map[c] for c in NUT_CELLS}, need_extra=False)
        ev_m = eval_nut_compact(nut, {c: lw_map[c][k] * ir_map[c][k] * nut[c]["sup_st05"] * proc_map[c] for c in NUT_CELLS}, need_extra=False)
        fact_rows.append({"key": k, "label": label, "open_source": is_os, "pmhc_only": ev0, "plus_abund": ev_r, "plus_abund_pep": ev_p, "plus_abund_mfproc": ev_m})

    mkeys = [m[0] for m in models]
    mlabels = [m[1] for m in models]
    n_m = len(mkeys)
    mat_comp = np.zeros((n_m, n_m), dtype=np.float64)
    mat_msb = np.zeros((n_m, n_m), dtype=np.float64)
    for i in range(n_m):
        for j in range(i, n_m):
            ki, kj = mkeys[i], mkeys[j]
            sc = (
                {c: lw_map[c][ki] * ir_map[c][ki] * nut[c]["sup_st05"] for c in NUT_CELLS}
                if i == j
                else {c: (0.5 * lw_map[c][ki] + 0.5 * lw_map[c][kj]) * np.sqrt(ir_map[c][ki] * ir_map[c][kj]) * nut[c]["sup_st05"] for c in NUT_CELLS}
            )
            ev = eval_nut_compact(nut, sc, need_extra=False)
            mat_comp[i, j] = mat_comp[j, i] = ev["discovery_composite"]
            mat_msb[i, j] = mat_msb[j, i] = ev["nut_astral_auprc"]

    def _run_greedy(pool: list[str], n_steps: int) -> list[dict[str, Any]]:
        chosen: list[str] = []
        trace = []
        for step in range(1, n_steps + 1):
            best_k, best_ev = None, None
            for cand in pool:
                trial = chosen + [cand]
                counts = Counter(trial)
                tot = len(trial)
                sc = {}
                for c in NUT_CELLS:
                    lw_c = np.zeros(len(nut[c]["y_a"]), dtype=np.float32)
                    log_ir = np.zeros(len(nut[c]["y_a"]), dtype=np.float32)
                    for kk, cnt in counts.items():
                        w = cnt / tot
                        lw_c += w * lw_map[c][kk]
                        log_ir += w * np.log(np.maximum(ir_map[c][kk], 1e-6))
                    sc[c] = lw_c * np.exp(log_ir) * nut[c]["sup_st05"]
                ev = eval_nut_compact(nut, sc, need_extra=False)
                if best_ev is None or ev["discovery_composite"] > best_ev["discovery_composite"]:
                    best_k, best_ev = cand, ev
            assert best_k is not None and best_ev is not None
            chosen.append(best_k)
            counts = Counter(chosen)
            tot = len(chosen)
            weights_dict = {kk: round(cnt / tot, 4) for kk, cnt in counts.most_common()}
            weights_str = " + ".join(f"{kk}:{round(100*cnt/tot)}%" for kk, cnt in counts.most_common())
            trace.append({"step": step, "added": best_k, "weights": weights_dict, "weights_str": weights_str, **best_ev})
        return trace

    tracks = {
        "open_source": _run_greedy(["mf_flank", "mhcprime", "mf_noflank", "bigmhc_el", "caphla_el", "mf_ba"], 8),
        "all_predictors": _run_greedy(["mf_flank", "mhcprime", "hlapollo", "nmp42f_el_flank", "nmp42c_el_flank", "nmp42_el", "bigmhc_el", "caphla_el", "mf_noflank", "nmp42_ba", "mf_ba"], 8),
        "pan_mammalian": _run_greedy(["mf_flank", "nmp42f_el_flank", "nmp42c_el_flank", "nmp42_el", "mf_noflank", "nmp42_ba", "mf_ba"], 6),
    }
    print(f"  Completed Exp 4. Open-Source peak: {max(tracks['open_source'], key=lambda s: s['discovery_composite'])['weights_str']}", flush=True)
    return {
        "locked_betas": {"pepsickle_nc_beta": pep_beta, "mf_proc_on_mhcprime_beta": mfproc_prime_beta, "mf_proc_on_ens_beta": mfproc_ens_beta},
        "factorial": fact_rows,
        "pairwise": {"keys": mkeys, "labels": mlabels, "composite": mat_comp.tolist(), "nut_astral": mat_msb.tolist()},
        "greedy_tracks": tracks,
    }


def run_exp5_compact(nut: dict[str, dict[str, np.ndarray]], pep_beta: float) -> list[dict[str, Any]]:
    print("\n=== EXP 5: CYSTEINE SAFETY AUDIT (DISCOVERY NUT 4 LINES) ===", flush=True)
    def _core_os(d):
        pep = np.clip(np.nan_to_num(d["pep_human_nterm_cterm"], nan=0.5), 0.05, 1.0)
        return (0.5 * d["lw_mf"] + 0.5 * d["lw_mp"]) * np.sqrt(inv_r(d["mf_flank_pres_pct"]) * inv_r(d["mhcprime_pct"])) * (pep ** pep_beta)

    specs = [
        ("NetMHCpan 4.2c BA (No-Flank, In-Vitro Reference)", lambda d: d["lw_nb"] * inv_r(d["nmp42_ba_pct"]) * d["sup_st05"]),
        ("NetMHCpan 4.2f BA (No-Flank)", lambda d: d["lw_42f_ba_nf"] * inv_r(d["netmhcpan42f_ba_pr_no_flank"]) * d["sup_st05"]),
        ("NetMHCpan 4.2c BA (3-aa Flanks, Alanine-Pad)", lambda d: d["lw_42c_ba_tA"] * inv_r(d["netmhcpan42c_ba_pr_termA"]) * d["sup_st05"]),
        ("NetMHCpan 4.2f BA (3-aa Flanks, Alanine-Pad)", lambda d: d["lw_42f_ba_tA"] * inv_r(d["netmhcpan42f_ba_pr_termA"]) * d["sup_st05"]),
        ("MHCflurry 2.5.45 BA (In-Vitro + MS-Reg)", lambda d: d["lw_mf"] * inv_r(d["mf_flank_aff_pct"]) * d["sup_st05"]),
        ("NetMHCpan 4.2c EL (No-Flank)", lambda d: d["lw_ne"] * inv_r(d["nmp42_el_pct"]) * d["sup_st05"]),
        ("NetMHCpan 4.2c EL (3-aa Flanks, Alanine-Pad)", lambda d: d["lw_42c_el_tA"] * inv_r(d["netmhcpan42c_el_pr_termA"]) * d["sup_st05"]),
        ("NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad)", lambda d: d["lw_42f_el_tA"] * inv_r(d["netmhcpan42f_el_pr_termA"]) * d["sup_st05"]),
        ("BigMHC EL", lambda d: d["lw_bm"] * inv_r(d["bigmhc_el_pct"]) * d["sup_st05"]),
        ("HLApollo (10-aa Flanks)", lambda d: d["lw_ap"] * inv_r(d["hlapollo_global_pct"]) * d["sup_st05"]),
        ("MHCPrime", lambda d: d["lw_mp"] * inv_r(d["mhcprime_pct"]) * d["sup_st05"]),
        ("MHCflurry 2.5.45 Flanked", lambda d: d["lw_mf"] * inv_r(d["mf_flank_pres_pct"]) * d["sup_st05"]),
        ("Open-Source Default (50/50 + Pepsickle, No Global BA)", lambda d: _core_os(d) * d["sup_st05"]),
        ("Ablation: +10% Global MHCflurry BA Soft-OR", lambda d: (0.90 * _core_os(d) + 0.10 * d["lw_mf"] * inv_r(d["mf_flank_aff_pct"])) * d["sup_st05"]),
        ("Ablation: +10% Global NetMHCpan BA Soft-OR", lambda d: (0.90 * _core_os(d) + 0.10 * d["lw_nb"] * inv_r(d["nmp42_ba_pct"])) * d["sup_st05"]),
        ("Explicit Cysteine Rescue (50/50 NetMHCpan BA on Cys)", lambda d: np.where(d["has_cys"], 0.50 * _core_os(d) + 0.50 * d["lw_nb"] * inv_r(d["nmp42_ba_pct"]), _core_os(d)) * d["sup_st05"]),
        ("Explicit Cysteine Rescue (max NetMHCpan BA on Cys)", lambda d: np.where(d["has_cys"], np.maximum(_core_os(d), d["lw_nb"] * inv_r(d["nmp42_ba_pct"])), _core_os(d)) * d["sup_st05"]),
    ]
    rows = []
    for name, fn in specs:
        sc_c = {c: fn(nut[c]) for c in NUT_CELLS}
        ev = eval_nut_compact(nut, sc_c, need_extra=True)
        c1s, c5s = [], []
        for c in NUT_CELLS:
            nc = nut[c]["noncta"]
            c1, c5 = cys_selection_ratios(nut[c]["has_cys"][nc], nut[c]["strong_ba"][nc], sc_c[c][nc])
            c1s.append(c1)
            c5s.append(c5)
        rows.append({"name": name, **ev, "nut_cys_top1pct": float(np.mean(c1s)), "nut_cys_top5pct": float(np.mean(c5s))})
        print(f"  {name:54s} | MSB={ev['nut_astral_auprc']:.4f} | Comp={ev['discovery_composite']:.4f} | Cys@1%={np.mean(c1s):.2f}x | Cys@5%={np.mean(c5s):.2f}x", flush=True)
    return rows


# ---------------------------------------------------------------------------
# Experiment 6 (Streaming Section 9 Blind Validation Vault: 1 cell at a time!)
# ---------------------------------------------------------------------------

def score_vault_rules_df(
    df: pd.DataFrame,
    *,
    tpm_col: str,
    te_h_col: str,
    te_j_col: str,
    pep_beta: float,
    mfproc_prime_beta: float,
    mfproc_ens_beta: float,
    greedy_os_weights: dict[str, float],
) -> list[tuple[str, np.ndarray]]:
    tpm = df[tpm_col].fillna(0.0).to_numpy(np.float32)
    te_h = df[te_h_col].to_numpy(np.float32) if te_h_col in df.columns else np.full(len(df), np.nan, dtype=np.float32)
    te_j = df[te_j_col].to_numpy(np.float32) if te_j_col in df.columns else te_h
    sup_h = np.log2(1.0 + np.maximum(tpm * np.where(np.isfinite(te_h), np.exp(0.5 * te_h), 1.0), 0.0)).astype(np.float32)
    sup_j = np.log2(1.0 + np.maximum(tpm * np.where(np.isfinite(te_j), np.exp(0.5 * te_j), 1.0), 0.0)).astype(np.float32)
    sq_tpm = np.sqrt(np.maximum(tpm, 0.0)).astype(np.float32)
    lg_tpm = np.log2(1.0 + np.maximum(tpm, 0.0)).astype(np.float32)

    nmp_ba_nm = df["nmp42_ba_nm"].to_numpy(np.float32)
    mf_ba_nm = df["mf_flank_aff_nm"].to_numpy(np.float32)
    lw_nb = locus_w_arr(df["nmp42_ba_best_allele"])
    lw_ne = locus_w_arr(df["nmp42_el_best_allele"])
    lw_42c_el = locus_w_arr(df["netmhcpan42c_el_best_allele"])
    lw_42f_el = locus_w_arr(df["netmhcpan42f_el_best_allele"])
    lw_42f_el_tA = locus_w_arr(df["netmhcpan42f_el_termA_best_allele"])
    lw_42f_el_nf = locus_w_arr(df["netmhcpan42f_el_no_flank_best_allele"])
    lw_42f_ba = locus_w_arr(df["netmhcpan42f_ba_termA_best_allele"])
    lw_mf = locus_w_arr(df["mf_flank_best_allele"])
    lw_mp = locus_w_arr(df["mhcprime_best_allele"])
    lw_bm = locus_w_arr(df["bigmhc_el_best_allele"])
    lw_ap = locus_w_arr(df["hlapollo_global_best_allele"])

    ir_nb = inv_r(df["nmp42_ba_pct"].to_numpy())
    ir_mb = inv_r(df["mf_flank_aff_pct"].to_numpy())
    ir_ne = inv_r(df["nmp42_el_pct"].to_numpy())
    ir_42c_el = inv_r(df["netmhcpan42c_el_pr"].to_numpy())
    ir_42f_el = inv_r(df["netmhcpan42f_el_pr"].to_numpy())
    ir_42f_el_tA = inv_r(df["netmhcpan42f_el_pr_termA"].to_numpy())
    ir_42f_el_nf = inv_r(df["netmhcpan42f_el_pr_no_flank"].to_numpy())
    ir_42f_ba = inv_r(df["netmhcpan42f_ba_pr_termA"].to_numpy())
    ir_mf = inv_r(df["mf_flank_pres_pct"].to_numpy())
    ir_mp = inv_r(df["mhcprime_pct"].to_numpy())
    ir_bm = inv_r(df["bigmhc_el_pct"].to_numpy())
    ir_ap = inv_r(df["hlapollo_global_pct"].to_numpy())

    mf_p = np.nan_to_num(df["mf_flank_pres"].to_numpy(np.float32), nan=0.0)
    mf_proc = np.clip(np.nan_to_num(df["mf_flank_proc"].to_numpy(np.float32), nan=0.5), 0.01, 1.0)
    pep_nc = np.clip(np.nan_to_num(df["pep_human_nterm_cterm"].to_numpy(np.float32), nan=0.5), 0.05, 1.0)
    pep_mult = (pep_nc ** pep_beta).astype(np.float32)
    has_cys = df["peptide"].astype(str).str.contains("C", regex=False).to_numpy()

    med_ic50 = 0.5 * (np.nan_to_num(nmp_ba_nm, nan=50000.0) + np.nan_to_num(mf_ba_nm, nan=50000.0))
    pvac_pass = (med_ic50 <= 500.0) & (tpm >= 1.0)
    r_ic50 = (rankdata(med_ic50, method="average") / len(med_ic50)).astype(np.float32)
    r_tpm = (rankdata(-tpm, method="average") / len(tpm)).astype(np.float32)
    pvac_sr = np.where(pvac_pass, 2.5 - (r_ic50 + r_tpm), 0.25 * (2.0 - (r_ic50 + r_tpm))).astype(np.float32)
    mupexi = (1.0 / (1.0 + np.exp(np.clip(5.0 * (np.nan_to_num(df["nmp42_el_pct"].to_numpy(np.float32), nan=100.0) - 2.0), -50.0, 50.0)))) * np.tanh(np.maximum(tpm, 0.0))

    lw_5050 = 0.50 * lw_mf + 0.50 * lw_mp
    gm_5050 = np.sqrt(ir_mf * ir_mp)
    core_os_pep = (lw_5050 * gm_5050 * pep_mult).astype(np.float32)
    core_os_mfproc = (lw_5050 * gm_5050 * (mf_proc ** mfproc_ens_beta)).astype(np.float32)

    w_mf_g = greedy_os_weights.get("mf_flank", 0.5)
    w_mp_g = greedy_os_weights.get("mhcprime", 0.5)
    w_bm_g = greedy_os_weights.get("bigmhc_el", 0.0)
    ws = max(w_mf_g + w_mp_g + w_bm_g, 1e-9)
    w_mf_g, w_mp_g, w_bm_g = w_mf_g / ws, w_mp_g / ws, w_bm_g / ws
    if w_bm_g > 0:
        core_greedy = ((w_mf_g * lw_mf + w_mp_g * lw_mp + w_bm_g * lw_bm) * (np.maximum(ir_mf, 1e-6) ** w_mf_g) * (np.maximum(ir_mp, 1e-6) ** w_mp_g) * (np.maximum(ir_bm, 1e-6) ** w_bm_g) * pep_mult).astype(np.float32)
        greedy_lbl = f"Discovery Greedy Open-Source ({round(100*w_mf_g)}/{round(100*w_mp_g)}/{round(100*w_bm_g)} +BigMHC) x Pepsickle"
    else:
        core_greedy = ((w_mf_g * lw_mf + w_mp_g * lw_mp) * (np.maximum(ir_mf, 1e-6) ** w_mf_g) * (np.maximum(ir_mp, 1e-6) ** w_mp_g) * pep_mult).astype(np.float32)
        greedy_lbl = f"Discovery Greedy Open-Source ({round(100*w_mf_g)}/{round(100*w_mp_g)}) x Pepsickle"

    ba_nmp = lw_nb * ir_nb
    ba_mf = lw_mf * ir_mb
    core_33 = (((lw_mf + lw_mp + lw_ap) / 3.0) * ((ir_mf * ir_mp * ir_ap) ** (1.0 / 3.0)) * pep_mult).astype(np.float32)
    core_33_nmp42f = (((lw_mf + lw_mp + lw_42f_el_tA) / 3.0) * ((ir_mf * ir_mp * ir_42f_el_tA) ** (1.0 / 3.0)) * pep_mult).astype(np.float32)
    core_pan_42c = ((0.50 * lw_mf + 0.50 * lw_ne) * np.sqrt(ir_mf * ir_ne) * pep_mult).astype(np.float32)
    core_pan_42f = ((0.50 * lw_mf + 0.50 * lw_42f_el_tA) * np.sqrt(ir_mf * ir_42f_el_tA) * pep_mult).astype(np.float32)

    return [
        ("OpenVax v1 (Vaxrank: NetMHCpan BA logistic x sqrt TPM)", logistic_norm_ic50(nmp_ba_nm) * sq_tpm),
        ("OpenVax v1 + MHCflurry Pres (Naive Raw Prob x sqrt TPM)", mf_p * sq_tpm),
        ("LENS Priority Score (NetMHCpan BA linear x log2 TPM)", np.maximum(0.0, (1000.0 - np.nan_to_num(nmp_ba_nm, nan=50000.0)) / 1000.0) * (lg_tpm / max(float(np.nanmax(lg_tpm)), 1e-9))),
        ("pVACtools / pVACseq (Pass <=500nM, TPM>=1; Sum-of-Ranks)", pvac_sr),
        ("MuPeXI Priority Score (NetMHCpan EL logistic x tanh TPM)", mupexi.astype(np.float32)),
        ("NetMHCpan 4.2 BA Uncompressed (inv_rank x HLA-C 0.50 x log2 A)", ba_nmp * sup_h),
        ("NetMHCpan 4.2f BA (3-aa Flanks, Alanine-Pad)", lw_42f_ba * ir_42f_ba * sup_h),
        ("NetMHCpan 4.2 EL Uncompressed (inv_rank x HLA-C 0.50 x log2 A)", lw_ne * ir_ne * sup_h),
        ("NetMHCpan 4.2f EL (No-Flank, 1/%Rank x HLA-C 0.50 x log2 A)", lw_42f_el_nf * ir_42f_el_nf * sup_h),
        ("NetMHCpan 4.2c EL (3-aa Flanks, X-Pad)", lw_42c_el * ir_42c_el * sup_h),
        ("NetMHCpan 4.2f EL (3-aa Flanks, X-Pad)", lw_42f_el * ir_42f_el * sup_h),
        ("NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad)", lw_42f_el_tA * ir_42f_el_tA * sup_h),
        ("MHCflurry 2.5.45 Flanked Uncompressed (inv_rank x HLA-C 0.50 x log2 A)", lw_mf * ir_mf * sup_h),
        ("MHCPrime Uncompressed (Flank-Blind Solo)", lw_mp * ir_mp * sup_h),
        ("MHCPrime x MHCflurry 15-aa Processing (Flank-Blind Rescue)", lw_mp * ir_mp * (mf_proc ** mfproc_prime_beta) * sup_h),
        ("MHCflurry (50%) x MHCPrime (50%) x Pepsickle (Open-Source Default)", core_os_pep * sup_h),
        ("MHCflurry (50%) x MHCPrime (50%) x MHCflurry Proc (Discovery Proc Alt)", core_os_mfproc * sup_h),
        (greedy_lbl, core_greedy * sup_h),
        ("Ablation: Open-Source Default + 10% Global MHCflurry BA Soft-OR", (0.90 * core_os_pep + 0.10 * ba_mf) * sup_h),
        ("Open-Source Default + Explicit Cysteine Rescue (50/50 NetMHCpan BA)", np.where(has_cys, 0.50 * core_os_pep + 0.50 * ba_nmp, core_os_pep) * sup_h),
        ("Open-Source Default + Explicit Cysteine Rescue (max NetMHCpan BA)", np.where(has_cys, np.maximum(core_os_pep, ba_nmp), core_os_pep) * sup_h),
        ("Three-Model Flanked (MHCflurry x MHCPrime x NetMHCpan 4.2f Alanine-Flanked x Pepsickle)", core_33_nmp42f * sup_h),
        ("Three-Model Equal (MHCflurry x MHCPrime x HLApollo x Pepsickle)", core_33 * sup_h),
        ("Pan-Mammalian (MHCflurry x NetMHCpan 4.2c No-Flank x Pepsickle, SimpleTE Joint)", core_pan_42c * sup_j),
        ("Pan-Mammalian (MHCflurry x NetMHCpan 4.2f Alanine-Flanked x Pepsickle, SimpleTE Joint)", core_pan_42f * sup_j),
    ]


def run_exp6_streaming(loh_map: dict[str, set[str]], exp4_res: dict[str, Any], som_raw: dict[str, pd.DataFrame], som_loh: dict[str, pd.DataFrame]) -> dict[str, Any]:
    print("\n=== EXP 6 (STREAMING SECTION 9): FINAL HELD-OUT BLIND VALIDATION VAULT ===", flush=True)
    lb = exp4_res["locked_betas"]
    best_os_step = max(exp4_res["greedy_tracks"]["open_source"], key=lambda s: s["discovery_composite"])
    step_w = best_os_step["weights"]
    kw = dict(pep_beta=lb["pepsickle_nc_beta"], mfproc_prime_beta=lb["mf_proc_on_mhcprime_beta"], mfproc_ens_beta=lb["mf_proc_on_ens_beta"], greedy_os_weights=step_w)

    # Stream NUT 4 cells one at a time for matching Discovery columns
    nut_acc: dict[str, dict[str, list[float]]] = {}
    nut_prm: dict[str, tuple[list[float], list[float]]] = {}
    for cell in NUT_CELLS:
        df = read_cell_df(cell)
        apply_loh_mask_inplace(df, loh_map[cell])
        nc = (df["is_cta"] == 0).to_numpy()
        ct = (df["is_cta"] == 1).to_numpy()
        y_a = df["is_ms_bioworks_astral"].to_numpy(np.int8)
        y_b = df["is_ms_biognosys"].to_numpy(np.int8)[nc] if cell in NUT_BGS_CELLS else None
        prm_m = df["prm_copy_number_per_cell"].notna().to_numpy()
        prm_y = df.loc[prm_m, "prm_copy_number_per_cell"].to_numpy(float).tolist()
        for rname, sc in score_vault_rules_df(df, tpm_col="peptide_tpm", te_h_col="simple_te_human", te_j_col="simple_te_joint", **kw):
            d = nut_acc.setdefault(rname, {"na": [], "na25": [], "na_auc": [], "na_p500": [], "nb": [], "nb25": [], "nc": []})
            ap_a, ap25_a, auc_a, p500_a, _, ap_b, ap25_b = fast_metrics_one_sort(y_a[nc], sc[nc], y_b=y_b, need_extra=True)
            cta_ap, _, _, _, _, _, _ = fast_metrics_one_sort(y_a[ct], sc[ct], need_extra=False)
            d["na"].append(ap_a); d["na25"].append(ap25_a); d["na_auc"].append(auc_a); d["na_p500"].append(p500_a); d["nc"].append(cta_ap)
            if cell in NUT_BGS_CELLS:
                d["nb"].append(ap_b); d["nb25"].append(ap25_b)
            ps, py = nut_prm.setdefault(rname, ([], []))
            ps.extend(sc[prm_m].tolist()); py.extend(prm_y)
        del df
        gc.collect()

    # Stream COLO829 & HCC1395 one at a time (both Germline and LOH-Masked!)
    val_loh_acc: dict[str, dict[str, dict[str, float]]] = {}
    val_germ_acc: dict[str, dict[str, dict[str, float]]] = {}
    for cell in VAL_CELLS:
        df = read_cell_df(cell)
        nc = (df["is_cta"] == 0).to_numpy()
        ct = (df["is_cta"] == 1).to_numpy()
        y = df["is_ms_biognosys"].to_numpy(np.int8)
        has_cys = df["peptide"].astype(str).str.contains("C", regex=False).to_numpy()[nc]
        # 1) Germline (before masking)
        strong_ba_g = (df["nmp42_ba_pct"].to_numpy(np.float32) <= 0.50)[nc]
        for rname, sc in score_vault_rules_df(df, tpm_col="peptide_tpm", te_h_col="simple_te_human", te_j_col="simple_te_joint", **kw):
            ap, ap25, auc, p500, p500_25, _, _ = fast_metrics_one_sort(y[nc], sc[nc], need_extra=True)
            cta_ap, _, _, _, _, _, _ = fast_metrics_one_sort(y[ct], sc[ct], need_extra=False)
            c1, c5 = cys_selection_ratios(has_cys, strong_ba_g, sc[nc])
            val_germ_acc.setdefault(rname, {})[cell] = {"ap": ap, "ap25": ap25, "auc": auc, "p500": p500, "p500_25": p500_25, "cta": cta_ap, "c1": c1, "c5": c5}
        # 2) LOH-Aware (in-place mask!)
        apply_loh_mask_inplace(df, loh_map[cell])
        strong_ba_l = (df["nmp42_ba_pct"].to_numpy(np.float32) <= 0.50)[nc]
        for rname, sc in score_vault_rules_df(df, tpm_col="peptide_tpm", te_h_col="simple_te_human", te_j_col="simple_te_joint", **kw):
            ap, ap25, auc, p500, p500_25, _, _ = fast_metrics_one_sort(y[nc], sc[nc], need_extra=True)
            cta_ap, _, _, _, _, _, _ = fast_metrics_one_sort(y[ct], sc[ct], need_extra=False)
            c1, c5 = cys_selection_ratios(has_cys, strong_ba_l, sc[nc])
            val_loh_acc.setdefault(rname, {})[cell] = {"ap": ap, "ap25": ap25, "auc": auc, "p500": p500, "p500_25": p500_25, "cta": cta_ap, "c1": c1, "c5": c5}
        del df
        gc.collect()

    # Somatic mutation evaluation (exact COLO829 active-3-allele vs germline!)
    def _eval_som(som_dict: dict[str, pd.DataFrame]) -> dict[str, tuple[float, int, int, int]]:
        aggs = {c: MutationAggregator(som_dict[c]) for c in VAL_CELLS}
        pcs = {c: np.add.reduceat(som_dict[c]["is_ms_hit"].to_numpy(int)[aggs[c].order], aggs[c].starts) for c in VAL_CELLS}
        by_rule: dict[str, list[tuple[float, int, int, int]]] = {}
        for c in VAL_CELLS:
            agg = aggs[c]
            pc = pcs[c]
            for rname, sc in score_vault_rules_df(som_dict[c], tpm_col="alt_tpm", te_h_col="wt_gene_simple_te_human", te_j_col="wt_gene_simple_te_joint", **kw):
                sc_c = np.nan_to_num(sc, nan=0.0)
                gs = np.maximum.reduceat(sc_c[agg.order], agg.starts) if any(t in rname for t in ("pVAC", "MuPeXI", "LENS")) else np.add.reduceat(sc_c[agg.order], agg.starts)
                ap_m, _, _, _, _, _, _ = fast_metrics_one_sort(agg.y_mut.astype(np.int8), gs, need_extra=False)
                o = np.argsort(-gs, kind="mergesort")
                by_rule.setdefault(rname, []).append((ap_m, int(pc[o[:5]].sum()), int(pc[o[:10]].sum()), int(pc[o[:20]].sum())))
        return {rn: (float(np.mean([x[0] for x in vs])), sum(x[1] for x in vs), sum(x[2] for x in vs), sum(x[3] for x in vs)) for rn, vs in by_rule.items()}

    som_loh_res = _eval_som(som_loh)
    som_germ_res = _eval_som(som_raw)

    def _pack_val(v_acc: dict[str, dict[str, float]], s_tup: tuple[float, int, int, int]) -> dict[str, Any]:
        c, h = v_acc["COLO829"], v_acc["HCC1395"]
        return {
            "full_2line_auprc": float(0.5 * (c["ap"] + h["ap"])),
            "full_colo829_auprc": c["ap"], "full_hcc1395_auprc": h["ap"],
            "full_2line_auprc_025": float(0.5 * (c["ap25"] + h["ap25"])),
            "full_colo829_auprc_025": c["ap25"], "full_hcc1395_auprc_025": h["ap25"],
            "full_2line_auroc": float(0.5 * (c["auc"] + h["auc"])),
            "full_p500": float(0.5 * (c["p500"] + h["p500"])),
            "full_colo829_p500": c["p500"], "full_hcc1395_p500": h["p500"],
            "full_p500_025": float(0.5 * (c["p500_25"] + h["p500_25"])),
            "cta_auprc": float(0.5 * (c["cta"] + h["cta"])),
            "cta_colo829_auprc": c["cta"], "cta_hcc1395_auprc": h["cta"],
            "somatic_auprc": s_tup[0], "somatic_t5": s_tup[1], "somatic_t10": s_tup[2], "somatic_t20": s_tup[3],
            "cys_top1pct": float(0.5 * (c["c1"] + h["c1"])), "cys_top5pct": float(0.5 * (c["c5"] + h["c5"])),
        }

    vault_loh_rows, vault_germ_rows = [], []
    for rname in nut_acc:
        d = nut_acc[rname]
        na, nb, nc_v = float(np.mean(d["na"])), float(np.mean(d["nb"])), float(np.mean(d["nc"]))
        ps, py = nut_prm[rname]
        rho = float(spearmanr(ps, py).statistic) if len(ps) >= 5 else 0.0
        if not np.isfinite(rho):
            rho = 0.0
        d_ev = {
            "nut_astral_auprc": na, "nut_astral_auprc_025": float(np.mean(d["na25"])),
            "nut_astral_auroc": float(np.mean(d["na_auc"])), "nut_astral_p500": float(np.mean(d["na_p500"])),
            "nut_bgs_auprc": nb, "nut_bgs_auprc_025": float(np.mean(d["nb25"])),
            "nut_cta_auprc": nc_v, "discovery_composite": float((na + nb + nc_v) / 3.0), "prm_rho": rho,
        }
        v_ev = _pack_val(val_loh_acc[rname], som_loh_res[rname])
        g_ev = _pack_val(val_germ_acc[rname], som_germ_res[rname])
        vault_loh_rows.append({"name": rname, **d_ev, **v_ev})
        vault_germ_rows.append({"name": rname, **g_ev})
        print(
            f"  {rname[:56]:56s} | NUT={na:.3f}/{d_ev['discovery_composite']:.3f} | VAL={v_ev['full_2line_auprc']:.3f} (@0.25%={v_ev['full_2line_auprc_025']:.3f}) P@500={v_ev['full_p500']:4.1f}% | CTA={v_ev['cta_auprc']:.3f} | SOM={v_ev['somatic_auprc']:.3f} ({v_ev['somatic_t5']}/{v_ev['somatic_t10']}/{v_ev['somatic_t20']}) | Cys5={v_ev['cys_top5pct']:.2f}x",
            flush=True,
        )
    return {"loh_aware_vault": vault_loh_rows, "germline_all_alleles_vault": vault_germ_rows, "discovery_greedy_step5_weights": step_w}


# ---------------------------------------------------------------------------
# Experiment 7 (Streaming Section 10 Mechanistic Dogma: 1 cell at a time!)
# ---------------------------------------------------------------------------

def run_exp7_streaming(loh_map: dict[str, set[str]], pep_beta: float, som_loh: dict[str, pd.DataFrame]) -> dict[str, Any]:
    print("\n=== EXP 7 (STREAMING SECTION 10): APPLES-TO-APPLES MECHANISTIC DOGMA ===", flush=True)
    bj_map = load_bj_map()
    # Read ONLY needed columns from dogma_processing_features.parquet (~150 MB instead of 800 MB!)
    dogma_cols = [
        "peptide", "p20s_C_cterm", "p20s_I_cterm", "p20s_C_int_surv_min", "p20s_I_int_surv_min",
        "p20s_C_nterm_k0", "p20s_I_nterm_k0",
        "tapsmm_a02_k0", "tapsmm_a02_k1", "tapsmm_a02_k2", "tapsmm_a02_k3", "tapsmm_a02_k4", "eramer_k0",
    ]
    dp = pd.read_parquet(DOGMA_DIR / "dogma_processing_features.parquet", columns=dogma_cols).drop_duplicates("peptide").set_index("peptide")
    feat_cols = [c for c in dogma_cols if c != "peptide"]

    # Pass 1: Fit Discovery length prior on NUT MS Bioworks (streaming 4 small reads)
    len_rates: dict[int, list[float]] = {L: [] for L in (8, 9, 10, 11, 12)}
    for c in NUT_CELLS:
        df = read_cell_df(c)
        apply_loh_mask_inplace(df, loh_map[c])
        nc = (df["is_cta"] == 0) & (df["nmp42_ba_pct"] <= 0.50)
        for L in (8, 9, 10, 11, 12):
            m = nc & (df["length"] == L)
            if int(m.sum()) >= 50:
                len_rates[L].append(float(df.loc[m, "is_ms_bioworks_astral"].mean()))
        del df
    len_prior = {L: float(np.mean(v)) if v else 0.001 for L, v in len_rates.items()}
    l9 = max(len_prior.get(9, 1.0), 1e-9)
    len_prior = {L: v / l9 for L, v in len_prior.items()}
    print("  Discovery length prior:", {k: round(v, 3) for k, v in len_prior.items()}, flush=True)

    def _compute_Z(df_nc: pd.DataFrame) -> tuple[dict[str, float], dict[str, float]]:
        nmp_nm = np.maximum(df_nc["nmp42_ba_nm"].to_numpy(np.float32), 0.1)
        mf_nm = np.maximum(df_nc["mf_flank_aff_nm"].to_numpy(np.float32), 0.1)
        cap_nm = np.maximum(df_nc["caphla_ba_nm"].to_numpy(np.float32), 0.1)
        kd3 = np.where(np.isfinite(mf_nm) & np.isfinite(cap_nm), (nmp_nm * mf_nm * cap_nm) ** (1.0 / 3.0), nmp_nm)
        ka = 1.0 / (kd3 + 25.0)
        sup = np.log2(1.0 + np.maximum(df_nc["peptide_tpm"].fillna(0.0).to_numpy(np.float32) * np.exp(np.nan_to_num(df_nc["ribonn_te"].to_numpy(np.float32), nan=0.0)), 0.0))
        al = df_nc["nmp42_ba_best_allele"].fillna("").astype(str).to_numpy()
        zm, zt = {}, {}
        for a in np.unique(al):
            if not a:
                continue
            m = (al == a)
            tot = float(np.nansum(sup[m] * ka[m])) + 1e-6
            zt[a] = tot
            zm[a] = tot / max(int(m.sum()), 1)
        med = float(np.median(list(zt.values()))) if zt else 1.0
        return zm, {a: v / med for a, v in zt.items()}

    def _score_mech(df: pd.DataFrame, z_mean_map: dict[str, float], z_tot_map: dict[str, float], *, is_somatic: bool = False) -> list[tuple[str, np.ndarray]]:
        n = len(df)
        if is_somatic:
            tpm = df["alt_tpm"].fillna(0.0).to_numpy(np.float32)
            te_rb = df["wt_gene_ribonn_te"].to_numpy(np.float32)
            te_st = df["wt_gene_simple_te_human"].to_numpy(np.float32)
        else:
            tpm = df["peptide_tpm"].fillna(0.0).to_numpy(np.float32)
            te_rb = df["ribonn_te"].to_numpy(np.float32)
            te_st = df["simple_te_human"].to_numpy(np.float32)

        nas_rb = np.maximum(tpm * np.where(np.isfinite(te_rb), np.exp(1.0 * te_rb), 1.0), 0.0)
        nas_st = np.maximum(tpm * np.where(np.isfinite(te_st), np.exp(0.5 * te_st), 1.0), 0.0)
        bj_z = df["bj_z"].to_numpy(np.float32)
        bj_mult = np.where(np.isfinite(bj_z), np.exp(0.25 * np.clip(bj_z, -3.0, 3.0)), 1.0)

        sup_st = np.log2(1.0 + nas_st).astype(np.float32)
        sup_rb = np.log2(1.0 + nas_rb).astype(np.float32)
        sup_rb_bj = np.log2(1.0 + nas_rb * bj_mult).astype(np.float32)

        al_ba_arr = df["nmp42_ba_best_allele"].fillna("").astype(str).to_numpy()
        lw_ba = 0.5 * locus_w_arr(df["nmp42_ba_best_allele"]) + 0.5 * locus_w_arr(df["mf_flank_best_allele"])
        is_c_ba = np.array([a.startswith("HLA-C") or a.startswith("C*") for a in al_ba_arr], dtype=bool)

        nmp_nm = np.maximum(df["nmp42_ba_nm"].to_numpy(np.float32), 0.1)
        mf_nm = np.maximum(df["mf_flank_aff_nm"].to_numpy(np.float32), 0.1)
        cap_nm = np.maximum(df["caphla_ba_nm"].to_numpy(np.float32), 0.1)
        kd3 = np.where(np.isfinite(mf_nm) & np.isfinite(cap_nm), (nmp_nm * mf_nm * cap_nm) ** (1.0 / 3.0), nmp_nm)
        ka3 = 1.0 / (kd3 + 25.0)
        med_zm = float(np.median(list(z_mean_map.values()))) if z_mean_map else 1e-4
        zm_v = np.array([z_mean_map.get(a, med_zm) for a in al_ba_arr], dtype=np.float32)
        zt_v = np.array([z_tot_map.get(a, 1.0) for a in al_ba_arr], dtype=np.float32)
        active = (al_ba_arr != "")
        part_zm = np.where(active, ka3 / zm_v, 0.0).astype(np.float32)
        part_zt = np.where(active, ka3 / (zm_v * zt_v), 0.0).astype(np.float32)

        hl_same = df["netmhcstabpan_on_ba_allele_hl"].to_numpy(np.float32) if "netmhcstabpan_on_ba_allele_hl" in df.columns else np.full(n, np.nan, dtype=np.float32)
        fin_hl = np.isfinite(hl_same) & (hl_same > 0.02)
        med_hl = float(np.median(hl_same[fin_hl])) if fin_hl.any() else 0.5
        hl_s = np.where(fin_hl, hl_same, med_hl)
        raw_sat = hl_s / (hl_s + 1.0)
        stab_all = ((raw_sat / max(float(np.median(raw_sat)), 1e-9)) ** 0.50).astype(np.float32)
        stab_ab_ba = np.where(is_c_ba, 1.0, stab_all).astype(np.float32)

        len_w = np.array([len_prior.get(int(L), 0.15) for L in df["length"].to_numpy(np.int32)], dtype=np.float32)

        # Attach needed dogma processing columns via fast index mapping
        peps = df["peptide"]
        p_d = {fc: peps.map(dp[fc]).to_numpy(np.float32) for fc in feat_cols}
        _, al_codes = np.unique(al_ba_arr, return_inverse=True)
        n_al = int(al_codes.max()) + 1 if len(al_codes) else 1
        z_tap = zscore_within_allele(np.nanmax(np.column_stack([p_d[f"tapsmm_a02_k{k}"] for k in range(5)]), axis=1), al_codes, n_al)
        z_er0 = zscore_within_allele(p_d["eramer_k0"], al_codes, n_al)
        nrdc_pen = np.where(df["nrdc_dibasic"].fillna(0).to_numpy(np.float32) > 0.5, 0.70, 1.0).astype(np.float32)

        p20_ct = 0.5 * np.clip(np.nan_to_num(p_d["p20s_C_cterm"], nan=0.5), 0.03, 1.0) + 0.5 * np.clip(np.nan_to_num(p_d["p20s_I_cterm"], nan=0.5), 0.03, 1.0)
        p20_surv = 0.5 * np.clip(np.nan_to_num(p_d["p20s_C_int_surv_min"], nan=0.4), 0.03, 1.0) + 0.5 * np.clip(np.nan_to_num(p_d["p20s_I_int_surv_min"], nan=0.4), 0.03, 1.0)
        p20_n0 = 0.5 * np.clip(np.nan_to_num(p_d["p20s_C_nterm_k0"], nan=0.5), 0.03, 1.0) + 0.5 * np.clip(np.nan_to_num(p_d["p20s_I_nterm_k0"], nan=0.5), 0.03, 1.0)
        proc_ch0 = (p20_ct * (p20_n0 ** 0.35) * (p20_surv ** 0.35) * np.exp(0.12 * z_tap - 0.15 * z_er0) * nrdc_pen).astype(np.float32)

        pep_ct = np.clip(np.nan_to_num(df["pep_human_cterm"].to_numpy(np.float32), nan=0.75), 0.03, 1.0)
        pep_nc = np.clip(np.nan_to_num(df["pep_human_nterm_cterm"].to_numpy(np.float32), nan=0.40), 0.03, 1.0)
        pep_surv = np.clip(np.nan_to_num(df["pep_human_internal_survival"].to_numpy(np.float32), nan=0.22), 0.03, 1.0)
        netclv = np.clip(np.nan_to_num(df["netcleave_i"].to_numpy(np.float32), nan=0.63), 0.03, 1.0)
        proc_ch1 = ((pep_ct ** 1.2) * (netclv ** 0.3) * (pep_surv ** 0.3) * np.exp(0.12 * z_tap - 0.15 * z_er0) * nrdc_pen).astype(np.float32)
        mf_proc = np.clip(np.nan_to_num(df["mf_flank_proc"].to_numpy(np.float32), nan=0.35), 0.02, 1.0)

        ir_ne, ir_mp, ir_mf, ir_ap = inv_r(df["nmp42_el_pct"].to_numpy()), inv_r(df["mhcprime_pct"].to_numpy()), inv_r(df["mf_flank_pres_pct"].to_numpy()), inv_r(df["hlapollo_global_pct"].to_numpy())
        lw_ne, lw_mp, lw_mf, lw_ap = locus_w_arr(df["nmp42_el_best_allele"]), locus_w_arr(df["mhcprime_best_allele"]), locus_w_arr(df["mf_flank_best_allele"]), locus_w_arr(df["hlapollo_global_best_allele"])

        def _sg(al_col: str) -> np.ndarray:
            arr = df[al_col].fillna("").astype(str).to_numpy()
            is_c = np.array([a.startswith("HLA-C") or a.startswith("C*") for a in arr], dtype=bool)
            return np.where(is_c, 1.0, stab_all).astype(np.float32)

        core_os = ((0.5 * lw_mf + 0.5 * lw_mp) * np.sqrt(ir_mf * ir_mp) * (pep_nc ** pep_beta)).astype(np.float32)
        core_33 = (((lw_mf + lw_mp + lw_ap) / 3.0) * ((ir_mf * ir_mp * ir_ap) ** (1.0 / 3.0)) * (pep_nc ** pep_beta)).astype(np.float32)

        return [
            ("Chain 0 (0% MS Biochemical): RiboNN+BJ -> 20S+TAP+ERAP -> 3-BA Z_mean + t1/2(AB)", lw_ba * part_zm * stab_ab_ba * len_w * proc_ch0 * sup_rb_bj),
            ("Chain 1 (Epitope Proteasome): RiboNN+BJ -> Pep+NC+TAP+ERAP -> 3-BA Z_mean + t1/2(AB)", lw_ba * part_zm * stab_ab_ba * len_w * proc_ch1 * sup_rb_bj),
            ("Chain 2 (Flanked Proc, Zero MS-EL pMHC): RiboNN+BJ -> MF_Proc -> 3-BA Z_mean + t1/2(AB)", lw_ba * part_zm * stab_ab_ba * len_w * mf_proc * sup_rb_bj),
            ("Chain 2 (Z_tot Full ER Sum): RiboNN+BJ -> MF_Proc -> 3-BA Z_tot + t1/2(AB)", lw_ba * part_zt * stab_ab_ba * len_w * mf_proc * sup_rb_bj),
            ("Chain 2 (Bare: RiboNN Only, No BJ, No t1/2)", lw_ba * part_zm * len_w * mf_proc * sup_rb),
            ("NetMHCpan 4.2 EL x RiboNN (Bare)", lw_ne * ir_ne * sup_rb),
            ("NetMHCpan 4.2 EL x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)", lw_ne * ir_ne * _sg("nmp42_el_best_allele") * sup_rb_bj),
            ("MHCPrime x RiboNN (Bare)", lw_mp * ir_mp * sup_rb),
            ("MHCPrime x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)", lw_mp * ir_mp * _sg("mhcprime_best_allele") * sup_rb_bj),
            ("MHCflurry 2.5.45 Flanked x RiboNN (Bare)", lw_mf * ir_mf * sup_rb),
            ("MHCflurry 2.5.45 Flanked x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)", lw_mf * ir_mf * _sg("mf_flank_best_allele") * sup_rb_bj),
            ("HLApollo (10-aa Flanks) x RiboNN (Bare)", lw_ap * ir_ap * sup_rb),
            ("HLApollo (10-aa Flanks) x RiboNN + BJ + t1/2(AB) (Apples-to-Apples)", lw_ap * ir_ap * _sg("hlapollo_global_best_allele") * sup_rb_bj),
            ("Open-Source Default (SimpleTE, Frozen Baseline)", core_os * sup_st),
            ("Open-Source Default + RiboNN + Bekker-Jensen (w=0.25)", core_os * sup_rb_bj),
            ("Open-Source Default + RiboNN + BJ + HLA-A/B t1/2", core_os * _sg("mf_flank_best_allele") * sup_rb_bj),
            ("Three-Model Equal (SimpleTE, Frozen Baseline)", core_33 * sup_st),
            ("Three-Model Equal + RiboNN + Bekker-Jensen (w=0.25)", core_33 * sup_rb_bj),
            ("Three-Model Equal + RiboNN + BJ + HLA-A/B t1/2", core_33 * _sg("mf_flank_best_allele") * sup_rb_bj),
        ]

    # Stream ALL 6 cell lines one at a time!
    nut_acc: dict[str, dict[str, list[float]]] = {}
    nut_prm: dict[str, tuple[list[float], list[float]]] = {}
    val_acc: dict[str, dict[str, dict[str, float]]] = {}
    z_maps: dict[str, tuple[dict[str, float], dict[str, float]]] = {}
    stab_by_al_nut: dict[str, list[tuple[float, float, int]]] = {}
    stab_by_al_val: dict[str, list[tuple[float, float, int]]] = {}

    for cell in ALL_CELLS:
        df = read_cell_df(cell, with_stab=True, bj_map=bj_map)
        apply_loh_mask_inplace(df, loh_map[cell])
        nc = (df["is_cta"] == 0).to_numpy()
        ct = (df["is_cta"] == 1).to_numpy()
        zm, zt = _compute_Z(df[nc])
        z_maps[cell] = (zm, zt)

        # Per-allele stability audit (active alleles only)
        ms_p = "is_ms_bioworks_astral" if cell in NUT_CELLS else "is_ms_biognosys"
        y_nc = df.loc[nc, ms_p].to_numpy(np.int8)
        sup_rb_nc = np.log2(1.0 + np.maximum(df.loc[nc, "peptide_tpm"].fillna(0.0).to_numpy(np.float32) * np.exp(np.nan_to_num(df.loc[nc, "ribonn_te"].to_numpy(np.float32), nan=0.0)), 0.0))
        ir_ba_nc = inv_r(df.loc[nc, "nmp42_ba_pct"].to_numpy())
        hl_nc = df.loc[nc, "netmhcstabpan_on_ba_allele_hl"].to_numpy(np.float32)
        med_hl = float(np.nanmedian(hl_nc[hl_nc > 0.02])) if np.any(hl_nc > 0.02) else 0.5
        sat_nc = (np.where(np.isfinite(hl_nc) & (hl_nc > 0.01), hl_nc, med_hl) / (np.where(np.isfinite(hl_nc) & (hl_nc > 0.01), hl_nc, med_hl) + 1.0)) ** 0.50
        al_nc = df.loc[nc, "nmp42_ba_best_allele"].fillna("").astype(str).to_numpy()
        target_stab = stab_by_al_nut if cell in NUT_CELLS else stab_by_al_val
        for a in sorted(x for x in np.unique(al_nc) if x):
            m = (al_nc == a)
            if int(y_nc[m].sum()) < 25:
                continue
            ap0, _, _, _, _, _, _ = fast_metrics_one_sort(y_nc[m], ir_ba_nc[m] * sup_rb_nc[m], need_extra=False)
            ap1, _, _, _, _, _, _ = fast_metrics_one_sort(y_nc[m], ir_ba_nc[m] * sat_nc[m] * sup_rb_nc[m], need_extra=False)
            target_stab.setdefault(a, []).append((ap0, ap1, int(y_nc[m].sum())))

        # Score all 19 apples-to-apples mechanistic + MS models on this cell
        if cell in NUT_CELLS:
            y_a = df["is_ms_bioworks_astral"].to_numpy(np.int8)
            y_b = df["is_ms_biognosys"].to_numpy(np.int8)[nc] if cell in NUT_BGS_CELLS else None
            prm_m = df["prm_copy_number_per_cell"].notna().to_numpy()
            prm_y = df.loc[prm_m, "prm_copy_number_per_cell"].to_numpy(float).tolist()
            for mn, sc in _score_mech(df, zm, zt, is_somatic=False):
                d = nut_acc.setdefault(mn, {"na": [], "na25": [], "nb": [], "nc": []})
                ap_a, ap25_a, _, _, _, ap_b, _ = fast_metrics_one_sort(y_a[nc], sc[nc], y_b=y_b, need_extra=True)
                cta_ap, _, _, _, _, _, _ = fast_metrics_one_sort(y_a[ct], sc[ct], need_extra=False)
                d["na"].append(ap_a); d["na25"].append(ap25_a); d["nc"].append(cta_ap)
                if cell in NUT_BGS_CELLS:
                    d["nb"].append(ap_b)
                ps, py = nut_prm.setdefault(mn, ([], []))
                ps.extend(sc[prm_m].tolist()); py.extend(prm_y)
        else:
            y_v = df["is_ms_biognosys"].to_numpy(np.int8)
            has_cys = df["peptide"].astype(str).str.contains("C", regex=False).to_numpy()[nc]
            strong_ba = (df["nmp42_ba_pct"].to_numpy(np.float32) <= 0.50)[nc]
            for mn, sc in _score_mech(df, zm, zt, is_somatic=False):
                ap, ap25, auc, p500, p500_25, _, _ = fast_metrics_one_sort(y_v[nc], sc[nc], need_extra=True)
                cta_ap, _, _, _, _, _, _ = fast_metrics_one_sort(y_v[ct], sc[ct], need_extra=False)
                c1, c5 = cys_selection_ratios(has_cys, strong_ba, sc[nc])
                val_acc.setdefault(mn, {})[cell] = {"ap": ap, "ap25": ap25, "auc": auc, "p500": p500, "p500_25": p500_25, "cta": cta_ap, "c1": c1, "c5": c5}
        print(f"  Exp 7 finished {cell:8s}", flush=True)
        del df
        gc.collect()

    # Somatic evaluation for Section 10
    som_res: dict[str, list[tuple[float, int, int, int]]] = {}
    for c in VAL_CELLS:
        agg = MutationAggregator(som_loh[c])
        pc = np.add.reduceat(som_loh[c]["is_ms_hit"].to_numpy(int)[agg.order], agg.starts)
        for mn, sc in _score_mech(som_loh[c], *z_maps[c], is_somatic=True):
            gs = np.add.reduceat(np.nan_to_num(sc, nan=0.0)[agg.order], agg.starts)
            ap_m, _, _, _, _, _, _ = fast_metrics_one_sort(agg.y_mut.astype(np.int8), gs, need_extra=False)
            o = np.argsort(-gs, kind="mergesort")
            som_res.setdefault(mn, []).append((ap_m, int(pc[o[:5]].sum()), int(pc[o[:10]].sum()), int(pc[o[:20]].sum())))

    def _agg_stab(src: dict[str, list[tuple[float, float, int]]]) -> dict[str, dict[str, Any]]:
        out_s = {}
        for a, vals in sorted(src.items()):
            tot = sum(v[2] for v in vals)
            ap0 = float(sum(v[0] * v[2] for v in vals) / tot)
            ap1 = float(sum(v[1] * v[2] for v in vals) / tot)
            out_s[a] = {"ba_auprc": ap0, "ba_plus_hl_sat_auprc": ap1, "delta_hl_sat": float(ap1 - ap0), "n_pos_total": int(tot)}
        return out_s

    rows = []
    for mn in nut_acc:
        d = nut_acc[mn]
        c_v, h_v = val_acc[mn]["COLO829"], val_acc[mn]["HCC1395"]
        ps, py = nut_prm[mn]
        rho = float(spearmanr(ps, py).statistic) if len(ps) >= 5 else 0.0
        if not np.isfinite(rho):
            rho = 0.0
        sr = som_res[mn]
        row = {
            "name": mn,
            "nut_astral_auprc": float(np.mean(d["na"])),
            "nut_astral_auprc_025": float(np.mean(d["na25"])),
            "nut_bgs_auprc": float(np.mean(d["nb"])),
            "nut_cta_auprc": float(np.mean(d["nc"])),
            "prm_rho": rho,
            "full_2line_auprc": float(0.5 * (c_v["ap"] + h_v["ap"])),
            "full_2line_auprc_025": float(0.5 * (c_v["ap25"] + h_v["ap25"])),
            "full_2line_auroc": float(0.5 * (c_v["auc"] + h_v["auc"])),
            "full_p500": float(0.5 * (c_v["p500"] + h_v["p500"])),
            "cta_auprc": float(0.5 * (c_v["cta"] + h_v["cta"])),
            "somatic_auprc": float(np.mean([x[0] for x in sr])),
            "somatic_t5": sum(x[1] for x in sr), "somatic_t10": sum(x[2] for x in sr), "somatic_t20": sum(x[3] for x in sr),
            "cys_top1pct": float(0.5 * (c_v["c1"] + h_v["c1"])), "cys_top5pct": float(0.5 * (c_v["c5"] + h_v["c5"])),
        }
        rows.append(row)
        print(f"  {mn[:60]:60s} | NUT={row['nut_astral_auprc']:.3f} | VAL={row['full_2line_auprc']:.3f} (@0.25%={row['full_2line_auprc_025']:.3f}) P@500={row['full_p500']:4.1f}% | CTA={row['cta_auprc']:.3f} | SOM={row['somatic_auprc']:.3f} | Cys5={row['cys_top5pct']:.2f}x", flush=True)

    return {
        "len_prior": len_prior,
        "proteome_Z_tot_rel": {c: z_maps[c][1] for c in ALL_CELLS},
        "per_allele_stability_nut": _agg_stab(stab_by_al_nut),
        "per_allele_stability_val": _agg_stab(stab_by_al_val),
        "models": rows,
    }


# ---------------------------------------------------------------------------
# Experiment 8: NetMHCpan 4.2c vs. 4.2f (Class I) & NetMHCIIpan 4.3b/h/k (Class II)
# ---------------------------------------------------------------------------

def run_exp8_netmhc_versions(loh_map: dict[str, set[str]], som_loh: dict[str, pd.DataFrame]) -> dict[str, Any]:
    print("\n=== EXP 8: NETMHCPAN 4.2c VS. 4.2f (CLASS I) & NETMHCIIPAN 4.3b/h/k (CLASS II) ===", flush=True)
    parity_p = NMP1_DIR / "version_parity_audit.json"
    parity = json.loads(parity_p.read_text()) if parity_p.exists() else {}

    # 8A. Class I 12-way head-to-head (4.2c vs 4.2f x No-Flank vs X-Pad vs Alanine -termAcon x EL/BA)
    c1_specs = [
        ("NetMHCpan 4.2c BA (No-Flank)", "netmhcpan42c_ba_pr_no_flank", "netmhcpan42c_ba_no_flank_best_allele", False),
        ("NetMHCpan 4.2f BA (No-Flank)", "netmhcpan42f_ba_pr_no_flank", "netmhcpan42f_ba_no_flank_best_allele", False),
        ("NetMHCpan 4.2c BA (3-aa Flanks, DTU X-Pad)", "netmhcpan42c_ba_pr", "netmhcpan42c_ba_best_allele", False),
        ("NetMHCpan 4.2f BA (3-aa Flanks, DTU X-Pad)", "netmhcpan42f_ba_pr", "netmhcpan42f_ba_best_allele", False),
        ("NetMHCpan 4.2c BA (3-aa Flanks, Alanine-Pad)", "netmhcpan42c_ba_pr_termA", "netmhcpan42c_ba_termA_best_allele", False),
        ("NetMHCpan 4.2f BA (3-aa Flanks, Alanine-Pad)", "netmhcpan42f_ba_pr_termA", "netmhcpan42f_ba_termA_best_allele", False),
        ("NetMHCpan 4.2c EL (No-Flank)", "netmhcpan42c_el_pr_no_flank", "netmhcpan42c_el_no_flank_best_allele", False),
        ("NetMHCpan 4.2f EL (No-Flank)", "netmhcpan42f_el_pr_no_flank", "netmhcpan42f_el_no_flank_best_allele", False),
        ("NetMHCpan 4.2c EL (3-aa Flanks, DTU X-Pad)", "netmhcpan42c_el_pr", "netmhcpan42c_el_best_allele", False),
        ("NetMHCpan 4.2f EL (3-aa Flanks, DTU X-Pad)", "netmhcpan42f_el_pr", "netmhcpan42f_el_best_allele", False),
        ("NetMHCpan 4.2c EL (3-aa Flanks, Alanine-Pad)", "netmhcpan42c_el_pr_termA", "netmhcpan42c_el_termA_best_allele", False),
        ("NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad)", "netmhcpan42f_el_pr_termA", "netmhcpan42f_el_termA_best_allele", False),
        ("NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad, Active Runner-Up)", "netmhcpan42f_active_el_pr_termA", "netmhcpan42f_active_el_termA_best_allele", True),
    ]
    nut_a: dict[str, dict[str, list[float]]] = {s[0]: {"na": [], "na25": [], "nb": [], "nc": [], "c1": [], "c5": [], "fp_sc": []} for s in c1_specs}
    nut_prm: dict[str, tuple[list[float], list[float]]] = {s[0]: ([], []) for s in c1_specs}
    val_a: dict[str, dict[str, dict[str, float]]] = {s[0]: {} for s in c1_specs}

    for cell in ALL_CELLS:
        df = read_cell_df(cell, extra_cols=["c_flank"])
        apply_loh_mask_inplace(df, loh_map[cell])
        nc = (df["is_cta"] == 0).to_numpy()
        ct = (df["is_cta"] == 1).to_numpy()
        tpm = df["peptide_tpm"].fillna(0.0).to_numpy(np.float32)
        te_h = df["simple_te_human"].to_numpy(np.float32)
        sup_h = np.log2(1.0 + np.maximum(tpm * np.where(np.isfinite(te_h), np.exp(0.5 * te_h), 1.0), 0.0)).astype(np.float32)
        has_cys = df["peptide"].astype(str).str.contains("C", regex=False).to_numpy()[nc]
        strong_ba = (df["nmp42_ba_pct"].to_numpy(np.float32) <= 0.50)[nc]
        short_c_nc = (df["c_flank"].fillna("").astype(str).str.split("*").str[0].str[:3].str.len() < 3).to_numpy()[nc]

        if cell in NUT_CELLS:
            y_a = df["is_ms_bioworks_astral"].to_numpy(np.int8)
            y_b = df["is_ms_biognosys"].to_numpy(np.int8)[nc] if cell in NUT_BGS_CELLS else None
            prm_m = df["prm_copy_number_per_cell"].notna().to_numpy()
            prm_y = df.loc[prm_m, "prm_copy_number_per_cell"].to_numpy(float).tolist()
            for label, pr_col, al_col, _ in c1_specs:
                sc = (locus_w_arr(df[al_col]) * inv_r(df[pr_col].to_numpy()) * sup_h).astype(np.float32)
                ap_a, ap25_a, _, _, _, ap_b, _ = fast_metrics_one_sort(y_a[nc], sc[nc], y_b=y_b, need_extra=True)
                cta_ap, _, _, _, _, _, _ = fast_metrics_one_sort(y_a[ct], sc[ct], need_extra=False)
                c1, c5 = cys_selection_ratios(has_cys, strong_ba, sc[nc])
                top500 = np.argpartition(-np.nan_to_num(sc[nc], nan=-1e9), 499)[:500]
                fp500 = top500[y_a[nc][top500] == 0]
                fp_sc = float(100.0 * short_c_nc[fp500].mean()) if len(fp500) else 0.0
                nut_a[label]["na"].append(ap_a); nut_a[label]["na25"].append(ap25_a); nut_a[label]["nc"].append(cta_ap)
                nut_a[label]["c1"].append(c1); nut_a[label]["c5"].append(c5); nut_a[label]["fp_sc"].append(fp_sc)
                if cell in NUT_BGS_CELLS:
                    nut_a[label]["nb"].append(ap_b)
                nut_prm[label][0].extend(sc[prm_m].tolist()); nut_prm[label][1].extend(prm_y)
        else:
            y_v = df["is_ms_biognosys"].to_numpy(np.int8)
            for label, pr_col, al_col, _ in c1_specs:
                sc = (locus_w_arr(df[al_col]) * inv_r(df[pr_col].to_numpy()) * sup_h).astype(np.float32)
                ap, ap25, auc, p500, _, _, _ = fast_metrics_one_sort(y_v[nc], sc[nc], need_extra=True)
                cta_ap, _, _, _, _, _, _ = fast_metrics_one_sort(y_v[ct], sc[ct], need_extra=False)
                c1, c5 = cys_selection_ratios(has_cys, strong_ba, sc[nc])
                top500 = np.argpartition(-np.nan_to_num(sc[nc], nan=-1e9), 499)[:500]
                fp500 = top500[y_v[nc][top500] == 0]
                fp_sc = float(100.0 * short_c_nc[fp500].mean()) if len(fp500) else 0.0
                val_a[label][cell] = {"ap": ap, "ap25": ap25, "auc": auc, "p500": p500, "cta": cta_ap, "c1": c1, "c5": c5, "fp_sc": fp_sc}
        del df
        gc.collect()

    # Somatic 12-way (on som_loh, which already has exact active-allele re-aggregation!)
    som_acc: dict[str, list[tuple[float, int, int, int]]] = {s[0]: [] for s in c1_specs}
    for cell in VAL_CELLS:
        sdf = som_loh[cell]
        agg = MutationAggregator(sdf)
        pc = np.add.reduceat(sdf["is_ms_hit"].to_numpy(int)[agg.order], agg.starts)
        tpm = sdf["alt_tpm"].fillna(0.0).to_numpy(np.float32)
        te_h = sdf["wt_gene_simple_te_human"].to_numpy(np.float32)
        sup_h = np.log2(1.0 + np.maximum(tpm * np.where(np.isfinite(te_h), np.exp(0.5 * te_h), 1.0), 0.0)).astype(np.float32)
        for label, pr_col, al_col, is_runnerup in c1_specs:
            p_c = "netmhcpan42f_el_pr_termA" if is_runnerup else pr_col
            a_c = "netmhcpan42f_el_termA_best_allele" if is_runnerup else al_col
            sc = np.nan_to_num((locus_w_arr(sdf[a_c]) * inv_r(sdf[p_c].to_numpy()) * sup_h).astype(np.float32), nan=0.0)
            gs = np.add.reduceat(sc[agg.order], agg.starts)
            ap_m, _, _, _, _, _, _ = fast_metrics_one_sort(agg.y_mut.astype(np.int8), gs, need_extra=False)
            o = np.argsort(-gs, kind="mergesort")
            som_acc[label].append((ap_m, int(pc[o[:5]].sum()), int(pc[o[:10]].sum()), int(pc[o[:20]].sum())))

    c1_rows = []
    for label, _, _, _ in c1_specs:
        d = nut_a[label]
        na, nb, nc_v = float(np.mean(d["na"])), float(np.mean(d["nb"])), float(np.mean(d["nc"]))
        ps, py = nut_prm[label]
        rho = float(spearmanr(ps, py).statistic) if len(ps) >= 5 else 0.0
        if not np.isfinite(rho):
            rho = 0.0
        cv, hv = val_a[label]["COLO829"], val_a[label]["HCC1395"]
        sr = som_acc[label]
        row = {
            "name": label,
            "nut_astral_auprc": na, "nut_astral_auprc_025": float(np.mean(d["na25"])),
            "nut_bgs_auprc": nb, "nut_cta_auprc": nc_v,
            "discovery_composite": float((na + nb + nc_v) / 3.0),
            "prm_rho": rho,
            "nut_cys_top1pct": float(np.mean(d["c1"])), "nut_cys_top5pct": float(np.mean(d["c5"])),
            "nut_fp500_short_c_pct": float(np.mean(d["fp_sc"])),
            "full_2line_auprc": float(0.5 * (cv["ap"] + hv["ap"])),
            "full_colo829_auprc": float(cv["ap"]),
            "full_hcc1395_auprc": float(hv["ap"]),
            "full_2line_auprc_025": float(0.5 * (cv["ap25"] + hv["ap25"])),
            "full_p500": float(0.5 * (cv["p500"] + hv["p500"])),
            "val_fp500_short_c_pct": float(0.5 * (cv["fp_sc"] + hv["fp_sc"])),
            "cta_auprc": float(0.5 * (cv["cta"] + hv["cta"])),
            "somatic_auprc": float(np.mean([x[0] for x in sr])),
            "somatic_t5": sum(x[1] for x in sr), "somatic_t10": sum(x[2] for x in sr), "somatic_t20": sum(x[3] for x in sr),
            "val_cys_top1pct": float(0.5 * (cv["c1"] + hv["c1"])), "val_cys_top5pct": float(0.5 * (cv["c5"] + hv["c5"])),
        }
        c1_rows.append(row)
        print(f"  [Class I] {label:58s} | NUT={na:.3f}/{row['discovery_composite']:.3f} | VAL={row['full_2line_auprc']:.3f} P@500={row['full_p500']:4.1f}% (CtermFP={row['val_fp500_short_c_pct']:4.1f}%) | SOM={row['somatic_auprc']:.3f} ({row['somatic_t5']}/{row['somatic_t10']}/{row['somatic_t20']}) | Cys5={row['val_cys_top5pct']:.2f}x", flush=True)

    # 8B. Class II 2025-2026 human mono-allelic MS benchmark (4.3b/4.3h/4.3k x No-Flank vs X-Pad vs Alanine-Pad)
    c2_p = NMP2_DIR / "class2_2025_2026_netmhciipan_43b_43h_43k.parquet"
    c2_out: dict[str, Any] = {}
    if c2_p.exists():
        c2 = pd.read_parquet(c2_p)
        y2 = c2["is_ms_hit"].to_numpy(np.int8)
        loc_arr = np.where(
            c2["nmp2_allele"].str.startswith("DRB"), "HLA-DR",
            np.where(c2["nmp2_allele"].str.contains("DQA1"), "HLA-DQ", "HLA-DP"),
        )
        full_flank_m = ((c2["n_flank_3"].str.len() == 3) & (c2["c_flank_3"].str.len() == 3)).to_numpy()
        c2_specs = [
            ("NetMHCIIpan 4.3b BA (No-Flank)", "netmhciipan43b_ba_pr_no_flank"),
            ("NetMHCIIpan 4.3h BA (No-Flank)", "netmhciipan43h_ba_pr_no_flank"),
            ("NetMHCIIpan 4.3k BA (No-Flank)", "netmhciipan43k_ba_pr_no_flank"),
            ("NetMHCIIpan 4.3b BA (3-aa Flanks, DTU X-Pad)", "netmhciipan43b_ba_pr"),
            ("NetMHCIIpan 4.3h BA (3-aa Flanks, DTU X-Pad)", "netmhciipan43h_ba_pr"),
            ("NetMHCIIpan 4.3k BA (3-aa Flanks, DTU X-Pad)", "netmhciipan43k_ba_pr"),
            ("NetMHCIIpan 4.3b BA (3-aa Flanks, Alanine-Pad)", "netmhciipan43b_ba_pr_termA"),
            ("NetMHCIIpan 4.3h BA (3-aa Flanks, Alanine-Pad)", "netmhciipan43h_ba_pr_termA"),
            ("NetMHCIIpan 4.3k BA (3-aa Flanks, Alanine-Pad)", "netmhciipan43k_ba_pr_termA"),
            ("NetMHCIIpan 4.3b EL (No-Flank)", "netmhciipan43b_el_pr_no_flank"),
            ("NetMHCIIpan 4.3h EL (No-Flank)", "netmhciipan43h_el_pr_no_flank"),
            ("NetMHCIIpan 4.3k EL (No-Flank)", "netmhciipan43k_el_pr_no_flank"),
            ("NetMHCIIpan 4.3b EL (3-aa Flanks, DTU X-Pad)", "netmhciipan43b_el_pr"),
            ("NetMHCIIpan 4.3h EL (3-aa Flanks, DTU X-Pad)", "netmhciipan43h_el_pr"),
            ("NetMHCIIpan 4.3k EL (3-aa Flanks, DTU X-Pad)", "netmhciipan43k_el_pr"),
            ("NetMHCIIpan 4.3b EL (3-aa Flanks, Alanine-Pad)", "netmhciipan43b_el_pr_termA"),
            ("NetMHCIIpan 4.3h EL (3-aa Flanks, Alanine-Pad)", "netmhciipan43h_el_pr_termA"),
            ("NetMHCIIpan 4.3k EL (3-aa Flanks, Alanine-Pad)", "netmhciipan43k_el_pr_termA"),
        ]
        c2_rows = []
        for label, pr_col in c2_specs:
            if pr_col not in c2.columns:
                continue
            sc = inv_r(c2[pr_col].to_numpy(), 0.01)
            ap, _, auc, _, _, _, _ = fast_metrics_one_sort(y2, sc, need_extra=True)
            ap_int, _, auc_int, _, _, _, _ = fast_metrics_one_sort(y2[full_flank_m], sc[full_flank_m], need_extra=True)
            k1 = max(1, int(round(0.01 * len(sc))))
            top1_idx = np.argpartition(-sc, k1 - 1)[:k1]
            prec_top1 = float(100.0 * y2[top1_idx].mean())
            fp_top1 = top1_idx[y2[top1_idx] == 0]
            fp_top1_term = float(100.0 * (~full_flank_m[fp_top1]).mean()) if len(fp_top1) else 0.0
            rec_top10 = float(100.0 * y2[np.argpartition(-sc, max(1, int(round(0.10 * len(sc)))) - 1)[:max(1, int(round(0.10 * len(sc))))]].sum() / max(1, int(y2.sum())))
            by_loc = {}
            for loc in ("HLA-DR", "HLA-DQ", "HLA-DP"):
                m = (loc_arr == loc)
                if int(y2[m].sum()) >= 10:
                    lap, _, lauc, _, _, _, _ = fast_metrics_one_sort(y2[m], sc[m], need_extra=True)
                    by_loc[loc] = {"auprc": lap, "auroc": lauc, "n_pos": int(y2[m].sum())}
            row2 = {
                "name": label, "auprc": ap, "auroc": auc,
                "interior_auprc": ap_int, "interior_auroc": auc_int,
                "precision_top1pct": prec_top1, "fp_top1_terminal_pct": fp_top1_term,
                "recall_top10pct": rec_top10,
                "by_locus": by_loc,
            }
            c2_rows.append(row2)
            print(f"  [Class II] {label:46s} | AUPRC={ap:.4f} (int={ap_int:.4f}) | AUROC={auc:.4f} | P@1%={prec_top1:5.1f}% (termFP={fp_top1_term:4.1f}%) | R@10%={rec_top10:5.1f}%", flush=True)

        def _c2_shift(ca: str, cb: str) -> dict[str, float]:
            d = np.abs(c2[ca].to_numpy(np.float64) - c2[cb].to_numpy(np.float64))
            return {
                "pct_changed": round(float((d > 1e-6).mean() * 100.0), 2),
                "median_abs_diff": round(float(np.nanmedian(d)), 4),
                "max_abs_diff": round(float(np.nanmax(d)), 4),
            }
        c2_out = {
            "n_rows": int(len(c2)),
            "n_positives": int(y2.sum()),
            "n_alleles": int(c2["nmp2_allele"].nunique()),
            "n_terminal_rows": int((~full_flank_m).sum()),
            "studies": sorted(c2["study_id"].unique().tolist()),
            "years": sorted(int(x) for x in c2["reference_year"].unique()),
            "models": c2_rows,
            "version_shifts": {
                "4.3b_vs_4.3h_plain_el_pr": _c2_shift("netmhciipan43b_el_pr_no_flank", "netmhciipan43h_el_pr_no_flank"),
                "4.3h_vs_4.3k_plain_el_pr": _c2_shift("netmhciipan43h_el_pr_no_flank", "netmhciipan43k_el_pr_no_flank"),
                "4.3b_vs_4.3k_plain_el_pr": _c2_shift("netmhciipan43b_el_pr_no_flank", "netmhciipan43k_el_pr_no_flank"),
                "4.3b_vs_4.3h_flank_el_pr": _c2_shift("netmhciipan43b_el_pr", "netmhciipan43h_el_pr"),
                "4.3h_vs_4.3k_flank_el_pr": _c2_shift("netmhciipan43h_el_pr", "netmhciipan43k_el_pr"),
                "4.3b_vs_4.3k_flank_el_pr": _c2_shift("netmhciipan43b_el_pr", "netmhciipan43k_el_pr"),
                "4.3k_plain_vs_flank_el_pr": _c2_shift("netmhciipan43k_el_pr_no_flank", "netmhciipan43k_el_pr"),
                "4.3k_plain_vs_flank_ba_pr": _c2_shift("netmhciipan43k_ba_pr_no_flank", "netmhciipan43k_ba_pr"),
                "4.3k_xpad_vs_termA_el_pr": _c2_shift("netmhciipan43k_el_pr", "netmhciipan43k_el_pr_termA"),
            },
        }
    return {
        "class1_parity_audit": parity,
        "class1_head_to_head": c1_rows,
        "class2_2025_2026_monoallelic": c2_out,
    }


def _load_or_run(name: str, fn):
    ckpt = OUT_DIR / f".ckpt_{name}.json"
    if ckpt.exists():
        print(f"  [checkpoint] Reusing {ckpt.name}", flush=True)
        return json.loads(ckpt.read_text())
    val = fn()
    ckpt.write_text(json.dumps(val))
    return val


def main() -> None:
    t0 = time.time()
    if "--refresh-exp6-exp8" in sys.argv and OUT_JSON.exists():
        payload = json.loads(OUT_JSON.read_text())
        loh_map = {c: set(v) for c, v in payload["exp0_qc_and_loh"]["loh_map"].items()}
        nut = load_nut_compact(loh_map)
        exp4_res = run_exp4_compact(nut, payload["exp3_processing_sweep"])
        exp5_res = run_exp5_compact(nut, exp4_res["locked_betas"]["pepsickle_nc_beta"])
        payload["exp4_pmhc_factorial_pairwise_greedy"] = exp4_res
        payload["exp5_cysteine_audit"] = exp5_res
        del nut
        gc.collect()
        som_raw, som_loh = load_somatic_pair(loh_map)
        payload["exp6_final_blind_validation_vault"] = run_exp6_streaming(loh_map, exp4_res, som_raw, som_loh)
        payload["exp8_netmhc_minor_versions_and_flanks"] = run_exp8_netmhc_versions(loh_map, som_loh)
        payload["meta"]["generated_at_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        OUT_JSON.write_text(json.dumps(payload, indent=2))
        print(f"\nREFRESHED EXP 4, 5, 6 & 8 in {time.time()-t0:.1f}s -> {OUT_JSON}", flush=True)
        return
    exp0_res = _load_or_run("exp0", run_exp0_streaming)
    loh_map = {c: set(v) for c, v in exp0_res["loh_map"].items()}

    # Stage 1 Discovery sweeps on compact ~600 MB float32 NUT arrays
    nut = load_nut_compact(loh_map)
    exp1_res = _load_or_run("exp1", lambda: run_exp1_compact(nut))
    exp2_res = _load_or_run("exp2", lambda: run_exp2_compact(nut))
    exp3_res = _load_or_run("exp3", lambda: run_exp3_compact(nut))
    exp4_res = _load_or_run("exp4", lambda: run_exp4_compact(nut, exp3_res))
    exp5_res = _load_or_run("exp5", lambda: run_exp5_compact(nut, exp4_res["locked_betas"]["pepsickle_nc_beta"]))
    del nut
    gc.collect()

    # Stage 2 Blind Validation & Section 10 Mechanistic (streaming 1 cell line at a time!)
    som_raw, som_loh = load_somatic_pair(loh_map)
    exp6_res = _load_or_run("exp6", lambda: run_exp6_streaming(loh_map, exp4_res, som_raw, som_loh))
    exp7_res = _load_or_run("exp7", lambda: run_exp7_streaming(loh_map, exp4_res["locked_betas"]["pepsickle_nc_beta"], som_loh))
    exp8_res = _load_or_run("exp8", lambda: run_exp8_netmhc_versions(loh_map, som_loh))

    payload = {
        "meta": {
            "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "elapsed_sec": round(time.time() - t0, 1),
            "loh_rule": "Top-0.1% strong-binder recovery (NetMHCpan 4.2c EL <= 0.1% & TPM >= 10) < 8% of best HLA-A/B allele AND <= 32% of sister allele at same locus",
            "loh_alleles": {c: sorted(v) for c, v in loh_map.items()},
        },
        "exp0_qc_and_loh": exp0_res,
        "exp1_transforms_combiners_coupling": exp1_res,
        "exp2_abundance_x_pmhc_ladder": exp2_res,
        "exp3_processing_sweep": exp3_res,
        "exp4_pmhc_factorial_pairwise_greedy": exp4_res,
        "exp5_cysteine_audit": exp5_res,
        "exp6_final_blind_validation_vault": exp6_res,
        "exp7_mechanistic_dogma_apples_to_apples": exp7_res,
        "exp8_netmhc_minor_versions_and_flanks": exp8_res,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2))
    for ck in OUT_DIR.glob(".ckpt_*.json"):
        ck.unlink(missing_ok=True)
    print(f"\nALL UNIFIED V2 BENCHMARKS COMPLETE in {time.time()-t0:.1f}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
