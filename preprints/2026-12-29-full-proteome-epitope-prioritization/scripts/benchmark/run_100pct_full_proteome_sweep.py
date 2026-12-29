"""100% Full-Proteome Systematic MHC Class I Epitope Predictor Sweep (ZERO 300-Gene Subsets!).

Every single universal pMHC model (9 models), every antigen processing predictor (13 predictors),
and RNA + translation efficiency (orfdata 0.85.1 SimpleTE v3 & RiboNN) is evaluated across:

  Stage 1 Discovery & All Hyperparameter Selection (Unpublished NUT Carcinoma, Zero Peeking):
    - TC-797 (1,810,532 peptides; 16,768 genes; 7,669 MS Bioworks Astral + 11,432 Biognosys 2023)
    - 10-15  (1,786,616 peptides; 15,907 genes; 5,613 Astral + 7,107 Biognosys 2023)
    - 14169  (2,160,810 peptides; 16,786 genes; 5,140 Astral + 3,480 Biognosys 2023)
    - PER403 (1,664,992 peptides; 16,560 genes; 3,341 Astral)
    - Total Stage 1 Full Proteome: 7,422,950 peptide-cell evaluations across 18,060 genes
      (21,763 MS Bioworks Astral + 22,019 Biognosys 2023 MS ligands), plus all 488 NUT CTAs/NUTM1
      and 40 Targeted Parallel Reaction Monitoring (PRM) absolute surface copy-number observations.

  Stage 2 Blind Exhaustive Validation (COLO829 & HCC1395; All Rules Frozen From Stage 1):
    - Stage 2A (Full Expressed Non-CTA Proteome): COLO829 (1,945,226 peptides; 17,422 genes; 22,399 MS hits)
      + HCC1395 (1,639,255 peptides; 17,279 genes; 13,318 MS hits) = 3,584,481 peptides, 35,717 MS hits!
    - Stage 2B (All 487 Curated oncoref CTAs): 45,815 peptides, 83 confirmed CTA MS ligands.
    - Stage 2C (All 1,362 Somatic Mutations): 12 MS-confirmed mutant neoantigens (mutation-summed AUPRC + Top-K).

Saves complete machine-readable results to:
  scratch/blog_experiments/full_proteome_100pct_sweep.json
"""
from __future__ import annotations

import gc
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark_common import (
    apply_smooth_ref_pct,
    default_cache_dir,
    default_results_dir,
    eval_pair,
    mut_rec_all_ks,
)

CACHE = default_cache_dir()
COLO_CACHE = CACHE / "colo_hcc_full_proteome_v1"
NUT_CACHE = CACHE / "nut_full_proteome_v1"
TE_CACHE = CACHE / "orfdata_simple_te_v3.parquet"
CTA_CACHE = CACHE / "cta_somatic_prm_v1"
OUT_JSON = default_results_dir() / "full_proteome_100pct_sweep.json"

NUT_CELLS = ("TC-797", "10-15", "14169", "PER403")
NUT_BGS_CELLS = ("TC-797", "10-15", "14169")
CH_CELLS = ("COLO829", "HCC1395")


def ap_safe(y: np.ndarray, s: np.ndarray) -> float:
    y = np.asarray(y, dtype=np.int8)
    s = np.asarray(s, dtype=np.float64)
    sc = np.where(np.isfinite(s), s, -1e18)
    return float(average_precision_score(y, sc)) if y.sum() > 0 else float("nan")


def prec_at_k(y: np.ndarray, s: np.ndarray, k: int) -> float:
    y = np.asarray(y, dtype=np.int8)
    sc = np.where(np.isfinite(s), s, -1e18)
    idx = np.argpartition(-sc, min(k, len(sc) - 1))[:k]
    return float(100.0 * y[idx].mean())


def inv_rank(r: np.ndarray, floor: float = 0.01) -> np.ndarray:
    a = np.asarray(r, dtype=np.float64)
    return np.where(np.isfinite(a), 1.0 / (np.clip(a, 0.0, 100.0) + floor), np.nan)


def geomean_inv_rank(pairs: list[tuple[float, np.ndarray]], floor: float = 0.01) -> np.ndarray:
    n = len(pairs[0][1])
    num = np.zeros(n, dtype=np.float64)
    den = np.zeros(n, dtype=np.float64)
    for w, r in pairs:
        a = np.asarray(r, dtype=np.float64)
        ok = np.isfinite(a)
        num[ok] += w * np.log(np.clip(a[ok], 0.0, 100.0) + floor)
        den[ok] += w
    out = np.full(n, np.nan, dtype=np.float64)
    ok = den > 0
    out[ok] = 1.0 / np.exp(num[ok] / den[ok])
    return out


def arith_inv_rank(pairs: list[tuple[float, np.ndarray]], floor: float = 0.01) -> np.ndarray:
    n = len(pairs[0][1])
    num = np.zeros(n, dtype=np.float64)
    den = np.zeros(n, dtype=np.float64)
    for w, r in pairs:
        a = np.asarray(r, dtype=np.float64)
        ok = np.isfinite(a)
        num[ok] += w / (np.clip(a[ok], 0.0, 100.0) + floor)
        den[ok] += w
    out = np.full(n, np.nan, dtype=np.float64)
    ok = den > 0
    out[ok] = num[ok] / den[ok]
    return out


def best_of_n(arrs: list[np.ndarray], floor: float = 0.01) -> np.ndarray:
    mn = np.full(len(arrs[0]), np.inf, dtype=np.float64)
    for a in arrs:
        v = np.where(np.isfinite(a), np.clip(a, 0.0, 100.0), np.inf)
        mn = np.minimum(mn, v)
    return np.where(np.isfinite(mn), 1.0 / (mn + floor), np.nan)


def worst_of_n(arrs: list[np.ndarray], floor: float = 0.01) -> np.ndarray:
    mx = np.full(len(arrs[0]), -np.inf, dtype=np.float64)
    for a in arrs:
        v = np.where(np.isfinite(a), np.clip(a, 0.0, 100.0), -np.inf)
        mx = np.maximum(mx, v)
    return np.where(np.isfinite(mx) & (mx >= 0.0), 1.0 / (mx + floor), np.nan)


def matched_gene_len_auroc(g_codes: np.ndarray, l_arr: np.ndarray, y: np.ndarray, score: np.ndarray) -> float:
    """Fast vectorized within-(gene, peptide length) weighted AUROC across 2M rows."""
    s = np.asarray(score, dtype=np.float64)
    ok = np.isfinite(s)
    df = pd.DataFrame({"k": g_codes[ok] * 32 + l_arr[ok], "y": y[ok], "s": s[ok]})
    gs = df.groupby("k", sort=False)["y"].transform("sum")
    gc_ = df.groupby("k", sort=False)["y"].transform("count")
    v = df[(gs >= 1) & (gs < gc_)]
    aucs, wts = [], []
    for _, grp in v.groupby("k", sort=False):
        yv = grp["y"].to_numpy()
        aucs.append(float(roc_auc_score(yv, grp["s"].to_numpy())))
        wts.append(int(yv.sum()))
    return float(np.average(aucs, weights=wts)) if wts else float("nan")


def proc_factor_arr(arr: np.ndarray | None, is_prob: bool, beta: float, invert: bool = False) -> np.ndarray | float:
    if beta == 0.0 or arr is None:
        return 1.0
    a = np.asarray(arr, dtype=np.float64)
    ok = np.isfinite(a)
    out = np.ones(len(a), dtype=np.float64)
    if not ok.any():
        return out
    if invert:
        out[ok] = np.exp(-beta * a[ok])
        return out
    if is_prob:
        out[ok] = np.power(np.clip(a[ok], 0.05, 1.0), beta)
    else:
        mu = float(np.mean(a[ok]))
        sd = max(float(np.std(a[ok])), 1e-6)
        out[ok] = np.exp(beta * np.clip((a[ok] - mu) / sd, -4.0, 4.0))
    return out


def pack_cohort(
    df: pd.DataFrame,
    map_sh: dict[str, float],
    map_sj: dict[str, float],
    map_rb: dict[str, float],
    sym_to_gid: dict[str, str],
    is_somatic: bool = False,
    y_override: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Pack a DataFrame into memory-lean float32/int8/bool NumPy arrays (~120 MB per 2M rows)."""
    n = len(df)
    if "primary_gene_id" in df.columns:
        gids = df["primary_gene_id"].astype(str).str.split(".").str[0]
    elif "primary_gene" in df.columns:
        gids = df["primary_gene"].astype(str).map(sym_to_gid).fillna("")
    else:
        gids = pd.Series([""] * n)

    te_h = gids.map(map_sh).fillna(0.0).to_numpy(np.float32)
    te_j = gids.map(map_sj).fillna(0.0).to_numpy(np.float32)
    te_r = gids.map(map_rb).fillna(0.0).to_numpy(np.float32)

    bulk = np.zeros(n, dtype=np.float32)
    for col in ("bulk_gene_tpm", "gene_tpm", "patient_gene_tpm"):
        if col in df.columns:
            bulk = np.clip(np.nan_to_num(df[col].to_numpy(np.float32), nan=0.0), 0.0, None)
            break

    if is_somatic:
        ptpm = np.clip(np.nan_to_num(df["alt_tpm"].to_numpy(np.float32), nan=0.0), 0.0, None)
        ps_rb = ptpm * np.power(2.0, te_r, dtype=np.float32)
    else:
        ptpm = np.zeros(n, dtype=np.float32)
        for col in ("peptide_tpm", "alt_tpm", "gene_tpm"):
            if col in df.columns:
                ptpm = np.clip(np.nan_to_num(df[col].to_numpy(np.float32), nan=0.0), 0.0, None)
                break
        ps_rb = None
        for col in ("protein_synthesis", "protein_synthesis_a10", "protein_synthesis_a05"):
            if col in df.columns:
                ps_rb = np.clip(np.nan_to_num(df[col].to_numpy(np.float32), nan=0.0), 0.0, None)
                break
        if ps_rb is None:
            ps_rb = ptpm * np.power(2.0, te_r, dtype=np.float32)

    peps_s = df["peptide"].astype(str)
    out: dict[str, np.ndarray] = {
        "n": np.int64(n),
        "len": peps_s.str.len().to_numpy(np.int8),
        "has_C": peps_s.str.contains("C", regex=False).to_numpy(bool),
        "nrdc_dibasic": df["nrdc_dibasic"].to_numpy(np.float32) if "nrdc_dibasic" in df.columns else peps_s.str.contains(r"[KR][KR]", regex=True).to_numpy(np.float32),
        "gene_code": pd.Categorical(df["primary_gene"].astype(str)).codes.astype(np.int32) if "primary_gene" in df.columns else np.zeros(n, dtype=np.int32),
        "n_genes": np.int64(df["primary_gene"].nunique()) if "primary_gene" in df.columns else np.int64(0),
        # Supply arrays
        "log_zero_te_h": np.log2(1.0 + np.power(2.0, te_h, dtype=np.float32)),
        "log_zero_te_rb": np.log2(1.0 + np.power(2.0, te_r, dtype=np.float32)),
        "log_bulk": np.log2(1.0 + bulk),
        "log_ptpm": np.log2(1.0 + ptpm),
        "log_te05": np.log2(1.0 + ptpm * np.power(2.0, 0.5 * te_h, dtype=np.float32)),
        "log_te10": np.log2(1.0 + ptpm * np.power(2.0, 1.0 * te_h, dtype=np.float32)),
        "log_joint05": np.log2(1.0 + ptpm * np.power(2.0, 0.5 * te_j, dtype=np.float32)),
        "log_joint10": np.log2(1.0 + ptpm * np.power(2.0, 1.0 * te_j, dtype=np.float32)),
        "log_rb05": np.log2(1.0 + ptpm * np.power(2.0, 0.5 * te_r, dtype=np.float32)),
        "log_rb10": np.log2(1.0 + ps_rb),
    }

    if y_override is not None:
        out["y"] = np.asarray(y_override, dtype=np.int8)
    elif "is_ms_hit" in df.columns:
        out["y"] = df["is_ms_hit"].to_numpy(np.int8)
    if "is_ms_msb" in df.columns:
        out["y_msb"] = df["is_ms_msb"].to_numpy(np.int8)
    if "is_ms_bgs" in df.columns:
        out["y_bgs"] = df["is_ms_bgs"].to_numpy(np.int8)
    if "copy_number_per_cell" in df.columns:
        out["prm_copies"] = df["copy_number_per_cell"].to_numpy(np.float32)

    # Numeric predictor columns (with clean aliases!)
    num_aliases = {
        "nmp42_ba_pct": ("nmp42_ba_pct",),
        "nmp42_el_pct": ("nmp42_el_pct",),
        "mf_aff_pct": ("mf_flank_aff_pct", "mf_aff_pct"),
        "mf_noflank_pct": ("mf_noflank_pres_pct", "mf_pres_pct"),
        "mf_flank_pct": ("mf_flank_pres_pct",),
        "mf_flank_pres": ("mf_flank_pres",),
        "mf_flank_proc": ("mf_flank_proc",),
        "mf_noflank_proc": ("mf_noflank_proc", "mf_proc"),
        "mhcprime_pct": ("mhcprime_pct",),
        "mhcprime_score": ("mhcprime_score",),
        "hlapollo_pct": ("hlapollo_global_pct",),
        "bigmhc_pct": ("bigmhc_smooth_pct",),
        "caphla_pct": ("caphla_smooth_pct",),
        "mix_pct": ("mix_pct",),
        "stab_pct": ("stab_pct",),
        "pep_human_cterm": ("pep_human_cterm", "pep_human_c"),
        "pep_human_nterm_cterm": ("pep_human_nterm_cterm", "pep_human_nc"),
        "pep_human_internal_survival": ("pep_human_internal_survival",),
        "pep_human_cterm_max_internal": ("pep_human_cterm_max_internal", "pepsickle"),
        "netcleave_i": ("netcleave_i",),
        "tap_k0": ("tap_k0",),
        "tap_max_k0_4": ("tap_max_k0_4",),
        "tapsmm_max_k0_4": ("tapsmm_max_k0_4",),
        "eramer_mean_34": ("eramer_mean_34", "eramer_k3_4_mean"),
        "ctsl_tot": ("ctsl_tot",),
    }
    for key, cands in num_aliases.items():
        for col in cands:
            if col in df.columns:
                out[key] = df[col].to_numpy(np.float32)
                break
    if "pep_human_cterm" in out and "tap_max_k0_4" in out:
        out["mech_pepsickle_deeptap"] = (
            0.5 * np.clip(out["pep_human_cterm"], 0.01, 1.0)
            + 0.5 * np.clip(out["tap_max_k0_4"], 0.01, 1.0)
        ).astype(np.float32)

    # HLA-C boolean masks per model (compact bool array — saves gigabytes of string RAM!)
    al_aliases = {
        "hlac_mf_flank": ("mf_flank_best_allele",),
        "hlac_mf_noflank": ("mf_noflank_best_allele", "mf_flank_best_allele"),
        "hlac_mhcprime": ("mhcprime_best_allele", "mf_flank_best_allele"),
        "hlac_hlapollo": ("hlapollo_global_best_allele", "mf_flank_best_allele"),
        "hlac_nmp42_el": ("nmp42_el_best_allele", "mf_flank_best_allele"),
        "hlac_nmp42_ba": ("nmp42_ba_best_allele", "mf_flank_best_allele"),
        "hlac_bigmhc": ("bigmhc_el_best_allele", "mf_flank_best_allele"),
        "hlac_caphla": ("caphla_el_best_allele", "mf_flank_best_allele"),
        "hlac_mix": ("mix_best_allele", "mf_flank_best_allele"),
        "hlac_stab": ("stab_best_allele", "mf_flank_best_allele"),
    }
    for key, cands in al_aliases.items():
        for col in cands:
            if col in df.columns:
                out[key] = df[col].astype(str).str.contains("HLA-C", regex=False).to_numpy(bool)
                break
    return out


def lw(d: dict[str, np.ndarray], key: str = "hlac_mf_flank", w_c: float = 0.50) -> np.ndarray:
    return np.where(d[key], w_c, 1.0)


def main() -> None:
    t0 = time.perf_counter()
    print("=== LOADING 100% FULL-PROTEOME BENCHMARK (ALL 6 CELL LINES, ZERO 300-GENE SUBSETS!) ===", flush=True)

    # Load orfdata 0.85.1 SimpleTE v3 gene map
    te_df = pd.read_parquet(TE_CACHE)
    canon = te_df[te_df["is_canon"] == 1].drop_duplicates("gene_id").copy()
    med_sh = float(canon["simple_te_human"].median())
    med_sj = float(canon["simple_te_joint"].median())
    med_rb = float(canon["tx_ribonn_mean_te"].median())
    map_sh = dict(zip(canon["gene_id"].astype(str), (canon["simple_te_human"] - med_sh).fillna(0.0)))
    map_sj = dict(zip(canon["gene_id"].astype(str), (canon["simple_te_joint"] - med_sj).fillna(0.0)))
    map_rb = dict(zip(canon["gene_id"].astype(str), (canon["tx_ribonn_mean_te"] - med_rb).fillna(0.0)))
    g_meta = pd.read_parquet(SC / "proteome_abundance_data" / "modal_inputs" / "genes_19745_full.parquet", columns=["gene_id", "gene_symbol"])
    sym_to_gid = dict(zip(g_meta["gene_symbol"].astype(str), g_meta["gene_id"].astype(str)))

    ref_big_nut = pd.read_parquet(NUT_SCORED_SMALL / "ref_10k_bigmhc_sorted.parquet")
    ref_cap_nut = pd.read_parquet(NUT_SCORED_SMALL / "ref_10k_caphla_sorted.parquet")
    ref_big_ch = pd.read_parquet(COLO_CACHE / "ref_10k_bigmhc_sorted.parquet")
    ref_cap_ch = pd.read_parquet(COLO_CACHE / "ref_10k_caphla_sorted.parquet")

    # 1. Stage 1 Full-Proteome NUT Carcinoma (ALL 4 LINES, 18,060 genes, 7.42M peptide-cell rows!)
    nut_union_proc = pd.read_parquet(NUT_CACHE / "nut_union_processing.parquet").drop_duplicates("peptide")
    nut_union_tap = pd.read_parquet(NUT_CACHE / "nut_union_deeptap.parquet").drop_duplicates("peptide")
    nut_fp: dict[str, dict[str, np.ndarray]] = {}
    nut_cta: dict[str, dict[str, np.ndarray]] = {}
    nut_prm_parts = []
    cohort_stats = {"stage1_nut_full": {}, "stage2_ch_full": {}}

    for c in NUT_CELLS:
        ck = c.replace("-", "_")
        df = pd.read_parquet(NUT_CACHE / f"{ck}_full_noncta_base.parquet")
        for suf in ("mhcprime", "caphla", "bigmhc", "nmp42", "hlapollo"):
            df = df.merge(pd.read_parquet(NUT_CACHE / f"{ck}_{suf}.parquet").drop_duplicates("peptide"), on="peptide", how="left")
        df = df.merge(nut_union_tap, on="peptide", how="left")
        df = df.merge(nut_union_proc, on="peptide", how="left")
        df["bigmhc_smooth_pct"] = apply_smooth_ref_pct(df, "bigmhc_el", "bigmhc_el_best_allele", ref_big_nut)
        df["caphla_smooth_pct"] = apply_smooth_ref_pct(df, "caphla_el", "caphla_el_best_allele", ref_cap_nut)
        cohort_stats["stage1_nut_full"][c] = {
            "n_tierB": int(len(df)), "n_genes": int(df["primary_gene"].nunique()),
            "n_astral_ms": int(df["is_ms_msb"].sum()), "n_biognosys_ms": int(df["is_ms_bgs"].sum()),
        }
        print(f"  [Stage 1 Full NUT {c:6s}] {len(df):,} peps | {df['primary_gene'].nunique():,} genes | Astral={int(df['is_ms_msb'].sum()):,} | Biognosys={int(df['is_ms_bgs'].sum()):,}", flush=True)
        nut_fp[c] = pack_cohort(df, map_sh, map_sj, map_rb, sym_to_gid, False)
        del df
        gc.collect()

        # NUT CTAs + PRM (all 488 CTAs/NUTM1 & all 40 PRM copy-number measurements!)
        dc = pd.read_parquet(NUT_SCORED_SMALL / f"{ck}_cta_tierB_base.parquet")
        dp = pd.read_parquet(NUT_SCORED_SMALL / f"{ck}_prm_base.parquet")
        for suf in ("mhcprime", "nmp42", "bigmhc", "caphla", "deeptap", "processing"):
            sdf = pd.read_parquet(NUT_SCORED_SMALL / f"{ck}_{suf}.parquet").drop_duplicates("peptide")
            dc = dc.merge(sdf, on="peptide", how="left")
            dp = dp.merge(sdf, on="peptide", how="left")
        for dt, ap_s in ((dc, "cta"), (dp, "prm")):
            dt["bigmhc_smooth_pct"] = apply_smooth_ref_pct(dt, "bigmhc_el", "bigmhc_el_best_allele", ref_big_nut)
            dt["caphla_smooth_pct"] = apply_smooth_ref_pct(dt, "caphla_el", "caphla_el_best_allele", ref_cap_nut)
            ap = pd.read_parquet(AP_SMALL_DIR / f"{ck}_{ap_s}_hlapollo.parquet")
            for col in ap.columns:
                if col != "peptide":
                    dt[col] = ap[col].to_numpy()
        nut_cta[c] = pack_cohort(dc, map_sh, map_sj, map_rb, sym_to_gid, False)
        nut_prm_parts.append(dp.assign(cell=c))
    del nut_union_proc, nut_union_tap
    gc.collect()
    prm_all = pack_cohort(pd.concat(nut_prm_parts, ignore_index=True), map_sh, map_sj, map_rb, sym_to_gid, False)

    # 2. Stage 2A Blind Full-Proteome COLO829 & HCC1395 (ALL 17,422 + 17,279 genes = 3.58M peptides, 35,717 MS hits!)
    ch_fp: dict[str, dict[str, np.ndarray]] = {}
    for cell in CH_CELLS:
        df = pd.read_parquet(COLO_CACHE / f"{cell}_full_noncta_base.parquet")
        for suf in ("mhcprime", "caphla", "bigmhc", "nmp42", "deeptap", "processing", "hlapollo"):
            df = df.merge(pd.read_parquet(COLO_CACHE / f"{cell}_{suf}.parquet").drop_duplicates("peptide"), on="peptide", how="left")
        df["bigmhc_smooth_pct"] = apply_smooth_ref_pct(df, "bigmhc_el", "bigmhc_el_best_allele", ref_big_ch)
        df["caphla_smooth_pct"] = apply_smooth_ref_pct(df, "caphla_el", "caphla_el_best_allele", ref_cap_ch)
        cohort_stats["stage2_ch_full"][cell] = {
            "n_tierB": int(len(df)), "n_genes": int(df["primary_gene"].nunique()), "n_ms": int(df["is_ms_hit"].sum()),
        }
        print(f"  [Stage 2 Full {cell:7s}] {len(df):,} peps | {df['primary_gene'].nunique():,} genes | MS={int(df['is_ms_hit'].sum()):,}", flush=True)
        ch_fp[cell] = pack_cohort(df, map_sh, map_sj, map_rb, sym_to_gid, False)
        del df
        gc.collect()

    # 3. Stage 2B (All 487 Curated CTAs) & Stage 2C (All 1,362 Somatic Mutations)
    cohorts = load_all_cohorts()
    cc_df, ch_df, mc_df, mh_df = cohorts["cc"].copy(), cohorts["ch"].copy(), cohorts["mc"].copy(), cohorts["mh"].copy()
    yc, yh, amc, amh = cohorts["yc"], cohorts["yh"], cohorts["amc"], cohorts["amh"]
    for dt, ap_name in ((cc_df, "COLO829_cta"), (ch_df, "HCC1395_cta"), (mc_df, "COLO829_somatic"), (mh_df, "HCC1395_somatic")):
        ap = pd.read_parquet(AP_SMALL_DIR / f"{ap_name}_hlapollo.parquet")
        for col in ap.columns:
            if col != "peptide":
                dt[col] = ap[col].to_numpy()
        b_al = "bigmhc_el_best_allele" if "bigmhc_el_best_allele" in dt.columns else "mf_flank_best_allele"
        c_al = "caphla_el_best_allele" if "caphla_el_best_allele" in dt.columns else "mf_flank_best_allele"
        dt["bigmhc_smooth_pct"] = apply_smooth_ref_pct(dt, "bigmhc_el", b_al, ref_big_ch)
        dt["caphla_smooth_pct"] = apply_smooth_ref_pct(dt, "caphla_el", c_al, ref_cap_ch)
    cta_c = pack_cohort(cc_df, map_sh, map_sj, map_rb, sym_to_gid, False, y_override=yc)
    cta_h = pack_cohort(ch_df, map_sh, map_sj, map_rb, sym_to_gid, False, y_override=yh)
    mut_c = pack_cohort(mc_df, map_sh, map_sj, map_rb, sym_to_gid, True)
    mut_h = pack_cohort(mh_df, map_sh, map_sj, map_rb, sym_to_gid, True)

    print(f"Loaded ALL 11.05M full-proteome rows across 6 cell lines + CTAs + Somatic in {time.perf_counter()-t0:.1f}s!", flush=True)

    # Evaluators (strict Stage 1 Full-Proteome NUT vs. Stage 2 Blind Full-Proteome COLO829/HCC1395 + CTAs + Somatic!)
    def eval_nut(fn) -> dict:
        m_ap = float(np.mean([ap_safe(nut_fp[c]["y_msb"], fn(nut_fp[c])) for c in NUT_CELLS]))
        b_ap = float(np.mean([ap_safe(nut_fp[c]["y_bgs"], fn(nut_fp[c])) for c in NUT_BGS_CELLS]))
        c_ap = float(np.mean([ap_safe(nut_cta[c]["y_msb"], fn(nut_cta[c])) for c in NUT_CELLS]))
        sp = fn(prm_all)
        ok = np.isfinite(sp)
        rho = float(spearmanr(sp[ok], prm_all["prm_copies"][ok])[0])
        return {
            "nut_astral_full": m_ap, "nut_biognosys_full": b_ap, "nut_cta": c_ap,
            "nut_prm_rho": rho, "nut_composite": float(np.mean([m_ap, b_ap, c_ap])),
        }

    def eval_stage2(fn, include_cta_mut: bool = True) -> dict:
        sc_c = fn(ch_fp["COLO829"])
        sc_h = fn(ch_fp["HCC1395"])
        ap_c = ap_safe(ch_fp["COLO829"]["y"], sc_c)
        ap_h = ap_safe(ch_fp["HCC1395"]["y"], sc_h)
        p500_c = prec_at_k(ch_fp["COLO829"]["y"], sc_c, 500)
        p500_h = prec_at_k(ch_fp["HCC1395"]["y"], sc_h, 500)
        p5000_c = prec_at_k(ch_fp["COLO829"]["y"], sc_c, 5000)
        p5000_h = prec_at_k(ch_fp["HCC1395"]["y"], sc_h, 5000)
        res = {
            "full_colo829": ap_c, "full_hcc1395": ap_h, "full_2line_mean": 0.5 * (ap_c + ap_h),
            "full_p500_mean": 0.5 * (p500_c + p500_h), "full_p500_colo": p500_c, "full_p500_hcc": p500_h,
            "full_p5000_mean": 0.5 * (p5000_c + p5000_h),
        }
        if include_cta_mut:
            cta_ap_c = ap_safe(cta_c["y"], fn(cta_c))
            cta_ap_h = ap_safe(cta_h["y"], fn(cta_h))
            sc_mc, sc_mh = fn(mut_c), fn(mut_h)
            gmc = np.add.reduceat(np.where(np.isfinite(sc_mc), sc_mc, 0.0)[amc.order], amc.starts)
            gmh = np.add.reduceat(np.where(np.isfinite(sc_mh), sc_mh, 0.0)[amh.order], amh.starts)
            mut_ap = float(eval_pair(gmc, amc.y_mut, gmh, amh.y_mut)["ap"])
            rk = mut_rec_all_ks(sc_mc, sc_mh, cohorts)
            res.update({
                "cta_mean": 0.5 * (cta_ap_c + cta_ap_h), "cta_colo": cta_ap_c, "cta_hcc": cta_ap_h,
                "somatic_auprc": mut_ap, "mut_t5": int(rk["mut_t5"]), "mut_t10": int(rk["mut_t10"]),
                "mut_t20": int(rk["mut_t20"]), "mut_t30": int(rk["mut_t30"]),
            })
        else:
            res.update({"cta_mean": None, "cta_colo": None, "cta_hcc": None, "somatic_auprc": None, "mut_t5": None, "mut_t10": None, "mut_t20": None, "mut_t30": None})
        return res

    def eval_cys_full(mhc_fn) -> dict:
        """Exact Cysteine relative selection rate across ALL 11.0M full-proteome rows (6 cell lines pooled)
        conditioned strictly on strong in-vitro binders (NetMHCpan 4.2 BA <= 0.50%)."""
        res = {}
        for q_lbl, q_val in (("cys_top01pct", 0.999), ("cys_top1pct", 0.99), ("cys_top5pct", 0.95)):
            ch_hit = ch_tot = nch_hit = nch_tot = 0
            for d in (*nut_fp.values(), *ch_fp.values()):
                strong = d["nmp42_ba_pct"] <= 0.50
                sc = mhc_fn(d)
                ok = np.isfinite(sc)
                thr = float(np.quantile(sc[ok], q_val))
                top = sc >= thr
                hc = d["has_C"]
                m_c = strong & hc
                m_nc = strong & (~hc)
                ch_hit += int(top[m_c].sum())
                ch_tot += int(m_c.sum())
                nch_hit += int(top[m_nc].sum())
                nch_tot += int(m_nc.sum())
            res[q_lbl] = float((ch_hit / max(ch_tot, 1)) / max(nch_hit / max(nch_tot, 1), 1e-9))
        return res

    out: dict = {"cohort_stats": cohort_stats}

    # ==================================================================
    # 0. FULL-PROTEOME LEAKAGE AUDIT (MATCHED WITHIN-(GENE, LENGTH) PURE SEQUENCE AUROC — 11.0M ROWS!)
    # ==================================================================
    print("\n=== 0. FULL-PROTEOME LEAKAGE AUDIT (MATCHED WITHIN-(GENE, LENGTH) PURE SEQUENCE AUROC) ===", flush=True)
    seq_models = [
        ("NetMHCpan 4.2 Binding Affinity",                lambda d: -d["nmp42_ba_pct"]),
        ("MHCflurry 2.5.45 Binding Affinity",             lambda d: -d["mf_aff_pct"]),
        ("NetMHCpan 4.2 Eluted Ligand",                   lambda d: -d["nmp42_el_pct"]),
        ("CapHLA Eluted Ligand (Smooth %Rank)",           lambda d: -d["caphla_pct"]),
        ("BigMHC Eluted Ligand (Smooth %Rank)",           lambda d: -d["bigmhc_pct"]),
        ("MHCflurry 2.5.45 Presentation (No-Flank)",      lambda d: -d["mf_noflank_pct"]),
        ("MHCflurry 2.5.45 Presentation (15-aa Flanks)",  lambda d: -d["mf_flank_pct"]),
        ("HLApollo With 10-aa Flanks (Academic Only)",    lambda d: -d["hlapollo_pct"]),
        ("MHCPrime Eluted Ligand (Conformer-Transformer)",lambda d: -d["mhcprime_pct"]),
        ("MHCflurry 2.5.45 Flanked + MHCPrime (50/50)",   lambda d: geomean_inv_rank([(0.5, d["mf_flank_pct"]), (0.5, d["mhcprime_pct"])])),
        ("MHCPrime + HLApollo Flanked (50/50)",           lambda d: geomean_inv_rank([(0.5, d["mhcprime_pct"]), (0.5, d["hlapollo_pct"])])),
    ]
    leak_rows = []
    for name, sfn in seq_models:
        au_a = float(np.mean([matched_gene_len_auroc(nut_fp[c]["gene_code"], nut_fp[c]["len"], nut_fp[c]["y_msb"], sfn(nut_fp[c])) for c in NUT_CELLS]))
        au_b = float(np.mean([matched_gene_len_auroc(nut_fp[c]["gene_code"], nut_fp[c]["len"], nut_fp[c]["y_bgs"], sfn(nut_fp[c])) for c in NUT_BGS_CELLS]))
        au_ch = float(np.mean([matched_gene_len_auroc(ch_fp[c]["gene_code"], ch_fp[c]["len"], ch_fp[c]["y"], sfn(ch_fp[c])) for c in CH_CELLS]))
        leak_rows.append({"name": name, "nut_astral_seq_auroc": au_a, "nut_biognosys_seq_auroc": au_b, "colo_hcc_seq_auroc": au_ch})
        print(f"  {name:50s} | Full NUT Astral={au_a:.4f} | Full NUT Biognosys={au_b:.4f} | Full COLO829/HCC1395={au_ch:.4f}", flush=True)
    out["exp0_full_proteome_leakage_audit"] = leak_rows

    # ==================================================================
    # 1. COMBINATION ALGEBRA BAKE-OFF (ALL 11.0M FULL-PROTEOME ROWS!)
    # ==================================================================
    print("\n=== 1. FULL-PROTEOME COMBINATION ALGEBRA BAKE-OFF ===", flush=True)
    rna_k = "log_te05"
    alg_rows = []
    for name, fn in [
        ("Geomean Inverse %Rank (floor=0.01) [MHCflurry + MHCPrime]",
         lambda d: lw(d) * geomean_inv_rank([(0.5, d["mf_flank_pct"]), (0.5, d["mhcprime_pct"])], 0.01) * d[rna_k]),
        ("Geomean Inverse %Rank (floor=0.005) [MHCflurry + MHCPrime]",
         lambda d: lw(d) * geomean_inv_rank([(0.5, d["mf_flank_pct"]), (0.5, d["mhcprime_pct"])], 0.005) * d[rna_k]),
        ("Geomean Inverse %Rank (floor=0.02) [MHCflurry + MHCPrime]",
         lambda d: lw(d) * geomean_inv_rank([(0.5, d["mf_flank_pct"]), (0.5, d["mhcprime_pct"])], 0.02) * d[rna_k]),
        ("Weighted Geomean (60% MHCflurry + 40% MHCPrime, floor=0.01)",
         lambda d: lw(d) * geomean_inv_rank([(0.6, d["mf_flank_pct"]), (0.4, d["mhcprime_pct"])], 0.01) * d[rna_k]),
        ("Arithmetic Mean Inverse %Rank (floor=0.01) [MHCflurry + MHCPrime]",
         lambda d: lw(d) * arith_inv_rank([(0.5, d["mf_flank_pct"]), (0.5, d["mhcprime_pct"])], 0.01) * d[rna_k]),
        ("Best-of-2: max(Inverse %Rank) / min(%Rank) [MHCflurry, MHCPrime]",
         lambda d: lw(d) * best_of_n([d["mf_flank_pct"], d["mhcprime_pct"]], 0.01) * d[rna_k]),
        ("Worst-of-2: min(Inverse %Rank) / max(%Rank) [MHCflurry, MHCPrime]",
         lambda d: lw(d) * worst_of_n([d["mf_flank_pct"], d["mhcprime_pct"]], 0.01) * d[rna_k]),
        ("Geomean Inverse %Rank (3-Model: MHCflurry + MHCPrime + HLApollo)",
         lambda d: lw(d) * geomean_inv_rank([(1/3, d["mf_flank_pct"]), (1/3, d["mhcprime_pct"]), (1/3, d["hlapollo_pct"])], 0.01) * d[rna_k]),
        ("Arithmetic Mean Inverse %Rank (3-Model: MHCflurry + MHCPrime + HLApollo)",
         lambda d: lw(d) * arith_inv_rank([(1/3, d["mf_flank_pct"]), (1/3, d["mhcprime_pct"]), (1/3, d["hlapollo_pct"])], 0.01) * d[rna_k]),
        ("Naive Average of Raw Probabilities x RNA [MHCflurry + MHCPrime]",
         lambda d: lw(d) * (0.5 * d["mf_flank_pres"] + 0.5 * d["mhcprime_score"]) * d[rna_k]),
    ]:
        nr = eval_nut(fn)
        s2 = eval_stage2(fn)
        alg_rows.append({"name": name, **nr, **s2})
        print(f"  {name:72s} | NUT={nr['nut_composite']:.4f} (A={nr['nut_astral_full']:.4f}) | Full2L={s2['full_2line_mean']:.4f} (P@500={s2['full_p500_mean']:.1f}%) | CTA={s2['cta_mean']:.4f} | Mut={s2['somatic_auprc']:.4f} ({s2['mut_t5']}/{s2['mut_t10']}/{s2['mut_t20']})", flush=True)
    out["exp1_combination_algebra"] = alg_rows

    # ==================================================================
    # 2. RAW RNA VS. TRANSLATION EFFICIENCY (orfdata SimpleTE v3 vs. RiboNN) — 100% FULL PROTEOME ON BOTH ANCHORS!
    # ==================================================================
    print("\n=== 2. FULL-PROTEOME RAW RNA VS. TRANSLATION EFFICIENCY (BOTH NETMHCPAN 4.2 BA & MHCFLURRY PRESENTATION) ===", flush=True)
    supply_specs = [
        ("Zero RNA (MHC Only)",                                          None),
        ("Zero RNA + orfdata SimpleTE (human, sequence-only)",           "log_zero_te_h"),
        ("Zero RNA + RiboNN (sequence-only)",                            "log_zero_te_rb"),
        ("Bulk Gene TPM: log2(1 + Gene TPM)",                            "log_bulk"),
        ("Peptide TPM (Paralog/Isoform Sum; alt_tpm for Somatic)",       "log_ptpm"),
        ("RNA x orfdata SimpleTE (human, alpha = 0.5)",                  "log_te05"),
        ("RNA x orfdata SimpleTE (human, alpha = 1.0)",                  "log_te10"),
        ("RNA x orfdata SimpleTE (joint human+mouse, alpha = 1.0)",      "log_joint10"),
        ("RNA x RiboNN (canonical gene, alpha = 0.5)",                   "log_rb05"),
        ("RNA x RiboNN (per-transcript sum, alpha = 1.0)",               "log_rb10"),
    ]
    te_out = {}
    for akey, alabel, mfn in [
        ("netmhcpan_ba", "NetMHCpan 4.2 Binding Affinity (Inverse %Rank, HLA-C = 0.50; Zero MS Bias)", lambda d: lw(d, "hlac_nmp42_ba") * inv_rank(d["nmp42_ba_pct"])),
        ("mhcflurry_pres", "MHCflurry 2.5.45 Presentation With 15-aa Flanks (Inverse %Rank, HLA-C = 0.50)", lambda d: lw(d, "hlac_mf_flank") * inv_rank(d["mf_flank_pct"])),
    ]:
        print(f"  -- Anchor: {alabel} --", flush=True)
        arows = []
        for sname, skey in supply_specs:
            fn = (lambda d, _m=mfn: _m(d)) if skey is None else (lambda d, _m=mfn, _s=skey: _m(d) * d[_s])
            nr = eval_nut(fn)
            s2 = eval_stage2(fn)
            arows.append({"name": sname, **nr, **s2})
            print(f"    {sname:56s} | NUT_A={nr['nut_astral_full']:.4f} | Full2L={s2['full_2line_mean']:.4f} (C={s2['full_colo829']:.4f} H={s2['full_hcc1395']:.4f}) | CTA={s2['cta_mean']:.4f} | Mut={s2['somatic_auprc']:.4f} ({s2['mut_t5']}/{s2['mut_t10']}/{s2['mut_t20']})", flush=True)
        te_out[akey] = {"label": alabel, "rows": arows}
    out["exp2_rna_vs_te_full_proteome"] = te_out

    # ==================================================================
    # 3. FIX 4 BEST BASELINES + RNA -> SWEEP ALL 13 ANTIGEN PROCESSING PREDICTORS (100% FULL PROTEOME!)
    # ==================================================================
    print("\n=== 3. FIX BEST BASELINES + RNA -> SWEEP ALL 13 ANTIGEN PROCESSING PREDICTORS (100% FULL PROTEOME) ===", flush=True)
    fixed_baselines = [
        ("netmhcpan_ba_rna",    "NetMHCpan 4.2 Binding Affinity + RNA",                    lambda d: lw(d, "hlac_nmp42_ba") * inv_rank(d["nmp42_ba_pct"]) * d[rna_k]),
        ("mhcprime_rna",        "MHCPrime Eluted Ligand + RNA (Best Flank-Blind)",         lambda d: lw(d, "hlac_mhcprime") * inv_rank(d["mhcprime_pct"]) * d[rna_k]),
        ("mhcflurry_flank_rna", "MHCflurry 2.5.45 Flanked + RNA (Best Single Flanked)",    lambda d: lw(d, "hlac_mf_flank") * inv_rank(d["mf_flank_pct"]) * d[rna_k]),
        ("mf50_prime50_rna",    "MHCflurry 2.5.45 Flanked (50%) + MHCPrime (50%) + RNA",   lambda d: lw(d, "hlac_mf_flank") * geomean_inv_rank([(0.5, d["mf_flank_pct"]), (0.5, d["mhcprime_pct"])]) * d[rna_k]),
    ]
    proc_candidates = [
        ("None (Baseline + RNA Only)",                           None,                           True,  False, True),
        ("MHCflurry 2.5.45 Processing (With 15-aa Flanks)",      "mf_flank_proc",                True,  False, True),
        ("Pepsickle Human Joint N+C Cleavage (nterm_cterm)",     "pep_human_nterm_cterm",        True,  False, True),
        ("Pepsickle Human C-Terminal Cleavage (cterm)",          "pep_human_cterm",              True,  False, True),
        ("Pepsickle Human Internal Survival (1 - max internal)", "pep_human_internal_survival",  True,  False, False),
        ("Pepsickle Human Legacy (cterm_max_internal)",          "pep_human_cterm_max_internal", True,  False, True),
        ("NetCleave_I (C-Terminal Proteasome)",                  "netcleave_i",                  True,  False, True),
        ("DeepTAP Precursor Max (0-4 aa)",                       "tap_max_k0_4",                 True,  False, True),
        ("DeepTAP Mature Peptide Only (0 aa)",                   "tap_k0",                       True,  False, True),
        ("HumanTAPSMM Precursor Max (0-4 aa)",                   "tapsmm_max_k0_4",              False, False, False),
        ("ERAMER ERAP1 Trimming (mean 3-4 aa)",                  "eramer_mean_34",               True,  False, True),
        ("MEROPS Cathepsin L C-Term Junction PWM (8-aa)",        "ctsl_tot",                     False, False, False),
        ("NRDC Internal Dibasic Absence (no [KR][KR])",          "nrdc_dibasic",                 False, True,  True),
        ("Mechanistic (50% Pepsickle C-Term + 50% DeepTAP)",     "mech_pepsickle_deeptap",       True,  False, True),
    ]
    beta_prob = (0.15, 0.25, 0.35, 0.50, 0.75, 1.00)
    beta_z = (0.05, 0.10, 0.15, 0.25)
    beta_bin = (0.15, 0.30, 0.50)

    exp3 = {}
    for bkey, blabel, bfn in fixed_baselines:
        print(f"  -- Fixed Baseline: {blabel} --", flush=True)
        # Precompute baseline vector per cohort for speed!
        b_nut = {c: bfn(nut_fp[c]) for c in NUT_CELLS}
        b_ncta = {c: bfn(nut_cta[c]) for c in NUT_CELLS}
        b_prm = bfn(prm_all)
        b_ch = {c: bfn(ch_fp[c]) for c in CH_CELLS}
        b_cc, b_ch_cta = bfn(cta_c), bfn(cta_h)
        b_mc, b_mh = bfn(mut_c), bfn(mut_h)

        def eval_nut_mult(pcol, ip, b, iv):
            m_ap = float(np.mean([ap_safe(nut_fp[c]["y_msb"], b_nut[c] * proc_factor_arr(nut_fp[c].get(pcol), ip, b, iv)) for c in NUT_CELLS]))
            b_ap = float(np.mean([ap_safe(nut_fp[c]["y_bgs"], b_nut[c] * proc_factor_arr(nut_fp[c].get(pcol), ip, b, iv)) for c in NUT_BGS_CELLS]))
            c_ap = float(np.mean([ap_safe(nut_cta[c]["y_msb"], b_ncta[c] * proc_factor_arr(nut_cta[c].get(pcol), ip, b, iv)) for c in NUT_CELLS]))
            sp = b_prm * proc_factor_arr(prm_all.get(pcol), ip, b, iv)
            ok = np.isfinite(sp)
            rho = float(spearmanr(sp[ok], prm_all["prm_copies"][ok])[0])
            return {"nut_astral_full": m_ap, "nut_biognosys_full": b_ap, "nut_cta": c_ap, "nut_prm_rho": rho, "nut_composite": float(np.mean([m_ap, b_ap, c_ap]))}

        def eval_s2_mult(pcol, ip, b, iv, univ):
            sc_c = b_ch["COLO829"] * proc_factor_arr(ch_fp["COLO829"].get(pcol), ip, b, iv)
            sc_h = b_ch["HCC1395"] * proc_factor_arr(ch_fp["HCC1395"].get(pcol), ip, b, iv)
            ap_c, ap_h = ap_safe(ch_fp["COLO829"]["y"], sc_c), ap_safe(ch_fp["HCC1395"]["y"], sc_h)
            p500_c, p500_h = prec_at_k(ch_fp["COLO829"]["y"], sc_c, 500), prec_at_k(ch_fp["HCC1395"]["y"], sc_h, 500)
            p5000_c, p5000_h = prec_at_k(ch_fp["COLO829"]["y"], sc_c, 5000), prec_at_k(ch_fp["HCC1395"]["y"], sc_h, 5000)
            res = {"full_colo829": ap_c, "full_hcc1395": ap_h, "full_2line_mean": 0.5 * (ap_c + ap_h),
                   "full_p500_mean": 0.5 * (p500_c + p500_h), "full_p500_colo": p500_c, "full_p500_hcc": p500_h,
                   "full_p5000_mean": 0.5 * (p5000_c + p5000_h)}
            if univ:
                cc_s = b_cc * proc_factor_arr(cta_c.get(pcol), ip, b, iv)
                ch_s = b_ch_cta * proc_factor_arr(cta_h.get(pcol), ip, b, iv)
                mc_s = b_mc * proc_factor_arr(mut_c.get(pcol), ip, b, iv)
                mh_s = b_mh * proc_factor_arr(mut_h.get(pcol), ip, b, iv)
                gmc = np.add.reduceat(np.where(np.isfinite(mc_s), mc_s, 0.0)[amc.order], amc.starts)
                gmh = np.add.reduceat(np.where(np.isfinite(mh_s), mh_s, 0.0)[amh.order], amh.starts)
                rk = mut_rec_all_ks(mc_s, mh_s, cohorts)
                res.update({
                    "cta_mean": 0.5 * (ap_safe(cta_c["y"], cc_s) + ap_safe(cta_h["y"], ch_s)),
                    "somatic_auprc": float(eval_pair(gmc, amc.y_mut, gmh, amh.y_mut)["ap"]),
                    "mut_t5": int(rk["mut_t5"]), "mut_t10": int(rk["mut_t10"]), "mut_t20": int(rk["mut_t20"]),
                })
            else:
                res.update({"cta_mean": None, "somatic_auprc": None, "mut_t5": None, "mut_t10": None, "mut_t20": None})
            return res

        base_nut = eval_nut_mult(None, True, 0.0, False)
        base_s2 = eval_s2_mult(None, True, 0.0, False, True)
        rows = [{"name": proc_candidates[0][0], "col": None, "selected_beta": 0.0, "universal": True, **base_nut, **base_s2, "delta_nut_comp": 0.0}]
        print(f"    {proc_candidates[0][0]:50s} | b=0.00 | NUT={base_nut['nut_composite']:.4f} | Full2L={base_s2['full_2line_mean']:.4f} (P@500={base_s2['full_p500_mean']:.1f}%) | CTA={base_s2['cta_mean']:.4f} | Mut={base_s2['somatic_auprc']:.4f}", flush=True)

        for pname, pcol, ip, iv, univ in proc_candidates[1:]:
            grid = beta_bin if iv else (beta_prob if ip else beta_z)
            best_b, best_n = 0.0, base_nut
            for b in grid:
                r = eval_nut_mult(pcol, ip, b, iv)
                if r["nut_composite"] > best_n["nut_composite"]:
                    best_b, best_n = b, r
            b_eval = best_b if best_b > 0.0 else grid[0]
            nr = best_n if best_b > 0.0 else eval_nut_mult(pcol, ip, b_eval, iv)
            s2 = eval_s2_mult(pcol, ip, b_eval, iv, univ)
            dc = nr["nut_composite"] - base_nut["nut_composite"]
            rows.append({"name": pname, "col": pcol, "selected_beta": b_eval, "universal": univ, **nr, **s2, "delta_nut_comp": dc})
            cs = f"{s2['cta_mean']:.4f}" if s2["cta_mean"] is not None else "n/a   "
            ms = f"{s2['somatic_auprc']:.4f} ({s2['mut_t5']}/{s2['mut_t10']}/{s2['mut_t20']})" if s2["somatic_auprc"] is not None else "n/a"
            print(f"    {pname:50s} | b={b_eval:.2f} | NUT={nr['nut_composite']:.4f} ({dc:+.4f}) | Full2L={s2['full_2line_mean']:.4f} (P@500={s2['full_p500_mean']:.1f}%) | CTA={cs} | Mut={ms}", flush=True)
        exp3[bkey] = {"label": blabel, "rows": rows}
    out["exp3_fixed_baseline_plus_processing"] = exp3

    # ==================================================================
    # 4. ALL 9 UNIVERSAL pMHC MODELS x (+/- RNA) x (+/- USEFUL PROCESSING) — 100% FULL PROTEOME!
    # ==================================================================
    print("\n=== 4. ALL 9 UNIVERSAL pMHC MODELS x (+/- RNA) x (+/- USEFUL PROCESSING) [100% FULL PROTEOME] ===", flush=True)
    pmhc9 = [
        ("nmp42_ba",   "NetMHCpan 4.2 Binding Affinity",                 "nmp42_ba_pct",   "hlac_nmp42_ba"),
        ("mf_ba",      "MHCflurry 2.5.45 Binding Affinity",              "mf_aff_pct",     "hlac_mf_flank"),
        ("nmp42_el",   "NetMHCpan 4.2 Eluted Ligand",                    "nmp42_el_pct",   "hlac_nmp42_el"),
        ("caphla_el",  "CapHLA Eluted Ligand (Smooth %Rank)",            "caphla_pct",     "hlac_caphla"),
        ("bigmhc_el",  "BigMHC Eluted Ligand (Smooth %Rank)",            "bigmhc_pct",     "hlac_bigmhc"),
        ("mf_noflank", "MHCflurry 2.5.45 Presentation (No-Flank)",       "mf_noflank_pct", "hlac_mf_noflank"),
        ("mf_flank",   "MHCflurry 2.5.45 Presentation (15-aa Flanks)",   "mf_flank_pct",   "hlac_mf_flank"),
        ("mhcprime",   "MHCPrime Eluted Ligand (Conformer-Transformer)", "mhcprime_pct",   "hlac_mhcprime"),
        ("hlapollo",   "HLApollo With 10-aa Flanks (Academic Only)",     "hlapollo_pct",   "hlac_hlapollo"),
    ]
    fact_modes = [
        ("mhc_only",       "-RNA, -Processing",                      False, None,                    0.0),
        ("mhc_pepnc",      "-RNA, +Pepsickle Joint N+C (b=0.25)",    False, "pep_human_nterm_cterm", 0.25),
        ("mhc_mfproc",     "-RNA, +MHCflurry Processing (b=0.75)",   False, "mf_flank_proc",         0.75),
        ("mhc_rna",        "+RNA, -Processing",                      True,  None,                    0.0),
        ("mhc_rna_pepnc",  "+RNA, +Pepsickle Joint N+C (b=0.25)",    True,  "pep_human_nterm_cterm", 0.25),
        ("mhc_rna_mfproc", "+RNA, +MHCflurry Processing (b=0.75)",   True,  "mf_flank_proc",         0.75),
    ]
    exp4_rows = []
    for mkey, mlabel, rcol, hcol in pmhc9:
        cys_d = eval_cys_full(lambda d, _rc=rcol: inv_rank(d[_rc]))
        me = {"key": mkey, "name": mlabel, **cys_d, "modes": {}}
        for fkey, flbl, ur, pcol, bt in fact_modes:
            def _mk(_rc=rcol, _hc=hcol, _ur=ur, _pc=pcol, _bt=bt):
                def _f(d):
                    s = lw(d, _hc) * inv_rank(d[_rc])
                    if _ur:
                        s = s * d[rna_k]
                    if _pc is not None and _bt > 0:
                        s = s * proc_factor_arr(d.get(_pc), True, _bt, False)
                    return s
                return _f
            fn = _mk()
            me["modes"][fkey] = {"label": flbl, **eval_nut(fn), **eval_stage2(fn)}
        m0, mr, mrp, mrm = me["modes"]["mhc_only"], me["modes"]["mhc_rna"], me["modes"]["mhc_rna_pepnc"], me["modes"]["mhc_rna_mfproc"]
        print(
            f"  {mlabel:46s} | NUT(-/+RNA/Pep/Proc)={m0['nut_composite']:.3f}/{mr['nut_composite']:.3f}/{mrp['nut_composite']:.3f}/{mrm['nut_composite']:.3f} | "
            f"Full2L={mr['full_2line_mean']:.3f}/{mrp['full_2line_mean']:.3f}/{mrm['full_2line_mean']:.3f} | "
            f"CTA={mr['cta_mean']:.3f}/{mrp['cta_mean']:.3f}/{mrm['cta_mean']:.3f} | "
            f"Mut={mr['somatic_auprc']:.3f}/{mrp['somatic_auprc']:.3f}/{mrm['somatic_auprc']:.3f} | Cys1%={cys_d['cys_top1pct']:.2f}x",
            flush=True,
        )
        exp4_rows.append(me)
    out["exp4_pmhc_factorial_full_proteome"] = exp4_rows

    # ==================================================================
    # 5. 9 x 9 PAIRWISE pMHC SYNERGY MATRIX (100% FULL PROTEOME!)
    # ==================================================================
    print("\n=== 5. 9 x 9 PAIRWISE pMHC SYNERGY MATRIX (100% FULL PROTEOME) ===", flush=True)
    n9 = len(pmhc9)
    p_nut = np.zeros((n9, n9))
    p_fp2 = np.zeros((n9, n9))
    p_cta = np.zeros((n9, n9))
    p_mut = np.zeros((n9, n9))
    top_pairs = []
    for i in range(n9):
        for j in range(i, n9):
            ki, li, rci, hci = pmhc9[i]
            kj, lj, rcj, hcj = pmhc9[j]
            if i == j:
                fn = lambda d, _rc=rci, _hc=hci: lw(d, _hc) * inv_rank(d[_rc]) * d[rna_k]
            else:
                fn = lambda d, _r1=rci, _r2=rcj, _h1=hci: lw(d, _h1) * geomean_inv_rank([(0.5, d[_r1]), (0.5, d[_r2])]) * d[rna_k]
            nr = eval_nut(fn)
            s2 = eval_stage2(fn)
            p_nut[i, j] = p_nut[j, i] = nr["nut_composite"]
            p_fp2[i, j] = p_fp2[j, i] = s2["full_2line_mean"]
            p_cta[i, j] = p_cta[j, i] = s2["cta_mean"]
            p_mut[i, j] = p_mut[j, i] = s2["somatic_auprc"]
            if i < j:
                top_pairs.append({
                    "pair": f"{li} + {lj}", "i": ki, "j": kj,
                    "nut_composite": nr["nut_composite"], "nut_astral_full": nr["nut_astral_full"],
                    "full_2line_mean": s2["full_2line_mean"], "full_p500_mean": s2["full_p500_mean"],
                    "cta_mean": s2["cta_mean"], "somatic_auprc": s2["somatic_auprc"],
                    "mut_t5": s2["mut_t5"], "mut_t10": s2["mut_t10"], "mut_t20": s2["mut_t20"],
                })
    top_pairs.sort(key=lambda r: r["nut_composite"], reverse=True)
    for p in top_pairs[:8]:
        print(f"  {p['pair']:68s} | NUT={p['nut_composite']:.4f} | Full2L={p['full_2line_mean']:.4f} (P@500={p['full_p500_mean']:.1f}%) | CTA={p['cta_mean']:.4f} | Mut={p['somatic_auprc']:.4f}", flush=True)
    out["exp5_pairwise_synergy"] = {
        "models": [{"key": m[0], "name": m[1]} for m in pmhc9],
        "nut_composite": p_nut.tolist(), "full_2line_mean": p_fp2.tolist(),
        "cta_mean": p_cta.tolist(), "somatic_auprc": p_mut.tolist(), "top_pairs": top_pairs[:15],
    }

    # ==================================================================
    # 6. GREEDY FORWARD SELECTION STRICTLY ON FULL-PROTEOME STAGE 1 NUT -> BLIND STAGE 2 VALIDATION!
    # ==================================================================
    print("\n=== 6. GREEDY FORWARD ENSEMBLE SELECTION ON FULL-PROTEOME STAGE 1 NUT ===", flush=True)
    def run_greedy(tname: str, pool: list[tuple[str, str, str]], max_steps: int = 8) -> dict:
        bag = []
        trace = []
        for step in range(1, max_steps + 1):
            best = None
            for cand in pool:
                trial = bag + [cand]
                cnts: dict[str, int] = {}
                for k, _, _ in trial:
                    cnts[k] = cnts.get(k, 0) + 1
                cm = {k: rc for k, _, rc in trial}
                hm = {k: hc for k, hc, _ in trial}
                dom = max(cnts, key=lambda kk: cnts[kk])
                fn = lambda d, _c=cnts, _cm=cm, _dh=hm[dom]: lw(d, _dh) * geomean_inv_rank([(v / step, d[_cm[k]]) for k, v in _c.items()]) * d[rna_k]
                nr = eval_nut(fn)
                if best is None or nr["nut_composite"] > best[0]["nut_composite"]:
                    best = (nr, cand, dict(cnts), fn)
            nr_b, ch_c, cnt_b, fn_b = best
            bag.append(ch_c)
            wd = " + ".join(f"{k}:{round(100*v/step)}%" for k, v in sorted(cnt_b.items(), key=lambda kv: -kv[1]))
            s2_b = eval_stage2(fn_b)
            trace.append({"step": step, "added": ch_c[0], "weights": wd, **nr_b, **s2_b})
            print(f"  [{tname}] Step {step}: +{ch_c[0]:10s} => {wd:40s} | NUT={nr_b['nut_composite']:.4f} | Full2L={s2_b['full_2line_mean']:.4f} | CTA={s2_b['cta_mean']:.4f} | Mut={s2_b['somatic_auprc']:.4f}", flush=True)
        return {"track": tname, "trace": trace}

    pool_open = [
        ("mf_flank", "hlac_mf_flank", "mf_flank_pct"),
        ("mf_noflank", "hlac_mf_noflank", "mf_noflank_pct"),
        ("mf_ba", "hlac_mf_flank", "mf_aff_pct"),
        ("mhcprime", "hlac_mhcprime", "mhcprime_pct"),
        ("bigmhc_el", "hlac_bigmhc", "bigmhc_pct"),
        ("caphla_el", "hlac_caphla", "caphla_pct"),
    ]
    pool_acad = pool_open + [
        ("hlapollo", "hlac_hlapollo", "hlapollo_pct"),
        ("nmp42_el", "hlac_nmp42_el", "nmp42_el_pct"),
        ("nmp42_ba", "hlac_nmp42_ba", "nmp42_ba_pct"),
    ]
    pool_pan = [
        ("mf_flank", "hlac_mf_flank", "mf_flank_pct"),
        ("mf_ba", "hlac_mf_flank", "mf_aff_pct"),
        ("nmp42_el", "hlac_nmp42_el", "nmp42_el_pct"),
        ("nmp42_ba", "hlac_nmp42_ba", "nmp42_ba_pct"),
    ]
    out["exp6_greedy_tracks"] = {
        "open_source": run_greedy("Pure Open-Source", pool_open, 8),
        "academic_all": run_greedy("Academic All-9", pool_acad, 8),
        "pan_mammalian": run_greedy("Pan-Mammalian", pool_pan, 6),
    }

    # ==================================================================
    # 7. FINAL MASTER SCOREBOARD + SOFT-AND VS. SOFT-OR CYSTEINE AUDIT (ALL 11.0M ROWS!)
    # ==================================================================
    print("\n=== 7. FINAL MASTER SCOREBOARD & CYSTEINE SAFETY AUDIT (100% FULL PROTEOME!) ===", flush=True)
    # Grab NUT-selected optimal Pepsickle beta from exp3 on mf50_prime50_rna
    pep_beta = 0.25
    for r in exp3["mf50_prime50_rna"]["rows"]:
        if r["col"] == "pep_human_nterm_cterm":
            pep_beta = float(r["selected_beta"])
            break

    master_specs = [
        ("NetMHCpan 4.2 Binding Affinity + RNA (In-Vitro Baseline)",
         lambda d: lw(d, "hlac_nmp42_ba") * inv_rank(d["nmp42_ba_pct"]), rna_k),
        ("MHCflurry 2.5.45 Binding Affinity + RNA (Open-Source In-Vitro)",
         lambda d: lw(d, "hlac_mf_flank") * inv_rank(d["mf_aff_pct"]), rna_k),
        ("NetMHCpan 4.2 Eluted Ligand + RNA (Baseline)",
         lambda d: lw(d, "hlac_nmp42_el") * inv_rank(d["nmp42_el_pct"]), rna_k),
        ("BigMHC Eluted Ligand (Smooth %Rank) + RNA",
         lambda d: lw(d, "hlac_bigmhc") * inv_rank(d["bigmhc_pct"]), rna_k),
        ("CapHLA Eluted Ligand (Smooth %Rank) + RNA",
         lambda d: lw(d, "hlac_caphla") * inv_rank(d["caphla_pct"]), rna_k),
        ("MHCPrime Eluted Ligand + RNA (Flank-Blind)",
         lambda d: lw(d, "hlac_mhcprime") * inv_rank(d["mhcprime_pct"]), rna_k),
        ("MHCflurry 2.5.45 Flanked + RNA (Open-Source Solo)",
         lambda d: lw(d, "hlac_mf_flank") * inv_rank(d["mf_flank_pct"]), rna_k),
        ("HLApollo With 10-aa Flanks + RNA (Academic Solo)",
         lambda d: lw(d, "hlac_hlapollo") * inv_rank(d["hlapollo_pct"]), rna_k),
        ("MHCPrime + MHCflurry 15-aa Processing (beta=0.75) + RNA",
         lambda d: lw(d, "hlac_mhcprime") * inv_rank(d["mhcprime_pct"]) * proc_factor_arr(d.get("mf_flank_proc"), True, 0.75), rna_k),
        ("Open-Source Core: MHCflurry (50%) + MHCPrime (50%) + RNA",
         lambda d: lw(d) * geomean_inv_rank([(0.50, d["mf_flank_pct"]), (0.50, d["mhcprime_pct"])]), rna_k),
        ("Open-Source Greedy: MHCflurry (60%) + MHCPrime (40%) + RNA",
         lambda d: lw(d) * geomean_inv_rank([(0.60, d["mf_flank_pct"]), (0.40, d["mhcprime_pct"])]), rna_k),
        (f"Open-Source + Processing: MHCflurry (60%) + MHCPrime (40%) + Pepsickle N+C (beta={pep_beta:.2f})",
         lambda d, _pb=pep_beta: lw(d) * geomean_inv_rank([(0.60, d["mf_flank_pct"]), (0.40, d["mhcprime_pct"])]) * proc_factor_arr(d.get("pep_human_nterm_cterm"), True, _pb), rna_k),
        ("Open-Source Soft-OR: 90% [MHCflurry60+MHCPrime40+Pepsickle] + 10% MHCflurry BA",
         lambda d, _pb=pep_beta: lw(d) * (0.90 * geomean_inv_rank([(0.60, d["mf_flank_pct"]), (0.40, d["mhcprime_pct"])]) * proc_factor_arr(d.get("pep_human_nterm_cterm"), True, _pb) + 0.10 * inv_rank(d["mf_aff_pct"])), rna_k),
        ("Cysteine-Safe Soft-OR: 90% [MHCflurry60+MHCPrime40+Pepsickle] + 10% NetMHCpan BA",
         lambda d, _pb=pep_beta: lw(d) * (0.90 * geomean_inv_rank([(0.60, d["mf_flank_pct"]), (0.40, d["mhcprime_pct"])]) * proc_factor_arr(d.get("pep_human_nterm_cterm"), True, _pb) + 0.10 * inv_rank(d["nmp42_ba_pct"])), rna_k),
        ("Geomean Soft-AND: MHCflurry (45%) + MHCPrime (45%) + NetMHCpan BA (10%)",
         lambda d: lw(d) * geomean_inv_rank([(0.45, d["mf_flank_pct"]), (0.45, d["mhcprime_pct"]), (0.10, d["nmp42_ba_pct"])]), rna_k),
        ("Academic 3-Model + Processing: MHCflurry 50% + MHCPrime 33% + HLApollo 17% + Pepsickle",
         lambda d, _pb=pep_beta: lw(d) * geomean_inv_rank([(0.50, d["mf_flank_pct"]), (0.33, d["mhcprime_pct"]), (0.17, d["hlapollo_pct"])]) * proc_factor_arr(d.get("pep_human_nterm_cterm"), True, _pb), rna_k),
        ("Academic Soft-OR: 90% [3-Model + Pepsickle] + 10% NetMHCpan BA",
         lambda d, _pb=pep_beta: lw(d) * (0.90 * geomean_inv_rank([(0.50, d["mf_flank_pct"]), (0.33, d["mhcprime_pct"]), (0.17, d["hlapollo_pct"])]) * proc_factor_arr(d.get("pep_human_nterm_cterm"), True, _pb) + 0.10 * inv_rank(d["nmp42_ba_pct"])), rna_k),
        ("Academic 3-Model Equal: MHCflurry 33% + MHCPrime 33% + HLApollo 33% + Pepsickle",
         lambda d, _pb=pep_beta: lw(d) * geomean_inv_rank([(1/3, d["mf_flank_pct"]), (1/3, d["mhcprime_pct"]), (1/3, d["hlapollo_pct"])]) * proc_factor_arr(d.get("pep_human_nterm_cterm"), True, _pb), rna_k),
        ("Explicit Cysteine Rescue: Open-Source Core (non-C) / 50% Core + 50% NetMHCpan BA (Cys)",
         lambda d, _pb=pep_beta: lw(d) * np.where(
             d["has_C"],
             0.50 * geomean_inv_rank([(0.60, d["mf_flank_pct"]), (0.40, d["mhcprime_pct"])]) * proc_factor_arr(d.get("pep_human_nterm_cterm"), True, _pb) + 0.50 * inv_rank(d["nmp42_ba_pct"]),
             geomean_inv_rank([(0.60, d["mf_flank_pct"]), (0.40, d["mhcprime_pct"])]) * proc_factor_arr(d.get("pep_human_nterm_cterm"), True, _pb),
         ), rna_k),
        ("Pan-Mammalian Soft-OR: 90% [MHCflurry + NetMHCpan EL + Pepsickle] + 10% NetMHCpan BA",
         lambda d, _pb=pep_beta: lw(d) * (0.90 * geomean_inv_rank([(0.50, d["mf_flank_pct"]), (0.50, d["nmp42_el_pct"])]) * proc_factor_arr(d.get("pep_human_nterm_cterm"), True, _pb) + 0.10 * inv_rank(d["nmp42_ba_pct"])), "log_joint05"),
    ]
    master_rows = []
    for rname, mfn, rk_col in master_specs:
        full_fn = lambda d, _m=mfn, _r=rk_col: _m(d) * d[_r]
        nr = eval_nut(full_fn)
        s2 = eval_stage2(full_fn)
        cys_d = eval_cys_full(mfn)
        master_rows.append({"name": rname, **nr, **s2, **cys_d})
        print(
            f"  {rname[:72]:72s} | NUT={nr['nut_composite']:.4f} (A={nr['nut_astral_full']:.3f}) | "
            f"Full2L={s2['full_2line_mean']:.4f} (C={s2['full_colo829']:.3f} H={s2['full_hcc1395']:.3f} P@500={s2['full_p500_mean']:.1f}%) | "
            f"CTA={s2['cta_mean']:.4f} | Mut={s2['somatic_auprc']:.4f} ({s2['mut_t5']}/{s2['mut_t10']}/{s2['mut_t20']}) | Cys1%={cys_d['cys_top1pct']:.2f}x",
            flush=True,
        )
    out["exp7_master_recipes"] = master_rows
    out["selected_pep_beta"] = pep_beta

    # Also record MixMHCpred 2.0.2 & NetMHCstabpan 1.0 on Stage 2B CTAs & Stage 2C Somatic (scored locally)
    extra_local = []
    for ename, rcol, hcol in [
        ("MixMHCpred 2.0.2 + RNA (CTAs & Somatic)", "mix_pct", "hlac_mix"),
        ("NetMHCstabpan 1.0 + RNA (CTAs & Somatic)", "stab_pct", "hlac_stab"),
    ]:
        fn_e = lambda d, _rc=rcol, _hc=hcol: lw(d, _hc) * inv_rank(d[_rc]) * d[rna_k]
        cta_ap_c = ap_safe(cta_c["y"], fn_e(cta_c))
        cta_ap_h = ap_safe(cta_h["y"], fn_e(cta_h))
        sc_mc, sc_mh = fn_e(mut_c), fn_e(mut_h)
        gmc = np.add.reduceat(np.where(np.isfinite(sc_mc), sc_mc, 0.0)[amc.order], amc.starts)
        gmh = np.add.reduceat(np.where(np.isfinite(sc_mh), sc_mh, 0.0)[amh.order], amh.starts)
        mut_ap = float(eval_pair(gmc, amc.y_mut, gmh, amh.y_mut)["ap"])
        rk = mut_rec_all_ks(sc_mc, sc_mh, cohorts)
        extra_local.append({
            "name": ename, "cta_mean": 0.5 * (cta_ap_c + cta_ap_h), "cta_colo": cta_ap_c, "cta_hcc": cta_ap_h,
            "somatic_auprc": mut_ap, "mut_t5": int(rk["mut_t5"]), "mut_t10": int(rk["mut_t10"]), "mut_t20": int(rk["mut_t20"]),
        })
    out["exp7_extra_cta_somatic_models"] = extra_local

    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nALL DONE! Saved 100% full-proteome sweep -> {OUT_JSON} in {(time.perf_counter()-t0)/60:.2f} min!", flush=True)


if __name__ == "__main__":
    main()
