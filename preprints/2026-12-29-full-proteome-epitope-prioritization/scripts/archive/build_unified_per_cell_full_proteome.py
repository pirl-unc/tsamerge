"""Unify Non-CTA + all 487 CTAs + NUTM1 + PRM targets into ONE clean per-cell
full-proteome Parquet file for each of the 6 tumor cell lines:
  COLO829, HCC1395, TC-797, 10-15, 14169, PER403

Each `{cell}_full_proteome.parquet` in `/Users/iskander/data/epitope_bench_cache/unified_full_proteome_v1/`
contains:
  - Full Non-CTA + all 487 CTAs + NUTM1 (+ PRM targets on NUT lines) with explicit `is_cta` (0/1) flag
  - All 9 universal pMHC models (with calibrated `bigmhc_el_pct`, `caphla_el_pct`, `hlapollo_per_allele_pct`)
  - All antigen processing models joined from `all_contexts_antigen_processing.parquet`
    (including 100% `mf_noflank_proc` and `eramer_internal_k0`)
  - All RNA & translation efficiency columns (`bulk_gene_tpm`, `peptide_tpm`, `ribonn_te`,
    `protein_synthesis_ribonn`, `simple_te_human`, `simple_te_joint`, `protein_synthesis_simple_te`)
  - Clean MS & PRM columns with full spelled-out vendor names (zero ad-hoc acronyms)
"""
from __future__ import annotations

import math
import shutil
import time
from pathlib import Path

import numpy as np
import pandas as pd

CACHE = Path("/Users/iskander/data/epitope_bench_cache")
SCRATCH = Path("/Users/iskander/.gemini/antigravity-cli/brain/1ffbd476-1cb1-41af-8df4-fd509f6c08be/scratch")
OUT_DIR = CACHE / "unified_full_proteome_v1"
OUT_DIR.mkdir(parents=True, exist_ok=True)

STD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def clean_flank(series: pd.Series, side: str, n: int = 15) -> pd.Series:
    if side == "n":
        return series.fillna("").astype(str).str.strip().str.upper().str[-n:]
    return series.fillna("").astype(str).str.strip().str.upper().str[:n]


def calibrate_pct(scores: np.ndarray, alleles: np.ndarray, ref_df: pd.DataFrame) -> np.ndarray:
    out = np.full(len(scores), np.nan, dtype=np.float32)
    pooled = np.sort(ref_df.to_numpy(float).reshape(-1))
    s_arr = np.asarray(scores, dtype=float)
    a_ser = pd.Series(alleles, dtype=object).fillna("")
    for a, idx in a_ser.groupby(a_ser).groups.items():
        ref = ref_df[a].to_numpy(float) if a in ref_df.columns else pooled
        n = len(ref)
        x = s_arr[idx]
        pos = np.searchsorted(ref, x, side="left")
        pct = 100.0 * (n - pos + 0.5) / (n + 1.0)
        out[idx] = np.where(np.isfinite(x), pct, np.nan).astype(np.float32)
    return out


def fit_smooth_logit_survival(ref_logits: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, float, float]:
    s = np.sort(np.asarray(ref_logits, dtype=float))
    s = s[np.isfinite(s)]
    n = len(s)
    uniq, counts = np.unique(s, return_counts=True)
    surv = (n - np.cumsum(counts) + 0.5 * counts) / n
    y = np.log(np.clip(surv, 1e-7, 1.0 - 1e-7) / (1.0 - np.clip(surv, 1e-7, 1.0 - 1e-7)))
    mask = (surv >= 0.005) & (surv <= 0.10)
    if mask.sum() >= 8:
        slope_hi, _ = np.polyfit(uniq[mask], y[mask], 1)
        slope_hi = min(float(slope_hi), -0.05)
    else:
        slope_hi = -0.25
    idx_anc = int(np.argmin(np.abs(surv - 0.01)))
    return uniq[: idx_anc + 1], y[: idx_anc + 1], float(uniq[idx_anc]), float(y[idx_anc]), slope_hi


def eval_hlapollo_pa_pct(logits: np.ndarray, alleles: np.ndarray, models: dict) -> np.ndarray:
    out = np.full(len(logits), np.nan, dtype=np.float32)
    x_all = np.asarray(logits, dtype=float)
    a_ser = pd.Series(alleles, dtype=object).fillna("")
    for a, idx in a_ser.groupby(a_ser).groups.items():
        canon = a if str(a).startswith("HLA-") else f"HLA-{a}"
        m = models.get(canon)
        if m is None:
            continue
        xs, ys, x_anc, y_anc, slope_hi = m
        x = x_all[idx]
        y = np.interp(x, xs, ys)
        hi = x > x_anc
        y[hi] = y_anc + slope_hi * (x[hi] - x_anc)
        lo = x < xs[0]
        y[lo] = ys[0]
        surv = 1.0 / (1.0 + np.exp(-np.clip(y, -40.0, 40.0)))
        out[idx] = np.where(np.isfinite(x), surv * 100.0, np.nan).astype(np.float32)
    return out


def main():
    t0 = time.perf_counter()

    # Ensure NUT 10k ref calibration tables are permanently archived under nut_full_proteome_v1
    for fn in ("ref_10k_bigmhc_sorted.parquet", "ref_10k_caphla_sorted.parquet", "ref_10k_human_8_12mers.parquet"):
        dst = CACHE / "nut_full_proteome_v1" / fn
        if not dst.exists():
            src = SCRATCH / "nut_blind_data" / ("scored/" + fn if "sorted" in fn else fn)
            if src.exists():
                shutil.copyfile(src, dst)
                print(f"Copied {fn} -> nut_full_proteome_v1/", flush=True)

    # Load calibration tables
    ref_bm_ch = pd.read_parquet(CACHE / "colo_hcc_full_proteome_v1/ref_10k_bigmhc_sorted.parquet")
    ref_ch_ch = pd.read_parquet(CACHE / "colo_hcc_full_proteome_v1/ref_10k_caphla_sorted.parquet")
    ref_bm_nut = pd.read_parquet(CACHE / "nut_full_proteome_v1/ref_10k_bigmhc_sorted.parquet")
    ref_ch_nut = pd.read_parquet(CACHE / "nut_full_proteome_v1/ref_10k_caphla_sorted.parquet")
    ref_ap = pd.read_parquet(SCRATCH / "hlapollo_scores/hlapollo_ref2000_24alleles.parquet")
    ap_models = {}
    for a_ap, grp in ref_ap.groupby("allele"):
        canon = a_ap if str(a_ap).startswith("HLA-") else f"HLA-{a_ap}"
        ap_models[canon] = fit_smooth_logit_survival(grp["mhc_pred_0"].to_numpy(float))

    # Load gene-level SimpleTE v3 (human & joint) + RiboNN TE via Ensembl 115 gene_id
    ste_df = pd.read_parquet(CACHE / "orfdata_simple_te_v3.parquet")

    def _gid_map(col: str) -> dict[str, float]:
        c = ste_df[ste_df["is_canon"] == 1].groupby("gene_id")[col].mean().dropna()
        a = ste_df.groupby("gene_id")[col].mean().dropna()
        return c.combine_first(a).to_dict()

    gid_ste_human = _gid_map("simple_te_human")
    gid_ste_joint = _gid_map("simple_te_joint")
    gid_tx_ribonn = _gid_map("tx_ribonn_mean_te")

    # Load unified 6.12M-context antigen processing table (with 100% mf_noflank_proc + eramer_internal_k0!)
    print("Loading 6,117,643-context all_contexts_antigen_processing.parquet...", flush=True)
    proc_cols = [
        "peptide", "n_flank_15", "c_flank_15",
        "mf_noflank_proc",
        "pep_human_cterm", "pep_human_nterm_cterm", "pep_human_internal_survival", "pep_human_cterm_max_internal",
        "netcleave_i", "eramer_k3", "eramer_k4", "eramer_mean_34", "eramer_internal_k0",
        "tapsmm_k0", "tapsmm_max_k0_4", "tap_k0", "tap_max_k0_4",
        "ctsl_pep", "ctsl_cfl", "ctsl_tot",
        "erap2_p1_rk", "erap2_n1_rk", "nrdc_dibasic", "thop1_cprox",
    ]
    ap_ctx = pd.read_parquet(CACHE / "ensembl115_archive/all_contexts_antigen_processing.parquet", columns=proc_cols)
    ap_pep_fallback = ap_ctx.drop_duplicates("peptide", keep="first").drop(columns=["n_flank_15", "c_flank_15"])
    print(f"Loaded antigen processing table in {time.perf_counter()-t0:.1f}s.", flush=True)

    def attach_processing_and_te(df: pd.DataFrame) -> pd.DataFrame:
        df["n_flank_15"] = clean_flank(df["n_flank"], "n", 15)
        df["c_flank_15"] = clean_flank(df["c_flank"], "c", 15)
        drop_old = [c for c in proc_cols[3:] if c in df.columns]
        if drop_old:
            df = df.drop(columns=drop_old)
        df = df.merge(ap_ctx, on=["peptide", "n_flank_15", "c_flank_15"], how="left")
        # Fallback join by peptide only for any row whose flank wasn't an exact string match
        miss_mask = df["mf_noflank_proc"].isna()
        if miss_mask.any():
            fb = df.loc[miss_mask, ["peptide"]].merge(ap_pep_fallback, on="peptide", how="left")
            for c in proc_cols[3:]:
                df.loc[miss_mask, c] = fb[c].to_numpy()
        df = df.drop(columns=["n_flank_15", "c_flank_15"])

        # Add SimpleTE v3 (human & joint) + protein_synthesis_simple_te
        gids = df["primary_gene_id"].astype(str)
        df["simple_te_human"] = gids.map(gid_ste_human).astype(np.float32)
        df["simple_te_joint"] = gids.map(gid_ste_joint).astype(np.float32)
        if "ribonn_te" not in df.columns:
            df["ribonn_te"] = gids.map(gid_tx_ribonn).astype(np.float32)
        else:
            mapped_te = pd.to_numeric(gids.map(gid_tx_ribonn), errors="coerce").astype(np.float64)
            df["ribonn_te"] = df["ribonn_te"].astype(np.float64).fillna(mapped_te).astype(np.float32)

        ptpm = df["peptide_tpm"].fillna(0.0).to_numpy(float)
        ste_w = np.where(np.isfinite(df["simple_te_human"]), 2.0 ** df["simple_te_human"].fillna(0.0).to_numpy(float), 1.0)
        df["protein_synthesis_simple_te"] = (ptpm * ste_w).astype(np.float32)
        if "protein_synthesis_ribonn" not in df.columns:
            rib_w = np.where(np.isfinite(df["ribonn_te"]), 2.0 ** df["ribonn_te"].fillna(0.0).to_numpy(float), 1.0)
            df["protein_synthesis_ribonn"] = (ptpm * rib_w).astype(np.float32)
        else:
            miss_ps = df["protein_synthesis_ribonn"].isna()
            if miss_ps.any():
                rib_w = np.where(np.isfinite(df.loc[miss_ps, "ribonn_te"]), 2.0 ** df.loc[miss_ps, "ribonn_te"].fillna(0.0).to_numpy(float), 1.0)
                df.loc[miss_ps, "protein_synthesis_ribonn"] = (df.loc[miss_ps, "peptide_tpm"].fillna(0.0).to_numpy(float) * rib_w).astype(np.float32)
        return df

    # ------------------------------------------------------------------
    # 1. COLO829 & HCC1395 (Full Non-CTA + all 487 CTAs)
    # ------------------------------------------------------------------
    for cell in ("COLO829", "HCC1395"):
        tc = time.perf_counter()
        base = pd.read_parquet(CACHE / "colo_hcc_full_proteome_v1" / f"{cell}_full_noncta_base.parquet")
        for suf in ("mhcprime", "nmp42", "bigmhc", "caphla", "hlapollo"):
            add = pd.read_parquet(CACHE / "colo_hcc_full_proteome_v1" / f"{cell}_{suf}.parquet")
            base = base.merge(add, on="peptide", how="left")
        base["bigmhc_el_pct"] = calibrate_pct(base["bigmhc_el"].to_numpy(), base["bigmhc_el_best_allele"].to_numpy(), ref_bm_ch)
        base["caphla_el_pct"] = calibrate_pct(base["caphla_el"].to_numpy(), base["caphla_el_best_allele"].to_numpy(), ref_ch_ch)
        base["hlapollo_per_allele_pct"] = eval_hlapollo_pa_pct(base["hlapollo_logit"].to_numpy(), base["hlapollo_global_best_allele"].to_numpy(), ap_models)
        base = base.rename(columns={
            "canon_te": "ribonn_te",
            "protein_synthesis": "protein_synthesis_ribonn",
            "is_ms_hit": "is_ms_biognosys",
            "ms_log10_int": "ms_log10_int_biognosys",
        })
        base["is_cta"] = np.int8(0)
        base["in_oncoref_safe_cta"] = np.int8(0)

        # CTA table
        cta = pd.read_parquet(CACHE / "cta_somatic_prm_v1" / f"{cell}_cta_tierB_all_scores.parquet")
        cta_ap = pd.read_parquet(CACHE / "cta_somatic_prm_v1" / f"{cell}_cta_hlapollo.parquet")
        cta = cta.merge(cta_ap, on="peptide", how="left")
        cta["bigmhc_el_pct"] = calibrate_pct(cta["bigmhc_el"].to_numpy(), cta["bigmhc_el_best_allele"].to_numpy(), ref_bm_ch)
        cta["caphla_el_pct"] = calibrate_pct(cta["caphla_el"].to_numpy(), cta["caphla_el_best_allele"].to_numpy(), ref_ch_ch)
        cta_norm = pd.DataFrame({
            "peptide": cta["peptide"],
            "n_flank": cta["n_flank"],
            "c_flank": cta["c_flank"],
            "primary_gene": cta["primary_gene"],
            "primary_gene_id": cta["primary_gene_id"],
            "n_paralog_genes": cta["n_cta_genes"].astype(np.int16),
            "bulk_gene_tpm": cta["tpm"].astype(np.float32),
            "peptide_tpm": cta["tpm"].astype(np.float32),
            "ribonn_te": cta["primary_gene_id"].astype(str).map(gid_tx_ribonn).astype(np.float32),
            "is_ms_biognosys": cta["is_ms_hit"].astype(np.int8),
            "ms_log10_int_biognosys": np.where(cta["ms_intensity"].fillna(0.0) > 0, np.log10(cta["ms_intensity"].clip(lower=1e-9)), np.nan).astype(np.float32),
            "mf_flank_pres": cta["mf_flank_pres"].astype(np.float32),
            "mf_flank_pres_pct": cta["mf_flank_pres_pct"].astype(np.float32),
            "mf_flank_aff_nm": cta["mf_aff_nm"].astype(np.float32),
            "mf_flank_aff_pct": cta["mf_aff_pct"].astype(np.float32),
            "mf_flank_proc": cta["mf_flank_proc"].astype(np.float32),
            "mf_flank_best_allele": cta["mf_flank_best_allele"],
            "mf_noflank_pres": cta["mf_pres"].astype(np.float32),
            "mf_noflank_pres_pct": cta["mf_pres_pct"].astype(np.float32),
            "mf_noflank_best_allele": cta["mf_noflank_best_allele"],
            "mhcprime_score": cta["mhcprime_score"].astype(np.float32),
            "mhcprime_pct": cta["mhcprime_pct"].astype(np.float32),
            "mhcprime_best_allele": cta["mhcprime_best_allele"],
            "nmp42_el": cta["nmp42_el_score"].astype(np.float32),
            "nmp42_el_pct": cta["nmp42_el_pct"].astype(np.float32),
            "nmp42_el_best_allele": cta["nmp42_el_best_allele"],
            "nmp42_ba_nm": cta["nmp42_ba_nm"].astype(np.float32),
            "nmp42_ba_pct": cta["nmp42_ba_pct"].astype(np.float32),
            "nmp42_ba_best_allele": cta["nmp42_ba_best_allele"],
            "bigmhc_el": cta["bigmhc_el"].astype(np.float32),
            "bigmhc_el_pct": cta["bigmhc_el_pct"].astype(np.float32),
            "bigmhc_el_best_allele": cta["bigmhc_el_best_allele"],
            "caphla_el": cta["caphla_el"].astype(np.float32),
            "caphla_el_pct": cta["caphla_el_pct"].astype(np.float32),
            "caphla_el_best_allele": cta["caphla_el_best_allele"],
            "caphla_ba_nm": cta["caphla_ba_nm"].astype(np.float32),
            "hlapollo_global_pct": cta["hlapollo_global_pct"].astype(np.float32),
            "hlapollo_logit": cta["hlapollo_logit"].astype(np.float32),
            "hlapollo_global_best_allele": cta["hlapollo_global_best_allele"],
            "hlapollo_per_allele_pct": cta["hlapollo_per_allele_pct"].astype(np.float32),
            "is_cta": np.int8(1),
            "in_oncoref_safe_cta": cta["in_oncoref_safe_cta"].fillna(0).astype(np.int8),
        })
        # Deduplicate keeping CTA row if peptide appears in both (zero overlap by design, safe guard)
        full = pd.concat([base, cta_norm], ignore_index=True)
        full = full.sort_values("is_cta", ascending=False).drop_duplicates("peptide", keep="first").reset_index(drop=True)
        full["sample"] = cell
        full["length"] = full["peptide"].str.len().astype(np.int8)
        full = attach_processing_and_te(full)

        # Fill any COLO829/HCC1395 CTA peptides whose flanking context wasn't in all_contexts_antigen_processing
        # directly from the already-scored CTA table!
        miss_proc = full["mf_noflank_proc"].isna()
        if miss_proc.any():
            cta_fb_cols = {
                "mf_proc": "mf_noflank_proc",
                "pep_human_c": "pep_human_cterm",
                "pep_human_nc": "pep_human_nterm_cterm",
                "netcleave_i": "netcleave_i",
                "eramer_k3": "eramer_k3",
                "eramer_k4": "eramer_k4",
                "tap_k0": "tap_k0",
                "tap_max_k0_4": "tap_max_k0_4",
            }
            for src_c, dst_c in cta_fb_cols.items():
                if src_c in cta.columns and dst_c in full.columns:
                    cmap = dict(zip(cta["peptide"].astype(str), cta[src_c].astype(float)))
                    fill_v = full.loc[miss_proc, "peptide"].map(cmap).astype(np.float32)
                    full.loc[miss_proc, dst_c] = full.loc[miss_proc, dst_c].fillna(fill_v)
            # Recompute eramer_mean_34 where filled
            e3 = full["eramer_k3"].to_numpy(float)
            e4 = full["eramer_k4"].to_numpy(float)
            em = np.where(np.isfinite(e3) & np.isfinite(e4), 0.5 * (e3 + e4), np.where(np.isfinite(e3), e3, e4)).astype(np.float32)
            full["eramer_mean_34"] = full["eramer_mean_34"].fillna(pd.Series(em, index=full.index))

        out_p = OUT_DIR / f"{cell}_full_proteome.parquet"
        full.to_parquet(out_p, index=False)
        n_cta = int(full["is_cta"].sum())
        n_ms = int(full["is_ms_biognosys"].sum())
        n_ap_nn = int(full["mf_noflank_proc"].notna().sum())
        print(
            f"  Wrote {out_p.name}: {len(full):,} rows (Non-CTA={len(full)-n_cta:,}, CTA={n_cta:,}) | "
            f"MS={n_ms:,} | mf_noflank_proc={n_ap_nn:,}/{len(full):,} | {out_p.stat().st_size/1e6:.1f} MB ({time.perf_counter()-tc:.1f}s)",
            flush=True,
        )

    # ------------------------------------------------------------------
    # 2. NUT Carcinoma 4 Cell Lines (TC-797, 10-15, 14169, PER403)
    # ------------------------------------------------------------------
    for cell in ("TC-797", "10-15", "14169", "PER403"):
        tc = time.perf_counter()
        ck = cell.replace("-", "_")
        base = pd.read_parquet(CACHE / "nut_full_proteome_v1" / f"{ck}_full_noncta_base.parquet")
        for suf in ("mhcprime", "nmp42", "bigmhc", "caphla", "hlapollo"):
            add = pd.read_parquet(CACHE / "nut_full_proteome_v1" / f"{ck}_{suf}.parquet")
            base = base.merge(add, on="peptide", how="left")
        base["bigmhc_el_pct"] = calibrate_pct(base["bigmhc_el"].to_numpy(), base["bigmhc_el_best_allele"].to_numpy(), ref_bm_nut)
        base["caphla_el_pct"] = calibrate_pct(base["caphla_el"].to_numpy(), base["caphla_el_best_allele"].to_numpy(), ref_ch_nut)
        base["hlapollo_per_allele_pct"] = eval_hlapollo_pa_pct(base["hlapollo_logit"].to_numpy(), base["hlapollo_global_best_allele"].to_numpy(), ap_models)
        base = base.rename(columns={
            "canon_te": "ribonn_te",
            "protein_synthesis": "protein_synthesis_ribonn",
            "is_ms_msb": "is_ms_bioworks_astral",
            "is_ms_bgs": "is_ms_biognosys",
            "ms_log10_int_msb": "ms_log10_int_bioworks_astral",
            "ms_log10_int_bgs": "ms_log10_int_biognosys",
        })
        base["is_cta"] = np.int8(0)
        base["in_oncoref_safe_cta"] = np.int8(0)

        # CTA + NUTM1 table
        cta = pd.read_parquet(CACHE / "cta_somatic_prm_v1" / f"{ck}_cta_tierB_base.parquet")
        for suf in ("mhcprime", "nmp42", "bigmhc", "caphla"):
            add = pd.read_parquet(CACHE / "cta_somatic_prm_v1" / f"{ck}_{suf}.parquet")
            cta = cta.merge(add, on="peptide", how="left")
        cta_ap = pd.read_parquet(CACHE / "cta_somatic_prm_v1" / f"{ck}_cta_hlapollo.parquet")
        cta = cta.merge(cta_ap, on="peptide", how="left")
        cta["bigmhc_el_pct"] = calibrate_pct(cta["bigmhc_el"].to_numpy(), cta["bigmhc_el_best_allele"].to_numpy(), ref_bm_nut)
        cta["caphla_el_pct"] = calibrate_pct(cta["caphla_el"].to_numpy(), cta["caphla_el_best_allele"].to_numpy(), ref_ch_nut)

        cta_norm = pd.DataFrame({
            "peptide": cta["peptide"],
            "n_flank": cta["n_flank"],
            "c_flank": cta["c_flank"],
            "primary_gene": cta["primary_gene"],
            "primary_gene_id": cta["primary_gene_id"],
            "n_paralog_genes": cta["n_paralog_genes"].astype(np.int16),
            "bulk_gene_tpm": cta["gene_tpm"].astype(np.float32),
            "peptide_tpm": cta["peptide_tpm"].astype(np.float32),
            "ribonn_te": cta["canon_te"].astype(np.float32),
            "protein_synthesis_ribonn": cta["protein_synthesis_a10"].astype(np.float32),
            "is_ms_bioworks_astral": cta["is_ms_msb"].fillna(0).astype(np.int8),
            "is_ms_biognosys": cta["is_ms_bgs"].fillna(0).astype(np.int8),
            "ms_log10_int_bioworks_astral": np.where(cta["msb_int"].fillna(0.0) > 0, np.log10(cta["msb_int"].clip(lower=1e-9)), np.nan).astype(np.float32),
            "ms_log10_int_biognosys": np.where(cta["bgs_int"].fillna(0.0) > 0, np.log10(cta["bgs_int"].clip(lower=1e-9)), np.nan).astype(np.float32),
            "mf_flank_pres": cta["mf_flank_pres"].astype(np.float32),
            "mf_flank_pres_pct": cta["mf_flank_pres_pct"].astype(np.float32),
            "mf_flank_aff_nm": cta["mf_flank_aff_nm"].astype(np.float32),
            "mf_flank_aff_pct": cta["mf_flank_aff_pct"].astype(np.float32),
            "mf_flank_proc": cta["mf_flank_proc"].astype(np.float32),
            "mf_flank_best_allele": cta["mf_flank_best_allele"],
            "mf_noflank_pres": cta["mf_noflank_pres"].astype(np.float32),
            "mf_noflank_pres_pct": cta["mf_noflank_pres_pct"].astype(np.float32),
            "mf_noflank_best_allele": cta["mf_noflank_best_allele"],
            "mhcprime_score": cta["mhcprime_score"].astype(np.float32),
            "mhcprime_pct": cta["mhcprime_pct"].astype(np.float32),
            "mhcprime_best_allele": cta["mhcprime_best_allele"],
            "nmp42_el": cta["nmp42_el"].astype(np.float32),
            "nmp42_el_pct": cta["nmp42_el_pct"].astype(np.float32),
            "nmp42_el_best_allele": cta["nmp42_el_best_allele"],
            "nmp42_ba_nm": cta["nmp42_ba_nm"].astype(np.float32),
            "nmp42_ba_pct": cta["nmp42_ba_pct"].astype(np.float32),
            "nmp42_ba_best_allele": cta["nmp42_ba_best_allele"],
            "bigmhc_el": cta["bigmhc_el"].astype(np.float32),
            "bigmhc_el_pct": cta["bigmhc_el_pct"].astype(np.float32),
            "bigmhc_el_best_allele": cta["bigmhc_el_best_allele"],
            "caphla_el": cta["caphla_el"].astype(np.float32),
            "caphla_el_pct": cta["caphla_el_pct"].astype(np.float32),
            "caphla_el_best_allele": cta["caphla_el_best_allele"],
            "caphla_ba_nm": cta["caphla_ba_nm"].astype(np.float32),
            "hlapollo_global_pct": cta["hlapollo_global_pct"].astype(np.float32),
            "hlapollo_logit": cta["hlapollo_logit"].astype(np.float32),
            "hlapollo_global_best_allele": cta["hlapollo_global_best_allele"],
            "hlapollo_per_allele_pct": cta["hlapollo_per_allele_pct"].astype(np.float32),
            "is_cta": np.int8(1),
            "in_oncoref_safe_cta": cta["in_oncoref_safe_cta"].fillna(0).astype(np.int8),
        })

        # PRM target absolute copy numbers (10 PRAME/NUTM1 targets per line; append any PRM rows not in CTA Tier-B)
        prm = pd.read_parquet(CACHE / "cta_somatic_prm_v1" / f"{ck}_prm_base.parquet")
        prm_map = dict(zip(prm["peptide"].astype(str), prm["copy_number_per_cell"].astype(float)))
        existing_peps = set(base["peptide"].astype(str)).union(set(cta_norm["peptide"].astype(str)))
        extra_prm = prm[~prm["peptide"].astype(str).isin(existing_peps)].copy()
        if len(extra_prm) > 0:
            for suf in ("mhcprime", "nmp42", "bigmhc", "caphla"):
                add = pd.read_parquet(CACHE / "cta_somatic_prm_v1" / f"{ck}_{suf}.parquet")
                extra_prm = extra_prm.merge(add, on="peptide", how="left")
            prm_ap = pd.read_parquet(CACHE / "cta_somatic_prm_v1" / f"{ck}_prm_hlapollo.parquet")
            extra_prm = extra_prm.merge(prm_ap, on="peptide", how="left")
            extra_prm["bigmhc_el_pct"] = calibrate_pct(extra_prm["bigmhc_el"].to_numpy(), extra_prm["bigmhc_el_best_allele"].to_numpy(), ref_bm_nut)
            extra_prm["caphla_el_pct"] = calibrate_pct(extra_prm["caphla_el"].to_numpy(), extra_prm["caphla_el_best_allele"].to_numpy(), ref_ch_nut)
            prm_norm = pd.DataFrame({
                "peptide": extra_prm["peptide"],
                "n_flank": extra_prm["n_flank"],
                "c_flank": extra_prm["c_flank"],
                "primary_gene": extra_prm["primary_gene"],
                "primary_gene_id": extra_prm["primary_gene_id"],
                "n_paralog_genes": np.int16(1),
                "bulk_gene_tpm": extra_prm["gene_tpm"].astype(np.float32),
                "peptide_tpm": extra_prm["peptide_tpm"].astype(np.float32),
                "ribonn_te": extra_prm["canon_te"].astype(np.float32),
                "protein_synthesis_ribonn": extra_prm["protein_synthesis_a10"].astype(np.float32),
                "is_ms_bioworks_astral": extra_prm["is_ms_msb"].fillna(0).astype(np.int8),
                "is_ms_biognosys": extra_prm["is_ms_bgs"].fillna(0).astype(np.int8),
                "ms_log10_int_bioworks_astral": np.where(extra_prm["msb_int"].fillna(0.0) > 0, np.log10(extra_prm["msb_int"].clip(lower=1e-9)), np.nan).astype(np.float32),
                "ms_log10_int_biognosys": np.nan,
                "mf_flank_pres": extra_prm["mf_flank_pres"].astype(np.float32),
                "mf_flank_pres_pct": extra_prm["mf_flank_pres_pct"].astype(np.float32),
                "mf_flank_aff_nm": extra_prm["mf_flank_aff_nm"].astype(np.float32),
                "mf_flank_aff_pct": extra_prm["mf_flank_aff_pct"].astype(np.float32),
                "mf_flank_proc": extra_prm["mf_flank_proc"].astype(np.float32),
                "mf_flank_best_allele": extra_prm["mf_flank_best_allele"],
                "mf_noflank_pres": extra_prm["mf_noflank_pres"].astype(np.float32),
                "mf_noflank_pres_pct": extra_prm["mf_noflank_pres_pct"].astype(np.float32),
                "mf_noflank_best_allele": extra_prm["mf_noflank_best_allele"],
                "mhcprime_score": extra_prm["mhcprime_score"].astype(np.float32),
                "mhcprime_pct": extra_prm["mhcprime_pct"].astype(np.float32),
                "mhcprime_best_allele": extra_prm["mhcprime_best_allele"],
                "nmp42_el": extra_prm["nmp42_el"].astype(np.float32),
                "nmp42_el_pct": extra_prm["nmp42_el_pct"].astype(np.float32),
                "nmp42_el_best_allele": extra_prm["nmp42_el_best_allele"],
                "nmp42_ba_nm": extra_prm["nmp42_ba_nm"].astype(np.float32),
                "nmp42_ba_pct": extra_prm["nmp42_ba_pct"].astype(np.float32),
                "nmp42_ba_best_allele": extra_prm["nmp42_ba_best_allele"],
                "bigmhc_el": extra_prm["bigmhc_el"].astype(np.float32),
                "bigmhc_el_pct": extra_prm["bigmhc_el_pct"].astype(np.float32),
                "bigmhc_el_best_allele": extra_prm["bigmhc_el_best_allele"],
                "caphla_el": extra_prm["caphla_el"].astype(np.float32),
                "caphla_el_pct": extra_prm["caphla_el_pct"].astype(np.float32),
                "caphla_el_best_allele": extra_prm["caphla_el_best_allele"],
                "caphla_ba_nm": extra_prm["caphla_ba_nm"].astype(np.float32),
                "hlapollo_global_pct": extra_prm["hlapollo_global_pct"].astype(np.float32),
                "hlapollo_logit": extra_prm["hlapollo_logit"].astype(np.float32),
                "hlapollo_global_best_allele": extra_prm["hlapollo_global_best_allele"],
                "hlapollo_per_allele_pct": extra_prm["hlapollo_per_allele_pct"].astype(np.float32),
                "is_cta": np.int8(1),
                "in_oncoref_safe_cta": np.int8(1),
            })
            full = pd.concat([base, cta_norm, prm_norm], ignore_index=True)
        else:
            full = pd.concat([base, cta_norm], ignore_index=True)
        full = full.sort_values("is_cta", ascending=False).drop_duplicates("peptide", keep="first").reset_index(drop=True)
        full["sample"] = cell
        full["length"] = full["peptide"].str.len().astype(np.int8)
        full["prm_copy_number_per_cell"] = full["peptide"].map(prm_map).astype(np.float32)
        full = attach_processing_and_te(full)

        out_p = OUT_DIR / f"{ck}_full_proteome.parquet"
        full.to_parquet(out_p, index=False)
        n_cta = int(full["is_cta"].sum())
        n_msb = int(full["is_ms_bioworks_astral"].sum())
        n_bgs = int(full["is_ms_biognosys"].sum())
        n_prm = int(full["prm_copy_number_per_cell"].notna().sum())
        n_ap_nn = int(full["mf_noflank_proc"].notna().sum())
        print(
            f"  Wrote {out_p.name}: {len(full):,} rows (Non-CTA={len(full)-n_cta:,}, CTA={n_cta:,}, PRM={n_prm}) | "
            f"Astral MS={n_msb:,}, Biognosys MS={n_bgs:,} | mf_noflank_proc={n_ap_nn:,}/{len(full):,} | "
            f"{out_p.stat().st_size/1e6:.1f} MB ({time.perf_counter()-tc:.1f}s)",
            flush=True,
        )

    print(f"\nAll 6 unified full-proteome Parquets written in {time.perf_counter()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
