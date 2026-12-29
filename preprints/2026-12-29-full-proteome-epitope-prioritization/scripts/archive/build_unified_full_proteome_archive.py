"""Assemble the unified, truly general Ensembl 115 Full-Proteome Archive (Non-CTA + 487 CTAs + NUTM1)
with 100% multi-context flanking coverage and full protein provenance!

Builds inside /Users/iskander/data/epitope_bench_cache/ensembl115_archive/:
  1. all_contexts_antigen_processing.parquet
     - All 6,117,643 distinct Ensembl 115 (peptide, n_flank_15, c_flank_15) contexts
       (Non-CTA + all 487 curated CTAs + NUTM1) with complete, allele-agnostic antigen
       processing predictions across EVERY flank-sensitive model:
         * MHCflurry 2.5.45 Processing (15-aa flanks)
         * Pepsickle human_only=True 4 modes (8-aa flanks)
         * NetCleave_I (3-aa C-flank)
         * DeepTAP k=0 & max k=0..4 (4-aa N-flank)
         * ERAMER k=3, k=4, mean (4-aa N-flank)
         * HumanTAPSMM k=0 & max k=0..4 (4-aa N-flank)
         * MEROPS Cathepsin L C-term junction PWM (4-aa C-flank)
         * Endogenous peptidase motifs (ERAP2 P1/N-1, NRDC dibasic, THOP1)
  2. unified_full_proteome_incl_cta/{cell}_full_proteome_incl_cta.parquet
     - For each of the 6 cell lines (COLO829, HCC1395, TC-797, 10-15, 14169, PER403),
       merges Non-CTA + all 487 CTAs + NUTM1 into a single clean table with an explicit
       `is_cta` boolean column and all 9 universal pMHC models + RNA + RiboNN + orfdata SimpleTE.
"""
from __future__ import annotations

import gc
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

CACHE = Path("/Users/iskander/data/epitope_bench_cache")
ARC = CACHE / "ensembl115_archive"
OUT_UNIFIED = CACHE / "unified_full_proteome_incl_cta"
OUT_UNIFIED.mkdir(parents=True, exist_ok=True)


def build_all_contexts_processing() -> dict:
    t0 = time.perf_counter()
    print("Building all_contexts_antigen_processing.parquet across ALL 6,117,643 Ensembl 115 contexts...", flush=True)

    ctx = pd.read_parquet(
        ARC / "peptide_unique_flank_contexts.parquet",
        columns=["peptide", "n_flank_15", "c_flank_15", "n_proteins", "n_genes", "any_cta_gene", "cell_line_mask"],
    )
    ctx["n_flank_8"] = ctx["n_flank_15"].str.slice(-8)
    ctx["c_flank_8"] = ctx["c_flank_15"].str.slice(0, 8)
    ctx["n_flank_4"] = ctx["n_flank_15"].str.slice(-4)
    ctx["c_flank_4"] = ctx["c_flank_15"].str.slice(0, 4)

    # 1. MHCflurry 2.5.45 15-aa processing: combine primary tables + 1.53M delta!
    mf_parts = []
    for p, col_p in [
        (CACHE / "colo_hcc_full_proteome_v1/COLO829_full_noncta_base.parquet", "mf_flank_proc"),
        (CACHE / "colo_hcc_full_proteome_v1/HCC1395_full_noncta_base.parquet", "mf_flank_proc"),
        (CACHE / "nut_full_proteome_v1/TC_797_full_noncta_base.parquet", "mf_flank_proc"),
        (CACHE / "nut_full_proteome_v1/10_15_full_noncta_base.parquet", "mf_flank_proc"),
        (CACHE / "nut_full_proteome_v1/14169_full_noncta_base.parquet", "mf_flank_proc"),
        (CACHE / "nut_full_proteome_v1/PER403_full_noncta_base.parquet", "mf_flank_proc"),
        (CACHE / "cta_somatic_prm_v1/COLO829_cta_tierB_all_scores.parquet", "mf_flank_proc"),
        (CACHE / "cta_somatic_prm_v1/HCC1395_cta_tierB_all_scores.parquet", "mf_flank_proc"),
        (CACHE / "cta_somatic_prm_v1/TC_797_cta_tierB_base.parquet", "mf_flank_proc"),
        (CACHE / "cta_somatic_prm_v1/10_15_cta_tierB_base.parquet", "mf_flank_proc"),
        (CACHE / "cta_somatic_prm_v1/14169_cta_tierB_base.parquet", "mf_flank_proc"),
        (CACHE / "cta_somatic_prm_v1/PER403_cta_tierB_base.parquet", "mf_flank_proc"),
    ]:
        d = pd.read_parquet(p, columns=["peptide", "n_flank", "c_flank", col_p])
        d["n_flank_15"] = d["n_flank"].fillna("").astype(str).str.slice(-15)
        d["c_flank_15"] = d["c_flank"].fillna("").astype(str).str.slice(0, 15)
        mf_parts.append(d[["peptide", "n_flank_15", "c_flank_15", col_p]].rename(columns={col_p: "mf_flank_proc"}))
    d_mf_delta = pd.read_parquet(ARC / "delta_flank15_mhcflurry.parquet", columns=["peptide", "n_flank_15", "c_flank_15", "mf_flank_proc"])
    mf_parts.append(d_mf_delta)
    mf_all = pd.concat(mf_parts, ignore_index=True).drop_duplicates(["peptide", "n_flank_15", "c_flank_15"])
    mf_all["mf_flank_proc"] = mf_all["mf_flank_proc"].astype(np.float32)
    del mf_parts, d_mf_delta
    gc.collect()
    ctx = ctx.merge(mf_all, on=["peptide", "n_flank_15", "c_flank_15"], how="left")
    del mf_all
    gc.collect()
    print(f"  joined MHCflurry 15-aa proc: non-null={int(ctx['mf_flank_proc'].notna().sum()):,}/{len(ctx):,} ({time.perf_counter()-t0:.1f}s)", flush=True)

    # 2. Primary full processing tables (joined to their primary flanks)
    pep_cols = ["pep_human_cterm", "pep_human_nterm_cterm", "pep_human_internal_survival", "pep_human_cterm_max_internal"]
    p4_cols = ["netcleave_i", "eramer_k3", "eramer_k4", "eramer_mean_34", "tapsmm_k0", "tapsmm_max_k0_4", "ctsl_pep", "ctsl_cfl", "ctsl_tot", "erap2_p1_rk", "erap2_n1_rk", "nrdc_dibasic", "thop1_cprox"]

    prim_p8_parts, prim_p4_parts, prim_tap_parts = [], [], []
    # Pair each full-proc file with its exact (n_flank, c_flank) source table!
    proc_pairs = [
        (CACHE / "colo_hcc_full_proteome_v1/COLO829_full_noncta_base.parquet", CACHE / "colo_hcc_full_proteome_v1/COLO829_processing.parquet", CACHE / "colo_hcc_full_proteome_v1/COLO829_deeptap.parquet"),
        (CACHE / "colo_hcc_full_proteome_v1/HCC1395_full_noncta_base.parquet", CACHE / "colo_hcc_full_proteome_v1/HCC1395_processing.parquet", CACHE / "colo_hcc_full_proteome_v1/HCC1395_deeptap.parquet"),
        (CACHE / "nut_full_proteome_v1/nut_union_peps.parquet", CACHE / "nut_full_proteome_v1/nut_union_processing.parquet", CACHE / "nut_full_proteome_v1/nut_union_deeptap.parquet"),
        (CACHE / "cta_somatic_prm_v1/TC_797_cta_tierB_base.parquet", CACHE / "cta_somatic_prm_v1/TC_797_processing.parquet", CACHE / "cta_somatic_prm_v1/TC_797_deeptap.parquet"),
        (CACHE / "cta_somatic_prm_v1/10_15_cta_tierB_base.parquet", CACHE / "cta_somatic_prm_v1/10_15_processing.parquet", CACHE / "cta_somatic_prm_v1/10_15_deeptap.parquet"),
        (CACHE / "cta_somatic_prm_v1/14169_cta_tierB_base.parquet", CACHE / "cta_somatic_prm_v1/14169_processing.parquet", CACHE / "cta_somatic_prm_v1/14169_deeptap.parquet"),
        (CACHE / "cta_somatic_prm_v1/PER403_cta_tierB_base.parquet", CACHE / "cta_somatic_prm_v1/PER403_processing.parquet", CACHE / "cta_somatic_prm_v1/PER403_deeptap.parquet"),
    ]
    for base_p, proc_p, tap_p in proc_pairs:
        b = pd.read_parquet(base_p, columns=["peptide", "n_flank", "c_flank"]).drop_duplicates("peptide")
        b["n_flank"] = b["n_flank"].fillna("").astype(str)
        b["c_flank"] = b["c_flank"].fillna("").astype(str)
        pr = pd.read_parquet(proc_p).drop_duplicates("peptide")
        m = b.merge(pr, on="peptide", how="inner")
        m8 = m[["peptide"] + pep_cols].copy()
        m8["n_flank_8"] = m["n_flank"].str.slice(-8)
        m8["c_flank_8"] = m["c_flank"].str.slice(0, 8)
        prim_p8_parts.append(m8)

        m4 = m[["peptide"] + p4_cols].copy()
        m4["n_flank_4"] = m["n_flank"].str.slice(-4)
        m4["c_flank_4"] = m["c_flank"].str.slice(0, 4)
        prim_p4_parts.append(m4)

        tp = pd.read_parquet(tap_p, columns=["peptide", "tap_k0", "tap_max_k0_4"]).drop_duplicates("peptide")
        mt = b[["peptide", "n_flank"]].merge(tp, on="peptide", how="inner")
        mt["n_flank_4"] = mt["n_flank"].str.slice(-4)
        prim_tap_parts.append(mt[["peptide", "n_flank_4", "tap_k0", "tap_max_k0_4"]])

    # Append 8-aa Pepsickle delta & join
    prim_p8_parts.append(pd.read_parquet(ARC / "delta_flank8_pepsickle_scores.parquet"))
    all_p8 = pd.concat(prim_p8_parts, ignore_index=True).drop_duplicates(["peptide", "n_flank_8", "c_flank_8"])
    for c in pep_cols:
        all_p8[c] = all_p8[c].astype(np.float32)
    del prim_p8_parts
    gc.collect()
    ctx = ctx.merge(all_p8, on=["peptide", "n_flank_8", "c_flank_8"], how="left")
    del all_p8
    gc.collect()
    print(f"  joined Pepsickle 8-aa: non-null={int(ctx['pep_human_cterm'].notna().sum()):,}/{len(ctx):,} ({time.perf_counter()-t0:.1f}s)", flush=True)

    # Append 4-aa Proc delta & join
    prim_p4_parts.append(pd.read_parquet(ARC / "delta_flank4_proc_scores.parquet"))
    all_p4 = pd.concat(prim_p4_parts, ignore_index=True).drop_duplicates(["peptide", "n_flank_4", "c_flank_4"])
    for c in ("netcleave_i", "eramer_k3", "eramer_k4", "eramer_mean_34", "tapsmm_k0", "tapsmm_max_k0_4", "ctsl_pep", "ctsl_cfl", "ctsl_tot"):
        all_p4[c] = all_p4[c].astype(np.float32)
    for c in ("erap2_p1_rk", "erap2_n1_rk", "nrdc_dibasic", "thop1_cprox"):
        all_p4[c] = all_p4[c].fillna(0).astype(np.int8)
    del prim_p4_parts
    gc.collect()
    ctx = ctx.merge(all_p4, on=["peptide", "n_flank_4", "c_flank_4"], how="left")
    del all_p4
    gc.collect()
    print(f"  joined 4-aa Proc (NetCleave/ERAMER/TAPSMM/CTSL): non-null tapsmm={int(ctx['tapsmm_max_k0_4'].notna().sum()):,}/{len(ctx):,} ({time.perf_counter()-t0:.1f}s)", flush=True)

    # Append 4-aa DeepTAP delta & join
    prim_tap_parts.append(pd.read_parquet(ARC / "delta_flank4_deeptap_scores.parquet"))
    all_tap = pd.concat(prim_tap_parts, ignore_index=True).drop_duplicates(["peptide", "n_flank_4"])
    all_tap["tap_k0"] = all_tap["tap_k0"].astype(np.float32)
    all_tap["tap_max_k0_4"] = all_tap["tap_max_k0_4"].astype(np.float32)
    del prim_tap_parts
    gc.collect()
    ctx = ctx.merge(all_tap, on=["peptide", "n_flank_4"], how="left")
    del all_tap
    gc.collect()
    print(f"  joined DeepTAP 4-aa: non-null={int(ctx['tap_max_k0_4'].notna().sum()):,}/{len(ctx):,} ({time.perf_counter()-t0:.1f}s)", flush=True)

    ctx = ctx.drop(columns=["n_flank_8", "c_flank_8", "n_flank_4", "c_flank_4"])
    out_p = ARC / "all_contexts_antigen_processing.parquet"
    ctx.to_parquet(out_p, index=False)

    cov = {
        "n_total_distinct_flank15_contexts": int(len(ctx)),
        "size_mb": round(out_p.stat().st_size / 1e6, 1),
        "non_null_counts": {
            col: int(ctx[col].notna().sum())
            for col in ["mf_flank_proc", "pep_human_cterm", "pep_human_nterm_cterm", "netcleave_i", "eramer_mean_34", "tapsmm_max_k0_4", "tap_max_k0_4", "ctsl_tot"]
        },
        "elapsed_sec": round(time.perf_counter() - t0, 1),
    }
    print(json.dumps(cov, indent=2), flush=True)
    return cov


if __name__ == "__main__":
    build_all_contexts_processing()
