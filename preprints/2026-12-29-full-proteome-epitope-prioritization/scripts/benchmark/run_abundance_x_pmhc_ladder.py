"""Complete 100% Full-Proteome Abundance x pMHC Predictor Ladder (BOTH AUPRC and AUROC!).

Crosses 7 pMHC anchors:
  0. Zero MHC (Abundance / Supply Alone)
  1. NetMHCpan 4.2 Binding Affinity (Inverse %Rank, HLA-C = 0.50)
  2. NetMHCpan 4.2 Eluted Ligand (Inverse %Rank, HLA-C = 0.50)
  3. MHCflurry 2.5.45 Binding Affinity (Inverse %Rank, HLA-C = 0.50)
  4. MHCflurry 2.5.45 Presentation No-Flank (Inverse %Rank, HLA-C = 0.50)
  5. MHCflurry 2.5.45 Presentation 15-aa Flanks (Inverse %Rank, HLA-C = 0.50)
  6. Winning Open-Source Ensemble (MHCflurry 60% + MHCPrime 40% + Pepsickle N+C)

Against ALL 13 transcript / protein abundance representations:
  1. Zero RNA (pMHC Only)
  2. Zero RNA + orfdata SimpleTE v3 (human, sequence-only)
  3. Zero RNA + RiboNN (sequence-only)
  4. Bulk Gene TPM — raw linear (1 + Gene TPM)
  5. Bulk Gene TPM — sqrt(Gene TPM) [Vaxrank-style]
  6. Bulk Gene TPM — Hill saturation Gene TPM / (Gene TPM + 5)
  7. Bulk Gene TPM — log2(1 + Gene TPM)
  8. Peptide TPM (Paralog/Coding-Isoform Sum; alt_tpm Somatic) — log2(1 + Peptide TPM)
  9. Protein Synthesis — Peptide TPM x orfdata SimpleTE v3 (human, alpha = 0.5)
 10. Protein Synthesis — Peptide TPM x orfdata SimpleTE v3 (human, alpha = 1.0)
 11. Protein Synthesis — Peptide TPM x orfdata SimpleTE v3 (joint human+mouse, alpha = 1.0)
 12. Protein Synthesis — Peptide TPM x RiboNN (canonical gene, alpha = 0.5)
 13. Protein Synthesis — Peptide TPM x RiboNN (per-transcript sum, alpha = 1.0)

Evaluated on 100% of all 6 cancer cell lines (11,007,431 full-proteome rows), all 487 CTAs,
and all 1,362 somatic mutations (BOTH AUPRC and AUROC, plus P@500 on blind full proteome!).
"""
from __future__ import annotations

import gc
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark_common import default_cache_dir, default_results_dir, eval_pair, mut_rec_all_ks

CACHE = default_cache_dir()
COLO_CACHE = CACHE / "colo_hcc_full_proteome_v1"
NUT_CACHE = CACHE / "nut_full_proteome_v1"
TE_CACHE = CACHE / "orfdata_simple_te_v3.parquet"
OUT_JSON = default_results_dir() / "abundance_x_pmhc_ladder_100pct.json"

NUT_CELLS = ("TC-797", "10-15", "14169", "PER403")
CH_CELLS = ("COLO829", "HCC1395")


def ap_auc(y: np.ndarray, s: np.ndarray) -> tuple[float, float]:
    y = np.asarray(y, dtype=np.int8)
    s = np.where(np.isfinite(s), np.asarray(s, dtype=np.float64), -1e18)
    if y.sum() == 0 or y.sum() == len(y):
        return float("nan"), float("nan")
    return float(average_precision_score(y, s)), float(roc_auc_score(y, s))


def p500(y: np.ndarray, s: np.ndarray) -> float:
    y = np.asarray(y, dtype=np.int8)
    sc = np.where(np.isfinite(s), np.asarray(s, dtype=np.float64), -1e18)
    idx = np.argpartition(-sc, min(500, len(sc) - 1))[:500]
    return float(100.0 * y[idx].mean())


def inv_rank(r: np.ndarray, floor: float = 0.01) -> np.ndarray:
    a = np.asarray(r, dtype=np.float64)
    return np.where(np.isfinite(a), 1.0 / (np.clip(a, 0.0, 100.0) + floor), np.nan)


def pack(
    df: pd.DataFrame,
    map_sh: dict[str, float],
    map_sj: dict[str, float],
    map_rb: dict[str, float],
    sym_to_gid: dict[str, str],
    is_somatic: bool = False,
    y_override: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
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

    # 13 supply vectors (float32)
    out: dict[str, np.ndarray] = {
        "s_none": np.ones(n, dtype=np.float32),
        "s_zero_te_h": np.log2(1.0 + np.power(2.0, te_h, dtype=np.float32)),
        "s_zero_te_rb": np.log2(1.0 + np.power(2.0, te_r, dtype=np.float32)),
        "s_bulk_raw": 1.0 + bulk,
        "s_bulk_sqrt": np.sqrt(bulk),
        "s_bulk_hill": bulk / (bulk + 5.0),
        "s_bulk_log2": np.log2(1.0 + bulk),
        "s_ptpm_log2": np.log2(1.0 + ptpm),
        "s_te05": np.log2(1.0 + ptpm * np.power(2.0, 0.5 * te_h, dtype=np.float32)),
        "s_te10": np.log2(1.0 + ptpm * np.power(2.0, 1.0 * te_h, dtype=np.float32)),
        "s_joint10": np.log2(1.0 + ptpm * np.power(2.0, 1.0 * te_j, dtype=np.float32)),
        "s_rb05": np.log2(1.0 + ptpm * np.power(2.0, 0.5 * te_r, dtype=np.float32)),
        "s_rb10": np.log2(1.0 + ps_rb),
    }

    if y_override is not None:
        out["y"] = np.asarray(y_override, dtype=np.int8)
    elif "is_ms_hit" in df.columns:
        out["y"] = df["is_ms_hit"].to_numpy(np.int8)
    elif "is_ms_msb" in df.columns:
        out["y"] = df["is_ms_msb"].to_numpy(np.int8)

    def get_col(cands):
        for c in cands:
            if c in df.columns:
                return df[c].to_numpy(np.float64)
        return np.full(n, np.nan, dtype=np.float64)

    def get_lw(cands):
        for c in cands:
            if c in df.columns:
                return np.where(df[c].astype(str).str.contains("HLA-C", regex=False).to_numpy(bool), 0.50, 1.0)
        return np.ones(n, dtype=np.float64)

    # Precompute all 7 pMHC anchor vectors cleanly in float32!
    r_mf_fl = get_col(("mf_flank_pres_pct",))
    r_prime = get_col(("mhcprime_pct",))
    pep_nc = np.clip(np.nan_to_num(get_col(("pep_human_nterm_cterm", "pep_human_nc")), nan=0.5), 0.05, 1.0) ** 0.15
    lw_mf = get_lw(("mf_flank_best_allele",))
    geomean_os = np.where(
        np.isfinite(r_mf_fl) & np.isfinite(r_prime),
        1.0 / np.exp(0.60 * np.log(np.clip(r_mf_fl, 0.0, 100.0) + 0.01) + 0.40 * np.log(np.clip(r_prime, 0.0, 100.0) + 0.01)),
        np.nan,
    )

    out["a_zero_mhc"] = np.ones(n, dtype=np.float32)
    out["a_nmp42_ba"] = (get_lw(("nmp42_ba_best_allele", "mf_flank_best_allele")) * inv_rank(get_col(("nmp42_ba_pct",)))).astype(np.float32)
    out["a_nmp42_el"] = (get_lw(("nmp42_el_best_allele", "mf_flank_best_allele")) * inv_rank(get_col(("nmp42_el_pct",)))).astype(np.float32)
    out["a_mf_ba"] = (lw_mf * inv_rank(get_col(("mf_flank_aff_pct", "mf_aff_pct")))).astype(np.float32)
    out["a_mf_noflank"] = (get_lw(("mf_noflank_best_allele", "mf_flank_best_allele")) * inv_rank(get_col(("mf_noflank_pres_pct", "mf_pres_pct")))).astype(np.float32)
    out["a_mf_flank"] = (lw_mf * inv_rank(r_mf_fl)).astype(np.float32)
    out["a_os_ens"] = (lw_mf * geomean_os * pep_nc).astype(np.float32)
    return out


def main() -> None:
    t0 = time.perf_counter()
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

    nut_proc = pd.read_parquet(NUT_CACHE / "nut_union_processing.parquet", columns=["peptide", "pep_human_nterm_cterm"]).drop_duplicates("peptide")
    nut_fp = {}
    for c in NUT_CELLS:
        ck = c.replace("-", "_")
        df = pd.read_parquet(NUT_CACHE / f"{ck}_full_noncta_base.parquet", columns=[
            "peptide", "primary_gene_id", "bulk_gene_tpm", "peptide_tpm", "protein_synthesis",
            "is_ms_msb", "mf_flank_pres_pct", "mf_flank_aff_pct", "mf_flank_best_allele",
            "mf_noflank_pres_pct", "mf_noflank_best_allele",
        ])
        df = df.merge(pd.read_parquet(NUT_CACHE / f"{ck}_mhcprime.parquet", columns=["peptide", "mhcprime_pct"]).drop_duplicates("peptide"), on="peptide", how="left")
        df = df.merge(pd.read_parquet(NUT_CACHE / f"{ck}_nmp42.parquet", columns=["peptide", "nmp42_el_pct", "nmp42_el_best_allele", "nmp42_ba_pct", "nmp42_ba_best_allele"]).drop_duplicates("peptide"), on="peptide", how="left")
        df = df.merge(nut_proc, on="peptide", how="left")
        nut_fp[c] = pack(df, map_sh, map_sj, map_rb, sym_to_gid, False)
        del df
        gc.collect()
    del nut_proc

    ch_fp = {}
    for cell in CH_CELLS:
        df = pd.read_parquet(COLO_CACHE / f"{cell}_full_noncta_base.parquet", columns=[
            "peptide", "primary_gene_id", "bulk_gene_tpm", "peptide_tpm", "protein_synthesis",
            "is_ms_hit", "mf_flank_pres_pct", "mf_flank_aff_pct", "mf_flank_best_allele",
            "mf_noflank_pres_pct", "mf_noflank_best_allele",
        ])
        df = df.merge(pd.read_parquet(COLO_CACHE / f"{cell}_mhcprime.parquet", columns=["peptide", "mhcprime_pct"]).drop_duplicates("peptide"), on="peptide", how="left")
        df = df.merge(pd.read_parquet(COLO_CACHE / f"{cell}_nmp42.parquet", columns=["peptide", "nmp42_el_pct", "nmp42_el_best_allele", "nmp42_ba_pct", "nmp42_ba_best_allele"]).drop_duplicates("peptide"), on="peptide", how="left")
        df = df.merge(pd.read_parquet(COLO_CACHE / f"{cell}_processing.parquet", columns=["peptide", "pep_human_nterm_cterm"]).drop_duplicates("peptide"), on="peptide", how="left")
        ch_fp[cell] = pack(df, map_sh, map_sj, map_rb, sym_to_gid, False)
        del df
        gc.collect()

    cohorts = load_all_cohorts()
    cta_c = pack(cohorts["cc"], map_sh, map_sj, map_rb, sym_to_gid, False, y_override=cohorts["yc"])
    cta_h = pack(cohorts["ch"], map_sh, map_sj, map_rb, sym_to_gid, False, y_override=cohorts["yh"])
    mut_c = pack(cohorts["mc"], map_sh, map_sj, map_rb, sym_to_gid, True)
    mut_h = pack(cohorts["mh"], map_sh, map_sj, map_rb, sym_to_gid, True)
    amc, amh = cohorts["amc"], cohorts["amh"]
    print(f"Loaded all 6 full-proteome lines + CTAs + Somatic in {time.perf_counter()-t0:.1f}s!", flush=True)

    anchors = [
        ("a_zero_mhc",   "Zero MHC (Abundance Only)"),
        ("a_nmp42_ba",   "NetMHCpan 4.2 Binding Affinity"),
        ("a_nmp42_el",   "NetMHCpan 4.2 Eluted Ligand"),
        ("a_mf_ba",      "MHCflurry 2.5.45 Binding Affinity"),
        ("a_mf_noflank", "MHCflurry 2.5.45 Presentation (No-Flank)"),
        ("a_mf_flank",   "MHCflurry 2.5.45 Presentation (15-aa Flanks)"),
        ("a_os_ens",     "Open-Source Ensemble (MHCflurry 60% + MHCPrime 40% + Pepsickle)"),
    ]
    supplies = [
        ("s_none",       "1. Zero RNA (pMHC Only)"),
        ("s_zero_te_h",  "2a. Zero RNA + orfdata SimpleTE v3 (human, sequence-only)"),
        ("s_zero_te_rb", "2b. Zero RNA + RiboNN (sequence-only)"),
        ("s_bulk_raw",   "3a. Bulk Gene TPM — Linear (1 + Gene TPM)"),
        ("s_bulk_sqrt",  "3b. Bulk Gene TPM — Square Root (sqrt Gene TPM)"),
        ("s_bulk_hill",  "3c. Bulk Gene TPM — Hill Saturation (TPM / (TPM + 5))"),
        ("s_bulk_log2",  "3d. Bulk Gene TPM — Log2 (log2(1 + Gene TPM))"),
        ("s_ptpm_log2",  "4. Peptide TPM (Paralog/Isoform Sum; alt_tpm Somatic)"),
        ("s_te05",       "5a. Peptide TPM x orfdata SimpleTE v3 (human, alpha=0.5)"),
        ("s_te10",       "5b. Peptide TPM x orfdata SimpleTE v3 (human, alpha=1.0)"),
        ("s_joint10",    "5c. Peptide TPM x orfdata SimpleTE v3 (joint human+mouse, alpha=1.0)"),
        ("s_rb05",       "6a. Peptide TPM x RiboNN (canonical gene, alpha=0.5)"),
        ("s_rb10",       "6b. Peptide TPM x RiboNN (per-transcript sum, alpha=1.0)"),
    ]

    results = {}
    for akey, alabel in anchors:
        print(f"\n==================== {alabel} ====================", flush=True)
        rows = []
        for skey, slabel in supplies:
            if akey == "a_zero_mhc" and skey == "s_none":
                continue
            nut_aps, nut_aucs = [], []
            for c in NUT_CELLS:
                ap_v, auc_v = ap_auc(nut_fp[c]["y"], nut_fp[c][akey] * nut_fp[c][skey])
                nut_aps.append(ap_v)
                nut_aucs.append(auc_v)
            sc_c = ch_fp["COLO829"][akey] * ch_fp["COLO829"][skey]
            sc_h = ch_fp["HCC1395"][akey] * ch_fp["HCC1395"][skey]
            ap_c, auc_c = ap_auc(ch_fp["COLO829"]["y"], sc_c)
            ap_h, auc_h = ap_auc(ch_fp["HCC1395"]["y"], sc_h)
            p500_m = 0.5 * (p500(ch_fp["COLO829"]["y"], sc_c) + p500(ch_fp["HCC1395"]["y"], sc_h))

            cta_ap_c, cta_auc_c = ap_auc(cta_c["y"], cta_c[akey] * cta_c[skey])
            cta_ap_h, cta_auc_h = ap_auc(cta_h["y"], cta_h[akey] * cta_h[skey])

            sc_mc = mut_c[akey] * mut_c[skey]
            sc_mh = mut_h[akey] * mut_h[skey]
            gmc = np.add.reduceat(np.where(np.isfinite(sc_mc), sc_mc, 0.0)[amc.order], amc.starts)
            gmh = np.add.reduceat(np.where(np.isfinite(sc_mh), sc_mh, 0.0)[amh.order], amh.starts)
            mut_res = eval_pair(gmc, amc.y_mut, gmh, amh.y_mut)
            rk = mut_rec_all_ks(sc_mc, sc_mh, cohorts)

            row = {
                "supply_key": skey, "supply_label": slabel,
                "nut_astral_auprc": float(np.mean(nut_aps)), "nut_astral_auroc": float(np.mean(nut_aucs)),
                "full_2line_auprc": 0.5 * (ap_c + ap_h), "full_2line_auroc": 0.5 * (auc_c + auc_h),
                "full_colo829_auprc": ap_c, "full_hcc1395_auprc": ap_h,
                "full_colo829_auroc": auc_c, "full_hcc1395_auroc": auc_h,
                "full_p500_mean": p500_m,
                "cta_auprc": 0.5 * (cta_ap_c + cta_ap_h), "cta_auroc": 0.5 * (cta_auc_c + cta_auc_h),
                "somatic_auprc": float(mut_res["ap"]), "somatic_auroc": float(mut_res["auc"]),
                "mut_t5": int(rk["mut_t5"]), "mut_t10": int(rk["mut_t10"]), "mut_t20": int(rk["mut_t20"]),
            }
            rows.append(row)
            print(
                f"  {slabel:68s} | NUT AUPRC/AUC={row['nut_astral_auprc']:.4f}/{row['nut_astral_auroc']:.4f} | "
                f"Full2L={row['full_2line_auprc']:.4f}/{row['full_2line_auroc']:.4f} (P500={p500_m:4.1f}%) | "
                f"CTA={row['cta_auprc']:.4f}/{row['cta_auroc']:.4f} | Mut={row['somatic_auprc']:.4f}/{row['somatic_auroc']:.4f} ({rk['mut_t5']}/{rk['mut_t10']}/{rk['mut_t20']})",
                flush=True,
            )
        results[akey] = {"label": alabel, "rows": rows}

    OUT_JSON.write_text(json.dumps(results, indent=2))
    print(f"\nDONE in {(time.perf_counter()-t0)/60:.2f} min -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
