"""Verify True ER Mass-Action Partition Function (using full-proteome competitor pool Z_a)
across ALL 3 Mechanistic Dogma Provenance Levels (0%-MS 20S, Epitope Proteasome, Flanked Processing)
and check HLA-A/B-gated NetMHCstabpan physical half-life on both mechanistic chains and MS ensembles.
"""
from __future__ import annotations

import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark_common import MutationAggregator, default_results_dir
from bench_mechanistic_dogma_deep import (
    STAB_DIR,
    SOMATIC,
    UNIFIED,
    attach_features,
    compute_ms_chemistry_features,
    empirical_allele_pct,
    fit_discovery_parameters,
    inv_r,
    load_aux_maps,
    locus_w,
    p500,
    sigmoid,
    zscore_within_allele,
)

OUT_JSON = default_results_dir() / "mechanistic_dogma_partition_verify.json"


def compute_proteome_partition_Z(df: pd.DataFrame) -> tuple[dict[str, float], dict[str, float]]:
    """Compute TRUE full-proteome ER competitor partition functions per HLA allele:
      - Z_mean[a] = mean_{i in a} (Supply_i / (Kd_i + 25 nM))  [normalizes allele Kd scale]
      - Z_tot[a]  = sum_{i in a}  (Supply_i / (Kd_i + 25 nM))  [true finite-MHC ER competition!]
    """
    nmp_nm = np.maximum(df["nmp42_ba_nm"].to_numpy(np.float64), 0.1)
    mf_nm = np.maximum(df["mf_flank_aff_nm"].to_numpy(np.float64), 0.1)
    cap_nm = np.maximum(df["caphla_ba_nm"].to_numpy(np.float64), 0.1)
    kd_3way = np.where(np.isfinite(mf_nm) & np.isfinite(cap_nm), (nmp_nm * mf_nm * cap_nm) ** (1.0 / 3.0), nmp_nm)
    ka = 1.0 / (kd_3way + 25.0)
    sup = np.log2(1.0 + np.maximum(df["peptide_tpm"].fillna(0.0).to_numpy(float) * np.exp(np.nan_to_num(df["ribonn_te"].to_numpy(float), nan=0.0)), 0.0))
    al = df["nmp42_ba_best_allele"].fillna("").astype(str).to_numpy()
    z_mean, z_tot = {}, {}
    for a in np.unique(al):
        m = (al == a)
        tot = float(np.nansum(sup[m] * ka[m])) + 1e-6
        z_tot[a] = tot
        z_mean[a] = tot / max(int(m.sum()), 1)
    # Normalize Z_tot by median across alleles in cell so units stay O(1)
    med_tot = float(np.median(list(z_tot.values()))) if z_tot else 1.0
    z_tot_norm = {a: v / med_tot for a, v in z_tot.items()}
    return z_mean, z_tot_norm


def score_focused(
    df: pd.DataFrame,
    fitted: dict,
    z_mean_map: dict[str, float],
    z_tot_map: dict[str, float],
    *,
    is_somatic: bool = False,
) -> dict[str, np.ndarray]:
    n = len(df)
    if is_somatic:
        pep_tpm = df["alt_tpm"].fillna(0.0).to_numpy(float)
        te_rb = df["wt_gene_ribonn_te"].to_numpy(float)
        te_st = df["wt_gene_simple_te_human"].to_numpy(float)
    else:
        pep_tpm = df["peptide_tpm"].fillna(0.0).to_numpy(float)
        te_rb = df["ribonn_te"].to_numpy(float)
        te_st = df["simple_te_human"].to_numpy(float)

    nas_rb = pep_tpm * np.where(np.isfinite(te_rb), np.exp(1.0 * te_rb), 1.0)
    nas_st = pep_tpm * np.where(np.isfinite(te_st), np.exp(0.5 * te_st), 1.0)
    bj_z = df["bj_z"].to_numpy(float)
    bj_mult = np.where(np.isfinite(bj_z), np.exp(0.25 * np.clip(bj_z, -3.0, 3.0)), 1.0)

    sup_rb_bj = np.log2(1.0 + np.maximum(nas_rb * bj_mult, 0.0))
    sup_rb_bj_125 = sup_rb_bj ** 1.25
    sup_st_bj = np.log2(1.0 + np.maximum(nas_st * bj_mult, 0.0))

    al_nmp = df["nmp42_ba_best_allele"]
    al_arr = al_nmp.fillna("").astype(str).to_numpy()
    lw_nmp = locus_w(al_nmp, 1.0, 1.0, 0.50)
    lw_mf = locus_w(df["mf_flank_best_allele"], 1.0, 1.0, 0.50)
    lw_ba = 0.5 * lw_nmp + 0.5 * lw_mf
    is_hla_c = np.array([a.startswith("HLA-C") or a.startswith("C*") for a in al_arr], dtype=bool)

    nmp_nm = np.maximum(df["nmp42_ba_nm"].to_numpy(float), 0.1)
    mf_nm = np.maximum(df["mf_flank_aff_nm" if "mf_flank_aff_nm" in df.columns else "mf_aff_nm"].to_numpy(float), 0.1)
    cap_nm = np.maximum(df["caphla_ba_nm"].to_numpy(float), 0.1)
    kd_3way = np.where(np.isfinite(mf_nm) & np.isfinite(cap_nm), (nmp_nm * mf_nm * cap_nm) ** (1.0 / 3.0), nmp_nm)
    kd_dual = np.where(np.isfinite(mf_nm), np.sqrt(nmp_nm * mf_nm), nmp_nm)

    ka_3 = 1.0 / (kd_3way + 25.0)
    ka_2 = 1.0 / (kd_dual + 25.0)
    med_zm = float(np.median(list(z_mean_map.values())))
    zm_vec = np.array([z_mean_map.get(a, med_zm) for a in al_arr], dtype=np.float64)
    zt_vec = np.array([z_tot_map.get(a, 1.0) for a in al_arr], dtype=np.float64)

    part_mean_3 = ka_3 / zm_vec
    part_tot_3 = (ka_3 / zm_vec) / (zt_vec ** 0.5)  # mild total-competitor penalty
    part_tot_full_3 = ka_3 / (zm_vec * zt_vec)       # exact total-sum Z_a = sum(S / (Kd + 25))!
    part_mean_2 = ka_2 / zm_vec

    # %Rank 3-way BA for comparison
    ir_nmp_ba = inv_r(df["nmp42_ba_pct"].to_numpy(float), 0.01)
    ir_mf_ba = inv_r(df["mf_flank_aff_pct" if "mf_flank_aff_pct" in df.columns else "mf_aff_pct"].to_numpy(float), 0.01)
    ir_cap_ba = inv_r(empirical_allele_pct(cap_nm, al_nmp), 0.01)
    ir_ba_3 = np.where(np.isfinite(ir_mf_ba) & np.isfinite(ir_cap_ba), (ir_nmp_ba * ir_mf_ba * ir_cap_ba) ** (1.0 / 3.0), ir_nmp_ba)

    # Physical stability t1/2 / (t1/2 + 1.0h): all alleles vs HLA-A/B ONLY (gating out untrained HLA-C!)
    hl_same = df["netmhcstabpan_on_ba_allele_hl"].to_numpy(float)
    med_hl = float(np.nanmedian(hl_same)) if np.any(np.isfinite(hl_same)) else 0.5
    hl_s = np.where(np.isfinite(hl_same), np.maximum(hl_same, 0.01), med_hl)
    raw_sat = hl_s / (hl_s + 1.0)
    stab_all = (raw_sat / max(float(np.median(raw_sat)), 1e-9)) ** 0.50
    stab_ab_only = np.where(is_hla_c, 1.0, stab_all)  # neutral 1.0 on untrained HLA-C!

    lp = fitted["len_prior"]
    len_w = np.array([lp.get(int(L), 0.15) for L in df["length"].to_numpy(np.int32)], dtype=np.float64)

    # Antigen processing blocks (0%-MS 20S, Epitope Proteasome, Flanked MHCflurry Processing)
    _, al_codes = np.unique(al_arr, return_inverse=True)
    n_al = int(al_codes.max()) + 1 if len(al_codes) else 1
    z_tapsmm = zscore_within_allele(np.nanmax(np.column_stack([df[f"tapsmm_a02_k{k}"].to_numpy(float) for k in range(5)]), axis=1), al_codes, n_al)
    z_eram34 = zscore_within_allele(df["eramer_mean_34"].to_numpy(float), al_codes, n_al)
    z_eram0 = zscore_within_allele(df["eramer_k0"].to_numpy(float), al_codes, n_al)
    z_tap_by_k = [zscore_within_allele(df[f"tapsmm_a02_k{k}"].to_numpy(float), al_codes, n_al) for k in range(5)]
    z_er_by_k = [None] + [zscore_within_allele(df[f"eramer_k{k}"].to_numpy(float), al_codes, n_al) for k in range(1, 5)]
    nrdc_pen = np.where(df["nrdc_dibasic"].fillna(0).to_numpy(float) > 0.5, 0.70, 1.0)

    p20_c_ct = np.clip(np.nan_to_num(df["p20s_C_cterm"].to_numpy(float), nan=0.5), 0.03, 1.0)
    p20_i_ct = np.clip(np.nan_to_num(df["p20s_I_cterm"].to_numpy(float), nan=0.5), 0.03, 1.0)
    p20_mix_ct = 0.5 * p20_c_ct + 0.5 * p20_i_ct
    p20_mix_surv = 0.5 * np.clip(np.nan_to_num(df["p20s_C_int_surv_min"].to_numpy(float), nan=0.4), 0.03, 1.0) + 0.5 * np.clip(np.nan_to_num(df["p20s_I_int_surv_min"].to_numpy(float), nan=0.4), 0.03, 1.0)
    p20_mix_n0 = 0.5 * np.clip(np.nan_to_num(df["p20s_C_nterm_k0"].to_numpy(float), nan=0.5), 0.03, 1.0) + 0.5 * np.clip(np.nan_to_num(df["p20s_I_nterm_k0"].to_numpy(float), nan=0.5), 0.03, 1.0)

    pep_ct = np.clip(np.nan_to_num(df["pep_human_cterm"].to_numpy(float), nan=0.75), 0.03, 1.0)
    pep_nc = np.clip(np.nan_to_num(df["pep_human_nterm_cterm"].to_numpy(float), nan=0.40), 0.03, 1.0)
    pep_surv = np.clip(np.nan_to_num(df["pep_human_internal_survival"].to_numpy(float), nan=0.22), 0.03, 1.0)
    netclv = np.clip(np.nan_to_num(df["netcleave_i"].to_numpy(float), nan=0.63), 0.03, 1.0)
    mf_proc = np.clip(np.nan_to_num(df["mf_flank_proc"].to_numpy(float), nan=0.35), 0.02, 1.0)

    def _coupled(n_prefix: str, cterm: np.ndarray, surv: np.ndarray) -> np.ndarray:
        f = np.zeros(n, dtype=np.float64)
        for k in range(5):
            nk = df[f"{n_prefix}_k{k}"].to_numpy(float)
            p_n = np.where(np.isfinite(nk), np.clip(nk, 0.02, 1.0), 0.0)
            p_tap = sigmoid(0.5 * z_tap_by_k[k])
            p_er = np.full(n, 0.5) if k == 0 else sigmoid(0.5 * z_er_by_k[k])
            f += p_n * (p_tap ** 0.5) * (p_er ** 0.5)
        return (cterm ** 0.8) * (surv ** 0.4) * (np.maximum(f, 0.02) ** 0.5) * (sigmoid(-0.4 * z_eram0) ** 0.5) * nrdc_pen

    proc_0_coupled = _coupled("p20s_I_nterm", p20_mix_ct, p20_mix_surv)
    proc_0_hand = (p20_mix_ct ** 0.75) * (p20_mix_n0 ** 0.35) * (p20_mix_surv ** 0.35) * np.exp(0.15 * z_tapsmm - 0.15 * z_eram0) * nrdc_pen
    proc_1_coupled = _coupled("pepi_nterm", np.sqrt(pep_ct * netclv), pep_surv)
    proc_1_hand = (pep_ct ** 1.2) * (netclv ** 0.30) * (pep_surv ** 0.30) * np.exp(0.12 * z_eram34 - 0.15 * z_eram0) * nrdc_pen

    # Allele-deconfounded LC-MS chemistry (Alkylated)
    X_ms = compute_ms_chemistry_features(df["peptide"])
    ms_ast_fe = np.exp(np.clip(fitted["ms_ast"]["sc"].transform(X_ms) @ fitted["ms_ast"]["betas_fe"], -4.0, 4.0))

    # Monolithic ensembles + HLA-A/B-gated stability check
    ir_mf_fl = inv_r(df["mf_flank_pres_pct"].to_numpy(float), 0.01)
    lw_mf_fl = locus_w(df["mf_flank_best_allele"])
    ir_prime = inv_r(df["mhcprime_pct"].to_numpy(float), 0.01)
    lw_prime = locus_w(df["mhcprime_best_allele"])
    ir_ap = inv_r(df["hlapollo_global_pct"].to_numpy(float), 0.01)
    lw_ap = locus_w(df["hlapollo_global_best_allele"])

    lw_fp = np.where(np.isfinite(ir_prime), 0.60 * lw_mf_fl + 0.40 * lw_prime, lw_mf_fl)
    core_open = np.where(np.isfinite(ir_prime), (ir_mf_fl ** 0.60) * (ir_prime ** 0.40), ir_mf_fl) * (pep_nc ** 0.15)
    core_open_soft = lw_fp * (0.90 * core_open + 0.10 * ir_mf_ba)
    lw_3 = np.where(np.isfinite(ir_ap) & np.isfinite(ir_prime), 0.50 * lw_mf_fl + 0.33 * lw_prime + 0.17 * lw_ap, lw_fp)
    core_3 = np.where(np.isfinite(ir_ap) & np.isfinite(ir_prime), (ir_mf_fl ** 0.50) * (ir_prime ** 0.33) * (ir_ap ** 0.17), core_open) * (pep_nc ** 0.15)
    core_3_soft = lw_3 * (0.90 * core_3 + 0.10 * ir_nmp_ba)

    # HLA-A/B-gated stability on MHCflurry's best allele (via netmhcstabpan_hl fallback or on_ba_allele)
    return {
        # --- CHAIN 0 (100% ZERO-MS BIOCHEMICAL DOGMA) ---
        "P01 | CHAIN 0 (0% MS): %Rank 3-BA + t1/2(all) + 20S Hand Formula":
            lw_ba * ir_ba_3 * stab_all * len_w * proc_0_hand * sup_rb_bj,
        "P02 | CHAIN 0 (0% MS): Partition(Z_mean) 3-BA + t1/2(AB) + 20S Coupled":
            lw_ba * part_mean_3 * stab_ab_only * len_w * proc_0_coupled * sup_rb_bj,
        "P03 | CHAIN 0 (0% MS): Partition(Z_mean) 3-BA + t1/2(AB) + 20S Hand":
            lw_ba * part_mean_3 * stab_ab_only * len_w * proc_0_hand * sup_rb_bj,
        "P04 | CHAIN 0 (0% MS): Partition(Z_tot) 3-BA + t1/2(AB) + 20S Hand":
            lw_ba * part_tot_full_3 * stab_ab_only * len_w * proc_0_hand * sup_rb_bj,
        "P05 | CHAIN 0 (0% MS): Partition(Z_mean) 3-BA + t1/2(AB) + 20S Hand x log2^1.25":
            lw_ba * part_mean_3 * stab_ab_only * len_w * proc_0_hand * sup_rb_bj_125,

        # --- CHAIN 1 (EPITOPE PROTEASOME + BIOCHEMICAL TAP/ERAP + ZERO MS-EL pMHC) ---
        "P06 | CHAIN 1 (Epi-Prot): %Rank 3-BA + t1/2(all) + Coupled Sum":
            lw_ba * ir_ba_3 * stab_all * len_w * proc_1_coupled * sup_rb_bj,
        "P07 | CHAIN 1 (Epi-Prot): Partition(Z_mean) 3-BA + t1/2(AB) + Coupled Sum":
            lw_ba * part_mean_3 * stab_ab_only * len_w * proc_1_coupled * sup_rb_bj,
        "P08 | CHAIN 1 (Epi-Prot): Partition(Z_mean) 3-BA + t1/2(AB) + Hand Formula":
            lw_ba * part_mean_3 * stab_ab_only * len_w * proc_1_hand * sup_rb_bj,
        "P09 | CHAIN 1 (Epi-Prot): Partition(Z_tot) 3-BA + t1/2(AB) + Hand Formula":
            lw_ba * part_tot_full_3 * stab_ab_only * len_w * proc_1_hand * sup_rb_bj,
        "P10 | CHAIN 1 (Epi-Prot): Partition(Z_mean) + SimpleTE (Zero-GPU)":
            lw_ba * part_mean_3 * stab_ab_only * len_w * proc_1_hand * sup_st_bj,

        # --- CHAIN 2 (FLANKED PROCESSING + ZERO MS-EL pMHC BINDING!) ---
        "P11 | CHAIN 2 (Flanked Proc): %Rank 3-BA + t1/2(all)":
            lw_ba * ir_ba_3 * stab_all * len_w * mf_proc * sup_rb_bj,
        "P12 | CHAIN 2 (Flanked Proc): Partition(Z_mean) 3-BA + t1/2(AB) [Prot. Z_a!]":
            lw_ba * part_mean_3 * stab_ab_only * len_w * mf_proc * sup_rb_bj,
        "P13 | CHAIN 2 (Flanked Proc): Partition(Z_mean) 2-BA (No CapHLA) + t1/2(AB)":
            lw_ba * part_mean_2 * stab_ab_only * len_w * mf_proc * sup_rb_bj,
        "P14 | CHAIN 2 (Flanked Proc): Partition(Z_tot) 3-BA + t1/2(AB) [Full Sum Z_a!]":
            lw_ba * part_tot_full_3 * stab_ab_only * len_w * mf_proc * sup_rb_bj,
        "P15 | CHAIN 2 (Flanked Proc): Partition(Z_mean) 3-BA + t1/2(AB) x log2^1.25":
            lw_ba * part_mean_3 * stab_ab_only * len_w * mf_proc * sup_rb_bj_125,
        "P16 | CHAIN 2 (Flanked Proc): Partition(Z_mean) + SimpleTE (Zero-GPU)":
            lw_ba * part_mean_3 * stab_ab_only * len_w * mf_proc * sup_st_bj,
        "P17 | CHAIN 2 + Step 5 Allele-Deconfounded MS Bias (ON)":
            lw_ba * part_mean_3 * stab_ab_only * len_w * mf_proc * sup_rb_bj * (ms_ast_fe ** 0.55),

        # --- ENSEMBLES + HLA-A/B-GATED STABILITY & RiboNN+BJ ---
        "P18 | Open-Source Ensemble + RiboNN + BJ (Baseline)":
            core_open_soft * sup_rb_bj,
        "P19 | Open-Source Ensemble + RiboNN + BJ + HLA-A/B-Gated t1/2 Sat":
            core_open_soft * stab_ab_only * sup_rb_bj,
        "P20 | Three-Model Ensemble + RiboNN + BJ + HLA-A/B-Gated t1/2 Sat":
            core_3_soft * stab_ab_only * sup_rb_bj,
    }


def main() -> None:
    t0 = time.perf_counter()
    bj_z, bj_pct, ccle_z, dogma_proc, plen = load_aux_maps()
    nut_dfs = {}
    for cell in ("TC_797", "10_15", "14169", "PER403"):
        df = pd.read_parquet(UNIFIED / f"{cell}_full_proteome.parquet")
        st = pd.read_parquet(STAB_DIR / f"{cell}_full_proteome_netmhcstabpan.parquet")
        nut_dfs[cell] = attach_features(df, st, dogma_proc, plen, bj_z, bj_pct, ccle_z)
    fitted = fit_discovery_parameters(nut_dfs)

    metrics: dict[str, dict[str, list[float]]] = {}
    def rec(m: str, k: str, v: float) -> None:
        metrics.setdefault(m, {}).setdefault(k, []).append(float(v))

    # Discovery NUT Carcinoma
    with ThreadPoolExecutor(max_workers=8) as pool:
        for cell, df in nut_dfs.items():
            zm, zt = compute_proteome_partition_Z(df)
            scores = score_focused(df, fitted, zm, zt, is_somatic=False)
            noncta = (df["is_cta"] == 0).to_numpy()
            cta = (df["is_cta"] == 1).to_numpy()
            y_ast = df["is_ms_bioworks_astral"].to_numpy(np.int8)
            y_bgs = df["is_ms_biognosys"].to_numpy(np.int8)
            has_bgs = bool(y_bgs[noncta].sum() > 0)
            prm_m = df["prm_copy_number_per_cell"].notna().to_numpy()
            prm_y = df.loc[prm_m, "prm_copy_number_per_cell"].to_numpy(float)

            def _ev(item):
                m, s = item
                sc = np.nan_to_num(s, nan=-1e9)
                res = [("nut_astral", average_precision_score(y_ast[noncta], sc[noncta]))]
                if has_bgs:
                    res.append(("nut_bgs", average_precision_score(y_bgs[noncta], sc[noncta])))
                if y_ast[cta].sum() > 0:
                    res.append(("nut_cta", average_precision_score(y_ast[cta], sc[cta])))
                r = spearmanr(sc[prm_m], prm_y).statistic
                if np.isfinite(r):
                    res.append(("prm_rho", r))
                return m, res

            for m, pairs in pool.map(_ev, scores.items()):
                for k, v in pairs:
                    rec(m, k, v)
            del scores
    del nut_dfs

    # Blind COLO829 & HCC1395 (save proteome Z_a maps so somatic uses EXACT full-proteome ER competitor pool!)
    proteome_Z = {}
    with ThreadPoolExecutor(max_workers=8) as pool:
        for cell in ("COLO829", "HCC1395"):
            df = pd.read_parquet(UNIFIED / f"{cell}_full_proteome.parquet")
            st = pd.read_parquet(STAB_DIR / f"{cell}_full_proteome_netmhcstabpan.parquet")
            df = attach_features(df, st, dogma_proc, plen, bj_z, bj_pct, ccle_z)
            zm, zt = compute_proteome_partition_Z(df)
            proteome_Z[cell] = (zm, zt)
            print(f"  {cell} proteome Z_tot (relative to median): { {k: round(v, 2) for k, v in sorted(zt.items())} }", flush=True)
            scores = score_focused(df, fitted, zm, zt, is_somatic=False)
            noncta = (df["is_cta"] == 0).to_numpy()
            cta = (df["is_cta"] == 1).to_numpy()
            y = df["is_ms_biognosys"].to_numpy(np.int8)
            cys_mask = noncta & (df["nmp42_ba_pct"].to_numpy(float) <= 0.5)
            has_c = df.loc[cys_mask, "peptide"].str.contains("C", regex=False).to_numpy()

            def _ev_b(item):
                m, s = item
                sc = np.nan_to_num(s, nan=-1e9)
                sc_c = sc[cys_mask]
                t1, t5 = np.percentile(sc_c, 99.0), np.percentile(sc_c, 95.0)
                c1 = float((sc_c[has_c] >= t1).mean() / max((sc_c[~has_c] >= t1).mean(), 1e-9))
                c5 = float((sc_c[has_c] >= t5).mean() / max((sc_c[~has_c] >= t5).mean(), 1e-9))
                return m, [
                    ("blind_full", average_precision_score(y[noncta], sc[noncta])),
                    ("blind_p500", p500(y[noncta], sc[noncta])),
                    ("blind_cta", average_precision_score(y[cta], sc[cta])),
                    ("cys_1pct", c1),
                    ("cys_5pct", c5),
                ]

            for m, pairs in pool.map(_ev_b, scores.items()):
                for k, v in pairs:
                    rec(m, k, v)
            del df, scores

    # Blind Somatic using TRUE full-proteome Z_a competitor pool!
    for cell in ("COLO829", "HCC1395"):
        sub = pd.read_parquet(SOMATIC / f"{cell}_somatic_all_scores.parquet")
        sub = sub[sub["in_tierB"] == 1].reset_index(drop=True)
        st = pd.read_parquet(STAB_DIR / f"{cell}_somatic_netmhcstabpan.parquet")
        sub = attach_features(sub, st, dogma_proc, plen, bj_z, bj_pct, ccle_z, is_somatic=True)
        agg = MutationAggregator(sub)
        pc = np.add.reduceat(sub["is_ms_hit"].to_numpy(int)[agg.order], agg.starts)
        zm, zt = proteome_Z[cell]
        scores = score_focused(sub, fitted, zm, zt, is_somatic=True)
        for m, s in scores.items():
            sc = np.nan_to_num(s, nan=0.0)
            gs = np.add.reduceat(sc[agg.order], agg.starts)
            pc_o = pc[np.argsort(-gs, kind="mergesort")]
            rec(m, "blind_somatic", average_precision_score(agg.y_mut, gs))
            rec(m, "somatic_t5", float(pc_o[:5].sum()))
            rec(m, "somatic_t10", float(pc_o[:10].sum()))
            rec(m, "somatic_t20", float(pc_o[:20].sum()))

    out = {"proteome_Z_blind": {c: {"Z_tot_rel": zt} for c, (_, zt) in proteome_Z.items()}, "models": {}}
    print(f"\n{'Focused Partition & Dogma Verification Model':76s} | {'NUT Ast':7s} | {'NUT BGS':7s} | {'Blind 2L':8s} | {'P@500':6s} | {'CTAs':6s} | {'Somatic (T5/10/20)':17s} | {'PRM':5s} | {'Cys 1%/5%':11s}")
    print("-" * 170)
    for m, d in metrics.items():
        row = {
            "nut_astral": float(np.mean(d["nut_astral"])),
            "nut_bgs": float(np.mean(d["nut_bgs"])),
            "nut_cta": float(np.mean(d["nut_cta"])),
            "blind_full": float(np.mean(d["blind_full"])),
            "blind_p500": float(np.mean(d["blind_p500"])),
            "blind_cta": float(np.mean(d["blind_cta"])),
            "blind_somatic": float(np.mean(d["blind_somatic"])),
            "somatic_t5": int(round(sum(d["somatic_t5"]))),
            "somatic_t10": int(round(sum(d["somatic_t10"]))),
            "somatic_t20": int(round(sum(d["somatic_t20"]))),
            "prm_rho": float(np.mean(d["prm_rho"])),
            "cys_1pct": float(np.mean(d["cys_1pct"])),
            "cys_5pct": float(np.mean(d["cys_5pct"])),
        }
        out["models"][m] = row
        print(
            f"{m:76s} | {row['nut_astral']:7.4f} | {row['nut_bgs']:7.4f} | {row['blind_full']:8.4f} | "
            f"{row['blind_p500']:5.1f}% | {row['blind_cta']:6.4f} | "
            f"{row['blind_somatic']:.4f} ({row['somatic_t5']}/{row['somatic_t10']}/{row['somatic_t20']})  | "
            f"{row['prm_rho']:+.2f} | {row['cys_1pct']:.2f}x/{row['cys_5pct']:.2f}x"
        )
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nSaved -> {OUT_JSON} in {time.perf_counter()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
