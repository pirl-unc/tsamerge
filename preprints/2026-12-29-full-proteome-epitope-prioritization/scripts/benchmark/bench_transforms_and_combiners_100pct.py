"""Exhaustive 100% Full-Proteome Bake-Off (11.1M rows + 487 CTAs + 40 PRM + 1,362 Somatic Mutations):
  Part 1: Single-model score & %Rank transforms (prob, odds, sqrt(odds), logistic IC50, -log10(%Rank),
          inv_rank^0.5, inv_rank^1.0 [floor sweep], inv_rank^1.5) x log2(1+Supply)
  Part 2: Multi-model combiners (Geomean vs Arithmetic/Linear Mean vs Harmonic Mean vs Additive Log-Rank
          vs Linear Prob vs Min/Max) across:
          - MHCflurry + MHCPrime
          - MHCflurry + NetMHCpan 4.2 EL
          - MHCflurry + MHCPrime + HLApollo
          AND Pepsickle multiplicative (Pepsickle^beta) vs additive (+ beta * Pepsickle)
  Part 3: pMHC x Abundance coupling (log2(1+Supply), log2^0.5, log2^1.5, sqrt(Supply),
          power-law / log-additive (1+Supply)^gamma [gamma=0.25,0.35,0.50,0.75],
          Hill K=5/10, linear (1+Supply), and additive z-score)
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark_common import MutationAggregator, default_cache_dir, default_results_dir

CACHE = default_cache_dir()
UNIFIED = CACHE / "unified_full_proteome_v1"
SOMATIC = CACHE / "somatic_mutants_v1"
OUT_JSON = default_results_dir() / "transforms_combiners_coupling_100pct.json"


def locus_w(alleles: pd.Series, c_w: float = 0.50) -> np.ndarray:
    s = alleles.fillna("").astype(str)
    return np.where((s.str.startswith("HLA-C") | s.str.startswith("C*")).to_numpy(), c_w, 1.0)


def odds(p: np.ndarray, max_p: float = 0.9999) -> np.ndarray:
    x = np.clip(np.asarray(p, dtype=np.float64), 0.0, max_p)
    return np.where(np.isfinite(p), x / (1.0 - x), np.nan)


def inv_r(pct: np.ndarray, floor: float = 0.01, power: float = 1.0) -> np.ndarray:
    x = np.maximum(np.asarray(pct, dtype=np.float64), 0.0) + floor
    return np.where(np.isfinite(pct), (1.0 / x) ** power, np.nan)


def neg_log_r(pct: np.ndarray, floor: float = 0.01) -> np.ndarray:
    # Shifted positive: log10(100 / (pct + floor)) in [0, 4]
    x = np.maximum(np.asarray(pct, dtype=np.float64), 0.0) + floor
    return np.where(np.isfinite(pct), np.maximum(np.log10(100.0 / x), 0.0), np.nan)


def zscore(x: np.ndarray) -> np.ndarray:
    m = np.nanmean(x)
    s = np.nanstd(x)
    return (x - m) / (s if s > 1e-12 else 1.0)


def logistic_norm_ic50(ic50: np.ndarray, midpoint: float = 350.0, width: float = 150.0) -> np.ndarray:
    x = np.asarray(ic50, dtype=np.float64)
    z = np.clip((x - midpoint) / width, -50.0, 50.0)
    raw = 1.0 / (1.0 + np.exp(z))
    norm0 = 1.0 / (1.0 + np.exp(-midpoint / width))
    return np.where(np.isfinite(x), raw / norm0, 0.0)


def p500(y: np.ndarray, s: np.ndarray) -> float:
    idx = np.argpartition(-s, min(500, len(s) - 1))[:500]
    return float(100.0 * y[idx].mean())


def compute_all_scores(df: pd.DataFrame, *, tpm_col: str, te_col: str) -> dict[str, np.ndarray]:
    tpm = df[tpm_col].fillna(0.0).to_numpy(np.float64)
    te = df[te_col].to_numpy(np.float64) if te_col in df.columns else np.full(len(df), np.nan)
    supply = tpm * np.where(np.isfinite(te), np.exp(0.5 * te), 1.0)
    sup_log2 = np.log2(1.0 + supply)
    sup_sqrt = np.sqrt(np.maximum(supply, 0.0))

    lw_mf = locus_w(df["mf_flank_best_allele"])
    lw_mp = locus_w(df["mhcprime_best_allele"])
    lw_ne = locus_w(df["nmp42_el_best_allele"])
    lw_nb = locus_w(df["nmp42_ba_best_allele"])
    lw_ap = locus_w(df["hlapollo_global_best_allele"])
    lw_bm = locus_w(df["bigmhc_el_best_allele"])

    r_mf = df["mf_flank_pres_pct"].to_numpy(np.float64)
    p_mf = df["mf_flank_pres"].to_numpy(np.float64)
    r_mp = df["mhcprime_pct"].to_numpy(np.float64)
    p_mp = df["mhcprime_score"].to_numpy(np.float64)
    r_ne = df["nmp42_el_pct"].to_numpy(np.float64)
    p_ne = df["nmp42_el" if "nmp42_el" in df.columns else "nmp42_el_score"].to_numpy(np.float64)
    r_nb = df["nmp42_ba_pct"].to_numpy(np.float64)
    r_ap = df["hlapollo_global_pct"].to_numpy(np.float64)
    l_ap = df["hlapollo_logit"].to_numpy(np.float64)
    r_bm = df["bigmhc_el_pct"].to_numpy(np.float64)
    p_bm = df["bigmhc_el"].to_numpy(np.float64)

    pep_nc = df["pep_human_nterm_cterm"].to_numpy(np.float64)
    pep_c = np.where(np.isfinite(pep_nc), np.clip(pep_nc, 0.05, 1.0), 0.50)

    out: dict[str, np.ndarray] = {}

    # ==========================================================
    # PART 0: OPENVAX V1 (VAXRANK) BASELINES
    # ==========================================================
    nmp_ic50 = df["nmp42_ba_nm"].to_numpy(np.float64)
    mf_ic50 = df["mf_flank_aff_nm" if "mf_flank_aff_nm" in df.columns else "mf_aff_nm"].to_numpy(np.float64)
    sup_sqrt_tpm = np.sqrt(np.maximum(tpm, 0.0))
    sup_log2_tpm = np.log2(1.0 + np.maximum(tpm, 0.0))
    out["P0_V1 | OpenVax v1: NetMHCpan BA logistic(350,150) x sqrt(TPM)"] = logistic_norm_ic50(nmp_ic50) * sup_sqrt_tpm
    out["P0_V1 | OpenVax v1: MHCflurry BA logistic(350,150) x sqrt(TPM)"] = logistic_norm_ic50(mf_ic50) * sup_sqrt_tpm
    out["P0_V1 | OpenVax v1: MHCflurry Flanked Pres (0..1) x sqrt(TPM)"] = np.where(np.isfinite(p_mf), p_mf, 0.0) * sup_sqrt_tpm
    out["P0_V1 | OpenVax v1: MHCflurry Flanked Pres (0..1) x log2(1+TPM)"] = np.where(np.isfinite(p_mf), p_mf, 0.0) * sup_log2_tpm

    # ==========================================================
    # PART 1: SINGLE-MODEL SCORE vs %RANK TRANSFORMS (x log2 Supply)
    # ==========================================================
    # 1A. MHCflurry 2.5.45 Flanked
    out["P1_MF | Raw prob p x log2(1+S)"] = lw_mf * p_mf * sup_log2
    out["P1_MF | Smoothed odds(p) x log2(1+S)"] = lw_mf * odds(p_mf) * sup_log2
    out["P1_MF | odds(p)^0.5 x log2(1+S)"] = lw_mf * (odds(p_mf) ** 0.5) * sup_log2
    out["P1_MF | -log10(%Rank+0.01) x log2(1+S)"] = lw_mf * neg_log_r(r_mf, 0.01) * sup_log2
    out["P1_MF | inv_rank^0.5 (f=0.01) x log2(1+S)"] = lw_mf * inv_r(r_mf, 0.01, 0.5) * sup_log2
    out["P1_MF | inv_rank^1.0 (f=0.002) x log2(1+S)"] = lw_mf * inv_r(r_mf, 0.002, 1.0) * sup_log2
    out["P1_MF | inv_rank^1.0 (f=0.005) x log2(1+S)"] = lw_mf * inv_r(r_mf, 0.005, 1.0) * sup_log2
    out["P1_MF | inv_rank^1.0 (f=0.01) x log2(1+S)"] = lw_mf * inv_r(r_mf, 0.01, 1.0) * sup_log2
    out["P1_MF | inv_rank^1.0 (f=0.02) x log2(1+S)"] = lw_mf * inv_r(r_mf, 0.02, 1.0) * sup_log2
    out["P1_MF | inv_rank^1.0 (f=0.05) x log2(1+S)"] = lw_mf * inv_r(r_mf, 0.05, 1.0) * sup_log2
    out["P1_MF | inv_rank^1.5 (f=0.01) x log2(1+S)"] = lw_mf * inv_r(r_mf, 0.01, 1.5) * sup_log2

    # 1B. MHCPrime
    out["P1_MP | Raw prob p x log2(1+S)"] = lw_mp * p_mp * sup_log2
    out["P1_MP | Smoothed odds(p) x log2(1+S)"] = lw_mp * odds(p_mp) * sup_log2
    out["P1_MP | -log10(%Rank+0.01) x log2(1+S)"] = lw_mp * neg_log_r(r_mp, 0.01) * sup_log2
    out["P1_MP | inv_rank^0.5 (f=0.01) x log2(1+S)"] = lw_mp * inv_r(r_mp, 0.01, 0.5) * sup_log2
    out["P1_MP | inv_rank^1.0 (f=0.01) x log2(1+S)"] = lw_mp * inv_r(r_mp, 0.01, 1.0) * sup_log2
    out["P1_MP | inv_rank^1.5 (f=0.01) x log2(1+S)"] = lw_mp * inv_r(r_mp, 0.01, 1.5) * sup_log2

    # 1C. NetMHCpan 4.2 EL
    out["P1_NE | Raw prob p x log2(1+S)"] = lw_ne * p_ne * sup_log2
    out["P1_NE | Smoothed odds(p) x log2(1+S)"] = lw_ne * odds(p_ne) * sup_log2
    out["P1_NE | -log10(%Rank+0.01) x log2(1+S)"] = lw_ne * neg_log_r(r_ne, 0.01) * sup_log2
    out["P1_NE | inv_rank^0.5 (f=0.01) x log2(1+S)"] = lw_ne * inv_r(r_ne, 0.01, 0.5) * sup_log2
    out["P1_NE | inv_rank^1.0 (f=0.01) x log2(1+S)"] = lw_ne * inv_r(r_ne, 0.01, 1.0) * sup_log2

    # 1D. HLApollo (10-aa flanks)
    out["P1_AP | Shifted logit x log2(1+S)"] = lw_ap * np.maximum(l_ap + 15.0, 0.0) * sup_log2
    out["P1_AP | -log10(%Rank+0.01) x log2(1+S)"] = lw_ap * neg_log_r(r_ap, 0.01) * sup_log2
    out["P1_AP | inv_rank^0.5 (f=0.01) x log2(1+S)"] = lw_ap * inv_r(r_ap, 0.01, 0.5) * sup_log2
    out["P1_AP | inv_rank^1.0 (f=0.01) x log2(1+S)"] = lw_ap * inv_r(r_ap, 0.01, 1.0) * sup_log2

    # 1E. BigMHC EL
    out["P1_BM | Raw prob p x log2(1+S)"] = lw_bm * p_bm * sup_log2
    out["P1_BM | Smoothed odds(p) x log2(1+S)"] = lw_bm * odds(p_bm) * sup_log2
    out["P1_BM | odds(p)^0.5 x log2(1+S)"] = lw_bm * (odds(p_bm) ** 0.5) * sup_log2
    out["P1_BM | inv_rank^1.0 (f=0.01) x log2(1+S)"] = lw_bm * inv_r(r_bm, 0.01, 1.0) * sup_log2

    # ==========================================================
    # PART 2: MULTI-MODEL COMBINERS (GEOMEAN vs LINEAR vs HARMONIC vs LOG-ADDITIVE vs PEPSICKLE)
    # ==========================================================
    ir_mf = inv_r(r_mf, 0.01, 1.0)
    ir_mp = inv_r(r_mp, 0.01, 1.0)
    ir_ne = inv_r(r_ne, 0.01, 1.0)
    ir_ap = inv_r(r_ap, 0.01, 1.0)
    lw_mfmp = np.where(np.isfinite(r_mp), 0.5 * lw_mf + 0.5 * lw_mp, lw_mf)
    lw_mfne = 0.5 * lw_mf + 0.5 * lw_ne
    lw_3 = np.where(np.isfinite(r_ap) & np.isfinite(r_mp), (lw_mf + lw_mp + lw_ap) / 3.0, lw_mfmp)

    # Pair 1: MHCflurry + MHCPrime (50/50)
    out["P2_MF+MP | Geomean inv_rank (multiplicative)"] = lw_mfmp * np.where(np.isfinite(ir_mp), np.sqrt(ir_mf * ir_mp), ir_mf) * sup_log2
    out["P2_MF+MP | Arithmetic mean inv_rank (linear sum)"] = lw_mfmp * np.where(np.isfinite(ir_mp), 0.5 * ir_mf + 0.5 * ir_mp, ir_mf) * sup_log2
    out["P2_MF+MP | Harmonic mean inv_rank (1/mean %Rank)"] = lw_mfmp * np.where(np.isfinite(r_mp), 1.0 / (0.5 * np.maximum(r_mf, 0.0) + 0.5 * np.maximum(r_mp, 0.0) + 0.01), ir_mf) * sup_log2
    out["P2_MF+MP | Geomean smoothed odds"] = lw_mfmp * np.where(np.isfinite(p_mp), np.sqrt(odds(p_mf) * odds(p_mp)), odds(p_mf)) * sup_log2
    out["P2_MF+MP | Linear sum -log10(%Rank) x log2(1+S)"] = lw_mfmp * np.where(np.isfinite(r_mp), 0.5 * neg_log_r(r_mf) + 0.5 * neg_log_r(r_mp), neg_log_r(r_mf)) * sup_log2
    out["P2_MF+MP | Linear sum raw probs x log2(1+S)"] = lw_mfmp * np.where(np.isfinite(p_mp), 0.5 * p_mf + 0.5 * p_mp, p_mf) * sup_log2
    out["P2_MF+MP | Min inv_rank (Worst-of-2)"] = lw_mfmp * np.where(np.isfinite(ir_mp), np.minimum(ir_mf, ir_mp), ir_mf) * sup_log2
    out["P2_MF+MP | Max inv_rank (Best-of-2)"] = lw_mfmp * np.where(np.isfinite(ir_mp), np.maximum(ir_mf, ir_mp), ir_mf) * sup_log2

    # Pair 2: MHCflurry + NetMHCpan 4.2 EL (50/50, Pan-Mammalian!)
    out["P2_MF+NE | Geomean inv_rank (multiplicative)"] = lw_mfne * np.sqrt(ir_mf * ir_ne) * sup_log2
    out["P2_MF+NE | Arithmetic mean inv_rank (linear sum)"] = lw_mfne * (0.5 * ir_mf + 0.5 * ir_ne) * sup_log2
    out["P2_MF+NE | Harmonic mean inv_rank (1/mean %Rank)"] = lw_mfne * (1.0 / (0.5 * np.maximum(r_mf, 0.0) + 0.5 * np.maximum(r_ne, 0.0) + 0.01)) * sup_log2
    out["P2_MF+NE | Geomean smoothed odds"] = lw_mfne * np.sqrt(odds(p_mf) * odds(p_ne)) * sup_log2
    out["P2_MF+NE | Linear sum -log10(%Rank) x log2(1+S)"] = lw_mfne * (0.5 * neg_log_r(r_mf) + 0.5 * neg_log_r(r_ne)) * sup_log2
    out["P2_MF+NE | Min inv_rank (Worst-of-2)"] = lw_mfne * np.minimum(ir_mf, ir_ne) * sup_log2

    # Trio: MHCflurry + MHCPrime + HLApollo (equal 33/33/33)
    gm3 = np.where(np.isfinite(ir_ap) & np.isfinite(ir_mp), (ir_mf * ir_mp * ir_ap) ** (1.0 / 3.0), np.where(np.isfinite(ir_mp), np.sqrt(ir_mf * ir_mp), ir_mf))
    am3 = np.where(np.isfinite(ir_ap) & np.isfinite(ir_mp), (ir_mf + ir_mp + ir_ap) / 3.0, np.where(np.isfinite(ir_mp), 0.5 * (ir_mf + ir_mp), ir_mf))
    hm3 = np.where(np.isfinite(r_ap) & np.isfinite(r_mp), 1.0 / ((np.maximum(r_mf, 0.0) + np.maximum(r_mp, 0.0) + np.maximum(r_ap, 0.0)) / 3.0 + 0.01), ir_mf)
    out["P2_3MOD | Geomean inv_rank (multiplicative)"] = lw_3 * gm3 * sup_log2
    out["P2_3MOD | Arithmetic mean inv_rank (linear sum)"] = lw_3 * am3 * sup_log2
    out["P2_3MOD | Harmonic mean inv_rank (1/mean %Rank)"] = lw_3 * hm3 * sup_log2

    # Pepsickle combination on (MHCflurry 60% + MHCPrime 40%): Multiplicative power vs Linear additive
    gm_6040 = lw_mfmp * np.where(np.isfinite(ir_mp), (ir_mf ** 0.60) * (ir_mp ** 0.40), ir_mf)
    out["P2_PEP | Core alone (no Pepsickle)"] = gm_6040 * sup_log2
    out["P2_PEP | Multiplicative: Core * Pepsickle^0.15"] = gm_6040 * (pep_c ** 0.15) * sup_log2
    out["P2_PEP | Multiplicative: Core * Pepsickle^0.25"] = gm_6040 * (pep_c ** 0.25) * sup_log2
    out["P2_PEP | Multiplicative: Core * (1 + 0.5 * Pepsickle)"] = gm_6040 * (1.0 + 0.5 * pep_c) * sup_log2
    # Linear additive z-score of log(Core*Supply) + beta * z(Pepsickle)
    log_cs = np.log(np.maximum(gm_6040 * sup_log2, 1e-12))
    out["P2_PEP | Additive log: log(Core*S) + 0.15*log(Pep)"] = log_cs + 0.15 * np.log(pep_c)  # strictly monotonic with * Pepsickle^0.15!
    out["P2_PEP | Additive linear z: z(log Core*S) + 0.15*z(Pep)"] = zscore(log_cs) + 0.15 * zscore(pep_c)
    out["P2_PEP | Additive raw: norm(Core*S) + 0.15*Pep"] = (gm_6040 * sup_log2) / (np.nanpercentile(gm_6040 * sup_log2, 99.5) + 1e-9) + 0.15 * pep_c

    # ==========================================================
    # PART 3: pMHC x ABUNDANCE COUPLING (on fixed Core = MF60*MP40*Pep^0.15)
    # ==========================================================
    core_p = gm_6040 * (pep_c ** 0.15)
    log_core = np.log(np.maximum(core_p, 1e-12))
    log1p_sup = np.log(1.0 + np.maximum(supply, 0.0))

    out["P3_CPL | Zero RNA (Core only)"] = core_p
    out["P3_CPL | Mult: Core * log2(1+S)^0.5"] = core_p * (sup_log2 ** 0.5)
    out["P3_CPL | Mult: Core * log2(1+S)^1.0"] = core_p * sup_log2
    out["P3_CPL | Mult: Core * log2(1+S)^1.5"] = core_p * (sup_log2 ** 1.5)
    out["P3_CPL | Mult: Core * log2(1+S)^2.0"] = core_p * (sup_log2 ** 2.0)
    out["P3_CPL | Mult: Core * sqrt(S) [Vaxrank]"] = core_p * sup_sqrt
    out["P3_CPL | Mult: Core * (1+S)^0.20 [= log-add 0.20]"] = core_p * ((1.0 + supply) ** 0.20)
    out["P3_CPL | Mult: Core * (1+S)^0.30 [= log-add 0.30]"] = core_p * ((1.0 + supply) ** 0.30)
    out["P3_CPL | Mult: Core * (1+S)^0.40 [= log-add 0.40]"] = core_p * ((1.0 + supply) ** 0.40)
    out["P3_CPL | Mult: Core * (1+S)^0.50 [= log-add 0.50]"] = core_p * ((1.0 + supply) ** 0.50)
    out["P3_CPL | Mult: Core * Hill S/(S+5)"] = core_p * (supply / (supply + 5.0))
    out["P3_CPL | Mult: Core * Hill S/(S+10)"] = core_p * (supply / (supply + 10.0))
    out["P3_CPL | Mult: Core * Linear (1+S)"] = core_p * (1.0 + supply)
    out["P3_CPL | Additive log-z: z(log Core) + 0.35*z(log2 1+S)"] = zscore(log_core) + 0.35 * zscore(sup_log2)
    out["P3_CPL | Additive log-z: z(log Core) + 0.50*z(log2 1+S)"] = zscore(log_core) + 0.50 * zscore(sup_log2)
    out["P3_CPL | Additive log-z: z(log Core) + 0.75*z(log2 1+S)"] = zscore(log_core) + 0.75 * zscore(sup_log2)

    return out


def main():
    t0 = time.perf_counter()
    results: dict[str, dict[str, list[float]]] = {}

    def rec(m: str, k: str, v: float):
        results.setdefault(m, {}).setdefault(k, []).append(float(v))

    for cell in ("TC_797", "10_15", "14169", "PER403"):
        df = pd.read_parquet(UNIFIED / f"{cell}_full_proteome.parquet")
        scores = compute_all_scores(df, tpm_col="peptide_tpm", te_col="simple_te_human")
        noncta = (df["is_cta"] == 0).to_numpy()
        cta = (df["is_cta"] == 1).to_numpy()
        y_ast = df["is_ms_bioworks_astral"].to_numpy(np.int8)
        y_bgs = df["is_ms_biognosys"].to_numpy(np.int8)
        prm_m = df["prm_copy_number_per_cell"].notna().to_numpy()
        prm_y = df.loc[prm_m, "prm_copy_number_per_cell"].to_numpy(np.float64)
        for m, s in scores.items():
            sc = np.nan_to_num(s, nan=-1e9)
            rec(m, "nut_astral_auprc", average_precision_score(y_ast[noncta], sc[noncta]))
            rec(m, "nut_astral_auroc", roc_auc_score(y_ast[noncta], sc[noncta]))
            if y_bgs[noncta].sum() > 0:
                rec(m, "nut_bgs_auprc", average_precision_score(y_bgs[noncta], sc[noncta]))
            if y_ast[cta].sum() > 0:
                rec(m, "nut_cta_auprc", average_precision_score(y_ast[cta], sc[cta]))
            r = spearmanr(sc[prm_m], prm_y).statistic
            if np.isfinite(r):
                rec(m, "prm_rho", r)

    for cell in ("COLO829", "HCC1395"):
        df = pd.read_parquet(UNIFIED / f"{cell}_full_proteome.parquet")
        scores = compute_all_scores(df, tpm_col="peptide_tpm", te_col="simple_te_human")
        noncta = (df["is_cta"] == 0).to_numpy()
        cta = (df["is_cta"] == 1).to_numpy()
        y = df["is_ms_biognosys"].to_numpy(np.int8)
        for m, s in scores.items():
            sc = np.nan_to_num(s, nan=-1e9)
            rec(m, "full_2line_auprc", average_precision_score(y[noncta], sc[noncta]))
            rec(m, "full_2line_auroc", roc_auc_score(y[noncta], sc[noncta]))
            rec(m, "full_2line_p500", p500(y[noncta], sc[noncta]))
            rec(m, "cta_auprc", average_precision_score(y[cta], sc[cta]))

    for cell in ("COLO829", "HCC1395"):
        df = pd.read_parquet(SOMATIC / f"{cell}_somatic_all_scores.parquet")
        sub = df[df["in_tierB"] == 1].reset_index(drop=True)
        agg = MutationAggregator(sub)
        pc = np.add.reduceat(sub["is_ms_hit"].to_numpy(int)[agg.order], agg.starts)
        scores = compute_all_scores(sub, tpm_col="alt_tpm", te_col="wt_gene_simple_te_human")
        for m, s in scores.items():
            is_signed = ("Additive" in m)
            sc = np.nan_to_num(s, nan=(-1e9 if is_signed else 0.0))
            if is_signed:
                gs = np.maximum.reduceat(sc[agg.order], agg.starts)
            else:
                gs = np.add.reduceat(sc[agg.order], agg.starts)
            ord_i = np.argsort(-gs, kind="mergesort")
            pc_o = pc[ord_i]
            rec(m, "somatic_auprc", average_precision_score(agg.y_mut, gs))
            rec(m, "somatic_t5", float(pc_o[:5].sum()))
            rec(m, "somatic_t10", float(pc_o[:10].sum()))
            rec(m, "somatic_t20", float(pc_o[:20].sum()))

    summary = {}
    print(f"\n{'Experiment / Model':56s} | {'NUT Ast':7s} | {'NUT Comp':8s} | {'Full 2L':7s} | {'P@500':6s} | {'CTAs':6s} | {'Somatic (T5/10/20)':18s} | {'PRM':5s}")
    print("-" * 136)
    for m, d in results.items():
        na = float(np.mean(d["nut_astral_auprc"]))
        nb = float(np.mean(d["nut_bgs_auprc"]))
        nc = float(np.mean(d["nut_cta_auprc"]))
        ncomp = (na + nb + nc) / 3.0
        f2 = float(np.mean(d["full_2line_auprc"]))
        p5 = float(np.mean(d["full_2line_p500"]))
        cta = float(np.mean(d["cta_auprc"]))
        som = float(np.mean(d["somatic_auprc"]))
        t5 = int(round(sum(d["somatic_t5"])))
        t10 = int(round(sum(d["somatic_t10"])))
        t20 = int(round(sum(d["somatic_t20"])))
        prm = float(np.mean(d["prm_rho"]))
        summary[m] = {
            "nut_astral_auprc": na, "nut_composite": ncomp,
            "full_2line_auprc": f2, "full_2line_p500": p5,
            "cta_auprc": cta, "somatic_auprc": som,
            "somatic_t5": t5, "somatic_t10": t10, "somatic_t20": t20, "prm_rho": prm,
        }
        print(f"{m:56s} | {na:7.4f} | {ncomp:8.4f} | {f2:7.4f} | {p5:5.1f}% | {cta:6.4f} | {som:.4f} ({t5}/{t10}/{t20})    | {prm:+.2f}")

    OUT_JSON.write_text(json.dumps(summary, indent=2))
    print(f"\nSaved -> {OUT_JSON} in {time.perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
