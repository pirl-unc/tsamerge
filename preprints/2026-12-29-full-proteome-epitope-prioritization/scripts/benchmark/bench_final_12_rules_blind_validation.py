"""Final Held-Out Blind Validation Vault (Stage 2: COLO829 & HCC1395 ONLY, evaluated ONCE on 12 pre-registered frozen rules):
  A. Published Pipeline & Classical Baselines:
     1. OpenVax v1 (Vaxrank): logistic_normalized(NetMHCpan 4.2 BA IC50, 350, 150) x sqrt(TPM)
     2. OpenVax v1 + MHCflurry Pres (Naive Swap): mhcflurry_flank_pres (0..1) x sqrt(TPM)
     3. LENS (priority_score_netmhcpan): max(0, (1000 - NetMHCpan 4.2 BA IC50)/1000) x log2(1+TPM)
     4. pVACtools / pVACseq (Pass Tier + Sum-of-Ranks): Median(NetMHCpan BA, MHCflurry BA) <= 500 nM & TPM >= 1,
        ranked by -(Rank(Median_IC50) + Rank(-TPM)) [plus classic 1 / Median_IC50 gated by TPM >= 1]
     5. MuPeXI (Priority Score): [1 / (1 + exp(5 * (NetMHCpan_EL_%Rank - 2)))] x tanh(TPM)
     6. NetMHCpan 4.2 BA Uncompressed: HLA-C 0.50 x inv_rank(NetMHCpan BA, f=0.01) x log2(1 + Supply)
     7. NetMHCpan 4.2 EL Uncompressed: HLA-C 0.50 x inv_rank(NetMHCpan EL, f=0.01) x log2(1 + Supply)
     8. MHCflurry 2.5.45 Flanked Uncompressed: HLA-C 0.50 x inv_rank(MHCflurry, f=0.01) x log2(1 + Supply)
  B. Frozen Discovery-Selected Ensembles (all hyperparameters locked strictly on Stage 1 Unpublished NUT Carcinoma):
     9. MHCPrime x MHCflurry 15-aa Processing (Flank-Blind Rescue)
    10. MHCflurry x MHCPrime x Pepsickle (Open-Source Default, + 10% MHCflurry BA Soft-OR)
    11. MHCflurry x MHCPrime x Pepsickle + Cysteine Rescue (50/50 BA on Cys, plus max(Core, BA) variant)
    12. MHCflurry x MHCPrime x HLApollo x Pepsickle (Three-Model, + 10% NetMHCpan BA Soft-OR)
    13. MHCflurry x NetMHCpan EL x Pepsickle (Pan-Mammalian, + 10% NetMHCpan BA Soft-OR, SimpleTE joint)
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark_common import MutationAggregator, default_cache_dir, default_results_dir

CACHE = default_cache_dir()
UNIFIED = CACHE / "unified_full_proteome_v1"
SOMATIC = CACHE / "somatic_mutants_v1"
OUT_JSON = default_results_dir() / "final_blind_validation_vault.json"


def logistic_norm_ic50(ic50: np.ndarray, midpoint: float = 350.0, width: float = 150.0) -> np.ndarray:
    x = np.asarray(ic50, dtype=np.float64)
    z = np.clip((x - midpoint) / width, -50.0, 50.0)
    return np.where(np.isfinite(x), (1.0 / (1.0 + np.exp(z))) / (1.0 / (1.0 + np.exp(-midpoint / width))), 0.0)


def inv_r(pct: np.ndarray, floor: float = 0.01) -> np.ndarray:
    x = np.asarray(pct, dtype=np.float64)
    return np.where(np.isfinite(x), 1.0 / (np.maximum(x, 0.0) + floor), np.nan)


def locus_w(alleles: pd.Series, c_w: float = 0.50) -> np.ndarray:
    s = alleles.fillna("").astype(str)
    return np.where((s.str.startswith("HLA-C") | s.str.startswith("C*")).to_numpy(), c_w, 1.0)


def p_at_k(y: np.ndarray, s: np.ndarray, k: int = 500) -> float:
    idx = np.argpartition(-s, min(k, len(s) - 1))[:k]
    return float(100.0 * y[idx].mean())


def score_rules(df: pd.DataFrame, *, tpm_col: str, te_h_col: str, te_j_col: str) -> dict[str, np.ndarray]:
    tpm = df[tpm_col].fillna(0.0).to_numpy(np.float64)
    te_h = df[te_h_col].to_numpy(np.float64) if te_h_col in df.columns else np.full(len(df), np.nan)
    te_j = df[te_j_col].to_numpy(np.float64) if te_j_col in df.columns else te_h
    sup_h = np.log2(1.0 + tpm * np.where(np.isfinite(te_h), np.exp(0.5 * te_h), 1.0))
    sup_j = np.log2(1.0 + tpm * np.where(np.isfinite(te_j), np.exp(0.5 * te_j), 1.0))

    sq_tpm = np.sqrt(np.maximum(tpm, 0.0))
    lg_tpm = np.log2(1.0 + np.maximum(tpm, 0.0))

    nmp_ba_nm = df["nmp42_ba_nm"].to_numpy(np.float64)
    nmp_ba_r = df["nmp42_ba_pct"].to_numpy(np.float64)
    lw_nb = locus_w(df["nmp42_ba_best_allele"])

    mf_ba_nm = df["mf_flank_aff_nm" if "mf_flank_aff_nm" in df.columns else "mf_aff_nm"].to_numpy(np.float64)
    mf_ba_r = df["mf_flank_aff_pct" if "mf_flank_aff_pct" in df.columns else "mf_aff_pct"].to_numpy(np.float64)
    lw_mf = locus_w(df["mf_flank_best_allele"])

    nmp_el_r = df["nmp42_el_pct"].to_numpy(np.float64)
    lw_ne = locus_w(df["nmp42_el_best_allele"])

    mf_p = df["mf_flank_pres"].to_numpy(np.float64)
    mf_r = df["mf_flank_pres_pct"].to_numpy(np.float64)
    mf_proc = df["mf_flank_proc"].to_numpy(np.float64)

    mp_r = df["mhcprime_pct"].to_numpy(np.float64)
    lw_mp = locus_w(df["mhcprime_best_allele"])

    ap_r = df["hlapollo_global_pct"].to_numpy(np.float64)
    lw_ap = locus_w(df["hlapollo_global_best_allele"])

    pep_nc = df["pep_human_nterm_cterm"].to_numpy(np.float64)
    pep_mult = np.where(np.isfinite(pep_nc), np.clip(pep_nc, 0.05, 1.0) ** 0.15, 0.50 ** 0.15)
    has_cys = df["peptide"].astype(str).str.contains("C", regex=False).to_numpy()

    # --- Published Pipeline Baselines ---
    # 1. OpenVax v1 (Vaxrank, Rubinsteyn et al. 2017)
    ov1_ba = logistic_norm_ic50(nmp_ba_nm, 350.0, 150.0) * sq_tpm
    # 2. OpenVax v1 + MHCflurry Presentation (naive raw probability swap)
    ov1_mf = np.nan_to_num(mf_p, nan=0.0) * sq_tpm
    # 3. LENS priority_score_netmhcpan (Vensko et al. 2023): max(0, (1000 - IC50)/1000) * normalized log2(1 + TPM)
    lens_ba = np.maximum(0.0, (1000.0 - np.nan_to_num(nmp_ba_nm, nan=50000.0)) / 1000.0) * (lg_tpm / max(float(np.nanmax(lg_tpm)), 1e-9))
    # 4. pVACtools / pVACseq (Hundal et al. 2020): Pass tier (Median IC50 <= 500 nM & TPM >= 1) sorted by sum-of-ranks (Rank(Median IC50) + Rank(-TPM))
    med_ic50 = 0.5 * (np.nan_to_num(nmp_ba_nm, nan=50000.0) + np.nan_to_num(mf_ba_nm, nan=50000.0))
    pvac_pass = (med_ic50 <= 500.0) & (tpm >= 1.0)
    r_ic50 = rankdata(med_ic50, method="average") / len(med_ic50)  # smaller = better
    r_tpm = rankdata(-tpm, method="average") / len(tpm)           # smaller = better
    # Strictly positive score in [0, 2] for Pass tier and [0, 0.5] below Pass tier so mutation sum works cleanly too
    pvac_sumrank = np.where(pvac_pass, 2.0 - (r_ic50 + r_tpm) + 0.5, 0.25 * (2.0 - (r_ic50 + r_tpm)))
    # Classic pVACseq Median IC50 gated by TPM >= 1
    pvac_med_ic50_gated = np.where(tpm >= 1.0, 1.0 / (med_ic50 + 1.0), 1e-6 / (med_ic50 + 1.0))
    # 5. MuPeXI Priority Score (Bjerregaard et al. 2017): L(NetMHCpan_EL_%Rank; x0=2, k=5) * tanh(TPM)
    mupexi_L = 1.0 / (1.0 + np.exp(np.clip(5.0 * (np.nan_to_num(nmp_el_r, nan=100.0) - 2.0), -50.0, 50.0)))
    mupexi = mupexi_L * np.tanh(np.maximum(tpm, 0.0))

    # --- Uncompressed Single-Model Baselines ---
    ir_nb = inv_r(nmp_ba_r, 0.01)
    ir_ne = inv_r(nmp_el_r, 0.01)
    ir_mf = inv_r(mf_r, 0.01)
    ir_mb = inv_r(mf_ba_r, 0.01)
    ir_mp = inv_r(mp_r, 0.01)
    ir_ap = inv_r(ap_r, 0.01)

    nmp_ba_uncomp = lw_nb * np.nan_to_num(ir_nb, nan=0.0) * sup_h
    nmp_el_uncomp = lw_ne * np.nan_to_num(ir_ne, nan=0.0) * sup_h
    mf_uncomp = lw_mf * np.nan_to_num(ir_mf, nan=0.0) * sup_h

    # --- Frozen Stage-1 Discovery Recipes ---
    # Flank-blind rescue: MHCPrime x MHCflurry 15-aa Processing
    proc_mult = np.where(np.isfinite(mf_proc), np.clip(mf_proc, 0.01, 1.0) ** 0.75, 0.50 ** 0.75)
    prime_proc = lw_mp * np.nan_to_num(ir_mp, nan=0.0) * proc_mult * sup_h

    # Open-Source Default: MHCflurry(60%) x MHCPrime(40%) x Pepsickle + 10% MHCflurry BA Soft-OR
    has_mp = np.isfinite(ir_mp)
    lw_2 = np.where(has_mp, 0.60 * lw_mf + 0.40 * lw_mp, lw_mf)
    gm_2 = np.where(has_mp, (ir_mf ** 0.60) * (ir_mp ** 0.40), ir_mf)
    core_2 = lw_2 * np.nan_to_num(gm_2, nan=0.0) * pep_mult
    open_default = (0.90 * core_2 + 0.10 * lw_mf * np.nan_to_num(ir_mb, nan=0.0)) * sup_h

    # Explicit Cysteine Rescue (50/50 BA on Cys AND max(Core, BA) on Cys)
    ba_nmp_term = lw_nb * np.nan_to_num(ir_nb, nan=0.0)
    cys_5050 = np.where(has_cys, 0.50 * core_2 + 0.50 * ba_nmp_term, core_2) * sup_h
    cys_max = np.where(has_cys, np.maximum(core_2, ba_nmp_term), core_2) * sup_h

    # Three-Model (+ HLApollo): MHCflurry(50%) x MHCPrime(33%) x HLApollo(17%) x Pepsickle + 10% NetMHCpan BA Soft-OR
    has_3 = np.isfinite(ir_mp) & np.isfinite(ir_ap)
    lw_3 = np.where(has_3, 0.50 * lw_mf + 0.33 * lw_mp + 0.17 * lw_ap, lw_2)
    gm_3 = np.where(has_3, (ir_mf ** 0.50) * (ir_mp ** 0.33) * (ir_ap ** 0.17), gm_2)
    core_3 = lw_3 * np.nan_to_num(gm_3, nan=0.0) * pep_mult
    three_model = (0.90 * core_3 + 0.10 * ba_nmp_term) * sup_h

    # Pan-Mammalian: MHCflurry(50%) x NetMHCpan EL(50%) x Pepsickle + 10% NetMHCpan BA Soft-OR (SimpleTE joint)
    lw_pan = 0.50 * lw_mf + 0.50 * lw_ne
    core_pan = lw_pan * np.sqrt(np.nan_to_num(ir_mf, nan=0.0) * np.nan_to_num(ir_ne, nan=0.0)) * pep_mult
    pan_mammal = (0.90 * core_pan + 0.10 * ba_nmp_term) * sup_j

    return {
        "OpenVax v1 (Vaxrank: NetMHCpan BA logistic x sqrt TPM)":             ov1_ba,
        "OpenVax v1 + MHCflurry Pres (Naive Raw Prob x sqrt TPM)":            ov1_mf,
        "LENS Priority Score (NetMHCpan BA linear 0-1000 nM x log2 TPM)":     lens_ba,
        "pVACtools / pVACseq (Pass <=500nM, TPM>=1; Sum-of-Ranks)":           pvac_sumrank,
        "pVACseq Classic (1 / Median IC50, gated TPM >= 1)":                  pvac_med_ic50_gated,
        "MuPeXI Priority Score (NetMHCpan EL logistic %Rank x tanh TPM)":     mupexi,
        "NetMHCpan 4.2 BA Uncompressed (inv_rank x HLA-C 0.50 x log2 Sup)":   nmp_ba_uncomp,
        "NetMHCpan 4.2 EL Uncompressed (inv_rank x HLA-C 0.50 x log2 Sup)":   nmp_el_uncomp,
        "MHCflurry 2.5.45 Flanked Uncompressed (inv_rank x log2 Sup)":        mf_uncomp,
        "MHCPrime x MHCflurry 15-aa Processing (Flank-Blind Rescue)":         prime_proc,
        "MHCflurry x MHCPrime x Pepsickle (Open-Source Default)":             open_default,
        "MHCflurry x MHCPrime x Pepsickle + Cysteine Rescue (50/50 BA)":      cys_5050,
        "MHCflurry x MHCPrime x Pepsickle + Cysteine Rescue (max BA)":        cys_max,
        "MHCflurry x MHCPrime x HLApollo x Pepsickle (Three-Model)":          three_model,
        "MHCflurry x NetMHCpan EL x Pepsickle (Pan-Mammalian)":               pan_mammal,
    }


def main():
    t0 = time.perf_counter()
    res: dict[str, dict[str, list[float]]] = {}
    cys_counts: dict[str, dict[str, list[int]]] = {}

    def rec(m, k, v):
        res.setdefault(m, {}).setdefault(k, []).append(float(v))

    # Stage 2A & 2B: Held-Out COLO829 & HCC1395 Full Non-CTA Proteome + 487 Curated CTAs + Cysteine audit
    for cell in ("COLO829", "HCC1395"):
        df = pd.read_parquet(UNIFIED / f"{cell}_full_proteome.parquet")
        noncta = (df["is_cta"] == 0).to_numpy()
        cta = (df["is_cta"] == 1).to_numpy()
        y = df["is_ms_biognosys"].to_numpy(np.int8)
        strong_ba = (df["nmp42_ba_pct"].to_numpy(np.float64) <= 0.50) & noncta
        has_c = df["peptide"].astype(str).str.contains("C", regex=False).to_numpy()

        scores = score_rules(df, tpm_col="peptide_tpm", te_h_col="simple_te_human", te_j_col="simple_te_joint")
        for m, s in scores.items():
            sc = np.nan_to_num(s, nan=-1e9)
            rec(m, "full_auprc", average_precision_score(y[noncta], sc[noncta]))
            rec(m, "full_auroc", roc_auc_score(y[noncta], sc[noncta]))
            rec(m, "full_p500", p_at_k(y[noncta], sc[noncta], 500))
            rec(m, f"full_{cell}", average_precision_score(y[noncta], sc[noncta]))
            rec(m, "cta_auprc", average_precision_score(y[cta], sc[cta]))

            # Cysteine relative selection rate among strong BA <= 0.50% binders
            for q_lbl, q_val in (("cys1", 0.99), ("cys5", 0.95)):
                thr = float(np.quantile(sc[strong_ba], q_val))
                sel = sc >= thr
                c_hit = int((sel & strong_ba & has_c).sum())
                c_tot = int((strong_ba & has_c).sum())
                nc_hit = int((sel & strong_ba & (~has_c)).sum())
                nc_tot = int((strong_ba & (~has_c)).sum())
                d_c = cys_counts.setdefault(m, {}).setdefault(q_lbl, [0, 0, 0, 0])
                d_c[0] += c_hit; d_c[1] += c_tot; d_c[2] += nc_hit; d_c[3] += nc_tot

    # Stage 2C: Held-Out COLO829 & HCC1395 1,362 SEQC2 Somatic Mutations
    for cell in ("COLO829", "HCC1395"):
        df = pd.read_parquet(SOMATIC / f"{cell}_somatic_all_scores.parquet")
        sub = df[df["in_tierB"] == 1].reset_index(drop=True)
        agg = MutationAggregator(sub)
        pc = np.add.reduceat(sub["is_ms_hit"].to_numpy(int)[agg.order], agg.starts)
        scores = score_rules(sub, tpm_col="alt_tpm", te_h_col="wt_gene_simple_te_human", te_j_col="wt_gene_simple_te_joint")
        for m, s in scores.items():
            sc = np.nan_to_num(s, nan=0.0)
            # For pVACtools sum-of-ranks (a bounded rank score in [0, 2.5]), mutation-level ranking uses max best epitope per mutation
            # (matching pVACseq's Best Peptide per variant!). For additive epitope presentation scores, sum per mutation.
            if "pVAC" in m or "MuPeXI" in m or "LENS" in m:
                gs = np.maximum.reduceat(sc[agg.order], agg.starts)
            else:
                gs = np.add.reduceat(sc[agg.order], agg.starts)
            o = np.argsort(-gs, kind="mergesort")
            rec(m, "som_auprc", average_precision_score(agg.y_mut, gs))
            rec(m, "som_t5", pc[o[:5]].sum())
            rec(m, "som_t10", pc[o[:10]].sum())
            rec(m, "som_t20", pc[o[:20]].sum())

    # Stage 1 Discovery Reference Summary (NUT Astral + PRM rho for side-by-side reference)
    for cell in ("TC_797", "10_15", "14169", "PER403"):
        df = pd.read_parquet(UNIFIED / f"{cell}_full_proteome.parquet")
        noncta = (df["is_cta"] == 0).to_numpy()
        y_ast = df["is_ms_bioworks_astral"].to_numpy(np.int8)
        prm_m = df["prm_copy_number_per_cell"].notna().to_numpy()
        prm_y = df.loc[prm_m, "prm_copy_number_per_cell"].to_numpy(np.float64)
        scores = score_rules(df, tpm_col="peptide_tpm", te_h_col="simple_te_human", te_j_col="simple_te_joint")
        for m, s in scores.items():
            sc = np.nan_to_num(s, nan=-1e9)
            rec(m, "nut_astral", average_precision_score(y_ast[noncta], sc[noncta]))
            r = spearmanr(sc[prm_m], prm_y).statistic
            if np.isfinite(r):
                rec(m, "prm_rho", r)

    out = []
    print(f"\n{'Pre-Registered Frozen Rule':62s} | {'Full 2L (C / H)':18s} | {'P@500':6s} | {'CTAs':6s} | {'Somatic (T5/10/20)':18s} | {'Cys 1%/5%':11s} | {'NUT Ast':7s}")
    print("-" * 144)
    for m, d in res.items():
        c1 = cys_counts[m]["cys1"]
        c5 = cys_counts[m]["cys5"]
        r1 = (c1[0] / max(c1[1], 1)) / max(c1[2] / max(c1[3], 1), 1e-9)
        r5 = (c5[0] / max(c5[1], 1)) / max(c5[2] / max(c5[3], 1), 1e-9)
        row = {
            "name": m,
            "full_2line_auprc": float(np.mean(d["full_auprc"])),
            "full_colo829_auprc": float(d["full_COLO829"][0]),
            "full_hcc1395_auprc": float(d["full_HCC1395"][0]),
            "full_2line_auroc": float(np.mean(d["full_auroc"])),
            "full_p500": float(np.mean(d["full_p500"])),
            "cta_auprc": float(np.mean(d["cta_auprc"])),
            "somatic_auprc": float(np.mean(d["som_auprc"])),
            "somatic_t5": int(round(sum(d["som_t5"]))),
            "somatic_t10": int(round(sum(d["som_t10"]))),
            "somatic_t20": int(round(sum(d["som_t20"]))),
            "cys_top1pct": float(r1),
            "cys_top5pct": float(r5),
            "nut_astral_auprc": float(np.mean(d["nut_astral"])),
            "prm_rho": float(np.mean(d["prm_rho"])),
        }
        out.append(row)
        print(
            f"{m:62s} | {row['full_2line_auprc']:.3f} ({row['full_colo829_auprc']:.3f}/{row['full_hcc1395_auprc']:.3f}) | "
            f"{row['full_p500']:5.1f}% | {row['cta_auprc']:.3f}  | "
            f"{row['somatic_auprc']:.3f} ({row['somatic_t5']}/{row['somatic_t10']}/{row['somatic_t20']})     | "
            f"{r1:.2f}x/{r5:.2f}x | {row['nut_astral_auprc']:.3f}"
        )

    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nSaved -> {OUT_JSON} in {time.perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
