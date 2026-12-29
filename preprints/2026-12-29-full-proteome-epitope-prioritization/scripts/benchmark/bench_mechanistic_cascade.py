"""Experiment 6: Mechanistic Generative Cascade vs. Monolithic MS-Trained Models (100% Full Proteomes).

Tests the explicit causal biological + analytical pathway:
  Stage 1: mRNA Supply (Bulk Gene TPM -> Coding-Transcript & Paralog Peptide TPM)
  Stage 2: Protein Supply (Nascent Protein Synthesis [Peptide TPM x SimpleTE] vs.
           Steady-State MS Protein Abundance [Bekker-Jensen 2017 / CCLE Nusinow 2020])
  Stage 3: Peptide Generation (Pure In-Vitro Antigen Processing: Pepsickle N+C + Internal Survival +
           NetCleave_I + DeepTAP + HumanTAPSMM + ERAMER Precursor/Internal + CTSL + NRDC,
           vs. MS-trained MHCflurry 15-aa Processing diagnostic)
  Stage 4: pMHC Presentation (Pure In-Vitro Binding Affinity [NetMHCpan 4.2 BA + MHCflurry BA] +
           Complex Stability [NetMHCstabpan 1.0 %Rank & Thalf(h)] + Peptide Length Prior + HLA-C 0.50)
  Stage 5: Explicit Mass Spectrometry Observability P(MS detected | presented, sequence)
           (Biophysical 8-feature LC-MS model & 20-AA composition LC-MS model, fitted STRICTLY on
           Discovery NUT Carcinoma strong in-vitro binders NetMHCpan 4.2 BA <= 0.50%!)

Compares the full factorized mechanistic cascade (Stages 1-4 pure presentation vs. Stages 1-5 + MS
observability) head-to-head against flank-blind (NetMHCpan 4.2 EL, MHCPrime) and flanked integrated
MS-trained models (MHCflurry 2.5.45 15-aa Flanks, HLApollo 10-aa Flanks, Open-Source & Three-Model
Ensembles) across:
  - Discovery Cohort: NUT Carcinoma MS Bioworks (alkylated Orbitrap Astral), NUT Carcinoma Biognosys
    (un-alkylated DIA), NUT CTAs/NUTM1, and 40 Targeted PRM copy-number measurements
  - Held-Out Blind Validation Vault: COLO829 & HCC1395 Full Non-CTA Proteome (3.58M rows + P@500),
    487 Curated CTAs, 1,362 SEQC2 Somatic Mutations, and Cysteine Top-1%/Top-5% fairness!
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark_common import (
    MutationAggregator,
    default_cache_dir,
    default_hitlist_dir,
    default_results_dir,
)

CACHE = default_cache_dir()
UNIFIED = CACHE / "unified_full_proteome_v1"
STAB_DIR = CACHE / "netmhcstabpan_v1"
SOMATIC = CACHE / "somatic_mutants_v1"
HITLIST = default_hitlist_dir()
BJ_PATH = HITLIST / "bekker_jensen_2017_protein_abundance.csv.gz"
CCLE_PATH = HITLIST / "ccle_nusinow_2020.csv.gz"
OUT_JSON = default_results_dir() / "mechanistic_cascade_100pct.json"

AA_LIST = list("ACDEFGHIKLMNPQRSTVWY")
KD_HYDRO = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}


def inv_r(pct: np.ndarray, floor: float = 0.01) -> np.ndarray:
    x = np.maximum(np.asarray(pct, dtype=np.float64), 0.0) + floor
    return np.where(np.isfinite(pct), 1.0 / x, np.nan)


def locus_w(alleles: pd.Series, c_w: float = 0.50) -> np.ndarray:
    s = alleles.fillna("").astype(str)
    return np.where((s.str.startswith("HLA-C") | s.str.startswith("C*")).to_numpy(), c_w, 1.0)


def p500(y: np.ndarray, s: np.ndarray) -> float:
    idx = np.argpartition(-s, min(500, len(s) - 1))[:500]
    return float(100.0 * y[idx].mean())


def load_proteomics_maps() -> tuple[dict[str, float], dict[str, float], dict[str, float]]:
    bj = pd.read_csv(BJ_PATH)
    # Use unenriched whole-proteome runs for unbiased steady-state abundance
    bj_u = bj[bj["enrichment"] == "none"]
    bj_g = bj_u.groupby("gene_symbol").agg(
        log2_int=("log2_intensity", "median"),
        pct=("abundance_percentile", "median"),
    )
    # Standardize log2_intensity (z-score) & abundance_percentile (0..1)
    bj_z = ((bj_g["log2_int"] - bj_g["log2_int"].mean()) / bj_g["log2_int"].std()).to_dict()
    bj_pct = bj_g["pct"].to_dict()

    ccle = pd.read_csv(CCLE_PATH)
    ccle_g = ccle.groupby("gene_symbol")["abundance_log2_normalized"].median()
    ccle_z = ((ccle_g - ccle_g.mean()) / ccle_g.std()).to_dict()
    return bj_z, bj_pct, ccle_z


def compute_seq_ms_features(peptides: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    """Compute vectorized LC-MS biophysical (8 features) & full AA composition (24 features) matrices."""
    # Convert to fixed bytes array for super-fast numpy computation across millions of peptides!
    arr = peptides.astype(str).to_numpy()
    n = len(arr)
    lens = np.array([len(s) for s in arr], dtype=np.float32)

    # Vectorized ASCII byte counting via padded uint8 buffer
    max_l = int(lens.max()) if n > 0 else 15
    buf = np.zeros((n, max_l), dtype=np.uint8)
    for i, s in enumerate(arr):
        b = s.encode("ascii", errors="ignore")
        buf[i, : len(b)] = np.frombuffer(b, dtype=np.uint8)

    counts = {}
    for aa in AA_LIST:
        counts[aa] = (buf == ord(aa)).sum(axis=1).astype(np.float32)

    gravy = np.zeros(n, dtype=np.float32)
    for aa, hv in KD_HYDRO.items():
        gravy += counts[aa] * hv
    gravy /= np.maximum(lens, 1.0)

    n_cys = counts["C"]
    n_met = counts["M"]
    n_basic = counts["K"] + counts["R"] + counts["H"]
    n_acidic = counts["D"] + counts["E"]
    n_pro = counts["P"]
    n_arom = counts["W"] + counts["Y"] + counts["F"]

    # 8 interpretable physical LC-MS features
    X_phys = np.column_stack([
        n_cys,
        n_met,
        gravy,
        gravy ** 2,
        n_basic,
        n_acidic,
        n_pro,
        n_arom,
    ]).astype(np.float64)

    # 24 rich sequence LC-MS features: 20 AA fractions + GRAVY + GRAVY^2 + net_charge + C>0 indicator
    aa_fracs = [counts[aa] / np.maximum(lens, 1.0) for aa in AA_LIST]
    X_full = np.column_stack([
        *aa_fracs,
        gravy,
        gravy ** 2,
        n_basic - n_acidic,
        (n_cys > 0).astype(np.float32),
    ]).astype(np.float64)
    return X_phys, X_full


def load_cell_df(cell: str, bj_z: dict[str, float], bj_pct: dict[str, float], ccle_z: dict[str, float]) -> pd.DataFrame:
    df = pd.read_parquet(UNIFIED / f"{cell}_full_proteome.parquet")
    st_p = STAB_DIR / f"{cell}_full_proteome_netmhcstabpan.parquet"
    st = pd.read_parquet(st_p)
    assert len(st) == len(df) and (st["peptide"].to_numpy() == df["peptide"].to_numpy()).all(), f"Alignment mismatch on {cell}"
    for c in st.columns:
        if c != "peptide":
            df[c] = st[c].to_numpy()
    df["bj_z"] = df["primary_gene"].map(bj_z).astype(np.float32)
    df["bj_pct"] = df["primary_gene"].map(bj_pct).astype(np.float32)
    df["ccle_z"] = df["primary_gene"].map(ccle_z).astype(np.float32)
    return df


def load_somatic_df(cell: str, bj_z: dict[str, float], bj_pct: dict[str, float], ccle_z: dict[str, float]) -> pd.DataFrame:
    df = pd.read_parquet(SOMATIC / f"{cell}_somatic_all_scores.parquet")
    st = pd.read_parquet(STAB_DIR / f"{cell}_somatic_netmhcstabpan.parquet")
    st_dedup = st.drop_duplicates("peptide").set_index("peptide")
    sub = df[df["in_tierB"] == 1].reset_index(drop=True)
    for c in st_dedup.columns:
        sub[c] = sub["peptide"].map(st_dedup[c]).to_numpy()
    gene_col = "gene" if "gene" in sub.columns else ("primary_gene" if "primary_gene" in sub.columns else None)
    if gene_col:
        sub["bj_z"] = sub[gene_col].map(bj_z).astype(np.float32)
        sub["bj_pct"] = sub[gene_col].map(bj_pct).astype(np.float32)
        sub["ccle_z"] = sub[gene_col].map(ccle_z).astype(np.float32)
    else:
        sub["bj_z"] = np.nan
        sub["bj_pct"] = np.nan
        sub["ccle_z"] = np.nan
    return sub


def fit_discovery_mechanistic_models(nut_dfs: dict[str, pd.DataFrame]) -> dict:
    """Fit ALL mechanistic weights strictly on Discovery NUT Carcinoma (ZERO COLO829/HCC1395 data!)."""
    print("Fitting mechanistic length prior, processing weights, protein-abundance modifier, & MS observability strictly on Discovery NUT Carcinoma...", flush=True)
    # 1. Peptide length prior P(MS+ | len, BA <= 0.5%) on NUT Carcinoma MS Bioworks & Biognosys
    len_rates_ast: dict[int, float] = {}
    len_rates_bgs: dict[int, float] = {}
    for L in (8, 9, 10, 11, 12):
        num_a, den_a, num_b, den_b = 0.0, 0.0, 0.0, 0.0
        for cell, df in nut_dfs.items():
            m = (df["is_cta"] == 0) & (df["nmp42_ba_pct"] <= 0.5) & (df["length"] == L)
            num_a += float(df.loc[m, "is_ms_bioworks_astral"].sum())
            den_a += float(m.sum())
            if df["is_ms_biognosys"].sum() > 0:
                num_b += float(df.loc[m, "is_ms_biognosys"].sum())
                den_b += float(m.sum())
        len_rates_ast[L] = num_a / max(den_a, 1.0)
        len_rates_bgs[L] = num_b / max(den_b, 1.0)
    # Normalize relative to 9-mer = 1.0
    len_prior = {L: float(0.5 * (len_rates_ast[L] / len_rates_ast[9]) + 0.5 * (len_rates_bgs[L] / len_rates_bgs[9])) for L in (8, 9, 10, 11, 12)}
    print("  Discovery length prior (relative to 9-mer=1.0):", {L: round(v, 3) for L, v in len_prior.items()}, flush=True)

    # 2. Pool Discovery strong in-vitro binders (NetMHCpan 4.2 BA <= 0.5%, peptide_tpm >= 1.0)
    #    to fit: (a) Pure In-Vitro Processing logistic model, (b) Biophysical LC-MS Observability (8 features)
    #    & Full AA-Composition LC-MS Observability (24 features) on BOTH workflows!
    proc_cols = [
        "pep_human_nterm_cterm",
        "pep_human_internal_survival",
        "netcleave_i",
        "tap_max_k0_4",
        "tapsmm_max_k0_4",
        "eramer_mean_34",
        "eramer_internal_k0",
        "ctsl_cfl",
        "nrdc_dibasic",
    ]

    Xp_ast_list, Xf_ast_list, Xproc_ast_list, y_ast_list, xprot_ast_list = [], [], [], [], []
    Xp_bgs_list, Xf_bgs_list, y_bgs_list = [], [], []
    rng = np.random.default_rng(42)

    for cell, df in nut_dfs.items():
        m = (df["is_cta"] == 0) & (df["nmp42_ba_pct"] <= 0.5) & (df["peptide_tpm"] >= 1.0)
        sub = df.loc[m].reset_index(drop=True)
        # Keep all positives + random 120k negatives per cell for fast, balanced-enough logistic fitting
        y_a = sub["is_ms_bioworks_astral"].to_numpy(np.int8)
        pos_i = np.nonzero(y_a == 1)[0]
        neg_i = np.nonzero(y_a == 0)[0]
        if len(neg_i) > 120000:
            neg_i = rng.choice(neg_i, size=120000, replace=False)
        keep_a = np.sort(np.concatenate([pos_i, neg_i]))
        sub_a = sub.iloc[keep_a]
        xp, xf = compute_seq_ms_features(sub_a["peptide"])
        Xp_ast_list.append(xp)
        Xf_ast_list.append(xf)
        # In-vitro processing features
        pmat = np.column_stack([
            np.nan_to_num(sub_a[c].to_numpy(np.float64), nan=float(np.nanmedian(sub_a[c]))) for c in proc_cols
        ])
        Xproc_ast_list.append(pmat)
        # Protein abundance vs mRNA residual check
        log_sup = np.log2(1.0 + sub_a["peptide_tpm"].to_numpy(np.float64) * np.exp(0.5 * np.nan_to_num(sub_a["simple_te_human"].to_numpy(np.float64), nan=0.0)))
        bj_z = np.nan_to_num(sub_a["bj_z"].to_numpy(np.float64), nan=0.0)
        bj_has = sub_a["bj_z"].notna().to_numpy(np.float64)
        xprot_ast_list.append(np.column_stack([log_sup, bj_z, bj_has]))
        y_ast_list.append(sub_a["is_ms_bioworks_astral"].to_numpy(np.int8))

        if sub["is_ms_biognosys"].sum() > 0:
            y_b = sub["is_ms_biognosys"].to_numpy(np.int8)
            pos_b = np.nonzero(y_b == 1)[0]
            neg_b = np.nonzero(y_b == 0)[0]
            if len(neg_b) > 120000:
                neg_b = rng.choice(neg_b, size=120000, replace=False)
            keep_b = np.sort(np.concatenate([pos_b, neg_b]))
            sub_b = sub.iloc[keep_b]
            xpb, xfb = compute_seq_ms_features(sub_b["peptide"])
            Xp_bgs_list.append(xpb)
            Xf_bgs_list.append(xfb)
            y_bgs_list.append(sub_b["is_ms_biognosys"].to_numpy(np.int8))

    Xp_ast = np.vstack(Xp_ast_list)
    Xf_ast = np.vstack(Xf_ast_list)
    Xproc_ast = np.vstack(Xproc_ast_list)
    Xprot_ast = np.vstack(xprot_ast_list)
    y_ast = np.concatenate(y_ast_list)

    Xp_bgs = np.vstack(Xp_bgs_list)
    Xf_bgs = np.vstack(Xf_bgs_list)
    y_bgs = np.concatenate(y_bgs_list)

    def _fit_lr(X: np.ndarray, y: np.ndarray, C: float = 0.5) -> tuple[StandardScaler, LogisticRegression]:
        sc = StandardScaler().fit(X)
        lr = LogisticRegression(C=C, max_iter=500)
        lr.fit(sc.transform(X), y)
        return sc, lr

    sc_proc, lr_proc = _fit_lr(Xproc_ast, y_ast, C=0.2)
    sc_prot, lr_prot = _fit_lr(Xprot_ast, y_ast, C=0.5)
    sc_phys_ast, lr_phys_ast = _fit_lr(Xp_ast, y_ast, C=0.5)
    sc_full_ast, lr_full_ast = _fit_lr(Xf_ast, y_ast, C=0.2)
    sc_phys_bgs, lr_phys_bgs = _fit_lr(Xp_bgs, y_bgs, C=0.5)
    sc_full_bgs, lr_full_bgs = _fit_lr(Xf_bgs, y_bgs, C=0.2)

    phys_names = ["n_Cys", "n_Met", "GRAVY", "GRAVY^2", "n_Basic(KRH)", "n_Acidic(DE)", "n_Pro", "n_Aromatic(WYF)"]
    print("  In-vitro Processing LR betas (Discovery NUT MS Bioworks):", {c: round(float(b), 3) for c, b in zip(proc_cols, lr_proc.coef_[0])}, flush=True)
    print("  Protein Abundance LR betas [log2_nascent_synth, bj_z, bj_detected]:", [round(float(b), 3) for b in lr_prot.coef_[0]], flush=True)
    print("  Biophysical MS Bias LR betas (NUT MS Bioworks Alkylated):  ", {c: round(float(b), 3) for c, b in zip(phys_names, lr_phys_ast.coef_[0])}, flush=True)
    print("  Biophysical MS Bias LR betas (NUT Biognosys Un-Alkylated):", {c: round(float(b), 3) for c, b in zip(phys_names, lr_phys_bgs.coef_[0])}, flush=True)

    return {
        "len_prior": len_prior,
        "proc_cols": proc_cols,
        "proc_medians": [float(np.median(Xproc_ast[:, j])) for j in range(len(proc_cols))],
        "sc_proc": sc_proc, "lr_proc": lr_proc,
        "sc_phys_ast": sc_phys_ast, "lr_phys_ast": lr_phys_ast,
        "sc_full_ast": sc_full_ast, "lr_full_ast": lr_full_ast,
        "sc_phys_bgs": sc_phys_bgs, "lr_phys_bgs": lr_phys_bgs,
        "sc_full_bgs": sc_full_bgs, "lr_full_bgs": lr_full_bgs,
        "diagnostics": {
            "len_prior": len_prior,
            "proc_betas": {c: float(b) for c, b in zip(proc_cols, lr_proc.coef_[0])},
            "prot_betas": {c: float(b) for c, b in zip(["log2_nascent_synth", "bj_steady_state_z", "bj_detected"], lr_prot.coef_[0])},
            "ms_phys_betas_ms_bioworks_alkylated": {c: float(b) for c, b in zip(phys_names, lr_phys_ast.coef_[0])},
            "ms_phys_betas_biognosys_unalkylated": {c: float(b) for c, b in zip(phys_names, lr_phys_bgs.coef_[0])},
        },
    }


def score_cascade(df: pd.DataFrame, fitted: dict, *, tpm_col: str, te_col: str) -> dict[str, np.ndarray]:
    n = len(df)
    bulk_tpm = df["bulk_gene_tpm" if "bulk_gene_tpm" in df.columns else tpm_col].fillna(0.0).to_numpy(np.float64)
    pep_tpm = df[tpm_col].fillna(0.0).to_numpy(np.float64)
    te = df[te_col].to_numpy(np.float64) if te_col in df.columns else np.full(n, np.nan)
    nascent = pep_tpm * np.where(np.isfinite(te), np.exp(0.5 * te), 1.0)

    sup_bulk = np.log2(1.0 + np.maximum(bulk_tpm, 0.0))
    sup_pep = np.log2(1.0 + np.maximum(pep_tpm, 0.0))
    sup_nascent = np.log2(1.0 + np.maximum(nascent, 0.0))

    # Steady-state protein abundance (Bekker-Jensen 2017 & CCLE Nusinow 2020)
    bj_z = df["bj_z"].to_numpy(np.float64)
    bj_pct = df["bj_pct"].to_numpy(np.float64)
    ccle_z = df["ccle_z"].to_numpy(np.float64)
    # Neutral 1.0 when gene is absent from reference normal-line proteomics (e.g. CTAs!)
    bj_mult = np.where(np.isfinite(bj_z), np.exp(0.25 * np.clip(bj_z, -3.0, 3.0)), 1.0)
    bj_mult_strong = np.where(np.isfinite(bj_z), np.exp(0.50 * np.clip(bj_z, -3.0, 3.0)), 1.0)
    bj_only = np.where(np.isfinite(bj_pct), 0.1 + bj_pct, 0.1)
    ccle_mult = np.where(np.isfinite(ccle_z), np.exp(0.25 * np.clip(ccle_z, -3.0, 3.0)), 1.0)
    sup_nascent_plus_bj = np.log2(1.0 + np.maximum(nascent * bj_mult, 0.0))
    sup_nascent_plus_bj_strong = np.log2(1.0 + np.maximum(nascent * bj_mult_strong, 0.0))
    sup_nascent_plus_ccle = np.log2(1.0 + np.maximum(nascent * ccle_mult, 0.0))

    # Pure In-Vitro Binding Affinity & Complex Stability (ZERO MS-EL data!)
    lw_nmp_ba = locus_w(df["nmp42_ba_best_allele"])
    lw_mf_ba = locus_w(df["mf_flank_best_allele"])
    lw_stab = locus_w(df["netmhcstabpan_best_allele"])

    ir_nmp_ba = inv_r(df["nmp42_ba_pct"].to_numpy(np.float64), 0.01)
    ir_mf_ba = inv_r(df["mf_flank_aff_pct" if "mf_flank_aff_pct" in df.columns else "mf_aff_pct"].to_numpy(np.float64), 0.01)
    ir_ba_gm = np.where(np.isfinite(ir_mf_ba), np.sqrt(ir_nmp_ba * ir_mf_ba), ir_nmp_ba)
    lw_ba = 0.5 * lw_nmp_ba + 0.5 * lw_mf_ba

    stab_pr = df["netmhcstabpan_pr"].to_numpy(np.float64)
    stab_hl = df["netmhcstabpan_hl"].to_numpy(np.float64)
    stab_ba_pr = df["netmhcstabpan_on_ba_allele_pr"].to_numpy(np.float64)
    stab_ba_hl = df["netmhcstabpan_on_ba_allele_hl"].to_numpy(np.float64)

    # Note: NetMHCstabpan covers 8-11mers; for 12-mers fall back cleanly to BA-only (neutral stability)
    ir_stab = inv_r(stab_pr, 0.05)
    ir_stab_ba_al = inv_r(stab_ba_pr, 0.05)
    hl_term = np.where(np.isfinite(stab_hl), np.log1p(np.maximum(stab_hl, 0.0)), np.nan)

    # BA + Stability combinations (Rasmussen et al. 2016 style: 80% BA + 20% Stab, 65/35, 50/50)
    ba_stab_65_35 = np.where(np.isfinite(ir_stab), (ir_ba_gm ** 0.65) * (ir_stab ** 0.35), ir_ba_gm * 0.5)
    ba_stab_50_50 = np.where(np.isfinite(ir_stab), (ir_ba_gm ** 0.50) * (ir_stab ** 0.50), ir_ba_gm * 0.5)
    ba_stab_sameal = np.where(np.isfinite(ir_stab_ba_al), (ir_ba_gm ** 0.65) * (ir_stab_ba_al ** 0.35), ir_ba_gm * 0.5)
    lw_ba_stab = np.where(np.isfinite(ir_stab), 0.65 * lw_ba + 0.35 * lw_stab, lw_ba)

    # Peptide length biophysical prior (fitted on Discovery NUT Carcinoma)
    lp = fitted["len_prior"]
    lens = df["length"].to_numpy(np.int32)
    len_w = np.array([lp.get(int(L), 0.15) for L in lens], dtype=np.float64)

    # Stage 3: Pure In-Vitro Antigen Processing (ZERO MS-EL data!)
    pep_nc = np.clip(np.nan_to_num(df["pep_human_nterm_cterm"].to_numpy(np.float64), nan=0.5), 0.05, 1.0)
    pep_surv = np.clip(np.nan_to_num(df["pep_human_internal_survival"].to_numpy(np.float64), nan=0.5), 0.05, 1.0)
    netclv = np.clip(np.nan_to_num(df["netcleave_i"].to_numpy(np.float64), nan=0.5), 0.05, 1.0)
    deeptap = np.clip(np.nan_to_num(df["tap_max_k0_4"].to_numpy(np.float64), nan=0.5), 0.05, 1.0)
    tapsmm = np.clip(np.nan_to_num(df["tapsmm_max_k0_4"].to_numpy(np.float64), nan=0.5), 0.05, 1.0)
    eram = np.clip(np.nan_to_num(df["eramer_mean_34"].to_numpy(np.float64), nan=0.5), 0.05, 1.0)
    mf_proc = np.clip(np.nan_to_num(df["mf_flank_proc"].to_numpy(np.float64), nan=0.5), 0.05, 1.0)

    # Fitted multi-tool in-vitro processing probability P(processed | seq, flanks) from Discovery LR
    pmat = np.column_stack([
        np.nan_to_num(df[c].to_numpy(np.float64), nan=med)
        for c, med in zip(fitted["proc_cols"], fitted["proc_medians"])
    ])
    p_proc_invitro = fitted["lr_proc"].predict_proba(fitted["sc_proc"].transform(pmat))[:, 1]
    # Convert logistic odds ratio (relative to baseline rate) into positive multiplicative factor
    proc_odds_invitro = p_proc_invitro / np.maximum(1.0 - p_proc_invitro, 1e-6)
    proc_odds_invitro = proc_odds_invitro / np.median(proc_odds_invitro)

    # Stage 5: Explicit LC-MS Observability P(MS | presented, seq) — BOTH workflows!
    X_phys, X_full = compute_seq_ms_features(df["peptide"])
    p_ms_phys_ast = fitted["lr_phys_ast"].predict_proba(fitted["sc_phys_ast"].transform(X_phys))[:, 1]
    p_ms_full_ast = fitted["lr_full_ast"].predict_proba(fitted["sc_full_ast"].transform(X_full))[:, 1]
    p_ms_phys_bgs = fitted["lr_phys_bgs"].predict_proba(fitted["sc_phys_bgs"].transform(X_phys))[:, 1]
    p_ms_full_bgs = fitted["lr_full_bgs"].predict_proba(fitted["sc_full_bgs"].transform(X_full))[:, 1]

    # Convert to relative odds factor (centered at median = 1.0) so it multiplies cleanly with inv_rank!
    def _rel_odds(p: np.ndarray) -> np.ndarray:
        o = p / np.maximum(1.0 - p, 1e-6)
        return o / np.median(o)

    ms_phys_ast = _rel_odds(p_ms_phys_ast)
    ms_full_ast = _rel_odds(p_ms_full_ast)
    ms_phys_bgs = _rel_odds(p_ms_phys_bgs)
    ms_full_bgs = _rel_odds(p_ms_full_bgs)

    # Reference Monolithic MS-Trained Models (for side-by-side comparison!)
    ir_nmp_el = inv_r(df["nmp42_el_pct"].to_numpy(np.float64), 0.01)
    lw_nmp_el = locus_w(df["nmp42_el_best_allele"])
    mf_nf_pct_col = "mf_noflank_pres_pct" if "mf_noflank_pres_pct" in df.columns else ("mf_pres_pct" if "mf_pres_pct" in df.columns else "mf_flank_pres_pct")
    mf_nf_al_col = "mf_noflank_best_allele" if "mf_noflank_best_allele" in df.columns else ("mf_best_allele" if "mf_best_allele" in df.columns else "mf_flank_best_allele")
    ir_mf_nf = inv_r(df[mf_nf_pct_col].to_numpy(np.float64), 0.01)
    lw_mf_nf = locus_w(df[mf_nf_al_col])
    ir_mf_fl = inv_r(df["mf_flank_pres_pct"].to_numpy(np.float64), 0.01)
    lw_mf_fl = locus_w(df["mf_flank_best_allele"])
    ir_prime = inv_r(df["mhcprime_pct"].to_numpy(np.float64), 0.01)
    lw_prime = locus_w(df["mhcprime_best_allele"])
    ir_ap = inv_r(df["hlapollo_global_pct"].to_numpy(np.float64), 0.01)
    lw_ap = locus_w(df["hlapollo_global_best_allele"])

    lw_fp = np.where(np.isfinite(ir_prime), 0.60 * lw_mf_fl + 0.40 * lw_prime, lw_mf_fl)
    core_open = np.where(np.isfinite(ir_prime), (ir_mf_fl ** 0.60) * (ir_prime ** 0.40), ir_mf_fl) * (pep_nc ** 0.15)
    core_open_soft = lw_fp * (0.90 * core_open + 0.10 * ir_mf_ba)
    lw_3 = np.where(np.isfinite(ir_ap) & np.isfinite(ir_prime), 0.50 * lw_mf_fl + 0.33 * lw_prime + 0.17 * lw_ap, lw_fp)
    core_3 = np.where(np.isfinite(ir_ap) & np.isfinite(ir_prime), (ir_mf_fl ** 0.50) * (ir_prime ** 0.33) * (ir_ap ** 0.17), core_open) * (pep_nc ** 0.15)
    core_3_soft = lw_3 * (0.90 * core_3 + 0.10 * ir_nmp_ba)

    # Pure Biophysical Presentation Core (Stages 1-4, ZERO MS-EL training data!)
    mech_core_ba_stab_len = lw_ba_stab * ba_stab_65_35 * len_w
    mech_stage14_simple = mech_core_ba_stab_len * (pep_nc ** 0.50) * (deeptap ** 0.25) * sup_nascent
    mech_stage14_full_invitro = mech_core_ba_stab_len * (proc_odds_invitro ** 0.75) * sup_nascent
    mech_stage14_full_invitro_bj = mech_core_ba_stab_len * (proc_odds_invitro ** 0.75) * sup_nascent_plus_bj
    mech_stage14_with_mfproc = mech_core_ba_stab_len * (mf_proc ** 1.00) * sup_nascent

    return {
        # --- STAGE 1 & 2: mRNA -> Nascent Synthesis vs Steady-State Protein Abundance (on fixed BA) ---
        "S1_0 | Pure In-Vitro BA (Zero RNA, NetMHCpan + MHCflurry BA)":         lw_ba * ir_ba_gm,
        "S1_1 | BA x Bulk Gene TPM (log2)":                                     lw_ba * ir_ba_gm * sup_bulk,
        "S1_2 | BA x Peptide TPM (Coding Isoform & Paralog Sum)":               lw_ba * ir_ba_gm * sup_pep,
        "S2_1 | BA x Nascent Protein Synthesis (Peptide TPM x SimpleTE)":       lw_ba * ir_ba_gm * sup_nascent,
        "S2_2 | BA x Steady-State Protein Abundance Alone (Bekker-Jensen)":     lw_ba * ir_ba_gm * bj_only,
        "S2_3 | BA x Nascent Synthesis x Bekker-Jensen Abundance (w=0.25)":     lw_ba * ir_ba_gm * sup_nascent_plus_bj,
        "S2_4 | BA x Nascent Synthesis x Bekker-Jensen Abundance (w=0.50)":     lw_ba * ir_ba_gm * sup_nascent_plus_bj_strong,
        "S2_5 | BA x Nascent Synthesis x CCLE Proteomics (w=0.25)":             lw_ba * ir_ba_gm * sup_nascent_plus_ccle,

        # --- STAGE 4A: Adding Biophysical pMHC Stability (NetMHCstabpan 1.0) & Length Prior ---
        "S4_0 | NetMHCstabpan 1.0 Alone (Stability %Rank x Nascent Synth.)":    lw_stab * np.nan_to_num(ir_stab, nan=0.0) * sup_nascent,
        "S4_1 | NetMHCpan 4.2 BA + NetMHCstabpan (65/35) x Nascent Synth.":     lw_ba_stab * np.where(np.isfinite(ir_stab), (ir_nmp_ba ** 0.65) * (ir_stab ** 0.35), ir_nmp_ba * 0.5) * sup_nascent,
        "S4_2 | Dual BA (NMP+MF) + NetMHCstabpan (65/35) x Nascent Synth.":     lw_ba_stab * ba_stab_65_35 * sup_nascent,
        "S4_3 | Dual BA + NetMHCstabpan Same-Allele (65/35) x Nascent Synth.":  lw_ba * ba_stab_sameal * sup_nascent,
        "S4_4 | Dual BA + NetMHCstabpan (50/50) x Nascent Synth.":              lw_ba_stab * ba_stab_50_50 * sup_nascent,
        "S4_5 | Dual BA + NetMHCstabpan (65/35) x Length Prior x Nascent":      mech_core_ba_stab_len * sup_nascent,

        # --- STAGE 3 + 4: Adding Pure In-Vitro Antigen Processing (ZERO MS-EL Training!) ---
        "S3_1 | BA+Stab+Len x Pepsickle N+C x Nascent Synth.":                  mech_core_ba_stab_len * (pep_nc ** 0.75) * sup_nascent,
        "S3_2 | BA+Stab+Len x (Pepsickle + DeepTAP) x Nascent Synth.":          mech_stage14_simple,
        "S3_3 | FULL MECHANISTIC (Stages 1-4: Full In-Vitro Proc, ZERO MS-EL)": mech_stage14_full_invitro,
        "S3_4 | FULL MECHANISTIC (Stages 1-4 + Bekker-Jensen Prot. Abund.)":    mech_stage14_full_invitro_bj,
        "S3_5 | Diagnostic: BA+Stab+Len x MHCflurry 15-aa Processing x Nascent":mech_stage14_with_mfproc,

        # --- STAGE 5: Adding Explicit LC-MS Observability P(MS | presented, seq) ---
        "S5_1 | Full Mechanistic (1-4) x Biophysical MS Bias (8-feat, Alkylated)":     mech_stage14_full_invitro * (ms_phys_ast ** 0.75),
        "S5_1b | Full Mechanistic (1-4) x Full 20-AA MS Bias (Alkylated)":             mech_stage14_full_invitro * (ms_full_ast ** 0.75),
        "S5_2 | Full Mechanistic (1-4) x Biophysical MS Bias (8-feat, Un-Alkylated)":  mech_stage14_full_invitro * (ms_phys_bgs ** 0.75),
        "S5_3 | Full Mechanistic (1-4) x Full 20-AA MS Bias (Un-Alkylated)":           mech_stage14_full_invitro * (ms_full_bgs ** 0.75),
        "S5_4 | Full Mechanistic (1-4 + BJ Prot.) x Full 20-AA MS Bias (Un-Alk.)":     mech_stage14_full_invitro_bj * (ms_full_bgs ** 0.75),
        "S5_5 | Diagnostic: BA+Stab+Len x MF-Proc x Full 20-AA MS Bias (Un-Alk.)":     mech_stage14_with_mfproc * (ms_full_bgs ** 0.75),

        # --- INTEGRATED MS-TRAINED COMPARATORS (Flank-Blind vs Flanked vs Ensembles) ---
        "MS_1 | Flank-Blind MS-Trained: NetMHCpan 4.2 EL x Nascent Synth.":            lw_nmp_el * ir_nmp_el * sup_nascent,
        "MS_2 | Flank-Blind MS-Trained: MHCflurry 2.5.45 No-Flank x Nascent":          lw_mf_nf * ir_mf_nf * sup_nascent,
        "MS_3 | Flank-Blind MS-Trained: MHCPrime Conformer x Nascent":                 lw_prime * ir_prime * sup_nascent,
        "MS_4 | Flanked MS-Trained: MHCflurry 2.5.45 (15-aa Flanks) x Nascent":        lw_mf_fl * ir_mf_fl * sup_nascent,
        "MS_5 | Flanked MS-Trained: HLApollo (10-aa Flanks) x Nascent":                lw_ap * ir_ap * sup_nascent,
        "MS_6 | Frozen Open-Source Ensemble (MHCflurry x MHCPrime x Pepsickle)":       core_open_soft * sup_nascent,
        "MS_7 | Frozen Three-Model Ensemble (+HLApollo)":                              core_3_soft * sup_nascent,

        # --- BONUS: Does NetMHCstabpan or Steady-State Proteomics Lift Monolithic Ensembles? ---
        "BN_1 | Open-Source Ensemble + 15% NetMHCstabpan":                             lw_fp * np.where(np.isfinite(ir_stab), (core_open ** 0.85) * (ir_stab ** 0.15), core_open) * sup_nascent,
        "BN_2 | Open-Source Ensemble + Bekker-Jensen Steady-State Abundance (w=0.25)": core_open_soft * sup_nascent_plus_bj,
        "BN_3 | Open-Source Ensemble + Un-Alkylated 20-AA MS Bias":                    core_open_soft * sup_nascent * (ms_full_bgs ** 0.35),
        "BN_4 | Three-Model Ensemble + Bekker-Jensen Steady-State Abundance (w=0.25)": core_3_soft * sup_nascent_plus_bj,
    }


def cys_audit(df: pd.DataFrame, score: np.ndarray) -> tuple[float, float]:
    m = (df["is_cta"] == 0).to_numpy() & (df["nmp42_ba_pct"].to_numpy(np.float64) <= 0.5)
    sc = np.nan_to_num(score[m], nan=-1e9)
    has_c = df.loc[m, "peptide"].str.contains("C", regex=False).to_numpy()
    t1 = np.percentile(sc, 99.0)
    t5 = np.percentile(sc, 95.0)
    r1 = float((sc[has_c] >= t1).mean() / max((sc[~has_c] >= t1).mean(), 1e-9))
    r5 = float((sc[has_c] >= t5).mean() / max((sc[~has_c] >= t5).mean(), 1e-9))
    return r1, r5


def main() -> None:
    t0 = time.perf_counter()
    bj_z, bj_pct, ccle_z = load_proteomics_maps()

    # Load Discovery NUT Carcinoma first -> fit ALL mechanistic models strictly on Discovery!
    nut_dfs = {cell: load_cell_df(cell, bj_z, bj_pct, ccle_z) for cell in ("TC_797", "10_15", "14169", "PER403")}
    fitted = fit_discovery_mechanistic_models(nut_dfs)

    metrics: dict[str, dict[str, list[float]]] = {}

    def rec(m: str, k: str, v: float) -> None:
        metrics.setdefault(m, {}).setdefault(k, []).append(float(v))

    # 1. Evaluate on Discovery NUT Carcinoma (MS Bioworks, Biognosys, CTAs, PRM)
    for cell, df in nut_dfs.items():
        scores = score_cascade(df, fitted, tpm_col="peptide_tpm", te_col="simple_te_human")
        noncta = (df["is_cta"] == 0).to_numpy()
        cta = (df["is_cta"] == 1).to_numpy()
        y_ast = df["is_ms_bioworks_astral"].to_numpy(np.int8)
        y_bgs = df["is_ms_biognosys"].to_numpy(np.int8)
        prm_m = df["prm_copy_number_per_cell"].notna().to_numpy()
        prm_y = df.loc[prm_m, "prm_copy_number_per_cell"].to_numpy(np.float64)
        for m, s in scores.items():
            sc = np.nan_to_num(s, nan=-1e9)
            rec(m, "nut_astral", average_precision_score(y_ast[noncta], sc[noncta]))
            rec(m, "nut_astral_auroc", roc_auc_score(y_ast[noncta], sc[noncta]))
            if y_bgs[noncta].sum() > 0:
                rec(m, "nut_bgs", average_precision_score(y_bgs[noncta], sc[noncta]))
            if y_ast[cta].sum() > 0:
                rec(m, "nut_cta", average_precision_score(y_ast[cta], sc[cta]))
            r = spearmanr(sc[prm_m], prm_y).statistic
            if np.isfinite(r):
                rec(m, "prm_rho", r)
        del scores
    del nut_dfs

    # 2. Evaluate FROZEN on Held-Out Blind Validation Vault (COLO829 & HCC1395)
    for cell in ("COLO829", "HCC1395"):
        df = load_cell_df(cell, bj_z, bj_pct, ccle_z)
        scores = score_cascade(df, fitted, tpm_col="peptide_tpm", te_col="simple_te_human")
        noncta = (df["is_cta"] == 0).to_numpy()
        cta = (df["is_cta"] == 1).to_numpy()
        y = df["is_ms_biognosys"].to_numpy(np.int8)
        for m, s in scores.items():
            sc = np.nan_to_num(s, nan=-1e9)
            rec(m, "blind_full", average_precision_score(y[noncta], sc[noncta]))
            rec(m, "blind_full_auroc", roc_auc_score(y[noncta], sc[noncta]))
            rec(m, "blind_p500", p500(y[noncta], sc[noncta]))
            rec(m, "blind_cta", average_precision_score(y[cta], sc[cta]))
            c1, c5 = cys_audit(df, sc)
            rec(m, "cys_1pct", c1)
            rec(m, "cys_5pct", c5)
        del df, scores

    # 3. Evaluate FROZEN on Held-Out 1,362 SEQC2 Somatic Mutations
    for cell in ("COLO829", "HCC1395"):
        sub = load_somatic_df(cell, bj_z, bj_pct, ccle_z)
        agg = MutationAggregator(sub)
        pc = np.add.reduceat(sub["is_ms_hit"].to_numpy(int)[agg.order], agg.starts)
        scores = score_cascade(sub, fitted, tpm_col="alt_tpm", te_col="wt_gene_simple_te_human")
        for m, s in scores.items():
            sc = np.nan_to_num(s, nan=0.0)
            gs = np.add.reduceat(sc[agg.order], agg.starts)
            ord_i = np.argsort(-gs, kind="mergesort")
            pc_o = pc[ord_i]
            rec(m, "blind_somatic", average_precision_score(agg.y_mut, gs))
            rec(m, "somatic_t5", float(pc_o[:5].sum()))
            rec(m, "somatic_t10", float(pc_o[:10].sum()))
            rec(m, "somatic_t20", float(pc_o[:20].sum()))

    out = {"diagnostics": fitted["diagnostics"], "models": {}}
    print(f"\n{'Mechanistic Stage / Model':72s} | {'NUT Ast':7s} | {'NUT BGS':7s} | {'Blind 2L':8s} | {'P@500':6s} | {'CTAs':6s} | {'Somatic (T5/10/20)':17s} | {'PRM':5s} | {'Cys 1%/5%':11s}")
    print("-" * 165)
    for m, d in metrics.items():
        row = {
            "nut_astral": float(np.mean(d["nut_astral"])),
            "nut_astral_auroc": float(np.mean(d["nut_astral_auroc"])),
            "nut_bgs": float(np.mean(d["nut_bgs"])),
            "nut_cta": float(np.mean(d["nut_cta"])),
            "blind_full": float(np.mean(d["blind_full"])),
            "blind_full_auroc": float(np.mean(d["blind_full_auroc"])),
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
            f"{m:72s} | {row['nut_astral']:7.4f} | {row['nut_bgs']:7.4f} | {row['blind_full']:8.4f} | "
            f"{row['blind_p500']:5.1f}% | {row['blind_cta']:6.4f} | "
            f"{row['blind_somatic']:.4f} ({row['somatic_t5']}/{row['somatic_t10']}/{row['somatic_t20']})  | "
            f"{row['prm_rho']:+.2f} | {row['cys_1pct']:.2f}x/{row['cys_5pct']:.2f}x"
        )

    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nSaved mechanistic cascade benchmark -> {OUT_JSON} in {time.perf_counter()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
