"""Deep Piece-by-Piece Mechanistic Antigen Processing Dogma Study (100% Full Proteomes).

Systematically investigates EVERY stage of the textbook MHC Class I presentation cascade —
experimenting with exact model choices (including RiboNN vs. SimpleTE, 3-way pure in-vitro BA
with CapHLA BA, Pepsickle 20S Constitutive & Immunoproteasome, per-overhang k=0..4 coupled
precursor TAP/ERAP1 flux, and physical NetMHCstabpan half-life t_{1/2} in hours), how each
stage's outputs are scaled, and how stages combine:

  Part A: Source Protein Supply Dogma (DRiPs vs. Retirees: Bulk TPM, Peptide TPM, SimpleTE v3,
          RiboNN per-transcript & exponent sweep, Bekker-Jensen & CCLE proteomics, two-pool
          additive vs. multiplicative DRiPs+Retirees, protein length scaling, and supply scaling
          laws log2 / power / Hill / coupled Langmuir)
  Part B: Antigen Processing Dogma Piece by Piece (0%-MS Pepsickle 20S Constitutive vs. Immuno
          vs. Mixed, Pepsickle Epitope, NetCleave_I, NRDC/THOP1/CTSL/ERAP2, HumanTAPSMM alpha=1.0
          vs. Peters alpha=0.2 vs. DeepTAP raw & within-allele normalized, ERAMER precursor k=1..4
          vs. mature k=0 over-trimming, TRUE coupled precursor-sum k=0..4 pathway flux, vs.
          MHCflurry 15-aa Processing)
  Part C: ER Loading & Surface Retention Dogma (NetMHCpan 4.2 BA, MHCflurry 2.5.45 BA, CapHLA BA,
          3-way pure in-vitro BA consensus; thermodynamic 1/(Kd+K0), power-law Kd^-g, Boltzmann
          log-Kd, exact cell-specific competitive mass-action partition function, per-allele %Rank;
          NetMHCstabpan 1.0 physical half-life t_{1/2}/(t_{1/2}+tau), log1p(t_{1/2}), t_{1/2}^g,
          same-allele vs. best-allele, plus per-allele stability lift diagnostic!)
  Part D: Allele-Deconfounded Biophysical LC-MS Observability P(MS | chemistry, allele)
          (fitted with allele fixed effects absorbed and dropped at inference, including Cys, Met,
          GRAVY parabola, charge, Pro, Aromatics, N-term Q/E pyroglutamate, C-term K/R ionization,
          N-term P, Asp-Pro acid-labile bond)
  Part E: Complete Piece-by-Piece Dogma Chains (Level 0: 100% Zero-MS Biochemical -> Level 1:
          +Epitope Proteasome -> Level 2: +Flanked Processing [Zero MS-EL pMHC!] -> +Step 5 MS
          Observability ON vs. OFF) head-to-head against integrated MS-trained models!

Strict Discovery isolation: ALL fitted parameters (length priors, processing weights, locus
weights, LC-MS observability chemistry weights) are learned strictly on Discovery NUT Carcinoma
(TC-797, 10-15, 14169, PER403) and evaluated zero-shot on Held-Out Blind Validation (COLO829 &
HCC1395: 3.58M full proteome + P@500, 487 CTAs, 1,362 somatic mutations, and Cysteine fairness).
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
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.preprocessing import OneHotEncoder, StandardScaler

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
DOGMA_DIR = CACHE / "mechanistic_dogma_v1"
HITLIST = default_hitlist_dir()
BJ_PATH = HITLIST / "bekker_jensen_2017_protein_abundance.csv.gz"
CCLE_PATH = HITLIST / "ccle_nusinow_2020.csv.gz"
OUT_JSON = default_results_dir() / "mechanistic_dogma_deep_100pct.json"

AA_LIST = list("ACDEFGHIKLMNPQRSTVWY")
KD_HYDRO = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
MS_CHEM_NAMES = [
    "n_Cys", "n_Met", "GRAVY", "GRAVY^2", "n_Basic(KRH)", "n_Acidic(DE)",
    "n_Pro", "n_Aromatic(WYF)", "Nterm_Q(pyroGlu)", "Nterm_E(pyroGlu)",
    "Cterm_KR(ESI)", "Nterm_P", "has_DP(labile)",
]


def inv_r(pct: np.ndarray, floor: float = 0.01) -> np.ndarray:
    x = np.maximum(np.asarray(pct, dtype=np.float64), 0.0) + floor
    return np.where(np.isfinite(pct), 1.0 / x, np.nan)


def locus_w(alleles: pd.Series, a_w: float = 1.0, b_w: float = 1.0, c_w: float = 0.50) -> np.ndarray:
    s = alleles.fillna("").astype(str).to_numpy()
    out = np.full(len(s), a_w, dtype=np.float64)
    is_b = np.array([x.startswith("HLA-B") or x.startswith("B*") for x in s], dtype=bool)
    is_c = np.array([x.startswith("HLA-C") or x.startswith("C*") for x in s], dtype=bool)
    out[is_b] = b_w
    out[is_c] = c_w
    return out


def p500(y: np.ndarray, s: np.ndarray) -> float:
    idx = np.argpartition(-s, min(500, len(s) - 1))[:500]
    return float(100.0 * y[idx].mean())


def zscore_within_allele(vals: np.ndarray, al_codes: np.ndarray, n_al: int) -> np.ndarray:
    """Fast vectorized within-allele z-score (removes HLA anchor offsets cleanly)."""
    v = np.asarray(vals, dtype=np.float64)
    fin = np.isfinite(v)
    vf = np.where(fin, v, 0.0)
    cnt = np.bincount(al_codes, weights=fin.astype(np.float64), minlength=n_al)
    s1 = np.bincount(al_codes, weights=vf, minlength=n_al)
    s2 = np.bincount(al_codes, weights=vf * vf, minlength=n_al)
    safe_cnt = np.maximum(cnt, 1.0)
    mu = s1 / safe_cnt
    var = np.maximum(s2 / safe_cnt - mu * mu, 0.0)
    sd = np.sqrt(var)
    valid_a = (cnt >= 20) & (sd > 1e-8)
    z = (v - mu[al_codes]) / np.where(valid_a[al_codes], sd[al_codes], 1.0)
    return np.where(fin & valid_a[al_codes], np.clip(z, -4.0, 4.0), 0.0)


def sigmoid(x: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(x, -15.0, 15.0)))


def empirical_allele_pct(vals_lower_better: np.ndarray, alleles: pd.Series) -> np.ndarray:
    """Convert raw IC50 nM (lower=better) to within-cell, per-allele empirical %Rank in (0, 100]."""
    v = np.asarray(vals_lower_better, dtype=np.float64)
    out = np.full(len(v), np.nan, dtype=np.float64)
    al = alleles.fillna("").astype(str).to_numpy()
    for a in np.unique(al):
        m = (al == a) & np.isfinite(v)
        n = int(m.sum())
        if n < 5:
            continue
        order = np.argsort(v[m], kind="mergesort")
        ranks = np.empty(n, dtype=np.float64)
        ranks[order] = np.arange(1, n + 1, dtype=np.float64)
        # Scale by fraction of proteome in Tier-B (~1.5% per allele) so values match standard %Rank scale!
        out[m] = (ranks / n) * 1.5
    return out


def compute_ms_chemistry_features(peptides: pd.Series) -> np.ndarray:
    """Compute 13 pure textbook LC-MS analytical chemistry features (vectorized)."""
    arr = peptides.astype(str).to_numpy()
    n = len(arr)
    lens = np.array([len(s) for s in arr], dtype=np.int32)
    max_l = int(lens.max()) if n > 0 else 15
    buf = np.zeros((n, max_l), dtype=np.uint8)
    has_dp = np.zeros(n, dtype=np.float32)
    for i, s in enumerate(arr):
        b = s.encode("ascii", errors="ignore")
        buf[i, : len(b)] = np.frombuffer(b, dtype=np.uint8)
        if "DP" in s:
            has_dp[i] = 1.0

    counts = {aa: (buf == ord(aa)).sum(axis=1).astype(np.float32) for aa in AA_LIST}
    gravy = np.zeros(n, dtype=np.float32)
    for aa, hv in KD_HYDRO.items():
        gravy += counts[aa] * hv
    gravy /= np.maximum(lens.astype(np.float32), 1.0)

    row_idx = np.arange(n)
    p1 = buf[:, 0]
    pc = buf[row_idx, np.maximum(lens - 1, 0)]

    return np.column_stack([
        counts["C"],
        counts["M"],
        gravy,
        gravy ** 2,
        counts["K"] + counts["R"] + counts["H"],
        counts["D"] + counts["E"],
        counts["P"],
        counts["W"] + counts["Y"] + counts["F"],
        (p1 == ord("Q")).astype(np.float32),
        (p1 == ord("E")).astype(np.float32),
        ((pc == ord("K")) | (pc == ord("R"))).astype(np.float32),
        (p1 == ord("P")).astype(np.float32),
        has_dp,
    ]).astype(np.float64)


def load_aux_maps() -> tuple[dict[str, float], dict[str, float], dict[str, float], pd.DataFrame, pd.Series]:
    bj = pd.read_csv(BJ_PATH)
    bj_u = bj[bj["enrichment"] == "none"]
    bj_g = bj_u.groupby("gene_symbol").agg(log2_int=("log2_intensity", "median"), pct=("abundance_percentile", "median"))
    bj_z = ((bj_g["log2_int"] - bj_g["log2_int"].mean()) / bj_g["log2_int"].std()).to_dict()
    bj_pct = bj_g["pct"].to_dict()

    ccle = pd.read_csv(CCLE_PATH)
    ccle_g = ccle.groupby("gene_symbol")["abundance_log2_normalized"].median()
    ccle_z = ((ccle_g - ccle_g.mean()) / ccle_g.std()).to_dict()

    dogma_proc = pd.read_parquet(DOGMA_DIR / "dogma_processing_features.parquet")
    dogma_proc["n_flank"] = dogma_proc["n_flank"].fillna("").astype(str)
    dogma_proc["c_flank"] = dogma_proc["c_flank"].fillna("").astype(str)

    plen = pd.read_parquet(DOGMA_DIR / "peptide_protein_length.parquet").set_index("peptide")["median_protein_length"]
    return bj_z, bj_pct, ccle_z, dogma_proc, plen


def attach_features(
    df: pd.DataFrame,
    st: pd.DataFrame,
    dogma_proc: pd.DataFrame,
    plen: pd.Series,
    bj_z: dict[str, float],
    bj_pct: dict[str, float],
    ccle_z: dict[str, float],
    *,
    is_somatic: bool = False,
) -> pd.DataFrame:
    if is_somatic:
        st_dedup = st.drop_duplicates("peptide").set_index("peptide")
        for c in st_dedup.columns:
            df[c] = df["peptide"].map(st_dedup[c]).to_numpy()
    else:
        assert len(st) == len(df) and (st["peptide"].to_numpy() == df["peptide"].to_numpy()).all()
        for c in st.columns:
            if c != "peptide":
                df[c] = st[c].to_numpy()

    df["n_flank"] = df["n_flank"].fillna("").astype(str)
    df["c_flank"] = df["c_flank"].fillna("").astype(str)
    # Drop overlapping columns from dogma_proc if already present (e.g. eramer_k3, eramer_k4)
    new_cols = [c for c in dogma_proc.columns if c not in ("peptide", "n_flank", "c_flank")]
    drop_existing = [c for c in new_cols if c in df.columns]
    if drop_existing:
        df = df.drop(columns=drop_existing)
    df = df.merge(dogma_proc, on=["peptide", "n_flank", "c_flank"], how="left")

    gene_col = "primary_gene" if "primary_gene" in df.columns else ("gene" if "gene" in df.columns else None)
    if gene_col:
        df["bj_z"] = df[gene_col].map(bj_z).astype(np.float32)
        df["bj_pct"] = df[gene_col].map(bj_pct).astype(np.float32)
        df["ccle_z"] = df[gene_col].map(ccle_z).astype(np.float32)
    else:
        df["bj_z"] = np.nan
        df["bj_pct"] = np.nan
        df["ccle_z"] = np.nan
    df["protein_length"] = df["peptide"].map(plen).fillna(500.0).astype(np.float32)
    return df


def fit_discovery_parameters(nut_dfs: dict[str, pd.DataFrame]) -> dict:
    """Fit ALL mechanistic parameters strictly on Discovery NUT Carcinoma (ZERO COLO829/HCC1395 data!)."""
    print("Fitting Discovery parameters (length prior, locus weights, allele-deconfounded LC-MS chemistry, & coupled processing)...", flush=True)
    # 1. Length prior (8..12)
    lr_a, lr_b = {}, {}
    for L in (8, 9, 10, 11, 12):
        na, da, nb, db = 0.0, 0.0, 0.0, 0.0
        for df in nut_dfs.values():
            m = (df["is_cta"] == 0) & (df["nmp42_ba_pct"] <= 0.5) & (df["length"] == L)
            na += float(df.loc[m, "is_ms_bioworks_astral"].sum())
            da += float(m.sum())
            if df["is_ms_biognosys"].sum() > 0:
                nb += float(df.loc[m, "is_ms_biognosys"].sum())
                db += float(m.sum())
        lr_a[L] = na / max(da, 1.0)
        lr_b[L] = nb / max(db, 1.0)
    len_prior = {L: float(0.5 * (lr_a[L] / lr_a[9]) + 0.5 * (lr_b[L] / lr_b[9])) for L in (8, 9, 10, 11, 12)}

    # 2. Empirical HLA-A / HLA-B / HLA-C presentation rates on strong in-vitro binders (BA <= 0.5%)
    loc_rates = {}
    for loc in ("A", "B", "C"):
        num, den = 0.0, 0.0
        for df in nut_dfs.values():
            al = df["nmp42_ba_best_allele"].fillna("").astype(str)
            m = (df["is_cta"] == 0) & (df["nmp42_ba_pct"] <= 0.5) & (al.str.startswith(f"HLA-{loc}") | al.str.startswith(f"{loc}*"))
            num += float(df.loc[m, "is_ms_bioworks_astral"].sum())
            den += float(m.sum())
        loc_rates[loc] = num / max(den, 1.0)
    locus_empirical = {k: float(v / loc_rates["A"]) for k, v in loc_rates.items()}
    print("  Discovery empirical locus ratios (A=1.0):", {k: round(v, 3) for k, v in locus_empirical.items()}, flush=True)

    # 3. Allele-Deconfounded Biophysical LC-MS Observability P(MS | chemistry, allele)
    #    Fit WITH allele one-hot fixed effects -> extract ONLY the 13 physical chemistry betas!
    #    Also fit WITHOUT allele fixed effects for direct head-to-head comparison.
    rng = np.random.default_rng(42)
    X_ast_l, al_ast_l, y_ast_l = [], [], []
    X_bgs_l, al_bgs_l, y_bgs_l = [], [], []
    X_proc20s_l, X_procepi_l = [], []

    for cell, df in nut_dfs.items():
        m = (df["is_cta"] == 0) & (df["nmp42_ba_pct"] <= 0.5) & (df["peptide_tpm"] >= 1.0)
        sub = df.loc[m].reset_index(drop=True)
        # Precompute within-allele z-scores for TAP & ERAMER
        _, al_codes = np.unique(sub["nmp42_ba_best_allele"].fillna("").astype(str).to_numpy(), return_inverse=True)
        n_al = int(al_codes.max()) + 1 if len(al_codes) else 1
        z_tapsmm = zscore_within_allele(np.nanmax(np.column_stack([sub[f"tapsmm_a02_k{k}"] for k in range(5)]), axis=1), al_codes, n_al)
        z_deeptap = zscore_within_allele(sub["tap_max_k0_4"].to_numpy(float), al_codes, n_al)
        z_eram34 = zscore_within_allele(sub["eramer_mean_34"].to_numpy(float), al_codes, n_al)
        z_eram0 = zscore_within_allele(sub["eramer_k0"].to_numpy(float), al_codes, n_al)

        y_a = sub["is_ms_bioworks_astral"].to_numpy(np.int8)
        pos_i = np.nonzero(y_a == 1)[0]
        neg_i = np.nonzero(y_a == 0)[0]
        if len(neg_i) > 100000:
            neg_i = rng.choice(neg_i, size=100000, replace=False)
        ka = np.sort(np.concatenate([pos_i, neg_i]))
        sa = sub.iloc[ka]
        X_ast_l.append(compute_ms_chemistry_features(sa["peptide"]))
        al_ast_l.append(sa["nmp42_ba_best_allele"].fillna("UNK").astype(str).to_numpy())
        y_ast_l.append(y_a[ka])

        # Pure 0%-MS biochemical processing feature matrix (within-allele TAP & ERAP!)
        p20_c_nc = np.sqrt(np.clip(sa["p20s_C_cterm"].to_numpy(float), 0.02, 1.0) * np.clip(sa["p20s_C_nterm_k0"].to_numpy(float), 0.02, 1.0))
        p20_i_nc = np.sqrt(np.clip(sa["p20s_I_cterm"].to_numpy(float), 0.02, 1.0) * np.clip(sa["p20s_I_nterm_k0"].to_numpy(float), 0.02, 1.0))
        X_proc20s_l.append(np.column_stack([
            np.nan_to_num(sa["p20s_C_cterm"].to_numpy(float), nan=0.5),
            np.nan_to_num(sa["p20s_I_cterm"].to_numpy(float), nan=0.5),
            np.nan_to_num(sa["p20s_C_int_surv_min"].to_numpy(float), nan=0.5),
            np.nan_to_num(sa["p20s_I_int_surv_min"].to_numpy(float), nan=0.5),
            np.nan_to_num(p20_c_nc, nan=0.5),
            np.nan_to_num(p20_i_nc, nan=0.5),
            z_tapsmm[ka],
            z_deeptap[ka],
            z_eram34[ka],
            z_eram0[ka],
            np.nan_to_num(sa["ctsl_cfl"].to_numpy(float), nan=-0.6),
            np.nan_to_num(sa["nrdc_dibasic"].to_numpy(float), nan=0.0),
            np.nan_to_num(sa["erap2_p1_rk"].to_numpy(float), nan=0.0),
        ]))
        X_procepi_l.append(np.column_stack([
            np.nan_to_num(sa["pep_human_cterm"].to_numpy(float), nan=0.75),
            np.nan_to_num(sa["pep_human_nterm_cterm"].to_numpy(float), nan=0.40),
            np.nan_to_num(sa["pep_human_internal_survival"].to_numpy(float), nan=0.22),
            np.nan_to_num(sa["netcleave_i"].to_numpy(float), nan=0.63),
            np.nan_to_num(sa["p20s_I_cterm"].to_numpy(float), nan=0.5),
            z_tapsmm[ka],
            z_deeptap[ka],
            z_eram34[ka],
            z_eram0[ka],
            np.nan_to_num(sa["ctsl_cfl"].to_numpy(float), nan=-0.6),
            np.nan_to_num(sa["nrdc_dibasic"].to_numpy(float), nan=0.0),
            np.nan_to_num(sa["erap2_p1_rk"].to_numpy(float), nan=0.0),
        ]))

        if sub["is_ms_biognosys"].sum() > 0:
            y_b = sub["is_ms_biognosys"].to_numpy(np.int8)
            pos_b = np.nonzero(y_b == 1)[0]
            neg_b = np.nonzero(y_b == 0)[0]
            if len(neg_b) > 100000:
                neg_b = rng.choice(neg_b, size=100000, replace=False)
            kb = np.sort(np.concatenate([pos_b, neg_b]))
            sb = sub.iloc[kb]
            X_bgs_l.append(compute_ms_chemistry_features(sb["peptide"]))
            al_bgs_l.append(sb["nmp42_ba_best_allele"].fillna("UNK").astype(str).to_numpy())
            y_bgs_l.append(y_b[kb])

    def _fit_deconfounded_ms(X: np.ndarray, al: np.ndarray, y: np.ndarray) -> dict:
        sc = StandardScaler().fit(X)
        Xs = sc.transform(X)
        ohe = OneHotEncoder(sparse_output=False, handle_unknown="ignore").fit(al[:, None])
        Xa = ohe.transform(al[:, None])
        # Joint fit with allele fixed effects -> keep ONLY chemistry coefs!
        lr_fe = LogisticRegression(C=0.5, max_iter=500).fit(np.hstack([Xs, Xa]), y)
        betas_fe = lr_fe.coef_[0][: X.shape[1]].copy()
        # Naive fit without allele fixed effects for comparison
        lr_no = LogisticRegression(C=0.5, max_iter=500).fit(Xs, y)
        betas_no = lr_no.coef_[0].copy()
        return {"sc": sc, "betas_fe": betas_fe, "betas_no": betas_no}

    X_ast = np.vstack(X_ast_l)
    al_ast = np.concatenate(al_ast_l)
    y_ast = np.concatenate(y_ast_l)
    X_bgs = np.vstack(X_bgs_l)
    al_bgs = np.concatenate(al_bgs_l)
    y_bgs = np.concatenate(y_bgs_l)

    ms_ast = _fit_deconfounded_ms(X_ast, al_ast, y_ast)
    ms_bgs = _fit_deconfounded_ms(X_bgs, al_bgs, y_bgs)

    # Fit within-allele-deconfounded processing models (also with allele fixed effects during training!)
    ohe_a = OneHotEncoder(sparse_output=False, handle_unknown="ignore").fit(al_ast[:, None])
    Xa_ast = ohe_a.transform(al_ast[:, None])

    Xp20 = np.vstack(X_proc20s_l)
    sc_p20 = StandardScaler().fit(Xp20)
    lr_p20 = LogisticRegression(C=0.2, max_iter=500).fit(np.hstack([sc_p20.transform(Xp20), Xa_ast]), y_ast)
    b_p20 = lr_p20.coef_[0][: Xp20.shape[1]].copy()

    Xpepi = np.vstack(X_procepi_l)
    sc_pepi = StandardScaler().fit(Xpepi)
    lr_pepi = LogisticRegression(C=0.2, max_iter=500).fit(np.hstack([sc_pepi.transform(Xpepi), Xa_ast]), y_ast)
    b_pepi = lr_pepi.coef_[0][: Xpepi.shape[1]].copy()

    p20_names = ["p20s_C_cterm", "p20s_I_cterm", "p20s_C_surv", "p20s_I_surv", "p20s_C_nc", "p20s_I_nc",
                 "z_tapsmm_a02", "z_deeptap", "z_eram34", "z_eram0_destr", "ctsl_cfl", "nrdc_dibasic", "erap2_p1_rk"]
    pepi_names = ["pep_human_cterm", "pep_human_nc", "pep_human_surv", "netcleave_i", "p20s_I_cterm",
                  "z_tapsmm_a02", "z_deeptap", "z_eram34", "z_eram0_destr", "ctsl_cfl", "nrdc_dibasic", "erap2_p1_rk"]

    print("  Allele-deconfounded 0%-MS 20S Processing betas:", {k: round(float(v), 3) for k, v in zip(p20_names, b_p20)}, flush=True)
    print("  Allele-deconfounded Epitope Processing betas:  ", {k: round(float(v), 3) for k, v in zip(pepi_names, b_pepi)}, flush=True)
    print("  Allele-deconfounded LC-MS Chemistry (MS Bioworks Alkylated):", {k: round(float(v), 3) for k, v in zip(MS_CHEM_NAMES, ms_ast["betas_fe"])}, flush=True)
    print("  Allele-deconfounded LC-MS Chemistry (Biognosys Un-Alkylated):", {k: round(float(v), 3) for k, v in zip(MS_CHEM_NAMES, ms_bgs["betas_fe"])}, flush=True)

    return {
        "len_prior": len_prior,
        "locus_empirical": locus_empirical,
        "ms_ast": ms_ast,
        "ms_bgs": ms_bgs,
        "sc_p20": sc_p20, "b_p20": b_p20,
        "sc_pepi": sc_pepi, "b_pepi": b_pepi,
        "diagnostics": {
            "len_prior": len_prior,
            "locus_empirical": locus_empirical,
            "proc20s_betas_allele_fe": {k: float(v) for k, v in zip(p20_names, b_p20)},
            "procepi_betas_allele_fe": {k: float(v) for k, v in zip(pepi_names, b_pepi)},
            "ms_chem_alkylated_allele_fe": {k: float(v) for k, v in zip(MS_CHEM_NAMES, ms_ast["betas_fe"])},
            "ms_chem_alkylated_naive": {k: float(v) for k, v in zip(MS_CHEM_NAMES, ms_ast["betas_no"])},
            "ms_chem_unalkylated_allele_fe": {k: float(v) for k, v in zip(MS_CHEM_NAMES, ms_bgs["betas_fe"])},
            "ms_chem_unalkylated_naive": {k: float(v) for k, v in zip(MS_CHEM_NAMES, ms_bgs["betas_no"])},
        },
    }


def score_all_dogma_models(
    df: pd.DataFrame,
    fitted: dict,
    *,
    is_somatic: bool = False,
) -> dict[str, np.ndarray]:
    n = len(df)
    # ------------------------------------------------------------------
    # STAGE 1 & 2: mRNA -> Translation (SimpleTE vs RiboNN) -> Source Pool
    # ------------------------------------------------------------------
    if is_somatic:
        bulk_tpm = df["alt_tpm"].fillna(0.0).to_numpy(np.float64)
        pep_tpm = bulk_tpm
        te_simple = df["wt_gene_simple_te_human"].to_numpy(np.float64)
        te_simple_j = df["wt_gene_simple_te_joint"].to_numpy(np.float64)
        te_rb = df["wt_gene_ribonn_te"].to_numpy(np.float64)
        ps_rb = df["alt_protein_synthesis_ribonn"].fillna(0.0).to_numpy(np.float64)
    else:
        bulk_tpm = df["bulk_gene_tpm"].fillna(0.0).to_numpy(np.float64)
        pep_tpm = df["peptide_tpm"].fillna(0.0).to_numpy(np.float64)
        te_simple = df["simple_te_human"].to_numpy(np.float64)
        te_simple_j = df["simple_te_joint"].to_numpy(np.float64)
        te_rb = df["ribonn_te"].to_numpy(np.float64)
        ps_rb = df["protein_synthesis_ribonn"].fillna(0.0).to_numpy(np.float64)

    nas_st05 = pep_tpm * np.where(np.isfinite(te_simple), np.exp(0.5 * te_simple), 1.0)
    nas_st10 = pep_tpm * np.where(np.isfinite(te_simple), np.exp(1.0 * te_simple), 1.0)
    nas_st15 = pep_tpm * np.where(np.isfinite(te_simple), np.exp(1.5 * te_simple), 1.0)
    nas_rb05 = pep_tpm * np.where(np.isfinite(te_rb), np.exp(0.5 * te_rb), 1.0)
    nas_rb10 = pep_tpm * np.where(np.isfinite(te_rb), np.exp(1.0 * te_rb), 1.0)
    nas_rb15 = pep_tpm * np.where(np.isfinite(te_rb), np.exp(1.5 * te_rb), 1.0)
    te_ens = np.where(np.isfinite(te_simple) & np.isfinite(te_rb), 0.5 * te_simple + 0.5 * te_rb, np.where(np.isfinite(te_rb), te_rb, np.nan_to_num(te_simple, nan=0.0)))
    nas_ens05 = pep_tpm * np.exp(0.5 * te_ens)
    nas_ens10 = pep_tpm * np.exp(1.0 * te_ens)

    bj_z = df["bj_z"].to_numpy(np.float64)
    bj_pct = df["bj_pct"].to_numpy(np.float64)
    ccle_z = df["ccle_z"].to_numpy(np.float64)
    bj_mult25 = np.where(np.isfinite(bj_z), np.exp(0.25 * np.clip(bj_z, -3.0, 3.0)), 1.0)
    bj_mult50 = np.where(np.isfinite(bj_z), np.exp(0.50 * np.clip(bj_z, -3.0, 3.0)), 1.0)
    ccle_mult25 = np.where(np.isfinite(ccle_z), np.exp(0.25 * np.clip(ccle_z, -3.0, 3.0)), 1.0)

    # Physical Two-Pool Additive Flux (DRiPs + Retiree Turnover):
    # Scale Bekker-Jensen intensity onto comparable TPM median scale (~20 TPM at z=0), 0 when absent from reference
    retiree_pool = np.where(np.isfinite(bj_z), 20.0 * np.exp(np.clip(bj_z, -3.0, 3.0)), 0.0)
    two_pool_add = 0.70 * nas_rb10 + 0.30 * retiree_pool
    # Protein length normalization
    plen_ratio = np.clip(df["protein_length"].to_numpy(np.float64) / 400.0, 0.1, 20.0)

    # Default supply transforms
    sup_bulk = np.log2(1.0 + np.maximum(bulk_tpm, 0.0))
    sup_pep = np.log2(1.0 + np.maximum(pep_tpm, 0.0))
    sup_st05 = np.log2(1.0 + np.maximum(nas_st05, 0.0))
    sup_st10 = np.log2(1.0 + np.maximum(nas_st10, 0.0))
    sup_st15 = np.log2(1.0 + np.maximum(nas_st15, 0.0))
    sup_rb_ps = np.log2(1.0 + np.maximum(ps_rb, 0.0))
    sup_rb05 = np.log2(1.0 + np.maximum(nas_rb05, 0.0))
    sup_rb10 = np.log2(1.0 + np.maximum(nas_rb10, 0.0))
    sup_rb15 = np.log2(1.0 + np.maximum(nas_rb15, 0.0))
    sup_ens10 = np.log2(1.0 + np.maximum(nas_ens10, 0.0))
    sup_rb_bj25 = np.log2(1.0 + np.maximum(nas_rb10 * bj_mult25, 0.0))
    sup_rb_bj50 = np.log2(1.0 + np.maximum(nas_rb10 * bj_mult50, 0.0))
    sup_st_bj25 = np.log2(1.0 + np.maximum(nas_st05 * bj_mult25, 0.0))
    sup_rb_ccle25 = np.log2(1.0 + np.maximum(nas_rb10 * ccle_mult25, 0.0))
    sup_twopool = np.log2(1.0 + np.maximum(two_pool_add, 0.0))

    # ------------------------------------------------------------------
    # STAGE 4 (pMHC): 3 Pure In-Vitro BA Models, Physical Kd, Competitive Partition Function, & Physical t_{1/2}
    # ------------------------------------------------------------------
    al_nmp_ba = df["nmp42_ba_best_allele"]
    al_mf_ba = df["mf_flank_best_allele"]
    al_cap = df["caphla_el_best_allele"] if "caphla_el_best_allele" in df.columns else al_nmp_ba
    al_stab = df["netmhcstabpan_best_allele"]

    lw_nmp = locus_w(al_nmp_ba, 1.0, 1.0, 0.50)
    lw_mf = locus_w(al_mf_ba, 1.0, 1.0, 0.50)
    lw_dual_ba = 0.5 * lw_nmp + 0.5 * lw_mf
    lemp = fitted["locus_empirical"]
    lw_emp = locus_w(al_nmp_ba, 1.0, lemp["B"], lemp["C"])

    nmp_nm = np.maximum(df["nmp42_ba_nm"].to_numpy(np.float64), 0.1)
    mf_nm = np.maximum(df["mf_flank_aff_nm" if "mf_flank_aff_nm" in df.columns else "mf_aff_nm"].to_numpy(np.float64), 0.1)
    cap_nm = np.maximum(df["caphla_ba_nm"].to_numpy(np.float64), 0.1)

    ir_nmp_ba = inv_r(df["nmp42_ba_pct"].to_numpy(np.float64), 0.01)
    ir_mf_ba = inv_r(df["mf_flank_aff_pct" if "mf_flank_aff_pct" in df.columns else "mf_aff_pct"].to_numpy(np.float64), 0.01)
    # Empirical per-allele %Rank for CapHLA BA (derived purely from CapHLA BA IC50 nM within each allele!)
    cap_ba_pct = empirical_allele_pct(cap_nm, al_nmp_ba)
    ir_cap_ba = inv_r(cap_ba_pct, 0.01)

    ir_ba_dual = np.where(np.isfinite(ir_mf_ba), np.sqrt(ir_nmp_ba * ir_mf_ba), ir_nmp_ba)
    ir_ba_3way = np.where(np.isfinite(ir_mf_ba) & np.isfinite(ir_cap_ba), (ir_nmp_ba * ir_mf_ba * ir_cap_ba) ** (1.0 / 3.0), ir_ba_dual)

    # Physical affinity scalings (using geometric mean Kd in nM across all 3 pure in-vitro BA models!)
    kd_nmp = nmp_nm
    kd_3way = np.where(np.isfinite(mf_nm) & np.isfinite(cap_nm), (nmp_nm * mf_nm * cap_nm) ** (1.0 / 3.0), nmp_nm)

    # Exact cell-specific competitive mass-action ER partition function per allele:
    # Z_a = sum_{i in a} (Supply_i / (Kd_i + 25 nM)); Occupancy_j = (Supply_j / (Kd_j + 25 nM)) / Z_a
    # (Pure statistical mechanics: finite empty-MHC pool per allele!)
    ka_raw = 1.0 / (kd_3way + 25.0)
    ka_competitive = np.empty(n, dtype=np.float64)
    al_arr = al_nmp_ba.fillna("").astype(str).to_numpy()
    for a in np.unique(al_arr):
        m = (al_arr == a)
        Z_a = float(np.nansum(sup_rb10[m] * ka_raw[m])) + 1e-6
        ka_competitive[m] = ka_raw[m] / (Z_a / max(m.sum(), 1))

    # Physical stability NetMHCstabpan 1.0 (both best-allele and STRICTLY same-allele on BA allele!)
    hl_same = df["netmhcstabpan_on_ba_allele_hl"].to_numpy(np.float64)
    pr_same = df["netmhcstabpan_on_ba_allele_pr"].to_numpy(np.float64)
    pred_same = df["netmhcstabpan_on_ba_allele_pred"].to_numpy(np.float64)
    hl_best = df["netmhcstabpan_hl"].to_numpy(np.float64)
    pr_best = df["netmhcstabpan_pr"].to_numpy(np.float64)

    # Clean neutral fallback for 12-mers (outside NetMHCstabpan 8-11mer range)
    med_hl = float(np.nanmedian(hl_same)) if np.any(np.isfinite(hl_same)) else 0.5
    hl_s = np.where(np.isfinite(hl_same), np.maximum(hl_same, 0.01), med_hl)
    hl_b = np.where(np.isfinite(hl_best), np.maximum(hl_best, 0.01), med_hl)
    ir_st_same = np.where(np.isfinite(pr_same), inv_r(pr_same, 0.05), np.nanmedian(inv_r(pr_same, 0.05)))
    ir_st_best = np.where(np.isfinite(pr_best), inv_r(pr_best, 0.05), np.nanmedian(inv_r(pr_best, 0.05)))

    # Physical kinetic half-life modifiers (normalized to median=1 so exponents are transparent)
    def _norm_pos(x: np.ndarray) -> np.ndarray:
        med = float(np.nanmedian(x[np.isfinite(x)]))
        return np.where(np.isfinite(x), x / max(med, 1e-9), 1.0)

    stab_mm_05 = _norm_pos(hl_s / (hl_s + 0.5))
    stab_mm_10 = _norm_pos(hl_s / (hl_s + 1.0))
    stab_mm_20 = _norm_pos(hl_s / (hl_s + 2.0))
    stab_mm_40 = _norm_pos(hl_s / (hl_s + 4.0))
    stab_pow20 = _norm_pos((hl_s + 0.1) ** 0.20)
    stab_pow35 = _norm_pos((hl_s + 0.1) ** 0.35)
    stab_log1p = _norm_pos(np.log1p(hl_s))
    stab_mm_best10 = _norm_pos(hl_b / (hl_b + 1.0))

    # Peptide length biophysical prior (fitted on Discovery NUT Carcinoma)
    lp = fitted["len_prior"]
    lens = df["length"].to_numpy(np.int32)
    len_w = np.array([lp.get(int(L), 0.15) for L in lens], dtype=np.float64)

    # ------------------------------------------------------------------
    # STAGE 3 (ANTIGEN PROCESSING): 0%-MS 20S vs Epitope vs Coupled Precursor Sum k=0..4 vs MF-Proc
    # ------------------------------------------------------------------
    p20_c_ct = np.clip(np.nan_to_num(df["p20s_C_cterm"].to_numpy(float), nan=0.5), 0.03, 1.0)
    p20_i_ct = np.clip(np.nan_to_num(df["p20s_I_cterm"].to_numpy(float), nan=0.5), 0.03, 1.0)
    p20_mix_ct = 0.5 * p20_c_ct + 0.5 * p20_i_ct
    p20_c_surv_p = np.clip(np.nan_to_num(df["p20s_C_int_surv_prod"].to_numpy(float), nan=0.2), 0.01, 1.0)
    p20_c_surv_m = np.clip(np.nan_to_num(df["p20s_C_int_surv_min"].to_numpy(float), nan=0.4), 0.03, 1.0)
    p20_i_surv_m = np.clip(np.nan_to_num(df["p20s_I_int_surv_min"].to_numpy(float), nan=0.4), 0.03, 1.0)
    p20_mix_surv = 0.5 * p20_c_surv_m + 0.5 * p20_i_surv_m
    p20_c_n0 = np.clip(np.nan_to_num(df["p20s_C_nterm_k0"].to_numpy(float), nan=0.5), 0.03, 1.0)
    p20_i_n0 = np.clip(np.nan_to_num(df["p20s_I_nterm_k0"].to_numpy(float), nan=0.5), 0.03, 1.0)

    pep_ct = np.clip(np.nan_to_num(df["pep_human_cterm"].to_numpy(float), nan=0.75), 0.03, 1.0)
    pep_nc = np.clip(np.nan_to_num(df["pep_human_nterm_cterm"].to_numpy(float), nan=0.40), 0.03, 1.0)
    pep_surv = np.clip(np.nan_to_num(df["pep_human_internal_survival"].to_numpy(float), nan=0.22), 0.03, 1.0)
    netclv = np.clip(np.nan_to_num(df["netcleave_i"].to_numpy(float), nan=0.63), 0.03, 1.0)
    mf_proc = np.clip(np.nan_to_num(df["mf_flank_proc"].to_numpy(float), nan=0.35), 0.02, 1.0)

    # Secondary cytosolic / vacuolar peptidases
    nrdc_pen = np.where(df["nrdc_dibasic"].fillna(0).to_numpy(float) > 0.5, 0.70, 1.0)
    thop_pen = np.where(df["thop1_cprox"].fillna(0).to_numpy(float) > 0.5, 0.90, 1.0)
    ctsl_mod = np.exp(0.08 * np.clip(np.nan_to_num(df["ctsl_cfl"].to_numpy(float), nan=-0.6) + 0.6, -3.0, 3.0))
    erap2_pen = np.where(df["erap2_p1_rk"].fillna(0).to_numpy(float) > 0.5, 0.85, 1.0)

    # TAP & ERAP1 (both raw and within-allele standardized!)
    _, al_codes = np.unique(al_nmp_ba.fillna("").astype(str).to_numpy(), return_inverse=True)
    n_al = int(al_codes.max()) + 1 if len(al_codes) else 1
    tapsmm_a1_k0 = df["tapsmm_a1_k0"].to_numpy(float)
    tapsmm_a1_max = np.nanmax(np.column_stack([df[f"tapsmm_a1_k{k}"].to_numpy(float) for k in range(5)]), axis=1)
    tapsmm_a02_k0 = df["tapsmm_a02_k0"].to_numpy(float)
    tapsmm_a02_max = np.nanmax(np.column_stack([df[f"tapsmm_a02_k{k}"].to_numpy(float) for k in range(5)]), axis=1)
    deeptap_k0 = np.clip(np.nan_to_num(df["tap_k0"].to_numpy(float), nan=0.45), 0.03, 1.0)
    deeptap_max = np.clip(np.nan_to_num(df["tap_max_k0_4"].to_numpy(float), nan=0.84), 0.03, 1.0)

    z_tapsmm_a1_max = zscore_within_allele(tapsmm_a1_max, al_codes, n_al)
    z_tapsmm_a02_max = zscore_within_allele(tapsmm_a02_max, al_codes, n_al)
    z_deeptap_max = zscore_within_allele(deeptap_max, al_codes, n_al)
    z_eram34 = zscore_within_allele(df["eramer_mean_34"].to_numpy(float), al_codes, n_al)
    z_eram0 = zscore_within_allele(df["eramer_k0"].to_numpy(float), al_codes, n_al)
    eram34_raw = np.nan_to_num(df["eramer_mean_34"].to_numpy(float), nan=0.0)
    eram0_raw = np.nan_to_num(df["eramer_k0"].to_numpy(float), nan=-0.05)  # 8-mers protected -> low destruction

    # TRUE COUPLED PRECURSOR-SUM PATHWAY (k = 0..4)!
    # Flux_ER = P_Cterm * P_int_surv * [Sum_{k=0..4} w_k * P_Ncleave(-k) * P_TAP(L+k) * P_ERAP1_trim(k->0)] * P_ERAP1_surv(k=0) * P_NRDC
    z_tap_by_k = [zscore_within_allele(df[f"tapsmm_a02_k{k}"].to_numpy(float), al_codes, n_al) for k in range(5)]
    z_er_by_k = [None] + [zscore_within_allele(df[f"eramer_k{k}"].to_numpy(float), al_codes, n_al) for k in range(1, 5)]

    def _coupled_precursor_flux(n_prefix: str, cterm: np.ndarray, surv: np.ndarray) -> np.ndarray:
        flux_sum = np.zeros(n, dtype=np.float64)
        for k in range(5):
            nk = df[f"{n_prefix}_k{k}"].to_numpy(float)
            has_k = np.isfinite(nk)
            p_n = np.where(has_k, np.clip(nk, 0.02, 1.0), 0.0)
            p_tap_k = sigmoid(0.5 * z_tap_by_k[k])
            p_erap_k = np.full(n, 0.5, dtype=np.float64) if k == 0 else sigmoid(0.5 * z_er_by_k[k])
            flux_sum += p_n * (p_tap_k ** 0.5) * (p_erap_k ** 0.5)
        p_erap_surv = sigmoid(-0.4 * z_eram0)
        return (cterm ** 0.8) * (surv ** 0.4) * (np.maximum(flux_sum, 0.02) ** 0.5) * (p_erap_surv ** 0.5) * nrdc_pen

    flux_coupled_20s = _coupled_precursor_flux("p20s_I_nterm", p20_mix_ct, p20_mix_surv)
    flux_coupled_epi = _coupled_precursor_flux("pepi_nterm", np.sqrt(pep_ct * netclv), pep_surv)

    # Allele-deconfounded Discovery-fitted processing heads (0%-MS 20S & Epitope-proteasome)
    Xp20 = np.column_stack([
        p20_c_ct, p20_i_ct, p20_c_surv_m, p20_i_surv_m,
        np.sqrt(p20_c_ct * p20_c_n0), np.sqrt(p20_i_ct * p20_i_n0),
        z_tapsmm_a02_max, z_deeptap_max, z_eram34, z_eram0,
        np.nan_to_num(df["ctsl_cfl"].to_numpy(float), nan=-0.6),
        np.nan_to_num(df["nrdc_dibasic"].to_numpy(float), nan=0.0),
        np.nan_to_num(df["erap2_p1_rk"].to_numpy(float), nan=0.0),
    ])
    proc_20s_fit = np.exp(np.clip(fitted["sc_p20"].transform(Xp20) @ fitted["b_p20"], -4.0, 4.0))

    Xpepi = np.column_stack([
        pep_ct, pep_nc, pep_surv, netclv, p20_i_ct,
        z_tapsmm_a02_max, z_deeptap_max, z_eram34, z_eram0,
        np.nan_to_num(df["ctsl_cfl"].to_numpy(float), nan=-0.6),
        np.nan_to_num(df["nrdc_dibasic"].to_numpy(float), nan=0.0),
        np.nan_to_num(df["erap2_p1_rk"].to_numpy(float), nan=0.0),
    ])
    proc_epi_fit = np.exp(np.clip(fitted["sc_pepi"].transform(Xpepi) @ fitted["b_pepi"], -4.0, 4.0))

    # ------------------------------------------------------------------
    # STAGE 5 (MS OBSERVABILITY): Allele-Deconfounded vs. Naive 13-Feature LC-MS Chemistry
    # ------------------------------------------------------------------
    X_ms = compute_ms_chemistry_features(df["peptide"])
    ms_ast_fe = np.exp(np.clip(fitted["ms_ast"]["sc"].transform(X_ms) @ fitted["ms_ast"]["betas_fe"], -4.0, 4.0))
    ms_ast_no = np.exp(np.clip(fitted["ms_ast"]["sc"].transform(X_ms) @ fitted["ms_ast"]["betas_no"], -4.0, 4.0))
    ms_bgs_fe = np.exp(np.clip(fitted["ms_bgs"]["sc"].transform(X_ms) @ fitted["ms_bgs"]["betas_fe"], -4.0, 4.0))
    ms_bgs_no = np.exp(np.clip(fitted["ms_bgs"]["sc"].transform(X_ms) @ fitted["ms_bgs"]["betas_no"], -4.0, 4.0))

    # ------------------------------------------------------------------
    # INTEGRATED MS-TRAINED COMPARATORS
    # ------------------------------------------------------------------
    ir_nmp_el = inv_r(df["nmp42_el_pct"].to_numpy(float), 0.01)
    lw_nmp_el = locus_w(df["nmp42_el_best_allele"])
    mf_nf_col = "mf_noflank_pres_pct" if "mf_noflank_pres_pct" in df.columns else ("mf_pres_pct" if "mf_pres_pct" in df.columns else "mf_flank_pres_pct")
    mf_nf_al = "mf_noflank_best_allele" if "mf_noflank_best_allele" in df.columns else ("mf_pres_best_allele" if "mf_pres_best_allele" in df.columns else "mf_flank_best_allele")
    ir_mf_nf = inv_r(df[mf_nf_col].to_numpy(float), 0.01)
    lw_mf_nf = locus_w(df[mf_nf_al])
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

    # Fixed baseline binding head for Parts A & B
    base_ba = lw_dual_ba * ir_ba_dual
    # Strongest pure in-vitro pMHC head (3-way BA x physical half-life saturation x length prior x locus)
    best_pmhc_pure = lw_dual_ba * ir_ba_3way * (stab_mm_10 ** 0.50) * len_w
    best_pmhc_pure_hl_mild = lw_dual_ba * ir_ba_3way * (stab_pow20 ** 1.0) * len_w
    best_pmhc_nmp_stab = lw_nmp * ir_nmp_ba * (stab_mm_10 ** 0.50) * len_w

    return {
        # ==================== PART A: SOURCE PROTEIN SUPPLY DOGMA ====================
        "A00 | Supply: Zero RNA (Dual BA Only)":                                    base_ba,
        "A01 | Supply: Bulk Gene TPM (log2)":                                       base_ba * sup_bulk,
        "A02 | Supply: Peptide TPM (Coding Isoform & Paralog Sum, log2)":           base_ba * sup_pep,
        "A03 | Supply: Peptide TPM x SimpleTE v3 (human, alpha=0.5)":               base_ba * sup_st05,
        "A04 | Supply: Peptide TPM x SimpleTE v3 (human, alpha=1.0)":               base_ba * sup_st10,
        "A05 | Supply: Peptide TPM x SimpleTE v3 (human, alpha=1.5)":               base_ba * sup_st15,
        "A06 | Supply: RiboNN Per-Transcript Protein Synthesis (log2)":             base_ba * sup_rb_ps,
        "A07 | Supply: Peptide TPM x RiboNN TE (alpha=0.5)":                        base_ba * sup_rb05,
        "A08 | Supply: Peptide TPM x RiboNN TE (alpha=1.0)":                        base_ba * sup_rb10,
        "A09 | Supply: Peptide TPM x RiboNN TE (alpha=1.5)":                        base_ba * sup_rb15,
        "A10 | Supply: Peptide TPM x Ensemble TE (SimpleTE+RiboNN, alpha=1.0)":     base_ba * sup_ens10,
        "A11 | Supply: Steady-State Proteomics Alone (Bekker-Jensen)":              base_ba * np.where(np.isfinite(bj_pct), 0.1 + bj_pct, 0.1),
        "A12 | Supply: Two-Pool Additive DRiPs (70% RiboNN) + Retirees (30% BJ)":   base_ba * sup_twopool,
        "A13 | Supply: RiboNN Nascent x Bekker-Jensen Multiplicative (w=0.25)":     base_ba * sup_rb_bj25,
        "A14 | Supply: RiboNN Nascent x Bekker-Jensen Multiplicative (w=0.50)":     base_ba * sup_rb_bj50,
        "A15 | Supply: RiboNN Nascent x CCLE Proteomics (w=0.25)":                  base_ba * sup_rb_ccle25,
        "A16 | Supply: RiboNN Nascent / Protein_Length^0.25 (Shorter Favored?)":    base_ba * sup_rb10 * (plen_ratio ** -0.25),
        "A17 | Supply: RiboNN Nascent x Protein_Length^0.25 (Longer Favored?)":     base_ba * sup_rb10 * (plen_ratio ** +0.25),
        "A18 | Supply Scaling: log2(1 + RiboNN)^0.75":                              base_ba * (sup_rb10 ** 0.75),
        "A19 | Supply Scaling: log2(1 + RiboNN)^1.25":                              base_ba * (sup_rb10 ** 1.25),
        "A20 | Supply Scaling: Power-Law (1 + RiboNN)^0.30":                        base_ba * ((1.0 + np.maximum(nas_rb10, 0.0)) ** 0.30),
        "A21 | Supply Scaling: Michaelis-Menten Hill RiboNN / (RiboNN + 10)":       base_ba * (np.maximum(nas_rb10, 0.0) / (np.maximum(nas_rb10, 0.0) + 10.0)),

        # ==================== PART B: ANTIGEN PROCESSING DOGMA PIECE BY PIECE ====================
        "B00 | Proc: None (Dual BA x RiboNN Nascent Baseline)":                     base_ba * sup_rb10,
        "B01 | Proc (0% MS): Pepsickle 20S Constitutive C-term":                    base_ba * (p20_c_ct ** 0.75) * sup_rb10,
        "B02 | Proc (0% MS): Pepsickle 20S Immunoproteasome C-term":                base_ba * (p20_i_ct ** 0.75) * sup_rb10,
        "B03 | Proc (0% MS): Pepsickle 20S Mixed (C+I) C-term x Internal Surv":     base_ba * (p20_mix_ct ** 0.75) * (p20_mix_surv ** 0.35) * sup_rb10,
        "B04 | Proc (0% MS): Pepsickle 20S Mixed C-term x N-term(k=0) x Surv":      base_ba * (p20_mix_ct ** 0.75) * ((0.5 * p20_c_n0 + 0.5 * p20_i_n0) ** 0.35) * (p20_mix_surv ** 0.35) * sup_rb10,
        "B05 | Proc (Epitope): Pepsickle Human C-term":                             base_ba * (pep_ct ** 0.75) * sup_rb10,
        "B06 | Proc (Epitope): Pepsickle Human Joint N+C":                          base_ba * (pep_nc ** 0.75) * sup_rb10,
        "B07 | Proc (Epitope): NetCleave_I C-term":                                 base_ba * (netclv ** 0.75) * sup_rb10,
        "B08 | Proc (Epitope): Pepsickle N+C x NetCleave_I x Internal Surv":        base_ba * (pep_nc ** 0.60) * (netclv ** 0.50) * (pep_surv ** 0.25) * sup_rb10,
        "B09 | Proc (Cytosolic): + NRDC Dibasic + Cathepsin L + ERAP2":             base_ba * nrdc_pen * ctsl_mod * erap2_pen * sup_rb10,
        "B10 | Proc (TAP Raw): HumanTAPSMM (Peters a=0.2, max k=0..4) Raw":         base_ba * sigmoid(0.5 * np.nan_to_num(tapsmm_a02_max + 1.5, nan=0.0)) * sup_rb10,
        "B11 | Proc (TAP Allele-Norm): HumanTAPSMM (a=0.2, max k=0..4) Within-Al":  base_ba * np.exp(0.15 * z_tapsmm_a02_max) * sup_rb10,
        "B12 | Proc (TAP Allele-Norm): DeepTAP (max k=0..4) Within-Allele":         base_ba * np.exp(0.15 * z_deeptap_max) * sup_rb10,
        "B13 | Proc (ERAP1 Raw): ERAMER Precursor (k=3..4) - Mature (k=0) Raw":     base_ba * np.exp(1.5 * (eram34_raw - 0.5 * eram0_raw)) * sup_rb10,
        "B14 | Proc (ERAP1 Allele-Norm): ERAMER Precursor (k=3..4) Within-Allele":  base_ba * np.exp(0.15 * z_eram34) * sup_rb10,
        "B15 | Proc (ERAP1 Allele-Norm): ERAMER Precursor - Mature(k=0) Within-Al": base_ba * np.exp(0.18 * z_eram34 - 0.12 * z_eram0) * sup_rb10,
        "B16 | Proc (DOGMA COUPLED SUM k=0..4): 0%-MS 20S + TAP + ERAP1 + NRDC":    base_ba * flux_coupled_20s * sup_rb10,
        "B17 | Proc (DOGMA COUPLED SUM k=0..4): Epitope + NetCleave + TAP + ERAP1": base_ba * flux_coupled_epi * sup_rb10,
        "B18 | Proc (Fitted Allele-FE, 0%-MS): Full 20S + TAP + ERAP + Cytosolic":  base_ba * (proc_20s_fit ** 0.75) * sup_rb10,
        "B19 | Proc (Fitted Allele-FE, Epitope): Full Epitope + TAP + ERAP + Cyto": base_ba * (proc_epi_fit ** 0.75) * sup_rb10,
        "B20 | Proc (Flanked MS): MHCflurry 2.5.45 15-aa Processing":               base_ba * (mf_proc ** 1.00) * sup_rb10,

        # ==================== PART C: ER LOADING, PHYSICAL Kd, COMPETITIVE PARTITION, & STABILITY ====================
        "C01 | BA Model: NetMHCpan 4.2 BA Solo (%Rank)":                            lw_nmp * ir_nmp_ba * sup_rb10,
        "C02 | BA Model: MHCflurry 2.5.45 BA Solo (%Rank)":                         lw_mf * ir_mf_ba * sup_rb10,
        "C03 | BA Model: CapHLA BA Solo (Per-Allele Empirical %Rank)":              lw_nmp * ir_cap_ba * sup_rb10,
        "C04 | BA Model: Dual BA (NetMHCpan x MHCflurry %Rank)":                    lw_dual_ba * ir_ba_dual * sup_rb10,
        "C05 | BA Model: 3-Way Pure In-Vitro BA (NetMHCpan x MHCflurry x CapHLA)":  lw_dual_ba * ir_ba_3way * sup_rb10,
        "C06 | BA Scaling (3-Way): Thermodynamic 1 / (Kd + 25 nM) [No %Rank!]":     lw_dual_ba * (1.0 / (kd_3way + 25.0)) * sup_rb10,
        "C07 | BA Scaling (3-Way): Power-Law Kd^-0.75 [No %Rank!]":                 lw_dual_ba * (kd_3way ** -0.75) * sup_rb10,
        "C08 | BA Scaling (3-Way): Boltzmann 1 - log50000(Kd) [No %Rank!]":         lw_dual_ba * np.maximum(0.0, 1.0 - np.log(kd_3way) / np.log(50000.0)) * sup_rb10,
        "C09 | BA Scaling (3-Way): Competitive ER Partition Function (1/Kd / Z_a)": lw_dual_ba * ka_competitive * sup_rb10,
        "C10 | BA Scaling (3-Way): Coupled Langmuir ER Occupancy (S/Kd)/(5+S/Kd)":  lw_dual_ba * ((sup_rb10 / (kd_3way + 5.0)) / (0.05 + sup_rb10 / (kd_3way + 5.0))) * sup_rb10,
        "C11 | Stability Scaling (on 3-Way BA): + Same-Allele t1/2/(t1/2 + 0.5h)":  lw_dual_ba * ir_ba_3way * (stab_mm_05 ** 0.50) * sup_rb10,
        "C12 | Stability Scaling (on 3-Way BA): + Same-Allele t1/2/(t1/2 + 1.0h)":  lw_dual_ba * ir_ba_3way * (stab_mm_10 ** 0.50) * sup_rb10,
        "C13 | Stability Scaling (on 3-Way BA): + Same-Allele t1/2/(t1/2 + 2.0h)":  lw_dual_ba * ir_ba_3way * (stab_mm_20 ** 0.50) * sup_rb10,
        "C14 | Stability Scaling (on 3-Way BA): + Same-Allele (t1/2 + 0.1)^0.20":   lw_dual_ba * ir_ba_3way * stab_pow20 * sup_rb10,
        "C15 | Stability Scaling (on 3-Way BA): + Same-Allele log(1 + t1/2)^0.50":  lw_dual_ba * ir_ba_3way * (stab_log1p ** 0.50) * sup_rb10,
        "C16 | Stability Scaling (on 3-Way BA): + Best-Allele t1/2/(t1/2 + 1.0h)":  lw_dual_ba * ir_ba_3way * (stab_mm_best10 ** 0.50) * sup_rb10,
        "C17 | Stability Scaling (on 3-Way BA): + Same-Allele %Rank (w=0.10)":      lw_dual_ba * (ir_ba_3way ** 0.90) * (ir_st_same ** 0.10) * sup_rb10,
        "C18 | Stability Scaling (on 3-Way BA): + Same-Allele %Rank (w=0.20)":      lw_dual_ba * (ir_ba_3way ** 0.80) * (ir_st_same ** 0.20) * sup_rb10,
        "C19 | Stability Scaling (on 3-Way BA): + Same-Allele %Rank (w=0.35)":      lw_dual_ba * (ir_ba_3way ** 0.65) * (ir_st_same ** 0.35) * sup_rb10,
        "C20 | Length & Locus (on 3-Way BA + t1/2): + Length Prior + HLA-C 0.50":   best_pmhc_pure * sup_rb10,
        "C21 | Length & Locus (on 3-Way BA + t1/2): + Empirical (A/B/C) Locus":     lw_emp * ir_ba_3way * (stab_mm_10 ** 0.50) * len_w * sup_rb10,

        # ==================== PART D & E: COMPLETE PIECE-BY-PIECE DOGMA CHAINS ====================
        "E01 | CHAIN 0A (100% Zero-MS, Coupled Sum): RiboNN+BJ -> 20S+TAP+ERAP -> 3-BA+t1/2":
            best_pmhc_pure * flux_coupled_20s * sup_rb_bj25,
        "E02 | CHAIN 0B (100% Zero-MS, Allele-FE Fit): RiboNN+BJ -> 20S+TAP+ERAP -> 3-BA+t1/2":
            best_pmhc_pure * (proc_20s_fit ** 0.75) * sup_rb_bj25,
        "E02b | CHAIN 0C (100% Zero-MS, Pure Hand Formula): RiboNN+BJ -> 20S(I+C)+TAPSMM-ERAP0 -> 3-BA+t1/2":
            best_pmhc_pure * (p20_mix_ct ** 0.75) * ((0.5 * p20_c_n0 + 0.5 * p20_i_n0) ** 0.35) * (p20_mix_surv ** 0.35) * np.exp(0.15 * z_tapsmm_a02_max - 0.15 * z_eram0) * nrdc_pen * sup_rb_bj25,
        "E03 | CHAIN 1A (Epitope Proteasome, Coupled Sum): RiboNN+BJ -> Pep+NC+TAP+ERAP -> 3-BA+t1/2":
            best_pmhc_pure * flux_coupled_epi * sup_rb_bj25,
        "E04 | CHAIN 1B (Epitope Proteasome, Allele-FE Fit): RiboNN+BJ -> Pep+NC+TAP+ERAP -> 3-BA+t1/2":
            best_pmhc_pure * (proc_epi_fit ** 0.75) * sup_rb_bj25,
        "E04b | CHAIN 1C (Epitope Proteasome, Pure Formula): RiboNN+BJ -> PepCt^1.2*NC^0.3*Surv^0.3*ERAP -> 3-BA+t1/2":
            best_pmhc_pure * (pep_ct ** 1.2) * (netclv ** 0.30) * (pep_surv ** 0.30) * np.exp(0.12 * z_eram34 - 0.15 * z_eram0) * nrdc_pen * sup_rb_bj25,
        "E05 | CHAIN 1B + Step 5 MS Bias (Allele-Deconfounded 13-Chem, Alkylated)":
            best_pmhc_pure * (proc_epi_fit ** 0.75) * sup_rb_bj25 * (ms_ast_fe ** 0.65),
        "E06 | CHAIN 1B + Step 5 MS Bias (Allele-Deconfounded 13-Chem, Un-Alkylated)":
            best_pmhc_pure * (proc_epi_fit ** 0.75) * sup_rb_bj25 * (ms_bgs_fe ** 0.65),
        "E07 | CHAIN 1B + Step 5 MS Bias (Naive Un-Deconfounded 13-Chem, Un-Alkylated)":
            best_pmhc_pure * (proc_epi_fit ** 0.75) * sup_rb_bj25 * (ms_bgs_no ** 0.65),
        "E08 | CHAIN 2 (ZERO MS-EL pMHC!): RiboNN+BJ -> MHCflurry 15-aa Proc -> 3-BA+t1/2":
            best_pmhc_pure * (mf_proc ** 1.00) * sup_rb_bj25,
        "E09 | CHAIN 2 + Epitope Cleavage & ERAP (ZERO MS-EL pMHC!)":
            best_pmhc_pure * (mf_proc ** 0.90) * (proc_epi_fit ** 0.30) * sup_rb_bj25,
        "E10 | CHAIN 2 + Step 5 MS Bias (Allele-Deconfounded 13-Chem, Alkylated)":
            best_pmhc_pure * (mf_proc ** 1.00) * sup_rb_bj25 * (ms_ast_fe ** 0.55),
        "E11 | CHAIN 2 + Step 5 MS Bias (Allele-Deconfounded 13-Chem, Un-Alkylated)":
            best_pmhc_pure * (mf_proc ** 1.00) * sup_rb_bj25 * (ms_bgs_fe ** 0.55),
        "E12 | CHAIN 2 Pure Competitive ER Partition (NO %Rank Anywhere!)":
            lw_dual_ba * ka_competitive * (stab_mm_10 ** 0.50) * len_w * (mf_proc ** 1.00) * sup_rb_bj25,

        # ==================== MONOLITHIC MS-TRAINED COMPARATORS ====================
        "M01 | MS-Trained (Flank-Blind): NetMHCpan 4.2 EL x RiboNN":                lw_nmp_el * ir_nmp_el * sup_rb10,
        "M02 | MS-Trained (Flank-Blind): MHCflurry 2.5.45 No-Flank x RiboNN":       lw_mf_nf * ir_mf_nf * sup_rb10,
        "M03 | MS-Trained (Flank-Blind): MHCPrime Conformer x RiboNN":              lw_prime * ir_prime * sup_rb10,
        "M04 | MS-Trained (15-aa Flanks): MHCflurry 2.5.45 x RiboNN":               lw_mf_fl * ir_mf_fl * sup_rb10,
        "M05 | MS-Trained (10-aa Flanks): HLApollo x RiboNN":                       lw_ap * ir_ap * sup_rb10,
        "M06 | Frozen Open-Source Ensemble (SimpleTE)":                             core_open_soft * sup_st05,
        "M07 | Open-Source Ensemble + RiboNN + Bekker-Jensen (w=0.25)":             core_open_soft * sup_rb_bj25,
        "M08 | Three-Model Ensemble + RiboNN + Bekker-Jensen (w=0.25)":             core_3_soft * sup_rb_bj25,
    }


def cys_audit(df: pd.DataFrame, score: np.ndarray) -> tuple[float, float]:
    m = (df["is_cta"] == 0).to_numpy() & (df["nmp42_ba_pct"].to_numpy(np.float64) <= 0.5)
    sc = np.nan_to_num(score[m], nan=-1e9)
    has_c = df.loc[m, "peptide"].str.contains("C", regex=False).to_numpy()
    t1 = np.percentile(sc, 99.0)
    t5 = np.percentile(sc, 95.0)
    return float((sc[has_c] >= t1).mean() / max((sc[~has_c] >= t1).mean(), 1e-9)), float((sc[has_c] >= t5).mean() / max((sc[~has_c] >= t5).mean(), 1e-9))


def per_allele_stability_diagnostic(dfs: dict[str, pd.DataFrame]) -> dict[str, dict[str, float]]:
    """Measure exact per-allele lift from adding same-allele NetMHCstabpan physical half-life to NetMHCpan 4.2 BA."""
    out: dict[str, dict[str, list[float]]] = {}
    for cell, df in dfs.items():
        y_col = "is_ms_bioworks_astral" if "is_ms_bioworks_astral" in df.columns else "is_ms_biognosys"
        sub = df[df["is_cta"] == 0]
        al = sub["nmp42_ba_best_allele"].fillna("").astype(str).to_numpy()
        y = sub[y_col].to_numpy(np.int8)
        sup = np.log2(1.0 + np.maximum(sub["peptide_tpm"].fillna(0).to_numpy(float) * np.exp(np.nan_to_num(sub["ribonn_te"].to_numpy(float), nan=0.0)), 0.0))
        ba = inv_r(sub["nmp42_ba_pct"].to_numpy(float), 0.01) * sup
        hl = np.where(np.isfinite(sub["netmhcstabpan_on_ba_allele_hl"].to_numpy(float)), np.maximum(sub["netmhcstabpan_on_ba_allele_hl"].to_numpy(float), 0.01), 0.5)
        ba_hl = ba * ((hl / (hl + 1.0)) ** 0.50)
        ba_pr = (inv_r(sub["nmp42_ba_pct"].to_numpy(float), 0.01) ** 0.80) * (inv_r(np.nan_to_num(sub["netmhcstabpan_on_ba_allele_pr"].to_numpy(float), nan=5.0), 0.05) ** 0.20) * sup
        for a in np.unique(al):
            m = (al == a)
            if y[m].sum() < 50:
                continue
            ap_ba = average_precision_score(y[m], np.nan_to_num(ba[m], nan=-1e9))
            ap_hl = average_precision_score(y[m], np.nan_to_num(ba_hl[m], nan=-1e9))
            ap_pr = average_precision_score(y[m], np.nan_to_num(ba_pr[m], nan=-1e9))
            out.setdefault(a, {"ba": [], "ba_hl": [], "ba_pr": [], "n_pos": []})
            out[a]["ba"].append(ap_ba)
            out[a]["ba_hl"].append(ap_hl)
            out[a]["ba_pr"].append(ap_pr)
            out[a]["n_pos"].append(float(y[m].sum()))
    return {
        a: {
            "ba_auprc": float(np.mean(v["ba"])),
            "ba_plus_hl_sat_auprc": float(np.mean(v["ba_hl"])),
            "ba_plus_stab_pr20_auprc": float(np.mean(v["ba_pr"])),
            "delta_hl_sat": float(np.mean(v["ba_hl"]) - np.mean(v["ba"])),
            "delta_pr20": float(np.mean(v["ba_pr"]) - np.mean(v["ba"])),
            "n_pos_total": int(sum(v["n_pos"])),
        }
        for a, v in sorted(out.items())
    }


def main() -> None:
    t0 = time.perf_counter()
    bj_z, bj_pct, ccle_z, dogma_proc, plen = load_aux_maps()
    print(f"Loaded aux dogma tables ({len(dogma_proc):,} contexts) in {time.perf_counter()-t0:.1f}s", flush=True)

    # Fail-fast somatic schema smoke check (runs in <1s before scoring 11M full-proteome rows!)
    som_dfs = {}
    for cell in ("COLO829", "HCC1395"):
        sub = pd.read_parquet(SOMATIC / f"{cell}_somatic_all_scores.parquet")
        sub = sub[sub["in_tierB"] == 1].reset_index(drop=True)
        st = pd.read_parquet(STAB_DIR / f"{cell}_somatic_netmhcstabpan.parquet")
        som_dfs[cell] = attach_features(sub, st, dogma_proc, plen, bj_z, bj_pct, ccle_z, is_somatic=True)

    # Load Discovery NUT Carcinoma first -> fit strictly on Discovery!
    nut_dfs = {}
    for cell in ("TC_797", "10_15", "14169", "PER403"):
        df = pd.read_parquet(UNIFIED / f"{cell}_full_proteome.parquet")
        st = pd.read_parquet(STAB_DIR / f"{cell}_full_proteome_netmhcstabpan.parquet")
        nut_dfs[cell] = attach_features(df, st, dogma_proc, plen, bj_z, bj_pct, ccle_z)

    fitted = fit_discovery_parameters(nut_dfs)
    # Fail-fast somatic scoring right away (<1s) so schema errors surface immediately!
    metrics: dict[str, dict[str, list[float]]] = {}

    def rec(m: str, k: str, v: float) -> None:
        metrics.setdefault(m, {}).setdefault(k, []).append(float(v))

    for cell, sub in som_dfs.items():
        agg = MutationAggregator(sub)
        pc = np.add.reduceat(sub["is_ms_hit"].to_numpy(int)[agg.order], agg.starts)
        scores = score_all_dogma_models(sub, fitted, is_somatic=True)
        for m, s in scores.items():
            sc = np.nan_to_num(s, nan=0.0)
            gs = np.add.reduceat(sc[agg.order], agg.starts)
            ord_i = np.argsort(-gs, kind="mergesort")
            pc_o = pc[ord_i]
            rec(m, "blind_somatic", average_precision_score(agg.y_mut, gs))
            rec(m, "somatic_t5", float(pc_o[:5].sum()))
            rec(m, "somatic_t10", float(pc_o[:10].sum()))
            rec(m, "somatic_t20", float(pc_o[:20].sum()))
    print(f"Scored somatic mutations cleanly ({len(metrics)} models) in {time.perf_counter()-t0:.1f}s!", flush=True)
    del som_dfs

    per_allele_nut = per_allele_stability_diagnostic(nut_dfs)

    # 1. Discovery NUT Carcinoma (8-thread parallel metric scoring!)
    with ThreadPoolExecutor(max_workers=8) as pool:
        for cell, df in nut_dfs.items():
            t_c = time.perf_counter()
            scores = score_all_dogma_models(df, fitted, is_somatic=False)
            noncta = (df["is_cta"] == 0).to_numpy()
            cta = (df["is_cta"] == 1).to_numpy()
            y_ast = df["is_ms_bioworks_astral"].to_numpy(np.int8)
            y_bgs = df["is_ms_biognosys"].to_numpy(np.int8)
            has_bgs = bool(y_bgs[noncta].sum() > 0)
            has_cta = bool(y_ast[cta].sum() > 0)
            prm_m = df["prm_copy_number_per_cell"].notna().to_numpy()
            prm_y = df.loc[prm_m, "prm_copy_number_per_cell"].to_numpy(np.float64)
            y_ast_nc = y_ast[noncta]
            y_bgs_nc = y_bgs[noncta]
            y_ast_ct = y_ast[cta]

            def _eval_nut(item):
                m, s = item
                sc = np.nan_to_num(s, nan=-1e9)
                sc_nc = sc[noncta]
                out_r = [
                    ("nut_astral", average_precision_score(y_ast_nc, sc_nc)),
                    ("nut_astral_auroc", roc_auc_score(y_ast_nc, sc_nc)),
                ]
                if has_bgs:
                    out_r.append(("nut_bgs", average_precision_score(y_bgs_nc, sc_nc)))
                if has_cta:
                    out_r.append(("nut_cta", average_precision_score(y_ast_ct, sc[cta])))
                r = spearmanr(sc[prm_m], prm_y).statistic
                if np.isfinite(r):
                    out_r.append(("prm_rho", r))
                return m, out_r

            for m, pairs in pool.map(_eval_nut, scores.items()):
                for k, v in pairs:
                    rec(m, k, v)
            print(f"  Evaluated Discovery {cell} in {time.perf_counter()-t_c:.1f}s", flush=True)
            del scores
    del nut_dfs

    # 2. Held-Out Blind Validation Vault (COLO829 & HCC1395)
    blind_dfs = {}
    with ThreadPoolExecutor(max_workers=8) as pool:
        for cell in ("COLO829", "HCC1395"):
            t_c = time.perf_counter()
            df = pd.read_parquet(UNIFIED / f"{cell}_full_proteome.parquet")
            st = pd.read_parquet(STAB_DIR / f"{cell}_full_proteome_netmhcstabpan.parquet")
            df = attach_features(df, st, dogma_proc, plen, bj_z, bj_pct, ccle_z)
            blind_dfs[cell] = df
            scores = score_all_dogma_models(df, fitted, is_somatic=False)
            noncta = (df["is_cta"] == 0).to_numpy()
            cta = (df["is_cta"] == 1).to_numpy()
            y = df["is_ms_biognosys"].to_numpy(np.int8)
            y_nc = y[noncta]
            y_ct = y[cta]
            cys_mask = noncta & (df["nmp42_ba_pct"].to_numpy(np.float64) <= 0.5)
            has_c = df.loc[cys_mask, "peptide"].str.contains("C", regex=False).to_numpy()

            def _eval_blind(item):
                m, s = item
                sc = np.nan_to_num(s, nan=-1e9)
                sc_nc = sc[noncta]
                sc_c = sc[cys_mask]
                t1 = np.percentile(sc_c, 99.0)
                t5 = np.percentile(sc_c, 95.0)
                c1 = float((sc_c[has_c] >= t1).mean() / max((sc_c[~has_c] >= t1).mean(), 1e-9))
                c5 = float((sc_c[has_c] >= t5).mean() / max((sc_c[~has_c] >= t5).mean(), 1e-9))
                return m, [
                    ("blind_full", average_precision_score(y_nc, sc_nc)),
                    ("blind_full_auroc", roc_auc_score(y_nc, sc_nc)),
                    ("blind_p500", p500(y_nc, sc_nc)),
                    ("blind_cta", average_precision_score(y_ct, sc[cta])),
                    ("cys_1pct", c1),
                    ("cys_5pct", c5),
                ]

            for m, pairs in pool.map(_eval_blind, scores.items()):
                for k, v in pairs:
                    rec(m, k, v)
            print(f"  Evaluated Blind {cell} in {time.perf_counter()-t_c:.1f}s", flush=True)
            del scores
    per_allele_blind = per_allele_stability_diagnostic(blind_dfs)
    del blind_dfs

    out = {
        "diagnostics": fitted["diagnostics"],
        "per_allele_stability_nut": per_allele_nut,
        "per_allele_stability_blind": per_allele_blind,
        "models": {},
    }
    print(f"\n{'Mechanistic Dogma Experiment / Model':76s} | {'NUT Ast':7s} | {'NUT BGS':7s} | {'Blind 2L':8s} | {'P@500':6s} | {'CTAs':6s} | {'Somatic (T5/10/20)':17s} | {'PRM':5s} | {'Cys 1%/5%':11s}")
    print("-" * 170)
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
            f"{m:76s} | {row['nut_astral']:7.4f} | {row['nut_bgs']:7.4f} | {row['blind_full']:8.4f} | "
            f"{row['blind_p500']:5.1f}% | {row['blind_cta']:6.4f} | "
            f"{row['blind_somatic']:.4f} ({row['somatic_t5']}/{row['somatic_t10']}/{row['somatic_t20']})  | "
            f"{row['prm_rho']:+.2f} | {row['cys_1pct']:.2f}x/{row['cys_5pct']:.2f}x"
        )

    print("\n=== Per-Allele NetMHCstabpan Physical Half-Life Diagnostic (NUT Discovery) ===")
    for a, r in per_allele_nut.items():
        print(f"  {a:12s} (n={r['n_pos_total']:5d}): BA={r['ba_auprc']:.4f} | +t1/2 sat={r['ba_plus_hl_sat_auprc']:.4f} ({r['delta_hl_sat']:+.4f}) | +PR20={r['ba_plus_stab_pr20_auprc']:.4f} ({r['delta_pr20']:+.4f})")
    print("=== Per-Allele NetMHCstabpan Physical Half-Life Diagnostic (COLO829/HCC1395 Blind) ===")
    for a, r in per_allele_blind.items():
        print(f"  {a:12s} (n={r['n_pos_total']:5d}): BA={r['ba_auprc']:.4f} | +t1/2 sat={r['ba_plus_hl_sat_auprc']:.4f} ({r['delta_hl_sat']:+.4f}) | +PR20={r['ba_plus_stab_pr20_auprc']:.4f} ({r['delta_pr20']:+.4f})")

    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nSaved deep mechanistic dogma benchmark -> {OUT_JSON} in {time.perf_counter()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
