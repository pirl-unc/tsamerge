"""Shared self-contained helpers for the 2026-12 full-proteome epitope prioritization benchmarks.

Replaces ad-hoc scratch imports with one clean, standalone module so every benchmark
script runs cleanly against an archive directory configured via EPITOPE_BENCH_CACHE.
"""
from __future__ import annotations

import math
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score


def default_preprint_dir() -> Path:
    return Path(__file__).resolve().parents[2]


def default_results_dir() -> Path:
    env_dir = os.environ.get("EPITOPE_BENCH_RESULTS")
    p = Path(env_dir) if env_dir else (default_preprint_dir() / "results")
    p.mkdir(parents=True, exist_ok=True)
    return p


def default_cache_dir() -> Path:
    return Path(os.environ.get("EPITOPE_BENCH_CACHE", "/Users/iskander/data/epitope_bench_cache"))


def default_hitlist_dir() -> Path:
    return Path(os.environ.get("HITLIST_CACHE_DIR", "/Users/iskander/Library/Caches/hitlist"))


def canon_mut_key(row) -> str:
    """Canonical mutation identifier collapsing isoforms and adjacent genomic records."""
    g = str(row.primary_gene).strip()
    gv = str(row.genomic_variant).strip()
    pc = str(row.protein_change).strip()
    m = re.findall(r"(chr[0-9XYM]+):(\d+)", gv)
    if m:
        chrs = sorted({c for c, _ in m})
        pos = min(int(p) for _, p in m)
        return f"{g}|{','.join(chrs)}:{pos // 10}"
    mp = re.search(r"p\.[A-Za-z0-9_*]+", pc)
    if mp:
        return f"{g}|{mp.group(0)}"
    return f"{g}|{row.antigen_class}"


class MutationAggregator:
    """Fast vectorized peptide -> mutation aggregator (max and log-sum-exp)."""

    def __init__(self, d: pd.DataFrame):
        keys = [canon_mut_key(r) for r in d.itertuples(index=False)]
        codes, uniques = pd.factorize(pd.Index(keys), sort=False)
        self.n_mut = len(uniques)
        self.mut_names = np.asarray(uniques, dtype=object)
        order = np.argsort(codes, kind="mergesort")
        self.order = order
        sorted_codes = codes[order]
        self.starts = np.flatnonzero(np.concatenate(([True], sorted_codes[1:] != sorted_codes[:-1])))
        y_pep = d["is_ms_hit"].to_numpy(dtype=int)[order]
        self.y_mut = np.maximum.reduceat(y_pep, self.starts)
        genes = d["primary_gene"].to_numpy(dtype=object)[order]
        self.mut_genes = genes[self.starts]

    def agg_max(self, sc_pep: np.ndarray) -> np.ndarray:
        s = np.asarray(sc_pep, dtype=float)[self.order]
        s_clean = np.where(np.isfinite(s), s, -np.inf)
        m = np.maximum.reduceat(s_clean, self.starts)
        return np.where(np.isfinite(m), m, np.nan)

    def agg_lse(self, sc_pep: np.ndarray, beta: float = 2.0) -> np.ndarray:
        s = np.asarray(sc_pep, dtype=float)[self.order]
        s_clean = np.where(np.isfinite(s), s, -np.inf)
        m = np.maximum.reduceat(s_clean, self.starts)
        counts = np.diff(np.append(self.starts, len(s)))
        m_rep = np.repeat(m, counts)
        with np.errstate(all="ignore"):
            ex = np.where(
                np.isfinite(s_clean) & np.isfinite(m_rep),
                np.exp(np.clip(beta * (s_clean - m_rep), -50.0, 0.0)),
                0.0,
            )
            sum_ex = np.add.reduceat(ex, self.starts)
            out = m + np.log(np.clip(sum_ex, 1e-12, None)) / beta
        return np.where(np.isfinite(m), out, np.nan)


def eval_vec(sc: np.ndarray, y: np.ndarray) -> dict[str, object]:
    valid = np.isfinite(sc)
    fill = float(np.min(sc[valid]) - 1.0) if valid.any() else -1e9
    s = np.where(valid, sc, fill)
    if y.sum() == 0 or y.sum() == len(y):
        return {"ap": math.nan, "auc": math.nan, "h5": 0, "h10": 0, "h20": 0, "h50": 0, "med": math.nan}
    ap = float(average_precision_score(y, s))
    auc = float(roc_auc_score(y, s))
    order = np.argsort(-s, kind="mergesort")
    rk = np.empty_like(order)
    rk[order] = np.arange(1, len(order) + 1)
    pr = np.sort(rk[y == 1])
    return {
        "ap": ap,
        "auc": auc,
        "h5": int((pr <= 5).sum()),
        "h10": int((pr <= 10).sum()),
        "h20": int((pr <= 20).sum()),
        "h50": int((pr <= 50).sum()),
        "med": float(np.median(pr)),
        "ranks": pr,
    }


def eval_pair(sc_c: np.ndarray, y_c: np.ndarray, sc_h: np.ndarray, y_h: np.ndarray) -> dict[str, float]:
    mc = eval_vec(sc_c, y_c)
    mh = eval_vec(sc_h, y_h)
    return {
        "ap": 0.5 * (float(mc["ap"]) + float(mh["ap"])),
        "ap_c": float(mc["ap"]),
        "ap_h": float(mh["ap"]),
        "auc": 0.5 * (float(mc["auc"]) + float(mh["auc"])),
        "auc_c": float(mc["auc"]),
        "auc_h": float(mh["auc"]),
        "h5": int(mc["h5"]) + int(mh["h5"]),
        "h10": int(mc["h10"]) + int(mh["h10"]),
        "h20": int(mc["h20"]) + int(mh["h20"]),
        "h50": int(mc["h50"]) + int(mh["h50"]),
        "h10_c": int(mc["h10"]),
        "h10_h": int(mh["h10"]),
        "med_c": float(mc["med"]),
        "med_h": float(mh["med"]),
    }


def mut_rec_all_ks(sc_mc: np.ndarray, sc_mh: np.ndarray, ctx: dict) -> dict[str, int]:
    out = {}
    for k in (5, 10, 20, 30, 50, 100):
        tot = 0
        for sc, am, pc in [(sc_mc, ctx["amc"], ctx["pc_c"]), (sc_mh, ctx["amh"], ctx["pc_h"])]:
            s = np.where(np.isfinite(sc), sc, 0.0)
            gm = np.add.reduceat(s[am.order], am.starts)
            ord_ = np.argsort(-gm, kind="mergesort")
            tot += int(pc[ord_[:k]].sum())
        out[f"mut_t{k}"] = tot
    return out


def logit(x: np.ndarray, eps: float = 1e-7) -> np.ndarray:
    c = np.clip(x, eps, 1.0 - eps)
    return np.log(c / (1.0 - c))


def sigmoid(z: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(z, -40.0, 40.0)))


def fit_smooth_tail_rank_transform(
    ref_scores: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, float, float, float]:
    """Smooth logit-survival %Rank calibration on unlabeled reference-proteome scores."""
    s = np.sort(np.asarray(ref_scores, dtype=float))
    s = s[np.isfinite(s)]
    n = len(s)
    uniq, counts = np.unique(s, return_counts=True)
    x = logit(uniq, eps=1e-7)
    surv = (n - np.cumsum(counts) + 0.5 * counts) / n
    y = logit(surv, eps=1e-7)

    upper_mask = (surv >= 0.001) & (surv <= 0.05)
    if upper_mask.sum() >= 10:
        slope_hi, _ = np.polyfit(x[upper_mask], y[upper_mask], 1)
        slope_hi = min(float(slope_hi), -0.15)
    else:
        slope_hi = -1.0
    idx_anc = int(np.argmin(np.abs(surv - 0.002)))
    x_anc = float(x[idx_anc])
    y_anc = float(y[idx_anc])
    return x[: idx_anc + 1], y[: idx_anc + 1], x_anc, y_anc, slope_hi


def apply_smooth_ref_pct(
    df: pd.DataFrame, score_col: str, allele_col: str, ref_df: pd.DataFrame
) -> np.ndarray:
    """Apply smooth per-allele reference-proteome %Rank calibration (zero MS labels)."""
    models = {col: fit_smooth_tail_rank_transform(ref_df[col].to_numpy(float)) for col in ref_df.columns}
    pooled_model = fit_smooth_tail_rank_transform(ref_df.to_numpy(float).ravel())

    vals = df[score_col].to_numpy(float)
    alleles = df[allele_col].astype(str).to_numpy()
    out = np.full(len(df), np.nan, dtype=float)
    for al in np.unique(alleles):
        mask = alleles == al
        x_knots, y_knots, x_anc, y_anc, slope_hi = models.get(al, pooled_model)
        v = vals[mask]
        ok = np.isfinite(v)
        z = logit(v[ok], eps=1e-7)
        eta = np.interp(z, x_knots, y_knots)
        above = z > x_anc
        if np.any(above):
            eta[above] = y_anc + slope_hi * (z[above] - x_anc)
        pct = 100.0 * sigmoid(eta)
        out[np.flatnonzero(mask)[ok]] = pct
    return out


def load_gene_symbol_to_id_map(cache_dir: Path | None = None) -> dict[str, str]:
    """Build a gene_symbol -> Ensembl gene_id lookup strictly from EPITOPE_BENCH_CACHE."""
    cache = Path(cache_dir) if cache_dir is not None else default_cache_dir()
    sym_to_gid: dict[str, str] = {}

    ens_path = cache / "ensembl115_archive" / "ensembl115_proteins.parquet"
    if ens_path.exists():
        enp = pd.read_parquet(ens_path, columns=["gene_id", "gene_symbol"]).dropna()
        for sym, gid in zip(enp["gene_symbol"].astype(str), enp["gene_id"].astype(str)):
            sym_to_gid[sym] = gid.split(".")[0]

    for rel in (
        "nut_full_proteome_v1/noncta_gene_lookup.parquet",
        "colo_hcc_full_proteome_v1/noncta_gene_lookup.parquet",
    ):
        p = cache / rel
        if p.exists():
            df = pd.read_parquet(p, columns=["gene_id", "gene_symbol"]).dropna()
            for sym, gid in zip(df["gene_symbol"].astype(str), df["gene_id"].astype(str)):
                sym_to_gid[sym] = gid.split(".")[0]

    cta_genes_path = cache / "cta_somatic_prm_v1" / "cta_study_genes.tsv"
    if cta_genes_path.exists():
        cdf = pd.read_csv(cta_genes_path, sep="\t", usecols=["gene_id", "gene_symbol"]).dropna()
        for sym, gid in zip(cdf["gene_symbol"].astype(str), cdf["gene_id"].astype(str)):
            sym_to_gid[sym] = gid.split(".")[0]

    return sym_to_gid


def load_gene_ribonn_te_map(cache_dir: Path | None = None) -> dict[str, float]:
    """Build UPPER(gene_symbol) -> canonical RiboNN mean TE strictly from EPITOPE_BENCH_CACHE."""
    cache = Path(cache_dir) if cache_dir is not None else default_cache_dir()
    sym_te: dict[str, float] = {}

    sym_to_gid = load_gene_symbol_to_id_map(cache)
    gid_to_syms: dict[str, list[str]] = {}
    for sym, gid in sym_to_gid.items():
        gid_to_syms.setdefault(gid, []).append(sym.strip().upper())

    te_path = cache / "orfdata_simple_te_v3.parquet"
    if te_path.exists():
        te_df = pd.read_parquet(te_path, columns=["gene_id", "is_canon", "tx_ribonn_mean_te"])
        canon = te_df[te_df["is_canon"] == 1].drop_duplicates("gene_id")
        for gid, val in zip(canon["gene_id"].astype(str), canon["tx_ribonn_mean_te"]):
            if pd.notna(val):
                for sym_u in gid_to_syms.get(gid.split(".")[0], ()):
                    sym_te[sym_u] = float(val)

    # Overlay exact canonical gene-level RiboNN TE from non-CTA lookups and unified CTA rows
    for rel in (
        "nut_full_proteome_v1/noncta_gene_lookup.parquet",
        "colo_hcc_full_proteome_v1/noncta_gene_lookup.parquet",
    ):
        p = cache / rel
        if p.exists():
            df = pd.read_parquet(p, columns=["gene_symbol", "ribonn_mean_te"]).dropna()
            for sym, val in zip(df["gene_symbol"].astype(str), df["ribonn_mean_te"]):
                sym_te[sym.strip().upper()] = float(val)

    for cell in ("COLO829", "HCC1395"):
        up = cache / "unified_full_proteome_v1" / f"{cell}_full_proteome.parquet"
        if up.exists():
            udf = pd.read_parquet(up, columns=["primary_gene", "ribonn_te", "is_cta"])
            udf = udf[udf["is_cta"] == 1].dropna(subset=["primary_gene", "ribonn_te"]).drop_duplicates("primary_gene")
            for sym, val in zip(udf["primary_gene"].astype(str), udf["ribonn_te"]):
                sym_te[sym.strip().upper()] = float(val)

    return sym_te


def load_all_cohorts(cache_dir: Path | None = None) -> dict[str, object]:
    """Load Stage 2B CTA and Stage 2C somatic cohorts strictly from EPITOPE_BENCH_CACHE.

    Returns the exact dictionary schema expected by ``run_100pct_full_proteome_sweep.py``
    and ``run_abundance_x_pmhc_ladder.py``: ``cc``, ``ch``, ``yc``, ``yh``, ``mc``,
    ``mh``, ``amc``, ``amh``, ``pc_c``, and ``pc_h``.
    """
    cache = Path(cache_dir) if cache_dir is not None else default_cache_dir()
    cta_dir = cache / "cta_somatic_prm_v1"
    somatic_dir = cache / "somatic_mutants_v1"

    sym_te = load_gene_ribonn_te_map(cache)

    cta_genes = pd.read_csv(cta_dir / "cta_study_genes.tsv", sep="\t")
    sym_ctpm = dict(
        zip(
            cta_genes["gene_symbol"].astype(str).str.strip().str.upper(),
            cta_genes["colo_tpm"].fillna(0.0).astype(float),
        )
    )
    sym_htpm = dict(
        zip(
            cta_genes["gene_symbol"].astype(str).str.strip().str.upper(),
            cta_genes["hcc_tpm"].fillna(0.0).astype(float),
        )
    )

    def enrich_cta(df: pd.DataFrame, tmap: dict[str, float]) -> pd.DataFrame:
        d = df.copy()
        d["gene_tpm"] = d["tpm"].fillna(0.0).clip(lower=0.0)
        pep_tpm: list[float] = []
        psyn05: list[float] = []
        psyn10: list[float] = []
        tr05: list[float] = []
        tr10: list[float] = []
        for r in d.itertuples(index=False):
            gs = [t.strip().upper() for t in str(r.all_cta_genes).split(";") if t.strip()]
            pt = sum(tmap.get(g, 0.0) for g in gs)
            s05 = sum(tmap.get(g, 0.0) * (2.0 ** (0.5 * sym_te.get(g, 0.0))) for g in gs)
            s10 = sum(tmap.get(g, 0.0) * (2.0 ** (1.0 * sym_te.get(g, 0.0))) for g in gs)
            base_t = max(float(r.tpm) if pd.notna(r.tpm) else 0.0, 0.0)
            g0 = str(r.primary_gene).strip().upper()
            te0 = sym_te.get(g0, 0.0)
            pep_tpm.append(pt if pt > 0 else base_t)
            psyn05.append(s05 if s05 > 0 else base_t * (2.0 ** (0.5 * te0)))
            psyn10.append(s10 if s10 > 0 else base_t * (2.0 ** (1.0 * te0)))
            tr05.append(2.0 ** (0.5 * te0))
            tr10.append(2.0 ** (1.0 * te0))
        d["peptide_tpm"] = np.asarray(pep_tpm, dtype=float)
        d["protein_synthesis_a05"] = np.asarray(psyn05, dtype=float)
        d["protein_synthesis_a10"] = np.asarray(psyn10, dtype=float)
        d["translation_rate_a05"] = np.asarray(tr05, dtype=float)
        d["translation_rate_a10"] = np.asarray(tr10, dtype=float)
        if "eramer_k3_4_mean" not in d.columns and {"eramer_k3", "eramer_k4"}.issubset(d.columns):
            k3 = d["eramer_k3"].to_numpy(float)
            k4 = d["eramer_k4"].to_numpy(float)
            with np.errstate(invalid="ignore"):
                d["eramer_k3_4_mean"] = np.where(
                    np.isfinite(k3) & np.isfinite(k4),
                    0.5 * (k3 + k4),
                    np.where(np.isfinite(k3), k3, k4),
                )
        d["is_hla_c"] = d["mf_flank_best_allele"].astype(str).str.contains("HLA-C", regex=False).astype(float)
        return d

    cc = enrich_cta(pd.read_parquet(cta_dir / "COLO829_cta_tierB_all_scores.parquet"), sym_ctpm)
    ch = enrich_cta(pd.read_parquet(cta_dir / "HCC1395_cta_tierB_all_scores.parquet"), sym_htpm)

    def enrich_mut(sample: str) -> pd.DataFrame:
        m = pd.read_parquet(somatic_dir / f"{sample}_somatic_all_scores.parquet")
        if "in_tierB" in m.columns:
            m = m[m["in_tierB"] == 1].reset_index(drop=True)
        else:
            m = m.reset_index(drop=True)
        gup = m["primary_gene"].astype(str).str.split("--").str[0].str.upper().str.strip()
        te_v = gup.map(sym_te).fillna(0.0).to_numpy(float)
        m["gene_tpm"] = m["patient_gene_tpm"].fillna(0.0).clip(lower=0.0)
        m["peptide_tpm"] = m["alt_tpm"].fillna(0.0).clip(lower=0.0)
        m["translation_rate_a05"] = np.power(2.0, 0.5 * te_v)
        m["translation_rate_a10"] = np.power(2.0, 1.0 * te_v)
        m["protein_synthesis_a05"] = m["peptide_tpm"].to_numpy(float) * m["translation_rate_a05"].to_numpy(float)
        m["protein_synthesis_a10"] = m["peptide_tpm"].to_numpy(float) * m["translation_rate_a10"].to_numpy(float)
        if "eramer_k3_4_mean" not in m.columns:
            if "eramer_mean_34" in m.columns:
                m["eramer_k3_4_mean"] = m["eramer_mean_34"].to_numpy(float)
            elif {"eramer_k3", "eramer_k4"}.issubset(m.columns):
                k3 = m["eramer_k3"].to_numpy(float)
                k4 = m["eramer_k4"].to_numpy(float)
                m["eramer_k3_4_mean"] = np.where(
                    np.isfinite(k3) & np.isfinite(k4),
                    0.5 * (k3 + k4),
                    np.where(np.isfinite(k3), k3, k4),
                )
        m["is_hla_c"] = m["mf_flank_best_allele"].astype(str).str.contains("HLA-C", regex=False).astype(float)
        return m

    mc = enrich_mut("COLO829")
    mh = enrich_mut("HCC1395")

    amc = MutationAggregator(mc)
    amh = MutationAggregator(mh)
    pc_c = np.add.reduceat(mc["is_ms_hit"].to_numpy(int)[amc.order], amc.starts)
    pc_h = np.add.reduceat(mh["is_ms_hit"].to_numpy(int)[amh.order], amh.starts)

    return {
        "cc": cc,
        "ch": ch,
        "yc": cc["is_ms_hit"].to_numpy(int),
        "yh": ch["is_ms_hit"].to_numpy(int),
        "mc": mc,
        "mh": mh,
        "amc": amc,
        "amh": amh,
        "pc_c": pc_c,
        "pc_h": pc_h,
    }
