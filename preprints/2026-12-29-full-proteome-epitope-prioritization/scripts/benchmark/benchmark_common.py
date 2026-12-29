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
