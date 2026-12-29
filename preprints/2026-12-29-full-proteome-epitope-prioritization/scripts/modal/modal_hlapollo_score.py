"""Run Genentech's HLApollo (compiled Linux ONNX binary from github.com/Genentech/HLApollo)
on Modal across ALL 6 tumor cell lines (COLO829, HCC1395, TC-797, 10-15, 14169, PER403)
and ALL 4 evaluation tiers, plus 2,000 random human 8-12mers x all 24 alleles for
leak-free per-allele smooth logit-tail %Rank calibration, plus no-flank ablation on
COLO829 and TC-797.

Uses 1-CPU containers (since HLA-Apollo is single-threaded ONNX at ~20 rows/s steady-state),
fanned out across ~173 parallel Modal workers (~10-12 min wall-clock total).
"""
from __future__ import annotations

import io
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

os.environ["MODAL_IMAGE_BUILDER_VERSION"] = "2025.06"
import modal
import numpy as np
import pandas as pd

app = modal.App("hlapollo-full-6line-eval")

# Identical definition to cached smoke image -> 0s image rebuild!
hlapollo_image = (
    modal.Image.from_registry("ubuntu:20.04", add_python="3.11")
    .apt_install("git", "git-lfs", "ca-certificates", "libatlas-base-dev")
    .pip_install("numpy", "pandas", "pyarrow")
    .env({"LANG": "C.UTF-8", "LC_ALL": "C.UTF-8", "PYTHONUTF8": "1"})
    .run_commands(
        "git lfs install",
        "git clone https://github.com/Genentech/HLApollo.git /opt/HLApollo",
        "chmod +x /opt/HLApollo/HLA-Apollo",
        "ls -lh /opt/HLApollo/HLA-Apollo",
    )
    .run_commands(
        "/opt/HLApollo/HLA-Apollo /opt/HLApollo/example.csv /tmp/smoke_out.csv && head -n 5 /tmp/smoke_out.csv",
    )
)

ROOT = Path("/Users/iskander/.gemini/antigravity-cli/brain/1ffbd476-1cb1-41af-8df4-fd509f6c08be")
SC = ROOT / "scratch"
OUT_DIR = SC / "hlapollo_scores"
OUT_DIR.mkdir(parents=True, exist_ok=True)

CELL_ALLELES = {
    "COLO829": ["HLA-A*01:01", "HLA-B*08:01", "HLA-B*40:02", "HLA-C*03:04", "HLA-C*07:06"],
    "HCC1395": ["HLA-A*29:02", "HLA-B*08:01", "HLA-B*45:01", "HLA-C*06:02", "HLA-C*07:01"],
    "14169":   ["HLA-A*02:01", "HLA-A*29:02", "HLA-B*44:02", "HLA-B*07:02", "HLA-C*07:02", "HLA-C*05:01"],
    "10-15":   ["HLA-A*02:01", "HLA-A*03:01", "HLA-B*35:01", "HLA-B*27:02", "HLA-C*03:03", "HLA-C*02:02"],
    "TC-797":  ["HLA-A*02:01", "HLA-B*18:01", "HLA-B*07:06", "HLA-C*05:01", "HLA-C*07:02"],
    "PER403":  ["HLA-A*02:01", "HLA-A*24:02", "HLA-B*08:01", "HLA-B*35:01", "HLA-C*04:01", "HLA-C*07:01"],
}
STD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def format_nflank(seq: object) -> str:
    s = "".join(ch for ch in str(seq or "").strip().upper() if ch in STD_AA)
    s = s[-10:]
    return ("*" * (10 - len(s))) + s


def format_cflank(seq: object) -> str:
    s = "".join(ch for ch in str(seq or "").strip().upper() if ch in STD_AA)
    s = s[:10]
    return s + ("*" * (10 - len(s)))


def to_apollo_allele(a: str) -> str:
    s = str(a).strip()
    return s[4:] if s.startswith("HLA-") else s


def fit_smooth_logit_survival(ref_logits: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, float, float]:
    """Map unbounded HLApollo logit -> smooth per-allele %Rank in (0, 100] with zero top ties."""
    s = np.sort(np.asarray(ref_logits, dtype=float))
    s = s[np.isfinite(s)]
    n = len(s)
    uniq, counts = np.unique(s, return_counts=True)
    surv = (n - np.cumsum(counts) + 0.5 * counts) / n
    y = np.log(np.clip(surv, 1e-7, 1.0 - 1e-7) / (1.0 - np.clip(surv, 1e-7, 1.0 - 1e-7)))
    # Fit upper-tail slope on top 0.5%..10% of 2,000 random peptides (10..200 peptides!)
    mask = (surv >= 0.005) & (surv <= 0.10)
    if mask.sum() >= 8:
        slope_hi, _ = np.polyfit(uniq[mask], y[mask], 1)
        slope_hi = min(float(slope_hi), -0.05)
    else:
        slope_hi = -0.25
    idx_anc = int(np.argmin(np.abs(surv - 0.01)))  # 1.0% anchor (20th highest of 2,000)
    return uniq[: idx_anc + 1], y[: idx_anc + 1], float(uniq[idx_anc]), float(y[idx_anc]), slope_hi


def eval_smooth_logit_pct(logits: np.ndarray, model: tuple[np.ndarray, np.ndarray, float, float, float]) -> np.ndarray:
    xs, ys, x_anc, y_anc, slope_hi = model
    x = np.asarray(logits, dtype=float)
    y = np.interp(x, xs, ys)
    hi = x > x_anc
    y[hi] = y_anc + slope_hi * (x[hi] - x_anc)
    lo = x < xs[0]
    y[lo] = ys[0]
    surv = 1.0 / (1.0 + np.exp(-np.clip(y, -40.0, 40.0)))
    return np.where(np.isfinite(x), surv * 100.0, np.nan)


@app.function(image=hlapollo_image, cpu=1.0, memory=3072, timeout=1800)
def run_hlapollo_shard(shard_id: int, parquet_bytes: bytes) -> bytes:
    """Run ./HLA-Apollo on a 10k-row shard in a dedicated 1-CPU container."""
    t0 = time.perf_counter()
    df = pd.read_parquet(io.BytesIO(parquet_bytes))
    env = {
        **os.environ,
        "LANG": "C.UTF-8",
        "LC_ALL": "C.UTF-8",
        "PYTHONUTF8": "1",
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
    }
    with tempfile.TemporaryDirectory() as td:
        in_csv = Path(td) / f"in_{shard_id}.csv"
        out_csv = Path(td) / f"out_{shard_id}.csv"
        df[["allele", "peptide", "n_flank", "c_flank"]].to_csv(in_csv, index=False)
        res = subprocess.run(
            ["/opt/HLApollo/HLA-Apollo", str(in_csv), str(out_csv)],
            cwd="/opt/HLApollo",
            env=env,
            capture_output=True,
            text=True,
        )
        if res.returncode != 0:
            raise RuntimeError(f"Shard {shard_id} failed ({res.returncode}):\nSTDOUT:{res.stdout[-500:]}\nSTDERR:{res.stderr[-500:]}")
        out_df = pd.read_csv(out_csv)
    dt = time.perf_counter() - t0
    print(f"  [Shard {shard_id:03d}] Scored {len(out_df):,} rows in {dt:.1f}s ({len(out_df)/max(dt,0.1):.1f} rows/s)", flush=True)
    keep = ["allele", "peptide", "n_flank", "c_flank", "invalid_allele", "train_allele", "mhc_pred_0", "mhc_pred_0_rank"]
    out_df = out_df[keep]
    buf = io.BytesIO()
    out_df.to_parquet(buf, index=False)
    return buf.getvalue()


@app.local_entrypoint()
def main():
    sys.path.insert(0, str(SC))
    from bakeoff_topiary_full_space import load_all_cohorts

    t_start = time.perf_counter()
    print("Collecting all unique HLApollo queries across all 6 cell lines & 4 tiers...", flush=True)
    cohorts = load_all_cohorts()

    tables: dict[str, tuple[str, pd.DataFrame]] = {
        "COLO829_noncta_300g": ("COLO829", pd.read_parquet(SC / "noncta_proteome_data" / "COLO829_noncta_300g_all_scores.parquet")),
        "HCC1395_noncta_300g": ("HCC1395", pd.read_parquet(SC / "noncta_proteome_data" / "HCC1395_noncta_300g_all_scores.parquet")),
        "COLO829_cta":         ("COLO829", cohorts["cc"]),
        "HCC1395_cta":         ("HCC1395", cohorts["ch"]),
        "COLO829_somatic":     ("COLO829", cohorts["mc"]),
        "HCC1395_somatic":     ("HCC1395", cohorts["mh"]),
    }
    for c in ("TC-797", "10-15", "14169", "PER403"):
        ck = c.replace("-", "_")
        tables[f"{ck}_300g"] = (c, pd.read_parquet(SC / "nut_blind_data" / "scored" / f"{ck}_300g_tierB_base.parquet"))
        tables[f"{ck}_cta"]  = (c, pd.read_parquet(SC / "nut_blind_data" / "scored" / f"{ck}_cta_tierB_base.parquet"))
        tables[f"{ck}_prm"]  = (c, pd.read_parquet(SC / "nut_blind_data" / "scored" / f"{ck}_prm_base.parquet"))

    # 1. 2,000 random human 8-12mers (with their native 10-aa flanks if available, or ******) across all 24 alleles
    ref_df = pd.read_parquet(SC / "nut_blind_data" / "ref_10k_human_8_12mers.parquet").head(2000).copy()
    ref_nf = [format_nflank(x) for x in ref_df["n_flank"]] if "n_flank" in ref_df.columns else ["**********"] * len(ref_df)
    ref_cf = [format_cflank(x) for x in ref_df["c_flank"]] if "c_flank" in ref_df.columns else ["**********"] * len(ref_df)
    all_alleles = sorted({a for als in CELL_ALLELES.values() for a in als})

    query_frames: list[pd.DataFrame] = []
    for a in all_alleles:
        query_frames.append(pd.DataFrame({
            "allele": to_apollo_allele(a),
            "peptide": ref_df["peptide"].astype(str).to_numpy(),
            "n_flank": ref_nf,
            "c_flank": ref_cf,
        }))

    # 2. All cohort tables (flanked) + no-flank ablation on COLO829_noncta_300g and TC_797_300g
    for tname, (cell, df) in tables.items():
        sub = df[df["peptide"].astype(str).str.len().between(8, 12)].copy()
        nf = [format_nflank(x) for x in sub["n_flank"]]
        cf = [format_cflank(x) for x in sub["c_flank"]]
        u = pd.DataFrame({"peptide": sub["peptide"].to_numpy(), "n_flank": nf, "c_flank": cf}).drop_duplicates()
        for a in CELL_ALLELES[cell]:
            ap_a = to_apollo_allele(a)
            query_frames.append(pd.DataFrame({
                "allele": ap_a,
                "peptide": u["peptide"].to_numpy(),
                "n_flank": u["n_flank"].to_numpy(),
                "c_flank": u["c_flank"].to_numpy(),
            }))
            if tname in ("COLO829_noncta_300g", "TC_797_300g"):
                up = sub["peptide"].drop_duplicates().to_numpy()
                query_frames.append(pd.DataFrame({
                    "allele": ap_a,
                    "peptide": up,
                    "n_flank": "**********",
                    "c_flank": "**********",
                }))

    all_q = pd.concat(query_frames, ignore_index=True).drop_duplicates().reset_index(drop=True)
    print(f"Total deduplicated HLApollo queries: {len(all_q):,}", flush=True)

    # Shard into 10,000-row chunks on 1-CPU Modal workers
    chunk_size = 10_000
    shards = []
    for i in range(0, len(all_q), chunk_size):
        buf = io.BytesIO()
        all_q.iloc[i : i + chunk_size].to_parquet(buf, index=False)
        shards.append((len(shards), buf.getvalue()))
    print(f"Dispatching {len(shards)} parallel 1-CPU Modal workers (~10k rows/worker)...", flush=True)

    results = list(run_hlapollo_shard.starmap(shards))
    full_out = pd.concat([pd.read_parquet(io.BytesIO(b)) for b in results], ignore_index=True)
    print(f"Completed ALL {len(full_out):,} HLApollo predictions in {(time.perf_counter()-t_start)/60:.2f} min!", flush=True)

    # Fit per-allele smooth logit-tail %Rank strictly on the 2,000 unlabeled random peptides per allele!
    ref_keys = set(zip(ref_df["peptide"].astype(str), ref_nf, ref_cf))
    is_ref = [t in ref_keys for t in zip(full_out["peptide"], full_out["n_flank"], full_out["c_flank"])]
    ref_out = full_out[is_ref].copy()
    ref_out.to_parquet(OUT_DIR / "hlapollo_ref2000_24alleles.parquet", index=False)

    per_allele_models: dict[str, tuple[np.ndarray, np.ndarray, float, float, float]] = {}
    for ap_a, grp in ref_out.groupby("allele"):
        per_allele_models[str(ap_a)] = fit_smooth_logit_survival(grp["mhc_pred_0"].to_numpy(float))

    # Compute per-allele smooth %Rank for EVERY row in full_out
    pa_pct = np.full(len(full_out), np.nan, dtype=float)
    for ap_a, idx in full_out.groupby("allele").groups.items():
        if str(ap_a) in per_allele_models:
            pa_pct[idx] = eval_smooth_logit_pct(full_out.loc[idx, "mhc_pred_0"].to_numpy(float), per_allele_models[str(ap_a)])
    full_out["per_allele_pct"] = pa_pct

    # Build fast lookups
    keys = (full_out["allele"] + "|" + full_out["peptide"] + "|" + full_out["n_flank"] + "|" + full_out["c_flank"]).tolist()
    lk_logit = dict(zip(keys, full_out["mhc_pred_0"].to_numpy(float)))
    lk_gpct  = dict(zip(keys, full_out["mhc_pred_0_rank"].to_numpy(float)))
    lk_papct = dict(zip(keys, full_out["per_allele_pct"].to_numpy(float)))
    lk_inv   = dict(zip(keys, full_out["invalid_allele"].to_numpy(bool)))

    def agg_best(df: pd.DataFrame, cell: str, use_flanks: bool) -> pd.DataFrame:
        alleles = CELL_ALLELES[cell]
        peps = df["peptide"].astype(str).tolist()
        nfs = [format_nflank(x) for x in df["n_flank"]] if use_flanks else ["**********"] * len(peps)
        cfs = [format_cflank(x) for x in df["c_flank"]] if use_flanks else ["**********"] * len(peps)

        # Best by native global rank (and best by per-allele smooth %Rank!)
        b_gpct = np.full(len(peps), np.nan, dtype=float)
        b_glogit = np.full(len(peps), np.nan, dtype=float)
        b_gal = [""] * len(peps)

        b_papct = np.full(len(peps), np.nan, dtype=float)
        b_palogit = np.full(len(peps), np.nan, dtype=float)
        b_paal = [""] * len(peps)

        for i, (p, nf, cf) in enumerate(zip(peps, nfs, cfs)):
            if not (8 <= len(p) <= 12):
                continue
            gp_min, gl_best, ga_best = 1e9, -1e9, ""
            pp_min, pl_best, pa_best = 1e9, -1e9, ""
            for a in alleles:
                ap_a = to_apollo_allele(a)
                k = f"{ap_a}|{p}|{nf}|{cf}"
                if k not in lk_gpct or lk_inv.get(k, False):
                    continue
                gp = lk_gpct[k]
                pp = lk_papct[k]
                lg = lk_logit[k]
                if np.isfinite(gp) and gp < gp_min:
                    gp_min, gl_best, ga_best = gp, lg, a
                if np.isfinite(pp) and pp < pp_min:
                    pp_min, pl_best, pa_best = pp, lg, a
            if ga_best:
                b_gpct[i], b_glogit[i], b_gal[i] = gp_min, gl_best, ga_best
            if pa_best:
                b_papct[i], b_palogit[i], b_paal[i] = pp_min, pl_best, pa_best

        pref = "hlapollo" if use_flanks else "hlapollo_noflank"
        return pd.DataFrame({
            "peptide": peps,
            f"{pref}_global_pct": b_gpct,
            f"{pref}_logit": b_glogit,
            f"{pref}_global_best_allele": b_gal,
            f"{pref}_per_allele_pct": b_papct,
            f"{pref}_per_allele_logit": b_palogit,
            f"{pref}_per_allele_best_allele": b_paal,
        })

    for tname, (cell, df) in tables.items():
        res = agg_best(df, cell, use_flanks=True)
        if tname in ("COLO829_noncta_300g", "TC_797_300g"):
            res_nf = agg_best(df, cell, use_flanks=False)
            for col in res_nf.columns:
                if col != "peptide":
                    res[col] = res_nf[col]
        out_p = OUT_DIR / f"{tname}_hlapollo.parquet"
        res.to_parquet(out_p, index=False)
        cov = np.isfinite(res["hlapollo_global_pct"]).mean() * 100.0
        print(
            f"  Saved {out_p.name}: rows={len(res):,}, 8-12mer cov={cov:.1f}%, "
            f"med_global={np.nanmedian(res['hlapollo_global_pct']):.3f}%, "
            f"med_per_allele={np.nanmedian(res['hlapollo_per_allele_pct']):.3f}%",
            flush=True,
        )

    print(f"\nDONE! All HLApollo parquets saved to {OUT_DIR} in {(time.perf_counter()-t_start)/60:.2f} min.", flush=True)
