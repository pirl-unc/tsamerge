"""Permanently Cached Antigen Processing Benchmark Pipeline on Modal:
Scores EVERY antigen processing predictor in mhctools 4.52.1 uniformly across:
  - Stage 1 Discovery: ALL 4 Unpublished NUT Carcinoma Cell Lines (TC-797, 10-15, 14169, PER403; 300g + CTA + PRM)
  - Stage 2 Blind Validation: FULL ~18,332-Gene Expressed Non-CTA Proteome of COLO829 & HCC1395

Predictors scored & permanently cached (alongside already-cached MHCflurry Processing & DeepTAP):
  1. Pepsickle (human_only=True, epitope model):
     - pep_human_cterm, pep_human_nterm_cterm, pep_human_internal_survival, pep_human_cterm_max_internal
     (single-pass per-window/per-protein _cleavage_probs_in_process -> 40x faster!)
  2. NetCleave_I (C-terminal proteasome cleavage neural net, batched -> ~15k peps/s)
  3. ERAMER (ERAP1 N-terminal trimming PWM: eramer_k3, eramer_k4, eramer_mean_34)
  4. HumanTAPSMM (Peters/IEDB TAP matrix: tapsmm_k0, tapsmm_max_k0_4)
  5. MEROPS Cathepsin L C-terminal junction PWM (ctsl_pep, ctsl_cfl, ctsl_tot)
  6. Endogenous peptidase sequence motifs (erap2_p1_rk, erap2_n1_rk, nrdc_dibasic, thop1_cprox)
"""
from __future__ import annotations

import math
import os
import time
from pathlib import Path

os.environ["MODAL_IMAGE_BUILDER_VERSION"] = "2025.06"
import modal
import numpy as np
import pandas as pd

app = modal.App("antigen-processing-all-cohorts-v1")
vol = modal.Volume.from_name("proteome-abundance-bench", create_if_missing=False)

proc_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("git", "curl", "unzip")
    .pip_install(
        "numpy",
        "pandas",
        "pyarrow",
        "scipy",
        "scikit-learn",
        "torch",
        "biopython",
        "joblib",
        "pepsickle==0.1.3",
        "tensorflow-cpu",
        "mhctools==4.52.1",
        "peptides>=0.5",
    )
    .pip_install("openpyxl")
)

ROOT = Path("/Users/iskander/.gemini/antigravity-cli/brain/1ffbd476-1cb1-41af-8df4-fd509f6c08be")
NUT_LOCAL = ROOT / "scratch" / "nut_blind_data" / "scored"
COLO_LOCAL = Path("/Users/iskander/data/epitope_bench_cache/colo_hcc_full_proteome_v1")
NUT_CACHE = Path("/Users/iskander/data/epitope_bench_cache/nut_processing_v1")
NUT_CACHE.mkdir(parents=True, exist_ok=True)
COLO_LOCAL.mkdir(parents=True, exist_ok=True)

NUT_CELLS = ("TC-797", "10-15", "14169", "PER403")
COLO_CELLS = ("COLO829", "HCC1395")
STD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def _load_unique_peps_for_cohort(cohort: str, cell: str) -> pd.DataFrame:
    """Load unique (peptide, n_flank, c_flank) rows on the Modal volume for one cell line."""
    if cohort == "nut":
        ck = cell.replace("-", "_")
        base_dir = Path("/data/nut_blind_v1")
        parts = []
        for fn in (f"{ck}_300g_tierB_base.parquet", f"{ck}_cta_tierB_base.parquet", f"{ck}_prm_base.parquet"):
            p = base_dir / fn
            if p.exists():
                parts.append(pd.read_parquet(p, columns=["peptide", "n_flank", "c_flank"]))
        df = pd.concat(parts, ignore_index=True)
        # Prefer rows with non-empty flanks when deduplicating
        df["_fl"] = df["n_flank"].fillna("").str.len() + df["c_flank"].fillna("").str.len()
        df = df.sort_values("_fl", ascending=False).drop_duplicates("peptide").drop(columns=["_fl"]).reset_index(drop=True)
        return df
    elif cohort == "colo_hcc":
        p = Path(f"/data/colo_hcc_full_proteome_v1/{cell}_full_noncta_base.parquet")
        return pd.read_parquet(p, columns=["peptide", "n_flank", "c_flank"]).drop_duplicates("peptide").reset_index(drop=True)
    raise ValueError(cohort)


@app.function(image=proc_image, cpu=4.0, memory=12288, timeout=1800, volumes={"/data": vol})
def score_pepsickle_shard(cohort: str, cell: str, shard_idx: int, n_shards: int) -> list[tuple[str, float, float, float, float]]:
    """Score Pepsickle human_only=True (cterm, nterm_cterm, internal_survival, cterm_max_internal)
    in ONE single pass per peptide window using _cleavage_probs_in_process().
    """
    import torch
    import mhctools
    from mhctools.processing_predictor import SCORING_MODES

    torch.set_num_threads(4)
    t0 = time.perf_counter()
    vol.reload()
    df = _load_unique_peps_for_cohort(cohort, cell)
    n = len(df)
    sub = df.iloc[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards]

    pred = mhctools.Pepsickle(model_type="epitope", human_only=True)
    fn_ct = SCORING_MODES["cterm"]
    fn_nc = SCORING_MODES["nterm_cterm"]
    fn_is = SCORING_MODES["internal_survival"]
    fn_mi = SCORING_MODES["cterm_max_internal"]

    rows = []
    for r in sub.itertuples(index=False):
        pep = str(r.peptide).strip().upper()
        nf = "".join(ch for ch in str(r.n_flank or "").strip().upper() if ch in STD_AA)[-8:]
        cf = "".join(ch for ch in str(r.c_flank or "").strip().upper() if ch in STD_AA)[:8]
        if not STD_AA.issuperset(pep) or len(cf) < 3:
            rows.append((pep, math.nan, math.nan, math.nan, math.nan))
            continue
        seq = nf + pep + cf
        pos0 = len(nf)
        end = pos0 + len(pep)
        try:
            pr = pred._cleavage_probs_in_process(seq)
            c_term = float(pr[end - 1])
            n_term = float(pr[pos0 - 1]) if pos0 > 0 else None
            internal = [float(x) for x in pr[pos0 : end - 1]]
            rows.append((
                pep,
                float(fn_ct(c_term, n_term, internal)),
                float(fn_nc(c_term, n_term, internal)) if n_term is not None else math.nan,
                float(fn_is(c_term, n_term, internal)),
                float(fn_mi(c_term, n_term, internal)),
            ))
        except Exception:
            rows.append((pep, math.nan, math.nan, math.nan, math.nan))

    print(f"[Pepsickle {cohort}:{cell} {shard_idx:02d}/{n_shards}] {len(rows):,} peps in {time.perf_counter()-t0:.1f}s", flush=True)
    return rows


@app.function(image=proc_image, cpu=4.0, memory=12288, timeout=1800, volumes={"/data": vol})
def score_netcleave_shard(cohort: str, cell: str, shard_idx: int, n_shards: int) -> list[tuple[str, float]]:
    """Score NetCleave_I C-terminal proteasome cleavage in big chunks (zero per-peptide subprocess overhead)."""
    import logging
    import mhctools
    from mhctools.artifacts import fetch

    logging.getLogger("mhctools").setLevel(logging.ERROR)
    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    data_dir.mkdir(parents=True, exist_ok=True)
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("netcleave", data_dir=data_dir, accept_license=True)

    df = _load_unique_peps_for_cohort(cohort, cell)
    n = len(df)
    sub = df.iloc[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards]

    peps = sub["peptide"].astype(str).tolist()
    nfs = sub["n_flank"].fillna("").astype(str).tolist()
    cfs = sub["c_flank"].fillna("").astype(str).tolist()

    # Keep only valid peptides with >= 3 C-flank residues for NetCleave_I
    valid_idx = [i for i, (p, cf) in enumerate(zip(peps, cfs)) if STD_AA.issuperset(p) and len("".join(ch for ch in cf.upper() if ch in STD_AA)) >= 3]
    out_vals = [math.nan] * len(peps)

    if valid_idx:
        pred = mhctools.NetCleave_I()
        bs = 40_000
        for lo in range(0, len(valid_idx), bs):
            idxs = valid_idx[lo : lo + bs]
            vp = [peps[i] for i in idxs]
            vn = [nfs[i] for i in idxs]
            vc = ["".join(ch for ch in cfs[i].upper() if ch in STD_AA) for i in idxs]
            for i_orig, res in zip(idxs, pred.predict(vp, n_flanks=vn, c_flanks=vc)):
                xs = list(res.filter())
                if xs and xs[0].score is not None:
                    out_vals[i_orig] = float(xs[0].score)

    rows = list(zip(peps, out_vals))
    print(f"[NetCleave_I {cohort}:{cell} {shard_idx:02d}/{n_shards}] {len(rows):,} peps ({len(valid_idx):,} valid) in {time.perf_counter()-t0:.1f}s", flush=True)
    return rows


@app.function(image=proc_image, cpu=4.0, memory=12288, timeout=1800, volumes={"/data": vol})
def score_fast_pwm_tools_shard(cohort: str, cell: str, shard_idx: int, n_shards: int) -> list[tuple]:
    """Score ERAMER (k=3, k=4, mean), HumanTAPSMM (k=0, max 0..4), MEROPS CTSL PWM,
    and endogenous peptidase motifs (ERAP2 P1/N-1, NRDC dibasic, THOP1) in ONE fast pass!
    """
    import mhctools
    from mhctools.artifacts import fetch
    from mhctools.merops_cleavage import load_merops_profiles, merops_pwm_weights

    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    data_dir.mkdir(parents=True, exist_ok=True)
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("eramer", data_dir=data_dir)

    df = _load_unique_peps_for_cohort(cohort, cell)
    n = len(df)
    sub = df.iloc[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards]
    peps = sub["peptide"].astype(str).tolist()
    nfs = sub["n_flank"].fillna("").astype(str).tolist()
    cfs = sub["c_flank"].fillna("").astype(str).tolist()

    # 1. ERAMER k=3 & k=4
    er3_pred = mhctools.ERAMER(precursor_overhangs=(3,))
    er4_pred = mhctools.ERAMER(precursor_overhangs=(4,))
    er3 = [math.nan] * len(peps)
    er4 = [math.nan] * len(peps)
    idx3 = [i for i, nf in enumerate(nfs) if len("".join(ch for ch in nf.upper() if ch in STD_AA)) >= 3]
    idx4 = [i for i, nf in enumerate(nfs) if len("".join(ch for ch in nf.upper() if ch in STD_AA)) >= 4]
    if idx3:
        for i_orig, res in zip(idx3, er3_pred.predict([peps[i] for i in idx3], n_flanks=["".join(ch for ch in nfs[i].upper() if ch in STD_AA) for i in idx3])):
            xs = list(res.filter())
            if xs and xs[0].score is not None:
                er3[i_orig] = float(xs[0].score)
    if idx4:
        for i_orig, res in zip(idx4, er4_pred.predict([peps[i] for i in idx4], n_flanks=["".join(ch for ch in nfs[i].upper() if ch in STD_AA) for i in idx4])):
            xs = list(res.filter())
            if xs and xs[0].score is not None:
                er4[i_orig] = float(xs[0].score)

    # 2. HumanTAPSMM k=0 & max(0..4)
    tap0_pred = mhctools.HumanTAPSMM(precursor_overhangs=(0,), aggregation="max")
    tapm_pred = mhctools.HumanTAPSMM(precursor_overhangs=(0, 1, 2, 3, 4), aggregation="max")
    clean_nfs = ["".join(ch for ch in nf.upper() if ch in STD_AA) for nf in nfs]
    tap0 = [float(xs[0].score) if (xs := list(r.filter())) and xs[0].score is not None else math.nan for r in tap0_pred.predict(peps, n_flanks=clean_nfs)]
    tapm = [float(xs[0].score) if (xs := list(r.filter())) and xs[0].score is not None else math.nan for r in tapm_pred.predict(peps, n_flanks=clean_nfs)]

    # 3. MEROPS CTSL PWM + ERAP2 / NRDC / THOP1 motifs
    merops_data = load_merops_profiles()
    ctsl_w = merops_pwm_weights(merops_data["profiles"]["CTSL"], merops_data["background_frequencies"], 20.0)
    aas = "ACDEFGHIKLMNPQRSTVWY"
    aa2i = {ch: idx for idx, ch in enumerate(aas)}
    pwm_mat = np.zeros((8, 21), dtype=np.float32)
    for ch, idx in aa2i.items():
        for pi in range(8):
            pwm_mat[pi, idx] = float(ctsl_w[ch][pi])

    rows = []
    for i, (p, nf, cf) in enumerate(zip(peps, clean_nfs, cfs)):
        cf_c = "".join(ch for ch in cf.upper() if ch in STD_AA)
        v3, v4 = er3[i], er4[i]
        er_m = float(np.nanmean([v3, v4])) if (np.isfinite(v3) or np.isfinite(v4)) else math.nan

        c_pep = float(
            pwm_mat[0, aa2i.get(p[-4], 20)] + pwm_mat[1, aa2i.get(p[-3], 20)]
            + pwm_mat[2, aa2i.get(p[-2], 20)] + pwm_mat[3, aa2i.get(p[-1], 20)]
        ) if len(p) >= 4 else math.nan
        c_cfl = float(
            pwm_mat[4, aa2i.get(cf_c[0], 20)] + pwm_mat[5, aa2i.get(cf_c[1], 20)]
            + pwm_mat[6, aa2i.get(cf_c[2], 20)] + pwm_mat[7, aa2i.get(cf_c[3], 20)]
        ) if len(cf_c) >= 4 else math.nan
        c_tot = (c_pep + c_cfl) if (np.isfinite(c_pep) and np.isfinite(c_cfl)) else math.nan

        p1_rk = 1 if p and p[0] in ("R", "K") else 0
        n1_rk = 1 if nf and nf[-1] in ("R", "K") else 0
        nrdc = 1 if any(p[j] in ("K", "R") and p[j + 1] in ("K", "R") for j in range(len(p) - 1)) else 0
        L = len(p)
        thop1 = 1 if any(
            p[b - 1] in ("F", "P", "L", "A") and p[b] in ("G", "A", "S")
            for b in range(max(2, L - 4), L - 1)
        ) else 0

        rows.append((p, v3, v4, er_m, tap0[i], tapm[i], c_pep, c_cfl, c_tot, p1_rk, n1_rk, nrdc, thop1))

    print(f"[FastProc {cohort}:{cell} {shard_idx:02d}/{n_shards}] {len(rows):,} peps in {time.perf_counter()-t0:.1f}s", flush=True)
    return rows


@app.function(image=proc_image, cpu=2.0, memory=8192, timeout=300, volumes={"/data": vol})
def save_proc_to_volume(rel_path: str, raw: bytes) -> str:
    vol.reload()
    p = Path("/data") / rel_path
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(raw)
    vol.commit()
    return f"Saved {rel_path} ({len(raw)/1e6:.2f} MB)"


@app.local_entrypoint()
def main(cohort: str = "nut"):
    t0 = time.perf_counter()
    if cohort == "nut":
        cells = NUT_CELLS
        n_ps = 4   # 4 shards/cell = 16 parallel Pepsickle workers
        n_nc = 2   # 2 shards/cell = 8 parallel NetCleave workers
        n_fp = 2   # 2 shards/cell = 8 parallel FastProc workers
    elif cohort == "colo_hcc":
        cells = COLO_CELLS
        n_ps = 32  # 32 shards/cell = 64 parallel Pepsickle workers (~3-4 min for ~1.5M peps/cell!)
        n_nc = 8   # 8 shards/cell = 16 parallel NetCleave workers
        n_fp = 8   # 8 shards/cell = 16 parallel FastProc workers
    else:
        raise ValueError(f"Unknown cohort {cohort}")

    print(f"Launching full antigen processing suite on Modal for cohort={cohort} ({cells})...", flush=True)
    ps_h = {c: [score_pepsickle_shard.spawn(cohort, c, i, n_ps) for i in range(n_ps)] for c in cells}
    nc_h = {c: [score_netcleave_shard.spawn(cohort, c, i, n_nc) for i in range(n_nc)] for c in cells}
    fp_h = {c: [score_fast_pwm_tools_shard.spawn(cohort, c, i, n_fp) for i in range(n_fp)] for c in cells}

    for c in cells:
        ps_rows = [r for h in ps_h[c] for r in h.get()]
        nc_rows = [r for h in nc_h[c] for r in h.get()]
        fp_rows = [r for h in fp_h[c] for r in h.get()]

        df_ps = pd.DataFrame(ps_rows, columns=["peptide", "pep_human_cterm", "pep_human_nterm_cterm", "pep_human_internal_survival", "pep_human_cterm_max_internal"]).drop_duplicates("peptide")
        df_nc = pd.DataFrame(nc_rows, columns=["peptide", "netcleave_i"]).drop_duplicates("peptide")
        df_fp = pd.DataFrame(fp_rows, columns=[
            "peptide", "eramer_k3", "eramer_k4", "eramer_mean_34",
            "tapsmm_k0", "tapsmm_max_k0_4",
            "ctsl_pep", "ctsl_cfl", "ctsl_tot",
            "erap2_p1_rk", "erap2_n1_rk", "nrdc_dibasic", "thop1_cprox",
        ]).drop_duplicates("peptide")

        merged = df_ps.merge(df_nc, on="peptide", how="outer").merge(df_fp, on="peptide", how="outer")
        if cohort == "nut":
            ck = c.replace("-", "_")
            fn = f"{ck}_processing.parquet"
            p1 = NUT_LOCAL / fn
            p2 = NUT_CACHE / fn
            merged.to_parquet(p1, index=False)
            merged.to_parquet(p2, index=False)
            print(" ", save_proc_to_volume.remote(f"nut_blind_v1/{fn}", p1.read_bytes()), flush=True)
            print(f"  CACHED {fn} ({len(merged):,} peps) -> {NUT_LOCAL} & {NUT_CACHE}", flush=True)
        else:
            fn = f"{c}_processing.parquet"
            p1 = COLO_LOCAL / fn
            merged.to_parquet(p1, index=False)
            print(" ", save_proc_to_volume.remote(f"colo_hcc_full_proteome_v1/{fn}", p1.read_bytes()), flush=True)
            print(f"  CACHED {fn} ({len(merged):,} peps) -> {COLO_LOCAL}", flush=True)

    print(f"\nCompleted ALL antigen processing predictors for {cohort} in {(time.perf_counter()-t0)/60:.2f} min!", flush=True)
