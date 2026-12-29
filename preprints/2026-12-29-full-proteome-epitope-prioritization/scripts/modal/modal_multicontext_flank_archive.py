"""Multi-Context Flank Supplement & Unified CTA+Non-CTA Full-Proteome Archive on Modal.

Scores EVERY alternate Ensembl 115 flanking context (beyond the primary highest-expressed
canonical context already scored in colo_hcc_full_proteome_v1, nut_full_proteome_v1, and
cta_somatic_prm_v1) across EVERY flank-sensitive predictor, at each predictor's exact
lossless flank radius:

  1. MHCflurry 2.5.45 Flanked Presentation & Processing (15-aa N/C flanks):
     - All ~1,534,431 alternate (peptide, n_flank_15, c_flank_15) contexts across
       each of the 6 cell lines where that peptide is in Tier-B (Non-CTA + CTA + NUTM1)
     - Plus allele-independent MHCflurry Processing for all ~1.53M alternate 15-aa contexts
  2. Pepsickle human_only=True 4 modes (8-aa N/C flanks):
     - All ~878,140 alternate (peptide, n_flank_8, c_flank_8) contexts
     - Plus COLO829/HCC1395 CTA contexts missing pep_human_internal_survival
  3. 4-aa Flank Processing Suite (4-aa N/C flanks):
     - DeepTAP (tap_k0, tap_max_k0_4), NetCleave_I (3-aa C-flank), ERAMER (k=3, k=4, mean),
       HumanTAPSMM (k=0, max 0..4), MEROPS Cathepsin L (4-aa C-flank), and ERAP2/NRDC/THOP1 motifs
     - All ~475,631 alternate (peptide, n_flank_4, c_flank_4) contexts + COLO829/HCC1395 CTAs
  4. HLApollo (10-aa *-padded N/C flanks):
     - All ~1,068,678 alternate (peptide, n_flank_10, c_flank_10) contexts paired with
       each peptide's union label-blind candidate alleles across the 6 cell lines

All flank-blind models (MHCPrime, NetMHCpan 4.2 EL/BA, BigMHC_EL, CapHLA, MHCflurry No-Flank/BA)
are strictly invariant to protein flanking context and join losslessly on `peptide`.

Outputs permanently cached to BOTH:
  - Local: /Users/iskander/data/epitope_bench_cache/ensembl115_archive/
  - Modal Volume: proteome-abundance-bench -> /ensembl115_archive/

Run modes:
  --only prep      : Build & upload compact delta input parquets to Modal volume
  --only fast      : MHCflurry 15-aa (GPU) + Pepsickle 8-aa + 4-aa Processing + DeepTAP (parallel!)
  --only hlapollo  : HLApollo 10-aa alternate contexts (parallel 1-CPU containers, checkpointed!)
  --only all       : prep -> fast -> hlapollo (idempotent: skips already-cached outputs)
"""
from __future__ import annotations

import gc
import math
import os
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

os.environ["MODAL_IMAGE_BUILDER_VERSION"] = "2025.06"
import modal
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

app = modal.App("ensembl115-multicontext-flank-archive-v1")
vol = modal.Volume.from_name("proteome-abundance-bench", create_if_missing=False)

# 100% cache-hit Modal images identical to modal_nut_full_proteome.py
mf_gpu_image = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install("numpy", "pandas", "pyarrow", "torch", "mhcflurry==2.5.45")
    .run_commands("mhcflurry-downloads fetch models_class1_presentation")
)

mhctools_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("git", "curl", "unzip")
    .pip_install(
        "torch",
        "pytorch-lightning",
        "mhctools==4.52.1",
        "peptides>=0.5",
        "scikit-learn",
        "scipy",
        "tqdm",
        "pyarrow",
    )
)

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

CACHE = Path("/Users/iskander/data/epitope_bench_cache")
LOCAL_DIR = CACHE / "ensembl115_archive"
LOCAL_DIR.mkdir(parents=True, exist_ok=True)
VOL_DIR = Path("/data/ensembl115_archive")

STD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
CELL_SPECS = [
    ("COLO829", 1, ["HLA-A*01:01", "HLA-B*08:01", "HLA-B*40:02", "HLA-C*03:04", "HLA-C*07:06"]),
    ("HCC1395", 2, ["HLA-A*29:02", "HLA-B*08:01", "HLA-B*45:01", "HLA-C*06:02", "HLA-C*07:01"]),
    ("TC-797",  4, ["HLA-A*02:01", "HLA-B*18:01", "HLA-B*07:06", "HLA-C*05:01", "HLA-C*07:02"]),
    ("10-15",   8, ["HLA-A*02:01", "HLA-A*03:01", "HLA-B*35:01", "HLA-B*27:02", "HLA-C*03:03", "HLA-C*02:02"]),
    ("14169",  16, ["HLA-A*02:01", "HLA-A*29:02", "HLA-B*44:02", "HLA-B*07:02", "HLA-C*07:02", "HLA-C*05:01"]),
    ("PER403", 32, ["HLA-A*02:01", "HLA-A*24:02", "HLA-B*08:01", "HLA-B*35:01", "HLA-C*04:01", "HLA-C*07:01"]),
]
ALL_21_ALLELES = sorted({a for _, _, als in CELL_SPECS for a in als})
ALLELE_TO_BIT = {a: i for i, a in enumerate(ALL_21_ALLELES)}


def to_apollo_allele(a: str) -> str:
    return a[4:] if a.startswith("HLA-") else a


def fmt_nf10(s: object) -> str:
    t = "".join(ch for ch in str(s or "").strip().upper() if ch in STD_AA)[-10:]
    return ("*" * (10 - len(t))) + t


def fmt_cf10(s: object) -> str:
    t = "".join(ch for ch in str(s or "").strip().upper() if ch in STD_AA)[:10]
    return t + ("*" * (10 - len(t)))


@app.function(image=mf_gpu_image, cpu=2.0, memory=8192, timeout=600, volumes={"/data": vol})
def stage_delta_files(files: dict[str, bytes]) -> list[str]:
    vol.reload()
    VOL_DIR.mkdir(parents=True, exist_ok=True)
    saved = []
    for name, raw in files.items():
        p = VOL_DIR / name
        p.write_bytes(raw)
        saved.append(f"{name} ({len(raw)/1e6:.2f} MB)")
    vol.commit()
    return saved


@app.function(image=mf_gpu_image, cpu=2.0, memory=4096, timeout=180, volumes={"/data": vol})
def list_vol_dir() -> list[str]:
    vol.reload()
    return sorted(p.name for p in VOL_DIR.iterdir() if p.is_file()) if VOL_DIR.exists() else []


@app.function(image=mf_gpu_image, cpu=2.0, memory=8192, timeout=300, volumes={"/data": vol})
def download_vol_file(filename: str) -> bytes:
    vol.reload()
    return (VOL_DIR / filename).read_bytes()


@app.function(image=mf_gpu_image, cpu=4.0, memory=16384, timeout=600, volumes={"/data": vol})
def save_vol_file(filename: str, raw: bytes) -> str:
    vol.reload()
    VOL_DIR.mkdir(parents=True, exist_ok=True)
    (VOL_DIR / filename).write_bytes(raw)
    vol.commit()
    return f"Saved {filename} ({len(raw)/1e6:.2f} MB)"


# ------------------------------------------------------------------
# 1. MHCflurry 2.5.45 Flanked Presentation + Processing (15-aa flanks)
# ------------------------------------------------------------------
@app.function(image=mf_gpu_image, gpu="L4", cpu=4.0, memory=24576, timeout=1800, volumes={"/data": vol})
def score_mhcflurry_delta_shard(shard_idx: int, n_shards: int) -> bytes:
    """Score MHCflurry 2.5.45 (15-aa flanks):
      - allele-independent processing_score for every alternate 15-aa context
      - cell-line flanked presentation score, %rank, and best_allele for each cell in cell_line_mask
    """
    from mhcflurry import Class1PresentationPredictor

    t0 = time.perf_counter()
    vol.reload()
    df = pd.read_parquet(VOL_DIR / "delta_flank15_contexts.parquet")
    n = len(df)
    sub = df.iloc[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards].reset_index(drop=True)
    m = len(sub)

    pred = Class1PresentationPredictor.load()
    peps = sub["peptide"].astype(str).tolist()
    nfs = sub["n_flank_15"].fillna("").astype(str).tolist()
    cfs = sub["c_flank_15"].fillna("").astype(str).tolist()
    masks = sub["cell_line_mask"].to_numpy(np.uint8)

    # Allele-independent processing score on ALL rows (fast, single forward pass!)
    proc_all = pred.processing_predictor_with_flanks.predict(
        peptides=peps, n_flanks=nfs, c_flanks=cfs, throw=False, batch_size=16384
    ).astype(np.float32)

    out_cols: dict[str, object] = {
        "peptide": sub["peptide"],
        "n_flank_15": sub["n_flank_15"],
        "c_flank_15": sub["c_flank_15"],
        "mf_flank_proc": proc_all,
    }

    # Cell-line flanked presentation for each cell line present in this shard
    for cell, bit, alleles in CELL_SPECS:
        ck = cell.replace("-", "_")
        idx = np.flatnonzero((masks & bit) != 0)
        pres_v = np.full(m, np.nan, dtype=np.float32)
        pct_v = np.full(m, np.nan, dtype=np.float32)
        best_a = np.full(m, "", dtype=object)
        if len(idx) > 0:
            bs = 150_000
            for lo in range(0, len(idx), bs):
                sl = idx[lo : lo + bs]
                res = pred.predict(
                    peptides=[peps[i] for i in sl],
                    n_flanks=[nfs[i] for i in sl],
                    c_flanks=[cfs[i] for i in sl],
                    alleles=alleles,
                    include_affinity_percentile=False,
                    verbose=0,
                )
                pres_v[sl] = res["presentation_score"].to_numpy(np.float32)
                pct_v[sl] = res["presentation_percentile"].to_numpy(np.float32)
                best_a[sl] = res["best_allele"].astype(str).to_numpy()
        out_cols[f"mf_flank_pres_{ck}"] = pres_v
        out_cols[f"mf_flank_pres_pct_{ck}"] = pct_v
        out_cols[f"mf_flank_best_allele_{ck}"] = best_a

    out_df = pd.DataFrame(out_cols)
    import io
    buf = io.BytesIO()
    out_df.to_parquet(buf, index=False)
    print(f"[MHCflurry 15-aa delta {shard_idx:02d}/{n_shards}] {m:,} contexts in {time.perf_counter()-t0:.1f}s", flush=True)
    return buf.getvalue()


# ------------------------------------------------------------------
# 2. Pepsickle human_only=True 4 modes (8-aa flanks)
# ------------------------------------------------------------------
@app.function(image=proc_image, cpu=4.0, memory=12288, timeout=1800, volumes={"/data": vol})
def score_pepsickle_delta_shard(shard_idx: int, n_shards: int) -> bytes:
    import io
    import torch
    import mhctools
    from mhctools.processing_predictor import SCORING_MODES

    torch.set_num_threads(4)
    t0 = time.perf_counter()
    vol.reload()
    df = pd.read_parquet(VOL_DIR / "delta_flank8_pepsickle.parquet")
    n = len(df)
    sub = df.iloc[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards].reset_index(drop=True)

    pred = mhctools.Pepsickle(model_type="epitope", human_only=True)
    fn_ct = SCORING_MODES["cterm"]
    fn_nc = SCORING_MODES["nterm_cterm"]
    fn_is = SCORING_MODES["internal_survival"]
    fn_mi = SCORING_MODES["cterm_max_internal"]

    m = len(sub)
    v_ct = np.full(m, np.nan, dtype=np.float32)
    v_nc = np.full(m, np.nan, dtype=np.float32)
    v_is = np.full(m, np.nan, dtype=np.float32)
    v_mi = np.full(m, np.nan, dtype=np.float32)

    for i, r in enumerate(sub.itertuples(index=False)):
        pep = str(r.peptide).strip().upper()
        nf = "".join(ch for ch in str(r.n_flank_8 or "").strip().upper() if ch in STD_AA)[-8:]
        cf = "".join(ch for ch in str(r.c_flank_8 or "").strip().upper() if ch in STD_AA)[:8]
        if not STD_AA.issuperset(pep) or len(cf) < 3:
            continue
        seq = nf + pep + cf
        pos0 = len(nf)
        end = pos0 + len(pep)
        try:
            pr = pred._cleavage_probs_in_process(seq)
            c_term = float(pr[end - 1])
            n_term = float(pr[pos0 - 1]) if pos0 > 0 else None
            internal = [float(x) for x in pr[pos0 : end - 1]]
            v_ct[i] = float(fn_ct(c_term, n_term, internal))
            if n_term is not None:
                v_nc[i] = float(fn_nc(c_term, n_term, internal))
            v_is[i] = float(fn_is(c_term, n_term, internal))
            v_mi[i] = float(fn_mi(c_term, n_term, internal))
        except Exception:
            pass

    out_df = pd.DataFrame({
        "peptide": sub["peptide"],
        "n_flank_8": sub["n_flank_8"],
        "c_flank_8": sub["c_flank_8"],
        "pep_human_cterm": v_ct,
        "pep_human_nterm_cterm": v_nc,
        "pep_human_internal_survival": v_is,
        "pep_human_cterm_max_internal": v_mi,
    })
    buf = io.BytesIO()
    out_df.to_parquet(buf, index=False)
    print(f"[Pepsickle 8-aa delta {shard_idx:02d}/{n_shards}] {m:,} contexts in {time.perf_counter()-t0:.1f}s", flush=True)
    return buf.getvalue()


# ------------------------------------------------------------------
# 3. 4-aa Processing Suite: NetCleave_I + ERAMER + HumanTAPSMM + MEROPS CTSL + Motifs
# ------------------------------------------------------------------
@app.function(image=proc_image, cpu=4.0, memory=12288, timeout=1800, volumes={"/data": vol})
def score_proc4_delta_shard(shard_idx: int, n_shards: int) -> bytes:
    import io
    import logging
    import mhctools
    from mhctools.artifacts import fetch
    from mhctools.merops_cleavage import load_merops_profiles, merops_pwm_weights

    logging.getLogger("mhctools").setLevel(logging.ERROR)
    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    data_dir.mkdir(parents=True, exist_ok=True)
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("netcleave", data_dir=data_dir, accept_license=True)
    fetch("eramer", data_dir=data_dir)

    df = pd.read_parquet(VOL_DIR / "delta_flank4_proc.parquet")
    n = len(df)
    sub = df.iloc[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards].reset_index(drop=True)
    m = len(sub)
    peps = sub["peptide"].astype(str).tolist()
    nfs = ["".join(ch for ch in str(x or "").strip().upper() if ch in STD_AA)[-4:] for x in sub["n_flank_4"]]
    cfs = ["".join(ch for ch in str(x or "").strip().upper() if ch in STD_AA)[:4] for x in sub["c_flank_4"]]

    # NetCleave_I (needs >= 3 C-flank residues)
    nc_v = np.full(m, np.nan, dtype=np.float32)
    nc_idx = [i for i, (p, cf) in enumerate(zip(peps, cfs)) if STD_AA.issuperset(p) and len(cf) >= 3]
    if nc_idx:
        nc_pred = mhctools.NetCleave_I()
        bs = 40_000
        for lo in range(0, len(nc_idx), bs):
            idxs = nc_idx[lo : lo + bs]
            for i_orig, res in zip(
                idxs,
                nc_pred.predict([peps[i] for i in idxs], n_flanks=[nfs[i] for i in idxs], c_flanks=[cfs[i] for i in idxs]),
            ):
                xs = list(res.filter())
                if xs and xs[0].score is not None:
                    nc_v[i_orig] = float(xs[0].score)

    # ERAMER k=3, k=4
    er3 = np.full(m, np.nan, dtype=np.float32)
    er4 = np.full(m, np.nan, dtype=np.float32)
    idx3 = [i for i, nf in enumerate(nfs) if len(nf) >= 3]
    idx4 = [i for i, nf in enumerate(nfs) if len(nf) >= 4]
    if idx3:
        p3 = mhctools.ERAMER(precursor_overhangs=(3,))
        for i_orig, res in zip(idx3, p3.predict([peps[i] for i in idx3], n_flanks=[nfs[i] for i in idx3])):
            xs = list(res.filter())
            if xs and xs[0].score is not None:
                er3[i_orig] = float(xs[0].score)
    if idx4:
        p4 = mhctools.ERAMER(precursor_overhangs=(4,))
        for i_orig, res in zip(idx4, p4.predict([peps[i] for i in idx4], n_flanks=[nfs[i] for i in idx4])):
            xs = list(res.filter())
            if xs and xs[0].score is not None:
                er4[i_orig] = float(xs[0].score)
    er_m = np.where(np.isfinite(er3) & np.isfinite(er4), 0.5 * (er3 + er4), np.where(np.isfinite(er3), er3, er4)).astype(np.float32)

    # HumanTAPSMM k=0 & max(0..4)
    tap0_p = mhctools.HumanTAPSMM(precursor_overhangs=(0,), aggregation="max")
    tapm_p = mhctools.HumanTAPSMM(precursor_overhangs=(0, 1, 2, 3, 4), aggregation="max")
    tapsmm0 = np.array(
        [float(xs[0].score) if (xs := list(r.filter())) and xs[0].score is not None else np.nan for r in tap0_p.predict(peps, n_flanks=nfs)],
        dtype=np.float32,
    )
    tapsmmm = np.array(
        [float(xs[0].score) if (xs := list(r.filter())) and xs[0].score is not None else np.nan for r in tapm_p.predict(peps, n_flanks=nfs)],
        dtype=np.float32,
    )

    # MEROPS CTSL PWM + peptidase motifs
    merops_data = load_merops_profiles()
    ctsl_w = merops_pwm_weights(merops_data["profiles"]["CTSL"], merops_data["background_frequencies"], 20.0)
    aa2i = {ch: idx for idx, ch in enumerate("ACDEFGHIKLMNPQRSTVWY")}
    pwm_mat = np.zeros((8, 21), dtype=np.float32)
    for ch, idx in aa2i.items():
        for pi in range(8):
            pwm_mat[pi, idx] = float(ctsl_w[ch][pi])

    ctsl_pep = np.full(m, np.nan, dtype=np.float32)
    ctsl_cfl = np.full(m, np.nan, dtype=np.float32)
    ctsl_tot = np.full(m, np.nan, dtype=np.float32)
    erap2_p1 = np.zeros(m, dtype=np.int8)
    erap2_n1 = np.zeros(m, dtype=np.int8)
    nrdc_db = np.zeros(m, dtype=np.int8)
    thop1_cp = np.zeros(m, dtype=np.int8)

    for i, (p, nf, cf) in enumerate(zip(peps, nfs, cfs)):
        if len(p) >= 4:
            cp = float(
                pwm_mat[0, aa2i.get(p[-4], 20)] + pwm_mat[1, aa2i.get(p[-3], 20)]
                + pwm_mat[2, aa2i.get(p[-2], 20)] + pwm_mat[3, aa2i.get(p[-1], 20)]
            )
            ctsl_pep[i] = cp
            if len(cf) >= 4:
                cc = float(
                    pwm_mat[4, aa2i.get(cf[0], 20)] + pwm_mat[5, aa2i.get(cf[1], 20)]
                    + pwm_mat[6, aa2i.get(cf[2], 20)] + pwm_mat[7, aa2i.get(cf[3], 20)]
                )
                ctsl_cfl[i] = cc
                ctsl_tot[i] = cp + cc
        if p and p[0] in ("R", "K"):
            erap2_p1[i] = 1
        if nf and nf[-1] in ("R", "K"):
            erap2_n1[i] = 1
        if any(p[j] in ("R", "K") and p[j + 1] in ("R", "K") for j in range(len(p) - 1)):
            nrdc_db[i] = 1
        if len(p) >= 5 and p[-4] in ("F", "L", "Y", "W", "A") and p[-3] in ("F", "L", "Y", "W", "A", "V", "I"):
            thop1_cp[i] = 1

    out_df = pd.DataFrame({
        "peptide": sub["peptide"],
        "n_flank_4": sub["n_flank_4"],
        "c_flank_4": sub["c_flank_4"],
        "netcleave_i": nc_v,
        "eramer_k3": er3,
        "eramer_k4": er4,
        "eramer_mean_34": er_m,
        "tapsmm_k0": tapsmm0,
        "tapsmm_max_k0_4": tapsmmm,
        "ctsl_pep": ctsl_pep,
        "ctsl_cfl": ctsl_cfl,
        "ctsl_tot": ctsl_tot,
        "erap2_p1_rk": erap2_p1,
        "erap2_n1_rk": erap2_n1,
        "nrdc_dibasic": nrdc_db,
        "thop1_cprox": thop1_cp,
    })
    buf = io.BytesIO()
    out_df.to_parquet(buf, index=False)
    print(f"[Proc 4-aa delta {shard_idx:02d}/{n_shards}] {m:,} contexts in {time.perf_counter()-t0:.1f}s", flush=True)
    return buf.getvalue()


# ------------------------------------------------------------------
# 4. DeepTAP Precursor Max (k = 0..4, 4-aa N-flank)
# ------------------------------------------------------------------
@app.function(image=mhctools_image, cpu=8.0, memory=16384, timeout=1800, volumes={"/data": vol})
def score_deeptap_delta_shard(shard_idx: int, n_shards: int) -> bytes:
    import io
    import torch
    import mhctools
    from mhctools.artifacts import fetch

    torch.set_num_threads(8)
    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    data_dir.mkdir(parents=True, exist_ok=True)
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("deeptap", data_dir=data_dir)

    df = pd.read_parquet(VOL_DIR / "delta_flank4_proc.parquet", columns=["peptide", "n_flank_4", "c_flank_4"])
    # Deduplicate to unique (peptide, n_flank_4) for DeepTAP!
    df_u = df[["peptide", "n_flank_4"]].drop_duplicates().reset_index(drop=True)
    n = len(df_u)
    sub = df_u.iloc[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards].reset_index(drop=True)
    m = len(sub)
    peps = sub["peptide"].astype(str).tolist()
    nfs = ["".join(ch for ch in str(x or "").strip().upper() if ch in STD_AA)[-4:] for x in sub["n_flank_4"]]

    pred = mhctools.DeepTAP()
    tap_k0 = np.full(m, np.nan, dtype=np.float32)
    tap_max = np.full(m, np.nan, dtype=np.float32)

    # Batch over all unique precursor strings (k = 0..4)
    all_strs: set[str] = set()
    for p, nf in zip(peps, nfs):
        all_strs.add(p)
        for k in range(1, min(4, len(nf)) + 1):
            all_strs.add(nf[-k:] + p)
    str_list = sorted(all_strs)
    score_map: dict[str, float] = {}
    bs = 40_000
    for lo in range(0, len(str_list), bs):
        chunk = str_list[lo : lo + bs]
        for s_in, res in zip(chunk, pred.predict(chunk)):
            xs = list(res.filter())
            if xs and xs[0].score is not None:
                score_map[s_in] = float(xs[0].score)

    for i, (p, nf) in enumerate(zip(peps, nfs)):
        s0 = score_map.get(p, math.nan)
        tap_k0[i] = s0
        best = s0 if math.isfinite(s0) else -1e9
        for k in range(1, min(4, len(nf)) + 1):
            v = score_map.get(nf[-k:] + p, math.nan)
            if math.isfinite(v) and v > best:
                best = v
        if best > -1e8:
            tap_max[i] = best

    out_df = pd.DataFrame({
        "peptide": sub["peptide"],
        "n_flank_4": sub["n_flank_4"],
        "tap_k0": tap_k0,
        "tap_max_k0_4": tap_max,
    })
    buf = io.BytesIO()
    out_df.to_parquet(buf, index=False)
    print(f"[DeepTAP 4-aa delta {shard_idx:02d}/{n_shards}] {m:,} contexts ({len(str_list):,} unique precursors) in {time.perf_counter()-t0:.1f}s", flush=True)
    return buf.getvalue()


# ------------------------------------------------------------------
# 5. HLApollo (10-aa *-padded N/C flanks) on Alternate Contexts
# ------------------------------------------------------------------
@app.function(image=hlapollo_image, cpu=1.0, memory=3072, timeout=2400, max_containers=350)
def score_hlapollo_delta_chunk(payload: tuple[int, list[str], list[str], list[str], list[str]]) -> tuple[int, list[float], list[float]]:
    chunk_idx, peps, als, nfs, cfs = payload
    t0 = time.perf_counter()
    env = {
        **os.environ,
        "LANG": "C.UTF-8",
        "LC_ALL": "C.UTF-8",
        "PYTHONUTF8": "1",
        "OMP_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "ORT_NUM_THREADS": "1",
    }
    with tempfile.TemporaryDirectory() as td:
        in_csv = os.path.join(td, "in.csv")
        out_csv = os.path.join(td, "out.csv")
        pd.DataFrame({
            "allele": als,
            "peptide": peps,
            "n_flank": nfs,
            "c_flank": cfs,
        }).to_csv(in_csv, index=False)
        res_proc = subprocess.run(
            ["/opt/HLApollo/HLA-Apollo", in_csv, out_csv],
            cwd="/opt/HLApollo",
            env=env,
            capture_output=True,
            text=True,
        )
        if res_proc.returncode != 0:
            raise RuntimeError(f"HLApollo delta chunk {chunk_idx} failed: {res_proc.stderr[-400:]}")
        res = pd.read_csv(out_csv)
        pcts = res["mhc_pred_0_rank"].astype(float).tolist()
        logits = res["mhc_pred_0"].astype(float).tolist()
    print(f"[HLApollo 10-aa delta {chunk_idx:04d}] {len(peps):,} rows in {time.perf_counter()-t0:.1f}s ({len(peps)/max(time.perf_counter()-t0, 1e-6):.1f} rows/s)", flush=True)
    return chunk_idx, pcts, logits


# ------------------------------------------------------------------
# Local Prep + Orchestration
# ------------------------------------------------------------------
def build_delta_inputs() -> dict[str, Path]:
    """Build exact deduplicated delta input parquets locally from ensembl115_archive."""
    t0 = time.perf_counter()
    p15 = LOCAL_DIR / "delta_flank15_contexts.parquet"
    p8 = LOCAL_DIR / "delta_flank8_pepsickle.parquet"
    p4 = LOCAL_DIR / "delta_flank4_proc.parquet"
    p10 = LOCAL_DIR / "delta_flank10_hlapollo.parquet"
    if all(p.exists() for p in (p15, p8, p4, p10)):
        print("All 4 delta input parquets already built locally.", flush=True)
        return {"p15": p15, "p8": p8, "p4": p4, "p10": p10}

    print("Building exact multi-context delta parquets from peptide_unique_flank_contexts.parquet...", flush=True)
    ctx = pd.read_parquet(
        LOCAL_DIR / "peptide_unique_flank_contexts.parquet",
        columns=["peptide", "n_flank_15", "c_flank_15", "in_primary_scored", "cell_line_mask"],
    )

    # 1. 15-aa delta for MHCflurry 2.5.45
    d15 = ctx[ctx["in_primary_scored"] == 0][["peptide", "n_flank_15", "c_flank_15", "cell_line_mask"]].reset_index(drop=True)
    d15.to_parquet(p15, index=False)
    print(f"  delta_flank15_contexts.parquet: {len(d15):,} rows ({p15.stat().st_size/1e6:.1f} MB)", flush=True)

    # Collect already-scored 8-aa and 4-aa contexts from tables that have FULL processing (incl. tapsmm/ctsl/internal_survival)
    scored8_full: set[tuple[str, str, str]] = set()
    scored4_full: set[tuple[str, str, str]] = set()
    full_proc_sources = [
        CACHE / "colo_hcc_full_proteome_v1/COLO829_full_noncta_base.parquet",
        CACHE / "colo_hcc_full_proteome_v1/HCC1395_full_noncta_base.parquet",
        CACHE / "nut_full_proteome_v1/nut_union_peps.parquet",
        CACHE / "cta_somatic_prm_v1/TC_797_cta_tierB_base.parquet",
        CACHE / "cta_somatic_prm_v1/10_15_cta_tierB_base.parquet",
        CACHE / "cta_somatic_prm_v1/14169_cta_tierB_base.parquet",
        CACHE / "cta_somatic_prm_v1/PER403_cta_tierB_base.parquet",
    ]
    for sp in full_proc_sources:
        t = pq.read_table(sp, columns=["peptide", "n_flank", "c_flank"])
        for pep, nf, cf in zip(t["peptide"].to_pylist(), t["n_flank"].to_pylist(), t["c_flank"].to_pylist()):
            pep = str(pep)
            nf = "" if nf is None else str(nf)
            cf = "" if cf is None else str(cf)
            scored8_full.add((pep, nf[-8:], cf[:8]))
            scored4_full.add((pep, nf[-4:], cf[:4]))

    # 2. 8-aa delta (Pepsickle) — also covers COLO829/HCC1395 CTAs missing internal_survival!
    u8 = pd.DataFrame({
        "peptide": ctx["peptide"],
        "n_flank_8": ctx["n_flank_15"].str.slice(-8),
        "c_flank_8": ctx["c_flank_15"].str.slice(0, 8),
    }).drop_duplicates().reset_index(drop=True)
    keep8 = np.fromiter((k not in scored8_full for k in zip(u8["peptide"], u8["n_flank_8"], u8["c_flank_8"])), dtype=bool, count=len(u8))
    d8 = u8[keep8].reset_index(drop=True)
    d8.to_parquet(p8, index=False)
    print(f"  delta_flank8_pepsickle.parquet: {len(d8):,} rows ({p8.stat().st_size/1e6:.1f} MB)", flush=True)
    del u8, keep8, d8

    # 3. 4-aa delta (DeepTAP, NetCleave_I, ERAMER, HumanTAPSMM, MEROPS CTSL) — also covers COLO829/HCC1395 CTAs!
    u4 = pd.DataFrame({
        "peptide": ctx["peptide"],
        "n_flank_4": ctx["n_flank_15"].str.slice(-4),
        "c_flank_4": ctx["c_flank_15"].str.slice(0, 4),
    }).drop_duplicates().reset_index(drop=True)
    keep4 = np.fromiter((k not in scored4_full for k in zip(u4["peptide"], u4["n_flank_4"], u4["c_flank_4"])), dtype=bool, count=len(u4))
    d4 = u4[keep4].reset_index(drop=True)
    d4.to_parquet(p4, index=False)
    print(f"  delta_flank4_proc.parquet:      {len(d4):,} rows ({p4.stat().st_size/1e6:.1f} MB)", flush=True)
    del u4, keep4, d4

    # 4. 10-aa delta for HLApollo + union label-blind candidate alleles per peptide (uint32 bitmask over ALL_21_ALLELES!)
    scored10_ap: set[tuple[str, str, str]] = set()
    pep_allele_mask: dict[str, int] = {}

    def add_cand_masks(path: Path, alleles: list[str], mask_col: str | None) -> None:
        cols = ["peptide", "n_flank", "c_flank"] + ([mask_col] if mask_col else ["mf_flank_best_allele"])
        t = pq.read_table(path, columns=cols)
        peps_l = t["peptide"].to_pylist()
        nfs_l = t["n_flank"].to_pylist()
        cfs_l = t["c_flank"].to_pylist()
        if mask_col:
            ms_l = t[mask_col].to_pylist()
            al_bits = [1 << ALLELE_TO_BIT[a] for a in alleles]
            for pep, nf, cf, mval in zip(peps_l, nfs_l, cfs_l, ms_l):
                pep = str(pep)
                scored10_ap.add((pep, str(nf or "")[-10:], str(cf or "")[:10]))
                mv = int(mval) if mval is not None else 0
                ub = 0
                for j, b in enumerate(al_bits):
                    if mv & (1 << j):
                        ub |= b
                if ub:
                    pep_allele_mask[pep] = pep_allele_mask.get(pep, 0) | ub
        else:
            # CTA files: score ALL cell alleles for CTAs (tiny) or best allele
            all_b = 0
            for a in alleles:
                all_b |= (1 << ALLELE_TO_BIT[a])
            for pep, nf, cf in zip(peps_l, nfs_l, cfs_l):
                pep = str(pep)
                scored10_ap.add((pep, str(nf or "")[-10:], str(cf or "")[:10]))
                pep_allele_mask[pep] = pep_allele_mask.get(pep, 0) | all_b

    for cell, _bit, alleles in CELL_SPECS:
        ck = cell.replace("-", "_")
        if cell in ("COLO829", "HCC1395"):
            add_cand_masks(CACHE / f"colo_hcc_full_proteome_v1/{cell}_full_noncta_base.parquet", alleles, "mf_cand_alleles_mask")
            add_cand_masks(CACHE / f"cta_somatic_prm_v1/{cell}_cta_tierB_all_scores.parquet", alleles, None)
        else:
            add_cand_masks(CACHE / f"nut_full_proteome_v1/{ck}_full_noncta_base.parquet", alleles, "mf_cand_alleles_mask")
            add_cand_masks(CACHE / f"cta_somatic_prm_v1/{ck}_cta_tierB_base.parquet", alleles, None)

    u10 = pd.DataFrame({
        "peptide": ctx["peptide"],
        "n_flank_10": ctx["n_flank_15"].str.slice(-10),
        "c_flank_10": ctx["c_flank_15"].str.slice(0, 10),
    }).drop_duplicates().reset_index(drop=True)
    keep10 = np.fromiter((k not in scored10_ap for k in zip(u10["peptide"], u10["n_flank_10"], u10["c_flank_10"])), dtype=bool, count=len(u10))
    d10 = u10[keep10].reset_index(drop=True)
    d10["union_allele_mask"] = np.fromiter((pep_allele_mask.get(p, 0) for p in d10["peptide"]), dtype=np.uint32, count=len(d10))
    d10 = d10[d10["union_allele_mask"] > 0].reset_index(drop=True)
    d10.to_parquet(p10, index=False)
    tot_pairs = int(sum(int(m).bit_count() for m in d10["union_allele_mask"]))
    print(f"  delta_flank10_hlapollo.parquet: {len(d10):,} contexts ({tot_pairs:,} candidate-allele queries, {p10.stat().st_size/1e6:.1f} MB) in {time.perf_counter()-t0:.1f}s", flush=True)
    return {"p15": p15, "p8": p8, "p4": p4, "p10": p10}


@app.local_entrypoint()
def main(only: str = "all"):
    import io

    t0 = time.perf_counter()
    paths = build_delta_inputs()
    vol_files = set(list_vol_dir.remote())

    # Stage delta input files to Modal volume if not already present
    to_stage = {}
    for p in paths.values():
        if p.name not in vol_files:
            to_stage[p.name] = p.read_bytes()
    if to_stage:
        print("Staging delta input parquets to Modal volume...", flush=True)
        for line in stage_delta_files.remote(to_stage):
            print("  staged", line, flush=True)
    if only == "prep":
        return

    # Helper to download if on volume, else run & save
    def run_fast_tasks():
        out_mf = LOCAL_DIR / "delta_flank15_mhcflurry.parquet"
        out_pep = LOCAL_DIR / "delta_flank8_pepsickle_scores.parquet"
        out_p4 = LOCAL_DIR / "delta_flank4_proc_scores.parquet"
        out_tap = LOCAL_DIR / "delta_flank4_deeptap_scores.parquet"

        def do_mf():
            if out_mf.exists():
                return "MHCflurry 15-aa delta cached"
            parts = [pd.read_parquet(io.BytesIO(b)) for b in score_mhcflurry_delta_shard.map(range(8), [8] * 8)]
            df = pd.concat(parts, ignore_index=True)
            df.to_parquet(out_mf, index=False)
            save_vol_file.remote(out_mf.name, out_mf.read_bytes())
            return f"MHCflurry 15-aa delta DONE: {len(df):,} rows ({out_mf.stat().st_size/1e6:.1f} MB)"

        def do_pep():
            if out_pep.exists():
                return "Pepsickle 8-aa delta cached"
            parts = [pd.read_parquet(io.BytesIO(b)) for b in score_pepsickle_delta_shard.map(range(16), [16] * 16)]
            df = pd.concat(parts, ignore_index=True)
            df.to_parquet(out_pep, index=False)
            save_vol_file.remote(out_pep.name, out_pep.read_bytes())
            return f"Pepsickle 8-aa delta DONE: {len(df):,} rows ({out_pep.stat().st_size/1e6:.1f} MB)"

        def do_p4():
            if out_p4.exists():
                return "Proc 4-aa delta cached"
            parts = [pd.read_parquet(io.BytesIO(b)) for b in score_proc4_delta_shard.map(range(16), [16] * 16)]
            df = pd.concat(parts, ignore_index=True)
            df.to_parquet(out_p4, index=False)
            save_vol_file.remote(out_p4.name, out_p4.read_bytes())
            return f"Proc 4-aa delta DONE: {len(df):,} rows ({out_p4.stat().st_size/1e6:.1f} MB)"

        def do_tap():
            if out_tap.exists():
                return "DeepTAP 4-aa delta cached"
            parts = [pd.read_parquet(io.BytesIO(b)) for b in score_deeptap_delta_shard.map(range(16), [16] * 16)]
            df = pd.concat(parts, ignore_index=True)
            df.to_parquet(out_tap, index=False)
            save_vol_file.remote(out_tap.name, out_tap.read_bytes())
            return f"DeepTAP 4-aa delta DONE: {len(df):,} rows ({out_tap.stat().st_size/1e6:.1f} MB)"

        with ThreadPoolExecutor(max_workers=4) as ex:
            futs = [ex.submit(fn) for fn in (do_mf, do_pep, do_p4, do_tap)]
            for f in futs:
                print(" ", f.result(), flush=True)

    def run_hlapollo_delta():
        out_ap = LOCAL_DIR / "delta_flank10_hlapollo_scores.parquet"
        if out_ap.exists():
            print("HLApollo 10-aa delta already cached.", flush=True)
            return
        d10 = pd.read_parquet(paths["p10"])
        peps_q, als_q, nfs_q, cfs_q, ctx_idx_q = [], [], [], [], []
        for idx, r in enumerate(d10.itertuples(index=False)):
            p = str(r.peptide)
            nf = fmt_nf10(r.n_flank_10)
            cf = fmt_cf10(r.c_flank_10)
            mv = int(r.union_allele_mask)
            for b_i, a in enumerate(ALL_21_ALLELES):
                if mv & (1 << b_i):
                    peps_q.append(p)
                    als_q.append(to_apollo_allele(a))
                    nfs_q.append(nf)
                    cfs_q.append(cf)
                    ctx_idx_q.append(idx)

        tot = len(peps_q)
        chunk_sz = 12_000
        n_chunks = (tot + chunk_sz - 1) // chunk_sz
        tmp_dir = LOCAL_DIR / "hlapollo_delta_tmp"
        tmp_dir.mkdir(parents=True, exist_ok=True)
        payloads = []
        for ci in range(n_chunks):
            cp = tmp_dir / f"chunk_{ci:04d}.parquet"
            if cp.exists():
                continue
            lo = ci * chunk_sz
            hi = min(lo + chunk_sz, tot)
            payloads.append((ci, peps_q[lo:hi], als_q[lo:hi], nfs_q[lo:hi], cfs_q[lo:hi]))

        print(f"Launching HLApollo 10-aa delta: {len(payloads)}/{n_chunks} chunks ({tot:,} total candidate-allele queries)...", flush=True)
        done = n_chunks - len(payloads)
        for ci, pcts, logits in score_hlapollo_delta_chunk.map(payloads, order_outputs=False):
            lo = ci * chunk_sz
            hi = min(lo + chunk_sz, tot)
            pd.DataFrame({
                "ctx_idx": np.array(ctx_idx_q[lo:hi], dtype=np.int32),
                "allele": als_q[lo:hi],
                "hlapollo_global_pct": np.array(pcts, dtype=np.float32),
                "hlapollo_logit": np.array(logits, dtype=np.float32),
            }).to_parquet(tmp_dir / f"chunk_{ci:04d}.parquet", index=False)
            done += 1
            if done % 25 == 0 or done == n_chunks:
                print(f"  HLApollo 10-aa delta checkpointed {done}/{n_chunks} ({(time.perf_counter()-t0)/60:.1f}m)", flush=True)

        # Merge ALL per-allele HLApollo delta rows cleanly (preserves per-allele scores!)
        parts = [pd.read_parquet(tmp_dir / f"chunk_{ci:04d}.parquet") for ci in range(n_chunks)]
        all_ap = pd.concat(parts, ignore_index=True)
        all_ap["peptide"] = d10["peptide"].iloc[all_ap["ctx_idx"].to_numpy()].to_numpy()
        all_ap["n_flank_10"] = d10["n_flank_10"].iloc[all_ap["ctx_idx"].to_numpy()].to_numpy()
        all_ap["c_flank_10"] = d10["c_flank_10"].iloc[all_ap["ctx_idx"].to_numpy()].to_numpy()
        all_ap["allele"] = "HLA-" + all_ap["allele"].astype(str)
        all_ap = all_ap[["peptide", "n_flank_10", "c_flank_10", "allele", "hlapollo_global_pct", "hlapollo_logit"]]
        all_ap.to_parquet(out_ap, index=False)
        save_vol_file.remote(out_ap.name, out_ap.read_bytes())
        print(f"HLApollo 10-aa delta DONE (per-allele preserved!): {len(all_ap):,} rows ({out_ap.stat().st_size/1e6:.1f} MB)", flush=True)

    if only in ("all", "fast"):
        run_fast_tasks()
    if only in ("all", "hlapollo"):
        run_hlapollo_delta()
    print(f"Multi-context flank archive stage '{only}' complete in {(time.perf_counter()-t0)/60:.2f} min!", flush=True)
