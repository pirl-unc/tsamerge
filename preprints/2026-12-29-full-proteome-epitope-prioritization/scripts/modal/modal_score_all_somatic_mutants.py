"""Score ALL 86,358 unfiltered unified COLO829 + HCC1395 somatic mutant candidate peptides
(all 8 somatic antigen classes, lengths 8-15 aa, exact mutant protein flanking contexts)
across EVERY predictor in the full-proteome benchmark suite on Modal, preserving BOTH
best-allele AND full per-allele scores!

Predictors scored across 100% of supported lengths (zero Tier-B pre-filtering):
  1. MHCPrime (8-14 aa, all 5 alleles per cell line) -> L4 GPU
  2. BigMHC_EL + BigMHC_IM (8-15 aa, all 5 alleles per cell line, + 10k-ref %Rank) -> L4 GPU
  3. CapHLA_EL + CapHLA_BA (8-15 aa, all 5 alleles per cell line, + 10k-ref %Rank) -> L4 GPU
  4. HLApollo (8-12 aa, 10-aa *-padded flanks, ALL 5 alleles exhaustively, global + per-allele %Rank) -> 1-CPU parallel containers
  5. DeepTAP (k=0, k=3, k=4, max k=0..4 across all 8-15 aa) -> 8-CPU parallel workers
  6. Pepsickle human_only=True 4 modes (cterm, nterm_cterm, internal_survival, cterm_max_internal) -> 4-CPU parallel workers
  7. NetCleave_I (all contexts with >= 3-aa C-flank) -> 4-CPU parallel workers

Merges seamlessly with existing Tier-A / Tier-B scores (MHCflurry Flanked/No-Flank/BA/Proc/WT,
NetMHCpan 4.2 EL/BA, MixMHCpred 2.0.2, ERAMER k=0,2,3,4, HumanTAPSMM, MEROPS Cathepsin L,
peptidase motifs, RNA/long-read expression, OncoRef) plus WT-gene orfdata SimpleTE v3 and RiboNN TE!

Permanently saves to:
  /Users/iskander/data/epitope_bench_cache/somatic_mutants_v1/
    - COLO829_somatic_all_scores.parquet (29,610 rows)
    - HCC1395_somatic_all_scores.parquet (56,748 rows)
    - COLO829_somatic_per_allele.parquet (148,050 rows)
    - HCC1395_somatic_per_allele.parquet (283,740 rows)
    - COLO829_unfiltered_proteins.parquet (4,562 proteins)
    - HCC1395_unfiltered_proteins.parquet (1,454 proteins)
"""
from __future__ import annotations

import io
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from importlib import import_module
from pathlib import Path

os.environ["MODAL_IMAGE_BUILDER_VERSION"] = "2025.06"
import modal
import numpy as np
import pandas as pd

app = modal.App("somatic-mutants-full-86k-score-v1")
vol = modal.Volume.from_name("proteome-abundance-bench", create_if_missing=False)

# 100% cache-hit images matching modal_colo_hcc_full_proteome.py & modal_multicontext_flank_archive.py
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
SOMATIC_DIR = CACHE / "somatic_mutants_v1"
SCRATCH = Path("/Users/iskander/.gemini/antigravity-cli/brain/1ffbd476-1cb1-41af-8df4-fd509f6c08be/scratch")
VOL_DIR = Path("/data/somatic_mutants_v1")

CELLS = ("COLO829", "HCC1395")
CELL_ALLELES = {
    "COLO829": ["HLA-A*01:01", "HLA-B*08:01", "HLA-B*40:02", "HLA-C*03:04", "HLA-C*07:06"],
    "HCC1395": ["HLA-A*29:02", "HLA-B*08:01", "HLA-B*45:01", "HLA-C*06:02", "HLA-C*07:01"],
}
STD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def to_apollo_allele(a: str) -> str:
    return a[4:] if a.startswith("HLA-") else a


def fmt_nf10(s: object) -> str:
    t = "".join(ch for ch in str(s or "").strip().upper() if ch in STD_AA)[-10:]
    return ("*" * (10 - len(t))) + t


def fmt_cf10(s: object) -> str:
    t = "".join(ch for ch in str(s or "").strip().upper() if ch in STD_AA)[:10]
    return t + ("*" * (10 - len(t)))


def calibrate_pct_from_sorted(scores: np.ndarray, ref_sorted: np.ndarray) -> np.ndarray:
    """Empirical %Rank in (0, 100] from sorted 10k reference scores (higher score -> lower %Rank)."""
    n = len(ref_sorted)
    x = np.asarray(scores, dtype=float)
    pos = np.searchsorted(ref_sorted, x, side="left")
    pct = 100.0 * (n - pos + 0.5) / (n + 1.0)
    return np.where(np.isfinite(x), pct, np.nan).astype(np.float32)


def fit_smooth_logit_survival(ref_logits: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, float, float]:
    s = np.sort(np.asarray(ref_logits, dtype=float))
    s = s[np.isfinite(s)]
    n = len(s)
    uniq, counts = np.unique(s, return_counts=True)
    surv = (n - np.cumsum(counts) + 0.5 * counts) / n
    y = np.log(np.clip(surv, 1e-7, 1.0 - 1e-7) / (1.0 - np.clip(surv, 1e-7, 1.0 - 1e-7)))
    mask = (surv >= 0.005) & (surv <= 0.10)
    if mask.sum() >= 8:
        slope_hi, _ = np.polyfit(uniq[mask], y[mask], 1)
        slope_hi = min(float(slope_hi), -0.05)
    else:
        slope_hi = -0.25
    idx_anc = int(np.argmin(np.abs(surv - 0.01)))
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
    return np.where(np.isfinite(x), surv * 100.0, np.nan).astype(np.float32)


# ------------------------------------------------------------------
# 1. MHCPrime (8-14 aa, ALL alleles, per-allele output)
# ------------------------------------------------------------------
@app.function(image=mhctools_image, gpu="L4", cpu=4.0, memory=16384, timeout=1800, volumes={"/data": vol})
def score_mhcprime_somatic(cell: str, peps_all: list[str]) -> bytes:
    import torch
    import mhctools
    from mhctools.artifacts import artifact_status, fetch, inference_source
    from mhctools.model_bundles import BUNDLES, SOURCES

    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    data_dir.mkdir(parents=True, exist_ok=True)
    fetch("mhcprime", data_dir=data_dir, runtime=True)
    status = artifact_status("mhcprime", data_dir=data_dir)
    source = inference_source("mhcprime", data_dir=data_dir)

    peps = [p for p in peps_all if 8 <= len(p) <= 14]
    with tempfile.TemporaryDirectory(prefix="mhcprime-som-") as tmp:
        work = Path(tmp)
        for filename in SOURCES["mhcprime"].assets:
            src, tgt = source / filename, work / filename
            tgt.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, tgt)
        for filename in BUNDLES["mhcprime"].assets:
            if Path(filename).parent == Path("data"):
                src, tgt = Path(status.path) / filename, work / "src/mhcprime" / filename
                tgt.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(src, tgt)

        sys.path.insert(0, str((work / "src").resolve()))
        upstream = import_module("mhcprime")
        device = "cuda" if torch.cuda.is_available() else "cpu"
        model, tokenizer, _ = upstream.load_mhcprime_model(
            Path(status.path) / "checkpoints/mhcprime_base/model_final.pt",
            device=device,
        )
        model.ffnn_head.register_forward_hook(
            lambda module, inputs, output: output.unsqueeze(-1) if output.ndim == 1 else output
        )
        supported = set(upstream.load_default_mhc_pseudosequences().keys())
        allele_pairs = []
        for a in CELL_ALLELES[cell]:
            canon, native = mhctools.MHCPrime.allele(a)
            if native in supported:
                allele_pairs.append((canon, native))
        native_to_canon = {nat: can for can, nat in allele_pairs}

        df_in = pd.DataFrame([(p, nat) for p in peps for _, nat in allele_pairs], columns=["seq", "allele"])
        scored = upstream.predict_dataframe(
            model=model, df=df_in, tokenizer=tokenizer, device=device,
            mode="fast", batch_size=2048, num_workers=0, score_col="mhcprime", prediction_threshold=None,
        )
        out = pd.DataFrame({
            "peptide": scored["seq"].astype(str),
            "allele": scored["allele"].map(native_to_canon).fillna(scored["allele"]).astype(str),
            "mhcprime_score": scored["mhcprime"].astype(np.float32),
            "mhcprime_pct": (100.0 - scored["mhcprime_rank"].astype(float)).astype(np.float32),
        })
    buf = io.BytesIO()
    out.to_parquet(buf, index=False)
    print(f"[MHCPrime somatic {cell}] {len(out):,} rows ({len(peps):,} peps) on {device} in {time.perf_counter()-t0:.1f}s", flush=True)
    return buf.getvalue()


# ------------------------------------------------------------------
# 2. BigMHC_EL + BigMHC_IM (8-15 aa, ALL alleles, vectorized GPU!)
# ------------------------------------------------------------------
@app.function(image=mhctools_image, gpu="L4", cpu=4.0, memory=16384, timeout=1800, volumes={"/data": vol})
def score_bigmhc_somatic_shard(cell: str, shard_idx: int, peps: list[str]) -> bytes:
    import torch
    import mhctools
    from mhctools.artifacts import fetch

    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("bigmhc", data_dir=data_dir, accept_license=True)
    device = "cuda" if torch.cuda.is_available() else "cpu"

    used = []
    for a in CELL_ALLELES[cell]:
        try:
            mhctools.BigMHC_EL(alleles=[a], device=device)
            used.append(a)
        except Exception:
            pass

    lut = np.zeros((128, 20), dtype=np.int8)
    for idx_a, ch in enumerate("ACDEFGHIKLMNPQRSTVWY"):
        lut[ord(ch), idx_a] = 1

    by_len: dict[int, list[int]] = defaultdict(list)
    for i, p in enumerate(peps):
        by_len[len(p)].append(i)

    m = len(peps)
    n_al = len(used)
    results_mats: dict[str, np.ndarray] = {}

    for tag, cls in [("bigmhc_el", mhctools.BigMHC_EL), ("bigmhc_im", mhctools.BigMHC_IM)]:
        pred = cls(alleles=used, device=device, max_batch_size=8192)
        pred._ensure_loaded()
        models = [mod.to(device).eval() for mod in pred._models]
        mhc_gpu = {a: pred._mhcenc[a].to(device) for a in used}
        mat = np.full((m, n_al), np.nan, dtype=np.float32)
        bs = 8192
        with torch.no_grad():
            for L, idxs in by_len.items():
                idx_arr = np.asarray(idxs, dtype=np.int64)
                for lo in range(0, len(idx_arr), bs):
                    b_idx = idx_arr[lo : lo + bs]
                    b_n = len(b_idx)
                    raw_bytes = "".join(peps[i] for i in b_idx).encode("ascii")
                    arr = np.frombuffer(raw_bytes, dtype=np.uint8).reshape(b_n, L)
                    pep_t = torch.from_numpy(lut[arr].reshape(b_n, 20 * L)).to(device, non_blocking=True)
                    for j, a in enumerate(used):
                        mhc_t = mhc_gpu[a].unsqueeze(0).expand(b_n, -1).contiguous()
                        out_stack = [torch.sigmoid(mod(mhc=mhc_t, pep=pep_t)[0]) for mod in models]
                        mat[b_idx, j] = torch.mean(torch.stack(out_stack), dim=0).reshape(-1).cpu().numpy()
        results_mats[tag] = mat

    out = pd.DataFrame({
        "peptide": np.repeat(np.asarray(peps, dtype=object), n_al),
        "allele": np.tile(np.asarray(used, dtype=object), m),
        "bigmhc_el": results_mats["bigmhc_el"].reshape(-1),
        "bigmhc_im": results_mats["bigmhc_im"].reshape(-1),
    })
    buf = io.BytesIO()
    out.to_parquet(buf, index=False)
    print(f"[BigMHC EL+IM somatic {cell} shard {shard_idx}] {len(out):,} pairs on {device} in {time.perf_counter()-t0:.1f}s", flush=True)
    return buf.getvalue()


# ------------------------------------------------------------------
# 3. CapHLA_EL + CapHLA_BA (8-15 aa, ALL supported alleles, L4 GPU)
# ------------------------------------------------------------------
@app.function(image=mhctools_image, gpu="L4", cpu=4.0, memory=16384, timeout=1800, volumes={"/data": vol})
def score_caphla_somatic_shard(cell: str, shard_idx: int, peps: list[str]) -> bytes:
    import torch
    import mhctools
    from mhctools.artifacts import fetch

    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("caphla", data_dir=data_dir)
    device = "cuda" if torch.cuda.is_available() else "cpu"

    used = []
    for a in CELL_ALLELES[cell]:
        try:
            mhctools.CapHLA(alleles=[a], device=device)
            used.append(a)
        except Exception:
            pass

    pred = mhctools.CapHLA(alleles=used, mode="both", device=device, batch_size=2048)
    out_pep: list[str] = []
    out_al: list[str] = []
    out_el: list[float] = []
    out_ba: list[float] = []
    for p, res in zip(peps, pred.predict(peps)):
        per_a_el: dict[str, float] = {}
        per_a_ba: dict[str, float] = {}
        for x in res.filter():
            if not x.allele:
                continue
            if x.kind == "pMHC_presentation" and x.score is not None:
                per_a_el[x.allele] = float(x.score)
            elif x.kind == "pMHC_affinity" and x.value is not None:
                per_a_ba[x.allele] = float(x.value)
        for a in used:
            out_pep.append(p)
            out_al.append(a)
            out_el.append(per_a_el.get(a, math.nan))
            out_ba.append(per_a_ba.get(a, math.nan))

    out = pd.DataFrame({
        "peptide": out_pep,
        "allele": out_al,
        "caphla_el": np.asarray(out_el, dtype=np.float32),
        "caphla_ba_nm": np.asarray(out_ba, dtype=np.float32),
    })
    buf = io.BytesIO()
    out.to_parquet(buf, index=False)
    print(f"[CapHLA somatic {cell} shard {shard_idx}] {len(out):,} pairs on {device} in {time.perf_counter()-t0:.1f}s", flush=True)
    return buf.getvalue()


# ------------------------------------------------------------------
# 4. HLApollo (8-12 aa, 10-aa flanks, ALL 5 alleles exhaustively!)
# ------------------------------------------------------------------
@app.function(image=hlapollo_image, cpu=1.0, memory=3072, timeout=1800, max_containers=150)
def score_hlapollo_somatic_chunk(payload: tuple[int, list[str], list[str], list[str], list[str]]) -> tuple[int, list[float], list[float]]:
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
        pd.DataFrame({"allele": als, "peptide": peps, "n_flank": nfs, "c_flank": cfs}).to_csv(in_csv, index=False)
        res_proc = subprocess.run(
            ["/opt/HLApollo/HLA-Apollo", in_csv, out_csv],
            cwd="/opt/HLApollo",
            env=env,
            capture_output=True,
            text=True,
        )
        if res_proc.returncode != 0:
            raise RuntimeError(f"HLApollo somatic chunk {chunk_idx} failed: {res_proc.stderr[-400:]}")
        res = pd.read_csv(out_csv)
        pcts = res["mhc_pred_0_rank"].astype(float).tolist()
        logits = res["mhc_pred_0"].astype(float).tolist()
    print(f"[HLApollo somatic chunk {chunk_idx:03d}] {len(peps):,} pairs in {time.perf_counter()-t0:.1f}s", flush=True)
    return chunk_idx, pcts, logits


# ------------------------------------------------------------------
# 5. DeepTAP (k = 0, 3, 4, max 0..4 across ALL 86,358 rows)
# ------------------------------------------------------------------
@app.function(image=mhctools_image, cpu=8.0, memory=12288, timeout=1800, volumes={"/data": vol})
def score_deeptap_somatic_shard(shard_idx: int, samples: list[str], peps: list[str], nfs: list[str]) -> bytes:
    import torch
    import mhctools
    from mhctools.artifacts import fetch

    torch.set_num_threads(8)
    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("deeptap", data_dir=data_dir)

    pred = mhctools.DeepTAP()
    m = len(peps)
    nfs_clean = ["".join(ch for ch in str(x or "").strip().upper() if ch in STD_AA)[-4:] for x in nfs]

    all_strs: set[str] = set()
    for p, nf in zip(peps, nfs_clean):
        if len(p) <= 17:
            all_strs.add(p)
        for k in range(1, min(4, len(nf)) + 1):
            cand = nf[-k:] + p
            if len(cand) <= 17:
                all_strs.add(cand)
    str_list = sorted(all_strs)
    score_map: dict[str, float] = {}
    bs = 40_000
    for lo in range(0, len(str_list), bs):
        chunk = str_list[lo : lo + bs]
        for s_in, res in zip(chunk, pred.predict(chunk)):
            xs = list(res.filter())
            if xs and xs[0].score is not None:
                score_map[s_in] = float(xs[0].score)

    tap_k0 = np.full(m, np.nan, dtype=np.float32)
    tap_k3 = np.full(m, np.nan, dtype=np.float32)
    tap_k4 = np.full(m, np.nan, dtype=np.float32)
    tap_max = np.full(m, np.nan, dtype=np.float32)
    for i, (p, nf) in enumerate(zip(peps, nfs_clean)):
        s0 = score_map.get(p, math.nan)
        tap_k0[i] = s0
        if len(nf) >= 3 and len(p) + 3 <= 17:
            tap_k3[i] = score_map.get(nf[-3:] + p, math.nan)
        if len(nf) >= 4 and len(p) + 4 <= 17:
            tap_k4[i] = score_map.get(nf[-4:] + p, math.nan)
        best = s0 if math.isfinite(s0) else -1e9
        for k in range(1, min(4, len(nf)) + 1):
            if len(p) + k <= 17:
                v = score_map.get(nf[-k:] + p, math.nan)
                if math.isfinite(v) and v > best:
                    best = v
        if best > -1e8:
            tap_max[i] = best

    out = pd.DataFrame({
        "sample": samples,
        "peptide": peps,
        "tap_k0": tap_k0,
        "tap_k3": tap_k3,
        "tap_k4": tap_k4,
        "tap_max_k0_4": tap_max,
    })
    buf = io.BytesIO()
    out.to_parquet(buf, index=False)
    print(f"[DeepTAP somatic shard {shard_idx}] {m:,} rows ({len(str_list):,} precursors) in {time.perf_counter()-t0:.1f}s", flush=True)
    return buf.getvalue()


# ------------------------------------------------------------------
# 6. Pepsickle human_only=True 4 modes across ALL 86,358 rows
# ------------------------------------------------------------------
@app.function(image=proc_image, cpu=4.0, memory=12288, timeout=1800)
def score_pepsickle_somatic_shard(shard_idx: int, samples: list[str], peps: list[str], nfs: list[str], cfs: list[str]) -> bytes:
    import torch
    import mhctools
    from mhctools.processing_predictor import SCORING_MODES

    torch.set_num_threads(4)
    t0 = time.perf_counter()
    pred = mhctools.Pepsickle(model_type="epitope", human_only=True)
    fn_ct = SCORING_MODES["cterm"]
    fn_nc = SCORING_MODES["nterm_cterm"]
    fn_is = SCORING_MODES["internal_survival"]
    fn_mi = SCORING_MODES["cterm_max_internal"]

    m = len(peps)
    v_ct = np.full(m, np.nan, dtype=np.float32)
    v_nc = np.full(m, np.nan, dtype=np.float32)
    v_is = np.full(m, np.nan, dtype=np.float32)
    v_mi = np.full(m, np.nan, dtype=np.float32)

    for i, (p, nf_raw, cf_raw) in enumerate(zip(peps, nfs, cfs)):
        pep = str(p).strip().upper()
        nf = "".join(ch for ch in str(nf_raw or "").strip().upper() if ch in STD_AA)[-8:]
        cf = "".join(ch for ch in str(cf_raw or "").strip().upper() if ch in STD_AA)[:8]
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

    out = pd.DataFrame({
        "sample": samples,
        "peptide": peps,
        "pep_human_cterm": v_ct,
        "pep_human_nterm_cterm": v_nc,
        "pep_human_internal_survival": v_is,
        "pep_human_cterm_max_internal": v_mi,
    })
    buf = io.BytesIO()
    out.to_parquet(buf, index=False)
    print(f"[Pepsickle somatic shard {shard_idx}] {m:,} rows in {time.perf_counter()-t0:.1f}s", flush=True)
    return buf.getvalue()


# ------------------------------------------------------------------
# 7. NetCleave_I across ALL 86,358 rows (>= 3 aa C-flank)
# ------------------------------------------------------------------
@app.function(image=proc_image, cpu=4.0, memory=12288, timeout=1800, volumes={"/data": vol})
def score_netcleave_somatic_shard(shard_idx: int, samples: list[str], peps: list[str], nfs: list[str], cfs: list[str]) -> bytes:
    import logging
    import mhctools
    from mhctools.artifacts import fetch

    logging.getLogger("mhctools").setLevel(logging.ERROR)
    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("netcleave", data_dir=data_dir, accept_license=True)

    m = len(peps)
    nfs_c = ["".join(ch for ch in str(x or "").strip().upper() if ch in STD_AA)[-4:] for x in nfs]
    cfs_c = ["".join(ch for ch in str(x or "").strip().upper() if ch in STD_AA)[:4] for x in cfs]
    nc_v = np.full(m, np.nan, dtype=np.float32)

    valid_idx = [i for i, (p, cf) in enumerate(zip(peps, cfs_c)) if STD_AA.issuperset(p) and len(cf) >= 3]
    if valid_idx:
        pred = mhctools.NetCleave_I()
        bs = 20_000
        for lo in range(0, len(valid_idx), bs):
            idxs = valid_idx[lo : lo + bs]
            for i_orig, res in zip(
                idxs,
                pred.predict([peps[i] for i in idxs], n_flanks=[nfs_c[i] for i in idxs], c_flanks=[cfs_c[i] for i in idxs]),
            ):
                xs = list(res.filter())
                if xs and xs[0].score is not None:
                    nc_v[i_orig] = float(xs[0].score)

    out = pd.DataFrame({"sample": samples, "peptide": peps, "netcleave_i": nc_v})
    buf = io.BytesIO()
    out.to_parquet(buf, index=False)
    print(f"[NetCleave_I somatic shard {shard_idx}] {m:,} rows ({len(valid_idx):,} valid) in {time.perf_counter()-t0:.1f}s", flush=True)
    return buf.getvalue()


@app.local_entrypoint()
def main():
    t0 = time.perf_counter()
    dfs: dict[str, pd.DataFrame] = {}
    for cell in CELLS:
        dfs[cell] = pd.read_parquet(SOMATIC_DIR / f"{cell}_somatic_all_scores.parquet")
        print(f"Loaded {cell}: {len(dfs[cell]):,} unfiltered somatic candidate peptides.", flush=True)

    combined = pd.concat(
        [dfs[c][["sample", "peptide", "n_flank", "c_flank"]] for c in CELLS],
        ignore_index=True,
    )
    all_samples = combined["sample"].astype(str).tolist()
    all_peps = combined["peptide"].astype(str).tolist()
    all_nfs = combined["n_flank"].fillna("").astype(str).tolist()
    all_cfs = combined["c_flank"].fillna("").astype(str).tolist()
    n_tot = len(combined)

    # Prepare HLApollo exhaustive 8-12mer x all 5 alleles chunks (3,000 rows/chunk)
    ap_meta_rows = []
    for cell in CELLS:
        sub = dfs[cell]
        sub812 = sub[sub["peptide"].str.len().between(8, 12)]
        p_arr = sub812["peptide"].astype(str).tolist()
        nf_arr = [fmt_nf10(x) for x in sub812["n_flank"]]
        cf_arr = [fmt_cf10(x) for x in sub812["c_flank"]]
        for a in CELL_ALLELES[cell]:
            ap_a = to_apollo_allele(a)
            for p, nf, cf in zip(p_arr, nf_arr, cf_arr):
                ap_meta_rows.append((cell, p, a, ap_a, nf, cf))
    ap_df = pd.DataFrame(ap_meta_rows, columns=["sample", "peptide", "allele", "ap_allele", "nf10", "cf10"])
    ap_chunk_sz = 2000
    ap_chunks = []
    for ci, lo in enumerate(range(0, len(ap_df), ap_chunk_sz)):
        sl = ap_df.iloc[lo : lo + ap_chunk_sz]
        ap_chunks.append((ci, sl["peptide"].tolist(), sl["ap_allele"].tolist(), sl["nf10"].tolist(), sl["cf10"].tolist()))
    print(f"Prepared {len(ap_df):,} exhaustive HLApollo (peptide, allele) pairs in {len(ap_chunks)} chunks.", flush=True)

    parts_dir = SOMATIC_DIR / "_parts"
    parts_dir.mkdir(parents=True, exist_ok=True)

    # Launch ALL 7 predictor families in parallel with per-predictor local checkpointing!
    def run_mhcprime_all():
        res = {}
        futs = []
        for c in CELLS:
            cp = parts_dir / f"mhcprime_{c}.parquet"
            if cp.exists():
                res[c] = pd.read_parquet(cp)
            else:
                futs.append((c, cp, score_mhcprime_somatic.spawn(c, dfs[c]["peptide"].astype(str).tolist())))
        for c, cp, f in futs:
            df_out = pd.read_parquet(io.BytesIO(f.get()))
            df_out.to_parquet(cp, index=False)
            res[c] = df_out
        return res

    def run_bigmhc_all():
        res = {}
        futs = []
        for c in CELLS:
            cp = parts_dir / f"bigmhc_{c}.parquet"
            if cp.exists():
                res[c] = pd.read_parquet(cp)
            else:
                peps = dfs[c]["peptide"].astype(str).tolist()
                n_sh = 2 if c == "HCC1395" else 1
                for s in range(n_sh):
                    sl = peps[(len(peps) * s) // n_sh : (len(peps) * (s + 1)) // n_sh]
                    futs.append((c, cp, score_bigmhc_somatic_shard.spawn(c, s, sl)))
        parts: dict[str, list[pd.DataFrame]] = defaultdict(list)
        cps: dict[str, Path] = {}
        for c, cp, f in futs:
            parts[c].append(pd.read_parquet(io.BytesIO(f.get())))
            cps[c] = cp
        for c, plist in parts.items():
            df_out = pd.concat(plist, ignore_index=True)
            df_out.to_parquet(cps[c], index=False)
            res[c] = df_out
        return res

    def run_caphla_all():
        res = {}
        futs = []
        for c in CELLS:
            cp = parts_dir / f"caphla_{c}.parquet"
            if cp.exists():
                res[c] = pd.read_parquet(cp)
            else:
                peps = dfs[c]["peptide"].astype(str).tolist()
                mid = len(peps) // 2
                futs.append((c, cp, score_caphla_somatic_shard.spawn(c, 0, peps[:mid])))
                futs.append((c, cp, score_caphla_somatic_shard.spawn(c, 1, peps[mid:])))
        parts: dict[str, list[pd.DataFrame]] = defaultdict(list)
        cps: dict[str, Path] = {}
        for c, cp, f in futs:
            parts[c].append(pd.read_parquet(io.BytesIO(f.get())))
            cps[c] = cp
        for c, plist in parts.items():
            df_out = pd.concat(plist, ignore_index=True)
            df_out.to_parquet(cps[c], index=False)
            res[c] = df_out
        return res

    def run_hlapollo_all():
        cp = parts_dir / "hlapollo_all.parquet"
        if cp.exists():
            return pd.read_parquet(cp)
        pct_arr = np.full(len(ap_df), np.nan, dtype=np.float32)
        log_arr = np.full(len(ap_df), np.nan, dtype=np.float32)
        for ci, pcts, logits in score_hlapollo_somatic_chunk.map(ap_chunks):
            lo = ci * ap_chunk_sz
            hi = lo + len(pcts)
            pct_arr[lo:hi] = pcts
            log_arr[lo:hi] = logits
        out = ap_df[["sample", "peptide", "allele"]].copy()
        out["hlapollo_global_pct"] = pct_arr
        out["hlapollo_logit"] = log_arr
        out.to_parquet(cp, index=False)
        return out

    def run_deeptap_all():
        cp = parts_dir / "deeptap_all.parquet"
        if cp.exists():
            return pd.read_parquet(cp)
        n_sh = 4
        args = [
            (s, all_samples[(n_tot * s) // n_sh : (n_tot * (s + 1)) // n_sh],
             all_peps[(n_tot * s) // n_sh : (n_tot * (s + 1)) // n_sh],
             all_nfs[(n_tot * s) // n_sh : (n_tot * (s + 1)) // n_sh])
            for s in range(n_sh)
        ]
        parts = [pd.read_parquet(io.BytesIO(b)) for b in score_deeptap_somatic_shard.starmap(args)]
        out = pd.concat(parts, ignore_index=True)
        out.to_parquet(cp, index=False)
        return out

    def run_pepsickle_all():
        cp = parts_dir / "pepsickle_all.parquet"
        if cp.exists():
            return pd.read_parquet(cp)
        n_sh = 12
        args = [
            (s, all_samples[(n_tot * s) // n_sh : (n_tot * (s + 1)) // n_sh],
             all_peps[(n_tot * s) // n_sh : (n_tot * (s + 1)) // n_sh],
             all_nfs[(n_tot * s) // n_sh : (n_tot * (s + 1)) // n_sh],
             all_cfs[(n_tot * s) // n_sh : (n_tot * (s + 1)) // n_sh])
            for s in range(n_sh)
        ]
        parts = [pd.read_parquet(io.BytesIO(b)) for b in score_pepsickle_somatic_shard.starmap(args)]
        out = pd.concat(parts, ignore_index=True)
        out.to_parquet(cp, index=False)
        return out

    def run_netcleave_all():
        cp = parts_dir / "netcleave_all.parquet"
        if cp.exists():
            return pd.read_parquet(cp)
        n_sh = 4
        args = [
            (s, all_samples[(n_tot * s) // n_sh : (n_tot * (s + 1)) // n_sh],
             all_peps[(n_tot * s) // n_sh : (n_tot * (s + 1)) // n_sh],
             all_nfs[(n_tot * s) // n_sh : (n_tot * (s + 1)) // n_sh],
             all_cfs[(n_tot * s) // n_sh : (n_tot * (s + 1)) // n_sh])
            for s in range(n_sh)
        ]
        parts = [pd.read_parquet(io.BytesIO(b)) for b in score_netcleave_somatic_shard.starmap(args)]
        out = pd.concat(parts, ignore_index=True)
        out.to_parquet(cp, index=False)
        return out

    print("Launching all 7 somatic predictor pipelines on Modal in parallel...", flush=True)
    with ThreadPoolExecutor(max_workers=7) as ex:
        f_mp = ex.submit(run_mhcprime_all)
        f_bm = ex.submit(run_bigmhc_all)
        f_ch = ex.submit(run_caphla_all)
        f_ap = ex.submit(run_hlapollo_all)
        f_dt = ex.submit(run_deeptap_all)
        f_ps = ex.submit(run_pepsickle_all)
        f_nc = ex.submit(run_netcleave_all)

        mp_res = f_mp.result()
        bm_res = f_bm.result()
        ch_res = f_ch.result()
        ap_res = f_ap.result()
        dt_res = f_dt.result()
        ps_res = f_ps.result()
        nc_res = f_nc.result()

    print(f"All 7 Modal predictor pipelines finished in {time.perf_counter()-t0:.1f}s! Merging & calibrating...", flush=True)

    # Load reference calibration tables
    ref_bm = pd.read_parquet(CACHE / "colo_hcc_full_proteome_v1/ref_10k_bigmhc_sorted.parquet")
    ref_ch = pd.read_parquet(CACHE / "colo_hcc_full_proteome_v1/ref_10k_caphla_sorted.parquet")
    ref_ap = pd.read_parquet(SCRATCH / "hlapollo_scores/hlapollo_ref2000_24alleles.parquet")
    ap_cal_models = {}
    for a_ap, grp in ref_ap.groupby("allele"):
        canon = a_ap if str(a_ap).startswith("HLA-") else f"HLA-{a_ap}"
        ap_cal_models[canon] = fit_smooth_logit_survival(grp["mhc_pred_0"].to_numpy(float))

    # Load WT-gene TE tables (orfdata SimpleTE v3 human + joint + RiboNN) mapped via Ensembl 115 gene_id -> gene_symbol
    ste_df = pd.read_parquet(CACHE / "orfdata_simple_te_v3.parquet")
    ens_g = pd.read_parquet(
        CACHE / "ensembl115_archive/ensembl115_proteins.parquet",
        columns=["gene_id", "gene_symbol"],
    ).drop_duplicates("gene_id")
    ste_df = ste_df.merge(ens_g, on="gene_id", how="left")
    ste_df = ste_df[ste_df["gene_symbol"].notna() & (ste_df["gene_symbol"].astype(str) != "")]

    def _gene_te_map(col: str) -> dict[str, float]:
        canon = ste_df[ste_df["is_canon"] == 1].groupby("gene_symbol")[col].mean().dropna()
        all_g = ste_df.groupby("gene_symbol")[col].mean().dropna()
        return canon.combine_first(all_g).to_dict()

    simple_te_human_map = _gene_te_map("simple_te_human")
    simple_te_joint_map = _gene_te_map("simple_te_joint")
    tx_ribonn_map = _gene_te_map("tx_ribonn_mean_te")

    rib_df = pd.read_parquet(CACHE / "colo_hcc_full_proteome_v1/noncta_gene_lookup.parquet")
    ribonn_te_map = dict(zip(rib_df["gene_symbol"].astype(str), rib_df["ribonn_mean_te"].astype(float)))
    for k, v in tx_ribonn_map.items():
        if k not in ribonn_te_map or not math.isfinite(ribonn_te_map[k]):
            ribonn_te_map[k] = float(v)

    for cell in CELLS:
        df = dfs[cell].copy()
        # Drop empty placeholder columns from legacy merge
        for old_c in ("pepsickle_immuno", "pepsickle_cterm", "pepsickle_invitro_I"):
            if old_c in df.columns:
                df = df.drop(columns=[old_c])

        # --- Calibrate per-allele BigMHC_EL, CapHLA_EL, HLApollo ---
        bm = bm_res[cell].copy()
        bm_pct = np.full(len(bm), np.nan, dtype=np.float32)
        for a, idxs in bm.groupby("allele").groups.items():
            ref_col = ref_bm[a].to_numpy(float) if a in ref_bm.columns else np.sort(ref_bm.to_numpy(float).reshape(-1))
            bm_pct[idxs] = calibrate_pct_from_sorted(bm.loc[idxs, "bigmhc_el"].to_numpy(float), ref_col)
        bm["bigmhc_el_pct"] = bm_pct

        ch = ch_res[cell].copy()
        ch_pct = np.full(len(ch), np.nan, dtype=np.float32)
        for a, idxs in ch.groupby("allele").groups.items():
            ref_col = ref_ch[a].to_numpy(float) if a in ref_ch.columns else np.sort(ref_ch.to_numpy(float).reshape(-1))
            ch_pct[idxs] = calibrate_pct_from_sorted(ch.loc[idxs, "caphla_el"].to_numpy(float), ref_col)
        ch["caphla_el_pct"] = ch_pct

        ap = ap_res[ap_res["sample"] == cell].drop(columns=["sample"]).reset_index(drop=True)
        ap_pa_pct = np.full(len(ap), np.nan, dtype=np.float32)
        for a, idxs in ap.groupby("allele").groups.items():
            if a in ap_cal_models:
                ap_pa_pct[idxs] = eval_smooth_logit_pct(ap.loc[idxs, "hlapollo_logit"].to_numpy(float), ap_cal_models[a])
        ap["hlapollo_per_allele_pct"] = ap_pa_pct

        mp = mp_res[cell].copy()

        # --- Build unified per-allele Parquet (MHCflurry + NetMHCpan 4.2 + MixMHCpred + MHCPrime + BigMHC + CapHLA + HLApollo) ---
        pa_base = pd.read_csv(SCRATCH / "bench_data" / f"{cell}_per_allele_scores.tsv.gz", sep="\t", low_memory=False)
        pa = (
            pa_base
            .merge(mp, on=["peptide", "allele"], how="left")
            .merge(bm, on=["peptide", "allele"], how="left")
            .merge(ch, on=["peptide", "allele"], how="left")
            .merge(ap, on=["peptide", "allele"], how="left")
        )
        pa_out = SOMATIC_DIR / f"{cell}_somatic_per_allele.parquet"
        pa.to_parquet(pa_out, index=False)
        print(f"  Wrote {pa_out.name}: {len(pa):,} rows x {len(pa.columns)} cols ({pa_out.stat().st_size/1e6:.2f} MB)", flush=True)

        # --- Collapse best-allele onto main somatic table (100% overwriting partial Tier-B cols) ---
        mp_best = mp.sort_values(["peptide", "mhcprime_pct"], ascending=[True, True]).drop_duplicates("peptide", keep="first")
        mp_best = mp_best.rename(columns={"allele": "mhcprime_best_allele"})

        bm_el_best = bm.sort_values(["peptide", "bigmhc_el_pct", "bigmhc_el"], ascending=[True, True, False]).drop_duplicates("peptide", keep="first")
        bm_el_best = bm_el_best[["peptide", "bigmhc_el", "bigmhc_el_pct", "allele"]].rename(columns={"allele": "bigmhc_el_best_allele"})
        bm_im_best = bm.sort_values(["peptide", "bigmhc_im"], ascending=[True, False]).drop_duplicates("peptide", keep="first")
        bm_im_best = bm_im_best[["peptide", "bigmhc_im", "allele"]].rename(columns={"allele": "bigmhc_im_best_allele"})

        ch_el_best = ch.sort_values(["peptide", "caphla_el_pct", "caphla_el"], ascending=[True, True, False]).drop_duplicates("peptide", keep="first")
        ch_el_best = ch_el_best[["peptide", "caphla_el", "caphla_el_pct", "allele"]].rename(columns={"allele": "caphla_el_best_allele"})
        ch_ba_best = ch.sort_values(["peptide", "caphla_ba_nm"], ascending=[True, True]).drop_duplicates("peptide", keep="first")
        ch_ba_best = ch_ba_best[["peptide", "caphla_ba_nm", "allele"]].rename(columns={"allele": "caphla_ba_best_allele"})

        ap_g_best = ap.sort_values(["peptide", "hlapollo_global_pct"], ascending=[True, True]).drop_duplicates("peptide", keep="first")
        ap_g_best = ap_g_best[["peptide", "hlapollo_global_pct", "hlapollo_logit", "allele"]].rename(columns={"allele": "hlapollo_global_best_allele"})
        ap_p_best = ap.sort_values(["peptide", "hlapollo_per_allele_pct"], ascending=[True, True]).drop_duplicates("peptide", keep="first")
        ap_p_best = ap_p_best[["peptide", "hlapollo_per_allele_pct", "hlapollo_logit", "allele"]].rename(
            columns={"hlapollo_logit": "hlapollo_per_allele_logit", "allele": "hlapollo_per_allele_best_allele"}
        )

        dt_c = dt_res[dt_res["sample"] == cell].drop(columns=["sample"])
        ps_c = ps_res[ps_res["sample"] == cell].drop(columns=["sample"])
        nc_c = nc_res[nc_res["sample"] == cell].drop(columns=["sample"])

        # Drop old partial columns before clean left-join
        replace_cols = [
            "mhcprime_score", "mhcprime_pct", "mhcprime_best_allele",
            "bigmhc_el", "bigmhc_el_pct", "bigmhc_el_best_allele", "bigmhc_im", "bigmhc_im_best_allele",
            "caphla_el", "caphla_el_pct", "caphla_el_best_allele", "caphla_ba_nm", "caphla_ba_best_allele",
            "hlapollo_global_pct", "hlapollo_logit", "hlapollo_global_best_allele",
            "hlapollo_per_allele_pct", "hlapollo_per_allele_logit", "hlapollo_per_allele_best_allele",
            "tap_k0", "tap_k3", "tap_k4", "tap_max_k0_4",
            "pep_human_cterm", "pep_human_nterm_cterm", "pep_human_internal_survival", "pep_human_cterm_max_internal",
            "netcleave_i",
        ]
        df = df.drop(columns=[c for c in replace_cols if c in df.columns])
        for add_df in (mp_best, bm_el_best, bm_im_best, ch_el_best, ch_ba_best, ap_g_best, ap_p_best, dt_c, ps_c, nc_c):
            df = df.merge(add_df, on="peptide", how="left")
        # Also update legacy `deeptap` scalar column to tap_max_k0_4 (100% populated!)
        df["deeptap"] = df["tap_max_k0_4"]

        # Map WT-gene orfdata SimpleTE v3 (human & joint) + RiboNN TE onto each mutant peptide's primary_gene
        df["wt_gene_simple_te_human"] = df["primary_gene"].astype(str).map(simple_te_human_map).astype(np.float32)
        df["wt_gene_simple_te_joint"] = df["primary_gene"].astype(str).map(simple_te_joint_map).astype(np.float32)
        df["wt_gene_ribonn_te"] = df["primary_gene"].astype(str).map(ribonn_te_map).astype(np.float32)
        alt_tpm = df["alt_tpm"].fillna(0.0).to_numpy(float)
        ste_w = np.where(np.isfinite(df["wt_gene_simple_te_human"]), 2.0 ** df["wt_gene_simple_te_human"].fillna(0.0).to_numpy(float), 1.0)
        rib_w = np.where(np.isfinite(df["wt_gene_ribonn_te"]), 2.0 ** df["wt_gene_ribonn_te"].fillna(0.0).to_numpy(float), 1.0)
        df["alt_protein_synthesis_simple_te"] = (alt_tpm * ste_w).astype(np.float32)
        df["alt_protein_synthesis_ribonn"] = (alt_tpm * rib_w).astype(np.float32)

        out_main = SOMATIC_DIR / f"{cell}_somatic_all_scores.parquet"
        df.to_parquet(out_main, index=False)
        print(f"  Wrote {out_main.name}: {len(df):,} rows x {len(df.columns)} cols ({out_main.stat().st_size/1e6:.2f} MB)", flush=True)

        # Save mutant protein provenance table as parquet too
        prot_df = pd.read_csv(SCRATCH / "bench_data" / f"{cell}_unfiltered_proteins.tsv.gz", sep="\t", low_memory=False)
        prot_out = SOMATIC_DIR / f"{cell}_unfiltered_proteins.parquet"
        prot_df.to_parquet(prot_out, index=False)
        print(f"  Wrote {prot_out.name}: {len(prot_df):,} somatic proteins", flush=True)

    # Copy HLApollo 2k reference table permanently into colo_hcc_full_proteome_v1
    ref_ap_dst = CACHE / "colo_hcc_full_proteome_v1/hlapollo_ref2000_24alleles.parquet"
    if not ref_ap_dst.exists():
        shutil.copyfile(SCRATCH / "hlapollo_scores/hlapollo_ref2000_24alleles.parquet", ref_ap_dst)

    # Clean up temporary checkpoint folder after verified merge
    if parts_dir.exists():
        shutil.rmtree(parts_dir)

    print(f"\nCOMPLETE! Total wall-clock: {time.perf_counter()-t0:.1f}s", flush=True)
