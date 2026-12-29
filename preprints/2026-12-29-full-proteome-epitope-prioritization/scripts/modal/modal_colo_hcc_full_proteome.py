"""Full-Proteome Blind Validation Pipeline on Modal (Permanently Cached!):
ALL expressed Non-CTA human protein-coding genes (~18,332 genes, Ensembl 115, strictly excluding
all 487 curated oncoref CTA genes + exact/I-L CTA peptides) in COLO829 and HCC1395!

Permanently caches ALL predictor outputs to BOTH:
  - Modal Volume: proteome-abundance-bench -> /data/colo_hcc_full_proteome_v1/
  - Local persistent cache: /Users/iskander/data/epitope_bench_cache/colo_hcc_full_proteome_v1/

Predictors run in parallel & cached independently (idempotent: skips any cached file):
  1. MHCflurry 2.5.45 (Flanked 15-aa + Affinity + No-Flank) across ALL ~45M unique human 8-12mers
     on 20 parallel L4 GPUs -> Tier-B <= 0.50% union + all MS+
  2. MHCPrime (8-14 aa) on 16 parallel L4 GPUs
  3. CapHLA (EL + BA + 10k Ref across 9 alleles) on 16+1 parallel L4 GPUs
  4. BigMHC_EL (+ 10k Ref across 9 alleles) on 16+1 parallel L4 GPUs
  5. DeepTAP (k = 0..4 precursors) on 16 parallel 8-CPU workers
  6. NetMHCpan 4.2 (EL + BA, Linux_x86_64 binary) on 48 parallel 2-CPU workers
  7. HLApollo (10-aa flanks, Ubuntu 20.04 ONNX binary) on up to 250 parallel 1-CPU workers
     over label-blind candidate alleles (min(mf_pres_pct, mf_aff_pct) <= 5.0% OR top-2 alleles)
"""
from __future__ import annotations

import gc
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
from collections import defaultdict
from importlib import import_module
from pathlib import Path

os.environ["MODAL_IMAGE_BUILDER_VERSION"] = "2025.06"
import modal
import numpy as np
import pandas as pd

app = modal.App("colo-hcc-full-proteome-cache-v1")
vol = modal.Volume.from_name("proteome-abundance-bench", create_if_missing=False)

# 100% cache-hit Modal images matching our existing builds!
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
LOCAL_CACHE = Path("/Users/iskander/data/epitope_bench_cache/colo_hcc_full_proteome_v1")
LOCAL_CACHE.mkdir(parents=True, exist_ok=True)

BIOGNOSYS_XLSX = Path("/Users/iskander/Downloads/Copy of 2026-12-15_UNC_Biognosys_newFASTA_Results.xlsx")
CTA_GENES_TSV = SC / "cta_data" / "cta_study_genes.tsv"
NETMHCPAN_DIR = Path("/Users/iskander/code/netmhc-bundle/netMHCpan-4.2")

VOL_BASE = Path("/data/colo_hcc_full_proteome_v1")
CELLS = ("COLO829", "HCC1395")
CELL_ALLELES = {
    "COLO829": ["HLA-A*01:01", "HLA-B*08:01", "HLA-B*40:02", "HLA-C*03:04", "HLA-C*07:06"],
    "HCC1395": ["HLA-A*29:02", "HLA-B*08:01", "HLA-B*45:01", "HLA-C*06:02", "HLA-C*07:01"],
}
ALL_9_ALLELES = sorted({a for als in CELL_ALLELES.values() for a in als})
STD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
SHARDS_PER_LEN = 4
TOTAL_SHARDS = 5 * SHARDS_PER_LEN  # 20 shards (4 per length 8..12)


def to_apollo_allele(a: str) -> str:
    return a[4:] if a.startswith("HLA-") else a


def fmt_nf10(s: object) -> str:
    t = "".join(ch for ch in str(s or "").strip().upper() if ch in STD_AA)[-10:]
    return ("*" * (10 - len(t))) + t


def fmt_cf10(s: object) -> str:
    t = "".join(ch for ch in str(s or "").strip().upper() if ch in STD_AA)[:10]
    return t + ("*" * (10 - len(t)))


def safe_pos_float(x: object) -> float | None:
    if isinstance(x, (int, float)):
        v = float(x)
        return v if math.isfinite(v) and v > 0.0 else None
    if x is None:
        return None
    s = str(x).strip()
    if not s or s.startswith("#") or s.lower() in ("nan", "na", "none"):
        return None
    try:
        v = float(s)
        return v if math.isfinite(v) and v > 0.0 else None
    except ValueError:
        return None


@app.function(image=mf_gpu_image, cpu=2.0, memory=8192, timeout=600, volumes={"/data": vol})
def stage_metadata_and_tools(files: dict[str, bytes]) -> list[str]:
    vol.reload()
    saved = []
    for rel_path, raw in files.items():
        p = Path("/data") / rel_path
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(raw)
        saved.append(f"{rel_path} ({len(raw)/1e6:.1f} MB)")
    vol.commit()
    return saved


@app.function(image=mf_gpu_image, cpu=2.0, memory=4096, timeout=180, volumes={"/data": vol})
def list_volume_cache() -> dict:
    vol.reload()
    files = sorted(p.name for p in VOL_BASE.iterdir() if p.is_file()) if VOL_BASE.exists() else []
    has_nmp = Path("/data/tools/netmhcpan42_linux.tar.gz").exists()
    return {"files": files, "has_nmp": has_nmp}


@app.function(image=mf_gpu_image, cpu=2.0, memory=8192, timeout=300, volumes={"/data": vol})
def download_volume_file(filename: str) -> bytes:
    vol.reload()
    return (VOL_BASE / filename).read_bytes()


@app.function(image=mf_gpu_image, cpu=8.0, memory=49152, timeout=1500, volumes={"/data": vol})
def build_full_proteome_shards() -> dict:
    """Memory-safe length-by-length extraction of ALL unique expressed Non-CTA 8-12mers
    across ALL ~18,332 Ensembl 115 human protein-coding genes (strictly excluding all
    487 curated oncoref CTA genes + exact/I-L CTA peptides).
    Writes 20 shards (4 per peptide length 8..12) so peak RAM stays <12 GB!
    """
    t0 = time.perf_counter()
    vol.reload()
    VOL_BASE.mkdir(parents=True, exist_ok=True)

    meta = json.loads((VOL_BASE / "ms_and_cta_meta.json").read_text())
    cta_gids = set(meta["cta_gene_ids"])
    ms_colo: dict[str, float] = meta["ms_colo"]
    ms_hcc: dict[str, float] = meta["ms_hcc"]

    g_path = "/data/genes_19745_enriched.parquet" if Path("/data/genes_19745_enriched.parquet").exists() else "/data/genes_19745_full.parquet"
    gdf = pd.read_parquet(g_path, columns=["gene_id", "gene_symbol", "colo_gene_tpm", "hcc_gene_tpm"])
    te_df = pd.read_parquet("/data/ribonn_human_19745_te.parquet")[["gene_id", "ribonn_mean_te"]]
    tx_df = pd.read_parquet(
        "/data/expressed_coding_txs_with_ribonn.parquet",
        columns=["gene_id", "is_canon", "prot_seq", "hcc_tx_tpm", "tx_ribonn_mean_te"],
    )

    gdf = gdf.merge(te_df, on="gene_id", how="left")
    gdf["colo_gene_tpm"] = gdf["colo_gene_tpm"].fillna(0.0).astype(float)
    gdf["hcc_gene_tpm"] = gdf["hcc_gene_tpm"].fillna(0.0).astype(float)
    gdf["ribonn_mean_te"] = gdf["ribonn_mean_te"].fillna(0.0).astype(float)

    # Canonical protein sequences from expressed_coding_txs_with_ribonn (is_canon == 1 covers 19,745/19,745 genes!)
    canon_tx = tx_df[tx_df["is_canon"] == 1][["gene_id", "prot_seq"]].drop_duplicates("gene_id")
    gdf = gdf.merge(canon_tx, on="gene_id", how="left")
    canon_te_map = dict(zip(gdf["gene_id"], gdf["ribonn_mean_te"]))

    # Save compact gene lookup table for shard workers (primary_gidx -> gene_id, gene_symbol, canon_te)
    exp_noncta_g = gdf[
        (~gdf["gene_id"].isin(cta_gids)) & ((gdf["colo_gene_tpm"] > 0.0) | (gdf["hcc_gene_tpm"] > 0.0))
    ].reset_index(drop=True)
    exp_noncta_g[["gene_id", "gene_symbol", "ribonn_mean_te"]].to_parquet(
        VOL_BASE / "noncta_gene_lookup.parquet", index=False
    )
    gid_to_idx = {str(g): i for i, g in enumerate(exp_noncta_g["gene_id"].astype(str))}
    g_ctpm = exp_noncta_g["colo_gene_tpm"].to_numpy(float)
    g_htpm = exp_noncta_g["hcc_gene_tpm"].to_numpy(float)

    # 1. Pre-extract CTA protein sequences (for exact+I/L CTA exclusion per length)
    cta_seqs = [
        str(s).strip().upper()
        for s in tx_df[tx_df["gene_id"].isin(cta_gids)]["prot_seq"].dropna().unique()
        if len(str(s).strip()) >= 8
    ]
    print(f"Loaded {len(exp_noncta_g):,} expressed Non-CTA genes and {len(cta_seqs):,} CTA protein isoforms.", flush=True)

    # 2. Build protein/isoform abundance table sorted descending by max expression
    #    (so highest-expressed gene supplies primary_gidx and canonical 15-aa flanks!)
    tx_noncta = tx_df[~tx_df["gene_id"].isin(cta_gids)].copy()
    tx_noncta["hcc_tx_tpm"] = tx_noncta["hcc_tx_tpm"].fillna(0.0).astype(float)
    tx_noncta["te"] = tx_noncta["tx_ribonn_mean_te"].fillna(tx_noncta["gene_id"].map(canon_te_map)).fillna(0.0).astype(float)
    hcc_gene_tx_sum = tx_noncta.groupby("gene_id")["hcc_tx_tpm"].sum().to_dict()

    # Tuple: (sort_key, seq, gidx, c_tpm, c_ps, h_tpm, h_ps, c_bulk, h_bulk)
    sources: list[tuple[float, str, int, float, float, float, float, float, float]] = []
    for gidx, r in enumerate(exp_noncta_g.itertuples(index=False)):
        seq = str(r.prot_seq or "").strip().upper()
        if len(seq) < 8:
            continue
        ct = float(r.colo_gene_tpm)
        ht_g = float(r.hcc_gene_tpm)
        w = 2.0 ** float(r.ribonn_mean_te)
        ht_use = 0.0 if hcc_gene_tx_sum.get(r.gene_id, 0.0) > 0.0 else ht_g
        sources.append((max(ct, ht_g), seq, gidx, ct, ct * w, ht_use, ht_use * w, ct, ht_g))

    # Add expressed HCC1395 coding isoforms (aggregating identical (gene_id, prot_seq) AFTER 2^TE!)
    tx_agg: dict[tuple[int, str], list[float]] = {}
    for r in tx_noncta[tx_noncta["hcc_tx_tpm"] > 0.0].itertuples(index=False):
        gidx = gid_to_idx.get(str(r.gene_id))
        if gidx is None:
            continue
        seq = str(r.prot_seq or "").strip().upper()
        if len(seq) < 8:
            continue
        ht = float(r.hcc_tx_tpm)
        hps = ht * (2.0 ** float(r.te))
        key = (gidx, seq)
        cur = tx_agg.get(key)
        if cur is None:
            tx_agg[key] = [ht, hps]
        else:
            cur[0] += ht
            cur[1] += hps
    for (gidx, seq), (ht, hps) in tx_agg.items():
        sources.append((ht, seq, gidx, 0.0, 0.0, ht, hps, float(g_ctpm[gidx]), float(g_htpm[gidx])))

    sources.sort(key=lambda x: x[0], reverse=True)
    print(f"Prepared {len(sources):,} expressed Non-CTA protein/isoform records.", flush=True)

    shard_dir = VOL_BASE / "raw_shards"
    if shard_dir.exists():
        shutil.rmtree(shard_dir)
    shard_dir.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(202612)
    ref_parts = []
    tot_peps = 0
    tot_ms_c = 0
    tot_ms_h = 0
    shard_counter = 0

    # Process ONE length at a time -> keeps peak RAM < 10 GB cleanly!
    for L in (8, 9, 10, 11, 12):
        tL = time.perf_counter()
        # Exact + I/L CTA exclusion set for this length L
        cta_il_L: set[str] = set()
        for seq in cta_seqs:
            n = len(seq)
            if L > n:
                continue
            for i in range(n - L + 1):
                sub = seq[i : i + L]
                if STD_AA.issuperset(sub):
                    cta_il_L.add(sub.replace("I", "L"))

        pep_to_idx: dict[str, int] = {}
        peps: list[str] = []
        nfs: list[str] = []
        cfs: list[str] = []
        pgidx: list[int] = []
        n_par: list[int] = []
        last_gidx: list[int] = []
        c_bulk: list[float] = []
        c_ptpm: list[float] = []
        c_ps: list[float] = []
        h_bulk: list[float] = []
        h_ptpm: list[float] = []
        h_ps: list[float] = []

        for _, seq, gidx, ct, cps, ht, hps, c_bg, h_bg in sources:
            n = len(seq)
            if L > n:
                continue
            seen_in_seq: set[str] = set()
            for i in range(n - L + 1):
                sub = seq[i : i + L]
                if sub in seen_in_seq:
                    continue
                if not STD_AA.issuperset(sub):
                    continue
                if sub.replace("I", "L") in cta_il_L:
                    continue
                seen_in_seq.add(sub)
                idx = pep_to_idx.get(sub)
                if idx is None:
                    idx = len(peps)
                    pep_to_idx[sub] = idx
                    peps.append(sub)
                    nfs.append(seq[max(0, i - 15) : i])
                    cfs.append(seq[i + L : min(n, i + L + 15)])
                    pgidx.append(gidx)
                    n_par.append(1)
                    last_gidx.append(gidx)
                    c_bulk.append(c_bg)
                    c_ptpm.append(ct)
                    c_ps.append(cps)
                    h_bulk.append(h_bg)
                    h_ptpm.append(ht)
                    h_ps.append(hps)
                else:
                    if gidx != last_gidx[idx]:
                        n_par[idx] += 1
                        last_gidx[idx] = gidx
                    if c_bg > c_bulk[idx]:
                        c_bulk[idx] = c_bg
                    if h_bg > h_bulk[idx]:
                        h_bulk[idx] = h_bg
                    c_ptpm[idx] += ct
                    c_ps[idx] += cps
                    h_ptpm[idx] += ht
                    h_ps[idx] += hps

        nL = len(peps)
        is_ms_c = np.array([1 if p in ms_colo else 0 for p in peps], dtype=np.int8)
        is_ms_h = np.array([1 if p in ms_hcc else 0 for p in peps], dtype=np.int8)
        int_ms_c = np.array([ms_colo.get(p, np.nan) for p in peps], dtype=np.float32)
        int_ms_h = np.array([ms_hcc.get(p, np.nan) for p in peps], dtype=np.float32)

        df_L = pd.DataFrame({
            "peptide": peps,
            "n_flank": nfs,
            "c_flank": cfs,
            "primary_gidx": np.array(pgidx, dtype=np.int32),
            "n_paralog_genes": np.array(n_par, dtype=np.int16),
            "colo_bulk_tpm": np.array(c_bulk, dtype=np.float32),
            "colo_peptide_tpm": np.array(c_ptpm, dtype=np.float32),
            "colo_protein_synthesis": np.array(c_ps, dtype=np.float32),
            "hcc_bulk_tpm": np.array(h_bulk, dtype=np.float32),
            "hcc_peptide_tpm": np.array(h_ptpm, dtype=np.float32),
            "hcc_protein_synthesis": np.array(h_ps, dtype=np.float32),
            "is_ms_colo": is_ms_c,
            "is_ms_hcc": is_ms_h,
            "ms_log10_int_colo": int_ms_c,
            "ms_log10_int_hcc": int_ms_h,
        })

        # Sample 2,000 random unlabeled peptides per length (10,000 total across 8-12mers)
        r_idx = rng.choice(nL, size=min(2_000, nL), replace=False)
        ref_parts.append(df_L.iloc[r_idx][["peptide", "n_flank", "c_flank"]].copy())

        for s in range(SHARDS_PER_LEN):
            lo = (nL * s) // SHARDS_PER_LEN
            hi = (nL * (s + 1)) // SHARDS_PER_LEN
            df_L.iloc[lo:hi].to_parquet(shard_dir / f"shard_{shard_counter:02d}.parquet", index=False)
            shard_counter += 1

        tot_peps += nL
        tot_ms_c += int(is_ms_c.sum())
        tot_ms_h += int(is_ms_h.sum())
        print(
            f"  [L={L}] {nL:,} unique Non-CTA {L}-mers | MS mapped: COLO829={int(is_ms_c.sum()):,}, "
            f"HCC1395={int(is_ms_h.sum()):,} ({time.perf_counter()-tL:.1f}s)",
            flush=True,
        )
        del pep_to_idx, peps, nfs, cfs, pgidx, n_par, last_gidx, c_bulk, c_ptpm, c_ps, h_bulk, h_ptpm, h_ps, df_L
        gc.collect()

    pd.concat(ref_parts, ignore_index=True).to_parquet(VOL_BASE / "ref_10k_human_8_12mers.parquet", index=False)
    summary = {
        "n_expressed_noncta_genes": int(len(exp_noncta_g)),
        "n_unique_8_12mers": int(tot_peps),
        "n_ms_colo_mapped": int(tot_ms_c),
        "n_ms_hcc_mapped": int(tot_ms_h),
        "n_shards": int(shard_counter),
        "elapsed_sec": round(time.perf_counter() - t0, 1),
    }
    (VOL_BASE / "full_proteome_build_summary.json").write_text(json.dumps(summary, indent=2))
    vol.commit()
    print(f"Built ALL {tot_peps:,} unique expressed Non-CTA 8-12mers across {shard_counter} shards in {time.perf_counter()-t0:.1f}s!", flush=True)
    return summary


@app.function(image=mf_gpu_image, gpu="L4", cpu=4.0, memory=24576, timeout=2400, volumes={"/data": vol})
def screen_mhcflurry_shard(shard_idx: int) -> dict:
    """Screen one full-proteome shard (~2.2M unique L-mers) with MHCflurry 2.5.45 (Flanked + Aff)
    for BOTH COLO829 and HCC1395, keep exact Tier-B (<= 0.50% union or MS+), score No-Flank on Tier-B,
    and compute the label-blind candidate allele bitmask (<= 5.0% OR top-2 MHCflurry alleles) for HLApollo!
    """
    from mhcflurry import Class1PresentationPredictor

    t0 = time.perf_counter()
    vol.reload()
    df = pd.read_parquet(VOL_BASE / "raw_shards" / f"shard_{shard_idx:02d}.parquet")
    glookup = pd.read_parquet(VOL_BASE / "noncta_gene_lookup.parquet")
    gid_arr = glookup["gene_id"].astype(str).to_numpy()
    sym_arr = glookup["gene_symbol"].astype(str).to_numpy()
    te_arr = glookup["ribonn_mean_te"].to_numpy(np.float32)

    pred = Class1PresentationPredictor.load()
    stats = {"shard": shard_idx}

    out_dir = VOL_BASE / "tierB_shards"
    out_dir.mkdir(parents=True, exist_ok=True)

    for cell in CELLS:
        tpm_col = "colo_peptide_tpm" if cell == "COLO829" else "hcc_peptide_tpm"
        btpm_col = "colo_bulk_tpm" if cell == "COLO829" else "hcc_bulk_tpm"
        ps_col = "colo_protein_synthesis" if cell == "COLO829" else "hcc_protein_synthesis"
        ms_col = "is_ms_colo" if cell == "COLO829" else "is_ms_hcc"
        int_col = "ms_log10_int_colo" if cell == "COLO829" else "ms_log10_int_hcc"

        sub = df[(df[tpm_col] > 0.0) | (df[btpm_col] > 0.0) | (df[ms_col] == 1)].reset_index(drop=True)
        peps = sub["peptide"].tolist()
        nfs = sub["n_flank"].tolist()
        cfs = sub["c_flank"].tolist()
        alleles = CELL_ALLELES[cell]

        n = len(peps)
        pres_v = np.empty(n, dtype=np.float32)
        pres_pct = np.empty(n, dtype=np.float32)
        aff_nm = np.empty(n, dtype=np.float32)
        aff_pct = np.empty(n, dtype=np.float32)
        proc_v = np.empty(n, dtype=np.float32)
        best_al = np.empty(n, dtype=object)

        bs = 200_000
        for lo in range(0, n, bs):
            hi = min(lo + bs, n)
            res = pred.predict(
                peptides=peps[lo:hi],
                n_flanks=nfs[lo:hi],
                c_flanks=cfs[lo:hi],
                alleles=alleles,
                include_affinity_percentile=True,
                verbose=0,
            )
            pres_v[lo:hi] = res["presentation_score"].to_numpy(np.float32)
            pres_pct[lo:hi] = res["presentation_percentile"].to_numpy(np.float32)
            aff_nm[lo:hi] = res["affinity"].to_numpy(np.float32)
            aff_pct[lo:hi] = res["affinity_percentile"].to_numpy(np.float32)
            proc_v[lo:hi] = res["processing_score"].to_numpy(np.float32)
            best_al[lo:hi] = res["best_allele"].astype(str).to_numpy()

        is_ms = sub[ms_col].to_numpy(np.int8)
        nat_pass = (pres_pct <= 0.50) | (aff_pct <= 0.50)
        keep = nat_pass | (is_ms == 1)

        gidx_k = sub.loc[keep, "primary_gidx"].to_numpy(np.int32)
        kept = pd.DataFrame({
            "peptide": sub.loc[keep, "peptide"].to_numpy(),
            "n_flank": sub.loc[keep, "n_flank"].to_numpy(),
            "c_flank": sub.loc[keep, "c_flank"].to_numpy(),
            "primary_gene": sym_arr[gidx_k],
            "primary_gene_id": gid_arr[gidx_k],
            "n_paralog_genes": sub.loc[keep, "n_paralog_genes"].to_numpy(np.int16),
            "canon_te": te_arr[gidx_k],
            "bulk_gene_tpm": sub.loc[keep, btpm_col].to_numpy(np.float32),
            "peptide_tpm": sub.loc[keep, tpm_col].to_numpy(np.float32),
            "protein_synthesis": sub.loc[keep, ps_col].to_numpy(np.float32),
            "is_ms_hit": is_ms[keep],
            "ms_log10_int": sub.loc[keep, int_col].to_numpy(np.float32),
            "mf_flank_pres": pres_v[keep],
            "mf_flank_pres_pct": pres_pct[keep],
            "mf_flank_aff_nm": aff_nm[keep],
            "mf_flank_aff_pct": aff_pct[keep],
            "mf_flank_proc": proc_v[keep],
            "mf_flank_best_allele": best_al[keep],
        })

        k_peps = kept["peptide"].tolist()
        k_nfs = kept["n_flank"].tolist()
        k_cfs = kept["c_flank"].tolist()

        # 1. Score No-Flank MHCflurry 2.5.45 directly on Tier-B
        nf_res = pred.predict(peptides=k_peps, alleles=alleles, include_affinity_percentile=True, verbose=0)
        kept["mf_noflank_pres"] = nf_res["presentation_score"].to_numpy(np.float32)
        kept["mf_noflank_pres_pct"] = nf_res["presentation_percentile"].to_numpy(np.float32)
        kept["mf_noflank_best_allele"] = nf_res["best_allele"].astype(str).to_numpy()

        # 2. Label-blind per-allele bitmask on Tier-B (min(pres_pct, aff_pct) <= 5.0% OR top-2 alleles)
        #    for fast, exact HLApollo scoring across all ~18k genes!
        al_dict = {a: [a] for a in alleles}
        nk = len(k_peps)
        p_mat = np.full((nk, len(alleles)), 100.0, dtype=np.float32)
        a_mat = np.full((nk, len(alleles)), 100.0, dtype=np.float32)
        al_idx = {a: j for j, a in enumerate(alleles)}
        all_res = pred.predict(
            peptides=k_peps, n_flanks=k_nfs, c_flanks=k_cfs,
            alleles=al_dict, include_affinity_percentile=True, verbose=0,
        )
        p_nums = all_res["peptide_num"].to_numpy(np.int64)
        a_cols = all_res["sample_name"].map(al_idx).to_numpy(np.int64)
        p_mat[p_nums, a_cols] = all_res["presentation_percentile"].to_numpy(np.float32)
        a_mat[p_nums, a_cols] = all_res["affinity_percentile"].to_numpy(np.float32)
        # Top-2 alleles by presentation percentile + any allele <= 5.0% presentation or affinity
        top2 = np.argsort(p_mat, axis=1)[:, :2]
        cand = (p_mat <= 5.0) | (a_mat <= 5.0)
        cand[np.arange(nk)[:, None], top2] = True
        bitmask = np.zeros(nk, dtype=np.uint8)
        for j in range(len(alleles)):
            bitmask |= (cand[:, j].astype(np.uint8) << j)
        kept["mf_cand_alleles_mask"] = bitmask

        kept.to_parquet(out_dir / f"{cell}_shard_{shard_idx:02d}.parquet", index=False)
        stats[f"{cell}_screened"] = int(n)
        stats[f"{cell}_tierB"] = int(nk)
        stats[f"{cell}_ms_total"] = int(is_ms.sum())
        stats[f"{cell}_ms_natural_pass"] = int(((is_ms == 1) & nat_pass).sum())
        stats[f"{cell}_avg_cand_alleles"] = round(float(cand.sum(axis=1).mean()), 2)

    vol.commit()
    print(f"[MHCflurry Shard {shard_idx:02d}/{TOTAL_SHARDS}] Done in {time.perf_counter()-t0:.1f}s | {stats}", flush=True)
    return stats


@app.function(image=mf_gpu_image, cpu=4.0, memory=24576, timeout=600, volumes={"/data": vol})
def merge_tierB_and_cleanup() -> dict:
    """Concatenate Tier-B shards into permanently cached {cell}_full_noncta_base.parquet and delete raw_shards/."""
    vol.reload()
    summary = {}
    for cell in CELLS:
        parts = [pd.read_parquet(VOL_BASE / "tierB_shards" / f"{cell}_shard_{s:02d}.parquet") for s in range(TOTAL_SHARDS)]
        full = pd.concat(parts, ignore_index=True).drop_duplicates("peptide").reset_index(drop=True)
        out_p = VOL_BASE / f"{cell}_full_noncta_base.parquet"
        full.to_parquet(out_p, index=False)
        summary[cell] = {
            "n_tierB": int(len(full)),
            "n_ms_hits": int(full["is_ms_hit"].sum()),
            "n_genes_represented": int(full["primary_gene"].nunique()),
        }
        print(
            f"  Merged {out_p.name}: {len(full):,} Tier-B peptides, "
            f"{int(full['is_ms_hit'].sum()):,} MS hits, {full['primary_gene'].nunique():,} genes!",
            flush=True,
        )
    for tmpd in ("raw_shards", "tierB_shards"):
        p = VOL_BASE / tmpd
        if p.exists():
            shutil.rmtree(p)
    vol.commit()
    return summary


@app.function(image=mhctools_image, gpu="L4", cpu=4.0, memory=16384, timeout=2400, volumes={"/data": vol})
def run_mhcprime_shard(cell: str, shard_idx: int, n_shards: int) -> list[tuple[str, float, float, str]]:
    """Score one shard of full-proteome Tier-B peptides with MHCPrime on L4 GPU."""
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

    all_peps = pd.read_parquet(VOL_BASE / f"{cell}_full_noncta_base.parquet", columns=["peptide"])["peptide"].astype(str).tolist()
    n = len(all_peps)
    peps = [p for p in all_peps[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards] if 8 <= len(p) <= 14]

    with tempfile.TemporaryDirectory(prefix="mhcprime-fp-") as tmp:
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
        scored["pct"] = 100.0 - scored["mhcprime_rank"].astype(float)
        scored["canon_allele"] = scored["allele"].map(native_to_canon).fillna(scored["allele"])
        best = (
            scored.sort_values(["seq", "pct"], ascending=[True, True])
            .drop_duplicates("seq", keep="first")
        )
        rows = list(zip(
            best["seq"].astype(str),
            best["mhcprime"].astype(float),
            best["pct"].astype(float),
            best["canon_allele"].astype(str),
        ))
        print(f"[MHCPrime {cell} {shard_idx}/{n_shards}] {len(rows):,} peps on {device} in {time.perf_counter()-t0:.1f}s", flush=True)
        return rows


@app.function(image=mhctools_image, gpu="L4", cpu=4.0, memory=16384, timeout=2400, volumes={"/data": vol})
def run_caphla_shard(cell: str, shard_idx: int, n_shards: int) -> list[tuple[str, float, str, float]]:
    """Score one shard of full-proteome Tier-B peptides with CapHLA (EL + BA) on L4 GPU."""
    import torch
    import mhctools
    from mhctools.artifacts import fetch

    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("caphla", data_dir=data_dir)
    device = "cuda" if torch.cuda.is_available() else "cpu"

    all_peps = pd.read_parquet(VOL_BASE / f"{cell}_full_noncta_base.parquet", columns=["peptide"])["peptide"].astype(str).tolist()
    n = len(all_peps)
    peps = all_peps[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards]

    used = []
    for a in CELL_ALLELES[cell]:
        try:
            mhctools.CapHLA(alleles=[a], device=device)
            used.append(a)
        except Exception:
            pass
    pred = mhctools.CapHLA(alleles=used, device=device, batch_size=2048)
    rows = []
    for p, res in zip(peps, pred.predict(peps)):
        best_el, best_a, best_ba = math.nan, "", math.nan
        for x in res.filter():
            if x.kind == "pMHC_presentation" and x.score is not None:
                sc = float(x.score)
                if math.isnan(best_el) or sc > best_el:
                    best_el, best_a = sc, x.allele or ""
            elif x.kind == "pMHC_affinity" and x.value is not None:
                ba = float(x.value)
                if math.isnan(best_ba) or ba < best_ba:
                    best_ba = ba
        rows.append((p, best_el, best_a, best_ba))
    print(f"[CapHLA {cell} {shard_idx}/{n_shards}] {len(rows):,} peps in {time.perf_counter()-t0:.1f}s", flush=True)
    return rows


@app.function(image=mhctools_image, gpu="L4", cpu=4.0, memory=16384, timeout=1200, volumes={"/data": vol})
def run_caphla_ref_10k() -> bytes:
    import torch
    import mhctools
    from mhctools.artifacts import fetch

    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("caphla", data_dir=data_dir)
    device = "cuda" if torch.cuda.is_available() else "cpu"

    peps = pd.read_parquet(VOL_BASE / "ref_10k_human_8_12mers.parquet")["peptide"].astype(str).tolist()
    used = []
    for a in ALL_9_ALLELES:
        try:
            mhctools.CapHLA(alleles=[a], device=device)
            used.append(a)
        except Exception:
            pass
    pred = mhctools.CapHLA(alleles=used, device=device, batch_size=2048)
    by_al: dict[str, list[float]] = {a: [] for a in used}
    for res in pred.predict(peps):
        for x in res.filter():
            if x.kind == "pMHC_presentation" and x.score is not None and x.allele in by_al:
                by_al[x.allele].append(float(x.score))
    df = pd.DataFrame({a: sorted(v) for a, v in by_al.items() if len(v) == len(peps)})
    out_p = VOL_BASE / "ref_10k_caphla_sorted.parquet"
    df.to_parquet(out_p, index=False)
    vol.commit()
    return out_p.read_bytes()


@app.function(image=mhctools_image, gpu="L4", cpu=4.0, memory=16384, timeout=1800, volumes={"/data": vol})
def run_bigmhc_shard(cell: str, shard_idx: int, n_shards: int) -> list[tuple[str, float, str]]:
    """Exact bitwise-identical vectorized BigMHC_EL on L4 GPU (~30-50x faster than _BigMHCPairDataset!)."""
    import torch
    import mhctools
    from mhctools.artifacts import fetch

    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("bigmhc", data_dir=data_dir, accept_license=True)
    device = "cuda" if torch.cuda.is_available() else "cpu"

    all_peps = pd.read_parquet(VOL_BASE / f"{cell}_full_noncta_base.parquet", columns=["peptide"])["peptide"].astype(str).tolist()
    n = len(all_peps)
    peps = all_peps[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards]

    used = []
    for a in CELL_ALLELES[cell]:
        try:
            mhctools.BigMHC_EL(alleles=[a], device=device)
            used.append(a)
        except Exception:
            pass
    pred = mhctools.BigMHC_EL(alleles=used, device=device, max_batch_size=8192)
    pred._ensure_loaded()
    models = [mod.to(device).eval() for mod in pred._models]
    mhc_gpu = {a: pred._mhcenc[a].to(device) for a in used}

    lut = np.zeros((128, 20), dtype=np.int8)
    for idx_a, ch in enumerate("ACDEFGHIKLMNPQRSTVWY"):
        lut[ord(ch), idx_a] = 1

    m = len(peps)
    best_sc = np.full(m, -1e9, dtype=np.float32)
    best_al = np.full(m, "", dtype=object)

    by_len: dict[int, list[int]] = defaultdict(list)
    for i, p in enumerate(peps):
        by_len[len(p)].append(i)

    bs = 8192
    with torch.no_grad():
        for L, idxs in by_len.items():
            idx_arr = np.asarray(idxs, dtype=np.int64)
            nL = len(idx_arr)
            for lo in range(0, nL, bs):
                b_idx = idx_arr[lo : lo + bs]
                b_n = len(b_idx)
                raw_bytes = "".join(peps[i] for i in b_idx).encode("ascii")
                arr = np.frombuffer(raw_bytes, dtype=np.uint8).reshape(b_n, L)
                pep_t = torch.from_numpy(lut[arr].reshape(b_n, 20 * L)).to(device, non_blocking=True)
                for a in used:
                    mhc_t = mhc_gpu[a].unsqueeze(0).expand(b_n, -1).contiguous()
                    out_stack = [torch.sigmoid(mod(mhc=mhc_t, pep=pep_t)[0]) for mod in models]
                    sc = torch.mean(torch.stack(out_stack), dim=0).reshape(-1).cpu().numpy()
                    better = np.isfinite(sc) & (sc > best_sc[b_idx])
                    if better.any():
                        w = b_idx[better]
                        best_sc[w] = sc[better]
                        best_al[w] = a

    best_sc = np.where(best_sc > -1e8, best_sc, np.nan)
    rows = list(zip(peps, best_sc.tolist(), best_al.tolist()))
    print(f"[BigMHC-Vec {cell} {shard_idx}/{n_shards}] {len(rows):,} peps on {device} in {time.perf_counter()-t0:.1f}s", flush=True)
    return rows


@app.function(image=mhctools_image, gpu="L4", cpu=4.0, memory=16384, timeout=1200, volumes={"/data": vol})
def run_bigmhc_ref_10k() -> bytes:
    import torch
    import mhctools
    from mhctools.artifacts import fetch

    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("bigmhc", data_dir=data_dir, accept_license=True)
    device = "cuda" if torch.cuda.is_available() else "cpu"

    peps = pd.read_parquet(VOL_BASE / "ref_10k_human_8_12mers.parquet")["peptide"].astype(str).tolist()
    used = []
    for a in ALL_9_ALLELES:
        try:
            mhctools.BigMHC_EL(alleles=[a], device=device)
            used.append(a)
        except Exception:
            pass
    pred = mhctools.BigMHC_EL(alleles=used, device=device, max_batch_size=4096)
    by_al: dict[str, list[float]] = {a: [] for a in used}
    for res in pred.predict(peps):
        for x in res.filter():
            if x.score is not None and x.allele in by_al:
                by_al[x.allele].append(float(x.score))
    df = pd.DataFrame({a: sorted(v) for a, v in by_al.items() if len(v) == len(peps)})
    out_p = VOL_BASE / "ref_10k_bigmhc_sorted.parquet"
    df.to_parquet(out_p, index=False)
    vol.commit()
    return out_p.read_bytes()


@app.function(image=mhctools_image, cpu=4.0, memory=12288, timeout=1800, volumes={"/data": vol})
def run_deeptap_shard(cell: str, shard_idx: int, n_shards: int) -> list[tuple[str, float, float]]:
    """Score DeepTAP k=0 and max(0..4 aa) precursors for one shard."""
    import torch
    import mhctools
    from mhctools.artifacts import fetch

    torch.set_num_threads(4)
    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("deeptap", data_dir=data_dir)

    df = pd.read_parquet(VOL_BASE / f"{cell}_full_noncta_base.parquet", columns=["peptide", "n_flank"])
    n = len(df)
    sub = df.iloc[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards]
    peps = sub["peptide"].astype(str).tolist()
    nfs = sub["n_flank"].fillna("").astype(str).tolist()

    uniq_precs: set[str] = set()
    pep_precs: list[tuple[str, list[str]]] = []
    for p, nf in zip(peps, nfs):
        nf_clean = "".join(ch for ch in nf.upper() if ch in STD_AA)
        plist = [p] if len(p) <= 17 else []
        for k in (1, 2, 3, 4):
            if len(nf_clean) >= k:
                cand = nf_clean[-k:] + p
                if len(cand) <= 17:
                    plist.append(cand)
        pep_precs.append((p, plist))
        uniq_precs.update(plist)

    pred = mhctools.DeepTAP(precursor_overhangs=(0,))
    u_list = sorted(uniq_precs)
    sc_map: dict[str, float] = {}
    bs = 50_000
    for lo in range(0, len(u_list), bs):
        chunk = u_list[lo : lo + bs]
        for p_str, res in zip(chunk, pred.predict(chunk)):
            vals = [float(x.score) for x in res.filter() if x.score is not None]
            sc_map[p_str] = vals[0] if vals else math.nan

    rows = []
    for p, plist in pep_precs:
        k0 = sc_map.get(p, math.nan)
        vs = [sc_map[x] for x in plist if x in sc_map and np.isfinite(sc_map[x])]
        rows.append((p, k0, max(vs) if vs else math.nan))
    print(f"[DeepTAP {cell} {shard_idx}/{n_shards}] {len(rows):,} peps ({len(u_list):,} uniq precs) in {time.perf_counter()-t0:.1f}s", flush=True)
    return rows


@app.function(image=mhctools_image, cpu=2.0, memory=8192, timeout=2400, volumes={"/data": vol})
def run_netmhcpan42_shard(cell: str, shard_idx: int, n_shards: int) -> list[tuple[str, float, float, str, float, float, str]]:
    """Run Linux NetMHCpan 4.2 (-BA) directly on Modal CPUs (24 shards/cell = 48 parallel workers!)."""
    t0 = time.perf_counter()
    vol.reload()

    nm_root = Path("/tmp/netmhcpan42")
    if not (nm_root / "Linux_x86_64/bin/netMHCpan-4.2").exists():
        nm_root.mkdir(parents=True, exist_ok=True)
        with tarfile.open("/data/tools/netmhcpan42_linux.tar.gz", "r:gz") as tf:
            tf.extractall(nm_root)
        os.chmod(nm_root / "Linux_x86_64/bin/netMHCpan-4.2", 0o755)

    all_peps = pd.read_parquet(VOL_BASE / f"{cell}_full_noncta_base.parquet", columns=["peptide"])["peptide"].astype(str).tolist()
    n = len(all_peps)
    peps = all_peps[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards]

    alleles_canon = CELL_ALLELES[cell]
    alleles_nmp = [a.replace("*", "") for a in alleles_canon]
    nmp_to_canon = dict(zip(alleles_nmp, alleles_canon))

    best_el: dict[str, tuple[float, float, str]] = {}
    best_ba: dict[str, tuple[float, float, str]] = {}

    env = {
        **os.environ,
        "NMHOME": str(nm_root),
        "NETMHCpan": str(nm_root / "Linux_x86_64"),
        "TMPDIR": "/tmp",
    }
    nmp_bin = str(nm_root / "Linux_x86_64/bin/netMHCpan-4.2")
    al_arg = ",".join(alleles_nmp)

    with tempfile.TemporaryDirectory(prefix="nmp-") as td:
        bs = 2_500
        for lo in range(0, len(peps), bs):
            pfile = Path(td) / f"p_{lo}.pep"
            pfile.write_text("\n".join(peps[lo : lo + bs]) + "\n")
            res = subprocess.run([nmp_bin, "-BA", "-p", str(pfile), "-a", al_arg], env=env, capture_output=True, text=True)
            if res.returncode != 0:
                raise RuntimeError(f"NetMHCpan failed ({res.returncode}): {res.stderr[-400:]}")
            for line in res.stdout.splitlines():
                parts = line.split()
                if len(parts) < 16 or not parts[0].isdigit():
                    continue
                al_raw = parts[1]
                pep = parts[2]
                try:
                    sc_el = float(parts[11])
                    rk_el = float(parts[12])
                    rk_ba = float(parts[14])
                    aff_nm = float(parts[15])
                except ValueError:
                    continue
                al_c = nmp_to_canon.get(al_raw, al_raw)
                cur_el = best_el.get(pep)
                if cur_el is None or rk_el < cur_el[0]:
                    best_el[pep] = (rk_el, sc_el, al_c)
                cur_ba = best_ba.get(pep)
                if cur_ba is None or rk_ba < cur_ba[0]:
                    best_ba[pep] = (rk_ba, aff_nm, al_c)

    rows = []
    for p in peps:
        el = best_el.get(p, (math.nan, math.nan, ""))
        ba = best_ba.get(p, (math.nan, math.nan, ""))
        rows.append((p, el[1], el[0], el[2], ba[1], ba[0], ba[2]))
    print(f"[NetMHCpan 4.2 {cell} {shard_idx:02d}/{n_shards}] {len(rows):,} peps x 5 alleles in {time.perf_counter()-t0:.1f}s", flush=True)
    return rows


@app.function(image=hlapollo_image, cpu=1.0, memory=3072, timeout=2400, max_containers=400)
def run_hlapollo_shard(shard_id: int, parquet_bytes: bytes) -> bytes:
    t0 = time.perf_counter()
    df = pd.read_parquet(io.BytesIO(parquet_bytes))
    env = {
        **os.environ,
        "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8", "PYTHONUTF8": "1",
        "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
    }
    with tempfile.TemporaryDirectory() as td:
        in_csv = Path(td) / f"in_{shard_id}.csv"
        out_csv = Path(td) / f"out_{shard_id}.csv"
        df[["allele", "peptide", "n_flank", "c_flank"]].to_csv(in_csv, index=False)
        res = subprocess.run(["/opt/HLApollo/HLA-Apollo", str(in_csv), str(out_csv)], cwd="/opt/HLApollo", env=env, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"HLApollo shard {shard_id} failed: {res.stderr[-400:]}")
        out_df = pd.read_csv(out_csv)[["allele", "peptide", "n_flank", "c_flank", "invalid_allele", "mhc_pred_0", "mhc_pred_0_rank"]]
    dt = time.perf_counter() - t0
    print(f"[HLApollo {shard_id:04d}] {len(out_df):,} rows in {dt:.1f}s ({len(out_df)/max(dt,0.1):.1f} rows/s)", flush=True)
    buf = io.BytesIO()
    out_df.to_parquet(buf, index=False)
    return buf.getvalue()


@app.function(image=mf_gpu_image, cpu=4.0, memory=16384, timeout=600, volumes={"/data": vol})
def save_parquet_to_volume(filename: str, raw: bytes) -> str:
    vol.reload()
    p = VOL_BASE / filename
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(raw)
    vol.commit()
    return f"Cached {filename} ({len(raw)/1e6:.2f} MB) on Modal volume"


@app.local_entrypoint()
def main(only: str = "fast"):
    from concurrent.futures import ThreadPoolExecutor, as_completed
    import openpyxl

    t_all = time.perf_counter()
    vol_info = list_volume_cache.remote()
    existing = set(vol_info["files"])
    has_nmp = bool(vol_info["has_nmp"])
    print(f"[only={only}] Existing cached files on Modal volume ({len(existing)}): {sorted(existing)} | has_nmp={has_nmp}", flush=True)

    # Sync any already-cached parquet files from Modal volume locally right away!
    for fn in existing:
        if fn.endswith(".parquet") and not (LOCAL_CACHE / fn).exists():
            (LOCAL_CACHE / fn).write_bytes(download_volume_file.remote(fn))
            print(f"  Synced {fn} -> {LOCAL_CACHE}", flush=True)

    # --- STEP 1: Stage metadata if missing ---
    uploads: dict[str, bytes] = {}
    if "ms_and_cta_meta.json" not in existing:
        print("Extracting Biognosys 2026 COLO829 & HCC1395 MS ligands + 487 CTA gene IDs...", flush=True)
        cta_df = pd.read_csv(CTA_GENES_TSV, sep="\t")
        cta_gids = sorted(cta_df["gene_id"].astype(str).str.split(".").str[0].unique().tolist())

        wb = openpyxl.load_workbook(BIOGNOSYS_XLSX, read_only=True, data_only=True)
        ws = wb["Peptide Intensities"]
        hdr = list(next(ws.iter_rows(values_only=True)))
        i_pid = hdr.index("Peptide ID")
        ms_c_vals: dict[str, list[float]] = defaultdict(list)
        ms_h_vals: dict[str, list[float]] = defaultdict(list)
        for r in ws.iter_rows(min_row=2, values_only=True):
            pid = str(r[i_pid] or "")
            if not pid:
                continue
            seq = re.sub(r"\[[^\]]*\]", "", pid).strip("_").upper()
            if not (8 <= len(seq) <= 12) or not STD_AA.issuperset(seq):
                continue
            vc = [v for x in r[6:9] if (v := safe_pos_float(x)) is not None]
            vh = [v for x in r[9:12] if (v := safe_pos_float(x)) is not None]
            if vc:
                ms_c_vals[seq].append(float(np.log10(np.mean(vc))))
            if vh:
                ms_h_vals[seq].append(float(np.log10(np.mean(vh))))
        ms_colo = {k: float(max(v)) for k, v in ms_c_vals.items()}
        ms_hcc = {k: float(max(v)) for k, v in ms_h_vals.items()}
        uploads["colo_hcc_full_proteome_v1/ms_and_cta_meta.json"] = json.dumps({
            "cta_gene_ids": cta_gids, "ms_colo": ms_colo, "ms_hcc": ms_hcc,
        }).encode()

    if not has_nmp:
        nm_buf = io.BytesIO()
        with tarfile.open(fileobj=nm_buf, mode="w:gz") as tf:
            tf.add(NETMHCPAN_DIR / "Linux_x86_64", arcname="Linux_x86_64")
            tf.add(NETMHCPAN_DIR / "data", arcname="data")
        uploads["tools/netmhcpan42_linux.tar.gz"] = nm_buf.getvalue()

    if uploads:
        print("  Staged:", stage_metadata_and_tools.remote(uploads), flush=True)

    # --- STEP 2 & 3: Build base if missing ---
    if "COLO829_full_noncta_base.parquet" not in existing or "HCC1395_full_noncta_base.parquet" not in existing:
        b_sum = build_full_proteome_shards.remote()
        print("  Build summary:", b_sum, flush=True)
        list(screen_mhcflurry_shard.map(range(TOTAL_SHARDS)))
        print("  Merged & cleaned raw shards:", merge_tierB_and_cleanup.remote(), flush=True)
        existing = set(list_volume_cache.remote()["files"])

    def cache_df(df: pd.DataFrame, fn: str) -> None:
        loc_p = LOCAL_CACHE / fn
        df.to_parquet(loc_p, index=False)
        save_parquet_to_volume.remote(fn, loc_p.read_bytes())
        print(f"  CACHED {fn} ({len(df):,} rows, {loc_p.stat().st_size/1e6:.2f} MB) in {(time.perf_counter()-t_all)/60:.1f}m", flush=True)

    # --- STEP 4A: FAST PREDICTORS (parallel collection so each saves immediately!) ---
    if only in ("fast", "all"):
        print("\n[Phase 3A] Launching missing fast predictors (concurrent per-predictor caching)...", flush=True)
        jobs: list[tuple[str, list, list[str], str]] = []
        for cell in CELLS:
            if f"{cell}_mhcprime.parquet" not in existing:
                jobs.append((f"mhcprime_{cell}", [run_mhcprime_shard.spawn(cell, i, 8) for i in range(8)],
                             ["peptide", "mhcprime_score", "mhcprime_pct", "mhcprime_best_allele"], f"{cell}_mhcprime.parquet"))
            if f"{cell}_caphla.parquet" not in existing:
                jobs.append((f"caphla_{cell}", [run_caphla_shard.spawn(cell, i, 8) for i in range(8)],
                             ["peptide", "caphla_el", "caphla_el_best_allele", "caphla_ba_nm"], f"{cell}_caphla.parquet"))
            if f"{cell}_bigmhc.parquet" not in existing:
                jobs.append((f"bigmhc_{cell}", [run_bigmhc_shard.spawn(cell, i, 8) for i in range(8)],
                             ["peptide", "bigmhc_el", "bigmhc_el_best_allele"], f"{cell}_bigmhc.parquet"))
            if f"{cell}_deeptap.parquet" not in existing:
                jobs.append((f"deeptap_{cell}", [run_deeptap_shard.spawn(cell, i, 32) for i in range(32)],
                             ["peptide", "tap_k0", "tap_max_k0_4"], f"{cell}_deeptap.parquet"))
            if f"{cell}_nmp42.parquet" not in existing:
                jobs.append((f"nmp42_{cell}", [run_netmhcpan42_shard.spawn(cell, i, 32) for i in range(32)],
                             ["peptide", "nmp42_el", "nmp42_el_pct", "nmp42_el_best_allele", "nmp42_ba_nm", "nmp42_ba_pct", "nmp42_ba_best_allele"], f"{cell}_nmp42.parquet"))

        ref_jobs = []
        if "ref_10k_caphla_sorted.parquet" not in existing:
            ref_jobs.append(("ref_10k_caphla_sorted.parquet", run_caphla_ref_10k.spawn()))
        if "ref_10k_bigmhc_sorted.parquet" not in existing:
            ref_jobs.append(("ref_10k_bigmhc_sorted.parquet", run_bigmhc_ref_10k.spawn()))

        def collect_and_cache(job_tuple):
            jname, hs, cols, out_fn = job_tuple
            rows = [r for h in hs for r in h.get()]
            cache_df(pd.DataFrame(rows, columns=cols), out_fn)
            return jname

        if jobs:
            with ThreadPoolExecutor(max_workers=len(jobs)) as ex:
                futs = [ex.submit(collect_and_cache, j) for j in jobs]
                for f in as_completed(futs):
                    print(f"  [DONE] {f.result()}", flush=True)

        for fn, h in ref_jobs:
            (LOCAL_CACHE / fn).write_bytes(h.get())
            print(f"  CACHED {fn} locally + on Modal", flush=True)

    # --- STEP 4B: HLAPOLLO (lossless per-chunk checkpointing across up to 400 parallel 1-CPU containers!) ---
    if only in ("hlapollo", "all") and any(f"{c}_hlapollo.parquet" not in existing for c in CELLS):
        base_dfs = {c: pd.read_parquet(LOCAL_CACHE / f"{c}_full_noncta_base.parquet") for c in CELLS}
        q_frames = []
        for cell in CELLS:
            df = base_dfs[cell]
            peps = df["peptide"].astype(str).to_numpy()
            nfs = np.array([fmt_nf10(x) for x in df["n_flank"]], dtype=object)
            cfs = np.array([fmt_cf10(x) for x in df["c_flank"]], dtype=object)
            masks = df["mf_cand_alleles_mask"].to_numpy(np.uint8)
            for j, a in enumerate(CELL_ALLELES[cell]):
                sel = (masks & (1 << j)) != 0
                q_frames.append(pd.DataFrame({
                    "allele": to_apollo_allele(a),
                    "peptide": peps[sel],
                    "n_flank": nfs[sel],
                    "c_flank": cfs[sel],
                }))
        all_ap_q = pd.concat(q_frames, ignore_index=True).drop_duplicates().reset_index(drop=True)
        chunk_sz = 10_000
        n_chunks = math.ceil(len(all_ap_q) / chunk_sz)
        tmp_dir = LOCAL_CACHE / "hlapollo_tmp"
        tmp_dir.mkdir(parents=True, exist_ok=True)

        todo = []
        for sid in range(n_chunks):
            cp = tmp_dir / f"chunk_{sid:04d}.parquet"
            if not cp.exists():
                lo = sid * chunk_sz
                buf = io.BytesIO()
                all_ap_q.iloc[lo : lo + chunk_sz].to_parquet(buf, index=False)
                todo.append((sid, cp, run_hlapollo_shard.spawn(sid, buf.getvalue())))
        print(
            f"\n[Phase 3B] HLApollo: {len(todo)}/{n_chunks} chunks to run (max 400 parallel 1-CPU containers) "
            f"for {len(all_ap_q):,} candidate-allele queries...",
            flush=True,
        )

        if todo:
            done_cnt = n_chunks - len(todo)
            def _fetch_chunk(item):
                sid, cp, h = item
                cp.write_bytes(h.get())
                return sid
            with ThreadPoolExecutor(max_workers=64) as ex:
                futs = [ex.submit(_fetch_chunk, item) for item in todo]
                for f in as_completed(futs):
                    f.result()
                    done_cnt += 1
                    if done_cnt % 50 == 0 or done_cnt == n_chunks:
                        print(f"  HLApollo checkpointed {done_cnt}/{n_chunks} chunks ({(time.perf_counter()-t_all)/60:.1f} min)", flush=True)

        ap_full = pd.concat([pd.read_parquet(tmp_dir / f"chunk_{sid:04d}.parquet") for sid in range(n_chunks)], ignore_index=True)
        ap_keys = (ap_full["allele"] + "|" + ap_full["peptide"] + "|" + ap_full["n_flank"] + "|" + ap_full["c_flank"]).tolist()
        lk_gpct = dict(zip(ap_keys, ap_full["mhc_pred_0_rank"].to_numpy(float)))
        lk_lg   = dict(zip(ap_keys, ap_full["mhc_pred_0"].to_numpy(float)))
        lk_inv  = dict(zip(ap_keys, ap_full["invalid_allele"].to_numpy(bool)))

        for cell in CELLS:
            df = base_dfs[cell]
            peps = df["peptide"].astype(str).tolist()
            nfs = [fmt_nf10(x) for x in df["n_flank"]]
            cfs = [fmt_cf10(x) for x in df["c_flank"]]
            gp_out = np.full(len(peps), np.nan, dtype=np.float32)
            lg_out = np.full(len(peps), np.nan, dtype=np.float32)
            al_out = [""] * len(peps)
            als = [(a, to_apollo_allele(a)) for a in CELL_ALLELES[cell]]
            for i, (p, nf, cf) in enumerate(zip(peps, nfs, cfs)):
                best_p, best_l, best_a = 1e9, -1e9, ""
                for a_can, a_ap in als:
                    k = f"{a_ap}|{p}|{nf}|{cf}"
                    if k in lk_gpct and not lk_inv.get(k, False):
                        gp = lk_gpct[k]
                        if np.isfinite(gp) and gp < best_p:
                            best_p, best_l, best_a = gp, lk_lg[k], a_can
                if best_a:
                    gp_out[i], lg_out[i], al_out[i] = best_p, best_l, best_a
            cache_df(pd.DataFrame({
                "peptide": peps,
                "hlapollo_global_pct": gp_out,
                "hlapollo_logit": lg_out,
                "hlapollo_global_best_allele": al_out,
            }), f"{cell}_hlapollo.parquet")

        shutil.rmtree(tmp_dir, ignore_errors=True)

    print(f"\n[only={only}] COMPLETED & PERMANENTLY CACHED in {(time.perf_counter()-t_all)/60:.2f} min!", flush=True)
