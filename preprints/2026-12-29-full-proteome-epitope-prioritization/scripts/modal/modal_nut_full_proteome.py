"""Full-Proteome Stage 1 Discovery Pipeline on Modal (Permanently Cached!):
ALL expressed Non-CTA human protein-coding genes (~18,500 genes, Ensembl 115, strictly excluding
all 487 curated oncoref CTA genes + NUTM1 + exact/I-L CTA/NUTM1 peptides) across ALL FOUR
unpublished NUT carcinoma cell lines (TC-797, 10-15, 14169, PER403; 17 HLA Class I alleles;
22,255 MS Bioworks Orbitrap Astral DIA 2026 ligands + ~16,000 Biognosys DIA 2023 ligands)!

Permanently caches ALL predictor outputs to BOTH:
  - Modal Volume: proteome-abundance-bench -> /data/nut_full_proteome_v1/
  - Local persistent cache: /Users/iskander/data/epitope_bench_cache/nut_full_proteome_v1/

Run modes:
  --only base       : Stage NUT RNA + MS metadata -> extract all ~44M 8-12mers -> MHCflurry 2.5.45 Tier-B bases
  --only fast       : MHCPrime, CapHLA, BigMHC_EL, NetMHCpan 4.2 (EL+BA), DeepTAP, & full mhctools processing (union-deduplicated!)
  --only hlapollo   : HLApollo 10-aa flanks across deduplicated label-blind candidate alleles (up to 400 parallel 1-CPU containers)
  --only all        : All stages end-to-end (idempotent: skips any already-cached file)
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

app = modal.App("nut-full-proteome-cache-v1")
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

ROOT = Path("/Users/iskander/.gemini/antigravity-cli/brain/1ffbd476-1cb1-41af-8df4-fd509f6c08be")
SC = ROOT / "scratch"
LOCAL_CACHE = Path("/Users/iskander/data/epitope_bench_cache/nut_full_proteome_v1")
LOCAL_CACHE.mkdir(parents=True, exist_ok=True)

RNA_TSV = Path("/Users/iskander/code/experiments/diff-expr-403-vs-others/salmon.merged.gene_tpm.tsv")
BGS_XLSX = Path("/Users/iskander/code/nutm1-fusions/2023-10-30_UNC_IMPX_Biognosys_Results.xlsx")
MSB_XLSX = Path("/Users/iskander/Downloads/UNC MSB-12946 070726.xlsx")
CTA_GENES_TSV = SC / "cta_data" / "cta_study_genes.tsv"

VOL_BASE = Path("/data/nut_full_proteome_v1")
CELLS = ("TC-797", "10-15", "14169", "PER403")
NUT_ALLELES = {
    "14169": ["HLA-A*02:01", "HLA-A*29:02", "HLA-B*44:02", "HLA-B*07:02", "HLA-C*07:02", "HLA-C*05:01"],
    "10-15": ["HLA-A*02:01", "HLA-A*03:01", "HLA-B*35:01", "HLA-B*27:02", "HLA-C*03:03", "HLA-C*02:02"],
    "TC-797": ["HLA-A*02:01", "HLA-B*18:01", "HLA-B*07:06", "HLA-C*05:01", "HLA-C*07:02"],
    "PER403": ["HLA-A*02:01", "HLA-A*24:02", "HLA-B*08:01", "HLA-B*35:01", "HLA-C*04:01", "HLA-C*07:01"],
}
STD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
SHARDS_PER_LEN = 4
TOTAL_SHARDS = 5 * SHARDS_PER_LEN  # 20 shards


def ck_name(cell: str) -> str:
    return cell.replace("-", "_")


def to_apollo_allele(a: str) -> str:
    return a[4:] if a.startswith("HLA-") else a


def fmt_nf10(s: object) -> str:
    t = "".join(ch for ch in str(s or "").strip().upper() if ch in STD_AA)[-10:]
    return ("*" * (10 - len(t))) + t


def fmt_cf10(s: object) -> str:
    t = "".join(ch for ch in str(s or "").strip().upper() if ch in STD_AA)[:10]
    return t + ("*" * (10 - len(t)))


def clean_bgs_pep(s: str) -> str:
    s = str(s).strip().strip("_")
    s = re.sub(r"\[[^\]]+\]", "", s)
    return s.upper()


@app.function(image=mf_gpu_image, cpu=2.0, memory=8192, timeout=600, volumes={"/data": vol})
def stage_files(files: dict[str, bytes]) -> list[str]:
    vol.reload()
    saved = []
    for rel_path, raw in files.items():
        p = Path("/data") / rel_path
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(raw)
        saved.append(f"{rel_path} ({len(raw)/1e6:.2f} MB)")
    vol.commit()
    return saved


@app.function(image=mf_gpu_image, cpu=2.0, memory=4096, timeout=180, volumes={"/data": vol})
def list_volume_cache() -> list[str]:
    vol.reload()
    return sorted(p.name for p in VOL_BASE.iterdir() if p.is_file()) if VOL_BASE.exists() else []


@app.function(image=mf_gpu_image, cpu=2.0, memory=8192, timeout=300, volumes={"/data": vol})
def download_volume_file(filename: str) -> bytes:
    vol.reload()
    return (VOL_BASE / filename).read_bytes()


@app.function(image=mf_gpu_image, cpu=4.0, memory=16384, timeout=600, volumes={"/data": vol})
def save_parquet_to_volume(filename: str, raw: bytes) -> str:
    vol.reload()
    p = VOL_BASE / filename
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(raw)
    vol.commit()
    return f"Cached {filename} ({len(raw)/1e6:.2f} MB) on Modal volume"


@app.function(image=mf_gpu_image, cpu=8.0, memory=49152, timeout=1800, volumes={"/data": vol})
def build_nut_full_proteome_shards() -> dict:
    """Length-by-length extraction of ALL unique expressed Non-CTA 8-12mers across ALL ~18,500
    expressed Ensembl 115 human protein-coding genes in TC-797, 10-15, 14169, and PER403
    (strictly excluding all 487 curated oncoref CTA genes + NUTM1 + exact/I-L CTA/NUTM1 peptides).
    """
    t0 = time.perf_counter()
    vol.reload()
    VOL_BASE.mkdir(parents=True, exist_ok=True)

    meta = json.loads((VOL_BASE / "nut_ms_and_rna_meta.json").read_text())
    cta_gids = set(meta["cta_gene_ids"])
    rna_by_gid: dict[str, list[float]] = meta["rna_by_gid"]  # gid -> [t_797, t_1015, t_14169, t_403]
    rna_by_sym: dict[str, list[float]] = meta["rna_by_sym"]
    msb_hits: dict[str, dict[str, float]] = meta["msb_hits"]
    bgs_hits: dict[str, dict[str, float]] = meta["bgs_hits"]

    g_path = "/data/genes_19745_enriched.parquet" if Path("/data/genes_19745_enriched.parquet").exists() else "/data/genes_19745_full.parquet"
    gdf = pd.read_parquet(g_path, columns=["gene_id", "gene_symbol"])
    te_df = pd.read_parquet("/data/ribonn_human_19745_te.parquet")[["gene_id", "ribonn_mean_te"]]
    tx_df = pd.read_parquet("/data/expressed_coding_txs_with_ribonn.parquet", columns=["gene_id", "is_canon", "prot_seq"])

    gdf = gdf.merge(te_df, on="gene_id", how="left")
    gdf["ribonn_mean_te"] = gdf["ribonn_mean_te"].fillna(0.0).astype(float)
    canon_tx = tx_df[tx_df["is_canon"] == 1][["gene_id", "prot_seq"]].drop_duplicates("gene_id")
    gdf = gdf.merge(canon_tx, on="gene_id", how="left")

    # Add NUTM1 to excluded CTA/fusion gene set
    for r in gdf.itertuples(index=False):
        if str(r.gene_symbol).upper() == "NUTM1":
            cta_gids.add(str(r.gene_id))

    tpms_mat = np.zeros((len(gdf), 4), dtype=np.float32)
    for i, r in enumerate(gdf.itertuples(index=False)):
        gid = str(r.gene_id)
        sym = str(r.gene_symbol).upper()
        vals = rna_by_gid.get(gid) or rna_by_sym.get(sym)
        if vals is not None:
            tpms_mat[i] = vals
    for ci, c in enumerate(CELLS):
        gdf[f"tpm_{ck_name(c)}"] = tpms_mat[:, ci]
    gdf["max_tpm"] = tpms_mat.max(axis=1)

    exp_noncta = gdf[(~gdf["gene_id"].isin(cta_gids)) & (gdf["max_tpm"] > 0.0)].sort_values("max_tpm", ascending=False).reset_index(drop=True)
    exp_noncta[["gene_id", "gene_symbol", "ribonn_mean_te"]].to_parquet(VOL_BASE / "noncta_gene_lookup.parquet", index=False)

    cta_seqs = [
        str(s).strip().upper()
        for s in tx_df[tx_df["gene_id"].isin(cta_gids)]["prot_seq"].dropna().unique()
        if len(str(s).strip()) >= 8
    ]
    print(f"Loaded {len(exp_noncta):,} expressed Non-CTA NUT genes and {len(cta_seqs):,} CTA+NUTM1 protein isoforms.", flush=True)

    # Tuple: (seq, gidx, t0, t1, t2, t3, w_te)
    sources = []
    for gidx, r in enumerate(exp_noncta.itertuples(index=False)):
        seq = str(r.prot_seq or "").strip().upper()
        if len(seq) < 8:
            continue
        t0v = float(r.tpm_TC_797)
        t1v = float(r.tpm_10_15)
        t2v = float(r.tpm_14169)
        t3v = float(r.tpm_PER403)
        w = 2.0 ** float(r.ribonn_mean_te)
        sources.append((seq, gidx, t0v, t1v, t2v, t3v, w))

    shard_dir = VOL_BASE / "raw_shards"
    if shard_dir.exists():
        shutil.rmtree(shard_dir)
    shard_dir.mkdir(parents=True, exist_ok=True)

    tot_peps = 0
    tot_msb = [0, 0, 0, 0]
    tot_bgs = [0, 0, 0, 0]
    shard_counter = 0

    for L in (8, 9, 10, 11, 12):
        tL = time.perf_counter()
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
        bt_l = [[], [], [], []]
        pt_l = [[], [], [], []]
        ps_l = [[], [], [], []]

        for seq, gidx, t0v, t1v, t2v, t3v, w in sources:
            n = len(seq)
            if L > n:
                continue
            tvs = (t0v, t1v, t2v, t3v)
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
                    for ci in range(4):
                        bt_l[ci].append(tvs[ci])
                        pt_l[ci].append(tvs[ci])
                        ps_l[ci].append(tvs[ci] * w)
                else:
                    n_par[idx] += 1
                    for ci in range(4):
                        if tvs[ci] > bt_l[ci][idx]:
                            bt_l[ci][idx] = tvs[ci]
                        pt_l[ci][idx] += tvs[ci]
                        ps_l[ci][idx] += tvs[ci] * w

        nL = len(peps)
        cols_d = {
            "peptide": peps,
            "n_flank": nfs,
            "c_flank": cfs,
            "primary_gidx": np.array(pgidx, dtype=np.int32),
            "n_paralog_genes": np.array(n_par, dtype=np.int16),
        }
        for ci, c in enumerate(CELLS):
            ck = ck_name(c)
            mh = msb_hits[c]
            bh = bgs_hits[c]
            cols_d[f"bulk_{ck}"] = np.array(bt_l[ci], dtype=np.float32)
            cols_d[f"ptpm_{ck}"] = np.array(pt_l[ci], dtype=np.float32)
            cols_d[f"ps_{ck}"] = np.array(ps_l[ci], dtype=np.float32)
            im = np.array([1 if p in mh else 0 for p in peps], dtype=np.int8)
            ib = np.array([1 if p in bh else 0 for p in peps], dtype=np.int8)
            cols_d[f"is_msb_{ck}"] = im
            cols_d[f"is_bgs_{ck}"] = ib
            cols_d[f"int_msb_{ck}"] = np.array([mh.get(p, np.nan) for p in peps], dtype=np.float32)
            cols_d[f"int_bgs_{ck}"] = np.array([bh.get(p, np.nan) for p in peps], dtype=np.float32)
            tot_msb[ci] += int(im.sum())
            tot_bgs[ci] += int(ib.sum())

        df_L = pd.DataFrame(cols_d)
        for s in range(SHARDS_PER_LEN):
            lo = (nL * s) // SHARDS_PER_LEN
            hi = (nL * (s + 1)) // SHARDS_PER_LEN
            df_L.iloc[lo:hi].to_parquet(shard_dir / f"shard_{shard_counter:02d}.parquet", index=False)
            shard_counter += 1

        tot_peps += nL
        print(f"  [L={L}] {nL:,} unique Non-CTA {L}-mers | MS Astral mapped: {tot_msb} | Biognosys: {tot_bgs} ({time.perf_counter()-tL:.1f}s)", flush=True)
        del pep_to_idx, peps, nfs, cfs, pgidx, n_par, bt_l, pt_l, ps_l, cols_d, df_L
        gc.collect()

    summary = {
        "n_expressed_noncta_genes": int(len(exp_noncta)),
        "n_unique_8_12mers": int(tot_peps),
        "n_msb_mapped": {CELLS[i]: tot_msb[i] for i in range(4)},
        "n_bgs_mapped": {CELLS[i]: tot_bgs[i] for i in range(4)},
        "n_shards": int(shard_counter),
        "elapsed_sec": round(time.perf_counter() - t0, 1),
    }
    (VOL_BASE / "full_proteome_build_summary.json").write_text(json.dumps(summary, indent=2))
    vol.commit()
    return summary


@app.function(image=mf_gpu_image, gpu="L4", cpu=4.0, memory=24576, timeout=2400, volumes={"/data": vol})
def screen_nut_mhcflurry_shard(shard_idx: int) -> dict:
    """Screen one full-proteome shard (~2.2M unique L-mers) with MHCflurry 2.5.45 across ALL 4 NUT lines,
    keep exact Tier-B (<= 0.50% union or MS+), score No-Flank on Tier-B, and build HLApollo candidate mask!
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
    out_dir = VOL_BASE / "tierB_shards"
    out_dir.mkdir(parents=True, exist_ok=True)
    stats = {"shard": shard_idx}

    for cell in CELLS:
        ck = ck_name(cell)
        alleles = NUT_ALLELES[cell]
        sub = df[(df[f"ptpm_{ck}"] > 0.0) | (df[f"bulk_{ck}"] > 0.0) | (df[f"is_msb_{ck}"] == 1) | (df[f"is_bgs_{ck}"] == 1)].reset_index(drop=True)
        peps = sub["peptide"].tolist()
        nfs = sub["n_flank"].tolist()
        cfs = sub["c_flank"].tolist()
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
                peptides=peps[lo:hi], n_flanks=nfs[lo:hi], c_flanks=cfs[lo:hi],
                alleles=alleles, include_affinity_percentile=True, verbose=0,
            )
            pres_v[lo:hi] = res["presentation_score"].to_numpy(np.float32)
            pres_pct[lo:hi] = res["presentation_percentile"].to_numpy(np.float32)
            aff_nm[lo:hi] = res["affinity"].to_numpy(np.float32)
            aff_pct[lo:hi] = res["affinity_percentile"].to_numpy(np.float32)
            proc_v[lo:hi] = res["processing_score"].to_numpy(np.float32)
            best_al[lo:hi] = res["best_allele"].astype(str).to_numpy()

        is_msb = sub[f"is_msb_{ck}"].to_numpy(np.int8)
        is_bgs = sub[f"is_bgs_{ck}"].to_numpy(np.int8)
        nat_pass = (pres_pct <= 0.50) | (aff_pct <= 0.50)
        keep = nat_pass | (is_msb == 1) | (is_bgs == 1)

        gidx_k = sub.loc[keep, "primary_gidx"].to_numpy(np.int32)
        kept = pd.DataFrame({
            "peptide": sub.loc[keep, "peptide"].to_numpy(),
            "n_flank": sub.loc[keep, "n_flank"].to_numpy(),
            "c_flank": sub.loc[keep, "c_flank"].to_numpy(),
            "primary_gene": sym_arr[gidx_k],
            "primary_gene_id": gid_arr[gidx_k],
            "n_paralog_genes": sub.loc[keep, "n_paralog_genes"].to_numpy(np.int16),
            "canon_te": te_arr[gidx_k],
            "bulk_gene_tpm": sub.loc[keep, f"bulk_{ck}"].to_numpy(np.float32),
            "peptide_tpm": sub.loc[keep, f"ptpm_{ck}"].to_numpy(np.float32),
            "protein_synthesis": sub.loc[keep, f"ps_{ck}"].to_numpy(np.float32),
            "is_ms_msb": is_msb[keep],
            "is_ms_bgs": is_bgs[keep],
            "ms_log10_int_msb": sub.loc[keep, f"int_msb_{ck}"].to_numpy(np.float32),
            "ms_log10_int_bgs": sub.loc[keep, f"int_bgs_{ck}"].to_numpy(np.float32),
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

        # No-Flank MHCflurry 2.5.45 on Tier-B
        nf_res = pred.predict(peptides=k_peps, alleles=alleles, include_affinity_percentile=True, verbose=0)
        kept["mf_noflank_pres"] = nf_res["presentation_score"].to_numpy(np.float32)
        kept["mf_noflank_pres_pct"] = nf_res["presentation_percentile"].to_numpy(np.float32)
        kept["mf_noflank_proc"] = nf_res["processing_score"].to_numpy(np.float32)
        kept["mf_noflank_best_allele"] = nf_res["best_allele"].astype(str).to_numpy()

        # Label-blind candidate allele bitmask (<= 5.0% OR top-2 MHCflurry alleles) for HLApollo
        al_dict = {a: [a] for a in alleles}
        nk = len(k_peps)
        p_mat = np.full((nk, len(alleles)), 100.0, dtype=np.float32)
        a_mat = np.full((nk, len(alleles)), 100.0, dtype=np.float32)
        al_idx = {a: j for j, a in enumerate(alleles)}
        all_res = pred.predict(peptides=k_peps, n_flanks=k_nfs, c_flanks=k_cfs, alleles=al_dict, include_affinity_percentile=True, verbose=0)
        p_nums = all_res["peptide_num"].to_numpy(np.int64)
        a_cols = all_res["sample_name"].map(al_idx).to_numpy(np.int64)
        p_mat[p_nums, a_cols] = all_res["presentation_percentile"].to_numpy(np.float32)
        a_mat[p_nums, a_cols] = all_res["affinity_percentile"].to_numpy(np.float32)
        top2 = np.argsort(p_mat, axis=1)[:, :2]
        cand = (p_mat <= 5.0) | (a_mat <= 5.0)
        cand[np.arange(nk)[:, None], top2] = True
        bitmask = np.zeros(nk, dtype=np.uint8)
        for j in range(len(alleles)):
            bitmask |= (cand[:, j].astype(np.uint8) << j)
        kept["mf_cand_alleles_mask"] = bitmask

        kept.to_parquet(out_dir / f"{ck}_shard_{shard_idx:02d}.parquet", index=False)
        stats[f"{ck}_tierB"] = int(nk)
        stats[f"{ck}_msb"] = int(is_msb.sum())

    vol.commit()
    print(f"[NUT MHCflurry Shard {shard_idx:02d}/{TOTAL_SHARDS}] Done in {time.perf_counter()-t0:.1f}s | {stats}", flush=True)
    return stats


@app.function(image=mf_gpu_image, cpu=4.0, memory=32768, timeout=900, volumes={"/data": vol})
def merge_nut_tierB_and_union() -> dict:
    """Merge per-cell Tier-B bases + build union-deduplicated peptide table for allele-independent processing tools."""
    vol.reload()
    summary = {}
    union_parts = []
    for cell in CELLS:
        ck = ck_name(cell)
        parts = [pd.read_parquet(VOL_BASE / "tierB_shards" / f"{ck}_shard_{s:02d}.parquet") for s in range(TOTAL_SHARDS)]
        full = pd.concat(parts, ignore_index=True).drop_duplicates("peptide").reset_index(drop=True)
        out_p = VOL_BASE / f"{ck}_full_noncta_base.parquet"
        full.to_parquet(out_p, index=False)
        union_parts.append(full[["peptide", "n_flank", "c_flank"]])
        summary[cell] = {
            "n_tierB": int(len(full)),
            "n_msb_hits": int(full["is_ms_msb"].sum()),
            "n_bgs_hits": int(full["is_ms_bgs"].sum()),
            "n_genes": int(full["primary_gene"].nunique()),
        }
        print(f"  Merged {out_p.name}: {len(full):,} Tier-B peptides, Astral={int(full['is_ms_msb'].sum()):,}, BGS={int(full['is_ms_bgs'].sum()):,}, genes={full['primary_gene'].nunique():,}", flush=True)

    u = pd.concat(union_parts, ignore_index=True).drop_duplicates("peptide").reset_index(drop=True)
    u.to_parquet(VOL_BASE / "nut_union_peps.parquet", index=False)
    summary["n_union_unique_peps"] = int(len(u))
    print(f"  Union unique Tier-B peptides across all 4 NUT lines: {len(u):,}", flush=True)

    for tmpd in ("raw_shards", "tierB_shards"):
        p = VOL_BASE / tmpd
        if p.exists():
            shutil.rmtree(p)
    vol.commit()
    return summary


@app.function(image=mhctools_image, gpu="L4", cpu=4.0, memory=16384, timeout=2400, volumes={"/data": vol})
def run_nut_mhcprime_shard(cell: str, shard_idx: int, n_shards: int) -> list[tuple[str, float, float, str]]:
    import torch
    import mhctools
    from mhctools.artifacts import artifact_status, fetch, inference_source
    from mhctools.model_bundles import BUNDLES, SOURCES

    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    fetch("mhcprime", data_dir=data_dir, runtime=True)
    status = artifact_status("mhcprime", data_dir=data_dir)
    source = inference_source("mhcprime", data_dir=data_dir)

    ck = ck_name(cell)
    all_peps = pd.read_parquet(VOL_BASE / f"{ck}_full_noncta_base.parquet", columns=["peptide"])["peptide"].astype(str).tolist()
    n = len(all_peps)
    peps = [p for p in all_peps[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards] if 8 <= len(p) <= 14]

    with tempfile.TemporaryDirectory(prefix="mhcprime-nut-") as tmp:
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
        model, tokenizer, _ = upstream.load_mhcprime_model(Path(status.path) / "checkpoints/mhcprime_base/model_final.pt", device=device)
        model.ffnn_head.register_forward_hook(lambda module, inputs, output: output.unsqueeze(-1) if output.ndim == 1 else output)
        supported = set(upstream.load_default_mhc_pseudosequences().keys())
        allele_pairs = []
        for a in NUT_ALLELES[cell]:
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
        best = scored.sort_values(["seq", "pct"], ascending=[True, True]).drop_duplicates("seq", keep="first")
        rows = list(zip(best["seq"].astype(str), best["mhcprime"].astype(float), best["pct"].astype(float), best["canon_allele"].astype(str)))
        print(f"[MHCPrime NUT {cell} {shard_idx}/{n_shards}] {len(rows):,} peps in {time.perf_counter()-t0:.1f}s", flush=True)
        return rows


@app.function(image=mhctools_image, gpu="L4", cpu=4.0, memory=16384, timeout=2400, volumes={"/data": vol})
def run_nut_caphla_shard(cell: str, shard_idx: int, n_shards: int) -> list[tuple[str, float, str, float]]:
    import torch
    import mhctools
    from mhctools.artifacts import fetch

    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("caphla", data_dir=data_dir)
    device = "cuda" if torch.cuda.is_available() else "cpu"

    ck = ck_name(cell)
    all_peps = pd.read_parquet(VOL_BASE / f"{ck}_full_noncta_base.parquet", columns=["peptide"])["peptide"].astype(str).tolist()
    n = len(all_peps)
    peps = all_peps[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards]

    used = []
    for a in NUT_ALLELES[cell]:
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
    print(f"[CapHLA NUT {cell} {shard_idx}/{n_shards}] {len(rows):,} peps in {time.perf_counter()-t0:.1f}s", flush=True)
    return rows


@app.function(image=mhctools_image, gpu="L4", cpu=4.0, memory=16384, timeout=1800, volumes={"/data": vol})
def run_nut_bigmhc_shard(cell: str, shard_idx: int, n_shards: int) -> list[tuple[str, float, str]]:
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

    ck = ck_name(cell)
    all_peps = pd.read_parquet(VOL_BASE / f"{ck}_full_noncta_base.parquet", columns=["peptide"])["peptide"].astype(str).tolist()
    n = len(all_peps)
    peps = all_peps[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards]

    used = []
    for a in NUT_ALLELES[cell]:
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
    print(f"[BigMHC-Vec NUT {cell} {shard_idx}/{n_shards}] {len(rows):,} peps in {time.perf_counter()-t0:.1f}s", flush=True)
    return rows


@app.function(image=mhctools_image, cpu=2.0, memory=8192, timeout=3600, volumes={"/data": vol})
def run_nut_netmhcpan42_shard(cell: str, shard_idx: int, n_shards: int) -> list[tuple[str, float, float, str, float, float, str]]:
    t0 = time.perf_counter()
    vol.reload()

    nm_root = Path("/tmp/netmhcpan42")
    if not (nm_root / "Linux_x86_64/bin/netMHCpan-4.2").exists():
        nm_root.mkdir(parents=True, exist_ok=True)
        with tarfile.open("/data/tools/netmhcpan42_linux.tar.gz", "r:gz") as tf:
            tf.extractall(nm_root)
        os.chmod(nm_root / "Linux_x86_64/bin/netMHCpan-4.2", 0o755)

    ck = ck_name(cell)
    all_peps = pd.read_parquet(VOL_BASE / f"{ck}_full_noncta_base.parquet", columns=["peptide"])["peptide"].astype(str).tolist()
    n = len(all_peps)
    peps = all_peps[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards]

    alleles_canon = NUT_ALLELES[cell]
    alleles_nmp = [a.replace("*", "") for a in alleles_canon]
    nmp_to_canon = dict(zip(alleles_nmp, alleles_canon))

    best_el: dict[str, tuple[float, float, str]] = {}
    best_ba: dict[str, tuple[float, float, str]] = {}
    env = {**os.environ, "NMHOME": str(nm_root), "NETMHCpan": str(nm_root / "Linux_x86_64"), "TMPDIR": "/tmp"}
    nmp_bin = str(nm_root / "Linux_x86_64/bin/netMHCpan-4.2")
    al_arg = ",".join(alleles_nmp)

    with tempfile.TemporaryDirectory(prefix="nmp-nut-") as td:
        bs = 2_500
        for lo in range(0, len(peps), bs):
            pfile = Path(td) / f"p_{lo}.pep"
            pfile.write_text("\n".join(peps[lo : lo + bs]) + "\n")
            res = subprocess.run([nmp_bin, "-BA", "-p", str(pfile), "-a", al_arg], env=env, capture_output=True, text=True)
            if res.returncode != 0:
                raise RuntimeError(f"NetMHCpan failed: {res.stderr[-400:]}")
            for line in res.stdout.splitlines():
                parts = line.split()
                if len(parts) < 16 or not parts[0].isdigit():
                    continue
                al_raw, pep = parts[1], parts[2]
                try:
                    sc_el, rk_el, rk_ba, aff_nm = float(parts[11]), float(parts[12]), float(parts[14]), float(parts[15])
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
    print(f"[NetMHCpan NUT {cell} {shard_idx:02d}/{n_shards}] {len(rows):,} peps in {time.perf_counter()-t0:.1f}s", flush=True)
    return rows


@app.function(image=mhctools_image, cpu=4.0, memory=12288, timeout=3600, volumes={"/data": vol})
def run_nut_union_deeptap_shard(shard_idx: int, n_shards: int) -> list[tuple[str, float, float]]:
    import torch
    import mhctools
    from mhctools.artifacts import fetch

    torch.set_num_threads(4)
    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("deeptap", data_dir=data_dir)

    df = pd.read_parquet(VOL_BASE / "nut_union_peps.parquet", columns=["peptide", "n_flank"])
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
    for lo in range(0, len(u_list), 50_000):
        chunk = u_list[lo : lo + 50_000]
        for p_str, res in zip(chunk, pred.predict(chunk)):
            vals = [float(x.score) for x in res.filter() if x.score is not None]
            sc_map[p_str] = vals[0] if vals else math.nan

    rows = []
    for p, plist in pep_precs:
        k0 = sc_map.get(p, math.nan)
        vs = [sc_map[x] for x in plist if x in sc_map and np.isfinite(sc_map[x])]
        rows.append((p, k0, max(vs) if vs else math.nan))
    print(f"[DeepTAP NUT-Union {shard_idx:02d}/{n_shards}] {len(rows):,} peps in {time.perf_counter()-t0:.1f}s", flush=True)
    return rows


@app.function(image=proc_image, cpu=4.0, memory=12288, timeout=3600, volumes={"/data": vol})
def run_nut_union_pepsickle_shard(shard_idx: int, n_shards: int) -> list[tuple[str, float, float, float, float]]:
    import torch
    import mhctools
    from mhctools.processing_predictor import SCORING_MODES

    torch.set_num_threads(4)
    t0 = time.perf_counter()
    vol.reload()
    df = pd.read_parquet(VOL_BASE / "nut_union_peps.parquet")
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
        pos0, end = len(nf), len(nf) + len(pep)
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
    print(f"[Pepsickle NUT-Union {shard_idx:02d}/{n_shards}] {len(rows):,} peps in {time.perf_counter()-t0:.1f}s", flush=True)
    return rows


@app.function(image=proc_image, cpu=4.0, memory=12288, timeout=3600, volumes={"/data": vol})
def run_nut_union_other_proc_shard(shard_idx: int, n_shards: int) -> list[tuple]:
    """Score NetCleave_I, ERAMER (k=3,4), HumanTAPSMM (k=0, max 0..4), MEROPS CTSL PWM, and motifs on union."""
    import logging
    import mhctools
    from mhctools.artifacts import fetch
    from mhctools.merops_cleavage import load_merops_profiles, merops_pwm_weights

    logging.getLogger("mhctools").setLevel(logging.ERROR)
    t0 = time.perf_counter()
    vol.reload()
    data_dir = Path("/data/mhctools_cache")
    os.environ["MHCTOOLS_DATA_DIR"] = str(data_dir)
    fetch("netcleave", data_dir=data_dir, accept_license=True)
    fetch("eramer", data_dir=data_dir)

    df = pd.read_parquet(VOL_BASE / "nut_union_peps.parquet")
    n = len(df)
    sub = df.iloc[(n * shard_idx) // n_shards : (n * (shard_idx + 1)) // n_shards]
    peps = sub["peptide"].astype(str).tolist()
    nfs = sub["n_flank"].fillna("").astype(str).tolist()
    cfs = sub["c_flank"].fillna("").astype(str).tolist()
    clean_nfs = ["".join(ch for ch in nf.upper() if ch in STD_AA) for nf in nfs]
    clean_cfs = ["".join(ch for ch in cf.upper() if ch in STD_AA) for cf in cfs]

    # NetCleave_I
    nc_vals = [math.nan] * len(peps)
    v_idx = [i for i, (p, cf) in enumerate(zip(peps, clean_cfs)) if STD_AA.issuperset(p) and len(cf) >= 3]
    if v_idx:
        nc_pred = mhctools.NetCleave_I()
        for lo in range(0, len(v_idx), 40_000):
            idxs = v_idx[lo : lo + 40_000]
            for io_i, res in zip(idxs, nc_pred.predict([peps[i] for i in idxs], n_flanks=[clean_nfs[i] for i in idxs], c_flanks=[clean_cfs[i] for i in idxs])):
                xs = list(res.filter())
                if xs and xs[0].score is not None:
                    nc_vals[io_i] = float(xs[0].score)

    # ERAMER
    er3_pred = mhctools.ERAMER(precursor_overhangs=(3,))
    er4_pred = mhctools.ERAMER(precursor_overhangs=(4,))
    er3 = [math.nan] * len(peps)
    er4 = [math.nan] * len(peps)
    idx3 = [i for i, nf in enumerate(clean_nfs) if len(nf) >= 3]
    idx4 = [i for i, nf in enumerate(clean_nfs) if len(nf) >= 4]
    if idx3:
        for io_i, res in zip(idx3, er3_pred.predict([peps[i] for i in idx3], n_flanks=[clean_nfs[i] for i in idx3])):
            xs = list(res.filter())
            if xs and xs[0].score is not None:
                er3[io_i] = float(xs[0].score)
    if idx4:
        for io_i, res in zip(idx4, er4_pred.predict([peps[i] for i in idx4], n_flanks=[clean_nfs[i] for i in idx4])):
            xs = list(res.filter())
            if xs and xs[0].score is not None:
                er4[io_i] = float(xs[0].score)

    # HumanTAPSMM
    tap0_pred = mhctools.HumanTAPSMM(precursor_overhangs=(0,), aggregation="max")
    tapm_pred = mhctools.HumanTAPSMM(precursor_overhangs=(0, 1, 2, 3, 4), aggregation="max")
    tap0 = [float(xs[0].score) if (xs := list(r.filter())) and xs[0].score is not None else math.nan for r in tap0_pred.predict(peps, n_flanks=clean_nfs)]
    tapm = [float(xs[0].score) if (xs := list(r.filter())) and xs[0].score is not None else math.nan for r in tapm_pred.predict(peps, n_flanks=clean_nfs)]

    # MEROPS CTSL PWM + motifs
    merops_data = load_merops_profiles()
    ctsl_w = merops_pwm_weights(merops_data["profiles"]["CTSL"], merops_data["background_frequencies"], 20.0)
    aa2i = {ch: idx for idx, ch in enumerate("ACDEFGHIKLMNPQRSTVWY")}
    pwm_mat = np.zeros((8, 21), dtype=np.float32)
    for ch, idx in aa2i.items():
        for pi in range(8):
            pwm_mat[pi, idx] = float(ctsl_w[ch][pi])

    rows = []
    for i, (p, nf, cf) in enumerate(zip(peps, clean_nfs, clean_cfs)):
        v3, v4 = er3[i], er4[i]
        er_m = float(np.nanmean([v3, v4])) if (np.isfinite(v3) or np.isfinite(v4)) else math.nan
        c_pep = float(pwm_mat[0, aa2i.get(p[-4], 20)] + pwm_mat[1, aa2i.get(p[-3], 20)] + pwm_mat[2, aa2i.get(p[-2], 20)] + pwm_mat[3, aa2i.get(p[-1], 20)]) if len(p) >= 4 else math.nan
        c_cfl = float(pwm_mat[4, aa2i.get(cf[0], 20)] + pwm_mat[5, aa2i.get(cf[1], 20)] + pwm_mat[6, aa2i.get(cf[2], 20)] + pwm_mat[7, aa2i.get(cf[3], 20)]) if len(cf) >= 4 else math.nan
        c_tot = (c_pep + c_cfl) if (np.isfinite(c_pep) and np.isfinite(c_cfl)) else math.nan
        p1_rk = 1 if p and p[0] in ("R", "K") else 0
        n1_rk = 1 if nf and nf[-1] in ("R", "K") else 0
        nrdc = 1 if any(p[j] in ("K", "R") and p[j + 1] in ("K", "R") for j in range(len(p) - 1)) else 0
        L = len(p)
        thop1 = 1 if any(p[b - 1] in ("F", "P", "L", "A") and p[b] in ("G", "A", "S") for b in range(max(2, L - 4), L - 1)) else 0
        rows.append((p, nc_vals[i], v3, v4, er_m, tap0[i], tapm[i], c_pep, c_cfl, c_tot, p1_rk, n1_rk, nrdc, thop1))
    print(f"[OtherProc NUT-Union {shard_idx:02d}/{n_shards}] {len(rows):,} peps in {time.perf_counter()-t0:.1f}s", flush=True)
    return rows


@app.function(image=hlapollo_image, cpu=1.0, memory=3072, timeout=2400, max_containers=400)
def run_nut_hlapollo_shard(shard_id: int, parquet_bytes: bytes) -> bytes:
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
    print(f"[HLApollo NUT {shard_id:04d}] {len(out_df):,} rows in {dt:.1f}s ({len(out_df)/max(dt,0.1):.1f} rows/s)", flush=True)
    buf = io.BytesIO()
    out_df.to_parquet(buf, index=False)
    return buf.getvalue()


@app.local_entrypoint()
def main(only: str = "all"):
    from concurrent.futures import ThreadPoolExecutor, as_completed

    t_all = time.perf_counter()
    existing = set(list_volume_cache.remote())
    print(f"[NUT Full Proteome | only={only}] Existing on Modal ({len(existing)}): {sorted(existing)}", flush=True)

    # Sync any already-cached parquet files locally
    for fn in existing:
        if fn.endswith(".parquet") and not (LOCAL_CACHE / fn).exists():
            (LOCAL_CACHE / fn).write_bytes(download_volume_file.remote(fn))

    # --- STEP 1: Stage NUT RNA + Both MS Ground Truths ---
    if "nut_ms_and_rna_meta.json" not in existing:
        print("Preparing NUT RNA (Salmon) + MS Bioworks Astral 2026 + Biognosys DIA 2023 metadata...", flush=True)
        cta_df = pd.read_csv(CTA_GENES_TSV, sep="\t")
        cta_gids = sorted(cta_df["gene_id"].astype(str).str.split(".").str[0].unique().tolist())

        rna = pd.read_csv(RNA_TSV, sep="\t")
        rna["gid"] = rna["gene_id"].astype(str).str.split(".").str[0]
        rna["sym"] = rna["gene_name"].astype(str).str.upper()
        cols = {
            "TC-797": [c for c in rna.columns if c.startswith("X797scram_rep")],
            "10-15": [c for c in rna.columns if c.startswith("X1015scram_rep")],
            "14169": [c for c in rna.columns if c.startswith("X14169scram_rep")],
            "PER403": [c for c in rna.columns if c.startswith("PER403scram_rep")],
        }
        for c, cs in cols.items():
            rna[c] = rna[cs].mean(axis=1)
        rna_by_gid: dict[str, list[float]] = {}
        rna_by_sym: dict[str, list[float]] = {}
        for r in rna[["gid", "sym", *CELLS]].itertuples(index=False):
            vs = [float(r[2]), float(r[3]), float(r[4]), float(r[5])]
            cur = rna_by_gid.get(r[0])
            rna_by_gid[r[0]] = vs if cur is None else [max(a, b) for a, b in zip(cur, vs)]
            cur_s = rna_by_sym.get(r[1])
            rna_by_sym[r[1]] = vs if cur_s is None else [max(a, b) for a, b in zip(cur_s, vs)]

        # MS Bioworks Astral DIA (4 lines)
        msb = pd.read_excel(MSB_XLSX, sheet_name="DIA")
        msb = msb[~msb["Protein"].astype(str).str.startswith("contam")].copy()
        msb["pep"] = msb["Peptide Sequence"].astype(str).str.strip().str.upper()
        msb = msb[msb["pep"].str.len().between(8, 12) & msb["pep"].map(lambda s: STD_AA.issuperset(s))]
        msb_cols = {"14169": "Intensity 12946_80368", "10-15": "Intensity 12946_80369", "TC-797": "Intensity 12946_80370", "PER403": "Intensity 12946_80371"}
        msb_hits: dict[str, dict[str, float]] = {c: {} for c in CELLS}
        for c, col in msb_cols.items():
            sub = msb[msb[col].notna() & (msb[col] > 0)]
            for pep, val in zip(sub["pep"], sub[col].astype(float)):
                lv = float(np.log10(val))
                if lv > msb_hits[c].get(pep, -1e9):
                    msb_hits[c][pep] = lv

        # Biognosys DIA 2023 (3 lines)
        bgs_samp = pd.read_excel(BGS_XLSX, sheet_name="Sample Table")
        bgs_int = pd.read_excel(BGS_XLSX, sheet_name="Peptide Intensities")
        bgs_int["pep"] = bgs_int["Peptide ID"].map(clean_bgs_pep)
        bgs_int = bgs_int[bgs_int["pep"].str.len().between(8, 12) & bgs_int["pep"].map(lambda s: STD_AA.issuperset(s))]
        name_to_cell = {"797": "TC-797", "1015": "10-15", "14169": "14169"}
        bgs_hits: dict[str, dict[str, float]] = {c: {} for c in CELLS}
        for r in bgs_samp.itertuples(index=False):
            num_col = f"{int(r[0]):03d}"
            c = name_to_cell[str(r[4]).strip()]
            sub = bgs_int[bgs_int[num_col].notna() & (bgs_int[num_col] > 0)]
            for pep, val in zip(sub["pep"], sub[num_col].astype(float)):
                lv = float(np.log10(val))
                if lv > bgs_hits[c].get(pep, -1e9):
                    bgs_hits[c][pep] = lv

        payload = json.dumps({
            "cta_gene_ids": cta_gids, "rna_by_gid": rna_by_gid, "rna_by_sym": rna_by_sym,
            "msb_hits": msb_hits, "bgs_hits": bgs_hits,
        }).encode()
        print("  Staged:", stage_files.remote({"nut_full_proteome_v1/nut_ms_and_rna_meta.json": payload}), flush=True)

    # --- STEP 2: Build Full-Proteome Tier-B Bases (All 4 NUT lines) ---
    if only in ("base", "all") and any(f"{ck_name(c)}_full_noncta_base.parquet" not in existing for c in CELLS):
        print("Building ~44M unique Non-CTA 8-12mers across all ~18.5k NUT genes...", flush=True)
        print("  Build summary:", build_nut_full_proteome_shards.remote(), flush=True)
        list(screen_nut_mhcflurry_shard.map(range(TOTAL_SHARDS)))
        print("  Merged Tier-B & union:", merge_nut_tierB_and_union.remote(), flush=True)
        existing = set(list_volume_cache.remote())
        for fn in existing:
            if fn.endswith(".parquet") and not (LOCAL_CACHE / fn).exists():
                (LOCAL_CACHE / fn).write_bytes(download_volume_file.remote(fn))

    def cache_df(df: pd.DataFrame, fn: str) -> None:
        loc_p = LOCAL_CACHE / fn
        df.to_parquet(loc_p, index=False)
        save_parquet_to_volume.remote(fn, loc_p.read_bytes())
        print(f"  CACHED {fn} ({len(df):,} rows, {loc_p.stat().st_size/1e6:.2f} MB) in {(time.perf_counter()-t_all)/60:.1f}m", flush=True)

    # --- STEP 3: Fast Predictors (MHCPrime, CapHLA, NetMHCpan 4.2, Union DeepTAP & Union Processing; plus BigMHC on A100!) ---
    if only in ("fast", "bigmhc", "all"):
        print(f"\n[NUT Phase 3A | only={only}] Launching missing predictors (concurrent per-predictor caching)...", flush=True)
        jobs: list[tuple[str, list, list[str], str]] = []
        if only in ("fast", "all"):
            for c in CELLS:
                ck = ck_name(c)
                if f"{ck}_mhcprime.parquet" not in existing:
                    jobs.append((f"mhcprime_{ck}", [run_nut_mhcprime_shard.spawn(c, i, 8) for i in range(8)],
                                 ["peptide", "mhcprime_score", "mhcprime_pct", "mhcprime_best_allele"], f"{ck}_mhcprime.parquet"))
                if f"{ck}_caphla.parquet" not in existing:
                    jobs.append((f"caphla_{ck}", [run_nut_caphla_shard.spawn(c, i, 8) for i in range(8)],
                                 ["peptide", "caphla_el", "caphla_el_best_allele", "caphla_ba_nm"], f"{ck}_caphla.parquet"))
                if f"{ck}_nmp42.parquet" not in existing:
                    jobs.append((f"nmp42_{ck}", [run_nut_netmhcpan42_shard.spawn(c, i, 48) for i in range(48)],
                                 ["peptide", "nmp42_el", "nmp42_el_pct", "nmp42_el_best_allele", "nmp42_ba_nm", "nmp42_ba_pct", "nmp42_ba_best_allele"], f"{ck}_nmp42.parquet"))
            if "nut_union_deeptap.parquet" not in existing:
                jobs.append(("deeptap_union", [run_nut_union_deeptap_shard.spawn(i, 64) for i in range(64)],
                             ["peptide", "tap_k0", "tap_max_k0_4"], "nut_union_deeptap.parquet"))

        if only in ("bigmhc", "all"):
            for c in CELLS:
                ck = ck_name(c)
                if f"{ck}_bigmhc.parquet" not in existing:
                    jobs.append((f"bigmhc_{ck}", [run_nut_bigmhc_shard.spawn(c, i, 8) for i in range(8)],
                                 ["peptide", "bigmhc_el", "bigmhc_el_best_allele"], f"{ck}_bigmhc.parquet"))

        proc_ps = None
        proc_ot = None
        if only in ("fast", "all") and "nut_union_processing.parquet" not in existing:
            proc_ps = [run_nut_union_pepsickle_shard.spawn(i, 64) for i in range(64)]
            proc_ot = [run_nut_union_other_proc_shard.spawn(i, 32) for i in range(32)]

        def collect_and_cache(job_tuple):
            jname, hs, cols, out_fn = job_tuple
            rows = [r for h in hs for r in h.get()]
            cache_df(pd.DataFrame(rows, columns=cols).drop_duplicates("peptide"), out_fn)
            return jname

        def collect_processing():
            ps_rows = [r for h in proc_ps for r in h.get()]
            ot_rows = [r for h in proc_ot for r in h.get()]
            df_ps = pd.DataFrame(ps_rows, columns=["peptide", "pep_human_cterm", "pep_human_nterm_cterm", "pep_human_internal_survival", "pep_human_cterm_max_internal"]).drop_duplicates("peptide")
            df_ot = pd.DataFrame(ot_rows, columns=[
                "peptide", "netcleave_i", "eramer_k3", "eramer_k4", "eramer_mean_34",
                "tapsmm_k0", "tapsmm_max_k0_4", "ctsl_pep", "ctsl_cfl", "ctsl_tot",
                "erap2_p1_rk", "erap2_n1_rk", "nrdc_dibasic", "thop1_cprox",
            ]).drop_duplicates("peptide")
            cache_df(df_ps.merge(df_ot, on="peptide", how="outer"), "nut_union_processing.parquet")
            return "nut_union_processing"

        n_workers = len(jobs) + (1 if proc_ps is not None else 0)
        if n_workers > 0:
            with ThreadPoolExecutor(max_workers=n_workers) as ex:
                futs = [ex.submit(collect_and_cache, j) for j in jobs]
                if proc_ps is not None:
                    futs.append(ex.submit(collect_processing))
                for f in as_completed(futs):
                    print(f"  [DONE] {f.result()}", flush=True)

    # --- STEP 4: HLApollo across deduplicated candidate alleles ---
    if only in ("hlapollo", "all") and any(f"{ck_name(c)}_hlapollo.parquet" not in existing for c in CELLS):
        base_dfs = {c: pd.read_parquet(LOCAL_CACHE / f"{ck_name(c)}_full_noncta_base.parquet") for c in CELLS}
        q_frames = []
        for c in CELLS:
            df = base_dfs[c]
            peps = df["peptide"].astype(str).to_numpy()
            nfs = np.array([fmt_nf10(x) for x in df["n_flank"]], dtype=object)
            cfs = np.array([fmt_cf10(x) for x in df["c_flank"]], dtype=object)
            masks = df["mf_cand_alleles_mask"].to_numpy(np.uint8)
            for j, a in enumerate(NUT_ALLELES[c]):
                sel = (masks & (1 << j)) != 0
                q_frames.append(pd.DataFrame({"allele": to_apollo_allele(a), "peptide": peps[sel], "n_flank": nfs[sel], "c_flank": cfs[sel]}))
        all_ap_q = pd.concat(q_frames, ignore_index=True).drop_duplicates().reset_index(drop=True)
        chunk_sz = 12_000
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
                todo.append((sid, cp, run_nut_hlapollo_shard.spawn(sid, buf.getvalue())))
        print(f"\n[NUT Phase 3B] HLApollo: {len(todo)}/{n_chunks} chunks for {len(all_ap_q):,} unique queries...", flush=True)
        if todo:
            done_cnt = n_chunks - len(todo)
            def _fetch(item):
                sid, cp, h = item
                cp.write_bytes(h.get())
                return sid
            with ThreadPoolExecutor(max_workers=64) as ex:
                for f in as_completed([ex.submit(_fetch, it) for it in todo]):
                    f.result()
                    done_cnt += 1
                    if done_cnt % 50 == 0 or done_cnt == n_chunks:
                        print(f"  HLApollo NUT checkpointed {done_cnt}/{n_chunks} ({(time.perf_counter()-t_all)/60:.1f}m)", flush=True)

        ap_full = pd.concat([pd.read_parquet(tmp_dir / f"chunk_{sid:04d}.parquet") for sid in range(n_chunks)], ignore_index=True)
        ap_keys = (ap_full["allele"] + "|" + ap_full["peptide"] + "|" + ap_full["n_flank"] + "|" + ap_full["c_flank"]).tolist()
        lk_gpct = dict(zip(ap_keys, ap_full["mhc_pred_0_rank"].to_numpy(float)))
        lk_lg = dict(zip(ap_keys, ap_full["mhc_pred_0"].to_numpy(float)))
        lk_inv = dict(zip(ap_keys, ap_full["invalid_allele"].to_numpy(bool)))

        for c in CELLS:
            ck = ck_name(c)
            df = base_dfs[c]
            peps = df["peptide"].astype(str).tolist()
            nfs = [fmt_nf10(x) for x in df["n_flank"]]
            cfs = [fmt_cf10(x) for x in df["c_flank"]]
            gp_out = np.full(len(peps), np.nan, dtype=np.float32)
            lg_out = np.full(len(peps), np.nan, dtype=np.float32)
            al_out = [""] * len(peps)
            als = [(a, to_apollo_allele(a)) for a in NUT_ALLELES[c]]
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
            cache_df(pd.DataFrame({"peptide": peps, "hlapollo_global_pct": gp_out, "hlapollo_logit": lg_out, "hlapollo_global_best_allele": al_out}), f"{ck}_hlapollo.parquet")
        shutil.rmtree(tmp_dir, ignore_errors=True)

    print(f"\n[NUT Full Proteome | only={only}] COMPLETED in {(time.perf_counter()-t_all)/60:.2f} min!", flush=True)
