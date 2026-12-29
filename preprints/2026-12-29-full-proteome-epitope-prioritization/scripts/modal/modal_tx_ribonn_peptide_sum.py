"""Modal GPU app: True per-transcript RiboNN-weighted peptide summing benchmark!

Scores EVERY expressed Ensembl 115 coding transcript (alternative 5' UTR isoforms + paralogs,
~65k-85k transcripts) on 4 parallel Modal L4 GPUs using pretrained human RiboNN, then computes:
    Translated_Flux(p) = sum_{t: p in ORF(t)} TPM(t) * 2^(alpha * RiboNN_TE(t))
comparing head-to-head against:
  1. Raw Gene TPM (max & paralog sum)
  2. Plain Coding-Transcript Sum: sum_t TPM(t)
  3. Canonical-TE Approximation: (sum_t TPM(t)) * 2^(alpha * RiboNN_TE(primary_canon_tx))
  4. TRUE Isoform-Resolved RiboNN-Weighted Peptide Sum: sum_t [TPM(t) * 2^(alpha * RiboNN_TE(t))]
across all 1.66M whole-proteome MHC Tier-B binders (including divergent-5'-UTR multi-isoform genes
and paralog-shared peptides) and downloads per-transcript RiboNN scores locally for CTA benchmarking!
"""
from __future__ import annotations

import math
import time
from collections import defaultdict
from pathlib import Path

import modal

APP_NAME = "ribonn-tx-peptide-sum"
VOL_NAME = "proteome-abundance-bench"

app = modal.App(APP_NAME)
vol = modal.Volume.from_name(VOL_NAME, create_if_missing=True)

# Reuse identical image spec as modal_ribonn_te.py so Modal hits its cached image in ~2s!
ribonn_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("git", "wget", "unzip")
    .pip_install(
        "torch",
        "pytorch-lightning",
        "torchmetrics",
        "numpy",
        "pandas",
        "pyarrow",
        "scipy",
        "scikit-learn",
        "pyyaml",
        "mlflow",
    )
    .run_commands(
        "git clone https://github.com/Sanofi-Public/RiboNN.git /opt/RiboNN",
        "mkdir -p /opt/RiboNN/models /tmp/rib && wget -q -O /tmp/rib/weights.zip 'https://zenodo.org/records/17258709/files/weights.zip?download=1' && unzip -q /tmp/rib/weights.zip -d /opt/RiboNN/models/ && rm -rf /tmp/rib",
    )
)


@app.function(image=ribonn_image, gpu="L4", cpu=4.0, memory=32768, timeout=1200, volumes={"/data": vol})
def score_ribonn_tx_shard(shard_idx: int, n_shards: int, top_k_per_fold: int = 2) -> list[dict]:
    """Score one shard of expressed coding transcripts with pretrained human RiboNN on L4 GPU."""
    import os
    import re
    import sys

    import numpy as np
    import pandas as pd
    import torch

    t0 = time.perf_counter()
    vol.reload()
    os.chdir("/opt/RiboNN")
    sys.path.insert(0, "/opt/RiboNN")

    from src.data import RiboNNDataModule
    from src.model import RiboNN
    from src.utils.helpers import extract_config

    tx_df = pd.read_parquet("/data/expressed_coding_txs_full.parquet", columns=["tid", "utr5_seq", "cds_seq", "utr3_seq"])
    n = len(tx_df)
    start = (n * shard_idx) // n_shards
    end = (n * (shard_idx + 1)) // n_shards
    sub = tx_df.iloc[start:end].reset_index(drop=True)

    MAX_U5 = 1381
    MAX_CDS_U3 = 11937

    def clean_dna(s: str) -> str:
        s = (s or "").upper().replace("U", "T")
        return re.sub(r"[^ACGT]", "A", s)

    rows = []
    for r in sub.itertuples(index=False):
        cds = clean_dna(r.cds_seq)
        if len(cds) < 12:
            continue
        if len(cds) % 3 != 0:
            cds = cds[: (len(cds) // 3) * 3]
        if cds[-3:] not in ("TAA", "TAG", "TGA"):
            cds = cds + "TAA"
        u5 = clean_dna(r.utr5_seq)
        u3 = clean_dna(r.utr3_seq)
        if len(u5) > MAX_U5:
            u5 = u5[-MAX_U5:]
        if len(cds) > MAX_CDS_U3:
            cds = cds[: ((MAX_CDS_U3 // 3) - 1) * 3] + "TAA"
            u3 = ""
        elif len(cds) + len(u3) > MAX_CDS_U3:
            u3 = u3[: MAX_CDS_U3 - len(cds)]
        tx_seq = u5 + cds + u3
        rows.append({
            "tx_id": r.tid,
            "tx_sequence": tx_seq,
            "utr5_size": len(u5),
            "cds_size": len(cds),
            "tx_size": len(tx_seq),
        })

    if not rows:
        return []
    in_df = pd.DataFrame(rows)
    in_path = f"/tmp/ribonn_tx_shard_{shard_idx}.tsv"
    in_df.to_csv(in_path, sep="\t", index=False)

    run_df = pd.read_csv("/opt/RiboNN/models/human/runs.csv")
    config = extract_config(run_df, run_df.run_id[0])
    config["species"] = "human"
    config["max_utr5_len"] = MAX_U5
    config["max_cds_utr3_len"] = MAX_CDS_U3
    config["tx_info_path"] = in_path
    config["num_workers"] = 4
    config["test_batch_size"] = 256
    config["remove_extreme_txs"] = False
    config["target_column_pattern"] = None

    dm = RiboNNDataModule(config)
    loader = dm.predict_dataloader()
    all_batches = [b for b in loader]

    te_names = (
        "TE_108T,TE_12T,TE_A2780,TE_A549,TE_BJ,TE_BRx.142,TE_C643,TE_CRL.1634,TE_Calu.3,"
        "TE_Cybrid_Cells,TE_H1.hESC,TE_H1933,TE_H9.hESC,TE_HAP.1,TE_HCC_tumor,TE_HCC_adjancent_normal,"
        "TE_HCT116,TE_HEK293,TE_HEK293T,TE_HMECs,TE_HSB2,TE_HSPCs,TE_HeLa,TE_HeLa_S3,TE_HepG2,"
        "TE_Huh.7.5,TE_Huh7,TE_K562,TE_Kidney_normal_tissue,TE_LCL,TE_LuCaP.PDX,TE_MCF10A,"
        "TE_MCF10A.ER.Src,TE_MCF7,TE_MD55A3,TE_MDA.MB.231,TE_MM1.S,TE_MOLM.13,TE_Molt.3,TE_Mutu,"
        "TE_OSCC,TE_PANC1,TE_PATU.8902,TE_PC3,TE_PC9,TE_Primary_CD4._T.cells,"
        "TE_Primary_human_bronchial_epithelial_cells,TE_RD.CCL.136,TE_RPE.1,TE_SH.SY5Y,TE_SUM159PT,"
        "TE_SW480TetOnAPC,TE_T47D,TE_THP.1,TE_U.251,TE_U.343,TE_U2392,TE_U2OS,TE_Vero_6,TE_WI38,"
        "TE_WM902B,TE_WTC.11,TE_ZR75.1,TE_cardiac_fibroblasts,TE_ccRCC,TE_early_neurons,TE_fibroblast,"
        "TE_hESC,TE_human_brain_tumor,TE_iPSC.differentiated_dopamine_neurons,TE_megakaryocytes,"
        "TE_muscle_tissue,TE_neuronal_precursor_cells,TE_neurons,TE_normal_brain_tissue,"
        "TE_normal_prostate,TE_primary_macrophages,TE_skeletal_muscle"
    ).split(",")
    mel_idx = [i for i, c in enumerate(te_names) if c in ("TE_WM902B", "TE_MD55A3", "TE_108T", "TE_12T")]
    brca_idx = [i for i, c in enumerate(te_names) if c in ("TE_MDA.MB.231", "TE_SUM159PT", "TE_MCF7", "TE_T47D", "TE_ZR75.1")]

    selected_runs = []
    for tf in np.sort(run_df["params.test_fold"].unique()):
        s = run_df[run_df["params.test_fold"].astype(str) == str(tf)].sort_values("metrics.val_r2", ascending=False).head(top_k_per_fold)
        selected_runs.extend(s["run_id"].tolist())

    device = torch.device("cuda:0")
    acc = None
    with torch.no_grad(), torch.cuda.amp.autocast(dtype=torch.float16):
        for run_id in selected_runs:
            m = RiboNN(**config)
            sd = torch.load(f"/opt/RiboNN/models/human/{run_id}/state_dict.pth", map_location="cpu", weights_only=False)
            m.load_state_dict(sd)
            m.to(device).eval()
            arr = np.concatenate([m(b.to(device, non_blocking=True)).float().cpu().numpy() for b in all_batches], axis=0)
            acc = arr.astype(np.float64) if acc is None else (acc + arr)
    mean_pred = (acc / len(selected_runs)).astype(np.float32)

    tids_out = dm.df["tx_id"].tolist()
    mean_te = mean_pred.mean(axis=1)
    mel_te = mean_pred[:, mel_idx].mean(axis=1)
    brca_te = mean_pred[:, brca_idx].mean(axis=1)
    print(f"[Shard {shard_idx}/{n_shards}] Scored {len(tids_out):,} coding txs across {len(selected_runs)} models in {time.perf_counter()-t0:.1f}s", flush=True)
    return [
        {"tid": tids_out[i], "tx_ribonn_mean_te": float(mean_te[i]), "tx_ribonn_mel_te": float(mel_te[i]), "tx_ribonn_brca_te": float(brca_te[i])}
        for i in range(len(tids_out))
    ]


@app.function(image=ribonn_image, cpu=8.0, memory=32768, timeout=900, volumes={"/data": vol})
def evaluate_true_peptide_level_ribonn_sum() -> str:
    """Compute exact per-transcript RiboNN-weighted peptide synthesis sums across 1.66M MHC Tier-B binders."""
    import numpy as np
    import pandas as pd
    from scipy.stats import spearmanr
    from sklearn.metrics import average_precision_score, roc_auc_score

    t0 = time.perf_counter()
    vol.reload()
    tx_df = pd.read_parquet("/data/expressed_coding_txs_with_ribonn.parquet")
    bdf = pd.read_parquet("/data/tierB_3000g_mhcflurry_all.parquet")
    gdf = pd.read_parquet("/data/genes_19745_enriched.parquet")
    canon_te = pd.read_parquet("/data/ribonn_human_19745_te.parquet")[["gene_id", "ribonn_mean_te", "ribonn_melanoma_te", "ribonn_breast_te"]]
    gdf = gdf.merge(canon_te, on="gene_id", how="left")

    lines: list[str] = []
    def log(msg: str) -> None:
        print(msg, flush=True)
        lines.append(msg)

    # Quantify intra-gene isoform TE divergence across expressed multi-isoform genes!
    hcc_ex = tx_df[tx_df["hcc_tx_tpm"] >= 0.25].dropna(subset=["tx_ribonn_mean_te"])
    g_spread = hcc_ex.groupby("gene_id")["tx_ribonn_mean_te"].agg(["count", "min", "max", "std"])
    multi_g = g_spread[g_spread["count"] >= 2].copy()
    multi_g["range"] = multi_g["max"] - multi_g["min"]
    div_gids = set(multi_g[multi_g["range"] >= 0.50].index)
    div_gidxs = set(gdf.index[gdf["gene_id"].isin(div_gids)])

    log("=== TRUE PER-TRANSCRIPT RIBONN-WEIGHTED PEPTIDE SUMMING BENCHMARK ===")
    log(f"Scored {len(tx_df):,} expressed/canonical/CTA coding transcripts ({tx_df['tx_ribonn_mean_te'].notna().sum():,} with exact UTR5/CDS/UTR3 RiboNN TE)")
    log(f"Multi-isoform expressed genes (HCC >=2 coding txs >=0.25 TPM): {len(multi_g):,} | median TE range={multi_g['range'].median():.3f}, >=0.50 log2 (1.4x+)={len(div_gids):,} ({100*len(div_gids)/max(len(multi_g),1):.1f}%), >=1.0 log2 (2x+)={int((multi_g['range']>=1.0).sum()):,}")

    # Build peptide lookup sets for ALL 1.13M Tier-B binders
    eval_by_len: dict[int, set[str]] = defaultdict(set)
    for p in bdf["peptide"]:
        eval_by_len[len(p)].add(p)

    # Fill missing per-tx TE with canonical gene TE (or 0.0)
    canon_te_map = dict(zip(gdf["gene_id"], gdf["ribonn_mean_te"].fillna(0.0)))
    tx_df["te_m"] = tx_df["tx_ribonn_mean_te"].fillna(tx_df["gene_id"].map(canon_te_map)).fillna(0.0).to_numpy(dtype=np.float64)
    tx_df["te_mel"] = tx_df["tx_ribonn_mel_te"].fillna(tx_df["te_m"]).to_numpy(dtype=np.float64)
    tx_df["te_brca"] = tx_df["tx_ribonn_brca_te"].fillna(tx_df["te_m"]).to_numpy(dtype=np.float64)

    # Aggregate transcripts sharing identical prot_seq by summing their raw TPM AND RiboNN-weighted fluxes!
    # NOTE: two transcripts of the SAME protein with DIFFERENT 5' UTRs keep their OWN distinct 2^(alpha*TE(t)) BEFORE summing!
    seq_agg: dict[str, list[float]] = {}
    # slots: [0]=h_raw, [1]=h_te05, [2]=h_te10, [3]=h_te15, [4]=h_brca10, [5]=k_raw, [6]=k_te05, [7]=k_te10, [8]=k_mel10
    for r in tx_df.itertuples(index=False):
        ht = float(r.hcc_tx_tpm)
        kt = float(r.colo_kinnex_tx_tpm)
        if ht <= 0.0 and kt <= 0.0:
            continue
        te_m = float(r.te_m)
        w05 = 2.0 ** (0.5 * te_m)
        w10 = 2.0 ** (1.0 * te_m)
        w15 = 2.0 ** (1.5 * te_m)
        wb10 = 2.0 ** (1.0 * float(r.te_brca))
        wm10 = 2.0 ** (1.0 * float(r.te_mel))
        cur = seq_agg.get(r.prot_seq)
        if cur is None:
            seq_agg[r.prot_seq] = [ht, ht * w05, ht * w10, ht * w15, ht * wb10, kt, kt * w05, kt * w10, kt * wm10]
        else:
            cur[0] += ht; cur[1] += ht * w05; cur[2] += ht * w10; cur[3] += ht * w15; cur[4] += ht * wb10
            cur[5] += kt; cur[6] += kt * w05; cur[7] += kt * w10; cur[8] += kt * wm10

    # Scan deduplicated expressed protein sequences ONCE to compute EXACT peptide-level sums!
    p_h_raw = defaultdict(float); p_h_05 = defaultdict(float); p_h_10 = defaultdict(float); p_h_15 = defaultdict(float); p_h_br = defaultdict(float)
    p_k_raw = defaultdict(float); p_k_05 = defaultdict(float); p_k_10 = defaultdict(float); p_k_ml = defaultdict(float)
    for seq, vals in seq_agg.items():
        n = len(seq)
        for L, pset in eval_by_len.items():
            if L > n:
                continue
            seen = set()
            for i in range(n - L + 1):
                sub = seq[i : i + L]
                if sub in pset and sub not in seen:
                    seen.add(sub)
                    if vals[0] > 0.0:
                        p_h_raw[sub] += vals[0]; p_h_05[sub] += vals[1]; p_h_10[sub] += vals[2]; p_h_15[sub] += vals[3]; p_h_br[sub] += vals[4]
                    if vals[5] > 0.0:
                        p_k_raw[sub] += vals[5]; p_k_05[sub] += vals[6]; p_k_10[sub] += vals[7]; p_k_ml[sub] += vals[8]

    peps = bdf["peptide"].tolist()
    bdf["h_tx_raw"] = np.array([p_h_raw.get(p, 0.0) for p in peps], dtype=np.float32)
    bdf["h_tx_te05"] = np.array([p_h_05.get(p, 0.0) for p in peps], dtype=np.float32)
    bdf["h_tx_te10"] = np.array([p_h_10.get(p, 0.0) for p in peps], dtype=np.float32)
    bdf["h_tx_te15"] = np.array([p_h_15.get(p, 0.0) for p in peps], dtype=np.float32)
    bdf["h_tx_brca10"] = np.array([p_h_br.get(p, 0.0) for p in peps], dtype=np.float32)
    bdf["k_tx_raw"] = np.array([p_k_raw.get(p, 0.0) for p in peps], dtype=np.float32)
    bdf["k_tx_te05"] = np.array([p_k_05.get(p, 0.0) for p in peps], dtype=np.float32)
    bdf["k_tx_te10"] = np.array([p_k_10.get(p, 0.0) for p in peps], dtype=np.float32)
    bdf["k_tx_mel10"] = np.array([p_k_ml.get(p, 0.0) for p in peps], dtype=np.float32)
    bdf["canon_te"] = gdf["ribonn_mean_te"].fillna(0.0).to_numpy(dtype=np.float32)[bdf["primary_gidx"].to_numpy()]
    bdf["in_div_utr_gene"] = bdf["primary_gidx"].isin(div_gidxs).astype(np.int8)

    def _neg_log10_r(r):
        return -np.log10(np.clip(np.asarray(r, dtype=float), 0.01, 100.0))

    def _z(x):
        a = np.asarray(x, dtype=float)
        mu, sd = float(np.nanmean(a)), float(np.nanstd(a))
        return np.where(np.isfinite(a), (a - mu) / max(sd, 1e-8), 0.0)

    # Evaluate on HCC1395 (kallisto full transcript resolution!) AND COLO829 (PacBio Kinnex full transcript resolution!)
    dh = bdf[((bdf["hcc_mf_pres_pct"] <= 2.0) | (bdf["hcc_mf_aff_pct"] <= 2.0) | (bdf["is_ms_hcc"] == 1)) & ((bdf["hcc_gene_tpm_max"] >= 0.25) | (bdf["is_ms_hcc"] == 1))].copy()
    dc = bdf[((bdf["colo_mf_pres_pct"] <= 2.0) | (bdf["colo_mf_aff_pct"] <= 2.0) | (bdf["is_ms_colo"] == 1)) & ((bdf["colo_gene_tpm_max"] >= 0.25) | (bdf["k_tx_raw"] >= 0.25) | (bdf["is_ms_colo"] == 1))].copy()

    mh = _z(_neg_log10_r(dh["hcc_mf_pres_pct"]))
    yh = dh["is_ms_hcc"].to_numpy(dtype=int)
    div_h = (dh["in_div_utr_gene"] == 1).to_numpy()
    par_h = (dh["n_genes"] >= 2).to_numpy()

    log(f"\n--- HCC1395 (N={len(dh):,}, MS+={int(yh.sum()):,} | Divergent-5'UTR genes: {int(div_h.sum()):,} [{int(yh[div_h].sum())} MS+] | Paralogs >=2g: {int(par_h.sum()):,}) ---")
    for lbl, r_arr in [
        ("1. Gene TPM (max) [baseline]", np.log2(1.0 + dh["hcc_gene_tpm_max"].to_numpy(dtype=float))),
        ("2. Coding-Tx SUM: sum_t TPM(t)", np.log2(1.0 + dh["h_tx_raw"].to_numpy(dtype=float))),
        ("3. Canonical-TE approx: (sum_t TPM) * 2^(1.0*TE_canon)", np.log2(1.0 + dh["h_tx_raw"].to_numpy(dtype=float) * np.power(2.0, dh["canon_te"].to_numpy(dtype=float)))),
        ("4. TRUE Per-Tx SUM (alpha=0.5): sum_t [TPM * 2^(0.5*TE_t)]", np.log2(1.0 + dh["h_tx_te05"].to_numpy(dtype=float))),
        ("5. TRUE Per-Tx SUM (alpha=1.0): sum_t [TPM * 2^(1.0*TE_t)]", np.log2(1.0 + dh["h_tx_te10"].to_numpy(dtype=float))),
        ("6. TRUE Per-Tx SUM (alpha=1.5): sum_t [TPM * 2^(1.5*TE_t)]", np.log2(1.0 + dh["h_tx_te15"].to_numpy(dtype=float))),
        ("7. TRUE Per-Tx SUM (breast TE): sum_t [TPM * 2^(1.0*TE_br)]", np.log2(1.0 + dh["h_tx_brca10"].to_numpy(dtype=float))),
    ]:
        sc = 0.65 * mh + 0.35 * _z(r_arr)
        log(
            f"  {lbl:60s} | RNA AUC={roc_auc_score(yh, r_arr):.4f} | +MHC AUC={roc_auc_score(yh, sc):.4f} | +MHC AP={average_precision_score(yh, sc):.4f} "
            f"| Div5UTR RNA={roc_auc_score(yh[div_h], r_arr[div_h]):.4f} AP={average_precision_score(yh[div_h], sc[div_h]):.4f} "
            f"| Par>=2g AP={average_precision_score(yh[par_h], sc[par_h]):.4f}"
        )

    mc = _z(_neg_log10_r(dc["colo_mf_pres_pct"]))
    yc = dc["is_ms_colo"].to_numpy(dtype=int)
    par_c = (dc["n_genes"] >= 2).to_numpy()
    star_log = np.log2(1.0 + dc["colo_gene_tpm_max"].to_numpy(dtype=float))
    star_te_log = np.log2(1.0 + dc["colo_gene_tpm_max"].to_numpy(dtype=float) * np.power(2.0, dc["canon_te"].to_numpy(dtype=float)))

    log(f"\n--- COLO829 PacBio Kinnex Full-Length Transcripts (N={len(dc):,}, MS+={int(yc.sum()):,} | Paralogs >=2g: {int(par_c.sum()):,}) ---")
    for lbl, r_arr in [
        ("1. STAR Gene TPM (max) [baseline]", star_log),
        ("2. Kinnex Coding-Tx SUM: sum_t FL_TPM(t)", np.log2(1.0 + dc["k_tx_raw"].to_numpy(dtype=float))),
        ("3. Kinnex Canonical-TE approx: (sum_t FL_TPM) * 2^(TE_canon)", np.log2(1.0 + dc["k_tx_raw"].to_numpy(dtype=float) * np.power(2.0, dc["canon_te"].to_numpy(dtype=float)))),
        ("4. Kinnex TRUE Per-Tx SUM (alpha=0.5): sum_t [FL_TPM*2^0.5TE]", np.log2(1.0 + dc["k_tx_te05"].to_numpy(dtype=float))),
        ("5. Kinnex TRUE Per-Tx SUM (alpha=1.0): sum_t [FL_TPM*2^1.0TE]", np.log2(1.0 + dc["k_tx_te10"].to_numpy(dtype=float))),
        ("6. Kinnex TRUE Per-Tx SUM (mel TE):    sum_t [FL_TPM*2^TE_ml]", np.log2(1.0 + dc["k_tx_mel10"].to_numpy(dtype=float))),
        ("7. 50/50 Blend: STAR Gene + Kinnex Coding SUM (plain)", 0.5 * _z(star_log) + 0.5 * _z(np.log2(1.0 + dc["k_tx_raw"].to_numpy(dtype=float)))),
        ("8. 50/50 Blend: STAR*2^TE + Kinnex TRUE Per-Tx SUM (alpha=1)", 0.5 * _z(star_te_log) + 0.5 * _z(np.log2(1.0 + dc["k_tx_te10"].to_numpy(dtype=float)))),
    ]:
        sc = 0.65 * mc + 0.35 * _z(r_arr)
        log(
            f"  {lbl:60s} | RNA AUC={roc_auc_score(yc, r_arr):.4f} | +MHC AUC={roc_auc_score(yc, sc):.4f} | +MHC AP={average_precision_score(yc, sc):.4f} "
            f"| Par>=2g AP={average_precision_score(yc[par_c], sc[par_c]):.4f}"
        )

    log(f"\nCompleted per-transcript RiboNN peptide-level summing analysis in {time.perf_counter()-t0:.1f}s!")
    summary = "\n".join(lines)
    Path("/data/ribonn_tx_peptide_sum_summary.txt").write_text(summary)
    vol.commit()
    return summary


@app.local_entrypoint()
def main(n_gpu_shards: int = 4, top_k_per_fold: int = 2):
    import pandas as pd

    t0 = time.perf_counter()
    local_in = Path("/Users/iskander/.gemini/antigravity-cli/brain/1ffbd476-1cb1-41af-8df4-fd509f6c08be/scratch/proteome_abundance_data/modal_inputs")
    local_out = Path("/Users/iskander/.gemini/antigravity-cli/brain/1ffbd476-1cb1-41af-8df4-fd509f6c08be/scratch/proteome_abundance_data/modal_results")
    local_out.mkdir(parents=True, exist_ok=True)

    print("1. Uploading expressed/canonical/CTA Ensembl 115 coding transcripts to Modal volume...", flush=True)
    with vol.batch_upload(force=True) as batch:
        batch.put_file(str(local_in / "expressed_coding_txs_full.parquet"), "/expressed_coding_txs_full.parquet")

    print(f"2. Launching {n_gpu_shards} Modal L4 GPUs to score every expressed coding transcript with RiboNN...", flush=True)
    futs = [score_ribonn_tx_shard.spawn(i, n_gpu_shards, top_k_per_fold) for i in range(n_gpu_shards)]
    rows = []
    for f in futs:
        rows.extend(f.get())
    score_df = pd.DataFrame(rows)
    print(f"   Scored {len(score_df):,} individual coding transcripts in {time.perf_counter()-t0:.1f}s!", flush=True)

    tx_df = pd.read_parquet(local_in / "expressed_coding_txs_full.parquet", columns=["tid", "gene_id", "gidx", "is_canon", "is_cta", "prot_seq", "hcc_tx_tpm", "colo_kinnex_tx_tpm"])
    merged = tx_df.merge(score_df, on="tid", how="left")
    local_tx_out = local_out / "expressed_coding_txs_with_ribonn.parquet"
    merged.to_parquet(local_tx_out, index=False)
    with vol.batch_upload(force=True) as batch:
        batch.put_file(str(local_tx_out), "/expressed_coding_txs_with_ribonn.parquet")

    print("3. Computing true per-transcript RiboNN-weighted peptide synthesis sums on Modal...", flush=True)
    summary = evaluate_true_peptide_level_ribonn_sum.remote()
    (local_out / "ribonn_tx_peptide_sum_summary.txt").write_text(summary)
    print("\n" + summary, flush=True)
    print(f"\nTotal wall time: {time.perf_counter()-t0:.1f}s!", flush=True)
