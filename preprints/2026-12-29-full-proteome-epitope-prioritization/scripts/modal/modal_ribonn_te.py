"""Modal GPU app: Run pretrained RiboNN (Zheng et al., Nature Biotechnology 2026) across all
19,745 Ensembl 115 human canonical transcripts to predict Translation Efficiency (proteins
translated per mRNA across 78 human cell types + pan-human mean + melanoma/breast cancer lines),
and benchmark `TPM * 2^(alpha * RiboNN_TE)` directly on top of MHCflurry 2.5.45 across our
1.66M MHC-matched Tier-B proteome binders!
"""
from __future__ import annotations

import math
import time
from pathlib import Path

import modal

APP_NAME = "ribonn-proteome-te"
VOL_NAME = "proteome-abundance-bench"

app = modal.App(APP_NAME)
vol = modal.Volume.from_name(VOL_NAME, create_if_missing=True)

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
def run_ribonn_and_benchmark(top_k_per_fold: int = 3) -> str:
    """Predict RiboNN human TE (78 cell types) for all 19,745 genes and benchmark on top of MHCflurry."""
    import os
    import re
    import sys

    import numpy as np
    import pandas as pd
    import torch
    from scipy.stats import pearsonr, spearmanr
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.linear_model import LogisticRegression, Ridge
    from sklearn.metrics import average_precision_score, roc_auc_score
    from sklearn.preprocessing import StandardScaler

    t0 = time.perf_counter()
    vol.reload()
    os.chdir("/opt/RiboNN")
    sys.path.insert(0, "/opt/RiboNN")

    from src.data import RiboNNDataModule
    from src.model import RiboNN
    from src.utils.helpers import extract_config

    # 1. Prepare clean RiboNN input table for all Ensembl 115 canonical transcripts with CDS!
    gdf_seq = pd.read_parquet("/data/genes_19745_full.parquet", columns=["gene_id", "gene_symbol", "canon_tid", "utr5_seq", "cds_seq", "utr3_seq"])
    MAX_U5 = 1381
    MAX_CDS_U3 = 11937

    def clean_dna(s: str) -> str:
        s = (s or "").upper().replace("U", "T")
        return re.sub(r"[^ACGT]", "A", s)

    rows = []
    for r in gdf_seq.itertuples(index=False):
        cds = clean_dna(r.cds_seq)
        if len(cds) < 12:
            continue
        # Ensure CDS ends with a stop codon and is multiple of 3 (RiboNN expects start..stop inclusive)
        if len(cds) % 3 != 0:
            cds = cds[: (len(cds) // 3) * 3]
        if cds[-3:] not in ("TAA", "TAG", "TGA"):
            cds = cds + "TAA"
        u5 = clean_dna(r.utr5_seq)
        u3 = clean_dna(r.utr3_seq)
        if len(u5) > MAX_U5:
            u5 = u5[-MAX_U5:]  # keep proximal 5' UTR right upstream of start codon
        if len(cds) > MAX_CDS_U3:
            cds = cds[: ((MAX_CDS_U3 // 3) - 1) * 3] + "TAA"
            u3 = ""
        elif len(cds) + len(u3) > MAX_CDS_U3:
            u3 = u3[: MAX_CDS_U3 - len(cds)]
        tx_seq = u5 + cds + u3
        rows.append({
            "tx_id": r.gene_id,
            "tx_sequence": tx_seq,
            "utr5_size": len(u5),
            "cds_size": len(cds),
            "tx_size": len(tx_seq),
        })

    in_df = pd.DataFrame(rows)
    in_path = "/tmp/ensembl115_ribonn_input.tsv"
    in_df.to_csv(in_path, sep="\t", index=False)
    print(f"[RiboNN] Prepared {len(in_df):,} human canonical transcripts in {time.perf_counter()-t0:.1f}s", flush=True)

    # 2. Run pretrained human RiboNN ensemble (10 outer folds x top_k_per_fold = 30 models on L4 GPU!)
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
    pred_cols = [c.replace("TE_", "ribonn_") for c in te_names]

    # Select top_k_per_fold models from each outer test fold
    selected_runs = []
    for tf in np.sort(run_df["params.test_fold"].unique()):
        sub = run_df[run_df["params.test_fold"].astype(str) == str(tf)].sort_values("metrics.val_r2", ascending=False).head(top_k_per_fold)
        selected_runs.extend(sub["run_id"].tolist())
    print(f"[RiboNN] Running {len(selected_runs)} pretrained human models on CUDA ({torch.cuda.get_device_name(0)})...", flush=True)

    # Preload input batches once on CPU/pinned memory? Just iterate dataloader — fast!
    # Even faster: materialize all batches? 19.5k x 5 x 13318 float32 = 5 GB — fits cleanly in 32 GB RAM!
    all_batches = [b for b in loader]
    print(f"[RiboNN] Materialized {len(all_batches)} encoded tensor batches in {time.perf_counter()-t0:.1f}s", flush=True)

    device = torch.device("cuda:0")
    acc_pred = None
    with torch.no_grad(), torch.cuda.amp.autocast(dtype=torch.float16):
        for idx, run_id in enumerate(selected_runs):
            m = RiboNN(**config)
            sd = torch.load(f"/opt/RiboNN/models/human/{run_id}/state_dict.pth", map_location="cpu", weights_only=False)
            m.load_state_dict(sd)
            m.to(device).eval()
            outs = [m(b.to(device, non_blocking=True)).float().cpu().numpy() for b in all_batches]
            arr = np.concatenate(outs, axis=0)
            if acc_pred is None:
                acc_pred = arr.astype(np.float64)
            else:
                acc_pred += arr
            if (idx + 1) % 10 == 0 or (idx + 1) == len(selected_runs):
                print(f"  Completed {idx+1}/{len(selected_runs)} RiboNN models in {time.perf_counter()-t0:.1f}s", flush=True)
    mean_pred = (acc_pred / len(selected_runs)).astype(np.float32)

    te_df = pd.DataFrame(mean_pred, columns=pred_cols)
    te_df.insert(0, "gene_id", dm.df["tx_id"].to_numpy())
    te_df["ribonn_mean_te"] = te_df[pred_cols].mean(axis=1)
    te_df["ribonn_std_te"] = te_df[pred_cols].std(axis=1)
    mel_cols = [c for c in ["ribonn_WM902B", "ribonn_MD55A3", "ribonn_108T", "ribonn_12T"] if c in te_df.columns]
    brca_cols = [c for c in ["ribonn_MDA.MB.231", "ribonn_SUM159PT", "ribonn_MCF7", "ribonn_T47D", "ribonn_ZR75.1"] if c in te_df.columns]
    te_df["ribonn_melanoma_te"] = te_df[mel_cols].mean(axis=1)
    te_df["ribonn_breast_te"] = te_df[brca_cols].mean(axis=1)
    te_df.to_parquet("/data/ribonn_human_19745_te.parquet", index=False)
    vol.commit()

    # 3. Benchmark RiboNN TE head-to-head on our MHC-conditioned whole-proteome dataset!
    gdf = pd.read_parquet("/data/genes_19745_enriched.parquet").merge(
        te_df[["gene_id", "ribonn_mean_te", "ribonn_std_te", "ribonn_melanoma_te", "ribonn_breast_te"]],
        on="gene_id",
        how="left",
    )
    bdf = pd.read_parquet("/data/tierB_3000g_mhcflurry_all.parquet")

    lines: list[str] = []
    def log(msg: str) -> None:
        print(msg, flush=True)
        lines.append(msg)

    log(f"=== RIBONN TRANSLATION EFFICIENCY (PROTEINS TRANSLATED PER mRNA) BENCHMARK ===")
    log(f"Scored {len(te_df):,} human transcripts with {len(selected_runs)} RiboNN models in {time.perf_counter()-t0:.1f}s")
    log(f"RiboNN mean_te summary: mean={te_df['ribonn_mean_te'].mean():+.3f}, sd={te_df['ribonn_mean_te'].std():.3f}, p05={te_df['ribonn_mean_te'].quantile(0.05):+.3f}, p95={te_df['ribonn_mean_te'].quantile(0.95):+.3f}")

    # Proper PEARSON partial correlation (ZERO binary Spearman artifact!)
    def pearson_pcorr(df_s: pd.DataFrame, ctrl_cols: list[str], feat: str, ycol: str) -> float:
        sub = df_s[ctrl_cols + [feat, ycol]].dropna()
        if len(sub) < 50:
            return math.nan
        X0 = sub[ctrl_cols].to_numpy(dtype=float)
        x = sub[feat].to_numpy(dtype=float)
        y = sub[ycol].to_numpy(dtype=float)
        rx = x - Ridge(alpha=1.0).fit(X0, x).predict(X0)
        ry = y - Ridge(alpha=1.0).fit(X0, y).predict(X0)
        if np.std(rx) < 1e-10 or np.std(ry) < 1e-10:
            return 0.0
        return float(pearsonr(rx, ry)[0])

    # EXP A: Gene-level controlling for log2(1+TPM) + EXACT MHC-I Binder Supply (3,000 unbiased genes)
    pg = gdf[gdf["in_mhc_panel"] == 1].copy()
    pg["colo_log_tpm"] = np.log2(1.0 + pg["colo_gene_tpm"].clip(lower=0.0))
    pg["hcc_log_tpm"] = np.log2(1.0 + pg["hcc_gene_tpm"].clip(lower=0.0))
    pg["colo_log_sum_pres"] = np.log1p(pg["colo_sum_pres"].fillna(0.0).clip(lower=0.0))
    pg["hcc_log_sum_pres"] = np.log1p(pg["hcc_sum_pres"].fillna(0.0).clip(lower=0.0))
    pg["colo_log_b05"] = np.log1p(pg["colo_n_b05"].fillna(0.0).clip(lower=0.0))
    pg["hcc_log_b05"] = np.log1p(pg["hcc_n_b05"].fillna(0.0).clip(lower=0.0))

    ex_c = pg[pg["colo_gene_tpm"] >= 0.25]
    ex_h = pg[pg["hcc_gene_tpm"] >= 0.25]
    log("\n--- EXP A: GENE-LEVEL PEARSON PARTIAL r CONTROLLING FOR TPM + EXACT MHC-I BINDER SUPPLY ---")
    for f, lbl in [
        ("ribonn_mean_te", "RiboNN pan-human mean TE (proteins/mRNA)"),
        ("ribonn_melanoma_te", "RiboNN melanoma TE (WM902B/MD55A3/108T/12T)"),
        ("ribonn_breast_te", "RiboNN breast cancer TE (MDA231/SUM159/MCF7/T47D)"),
        ("hcc_coding_frac", "HCC coding-transcript fraction"),
        ("colo_kinnex_coding_frac", "COLO829 PacBio Kinnex coding fraction"),
        ("colo_kinnex_ir_frac", "COLO829 PacBio Kinnex intron-retention fraction"),
        ("n_exons", "Exon count (EJC splicing)"),
        ("n_uaug", "5' UTR uAUG count"),
        ("n_uorf", "5' UTR uORF count"),
        ("mfe_aug_win60", "ViennaRNA AUG-window MFE"),
        ("is_signal_peptide", "Signal peptide (secreted)"),
        ("n_tm_helices", "Transmembrane helices"),
        ("syn_gc3", "Synonymous GC3 (zero AA confound)"),
        ("syn_cai", "Synonymous CAI (zero AA confound)"),
    ]:
        rc = pearson_pcorr(ex_c, ["colo_log_tpm", "log_prot_len", "colo_log_sum_pres", "colo_log_b05", "colo_max_pres"], f, "COLO829_is_ms") if f != "hcc_coding_frac" else math.nan
        rh = pearson_pcorr(ex_h, ["hcc_log_tpm", "log_prot_len", "hcc_log_sum_pres", "hcc_log_b05", "hcc_max_pres"], f, "HCC1395_is_ms") if "kinnex" not in f else math.nan
        # Also quantitative flux/kb among MS+ genes!
        rc_f = pearson_pcorr(ex_c, ["colo_log_tpm", "log_prot_len", "colo_log_sum_pres", "colo_log_b05", "colo_max_pres"], f, "COLO829_flux_per_kb") if f != "hcc_coding_frac" else math.nan
        rh_f = pearson_pcorr(ex_h, ["hcc_log_tpm", "log_prot_len", "hcc_log_sum_pres", "hcc_log_b05", "hcc_max_pres"], f, "HCC1395_flux_per_kb") if "kinnex" not in f else math.nan
        m_is = float(np.nanmean([rc, rh]))
        m_fl = float(np.nanmean([rc_f, rh_f]))
        log(f"  {lbl:50s} | IsMS partial r (C/H/Mean): {rc:+.4f}/{rh:+.4f}/{m_is:+.4f} | Flux/kb r: {m_fl:+.4f}")

    # EXP B: PEPTIDE-LEVEL ON TOP OF MHCFLURRY 2.5.45 (852k COLO829 + 812k HCC1395 Tier-B Binders!)
    # Attach RiboNN TE + clean features to Tier-B binders
    attach_cols = [
        "ribonn_mean_te", "ribonn_melanoma_te", "ribonn_breast_te", "ribonn_std_te",
        "is_signal_peptide", "n_tm_helices", "n_exons", "exon_density", "is_intronless",
        "n_uaug", "n_uorf", "n_strong_uorf", "n_overlap_uorf", "kozak_score", "mfe_5utr_cap60", "mfe_aug_win60",
        "syn_cai", "syn_gc3", "rare_codon_frac", "pp_stall_rate", "disorder_frac", "lys_frac", "cdna_multimap_all_frac",
    ]
    g_sub = gdf[attach_cols].reset_index(drop=True)
    bf = pd.concat([bdf.reset_index(drop=True), g_sub.iloc[bdf["primary_gidx"].to_numpy()].reset_index(drop=True)], axis=1)

    def _neg_log10_r(r):
        return -np.log10(np.clip(np.asarray(r, dtype=float), 0.01, 100.0))

    def _z(x):
        a = np.asarray(x, dtype=float)
        mu, sd = float(np.nanmean(a)), float(np.nanstd(a))
        return np.where(np.isfinite(a), (a - mu) / max(sd, 1e-8), 0.0)

    dc = bf[((bf["colo_mf_pres_pct"] <= 2.0) | (bf["colo_mf_aff_pct"] <= 2.0) | (bf["is_ms_colo"] == 1)) & ((bf["colo_gene_tpm_max"] >= 0.25) | (bf["colo_kinnex_all_cod_sum"] >= 0.25) | (bf["is_ms_colo"] == 1))].copy()
    dh = bf[((bf["hcc_mf_pres_pct"] <= 2.0) | (bf["hcc_mf_aff_pct"] <= 2.0) | (bf["is_ms_hcc"] == 1)) & ((bf["hcc_gene_tpm_max"] >= 0.25) | (bf["is_ms_hcc"] == 1))].copy()

    # Exact artifact-free PEARSON partial r at peptide level controlling for MHCflurry + HLA-C + Gene TPM!
    dc["mf_pres_r"] = _neg_log10_r(dc["colo_mf_pres_pct"])
    dc["mf_aff_r"] = _neg_log10_r(dc["colo_mf_aff_pct"])
    dc["mf_proc"] = dc["colo_mf_proc"].to_numpy(dtype=float)
    dc["is_hla_c"] = dc["colo_mf_allele"].str.contains("HLA-C").astype(float)
    dc["log_tpm"] = np.log2(1.0 + dc["colo_gene_tpm_max"].to_numpy(dtype=float))
    dc["y"] = dc["is_ms_colo"].to_numpy(dtype=int)

    dh["mf_pres_r"] = _neg_log10_r(dh["hcc_mf_pres_pct"])
    dh["mf_aff_r"] = _neg_log10_r(dh["hcc_mf_aff_pct"])
    dh["mf_proc"] = dh["hcc_mf_proc"].to_numpy(dtype=float)
    dh["is_hla_c"] = dh["hcc_mf_allele"].str.contains("HLA-C").astype(float)
    dh["log_tpm"] = np.log2(1.0 + dh["hcc_gene_tpm_max"].to_numpy(dtype=float))
    dh["y"] = dh["is_ms_hcc"].to_numpy(dtype=int)

    log("\n--- EXP B: ARTIFACT-FREE PEARSON PARTIAL r AT PEPTIDE LEVEL (1.66M Tier-B Binders, Ctrl MHC + HLA-C + TPM) ---")
    pr_rows = []
    ctrl = ["mf_pres_r", "mf_aff_r", "mf_proc", "is_hla_c", "log_tpm"]
    for f in attach_cols:
        rc = pearson_pcorr(dc, ctrl, f, "y")
        rh = pearson_pcorr(dh, ctrl, f, "y")
        pr_rows.append({"feature": f, "colo_r": rc, "hcc_r": rh, "mean_r": 0.5 * (rc + rh)})
    pr_rows.sort(key=lambda r: -abs(r["mean_r"]))
    for r in pr_rows:
        log(f"  {r['feature']:26s} | Peptide Pearson partial r (COLO / HCC / Mean): {r['colo_r']:+.5f} / {r['hcc_r']:+.5f} / {r['mean_r']:+.5f}")

    # EXP C: Direct biophysical transform `effective_flux = TPM * 2^(alpha * RiboNN_TE)` on top of MHCflurry!
    log("\n--- EXP C: EFFECTIVE TRANSLATION FLUX = TPM * 2^(alpha * RiboNN_TE) ON TOP OF MHCFLURRY (ZERO FITTING!) ---")
    mhc_c = _z(dc["mf_pres_r"].to_numpy())
    mhc_h = _z(dh["mf_pres_r"].to_numpy())
    yc, yh = dc["y"].to_numpy(), dh["y"].to_numpy()
    te_c = dc["ribonn_mean_te"].fillna(0.0).to_numpy(dtype=float)
    te_h = dh["ribonn_mean_te"].fillna(0.0).to_numpy(dtype=float)
    te_c_mel = dc["ribonn_melanoma_te"].fillna(0.0).to_numpy(dtype=float)
    te_h_br = dh["ribonn_breast_te"].fillna(0.0).to_numpy(dtype=float)

    tpm_c_star = dc["colo_gene_tpm_max"].to_numpy(dtype=float)
    tpm_c_blend = np.sqrt(np.maximum(tpm_c_star, 0.0) * np.maximum(dc["colo_kinnex_all_cod_sum"].to_numpy(dtype=float), 0.0) + 0.01)
    tpm_h_gene = dh["hcc_gene_tpm_max"].to_numpy(dtype=float)
    tpm_h_cod = dh["hcc_coding_tx_tpm_sum"].to_numpy(dtype=float)

    for lbl, rc_raw, rh_raw in [
        ("1. Raw Gene TPM [log2(1 + TPM)]", np.log2(1.0 + tpm_c_star), np.log2(1.0 + tpm_h_gene)),
        ("2. Gene TPM * 2^(0.5 * RiboNN_mean_TE)", np.log2(1.0 + tpm_c_star * np.power(2.0, 0.5 * te_c)), np.log2(1.0 + tpm_h_gene * np.power(2.0, 0.5 * te_h))),
        ("3. Gene TPM * 2^(1.0 * RiboNN_mean_TE)", np.log2(1.0 + tpm_c_star * np.power(2.0, 1.0 * te_c)), np.log2(1.0 + tpm_h_gene * np.power(2.0, 1.0 * te_h))),
        ("4. Gene TPM * 2^(1.5 * RiboNN_mean_TE)", np.log2(1.0 + tpm_c_star * np.power(2.0, 1.5 * te_c)), np.log2(1.0 + tpm_h_gene * np.power(2.0, 1.5 * te_h))),
        ("5. Gene TPM * 2^(1.0 * RiboNN_cancer_matched_TE)", np.log2(1.0 + tpm_c_star * np.power(2.0, 1.0 * te_c_mel)), np.log2(1.0 + tpm_h_gene * np.power(2.0, 1.0 * te_h_br))),
        ("6. Coding-Isoform TPM (Kinnex+STAR / Kallisto coding)", 0.5 * _z(np.log2(1.0 + tpm_c_star)) + 0.5 * _z(np.log2(1.0 + dc["colo_kinnex_all_cod_sum"].to_numpy(dtype=float))), np.log2(1.0 + tpm_h_cod)),
        ("7. Coding-Isoform TPM + 1.0 * RiboNN_mean_TE", 0.5 * _z(np.log2(1.0 + tpm_c_star * np.power(2.0, te_c))) + 0.5 * _z(np.log2(1.0 + dc["colo_kinnex_all_cod_sum"].to_numpy(dtype=float) * np.power(2.0, te_c))), np.log2(1.0 + tpm_h_cod * np.power(2.0, te_h))),
        ("8. RiboNN_mean_TE ALONE (ZERO RNA!)", te_c, te_h),
    ]:
        auc_rc = roc_auc_score(yc, rc_raw)
        auc_rh = roc_auc_score(yh, rh_raw)
        sc_c = 0.65 * mhc_c + 0.35 * _z(rc_raw)
        sc_h = 0.65 * mhc_h + 0.35 * _z(rh_raw)
        ap_c = average_precision_score(yc, sc_c)
        ap_h = average_precision_score(yh, sc_h)
        auc_c = roc_auc_score(yc, sc_c)
        auc_h = roc_auc_score(yh, sc_h)
        log(f"  {lbl:54s} | RNA-only AUC={0.5*(auc_rc+auc_rh):.4f} ({auc_rc:.4f}/{auc_rh:.4f}) | +MHC AUROC={0.5*(auc_c+auc_h):.4f} | +MHC AUPRC={0.5*(ap_c+ap_h):.4f} ({ap_c:.4f}/{ap_h:.4f})")

    # EXP D: Blind Cross-Cell-Line LR & GB with RiboNN TE on top of MHCflurry + TPM!
    log("\n--- EXP D: BLIND CROSS-CELL-LINE (COLO829 <-> HCC1395) WITH RIBONN TE ON TOP OF MHCFLURRY + TPM ---")
    MHC_BASE = ["mf_pres_r", "mf_aff_r", "mf_proc", "is_hla_c"]
    for lbl, cols in [
        ("A. MHC + HLA-C (NO RNA)", MHC_BASE),
        ("B. MHC + RiboNN_mean_TE (NO RNA!)", MHC_BASE + ["ribonn_mean_te"]),
        ("C. MHC + Gene log2(1 + TPM)", MHC_BASE + ["log_tpm"]),
        ("D. MHC + Gene log2(1 + TPM) + RiboNN_mean_TE", MHC_BASE + ["log_tpm", "ribonn_mean_te"]),
        ("E. MHC + Gene log2(1 + TPM) + RiboNN_mean_TE + SignalP + TM", MHC_BASE + ["log_tpm", "ribonn_mean_te", "is_signal_peptide", "n_tm_helices"]),
    ]:
        aucs_l, aps_l, aucs_g, aps_g = [], [], [], []
        for tr, te in [(dc, dh), (dh, dc)]:
            Xtr, Xte = tr[cols].to_numpy(dtype=float), te[cols].to_numpy(dtype=float)
            med = np.nanmedian(Xtr, axis=0)
            Xtr_i = np.where(np.isfinite(Xtr), Xtr, med)
            Xte_i = np.where(np.isfinite(Xte), Xte, med)
            ytr, yte = tr["y"].to_numpy(), te["y"].to_numpy()
            sc = StandardScaler().fit(Xtr_i)
            lr = LogisticRegression(C=0.5, max_iter=500).fit(sc.transform(Xtr_i), ytr)
            pl = lr.predict_proba(sc.transform(Xte_i))[:, 1]
            aucs_l.append(roc_auc_score(yte, pl)); aps_l.append(average_precision_score(yte, pl))
            gb = HistGradientBoostingClassifier(max_depth=4, max_iter=150, learning_rate=0.05, min_samples_leaf=80, random_state=42).fit(Xtr, ytr)
            pg_ = gb.predict_proba(Xte)[:, 1]
            aucs_g.append(roc_auc_score(yte, pg_)); aps_g.append(average_precision_score(yte, pg_))
        log(f"  {lbl:60s} | Blind AUROC (LR/GB): {np.mean(aucs_l):.4f}/{np.mean(aucs_g):.4f} | Blind AUPRC (LR/GB): {np.mean(aps_l):.4f}/{np.mean(aps_g):.4f} (COLO={aps_g[1]:.4f}, HCC={aps_g[0]:.4f})")

    summary = "\n".join(lines)
    Path("/data/ribonn_summary.txt").write_text(summary)
    vol.commit()
    return summary


@app.local_entrypoint()
def main(top_k_per_fold: int = 3):
    local_out = Path("/Users/iskander/.gemini/antigravity-cli/brain/1ffbd476-1cb1-41af-8df4-fd509f6c08be/scratch/proteome_abundance_data/modal_results")
    local_out.mkdir(parents=True, exist_ok=True)
    summary = run_ribonn_and_benchmark.remote(top_k_per_fold=top_k_per_fold)
    (local_out / "ribonn_summary.txt").write_text(summary)
    # Download the scored RiboNN 19,745-gene TE parquet locally for CTA + somatic testing!
    data = b"".join(vol.read_file("/ribonn_human_19745_te.parquet"))
    (local_out / "ribonn_human_19745_te.parquet").write_bytes(data)
    print("\n" + summary, flush=True)
