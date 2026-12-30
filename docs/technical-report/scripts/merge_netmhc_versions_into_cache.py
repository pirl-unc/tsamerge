"""Download NetMHCpan 4.2c/4.2f and NetMHCIIpan 4.3b/4.3h/4.3k GCP scoring outputs
from GCS, merge the canonical Class I columns into unified_full_proteome_v1/ and
somatic_mutants_v1/, copy delta multi-context flanks into ensembl115_archive/, and
sync the updated unified archive back to GCS.

Usage:
    python3 docs/technical-report/scripts/merge_netmhc_versions_into_cache.py
"""
from __future__ import annotations

import gc
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd

GCS_CACHE = "gs://tsamerge-experiments-us-east1/shared/epitope-bench-cache-v1"
LOCAL_CACHE = Path("/Users/iskander/data/epitope_bench_cache")
UNIFIED = LOCAL_CACHE / "unified_full_proteome_v1"
SOMATIC = LOCAL_CACHE / "somatic_mutants_v1"
ARCHIVE = LOCAL_CACHE / "ensembl115_archive"
NMP1_DIR = LOCAL_CACHE / "netmhcpan_42_versions_v1"
NMP2_DIR = LOCAL_CACHE / "netmhciipan_43_versions_v1"

CELL_TAGS = ("TC_797", "10_15", "14169", "PER403", "COLO829", "HCC1395")


def download_from_gcs() -> None:
    NMP1_DIR.mkdir(parents=True, exist_ok=True)
    NMP2_DIR.mkdir(parents=True, exist_ok=True)
    print("[1/4] Downloading NetMHCpan 4.2c/4.2f and NetMHCIIpan 4.3b/4.3h/4.3k results from GCS...", flush=True)
    subprocess.run(["gcloud", "storage", "cp", f"{GCS_CACHE}/netmhcpan_42_versions_v1/*", str(NMP1_DIR) + "/"], check=True)
    subprocess.run(["gcloud", "storage", "cp", f"{GCS_CACHE}/netmhciipan_43_versions_v1/*", str(NMP2_DIR) + "/"], check=True)
    delta_src = NMP1_DIR / "delta_flank3_netmhcpan_42c_42f.parquet"
    if delta_src.exists():
        delta_dst = ARCHIVE / "delta_flank3_netmhcpan_42c_42f.parquet"
        delta_dst.write_bytes(delta_src.read_bytes())
        print(f"  Copied {delta_src.name} -> {delta_dst}", flush=True)


def merge_full_proteomes() -> None:
    print("\n[2/4] Merging NetMHCpan 4.2c/4.2f (plain & 3-aa flanked) into unified_full_proteome_v1/...", flush=True)
    for tag in CELL_TAGS:
        t0 = time.perf_counter()
        base_p = UNIFIED / f"{tag}_full_proteome.parquet"
        add_p = NMP1_DIR / f"{tag}_netmhcpan_42c_42f.parquet"
        df = pd.read_parquet(base_p)
        add = pd.read_parquet(add_p)
        if len(df) != len(add):
            raise RuntimeError(f"{tag}: row count mismatch {len(df)} != {len(add)}")
        if not (df["peptide"].astype(str).to_numpy() == add["peptide"].astype(str).to_numpy()).all():
            raise RuntimeError(f"{tag}: peptide alignment mismatch")
        new_cols = [c for c in add.columns if c != "peptide"]
        for c in new_cols:
            df[c] = add[c].to_numpy()
        tmp_p = base_p.with_suffix(".parquet.tmp")
        df.to_parquet(tmp_p, index=False, compression="zstd")
        tmp_p.rename(base_p)
        print(f"  {tag}: merged {len(new_cols)} columns ({len(df):,} rows) in {time.perf_counter()-t0:.1f}s", flush=True)
        del df, add
        gc.collect()


def merge_somatic() -> None:
    print("\n[3/4] Merging NetMHCpan 4.2c/4.2f (plain & 3-aa flanked) into somatic_mutants_v1/...", flush=True)
    for cell in ("COLO829", "HCC1395"):
        pa_base_p = SOMATIC / f"{cell}_somatic_per_allele.parquet"
        all_base_p = SOMATIC / f"{cell}_somatic_all_scores.parquet"
        add_pa_p = NMP1_DIR / f"{cell}_somatic_netmhcpan_42c_42f_per_allele.parquet"

        pa_base = pd.read_parquet(pa_base_p)
        add_pa = pd.read_parquet(add_pa_p)
        new_cols = [c for c in add_pa.columns if c not in ("peptide", "allele")]
        drop_old = [c for c in new_cols if c in pa_base.columns]
        if drop_old:
            pa_base = pa_base.drop(columns=drop_old)
        pa_merged = pa_base.merge(add_pa, on=["peptide", "allele"], how="left", validate="one_to_one")
        tmp_pa = pa_base_p.with_suffix(".parquet.tmp")
        pa_merged.to_parquet(tmp_pa, index=False, compression="zstd")
        tmp_pa.rename(pa_base_p)

        # Also attach germline-best columns onto {cell}_somatic_all_scores.parquet
        all_base = pd.read_parquet(all_base_p)
        for ver in ("42c", "42f"):
            for sfx in ("", "_no_flank"):
                el_pr_c = f"netmhcpan{ver}_el_pr{sfx}"
                el_sc_c = f"netmhcpan{ver}_el{sfx}"
                el_al_c = f"netmhcpan{ver}_el{sfx}_best_allele"
                sub_el = (
                    add_pa.dropna(subset=[el_pr_c])
                    .sort_values(el_pr_c, ascending=True)
                    .drop_duplicates("peptide", keep="first")
                    .set_index("peptide")
                )
                all_base[el_pr_c] = all_base["peptide"].map(sub_el[el_pr_c]).to_numpy(np.float32)
                all_base[el_sc_c] = all_base["peptide"].map(sub_el[el_sc_c]).to_numpy(np.float32)
                all_base[el_al_c] = all_base["peptide"].map(sub_el["allele"]).fillna("").astype(str).to_numpy()

                ba_pr_c = f"netmhcpan{ver}_ba_pr{sfx}"
                ba_nm_c = f"netmhcpan{ver}_ba{sfx}"
                ba_al_c = f"netmhcpan{ver}_ba{sfx}_best_allele"
                sub_ba = (
                    add_pa.dropna(subset=[ba_pr_c])
                    .sort_values(ba_pr_c, ascending=True)
                    .drop_duplicates("peptide", keep="first")
                    .set_index("peptide")
                )
                all_base[ba_pr_c] = all_base["peptide"].map(sub_ba[ba_pr_c]).to_numpy(np.float32)
                all_base[ba_nm_c] = all_base["peptide"].map(sub_ba[ba_nm_c]).to_numpy(np.float32)
                all_base[ba_al_c] = all_base["peptide"].map(sub_ba["allele"]).fillna("").astype(str).to_numpy()

        tmp_all = all_base_p.with_suffix(".parquet.tmp")
        all_base.to_parquet(tmp_all, index=False, compression="zstd")
        tmp_all.rename(all_base_p)
        print(f"  {cell}: merged {len(new_cols)} per-allele columns ({len(pa_merged):,} pairs; {len(all_base):,} peptides)", flush=True)


def sync_to_gcs() -> None:
    print("\n[4/4] Syncing updated unified_full_proteome_v1/ and somatic_mutants_v1/ back to GCS...", flush=True)
    prot_files = [str(UNIFIED / f"{tag}_full_proteome.parquet") for tag in CELL_TAGS]
    subprocess.run(["gcloud", "storage", "cp", *prot_files, f"{GCS_CACHE}/unified_full_proteome_v1/"], check=True)
    som_files = [
        str(SOMATIC / f"{cell}_{kind}.parquet")
        for cell in ("COLO829", "HCC1395")
        for kind in ("somatic_per_allele", "somatic_all_scores")
    ]
    subprocess.run(["gcloud", "storage", "cp", *som_files, f"{GCS_CACHE}/somatic_mutants_v1/"], check=True)
    print("Done — local cache and GCS unified archive are synchronized!", flush=True)


def main() -> None:
    t0 = time.perf_counter()
    download_from_gcs()
    merge_full_proteomes()
    merge_somatic()
    sync_to_gcs()
    print(f"\nALL MERGE & SYNC COMPLETE in {time.perf_counter()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
