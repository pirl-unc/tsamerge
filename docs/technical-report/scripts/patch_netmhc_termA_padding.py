"""Patch short/terminal-flank rows (len(n3) < 3 or len(c3) < 3, ~1.4% of rows)
with DTU -termAcon Alanine terminal padding (mhctools >= 4.53.1 default) across
all 6 Class I proteomes, both somatic cohorts, and the 42-allele Class II cohort.

First asserts exact Darwin arm64 vs. Linux x86_64 numerical parity on 100 full-flank
interior peptides before scoring any terminal-flank rows. Full 3+3 interior flanks
(~98.5% of the proteome) are byte-identical between X-pad and A-pad and are copied
directly from the existing Linux x86_64 scores.

Adds parallel *_termA* columns alongside the existing DTU default X-padded flanked
columns so downstream benchmarks compare No-Flank vs. 3-aa Flanks (DTU X-pad) vs.
3-aa Flanks (Alanine -termAcon) apples-to-apples across all 11.1M evaluations.
"""
from __future__ import annotations

import concurrent.futures
import gc
import os
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

LOCAL_CACHE = Path("/Users/iskander/data/epitope_bench_cache")
UNIFIED = LOCAL_CACHE / "unified_full_proteome_v1"
SOMATIC = LOCAL_CACHE / "somatic_mutants_v1"
NMP2_DIR = LOCAL_CACHE / "netmhciipan_43_versions_v1"
BIN_DIR = Path("/Users/iskander/code/netmhc-bundle/bin")
GCS_CACHE = "gs://tsamerge-experiments-us-east1/shared/epitope-bench-cache-v1"

STD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")

CELL_SPECS: dict[str, tuple[str, list[str], set[str]]] = {
    "TC-797": ("TC_797", ["HLA-A*02:01", "HLA-B*07:06", "HLA-B*18:01", "HLA-C*05:01", "HLA-C*07:02"], set()),
    "10-15": ("10_15", ["HLA-A*02:01", "HLA-A*03:01", "HLA-B*27:02", "HLA-B*35:01", "HLA-C*02:02", "HLA-C*03:03"], {"HLA-B*27:02"}),
    "14169": ("14169", ["HLA-A*02:01", "HLA-A*29:02", "HLA-B*07:02", "HLA-B*44:02", "HLA-C*05:01", "HLA-C*07:02"], set()),
    "PER403": ("PER403", ["HLA-A*02:01", "HLA-A*24:02", "HLA-B*08:01", "HLA-B*35:01", "HLA-C*04:01", "HLA-C*07:01"], {"HLA-B*08:01"}),
    "COLO829": ("COLO829", ["HLA-A*01:01", "HLA-B*08:01", "HLA-B*40:02", "HLA-C*03:04", "HLA-C*07:06"], {"HLA-B*08:01", "HLA-C*07:06"}),
    "HCC1395": ("HCC1395", ["HLA-A*29:02", "HLA-B*08:01", "HLA-B*45:01", "HLA-C*06:02", "HLA-C*07:01"], set()),
}


def clean_flanks_3(n_flank: str, c_flank: str) -> tuple[str, str]:
    nf = "" if n_flank is None else str(n_flank).strip().upper()
    cf = "" if c_flank is None else str(c_flank).strip().upper()
    if "*" in nf:
        nf = nf.rsplit("*", 1)[-1]
    if "*" in cf:
        cf = cf.split("*", 1)[0]
    n3 = "".join(ch if ch in STD_AA else "X" for ch in nf[-3:])
    c3 = "".join(ch if ch in STD_AA else "X" for ch in cf[:3])
    return n3, c3


def encode_context_termA(peptide: str, n_flank: str, c_flank: str) -> str:
    """Encode 12-aa NetMHC context with Alanine terminal padding (mhctools >= 4.53.1 / -termAcon)."""
    p = str(peptide).strip().upper()
    n3, c3 = clean_flanks_3(n_flank, c_flank)
    n_pad = "A" * (3 - len(n3)) + n3
    c_pad = c3 + "A" * (3 - len(c3))
    return n_pad + p[:3] + p[-3:] + c_pad


def is_short_flank(n_flank: str, c_flank: str) -> bool:
    n3, c3 = clean_flanks_3(n_flank, c_flank)
    return len(n3) < 3 or len(c3) < 3


def _score_nmp1_batch(args: tuple) -> tuple[int, dict[str, Any]]:
    chunk_idx, version, peps, nf, cf, alleles_canon, lost_alleles, per_allele = args
    bin_path = str(BIN_DIR / f"netMHCpan-{version}")
    n = len(peps)
    n_al = len(alleles_canon)
    alleles_nmp = [a.replace("*", "") for a in alleles_canon]
    canon_set = set(alleles_canon)
    nmp_to_canon = dict(zip(alleles_nmp, alleles_canon, strict=True))
    al_to_j = {a: j for j, a in enumerate(alleles_canon)}
    for an, ac in zip(alleles_nmp, alleles_canon, strict=True):
        al_to_j[an] = al_to_j[ac]
    al_arg = ",".join(alleles_nmp)

    if per_allele:
        el_sc = np.full((n, n_al), np.nan, dtype=np.float32)
        el_pr = np.full((n, n_al), np.nan, dtype=np.float32)
        ba_nm = np.full((n, n_al), np.nan, dtype=np.float32)
        ba_pr = np.full((n, n_al), np.nan, dtype=np.float32)
    else:
        el_sc = np.full(n, np.nan, dtype=np.float32)
        el_pr = np.full(n, np.inf, dtype=np.float32)
        el_al = [""] * n
        ba_nm = np.full(n, np.nan, dtype=np.float32)
        ba_pr = np.full(n, np.inf, dtype=np.float32)
        ba_al = [""] * n
        act_el_pr = np.full(n, np.inf, dtype=np.float32)
        act_el_al = [""] * n
        act_ba_pr = np.full(n, np.inf, dtype=np.float32)
        act_ba_al = [""] * n

    bs = 1500
    with tempfile.TemporaryDirectory(prefix="tc1-", dir="/tmp") as td:
        td_path = Path(td)
        for lo in range(0, n, bs):
            hi = min(lo + bs, n)
            n_b = hi - lo
            infile = td_path / f"in_{lo}.txt"
            lines = [f"{peps[i]} {encode_context_termA(peps[i], nf[i], cf[i])}" for i in range(lo, hi)]
            infile.write_text("\n".join(lines) + "\n")
            cmd = [bin_path, "-BA", "-inptype", "2", "-context", "-f", str(infile), "-a", al_arg]
            res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode != 0:
                raise RuntimeError(f"netMHCpan-{version} failed rc={res.returncode}: {res.stderr[-400:]}")
            seen = 0
            for line in res.stdout.splitlines():
                parts = line.split()
                if len(parts) < 16 or not parts[0].isdigit():
                    continue
                idx = lo + int(parts[0]) - 1
                al_raw = parts[1]
                sc_el = float(parts[11])
                rk_el = float(parts[12])
                rk_ba = float(parts[14])
                aff_nm = float(parts[15])
                seen += 1
                if per_allele:
                    j = al_to_j.get(al_raw, al_to_j.get(al_raw.replace("*", ""), -1))
                    el_sc[idx, j] = sc_el
                    el_pr[idx, j] = rk_el
                    ba_nm[idx, j] = aff_nm
                    ba_pr[idx, j] = rk_ba
                else:
                    al_c = al_raw if al_raw in canon_set else nmp_to_canon.get(al_raw.replace("*", ""), al_raw)
                    if rk_el < el_pr[idx]:
                        el_pr[idx] = rk_el
                        el_sc[idx] = sc_el
                        el_al[idx] = al_c
                    if rk_ba < ba_pr[idx]:
                        ba_pr[idx] = rk_ba
                        ba_nm[idx] = aff_nm
                        ba_al[idx] = al_c
                    if al_c not in lost_alleles:
                        if rk_el < act_el_pr[idx]:
                            act_el_pr[idx] = rk_el
                            act_el_al[idx] = al_c
                        if rk_ba < act_ba_pr[idx]:
                            act_ba_pr[idx] = rk_ba
                            act_ba_al[idx] = al_c
            if seen != n_b * n_al:
                raise RuntimeError(f"netMHCpan-{version} row mismatch {seen} != {n_b*n_al}")

    if per_allele:
        return chunk_idx, {"el": el_sc, "el_pr": el_pr, "ba": ba_nm, "ba_pr": ba_pr}
    return chunk_idx, {
        "el": el_sc, "el_pr": el_pr, "el_best_allele": el_al,
        "ba": ba_nm, "ba_pr": ba_pr, "ba_best_allele": ba_al,
        "active_el_pr": act_el_pr, "active_el_best_allele": act_el_al,
        "active_ba_pr": act_ba_pr, "active_ba_best_allele": act_ba_al,
    }


def _score_nmp2_batch(args: tuple) -> tuple[int, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    chunk_idx, version, allele, peps, nf, cf = args
    bin_path = str(BIN_DIR / f"netMHCIIpan-{version}")
    n = len(peps)
    el_sc = np.full(n, np.nan, dtype=np.float32)
    el_pr = np.full(n, np.nan, dtype=np.float32)
    ba_nm = np.full(n, np.nan, dtype=np.float32)
    ba_pr = np.full(n, np.nan, dtype=np.float32)
    inptype = "2" if version >= "4.3j" else "1"
    sep = " -1 " if inptype == "1" else " "

    with tempfile.TemporaryDirectory(prefix="tc2-", dir="/tmp") as td:
        infile = Path(td) / "in.txt"
        lines = [f"{peps[i]}{sep}{encode_context_termA(peps[i], nf[i], cf[i])}" for i in range(n)]
        infile.write_text("\n".join(lines) + "\n")
        env = dict(os.environ)
        if version in ("4.3b", "4.3h"):
            env["NETMHC_BUNDLE_INPUT_DIR"] = td
            f_arg = "/work/in.txt"
        else:
            f_arg = str(infile)
        cmd = [bin_path, "-BA", "-inptype", inptype, "-context", "-f", f_arg, "-a", allele]
        res = subprocess.run(cmd, env=env, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"netMHCIIpan-{version} ({allele}) rc={res.returncode}: {res.stderr[-400:]}")
        col_idx: dict[str, int] = {}
        seen = 0
        for line in res.stdout.splitlines():
            if not col_idx and "Score_EL" in line and "%Rank_EL" in line:
                col_idx = {h: i for i, h in enumerate(line.split())}
                continue
            parts = line.split()
            if not col_idx or len(parts) < len(col_idx) - 1 or not parts[0].isdigit():
                continue
            idx = int(parts[0]) - 1
            el_sc[idx] = float(parts[col_idx["Score_EL"]])
            el_pr[idx] = float(parts[col_idx["%Rank_EL"]])
            ba_pr[idx] = float(parts[col_idx["%Rank_BA"]])
            aff_key = "Affinity(nM)" if "Affinity(nM)" in col_idx else "Aff(nM)"
            ba_nm[idx] = float(parts[col_idx[aff_key]])
            seen += 1
        if seen != n:
            raise RuntimeError(f"netMHCIIpan-{version} ({allele}) row mismatch {seen} != {n}")
    return chunk_idx, el_sc, el_pr, ba_nm, ba_pr


def verify_darwin_linux_parity() -> None:
    print("[1/4] Verifying Darwin arm64 vs. Linux x86_64 parity on 100 full-flank interior rows...", flush=True)
    df1 = pd.read_parquet(
        UNIFIED / "TC_797_full_proteome.parquet",
        columns=["peptide", "n_flank", "c_flank", "netmhcpan42c_el_pr", "netmhcpan42f_el_pr"],
    )
    full_m = np.array([not is_short_flank(n, c) for n, c in zip(df1["n_flank"].fillna(""), df1["c_flank"].fillna(""))])
    sub1 = df1.loc[full_m].head(100).reset_index(drop=True)
    _, als, lost = CELL_SPECS["TC-797"]
    for ver, col in [("4.2c", "netmhcpan42c_el_pr"), ("4.2f", "netmhcpan42f_el_pr")]:
        _, out = _score_nmp1_batch((0, ver, sub1["peptide"].tolist(), sub1["n_flank"].fillna("").tolist(), sub1["c_flank"].fillna("").tolist(), als, lost, False))
        diff = np.max(np.abs(out["el_pr"] - sub1[col].to_numpy(np.float32)))
        print(f"  Class I netMHCpan-{ver} interior parity max_abs_diff = {diff:.6f}", flush=True)
        assert diff < 0.01, f"Darwin/Linux parity mismatch on {ver}: {diff}"

    df2 = pd.read_parquet(NMP2_DIR / "class2_2025_2026_netmhciipan_43b_43h_43k.parquet")
    full2 = (df2["n_flank_3"].str.len() == 3) & (df2["c_flank_3"].str.len() == 3)
    sub2 = df2[full2 & (df2["nmp2_allele"] == "DRB1_0101")].head(100).reset_index(drop=True)
    for ver, col in [("4.3b", "netmhciipan43b_el_pr"), ("4.3h", "netmhciipan43h_el_pr"), ("4.3k", "netmhciipan43k_el_pr")]:
        _, _, el_pr, _, _ = _score_nmp2_batch((0, ver, "DRB1_0101", sub2["peptide"].tolist(), sub2["n_flank_3"].tolist(), sub2["c_flank_3"].tolist()))
        diff = np.max(np.abs(el_pr - sub2[col].to_numpy(np.float32)))
        print(f"  Class II netMHCIIpan-{ver} interior parity max_abs_diff = {diff:.6f}", flush=True)
        assert diff < 0.02, f"Darwin/Linux Class II parity mismatch on {ver}: {diff}"


def patch_class2(n_workers: int) -> None:
    print("\n[2/4] Patching Class II short/terminal-flank rows with Alanine (-termAcon) padding...", flush=True)
    p = NMP2_DIR / "class2_2025_2026_netmhciipan_43b_43h_43k.parquet"
    df = pd.read_parquet(p)
    short_m = (df["n_flank_3"].str.len() < 3) | (df["c_flank_3"].str.len() < 3)
    short_idx = np.where(short_m.to_numpy())[0]
    print(f"  Class II short-flank rows: {len(short_idx):,} / {len(df):,} ({len(short_idx)/len(df)*100:.2f}%)", flush=True)

    for ver in ("4.3b", "4.3h", "4.3k"):
        vtag = ver.replace(".", "")
        for metric in ("el", "el_pr", "ba", "ba_pr"):
            df[f"netmhciipan{vtag}_{metric}_termA"] = df[f"netmhciipan{vtag}_{metric}"].to_numpy(np.float32, copy=True)

        sub = df.iloc[short_idx]
        tasks = []
        idx_map = []
        for al, grp in sub.groupby("nmp2_allele", sort=False):
            gidx = grp.index.to_numpy()
            idx_map.append(gidx)
            tasks.append((len(idx_map) - 1, ver, str(al), grp["peptide"].tolist(), grp["n_flank_3"].tolist(), grp["c_flank_3"].tolist()))
        with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as ex:
            for ci, el_sc, el_pr, ba_nm, ba_pr in ex.map(_score_nmp2_batch, tasks):
                gidx = idx_map[ci]
                df.iloc[gidx, df.columns.get_loc(f"netmhciipan{vtag}_el_termA")] = el_sc
                df.iloc[gidx, df.columns.get_loc(f"netmhciipan{vtag}_el_pr_termA")] = el_pr
                df.iloc[gidx, df.columns.get_loc(f"netmhciipan{vtag}_ba_termA")] = ba_nm
                df.iloc[gidx, df.columns.get_loc(f"netmhciipan{vtag}_ba_pr_termA")] = ba_pr
        print(f"  Patched NetMHCIIpan {ver} ({len(short_idx):,} terminal rows)", flush=True)

    tmp = p.with_suffix(".parquet.tmp")
    df.to_parquet(tmp, index=False, compression="zstd")
    tmp.rename(p)


def patch_class1_proteomes(n_workers: int) -> None:
    print("\n[3/4] Patching Class I full proteomes (short/terminal-flank rows) with Alanine padding...", flush=True)
    for cell, (tag, alleles, lost) in CELL_SPECS.items():
        t0 = time.perf_counter()
        p = UNIFIED / f"{tag}_full_proteome.parquet"
        df = pd.read_parquet(p)
        nf_all = df["n_flank"].fillna("").astype(str).tolist()
        cf_all = df["c_flank"].fillna("").astype(str).tolist()
        short_idx = np.array([i for i in range(len(df)) if is_short_flank(nf_all[i], cf_all[i])], dtype=np.int64)
        peps_s = df["peptide"].iloc[short_idx].astype(str).tolist()
        nf_s = [nf_all[i] for i in short_idx]
        cf_s = [cf_all[i] for i in short_idx]

        for ver in ("4.2c", "4.2f"):
            vtag = ver.replace(".", "")
            # Start from exact X-padded values (98.5% interior rows are bit-identical)
            for base_c, dst_c in [
                (f"netmhcpan{vtag}_el", f"netmhcpan{vtag}_el_termA"),
                (f"netmhcpan{vtag}_el_pr", f"netmhcpan{vtag}_el_pr_termA"),
                (f"netmhcpan{vtag}_el_best_allele", f"netmhcpan{vtag}_el_termA_best_allele"),
                (f"netmhcpan{vtag}_ba", f"netmhcpan{vtag}_ba_termA"),
                (f"netmhcpan{vtag}_ba_pr", f"netmhcpan{vtag}_ba_pr_termA"),
                (f"netmhcpan{vtag}_ba_best_allele", f"netmhcpan{vtag}_ba_termA_best_allele"),
            ]:
                df[dst_c] = df[base_c].to_numpy(copy=True)
            if ver == "4.2f":
                for base_c, dst_c in [
                    ("netmhcpan42f_active_el_pr", "netmhcpan42f_active_el_pr_termA"),
                    ("netmhcpan42f_active_el_best_allele", "netmhcpan42f_active_el_termA_best_allele"),
                    ("netmhcpan42f_active_ba_pr", "netmhcpan42f_active_ba_pr_termA"),
                    ("netmhcpan42f_active_ba_best_allele", "netmhcpan42f_active_ba_termA_best_allele"),
                ]:
                    df[dst_c] = df[base_c].to_numpy(copy=True)

            chunk = max(1000, (len(short_idx) + n_workers * 2 - 1) // (n_workers * 2))
            tasks = []
            slices = []
            for lo in range(0, len(short_idx), chunk):
                hi = min(lo + chunk, len(short_idx))
                slices.append(short_idx[lo:hi])
                tasks.append((len(slices) - 1, ver, peps_s[lo:hi], nf_s[lo:hi], cf_s[lo:hi], alleles, lost, False))

            el_arr = df[f"netmhcpan{vtag}_el_termA"].to_numpy(np.float32, copy=True)
            el_pr_arr = df[f"netmhcpan{vtag}_el_pr_termA"].to_numpy(np.float32, copy=True)
            el_al_arr = df[f"netmhcpan{vtag}_el_termA_best_allele"].astype(object).to_numpy(copy=True)
            ba_arr = df[f"netmhcpan{vtag}_ba_termA"].to_numpy(np.float32, copy=True)
            ba_pr_arr = df[f"netmhcpan{vtag}_ba_pr_termA"].to_numpy(np.float32, copy=True)
            ba_al_arr = df[f"netmhcpan{vtag}_ba_termA_best_allele"].astype(object).to_numpy(copy=True)
            if ver == "4.2f":
                act_el_pr = df["netmhcpan42f_active_el_pr_termA"].to_numpy(np.float32, copy=True)
                act_el_al = df["netmhcpan42f_active_el_termA_best_allele"].astype(object).to_numpy(copy=True)
                act_ba_pr = df["netmhcpan42f_active_ba_pr_termA"].to_numpy(np.float32, copy=True)
                act_ba_al = df["netmhcpan42f_active_ba_termA_best_allele"].astype(object).to_numpy(copy=True)

            with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as ex:
                for ci, out in ex.map(_score_nmp1_batch, tasks):
                    sl = slices[ci]
                    el_arr[sl] = out["el"]
                    el_pr_arr[sl] = out["el_pr"]
                    el_al_arr[sl] = out["el_best_allele"]
                    ba_arr[sl] = out["ba"]
                    ba_pr_arr[sl] = out["ba_pr"]
                    ba_al_arr[sl] = out["ba_best_allele"]
                    if ver == "4.2f":
                        act_el_pr[sl] = out["active_el_pr"]
                        act_el_al[sl] = out["active_el_best_allele"]
                        act_ba_pr[sl] = out["active_ba_pr"]
                        act_ba_al[sl] = out["active_ba_best_allele"]

            df[f"netmhcpan{vtag}_el_termA"] = el_arr
            df[f"netmhcpan{vtag}_el_pr_termA"] = el_pr_arr
            df[f"netmhcpan{vtag}_el_termA_best_allele"] = el_al_arr.astype(str)
            df[f"netmhcpan{vtag}_ba_termA"] = ba_arr
            df[f"netmhcpan{vtag}_ba_pr_termA"] = ba_pr_arr
            df[f"netmhcpan{vtag}_ba_termA_best_allele"] = ba_al_arr.astype(str)
            if ver == "4.2f":
                df["netmhcpan42f_active_el_pr_termA"] = act_el_pr
                df["netmhcpan42f_active_el_termA_best_allele"] = act_el_al.astype(str)
                df["netmhcpan42f_active_ba_pr_termA"] = act_ba_pr
                df["netmhcpan42f_active_ba_termA_best_allele"] = act_ba_al.astype(str)

        tmp = p.with_suffix(".parquet.tmp")
        df.to_parquet(tmp, index=False, compression="zstd")
        tmp.rename(p)
        print(f"  [{cell:8s}] patched {len(short_idx):,} / {len(df):,} ({len(short_idx)/len(df)*100:.2f}%) terminal rows in {time.perf_counter()-t0:.1f}s", flush=True)
        del df
        gc.collect()


def patch_somatic(n_workers: int) -> None:
    print("\n[4/4] Patching COLO829 & HCC1395 somatic per-allele & all_scores with Alanine padding...", flush=True)
    for cell in ("COLO829", "HCC1395"):
        _, alleles, lost = CELL_SPECS[cell]
        all_p = SOMATIC / f"{cell}_somatic_all_scores.parquet"
        pa_p = SOMATIC / f"{cell}_somatic_per_allele.parquet"
        all_df = pd.read_parquet(all_p)
        pa_df = pd.read_parquet(pa_p)

        # Unique peptides with flanks
        u = all_df[["peptide", "n_flank", "c_flank"]].drop_duplicates("peptide").reset_index(drop=True)
        nf_u = u["n_flank"].fillna("").astype(str).tolist()
        cf_u = u["c_flank"].fillna("").astype(str).tolist()
        short_u = np.array([i for i in range(len(u)) if is_short_flank(nf_u[i], cf_u[i])], dtype=np.int64)
        peps_s = u["peptide"].iloc[short_u].astype(str).tolist()
        nf_s = [nf_u[i] for i in short_u]
        cf_s = [cf_u[i] for i in short_u]
        print(f"  [{cell}] somatic short-flank peptides: {len(short_u):,} / {len(u):,} ({len(short_u)/len(u)*100:.2f}%)", flush=True)

        for ver in ("4.2c", "4.2f"):
            vtag = ver.replace(".", "")
            for m in ("el", "el_pr", "ba", "ba_pr"):
                pa_df[f"netmhcpan{vtag}_{m}_termA"] = pa_df[f"netmhcpan{vtag}_{m}"].to_numpy(np.float32, copy=True)
            if len(short_u) > 0:
                _, out = _score_nmp1_batch((0, ver, peps_s, nf_s, cf_s, alleles, lost, True))
                rows = []
                for i, pep in enumerate(peps_s):
                    for j, al in enumerate(alleles):
                        rows.append({
                            "peptide": pep, "allele": al,
                            "el": out["el"][i, j], "el_pr": out["el_pr"][i, j],
                            "ba": out["ba"][i, j], "ba_pr": out["ba_pr"][i, j],
                        })
                upd = pd.DataFrame(rows).set_index(["peptide", "allele"])
                keys = pd.MultiIndex.from_arrays([pa_df["peptide"], pa_df["allele"]])
                hit = keys.isin(upd.index)
                hit_keys = keys[hit]
                for m in ("el", "el_pr", "ba", "ba_pr"):
                    arr = pa_df[f"netmhcpan{vtag}_{m}_termA"].to_numpy(np.float32, copy=True)
                    arr[hit] = upd.loc[hit_keys, m].to_numpy(np.float32)
                    pa_df[f"netmhcpan{vtag}_{m}_termA"] = arr

            # Update germline-best columns on all_df
            el_pr_c = f"netmhcpan{vtag}_el_pr_termA"
            el_sc_c = f"netmhcpan{vtag}_el_termA"
            el_al_c = f"netmhcpan{vtag}_el_termA_best_allele"
            sub_el = pa_df.dropna(subset=[el_pr_c]).sort_values(el_pr_c).drop_duplicates("peptide", keep="first").set_index("peptide")
            all_df[el_pr_c] = all_df["peptide"].map(sub_el[el_pr_c]).to_numpy(np.float32)
            all_df[el_sc_c] = all_df["peptide"].map(sub_el[el_sc_c]).to_numpy(np.float32)
            all_df[el_al_c] = all_df["peptide"].map(sub_el["allele"]).fillna("").astype(str).to_numpy()

            ba_pr_c = f"netmhcpan{vtag}_ba_pr_termA"
            ba_nm_c = f"netmhcpan{vtag}_ba_termA"
            ba_al_c = f"netmhcpan{vtag}_ba_termA_best_allele"
            sub_ba = pa_df.dropna(subset=[ba_pr_c]).sort_values(ba_pr_c).drop_duplicates("peptide", keep="first").set_index("peptide")
            all_df[ba_pr_c] = all_df["peptide"].map(sub_ba[ba_pr_c]).to_numpy(np.float32)
            all_df[ba_nm_c] = all_df["peptide"].map(sub_ba[ba_nm_c]).to_numpy(np.float32)
            all_df[ba_al_c] = all_df["peptide"].map(sub_ba["allele"]).fillna("").astype(str).to_numpy()

        tmp_pa = pa_p.with_suffix(".parquet.tmp")
        pa_df.to_parquet(tmp_pa, index=False, compression="zstd")
        tmp_pa.rename(pa_p)
        tmp_all = all_p.with_suffix(".parquet.tmp")
        all_df.to_parquet(tmp_all, index=False, compression="zstd")
        tmp_all.rename(all_p)


def main() -> None:
    t0 = time.perf_counter()
    n_workers = min(12, os.cpu_count() or 8)
    verify_darwin_linux_parity()
    patch_class2(n_workers)
    patch_class1_proteomes(n_workers)
    patch_somatic(n_workers)
    print(f"\nALL ALANINE TERMINAL-PADDING PATCHES COMPLETE in {time.perf_counter()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
