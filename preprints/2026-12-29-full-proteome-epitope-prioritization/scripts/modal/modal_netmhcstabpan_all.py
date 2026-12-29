"""Score NetMHCstabpan 1.0 (pMHC complex stability half-life & %Rank) across ALL 6 full proteomes
(11.1M rows: TC-797, 10-15, 14169, PER403, COLO829, HCC1395) + ALL 86,358 COLO829/HCC1395 somatic
mutant candidates (lengths 8-11 aa) in parallel on Modal CPUs.

Deduplicates globally by (allele, length, peptide) across all 23 unique HLA Class I alleles, fans out
across 300 Modal CPU containers, and writes compact per-cell Parquet files to Modal Volume
`/netmhcstabpan_v1/` containing both:
  - Best stability allele across the cell line's HLA alleles:
      netmhcstabpan_pr, netmhcstabpan_hl, netmhcstabpan_pred, netmhcstabpan_best_allele
  - Stability evaluated on the exact same allele as NetMHCpan 4.2 BA best allele:
      netmhcstabpan_on_ba_allele_pr, netmhcstabpan_on_ba_allele_hl, netmhcstabpan_on_ba_allele_pred
"""
from __future__ import annotations

import os
import subprocess
import tempfile
import time
from pathlib import Path

import modal

app = modal.App("tsamerge-netmhcstabpan-all")
vol = modal.Volume.from_name("proteome-abundance-bench", create_if_missing=False)

stab_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("tcsh", "gawk", "tar", "gzip")
    .pip_install("numpy", "pandas", "pyarrow")
)

CELL_ALLELES: dict[str, list[str]] = {
    "TC_797":  ["HLA-A*02:01", "HLA-B*07:06", "HLA-B*18:01", "HLA-C*05:01", "HLA-C*07:02"],
    "10_15":   ["HLA-A*02:01", "HLA-A*03:01", "HLA-B*27:02", "HLA-B*35:01", "HLA-C*02:02", "HLA-C*03:03"],
    "14169":   ["HLA-A*02:01", "HLA-A*29:02", "HLA-B*07:02", "HLA-B*44:02", "HLA-C*05:01", "HLA-C*07:02"],
    "PER403":  ["HLA-A*02:01", "HLA-A*24:02", "HLA-B*08:01", "HLA-B*35:01", "HLA-C*04:01", "HLA-C*07:01"],
    "COLO829": ["HLA-A*01:01", "HLA-B*08:01", "HLA-B*40:02", "HLA-C*03:04", "HLA-C*07:06"],
    "HCC1395": ["HLA-A*29:02", "HLA-B*08:01", "HLA-B*45:01", "HLA-C*06:02", "HLA-C*07:01"],
}


def _ensure_stabpan_installed() -> str:
    root = Path("/tmp/netMHCstabpan-1.0")
    bin_path = root / "Linux_x86_64" / "bin" / "nnlinplayer"
    if bin_path.exists() and (root / "data" / "MHC_pseudo.dat").exists():
        return str(bin_path)
    root.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        ["tar", "-xzf", "/vol/tools/netMHCstabpan-1.0b.Linux.tar.gz", "-C", "/tmp"],
        check=True,
    )
    subprocess.run(
        ["tar", "-xzf", "/vol/tools/netMHCstabpan-1.0-data.tar.gz", "-C", str(root)],
        check=True,
    )
    for b in (root / "Linux_x86_64" / "bin").iterdir():
        if b.is_file():
            b.chmod(0o755)
    Path("/tmp/stabpan_tmp").mkdir(parents=True, exist_ok=True)
    return str(bin_path)


def _fmt_allele(a: str) -> str:
    return a.replace("*", "")


_PSEUDO_CACHE: dict[str, str] | None = None
_THR_CACHE: dict[str, tuple[object, object]] = {}


def _get_pseudo_and_thr(allele: str):
    import numpy as np

    global _PSEUDO_CACHE
    rdir = "/tmp/netMHCstabpan-1.0/Linux_x86_64"
    if _PSEUDO_CACHE is None:
        _PSEUDO_CACHE = {}
        with open(f"{rdir}/data/MHC_pseudo.dat") as f:
            for ln in f:
                parts = ln.split()
                if len(parts) >= 2:
                    _PSEUDO_CACHE[parts[0]] = parts[1]
    al_fmt = _fmt_allele(allele)
    pseudo = _PSEUDO_CACHE[al_fmt]
    if pseudo not in _THR_CACHE:
        thr_r, thr_s = [], []
        with open(f"{rdir}/data/threshold/{pseudo}.thr") as f:
            for ln in f:
                parts = ln.split()
                if len(parts) >= 3:
                    thr_r.append(float(parts[0]))
                    thr_s.append(float(parts[2]))
        # Ascending score order for np.interp
        _THR_CACHE[pseudo] = (np.array(thr_s[::-1], dtype=np.float64), np.array(thr_r[::-1], dtype=np.float64))
    return pseudo, _THR_CACHE[pseudo]


def _run_stabpan_batch(peptides: list[str], length: int, allele: str):
    import math
    import numpy as np

    nn_bin = _ensure_stabpan_installed()
    rdir = "/tmp/netMHCstabpan-1.0/Linux_x86_64"
    pseudo, (thr_s_asc, thr_r_desc) = _get_pseudo_and_thr(allele)
    n = len(peptides)

    # Exact NetMHCstabpan 1.0 core expansion (verified 100.00% bit-for-bit against Darwin binary):
    #   L=9: 1 core; L=8: 5 X-inserted cores (i=3..7); L=10/11: 6 deleted cores (i=3..8), averaged!
    if length == 9:
        n_cores = 1
        lines = [p + pseudo for p in peptides]
    elif length == 8:
        n_cores = 5
        lines = [p[:i] + "X" + p[i:] + pseudo for p in peptides for i in range(3, 8)]
    elif length in (10, 11):
        n_cores = 6
        shift = length - 9
        lines = [p[:i] + p[shift + i :] + pseudo for p in peptides for i in range(3, 9)]
    else:
        raise ValueError(f"Unsupported NetMHCstabpan length: {length}")

    with tempfile.TemporaryDirectory(dir="/tmp/stabpan_tmp") as td:
        dat_file = Path(td) / "0.dat"
        dat_file.write_text("\n".join(lines) + "\n")
        env = dict(os.environ)
        env["NETMHCstabpan"] = rdir
        proc = subprocess.run(
            [nn_bin, "-x", "-seqinp", "-px", rdir, f"{rdir}/data/syn/synaps", "-pt", "0", "-s", str(dat_file)],
            capture_output=True,
            text=True,
            env=env,
        )
        vals = [float(ln.strip()) for ln in proc.stdout.splitlines() if ln.strip() and not ln.startswith("#")]
        if len(vals) != n * n_cores:
            raise RuntimeError(
                f"nnlinplayer output count mismatch: got {len(vals)}, expected {n * n_cores} "
                f"(rc={proc.returncode}, stderr={proc.stderr[:300]!r})"
            )

    arr = np.asarray(vals, dtype=np.float64).reshape(n, n_cores)
    preds = arr.mean(axis=1)
    # Exact Rasmussen et al. 2016 half-life transform: Pred = 2^(-1 / Thalf(h)) -> Thalf(h) = -1 / log2(Pred)
    p_clip = np.clip(preds, 1e-6, 0.999999)
    hls = -1.0 / np.log2(p_clip)
    prs = np.interp(preds, thr_s_asc, thr_r_desc)
    return preds.astype(np.float32), hls.astype(np.float32), prs.astype(np.float32)


@app.function(
    image=stab_image,
    volumes={"/vol": vol},
    cpu=1.0,
    memory=2048,
    timeout=1800,
    max_containers=300,
)
def score_chunk(allele: str, length: int, chunk_idx: int, peptides: list[str]) -> tuple[str, int, int, bytes, bytes, bytes]:
    preds, hls, prs = _run_stabpan_batch(peptides, length, allele)
    return allele, length, chunk_idx, preds.tobytes(), hls.tobytes(), prs.tobytes()


@app.function(
    image=stab_image,
    volumes={"/vol": vol},
    cpu=8.0,
    memory=32768,
    timeout=3600,
)
def orchestrate_all(chunk_size: int = 25000) -> dict[str, int]:
    import numpy as np
    import pandas as pd

    t0 = time.time()
    out_dir = Path("/vol/netmhcstabpan_v1")
    out_dir.mkdir(parents=True, exist_ok=True)

    # 0. Quick 4-length parity smoke test against official NetMHCstabpan 1.0!
    for p_test, exp_p in [("SIINFEKL", 0.4145), ("SLLQHLIGL", 0.9062), ("YEFLWGPRAL", 0.1192), ("SLLQHLIGLAA", 0.7664)]:
        sp, sh, sr = _run_stabpan_batch([p_test], len(p_test), "HLA-A*02:01")
        print(f"Smoke test {p_test:12s} -> pred={sp[0]:.4f} (exp {exp_p:.4f}), hl={sh[0]:.2f}h, pr={sr[0]:.3f}%", flush=True)
        assert abs(float(sp[0]) - exp_p) < 0.002, f"Parity mismatch on {p_test}: {sp[0]} vs {exp_p}"

    # 1. Load peptide lists & nmp42_ba_best_allele for all 6 full proteomes + 2 somatic sets
    cell_dfs: dict[str, pd.DataFrame] = {}
    som_dfs: dict[str, pd.DataFrame] = {}
    allele_len_peps: dict[tuple[str, int], set[str]] = {}

    for cell, alleles in CELL_ALLELES.items():
        p = Path(f"/vol/unified_full_proteome_v1/{cell}_full_proteome.parquet")
        df = pd.read_parquet(p, columns=["peptide", "length", "nmp42_ba_best_allele"])
        cell_dfs[cell] = df
        sub = df[df["length"].between(8, 11)]
        for L, grp in sub.groupby("length"):
            peps = grp["peptide"].unique().tolist()
            for al in alleles:
                allele_len_peps.setdefault((al, int(L)), set()).update(peps)

    for cell in ("COLO829", "HCC1395"):
        p = Path(f"/vol/somatic_mutants_v1/{cell}_somatic_all_scores.parquet")
        if p.exists():
            import pyarrow.parquet as pq
            avail = set(pq.ParquetFile(p).schema.names)
            cols = ["peptide"]
            if "length" in avail:
                cols.append("length")
            ba_col = "nmp42_ba_best_allele" if "nmp42_ba_best_allele" in avail else ("netmhcpan_ba_best_allele" if "netmhcpan_ba_best_allele" in avail else None)
            if ba_col:
                cols.append(ba_col)
            df = pd.read_parquet(p, columns=cols)
            # Also fold in any benchmark Tier-B somatic peptides if not already present
            tb_p = Path(f"/vol/cta_somatic_prm_v1/{cell}_tierB_scores.tsv.gz")
            if tb_p.exists():
                tb = pd.read_csv(tb_p, sep="\t", usecols=["peptide"])
                missing = tb[~tb["peptide"].isin(set(df["peptide"]))].drop_duplicates()
                if len(missing) > 0:
                    df = pd.concat([df, missing], ignore_index=True)
            if "length" not in df.columns:
                df["length"] = df["peptide"].str.len().astype("int32")
            else:
                df["length"] = df["peptide"].str.len().astype("int32")
            som_dfs[cell] = df
            sub = df[df["length"].between(8, 11)]
            for L, grp in sub.groupby("length"):
                peps = grp["peptide"].unique().tolist()
                for al in CELL_ALLELES[cell]:
                    allele_len_peps.setdefault((al, int(L)), set()).update(peps)

    # 2. Build chunks
    tasks: list[tuple[str, int, int, list[str]]] = []
    sorted_peps_map: dict[tuple[str, int], list[str]] = {}
    total_pairs = 0
    for (al, L) in sorted(allele_len_peps.keys()):
        plist = sorted(allele_len_peps[(al, L)])
        sorted_peps_map[(al, L)] = plist
        total_pairs += len(plist)
        for ci in range(0, len(plist), chunk_size):
            tasks.append((al, L, ci // chunk_size, plist[ci : ci + chunk_size]))

    print(
        f"Prepared {len(tasks)} chunks covering {total_pairs:,} unique (allele, peptide) pairs "
        f"across {len(allele_len_peps)} (allele, len) groups in {time.time()-t0:.1f}s",
        flush=True,
    )

    # 3. Fan out across Modal CPUs
    t1 = time.time()
    n_chunks_per_key = {k: (len(v) + chunk_size - 1) // chunk_size for k, v in sorted_peps_map.items()}
    chunk_store: dict[tuple[str, int], list[tuple[np.ndarray, np.ndarray, np.ndarray] | None]] = {
        k: [None] * nc for k, nc in n_chunks_per_key.items()
    }
    done = 0
    for al, L, cidx, b_pred, b_hl, b_pr in score_chunk.starmap(tasks):
        chunk_store[(al, L)][cidx] = (
            np.frombuffer(b_pred, dtype=np.float32),
            np.frombuffer(b_hl, dtype=np.float32),
            np.frombuffer(b_pr, dtype=np.float32),
        )
        done += 1
        if done % 100 == 0 or done == len(tasks):
            print(f"  Completed {done}/{len(tasks)} chunks ({time.time()-t1:.1f}s)", flush=True)

    # 4. Assemble per-(allele, L) lookup dictionaries -> write per-cell Parquet files
    # Group by allele -> {peptide: idx} using sorted numpy array searchsorted (super low RAM & fast!)
    allele_arrays: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    unique_alleles = sorted({al for al, _ in sorted_peps_map})
    for al in unique_alleles:
        p_parts, pr_parts, hl_parts, pd_parts = [], [], [], []
        for L in (8, 9, 10, 11):
            key = (al, L)
            if key not in sorted_peps_map:
                continue
            p_parts.append(np.array(sorted_peps_map[key], dtype=object))
            pd_parts.append(np.concatenate([c[0] for c in chunk_store[key]]))  # type: ignore[index]
            hl_parts.append(np.concatenate([c[1] for c in chunk_store[key]]))  # type: ignore[index]
            pr_parts.append(np.concatenate([c[2] for c in chunk_store[key]]))  # type: ignore[index]
            del chunk_store[key]
        all_p = np.concatenate(p_parts)
        order = np.argsort(all_p)
        allele_arrays[al] = (
            all_p[order],
            np.concatenate(pd_parts)[order],
            np.concatenate(hl_parts)[order],
            np.concatenate(pr_parts)[order],
        )

    def _assemble_df(df: pd.DataFrame, alleles: list[str], ba_col: str | None) -> pd.DataFrame:
        n = len(df)
        peps = df["peptide"].to_numpy(dtype=object)
        lens = df["length"].to_numpy()
        valid_mask = (lens >= 8) & (lens <= 11)
        valid_idx = np.nonzero(valid_mask)[0]
        valid_peps = peps[valid_idx]

        best_pr = np.full(n, np.nan, dtype=np.float32)
        best_hl = np.full(n, np.nan, dtype=np.float32)
        best_pred = np.full(n, np.nan, dtype=np.float32)
        best_al = np.full(n, "", dtype=object)

        on_ba_pr = np.full(n, np.nan, dtype=np.float32)
        on_ba_hl = np.full(n, np.nan, dtype=np.float32)
        on_ba_pred = np.full(n, np.nan, dtype=np.float32)
        ba_alleles = df[ba_col].to_numpy(dtype=object) if ba_col and ba_col in df.columns else None

        cur_best_pr = np.full(len(valid_idx), np.inf, dtype=np.float32)
        cur_best_hl = np.full(len(valid_idx), np.nan, dtype=np.float32)
        cur_best_pred = np.full(len(valid_idx), np.nan, dtype=np.float32)
        cur_best_al = np.full(len(valid_idx), "", dtype=object)

        for al in alleles:
            ap, apd, ahl, apr = allele_arrays[al]
            pos = np.searchsorted(ap, valid_peps)
            ok = (pos < len(ap)) & (ap[np.minimum(pos, len(ap) - 1)] == valid_peps)
            pos_safe = np.minimum(pos, len(ap) - 1)
            pr_v = np.where(ok, apr[pos_safe], np.nan)
            hl_v = np.where(ok, ahl[pos_safe], np.nan)
            pd_v = np.where(ok, apd[pos_safe], np.nan)

            better = ok & np.isfinite(pr_v) & (
                (pr_v < cur_best_pr) | ((pr_v == cur_best_pr) & (hl_v > np.nan_to_num(cur_best_hl, nan=-1.0)))
            )
            cur_best_pr[better] = pr_v[better]
            cur_best_hl[better] = hl_v[better]
            cur_best_pred[better] = pd_v[better]
            cur_best_al[better] = al

            if ba_alleles is not None:
                m_ba = ok & (ba_alleles[valid_idx] == al)
                if np.any(m_ba):
                    tgt = valid_idx[m_ba]
                    on_ba_pr[tgt] = pr_v[m_ba]
                    on_ba_hl[tgt] = hl_v[m_ba]
                    on_ba_pred[tgt] = pd_v[m_ba]

        fin = np.isfinite(cur_best_pr)
        tgt_fin = valid_idx[fin]
        best_pr[tgt_fin] = cur_best_pr[fin]
        best_hl[tgt_fin] = cur_best_hl[fin]
        best_pred[tgt_fin] = cur_best_pred[fin]
        best_al[tgt_fin] = cur_best_al[fin]

        return pd.DataFrame({
            "peptide": df["peptide"].to_numpy(),
            "netmhcstabpan_pr": best_pr,
            "netmhcstabpan_hl": best_hl,
            "netmhcstabpan_pred": best_pred,
            "netmhcstabpan_best_allele": best_al,
            "netmhcstabpan_on_ba_allele_pr": on_ba_pr,
            "netmhcstabpan_on_ba_allele_hl": on_ba_hl,
            "netmhcstabpan_on_ba_allele_pred": on_ba_pred,
        })

    summary: dict[str, int] = {}
    for cell, df in cell_dfs.items():
        out_df = _assemble_df(df, CELL_ALLELES[cell], "nmp42_ba_best_allele")
        out_p = out_dir / f"{cell}_full_proteome_netmhcstabpan.parquet"
        out_df.to_parquet(out_p, index=False, compression="zstd")
        n_ok = int(out_df["netmhcstabpan_pr"].notna().sum())
        summary[f"{cell}_full"] = n_ok
        print(f"Wrote {out_p.name}: {len(out_df):,} rows ({n_ok:,} scored 8-11mers)", flush=True)

    for cell, df in som_dfs.items():
        ba_col = "nmp42_ba_best_allele" if "nmp42_ba_best_allele" in df.columns else ("netmhcpan_ba_best_allele" if "netmhcpan_ba_best_allele" in df.columns else None)
        out_df = _assemble_df(df, CELL_ALLELES[cell], ba_col)
        out_p = out_dir / f"{cell}_somatic_netmhcstabpan.parquet"
        out_df.to_parquet(out_p, index=False, compression="zstd")
        n_ok = int(out_df["netmhcstabpan_pr"].notna().sum())
        summary[f"{cell}_somatic"] = n_ok
        print(f"Wrote {out_p.name}: {len(out_df):,} rows ({n_ok:,} scored 8-11mers)", flush=True)

    vol.commit()
    print(f"ALL DONE in {time.time()-t0:.1f}s!", flush=True)
    return summary


@app.local_entrypoint()
def main():
    res = orchestrate_all.remote()
    print("NetMHCstabpan Modal summary:", res, flush=True)
