"""Multi-tool MHC Class II head-to-head benchmark on the 42-allele post-2024
human mono-allelic immunopeptidomics cohort (94,952 rows: 8,632 MS ligands +
86,320 Ensembl 115 decoys; 22 HLA-DR, 13 HLA-DQ, 7 HLA-DP).

Runs on ONE ephemeral GCP L4 GPU VM (`g2-standard-16`: 1x NVIDIA L4 24GB +
16 vCPUs + 64 GB RAM) in `us-central1` via `runplz gcp` (`use_docker=False`,
`on_finish="delete"`). Pulls inputs directly from
`gs://tsamerge-experiments-us-east1/shared/`, scores:
  1. CapHLA Class II (`CapHLA_EL` and `CapHLA_BA`, lengths 12-25)
  2. DeepMHCIIpro (`DeepMHCIIpro_EL` and `DeepMHCIIpro_BA`, lengths 12-21,
     across No-Flank, native 3-aa X-pad, and Alanine-padded termini)
  3. AEGIS (lengths 12-25)
  4. HLAIIPred (lengths 12-25)
  5. Graph-pMHC (`GraphPMHC`, lengths 12-25, across No-Flank, native 3-aa
     flanks with '$' termini, and Alanine-padded termini)
  6. MixMHC2pred 2.0.2 (lengths 12-21, across No-Context, native '-' termini,
     X-padded termini, and Alanine-padded termini, plus PWM score/%Rank)
  7. MEROPS Cathepsin L endolysosomal cleavage (allele-invariant, 3-aa flanks)

Writes `class2_2025_2026_multitool_all.parquet` and
`class2_2025_2026_multitool_telemetry.json` back to GCS and `$RUNPLZ_OUT`.

Usage:
    /Users/iskander/code/shared-virtual-env/bin/runplz gcp \
        docs/technical-report/scripts/runplz_class2_multitool_gcp.py
"""
from __future__ import annotations

import json
import os
import subprocess
import tarfile
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

from runplz import App, GcpConfig, Image

GCS_SHARED = "gs://tsamerge-experiments-us-east1/shared"
GCS_C2_DIR = f"{GCS_SHARED}/epitope-bench-cache-v1/netmhciipan_43_versions_v1"
GCS_INPUT = f"{GCS_C2_DIR}/class2_2025_2026_netmhciipan_43b_43h_43k.parquet"
GCS_OUT_PARQUET = f"{GCS_C2_DIR}/class2_2025_2026_multitool_all.parquet"
GCS_OUT_TELEMETRY = f"{GCS_C2_DIR}/class2_2025_2026_multitool_telemetry.json"
GCS_MIXMHC2PRED = f"{GCS_SHARED}/tools/mixmhc2pred_linux.tar.gz"

CANON_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")

app = App(
    "class2-42allele-multitool-bench",
    gcp_config=GcpConfig(
        project="lccc-rubinsteyn-vincent-labs",
        zone="us-east1-b",
        fallback_zones=("us-east1-c", "us-east1-d"),
        network="lccc-rubinsteyn-vincent-labs",
        subnet="lccc-rubinsteyn-vincent-labs",
        no_address=True,
        scopes="cloud-platform",
        image_project="ubuntu-os-accelerator-images",
        image_family="ubuntu-accelerator-2404-amd64-with-nvidia-595",
        boot_disk_gb=150,
        use_docker=False,
        on_finish="delete",
        max_runtime_seconds=5400,
    ),
)

image = (
    Image.from_registry("ubuntu:22.04")
    .apt_install("git", "ca-certificates", "libgomp1")
    .pip_install(
        "numpy>=2,<3",
        "pandas>=2.2",
        "pyarrow>=16.0",
        "torch>=2.4",
        "mhctools[hlaiipred]>=4.55.0",
    )
)


def _sanitize_flank(raw: str, *, allow_x: bool = True) -> str:
    s = (raw or "").strip().upper().replace("U", "C")
    allowed = CANON_AA | ({"X"} if allow_x else set())
    if allow_x:
        return "".join(ch if ch in allowed else "X" for ch in s)
    return "".join(ch for ch in s if ch in allowed)


def _pad_flanks(
    n_flanks: list[str],
    c_flanks: list[str],
    *,
    pad_char: str,
    width: int = 3,
    allow_x: bool = True,
) -> tuple[list[str], list[str]]:
    out_n: list[str] = []
    out_c: list[str] = []
    for nf, cf in zip(n_flanks, c_flanks, strict=True):
        nc = _sanitize_flank(nf, allow_x=allow_x)[-width:]
        cc = _sanitize_flank(cf, allow_x=allow_x)[:width]
        out_n.append(nc.rjust(width, pad_char))
        out_c.append(cc.ljust(width, pad_char))
    return out_n, out_c


def _extract_score_and_rank(pred_df: Any) -> tuple[Any, Any | None]:
    import numpy as np
    import pandas as pd

    score_col = None
    for cand in ("score", "value", "affinity"):
        if cand in pred_df.columns and pred_df[cand].notna().any():
            score_col = cand
            break
    if score_col is None:
        raise RuntimeError(f"Could not locate score column in {list(pred_df.columns)}")
    scores = pd.to_numeric(pred_df[score_col], errors="coerce").to_numpy(dtype=np.float32)
    ranks = None
    if "percentile_rank" in pred_df.columns and pred_df["percentile_rank"].notna().any():
        ranks = pd.to_numeric(pred_df["percentile_rank"], errors="coerce").to_numpy(dtype=np.float32)
    return scores, ranks


def _probe_supported_alleles(cls_factory, alleles: list[str]) -> tuple[list[str], dict[str, str]]:
    supported: list[str] = []
    unsupported: dict[str, str] = {}
    for a in alleles:
        try:
            cls_factory([a])
            supported.append(a)
        except Exception as exc:
            unsupported[a] = f"{type(exc).__name__}: {exc}"
    return supported, unsupported


def _run_mixmhc2pred_one_allele(
    exe_path: str,
    allele: str,
    cli_allele: str,
    row_indices: list[int],
    peptides: list[str],
    n_flanks: list[str],
    c_flanks: list[str],
) -> dict[str, Any]:
    import numpy as np
    import pandas as pd

    modes = [
        ("no_flank", None),
        ("dash", "-"),
        ("xpad", "X"),
        ("termA", "A"),
    ]
    res: dict[str, Any] = {
        "allele": allele,
        "cli_allele": cli_allele,
        "row_indices": row_indices,
        "version": "",
        "error": None,
        "modes": {},
    }
    with tempfile.TemporaryDirectory(prefix="mixmhc2_") as td:
        td_path = Path(td)
        for mode_name, pad_ch in modes:
            in_file = td_path / f"in_{mode_name}.txt"
            out_file = td_path / f"out_{mode_name}.txt"
            if pad_ch is None:
                in_file.write_text("\n".join(peptides) + "\n")
                cmd = [exe_path, "-i", str(in_file), "-o", str(out_file), "-a", cli_allele, "--no_context", "-e"]
            else:
                lines = []
                for pep, nf, cf in zip(peptides, n_flanks, c_flanks, strict=True):
                    nc = _sanitize_flank(nf, allow_x=True)[-3:].rjust(3, pad_ch)
                    cc = _sanitize_flank(cf, allow_x=True)[:3].ljust(3, pad_ch)
                    ctx = nc + pep[:3] + pep[-3:] + cc
                    lines.append(f"{pep}\t{ctx}")
                in_file.write_text("\n".join(lines) + "\n")
                cmd = [exe_path, "-i", str(in_file), "-o", str(out_file), "-a", cli_allele, "-e"]

            t0 = time.perf_counter()
            proc = subprocess.run(cmd, capture_output=True, text=True)
            elapsed = time.perf_counter() - t0
            if proc.returncode != 0 or not out_file.is_file():
                res["error"] = f"{mode_name}: rc={proc.returncode} stderr={proc.stderr[-300:]}"
                return res

            if not res["version"]:
                for line in out_file.read_text(errors="replace").splitlines():
                    if not line.startswith("#"):
                        break
                    if "MixMHC2pred" in line:
                        res["version"] = line.lstrip("# ").strip()
                        break

            tab = pd.read_csv(out_file, comment="#", sep="\t", na_values=["NA", "nan", ""])
            pr_col = f"%Rank_{cli_allele}"
            sc_col = f"Score_{cli_allele}"
            pwm_sc_col = f"ScorePWM_{cli_allele}"
            pwm_pr_col = f"%RankPWM_{cli_allele}"
            if pr_col not in tab.columns or sc_col not in tab.columns:
                res["error"] = f"{mode_name}: missing {pr_col}/{sc_col} in {list(tab.columns)}"
                return res
            res["modes"][mode_name] = {
                "score": pd.to_numeric(tab[sc_col], errors="coerce").to_numpy(dtype=np.float32),
                "pr": pd.to_numeric(tab[pr_col], errors="coerce").to_numpy(dtype=np.float32),
                "pwm_score": (
                    pd.to_numeric(tab[pwm_sc_col], errors="coerce").to_numpy(dtype=np.float32)
                    if pwm_sc_col in tab.columns
                    else None
                ),
                "pwm_pr": (
                    pd.to_numeric(tab[pwm_pr_col], errors="coerce").to_numpy(dtype=np.float32)
                    if pwm_pr_col in tab.columns
                    else None
                ),
                "elapsed_sec": elapsed,
            }
    return res


def _run_cmd(cmd: list[str], *, check: bool = True) -> subprocess.CompletedProcess:
    print(f"[cmd] {' '.join(cmd)}", flush=True)
    return subprocess.run(cmd, check=check)


def _gcs_download(uri: str, dest: Path) -> None:
    from google.cloud import storage

    bucket_name, blob_name = uri.removeprefix("gs://").split("/", 1)
    client = storage.Client()
    client.bucket(bucket_name).blob(blob_name).download_to_filename(str(dest))
    print(f"[gcs] downloaded {uri} -> {dest} ({dest.stat().st_size / 1e6:.2f} MB)", flush=True)


def _gcs_upload(src: Path, uri: str) -> None:
    from google.cloud import storage

    bucket_name, blob_name = uri.removeprefix("gs://").split("/", 1)
    client = storage.Client()
    client.bucket(bucket_name).blob(blob_name).upload_from_filename(str(src))
    print(f"[gcs] uploaded {src} -> {uri} ({src.stat().st_size / 1e6:.2f} MB)", flush=True)


@app.function(image=image, gpu=("T4", "L4"), min_cpu=8, min_memory=32, timeout=5400)
def main() -> None:
    import sys

    t0_total = time.perf_counter()
    # Native mode (use_docker=False) sets up torch + venv; install tool deps cleanly here.
    _run_cmd(["sudo", "apt-get", "install", "-y", "-qq", "git", "ca-certificates", "libgomp1"])
    _run_cmd([
        sys.executable, "-m", "pip", "install", "--quiet",
        "numpy>=2,<3", "pandas>=2.2", "pyarrow>=16.0",
        "google-cloud-storage", "mhctools[hlaiipred]>=4.55.0",
    ])

    import mhctools
    import numpy as np
    import pandas as pd
    import torch

    out_dir = Path(os.environ.get("RUNPLZ_OUT", "/tmp/class2_out"))
    out_dir.mkdir(parents=True, exist_ok=True)
    work = Path("/tmp/class2_work")
    work.mkdir(parents=True, exist_ok=True)

    device = "cuda" if torch.cuda.is_available() else "cpu"
    gpu_name = torch.cuda.get_device_name(0) if torch.cuda.is_available() else "cpu"
    print(f"[class2-gcp] python={sys.version.split()[0]} mhctools={mhctools.__version__} torch={torch.__version__} device={device} ({gpu_name})", flush=True)

    # Pull input parquet + MixMHC2pred tarball from GCS
    in_parquet = work / "input.parquet"
    mix_tgz = work / "mixmhc2pred_linux.tar.gz"
    _gcs_download(GCS_INPUT, in_parquet)
    _gcs_download(GCS_MIXMHC2PRED, mix_tgz)

    df = pd.read_parquet(in_parquet)
    df.insert(0, "row_idx", np.arange(len(df), dtype=np.int64))
    all_alleles = sorted(df["allele"].unique().tolist())
    print(f"[class2-gcp] Loaded {len(df):,} rows across {len(all_alleles)} alleles ({int(df['is_ms_hit'].sum()):,} MS hits)", flush=True)

    telemetry: dict[str, Any] = {
        "n_rows": int(len(df)),
        "n_alleles": int(len(all_alleles)),
        "n_positives": int(df["is_ms_hit"].sum()),
        "mhctools_version": mhctools.__version__,
        "torch_version": torch.__version__,
        "device": device,
        "gpu_name": gpu_name,
        "tools": {},
        "errors": {},
    }

    # Fetch model checkpoints cleanly (each isolated so one fetch failure never blocks others)
    for fetch_cmd in [
        ["mhctools", "fetch", "caphla"],
        ["mhctools", "fetch", "deepmhciipro"],
        ["mhctools", "fetch", "aegis"],
        ["mhctools", "fetch", "hlaiipred", "--runtime"],
        ["mhctools", "fetch", "graph-pmhc", "--accept-license"],
    ]:
        try:
            _run_cmd(fetch_cmd, check=True)
        except Exception as exc:
            print(f"[class2-gcp] WARNING fetch failed for {fetch_cmd}: {exc}", flush=True)

    # ------------------------------------------------------------------
    # 1. MixMHC2pred 2.0.2 (16-CPU parallel across 42 alleles, 4 flank modes)
    # ------------------------------------------------------------------
    try:
        from mhctools.mixmhc2pred import to_mixmhc2pred_allele

        mix_dir = work / "mixmhc2pred_pkg"
        mix_dir.mkdir(parents=True, exist_ok=True)
        with tarfile.open(mix_tgz, "r:gz") as tf:
            tf.extractall(mix_dir)
        exe_candidates = list(mix_dir.rglob("MixMHC2pred_unix"))
        if not exe_candidates:
            raise RuntimeError("MixMHC2pred_unix missing from tarball")
        exe_path = str(exe_candidates[0])
        os.chmod(exe_path, 0o755)

        for col in (
            "mixmhc2pred_el_no_flank",
            "mixmhc2pred_el_pr_no_flank",
            "mixmhc2pred_el",
            "mixmhc2pred_el_pr",
            "mixmhc2pred_el_xpad",
            "mixmhc2pred_el_pr_xpad",
            "mixmhc2pred_el_termA",
            "mixmhc2pred_el_pr_termA",
            "mixmhc2pred_pwm_score",
            "mixmhc2pred_pwm_pr",
        ):
            df[col] = np.float32(np.nan)

        sub = df[df["peptide"].str.len().between(12, 21)]
        tasks = []
        for allele, grp in sub.groupby("allele", sort=True):
            tasks.append((
                exe_path,
                str(allele),
                to_mixmhc2pred_allele(str(allele)),
                grp["row_idx"].to_numpy(dtype=np.int64).tolist(),
                grp["peptide"].tolist(),
                grp["n_flank_3"].fillna("").astype(str).tolist(),
                grp["c_flank_3"].fillna("").astype(str).tolist(),
            ))
        t0 = time.perf_counter()
        sup, unsup = [], {}
        ver_banner = ""
        mode_cpu = {"no_flank": 0.0, "dash": 0.0, "xpad": 0.0, "termA": 0.0}
        with ProcessPoolExecutor(max_workers=16) as ex:
            for fut in as_completed([ex.submit(_run_mixmhc2pred_one_allele, *t) for t in tasks]):
                r = fut.result()
                if r["error"]:
                    unsup[r["allele"]] = r["error"]
                    continue
                sup.append(r["allele"])
                if r["version"] and not ver_banner:
                    ver_banner = r["version"]
                idx = np.asarray(r["row_indices"], dtype=np.int64)
                m = r["modes"]
                df.loc[idx, "mixmhc2pred_el_no_flank"] = m["no_flank"]["score"]
                df.loc[idx, "mixmhc2pred_el_pr_no_flank"] = m["no_flank"]["pr"]
                df.loc[idx, "mixmhc2pred_el"] = m["dash"]["score"]
                df.loc[idx, "mixmhc2pred_el_pr"] = m["dash"]["pr"]
                df.loc[idx, "mixmhc2pred_el_xpad"] = m["xpad"]["score"]
                df.loc[idx, "mixmhc2pred_el_pr_xpad"] = m["xpad"]["pr"]
                df.loc[idx, "mixmhc2pred_el_termA"] = m["termA"]["score"]
                df.loc[idx, "mixmhc2pred_el_pr_termA"] = m["termA"]["pr"]
                if m["dash"]["pwm_score"] is not None:
                    df.loc[idx, "mixmhc2pred_pwm_score"] = m["dash"]["pwm_score"]
                if m["dash"]["pwm_pr"] is not None:
                    df.loc[idx, "mixmhc2pred_pwm_pr"] = m["dash"]["pwm_pr"]
                for k in mode_cpu:
                    mode_cpu[k] += float(m[k]["elapsed_sec"])
        wall = time.perf_counter() - t0
        n_sc = int(df["mixmhc2pred_el"].notna().sum())
        telemetry["tools"]["mixmhc2pred"] = {
            "version_banner": ver_banner,
            "n_alleles_supported": len(sup),
            "unsupported_alleles": unsup,
            "n_rows_scored": n_sc,
            "wall_sec_all_4modes_16cpu": round(wall, 2),
            "cpu_sec_per_mode_1core": {k: round(v, 2) for k, v in mode_cpu.items()},
            "dash_pairs_per_sec_1core": round(n_sc / max(mode_cpu["dash"], 1e-6), 1),
            "no_flank_pairs_per_sec_1core": round(n_sc / max(mode_cpu["no_flank"], 1e-6), 1),
        }
        print(f"[class2-gcp] DONE MixMHC2pred: {telemetry['tools']['mixmhc2pred']}", flush=True)
    except Exception as exc:
        telemetry["errors"]["mixmhc2pred"] = f"{type(exc).__name__}: {exc}"
        print(f"[class2-gcp] FAILED MixMHC2pred: {exc}", flush=True)

    # ------------------------------------------------------------------
    # 2. CapHLA Class II (EL + BA, lengths 12-25)
    # ------------------------------------------------------------------
    try:
        from mhctools import CapHLA_BA, CapHLA_EL

        sup, unsup = _probe_supported_alleles(lambda al: CapHLA_EL(alleles=al, device=device), all_alleles)
        mask = df["allele"].isin(sup) & df["peptide"].str.len().between(7, 25)
        sub = df.loc[mask]
        idx = sub["row_idx"].to_numpy(dtype=np.int64)
        peps = sub["peptide"].tolist()
        als = sub["allele"].tolist()

        df["caphla_el"] = np.float32(np.nan)
        df["caphla_el_pr"] = np.float32(np.nan)
        df["caphla_ba"] = np.float32(np.nan)

        t0 = time.perf_counter()
        el_pred = CapHLA_EL(alleles=sup, device=device)
        el_df = el_pred.predict_pairs_dataframe(peps, als)
        t_el = time.perf_counter() - t0
        sc, rk = _extract_score_and_rank(el_df)
        df.loc[idx, "caphla_el"] = sc
        if rk is not None:
            df.loc[idx, "caphla_el_pr"] = rk

        t1 = time.perf_counter()
        ba_pred = CapHLA_BA(alleles=sup, device=device)
        ba_df = ba_pred.predict_pairs_dataframe(peps, als)
        t_ba = time.perf_counter() - t1
        sc_ba, _ = _extract_score_and_rank(ba_df)
        df.loc[idx, "caphla_ba"] = sc_ba

        telemetry["tools"]["caphla"] = {
            "predictor_version": getattr(el_pred, "predictor_version", None),
            "n_alleles_supported": len(sup),
            "unsupported_alleles": unsup,
            "n_rows_scored": int(len(sub)),
            "el_elapsed_sec": round(t_el, 2),
            "el_pairs_per_sec": round(len(sub) / max(t_el, 1e-6), 1),
            "ba_elapsed_sec": round(t_ba, 2),
            "ba_pairs_per_sec": round(len(sub) / max(t_ba, 1e-6), 1),
        }
        print(f"[class2-gcp] DONE CapHLA: {telemetry['tools']['caphla']}", flush=True)
    except Exception as exc:
        telemetry["errors"]["caphla"] = f"{type(exc).__name__}: {exc}"
        print(f"[class2-gcp] FAILED CapHLA: {exc}", flush=True)

    # ------------------------------------------------------------------
    # 3. DeepMHCIIpro (EL & BA across No-Flank, Native X-Pad, Alanine-Pad, lengths 12-21)
    # ------------------------------------------------------------------
    try:
        from mhctools import DeepMHCIIpro_BA, DeepMHCIIpro_EL

        sup, unsup = _probe_supported_alleles(lambda al: DeepMHCIIpro_EL(alleles=al, device=device), all_alleles)
        mask = df["allele"].isin(sup) & df["peptide"].str.len().between(9, 21)
        sub = df.loc[mask]
        idx = sub["row_idx"].to_numpy(dtype=np.int64)
        peps = sub["peptide"].tolist()
        als = sub["allele"].tolist()
        raw_nf = sub["n_flank_3"].fillna("").astype(str).tolist()
        raw_cf = sub["c_flank_3"].fillna("").astype(str).tolist()
        nat_nf = [_sanitize_flank(x, allow_x=True) for x in raw_nf]
        nat_cf = [_sanitize_flank(x, allow_x=True) for x in raw_cf]
        ta_nf, ta_cf = _pad_flanks(raw_nf, raw_cf, pad_char="A", width=3, allow_x=True)

        for col in (
            "deepmhciipro_el_no_flank",
            "deepmhciipro_el_pr_no_flank",
            "deepmhciipro_el",
            "deepmhciipro_el_pr",
            "deepmhciipro_el_termA",
            "deepmhciipro_el_pr_termA",
            "deepmhciipro_ba_no_flank",
            "deepmhciipro_ba",
            "deepmhciipro_ba_termA",
        ):
            df[col] = np.float32(np.nan)

        timings: dict[str, Any] = {}
        t0 = time.perf_counter()
        p_nf = DeepMHCIIpro_EL(alleles=sup, use_context=False, device=device)
        df_nf = p_nf.predict_pairs_dataframe(peps, als)
        t_nf = time.perf_counter() - t0
        sc, rk = _extract_score_and_rank(df_nf)
        df.loc[idx, "deepmhciipro_el_no_flank"] = sc
        if rk is not None:
            df.loc[idx, "deepmhciipro_el_pr_no_flank"] = rk
        timings["el_no_flank_sec"] = round(t_nf, 2)
        timings["el_no_flank_pairs_per_sec"] = round(len(sub) / max(t_nf, 1e-6), 1)

        t0 = time.perf_counter()
        p_fl = DeepMHCIIpro_EL(alleles=sup, use_context=True, device=device)
        df_fl = p_fl.predict_pairs_dataframe(peps, als, n_flanks=nat_nf, c_flanks=nat_cf)
        t_fl = time.perf_counter() - t0
        sc, rk = _extract_score_and_rank(df_fl)
        df.loc[idx, "deepmhciipro_el"] = sc
        if rk is not None:
            df.loc[idx, "deepmhciipro_el_pr"] = rk
        timings["el_flank_xpad_sec"] = round(t_fl, 2)
        timings["el_flank_xpad_pairs_per_sec"] = round(len(sub) / max(t_fl, 1e-6), 1)

        t0 = time.perf_counter()
        df_ta = p_fl.predict_pairs_dataframe(peps, als, n_flanks=ta_nf, c_flanks=ta_cf)
        t_ta = time.perf_counter() - t0
        sc, rk = _extract_score_and_rank(df_ta)
        df.loc[idx, "deepmhciipro_el_termA"] = sc
        if rk is not None:
            df.loc[idx, "deepmhciipro_el_pr_termA"] = rk
        timings["el_flank_termA_sec"] = round(t_ta, 2)

        t0 = time.perf_counter()
        p_ba_nf = DeepMHCIIpro_BA(alleles=sup, use_context=False, device=device)
        sc, _ = _extract_score_and_rank(p_ba_nf.predict_pairs_dataframe(peps, als))
        df.loc[idx, "deepmhciipro_ba_no_flank"] = sc
        p_ba_fl = DeepMHCIIpro_BA(alleles=sup, use_context=True, device=device)
        sc, _ = _extract_score_and_rank(p_ba_fl.predict_pairs_dataframe(peps, als, n_flanks=nat_nf, c_flanks=nat_cf))
        df.loc[idx, "deepmhciipro_ba"] = sc
        sc, _ = _extract_score_and_rank(p_ba_fl.predict_pairs_dataframe(peps, als, n_flanks=ta_nf, c_flanks=ta_cf))
        df.loc[idx, "deepmhciipro_ba_termA"] = sc
        timings["ba_all_3modes_sec"] = round(time.perf_counter() - t0, 2)

        telemetry["tools"]["deepmhciipro"] = {
            "predictor_version": getattr(p_fl, "predictor_version", None),
            "n_alleles_supported": len(sup),
            "unsupported_alleles": unsup,
            "n_rows_scored": int(len(sub)),
            "length_range": [9, 21],
            "timings": timings,
        }
        print(f"[class2-gcp] DONE DeepMHCIIpro: {telemetry['tools']['deepmhciipro']}", flush=True)
    except Exception as exc:
        telemetry["errors"]["deepmhciipro"] = f"{type(exc).__name__}: {exc}"
        print(f"[class2-gcp] FAILED DeepMHCIIpro: {exc}", flush=True)

    # ------------------------------------------------------------------
    # 4. AEGIS (lengths 12-25)
    # ------------------------------------------------------------------
    try:
        from mhctools import AEGIS

        sup, unsup = _probe_supported_alleles(lambda al: AEGIS(alleles=al, device=device), all_alleles)
        mask = df["allele"].isin(sup) & df["peptide"].str.len().between(9, 33)
        sub = df.loc[mask]
        idx = sub["row_idx"].to_numpy(dtype=np.int64)
        df["aegis_el"] = np.float32(np.nan)
        df["aegis_el_pr"] = np.float32(np.nan)

        t0 = time.perf_counter()
        pred = AEGIS(alleles=sup, device=device)
        res_df = pred.predict_pairs_dataframe(sub["peptide"].tolist(), sub["allele"].tolist())
        elapsed = time.perf_counter() - t0
        sc, rk = _extract_score_and_rank(res_df)
        df.loc[idx, "aegis_el"] = sc
        if rk is not None:
            df.loc[idx, "aegis_el_pr"] = rk

        telemetry["tools"]["aegis"] = {
            "predictor_version": getattr(pred, "predictor_version", None),
            "n_alleles_supported": len(sup),
            "unsupported_alleles": unsup,
            "n_rows_scored": int(len(sub)),
            "elapsed_sec": round(elapsed, 2),
            "pairs_per_sec": round(len(sub) / max(elapsed, 1e-6), 1),
        }
        print(f"[class2-gcp] DONE AEGIS: {telemetry['tools']['aegis']}", flush=True)
    except Exception as exc:
        telemetry["errors"]["aegis"] = f"{type(exc).__name__}: {exc}"
        print(f"[class2-gcp] FAILED AEGIS: {exc}", flush=True)

    # ------------------------------------------------------------------
    # 5. HLAIIPred (lengths 12-25)
    # ------------------------------------------------------------------
    try:
        from mhctools import HLAIIPred

        sup, unsup = _probe_supported_alleles(lambda al: HLAIIPred(alleles=al, device=device), all_alleles)
        mask = df["allele"].isin(sup) & df["peptide"].str.len().between(8, 30)
        sub = df.loc[mask]
        idx = sub["row_idx"].to_numpy(dtype=np.int64)
        df["hlaiipred_el"] = np.float32(np.nan)
        df["hlaiipred_el_pr"] = np.float32(np.nan)

        t0 = time.perf_counter()
        pred = HLAIIPred(alleles=sup, device=device)
        res_df = pred.predict_pairs_dataframe(sub["peptide"].tolist(), sub["allele"].tolist())
        elapsed = time.perf_counter() - t0
        sc, rk = _extract_score_and_rank(res_df)
        df.loc[idx, "hlaiipred_el"] = sc
        if rk is not None:
            df.loc[idx, "hlaiipred_el_pr"] = rk

        telemetry["tools"]["hlaiipred"] = {
            "predictor_version": getattr(pred, "predictor_version", None),
            "n_alleles_supported": len(sup),
            "unsupported_alleles": unsup,
            "n_rows_scored": int(len(sub)),
            "elapsed_sec": round(elapsed, 2),
            "pairs_per_sec": round(len(sub) / max(elapsed, 1e-6), 1),
        }
        print(f"[class2-gcp] DONE HLAIIPred: {telemetry['tools']['hlaiipred']}", flush=True)
    except Exception as exc:
        telemetry["errors"]["hlaiipred"] = f"{type(exc).__name__}: {exc}"
        print(f"[class2-gcp] FAILED HLAIIPred: {exc}", flush=True)

    # ------------------------------------------------------------------
    # 6. Graph-pMHC (No-Flank, Native 3-aa Flanks, Alanine-Pad, lengths 12-25)
    # ------------------------------------------------------------------
    try:
        from mhctools import GraphPMHC

        sup, unsup = _probe_supported_alleles(lambda al: GraphPMHC(alleles=al, device=device), all_alleles)
        mask = df["allele"].isin(sup) & df["peptide"].str.len().between(9, 30)
        sub = df.loc[mask]
        idx = sub["row_idx"].to_numpy(dtype=np.int64)
        peps = sub["peptide"].tolist()
        als = sub["allele"].tolist()
        raw_nf = sub["n_flank_3"].fillna("").astype(str).tolist()
        raw_cf = sub["c_flank_3"].fillna("").astype(str).tolist()
        nat_nf = [_sanitize_flank(x, allow_x=False) for x in raw_nf]
        nat_cf = [_sanitize_flank(x, allow_x=False) for x in raw_cf]
        ta_nf, ta_cf = _pad_flanks(raw_nf, raw_cf, pad_char="A", width=3, allow_x=False)

        for col in (
            "graph_pmhc_el_no_flank",
            "graph_pmhc_el_pr_no_flank",
            "graph_pmhc_el",
            "graph_pmhc_el_pr",
            "graph_pmhc_el_termA",
            "graph_pmhc_el_pr_termA",
        ):
            df[col] = np.float32(np.nan)

        pred = GraphPMHC(alleles=sup, device=device)
        timings_g: dict[str, Any] = {}

        t0 = time.perf_counter()
        df_nf = pred.predict_pairs_dataframe(peps, als)
        t_nf = time.perf_counter() - t0
        sc, rk = _extract_score_and_rank(df_nf)
        df.loc[idx, "graph_pmhc_el_no_flank"] = sc
        if rk is not None:
            df.loc[idx, "graph_pmhc_el_pr_no_flank"] = rk
        timings_g["no_flank_sec"] = round(t_nf, 2)
        timings_g["no_flank_pairs_per_sec"] = round(len(sub) / max(t_nf, 1e-6), 1)

        t0 = time.perf_counter()
        df_fl = pred.predict_pairs_dataframe(peps, als, n_flanks=nat_nf, c_flanks=nat_cf)
        t_fl = time.perf_counter() - t0
        sc, rk = _extract_score_and_rank(df_fl)
        df.loc[idx, "graph_pmhc_el"] = sc
        if rk is not None:
            df.loc[idx, "graph_pmhc_el_pr"] = rk
        timings_g["flank_native_sec"] = round(t_fl, 2)
        timings_g["flank_native_pairs_per_sec"] = round(len(sub) / max(t_fl, 1e-6), 1)

        t0 = time.perf_counter()
        df_ta = pred.predict_pairs_dataframe(peps, als, n_flanks=ta_nf, c_flanks=ta_cf)
        t_ta = time.perf_counter() - t0
        sc, rk = _extract_score_and_rank(df_ta)
        df.loc[idx, "graph_pmhc_el_termA"] = sc
        if rk is not None:
            df.loc[idx, "graph_pmhc_el_pr_termA"] = rk
        timings_g["flank_termA_sec"] = round(t_ta, 2)

        telemetry["tools"]["graph_pmhc"] = {
            "predictor_version": getattr(pred, "predictor_version", None),
            "n_alleles_supported": len(sup),
            "unsupported_alleles": unsup,
            "n_rows_scored": int(len(sub)),
            "timings": timings_g,
        }
        print(f"[class2-gcp] DONE Graph-pMHC: {telemetry['tools']['graph_pmhc']}", flush=True)
    except Exception as exc:
        telemetry["errors"]["graph_pmhc"] = f"{type(exc).__name__}: {exc}"
        print(f"[class2-gcp] FAILED Graph-pMHC: {exc}", flush=True)

    # ------------------------------------------------------------------
    # 7. MEROPS Cathepsin L Endolysosomal Cleavage
    # ------------------------------------------------------------------
    try:
        from mhctools import MEROPSCleavage

        t0 = time.perf_counter()
        nf_clean = [_sanitize_flank(x, allow_x=False) for x in df["n_flank_3"].fillna("").astype(str)]
        cf_clean = [_sanitize_flank(x, allow_x=False) for x in df["c_flank_3"].fillna("").astype(str)]
        ctx_df = pd.DataFrame({"peptide": df["peptide"], "nf": nf_clean, "cf": cf_clean})
        uniq = ctx_df.drop_duplicates().reset_index(drop=True)
        model = MEROPSCleavage()
        ctsl_c = np.full(len(uniq), np.nan, dtype=np.float32)
        ctsl_n = np.full(len(uniq), np.nan, dtype=np.float32)
        if hasattr(model, "predict_peptides"):
            preds = model.predict_peptides(uniq["peptide"].tolist(), n_flanks=uniq["nf"].tolist(), c_flanks=uniq["cf"].tolist())
            for i, pr in enumerate(preds):
                ctsl_c[i] = getattr(pr, "c_term_score", np.nan)
                ctsl_n[i] = getattr(pr, "n_term_score", np.nan)
        elif hasattr(model, "predict"):
            preds = model.predict(uniq["peptide"].tolist(), n_flanks=uniq["nf"].tolist(), c_flanks=uniq["cf"].tolist())
            for i, pr in enumerate(preds):
                p0 = pr.preds[0] if getattr(pr, "preds", None) else None
                ctsl_c[i] = getattr(p0, "score", getattr(p0, "value", np.nan)) if p0 is not None else np.nan
        uniq["merops_ctsl_cterm"] = ctsl_c
        uniq["merops_ctsl_nterm"] = ctsl_n
        uniq["merops_ctsl_nc_mean"] = np.nanmean(np.vstack([ctsl_c, ctsl_n]), axis=0).astype(np.float32)
        m_df = ctx_df.merge(uniq, on=["peptide", "nf", "cf"], how="left")
        df["merops_ctsl_cterm"] = m_df["merops_ctsl_cterm"].to_numpy(dtype=np.float32)
        df["merops_ctsl_nterm"] = m_df["merops_ctsl_nterm"].to_numpy(dtype=np.float32)
        df["merops_ctsl_nc_mean"] = m_df["merops_ctsl_nc_mean"].to_numpy(dtype=np.float32)
        telemetry["tools"]["merops"] = {
            "n_unique_contexts": int(len(uniq)),
            "n_scored_cterm": int(np.isfinite(df["merops_ctsl_cterm"]).sum()),
            "elapsed_sec": round(time.perf_counter() - t0, 2),
        }
        print(f"[class2-gcp] DONE MEROPS: {telemetry['tools']['merops']}", flush=True)
    except Exception as exc:
        telemetry["errors"]["merops"] = f"{type(exc).__name__}: {exc}"
        print(f"[class2-gcp] FAILED MEROPS: {exc}", flush=True)

    # Save & upload results to GCS + $RUNPLZ_OUT
    df = df.drop(columns=["row_idx"])
    telemetry["total_wall_sec"] = round(time.perf_counter() - t0_total, 2)
    telemetry["output_columns"] = list(df.columns)

    local_pq = out_dir / "class2_2025_2026_multitool_all.parquet"
    local_tel = out_dir / "class2_2025_2026_multitool_telemetry.json"
    df.to_parquet(local_pq, index=False, compression="zstd")
    local_tel.write_text(json.dumps(telemetry, indent=2) + "\n")

    _gcs_upload(local_pq, GCS_OUT_PARQUET)
    _gcs_upload(local_tel, GCS_OUT_TELEMETRY)
    print(f"[class2-gcp] ALL DONE in {telemetry['total_wall_sec']:.1f}s -> {GCS_OUT_PARQUET}", flush=True)


if __name__ == "__main__":
    main()
