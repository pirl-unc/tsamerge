"""Score NetMHCpan 4.2c vs. 4.2f (with and without 3-aa flanks) across all 6
cancer cell lines' full Ensembl 115 proteomes (11.1M rows), all 86,358
COLO829/HCC1395 somatic mutant candidates (per-allele), all 367,783 delta
multi-context flanking occurrences, a 10,000-peptide 4.2c/4.2e/4.2f Linux
parity audit, AND NetMHCIIpan 4.3b vs. 4.3h vs. 4.3k (plain vs. flanked) across
recent 2025-2026 human mono-allelic Class II MS cohorts.

Runs on one ephemeral 224-vCPU GCP VM in us-east1 via `runplz gcp` (~15 min),
reads inputs directly from `gs://tsamerge-experiments-us-east1/shared/`, writes
all outputs back to GCS (and `$RUNPLZ_OUT`), and deletes the VM automatically.

Usage:
    runplz gcp docs/technical-report/scripts/runplz_netmhc_minor_versions_gcp.py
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
GCS_CACHE = f"{GCS_SHARED}/epitope-bench-cache-v1"
GCS_TOOLS = f"{GCS_SHARED}/tools"

app = App(
    "netmhc-minor-versions-flanks",
    gcp_config=GcpConfig(
        project="lccc-rubinsteyn-vincent-labs",
        zone="us-east1-b",
        fallback_zones=("us-east1-c", "us-east1-d"),
        machine_type="n2d-standard-224",
        network="lccc-rubinsteyn-vincent-labs",
        subnet="lccc-rubinsteyn-vincent-labs",
        no_address=True,
        scopes="https://www.googleapis.com/auth/devstorage.read_write",
        boot_disk_gb=150,
        use_docker=False,
        on_finish="delete",
        max_runtime_seconds=7200,
    ),
)

image = (
    Image.from_registry("ubuntu:24.04")
    .apt_install("tcsh", "gawk")
    .pip_install("numpy>=2,<3", "pandas>=2.2", "pyarrow>=16.0")
)

CELL_FILE_TAG = {
    "TC-797": "TC_797",
    "10-15": "10_15",
    "14169": "14169",
    "PER403": "PER403",
    "COLO829": "COLO829",
    "HCC1395": "HCC1395",
}

CELL_ALLELES = {
    "TC-797": ["HLA-A*02:01", "HLA-B*07:06", "HLA-B*18:01", "HLA-C*05:01", "HLA-C*07:02"],
    "10-15": ["HLA-A*02:01", "HLA-A*03:01", "HLA-B*27:02", "HLA-B*35:01", "HLA-C*02:02", "HLA-C*03:03"],
    "14169": ["HLA-A*02:01", "HLA-A*29:02", "HLA-B*07:02", "HLA-B*44:02", "HLA-C*05:01", "HLA-C*07:02"],
    "PER403": ["HLA-A*02:01", "HLA-A*24:02", "HLA-B*08:01", "HLA-B*35:01", "HLA-C*04:01", "HLA-C*07:01"],
    "COLO829": ["HLA-A*01:01", "HLA-B*08:01", "HLA-B*40:02", "HLA-C*03:04", "HLA-C*07:01"],
    "HCC1395": ["HLA-A*29:02", "HLA-B*08:01", "HLA-B*45:01", "HLA-C*06:02", "HLA-C*07:01"],
}

LOST_ALLELES = {
    "TC-797": set(),
    "10-15": {"HLA-B*27:02"},
    "14169": set(),
    "PER403": {"HLA-B*08:01"},
    "COLO829": {"HLA-B*08:01", "HLA-C*07:01"},
    "HCC1395": set(),
}

MASK_BIT_TO_CELL = {
    1: "COLO829",
    2: "HCC1395",
    4: "TC-797",
    8: "10-15",
    16: "14169",
    32: "PER403",
}

CANON_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def encode_netmhc_context(peptide: str, n_flank: str, c_flank: str) -> str:
    """Encode 12-aa DTU NetMHCpan/NetMHCIIpan context (n3 + pep[:3] + pep[-3:] + c3)."""
    nf = (n_flank or "").strip().upper().split("*")[-1][-3:]
    cf = (c_flank or "").strip().upper().split("*")[0][:3]
    nf = "".join(ch if ch in CANON_AA else "X" for ch in nf).rjust(3, "X")
    cf = "".join(ch if ch in CANON_AA else "X" for ch in cf).ljust(3, "X")
    return nf + peptide[:3] + peptide[-3:] + cf


def extract_tool(tgz_path: Path, dest_dir: Path, binary_name: str, expected_banner: str) -> Path:
    dest_dir.mkdir(parents=True, exist_ok=True)
    with tarfile.open(tgz_path, "r:gz") as tf:
        tf.extractall(dest_dir)
    bin_dir = dest_dir / "Linux_x86_64" / "bin"
    for exe in bin_dir.iterdir():
        if exe.is_file():
            os.chmod(exe, 0o755)
    plat_data = dest_dir / "Linux_x86_64" / "data"
    if not plat_data.exists():
        os.symlink("../data", plat_data)
    ver = (dest_dir / "data" / "version").read_text().strip()
    if ver != expected_banner:
        raise RuntimeError(f"Expected {expected_banner!r} in {dest_dir}, got {ver!r}")
    exe_path = bin_dir / binary_name
    if not exe_path.exists():
        raise FileNotFoundError(exe_path)
    return dest_dir


def nmp1_env(root: Path) -> tuple[str, dict[str, str]]:
    return (
        str(root / "Linux_x86_64" / "bin" / "netMHCpan-4.2"),
        {
            **os.environ,
            "NMHOME": str(root),
            "NETMHCpan": str(root / "Linux_x86_64"),
            "TMPDIR": "/tmp",
        },
    )


def nmp2_env(root: Path, version: str) -> tuple[str, dict[str, str]]:
    env = {**os.environ, "NMHOME": str(root), "TMPDIR": "/tmp"}
    if version == "4.3k":
        env["NETMHCIIpan"] = str(root / "Linux_x86_64")
        env["DTUIBSWWW"] = "services"
        env.pop("NetMHCIIpanPLAT", None)
    else:
        env["NETMHCIIpan"] = str(root)
        env["NetMHCIIpanPLAT"] = str(root / "Linux_x86_64")
    return str(root / "Linux_x86_64" / "bin" / "NetMHCIIpan-4.3"), env


def run_nmp1_chunk_best(args: tuple) -> tuple[int, dict[str, Any]]:
    """Worker: run one chunk of peptides through NetMHCpan and reduce to germline + active best."""
    import numpy as np

    chunk_idx, version, tool_root_str, flanked, peps, nf, cf, alleles_canon, lost_alleles = args
    nmp_bin, env = nmp1_env(Path(tool_root_str))
    n = len(peps)
    alleles_nmp = [a.replace("*", "") for a in alleles_canon]
    canon_set = set(alleles_canon)
    nmp_to_canon = dict(zip(alleles_nmp, alleles_canon, strict=True))
    al_arg = ",".join(alleles_nmp)
    n_al = len(alleles_canon)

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

    expected_ver = f"# NetMHCpan version {version}"
    expected_mode = "# Prediction Mode: EL+BA with Context" if flanked else "# Prediction Mode: EL+BA"
    bs = 2500

    with tempfile.TemporaryDirectory(prefix=f"nmp1-{version}-") as td:
        td_path = Path(td)
        for lo in range(0, n, bs):
            hi = min(lo + bs, n)
            n_b = hi - lo
            infile = td_path / f"in_{lo}.txt"
            if flanked:
                lines = [f"{peps[i]} {encode_netmhc_context(peps[i], nf[i], cf[i])}" for i in range(lo, hi)]
                infile.write_text("\n".join(lines) + "\n")
                cmd = [nmp_bin, "-BA", "-inptype", "2", "-context", "-f", str(infile), "-a", al_arg]
            else:
                infile.write_text("\n".join(peps[lo:hi]) + "\n")
                cmd = [nmp_bin, "-BA", "-p", str(infile), "-a", al_arg]

            res = subprocess.run(cmd, env=env, capture_output=True, text=True)
            if res.returncode != 0:
                raise RuntimeError(f"NetMHCpan {version} (flanked={flanked}) failed rc={res.returncode}: {res.stderr[-400:]}")

            saw_ver = False
            saw_mode = False
            seen = 0
            for line in res.stdout.splitlines():
                if not saw_ver and line.startswith("# NetMHCpan version"):
                    if line.strip() != expected_ver:
                        raise RuntimeError(f"Expected {expected_ver!r}, got {line.strip()!r}")
                    saw_ver = True
                    continue
                if not saw_mode and line.startswith("# Prediction Mode:"):
                    if line.strip() != expected_mode:
                        raise RuntimeError(f"Expected {expected_mode!r}, got {line.strip()!r}")
                    saw_mode = True
                    continue
                parts = line.split()
                if len(parts) < 16 or not parts[0].isdigit():
                    continue
                idx = lo + int(parts[0]) - 1
                al_raw = parts[1]
                al_c = al_raw if al_raw in canon_set else nmp_to_canon.get(al_raw.replace("*", ""), al_raw)
                sc_el = float(parts[11])
                rk_el = float(parts[12])
                rk_ba = float(parts[14])
                aff_nm = float(parts[15])
                seen += 1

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

            if not saw_ver or not saw_mode or seen != n_b * n_al:
                raise RuntimeError(f"NetMHCpan {version} validation failed: ver={saw_ver} mode={saw_mode} seen={seen}/{n_b*n_al}")

    return chunk_idx, {
        "el": el_sc,
        "el_pr": el_pr,
        "el_best_allele": el_al,
        "ba": ba_nm,
        "ba_pr": ba_pr,
        "ba_best_allele": ba_al,
        "active_el_pr": act_el_pr,
        "active_el_best_allele": act_el_al,
        "active_ba_pr": act_ba_pr,
        "active_ba_best_allele": act_ba_al,
    }


def run_nmp1_chunk_per_allele(args: tuple) -> tuple[int, Any, Any, Any, Any]:
    """Worker: run one chunk of peptides through NetMHCpan and return dense (n, n_al) float32 matrices."""
    import numpy as np

    chunk_idx, version, tool_root_str, flanked, peps, nf, cf, alleles_canon = args
    nmp_bin, env = nmp1_env(Path(tool_root_str))
    n = len(peps)
    n_al = len(alleles_canon)
    alleles_nmp = [a.replace("*", "") for a in alleles_canon]
    al_to_j = {a: j for j, a in enumerate(alleles_canon)}
    for an, ac in zip(alleles_nmp, alleles_canon, strict=True):
        al_to_j[an] = al_to_j[ac]
    al_arg = ",".join(alleles_nmp)

    el_sc = np.full((n, n_al), np.nan, dtype=np.float32)
    el_pr = np.full((n, n_al), np.nan, dtype=np.float32)
    ba_nm = np.full((n, n_al), np.nan, dtype=np.float32)
    ba_pr = np.full((n, n_al), np.nan, dtype=np.float32)

    expected_ver = f"# NetMHCpan version {version}"
    expected_mode = "# Prediction Mode: EL+BA with Context" if flanked else "# Prediction Mode: EL+BA"
    bs = 2500

    with tempfile.TemporaryDirectory(prefix=f"nmp1pa-{version}-") as td:
        td_path = Path(td)
        for lo in range(0, n, bs):
            hi = min(lo + bs, n)
            n_b = hi - lo
            infile = td_path / f"in_{lo}.txt"
            if flanked:
                lines = [f"{peps[i]} {encode_netmhc_context(peps[i], nf[i], cf[i])}" for i in range(lo, hi)]
                infile.write_text("\n".join(lines) + "\n")
                cmd = [nmp_bin, "-BA", "-inptype", "2", "-context", "-f", str(infile), "-a", al_arg]
            else:
                infile.write_text("\n".join(peps[lo:hi]) + "\n")
                cmd = [nmp_bin, "-BA", "-p", str(infile), "-a", al_arg]

            res = subprocess.run(cmd, env=env, capture_output=True, text=True)
            if res.returncode != 0:
                raise RuntimeError(f"NetMHCpan {version} per-allele failed rc={res.returncode}: {res.stderr[-400:]}")

            saw_ver = False
            saw_mode = False
            seen = 0
            for line in res.stdout.splitlines():
                if not saw_ver and line.startswith("# NetMHCpan version"):
                    if line.strip() != expected_ver:
                        raise RuntimeError(f"Expected {expected_ver!r}, got {line.strip()!r}")
                    saw_ver = True
                    continue
                if not saw_mode and line.startswith("# Prediction Mode:"):
                    if line.strip() != expected_mode:
                        raise RuntimeError(f"Expected {expected_mode!r}, got {line.strip()!r}")
                    saw_mode = True
                    continue
                parts = line.split()
                if len(parts) < 16 or not parts[0].isdigit():
                    continue
                idx = lo + int(parts[0]) - 1
                al_raw = parts[1]
                j = al_to_j.get(al_raw, al_to_j.get(al_raw.replace("*", ""), -1))
                if j < 0:
                    raise RuntimeError(f"Unknown allele {al_raw!r}")
                el_sc[idx, j] = float(parts[11])
                el_pr[idx, j] = float(parts[12])
                ba_pr[idx, j] = float(parts[14])
                ba_nm[idx, j] = float(parts[15])
                seen += 1

            if not saw_ver or not saw_mode or seen != n_b * n_al:
                raise RuntimeError(f"NetMHCpan {version} per-allele validation failed: ver={saw_ver} mode={saw_mode} seen={seen}/{n_b*n_al}")

    return chunk_idx, el_sc, el_pr, ba_nm, ba_pr


def run_nmp2_chunk(args: tuple) -> tuple[int, Any, Any, Any, Any]:
    """Worker: score a single-allele chunk of Class II peptides with NetMHCIIpan 4.3b/4.3h/4.3k."""
    import numpy as np

    chunk_idx, version, tool_root_str, flanked, allele, peps, nf, cf = args
    bin_path, env = nmp2_env(Path(tool_root_str), version)
    n = len(peps)
    el_sc = np.full(n, np.nan, dtype=np.float32)
    el_pr = np.full(n, np.nan, dtype=np.float32)
    ba_nm = np.full(n, np.nan, dtype=np.float32)
    ba_pr = np.full(n, np.nan, dtype=np.float32)

    expected_ver = f"# NetMHCIIpan version {version}"
    inptype = "2" if (flanked and version >= "4.3j") else "1"
    bs = 1500

    with tempfile.TemporaryDirectory(prefix=f"nmp2-{version}-") as td:
        td_path = Path(td)
        for lo in range(0, n, bs):
            hi = min(lo + bs, n)
            n_b = hi - lo
            infile = td_path / f"in_{lo}.txt"
            if flanked:
                sep = " -1 " if inptype == "1" else " "
                lines = [f"{peps[i]}{sep}{encode_netmhc_context(peps[i], nf[i], cf[i])}" for i in range(lo, hi)]
                infile.write_text("\n".join(lines) + "\n")
                cmd = [bin_path, "-BA", "-inptype", inptype, "-context", "-f", str(infile), "-a", allele]
            else:
                infile.write_text("\n".join(peps[lo:hi]) + "\n")
                cmd = [bin_path, "-BA", "-inptype", "1", "-f", str(infile), "-a", allele]

            res = subprocess.run(cmd, env=env, capture_output=True, text=True)
            if res.returncode != 0:
                raise RuntimeError(f"NetMHCIIpan {version} ({allele}, flanked={flanked}) rc={res.returncode}: {res.stderr[-400:]}")

            saw_ver = False
            saw_mode = False
            col_idx: dict[str, int] = {}
            seen = 0
            for line in res.stdout.splitlines():
                if not saw_ver and line.startswith("# NetMHCIIpan version"):
                    if line.strip() != expected_ver:
                        raise RuntimeError(f"Expected {expected_ver!r}, got {line.strip()!r}")
                    saw_ver = True
                    continue
                if not saw_mode and line.startswith("# Prediction Mode:"):
                    if flanked and "with context" not in line.lower():
                        raise RuntimeError(f"Missing context mode in {line!r}")
                    saw_mode = True
                    continue
                if not col_idx and "Score_EL" in line and "%Rank_EL" in line:
                    hdr = line.split()
                    col_idx = {h: idx for idx, h in enumerate(hdr)}
                    continue
                parts = line.split()
                if not col_idx or len(parts) < len(col_idx) - 1 or not parts[0].isdigit():
                    continue
                idx = lo + int(parts[0]) - 1
                el_sc[idx] = float(parts[col_idx["Score_EL"]])
                el_pr[idx] = float(parts[col_idx["%Rank_EL"]])
                ba_pr[idx] = float(parts[col_idx["%Rank_BA"]])
                aff_key = "Affinity(nM)" if "Affinity(nM)" in col_idx else "Aff(nM)"
                ba_nm[idx] = float(parts[col_idx[aff_key]])
                seen += 1

            if not saw_ver or not saw_mode or seen != n_b:
                raise RuntimeError(
                    f"NetMHCIIpan {version} ({allele}, flanked={flanked}) validation failed: "
                    f"ver={saw_ver} mode={saw_mode} seen={seen}/{n_b}"
                )

    return chunk_idx, el_sc, el_pr, ba_nm, ba_pr


@app.function(image=image, min_cpu=128, min_memory=256)
def run_all_netmhc_versions(
    cells: str = "TC-797,10-15,14169,PER403,COLO829,HCC1395",
    stages: str = "parity,somatic,proteome,delta,class2",
) -> dict[str, Any]:
    import shutil
    import sys

    os.environ["PATH"] = "/snap/bin:/usr/local/bin:/usr/bin:/bin:" + os.environ.get("PATH", "")
    # Ensure required wheels and DTU shell tools exist even when runplz runs native (use_docker=False)
    for mod, pkg in (("numpy", "numpy>=2,<3"), ("pandas", "pandas>=2.2"), ("pyarrow", "pyarrow>=16.0")):
        try:
            __import__(mod)
        except ImportError:
            subprocess.run([sys.executable, "-m", "pip", "install", "--quiet", pkg], check=True)
    missing_bins = [b for b in ("tcsh", "gawk") if shutil.which(b) is None]
    if missing_bins:
        subprocess.run(["sudo", "apt-get", "install", "-y", "-qq", "--no-install-recommends", *missing_bins], check=True)

    import numpy as np
    import pandas as pd
    import pyarrow.parquet as pq

    t0 = time.perf_counter()
    n_cpus = os.cpu_count() or 64
    workers = max(1, min(n_cpus - 4, 216))
    work = Path("/tmp/netmhc_work")
    work.mkdir(parents=True, exist_ok=True)
    out_dir = Path(os.environ.get("RUNPLZ_OUT", "/tmp/netmhc_out"))
    out_dir.mkdir(parents=True, exist_ok=True)
    out_c1 = work / "out_c1"
    out_c2 = work / "out_c2"
    out_c1.mkdir(exist_ok=True)
    out_c2.mkdir(exist_ok=True)

    stage_set = {s.strip().lower() for s in stages.split(",") if s.strip()}
    run_parity = "parity" in stage_set
    run_somatic = "somatic" in stage_set
    run_delta = "delta" in stage_set
    run_class2 = "class2" in stage_set
    print(f"=== GCP Worker ready: {n_cpus} vCPUs -> {workers} parallel workers | stages={sorted(stage_set)} | cells={cells} ===", flush=True)

    # 1. Pull tools & data from GCS (same region us-east1 -> ~1-2 GB/s)
    def gs_cp(src: str, dst: Path):
        dst.mkdir(parents=True, exist_ok=True)
        subprocess.run(["gcloud", "storage", "cp", src, str(dst) + "/"], check=True)

    tools_tgz = work / "tools_tgz"
    unified_dir = work / "unified"
    somatic_dir = work / "somatic"
    archive_dir = work / "archive"
    c2_in_dir = work / "c2_in"

    print("[1/6] Downloading DTU tool bundles and Parquet inputs from GCS...", flush=True)
    gs_cp(f"{GCS_TOOLS}/*.tar.gz", tools_tgz)
    gs_cp(f"{GCS_CACHE}/unified_full_proteome_v1/*.parquet", unified_dir)
    gs_cp(f"{GCS_CACHE}/somatic_mutants_v1/*_somatic_all_scores.parquet", somatic_dir)
    gs_cp(f"{GCS_CACHE}/ensembl115_archive/peptide_unique_flank_contexts.parquet", archive_dir)
    gs_cp(f"{GCS_CACHE}/netmhciipan_43_versions_v1/class2_2025_2026_monoallelic_benchmark_input.parquet", c2_in_dir)
    print(f"  Downloads complete in {time.perf_counter()-t0:.1f}s", flush=True)

    # Extract all 6 DTU releases
    tool_roots: dict[str, Path] = {}
    specs = [
        ("4.2c", "netmhcpan42c_linux.tar.gz", "netMHCpan-4.2", "NetMHCpan version 4.2c"),
        ("4.2f", "netmhcpan42f_linux.tar.gz", "netMHCpan-4.2", "NetMHCpan version 4.2f"),
        ("4.3b", "netmhciipan43b_linux.tar.gz", "NetMHCIIpan-4.3", "NetMHCIIpan version 4.3b"),
        ("4.3h", "netmhciipan43h_linux.tar.gz", "NetMHCIIpan-4.3", "NetMHCIIpan version 4.3h"),
        ("4.3k", "netmhciipan43k_linux.tar.gz", "NetMHCIIpan-4.3", "NetMHCIIpan version 4.3k"),
    ]
    for ver, fname, bname, banner in specs:
        tool_roots[ver] = extract_tool(tools_tgz / fname, work / f"tool_{ver.replace('.', '_')}", bname, banner)
    print(f"  Extracted and banner-verified all 5 DTU releases in {time.perf_counter()-t0:.1f}s", flush=True)

    # 3-second 10-path smoke check across 4.2c/4.2f and 4.3b/4.3h/4.3k (plain & flanked) before heavy compute
    print("  Running 10-path smoke check across 4.2c/4.2f and 4.3b/4.3h/4.3k...", flush=True)
    for ver in ("4.2c", "4.2f"):
        for fl in (False, True):
            run_nmp1_chunk_per_allele((0, ver, str(tool_roots[ver]), fl, ["VLDGLDVLL", "GILGFVFTL"], ["KAM", "AAA"] if fl else None, ["AQE", "AAA"] if fl else None, ["HLA-A*02:01"]))
    for ver in ("4.3b", "4.3h", "4.3k"):
        for fl in (False, True):
            run_nmp2_chunk((0, ver, str(tool_roots[ver]), fl, "DRB1_0101", ["ALWGPDPAAAFVNQH"], ["ALL"] if fl else None, ["LCG"] if fl else None))
    print("  All 10 DTU (version x plain/flanked) smoke checks PASSED!", flush=True)

    # 2. Linux x86_64 Parity Audit (4.2c vs 4.2f, plain & flanked, 10k TC-797 peptides x 5 alleles)
    parity_report: dict[str, Any] = {}
    if run_parity:
        print("\n[2/6] Running 10,000-peptide Linux parity audit (4.2c vs 4.2f)...", flush=True)
        t_par = time.perf_counter()
        tc_tbl = pq.read_table(
            unified_dir / "TC_797_full_proteome.parquet",
            columns=["peptide", "n_flank", "c_flank", "nmp42_el_pct", "nmp42_ba_pct"],
        )
        n_par = 10000
        par_peps = tc_tbl["peptide"].to_pylist()[:n_par]
        par_nf = tc_tbl["n_flank"].to_pylist()[:n_par]
        par_cf = tc_tbl["c_flank"].to_pylist()[:n_par]
        orig_el_pr = tc_tbl["nmp42_el_pct"].to_numpy()[:n_par].astype(np.float32)
        orig_ba_pr = tc_tbl["nmp42_ba_pct"].to_numpy()[:n_par].astype(np.float32)
        tc_al = CELL_ALLELES["TC-797"]

        par_tasks = []
        par_meta = []
        for ver in ("4.2c", "4.2f"):
            for mode, fl in (("plain", False), ("flank", True)):
                par_tasks.append((len(par_tasks), ver, str(tool_roots[ver]), fl, par_peps, par_nf if fl else None, par_cf if fl else None, tc_al))
                par_meta.append((ver, mode))

        par_res: dict[tuple[str, str], tuple[Any, Any, Any, Any]] = {}
        with ProcessPoolExecutor(max_workers=len(par_tasks)) as ex:
            for idx, el_sc, el_pr, ba_nm, ba_pr in ex.map(run_nmp1_chunk_per_allele, par_tasks):
                par_res[par_meta[idx]] = (el_sc, el_pr, ba_nm, ba_pr)

        def diff_stats(a, b):
            d = np.abs(a - b)
            return {
                "n_total": int(d.size),
                "n_changed_gt_1e-6": int((d > 1e-6).sum()),
                "pct_changed": round(float((d > 1e-6).mean() * 100.0), 4),
                "max_abs_diff": float(np.nanmax(d)),
                "median_abs_diff": float(np.nanmedian(d)),
                "mean_abs_diff": float(np.nanmean(d)),
            }

        c_plain_el_min = np.nanmin(par_res[("4.2c", "plain")][1], axis=1)
        c_plain_ba_min = np.nanmin(par_res[("4.2c", "plain")][3], axis=1)
        parity_report = {
            "n_peptides": n_par,
            "alleles": tc_al,
            "n_pairs": n_par * len(tc_al),
            "elapsed_sec": round(time.perf_counter() - t_par, 2),
            "contrasts": {
                "4.2c_plain_vs_cached_nmp42_el_pr": diff_stats(c_plain_el_min, orig_el_pr),
                "4.2c_plain_vs_cached_nmp42_ba_pr": diff_stats(c_plain_ba_min, orig_ba_pr),
                "4.2c_vs_4.2f_plain_el_pr": diff_stats(par_res[("4.2c", "plain")][1], par_res[("4.2f", "plain")][1]),
                "4.2c_vs_4.2f_plain_ba_pr": diff_stats(par_res[("4.2c", "plain")][3], par_res[("4.2f", "plain")][3]),
                "4.2c_vs_4.2f_flank_el_pr": diff_stats(par_res[("4.2c", "flank")][1], par_res[("4.2f", "flank")][1]),
                "4.2c_vs_4.2f_flank_ba_pr": diff_stats(par_res[("4.2c", "flank")][3], par_res[("4.2f", "flank")][3]),
                "4.2c_plain_vs_flank_el_pr": diff_stats(par_res[("4.2c", "plain")][1], par_res[("4.2c", "flank")][1]),
                "4.2c_plain_vs_flank_ba_pr": diff_stats(par_res[("4.2c", "plain")][3], par_res[("4.2c", "flank")][3]),
                "4.2f_plain_vs_flank_el_pr": diff_stats(par_res[("4.2f", "plain")][1], par_res[("4.2f", "flank")][1]),
                "4.2f_plain_vs_flank_ba_pr": diff_stats(par_res[("4.2f", "plain")][3], par_res[("4.2f", "flank")][3]),
            },
        }
        (out_c1 / "version_parity_audit.json").write_text(json.dumps(parity_report, indent=2))
        (out_dir / "version_parity_audit.json").write_text(json.dumps(parity_report, indent=2))
        subprocess.run(["gcloud", "storage", "cp", str(out_c1 / "version_parity_audit.json"), f"{GCS_CACHE}/netmhcpan_42_versions_v1/"], check=True)
        for k, v in parity_report["contrasts"].items():
            print(f"  {k:36s}: changed={v['n_changed_gt_1e-6']:6d}/{v['n_total']} ({v['pct_changed']:6.2f}%) max={v['max_abs_diff']:.4f} med={v['median_abs_diff']:.4f}", flush=True)

    # 3. Class I Somatic Mutants (COLO829 29,610 + HCC1395 56,748 -> full per-allele across 4 conditions!)
    if run_somatic:
        print("\n[3/6] Scoring all 86,358 COLO829/HCC1395 somatic mutant candidates (per-allele)...", flush=True)
        t_som = time.perf_counter()
        for cell in ("COLO829", "HCC1395"):
            stbl = pq.read_table(somatic_dir / f"{cell}_somatic_all_scores.parquet", columns=["peptide", "n_flank", "c_flank"])
            peps = stbl["peptide"].to_pylist()
            nf = stbl["n_flank"].to_pylist()
            cf = stbl["c_flank"].to_pylist()
            alleles = CELL_ALLELES[cell]
            n = len(peps)
            n_al = len(alleles)
            n_chunks = 16
            conds = [("4.2c", True), ("4.2c", False), ("4.2f", True), ("4.2f", False)]
            tasks = []
            meta = []
            for ver, fl in conds:
                for ci in range(n_chunks):
                    lo = (n * ci) // n_chunks
                    hi = (n * (ci + 1)) // n_chunks
                    tasks.append((len(tasks), ver, str(tool_roots[ver]), fl, peps[lo:hi], nf[lo:hi] if fl else None, cf[lo:hi] if fl else None, alleles))
                    meta.append((ver, fl, lo, hi))
            mats = {c: [np.empty((n, n_al), dtype=np.float32) for _ in range(4)] for c in conds}
            with ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as ex:
                for tid, el_sc, el_pr, ba_nm, ba_pr in ex.map(run_nmp1_chunk_per_allele, tasks):
                    ver, fl, lo, hi = meta[tid]
                    mats[(ver, fl)][0][lo:hi] = el_sc
                    mats[(ver, fl)][1][lo:hi] = el_pr
                    mats[(ver, fl)][2][lo:hi] = ba_nm
                    mats[(ver, fl)][3][lo:hi] = ba_pr
            sdf = pd.DataFrame({
                "peptide": np.repeat(peps, n_al),
                "allele": np.tile(alleles, n),
                "netmhcpan42c_el": mats[("4.2c", True)][0].ravel(),
                "netmhcpan42c_el_pr": mats[("4.2c", True)][1].ravel(),
                "netmhcpan42c_ba": mats[("4.2c", True)][2].ravel(),
                "netmhcpan42c_ba_pr": mats[("4.2c", True)][3].ravel(),
                "netmhcpan42c_el_no_flank": mats[("4.2c", False)][0].ravel(),
                "netmhcpan42c_el_pr_no_flank": mats[("4.2c", False)][1].ravel(),
                "netmhcpan42c_ba_no_flank": mats[("4.2c", False)][2].ravel(),
                "netmhcpan42c_ba_pr_no_flank": mats[("4.2c", False)][3].ravel(),
                "netmhcpan42f_el": mats[("4.2f", True)][0].ravel(),
                "netmhcpan42f_el_pr": mats[("4.2f", True)][1].ravel(),
                "netmhcpan42f_ba": mats[("4.2f", True)][2].ravel(),
                "netmhcpan42f_ba_pr": mats[("4.2f", True)][3].ravel(),
                "netmhcpan42f_el_no_flank": mats[("4.2f", False)][0].ravel(),
                "netmhcpan42f_el_pr_no_flank": mats[("4.2f", False)][1].ravel(),
                "netmhcpan42f_ba_no_flank": mats[("4.2f", False)][2].ravel(),
                "netmhcpan42f_ba_pr_no_flank": mats[("4.2f", False)][3].ravel(),
            })
            p_out = out_c1 / f"{cell}_somatic_netmhcpan_42c_42f_per_allele.parquet"
            sdf.to_parquet(p_out, index=False, compression="zstd")
            print(f"  Somatic {cell}: {len(sdf):,} rows saved", flush=True)
        somatic_files = [str(p) for p in sorted(out_c1.glob("*_somatic_*.parquet"))]
        subprocess.run(["gcloud", "storage", "cp", *somatic_files, f"{GCS_CACHE}/netmhcpan_42_versions_v1/"], check=True)
        print(f"  Somatic complete in {time.perf_counter()-t_som:.1f}s", flush=True)

    # 4. Class I Full Proteomes (selected cells)
    selected_cells = [c.strip() for c in cells.split(",") if c.strip()]
    print(f"\n[4/6] Scoring full proteomes for {selected_cells} (4.2c/4.2f x plain/flank)...", flush=True)
    primary_ctx: dict[str, set[tuple[str, str]]] = {}
    prot_summary = {}
    for cell, ck in CELL_FILE_TAG.items():
        tbl = pq.read_table(unified_dir / f"{ck}_full_proteome.parquet", columns=["peptide", "n_flank", "c_flank"])
        peps = tbl["peptide"].to_pylist()
        nf = tbl["n_flank"].to_pylist()
        cf = tbl["c_flank"].to_pylist()
        if run_delta:
            for p, n1, c1 in zip(peps, nf, cf):
                primary_ctx.setdefault(p, set()).add(((n1 or "")[-3:], (c1 or "")[:3]))
        if cell not in selected_cells:
            continue
        t_c = time.perf_counter()
        n = len(peps)
        alleles = CELL_ALLELES[cell]
        lost = LOST_ALLELES[cell]
        n_chunks = 54
        conds = [
            ("4.2c", True, "netmhcpan42c", ""),
            ("4.2c", False, "netmhcpan42c", "_no_flank"),
            ("4.2f", True, "netmhcpan42f", ""),
            ("4.2f", False, "netmhcpan42f", "_no_flank"),
        ]
        tasks = []
        meta = []
        for c_idx, (ver, fl, _, _) in enumerate(conds):
            for ci in range(n_chunks):
                lo = (n * ci) // n_chunks
                hi = (n * (ci + 1)) // n_chunks
                tasks.append((len(tasks), ver, str(tool_roots[ver]), fl, peps[lo:hi], nf[lo:hi] if fl else None, cf[lo:hi] if fl else None, alleles, lost))
                meta.append((c_idx, ci, lo, hi))

        by_cond: dict[int, list[tuple[int, dict[str, Any]]]] = {i: [] for i in range(len(conds))}
        with ProcessPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(run_nmp1_chunk_best, t) for t in tasks]
            for f in as_completed(futs):
                tid, res = f.result()
                c_idx, ci, lo, hi = meta[tid]
                by_cond[c_idx].append((ci, res))

        cols: dict[str, Any] = {"peptide": peps}
        for c_idx, (_, _, ver_pfx, sfx) in enumerate(conds):
            parts = [r for _, r in sorted(by_cond[c_idx], key=lambda x: x[0])]
            cols[f"{ver_pfx}_el{sfx}"] = np.concatenate([p["el"] for p in parts])
            cols[f"{ver_pfx}_el_pr{sfx}"] = np.concatenate([p["el_pr"] for p in parts])
            cols[f"{ver_pfx}_el{sfx}_best_allele"] = [a for p in parts for a in p["el_best_allele"]]
            cols[f"{ver_pfx}_ba{sfx}"] = np.concatenate([p["ba"] for p in parts])
            cols[f"{ver_pfx}_ba_pr{sfx}"] = np.concatenate([p["ba_pr"] for p in parts])
            cols[f"{ver_pfx}_ba{sfx}_best_allele"] = [a for p in parts for a in p["ba_best_allele"]]
            cols[f"{ver_pfx}_active_el_pr{sfx}"] = np.concatenate([p["active_el_pr"] for p in parts])
            cols[f"{ver_pfx}_active_el{sfx}_best_allele"] = [a for p in parts for a in p["active_el_best_allele"]]
            cols[f"{ver_pfx}_active_ba_pr{sfx}"] = np.concatenate([p["active_ba_pr"] for p in parts])
            cols[f"{ver_pfx}_active_ba{sfx}_best_allele"] = [a for p in parts for a in p["active_ba_best_allele"]]

        out_p = out_c1 / f"{ck}_netmhcpan_42c_42f.parquet"
        pd.DataFrame(cols).to_parquet(out_p, index=False, compression="zstd")
        subprocess.run(["gcloud", "storage", "cp", str(out_p), f"{GCS_CACHE}/netmhcpan_42_versions_v1/"], check=True)
        dt_c = time.perf_counter() - t_c
        sz = round(out_p.stat().st_size / 1e6, 1)
        prot_summary[cell] = {"rows": n, "size_mb": sz, "sec": round(dt_c, 1)}
        print(f"  [{cell}] {n:,} rows (4.2c+4.2f x plain+flank) -> {out_p.name} ({sz} MB) in {dt_c:.1f}s", flush=True)

    # 5. Class I Delta Multi-Context 3-aa Flanks (367,783 extra contexts across all matching cell lines)
    delta_rows = 0
    if run_delta:
        print("\n[5/6] Scoring all delta multi-context 3-aa flanking occurrences (4.2c & 4.2f flanked)...", flush=True)
        t_d = time.perf_counter()
        mc = pq.read_table(
            archive_dir / "peptide_unique_flank_contexts.parquet",
            columns=["peptide", "n_flank_15", "c_flank_15", "cell_line_mask"],
        )
        delta_masks: dict[tuple[str, str, str], int] = {}
        for p, n15, c15, mask in zip(
            mc["peptide"].to_pylist(),
            mc["n_flank_15"].to_pylist(),
            mc["c_flank_15"].to_pylist(),
            mc["cell_line_mask"].to_pylist(),
        ):
            n3, c3 = (n15 or "")[-3:], (c15 or "")[:3]
            if p in primary_ctx and (n3, c3) not in primary_ctx[p]:
                key = (p, n3, c3)
                delta_masks[key] = delta_masks.get(key, 0) | int(mask)

        d_frames = []
        for bit, cell in MASK_BIT_TO_CELL.items():
            c_rows = [(p, n3, c3) for (p, n3, c3), m in delta_masks.items() if (m & bit) != 0]
            if not c_rows:
                continue
            peps = [r[0] for r in c_rows]
            nf = [r[1] for r in c_rows]
            cf = [r[2] for r in c_rows]
            n = len(peps)
            alleles = CELL_ALLELES[cell]
            lost = LOST_ALLELES[cell]
            n_chunks = min(64, max(1, (n + 4999) // 5000))
            tasks = []
            meta = []
            for ver in ("4.2c", "4.2f"):
                for ci in range(n_chunks):
                    lo = (n * ci) // n_chunks
                    hi = (n * (ci + 1)) // n_chunks
                    tasks.append((len(tasks), ver, str(tool_roots[ver]), True, peps[lo:hi], nf[lo:hi], cf[lo:hi], alleles, lost))
                    meta.append((ver, ci))
            by_v: dict[str, list[tuple[int, dict[str, Any]]]] = {"4.2c": [], "4.2f": []}
            with ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as ex:
                for tid, res in ex.map(run_nmp1_chunk_best, tasks):
                    ver, ci = meta[tid]
                    by_v[ver].append((ci, res))
            rc = [r for _, r in sorted(by_v["4.2c"], key=lambda x: x[0])]
            rf = [r for _, r in sorted(by_v["4.2f"], key=lambda x: x[0])]
            d_frames.append(pd.DataFrame({
                "cell": [cell] * n,
                "peptide": peps,
                "n_flank_3": nf,
                "c_flank_3": cf,
                "netmhcpan42c_el": np.concatenate([p["el"] for p in rc]),
                "netmhcpan42c_el_pr": np.concatenate([p["el_pr"] for p in rc]),
                "netmhcpan42c_el_best_allele": [a for p in rc for a in p["el_best_allele"]],
                "netmhcpan42c_ba": np.concatenate([p["ba"] for p in rc]),
                "netmhcpan42c_ba_pr": np.concatenate([p["ba_pr"] for p in rc]),
                "netmhcpan42c_ba_best_allele": [a for p in rc for a in p["ba_best_allele"]],
                "netmhcpan42f_el": np.concatenate([p["el"] for p in rf]),
                "netmhcpan42f_el_pr": np.concatenate([p["el_pr"] for p in rf]),
                "netmhcpan42f_el_best_allele": [a for p in rf for a in p["el_best_allele"]],
                "netmhcpan42f_ba": np.concatenate([p["ba"] for p in rf]),
                "netmhcpan42f_ba_pr": np.concatenate([p["ba_pr"] for p in rf]),
                "netmhcpan42f_ba_best_allele": [a for p in rf for a in p["ba_best_allele"]],
            }))
        delta_df = pd.concat(d_frames, ignore_index=True)
        delta_rows = len(delta_df)
        delta_p = out_c1 / "delta_flank3_netmhcpan_42c_42f.parquet"
        delta_df.to_parquet(delta_p, index=False, compression="zstd")
        subprocess.run(["gcloud", "storage", "cp", str(delta_p), f"{GCS_CACHE}/netmhcpan_42_versions_v1/"], check=True)
        subprocess.run(["gcloud", "storage", "cp", str(delta_p), f"{GCS_CACHE}/ensembl115_archive/"], check=True)
        print(f"  Delta multi-context: {delta_rows:,} cell-context rows saved in {time.perf_counter()-t_d:.1f}s", flush=True)

    # 6. Class II 2025-2026 Human Mono-Allelic MS Benchmark (NetMHCIIpan 4.3b vs 4.3h vs 4.3k x plain/flank)
    c2_rows = 0
    if run_class2:
        print("\n[6/6] Scoring Class II 2025-2026 human mono-allelic MS benchmark (4.3b vs 4.3h vs 4.3k x plain/flank)...", flush=True)
        t_c2 = time.perf_counter()
        c2_df = pq.read_table(c2_in_dir / "class2_2025_2026_monoallelic_benchmark_input.parquet").to_pandas()
        n_c2 = len(c2_df)
        c2_conds = [
            ("4.3b", False, "netmhciipan43b", "_no_flank"),
            ("4.3b", True, "netmhciipan43b", ""),
            ("4.3h", False, "netmhciipan43h", "_no_flank"),
            ("4.3h", True, "netmhciipan43h", ""),
            ("4.3k", False, "netmhciipan43k", "_no_flank"),
            ("4.3k", True, "netmhciipan43k", ""),
        ]
        c2_tasks = []
        c2_meta = []
        for cond_i, (ver, fl, _, _) in enumerate(c2_conds):
            for al, grp in c2_df.groupby("nmp2_allele", sort=False):
                idxs = grp.index.to_numpy()
                peps = grp["peptide"].tolist()
                nf = grp["n_flank_3"].tolist()
                cf = grp["c_flank_3"].tolist()
                bs_c = 1500
                for lo in range(0, len(peps), bs_c):
                    hi = min(lo + bs_c, len(peps))
                    c2_tasks.append((len(c2_tasks), ver, str(tool_roots[ver]), fl, al, peps[lo:hi], nf[lo:hi] if fl else None, cf[lo:hi] if fl else None))
                    c2_meta.append((cond_i, idxs[lo:hi]))

        c2_arrays = {ci: [np.full(n_c2, np.nan, dtype=np.float32) for _ in range(4)] for ci in range(len(c2_conds))}
        with ProcessPoolExecutor(max_workers=min(workers, len(c2_tasks))) as ex:
            for tid, el_sc, el_pr, ba_nm, ba_pr in ex.map(run_nmp2_chunk, c2_tasks):
                ci, idxs = c2_meta[tid]
                c2_arrays[ci][0][idxs] = el_sc
                c2_arrays[ci][1][idxs] = el_pr
                c2_arrays[ci][2][idxs] = ba_nm
                c2_arrays[ci][3][idxs] = ba_pr

        for ci, (_, _, pfx, sfx) in enumerate(c2_conds):
            c2_df[f"{pfx}_el{sfx}"] = c2_arrays[ci][0]
            c2_df[f"{pfx}_el_pr{sfx}"] = c2_arrays[ci][1]
            c2_df[f"{pfx}_ba{sfx}"] = c2_arrays[ci][2]
            c2_df[f"{pfx}_ba_pr{sfx}"] = c2_arrays[ci][3]

        c2_rows = len(c2_df)
        c2_out_p = out_c2 / "class2_2025_2026_netmhciipan_43b_43h_43k.parquet"
        c2_df.to_parquet(c2_out_p, index=False, compression="zstd")
        subprocess.run(["gcloud", "storage", "cp", str(c2_out_p), f"{GCS_CACHE}/netmhciipan_43_versions_v1/"], check=True)
        print(f"  Class II complete: {c2_rows:,} rows across 6 conditions in {time.perf_counter()-t_c2:.1f}s", flush=True)

    summary = {
        "total_sec": round(time.perf_counter() - t0, 1),
        "n_cpus": n_cpus,
        "workers": workers,
        "parity": parity_report,
        "proteomes": prot_summary,
        "delta_rows": delta_rows,
        "class2_rows": c2_rows,
    }
    (out_dir / "run_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\n=== ALL 6 STAGES COMPLETE IN {(time.perf_counter()-t0)/60.0:.2f} MIN ===", flush=True)
    return summary
