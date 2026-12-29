"""Unified GCS experiment publishing, canonical timestamp naming, and bucket indexing.

All ``tsamerge`` experiments are archived under one canonical Google Cloud Storage
bucket (default ``gs://tsamerge-experiments-us-east1``, overridable via
``TSAMERGE_EXPERIMENTS_BUCKET``) using chronological UTC folder names:

    gs://tsamerge-experiments-us-east1/
      INDEX.yaml
      MANIFEST.tsv
      README.md
      shared/<reusable-dataset>/
      YYYY-MM-DD-HHhMMmSSs-<experiment-slug>/
        EXPERIMENT.yaml
        ...

Metadata files strictly use YAML, TSV, and Markdown (no JSON index sidecars),
matching the PIRL-UNC ``magnetar-experiments-us-east1`` convention.
"""

from __future__ import annotations

import csv
import io
import json
import logging
import os
import re
import shutil
import subprocess
import tempfile
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from . import __version__

logger = logging.getLogger(__name__)

DEFAULT_EXPERIMENTS_BUCKET = "gs://tsamerge-experiments-us-east1"
DEFAULT_EXPERIMENTS_REGION = "US-EAST1"
EXPERIMENTS_BUCKET_ENV = "TSAMERGE_EXPERIMENTS_BUCKET"

EXPERIMENT_SCHEMA = "tsamerge.experiment.v1"
INDEX_SCHEMA = "tsamerge.gcp_experiment_index.v1"

EXPERIMENT_FOLDER_RE = re.compile(
    r"^(?P<year>\d{4})-(?P<month>\d{2})-(?P<day>\d{2})-"
    r"(?P<hour>\d{2})h(?P<minute>\d{2})m(?P<second>\d{2})s-"
    r"(?P<slug>[a-z0-9][a-z0-9-]*)$"
)

DEFAULT_RSYNC_EXCLUDE_REGEX = r"(^|/)__pycache__(/|$)|(^|/)\.pytest_cache(/|$)|(^|/)\.DS_Store$|\.pyc$"
DEFAULT_EXCLUDED_DIR_NAMES: frozenset[str] = frozenset({"__pycache__", ".pytest_cache"})
DEFAULT_EXCLUDED_FILE_NAMES: frozenset[str] = frozenset({".DS_Store"})
DEFAULT_EXCLUDED_SUFFIXES: frozenset[str] = frozenset({".pyc"})

GCloudRunner = Callable[[Sequence[str]], str]


@dataclass(frozen=True)
class ExperimentRecord:
    """Metadata and verified storage stats for one archived ``tsamerge`` experiment."""

    folder: str
    uri: str
    timestamp_utc: str
    sample_id: str = ""
    tsamerge_version: str = ""
    command: str = ""
    note: str = ""
    timestamp_source: str = ""
    source_retention: str = "primary_in_bucket"
    original_uris: tuple[str, ...] = ()
    shared_dependencies: tuple[str, ...] = ()
    objects: int = 0
    bytes: int = 0
    verified: bool = True

    @property
    def size_mib(self) -> float:
        return round(self.bytes / (1024.0 * 1024.0), 2)


@dataclass(frozen=True)
class SharedAssetRecord:
    """Metadata and storage stats for one reusable dataset under ``shared/``."""

    prefix: str
    uri: str
    objects: int = 0
    bytes: int = 0
    note: str = ""

    @property
    def size_mib(self) -> float:
        return round(self.bytes / (1024.0 * 1024.0), 2)


@dataclass(frozen=True)
class ExperimentIndex:
    """Top-level index of all timestamped experiments and shared assets in a GCS bucket."""

    bucket: str
    region: str
    generated_at_utc: str
    experiments: tuple[ExperimentRecord, ...] = ()
    shared_assets: tuple[SharedAssetRecord, ...] = ()

    @property
    def experiment_count(self) -> int:
        return len(self.experiments)

    @property
    def total_objects(self) -> int:
        return sum(e.objects for e in self.experiments)

    @property
    def total_bytes(self) -> int:
        return sum(e.bytes for e in self.experiments)

    @property
    def total_size_mib(self) -> float:
        return round(self.total_bytes / (1024.0 * 1024.0), 2)

    @property
    def shared_total_objects(self) -> int:
        return sum(s.objects for s in self.shared_assets)

    @property
    def shared_total_bytes(self) -> int:
        return sum(s.bytes for s in self.shared_assets)

    @property
    def shared_total_size_mib(self) -> float:
        return round(self.shared_total_bytes / (1024.0 * 1024.0), 2)


def resolve_experiments_bucket(bucket: str | None = None) -> str:
    """Resolve and validate the canonical GCS experiments bucket URI.

    Parameters
    ----------
    bucket : str or None
        Explicit ``gs://`` bucket URI, or ``None`` / empty string to read
        ``TSAMERGE_EXPERIMENTS_BUCKET`` and fall back to
        ``gs://tsamerge-experiments-us-east1``.

    Returns
    -------
    str
        Normalized ``gs://<bucket>`` URI without a trailing slash.
    """
    raw = (bucket or "").strip() or os.environ.get(EXPERIMENTS_BUCKET_ENV, "").strip() or DEFAULT_EXPERIMENTS_BUCKET
    cleaned = raw.rstrip("/")
    if not cleaned.startswith("gs://"):
        raise ValueError(f"Experiments bucket must start with 'gs://', got {raw!r}")
    rest = cleaned[5:]
    if not rest or "/" in rest or not re.fullmatch(r"[a-z0-9][a-z0-9._-]{1,220}[a-z0-9]", rest):
        raise ValueError(f"Expected a top-level GCS bucket URI like 'gs://tsamerge-experiments-us-east1', got {raw!r}")
    return cleaned


def slugify_experiment_name(name: str) -> str:
    """Normalize an experiment label into a clean lowercase hyphenated slug.

    Parameters
    ----------
    name : str
        Human-readable experiment label (e.g. ``"COLO829_tsamerge all9"``).

    Returns
    -------
    str
        Sanitized slug containing only ``a-z``, ``0-9``, and ``-``.
    """
    slug = re.sub(r"[^a-z0-9]+", "-", (name or "").strip().lower()).strip("-")
    slug = re.sub(r"-{2,}", "-", slug)
    if not slug:
        raise ValueError(f"Experiment name must contain at least one alphanumeric character, got {name!r}")
    return slug


def format_experiment_folder(name: str, *, timestamp: datetime | None = None) -> str:
    """Format a canonical UTC-timestamped folder name ``YYYY-MM-DD-HHhMMmSSs-<slug>``.

    Parameters
    ----------
    name : str
        Experiment name or slug.
    timestamp : datetime or None
        Optional timestamp; converted to UTC if timezone-aware, or assumed UTC
        if naive. Defaults to current UTC time.

    Returns
    -------
    str
        Canonical timestamped folder name.
    """
    ts = timestamp if timestamp is not None else datetime.now(timezone.utc)
    if ts.tzinfo is None:
        ts = ts.replace(tzinfo=timezone.utc)
    else:
        ts = ts.astimezone(timezone.utc)
    slug = slugify_experiment_name(name)
    return ts.strftime("%Y-%m-%d-%Hh%Mm%Ss") + f"-{slug}"


def parse_experiment_folder(folder: str) -> tuple[datetime, str] | None:
    """Parse a canonical ``YYYY-MM-DD-HHhMMmSSs-<slug>`` folder name into ``(utc_datetime, slug)``.

    Parameters
    ----------
    folder : str
        Folder name (trailing slash ignored).

    Returns
    -------
    tuple[datetime, str] or None
        Parsed UTC timestamp and slug, or ``None`` when ``folder`` does not
        follow the canonical experiment naming scheme.
    """
    cleaned = folder.strip().strip("/")
    m = EXPERIMENT_FOLDER_RE.match(cleaned)
    if not m:
        return None
    try:
        dt = datetime(
            int(m.group("year")),
            int(m.group("month")),
            int(m.group("day")),
            int(m.group("hour")),
            int(m.group("minute")),
            int(m.group("second")),
            tzinfo=timezone.utc,
        )
    except ValueError:
        return None
    return dt, m.group("slug")


def format_yaml_scalar(value: Any) -> str:
    """Format a scalar Python value as valid YAML 1.2 without external dependencies."""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return f"{value:.2f}" if value != int(value) else f"{value:.1f}"
    text = str(value)
    if not text:
        return '""'
    lowered = text.lower()
    if lowered in {"true", "false", "null", "none", "yes", "no", "on", "off", "~"}:
        return json.dumps(text)
    if re.fullmatch(r"[A-Za-z0-9._/@+=-]+", text) and not re.fullmatch(r"-?\d+(\.\d+)?", text):
        return text
    return json.dumps(text)


def parse_yaml_scalar(raw: str) -> Any:
    """Parse a single YAML scalar token into bool, int, float, or str."""
    s = raw.strip()
    if not s:
        return ""
    if (s.startswith('"') and s.endswith('"')) or (s.startswith("'") and s.endswith("'")):
        if s.startswith('"'):
            return json.loads(s)
        return s[1:-1].replace("''", "'")
    if s in {"[]", "{}"}:
        return [] if s == "[]" else {}
    low = s.lower()
    if low == "true":
        return True
    if low == "false":
        return False
    if low in {"null", "none", "~"}:
        return ""
    if re.fullmatch(r"-?\d+", s):
        return int(s)
    if re.fullmatch(r"-?\d+\.\d+", s):
        return float(s)
    return s


def parse_simple_yaml(text: str) -> dict[str, Any]:
    """Parse the structured YAML subset emitted for ``EXPERIMENT.yaml`` and ``INDEX.yaml``.

    Supports top-level scalar fields, top-level lists of strings, and top-level
    lists of mappings whose values may be scalars or lists of strings.

    Parameters
    ----------
    text : str
        YAML document text.

    Returns
    -------
    dict[str, Any]
        Parsed nested dictionary structure.
    """
    result: dict[str, Any] = {}
    lines = text.splitlines()
    idx = 0
    n = len(lines)

    while idx < n:
        raw_line = lines[idx]
        stripped = raw_line.strip()
        if not stripped or stripped.startswith("#"):
            idx += 1
            continue
        indent = len(raw_line) - len(raw_line.lstrip(" "))
        if indent != 0 or ":" not in stripped:
            idx += 1
            continue
        key, _, rest = stripped.partition(":")
        key = key.strip()
        val_str = rest.strip()
        idx += 1
        if val_str:
            result[key] = parse_yaml_scalar(val_str)
            continue

        # Collect indented list under top-level key
        items: list[Any] = []
        while idx < n:
            sub_raw = lines[idx]
            sub_stripped = sub_raw.strip()
            if not sub_stripped or sub_stripped.startswith("#"):
                idx += 1
                continue
            sub_indent = len(sub_raw) - len(sub_raw.lstrip(" "))
            if sub_indent == 0:
                break
            if not sub_stripped.startswith("- "):
                idx += 1
                continue
            after_dash = sub_stripped[2:].strip()
            if ":" not in after_dash or after_dash.startswith(("gs://", "http://", "https://", '"', "'")):
                items.append(parse_yaml_scalar(after_dash))
                idx += 1
                continue

            # Mapping item inside a list
            entry: dict[str, Any] = {}
            fk, _, fv = after_dash.partition(":")
            fk = fk.strip()
            fv = fv.strip()
            entry_key_indent = sub_indent + 2
            idx += 1
            if fv:
                entry[fk] = parse_yaml_scalar(fv)
            else:
                nested_list: list[Any] = []
                while idx < n:
                    nl_raw = lines[idx]
                    nl_stripped = nl_raw.strip()
                    if not nl_stripped or nl_stripped.startswith("#"):
                        idx += 1
                        continue
                    nl_indent = len(nl_raw) - len(nl_raw.lstrip(" "))
                    if nl_indent <= entry_key_indent or not nl_stripped.startswith("- "):
                        break
                    nested_list.append(parse_yaml_scalar(nl_stripped[2:].strip()))
                    idx += 1
                entry[fk] = nested_list

            while idx < n:
                f_raw = lines[idx]
                f_stripped = f_raw.strip()
                if not f_stripped or f_stripped.startswith("#"):
                    idx += 1
                    continue
                f_indent = len(f_raw) - len(f_raw.lstrip(" "))
                if f_indent < entry_key_indent or (f_indent == sub_indent and f_stripped.startswith("- ")):
                    break
                if ":" not in f_stripped:
                    idx += 1
                    continue
                mk, _, mv = f_stripped.partition(":")
                mk = mk.strip()
                mv = mv.strip()
                idx += 1
                if mv:
                    entry[mk] = parse_yaml_scalar(mv)
                else:
                    sub_list: list[Any] = []
                    while idx < n:
                        sl_raw = lines[idx]
                        sl_stripped = sl_raw.strip()
                        if not sl_stripped or sl_stripped.startswith("#"):
                            idx += 1
                            continue
                        sl_indent = len(sl_raw) - len(sl_raw.lstrip(" "))
                        if sl_indent <= f_indent or not sl_stripped.startswith("- "):
                            break
                        sub_list.append(parse_yaml_scalar(sl_stripped[2:].strip()))
                        idx += 1
                    entry[mk] = sub_list
            items.append(entry)
        result[key] = items
    return result


def render_experiment_yaml(record: ExperimentRecord) -> str:
    """Serialize one :class:`ExperimentRecord` as an ``EXPERIMENT.yaml`` document."""
    lines = [
        f"schema: {EXPERIMENT_SCHEMA}",
        f"folder: {format_yaml_scalar(record.folder)}",
        f"uri: {format_yaml_scalar(record.uri)}",
        f"timestamp_utc: {json.dumps(record.timestamp_utc)}",
        f"timestamp_source: {json.dumps(record.timestamp_source)}",
        f"sample_id: {format_yaml_scalar(record.sample_id)}",
        f"tsamerge_version: {format_yaml_scalar(record.tsamerge_version)}",
        f"command: {json.dumps(record.command)}",
        f"note: {json.dumps(record.note)}",
        f"source_retention: {format_yaml_scalar(record.source_retention)}",
    ]
    if record.original_uris:
        lines.append("original_uris:")
        for uri in record.original_uris:
            lines.append(f"  - {format_yaml_scalar(uri)}")
    else:
        lines.append("original_uris: []")
    if record.shared_dependencies:
        lines.append("shared_dependencies:")
        for dep in record.shared_dependencies:
            lines.append(f"  - {format_yaml_scalar(dep)}")
    else:
        lines.append("shared_dependencies: []")
    return "\n".join(lines) + "\n"


def render_index_yaml(index: ExperimentIndex) -> str:
    """Serialize an :class:`ExperimentIndex` to the canonical ``INDEX.yaml`` format."""
    lines = [
        f"schema: {INDEX_SCHEMA}",
        f"generated_at_utc: {json.dumps(index.generated_at_utc)}",
        f"bucket: {format_yaml_scalar(index.bucket)}",
        f"region: {format_yaml_scalar(index.region)}",
        f"experiment_count: {index.experiment_count}",
        f"total_objects: {index.total_objects}",
        f"total_bytes: {index.total_bytes}",
        f"total_size_mib: {index.total_size_mib:.2f}",
        f"shared_asset_count: {len(index.shared_assets)}",
        f"shared_total_objects: {index.shared_total_objects}",
        f"shared_total_bytes: {index.shared_total_bytes}",
        f"shared_total_size_mib: {index.shared_total_size_mib:.2f}",
    ]
    if index.experiments:
        lines.append("experiments:")
        for exp in index.experiments:
            lines.extend(
                [
                    f"  - folder: {format_yaml_scalar(exp.folder)}",
                    f"    uri: {format_yaml_scalar(exp.uri)}",
                    f"    timestamp_utc: {json.dumps(exp.timestamp_utc)}",
                    f"    timestamp_source: {json.dumps(exp.timestamp_source)}",
                    f"    sample_id: {format_yaml_scalar(exp.sample_id)}",
                    f"    tsamerge_version: {format_yaml_scalar(exp.tsamerge_version)}",
                    f"    command: {json.dumps(exp.command)}",
                    f"    source_retention: {format_yaml_scalar(exp.source_retention)}",
                    f"    note: {json.dumps(exp.note)}",
                ]
            )
            if exp.original_uris:
                lines.append("    original_uris:")
                for u in exp.original_uris:
                    lines.append(f"      - {format_yaml_scalar(u)}")
            else:
                lines.append("    original_uris: []")
            if exp.shared_dependencies:
                lines.append("    shared_dependencies:")
                for d in exp.shared_dependencies:
                    lines.append(f"      - {format_yaml_scalar(d)}")
            else:
                lines.append("    shared_dependencies: []")
            lines.extend(
                [
                    f"    objects: {exp.objects}",
                    f"    bytes: {exp.bytes}",
                    f"    size_mib: {exp.size_mib:.2f}",
                    f"    verified: {'true' if exp.verified else 'false'}",
                ]
            )
    else:
        lines.append("experiments: []")

    if index.shared_assets:
        lines.append("shared_assets:")
        for asset in index.shared_assets:
            lines.extend(
                [
                    f"  - prefix: {format_yaml_scalar(asset.prefix)}",
                    f"    uri: {format_yaml_scalar(asset.uri)}",
                    f"    objects: {asset.objects}",
                    f"    bytes: {asset.bytes}",
                    f"    size_mib: {asset.size_mib:.2f}",
                    f"    note: {json.dumps(asset.note)}",
                ]
            )
    else:
        lines.append("shared_assets: []")

    return "\n".join(lines) + "\n"


def parse_index_yaml(text: str) -> ExperimentIndex:
    """Deserialize an ``INDEX.yaml`` string into an :class:`ExperimentIndex`."""
    data = parse_simple_yaml(text)
    bucket = str(data.get("bucket") or DEFAULT_EXPERIMENTS_BUCKET).rstrip("/")
    region = str(data.get("region") or DEFAULT_EXPERIMENTS_REGION)
    generated = str(data.get("generated_at_utc") or "")

    experiments: list[ExperimentRecord] = []
    for raw in data.get("experiments") or []:
        if not isinstance(raw, Mapping):
            continue
        folder = str(raw.get("folder") or "").strip("/")
        if not folder:
            continue
        uri = str(raw.get("uri") or f"{bucket}/{folder}/")
        orig = tuple(str(u) for u in (raw.get("original_uris") or []) if str(u).strip())
        deps = tuple(str(d) for d in (raw.get("shared_dependencies") or []) if str(d).strip())
        obj_count = int(raw.get("objects") if raw.get("objects") is not None else (raw.get("dst_objects") or 0))
        byte_count = int(raw.get("bytes") if raw.get("bytes") is not None else (raw.get("dst_bytes") or 0))
        experiments.append(
            ExperimentRecord(
                folder=folder,
                uri=uri,
                timestamp_utc=str(raw.get("timestamp_utc") or ""),
                sample_id=str(raw.get("sample_id") or ""),
                tsamerge_version=str(raw.get("tsamerge_version") or ""),
                command=str(raw.get("command") or ""),
                note=str(raw.get("note") or ""),
                timestamp_source=str(raw.get("timestamp_source") or ""),
                source_retention=str(raw.get("source_retention") or "primary_in_bucket"),
                original_uris=orig,
                shared_dependencies=deps,
                objects=obj_count,
                bytes=byte_count,
                verified=bool(raw.get("verified", True)),
            )
        )

    shared_assets: list[SharedAssetRecord] = []
    for raw in data.get("shared_assets") or []:
        if not isinstance(raw, Mapping):
            continue
        prefix = str(raw.get("prefix") or "").strip("/")
        if not prefix:
            continue
        shared_assets.append(
            SharedAssetRecord(
                prefix=prefix,
                uri=str(raw.get("uri") or f"{bucket}/{prefix}/"),
                objects=int(raw.get("objects") or 0),
                bytes=int(raw.get("bytes") or 0),
                note=str(raw.get("note") or ""),
            )
        )

    return ExperimentIndex(
        bucket=bucket,
        region=region,
        generated_at_utc=generated,
        experiments=tuple(experiments),
        shared_assets=tuple(shared_assets),
    )


def render_manifest_tsv(index: ExperimentIndex) -> str:
    """Serialize an :class:`ExperimentIndex` to a flat tab-separated ``MANIFEST.tsv``."""
    buf = io.StringIO()
    fields = [
        "folder",
        "timestamp_utc",
        "sample_id",
        "tsamerge_version",
        "objects",
        "bytes",
        "size_mib",
        "verified",
        "source_retention",
        "original_uris",
        "shared_dependencies",
        "note",
    ]
    writer = csv.DictWriter(buf, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for exp in index.experiments:
        writer.writerow(
            {
                "folder": exp.folder,
                "timestamp_utc": exp.timestamp_utc,
                "sample_id": exp.sample_id,
                "tsamerge_version": exp.tsamerge_version,
                "objects": str(exp.objects),
                "bytes": str(exp.bytes),
                "size_mib": f"{exp.size_mib:.2f}",
                "verified": "true" if exp.verified else "false",
                "source_retention": exp.source_retention,
                "original_uris": ";".join(exp.original_uris),
                "shared_dependencies": ";".join(exp.shared_dependencies),
                "note": exp.note,
            }
        )
    return buf.getvalue()


def render_bucket_readme(index: ExperimentIndex) -> str:
    """Render the top-level ``README.md`` for a unified ``tsamerge`` experiments bucket."""
    lines = [
        f"# `{index.bucket}`",
        "",
        f"Unified Google Cloud Storage archive for `tsamerge` runs, post-mass-spectrometry verification studies, and epitope prioritization benchmarks (`{index.region}`, `STANDARD`, uniform bucket-level access).",
        "",
        "## Convention & Future Runs",
        "",
        "Every experiment lives under a UTC-timestamped folder named `YYYY-MM-DD-HHhMMmSSs-<experiment-slug>/` with an `EXPERIMENT.yaml` provenance header. Root `INDEX.yaml`, `MANIFEST.tsv`, and this `README.md` are regenerated automatically from live bucket contents via `tsamerge`:",
        "",
        "```bash",
        "# Publish directly at the end of a merge or verify-ms run:",
        "tsamerge merge ... --output-dir ./COLO829_bundle --publish-gcs --experiment-name colo829-run",
        "",
        "# Or publish any local experiment directory and refresh INDEX.yaml:",
        "tsamerge experiments publish ./my_run_dir --name colo829-run --sample-id COLO829 --note \"Description\"",
        "",
        "# List indexed experiments or rebuild INDEX.yaml from live GCS contents:",
        "tsamerge experiments list",
        "tsamerge experiments reindex",
        "```",
        "",
        f"## Timestamped Experiments ({index.experiment_count} runs, {index.total_objects} objects, {index.total_size_mib:.2f} MiB)",
        "",
        "| Folder | UTC Timestamp | Objects | Size (MiB) | Note |",
        "|---|---|---:|---:|---|",
    ]
    for exp in index.experiments:
        note = exp.note.replace("|", "/")
        lines.append(f"| `{exp.folder}/` | `{exp.timestamp_utc}` | {exp.objects} | {exp.size_mib:.2f} | {note} |")

    if index.shared_assets:
        lines.extend(
            [
                "",
                f"## Shared Caches & Reference Archives ({len(index.shared_assets)} assets, {index.shared_total_objects} objects, {index.shared_total_size_mib:.2f} MiB)",
                "",
                "| Prefix | Objects | Size (MiB) | Note |",
                "|---|---:|---:|---|",
            ]
        )
        for asset in index.shared_assets:
            note = asset.note.replace("|", "/")
            lines.append(f"| `{asset.prefix}/` | {asset.objects} | {asset.size_mib:.2f} | {note} |")

    lines.extend(["", f"*Index generated at `{index.generated_at_utc}` by `tsamerge {__version__}`.*", ""])
    return "\n".join(lines)


def scan_local_experiment_dir(local_dir: str | Path) -> tuple[int, int]:
    """Count publishable files and total bytes under ``local_dir``.

    Excludes ``__pycache__``, ``.pytest_cache``, ``.DS_Store``, and ``*.pyc``
    matching ``DEFAULT_RSYNC_EXCLUDE_REGEX``.

    Parameters
    ----------
    local_dir : str or Path
        Directory to scan.

    Returns
    -------
    tuple[int, int]
        ``(file_count, total_bytes)``.
    """
    root = Path(local_dir)
    if not root.exists():
        raise FileNotFoundError(f"Experiment directory not found: {root}")
    if not root.is_dir():
        raise ValueError(f"Experiment path is not a directory: {root}")

    file_count = 0
    total_bytes = 0
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in DEFAULT_EXCLUDED_DIR_NAMES)
        for fname in sorted(filenames):
            if fname in DEFAULT_EXCLUDED_FILE_NAMES:
                continue
            if any(fname.endswith(suf) for suf in DEFAULT_EXCLUDED_SUFFIXES):
                continue
            fpath = Path(dirpath) / fname
            if fpath.is_file():
                file_count += 1
                total_bytes += fpath.stat().st_size
    return file_count, total_bytes


def parse_gcloud_ls_stats(output: str) -> tuple[int, int]:
    """Extract ``(object_count, total_bytes)`` from ``gcloud storage ls -l -r`` output."""
    total_match = None
    for line in output.splitlines():
        m = re.match(r"^\s*TOTAL:\s+(\d+)\s+objects?,\s+(\d+)\s+bytes\b", line)
        if m:
            total_match = (int(m.group(1)), int(m.group(2)))
    if total_match is not None:
        return total_match

    count = 0
    total_bytes = 0
    for line in output.splitlines():
        m = re.match(r"^\s*(\d+)\s+\d{4}-\d{2}-\d{2}T\S+\s+gs://", line)
        if m:
            count += 1
            total_bytes += int(m.group(1))
    return count, total_bytes


def run_gcloud_storage(args: Sequence[str]) -> str:
    """Execute ``gcloud storage <args>`` and return stdout, raising on errors."""
    gcloud_bin = shutil.which("gcloud")
    if not gcloud_bin:
        raise RuntimeError(
            "Google Cloud SDK ('gcloud') not found on PATH. "
            "Install gcloud and authenticate ('gcloud auth login') to publish or index GCS experiments."
        )
    cmd = [gcloud_bin, "storage", *args]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        err = (proc.stderr or proc.stdout or "").strip()
        raise RuntimeError(f"gcloud storage {' '.join(args)} failed (exit {proc.returncode}): {err}")
    return proc.stdout


def write_experiment_metadata(local_dir: str | Path, record: ExperimentRecord) -> Path:
    """Write ``EXPERIMENT.yaml`` into ``local_dir`` and return its path."""
    path = Path(local_dir) / "EXPERIMENT.yaml"
    path.write_text(render_experiment_yaml(record), encoding="utf-8")
    return path


def list_experiments(
    *,
    bucket: str | None = None,
    live: bool = False,
    runner: GCloudRunner | None = None,
) -> ExperimentIndex:
    """Load the experiment index for ``bucket`` from ``INDEX.yaml`` or a live GCS scan.

    Parameters
    ----------
    bucket : str or None
        Target GCS bucket URI (defaults to ``TSAMERGE_EXPERIMENTS_BUCKET`` or
        ``gs://tsamerge-experiments-us-east1``).
    live : bool
        When True, scan live GCS folders instead of reading cached ``INDEX.yaml``.
    runner : callable or None
        Optional command runner replacing :func:`run_gcloud_storage` (for testing).

    Returns
    -------
    ExperimentIndex
        Current experiment index.
    """
    exec_gcloud = runner or run_gcloud_storage
    resolved = resolve_experiments_bucket(bucket)
    if not live:
        try:
            text = exec_gcloud(["cat", f"{resolved}/INDEX.yaml"])
            return parse_index_yaml(text)
        except RuntimeError:
            logger.info("INDEX.yaml not found in %s; falling back to live scan", resolved)
    return reindex_experiments_bucket(bucket=resolved, dry_run=True, runner=exec_gcloud)


def reindex_experiments_bucket(
    *,
    bucket: str | None = None,
    region: str = DEFAULT_EXPERIMENTS_REGION,
    dry_run: bool = False,
    runner: GCloudRunner | None = None,
) -> ExperimentIndex:
    """Scan all timestamped folders and shared assets in ``bucket`` and rewrite index files.

    Preserves human-curated notes and ``original_uris`` from existing ``INDEX.yaml``
    entries when a folder predates ``EXPERIMENT.yaml``, while always refreshing
    exact object counts and byte sizes from live GCS listings.

    Parameters
    ----------
    bucket : str or None
        Target GCS bucket URI.
    region : str
        Bucket region recorded in ``INDEX.yaml`` (default ``"US-EAST1"``).
    dry_run : bool
        When True, build and return the index without uploading ``INDEX.yaml``,
        ``MANIFEST.tsv``, or ``README.md``.
    runner : callable or None
        Optional command runner replacing :func:`run_gcloud_storage`.

    Returns
    -------
    ExperimentIndex
        Rebuilt experiment index.
    """
    exec_gcloud = runner or run_gcloud_storage
    resolved = resolve_experiments_bucket(bucket)

    prior_experiments: dict[str, ExperimentRecord] = {}
    prior_shared: dict[str, SharedAssetRecord] = {}
    try:
        prior_text = exec_gcloud(["cat", f"{resolved}/INDEX.yaml"])
        prior_idx = parse_index_yaml(prior_text)
        prior_experiments = {e.folder: e for e in prior_idx.experiments}
        prior_shared = {s.prefix: s for s in prior_idx.shared_assets}
        if not region and prior_idx.region:
            region = prior_idx.region
    except RuntimeError:
        pass

    root_listing = exec_gcloud(["ls", f"{resolved}/"])
    exp_folders: list[str] = []
    has_shared = False
    prefix_base = f"{resolved}/"
    for line in root_listing.splitlines():
        uri = line.strip()
        if not uri.startswith(prefix_base) or not uri.endswith("/"):
            continue
        rel = uri[len(prefix_base) :].strip("/")
        if not rel:
            continue
        if rel == "shared":
            has_shared = True
            continue
        if parse_experiment_folder(rel) is not None:
            exp_folders.append(rel)

    experiments: list[ExperimentRecord] = []
    for folder in sorted(exp_folders):
        folder_uri = f"{resolved}/{folder}/"
        parsed = parse_experiment_folder(folder)
        assert parsed is not None
        folder_dt, _slug = parsed
        default_ts = folder_dt.strftime("%Y-%m-%dT%H:%M:%SZ")

        ls_out = exec_gcloud(["ls", "-l", "-r", folder_uri])
        obj_count, byte_count = parse_gcloud_ls_stats(ls_out)

        meta: dict[str, Any] = {}
        try:
            exp_yaml = exec_gcloud(["cat", f"{folder_uri}EXPERIMENT.yaml"])
            meta = parse_simple_yaml(exp_yaml)
        except RuntimeError:
            pass

        prior = prior_experiments.get(folder)
        orig_raw = meta.get("original_uris")
        if isinstance(orig_raw, list) and orig_raw:
            orig_uris = tuple(str(u) for u in orig_raw if str(u).strip())
        elif prior is not None:
            orig_uris = prior.original_uris
        else:
            orig_uris = ()

        deps_raw = meta.get("shared_dependencies")
        if isinstance(deps_raw, list) and deps_raw:
            shared_deps = tuple(str(d) for d in deps_raw if str(d).strip())
        elif prior is not None:
            shared_deps = prior.shared_dependencies
        else:
            shared_deps = ()

        experiments.append(
            ExperimentRecord(
                folder=folder,
                uri=folder_uri,
                timestamp_utc=str(meta.get("timestamp_utc") or (prior.timestamp_utc if prior else "") or default_ts),
                sample_id=str(meta.get("sample_id") or (prior.sample_id if prior else "")),
                tsamerge_version=str(meta.get("tsamerge_version") or (prior.tsamerge_version if prior else "")),
                command=str(meta.get("command") or (prior.command if prior else "")),
                note=str(meta.get("note") or (prior.note if prior else "")),
                timestamp_source=str(
                    meta.get("timestamp_source")
                    or (prior.timestamp_source if prior else "")
                    or "Folder UTC timestamp"
                ),
                source_retention=str(
                    meta.get("source_retention")
                    or (prior.source_retention if prior else "")
                    or "primary_in_bucket"
                ),
                original_uris=orig_uris,
                shared_dependencies=shared_deps,
                objects=obj_count,
                bytes=byte_count,
                verified=True,
            )
        )

    shared_assets: list[SharedAssetRecord] = []
    if has_shared:
        shared_listing = exec_gcloud(["ls", f"{resolved}/shared/"])
        shared_base = f"{resolved}/shared/"
        for line in sorted(shared_listing.splitlines()):
            uri = line.strip()
            if not uri.startswith(shared_base) or not uri.endswith("/"):
                continue
            name = uri[len(shared_base) :].strip("/")
            if not name:
                continue
            prefix = f"shared/{name}"
            ls_out = exec_gcloud(["ls", "-l", "-r", uri])
            obj_count, byte_count = parse_gcloud_ls_stats(ls_out)
            note = ""
            try:
                asset_yaml = exec_gcloud(["cat", f"{uri}ASSET.yaml"])
                asset_meta = parse_simple_yaml(asset_yaml)
                note = str(asset_meta.get("note") or "")
            except RuntimeError:
                pass
            if not note and prefix in prior_shared:
                note = prior_shared[prefix].note
            shared_assets.append(
                SharedAssetRecord(
                    prefix=prefix,
                    uri=uri,
                    objects=obj_count,
                    bytes=byte_count,
                    note=note,
                )
            )

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    index = ExperimentIndex(
        bucket=resolved,
        region=region,
        generated_at_utc=now_utc,
        experiments=tuple(experiments),
        shared_assets=tuple(shared_assets),
    )

    if not dry_run:
        with tempfile.TemporaryDirectory(prefix="tsamerge_index_") as tmpdir:
            tmp = Path(tmpdir)
            idx_path = tmp / "INDEX.yaml"
            man_path = tmp / "MANIFEST.tsv"
            rm_path = tmp / "README.md"
            idx_path.write_text(render_index_yaml(index), encoding="utf-8")
            man_path.write_text(render_manifest_tsv(index), encoding="utf-8")
            rm_path.write_text(render_bucket_readme(index), encoding="utf-8")
            exec_gcloud(["cp", str(idx_path), str(man_path), str(rm_path), f"{resolved}/"])

    return index


def publish_experiment(
    local_dir: str | Path,
    *,
    name: str | None = None,
    sample_id: str = "",
    note: str = "",
    bucket: str | None = None,
    timestamp: datetime | None = None,
    command: str = "",
    original_uris: Sequence[str] = (),
    shared_dependencies: Sequence[str] = (),
    source_retention: str = "primary_in_bucket",
    write_metadata: bool = True,
    allow_overwrite: bool = False,
    update_index: bool = True,
    dry_run: bool = False,
    runner: GCloudRunner | None = None,
) -> ExperimentRecord:
    """Publish a local ``tsamerge`` experiment directory to the unified GCS bucket.

    Writes ``EXPERIMENT.yaml`` (unless ``write_metadata=False`` or ``dry_run=True``),
    syncs all files via ``gcloud storage rsync -r``, verifies exact remote object
    and byte parity, and refreshes ``INDEX.yaml``, ``MANIFEST.tsv``, and ``README.md``.

    Parameters
    ----------
    local_dir : str or Path
        Local directory containing experiment artifacts.
    name : str or None
        Experiment slug label. Defaults to ``local_dir.name``.
    sample_id : str
        Optional sample identifier (e.g. ``"COLO829"``).
    note : str
        Human-readable summary recorded in ``EXPERIMENT.yaml`` and ``INDEX.yaml``.
    bucket : str or None
        Destination GCS bucket URI (defaults to ``TSAMERGE_EXPERIMENTS_BUCKET`` or
        ``gs://tsamerge-experiments-us-east1``).
    timestamp : datetime or None
        Optional UTC timestamp for folder naming (defaults to current UTC time).
    command : str
        Optional command invocation string recorded in metadata.
    original_uris : Sequence[str]
        Optional upstream source URIs if mirroring an existing asset.
    shared_dependencies : Sequence[str]
        Optional shared GCS URIs (such as ``shared/epitope-bench-cache-v1/``).
    source_retention : str
        Provenance retention token (e.g. ``"primary_in_bucket"`` or ``"seqdata_catalog_mirror"``).
    write_metadata : bool
        When True, write ``EXPERIMENT.yaml`` inside ``local_dir`` before syncing.
    allow_overwrite : bool
        When False, fail with ``FileExistsError`` if the target folder already exists on GCS.
    update_index : bool
        When True, run :func:`reindex_experiments_bucket` after verified upload.
    dry_run : bool
        When True, compute metadata and return the planned :class:`ExperimentRecord`
        without writing local metadata or calling GCS.
    runner : callable or None
        Optional command runner replacing :func:`run_gcloud_storage`.

    Returns
    -------
    ExperimentRecord
        Verified (or planned, when ``dry_run=True``) experiment record.
    """
    exec_gcloud = runner or run_gcloud_storage
    src = Path(local_dir).resolve()
    initial_count, initial_bytes = scan_local_experiment_dir(src)
    if initial_count == 0:
        raise ValueError(f"Refusing to publish empty experiment directory: {src}")

    resolved = resolve_experiments_bucket(bucket)
    ts = timestamp if timestamp is not None else datetime.now(timezone.utc)
    if ts.tzinfo is None:
        ts = ts.replace(tzinfo=timezone.utc)
    else:
        ts = ts.astimezone(timezone.utc)

    exp_label = (name or "").strip() or src.name
    folder = format_experiment_folder(exp_label, timestamp=ts)
    dst_uri = f"{resolved}/{folder}/"

    record = ExperimentRecord(
        folder=folder,
        uri=dst_uri,
        timestamp_utc=ts.strftime("%Y-%m-%dT%H:%M:%SZ"),
        sample_id=sample_id.strip(),
        tsamerge_version=__version__,
        command=command.strip() or "tsamerge experiments publish",
        note=note.strip(),
        timestamp_source="Publish timestamp (UTC)" if timestamp is None else "Explicit timestamp (UTC)",
        source_retention=source_retention.strip() or "primary_in_bucket",
        original_uris=tuple(str(u).strip() for u in original_uris if str(u).strip()),
        shared_dependencies=tuple(str(d).strip() for d in shared_dependencies if str(d).strip()),
        objects=initial_count,
        bytes=initial_bytes,
        verified=False,
    )

    if dry_run:
        return record

    if not allow_overwrite:
        try:
            existing = exec_gcloud(["ls", dst_uri])
            if existing.strip():
                raise FileExistsError(
                    f"Target experiment folder already exists: {dst_uri} "
                    "(pass allow_overwrite=True or choose a distinct name/timestamp)"
                )
        except RuntimeError:
            pass

    if write_metadata:
        write_experiment_metadata(src, record)

    src_count, src_bytes = scan_local_experiment_dir(src)
    exec_gcloud(
        [
            "rsync",
            "-r",
            f"--exclude={DEFAULT_RSYNC_EXCLUDE_REGEX}",
            str(src),
            dst_uri,
        ]
    )

    ls_out = exec_gcloud(["ls", "-l", "-r", dst_uri])
    dst_count, dst_bytes = parse_gcloud_ls_stats(ls_out)
    if dst_count != src_count or dst_bytes != src_bytes:
        raise RuntimeError(
            f"Upload verification failed for {dst_uri}: "
            f"expected {src_count} objects / {src_bytes} bytes, "
            f"found {dst_count} objects / {dst_bytes} bytes"
        )

    verified_record = ExperimentRecord(
        folder=record.folder,
        uri=record.uri,
        timestamp_utc=record.timestamp_utc,
        sample_id=record.sample_id,
        tsamerge_version=record.tsamerge_version,
        command=record.command,
        note=record.note,
        timestamp_source=record.timestamp_source,
        source_retention=record.source_retention,
        original_uris=record.original_uris,
        shared_dependencies=record.shared_dependencies,
        objects=dst_count,
        bytes=dst_bytes,
        verified=True,
    )

    if update_index:
        reindex_experiments_bucket(bucket=resolved, runner=exec_gcloud)

    return verified_record


def pull_experiment(
    folder: str,
    dest_dir: str | Path,
    *,
    bucket: str | None = None,
    runner: GCloudRunner | None = None,
) -> Path:
    """Download an archived experiment folder or shared prefix from GCS to ``dest_dir``.

    Parameters
    ----------
    folder : str
        Experiment folder name (e.g. ``"2026-12-10-19h46m38s-colo829-tsamerge-all9"``)
        or shared prefix (e.g. ``"shared/epitope-bench-cache-v1"``).
    dest_dir : str or Path
        Local destination directory (created automatically).
    bucket : str or None
        Source GCS bucket URI.
    runner : callable or None
        Optional command runner replacing :func:`run_gcloud_storage`.

    Returns
    -------
    Path
        Resolved local destination directory.
    """
    exec_gcloud = runner or run_gcloud_storage
    resolved = resolve_experiments_bucket(bucket)
    clean_folder = folder.strip().strip("/")
    if not clean_folder:
        raise ValueError("folder must be non-empty")
    dst = Path(dest_dir).resolve()
    dst.mkdir(parents=True, exist_ok=True)
    exec_gcloud(["rsync", "-r", f"{resolved}/{clean_folder}/", str(dst)])
    return dst


def format_experiments_table(index: ExperimentIndex) -> str:
    """Format an :class:`ExperimentIndex` as a human-readable plain-text table."""
    lines = [
        f"Bucket: {index.bucket} ({index.region})",
        f"Experiments: {index.experiment_count} ({index.total_objects} objects, {index.total_size_mib:.2f} MiB)",
    ]
    if index.experiments:
        w_folder = max(len("FOLDER"), *(len(e.folder) for e in index.experiments))
        lines.append("")
        lines.append(f"{'FOLDER':<{w_folder}}  {'OBJECTS':>7}  {'SIZE_MIB':>9}  NOTE")
        lines.append(f"{'-' * w_folder}  {'-' * 7}  {'-' * 9}  {'-' * 40}")
        for exp in index.experiments:
            lines.append(f"{exp.folder:<{w_folder}}  {exp.objects:>7d}  {exp.size_mib:>9.2f}  {exp.note}")
    if index.shared_assets:
        lines.append("")
        lines.append(
            f"Shared Assets: {len(index.shared_assets)} "
            f"({index.shared_total_objects} objects, {index.shared_total_size_mib:.2f} MiB)"
        )
        w_pref = max(len("PREFIX"), *(len(s.prefix) for s in index.shared_assets))
        lines.append(f"{'PREFIX':<{w_pref}}  {'OBJECTS':>7}  {'SIZE_MIB':>9}  NOTE")
        lines.append(f"{'-' * w_pref}  {'-' * 7}  {'-' * 9}  {'-' * 40}")
        for asset in index.shared_assets:
            lines.append(f"{asset.prefix:<{w_pref}}  {asset.objects:>7d}  {asset.size_mib:>9.2f}  {asset.note}")
    return "\n".join(lines)
