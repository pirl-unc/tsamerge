"""Tests for unified GCS experiment publishing, naming, and bucket indexing."""

from __future__ import annotations

import shutil
from datetime import datetime, timedelta, timezone
from pathlib import Path

import pytest

from tsamerge.cli import main, make_parser
from tsamerge.experiments import (
    DEFAULT_EXPERIMENTS_BUCKET,
    EXPERIMENTS_BUCKET_ENV,
    ExperimentIndex,
    ExperimentRecord,
    SharedAssetRecord,
    format_experiment_folder,
    format_experiments_table,
    list_experiments,
    parse_experiment_folder,
    parse_gcloud_ls_stats,
    parse_index_yaml,
    parse_simple_yaml,
    publish_experiment,
    pull_experiment,
    reindex_experiments_bucket,
    render_bucket_readme,
    render_experiment_yaml,
    render_index_yaml,
    render_manifest_tsv,
    resolve_experiments_bucket,
    scan_local_experiment_dir,
    slugify_experiment_name,
)


class FakeGCSStore:
    """Filesystem-backed fake ``gcloud storage`` runner for deterministic testing."""

    def __init__(self, root: Path, *, corrupt_size_delta: int = 0) -> None:
        self.root = root
        self.corrupt_size_delta = corrupt_size_delta
        self.calls: list[list[str]] = []

    def _to_path(self, uri: str) -> Path:
        assert uri.startswith("gs://"), f"unexpected URI: {uri}"
        return self.root / uri[5:].lstrip("/")

    def __call__(self, args: list[str] | tuple[str, ...]) -> str:
        cmd = list(args)
        self.calls.append(cmd)
        sub = cmd[0]

        if sub == "cat":
            p = self._to_path(cmd[1])
            if not p.is_file():
                raise RuntimeError(f"Not found: {cmd[1]}")
            return p.read_text(encoding="utf-8")

        if sub == "cp":
            dst_uri = cmd[-1]
            dst_dir = self._to_path(dst_uri)
            dst_dir.mkdir(parents=True, exist_ok=True)
            for src in cmd[1:-1]:
                sp = Path(src)
                shutil.copy2(sp, dst_dir / sp.name)
            return ""

        if sub == "rsync":
            src_arg = cmd[-2]
            dst_arg = cmd[-1]
            if src_arg.startswith("gs://"):
                src_p = self._to_path(src_arg)
                dst_p = Path(dst_arg)
                if not src_p.exists():
                    raise RuntimeError(f"Source prefix missing: {src_arg}")
                shutil.copytree(src_p, dst_p, dirs_exist_ok=True)
                return ""
            src_p = Path(src_arg)
            dst_p = self._to_path(dst_arg)
            dst_p.mkdir(parents=True, exist_ok=True)
            for fpath in sorted(src_p.rglob("*")):
                if not fpath.is_file():
                    continue
                if any(part in {"__pycache__", ".pytest_cache"} for part in fpath.parts):
                    continue
                if fpath.name == ".DS_Store" or fpath.suffix == ".pyc":
                    continue
                rel = fpath.relative_to(src_p)
                out = dst_p / rel
                out.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(fpath, out)
            return ""

        if sub == "ls":
            recursive = "-r" in cmd
            long_fmt = "-l" in cmd
            target = cmd[-1]
            p = self._to_path(target)
            if not p.exists():
                raise RuntimeError(f"One or more URLs matched no objects: {target}")
            if not recursive:
                base_uri = target.rstrip("/") + "/"
                lines: list[str] = []
                for child in sorted(p.iterdir()):
                    if child.is_dir():
                        lines.append(f"{base_uri}{child.name}/")
                    else:
                        lines.append(f"{base_uri}{child.name}")
                return "\n".join(lines) + ("\n" if lines else "")

            files = sorted(f for f in p.rglob("*") if f.is_file())
            total_bytes = sum(f.stat().st_size for f in files) + self.corrupt_size_delta
            lines = []
            for f in files:
                rel = f.relative_to(self.root).as_posix()
                if long_fmt:
                    lines.append(f"{f.stat().st_size:>10d}  2026-12-29T18:00:00Z  gs://{rel}")
                else:
                    lines.append(f"gs://{rel}")
            if long_fmt:
                lines.append(f"TOTAL: {len(files)} objects, {total_bytes} bytes")
            return "\n".join(lines) + "\n"

        raise RuntimeError(f"Unsupported fake gcloud command: {cmd}")


def test_resolve_experiments_bucket_precedence_and_validation(monkeypatch):
    monkeypatch.delenv(EXPERIMENTS_BUCKET_ENV, raising=False)
    assert resolve_experiments_bucket() == DEFAULT_EXPERIMENTS_BUCKET
    assert resolve_experiments_bucket("gs://custom-bucket/") == "gs://custom-bucket"

    monkeypatch.setenv(EXPERIMENTS_BUCKET_ENV, "gs://env-tsamerge-bucket/")
    assert resolve_experiments_bucket() == "gs://env-tsamerge-bucket"
    assert resolve_experiments_bucket("gs://explicit-bucket") == "gs://explicit-bucket"

    with pytest.raises(ValueError, match="gs://"):
        resolve_experiments_bucket("tsamerge-experiments-us-east1")
    with pytest.raises(ValueError, match="top-level GCS bucket"):
        resolve_experiments_bucket("gs://tsamerge-experiments-us-east1/nested/prefix")


def test_folder_formatting_and_parsing_utc():
    est = timezone(timedelta(hours=-5))
    ts = datetime(2026, 12, 10, 14, 46, 38, tzinfo=est)
    folder = format_experiment_folder("COLO829_tsamerge all9!!", timestamp=ts)
    assert folder == "2026-12-10-19h46m38s-colo829-tsamerge-all9"

    parsed = parse_experiment_folder(folder)
    assert parsed is not None
    parsed_dt, slug = parsed
    assert parsed_dt == datetime(2026, 12, 10, 19, 46, 38, tzinfo=timezone.utc)
    assert slug == "colo829-tsamerge-all9"

    assert parse_experiment_folder("shared") is None
    assert parse_experiment_folder("2026-13-45-99h00m00s-bad-date") is None
    assert slugify_experiment_name("HCC1395 / OpenVax Refresh") == "hcc1395-openvax-refresh"
    with pytest.raises(ValueError):
        slugify_experiment_name("___---___")


def test_yaml_tsv_readme_roundtrip():
    rec = ExperimentRecord(
        folder="2026-12-29-17h26m39s-full-proteome-epitope-prioritization",
        uri="gs://tsamerge-experiments-us-east1/2026-12-29-17h26m39s-full-proteome-epitope-prioritization/",
        timestamp_utc="2026-12-29T17:26:39Z",
        sample_id="COLO829",
        tsamerge_version="0.7.8",
        command="tsamerge merge --sample-id COLO829",
        note='Benchmark: "11.0M peptides" (UTC: exact)',
        timestamp_source="Git commit timestamp",
        source_retention="primary_in_bucket",
        original_uris=("https://github.com/pirl-unc/tsamerge/tree/v0.7.8/preprints/2026-12-29",),
        shared_dependencies=("gs://tsamerge-experiments-us-east1/shared/epitope-bench-cache-v1/",),
        objects=54,
        bytes=10992618,
        verified=True,
    )
    exp_yaml = render_experiment_yaml(rec)
    parsed_exp = parse_simple_yaml(exp_yaml)
    assert parsed_exp["folder"] == rec.folder
    assert parsed_exp["note"] == rec.note
    assert parsed_exp["original_uris"] == list(rec.original_uris)
    assert parsed_exp["shared_dependencies"] == list(rec.shared_dependencies)

    idx = ExperimentIndex(
        bucket="gs://tsamerge-experiments-us-east1",
        region="US-EAST1",
        generated_at_utc="2026-12-29T18:00:00Z",
        experiments=(rec,),
        shared_assets=(
            SharedAssetRecord(
                prefix="shared/epitope-bench-cache-v1",
                uri="gs://tsamerge-experiments-us-east1/shared/epitope-bench-cache-v1/",
                objects=120,
                bytes=6800000000,
                note="Ensembl 115 full-proteome Parquet prediction cache",
            ),
        ),
    )
    rendered_idx = render_index_yaml(idx)
    reparsed = parse_index_yaml(rendered_idx)
    assert reparsed.bucket == idx.bucket
    assert reparsed.experiment_count == 1
    assert reparsed.experiments[0].folder == rec.folder
    assert reparsed.experiments[0].note == rec.note
    assert reparsed.experiments[0].objects == 54
    assert reparsed.experiments[0].bytes == 10992618
    assert reparsed.experiments[0].shared_dependencies == rec.shared_dependencies
    assert len(reparsed.shared_assets) == 1
    assert reparsed.shared_assets[0].prefix == "shared/epitope-bench-cache-v1"

    manifest = render_manifest_tsv(reparsed)
    assert "shared/epitope-bench-cache-v1/" in manifest
    readme = render_bucket_readme(reparsed)
    assert "## Shared Caches & Reference Archives" in readme
    assert "tsamerge experiments reindex" in readme
    table = format_experiments_table(reparsed)
    assert rec.folder in table
    assert "shared/epitope-bench-cache-v1" in table


def test_scan_local_dir_excludes_pycache_and_junk(tmp_path):
    exp_dir = tmp_path / "run_a"
    (exp_dir / "audit").mkdir(parents=True)
    (exp_dir / "__pycache__").mkdir()
    (exp_dir / "COLO829_clean_peptides.tsv").write_text("peptide\nSIINFEKL\n")
    (exp_dir / "audit" / "summary.tsv").write_text("k\tv\n")
    (exp_dir / "__pycache__" / "mod.cpython-312.pyc").write_bytes(b"\x00" * 100)
    (exp_dir / ".DS_Store").write_bytes(b"\x00" * 50)

    count, total_bytes = scan_local_experiment_dir(exp_dir)
    assert count == 2
    assert total_bytes == len("peptide\nSIINFEKL\n") + len("k\tv\n")

    empty = tmp_path / "empty_dir"
    empty.mkdir()
    assert scan_local_experiment_dir(empty) == (0, 0)


def test_parse_gcloud_ls_stats():
    out = (
        "      100  2026-12-29T18:00:00Z  gs://b/run/a.tsv\n"
        "      250  2026-12-29T18:00:01Z  gs://b/run/b.tsv\n"
        "TOTAL: 2 objects, 350 bytes (350B)\n"
    )
    assert parse_gcloud_ls_stats(out) == (2, 350)
    assert parse_gcloud_ls_stats(out.splitlines()[0] + "\n") == (1, 100)


def test_publish_reindex_list_pull_end_to_end(tmp_path):
    gcs_root = tmp_path / "fake_gcs"
    store = FakeGCSStore(gcs_root)
    bucket = "gs://tsamerge-experiments-us-east1"

    # Seed one legacy folder without EXPERIMENT.yaml + one shared cache folder
    legacy_dir = gcs_root / "tsamerge-experiments-us-east1" / "2026-12-10-19h46m38s-colo829-tsamerge-all9"
    legacy_dir.mkdir(parents=True)
    (legacy_dir / "COLO829_clean_peptides.tsv").write_text("peptide\nAAAAAAAAA\n")

    shared_dir = gcs_root / "tsamerge-experiments-us-east1" / "shared" / "epitope-bench-cache-v1"
    shared_dir.mkdir(parents=True)
    (shared_dir / "ASSET.yaml").write_text('note: "Shared Ensembl 115 Parquet cache"\n')
    (shared_dir / "scores.parquet").write_bytes(b"PAR1" * 16)

    # Seed prior INDEX.yaml with curated note on legacy folder
    seed_index = ExperimentIndex(
        bucket=bucket,
        region="US-EAST1",
        generated_at_utc="2026-12-17T00:00:00Z",
        experiments=(
            ExperimentRecord(
                folder="2026-12-10-19h46m38s-colo829-tsamerge-all9",
                uri=f"{bucket}/2026-12-10-19h46m38s-colo829-tsamerge-all9/",
                timestamp_utc="2026-12-10T19:46:38Z",
                note="Original 9-pipeline COLO829 bundle",
                source_retention="seqdata_catalog_mirror",
                original_uris=("gs://igi-cell-line-genomics/homo_sapiens/COLO829/analyses/tsamerge/2026-12-10__all9/",),
            ),
        ),
    )
    (gcs_root / "tsamerge-experiments-us-east1" / "INDEX.yaml").write_text(render_index_yaml(seed_index))

    # Local experiment to publish
    local_run = tmp_path / "local_hcc1395"
    local_run.mkdir()
    (local_run / "HCC1395_clean_peptides.tsv").write_text("peptide\nYLSVILLKY\n")
    (local_run / "__pycache__").mkdir()
    (local_run / "__pycache__" / "junk.pyc").write_bytes(b"123")

    ts = datetime(2026, 12, 29, 18, 15, 0, tzinfo=timezone.utc)
    # Dry run must not mutate local dir or call GCS
    planned = publish_experiment(
        local_run,
        name="hcc1395-refresh",
        sample_id="HCC1395",
        note="Fresh HCC1395 run",
        bucket=bucket,
        timestamp=ts,
        dry_run=True,
        runner=store,
    )
    assert planned.folder == "2026-12-29-18h15m00s-hcc1395-refresh"
    assert not planned.verified
    assert not (local_run / "EXPERIMENT.yaml").exists()
    assert store.calls == []

    # Real publish
    pub = publish_experiment(
        local_run,
        name="hcc1395-refresh",
        sample_id="HCC1395",
        note="Fresh HCC1395 run",
        bucket=bucket,
        timestamp=ts,
        shared_dependencies=(f"{bucket}/shared/epitope-bench-cache-v1/",),
        runner=store,
    )
    assert pub.verified
    assert pub.objects == 2  # HCC1395_clean_peptides.tsv + EXPERIMENT.yaml (junk.pyc excluded)
    assert (local_run / "EXPERIMENT.yaml").exists()

    # Publishing again to identical timestamp without allow_overwrite fails loudly
    with pytest.raises(FileExistsError, match="already exists"):
        publish_experiment(
            local_run,
            name="hcc1395-refresh",
            bucket=bucket,
            timestamp=ts,
            runner=store,
        )

    # List reads updated INDEX.yaml preserving legacy metadata + new run + shared cache
    listed = list_experiments(bucket=bucket, runner=store)
    assert listed.experiment_count == 2
    assert [e.folder for e in listed.experiments] == [
        "2026-12-10-19h46m38s-colo829-tsamerge-all9",
        "2026-12-29-18h15m00s-hcc1395-refresh",
    ]
    assert listed.experiments[0].note == "Original 9-pipeline COLO829 bundle"
    assert listed.experiments[0].source_retention == "seqdata_catalog_mirror"
    assert listed.experiments[0].objects == 1
    assert listed.experiments[1].note == "Fresh HCC1395 run"
    assert listed.experiments[1].sample_id == "HCC1395"
    assert len(listed.shared_assets) == 1
    assert listed.shared_assets[0].note == "Shared Ensembl 115 Parquet cache"
    assert listed.shared_assets[0].objects == 2

    # Pull archived run cleanly to a new directory
    pulled = pull_experiment(pub.folder, tmp_path / "pulled_hcc", bucket=bucket, runner=store)
    assert (pulled / "HCC1395_clean_peptides.tsv").read_text() == "peptide\nYLSVILLKY\n"
    assert (pulled / "EXPERIMENT.yaml").exists()


def test_publish_detects_remote_byte_mismatch(tmp_path):
    store = FakeGCSStore(tmp_path / "fake_gcs", corrupt_size_delta=7)
    local_run = tmp_path / "run_bad"
    local_run.mkdir()
    (local_run / "data.tsv").write_text("a\tb\n1\t2\n")

    with pytest.raises(RuntimeError, match="Upload verification failed"):
        publish_experiment(
            local_run,
            name="corrupt-check",
            bucket="gs://tsamerge-experiments-us-east1",
            timestamp=datetime(2026, 12, 29, 19, 0, 0, tzinfo=timezone.utc),
            runner=store,
        )


def test_cli_experiments_parser_and_dry_run(tmp_path, capsys):
    parser = make_parser()
    m_args = parser.parse_args(["merge", "--sample-id", "COLO829", "--output-dir", str(tmp_path), "--publish-gcs"])
    assert m_args.publish_gcs == ""

    m_args2 = parser.parse_args(
        ["merge", "--sample-id", "COLO829", "--output-dir", str(tmp_path), "--publish-gcs", "gs://other-bucket"]
    )
    assert m_args2.publish_gcs == "gs://other-bucket"

    run_dir = tmp_path / "bundle"
    run_dir.mkdir()
    (run_dir / "COLO829_clean_peptides.tsv").write_text("peptide\nSIINFEKL\n")
    rc = main(["experiments", "publish", str(run_dir), "--name", "colo829-test", "--dry-run"])
    assert rc == 0
    captured = capsys.readouterr().out
    assert "Planned publish" in captured
    assert "colo829-test" in captured
    assert DEFAULT_EXPERIMENTS_BUCKET in captured


def test_reindex_dry_run_does_not_upload(tmp_path):
    gcs_root = tmp_path / "fake_gcs"
    exp = gcs_root / "tsamerge-experiments-us-east1" / "2026-12-29-18h00m00s-smoke"
    exp.mkdir(parents=True)
    (exp / "out.tsv").write_text("ok\n")
    store = FakeGCSStore(gcs_root)

    idx = reindex_experiments_bucket(bucket="gs://tsamerge-experiments-us-east1", dry_run=True, runner=store)
    assert idx.experiment_count == 1
    assert not any(c[0] == "cp" for c in store.calls)
