"""Built-in MHC Class I presentation rescoring hooks powered by ``mhctools``.

Delegates predictor execution, multi-core batching, and allele handling to
``mhctools`` (supporting ``NetMHCpan42``, ``NetMHCpan41``, ``MHCflurry``,
``MixMHCpred``, ``BigMHC_EL``, ``CapHLA_EL``, and any other ``mhctools``
predictor), while providing:

- Uniform per-``(peptide, allele)`` score normalization (``AlleleScore``)
- Optional on-disk TSV score caching (``--score-cache``) and ``PrecomputedScorer``
- Allele-consistent cross-predictor reporting (zero allele cross-reporting)
- Configurable selection criteria (default: 2.0% union across NetMHCpan EL
  ``%Rank`` and MHCflurry presentation percentile)
- Protein-level peptide count & best-score rollups with auditable zero-peptide filtering
"""

from __future__ import annotations

import csv
import importlib
import inspect
import math
import os
import re
import shutil
import sqlite3
import threading
from collections import defaultdict
from collections.abc import Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Protocol, runtime_checkable

from .models import CanonicalProtein, PeptideRecord

ALLELE_SCORE_FIELDS = (
    "peptide",
    "allele",
    "predictor",
    "rank_el_pct",
    "score_el",
    "rank_ba_pct",
    "affinity_nm",
    "presentation_pct",
    "presentation_score",
    "processing_score",
    "affinity_pct",
    "n_flank",
    "c_flank",
)


def normalize_hla_allele(allele: str) -> str:
    """Normalize MHC allele names across species via ``mhcgnomes`` (with fallback)."""
    a = allele.strip()
    if not a:
        return a
    try:
        mhcgnomes = importlib.import_module("mhcgnomes")
        parsed = mhcgnomes.parse(a, raise_on_error=False)
        if parsed is not None:
            norm = parsed.to_string()
            if norm:
                return norm
    except Exception:
        pass
    m = re.fullmatch(r"(?:HLA-)?([ABCEFG])\*?(\d{2,3}:\d{2,3}(?::\d{2,3})*)", a, flags=re.IGNORECASE)
    if m:
        return f"HLA-{m.group(1).upper()}*{m.group(2)}"
    m4 = re.fullmatch(r"(?:HLA-)?([ABCEFG])\*?(\d{2})(\d{2})", a, flags=re.IGNORECASE)
    if m4:
        return f"HLA-{m4.group(1).upper()}*{m4.group(2)}:{m4.group(3)}"
    return a


@dataclass(frozen=True)
class AlleleScore:
    """One predictor's score for a single ``(peptide, allele)`` pair (and optional flank context)."""

    peptide: str
    allele: str
    predictor: str
    rank_el_pct: float | None = None
    score_el: float | None = None
    rank_ba_pct: float | None = None
    affinity_nm: float | None = None
    presentation_pct: float | None = None
    presentation_score: float | None = None
    processing_score: float | None = None
    affinity_pct: float | None = None
    n_flank: str = ""
    c_flank: str = ""


@dataclass(frozen=True)
class SelectionCriteria:
    """Configurable MHC presentation passing thresholds across predictors.

    Defaults match the Biognosys 2.0% union rule:
    ``netmhcpan_el_pr <= 2.0 OR mhcflurry_pres_pr <= 2.0``.
    """

    mode: str = "union"  # "union" | "intersection" | "none"
    max_netmhcpan_rank_el_pct: float = 2.0
    max_netmhcpan_rank_ba_pct: float | None = None
    max_mhcflurry_presentation_pct: float = 2.0
    min_mhcflurry_presentation_score: float | None = None
    max_affinity_nm: float | None = None
    filter_passing: bool = True

    def __post_init__(self) -> None:
        if self.mode not in ("union", "intersection", "none"):
            raise ValueError(
                f"Unsupported selection mode {self.mode!r}; expected 'union', 'intersection', or 'none'"
            )


@runtime_checkable
class PeptideScorer(Protocol):
    """Protocol implemented by ``MHCToolsScorer``, ``PrecomputedScorer``, and custom scorers."""

    name: str

    def score(
        self,
        peptides: Sequence[str],
        alleles: Sequence[str],
        *,
        flanks: Mapping[str, tuple[str, str]] | None = None,
    ) -> list[AlleleScore]:
        """Score every ``(peptide, allele)`` combination and return ``AlleleScore`` rows."""
        ...


def format_predictor_column(predictor: str, metric: str) -> str:
    """Format a canonical ``<tool>_<metric>[_no_flank]`` score column name.

    Flanking sequences are the default for flank-aware models such as MHCflurry;
    when a predictor name carries the ``_no_flank`` suffix (e.g.
    ``"mhcflurry_no_flank"``), ``_no_flank`` is placed at the end of the column
    name (e.g. ``"mhcflurry_pres_pr_no_flank"``).

    Parameters
    ----------
    predictor : str
        Predictor or column prefix (e.g. ``"mhcflurry"``,
        ``"mhcflurry_no_flank"``, ``"netmhcpan"``, ``"netmhcpan42"``).
    metric : str
        Canonical metric token (e.g. ``"pres"``, ``"pres_pr"``, ``"ba"``,
        ``"ba_pr"``, ``"proc"``, ``"el"``, ``"el_pr"``, ``"best_allele"``).

    Returns
    -------
    str
        Formatted column name following the canonical naming convention.
    """
    base = predictor
    suffix = ""
    if base.endswith("_no_flank"):
        base = base[: -len("_no_flank")]
        suffix = "_no_flank"
    return f"{base}_{metric}{suffix}"


def _parse_optional_float(value: Any) -> float | None:
    if value is None:
        return None
    s = str(value).strip()
    if not s or s.lower() in ("na", "nan", "none"):
        return None
    val = float(s)
    return None if math.isnan(val) else val


def load_scores_tsv(path: str | Path) -> list[AlleleScore]:
    """Load per-``(peptide, allele, predictor)`` scores from a standardized TSV."""
    rows: list[AlleleScore] = []
    with Path(path).open() as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            pep = (r.get("peptide") or "").strip().upper()
            allele = normalize_hla_allele(r.get("allele") or "")
            predictor = (r.get("predictor") or "").strip()
            if not pep or not allele or not predictor:
                continue
            rows.append(
                AlleleScore(
                    peptide=pep,
                    allele=allele,
                    predictor=predictor,
                    rank_el_pct=_parse_optional_float(r.get("rank_el_pct")),
                    score_el=_parse_optional_float(r.get("score_el")),
                    rank_ba_pct=_parse_optional_float(r.get("rank_ba_pct")),
                    affinity_nm=_parse_optional_float(r.get("affinity_nm")),
                    presentation_pct=_parse_optional_float(r.get("presentation_pct")),
                    presentation_score=_parse_optional_float(r.get("presentation_score")),
                    processing_score=_parse_optional_float(r.get("processing_score")),
                    affinity_pct=_parse_optional_float(r.get("affinity_pct")),
                    n_flank=(r.get("n_flank") or "").strip().upper(),
                    c_flank=(r.get("c_flank") or "").strip().upper(),
                )
            )
    return rows


def save_scores_tsv(path: str | Path, scores: Sequence[AlleleScore]) -> None:
    """Persist per-``(peptide, allele, predictor)`` scores to a standardized TSV."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(ALLELE_SCORE_FIELDS), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for s in sorted(scores, key=lambda x: (x.predictor, x.peptide, x.allele, x.n_flank, x.c_flank)):
            writer.writerow({
                "peptide": s.peptide,
                "allele": s.allele,
                "predictor": s.predictor,
                "rank_el_pct": "" if s.rank_el_pct is None else f"{s.rank_el_pct:.4f}",
                "score_el": "" if s.score_el is None else f"{s.score_el:.6f}",
                "rank_ba_pct": "" if s.rank_ba_pct is None else f"{s.rank_ba_pct:.4f}",
                "affinity_nm": "" if s.affinity_nm is None else f"{s.affinity_nm:.2f}",
                "presentation_pct": "" if s.presentation_pct is None else f"{s.presentation_pct:.6f}",
                "presentation_score": "" if s.presentation_score is None else f"{s.presentation_score:.6f}",
                "processing_score": "" if s.processing_score is None else f"{s.processing_score:.6f}",
                "affinity_pct": "" if s.affinity_pct is None else f"{s.affinity_pct:.6f}",
                "n_flank": s.n_flank,
                "c_flank": s.c_flank,
            })


SQLITE_CACHE_SUFFIXES = frozenset({".sqlite", ".sqlite3", ".db"})


def _is_sqlite_cache_path(path: Path) -> bool:
    return path.suffix.lower() in SQLITE_CACHE_SUFFIXES


class SQLiteScoreCache:
    """Thread-safe incremental SQLite cache keyed by ``(predictor, peptide, allele)``.

    Supports O(query) batch lookups, immediate per-chunk transactional commits
    (zero lost work on interruption), and sharing across samples/runs.
    """

    def __init__(self, path: str | Path) -> None:
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._lock = threading.Lock()
        self._init_schema()

    def _connect(self) -> sqlite3.Connection:
        conn = sqlite3.connect(str(self.path), timeout=60.0)
        conn.execute("PRAGMA journal_mode=WAL")
        conn.execute("PRAGMA synchronous=NORMAL")
        return conn

    def _init_schema(self) -> None:
        with self._lock, self._connect() as conn:
            conn.execute(
                """
                CREATE TABLE IF NOT EXISTS allele_scores (
                    predictor TEXT NOT NULL,
                    peptide TEXT NOT NULL,
                    allele TEXT NOT NULL,
                    n_flank TEXT NOT NULL DEFAULT '',
                    c_flank TEXT NOT NULL DEFAULT '',
                    rank_el_pct REAL,
                    score_el REAL,
                    rank_ba_pct REAL,
                    affinity_nm REAL,
                    presentation_pct REAL,
                    presentation_score REAL,
                    processing_score REAL,
                    affinity_pct REAL,
                    PRIMARY KEY (predictor, peptide, allele, n_flank, c_flank)
                )
                """
            )
            cols = {row[1] for row in conn.execute("PRAGMA table_info(allele_scores)").fetchall()}
            if "n_flank" not in cols or "c_flank" not in cols:
                # Migrate legacy 3-key table cleanly to 5-key flank-aware schema
                conn.execute(
                    """
                    CREATE TABLE allele_scores_v2 (
                        predictor TEXT NOT NULL,
                        peptide TEXT NOT NULL,
                        allele TEXT NOT NULL,
                        n_flank TEXT NOT NULL DEFAULT '',
                        c_flank TEXT NOT NULL DEFAULT '',
                        rank_el_pct REAL,
                        score_el REAL,
                        rank_ba_pct REAL,
                        affinity_nm REAL,
                        presentation_pct REAL,
                        presentation_score REAL,
                        processing_score REAL,
                        affinity_pct REAL,
                        PRIMARY KEY (predictor, peptide, allele, n_flank, c_flank)
                    )
                    """
                )
                conn.execute(
                    """
                    INSERT OR REPLACE INTO allele_scores_v2 (
                        predictor, peptide, allele, n_flank, c_flank,
                        rank_el_pct, score_el, rank_ba_pct, affinity_nm,
                        presentation_pct, presentation_score, processing_score, affinity_pct
                    )
                    SELECT predictor, peptide, allele, '', '',
                           rank_el_pct, score_el, rank_ba_pct, affinity_nm,
                           presentation_pct, presentation_score, processing_score, affinity_pct
                    FROM allele_scores
                    """
                )
                conn.execute("DROP TABLE allele_scores")
                conn.execute("ALTER TABLE allele_scores_v2 RENAME TO allele_scores")

    def fetch(
        self,
        predictor: str,
        peptides: Sequence[str],
        alleles: Sequence[str],
        *,
        flanks: Mapping[str, tuple[str, str]] | None = None,
    ) -> dict[tuple[str, str], AlleleScore]:
        """Fetch cached rows for ``(predictor, peptides, alleles)`` keyed by ``(peptide, allele)``.

        When ``flanks`` is provided, only rows matching each peptide's exact
        ``(n_flank, c_flank)`` context are returned; otherwise only unflanked
        (``("", "")``) rows match.
        """
        if not peptides or not alleles:
            return {}
        unique_peps = list(dict.fromkeys(peptides))
        norm_alleles = list(dict.fromkeys(normalize_hla_allele(a) for a in alleles))
        want_flank = {
            p: (flanks.get(p, ("", "")) if flanks is not None else ("", ""))
            for p in unique_peps
        }
        out: dict[tuple[str, str], AlleleScore] = {}
        # Keep SQLite bind-parameter count comfortably below SQLITE_MAX_VARIABLE_NUMBER (999)
        batch_size = max(1, 900 - len(norm_alleles))
        al_placeholders = ",".join("?" for _ in norm_alleles)
        with self._lock, self._connect() as conn:
            for start in range(0, len(unique_peps), batch_size):
                pep_chunk = unique_peps[start : start + batch_size]
                pep_placeholders = ",".join("?" for _ in pep_chunk)
                sql = (
                    "SELECT peptide, allele, predictor, rank_el_pct, score_el, rank_ba_pct, "
                    "affinity_nm, presentation_pct, presentation_score, processing_score, affinity_pct, "
                    "n_flank, c_flank "
                    "FROM allele_scores "
                    f"WHERE predictor = ? AND allele IN ({al_placeholders}) "
                    f"AND peptide IN ({pep_placeholders})"
                )
                params: list[Any] = [predictor, *norm_alleles, *pep_chunk]
                for row in conn.execute(sql, params):
                    nf, cf = row[11] or "", row[12] or ""
                    if want_flank.get(row[0], ("", "")) != (nf, cf):
                        continue
                    sc = AlleleScore(
                        peptide=row[0],
                        allele=row[1],
                        predictor=row[2],
                        rank_el_pct=row[3],
                        score_el=row[4],
                        rank_ba_pct=row[5],
                        affinity_nm=row[6],
                        presentation_pct=row[7],
                        presentation_score=row[8],
                        processing_score=row[9],
                        affinity_pct=row[10],
                        n_flank=nf,
                        c_flank=cf,
                    )
                    out[(sc.peptide, sc.allele)] = sc
        return out

    def put_many(self, scores: Sequence[AlleleScore]) -> int:
        """Persist rows incrementally in a single transaction."""
        if not scores:
            return 0
        payload = [
            (
                s.predictor,
                s.peptide,
                normalize_hla_allele(s.allele),
                s.n_flank,
                s.c_flank,
                s.rank_el_pct,
                s.score_el,
                s.rank_ba_pct,
                s.affinity_nm,
                s.presentation_pct,
                s.presentation_score,
                s.processing_score,
                s.affinity_pct,
            )
            for s in scores
        ]
        with self._lock, self._connect() as conn:
            conn.executemany(
                """
                INSERT OR REPLACE INTO allele_scores (
                    predictor, peptide, allele, n_flank, c_flank,
                    rank_el_pct, score_el, rank_ba_pct,
                    affinity_nm, presentation_pct, presentation_score, processing_score, affinity_pct
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                """,
                payload,
            )
        return len(payload)

    def import_tsv(self, tsv_path: str | Path) -> int:
        """Import an existing ``save_scores_tsv`` file into this SQLite cache."""
        rows = load_scores_tsv(tsv_path)
        return self.put_many(rows)

    def count(self) -> int:
        with self._lock, self._connect() as conn:
            row = conn.execute("SELECT COUNT(*) FROM allele_scores").fetchone()
            return int(row[0]) if row else 0


def _configure_mhcflurry_backend(backend: str | None) -> None:
    if not backend:
        return
    try:
        nn = importlib.import_module("mhcflurry.class1_neural_network")
    except ImportError:
        return
    configure = getattr(nn, "configure_pytorch", None)
    if callable(configure):
        configure(backend=backend)


def _import_mhctools() -> Any:
    try:
        mhctools = importlib.import_module("mhctools")
    except ImportError as exc:
        raise ImportError(
            "mhctools is required for live MHC scoring. Install with `pip install 'tsamerge[scoring]'`."
        ) from exc
    return mhctools


def _peptide_results_to_allele_scores(
    results: Sequence[Any],
    *,
    predictor_name: str,
    flanks: Mapping[str, tuple[str, str]] | None = None,
) -> list[AlleleScore]:
    """Convert ``mhctools`` ``PeptideResult`` objects into flat ``AlleleScore`` rows."""
    is_mhcflurry = "mhcflurry" in predictor_name.lower()
    rows: list[AlleleScore] = []

    for res in results:
        pep = str(res.peptide).strip().upper()
        nf, cf = flanks.get(pep, ("", "")) if flanks is not None else ("", "")
        proc_score: float | None = None
        by_allele: dict[str, dict[str, float | None]] = {}

        for pred in res.preds:
            kind = str(pred.kind)
            if kind == "antigen_processing":
                proc_score = _parse_optional_float(pred.score)
                continue
            allele = normalize_hla_allele(str(pred.allele or ""))
            if not allele:
                continue
            slot = by_allele.setdefault(allele, {})
            if kind == "pMHC_presentation":
                if is_mhcflurry:
                    slot["presentation_pct"] = _parse_optional_float(pred.percentile_rank)
                    slot["presentation_score"] = _parse_optional_float(pred.score)
                else:
                    slot["rank_el_pct"] = _parse_optional_float(pred.percentile_rank)
                    slot["score_el"] = _parse_optional_float(pred.score)
            elif kind == "pMHC_affinity":
                slot["affinity_nm"] = _parse_optional_float(pred.value)
                if is_mhcflurry:
                    slot["affinity_pct"] = _parse_optional_float(pred.percentile_rank)
                else:
                    slot["rank_ba_pct"] = _parse_optional_float(pred.percentile_rank)

        for allele, vals in by_allele.items():
            rows.append(
                AlleleScore(
                    peptide=pep,
                    allele=allele,
                    predictor=predictor_name,
                    rank_el_pct=vals.get("rank_el_pct"),
                    score_el=vals.get("score_el"),
                    rank_ba_pct=vals.get("rank_ba_pct"),
                    affinity_nm=vals.get("affinity_nm"),
                    presentation_pct=vals.get("presentation_pct"),
                    presentation_score=vals.get("presentation_score"),
                    processing_score=proc_score,
                    affinity_pct=vals.get("affinity_pct"),
                    n_flank=nf,
                    c_flank=cf,
                )
            )
    return rows


class MHCToolsScorer:
    """Thin adapter delegating MHC scoring to any ``mhctools`` predictor.

    Works with ``NetMHCpan42``, ``NetMHCpan41``, ``MHCflurry``, ``MixMHCpred``,
    ``BigMHC_EL``, ``CapHLA_EL``, ``NetMHCIIpan43_EL``, or any pre-instantiated
    ``mhctools`` predictor object.
    """

    def __init__(
        self,
        predictor_class_or_instance: Any,
        *,
        name: str | None = None,
        use_flanks: bool = True,
        min_length: int = 8,
        max_length: int = 15,
        pytorch_backend: str | None = None,
        predictor_kwargs: Mapping[str, Any] | None = None,
    ) -> None:
        self._target = predictor_class_or_instance
        self._predictor_kwargs = dict(predictor_kwargs or {})
        self.use_flanks = use_flanks
        self.min_length = min_length
        self.max_length = max_length
        self.pytorch_backend = pytorch_backend
        if name is not None:
            self.name = name
        elif isinstance(predictor_class_or_instance, str):
            self.name = predictor_class_or_instance.lower()
        elif isinstance(predictor_class_or_instance, type):
            self.name = predictor_class_or_instance.__name__.lower()
        else:
            self.name = type(predictor_class_or_instance).__name__.lower()

    @classmethod
    def from_name(
        cls,
        predictor_name: str,
        *,
        name: str | None = None,
        use_flanks: bool = True,
        min_length: int = 8,
        max_length: int = 15,
        pytorch_backend: str | None = None,
        **predictor_kwargs: Any,
    ) -> "MHCToolsScorer":
        """Create a scorer by ``mhctools`` class name (e.g. ``'NetMHCpan42'``, ``'MHCflurry'``, ``'MixMHCpred'``)."""
        return cls(
            predictor_name,
            name=name or predictor_name.lower(),
            use_flanks=use_flanks,
            min_length=min_length,
            max_length=max_length,
            pytorch_backend=pytorch_backend,
            predictor_kwargs=predictor_kwargs,
        )

    def _build_predictor(self, alleles: list[str]) -> Any:
        if self.pytorch_backend:
            _configure_mhcflurry_backend(self.pytorch_backend)
        target = self._target
        if isinstance(target, str):
            mhctools = _import_mhctools()
            if not hasattr(mhctools, target):
                raise ValueError(f"Unknown mhctools predictor {target!r}")
            target = getattr(mhctools, target)
        if isinstance(target, type):
            return target(alleles=alleles, **self._predictor_kwargs)
        return target

    def score(
        self,
        peptides: Sequence[str],
        alleles: Sequence[str],
        *,
        flanks: Mapping[str, tuple[str, str]] | None = None,
    ) -> list[AlleleScore]:
        if not peptides or not alleles:
            return []
        norm_alleles = [normalize_hla_allele(a) for a in alleles]
        valid_peps = sorted({p for p in peptides if self.min_length <= len(p) <= self.max_length})
        if not valid_peps:
            return []

        predictor = self._build_predictor(norm_alleles)

        if hasattr(predictor, "predict"):
            kwargs: dict[str, Any] = {}
            used_flanks: Mapping[str, tuple[str, str]] | None = None
            if self.use_flanks and flanks:
                has_any_flank = any(flanks.get(p, ("", "")) != ("", "") for p in valid_peps)
                if has_any_flank:
                    sig = inspect.signature(predictor.predict)
                    if "n_flanks" in sig.parameters and "c_flanks" in sig.parameters:
                        kwargs["n_flanks"] = [flanks.get(p, ("", ""))[0] for p in valid_peps]
                        kwargs["c_flanks"] = [flanks.get(p, ("", ""))[1] for p in valid_peps]
                        used_flanks = flanks
            results = predictor.predict(valid_peps, **kwargs)
            return _peptide_results_to_allele_scores(results, predictor_name=self.name, flanks=used_flanks)

        # Fallback for legacy mhctools predictors exposing only predict_peptides()
        preds = predictor.predict_peptides(valid_peps)
        rows: list[AlleleScore] = []
        is_mhcflurry = "mhcflurry" in self.name.lower()
        for bp in preds:
            allele = normalize_hla_allele(str(bp.allele))
            pct = _parse_optional_float(bp.percentile_rank)
            sc = _parse_optional_float(bp.score)
            aff = _parse_optional_float(bp.affinity)
            rows.append(
                AlleleScore(
                    peptide=str(bp.peptide).strip().upper(),
                    allele=allele,
                    predictor=self.name,
                    rank_el_pct=None if is_mhcflurry else pct,
                    score_el=None if is_mhcflurry else sc,
                    affinity_nm=aff,
                    presentation_pct=pct if is_mhcflurry else None,
                    presentation_score=sc if is_mhcflurry else None,
                )
            )
        return rows


def NetMHCpanScorer(
    binary: str | Path | None = None,
    *,
    predictor_class: str = "NetMHCpan42",
    mode: str = "binding_affinity",
    process_limit: int = -1,
    max_peptides_per_file: int = 10000,
    min_length: int = 8,
    max_length: int = 15,
    name: str = "netmhcpan",
) -> MHCToolsScorer:
    """Create a parallel ``mhctools`` NetMHCpan scorer (default: ``NetMHCpan42`` with ``-BA``).

    In ``mode="binding_affinity"``, ``mhctools.NetMHCpan42`` passes ``-BA`` and
    returns **both** eluted-ligand ``%Rank_EL`` (``pMHC_presentation``) and
    binding affinity nM (``pMHC_affinity``) in a single multi-core pass.
    """
    if binary is not None:
        exe = str(binary)
    else:
        pc_low = predictor_class.lower()
        ver_match = re.search(r"(\d)(\d)$", pc_low)
        ver_bin = f"netMHCpan-{ver_match.group(1)}.{ver_match.group(2)}" if ver_match else "netMHCpan-4.2"
        env_bin = os.environ.get("NETMHCPAN_BIN")
        exe = (
            (env_bin if (env_bin and pc_low == "netmhcpan42") else None)
            or shutil.which(ver_bin)
            or (env_bin if env_bin else None)
            or shutil.which("netMHCpan")
            or ver_bin
        )
    return MHCToolsScorer.from_name(
        predictor_class,
        name=name,
        use_flanks=False,
        min_length=min_length,
        max_length=max_length,
        program_name=exe,
        mode=mode,
        process_limit=process_limit,
        max_peptides_per_file=max_peptides_per_file,
    )


def MHCflurryScorer(
    *,
    use_flanks: bool = True,
    models_path: str | Path | None = None,
    include_affinity_percentile_ranks: bool = False,
    presentation_allele_mode: str = "per_allele",
    pytorch_backend: str | None = None,
    predictor: Any | None = None,
    min_length: int = 8,
    max_length: int = 15,
    name: str | None = None,
) -> MHCToolsScorer:
    """Create a per-allele ``mhctools.MHCflurry`` Class 1 presentation scorer.

    Flanking sequences are enabled by default (``use_flanks=True``, scorer name
    ``"mhcflurry"``). Passing ``use_flanks=False`` defaults the scorer name to
    ``"mhcflurry_no_flank"`` so cached scores and emitted columns carry the
    ``_no_flank`` suffix without colliding with flanked runs.

    Parameters
    ----------
    use_flanks : bool
        Pass N/C flanking sequences to MHCflurry when available (default: ``True``).
    pytorch_backend : str, optional
        Optional PyTorch backend forwarded to ``mhcflurry`` (``"auto"``,
        ``"mps"``, ``"gpu"``, or ``"cpu"``). Defaults to ``None`` (which leaves
        ``mhcflurry``'s default ``"auto"`` selection: CUDA > Apple Silicon MPS > CPU).
    """
    resolved_name = name if name is not None else ("mhcflurry" if use_flanks else "mhcflurry_no_flank")
    if predictor is not None:
        return MHCToolsScorer(
            predictor,
            name=resolved_name,
            use_flanks=use_flanks,
            min_length=min_length,
            max_length=max_length,
            pytorch_backend=pytorch_backend,
        )
    kwargs: dict[str, Any] = {
        "include_affinity_percentile_ranks": include_affinity_percentile_ranks,
        "presentation_allele_mode": presentation_allele_mode,
    }
    if models_path is not None:
        kwargs["models_path"] = str(models_path)
    return MHCToolsScorer.from_name(
        "MHCflurry",
        name=resolved_name,
        use_flanks=use_flanks,
        min_length=min_length,
        max_length=max_length,
        pytorch_backend=pytorch_backend,
        **kwargs,
    )


class PrecomputedScorer:
    """Scorer backed by a precomputed ``(peptide, allele, predictor)`` TSV or score list."""

    def __init__(
        self,
        scores: Sequence[AlleleScore] | str | Path,
        *,
        predictor: str | None = None,
        name: str | None = None,
    ) -> None:
        raw = load_scores_tsv(scores) if isinstance(scores, (str, Path)) else list(scores)
        if predictor is not None:
            raw = [s for s in raw if s.predictor == predictor]
        self._scores = raw
        inferred = predictor or (raw[0].predictor if raw else "precomputed")
        self.name = name or inferred

    def score(
        self,
        peptides: Sequence[str],
        alleles: Sequence[str],
        *,
        flanks: Mapping[str, tuple[str, str]] | None = None,
    ) -> list[AlleleScore]:
        del flanks
        pep_set = set(peptides)
        allele_set = {normalize_hla_allele(a) for a in alleles} if alleles else None
        return [
            s
            for s in self._scores
            if s.peptide in pep_set and (allele_set is None or s.allele in allele_set)
        ]


def _best_netmhcpan_row(rows: Sequence[AlleleScore]) -> AlleleScore | None:
    scored = [r for r in rows if r.rank_el_pct is not None]
    if not scored:
        return None
    return min(
        scored,
        key=lambda r: (
            r.rank_el_pct if r.rank_el_pct is not None else float("inf"),
            r.affinity_nm if r.affinity_nm is not None else float("inf"),
            r.allele,
        ),
    )


def _best_netmhcpan_ba_row(rows: Sequence[AlleleScore]) -> AlleleScore | None:
    scored = [r for r in rows if r.rank_ba_pct is not None]
    if not scored:
        return None
    return min(
        scored,
        key=lambda r: (
            r.rank_ba_pct if r.rank_ba_pct is not None else float("inf"),
            r.affinity_nm if r.affinity_nm is not None else float("inf"),
            r.allele,
        ),
    )


def _best_mhcflurry_row(rows: Sequence[AlleleScore]) -> AlleleScore | None:
    scored = [r for r in rows if r.presentation_pct is not None]
    if not scored:
        return None
    return min(
        scored,
        key=lambda r: (
            r.presentation_pct if r.presentation_pct is not None else float("inf"),
            r.affinity_nm if r.affinity_nm is not None else float("inf"),
            r.allele,
        ),
    )


def _best_generic_row(rows: Sequence[AlleleScore]) -> AlleleScore | None:
    if not rows:
        return None
    return min(
        rows,
        key=lambda r: (
            r.rank_el_pct if r.rank_el_pct is not None else float("inf"),
            r.presentation_pct if r.presentation_pct is not None else float("inf"),
            r.affinity_nm if r.affinity_nm is not None else float("inf"),
            r.allele,
        ),
    )


def score_and_filter_peptides(
    peptides: Sequence[PeptideRecord],
    *,
    alleles: Sequence[str],
    scorers: Sequence[PeptideScorer],
    criteria: SelectionCriteria | None = None,
    score_cache: str | Path | SQLiteScoreCache | None = None,
    netmhcpan_prefix: str = "netmhcpan",
    mhcflurry_prefix: str = "mhcflurry",
    min_length: int | None = None,
    max_length: int | None = None,
    chunk_size: int | None = None,
    concurrent_scorers: bool = False,
) -> tuple[list[PeptideRecord], list[PeptideRecord], list[AlleleScore]]:
    """Score peptides across ``alleles`` with one or more scorers and apply selection criteria.

    Peptides shorter than ``min_length`` (or longer than ``max_length``) are
    never passed to MHC predictors; they are flagged
    (``too_short_for_prediction`` / ``too_long_for_prediction``) with
    ``pass_selection=False`` and excluded when ``criteria.filter_passing=True``.

    ``score_cache`` accepts either a TSV path (loaded/rewritten once), a
    ``.sqlite`` / ``.sqlite3`` / ``.db`` path, or an existing
    :class:`SQLiteScoreCache` instance. With a SQLite cache and optional
    ``chunk_size`` (e.g. ``20_000``), fresh predictions are committed
    incrementally after each chunk so interrupted runs never lose work.
    Set ``concurrent_scorers=True`` to execute independent scorers (e.g., CPU
    ``NetMHCpan`` alongside Apple Silicon MPS / CUDA GPU ``MHCflurry``)
    simultaneously.

    Attaches canonical allele-consistent summary fields onto each ``PeptideRecord.scores``:
    - NetMHCpan: ``{netmhcpan_prefix}_best_allele``, ``{netmhcpan_prefix}_el_pr``,
      ``{netmhcpan_prefix}_el``, ``{netmhcpan_prefix}_ba``, ``{netmhcpan_prefix}_ba_pr``,
      ``pass_{netmhcpan_prefix}``
    - MHCflurry (default flanked; ``_no_flank`` suffix when ``use_flanks=False``):
      ``{mhcflurry_prefix}_best_allele``, ``{mhcflurry_prefix}_pres_pr``,
      ``{mhcflurry_prefix}_pres``, ``{mhcflurry_prefix}_proc``,
      ``{mhcflurry_prefix}_ba``, ``{mhcflurry_prefix}_ba_pr``,
      ``pass_{mhcflurry_prefix}``, ``pass_{mhcflurry_prefix}_pres05``
    - When both ran: ``{mhcflurry_prefix}_pres_pr_at_{netmhcpan_prefix}_allele``
    - Always: ``pass_selection``

    Returns ``(kept_peptides, excluded_peptides, all_allele_scores)``.
    """
    if not peptides or not scorers:
        return list(peptides), [], []
    if chunk_size is not None and chunk_size < 1:
        raise ValueError("chunk_size must be >= 1")

    crit = criteria or SelectionCriteria()
    eff_min_length = (
        min_length
        if min_length is not None
        else min((getattr(s, "min_length", 8) for s in scorers), default=8)
    )
    eff_max_length = (
        max_length
        if max_length is not None
        else max((getattr(s, "max_length", 15) for s in scorers), default=15)
    )
    norm_alleles = [normalize_hla_allele(a) for a in alleles]
    scorable = [p for p in peptides if eff_min_length <= p.length <= eff_max_length]
    unique_peps = sorted({p.peptide for p in scorable})
    flanks = {p.peptide: (p.n_flank, p.c_flank) for p in scorable if p.n_flank or p.c_flank}

    # Optional score cache: incremental SQLite or legacy TSV (keyed by flanks for flank-aware scorers)
    sqlite_cache: SQLiteScoreCache | None = None
    tsv_cache_path: Path | None = None
    cache_map: dict[tuple[str, str, str, str, str], AlleleScore] = {}
    cache_lock = threading.Lock()
    cache_updated = False

    if isinstance(score_cache, SQLiteScoreCache):
        sqlite_cache = score_cache
    elif score_cache is not None:
        cp = Path(score_cache)
        if _is_sqlite_cache_path(cp):
            sqlite_cache = SQLiteScoreCache(cp)
        else:
            tsv_cache_path = cp
            if tsv_cache_path.exists():
                for row in load_scores_tsv(tsv_cache_path):
                    cache_map[(row.predictor, row.peptide, row.allele, row.n_flank, row.c_flank)] = row

    def _run_one_scorer(scorer: PeptideScorer) -> dict[tuple[str, str, str], AlleleScore]:
        nonlocal cache_updated
        pred_name = scorer.name
        scorer_uses_flanks = bool(getattr(scorer, "use_flanks", False)) and bool(flanks)
        scorer_flanks: Mapping[str, tuple[str, str]] | None = flanks if scorer_uses_flanks else None
        cached_rows: list[AlleleScore] = []
        missing_peps: list[str] = []

        if norm_alleles:
            if sqlite_cache is not None:
                found = sqlite_cache.fetch(pred_name, unique_peps, norm_alleles, flanks=scorer_flanks)
                for pep in unique_peps:
                    pep_cached = [found[(pep, al)] for al in norm_alleles if (pep, al) in found]
                    if len(pep_cached) == len(norm_alleles):
                        cached_rows.extend(pep_cached)
                    else:
                        missing_peps.append(pep)
            else:
                with cache_lock:
                    for pep in unique_peps:
                        nf, cf = scorer_flanks.get(pep, ("", "")) if scorer_flanks is not None else ("", "")
                        pep_cached = [
                            cache_map[(pred_name, pep, al, nf, cf)]
                            for al in norm_alleles
                            if (pred_name, pep, al, nf, cf) in cache_map
                        ]
                        if len(pep_cached) == len(norm_alleles):
                            cached_rows.extend(pep_cached)
                        else:
                            missing_peps.append(pep)
        else:
            missing_peps = list(unique_peps)

        fresh_rows: list[AlleleScore] = []
        if missing_peps:
            step = chunk_size if chunk_size is not None else len(missing_peps)
            for start in range(0, len(missing_peps), step):
                pep_chunk = missing_peps[start : start + step]
                chunk_rows = scorer.score(pep_chunk, norm_alleles, flanks=scorer_flanks)
                if chunk_rows:
                    if scorer_flanks is not None:
                        stamped: list[AlleleScore] = []
                        for r in chunk_rows:
                            nf, cf = scorer_flanks.get(r.peptide, ("", ""))
                            if r.n_flank != nf or r.c_flank != cf:
                                r = AlleleScore(
                                    peptide=r.peptide,
                                    allele=r.allele,
                                    predictor=r.predictor,
                                    rank_el_pct=r.rank_el_pct,
                                    score_el=r.score_el,
                                    rank_ba_pct=r.rank_ba_pct,
                                    affinity_nm=r.affinity_nm,
                                    presentation_pct=r.presentation_pct,
                                    presentation_score=r.presentation_score,
                                    processing_score=r.processing_score,
                                    affinity_pct=r.affinity_pct,
                                    n_flank=nf,
                                    c_flank=cf,
                                )
                            stamped.append(r)
                        chunk_rows = stamped
                    fresh_rows.extend(chunk_rows)
                    if sqlite_cache is not None:
                        sqlite_cache.put_many(chunk_rows)
                    elif tsv_cache_path is not None:
                        with cache_lock:
                            for r in chunk_rows:
                                cache_map[(r.predictor, r.peptide, r.allele, r.n_flank, r.c_flank)] = r
                            cache_updated = True

        merged_rows: dict[tuple[str, str, str], AlleleScore] = {}
        for r in cached_rows:
            merged_rows[(r.predictor, r.peptide, r.allele)] = r
        for r in fresh_rows:
            merged_rows[(r.predictor, r.peptide, r.allele)] = r
        return merged_rows

    if concurrent_scorers and len(scorers) > 1:
        with ThreadPoolExecutor(max_workers=len(scorers)) as pool:
            futures = [pool.submit(_run_one_scorer, sc) for sc in scorers]
            per_scorer_merged = [fut.result() for fut in futures]
    else:
        per_scorer_merged = [_run_one_scorer(sc) for sc in scorers]

    by_predictor_pep: dict[str, dict[str, list[AlleleScore]]] = defaultdict(lambda: defaultdict(list))
    all_rows: list[AlleleScore] = []
    for merged_rows in per_scorer_merged:
        for r in merged_rows.values():
            by_predictor_pep[r.predictor][r.peptide].append(r)
            all_rows.append(r)

    if cache_updated and tsv_cache_path is not None:
        save_scores_tsv(tsv_cache_path, list(cache_map.values()))

    predictor_names = list(by_predictor_pep.keys())
    nm_key = next((p for p in predictor_names if "netmhcpan" in p.lower()), None)
    mf_key = next(
        (p for p in predictor_names if "mhcflurry" in p.lower() and not p.endswith("_no_flank")),
        next((p for p in predictor_names if "mhcflurry" in p.lower()), None),
    )

    kept: list[PeptideRecord] = []
    excluded: list[PeptideRecord] = []

    for pr in peptides:
        pep = pr.peptide
        scores: dict[str, Any] = dict(pr.scores)

        if pr.length < eff_min_length or pr.length > eff_max_length:
            len_flag = "too_short_for_prediction" if pr.length < eff_min_length else "too_long_for_prediction"
            if len_flag not in pr.flags:
                pr.flags.append(len_flag)
            scores["pass_selection"] = False
            pr.scores = scores
            if not crit.filter_passing:
                kept.append(pr)
            else:
                excluded.append(pr)
            continue

        nm_rows = by_predictor_pep[nm_key].get(pep, []) if nm_key else []
        nm_best = _best_netmhcpan_row(nm_rows) if nm_key else None
        nm_ba_best = _best_netmhcpan_ba_row(nm_rows) if nm_key else None
        mf_best = _best_mhcflurry_row(by_predictor_pep[mf_key].get(pep, [])) if mf_key else None

        pass_nm: bool | None = None
        pass_nm_ba: bool | None = None
        pass_mf: bool | None = None

        if nm_key is not None:
            scores[f"{netmhcpan_prefix}_best_allele"] = nm_best.allele if nm_best else ""
            scores[f"{netmhcpan_prefix}_el_pr"] = nm_best.rank_el_pct if nm_best else None
            if nm_best is not None and nm_best.score_el is not None:
                scores[f"{netmhcpan_prefix}_el"] = nm_best.score_el
            if nm_ba_best is not None or crit.max_netmhcpan_rank_ba_pct is not None:
                scores[f"{netmhcpan_prefix}_best_ba_allele"] = nm_ba_best.allele if nm_ba_best else ""
                scores[f"{netmhcpan_prefix}_ba_pr"] = nm_ba_best.rank_ba_pct if nm_ba_best else None
                scores[f"{netmhcpan_prefix}_ba"] = (
                    nm_ba_best.affinity_nm
                    if (nm_ba_best is not None and nm_ba_best.affinity_nm is not None)
                    else (nm_best.affinity_nm if nm_best else None)
                )
            else:
                scores[f"{netmhcpan_prefix}_ba"] = nm_best.affinity_nm if nm_best else None
            pass_nm = (
                nm_best is not None
                and nm_best.rank_el_pct is not None
                and nm_best.rank_el_pct <= crit.max_netmhcpan_rank_el_pct
            )
            scores[f"pass_{netmhcpan_prefix}"] = pass_nm
            if crit.max_netmhcpan_rank_ba_pct is not None:
                pass_nm_ba = (
                    nm_ba_best is not None
                    and nm_ba_best.rank_ba_pct is not None
                    and nm_ba_best.rank_ba_pct <= crit.max_netmhcpan_rank_ba_pct
                )
                scores[f"pass_{netmhcpan_prefix}_ba"] = pass_nm_ba

        if mf_key is not None:
            mf_sfx = "_no_flank" if mf_key.endswith("_no_flank") else ""
            mf_col_prefix = f"{mhcflurry_prefix}{mf_sfx}" if not mhcflurry_prefix.endswith("_no_flank") else mhcflurry_prefix
            scores[format_predictor_column(mf_col_prefix, "best_allele")] = mf_best.allele if mf_best else ""
            scores[format_predictor_column(mf_col_prefix, "pres_pr")] = mf_best.presentation_pct if mf_best else None
            scores[format_predictor_column(mf_col_prefix, "pres")] = mf_best.presentation_score if mf_best else None
            if mf_best is not None and mf_best.processing_score is not None:
                scores[format_predictor_column(mf_col_prefix, "proc")] = mf_best.processing_score
            scores[format_predictor_column(mf_col_prefix, "ba")] = mf_best.affinity_nm if mf_best else None
            if mf_best is not None and mf_best.affinity_pct is not None:
                scores[format_predictor_column(mf_col_prefix, "ba_pr")] = mf_best.affinity_pct
            pass_mf = (
                mf_best is not None
                and mf_best.presentation_pct is not None
                and mf_best.presentation_pct <= crit.max_mhcflurry_presentation_pct
            )
            scores[f"pass_{mhcflurry_prefix}{mf_sfx}"] = pass_mf
            scores[f"pass_{mhcflurry_prefix}_pres05{mf_sfx}"] = (
                mf_best is not None
                and mf_best.presentation_score is not None
                and mf_best.presentation_score > 0.5
            )

        if nm_key is not None and mf_key is not None:
            mf_sfx = "_no_flank" if mf_key.endswith("_no_flank") else ""
            mf_at_nm: float | None = None
            if nm_best is not None:
                for row in by_predictor_pep[mf_key].get(pep, []):
                    if row.allele == nm_best.allele:
                        mf_at_nm = row.presentation_pct
                        break
            scores[f"{mhcflurry_prefix}_pres_pr{mf_sfx}_at_{netmhcpan_prefix}_allele"] = mf_at_nm

        for p_name in predictor_names:
            if p_name in (nm_key, mf_key):
                continue
            best = _best_generic_row(by_predictor_pep[p_name].get(pep, []))
            scores[format_predictor_column(p_name, "best_allele")] = best.allele if best else ""
            if best and best.rank_el_pct is not None:
                scores[format_predictor_column(p_name, "el_pr")] = best.rank_el_pct
            if best and best.score_el is not None:
                scores[format_predictor_column(p_name, "el")] = best.score_el
            if best and best.presentation_pct is not None:
                scores[format_predictor_column(p_name, "pres_pr")] = best.presentation_pct
            if best and best.presentation_score is not None:
                scores[format_predictor_column(p_name, "pres")] = best.presentation_score
            if best and best.processing_score is not None:
                scores[format_predictor_column(p_name, "proc")] = best.processing_score
            if best and best.affinity_nm is not None:
                scores[format_predictor_column(p_name, "ba")] = best.affinity_nm
            if best and best.affinity_pct is not None:
                scores[format_predictor_column(p_name, "ba_pr")] = best.affinity_pct
            elif best and best.rank_ba_pct is not None:
                scores[format_predictor_column(p_name, "ba_pr")] = best.rank_ba_pct

        if crit.mode == "none":
            passed = True
        else:
            checks = [flag for flag in (pass_nm, pass_nm_ba, pass_mf) if flag is not None]
            if not checks:
                passed = True
            elif crit.mode == "union":
                passed = any(checks)
            else:
                passed = all(checks)

            if passed and crit.min_mhcflurry_presentation_score is not None and mf_key is not None:
                passed = (
                    mf_best is not None
                    and mf_best.presentation_score is not None
                    and mf_best.presentation_score >= crit.min_mhcflurry_presentation_score
                )
            if passed and crit.max_affinity_nm is not None:
                affs = [
                    r.affinity_nm
                    for p_name in predictor_names
                    for r in by_predictor_pep[p_name].get(pep, [])
                    if r.affinity_nm is not None
                ]
                passed = bool(affs) and min(affs) <= crit.max_affinity_nm

        scores["pass_selection"] = passed
        pr.scores = scores
        if passed or not crit.filter_passing:
            kept.append(pr)
        else:
            excluded.append(pr)

    return kept, excluded, all_rows


def summarize_proteins_from_peptides(
    proteins: Sequence[CanonicalProtein],
    peptides: Sequence[PeptideRecord],
    *,
    filter_empty: bool = False,
    netmhcpan_prefix: str = "netmhcpan",
    mhcflurry_prefix: str = "mhcflurry",
) -> tuple[list[CanonicalProtein], list[CanonicalProtein]]:
    """Attach peptide counts and best predictor scores onto each ``CanonicalProtein``.

    When ``filter_empty=True``, clean proteins carrying 0 target peptides are
    separated into the second returned list (so they can be written to
    ``audit/<sample>_excluded_no_passing_peptides.tsv`` rather than silently dropped).
    """
    peps_by_prot: dict[str, list[PeptideRecord]] = defaultdict(list)
    for pr in peptides:
        for cid in pr.canonical_protein_ids:
            peps_by_prot[cid].append(pr)

    kept: list[CanonicalProtein] = []
    excluded_empty: list[CanonicalProtein] = []

    nm_col = f"{netmhcpan_prefix}_el_pr"
    nm_ba_col = f"{netmhcpan_prefix}_ba_pr"
    mf_col = f"{mhcflurry_prefix}_pres_pr"
    mf_noflank_col = f"{mhcflurry_prefix}_pres_pr_no_flank"

    for prot in proteins:
        plist = sorted(peps_by_prot.get(prot.seq_id, []), key=lambda x: (x.peptide, x.length))
        p_8_11 = [p for p in plist if p.length <= 11]
        p_12_15 = [p for p in plist if p.length >= 12]
        nm_vals = [float(p.scores[nm_col]) for p in plist if p.scores.get(nm_col) is not None]
        nm_ba_vals = [float(p.scores[nm_ba_col]) for p in plist if p.scores.get(nm_ba_col) is not None]
        mf_vals = [float(p.scores[mf_col]) for p in plist if p.scores.get(mf_col) is not None]
        mf_nf_vals = [float(p.scores[mf_noflank_col]) for p in plist if p.scores.get(mf_noflank_col) is not None]

        summary: dict[str, Any] = {
            "n_passing_peptides": len(plist),
            "n_passing_peptides_8_11": len(p_8_11),
            "n_passing_peptides_12_15": len(p_12_15),
            "passing_peptides": [p.peptide for p in plist],
        }
        if nm_vals:
            summary[f"{netmhcpan_prefix}_best_el_pr"] = min(nm_vals)
        if nm_ba_vals:
            summary[f"{netmhcpan_prefix}_best_ba_pr"] = min(nm_ba_vals)
        if mf_vals:
            summary[f"{mhcflurry_prefix}_best_pres_pr"] = min(mf_vals)
        if mf_nf_vals:
            summary[f"{mhcflurry_prefix}_best_pres_pr_no_flank"] = min(mf_nf_vals)
        prot.peptide_summary = summary

        if filter_empty and prot.is_clean and not plist:
            excluded_empty.append(prot)
        else:
            kept.append(prot)

    return kept, excluded_empty
