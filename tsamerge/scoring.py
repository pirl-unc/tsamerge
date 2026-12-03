"""Built-in MHC Class I presentation rescoring hooks (NetMHCpan, MHCflurry, precomputed/custom).

Provides uniform, allele-consistent scoring across candidate peptides (8-15mers)
and configurable selection rules (default: 2.0% union across NetMHCpan EL %Rank
and MHCflurry presentation percentile), plus optional disk caching and
protein-level summary rollups.
"""

from __future__ import annotations

import csv
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
from collections import defaultdict
from collections.abc import Mapping, Sequence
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
)


def normalize_hla_allele(allele: str) -> str:
    """Normalize human Class I HLA allele nomenclature to ``HLA-A*01:01`` form."""
    a = allele.strip()
    if not a:
        return a
    m = re.fullmatch(r"(?:HLA-)?([ABC])\*?(\d{2}:\d{2,3})", a, flags=re.IGNORECASE)
    if m:
        return f"HLA-{m.group(1).upper()}*{m.group(2)}"
    return a


def to_netmhcpan_allele(allele: str) -> str:
    """Format an HLA allele for NetMHCpan CLI ``-a`` (``HLA-A*01:01`` -> ``HLA-A01:01``)."""
    return normalize_hla_allele(allele).replace("*", "")


@dataclass(frozen=True)
class AlleleScore:
    """One predictor's score for a single ``(peptide, allele)`` pair."""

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


@dataclass(frozen=True)
class SelectionCriteria:
    """Configurable MHC presentation passing thresholds across predictors.

    Defaults match the Biognosys 2.0% union rule:
    ``netmhcpan_rank_el_pct <= 2.0 OR mhcflurry_presentation_pct <= 2.0``.
    """

    mode: str = "union"  # "union" | "intersection" | "none"
    max_netmhcpan_rank_el_pct: float = 2.0
    max_mhcflurry_presentation_pct: float = 2.0
    min_mhcflurry_presentation_score: float | None = None
    max_affinity_nm: float | None = None
    filter_passing: bool = True

    def __post_init__(self) -> None:
        if self.mode not in ("union", "intersection", "none"):
            raise ValueError(f"Unsupported selection mode {self.mode!r}; expected 'union', 'intersection', or 'none'")


@runtime_checkable
class PeptideScorer(Protocol):
    """Protocol implemented by built-in and custom MHC presentation scorers."""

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


def _parse_optional_float(value: str | None) -> float | None:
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
        for s in sorted(scores, key=lambda x: (x.predictor, x.peptide, x.allele)):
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
            })


def parse_netmhcpan_stdout(
    stdout: str,
    *,
    allele_map: Mapping[str, str] | None = None,
    predictor_name: str = "netmhcpan",
) -> list[AlleleScore]:
    """Parse NetMHCpan 4.x stdout (with or without ``-BA``) into ``AlleleScore`` rows."""
    rows: list[AlleleScore] = []
    for line in stdout.splitlines():
        s = line.strip()
        if not s or not s[0].isdigit():
            continue
        toks = s.split()
        if len(toks) < 13:
            continue
        raw_allele = toks[1]
        allele = allele_map.get(raw_allele, normalize_hla_allele(raw_allele)) if allele_map else normalize_hla_allele(raw_allele)
        peptide = toks[2].strip().upper()
        score_el = _parse_optional_float(toks[11])
        rank_el = _parse_optional_float(toks[12])
        rank_ba: float | None = None
        aff_nm: float | None = None
        if len(toks) >= 16:
            rank_ba = _parse_optional_float(toks[14])
            aff_nm = _parse_optional_float(toks[15])
        rows.append(
            AlleleScore(
                peptide=peptide,
                allele=allele,
                predictor=predictor_name,
                rank_el_pct=rank_el,
                score_el=score_el,
                rank_ba_pct=rank_ba,
                affinity_nm=aff_nm,
            )
        )
    return rows


class NetMHCpanScorer:
    """Built-in hook for local NetMHCpan (4.1 / 4.2) Class I EL+BA rescoring."""

    def __init__(
        self,
        binary: str | Path | None = None,
        *,
        batch_size: int = 4000,
        min_length: int = 8,
        max_length: int = 15,
        include_ba: bool = True,
        name: str = "netmhcpan",
    ) -> None:
        self.binary = str(binary) if binary is not None else None
        self.batch_size = batch_size
        self.min_length = min_length
        self.max_length = max_length
        self.include_ba = include_ba
        self.name = name
        self.version: str | None = None

    def resolve_binary(self) -> str:
        """Resolve the NetMHCpan executable from explicit path, ``NETMHCPAN_BIN``, or ``PATH``."""
        candidates = [
            self.binary,
            os.environ.get("NETMHCPAN_BIN"),
            shutil.which("netMHCpan-4.2"),
            shutil.which("netMHCpan"),
        ]
        for cand in candidates:
            if not cand:
                continue
            p = Path(cand)
            if p.is_file() and os.access(p, os.X_OK):
                return str(p)
            resolved = shutil.which(cand)
            if resolved:
                return resolved
        raise FileNotFoundError(
            "NetMHCpan executable not found. Pass --netmhcpan-bin /path/to/netMHCpan-4.2 "
            "or set NETMHCPAN_BIN."
        )

    def score(
        self,
        peptides: Sequence[str],
        alleles: Sequence[str],
        *,
        flanks: Mapping[str, tuple[str, str]] | None = None,
    ) -> list[AlleleScore]:
        del flanks  # NetMHCpan peptide-list mode does not take flanks
        if not peptides or not alleles:
            return []
        exe = self.resolve_binary()
        norm_alleles = [normalize_hla_allele(a) for a in alleles]
        nm_alleles = [to_netmhcpan_allele(a) for a in norm_alleles]
        allele_str = ",".join(nm_alleles)
        allele_map = dict(zip(nm_alleles, norm_alleles))

        by_len: dict[int, list[str]] = defaultdict(list)
        for p in sorted(set(peptides)):
            if self.min_length <= len(p) <= self.max_length:
                by_len[len(p)].append(p)

        results: list[AlleleScore] = []
        for _length, group in sorted(by_len.items()):
            for i in range(0, len(group), self.batch_size):
                batch = group[i:i + self.batch_size]
                with tempfile.TemporaryDirectory() as td:
                    pep_file = Path(td) / "peptides.txt"
                    pep_file.write_text("\n".join(batch) + "\n")
                    cmd = [exe, "-p", str(pep_file), "-a", allele_str]
                    if self.include_ba:
                        cmd.append("-BA")
                    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
                    if self.version is None:
                        m_ver = re.search(r"NetMHCpan\s+version\s+([0-9.]+[a-z]?)", proc.stdout, flags=re.IGNORECASE)
                        if m_ver:
                            self.version = m_ver.group(1)
                    results.extend(
                        parse_netmhcpan_stdout(
                            proc.stdout,
                            allele_map=allele_map,
                            predictor_name=self.name,
                        )
                    )
        return results


_MHCFLURRY_SUBPROCESS_SCRIPT = r"""
import json, sys
from mhcflurry import Class1PresentationPredictor, __version__ as mhcflurry_version

req = json.loads(sys.stdin.read())
peptides = req["peptides"]
alleles = req["alleles"]
n_flanks = req.get("n_flanks")
c_flanks = req.get("c_flanks")
include_aff_pct = bool(req.get("include_affinity_percentile", False))

pred = Class1PresentationPredictor.load()
kwargs = {
    "peptides": peptides,
    "alleles": {a: [a] for a in alleles},
    "include_affinity_percentile": include_aff_pct,
    "verbose": 0,
}
if n_flanks is not None and c_flanks is not None:
    kwargs["n_flanks"] = n_flanks
    kwargs["c_flanks"] = c_flanks

df = pred.predict(**kwargs)
rows = []
has_aff_pct = "affinity_percentile" in df.columns
has_proc = "processing_score" in df.columns
for row in df.itertuples(index=False):
    rows.append({
        "peptide": str(row.peptide),
        "allele": str(row.best_allele),
        "affinity_nm": float(row.affinity),
        "presentation_score": float(row.presentation_score),
        "presentation_pct": float(row.presentation_percentile),
        "processing_score": float(row.processing_score) if has_proc else None,
        "affinity_pct": float(row.affinity_percentile) if has_aff_pct else None,
    })
sys.stdout.write(json.dumps({"version": mhcflurry_version, "rows": rows}))
"""


class MHCflurryScorer:
    """Built-in hook for MHCflurry Class 1 presentation rescoring (in-process or external venv).

    Runs per-allele (``alleles={a: [a] for a in alleles}``) so every
    ``(peptide, allele)`` pair receives an exact score with zero NaNs.
    """

    def __init__(
        self,
        *,
        use_flanks: bool = False,
        include_affinity_percentile: bool = False,
        python_executable: str | Path | None = None,
        predictor: Any | None = None,
        min_length: int = 8,
        max_length: int = 15,
        name: str = "mhcflurry",
    ) -> None:
        self.use_flanks = use_flanks
        self.include_affinity_percentile = include_affinity_percentile
        self.python_executable = str(python_executable) if python_executable is not None else None
        self._predictor = predictor
        self.min_length = min_length
        self.max_length = max_length
        self.name = name
        self.version: str | None = None

    def _score_via_subprocess(
        self,
        peptides: list[str],
        alleles: list[str],
        n_flanks: list[str] | None,
        c_flanks: list[str] | None,
    ) -> list[AlleleScore]:
        assert self.python_executable is not None
        payload = {
            "peptides": peptides,
            "alleles": alleles,
            "n_flanks": n_flanks,
            "c_flanks": c_flanks,
            "include_affinity_percentile": self.include_affinity_percentile,
        }
        proc = subprocess.run(
            [self.python_executable, "-c", _MHCFLURRY_SUBPROCESS_SCRIPT],
            input=json.dumps(payload),
            capture_output=True,
            text=True,
            check=True,
        )
        data = json.loads(proc.stdout)
        self.version = data.get("version")
        return [
            AlleleScore(
                peptide=r["peptide"].upper(),
                allele=normalize_hla_allele(r["allele"]),
                predictor=self.name,
                affinity_nm=r.get("affinity_nm"),
                presentation_pct=r.get("presentation_pct"),
                presentation_score=r.get("presentation_score"),
                processing_score=r.get("processing_score"),
                affinity_pct=r.get("affinity_pct"),
            )
            for r in data["rows"]
        ]

    def _score_in_process(
        self,
        peptides: list[str],
        alleles: list[str],
        n_flanks: list[str] | None,
        c_flanks: list[str] | None,
    ) -> list[AlleleScore]:
        pred = self._predictor
        if pred is None:
            try:
                import mhcflurry
                from mhcflurry import Class1PresentationPredictor
            except ImportError as exc:
                raise ImportError(
                    "mhcflurry is required for in-process MHCflurry scoring. "
                    "Install with `pip install 'tsamerge[mhcflurry]'` or pass "
                    "--mhcflurry-python /path/to/venv/bin/python."
                ) from exc
            self.version = getattr(mhcflurry, "__version__", None)
            pred = Class1PresentationPredictor.load()
            self._predictor = pred

        kwargs: dict[str, Any] = {
            "peptides": peptides,
            "alleles": {a: [a] for a in alleles},
            "include_affinity_percentile": self.include_affinity_percentile,
            "verbose": 0,
        }
        if n_flanks is not None and c_flanks is not None:
            kwargs["n_flanks"] = n_flanks
            kwargs["c_flanks"] = c_flanks
        df = pred.predict(**kwargs)

        rows: list[AlleleScore] = []
        # Support both pandas DataFrame and list-of-dict / mock outputs
        if hasattr(df, "to_dict"):
            records = df.to_dict(orient="records")
        else:
            records = list(df)
        for rec in records:
            rows.append(
                AlleleScore(
                    peptide=str(rec["peptide"]).strip().upper(),
                    allele=normalize_hla_allele(str(rec.get("best_allele") or rec.get("allele") or "")),
                    predictor=self.name,
                    affinity_nm=_parse_optional_float(rec.get("affinity")),
                    presentation_pct=_parse_optional_float(rec.get("presentation_percentile")),
                    presentation_score=_parse_optional_float(rec.get("presentation_score")),
                    processing_score=_parse_optional_float(rec.get("processing_score")),
                    affinity_pct=_parse_optional_float(rec.get("affinity_percentile")),
                )
            )
        return rows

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

        n_flanks: list[str] | None = None
        c_flanks: list[str] | None = None
        if self.use_flanks and flanks is not None:
            n_flanks = [flanks.get(p, ("", ""))[0] for p in valid_peps]
            c_flanks = [flanks.get(p, ("", ""))[1] for p in valid_peps]

        if self.python_executable is not None:
            return self._score_via_subprocess(valid_peps, norm_alleles, n_flanks, c_flanks)
        return self._score_in_process(valid_peps, norm_alleles, n_flanks, c_flanks)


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
    score_cache: str | Path | None = None,
    netmhcpan_prefix: str = "netmhcpan",
    mhcflurry_prefix: str = "mhcflurry",
) -> tuple[list[PeptideRecord], list[PeptideRecord], list[AlleleScore]]:
    """Score peptides across ``alleles`` with one or more scorers and apply selection criteria.

    Attaches allele-consistent summary fields directly onto each ``PeptideRecord.scores``:
    - NetMHCpan: ``{netmhcpan_prefix}_best_allele``, ``{netmhcpan_prefix}_rank_el_pct``,
      ``{netmhcpan_prefix}_affinity_nM``, ``pass_{netmhcpan_prefix}``
    - MHCflurry: ``{mhcflurry_prefix}_best_allele``, ``{mhcflurry_prefix}_presentation_pct``,
      ``{mhcflurry_prefix}_presentation_score``, ``{mhcflurry_prefix}_affinity_nM``,
      ``pass_{mhcflurry_prefix}``, ``pass_{mhcflurry_prefix}_score05``
    - When both ran: ``{mhcflurry_prefix}_presentation_pct_at_{netmhcpan_prefix}_allele``
    - Always: ``pass_selection``

    Returns ``(kept_peptides, excluded_peptides, all_allele_scores)``.
    """
    if not peptides or not scorers:
        return list(peptides), [], []

    crit = criteria or SelectionCriteria()
    norm_alleles = [normalize_hla_allele(a) for a in alleles]
    unique_peps = sorted({p.peptide for p in peptides})
    flanks = {p.peptide: (p.n_flank, p.c_flank) for p in peptides if p.n_flank or p.c_flank}

    # Load optional score cache keyed by (predictor, peptide, allele)
    cache_map: dict[tuple[str, str, str], AlleleScore] = {}
    cache_path = Path(score_cache) if score_cache is not None else None
    if cache_path is not None and cache_path.exists():
        for row in load_scores_tsv(cache_path):
            cache_map[(row.predictor, row.peptide, row.allele)] = row

    cache_updated = False
    by_predictor_pep: dict[str, dict[str, list[AlleleScore]]] = defaultdict(lambda: defaultdict(list))
    all_rows: list[AlleleScore] = []

    for scorer in scorers:
        pred_name = scorer.name
        cached_rows: list[AlleleScore] = []
        missing_peps: list[str] = []

        if norm_alleles:
            for pep in unique_peps:
                pep_cached = [
                    cache_map[(pred_name, pep, al)]
                    for al in norm_alleles
                    if (pred_name, pep, al) in cache_map
                ]
                if len(pep_cached) == len(norm_alleles):
                    cached_rows.extend(pep_cached)
                else:
                    missing_peps.append(pep)
        else:
            missing_peps = list(unique_peps)

        fresh_rows = scorer.score(missing_peps, norm_alleles, flanks=flanks) if missing_peps else []
        if fresh_rows and cache_path is not None:
            for r in fresh_rows:
                cache_map[(r.predictor, r.peptide, r.allele)] = r
            cache_updated = True

        # Deduplicate (predictor, peptide, allele) preferring fresh over cached
        merged_rows: dict[tuple[str, str, str], AlleleScore] = {}
        for r in cached_rows:
            merged_rows[(r.predictor, r.peptide, r.allele)] = r
        for r in fresh_rows:
            merged_rows[(r.predictor, r.peptide, r.allele)] = r

        for r in merged_rows.values():
            by_predictor_pep[r.predictor][r.peptide].append(r)
            all_rows.append(r)

    if cache_updated and cache_path is not None:
        save_scores_tsv(cache_path, list(cache_map.values()))

    predictor_names = list(by_predictor_pep.keys())
    nm_key = next((p for p in predictor_names if "netmhcpan" in p.lower()), None)
    mf_key = next((p for p in predictor_names if "mhcflurry" in p.lower()), None)

    kept: list[PeptideRecord] = []
    excluded: list[PeptideRecord] = []

    for pr in peptides:
        pep = pr.peptide
        scores: dict[str, Any] = dict(pr.scores)

        nm_best = _best_netmhcpan_row(by_predictor_pep[nm_key].get(pep, [])) if nm_key else None
        mf_best = _best_mhcflurry_row(by_predictor_pep[mf_key].get(pep, [])) if mf_key else None

        pass_nm: bool | None = None
        pass_mf: bool | None = None

        if nm_key is not None:
            scores[f"{netmhcpan_prefix}_best_allele"] = nm_best.allele if nm_best else ""
            scores[f"{netmhcpan_prefix}_rank_el_pct"] = nm_best.rank_el_pct if nm_best else None
            scores[f"{netmhcpan_prefix}_affinity_nM"] = nm_best.affinity_nm if nm_best else None
            pass_nm = (
                nm_best is not None
                and nm_best.rank_el_pct is not None
                and nm_best.rank_el_pct <= crit.max_netmhcpan_rank_el_pct
            )
            scores[f"pass_{netmhcpan_prefix}"] = pass_nm

        if mf_key is not None:
            scores[f"{mhcflurry_prefix}_best_allele"] = mf_best.allele if mf_best else ""
            scores[f"{mhcflurry_prefix}_presentation_pct"] = mf_best.presentation_pct if mf_best else None
            scores[f"{mhcflurry_prefix}_presentation_score"] = mf_best.presentation_score if mf_best else None
            scores[f"{mhcflurry_prefix}_affinity_nM"] = mf_best.affinity_nm if mf_best else None
            pass_mf = (
                mf_best is not None
                and mf_best.presentation_pct is not None
                and mf_best.presentation_pct <= crit.max_mhcflurry_presentation_pct
            )
            scores[f"pass_{mhcflurry_prefix}"] = pass_mf
            scores[f"pass_{mhcflurry_prefix}_score05"] = (
                mf_best is not None
                and mf_best.presentation_score is not None
                and mf_best.presentation_score > 0.5
            )

        if nm_key is not None and mf_key is not None:
            mf_at_nm: float | None = None
            if nm_best is not None:
                for row in by_predictor_pep[mf_key].get(pep, []):
                    if row.allele == nm_best.allele:
                        mf_at_nm = row.presentation_pct
                        break
            scores[f"{mhcflurry_prefix}_presentation_pct_at_{netmhcpan_prefix}_allele"] = mf_at_nm

        # Attach any extra custom predictors cleanly
        for p_name in predictor_names:
            if p_name in (nm_key, mf_key):
                continue
            best = _best_generic_row(by_predictor_pep[p_name].get(pep, []))
            scores[f"{p_name}_best_allele"] = best.allele if best else ""
            if best and best.rank_el_pct is not None:
                scores[f"{p_name}_rank_el_pct"] = best.rank_el_pct
            if best and best.presentation_pct is not None:
                scores[f"{p_name}_presentation_pct"] = best.presentation_pct
            if best and best.affinity_nm is not None:
                scores[f"{p_name}_affinity_nM"] = best.affinity_nm

        # Evaluate selection criteria
        if crit.mode == "none":
            passed = True
        else:
            checks = [flag for flag in (pass_nm, pass_mf) if flag is not None]
            if not checks:
                passed = True
            elif crit.mode == "union":
                passed = any(checks)
            else:  # intersection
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
                    for r in (nm_best, mf_best)
                    if r is not None and r.affinity_nm is not None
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

    nm_col = f"{netmhcpan_prefix}_rank_el_pct"
    mf_col = f"{mhcflurry_prefix}_presentation_pct"

    for prot in proteins:
        plist = sorted(peps_by_prot.get(prot.seq_id, []), key=lambda x: (x.peptide, x.length))
        p_8_11 = [p for p in plist if p.length <= 11]
        p_12_15 = [p for p in plist if p.length >= 12]
        nm_vals = [float(p.scores[nm_col]) for p in plist if p.scores.get(nm_col) is not None]
        mf_vals = [float(p.scores[mf_col]) for p in plist if p.scores.get(mf_col) is not None]

        summary: dict[str, Any] = {
            "n_passing_peptides": len(plist),
            "n_passing_peptides_8_11": len(p_8_11),
            "n_passing_peptides_12_15": len(p_12_15),
            "passing_peptides": [p.peptide for p in plist],
        }
        if nm_vals:
            summary[f"{netmhcpan_prefix}_best_rank_el_pct"] = min(nm_vals)
        if mf_vals:
            summary[f"{mhcflurry_prefix}_best_presentation_pct"] = min(mf_vals)
        prot.peptide_summary = summary

        if filter_empty and prot.is_clean and not plist:
            excluded_empty.append(prot)
        else:
            kept.append(prot)

    return kept, excluded_empty
