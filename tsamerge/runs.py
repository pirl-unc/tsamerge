"""Formalized ``SourceRun`` provenance registry, multi-timepoint logic, isolation, and comparison.

Instead of encoding multi-dimensional metadata (timepoints, sequencing modality,
genomics pipeline, ORF method, epitope selection method, cancer type, …) into
brittle positional strings inside FASTA headers, ``tsamerge`` uses a clean
relational model:

- **Dimension table** (``<sample>_runs.tsv`` / ``<sample>_runs.json``): one
  :class:`SourceRun` per materialized pipeline input, keyed by a short
  ``run_id`` (e.g. ``lens_def_t0``, ``mag_hyb_iso_t0t1``, or legacy ``Exacto``).
- **Fact / bridge table** (``audit/<sample>_peptide_run_links.tsv`` and the
  ``pipelines`` / ``run_ids`` column on proteins & peptides): links each
  canonical protein and peptide to the exact set of ``run_id``s that produced it.

This keeps FASTA headers clean, supports arbitrary metadata (including
longitudinal single vs joint timepoints like ``T0``, ``T1``, ``T0+T1``), and
reduces faceted isolation and cross-pipeline comparison to exact set algebra
over ``run_id``s with zero Cartesian cross-pairing ambiguity.
"""

from __future__ import annotations

import csv
import json
import re
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from fnmatch import fnmatchcase
from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from .models import MergeResult, PeptideRecord

EVIDENCE_TIER_PATIENT_RNA = "patient_rna"
EVIDENCE_TIER_REFERENCE_RNA = "reference_rna"
EVIDENCE_TIER_DNA_ONLY = "dna_only"

DEFAULT_MULTI_ISOFORM_ORF_METHODS: frozenset[str] = frozenset({"pVACseq", "varcode"})

_SEQ_ORDER: dict[str, int] = {"ILMN": 0, "PacBio": 1, "ONT": 2}
_SEQ_ALIASES: dict[str, str] = {
    "ilmn": "ILMN",
    "illumina": "ILMN",
    "sr": "ILMN",
    "short_read": "ILMN",
    "short-read": "ILMN",
    "pacbio": "PacBio",
    "pb": "PacBio",
    "hifi": "PacBio",
    "pacbio_hifi": "PacBio",
    "pacbio-hifi": "PacBio",
    "ont": "ONT",
    "nanopore": "ONT",
    "oxford_nanopore": "ONT",
    "oxford-nanopore": "ONT",
}

_DATA_SOURCE_ALIASES: dict[str, str] = {
    "smaht": "SMaHT_DAC",
    "smaht_dac": "SMaHT_DAC",
    "smaht-dac": "SMaHT_DAC",
    "smaht_dac_truthset": "SMaHT_DAC_truthset",
    "smaht-dac-truthset": "SMaHT_DAC_truthset",
    "smaht_truthset": "SMaHT_DAC_truthset",
    "smaht_uw_kinnex": "SMaHT_UW_Kinnex",
    "seqc2": "SEQC2",
    "ccle": "CCLE",
    "giab": "GIAB",
    "tcga": "TCGA",
    "tempus": "Tempus",
    "foundationone": "FoundationOne",
    "foundation_one": "FoundationOne",
}

_GENOMICS_ALIASES: dict[str, str] = {
    "immunonx": "immunoNX",
    "immuno_nx": "immunoNX",
    "immuno-nx": "immunoNX",
    "magnetar": "Magnetar",
    "nexus": "Nexus",
    "lens": "LENS",
    "smaht": "SMaHT-DAC",
    "smaht-dac": "SMaHT-DAC",
    "smaht_dac": "SMaHT-DAC",
    "smaht-dac-rna": "SMaHT-DAC-RNA",
    "smaht_dac_rna": "SMaHT-DAC-RNA",
    "sarek": "nf-core/sarek",
    "nf-core/sarek": "nf-core/sarek",
    "pacsomatic": "nf-core/pacsomatic",
    "nf-core/pacsomatic": "nf-core/pacsomatic",
    "lrsomatic": "lrsomatic",
    "oncoanalyser": "oncoanalyser",
    "nf-core/oncoanalyser": "oncoanalyser",
    "nextneopi": "nextNEOpi",
}

_ORF_ALIASES: dict[str, str] = {
    "varcode": "varcode",
    "varcode_alone": "varcode",
    "varcode-alone": "varcode",
    "dna_only": "varcode",
    "variant:varcode": "varcode",
    "varcode+oncoref": "varcode+oncoref",
    "varcode_oncoref": "varcode+oncoref",
    "varcode_plus_oncoref": "varcode+oncoref",
    "oncoref": "varcode+oncoref",
    "representative_rna": "varcode+oncoref",
    "bulk_rna": "varcode+oncoref",
    "variant:varcode+oncoref": "varcode+oncoref",
    "isovar": "isovar",
    "rna_assembled": "isovar",
    "variant:rna_assembled": "isovar",
    "variant:isovar": "isovar",
    "exacto": "Exacto",
    "lens": "LENS",
    "pvacseq": "pVACseq",
    "pvacfuse": "pVACfuse",
    "pvacsplice": "pVACsplice",
    "neofuse": "NeoFuse",
    "snaf": "SNAF",
    "scanneo2": "ScanNeo2",
    "ipepgen": "iPepGen",
    "hmftools-neo": "hmftools-NEO",
    "hmftools_neo": "hmftools-NEO",
}

_EPITOPE_ALIASES: dict[str, str] = {
    "topiary": "Topiary",
    "lens": "LENS",
    "vaxrank": "Vaxrank",
    "tsamerge": "tsamerge",
    "mhctools": "tsamerge",
    "pvactools": "pVACtools",
    "nextneopi": "nextNEOpi",
    "hmftools-neo": "hmftools-NEO",
    "hmftools_neo": "hmftools-NEO",
    "nf-core/epitopeprediction": "nf-core/epitopeprediction",
    "snaf": "SNAF",
    "scanneo2": "ScanNeo2",
    "ipepgen": "iPepGen",
}

# Inferred semantic metadata for legacy flat pipeline labels when no formal runs table exists
_LEGACY_DEFAULTS: dict[str, tuple[str, str, str]] = {
    # label -> (genomics, orf_method, epitope_method)
    "Exacto": ("", "Exacto", ""),
    "Isovar": ("", "isovar", ""),
    "LENS": ("", "LENS", "LENS"),
    "Topiary": ("", "", "Topiary"),
    "Vaxrank": ("", "isovar", "Vaxrank"),
    "pVACseq": ("", "pVACseq", "pVACtools"),
    "pVACsplice": ("", "pVACsplice", "pVACtools"),
    "nextNEOpi": ("nextNEOpi", "", "nextNEOpi"),
    "nf-core/oncoanalyser": ("oncoanalyser", "hmftools-NEO", "hmftools-NEO"),
    "nf-core/epitopeprediction": ("", "", "nf-core/epitopeprediction"),
    "SNAF": ("", "SNAF", "SNAF"),
    "ScanNeo2": ("", "ScanNeo2", "ScanNeo2"),
    "iPepGen": ("", "iPepGen", "iPepGen"),
}

RUN_TSV_FIELDS: tuple[str, ...] = (
    "run_id",
    "sample_id",
    "timepoints",
    "sequencing",
    "sequencing_modality",
    "data_source",
    "genomics",
    "orf_method",
    "epitope_method",
    "evidence_tier",
    "format",
    "source_file",
    "metadata_json",
)

_NAT_SORT_RE = re.compile(r"(\d+)")


def _natural_key(text: str) -> tuple[tuple[int, int | str], ...]:
    return tuple((0, int(tok)) if tok.isdigit() else (1, tok.lower()) for tok in _NAT_SORT_RE.split(text))


def _is_blank(val: object) -> bool:
    if val is None:
        return True
    s = str(val).strip()
    return not s or s == "-" or s.upper() == "NA"


def _clean_token(val: str) -> str:
    s = val.strip()
    s = re.sub(r"\s*\+\s*", "+", s)
    return re.sub(r"\s+", "_", s)


def normalize_timepoints(raw: str | Iterable[str] | None) -> tuple[str, ...]:
    """Normalize timepoint spec(s) such as ``'T0'``, ``'T0+T1'``, or ``['T1', 'T0']`` -> ``('T0', 'T1')``."""
    if raw is None:
        return ()
    tokens: list[str] = []
    if isinstance(raw, str):
        if _is_blank(raw):
            return ()
        parts = re.split(r"[+,;]+", raw)
        tokens.extend(p.strip() for p in parts if p.strip() and not _is_blank(p))
    else:
        for item in raw:
            if not _is_blank(item):
                for p in re.split(r"[+,;]+", str(item)):
                    if p.strip() and not _is_blank(p):
                        tokens.append(p.strip())
    dedup = list(dict.fromkeys(tokens))
    return tuple(sorted(dedup, key=_natural_key))


def normalize_sequencing(raw: str | Iterable[str] | None) -> tuple[str, ...]:
    """Normalize sequencing technologies into a canonical tuple (e.g. ``('ILMN', 'PacBio')``)."""
    if raw is None:
        return ()
    raw_items: list[str] = []
    if isinstance(raw, str):
        if _is_blank(raw):
            return ()
        raw_items.extend(re.split(r"[+,;]+", raw))
    else:
        for item in raw:
            if not _is_blank(item):
                raw_items.extend(re.split(r"[+,;]+", str(item)))
    seen: set[str] = set()
    out: list[str] = []
    for item in raw_items:
        t = _clean_token(item)
        if not t or _is_blank(t):
            continue
        canon = _SEQ_ALIASES.get(t.lower(), t)
        if canon not in seen:
            seen.add(canon)
            out.append(canon)
    out.sort(key=lambda x: (_SEQ_ORDER.get(x, 99), x))
    return tuple(out)


def classify_sequencing_modality(sequencing: str | Iterable[str] | None) -> str:
    """Classify sequencing tech tuple into ``short_read``, ``long_read``, ``hybrid``, ``other``, or ``unspecified``."""
    techs = set(normalize_sequencing(sequencing))
    if not techs:
        return "unspecified"
    has_short = "ILMN" in techs
    has_long = bool(techs & {"PacBio", "ONT"})
    if has_short and has_long:
        return "hybrid"
    if techs == {"ILMN"}:
        return "short_read"
    if has_long and techs <= {"PacBio", "ONT"}:
        return "long_read"
    return "other"


def normalize_data_source(raw: str | None) -> str:
    """Normalize an upstream data/truthset/vendor source label (supports ``A+B`` compound sources)."""
    if _is_blank(raw):
        return ""
    tok = _clean_token(str(raw))
    if "+" in tok:
        parts = [_DATA_SOURCE_ALIASES.get(p.lower(), p) for p in tok.split("+") if p and not _is_blank(p)]
        return "+".join(dict.fromkeys(parts))
    return _DATA_SOURCE_ALIASES.get(tok.lower(), tok)


def normalize_genomics(raw: str | None) -> str:
    if _is_blank(raw):
        return ""
    tok = _clean_token(str(raw))
    return _GENOMICS_ALIASES.get(tok.lower(), tok)


def normalize_orf_method(raw: str | None) -> str:
    if _is_blank(raw):
        return ""
    tok = _clean_token(str(raw))
    return _ORF_ALIASES.get(tok.lower(), tok)


def normalize_epitope_method(raw: str | None) -> str:
    if _is_blank(raw):
        return ""
    tok = _clean_token(str(raw))
    return _EPITOPE_ALIASES.get(tok.lower(), tok)


def infer_orf_method_from_topiary_meta(meta: Mapping[str, str]) -> str:
    """Infer canonical ``orf_method`` from Topiary ``#key=value`` headers or row metadata."""
    for key in ("orf_method", "orf", "input_mode", "reconstruction_mode", "mode"):
        val = meta.get(key, "")
        if not _is_blank(val):
            return normalize_orf_method(val)
    expr = (meta.get("expression_source") or "").strip().lower()
    st = (meta.get("source_type") or "").strip().lower()
    has_ct = not _is_blank(meta.get("cancer_type") or meta.get("representative_cancer_type"))
    if any(tok in expr for tok in ("oncoref", "representative", "bulk_rna", "ref_rna")):
        return "varcode+oncoref"
    if "oncoref" in st:
        return "varcode+oncoref"
    if "rna_assembled" in st or "isovar" in st:
        return "isovar"
    if "exacto" in st:
        return "Exacto"
    if st in {"variant:varcode", "variant:dna", "variant:dna_only", "varcode", "dna_only"}:
        return "varcode+oncoref" if has_ct else "varcode"
    return ""


@dataclass(frozen=True)
class SourceRun:
    """Formal provenance metadata for one materialized pipeline input ingested into ``tsamerge``."""

    run_id: str
    sample_id: str = ""
    timepoints: tuple[str, ...] = ()
    sequencing: tuple[str, ...] = ()
    data_source: str = ""
    genomics: str = ""
    orf_method: str = ""
    epitope_method: str = ""
    format: str = ""
    source_file: str = ""
    metadata: dict[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        rid = _clean_token(str(self.run_id or ""))
        if not rid:
            raise ValueError("SourceRun.run_id must be non-empty")
        if any(ch in rid for ch in (",", ";", "=")):
            raise ValueError(f"SourceRun.run_id {rid!r} must not contain ',', ';', or '='")
        object.__setattr__(self, "run_id", rid)
        object.__setattr__(self, "timepoints", normalize_timepoints(self.timepoints))
        object.__setattr__(self, "sequencing", normalize_sequencing(self.sequencing))
        object.__setattr__(self, "data_source", normalize_data_source(self.data_source))
        object.__setattr__(self, "genomics", normalize_genomics(self.genomics))
        object.__setattr__(self, "orf_method", normalize_orf_method(self.orf_method))
        object.__setattr__(self, "epitope_method", normalize_epitope_method(self.epitope_method))
        object.__setattr__(self, "metadata", {str(k): str(v) for k, v in (self.metadata or {}).items() if not _is_blank(v)})

    @property
    def timepoints_label(self) -> str:
        return "+".join(self.timepoints)

    @property
    def is_joint_timepoint(self) -> bool:
        return len(self.timepoints) > 1

    @property
    def sequencing_label(self) -> str:
        return "+".join(self.sequencing)

    @property
    def sequencing_modality(self) -> str:
        return classify_sequencing_modality(self.sequencing)

    @property
    def evidence_tier(self) -> str:
        orf = self.orf_method.lower()
        expr = (self.metadata.get("expression_source") or "").strip().lower()
        if orf == "varcode+oncoref" or "oncoref" in orf or "representative_rna" in orf:
            return EVIDENCE_TIER_REFERENCE_RNA
        if orf in {"varcode", "dna", "dna_only", "epytope", "varlociraptor"}:
            return EVIDENCE_TIER_DNA_ONLY
        if orf in {"isovar", "exacto", "lens", "pvacfuse", "pvacsplice", "neofuse", "snaf", "scanneo2", "ipepgen", "hmftools-neo"}:
            return EVIDENCE_TIER_PATIENT_RNA
        if expr in {"none", "dna_only"}:
            return EVIDENCE_TIER_DNA_ONLY
        if orf == "pvacseq":
            return EVIDENCE_TIER_PATIENT_RNA
        if self.epitope_method in {"Topiary", "nf-core/epitopeprediction"} and not orf:
            return EVIDENCE_TIER_DNA_ONLY
        return EVIDENCE_TIER_PATIENT_RNA

    @property
    def is_multi_isoform(self) -> bool:
        return self.orf_method in DEFAULT_MULTI_ISOFORM_ORF_METHODS or self.run_id == "pVACseq"

    @classmethod
    def infer_legacy(cls, run_id: str, *, sample_id: str = "") -> SourceRun:
        """Create a minimal ``SourceRun`` for a legacy flat pipeline label (e.g. ``'Exacto'``, ``'LENS'``)."""
        gen, orf, epi = _LEGACY_DEFAULTS.get(run_id, ("", "", ""))
        return cls(
            run_id=run_id,
            sample_id=sample_id,
            genomics=gen,
            orf_method=orf,
            epitope_method=epi,
        )

    def to_row(self) -> dict[str, str]:
        return {
            "run_id": self.run_id,
            "sample_id": self.sample_id,
            "timepoints": self.timepoints_label,
            "sequencing": self.sequencing_label,
            "sequencing_modality": self.sequencing_modality if self.sequencing else "",
            "data_source": self.data_source,
            "genomics": self.genomics,
            "orf_method": self.orf_method,
            "epitope_method": self.epitope_method,
            "evidence_tier": self.evidence_tier,
            "format": self.format,
            "source_file": self.source_file,
            "metadata_json": json.dumps(self.metadata, sort_keys=True) if self.metadata else "",
        }

    def to_dict(self) -> dict[str, Any]:
        return {
            "run_id": self.run_id,
            "sample_id": self.sample_id,
            "timepoints": list(self.timepoints),
            "sequencing": list(self.sequencing),
            "sequencing_modality": self.sequencing_modality,
            "data_source": self.data_source,
            "genomics": self.genomics,
            "orf_method": self.orf_method,
            "epitope_method": self.epitope_method,
            "evidence_tier": self.evidence_tier,
            "format": self.format,
            "source_file": self.source_file,
            "metadata": dict(self.metadata),
        }

    @classmethod
    def from_row(cls, row: Mapping[str, str]) -> SourceRun:
        meta: dict[str, str] = {}
        raw_meta = (row.get("metadata_json") or "").strip()
        if raw_meta:
            parsed = json.loads(raw_meta)
            if isinstance(parsed, dict):
                meta.update({str(k): str(v) for k, v in parsed.items() if not _is_blank(v)})
        for extra_k in ("cancer_type", "expression_source", "isoform_selection", "source_kind"):
            if not _is_blank(row.get(extra_k)):
                meta[extra_k] = str(row[extra_k]).strip()
        rid = (row.get("run_id") or row.get("pipeline") or "").strip()
        return cls(
            run_id=rid,
            sample_id=(row.get("sample_id") or row.get("sample") or "").strip(),
            timepoints=normalize_timepoints(row.get("timepoints") or row.get("timepoint")),
            sequencing=normalize_sequencing(row.get("sequencing") or row.get("sequencing_type")),
            data_source=(row.get("data_source") or row.get("source") or row.get("variant_source") or "").strip(),
            genomics=(row.get("genomics") or row.get("genomics_pipeline") or row.get("upstream") or "").strip(),
            orf_method=(row.get("orf_method") or row.get("orf") or row.get("mode") or row.get("input_mode") or "").strip(),
            epitope_method=(row.get("epitope_method") or row.get("epitope") or "").strip(),
            format=(row.get("format") or "").strip(),
            source_file=(row.get("source_file") or row.get("file") or "").strip(),
            metadata=meta,
        )

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> SourceRun:
        meta_raw = data.get("metadata")
        meta = {str(k): str(v) for k, v in meta_raw.items() if not _is_blank(v)} if isinstance(meta_raw, Mapping) else {}
        for extra_k in ("cancer_type", "expression_source", "isoform_selection", "source_kind"):
            if not _is_blank(data.get(extra_k)):
                meta[extra_k] = str(data[extra_k]).strip()
        return cls(
            run_id=str(data.get("run_id") or data.get("pipeline") or ""),
            sample_id=str(data.get("sample_id") or data.get("sample") or ""),
            timepoints=normalize_timepoints(data.get("timepoints") or data.get("timepoint")),
            sequencing=normalize_sequencing(data.get("sequencing") or data.get("sequencing_type")),
            data_source=str(data.get("data_source") or data.get("source") or data.get("variant_source") or ""),
            genomics=str(data.get("genomics") or data.get("genomics_pipeline") or data.get("upstream") or ""),
            orf_method=str(data.get("orf_method") or data.get("orf") or data.get("mode") or data.get("input_mode") or ""),
            epitope_method=str(data.get("epitope_method") or data.get("epitope") or ""),
            format=str(data.get("format") or ""),
            source_file=str(data.get("source_file") or data.get("file") or ""),
            metadata=meta,
        )


def _match_text(value: str, pattern: str) -> bool:
    pat = pattern.strip()
    if not pat:
        return False
    if any(ch in pat for ch in ("*", "?", "[")):
        return bool(value) and fnmatchcase(value, pat)
    if pat == "-" or pat.lower() in {"none", "unspecified"}:
        return value == ""
    return value == pat


def _run_matches_timepoint(run: SourceRun, pattern: str) -> bool:
    pat = pattern.strip()
    if not pat:
        return False
    low = pat.lower()
    if low == "single":
        return len(run.timepoints) == 1
    if low == "joint":
        return len(run.timepoints) > 1
    if low == "unspecified" or pat == "-":
        return not run.timepoints
    if low.startswith("has:"):
        target = pat[4:].strip()
        return any(fnmatchcase(tp, target) for tp in run.timepoints)
    if any(ch in pat for ch in ("*", "?", "[")):
        return bool(run.timepoints_label) and fnmatchcase(run.timepoints_label, pat)
    return run.timepoints == normalize_timepoints(pat)


def _run_matches_sequencing(run: SourceRun, pattern: str) -> bool:
    pat = pattern.strip()
    if not pat:
        return False
    low = pat.lower()
    if low in {"short_read", "long_read", "hybrid", "other", "unspecified"}:
        return run.sequencing_modality == low
    if pat == "-":
        return not run.sequencing
    if low.startswith("has:"):
        target = normalize_sequencing(pat[4:].strip())
        return bool(target) and set(target).issubset(set(run.sequencing))
    if any(ch in pat for ch in ("*", "?", "[")):
        return bool(run.sequencing_label) and fnmatchcase(run.sequencing_label, _clean_token(pat))
    return run.sequencing == normalize_sequencing(pat)


def _run_matches_data_source(run: SourceRun, pattern: str) -> bool:
    pat = pattern.strip()
    if not pat:
        return False
    low = pat.lower()
    if low in {"none", "unspecified"} or pat == "-":
        return run.data_source == ""
    if low.startswith("has:"):
        target = normalize_data_source(pat[4:].strip())
        if not target or not run.data_source:
            return False
        parts = set(run.data_source.split("+"))
        return set(target.split("+")).issubset(parts)
    if any(ch in pat for ch in ("*", "?", "[")):
        return bool(run.data_source) and fnmatchcase(run.data_source, pat)
    return run.data_source == normalize_data_source(pat)


class RunRegistry:
    """Normalized dimension table of :class:`SourceRun` records indexed by ``run_id``."""

    def __init__(self, runs: Iterable[SourceRun] = ()) -> None:
        self._runs: dict[str, SourceRun] = {}
        for r in runs:
            self._runs[r.run_id] = r

    def __len__(self) -> int:
        return len(self._runs)

    def __bool__(self) -> bool:
        return bool(self._runs)

    def __contains__(self, run_id: str) -> bool:
        return run_id in self._runs

    def __iter__(self):
        return iter(self._runs.values())

    @property
    def run_ids(self) -> tuple[str, ...]:
        return tuple(self._runs.keys())

    def get(self, run_id: str) -> SourceRun | None:
        return self._runs.get(run_id)

    def get_or_infer(self, run_id: str) -> SourceRun:
        found = self._runs.get(run_id)
        return found if found is not None else SourceRun.infer_legacy(run_id)

    def ensure_all(self, run_ids: Iterable[str]) -> RunRegistry:
        """Return a registry containing all registered runs plus inferred entries for unseen IDs."""
        merged = dict(self._runs)
        for rid in run_ids:
            if rid and rid not in merged:
                merged[rid] = SourceRun.infer_legacy(rid)
        return RunRegistry(merged.values())

    @classmethod
    def from_tsv(cls, path: str | Path) -> RunRegistry:
        p = Path(path)
        delim = "," if p.suffix.lower() == ".csv" else "\t"
        with p.open(newline="") as fh:
            return cls(SourceRun.from_row(r) for r in csv.DictReader(fh, delimiter=delim) if (r.get("run_id") or r.get("pipeline")))

    @classmethod
    def from_json(cls, path: str | Path) -> RunRegistry:
        payload = json.loads(Path(path).read_text(encoding="utf-8"))
        items = payload["runs"] if isinstance(payload, dict) and "runs" in payload else payload
        return cls(SourceRun.from_dict(item) for item in items)

    @classmethod
    def load(cls, path: str | Path) -> RunRegistry:
        p = Path(path)
        if p.suffix.lower() == ".json":
            return cls.from_json(p)
        return cls.from_tsv(p)

    def to_tsv(self, path: str | Path) -> Path:
        out = Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        with out.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(RUN_TSV_FIELDS), delimiter="\t", lineterminator="\n")
            w.writeheader()
            for r in self._runs.values():
                w.writerow(r.to_row())
        return out

    def to_json(self, path: str | Path) -> Path:
        out = Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps({"runs": [r.to_dict() for r in self._runs.values()]}, indent=2) + "\n")
        return out

    def run_matches(
        self,
        run: SourceRun,
        *,
        run_ids: Sequence[str] | None = None,
        timepoints: Sequence[str] | None = None,
        sequencing: Sequence[str] | None = None,
        data_sources: Sequence[str] | None = None,
        genomics: Sequence[str] | None = None,
        orf_methods: Sequence[str] | None = None,
        epitope_methods: Sequence[str] | None = None,
        evidence_tiers: Sequence[str] | None = None,
        metadata_filters: Mapping[str, str] | None = None,
    ) -> bool:
        """Return True iff ``run`` satisfies EVERY non-empty facet constraint simultaneously."""
        if run_ids and not any(_match_text(run.run_id, p) for p in run_ids if p.strip()):
            return False
        if timepoints and not any(_run_matches_timepoint(run, p) for p in timepoints if p.strip()):
            return False
        if sequencing and not any(_run_matches_sequencing(run, p) for p in sequencing if p.strip()):
            return False
        if data_sources and not any(_run_matches_data_source(run, p) for p in data_sources if p.strip()):
            return False
        if genomics and not any(
            _match_text(run.genomics, normalize_genomics(p) if not any(c in p for c in "*?[") else p)
            for p in genomics
            if p.strip()
        ):
            return False
        if orf_methods and not any(
            _match_text(run.orf_method, normalize_orf_method(p) if not any(c in p for c in "*?[") else p)
            for p in orf_methods
            if p.strip()
        ):
            return False
        if epitope_methods and not any(
            _match_text(run.epitope_method, normalize_epitope_method(p) if not any(c in p for c in "*?[") else p)
            for p in epitope_methods
            if p.strip()
        ):
            return False
        if evidence_tiers and not any(_match_text(run.evidence_tier, p.strip().lower()) for p in evidence_tiers if p.strip()):
            return False
        if metadata_filters:
            for k, v in metadata_filters.items():
                if not _match_text(run.metadata.get(k, ""), v):
                    return False
        return True

    def matching_run_ids(
        self,
        *,
        run_ids: Sequence[str] | None = None,
        timepoints: Sequence[str] | None = None,
        sequencing: Sequence[str] | None = None,
        data_sources: Sequence[str] | None = None,
        genomics: Sequence[str] | None = None,
        orf_methods: Sequence[str] | None = None,
        epitope_methods: Sequence[str] | None = None,
        evidence_tiers: Sequence[str] | None = None,
        metadata_filters: Mapping[str, str] | None = None,
    ) -> set[str]:
        return {
            r.run_id
            for r in self._runs.values()
            if self.run_matches(
                r,
                run_ids=run_ids,
                timepoints=timepoints,
                sequencing=sequencing,
                data_sources=data_sources,
                genomics=genomics,
                orf_methods=orf_methods,
                epitope_methods=epitope_methods,
                evidence_tiers=evidence_tiers,
                metadata_filters=metadata_filters,
            )
        }

    def satisfies(
        self,
        item_run_ids: Sequence[str],
        *,
        include_runs: Sequence[str] | None = None,
        exclude_runs: Sequence[str] | None = None,
        timepoints: Sequence[str] | None = None,
        exclude_timepoints: Sequence[str] | None = None,
        sequencing: Sequence[str] | None = None,
        exclude_sequencing: Sequence[str] | None = None,
        data_sources: Sequence[str] | None = None,
        exclude_data_sources: Sequence[str] | None = None,
        genomics: Sequence[str] | None = None,
        exclude_genomics: Sequence[str] | None = None,
        orf_methods: Sequence[str] | None = None,
        exclude_orf_methods: Sequence[str] | None = None,
        epitope_methods: Sequence[str] | None = None,
        exclude_epitope_methods: Sequence[str] | None = None,
        evidence_tiers: Sequence[str] | None = None,
        metadata_filters: Mapping[str, str] | None = None,
        match_mode: str = "any",
        exclusive: bool = False,
    ) -> bool:
        """Evaluate include/exclude/exclusive rules via exact set algebra over ``run_id``s."""
        if match_mode not in ("any", "all"):
            raise ValueError(f"Unsupported match_mode {match_mode!r}; expected 'any' or 'all'")

        reg = self.ensure_all(item_run_ids)
        item_set = {rid.strip() for rid in item_run_ids if rid and rid.strip()}

        has_inc = any(
            bool(x)
            for x in (
                include_runs,
                timepoints,
                sequencing,
                data_sources,
                genomics,
                orf_methods,
                epitope_methods,
                evidence_tiers,
                metadata_filters,
            )
        )
        if has_inc:
            if not item_set:
                return False
            inc_ids = reg.matching_run_ids(
                run_ids=include_runs,
                timepoints=timepoints,
                sequencing=sequencing,
                data_sources=data_sources,
                genomics=genomics,
                orf_methods=orf_methods,
                epitope_methods=epitope_methods,
                evidence_tiers=evidence_tiers,
                metadata_filters=metadata_filters,
            )
            if match_mode == "all" and include_runs:
                for pat in include_runs:
                    pat_ids = reg.matching_run_ids(
                        run_ids=[pat],
                        timepoints=timepoints,
                        sequencing=sequencing,
                        data_sources=data_sources,
                        genomics=genomics,
                        orf_methods=orf_methods,
                        epitope_methods=epitope_methods,
                        evidence_tiers=evidence_tiers,
                        metadata_filters=metadata_filters,
                    )
                    if not (item_set & pat_ids):
                        return False
            elif not (item_set & inc_ids):
                return False
            if exclusive and not item_set.issubset(inc_ids):
                return False
        elif exclusive:
            raise ValueError("exclusive=True requires at least one include filter")

        # Any matching exclusion rule rejects the item
        if exclude_runs and (item_set & reg.matching_run_ids(run_ids=exclude_runs)):
            return False
        if exclude_timepoints and (item_set & reg.matching_run_ids(timepoints=exclude_timepoints)):
            return False
        if exclude_sequencing and (item_set & reg.matching_run_ids(sequencing=exclude_sequencing)):
            return False
        if exclude_data_sources and (item_set & reg.matching_run_ids(data_sources=exclude_data_sources)):
            return False
        if exclude_genomics and (item_set & reg.matching_run_ids(genomics=exclude_genomics)):
            return False
        if exclude_orf_methods and (item_set & reg.matching_run_ids(orf_methods=exclude_orf_methods)):
            return False
        if exclude_epitope_methods and (item_set & reg.matching_run_ids(epitope_methods=exclude_epitope_methods)):
            return False
        return True

    def all_single_timepoints(self) -> tuple[str, ...]:
        tps = {r.timepoints[0] for r in self._runs.values() if len(r.timepoints) == 1}
        return tuple(sorted(tps, key=_natural_key))

    def classify_timepoint_status(self, item_run_ids: Sequence[str]) -> str:
        """Classify longitudinal trajectory across single (``T0``, ``T1``) and joint (``T0+T1``) runs.

        Returns one of:
        - ``""`` when no timepoint metadata is attached
        - ``"shared"`` when independently present in every single timepoint in the registry
        - ``"<T0>_only"`` / ``"<T1>_only"`` when present in a strict subset of single timepoints
        - ``"joint_only:<T0+T1>"`` when missed by all single-timepoint runs and rescued only by a joint run
        - ``"<T0>"`` when only a single timepoint exists across the entire registry
        """
        runs = [self.get_or_infer(rid) for rid in item_run_ids if rid]
        single_hit = sorted({r.timepoints[0] for r in runs if len(r.timepoints) == 1}, key=_natural_key)
        joint_hit = sorted({r.timepoints_label for r in runs if len(r.timepoints) > 1}, key=_natural_key)
        if not single_hit and not joint_hit:
            return ""
        if not single_hit and joint_hit:
            return f"joint_only:{','.join(joint_hit)}"
        all_single = self.all_single_timepoints()
        if len(all_single) <= 1:
            return single_hit[0]
        if set(single_hit) == set(all_single):
            return "shared"
        return f"{'+'.join(single_hit)}_only"

    def summarize_item_facets(self, item_run_ids: Sequence[str]) -> dict[str, str]:
        """Compute clean tabular summary strings for one protein or peptide's supporting ``run_id``s."""
        runs = [self.get_or_infer(rid) for rid in item_run_ids if rid]
        tps = tuple(dict.fromkeys(r.timepoints_label for r in runs if r.timepoints_label))
        seqs = tuple(dict.fromkeys(r.sequencing_label for r in runs if r.sequencing_label))
        dsrcs = tuple(dict.fromkeys(r.data_source for r in runs if r.data_source))
        gens = tuple(dict.fromkeys(r.genomics for r in runs if r.genomics))
        orfs = tuple(dict.fromkeys(r.orf_method for r in runs if r.orf_method))
        epis = tuple(dict.fromkeys(r.epitope_method for r in runs if r.epitope_method))
        return {
            "timepoints": ",".join(tps),
            "timepoint_status": self.classify_timepoint_status(item_run_ids),
            "sequencing": ",".join(seqs),
            "data_sources": ",".join(dsrcs),
            "genomics": ",".join(gens),
            "orf_methods": ",".join(orfs),
            "epitope_methods": ",".join(epis),
        }


def isolate_merge_result(
    result: MergeResult,
    *,
    include_runs: Sequence[str] | None = None,
    exclude_runs: Sequence[str] | None = None,
    timepoints: Sequence[str] | None = None,
    exclude_timepoints: Sequence[str] | None = None,
    sequencing: Sequence[str] | None = None,
    exclude_sequencing: Sequence[str] | None = None,
    data_sources: Sequence[str] | None = None,
    exclude_data_sources: Sequence[str] | None = None,
    genomics: Sequence[str] | None = None,
    exclude_genomics: Sequence[str] | None = None,
    orf_methods: Sequence[str] | None = None,
    exclude_orf_methods: Sequence[str] | None = None,
    epitope_methods: Sequence[str] | None = None,
    exclude_epitope_methods: Sequence[str] | None = None,
    evidence_tiers: Sequence[str] | None = None,
    metadata_filters: Mapping[str, str] | None = None,
    match_mode: str = "any",
    exclusive: bool = False,
) -> MergeResult:
    """Return a non-mutating ``MergeResult`` isolated to runs matching the given metadata query."""
    from .models import MergeResult as _MergeResult

    reg = RunRegistry(result.runs)
    pred_kwargs: dict[str, Any] = {
        "include_runs": include_runs,
        "exclude_runs": exclude_runs,
        "timepoints": timepoints,
        "exclude_timepoints": exclude_timepoints,
        "sequencing": sequencing,
        "exclude_sequencing": exclude_sequencing,
        "data_sources": data_sources,
        "exclude_data_sources": exclude_data_sources,
        "genomics": genomics,
        "exclude_genomics": exclude_genomics,
        "orf_methods": orf_methods,
        "exclude_orf_methods": exclude_orf_methods,
        "epitope_methods": epitope_methods,
        "exclude_epitope_methods": exclude_epitope_methods,
        "evidence_tiers": evidence_tiers,
        "metadata_filters": metadata_filters,
        "match_mode": match_mode,
        "exclusive": exclusive,
    }

    if result.peptides:
        kept_peps = [pr for pr in result.peptides if reg.satisfies(pr.pipelines, **pred_kwargs)]
        needed_prot_ids = {cid for pr in kept_peps for cid in pr.canonical_protein_ids}
        kept_prots = [p for p in result.proteins if p.seq_id in needed_prot_ids]
        kept_pep_seqs = {pr.peptide for pr in kept_peps}
        kept_allele_scores = [sc for sc in result.allele_scores if sc.peptide in kept_pep_seqs]
    else:
        kept_peps = []
        kept_prots = [p for p in result.proteins if reg.satisfies(p.pipelines, **pred_kwargs)]
        kept_allele_scores = []

    kept_prot_ids = {p.seq_id for p in kept_prots}
    kept_prov = [e for e in result.provenance if e.canonical_seq_id in kept_prot_ids]

    meta = dict(result.metadata)
    meta["run_isolation"] = {
        **{k: (list(v) if isinstance(v, (list, tuple)) else v) for k, v in pred_kwargs.items() if v},
        "match_mode": match_mode,
        "exclusive": exclusive,
        "proteins_before": len(result.proteins),
        "proteins_after": len(kept_prots),
        "peptides_before": len(result.peptides),
        "peptides_after": len(kept_peps),
    }

    kept_pep_seqs = {p.peptide for p in kept_peps}
    kept_ab_audit = (
        [a for a in result.abundance_audit if a.peptide in kept_pep_seqs]
        if result.peptides
        else list(result.abundance_audit)
    )

    return _MergeResult(
        sample_id=result.sample_id,
        proteins=kept_prots,
        excluded_by_filter=list(result.excluded_by_filter),
        provenance=kept_prov,
        excluded_too_short=list(result.excluded_too_short),
        peptides=kept_peps,
        excluded_peptides=list(result.excluded_peptides),
        excluded_wt_peptides=list(result.excluded_wt_peptides),
        excluded_germline_peptides=list(result.excluded_germline_peptides),
        excluded_no_passing_peptides=list(result.excluded_no_passing_peptides),
        allele_scores=kept_allele_scores,
        abundance_audit=kept_ab_audit,
        runs=list(result.runs),
        metadata=meta,
    )


@dataclass(frozen=True)
class RunStats:
    """Summary metrics for one ``SourceRun``."""

    run: SourceRun
    total: int
    exclusive: int
    germline_marked: int = 0
    class_counts: dict[str, int] = field(default_factory=dict)


@dataclass
class RunComparisonReport:
    """Structured provenance comparison across runs, timepoints, sequencing, data sources, genomics, ORF, and epitope methods."""

    item_kind: str
    total_items: int
    runs: list[RunStats]
    by_timepoint: dict[str, dict[str, Any]]
    by_timepoint_status: dict[str, int]
    by_sequencing: dict[str, dict[str, Any]]
    by_genomics: dict[str, dict[str, Any]]
    by_orf_method: dict[str, dict[str, Any]]
    by_epitope_method: dict[str, dict[str, Any]]
    by_evidence_tier: dict[str, int]
    pairwise_shared: dict[str, dict[str, int]]
    combinations: dict[str, int]
    by_data_source: dict[str, dict[str, Any]] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "item_kind": self.item_kind,
            "total_items": self.total_items,
            "runs": [
                {
                    **rs.run.to_dict(),
                    "total": rs.total,
                    "exclusive": rs.exclusive,
                    "germline_marked": rs.germline_marked,
                    "class_counts": dict(rs.class_counts),
                }
                for rs in self.runs
            ],
            "by_timepoint": self.by_timepoint,
            "by_timepoint_status": self.by_timepoint_status,
            "by_sequencing": self.by_sequencing,
            "by_data_source": self.by_data_source,
            "by_genomics": self.by_genomics,
            "by_orf_method": self.by_orf_method,
            "by_epitope_method": self.by_epitope_method,
            "by_evidence_tier": self.by_evidence_tier,
            "pairwise_shared": self.pairwise_shared,
            "combinations": self.combinations,
        }

    def format_text_summary(self) -> str:
        has_dsrc = any(rs.run.data_source for rs in self.runs)
        if has_dsrc:
            lines: list[str] = [
                f"Run Provenance Comparison ({self.total_items:,} {self.item_kind})",
                "",
                f"{'Run ID':24s} {'TP':6s} {'Seq':11s} {'DataSource':20s} {'Genomics':11s} {'ORF':15s} {'Epitope':10s} {'Tier':13s} {'Total':>6s} {'Excl':>6s}",
                "-" * 131,
            ]
            for rs in self.runs:
                r = rs.run
                lines.append(
                    f"{r.run_id:24s} {(r.timepoints_label or '-'):6s} {(r.sequencing_label or '-'):11s} "
                    f"{(r.data_source or '-'):20s} {(r.genomics or '-'):11s} {(r.orf_method or '-'):15s} "
                    f"{(r.epitope_method or '-'):10s} {r.evidence_tier:13s} {rs.total:6d} {rs.exclusive:6d}"
                )
        else:
            lines = [
                f"Run Provenance Comparison ({self.total_items:,} {self.item_kind})",
                "",
                f"{'Run ID':24s} {'TP':8s} {'Seq':12s} {'Genomics':11s} {'ORF':16s} {'Epitope':10s} {'Tier':13s} {'Total':>6s} {'Excl':>6s}",
                "-" * 114,
            ]
            for rs in self.runs:
                r = rs.run
                lines.append(
                    f"{r.run_id:24s} {(r.timepoints_label or '-'):8s} {(r.sequencing_label or '-'):12s} "
                    f"{(r.genomics or '-'):11s} {(r.orf_method or '-'):16s} {(r.epitope_method or '-'):10s} "
                    f"{r.evidence_tier:13s} {rs.total:6d} {rs.exclusive:6d}"
                )
        if self.by_timepoint:
            lines.extend(["", "By Timepoint:"])
            for tp, info in self.by_timepoint.items():
                lines.append(f"  {tp:18s} total={info['total']:5d}  exclusive={info['exclusive']:5d}")
        if self.by_timepoint_status:
            lines.extend(["", "By Longitudinal Trajectory:"])
            for st, cnt in self.by_timepoint_status.items():
                lines.append(f"  {st:24s}: {cnt}")
        if self.by_sequencing:
            lines.extend(["", "By Sequencing Type:"])
            for seq, info in self.by_sequencing.items():
                lines.append(
                    f"  {seq:18s} ({info['modality']:11s}) total={info['total']:5d}  exclusive={info['exclusive']:5d}"
                )
        if self.by_data_source:
            lines.extend(["", "By Data Source:"])
            for dsrc, info in self.by_data_source.items():
                lines.append(f"  {dsrc:24s} total={info['total']:5d}  exclusive={info['exclusive']:5d}")
        if self.by_genomics:
            lines.extend(["", "By Genomics Pipeline:"])
            for gen, info in self.by_genomics.items():
                lines.append(f"  {gen:18s} total={info['total']:5d}  exclusive={info['exclusive']:5d}")
        if self.by_orf_method:
            lines.extend(["", "By ORF Method:"])
            for orf, info in self.by_orf_method.items():
                lines.append(f"  {orf:18s} total={info['total']:5d}  exclusive={info['exclusive']:5d}")
        if self.by_epitope_method:
            lines.extend(["", "By Epitope Selection Method:"])
            for epi, info in self.by_epitope_method.items():
                lines.append(f"  {epi:18s} total={info['total']:5d}  exclusive={info['exclusive']:5d}")
        lines.extend([
            "",
            "By Evidence Tier (mutually exclusive waterfall):",
            f"  patient_rna union           : {self.by_evidence_tier.get('patient_rna_union', 0)}",
            f"  reference_rna-only additions: {self.by_evidence_tier.get('reference_rna_only_additions', 0)}",
            f"  dna_only-only additions     : {self.by_evidence_tier.get('dna_only_additions', 0)}",
        ])
        return "\n".join(lines)

    def write_reports(self, output_dir: str | Path, *, prefix: str = "run_comparison") -> Path:
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)

        summary_fields = [
            "run_id", "timepoints", "sequencing", "data_source", "genomics", "orf_method",
            "epitope_method", "evidence_tier", "total", "exclusive", "germline_marked",
        ]
        with (out / f"{prefix}_summary.tsv").open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=summary_fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for rs in self.runs:
                r = rs.run
                w.writerow({
                    "run_id": r.run_id,
                    "timepoints": r.timepoints_label,
                    "sequencing": r.sequencing_label,
                    "data_source": r.data_source,
                    "genomics": r.genomics,
                    "orf_method": r.orf_method,
                    "epitope_method": r.epitope_method,
                    "evidence_tier": r.evidence_tier,
                    "total": str(rs.total),
                    "exclusive": str(rs.exclusive),
                    "germline_marked": str(rs.germline_marked),
                })

        rids = [rs.run.run_id for rs in self.runs]
        with (out / f"{prefix}_pairwise_matrix.tsv").open("w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["run_id", *rids])
            for r1 in rids:
                w.writerow([r1, *[str(self.pairwise_shared[r1][r2]) for r2 in rids]])

        with (out / f"{prefix}_combinations.tsv").open("w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["run_ids", "count"])
            for combo, cnt in self.combinations.items():
                w.writerow([combo, str(cnt)])

        (out / f"{prefix}.json").write_text(json.dumps(self.to_dict(), indent=2) + "\n")
        return out


@dataclass(frozen=True)
class _RunItem:
    key: str
    run_ids: tuple[str, ...]
    antigen_class: str = ""
    in_germline_self: bool = False


def _facet_breakdown(
    merged_runs: Mapping[str, set[str]],
    reg: RunRegistry,
    extractor: Any,
) -> dict[str, dict[str, Any]]:
    keys_by_val: dict[str, set[str]] = defaultdict(set)
    for key, rids in merged_runs.items():
        for rid in rids:
            val = extractor(reg.get_or_infer(rid))
            if val:
                keys_by_val[val].add(key)
    out: dict[str, dict[str, Any]] = {}
    for val in sorted(keys_by_val, key=_natural_key):
        vkeys = keys_by_val[val]
        excl = sum(
            1
            for k in vkeys
            if {v for rid in merged_runs[k] if (v := extractor(reg.get_or_infer(rid)))} == {val}
        )
        out[val] = {"total": len(vkeys), "exclusive": excl}
    return out


def _compare_run_items(
    items: Sequence[_RunItem],
    registry: RunRegistry,
    *,
    item_kind: str,
) -> RunComparisonReport:
    merged_runs: dict[str, set[str]] = defaultdict(set)
    item_class: dict[str, str] = {}
    item_germ: dict[str, bool] = defaultdict(bool)
    all_seen_rids: list[str] = []
    for it in items:
        for rid in it.run_ids:
            if rid:
                merged_runs[it.key].add(rid)
                all_seen_rids.append(rid)
        if it.key not in item_class and it.antigen_class:
            item_class[it.key] = it.antigen_class
        if it.in_germline_self:
            item_germ[it.key] = True

    reg = registry.ensure_all(all_seen_rids)
    keys_by_run: dict[str, set[str]] = defaultdict(set)
    combo_counts: Counter[str] = Counter()
    tp_status_counts: Counter[str] = Counter()
    patient_rna: set[str] = set()
    ref_rna: set[str] = set()
    dna_only: set[str] = set()

    for key, rids in merged_runs.items():
        if not rids:
            continue
        sorted_rids = sorted(rids)
        combo_counts[",".join(sorted_rids)] += 1
        st = reg.classify_timepoint_status(sorted_rids)
        if st:
            tp_status_counts[st] += 1
        tiers = {reg.get_or_infer(rid).evidence_tier for rid in sorted_rids}
        if EVIDENCE_TIER_PATIENT_RNA in tiers:
            patient_rna.add(key)
        if EVIDENCE_TIER_REFERENCE_RNA in tiers:
            ref_rna.add(key)
        if EVIDENCE_TIER_DNA_ONLY in tiers:
            dna_only.add(key)
        for rid in sorted_rids:
            keys_by_run[rid].add(key)

    # Preserve registry order, then any inferred runs alphabetically
    ordered_rids = [rid for rid in reg.run_ids if rid in keys_by_run]
    run_stats: list[RunStats] = []
    for rid in ordered_rids:
        r_keys = keys_by_run[rid]
        excl = sum(1 for k in r_keys if merged_runs[k] == {rid})
        germ = sum(1 for k in r_keys if item_germ.get(k, False))
        cls_counts = dict(sorted(Counter(item_class.get(k, "unknown") for k in r_keys).items()))
        run_stats.append(
            RunStats(
                run=reg.get_or_infer(rid),
                total=len(r_keys),
                exclusive=excl,
                germline_marked=germ,
                class_counts=cls_counts,
            )
        )

    by_tp = _facet_breakdown(merged_runs, reg, lambda r: r.timepoints_label)
    by_seq = _facet_breakdown(merged_runs, reg, lambda r: r.sequencing_label)
    for seq_lbl, info in by_seq.items():
        info["modality"] = classify_sequencing_modality(seq_lbl)
    by_dsrc = _facet_breakdown(merged_runs, reg, lambda r: r.data_source)
    by_gen = _facet_breakdown(merged_runs, reg, lambda r: r.genomics)
    by_orf = _facet_breakdown(merged_runs, reg, lambda r: r.orf_method)
    by_epi = _facet_breakdown(merged_runs, reg, lambda r: r.epitope_method)

    pairwise = {
        r1: {r2: len(keys_by_run[r1] & keys_by_run[r2]) for r2 in ordered_rids}
        for r1 in ordered_rids
    }
    tier_summary = {
        "patient_rna_union": len(patient_rna),
        "reference_rna_union": len(ref_rna),
        "dna_only_union": len(dna_only),
        "reference_rna_only_additions": len(ref_rna - patient_rna),
        "dna_only_additions": len(dna_only - patient_rna - ref_rna),
    }

    return RunComparisonReport(
        item_kind=item_kind,
        total_items=len(merged_runs),
        runs=run_stats,
        by_timepoint=by_tp,
        by_timepoint_status=dict(sorted(tp_status_counts.items())),
        by_sequencing=by_seq,
        by_data_source=by_dsrc,
        by_genomics=by_gen,
        by_orf_method=by_orf,
        by_epitope_method=by_epi,
        by_evidence_tier=tier_summary,
        pairwise_shared=pairwise,
        combinations=dict(combo_counts.most_common()),
    )


def compare_runs(
    source: MergeResult | Sequence[PeptideRecord],
    *,
    registry: RunRegistry | Iterable[SourceRun] | None = None,
) -> RunComparisonReport:
    """Compare runs across all provenance axes on a ``MergeResult`` or sequence of ``PeptideRecord``s."""
    from .models import MergeResult as _MergeResult

    if isinstance(registry, RunRegistry):
        reg = registry
    elif registry is not None:
        reg = RunRegistry(registry)
    elif isinstance(source, _MergeResult):
        reg = RunRegistry(source.runs)
    else:
        reg = RunRegistry()

    if isinstance(source, _MergeResult):
        if source.peptides:
            items = [
                _RunItem(
                    key=pr.peptide,
                    run_ids=pr.pipelines,
                    antigen_class=pr.antigen_class.display_name,
                    in_germline_self=pr.in_germline_self,
                )
                for pr in source.peptides
            ]
            return _compare_run_items(items, reg, item_kind="peptides")
        items = [
            _RunItem(
                key=p.seq_id,
                run_ids=p.pipelines,
                antigen_class=p.antigen_class.display_name,
                in_germline_self=bool(p.germline_flags),
            )
            for p in source.clean_proteins
        ]
        return _compare_run_items(items, reg, item_kind="proteins")

    items = [
        _RunItem(
            key=pr.peptide,
            run_ids=pr.pipelines,
            antigen_class=pr.antigen_class.display_name,
            in_germline_self=pr.in_germline_self,
        )
        for pr in source
    ]
    return _compare_run_items(items, reg, item_kind="peptides")


def _parse_run_ids_cell(raw: str | None) -> tuple[str, ...]:
    text = (raw or "").strip()
    if not text:
        return ()
    return tuple(tok.strip() for tok in text.split(",") if tok.strip())


def _resolve_bundle_table(path: str | Path, *, prefer: str = "peptides") -> Path:
    p = Path(path)
    if p.is_file():
        return p
    if not p.is_dir():
        raise FileNotFoundError(f"Path not found: {p}")
    patterns = (
        ("*_clean_peptides.tsv", "ms_verified_mutant_peptides.tsv", "*_clean_proteins.tsv")
        if prefer == "peptides"
        else ("*_clean_proteins.tsv", "*_clean_peptides.tsv", "ms_verified_mutant_peptides.tsv")
    )
    for pat in patterns:
        matches = sorted(f for f in p.glob(pat) if f.is_file())
        if matches:
            return matches[0]
    raise FileNotFoundError(f"No tsamerge clean_peptides.tsv or clean_proteins.tsv found in {p}")


def discover_runs_registry(
    table_or_bundle_path: str | Path,
    *,
    runs_path: str | Path | None = None,
) -> RunRegistry:
    """Load an explicit ``runs.tsv``/``runs.json`` or auto-discover a sibling ``*_runs.tsv`` in a bundle."""
    if runs_path is not None:
        return RunRegistry.load(runs_path)
    p = Path(table_or_bundle_path)
    search_dir = p if p.is_dir() else p.parent
    for pat in ("*_runs.tsv", "runs.tsv", "*_runs.json", "runs.json"):
        found = sorted(f for f in search_dir.glob(pat) if f.is_file())
        if found:
            return RunRegistry.load(found[0])
    return RunRegistry()


def load_tsv_rows(path: str | Path, *, prefer: str = "peptides") -> tuple[list[str], list[dict[str, str]], Path]:
    """Load rows from a tsamerge TSV (or bundle / verify-ms directory) preserving column order."""
    table_path = _resolve_bundle_table(path, prefer=prefer)
    delim = "," if table_path.suffix.lower() == ".csv" else "\t"
    with table_path.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delim)
        fields = list(reader.fieldnames or ())
        rows = list(reader)
    return fields, rows, table_path


def isolate_tsv_rows(
    rows: Sequence[Mapping[str, str]],
    *,
    registry: RunRegistry | Iterable[SourceRun] | None = None,
    include_runs: Sequence[str] | None = None,
    exclude_runs: Sequence[str] | None = None,
    timepoints: Sequence[str] | None = None,
    exclude_timepoints: Sequence[str] | None = None,
    sequencing: Sequence[str] | None = None,
    exclude_sequencing: Sequence[str] | None = None,
    data_sources: Sequence[str] | None = None,
    exclude_data_sources: Sequence[str] | None = None,
    genomics: Sequence[str] | None = None,
    exclude_genomics: Sequence[str] | None = None,
    orf_methods: Sequence[str] | None = None,
    exclude_orf_methods: Sequence[str] | None = None,
    epitope_methods: Sequence[str] | None = None,
    exclude_epitope_methods: Sequence[str] | None = None,
    evidence_tiers: Sequence[str] | None = None,
    metadata_filters: Mapping[str, str] | None = None,
    match_mode: str = "any",
    exclusive: bool = False,
    pipelines_col: str = "pipelines",
) -> list[dict[str, str]]:
    """Filter TSV rows (``clean_peptides.tsv``, ``clean_proteins.tsv``, or ``ms_verified_mutant_peptides.tsv``) via ``RunRegistry``."""
    reg = registry if isinstance(registry, RunRegistry) else RunRegistry(registry or ())
    kept: list[dict[str, str]] = []
    for row in rows:
        rids = _parse_run_ids_cell(row.get(pipelines_col))
        if reg.satisfies(
            rids,
            include_runs=include_runs,
            exclude_runs=exclude_runs,
            timepoints=timepoints,
            exclude_timepoints=exclude_timepoints,
            sequencing=sequencing,
            exclude_sequencing=exclude_sequencing,
            data_sources=data_sources,
            exclude_data_sources=exclude_data_sources,
            genomics=genomics,
            exclude_genomics=exclude_genomics,
            orf_methods=orf_methods,
            exclude_orf_methods=exclude_orf_methods,
            epitope_methods=epitope_methods,
            exclude_epitope_methods=exclude_epitope_methods,
            evidence_tiers=evidence_tiers,
            metadata_filters=metadata_filters,
            match_mode=match_mode,
            exclusive=exclusive,
        ):
            kept.append(dict(row))
    return kept


def compare_runs_from_tsv(
    path: str | Path,
    *,
    runs_path: str | Path | None = None,
    pipelines_col: str = "pipelines",
    prefer: str = "peptides",
) -> RunComparisonReport:
    """Compare provenance across runs from an exported TSV, bundle dir, or ``verify-ms`` output dir."""
    fields, rows, table_path = load_tsv_rows(path, prefer=prefer)
    reg = discover_runs_registry(table_path, runs_path=runs_path)
    field_set = set(fields)
    if "peptide" in field_set:
        key_col, kind = "peptide", "peptides"
    elif "bare_peptide" in field_set:
        key_col, kind = "bare_peptide", "peptides"
    elif "seq_id" in field_set:
        key_col, kind = "seq_id", "proteins"
    else:
        key_col, kind = (fields[0] if fields else ""), "rows"

    items: list[_RunItem] = []
    for idx, row in enumerate(rows):
        key = (row.get(key_col) or f"row_{idx}").strip()
        rids = _parse_run_ids_cell(row.get(pipelines_col))
        if not rids:
            continue
        cls_name = (row.get("antigen_class") or "").strip()
        germ = (row.get("in_germline_self") or "").strip().lower() == "true" or bool(
            (row.get("germline_flags") or "").strip()
        )
        items.append(_RunItem(key=key, run_ids=rids, antigen_class=cls_name, in_germline_self=germ))
    return _compare_run_items(items, reg, item_kind=kind)


def validate_merge_provenance(result: MergeResult) -> list[str]:
    """Audit relational provenance invariants on a completed :class:`MergeResult`.

    Returns a list of human-readable provenance issue descriptions (empty when airtight).
    Checks:
    1. Unique ``run_id``s and internal metadata consistency on every registered :class:`SourceRun`
       (e.g., flags ``provenance_conflicts``, ``varcode+oncoref`` without ``cancer_type``,
       DNA-only ORFs claiming ``patient_rna``, or RNA-only ORFs claiming ``expression_source="none"``).
    2. Zero orphan/unregistered ``run_id``s across proteins, peptides, and provenance entries
       whenever ``result.runs`` is populated.
    3. Exact protein-member pipeline agreement: ``set(prot.pipelines)`` matches its members.
    4. Exact peptide-level attribution integrity: every attributed ``run_id`` on a peptide
       belongs to its owning canonical protein(s) AND has >= 1 supporting ``SourceRecord`` member
       carrying that peptide (respecting declared ``somatic_intervals``).
    """
    from .merge import member_supports_peptide

    issues: list[str] = []
    seen_rids: set[str] = set()
    registered_rids: set[str] = set()
    rna_inherent_orfs = {"isovar", "exacto", "lens", "pvacfuse", "pvacsplice", "neofuse", "snaf", "scanneo2", "ipepgen"}
    dna_only_orfs = {"varcode", "epytope", "varlociraptor"}

    for run in result.runs:
        if run.run_id in seen_rids:
            issues.append(f"Duplicate run_id in result.runs: {run.run_id!r}")
        seen_rids.add(run.run_id)
        registered_rids.add(run.run_id)

        if run.metadata.get("provenance_conflicts"):
            issues.append(f"Run {run.run_id!r} has manifest-vs-file provenance conflicts: {run.metadata['provenance_conflicts']}")

        orf_low = run.orf_method.lower()
        expr_low = (run.metadata.get("expression_source") or "").strip().lower()
        if orf_low == "varcode+oncoref" and not run.metadata.get("cancer_type") and "oncoref:" not in expr_low:
            issues.append(f"Run {run.run_id!r} uses orf_method='varcode+oncoref' without cancer_type metadata")
        if orf_low in rna_inherent_orfs and expr_low in {"none", "dna_only"}:
            issues.append(
                f"Run {run.run_id!r} has contradictory provenance: orf_method={run.orf_method!r} with expression_source={expr_low!r}"
            )
        if orf_low in dna_only_orfs and expr_low == "patient_rna":
            issues.append(
                f"Run {run.run_id!r} has contradictory provenance: DNA-only orf_method={run.orf_method!r} with expression_source='patient_rna'"
            )

    all_prots = {p.seq_id: p for p in (*result.proteins, *result.excluded_no_passing_peptides)}
    for prot in result.proteins:
        members = prot.exact_members + prot.collapsed_substrings + prot.collapsed_alt_isoforms
        if not prot.exact_members:
            issues.append(f"Protein {prot.seq_id!r} has empty exact_members")
        member_pipes = {m.pipeline for m in members}
        if members and set(prot.pipelines) != member_pipes:
            issues.append(
                f"Protein {prot.seq_id!r} pipelines {sorted(prot.pipelines)} disagree with member pipelines {sorted(member_pipes)}"
            )
        if registered_rids:
            orphans = set(prot.pipelines) - registered_rids
            if orphans:
                issues.append(f"Protein {prot.seq_id!r} references unregistered run_id(s): {sorted(orphans)}")

    for pr in result.peptides:
        if registered_rids:
            orphans = set(pr.pipelines) - registered_rids
            if orphans:
                issues.append(f"Peptide {pr.peptide!r} references unregistered run_id(s): {sorted(orphans)}")
        missing_cids = [cid for cid in pr.canonical_protein_ids if cid not in all_prots]
        if missing_cids:
            issues.append(f"Peptide {pr.peptide!r} references missing canonical_protein_id(s): {missing_cids}")
            continue
        owners = [all_prots[cid] for cid in pr.canonical_protein_ids]
        owner_pipes = {pl for o in owners for pl in o.pipelines}
        if owners and not set(pr.pipelines).issubset(owner_pipes):
            issues.append(
                f"Peptide {pr.peptide!r} attributes run(s) {sorted(set(pr.pipelines) - owner_pipes)} absent from owning proteins"
            )
        owner_members = [
            m
            for o in owners
            for m in (o.exact_members + o.collapsed_substrings + o.collapsed_alt_isoforms)
        ]
        if owner_members:
            supported_pipes = {m.pipeline for m in owner_members if member_supports_peptide(m, pr.peptide)}
            if supported_pipes:
                unsupported = set(pr.pipelines) - supported_pipes
                if unsupported:
                    issues.append(
                        f"Peptide {pr.peptide!r} leaks unsupported run_id(s) {sorted(unsupported)} "
                        f"(not supported by member sequences/somatic_intervals)"
                    )

    if registered_rids:
        prov_orphans = sorted({e.pipeline for e in result.provenance if e.pipeline and e.pipeline not in registered_rids})
        if prov_orphans:
            issues.append(f"Provenance ledger references unregistered run_id(s): {prov_orphans}")

    return issues
