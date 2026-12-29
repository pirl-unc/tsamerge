"""Peptide-level coding-transcript & paralog abundance summing with translation rate weighting.

Implements the finalized OpenVax / PIRL-UNC 4-quantity abundance vocabulary
aligned with ``topiary``, ``orfdata``, ``vaxrank``, ``isovar``, and ``oncoref``:

1. **mRNA abundance (TPM):** ``tpm`` (bulk gene TPM), ``peptide_tpm`` (sum across
   all encoding protein-coding isoforms and paralogs, excluding non-coding,
   retained-intron, and NMD transcripts), and ``alt_tpm`` (mutant allele TPM).
2. **Per-transcript translation efficiency / rate (explicit scale prefix):**
   - ``ln_translation_efficiency_residual`` (``units="ln_compositional_regression_residual"``,
     also accepting ``orfdata 0.85.x`` ``"compositional_regression_residual"``;
     RiboNN / SimpleTE natural-log CLR residual -> ``exp(alpha * score)`` ->
     ``relative_translation_weight``)
   - ``relative_translation_weight`` (pre-exponentiated linear relative weight)
   - ``ln_translation_efficiency`` (``units="ln_translation_efficiency"``;
     UTR-LM / Cao-RF / MTtrans ``ln(RPF / mRNA)`` -> ``exp(alpha * score)`` ->
     ``translation_rate``)
   - ``log2_translation_efficiency`` (``units="log2_translation_efficiency"``;
     classical paired Ribo-seq ``log2(RPF / mRNA)`` -> ``2^(alpha * score)`` ->
     ``translation_rate``)
   - ``translation_rate`` (``units="linear_translation_rate"`` / ``"linear_rate"``)
   - ``linear_mean_ribosome_load`` (rejected from log transforms)
3. **Nascent protein synthesis rate (turnover-free):** ``protein_synthesis_rate``,
   ``alt_protein_synthesis_rate``, and ``relative_protein_synthesis_rate``.
4. **Steady-state MS proteomics (includes turnover):** ``protein_abundance``
   (missing ``NaN`` is never conflated with ``0.0``).
"""

from __future__ import annotations

import csv
import gzip
import importlib
import logging
import math
import re
from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from numbers import Real
from pathlib import Path
from typing import Any

from .models import MergeResult, PeptideRecord

logger = logging.getLogger(__name__)

PEPTIDE_TPM_COLUMN = "peptide_tpm"
TRANSLATION_RATE_COLUMN = "translation_rate"
LOG2_TRANSLATION_EFFICIENCY_COLUMN = "log2_translation_efficiency"
LN_TRANSLATION_EFFICIENCY_COLUMN = "ln_translation_efficiency"
LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN = "ln_translation_efficiency_residual"
RELATIVE_TRANSLATION_WEIGHT_COLUMN = "relative_translation_weight"
PROTEIN_SYNTHESIS_RATE_COLUMN = "protein_synthesis_rate"
ALT_PROTEIN_SYNTHESIS_RATE_COLUMN = "alt_protein_synthesis_rate"
RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN = "relative_protein_synthesis_rate"
PROTEIN_ABUNDANCE_COLUMN = "protein_abundance"

LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS = "ln_compositional_regression_residual"
LN_TRANSLATION_EFFICIENCY_UNITS = "ln_translation_efficiency"
LOG2_TRANSLATION_EFFICIENCY_UNITS = "log2_translation_efficiency"
LINEAR_TRANSLATION_RATE_UNITS = "linear_translation_rate"
RELATIVE_TRANSLATION_WEIGHT_UNITS = "relative_translation_weight"
LINEAR_MEAN_RIBOSOME_LOAD_UNITS = "linear_mean_ribosome_load"

SUPPORTED_TRANSLATION_UNITS: frozenset[str] = frozenset({
    LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS,
    LN_TRANSLATION_EFFICIENCY_UNITS,
    LOG2_TRANSLATION_EFFICIENCY_UNITS,
    LINEAR_TRANSLATION_RATE_UNITS,
    RELATIVE_TRANSLATION_WEIGHT_UNITS,
})

ABUNDANCE_VOCABULARY_COLUMNS: tuple[str, ...] = (
    "tpm",
    "gene_tpm",
    "transcript_tpm",
    PEPTIDE_TPM_COLUMN,
    "alt_tpm",
    TRANSLATION_RATE_COLUMN,
    LOG2_TRANSLATION_EFFICIENCY_COLUMN,
    LN_TRANSLATION_EFFICIENCY_COLUMN,
    LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN,
    RELATIVE_TRANSLATION_WEIGHT_COLUMN,
    PROTEIN_SYNTHESIS_RATE_COLUMN,
    ALT_PROTEIN_SYNTHESIS_RATE_COLUMN,
    RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN,
    PROTEIN_ABUNDANCE_COLUMN,
)

NONCODING_TRANSCRIPT_BIOTYPES: frozenset[str] = frozenset({
    "retained_intron",
    "nonsense_mediated_decay",
    "non_stop_decay",
    "processed_transcript",
    "lncrna",
    "lincrna",
    "antisense",
    "sense_intronic",
    "sense_overlapping",
    "3prime_overlapping_ncrna",
    "processed_pseudogene",
    "unprocessed_pseudogene",
    "transcribed_unprocessed_pseudogene",
    "transcribed_processed_pseudogene",
    "unitary_pseudogene",
    "polymorphic_pseudogene",
    "pseudogene",
    "misc_rna",
    "mirna",
    "snrna",
    "snorna",
    "rrna",
    "sca_rna",
    "ribozyme",
    "s_rna",
    "vault_rna",
    "tec",
    "artifact",
})

UNIT_ALIASES: dict[str, str] = {
    "compositional_regression_residual": LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS,
    "ln_compositional_regression_residual": LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS,
    "ln_translation_efficiency": LN_TRANSLATION_EFFICIENCY_UNITS,
    "natural_log_translation_efficiency": LN_TRANSLATION_EFFICIENCY_UNITS,
    "log2_translation_efficiency": LOG2_TRANSLATION_EFFICIENCY_UNITS,
    "linear_translation_rate": LINEAR_TRANSLATION_RATE_UNITS,
    "linear_rate": LINEAR_TRANSLATION_RATE_UNITS,
    "relative_translation_weight": RELATIVE_TRANSLATION_WEIGHT_UNITS,
}

CANONICAL_COLUMN_TO_UNITS: dict[str, str] = {
    RELATIVE_TRANSLATION_WEIGHT_COLUMN: RELATIVE_TRANSLATION_WEIGHT_UNITS,
    LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN: LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS,
    LN_TRANSLATION_EFFICIENCY_COLUMN: LN_TRANSLATION_EFFICIENCY_UNITS,
    LOG2_TRANSLATION_EFFICIENCY_COLUMN: LOG2_TRANSLATION_EFFICIENCY_UNITS,
    TRANSLATION_RATE_COLUMN: LINEAR_TRANSLATION_RATE_UNITS,
}

TRANSCRIPT_ID_COLUMNS: tuple[str, ...] = (
    "transcript_id",
    "ensembl_transcript_id",
    "versioned_transcript_id",
    "target_id",
    "associated_transcript",
    "Name",
    "name",
    "isoform",
    "tx_id",
)

TPM_VALUE_COLUMNS: tuple[str, ...] = (
    "tpm",
    "TPM",
    "fl_tpm",
    "FL_TPM",
    "transcript_tpm",
    "value",
)

GENE_ID_COLUMNS: tuple[str, ...] = (
    "gene_name",
    "gene_symbol",
    "gene",
    "symbol",
    "gene_id",
    "Name",
)

GENE_TPM_COLUMNS: tuple[str, ...] = (
    "gene_tpm",
    "tpm",
    "TPM",
    "value",
)

TRANSLATION_COLUMN_CANDIDATES: dict[str, tuple[str, ...]] = {
    LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS: (
        "ln_translation_efficiency_residual",
        "mean_ln_translation_efficiency_residual",
        "translation_efficiency_residual",
        "mean_translation_efficiency_residual",
        "mean_predicted_te",
        "mean_te",
    ),
    LN_TRANSLATION_EFFICIENCY_UNITS: (
        "ln_translation_efficiency",
        "natural_log_translation_efficiency",
        "translation_efficiency",
    ),
    LOG2_TRANSLATION_EFFICIENCY_UNITS: (
        "log2_translation_efficiency",
        "translation_efficiency",
        "predicted_te",
        "mean_predicted_te",
    ),
    LINEAR_TRANSLATION_RATE_UNITS: (
        "translation_rate",
        "ribo_seq_rate",
        "rpf_per_rna",
    ),
    RELATIVE_TRANSLATION_WEIGHT_UNITS: (
        "relative_translation_weight",
    ),
}

ENSEMBL_VERSION_RE = re.compile(r"^(ENS[A-Z]*[GTPE]\d+)\.(\d+)(_PAR_Y)?$")
MRL_COLUMN_NAMES: frozenset[str] = frozenset({
    "linear_mean_ribosome_load",
    "mean_ribosome_load",
    "mrl",
})


@dataclass(frozen=True)
class TranscriptRecord:
    """Metadata and optional coding protein sequence for one reference transcript."""

    transcript_id: str
    gene: str
    biotype: str = "protein_coding"
    protein_sequence: str = ""
    is_coding: bool = True
    transcript_version: str | None = None
    ensembl_release: int | None = None


@dataclass(frozen=True)
class TranscriptAbundanceTable:
    """Transcript-level mRNA TPM table from one RNA modality or blended modalities."""

    transcript_tpm: dict[str, float | None]
    name: str = "rna"
    modality: str = "rna"
    weight: float = 1.0
    ensembl_release: int | None = None
    transcript_versions: dict[str, str] = field(default_factory=dict)


@dataclass(frozen=True)
class TranslationEfficiencyTable:
    """Per-transcript translation efficiency, residual, linear rate, or relative weight table."""

    values: dict[str, float | None]
    units: str
    name: str = "translation"
    ensembl_release: int | None = None
    transcript_versions: dict[str, str] = field(default_factory=dict)
    unavailable_reasons: dict[str, str] = field(default_factory=dict)


@dataclass(frozen=True)
class AbundanceAuditRecord:
    """Explicit QC audit record emitted when transcript/gene abundance checks trigger."""

    peptide: str
    genes: tuple[str, ...]
    flag: str
    gene_tpm: float
    coding_transcript_tpm: float
    total_transcript_tpm: float
    used_gene_tpm_fallback: bool
    details: str


@dataclass(frozen=True)
class PeptideAbundance:
    """Peptide-level coding-transcript mRNA abundance and nascent protein synthesis rate."""

    peptide: str
    tpm: float
    peptide_tpm: float
    coding_isoform_frac: float
    n_encoding_genes: int
    n_encoding_txs: int
    n_expressed_txs: int
    encoding_genes: tuple[str, ...]
    encoding_txs: tuple[str, ...]
    translation_units: str | None = None
    translation_score: float = math.nan
    translation_multiplier: float = math.nan
    synthesis_rate: float = math.nan
    alt_tpm: float = math.nan
    alt_protein_synthesis_rate: float = math.nan
    protein_abundance: float = math.nan
    n_translation_matched_txs: int = 0
    n_translation_missing_txs: int = 0
    flags: tuple[str, ...] = ()

    def to_score_dict(self, *, include_protein_abundance: bool = False) -> dict[str, Any]:
        """Serialize abundance fields into canonical cross-repo column names.

        Parameters
        ----------
        include_protein_abundance : bool, default False
            Include ``protein_abundance`` even when ``NaN`` (used when a
            steady-state proteomics table was supplied so missing entries remain
            explicitly ``NaN`` rather than omitted or zeroed).

        Returns
        -------
        dict[str, Any]
            Mapping of canonical column names to scalar values.
        """
        out: dict[str, Any] = {
            "tpm": self.tpm,
            PEPTIDE_TPM_COLUMN: self.peptide_tpm,
            "coding_isoform_frac": self.coding_isoform_frac,
            "n_encoding_genes": self.n_encoding_genes,
            "n_encoding_txs": self.n_encoding_txs,
        }
        units = self.translation_units
        if units in (LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS, RELATIVE_TRANSLATION_WEIGHT_UNITS):
            out[LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN] = self.translation_score
            out[RELATIVE_TRANSLATION_WEIGHT_COLUMN] = self.translation_multiplier
            out[RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN] = self.synthesis_rate
        elif units == LN_TRANSLATION_EFFICIENCY_UNITS:
            out[LN_TRANSLATION_EFFICIENCY_COLUMN] = self.translation_score
            out[TRANSLATION_RATE_COLUMN] = self.translation_multiplier
            out[PROTEIN_SYNTHESIS_RATE_COLUMN] = self.synthesis_rate
        elif units == LOG2_TRANSLATION_EFFICIENCY_UNITS:
            out[LOG2_TRANSLATION_EFFICIENCY_COLUMN] = self.translation_score
            out[TRANSLATION_RATE_COLUMN] = self.translation_multiplier
            out[PROTEIN_SYNTHESIS_RATE_COLUMN] = self.synthesis_rate
        elif units == LINEAR_TRANSLATION_RATE_UNITS:
            out[TRANSLATION_RATE_COLUMN] = self.translation_multiplier
            out[PROTEIN_SYNTHESIS_RATE_COLUMN] = self.synthesis_rate

        if not math.isnan(self.alt_tpm):
            out["alt_tpm"] = self.alt_tpm
            out[ALT_PROTEIN_SYNTHESIS_RATE_COLUMN] = self.alt_protein_synthesis_rate

        if include_protein_abundance or not math.isnan(self.protein_abundance):
            out[PROTEIN_ABUNDANCE_COLUMN] = self.protein_abundance

        if self.flags:
            out["abundance_flags"] = ";".join(self.flags)
        return out


def _clean_optional_str(value: Any) -> str:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return ""
    text = str(value).strip()
    if text.lower() in ("", "na", "n/a", "nan", "none", "null"):
        return ""
    return text


def normalize_transcript_id(
    transcript_id: Any,
    *,
    explicit_version: Any = None,
) -> tuple[str, str | None]:
    """Normalize a transcript identifier, stripping Ensembl ``.version`` while preserving ``_PAR_Y``.

    Parameters
    ----------
    transcript_id : Any
        Raw transcript identifier (e.g. ``"ENST00000367770.8"``,
        ``"ENST00000381657.7_PAR_Y"``, or non-Ensembl ID).
    explicit_version : Any, optional
        Separate version string or integer; raises ``ValueError`` if it conflicts
        with an embedded ``.version`` suffix.

    Returns
    -------
    tuple[str, str | None]
        ``(stable_transcript_id, version_or_none)``.
    """
    if transcript_id is None or (isinstance(transcript_id, float) and math.isnan(transcript_id)):
        return "", None
    text = str(transcript_id).strip()
    if not text or text.lower() in ("na", "nan", "none", "null", "novel", "."):
        return "", None

    upper = text.upper()
    embedded_version: str | None = None
    if upper.startswith("ENS"):
        match = ENSEMBL_VERSION_RE.match(upper)
        if match is not None:
            stable = match.group(1) + (match.group(3) or "")
            embedded_version = match.group(2)
        else:
            stable = upper
    else:
        stable = text

    clean_explicit: str | None = None
    if explicit_version is not None and not (
        isinstance(explicit_version, float) and math.isnan(explicit_version)
    ):
        if isinstance(explicit_version, bool):
            raise ValueError(f"transcript_version must be an int or string, got {explicit_version!r}")
        if isinstance(explicit_version, int):
            clean_explicit = str(explicit_version)
        elif isinstance(explicit_version, float):
            if not math.isfinite(explicit_version) or not explicit_version.is_integer():
                raise ValueError(f"transcript_version must be an int or string, got {explicit_version!r}")
            clean_explicit = str(int(explicit_version))
        else:
            ev_txt = str(explicit_version).strip()
            if ev_txt and ev_txt.lower() not in ("na", "nan", "none"):
                clean_explicit = ev_txt

    if embedded_version is not None and clean_explicit is not None and embedded_version != clean_explicit:
        raise ValueError(
            f"Conflicting transcript version for {transcript_id!r}: "
            f"ID has .{embedded_version} while explicit version is {clean_explicit!r}."
        )
    return stable, clean_explicit if clean_explicit is not None else embedded_version


def is_coding_biotype(biotype: str | None, *, is_coding: bool | None = None) -> bool:
    """Return True when a transcript is protein-coding (excluding retained-intron, NMD, non-coding).

    Parameters
    ----------
    biotype : str or None
        Ensembl/GENCODE transcript biotype label (e.g. ``"protein_coding"``,
        ``"retained_intron"``, ``"nonsense_mediated_decay"``).
    is_coding : bool, optional
        Explicit coding flag taking precedence when provided.

    Returns
    -------
    bool
        ``True`` if protein-coding, ``False`` if non-coding / retained-intron / NMD.
    """
    if is_coding is not None:
        return bool(is_coding)
    if biotype is None:
        return True
    cleaned = str(biotype).strip().lower()
    if not cleaned:
        return True
    return cleaned not in NONCODING_TRANSCRIPT_BIOTYPES


def normalize_translation_units(units: str) -> str:
    """Validate and canonicalize a translation efficiency / rate scale identifier.

    Rejects ``linear_mean_ribosome_load`` / ``mean_ribosome_load`` loudly so
    linear ribosome-per-mRNA measurements are never exponentiated as log
    translation efficiencies.

    Parameters
    ----------
    units : str
        Scale string (e.g. ``"ln_compositional_regression_residual"``,
        ``"ln_translation_efficiency"``, ``"log2_translation_efficiency"``,
        ``"linear_translation_rate"``, ``"relative_translation_weight"``).

    Returns
    -------
    str
        Canonical units identifier.
    """
    if not isinstance(units, str) or not units.strip():
        raise ValueError(f"Unsupported translation units {units!r}.")
    cleaned = units.strip()
    if cleaned in (LINEAR_MEAN_RIBOSOME_LOAD_UNITS, "mean_ribosome_load"):
        raise ValueError(
            f"Unsupported translation units {cleaned!r}: Mean Ribosome Load "
            "(linear ribosomes per mRNA, e.g. Optimus 5-Prime, FramePool, or UTR-LM MRL) "
            "is already on a linear scale and must not be exponentiated as a log "
            "translation efficiency."
        )
    canonical = UNIT_ALIASES.get(cleaned)
    if canonical is None:
        raise ValueError(
            f"Unsupported translation units {units!r}; supported: {sorted(SUPPORTED_TRANSLATION_UNITS)}."
        )
    return canonical


def parse_optional_float(value: Any, *, field_name: str, nonnegative: bool = False) -> float | None:
    """Parse a finite float or return ``None`` for missing/blank/NaN entries.

    Parameters
    ----------
    value : Any
        Scalar value from a TSV/CSV/DataFrame/mapping.
    field_name : str
        Field name for error reporting.
    nonnegative : bool, default False
        When ``True``, reject negative values.

    Returns
    -------
    float or None
        Parsed finite float, or ``None`` when missing/NaN.
    """
    if value is None:
        return None
    if isinstance(value, bool):
        raise ValueError(f"{field_name} must be a finite number or NaN/None, got {value!r}")
    if isinstance(value, Real):
        num = float(value)
        if math.isnan(num):
            return None
        if not math.isfinite(num):
            raise ValueError(f"{field_name} must be finite, got {value!r}")
        if nonnegative and num < 0.0:
            raise ValueError(f"{field_name} must be non-negative, got {value!r}")
        return num
    text = str(value).strip()
    if not text or text.lower() in ("na", "nan", "none", "null", "."):
        return None
    try:
        num = float(text)
    except ValueError as exc:
        raise ValueError(f"{field_name} must be numeric, got {value!r}") from exc
    if math.isnan(num):
        return None
    if not math.isfinite(num):
        raise ValueError(f"{field_name} must be finite, got {value!r}")
    if nonnegative and num < 0.0:
        raise ValueError(f"{field_name} must be non-negative, got {value!r}")
    return num


def read_tabular_records(
    source: str | Path | Any,
) -> tuple[list[str], list[dict[str, Any]], dict[str, Any]]:
    """Read tabular rows from a TSV/CSV/gz/Parquet file, pandas DataFrame, or orfdata table.

    Parameters
    ----------
    source : path-like, pandas.DataFrame, or table object with ``.frame``
        Tabular source to read.

    Returns
    -------
    tuple[list[str], list[dict[str, Any]], dict[str, Any]]
        ``(columns, rows, attrs)`` where ``attrs`` carries any table metadata
        such as ``units`` or ``ensembl_release``.
    """
    attrs: dict[str, Any] = {}
    obj: Any = source
    if hasattr(obj, "frame") and hasattr(obj.frame, "columns"):
        for key in ("units", "translation_score_units", "ensembl_release", "species", "assembly"):
            val = getattr(obj, key, None)
            if val is not None:
                attrs[key] = val
        obj = obj.frame

    if hasattr(obj, "columns") and hasattr(obj, "to_dict"):
        frame_attrs = getattr(obj, "attrs", None)
        if isinstance(frame_attrs, Mapping):
            for key, val in frame_attrs.items():
                if val is not None:
                    attrs.setdefault(str(key), val)
        raw_cols: Any = getattr(obj, "columns")
        to_dict_fn: Any = getattr(obj, "to_dict")
        cols = [str(c) for c in raw_cols]
        rows = to_dict_fn(orient="records")
        return cols, rows, attrs

    path = Path(source)
    suffixes = [s.lower() for s in path.suffixes]
    if ".parquet" in suffixes or ".pq" in suffixes:
        pd = importlib.import_module("pandas")
        df = pd.read_parquet(path)
        return read_tabular_records(df)

    opener = gzip.open if suffixes and suffixes[-1] == ".gz" else open
    delim = "," if ".csv" in suffixes else "\t"
    with opener(path, "rt", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter=delim)
        cols = list(reader.fieldnames or ())
        rows = [dict(r) for r in reader]
    return cols, rows, attrs


def extract_ensembl_release(
    columns: Sequence[str],
    rows: Sequence[Mapping[str, Any]],
    attrs: Mapping[str, Any],
    *,
    label: str,
) -> int | None:
    """Extract a single stated Ensembl release integer from table metadata or ``ensembl_release`` column."""
    found: set[int] = set()
    if attrs.get("ensembl_release") is not None:
        val = parse_optional_float(attrs["ensembl_release"], field_name=f"{label}.ensembl_release", nonnegative=True)
        if val is not None:
            found.add(int(val))
    if "ensembl_release" in columns:
        for row in rows:
            val = parse_optional_float(row.get("ensembl_release"), field_name=f"{label}.ensembl_release", nonnegative=True)
            if val is not None:
                found.add(int(val))
    if len(found) > 1:
        raise ValueError(f"{label} declares multiple conflicting Ensembl releases: {sorted(found)}")
    return next(iter(found)) if found else None


def resolve_column_name(
    columns: Sequence[str],
    explicit: str | None,
    candidates: Sequence[str],
    *,
    label: str,
    required: bool = True,
) -> str | None:
    """Resolve an explicit or candidate column name (exact first, then case-insensitive).

    Parameters
    ----------
    columns : sequence of str
        Available column names.
    explicit : str or None
        Caller-specified column name override.
    candidates : sequence of str
        Ordered candidate column names.
    label : str
        Human-readable label for error messages.
    required : bool, default True
        Raise ``ValueError`` if no matching column is found.

    Returns
    -------
    str or None
        Matched column name, or ``None`` when optional and absent.
    """
    if explicit is not None:
        if explicit not in columns:
            raise ValueError(f"{label} column {explicit!r} not found; available: {sorted(columns)}")
        return explicit
    col_set = set(columns)
    for cand in candidates:
        if cand in col_set:
            return cand
    lower_map = {c.lower(): c for c in columns}
    for cand in candidates:
        hit = lower_map.get(cand.lower())
        if hit is not None:
            return hit
    if required:
        raise ValueError(
            f"Could not locate {label} column (tried {tuple(candidates)}); available: {sorted(columns)}"
        )
    return None


def validate_transcript_version_agreement(
    version_maps: Sequence[tuple[str, Mapping[str, str]]],
) -> None:
    """Reject conflicting transcript ``.version`` annotations across inputs before joining.

    Parameters
    ----------
    version_maps : sequence of (label, {transcript_id: version})
        Version maps collected from each input source.
    """
    for idx, (label_a, map_a) in enumerate(version_maps):
        if not map_a:
            continue
        for label_b, map_b in version_maps[idx + 1 :]:
            if not map_b:
                continue
            shared = set(map_a) & set(map_b)
            for tid in sorted(shared):
                if map_a[tid] != map_b[tid]:
                    raise ValueError(
                        f"Transcript version mismatch for {tid!r}: "
                        f"{label_a} has version {map_a[tid]!r} while {label_b} has version {map_b[tid]!r}."
                    )


@dataclass
class TranscriptIndex:
    """Reference index mapping coding and non-coding transcripts to genes and protein ORFs."""

    transcripts: dict[str, TranscriptRecord]
    coding_transcripts: dict[str, TranscriptRecord]
    transcripts_by_gene: dict[str, tuple[str, ...]]
    coding_transcripts_by_gene: dict[str, tuple[str, ...]]
    ensembl_release: int | None = None
    explicit_peptide_transcripts: dict[str, tuple[str, ...]] = field(default_factory=dict)

    @classmethod
    def from_records(
        cls,
        records: Iterable[TranscriptRecord],
        *,
        ensembl_release: int | None = None,
    ) -> TranscriptIndex:
        """Build a ``TranscriptIndex`` from ``TranscriptRecord`` entries."""
        all_tx: dict[str, TranscriptRecord] = {}
        coding_tx: dict[str, TranscriptRecord] = {}
        by_gene: dict[str, list[str]] = defaultdict(list)
        coding_by_gene: dict[str, list[str]] = defaultdict(list)
        releases: set[int] = set()
        if ensembl_release is not None:
            releases.add(int(ensembl_release))

        for rec in records:
            tid, ver = normalize_transcript_id(rec.transcript_id, explicit_version=rec.transcript_version)
            if not tid:
                continue
            if tid in all_tx:
                # Preserve first-seen precedence across multi-release PyEnsembl loads
                # (newest release first) so older releases never overwrite newer ones
                # or leave coding_tx / transcripts_by_gene inconsistent.
                continue
            if rec.ensembl_release is not None:
                releases.add(int(rec.ensembl_release))
            coding = is_coding_biotype(rec.biotype, is_coding=rec.is_coding if not rec.is_coding else None)
            clean_seq = rec.protein_sequence.strip().upper().rstrip("*")
            norm_rec = TranscriptRecord(
                transcript_id=tid,
                gene=rec.gene.strip(),
                biotype=rec.biotype.strip() or "protein_coding",
                protein_sequence=clean_seq if coding else "",
                is_coding=coding,
                transcript_version=ver,
                ensembl_release=rec.ensembl_release if rec.ensembl_release is not None else ensembl_release,
            )
            all_tx[tid] = norm_rec
            if norm_rec.gene:
                if tid not in by_gene[norm_rec.gene]:
                    by_gene[norm_rec.gene].append(tid)
            if coding:
                coding_tx[tid] = norm_rec
                if norm_rec.gene and tid not in coding_by_gene[norm_rec.gene]:
                    coding_by_gene[norm_rec.gene].append(tid)

        resolved_release = next(iter(releases)) if len(releases) == 1 else ensembl_release
        return cls(
            transcripts=all_tx,
            coding_transcripts=coding_tx,
            transcripts_by_gene={g: tuple(tids) for g, tids in by_gene.items()},
            coding_transcripts_by_gene={g: tuple(tids) for g, tids in coding_by_gene.items()},
            ensembl_release=resolved_release,
        )

    @classmethod
    def from_peptide_transcript_map(
        cls,
        peptide_to_transcripts: Mapping[str, Iterable[str]],
        *,
        transcript_to_gene: Mapping[str, str] | None = None,
        transcript_biotypes: Mapping[str, str] | None = None,
        extra_transcripts: Iterable[TranscriptRecord] = (),
        ensembl_release: int | None = None,
    ) -> TranscriptIndex:
        """Build a lightweight ``TranscriptIndex`` directly from ``{peptide: [transcript_ids]}``."""
        records: list[TranscriptRecord] = list(extra_transcripts)
        seen_tids = {normalize_transcript_id(r.transcript_id)[0] for r in records}
        tx_gene = {normalize_transcript_id(k)[0]: v for k, v in (transcript_to_gene or {}).items()}
        tx_bio = {normalize_transcript_id(k)[0]: v for k, v in (transcript_biotypes or {}).items()}

        explicit_map: dict[str, tuple[str, ...]] = {}
        for raw_pep, raw_tids in peptide_to_transcripts.items():
            pep = str(raw_pep).strip().upper()
            if not pep:
                continue
            coding_list: list[str] = []
            for raw_tid in raw_tids:
                tid, ver = normalize_transcript_id(raw_tid)
                if not tid:
                    continue
                biotype = tx_bio.get(tid, "protein_coding")
                coding = is_coding_biotype(biotype)
                if tid not in seen_tids:
                    seen_tids.add(tid)
                    records.append(
                        TranscriptRecord(
                            transcript_id=tid,
                            gene=tx_gene.get(tid, ""),
                            biotype=biotype,
                            is_coding=coding,
                            transcript_version=ver,
                            ensembl_release=ensembl_release,
                        )
                    )
                if coding and tid not in coding_list:
                    coding_list.append(tid)
            explicit_map[pep] = tuple(coding_list)

        for tid, gene in tx_gene.items():
            if tid and tid not in seen_tids:
                seen_tids.add(tid)
                biotype = tx_bio.get(tid, "protein_coding")
                records.append(
                    TranscriptRecord(
                        transcript_id=tid,
                        gene=gene,
                        biotype=biotype,
                        is_coding=is_coding_biotype(biotype),
                        ensembl_release=ensembl_release,
                    )
                )

        index = cls.from_records(records, ensembl_release=ensembl_release)
        index.explicit_peptide_transcripts = explicit_map
        return index

    @classmethod
    def from_fasta_and_metadata(
        cls,
        fasta_path: str | Path | None = None,
        metadata_tsv: str | Path | None = None,
        *,
        ensembl_release: int | None = None,
    ) -> TranscriptIndex:
        """Build a ``TranscriptIndex`` from an Ensembl-style protein FASTA and/or metadata TSV.

        FASTA headers may contain ``transcript:ENST...``, ``gene_symbol:SYMBOL``
        (or ``gene:SYMBOL``), and ``transcript_biotype:...``. An optional metadata
        TSV (columns ``transcript_id``, ``gene``/``gene_name``, ``biotype``) may
        include non-coding, retained-intron, and NMD transcripts for exact
        ``coding_isoform_frac`` calculation.
        """
        meta_by_tid: dict[str, tuple[str, str, str | None]] = {}
        if metadata_tsv is not None:
            cols, rows, _ = read_tabular_records(metadata_tsv)
            tid_col = resolve_column_name(cols, None, TRANSCRIPT_ID_COLUMNS, label="transcript_id")
            gene_col = resolve_column_name(cols, None, GENE_ID_COLUMNS, label="gene", required=False)
            bio_col = resolve_column_name(
                cols, None, ("transcript_biotype", "biotype", "tx_biotype"), label="biotype", required=False
            )
            assert tid_col is not None
            for row in rows:
                tid, ver = normalize_transcript_id(row.get(tid_col))
                if not tid:
                    continue
                gene = _clean_optional_str(row.get(gene_col)) if gene_col else ""
                bio = _clean_optional_str(row.get(bio_col)) or "protein_coding" if bio_col else "protein_coding"
                meta_by_tid[tid] = (gene, bio, ver)

        records: list[TranscriptRecord] = []
        seen_tids: set[str] = set()
        if fasta_path is not None:
            path = Path(fasta_path)
            opener = gzip.open if path.suffix.lower() == ".gz" else open
            cur_hdr: str | None = None
            chunks: list[str] = []

            def flush(hdr: str, seq: str) -> None:
                tokens = hdr.split()
                kv: dict[str, str] = {}
                for tok in tokens[1:]:
                    if ":" in tok:
                        k, v = tok.split(":", 1)
                        kv[k.lower()] = v
                    elif "=" in tok:
                        k, v = tok.split("=", 1)
                        kv[k.lower()] = v
                raw_tid = kv.get("transcript") or kv.get("transcript_id") or tokens[0]
                tid, ver = normalize_transcript_id(raw_tid)
                if not tid:
                    return
                meta_gene, meta_bio, meta_ver = meta_by_tid.get(tid, ("", "protein_coding", None))
                gene = kv.get("gene_symbol") or kv.get("gn") or kv.get("gene") or meta_gene
                biotype = kv.get("transcript_biotype") or kv.get("biotype") or meta_bio or "protein_coding"
                seen_tids.add(tid)
                records.append(
                    TranscriptRecord(
                        transcript_id=tid,
                        gene=gene,
                        biotype=biotype,
                        protein_sequence=seq,
                        is_coding=is_coding_biotype(biotype),
                        transcript_version=ver or meta_ver,
                        ensembl_release=ensembl_release,
                    )
                )

            with opener(path, "rt", encoding="utf-8") as handle:
                for raw_line in handle:
                    line = raw_line.strip()
                    if not line:
                        continue
                    if line.startswith(">"):
                        if cur_hdr is not None:
                            flush(cur_hdr, "".join(chunks))
                        cur_hdr = line[1:].strip()
                        chunks = []
                    else:
                        chunks.append(line)
                if cur_hdr is not None:
                    flush(cur_hdr, "".join(chunks))

        for tid, (gene, bio, ver) in meta_by_tid.items():
            if tid not in seen_tids:
                records.append(
                    TranscriptRecord(
                        transcript_id=tid,
                        gene=gene,
                        biotype=bio,
                        protein_sequence="",
                        is_coding=is_coding_biotype(bio),
                        transcript_version=ver,
                        ensembl_release=ensembl_release,
                    )
                )
        return cls.from_records(records, ensembl_release=ensembl_release)

    @classmethod
    def from_pyensembl(
        cls,
        releases: Sequence[int] = (115,),
        *,
        species: str = "homo_sapiens",
    ) -> TranscriptIndex:
        """Load coding and non-coding transcripts with protein ORFs from local PyEnsembl release(s)."""
        pyensembl = importlib.import_module("pyensembl")
        records: list[TranscriptRecord] = []
        loaded_releases: list[int] = []

        for rel in releases:
            genome = pyensembl.EnsemblRelease(int(rel), species=species)
            if genome.db is None:
                continue
            loaded_releases.append(int(rel))
            pdict_unver = {
                k.split(".")[0]: v.rstrip("*")
                for k, v in genome.protein_sequences.fasta_dictionary.items()
                if v
            }
            tx_to_prot: dict[str, str] = {}
            for tx_id, prot_id in genome.db.connection.execute(
                "SELECT DISTINCT transcript_id, protein_id FROM CDS WHERE protein_id IS NOT NULL"
            ).fetchall():
                tid_clean, _ = normalize_transcript_id(tx_id)
                ensp = str(prot_id).split(".")[0]
                seq = pdict_unver.get(ensp, "")
                if tid_clean and seq:
                    tx_to_prot[tid_clean] = seq

            for tx_id, gene_name, biotype in genome.db.connection.execute(
                "SELECT DISTINCT transcript_id, gene_name, biotype FROM transcript"
            ).fetchall():
                tid_clean, ver = normalize_transcript_id(tx_id)
                if not tid_clean:
                    continue
                bt = str(biotype or "protein_coding")
                seq = tx_to_prot.get(tid_clean, "")
                coding = is_coding_biotype(bt) and bool(seq)
                records.append(
                    TranscriptRecord(
                        transcript_id=tid_clean,
                        gene=str(gene_name or ""),
                        biotype=bt,
                        protein_sequence=seq,
                        is_coding=coding,
                        transcript_version=ver,
                        ensembl_release=int(rel),
                    )
                )

        resolved_rel = loaded_releases[0] if len(loaded_releases) == 1 else None
        return cls.from_records(records, ensembl_release=resolved_rel)

    @property
    def transcript_versions(self) -> dict[str, str]:
        """Return stated transcript versions indexed by normalized transcript ID."""
        return {
            tid: rec.transcript_version
            for tid, rec in self.transcripts.items()
            if rec.transcript_version is not None
        }

    def find_encoding_coding_transcripts(self, peptides: Sequence[str]) -> dict[str, tuple[str, ...]]:
        """Map each peptide to all encoding protein-coding transcript IDs across isoforms and paralogs.

        Parameters
        ----------
        peptides : sequence of str
            Target amino-acid peptide sequences.

        Returns
        -------
        dict[str, tuple[str, ...]]
            Mapping ``peptide -> tuple of encoding coding transcript IDs`` (sorted, deduplicated).
        """
        matched: dict[str, set[str]] = defaultdict(set)
        to_scan: list[str] = []
        for raw_pep in dict.fromkeys(peptides):
            pep = raw_pep.strip().upper()
            if not pep:
                continue
            if pep in self.explicit_peptide_transcripts:
                matched[pep].update(self.explicit_peptide_transcripts[pep])
            else:
                to_scan.append(pep)

        labeled_orfs = [
            (tid, rec.protein_sequence)
            for tid, rec in self.coding_transcripts.items()
            if rec.protein_sequence
        ]
        if to_scan and labeled_orfs:
            ac: Any | None
            try:
                ac = importlib.import_module("ahocorasick")
            except ImportError:
                ac = None

            if ac is not None:
                automaton = ac.Automaton()
                for pep in to_scan:
                    automaton.add_word(pep, pep)
                automaton.make_automaton()
                for tid, seq in labeled_orfs:
                    for _, pep in automaton.iter(seq):
                        matched[pep].add(tid)
            else:
                min_len = min(len(p) for p in to_scan)
                by_prefix: dict[str, list[str]] = defaultdict(list)
                for pep in to_scan:
                    by_prefix[pep[:min_len]].append(pep)
                for tid, seq in labeled_orfs:
                    limit = len(seq) - min_len + 1
                    if limit <= 0:
                        continue
                    for idx in range(limit):
                        cands = by_prefix.get(seq[idx : idx + min_len])
                        if cands is None:
                            continue
                        for pep in cands:
                            if seq.startswith(pep, idx):
                                matched[pep].add(tid)

        return {pep: tuple(sorted(tids)) for pep, tids in matched.items() if tids}


def load_transcript_tpm(
    source: str | Path | Mapping[str, Any] | TranscriptAbundanceTable | Any,
    *,
    name: str | None = None,
    modality: str = "rna",
    weight: float = 1.0,
    transcript_id_col: str | None = None,
    tpm_col: str | None = None,
    ensembl_release: int | None = None,
) -> TranscriptAbundanceTable:
    """Load transcript-level TPM from kallisto, Salmon, PacBio pigeon/Kinnex, TSV/CSV/Parquet, or dict.

    Parameters
    ----------
    source : path-like, mapping, DataFrame, or TranscriptAbundanceTable
        Input transcript TPM source.
    name : str, optional
        Human-readable label for provenance.
    modality : str, default "rna"
        Sequencing modality label (e.g. ``"short_read"``, ``"long_read"``).
    weight : float, default 1.0
        Positive weight used when blending multiple modalities.
    transcript_id_col, tpm_col : str, optional
        Explicit column overrides.
    ensembl_release : int, optional
        Optional stated Ensembl release for mismatch validation.

    Returns
    -------
    TranscriptAbundanceTable
        Normalized transcript TPM table with preserved transcript versions.
    """
    if isinstance(source, TranscriptAbundanceTable):
        return source
    if weight <= 0.0 or not math.isfinite(weight):
        raise ValueError(f"weight must be a positive finite number, got {weight!r}")

    out: dict[str, float | None] = {}
    versions: dict[str, str] = {}
    resolved_release = ensembl_release

    if isinstance(source, Mapping):
        for raw_tid, raw_val in source.items():
            tid, ver = normalize_transcript_id(raw_tid)
            if not tid:
                continue
            if ver is not None:
                prev_v = versions.get(tid)
                if prev_v is not None and prev_v != ver:
                    raise ValueError(f"Conflicting transcript versions for {tid!r}: {prev_v!r} vs {ver!r}")
                versions[tid] = ver
            val = parse_optional_float(raw_val, field_name=f"transcript_tpm[{raw_tid}]", nonnegative=True)
            out[tid] = val
        return TranscriptAbundanceTable(
            transcript_tpm=out,
            name=name or modality,
            modality=modality,
            weight=float(weight),
            ensembl_release=resolved_release,
            transcript_versions=versions,
        )

    cols, rows, attrs = read_tabular_records(source)
    if resolved_release is None:
        resolved_release = extract_ensembl_release(cols, rows, attrs, label="transcript_tpm")
    tid_col = resolve_column_name(cols, transcript_id_col, TRANSCRIPT_ID_COLUMNS, label="transcript_id")
    val_col = resolve_column_name(cols, tpm_col, TPM_VALUE_COLUMNS, label="transcript_tpm")
    ver_col = "transcript_version" if "transcript_version" in cols else None
    assert tid_col is not None and val_col is not None

    for row in rows:
        tid, ver = normalize_transcript_id(row.get(tid_col), explicit_version=row.get(ver_col) if ver_col else None)
        if not tid:
            continue
        if ver is not None:
            prev_v = versions.get(tid)
            if prev_v is not None and prev_v != ver:
                raise ValueError(f"Conflicting transcript versions for {tid!r}: {prev_v!r} vs {ver!r}")
            versions[tid] = ver
        val = parse_optional_float(row.get(val_col), field_name=f"{val_col}[{tid}]", nonnegative=True)
        if tid in out:
            prev = out[tid]
            if prev is not None and val is not None:
                # Pigeon / Kinnex tables can have multiple full-length isoforms assigned to the same ENST.
                out[tid] = prev + val
            elif prev is None and val is not None:
                out[tid] = val
        else:
            out[tid] = val

    resolved_name = name or (Path(source).stem if isinstance(source, (str, Path)) else modality)
    return TranscriptAbundanceTable(
        transcript_tpm=out,
        name=resolved_name,
        modality=modality,
        weight=float(weight),
        ensembl_release=resolved_release,
        transcript_versions=versions,
    )


def load_gene_tpm(
    source: str | Path | Mapping[str, Any] | Any,
    *,
    gene_col: str | None = None,
    tpm_col: str | None = None,
) -> dict[str, float]:
    """Load bulk gene-level TPM from a mapping, DataFrame, or TSV/CSV/Parquet file.

    Parameters
    ----------
    source : path-like, mapping, or DataFrame
        Gene-level expression source.
    gene_col, tpm_col : str, optional
        Explicit column overrides.

    Returns
    -------
    dict[str, float]
        Mapping ``gene_symbol -> non-negative bulk TPM``.
    """
    out: dict[str, float] = {}
    if isinstance(source, Mapping):
        for raw_gene, raw_val in source.items():
            gene = str(raw_gene).strip()
            if not gene:
                continue
            val = parse_optional_float(raw_val, field_name=f"gene_tpm[{gene}]", nonnegative=True)
            if val is not None:
                out[gene] = val
        return out

    cols, rows, _ = read_tabular_records(source)
    g_col = resolve_column_name(cols, gene_col, GENE_ID_COLUMNS, label="gene")
    v_col = resolve_column_name(cols, tpm_col, GENE_TPM_COLUMNS, label="gene_tpm")
    assert g_col is not None and v_col is not None
    for row in rows:
        gene = _clean_optional_str(row.get(g_col))
        if not gene:
            continue
        val = parse_optional_float(row.get(v_col), field_name=f"gene_tpm[{gene}]", nonnegative=True)
        if val is not None:
            out[gene] = out.get(gene, 0.0) + val
    return out


def infer_translation_units_from_columns(
    columns: Sequence[str],
    *,
    value_col: str | None = None,
) -> str | None:
    """Infer canonical translation scale from column headers, rejecting Mean Ribosome Load."""
    if value_col is not None:
        if value_col.lower() in MRL_COLUMN_NAMES:
            normalize_translation_units(LINEAR_MEAN_RIBOSOME_LOAD_UNITS)
        return CANONICAL_COLUMN_TO_UNITS.get(value_col)

    present = [c for c in CANONICAL_COLUMN_TO_UNITS if c in columns]
    if not present:
        if any(c.lower() in MRL_COLUMN_NAMES for c in columns):
            normalize_translation_units(LINEAR_MEAN_RIBOSOME_LOAD_UNITS)
        return None
    if len(present) == 1:
        return CANONICAL_COLUMN_TO_UNITS[present[0]]
    if set(present) == {RELATIVE_TRANSLATION_WEIGHT_COLUMN, LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN}:
        return LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS
    raise ValueError(
        f"Translation table contains multiple canonical columns ({present}) without explicit units; "
        "pass units=... or value_col=... to disambiguate."
    )


def load_translation_efficiency_table(
    source: str | Path | Mapping[str, Any] | TranslationEfficiencyTable | Any,
    *,
    units: str | None = None,
    transcript_id_col: str | None = None,
    value_col: str | None = None,
    name: str | None = None,
    ensembl_release: int | None = None,
) -> TranslationEfficiencyTable:
    """Load per-transcript translation efficiency, residual, linear rate, or relative weight table.

    Parameters
    ----------
    source : path-like, mapping, DataFrame, orfdata TranslationTable, or TranslationEfficiencyTable
        Per-transcript translation input. Bare mappings require explicit ``units``.
    units : str, optional
        Explicit translation scale. Rejects ``linear_mean_ribosome_load`` loudly.
    transcript_id_col, value_col : str, optional
        Explicit column name overrides.
    name : str, optional
        Human-readable label for provenance.
    ensembl_release : int, optional
        Optional stated Ensembl release for mismatch validation.

    Returns
    -------
    TranslationEfficiencyTable
        Normalized translation table preserving missing ``None`` entries and versions.
    """
    if isinstance(source, TranslationEfficiencyTable):
        if units is not None:
            requested = normalize_translation_units(units)
            if requested != source.units:
                raise ValueError(
                    f"Conflicting translation units: table has {source.units!r} while {requested!r} was requested."
                )
        return source

    requested_units = normalize_translation_units(units) if units is not None else None
    values: dict[str, float | None] = {}
    versions: dict[str, str] = {}
    reasons: dict[str, str] = {}
    resolved_release = ensembl_release

    if isinstance(source, Mapping):
        if requested_units is None:
            raise ValueError(
                "Cannot infer translation scale for an untagged mapping; pass units=... explicitly "
                f"(one of {sorted(SUPPORTED_TRANSLATION_UNITS)})."
            )
        nonneg = requested_units in (LINEAR_TRANSLATION_RATE_UNITS, RELATIVE_TRANSLATION_WEIGHT_UNITS)
        for raw_tid, raw_val in source.items():
            tid, ver = normalize_transcript_id(raw_tid)
            if not tid:
                continue
            if ver is not None:
                prev_v = versions.get(tid)
                if prev_v is not None and prev_v != ver:
                    raise ValueError(f"Conflicting transcript versions for {tid!r}: {prev_v!r} vs {ver!r}")
                versions[tid] = ver
            values[tid] = parse_optional_float(raw_val, field_name=f"translation[{raw_tid}]", nonnegative=nonneg)
        return TranslationEfficiencyTable(
            values=values,
            units=requested_units,
            name=name or requested_units,
            ensembl_release=resolved_release,
            transcript_versions=versions,
        )

    cols, rows, attrs = read_tabular_records(source)
    if resolved_release is None:
        resolved_release = extract_ensembl_release(cols, rows, attrs, label="translation_table")

    stated_raw: str | None = None
    for attr_key in ("units", "translation_score_units"):
        if attrs.get(attr_key):
            stated_raw = str(attrs[attr_key])
            break
    if stated_raw is None:
        units_col = resolve_column_name(cols, None, ("units", "translation_score_units"), label="units", required=False)
        if units_col is not None:
            unique_u = sorted({u for r in rows if (u := _clean_optional_str(r.get(units_col)))})
            if len(unique_u) > 1:
                raise ValueError(f"Translation table declares multiple conflicting units: {unique_u}")
            if unique_u:
                stated_raw = unique_u[0]

    stated_units = normalize_translation_units(stated_raw) if stated_raw is not None else None
    if stated_units is not None and requested_units is not None and stated_units != requested_units:
        compat_weight = (
            stated_units == LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS
            and requested_units == RELATIVE_TRANSLATION_WEIGHT_UNITS
            and RELATIVE_TRANSLATION_WEIGHT_COLUMN in cols
        )
        compat_rate = (
            stated_units in (LN_TRANSLATION_EFFICIENCY_UNITS, LOG2_TRANSLATION_EFFICIENCY_UNITS)
            and requested_units == LINEAR_TRANSLATION_RATE_UNITS
            and TRANSLATION_RATE_COLUMN in cols
        )
        if not (compat_weight or compat_rate):
            raise ValueError(
                f"Conflicting translation units: table declares {stated_units!r} while {requested_units!r} was requested."
            )

    resolved_units = requested_units or stated_units or infer_translation_units_from_columns(cols, value_col=value_col)
    if resolved_units is None:
        raise ValueError(
            "Cannot infer translation scale for untagged table; pass units=... explicitly or include "
            f"a 'units' column or canonical column ({sorted(CANONICAL_COLUMN_TO_UNITS)})."
        )

    tid_col = resolve_column_name(cols, transcript_id_col, TRANSCRIPT_ID_COLUMNS, label="transcript_id")
    val_col = resolve_column_name(cols, value_col, TRANSLATION_COLUMN_CANDIDATES[resolved_units], label=resolved_units)
    ver_col = "transcript_version" if "transcript_version" in cols else None
    reason_col = "unavailable_reason" if "unavailable_reason" in cols else None
    assert tid_col is not None and val_col is not None

    nonneg = resolved_units in (LINEAR_TRANSLATION_RATE_UNITS, RELATIVE_TRANSLATION_WEIGHT_UNITS)
    for row in rows:
        tid, ver = normalize_transcript_id(row.get(tid_col), explicit_version=row.get(ver_col) if ver_col else None)
        if not tid:
            continue
        if ver is not None:
            prev_v = versions.get(tid)
            if prev_v is not None and prev_v != ver:
                raise ValueError(f"Conflicting transcript versions for {tid!r}: {prev_v!r} vs {ver!r}")
            versions[tid] = ver
        parsed = parse_optional_float(row.get(val_col), field_name=f"{val_col}[{tid}]", nonnegative=nonneg)
        if parsed is None and reason_col is not None:
            rtxt = str(row.get(reason_col) or "").strip()
            if rtxt and rtxt.lower() not in ("na", "nan", "none"):
                reasons[tid] = rtxt
        if tid in values:
            prev = values[tid]
            if prev is not None and parsed is not None and not math.isclose(prev, parsed, rel_tol=1e-9, abs_tol=1e-12):
                raise ValueError(f"Conflicting duplicate translation values for {tid!r}: {prev} vs {parsed}")
            if prev is None and parsed is not None:
                values[tid] = parsed
                reasons.pop(tid, None)
        else:
            values[tid] = parsed

    resolved_name = name or (Path(source).stem if isinstance(source, (str, Path)) else resolved_units)
    return TranslationEfficiencyTable(
        values=values,
        units=resolved_units,
        name=resolved_name,
        ensembl_release=resolved_release,
        transcript_versions=versions,
        unavailable_reasons=reasons,
    )


def blend_transcript_abundances(
    tables: Sequence[TranscriptAbundanceTable],
    *,
    weights: Sequence[float] | None = None,
    name: str = "blended_rna",
    require_release_match: bool = True,
) -> TranscriptAbundanceTable:
    """Blend transcript-level TPM tables across multiple RNA modalities (e.g. short-read + long-read).

    Parameters
    ----------
    tables : sequence of TranscriptAbundanceTable
        One or more transcript TPM tables (e.g. STAR/kallisto + PacBio Kinnex/ONT).
    weights : sequence of float, optional
        Positive weights matching ``tables`` (defaults to each table's ``.weight``).
    name : str, default "blended_rna"
        Name for the blended table.
    require_release_match : bool, default True
        Reject conflicting stated Ensembl releases or transcript versions across modalities.

    Returns
    -------
    TranscriptAbundanceTable
        Normalized weighted-average transcript TPM table.
    """
    if not tables:
        raise ValueError("blend_transcript_abundances requires at least one TranscriptAbundanceTable")
    if len(tables) == 1 and weights is None:
        return tables[0]

    raw_weights = [float(t.weight) for t in tables] if weights is None else [float(w) for w in weights]
    if len(raw_weights) != len(tables):
        raise ValueError("weights length must match tables length")
    if any(w <= 0.0 or not math.isfinite(w) for w in raw_weights):
        raise ValueError(f"All blend weights must be positive finite numbers, got {raw_weights!r}")
    total_w = sum(raw_weights)
    norm_w = [w / total_w for w in raw_weights]

    if require_release_match:
        releases = {t.ensembl_release for t in tables if t.ensembl_release is not None}
        if len(releases) > 1:
            raise ValueError(f"Conflicting Ensembl releases across blended RNA tables: {sorted(releases)}")
        validate_transcript_version_agreement([(t.name, t.transcript_versions) for t in tables])

    all_tids: set[str] = set()
    merged_versions: dict[str, str] = {}
    for tbl in tables:
        all_tids.update(tbl.transcript_tpm.keys())
        merged_versions.update(tbl.transcript_versions)

    blended: dict[str, float | None] = {}
    for tid in sorted(all_tids):
        acc = 0.0
        used_w = 0.0
        has_any_measured = False
        for tbl, w in zip(tables, norm_w):
            if tid in tbl.transcript_tpm:
                val = tbl.transcript_tpm[tid]
                if val is not None:
                    has_any_measured = True
                    acc += w * val
                    used_w += w
            else:
                # Absent from a modality means 0.0 TPM (distinct from explicit None/NaN unmeasured)
                used_w += w
        blended[tid] = (acc / used_w) if (has_any_measured and used_w > 0.0) else None

    stated_rels = sorted({t.ensembl_release for t in tables if t.ensembl_release is not None})
    return TranscriptAbundanceTable(
        transcript_tpm=blended,
        name=name,
        modality="blended",
        weight=1.0,
        ensembl_release=stated_rels[0] if len(stated_rels) == 1 else None,
        transcript_versions=merged_versions,
    )


def convert_translation_value(value: float, *, units: str, alpha: float) -> float:
    """Convert one per-transcript translation efficiency / residual / rate value to a linear multiplier.

    Parameters
    ----------
    value : float
        Finite per-transcript value.
    units : str
        Canonical translation scale from :func:`normalize_translation_units`.
    alpha : float
        Exponent scaling factor for log efficiency / residual scales.

    Returns
    -------
    float
        Linear translation multiplier (``relative_translation_weight`` or ``translation_rate``).
    """
    if units in (LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS, LN_TRANSLATION_EFFICIENCY_UNITS):
        return math.exp(alpha * value)
    if units == LOG2_TRANSLATION_EFFICIENCY_UNITS:
        return 2.0 ** (alpha * value)
    if units in (LINEAR_TRANSLATION_RATE_UNITS, RELATIVE_TRANSLATION_WEIGHT_UNITS):
        return float(value)
    raise ValueError(f"Unsupported translation units {units!r}")


def compute_peptide_abundance(
    peptides: Sequence[str] | Sequence[PeptideRecord],
    transcript_index: TranscriptIndex,
    *,
    transcript_tpm: (
        TranscriptAbundanceTable
        | Sequence[TranscriptAbundanceTable]
        | Mapping[str, Any]
        | None
    ) = None,
    blend_weights: Sequence[float] | None = None,
    gene_tpm: Mapping[str, float] | None = None,
    translation_table: TranslationEfficiencyTable | None = None,
    alpha: float | None = None,
    peptide_alt_tpm: Mapping[str, float] | None = None,
    protein_abundance_by_gene: Mapping[str, float | None] | None = None,
    release_mismatch_action: str = "fallback_gene_tpm",
    require_release_match: bool = True,
) -> tuple[dict[str, PeptideAbundance], list[AbundanceAuditRecord]]:
    """Compute peptide-level coding-transcript & paralog abundance and nascent synthesis rate.

    Parameters
    ----------
    peptides : sequence of str or PeptideRecord
        Peptides to quantify.
    transcript_index : TranscriptIndex
        Reference coding and non-coding transcript index.
    transcript_tpm : TranscriptAbundanceTable, sequence thereof, mapping, or None
        Per-transcript mRNA TPM (single modality or sequence of modalities to
        blend). ``None`` selects DNA-only mode (``tpm``, ``peptide_tpm``, and
        synthesis rates remain ``NaN``).
    blend_weights : sequence of float, optional
        Optional weights when ``transcript_tpm`` is a sequence of tables.
    gene_tpm : mapping of str -> float, optional
        Optional bulk gene-level TPM (used to preserve ``tpm``, compute
        ``coding_isoform_frac``, and detect/guard ``tx_release_mismatch``).
    translation_table : TranslationEfficiencyTable, optional
        Optional per-transcript translation efficiency, residual, linear rate,
        or relative weight table.
    alpha : float, optional
        Exponent scaling factor for log translation efficiency / residual tables
        (default ``1.0``). Rejected when ``translation_table`` is already linear
        (``linear_translation_rate`` or ``relative_translation_weight``).
    peptide_alt_tpm : mapping of str -> float, optional
        Optional mutant allele-specific ``alt_tpm`` per peptide for computing
        ``alt_protein_synthesis_rate``.
    protein_abundance_by_gene : mapping of str -> float or None, optional
        Optional steady-state MS proteomics abundance by gene (kept strictly
        distinct from nascent synthesis rate; missing stays ``NaN != 0.0``).
    release_mismatch_action : {"fallback_gene_tpm", "mark", "error"}, default "fallback_gene_tpm"
        Action when an encoding gene has ``gene_tpm > 0`` while summed TPM across
        all known reference transcripts of that gene is ``0.0`` (Ensembl release
        churn such as ``NOMO1``). Always emits an explicit ``tx_release_mismatch``
        audit record unless ``"error"`` raises ``ValueError``.
    require_release_match : bool, default True
        Validate matching stated Ensembl releases and transcript ``.version``
        numbers across all transcript inputs.

    Returns
    -------
    tuple[dict[str, PeptideAbundance], list[AbundanceAuditRecord]]
        ``(abundances_by_peptide, audit_records)``.
    """
    if release_mismatch_action not in ("fallback_gene_tpm", "mark", "error"):
        raise ValueError(
            f"Unsupported release_mismatch_action {release_mismatch_action!r}; "
            "expected 'fallback_gene_tpm', 'mark', or 'error'."
        )

    if alpha is not None:
        if isinstance(alpha, bool) or not isinstance(alpha, Real) or not math.isfinite(float(alpha)):
            raise ValueError(f"alpha must be a finite number, got {alpha!r}")
        if translation_table is not None and translation_table.units in (
            LINEAR_TRANSLATION_RATE_UNITS,
            RELATIVE_TRANSLATION_WEIGHT_UNITS,
        ):
            raise ValueError(
                f"alpha applies only to log translation efficiency / residual tables, "
                f"not already-linear {translation_table.units!r}."
            )
    alpha_val = 1.0 if alpha is None else float(alpha)

    tpm_table: TranscriptAbundanceTable | None = None
    if transcript_tpm is not None:
        if isinstance(transcript_tpm, TranscriptAbundanceTable):
            tpm_table = transcript_tpm
        elif isinstance(transcript_tpm, Mapping):
            tpm_table = load_transcript_tpm(transcript_tpm)
        else:
            tables_seq = [load_transcript_tpm(t) for t in transcript_tpm]
            tpm_table = blend_transcript_abundances(
                tables_seq, weights=blend_weights, require_release_match=require_release_match
            )

    if require_release_match:
        version_maps: list[tuple[str, Mapping[str, str]]] = [
            ("transcript_index", transcript_index.transcript_versions)
        ]
        releases: list[tuple[str, int]] = []
        if transcript_index.ensembl_release is not None:
            releases.append(("transcript_index", transcript_index.ensembl_release))
        if tpm_table is not None:
            version_maps.append((tpm_table.name, tpm_table.transcript_versions))
            if tpm_table.ensembl_release is not None:
                releases.append((tpm_table.name, tpm_table.ensembl_release))
        if translation_table is not None:
            version_maps.append((translation_table.name, translation_table.transcript_versions))
            if translation_table.ensembl_release is not None:
                releases.append((translation_table.name, translation_table.ensembl_release))
        if len({r for _, r in releases}) > 1:
            detail = ", ".join(f"{lbl}={r}" for lbl, r in releases)
            raise ValueError(
                f"Ensembl release mismatch across transcript inputs ({detail}); "
                "refusing to silently zero abundance across mismatched transcript releases."
            )
        validate_transcript_version_agreement(version_maps)

    # Normalize peptide inputs and capture declared genes / alt_tpm from PeptideRecord if present
    pep_order: list[str] = []
    declared_genes: dict[str, tuple[str, ...]] = {}
    alt_tpm_map: dict[str, float] = {}
    if peptide_alt_tpm is not None:
        for k, v in peptide_alt_tpm.items():
            parsed_alt = parse_optional_float(v, field_name=f"alt_tpm[{k}]", nonnegative=True)
            if parsed_alt is not None:
                alt_tpm_map[str(k).strip().upper()] = parsed_alt

    for item in peptides:
        if isinstance(item, PeptideRecord):
            pep = item.peptide.strip().upper()
            if pep not in declared_genes:
                pep_order.append(pep)
                declared_genes[pep] = item.genes
            if pep not in alt_tpm_map and "alt_tpm" in item.scores:
                parsed_alt = parse_optional_float(item.scores["alt_tpm"], field_name=f"alt_tpm[{pep}]", nonnegative=True)
                if parsed_alt is not None:
                    alt_tpm_map[pep] = parsed_alt
        else:
            pep = str(item).strip().upper()
            if pep and pep not in declared_genes:
                pep_order.append(pep)
                declared_genes[pep] = ()

    # Locate all encoding coding transcripts from reference coding ORFs (captures all isoforms & paralogs)
    found_coding = transcript_index.find_encoding_coding_transcripts(pep_order)

    # Global zero-overlap guard when no gene_tpm fallback table is present
    if tpm_table is not None and require_release_match and gene_tpm is None:
        all_indexed_tids = set(transcript_index.transcripts.keys())
        if all_indexed_tids and tpm_table.transcript_tpm and not (all_indexed_tids & set(tpm_table.transcript_tpm)):
            raise ValueError(
                "Zero transcript ID overlap between transcript_index and transcript_tpm; "
                "check Ensembl release / transcript ID format (pass require_release_match=False to override)."
            )

    # Pre-convert per-transcript translation multipliers once
    units = translation_table.units if translation_table is not None else None
    raw_score_map: dict[str, float | None] | None = None
    mult_map: dict[str, float | None] | None = None
    if translation_table is not None and units is not None:
        is_log_scale = units in (
            LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS,
            LN_TRANSLATION_EFFICIENCY_UNITS,
            LOG2_TRANSLATION_EFFICIENCY_UNITS,
        )
        if is_log_scale:
            raw_score_map = translation_table.values
        mult_map = {
            tid: (None if val is None else convert_translation_value(val, units=units, alpha=alpha_val))
            for tid, val in translation_table.values.items()
        }

    # Pre-compute total measured transcript TPM per gene (coding + non-coding/retained-intron/NMD)
    gene_total_tx_tpm: dict[str, float] = {}
    gene_has_unmeasured_tx: dict[str, bool] = {}
    if tpm_table is not None:
        for gene, all_tids in transcript_index.transcripts_by_gene.items():
            tot = 0.0
            any_unm = False
            for tid in all_tids:
                if tid in tpm_table.transcript_tpm:
                    val = tpm_table.transcript_tpm[tid]
                    if val is None:
                        any_unm = True
                    else:
                        tot += val
            gene_total_tx_tpm[gene] = tot
            gene_has_unmeasured_tx[gene] = any_unm

    results: dict[str, PeptideAbundance] = {}
    audit_records: list[AbundanceAuditRecord] = []

    for pep in pep_order:
        coding_tids = list(found_coding.get(pep, ()))
        if coding_tids:
            genes_list = sorted({
                transcript_index.coding_transcripts[tid].gene
                for tid in coding_tids
                if tid in transcript_index.coding_transcripts and transcript_index.coding_transcripts[tid].gene
            })
            if not genes_list and declared_genes.get(pep):
                genes_list = sorted({g for g in declared_genes[pep] if g})
        else:
            # Somatic mutant peptides absent from canonical WT ORFs fall back to declared genes' coding transcripts
            genes_list = sorted({g for g in declared_genes.get(pep, ()) if g})
            fallback_tids: list[str] = []
            for gene in genes_list:
                for tid in transcript_index.coding_transcripts_by_gene.get(gene, ()):
                    if tid not in fallback_tids:
                        fallback_tids.append(tid)
            coding_tids = sorted(fallback_tids)

        encoding_genes = tuple(genes_list)
        encoding_txs = tuple(coding_tids)

        # Steady-state protein abundance (strictly separate from synthesis rate; NaN != 0.0)
        prot_ab = math.nan
        if protein_abundance_by_gene is not None and encoding_genes:
            finite_pa: list[float] = []
            for g in encoding_genes:
                raw_pa = protein_abundance_by_gene.get(g)
                parsed_pa = parse_optional_float(raw_pa, field_name=f"protein_abundance[{g}]", nonnegative=True)
                if parsed_pa is not None:
                    finite_pa.append(parsed_pa)
            if finite_pa:
                prot_ab = sum(finite_pa)

        # Gather per-transcript translation estimates across encoding coding transcripts
        matched_tx = 0
        missing_tx = 0
        finite_mults: list[float] = []
        finite_scores: list[float] = []
        for tid in encoding_txs:
            m_val = None if mult_map is None else mult_map.get(tid)
            if m_val is None:
                missing_tx += 1
            else:
                matched_tx += 1
                finite_mults.append(m_val)
            if raw_score_map is not None:
                s_val = raw_score_map.get(tid)
                if s_val is not None:
                    finite_scores.append(s_val)

        flags: list[str] = []
        alt_tpm_val = alt_tpm_map.get(pep, math.nan)

        if tpm_table is None and gene_tpm is None:
            # DNA-only mode: mRNA TPM and nascent synthesis rate stay NaN
            eff_score = (sum(finite_scores) / len(finite_scores)) if finite_scores else math.nan
            eff_mult = (sum(finite_mults) / len(finite_mults)) if finite_mults else math.nan

            alt_synth = (
                alt_tpm_val * (1.0 if math.isnan(eff_mult) else eff_mult)
                if not math.isnan(alt_tpm_val)
                else math.nan
            )
            results[pep] = PeptideAbundance(
                peptide=pep,
                tpm=math.nan,
                peptide_tpm=math.nan,
                coding_isoform_frac=math.nan,
                n_encoding_genes=len(encoding_genes),
                n_encoding_txs=len(encoding_txs),
                n_expressed_txs=0,
                encoding_genes=encoding_genes,
                encoding_txs=encoding_txs,
                translation_units=units,
                translation_score=eff_score,
                translation_multiplier=eff_mult,
                synthesis_rate=math.nan,
                alt_tpm=alt_tpm_val,
                alt_protein_synthesis_rate=alt_synth,
                protein_abundance=prot_ab,
                n_translation_matched_txs=matched_tx,
                n_translation_missing_txs=missing_tx,
                flags=tuple(flags),
            )
            continue

        # RNA mode: sum coding transcripts & check per-gene release mismatches
        coding_tpm_sum = 0.0
        synthesis_sum = 0.0
        weighted_mult_num = 0.0
        weighted_mult_den = 0.0
        weighted_score_num = 0.0
        weighted_score_den = 0.0
        n_expressed = 0
        has_unmeasured_tx_tpm = False

        txs_by_gene_for_pep: dict[str, list[str]] = defaultdict(list)
        if tpm_table is not None:
            for tid in encoding_txs:
                rec = transcript_index.coding_transcripts.get(tid)
                if rec is not None and rec.gene:
                    txs_by_gene_for_pep[rec.gene].append(tid)
                if tid in tpm_table.transcript_tpm:
                    raw_t = tpm_table.transcript_tpm[tid]
                    if raw_t is None:
                        has_unmeasured_tx_tpm = True
                        continue
                    t_val = raw_t
                else:
                    t_val = 0.0
                if t_val > 0.0:
                    n_expressed += 1
                coding_tpm_sum += t_val
                m_val = None if mult_map is None else mult_map.get(tid)
                eff_m = 1.0 if m_val is None else m_val
                synthesis_sum += t_val * eff_m
                if m_val is not None and t_val > 0.0:
                    weighted_mult_num += t_val * m_val
                    weighted_mult_den += t_val
                if raw_score_map is not None:
                    s_val = raw_score_map.get(tid)
                    if s_val is not None and t_val > 0.0:
                        weighted_score_num += t_val * s_val
                        weighted_score_den += t_val

        # Compute bulk gene TPM across encoding genes & detect Ensembl release churn (NOMO1 guard)
        bulk_tpm_sum = 0.0
        mismatched_genes: list[str] = []
        for gene in encoding_genes:
            explicit_g_tpm = gene_tpm.get(gene) if gene_tpm is not None else None
            tot_tx_g = gene_total_tx_tpm.get(gene, 0.0)
            if tpm_table is not None:
                if explicit_g_tpm is not None:
                    bulk_tpm_sum += max(explicit_g_tpm, tot_tx_g)
                    if explicit_g_tpm > 0.0 and tot_tx_g == 0.0 and not gene_has_unmeasured_tx.get(gene, False):
                        mismatched_genes.append(gene)
                else:
                    bulk_tpm_sum += tot_tx_g
            elif explicit_g_tpm is not None:
                # Gene-TPM-only mode (no transcript_tpm provided)
                bulk_tpm_sum += explicit_g_tpm
                coding_tpm_sum += explicit_g_tpm
                gene_mults: list[float] = []
                if mult_map is not None:
                    for tid in transcript_index.coding_transcripts_by_gene.get(gene, ()):
                        mv = mult_map.get(tid)
                        if mv is not None:
                            gene_mults.append(mv)
                g_mult = (sum(gene_mults) / len(gene_mults)) if gene_mults else 1.0
                synthesis_sum += explicit_g_tpm * g_mult
                if gene_mults and explicit_g_tpm > 0.0:
                    weighted_mult_num += explicit_g_tpm * g_mult
                    weighted_mult_den += explicit_g_tpm
                    if raw_score_map is not None:
                        gene_scores: list[float] = []
                        for tid in transcript_index.coding_transcripts_by_gene.get(gene, ()):
                            sv = raw_score_map.get(tid)
                            if sv is not None:
                                gene_scores.append(sv)
                        if gene_scores:
                            weighted_score_num += explicit_g_tpm * (sum(gene_scores) / len(gene_scores))
                            weighted_score_den += explicit_g_tpm

        if mismatched_genes:
            mismatched_gene_tpm = sum(gene_tpm[g] for g in mismatched_genes if gene_tpm is not None)
            if release_mismatch_action == "error":
                raise ValueError(
                    f"tx_release_mismatch for peptide {pep} (genes={','.join(mismatched_genes)}): "
                    f"gene_tpm={mismatched_gene_tpm:.3f} > 0 while matched transcript TPM == 0.0."
                )
            flags.append("tx_release_mismatch")
            used_fallback = (release_mismatch_action == "fallback_gene_tpm") and not has_unmeasured_tx_tpm
            if used_fallback:
                for gene in mismatched_genes:
                    assert gene_tpm is not None
                    fb_tpm = gene_tpm[gene]
                    coding_tpm_sum += fb_tpm
                    gene_tids = txs_by_gene_for_pep.get(gene) or list(
                        transcript_index.coding_transcripts_by_gene.get(gene, ())
                    )
                    g_mults: list[float] = []
                    if mult_map is not None:
                        for tid in gene_tids:
                            mv = mult_map.get(tid)
                            if mv is not None:
                                g_mults.append(mv)
                    g_mult = (sum(g_mults) / len(g_mults)) if g_mults else 1.0
                    synthesis_sum += fb_tpm * g_mult
                    if g_mults and fb_tpm > 0.0:
                        weighted_mult_num += fb_tpm * g_mult
                        weighted_mult_den += fb_tpm
                    if raw_score_map is not None and fb_tpm > 0.0:
                        g_scores: list[float] = []
                        for tid in gene_tids:
                            sv = raw_score_map.get(tid)
                            if sv is not None:
                                g_scores.append(sv)
                        if g_scores:
                            weighted_score_num += fb_tpm * (sum(g_scores) / len(g_scores))
                            weighted_score_den += fb_tpm
            audit_records.append(
                AbundanceAuditRecord(
                    peptide=pep,
                    genes=tuple(mismatched_genes),
                    flag="tx_release_mismatch",
                    gene_tpm=mismatched_gene_tpm,
                    coding_transcript_tpm=0.0,
                    total_transcript_tpm=0.0,
                    used_gene_tpm_fallback=used_fallback,
                    details=(
                        f"tot_tx_tpm=0 while gene_tpm={mismatched_gene_tpm:.3f} across "
                        f"{','.join(mismatched_genes)}; action={release_mismatch_action}"
                    ),
                )
            )

        if has_unmeasured_tx_tpm:
            final_peptide_tpm = math.nan
            final_synth = math.nan
            eff_mult = (sum(finite_mults) / len(finite_mults)) if finite_mults else math.nan
            eff_score = (sum(finite_scores) / len(finite_scores)) if finite_scores else math.nan
            coding_frac = math.nan
            final_bulk_tpm = bulk_tpm_sum if encoding_genes else math.nan
        else:
            final_peptide_tpm = coding_tpm_sum
            final_synth = synthesis_sum if units is not None else math.nan
            final_bulk_tpm = bulk_tpm_sum if encoding_genes else math.nan
            if weighted_mult_den > 0.0:
                eff_mult = weighted_mult_num / weighted_mult_den
            elif finite_mults:
                eff_mult = sum(finite_mults) / len(finite_mults)
            else:
                eff_mult = math.nan

            if raw_score_map is None:
                eff_score = math.nan
            elif weighted_score_den > 0.0:
                eff_score = weighted_score_num / weighted_score_den
            elif finite_scores:
                eff_score = sum(finite_scores) / len(finite_scores)
            else:
                eff_score = math.nan

            if not math.isnan(final_bulk_tpm) and final_bulk_tpm > 0.0:
                coding_frac = min(1.0, final_peptide_tpm / final_bulk_tpm)
            else:
                coding_frac = math.nan

        alt_synth = (
            alt_tpm_val * (1.0 if math.isnan(eff_mult) else eff_mult)
            if not math.isnan(alt_tpm_val)
            else math.nan
        )

        results[pep] = PeptideAbundance(
            peptide=pep,
            tpm=final_bulk_tpm,
            peptide_tpm=final_peptide_tpm,
            coding_isoform_frac=coding_frac,
            n_encoding_genes=len(encoding_genes),
            n_encoding_txs=len(encoding_txs),
            n_expressed_txs=n_expressed,
            encoding_genes=encoding_genes,
            encoding_txs=encoding_txs,
            translation_units=units,
            translation_score=eff_score,
            translation_multiplier=eff_mult,
            synthesis_rate=final_synth,
            alt_tpm=alt_tpm_val,
            alt_protein_synthesis_rate=alt_synth,
            protein_abundance=prot_ab,
            n_translation_matched_txs=matched_tx,
            n_translation_missing_txs=missing_tx,
            flags=tuple(flags),
        )

    return results, audit_records


def annotate_peptide_abundance(
    result: MergeResult,
    transcript_index: TranscriptIndex,
    *,
    transcript_tpm: (
        TranscriptAbundanceTable
        | Sequence[TranscriptAbundanceTable]
        | Mapping[str, Any]
        | None
    ) = None,
    blend_weights: Sequence[float] | None = None,
    gene_tpm: Mapping[str, float] | None = None,
    translation_table: TranslationEfficiencyTable | None = None,
    alpha: float | None = None,
    peptide_alt_tpm: Mapping[str, float] | None = None,
    protein_abundance_by_gene: Mapping[str, float | None] | None = None,
    release_mismatch_action: str = "fallback_gene_tpm",
    require_release_match: bool = True,
) -> list[AbundanceAuditRecord]:
    """Attach peptide-level coding-transcript TPM and protein synthesis rates to a ``MergeResult``.

    Populates canonical abundance columns in ``PeptideRecord.scores``, appends
    ``tx_release_mismatch`` flags to ``PeptideRecord.flags``, and records every
    QC audit entry in ``MergeResult.abundance_audit``.

    Parameters
    ----------
    result : MergeResult
        MergeResult whose ``peptides`` will be annotated in-place.
    transcript_index : TranscriptIndex
        Reference coding and non-coding transcript index.
    transcript_tpm, blend_weights, gene_tpm, translation_table, alpha, peptide_alt_tpm, protein_abundance_by_gene, release_mismatch_action, require_release_match
        Forwarded directly to :func:`compute_peptide_abundance`.

    Returns
    -------
    list[AbundanceAuditRecord]
        Audit records emitted during abundance annotation.
    """
    if not result.peptides:
        return []

    abundances, audit_records = compute_peptide_abundance(
        result.peptides,
        transcript_index,
        transcript_tpm=transcript_tpm,
        blend_weights=blend_weights,
        gene_tpm=gene_tpm,
        translation_table=translation_table,
        alpha=alpha,
        peptide_alt_tpm=peptide_alt_tpm,
        protein_abundance_by_gene=protein_abundance_by_gene,
        release_mismatch_action=release_mismatch_action,
        require_release_match=require_release_match,
    )

    include_pa = protein_abundance_by_gene is not None
    for pr in result.peptides:
        ab = abundances.get(pr.peptide.strip().upper())
        if ab is None:
            continue
        pr.scores.update(ab.to_score_dict(include_protein_abundance=include_pa))
        for flg in ab.flags:
            if flg not in pr.flags:
                pr.flags.append(flg)

    result.abundance_audit = list(audit_records)
    result.metadata["abundance_annotation"] = {
        "n_peptides": len(result.peptides),
        "translation_units": translation_table.units if translation_table is not None else None,
        "translation_efficiency_alpha": 1.0 if alpha is None else float(alpha),
        "release_mismatch_action": release_mismatch_action,
        "n_tx_release_mismatches": sum(1 for a in audit_records if a.flag == "tx_release_mismatch"),
    }
    if audit_records:
        logger.warning(
            "Emitted %d abundance QC audit record(s) (tx_release_mismatch=%d) for sample %s",
            len(audit_records),
            sum(1 for a in audit_records if a.flag == "tx_release_mismatch"),
            result.sample_id,
        )
    return audit_records
