"""Post-MS immunopeptidomics verification and mutant-spanning QC.

Why post-MS mutant-spanning QC is necessary
-------------------------------------------
When custom minimal-epitope FASTAs (e.g., 8-14mers) are searched alongside a
reference proteome under unspecific digestion (such as Spectronaut directDIA
immunopeptidomics), the search engine can cleave 7-11 aa wild-type flanking
sub-peptides off longer 10-14mer mutant FASTA entries whose somatic mutation
sits near the N- or C-terminus.

Even worse, if that cleaved wild-type sub-peptide belongs to an alternative
Ensembl/UniProt isoform absent from a canonical-only Swiss-Prot background
FASTA (for example, Ensembl MANE Select / UniProt Isoform 2 ``Q8NEK5-2`` vs
canonical ``Q8NEK5-1`` in ``ZNF548``), Spectronaut assigns it solely to
``Organism = Custom``, causing a wild-type self-peptide to masquerade as a
confirmed somatic neoantigen.

This module verifies every custom-mapped MS detection against:
1. Exact vs cleaved sub-peptide alignment to its mapped submitted candidate(s),
2. Mutant-residue or fusion-junction spanning via ``wt_lower_mut_UPPER``,
3. Co-mapping to reference organisms (e.g., ``Homo sapiens``), and
4. Optional I/L-indistinguishable subtraction against full canonical + isoform
   WT proteomes (``ReferenceProteome`` / WT FASTA / PyEnsembl).

All detections—including flagged wild-type flanking sub-peptide artifacts—are
explicitly recorded in the verification audit trail, never silently dropped.
"""

from __future__ import annotations

import csv
import json
import re
import statistics
import sys
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .adapters import read_fasta
from .alignment import ReferenceProteome
from .peptides import find_canonical_wt_hits

_NS_MAIN = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
_NS_REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"

_MOD_TAG_RE = re.compile(r"\[[^\]]*\]|\([^)]*\)")
_NA_TOKENS = frozenset({"", "#N/A", "#NUM!", "#VALUE!", "#DIV/0!", "NA", "N/A", "NAN", "NULL"})

_METADATA_COL_NAMES = frozenset({
    "accession id",
    "accession",
    "accessions",
    "protein.group",
    "protein.ids",
    "pg.proteinaccessions",
    "gene id",
    "genes",
    "gene",
    "pg.genes",
    "protein name",
    "protein names",
    "protein description",
    "protein descriptions",
    "description",
    "organism",
    "organisms",
    "peptide id",
    "peptide",
    "modified.sequence",
    "stripped.sequence",
    "eg.modifiedsequence",
    "eg.strippedsequence",
    "pep.strippedsequence",
    "bare_peptide",
})

DEFAULT_REFERENCE_ORGANISMS: frozenset[str] = frozenset({"homo sapiens", "mus musculus"})


@dataclass(frozen=True)
class SubmittedCandidate:
    """A submitted minimal-epitope or protein candidate from ``tsamerge``."""

    candidate_id: str
    sequence: str
    wt_lower_mut_UPPER: str = ""
    genes: str = ""
    antigen_class: str = ""
    mutation_summary: str = ""
    pipelines: str = ""
    sample: str = ""
    annotation_issue: str = ""


@dataclass(frozen=True)
class MSDetectionRow:
    """A single quantified peptide row parsed from a Spectronaut / DIA export."""

    peptide_id: str
    bare_peptide: str
    accessions: tuple[str, ...]
    genes: str = ""
    organisms: tuple[str, ...] = ()
    protein_description: str = ""
    intensities: dict[str, float | None] = field(default_factory=dict)


@dataclass
class MSVerificationRecord:
    """Explicit post-MS QC verification record for one custom-mapped detection."""

    peptide_id: str
    bare_peptide: str
    length: int
    accessions: tuple[str, ...]
    matched_candidate_ids: tuple[str, ...]
    genes: str
    organisms: tuple[str, ...]
    antigen_class: str
    mutation_summary: str
    pipelines: str
    qc_status: str
    qc_flags: tuple[str, ...]
    matched_parent_sequence: str
    matched_parent_wt_mut: str
    detected_wt_lower_mut_UPPER: str
    n_mutant_residues: int
    spans_junction: bool
    n_replicates_detected: int
    mean_intensity: float | None
    intensities: dict[str, float | None] = field(default_factory=dict)
    candidate_samples: tuple[str, ...] = ()
    mutant_spanning_ids: tuple[str, ...] = ()
    wt_only_ids: tuple[str, ...] = ()
    unverified_ids: tuple[str, ...] = ()

    @property
    def is_confirmed_mutant(self) -> bool:
        return self.qc_status in ("confirmed_mutant_exact", "confirmed_mutant_subpeptide")


@dataclass
class MSVerificationResult:
    """Complete post-MS verification audit across an immunopeptidomics export."""

    records: list[MSVerificationRecord]
    total_ms_rows: int
    custom_ms_rows: int
    intensity_columns: tuple[str, ...] = ()

    @property
    def confirmed_mutant(self) -> list[MSVerificationRecord]:
        return [r for r in self.records if r.is_confirmed_mutant]

    @property
    def excluded_artifacts(self) -> list[MSVerificationRecord]:
        return [r for r in self.records if not r.is_confirmed_mutant]

    def summary_dict(self) -> dict[str, Any]:
        status_counts = Counter(r.qc_status for r in self.records)
        flag_counts = Counter(flag for r in self.records for flag in r.qc_flags)
        confirmed = self.confirmed_mutant
        excluded = self.excluded_artifacts
        # A submitted sample identifies the source of the candidate, not
        # necessarily the sample in which the MS signal was measured.
        by_sample: dict[str, list[MSVerificationRecord]] = {}
        for record in self.records:
            key = ";".join(record.candidate_samples) or "(unassigned)"
            by_sample.setdefault(key, []).append(record)
        return {
            "total_ms_rows": self.total_ms_rows,
            "custom_ms_rows": self.custom_ms_rows,
            "confirmed_mutant_peptidoforms": len(confirmed),
            "confirmed_mutant_unique_peptides": len({r.bare_peptide for r in confirmed}),
            "excluded_artifact_rows": len(excluded),
            "status_counts": dict(sorted(status_counts.items())),
            "flag_counts": dict(sorted(flag_counts.items())),
            "by_candidate_sample": {
                sample: {
                    "custom_ms_rows": len(rows),
                    "confirmed_mutant_peptidoforms": sum(r.is_confirmed_mutant for r in rows),
                    "confirmed_mutant_unique_peptides": len({
                        r.bare_peptide for r in rows if r.is_confirmed_mutant
                    }),
                    "status_counts": dict(sorted(Counter(r.qc_status for r in rows).items())),
                }
                for sample, rows in sorted(by_sample.items())
            },
        }


def strip_peptide_modifications(peptide_id: str) -> str:
    """Strip Spectronaut/DIA-NN flank underscores and PTM brackets to bare uppercase AA sequence."""
    cleaned = peptide_id.strip().strip("_")
    cleaned = _MOD_TAG_RE.sub("", cleaned)
    return re.sub(r"[^A-Za-z]", "", cleaned).upper()


def slice_wt_lower_mut_UPPER(
    parent_sequence: str,
    parent_wt_mut: str,
    sub_peptide: str,
) -> tuple[str, int, bool] | None:
    """Extract the exact ``wt_lower_mut_UPPER`` slice for ``sub_peptide`` inside ``parent_sequence``.

    Handles fusion/indel junction bars (``|``) accurately: a ``|`` marker counts as
    spanned only when it lies strictly interior to the detected peptide (at least one
    residue on both sides of the junction).

    Returns ``(sliced_wt_mut, n_mutant_residues, spans_junction)``, preferring a
    WT-only occurrence for repeated sequences. Returns ``None`` for a missing
    substring or mismatched annotation.
    """
    pseq = parent_sequence.strip().upper()
    sub = sub_peptide.strip().upper()
    if not pseq or not sub or not parent_wt_mut:
        return None
    letters_only = "".join(ch for ch in parent_wt_mut if ch.isalpha())
    if len(letters_only) != len(pseq) or letters_only.upper() != pseq:
        return None

    starts: list[int] = []
    pos = pseq.find(sub)
    while pos != -1:
        starts.append(pos)
        pos = pseq.find(sub, pos + 1)
    if not starts:
        return None

    # Pre-index residue characters and interior junction positions in parent_wt_mut
    res_chars: list[str] = []
    junction_before_idx: set[int] = set()
    for ch in parent_wt_mut:
        if ch.isalpha():
            res_chars.append(ch)
        elif ch == "|":
            junction_before_idx.add(len(res_chars))

    slices: list[tuple[str, int, bool]] = []
    sub_len = len(sub)
    for st in starts:
        en = st + sub_len
        out_parts: list[str] = []
        n_mut = 0
        spans_junc = False
        for r_idx in range(st, en):
            if r_idx > st and r_idx in junction_before_idx:
                out_parts.append("|")
                spans_junc = True
            ch = res_chars[r_idx]
            if ch.isupper():
                n_mut += 1
            out_parts.append(ch)
        slices.append(("".join(out_parts), n_mut, spans_junc))

    # Conservatively prefer a WT-only occurrence if the exact same peptide occurs as pure WT
    # elsewhere inside the same parent sequence; otherwise return the first match.
    for sl in slices:
        if sl[1] == 0 and not sl[2]:
            return sl
    return slices[0]


def _col_ref_to_idx(cell_ref: str) -> int:
    col = "".join(ch for ch in cell_ref if ch.isalpha())
    idx = 0
    for ch in col:
        idx = idx * 26 + (ord(ch.upper()) - ord("A") + 1)
    return idx - 1


def _parse_float(value: str) -> float | None:
    s = value.strip()
    if s.upper() in _NA_TOKENS:
        return None
    try:
        val = float(s)
    except ValueError:
        return None
    return val if val == val else None  # exclude NaN


def _read_xlsx_sheet(xlsx_path: Path, sheet_name: str | None = None) -> tuple[list[str], list[list[str]]]:
    with zipfile.ZipFile(xlsx_path) as zf:
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rel_map = {el.attrib["Id"]: el.attrib["Target"] for el in rels}
        shared_strings: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            sst = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in sst.findall(f"{_NS_MAIN}si"):
                shared_strings.append("".join(t.text or "" for t in si.iter(f"{_NS_MAIN}t")))

        sheets: list[tuple[str, str]] = []
        for sh in wb.findall(f".//{_NS_MAIN}sheet"):
            name = sh.attrib["name"]
            rid = sh.attrib[f"{_NS_REL}id"]
            target = "xl/" + rel_map[rid].lstrip("/")
            if target.startswith("xl/xl/"):
                target = target[3:]
            sheets.append((name, target))

        chosen_target: str | None = None
        if sheet_name is not None:
            for name, target in sheets:
                if name == sheet_name:
                    chosen_target = target
                    break
            if chosen_target is None:
                avail = [n for n, _ in sheets]
                raise KeyError(f"Sheet {sheet_name!r} not found in {xlsx_path} (available: {avail})")
        else:
            for preferred in ("Peptide Intensities", "Peptide Inventory"):
                for name, target in sheets:
                    if name == preferred:
                        chosen_target = target
                        break
                if chosen_target is not None:
                    break
            if chosen_target is None and sheets:
                chosen_target = sheets[0][1]
        if chosen_target is None:
            return [], []

        rows: list[list[str]] = []
        with zf.open(chosen_target) as handle:
            for _event, elem in ET.iterparse(handle, events=("end",)):
                if elem.tag == f"{_NS_MAIN}row":
                    row_cells: dict[int, str] = {}
                    max_col = -1
                    for cell in elem:
                        ref = cell.attrib.get("r", "")
                        ci = _col_ref_to_idx(ref) if ref else (max_col + 1)
                        if ci > max_col:
                            max_col = ci
                        ctype = cell.attrib.get("t")
                        v_el = cell.find(f"{_NS_MAIN}v")
                        is_el = cell.find(f"{_NS_MAIN}is")
                        if ctype == "s" and v_el is not None and v_el.text is not None:
                            val = shared_strings[int(v_el.text)]
                        elif ctype == "inlineStr" and is_el is not None:
                            val = "".join(t.text or "" for t in is_el.iter(f"{_NS_MAIN}t"))
                        elif v_el is not None and v_el.text is not None:
                            val = v_el.text
                        else:
                            val = ""
                        row_cells[ci] = val
                    if max_col >= 0:
                        rows.append([row_cells.get(i, "") for i in range(max_col + 1)])
                    elem.clear()

    if not rows:
        return [], []
    header = [h.strip() for h in rows[0]]
    width = len(header)
    data = [r + [""] * max(0, width - len(r)) for r in rows[1:]]
    return header, data


def _pick_col(header_lower: Mapping[str, int], names: Sequence[str]) -> int | None:
    for n in names:
        if n in header_lower:
            return header_lower[n]
    return None


def load_ms_detections(
    path: str | Path,
    *,
    sheet_name: str | None = None,
    intensity_columns: Sequence[str] | None = None,
) -> tuple[list[MSDetectionRow], tuple[str, ...]]:
    """Load peptide detections from a Spectronaut ``.xlsx`` workbook or ``.tsv``/``.csv`` table."""
    p = Path(path)
    suffix = p.suffix.lower()
    if suffix == ".xlsx":
        header, raw_rows = _read_xlsx_sheet(p, sheet_name=sheet_name)
    elif suffix in (".tsv", ".csv", ".txt"):
        delim = "," if suffix == ".csv" else "\t"
        csv.field_size_limit(min(sys.maxsize, 50_000_000))
        with p.open(newline="") as handle:
            reader = csv.reader(handle, delimiter=delim)
            all_rows = list(reader)
        if not all_rows:
            return [], ()
        header = [h.strip() for h in all_rows[0]]
        width = len(header)
        raw_rows = [r + [""] * max(0, width - len(r)) for r in all_rows[1:]]
    else:
        raise ValueError(f"Unsupported MS results format {p.suffix!r}; expected .xlsx, .tsv, or .csv")

    if not header:
        return [], ()

    header_lower = {h.lower(): idx for idx, h in enumerate(header)}
    pep_idx = _pick_col(
        header_lower,
        ("peptide id", "eg.modifiedsequence", "modified.sequence", "peptide", "stripped.sequence",
         "eg.strippedsequence", "pep.strippedsequence", "bare_peptide"),
    )
    if pep_idx is None:
        raise ValueError(f"Could not find peptide column in {p} (columns: {header})")

    acc_idx = _pick_col(
        header_lower,
        ("accession id", "pg.proteinaccessions", "protein.group", "protein.ids", "accession", "accessions"),
    )
    gene_idx = _pick_col(header_lower, ("gene id", "pg.genes", "genes", "gene"))
    org_idx = _pick_col(header_lower, ("organism", "organisms"))
    desc_idx = _pick_col(header_lower, ("protein description", "protein descriptions", "description"))

    if intensity_columns is not None:
        int_cols = [(col, header.index(col)) for col in intensity_columns if col in header]
    else:
        meta_idxs = {i for i in (pep_idx, acc_idx, gene_idx, org_idx, desc_idx) if i is not None}
        int_cols = [
            (col, idx)
            for idx, col in enumerate(header)
            if col and idx not in meta_idxs and col.lower() not in _METADATA_COL_NAMES
        ]

    detections: list[MSDetectionRow] = []
    for row in raw_rows:
        pep_id = row[pep_idx].strip()
        if not pep_id:
            continue
        bare = strip_peptide_modifications(pep_id)
        if not bare:
            continue
        accs_raw = row[acc_idx].strip() if acc_idx is not None else ""
        accs = tuple(tok.strip() for tok in re.split(r"[;,]", accs_raw) if tok.strip())
        genes = row[gene_idx].strip() if gene_idx is not None else ""
        org_raw = row[org_idx].strip() if org_idx is not None else ""
        orgs = tuple(tok.strip() for tok in re.split(r"[;,]", org_raw) if tok.strip())
        desc = row[desc_idx].strip() if desc_idx is not None else ""
        intensities = {col: _parse_float(row[ci]) for col, ci in int_cols}
        detections.append(
            MSDetectionRow(
                peptide_id=pep_id,
                bare_peptide=bare,
                accessions=accs,
                genes=genes,
                organisms=orgs,
                protein_description=desc,
                intensities=intensities,
            )
        )
    return detections, tuple(col for col, _ in int_cols)


# Placeholder ``wt_peptide`` values emitted when a candidate protein was NOT
# collinearly aligned to a canonical WT reference (all-uppercase is only a
# placeholder and does not prove a somatic mutation). By contrast, tokens such
# as ``none_novel_tail``, ``none_frameshift_tail``, ``none_inframe_indel``, and
# ``none_aligned_novel_splice`` come from WT-anchored alignments whose peptide
# lies strictly within the verified novel frameshift/indel/splice sequence.
UNALIGNED_WT_PEPTIDES: frozenset[str] = frozenset({
    "not_aligned",
    "none_unaligned",
    "none_novel_orf",
    "none_novel_splice",
    "none_unaligned_orf",
    "none_unaligned_splice",
})
NON_MUTANT_WT_PEPTIDES: frozenset[str] = frozenset({
    "none_viral",
    "none_erv",
    "self_cta",
})


def load_submitted_candidates(paths: Sequence[str | Path]) -> list[SubmittedCandidate]:
    """Load submitted candidate peptides/proteins from one or more ``tsamerge`` TSV files."""
    csv.field_size_limit(min(sys.maxsize, 50_000_000))
    candidates: list[SubmittedCandidate] = []
    for path in paths:
        p = Path(path)
        delim = "," if p.suffix.lower() == ".csv" else "\t"
        with p.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter=delim):
                seq = (row.get("peptide") or row.get("sequence") or "").strip().upper()
                if not seq:
                    continue
                cid = (
                    row.get("epitope_id")
                    or row.get("mutant_peptide_id")
                    or row.get("protein_id")
                    or row.get("seq_id")
                    or seq
                ).strip()
                wt_mut = (
                    row.get("peptide_wt_lower_mut_UPPER")
                    or row.get("wt_lower_mut_UPPER")
                    or ""
                ).strip()
                genes = (row.get("primary_gene") or row.get("genes") or "").strip()
                # The exporter also uses uppercase as a placeholder for an
                # unaligned target or a foreign protein. Neither proves a mutation.
                # WT-aligned novel frameshift/indel/splice tails (`none_novel_tail`,
                # `none_frameshift_tail`, `none_inframe_indel`,
                # `none_aligned_novel_splice`) ARE collinearly anchored to WT and
                # remain valid mutant evidence.
                issue = ""
                group = (row.get("antigen_group") or "").strip().lower()
                wt_pep_low = (row.get("wt_peptide") or "").strip().lower()
                if (group and group != "mutant") or wt_pep_low in NON_MUTANT_WT_PEPTIDES:
                    issue = "non_mutant_antigen_group"
                elif wt_pep_low in UNALIGNED_WT_PEPTIDES:
                    issue = "no_wt_alignment"
                candidates.append(
                    SubmittedCandidate(
                        candidate_id=cid,
                        sequence=seq,
                        wt_lower_mut_UPPER=wt_mut,
                        genes=genes,
                        antigen_class=(row.get("antigen_class") or "").strip(),
                        mutation_summary=(row.get("mutation_summary") or "").strip(),
                        pipelines=(row.get("pipelines") or "").strip(),
                        sample=(row.get("sample") or "").strip(),
                        annotation_issue=issue,
                    )
                )
    return candidates


def accession_lookup_keys(accession: str) -> tuple[str, ...]:
    """Return raw and UniProt-unwrapped accession lookup keys (e.g. ``sp|<acc>|<entry>`` -> ``<acc>``)."""
    acc = accession.strip()
    if not acc:
        return ()
    parts = acc.split("|")
    if len(parts) >= 2 and parts[0].lower() in ("sp", "tr", "custom") and parts[1].strip():
        inner = parts[1].strip()
        if inner != acc:
            return (acc, inner)
    return (acc,)


def _is_custom_ms_row(
    row: MSDetectionRow,
    candidate_ids: set[str],
    reference_organisms: frozenset[str],
) -> bool:
    if any(key in candidate_ids for acc in row.accessions for key in accession_lookup_keys(acc)):
        return True
    if row.organisms:
        if any(org.lower() not in reference_organisms for org in row.organisms):
            return True
    return False


def verify_ms_detections(
    detections: Sequence[MSDetectionRow],
    candidates: Sequence[SubmittedCandidate],
    *,
    proteome: ReferenceProteome | None = None,
    wt_sequences: Sequence[str] | None = None,
    wt_fastas: Sequence[str | Path] = (),
    il_indistinguishable: bool = True,
    reference_organisms: frozenset[str] = DEFAULT_REFERENCE_ORGANISMS,
    intensity_columns: Sequence[str] = (),
    include_all_rows: bool = False,
) -> MSVerificationResult:
    """Verify MS detections for true mutant-residue/junction spanning and WT leakage.

    Parameters
    ----------
    detections:
        Parsed MS detection rows (e.g. from ``load_ms_detections``).
    candidates:
        Submitted ``tsamerge`` candidate peptides/proteins (with ``wt_lower_mut_UPPER``).
    proteome:
        Optional ``ReferenceProteome`` (e.g. multi-release PyEnsembl covering all
        annotated isoforms) for independent WT proteome verification.
    wt_sequences:
        Optional extra wild-type protein sequences to check against.
    wt_fastas:
        Optional FASTA files (e.g., Ensembl + UniProt isoforms) to check against.
    il_indistinguishable:
        Treat Isoleucine (``I``) and Leucine (``L``) as equivalent when checking WT
        proteome sequences (default ``True`` for MS proteomics).
    reference_organisms:
        Lowercased organism labels considered canonical background (default
        ``{"homo sapiens", "mus musculus"}``).
    include_all_rows:
        If ``False`` (default), evaluate only custom-mapped rows (rows referencing a
        submitted candidate ID or a non-reference organism). Set ``True`` to evaluate
        every row in ``detections``.
    """
    by_id: dict[str, list[SubmittedCandidate]] = {}
    by_seq: dict[str, list[SubmittedCandidate]] = {}
    for c in candidates:
        by_id.setdefault(c.candidate_id, []).append(c)
        by_seq.setdefault(c.sequence, []).append(c)

    candidate_id_set = set(by_id.keys())
    target_rows = [
        r
        for r in detections
        if include_all_rows or _is_custom_ms_row(r, candidate_id_set, reference_organisms)
    ]

    # Collect WT sequences once for O(|peptides| + |WT|) verification
    all_wt: list[str] = []
    if proteome is not None:
        all_wt.extend(proteome.all_wt_sequences)
    if wt_sequences:
        all_wt.extend(s.strip().upper() for s in wt_sequences if s and s.strip())
    for fa_path in wt_fastas:
        for _hdr, seq in read_fasta(fa_path):
            cleaned = seq.strip().upper().rstrip("*")
            if cleaned:
                all_wt.append(cleaned)

    wt_hit_peps: set[str] = set()
    if all_wt and target_rows:
        wt_hit_peps = find_canonical_wt_hits(
            [r.bare_peptide for r in target_rows],
            all_wt,
            il_indistinguishable=il_indistinguishable,
        )

    records: list[MSVerificationRecord] = []
    for row in target_rows:
        bare = row.bare_peptide
        flags: list[str] = []

        co_mapped_ref = any(org.lower() in reference_organisms for org in row.organisms)
        if co_mapped_ref:
            flags.append("co_mapped_reference_organism")

        in_wt_proteome = bare in wt_hit_peps
        if in_wt_proteome:
            flags.append("matches_wt_proteome")

        # Match mapped accessions first (including UniProt sp|ACC|ENTRY forms); fall back to exact sequence
        mapped_cands: list[SubmittedCandidate] = []
        seen_cand_objs: set[int] = set()
        for acc in dict.fromkeys(row.accessions):
            for key in accession_lookup_keys(acc):
                for c in by_id.get(key, ()):
                    if id(c) not in seen_cand_objs:
                        seen_cand_objs.add(id(c))
                        mapped_cands.append(c)
        if not mapped_cands and bare in by_seq:
            mapped_cands = list(by_seq[bare])

        non_none_vals = [v for v in row.intensities.values() if v is not None]
        mean_int = statistics.mean(non_none_vals) if non_none_vals else None

        if not mapped_cands:
            qc_status = "wt_proteome_match" if (in_wt_proteome or co_mapped_ref) else "unmapped_custom"
            records.append(
                MSVerificationRecord(
                    peptide_id=row.peptide_id,
                    bare_peptide=bare,
                    length=len(bare),
                    accessions=row.accessions,
                    matched_candidate_ids=(),
                    genes=row.genes,
                    organisms=row.organisms,
                    antigen_class="",
                    mutation_summary="",
                    pipelines="",
                    qc_status=qc_status,
                    qc_flags=tuple(flags),
                    matched_parent_sequence="",
                    matched_parent_wt_mut="",
                    detected_wt_lower_mut_UPPER="",
                    n_mutant_residues=0,
                    spans_junction=False,
                    n_replicates_detected=len(non_none_vals),
                    mean_intensity=mean_int,
                    intensities=dict(row.intensities),
                )
            )
            continue

        # Protein groups (e.g. Spectronaut PG.ProteinAccessions) often include sibling
        # isoforms that do not contain `bare`. When at least one mapped parent actually
        # contains `bare`, evaluate those containing parents rather than letting unrelated
        # protein-group siblings poison `unknown_ids` into `ambiguous_mapping`.
        containing_cands = [c for c in mapped_cands if bare in c.sequence]
        eval_cands = containing_cands if containing_cands else mapped_cands

        # Check every evaluated parent before selecting a representative for
        # display. An exact match must not hide a WT slice in a longer parent.
        matches: list[tuple[SubmittedCandidate, tuple[str, int, bool] | None]] = []
        spanning_ids: list[str] = []
        wt_ids: list[str] = []
        unknown_ids: list[str] = []
        for cand in eval_cands:
            if cand.annotation_issue:
                flags.append(cand.annotation_issue)
                sl = None
            else:
                sl = slice_wt_lower_mut_UPPER(cand.sequence, cand.wt_lower_mut_UPPER, bare)
            matches.append((cand, sl))
            if sl is None:
                unknown_ids.append(cand.candidate_id)
                if bare not in cand.sequence:
                    flags.append("sequence_not_in_mapped_parent")
                elif not cand.annotation_issue:
                    flags.append("no_wt_mut_annotation")
            elif sl[1] or sl[2]:
                spanning_ids.append(cand.candidate_id)
            else:
                wt_ids.append(cand.candidate_id)

        chosen_cand, chosen_slice = min(
            matches,
            key=lambda pair: (pair[1] is None, bare not in pair[0].sequence,
                              len(pair[0].sequence), pair[0].candidate_id),
        )
        is_exact = chosen_cand.sequence == bare
        if not is_exact and bare in chosen_cand.sequence:
            flags.append("cleaved_subpeptide")

        if chosen_slice is None:
            det_wt_mut = ""
            n_mut = 0
            spans_junc = False
            spans_any_mut = False
        else:
            det_wt_mut, n_mut, spans_junc = chosen_slice
            spans_any_mut = n_mut > 0 or spans_junc
            if not spans_any_mut:
                flags.append("spans_no_mutant_residue")

        # Determine final explicit QC status (strictly prioritizing WT-artifact detection)
        if spanning_ids and (wt_ids or unknown_ids):
            qc_status = "ambiguous_mapping"
            if wt_ids:
                flags.append("conflicting_wt_mutant_mappings")
            if unknown_ids:
                flags.append("unverified_alternative_mapping")
        elif chosen_slice is not None and not spans_any_mut:
            qc_status = "wt_flanking_subpeptide"
        elif in_wt_proteome or co_mapped_ref:
            qc_status = "wt_proteome_match"
        elif spans_any_mut:
            qc_status = "confirmed_mutant_exact" if is_exact else "confirmed_mutant_subpeptide"
        elif all(c.annotation_issue == "non_mutant_antigen_group" for c in eval_cands):
            qc_status = "non_mutant_target"
        else:
            # Parent lacked a collinear WT alignment or wt_lower_mut_UPPER annotation
            qc_status = "missing_wt_alignment"

        records.append(
            MSVerificationRecord(
                peptide_id=row.peptide_id,
                bare_peptide=bare,
                length=len(bare),
                accessions=row.accessions,
                matched_candidate_ids=tuple(c.candidate_id for c in mapped_cands),
                genes=chosen_cand.genes or row.genes,
                organisms=row.organisms,
                antigen_class=chosen_cand.antigen_class,
                mutation_summary=chosen_cand.mutation_summary,
                pipelines=chosen_cand.pipelines,
                qc_status=qc_status,
                qc_flags=tuple(dict.fromkeys(flags)),
                candidate_samples=tuple(sorted({c.sample for c in mapped_cands if c.sample})),
                mutant_spanning_ids=tuple(spanning_ids),
                wt_only_ids=tuple(wt_ids),
                unverified_ids=tuple(unknown_ids),
                matched_parent_sequence=chosen_cand.sequence,
                matched_parent_wt_mut=chosen_cand.wt_lower_mut_UPPER,
                detected_wt_lower_mut_UPPER=det_wt_mut,
                n_mutant_residues=n_mut,
                spans_junction=spans_junc,
                n_replicates_detected=len(non_none_vals),
                mean_intensity=mean_int,
                intensities=dict(row.intensities),
            )
        )

    return MSVerificationResult(
        records=records,
        total_ms_rows=len(detections),
        custom_ms_rows=len(target_rows),
        intensity_columns=tuple(intensity_columns),
    )


def _write_records_tsv(
    records: Iterable[MSVerificationRecord],
    path: Path,
    intensity_columns: Sequence[str],
) -> None:
    fields = [
        "peptide_id",
        "bare_peptide",
        "length",
        "qc_status",
        "qc_flags",
        "genes",
        "antigen_class",
        "mutation_summary",
        "pipelines",
        "detected_wt_lower_mut_UPPER",
        "n_mutant_residues",
        "spans_junction",
        "matched_parent_sequence",
        "matched_parent_wt_mut",
        "matched_candidate_ids",
        "candidate_samples",
        "mutant_spanning_ids",
        "wt_only_ids",
        "unverified_ids",
        "accessions",
        "organisms",
        "n_replicates_detected",
        "mean_intensity",
        *intensity_columns,
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for r in records:
            row: dict[str, str] = {
                "peptide_id": r.peptide_id,
                "bare_peptide": r.bare_peptide,
                "length": str(r.length),
                "qc_status": r.qc_status,
                "qc_flags": ";".join(r.qc_flags) if r.qc_flags else "none",
                "genes": r.genes,
                "antigen_class": r.antigen_class,
                "mutation_summary": r.mutation_summary,
                "pipelines": r.pipelines,
                "detected_wt_lower_mut_UPPER": r.detected_wt_lower_mut_UPPER,
                "n_mutant_residues": str(r.n_mutant_residues),
                "spans_junction": str(r.spans_junction),
                "matched_parent_sequence": r.matched_parent_sequence,
                "matched_parent_wt_mut": r.matched_parent_wt_mut,
                "matched_candidate_ids": ";".join(r.matched_candidate_ids),
                "candidate_samples": ";".join(r.candidate_samples),
                "mutant_spanning_ids": ";".join(r.mutant_spanning_ids),
                "wt_only_ids": ";".join(r.wt_only_ids),
                "unverified_ids": ";".join(r.unverified_ids),
                "accessions": ";".join(r.accessions),
                "organisms": ";".join(r.organisms),
                "n_replicates_detected": str(r.n_replicates_detected),
                "mean_intensity": "" if r.mean_intensity is None else f"{r.mean_intensity:.2f}",
            }
            for col in intensity_columns:
                val = r.intensities.get(col)
                row[col] = "" if val is None else f"{val:.2f}"
            writer.writerow(row)


def export_ms_verification_report(
    result: MSVerificationResult,
    output_dir: str | Path,
) -> Path:
    """Write full post-MS verification audit tables and JSON summary to ``output_dir``."""
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    _write_records_tsv(result.records, out / "ms_verification_all_custom.tsv", result.intensity_columns)
    _write_records_tsv(
        result.confirmed_mutant,
        out / "ms_verified_mutant_peptides.tsv",
        result.intensity_columns,
    )
    _write_records_tsv(
        result.excluded_artifacts,
        out / "ms_excluded_artifacts.tsv",
        result.intensity_columns,
    )
    (out / "ms_verification_summary.json").write_text(
        json.dumps(result.summary_dict(), indent=2) + "\n"
    )
    return out
