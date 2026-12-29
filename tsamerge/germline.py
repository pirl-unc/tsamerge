"""Patient-personalized germline (SNV, indel, SV) & normal self-proteome annotation and optional filtering.

Supports:
- ``--germline-vcf``: germline small variants (and SVs if present), translated
  into patient-specific coding self protein sequences via ``varcode`` / ``pyensembl``.
- ``--germline-sv-vcf``: germline structural variants (e.g. Manta ``diploidSV.vcf.gz``,
  Severus, Sniffles, Delly), both translated via ``varcode`` (``parse_structural_variants=True``)
  for germline-SV self-peptides (including germline fusions) and indexed by genomic interval /
  overlapping genes for structural overlap marking.
- ``--self-proteome-fasta``: any pre-translated patient-normal / germline / tissue-normal
  protein FASTA (works with zero optional dependencies).

Default policy is **mark-only** (``action="mark"``): germline-matching peptides and proteins
are explicitly annotated (``in_germline_self``, ``germline_self_sources``, ``germline_sv_overlap``,
``germline_flags``) rather than silently dropped. Pass ``action="filter"`` to exclude them
into ``audit/<sample>_excluded_germline_self.tsv``.
"""

from __future__ import annotations

import bisect
import gzip
import importlib
import re
import sqlite3
import tempfile
from collections import defaultdict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from .adapters import read_fasta
from .models import CanonicalProtein, PeptideRecord
from .peptides import find_canonical_wt_hits, find_substring_sources
from .taxonomy import AntigenClass

STRUCTURAL_ANTIGEN_CLASSES = frozenset({
    AntigenClass.GENE_FUSION,
    AntigenClass.NOVEL_SPLICE,
    AntigenClass.INFRAME_INDEL,
    AntigenClass.FRAMESHIFT,
    AntigenClass.NONCANONICAL_ORF,
})

_GENOMIC_VAR_RE = re.compile(
    r"(?:chr)?([0-9A-Za-z_.-]+):(\d+)(?:-(\d+))?(?::([ACGTNacgtn-]+)>([ACGTNacgtn-]+))?"
)
_HGVS_GENOMIC_RE = re.compile(
    r"(?<![A-Za-z0-9_])(?:chr)?(1\d|2[0-2]|[1-9]|X|Y|MT?|GL\d+\.\d+|KI\d+\.\d+)\s+g\.(\d+)(?:_(\d+))?(?:([ACGTNacgtn]+)>([ACGTNacgtn]+)|del([ACGTNacgtn]*)|ins([ACGTNacgtn]+))?",
    re.IGNORECASE,
)
_BND_MATE_RE = re.compile(r"[\[\]](?:chr)?([^:\[\]]+):(\d+)[\[\]]")


def _norm_contig(contig: str) -> str:
    c = contig.strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    if c.upper() == "M":
        return "MT"
    return c.upper()


def _parse_vcf_info(info: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for tok in info.split(";"):
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k] = v
        elif tok:
            out[tok] = "true"
    return out


def _open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.suffix == ".gz" else path.open("r", encoding="utf-8", errors="replace")


@dataclass(frozen=True)
class GermlineSV:
    """One germline structural variant (DEL, DUP, INS, INV, BND, CNV)."""

    sv_id: str
    sv_type: str
    chrom: str
    start: int
    end: int
    mate_chrom: str = ""
    mate_pos: int | None = None
    genes: tuple[str, ...] = ()

    def overlaps_locus(self, chrom: str, pos: int, *, pad_bp: int = 1000) -> bool:
        c = _norm_contig(chrom)
        if c == self.chrom and (self.start - pad_bp) <= pos <= (self.end + pad_bp):
            return True
        if self.mate_chrom and self.mate_pos is not None and c == self.mate_chrom:
            if (self.mate_pos - pad_bp) <= pos <= (self.mate_pos + pad_bp):
                return True
        return False

    def overlaps_fusion_genes(self, genes: Sequence[str]) -> bool:
        if not self.genes:
            return False
        parts = [p.upper() for g in genes for p in g.split("--") if p]
        if len(parts) < 2:
            return False
        gset = {g.upper() for g in self.genes if g}
        return len(set(parts) & gset) >= 2


@dataclass
class GermlineSelfContext:
    """Patient-personalized germline variants, germline SVs, and translated self-proteome sequences."""

    variant_keys: dict[tuple[str, int, str, str], str] = field(default_factory=dict)
    self_sequences: list[tuple[str, str]] = field(default_factory=list)
    structural_variants: list[GermlineSV] = field(default_factory=list)
    sources: list[str] = field(default_factory=list)

    @property
    def is_empty(self) -> bool:
        return not (self.variant_keys or self.self_sequences or self.structural_variants)

    @classmethod
    def from_sequences(
        cls,
        sequences: Iterable[tuple[str, str]],
        *,
        variant_keys: dict[tuple[str, int, str, str], str] | None = None,
        structural_variants: Sequence[GermlineSV] = (),
        sources: Sequence[str] = (),
    ) -> "GermlineSelfContext":
        cleaned = [(lbl, seq.strip().upper().rstrip("*")) for lbl, seq in sequences if seq and seq.strip()]
        return cls(
            variant_keys=dict(variant_keys or {}),
            self_sequences=cleaned,
            structural_variants=list(structural_variants),
            sources=list(sources),
        )

    @classmethod
    def from_inputs(
        cls,
        *,
        germline_vcfs: Sequence[str | Path] = (),
        germline_sv_vcfs: Sequence[str | Path] = (),
        self_proteome_fastas: Sequence[str | Path] = (),
        ensembl_release: int | None = None,
        only_passing: bool = True,
        translate_vcf_effects: bool = True,
        genome_fasta: str | Path | None = None,
        cache_fasta: str | Path | None = None,
    ) -> "GermlineSelfContext":
        """Build a ``GermlineSelfContext`` from germline VCFs, germline SV VCFs, and normal FASTAs.

        Delegates coding variant & structural variant protein translation to ``varcode``
        when ``translate_vcf_effects=True`` and ``ensembl_release`` is provided. Always
        parses exact germline variant coordinates, germline SV intervals/breakpoints, and
        ``self_proteome_fastas`` cleanly even without ``varcode``. If ``cache_fasta``
        is provided and exists, translated VCF self sequences are loaded from it instead
        of re-running ``varcode``; otherwise newly translated sequences are written there.
        """
        ctx = cls()

        # 1. Pre-translated patient-normal / germline self-proteome FASTAs
        for fa in self_proteome_fastas:
            p = Path(fa)
            ctx.sources.append(f"self_fasta:{p.name}")
            for hdr, seq in read_fasta(p):
                cleaned = seq.strip().upper().rstrip("*")
                if cleaned:
                    sid = hdr.split()[0]
                    ctx.self_sequences.append((f"self_fasta:{p.name}:{sid}", cleaned))

        # 2. Pure-Python fast parse of germline VCFs & germline SV VCFs for exact keys & SV records
        all_vcfs = [(Path(v), False) for v in germline_vcfs] + [(Path(v), True) for v in germline_sv_vcfs]
        for vpath, is_sv_file in all_vcfs:
            ctx.sources.append(f"{'germline_sv_vcf' if is_sv_file else 'germline_vcf'}:{vpath.name}")
            _parse_vcf_keys_and_svs(vpath, ctx, only_passing=only_passing, treat_as_sv=is_sv_file)

        # 3. Translate coding germline small variants & germline SVs via varcode (with optional FASTA cache)
        cache_path = Path(cache_fasta) if cache_fasta is not None else None
        if cache_path is not None and cache_path.is_file():
            for hdr, seq in read_fasta(cache_path):
                cleaned = seq.strip().upper().rstrip("*")
                if cleaned:
                    ctx.self_sequences.append((hdr.split()[0], cleaned))
            if (
                ensembl_release is not None
                and ctx.structural_variants
                and any(not sv.genes for sv in ctx.structural_variants)
            ):
                enrich_structural_variant_genes(ctx, ensembl_release=ensembl_release)
        elif translate_vcf_effects and all_vcfs and ensembl_release is not None:
            n_before = len(ctx.self_sequences)
            _translate_vcfs_with_varcode(
                all_vcfs,
                ctx,
                ensembl_release=ensembl_release,
                only_passing=only_passing,
                genome_fasta=genome_fasta,
            )
            if cache_path is not None:
                cache_path.parent.mkdir(parents=True, exist_ok=True)
                with cache_path.open("w") as handle:
                    for lbl, seq in ctx.self_sequences[n_before:]:
                        handle.write(f">{lbl}\n{seq}\n")

        return ctx


def _parse_vcf_keys_and_svs(
    vcf_path: Path,
    ctx: GermlineSelfContext,
    *,
    only_passing: bool = True,
    treat_as_sv: bool = False,
) -> None:
    with _open_text(vcf_path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            chrom, pos_s, vid, ref, alt_str, _qual, flt, info_str = parts[:8]
            if only_passing and flt not in (".", "PASS"):
                continue
            try:
                pos = int(pos_s)
            except ValueError:
                continue
            contig = _norm_contig(chrom)
            info = _parse_vcf_info(info_str)
            sv_type = info.get("SVTYPE", "").upper()
            genes_raw = info.get("GENE") or info.get("GENES") or info.get("SV_GENES") or ""
            info_genes = tuple(g.strip() for g in re.split(r"[,;|]+", genes_raw) if g.strip())

            for alt in alt_str.split(","):
                alt = alt.strip()
                if not alt or alt == ".":
                    continue
                is_symbolic = alt.startswith("<") or ("[" in alt) or ("]" in alt)
                is_large_indel = (not is_symbolic) and abs(len(alt) - len(ref)) >= 50
                if treat_as_sv or sv_type or is_symbolic or is_large_indel:
                    eff_type = sv_type
                    if not eff_type:
                        if alt.startswith("<"):
                            eff_type = alt.strip("<>").split(":")[0].upper()
                        elif "[" in alt or "]" in alt:
                            eff_type = "BND"
                        else:
                            eff_type = "INS" if len(alt) > len(ref) else "DEL"
                    try:
                        end = int(info["END"]) if "END" in info else pos + max(1, len(ref)) - 1
                    except ValueError:
                        end = pos + max(1, len(ref)) - 1
                    mate_chrom, mate_pos = "", None
                    m_bnd = _BND_MATE_RE.search(alt)
                    if m_bnd:
                        mate_chrom = _norm_contig(m_bnd.group(1))
                        mate_pos = int(m_bnd.group(2))
                    sv_id = vid if vid and vid != "." else f"{eff_type}:{contig}:{pos}-{end}"
                    ctx.structural_variants.append(
                        GermlineSV(
                            sv_id=sv_id,
                            sv_type=eff_type,
                            chrom=contig,
                            start=min(pos, end),
                            end=max(pos, end),
                            mate_chrom=mate_chrom,
                            mate_pos=mate_pos,
                            genes=info_genes,
                        )
                    )
                else:
                    ref_u, alt_u = ref.upper(), alt.upper()
                    label = f"germline_vcf:{vcf_path.name}:chr{contig}:{pos}:{ref_u}>{alt_u}"
                    ctx.variant_keys[(contig, pos, ref_u, alt_u)] = label
                    # Trim common suffix FIRST, then prefix (matching varcode / bcftools norm)
                    # for both indels and multi-allelic padded SNVs/MNVs.
                    if ref_u != alt_u and ref_u and alt_u:
                        r_trim, a_trim = ref_u, alt_u
                        while r_trim and a_trim and r_trim[-1] == a_trim[-1]:
                            r_trim, a_trim = r_trim[:-1], a_trim[:-1]
                        n_pre = 0
                        while n_pre < len(r_trim) and n_pre < len(a_trim) and r_trim[n_pre] == a_trim[n_pre]:
                            n_pre += 1
                        r_t, a_t = r_trim[n_pre:], a_trim[n_pre:]
                        t_pos = pos + n_pre
                        ctx.variant_keys.setdefault((contig, t_pos, r_t, a_t), label)
                        if not r_t and n_pre >= 1:
                            # Insertion convention: 1-based anchor position before inserted bases
                            ctx.variant_keys.setdefault((contig, pos + n_pre - 1, "", a_t), label)
                        if n_pre >= 1 and (not r_t or not a_t):
                            # Minimal 1-base left-anchored VCF indel representation
                            anchor = ref_u[n_pre - 1]
                            ctx.variant_keys.setdefault((contig, pos + n_pre - 1, anchor + r_t, anchor + a_t), label)


def _prefilter_vcf_to_cds(
    vcf_path: Path,
    genome: object,
    *,
    out_path: Path,
    only_passing: bool = True,
    pad_bp: int = 10,
) -> bool:
    """Fast O(log N) bulk SQLite CDS pre-filter so multi-million-variant WGS VCFs translate quickly.

    Returns True if pre-filtering was applied, False if the genome DB could not be queried.
    """
    db = getattr(genome, "db", None)
    db_path = getattr(db, "local_db_path", None)
    if not db_path or not Path(db_path).is_file():
        return False

    conn = sqlite3.connect(db_path)
    raw_cds: dict[str, list[tuple[int, int]]] = defaultdict(list)
    try:
        for seqname, start, end in conn.execute("SELECT seqname, start, end FROM cds"):
            raw_cds[_norm_contig(str(seqname))].append((int(start) - pad_bp, int(end) + pad_bp))
    finally:
        conn.close()

    cds_starts: dict[str, list[int]] = {}
    cds_ends: dict[str, list[int]] = {}
    for contig, ivs in raw_cds.items():
        ivs.sort()
        merged: list[tuple[int, int]] = []
        for s, e in ivs:
            if merged and s <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        cds_starts[contig] = [x[0] for x in merged]
        cds_ends[contig] = [x[1] for x in merged]

    def _in_cds(contig: str, pos: int) -> bool:
        starts = cds_starts.get(contig)
        if not starts:
            return False
        i = bisect.bisect_right(starts, pos) - 1
        return i >= 0 and pos <= cds_ends[contig][i]

    with _open_text(vcf_path) as fin, out_path.open("w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
                continue
            parts = line.split("\t", 8)
            if len(parts) < 7:
                continue
            chrom, pos_s, _vid, ref, alt, _q, flt = parts[:7]
            if only_passing and flt not in (".", "PASS"):
                continue
            # Always keep symbolic SVs or large indels; CDS-filter small variants
            if alt.startswith("<") or "[" in alt or "]" in alt or len(ref) >= 50 or len(alt) >= 50:
                fout.write(line)
                continue
            try:
                pos = int(pos_s)
            except ValueError:
                continue
            c_norm = _norm_contig(chrom)
            if _in_cds(c_norm, pos) or (len(ref) > 1 and _in_cds(c_norm, pos + len(ref) - 1)):
                fout.write(line)
    return True


def _translate_vcfs_with_varcode(
    vcfs: Sequence[tuple[Path, bool]],
    ctx: GermlineSelfContext,
    *,
    ensembl_release: int,
    only_passing: bool = True,
    genome_fasta: str | Path | None = None,
) -> None:
    try:
        varcode = importlib.import_module("varcode")
        EnsemblRelease = importlib.import_module("pyensembl").EnsemblRelease
    except ImportError as exc:
        raise ImportError(
            "varcode and pyensembl are required to translate germline VCFs into self protein sequences. "
            "Install with `pip install 'tsamerge[germline]'` or provide --self-proteome-fasta."
        ) from exc

    genome = EnsemblRelease(ensembl_release)
    seen_seqs: set[str] = {s for _, s in ctx.self_sequences}
    sv_genes_by_key: dict[tuple[str, int], set[str]] = defaultdict(set)

    with tempfile.TemporaryDirectory() as td:
        for idx, (vpath, is_sv_file) in enumerate(vcfs):
            load_path = vpath
            if not is_sv_file:
                prefiltered = Path(td) / f"coding_{idx}.vcf"
                if _prefilter_vcf_to_cds(vpath, genome, out_path=prefiltered, only_passing=only_passing):
                    load_path = prefiltered
            if genome_fasta is not None:
                vc = varcode.load_vcf(
                    str(load_path),
                    genome=genome,
                    only_passing=only_passing,
                    parse_structural_variants=True,
                    genome_fasta=str(genome_fasta),
                )
            else:
                vc = varcode.load_vcf(
                    str(load_path),
                    genome=genome,
                    only_passing=only_passing,
                    parse_structural_variants=True,
                )

            # Populate overlapping gene names onto parsed GermlineSV records (skip decoy/unplaced contigs)
            for v in vc:
                if type(v).__name__ == "StructuralVariant":
                    try:
                        gnames = [g for g in (getattr(v, "gene_names", None) or []) if g]
                    except Exception:
                        continue
                    if gnames:
                        c = _norm_contig(str(v.contig))
                        sv_genes_by_key[(c, int(v.start))].update(gnames)

            effs = vc.effects().drop_silent_and_noncoding()
            for eff in effs:
                mseq = getattr(eff, "mutant_protein_sequence", None)
                if not mseq:
                    continue
                cleaned = str(mseq).strip().upper().rstrip("*")
                if not cleaned or cleaned in seen_seqs:
                    continue
                seen_seqs.add(cleaned)
                gene = getattr(eff, "gene_name", None) or "unknown"
                desc = getattr(eff, "short_description", None) or type(eff).__name__
                prefix = "germline_sv" if is_sv_file or type(getattr(eff, "variant", None)).__name__ == "StructuralVariant" else "germline_vcf"
                ctx.self_sequences.append((f"{prefix}:{gene}:{desc}", cleaned))

    if sv_genes_by_key:
        updated_svs: list[GermlineSV] = []
        for sv in ctx.structural_variants:
            extra = sv_genes_by_key.get((sv.chrom, sv.start))
            if extra:
                merged_genes = tuple(sorted(set(sv.genes) | extra))
                updated_svs.append(
                    GermlineSV(
                        sv_id=sv.sv_id,
                        sv_type=sv.sv_type,
                        chrom=sv.chrom,
                        start=sv.start,
                        end=sv.end,
                        mate_chrom=sv.mate_chrom,
                        mate_pos=sv.mate_pos,
                        genes=merged_genes,
                    )
                )
            else:
                updated_svs.append(sv)
        ctx.structural_variants = updated_svs


def enrich_structural_variant_genes(
    ctx: GermlineSelfContext,
    *,
    ensembl_release: int,
) -> None:
    """Populate missing ``GermlineSV.genes`` via ``pyensembl`` (used when FASTA cache skips varcode)."""
    try:
        EnsemblRelease = importlib.import_module("pyensembl").EnsemblRelease
    except ImportError:
        return
    try:
        genome = EnsemblRelease(ensembl_release)
        if getattr(genome, "db", None) is None:
            return
    except Exception:
        return

    updated: list[GermlineSV] = []
    for sv in ctx.structural_variants:
        if sv.genes:
            updated.append(sv)
            continue
        found_genes: set[str] = set()
        for contig, s_pos, e_pos in (
            (sv.chrom, sv.start, sv.end),
            *(([(sv.mate_chrom, sv.mate_pos, sv.mate_pos)] if sv.mate_chrom and sv.mate_pos is not None else [])),
        ):
            try:
                gnames = genome.gene_names_at_locus(contig=contig, position=s_pos, end=e_pos)
            except Exception:
                gnames = []
            for gn in gnames or ():
                if gn:
                    found_genes.add(str(gn))
        if found_genes:
            updated.append(
                GermlineSV(
                    sv_id=sv.sv_id,
                    sv_type=sv.sv_type,
                    chrom=sv.chrom,
                    start=sv.start,
                    end=sv.end,
                    mate_chrom=sv.mate_chrom,
                    mate_pos=sv.mate_pos,
                    genes=tuple(sorted(found_genes)),
                )
            )
        else:
            updated.append(sv)
    ctx.structural_variants = updated


def _extract_genomic_loci(text: str) -> list[tuple[str, int, str, str]]:
    """Parse ``chr1:12345:A>G``, ``chr1:12345-12400``, and HGVS ``chr2 g.197402055G>A`` tokens."""
    out: list[tuple[str, int, str, str]] = []
    if not text or text == "not_reported":
        return out
    seen: set[tuple[str, int, str, str]] = set()
    for m in _GENOMIC_VAR_RE.finditer(text):
        contig = _norm_contig(m.group(1))
        pos = int(m.group(2))
        end_s = m.group(3)
        ref_raw = (m.group(4) or "").upper()
        alt_raw = (m.group(5) or "").upper()
        ref = "" if ref_raw == "-" else ref_raw
        alt = "" if alt_raw == "-" else alt_raw
        key = (contig, pos, ref, alt)
        if key not in seen:
            seen.add(key)
            out.append(key)
        if end_s and not (ref or alt):
            end_key = (contig, int(end_s), "", "")
            if end_key not in seen:
                seen.add(end_key)
                out.append(end_key)
    for m in _HGVS_GENOMIC_RE.finditer(text):
        contig = _norm_contig(m.group(1))
        pos = int(m.group(2))
        end_s = m.group(3)
        if m.group(4) and m.group(5):
            ref, alt = m.group(4).upper(), m.group(5).upper()
        elif m.group(6) is not None:
            ref, alt = m.group(6).upper(), ""
        elif m.group(7) is not None:
            ref, alt = "", m.group(7).upper()
        else:
            ref, alt = "", ""
        key = (contig, pos, ref, alt)
        if key not in seen:
            seen.add(key)
            out.append(key)
        if end_s and not (ref or alt):
            end_key = (contig, int(end_s), "", "")
            if end_key not in seen:
                seen.add(end_key)
                out.append(end_key)
    return out


def apply_germline_checks(
    proteins: Sequence[CanonicalProtein],
    peptides: Sequence[PeptideRecord],
    germline_ctx: GermlineSelfContext,
    *,
    action: str = "mark",
    il_indistinguishable: bool = False,
    breakpoint_pad_bp: int = 1000,
) -> tuple[list[PeptideRecord], list[PeptideRecord]]:
    """Mark (default) or filter germline variant, germline SV, and patient-self proteome hits.

    Parameters
    ----------
    action : ``"mark"`` or ``"filter"``
        - ``"mark"`` (default): keeps all proteins and peptides, populating
          ``prot.germline_flags``, ``pep.in_germline_self``, ``pep.germline_self_sources``,
          and ``pep.germline_sv_overlap`` so germline leakage is visible in outputs.
        - ``"filter"``: returns ``(kept_peptides, excluded_germline_peptides)`` with
          germline-self-matched or germline-variant/SV-flagged peptides separated for
          auditing in ``audit/<sample>_excluded_germline_self.tsv``.
    """
    if action not in ("mark", "filter"):
        raise ValueError(f"Unsupported germline action {action!r}; expected 'mark' or 'filter'")
    if germline_ctx.is_empty:
        return list(peptides), []

    # 1. Protein-level germline coordinate & germline SV overlap checks
    prot_by_id: dict[str, CanonicalProtein] = {}
    for prot in proteins:
        prot_by_id[prot.seq_id] = prot
        gflags: list[str] = list(prot.germline_flags)

        # Collect candidate genomic variants across protein summary and raw members
        cand_texts = [prot.genomic_variant] + [m.genomic_variant for m in prot.exact_members + prot.collapsed_substrings]
        loci: list[tuple[str, int, str, str]] = []
        for txt in cand_texts:
            loci.extend(_extract_genomic_loci(txt))

        # Exact germline small-variant coordinate match (supports both VCF-anchored and trimmed indels)
        for contig, pos, ref, alt in loci:
            if (ref or alt) and (contig, pos, ref, alt) in germline_ctx.variant_keys:
                flag = f"germline_variant_match:{germline_ctx.variant_keys[(contig, pos, ref, alt)]}"
                if flag not in gflags:
                    gflags.append(flag)

        # Germline SV overlap for structural / non-SNV antigen classes
        if germline_ctx.structural_variants and prot.antigen_class in STRUCTURAL_ANTIGEN_CLASSES:
            for sv in germline_ctx.structural_variants:
                matched_sv = False
                if prot.antigen_class == AntigenClass.GENE_FUSION and sv.overlaps_fusion_genes(prot.genes):
                    matched_sv = True
                else:
                    for contig, pos, _ref, _alt in loci:
                        if sv.overlaps_locus(contig, pos, pad_bp=breakpoint_pad_bp):
                            matched_sv = True
                            break
                if matched_sv:
                    flag = f"germline_sv_overlap:{sv.sv_type}:{sv.sv_id}"
                    if flag not in gflags:
                        gflags.append(flag)

        prot.germline_flags = gflags

    # 2. Peptide-level patient-self proteome subtraction/marking
    peps_to_check = [
        pr.peptide
        for pr in peptides
        if pr.antigen_class.subtract_canonical_wt_peptides
    ]
    self_seqs_only = [s for _, s in germline_ctx.self_sequences]
    hit_peps = (
        find_canonical_wt_hits(peps_to_check, self_seqs_only, il_indistinguishable=il_indistinguishable)
        if peps_to_check and self_seqs_only
        else set()
    )

    # Resolve exact source labels ONLY for the small subset of hit peptides
    hit_sources: dict[str, tuple[str, ...]] = {}
    if hit_peps:
        norm_hits = {p: (p.replace("I", "L") if il_indistinguishable else p) for p in hit_peps}
        labeled_norm = [
            (label, seq.replace("I", "L") if il_indistinguishable else seq)
            for label, seq in germline_ctx.self_sequences
        ]
        by_key = find_substring_sources(list(norm_hits.values()), labeled_norm, max_sources=5)
        hit_sources = {p: by_key[k] for p, k in norm_hits.items() if k in by_key}

    kept: list[PeptideRecord] = []
    excluded: list[PeptideRecord] = []

    for pr in peptides:
        owner_gflags: list[str] = []
        owner_sv_flags: list[str] = []
        owner_allele_loci: list[tuple[str, int, str, str]] = []
        for cid in pr.canonical_protein_ids:
            owner = prot_by_id.get(cid)
            if owner is not None:
                for gf in owner.germline_flags:
                    if gf not in owner_gflags:
                        owner_gflags.append(gf)
                    if gf.startswith("germline_sv_overlap:") and gf not in owner_sv_flags:
                        owner_sv_flags.append(gf)
                for txt in [owner.genomic_variant] + [
                    m.genomic_variant for m in owner.exact_members + owner.collapsed_substrings
                ]:
                    for loc in _extract_genomic_loci(txt):
                        if (loc[2] or loc[3]) and loc not in owner_allele_loci:
                            owner_allele_loci.append(loc)

        in_self = pr.peptide in hit_peps
        sources = list(hit_sources.get(pr.peptide, ()))
        if pr.antigen_class.subtract_canonical_wt_peptides:
            pep_loci = [loc for loc in _extract_genomic_loci(pr.genomic_variant) if loc[2] or loc[3]]
            if not pep_loci and pr.antigen_class is not AntigenClass.CIS_MNV_PHASED and len(owner_allele_loci) == 1:
                pep_loci = owner_allele_loci
            # Only infer germline-self from coordinate match when every locus supporting
            # this peptide is a known germline variant (never poison cis-phased or
            # multi-variant proteins carrying an unlinked somatic mutation).
            if pep_loci and all(loc in germline_ctx.variant_keys for loc in pep_loci):
                in_self = True
                for loc in pep_loci:
                    gf = f"germline_variant_match:{germline_ctx.variant_keys[loc]}"
                    if gf not in sources:
                        sources.append(gf)

        pr.in_germline_self = in_self
        pr.germline_self_sources = tuple(sources)
        pr.germline_sv_overlap = tuple(owner_sv_flags)

        if action == "filter" and (pr.in_germline_self or pr.germline_sv_overlap):
            excluded.append(pr)
        else:
            kept.append(pr)

    return kept, excluded
