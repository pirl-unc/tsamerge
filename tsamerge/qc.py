"""Explicit QC & artifact flagging for merged TSA proteins.

Flags are attached explicitly (never silently deleted without audit trail),
enabling clean ``flags=none`` partner deliveries alongside an auditable
``audit/excluded_artifacts.tsv`` ledger.
"""

from __future__ import annotations

import re
from collections import defaultdict
from collections.abc import Iterable, Sequence

from .models import CanonicalProtein
from .runs import RunRegistry, SourceRun, normalize_orf_method
from .taxonomy import AntigenClass

DEFAULT_MHC_PARALOG_NOISE_GENES: frozenset[str] = frozenset({
    "HLA-A", "HLA-B", "HLA-C", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1",
    "HLA-DRA", "HLA-DRB1", "HLA-DRB3", "HLA-DRB4", "HLA-DRB5", "HLA-E", "HLA-F", "HLA-G",
    "MICB", "MICA", "CCHCR1", "ZNF717",
})

DEFAULT_MHC_PARALOG_PREFIXES: tuple[str, ...] = ("HLA-", "NPIPB")

_QC_GENOMIC_LOCUS_RE = re.compile(
    r"(?<![A-Za-z0-9_])(?:chr)?(1\d|2[0-2]|[1-9]|X|Y|MT?)(?::|\s+g\.)(\d+)",
    re.IGNORECASE,
)
_QC_AA_POS_RE = re.compile(r"p\.[A-Za-z*]+(\d+)")


def _extract_protein_genomic_positions(p: CanonicalProtein) -> set[tuple[str, int]]:
    out: set[tuple[str, int]] = set()
    for txt in (p.genomic_variant, *(m.genomic_variant for m in p.exact_members)):
        if not txt or txt == "not_reported":
            continue
        for m in _QC_GENOMIC_LOCUS_RE.finditer(txt):
            contig = m.group(1).upper()
            if contig == "MT":
                contig = "M"
            out.add((contig, int(m.group(2))))
    return out


def _extract_protein_aa_positions(p: CanonicalProtein) -> set[int]:
    out: set[int] = set()
    for txt in (p.protein_change, *(m.protein_change for m in p.exact_members)):
        if not txt or txt == "not_reported":
            continue
        for m in _QC_AA_POS_RE.finditer(txt):
            out.add(int(m.group(1)))
    return out


def is_mhc_paralog_noise_gene(
    gene: str,
    *,
    exact_genes: frozenset[str] = DEFAULT_MHC_PARALOG_NOISE_GENES,
    prefixes: tuple[str, ...] = DEFAULT_MHC_PARALOG_PREFIXES,
) -> bool:
    """Return True if a gene belongs to highly polymorphic MHC/paralog noise loci."""
    g = gene.strip().upper()
    return g in exact_genes or any(g.startswith(p) for p in prefixes)


def flag_artifacts(
    proteins: Iterable[CanonicalProtein],
    *,
    flag_mhc_paralog_noise: bool = True,
    flag_unphased_single_snv: bool = True,
    mhc_paralog_genes: frozenset[str] = DEFAULT_MHC_PARALOG_NOISE_GENES,
    mhc_paralog_prefixes: tuple[str, ...] = DEFAULT_MHC_PARALOG_PREFIXES,
    runs: Sequence[SourceRun] | None = None,
    unphased_pipelines: Sequence[str] = ("pVACseq",),
    unphased_orf_methods: Sequence[str] | None = None,
    phased_window_bp: int = 45,
    phased_window_aa: int = 15,
) -> list[CanonicalProtein]:
    """Attach explicit QC flags in-place and return the protein list.

    Flags applied:
    - ``mhc_paralog_noise``: mutant calls in polymorphic MHC or known
      segmental-duplication paralog noise genes (e.g., ``HLA-*``, ``NPIPB*``,
      ``CCHCR1``, ``MICB``, ``ZNF717``). Never flags non-mutant ``viral`` /
      ``cta`` / ``erv`` antigens.
    - ``unphased_single_snv``: a single-SNV protein supported solely by
      ``unphased_pipelines`` (default: ``("pVACseq",)``) or
      ``unphased_orf_methods`` (e.g. ``("varcode",)`` resolved via ``runs``)
      within ``phased_window_bp`` / ``phased_window_aa`` of a cis-phased MNV
      or cis-germline haplotype (``AntigenClass.CIS_MNV_PHASED``) in the same
      gene (falling back to gene-level matching when coordinates are absent).
    """
    prot_list = list(proteins)
    unphased_set = {p.strip() for p in unphased_pipelines if str(p).strip()}
    unphased_orfs = {normalize_orf_method(m) for m in (unphased_orf_methods or ()) if str(m).strip()}
    reg = RunRegistry(runs or ())
    phased_genes: set[str] = set()
    phased_loci_by_gene: dict[str, set[tuple[str, int]]] = defaultdict(set)
    phased_aa_by_gene: dict[str, set[int]] = defaultdict(set)
    for p in prot_list:
        if p.antigen_class is AntigenClass.CIS_MNV_PHASED:
            g_loci = _extract_protein_genomic_positions(p)
            g_aa = _extract_protein_aa_positions(p)
            for g in p.genes:
                phased_genes.add(g)
                phased_loci_by_gene[g].update(g_loci)
                phased_aa_by_gene[g].update(g_aa)

    def _is_unphased_run(rid: str) -> bool:
        if rid in unphased_set:
            return True
        if unphased_orfs:
            orf = reg.get_or_infer(rid).orf_method
            if orf and orf in unphased_orfs:
                return True
        return False

    def _overlaps_phased_locus(p: CanonicalProtein) -> bool:
        shared_genes = [g for g in p.genes if g in phased_genes]
        if not shared_genes:
            return False
        p_loci = _extract_protein_genomic_positions(p)
        p_aa = _extract_protein_aa_positions(p)
        for g in shared_genes:
            g_loci = phased_loci_by_gene.get(g)
            if p_loci and g_loci:
                if any(
                    c1 == c2 and abs(pos1 - pos2) <= phased_window_bp
                    for c1, pos1 in p_loci
                    for c2, pos2 in g_loci
                ):
                    return True
                continue
            g_aa = phased_aa_by_gene.get(g)
            if p_aa and g_aa:
                if any(abs(a1 - a2) <= phased_window_aa for a1 in p_aa for a2 in g_aa):
                    return True
                continue
            return True
        return False

    for p in prot_list:
        if flag_mhc_paralog_noise and p.antigen_class.is_mutant:
            if any(
                is_mhc_paralog_noise_gene(g, exact_genes=mhc_paralog_genes, prefixes=mhc_paralog_prefixes)
                for g in p.genes
            ):
                if "mhc_paralog_noise" not in p.flags:
                    p.flags.append("mhc_paralog_noise")

        if flag_unphased_single_snv and (unphased_set or unphased_orfs) and p.antigen_class is AntigenClass.MISSENSE_SNV:
            if (
                p.pipelines
                and all(_is_unphased_run(rid) for rid in p.pipelines)
                and _overlaps_phased_locus(p)
            ):
                if "unphased_single_snv" not in p.flags:
                    p.flags.append("unphased_single_snv")

    return prot_list
