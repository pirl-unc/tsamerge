"""Explicit QC & artifact flagging for merged TSA proteins.

Flags are attached explicitly (never silently deleted without audit trail),
enabling clean ``flags=none`` partner deliveries alongside an auditable
``audit/excluded_artifacts.tsv`` ledger.
"""

from __future__ import annotations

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
) -> list[CanonicalProtein]:
    """Attach explicit QC flags in-place and return the protein list.

    Flags applied:
    - ``mhc_paralog_noise``: single-pipeline mutant calls in polymorphic MHC or
      known segmental-duplication paralog noise genes (e.g., ``HLA-*``,
      ``NPIPB*``, ``CCHCR1``, ``MICB``, ``ZNF717``). Never flags non-mutant
      ``viral`` / ``cta`` / ``erv`` antigens.
    - ``unphased_single_snv``: a single-SNV protein supported solely by
      ``unphased_pipelines`` (default: ``("pVACseq",)``) or
      ``unphased_orf_methods`` (e.g. ``("varcode",)`` resolved via ``runs``)
      in a gene where another canonical protein already carries a cis-phased
      MNV or cis-germline haplotype (``AntigenClass.CIS_MNV_PHASED``).
    """
    prot_list = list(proteins)
    unphased_set = {p.strip() for p in unphased_pipelines if str(p).strip()}
    unphased_orfs = {normalize_orf_method(m) for m in (unphased_orf_methods or ()) if str(m).strip()}
    reg = RunRegistry(runs or ())
    phased_genes: set[str] = set()
    for p in prot_list:
        if p.antigen_class is AntigenClass.CIS_MNV_PHASED:
            phased_genes.update(p.genes)

    def _is_unphased_run(rid: str) -> bool:
        if rid in unphased_set:
            return True
        if unphased_orfs:
            orf = reg.get_or_infer(rid).orf_method
            if orf and orf in unphased_orfs:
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
                and any(g in phased_genes for g in p.genes)
            ):
                if "unphased_single_snv" not in p.flags:
                    p.flags.append("unphased_single_snv")

    return prot_list
