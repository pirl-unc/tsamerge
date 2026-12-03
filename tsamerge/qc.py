"""Explicit QC & artifact flagging for merged TSA proteins.

Flags are attached explicitly (never silently deleted without audit trail),
enabling clean ``flags=none`` partner deliveries alongside an auditable
``audit/excluded_artifacts.tsv`` ledger.
"""

from __future__ import annotations

from typing import Iterable

from .models import CanonicalProtein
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
) -> list[CanonicalProtein]:
    """Attach explicit QC flags in-place and return the protein list.

    Flags applied:
    - ``mhc_paralog_noise``: single-pipeline mutant calls in polymorphic MHC or
      known segmental-duplication paralog noise genes (e.g., ``HLA-*``,
      ``NPIPB*``, ``CCHCR1``, ``MICB``, ``ZNF717``). Never flags non-mutant
      ``viral`` / ``cta`` / ``erv`` antigens.
    - ``unphased_single_snv``: a ``pVACseq``-only single-SNV protein in a gene
      where another canonical protein already carries a cis-phased MNV or
      cis-germline haplotype (``AntigenClass.CIS_MNV_PHASED``) from an
      RNA/long-read-phased pipeline.
    """
    prot_list = list(proteins)
    phased_genes: set[str] = set()
    for p in prot_list:
        if p.antigen_class is AntigenClass.CIS_MNV_PHASED:
            phased_genes.update(p.genes)

    for p in prot_list:
        if flag_mhc_paralog_noise and p.antigen_class.is_mutant:
            if any(
                is_mhc_paralog_noise_gene(g, exact_genes=mhc_paralog_genes, prefixes=mhc_paralog_prefixes)
                for g in p.genes
            ):
                if "mhc_paralog_noise" not in p.flags:
                    p.flags.append("mhc_paralog_noise")

        if flag_unphased_single_snv and p.antigen_class is AntigenClass.MISSENSE_SNV:
            if p.pipelines == ("pVACseq",) and any(g in phased_genes for g in p.genes):
                if "unphased_single_snv" not in p.flags:
                    p.flags.append("unphased_single_snv")

    return prot_list
