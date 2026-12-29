"""Tests for antigen groups, fine-grained classes, presets, and granular filters."""

import pytest

from tsamerge.taxonomy import (
    AntigenClass,
    AntigenFilter,
    AntigenGroup,
    parse_antigen_class,
    pick_primary_class,
)


def test_mutant_only_preset_excludes_cta_viral_and_erv():
    flt = AntigenFilter.build(preset="mutant-only")
    assert flt.accepts(AntigenClass.MISSENSE_SNV)
    assert flt.accepts(AntigenClass.CIS_MNV_PHASED)
    assert flt.accepts(AntigenClass.FRAMESHIFT)
    assert flt.accepts(AntigenClass.GENE_FUSION)
    assert flt.accepts(AntigenClass.NOVEL_SPLICE)
    assert flt.accepts(AntigenClass.MITOCHONDRIAL)
    assert flt.accepts(AntigenClass.NONCANONICAL_ORF)
    assert not flt.accepts(AntigenClass.CTA)
    assert not flt.accepts(AntigenClass.CTA_ALT_ISOFORM)
    assert not flt.accepts(AntigenClass.VIRAL)
    assert not flt.accepts(AntigenClass.ERV)


def test_granular_include_and_exclude_combinations():
    # Mutant + viral, minus novel splices and ncORFs
    flt = AntigenFilter.build(
        include_groups=["mutant", AntigenGroup.VIRAL],
        exclude_classes=["novel_splice", AntigenClass.NONCANONICAL_ORF],
    )
    assert flt.accepts(AntigenClass.MISSENSE_SNV)
    assert flt.accepts(AntigenClass.VIRAL)
    assert not flt.accepts(AntigenClass.CTA)
    assert not flt.accepts(AntigenClass.NOVEL_SPLICE)
    assert not flt.accepts(AntigenClass.NONCANONICAL_ORF)

    # Fine-grained explicit classes only
    fine = AntigenFilter.build(include_classes=["gene_fusion", "viral", "cta"])
    assert fine.allowed_classes == frozenset({
        AntigenClass.GENE_FUSION,
        AntigenClass.VIRAL,
        AntigenClass.CTA,
    })


def test_cta_does_not_subtract_canonical_wt_peptides():
    assert AntigenClass.CTA.subtract_canonical_wt_peptides is False
    assert AntigenClass.VIRAL.subtract_canonical_wt_peptides is True
    assert AntigenClass.ERV.subtract_canonical_wt_peptides is True
    assert AntigenClass.MISSENSE_SNV.subtract_canonical_wt_peptides is True


def test_alias_parsing_and_primary_class_priority():
    assert parse_antigen_class("Canonical Missense SNV") is AntigenClass.MISSENSE_SNV
    assert parse_antigen_class("uORF") is AntigenClass.NONCANONICAL_ORF
    assert parse_antigen_class("HERV") is AntigenClass.ERV
    assert parse_antigen_class("virus") is AntigenClass.VIRAL
    assert parse_antigen_class("CTA") is AntigenClass.CTA
    assert pick_primary_class([AntigenClass.MISSENSE_SNV, AntigenClass.GENE_FUSION]) is AntigenClass.GENE_FUSION
    with pytest.raises(ValueError, match="Unknown preset"):
        AntigenFilter.build(preset="nonexistent")


def test_erv_parsing_requires_word_boundaries():
    """Regression (#43): substrings like 'conserved' or 'observed' must not classify as ERV."""
    assert parse_antigen_class("conserved_orf") is AntigenClass.NONCANONICAL_ORF
    assert parse_antigen_class("observed_snv") is AntigenClass.MISSENSE_SNV
    assert parse_antigen_class("ERV") is AntigenClass.ERV
    assert parse_antigen_class("HERV-K") is AntigenClass.ERV
    assert parse_antigen_class("endogenous retrovirus") is AntigenClass.ERV
