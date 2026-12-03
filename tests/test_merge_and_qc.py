"""Tests for exact + substring deduplication, antigen filtering, and QC flagging."""

from tsamerge.merge import merge_sources
from tsamerge.models import SourceRecord
from tsamerge.qc import flag_artifacts
from tsamerge.taxonomy import AntigenClass, AntigenFilter


def test_exact_and_substring_collapse_with_full_provenance():
    full_seq = "MRDPGAAAPLSSLGLCALVLVDMRRFSYSERPIIFLSGCYFMVAVAHVAGFLLEDRAVCVERFS"
    lens_window = "LVDMRRFSYSERPIIFLSGCYFM"
    recs = [
        SourceRecord("Exacto", "exacto|1", full_seq, "FZD7", AntigenClass.MISSENSE_SNV, protein_change="p.P285S"),
        SourceRecord("Isovar", "iso_1", full_seq, "FZD7", AntigenClass.MISSENSE_SNV, genomic_variant="chr2:202035500:C>T", protein_change="p.P285S"),
        SourceRecord("pVACseq", "pvac:MT.1.FZD7", full_seq, "FZD7", AntigenClass.MISSENSE_SNV, protein_change="p.P285S"),
        SourceRecord("LENS", "lens:CAND_1", lens_window, "FZD7", AntigenClass.MISSENSE_SNV, genomic_variant="chr2:202035500:C>T"),
    ]
    res = merge_sources(recs, sample_id="COLO829")
    assert len(res.proteins) == 1
    p = res.proteins[0]
    assert p.sequence == full_seq
    assert p.pipelines == ("Exacto", "Isovar", "pVACseq", "LENS")
    assert len(p.exact_members) == 3
    assert len(p.collapsed_substrings) == 1
    assert p.genomic_variant == "chr2:202035500:C>T"
    resolutions = {e.pipeline: e.resolution for e in res.provenance}
    assert resolutions == {
        "Exacto": "canonical",
        "Isovar": "exact_duplicate_of",
        "pVACseq": "exact_duplicate_of",
        "LENS": "substring_of",
    }


def test_qc_flags_unphased_single_snv_and_mhc_paralog_noise_without_touching_viral():
    recs = [
        # Cis-phased MNV in KATNA1 (clean)
        SourceRecord("Isovar", "iso_katna1", "MAAAAAPPPPEFFKGIRRLWKARFYGGGG", "KATNA1", AntigenClass.CIS_MNV_PHASED),
        # Unphased pVACseq-only single-SNV artifact in same gene KATNA1 (should be flagged!)
        SourceRecord("pVACseq", "pvac:MT.906.KATNA1", "MAAAAAPPPPEFFKGIRRSWKARFYGGGG", "KATNA1", AntigenClass.MISSENSE_SNV),
        # MHC paralog noise (HLA-DRB1 mutant call -> flagged!)
        SourceRecord("Exacto", "exacto|46462", "MVCLKLPGGSCMTALTVTLMVLSSPLALS", "HLA-DRB1", AntigenClass.MISSENSE_SNV),
        # Viral antigen (never flagged as MHC paralog noise!)
        SourceRecord("Isovar", "isovar_viral_1", "MHQKRTAMFQDPQERPRKLPQLCTELQTTI", "HPV16", AntigenClass.VIRAL),
    ]
    res = merge_sources(recs, sample_id="COLO829", antigen_filter=AntigenFilter.build(preset="all-tsa"))
    flag_artifacts(res.proteins)
    by_gene = {p.genes[0]: p for p in res.proteins}
    assert by_gene["KATNA1"].is_clean or any(not p.is_clean for p in res.proteins if "KATNA1" in p.genes)
    katna_flagged = [p for p in res.proteins if "KATNA1" in p.genes and not p.is_clean]
    assert len(katna_flagged) == 1
    assert katna_flagged[0].flags == ["unphased_single_snv"]
    assert by_gene["HLA-DRB1"].flags == ["mhc_paralog_noise"]
    assert by_gene["HPV16"].is_clean
