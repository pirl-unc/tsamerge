"""Tests for patient-personalized germline (SNV/indel/SV), self-proteome, and WT mark-or-filter checks."""

from __future__ import annotations

import csv
from pathlib import Path

from tsamerge.alignment import ReferenceProteome, align_protein_to_wt
from tsamerge.cli import main
from tsamerge.germline import GermlineSelfContext, GermlineSV, apply_germline_checks
from tsamerge.merge import merge_sources
from tsamerge.models import SourceRecord
from tsamerge.peptides import extract_target_peptides
from tsamerge.taxonomy import AntigenClass


def test_wt_mark_vs_filter() -> None:
    # Paralog-like mutant peptide matching a different canonical WT protein
    wt_self = "MMMMMMMMMM" + "AALAEAATLY" + "VVVVVVVVVV"
    wt_gene = "MMMMMMMMMM" + "AALAEAATPY" + "VVVVVVVVVV"
    proteome = ReferenceProteome.from_dict(
        wt_by_gene={"SF3B1": [("ENSP_SF3B1", wt_gene)], "PARALOG": [("ENSP_PAR", wt_self)]}
    )

    res = merge_sources(
        [SourceRecord("Isovar", "i1", wt_self, "SF3B1", AntigenClass.MISSENSE_SNV, protein_change="p.P19L")],
        sample_id="S1",
    )
    res.proteins[0].alignment = align_protein_to_wt(res.proteins[0], proteome)

    # Mark mode keeps the WT-matching peptide with in_canonical_wt=True
    marked = extract_target_peptides(res.proteins, proteome=proteome, min_length=9, max_length=9, wt_action="mark")
    by_p = {p.peptide: p for p in marked}
    assert "AALAEAATL" in by_p
    assert by_p["AALAEAATL"].in_canonical_wt is True

    # Filter mode removes it and records it in excluded_wt_out
    excl_wt = []
    filtered = extract_target_peptides(
        res.proteins, proteome=proteome, min_length=9, max_length=9, wt_action="filter", excluded_wt_out=excl_wt
    )
    assert "AALAEAATL" not in {p.peptide for p in filtered}
    assert "AALAEAATL" in {p.peptide for p in excl_wt}


def test_germline_vcf_sv_and_self_fasta_mark_vs_filter(tmp_path: Path) -> None:
    # 1. Build a germline VCF with TP53 germline p.P72R + a Manta germline SV VCF
    germ_vcf = tmp_path / "germline.vcf"
    germ_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr17\t7676154\trs1042522\tG\tC\t999\tPASS\tAF=0.5\n"
    )
    germ_sv_vcf = tmp_path / "diploidSV.vcf"
    germ_sv_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t1657101\tMantaDUP:12\tA\t<DUP:TANDEM>\t365\tPASS\tEND=1722493;SVTYPE=DUP;GENES=CDK11A,CDK11B\n"
        "chr2\t500000\tMantaBND:99\tG\tG[chr5:900000[\t200\tPASS\tSVTYPE=BND;GENES=FUS1,FUS2\n"
    )
    self_fa = tmp_path / "patient_normal.fasta"
    self_fa.write_text(">norm_tp53_p72r\nMMMMMAAPRVAPAPAAVVVV\n>norm_magea3\nPPPPPEVDPIGHLYQQQQQQ\n")

    ctx = GermlineSelfContext.from_inputs(
        germline_vcfs=[germ_vcf],
        germline_sv_vcfs=[germ_sv_vcf],
        self_proteome_fastas=[self_fa],
        translate_vcf_effects=False,
    )
    assert ("17", 7676154, "G", "C") in ctx.variant_keys
    assert len(ctx.structural_variants) == 2
    assert ctx.structural_variants[1].mate_chrom == "5"
    assert ctx.structural_variants[1].mate_pos == 900000

    # Candidate records:
    # - miscalled germline TP53 p.P72R (matches BOTH germline VCF coordinate AND normal FASTA)
    # - genuine somatic BRAF V600E (clean)
    # - germline-SV-overlapping fusion FUS1--FUS2
    # - canonical CTA MAGEA3 (never falsely marked as germline self even if in normal FASTA)
    res = merge_sources(
        [
            SourceRecord("Exacto", "e1", "MMMMMAAPRVAPAPAAVVVV", "TP53", AntigenClass.MISSENSE_SNV, genomic_variant="chr17:7676154:G>C", protein_change="p.P72R"),
            SourceRecord("Isovar", "i1", "KKKKKLATEKSRWSGDDDDD", "BRAF", AntigenClass.MISSENSE_SNV, genomic_variant="chr7:140753336:A>T", protein_change="p.V600E"),
            SourceRecord("pVACseq", "p1", "GGGGGRRRDFSVEENFFCCC", "FUS1--FUS2", AntigenClass.GENE_FUSION),
            SourceRecord("Isovar", "c1", "PPPPPEVDPIGHLYQQQQQQ", "MAGEA3", AntigenClass.CTA),
        ],
        sample_id="HCC1395",
        collapse_substrings=False,
    )
    for p in res.proteins:
        p.alignment = align_protein_to_wt(p, None)

    peps = extract_target_peptides(res.proteins, min_length=9, max_length=9)

    # Mark mode (default): nothing dropped, germline TP53 & FUS1--FUS2 fusion are explicitly marked, CTA untouched!
    kept_m, excl_m = apply_germline_checks(res.proteins, peps, ctx, action="mark")
    assert len(excl_m) == 0
    assert len(kept_m) == len(peps)

    tp53_p = next(p for p in kept_m if p.peptide == "AAPRVAPAP")
    braf_p = next(p for p in kept_m if p.peptide == "LATEKSRWS")
    fus_p = next(p for p in kept_m if p.peptide == "RRRDFSVEE")
    cta_p = next(p for p in kept_m if p.peptide == "EVDPIGHLY")
    assert tp53_p.in_germline_self is True
    assert any("self_fasta:patient_normal.fasta" in s for s in tp53_p.germline_self_sources)
    assert any("germline_variant_match" in s for s in tp53_p.germline_self_sources)
    assert braf_p.in_germline_self is False
    assert braf_p.germline_sv_overlap == ()
    assert cta_p.in_germline_self is False
    assert any("germline_sv_overlap:BND:MantaBND:99" in f for f in fus_p.germline_sv_overlap)

    # Filter mode: drops germline TP53 & germline-SV FUS1--FUS2, keeps somatic BRAF!
    kept_f, excl_f = apply_germline_checks(res.proteins, peps, ctx, action="filter")
    kept_seqs = {p.peptide for p in kept_f}
    excl_seqs = {p.peptide for p in excl_f}
    assert "LATEKSRWS" in kept_seqs
    assert "AAPRVAPAP" in excl_seqs
    assert "RRRDFSVEE" in excl_seqs


def test_germline_sv_does_not_flag_unrelated_snv() -> None:
    sv = GermlineSV("MantaDEL:1", "DEL", "1", 1000, 5000, genes=("GENE1",))
    ctx = GermlineSelfContext.from_sequences([], structural_variants=[sv])
    res = merge_sources(
        [SourceRecord("Isovar", "i1", "AAAAALATEKSRWSGDDDD", "GENE1", AntigenClass.MISSENSE_SNV, genomic_variant="chr1:2000:A>T")],
        sample_id="S1",
    )
    res.proteins[0].alignment = align_protein_to_wt(res.proteins[0], None)
    peps = extract_target_peptides(res.proteins, min_length=9, max_length=9)
    apply_germline_checks(res.proteins, peps, ctx, action="mark")
    # SNV in GENE1 is NOT falsely flagged as a germline SV overlap
    assert res.proteins[0].germline_flags == []


def test_cli_germline_mark_default_and_filter_mode(tmp_path: Path) -> None:
    iso_fa = tmp_path / "iso.fa"
    iso_fa.write_text(
        ">tp53_germ gene=TP53 variant=chr17:7676154:G>C mutation=p.P72R\nAAPRVAPAPA\n"
        ">braf_som gene=BRAF variant=chr7:140753336:A>T mutation=p.V600E\nLATEKSRWSG\n"
    )
    germ_vcf = tmp_path / "germ.vcf"
    germ_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr17\t7676154\trs1042522\tG\tC\t999\tPASS\tAF=0.5\n"
    )

    # 1. Default CLI (--germline-action mark): keeps BOTH, marks TP53 in_germline_self=True
    out_mark = tmp_path / "out_mark"
    assert main([
        "merge", "--sample-id", "S1", "--isovar", str(iso_fa),
        "--germline-vcf", str(germ_vcf), "--no-germline-translate",
        "--extract-peptides", "--min-peptide-length", "9", "--max-peptide-length", "9",
        "--output-dir", str(out_mark), "--no-zip",
    ]) == 0
    rows_m = {r["peptide"]: r for r in csv.DictReader((out_mark / "S1_clean_peptides.tsv").open(), delimiter="\t")}
    assert rows_m["AAPRVAPAP"]["in_germline_self"] == "True"
    assert rows_m["LATEKSRWS"]["in_germline_self"] == "False"
    assert "in_germline_self:True" in (out_mark / "S1_clean_peptides.fasta").read_text()

    # 2. Strict filter mode (--germline-action filter): excludes TP53 into audit/S1_excluded_germline_self.tsv
    out_flt = tmp_path / "out_filter"
    assert main([
        "merge", "--sample-id", "S1", "--isovar", str(iso_fa),
        "--germline-vcf", str(germ_vcf), "--no-germline-translate",
        "--germline-action", "filter",
        "--extract-peptides", "--min-peptide-length", "9", "--max-peptide-length", "9",
        "--output-dir", str(out_flt), "--no-zip",
    ]) == 0
    rows_f = {r["peptide"]: r for r in csv.DictReader((out_flt / "S1_clean_peptides.tsv").open(), delimiter="\t")}
    assert "AAPRVAPAP" not in rows_f
    assert "LATEKSRWS" in rows_f
    excl_rows = list(csv.DictReader((out_flt / "audit/S1_excluded_germline_self.tsv").open(), delimiter="\t"))
    assert any(r["peptide"] == "AAPRVAPAP" for r in excl_rows)


def test_cis_phased_germline_and_somatic_does_not_poison_somatic_peptides(tmp_path: Path) -> None:
    """Regression (#43): protein-level germline_variant_match must not falsely mark somatic cis-phased peptides."""
    germ_vcf = tmp_path / "germ.vcf"
    germ_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t1000\trs1\tA\tG\t999\tPASS\tAF=0.5\n"
    )
    self_fa = tmp_path / "self.fa"
    # Germline protein has ONLY the germline G at pos 1000 (not the somatic C>T)
    self_fa.write_text(">norm_g\nMMMMMGGGGAAAAAVVVVV\n")
    ctx = GermlineSelfContext.from_inputs(
        germline_vcfs=[germ_vcf],
        self_proteome_fastas=[self_fa],
        translate_vcf_effects=False,
    )
    res = merge_sources(
        [
            SourceRecord(
                "Isovar",
                "cis1",
                "MMMMMGGGGAKAAAVVVVV",  # K is somatic, absent from self_fa
                "CISG",
                AntigenClass.CIS_MNV_PHASED,
                genomic_variant="chr1:1000:A>G;chr1:1006:C>T",
                protein_change="p.A6G;p.A11K",
            )
        ],
        sample_id="S1",
    )
    res.proteins[0].alignment = align_protein_to_wt(res.proteins[0], None)
    peps = extract_target_peptides(res.proteins, min_length=9, max_length=9)
    kept, excl = apply_germline_checks(res.proteins, peps, ctx, action="filter")
    assert any(p.peptide == "GGGGAKAAA" for p in kept)
    assert all(p.peptide != "GGGGAKAAA" for p in excl)


def test_germline_vcf_suffix_first_indel_and_hgvs_matching(tmp_path: Path) -> None:
    """Regression (#43): multi-allelic padded indels/SNVs trim suffix-first and match HGVS genomic_variant."""
    germ_vcf = tmp_path / "multi.vcf"
    germ_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t100\t.\tATTTT\tATTT,A\t999\tPASS\t.\n"
        "chr1\t200\t.\tATCG\tAGCG,A\t999\tPASS\t.\n"
        "chr2\t197402055\t.\tG\tA\t999\tPASS\t.\n"
    )
    ctx = GermlineSelfContext.from_inputs(germline_vcfs=[germ_vcf], translate_vcf_effects=False)
    # Left-aligned 1-bp deletion from ATTTT->ATTT: pos 101 T->"" and 1-base anchored 100 AT->A
    assert ("1", 101, "T", "") in ctx.variant_keys
    assert ("1", 100, "AT", "A") in ctx.variant_keys
    # Multi-allelic padded SNV ATCG->AGCG: pos 201 T->G
    assert ("1", 201, "T", "G") in ctx.variant_keys

    # HGVS genomic_variant from Isovar/varcode matches germline VCF
    res = merge_sources(
        [
            SourceRecord(
                "Isovar",
                "iso_hgvs",
                "AAAAAALAEAATLYGGGG",
                "SF3B1",
                AntigenClass.MISSENSE_SNV,
                genomic_variant="chr2 g.197402055G>A",
            )
        ],
        sample_id="S1",
    )
    res.proteins[0].alignment = align_protein_to_wt(res.proteins[0], None)
    peps = extract_target_peptides(res.proteins, min_length=9, max_length=9)
    kept, _ = apply_germline_checks(res.proteins, peps, ctx, action="mark")
    assert all(p.in_germline_self for p in kept)
