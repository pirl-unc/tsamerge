"""Tests for pipeline adapters (Isovar, Exacto, pVACseq, LENS, generic)."""

from tsamerge.adapters import (
    load_exacto_fasta,
    load_isovar_fasta,
    load_lens_report,
    load_pvacseq_fasta,
)
from tsamerge.taxonomy import AntigenClass


def test_exacto_strips_trailing_stop_and_classifies_classes(tmp_path):
    fa = tmp_path / "exacto.fa"
    fa.write_text(
        ">exacto|1137 FZD7 284:284:ENSP00000286201.1:p.Pro285Ser:36922\n"
        "MRDPGAAAPL*\n"
        ">exacto|91630 EIF3K--CYP39A1 165:166:ENSP00000248342.3:p.Ser166::ENSP00000275016.2:p.Ala105:91630\n"
        "MAAAAASSSS*\n"
        ">exacto|200 ENSG00000286015 ENST00000566597.5\n"
        "MAATNTEETI*\n"
    )
    recs = load_exacto_fasta(fa, sample_id="COLO829")
    assert len(recs) == 3
    assert all("*" not in r.sequence for r in recs)
    assert recs[0].antigen_class is AntigenClass.MISSENSE_SNV
    assert recs[0].protein_change == "p.P285S"
    assert recs[1].antigen_class is AntigenClass.GENE_FUSION
    assert recs[2].antigen_class is AntigenClass.NONCANONICAL_ORF


def test_pvacseq_skips_wt_entries_and_parses_mutant(tmp_path):
    fa = tmp_path / "pvac.fa"
    fa.write_text(
        ">WT.380.FZD7\n"
        "MRDPGAAAPL\n"
        ">MT.380.FZD7 FZD7:missense:285P/S\n"
        "MRDSGAAAPL\n"
        ">MT.1.WARS1--DEGS2 class=gene_fusion\n"
        "MAAAAWARSDEGS\n"
    )
    recs = load_pvacseq_fasta(fa, sample_id="COLO829")
    assert len(recs) == 2
    assert recs[0].gene == "FZD7"
    assert recs[0].antigen_class is AntigenClass.MISSENSE_SNV
    assert recs[0].protein_change == "p.P285S"
    assert recs[1].antigen_class is AntigenClass.GENE_FUSION


def test_structured_antigen_class_never_guesses_from_free_text_or_hyphens(tmp_path):
    """Regression test for #15: metadata tokens and hyphenated gene names must not hijack antigen_class."""
    fa = tmp_path / "isovar_structured.fa"
    fa.write_text(
        ">COLO829_mt gene=MT-ND5 event=chrM:12417:C>CA effect=frameshift source=isovar_rna_verified_chrm_or_fusion\n"
        "MTMHTTMTTLTLTSL\n"
        ">COLO829_hyph gene=HLA-A event=chr6:29942532:C>T effect=substitution\n"
        "MAVMAPRTLLLLLSG\n"
        ">COLO829_rt gene=IQCJ-SCHIP1 event=chr3:159000000:A>G\n"
        "MAAAAACCCCCDDDD\n"
        ">COLO829_dbl gene=FAKE--GENE event=chr1:100:A>G\n"
        "MFFFFGGGGHHHHHH\n"
    )
    recs = load_isovar_fasta(fa, sample_id="COLO829")
    assert [r.antigen_class for r in recs] == [
        AntigenClass.MITOCHONDRIAL,  # chrM: contig wins; 'fusion' in source= token ignored
        AntigenClass.MISSENSE_SNV,   # explicit effect=substitution
        AntigenClass.OTHER,          # no structured effect -> OTHER (not guessed as missense or fusion)
        AntigenClass.OTHER,          # '--' in gene name without explicit fusion effect -> OTHER
    ]


def test_isovar_detects_viral_cta_ncorf_and_mitochondrial(tmp_path):
    fa = tmp_path / "isovar.fa"
    fa.write_text(
        ">COLO829_1 gene=MT-ND5 variant=chrM:12417:C>CA\n"
        "MTMHATAAAA\n"
        ">isovar_viral_abc viral_contigs=HPV16\n"
        "MHQKRTAMFQ\n"
        ">isovar_isoform_xyz gene=MAGEA3 cta=true\n"
        "MPLEQRSQHC\n"
        ">COLO829_nc1 gene=TBC1D22A-DT ncORF=lncORF_1\n"
        "MKLPPPPPPP\n"
    )
    recs = load_isovar_fasta(fa, sample_id="COLO829")
    assert [r.antigen_class for r in recs] == [
        AntigenClass.MITOCHONDRIAL,
        AntigenClass.VIRAL,
        AntigenClass.CTA,
        AntigenClass.NONCANONICAL_ORF,
    ]


def test_lens_normalizes_bracketed_alleles_and_classifies_all_sources(tmp_path):
    tsv = tmp_path / "lens.tsv"
    tsv.write_text(
        "candidate_id\tpeptide\tpep_context\tantigen_source\tgene_name\tgene_id\t"
        "variant_coords\tvariant_ref_allele\tvariant_alt_allele\tvariant_protein_change\t"
        "variant_effect\tsplice_coords\tsplice_description\tvirus_id\terv_orf_id\n"
        "CAND_1\tFSYSERPII\tLVDMRRFSYSERPIIFL\tSNV\tFZD7\tENSG00000155760\tchr2:202035500\tC\t[T]\tp.Pro285Ser\tmissense\tNA\tNA\tNA\tNA\n"
        "CAND_1\tRFSYSERPI\tLVDMRRFSYSERPIIFL\tSNV\tFZD7\tENSG00000155760\tchr2:202035500\tC\t[T]\tp.Pro285Ser\tmissense\tNA\tNA\tNA\tNA\n"
        "CAND_2\tFLWGPRALV\tMPLEQRSQHCKPEEGLEARGEALGLVGAQAPATEEQEAASSSSTLVEVTLGEVPAAESPDPPQSPQGASSLPTTMNYPLWSQSYEDSSNQEEEGPSTFPDLESEFQAALSRKVAELVHFLLLKYRAREPVTKAEMLGSVVGNWQYFFPVIFSKASSSLQLVFGIELMEVDPIGHLYIFATCLGLSYDGLLGDNQIMPKAGLLIIVLAIIAREGDCAPEEKIWEELSVLEVFEGREDSILGDPKKLLTQHFVQENYLEYRQVPGSDPACYEFLWGPRALVETSYVKVLHHMVKISGGPHISYPPLHEWVLREGEE\tCTA\tMAGEA3\tENSG00000221867\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n"
        "CAND_3\tYMLDLQPET\tMHGDTPTLHEYMLDLQPETTDLYCYEQLNDSSEEEDEIDGPAGQAEPDRAHYNIVTFCCKCDSTLRLCVQSTHVDIRTLEDLLMGTLGIVCPICSQKP\tVIRAL\tHPV16_E7\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tHPV16\tNA\n"
        "CAND_4\tKLLPEAAAA\tMAAAAKLLPEAAAALLLL\tERV\tHERVK_1\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tERV_001\n"
    )
    recs = load_lens_report(tsv, sample_id="COLO829")
    assert len(recs) == 4  # CAND_1 deduplicated across 2 peptide rows
    assert recs[0].genomic_variant == "chr2:202035500:C>T"  # brackets stripped!
    assert recs[0].protein_change == "p.P285S"
    assert [r.antigen_class for r in recs] == [
        AntigenClass.MISSENSE_SNV,
        AntigenClass.CTA,
        AntigenClass.VIRAL,
        AntigenClass.ERV,
    ]
