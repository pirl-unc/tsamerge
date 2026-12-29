"""Tests for pipeline adapters (Isovar, Exacto, pVACseq, LENS, generic)."""

from tsamerge.adapters import (
    load_exacto_fasta,
    load_hmftools_neo,
    load_isovar_fasta,
    load_lens_report,
    load_nextneopi,
    load_nfcore_epitopeprediction,
    load_oncoanalyser,
    load_pvacseq_fasta,
    load_topiary_fragments,
    load_vaxrank_csv,
)
from tsamerge.alignment import ReferenceProteome, align_protein_to_wt
from tsamerge.germline import GermlineSelfContext, apply_germline_checks
from tsamerge.merge import merge_sources
from tsamerge.peptides import extract_target_peptides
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


def test_topiary_normalizes_varcode_repr_and_matches_germline_vcf(tmp_path):
    tsv = tmp_path / "topiary_fragments.tsv"
    tsv.write_text(
        "fragment_id\tsource_type\tsequence\ttarget_intervals\tvariant\teffect\teffect_type\tgene\tsample_name\n"
        "f1\tvariant:rna_assembled\tQIAVSQPVAPSYSYATPTPQASFQSTSAP\t[[4, 5]]\t"
        "Variant(contig='1', start=35479047, ref='G', alt='A', reference_name='GRCh38')\tp.P278S\tSubstitution\tKIAA0319L\tCOLO829\n"
        "f2\tvariant:rna_assembled\tLQDSLDRCYSTPSSCLEQPDS\t[[6, 21]]\t"
        "Variant(contig='1', start=148105470, ref='', alt='ATCT', reference_name='GRCh38')\tp.V788fs\tFrameShift\tNBPF11\tCOLO829\n"
    )
    recs = load_topiary_fragments(tsv, sample_id="COLO829")
    assert len(recs) == 2
    assert recs[0].genomic_variant == "chr1:35479047:G>A"
    assert recs[1].genomic_variant == "chr1:148105470:->ATCT"

    # End-to-end check: Topiary trimmed insertion matches anchored VCF germline indel
    gvcf = tmp_path / "germline.vcf"
    gvcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t148105470\t.\tC\tCATCT\t.\tPASS\t.\n"
    )
    gctx = GermlineSelfContext.from_inputs(germline_vcfs=[gvcf], translate_vcf_effects=False)
    merged = merge_sources(recs, sample_id="COLO829")
    empty_wt = ReferenceProteome.from_dict(wt_by_gene={})
    for p in merged.proteins:
        p.alignment = align_protein_to_wt(p, empty_wt)
    peps = extract_target_peptides(merged.proteins, min_length=9, max_length=9)
    kept, _ = apply_germline_checks(merged.proteins, peps, gctx, action="mark")
    nbpf11_peps = [p for p in kept if "NBPF11" in p.genes]
    kiaa_peps = [p for p in kept if "KIAA0319L" in p.genes]
    assert nbpf11_peps and all(p.in_germline_self for p in nbpf11_peps)
    assert kiaa_peps and not any(p.in_germline_self for p in kiaa_peps)


def test_vaxrank_distinguishes_frameshift_from_inframe_indel(tmp_path):
    csv_path = tmp_path / "vaxrank.csv"
    csv_path.write_text(
        "gene_name,amino_acids,variant_types,coding_context,chr,pos,ref,alt,targetable_intervals\n"
        "GOLGA5,LAERKYSDEKRVDELQQQVKLYKLN,INDEL,annotated CDS,14,92811641,GAGA,G,\"[[8, 9]]\"\n"
        "CDKN2A,MAAAAACCCCCDDDDDEEEEEFFFF,INDEL,annotated CDS,9,21971120,C,CATCT,\"[[6, 25]]\"\n"
        "FZD7,FTVLTYLVDMRRFSYSERPIIFLSG,SNV,annotated CDS,2,202035500,C,T,\"[[15, 16]]\"\n"
    )
    recs = load_vaxrank_csv(csv_path, sample_id="COLO829")
    assert [r.antigen_class for r in recs] == [
        AntigenClass.INFRAME_INDEL,
        AntigenClass.FRAMESHIFT,
        AntigenClass.MISSENSE_SNV,
    ]


def test_nextneopi_loads_full_sample_directory(tmp_path):
    sample_dir = tmp_path / "analyses" / "COLO829"
    (sample_dir / "08_pVACseq").mkdir(parents=True)
    (sample_dir / "09_pVACsplice").mkdir(parents=True)
    (sample_dir / "11_Fusions" / "NeoFuse" / "Class_I").mkdir(parents=True)

    (sample_dir / "08_pVACseq" / "COLO829_pVACseq_MHC_I.fasta").write_text(
        ">WT.1.FZD7\nMRDPGAAAPL\n"
        ">MT.1.FZD7 FZD7:missense:285P/S\nMRDSGAAAPL\n"
    )
    (sample_dir / "09_pVACsplice" / "COLO829_pVACsplice.fasta").write_text(
        ">WT.2.ALDOA\nMAAAAALDOA\n"
        ">MT.2.ALDOA\nMAAAASPLICE\n"
    )
    (sample_dir / "11_Fusions" / "NeoFuse" / "Class_I" / "COLO829_NeoFuse_MHC_Class_I_filtered.tsv").write_text(
        "Fusion\tPeptide\tHLA\tIC50\n"
        "EIF3K--CYP39A1\tSLFQQTLTDK\tHLA-A*01:01\t42.1\n"
    )
    recs = load_nextneopi(sample_dir, sample_id="COLO829")
    assert len(recs) == 3
    assert all(r.pipeline == "nextNEOpi" for r in recs)
    by_cls = {r.antigen_class: r for r in recs}
    assert by_cls[AntigenClass.MISSENSE_SNV].gene == "FZD7"
    assert by_cls[AntigenClass.NOVEL_SPLICE].gene == "ALDOA"
    assert by_cls[AntigenClass.GENE_FUSION].gene == "EIF3K--CYP39A1"


def test_nfcore_epitopeprediction_supports_paired_epytope_fasta(tmp_path):
    tsv = tmp_path / "nfcore.tsv"
    tsv.write_text(
        "transcripts\tvariant_details_protein\tvardbid\tvariant type\n"
        "ENST00000286201.1\tENSP00000286201:p.Pro285Ser\tchr2:202035500:C>T\tmissense_variant\n"
    )
    fa = tmp_path / "nfcore.fasta"
    fa.write_text(
        ">epi|Q8IZD4_wt_1|ENSG00000155760.1|ENST00000286201.1|ENSP00000286201|Q8IZD4|missense_variant|c.853C>T|p.Pro285Ser\n"
        "MRDPGAAAPL\n"
        ">epi|Q8IZD4_mut_1|ENSG00000155760.1|ENST00000286201.1|ENSP00000286201|Q8IZD4|missense_variant|c.853C>T|p.Pro285Ser\n"
        "MRDSGAAAPL\n"
    )
    recs = load_nfcore_epitopeprediction(
        tsv,
        sample_id="COLO829",
        fasta_path=fa,
        ensg_to_symbol={"ENSG00000155760": "FZD7"},
    )
    assert len(recs) == 1
    assert recs[0].pipeline == "nf-core/epitopeprediction"
    assert recs[0].gene == "FZD7"
    assert recs[0].genomic_variant == "chr2:202035500:C>T"
    assert recs[0].protein_change == "p.P285S"
    assert recs[0].antigen_class is AntigenClass.MISSENSE_SNV


def test_nextneopi_v15_neoantigens_layout_splicing_and_rna_filter(tmp_path):
    """Real nextNEOpi v1.5 layout: Class_I/{Canonical,Splicing,Fusions}, Epitope Seq, RNA filter."""
    neo = tmp_path / "neoantigens" / "HCC1395" / "Class_I"
    (neo / "Canonical").mkdir(parents=True)
    (neo / "Splicing").mkdir(parents=True)
    (neo / "Fusions").mkdir(parents=True)
    # Also create duplicate analyses/ tree to verify we don't double-load
    (tmp_path / "analyses" / "HCC1395" / "12_pVACseq" / "MHC_Class_I").mkdir(parents=True)
    (tmp_path / "analyses" / "HCC1395" / "12_pVACseq" / "MHC_Class_I" / "HCC1395_MHC_Class_I_all_epitopes.tsv").write_text(
        "Chromosome\tStart\tReference\tVariant\tVariant Type\tGene Name\tHGVSp\tMT Epitope Seq\tTumor RNA Depth\tTumor RNA VAF\n"
        "chr1\t100\tG\tA\tmissense\tSMG5\tp.Pro549Leu\tPPRGRSEAL\t146\t1.0\n"
    )
    (neo / "Canonical" / "HCC1395_MHC_Class_I_all_epitopes_ccf_ref_match.tsv").write_text(
        "Chromosome\tStart\tReference\tVariant\tVariant Type\tGene Name\tHGVSp\tMT Epitope Seq\tTumor RNA Depth\tTumor RNA VAF\n"
        "chr1\t100\tG\tA\tmissense\tSMG5\tp.Pro549Leu\tPPRGRSEAL\t146\t1.0\n"
        "chr2\t200\tC\tT\tmissense\tUNEXPR\tp.Ala10Val\tVAAAAALLL\t-\t-\n"
    )
    (neo / "Canonical" / "HCC1395_MHC_Class_I_filtered_ccf_ref_match.tsv").write_text(
        "Chromosome\tStart\tReference\tVariant\tVariant Type\tGene Name\tHGVSp\tMT Epitope Seq\tTumor RNA Depth\tTumor RNA VAF\n"
        "chr1\t100\tG\tA\tmissense\tSMG5\tp.Pro549Leu\tPPRGRSEAL\t146\t1.0\n"
    )
    (neo / "Splicing" / "HCC1395_MHC_Class_I_all_epitopes_ref_match.tsv").write_text(
        "Chromosome\tStart\tReference\tVariant\tJunction\tVariant Type\tGene Name\tHGVSp\tEpitope Seq\tTumor RNA Depth\tTumor RNA VAF\n"
        "chr12\t21654541\tC\tA\tJUNC00000034\tsplice_donor_variant\tLDHB\t-\tHMMFNLSHY\t380\t0.853\n"
    )
    (neo / "Fusions" / "HCC1395_NeoFuse_MHC_Class_I_unfiltered_ref_match.tsv").write_text(
        "Fusion\tGene1\tGene2\tBreakpoint1\tFusion_Peptide\n"
        "BGN-ATP2B3\tBGN\tATP2B3\tchrX:153506923\tSPPPNLAWAL\n"
    )

    all_recs = load_nextneopi(tmp_path, sample_id="HCC1395", include_unfiltered=True)
    assert len(all_recs) == 4
    assert {r.sequence for r in all_recs} == {"PPRGRSEAL", "VAAAAALLL", "HMMFNLSHY", "SPPPNLAWAL"}

    rna_recs = load_nextneopi(
        tmp_path,
        sample_id="HCC1395",
        include_unfiltered=True,
        min_rna_depth=1.0,
        min_rna_vaf=0.0001,
    )
    assert len(rna_recs) == 3
    by_seq = {r.sequence: r for r in rna_recs}
    assert set(by_seq) == {"PPRGRSEAL", "HMMFNLSHY", "SPPPNLAWAL"}
    assert by_seq["HMMFNLSHY"].antigen_class is AntigenClass.NOVEL_SPLICE
    assert by_seq["HMMFNLSHY"].protein_change == "splice:JUNC00000034"
    assert by_seq["SPPPNLAWAL"].antigen_class is AntigenClass.GENE_FUSION
    assert by_seq["SPPPNLAWAL"].gene == "BGN--ATP2B3"


def test_oncoanalyser_loads_finder_isofox_and_scorer_tables(tmp_path):
    """nf-core/oncoanalyser 3.0.1 / Hartwig NEO finder + Isofox + scorer TSVs."""
    group_dir = tmp_path / "COLO829_group"
    (group_dir / "neo" / "finder").mkdir(parents=True)
    (group_dir / "neo" / "annotated_fusions").mkdir(parents=True)
    (group_dir / "neo" / "scorer").mkdir(parents=True)

    # 1. Finder neo_data.tsv (UpstreamAA / NovelAA / DownstreamAA) + Isofox RNA support
    finder_tsv = group_dir / "neo" / "finder" / "COLO829T.neo.neo_data.tsv"
    finder_tsv.write_text(
        "NeId\tVariantType\tVariantInfo\tGeneIdUp\tGeneIdDown\tGeneNameUp\tGeneNameDown\tUpstreamAA\tDownstreamAA\tNovelAA\n"
        "1\tMISSENSE\tchr7:140753336:A:T\tENSG1\tENSG1\tBRAF\tBRAF\tGLATEKSRWS\tGSHQFEQLSG\tE\n"
        "2\tMISSENSE\tchr8:125436371:CC:TT\tENSG2\tENSG2\tTRIB1\tTRIB1\tAAAAAKKK\tGGGGLLLL\tFF\n"
        "3\tINFRAME_FUSION\tchr19:100:1-chr6:200:-1\tENSG3\tENSG4\tEIF3K\tCYP39A1\tMAAAAKLL\tVVVVPPQR\t\n"
        "4\tFRAMESHIFT\tchr9:21971120:C:CATCT\tENSG5\tENSG5\tCDKN2A\tCDKN2A\tMAAAA\t\tCCCCCCCCCC\n"
    )
    isf_tsv = group_dir / "neo" / "annotated_fusions" / "COLO829T.isf.neoepitope.tsv"
    isf_tsv.write_text(
        "NeId\tVariantType\tVariantInfo\tFragmentCount\tBaseDepthUp\tBaseDepthDown\n"
        "1\tMISSENSE\tchr7:140753336:A:T\t12\t40\t42\n"
        "2\tMISSENSE\tchr8:125436371:CC:TT\t0\t10\t10\n"
        "3\tINFRAME_FUSION\tchr19:100:1-chr6:200:-1\t5\t20\t22\n"
        "4\tFRAMESHIFT\tchr9:21971120:C:CATCT\t8\t30\t30\n"
    )

    recs = load_oncoanalyser(group_dir, sample_id="COLO829")
    assert len(recs) == 4
    assert all(r.pipeline == "nf-core/oncoanalyser" for r in recs)
    by_gene = {r.gene: r for r in recs}

    assert by_gene["BRAF"].antigen_class is AntigenClass.MISSENSE_SNV
    assert by_gene["BRAF"].genomic_variant == "chr7:140753336:A>T"
    assert by_gene["BRAF"].sequence == "GLATEKSRWSEGSHQFEQLSG"
    assert by_gene["BRAF"].somatic_intervals == ((10, 11),)

    assert by_gene["TRIB1"].antigen_class is AntigenClass.CIS_MNV_PHASED
    assert by_gene["TRIB1"].genomic_variant == "chr8:125436371:CC>TT"
    assert by_gene["TRIB1"].somatic_intervals == ((8, 10),)

    assert by_gene["EIF3K--CYP39A1"].antigen_class is AntigenClass.GENE_FUSION
    assert by_gene["EIF3K--CYP39A1"].sequence == "MAAAAKLLVVVVPPQR"
    assert by_gene["EIF3K--CYP39A1"].somatic_intervals == ((8, 8),)

    assert by_gene["CDKN2A"].antigen_class is AntigenClass.FRAMESHIFT
    assert by_gene["CDKN2A"].somatic_intervals == ((5, 15),)

    # RNA fragment filter via joined Isofox table drops TRIB1 (FragmentCount=0)
    rna_recs = load_hmftools_neo(group_dir, sample_id="COLO829", min_rna_frags=1)
    assert {r.gene for r in rna_recs} == {"BRAF", "EIF3K--CYP39A1", "CDKN2A"}

    # 2. Scorer neoepitope.tsv (UpAminoAcids / NovelAminoAcids / DownAminoAcids + EffectiveTpm)
    summary_tsv = group_dir / "neo" / "scorer" / "COLO829T.neo.neoepitope.tsv"
    summary_tsv.write_text(
        "NeId\tVariantType\tVariantInfo\tGeneName\tUpAminoAcids\tNovelAminoAcids\tDownAminoAcids\tRnaFrags\tEffectiveTpm\n"
        "10\tOUT_OF_FRAME_FUSION\tchrX:100:1-chrX:200:-1\tBGN_ATP2B3\tSPPPN\tLAWAL\t\t11\t25.4\n"
        "11\tMISSENSE\tchr1:500:G:A\tLOWTPM\tAAAAAAAA\tV\tBBBBBBBB\t0\t0.0\n"
    )
    sum_recs = load_oncoanalyser(group_dir, sample_id="COLO829", min_effective_tpm=1.0)
    assert len(sum_recs) == 1
    assert sum_recs[0].gene == "BGN--ATP2B3"
    assert sum_recs[0].antigen_class is AntigenClass.GENE_FUSION
    assert sum_recs[0].somatic_intervals == ((5, 10),)

    # 3. Direct peptide_scores.tsv fallback
    pep_tsv = group_dir / "neo" / "scorer" / "COLO829T.neo.peptide_scores.tsv"
    pep_tsv.write_text(
        "NeIds\tVariantType\tVariantInfo\tGene\tAllele\tPeptide\tEffectiveTpm\n"
        "10\tOUT_OF_FRAME_FUSION\tchrX:100:1-chrX:200:-1\tBGN_ATP2B3\tHLA-B*08:01\tSPPPNLAWAL\t25.4\n"
        "10\tOUT_OF_FRAME_FUSION\tchrX:100:1-chrX:200:-1\tBGN_ATP2B3\tHLA-A*01:01\tSPPPNLAWAL\t25.4\n"
    )
    pep_recs = load_oncoanalyser(pep_tsv, sample_id="COLO829")
    assert len(pep_recs) == 1
    assert pep_recs[0].sequence == "SPPPNLAWAL"
    assert pep_recs[0].gene == "BGN--ATP2B3"


def test_isovar_v2_csv_reads_gene_names_and_classifies_variants(tmp_path):
    """Regression test: isovar 2.26 CSV emits gene_names + ref/alt/frameshift without effect_class."""
    from tsamerge.adapters import load_isovar_csv

    csv_path = tmp_path / "COLO829_isovar.csv"
    csv_path.write_text(
        "variant,chr,pos,ref,alt,amino_acids,contains_mutation,mutation_start_idx,mutation_end_idx,"
        "ends_with_stop_codon,frameshift,num_translations,gene_names,num_supporting_reads\n"
        "chr2 g.197402055G>A,chr2,197402055,G,A,LVDEQQKVRTISALAIAALAEAATLYGIESFDSVLKPLW,True,24,25,False,False,1,SF3B1,518\n"
        "chr9 g.21971155_21971156delCG,chr9,21971155,CG,,MMMGSARVAELLLLHGGAQLRRPRH,True,16,25,False,True,1,CDKN2A;CDKN2A-DT,5469\n"
        "chr7 g.100_102delATG,chr7,100,CATG,C,MAAAAAKKKVVVVV,True,5,6,False,False,1,INFRAME1,12\n"
        "chr8 g.200_201CC>TT,chr8,200,CC,TT,MAAAAFFKKVVVVV,True,5,7,False,False,1,TRIB1,20\n"
        "chrM g.12417C>CA,chrM,12417,C,CA,MTMHATAAAAKLLL,True,4,14,False,False,1,MT-ND5,80\n"
        "chr1 g.500A>G,chr1,500,A,G,MAAAAWTSEQVVVV,False,5,6,False,False,1,SILENT1,15\n"
    )
    recs = load_isovar_csv(csv_path, sample_id="COLO829")
    assert [r.gene for r in recs] == ["SF3B1", "CDKN2A", "INFRAME1", "TRIB1", "MT-ND5"]
    assert [r.antigen_class for r in recs] == [
        AntigenClass.MISSENSE_SNV,
        AntigenClass.FRAMESHIFT,
        AntigenClass.INFRAME_INDEL,
        AntigenClass.CIS_MNV_PHASED,
        AntigenClass.MITOCHONDRIAL,
    ]
    assert recs[0].somatic_intervals == ((24, 25),)


def test_topiary_min_gene_expression_filter_direct_and_manifest(tmp_path):
    """min_gene_expression drops unexpressed/low-TPM OncoRef genes in fragments, predictions, and runs manifest."""
    from tsamerge.adapters import load_runs_manifest, load_topiary_predictions

    frag_tsv = tmp_path / "oncoref_fragments.tsv"
    frag_tsv.write_text(
        "#orf_method=varcode+oncoref\n"
        "#epitope_method=Topiary\n"
        "#cancer_type=SKCM\n"
        "fragment_id\tsource_type\tsequence\tgene\teffect\tgene_expression\ttarget_intervals\n"
        "f1\tvariant:snv\tAEAATLYGIESF\tSF3B1\tp.P718L\t138.97\t[[5, 6]]\n"
        "f2\tvariant:snv\tGLATEKSRWSG\tOR2T1\tp.A10V\t0.0\t[[4, 5]]\n"
        "f3\tvariant:snv\tKKKLLLMMMVV\tLOWGENE\tp.L5M\t0.45\t[[4, 5]]\n"
        "f4\tvariant:snv\tPPPQQQRRRSS\tNOGENE\tp.P1Q\t\t[[4, 5]]\n"
    )
    all_frags = load_topiary_fragments(frag_tsv, sample_id="COLO829")
    assert [r.gene for r in all_frags] == ["SF3B1", "OR2T1", "LOWGENE", "NOGENE"]

    expr_frags = load_topiary_fragments(frag_tsv, sample_id="COLO829", min_gene_expression=1.0)
    assert [r.gene for r in expr_frags] == ["SF3B1"]
    assert expr_frags[0].metadata["gene_expression"] == "138.97"

    pred_csv = tmp_path / "oncoref_preds.csv"
    pred_csv.write_text(
        "peptide,allele,gene,effect,gene_expression\n"
        "AEAATLYGI,HLA-B*40:02,SF3B1,p.P718L,138.97\n"
        "GLATEKSRW,HLA-A*01:01,OR2T1,p.A10V,0.12\n"
    )
    expr_preds = load_topiary_predictions(pred_csv, sample_id="COLO829", min_gene_expression=1.0)
    assert [r.gene for r in expr_preds] == ["SF3B1"]

    manifest = tmp_path / "runs.json"
    manifest.write_text(
        '{"sample_id": "COLO829", "runs": [{"run_id": "oc_skcm", "format": "topiary_fragments", '
        f'"file": "{frag_tsv.name}", "orf_method": "varcode+oncoref", "epitope_method": "Topiary", '
        '"cancer_type": "SKCM", "min_gene_expression": 1.0}]}\n'
    )
    m_recs, m_runs = load_runs_manifest(manifest, sample_id="COLO829", strict_provenance=True)
    assert [r.gene for r in m_recs] == ["SF3B1"]
    assert m_runs[0].metadata["min_gene_expression"] == "1.0"


def test_scanneo2_and_exacto_and_vaxrank_and_lens_and_pvacseq_and_nextneopi_regressions(tmp_path):
    """Regressions (#44): NaN thresholds, windowed pVACseq coords/per-variant RNA, zero-width del, Exacto TSV, Vaxrank trimmed indels, LENS dedup/placeholders, nextNEOpi Class II."""
    from tsamerge.adapters import load_exacto_proteoform_tsv, load_scanneo2

    # 1. ScanNeo2 NaN values must NOT bypass min_ao / min_tpm thresholds
    sn_tsv = tmp_path / "scanneo.tsv"
    sn_tsv.write_text(
        "mt_epitope_seq\tgene_name\tsupporting\tTPM\tseqtype\n"
        "AAAAKFFFF\tG1\tNaN\t10.0\trnaseq\n"
        "CCCCVDDDD\tG2\t5\tNaN\trnaseq\n"
        "EEEEWGGGG\tG3\t5\t10.0\trnaseq\n"
    )
    sn_recs = load_scanneo2(sn_tsv, min_ao=2.0, min_tpm=1.0)
    assert [r.gene for r in sn_recs] == ["G3"]

    # 2. Windowed pVACseq FASTA must not mis-index full-protein coords; per-variant RNA filter must distinguish variants on same transcript
    pv_fa = tmp_path / "pv.fa"
    pv_fa.write_text(
        ">MT.1.KRAS.ENST00000256078.missense.28R/H\n"
        "AAAAAAAAAAAAA" + "H" + "CCCCCCCCCCCCCCC\n"  # 29-aa window, H is at index 13 (not 27!)
        ">MT.2.KRAS.ENST00000256078.missense.61Q/K\n"
        "DDDDDDDDDDDDD" + "K" + "EEEEEEEEEEEEEEE\n"
    )
    pv_ep = tmp_path / "pv_epitopes.tsv"
    pv_ep.write_text(
        "Transcript\tGene Name\tChromosome\tStart\tReference\tVariant\tProtein Position\tAmino Acid Change\tTumor RNA Depth\tTumor RNA VAF\n"
        "ENST00000256078.1\tKRAS\t12\t25245350\tC\tT\t28\tR/H\t20\t0.25\n"
        "ENST00000256078.1\tKRAS\t12\t25227342\tG\tT\t61\tQ/K\t0\t0.0\n"
    )
    pv_recs = load_pvacseq_fasta(pv_fa, epitopes_tsv=pv_ep, min_rna_depth=5, min_rna_vaf=0.05)
    assert len(pv_recs) == 1
    assert pv_recs[0].protein_change == "p.R28H"
    assert pv_recs[0].genomic_variant == "chr12:25245350:C>T"
    assert pv_recs[0].somatic_intervals == ()

    # 3. Isovar zero-width deletion does not leak pure-WT flanking peptides
    iso_fa = tmp_path / "iso_del.fa"
    iso_fa.write_text(">del1 gene=DELG effect=deletion\nAAAAAAAAAACCCCCCCCCC\n")
    (tmp_path / "iso_del.tsv").write_text("protein_id\tgene\teffect\tmut_start0\tmut_end0\ndel1\tDELG\tdeletion\t10\t10\n")
    iso_recs = load_isovar_fasta(iso_fa)
    assert iso_recs[0].somatic_intervals == ((10, 10),)
    m_del = merge_sources(iso_recs, sample_id="S1")
    m_del.proteins[0].alignment = align_protein_to_wt(m_del.proteins[0], None)
    del_peps = {p.peptide for p in extract_target_peptides(m_del.proteins, min_length=9, max_length=9)}
    assert "AAAAAAAAA" not in del_peps and "CCCCCCCCC" not in del_peps
    assert "AAAAAAAAC" in del_peps

    # 4. Exacto TSV: fusion `::` preserved, germline-only skipped, OOB ignored, and "model"/"domains" in header not INFRAME_INDEL
    ex_tsv = tmp_path / "exacto.tsv"
    ex_tsv.write_text(
        "proteoform_id\treference_gene_name\tamino_acid_sequence\tis_mutant_proteoform\tmutant_amino_acid_segments\tprotein_changes\n"
        "1\tEIF3K--CYP39A1\tMAAAAASSSSSCCCCC\ttrue\t5:6:R1:S1/1:ENSP00000248342.3:p.Ser166::ENSP00000275016.2:p.Ala105\t\n"
        "2\tGERM_ONLY\tMAAAAKSSSSSCCCCC\ttrue\t5:5:R2:G1/1:ENSP00000111111.1:p.Ala6Lys\tp.Ala6Lys\n"
        "3\tOOB_G\tMAAAASSSSS\ttrue\t50:55:R3:S3/1:ENSP00000111111.1:p.Ala51Val\tp.Ala51Val\n"
    )
    ex_recs = load_exacto_proteoform_tsv(ex_tsv)
    assert [r.gene for r in ex_recs] == ["EIF3K--CYP39A1", "OOB_G"]
    assert ex_recs[0].antigen_class is AntigenClass.GENE_FUSION
    assert ex_recs[1].somatic_intervals == ()

    ex_fa = tmp_path / "exacto_model.fa"
    ex_fa.write_text(">exacto|10 gene=TP53 transcript_model=1 domains=2 ENSP00000269305.4:p.Arg175His\nMAAAAHSSSSS\n")
    ex_fa_recs = load_exacto_fasta(ex_fa)
    assert ex_fa_recs[0].antigen_class is AntigenClass.MISSENSE_SNV

    # 5. Vaxrank trimmed empty/'-' ref or alt indels classify as FRAMESHIFT and keep genomic_variant
    vr_csv = tmp_path / "vaxrank.csv"
    vr_csv.write_text(
        "chr,pos,ref,alt,gene_name,variant_types,amino_acids\n"
        "1,1000,CG,,G1,INDEL,MAAAAKSSSSS\n"
        "2,2000,-,A,G2,INDEL,MCCCCVDDDDD\n"
    )
    vr_recs = load_vaxrank_csv(vr_csv)
    assert [r.antigen_class for r in vr_recs] == [AntigenClass.FRAMESHIFT, AntigenClass.FRAMESHIFT]
    assert vr_recs[0].genomic_variant == "chr1:1000:CG>-"
    assert vr_recs[1].genomic_variant == "chr2:2000:->A"

    # 6. LENS dedups by (cid, seq) and ignores '-' / '.' placeholders in virus_id / erv_orf_id
    lens_tsv = tmp_path / "lens_edge.tsv"
    lens_tsv.write_text(
        "candidate_id\tpeptide\tpep_context\tantigen_source\tgene_name\tvirus_id\terv_orf_id\n"
        "C1\tAAAAKFFFF\tAAAAKFFFF\tSNV\tTP53\t-\t.\n"
        "C1\tCCCCVDDDD\tCCCCVDDDD\tSNV\tTP53\t-\t.\n"
    )
    lens_recs = load_lens_report(lens_tsv)
    assert len(lens_recs) == 2
    assert all(r.antigen_class is AntigenClass.MISSENSE_SNV for r in lens_recs)

    # 7. nextNEOpi excludes MHC Class II FASTAs and .fastq files
    nn_dir = tmp_path / "nextneopi_run" / "neoantigens" / "pvacseq"
    nn_dir.mkdir(parents=True)
    (nn_dir / "sample.MHC_I.fasta").write_text(">MT.1.TP53.ENST00000269305.missense.175R/H\nMAAAAHSSSSS\n")
    (nn_dir / "sample.MHC_II.fasta").write_text(">MT.2.CLASS2.ENST00000269305.missense.10A/V\nMCCCCVDDDDD\n")
    (nn_dir / "reads_pvacseq.fastq").write_text("@r1\nACGT\n+\nIIII\n")
    nn_recs = load_nextneopi(tmp_path / "nextneopi_run")
    assert [r.gene for r in nn_recs] == ["TP53"]
