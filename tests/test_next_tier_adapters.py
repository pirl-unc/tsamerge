"""Tests for next-tier native pipeline adapters and WGS germline CDS pre-filtering."""

from __future__ import annotations

import csv
import gzip
import json
import sqlite3
from pathlib import Path
from types import SimpleNamespace

from tsamerge.adapters import (
    load_ipepgen,
    load_isovar_csv,
    load_isovar_hypotheses,
    load_nextneopi,
    load_nfcore_epitopeprediction,
    load_pvacsplice_fasta,
    load_scanneo2,
    load_snaf,
    load_topiary_fragments,
    load_vaxrank_csv,
)
from tsamerge.cli import main
from tsamerge.germline import _prefilter_vcf_to_cds
from tsamerge.taxonomy import AntigenClass


def test_load_isovar_csv(tmp_path: Path) -> None:
    p = tmp_path / "isovar-protein-sequences.csv"
    p.write_text(
        "chr,pos,ref,alt,gene,amino_acids,mutation_start_idx,mutation_end_idx,frameshift,passes_all_filters,effect\n"
        "7,140753336,A,T,BRAF,GLATEKSRWSG,5,6,False,True,p.V600E\n"
        "9,21971120,C,CA,CDKN2A,AELLLLHGGAQL,8,12,True,True,p.A12fs\n"
        "1,100,G,A,SKIPME,MMMMMMMMMM,2,3,False,False,p.M3I\n"
    )
    recs = load_isovar_csv(p, sample_id="COLO829")
    assert len(recs) == 2
    assert recs[0].pipeline == "Isovar"
    assert recs[0].gene == "BRAF"
    assert recs[0].genomic_variant == "chr7:140753336:A>T"
    assert recs[0].antigen_class == AntigenClass.MISSENSE_SNV
    assert recs[0].somatic_intervals == ((5, 6),)
    assert recs[1].antigen_class == AntigenClass.FRAMESHIFT
    assert recs[1].somatic_intervals == ((8, 12),)


def test_load_isovar_hypotheses_json_gz_and_tsv(tmp_path: Path) -> None:
    jpath = tmp_path / "hyps.json.gz"
    payload = {
        "sample_name": "COLO829",
        "events": [
            {
                "event_id": "chr7:140753336:A>T",
                "gene": "BRAF",
                "hypotheses": [
                    {
                        "hypothesis_id": "h1",
                        "protein_hypothesis_sequence": "GLATEKSRWSG",
                        "mutation_start": 5,
                        "mutation_end": 6,
                        "passes_all_filters": True,
                        "representative": True,
                        "protein_change": "p.Val600Glu",
                    },
                    {
                        "hypothesis_id": "h2",
                        "protein_hypothesis_sequence": "GLATEKSRWSS",
                        "mutation_start": 5,
                        "mutation_end": 6,
                        "passes_all_filters": True,
                        "representative": False,
                        "protein_change": "p.Val600Glu",
                    },
                    {
                        "hypothesis_id": "h3",
                        "protein_hypothesis_sequence": "BADSEQAAAA",
                        "passes_all_filters": False,
                        "representative": True,
                    },
                ],
            }
        ],
    }
    with gzip.open(jpath, "wt", encoding="utf-8") as fh:
        json.dump(payload, fh)

    recs_all = load_isovar_hypotheses(jpath)
    assert len(recs_all) == 2
    assert recs_all[0].protein_change == "p.V600E"
    assert recs_all[0].somatic_intervals == ((5, 6),)

    recs_rep = load_isovar_hypotheses(jpath, representative_only=True)
    assert len(recs_rep) == 1
    assert recs_rep[0].source_id == "isovar_hyp:h1"

    tpath = tmp_path / "hyps.tsv"
    tpath.write_text(
        "hypothesis_id\tevent_id\tgene\tprotein_hypothesis_sequence\tmutation_start\tmutation_end\tpasses_all_filters\trepresentative\n"
        "th1\tchr7:140753336:A>T\tBRAF\tGLATEKSRWSG\t5\t6\tTrue\tTrue\n"
        "th1\tchr7:140753336:A>T\tBRAF\tGLATEKSRWSG\t5\t6\tTrue\tTrue\n"
        "th2\tchr1:10:A>C\tSKIP\tAAAAAAAAAA\t2\t3\tFalse\tTrue\n"
    )
    recs_tsv = load_isovar_hypotheses(tpath, sample_id="S1")
    assert len(recs_tsv) == 1
    assert recs_tsv[0].source_id == "isovar_hyp:th1"
    assert recs_tsv[0].somatic_intervals == ((5, 6),)


def test_load_topiary_fragments_and_vaxrank_csv(tmp_path: Path) -> None:
    top_path = tmp_path / "fragments.tsv"
    top_path.write_text(
        "#format=topiary_protein_fragment\n"
        "#version=5.0\n"
        "fragment_id\tsequence\tgene\tvariant\teffect\teffect_type\tsource_type\ttarget_intervals\n"
        "frag1\tGLATEKSRWSG\tBRAF\tchr7:140753336:A>T\tp.Val600Glu\tSubstitution\tsomatic_snv\t[[5, 6]]\n"
        "frag2\tMSPLICEPEPTIDE\tALDOA\tchr16:30064411\tnovel_exon\tSplice\tsplice\t[[1, 14]]\n"
    )
    trecs = load_topiary_fragments(top_path, sample_id="COLO829")
    assert len(trecs) == 2
    assert trecs[0].pipeline == "Topiary"
    assert trecs[0].somatic_intervals == ((5, 6),)
    assert trecs[0].protein_change == "p.V600E"
    assert trecs[1].antigen_class == AntigenClass.NOVEL_SPLICE

    vax_path = tmp_path / "vaccine_peptides.csv"
    vax_path.write_text(
        "chr,pos,ref,alt,gene_name,effect,source_kind,amino_acids,targetable_intervals,mutation_start,mutation_end\n"
        '7,140753336,A,T,BRAF,p.V600E,mutation,IGDFGLATEKSRWSGSHQFEQLSGS,"[[2, 3], [18, 19]]",9,10\n'
        '1,200,C,T,FUSGENE,fusion,fusion,AAAAAAAAAACCCCCCCCCC,"[[10, 10]]",10,10\n'
        ',,,,MAGEA3,cta,cta,MPRAPKRQRCMPEEDLQSQSETQGLE,"[[0, 26]]",,\n'
    )
    vrecs = load_vaxrank_csv(vax_path, sample_id="COLO829")
    assert len(vrecs) == 3
    assert vrecs[0].pipeline == "Vaxrank"
    assert vrecs[0].genomic_variant == "chr7:140753336:A>T"
    # Prefers multi-interval targetable_intervals over single mutation_start/end
    assert vrecs[0].somatic_intervals == ((2, 3), (18, 19))
    # Preserves zero-width fusion/deletion junction boundary
    assert vrecs[1].somatic_intervals == ((10, 10),)
    # Preserves whole-sequence CTA targetable interval
    assert vrecs[2].antigen_class == AntigenClass.CTA
    assert vrecs[2].somatic_intervals == ((0, 26),)

    # Float-formatted pandas integer indices in Isovar CSV ('5.0', '6.0')
    iso_float = tmp_path / "isovar_float.csv"
    iso_float.write_text(
        "chr,pos,ref,alt,gene,protein_sequence,protein_sequence_mutation_start_idx,protein_sequence_mutation_end_idx,passes_all_filters,effect\n"
        "7,140753336,A,T,BRAF,GLATEKSRWSG,5.0,6.0,True,p.V600E\n"
    )
    f_recs = load_isovar_csv(iso_float, sample_id="COLO829")
    assert len(f_recs) == 1
    assert f_recs[0].somatic_intervals == ((5, 6),)


def test_load_pvacsplice_nfcore_nextneopi_snaf(tmp_path: Path) -> None:
    pv_path = tmp_path / "sample.pvacsplice.fasta"
    pv_path.write_text(
        ">WT.1.SF3B1.ENST00000335508.splice\nAAAAAAAAAAAA\n"
        ">MT.1.SF3B1.ENST00000335508.splice\nMSPLICEMUTANTSEQ\n"
    )
    pv_recs = load_pvacsplice_fasta(pv_path)
    assert len(pv_recs) == 1
    assert pv_recs[0].pipeline == "pVACsplice"
    assert pv_recs[0].antigen_class == AntigenClass.NOVEL_SPLICE
    assert pv_recs[0].gene == "SF3B1"

    nf_path = tmp_path / "nfcore_predictions.tsv"
    nf_path.write_text(
        "sequence\tchr\tpos\tref\talt\tgene\tmutation\tallele\n"
        "LATEKSRWS\t7\t140753336\tA\tT\tBRAF\tp.Val600Glu\tHLA-A*01:01\n"
        "LATEKSRWS\t7\t140753336\tA\tT\tBRAF\tp.Val600Glu\tHLA-B*08:01\n"
    )
    nf_recs = load_nfcore_epitopeprediction(nf_path)
    assert len(nf_recs) == 1
    assert nf_recs[0].pipeline == "nf-core/epitopeprediction"
    assert nf_recs[0].genomic_variant == "chr7:140753336:A>T"
    assert nf_recs[0].protein_change == "p.V600E"

    nn_path = tmp_path / "nextneopi.tsv"
    nn_path.write_text(
        "Chromosome\tStart\tReference\tVariant\tGene Name\tVariant Type\tHGVSp\tMT Epitope Seq\n"
        "7\t140753336\tA\tT\tBRAF\tmissense\tp.Val600Glu\tLATEKSRWS\n"
        "9\t21971120\tC\tCA\tCDKN2A\tFS\tp.Ala12fs\tLLHGGAQLA\n"
    )
    nn_recs = load_nextneopi(nn_path)
    assert len(nn_recs) == 2
    assert nn_recs[0].pipeline == "nextNEOpi"
    assert nn_recs[0].antigen_class == AntigenClass.MISSENSE_SNV
    assert nn_recs[1].antigen_class == AntigenClass.FRAMESHIFT

    snaf_path = tmp_path / "T_candidates.txt"
    snaf_path.write_text(
        "peptide\tuid\tsymbol\tscore\n"
        "SVSPLICEK\tENSG000001:E1.2-E3.1\tALDOA\t0.92\n"
    )
    snaf_recs = load_snaf(snaf_path)
    assert len(snaf_recs) == 1
    assert snaf_recs[0].pipeline == "SNAF"
    assert snaf_recs[0].gene == "ALDOA"
    assert snaf_recs[0].antigen_class == AntigenClass.NOVEL_SPLICE


def test_cli_merges_next_tier_adapters(tmp_path: Path) -> None:
    iso_csv = tmp_path / "isovar.csv"
    iso_csv.write_text("chr,pos,ref,alt,gene,amino_acids,passes_all_filters\n7,140753336,A,T,BRAF,GLATEKSRWSG,True\n")
    top_tsv = tmp_path / "topiary.tsv"
    top_tsv.write_text("fragment_id\tsequence\tgene\tvariant\teffect\nfr1\tGLATEKSRWSG\tBRAF\tchr7:140753336:A>T\tp.V600E\n")
    snaf_tsv = tmp_path / "snaf.tsv"
    snaf_tsv.write_text("peptide\tuid\tsymbol\nSVSPLICEKL\tE1-E3\tALDOA\n")

    out = tmp_path / "merged_out"
    assert (
        main(
            [
                "merge",
                "--sample-id",
                "S1",
                "--isovar-csv",
                str(iso_csv),
                "--topiary-fragments",
                str(top_tsv),
                "--snaf",
                str(snaf_tsv),
                "--output-dir",
                str(out),
                "--no-zip",
            ]
        )
        == 0
    )
    rows = list(csv.DictReader((out / "S1_clean_proteins.tsv").open(), delimiter="\t"))
    assert len(rows) == 2
    by_gene = {r["genes"]: r for r in rows}
    assert set(by_gene["BRAF"]["pipelines"].split(",")) == {"Isovar", "Topiary"}
    assert by_gene["ALDOA"]["pipelines"] == "SNAF"
    assert by_gene["ALDOA"]["antigen_class"] == "Novel Mutant Splice"


def test_prefilter_vcf_to_cds_keeps_coding_and_svs_drops_intergenic(tmp_path: Path) -> None:
    db_path = tmp_path / "mock_ensembl.db"
    conn = sqlite3.connect(db_path)
    conn.execute("CREATE TABLE cds (seqname TEXT, start INT, end INT)")
    conn.execute("INSERT INTO cds VALUES ('7', 1000, 1100)")
    conn.commit()
    conn.close()
    mock_genome = SimpleNamespace(db=SimpleNamespace(local_db_path=str(db_path)))

    vcf_in = tmp_path / "wgs_germline.vcf.gz"
    with gzip.open(vcf_in, "wt", encoding="utf-8") as fh:
        fh.write(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr7\t500\trs_intergenic\tA\tG\t99\tPASS\t.\n"
            "chr7\t1050\trs_cds\tC\tT\t99\tPASS\t.\n"
            "chr7\t985\trs_del_overlap\tACGTACGTACGTACGT\tA\t99\tPASS\t.\n"
            "chr7\t1055\trs_lowqual\tG\tA\t10\tLowQual\t.\n"
            "chr7\t50000\tMantaDUP:1\tA\t<DUP:TANDEM>\t200\tPASS\tEND=60000;SVTYPE=DUP\n"
        )

    vcf_out = tmp_path / "coding.vcf"
    assert _prefilter_vcf_to_cds(vcf_in, mock_genome, out_path=vcf_out, only_passing=True, pad_bp=10) is True
    kept_ids = [ln.split("\t")[2] for ln in vcf_out.read_text().splitlines() if not ln.startswith("#")]
    assert kept_ids == ["rs_cds", "rs_del_overlap", "MantaDUP:1"]


def test_load_scanneo2_neoepitopes_and_effects(tmp_path: Path) -> None:
    epi_path = tmp_path / "mhc-I_neoepitopes_all.txt"
    epi_path.write_text(
        "chrom\tstart\tend\tallele\tgene_id\tgene_name\ttranscript_id\tsource\tgroup\tseqtype\tvar_type\t"
        "wt_epitope_seq\tmt_epitope_seq\tvaf\tsupporting\tTPM\n"
        "7\t140753335\t140753336\tHLA-A*01:01\tENSG1\tBRAF\tENST1\tsomatic.snvs\ttumor\trnaseq\tmissense_variant\t"
        "GLATVKSRW\tGLATEKSRW\t0.45\t20\t12.5\n"
        "7\t140753335\t140753336\tHLA-B*08:01\tENSG1\tBRAF\tENST1\tsomatic.snvs\ttumor\trnaseq\tmissense_variant\t"
        "GLATVKSRW\tGLATEKSRW\t0.45\t20\t12.5\n"
        "1\t1000\t1200\tHLA-A*01:01\tENSG2\tTP53\tENST2\texitrons\ttumor\trnaseq\texitron_splicing\t"
        "$$$$$$$$$\tALQESITRNK\t0.2\t5\t8.0\n"
        "chr19|chr6\t39124653|46652490\t39124654|46652491\tHLA-A*01:01\tENSG3|ENSG4\tEIF3K|CYP39A1\tENST3|ENST4\t"
        "fusions\ttumor\trnaseq\tin_frame_fusion\t$$$$$$$$$\tKEIFCYPFVS\t0.3\t12\t15.0\n"
        "2\t500\t501\tHLA-A*01:01\tENSG5\tLOWGENE\tENST5\tsomatic.snvs\ttumor\tdnaseq\tmissense_variant\t"
        "AAAAAAAAA\tAAAAAAAAB\t0.1\t1\t0.0\n"
    )
    recs = load_scanneo2(epi_path, sample_id="S1", min_ao=3, seqtype="rnaseq")
    assert len(recs) == 3  # deduplicated across alleles, DNA/low-AO row filtered
    by_gene = {r.gene: r for r in recs}
    assert by_gene["BRAF"].antigen_class == AntigenClass.MISSENSE_SNV
    assert by_gene["BRAF"].genomic_variant == "chr7:140753335-140753336"
    assert by_gene["TP53"].antigen_class == AntigenClass.NOVEL_SPLICE
    assert by_gene["EIF3K--CYP39A1"].antigen_class == AntigenClass.GENE_FUSION
    assert by_gene["EIF3K--CYP39A1"].genomic_variant == "chr19:39124653--chr6:46652490"

    eff_path = tmp_path / "altsplicing_variant_effects.tsv"
    eff_path.write_text(
        "chrom\tstart\tend\tgene_id\tgene_name\ttranscript_id\tsource\tgroup\tseqtype\tvar_type\t"
        "wt_subseq\tmt_subseq\taa_var_start\taa_var_end\tvaf\tao\tdp\tTPM\n"
        "3\t5000\t5100\tENSG6\tALDOA\tENST6\taltsplicing\ttumor\trnaseq\texon_skip\t"
        "MMMMMAAAAANNNNN\tMMMMMTTTTTNNNNN\t5\t9\t0.3\t10\t33\t22.0\n"
    )
    eff_recs = load_scanneo2(eff_path, sample_id="S1")
    assert len(eff_recs) == 1
    assert eff_recs[0].antigen_class == AntigenClass.NOVEL_SPLICE
    assert eff_recs[0].somatic_intervals == ((5, 10),)


def test_load_ipepgen_tsv_and_fasta_and_cli(tmp_path: Path) -> None:
    tsv_path = tmp_path / "prioritized.tsv"
    tsv_path.write_text(
        "peptide\tgene_name\torigin\tpepquery_confident\tblast_novel\tbest_allele\tpresentation_score\n"
        "GLATEKSRW\tBRAF\tmissense_variant\tYes\tYes\tHLA-A*01:01\t0.92\n"
        "NONNOVELK\tTP53\tmissense_variant\tYes\tNo\tHLA-A*01:01\t0.88\n"
        "LOWCONFKL\tKRAS\tmissense_variant\tNo\tYes\tHLA-A*01:01\t0.10\n"
    )
    recs_tsv = load_ipepgen(tsv_path, sample_id="S1")
    assert len(recs_tsv) == 1
    assert recs_tsv[0].pipeline == "iPepGen"
    assert recs_tsv[0].sequence == "GLATEKSRW"
    assert recs_tsv[0].gene == "BRAF"
    assert recs_tsv[0].antigen_class == AntigenClass.MISSENSE_SNV

    fa_path = tmp_path / "ipepgen.fasta"
    fa_path.write_text(
        ">sp|P15056|BRAF_HUMAN Canonical reference\n"
        "MAALSGGGGGGAEPGQALFNGDMEPEAGAGAGAAASSAADPAIPEEVWNIKQMIK\n"
        ">generic|fusion_EIF3K_CYP39A1__1__chr19:39124653_chr6:46652490\n"
        "KEIFCYPFUSIONPEP\n"
        ">novel|MSTRG.100.1 frame=1\n"
        "MNOVELORFPEPTIDE\n"
    )
    recs_fa = load_ipepgen(fa_path, sample_id="S1")
    assert len(recs_fa) == 2  # canonical sp| reference entry skipped
    assert recs_fa[0].gene == "EIF3K--CYP39A1"
    assert recs_fa[0].antigen_class == AntigenClass.GENE_FUSION
    assert recs_fa[1].antigen_class == AntigenClass.NONCANONICAL_ORF

    # CLI integration check for --scanneo2 and --ipepgen
    sn_path = tmp_path / "sn.tsv"
    sn_path.write_text(
        "chrom\tstart\tend\tgene_name\tsource\tvar_type\tmt_epitope_seq\n"
        "7\t140753335\t140753336\tBRAF\tsomatic.snvs\tmissense_variant\tGLATEKSRW\n"
    )
    out = tmp_path / "cli_out"
    assert (
        main(
            [
                "merge",
                "--sample-id",
                "S1",
                "--scanneo2",
                str(sn_path),
                "--ipepgen",
                str(tsv_path),
                "--ipepgen",
                str(fa_path),
                "--output-dir",
                str(out),
                "--no-zip",
            ]
        )
        == 0
    )
    rows = list(csv.DictReader((out / "S1_clean_proteins.tsv").open(), delimiter="\t"))
    by_gene = {r["genes"]: r for r in rows}
    assert set(by_gene["BRAF"]["pipelines"].split(",")) == {"ScanNeo2", "iPepGen"}
    assert by_gene["EIF3K--CYP39A1"]["pipelines"] == "iPepGen"
