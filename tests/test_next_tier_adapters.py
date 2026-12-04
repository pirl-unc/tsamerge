"""Tests for next-tier native pipeline adapters and WGS germline CDS pre-filtering."""

from __future__ import annotations

import csv
import gzip
import json
import sqlite3
from pathlib import Path
from types import SimpleNamespace

from tsamerge.adapters import (
    load_isovar_csv,
    load_isovar_hypotheses,
    load_nextneopi,
    load_nfcore_epitopeprediction,
    load_pvacsplice_fasta,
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
