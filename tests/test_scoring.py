"""Tests for mhctools-backed MHC Class I rescoring hooks and Biognosys workflow."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

from tsamerge.adapters import (
    load_exacto_proteoform_tsv,
    load_isovar_fasta,
    load_pvacseq_fasta,
)
from tsamerge.alignment import ReferenceProteome, align_protein_to_wt
from tsamerge.cli import main
from tsamerge.export import export_multi_sample_bundle
from tsamerge.merge import collapse_alt_isoforms, merge_sources
from tsamerge.models import SourceRecord
from tsamerge.peptides import extract_target_peptides
from tsamerge.scoring import (
    AlleleScore,
    MHCflurryScorer,
    MHCToolsScorer,
    PrecomputedScorer,
    SelectionCriteria,
    load_scores_tsv,
    normalize_hla_allele,
    save_scores_tsv,
    score_and_filter_peptides,
    summarize_proteins_from_peptides,
)
from tsamerge.taxonomy import AntigenClass


@dataclass
class _FakePred:
    kind: str
    allele: str
    value: float | None = None
    score: float | None = None
    percentile_rank: float | None = None


@dataclass
class _FakePeptideResult:
    peptide: str
    preds: list[_FakePred]


class _FakeMHCToolsPredictor:
    def __init__(self, results: list[_FakePeptideResult]) -> None:
        self._results = results
        self.last_peptides: list[str] = []
        self.last_n_flanks: list[str] | None = None
        self.last_c_flanks: list[str] | None = None

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        self.last_peptides = list(peptides)
        self.last_n_flanks = n_flanks
        self.last_c_flanks = c_flanks
        pep_set = set(peptides)
        return [r for r in self._results if r.peptide in pep_set]


def test_allele_normalization() -> None:
    assert normalize_hla_allele("HLA-A01:01") == "HLA-A*01:01"
    assert normalize_hla_allele("HLA-A0201") == "HLA-A*02:01"
    assert normalize_hla_allele("A0201") == "HLA-A*02:01"
    assert normalize_hla_allele("c*03:04") == "HLA-C*03:04"
    assert normalize_hla_allele("B08:01") == "HLA-B*08:01"
    assert normalize_hla_allele("HLA-E*01:01") == "HLA-E*01:01"
    assert normalize_hla_allele("H-2-Kb") == "H2-K*b"
    assert normalize_hla_allele("H2-Kb") == "H2-K*b"
    assert normalize_hla_allele("DLA-88*001:01") == "DLA-88*001:01"


def test_mhctools_scorer_netmhcpan_and_mhcflurry_flanks() -> None:
    fake_nm = _FakeMHCToolsPredictor([
        _FakePeptideResult(
            "AALAEAATL",
            [
                _FakePred("pMHC_affinity", "HLA-C*03:04", value=18.47, score=0.73, percentile_rank=0.103),
                _FakePred("pMHC_presentation", "HLA-C*03:04", value=None, score=0.753, percentile_rank=0.085),
                _FakePred("pMHC_affinity", "HLA-A*01:01", value=18500.0, score=0.05, percentile_rank=15.0),
                _FakePred("pMHC_presentation", "HLA-A*01:01", value=None, score=0.001, percentile_rank=12.4),
            ],
        )
    ])
    nm_scorer = MHCToolsScorer(fake_nm, name="netmhcpan")
    nm_rows = nm_scorer.score(["AALAEAATL"], ["HLA-A*01:01", "HLA-C*03:04"])
    assert len(nm_rows) == 2
    c03 = next(r for r in nm_rows if r.allele == "HLA-C*03:04")
    assert c03.rank_el_pct == 0.085
    assert c03.affinity_nm == 18.47

    fake_mf = _FakeMHCToolsPredictor([
        _FakePeptideResult(
            "AALAEAATL",
            [
                _FakePred("pMHC_affinity", "HLA-C*03:04", value=19.40, score=0.72, percentile_rank=0.026),
                _FakePred("pMHC_presentation", "HLA-C*03:04", value=None, score=0.933372, percentile_rank=0.074718),
                _FakePred("antigen_processing", "", value=None, score=0.352, percentile_rank=None),
            ],
        )
    ])
    mf_scorer = MHCflurryScorer(use_flanks=True, predictor=fake_mf)
    mf_rows = mf_scorer.score(
        ["AALAEAATL"],
        ["HLA-C*03:04"],
        flanks={"AALAEAATL": ("GGGGG", "YYYYY")},
    )
    assert len(mf_rows) == 1
    assert mf_rows[0].presentation_pct == 0.074718
    assert mf_rows[0].presentation_score == 0.933372
    assert mf_rows[0].processing_score == 0.352
    assert fake_mf.last_n_flanks == ["GGGGG"]
    assert fake_mf.last_c_flanks == ["YYYYY"]


def test_union_intersection_same_allele_and_cache(tmp_path: Path) -> None:
    wt = "MMMMMMMMMM" + "AALAEAATPY" + "VVVVVVVVVV"
    mut = "MMMMMMMMMM" + "AALAEAATLY" + "VVVVVVVVVV"
    proteome = ReferenceProteome.from_dict(wt_by_gene={"SF3B1": [("ENSP_SF3B1", wt)]})

    res = merge_sources(
        [SourceRecord("Isovar", "iso1", mut, "SF3B1", AntigenClass.MISSENSE_SNV, protein_change="p.P19L")],
        sample_id="COLO829",
    )
    for p in res.proteins:
        p.alignment = align_protein_to_wt(p, proteome)
    peps = extract_target_peptides(res.proteins, proteome=proteome, min_length=9, max_length=10)
    target_peps = [p for p in peps if p.peptide in ("AALAEAATL", "AALAEAATLY")]
    assert len(target_peps) == 2

    nm_scores = PrecomputedScorer(
        [
            AlleleScore("AALAEAATL", "HLA-C*03:04", "netmhcpan", rank_el_pct=0.085, affinity_nm=18.47),
            AlleleScore("AALAEAATL", "HLA-A*01:01", "netmhcpan", rank_el_pct=12.4, affinity_nm=18500.0),
            AlleleScore("AALAEAATLY", "HLA-A*01:01", "netmhcpan", rank_el_pct=0.469, affinity_nm=3398.42),
            AlleleScore("AALAEAATLY", "HLA-C*03:04", "netmhcpan", rank_el_pct=9.5, affinity_nm=9500.0),
        ],
        predictor="netmhcpan",
    )
    mf_scores = PrecomputedScorer(
        [
            AlleleScore("AALAEAATL", "HLA-C*03:04", "mhcflurry", presentation_pct=0.0747, presentation_score=0.93, affinity_nm=19.4),
            AlleleScore("AALAEAATL", "HLA-A*01:01", "mhcflurry", presentation_pct=40.0, presentation_score=0.01, affinity_nm=14000.0),
            AlleleScore("AALAEAATLY", "HLA-A*01:01", "mhcflurry", presentation_pct=5.5, presentation_score=0.04, affinity_nm=8800.0),
            AlleleScore("AALAEAATLY", "HLA-C*03:04", "mhcflurry", presentation_pct=3.9, presentation_score=0.07, affinity_nm=1500.0),
        ],
        predictor="mhcflurry",
    )

    cache_path = tmp_path / "scores_cache.tsv"
    kept_u, excl_u, raw_rows = score_and_filter_peptides(
        target_peps,
        alleles=["HLA-A*01:01", "HLA-C*03:04"],
        scorers=[nm_scores, mf_scores],
        criteria=SelectionCriteria(mode="union", max_netmhcpan_rank_el_pct=2.0, max_mhcflurry_presentation_pct=2.0),
        score_cache=cache_path,
    )
    assert len(kept_u) == 2
    assert len(excl_u) == 0
    assert len(raw_rows) == 8
    assert cache_path.exists()
    assert len(load_scores_tsv(cache_path)) == 8

    # Verify same-allele lookup (no cross-allele misreporting)
    by_p = {p.peptide: p for p in kept_u}
    ly = by_p["AALAEAATLY"]
    assert ly.scores["netmhcpan_best_allele"] == "HLA-A*01:01"
    assert ly.scores["mhcflurry_best_allele"] == "HLA-C*03:04"
    assert ly.scores["mhcflurry_pres_pr_at_netmhcpan_allele"] == 5.5
    assert ly.scores["pass_netmhcpan"] is True
    assert ly.scores["pass_mhcflurry"] is False
    assert ly.scores["pass_selection"] is True

    # Intersection keeps only AALAEAATL
    kept_i, excl_i, _ = score_and_filter_peptides(
        target_peps,
        alleles=["HLA-A*01:01", "HLA-C*03:04"],
        scorers=[nm_scores, mf_scores],
        criteria=SelectionCriteria(mode="intersection", max_netmhcpan_rank_el_pct=2.0, max_mhcflurry_presentation_pct=2.0),
    )
    assert [p.peptide for p in kept_i] == ["AALAEAATL"]
    assert [p.peptide for p in excl_i] == ["AALAEAATLY"]

    # Protein rollup & zero-peptide filtering
    kept_prots, empty_prots = summarize_proteins_from_peptides(res.proteins, kept_i, filter_empty=True)
    assert len(kept_prots) == 1
    assert len(empty_prots) == 0
    assert kept_prots[0].peptide_summary["n_passing_peptides"] == 1
    assert kept_prots[0].peptide_summary["netmhcpan_best_el_pr"] == 0.085
    assert kept_prots[0].peptide_summary["mhcflurry_best_pres_pr"] == 0.0747


def test_il_indistinguishable_wt_subtraction() -> None:
    wt = "MMMMMMMMMM" + "AALALAAAA" + "VVVVVVVVVV"
    mut = "MMMMMMMMMM" + "AALAIAAAA" + "VVVVVVVVVV"
    proteome = ReferenceProteome.from_dict(wt_by_gene={"G1": [("ENSP1", wt)]})
    res = merge_sources([SourceRecord("Isovar", "i1", mut, "G1", AntigenClass.MISSENSE_SNV)], sample_id="S1")
    res.proteins[0].alignment = align_protein_to_wt(res.proteins[0], proteome)

    exact_peps = {p.peptide for p in extract_target_peptides(res.proteins, proteome=proteome, min_length=9, max_length=9)}
    il_peps = {
        p.peptide
        for p in extract_target_peptides(
            res.proteins, proteome=proteome, min_length=9, max_length=9, il_indistinguishable=True
        )
    }
    assert "AALAIAAAA" in exact_peps
    assert "AALAIAAAA" not in il_peps


def test_collapse_alt_isoforms_pvacseq() -> None:
    wt = "GGGGGGGGGG" + "AALAEAATPY" + "CCCCCCCCCC"
    mut_iso = "GGGGGGGGGG" + "AALAEAATLY" + "CCCCCCCCCC"
    mut_pv_alt1 = "DDDDDDDDDD" + "AALAEAATLY" + "EEEEEEEEEE"
    mut_pv_alt2 = "FFFFFFFFFF" + "AALAEAATLY" + "HHHHHHHHHH"
    proteome = ReferenceProteome.from_dict(wt_by_gene={"SF3B1": [("ENSP1", wt)]})

    res = merge_sources(
        [
            SourceRecord("Isovar", "i1", mut_iso, "SF3B1", AntigenClass.MISSENSE_SNV, protein_change="p.P19L"),
            SourceRecord("pVACseq", "pv1", mut_pv_alt1, "SF3B1", AntigenClass.MISSENSE_SNV, protein_change="p.P19L"),
            SourceRecord("pVACseq", "pv2", mut_pv_alt2, "SF3B1", AntigenClass.MISSENSE_SNV, protein_change="p.P19L"),
            # Short LENS window contained in ALL 3 isoforms must NOT prevent pVACseq alt-isoform collapsing!
            SourceRecord("LENS", "l1", "AALAEAATLY", "SF3B1", AntigenClass.MISSENSE_SNV, protein_change="p.P19L"),
        ],
        sample_id="S1",
    )
    for p in res.proteins:
        p.alignment = align_protein_to_wt(p, proteome)
    peps = [
        p
        for p in extract_target_peptides(res.proteins, proteome=proteome, min_length=9, max_length=9)
        if p.peptide == "AALAEAATL"
    ]
    assert len(res.proteins) == 3
    collapse_alt_isoforms(res, peps)
    assert len(res.proteins) == 1
    assert res.proteins[0].pipelines == ("Isovar", "pVACseq", "LENS")
    assert len(res.proteins[0].collapsed_alt_isoforms) == 2 + 2  # 2 pVACseq exact + 2 LENS substrings attached to them
    assert any(e.resolution == "alt_isoform_same_peptides" for e in res.provenance)
    assert peps[0].canonical_protein_ids == (res.proteins[0].seq_id,)


def test_new_adapters_exacto_tsv_isovar_tsv_pvacseq_rna_and_pvacfuse(tmp_path: Path) -> None:
    # Includes somatic DNA (S5158), germline SNP (G673066), and unmutated RNA-only IRT flank (empty dna_vars)
    ex_tsv = tmp_path / "COLO829_antigen_prediction_proteoform_list.tsv"
    huge_reads = ",".join(f"read_{i}" for i in range(20000))
    ex_tsv.write_text(
        "proteoform_id\treference_gene_name\tprotein_changes\tdna_variants\tmutant_amino_acid_segments\tamino_acid_sequence\tassembled_transcript_read_names\n"
        f"337\tSMYD5\t369:416:ENSP00000374152.4:p.Glu370CysfsTer48:34235\tchr2:73225782:G>A\t"
        f"0:1:R0/IRT/unknown::ENSP00000374152.4:p.Met1_Arg2insX;"
        f"2:2:R1/SNV/inframe:S5158/SNV/identical:ENSP00000374152.4:p.Asp3GlyfsTer48;"
        f"8:8:R2/SNV/inframe:G673066/SNV/identical:ENSP00000374152.4:p.Ala9Val\t"
        f"MRDPGAAAPL*\t{huge_reads}\n"
    )
    ex_recs = load_exacto_proteoform_tsv(ex_tsv, sample_id="COLO829")
    assert len(ex_recs) == 1
    assert ex_recs[0].gene == "SMYD5"
    assert ex_recs[0].sequence == "MRDPGAAAPL"
    assert ex_recs[0].protein_change == "p.D3GfsTer48"
    assert ex_recs[0].antigen_class == AntigenClass.FRAMESHIFT
    # Only the S* somatic DNA segment (2..3) is retained; both IRT flank (0..2) and germline G673066 (8..9) are excluded!
    assert ex_recs[0].somatic_intervals == ((2, 3),)

    iso_fa = tmp_path / "COLO829.fasta"
    iso_fa.write_text(">prot_001\nMAALAEAATLYK\n")
    iso_tsv = tmp_path / "COLO829.proteins.tsv"
    iso_tsv.write_text(
        "protein_id\tgene\tevent\teffect\tprotein_change\n"
        "prot_001\tSF3B1\tchr2:197402055:G>A\tSubstitution\tp.P718L\n"
    )
    iso_recs = load_isovar_fasta(iso_fa, sample_id="COLO829")
    assert len(iso_recs) == 1
    assert iso_recs[0].gene == "SF3B1"
    assert iso_recs[0].genomic_variant == "chr2:197402055:G>A"
    assert iso_recs[0].protein_change == "p.P718L"

    # pVACseq dot-delimited header + RNA expression filtering via epitopes TSV
    pv_fa = tmp_path / "COLO829.full_proteins.fasta"
    pv_fa.write_text(
        ">MT.6.TNFRSF8.ENST00000263932.missense.215P/S\nMAALAEAATLYK\n"
        ">MT.7.UNEXPR.ENST00000999999.missense.10A/V\nMGGGGGGGGGGK\n"
    )
    pv_ep = tmp_path / "COLO829.MHC_I.all_epitopes.tsv"
    pv_ep.write_text(
        "Chromosome\tStart\tReference\tVariant\tTranscript\tGene Name\tTumor RNA Depth\tTumor RNA VAF\n"
        "1\t12123456\tC\tT\tENST00000263932\tTNFRSF8\t12\t0.5\n"
        "1\t12999999\tC\tT\tENST00000999999\tUNEXPR\t0\t0.0\n"
    )
    pv_recs = load_pvacseq_fasta(pv_fa, sample_id="COLO829", epitopes_tsv=pv_ep, min_rna_depth=1, min_rna_vaf=0.001)
    assert len(pv_recs) == 1
    assert pv_recs[0].gene == "TNFRSF8"
    assert pv_recs[0].protein_change == "p.P215S"
    assert pv_recs[0].genomic_variant == "chr1:12123456:C>T"

    pf_fa = tmp_path / "HCC1395_pvacfuse.fasta"
    pf_fa.write_text(">0.EIF3K_CYP39A1.ENST000001.frameshift.123\nMMMRRRDFSVEENFF\n")
    pf_recs = load_pvacseq_fasta(pf_fa, sample_id="HCC1395")
    assert len(pf_recs) == 1
    assert pf_recs[0].gene == "EIF3K--CYP39A1"
    assert pf_recs[0].antigen_class == AntigenClass.GENE_FUSION


def test_cli_merge_with_precomputed_scores_multi_args_and_standalone_score(tmp_path: Path) -> None:
    iso_fa = tmp_path / "iso.fasta"
    iso_fa.write_text(">p1 gene=SF3B1 variant=chr2:197402055:G>A protein_change=p.P718L\nAALAEAATLY\n")
    scores_tsv = tmp_path / "scores.tsv"
    save_scores_tsv(
        scores_tsv,
        [
            AlleleScore("AALAEAATL", "HLA-C*03:04", "netmhcpan", rank_el_pct=0.085, affinity_nm=18.47),
            AlleleScore("AALAEAATL", "HLA-C*03:04", "mhcflurry", presentation_pct=0.0747, presentation_score=0.93, affinity_nm=19.4),
            AlleleScore("ALAEAATLY", "HLA-C*03:04", "netmhcpan", rank_el_pct=15.0, affinity_nm=9000.0),
            AlleleScore("ALAEAATLY", "HLA-C*03:04", "mhcflurry", presentation_pct=20.0, presentation_score=0.02, affinity_nm=12000.0),
            AlleleScore("AALAEAATLY", "HLA-C*03:04", "netmhcpan", rank_el_pct=25.0, affinity_nm=15000.0),
            AlleleScore("AALAEAATLY", "HLA-C*03:04", "mhcflurry", presentation_pct=30.0, presentation_score=0.01, affinity_nm=18000.0),
        ],
    )

    out_dir = tmp_path / "bundle"
    rc = main([
        "merge",
        "--sample-id", "COLO829",
        "--isovar", str(iso_fa),
        "--min-peptide-length", "9",
        "--max-peptide-length", "10",
        "--alleles", "HLA-C*03:04", "HLA-A*01:01",
        "--scores-tsv", str(scores_tsv),
        "--filter-proteins-with-peptides",
        "--output-dir", str(out_dir),
        "--no-zip",
    ])
    assert rc == 0

    pep_fa_text = (out_dir / "COLO829_clean_peptides.fasta").read_text()
    assert "netmhcpan_allele:HLA-C*03:04" in pep_fa_text
    assert "netmhcpan_el_pr:0.085" in pep_fa_text
    assert "mhcflurry_allele:HLA-C*03:04" in pep_fa_text
    assert "mhcflurry_pres_pr:0.0747" in pep_fa_text
    assert "OS=Custom GN=" in pep_fa_text
    assert "ALAEAATLY" not in pep_fa_text

    prot_fa_text = (out_dir / "COLO829_clean_nonredundant_proteins.fasta").read_text()
    assert "peps:1" in prot_fa_text
    assert "netmhcpan_el_pr:0.085" in prot_fa_text
    assert "OS=Custom GN=" in prot_fa_text

    # Standalone `tsamerge score` CLI
    pep_in = tmp_path / "peps.txt"
    pep_in.write_text("AALAEAATL\nALAEAATLY\n")
    scored_out = tmp_path / "scored.tsv"
    rc2 = main([
        "score",
        "--peptides", str(pep_in),
        "--alleles", "HLA-C*03:04",
        "--scores-tsv", str(scores_tsv),
        "--output-tsv", str(scored_out),
    ])
    assert rc2 == 0
    rows = list(csv.DictReader(scored_out.open(), delimiter="\t"))
    assert [r["peptide"] for r in rows] == ["AALAEAATL"]
    assert rows[0]["mhcflurry_pres_pr"] == "0.074700"


def test_export_multi_sample_bundle(tmp_path: Path) -> None:
    r1 = merge_sources([SourceRecord("Isovar", "i1", "AALAEAATLY", "SF3B1", AntigenClass.MISSENSE_SNV)], sample_id="COLO829")
    r2 = merge_sources([SourceRecord("Isovar", "i2", "AARLLSELYK", "MAU2", AntigenClass.MISSENSE_SNV)], sample_id="HCC1395")
    for r in (r1, r2):
        for p in r.proteins:
            p.alignment = align_protein_to_wt(p, None)
        r.peptides = extract_target_peptides(r.proteins, min_length=9, max_length=9)

    out_dir = tmp_path / "biognosys_multi"
    zip_path = export_multi_sample_bundle([r1, r2], out_dir, title="Biognosys Combined Delivery")
    assert zip_path.exists()
    readme = (out_dir / "README.md").read_text()
    assert "**COLO829**" in readme
    assert "**HCC1395**" in readme
    assert (out_dir / "COLO829_clean_nonredundant_proteins.fasta").exists()
    assert (out_dir / "HCC1395_clean_nonredundant_proteins.fasta").exists()


def test_short_peptides_below_min_length_are_never_predicted_or_passed() -> None:
    """Sequences shorter than min_length (e.g., 1-aa 'M' or 5-mer) must never be
    sent to MHC predictors and must never pass selection."""
    from tsamerge.models import PeptideAnnotation, PeptideRecord

    def _mk_pep(seq: str) -> PeptideRecord:
        return PeptideRecord(
            peptide=seq,
            genes=("TCF23",),
            antigen_class=AntigenClass.MISSENSE_SNV,
            pipelines=("Topiary",),
            canonical_protein_ids=("S1_TSA_0001",),
            annotation=PeptideAnnotation(seq, f"1-{len(seq)}", len(seq), f"1-{len(seq)}", "not_aligned", seq),
            mutation_summary="p.S2*",
            genomic_variant="chr2:27149138:C>G",
            protein_change="p.S2*",
            raw_pipeline_events="",
        )

    fake_nm = _FakeMHCToolsPredictor([
        _FakePeptideResult(
            "AALAEAATL",
            [_FakePred("pMHC_presentation", "HLA-C*03:04", value=None, score=0.75, percentile_rank=0.085)],
        )
    ])
    scorer = MHCToolsScorer(fake_nm, name="netmhcpan", min_length=8, max_length=15)

    # 1. Mixed valid 9-mer + too-short 1-mer & 5-mer
    kept, excl, _ = score_and_filter_peptides(
        [_mk_pep("M"), _mk_pep("MKLPQ"), _mk_pep("AALAEAATL")],
        alleles=["HLA-C*03:04"],
        scorers=[scorer],
    )
    assert fake_nm.last_peptides == ["AALAEAATL"]
    assert [p.peptide for p in kept] == ["AALAEAATL"]
    assert [p.peptide for p in excl] == ["M", "MKLPQ"]
    assert all(p.scores["pass_selection"] is False for p in excl)
    assert all("too_short_for_prediction" in p.flags for p in excl)

    # 2. ONLY too-short peptides -> predictor must not even be called, and none may pass
    fake_nm.last_peptides = []
    kept2, excl2, rows2 = score_and_filter_peptides(
        [_mk_pep("M"), _mk_pep("MKLPQ")],
        alleles=["HLA-C*03:04"],
        scorers=[scorer],
    )
    assert fake_nm.last_peptides == []
    assert kept2 == []
    assert [p.peptide for p in excl2] == ["M", "MKLPQ"]
    assert rows2 == []


def test_netmhcpan_ba_rank_third_or_criterion_and_allele_consistency() -> None:
    """NetMHCpan BA %Rank <= 2.0% rescues peptides failing EL and MHCflurry in union mode
    while preserving separate best EL and best BA alleles without cross-reporting."""
    from tsamerge.models import PeptideAnnotation, PeptideRecord

    def _mk_pep(seq: str) -> PeptideRecord:
        return PeptideRecord(
            peptide=seq,
            genes=("BRAF",),
            antigen_class=AntigenClass.MISSENSE_SNV,
            pipelines=("Isovar",),
            canonical_protein_ids=("S1_TSA_0001",),
            annotation=PeptideAnnotation(seq, "1-9", 9, "1-9", "not_aligned", seq),
            mutation_summary="p.V600E",
            genomic_variant="chr7:140753336:A>T",
            protein_change="p.V600E",
            raw_pipeline_events="",
        )

    nm_scores = [
        # Rescued ONLY by BA <= 2.0% (and on a different allele than best EL!)
        AlleleScore("BAONLYPEP", "HLA-A*01:01", "netmhcpan", rank_el_pct=3.5, rank_ba_pct=4.8, affinity_nm=450.0),
        AlleleScore("BAONLYPEP", "HLA-B*08:01", "netmhcpan", rank_el_pct=4.1, rank_ba_pct=1.2, affinity_nm=85.0),
        # Fails all three
        AlleleScore("FAILALLPP", "HLA-A*01:01", "netmhcpan", rank_el_pct=5.0, rank_ba_pct=6.0, affinity_nm=1200.0),
        AlleleScore("FAILALLPP", "HLA-B*08:01", "netmhcpan", rank_el_pct=8.0, rank_ba_pct=7.0, affinity_nm=2400.0),
    ]
    mf_scores = [
        AlleleScore("BAONLYPEP", "HLA-A*01:01", "mhcflurry", presentation_pct=5.2, presentation_score=0.1, affinity_nm=500.0),
        AlleleScore("BAONLYPEP", "HLA-B*08:01", "mhcflurry", presentation_pct=3.8, presentation_score=0.2, affinity_nm=220.0),
        AlleleScore("FAILALLPP", "HLA-A*01:01", "mhcflurry", presentation_pct=12.0, presentation_score=0.05, affinity_nm=3000.0),
        AlleleScore("FAILALLPP", "HLA-B*08:01", "mhcflurry", presentation_pct=15.0, presentation_score=0.02, affinity_nm=4000.0),
    ]
    peps = [_mk_pep("BAONLYPEP"), _mk_pep("FAILALLPP")]
    scorers = [PrecomputedScorer(nm_scores, predictor="netmhcpan"), PrecomputedScorer(mf_scores, predictor="mhcflurry")]

    # Without BA cutoff: neither passes
    kept_no_ba, excl_no_ba, _ = score_and_filter_peptides(
        peps,
        alleles=["HLA-A*01:01", "HLA-B*08:01"],
        scorers=scorers,
        criteria=SelectionCriteria(mode="union", max_netmhcpan_rank_el_pct=2.0, max_mhcflurry_presentation_pct=2.0),
    )
    assert kept_no_ba == []
    assert len(excl_no_ba) == 2

    # With BA <= 2.0% OR criterion: BAONLYPEP passes via HLA-B*08:01 while EL allele stays HLA-A*01:01
    kept_ba, excl_ba, _ = score_and_filter_peptides(
        [_mk_pep("BAONLYPEP"), _mk_pep("FAILALLPP")],
        alleles=["HLA-A*01:01", "HLA-B*08:01"],
        scorers=scorers,
        criteria=SelectionCriteria(
            mode="union",
            max_netmhcpan_rank_el_pct=2.0,
            max_netmhcpan_rank_ba_pct=2.0,
            max_mhcflurry_presentation_pct=2.0,
        ),
        netmhcpan_prefix="netmhcpan42",
        mhcflurry_prefix="mhcflurry25",
    )
    assert [p.peptide for p in kept_ba] == ["BAONLYPEP"]
    assert [p.peptide for p in excl_ba] == ["FAILALLPP"]
    sc = kept_ba[0].scores
    assert sc["netmhcpan42_best_allele"] == "HLA-A*01:01"
    assert sc["netmhcpan42_el_pr"] == 3.5
    assert sc["pass_netmhcpan42"] is False
    assert sc["netmhcpan42_best_ba_allele"] == "HLA-B*08:01"
    assert sc["netmhcpan42_ba_pr"] == 1.2
    assert sc["netmhcpan42_ba"] == 85.0
    assert sc["pass_netmhcpan42_ba"] is True
    assert sc["pass_mhcflurry25"] is False
    assert sc["pass_selection"] is True


def test_full_mhctools_fields_and_per_allele_scores_tsv_export(tmp_path: Path) -> None:
    """Export emits canonical netmhcpan_*/mhcflurry_* fields on clean_peptides.tsv AND
    writes {sample}_clean_peptides_per_allele_scores.tsv with every passing peptide x allele."""
    from tsamerge.export import export_bundle

    wt = "MMMMMMMMMM" + "AALAEAATPY" + "VVVVVVVVVV"
    mut = "MMMMMMMMMM" + "AALAEAATLY" + "VVVVVVVVVV"
    proteome = ReferenceProteome.from_dict(wt_by_gene={"SF3B1": [("ENSP_SF3B1", wt)]})
    res = merge_sources(
        [
            SourceRecord(
                pipeline="Isovar",
                source_id="iso1",
                sequence=mut,
                gene="SF3B1",
                antigen_class=AntigenClass.MISSENSE_SNV,
                genomic_variant="chr2:197402110:C>T",
                protein_change="p.P19L",
            )
        ],
        sample_id="S1",
    )
    for prot in res.proteins:
        prot.alignment = align_protein_to_wt(prot, proteome)
    peps = extract_target_peptides(res.proteins, proteome=proteome, min_length=9, max_length=9)
    target = next(p.peptide for p in peps if p.peptide == "AALAEAATL")

    nm_scores = [
        AlleleScore(target, "HLA-A*01:01", "netmhcpan", rank_el_pct=0.25, score_el=0.812, rank_ba_pct=1.80, affinity_nm=120.0),
        AlleleScore(target, "HLA-B*08:01", "netmhcpan", rank_el_pct=4.50, score_el=0.050, rank_ba_pct=0.60, affinity_nm=42.5),
    ]
    mf_scores = [
        AlleleScore(target, "HLA-A*01:01", "mhcflurry", affinity_nm=110.0, presentation_pct=0.40, presentation_score=0.85, processing_score=0.62, affinity_pct=0.33),
        AlleleScore(target, "HLA-B*08:01", "mhcflurry", affinity_nm=55.0, presentation_pct=1.90, presentation_score=0.45, processing_score=0.62, affinity_pct=0.21),
    ]
    kept, excl, all_allele_scores = score_and_filter_peptides(
        [p for p in peps if p.peptide == target],
        alleles=["HLA-A*01:01", "HLA-B*08:01"],
        scorers=[
            PrecomputedScorer(nm_scores, predictor="netmhcpan"),
            PrecomputedScorer(mf_scores, predictor="mhcflurry"),
        ],
        criteria=SelectionCriteria(
            mode="union",
            max_netmhcpan_rank_el_pct=2.0,
            max_netmhcpan_rank_ba_pct=2.0,
            max_mhcflurry_presentation_pct=2.0,
        ),
        netmhcpan_prefix="netmhcpan42",
        mhcflurry_prefix="mhcflurry25",
    )
    res.peptides = kept
    res.excluded_peptides = excl
    res.allele_scores = all_allele_scores
    export_bundle(res, tmp_path / "out", create_zip=False)

    # 1. Verify canonical scalar mhctools fields on main clean_peptides.tsv
    main_rows = list(csv.DictReader((tmp_path / "out" / "S1_clean_peptides.tsv").open(), delimiter="\t"))
    assert len(main_rows) == 1
    r0 = main_rows[0]
    assert float(r0["netmhcpan42_el"]) == 0.812
    assert float(r0["netmhcpan42_el_pr"]) == 0.25
    assert float(r0["netmhcpan42_ba"]) == 42.5
    assert float(r0["netmhcpan42_ba_pr"]) == 0.60
    assert r0["netmhcpan42_best_ba_allele"] == "HLA-B*08:01"
    assert float(r0["mhcflurry25_pres"]) == 0.85
    assert float(r0["mhcflurry25_pres_pr"]) == 0.40
    assert float(r0["mhcflurry25_proc"]) == 0.62
    assert float(r0["mhcflurry25_ba"]) == 110.0
    assert float(r0["mhcflurry25_ba_pr"]) == 0.33

    # 2. Verify full per-(peptide, allele) scores TSV
    pa_path = tmp_path / "out" / "S1_clean_peptides_per_allele_scores.tsv"
    assert pa_path.is_file()
    pa_rows = list(csv.DictReader(pa_path.open(), delimiter="\t"))
    assert len(pa_rows) == 2
    assert [r["allele"] for r in pa_rows] == ["HLA-A*01:01", "HLA-B*08:01"]
    assert float(pa_rows[0]["netmhcpan_el_pr"]) == 0.25
    assert float(pa_rows[0]["netmhcpan_el"]) == 0.812
    assert float(pa_rows[1]["netmhcpan_ba_pr"]) == 0.60
    assert float(pa_rows[1]["netmhcpan_ba"]) == 42.5
    assert float(pa_rows[0]["mhcflurry_proc"]) == 0.62
    assert float(pa_rows[1]["mhcflurry_pres_pr"]) == 1.90
    assert float(pa_rows[1]["mhcflurry_pres"]) == 0.45
    assert float(pa_rows[1]["mhcflurry_ba"]) == 55.0
    assert float(pa_rows[1]["mhcflurry_ba_pr"]) == 0.21
    assert "S1_clean_peptides_per_allele_scores.tsv" in (tmp_path / "out" / "SHA256SUMS.txt").read_text()


def test_sqlite_score_cache_chunked_resume_and_tsv_import(tmp_path: Path):
    """Chunked SQLite caching commits each chunk immediately so interrupted runs resume cleanly."""
    from tsamerge import SQLiteScoreCache, save_scores_tsv

    recs = [
        SourceRecord(
            pipeline="Isovar",
            source_id=f"iso{i}",
            gene=f"G{i}",
            antigen_class=AntigenClass.MISSENSE_SNV,
            sequence=f"MAAA{chr(65 + i)}DEFGHK",
        )
        for i in range(4)
    ]
    res = merge_sources(recs, sample_id="S1", collapse_substrings=False)
    for p in res.proteins:
        p.alignment = align_protein_to_wt(p, None)
    peps = extract_target_peptides(res.proteins, min_length=9, max_length=9)
    assert len(peps) >= 4

    calls: list[list[str]] = []

    class FlakyChunkScorer:
        name = "netmhcpan"

        def __init__(self, fail_on_call: int | None = None) -> None:
            self.fail_on_call = fail_on_call

        def score(self, peptides, alleles, *, flanks=None):
            calls.append(list(peptides))
            if self.fail_on_call is not None and len(calls) == self.fail_on_call:
                raise RuntimeError("simulated mid-run crash")
            return [
                AlleleScore(peptide=p, allele=a, predictor=self.name, rank_el_pct=0.5, rank_ba_pct=0.8)
                for p in peptides
                for a in alleles
            ]

    db_path = tmp_path / "scores.sqlite"
    alleles = ["HLA-A*01:01", "HLA-B*08:01"]

    # First run crashes on chunk 2, after chunk 1 (2 peptides x 2 alleles = 4 rows) is already committed
    try:
        score_and_filter_peptides(
            peps,
            alleles=alleles,
            scorers=[FlakyChunkScorer(fail_on_call=2)],
            score_cache=db_path,
            chunk_size=2,
        )
        assert False, "expected simulated crash"
    except RuntimeError as exc:
        assert "simulated mid-run crash" in str(exc)

    cache = SQLiteScoreCache(db_path)
    assert cache.count() == 4
    first_chunk_peps = set(calls[0])

    # Second run resumes cleanly and NEVER re-scores peptides from chunk 1
    calls.clear()
    kept, excl, all_scores = score_and_filter_peptides(
        peps,
        alleles=alleles,
        scorers=[FlakyChunkScorer(fail_on_call=None)],
        score_cache=db_path,
        chunk_size=2,
    )
    rescored_peps = {p for batch in calls for p in batch}
    assert first_chunk_peps.isdisjoint(rescored_peps)
    assert len(kept) == len(peps)
    assert len(excl) == 0
    assert len(all_scores) == len(peps) * len(alleles)
    assert cache.count() == len(peps) * len(alleles)

    # Third run is 100% cache hit (zero scorer invocations)
    calls.clear()
    score_and_filter_peptides(peps, alleles=alleles, scorers=[FlakyChunkScorer()], score_cache=db_path)
    assert calls == []

    # Verify import_tsv into fresh SQLite cache
    tsv_path = tmp_path / "legacy.tsv"
    save_scores_tsv(tsv_path, all_scores)
    db2 = SQLiteScoreCache(tmp_path / "imported.db")
    assert db2.import_tsv(tsv_path) == len(all_scores)
    assert db2.count() == len(all_scores)


def test_concurrent_scorers_overlap_and_share_sqlite_cache(tmp_path: Path):
    """concurrent_scorers=True runs independent scorers in parallel and safely commits to SQLite."""
    import threading

    recs = [
        SourceRecord(
            pipeline="Isovar",
            source_id="iso1",
            gene="BRAF",
            antigen_class=AntigenClass.MISSENSE_SNV,
            sequence="MGLATEKSRWSG",
        )
    ]
    res = merge_sources(recs, sample_id="S1", collapse_substrings=False)
    res.proteins[0].alignment = align_protein_to_wt(res.proteins[0], None)
    peps = extract_target_peptides(res.proteins, min_length=9, max_length=9)

    barrier = threading.Barrier(2, timeout=5.0)

    class BarrierScorer:
        def __init__(self, name: str, is_mf: bool) -> None:
            self.name = name
            self.is_mf = is_mf

        def score(self, peptides, alleles, *, flanks=None):
            # Will raise BrokenBarrierError unless both scorers execute concurrently
            barrier.wait()
            if self.is_mf:
                return [
                    AlleleScore(peptide=p, allele=a, predictor=self.name, presentation_pct=0.7, presentation_score=0.9)
                    for p in peptides
                    for a in alleles
                ]
            return [
                AlleleScore(peptide=p, allele=a, predictor=self.name, rank_el_pct=0.4, rank_ba_pct=0.9)
                for p in peptides
                for a in alleles
            ]

    db_path = tmp_path / "concurrent.sqlite"
    kept, excl, all_scores = score_and_filter_peptides(
        peps,
        alleles=["HLA-A*01:01", "HLA-B*08:01"],
        scorers=[BarrierScorer("netmhcpan", False), BarrierScorer("mhcflurry", True)],
        score_cache=db_path,
        chunk_size=2,
        concurrent_scorers=True,
    )
    assert len(kept) == len(peps)
    assert len(excl) == 0
    assert len(all_scores) == len(peps) * 2 * 2
    assert all(p.scores["pass_netmhcpan"] and p.scores["pass_mhcflurry"] for p in kept)


def test_mhcflurry_scorer_pytorch_backend_hook(monkeypatch):
    """MHCflurryScorer(pytorch_backend=...) invokes mhcflurry's configure_pytorch hook."""
    import types

    import tsamerge.scoring as scoring_mod

    configured: list[str] = []

    class FakeNN:
        @staticmethod
        def configure_pytorch(backend=None):
            configured.append(str(backend))

    orig_import = scoring_mod.importlib.import_module

    def fake_import(name: str, *args, **kwargs):
        if name == "mhcflurry.class1_neural_network":
            return FakeNN
        return orig_import(name, *args, **kwargs)

    monkeypatch.setattr(scoring_mod.importlib, "import_module", fake_import)

    class DummyPred:
        def predict(self, peptides, **kwargs):
            return [types.SimpleNamespace(peptide=p, preds=[]) for p in peptides]

    sc = MHCflurryScorer(predictor=DummyPred(), pytorch_backend="mps")
    assert sc.use_flanks is True
    assert sc.name == "mhcflurry"
    sc.score(["LATEKSRWS"], ["HLA-A*01:01"])
    assert configured == ["mps"]


def test_mhcflurry_flanks_default_and_no_flank_suffix_coexistence(tmp_path: Path) -> None:
    """MHCflurry uses flanks by default; use_flanks=False uses *_no_flank suffix and separate cache key."""
    from tsamerge import SQLiteScoreCache, format_predictor_column

    assert format_predictor_column("mhcflurry", "pres") == "mhcflurry_pres"
    assert format_predictor_column("mhcflurry_no_flank", "pres") == "mhcflurry_pres_no_flank"
    assert format_predictor_column("mhcflurry_no_flank", "pres_pr") == "mhcflurry_pres_pr_no_flank"
    assert format_predictor_column("netmhcpan", "el_pr") == "netmhcpan_el_pr"

    fake_flk = _FakeMHCToolsPredictor([
        _FakePeptideResult(
            "AALAEAATL",
            [
                _FakePred("pMHC_affinity", "HLA-C*03:04", value=19.4, percentile_rank=0.03),
                _FakePred("pMHC_presentation", "HLA-C*03:04", score=0.95, percentile_rank=0.05),
                _FakePred("antigen_processing", "", score=0.72),
            ],
        )
    ])
    fake_nf = _FakeMHCToolsPredictor([
        _FakePeptideResult(
            "AALAEAATL",
            [
                _FakePred("pMHC_affinity", "HLA-C*03:04", value=19.4, percentile_rank=0.03),
                _FakePred("pMHC_presentation", "HLA-C*03:04", score=0.80, percentile_rank=0.25),
                _FakePred("antigen_processing", "", score=0.40),
            ],
        )
    ])

    sc_default = MHCflurryScorer(predictor=fake_flk)
    sc_no_flank = MHCflurryScorer(use_flanks=False, predictor=fake_nf)
    assert sc_default.use_flanks is True and sc_default.name == "mhcflurry"
    assert sc_no_flank.use_flanks is False and sc_no_flank.name == "mhcflurry_no_flank"

    res = merge_sources(
        [SourceRecord("Isovar", "i1", "ACDEFGHIKLMNPQRAALAEAATLSTVWYACDEFGHIKL", "SF3B1", AntigenClass.MISSENSE_SNV)],
        sample_id="S1",
    )
    res.proteins[0].alignment = align_protein_to_wt(res.proteins[0], None)
    peps = [p for p in extract_target_peptides(res.proteins, min_length=9, max_length=9) if p.peptide == "AALAEAATL"]
    assert peps[0].n_flank == "ACDEFGHIKLMNPQR"
    assert peps[0].c_flank == "STVWYACDEFGHIKL"

    db_path = tmp_path / "both_mf.sqlite"
    kept, excl, _ = score_and_filter_peptides(
        peps,
        alleles=["HLA-C*03:04"],
        scorers=[sc_default, sc_no_flank],
        score_cache=db_path,
    )
    assert len(kept) == 1 and not excl
    assert fake_flk.last_n_flanks == ["ACDEFGHIKLMNPQR"]
    assert fake_flk.last_c_flanks == ["STVWYACDEFGHIKL"]
    assert fake_nf.last_n_flanks is None
    assert fake_nf.last_c_flanks is None
    assert SQLiteScoreCache(db_path).count() == 2

    s = kept[0].scores
    assert s["mhcflurry_pres"] == 0.95
    assert s["mhcflurry_pres_pr"] == 0.05
    assert s["mhcflurry_proc"] == 0.72
    assert s["mhcflurry_ba"] == 19.4
    assert s["mhcflurry_ba_pr"] == 0.03
    assert s["mhcflurry_pres_no_flank"] == 0.80
    assert s["mhcflurry_pres_pr_no_flank"] == 0.25
    assert s["mhcflurry_proc_no_flank"] == 0.40
    assert s["mhcflurry_ba_no_flank"] == 19.4
    assert s["mhcflurry_ba_pr_no_flank"] == 0.03


def test_score_cache_flank_isolation_empty_flanks_multi_netmhcpan_and_max_affinity(tmp_path: Path):
    """Regressions (#44): flank-aware SQLite/TSV caching + legacy migration, empty flanks omitted, multi-NetMHCpan CLI, generic max_affinity_nm."""
    import argparse
    import sqlite3

    from tsamerge import SQLiteScoreCache, save_scores_tsv
    from tsamerge.cli import _build_scorers

    # 1. Empty flanks dict does NOT pass n_flanks=['']*N to MHCflurry
    fake_pred = _FakeMHCToolsPredictor([
        _FakePeptideResult(
            "AALAEAATL",
            [_FakePred("pMHC_presentation", "HLA-C*03:04", score=0.90, percentile_rank=0.10)],
        )
    ])
    sc_mf = MHCflurryScorer(predictor=fake_pred)
    sc_mf.score(["AALAEAATL"], ["HLA-C*03:04"], flanks={})
    assert fake_pred.last_n_flanks is None
    assert fake_pred.last_c_flanks is None

    # 2. Legacy 11-column SQLite cache auto-migrates and isolates flanked vs unflanked cache entries
    legacy_db = tmp_path / "legacy.sqlite"
    with sqlite3.connect(str(legacy_db)) as conn:
        conn.execute(
            """
            CREATE TABLE allele_scores (
                predictor TEXT NOT NULL, peptide TEXT NOT NULL, allele TEXT NOT NULL,
                rank_el_pct REAL, score_el REAL, rank_ba_pct REAL, affinity_nm REAL,
                presentation_pct REAL, presentation_score REAL, processing_score REAL, affinity_pct REAL,
                PRIMARY KEY (predictor, peptide, allele)
            )
            """
        )
        conn.execute(
            "INSERT INTO allele_scores VALUES ('mhcflurry','AALAEAATL','HLA-C*03:04',NULL,NULL,NULL,500.0,5.0,0.1,0.1,5.0)"
        )
    migrated = SQLiteScoreCache(legacy_db)
    assert migrated.count() == 1
    assert ("AALAEAATL", "HLA-C*03:04") in migrated.fetch("mhcflurry", ["AALAEAATL"], ["HLA-C*03:04"])
    # Same peptide with non-empty flanks must NOT hit the stale unflanked row!
    assert migrated.fetch(
        "mhcflurry",
        ["AALAEAATL"],
        ["HLA-C*03:04"],
        flanks={"AALAEAATL": ("ACDEFGHIKLMNPQR", "STVWYACDEFGHIKL")},
    ) == {}

    # Full score_and_filter_peptides check with TSV cache too: unflanked (5.0%) vs flanked (0.1%) never collide
    tsv_cache = tmp_path / "flank_cache.tsv"
    save_scores_tsv(
        tsv_cache,
        [AlleleScore("AALAEAATL", "HLA-C*03:04", "mhcflurry", presentation_pct=5.0, presentation_score=0.1)],
    )
    res_flk = merge_sources(
        [SourceRecord("Isovar", "i1", "ACDEFGHIKLMNPQRAALAEAATLSTVWYACDEFGHIKL", "SF3B1", AntigenClass.MISSENSE_SNV)],
        sample_id="S1",
    )
    res_flk.proteins[0].alignment = align_protein_to_wt(res_flk.proteins[0], None)
    peps_flk = [p for p in extract_target_peptides(res_flk.proteins, min_length=9, max_length=9) if p.peptide == "AALAEAATL"]
    kept_flk, _, _ = score_and_filter_peptides(
        peps_flk,
        alleles=["HLA-C*03:04"],
        scorers=[sc_mf],
        score_cache=tsv_cache,
    )
    assert len(kept_flk) == 1
    assert kept_flk[0].scores["mhcflurry_pres_pr"] == 0.10

    # 3. CLI --predictor NetMHCpan41 NetMHCpan42 keeps both predictors with distinct names and binaries
    args = argparse.Namespace(
        predictor=["NetMHCpan41", "NetMHCpan42"],
        netmhcpan_bin=None,
        mhcflurry_models_path=None,
        mhcflurry_no_flanks=False,
        mhcflurry_backend=None,
        score_netmhcpan=False,
        score_mhcflurry=False,
        scores_tsv=[],
        min_peptide_length=8,
        max_peptide_length=15,
    )
    built = _build_scorers(args)
    assert [s.name for s in built] == ["netmhcpan41", "netmhcpan42"]
    assert "4.1" in str(built[0]._predictor_kwargs.get("program_name", ""))
    assert "4.2" in str(built[1]._predictor_kwargs.get("program_name", ""))

    # 4. SelectionCriteria.max_affinity_nm honors generic predictors (e.g. NetMHC4) and nm_ba_best
    fake_nm4 = _FakeMHCToolsPredictor([
        _FakePeptideResult("AALAEAATL", [_FakePred("pMHC_affinity", "HLA-C*03:04", value=15.0, percentile_rank=0.2)])
    ])
    kept_g, excl_g, _ = score_and_filter_peptides(
        peps_flk,
        alleles=["HLA-C*03:04"],
        scorers=[MHCToolsScorer(fake_nm4, name="netmhc4")],
        criteria=SelectionCriteria(mode="union", max_affinity_nm=500.0),
    )
    assert len(kept_g) == 1 and not excl_g



