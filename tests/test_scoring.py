"""Tests for MHC Class I rescoring hooks (NetMHCpan, MHCflurry, precomputed/cache) and Biognosys workflow."""

from __future__ import annotations

import csv
from pathlib import Path
from unittest.mock import patch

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
    NetMHCpanScorer,
    PrecomputedScorer,
    SelectionCriteria,
    load_scores_tsv,
    normalize_hla_allele,
    parse_netmhcpan_stdout,
    save_scores_tsv,
    score_and_filter_peptides,
    summarize_proteins_from_peptides,
    to_netmhcpan_allele,
)
from tsamerge.taxonomy import AntigenClass

SAMPLE_NETMHCPAN_STDOUT = """\
# NetMHCpan version 4.2
---------------------------------------------------------------------------------------------------------------------------
 Pos         MHC        Peptide      Core Of Gp Gl Ip Il        Icore        Identity  Score_EL %Rank_EL Score_BA %Rank_BA  Aff(nM) BindLevel
---------------------------------------------------------------------------------------------------------------------------
   1 HLA-C03:04      AALAEAATL AALAEAATL  0  0  0  0  0    AALAEAATL         PEPLIST 0.892100    0.085 0.781200    0.120    18.47 <= SB
   1 HLA-A01:01      AALAEAATL AALAEAATL  0  0  0  0  0    AALAEAATL         PEPLIST 0.001200   12.400 0.050000   15.000 18500.00
   1 HLA-C03:04      AALAEAATLY AALAEAATY 0  0  0  0  0   AALAEAATLY         PEPLIST 0.002100    9.500 0.100000   10.200  9500.00
   1 HLA-A01:01      AALAEAATLY AALAEAATY 0  0  0  0  0   AALAEAATLY         PEPLIST 0.451200    0.469 0.250000    2.100  3398.42 <= SB
"""


class _FakeMHCflurryPredictor:
    def __init__(self, rows: list[dict]) -> None:
        self._rows = rows
        self.last_kwargs: dict = {}

    def predict(self, **kwargs):
        self.last_kwargs = kwargs
        return self._rows


def test_allele_normalization() -> None:
    assert normalize_hla_allele("HLA-A01:01") == "HLA-A*01:01"
    assert normalize_hla_allele("c*03:04") == "HLA-C*03:04"
    assert normalize_hla_allele("B08:01") == "HLA-B*08:01"
    assert normalize_hla_allele("H-2-Kb") == "H-2-Kb"
    assert to_netmhcpan_allele("HLA-A*01:01") == "HLA-A01:01"


def test_parse_netmhcpan_stdout_and_scorer_mock() -> None:
    rows = parse_netmhcpan_stdout(SAMPLE_NETMHCPAN_STDOUT)
    assert len(rows) == 4
    first = rows[0]
    assert first.peptide == "AALAEAATL"
    assert first.allele == "HLA-C*03:04"
    assert first.rank_el_pct == 0.085
    assert first.affinity_nm == 18.47

    scorer = NetMHCpanScorer(binary="/fake/netMHCpan-4.2")
    with (
        patch.object(scorer, "resolve_binary", return_value="/fake/netMHCpan-4.2"),
        patch("tsamerge.scoring.subprocess.run") as mock_run,
    ):
        def _fake_run(cmd, **_kwargs):
            peps_in = set(Path(cmd[cmd.index("-p") + 1]).read_text().splitlines())
            filtered_lines = [
                ln for ln in SAMPLE_NETMHCPAN_STDOUT.splitlines()
                if not ln.strip() or not ln.strip()[0].isdigit() or ln.split()[2] in peps_in
            ]
            class _Res:
                stdout = "\n".join(filtered_lines)
            return _Res()

        mock_run.side_effect = _fake_run
        scored = scorer.score(["AALAEAATL", "AALAEAATLY"], ["HLA-A*01:01", "HLA-C*03:04"])
    assert mock_run.call_count == 2  # batched cleanly by peptide length (9-mers, 10-mers)
    assert len(scored) == 4
    assert scorer.version == "4.2"


def test_mhcflurry_scorer_in_process_and_flanks() -> None:
    fake = _FakeMHCflurryPredictor([
        {
            "peptide": "AALAEAATL",
            "best_allele": "HLA-C*03:04",
            "affinity": 19.40,
            "presentation_score": 0.933372,
            "presentation_percentile": 0.074718,
            "processing_score": 0.72,
        },
        {
            "peptide": "AALAEAATL",
            "best_allele": "HLA-A*01:01",
            "affinity": 15000.0,
            "presentation_score": 0.005,
            "presentation_percentile": 45.0,
            "processing_score": 0.72,
        },
    ])
    scorer = MHCflurryScorer(use_flanks=True, predictor=fake)
    rows = scorer.score(
        ["AALAEAATL"],
        ["HLA-A*01:01", "HLA-C*03:04"],
        flanks={"AALAEAATL": ("GGGGG", "YYYYY")},
    )
    assert len(rows) == 2
    assert fake.last_kwargs["n_flanks"] == ["GGGGG"]
    assert fake.last_kwargs["c_flanks"] == ["YYYYY"]
    assert fake.last_kwargs["alleles"] == {"HLA-A*01:01": ["HLA-A*01:01"], "HLA-C*03:04": ["HLA-C*03:04"]}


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
    # Keep 2 test peptides: AALAEAATL (passes both) and AALAEAATLY (passes NetMHCpan only)
    target_peps = [p for p in peps if p.peptide in ("AALAEAATL", "AALAEAATLY")]
    assert len(target_peps) == 2

    nm_scores = PrecomputedScorer(parse_netmhcpan_stdout(SAMPLE_NETMHCPAN_STDOUT), predictor="netmhcpan")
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
    # At NetMHCpan's best allele (HLA-A*01:01), MHCflurry pct is 5.5 (NOT 3.9 from C*03:04!)
    assert ly.scores["mhcflurry_presentation_pct_at_netmhcpan_allele"] == 5.5
    assert ly.scores["pass_netmhcpan"] is True
    assert ly.scores["pass_mhcflurry"] is False
    assert ly.scores["pass_selection"] is True

    # Intersection drops AALAEAATLY (only NetMHCpan <= 2.0) and keeps AALAEAATL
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
    assert kept_prots[0].peptide_summary["netmhcpan_best_rank_el_pct"] == 0.085
    assert kept_prots[0].peptide_summary["mhcflurry_best_presentation_pct"] == 0.0747


def test_il_indistinguishable_wt_subtraction() -> None:
    # WT has 'L' at pos 15; mutant substitutes 'I' -> identical under isobaric MS (I==L)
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
    # Anchor protein from Isovar + 2 redundant pVACseq alt isoforms carrying the exact same mutant 9-mers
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
        ],
        sample_id="S1",
    )
    for p in res.proteins:
        p.alignment = align_protein_to_wt(p, proteome)
    # Use the shared 9-mer AALAEAATL present in all 3 isoforms
    peps = [
        p
        for p in extract_target_peptides(res.proteins, proteome=proteome, min_length=9, max_length=9)
        if p.peptide == "AALAEAATL"
    ]
    assert len(res.proteins) == 3
    collapse_alt_isoforms(res, peps)
    assert len(res.proteins) == 1
    assert res.proteins[0].pipelines == ("Isovar", "pVACseq")
    assert len(res.proteins[0].collapsed_alt_isoforms) == 2
    assert any(e.resolution == "alt_isoform_same_peptides" for e in res.provenance)
    assert peps[0].canonical_protein_ids == (res.proteins[0].seq_id,)


def test_new_adapters_exacto_tsv_isovar_tsv_pvacfuse(tmp_path: Path) -> None:
    ex_tsv = tmp_path / "COLO829_antigen_prediction_proteoform_list.tsv"
    ex_tsv.write_text(
        "proteoform_id\tgene_name\tamino_acid_changes\tamino_acid_sequence\n"
        "1137\tFZD7\t284:284:ENSP00000286201.4:p.Pro285Ser:36922\tMRDPGAAAPL*\n"
    )
    ex_recs = load_exacto_proteoform_tsv(ex_tsv, sample_id="COLO829")
    assert len(ex_recs) == 1
    assert ex_recs[0].sequence == "MRDPGAAAPL"
    assert ex_recs[0].protein_change == "p.P285S"
    assert ex_recs[0].antigen_class == AntigenClass.MISSENSE_SNV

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

    pf_fa = tmp_path / "HCC1395_pvacfuse.fasta"
    pf_fa.write_text(">0.EIF3K_CYP39A1.ENST000001.frameshift.123\nMMMRRRDFSVEENFF\n")
    pf_recs = load_pvacseq_fasta(pf_fa, sample_id="HCC1395")
    assert len(pf_recs) == 1
    assert pf_recs[0].gene == "EIF3K--CYP39A1"
    assert pf_recs[0].antigen_class == AntigenClass.GENE_FUSION


def test_cli_merge_with_precomputed_scores_and_standalone_score(tmp_path: Path) -> None:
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
        "--alleles", "HLA-C*03:04",
        "--scores-tsv", str(scores_tsv),
        "--filter-proteins-with-peptides",
        "--output-dir", str(out_dir),
        "--no-zip",
    ])
    assert rc == 0

    pep_fa_text = (out_dir / "COLO829_clean_peptides.fasta").read_text()
    assert "netmhcpan_allele=HLA-C*03:04" in pep_fa_text
    assert "netmhcpan_rank_el_pct=0.085" in pep_fa_text
    assert "mhcflurry_allele=HLA-C*03:04" in pep_fa_text
    assert "mhcflurry_pres_pct=0.0747" in pep_fa_text
    assert "ALAEAATLY" not in pep_fa_text  # filtered out (> 2%)

    prot_fa_text = (out_dir / "COLO829_clean_nonredundant_proteins.fasta").read_text()
    assert "peps=1" in prot_fa_text
    assert "netmhcpan_rank_el_pct=0.085" in prot_fa_text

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
