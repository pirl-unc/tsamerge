"""End-to-end CLI tests covering mutant-only vs all-TSA filtering and bundle export."""

import csv
import zipfile

from tsamerge import MSDetectionRow, load_submitted_candidates, verify_ms_detections
from tsamerge.cli import main


def test_cli_classes_and_merge_mutant_only_vs_all_tsa(tmp_path, capsys):
    assert main(["classes"]) == 0
    out_txt = capsys.readouterr().out
    assert "mutant-only" in out_txt and "cta" in out_txt and "viral" in out_txt

    iso_fa = tmp_path / "isovar.fa"
    iso_fa.write_text(
        ">iso_snv gene=FZD7 variant=chr2:202035500:C>T mutation=p.P285S\n"
        "MRDPGAAAPLSSLGLCALVLVDMRRFSYSERPIIFLSGCYFM\n"
        ">isovar_viral_1 viral_contigs=HPV16\n"
        "MHQKRTAMFQDPQERPRKLPQLCTELQTTI\n"
        ">isovar_isoform_1 gene=MAGEA3 cta=true\n"
        "MPLEQRSQHCKPEEGLEARGEALGLVGAQA\n"
    )
    ex_fa = tmp_path / "exacto.fa"
    ex_fa.write_text(
        ">exacto|1137 FZD7 284:284:ENSP00000286201.1:p.Pro285Ser:36922\n"
        "MRDPGAAAPLSSLGLCALVLVDMRRFSYSERPIIFLSGCYFM*\n"
        ">exacto|999 HLA-DRB1 10:10:ENSP00000353099.5:p.Lys11Arg:1\n"
        "MVCLKLPGGSCMTALTVTLMVLSSPLALS\n"
    )

    # 1. Mutant-only bundle excludes viral & CTA, flags HLA-DRB1 into audit/
    mut_dir = tmp_path / "out_mutant_only"
    assert main([
        "merge",
        "--sample-id", "COLO829",
        "--isovar", str(iso_fa),
        "--exacto", str(ex_fa),
        "--preset", "mutant-only",
        "--extract-peptides",
        "--min-peptide-length", "9",
        "--max-peptide-length", "12",
        "--output-dir", str(mut_dir),
    ]) == 0

    with (mut_dir / "COLO829_clean_proteins.tsv").open() as f:
        prots = list(csv.DictReader(f, delimiter="\t"))
    assert len(prots) == 1
    assert prots[0]["genes"] == "FZD7"
    assert prots[0]["pipelines"] == "Exacto,Isovar"

    with (mut_dir / "audit/COLO829_excluded_artifacts.tsv").open() as f:
        excl = list(csv.DictReader(f, delimiter="\t"))
    assert len(excl) == 1 and excl[0]["genes"] == "HLA-DRB1"

    pep_fasta = (mut_dir / "COLO829_clean_peptides.fasta").read_text()
    assert ">sp|COLO829_FZD7_0001|FZD7_pP285S " in pep_fasta
    assert "wt_lower_mut_UPPER:" in pep_fasta
    assert "OS=Custom GN=FZD7 PE=1 SV=1" in pep_fasta
    candidates = load_submitted_candidates([mut_dir / "COLO829_clean_peptides.tsv"])
    assert [c.candidate_id for c in candidates] == [
        line.split("|")[1] for line in pep_fasta.splitlines() if line.startswith(">")
    ]
    assert {c.sample for c in candidates} == {"COLO829"}
    # This cleaved detection is traceable by accession even without an organism
    # label. The input was exported without a WT reference.
    parent = candidates[0]
    sub = parent.sequence[:-1]
    detection = MSDetectionRow(sub, sub, (parent.candidate_id,))
    record = verify_ms_detections([detection], candidates).records[0]
    assert record.matched_candidate_ids == (parent.candidate_id,)
    assert record.qc_status == "missing_wt_alignment"
    assert "no_wt_alignment" in record.qc_flags
    # Ensure no bare '=' occurs before OS=Custom (UniProt parser safety) and no free-text spaces
    for line in pep_fasta.splitlines():
        if line.startswith(">"):
            before_os, _sep, _after = line.partition(" OS=")
            assert "=" not in before_os, line
            acc, entry = line.split()[0].split("|")[1:3]
            assert acc != entry, line
    assert (mut_dir / "SHA256SUMS.txt").is_file()
    zip_path = mut_dir.with_suffix(".zip")
    assert zip_path.is_file()
    with zipfile.ZipFile(zip_path) as zf:
        names = zf.namelist()
        assert any(n.endswith("COLO829_clean_nonredundant_proteins.fasta") for n in names)
        assert any(n.endswith("COLO829_clean_peptides.fasta") for n in names)

    # 2. All-TSA bundle includes FZD7 + HPV16 (viral) + MAGEA3 (CTA)
    all_dir = tmp_path / "out_all_tsa"
    assert main([
        "merge",
        "--sample-id", "COLO829",
        "--isovar", str(iso_fa),
        "--exacto", str(ex_fa),
        "--preset", "all-tsa",
        "--no-zip",
        "--output-dir", str(all_dir),
    ]) == 0
    with (all_dir / "COLO829_clean_proteins.tsv").open() as f:
        all_prots = list(csv.DictReader(f, delimiter="\t"))
    assert {r["antigen_group"] for r in all_prots} == {"mutant", "viral", "cta"}


def test_cli_merge_flank_length_export_and_scoring_forwarding(tmp_path, monkeypatch):
    """--flank-length controls extracted n_flank/c_flank on clean_peptides.tsv and MHCflurry scoring."""
    import pytest

    from tsamerge.scoring import AlleleScore

    # 39-aa sequence with 15-aa standard-AA N and C flanking context around a central 9-mer
    n_ctx = "ACDEFGHIKLMNPQR"  # 15 aa
    core = "VVVKKKLLL"         # 9 aa (pos 15..24)
    c_ctx = "STVWYACDEFGHIKL"  # 15 aa
    full_seq = n_ctx + core + c_ctx

    fa = tmp_path / "src.fa"
    fa.write_text(f">p1 gene=TEST1 variant=chr1:100:A>G mutation=p.A20K\n{full_seq}\n")

    # 1. Default --flank-length is 15
    out_def = tmp_path / "out_default"
    assert main([
        "merge",
        "--sample-id", "S1",
        "--isovar", str(fa),
        "--extract-peptides",
        "--min-peptide-length", "9",
        "--max-peptide-length", "9",
        "--no-zip",
        "--output-dir", str(out_def),
    ]) == 0
    rows_def = {r["peptide"]: r for r in csv.DictReader((out_def / "S1_clean_peptides.tsv").open(), delimiter="\t")}
    assert rows_def[core]["n_flank"] == n_ctx
    assert rows_def[core]["c_flank"] == c_ctx

    # 2. Default --score-mhcflurry passes 15-aa flanks automatically; --mhcflurry-no-flanks disables flanks & uses _no_flank suffix
    captured: dict[str, tuple[str, str]] = {}
    seen_use_flanks: list[bool] = []

    class _FakeScorer:
        version = "test"

        def __init__(self, use_flanks: bool) -> None:
            self.use_flanks = use_flanks
            self.name = "mhcflurry" if use_flanks else "mhcflurry_no_flank"

        def score(self, peptides, alleles, *, flanks=None):
            if self.use_flanks and flanks:
                captured.update(flanks)
            return [
                AlleleScore(
                    peptide=p,
                    allele=alleles[0],
                    predictor=self.name,
                    presentation_pct=0.2,
                    presentation_score=0.95,
                    processing_score=0.8,
                    affinity_nm=50.0,
                    affinity_pct=0.2,
                )
                for p in peptides
            ]

    def _fake_mf_factory(**kw):
        uf = bool(kw.get("use_flanks", True))
        seen_use_flanks.append(uf)
        return _FakeScorer(uf)

    monkeypatch.setattr("tsamerge.cli.MHCflurryScorer", _fake_mf_factory)
    out_15 = tmp_path / "out_15"
    assert main([
        "merge",
        "--sample-id", "S1",
        "--isovar", str(fa),
        "--extract-peptides",
        "--min-peptide-length", "9",
        "--max-peptide-length", "9",
        "--alleles", "HLA-A*01:01",
        "--score-mhcflurry",
        "--keep-all-peptides",
        "--no-zip",
        "--output-dir", str(out_15),
    ]) == 0
    rows_15 = {r["peptide"]: r for r in csv.DictReader((out_15 / "S1_clean_peptides.tsv").open(), delimiter="\t")}
    assert rows_15[core]["n_flank"] == n_ctx
    assert rows_15[core]["c_flank"] == c_ctx
    assert captured[core] == (n_ctx, c_ctx)
    assert float(rows_15[core]["mhcflurry_pres"]) == 0.95
    assert float(rows_15[core]["mhcflurry_pres_pr"]) == 0.2
    assert float(rows_15[core]["mhcflurry_proc"]) == 0.8
    assert float(rows_15[core]["mhcflurry_ba"]) == 50.0
    assert float(rows_15[core]["mhcflurry_ba_pr"]) == 0.2

    out_nf = tmp_path / "out_no_flank"
    assert main([
        "merge",
        "--sample-id", "S1",
        "--isovar", str(fa),
        "--extract-peptides",
        "--min-peptide-length", "9",
        "--max-peptide-length", "9",
        "--alleles", "HLA-A*01:01",
        "--score-mhcflurry",
        "--mhcflurry-no-flanks",
        "--keep-all-peptides",
        "--no-zip",
        "--output-dir", str(out_nf),
    ]) == 0
    assert seen_use_flanks == [True, False]
    rows_nf = {r["peptide"]: r for r in csv.DictReader((out_nf / "S1_clean_peptides.tsv").open(), delimiter="\t")}
    assert float(rows_nf[core]["mhcflurry_pres_no_flank"]) == 0.95
    assert float(rows_nf[core]["mhcflurry_pres_pr_no_flank"]) == 0.2
    assert float(rows_nf[core]["mhcflurry_proc_no_flank"]) == 0.8
    assert float(rows_nf[core]["mhcflurry_ba_no_flank"]) == 50.0
    assert float(rows_nf[core]["mhcflurry_ba_pr_no_flank"]) == 0.2

    # 3. --flank-length 0 omits flank sequences cleanly; negative raises ValueError
    out_0 = tmp_path / "out_0"
    assert main([
        "merge",
        "--sample-id", "S1",
        "--isovar", str(fa),
        "--extract-peptides",
        "--min-peptide-length", "9",
        "--max-peptide-length", "9",
        "--flank-length", "0",
        "--no-zip",
        "--output-dir", str(out_0),
    ]) == 0
    rows_0 = {r["peptide"]: r for r in csv.DictReader((out_0 / "S1_clean_peptides.tsv").open(), delimiter="\t")}
    assert rows_0[core]["n_flank"] == ""
    assert rows_0[core]["c_flank"] == ""

    with pytest.raises(ValueError, match="flank_length"):
        main([
            "merge",
            "--sample-id", "S1",
            "--isovar", str(fa),
            "--extract-peptides",
            "--flank-length", "-1",
            "--no-zip",
            "--output-dir", str(tmp_path / "out_neg"),
        ])

    # 4. Multi-owner peptides prefer the owner with fuller N/C flank context over a truncated fragment
    from tsamerge.alignment import align_protein_to_wt
    from tsamerge.merge import merge_sources
    from tsamerge.models import SourceRecord
    from tsamerge.peptides import extract_target_peptides
    from tsamerge.taxonomy import AntigenClass

    recs = [
        SourceRecord(
            pipeline="ShortPipe",
            source_id="short_1",
            gene="TEST1",
            sequence="PQR" + core,  # truncated: 3-aa N-flank, 0-aa C-flank
            antigen_class=AntigenClass.MISSENSE_SNV,
        ),
        SourceRecord(
            pipeline="FullPipe",
            source_id="full_1",
            gene="TEST2",
            sequence=full_seq,  # distinct gene so kept separate, shares `core` with full 15-aa flanks
            antigen_class=AntigenClass.MISSENSE_SNV,
        ),
    ]
    merged = merge_sources(recs, sample_id="S1", collapse_substrings=False)
    for prot in merged.proteins:
        prot.alignment = align_protein_to_wt(prot, None)
    peps = {p.peptide: p for p in extract_target_peptides(merged.proteins, min_length=9, max_length=9, flank_length=15)}
    assert peps[core].n_flank == n_ctx
    assert peps[core].c_flank == c_ctx


def test_export_bundle_dotted_directory_name_preserves_full_name_in_zip(tmp_path):
    """Regression (#44): export_bundle on dotted directory 'delivery_v1.2' writes 'delivery_v1.2.zip'."""
    from tsamerge.export import export_bundle
    from tsamerge.merge import merge_sources
    from tsamerge.models import SourceRecord
    from tsamerge.taxonomy import AntigenClass

    res = merge_sources(
        [SourceRecord("Isovar", "i1", "MAAAAKSSSSS", "TP53", AntigenClass.MISSENSE_SNV)],
        sample_id="S1",
    )
    zip_path = export_bundle(res, tmp_path / "delivery_v1.2", create_zip=True)
    assert zip_path == tmp_path / "delivery_v1.2.zip"
    assert zip_path.is_file()


