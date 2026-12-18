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
    assert record.qc_status == "unverified_no_annotation"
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
