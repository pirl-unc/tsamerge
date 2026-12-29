"""Tests for post-MS immunopeptidomics mutant-spanning QC verification."""

from __future__ import annotations

import csv
import json
import zipfile
from pathlib import Path

from tsamerge import (
    MSDetectionRow,
    SubmittedCandidate,
    export_ms_verification_report,
    load_ms_detections,
    load_submitted_candidates,
    slice_wt_lower_mut_UPPER,
    strip_peptide_modifications,
    verify_ms_detections,
)
from tsamerge.cli import main as cli_main


def _write_minimal_xlsx(path: Path, sheet_name: str, rows: list[list[str]]) -> None:
    """Create a minimal valid .xlsx workbook using stdlib zipfile (with sparse empty cells)."""
    shared: list[str] = []
    shared_idx: dict[str, int] = {}

    def _ss(val: str) -> int:
        if val not in shared_idx:
            shared_idx[val] = len(shared)
            shared.append(val)
        return shared_idx[val]

    def _col_letter(idx: int) -> str:
        out = ""
        n = idx + 1
        while n > 0:
            n, rem = divmod(n - 1, 26)
            out = chr(ord("A") + rem) + out
        return out

    sheet_rows_xml: list[str] = []
    for r_i, row in enumerate(rows, 1):
        cells_xml: list[str] = []
        for c_i, val in enumerate(row):
            if val == "":
                continue  # intentionally exercise sparse XML coordinate handling
            ref = f"{_col_letter(c_i)}{r_i}"
            try:
                float(val)
                cells_xml.append(f'<c r="{ref}"><v>{val}</v></c>')
            except ValueError:
                idx = _ss(val)
                cells_xml.append(f'<c r="{ref}" t="s"><v>{idx}</v></c>')
        sheet_rows_xml.append(f'<row r="{r_i}">{"".join(cells_xml)}</row>')

    ss_xml = "".join(
        f"<si><t>{s.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')}</t></si>"
        for s in shared
    )
    wb_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
        f'<sheets><sheet name="{sheet_name}" sheetId="1" r:id="rId1"/></sheets>'
        "</workbook>"
    )
    rels_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" '
        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
        'Target="worksheets/sheet1.xml"/>'
        "</Relationships>"
    )
    sheet_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f'<sheetData>{"".join(sheet_rows_xml)}</sheetData>'
        "</worksheet>"
    )
    sst_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<sst xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f"{ss_xml}</sst>"
    )
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("xl/workbook.xml", wb_xml)
        zf.writestr("xl/_rels/workbook.xml.rels", rels_xml)
        zf.writestr("xl/worksheets/sheet1.xml", sheet_xml)
        zf.writestr("xl/sharedStrings.xml", sst_xml)


def test_strip_peptide_modifications() -> None:
    assert strip_peptide_modifications("_AEM[OX]LGDLSA_") == "AEMLGDLSA"
    assert strip_peptide_modifications("_[Acetyl]ASLLAK_") == "ASLLAK"
    assert strip_peptide_modifications("_PEPT[+C3+H5+N+O2+S]IDE_") == "PEPTIDE"
    assert strip_peptide_modifications("_M(Oxidation)KLV_") == "MKLV"
    assert strip_peptide_modifications("aeaatlygi") == "AEAATLYGI"


def test_slice_wt_lower_mut_UPPER_snv_frameshift_and_fusion() -> None:
    # Exact missense SNV
    assert slice_wt_lower_mut_UPPER("AEAATLYGI", "aeaatLygi", "AEAATLYGI") == ("aeaatLygi", 1, False)

    # Cleaved 10-mer inside 12-mer frameshift still spans 2 mutant residues (GA)
    assert slice_wt_lower_mut_UPPER("AELLLLHGGAQL", "aellllhgGAQL", "AELLLLHGGA") == (
        "aellllhgGA",
        2,
        False,
    )

    # Cleaved WT prefix off 14-mer with C-terminal SNV (ZNF548 p.D24Y regression case)
    assert slice_wt_lower_mut_UPPER("AEMDPTQGRVVFEY", "aemdptqgrvvfeY", "AEMDPTQGRVV") == (
        "aemdptqgrvv",
        0,
        False,
    )

    # Cleaved WT suffix off 10-mer with N-terminal SNV (SETD6 p.R185H regression case)
    assert slice_wt_lower_mut_UPPER("HSEYQSIVLP", "Hseyqsivlp", "SEYQSIVLP") == (
        "seyqsivlp",
        0,
        False,
    )

    # Fusion peptide spanning interior junction bar '|'
    assert slice_wt_lower_mut_UPPER("AEMLGDLSASIPK", "aemlgdls|asipk", "AEMLGDLSA") == (
        "aemlgdls|a",
        0,
        True,
    )

    # WT prefix stopping right at the fusion boundary does NOT span junction
    assert slice_wt_lower_mut_UPPER("AEMLGDLSASIPK", "aemlgdls|asipk", "AEMLGDLS") == (
        "aemlgdls",
        0,
        False,
    )


def test_verify_ms_detections_catches_wt_flanking_and_isoform_artifacts() -> None:
    candidates = [
        SubmittedCandidate(
            candidate_id="COLO829_CDKN2A_pA68fs_0009",
            sequence="AELLLLHGGAQL",
            wt_lower_mut_UPPER="aellllhgGAQL",
            genes="CDKN2A",
            antigen_class="Frameshift / Splice-FS",
            mutation_summary="p.A68fs",
            pipelines="pVACseq,LENS,Isovar_Illumina_RNA",
        ),
        SubmittedCandidate(
            candidate_id="HCC1395_EIF3K-CYP39A1_fusion_0002",
            sequence="AEMLGDLSA",
            wt_lower_mut_UPPER="aemlgdls|a",
            genes="EIF3K-CYP39A1",
            antigen_class="Gene Fusion / Chimeric",
            mutation_summary="fusion",
            pipelines="Exacto,LENS,pVACseq,Isovar_Illumina_RNA",
        ),
        SubmittedCandidate(
            candidate_id="HCC1395_SETD6_pR185H_1632",
            sequence="HSEYQSIVLP",
            wt_lower_mut_UPPER="Hseyqsivlp",
            genes="SETD6",
            antigen_class="Canonical Missense SNV",
            mutation_summary="p.R185H",
            pipelines="pVACseq,Isovar_Illumina_RNA",
        ),
        SubmittedCandidate(
            candidate_id="HCC1395_ZNF548_pD24Y_1322",
            sequence="AEMDPTQGRVVFEY",
            wt_lower_mut_UPPER="aemdptqgrvvfeY",
            genes="ZNF548",
            antigen_class="Canonical Missense SNV",
            mutation_summary="p.D24Y",
            pipelines="Exacto,pVACseq,LENS",
        ),
    ]

    detections = [
        # Canonical Homo sapiens background row (should be excluded from custom_ms_rows)
        MSDetectionRow(
            peptide_id="_SAAFPGASL_",
            bare_peptide="SAAFPGASL",
            accessions=("Q15038",),
            genes="DAZAP2",
            organisms=("Homo sapiens",),
            intensities={"001": 991000.0, "002": 961000.0, "003": 978000.0},
        ),
        # Exact 12-mer frameshift hit
        MSDetectionRow(
            peptide_id="_AELLLLHGGAQL_",
            bare_peptide="AELLLLHGGAQL",
            accessions=("COLO829_CDKN2A_pA68fs_0009",),
            genes="CDKN2A",
            organisms=("Custom",),
            intensities={"001": 8461.0, "002": 6265.0, "003": 8538.0},
        ),
        # Nested 10-mer frameshift hit cleaved from 12-mer accession, still mutant
        MSDetectionRow(
            peptide_id="_AELLLLHGGA_",
            bare_peptide="AELLLLHGGA",
            accessions=("COLO829_CDKN2A_pA68fs_0009",),
            genes="CDKN2A",
            organisms=("Custom",),
            intensities={"001": 289.0, "002": 234.0, "003": 222.0},
        ),
        # Met-oxidized fusion junction hit
        MSDetectionRow(
            peptide_id="_AEM[OX]LGDLSA_",
            bare_peptide="AEMLGDLSA",
            accessions=("HCC1395_EIF3K-CYP39A1_fusion_0002",),
            genes="EIF3K-CYP39A1",
            organisms=("Custom",),
            intensities={"004": 5488.0, "005": 5470.0, "006": 3197.0},
        ),
        # SETD6 WT suffix co-mapped to Homo sapiens Q8TBK2
        MSDetectionRow(
            peptide_id="_SEYQSIVLP_",
            bare_peptide="SEYQSIVLP",
            accessions=("HCC1395_SETD6_pR185H_1632", "Q8TBK2"),
            genes="SETD6",
            organisms=("Custom", "Homo sapiens"),
            intensities={"004": 268.5, "005": 200.8, "006": 323.7},
        ),
        # ZNF548 WT prefix from MANE Select isoform Q8NEK5-2 labeled Custom-only
        MSDetectionRow(
            peptide_id="_AEM[OX]DPTQGRVV_",
            bare_peptide="AEMDPTQGRVV",
            accessions=("HCC1395_ZNF548_pD24Y_1322",),
            genes="ZNF548",
            organisms=("Custom",),
            intensities={"004": 132.2, "005": 189.2, "006": 192.1},
        ),
        # Unmapped custom accession
        MSDetectionRow(
            peptide_id="_FAKEPEPTIDE_",
            bare_peptide="FAKEPEPTIDE",
            accessions=("UNKNOWN_CUSTOM_0001",),
            genes="UNK",
            organisms=("Custom",),
            intensities={"004": 50.0},
        ),
    ]

    result = verify_ms_detections(
        detections,
        candidates,
        wt_sequences=["MNLTEGPLAMAEMDPTQGRVVFEDVAIYFS"],  # Q8NEK5-2 isoform WT sequence
        intensity_columns=("001", "002", "003", "004", "005", "006"),
    )

    assert result.total_ms_rows == 7
    assert result.custom_ms_rows == 6
    assert len(result.confirmed_mutant) == 3
    assert len(result.excluded_artifacts) == 3

    by_pep = {r.peptide_id: r for r in result.records}
    assert by_pep["_AELLLLHGGAQL_"].qc_status == "confirmed_mutant_exact"
    assert by_pep["_AELLLLHGGAQL_"].detected_wt_lower_mut_UPPER == "aellllhgGAQL"
    assert by_pep["_AELLLLHGGAQL_"].n_mutant_residues == 4

    assert by_pep["_AELLLLHGGA_"].qc_status == "confirmed_mutant_subpeptide"
    assert "cleaved_subpeptide" in by_pep["_AELLLLHGGA_"].qc_flags
    assert by_pep["_AELLLLHGGA_"].detected_wt_lower_mut_UPPER == "aellllhgGA"
    assert by_pep["_AELLLLHGGA_"].n_mutant_residues == 2

    assert by_pep["_AEM[OX]LGDLSA_"].qc_status == "confirmed_mutant_exact"
    assert by_pep["_AEM[OX]LGDLSA_"].spans_junction is True
    assert by_pep["_AEM[OX]LGDLSA_"].detected_wt_lower_mut_UPPER == "aemlgdls|a"

    assert by_pep["_SEYQSIVLP_"].qc_status == "wt_flanking_subpeptide"
    assert "co_mapped_reference_organism" in by_pep["_SEYQSIVLP_"].qc_flags
    assert "spans_no_mutant_residue" in by_pep["_SEYQSIVLP_"].qc_flags
    assert "cleaved_subpeptide" in by_pep["_SEYQSIVLP_"].qc_flags

    assert by_pep["_AEM[OX]DPTQGRVV_"].qc_status == "wt_flanking_subpeptide"
    assert "spans_no_mutant_residue" in by_pep["_AEM[OX]DPTQGRVV_"].qc_flags
    assert "matches_wt_proteome" in by_pep["_AEM[OX]DPTQGRVV_"].qc_flags
    assert by_pep["_AEM[OX]DPTQGRVV_"].detected_wt_lower_mut_UPPER == "aemdptqgrvv"

    assert by_pep["_FAKEPEPTIDE_"].qc_status == "unmapped_custom"


def test_il_indistinguishable_wt_proteome_flagging() -> None:
    cand = SubmittedCandidate(
        candidate_id="SAMPLE_GENE_pL5I_0001",
        sequence="AEAAILYGI",
        wt_lower_mut_UPPER="aeaaIlygi",
        genes="GENE",
        antigen_class="Canonical Missense SNV",
    )
    det = MSDetectionRow(
        peptide_id="_AEAAILYGI_",
        bare_peptide="AEAAILYGI",
        accessions=("SAMPLE_GENE_pL5I_0001",),
        genes="GENE",
        organisms=("Custom",),
        intensities={"rep1": 500.0},
    )
    res_il = verify_ms_detections(
        [det],
        [cand],
        wt_sequences=["XXXAEAALLYGIYYY"],
        il_indistinguishable=True,
    )
    assert res_il.records[0].qc_status == "wt_proteome_match"
    assert "matches_wt_proteome" in res_il.records[0].qc_flags

    res_exact = verify_ms_detections(
        [det],
        [cand],
        wt_sequences=["XXXAEAALLYGIYYY"],
        il_indistinguishable=False,
    )
    assert res_exact.records[0].qc_status == "confirmed_mutant_exact"


def test_xlsx_loader_and_cli_verify_ms_end_to_end(tmp_path: Path) -> None:
    xlsx_path = tmp_path / "spectronaut_results.xlsx"
    _write_minimal_xlsx(
        xlsx_path,
        "Peptide Intensities",
        [
            [
                "Accession ID",
                "Gene ID",
                "Protein Name",
                "Protein Description",
                "Organism",
                "Peptide ID",
                "001",
                "002",
                "003",
            ],
            [
                "Q15038",
                "DAZAP2",
                "DAZP2_HUMAN",
                "DAZ-associated protein 2",
                "Homo sapiens",
                "_SAAFPGASL_",
                "991098.75",
                "961888.5",
                "",
            ],
            [
                "COLO829_SF3B1_pP718L_0004",
                "SF3B1",
                "COLO829_SF3B1_pP718L_0004",
                "Canonical Missense SNV p.P718L",
                "Custom",
                "_AEAATLYGI_",
                "813.7",
                "959.2",
                "827.4",
            ],
            [
                "HCC1395_ZNF548_pD24Y_1322",
                "ZNF548",
                "HCC1395_ZNF548_pD24Y_1322",
                "Canonical Missense SNV p.D24Y",
                "Custom",
                "_AEM[OX]DPTQGRVV_",
                "#N/A",
                "189.2",
                "192.1",
            ],
        ],
    )

    cand_tsv = tmp_path / "candidates.tsv"
    with cand_tsv.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow([
            "epitope_id",
            "peptide",
            "peptide_wt_lower_mut_UPPER",
            "primary_gene",
            "antigen_class",
            "mutation_summary",
            "pipelines",
        ])
        w.writerow([
            "COLO829_SF3B1_pP718L_0004",
            "AEAATLYGI",
            "aeaatLygi",
            "SF3B1",
            "Canonical Missense SNV",
            "p.P718L",
            "Exacto,LENS,pVACseq",
        ])
        w.writerow([
            "HCC1395_ZNF548_pD24Y_1322",
            "AEMDPTQGRVVFEY",
            "aemdptqgrvvfeY",
            "ZNF548",
            "Canonical Missense SNV",
            "p.D24Y",
            "Exacto,LENS,pVACseq",
        ])

    dets, int_cols = load_ms_detections(xlsx_path)
    assert len(dets) == 3
    assert int_cols == ("001", "002", "003")
    assert dets[0].intensities["003"] is None  # sparse empty cell decoded properly
    assert dets[2].intensities["001"] is None  # #N/A decoded properly

    cands = load_submitted_candidates([cand_tsv])
    assert len(cands) == 2

    out_dir = tmp_path / "verify_out"
    rc = cli_main([
        "verify-ms",
        "--ms-results",
        str(xlsx_path),
        "--candidates",
        str(cand_tsv),
        "--output-dir",
        str(out_dir),
    ])
    assert rc == 0

    summary = json.loads((out_dir / "ms_verification_summary.json").read_text())
    assert summary["total_ms_rows"] == 3
    assert summary["custom_ms_rows"] == 2
    assert summary["confirmed_mutant_peptidoforms"] == 1
    assert summary["excluded_artifact_rows"] == 1
    assert summary["status_counts"] == {
        "confirmed_mutant_exact": 1,
        "wt_flanking_subpeptide": 1,
    }

    verified_rows = list(csv.DictReader((out_dir / "ms_verified_mutant_peptides.tsv").open(), delimiter="\t"))
    excluded_rows = list(csv.DictReader((out_dir / "ms_excluded_artifacts.tsv").open(), delimiter="\t"))
    assert [r["bare_peptide"] for r in verified_rows] == ["AEAATLYGI"]
    assert [r["bare_peptide"] for r in excluded_rows] == ["AEMDPTQGRVV"]
    assert excluded_rows[0]["qc_status"] == "wt_flanking_subpeptide"

    # Also exercise export_ms_verification_report directly
    res = verify_ms_detections(dets, cands, intensity_columns=int_cols)
    out2 = export_ms_verification_report(res, tmp_path / "verify_out_2")
    assert (out2 / "ms_verification_all_custom.tsv").exists()


def test_conflicting_parents_preserve_evidence_and_never_confirm(tmp_path: Path) -> None:
    wt = SubmittedCandidate("WT", "ACDEFGHIKL", "acdefghikL")
    for mut in (
        SubmittedCandidate("M", "CDEFGHIK", "cdeFghik"),
        SubmittedCandidate("M", "CDEFGHIK", "cde|fghik"),
        SubmittedCandidate("M", "CDEFGHIKL", "cdeFghikl"),
    ):
        for ids in (("WT", "M"), ("M", "WT")):
            row = MSDetectionRow("CDEFGHIK", "CDEFGHIK", ids)
            result = verify_ms_detections([row], [wt, mut])
            assert not result.confirmed_mutant
            record, = result.excluded_artifacts
            assert record.qc_status == "ambiguous_mapping"
            assert "conflicting_wt_mutant_mappings" in record.qc_flags
            assert record.mutant_spanning_ids == ("M",)
            assert record.wt_only_ids == ("WT",)
    export_ms_verification_report(result, tmp_path)
    with (tmp_path / "ms_excluded_artifacts.tsv").open() as handle:
        audit, = csv.DictReader(handle, delimiter="\t")
    assert audit["mutant_spanning_ids"] == "M"
    assert audit["wt_only_ids"] == "WT"


def test_missing_annotation_and_accession_collisions_cannot_hide_ambiguity() -> None:
    mutant = SubmittedCandidate("shared", "CDEFGHIK", "cdeFghik")
    detection = MSDetectionRow("CDEFGHIK", "CDEFGHIK", ("shared",))
    for annotation in ("cdefghik", "", "invalid"):
        alternative = SubmittedCandidate("shared", "CDEFGHIK", annotation)
        for inputs in ([mutant, alternative], [alternative, mutant]):
            rec, = verify_ms_detections([detection], inputs).records
            assert rec.qc_status == "ambiguous_mapping"
            assert rec.mutant_spanning_ids == ("shared",)
            assert rec.wt_only_ids or rec.unverified_ids


def test_counts_distinguish_custom_rows_peptidoforms_and_sequences() -> None:
    candidates = [
        SubmittedCandidate("fusion", "AEMLGDLSA", "aemlgdls|a", sample="sample1"),
        SubmittedCandidate("other", "HSEYQSIVLP", "Hseyqsivlp", sample="sample1"),
    ]
    rows = [
        MSDetectionRow("AEM[OX]LGDLSA", "AEMLGDLSA", ("fusion",)),
        MSDetectionRow("AEMLGDLSA", "AEMLGDLSA", ("fusion",)),
        MSDetectionRow("SEYQSIVLP", "SEYQSIVLP", ("other",)),
    ]
    summary = verify_ms_detections(rows, candidates).summary_dict()
    assert summary["by_candidate_sample"]["sample1"] == {
        "custom_ms_rows": 3,
        "confirmed_mutant_peptidoforms": 2,
        "confirmed_mutant_unique_peptides": 1,
        "status_counts": {"confirmed_mutant_exact": 2, "wt_flanking_subpeptide": 1},
    }


def test_non_mutant_and_unaligned_uppercase_are_not_evidence(tmp_path: Path) -> None:
    path = tmp_path / "candidates.tsv"
    path.write_text(
        "epitope_id\tpeptide\tpeptide_wt_lower_mut_UPPER\tantigen_group\twt_peptide\n"
        "V\tCDEFGHIK\tCDEFGHIK\tviral\tnone_viral\n"
        "U\tCDEFGHIK\tCDEFGHIK\tmutant\tnone_novel_ORF\n"
        "N\tCDEFGHIK\tCDEFGHIK\tmutant\tnot_aligned\n"
        "B\tCDEFGHIK\t\tmutant\t\n"
    )
    detections = [MSDetectionRow("CDEFGHIK", "CDEFGHIK", (key,)) for key in ("V", "U", "N", "B")]
    result = verify_ms_detections(detections, load_submitted_candidates([path]))
    assert not result.confirmed_mutant
    by_acc = {r.accessions[0]: r for r in result.records}
    assert by_acc["V"].qc_status == "non_mutant_target"
    assert "non_mutant_antigen_group" in by_acc["V"].qc_flags
    assert "no_wt_mut_annotation" not in by_acc["V"].qc_flags
    assert by_acc["U"].qc_status == "missing_wt_alignment"
    assert "no_wt_alignment" in by_acc["U"].qc_flags
    assert by_acc["N"].qc_status == "missing_wt_alignment"
    assert "no_wt_alignment" in by_acc["N"].qc_flags
    assert by_acc["B"].qc_status == "missing_wt_alignment"
    assert "no_wt_mut_annotation" in by_acc["B"].qc_flags


def test_aligned_frameshift_novel_tail_is_confirmed_mutant(tmp_path: Path) -> None:
    """Regression for HCC1395 STK3 p.D317VfsTer64 (`YLSVILLKY`): WT-aligned novel tails must confirm."""
    path = tmp_path / "candidates.tsv"
    path.write_text(
        "epitope_id\tpeptide\tpeptide_wt_lower_mut_UPPER\tantigen_group\twt_peptide\tgenes\tantigen_class\n"
        "STK3_FS\tYLSVILLKY\tYLSVILLKY\tmutant\tnone_novel_tail\tSTK3\tFrameshift / Splice-FS\n"
        "SPL_INS\tQWERTYUIK\tQWERTYUIK\tmutant\tnone_aligned_novel_splice\tGENE2\tNovel Mutant Splice / Intron\n"
        "IND_INS\tASDFGHJKL\tASDFGHJKL\tmutant\tnone_inframe_indel\tGENE3\tIn-frame Indel\n"
    )
    detections = [
        MSDetectionRow("_YLSVILLKY_", "YLSVILLKY", ("STK3_FS",)),
        MSDetectionRow("_QWERTYUIK_", "QWERTYUIK", ("SPL_INS",)),
        MSDetectionRow("_ASDFGHJKL_", "ASDFGHJKL", ("IND_INS",)),
    ]
    result = verify_ms_detections(
        detections,
        load_submitted_candidates([path]),
        wt_sequences=["MAAAAAAAAAALAEAATPYGIESF"],
    )
    assert len(result.confirmed_mutant) == 3
    by_pep = {r.bare_peptide: r for r in result.records}
    assert by_pep["YLSVILLKY"].qc_status == "confirmed_mutant_exact"
    assert by_pep["YLSVILLKY"].detected_wt_lower_mut_UPPER == "YLSVILLKY"
    assert by_pep["YLSVILLKY"].n_mutant_residues == 9
    assert by_pep["QWERTYUIK"].qc_status == "confirmed_mutant_exact"
    assert by_pep["ASDFGHJKL"].qc_status == "confirmed_mutant_exact"

    # Still blocked as wt_proteome_match if a novel-tail peptide happens to exist in canonical WT proteome
    wt_hit = verify_ms_detections(
        [MSDetectionRow("_YLSVILLKY_", "YLSVILLKY", ("STK3_FS",))],
        load_submitted_candidates([path]),
        wt_sequences=["MAAAAYLSVILLKYGGGG"],
    )
    assert not wt_hit.confirmed_mutant
    assert wt_hit.records[0].qc_status == "wt_proteome_match"


def test_protein_group_sibling_without_peptide_does_not_poison_confirmed_mutant() -> None:
    """Regression (#43): non-containing sibling proteins in PG.ProteinAccessions must not downgrade confirmed hits."""
    c1 = SubmittedCandidate("C1", "AAAAKFFFFGGGG", "aaaaKffffgggg", genes="G1", antigen_class="Missense SNV")
    c2 = SubmittedCandidate("C2", "YYYYYFFFFGGGG", "yyyyYffffgggg", genes="G1", antigen_class="Missense SNV")
    det = MSDetectionRow("_AAAAKFFFF_", "AAAAKFFFF", ("C1", "C2"), organisms=("Custom",))
    res = verify_ms_detections([det], [c1, c2])
    assert len(res.confirmed_mutant) == 1
    assert res.records[0].qc_status == "confirmed_mutant_subpeptide"
    assert res.records[0].detected_wt_lower_mut_UPPER == "aaaaKffff"


def test_description_column_excluded_and_uniprot_accession_unwrapped(tmp_path: Path) -> None:
    """Regression (#43): Description column is not treated as an intensity column, and sp|ACC|ENTRY matches epitope_id."""
    ms_tsv = tmp_path / "diann.tsv"
    ms_tsv.write_text(
        "Peptide\tProtein.Ids\tDescription\tOrganism\tSample_1\n"
        "AAAAKFFFF\tsp|COLO829_G1_0001|G1_pA5K\tCustom mutant\tCustom\t1234.5\n"
    )
    dets, int_cols = load_ms_detections(ms_tsv)
    assert int_cols == ("Sample_1",)
    cand = SubmittedCandidate("COLO829_G1_0001", "AAAAKFFFFGGGG", "aaaaKffffgggg", genes="G1")
    res = verify_ms_detections(dets, [cand])
    assert len(res.confirmed_mutant) == 1
    assert res.records[0].qc_status == "confirmed_mutant_subpeptide"
    assert res.records[0].matched_candidate_ids == ("COLO829_G1_0001",)
