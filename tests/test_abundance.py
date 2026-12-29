"""Unit and CLI tests for peptide-level coding-transcript abundance and translation rate weighting."""

import csv
import math

import pytest

from tsamerge import (
    LINEAR_MEAN_RIBOSOME_LOAD_UNITS,
    LINEAR_TRANSLATION_RATE_UNITS,
    LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS,
    LN_TRANSLATION_EFFICIENCY_UNITS,
    LOG2_TRANSLATION_EFFICIENCY_UNITS,
    RELATIVE_TRANSLATION_WEIGHT_UNITS,
    TranscriptIndex,
    TranscriptRecord,
    blend_transcript_abundances,
    compute_peptide_abundance,
    load_gene_tpm,
    load_transcript_tpm,
    load_translation_efficiency_table,
    normalize_transcript_id,
    normalize_translation_units,
)
from tsamerge.cli import main


def test_magea_paralog_sum_vs_max_and_per_transcript_translation_residuals():
    """Shared MAGE-A peptide sums all encoding coding paralogs with per-transcript residuals."""
    shared_pep = "YEFLWGPRAL"
    unique_pep = "KVAELVHFL"
    index = TranscriptIndex.from_records(
        [
            TranscriptRecord("ENST00000370275.4", "MAGEA4", "protein_coding", f"AAA{shared_pep}PPP"),
            TranscriptRecord("ENST00000370257.3", "MAGEA6", "protein_coding", f"BBB{shared_pep}QQQ"),
            TranscriptRecord("ENST00000370263.5", "MAGEA3", "protein_coding", f"CCC{shared_pep}RRR{unique_pep}SSS"),
            TranscriptRecord("ENST00000370271.2", "MAGEA2", "protein_coding", f"DDD{shared_pep}TTT"),
            TranscriptRecord("ENST00000370269.1", "MAGEA2B", "protein_coding", f"EEE{shared_pep}UUU"),
        ],
        ensembl_release=115,
    )

    tx_tpm = load_transcript_tpm(
        {
            "ENST00000370275.4": 10.0,
            "ENST00000370257.3": 25.0,
            "ENST00000370263.5": 40.0,
            "ENST00000370271.2": 15.0,
            "ENST00000370269.1": 5.0,
        },
        ensembl_release=115,
    )
    residuals = load_translation_efficiency_table(
        {
            "ENST00000370275.4": 0.602,
            "ENST00000370257.3": 0.509,
            "ENST00000370263.5": 0.347,
            "ENST00000370271.2": 0.152,
            "ENST00000370269.1": 0.105,
        },
        units=LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS,
        ensembl_release=115,
    )

    res_half, audit = compute_peptide_abundance(
        [shared_pep, unique_pep],
        index,
        transcript_tpm=tx_tpm,
        translation_table=residuals,
        alpha=0.5,
    )
    assert audit == []

    shared = res_half[shared_pep]
    # Sum across all 5 paralogs (95.0), strictly greater than max single paralog (40.0)
    assert shared.n_encoding_genes == 5
    assert shared.n_encoding_txs == 5
    assert shared.peptide_tpm == pytest.approx(95.0)
    assert shared.tpm == pytest.approx(95.0)
    assert shared.coding_isoform_frac == pytest.approx(1.0)

    expected_synth = (
        10.0 * math.exp(0.5 * 0.602)
        + 25.0 * math.exp(0.5 * 0.509)
        + 40.0 * math.exp(0.5 * 0.347)
        + 15.0 * math.exp(0.5 * 0.152)
        + 5.0 * math.exp(0.5 * 0.105)
    )
    assert shared.synthesis_rate == pytest.approx(expected_synth)
    assert shared.translation_multiplier == pytest.approx(expected_synth / 95.0)
    score_dict = shared.to_score_dict()
    assert score_dict["peptide_tpm"] == pytest.approx(95.0)
    assert score_dict["relative_protein_synthesis_rate"] == pytest.approx(expected_synth)
    assert "relative_translation_weight" in score_dict
    assert "ln_translation_efficiency_residual" in score_dict
    assert "protein_synthesis_rate" not in score_dict

    # Unique MAGEA3 peptide only receives MAGEA3's transcript TPM and residual
    uniq = res_half[unique_pep]
    assert uniq.n_encoding_genes == 1
    assert uniq.n_encoding_txs == 1
    assert uniq.peptide_tpm == pytest.approx(40.0)
    assert uniq.synthesis_rate == pytest.approx(40.0 * math.exp(0.5 * 0.347))


def test_retained_intron_and_nmd_exclusion_preserves_bulk_tpm_and_coding_isoform_frac():
    """Retained-intron and NMD transcripts are excluded from peptide_tpm while preserving bulk tpm."""
    pep = "SLLMWITQC"
    index = TranscriptIndex.from_records(
        [
            TranscriptRecord("ENST00000100001", "CTAG1B", "protein_coding", f"MMM{pep}GGG"),
            TranscriptRecord("ENST00000100002", "CTAG1B", "retained_intron", f"MMM{pep}GGG"),
            TranscriptRecord("ENST00000100003", "CTAG1B", "nonsense_mediated_decay", f"MMM{pep}GGG"),
            TranscriptRecord("ENST00000100004", "CTAG1B", "processed_transcript", ""),
        ]
    )
    tx_tpm = load_transcript_tpm(
        {
            "ENST00000100001": 0.5,
            "ENST00000100002": 40.0,
            "ENST00000100003": 15.0,
            "ENST00000100004": 4.5,
        }
    )

    res, audit = compute_peptide_abundance([pep], index, transcript_tpm=tx_tpm)
    assert audit == []
    ab = res[pep]
    assert ab.n_encoding_genes == 1
    assert ab.n_encoding_txs == 1
    assert ab.peptide_tpm == pytest.approx(0.5)
    assert ab.tpm == pytest.approx(60.0)
    assert ab.coding_isoform_frac == pytest.approx(0.5 / 60.0)


def test_nomo1_ensembl_release_mismatch_audit_fallback_mark_and_error():
    """NOMO1-style Ensembl release churn emits tx_release_mismatch in audit/ instead of silently zeroing."""
    nomo_pep = "ALFDKLLSV"
    tp53_pep = "HMTEVVRHC"
    index = TranscriptIndex.from_records(
        [
            TranscriptRecord("ENST00000999999.1", "NOMO1", "protein_coding", f"AAA{nomo_pep}BBB"),
            TranscriptRecord("ENST00000269305.9", "TP53", "protein_coding", f"CCC{tp53_pep}DDD"),
        ]
    )
    # Older kallisto index matched TP53 but lacks NOMO1's Ensembl 115 transcript ID
    tx_tpm = load_transcript_tpm(
        {
            "ENST00000111111": 80.0,  # retired NOMO1 ENST not in Ensembl 115 index
            "ENST00000269305": 32.0,
        }
    )
    gene_tpm = {"NOMO1": 142.7, "TP53": 32.0}

    # 1. Default fallback_gene_tpm preserves NOMO1 abundance AND records explicit audit entry
    res_fb, audit_fb = compute_peptide_abundance(
        [nomo_pep, tp53_pep],
        index,
        transcript_tpm=tx_tpm,
        gene_tpm=gene_tpm,
        release_mismatch_action="fallback_gene_tpm",
    )
    assert res_fb[nomo_pep].peptide_tpm == pytest.approx(142.7)
    assert res_fb[nomo_pep].tpm == pytest.approx(142.7)
    assert "tx_release_mismatch" in res_fb[nomo_pep].flags
    assert res_fb[tp53_pep].flags == ()
    assert len(audit_fb) == 1
    assert audit_fb[0].flag == "tx_release_mismatch"
    assert audit_fb[0].genes == ("NOMO1",)
    assert audit_fb[0].gene_tpm == pytest.approx(142.7)
    assert audit_fb[0].used_gene_tpm_fallback is True

    # 2. mark mode records tx_release_mismatch loudly without falling back
    res_mk, audit_mk = compute_peptide_abundance(
        [nomo_pep, tp53_pep],
        index,
        transcript_tpm=tx_tpm,
        gene_tpm=gene_tpm,
        release_mismatch_action="mark",
    )
    assert res_mk[nomo_pep].peptide_tpm == pytest.approx(0.0)
    assert "tx_release_mismatch" in res_mk[nomo_pep].flags
    assert len(audit_mk) == 1
    assert audit_mk[0].used_gene_tpm_fallback is False

    # 3. error mode raises ValueError loudly
    with pytest.raises(ValueError, match="tx_release_mismatch"):
        compute_peptide_abundance(
            [nomo_pep, tp53_pep],
            index,
            transcript_tpm=tx_tpm,
            gene_tpm=gene_tpm,
            release_mismatch_action="error",
        )

    # 4. Transcript version conflict and GENCODE _PAR_Y normalization
    assert normalize_transcript_id("ENST00000381657.7_PAR_Y") == ("ENST00000381657_PAR_Y", "7")
    tx_bad_ver = load_transcript_tpm({"ENST00000269305.8": 32.0})
    with pytest.raises(ValueError, match="Transcript version mismatch"):
        compute_peptide_abundance([tp53_pep], index, transcript_tpm=tx_bad_ver)


def test_translation_scales_missingness_dna_only_and_mrl_rejection():
    """All finalized scales dispatch accurately, missing stays NaN != 0.0, and MRL is rejected."""
    pep_a = "VLEETSVML"
    pep_b = "SLYNTVATL"
    index = TranscriptIndex.from_records(
        [
            TranscriptRecord("ENST00000000001", "GENE_A", "protein_coding", f"QQ{pep_a}RR"),
            TranscriptRecord("ENST00000000002", "GENE_B", "protein_coding", f"QQ{pep_b}RR"),
        ]
    )
    tx_tpm = load_transcript_tpm({"ENST00000000001": 10.0, "ENST00000000002": 20.0})

    # 1. log2_translation_efficiency -> 2^(alpha * score) -> protein_synthesis_rate
    log2_tbl = load_translation_efficiency_table(
        {"ENST00000000001": 1.0, "ENST00000000002": None},  # GENE_B missing (e.g. unannotated 5' UTR)
        units=LOG2_TRANSLATION_EFFICIENCY_UNITS,
    )
    res_log2, _ = compute_peptide_abundance(
        [pep_a, pep_b],
        index,
        transcript_tpm=tx_tpm,
        translation_table=log2_tbl,
        alpha=1.0,
        peptide_alt_tpm={pep_a: 4.0},
        protein_abundance_by_gene={"GENE_A": 1200.0, "GENE_B": None},
    )
    assert res_log2[pep_a].synthesis_rate == pytest.approx(20.0)
    assert res_log2[pep_a].translation_multiplier == pytest.approx(2.0)
    assert res_log2[pep_a].alt_protein_synthesis_rate == pytest.approx(8.0)
    assert res_log2[pep_a].protein_abundance == pytest.approx(1200.0)
    # Missing GENE_B estimate acts neutrally (1.0x) inside RNA synthesis sum while multiplier & proteomics stay NaN
    assert res_log2[pep_b].synthesis_rate == pytest.approx(20.0)
    assert math.isnan(res_log2[pep_b].translation_multiplier)
    assert math.isnan(res_log2[pep_b].protein_abundance)

    # 2. ln_translation_efficiency -> exp(alpha * score)
    ln_tbl = load_translation_efficiency_table(
        {"ENST00000000001": 0.5},
        units=LN_TRANSLATION_EFFICIENCY_UNITS,
    )
    res_ln, _ = compute_peptide_abundance(
        [pep_a], index, transcript_tpm=tx_tpm, translation_table=ln_tbl, alpha=0.5
    )
    assert res_ln[pep_a].synthesis_rate == pytest.approx(10.0 * math.exp(0.25))
    assert "ln_translation_efficiency" in res_ln[pep_a].to_score_dict()

    # 3. linear_translation_rate and relative_translation_weight reject explicit alpha
    lin_tbl = load_translation_efficiency_table(
        {"ENST00000000001": 1.75}, units=LINEAR_TRANSLATION_RATE_UNITS
    )
    res_lin, _ = compute_peptide_abundance([pep_a], index, transcript_tpm=tx_tpm, translation_table=lin_tbl)
    assert res_lin[pep_a].synthesis_rate == pytest.approx(17.5)
    with pytest.raises(ValueError, match="alpha applies only"):
        compute_peptide_abundance([pep_a], index, transcript_tpm=tx_tpm, translation_table=lin_tbl, alpha=0.5)

    rel_tbl = load_translation_efficiency_table(
        {"ENST00000000001": 1.3}, units=RELATIVE_TRANSLATION_WEIGHT_UNITS
    )
    res_rel, _ = compute_peptide_abundance([pep_a], index, transcript_tpm=tx_tpm, translation_table=rel_tbl)
    assert res_rel[pep_a].synthesis_rate == pytest.approx(13.0)
    with pytest.raises(ValueError, match="alpha applies only"):
        compute_peptide_abundance([pep_a], index, transcript_tpm=tx_tpm, translation_table=rel_tbl, alpha=0.5)

    # 4. DNA-only mode keeps TPM and synthesis rate NaN while still exposing translation multiplier
    res_dna, _ = compute_peptide_abundance([pep_a], index, transcript_tpm=None, translation_table=log2_tbl)
    assert math.isnan(res_dna[pep_a].tpm)
    assert math.isnan(res_dna[pep_a].peptide_tpm)
    assert math.isnan(res_dna[pep_a].synthesis_rate)
    assert res_dna[pep_a].translation_multiplier == pytest.approx(2.0)

    # 5. linear_mean_ribosome_load is rejected loudly
    with pytest.raises(ValueError, match="Mean Ribosome Load"):
        normalize_translation_units(LINEAR_MEAN_RIBOSOME_LOAD_UNITS)
    with pytest.raises(ValueError, match="Mean Ribosome Load"):
        load_translation_efficiency_table({"ENST00000000001": 4.2}, units="mean_ribosome_load")


def test_multimodal_short_read_and_long_read_blending(tmp_path):
    """Short-read kallisto/Salmon and long-read PacBio Kinnex/pigeon tables blend cleanly."""
    short_tsv = tmp_path / "kallisto.tsv"
    short_tsv.write_text(
        "target_id\tlength\teff_length\test_counts\ttpm\n"
        "ENST00000370263.5\t1200\t1000\t500\t40.0\n"
        "ENST00000370257.3\t1200\t1000\t100\t10.0\n"
    )
    long_tsv = tmp_path / "kinnex_pigeon.tsv"
    # Two full-length Kinnex isoforms assigned to ENST00000370257 sum before blending
    long_tsv.write_text(
        "isoform\tassociated_transcript\tFL_TPM\n"
        "PB.1.1\tENST00000370263.5\t20.0\n"
        "PB.2.1\tENST00000370257.3\t18.0\n"
        "PB.2.2\tENST00000370257.3\t12.0\n"
    )

    short_tbl = load_transcript_tpm(short_tsv, name="kallisto", modality="short_read")
    long_tbl = load_transcript_tpm(long_tsv, name="kinnex", modality="long_read")
    blended = blend_transcript_abundances([short_tbl, long_tbl], weights=[0.5, 0.5])

    assert blended.transcript_tpm["ENST00000370263"] == pytest.approx(30.0)
    assert blended.transcript_tpm["ENST00000370257"] == pytest.approx(20.0)

    pep = "YEFLWGPRAL"
    index = TranscriptIndex.from_records(
        [
            TranscriptRecord("ENST00000370263.5", "MAGEA3", "protein_coding", f"AA{pep}BB"),
            TranscriptRecord("ENST00000370257.3", "MAGEA6", "protein_coding", f"CC{pep}DD"),
        ]
    )
    res, _ = compute_peptide_abundance([pep], index, transcript_tpm=[short_tbl, long_tbl], blend_weights=[0.5, 0.5])
    assert res[pep].peptide_tpm == pytest.approx(50.0)


def test_cli_merge_abundance_blending_translation_and_audit_export(tmp_path):
    """End-to-end CLI test: multi-modal RNA, retained-intron exclusion, translation residuals, and NOMO1 audit."""
    cta_fa = tmp_path / "cta.fa"
    cta_fa.write_text(
        ">cta_1 gene=MAGEA3 cta=true\n"
        "MPLEQRSQHCKYEFLWGPRALVGAQA\n"
        ">cta_2 gene=NOMO1 cta=true\n"
        "MKALFDKLLSVWERTYUIOP\n"
    )
    ref_fa = tmp_path / "ref_tx.fa"
    ref_fa.write_text(
        ">ENSP1 transcript:ENST00000370263.5 gene_symbol:MAGEA3 transcript_biotype:protein_coding\n"
        "MPLEQRSQHCKYEFLWGPRALVGAQA\n"
        ">ENSP2 transcript:ENST00000370257.3 gene_symbol:MAGEA6 transcript_biotype:protein_coding\n"
        "QQQQQQQQQQQYEFLWGPRALZZZZZ\n"
        ">ENSP3 transcript:ENST00000999999.1 gene_symbol:NOMO1 transcript_biotype:protein_coding\n"
        "MKALFDKLLSVWERTYUIOP\n"
    )
    meta_tsv = tmp_path / "tx_meta.tsv"
    meta_tsv.write_text(
        "transcript_id\tgene\tbiotype\n"
        "ENST00000370263.5\tMAGEA3\tprotein_coding\n"
        "ENST00000370264.1\tMAGEA3\tretained_intron\n"
        "ENST00000370257.3\tMAGEA6\tprotein_coding\n"
        "ENST00000999999.1\tNOMO1\tprotein_coding\n"
    )
    short_tsv = tmp_path / "short.tsv"
    short_tsv.write_text(
        "target_id\ttpm\n"
        "ENST00000370263.5\t30.0\n"
        "ENST00000370264.1\t50.0\n"
        "ENST00000370257.3\t20.0\n"
    )
    long_tsv = tmp_path / "long.tsv"
    long_tsv.write_text(
        "associated_transcript\tFL_TPM\n"
        "ENST00000370263.5\t10.0\n"
        "ENST00000370264.1\t50.0\n"
        "ENST00000370257.3\t40.0\n"
    )
    gene_tsv = tmp_path / "genes.tsv"
    gene_tsv.write_text(
        "gene_name\tgene_tpm\n"
        "MAGEA3\t70.0\n"
        "MAGEA6\t30.0\n"
        "NOMO1\t142.7\n"
    )
    te_tsv = tmp_path / "simple_te.tsv"
    te_tsv.write_text(
        "transcript_id\tln_translation_efficiency_residual\tunits\n"
        "ENST00000370263.5\t0.40\tln_compositional_regression_residual\n"
        "ENST00000370257.3\t0.80\tln_compositional_regression_residual\n"
        "ENST00000999999.1\t0.20\tln_compositional_regression_residual\n"
    )

    out_dir = tmp_path / "bundle"
    assert main([
        "merge",
        "--sample-id", "COLO829",
        "--isovar", str(cta_fa),
        "--preset", "all-tsa",
        "--min-peptide-length", "10",
        "--max-peptide-length", "10",
        "--transcript-index-fasta", str(ref_fa),
        "--transcript-metadata-tsv", str(meta_tsv),
        "--transcript-tpm", f"short:{short_tsv}:0.5",
        "--transcript-tpm", f"long:{long_tsv}:0.5",
        "--gene-tpm", str(gene_tsv),
        "--translation-efficiency-table", str(te_tsv),
        "--translation-efficiency-alpha", "0.5",
        "--no-zip",
        "--output-dir", str(out_dir),
    ]) == 0

    rows = {r["peptide"]: r for r in csv.DictReader((out_dir / "COLO829_clean_peptides.tsv").open(), delimiter="\t")}
    # Blended MAGEA3 coding = 0.5*(30+10)=20, MAGEA6 coding = 0.5*(20+40)=30 -> peptide_tpm = 50
    # Bulk tpm across MAGEA3 (70) + MAGEA6 (30) = 100 -> coding_isoform_frac = 0.50
    shared_row = rows["YEFLWGPRAL"]
    assert float(shared_row["peptide_tpm"]) == pytest.approx(50.0)
    assert float(shared_row["tpm"]) == pytest.approx(100.0)
    assert float(shared_row["coding_isoform_frac"]) == pytest.approx(0.50)
    assert int(shared_row["n_encoding_genes"]) == 2
    assert int(shared_row["n_encoding_txs"]) == 2
    expected_rel_synth = 20.0 * math.exp(0.5 * 0.40) + 30.0 * math.exp(0.5 * 0.80)
    assert float(shared_row["relative_protein_synthesis_rate"]) == pytest.approx(expected_rel_synth, rel=1e-4)

    # NOMO1 triggered tx_release_mismatch with gene_tpm fallback AND explicit audit ledger entry
    nomo_row = rows["ALFDKLLSVW"]
    assert float(nomo_row["peptide_tpm"]) == pytest.approx(142.7)
    assert "tx_release_mismatch" in nomo_row["abundance_flags"]

    audit_path = out_dir / "audit" / "COLO829_abundance_audit.tsv"
    assert audit_path.is_file()
    audit_rows = list(csv.DictReader(audit_path.open(), delimiter="\t"))
    assert any(r["peptide"] == "ALFDKLLSVW" and r["flag"] == "tx_release_mismatch" for r in audit_rows)

    # Mutually exclusive CLI flags and MRL rejection
    with pytest.raises(ValueError, match="not both"):
        main([
            "merge",
            "--sample-id", "S1",
            "--isovar", str(cta_fa),
            "--translation-efficiency-table", str(te_tsv),
            "--translation-rate-table", str(te_tsv),
            "--output-dir", str(tmp_path / "bad_both"),
        ])

    mrl_tsv = tmp_path / "mrl.tsv"
    mrl_tsv.write_text("transcript_id\tlinear_mean_ribosome_load\nENST00000370263.5\t4.5\n")
    with pytest.raises(ValueError, match="Mean Ribosome Load"):
        load_translation_efficiency_table(mrl_tsv)
    assert load_gene_tpm(gene_tsv)["NOMO1"] == pytest.approx(142.7)


def test_orfdata_085_self_describing_table_schema_and_unavailable_reason(tmp_path):
    """Self-describing orfdata 0.85.x schema (units + mean_predicted_te + ensembl_release) loads cleanly."""
    orfdata_tsv = tmp_path / "orfdata_simple_te.tsv"
    orfdata_tsv.write_text(
        "species\tassembly\tensembl_release\ttranscript_id\ttranscript_version\tunits\tmean_predicted_te\tunavailable_reason\n"
        "human\tGRCh38\t115\tENST00000370263\t5\tcompositional_regression_residual\t0.347\t\n"
        "human\tGRCh38\t115\tENST00000370257\t3\tcompositional_regression_residual\tNaN\tmissing_5utr\n"
    )
    loaded = load_translation_efficiency_table(orfdata_tsv)
    assert loaded.units == LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS
    assert loaded.ensembl_release == 115
    assert loaded.values["ENST00000370263"] == pytest.approx(0.347)
    assert loaded.values["ENST00000370257"] is None
    assert loaded.unavailable_reasons["ENST00000370257"] == "missing_5utr"
    assert loaded.transcript_versions["ENST00000370263"] == "5"


def test_abundance_multi_release_precedence_nan_strings_and_blending_audit():
    """Regressions (#44): multi-release first-seen precedence, NaN strings, NaN blend weight renorm, and audit accuracy."""
    # 1. Newer release (first-seen) is never overwritten by older release record
    idx = TranscriptIndex.from_records([
        TranscriptRecord("ENST00000100001.5", "NEWGENE", "protein_coding", "MMMAALAEAATLGGG", ensembl_release=115),
        TranscriptRecord("ENST00000100001.2", "OLDGENE", "nonsense_mediated_decay", "", is_coding=False, ensembl_release=107),
    ])
    assert idx.transcripts["ENST00000100001"].gene == "NEWGENE"
    assert idx.transcripts["ENST00000100001"].is_coding is True
    assert "OLDGENE" not in idx.transcripts_by_gene

    # 2. NaN string values in units/gene columns never crash or pollute gene maps
    class _MiniDF:
        def __init__(self, rows: list[dict]):
            self.columns = list(rows[0].keys())
            self._rows = rows

        def to_dict(self, orient: str = "records") -> list[dict]:
            assert orient == "records"
            return list(self._rows)

    loaded_te = load_translation_efficiency_table(
        _MiniDF([
            {"transcript_id": "ENST00000100001", "ln_translation_efficiency_residual": 0.5, "units": "ln_compositional_regression_residual"},
            {"transcript_id": "ENST00000100002", "ln_translation_efficiency_residual": float("nan"), "units": float("nan")},
        ])
    )
    assert loaded_te.units == LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS
    gmap = load_gene_tpm(_MiniDF([{"gene_name": float("nan"), "gene_tpm": 5.0}, {"gene_name": "TP53", "gene_tpm": 12.0}]))
    assert list(gmap.keys()) == ["TP53"]

    # 3. Blending with explicit None/NaN modality re-normalizes weights instead of treating NaN as 0.0
    t1 = load_transcript_tpm({"ENST00000100001": 100.0}, name="m1")
    t2 = load_transcript_tpm({"ENST00000100001": float("nan")}, name="m2")
    blended = blend_transcript_abundances([t1, t2], weights=[0.5, 0.5])
    assert blended.transcript_tpm["ENST00000100001"] == pytest.approx(100.0)

    # 4. Unmeasured NaN transcript TPM does NOT falsely trigger tx_release_mismatch
    res_unm, audit_unm = compute_peptide_abundance(
        ["AALAEAATL"],
        idx,
        transcript_tpm=t2,
        gene_tpm={"NEWGENE": 50.0},
    )
    assert audit_unm == []
    assert math.isnan(res_unm["AALAEAATL"].peptide_tpm)

    # 5. DNA-only mode uses consistent arithmetic mean across log2 and ln scales
    idx2 = TranscriptIndex.from_records([
        TranscriptRecord("ENST00000100001", "G1", "protein_coding", "MMMAALAEAATLGGG"),
        TranscriptRecord("ENST00000100002", "G1", "protein_coding", "PPPAALAEAATLQQQ"),
    ])
    te_log2 = load_translation_efficiency_table(
        {"ENST00000100001": 0.0, "ENST00000100002": 2.0}, units=LOG2_TRANSLATION_EFFICIENCY_UNITS
    )
    te_ln = load_translation_efficiency_table(
        {"ENST00000100001": 0.0, "ENST00000100002": math.log(4.0)}, units=LN_TRANSLATION_EFFICIENCY_UNITS
    )
    r_log2, _ = compute_peptide_abundance(["AALAEAATL"], idx2, translation_table=te_log2)
    r_ln, _ = compute_peptide_abundance(["AALAEAATL"], idx2, translation_table=te_ln)
    assert r_log2["AALAEAATL"].translation_multiplier == pytest.approx(r_ln["AALAEAATL"].translation_multiplier)
    assert r_log2["AALAEAATL"].translation_multiplier == pytest.approx(2.5)

