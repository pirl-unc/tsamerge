"""Tests for the experimental MS plausibility scorer."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import pytest

from tsamerge import MSPlausibilityScore, MSPlausibilityScorer, sidak_effective_rank
from tsamerge.cli import main as cli_main
from tsamerge.ms_fp import INSUFFICIENT, PARTIAL, SCORED


def test_sidak_effective_rank_properties() -> None:
    assert sidak_effective_rank(2.0, 1) == pytest.approx(2.0, rel=1e-6)
    # 3 alleles vs 5 alleles: same min %Rank has strictly larger effective rank with more alleles
    r3 = sidak_effective_rank(2.0, 3)
    r5 = sidak_effective_rank(2.0, 5)
    assert r3 == pytest.approx(100.0 * (1.0 - 0.98**3), rel=1e-6)
    assert r5 == pytest.approx(100.0 * (1.0 - 0.98**5), rel=1e-6)
    assert r5 > r3 > 2.0
    # Extreme clipping remains bounded inside (0, 100]
    assert 0.0 < sidak_effective_rank(0.0, 6) < 0.01
    with pytest.raises(ValueError):
        sidak_effective_rank(120.0, 6)


def test_default_model_loads_and_validates_monotone_behavior() -> None:
    pred = MSPlausibilityScorer.default()
    assert pred.version == "1.0.0"

    # 1. Higher RNA TPM -> monotonically higher or equal support at fixed MHC & intensity
    tpms = [0.0, 0.1, 1.0, 10.0, 100.0, 500.0]
    p_by_tpm = [
        pred.score_one(rna_tpm=t, mf_rank_pct=1.0, ba_rank_pct=1.5, n_alleles=3, intensity=500.0).log10_support
        for t in tpms
    ]
    for a, b in zip(p_by_tpm, p_by_tpm[1:]):
        assert a <= b + 1e-6
    assert p_by_tpm[0] < p_by_tpm[-1]

    # 2. Worse MHCflurry %Rank -> monotonically lower or equal support
    mfs = [0.01, 0.1, 0.5, 2.0, 10.0, 30.0]
    p_by_mf = [
        pred.score_one(rna_tpm=20.0, mf_rank_pct=m, ba_rank_pct=1.0, n_alleles=3, intensity=500.0).log10_support
        for m in mfs
    ]
    for a, b in zip(p_by_mf, p_by_mf[1:]):
        assert b <= a + 1e-6
    assert p_by_mf[-1] < p_by_mf[0]

    # 3. Worse NetMHCpan BA %Rank -> monotonically lower or equal support
    bas = [0.01, 0.1, 0.5, 2.0, 10.0, 30.0]
    p_by_ba = [
        pred.score_one(rna_tpm=20.0, mf_rank_pct=1.0, ba_rank_pct=b, n_alleles=3, intensity=500.0).log10_support
        for b in bas
    ]
    for a, b in zip(p_by_ba, p_by_ba[1:]):
        assert b <= a + 1e-6
    assert p_by_ba[-1] < p_by_ba[0]


def test_stability_adjustment_leaves_biological_evidence_unchanged() -> None:
    scorer = MSPlausibilityScorer.default()

    def score(mode: str, intensity: float) -> MSPlausibilityScore:
        return scorer.score_one(rna_tpm=20, mf_rank_pct=0.2, intensity=intensity, stability=mode)

    for mode in ("single", "shared", "flipped"):
        dim, bright = score(mode, 80), score(mode, 8000)
        assert dim.log10_support == bright.log10_support
        assert (bright.adjusted_support > dim.adjusted_support) == (mode != "flipped")
        assert "MISSING_BA" in dim.reasons
        assert dim.status == SCORED


def test_reference_values_and_diagnostic_reasons() -> None:
    # Regression against the frozen lookup tables, not a calibration test.
    scorer = MSPlausibilityScorer.default()
    strong = scorer.score_one(
        rna_tpm=252.9, mf_rank_pct=0.02, ba_rank_pct=1.093, n_alleles=3, intensity=7755,
    )
    assert strong.log10_support == pytest.approx(1.8340853)
    assert strong.adjusted_support == pytest.approx(4.0960799)
    weak = scorer.score_one(
        rna_tpm=0, mf_rank_pct=23.1, ba_rank_pct=5.79, n_alleles=3, intensity=441, stability="only_dec9",
    )
    assert weak.log10_support == pytest.approx(-2.1031448)
    assert weak.reasons == ("LOW_RNA", "WEAK_MHC")
    assert weak.prior_source == "flipped"


@pytest.mark.parametrize("context", [{}, {"intensity": 500}, {"ba_rank_pct": 1}, {"prior_override": 0.01}])
def test_no_biological_evidence_never_scores(context) -> None:
    result = MSPlausibilityScorer.default().score_one(rna_tpm=None, mf_rank_pct=None, **context)
    assert result.status == INSUFFICIENT
    assert result.log10_support is result.adjusted_support is result.log10_prior_odds is None
    assert {"MISSING_RNA", "MISSING_MF"} <= set(result.reasons)
    if "ba_rank_pct" in context:
        assert "BA_REQUIRES_MF" in result.reasons


def test_partial_inputs_and_invalid_values_are_explicit() -> None:
    scorer = MSPlausibilityScorer.default()
    rna = scorer.score_one(rna_tpm=0, mf_rank_pct=None, intensity=math.inf)
    assert rna.status == PARTIAL
    assert rna.log10_rna == rna.log10_support < 0
    assert rna.log10_mhc is rna.adjusted_support is None
    assert "INVALID_INTENSITY" in rna.reasons
    mhc = scorer.score_one(rna_tpm=None, mf_rank_pct=0.05, ba_rank_pct=0.05, intensity=2000)
    assert mhc.status == PARTIAL
    assert mhc.log10_mhc == mhc.log10_support > 1
    assert mhc.log10_rna is None
    invalid = scorer.score_one(rna_tpm=-1, mf_rank_pct=101, ba_rank_pct=math.nan, intensity=-3)
    assert invalid.status == INSUFFICIENT
    assert set(invalid.reasons) == {"INVALID_RNA", "INVALID_MF", "INVALID_BA", "INVALID_INTENSITY"}
    both = scorer.score_one(rna_tpm=10, mf_rank_pct=1)
    assert both.status == PARTIAL and both.adjusted_support is None
    prior = scorer.score_one(rna_tpm=10, mf_rank_pct=1, prior_override=0.1)
    assert prior.log10_prior_odds == pytest.approx(math.log10(9))
    assert prior.prior_source == "override"
    for options in ({"prior_override": 0}, {"prior_override": math.nan}, {"n_alleles": 0}):
        with pytest.raises(ValueError):
            scorer.score_one(rna_tpm=1, mf_rank_pct=1, **options)


def test_cli_keeps_every_row_and_qc_field_including_missing_inputs(tmp_path: Path) -> None:
    src = tmp_path / "input.csv"
    out = tmp_path / "scored.tsv"
    summary = tmp_path / "summary.json"
    src.write_text(
        "peptide,qc_status,rna_tpm_sum,mf_presentation_pct,ref_intensity,status\n"
        "P,ambiguous_mapping,12,0.2,123,shared\n"
        "Q,wt_flanking_subpeptide,0,32,456,only_dec15\n"
        "R,confirmed_mutant_exact,NA,,,\n"
        "S,unmapped_custom,bad,inf,10,wrong\n"
        "T,unmapped_custom,3,2,100,typo\n"
        "U,unmapped_custom,3,2,100,\n"
    )
    assert cli_main([
        "score-ms-plausibility", "--input", str(src), "--output", str(out),
        "--n-alleles", "3", "--mode", "paired", "--summary-json", str(summary),
    ]) == 0
    with src.open() as f:
        original = list(csv.DictReader(f))
    with out.open() as f:
        scored = list(csv.DictReader(f, delimiter="\t"))
    assert [{k: row[k] for k in original[0]} for row in scored] == original
    assert "fp_prob" not in scored[0] and "fp_tier" not in scored[0]
    assert scored[0]["ms_n_alleles"] == "3"
    assert scored[1]["ms_prior_source"] == "flipped"
    assert scored[2]["ms_log10_support"] == scored[3]["ms_log10_support"] == ""
    assert "INVALID_RNA" in scored[3]["ms_evidence_reasons"]
    assert "INVALID_STATUS" in scored[4]["ms_evidence_reasons"]
    assert "MISSING_STATUS" in scored[5]["ms_evidence_reasons"]
    assert scored[4]["ms_log10_adjusted_support"] == scored[5]["ms_log10_adjusted_support"] == ""
    report = json.loads(summary.read_text())
    assert report["experimental"] is True
    assert report["total_rows"] == 6
    assert report["status_counts"] == {SCORED: 2, PARTIAL: 2, INSUFFICIENT: 2}


def test_preserves_input_on_collisions_and_handles_absent_columns(tmp_path: Path) -> None:
    src = tmp_path / "input.tsv"
    out = tmp_path / "output.tsv"
    src.write_text("peptide\nX\nY\n")
    scorer = MSPlausibilityScorer.default()
    assert scorer.score_table(src, out)["status_counts"] == {INSUFFICIENT: 2}
    for input_path, output_path in ((src, src), (out, src)):
        with pytest.raises(ValueError):
            scorer.score_table(input_path, output_path)
    with pytest.raises(ValueError):
        cli_main(["score-ms-plausibility", "--input", str(src), "--output", str(out),
                  "--summary-json", str(src)])
    assert src.read_text() == "peptide\nX\nY\n"
