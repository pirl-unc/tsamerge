"""Tests for the Empirical-Bayes DIA immunopeptidomics false-positive posterior predictor."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import pytest

from tsamerge import FPPrediction, MSFalsePositivePredictor, sidak_effective_rank
from tsamerge.cli import main as cli_main
from tsamerge.ms_fp import TIER_HIGH_CONF, TIER_LIKELY_FP, TIER_SUSPECT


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
    assert sidak_effective_rank(120.0, 6) == pytest.approx(100.0)


def test_default_model_loads_and_validates_monotone_behavior() -> None:
    pred = MSFalsePositivePredictor.default()
    assert pred.version == "1.0.0"

    # 1. Higher RNA TPM -> monotonically lower or equal P(FP) at fixed MHC & intensity
    tpms = [0.0, 0.1, 1.0, 10.0, 100.0, 500.0]
    p_by_tpm = [
        pred.score_one(rna_tpm=t, mf_rank_pct=1.0, ba_rank_pct=1.5, n_alleles=3, intensity=500.0).p_fp
        for t in tpms
    ]
    for a, b in zip(p_by_tpm, p_by_tpm[1:]):
        assert a >= b - 1e-6
    assert p_by_tpm[0] > p_by_tpm[-1]

    # 2. Worse MHCflurry %Rank -> monotonically higher or equal P(FP)
    mfs = [0.01, 0.1, 0.5, 2.0, 10.0, 30.0]
    p_by_mf = [
        pred.score_one(rna_tpm=20.0, mf_rank_pct=m, ba_rank_pct=1.0, n_alleles=3, intensity=500.0).p_fp
        for m in mfs
    ]
    for a, b in zip(p_by_mf, p_by_mf[1:]):
        assert b >= a - 1e-6
    assert p_by_mf[-1] > p_by_mf[0]

    # 3. Worse NetMHCpan BA %Rank -> monotonically higher or equal P(FP)
    bas = [0.01, 0.1, 0.5, 2.0, 10.0, 30.0]
    p_by_ba = [
        pred.score_one(rna_tpm=20.0, mf_rank_pct=1.0, ba_rank_pct=b, n_alleles=3, intensity=500.0).p_fp
        for b in bas
    ]
    for a, b in zip(p_by_ba, p_by_ba[1:]):
        assert b >= a - 1e-6
    assert p_by_ba[-1] > p_by_ba[0]


def test_dim_real_vs_bright_fp_prior_crossover() -> None:
    pred = MSFalsePositivePredictor.default()
    # Shared & single-search priors decrease with higher intensity
    sh_dim = pred.score_one(rna_tpm=20.0, mf_rank_pct=0.2, ba_rank_pct=0.2, n_alleles=3, intensity=80.0, stability="shared")
    sh_bri = pred.score_one(rna_tpm=20.0, mf_rank_pct=0.2, ba_rank_pct=0.2, n_alleles=3, intensity=8000.0, stability="shared")
    assert sh_dim.prior_fp > sh_bri.prior_fp

    # Flipped priors INCREASE sharply with higher intensity (the Dim-Real vs Bright-FP crossover!)
    fl_dim = pred.score_one(rna_tpm=20.0, mf_rank_pct=0.2, ba_rank_pct=0.2, n_alleles=3, intensity=80.0, stability="flipped")
    fl_bri = pred.score_one(rna_tpm=20.0, mf_rank_pct=0.2, ba_rank_pct=0.2, n_alleles=3, intensity=8000.0, stability="flipped")
    assert fl_bri.prior_fp > fl_dim.prior_fp * 3.0


def test_biological_benchmark_somatic_vs_purged_cta_ghosts() -> None:
    pred = MSFalsePositivePredictor.default()

    # Confirmed somatic neoantigens (single-run mode) must all score PASS_HIGH_CONF (<5%)
    somatic_cases = [
        # (rna_tpm, mf_pct, ba_pct, n_alleles, intensity)
        (252.9, 0.020, 1.093, 3, 7755.0),  # COLO829 CDKN2A 12-mer FS
        (19.76, 0.022, 0.017, 5, 7771.0),  # HCC1395 STK3 SV-FS
        (27.95, 0.763, 0.068, 5, 11006.0),  # HCC1395 RING1 SNV
        (24.47, 0.297, 4.029, 5, 126.0),   # HCC1395 GALK2 SNV
    ]
    for tpm, mf, ba, k, inten in somatic_cases:
        res = pred.score_one(rna_tpm=tpm, mf_rank_pct=mf, ba_rank_pct=ba, n_alleles=k, intensity=inten)
        assert isinstance(res, FPPrediction)
        assert res.tier == TIER_HIGH_CONF
        assert res.p_fp < 0.02
        assert not res.is_flagged

    # Purged 0-TPM Dec-9 CTA ghosts must be flagged with informative diagnostic reasons
    spem3 = pred.score_one(rna_tpm=0.0, mf_rank_pct=23.1, ba_rank_pct=5.79, n_alleles=3, intensity=441.0, stability="only_dec9")
    assert spem3.tier == TIER_LIKELY_FP
    assert spem3.is_flagged
    assert "LOW_RNA" in spem3.reasons
    assert "WEAK_MHC" in spem3.reasons

    tcp11x1 = pred.score_one(rna_tpm=0.0, mf_rank_pct=0.44, ba_rank_pct=1.03, n_alleles=5, intensity=9455.0, stability="only_dec9")
    assert tcp11x1.tier == TIER_LIKELY_FP
    assert "LOW_RNA" in tcp11x1.reasons
    assert "BRIGHT_FLIPPED" in tcp11x1.reasons

    # 0-TPM strong binder contaminant/ghost emits specific contaminant diagnostic reason
    prdm9 = pred.score_one(rna_tpm=0.02, mf_rank_pct=0.20, ba_rank_pct=0.15, n_alleles=5, intensity=9891.0, stability="only_dec9")
    assert prdm9.tier == TIER_SUSPECT
    assert "0TPM_STRONG_BINDER_CONTAM_OR_ISOFORM" in prdm9.reasons


def test_missing_modality_graceful_fallbacks() -> None:
    pred = MSFalsePositivePredictor.default()
    # Omitting NetMHCpan BA uses 2D (RNA x MF) grid cleanly
    no_ba = pred.score_one(rna_tpm=0.0, mf_rank_pct=18.0, ba_rank_pct=None, n_alleles=3, intensity=500.0)
    assert no_ba.p_fp > 0.40
    assert no_ba.log10_bf_rna > 0.7
    assert no_ba.log10_bf_mhc > 0.7

    # Omitting RNA falls back cleanly to MHC-only (neutral RNA = 0.0)
    no_rna = pred.score_one(rna_tpm=None, mf_rank_pct=0.05, ba_rank_pct=0.05, n_alleles=3, intensity=2000.0)
    assert no_rna.log10_bf_rna == pytest.approx(0.0)
    assert no_rna.log10_bf_mhc < -1.0
    assert no_rna.tier == TIER_HIGH_CONF

    # Omitting all biological covariates returns the prior cleanly
    neutral = pred.score_one(rna_tpm=None, mf_rank_pct=None, ba_rank_pct=None, n_alleles=3, prior_override=0.12)
    assert math.isclose(neutral.p_fp, 0.12, rel_tol=1e-5)
    assert neutral.log10_bf_bio == pytest.approx(0.0)


def test_cli_score_ms_fp_audit_trail(tmp_path: Path) -> None:
    in_tsv = tmp_path / "ms_input.tsv"
    out_tsv = tmp_path / "ms_scored.tsv"
    sum_json = tmp_path / "summary.json"

    rows = [
        {"peptide": "AELLLLHGGAQL", "rna_tpm_sum": "252.9", "mf_presentation_pct": "0.02", "nm_rank_ba_pct": "1.09", "ref_intensity": "7755", "status": "shared"},
        {"peptide": "GFTQDSGIY", "rna_tpm_sum": "0.0", "mf_presentation_pct": "23.1", "nm_rank_ba_pct": "5.79", "ref_intensity": "441", "status": "only_dec9"},
        {"peptide": "MISSINGBA", "rna_tpm_sum": "50.0", "mf_presentation_pct": "0.05", "nm_rank_ba_pct": "", "ref_intensity": "1200", "status": "shared"},
    ]
    with in_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    rc = cli_main([
        "score-ms-fp",
        "--input", str(in_tsv),
        "--output", str(out_tsv),
        "--n-alleles", "3",
        "--mode", "paired",
        "--summary-json", str(sum_json),
    ])
    assert rc == 0
    assert out_tsv.exists()
    assert sum_json.exists()

    with out_tsv.open(newline="") as fh:
        scored = list(csv.DictReader(fh, delimiter="\t"))
    # Strict audit trail: zero rows dropped
    assert len(scored) == 3
    assert scored[0]["fp_tier"] == TIER_HIGH_CONF
    assert scored[1]["fp_tier"] == TIER_LIKELY_FP
    assert scored[2]["fp_tier"] == TIER_HIGH_CONF
    assert float(scored[1]["fp_prob"]) > 0.85

    summary = json.loads(sum_json.read_text())
    assert summary["total_rows"] == 3
    assert summary["flagged_rows"] == 1
    assert summary["tier_counts"][TIER_LIKELY_FP] == 1
