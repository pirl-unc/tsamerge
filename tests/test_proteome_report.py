"""Tests for proteome-wide prediction report generation, LOH audit, and tryptic QC."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from tsamerge.cli import main as cli_main
from tsamerge.proteome_report import (
    audit_allele_depletion,
    audit_tryptic_contamination,
    compute_auroc,
    compute_average_precision,
    compute_precision_at_k,
    detect_proteome_columns,
    generate_proteome_report,
    mask_loh_alleles,
    required_proteome_columns,
)


def _build_synthetic_proteome_df(*, with_ms: bool = True, inject_tryptic: bool = False) -> pd.DataFrame:
    """Create a realistic compact multi-allele proteome DataFrame with COLO829-like B*08:01 LOH."""
    rng = np.random.default_rng(20261229)
    rows = []
    # Active HLA-A*01:01 (high recovery), Active HLA-B*40:02 (high recovery),
    # Silenced HLA-B*08:01 (near-zero recovery -> LOH!), Active HLA-C*03:04 (moderate recovery)
    allele_specs = [
        ("HLA-A*01:01", 260, 0.25, "S", "Y"),
        ("HLA-B*40:02", 260, 0.28, "E", "L"),
        ("HLA-B*08:01", 260, 0.004, "L", "L"),  # functional LOH (~1.5% of best A/B & sister B!)
        ("HLA-C*03:04", 200, 0.10, "A", "L"),
    ]
    aa = list("ACDEFGHIKLMNPQRSTVWY")
    idx = 0
    for allele, n_peps, base_hit_p, p2_aa, p9_aa in allele_specs:
        for i in range(n_peps):
            idx += 1
            is_strong = i < 80
            nmp_el_pct = float(rng.uniform(0.005, 0.095)) if is_strong else float(rng.uniform(0.2, 4.0))
            mf_pct = float(np.clip(nmp_el_pct * rng.uniform(0.6, 1.5), 0.002, 5.0))
            mp_pct = float(np.clip(nmp_el_pct * rng.uniform(0.5, 1.6), 0.002, 5.0))
            ba_pct = float(np.clip(nmp_el_pct * rng.uniform(0.8, 2.0), 0.005, 8.0))
            # Make ~15% cysteine-containing, with EL models penalizing Cys while BA does not
            has_cys = (i % 7 == 0)
            mid = [aa[int(rng.integers(0, len(aa)))] for _ in range(9)]
            mid[1] = p2_aa
            mid[8] = p9_aa
            if has_cys:
                mid[4] = "C"
                mf_pct = min(5.0, mf_pct * 4.0)
                mp_pct = min(5.0, mp_pct * 5.0)
            else:
                mid = ["A" if ch == "C" else ch for ch in mid]
            pep = "".join(mid)
            tpm = float(rng.uniform(15.0, 120.0)) if (i % 3 != 0) else float(rng.uniform(0.0, 2.0))
            hit = 0
            if with_ms:
                p_hit = base_hit_p if (is_strong and tpm >= 10.0) else (base_hit_p * 0.04)
                if has_cys:
                    p_hit *= 0.15
                hit = int(rng.random() < p_hit)
            rows.append({
                "peptide": pep,
                "n_flank": "AAAAAGGGGGAAAAA",
                "c_flank": "AAAAAGGGGGAAAAA",
                "primary_gene": f"GENE{idx % 40}",
                "primary_gene_id": f"ENSG{idx % 40:011d}",
                "length": 9,
                "peptide_tpm": tpm,
                "simple_te_human": float(rng.normal(0.0, 0.4)),
                "pep_human_nterm_cterm": float(rng.uniform(0.25, 0.95)),
                "is_cta": int(idx % 25 == 0),
                "nmp42_el_pct": nmp_el_pct,
                "nmp42_el_best_allele": allele,
                "nmp42_ba_pct": ba_pct,
                "nmp42_ba_best_allele": allele,
                "mf_flank_pres_pct": mf_pct,
                "mf_flank_best_allele": allele,
                "mhcprime_pct": mp_pct,
                "mhcprime_best_allele": allele,
                "is_ms_biognosys": hit,
            })

    if with_ms and inject_tryptic:
        # Inject 35 full-tryptic plasma carryover peptides (>5% EL non-binders)
        for j in range(35):
            rows.append({
                "peptide": f"GYSFVTTAE{'R' if j % 2 == 0 else 'K'}",
                "n_flank": f"AAAAAAAAAAAAAA{'R' if j % 2 == 0 else 'K'}",
                "c_flank": "AAAAAAAAAAAAAAA",
                "primary_gene": "APOB" if j < 20 else "ALB",
                "primary_gene_id": "ENSG00000084674" if j < 20 else "ENSG00000163631",
                "length": 10,
                "peptide_tpm": 0.5,
                "simple_te_human": 0.0,
                "pep_human_nterm_cterm": 0.3,
                "is_cta": 0,
                "nmp42_el_pct": 25.0,
                "nmp42_el_best_allele": "HLA-A*01:01",
                "nmp42_ba_pct": 35.0,
                "nmp42_ba_best_allele": "HLA-A*01:01",
                "mf_flank_pres_pct": 40.0,
                "mf_flank_best_allele": "HLA-A*01:01",
                "mhcprime_pct": 45.0,
                "mhcprime_best_allele": "HLA-A*01:01",
                "is_ms_biognosys": 1,
            })
    df = pd.DataFrame(rows)
    if not with_ms:
        df = df.drop(columns=["is_ms_biognosys"])
    return df


def test_pure_numpy_auprc_and_auroc_exact_properties() -> None:
    y = np.array([1, 1, 0, 1, 0, 0, 0, 0], dtype=np.int8)
    s = np.array([0.95, 0.80, 0.70, 0.60, 0.50, 0.40, 0.30, 0.20])
    # Exact step AUPRC: (1/1 + 2/2 + 3/4) / 3 = 2.75 / 3
    ap = compute_average_precision(y, s)
    assert ap == pytest.approx(2.75 / 3.0, rel=1e-6)
    # Exact AUROC: 3 positives outrank 5, 5, 4 negatives => 14 / 15
    auc = compute_auroc(y, s)
    assert auc == pytest.approx(14.0 / 15.0, rel=1e-6)
    # Prevalence-matched AUPRC at lower prevalence (0.05 vs raw 0.375) must be strictly lower
    ap_low = compute_average_precision(y, s, target_prevalence=0.05)
    assert 0.0 < ap_low < ap
    assert compute_precision_at_k(y, s, k=4) == pytest.approx(75.0)


def test_audit_allele_depletion_flags_functional_loh_and_masking_preserves_rows() -> None:
    df = _build_synthetic_proteome_df(with_ms=True)
    audit = audit_allele_depletion(
        df,
        allele_col="nmp42_el_best_allele",
        rank_col="nmp42_el_pct",
        ms_col="is_ms_biognosys",
        tpm_col="peptide_tpm",
        cta_col="is_cta",
    )
    by_al = {r.allele: r for r in audit}
    assert by_al["HLA-B*08:01"].flagged_loh is True
    assert by_al["HLA-A*01:01"].flagged_loh is False
    assert by_al["HLA-B*40:02"].flagged_loh is False
    assert by_al["HLA-C*03:04"].flagged_loh is False

    masked = mask_loh_alleles(df, ["HLA-B*08:01"])
    assert len(masked) == len(df)
    b08_orig = df["nmp42_el_best_allele"] == "HLA-B*08:01"
    assert (masked.loc[b08_orig, "nmp42_el_pct"] == 100.0).all()
    assert (masked.loc[b08_orig, "nmp42_el_best_allele"] == "").all()

    # Columnar Parquet projection excludes unrelated extra columns cleanly
    extra_cols = list(df.columns) + ["unused_heavy_blob_col", "unused_transcript_list"]
    pre_schema = detect_proteome_columns(extra_cols)
    needed = required_proteome_columns(pre_schema, available_columns=extra_cols)
    assert "peptide" in needed and "nmp42_el_pct" in needed
    assert "unused_heavy_blob_col" not in needed
    assert "unused_transcript_list" not in needed

    # In-place masking modifies the supplied DataFrame without changing row count
    df_copy = df.copy()
    masked_in = mask_loh_alleles(df_copy, ["HLA-B*08:01"], inplace=True)
    assert masked_in is df_copy
    assert (df_copy.loc[b08_orig, "nmp42_el_pct"] == 100.0).all()


def test_audit_tryptic_contamination_detects_carryover_and_clean_runs() -> None:
    df_clean = _build_synthetic_proteome_df(with_ms=True, inject_tryptic=False)
    qc_clean = audit_tryptic_contamination(
        df_clean,
        peptide_col="peptide",
        n_flank_col="n_flank",
        rank_col="nmp42_el_pct",
        ms_col="is_ms_biognosys",
        gene_col="primary_gene",
        cta_col="is_cta",
    )
    assert qc_clean.flagged_tryptic_carryover is False

    df_dirty = _build_synthetic_proteome_df(with_ms=True, inject_tryptic=True)
    qc_dirty = audit_tryptic_contamination(
        df_dirty,
        peptide_col="peptide",
        n_flank_col="n_flank",
        rank_col="nmp42_el_pct",
        ms_col="is_ms_biognosys",
        gene_col="primary_gene",
        cta_col="is_cta",
    )
    assert qc_dirty.flagged_tryptic_carryover is True
    assert qc_dirty.full_tryptic_pct >= 90.0
    assert "APOB" in qc_dirty.top_nonbinder_genes


def test_generate_proteome_report_ms_validated_and_prediction_only(tmp_path: Path) -> None:
    df_ms = _build_synthetic_proteome_df(with_ms=True, inject_tryptic=True)
    pq_ms = tmp_path / "COLO829_sample.parquet"
    df_ms.to_parquet(pq_ms, index=False)

    out_ms = tmp_path / "report_ms"
    res = generate_proteome_report(pq_ms, out_ms, sample_id="COLO829-Test", top_k=50, dpi=120)
    assert res.mode == "ms_validated"
    assert "HLA-B*08:01" in res.flagged_loh_alleles
    assert res.tryptic_qc is not None and res.tryptic_qc.flagged_tryptic_carryover is True
    assert res.pdf_path.exists() and res.pdf_path.stat().st_size > 5_000
    assert res.summary_json_path.exists()
    parsed = json.loads(res.summary_json_path.read_text())
    assert parsed["flagged_loh_alleles"] == ["HLA-B*08:01"]
    assert len(res.figure_paths) >= 5
    for fpath in res.figure_paths.values():
        assert fpath.exists() and fpath.stat().st_size > 2_000
    # Explicit Cysteine Rescue should lift Cys top-5% ratio above Open-Source Default
    metrics_by_name = {m.name: m for m in res.predictor_metrics}
    os_m = metrics_by_name["Open-Source Default (MHCflurry x MHCPrime)"]
    cys_m = metrics_by_name["Explicit Cysteine Rescue (50/50 NetMHCpan BA)"]
    assert cys_m.cys_top5_ratio is not None and os_m.cys_top5_ratio is not None
    assert cys_m.cys_top5_ratio >= os_m.cys_top5_ratio

    # CLI prediction-only mode smoke test
    df_pred = _build_synthetic_proteome_df(with_ms=False)
    pq_pred = tmp_path / "pred_only.parquet"
    df_pred.to_parquet(pq_pred, index=False)
    out_pred = tmp_path / "report_pred"
    rc = cli_main([
        "proteome-report",
        "--input", str(pq_pred),
        "--output-dir", str(out_pred),
        "--sample-id", "PredOnly-Test",
        "--dpi", "120",
    ])
    assert rc == 0
    assert (out_pred / "proteome_report.pdf").exists()
    assert (out_pred / "proteome_report_summary.json").exists()
    assert len(list((out_pred / "figures").glob("*.png"))) >= 4
