"""Empirical-Bayes DIA immunopeptidomics false-positive posterior predictor.

Estimates the calibrated posterior probability ``P(FP | x)`` that an MS-reported
HLA-I peptide identification is a false positive using MS-independent biological
evidence combined with an intensity- and stability-dependent MS prior:

.. math::

    \\mathrm{logit}\\,P(\\mathrm{FP} \\mid \\mathbf{x}, I, s)
        = \\mathrm{logit}\\,\\pi(I, s)
        + \\log \\frac{p(\\mathbf{x} \\mid \\mathrm{FP})}{p(\\mathbf{x} \\mid \\mathrm{TP})}

where:
  - ``x`` comprises source-gene RNA abundance (TPM) and active-HLA binding/presentation
    percentile ranks (MHCflurry presentation %Rank and optional NetMHCpan BA %Rank),
    normalized across patient HLA counts ``K`` via the exact Šidák transformation
    ``r_eff = 100 * (1 - (1 - r_min / 100) ** K)``.
  - The biological log-Bayes-factor surface is trained via Positive-Unlabeled /
    Empirical-Bayes density-ratio modeling (40,000 length-matched canonical human
    proteome background peptides vs. out-of-fold EM-refined high-confidence MS anchor
    ligands) and exported as compact monotonic lookup grids so inference requires only
    the Python standard library.
  - Every scored record preserves full audit attribution (``p_fp``, ``prior_fp``,
    ``log10_bf_bio``, ``log10_bf_rna``, ``log10_bf_mhc``, ``tier``, and diagnostic
    ``reasons``), never silently dropping detections.
"""

from __future__ import annotations

import bisect
import csv
import importlib.resources as importlib_resources
import json
import math
from collections import Counter
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

DEFAULT_MODEL_RESOURCE = "eb_fp_predictor_v1.json"

TIER_HIGH_CONF = "PASS_HIGH_CONF"
TIER_BORDERLINE = "PASS_BORDERLINE"
TIER_SUSPECT = "FLAG_SUSPECT"
TIER_LIKELY_FP = "FLAG_LIKELY_FP"


def sidak_effective_rank(min_rank_pct: float, n_alleles: int) -> float:
    """Convert minimum %Rank across ``n_alleles`` active HLA-I alleles into an
    allele-count-invariant effective %Rank in ``(0, 100]``.

    Under a uniform null per allele, ``r_eff ~ Uniform(0, 100)`` identically
    regardless of patient HLA homozygosity or HLA LOH (e.g. ``K = 3`` vs ``K = 6``).
    """
    r = min(max(float(min_rank_pct), 1e-4), 100.0) / 100.0
    k = max(int(n_alleles), 1)
    r_eff = 100.0 * (1.0 - math.pow(1.0 - r, k))
    return min(max(r_eff, 1e-4), 100.0)


def _interp1d(x: float, xs: list[float], ys: list[float]) -> float:
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    idx = bisect.bisect_right(xs, x) - 1
    x0, x1 = xs[idx], xs[idx + 1]
    t = (x - x0) / (x1 - x0) if x1 > x0 else 0.0
    return ys[idx] + t * (ys[idx + 1] - ys[idx])


def _interp2d(
    x: float,
    y: float,
    xs: list[float],
    ys: list[float],
    z: list[list[float]],
) -> float:
    xc = min(max(x, xs[0]), xs[-1])
    yc = min(max(y, ys[0]), ys[-1])
    ix = min(max(bisect.bisect_right(xs, xc) - 1, 0), len(xs) - 2)
    iy = min(max(bisect.bisect_right(ys, yc) - 1, 0), len(ys) - 2)
    tx = (xc - xs[ix]) / (xs[ix + 1] - xs[ix]) if xs[ix + 1] > xs[ix] else 0.0
    ty = (yc - ys[iy]) / (ys[iy + 1] - ys[iy]) if ys[iy + 1] > ys[iy] else 0.0
    z00 = z[ix][iy]
    z10 = z[ix + 1][iy]
    z01 = z[ix][iy + 1]
    z11 = z[ix + 1][iy + 1]
    return (
        (1.0 - tx) * (1.0 - ty) * z00
        + tx * (1.0 - ty) * z10
        + (1.0 - tx) * ty * z01
        + tx * ty * z11
    )


def _interp3d(
    x: float,
    y: float,
    z: float,
    xs: list[float],
    ys: list[float],
    zs: list[float],
    tensor: list[list[list[float]]],
) -> float:
    xc = min(max(x, xs[0]), xs[-1])
    yc = min(max(y, ys[0]), ys[-1])
    zc = min(max(z, zs[0]), zs[-1])
    ix = min(max(bisect.bisect_right(xs, xc) - 1, 0), len(xs) - 2)
    iy = min(max(bisect.bisect_right(ys, yc) - 1, 0), len(ys) - 2)
    iz = min(max(bisect.bisect_right(zs, zc) - 1, 0), len(zs) - 2)
    tx = (xc - xs[ix]) / (xs[ix + 1] - xs[ix]) if xs[ix + 1] > xs[ix] else 0.0
    ty = (yc - ys[iy]) / (ys[iy + 1] - ys[iy]) if ys[iy + 1] > ys[iy] else 0.0
    tz = (zc - zs[iz]) / (zs[iz + 1] - zs[iz]) if zs[iz + 1] > zs[iz] else 0.0
    c00 = tensor[ix][iy][iz] * (1.0 - tx) + tensor[ix + 1][iy][iz] * tx
    c01 = tensor[ix][iy][iz + 1] * (1.0 - tx) + tensor[ix + 1][iy][iz + 1] * tx
    c10 = tensor[ix][iy + 1][iz] * (1.0 - tx) + tensor[ix + 1][iy + 1][iz] * tx
    c11 = tensor[ix][iy + 1][iz + 1] * (1.0 - tx) + tensor[ix + 1][iy + 1][iz + 1] * tx
    c0 = c00 * (1.0 - ty) + c10 * ty
    c1 = c01 * (1.0 - ty) + c11 * ty
    return c0 * (1.0 - tz) + c1 * tz


def _sigmoid(z: float) -> float:
    zc = min(max(z, -30.0), 30.0)
    return 1.0 / (1.0 + math.exp(-zc))


def _try_float(value: str | None) -> float | None:
    if value is None:
        return None
    cleaned = value.strip()
    if not cleaned or cleaned.lower() in ("nan", "na", "n/a", "none", "#n/a", "#num!", "#value!"):
        return None
    try:
        parsed = float(cleaned)
    except ValueError:
        return None
    return None if math.isnan(parsed) else parsed


@dataclass(frozen=True)
class FPPrediction:
    """Calibrated posterior false-positive prediction with decomposed attribution."""

    p_fp: float
    prior_fp: float
    log10_bf_bio: float
    log10_bf_rna: float
    log10_bf_mhc: float
    tier: str
    reasons: tuple[str, ...]

    @property
    def is_flagged(self) -> bool:
        return self.tier in (TIER_SUSPECT, TIER_LIKELY_FP)

    def to_dict(self) -> dict[str, Any]:
        return {
            "fp_prob": round(self.p_fp, 5),
            "fp_prior": round(self.prior_fp, 5),
            "fp_log10_bf_bio": round(self.log10_bf_bio, 3),
            "fp_log10_bf_rna": round(self.log10_bf_rna, 3),
            "fp_log10_bf_mhc": round(self.log10_bf_mhc, 3),
            "fp_tier": self.tier,
            "fp_reasons": ";".join(self.reasons) if self.reasons else "CLEAN",
        }


class MSFalsePositivePredictor:
    """Zero-dependency Empirical-Bayes false-positive posterior predictor for DIA-MS detections."""

    def __init__(self, artifact: Mapping[str, Any]) -> None:
        self.artifact: dict[str, Any] = dict(artifact)
        self._rna_x: list[float] = list(artifact["rna_logbf_table"]["log10_tpm_plus_001"])
        self._rna_y: list[float] = list(artifact["rna_logbf_table"]["log_bf"])
        self._mf_x: list[float] = list(artifact["mf_only_logbf_table"]["log10_mf_eff"])
        self._mf_y: list[float] = list(artifact["mf_only_logbf_table"]["log_bf"])
        self._g_mf: list[float] = list(artifact["mhc_2d_logbf_grid"]["log10_mf_eff"])
        self._g_ba: list[float] = list(artifact["mhc_2d_logbf_grid"]["log10_ba_eff"])
        self._g_z: list[list[float]] = [list(row) for row in artifact["mhc_2d_logbf_grid"]["log_bf_matrix"]]
        self._j3: Mapping[str, Any] | None = artifact.get("joint_3d_logbf_grid")
        self._j2: Mapping[str, Any] | None = artifact.get("joint_2d_mf_logbf_grid")
        self._priors: Mapping[str, Mapping[str, Any]] = artifact["priors"]

    @property
    def version(self) -> str:
        return str(self.artifact.get("version", "unknown"))

    @classmethod
    def from_json(cls, path: str | Path) -> MSFalsePositivePredictor:
        """Load a serialized Empirical-Bayes model JSON artifact from disk."""
        return cls(json.loads(Path(path).read_text()))

    @classmethod
    def default(cls) -> MSFalsePositivePredictor:
        """Load the default calibrated model bundled inside ``tsamerge.data``."""
        raw = (
            importlib_resources.files("tsamerge.data")
            .joinpath(DEFAULT_MODEL_RESOURCE)
            .read_text(encoding="utf-8")
        )
        return cls(json.loads(raw))

    def score_one(
        self,
        *,
        rna_tpm: float | None,
        mf_rank_pct: float | None,
        ba_rank_pct: float | None = None,
        n_alleles: int = 6,
        intensity: float | None = None,
        stability: str | None = None,
        prior_override: float | None = None,
    ) -> FPPrediction:
        """Compute calibrated ``P(FP)`` and decomposed ``log10`` Bayes factors for one detection.

        Parameters
        ----------
        rna_tpm:
            Source-gene RNA expression (TPM, summed across mapped genes). ``None`` is neutral.
        mf_rank_pct:
            Minimum active-HLA MHCflurry presentation %Rank in ``(0, 100]``. ``None`` is neutral.
        ba_rank_pct:
            Optional minimum active-HLA NetMHCpan BA %Rank in ``(0, 100]``. When omitted,
            uses the calibrated 2D ``(RNA, MHCflurry)`` surface.
        n_alleles:
            Number of expressed/active HLA-I alleles in the sample (e.g. 3 under HLA LOH,
            6 for a fully heterozygous diploid sample).
        intensity:
            Mean DIA-MS peptide intensity used to interpolate the empirical prior ``pi(I)``.
        stability:
            ``None`` / ``"single"`` for single-search mode; ``"shared"`` for detections
            confirmed across paired searches; any other non-empty token (e.g. ``"flipped"``,
            ``"only_dec9"``, ``"only_dec15"``) for discordant paired-search detections.
        prior_override:
            Optional explicit prior FP probability in ``(0, 1)``.
        """
        has_rna = rna_tpm is not None and not math.isnan(rna_tpm)
        has_mf = mf_rank_pct is not None and not math.isnan(mf_rank_pct)
        has_ba = ba_rank_pct is not None and not math.isnan(ba_rank_pct)

        log_bf_rna = 0.0
        x_rna = 0.0
        if has_rna:
            assert rna_tpm is not None
            x_rna = math.log10(max(float(rna_tpm), 0.0) + 0.01)
            log_bf_rna = _interp1d(x_rna, self._rna_x, self._rna_y)

        log_bf_mhc = 0.0
        x_mf = 0.0
        x_ba = 0.0
        if has_mf:
            assert mf_rank_pct is not None
            x_mf = math.log10(sidak_effective_rank(mf_rank_pct, n_alleles))
            if has_ba:
                assert ba_rank_pct is not None
                x_ba = math.log10(sidak_effective_rank(ba_rank_pct, n_alleles))
                log_bf_mhc = _interp2d(x_mf, x_ba, self._g_mf, self._g_ba, self._g_z)
            else:
                log_bf_mhc = _interp1d(x_mf, self._mf_x, self._mf_y)

        if has_rna and has_mf and has_ba and self._j3 is not None:
            log_bf_bio = _interp3d(
                x_rna,
                x_mf,
                x_ba,
                self._j3["log10_tpm"],
                self._j3["log10_mf_eff"],
                self._j3["log10_ba_eff"],
                self._j3["log_bf_tensor"],
            )
        elif has_rna and has_mf and self._j2 is not None:
            log_bf_bio = _interp2d(
                x_rna,
                x_mf,
                self._j2["log10_tpm"],
                self._j2["log10_mf_eff"],
                self._j2["log_bf_matrix"],
            )
        else:
            log_bf_bio = log_bf_rna + log_bf_mhc

        is_flipped = False
        if prior_override is not None:
            prior = min(max(float(prior_override), 1e-4), 0.99)
        else:
            st_norm = "" if stability is None else str(stability).strip().lower()
            if st_norm in ("", "none", "single"):
                mode_key = "single_run"
            elif st_norm in ("shared", "reconfirmed"):
                mode_key = "shared"
            else:
                mode_key = "flipped"
                is_flipped = True
            pspec = self._priors[mode_key]
            l_int = (
                math.log10(max(float(intensity), 1.0))
                if (intensity is not None and not math.isnan(intensity))
                else 2.7
            )
            prior = _interp1d(l_int, pspec["log10_int_knots"], pspec["pi_mono"])
            prior = min(max(prior, 1e-4), 0.99)

        logit_prior = math.log(prior / (1.0 - prior))
        p_fp = _sigmoid(logit_prior + log_bf_bio)

        ln10 = math.log(10.0)
        l10_rna = log_bf_rna / ln10
        l10_mhc = log_bf_mhc / ln10
        l10_bio = log_bf_bio / ln10

        if p_fp >= 0.60:
            tier = TIER_LIKELY_FP
        elif p_fp >= 0.25:
            tier = TIER_SUSPECT
        elif p_fp >= 0.05:
            tier = TIER_BORDERLINE
        else:
            tier = TIER_HIGH_CONF

        reasons: list[str] = []
        if l10_rna >= 0.7:
            reasons.append("LOW_RNA")
        if l10_mhc >= 0.7:
            reasons.append("WEAK_MHC")
        if l10_rna >= 0.7 and l10_mhc <= -0.3:
            reasons.append("0TPM_STRONG_BINDER_CONTAM_OR_ISOFORM")
        if is_flipped and intensity is not None and not math.isnan(intensity) and intensity >= 1500.0:
            reasons.append("BRIGHT_FLIPPED")
        elif is_flipped:
            reasons.append("DIM_FLIPPED")

        return FPPrediction(
            p_fp=p_fp,
            prior_fp=prior,
            log10_bf_bio=l10_bio,
            log10_bf_rna=l10_rna,
            log10_bf_mhc=l10_mhc,
            tier=tier,
            reasons=tuple(reasons),
        )

    def score_table(
        self,
        input_path: str | Path,
        output_path: str | Path,
        *,
        n_alleles: int = 6,
        mode: str = "single",
        tpm_col: str = "rna_tpm_sum",
        mf_col: str = "mf_presentation_pct",
        ba_col: str = "nm_rank_ba_pct",
        intensity_col: str = "ref_intensity",
        status_col: str = "status",
        prior_override: float | None = None,
    ) -> dict[str, Any]:
        """Score every row in a TSV/CSV detection table and write an audit-complete output TSV.

        All input rows are preserved verbatim with ``fp_*`` audit columns appended.
        """
        in_p = Path(input_path)
        out_p = Path(output_path)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        in_delim = "," if in_p.suffix.lower() == ".csv" else "\t"

        tier_counts: Counter[str] = Counter()
        reason_counts: Counter[str] = Counter()
        total = 0
        flagged = 0

        with in_p.open(newline="") as fh_in:
            reader = csv.DictReader(fh_in, delimiter=in_delim)
            if reader.fieldnames is None:
                raise ValueError(f"Empty input table: {in_p}")
            fp_cols = [
                "fp_prob",
                "fp_prior",
                "fp_log10_bf_bio",
                "fp_log10_bf_rna",
                "fp_log10_bf_mhc",
                "fp_tier",
                "fp_reasons",
            ]
            out_fields = list(reader.fieldnames) + [c for c in fp_cols if c not in reader.fieldnames]
            with out_p.open("w", newline="") as fh_out:
                writer = csv.DictWriter(fh_out, fieldnames=out_fields, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                for row in reader:
                    total += 1
                    pred = self.score_one(
                        rna_tpm=_try_float(row.get(tpm_col)),
                        mf_rank_pct=_try_float(row.get(mf_col)),
                        ba_rank_pct=_try_float(row.get(ba_col)),
                        n_alleles=n_alleles,
                        intensity=_try_float(row.get(intensity_col)),
                        stability=row.get(status_col) if mode == "paired" else None,
                        prior_override=prior_override,
                    )
                    tier_counts[pred.tier] += 1
                    if pred.is_flagged:
                        flagged += 1
                    for rsn in pred.reasons:
                        reason_counts[rsn] += 1
                    d = pred.to_dict()
                    for k, v in d.items():
                        row[k] = str(v)
                    writer.writerow(row)

        return {
            "model_version": self.version,
            "mode": mode,
            "n_alleles": n_alleles,
            "total_rows": total,
            "flagged_rows": flagged,
            "tier_counts": dict(sorted(tier_counts.items())),
            "reason_counts": dict(sorted(reason_counts.items())),
        }
