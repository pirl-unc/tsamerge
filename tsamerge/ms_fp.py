"""Experimental DIA-MS plausibility scoring for review of reported HLA-I peptides.

The bundled model compares ligands from COLO829 and HCC1395 with 40,000
length-matched proteome peptides. Its negative examples do not establish the
distribution of incorrect MS identifications. Keep the scores on a log scale
and report missing evidence separately. No row is accepted or excluded here.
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

SCORED = "SCORED"
PARTIAL = "PARTIAL_EVIDENCE"
INSUFFICIENT = "INSUFFICIENT_EVIDENCE"
_MISSING = {"", "nan", "na", "n/a", "none", "null", "#n/a", "#num!", "#value!"}
_STABILITY = {
    "single": "single_run", "shared": "shared", "reconfirmed": "shared",
    "flipped": "flipped", "only_dec9": "flipped", "only_dec15": "flipped",
}


def sidak_effective_rank(min_rank_pct: float, n_alleles: int) -> float:
    """Šidák transform used by the fitted grids, assuming independent allele ranks."""
    if not 0 <= min_rank_pct <= 100 or n_alleles < 1:
        raise ValueError("Expected a percentile in [0, 100] and a positive allele count")
    r = max(float(min_rank_pct), 1e-4) / 100.0
    return max(1e-4, 100.0 * (1.0 - (1.0 - r) ** n_alleles))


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


def _number(value: str | None) -> float | None:
    if value is None or value.strip().lower() in _MISSING:
        return None
    try:
        return float(value)
    except ValueError:
        return math.nan  # keep parse failures distinct from absent values


def _validate_options(n_alleles: int, prior_override: float | None) -> None:
    if not isinstance(n_alleles, int) or n_alleles < 1:
        raise ValueError("n_alleles must be a positive integer")
    if prior_override is not None and not 0 < prior_override < 1:
        raise ValueError("prior_override must be strictly between zero and one")


@dataclass(frozen=True)
class MSPlausibilityScore:
    """Positive scores favor the observed ligand distribution over background."""

    model_version: str
    n_alleles: int
    status: str
    reasons: tuple[str, ...]
    log10_support: float | None = None
    log10_rna: float | None = None
    log10_mhc: float | None = None
    log10_prior_odds: float | None = None
    prior_source: str = ""

    @property
    def adjusted_support(self) -> float | None:
        if self.log10_support is None or self.log10_prior_odds is None:
            return None
        return self.log10_support + self.log10_prior_odds

    def to_dict(self) -> dict[str, Any]:
        def fmt(value: float | None) -> str:
            return "" if value is None else f"{value:.6f}"

        return {
            "ms_model_version": self.model_version,
            "ms_n_alleles": self.n_alleles,
            "ms_evidence_status": self.status,
            "ms_evidence_reasons": ";".join(self.reasons),
            "ms_log10_support": fmt(self.log10_support),
            "ms_log10_rna": fmt(self.log10_rna),
            "ms_log10_mhc": fmt(self.log10_mhc),
            "ms_prior_source": self.prior_source,
            "ms_log10_prior_odds": fmt(self.log10_prior_odds),
            "ms_log10_adjusted_support": fmt(self.adjusted_support),
        }


class MSPlausibilityScorer:
    """Opt-in empirical Bayes scores for comparing rows with similar evidence."""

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
    def from_json(cls, path: str | Path) -> MSPlausibilityScorer:
        """Load a serialized Empirical-Bayes model JSON artifact from disk."""
        return cls(json.loads(Path(path).read_text()))

    @classmethod
    def default(cls) -> MSPlausibilityScorer:
        """Load the experimental model bundled inside ``tsamerge.data``."""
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
    ) -> MSPlausibilityScore:
        """Score available RNA and presentation evidence, with optional MS context.

        BA rank is usable only alongside MHCflurry. Intensity and search status
        alone never yield a score. A supplied background fraction overrides the
        intensity prior. A blank or unknown paired status disables that prior.
        """
        _validate_options(n_alleles, prior_override)
        reasons: list[str] = []

        def usable(value: float | None, label: str, *, rank: bool = False) -> bool:
            if value is None:
                reasons.append(f"MISSING_{label}")
            elif not math.isfinite(value) or value < 0 or (rank and value > 100):
                reasons.append(f"INVALID_{label}")
            else:
                return True
            return False

        has_rna = usable(rna_tpm, "RNA")
        has_mf = usable(mf_rank_pct, "MF", rank=True)
        has_ba = usable(ba_rank_pct, "BA", rank=True)
        has_intensity = usable(intensity, "INTENSITY")
        if intensity == 0:
            reasons.append("ZERO_INTENSITY")
            has_intensity = False
        if has_ba and not has_mf:
            reasons.append("BA_REQUIRES_MF")
        token = "single" if stability is None else stability.strip().lower()
        mode = _STABILITY.get(token)
        if mode is None:
            reasons.append("INVALID_STATUS" if token else "MISSING_STATUS")
        if not (has_rna or has_mf):
            return MSPlausibilityScore(self.version, n_alleles, INSUFFICIENT, tuple(reasons))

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

        prior = prior_override
        source = ""
        if prior is not None:
            source = "override"
        elif has_intensity and mode is not None:
            assert intensity is not None
            pspec = self._priors[mode]
            prior = _interp1d(
                math.log10(max(intensity, 1.0)), pspec["log10_int_knots"], pspec["pi_mono"]
            )
            source = mode

        scale = -1.0 / math.log(10.0)  # artifact stores ln(background / ligand)
        if has_rna and log_bf_rna * scale <= -0.7:
            reasons.append("LOW_RNA")
        if has_mf and log_bf_mhc * scale <= -0.7:
            reasons.append("WEAK_MHC")
        return MSPlausibilityScore(
            model_version=self.version,
            n_alleles=n_alleles,
            status=SCORED if has_rna and has_mf and prior is not None else PARTIAL,
            reasons=tuple(reasons),
            log10_support=log_bf_bio * scale,
            log10_rna=log_bf_rna * scale if has_rna else None,
            log10_mhc=log_bf_mhc * scale if has_mf else None,
            log10_prior_odds=math.log10(1 - prior) - math.log10(prior) if prior is not None else None,
            prior_source=source,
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
        """Append experimental evidence columns to a copy of every source row."""
        _validate_options(n_alleles, prior_override)
        if mode not in ("single", "paired"):
            raise ValueError("mode must be single or paired")
        in_p, out_p = Path(input_path), Path(output_path)
        if in_p.resolve() == out_p.resolve() or (out_p.exists() and in_p.samefile(out_p)):
            raise ValueError("Use a separate output path to preserve the input table")
        status_counts: Counter[str] = Counter()
        reason_counts: Counter[str] = Counter()
        cols = list(MSPlausibilityScore(self.version, n_alleles, INSUFFICIENT, ()).to_dict())
        with in_p.open(newline="", encoding="utf-8-sig") as fh_in:
            reader = csv.DictReader(fh_in, delimiter="," if in_p.suffix.lower() == ".csv" else "\t")
            fields = reader.fieldnames
            if not fields:
                raise ValueError(f"Empty input table: {in_p}")
            if len(fields) != len(set(fields)) or set(fields).intersection(cols):
                raise ValueError("Duplicate input or pre-existing MS evidence columns")
            out_p.parent.mkdir(parents=True, exist_ok=True)
            with out_p.open("w", newline="", encoding="utf-8") as fh_out:
                writer = csv.DictWriter(fh_out, fieldnames=[*fields, *cols], delimiter="\t", lineterminator="\n")
                writer.writeheader()
                for row in reader:
                    status = (row.get(status_col) or "").strip().lower()
                    # Paired mode must not silently use a single-search prior.
                    if mode == "paired" and status == "single":
                        status = "invalid"
                    pred = self.score_one(
                        rna_tpm=_number(row.get(tpm_col)),
                        mf_rank_pct=_number(row.get(mf_col)),
                        ba_rank_pct=_number(row.get(ba_col)),
                        n_alleles=n_alleles,
                        intensity=_number(row.get(intensity_col)),
                        stability=status if mode == "paired" else None,
                        prior_override=prior_override,
                    )
                    status_counts[pred.status] += 1
                    reason_counts.update(pred.reasons)
                    writer.writerow({**row, **pred.to_dict()})
        return {
            "experimental": True,
            "interpretation": "Uncalibrated log10 support for review only. All input rows are retained.",
            "model_version": self.version,
            "mode": mode,
            "n_alleles": n_alleles,
            "prior_override": prior_override,
            "total_rows": sum(status_counts.values()),
            "status_counts": dict(sorted(status_counts.items())),
            "reason_counts": dict(sorted(reason_counts.items())),
        }
