"""Antigen taxonomy and granular inclusion/exclusion filtering for TSA merging.

Supports both coarse biological groups (``mutant``, ``cta``, ``viral``, ``erv``)
and fine-grained antigen classes (e.g. ``missense_snv``, ``cis_mnv_phased``,
``frameshift``, ``gene_fusion``, ``novel_splice``, ``mitochondrial``,
``noncanonical_orf``, ``cta``, ``viral``, ``erv``).
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from enum import Enum
from typing import Iterable


class AntigenGroup(str, Enum):
    """Coarse biological antigen category."""

    MUTANT = "mutant"
    CTA = "cta"
    VIRAL = "viral"
    ERV = "erv"
    OTHER = "other"


class AntigenClass(str, Enum):
    """Fine-grained antigen class preserving mutant and non-mutant granularity."""

    # Mutant / somatic-altered classes
    MISSENSE_SNV = "missense_snv"
    CIS_MNV_PHASED = "cis_mnv_phased"
    INFRAME_INDEL = "inframe_indel"
    FRAMESHIFT = "frameshift"
    GENE_FUSION = "gene_fusion"
    NOVEL_SPLICE = "novel_splice"
    MITOCHONDRIAL = "mitochondrial"
    NONCANONICAL_ORF = "noncanonical_orf"

    # Non-mutant / expression-restricted or foreign TSA classes
    CTA = "cta"
    CTA_ALT_ISOFORM = "cta_alt_isoform"
    VIRAL = "viral"
    ERV = "erv"

    OTHER = "other"

    @property
    def group(self) -> AntigenGroup:
        return _CLASS_TO_GROUP[self]

    @property
    def display_name(self) -> str:
        return _CLASS_DISPLAY[self]

    @property
    def is_mutant(self) -> bool:
        return self.group is AntigenGroup.MUTANT

    @property
    def subtract_canonical_wt_peptides(self) -> bool:
        """Whether canonical human WT peptides should be subtracted during peptide extraction.

        True for mutant, viral, ERV, and non-canonical ORF classes; False for
        canonical self-CTA proteins (whose therapeutic specificity comes from
        tissue-restricted expression rather than sequence divergence).
        """
        return self is not AntigenClass.CTA


_CLASS_TO_GROUP: dict[AntigenClass, AntigenGroup] = {
    AntigenClass.MISSENSE_SNV: AntigenGroup.MUTANT,
    AntigenClass.CIS_MNV_PHASED: AntigenGroup.MUTANT,
    AntigenClass.INFRAME_INDEL: AntigenGroup.MUTANT,
    AntigenClass.FRAMESHIFT: AntigenGroup.MUTANT,
    AntigenClass.GENE_FUSION: AntigenGroup.MUTANT,
    AntigenClass.NOVEL_SPLICE: AntigenGroup.MUTANT,
    AntigenClass.MITOCHONDRIAL: AntigenGroup.MUTANT,
    AntigenClass.NONCANONICAL_ORF: AntigenGroup.MUTANT,
    AntigenClass.CTA: AntigenGroup.CTA,
    AntigenClass.CTA_ALT_ISOFORM: AntigenGroup.CTA,
    AntigenClass.VIRAL: AntigenGroup.VIRAL,
    AntigenClass.ERV: AntigenGroup.ERV,
    AntigenClass.OTHER: AntigenGroup.OTHER,
}

_CLASS_DISPLAY: dict[AntigenClass, str] = {
    AntigenClass.MISSENSE_SNV: "Canonical Missense SNV",
    AntigenClass.CIS_MNV_PHASED: "Cis MNV / Phased Sub",
    AntigenClass.INFRAME_INDEL: "In-Frame Indel / Dup / Ins",
    AntigenClass.FRAMESHIFT: "Frameshift / Splice-FS",
    AntigenClass.GENE_FUSION: "Gene Fusion / Chimeric",
    AntigenClass.NOVEL_SPLICE: "Novel Mutant Splice",
    AntigenClass.MITOCHONDRIAL: "Mitochondrial (Table 2)",
    AntigenClass.NONCANONICAL_ORF: "Non-Canonical / Novel ORF",
    AntigenClass.CTA: "Cancer-Testis Antigen (CTA)",
    AntigenClass.CTA_ALT_ISOFORM: "CTA Alternative Isoform",
    AntigenClass.VIRAL: "Viral Antigen",
    AntigenClass.ERV: "Endogenous Retrovirus (ERV)",
    AntigenClass.OTHER: "Other TSA",
}

# Priority order when multiple pipelines contribute different class labels to one merged protein
CLASS_PRIORITY: dict[AntigenClass, int] = {
    AntigenClass.GENE_FUSION: 0,
    AntigenClass.VIRAL: 1,
    AntigenClass.ERV: 2,
    AntigenClass.MITOCHONDRIAL: 3,
    AntigenClass.FRAMESHIFT: 4,
    AntigenClass.CIS_MNV_PHASED: 5,
    AntigenClass.INFRAME_INDEL: 6,
    AntigenClass.NOVEL_SPLICE: 7,
    AntigenClass.NONCANONICAL_ORF: 8,
    AntigenClass.CTA_ALT_ISOFORM: 9,
    AntigenClass.CTA: 10,
    AntigenClass.MISSENSE_SNV: 11,
    AntigenClass.OTHER: 12,
}

_ALIASES: dict[str, AntigenClass] = {
    "snv": AntigenClass.MISSENSE_SNV,
    "missense": AntigenClass.MISSENSE_SNV,
    "canonical_missense_snv": AntigenClass.MISSENSE_SNV,
    "canonical missense snv": AntigenClass.MISSENSE_SNV,
    "mnv": AntigenClass.CIS_MNV_PHASED,
    "cis_mnv": AntigenClass.CIS_MNV_PHASED,
    "cis mnv / phased sub": AntigenClass.CIS_MNV_PHASED,
    "indel": AntigenClass.INFRAME_INDEL,
    "inframe_del": AntigenClass.INFRAME_INDEL,
    "inframe_ins": AntigenClass.INFRAME_INDEL,
    "in-frame indel / dup / ins": AntigenClass.INFRAME_INDEL,
    "fs": AntigenClass.FRAMESHIFT,
    "frameshift / splice-fs": AntigenClass.FRAMESHIFT,
    "fusion": AntigenClass.GENE_FUSION,
    "inframe_fusion": AntigenClass.GENE_FUSION,
    "frameshift_fusion": AntigenClass.GENE_FUSION,
    "gene fusion / chimeric": AntigenClass.GENE_FUSION,
    "splice": AntigenClass.NOVEL_SPLICE,
    "novel mutant splice": AntigenClass.NOVEL_SPLICE,
    "mt": AntigenClass.MITOCHONDRIAL,
    "mitochondrial (table 2)": AntigenClass.MITOCHONDRIAL,
    "ncorf": AntigenClass.NONCANONICAL_ORF,
    "uorf": AntigenClass.NONCANONICAL_ORF,
    "dorf": AntigenClass.NONCANONICAL_ORF,
    "lncorf": AntigenClass.NONCANONICAL_ORF,
    "intorf": AntigenClass.NONCANONICAL_ORF,
    "non-canonical / novel orf": AntigenClass.NONCANONICAL_ORF,
    "cancer-testis antigen (cta)": AntigenClass.CTA,
    "cta_self": AntigenClass.CTA,
    "self_antigen": AntigenClass.CTA,
    "cta_isoform": AntigenClass.CTA_ALT_ISOFORM,
    "cta alternative isoform": AntigenClass.CTA_ALT_ISOFORM,
    "virus": AntigenClass.VIRAL,
    "viral antigen": AntigenClass.VIRAL,
    "herv": AntigenClass.ERV,
    "te": AntigenClass.ERV,
    "endogenous retrovirus (erv)": AntigenClass.ERV,
}

PRESETS: dict[str, tuple[AntigenClass, ...]] = {
    "all-tsa": tuple(AntigenClass),
    "mutant-only": tuple(c for c in AntigenClass if c.group is AntigenGroup.MUTANT),
    "canonical-mutant": (
        AntigenClass.MISSENSE_SNV,
        AntigenClass.CIS_MNV_PHASED,
        AntigenClass.INFRAME_INDEL,
        AntigenClass.FRAMESHIFT,
        AntigenClass.GENE_FUSION,
    ),
    "mutant-plus-viral": tuple(
        c for c in AntigenClass if c.group in (AntigenGroup.MUTANT, AntigenGroup.VIRAL)
    ),
    "mutant-plus-cta-viral": tuple(
        c for c in AntigenClass if c.group in (AntigenGroup.MUTANT, AntigenGroup.CTA, AntigenGroup.VIRAL)
    ),
    "non-mutant-only": tuple(
        c for c in AntigenClass if c.group in (AntigenGroup.CTA, AntigenGroup.VIRAL, AntigenGroup.ERV)
    ),
}


def parse_antigen_class(raw: str | AntigenClass) -> AntigenClass:
    """Normalize a string label from any upstream pipeline into an AntigenClass."""
    if isinstance(raw, AntigenClass):
        return raw
    cleaned = raw.strip().lower()
    for member in AntigenClass:
        if cleaned == member.value:
            return member
    if cleaned in _ALIASES:
        return _ALIASES[cleaned]
    if "fusion" in cleaned or "chimeric" in cleaned:
        return AntigenClass.GENE_FUSION
    if re.search(r"(?:^|[^a-z])(?:h?erv[a-z0-9-]*|retro(?:virus|viral|element|transposon)[a-z0-9-]*)(?:[^a-z]|$)", cleaned):
        return AntigenClass.ERV
    if "viral" in cleaned or "virus" in cleaned:
        return AntigenClass.VIRAL
    if "cta" in cleaned or "cancer-testis" in cleaned or "cancer_testis" in cleaned:
        return AntigenClass.CTA_ALT_ISOFORM if "isoform" in cleaned or "alt" in cleaned else AntigenClass.CTA
    if "mito" in cleaned or "chrm" in cleaned or cleaned.startswith("mt-"):
        return AntigenClass.MITOCHONDRIAL
    if "frameshift" in cleaned or "fs" == cleaned:
        return AntigenClass.FRAMESHIFT
    if "splice" in cleaned:
        return AntigenClass.NOVEL_SPLICE
    if "mnv" in cleaned or "phased" in cleaned:
        return AntigenClass.CIS_MNV_PHASED
    if "indel" in cleaned or "inframe" in cleaned or "in-frame" in cleaned:
        return AntigenClass.INFRAME_INDEL
    if "orf" in cleaned or "non-canonical" in cleaned or "noncanonical" in cleaned:
        return AntigenClass.NONCANONICAL_ORF
    if "snv" in cleaned or "missense" in cleaned:
        return AntigenClass.MISSENSE_SNV
    return AntigenClass.OTHER


def parse_antigen_group(raw: str | AntigenGroup) -> AntigenGroup:
    if isinstance(raw, AntigenGroup):
        return raw
    cleaned = raw.strip().lower()
    for member in AntigenGroup:
        if cleaned == member.value:
            return member
    raise ValueError(f"Unknown antigen group {raw!r}; expected one of {[g.value for g in AntigenGroup]}")


def pick_primary_class(classes: Iterable[AntigenClass]) -> AntigenClass:
    items = list(classes)
    if not items:
        return AntigenClass.OTHER
    return min(items, key=lambda c: CLASS_PRIORITY.get(c, 99))


@dataclass(frozen=True)
class AntigenFilter:
    """Granular antigen-class selector supporting presets, groups, and explicit classes.

    Evaluation order:
    1. Start from ``preset`` (defaults to ``all-tsa`` if no include rules are set).
    2. If ``include_groups`` or ``include_classes`` is provided, restrict to their union.
    3. Subtract ``exclude_groups`` and ``exclude_classes``.
    """

    allowed_classes: frozenset[AntigenClass]

    @classmethod
    def build(
        cls,
        *,
        preset: str | None = None,
        include_groups: Iterable[str | AntigenGroup] | None = None,
        include_classes: Iterable[str | AntigenClass] | None = None,
        exclude_groups: Iterable[str | AntigenGroup] | None = None,
        exclude_classes: Iterable[str | AntigenClass] | None = None,
    ) -> "AntigenFilter":
        if preset is not None:
            if preset not in PRESETS:
                raise ValueError(f"Unknown preset {preset!r}; choose from {sorted(PRESETS)}")
            allowed = set(PRESETS[preset])
        elif include_groups is None and include_classes is None:
            allowed = set(AntigenClass)
        else:
            allowed = set()

        if include_groups is not None:
            groups = {parse_antigen_group(g) for g in include_groups}
            allowed.update(c for c in AntigenClass if c.group in groups)
        if include_classes is not None:
            allowed.update(parse_antigen_class(c) for c in include_classes)

        if exclude_groups is not None:
            ex_groups = {parse_antigen_group(g) for g in exclude_groups}
            allowed = {c for c in allowed if c.group not in ex_groups}
        if exclude_classes is not None:
            ex_classes = {parse_antigen_class(c) for c in exclude_classes}
            allowed -= ex_classes

        return cls(frozenset(allowed))

    def accepts(self, antigen_class: AntigenClass) -> bool:
        return antigen_class in self.allowed_classes
