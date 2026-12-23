"""Optional per-sample PDF summary report generator (powered by ReportLab).

Produces a compact, self-contained vector PDF summarizing:
- Data & tools used (input pipelines, input files, reference Ensembl releases,
  germline inputs, HLA alleles, MHC predictors, and selection rules)
- Per-pipeline record accounting (raw loaded, exact/substring/alt-isoform
  resolutions, excluded too-short / class-filtered, final clean proteins &
  passing peptides, and pipeline-unique peptides)
- Antigen class breakdown and peptide length distribution (native vector charts)
- Cross-pipeline intersection buckets
- Audit & QC ledger summary (flagged artifacts, too-short sequences, canonical
  WT subtractions, and personalized germline self-proteome hits)
- Top-ranked candidate peptides preview with ``wt_lower_mut_UPPER`` marking
"""

from __future__ import annotations

import importlib
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from xml.sax.saxutils import escape

from .models import MergeResult, PeptideRecord
from .runs import (
    EVIDENCE_TIER_DNA_ONLY,
    EVIDENCE_TIER_PATIENT_RNA,
    EVIDENCE_TIER_REFERENCE_RNA,
    RunRegistry,
)

DEFAULT_DNA_ONLY_PIPELINES: frozenset[str] = frozenset({"Topiary", "nf-core/epitopeprediction"})


def _short_pipe_label(name: str, max_len: int = 10) -> str:
    if name == "nf-core/epitopeprediction":
        return "nf-core"
    if len(name) <= max_len:
        return name
    return name[: max_len - 1] + "."


def _import_reportlab() -> tuple[Any, ...]:
    try:
        barcharts = importlib.import_module("reportlab.graphics.charts.barcharts")
        shapes = importlib.import_module("reportlab.graphics.shapes")
        colors = importlib.import_module("reportlab.lib.colors")
        pagesizes = importlib.import_module("reportlab.lib.pagesizes")
        styles = importlib.import_module("reportlab.lib.styles")
        units = importlib.import_module("reportlab.lib.units")
        platypus = importlib.import_module("reportlab.platypus")
    except ImportError as exc:
        raise ImportError(
            "reportlab is required for PDF report generation. "
            "Install with `pip install 'tsamerge[report]'`."
        ) from exc
    return (
        barcharts.HorizontalBarChart,
        barcharts.VerticalBarChart,
        shapes.Drawing,
        shapes.String,
        colors,
        pagesizes.letter,
        styles.ParagraphStyle,
        styles.getSampleStyleSheet,
        units.inch,
        platypus.KeepTogether,
        platypus.Paragraph,
        platypus.SimpleDocTemplate,
        platypus.Spacer,
        platypus.Table,
        platypus.TableStyle,
    )


def _best_peptide_rank_key(pr: PeptideRecord) -> tuple[float, float, int, str]:
    """Deterministic ranking key for top-peptide preview (best MHC rank first)."""
    best_rank = float("inf")
    best_secondary = float("inf")
    for k, v in pr.scores.items():
        if v is None or isinstance(v, bool):
            continue
        kl = k.lower()
        try:
            fv = float(v)
        except (TypeError, ValueError):
            continue
        if kl.endswith(("_el_pr", "_ba_pr", "_pres_pr", "_el_pr_no_flank", "_ba_pr_no_flank", "_pres_pr_no_flank")):
            if fv < best_rank:
                best_secondary = best_rank
                best_rank = fv
            elif fv < best_secondary:
                best_secondary = fv
    return (best_rank, best_secondary, -len(pr.pipelines), pr.peptide)


def _format_best_score_summary(pr: PeptideRecord) -> str:
    parts: list[str] = []
    for k in sorted(pr.scores.keys()):
        if not pr.scores[k]:
            continue
        if k.endswith("_best_allele"):
            prefix = k[: -len("_best_allele")]
            sfx = ""
        elif k.endswith("_best_allele_no_flank"):
            prefix = k[: -len("_best_allele_no_flank")]
            sfx = "_no_flank"
        else:
            continue
        allele = str(pr.scores[k])
        rank = pr.scores.get(f"{prefix}_el_pr{sfx}")
        ba_rank = pr.scores.get(f"{prefix}_ba_pr{sfx}")
        ba_allele = pr.scores.get(f"{prefix}_best_ba_allele{sfx}") or allele
        pres = pr.scores.get(f"{prefix}_pres_pr{sfx}")
        label = f"{prefix}{sfx}"
        if rank is not None and ba_rank is not None:
            if ba_allele != allele:
                parts.append(f"{label}: EL {float(rank):.2f}% ({allele}) / BA {float(ba_rank):.2f}% ({ba_allele})")
            else:
                parts.append(f"{label}: EL {float(rank):.2f}% / BA {float(ba_rank):.2f}% ({allele})")
        elif rank is not None:
            parts.append(f"{label}: {float(rank):.2f}% ({allele})")
        elif pres is not None:
            parts.append(f"{label}: {float(pres):.2f}% ({allele})")
    return "; ".join(parts) if parts else "unscored"


def _make_horizontal_bar_chart(
    title: str,
    labels: list[str],
    values: list[int],
    *,
    Drawing: Any,
    HorizontalBarChart: Any,
    String: Any,
    colors: Any,
    width: float = 490,
    bar_color: Any = None,
) -> Any:
    """Create a crisp native vector horizontal bar chart Drawing."""
    n = max(1, len(labels))
    chart_h = max(72, min(210, 18 * n + 20))
    drawing = Drawing(width, chart_h + 24)
    drawing.add(
        String(
            0,
            chart_h + 10,
            title,
            fontName="Helvetica-Bold",
            fontSize=9,
            fillColor=colors.HexColor("#1e293b"),
        )
    )
    chart = HorizontalBarChart()
    chart.x = 135
    chart.y = 14
    chart.height = chart_h - 18
    chart.width = width - 165
    # Reverse so largest/first item appears at the top
    chart.data = [list(reversed(values))]
    chart.categoryAxis.categoryNames = list(reversed(labels))
    chart.categoryAxis.labels.fontName = "Helvetica"
    chart.categoryAxis.labels.fontSize = 7.5
    chart.categoryAxis.labels.dx = -4
    chart.valueAxis.valueMin = 0
    max_val = max(values) if values else 1
    chart.valueAxis.valueMax = max(1, int(max_val * 1.15) + 1)
    chart.valueAxis.labels.fontName = "Helvetica"
    chart.valueAxis.labels.fontSize = 7
    chart.bars[0].fillColor = bar_color or colors.HexColor("#0f766e")
    chart.bars[0].strokeColor = None
    chart.barLabelFormat = "%d"
    chart.barLabels.nudge = 8
    chart.barLabels.fontName = "Helvetica"
    chart.barLabels.fontSize = 7
    drawing.add(chart)
    return drawing


def _make_length_bar_chart(
    len_counts: dict[int, int],
    *,
    Drawing: Any,
    VerticalBarChart: Any,
    String: Any,
    colors: Any,
    width: float = 490,
) -> Any:
    lengths = sorted(len_counts.keys())
    values = [len_counts[k] for k in lengths]
    drawing = Drawing(width, 130)
    drawing.add(
        String(
            0,
            116,
            "Passing Peptide Length Distribution (aa)",
            fontName="Helvetica-Bold",
            fontSize=9,
            fillColor=colors.HexColor("#1e293b"),
        )
    )
    chart = VerticalBarChart()
    chart.x = 34
    chart.y = 20
    chart.height = 86
    chart.width = width - 54
    chart.data = [values]
    chart.categoryAxis.categoryNames = [f"{k}-mer" for k in lengths]
    chart.categoryAxis.labels.fontName = "Helvetica"
    chart.categoryAxis.labels.fontSize = 7.5
    chart.valueAxis.valueMin = 0
    max_val = max(values) if values else 1
    chart.valueAxis.valueMax = max(1, int(max_val * 1.18) + 1)
    chart.valueAxis.labels.fontName = "Helvetica"
    chart.valueAxis.labels.fontSize = 7
    chart.bars[0].fillColor = colors.HexColor("#2563eb")
    chart.bars[0].strokeColor = None
    chart.barLabelFormat = "%d"
    chart.barLabels.nudge = 6
    chart.barLabels.fontName = "Helvetica"
    chart.barLabels.fontSize = 7
    drawing.add(chart)
    return drawing


def generate_sample_pdf_report(
    result: MergeResult,
    output_path: str | Path,
    *,
    title: str | None = None,
    top_peptides: int = 20,
) -> Path:
    """Generate a per-sample PDF summary report for a ``MergeResult``.

    Parameters
    ----------
    result : MergeResult
        Completed merge/alignment/scoring result for one sample.
    output_path : str or Path
        Destination ``.pdf`` path (parent directories created automatically).
    title : str, optional
        Custom report heading (defaults to ``"<sample> TSA Harmonization Report"``).
    top_peptides : int
        Maximum number of top-ranked candidate peptides shown in the preview
        table (default: ``20``).
    """
    from . import __version__

    (
        HorizontalBarChart,
        VerticalBarChart,
        Drawing,
        String,
        colors,
        letter,
        ParagraphStyle,
        getSampleStyleSheet,
        inch,
        KeepTogether,
        Paragraph,
        SimpleDocTemplate,
        Spacer,
        Table,
        TableStyle,
    ) = _import_reportlab()

    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    sample = result.sample_id
    clean_prots = result.clean_proteins
    flagged_prots = result.flagged_proteins
    peptides = result.peptides
    meta = result.metadata or {}

    # Styles
    base_styles = getSampleStyleSheet()
    navy = colors.HexColor("#0f172a")
    slate = colors.HexColor("#475569")
    teal = colors.HexColor("#0f766e")
    light_bg = colors.HexColor("#f8fafc")
    header_bg = colors.HexColor("#1e293b")
    border_col = colors.HexColor("#cbd5e1")

    title_style = ParagraphStyle(
        "TSATitle",
        parent=base_styles["Heading1"],
        fontName="Helvetica-Bold",
        fontSize=16,
        leading=20,
        textColor=navy,
        spaceAfter=2,
    )
    subtitle_style = ParagraphStyle(
        "TSASubtitle",
        parent=base_styles["Normal"],
        fontName="Helvetica",
        fontSize=8.5,
        leading=11,
        textColor=slate,
        spaceAfter=10,
    )
    h2_style = ParagraphStyle(
        "TSAH2",
        parent=base_styles["Heading2"],
        fontName="Helvetica-Bold",
        fontSize=11,
        leading=14,
        textColor=teal,
        spaceBefore=10,
        spaceAfter=5,
    )
    body_style = ParagraphStyle(
        "TSABody",
        parent=base_styles["Normal"],
        fontName="Helvetica",
        fontSize=8.2,
        leading=11,
        textColor=navy,
        spaceAfter=4,
    )
    cell_style = ParagraphStyle(
        "TSACell",
        parent=base_styles["Normal"],
        fontName="Helvetica",
        fontSize=7.4,
        leading=9.2,
        textColor=navy,
    )
    mono_cell = ParagraphStyle(
        "TSAMonoCell",
        parent=cell_style,
        fontName="Courier",
        fontSize=7.0,
        leading=8.8,
    )
    hdr_cell = ParagraphStyle(
        "TSAHdrCell",
        parent=cell_style,
        fontName="Helvetica-Bold",
        fontSize=7.4,
        textColor=colors.white,
    )

    def _p(text: str, style: Any = cell_style) -> Any:
        return Paragraph(escape(str(text)), style)

    def _styled_table(
        rows: list[list[Any]],
        col_widths: list[float] | None = None,
        *,
        align_right_cols: set[int] | None = None,
    ) -> Any:
        tbl = Table(rows, colWidths=col_widths, repeatRows=1)
        cmds: list[Any] = [
            ("BACKGROUND", (0, 0), (-1, 0), header_bg),
            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
            ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
            ("FONTSIZE", (0, 0), (-1, -1), 7.4),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, light_bg]),
            ("GRID", (0, 0), (-1, -1), 0.35, border_col),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 4),
            ("RIGHTPADDING", (0, 0), (-1, -1), 4),
            ("TOPPADDING", (0, 0), (-1, -1), 3),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
        ]
        for col_idx in align_right_cols or set():
            cmds.append(("ALIGN", (col_idx, 0), (col_idx, -1), "RIGHT"))
        tbl.setStyle(TableStyle(cmds))
        return tbl

    # Collect per-pipeline statistics across provenance, exclusions, proteins, and peptides
    raw_by_pipe: Counter[str] = Counter()
    canon_by_pipe: Counter[str] = Counter()
    sub_by_pipe: Counter[str] = Counter()
    iso_by_pipe: Counter[str] = Counter()
    short_by_pipe: Counter[str] = Counter()
    filt_by_pipe: Counter[str] = Counter()
    seen_prov_source: set[tuple[str, str, str]] = set()
    for e in result.provenance:
        key = (e.pipeline, e.source_id, e.resolution)
        if e.resolution == "excluded_too_short":
            short_by_pipe[e.pipeline] += 1
            raw_by_pipe[e.pipeline] += 1
        elif e.resolution in ("canonical", "exact_duplicate_of"):
            canon_by_pipe[e.pipeline] += 1
            raw_by_pipe[e.pipeline] += 1
        elif e.resolution == "substring_of":
            if key not in seen_prov_source:
                sub_by_pipe[e.pipeline] += 1
                raw_by_pipe[e.pipeline] += 1
                seen_prov_source.add(key)
        elif e.resolution == "alt_isoform_same_peptides":
            if key not in seen_prov_source:
                iso_by_pipe[e.pipeline] += 1
                raw_by_pipe[e.pipeline] += 1
                seen_prov_source.add(key)
    for r in result.excluded_by_filter:
        filt_by_pipe[r.pipeline] += 1
        raw_by_pipe[r.pipeline] += 1

    prots_by_pipe: Counter[str] = Counter()
    for prot in clean_prots:
        for pl in prot.pipelines:
            prots_by_pipe[pl] += 1

    peps_by_pipe: Counter[str] = Counter()
    pep_sets_by_pipe: dict[str, set[str]] = defaultdict(set)
    uniq_peps_by_pipe: Counter[str] = Counter()
    uniq_records_by_pipe: dict[str, list[PeptideRecord]] = defaultdict(list)
    germ_by_pipe: Counter[str] = Counter()
    combo_counts: Counter[str] = Counter()
    for pr in peptides:
        pset = sorted(set(pr.pipelines))
        combo_counts[", ".join(pset)] += 1
        for pl in pset:
            peps_by_pipe[pl] += 1
            pep_sets_by_pipe[pl].add(pr.peptide)
            if pr.in_germline_self:
                germ_by_pipe[pl] += 1
        if len(pset) == 1:
            uniq_peps_by_pipe[pset[0]] += 1
            uniq_records_by_pipe[pset[0]].append(pr)

    all_pipelines = sorted(
        set(raw_by_pipe) | set(prots_by_pipe) | set(peps_by_pipe),
        key=lambda p: (-peps_by_pipe[p], -prots_by_pipe[p], p),
    )

    n_8_11 = sum(1 for p in peptides if p.length <= 11)
    n_12_15 = sum(1 for p in peptides if p.length >= 12)
    n_germ = sum(1 for p in peptides if p.in_germline_self)
    n_wt_marked = sum(1 for p in peptides if p.in_canonical_wt)

    # Build Platypus story
    story: list[Any] = []
    heading = title or f"{sample} — Multi-Pipeline TSA Harmonization Report"
    ts_str = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    story.append(Paragraph(escape(heading), title_style))
    story.append(
        Paragraph(
            escape(
                f"Sample: {sample}  |  Generated by tsamerge v{__version__}  |  {ts_str}"
            ),
            subtitle_style,
        )
    )

    # 1. Executive Summary KPI Table
    kpi_rows = [
        [
            _p("Clean Proteins", hdr_cell),
            _p("Passing Peptides", hdr_cell),
            _p("8–11 / 12–15mers", hdr_cell),
            _p("Pipelines", hdr_cell),
            _p("Germline Marked", hdr_cell),
            _p("Audit Exclusions", hdr_cell),
        ],
        [
            _p(f"{len(clean_prots):,}"),
            _p(f"{len(peptides):,}"),
            _p(f"{n_8_11:,} / {n_12_15:,}"),
            _p(f"{len(all_pipelines)}"),
            _p(f"{n_germ:,}"),
            _p(
                f"{len(flagged_prots)} flagged, {len(result.excluded_too_short)} too-short, "
                f"{len(result.excluded_by_filter)} class-filt"
            ),
        ],
    ]
    story.append(_styled_table(kpi_rows, col_widths=[68, 72, 86, 54, 78, 146]))
    story.append(Spacer(1, 8))

    # 2. Data Used, Tools Used & Configuration
    story.append(Paragraph("1. Data, Tools &amp; Filtering Configuration", h2_style))
    cfg_rows: list[list[Any]] = [[_p("Parameter", hdr_cell), _p("Value", hdr_cell)]]
    cfg_rows.append([_p("Sample ID"), _p(sample)])
    cfg_rows.append([_p("Pipelines Included"), _p(", ".join(all_pipelines) if all_pipelines else "none")])

    if meta.get("alleles"):
        cfg_rows.append([_p("HLA Alleles"), _p(", ".join(str(a) for a in meta["alleles"]))])
    if meta.get("predictors"):
        cfg_rows.append([_p("MHC Predictors"), _p(", ".join(str(p) for p in meta["predictors"]))])
    if meta.get("selection_summary"):
        cfg_rows.append([_p("Selection Rule"), _p(str(meta["selection_summary"]))])
    if meta.get("antigen_filter"):
        cfg_rows.append([_p("Antigen Class Filter"), _p(str(meta["antigen_filter"]))])
    if meta.get("ensembl_releases"):
        rels = meta["ensembl_releases"]
        rel_str = ", ".join(str(r) for r in rels) if isinstance(rels, (list, tuple)) else str(rels)
        cfg_rows.append([_p("Reference Ensembl Releases"), _p(f"GRCh38 [{rel_str}]")])
    if "wt_action" in meta or "il_indistinguishable" in meta:
        wt_desc = f"wt_action={meta.get('wt_action', 'filter')}"
        if meta.get("il_indistinguishable") is not None:
            wt_desc += f"; I/L-indistinguishable={meta['il_indistinguishable']}"
        cfg_rows.append([_p("Canonical WT Handling"), _p(wt_desc)])
    if meta.get("germline_inputs"):
        g_in = meta["germline_inputs"]
        g_str = "; ".join(str(x) for x in g_in) if isinstance(g_in, (list, tuple)) else str(g_in)
        g_act = meta.get("germline_action", "mark")
        cfg_rows.append([_p("Personalized Germline"), _p(f"action={g_act}; sources={g_str}")])
    if meta.get("min_peptide_length") or meta.get("max_peptide_length"):
        cfg_rows.append([
            _p("Peptide Length Range"),
            _p(f"{meta.get('min_peptide_length', 8)}–{meta.get('max_peptide_length', 15)} aa"),
        ])
    if meta.get("input_files"):
        in_files = meta["input_files"]
        if isinstance(in_files, dict):
            lines = [f"{k}: {', '.join(str(p) for p in (v if isinstance(v, (list, tuple)) else [v]))}" for k, v in in_files.items()]
            cfg_rows.append([_p("Input Files"), _p(" | ".join(lines))])
        elif isinstance(in_files, (list, tuple)):
            cfg_rows.append([_p("Input Files"), _p("; ".join(str(x) for x in in_files))])
        else:
            cfg_rows.append([_p("Input Files"), _p(str(in_files))])
    story.append(_styled_table(cfg_rows, col_widths=[134, 370]))
    story.append(Spacer(1, 8))

    # 3. Per-Pipeline Accounting Table + Bar Chart
    story.append(Paragraph("2. Per-Pipeline Record &amp; Epitope Accounting", h2_style))
    pipe_rows: list[list[Any]] = [[
        _p("Pipeline", hdr_cell),
        _p("Raw", hdr_cell),
        _p("Class Filt", hdr_cell),
        _p("Too Short", hdr_cell),
        _p("Clean Prots", hdr_cell),
        _p("Passing Peps", hdr_cell),
        _p("Unique Peps", hdr_cell),
        _p("Germline", hdr_cell),
    ]]
    for pl in all_pipelines:
        pipe_rows.append([
            _p(pl),
            _p(f"{raw_by_pipe[pl]:,}"),
            _p(f"{filt_by_pipe[pl]:,}"),
            _p(f"{short_by_pipe[pl]:,}"),
            _p(f"{prots_by_pipe[pl]:,}"),
            _p(f"{peps_by_pipe[pl]:,}"),
            _p(f"{uniq_peps_by_pipe[pl]:,}"),
            _p(f"{germ_by_pipe[pl]:,}"),
        ])
    story.append(
        _styled_table(
            pipe_rows,
            col_widths=[124, 48, 52, 52, 58, 62, 58, 50],
            align_right_cols={1, 2, 3, 4, 5, 6, 7},
        )
    )
    if all_pipelines and any(peps_by_pipe[p] > 0 for p in all_pipelines):
        story.append(Spacer(1, 6))
        story.append(
            KeepTogether([
                _make_horizontal_bar_chart(
                    "Passing Target Peptides per Pipeline",
                    all_pipelines,
                    [peps_by_pipe[p] for p in all_pipelines],
                    Drawing=Drawing,
                    HorizontalBarChart=HorizontalBarChart,
                    String=String,
                    colors=colors,
                )
            ])
        )
    story.append(Spacer(1, 6))

    # 4. Antigen Class Breakdown & Peptide Length Distribution
    story.append(Paragraph("3. Antigen Class Breakdown &amp; Peptide Length Distribution", h2_style))
    prot_cls = Counter(p.antigen_class.display_name for p in clean_prots)
    pep_cls = Counter(p.antigen_class.display_name for p in peptides)
    all_classes = sorted(set(prot_cls) | set(pep_cls), key=lambda c: (-pep_cls[c], -prot_cls[c], c))
    cls_rows: list[list[Any]] = [[
        _p("Antigen Class", hdr_cell),
        _p("Clean Proteins", hdr_cell),
        _p("Passing Peptides", hdr_cell),
    ]]
    for c in all_classes:
        cls_rows.append([_p(c), _p(f"{prot_cls[c]:,}"), _p(f"{pep_cls[c]:,}")])
    story.append(_styled_table(cls_rows, col_widths=[284, 110, 110], align_right_cols={1, 2}))

    if peptides:
        len_counts = dict(sorted(Counter(p.length for p in peptides).items()))
        story.append(Spacer(1, 6))
        story.append(
            KeepTogether([
                _make_length_bar_chart(
                    len_counts,
                    Drawing=Drawing,
                    VerticalBarChart=VerticalBarChart,
                    String=String,
                    colors=colors,
                )
            ])
        )
    story.append(Spacer(1, 6))

    # 5. Cross-Pipeline Overlap Matrix, DNA-vs-RNA Breakdown & Intersection Buckets
    sec_num = 4
    if combo_counts and len(all_pipelines) > 1:
        story.append(
            Paragraph(f"{sec_num}. Cross-Pipeline Overlap, DNA-Only vs RNA &amp; Unique Findings", h2_style)
        )

        # 5a. Evidence tier breakdown (patient RNA vs reference bulk RNA via oncoref vs DNA-only)
        run_reg = RunRegistry(result.runs)
        custom_dna_only = set(meta["dna_only_pipelines"]) if meta.get("dna_only_pipelines") else None

        def _tier_for(pl: str) -> str:
            if custom_dna_only is not None and pl in custom_dna_only:
                return EVIDENCE_TIER_DNA_ONLY
            if pl in DEFAULT_DNA_ONLY_PIPELINES and pl not in run_reg:
                return EVIDENCE_TIER_DNA_ONLY
            return run_reg.get_or_infer(pl).evidence_tier

        tiers_by_pipe = {p: _tier_for(p) for p in all_pipelines}
        present_patient = [p for p in all_pipelines if tiers_by_pipe[p] == EVIDENCE_TIER_PATIENT_RNA]
        present_ref = [p for p in all_pipelines if tiers_by_pipe[p] == EVIDENCE_TIER_REFERENCE_RNA]
        present_dna = [p for p in all_pipelines if tiers_by_pipe[p] == EVIDENCE_TIER_DNA_ONLY]
        if sum(bool(x) for x in (present_patient, present_ref, present_dna)) >= 2 and peptides:
            patient_n = 0
            ref_only_n = 0
            dna_only_n = 0
            for pr in peptides:
                ptiers = {tiers_by_pipe.get(pl, _tier_for(pl)) for pl in pr.pipelines}
                if EVIDENCE_TIER_PATIENT_RNA in ptiers:
                    patient_n += 1
                elif EVIDENCE_TIER_REFERENCE_RNA in ptiers:
                    ref_only_n += 1
                else:
                    dna_only_n += 1
            rna_breakdown_rows: list[list[Any]] = [
                [_p("Evidence Category", hdr_cell), _p("Peptides", hdr_cell), _p("Details", hdr_cell)],
            ]
            if present_patient:
                rna_breakdown_rows.append([
                    _p("Patient RNA-supported union"),
                    _p(f"{patient_n:,}"),
                    _p(", ".join(present_patient)),
                ])
            if present_ref:
                rna_breakdown_rows.append([
                    _p("Representative bulk RNA additions (oncoref)"),
                    _p(f"{ref_only_n:,}"),
                    _p(", ".join(present_ref)),
                ])
            if present_dna:
                rna_breakdown_rows.append([
                    _p("DNA-only additions (not in RNA/oncoref)"),
                    _p(f"{dna_only_n:,}"),
                    _p(", ".join(present_dna)),
                ])
            dna_rna_map = meta.get("dna_only_rna_breakdown")
            if isinstance(dna_rna_map, dict) and dna_rna_map:
                for label, cnt in sorted(dna_rna_map.items(), key=lambda x: (-int(x[1]), str(x[0]))):
                    rna_breakdown_rows.append([
                        _p(f"  - {label}"),
                        _p(f"{int(cnt):,}"),
                        _p("Tumor RNA BAM pileup status for DNA-only additions"),
                    ])
            story.append(_styled_table(rna_breakdown_rows, col_widths=[200, 68, 236], align_right_cols={1}))
            story.append(Spacer(1, 6))

        # 5a-ii. Structured run provenance breakdown (timepoints, sequencing, data source, genomics, ORF, epitope)
        if result.runs and peptides:
            run_cmp = result.compare_runs()
            for heading_lbl, dim_map in (
                ("By Timepoint", run_cmp.by_timepoint),
                ("By Sequencing Type", run_cmp.by_sequencing),
                ("By Data Source", run_cmp.by_data_source),
                ("By Genomics Pipeline", run_cmp.by_genomics),
                ("By ORF Method", run_cmp.by_orf_method),
                ("By Epitope Selection Method", run_cmp.by_epitope_method),
            ):
                if len(dim_map) >= 2:
                    d_rows: list[list[Any]] = [
                        [_p(heading_lbl.replace("By ", ""), hdr_cell), _p("Peptides", hdr_cell), _p("Exclusive", hdr_cell)],
                    ]
                    for val, info in dim_map.items():
                        d_rows.append([_p(val), _p(f"{info['total']:,}"), _p(f"{info['exclusive']:,}")])
                    story.append(
                        KeepTogether([
                            Paragraph(f"Passing peptides {heading_lbl.lower()}:", body_style),
                            _styled_table(d_rows, col_widths=[284, 110, 110], align_right_cols={1, 2}),
                        ])
                    )
                    story.append(Spacer(1, 5))
            if len(run_cmp.by_timepoint_status) >= 2:
                ts_rows: list[list[Any]] = [[_p("Longitudinal Trajectory", hdr_cell), _p("Peptides", hdr_cell)]]
                for st, cnt in run_cmp.by_timepoint_status.items():
                    ts_rows.append([_p(st), _p(f"{cnt:,}")])
                story.append(
                    KeepTogether([
                        Paragraph("Longitudinal timepoint trajectory (single vs joint calling):", body_style),
                        _styled_table(ts_rows, col_widths=[394, 110], align_right_cols={1}),
                    ])
                )
                story.append(Spacer(1, 6))

        # 5b. Pairwise Overlap Matrix (N x N shaded shared-peptide grid)
        matrix_pipes = [p for p in all_pipelines if peps_by_pipe[p] > 0][:10]
        if len(matrix_pipes) >= 2:
            n_m = len(matrix_pipes)
            label_w = 104.0
            cell_w = (504.0 - label_w) / n_m
            m_rows: list[list[Any]] = [
                [_p("Pipeline", hdr_cell)] + [_p(_short_pipe_label(p, 9), hdr_cell) for p in matrix_pipes]
            ]
            m_cmds: list[Any] = [
                ("BACKGROUND", (0, 0), (-1, 0), header_bg),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
                ("FONTSIZE", (0, 0), (-1, -1), 6.8),
                ("GRID", (0, 0), (-1, -1), 0.35, border_col),
                ("ALIGN", (1, 0), (-1, -1), "RIGHT"),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("LEFTPADDING", (0, 0), (-1, -1), 3),
                ("RIGHTPADDING", (0, 0), (-1, -1), 3),
                ("TOPPADDING", (0, 0), (-1, -1), 2.5),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
            ]
            for r_idx, p_row in enumerate(matrix_pipes, start=1):
                row_set = pep_sets_by_pipe[p_row]
                row_cells: list[Any] = [_p(p_row)]
                for c_idx, p_col in enumerate(matrix_pipes, start=1):
                    shared = len(row_set & pep_sets_by_pipe[p_col])
                    row_cells.append(_p(f"{shared:,}"))
                    if r_idx == c_idx:
                        m_cmds.append(("BACKGROUND", (c_idx, r_idx), (c_idx, r_idx), colors.HexColor("#e2e8f0")))
                    elif shared > 0 and row_set:
                        frac = shared / max(1, min(len(row_set), len(pep_sets_by_pipe[p_col])))
                        if frac >= 0.7:
                            m_cmds.append(("BACKGROUND", (c_idx, r_idx), (c_idx, r_idx), colors.HexColor("#ccfbf1")))
                        elif frac >= 0.35:
                            m_cmds.append(("BACKGROUND", (c_idx, r_idx), (c_idx, r_idx), colors.HexColor("#f0fdfa")))
                m_rows.append(row_cells)
            m_tbl = Table(m_rows, colWidths=[label_w] + [cell_w] * n_m, repeatRows=1)
            m_tbl.setStyle(TableStyle(m_cmds))
            story.append(
                KeepTogether([
                    Paragraph("Pairwise shared passing peptides (diagonal = pipeline total):", body_style),
                    m_tbl,
                ])
            )
            story.append(Spacer(1, 6))

        # 5c. Single-Pipeline Unique Findings Breakdown
        uniq_pipes = [p for p in all_pipelines if uniq_peps_by_pipe[p] > 0]
        if uniq_pipes:
            story.append(Paragraph("Single-pipeline unique peptides (antigen classes &amp; top genes):", body_style))
            u_rows: list[list[Any]] = [[
                _p("Pipeline", hdr_cell),
                _p("Unique", hdr_cell),
                _p("Antigen Classes", hdr_cell),
                _p("Top Unique Genes", hdr_cell),
            ]]
            for pl in sorted(uniq_pipes, key=lambda x: (-uniq_peps_by_pipe[x], x)):
                urecs = uniq_records_by_pipe[pl]
                cls_top = ", ".join(
                    f"{c} ({n})" for c, n in Counter(r.antigen_class.display_name for r in urecs).most_common(3)
                )
                gene_top = ", ".join(
                    f"{g} ({n})"
                    for g, n in Counter(";".join(r.genes[:2]) for r in urecs).most_common(5)
                )
                u_rows.append([
                    _p(pl),
                    _p(f"{len(urecs):,}"),
                    _p(cls_top),
                    _p(gene_top),
                ])
            story.append(_styled_table(u_rows, col_widths=[112, 46, 174, 172], align_right_cols={1}))
            story.append(Spacer(1, 6))

        # 5d. Top Multi-Pipeline Intersection Buckets
        story.append(Paragraph("Top multi-pipeline intersection buckets:", body_style))
        combo_rows: list[list[Any]] = [[_p("Pipeline Combination", hdr_cell), _p("Peptides", hdr_cell)]]
        for combo, cnt in combo_counts.most_common(10):
            combo_rows.append([_p(combo), _p(f"{cnt:,}")])
        story.append(_styled_table(combo_rows, col_widths=[414, 90], align_right_cols={1}))
        story.append(Spacer(1, 6))
        sec_num += 1

    # 6. Audit, QC & Germline Self-Proteome Summary
    story.append(Paragraph(f"{sec_num}. Audit, QC Flags &amp; Germline Self-Proteome Summary", h2_style))
    audit_rows: list[list[Any]] = [[_p("Audit Category", hdr_cell), _p("Count", hdr_cell), _p("Notes", hdr_cell)]]
    flag_breakdown = Counter(f for p in flagged_prots for f in p.flags)
    audit_rows.append([
        _p("QC-flagged artifact proteins"),
        _p(f"{len(flagged_prots):,}"),
        _p(", ".join(f"{k}={v}" for k, v in sorted(flag_breakdown.items())) or "none"),
    ])
    short_examples = ", ".join(
        f"{r.gene}:{len(r.sequence)}aa({r.pipeline})" for r in result.excluded_too_short[:4]
    )
    audit_rows.append([
        _p("Excluded too-short sequences (<min epitope len)"),
        _p(f"{len(result.excluded_too_short):,}"),
        _p(short_examples or "none"),
    ])
    audit_rows.append([
        _p("Excluded by antigen class filter"),
        _p(f"{len(result.excluded_by_filter):,}"),
        _p("Recorded in audit/<sample>_excluded_by_antigen_filter.tsv"),
    ])
    audit_rows.append([
        _p("Excluded zero-passing-peptide proteins"),
        _p(f"{len(result.excluded_no_passing_peptides):,}"),
        _p("Clean proteins yielding 0 selected peptides"),
    ])
    audit_rows.append([
        _p("Canonical GRCh38 WT peptides"),
        _p(f"{len(result.excluded_wt_peptides):,} excl / {n_wt_marked:,} marked"),
        _p("Matched against canonical human reference proteome"),
    ])
    audit_rows.append([
        _p("Personalized germline self-proteome peptides"),
        _p(f"{len(result.excluded_germline_peptides):,} excl / {n_germ:,} marked"),
        _p("Matched against patient germline VCF/SV or self-proteome"),
    ])
    story.append(_styled_table(audit_rows, col_widths=[174, 96, 234], align_right_cols={1}))

    if n_germ > 0:
        germ_by_gene: dict[tuple[str, str, str], int] = defaultdict(int)
        for pr in peptides:
            if pr.in_germline_self:
                g = ";".join(pr.genes)
                pls = ",".join(pr.pipelines)
                src = pr.germline_self_sources[0] if pr.germline_self_sources else "germline_self"
                germ_by_gene[(g, pls, src)] += 1
        story.append(Spacer(1, 5))
        g_rows: list[list[Any]] = [[
            _p("Gene", hdr_cell),
            _p("Pipelines", hdr_cell),
            _p("Germline Self Source", hdr_cell),
            _p("Peptides", hdr_cell),
        ]]
        for (g, pls, src), cnt in sorted(germ_by_gene.items(), key=lambda x: (-x[1], x[0]))[:10]:
            g_rows.append([_p(g), _p(pls), _p(src), _p(f"{cnt:,}")])
        story.append(
            KeepTogether([
                Paragraph("Germline self-proteome marked peptides by gene &amp; source:", body_style),
                _styled_table(g_rows, col_widths=[90, 140, 214, 60], align_right_cols={3}),
            ])
        )

    # 7. Top Ranked Candidate Peptides Preview
    if peptides and top_peptides > 0:
        sec_num += 1
        story.append(Spacer(1, 6))
        story.append(
            Paragraph(
                f"{sec_num}. Top {min(top_peptides, len(peptides))} Candidate Peptides Preview "
                "(wt_lower_mut_UPPER)",
                h2_style,
            )
        )
        ranked = sorted(peptides, key=_best_peptide_rank_key)[:top_peptides]
        pep_rows: list[list[Any]] = [[
            _p("Peptide (wt_mut)", hdr_cell),
            _p("Gene", hdr_cell),
            _p("Class", hdr_cell),
            _p("Best MHC Scores", hdr_cell),
            _p("Pipelines", hdr_cell),
        ]]
        for pr in ranked:
            marked = pr.annotation.peptide_wt_lower_mut_UPPER
            if pr.in_germline_self:
                marked += " [GERM]"
            pep_rows.append([
                _p(marked, mono_cell),
                _p(";".join(pr.genes[:2])),
                _p(pr.antigen_class.display_name),
                _p(_format_best_score_summary(pr)),
                _p(f"({len(pr.pipelines)}) " + ", ".join(pr.pipelines)),
            ])
        story.append(_styled_table(pep_rows, col_widths=[102, 66, 86, 140, 110]))

    doc = SimpleDocTemplate(
        str(out),
        pagesize=letter,
        leftMargin=0.72 * inch,
        rightMargin=0.72 * inch,
        topMargin=0.65 * inch,
        bottomMargin=0.65 * inch,
        title=heading,
        author=f"tsamerge {__version__}",
    )
    doc.build(story)
    return out
