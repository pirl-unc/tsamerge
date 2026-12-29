"""Tests for formal SourceRun registry, longitudinal timepoints (T0/T1/T0+T1), isolation, and comparison."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from tsamerge import (
    EVIDENCE_TIER_DNA_ONLY,
    EVIDENCE_TIER_PATIENT_RNA,
    EVIDENCE_TIER_REFERENCE_RNA,
    MSDetectionRow,
    ReferenceProteome,
    RunRegistry,
    SourceRecord,
    SourceRun,
    align_protein_to_wt,
    classify_sequencing_modality,
    collapse_alt_isoforms,
    compare_runs,
    compare_runs_from_tsv,
    export_bundle,
    export_ms_verification_report,
    extract_target_peptides,
    flag_artifacts,
    load_runs_manifest,
    load_submitted_candidates,
    load_topiary_predictions,
    merge_sources,
    normalize_data_source,
    normalize_genomics,
    normalize_sequencing,
    normalize_timepoints,
    validate_merge_provenance,
    verify_ms_detections,
)
from tsamerge.cli import main
from tsamerge.taxonomy import AntigenClass


def test_source_run_normalization_registry_roundtrip_and_non_cartesian_filtering(tmp_path: Path) -> None:
    assert normalize_timepoints("T1+T0") == ("T0", "T1")
    assert normalize_timepoints(["T2", "T10", "T0"]) == ("T0", "T2", "T10")
    assert normalize_sequencing("PacBio + illumina") == ("ILMN", "PacBio")
    assert normalize_sequencing("ont+ILMN") == ("ILMN", "ONT")
    assert classify_sequencing_modality("ILMN") == "short_read"
    assert classify_sequencing_modality("PacBio") == "long_read"
    assert classify_sequencing_modality("ONT") == "long_read"
    assert classify_sequencing_modality("ILMN+PacBio") == "hybrid"
    assert classify_sequencing_modality("ILMN+ONT") == "hybrid"
    assert normalize_data_source("smaht_dac_truthset") == "SMaHT_DAC_truthset"
    assert normalize_data_source("SMaHT_DAC_truthset + CCLE_SRR8615617") == "SMaHT_DAC_truthset+CCLE_SRR8615617"
    assert normalize_genomics("smaht-dac") == "SMaHT-DAC"
    assert normalize_genomics("smaht") == "SMaHT-DAC"

    r_ep = SourceRun(
        run_id="nfcore_ep_t0",
        sample_id="PAT01",
        timepoints=("T0",),
        sequencing=("ILMN",),
        data_source="SMaHT_DAC_truthset",
        genomics="",
        orf_method="epytope",
        epitope_method="nf-core/epitopeprediction",
        metadata={"expression_source": "none"},
    )
    assert r_ep.data_source == "SMaHT_DAC_truthset"
    assert r_ep.genomics == ""
    assert r_ep.evidence_tier == EVIDENCE_TIER_DNA_ONLY

    r_pvac_dna = SourceRun(
        run_id="pvac_dna_t0",
        orf_method="pVACseq",
        epitope_method="pVACtools",
        metadata={"expression_source": "none"},
    )
    assert r_pvac_dna.evidence_tier == EVIDENCE_TIER_DNA_ONLY
    r_pvac_rna = SourceRun(
        run_id="pvac_rna_t0",
        orf_method="pVACseq",
        epitope_method="pVACtools",
        metadata={"expression_source": "patient_rna"},
    )
    assert r_pvac_rna.evidence_tier == EVIDENCE_TIER_PATIENT_RNA

    r_lens = SourceRun(
        run_id="lens_t0",
        sample_id="PAT01",
        timepoints=("T0",),
        sequencing=("ILMN",),
        genomics="immunonx",
        orf_method="lens",
        epitope_method="lens",
    )
    assert r_lens.genomics == "immunoNX"
    assert r_lens.orf_method == "LENS"
    assert r_lens.epitope_method == "LENS"
    assert r_lens.evidence_tier == EVIDENCE_TIER_PATIENT_RNA
    assert not r_lens.is_joint_timepoint

    r_mag_vrc = SourceRun(
        run_id="mag_vrc_t0",
        sample_id="PAT01",
        timepoints=("T0",),
        sequencing=("ILMN",),
        genomics="Magnetar",
        orf_method="varcode",
        epitope_method="Topiary",
    )
    assert r_mag_vrc.evidence_tier == EVIDENCE_TIER_DNA_ONLY
    assert r_mag_vrc.is_multi_isoform

    r_mag_onc = SourceRun(
        run_id="mag_onc_t0",
        sample_id="PAT01",
        timepoints=("T0",),
        sequencing=("ILMN",),
        genomics="Magnetar",
        orf_method="varcode+oncoref",
        epitope_method="Topiary",
        metadata={"cancer_type": "SKCM", "expression_source": "oncoref"},
    )
    assert r_mag_onc.evidence_tier == EVIDENCE_TIER_REFERENCE_RNA
    assert not r_mag_onc.is_multi_isoform

    r_nex_t0t1 = SourceRun(
        run_id="nex_exa_t0t1",
        sample_id="PAT01",
        timepoints=("T1", "T0"),
        sequencing=("PacBio", "ILMN"),
        genomics="Nexus",
        orf_method="Exacto",
        epitope_method="tsamerge",
    )
    assert r_nex_t0t1.timepoints_label == "T0+T1"
    assert r_nex_t0t1.is_joint_timepoint
    assert r_nex_t0t1.sequencing_label == "ILMN+PacBio"
    assert r_nex_t0t1.sequencing_modality == "hybrid"

    # TSV and JSON round-trip
    reg = RunRegistry([r_lens, r_mag_vrc, r_mag_onc, r_nex_t0t1])
    tsv_p = reg.to_tsv(tmp_path / "PAT01_runs.tsv")
    json_p = reg.to_json(tmp_path / "PAT01_runs.json")
    reg_tsv = RunRegistry.from_tsv(tsv_p)
    reg_json = RunRegistry.from_json(json_p)
    assert reg_tsv.get("mag_onc_t0") == r_mag_onc
    assert reg_json.get("nex_exa_t0t1") == r_nex_t0t1

    # Non-Cartesian faceted matching: item has mag_vrc_t0 (Magnetar + varcode) and nex_exa_t0t1 (Nexus + Exacto)
    # -> must NOT match (genomics=Magnetar AND orf_method=Exacto)!
    item = ("mag_vrc_t0", "nex_exa_t0t1")
    assert not reg.satisfies(item, genomics=["Magnetar"], orf_methods=["Exacto"])
    assert reg.satisfies(item, genomics=["Nexus"], orf_methods=["Exacto"])
    assert reg.satisfies(item, timepoints=["joint"], sequencing=["hybrid"])
    assert reg.satisfies(item, timepoints=["has:T1"], sequencing=["has:PacBio"])
    assert not reg.satisfies(item, sequencing=["ILMN+PacBio"], exclude_sequencing=["ILMN"])
    assert reg.satisfies(("nex_exa_t0t1",), sequencing=["ILMN+PacBio"], exclude_sequencing=["ILMN"])
    assert reg.satisfies(("mag_onc_t0",), metadata_filters={"cancer_type": "SKCM"})
    assert not reg.satisfies(("mag_vrc_t0",), metadata_filters={"cancer_type": "SKCM"})


def test_longitudinal_timepoint_status_classification() -> None:
    reg = RunRegistry([
        SourceRun("r_t0", timepoints=("T0",), genomics="Magnetar", orf_method="isovar", epitope_method="Topiary"),
        SourceRun("r_t1", timepoints=("T1",), genomics="Magnetar", orf_method="isovar", epitope_method="Topiary"),
        SourceRun("r_t0t1", timepoints=("T0", "T1"), genomics="Magnetar", orf_method="isovar", epitope_method="Topiary"),
    ])
    assert reg.classify_timepoint_status(("r_t0", "r_t1", "r_t0t1")) == "shared"
    assert reg.classify_timepoint_status(("r_t0", "r_t0t1")) == "T0_only"
    assert reg.classify_timepoint_status(("r_t1",)) == "T1_only"
    assert reg.classify_timepoint_status(("r_t0t1",)) == "joint_only:T0+T1"


def test_airtight_somatic_interval_attribution_isoform_collapse_and_configurable_qc() -> None:
    # 1. Identical sequence with different somatic_intervals across runs never cross-credits
    wt = "AAAAAAAAAA" + "CCCCPCCCC" + "GGGGGGGGGGGGGGGG" + "DDDDADDDD" + "TTTTTTTTTT"
    mut = "AAAAAAAAAA" + "CCCCKCCCC" + "GGGGGGGGGGGGGGGG" + "DDDDVDDDD" + "TTTTTTTTTT"
    proteome = ReferenceProteome.from_dict(wt_by_gene={"DUAL": [("ENSP1", wt)]})
    runs_dual = [
        SourceRun("run_a", timepoints=("T0",), genomics="Magnetar", orf_method="varcode", epitope_method="Topiary"),
        SourceRun("run_b", timepoints=("T1",), genomics="Nexus", orf_method="Exacto", epitope_method="Topiary"),
    ]
    res_dual = merge_sources(
        [
            SourceRecord("run_a", "a1", mut, "DUAL", AntigenClass.MISSENSE_SNV, somatic_intervals=((14, 15),)),
            SourceRecord("run_b", "b1", mut, "DUAL", AntigenClass.MISSENSE_SNV, somatic_intervals=((39, 40),)),
        ],
        sample_id="PAT01",
        runs=runs_dual,
    )
    res_dual.proteins[0].alignment = align_protein_to_wt(res_dual.proteins[0], proteome)
    peps = extract_target_peptides(res_dual.proteins, proteome=proteome, min_length=9, max_length=9)
    by_pep = {p.peptide: p for p in peps}
    assert by_pep["CCCCKCCCC"].pipelines == ("run_a",)
    assert by_pep["DDDDVDDDD"].pipelines == ("run_b",)

    # 2. varcode-alone run collapses redundant alt isoforms onto isovar/oncoref anchor while preserving run_id
    wt_c = "MAAAAAAAAAPPPPPPPPPPGGGGGGGGGG"
    mut_c = "MAAAAAAAAAPPPPKPPPPPGGGGGGGGGG"
    mut_red = "MAAAAAAAAAPPPPKPPPPPGGGGGGGGGG" + "QQQQQQQQ"
    wt_2 = "MSSSSSSSSSPPPPPPPPPPYYYYYYYYYY"
    mut_uniq = "MSSSSSSSSSPPPPKPPPPPYYYYYYYYYY"
    p_madd = ReferenceProteome.from_dict(wt_by_gene={"MADD": [("E1", wt_c), ("E2", wt_2)]})
    runs_iso = [
        SourceRun("mag_iso", genomics="Magnetar", orf_method="isovar", epitope_method="Topiary"),
        SourceRun("mag_onc", genomics="Magnetar", orf_method="varcode+oncoref", epitope_method="Topiary"),
        SourceRun("mag_vrc", genomics="Magnetar", orf_method="varcode", epitope_method="Topiary"),
    ]
    res_iso = merge_sources(
        [
            SourceRecord("mag_iso", "mi", mut_c, "MADD", AntigenClass.MISSENSE_SNV, somatic_intervals=((14, 15),)),
            SourceRecord("mag_onc", "mo", mut_c, "MADD", AntigenClass.MISSENSE_SNV, somatic_intervals=((14, 15),)),
            SourceRecord("mag_vrc", "mv_red", mut_red, "MADD", AntigenClass.MISSENSE_SNV, somatic_intervals=((14, 15),)),
            SourceRecord("mag_vrc", "mv_uniq", mut_uniq, "MADD", AntigenClass.MISSENSE_SNV, somatic_intervals=((14, 15),)),
        ],
        sample_id="PAT01",
        collapse_substrings=False,
        runs=runs_iso,
    )
    for p in res_iso.proteins:
        p.alignment = align_protein_to_wt(p, p_madd)
    res_iso.peptides = extract_target_peptides(res_iso.proteins, proteome=p_madd, min_length=9, max_length=9)
    assert len(res_iso.proteins) == 3
    collapse_alt_isoforms(res_iso, res_iso.peptides)
    assert len(res_iso.proteins) == 2
    by_madd = {p.peptide: p for p in res_iso.peptides}
    assert set(by_madd["PPPPKPPPP"].pipelines) == {"mag_iso", "mag_onc", "mag_vrc"}
    assert by_madd["SSSPPPPKP"].pipelines == ("mag_vrc",)

    # 3. Configurable unphased_single_snv QC via runs + unphased_orf_methods=("varcode",)
    qc_recs = [
        SourceRecord("mag_iso", "mi_p", "MAAAAAPPPPEFFKGIRRLWKARFYGGGG", "KATNA1", AntigenClass.CIS_MNV_PHASED),
        SourceRecord("mag_vrc", "mv_s", "MAAAAAPPPPEFFKGIRRSWKARFYGGGG", "KATNA1", AntigenClass.MISSENSE_SNV),
    ]
    r_def = merge_sources(qc_recs, sample_id="PAT01", runs=runs_iso)
    flag_artifacts(r_def.proteins, runs=r_def.runs)
    assert [p for p in r_def.proteins if p.pipelines == ("mag_vrc",)][0].flags == []

    r_opt = merge_sources(qc_recs, sample_id="PAT01", runs=runs_iso)
    flag_artifacts(r_opt.proteins, runs=r_opt.runs, unphased_orf_methods=("varcode",))
    assert [p for p in r_opt.proteins if p.pipelines == ("mag_vrc",)][0].flags == ["unphased_single_snv"]


def _build_longitudinal_multimodal_workspace(tmp_path: Path) -> tuple[Path, Path]:
    """Build a 10-run study spanning:
    - Timepoints: T0, T1, joint T0+T1
    - Sequencing: ILMN, PacBio, ILMN+PacBio, ILMN+ONT
    - Genomics: immunoNX, Magnetar, Nexus, LENS
    - ORF methods: LENS, varcode, varcode+oncoref, isovar, Exacto
    - Epitope methods: LENS (native, no Topiary), Topiary, tsamerge
    """
    def _write_top(
        path: Path,
        rows: list[tuple[str, str, str, str, str]],
        *,
        headers: dict[str, str] | None = None,
    ) -> Path:
        lines = ["#format=topiary_protein_fragment"]
        for k, v in (headers or {}).items():
            lines.append(f"#{k}={v}")
        lines.append("fragment_id\tsequence\tgene\tvariant\teffect\teffect_type\tsource_type\ttarget_intervals")
        for fid, seq, gene, var, eff in rows:
            lines.append(f"{fid}\t{seq}\t{gene}\t{var}\t{eff}\tSubstitution\tvariant:somatic\t[[5, 6]]")
        path.write_text("\n".join(lines) + "\n")
        return path

    def _write_exacto(path: Path, rows: list[tuple[str, str, str, str]]) -> Path:
        lines = ["proteoform_id\treference_gene_name\tamino_acid_sequence\tis_mutant_proteoform\tmutant_amino_acid_segments"]
        for pid, gene, seq, pchange in rows:
            lines.append(f"{pid}\t{gene}\t{seq}*\ttrue\t5:5:R1:S1:ENSP1.1:{pchange}")
        path.write_text("\n".join(lines) + "\n")
        return path

    # 8 distinct 11-aa mutant events centered at index 5:
    braf = ("f_braf", "GLATEKSRWSG", "BRAF", "chr7:140753336:A>T", "p.V600E")        # shared T0 & T1 across ALL runs
    nras = ("f_nras", "TAGQEEYSAMR", "NRAS", "chr1:114713908:T>C", "p.Q61R")         # T0_only; Magnetar varcode + varcode+oncoref (reference_rna)
    or2t1 = ("f_or2t1", "MVLLSKTFWQA", "OR2T1", "chr1:248400000:G>A", "p.A50V")      # T0_only; Magnetar varcode ONLY (dna_only)
    katna = ("f_katna", "FFKGIRRLWKA", "KATNA1", "chr6:147467000:CC>TT", "p.P100L")  # T1_only; emergent at T1 via ILMN+PacBio Magnetar isovar
    joint_ev = ("f_pik3", "STRDPLSEITK", "PIK3CA", "chr3:179234297:A>G", "p.H1047R") # joint_only:T0+T1 rescued ONLY by joint T0+T1 Magnetar isovar!
    sf3b1 = ("f_sf3b1", "AALAEAATLYV", "SF3B1", "chr2:197402055:G>A", "p.P718L")     # T0_only; PacBio Magnetar Exacto + ILMN+PacBio Nexus Exacto
    tp53 = ("f_tp53", "RVRVAMAIYKQ", "TP53", "chr17:7675088:C>T", "p.R175H")         # T1_only; ILMN+ONT LENS Exacto
    # ALDOA splice: T0_only; ILMN immunoNX LENS native epitope table (without Topiary!)

    _write_top(tmp_path / "mag_t0_vrc.tsv", [braf, nras, or2t1], headers={"orf_method": "varcode", "genomics_pipeline": "Magnetar", "sequencing": "ILMN", "timepoints": "T0"})
    _write_top(tmp_path / "mag_t0_onc.tsv", [braf, nras], headers={"orf_method": "varcode+oncoref", "cancer_type": "SKCM", "expression_source": "oncoref", "genomics_pipeline": "Magnetar", "sequencing": "ILMN", "timepoints": "T0"})
    _write_top(tmp_path / "mag_t0_iso.tsv", [braf], headers={"orf_method": "isovar", "genomics_pipeline": "Magnetar", "sequencing": "ILMN", "timepoints": "T0"})
    _write_top(tmp_path / "mag_t1_iso.tsv", [braf, katna], headers={"orf_method": "isovar", "genomics_pipeline": "Magnetar", "sequencing": "ILMN+PacBio", "timepoints": "T1"})
    _write_top(tmp_path / "mag_t0t1_iso.tsv", [braf, katna, joint_ev], headers={"orf_method": "isovar", "genomics_pipeline": "Magnetar", "sequencing": "ILMN+PacBio", "timepoints": "T0+T1"})

    _write_exacto(tmp_path / "mag_pb_t0_exacto.tsv", [("e1", "BRAF", braf[1], "p.Val600Glu"), ("e2", "SF3B1", sf3b1[1], "p.Pro718Leu")])
    _write_exacto(tmp_path / "nex_hyb_t0_exacto.tsv", [("e1", "BRAF", braf[1], "p.Val600Glu"), ("e2", "SF3B1", sf3b1[1], "p.Pro718Leu")])
    _write_exacto(tmp_path / "lens_ont_t1_exacto.tsv", [("e1", "BRAF", braf[1], "p.Val600Glu"), ("e3", "TP53", tp53[1], "p.Arg175His")])

    (tmp_path / "lens_def_t0.tsv").write_text(
        "candidate_id\tpeptide\tpep_context\tantigen_source\tgene_name\tgene_id\t"
        "variant_coords\tvariant_ref_allele\tvariant_alt_allele\tvariant_protein_change\t"
        "variant_effect\tsplice_coords\tsplice_description\tvirus_id\terv_orf_id\n"
        "C1\tLATEKSRWS\tGLATEKSRWSG\tSNV\tBRAF\tENSG1\tchr7:140753336\tA\t[T]\tp.Val600Glu\tmissense\tNA\tNA\tNA\tNA\n"
        "C2\tSVSPLICEK\tMSVSPLICEKL\tSPLICE\tALDOA\tENSG3\tNA\tNA\tNA\tNA\tNA\tchr16:30064411\tnovel_exon\tNA\tNA\n"
    )
    (tmp_path / "topiary_t1_preds.tsv").write_text(
        "#sequencing=ILMN+PacBio\n#genomics_pipeline=Magnetar\n#orf_method=isovar\n#timepoints=T1\n"
        "peptide\tallele\tgene\tvariant\teffect\teffect_type\tpercentile_rank\n"
        "GLATEKSRWSG\tHLA-A*01:01\tBRAF\tVariant(contig='7', start=140753336, ref='A', alt='T')\tp.Val600Glu\tSubstitution\t0.4\n"
        "GLATEKSRWSG\tHLA-B*08:01\tBRAF\tVariant(contig='7', start=140753336, ref='A', alt='T')\tp.Val600Glu\tSubstitution\t1.1\n"
    )

    manifest_tsv = tmp_path / "PAT01_runs_manifest.tsv"
    manifest_tsv.write_text(
        "run_id\ttimepoints\tsequencing\tgenomics\torf_method\tepitope_method\tformat\tfile\tcancer_type\texpression_source\n"
        "lens_def_t0\tT0\tILMN\timmunoNX\tLENS\tLENS\tlens\tlens_def_t0.tsv\t\t\n"
        "mag_vrc_t0\tT0\tILMN\tMagnetar\tvarcode\tTopiary\ttopiary_fragments\tmag_t0_vrc.tsv\t\t\n"
        "mag_onc_t0\tT0\tILMN\tMagnetar\tvarcode+oncoref\tTopiary\ttopiary_fragments\tmag_t0_onc.tsv\tSKCM\toncoref\n"
        "mag_iso_t0\tT0\tILMN\tMagnetar\tisovar\tTopiary\ttopiary_fragments\tmag_t0_iso.tsv\t\t\n"
        "mag_iso_t1\tT1\tILMN+PacBio\tMagnetar\tisovar\tTopiary\ttopiary_fragments\tmag_t1_iso.tsv\t\t\n"
        "mag_iso_t0t1\tT0+T1\tILMN+PacBio\tMagnetar\tisovar\tTopiary\ttopiary_fragments\tmag_t0t1_iso.tsv\t\t\n"
        "mag_pb_exa_t0\tT0\tPacBio\tMagnetar\tExacto\tTopiary\texacto_tsv\tmag_pb_t0_exacto.tsv\t\t\n"
        "nex_hyb_exa_t0\tT0\tILMN+PacBio\tNexus\tExacto\ttsamerge\texacto_tsv\tnex_hyb_t0_exacto.tsv\t\t\n"
        "lens_ont_exa_t1\tT1\tILMN+ONT\tLENS\tExacto\tTopiary\texacto_tsv\tlens_ont_t1_exacto.tsv\t\t\n"
        "mag_pred_t1\tT1\tILMN+PacBio\tMagnetar\tisovar\tTopiary\ttopiary_predictions\ttopiary_t1_preds.tsv\t\t\n"
    )

    # JSON manifest omitting fields on Topiary runs -> enriched automatically from #key=value file headers!
    manifest_json = tmp_path / "PAT01_runs_manifest.json"
    manifest_json.write_text(
        json.dumps(
            {
                "sample_id": "PAT01",
                "runs": [
                    {"run_id": "lens_def_t0", "timepoints": "T0", "sequencing": "ILMN", "genomics": "immunoNX", "format": "lens", "file": "lens_def_t0.tsv"},
                    {"run_id": "mag_onc_t0", "format": "topiary_fragments", "file": "mag_t0_onc.tsv"},
                    {"run_id": "mag_pred_t1", "format": "topiary_predictions", "file": "topiary_t1_preds.tsv"},
                ],
            },
            indent=2,
        )
    )
    return manifest_tsv, manifest_json


def test_end_to_end_relational_runs_timepoints_export_isolation_and_post_ms(tmp_path: Path) -> None:
    manifest_tsv, manifest_json = _build_longitudinal_multimodal_workspace(tmp_path)

    # Verify JSON manifest enriches Topiary #key=value headers into SourceRun cleanly
    _jrecs, jruns = load_runs_manifest(manifest_json)
    jreg = RunRegistry(jruns)
    onc = jreg.get("mag_onc_t0")
    assert onc is not None
    assert onc.timepoints == ("T0",)
    assert onc.sequencing == ("ILMN",)
    assert onc.genomics == "Magnetar"
    assert onc.orf_method == "varcode+oncoref"
    assert onc.epitope_method == "Topiary"
    assert onc.metadata["cancer_type"] == "SKCM"

    # Also verify standalone load_topiary_predictions deduplicates alleles
    assert len(load_topiary_predictions(tmp_path / "topiary_t1_preds.tsv")) == 1

    # 1. Run tsamerge merge --runs manifest
    bundle_dir = tmp_path / "PAT01_bundle"
    assert main([
        "merge",
        "--sample-id", "PAT01",
        "--runs", str(manifest_tsv),
        "--extract-peptides",
        "--min-peptide-length", "11",
        "--max-peptide-length", "11",
        "--collapse-alt-isoforms",
        "--no-zip",
        "--output-dir", str(bundle_dir),
    ]) == 0

    # Clean FASTA headers: short run_ids, NO encoded 4-axis path syntax or '=' before OS=Custom!
    pep_fasta = (bundle_dir / "PAT01_clean_peptides.fasta").read_text()
    for line in pep_fasta.splitlines():
        if line.startswith(">"):
            before_os, _sep, _after = line.partition(" OS=")
            assert "=" not in before_os, line
            assert ">" not in before_os.split("pipelines:", 1)[-1], line

    # Relational dimension table & normalized bridge table exported
    assert (bundle_dir / "PAT01_runs.tsv").is_file()
    assert (bundle_dir / "PAT01_runs.json").is_file()
    assert (bundle_dir / "audit" / "PAT01_peptide_run_links.tsv").is_file()
    assert (bundle_dir / "audit" / "PAT01_run_comparison_summary.tsv").is_file()

    # Check derived provenance & longitudinal columns on clean_peptides.tsv
    pep_rows = {r["genes"]: r for r in csv.DictReader((bundle_dir / "PAT01_clean_peptides.tsv").open(), delimiter="\t")}
    assert len(pep_rows) == 8
    assert pep_rows["BRAF"]["timepoint_status"] == "shared"
    assert pep_rows["ALDOA"]["timepoint_status"] == "T0_only"
    assert pep_rows["KATNA1"]["timepoint_status"] == "T1_only"
    assert pep_rows["PIK3CA"]["timepoint_status"] == "joint_only:T0+T1"
    assert pep_rows["SF3B1"]["genomics"] == "Magnetar,Nexus"
    assert pep_rows["ALDOA"]["epitope_methods"] == "LENS"

    # Normalized bridge table has one row per (peptide, run_id)
    links = list(csv.DictReader((bundle_dir / "audit" / "PAT01_peptide_run_links.tsv").open(), delimiter="\t"))
    braf_link_rids = {r["run_id"] for r in links if r["peptide"] == "GLATEKSRWSG"}
    assert len(braf_link_rids) == 10
    pik3_links = [r for r in links if r["peptide"] == "STRDPLSEITK"]
    assert [(r["run_id"], r["timepoints"]) for r in pik3_links] == [("mag_iso_t0t1", "T0+T1")]

    # 2. Faceted CLI `tsamerge isolate` (auto-discovers PAT01_runs.tsv in bundle!)
    # 2a. Peptides rescued ONLY by joint T0+T1 calling (absent from every single-timepoint run)
    joint_out = tmp_path / "joint_rescued.tsv"
    assert main([
        "isolate",
        "--input", str(bundle_dir),
        "--timepoint", "joint",
        "--exclude-timepoint", "single",
        "--output-tsv", str(joint_out),
    ]) == 0
    assert [r["genes"] for r in csv.DictReader(joint_out.open(), delimiter="\t")] == ["PIK3CA"]

    # 2b. Emergent at T1 (present at T1, absent from T0)
    t1_em = tmp_path / "t1_emergent.tsv"
    assert main([
        "isolate",
        "--input", str(bundle_dir),
        "--timepoint", "T1",
        "--exclude-timepoint", "T0",
        "--output-tsv", str(t1_em),
    ]) == 0
    assert {r["genes"] for r in csv.DictReader(t1_em.open(), delimiter="\t")} == {"KATNA1", "TP53"}

    # 2c. Gained by PacBio/hybrid over ILMN short-read alone
    lr_out = tmp_path / "longread_gained.tsv"
    assert main([
        "isolate",
        "--input", str(bundle_dir),
        "--sequencing", "PacBio,ILMN+PacBio",
        "--exclude-sequencing", "ILMN",
        "--output-tsv", str(lr_out),
    ]) == 0
    assert {r["genes"] for r in csv.DictReader(lr_out.open(), delimiter="\t")} == {"KATNA1", "PIK3CA", "SF3B1"}

    # 2d. LENS native epitope table (without Topiary)
    lens_only = tmp_path / "lens_only.tsv"
    assert main([
        "isolate",
        "--input", str(bundle_dir),
        "--epitope-method", "LENS",
        "--exclude-epitope-method", "Topiary",
        "--output-tsv", str(lens_only),
    ]) == 0
    assert [r["genes"] for r in csv.DictReader(lens_only.open(), delimiter="\t")] == ["ALDOA"]

    # 2e. Arbitrary run metadata filter (--meta cancer_type=SKCM) + protein FASTA export
    skcm_fa = tmp_path / "skcm_prots.fasta"
    skcm_json = tmp_path / "skcm_summary.json"
    assert main([
        "isolate",
        "--input", str(bundle_dir),
        "--prefer", "proteins",
        "--meta", "cancer_type=SKCM",
        "--exclude-orf-method", "isovar",
        "--output-fasta", str(skcm_fa),
        "--summary-json", str(skcm_json),
    ]) == 0
    assert "TAGQEEYSAMR" in skcm_fa.read_text()
    assert json.loads(skcm_json.read_text())["isolated_rows"] == 1

    # 3. CLI `tsamerge compare-runs`
    cmp_dir = tmp_path / "cmp_out"
    cmp_json = tmp_path / "cmp.json"
    assert main([
        "compare-runs",
        "--input", str(bundle_dir),
        "--output-dir", str(cmp_dir),
        "--json", str(cmp_json),
    ]) == 0
    cmp_data = json.loads(cmp_json.read_text())
    assert cmp_data["total_items"] == 8
    assert cmp_data["by_timepoint_status"] == {
        "T0_only": 4,          # NRAS, OR2T1, SF3B1, ALDOA
        "T1_only": 2,          # KATNA1, TP53
        "joint_only:T0+T1": 1, # PIK3CA
        "shared": 1,           # BRAF
    }
    assert set(cmp_data["by_sequencing"]) == {"ILMN", "PacBio", "ILMN+PacBio", "ILMN+ONT"}
    assert set(cmp_data["by_genomics"]) == {"immunoNX", "Magnetar", "Nexus", "LENS"}
    assert set(cmp_data["by_orf_method"]) == {"LENS", "varcode", "varcode+oncoref", "isovar", "Exacto"}
    assert set(cmp_data["by_epitope_method"]) == {"LENS", "Topiary", "tsamerge"}
    assert cmp_data["by_evidence_tier"]["reference_rna_only_additions"] == 1  # NRAS
    assert cmp_data["by_evidence_tier"]["dna_only_additions"] == 1            # OR2T1

    # 4. Post-MS `verify-ms` -> attribute confirmed DIA hits back to runs.tsv!
    wt_prot = ReferenceProteome.from_dict(
        wt_by_gene={
            "BRAF": [("E1", "GLATVKSRWSG")],
            "PIK3CA": [("E2", "STRDPLSEITH")],
            "KATNA1": [("E3", "FFKGIRRPWKA")],
            "SF3B1": [("E4", "AALAEAATPYV")],
        }
    )
    recs, runs = load_runs_manifest(manifest_tsv, sample_id="PAT01")
    res_mem = merge_sources(recs, sample_id="PAT01", runs=runs)
    for p in res_mem.proteins:
        p.alignment = align_protein_to_wt(p, wt_prot)
    res_mem.peptides = extract_target_peptides(res_mem.proteins, proteome=wt_prot, min_length=11, max_length=11)

    # In-memory MergeResult.isolate_runs
    iso_mem = res_mem.isolate_runs(timepoints=["joint"], exclude_timepoints=["single"])
    assert [p.genes for p in iso_mem.peptides] == [("PIK3CA",)]

    ms_bundle = tmp_path / "ms_bundle"
    export_bundle(res_mem, ms_bundle, create_zip=False)
    cands = load_submitted_candidates([ms_bundle / "PAT01_clean_peptides.tsv"])
    cand_by_seq = {c.sequence: c for c in cands}
    detections = [
        MSDetectionRow("_GLATEKSRWSG_", "GLATEKSRWSG", (cand_by_seq["GLATEKSRWSG"].candidate_id,), organisms=("Custom",)),
        MSDetectionRow("_STRDPLSEITK_", "STRDPLSEITK", (cand_by_seq["STRDPLSEITK"].candidate_id,), organisms=("Custom",)),
        MSDetectionRow("_FFKGIRRLWKA_", "FFKGIRRLWKA", (cand_by_seq["FFKGIRRLWKA"].candidate_id,), organisms=("Custom",)),
        MSDetectionRow("_AALAEAATLYV_", "AALAEAATLYV", (cand_by_seq["AALAEAATLYV"].candidate_id,), organisms=("Custom",)),
    ]
    ms_res = verify_ms_detections(detections, cands, proteome=wt_prot)
    ms_out = tmp_path / "ms_audit"
    export_ms_verification_report(ms_res, ms_out)

    ms_cmp = compare_runs_from_tsv(ms_out, runs_path=ms_bundle / "PAT01_runs.tsv")
    assert ms_cmp.total_items == 4
    assert ms_cmp.by_timepoint_status == {
        "T0_only": 1,          # SF3B1
        "T1_only": 1,          # KATNA1
        "joint_only:T0+T1": 1, # PIK3CA
        "shared": 1,           # BRAF
    }
    assert ms_cmp.by_sequencing["ILMN+PacBio"]["total"] == 4


def test_pdf_report_with_formal_runs_and_timepoints(tmp_path: Path) -> None:
    pytest.importorskip("reportlab")
    manifest_tsv, _manifest_json = _build_longitudinal_multimodal_workspace(tmp_path)
    out_dir = tmp_path / "pdf_bundle"
    assert main([
        "merge",
        "--sample-id", "PAT01",
        "--runs", str(manifest_tsv),
        "--extract-peptides",
        "--min-peptide-length", "11",
        "--max-peptide-length", "11",
        "--pdf-report",
        "--no-zip",
        "--output-dir", str(out_dir),
    ]) == 0
    pdf = out_dir / "PAT01_report.pdf"
    assert pdf.is_file()
    assert pdf.read_bytes().startswith(b"%PDF-")
    rep = compare_runs_from_tsv(out_dir)
    summary_txt = rep.format_text_summary()
    assert "By Longitudinal Trajectory:" in summary_txt
    assert "joint_only:T0+T1" in summary_txt
    recs, runs = load_runs_manifest(manifest_tsv, sample_id="PAT01")
    assert compare_runs(merge_sources(recs, sample_id="PAT01", runs=runs)).item_kind == "proteins"


def test_data_source_axis_isolation_manifest_and_comparison(tmp_path: Path) -> None:
    top_truth = tmp_path / "truth_vrc.tsv"
    top_truth.write_text(
        "#format=topiary_protein_fragment\n"
        "#data_source=SMaHT_DAC_truthset\n"
        "#orf_method=varcode\n"
        "#sequencing=ILMN\n"
        "#timepoints=T0\n"
        "fragment_id\tsequence\tgene\tvariant\teffect\teffect_type\tsource_type\ttarget_intervals\n"
        "f1\tGLATEKSRWSG\tBRAF\tchr7:140753336:A>T\tp.V600E\tSubstitution\tvariant:somatic\t[[5, 6]]\n"
        "f2\tTAGQEEYSAMR\tNRAS\tchr1:114713908:T>C\tp.Q61R\tSubstitution\tvariant:somatic\t[[5, 6]]\n"
    )
    top_smaht_kinnex = tmp_path / "smaht_kinnex_iso.tsv"
    top_smaht_kinnex.write_text(
        "#format=topiary_protein_fragment\n"
        "fragment_id\tsequence\tgene\tvariant\teffect\teffect_type\tsource_type\ttarget_intervals\n"
        "f1\tGLATEKSRWSG\tBRAF\tchr7:140753336:A>T\tp.V600E\tSubstitution\tvariant:somatic\t[[5, 6]]\n"
        "f3\tFFKGIRRLWKA\tKATNA1\tchr6:147467000:CC>TT\tp.P100L\tSubstitution\tvariant:somatic\t[[5, 6]]\n"
    )
    manifest = tmp_path / "colo_runs.json"
    manifest.write_text(
        json.dumps(
            {
                "sample_id": "COLO829",
                "runs": [
                    {
                        "run_id": "truth_vrc_t0",
                        "format": "topiary_fragments",
                        "file": "truth_vrc.tsv",
                        "source_kind": "truthset",
                    },
                    {
                        "run_id": "smaht_kinnex_iso_t0",
                        "timepoints": "T0",
                        "sequencing": "PacBio",
                        "data_source": "SMaHT_DAC_truthset+SMaHT_UW_Kinnex",
                        "genomics": "smaht-dac",
                        "orf_method": "isovar",
                        "epitope_method": "Topiary",
                        "format": "topiary_fragments",
                        "file": "smaht_kinnex_iso.tsv",
                    },
                ],
            },
            indent=2,
        )
    )

    recs, runs = load_runs_manifest(manifest, sample_id="COLO829")
    reg = RunRegistry(runs)
    r_truth = reg.get("truth_vrc_t0")
    r_kinnex = reg.get("smaht_kinnex_iso_t0")
    assert r_truth is not None and r_truth.data_source == "SMaHT_DAC_truthset" and r_truth.genomics == ""
    assert r_truth.metadata["source_kind"] == "truthset"
    assert r_kinnex is not None and r_kinnex.data_source == "SMaHT_DAC_truthset+SMaHT_UW_Kinnex"
    assert r_kinnex.genomics == "SMaHT-DAC"

    bundle = tmp_path / "colo_bundle"
    assert main([
        "merge",
        "--sample-id", "COLO829",
        "--runs", str(manifest),
        "--extract-peptides",
        "--min-peptide-length", "11",
        "--max-peptide-length", "11",
        "--no-zip",
        "--output-dir", str(bundle),
    ]) == 0

    # Verify data_source column in runs.tsv, clean_peptides.tsv, and peptide_run_links.tsv
    run_rows = {r["run_id"]: r for r in csv.DictReader((bundle / "COLO829_runs.tsv").open(), delimiter="\t")}
    assert run_rows["truth_vrc_t0"]["data_source"] == "SMaHT_DAC_truthset"
    assert run_rows["smaht_kinnex_iso_t0"]["genomics"] == "SMaHT-DAC"
    pep_rows = {r["genes"]: r for r in csv.DictReader((bundle / "COLO829_clean_peptides.tsv").open(), delimiter="\t")}
    assert "SMaHT_UW_Kinnex" in pep_rows["KATNA1"]["data_sources"]
    links = list(csv.DictReader((bundle / "audit" / "COLO829_peptide_run_links.tsv").open(), delimiter="\t"))
    assert {r["data_source"] for r in links if r["peptide"] == "FFKGIRRLWKA"} == {"SMaHT_DAC_truthset+SMaHT_UW_Kinnex"}

    # CLI isolate --data-source with has:<token> and --exclude-data-source
    kinnex_only = tmp_path / "kinnex_only.tsv"
    assert main([
        "isolate",
        "--input", str(bundle),
        "--data-source", "has:SMaHT_UW_Kinnex",
        "--exclude-data-source", "SMaHT_DAC_truthset",
        "--output-tsv", str(kinnex_only),
    ]) == 0
    assert [r["genes"] for r in csv.DictReader(kinnex_only.open(), delimiter="\t")] == ["KATNA1"]

    # In-memory isolate_runs & compare_runs by_data_source
    merged = merge_sources(recs, sample_id="COLO829", runs=runs)
    iso = merged.isolate_runs(data_sources=["has:SMaHT_UW_Kinnex"], exclude_data_sources=["SMaHT_DAC_truthset"])
    assert [p.genes for p in iso.proteins] == [("KATNA1",)]
    cmp_rep = compare_runs_from_tsv(bundle)
    assert set(cmp_rep.by_data_source) == {"SMaHT_DAC_truthset", "SMaHT_DAC_truthset+SMaHT_UW_Kinnex"}
    assert "By Data Source:" in cmp_rep.format_text_summary()
    assert validate_merge_provenance(merged) == []


def test_adversarial_provenance_conflict_and_invariant_sanity_checks(tmp_path: Path) -> None:
    # 1. Manifest contradicting file #orf_method and #sequencing headers
    frag = tmp_path / "contradict.tsv"
    frag.write_text(
        "#format=topiary_protein_fragment\n"
        "#orf_method=varcode\n"
        "#sequencing=ILMN\n"
        "#data_source=SMaHT_DAC_truthset\n"
        "fragment_id\tsequence\tgene\tvariant\teffect\teffect_type\tsource_type\ttarget_intervals\n"
        "f1\tGLATEKSRWSG\tBRAF\tchr7:140753336:A>T\tp.V600E\tSubstitution\tvariant:somatic\t[[5, 6]]\n"
    )
    bad_manifest = tmp_path / "bad_manifest.json"
    bad_manifest.write_text(
        json.dumps(
            {
                "sample_id": "PAT01",
                "runs": [
                    {
                        "run_id": "conflicting_run",
                        "timepoints": "T0",
                        "sequencing": "PacBio",
                        "orf_method": "isovar",
                        "format": "topiary_fragments",
                        "file": "contradict.tsv",
                    }
                ],
            }
        )
    )
    recs, runs = load_runs_manifest(bad_manifest)
    assert "orf_method:manifest=isovar!=file=varcode" in runs[0].metadata["provenance_conflicts"]
    assert "sequencing:manifest=PacBio!=file=ILMN" in runs[0].metadata["provenance_conflicts"]

    with pytest.raises(ValueError, match="Provenance conflict"):
        load_runs_manifest(bad_manifest, strict_provenance=True)

    # 2. validate_merge_provenance catches conflicts, contradictions, orphan runs, and peptide leakage
    bad_merged = merge_sources(recs, sample_id="PAT01", runs=runs)
    issues = validate_merge_provenance(bad_merged)
    assert any("provenance conflicts" in msg for msg in issues)

    # Contradictory SourceRun metadata + phantom peptide run leakage
    r_vrc = SourceRun("r_vrc", orf_method="varcode", metadata={"expression_source": "patient_rna"})
    r_onc = SourceRun("r_onc", orf_method="varcode+oncoref")  # missing cancer_type
    r_iso = SourceRun("r_iso", orf_method="isovar", metadata={"expression_source": "none"})
    wt_p = ReferenceProteome.from_dict(wt_by_gene={"BRAF": [("E1", "GLATVKSRWSG")]})
    m_bad = merge_sources(
        [
            SourceRecord("r_vrc", "s1", "GLATEKSRWSG", "BRAF", AntigenClass.MISSENSE_SNV),
            SourceRecord("unregistered_run", "s2", "GLATEKSRWSG", "BRAF", AntigenClass.MISSENSE_SNV),
        ],
        sample_id="PAT01",
        runs=[r_vrc, r_onc, r_iso],
    )
    for prot in m_bad.proteins:
        prot.alignment = align_protein_to_wt(prot, wt_p)
    m_bad.peptides = extract_target_peptides(m_bad.proteins, proteome=wt_p, min_length=11, max_length=11)
    # Inject a phantom run_id onto the peptide that does not support it
    m_bad.peptides[0].pipelines = (*m_bad.peptides[0].pipelines, "r_iso")
    bad_issues = validate_merge_provenance(m_bad)
    assert any("without cancer_type" in x for x in bad_issues)
    assert any("DNA-only orf_method='varcode'" in x for x in bad_issues)
    assert any("orf_method='isovar'" in x for x in bad_issues)
    assert any("unregistered run_id" in x for x in bad_issues)
    assert any("absent from owning proteins" in x for x in bad_issues)


def test_isolate_merge_result_preserves_filtered_abundance_audit():
    """Regression (#44): isolate_merge_result retains abundance_audit records for kept peptides."""
    from tsamerge.abundance import AbundanceAuditRecord
    from tsamerge.runs import isolate_merge_result

    wt_p = ReferenceProteome.from_dict(wt_by_gene={"G1": [("E1", "MAAAAASSSSS")], "G2": [("E2", "MCCCCCDDDDD")]})
    m = merge_sources(
        [
            SourceRecord("run_t0", "s1", "MAAAAKSSSSS", "G1", AntigenClass.MISSENSE_SNV),
            SourceRecord("run_t1", "s2", "MCCCCVDDDDD", "G2", AntigenClass.MISSENSE_SNV),
        ],
        sample_id="PAT01",
        runs=[SourceRun("run_t0", timepoints=("T0",)), SourceRun("run_t1", timepoints=("T1",))],
        collapse_substrings=False,
    )
    for prot in m.proteins:
        prot.alignment = align_protein_to_wt(prot, wt_p)
    m.peptides = extract_target_peptides(m.proteins, proteome=wt_p, min_length=11, max_length=11)
    m.abundance_audit = [
        AbundanceAuditRecord("MAAAAKSSSSS", ("G1",), "tx_release_mismatch", 10.0, 0.0, 0.0, True, "t0"),
        AbundanceAuditRecord("MCCCCVDDDDD", ("G2",), "tx_release_mismatch", 20.0, 0.0, 0.0, True, "t1"),
    ]
    iso = isolate_merge_result(m, timepoints=["T0"])
    assert [a.peptide for a in iso.abundance_audit] == ["MAAAAKSSSSS"]
