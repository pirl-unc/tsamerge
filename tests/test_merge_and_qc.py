"""Tests for exact + substring deduplication, antigen filtering, and QC flagging."""

from tsamerge.merge import merge_sources
from tsamerge.models import SourceRecord
from tsamerge.qc import flag_artifacts
from tsamerge.taxonomy import AntigenClass, AntigenFilter


def test_exact_and_substring_collapse_with_full_provenance():
    full_seq = "MRDPGAAAPLSSLGLCALVLVDMRRFSYSERPIIFLSGCYFMVAVAHVAGFLLEDRAVCVERFS"
    lens_window = "LVDMRRFSYSERPIIFLSGCYFM"
    recs = [
        SourceRecord("Exacto", "exacto|1", full_seq, "FZD7", AntigenClass.MISSENSE_SNV, protein_change="p.P285S"),
        SourceRecord("Isovar", "iso_1", full_seq, "FZD7", AntigenClass.MISSENSE_SNV, genomic_variant="chr2:202035500:C>T", protein_change="p.P285S"),
        SourceRecord("pVACseq", "pvac:MT.1.FZD7", full_seq, "FZD7", AntigenClass.MISSENSE_SNV, protein_change="p.P285S"),
        SourceRecord("LENS", "lens:CAND_1", lens_window, "FZD7", AntigenClass.MISSENSE_SNV, genomic_variant="chr2:202035500:C>T"),
    ]
    res = merge_sources(recs, sample_id="COLO829")
    assert len(res.proteins) == 1
    p = res.proteins[0]
    assert p.sequence == full_seq
    assert p.pipelines == ("Exacto", "Isovar", "pVACseq", "LENS")
    assert len(p.exact_members) == 3
    assert len(p.collapsed_substrings) == 1
    assert p.genomic_variant == "chr2:202035500:C>T"
    resolutions = {e.pipeline: e.resolution for e in res.provenance}
    assert resolutions == {
        "Exacto": "canonical",
        "Isovar": "exact_duplicate_of",
        "pVACseq": "exact_duplicate_of",
        "LENS": "substring_of",
    }


def test_qc_flags_unphased_single_snv_and_mhc_paralog_noise_without_touching_viral():
    recs = [
        # Cis-phased MNV in KATNA1 (clean)
        SourceRecord("Isovar", "iso_katna1", "MAAAAAPPPPEFFKGIRRLWKARFYGGGG", "KATNA1", AntigenClass.CIS_MNV_PHASED),
        # Unphased pVACseq-only single-SNV artifact in same gene KATNA1 (should be flagged!)
        SourceRecord("pVACseq", "pvac:MT.906.KATNA1", "MAAAAAPPPPEFFKGIRRSWKARFYGGGG", "KATNA1", AntigenClass.MISSENSE_SNV),
        # MHC paralog noise (HLA-DRB1 mutant call -> flagged!)
        SourceRecord("Exacto", "exacto|46462", "MVCLKLPGGSCMTALTVTLMVLSSPLALS", "HLA-DRB1", AntigenClass.MISSENSE_SNV),
        # Viral antigen (never flagged as MHC paralog noise!)
        SourceRecord("Isovar", "isovar_viral_1", "MHQKRTAMFQDPQERPRKLPQLCTELQTTI", "HPV16", AntigenClass.VIRAL),
    ]
    res = merge_sources(recs, sample_id="COLO829", antigen_filter=AntigenFilter.build(preset="all-tsa"))
    flag_artifacts(res.proteins)
    by_gene = {p.genes[0]: p for p in res.proteins}
    assert by_gene["KATNA1"].is_clean or any(not p.is_clean for p in res.proteins if "KATNA1" in p.genes)
    katna_flagged = [p for p in res.proteins if "KATNA1" in p.genes and not p.is_clean]
    assert len(katna_flagged) == 1
    assert katna_flagged[0].flags == ["unphased_single_snv"]
    assert by_gene["HLA-DRB1"].flags == ["mhc_paralog_noise"]
    assert by_gene["HPV16"].is_clean


def test_too_short_sequences_excluded_and_never_pollute_substring_merge(tmp_path):
    """Regression: 1-aa premature stop 'M' (TCF23 p.S2*) and 6-aa fragments must
    never collapse into unrelated proteins via substring matching."""
    from tsamerge.export import export_bundle

    aco2_seq = "MRDPGAAAPLSSLGLCALVLVDMRRFSYSERPIIFLSGCYFMVAVAHVAGFLLEDRAVCVERFS"
    recs = [
        SourceRecord("Exacto", "exacto|1", aco2_seq, "ACO2", AntigenClass.MISSENSE_SNV, genomic_variant="chr22:41524891:G>C", protein_change="p.E510Q"),
        SourceRecord("Topiary", "top_tcf23", "M", "TCF23", AntigenClass.MISSENSE_SNV, genomic_variant="chr2 g.27149138C>G", protein_change="p.S2*", event="chr2 g.27149138C>G (p.S2*)"),
        SourceRecord("nf-core/epitopeprediction", "nf_tcf23", "M", "ENST00000296096_mut_1", AntigenClass.MISSENSE_SNV, event="ENST00000296096:stop_gained:p.S2Ter", protein_change="p.S2Ter"),
        SourceRecord("pVACseq", "pvacfuse:short", "MKLPVQ", "E2F3--PKD2", AntigenClass.GENE_FUSION),
    ]
    res = merge_sources(recs, sample_id="HCC1395")
    assert len(res.proteins) == 1
    assert res.proteins[0].genes == ("ACO2",)
    assert res.proteins[0].pipelines == ("Exacto",)
    assert len(res.excluded_too_short) == 3
    short_prov = [e for e in res.provenance if e.resolution == "excluded_too_short"]
    assert len(short_prov) == 3
    assert all(e.canonical_seq_id == "" for e in short_prov)

    export_bundle(res, tmp_path / "bundle", create_zip=False)
    too_short_tsv = tmp_path / "bundle" / "audit" / "HCC1395_excluded_too_short.tsv"
    assert too_short_tsv.is_file()
    content = too_short_tsv.read_text()
    assert "TCF23" in content
    assert "MKLPVQ" in content


def test_substring_collapse_guards_cross_gene_stop_gained_and_conflicting_loci():
    """Verify substring collapse refuses cross-gene collisions, premature-stop WT
    truncations, and conflicting genomic loci, while allowing HGNC renames sharing
    the exact same genomic locus."""
    full_seq = "MAAAAAPPPPEFFKGIRRLWKARFYGGGGQQQQRRRRSSSSTTTTLLLLWWWWYYYYCCCCDDDD"
    sub_20 = "PEFFKGIRRLWKARFYGGGG"  # 20 aa substring of full_seq

    # 1. Cross-gene collision (no shared locus) -> MUST NOT collapse
    r_cross = merge_sources(
        [
            SourceRecord("Exacto", "ex1", full_seq, "GENE_A", AntigenClass.MISSENSE_SNV),
            SourceRecord("Topiary", "top1", sub_20, "GENE_B", AntigenClass.MISSENSE_SNV),
        ],
        sample_id="S1",
    )
    assert len(r_cross.proteins) == 2

    # 2. Premature-stop WT truncation in SAME gene -> MUST NOT collapse into missense
    r_stop = merge_sources(
        [
            SourceRecord("Exacto", "ex1", full_seq, "STK19", AntigenClass.MISSENSE_SNV, protein_change="p.D50N"),
            SourceRecord(
                "nf-core/epitopeprediction",
                "nf1",
                sub_20,
                "STK19",
                AntigenClass.MISSENSE_SNV,
                event="ENST00000685781:stop_gained:p.W175Ter",
                protein_change="p.W175Ter",
            ),
        ],
        sample_id="S1",
    )
    assert len(r_stop.proteins) == 2

    # 3. Conflicting genomic loci in SAME gene -> MUST NOT collapse
    r_conflict = merge_sources(
        [
            SourceRecord("Exacto", "ex1", full_seq, "APBB1", AntigenClass.MISSENSE_SNV, genomic_variant="chr11:6410864:C>T"),
            SourceRecord("Topiary", "top1", sub_20, "APBB1", AntigenClass.MISSENSE_SNV, genomic_variant="chr11 g.6401001C>T"),
        ],
        sample_id="S1",
    )
    assert len(r_conflict.proteins) == 2

    # 4. HGNC gene rename (BMT2 vs SAMTOR) sharing exact genomic locus -> DOES collapse
    r_rename = merge_sources(
        [
            SourceRecord("Exacto", "ex1", full_seq, "BMT2", AntigenClass.MISSENSE_SNV, genomic_variant="chr7:112821985:G>T"),
            SourceRecord("Topiary", "top1", sub_20, "SAMTOR", AntigenClass.MISSENSE_SNV, genomic_variant="chr7 g.112821985G>T"),
        ],
        sample_id="S1",
    )
    assert len(r_rename.proteins) == 1
    assert r_rename.proteins[0].pipelines == ("Exacto", "Topiary")


def test_peptide_level_provenance_strictly_matches_member_sequences():
    """If a full-length protein carries two distant mutations (A and B) and Vaxrank
    only emitted a 25-aa window around A, Vaxrank must ONLY be credited on peptides
    spanning A — never on peptides spanning B."""
    from tsamerge.alignment import ReferenceProteome, align_protein_to_wt
    from tsamerge.peptides import extract_target_peptides

    wt = "AAAAAAAAAA" + "CCCCPCCCC" + "GGGGGGGGGGGGGGGGGG" + "DDDDADDDD" + "TTTTTTTTTT"
    mut = "AAAAAAAAAA" + "CCCCKCCCC" + "GGGGGGGGGGGGGGGGGG" + "DDDDVDDDD" + "TTTTTTTTTT"
    vax_window_mut_a = "AAAAACCCCKCCCCGGGGGG"  # covers only P->K, NOT A->V

    proteome = ReferenceProteome.from_dict(wt_by_gene={"APBB1": [("ENSP1", wt)]})
    res = merge_sources(
        [
            SourceRecord("Exacto", "ex1", mut, "APBB1", AntigenClass.MISSENSE_SNV, protein_change="p.P15K;p.A42V"),
            SourceRecord("Vaxrank", "vx1", vax_window_mut_a, "APBB1", AntigenClass.MISSENSE_SNV, protein_change="p.P15K"),
        ],
        sample_id="HCC1395",
    )
    assert len(res.proteins) == 1
    res.proteins[0].alignment = align_protein_to_wt(res.proteins[0], proteome)
    peps = extract_target_peptides(res.proteins, proteome=proteome, min_length=9, max_length=9)
    by_seq = {p.peptide: p for p in peps}
    assert "CCCCKCCCC" in by_seq
    assert "DDDDVDDDD" in by_seq
    assert by_seq["CCCCKCCCC"].pipelines == ("Exacto", "Vaxrank")
    assert by_seq["DDDDVDDDD"].pipelines == ("Exacto",)


def test_zero_width_junction_and_cta_targetable_intervals():
    """Zero-width boundary (10, 10) extracts only peptides strictly crossing the
    junction; explicit targetable_intervals on CTA/viral/ERV are honored."""
    from tsamerge.alignment import align_protein_to_wt
    from tsamerge.peptides import extract_target_peptides

    # Fusion junction between pos 9 ('A') and pos 10 ('C')
    fus = SourceRecord(
        "Vaxrank", "vx_fus", "AAAAAAAAAACCCCCCCCCC", "GENE1--GENE2",
        AntigenClass.GENE_FUSION, somatic_intervals=((10, 10),),
    )
    res_f = merge_sources([fus], sample_id="S1")
    res_f.proteins[0].alignment = align_protein_to_wt(res_f.proteins[0], None)
    f_peps = {p.peptide for p in extract_target_peptides(res_f.proteins, min_length=9, max_length=9)}
    # Must NOT include pure-left 'AAAAAAAAA' or pure-right 'CCCCCCCCC'
    assert "AAAAAAAAA" not in f_peps
    assert "CCCCCCCCC" not in f_peps
    assert "AAAAAAAAC" in f_peps
    assert "ACCCCCCCC" in f_peps

    # CTA with explicit full-sequence targetable interval
    cta = SourceRecord(
        "Vaxrank", "vx_cta", "MPRAPKRQRCMPEEDLQSQSETQGLE", "MAGEA3",
        AntigenClass.CTA, somatic_intervals=((0, 26),),
    )
    res_c = merge_sources([cta], sample_id="S1")
    res_c.proteins[0].alignment = align_protein_to_wt(res_c.proteins[0], None)
    c_peps = {p.peptide for p in extract_target_peptides(res_c.proteins, min_length=9, max_length=9)}
    assert len(c_peps) == 26 - 9 + 1


def test_locus_regex_ignores_protein_coords_and_words_in_event():
    """Regression (#43): Exacto/pVACseq protein coords in event must not break substring collapse against genomic coords."""
    full_seq = "MRDPGAAAPLSSLGLCALVLVDMRRFSYSERPIIFLSGCYFMVAVAHVAGFLLEDRAVCVERFS"
    lens_window = "LVDMRRFSYSERPIIFLSGCYFM"
    res = merge_sources(
        [
            SourceRecord(
                "Exacto",
                "exacto|1",
                full_seq,
                "FZD7",
                AntigenClass.MISSENSE_SNV,
                event="FZD7 284:284:ENSP00000286201.1:p.Pro285Ser:36922",
                protein_change="p.P285S",
            ),
            SourceRecord(
                "pVACseq",
                "pvac:MT.380.FZD7",
                full_seq,
                "FZD7",
                AntigenClass.MISSENSE_SNV,
                event="MT.380.FZD7 FZD7:missense:285P/S",
                protein_change="p.P285S",
            ),
            SourceRecord(
                "LENS",
                "lens:CAND_1",
                lens_window,
                "FZD7",
                AntigenClass.MISSENSE_SNV,
                genomic_variant="chr2:202035500:C>T",
            ),
        ],
        sample_id="COLO829",
    )
    assert len(res.proteins) == 1
    assert res.proteins[0].pipelines == ("Exacto", "pVACseq", "LENS")


def test_substring_somatic_interval_never_drops_other_mutations_on_unintervaled_exact_protein():
    """Regression (#43): a collapsed substring window's somatic_intervals must not drop distant mutations on a full-length exact protein."""
    from tsamerge.alignment import ReferenceProteome, align_protein_to_wt
    from tsamerge.peptides import extract_target_peptides

    wt = "AAAAAAAAAA" + "CCCCPCCCC" + "GGGGGGGGGGGGGGGGGG" + "DDDDADDDD" + "TTTTTTTTTT"
    mut = "AAAAAAAAAA" + "CCCCKCCCC" + "GGGGGGGGGGGGGGGGGG" + "DDDDVDDDD" + "TTTTTTTTTT"
    vax_window = "AAAAACCCCKCCCCGGGGGG"  # mutation K at local index 9
    proteome = ReferenceProteome.from_dict(wt_by_gene={"DUAL": [("ENSP1", wt)]})
    res = merge_sources(
        [
            SourceRecord("Exacto", "ex1", mut, "DUAL", AntigenClass.MISSENSE_SNV, protein_change="p.P15K;p.A42V"),
            SourceRecord("Vaxrank", "vx1", vax_window, "DUAL", AntigenClass.MISSENSE_SNV, protein_change="p.P15K", somatic_intervals=((9, 10),)),
        ],
        sample_id="S1",
    )
    assert len(res.proteins) == 1
    assert res.proteins[0].somatic_intervals == ()
    res.proteins[0].alignment = align_protein_to_wt(res.proteins[0], proteome)
    peps = extract_target_peptides(res.proteins, proteome=proteome, min_length=9, max_length=9)
    by_seq = {p.peptide: p for p in peps}
    assert "CCCCKCCCC" in by_seq
    assert "DDDDVDDDD" in by_seq
    assert by_seq["CCCCKCCCC"].pipelines == ("Exacto", "Vaxrank")
    assert by_seq["DDDDVDDDD"].pipelines == ("Exacto",)


def test_collapse_alt_isoforms_never_assigns_non_containing_protein_id():
    """Regression (#43): collapsing a pVACseq isoform spanning two anchors never credits a non-containing anchor onto a peptide."""
    from tsamerge.alignment import align_protein_to_wt
    from tsamerge.merge import collapse_alt_isoforms
    from tsamerge.peptides import extract_target_peptides

    a1_seq = "MMMMMAAAAKFFFFQQQQQ"
    a2_seq = "NNNNNCCCCVDDDDHHHHH"
    iso_seq = "MMMMMAAAAKFFFFRRRRRCCCCVDDDDHHHHH"
    res = merge_sources(
        [
            SourceRecord("Isovar", "iso1", a1_seq, "G1", AntigenClass.MISSENSE_SNV, somatic_intervals=((9, 10),)),
            SourceRecord("Isovar", "iso2", a2_seq, "G1", AntigenClass.MISSENSE_SNV, somatic_intervals=((9, 10),)),
            SourceRecord("pVACseq", "pv1", iso_seq, "G1", AntigenClass.MISSENSE_SNV, somatic_intervals=((9, 10), (23, 24))),
        ],
        sample_id="S1",
        collapse_substrings=False,
    )
    for p in res.proteins:
        p.alignment = align_protein_to_wt(p, None)
    peps = extract_target_peptides(res.proteins, min_length=9, max_length=9)
    collapse_alt_isoforms(res, peps)
    prot_by_id = {p.seq_id: p for p in res.proteins}
    for pr in peps:
        for cid in pr.canonical_protein_ids:
            assert cid in prot_by_id
            assert pr.peptide in prot_by_id[cid].sequence


def test_unphased_single_snv_respects_locus_proximity():
    """Regression (#43): distant independent SNVs in a gene with a CIS_MNV_PHASED event are not flagged."""
    recs = [
        SourceRecord(
            "Isovar",
            "iso_phased",
            "MAAAAAPPPPEFFKGIRRLWKARFYGGGG",
            "TP53",
            AntigenClass.CIS_MNV_PHASED,
            genomic_variant="chr17:7675088:C>T;chr17:7675089:C>T",
            protein_change="p.R175H",
        ),
        # Proximal unphased SNV at same codon -> flagged!
        SourceRecord(
            "pVACseq",
            "pv_prox",
            "MAAAAAPPPPEFFKGIRRSWKARFYGGGG",
            "TP53",
            AntigenClass.MISSENSE_SNV,
            genomic_variant="chr17:7675088:C>T",
            protein_change="p.R175C",
        ),
        # Distant unrelated SNV 1000 bp away in TP53 -> NOT flagged!
        SourceRecord(
            "pVACseq",
            "pv_dist",
            "MKKKKKWWWWQLLLYTRRSWKARFYDDDD",
            "TP53",
            AntigenClass.MISSENSE_SNV,
            genomic_variant="chr17:7673802:C>T",
            protein_change="p.R273H",
        ),
    ]
    res = merge_sources(recs, sample_id="S1", collapse_substrings=False)
    flag_artifacts(res.proteins)
    by_pc = {p.protein_change: p for p in res.proteins}
    assert "unphased_single_snv" in by_pc["p.R175C"].flags
    assert "unphased_single_snv" not in by_pc["p.R273H"].flags
