"""Regression tests for anchor-filtered WT-vs-mutant alignment & peptide marking.

Explicitly covers the real COLO829 / HCC1395 edge cases:
- Single SNV (SF3B1) -> `aalaeaatL`
- Cis-phased double SNV (PRC1, 3 aa apart) -> both mutated, 3-aa WT spacer preserved
- In-frame deletion (GOLGA5) -> clean single `|` deletion bar
- Frameshift tail (WDR4 / CDKN2A) -> WT prefix lowercase, entire tail UPPERCASE (no accidental single-letter matches)
- Novel mutant splice (ALDOA `AAPNTPGPAPSSGL`) -> clean all-UPPERCASE, zero bogus `|` bars
- Gene fusion + downstream frameshift tail (EIF3K--CYP39A1)
- Non-mutant CTA (canonical self NOT subtracted by WT filter) vs Viral (foreign UPPERCASE)
"""

from tsamerge.alignment import ReferenceProteome, align_protein_to_wt, annotate_peptide
from tsamerge.merge import merge_sources
from tsamerge.models import SourceRecord
from tsamerge.peptides import extract_target_peptides
from tsamerge.taxonomy import AntigenClass


def test_snv_cis_mnv_and_inframe_deletion():
    wt_seq = "MAAAAAAAAAALAEAATPYGIESFGGGGGGGGGG"
    # SNV: P->L at 1-based pos 19
    snv_seq = "MAAAAAAAAAALAEAATLYGIESFGGGGGGGGGG"
    # Cis double SNV: A->E and A->C separated by 3 WT residues
    cis_seq = "MAAAAAAAAAELAEACTPYGIESFGGGGGGGGGG"
    # In-frame deletion of 'TP'
    del_seq = "MAAAAAAAAAALAEAAYGIESFGGGGGGGGGG"

    proteome = ReferenceProteome.from_dict(wt_by_gene={"SF3B1": [("ENSP1", wt_seq)]})
    res = merge_sources([
        SourceRecord("Isovar", "i1", snv_seq, "SF3B1", AntigenClass.MISSENSE_SNV),
        SourceRecord("Isovar", "i2", cis_seq, "SF3B1", AntigenClass.CIS_MNV_PHASED),
        SourceRecord("Isovar", "i3", del_seq, "SF3B1", AntigenClass.INFRAME_INDEL),
    ], sample_id="COLO829", collapse_substrings=False)

    by_src = {p.exact_members[0].source_id: p for p in res.proteins}
    for p in res.proteins:
        p.alignment = align_protein_to_wt(p, proteome)

    ann_snv = annotate_peptide("AALAEAATL", by_src["i1"], by_src["i1"].alignment)
    assert ann_snv is not None
    assert ann_snv.peptide_wt_lower_mut_UPPER == "aalaeaatL"
    assert ann_snv.wt_peptide == "AALAEAATP"
    assert ann_snv.mutant_positions_1based == "9"
    assert ann_snv.n_mutant_residues == 1

    ann_cis = annotate_peptide("AELAEACTPY", by_src["i2"], by_src["i2"].alignment)
    assert ann_cis is not None
    assert ann_cis.peptide_wt_lower_mut_UPPER == "aElaeaCtpy"
    assert ann_cis.mutant_positions_1based == "2,7"
    assert ann_cis.n_mutant_residues == 2

    ann_del = annotate_peptide("ALAEAAYGIE", by_src["i3"], by_src["i3"].alignment)
    assert ann_del is not None
    assert ann_del.peptide_wt_lower_mut_UPPER == "alaeaa|ygie"
    assert "6|7(del:TP)" in ann_del.mutant_positions_1based


def test_frameshift_and_novel_splice_have_zero_spurious_single_letter_matches():
    # Regression for ALDOA novel splice (`AAPNTPGPAPSSGL`) that previously produced `AAp|nTpGpap|ssG|l`
    wt_aldoa = "MPYQYPALTPEQKKELSDIAHRIVAPGKGILAADESTGSIAKRLQSIGTENTEENRRFYRQLLLTADDRVNPCIGGVILFHETLYQKADDGRPFPQVIKSKGGVVGIKVDKGVVPLAGTNGETTTQGLDGLSERCAQYKKDGADFAKWRCVLKIGEHTPSALAIMENANVLARYASICQQNGIVPIVEPEILPDGDHDLKRCQYVTEKVLAAVYKALSDHHIYLEGTLLKPNMVTPGHACTQKFSHEEIAMATVTALRRTVPPAVTGITFLSGGQSEEEASINLNAINKCPLLKPWALTFSYGRALQASALKAWGGKKENLKAAQEEYVKRALANSLACQGKYTPSGQAGAAASESLFVSNHAY"
    novel_splice_aldoa = "KTSAAPNTPGPAPSSGLLRQPWAQTTQRSWWPP"
    proteome = ReferenceProteome.from_dict(wt_by_gene={"ALDOA": [("ENSP_ALDOA", wt_aldoa)]})

    res = merge_sources([
        SourceRecord("LENS", "lens:aldoa", novel_splice_aldoa, "ALDOA", AntigenClass.NOVEL_SPLICE)
    ], sample_id="COLO829")
    p = res.proteins[0]
    p.alignment = align_protein_to_wt(p, proteome)
    ann = annotate_peptide("AAPNTPGPAPSSGL", p, p.alignment)
    assert ann is not None
    assert ann.peptide_wt_lower_mut_UPPER == "AAPNTPGPAPSSGL"
    assert "|" not in ann.peptide_wt_lower_mut_UPPER
    assert ann.n_mutant_residues == 14
    assert ann.mutant_positions_1based == "1-14"
    assert ann.wt_peptide == "none_novel_splice"

    # Regression for WDR4 frameshift tail: WT N-term anchor + clean all-UPPERCASE frameshift tail
    wt_wdr4 = "MAGSVGLALCGQTLVVRGGSRFLATSIASSDDDSLKRLIKVEEEPPPQQRRLSTV"
    fs_wdr4 = "MAGSVGLALCGQTLVVRGGSRFLATSIASSDDDSLFLSTVDYQWERTY"
    prot_wdr4 = ReferenceProteome.from_dict(wt_by_gene={"WDR4": [("ENSP_WDR4", wt_wdr4)]})
    res2 = merge_sources([
        SourceRecord("Exacto", "e_wdr4", fs_wdr4, "WDR4", AntigenClass.FRAMESHIFT)
    ], sample_id="COLO829")
    p2 = res2.proteins[0]
    p2.alignment = align_protein_to_wt(p2, prot_wdr4)
    ann2 = annotate_peptide("DDDSLFLSTVDY", p2, p2.alignment)
    assert ann2 is not None
    # Notice the 'L' in LFLSTVDY coincides with WT 'L' at pos 5 or tail starts cleanly after anchor:
    assert "|" not in ann2.peptide_wt_lower_mut_UPPER
    assert ann2.peptide_wt_lower_mut_UPPER.endswith("FLSTVDY")
    assert ann2.peptide_wt_lower_mut_UPPER.startswith("dddsl")

    # WT-anchored novel splice insertion emits `none_aligned_novel_splice` (distinguished from
    # unaligned novel-ORF `none_novel_splice` so post-MS QC accepts WT-anchored splice inserts)
    wt_spl = "MAGSVGLALCGQTLVVRGGSRFLATSIASSDDDSLKRLIKVEEEPPPQQRRLSTV"
    mut_spl = "MAGSVGLALCGQTLVVRGGSRFLATSIASSDDDSLQWERTYUIKPAKLIKVEEEPPPQQRRLSTV"
    prot_spl = ReferenceProteome.from_dict(wt_by_gene={"SPLGENE": [("ENSP_SPL", wt_spl)]})
    res3 = merge_sources([
        SourceRecord("LENS", "lens_spl", mut_spl, "SPLGENE", AntigenClass.NOVEL_SPLICE)
    ], sample_id="COLO829")
    p3 = res3.proteins[0]
    p3.alignment = align_protein_to_wt(p3, prot_spl)
    ann_spl_pure = annotate_peptide("QWERTYUIK", p3, p3.alignment)
    assert ann_spl_pure is not None
    assert ann_spl_pure.wt_peptide == "none_aligned_novel_splice"
    assert ann_spl_pure.peptide_wt_lower_mut_UPPER == "QWERTYUIK"
    ann_spl_junc = annotate_peptide("DDDSLQWER", p3, p3.alignment)
    assert ann_spl_junc is not None
    assert ann_spl_junc.wt_peptide == "DDDSL(aligned_novel_splice)"
    assert ann_spl_junc.peptide_wt_lower_mut_UPPER == "dddslQWER"


def test_fusion_donor_acceptor_and_cta_vs_viral_peptide_extraction():
    wt_donor = "MAAAAAAAAAAAAAAAASSSSTTTT"
    wt_acceptor = "MMMMMCCCCCCCCCCCCCCCCVVVV"
    fusion_seq = "MAAAAAAAAAAAAAAAACCCCCCCCCCCCCCCCTAILNOVELFS"
    cta_seq = "MPLEQRSQHCKPEEGLEARG"
    viral_seq = "MHQKRTAMFQDPQERPRKLP"

    proteome = ReferenceProteome.from_dict(
        wt_by_gene={
            "EIF3K": [("ENSP_D", wt_donor)],
            "CYP39A1": [("ENSP_A", wt_acceptor)],
            "MAGEA3": [("ENSP_CTA", cta_seq)],  # CTA is a canonical self protein!
        }
    )
    res = merge_sources([
        SourceRecord("Exacto", "e_fus", fusion_seq, "EIF3K--CYP39A1", AntigenClass.GENE_FUSION),
        SourceRecord("Isovar", "i_cta", cta_seq, "MAGEA3", AntigenClass.CTA),
        SourceRecord("Isovar", "i_vir", viral_seq, "HPV16", AntigenClass.VIRAL),
    ], sample_id="HCC1395")
    for p in res.proteins:
        p.alignment = align_protein_to_wt(p, proteome)

    peps = extract_target_peptides(res.proteins, proteome=proteome, min_length=9, max_length=9)
    by_cls = {c: [r for r in peps if r.antigen_class is c] for c in (AntigenClass.GENE_FUSION, AntigenClass.CTA, AntigenClass.VIRAL)}

    # Fusion junction peptide has clean `|` bar; fusion tail peptides are UPPERCASE
    junc = [r for r in by_cls[AntigenClass.GENE_FUSION] if r.peptide == "AAAAACCCC"]
    assert len(junc) == 1
    assert junc[0].annotation.peptide_wt_lower_mut_UPPER == "aaaaa|cccc"

    # Canonical CTA peptides survive WT proteome subtraction!
    assert len(by_cls[AntigenClass.CTA]) > 0
    assert by_cls[AntigenClass.CTA][0].annotation.wt_peptide == "self_cta"
    assert by_cls[AntigenClass.CTA][0].annotation.n_mutant_residues == 0

    # Viral peptides are all-UPPERCASE foreign
    assert len(by_cls[AntigenClass.VIRAL]) > 0
    assert by_cls[AntigenClass.VIRAL][0].annotation.wt_peptide == "none_viral"
    assert by_cls[AntigenClass.VIRAL][0].annotation.peptide_wt_lower_mut_UPPER.isupper()


def test_hw_cterm_overhang_snv_preserves_trailing_wt_residues():
    """Regression (#43): HW-aligned windows with an SNV 1-4 aa before the C-terminus keep WT trailing chars."""
    wt = "A" * 50 + "DEFGHIKLMNPQRSTVWYAC" + "K" * 80
    mut_win = "DEFGHIKLMNPQRSTVWFAC"  # Y->F at 3 aa before C-term of window
    proteome = ReferenceProteome.from_dict(wt_by_gene={"WIN1": [("ENSP_WIN1", wt)]})
    res = merge_sources(
        [SourceRecord("Isovar", "i_win", mut_win, "WIN1", AntigenClass.MISSENSE_SNV, protein_change="p.Y68F")],
        sample_id="S1",
    )
    p = res.proteins[0]
    p.alignment = align_protein_to_wt(p, proteome)
    ann = annotate_peptide("LMNPQRSTVWFAC", p, p.alignment)
    assert ann is not None
    assert ann.peptide_wt_lower_mut_UPPER == "lmnpqrstvwFac"
    assert ann.n_mutant_residues == 1
    assert ann.wt_peptide == "LMNPQRSTVWYAC"


def test_repeated_peptide_annotation_and_aligned_owner_priority():
    """Regression (#43): annotate_peptide selects somatic occurrence on repeats, and extract_target_peptides prefers aligned owners."""
    # Repeat #1 is pure WT ("ACDEFGHIK"); repeat #2 has R->K producing "ACDEFGHIK"
    wt = "MMMMMMMMMM" + "ACDEFGHIK" + "PPPPPPPPPP" + "ACDEFGHIR" + "SSSSSSSSSS"
    mut = "MMMMMMMMMM" + "ACDEFGHIK" + "PPPPPPPPPP" + "ACDEFGHIK" + "SSSSSSSSSS"
    proteome = ReferenceProteome.from_dict(wt_by_gene={"REP1": [("ENSP_REP1", wt)]})
    res = merge_sources(
        [SourceRecord("Isovar", "i_rep", mut, "REP1", AntigenClass.MISSENSE_SNV)],
        sample_id="S1",
    )
    p = res.proteins[0]
    p.alignment = align_protein_to_wt(p, proteome)
    peps = extract_target_peptides(res.proteins, proteome=proteome, min_length=9, max_length=9, wt_action="mark")
    hit = next(r for r in peps if r.peptide == "ACDEFGHIK")
    assert hit.annotation.protein_pos_1based == "30-38"
    assert hit.annotation.peptide_wt_lower_mut_UPPER == "acdefghiK"
    assert hit.annotation.n_mutant_residues == 1
    assert hit.n_flank.endswith("PPPPPPPPPP")
    assert hit.c_flank.startswith("SSSSSSSSSS")

    # Aligned owner beats unaligned novel_orf owner when both contain the same peptide
    wt_g = "MAGSVGLALCGQTLVVRGGSRFLATSIASSDDDSLKRLIKVEEEPPPQQRRLSTV"
    mut_g = "MAGSVGLALCGQTLVVRGGSRFLAKSIASSDDDSLKRLIKVEEEPPPQQRRLSTV"
    prot_g = ReferenceProteome.from_dict(wt_by_gene={"ALNG": [("ENSP_ALN", wt_g)]})
    res2 = merge_sources(
        [
            SourceRecord("LENS", "unaligned_1", "GGSRFLAKSIASS", "UNKNOWN_G", AntigenClass.MISSENSE_SNV),
            SourceRecord("Isovar", "aligned_1", mut_g, "ALNG", AntigenClass.MISSENSE_SNV),
        ],
        sample_id="S1",
        collapse_substrings=False,
    )
    for pr in res2.proteins:
        pr.alignment = align_protein_to_wt(pr, prot_g)
    # Put unaligned protein first explicitly
    ordered = sorted(res2.proteins, key=lambda x: 0 if x.alignment and x.alignment.mode == "novel_orf" else 1)
    peps2 = extract_target_peptides(ordered, proteome=prot_g, min_length=9, max_length=9)
    hit2 = next(r for r in peps2 if r.peptide == "SRFLAKSIA")
    assert hit2.annotation.wt_peptide == "SRFLATSIA"
    assert hit2.annotation.peptide_wt_lower_mut_UPPER == "srflaKsia"


def test_same_length_frameshift_tail_enforces_anchor_filter():
    """Regression (#43): equal-length WT+frameshift tail (ratio>=0.65) must not bypass >=6-aa anchor filtering."""
    wt = "M" + "ACDEFGHIKLMNPQRSTVWY" * 3 + "ACDEFGHIKLMNPQRSTVWY"  # 81 aa (61 WT + 20 WT tail)
    # Replace last 20 aa with equal-length frameshift tail having accidental single-letter matches (A, F, M)
    tail_fs = "AQWWWFQWWWMQWWWWWWWW"  # shares A at 0, F at 5, M at 10
    mut = wt[:61] + tail_fs
    assert len(mut) == len(wt)
    proteome = ReferenceProteome.from_dict(wt_by_gene={"EQFS": [("ENSP00000123456", wt)]})
    res = merge_sources(
        [
            SourceRecord(
                "Exacto",
                "ex_eqfs",
                mut,
                "EQFS",
                AntigenClass.FRAMESHIFT,
                event="ENSP00000123456.1:p.Ala62fsTer20",
            )
        ],
        sample_id="S1",
    )
    p = res.proteins[0]
    p.alignment = align_protein_to_wt(p, proteome)
    ann = annotate_peptide("QWWWFQWWW", p, p.alignment)
    assert ann is not None
    assert ann.peptide_wt_lower_mut_UPPER == "QWWWFQWWW"
    assert ann.n_mutant_residues == 9
    assert ann.wt_peptide == "none_novel_tail"


def test_fusion_preserves_donor_acceptor_orientation_and_short_windows():
    """Regression (#43): explicit ENSPs never swap donor/acceptor orientation; short 18-aa fusion windows align."""
    wt_donor = "M" + "QWEKRTYUIOPASDFGHJKL" + "ZZZZZZZZZZ"
    wt_acceptor = "M" + "XXXXXXXXXX" + "VBNMCVBNMKLJHGFDSAQW"
    # Short internal 18-aa fusion window: 9 aa from donor + 9 aa from acceptor
    short_fus = "UIOPASDFG" + "VBNMCVBNM"
    proteome = ReferenceProteome.from_dict(
        wt_by_gene={
            "EIF3K": [("ENSP00000111111", wt_donor)],
            "CYP39A1": [("ENSP00000222222", wt_acceptor)],
        }
    )
    res = merge_sources(
        [
            SourceRecord(
                "Exacto",
                "ex_fus",
                short_fus,
                "EIF3K--CYP39A1",
                AntigenClass.GENE_FUSION,
                event="ENSP00000111111:p.G17::ENSP00000222222:p.V12",
            )
        ],
        sample_id="S1",
    )
    p = res.proteins[0]
    p.alignment = align_protein_to_wt(p, proteome)
    assert p.alignment.mode == "fusion"
    assert p.alignment.wt_reference_id == "EIF3K--CYP39A1"
    ann = annotate_peptide("ASDFGVBNM", p, p.alignment)
    assert ann is not None
    assert ann.peptide_wt_lower_mut_UPPER == "asdfg|vbnm"
