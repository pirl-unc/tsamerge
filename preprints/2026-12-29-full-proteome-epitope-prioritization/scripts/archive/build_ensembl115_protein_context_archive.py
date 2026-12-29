"""Build complete Ensembl 115 peptide-to-protein and multi-context flanking archive
across ALL 6 cancer cell lines (COLO829, HCC1395, TC-797, 10-15, 14169, PER403),
unifying BOTH Non-CTA full-proteome Tier-B AND all 487 curated CTAs + NUTM1!

Outputs written to /Users/iskander/data/epitope_bench_cache/ensembl115_archive/:
  1. ensembl115_proteins.parquet
     - All 245,535 Ensembl 115 proteins: protein_id, transcript_id, gene_id,
       gene_symbol, is_cta, protein_length, seq_id
  2. peptide_to_seq_occurrences.parquet
     - Every (peptide, seq_id, start_pos, n_flank_15, c_flank_15) occurrence in
       Ensembl 115 for every union Tier-B peptide (Non-CTA + CTA + NUTM1)
  3. peptide_unique_flank_contexts.parquet
     - Every distinct (peptide, n_flank_15, c_flank_15) context with all source
       gene_ids, gene_symbols, protein_ids, counts, CTA flag, cell-line presence
       bitmask, and whether that exact (peptide, n_flank_15, c_flank_15) context
       was already scored in our primary cached tables.
  4. archive_summary.json
     - Exact statistics for reporting and planning multi-context flank re-scoring.
"""
from __future__ import annotations

import json
import multiprocessing as mp
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pyensembl

ROOT = Path("/Users/iskander/.gemini/antigravity-cli/brain/1ffbd476-1cb1-41af-8df4-fd509f6c08be")
SC = ROOT / "scratch"
CACHE = Path("/Users/iskander/data/epitope_bench_cache")
OUT_DIR = CACHE / "ensembl115_archive"
OUT_DIR.mkdir(parents=True, exist_ok=True)

CTA_GENES_TSV = SC / "cta_data" / "cta_study_genes.tsv"
STD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")

# Shared across forked workers (copy-on-write, zero pickling cost)
_TARGET_BY_LEN: dict[int, set[str]] = {}
_SEQ_LIST: list[tuple[int, str]] = []


def _scan_worker(chunk_bounds: tuple[int, int]) -> list[tuple[str, int, int, str, str]]:
    lo, hi = chunk_bounds
    t8 = _TARGET_BY_LEN[8]
    t9 = _TARGET_BY_LEN[9]
    t10 = _TARGET_BY_LEN[10]
    t11 = _TARGET_BY_LEN[11]
    t12 = _TARGET_BY_LEN[12]
    out: list[tuple[str, int, int, str, str]] = []
    append = out.append
    for seq_id, seq in _SEQ_LIST[lo:hi]:
        n = len(seq)
        if n < 8:
            continue
        for L, tset in ((8, t8), (9, t9), (10, t10), (11, t11), (12, t12)):
            if n < L:
                continue
            lim = n - L + 1
            for i in range(lim):
                sub = seq[i : i + L]
                if sub in tset:
                    nf = seq[0 if i < 15 else i - 15 : i]
                    cf = seq[i + L : i + L + 15]
                    append((sub, seq_id, i, nf, cf))
    return out


def main() -> None:
    t0 = time.perf_counter()

    # 1. Load CTA gene list + NUTM1
    cta_df = pd.read_csv(CTA_GENES_TSV, sep="\t")
    cta_gids = set(cta_df["gene_id"].astype(str))

    # 2. Collect ALL union Tier-B peptides + already-scored (peptide, n_flank, c_flank) primary contexts
    print("Loading union Tier-B peptides (Non-CTA + CTA + NUTM1) across all 6 cell lines...", flush=True)
    cell_sets: dict[str, set[str]] = {}
    scored_primary_ctx: set[tuple[str, str, str]] = set()
    scored_primary_10: set[tuple[str, str, str]] = set()  # HLApollo 10-aa
    scored_primary_8: set[tuple[str, str, str]] = set()   # Pepsickle 8-aa
    scored_primary_4: set[tuple[str, str, str]] = set()   # DeepTAP / ERAMER / CTSL 4-aa

    def add_scored_table(path: Path, cell_key: str) -> int:
        tbl = pq.read_table(path, columns=["peptide", "n_flank", "c_flank"])
        peps = tbl["peptide"].to_pylist()
        nfs = tbl["n_flank"].to_pylist()
        cfs = tbl["c_flank"].to_pylist()
        s = cell_sets.setdefault(cell_key, set())
        for p, nf, cf in zip(peps, nfs, cfs):
            p = str(p)
            nf = "" if nf is None else str(nf)
            cf = "" if cf is None else str(cf)
            s.add(p)
            scored_primary_ctx.add((p, nf[-15:], cf[:15]))
            scored_primary_10.add((p, nf[-10:], cf[:10]))
            scored_primary_8.add((p, nf[-8:], cf[:8]))
            scored_primary_4.add((p, nf[-4:], cf[:4]))
        return len(peps)

    sources = [
        ("COLO829", CACHE / "colo_hcc_full_proteome_v1/COLO829_full_noncta_base.parquet"),
        ("HCC1395", CACHE / "colo_hcc_full_proteome_v1/HCC1395_full_noncta_base.parquet"),
        ("TC-797", CACHE / "nut_full_proteome_v1/TC_797_full_noncta_base.parquet"),
        ("10-15", CACHE / "nut_full_proteome_v1/10_15_full_noncta_base.parquet"),
        ("14169", CACHE / "nut_full_proteome_v1/14169_full_noncta_base.parquet"),
        ("PER403", CACHE / "nut_full_proteome_v1/PER403_full_noncta_base.parquet"),
        ("COLO829", SC / "cta_data/COLO829_cta_tierB_all_scores.parquet"),
        ("HCC1395", SC / "cta_data/HCC1395_cta_tierB_all_scores.parquet"),
        ("TC-797", SC / "nut_blind_data/scored/TC_797_cta_tierB_base.parquet"),
        ("10-15", SC / "nut_blind_data/scored/10_15_cta_tierB_base.parquet"),
        ("14169", SC / "nut_blind_data/scored/14169_cta_tierB_base.parquet"),
        ("PER403", SC / "nut_blind_data/scored/PER403_cta_tierB_base.parquet"),
    ]
    for ck, p in sources:
        n = add_scored_table(p, ck)
        print(f"  loaded {p.name:42s} ({ck:7s}): {n:9,} rows", flush=True)

    all_peps: set[str] = set()
    for s in cell_sets.values():
        all_peps |= s

    for L in (8, 9, 10, 11, 12):
        _TARGET_BY_LEN[L] = {p for p in all_peps if len(p) == L}
    print(
        f"Union Tier-B peptides (Non-CTA + CTA): {len(all_peps):,} unique "
        f"(8:{len(_TARGET_BY_LEN[8]):,}, 9:{len(_TARGET_BY_LEN[9]):,}, 10:{len(_TARGET_BY_LEN[10]):,}, "
        f"11:{len(_TARGET_BY_LEN[11]):,}, 12:{len(_TARGET_BY_LEN[12]):,}) | "
        f"primary scored 15-aa contexts: {len(scored_primary_ctx):,} ({time.perf_counter()-t0:.1f}s)",
        flush=True,
    )

    # 3. Load ALL 245,535 Ensembl 115 protein metadata + unique sequences
    print("Loading Ensembl 115 protein metadata & FASTA...", flush=True)
    g = pyensembl.EnsemblRelease(115, species="human")
    fasta = g.protein_sequences.fasta_dictionary

    # Fast SQLite query directly from pyensembl's CDS table for protein_id -> transcript_id, gene_id, gene_name
    conn = g.db.connection
    cur = conn.cursor()
    cur.execute(
        """
        SELECT DISTINCT protein_id, transcript_id, gene_id, gene_name
        FROM CDS
        WHERE protein_id IS NOT NULL AND protein_id != ''
        """
    )
    meta_rows = cur.fetchall()
    pid_to_meta = {str(r[0]).split(".")[0]: (str(r[1]), str(r[2]), str(r[3] or "")) for r in meta_rows}
    for r in meta_rows:
        if str(r[3] or "").upper() == "NUTM1":
            cta_gids.add(str(r[2]))

    seq_to_id: dict[str, int] = {}
    prot_records = []
    seq_id_to_meta: dict[int, list[tuple[str, str, str, int]]] = defaultdict(list)

    for pid, raw_seq in fasta.items():
        seq = raw_seq.strip().upper()
        sid = seq_to_id.get(seq)
        if sid is None:
            sid = len(seq_to_id)
            seq_to_id[seq] = sid
            _SEQ_LIST.append((sid, seq))
        pid_base = str(pid).split(".")[0]
        tid, gid, gsym = pid_to_meta.get(pid_base, ("", "", ""))
        is_cta = 1 if gid in cta_gids else 0
        prot_records.append((pid_base, tid, gid, gsym, is_cta, len(seq), sid))
        seq_id_to_meta[sid].append((pid_base, gid, gsym, is_cta))

    prot_df = pd.DataFrame(
        prot_records,
        columns=["protein_id", "transcript_id", "gene_id", "gene_symbol", "is_cta", "protein_length", "seq_id"],
    )
    prot_df["is_cta"] = prot_df["is_cta"].astype(np.int8)
    prot_df["protein_length"] = prot_df["protein_length"].astype(np.int32)
    prot_df["seq_id"] = prot_df["seq_id"].astype(np.int32)
    prot_df.to_parquet(OUT_DIR / "ensembl115_proteins.parquet", index=False)
    print(
        f"Indexed {len(prot_df):,} Ensembl 115 proteins -> {len(_SEQ_LIST):,} unique sequences "
        f"({sum(len(s) for _, s in _SEQ_LIST):,} unique AA) in {time.perf_counter()-t0:.1f}s",
        flush=True,
    )

    # 4. Parallel scan across 8 forked CPU cores
    n_workers = min(8, os.cpu_count() or 4)
    n_seq = len(_SEQ_LIST)
    n_chunks = n_workers * 8
    bounds = [((n_seq * k) // n_chunks, (n_seq * (k + 1)) // n_chunks) for k in range(n_chunks)]
    print(f"Scanning {n_seq:,} unique Ensembl 115 sequences on {n_workers} forked workers...", flush=True)
    t_scan = time.perf_counter()
    ctx = mp.get_context("fork")
    all_occ: list[tuple[str, int, int, str, str]] = []
    with ctx.Pool(n_workers) as pool:
        for part in pool.imap_unordered(_scan_worker, bounds):
            all_occ.extend(part)
    print(f"Scan finished: {len(all_occ):,} (peptide, unique_seq, pos) occurrences in {time.perf_counter()-t_scan:.1f}s", flush=True)

    # 5. Save normalized occurrence table
    occ_df = pd.DataFrame(all_occ, columns=["peptide", "seq_id", "start_pos", "n_flank_15", "c_flank_15"])
    occ_df["seq_id"] = occ_df["seq_id"].astype(np.int32)
    occ_df["start_pos"] = occ_df["start_pos"].astype(np.int32)
    occ_df.to_parquet(OUT_DIR / "peptide_to_seq_occurrences.parquet", index=False)

    # 6. Aggregate to unique (peptide, n_flank_15, c_flank_15) contexts + protein/gene provenance
    print("Aggregating unique flanking contexts & mapping protein/gene provenance...", flush=True)
    t_agg = time.perf_counter()
    ctx_to_sids: dict[tuple[str, str, str], set[int]] = defaultdict(set)
    pep_ctx15_cnt: dict[str, set[tuple[str, str]]] = defaultdict(set)
    pep_ctx10_cnt: dict[str, set[tuple[str, str]]] = defaultdict(set)
    pep_ctx8_cnt: dict[str, set[tuple[str, str]]] = defaultdict(set)
    pep_ctx4_cnt: dict[str, set[tuple[str, str]]] = defaultdict(set)
    pep_seq_cnt: dict[str, set[int]] = defaultdict(set)

    for p, sid, _pos, nf, cf in all_occ:
        ctx_to_sids[(p, nf, cf)].add(sid)
        pep_ctx15_cnt[p].add((nf, cf))
        pep_ctx10_cnt[p].add((nf[-10:], cf[:10]))
        pep_ctx8_cnt[p].add((nf[-8:], cf[:8]))
        pep_ctx4_cnt[p].add((nf[-4:], cf[:4]))
        pep_seq_cnt[p].add(sid)

    n_peps_mapped = len(pep_ctx15_cnt)
    n_peps_gt1_seq = sum(1 for s in pep_seq_cnt.values() if len(s) > 1)
    n_peps_gt1_ctx15 = sum(1 for s in pep_ctx15_cnt.values() if len(s) > 1)
    n_peps_gt1_ctx10 = sum(1 for s in pep_ctx10_cnt.values() if len(s) > 1)
    n_peps_gt1_ctx8 = sum(1 for s in pep_ctx8_cnt.values() if len(s) > 1)
    n_peps_gt1_ctx4 = sum(1 for s in pep_ctx4_cnt.values() if len(s) > 1)

    tot_ctx15 = len(ctx_to_sids)
    tot_ctx10 = sum(len(s) for s in pep_ctx10_cnt.values())
    tot_ctx8 = sum(len(s) for s in pep_ctx8_cnt.values())
    tot_ctx4 = sum(len(s) for s in pep_ctx4_cnt.values())

    # Count distinct NEW (unscored) contexts at each flank radius!
    new_ctx15 = sum(1 for k in ctx_to_sids if k not in scored_primary_ctx)
    all_ctx10_keys = {(p, nf, cf) for p, s in pep_ctx10_cnt.items() for nf, cf in s}
    all_ctx8_keys = {(p, nf, cf) for p, s in pep_ctx8_cnt.items() for nf, cf in s}
    all_ctx4_keys = {(p, nf, cf) for p, s in pep_ctx4_cnt.items() for nf, cf in s}
    new_ctx10 = len(all_ctx10_keys - scored_primary_10)
    new_ctx8 = len(all_ctx8_keys - scored_primary_8)
    new_ctx4 = len(all_ctx4_keys - scored_primary_4)

    # Build context summary table
    c_colo = cell_sets["COLO829"]
    c_hcc = cell_sets["HCC1395"]
    c_797 = cell_sets["TC-797"]
    c_1015 = cell_sets["10-15"]
    c_14169 = cell_sets["14169"]
    c_403 = cell_sets["PER403"]

    rows = []
    for (p, nf, cf), sids in ctx_to_sids.items():
        pids = []
        gids = set()
        gsyms = set()
        any_cta = 0
        for sid in sids:
            for pid, gid, gsym, is_cta in seq_id_to_meta[sid]:
                pids.append(pid)
                if gid:
                    gids.add(gid)
                if gsym:
                    gsyms.add(gsym)
                if is_cta:
                    any_cta = 1
        mask = (
            (1 if p in c_colo else 0)
            | (2 if p in c_hcc else 0)
            | (4 if p in c_797 else 0)
            | (8 if p in c_1015 else 0)
            | (16 if p in c_14169 else 0)
            | (32 if p in c_403 else 0)
        )
        rows.append((
            p,
            nf,
            cf,
            len(pids),
            len(gids),
            any_cta,
            1 if (p, nf, cf) in scored_primary_ctx else 0,
            mask,
            ",".join(sorted(gids)),
            ",".join(sorted(gsyms)),
            ",".join(sorted(pids)),
        ))

    ctx_df = pd.DataFrame(
        rows,
        columns=[
            "peptide",
            "n_flank_15",
            "c_flank_15",
            "n_proteins",
            "n_genes",
            "any_cta_gene",
            "in_primary_scored",
            "cell_line_mask",
            "gene_ids",
            "gene_symbols",
            "protein_ids",
        ],
    )
    ctx_df["n_proteins"] = ctx_df["n_proteins"].astype(np.int16)
    ctx_df["n_genes"] = ctx_df["n_genes"].astype(np.int16)
    ctx_df["any_cta_gene"] = ctx_df["any_cta_gene"].astype(np.int8)
    ctx_df["in_primary_scored"] = ctx_df["in_primary_scored"].astype(np.int8)
    ctx_df["cell_line_mask"] = ctx_df["cell_line_mask"].astype(np.uint8)
    ctx_df.to_parquet(OUT_DIR / "peptide_unique_flank_contexts.parquet", index=False)

    summary = {
        "ensembl_release": 115,
        "n_ensembl_proteins": int(len(prot_df)),
        "n_unique_protein_sequences": int(len(_SEQ_LIST)),
        "n_union_tierB_peptides_incl_cta": int(len(all_peps)),
        "n_peptides_mapped_in_ensembl115": int(n_peps_mapped),
        "n_total_unique_seq_occurrences": int(len(all_occ)),
        "n_peptides_in_gt1_unique_seq": int(n_peps_gt1_seq),
        "n_peptides_in_gt1_flank15_context": int(n_peps_gt1_ctx15),
        "n_peptides_in_gt1_flank10_context": int(n_peps_gt1_ctx10),
        "n_peptides_in_gt1_flank8_context": int(n_peps_gt1_ctx8),
        "n_peptides_in_gt1_flank4_context": int(n_peps_gt1_ctx4),
        "total_distinct_flank15_contexts": int(tot_ctx15),
        "total_distinct_flank10_contexts": int(tot_ctx10),
        "total_distinct_flank8_contexts": int(tot_ctx8),
        "total_distinct_flank4_contexts": int(tot_ctx4),
        "already_scored_primary_flank15_contexts": int(tot_ctx15 - new_ctx15),
        "new_unscored_flank15_contexts": int(new_ctx15),
        "new_unscored_flank10_contexts": int(new_ctx10),
        "new_unscored_flank8_contexts": int(new_ctx8),
        "new_unscored_flank4_contexts": int(new_ctx4),
        "cell_line_mask_bits": {
            "1": "COLO829",
            "2": "HCC1395",
            "4": "TC-797",
            "8": "10-15",
            "16": "14169",
            "32": "PER403",
        },
        "elapsed_sec": round(time.perf_counter() - t0, 1),
    }
    (OUT_DIR / "archive_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2), flush=True)
    print(f"Done in {time.perf_counter()-t0:.1f}s (agg: {time.perf_counter()-t_agg:.1f}s)", flush=True)


if __name__ == "__main__":
    import os
    main()
