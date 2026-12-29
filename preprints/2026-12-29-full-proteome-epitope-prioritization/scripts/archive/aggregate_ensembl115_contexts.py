"""Fast vectorized aggregation of peptide_unique_flank_contexts.parquet and archive_summary.json
from already-built ensembl115_proteins.parquet and peptide_to_seq_occurrences.parquet.
"""
from __future__ import annotations

import gc
import json
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ROOT = Path("/Users/iskander/.gemini/antigravity-cli/brain/1ffbd476-1cb1-41af-8df4-fd509f6c08be")
SC = ROOT / "scratch"
CACHE = Path("/Users/iskander/data/epitope_bench_cache")
OUT_DIR = CACHE / "ensembl115_archive"


def main() -> None:
    t0 = time.perf_counter()

    # 1. Load primary scored (peptide, n_flank, c_flank) contexts + cell-line membership
    cell_sets: dict[str, set[str]] = {}
    scored_15: set[tuple[str, str, str]] = set()
    scored_10: set[tuple[str, str, str]] = set()
    scored_8: set[tuple[str, str, str]] = set()
    scored_4: set[tuple[str, str, str]] = set()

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
        tbl = pq.read_table(p, columns=["peptide", "n_flank", "c_flank"])
        peps = tbl["peptide"].to_pylist()
        nfs = tbl["n_flank"].to_pylist()
        cfs = tbl["c_flank"].to_pylist()
        s = cell_sets.setdefault(ck, set())
        for pep, nf, cf in zip(peps, nfs, cfs):
            pep = str(pep)
            nf = "" if nf is None else str(nf)
            cf = "" if cf is None else str(cf)
            s.add(pep)
            scored_15.add((pep, nf[-15:], cf[:15]))
            scored_10.add((pep, nf[-10:], cf[:10]))
            scored_8.add((pep, nf[-8:], cf[:8]))
            scored_4.add((pep, nf[-4:], cf[:4]))

    all_peps = set().union(*cell_sets.values())
    print(f"Loaded {len(all_peps):,} union peptides, {len(scored_15):,} primary 15-aa contexts ({time.perf_counter()-t0:.1f}s)", flush=True)

    # 2. Load protein table -> seq_id map
    prot_df = pd.read_parquet(OUT_DIR / "ensembl115_proteins.parquet")
    seq_meta: dict[int, list[tuple[str, str, str, int]]] = defaultdict(list)
    for r in prot_df.itertuples(index=False):
        seq_meta[int(r.seq_id)].append((str(r.protein_id), str(r.gene_id), str(r.gene_symbol), int(r.is_cta)))
    n_proteins_total = len(prot_df)
    n_unique_seqs = int(prot_df["seq_id"].nunique())
    del prot_df

    # 3. Load occurrence table and deduplicate fast in PyArrow/Pandas
    occ = pd.read_parquet(OUT_DIR / "peptide_to_seq_occurrences.parquet", columns=["peptide", "seq_id", "n_flank_15", "c_flank_15"])
    n_total_occ = len(occ)
    print(f"Loaded {n_total_occ:,} occurrences ({time.perf_counter()-t0:.1f}s)", flush=True)

    # Count peptides in >1 unique protein seq
    n_peps_mapped = int(occ["peptide"].nunique())
    seq_per_pep = occ[["peptide", "seq_id"]].drop_duplicates().groupby("peptide", sort=False).size()
    n_peps_gt1_seq = int((seq_per_pep > 1).sum())
    del seq_per_pep
    gc.collect()

    # Deduplicate to unique (peptide, n_flank_15, c_flank_15, seq_id) first (eliminates tandem repeats per seq)
    u_ctx_seq = occ.drop_duplicates(["peptide", "n_flank_15", "c_flank_15", "seq_id"]).reset_index(drop=True)
    del occ
    gc.collect()
    print(f"Unique (peptide, n_flank_15, c_flank_15, seq_id): {len(u_ctx_seq):,} ({time.perf_counter()-t0:.1f}s)", flush=True)

    # Unique 15-aa contexts
    u15 = u_ctx_seq[["peptide", "n_flank_15", "c_flank_15"]].drop_duplicates().reset_index(drop=True)
    tot_ctx15 = len(u15)
    c15_per_pep = u15.groupby("peptide", sort=False).size()
    n_peps_gt1_ctx15 = int((c15_per_pep > 1).sum())
    del c15_per_pep

    # Unique 10-aa, 8-aa, 4-aa contexts (derived straight from u15 — only ~5-6M rows!)
    def radius_stats(u15_df: pd.DataFrame, rad: int, scored_set: set[tuple[str, str, str]]) -> tuple[int, int, int]:
        tmp = pd.DataFrame({
            "peptide": u15_df["peptide"],
            "nf": u15_df["n_flank_15"].str.slice(-rad),
            "cf": u15_df["c_flank_15"].str.slice(0, rad),
        }).drop_duplicates()
        tot = len(tmp)
        gt1 = int((tmp.groupby("peptide", sort=False).size() > 1).sum())
        n_scored = sum(1 for k in zip(tmp["peptide"], tmp["nf"], tmp["cf"]) if k in scored_set)
        return tot, gt1, tot - n_scored

    tot_ctx10, n_peps_gt1_ctx10, new_ctx10 = radius_stats(u15, 10, scored_10)
    tot_ctx8, n_peps_gt1_ctx8, new_ctx8 = radius_stats(u15, 8, scored_8)
    tot_ctx4, n_peps_gt1_ctx4, new_ctx4 = radius_stats(u15, 4, scored_4)
    in_prim_15 = np.fromiter(
        (1 if k in scored_15 else 0 for k in zip(u15["peptide"], u15["n_flank_15"], u15["c_flank_15"])),
        dtype=np.int8,
        count=tot_ctx15,
    )
    new_ctx15 = int((in_prim_15 == 0).sum())
    print(
        f"Distinct contexts: 15aa={tot_ctx15:,} (new={new_ctx15:,}), 10aa={tot_ctx10:,} (new={new_ctx10:,}), "
        f"8aa={tot_ctx8:,} (new={new_ctx8:,}), 4aa={tot_ctx4:,} (new={new_ctx4:,}) ({time.perf_counter()-t0:.1f}s)",
        flush=True,
    )

    # Aggregate protein_ids, gene_ids, gene_symbols per unique (peptide, n_flank_15, c_flank_15)
    # Assign integer ctx_id via merge/sort for O(N) C-speed grouping
    u15["ctx_id"] = np.arange(tot_ctx15, dtype=np.int32)
    m = u_ctx_seq.merge(u15, on=["peptide", "n_flank_15", "c_flank_15"], how="left")
    m = m.sort_values("ctx_id", kind="mergesort")
    cids = m["ctx_id"].to_numpy(np.int32)
    sids = m["seq_id"].to_numpy(np.int32)
    del u_ctx_seq, m
    gc.collect()

    splits = np.flatnonzero(np.diff(cids)) + 1
    starts = np.concatenate(([0], splits))
    ends = np.concatenate((splits, [len(cids)]))

    n_prots_arr = np.empty(tot_ctx15, dtype=np.int16)
    n_genes_arr = np.empty(tot_ctx15, dtype=np.int16)
    any_cta_arr = np.zeros(tot_ctx15, dtype=np.int8)
    gids_out: list[str] = [""] * tot_ctx15
    gsyms_out: list[str] = [""] * tot_ctx15
    pids_out: list[str] = [""] * tot_ctx15

    for idx in range(tot_ctx15):
        lo, hi = int(starts[idx]), int(ends[idx])
        pids = []
        gids = set()
        gsyms = set()
        cta = 0
        for sid in sids[lo:hi]:
            for pid, gid, gsym, is_cta in seq_meta[int(sid)]:
                pids.append(pid)
                if gid:
                    gids.add(gid)
                if gsym:
                    gsyms.add(gsym)
                if is_cta:
                    cta = 1
        n_prots_arr[idx] = min(len(pids), 32767)
        n_genes_arr[idx] = min(len(gids), 32767)
        any_cta_arr[idx] = cta
        gids_out[idx] = ",".join(sorted(gids))
        gsyms_out[idx] = ",".join(sorted(gsyms))
        pids_out[idx] = ",".join(sorted(pids))

    c_colo, c_hcc = cell_sets["COLO829"], cell_sets["HCC1395"]
    c_797, c_1015, c_14169, c_403 = cell_sets["TC-797"], cell_sets["10-15"], cell_sets["14169"], cell_sets["PER403"]
    mask_arr = np.fromiter(
        (
            (1 if p in c_colo else 0)
            | (2 if p in c_hcc else 0)
            | (4 if p in c_797 else 0)
            | (8 if p in c_1015 else 0)
            | (16 if p in c_14169 else 0)
            | (32 if p in c_403 else 0)
            for p in u15["peptide"]
        ),
        dtype=np.uint8,
        count=tot_ctx15,
    )

    u15 = u15.drop(columns=["ctx_id"])
    u15["n_proteins"] = n_prots_arr
    u15["n_genes"] = n_genes_arr
    u15["any_cta_gene"] = any_cta_arr
    u15["in_primary_scored"] = in_prim_15
    u15["cell_line_mask"] = mask_arr
    u15["gene_ids"] = gids_out
    u15["gene_symbols"] = gsyms_out
    u15["protein_ids"] = pids_out
    u15.to_parquet(OUT_DIR / "peptide_unique_flank_contexts.parquet", index=False)

    # Also quantify how many distinct contexts exist in >1 gene vs same-gene isoforms!
    n_new_multigene = int(((u15["in_primary_scored"] == 0) & (u15["n_genes"] >= 1)).sum())
    n_peps_any_cta = int(u15.loc[u15["any_cta_gene"] == 1, "peptide"].nunique())

    summary = {
        "ensembl_release": 115,
        "n_ensembl_proteins": int(n_proteins_total),
        "n_unique_protein_sequences": int(n_unique_seqs),
        "n_union_tierB_peptides_incl_cta": int(len(all_peps)),
        "n_peptides_mapped_in_ensembl115": int(n_peps_mapped),
        "n_peptides_mapping_to_cta_or_nutm1": int(n_peps_any_cta),
        "n_total_unique_seq_occurrences": int(n_total_occ),
        "n_peptides_in_gt1_unique_seq": int(n_peps_gt1_seq),
        "pct_peptides_in_gt1_unique_seq": round(100.0 * n_peps_gt1_seq / max(n_peps_mapped, 1), 2),
        "n_peptides_in_gt1_flank15_context": int(n_peps_gt1_ctx15),
        "pct_peptides_in_gt1_flank15_context": round(100.0 * n_peps_gt1_ctx15 / max(n_peps_mapped, 1), 2),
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


if __name__ == "__main__":
    main()
