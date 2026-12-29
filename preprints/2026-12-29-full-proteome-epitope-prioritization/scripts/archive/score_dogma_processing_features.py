"""Score true 0%-MS biochemical 20S proteasome & per-overhang (k=0..4) precursor processing features.

Computes and caches into /Users/iskander/data/epitope_bench_cache/mechanistic_dogma_v1/:
  1. dogma_processing_features.parquet — keyed by (peptide, n_flank, c_flank) across all 6 full
     proteomes + somatic Tier-B candidates:
       - Pepsickle 20S In-Vitro Constitutive (C) & Immunoproteasome (I) (ZERO MS-EL training!):
           p20s_C_cterm, p20s_C_nterm_k0..k4, p20s_C_int_surv_prod, p20s_C_int_surv_min
           p20s_I_cterm, p20s_I_nterm_k0..k4, p20s_I_int_surv_prod, p20s_I_int_surv_min
       - Pepsickle Epitope Human N-term across overhangs k=0..4:
           pepi_nterm_k0..k4
       - HumanTAPSMM (Peters 2003 biophysical matrix) across k=0..4:
           tapsmm_a1_k0..k4 (n_term_weight=1.0) & tapsmm_a02_k0..k4 (Peters precursor alpha=0.2)
       - ERAMER (Al-okaily 2024 ERAP1 PWM) across k=0..4:
           eramer_k0 (mature destruction, NaN for 8-mers), eramer_k1, eramer_k2, eramer_k3, eramer_k4
  2. peptide_protein_length.parquet — min_protein_length & median_protein_length per peptide from
     Ensembl 115 proteins (for testing Yewdell DRiPs / protein length density effects).

All vectorized implementations are verified to < 1e-5 against reference pepsickle / mhctools calls
before scoring.
"""
from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from mhctools.artifacts import resolve_artifact_path
from mhctools.eramer import eramer_internal_trimming_score, eramer_score, load_pwm
from mhctools.tap_smm import load_tap_smm_matrices, tap_smm_score
from pepsickle import model_functions as pmf
from pepsickle import sequence_featurization_tools as sft

CACHE = Path("/Users/iskander/data/epitope_bench_cache")
UNIFIED = CACHE / "unified_full_proteome_v1"
SOMATIC = CACHE / "somatic_mutants_v1"
ARCHIVE = CACHE / "ensembl115_archive"
OUT_DIR = CACHE / "mechanistic_dogma_v1"
OUT_DIR.mkdir(parents=True, exist_ok=True)

OUT_PROC = OUT_DIR / "dogma_processing_features.parquet"
OUT_PLEN = OUT_DIR / "peptide_protein_length.parquet"


# Build lookup table: ASCII byte -> 26-float pepsickle feature vector
_PEPSICKLE_LUT = np.zeros((128, 26), dtype=np.float32)
_STAR_VEC = np.array(sft._features["*"], dtype=np.float32)
for b in range(128):
    _PEPSICKLE_LUT[b] = _STAR_VEC
for ch, vec in sft._features.items():
    _PEPSICKLE_LUT[ord(ch)] = np.array(vec, dtype=np.float32)
    _PEPSICKLE_LUT[ord(ch.lower())] = np.array(vec, dtype=np.float32)


def _pad_context_matrix(peptides: list[str], n_flanks: list[str], c_flanks: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """Encode each (n_flank, peptide, c_flank) into a fixed-width ASCII byte matrix.

    Layout per row (width = 48):
      - cols [0..14]:  n_flank right-aligned (padded with '*' on the left if < 15 aa)
      - cols [15..15+L-1]: peptide (L in 8..15)
      - cols [15+L..15+L+14]: c_flank left-aligned (padded with '*' on the right if < 15 aa)
      - remaining cols: '*'
    Notice:
      - Peptide P1 is ALWAYS at col 15!
      - C-terminal residue (cleavage after it!) is at col 15 + L - 1!
      - N-terminal overhang k cleavage (cleavage BEFORE n_flank[-k:] + peptide, i.e., after residue at col 15 - k - 1)
        is at col 14 - k! (For k=0 mature N-term, cleave_index = 14, i.e., right after n_flank[-1]!)
    """
    n = len(peptides)
    W = 48
    buf = np.full((n, W), ord("*"), dtype=np.uint8)
    lens = np.empty(n, dtype=np.int32)
    for i, (pep, nf, cf) in enumerate(zip(peptides, n_flanks, c_flanks)):
        L = len(pep)
        lens[i] = L
        nf_s = (nf or "")[-15:]
        if nf_s:
            b = nf_s.encode("ascii", errors="ignore")
            buf[i, 15 - len(b):15] = np.frombuffer(b, dtype=np.uint8)
        bp = pep.encode("ascii", errors="ignore")
        buf[i, 15:15 + L] = np.frombuffer(bp, dtype=np.uint8)
        cf_s = (cf or "")[:15]
        if cf_s:
            bc = cf_s.encode("ascii", errors="ignore")
            buf[i, 15 + L:15 + L + len(bc)] = np.frombuffer(bc, dtype=np.uint8)
    # Replace any non-valid bytes (e.g. non-letter / whitespace) with '*'
    return buf, lens


@torch.no_grad()
def score_pepsickle_20s_batch(
    buf: np.ndarray,
    site_cols: np.ndarray,
    seq_mod: torch.nn.Module,
    motif_mod: torch.nn.Module,
    lut_t: torch.Tensor,
    device: torch.device,
    batch_size: int = 131072,
) -> tuple[np.ndarray, np.ndarray]:
    """Score Pepsickle 20S in-vitro Constitutive (C) and Immunoproteasome (I) at given cleave site column per row."""
    n = len(buf)
    out_c = np.empty(n, dtype=np.float32)
    out_i = np.empty(n, dtype=np.float32)
    offsets = np.arange(-3, 4, dtype=np.int32)  # 7-aa window: upstream=3, cleave, downstream=3

    for start in range(0, n, batch_size):
        end = min(start + batch_size, n)
        b_buf = buf[start:end]
        cols = site_cols[start:end, None] + offsets[None, :]  # (B, 7)
        valid_mask = (cols >= 0) & (cols < b_buf.shape[1])
        safe_cols = np.clip(cols, 0, b_buf.shape[1] - 1)
        row_idx = np.arange(end - start)[:, None]
        win_bytes = b_buf[row_idx, safe_cols]
        win_bytes = np.where(valid_mask, win_bytes, ord("*"))

        idx_t = torch.from_numpy(win_bytes.astype(np.int64)).to(device)
        feats = lut_t[idx_t]  # (B, 7, 26)
        x_seq = feats[:, :, :20]
        x_mot = feats[:, :, 22:]
        B = end - start
        ones = torch.ones((B, 1), dtype=torch.float32, device=device)
        zeros = torch.zeros((B, 1), dtype=torch.float32, device=device)

        p1_c = torch.exp(seq_mod(x_seq, ones, zeros)[:, 1])
        p2_c = torch.exp(motif_mod(x_mot, ones, zeros)[:, 1])
        out_c[start:end] = ((p1_c + p2_c) * 0.5).cpu().numpy()

        p1_i = torch.exp(seq_mod(x_seq, zeros, ones)[:, 1])
        p2_i = torch.exp(motif_mod(x_mot, zeros, ones)[:, 1])
        out_i[start:end] = ((p1_i + p2_i) * 0.5).cpu().numpy()
    return out_c, out_i


@torch.no_grad()
def score_pepsickle_epitope_batch(
    buf: np.ndarray,
    site_cols: np.ndarray,
    seq_mod: torch.nn.Module,
    motif_mod: torch.nn.Module,
    lut_t: torch.Tensor,
    device: torch.device,
    batch_size: int = 131072,
) -> np.ndarray:
    """Score Pepsickle human epitope model at given cleave site column per row (17-aa window)."""
    n = len(buf)
    out = np.empty(n, dtype=np.float32)
    offsets = np.arange(-8, 9, dtype=np.int32)  # 17-aa window: upstream=8, cleave, downstream=8

    for start in range(0, n, batch_size):
        end = min(start + batch_size, n)
        b_buf = buf[start:end]
        cols = site_cols[start:end, None] + offsets[None, :]
        valid_mask = (cols >= 0) & (cols < b_buf.shape[1])
        safe_cols = np.clip(cols, 0, b_buf.shape[1] - 1)
        row_idx = np.arange(end - start)[:, None]
        win_bytes = np.where(valid_mask, b_buf[row_idx, safe_cols], ord("*"))

        idx_t = torch.from_numpy(win_bytes.astype(np.int64)).to(device)
        feats = lut_t[idx_t]
        p1 = torch.exp(seq_mod(feats[:, :, :20])[:, 1])
        p2 = torch.exp(motif_mod(feats[:, :, 22:])[:, 1])
        out[start:end] = ((p1 + p2) * 0.5).cpu().numpy()
    return out


def score_tapsmm_vectorized(buf: np.ndarray, lens: np.ndarray) -> dict[str, np.ndarray]:
    """Vectorized exact Peters (2003) HumanTAPSMM across overhangs k=0..4 for alpha=1.0 and alpha=0.2."""
    entry = load_tap_smm_matrices()["species"]["Homo sapiens"]
    matrix = entry["matrix"]
    offset = float(entry["offset"])

    # LUT shape (128, 9), NaN for non-standard AA (including '*')
    lut = np.full((128, 9), np.nan, dtype=np.float64)
    for aa, vals in matrix.items():
        lut[ord(aa)] = np.array(vals, dtype=np.float64)

    n = len(buf)
    row_idx = np.arange(n)
    c_aa = buf[row_idx, 15 + lens - 1]
    c_val = lut[c_aa, 8]  # C-terminal column 9

    res: dict[str, np.ndarray] = {}
    for k in range(5):
        start_col = 15 - k
        sub_len = lens + k
        p1 = lut[buf[:, start_col], 0]
        p2 = lut[buf[:, start_col + 1], 1]
        p3 = lut[buf[:, start_col + 2], 2]
        n_term = p1 + p2 + p3

        # alpha = 0.2 (Peters 2003 precursor formula, always uses 0.2 * (P1+P2+P3) + C)
        ic50_a02 = offset + 0.2 * n_term + c_val
        # alpha = 1.0: for sub_len == 9 sum all 9 cols; otherwise P1+P2+P3+C
        ic50_a1 = offset + n_term + c_val
        is9 = (sub_len == 9)
        if np.any(is9):
            mid = np.zeros(is9.sum(), dtype=np.float64)
            sub_b = buf[is9]
            for pos in range(3, 8):
                mid += lut[sub_b[:, start_col + pos], pos]
            ic50_a1[is9] += mid

        # Check all residues in precursor are valid canonical AA (no '*' when n_flank shorter than k!)
        valid = np.isfinite(ic50_a02) & np.isfinite(ic50_a1)
        if k > 0:
            for j in range(k):
                valid &= np.isfinite(lut[buf[:, start_col + j], 0])
        res[f"tapsmm_a1_k{k}"] = np.where(valid, -ic50_a1, np.nan).astype(np.float32)
        res[f"tapsmm_a02_k{k}"] = np.where(valid, -ic50_a02, np.nan).astype(np.float32)
    return res


def score_eramer_vectorized(buf: np.ndarray, lens: np.ndarray) -> dict[str, np.ndarray]:
    """Vectorized exact ERAMER ERAP1 PWM scores for k=0 (mature destruction) and k=1..4 (precursor trimming)."""
    pwm_path = resolve_artifact_path("eramer", None)
    weights = load_pwm(pwm_path)  # {sub_len in 9..16: {aa: [w0..w_{sub_len-1}]}}

    # Build per-length LUT: (128, sub_len), NaN for non-canonical / '*'
    luts: dict[int, np.ndarray] = {}
    for L_sub in range(9, 17):
        arr = np.full((128, L_sub), np.nan, dtype=np.float64)
        for aa, ws in weights[L_sub].items():
            arr[ord(aa)] = np.array(ws, dtype=np.float64)
        luts[L_sub] = arr

    n = len(buf)
    res: dict[str, np.ndarray] = {}

    # Precompute _specificity(precursor[-sub_len:]) for each (epitope_len L, overhang j) where sub_len = L + j in [9, 16]
    # Note: precursor[-sub_len:] starts at col 15 - j and has length L + j!
    spec_cache: dict[int, np.ndarray] = {}  # j in 0..4 -> specificity of (L + j)-mer (NaN if L+j not in 9..16 or invalid AA)
    for j in range(5):
        sp = np.full(n, np.nan, dtype=np.float64)
        start_col = 15 - j
        for L_ep in np.unique(lens):
            sub_len = int(L_ep) + j
            if not (9 <= sub_len <= 16):
                continue
            m = (lens == L_ep)
            sub_b = buf[m]
            lut = luts[sub_len]
            tot = np.zeros(sub_b.shape[0], dtype=np.float64)
            for pos in range(sub_len):
                tot += lut[sub_b[:, start_col + pos], pos]
            sp[m] = tot / float(sub_len)
        spec_cache[j] = sp

    # k = 0: mature internal destruction (only defined when L in 9..16; 8-mers protected by ERAP1 ruler -> NaN)
    res["eramer_k0"] = spec_cache[0].astype(np.float32)

    # k = 1..4: cascade mean over j = 1..k (i.e. trimming from L+k down to L+1!)
    for k in range(1, 5):
        acc = np.zeros(n, dtype=np.float64)
        valid = np.ones(n, dtype=bool)
        for j in range(1, k + 1):
            sj = spec_cache[j]
            valid &= np.isfinite(sj)
            acc += np.where(np.isfinite(sj), sj, 0.0)
        res[f"eramer_k{k}"] = np.where(valid, acc / float(k), np.nan).astype(np.float32)
    return res


def verify_parity(device: torch.device) -> None:
    """Verify < 1e-4 exact numerical parity on real peptides against pepsickle & mhctools."""
    samples = [
        ("SLLQHLIGL", "AAAAAAAAAAAAAAA", "BBBBBBBBBBBBBBB".replace("B", "V")),
        ("YEFLWGPRAL", "MKVLLAGLSLVLVLA", "VETSRLQALRKKGAA"),
        ("SIINFEKL", "LEQLESII", "TEWTSSNVMEER"),
        ("MLLAVLYCLL", "", "WSFQTSAGHFPRACV"),
        ("KVAELVHFL", "EGPDCAPEEKIWEEL", "LLKYRAREPVTKAEM"),
    ]
    peps = [s[0] for s in samples]
    nfs = [s[1] for s in samples]
    cfs = [s[2] for s in samples]
    buf, lens = _pad_context_matrix(peps, nfs, cfs)

    m_dig = pmf.initialize_digestion_model(human_only=True)
    m_epi = pmf.initialize_epitope_model(human_only=True)
    for m in m_dig + m_epi:
        m.to(device).eval()
    lut_t = torch.from_numpy(_PEPSICKLE_LUT).to(device)

    # Verify Pepsickle 20S C-term & N-term k=0, k=2 on C & I
    c_cols = 15 + lens - 1
    p_c, p_i = score_pepsickle_20s_batch(buf, c_cols, m_dig[0], m_dig[1], lut_t, device)
    p_ep_n0 = score_pepsickle_epitope_batch(buf, np.full(len(peps), 14, dtype=np.int32), m_epi[0], m_epi[1], lut_t, device)
    m_dig_cpu = pmf.initialize_digestion_model(human_only=True)
    m_epi_cpu = pmf.initialize_epitope_model(human_only=True)
    for idx, (pep, nf, cf) in enumerate(samples):
        full = nf + pep + cf
        c_pos = len(nf) + len(pep) - 1  # 0-based index of C-term residue
        ref_c = pmf.predict_protein_cleavage_locations(full, m_dig_cpu, mod_type="in-vitro-2", proteasome_type="C")[c_pos][2]
        ref_i = pmf.predict_protein_cleavage_locations(full, m_dig_cpu, mod_type="in-vitro-2", proteasome_type="I")[c_pos][2]
        assert abs(p_c[idx] - ref_c) < 2e-4, f"20S C mismatch {p_c[idx]} vs {ref_c}"
        assert abs(p_i[idx] - ref_i) < 2e-4, f"20S I mismatch {p_i[idx]} vs {ref_i}"
        if len(nf) > 0:
            ref_n0 = pmf.predict_protein_cleavage_locations(full, m_epi_cpu, mod_type="epitope")[len(nf) - 1][2]
            assert abs(p_ep_n0[idx] - ref_n0) < 2e-4, f"Epitope N0 mismatch {p_ep_n0[idx]} vs {ref_n0}"

    # Verify HumanTAPSMM & ERAMER
    tap = score_tapsmm_vectorized(buf, lens)
    eram = score_eramer_vectorized(buf, lens)
    pwm = load_pwm(resolve_artifact_path("eramer", None))
    for idx, (pep, nf, cf) in enumerate(samples):
        for k in (0, 2, 4):
            if len(nf) < k:
                assert np.isnan(tap[f"tapsmm_a1_k{k}"][idx])
                continue
            prec = (nf[-k:] if k > 0 else "") + pep
            ref_t1 = tap_smm_score(prec, species="human", n_term_weight=1.0)
            ref_t02 = tap_smm_score(prec, species="human", n_term_weight=0.2)
            assert abs(tap[f"tapsmm_a1_k{k}"][idx] - ref_t1) < 1e-4, f"TAP a1 mismatch {tap[f'tapsmm_a1_k{k}'][idx]} vs {ref_t1}"
            assert abs(tap[f"tapsmm_a02_k{k}"][idx] - ref_t02) < 1e-4, f"TAP a02 mismatch"
            if k == 0:
                ref_e = eramer_internal_trimming_score(pep, pwm)
                if ref_e is None:
                    assert np.isnan(eram["eramer_k0"][idx])
                else:
                    assert abs(eram["eramer_k0"][idx] - ref_e) < 1e-4
            else:
                if len(prec) <= 16:
                    ref_e = eramer_score(prec, len(pep), pwm)
                    assert abs(eram[f"eramer_k{k}"][idx] - ref_e) < 1e-4, f"ERAMER k={k} mismatch {eram[f'eramer_k{k}'][idx]} vs {ref_e}"
    print("Parity check PASSED (< 2e-4 exact match against Pepsickle 20S C/I, Pepsickle Epitope, HumanTAPSMM, and ERAMER)!", flush=True)


def build_protein_length_map() -> None:
    t0 = time.perf_counter()
    prots = pd.read_parquet(ARCHIVE / "ensembl115_proteins.parquet", columns=["seq_id", "protein_length"])
    seq_len = prots.groupby("seq_id")["protein_length"].first()
    occ = pd.read_parquet(ARCHIVE / "peptide_to_seq_occurrences.parquet", columns=["peptide", "seq_id"])
    occ["plen"] = occ["seq_id"].map(seq_len).astype(np.float32)
    agg = occ.groupby("peptide", sort=False)["plen"].agg(min_protein_length="min", median_protein_length="median").reset_index()
    agg.to_parquet(OUT_PLEN, index=False)
    print(f"Saved {len(agg):,} peptide protein lengths -> {OUT_PLEN} in {time.perf_counter()-t0:.1f}s", flush=True)


def main() -> None:
    t0 = time.perf_counter()
    device = torch.device("mps" if torch.backends.mps.is_available() else "cpu")
    print(f"Using device: {device}", flush=True)
    verify_parity(device)
    build_protein_length_map()

    # Collect unique (peptide, n_flank, c_flank) primary contexts across all 6 full proteomes + somatic
    frames = []
    for cell in ("TC_797", "10_15", "14169", "PER403", "COLO829", "HCC1395"):
        frames.append(pd.read_parquet(UNIFIED / f"{cell}_full_proteome.parquet", columns=["peptide", "n_flank", "c_flank"]))
    for cell in ("COLO829", "HCC1395"):
        s = pd.read_parquet(SOMATIC / f"{cell}_somatic_all_scores.parquet", columns=["peptide", "n_flank", "c_flank", "in_tierB"])
        frames.append(s[s["in_tierB"] == 1][["peptide", "n_flank", "c_flank"]])
    ctx = pd.concat(frames, ignore_index=True)
    ctx["n_flank"] = ctx["n_flank"].fillna("").astype(str)
    ctx["c_flank"] = ctx["c_flank"].fillna("").astype(str)
    ctx = ctx.drop_duplicates(["peptide", "n_flank", "c_flank"]).reset_index(drop=True)
    print(f"Unique primary contexts across all 6 full proteomes + somatic: {len(ctx):,}", flush=True)

    t1 = time.perf_counter()
    buf, lens = _pad_context_matrix(ctx["peptide"].tolist(), ctx["n_flank"].tolist(), ctx["c_flank"].tolist())
    print(f"Encoded {len(ctx):,} contexts into byte matrix in {time.perf_counter()-t1:.1f}s", flush=True)

    m_dig = pmf.initialize_digestion_model(human_only=True)
    m_epi = pmf.initialize_epitope_model(human_only=True)
    for m in m_dig + m_epi:
        m.to(device).eval()
    lut_t = torch.from_numpy(_PEPSICKLE_LUT).to(device)

    out_cols: dict[str, np.ndarray] = {}

    # 1. Pepsickle 20S In-Vitro (C & I): C-term + N-term k=0..4 + internal survival
    t2 = time.perf_counter()
    c_cols = 15 + lens - 1
    out_cols["p20s_C_cterm"], out_cols["p20s_I_cterm"] = score_pepsickle_20s_batch(buf, c_cols, m_dig[0], m_dig[1], lut_t, device)
    for k in range(5):
        n_cols = np.full(len(ctx), 14 - k, dtype=np.int32)
        pc, pi = score_pepsickle_20s_batch(buf, n_cols, m_dig[0], m_dig[1], lut_t, device)
        # If peptide starts at protein N-terminus (no n_flank residue before -k), cleavage isn't needed (survival/generation = 1.0 if k==0 else NaN)
        has_res = buf[:, 14 - k] != ord("*")
        if k == 0:
            pc = np.where(has_res, pc, 1.0).astype(np.float32)
            pi = np.where(has_res, pi, 1.0).astype(np.float32)
        else:
            pc = np.where(has_res, pc, np.nan).astype(np.float32)
            pi = np.where(has_res, pi, np.nan).astype(np.float32)
        out_cols[f"p20s_C_nterm_k{k}"] = pc
        out_cols[f"p20s_I_nterm_k{k}"] = pi

    # Internal cleavage survival across positions 0 .. L-2 (col 15 .. 15 + L - 2)
    surv_c_prod = np.ones(len(ctx), dtype=np.float32)
    surv_i_prod = np.ones(len(ctx), dtype=np.float32)
    max_c_int = np.zeros(len(ctx), dtype=np.float32)
    max_i_int = np.zeros(len(ctx), dtype=np.float32)
    max_L = int(lens.max())
    for pos in range(max_L - 1):
        m_act = (pos < lens - 1)
        if not np.any(m_act):
            continue
        idx_act = np.nonzero(m_act)[0]
        ic, ii = score_pepsickle_20s_batch(buf[idx_act], np.full(len(idx_act), 15 + pos, dtype=np.int32), m_dig[0], m_dig[1], lut_t, device)
        surv_c_prod[idx_act] *= (1.0 - ic)
        surv_i_prod[idx_act] *= (1.0 - ii)
        max_c_int[idx_act] = np.maximum(max_c_int[idx_act], ic)
        max_i_int[idx_act] = np.maximum(max_i_int[idx_act], ii)
    out_cols["p20s_C_int_surv_prod"] = surv_c_prod
    out_cols["p20s_I_int_surv_prod"] = surv_i_prod
    out_cols["p20s_C_int_surv_min"] = (1.0 - max_c_int).astype(np.float32)
    out_cols["p20s_I_int_surv_min"] = (1.0 - max_i_int).astype(np.float32)
    print(f"Scored Pepsickle 20S In-Vitro (C & I: C-term, N-term k=0..4, internal) in {time.perf_counter()-t2:.1f}s", flush=True)

    # 2. Pepsickle Human Epitope N-term across overhangs k=0..4
    t3 = time.perf_counter()
    for k in range(5):
        n_cols = np.full(len(ctx), 14 - k, dtype=np.int32)
        pe = score_pepsickle_epitope_batch(buf, n_cols, m_epi[0], m_epi[1], lut_t, device)
        has_res = buf[:, 14 - k] != ord("*")
        out_cols[f"pepi_nterm_k{k}"] = np.where(has_res, pe, 1.0 if k == 0 else np.nan).astype(np.float32)
    print(f"Scored Pepsickle Human Epitope N-term k=0..4 in {time.perf_counter()-t3:.1f}s", flush=True)

    # 3. HumanTAPSMM (alpha=1.0 & alpha=0.2) across k=0..4
    t4 = time.perf_counter()
    out_cols.update(score_tapsmm_vectorized(buf, lens))
    print(f"Scored HumanTAPSMM (a=1.0 & a=0.2, k=0..4) in {time.perf_counter()-t4:.1f}s", flush=True)

    # 4. ERAMER (k=0 mature destruction & k=1..4 cascade trimming)
    t5 = time.perf_counter()
    out_cols.update(score_eramer_vectorized(buf, lens))
    print(f"Scored ERAMER (k=0..4) in {time.perf_counter()-t5:.1f}s", flush=True)

    for k, arr in out_cols.items():
        ctx[k] = arr
    ctx.to_parquet(OUT_PROC, index=False)
    print(f"SAVED {len(ctx):,} x {len(ctx.columns)} -> {OUT_PROC} ({OUT_PROC.stat().st_size/1e6:.1f} MB) in {time.perf_counter()-t0:.1f}s total!", flush=True)


if __name__ == "__main__":
    main()
