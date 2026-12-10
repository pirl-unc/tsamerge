"""Tests for fast linear-time WT and germline substring subtraction."""

from __future__ import annotations

import time

import tsamerge.peptides as peptides_mod
from tsamerge.peptides import (
    _find_hits_ahocorasick,
    _find_hits_prefix_scan,
    _load_ahocorasick,
    find_canonical_wt_hits,
    find_substring_sources,
)


def test_prefix_scan_overlapping_and_shared_prefixes():
    wt = [
        "MKKABCDEFGHZZZABCDEFGHIKLMNPQ",
        "YYYYBCDEFGHIXXXX",
    ]
    needles = [
        "ABCDEFGH",      # exact 8-mer prefix of next needle
        "ABCDEFGHIK",    # longer needle sharing same 8-mer prefix, appears later in same line
        "BCDEFGHI",      # overlapping 8-mer
        "ABCDEFGHZZZ",   # appears at first occurrence
        "NOTFOUND",      # absent
        "ABCDEFGHIKLMNPQ",  # 15-mer at end of string
    ]
    expected = {"ABCDEFGH", "ABCDEFGHIK", "BCDEFGHI", "ABCDEFGHZZZ", "ABCDEFGHIKLMNPQ"}
    assert _find_hits_prefix_scan(needles, wt) == expected

    ac = _load_ahocorasick()
    if ac is not None:
        assert _find_hits_ahocorasick(needles, wt, ac) == expected


def test_large_proteome_matches_with_and_without_ahocorasick(monkeypatch):
    # >500,000 total WT characters to exercise the large-proteome code path
    filler = "ACDEFGHKMN" * 100  # 1,000 aa without I/L/W/Y/V
    wt = [filler] * 550 + [
        "PPPVVVVVVVVLATEKSRWSQQQ",
        "MMMWWWWWWWWSLLQHLIGLAAA",
    ]
    peps = [
        "LATEKSRWS",
        "IATEKSRWS",   # I/L equivalent to LATEKSRWS
        "SLLQHLIGL",
        "SIIQHLIGL",   # I/L equivalent
        "SLLQHLIGLA",  # overlapping 10-mer
        "ZZZZZZZZZ",
    ] + [f"VWYVWY{i:04d}" for i in range(2000)]

    t0 = time.monotonic()
    hits_default = find_canonical_wt_hits(peps, wt, il_indistinguishable=True)
    dt_default = time.monotonic() - t0
    assert hits_default == {"LATEKSRWS", "IATEKSRWS", "SLLQHLIGL", "SIIQHLIGL", "SLLQHLIGLA"}
    assert dt_default < 10.0

    # Force pure-Python rg/grep + prefix-scan fallback
    monkeypatch.setattr(peptides_mod, "_load_ahocorasick", lambda: None)
    t1 = time.monotonic()
    hits_fallback = find_canonical_wt_hits(peps, wt, il_indistinguishable=True)
    dt_fallback = time.monotonic() - t1
    assert hits_fallback == hits_default
    assert dt_fallback < 10.0

    # Exact mode (I != L)
    hits_exact = find_canonical_wt_hits(peps, wt, il_indistinguishable=False)
    assert hits_exact == {"LATEKSRWS", "SLLQHLIGL", "SLLQHLIGLA"}


def test_find_substring_sources_equivalence_and_cap():
    labeled = [(f"src_{i}", f"AAAABCDEFGH{i}ABCDEFGHIKBBB") for i in range(8)]
    needles = ["ABCDEFGH", "ABCDEFGHIK", "MISSINGPEPT"]
    expected = {
        "ABCDEFGH": ("src_0", "src_1", "src_2", "src_3", "src_4"),
        "ABCDEFGHIK": ("src_0", "src_1", "src_2", "src_3", "src_4"),
    }
    res_fallback = find_substring_sources(needles, labeled, max_sources=5, use_ahocorasick=False)
    assert res_fallback == expected
    res_auto = find_substring_sources(needles, labeled, max_sources=5, use_ahocorasick=True)
    assert res_auto == expected
