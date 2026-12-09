"""Smoke tests for hardened upstream pipeline recipes."""

from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_patch_nextneopi_applies_ascat_and_neofuse_idempotently(tmp_path):
    mod_path = ROOT / "recipes" / "nextneopi" / "patch_nextneopi.py"
    spec = importlib.util.spec_from_file_location("patch_nextneopi", mod_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    nf = tmp_path / "nextNEOpi.nf"
    nf.write_text(
        'process Ascat3 {\n  script:\n  """\n  ascat.R\n  """\n}\n'
        'process Neofuse {\n  script:\n  """\n    NeoFuse_single ${reads} \\\n      -o out\n  """\n}\n'
    )
    params = tmp_path / "params.config"
    params.write_text("singularity {\n  runOptions =  process.containerOptions\n}\n")

    n1, u1 = mod.patch_nextneopi(nf, params_config=params, include_checkpoints=False)
    assert n1 == 1
    assert u1 is True
    txt = nf.read_text()
    assert "use_sequenza_cnvs" in txt
    assert "NeoFuse_single_seq.sh" in txt
    assert '"--userns -B /content/work:/content/work " + process.containerOptions' in params.read_text()

    # Running a second time is strictly idempotent
    n2, u2 = mod.patch_nextneopi(nf, params_config=params, include_checkpoints=False)
    assert n2 == 1
    assert u2 is False
    assert nf.read_text() == txt
