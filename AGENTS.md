# AGENTS.md — tsamerge

Guide for coding agents working in `tsamerge`.

- Never commit directly to `main`; use feature branches and PRs.
- Run `./lint.sh` and `./test.sh` before claiming any change is complete.
- Python 3.9+, ruff linting + ty type checking (`pyproject.toml`), pytest tests.
- Keep `tsamerge` thin and composable: delegate genomics/alignment/MHC primitives to existing libraries (`edlib`, `pyensembl`, `isovar`, `mhcflurry`) rather than re-implementing them.
- Preserve strict audit trails: QC flags and filtered-out classes are always explicitly recorded, never silently dropped.
- Never use unconstrained edit-distance alignment to mark WT-vs-mutant residues on frameshift/splice tails; enforce genuine collinear WT anchor blocks (`>= 6` aa) and use the self-explanatory `wt_lower_mut_UPPER` naming convention.
