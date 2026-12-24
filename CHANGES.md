# Changes

## Unreleased

- Greedy protein groups expose `winning_proteins` and `subsumed_proteins` alongside their assigned `peptides`. The existing combined membership, group identifiers, counts, and peptide mappings are preserved.

## Releases

- 2026-11-21: 0.1.2: releases the documentation and build changes since 0.1.1: `uv.lock` no longer committed, ruff and pyright pinned exactly, Carpet Scan dropped from the dev group, docs install from PyPI and describe `prozor.api`; no code change.

- 2026-10-05: `uv.lock` is no longer committed: `make sync` and CI resolve the environment from `pyproject.toml`, `make check` drops `uv lock --check`, CI caches by `pyproject.toml`, and the dev group pins `ruff==0.16.10` and `pyright==1.1.414` so lint and type results stay stable.

- 2026-10-05: Carpet Scan is gone: the `dev` group no longer installs `carpet-scan`, and `make carpets` is removed. Carpet Scan moved to a personal experimental repository.

- 2026-10-05: README shows the Zenodo DOI badge, linking the concept DOI that resolves to the latest archived release, and the PyPI version badge.

- 2026-10-05: 0.1.1: new `CITATION.cff` with the author's ORCID, so the Zenodo archive of each GitHub release carries complete citation metadata and a DOI.

- 2026-10-04: PyPI release setup: `.github/workflows/publish.yml` builds and checks the distributions, then publishes to PyPI through trusted publishing for a published GitHub release tagged `v<version>`; a manual run only builds and checks. README installs from PyPI instead of GitHub, and `pyproject.toml` adds keywords, classifiers and the documentation URL.

- 2026-10-04: `prozor.api` is the module other anndata_bridge packages import: `annotate_peptides`, `annotate_peptides_streaming`, `ProteinSequenceRecord`, `greedy_parsimony`, `TieCandidate`, `resolve_backend`. `greedy_parsimony` drops its `*` marker; every call that worked before still works.

- 2026-08-28: Relicensed from GPL-3.0-only to MIT. The Python package is an independent
  implementation of the R `prozor` algorithm rather than a translation of its source, and the same
  author holds copyright on both; the R package stays GPL-3. This removes the copyleft conflict with
  MIT-licensed APB, which imports `prozor.matching`. Added the `LICENSE` file and declared
  `license-files`, without which uv_build shipped wheels carrying no licence text.

- 2026-08-27: Protein matching now consumes a client-owned structural `id`/`sequence` record
  capability instead of tuple-shaped FASTA input. Streaming records and mapping input remain
  separately named operations; the mapping path uses a private adapter. APB consumes the new
  `prozor.matching` API from the authoritative local checkout.

- 2026-08-25: Split the algorithm core into independent `matching/` and `inference/`
  packages. Protein inference now consumes unique string edges directly; NumPy, SciPy, and
  `scipy-stubs` are removed. Consequential overlapping ties use an injected resolver, while
  identical evidence is grouped and disjoint components are processed independently. Reproducible
  benchmarks compare both Aho--Corasick backends and three greedy implementations; the selected
  integer-incidence implementation preserves all baseline result hashes and is faster than the
  former SciPy path on every measured graph shape. Rust matching is now installed and selected by
  default, while the pure-Python backend remains installed, explicitly selectable, and tested as the
  fallback.

- 2026-08-11: Add `make carpets`, running the sibling `carpet_scan` package over `src` and `tests`.
  Report-only and never blocking, matching this repo's Makefile idiom (`$(VENV_BIN)/carpet-scan`)
  rather than introducing a `manual` pre-commit stage this repo does not use. First run is **clean
  on every check**: 17 modules, no public function without an external caller, nothing at call depth
  >= 3, no dead code, no cross-module private access. `carpet_scan` needed its `requires-python`
  lowered from 3.13 to 3.12 to be installable here.
