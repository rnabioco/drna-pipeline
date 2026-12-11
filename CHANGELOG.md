# Changelog

All notable changes to this project are recorded here. Entries are assembled by
[towncrier](https://towncrier.readthedocs.io/) from the fragments in `changelog.d/`;
see `changelog.d/README.md`. Versions follow semver; before 1.0.0, breaking
changes go in the MINOR version.

<!-- towncrier release notes start -->

## [0.2.0] - 2026-12-11

### Added

- Poly(A) tail estimation, a per-sample read-id filter, and symlink-only POD5 staging (`merge_pod5: false`), so no signal data is copied. ([#4](https://github.com/rnabioco/drna-pipeline/pull/4))
- LDX (escapepod) demultiplexing as an alternative to WarpDemuX: raw POD5 to a `.p5s` sidecar, one whole-run dorado pass, then the uBAM is split per sample, so no POD5 is copied. Single-axis only; ships with the vendored `barcode_crf_ldx16_rna004@v0.1.0` model and `pixi run dry-run-ldx` / `test-ldx`. ([#7](https://github.com/rnabioco/drna-pipeline/pull/7))
- `pixi run setup` installs the pinned `escpod` (0.35.0) with a SHA-256 check into `resources/tools/escpod/`, and `escpod_version` in `config-base.yml` selects it. ([#8](https://github.com/rnabioco/drna-pipeline/pull/8))

### Changed

- QC reports and streamlined modkit handling synced from aa-tRNA-seq-pipeline; `modkit.extract` is now a list and the old `extract_calls`/`extract_full` keys are an error. ([#3](https://github.com/rnabioco/drna-pipeline/pull/3))

### Internal

- GitHub Actions workflow running snakefmt, yamllint, a Snakemake dry-run (including LDX) and the test suite. ([#5](https://github.com/rnabioco/drna-pipeline/pull/5))
