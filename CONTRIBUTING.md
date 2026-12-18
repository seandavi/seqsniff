# Contributing to seqsniff

Thanks for your interest. Bug reports, mislabeled runs you've found, and pull requests
are all welcome.

## Reporting a mislabeled run, or a wrong verdict

Open an issue with:

- the run accession(s) (`SRR…`, `ERR…`, `DRR…`);
- what the archive says (library strategy/selection), what `seqsniff` says, and what you
  believe is true;
- your evidence, ideally the paper's Methods section or the submitter's own description.

Cases with evidence from the paper become part of the benchmark, which is how the
thresholds improve.

## Development

The repository has two parts:

- `calibration/`: Python (managed with [uv](https://docs.astral.sh/uv/)) for building the
  benchmark and tuning the signals and thresholds.
- the `seqsniff` tool: Rust, built with `cargo`.

Before opening a pull request:

- Python: `uv run ruff check`, `uv run pyright`, `uv run pytest`.
- Rust: `cargo fmt --check`, `cargo clippy -- -D warnings`, `cargo test`.
- Keep pull requests focused, and describe what changed and how you checked it.
- If a change moves the benchmark numbers, say by how much.

## Code of Conduct

This project follows the [Contributor Covenant](CODE_OF_CONDUCT.md). By participating,
you agree to uphold it.
