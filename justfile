# seqsniff tasks (Rust tool). Calibration tasks live in calibration/justfile.

# format check, lint, test
check:
    cargo fmt --check
    cargo clippy --all-targets -- -D warnings
    cargo test

# Rust features vs the calibration's on the benchmark's cached reads ($SEQSNIFF_CACHE)
parity:
    cargo build --release
    python3 -c "import polars as pl, os; d = pl.read_csv('benchmark/features.tsv', separator='\t', infer_schema_length=None); print('\n'.join(f\"{os.environ['SEQSNIFF_CACHE']}/{r}.sra1.3000.fq.gz\" for r in d['run_accession']))" > target/parity_files.txt
    ./target/release/seqsniff $(cat target/parity_files.txt) -j 16 -o target/parity.tsv
    cd calibration && uv run python scripts/rust_parity.py ../target/parity.tsv

# rerun every benchmark run remotely (ENA) and compare verdicts with the fixture
bench-remote *ARGS:
    cargo build --release
    ./target/release/seqsniff $(cut -f1 benchmark/labels.tsv | tail -n +2) -j 4 {{ARGS}} -o target/bench_remote.tsv
    cd calibration && uv run python scripts/compare_verdicts.py ../target/bench_remote.tsv
