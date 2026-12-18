//! Snapshot of the per-run output columns (issue #12). If this fails, the output schema
//! changed: update README.md's column table and tests/snapshots/output_columns.txt together.

#[test]
fn output_columns_match_snapshot() {
    let want = std::fs::read_to_string("tests/snapshots/output_columns.txt").unwrap();
    let want: Vec<&str> = want.lines().collect();
    assert_eq!(seqsniff::output::header(), want);
}

#[test]
fn readme_documents_every_column() {
    let readme = std::fs::read_to_string("README.md").unwrap();
    for c in seqsniff::output::header() {
        assert!(
            readme.contains(&format!("`{c}`")),
            "README.md does not document `{c}`"
        );
    }
}
