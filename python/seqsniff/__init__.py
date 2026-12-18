"""seqsniff: what is this sequencing library, really?

    >>> import seqsniff
    >>> seqsniff.classify(["ACGT..."] * 3000)["verdict"]["verdict"]
    >>> seqsniff.probe(["SRR13536361"])[0]["verdict"]

Every function returns plain dicts; feature names match the CLI's output columns.
"""

from __future__ import annotations

import json
from collections.abc import Sequence

from ._seqsniff import __version__, classify_json, features_json, probe_json

__all__ = ["__version__", "classify", "features", "probe"]


def features(seqs: Sequence[str], quals: Sequence[str] | None = None) -> dict:
    """Run-level features for a list of reads (e.g. the first 3,000 of a run)."""
    return json.loads(features_json(list(seqs), None if quals is None else list(quals)))


def classify(seqs: Sequence[str], quals: Sequence[str] | None = None, read_count: int | None = None,
             config: str | None = None) -> dict:
    """{"verdict": {...}, "features": {...}} for a list of reads. `read_count` is the run's
    total read count, if known (near-empty runs are low-info); `config` is the text of a
    thresholds.toml to use instead of the built-in one."""
    return json.loads(classify_json(list(seqs), None if quals is None else list(quals), read_count, config))


def probe(inputs: Sequence[str], source: str = "ena", reads: int = 3000, config: str | None = None) -> list[dict]:
    """Probe run/sample/study accessions or local files, as the CLI does; one dict per run."""
    return [json.loads(x) for x in probe_json(list(inputs), source, reads, config)]
