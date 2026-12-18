# seqsniff (Python)

Python bindings to [seqsniff](https://github.com/seandavi/seqsniff): classify a
sequencing library as shotgun, amplicon, mixed, metatranscriptome or low-info from a
few thousand reads, in-process.

```sh
pip install "git+https://github.com/seandavi/seqsniff#subdirectory=python"
```

```python
import seqsniff

seqsniff.probe(["SRR13536361"])[0]["verdict"]          # 'amplicon'
seqsniff.classify(list_of_read_sequences)["verdict"]   # {'verdict': ..., 'reason': ..., ...}
seqsniff.features(list_of_read_sequences)              # every feature, by CLI column name
```

Building from source needs a Rust toolchain. See the main README for what the verdicts
and features mean.
