# CLI and Python reference

## Catalog and release readers

```python
from pathlib import Path
from tempfile import TemporaryDirectory

from pepsynth import build_release, list_sources, open_release

print([s.source_id for s in list_sources(include_local_only=False)])
with TemporaryDirectory() as scratch:
    directory = Path(scratch) / "example"
    build_release(directory, sources=["robinson_2004_deamidation"])
    release = open_release(directory)
    print(release.manifest["schema_version"])
    print(release.peptides.head())
    print(release.table("stability_outcomes").shape)
```

- **list_sources** returns a list of dataset records without accessing a cache. The default includes local-only entries.
- **open_release** accepts a path or string, reads the manifest and verifies all six Parquet files. It returns a PepsynthRelease without writing anything. Missing inputs raise FileNotFoundError. Invalid metadata and hash mismatches raise ValueError.
- **PepsynthRelease.table** checks the named file and returns a pandas DataFrame. Each table is also a property. The manifest is a dictionary. See the [schema](schema.md).
- **build_release** accepts an output directory, optional source IDs, a mapping of local input paths and an optional datacache cache. It fetches selected open inputs when needed, replaces named release files and returns a PepsynthRelease. Duplicate IDs or unused local bindings raise ValueError before any download.

The build option `--cache-dir` selects the exact cache directory. Relative paths resolve from the working directory.

## Commands

```sh
pepsynth
pepsynth --help
pepsynth list-sources --json
pepsynth features SIINFEKL ACDEFGHIK --json
```

Use help on any subcommand for its arguments. After installation, Bash completion can be enabled for the current shell.

```sh
eval "$(register-python-argcomplete pepsynth)"
```

For Zsh run the following before the same registration command.

```sh
autoload -U bashcompinit
bashcompinit
```

The base package includes analysis, NumPy 2, pandas 3, SciPy and scikit-learn. The former analysis extra remains accepted for compatibility. The report command needs Matplotlib and ReportLab, available through the report extra.

```sh
python -m pip install '.[report]'
```

## Features and analysis

```python
from pepsynth import compute_feature_table, peptide_features

print(peptide_features("SIINFEKL")["length"])
print(compute_feature_table(["SIINFEKL", "NA"]).shape)
```

Scalar and batch functions return a dictionary of numbers and a DataFrame respectively. Sequences use N-to-C orientation. Outer whitespace and case are normalized. Missing values, internal whitespace, empty strings and noncanonical characters raise ValueError. Batch and CLI errors identify the one-based input position. Adjacent pairs overlap. Continuous descriptors for short windows use the available sequence. Seven-residue rule matches require seven residues.

Pass a collection of strings to `compute_feature_table`. A bare string raises TypeError. An empty collection returns the same columns as a populated table, with zero rows.

The analysis functions accept a verified release. Each returns a dictionary and writes its own outputs only when given an output directory. The censoring audit also requires a reference file or an existing verified cache. Decision metrics report unavailable populations in the skipped section. The report command requires all three full analyses and updates the specified Markdown, figures and PDF. See [reproduction](reproduce.md) for exact commands.
