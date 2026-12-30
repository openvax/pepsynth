# pepsynth

pepsynth brings together peptide synthesis, solubility, aggregation and stability records. It keeps the original assay and source visible so you can compare outcomes without treating every missing measurement as a failed synthesis.

## Start offline

From a checkout with Python 3.11 or newer, install the package in an activated environment. The catalog and bundled example need no network connection after installation.

```sh
python -m pip install .
pepsynth --version
pepsynth list-sources
```

The first entry starts with the following fields.

```text
[open]  ai4aggregation_uzh           synthesis_afps         10.1038/s41557-026-02090-0
```

The tag indicates how to obtain the data. The next fields give the source ID, assay family and DOI. The same catalog is available from Python.

```python
from pepsynth import list_sources

for source in list_sources():
    print(source.source_id, source.domain, source.requires_local_file)
```

Build a small release from bundled records and inspect it without downloading data.

```sh
work=$(mktemp -d)
pepsynth build --sources robinson_2004_deamidation --output-dir "$work/example"
pepsynth features SIINFEKL --json
```

## Guides

- [Source catalog](docs/sources.md) covers open archives, bundled records and local file options.
- [CLI and Python reference](docs/usage.md) covers release readers, tab completion, analysis and installation extras.
- [Release schema](docs/schema.md) describes identifiers, checksum verification and label definitions.
- [Technical report](docs/technical-report.md) and [clickable PDF](docs/pepsynth-technical-report.pdf) present the retrospective results.
- [Reproduction guide](docs/reproduce.md) lists the inputs, downloads and output files for the full analysis.
- [Model contract](docs/models.md) explains what each score measures and how to migrate consumers.

The current report uses pepsynth 0.5.0, table schema 0.3.0 and model schema 2.0. Its [analysis directory](docs/analysis_v0.5.0/manifest.json) includes a locally authorized CPAD input. Default builds omit CPAD. The prior reports and model exports are [historical artifacts](docs/history.md). In particular, the CRG score estimates absence from a filtered table. Calibration for clinical delivery or GMP purity remains unestablished.

## Development

```sh
python -m pip install -e '.[dev]'
./lint.sh
./test.sh
```

Use the repository environment if present. Tests use synthetic data and small committed references. They require no dataset downloads. The publication tests compare code fingerprints with the current analysis, so regenerate affected artifacts after changing an analysis or its feature definitions.
