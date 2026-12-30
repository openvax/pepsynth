# Source catalog

Run the catalog command for complete citations, process fields, archive URLs and local file requirements. The release manifest records the actual bytes used.

| Source ID | Observation | Publication |
|---|---|---|
| ai4aggregation_uzh | UZH flow synthesis, run and step signals | [Tamas et al.](https://doi.org/10.1038/s41557-026-02090-0) |
| peptimizer_afps | MIT flow synthesis, run and step signals | [Mohapatra et al.](https://doi.org/10.1021/acscentsci.0c00979) |
| pepsysco_batch | Commercial MS1 pass label | [Gutman et al.](https://doi.org/10.1021/acsomega.2c02425) |
| truex_2020_neoantigens | Commercial failures, purity and flow purifications | [Truex et al.](https://doi.org/10.1038/s41598-019-56943-5) |
| frame001_2022_slps | Manufacturing and storage test cells | [FRAME-001](https://doi.org/10.3390/pharmaceutics14071515) |
| braun_2025_rcc_neovax | Manufactured clinical peptides | [Braun et al.](https://doi.org/10.1038/s41586-024-08507-5) |
| ott_2017_melanoma_neovax | Manufactured clinical peptides | [Ott et al.](https://doi.org/10.1038/nature22991) |
| keskin_2019_gbm_neovax | Manufactured clinical peptides | [Keskin et al.](https://doi.org/10.1038/s41586-018-0792-9) |
| crg_2023_jpt_stability | Order membership and filtered trajectories | [Chiva et al.](https://doi.org/10.1021/acs.analchem.3c02269) |
| wilhelm_2021_jpt_hla | Pool and identification lists | [Wilhelm et al.](https://doi.org/10.1038/s41467-021-23713-9) |
| peptsol_protected | Protected intermediates and organic media | [PeptSol](https://huggingface.co/datasets/bcg/PeptSol) |
| robinson_2004_deamidation | Bundled half-life matrices | [Molecular Clocks, Tables 6-2 and 6-3](https://www.deamidation.org/MolecularClocks.pdf) |
| cpad2_amyloid | Amyloid classification, local ZIP only | [CPAD 2.0](https://web.iitm.ac.in/bioinfo2/cpad2/downloadall) |

## Local inputs

Use only files you are authorized to process. CPAD requires an explicit path to the bulk ZIP containing the aggregating peptides workbook. No identity or acknowledgement is transmitted. The PepSySco loader accepts a local SI-002 workbook with sheet S2. These examples read one local source at a time and write into fresh directories.

```sh
pepsynth build --sources pepsysco_batch \
  --local-file "pepsysco_batch=$PEPSYSCO_XLSX" --output-dir "$(mktemp -d)"
pepsynth build --sources cpad2_amyloid \
  --local-file "cpad2_amyloid=$CPAD_ZIP" --output-dir "$(mktemp -d)"
```

For the full report, follow the [reproduction guide](reproduce.md). The default source list includes the bundled matrix and all automatic sources.
