"""Registry of open peptide synthesis, aggregation, solubility, stability,
and clinical synthetic long peptide (SLP) datasets."""

from __future__ import annotations

from dataclasses import asdict, dataclass


@dataclass(frozen=True)
class DatasetSource:
    """Provenance and chemistry metadata for one registered dataset source."""

    source_id: str
    name: str
    domain: str
    doi: str
    citation: str
    license: str
    url: str
    synthesis_mode: str
    resin: str
    coupling: str
    temperature_c: float | None
    endpoint_description: str
    requires_local_file: bool = False
    notes: str = ""

    def to_dict(self) -> dict:
        return asdict(self)


SOURCE_CATALOG: dict[str, DatasetSource] = {
    "ai4aggregation_uzh": DatasetSource(
        source_id="ai4aggregation_uzh",
        name="AI4Aggregation UZH AFPS Elongation Dataset",
        domain="synthesis_afps",
        doi="10.1038/s41557-026-02090-0",
        citation="Tamas, Alberts, Laino & Hartrampf, Nature Chemistry 2026 (Zenodo 10.5281/zenodo.14824562)",
        license="CC-BY-4.0",
        url="https://zenodo.org/api/records/14824562/files/uzh_data_clean.csv/content",
        synthesis_mode="fast_flow_afps",
        resin="rink_amide_chemmatrix",
        coupling="hatu_pyaop_flow",
        temperature_c=90.0,
        endpoint_description="In-line UV Fmoc deprotection peak broadening (first_diff < -0.2 => AF > 20% on-resin aggregation)",
        notes="Sequences in raw pre-chain+amino_acid are in C->N synthesis order; harmonized to canonical N->C.",
    ),
    "peptimizer_afps": DatasetSource(
        source_id="peptimizer_afps",
        name="Pentelute MIT AFPS Peptimizer Dataset",
        domain="synthesis_afps",
        doi="10.1021/acscentsci.0c00979",
        citation="Mohapatra, Hartrampf et al., ACS Central Science 2020, 6(12):2277-2286",
        license="MIT",
        url="https://raw.githubusercontent.com/learningmatter-mit/peptimizer/master/dataset/data_synthesis/synthesis_data.csv",
        synthesis_mode="fast_flow_afps",
        resin="rink_amide_chemmatrix",
        coupling="hatu_or_pyaop",
        temperature_c=90.0,
        endpoint_description="Step-level UV deprotection first_area, first_height, first_width, first_diff across HATU/PYAOP runs",
        notes="Raw pre-chain+amino_acid stored in C->N synthesis order; harmonized to canonical N->C.",
    ),
    "truex_2020_neoantigens": DatasetSource(
        source_id="truex_2020_neoantigens",
        name="Truex 2020 Clinical Neoantigen IMPs & ASPs (Batch vs AFPS)",
        domain="clinical_slp",
        doi="10.1038/s41598-019-56943-5",
        citation="Truex, Pentelute, Wu et al., Scientific Reports 2020, 10:723 (PMC6971261)",
        license="CC-BY-4.0",
        url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC6971261&retmode=xml",
        synthesis_mode="batch_fmoc_vs_afps",
        resin="commercial_vs_rink_amide",
        coupling="commercial_vs_afps",
        temperature_c=None,
        endpoint_description="Paired commercial batch vendor pass/fail & HPLC purity (%) vs AFPS purified purity (%) on 29 hard IMPs + 48 ASPs",
        notes="Directly measures domain shift between conventional commercial batch SPPS and AFPS on clinical ~30-mer neoantigens.",
    ),
    "frame001_2022_slps": DatasetSource(
        source_id="frame001_2022_slps",
        name="FRAME-001 Phase II NSCLC GMP SLP Formulation & Stability",
        domain="clinical_slp",
        doi="10.3390/pharmaceutics14071515",
        citation="Oosting et al., Pharmaceutics 2022, 14(7):1515 (PMC9322189)",
        license="CC-BY-4.0",
        url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC9322189&retmode=xml",
        synthesis_mode="batch_fmoc",
        resin="gmp_batch_spps",
        coupling="gmp_batch_spps",
        temperature_c=None,
        endpoint_description="24 GMP 28-31mer SLPs (20 synthesized weights/HPLC purities + 4 explicit SPPS failures) and -25C/-80C mixture stability",
        notes="Table 3 reports peptide IDs without amino acid sequences in XML; captures GMP yield/purity/stability metadata.",
    ),
    "braun_2025_rcc_neovax": DatasetSource(
        source_id="braun_2025_rcc_neovax",
        name="Braun 2025 ccRCC NeoVax Manufactured Clinical SLPs",
        domain="clinical_slp",
        doi="10.1038/s41586-024-08507-5",
        citation="Braun, Choueiri, Ott, Wu et al., Nature 2025, 639:474-482",
        license="CC-BY-4.0",
        url="https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-08507-5/MediaObjects/41586_2024_8507_MOESM4_ESM.xlsx",
        synthesis_mode="batch_fmoc",
        resin="gmp_batch_spps",
        coupling="gmp_batch_spps",
        temperature_c=None,
        endpoint_description="Positive manufactured clinical GMP neoantigen SLP sequences across 9 ccRCC patients (4 pools/patient)",
    ),
    "ott_2017_melanoma_neovax": DatasetSource(
        source_id="ott_2017_melanoma_neovax",
        name="Ott 2017 Melanoma NeoVax Manufactured Clinical SLPs",
        domain="clinical_slp",
        doi="10.1038/nature22991",
        citation="Ott, Wu et al., Nature 2017, 547:217-221 (openvax/ott-wu-2017-data)",
        license="CC-BY-4.0",
        url="https://raw.githubusercontent.com/openvax/ott-wu-2017-data/master/immunizing-peptides.csv",
        synthesis_mode="batch_fmoc",
        resin="gmp_batch_spps",
        coupling="gmp_batch_spps",
        temperature_c=None,
        endpoint_description="97 manufactured clinical GMP melanoma SLPs (15-30 aa) across 6 patients",
    ),
    "keskin_2019_gbm_neovax": DatasetSource(
        source_id="keskin_2019_gbm_neovax",
        name="Keskin 2019 Glioblastoma NeoVax Manufactured Clinical SLPs",
        domain="clinical_slp",
        doi="10.1038/s41586-018-0792-9",
        citation="Keskin, Anandappa, Sun, Ott, Wu et al., Nature 2019, 565:234-239 (MOESM5 Table S5)",
        license="CC-BY-4.0",
        url="https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-018-0792-9/MediaObjects/41586_2018_792_MOESM5_ESM.xlsx",
        synthesis_mode="batch_fmoc",
        resin="gmp_batch_spps",
        coupling="gmp_batch_spps",
        temperature_c=None,
        endpoint_description="Manufactured clinical GMP glioblastoma NeoVax SLPs (Patients 1-8, pools A-D)",
    ),
    "peptsol_protected": DatasetSource(
        source_id="peptsol_protected",
        name="PeptSol Protected Peptide Intermediate Organic Solubility",
        domain="solubility_protected",
        doi="10.48550/arXiv.2611.00749",
        citation="BCG X AI Science Institute, PeptSol Benchmark (HuggingFace bcg/PeptSol)",
        license="CC-BY-4.0",
        url="https://huggingface.co/datasets/bcg/PeptSol/resolve/main/data/peptsol.parquet",
        synthesis_mode="lpps_spps_intermediate",
        resin="protected_intermediate",
        coupling="protected_intermediate",
        temperature_c=25.0,
        endpoint_description="1,388 organic-solvent solubility records across 84 parent sequences and 101 protected peptide structures",
    ),
    "cpad2_amyloid": DatasetSource(
        source_id="cpad2_amyloid",
        name="CPAD 2.0 Experimentally Validated Amyloid & Non-Amyloid Peptides",
        domain="aggregation_solution",
        doi="10.1080/13506129.2020.1715363",
        citation="Rawat et al., Amyloid 2020, 27(2):128-133 (integrates WALTZ-DB 2.0, AmyLoad, AmyPro)",
        license="Academic-Open",
        url="https://web.iitm.ac.in/bioinfo2/cpad2/downloadall",
        synthesis_mode="solution_aggregation",
        resin="cleaved_peptide",
        coupling="cleaved_peptide",
        temperature_c=None,
        endpoint_description="~2,031 experimentally validated amyloid-forming vs non-amyloid peptides (solution beta-aggregation ground truth)",
    ),
    "pepsysco_local": DatasetSource(
        source_id="pepsysco_local",
        name="PepSySco Commercial Batch HTS Fmoc-SPPS Dataset (Local SI Excel)",
        domain="synthesis_batch",
        doi="10.1021/acsomega.2c02425",
        citation="Gutman et al., ACS Omega 2022, 7(27):23771-23781 (PMC9280948, ao2c02425_si_002.xlsx)",
        license="ACS-Open-Choice",
        url="https://pubs.acs.org/doi/10.1021/acsomega.2c02425",
        synthesis_mode="batch_fmoc",
        resin="commercial_hts_spps",
        coupling="commercial_hts_spps",
        temperature_c=None,
        endpoint_description="1,771 train + 9,604 validation batch Fmoc-SPPS peptides (8-25 aa) with MS1/MS2 synthesis success labels",
        requires_local_file=True,
        notes="Pass --local-file pepsysco_local=/path/to/ao2c02425_si_002.xlsx after downloading from ACS Supporting Information.",
    ),
    "crg_stability_local": DatasetSource(
        source_id="crg_stability_local",
        name="CRG 21-Day Aqueous Proteotypic Peptide Stability (Local SI Excel)",
        domain="stability_chemical",
        doi="10.1021/acs.analchem.3c02269",
        citation="Chiva et al., Analytical Chemistry 2023, 95(37):13746-13749 (PMC10515110, ac3c02269_si_002.xlsx)",
        license="CC-BY-4.0",
        url="https://pubs.acs.org/doi/10.1021/acs.analchem.3c02269",
        synthesis_mode="aqueous_storage",
        resin="cleaved_peptide",
        coupling="cleaved_peptide",
        temperature_c=None,
        endpoint_description="124,875 synthetic human peptides monitored for 21-day aqueous stability",
        requires_local_file=True,
        notes="Pass --local-file crg_stability_local=/path/to/ac3c02269_si_002.xlsx after downloading from ACS Supporting Information.",
    ),
}


def list_sources(*, include_local_only: bool = True) -> list[DatasetSource]:
    """Return registered dataset sources in catalog order."""
    return [
        src
        for src in SOURCE_CATALOG.values()
        if include_local_only or not src.requires_local_file
    ]
