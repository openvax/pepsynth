"""Build the Markdown tables and PDF from the same verified inputs as the plots."""

from __future__ import annotations

import os
import re
from pathlib import Path
from tempfile import TemporaryDirectory

from .figures import (
    BENCHMARKS,
    COHORT_LABELS,
    FIGURES,
    TRANSFER_LABELS,
    TRANSFER_MODEL,
    generate_all_figures,
    load_analyses,
    selected_rules,
)
from .publication import publish_files
from .report_pdf import compile_technical_report_pdf
from .version import __version__


def table(headings, rows):
    header = "| " + " | ".join(headings) + " |"
    lines = [header, "|" + "---|" * len(headings)]
    for row in rows:
        if len(row) != len(headings):
            raise ValueError("Table column count changed")
        lines.append("| " + " | ".join(map(str, row)) + " |")
    return "\n".join(lines)


def interval(bounds):
    return f"{bounds[0]:.1%} to {bounds[1]:.1%}" if bounds else "Unavailable"


def projection_table(decision: dict) -> str:
    """Use the exact two Truex rank cutoffs from Figure 9."""
    curve = decision["risk_coverage_curves"]["truex_2020_batch_from_pepsysco"]
    return table(
        [
            "Retained",
            "Passes",
            "Rate (95% interval)",
            "Mean of 20",
            "16 or more",
            "18 or more",
            "Minimum N",
        ],
        [
            (
                f"{r['requested_retention']:.0%}",
                f"{r['n_successes']}/{r['n_retained']}",
                f"{r['empirical_success_rate']:.1%} ({interval([r['wilson_low'], r['wilson_high']])})",
                f"{r['expected_successes_of_20']:.1f}",
                f"{r['prob_at_least_16_of_20']:.1%}",
                f"{r['prob_at_least_18_of_20']:.1%}",
                r["min_order_for_16_at_90pct"] or ">100",
            )
            for r in (curve[0], curve[-1])
        ],
    )


def calibration_table(decision):
    rows = []
    for key, data in decision["calibration_curves"].items():
        t = data["at_least_half"]
        tail = [b for b in data["bins"] if b["bin_low"] >= 0.5]
        if (sum(b["n"] for b in tail), sum(b["n_failed"] for b in tail)) != (t["n"], t["n_events"]):
            raise ValueError(f"Inconsistent calibration bins for {key}")
        rows.append(
            (
                COHORT_LABELS[key],
                f"{data['n']:,}",
                f"{data['brier']:.4f}",
                f"{data['ece']:.4f}",
                f"{t['n_events']}/{t['n']}",
                f"{t['rate']:.1%}" if t["n"] else "-",
                interval(t["wilson"]),
            )
        )
    return table(
        ["Source event", "Rows", "Brier", "ECE", "Events at 0.50 or above", "Rate", "95% interval"],
        rows,
    )


def rule_tables(decision):
    scan = decision["rule_scan"]
    summary = (
        f"The scan covered **{scan['n_rows']:,} cohort rows** representing "
        f"**{scan['n_distinct_sequences']:,} distinct sequences**. Of "
        f"{scan['scanned_pairs']} eligible cohort and rule pairs, "
        f"{scan['reported_pairs']} met the support requirement."
    )
    counts = table(
        ["Event", "Rows", "Events", "Min. matches", "Scanned", "Reported"],
        [
            (
                COHORT_LABELS[key],
                f"{r['n']:,}",
                f"{r['n_events']:,}",
                r["minimum_support"],
                r["scanned"],
                r["reported"],
            )
            for key, r in scan["cohorts"].items()
        ],
    )
    top = table(
        ["Event", "Rule", "Events / matches", "Precision", "95% interval", "Recall"],
        [
            (
                COHORT_LABELS[r["cohort_id"]],
                r["rule"],
                f"{r['n_failed']}/{r['n_matched']}",
                f"{r['ppv_fail_rate']:.1%}",
                interval([r["wilson_low"], r["wilson_high"]]),
                f"{r['failure_recall']:.2%}" if r["failure_recall"] is not None else "-",
            )
            for r in selected_rules(decision)
        ],
    )
    return (
        f"{summary}\n\n{counts}\n\nThe next table shows the highest observed precision "
        f"per cohort. Ties favor a higher Wilson lower bound.\n\n{top}"
    )


def benchmark_table(analysis):
    rows = []
    for key, bench in analysis["benchmarks"].items():
        metrics = {m["model"]: m["auroc"] for m in bench["models"]}
        rows.append(
            [
                BENCHMARKS[key],
                f"{bench['n_samples']:,}",
                f"{bench['positive_rate']:.1%}",
                *[
                    f"{metrics[model]:.3f}"
                    for model in (
                        "weighted_vaxrank_surrogate",
                        "all_features_logistic_l2",
                        "all_features_random_forest",
                        "all_features_hist_gbdt",
                    )
                ],
            ]
        )
    return table(
        ["Benchmark", "Assessment N", "Source rate", "Surrogate", "Logistic", "Forest", "Boosted"],
        rows,
    )


def transfer_table(analysis):
    rows = []
    for r in analysis["cross_dataset_transfer"]:
        if r["model"] != TRANSFER_MODEL:
            continue
        name = TRANSFER_LABELS[r["train"].split()[0]]
        lo, hi = r["auroc_ci95"]
        rows.append(
            [
                name,
                f"{r['n_train']:,}",
                BENCHMARKS[r["test"]],
                f"{r['auroc']:.3f}",
                f"{lo:.3f} to {hi:.3f}",
                f"{r['average_precision']:.3f}",
            ]
        )
    return table(
        ["Training event", "Training N", "Target", "AUROC", "95% interval", "Average precision"],
        rows,
    )


def generated_sections(release, analysis, audit, decision):
    tables = release.manifest["tables"]
    metadata = release.manifest["ingest_audit"]
    crg = metadata["crg_2023_jpt_stability"]
    frame = metadata["frame001_2022_slps"]
    ps = analysis["benchmarks"]["peptsol_protected_insolubility"]
    eligibility = decision["eligibility"]
    models = decision["calibrated_topiary_models"]
    score = models["crg_filtered_absence_prob"]["transfer"]
    ref = audit["human_null_meta"]
    curve = decision["risk_coverage_curves"]["truex_2020_batch_from_pepsysco"][-1]
    tail = curve["tail_at_wilson_limits"]
    audit_rows = []
    for data in audit["bias_scorecard"]:
        distances = data["match_distance_counts"]
        audit_rows.append(
            [
                dataset_label(data["dataset"]),
                f"{data['n_peptides']:,}",
                f"{data['n_peptides'] - distances.get('0', 0):,}",
                max(map(int, distances)),
                data["n_included"],
                f"{data['mean_abs_log2_bias']:.2f}",
            ]
        )
    coverage = audit["ood_coverage_human_25_30mers"]
    example = min(selected_rules(decision), key=lambda row: row["n_matched"])
    return {
        "summary": (
            f"The release indexes **{tables['peptides']['rows']:,} unique canonical sequences** "
            f"from {len(release.manifest['sources'])} sources. In the lowest-scoring "
            f"{curve['n_retained']} Truex records, {curve['n_successes']} passed. "
            f"Using that observed rate for 20 hypothetical independent trials gives a "
            f"**{curve['prob_at_least_target']:.1%}** chance of at least 16 passes. "
            f"Substituting the two Wilson limits gives {interval(tail)}. "
            "The small sample leaves considerable uncertainty."
        ),
        "versions": table(
            ["Component", "Version or reference"],
            [
                ("pepsynth analysis", analysis["generator"]["version"]),
                ("Release builder", release.manifest["package_version"]),
                ("Table schema", release.manifest["schema_version"]),
                ("Model schema", decision["model_schema"]),
                (
                    "Feature definitions",
                    f"{analysis['generator']['feature_version']} ({analysis['n_predictors']} predictors plus weighted comparator)",
                ),
                *analysis["generator"]["dependencies"].items(),
                (
                    "Protein reference",
                    f"{ref['reference']}, {ref['n_sampled_peptides']:,} sampled windows",
                ),
            ],
        ),
        "inventory": table(
            ["Table", "Records", "Observation unit"],
            [
                (label, f"{tables[key]['rows']:,}", unit)
                for key, label, unit in [
                    ("sources", "Sources", "Dataset with input checksums and ingestion audit"),
                    (
                        "peptides",
                        "Peptides",
                        "Unique canonical sequence across all outcome and step tables",
                    ),
                    (
                        "synthesis_outcomes",
                        "Synthesis and identification",
                        "Source record and endpoint, including paired outcomes",
                    ),
                    ("coupling_steps", "Elongation", "Position in a retained run"),
                    (
                        "stability_outcomes",
                        "Stability",
                        "Trajectory, matrix entry or storage test cell",
                    ),
                    (
                        "solubility_aggregation",
                        "Solution assays",
                        "Observation for a structure and medium, or amyloid label",
                    ),
                ]
            ],
        ),
        "records": (
            f"FRAME-001 contributes {frame['stability_cells']} distinct result cells, "
            f"including {frame['stability_cells'] - frame['applicable_cells']} marked inapplicable. "
            "The two parts repeat the baseline, which counts once. Two numeric results under sterility at week 16 remain verbatim and need source clarification.\n\n"
            f"PeptSol contributes {ps['n_measurements']:,} measurements for {ps['n_structures']} structures across "
            f"{ps['n_media']} named media and {ps['n_pairs']} parent and medium pairs. "
            "Within each pair we average the binary results across measurements, including distinct protected structures. "
            f"Giving each medium equal weight yields {round(ps['n_samples'] * ps['positive_rate'])} "
            f"of {ps['n_samples']} parents with a mean of at least 0.5."
        ),
        "reconciliation": (
            f"Of {crg['raw_order_rows']:,} order rows, {crg['excluded_order_rows']:,} lacked a canonical sequence. "
            f"The remaining {crg['order_rows']:,} rows represent {crg['ordered_peptides']:,} distinct orders by sequence. "
            f"The filtered workbook contains {crg['quantified_stability_peptides']:,} distinct sequences. "
            f"Exact matching gives {crg['matched']:,} shared, {crg['order_only']:,} order-only and "
            f"{crg['stability_only']:,} stability-only sequences."
        ),
        "eligibility": table(
            ["Event", "Input", "Sequential exclusions", "Eligible", "Model N"],
            [
                (
                    COHORT_LABELS[k],
                    f"{d['input_rows']:,}",
                    ", ".join(
                        f"{exclusion_label(reason)} {n:,}"
                        for reason, n in d["excluded"].items()
                        if n
                    )
                    or "None",
                    f"{d['n_eligible']:,}",
                    f"{d['n_model']:,}" if "n_model" in d else "Scan only",
                )
                for k, d in eligibility.items()
                if k in COHORT_LABELS and d["input_rows"]
            ],
        ),
        "benchmarks": benchmark_table(analysis),
        "transfer": transfer_table(analysis),
        "projection": projection_table(decision),
        "calibration": calibration_table(decision),
        "proxy": (
            f"The compact CRG model has a mean source-event score of {score['mean_source_score']:.1%} on Truex. "
            f"The commercial composite occurred in {score['n_events']}/{score['n_test']} records "
            f"({score['observed_target_rate']:.1%}). Its transfer AUROC is {score['auroc']:.3f}. "
            "This comparison measures ranking across endpoints. It cannot establish calibration for purity or commercial delivery."
        ),
        "rules": rule_tables(decision),
        "selection": (
            f"The selected rule for {COHORT_LABELS[example['cohort_id']]} has "
            f"{example['n_failed']} events among {example['n_matched']} matches. "
            f"Its pointwise lower limit is {example['wilson_low']:.1%}. "
            "The small sample leaves substantial uncertainty even before accounting for selection."
        ),
        "audit": table(
            [
                "Reference cohort",
                "Rows",
                "Inexact lengths",
                "Max. gap",
                "Tests",
                "Mean absolute log2 ratio",
            ],
            audit_rows,
        ),
        "coverage": table(
            ["Reference", "Neighbors N", "Box N", "Beyond radius", "Outside box"],
            [
                (
                    dataset_label(r["reference_set"]),
                    f"{r['n_reference']:,}",
                    f"{r['n_box_reference']:,}",
                    f"{r['human_25_30mer_ood_fraction']:.1%}",
                    f"{r['human_25_30mer_outside_p1_p99_box']:.1%}",
                )
                for r in coverage
            ],
        ),
    }


def exclusion_label(key):
    return {
        "non_KR_ending": "Other C-termini",
        "n_terminal_P": "N-terminal Pro",
        "c_terminal_H": "C-terminal His",
        "unsupported_cluster": "Other clusters",
    }.get(key, key.replace("_", " "))


def dataset_label(key):
    labels = {
        "truex_2020_imps": "Truex IMP",
        "truex_2020_asps": "Truex ASP",
        "truex_2020_failed_batch": "Truex batch failures",
        "jpt_proteometools_hla2": "HLA-II",
        "jpt_proteometools_tryptic": "CRG orders",
        "clinical_gmp_survivors_all": "Clinical union",
        "ai4aggregation_uzh": "UZH",
        "peptimizer_afps": "MIT",
        "all_labeled_synthesis_union": "All synthesis",
        "labeled_synthesis_slp_15_35aa": "Synthesis, 15-35 residues",
        "pepsysco_batch": "PepSySco",
        "peptsol_protected": "PeptSol",
        "cpad2_amyloid": "CPAD",
    }
    return labels.get(key, key.split("_")[0].title())


def refresh_markdown(text: str, sections: dict[str, str]) -> str:
    if f"pepsynth v{__version__} |" not in text:
        raise ValueError("Stale report version. Use the matching technical report template.")
    for name, value in sections.items():
        start, end = f"<!-- generated {name} -->", "<!-- end -->"
        if text.count(start) != 1:
            raise ValueError(f"Expected one generated section for {name}")
        before, _, rest = text.partition(start)
        old, closing, after = rest.partition(end)
        if not closing or "<!--" in old:
            raise ValueError(f"Missing end marker for {name}")
        text = f"{before}{start}\n\n{value}\n\n{end}{after}"
    return text


def build_report(release, analysis_dir, figures_dir, markdown, pdf):
    """Refresh Markdown and embed only images produced during this run."""
    md, dst = Path(markdown), Path(pdf)
    text = md.read_text(encoding="utf-8")
    analyses = load_analyses(release, analysis_dir)
    try:
        text = refresh_markdown(text, generated_sections(release, *analyses))
    except (KeyError, IndexError) as exc:
        raise ValueError(f"Missing full report input {exc}") from exc
    paths = re.findall(r"^!\[.*?\]\((.*?)\)$", text, re.MULTILINE)
    if sorted(Path(p).name for p in paths) != sorted(FIGURES):
        raise ValueError("Expected one reference to each of the twelve generated figures")
    fig_dir = Path(figures_dir)
    figs = [fig_dir / name for name in FIGURES]
    outputs = [md, dst, *figs]
    if len({p.resolve() for p in outputs}) != len(outputs) or any(p.is_dir() for p in outputs):
        raise ValueError("Markdown, PDF and figure outputs must be distinct file paths")
    inputs = [
        Path(analysis_dir) / name
        for name in (
            "analysis_results.json",
            "censoring_audit.json",
            "decision_metrics.json",
            "manifest.json",
        )
    ]
    if hasattr(release, "root"):
        inputs.append(release.root / "manifest.json")
        inputs.extend(release.root / t["file"] for t in release.manifest["tables"].values())
    if dst.resolve() in {p.resolve() for p in inputs}:
        raise ValueError("PDF output would overwrite a release or analysis input")
    for original in paths:
        relative = Path(os.path.relpath(fig_dir / Path(original).name, md.parent)).as_posix()
        text = text.replace(f"]({original})", f"]({relative})")
    fig_dir.mkdir(parents=True, exist_ok=True)
    dst.parent.mkdir(parents=True, exist_ok=True)
    # Stage each asset on its destination filesystem. A failed PDF render must
    # leave all existing figures and both versions of the report untouched.
    with (
        TemporaryDirectory(dir=fig_dir) as plot_tmp,
        TemporaryDirectory(dir=md.parent) as md_tmp,
        TemporaryDirectory(dir=dst.parent) as pdf_tmp,
    ):
        staged = generate_all_figures(release, analysis_dir, plot_tmp, analyses=analyses)
        images = {p.name: p for p in staged}
        draft = Path(md_tmp) / "report.md"
        draft.write_text(text, encoding="utf-8")
        ready = compile_technical_report_pdf(draft, Path(pdf_tmp) / "report.pdf", images=images)
        publish_files({images[final.name]: final for final in figs} | {ready: dst, draft: md})
    return figs, dst
