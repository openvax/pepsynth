"""Command-line interface for pepsynth."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .analysis import run_feature_analysis
from .catalog import list_sources
from .censoring import run_censoring_and_coverage_audit
from .decision_metrics import run_decision_metrics_and_export
from .features import compute_feature_table
from .harmonize import DEFAULT_PUBLIC_SOURCES, build_release, open_release
from .sources import default_cache


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="pepsynth",
        description="Curated SPPS, aggregation, solubility, stability, and clinical SLP dataset builder and analyzer.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_list = sub.add_parser("list-sources", help="List registered open and local dataset sources")
    p_list.add_argument("--json", action="store_true", dest="as_json", help="Emit JSON output")

    p_build = sub.add_parser("build", help="Download and harmonize datasets into a Parquet release")
    p_build.add_argument("--output-dir", required=True, help="Output directory for Parquet release")
    p_build.add_argument(
        "--sources",
        nargs="+",
        default=None,
        help=f"Subset of source IDs to build (default: {' '.join(DEFAULT_PUBLIC_SOURCES)})",
    )
    p_build.add_argument(
        "--local-file",
        action="append",
        default=[],
        help="Optional local file binding as source_id=/path/to/file (e.g. pepsysco_local=...)",
    )
    p_build.add_argument("--cache-dir", default=None, help="Override datacache directory")

    p_feat = sub.add_parser("features", help="Compute the full single-peptide feature battery")
    p_feat.add_argument("sequences", nargs="+", help="One or more amino acid sequences")
    p_feat.add_argument("--json", action="store_true", dest="as_json", help="Emit JSON output")

    p_an = sub.add_parser("analyze", help="Run univariate feature screening and CV model benchmarks")
    p_an.add_argument("--release-dir", required=True, help="Path to a built pepsynth Parquet release")
    p_an.add_argument("--output-dir", required=True, help="Directory for Markdown & JSON reports")

    p_cen = sub.add_parser(
        "censoring-audit",
        help="Audit pre-synthesis censoring, dataset bias, and unseen human SLP space",
    )
    p_cen.add_argument("--release-dir", required=True, help="Path to a built pepsynth Parquet release")
    p_cen.add_argument("--output-dir", required=True, help="Directory for censoring_audit.json")
    p_cen.add_argument("--proteome-fasta", default=None, help="Optional human protein FASTA(.gz)")

    p_dec = sub.add_parser(
        "decision-metrics",
        help="Compute portfolio yield curves, reliability calibration, high-precision rules, and calibrated model weights",
    )
    p_dec.add_argument("--release-dir", required=True, help="Path to a built pepsynth Parquet release")
    p_dec.add_argument("--output-dir", required=True, help="Directory for decision_metrics.json")

    p_rep = sub.add_parser(
        "report",
        help="Generate 300 DPI technical report figures and compile the clickable PDF",
    )
    p_rep.add_argument("--release-dir", required=True, help="Path to a built pepsynth Parquet release")
    p_rep.add_argument("--analysis-dir", required=True, help="Directory with analysis_results.json and censoring_audit.json")
    p_rep.add_argument("--figures-dir", required=True, help="Output directory for PNG figures")
    p_rep.add_argument("--markdown", required=True, help="Path to Markdown technical report")
    p_rep.add_argument("--pdf", required=True, help="Output path for compiled clickable PDF")

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "list-sources":
        sources = list_sources()
        if args.as_json:
            print(json.dumps([s.to_dict() for s in sources], indent=2))
        else:
            for s in sources:
                tag = "[local]" if s.requires_local_file else "[open] "
                print(f"{tag} {s.source_id:28s} {s.domain:22s} {s.doi}  {s.name}")
        return 0

    if args.command == "build":
        local_map: dict[str, str] = {}
        for item in args.local_file:
            if "=" not in item:
                parser.error(f"--local-file must be source_id=path, got {item!r}")
            k, v = item.split("=", 1)
            local_map[k.strip()] = v.strip()
        cache = default_cache(args.cache_dir)
        rel = build_release(
            args.output_dir,
            sources=args.sources,
            local_files=local_map,
            cache=cache,
        )
        print(json.dumps(rel.manifest, indent=2))
        return 0

    if args.command == "features":
        df = compute_feature_table(args.sequences)
        if args.as_json:
            print(df.to_json(orient="records", indent=2))
        else:
            print(df.to_string(index=False))
        return 0

    if args.command == "analyze":
        rel = open_release(args.release_dir)
        report = run_feature_analysis(rel, output_dir=Path(args.output_dir))
        print(f"Wrote analysis to {args.output_dir} ({len(report['benchmarks'])} benchmarks)")
        return 0

    if args.command == "censoring-audit":
        rel = open_release(args.release_dir)
        audit = run_censoring_and_coverage_audit(
            rel, fasta_path=args.proteome_fasta, output_dir=Path(args.output_dir)
        )
        print(
            f"Wrote censoring audit to {args.output_dir} "
            f"({len(audit['bias_scorecard'])} datasets vs {audit['human_null_meta']['n_sampled_peptides']} human null peptides)"
        )
        return 0

    if args.command == "decision-metrics":
        rel = open_release(args.release_dir)
        res = run_decision_metrics_and_export(rel, output_dir=Path(args.output_dir))
        print(
            f"Wrote decision metrics to {args.output_dir} "
            f"({len(res['calibrated_topiary_models'])} calibrated models, "
            f"{len(res['high_precision_rules'])} high-precision rule evaluations)"
        )
        return 0

    if args.command == "report":
        from .figures import generate_all_figures
        from .report_pdf import compile_technical_report_pdf

        rel = open_release(args.release_dir)
        figs = generate_all_figures(rel, args.analysis_dir, args.figures_dir)
        pdf = compile_technical_report_pdf(args.markdown, args.pdf)
        print(f"Generated {len(figs)} figures and compiled {pdf}")
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
