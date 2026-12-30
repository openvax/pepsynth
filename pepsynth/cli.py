# PYTHON_ARGCOMPLETE_OK
"""Command-line interface for pepsynth."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import argcomplete

from .catalog import list_sources
from .version import __version__


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="pepsynth",
        description="Curated SPPS, aggregation, solubility, stability, and clinical SLP dataset builder and analyzer.",
    )
    parser.add_argument("--version", action="version", version=f"pepsynth {__version__}")
    sub = parser.add_subparsers(dest="command")

    p_list = sub.add_parser("list-sources", help="List registered open and local dataset sources")
    p_list.add_argument("--json", action="store_true", dest="as_json", help="Emit JSON output")

    p_build = sub.add_parser("build", help="Download and harmonize datasets into a Parquet release")
    p_build.add_argument("--output-dir", required=True, help="Output directory for Parquet release")
    p_build.add_argument(
        "--sources",
        nargs="+",
        default=None,
        help="Select source IDs (default all open and bundled sources, excluding CPAD)",
    )
    p_build.add_argument(
        "--local-file",
        action="append",
        default=[],
        help="Optional local file binding as source_id=/path/to/file (e.g. pepsysco_batch=... or cpad2_amyloid=...)",
    )
    p_build.add_argument("--cache-dir", default=None, help="Override datacache directory")

    p_feat = sub.add_parser("features", help="Compute the full single-peptide feature battery")
    p_feat.add_argument("sequences", nargs="+", help="One or more amino acid sequences")
    p_feat.add_argument("--json", action="store_true", dest="as_json", help="Emit JSON output")

    p_an = sub.add_parser(
        "analyze", help="Run univariate feature screening and CV model benchmarks"
    )
    p_an.add_argument(
        "--release-dir", required=True, help="Path to a built pepsynth Parquet release"
    )
    p_an.add_argument("--output-dir", required=True, help="Directory for Markdown & JSON reports")

    p_cen = sub.add_parser(
        "censoring-audit",
        help="Audit pre-synthesis censoring, dataset bias, and unseen human SLP space",
    )
    p_cen.add_argument(
        "--release-dir", required=True, help="Path to a built pepsynth Parquet release"
    )
    p_cen.add_argument("--output-dir", required=True, help="Directory for censoring_audit.json")
    p_cen.add_argument("--proteome-fasta", default=None, help="Optional human protein FASTA(.gz)")

    p_dec = sub.add_parser(
        "decision-metrics",
        help="Evaluate rankings, reliability, exploratory rules and source-event models",
    )
    p_dec.add_argument(
        "--release-dir", required=True, help="Path to a built pepsynth Parquet release"
    )
    p_dec.add_argument("--output-dir", required=True, help="Directory for decision_metrics.json")

    p_rep = sub.add_parser(
        "report",
        help="Generate figures and PDF (install 'pepsynth[report]')",
        description="Install with pip install 'pepsynth[report]'. Requires all three analyses.",
    )
    p_rep.add_argument(
        "--release-dir", required=True, help="Path to a built pepsynth Parquet release"
    )
    p_rep.add_argument(
        "--analysis-dir",
        required=True,
        help="Directory containing analysis_results.json, censoring_audit.json and decision_metrics.json",
    )
    p_rep.add_argument("--figures-dir", required=True, help="Output directory for PNG figures")
    p_rep.add_argument(
        "--markdown",
        required=True,
        help="Path to Markdown report with generated table markers (updated in place)",
    )
    p_rep.add_argument("--pdf", required=True, help="Output path for compiled clickable PDF")

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    argcomplete.autocomplete(parser)
    args = parser.parse_args(argv)
    if args.command is None:
        parser.print_help()
        return 0
    try:
        return dispatch(args, parser)
    except (OSError, ValueError) as exc:
        print(f"pepsynth: {exc}", file=sys.stderr)
        return 1


def dispatch(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:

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
        from .harmonize import build_release
        from .sources import default_cache

        local_map: dict[str, str] = {}
        for item in args.local_file:
            if "=" not in item:
                parser.error(f"--local-file must be source_id=path, got {item!r}")
            k, v = item.split("=", 1)
            if k.strip() in local_map or not v.strip():
                parser.error(f"Duplicate or empty local binding: {k}")
            local_map[k.strip()] = v.strip()
        cache = default_cache(args.cache_dir)
        rel = build_release(
            args.output_dir,
            sources=args.sources,
            local_files=local_map,
            cache=cache,
        )
        print(json.dumps(rel.manifest, indent=2, allow_nan=False))
        return 0

    if args.command == "features":
        from .features import compute_feature_table

        df = compute_feature_table(args.sequences)
        if args.as_json:
            print(df.to_json(orient="records", indent=2))
        else:
            print(df.to_string(index=False))
        return 0

    from .harmonize import open_release

    if args.command == "analyze":
        from .analysis import run_feature_analysis

        rel = open_release(args.release_dir)
        report = run_feature_analysis(rel, output_dir=Path(args.output_dir))
        print(f"Wrote analysis to {args.output_dir} ({len(report['benchmarks'])} benchmarks)")
        return 0

    if args.command == "censoring-audit":
        from .censoring import run_censoring_and_coverage_audit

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
        from .decision_metrics import run_decision_metrics_and_export

        rel = open_release(args.release_dir)
        res = run_decision_metrics_and_export(rel, output_dir=Path(args.output_dir))
        print(
            f"Wrote decision metrics to {args.output_dir} "
            f"({len(res['calibrated_topiary_models'])} source-event models, "
            f"{len(res['high_precision_rules'])} high-precision rule evaluations)"
        )
        return 0

    if args.command == "report":
        rel = open_release(args.release_dir)
        try:
            from .report import build_report
        except ModuleNotFoundError as exc:
            if exc.name not in {"matplotlib", "reportlab"}:
                raise
            print(
                "pepsynth: install report dependencies with pip install 'pepsynth[report]'",
                file=sys.stderr,
            )
            return 1
        figs, pdf = build_report(rel, args.analysis_dir, args.figures_dir, args.markdown, args.pdf)
        print(f"Generated {len(figs)} figures and compiled {pdf}")
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
