"""Command-line interface for pepsynth."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .analysis import run_feature_analysis
from .catalog import list_sources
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

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
