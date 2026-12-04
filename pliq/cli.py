# -*- coding: utf-8 -*-
"""Command-line entry for PLIQ."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List, Optional

from pliq import __version__
from pliq.edockq.binana_recall import resolve_binana_h_mode


def _default_cases_file() -> Path:
    return Path(__file__).resolve().parent.parent / "examples" / "cases_two.tsv"


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        prog="pliq",
        description="PL-Quality (PLIQ): e-DockQ + PoseBusters + TM-score + BINANA merge",
    )
    parser.add_argument("--version", action="version", version=f"pliq {__version__}")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("run-all", help="Run full pipeline and write CSVs + end2end_*_merged.csv per case")
    p.add_argument(
        "--cases",
        type=Path,
        default=None,
        help=f"TSV with Subfolder column (default: bundled examples/cases_two.tsv)",
    )
    p.add_argument(
        "--edockq-root",
        type=Path,
        default=None,
        help="Data root: must contain data_posebusters/. TM-score binary optional (see README). "
        "Env PLIQ_EDOCKQ_ROOT (legacy PLQ_EDOCKQ_ROOT); if unset, parents are searched.",
    )
    p.add_argument(
        "--output-dir",
        type=Path,
        default=Path("pliq_output"),
        help="Directory for e-DockQ_results.csv, posebusters_results.csv, TMscore_results.csv, merged_results.csv",
    )
    p.add_argument("--n-models", type=int, default=20)
    p.add_argument("--n-cases", type=int, default=0, help="0 = all rows in cases TSV")
    p.add_argument("--csv-sep", default="\t")
    p.add_argument("--subfolder-col", default="Subfolder")
    p.add_argument("--no-binana", action="store_true", help="Skip BINANA (faster)")
    p.add_argument(
        "--interaction-criteria-xlsx",
        type=Path,
        default=None,
        help="Optional BINANA cutoffs override: .xlsx (parameter/low/medium/high) or .json "
        "(flat or tiered). If omitted, use BINANA built-in defaults.",
    )
    p.add_argument(
        "--binana-criteria-tier",
        default="medium",
        choices=("low", "medium", "high", "medium1"),
        help="Tier: low=loose, medium=default (legacy: medium1=same), high=strict; default medium.",
    )
    p.add_argument(
        "--binana-strip-h",
        action="store_true",
        help="Explicit alias for default (obabel -d). Kept for SBATCH compatibility.",
    )
    p.add_argument(
        "--binana-keep-h",
        action="store_true",
        help="Keep ref+dock as-is (no obabel -d/-p). Default: obabel -d unless --binana-obabel-ph.",
    )
    p.add_argument(
        "--binana-obabel-ph",
        type=float,
        default=None,
        help="Open Babel -p pH before BINANA (uses -p instead of default -d).",
    )
    p.add_argument(
        "--no-binana-obabel-h",
        action="store_true",
        help="Alias for default (obabel -d, no -p). Kept for backward-compatible SBATCH.",
    )
    p.add_argument(
        "--binana-h",
        choices=("strip", "keep"),
        default=None,
        help="BINANA hydrogen preparation: strip (DEFAULT; obabel -d on reference + model, protein + "
        "ligand) or keep (input files as they are). Omit to use the legacy flags.",
    )

    r = sub.add_parser(
        "rescore",
        help="Score raw PLIQ CSV(s) again: default pliq plus optional custom-weight / ablation columns",
    )
    r.add_argument("raw_csv", type=Path, nargs="+", help="raw per-pose CSV(s) written by the PLIQ runner")
    r.add_argument("-o", "--output", type=Path, required=True)
    r.add_argument(
        "--score-config",
        default=None,
        help="JSON file or string with ScoreConfig fields (w_interaction, w_kernel_i, w_kernel_l, "
        "pb_exponent, tm_exponent, d0_i, d0_l, interaction, binana_level, edge_rules); writes pliq_<name>",
    )
    r.add_argument("--name", default="custom", help="suffix of the custom column (default custom)")
    r.add_argument(
        "--ablations",
        default=None,
        help="'all' or comma-separated names from pliq.scoring.ABLATIONS; writes pliq_abl_<name>",
    )
    r.add_argument(
        "--summary-only",
        action="store_true",
        help="write only ids, pliq summary/term columns and the new columns (small file)",
    )
    r.add_argument("--csv-sep", default=",")

    sub.add_parser(
        "compile-tmscore",
        help="Compile bundled TMscore.cpp into the PLIQ cache (g++ on Linux, c++ on macOS; optional pre-step)",
    )

    sub.add_parser(
        "info",
        help="Print host OS (Linux/macOS/Windows), cache dir, data root, and TM-score resolution",
    )

    args = parser.parse_args(argv)

    if args.cmd == "info":
        from pliq.config import pliq_cache_dir, resolve_edockq_root, resolve_tmscore_paths
        from pliq.deps import OTMOL_GITHUB, OTMOL_INSTALL_CMD, TMSCORE_UPSTREAM, check_all
        from pliq.platinfo import describe_platform_line, tmscore_compile_argv

        print(describe_platform_line())
        print(f"PLIQ cache: {pliq_cache_dir()}")
        tm_exe = None
        try:
            root = resolve_edockq_root()
            print(f"PLIQ data root: {root}")
            tm_dir, tm_cpp, tm_exe, compile_on_run = resolve_tmscore_paths(root)
            print(f"TM-score: dir={tm_dir} cpp={tm_cpp} exe={tm_exe} compile_on_run={compile_on_run}")
            if compile_on_run:
                argv = tmscore_compile_argv(tm_cpp, tm_exe)
                print(f"TM-score compile (preview): {' '.join(argv)}")
        except FileNotFoundError as e:
            print(f"PLIQ data root: (not found) {e}")
        if tm_exe is None:
            # ver8: a pip install has no data root, but the runner still finds the TM-score binary that
            # `pliq compile-tmscore` put in the cache (or PLIQ_TM_EXE); ver7 then said "not built yet".
            try:
                tm_dir, tm_cpp, tm_exe, compile_on_run = resolve_tmscore_paths(Path.cwd())
                print(f"TM-score: dir={tm_dir} cpp={tm_cpp} exe={tm_exe} compile_on_run={compile_on_run}")
            except FileNotFoundError as e:
                print(f"TM-score: (not resolved) {e}")
        print()
        print("External dependencies:")
        print(f"  OTMol upstream:  {OTMOL_GITHUB}")
        print(f"  OTMol install:   {OTMOL_INSTALL_CMD}")
        print(f"  TM-score upstream: {TMSCORE_UPSTREAM} (no pip package; bundled TMscore.cpp)")
        for st in check_all(tm_exe):
            mark = "OK" if st.ok else "MISSING"
            print(f"  [{mark}] {st.name}: {st.detail}")
            if not st.ok and st.install_hint:
                print(f"         -> {st.install_hint}")
        return 0

    if args.cmd == "rescore":
        return _cmd_rescore(args)

    if args.cmd == "compile-tmscore":
        from pliq.config import compile_bundled_tmscore_to_cache

        try:
            exe = compile_bundled_tmscore_to_cache()
        except Exception as e:
            print(f"compile-tmscore failed: {e}", file=sys.stderr)
            return 1
        print(f"TM-score binary: {exe}")
        return 0

    if args.cmd == "run-all":
        cases = args.cases
        if cases is None:
            cases = _default_cases_file()
        if not cases.is_file():
            print(f"Cases file not found: {cases}", file=sys.stderr)
            return 2
        try:
            ob_ph, strip_h = resolve_binana_h_mode(
                args.binana_h,
                legacy_obabel_ph=args.binana_obabel_ph,
                force_no_obabel_ph=args.no_binana_obabel_h,
                keep_h=args.binana_keep_h,
            )
        except ValueError as e:
            print(str(e), file=sys.stderr)
            return 2
        from pliq.pipeline import run_full_pipeline

        run_full_pipeline(
            csv_file=cases,
            edockq_root=args.edockq_root,
            output_dir=args.output_dir,
            n_models=args.n_models,
            n_cases=args.n_cases,
            csv_sep=args.csv_sep,
            subfolder_col=args.subfolder_col,
            run_binana=not args.no_binana,
            interaction_criteria_xlsx=args.interaction_criteria_xlsx,
            binana_criteria_tier=args.binana_criteria_tier,
            binana_obabel_ph=ob_ph,
            binana_strip_h=strip_h,
        )
        return 0

    return 1


def _cmd_rescore(args) -> int:
    import pandas as pd

    from pliq import scoring as S

    frames = []
    for f in args.raw_csv:
        if not f.is_file():
            print(f"raw CSV not found: {f}", file=sys.stderr)
            return 2
        frames.append(pd.read_csv(f, sep=args.csv_sep, low_memory=False))
    df = S.score_edockq_stepwise(pd.concat(frames, ignore_index=True))
    new_cols = []
    if args.score_config:
        cfg = S.ScoreConfig.from_json(args.score_config)
        df = S.add_custom_pliq(df, cfg, args.name)
        new_cols += [f"pliq_{args.name}", f"pliq_{args.name}_config"]
    if args.ablations:
        names = list(S.ABLATIONS) if args.ablations == "all" else [x.strip() for x in args.ablations.split(",") if x.strip()]
        unknown = [n for n in names if n not in S.ABLATIONS]
        if unknown:
            print(f"unknown ablations {unknown}; choose from {list(S.ABLATIONS)}", file=sys.stderr)
            return 2
        df = S.add_ablation_columns(df, names)
        new_cols += [f"pliq_abl_{n}" for n in names]
    if args.summary_only:
        ids = [c for c in ("pdb_id", "af_model_id", "ligand_rmsd", "interface_rmsd", "pliq_binana_status",
                           "pb_valid_fraction") if c in df.columns]
        keep = ids + [c for c in S.PLIQ_SUMMARY_COLUMNS if c in df.columns] + new_cols
        df = df[keep]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.output, index=False)
    print(f"wrote {len(df)} rows -> {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
