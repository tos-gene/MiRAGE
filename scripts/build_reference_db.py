#!/usr/bin/env python3
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DB = ROOT / "data" / "reference.sqlite"


def run_step(args: list[str]) -> None:
    print("+", " ".join(args))
    subprocess.run(args, cwd=ROOT, check=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build the production reference database.")
    parser.add_argument("--db", type=Path, default=DEFAULT_DB)
    parser.add_argument("--reset", action="store_true")
    parser.add_argument("--skip-targetscan", action="store_true")
    parser.add_argument("--skip-expression", action="store_true")
    parser.add_argument("--molecule-total", type=int, default=100000)
    parser.add_argument(
        "--acknowledge-third-party-terms",
        action="store_true",
        help="Confirm review of all provider data terms and citation requirements.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if (not args.skip_targetscan or not args.skip_expression) and not args.acknowledge_third_party_terms:
        raise SystemExit(
            "This build downloads third-party reference data. Review THIRD_PARTY_DATA.md "
            "and rerun with --acknowledge-third-party-terms."
        )
    init_cmd = [sys.executable, "scripts/init_db.py", "--db", str(args.db)]
    if args.reset:
        init_cmd.append("--reset")
    run_step(init_cmd)

    if not args.skip_targetscan:
        run_step(
            [
                sys.executable,
                "scripts/fetch_reference_data.py",
                "--db",
                str(args.db),
                "--acknowledge-third-party-terms",
            ]
        )

    if not args.skip_expression:
        run_step(
            [
                sys.executable,
                "scripts/import_hpa_expression.py",
                "--db",
                str(args.db),
                "--condition",
                "normal",
                "--all-tissues",
                "--allow-missing",
                "--acknowledge-third-party-terms",
                "--molecule-total",
                str(args.molecule_total),
            ]
        )
        run_step(
            [
                sys.executable,
                "scripts/import_hpa_expression.py",
                "--db",
                str(args.db),
                "--condition",
                "cancer",
                "--all-tissues",
                "--allow-missing",
                "--acknowledge-third-party-terms",
                "--molecule-total",
                str(args.molecule_total),
            ]
        )

    print(f"Reference database is ready: {args.db}")


if __name__ == "__main__":
    main()
