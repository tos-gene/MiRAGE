"""CLI entrypoint for `python3 -m mirage_core` (`G-20`, acyclic module DAG)."""
from __future__ import annotations

from pathlib import Path
import sys


def _run() -> int:
    repo_root = Path(__file__).resolve().parents[1]
    if str(repo_root) not in sys.path:
        sys.path.insert(0, str(repo_root))
    from mirage_core.cli import main

    return int(main() or 0)


if __name__ == "__main__":
    raise SystemExit(_run())
