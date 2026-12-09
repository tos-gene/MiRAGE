"""Acyclic leaf runtime namespace proxy & dynamic provenance file manifest (`G-20`).

Breaks every residual bottom-of-file circular import across `mirage_core` submodules so every module can be imported standalone in a
fresh Python process (`python3 -c "import mirage_core.reverse_engine"`) while preserving 100%
live attribute lookup and `unittest.mock.patch.object(server.analysis, ...)` compatibility.
"""
from __future__ import annotations

import importlib
from pathlib import Path
import sys
from typing import Any


class _EngineCoreDynamicProxy:
    """Zero-import-time dynamic proxy forwarding attribute access to `mirage_core.engine_core` (`P2-3`)."""

    __slots__ = ("_mod",)

    def __init__(self) -> None:
        object.__setattr__(self, "_mod", None)

    def _resolve(self) -> Any:
        mod = object.__getattribute__(self, "_mod")
        if mod is not None:
            return mod
        mod = sys.modules.get("mirage_core.engine_core")
        if mod is None:
            mod = importlib.import_module("mirage_core.engine_core")
        object.__setattr__(self, "_mod", mod)
        return mod

    def __getattr__(self, name: str) -> Any:
        mod = object.__getattribute__(self, "_mod")
        if mod is None:
            mod = self._resolve()
        return getattr(mod, name)

    def __setattr__(self, name: str, value: Any) -> None:
        setattr(self._resolve(), name, value)

    def __delattr__(self, name: str) -> None:
        delattr(self._resolve(), name)


engine_proxy = _EngineCoreDynamicProxy()


def discover_provenance_source_files(
    repo_root: Path | None = None,
    *,
    extra_files: tuple[str, ...] | list[str] = (),
) -> tuple[str, ...]:
    """Dynamically enumerate canonical Python & sidecar files for replay provenance digests (`G-20`)."""
    root = (repo_root or Path(__file__).resolve().parents[1]).resolve()
    rel_paths: list[str] = []
    seen: set[str] = set()

    def _add(rel_p: str) -> None:
        if rel_p not in seen and (root / rel_p).is_file():
            seen.add(rel_p)
            rel_paths.append(rel_p)

    for sub_dir in ("mirage_core", "server"):
        d_p = root / sub_dir
        if d_p.is_dir():
            for py_f in sorted(d_p.glob("*.py")):
                _add(f"{sub_dir}/{py_f.name}")
    for script_rel in (
        "scripts/run_benchmark_evaluation.py",
        "scripts/benchmark_rank_contrast.py",
        "scripts/build_biophysical_sidecar.py",
        "scripts/prepare_geo_hek293t.py",
        "scripts/replay_geo_libraries.py",
        "scripts/replay_external_hela.py",
        "scripts/replay_modality_and_chronic.py",
        *extra_files,
    ):
        _add(str(script_rel))
    return tuple(rel_paths)
