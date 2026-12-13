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


_DEFAULT_PROVENANCE_SCRIPTS: tuple[str, ...] = (
    "scripts/run_benchmark_evaluation.py",
    "scripts/benchmark_rank_contrast.py",
    "scripts/build_biophysical_sidecar.py",
    "scripts/prepare_geo_hek293t.py",
    "scripts/replay_geo_libraries.py",
    "scripts/replay_external_hela.py",
    "scripts/replay_modality_and_chronic.py",
)


def _resolve_provenance_roots(repo_root: Path | None = None) -> tuple[Path, Path, bool]:
    """Return `(base_root, mc_dir, prefer_wheel_layout)` across both repo checkouts and installed wheels."""
    own_mc = Path(__file__).resolve().parent
    if repo_root is None:
        mc_dir = own_mc
        base_root = own_mc.parent
    else:
        cand = Path(repo_root).resolve()
        if cand.name == "mirage_core" and (cand / "__init__.py").is_file():
            mc_dir = cand
            base_root = cand.parent
        elif (cand / "mirage_core" / "__init__.py").is_file():
            base_root = cand
            mc_dir = cand / "mirage_core"
        else:
            base_root = cand
            mc_dir = own_mc
    is_repo_checkout = (base_root / "pyproject.toml").is_file() and (base_root / "server" / "analysis.py").is_file()
    prefer_wheel = (not is_repo_checkout) and (mc_dir / "_server").is_dir()
    return base_root, mc_dir, prefer_wheel


def resolve_provenance_single_file(rel_path: str, repo_root: Path | None = None) -> Path | None:
    """Resolve a canonical logical repo path (e.g. `'server/analysis.py'`) to its physical `Path` in repo or wheel."""
    norm = str(rel_path).replace("\\", "/").lstrip("/")
    if not norm or norm == "scripts/__init__.py":
        return None
    base_root, mc_dir, prefer_wheel = _resolve_provenance_roots(repo_root)
    wheel_cand: Path | None = None
    if norm.startswith("mirage_core/"):
        sub = norm[len("mirage_core/") :]
        if not sub.startswith(("_server/", "_scripts/", "_resources/")):
            wheel_cand = mc_dir / sub
    elif norm.startswith("server/"):
        wheel_cand = mc_dir / "_server" / norm[len("server/") :]
    elif norm.startswith("scripts/"):
        wheel_cand = mc_dir / "_scripts" / norm[len("scripts/") :]
    elif norm.startswith("data/sidecars/"):
        wheel_cand = mc_dir / "_resources" / "sidecars" / norm[len("data/sidecars/") :]
    elif norm.startswith("data/"):
        wheel_cand = mc_dir / "_resources" / "data" / norm[len("data/") :]
    elif norm.startswith("public/"):
        wheel_cand = mc_dir / "_resources" / "public" / norm[len("public/") :]
    elif norm.startswith("sql/"):
        wheel_cand = mc_dir / "_resources" / "sql" / norm[len("sql/") :]

    repo_cand = base_root / norm
    ordered = (wheel_cand, repo_cand) if prefer_wheel else (repo_cand, wheel_cand)
    for cand_p in ordered:
        if cand_p is not None and cand_p.is_file():
            return cand_p
    return None


def resolve_provenance_file_map(
    repo_root: Path | None = None,
    *,
    extra_files: tuple[str, ...] | list[str] = (),
) -> dict[str, Path]:
    """Return ordered `{logical_rel_path: physical_path}` identical across repo checkouts and installed wheels (`G-20`)."""
    base_root, mc_dir, prefer_wheel = _resolve_provenance_roots(repo_root)
    out: dict[str, Path] = {}

    def _add_logical(rel_p: str) -> None:
        norm = str(rel_p).replace("\\", "/").lstrip("/")
        if norm and norm not in out:
            phys = resolve_provenance_single_file(norm, base_root)
            if phys is not None:
                out[norm] = phys

    if mc_dir.is_dir():
        for py_f in sorted(mc_dir.glob("*.py")):
            _add_logical(f"mirage_core/{py_f.name}")

    srv_dir = (
        (mc_dir / "_server")
        if (prefer_wheel and (mc_dir / "_server").is_dir())
        else ((base_root / "server") if (base_root / "server").is_dir() else (mc_dir / "_server"))
    )
    if srv_dir.is_dir():
        for py_f in sorted(srv_dir.glob("*.py")):
            _add_logical(f"server/{py_f.name}")

    for script_rel in (*_DEFAULT_PROVENANCE_SCRIPTS, *extra_files):
        _add_logical(str(script_rel))
    return out


def discover_provenance_source_files(
    repo_root: Path | None = None,
    *,
    extra_files: tuple[str, ...] | list[str] = (),
) -> tuple[str, ...]:
    """Dynamically enumerate canonical Python & sidecar files for replay provenance digests (`G-20`)."""
    return tuple(resolve_provenance_file_map(repo_root, extra_files=extra_files).keys())
