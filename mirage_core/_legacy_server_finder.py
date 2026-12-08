"""Tail-priority `sys.meta_path` legacy `server.*` compatibility finder (`G-07`, `R-17`).

Satisfies both strict PyPI/conda-forge `site-packages/` hygiene (zero top-level `server/` files written
to `site-packages/`) AND 100% out-of-the-box legacy script compatibility (`from server import analysis`,
`import server.app`):
  - Appended at the **end** of `sys.meta_path` (strictly after `importlib.machinery.PathFinder`).
  - If the user's working directory or another installed distribution defines a real `server` package,
    standard `PathFinder` wins with zero shadowing and zero collision.
  - Only when `server` would otherwise raise `ModuleNotFoundError` does this finder alias `server`,
    `server.analysis`, and `server.app` to `mirage_core._server.*` (or local `mirage_core.engine_core`).
"""
from __future__ import annotations

import importlib
import importlib.abc
import importlib.machinery
import importlib.util
import sys
import types
from typing import Sequence

_SUPPORTED = frozenset({"server", "server.analysis", "server.app"})


class _MirageLegacyServerLoader(importlib.abc.Loader):
    def create_module(self, spec: importlib.machinery.ModuleSpec) -> types.ModuleType | None:
        name = spec.name
        if name == "server":
            mod = types.ModuleType("server")
            mod.__path__ = []  # mark as namespace/package for `from server import analysis`
            mod.__package__ = "server"
            return mod
        if name == "server.analysis":
            try:
                target = importlib.import_module("mirage_core._server.analysis")
            except ImportError:
                target = importlib.import_module("mirage_core.engine_core")
            sys.modules["server.analysis"] = target
            return target
        if name == "server.app":
            target = importlib.import_module("mirage_core._server.app")
            sys.modules["server.app"] = target
            return target
        return None

    def exec_module(self, module: types.ModuleType) -> None:
        if module.__name__ == "server":
            def _getattr(attr: str) -> object:
                if attr in {"analysis", "app"}:
                    return importlib.import_module(f"server.{attr}")
                raise AttributeError(f"module 'server' has no attribute {attr!r}")

            module.__dict__["__getattr__"] = _getattr


class _MirageLegacyServerFinder(importlib.abc.MetaPathFinder):
    _loader = _MirageLegacyServerLoader()

    def find_spec(
        self,
        fullname: str,
        path: Sequence[str] | None,
        target: types.ModuleType | None = None,
    ) -> importlib.machinery.ModuleSpec | None:
        _ = (path, target)
        if fullname not in _SUPPORTED:
            return None
        is_pkg = fullname == "server"
        return importlib.machinery.ModuleSpec(fullname, self._loader, is_package=is_pkg)


_FINDER_SINGLETON = _MirageLegacyServerFinder()


def install() -> None:
    """Append `_FINDER_SINGLETON` to the tail of `sys.meta_path` if not already present."""
    if not any(isinstance(f, _MirageLegacyServerFinder) for f in sys.meta_path):
        sys.meta_path.append(_FINDER_SINGLETON)
