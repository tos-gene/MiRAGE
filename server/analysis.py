"""Thin HTTP/job-state compatibility adapter over `mirage_core.engine_core` (`R-15`).

Enforces a strict one-way `server/ -> mirage_core/` dependency DAG while preserving 100% attribute
and `unittest.mock.patch.object(server.analysis, ...)` forwarding transparency for all callers.
"""
from __future__ import annotations

import sys
import types
from typing import Any

from mirage_core import engine_core as _engine_core

_LOCAL_ATTRS: frozenset[str] = frozenset(
    {
        "__name__",
        "__doc__",
        "__package__",
        "__loader__",
        "__spec__",
        "__path__",
        "__file__",
        "__cached__",
        "__builtins__",
        "_engine_core",
        "_LOCAL_ATTRS",
        "_ServerAnalysisCompatModule",
    }
)


class _ServerAnalysisCompatModule(types.ModuleType):
    """Module facade forwarding attribute reads, writes, and `mock.patch.object` mutations to `mirage_core.engine_core`."""

    def __getattribute__(self, name: str) -> Any:
        if name in _LOCAL_ATTRS or name in ("__dict__", "__class__"):
            return super().__getattribute__(name)
        return getattr(_engine_core, name)

    def __setattr__(self, name: str, value: Any) -> None:
        if name in _LOCAL_ATTRS:
            super().__setattr__(name, value)
            return
        setattr(_engine_core, name, value)
        super().__setattr__(name, value)

    def __delattr__(self, name: str) -> None:
        if name in _LOCAL_ATTRS:
            super().__delattr__(name)
            return
        if hasattr(_engine_core, name):
            delattr(_engine_core, name)
        if name in self.__dict__:
            super().__delattr__(name)

    def __dir__(self) -> list[str]:
        return sorted(set(super().__dir__()) | set(dir(_engine_core)))


_self_mod = sys.modules.get(__name__)
if _self_mod is not None:
    for _k, _v in _engine_core.__dict__.items():
        if _k not in _LOCAL_ATTRS and not _k.startswith("__"):
            _self_mod.__dict__[_k] = _v
    _self_mod.__class__ = _ServerAnalysisCompatModule
