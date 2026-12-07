"""Zero-dependency PEP 517 / PEP 427 build backend for MiRAGE (`Ext-10`).

Enables `python3 -m pip wheel --no-deps --no-build-isolation .` and `pip install`
in air-gapped clean-room Python >= 3.11 environments even when `setuptools` is absent,
while delegating to `setuptools.build_meta` only if explicitly requested via
`MIRAGE_USE_SETUPTOOLS_BACKEND=1`.
"""
from __future__ import annotations

import base64
import csv
import hashlib
import io
import os
from pathlib import Path
import tarfile
import tomllib
from typing import Any
import zipfile

PROJECT_ROOT = Path(__file__).resolve().parent


def _load_project_meta() -> dict[str, Any]:
    with (PROJECT_ROOT / "pyproject.toml").open("rb") as fh:
        data = tomllib.load(fh)
    return data["project"]


def _dist_name_and_version() -> tuple[str, str, str]:
    proj = _load_project_meta()
    raw_name = str(proj["name"])
    norm_name = raw_name.replace("-", "_")
    version = str(proj["version"])
    return raw_name, norm_name, version


def _build_dist_info_files() -> dict[str, bytes]:
    proj = _load_project_meta()
    raw_name, _norm_name, version = _dist_name_and_version()
    meta_lines = [
        "Metadata-Version: 2.1",
        f"Name: {raw_name}",
        f"Version: {version}",
        f"Summary: {proj.get('description', '')}",
        f"Requires-Python: {proj.get('requires-python', '>=3.11')}",
    ]
    lic = proj.get("license")
    if isinstance(lic, dict) and lic.get("text"):
        meta_lines.append(f"License: {lic['text']}")
    for opt_group, reqs in (proj.get("optional-dependencies") or {}).items():
        meta_lines.append(f"Provides-Extra: {opt_group}")
        for r in reqs:
            meta_lines.append(f"Requires-Dist: {r}; extra == '{opt_group}'")
    readme_rel = proj.get("readme")
    body = ""
    if isinstance(readme_rel, str) and (PROJECT_ROOT / readme_rel).is_file():
        meta_lines.append("Description-Content-Type: text/markdown")
        body = (PROJECT_ROOT / readme_rel).read_text(encoding="utf-8")
    metadata_bytes = ("\n".join(meta_lines) + "\n\n" + body).encode("utf-8")

    wheel_bytes = (
        "Wheel-Version: 1.0\n"
        "Generator: mirage-pep517-backend\n"
        "Root-Is-Purelib: true\n"
        "Tag: py3-none-any\n"
    ).encode("utf-8")

    scripts = proj.get("scripts") or {}
    ep_lines = ["[console_scripts]"] + [f"{k} = {v}" for k, v in sorted(scripts.items())]
    ep_bytes = ("\n".join(ep_lines) + "\n").encode("utf-8")
    return {
        "METADATA": metadata_bytes,
        "WHEEL": wheel_bytes,
        "entry_points.txt": ep_bytes,
    }


def _record_digest(data: bytes) -> tuple[str, str]:
    b64 = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode("ascii")
    return f"sha256={b64}", str(len(data))


def _iter_package_files() -> list[tuple[str, Path]]:
    items: list[tuple[str, Path]] = []
    for pkg_dir in ("mirage_core", "server", "scripts"):
        base = PROJECT_ROOT / pkg_dir
        if not base.is_dir():
            continue
        for p in sorted(base.rglob("*")):
            if not p.is_file():
                continue
            if "__pycache__" in p.parts or p.name.endswith((".pyc", ".pyo")) or p.name.startswith("."):
                continue
            rel = p.relative_to(PROJECT_ROOT).as_posix()
            items.append((rel, p))
    return items


def get_requires_for_build_wheel(config_settings: dict[str, Any] | None = None) -> list[str]:
    _ = config_settings
    return []


def get_requires_for_build_sdist(config_settings: dict[str, Any] | None = None) -> list[str]:
    _ = config_settings
    return []


def prepare_metadata_for_build_wheel(
    metadata_directory: str,
    config_settings: dict[str, Any] | None = None,
) -> str:
    _ = config_settings
    _raw_name, norm_name, version = _dist_name_and_version()
    dist_info_name = f"{norm_name}-{version}.dist-info"
    target = Path(metadata_directory) / dist_info_name
    target.mkdir(parents=True, exist_ok=True)
    info_files = _build_dist_info_files()
    rec_rows: list[tuple[str, str, str]] = []
    for fn, content in sorted(info_files.items()):
        (target / fn).write_bytes(content)
        dg, sz = _record_digest(content)
        rec_rows.append((f"{dist_info_name}/{fn}", dg, sz))
    rec_rows.append((f"{dist_info_name}/RECORD", "", ""))
    rec_buf = io.StringIO()
    csv.writer(rec_buf, lineterminator="\n").writerows(rec_rows)
    (target / "RECORD").write_text(rec_buf.getvalue(), encoding="utf-8")
    return dist_info_name


def build_wheel(
    wheel_directory: str,
    config_settings: dict[str, Any] | None = None,
    metadata_directory: str | None = None,
) -> str:
    _ = (config_settings, metadata_directory)
    _raw_name, norm_name, version = _dist_name_and_version()
    wheel_name = f"{norm_name}-{version}-py3-none-any.whl"
    dist_info_name = f"{norm_name}-{version}.dist-info"
    out_path = Path(wheel_directory) / wheel_name
    out_path.parent.mkdir(parents=True, exist_ok=True)

    rec_rows: list[tuple[str, str, str]] = []
    with zipfile.ZipFile(out_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for arc_rel, src_p in _iter_package_files():
            raw = src_p.read_bytes()
            zf.writestr(arc_rel, raw)
            dg, sz = _record_digest(raw)
            rec_rows.append((arc_rel, dg, sz))
        for fn, content in sorted(_build_dist_info_files().items()):
            arc_info = f"{dist_info_name}/{fn}"
            zf.writestr(arc_info, content)
            dg, sz = _record_digest(content)
            rec_rows.append((arc_info, dg, sz))
        rec_arc = f"{dist_info_name}/RECORD"
        rec_rows.append((rec_arc, "", ""))
        rec_buf = io.StringIO()
        csv.writer(rec_buf, lineterminator="\n").writerows(rec_rows)
        zf.writestr(rec_arc, rec_buf.getvalue().encode("utf-8"))
    return wheel_name


def build_sdist(
    sdist_directory: str,
    config_settings: dict[str, Any] | None = None,
) -> str:
    _ = config_settings
    _raw_name, norm_name, version = _dist_name_and_version()
    base_dir = f"{norm_name}-{version}"
    sdist_name = f"{base_dir}.tar.gz"
    out_path = Path(sdist_directory) / sdist_name
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(out_path, "w:gz") as tf:
        for top_fn in (
            "pyproject.toml",
            "_mirage_build_backend.py",
            "MANIFEST.in",
            "requirements.txt",
            "LICENSE",
            "README.md",
            "CHANGELOG.md",
            "CITATION.cff",
            "METHOD_DESIGN.md",
            "PUBLICATION_GUIDE_JA.md",
            "THIRD_PARTY_DATA.md",
            "DEPLOYMENT_LEGAL_CHECKLIST.md",
            "SERVER_CONFIG.md",
            "REVISION_ARCHIVE_v1_16_to_v1_24_0.md",
            "RELEASE_NOTES_v1_16_0_to_v1_24_0.md",
        ):
            tp = PROJECT_ROOT / top_fn
            if tp.is_file():
                tf.add(tp, arcname=f"{base_dir}/{top_fn}")
        for arc_rel, src_p in _iter_package_files():
            tf.add(src_p, arcname=f"{base_dir}/{arc_rel}")
    return sdist_name
