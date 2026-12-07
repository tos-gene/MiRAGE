"""Zero-dependency PEP 517 / PEP 427 build backend for MiRAGE (`Ext-10`, `R-17`).

Enables `python3 -m pip wheel --no-deps --no-build-isolation .` and `pip install`
in air-gapped clean-room Python >= 3.10 environments without `setuptools`:
  - Enforces exact `pyproject.toml` version parity with `mirage_core.MODEL_VERSION`.
  - Packages `mirage_core/` directly, relocates `server/*.py` -> `mirage_core/_server/*.py`
    and `scripts/*.py` -> `mirage_core/_scripts/*.py` (eliminating top-level `scripts` pollution).
  - Emits a lightweight 3-file `server/{__init__,analysis,app}.py` compatibility alias shim inside
    the wheel so legacy callers importing `from server import analysis` resolve the identical
    `mirage_core._server.analysis` module instance without shipping duplicate source code.
  - Dynamically bundles `public/*`, `sql/schema.sql`, `data/tissues.tsv`, and the canonical
    `data/sidecars/mirage_biophysical_atlas_v1_24_*.{npz,manifest.json}` into
    `mirage_core/_resources/` at build time (zero duplicate tracked copies in Git).
"""
from __future__ import annotations

import ast
import base64
import csv
import hashlib
import io
from pathlib import Path
import tarfile
import tomllib
from typing import Any
import zipfile

PROJECT_ROOT = Path(__file__).resolve().parent


def _read_mirage_core_version_and_sidecar() -> tuple[str, str]:
    init_txt = (PROJECT_ROOT / "mirage_core" / "__init__.py").read_text(encoding="utf-8")
    model_ver = ""
    for node in ast.parse(init_txt).body:
        if isinstance(node, ast.Assign):
            for t in node.targets:
                if isinstance(t, ast.Name) and t.id == "MODEL_VERSION" and isinstance(node.value, ast.Constant):
                    model_ver = str(node.value.value)
    sc_txt = (PROJECT_ROOT / "mirage_core" / "atlas_sidecar.py").read_text(encoding="utf-8")
    sidecar_fn = ""
    for node in ast.parse(sc_txt).body:
        if isinstance(node, ast.Assign):
            for t in node.targets:
                if isinstance(t, ast.Name) and t.id == "SIDECAR_FILENAME" and isinstance(node.value, ast.Constant):
                    sidecar_fn = str(node.value.value)
    return model_ver, sidecar_fn


def _load_project_meta() -> dict[str, Any]:
    with (PROJECT_ROOT / "pyproject.toml").open("rb") as fh:
        data = tomllib.load(fh)
    return data["project"]


def _dist_name_and_version() -> tuple[str, str, str]:
    proj = _load_project_meta()
    raw_name = str(proj["name"])
    norm_name = raw_name.replace("-", "_")
    version = str(proj["version"])
    model_ver, _ = _read_mirage_core_version_and_sidecar()
    if model_ver and version != model_ver:
        raise RuntimeError(
            f"Version mismatch between pyproject.toml ({version!r}) and mirage_core.MODEL_VERSION ({model_ver!r})."
        )
    return raw_name, norm_name, version


def _build_dist_info_files() -> dict[str, bytes]:
    proj = _load_project_meta()
    raw_name, _norm_name, version = _dist_name_and_version()
    meta_lines = [
        "Metadata-Version: 2.1",
        f"Name: {raw_name}",
        f"Version: {version}",
        f"Summary: {proj.get('description', '')}",
        f"Requires-Python: {proj.get('requires-python', '>=3.10')}",
    ]
    lic = proj.get("license")
    if isinstance(lic, dict) and lic.get("text"):
        meta_lines.append(f"License: {lic['text']}")
    for dep in proj.get("dependencies") or []:
        meta_lines.append(f"Requires-Dist: {dep}")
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


_SERVER_ALIAS_SHIMS: dict[str, bytes] = {
    "server/__init__.py": (
        '"""Compatibility alias package forwarding `server.*` to `mirage_core._server.*` (`R-17`)."""\n'
        "from __future__ import annotations\n"
        "import importlib\n"
        "from typing import Any\n\n"
        "def __getattr__(name: str) -> Any:\n"
        "    if name in {'analysis', 'app'}:\n"
        "        return importlib.import_module(f'server.{name}')\n"
        "    raise AttributeError(f'module {__name__!r} has no attribute {name!r}')\n"
    ).encode("utf-8"),
    "server/analysis.py": (
        '"""Compatibility alias shim aliasing `sys.modules["server.analysis"]` to `mirage_core._server.analysis`."""\n'
        "from __future__ import annotations\n"
        "import importlib, sys\n"
        "_mod = importlib.import_module('mirage_core._server.analysis')\n"
        "sys.modules[__name__] = _mod\n"
    ).encode("utf-8"),
    "server/app.py": (
        '"""Compatibility alias shim aliasing `sys.modules["server.app"]` to `mirage_core._server.app`."""\n'
        "from __future__ import annotations\n"
        "import importlib, sys\n"
        "_mod = importlib.import_module('mirage_core._server.app')\n"
        "sys.modules[__name__] = _mod\n"
    ).encode("utf-8"),
}


def _iter_wheel_entries() -> list[tuple[str, bytes]]:
    """Collect `(arc_rel_path, raw_bytes)` for the clean wheel layout (`R-17`)."""
    entries: dict[str, bytes] = {}
    _model_ver, sidecar_fn = _read_mirage_core_version_and_sidecar()

    # 1) Core `mirage_core/` Python modules (excluding any stale on-disk `_resources` duplicates)
    mc_base = PROJECT_ROOT / "mirage_core"
    for p in sorted(mc_base.rglob("*")):
        if not p.is_file():
            continue
        rel_parts = p.relative_to(mc_base).parts
        if "__pycache__" in rel_parts or "_resources" in rel_parts:
            continue
        if p.name.endswith((".pyc", ".pyo")) or p.name.startswith("."):
            continue
        entries[p.relative_to(PROJECT_ROOT).as_posix()] = p.read_bytes()

    # 2) Relocate `server/*.py` -> `mirage_core/_server/*.py` & `scripts/*.py` -> `mirage_core/_scripts/*.py`
    for src_pkg, dst_sub in (("server", "mirage_core/_server"), ("scripts", "mirage_core/_scripts")):
        src_dir = PROJECT_ROOT / src_pkg
        if not src_dir.is_dir():
            continue
        entries[f"{dst_sub}/__init__.py"] = f'"""Wheel-packaged `{src_pkg}` modules."""\n'.encode("utf-8")
        for p in sorted(src_dir.rglob("*.py")):
            if "__pycache__" in p.parts or p.name.startswith("."):
                continue
            sub_rel = p.relative_to(src_dir).as_posix()
            entries[f"{dst_sub}/{sub_rel}"] = p.read_bytes()

    # 3) Top-level `server/` compatibility alias shim (`R-17`)
    for shim_rel, shim_bytes in sorted(_SERVER_ALIAS_SHIMS.items()):
        entries[shim_rel] = shim_bytes

    # 4) Dynamically bundle runtime resources from single-source canonical paths into `mirage_core/_resources/`
    res_init = b'"""Packaged MiRAGE runtime resource directory."""\n'
    entries["mirage_core/_resources/__init__.py"] = res_init
    for sub_r in ("public", "sql", "data", "sidecars"):
        entries[f"mirage_core/_resources/{sub_r}/__init__.py"] = res_init

    pub_dir = PROJECT_ROOT / "public"
    if pub_dir.is_dir():
        for p in sorted(pub_dir.iterdir()):
            if p.is_file() and not p.name.startswith("."):
                entries[f"mirage_core/_resources/public/{p.name}"] = p.read_bytes()

    schema_p = PROJECT_ROOT / "sql" / "schema.sql"
    if schema_p.is_file():
        entries["mirage_core/_resources/sql/schema.sql"] = schema_p.read_bytes()

    tissues_p = PROJECT_ROOT / "data" / "tissues.tsv"
    if tissues_p.is_file():
        entries["mirage_core/_resources/data/tissues.tsv"] = tissues_p.read_bytes()

    sc_dir = PROJECT_ROOT / "data" / "sidecars"
    if sidecar_fn:
        sc_npz = sc_dir / sidecar_fn
        sc_man = sc_dir / sidecar_fn.replace(".npz", ".manifest.json")
        if sc_npz.is_file():
            entries[f"mirage_core/_resources/sidecars/{sc_npz.name}"] = sc_npz.read_bytes()
        if sc_man.is_file():
            entries[f"mirage_core/_resources/sidecars/{sc_man.name}"] = sc_man.read_bytes()

    return sorted(entries.items())


def _iter_sdist_source_files() -> list[tuple[str, Path]]:
    items: list[tuple[str, Path]] = []
    _mv, sidecar_fn = _read_mirage_core_version_and_sidecar()
    for pkg_dir in ("mirage_core", "server", "scripts", "public", "sql"):
        base = PROJECT_ROOT / pkg_dir
        if not base.is_dir():
            continue
        for p in sorted(base.rglob("*")):
            if not p.is_file():
                continue
            if "__pycache__" in p.parts or "_resources" in p.parts or p.name.endswith((".pyc", ".pyo")) or p.name.startswith("."):
                continue
            items.append((p.relative_to(PROJECT_ROOT).as_posix(), p))
    for extra_rel in (
        "data/tissues.tsv",
        "data/demo_mirna_input.csv",
        f"data/sidecars/{sidecar_fn}" if sidecar_fn else "",
        f"data/sidecars/{sidecar_fn.replace('.npz', '.manifest.json')}" if sidecar_fn else "",
    ):
        if extra_rel and (PROJECT_ROOT / extra_rel).is_file():
            items.append((extra_rel, PROJECT_ROOT / extra_rel))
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
        for arc_rel, raw in _iter_wheel_entries():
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
        for arc_rel, src_p in _iter_sdist_source_files():
            tf.add(src_p, arcname=f"{base_dir}/{arc_rel}")
    return sdist_name
