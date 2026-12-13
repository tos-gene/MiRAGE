"""Zero-dependency PEP 517 / PEP 427 deterministic build backend for MiRAGE (`Ext-10`, `R-17`, `G-07`).

Enables `python3 -m pip wheel --no-deps --no-build-isolation .` and `pip install`
in air-gapped clean-room Python >= 3.10 environments without `setuptools`:
  - Enforces exact `pyproject.toml` version parity with `mirage_core.MODEL_VERSION`.
  - Packages `mirage_core/` directly, relocates `server/*.py` -> `mirage_core/_server/*.py`
    and `scripts/*.py` -> `mirage_core/_scripts/*.py` (zero top-level `site-packages/server/`
    or `site-packages/scripts/` directory collisions).
  - Installs a 1-line `mirage_core_server_compat.pth` hook registering a tail-priority
    `sys.meta_path` fallback finder (`mirage_core._legacy_server_finder`) so legacy scripts
    importing `from server import analysis` work out-of-the-box without shadowing any real
    `server` package (configurable via `-C server-shim=pth|files|off` or `MIRAGE_WHEEL_SERVER_SHIM`).
  - Honors `SOURCE_DATE_EPOCH` (defaulting to deterministic `2026-01-01T00:00:00Z`) and normalizes
    zip/tar permissions and UID/GID so consecutive wheel and sdist builds are bit-for-bit identical.
  - Includes `tests/` in `sdist` for downstream Linux/conda distribution test verification while
    keeping binary wheels lean.
"""
from __future__ import annotations

import ast
import base64
import csv
import datetime as _dt
import gzip
import hashlib
import io
import os
from pathlib import Path
import tarfile
import tomllib
from typing import Any
import zipfile

PROJECT_ROOT = Path(__file__).resolve().parent
_DEFAULT_EPOCH = 1767225600  # 2026-01-01T00:00:00Z


def _resolve_source_epoch() -> int:
    raw = os.environ.get("SOURCE_DATE_EPOCH", "").strip()
    if raw.isdigit():
        # ZIP format minimum timestamp is 1980-01-01 (315532800)
        return max(315532800, int(raw))
    return _DEFAULT_EPOCH


def _zip_date_tuple(epoch: int) -> tuple[int, int, int, int, int, int]:
    dt = _dt.datetime.fromtimestamp(epoch, tz=_dt.timezone.utc)
    return (dt.year, dt.month, dt.day, dt.hour, dt.minute, dt.second)


def _resolve_server_shim_mode(config_settings: dict[str, Any] | None) -> str:
    mode = ""
    if isinstance(config_settings, dict):
        mode = str(config_settings.get("server-shim") or config_settings.get("server_shim") or "").strip().lower()
    if not mode:
        mode = os.environ.get("MIRAGE_WHEEL_SERVER_SHIM", "pth").strip().lower()
    if mode not in {"pth", "files", "off"}:
        raise ValueError(f"Unsupported server-shim mode {mode!r}; expected 'pth', 'files', or 'off'.")
    return mode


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


_PTH_SERVER_SHIM_BYTES = b"import mirage_core._legacy_server_finder as _f; _f.install()\n"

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


def _iter_wheel_entries(shim_mode: str = "pth") -> list[tuple[str, bytes]]:
    """Collect `(arc_rel_path, raw_bytes)` for the clean deterministic wheel layout (`R-17`, `G-07`)."""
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

    # 3) Legacy `server` compatibility (`pth` zero-collision finder by default, optional `files` or `off`)
    if shim_mode == "pth":
        entries["mirage_core_server_compat.pth"] = _PTH_SERVER_SHIM_BYTES
    elif shim_mode == "files":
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


def _write_deterministic_zip_entry(
    zf: zipfile.ZipFile,
    arc_rel: str,
    raw: bytes,
    date_tuple: tuple[int, int, int, int, int, int],
) -> None:
    zi = zipfile.ZipInfo(filename=arc_rel, date_time=date_tuple)
    zi.compress_type = zipfile.ZIP_DEFLATED
    zi.create_system = 3  # Unix
    zi.external_attr = (0o100644 & 0xFFFF) << 16
    zf.writestr(zi, raw)


def _iter_sdist_source_files() -> list[tuple[str, Path]]:
    items: list[tuple[str, Path]] = []
    _mv, sidecar_fn = _read_mirage_core_version_and_sidecar()
    for pkg_dir in ("mirage_core", "server", "scripts", "public", "sql", "tests"):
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
        "data/README.md",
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
    _ = metadata_directory
    shim_mode = _resolve_server_shim_mode(config_settings)
    epoch = _resolve_source_epoch()
    date_tuple = _zip_date_tuple(epoch)
    _raw_name, norm_name, version = _dist_name_and_version()
    wheel_name = f"{norm_name}-{version}-py3-none-any.whl"
    dist_info_name = f"{norm_name}-{version}.dist-info"
    out_path = Path(wheel_directory) / wheel_name
    out_path.parent.mkdir(parents=True, exist_ok=True)

    rec_rows: list[tuple[str, str, str]] = []
    with zipfile.ZipFile(out_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for arc_rel, raw in _iter_wheel_entries(shim_mode=shim_mode):
            _write_deterministic_zip_entry(zf, arc_rel, raw, date_tuple)
            dg, sz = _record_digest(raw)
            rec_rows.append((arc_rel, dg, sz))
        for fn, content in sorted(_build_dist_info_files().items()):
            arc_info = f"{dist_info_name}/{fn}"
            _write_deterministic_zip_entry(zf, arc_info, content, date_tuple)
            dg, sz = _record_digest(content)
            rec_rows.append((arc_info, dg, sz))
        rec_arc = f"{dist_info_name}/RECORD"
        rec_rows.append((rec_arc, "", ""))
        rec_buf = io.StringIO()
        csv.writer(rec_buf, lineterminator="\n").writerows(rec_rows)
        _write_deterministic_zip_entry(zf, rec_arc, rec_buf.getvalue().encode("utf-8"), date_tuple)
    return wheel_name


def build_sdist(
    sdist_directory: str,
    config_settings: dict[str, Any] | None = None,
) -> str:
    _ = config_settings
    epoch = _resolve_source_epoch()
    _raw_name, norm_name, version = _dist_name_and_version()
    base_dir = f"{norm_name}-{version}"
    sdist_name = f"{base_dir}.tar.gz"
    out_path = Path(sdist_directory) / sdist_name
    out_path.parent.mkdir(parents=True, exist_ok=True)

    top_docs = [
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
        "REVISION_ARCHIVE.md",
        "RELEASE_NOTES.md",
        "DESIGN_DECISIONS_v1_25_4.md",
    ]
    for p_md in sorted(PROJECT_ROOT.glob("REVISION_ARCHIVE*.md")) + sorted(PROJECT_ROOT.glob("RELEASE_NOTES*.md")):
        if p_md.name not in top_docs:
            top_docs.append(p_md.name)

    all_files: list[tuple[str, bytes]] = []
    seen_arcs: set[str] = set()
    for top_fn in top_docs:
        tp = PROJECT_ROOT / top_fn
        if tp.is_file():
            arc = f"{base_dir}/{top_fn}"
            all_files.append((arc, tp.read_bytes()))
            seen_arcs.add(arc)
    for arc_rel, src_p in _iter_sdist_source_files():
        arc = f"{base_dir}/{arc_rel}"
        if arc not in seen_arcs:
            all_files.append((arc, src_p.read_bytes()))
            seen_arcs.add(arc)

    with out_path.open("wb") as raw_fh:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw_fh, mtime=epoch) as gz_fh:
            with tarfile.open(mode="w", fileobj=gz_fh, format=tarfile.PAX_FORMAT) as tf:
                for arc, data in sorted(all_files, key=lambda kv: kv[0]):
                    ti = tarfile.TarInfo(name=arc)
                    ti.size = len(data)
                    ti.mtime = epoch
                    ti.mode = 0o644
                    ti.uid = 0
                    ti.gid = 0
                    ti.uname = ""
                    ti.gname = ""
                    tf.addfile(ti, io.BytesIO(data))
    return sdist_name
