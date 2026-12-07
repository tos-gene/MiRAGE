"""Zero-overhead SQLite snapshot caching, O(1) read-only hash verification, and N+1 query elimination (`P3-01`, `P3-02`)."""
from __future__ import annotations

import hashlib
import json
import os
import sqlite3
import stat
import sys
import tempfile
import threading
from pathlib import Path
from typing import Any

_IO_CACHE_LOCK = threading.RLock()
_FILE_STAT_TO_HASH: dict[tuple[int, int, int, int], str] = {}
_RAW_FILE_SHA256_TO_REFDB_HASH: dict[str, str] = {}
_FAMILY_MAP_BY_DB_HASH: dict[str, dict[str, tuple[str, ...]]] = {}
_CONFIG_PAYLOAD_CACHE: dict[str, dict[str, Any]] = {}
_PERSISTENT_DIGEST_CACHE_LOADED = False


def get_secure_user_cache_dir() -> Path | None:
    """Return a user-owned `0700` cache directory immune to `/tmp` symlink/pre-creation attacks (`P0-5`)."""
    env_override = os.environ.get("MIRAGE_CACHE_DIR", "").strip()
    uid = os.getuid() if hasattr(os, "getuid") else 0
    cand = Path(env_override) if env_override else (Path(tempfile.gettempdir()) / f"mirage_cache_u{uid}")
    try:
        if not cand.exists():
            cand.mkdir(mode=0o700, parents=True, exist_ok=True)
        st = os.lstat(cand)
        if stat.S_ISLNK(st.st_mode) or not stat.S_ISDIR(st.st_mode):
            return None
        if hasattr(os, "getuid") and st.st_uid != uid:
            return None
        if os.name == "posix" and (st.st_mode & 0o077) != 0:
            os.chmod(cand, 0o700)
            st2 = os.lstat(cand)
            if (st2.st_mode & 0o077) != 0 or (hasattr(os, "getuid") and st2.st_uid != uid):
                return None
        return cand
    except OSError:
        return None


def _persistent_digest_cache_path() -> Path | None:
    cdir = get_secure_user_cache_dir()
    return (cdir / "mirage_refdb_v4_digest_cache.json") if cdir is not None else None


def _ensure_persistent_digest_cache_loaded() -> None:
    global _PERSISTENT_DIGEST_CACHE_LOADED
    if _PERSISTENT_DIGEST_CACHE_LOADED:
        return
    _PERSISTENT_DIGEST_CACHE_LOADED = True
    cpath = _persistent_digest_cache_path()
    if cpath is None:
        return
    try:
        st = os.lstat(cpath)
        if stat.S_ISLNK(st.st_mode) or not stat.S_ISREG(st.st_mode):
            return
        if hasattr(os, "getuid") and st.st_uid != os.getuid():
            return
        raw = json.loads(cpath.read_text(encoding="utf-8"))
        if isinstance(raw, dict):
            for k, v in raw.items():
                if isinstance(k, str) and len(k) == 64 and isinstance(v, str) and v.startswith("sha256:"):
                    _RAW_FILE_SHA256_TO_REFDB_HASH[k] = v
    except Exception:
        pass


def compute_clean_sqlite_file_sha256(db_file: str, *, min_bytes: int = 4 * 1024 * 1024) -> str | None:
    """Compute C-speed OpenSSL SHA-256 over all bytes of a clean (zero-WAL) on-disk SQLite file (`~80 ms` for 197 MB).

    Returns `None` if `db_file` is `< min_bytes`, in-memory, missing, or has any active non-empty `-wal` file.
    Because `mirage_refdb_v4` is a deterministic function of the SQLite tables, identical raw file SHA-256
    with zero WAL frames cryptographically pins the exact `mirage_refdb_v4` content digest across processes.
    """
    tok = fast_file_stat_token(db_file)
    if tok is None or tok[2] < min_bytes:
        return None
    clean_path = db_file.split("?", 1)[0].removeprefix("file:")
    try:
        with open(clean_path, "rb") as fh:
            if hasattr(hashlib, "file_digest"):
                digest = hashlib.file_digest(fh, "sha256").hexdigest()
            else:  # pragma: no cover
                h = hashlib.sha256()
                while chunk := fh.read(1024 * 1024):
                    h.update(chunk)
                digest = h.hexdigest()
        tok_after = fast_file_stat_token(db_file)
        if tok_after != tok:
            return None
        return digest
    except OSError:
        return None


def lookup_persistent_refdb_hash_by_file_sha256(raw_file_sha256: str | None) -> str | None:
    if not raw_file_sha256:
        return None
    with _IO_CACHE_LOCK:
        _ensure_persistent_digest_cache_loaded()
        return _RAW_FILE_SHA256_TO_REFDB_HASH.get(raw_file_sha256)


def store_persistent_refdb_hash_by_file_sha256(raw_file_sha256: str | None, refdb_hash: str) -> None:
    if not raw_file_sha256 or not refdb_hash or not refdb_hash.startswith("sha256:"):
        return
    with _IO_CACHE_LOCK:
        _ensure_persistent_digest_cache_loaded()
        if _RAW_FILE_SHA256_TO_REFDB_HASH.get(raw_file_sha256) == refdb_hash:
            return
        if len(_RAW_FILE_SHA256_TO_REFDB_HASH) >= 32:
            _RAW_FILE_SHA256_TO_REFDB_HASH.clear()
        _RAW_FILE_SHA256_TO_REFDB_HASH[raw_file_sha256] = refdb_hash
        snapshot = dict(_RAW_FILE_SHA256_TO_REFDB_HASH)
    cpath = _persistent_digest_cache_path()
    if cpath is None:
        return
    try:
        tmp_p = cpath.with_suffix(f".{os.getpid()}.tmp")
        fd = os.open(str(tmp_p), os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(snapshot, sort_keys=True))
        os.replace(tmp_p, cpath)
    except OSError:
        pass


def fast_file_stat_token(db_file: str) -> tuple[int, int, int, int] | None:
    """Return `(st_dev, st_ino, st_size, st_mtime_ns)` if `db_file` exists on disk and has no active non-empty WAL."""
    if not db_file or db_file == ":memory:" or db_file.startswith("file::memory:"):
        return None
    clean_path = db_file.split("?", 1)[0].removeprefix("file:")
    try:
        st = os.stat(clean_path)
        wal_path = clean_path + "-wal"
        if os.path.exists(wal_path) and os.path.getsize(wal_path) > 0:
            return None
        return (int(st.st_dev), int(st.st_ino), int(st.st_size), int(st.st_mtime_ns))
    except OSError:
        return None


def get_fast_db_file_fingerprint(db_path: os.PathLike[str] | str) -> tuple[int, int, int, int] | None:
    """Return an O(1) `(st_dev, st_ino, st_size, st_mtime_ns)` fingerprint for `/api/config` caching (`E-06`)."""
    return fast_file_stat_token(str(db_path))


def get_cached_hash_for_clean_readonly_conn(conn: sqlite3.Connection, db_file: str) -> str | None:
    """Return cached 64-hex `sha256:...` for clean (`total_changes == 0`) on-disk DB even inside `BEGIN DEFERRED`."""
    if conn.total_changes > 0:
        return None
    tok = fast_file_stat_token(db_file)
    if tok is None:
        return None
    with _IO_CACHE_LOCK:
        hit = _FILE_STAT_TO_HASH.get(tok)
    if hit is not None:
        return hit
    raw_sha = compute_clean_sqlite_file_sha256(db_file)
    persisted = lookup_persistent_refdb_hash_by_file_sha256(raw_sha)
    if persisted is not None:
        record_cached_hash_for_clean_file(db_file, persisted)
    return persisted


def record_cached_hash_for_clean_file(db_file: str, db_hash: str) -> None:
    tok = fast_file_stat_token(db_file)
    if tok is None or not db_hash:
        return
    with _IO_CACHE_LOCK:
        if len(_FILE_STAT_TO_HASH) >= 32:
            _FILE_STAT_TO_HASH.clear()
        _FILE_STAT_TO_HASH[tok] = db_hash


def get_mirna_to_families_map(conn: sqlite3.Connection, db_hash: str | None = None) -> dict[str, tuple[str, ...]]:
    """Preload all `canonical_name -> tuple(sorted(targetscan_family))` mappings once per DB hash (`E-02`)."""
    if db_hash and conn.total_changes == 0:
        with _IO_CACHE_LOCK:
            cached = _FAMILY_MAP_BY_DB_HASH.get(db_hash)
        if cached is not None:
            return cached

    old_rf = conn.row_factory
    conn.row_factory = None
    try:
        tables = {str(r[0]) for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
        raw_map: dict[str, set[str]] = {}
        if "targetscan_family_member" in tables:
            for cname, fam in conn.execute("SELECT canonical_name, targetscan_family FROM targetscan_family_member"):
                if cname and fam:
                    raw_map.setdefault(sys.intern(str(cname)), set()).add(sys.intern(str(fam)))
    finally:
        conn.row_factory = old_rf
    out = {k: tuple(sorted(v)) for k, v in raw_map.items()}
    if db_hash and conn.total_changes == 0:
        with _IO_CACHE_LOCK:
            if len(_FAMILY_MAP_BY_DB_HASH) >= 8:
                _FAMILY_MAP_BY_DB_HASH.clear()
            _FAMILY_MAP_BY_DB_HASH[db_hash] = out
    return out


def get_cached_api_config(key: str) -> dict[str, Any] | None:
    with _IO_CACHE_LOCK:
        val = _CONFIG_PAYLOAD_CACHE.get(key)
        return dict(val) if val is not None else None


def open_readonly_sqlite(db_path: Path | str) -> sqlite3.Connection:
    """Open `db_path` in strict SQLite read-only URI mode (`?mode=ro`, `PRAGMA query_only = ON`)."""
    resolved = Path(db_path).expanduser().resolve()
    conn = sqlite3.connect(f"{resolved.as_uri()}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA query_only = ON")
    return conn


def set_cached_api_config(key: str, payload: dict[str, Any]) -> None:
    with _IO_CACHE_LOCK:
        if len(_CONFIG_PAYLOAD_CACHE) >= 8:
            _CONFIG_PAYLOAD_CACHE.clear()
        _CONFIG_PAYLOAD_CACHE[key] = dict(payload)
