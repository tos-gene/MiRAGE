from __future__ import annotations

import os

for _blas_env_key in (
    "VECLIB_MAXIMUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_blas_env_key, "1")

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import contextlib
import hashlib
import json
import mimetypes
import shutil
import sqlite3
import sys
import tempfile
import threading
import time
import uuid
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any
from urllib.parse import unquote, urlparse


BASE_DIR = Path(__file__).resolve().parents[1]
SERVER_DIR = Path(__file__).resolve().parent
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))

from mirage_core.engine_core import (  # noqa: E402
    ANALYSIS_PRESET_PROFILES,
    CODE_PROVENANCE_VERSION,
    DEFAULT_AGO2_POOL_MODE,
    DEFAULT_STOICHIOMETRY_RATIO,
    GENOMIC_MIRNA_CLUSTERS,
    HUMAN_MULTI_LOCUS_PRECURSORS,
    JobCancelledError,
    MIRNA_NAMING_SCHEME,
    MODEL_VERSION,
    PERTURBATION_PRESETS,
    TOOL_NAME,
    discover_verified_isomir_catalog,
    get_cached_mirna_sequences_by_canonical,
    is_safe_result_filename,
    load_analysis_state,
    run_analysis,
    run_option_isomir,
    run_option_mediation_verification,
    run_option_mimic_dose_response,
    run_option_mirna_perturbation,
    run_option_reverse_mirage,
    run_option_stoichiometry_sensitivity,
    set_current_process_cancel_flag_path,
    set_current_thread_cancel_event,
    validate_job_id,
)
from mirage_core.io_sqlite import (  # noqa: E402
    get_cached_api_config,
    get_fast_db_file_fingerprint,
    set_cached_api_config,
)
from mirage_core.presets import DEFAULT_CANONICAL_PRESET_ID, SIGNATURE_DISCOVERY_SHOWCASES  # noqa: E402
from mirage_core.protocol_card import build_wetlab_protocol_card  # noqa: E402


PUBLIC_DIR = (
    (BASE_DIR / "public")
    if (BASE_DIR / "public" / "index.html").is_file()
    else (
        (BASE_DIR / "_resources" / "public")
        if (BASE_DIR / "_resources" / "public" / "index.html").is_file()
        else (BASE_DIR / "mirage_core" / "_resources" / "public")
    )
)
_ENDO_SEED7_CACHE_LOCK = threading.Lock()
_ENDO_SEED7_BY_FP_CACHE: dict[str, set[str]] = {}
DATA_DIR = BASE_DIR / "data"
_IN_SITE_PACKAGES = (
    ("site-packages" in BASE_DIR.parts)
    or ("dist-packages" in BASE_DIR.parts)
    or (SERVER_DIR.name == "_server")
)
DEFAULT_DB_PATH = (Path.cwd() / "data" / "reference.sqlite") if _IN_SITE_PACKAGES else (DATA_DIR / "reference.sqlite")
DEFAULT_RESULTS_DIR = (Path.cwd() / "mirage_results") if _IN_SITE_PACKAGES else (DATA_DIR / "results")
DEMO_FASTQ_PATH = DATA_DIR / "demo" / "HCT116_miRNA.fastq"
ENABLE_HCT116_DEMO = os.environ.get("MIRAGE_ENABLE_HCT116_DEMO") == "1"
MAX_BODY_BYTES = 32 * 1024 * 1024
MAX_BASELINE_RNA_BYTES = 64 * 1024 * 1024
MAX_UPLOAD_BYTES = int(os.environ.get("MIRAGE_MAX_UPLOAD_BYTES", str(8 * 1024 * 1024 * 1024)))
UPLOAD_CHUNK_BYTES = 1024 * 1024
DOWNLOAD_STREAM_CHUNK_BYTES = 256 * 1024
MAX_UPLOAD_HEADER_CHARS = 16_384
SUPPORTED_BASELINE_RNA_SUFFIXES = (".csv.gz", ".tsv.gz", ".txt.gz", ".csv", ".tsv", ".txt", ".gz")
STAGED_BASELINE_LOCK = threading.Lock()
STAGED_BASELINE_FILES: dict[str, tuple[Path, str, float]] = {}
SUPPORTED_UPLOAD_SUFFIXES = tuple(
    sorted(
        {
            ".csv",
            ".tsv",
            ".txt",
            ".fa",
            ".fasta",
            ".fna",
            ".fastq",
            ".fq",
            ".csv.gz",
            ".tsv.gz",
            ".txt.gz",
            ".fa.gz",
            ".fasta.gz",
            ".fna.gz",
            ".fastq.gz",
            ".fq.gz",
            ".zip",
        },
        key=len,
        reverse=True,
    )
)
MAX_CONCURRENT_ANALYSES = int(os.environ.get("MIRAGE_MAX_CONCURRENT_ANALYSES", "4"))
MAX_CONCURRENT_UPLOADS = int(os.environ.get("MIRAGE_MAX_CONCURRENT_UPLOADS", "8"))
MAX_HTTP_WORKER_THREADS = int(os.environ.get("MIRAGE_MAX_HTTP_THREADS", "32"))
HTTP_SOCKET_TIMEOUT_SEC = float(os.environ.get("MIRAGE_HTTP_SOCKET_TIMEOUT_SEC", "30.0"))
SYNC_QUEUE_TIMEOUT_SEC = float(os.environ.get("MIRAGE_SYNC_QUEUE_TIMEOUT_SEC", "30.0"))
ANALYSIS_SEMAPHORE = threading.BoundedSemaphore(MAX_CONCURRENT_ANALYSES)
UPLOAD_SEMAPHORE = threading.BoundedSemaphore(MAX_CONCURRENT_UPLOADS)

RESULT_TTL_HOURS = float(os.environ.get("MIRAGE_RESULT_TTL_HOURS", "72.0"))
MAX_RESULT_DIRS = int(os.environ.get("MIRAGE_MAX_RESULT_DIRS", "200"))
_LAST_RESULT_CLEANUP_TS = 0.0
_RESULT_CLEANUP_LOCK = threading.Lock()

# E-01 / E-02: Async job registry, bidirectional `jobType <-> endpoint` resolver, and cooperative worker pool
ASYNC_JOBS_LOCK = threading.Lock()
ASYNC_JOBS: dict[str, dict[str, Any]] = {}
MAX_ASYNC_JOB_RECORDS = 512
MAX_PENDING_ASYNC_JOBS = int(os.environ.get("MIRAGE_MAX_PENDING_ASYNC_JOBS", "64"))
_ASYNC_EXECUTOR: ProcessPoolExecutor | ThreadPoolExecutor | None = None
_ASYNC_COORDINATOR_POOL: ThreadPoolExecutor | None = None
_ASYNC_EXECUTOR_LOCK = threading.Lock()

ENDPOINT_ALIASES: dict[str, str] = {
    "/api/options/mirna": "/api/options/mirna-perturbation",
    "/api/options/mirna-amplification": "/api/options/mirna-perturbation",
    "/api/options/stoichiometry": "/api/options/stoichiometry-sensitivity",
    "/api/options/mediation-verify": "/api/options/mediation-verification",
}

JOB_TYPE_TO_ENDPOINT: dict[str, str] = {
    "analyze": "/api/analyze",
    "baseline": "/api/analyze",
    "step1_baseline": "/api/analyze",
    "mirna": "/api/options/mirna-perturbation",
    "mirna_perturbation": "/api/options/mirna-perturbation",
    "mirna_amplification": "/api/options/mirna-perturbation",
    "perturbation": "/api/options/mirna-perturbation",
    "dose_response": "/api/options/dose-response",
    "mimic_dose_response": "/api/options/dose-response",
    "reverse_mirage": "/api/options/reverse-mirage",
    "isomir": "/api/options/isomir",
    "stoichiometry": "/api/options/stoichiometry-sensitivity",
    "stoichiometry_sensitivity": "/api/options/stoichiometry-sensitivity",
    "mediation": "/api/options/mediation-verification",
    "mediation_verification": "/api/options/mediation-verification",
    "protocol_card": "/api/options/protocol-card",
    "diff_rewire": "/api/options/diff-rewire",
    **ENDPOINT_ALIASES,
}

VALID_ASYNC_ENDPOINTS: frozenset[str] = frozenset(
    {
        "/api/analyze",
        "/api/options/mirna-perturbation",
        "/api/options/mirna-amplification",
        "/api/options/dose-response",
        "/api/options/reverse-mirage",
        "/api/options/isomir",
        "/api/options/stoichiometry-sensitivity",
        "/api/options/mediation-verification",
        "/api/options/protocol-card",
        "/api/options/diff-rewire",
    }
)


def resolve_async_endpoint(req_obj: dict[str, Any]) -> str:
    """E-01: Resolve canonical endpoint from `endpoint` and/or `jobType` (never silently misrouting unknown jobTypes!)."""
    raw_ep = str(req_obj.get("endpoint") or "").strip()
    raw_jt = str(req_obj.get("jobType") or "").strip()
    if raw_ep:
        resolved = ENDPOINT_ALIASES.get(raw_ep, JOB_TYPE_TO_ENDPOINT.get(raw_ep, raw_ep))
        if resolved not in VALID_ASYNC_ENDPOINTS:
            raise ValueError(f"Unsupported async endpoint: {raw_ep}")
        return resolved
    if raw_jt:
        key_jt = raw_jt.lower().replace("-", "_")
        resolved = JOB_TYPE_TO_ENDPOINT.get(raw_jt) or JOB_TYPE_TO_ENDPOINT.get(key_jt)
        if resolved is None:
            raise ValueError(f"Unsupported async jobType: {raw_jt}")
        return resolved
    return "/api/analyze"

SECURITY_HEADERS = {
    "X-Content-Type-Options": "nosniff",
    "X-Frame-Options": "DENY",
    "Referrer-Policy": "same-origin",
    "Permissions-Policy": "camera=(), microphone=(), geolocation=(), payment=()",
    "Content-Security-Policy": (
        "default-src 'self'; "
        "script-src 'self'; "
        "style-src 'self'; "
        "img-src 'self' data:; "
        "connect-src 'self'; "
        "object-src 'none'; "
        "base-uri 'none'; "
        "frame-ancestors 'none'; "
        "form-action 'self'"
    ),
}


def db_path() -> Path:
    configured = os.environ.get("MIRAGE_DB")
    if configured:
        return Path(configured)
    cwd_db = Path.cwd() / "data" / "reference.sqlite"
    if cwd_db.exists():
        return cwd_db
    if DEFAULT_DB_PATH.exists():
        return DEFAULT_DB_PATH
    parent_db = BASE_DIR.parent / "data" / "reference.sqlite"
    if parent_db.exists():
        return parent_db
    xdg_data = os.environ.get("XDG_DATA_HOME")
    xdg_db = (Path(xdg_data) if xdg_data else (Path.home() / ".local" / "share")) / "mirage" / "reference.sqlite"
    if xdg_db.exists():
        return xdg_db
    return DEFAULT_DB_PATH


def results_dir() -> Path:
    configured = os.environ.get("MIRAGE_RESULTS")
    if configured:
        return Path(configured)
    if _IN_SITE_PACKAGES:
        cand = Path.cwd() / "mirage_results"
        if os.access(Path.cwd(), os.W_OK):
            return cand
        xdg_state = os.environ.get("XDG_STATE_HOME")
        base_state = Path(xdg_state) if xdg_state else (Path(tempfile.gettempdir()) / "mirage-state")
        return base_state / "results"
    return DEFAULT_RESULTS_DIR


def upload_temp_dir() -> Path:
    configured = os.environ.get("MIRAGE_UPLOAD_TMP")
    return Path(configured) if configured else Path(tempfile.gettempdir()) / "mirage-uploads"


def cleanup_stale_result_dirs(*, force: bool = False) -> int:
    """E-06: Prune stale `data/results/<jobId>` directories beyond TTL or `MAX_RESULT_DIRS`."""
    global _LAST_RESULT_CLEANUP_TS
    now_m = time.monotonic()
    if not force and (now_m - _LAST_RESULT_CLEANUP_TS) < 300.0:
        return 0
    with _RESULT_CLEANUP_LOCK:
        if not force and (now_m - _LAST_RESULT_CLEANUP_TS) < 300.0:
            return 0
        _LAST_RESULT_CLEANUP_TS = now_m
        r_root = results_dir()
        if not r_root.is_dir():
            return 0
        cutoff_epoch = time.time() - max(1.0, RESULT_TTL_HOURS) * 3600.0
        entries: list[tuple[float, Path]] = []
        for child in r_root.iterdir():
            if not child.is_dir():
                continue
            try:
                entries.append((child.stat().st_mtime, child))
            except OSError:
                continue
        entries.sort(key=lambda item: item[0])
        removed = 0
        excess = max(0, len(entries) - MAX_RESULT_DIRS)
        for idx_e, (mtime_e, path_e) in enumerate(entries):
            if mtime_e < cutoff_epoch or idx_e < excess:
                shutil.rmtree(path_e, ignore_errors=True)
                removed += 1
        return removed


def _dispatch_sync_endpoint(
    endpoint: str,
    payload: dict[str, Any],
    db_p: Path,
    res_p: Path,
    *,
    transient_baseline_path: Path | None = None,
    transient_baseline_label: str | None = None,
    transient_observed_path: Path | None = None,
    transient_observed_label: str | None = None,
    acquire_semaphore: bool = False,
    cancel_flag_path: Path | None = None,
) -> dict[str, Any]:
    """Worker-picklable dispatcher used by both sync HTTP handlers and async worker pool (`P3-03`, `E-01`, `B-04`)."""
    endpoint = ENDPOINT_ALIASES.get(endpoint, endpoint)
    sem_acquired = False
    if acquire_semaphore:
        sem_acquired = ANALYSIS_SEMAPHORE.acquire(timeout=max(60.0, SYNC_QUEUE_TIMEOUT_SEC * 4.0))
        if not sem_acquired:
            raise ValueError("Server worker queue is full. Please retry shortly.")
    if cancel_flag_path is not None:
        set_current_process_cancel_flag_path(cancel_flag_path)
    try:
        if endpoint == "/api/analyze":
            return run_analysis(
                db_p,
                payload,
                res_p,
                transient_baseline_path=transient_baseline_path,
                transient_baseline_label=transient_baseline_label,
            )
        if endpoint in {"/api/options/mirna-perturbation", "/api/options/mirna-amplification"}:
            return run_option_mirna_perturbation(db_p, payload, res_p)
        if endpoint == "/api/options/dose-response":
            return run_option_mimic_dose_response(db_p, payload, res_p)
        if endpoint == "/api/options/reverse-mirage":
            return run_option_reverse_mirage(
                db_p,
                payload,
                res_p,
                transient_observed_path=transient_observed_path,
                transient_observed_label=transient_observed_label,
            )
        if endpoint == "/api/options/isomir":
            return run_option_isomir(db_p, payload, res_p)
        if endpoint == "/api/options/stoichiometry-sensitivity":
            return run_option_stoichiometry_sensitivity(db_p, payload, res_p)
        if endpoint == "/api/options/mediation-verification":
            return run_option_mediation_verification(db_p, payload, res_p)
        if endpoint == "/api/options/protocol-card":
            return _run_protocol_card_endpoint(db_p, payload, res_p)
        if endpoint == "/api/options/diff-rewire":
            return _run_diff_rewire_endpoint(db_p, payload)
        raise ValueError(f"Unsupported job endpoint: {endpoint}")
    finally:
        if cancel_flag_path is not None:
            set_current_process_cancel_flag_path(None)
        if transient_baseline_path is not None:
            transient_baseline_path.unlink(missing_ok=True)
        if transient_observed_path is not None:
            transient_observed_path.unlink(missing_ok=True)
        if sem_acquired:
            ANALYSIS_SEMAPHORE.release()


def _run_protocol_card_endpoint(db_p: Path, payload: dict[str, Any], res_p: Path) -> dict[str, Any]:
    """Generate a sequence-grounded Wet-Lab Prospective Protocol Card (`P4-03`) from perturbation/dose/mediation state."""
    mirna = str(payload.get("mirna") or "hsa-miR-155-5p").strip()
    target_gene = str(payload.get("targetGene") or payload.get("gene") or "").strip().upper()
    dose_cal = payload.get("doseCalibration") if isinstance(payload.get("doseCalibration"), dict) else None
    pert_row = payload.get("perturbationRow") if isinstance(payload.get("perturbationRow"), dict) else None
    paralog_members: list[str] = list(payload.get("paralogMembers") or [])
    mw: dict[str, float] = {}
    guide_seq = str(payload.get("guideSequence") or "").strip()
    site_records: list[dict[str, Any]] = list(payload.get("siteRecords") or [])
    job_id = str(payload.get("jobId") or "").strip()
    if job_id:
        validate_job_id(job_id)
        st = load_analysis_state(res_p, job_id)
        mw = {str(k): float(v) for k, v in (st.get("mirnaWeights") or {}).items() if float(v) > 0.0}
    endo_seed7_set: set[str] | None = None
    flank_seq = str(payload.get("flankingUtrSequence") or "").strip() or None
    if db_p.exists():
        fp_pc = get_fast_db_file_fingerprint(db_p)
        with contextlib.closing(sqlite3.connect(f"file:{db_p}?mode=ro", uri=True)) as conn:
            seq_map_all = get_cached_mirna_sequences_by_canonical(conn, f"fp:{fp_pc}" if fp_pc else None)
            if not guide_seq and mirna in seq_map_all:
                guide_seq = seq_map_all[mirna]
            seed_cache_key = f"fp:{fp_pc}" if fp_pc else f"n:{len(seq_map_all)}"
            with _ENDO_SEED7_CACHE_LOCK:
                cached_s7 = _ENDO_SEED7_BY_FP_CACHE.get(seed_cache_key)
                if cached_s7 is None:
                    cached_s7 = {sq[1:8] for sq in seq_map_all.values() if len(sq) >= 8}
                    _ENDO_SEED7_BY_FP_CACHE[seed_cache_key] = cached_s7
            endo_seed7_set = cached_s7
            fams = [
                str(r[0])
                for r in conn.execute(
                    "SELECT targetscan_family FROM targetscan_family_member WHERE canonical_name = ?",
                    (mirna,),
                ).fetchall()
            ]
            if fams and not paralog_members:
                paralog_members = sorted(
                    str(r[0])
                    for r in conn.execute(
                        f"SELECT DISTINCT canonical_name FROM targetscan_family_member WHERE targetscan_family IN ({','.join('?' * len(fams))})",
                        tuple(fams),
                    ).fetchall()
                )
            tables = {str(r[0]) for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
            if not target_gene and fams and "target_prediction" in tables:
                t_row = conn.execute(
                    f"SELECT gene_symbol FROM target_prediction WHERE targetscan_family IN ({','.join('?' * len(fams))}) ORDER BY weighted_context_score ASC, gene_symbol ASC LIMIT 1",
                    tuple(fams),
                ).fetchone()
                if t_row and t_row[0]:
                    target_gene = str(t_row[0])
            if target_gene and not site_records:
                if "target_guide_binding_site" in tables:
                    for sr in conn.execute(
                        "SELECT transcript_id, utr_start, utr_end, site_type, context_score, predicted_ln_kd "
                        "FROM target_guide_binding_site WHERE canonical_name = ? AND gene_symbol = ? ORDER BY utr_start ASC LIMIT 8",
                        (mirna, target_gene),
                    ).fetchall():
                        site_records.append(
                            {
                                "transcript_id": str(sr[0] or ""),
                                "utr_start": int(sr[1] or 0),
                                "utr_end": int(sr[2] or 0),
                                "site_type": str(sr[3] or "8mer"),
                                "context_score": float(sr[4]) if sr[4] is not None else None,
                                "predicted_ln_kd": float(sr[5]) if sr[5] is not None else None,
                            }
                        )
                if not site_records and fams and "target_binding_site" in tables:
                    for sr in conn.execute(
                        f"SELECT transcript_id, utr_start, utr_end, site_type, context_score, predicted_ln_kd "
                        f"FROM target_binding_site WHERE targetscan_family IN ({','.join('?' * len(fams))}) AND gene_symbol = ? ORDER BY utr_start ASC LIMIT 8",
                        (*fams, target_gene),
                    ).fetchall():
                        site_records.append(
                            {
                                "transcript_id": str(sr[0] or ""),
                                "utr_start": int(sr[1] or 0),
                                "utr_end": int(sr[2] or 0),
                                "site_type": str(sr[3] or "8mer"),
                                "context_score": float(sr[4]) if sr[4] is not None else None,
                                "predicted_ln_kd": float(sr[5]) if sr[5] is not None else None,
                            }
                        )
    if not target_gene:
        target_gene = "PRIMARY_TARGET"
    if not flank_seq and target_gene and target_gene != "PRIMARY_TARGET":
        from mirage_core.atlas_sidecar import get_biophysical_sidecar_atlas

        flank_seq = (getattr(get_biophysical_sidecar_atlas(), "gene_utr_sequences", None) or {}).get(target_gene.upper())
    card = build_wetlab_protocol_card(
        perturbed_mirna=mirna,
        target_gene=target_gene,
        perturbation_row=pert_row,
        mirna_weights=mw,
        sibling_family_members=paralog_members,
        dose_result=dose_cal,
        guide_sequence=guide_seq or None,
        site_records=site_records or None,
        endogenous_human_seeds=endo_seed7_set,
        flanking_utr_sequence=flank_seq,
    )
    return {"status": "completed", "option": "protocol_card", "protocolCard": card}


def _run_diff_rewire_endpoint(db_p: Path, payload: dict[str, Any]) -> dict[str, Any]:
    """Execute zero-tempdir $2^3=8$ Shapley Cell-Context Rewiring & return CSP-clean SVG (`G-22`)."""
    from mirage_core.sc_rewiring import compare_cell_states, render_cell_state_rewiring_svg
    from mirage_core.sdk import resolve_lineage_mirna_profile

    state_a_name = str(payload.get("stateAName") or "Epithelial_Low_Sponge").strip()
    state_b_name = str(payload.get("stateBName") or "Mesenchymal_High_Sponge").strip()
    mirna = str(payload.get("mirna") or "hsa-miR-155-5p").strip()
    effect = str(payload.get("effect") or "mimic_35pct").strip()
    tissue_a = str(payload.get("tissueA") or payload.get("tissue") or "HeLa").strip()
    tissue_b = str(payload.get("tissueB") or payload.get("tissue") or "HEK293T").strip()
    condition = str(payload.get("condition") or "normal").strip()

    rna_a = payload.get("rnaStateA")
    rna_b = payload.get("rnaStateB")
    mir_a = payload.get("mirnaStateA")
    mir_b = payload.get("mirnaStateB")
    if not isinstance(rna_a, dict) or not rna_a:
        rna_a = {
            "AGO2": 165.0, "AGO1": 95.0, "TNRC6A": 70.0,
            "SOCS1": 140.0, "CEBPB": 180.0, "BACH1": 90.0, "HMGA2": 45.0,
            "IGF2BP1": 40.0, "ZEB1": 25.0, "ZEB2": 20.0, "DICER1": 80.0, "GAPDH": 999050.0,
        }
    if not isinstance(rna_b, dict) or not rna_b:
        rna_b = {
            "AGO2": 48.0, "AGO1": 30.0, "TNRC6A": 25.0,
            "SOCS1": 140.0, "CEBPB": 180.0, "BACH1": 90.0, "HMGA2": 1800.0,
            "IGF2BP1": 1600.0, "ZEB1": 950.0, "ZEB2": 900.0, "DICER1": 80.0, "GAPDH": 994157.0,
        }
    if not mir_a:
        mir_a = resolve_lineage_mirna_profile("HeLa")
    if not mir_b:
        mir_b = resolve_lineage_mirna_profile("HEK293T")

    res = compare_cell_states(
        db_p,
        state_a_name=state_a_name,
        state_b_name=state_b_name,
        rna_state_a=rna_a,
        rna_state_b=rna_b,
        mirna_state_a=mir_a,
        mirna_state_b=mir_b,
        perturbed_mirna=mirna,
        effect=effect,
        tissue=tissue_a,
        condition=condition,
        tissue_a=tissue_a,
        tissue_b=tissue_b,
        preset=str(payload.get("presetProfile") or DEFAULT_CANONICAL_PRESET_ID).strip(),
        tf_cascade_mode=str(payload.get("tfCascadeMode") or "auto").strip(),
    )
    svg_str = render_cell_state_rewiring_svg(res)
    return {**res, "status": "completed", "option": "diff_rewire", "shapleySvg": svg_str}


def _init_async_spawn_worker(base_dir_str: str) -> None:
    """Configure single-thread BLAS/OpenMP inside spawned async workers (`P2-5`, Reviewer C)."""
    for env_k in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(env_k, "1")
    if base_dir_str and base_dir_str not in sys.path:
        sys.path.insert(0, base_dir_str)


def _ping_async_spawn_worker() -> int:
    return os.getpid()


def _get_async_executor() -> ProcessPoolExecutor | ThreadPoolExecutor:
    global _ASYNC_EXECUTOR
    if _ASYNC_EXECUTOR is not None:
        return _ASYNC_EXECUTOR
    with _ASYNC_EXECUTOR_LOCK:
        if _ASYNC_EXECUTOR is None:
            import atexit
            import multiprocessing as _mp

            mode = os.environ.get("MIRAGE_ASYNC_EXECUTOR", "thread").strip().lower()
            if mode in {"process", "spawn"}:
                try:
                    ctx = _mp.get_context("spawn")
                    cand_exec = ProcessPoolExecutor(
                        max_workers=MAX_CONCURRENT_ANALYSES,
                        mp_context=ctx,
                        initializer=_init_async_spawn_worker,
                        initargs=(str(BASE_DIR),),
                    )
                    # Probe actual worker spawn inside lock so restricted sandboxes degrade gracefully to threads
                    cand_exec.submit(_ping_async_spawn_worker).result(timeout=5.0)
                    _ASYNC_EXECUTOR = cand_exec
                    atexit.register(lambda ex=cand_exec: ex.shutdown(wait=False, cancel_futures=True))
                except Exception:  # pragma: no cover - restricted sandbox fallback
                    _ASYNC_EXECUTOR = ThreadPoolExecutor(max_workers=MAX_CONCURRENT_ANALYSES)
            else:
                _ASYNC_EXECUTOR = ThreadPoolExecutor(max_workers=MAX_CONCURRENT_ANALYSES)
        return _ASYNC_EXECUTOR


def _get_async_coordinator_pool() -> ThreadPoolExecutor:
    global _ASYNC_COORDINATOR_POOL
    if _ASYNC_COORDINATOR_POOL is not None:
        return _ASYNC_COORDINATOR_POOL
    with _ASYNC_EXECUTOR_LOCK:
        if _ASYNC_COORDINATOR_POOL is None:
            _ASYNC_COORDINATOR_POOL = ThreadPoolExecutor(max_workers=max(8, MAX_CONCURRENT_ANALYSES * 2))
        return _ASYNC_COORDINATOR_POOL


class RequestEntityTooLarge(ValueError):
    pass


def json_bytes(payload: dict, status: int = 200) -> tuple[int, bytes, str]:
    return status, json.dumps(payload, ensure_ascii=False).encode("utf-8"), "application/json; charset=utf-8"


class MiRAGEHandler(BaseHTTPRequestHandler):
    server_version = "MiRAGEHTTP"
    sys_version = ""
    timeout = HTTP_SOCKET_TIMEOUT_SEC

    def setup(self) -> None:
        if not hasattr(self.request, "settimeout"):
            self.timeout = None
        super().setup()

    def _allowed_hostnames(self) -> set[str]:
        allowed = {"127.0.0.1", "localhost", "::1", "[::1]", "testserver"}
        srv_addr = getattr(self.server, "server_address", None)
        if isinstance(srv_addr, tuple) and srv_addr:
            bound_host = str(srv_addr[0]).strip().lower()
            if bound_host and bound_host not in {"0.0.0.0", "::", "[::]", ""}:
                allowed.add(bound_host)
        srv_name = str(getattr(self.server, "server_name", "") or "").strip().lower()
        if srv_name and srv_name not in {"0.0.0.0", "::", "[::]"}:
            allowed.add(srv_name)
        extra_env = os.environ.get("MIRAGE_ALLOWED_HOSTS", "")
        for tok in extra_env.split(","):
            if tok.strip():
                allowed.add(tok.strip().lower())
        return allowed

    @staticmethod
    def _extract_host_only(host_header: str) -> str:
        h = host_header.strip().lower()
        if not h:
            return ""
        if h.startswith("["):
            end_b = h.find("]")
            return h[: end_b + 1] if end_b != -1 else h
        return h.split(":", 1)[0]

    def _verify_request_host_and_origin(self, *, is_mutating: bool) -> bool:
        """G-19: Guard localhost HTTP server against DNS-rebinding & cross-origin browser CSRF."""
        allowed = self._allowed_hostnames()
        if "*" in allowed:
            return True
        raw_host = self.headers.get("Host", "").strip()
        if raw_host:
            host_only = self._extract_host_only(raw_host)
            if host_only and host_only not in allowed:
                self.respond_json(
                    {"error": "Forbidden Host header (DNS-rebinding protection)."},
                    status=HTTPStatus.FORBIDDEN,
                )
                return False
        if is_mutating:
            sec_site = self.headers.get("Sec-Fetch-Site", "").strip().lower()
            if sec_site == "cross-site":
                self.respond_json(
                    {"error": "Cross-site state-mutating request rejected (CSRF protection)."},
                    status=HTTPStatus.FORBIDDEN,
                )
                return False
            origin = self.headers.get("Origin", "").strip()
            if origin:
                if origin.lower() == "null":
                    if os.environ.get("MIRAGE_ALLOW_NULL_ORIGIN") != "1":
                        self.respond_json(
                            {"error": "Null-origin state-mutating request rejected (CSRF protection)."},
                            status=HTTPStatus.FORBIDDEN,
                        )
                        return False
                else:
                    parsed_o = urlparse(origin)
                    o_host = self._extract_host_only(parsed_o.netloc)
                    if not o_host or o_host not in allowed:
                        self.respond_json(
                            {"error": "Cross-origin state-mutating request rejected (CSRF protection)."},
                            status=HTTPStatus.FORBIDDEN,
                        )
                        return False
        return True

    def log_message(self, format: str, *args) -> None:  # noqa: A002
        if os.environ.get("MIRAGE_QUIET") == "1":
            return
        super().log_message(format, *args)

    def end_headers(self) -> None:
        self.send_security_headers()
        super().end_headers()

    def do_GET(self) -> None:  # noqa: N802
        if not self._verify_request_host_and_origin(is_mutating=False):
            return
        parsed = urlparse(self.path)
        path = parsed.path
        if path == "/api/health":
            self.respond_json({"status": "ok", "dbReady": db_path().exists(), "modelVersion": MODEL_VERSION})
            return
        if path == "/api/config":
            self.respond_json(self.get_config())
            return
        if path == "/api/showcases":
            self.respond_json({"showcases": SIGNATURE_DISCOVERY_SHOWCASES, "modelVersion": MODEL_VERSION})
            return
        if path.startswith("/api/jobs/"):
            self.serve_async_job_status(path)
            return
        if path.startswith("/api/results/"):
            self.serve_result(path)
            return
        self.serve_static(path)

    def do_POST(self) -> None:  # noqa: N802
        if not self._verify_request_host_and_origin(is_mutating=True):
            return
        parsed = urlparse(self.path)
        raw_ct = self.headers.get("Content-Type", "").split(";", 1)[0].strip().lower()
        if parsed.path in {"/api/stage-baseline-rna", "/api/analyze-upload"}:
            if raw_ct and raw_ct != "application/octet-stream":
                self.respond_json(
                    {"error": "Binary upload Content-Type must be application/octet-stream."},
                    status=HTTPStatus.BAD_REQUEST,
                )
                return
        elif raw_ct != "application/json":
            self.respond_json(
                {"error": "Request Content-Type must be application/json."},
                status=HTTPStatus.BAD_REQUEST,
            )
            return
        cleanup_stale_result_dirs()
        if parsed.path == "/api/jobs/submit":
            self.submit_async_job()
            return
        sync_route = ENDPOINT_ALIASES.get(parsed.path, parsed.path)
        if sync_route not in {
            "/api/analyze",
            "/api/analyze-upload",
            "/api/stage-baseline-rna",
            "/api/options/mirna-perturbation",
            "/api/options/mirna-amplification",
            "/api/options/dose-response",
            "/api/options/reverse-mirage",
            "/api/options/isomir",
            "/api/options/stoichiometry-sensitivity",
            "/api/options/mediation-verification",
            "/api/options/protocol-card",
            "/api/options/diff-rewire",
        }:
            self.respond_json({"error": "Not found"}, status=HTTPStatus.NOT_FOUND)
            return

        # G-19: Read/stream request bodies BEFORE acquiring `ANALYSIS_SEMAPHORE` so Slowloris uploads never starve solver slots!
        if parsed.path == "/api/stage-baseline-rna":
            up_ok = UPLOAD_SEMAPHORE.acquire(timeout=SYNC_QUEUE_TIMEOUT_SEC)
            if not up_ok:
                self.respond_json({"error": "Upload queue is full. Please retry shortly."}, status=HTTPStatus.TOO_MANY_REQUESTS)
                return
            try:
                result = self.stage_baseline_rna()
            except RequestEntityTooLarge as exc:
                self.respond_json({"error": str(exc)}, status=HTTPStatus.REQUEST_ENTITY_TOO_LARGE)
                return
            except ValueError as exc:
                self.respond_json({"error": str(exc)}, status=HTTPStatus.BAD_REQUEST)
                return
            except Exception as exc:  # pragma: no cover
                self.log_error("Unhandled upload error: %s", exc)
                self.respond_json({"error": "Internal server error."}, status=HTTPStatus.INTERNAL_SERVER_ERROR)
                return
            finally:
                UPLOAD_SEMAPHORE.release()
            self.respond_json(result)
            return

        payload: dict[str, Any] | None = None
        if parsed.path != "/api/analyze-upload":
            try:
                payload = self.read_json_body()
            except RequestEntityTooLarge as exc:
                self.respond_json({"error": str(exc)}, status=HTTPStatus.REQUEST_ENTITY_TOO_LARGE)
                return
            except ValueError as exc:
                self.respond_json({"error": str(exc)}, status=HTTPStatus.BAD_REQUEST)
                return

        if parsed.path == "/api/analyze-upload":
            try:
                result = self.run_uploaded_analysis(acquire_analysis_semaphore=True)
            except RequestEntityTooLarge as exc:
                self.respond_json({"error": str(exc)}, status=HTTPStatus.REQUEST_ENTITY_TOO_LARGE)
                return
            except RuntimeError as exc:
                if "queue is full" in str(exc):
                    self.respond_json({"error": str(exc)}, status=HTTPStatus.TOO_MANY_REQUESTS)
                    return
                self.log_error("Unhandled upload runtime error: %s", exc)
                self.respond_json({"error": "Internal server error."}, status=HTTPStatus.INTERNAL_SERVER_ERROR)
                return
            except ValueError as exc:
                self.respond_json({"error": str(exc)}, status=HTTPStatus.BAD_REQUEST)
                return
            except Exception as exc:  # pragma: no cover
                self.log_error("Unhandled request error: %s", exc)
                self.respond_json({"error": "Internal server error."}, status=HTTPStatus.INTERNAL_SERVER_ERROR)
                return
            self.respond_json(result)
            return

        assert payload is not None
        acquired = ANALYSIS_SEMAPHORE.acquire(timeout=SYNC_QUEUE_TIMEOUT_SEC)
        if not acquired:
            self.respond_json(
                {"error": "Server worker queue is full. Use /api/jobs/submit or retry shortly."},
                status=HTTPStatus.TOO_MANY_REQUESTS,
            )
            return
        try:
            try:
                if parsed.path == "/api/analyze":
                    staged_path, staged_label = self.pop_staged_baseline(payload.get("baselineRnaToken"))
                    try:
                        result = run_analysis(
                            db_path(),
                            payload,
                            results_dir(),
                            transient_baseline_path=staged_path,
                            transient_baseline_label=staged_label,
                        )
                    finally:
                        if staged_path is not None:
                            staged_path.unlink(missing_ok=True)
                elif parsed.path == "/api/options/reverse-mirage":
                    staged_obs, staged_obs_label = self.pop_staged_baseline(payload.get("observedRnaToken"))
                    try:
                        result = run_option_reverse_mirage(
                            db_path(),
                            payload,
                            results_dir(),
                            transient_observed_path=staged_obs,
                            transient_observed_label=staged_obs_label,
                        )
                    finally:
                        if staged_obs is not None:
                            staged_obs.unlink(missing_ok=True)
                else:
                    result = _dispatch_sync_endpoint(sync_route, payload, db_path(), results_dir())
            except RequestEntityTooLarge as exc:
                self.respond_json({"error": str(exc)}, status=HTTPStatus.REQUEST_ENTITY_TOO_LARGE)
                return
            except ValueError as exc:
                self.respond_json({"error": str(exc)}, status=HTTPStatus.BAD_REQUEST)
                return
            except Exception as exc:  # pragma: no cover - keep unexpected internals off the wire
                self.log_error("Unhandled request error: %s", exc)
                self.respond_json({"error": "Internal server error."}, status=HTTPStatus.INTERNAL_SERVER_ERROR)
                return
        finally:
            ANALYSIS_SEMAPHORE.release()
        self.respond_json(result)

    def submit_async_job(self) -> None:
        """E-01 / E-02: Non-blocking job submission (`202 Accepted`) with unified semaphore & cooperative cancellation."""
        try:
            req_obj = self.read_json_body()
            endpoint = resolve_async_endpoint(req_obj)
            payload = req_obj.get("payload")
            if not isinstance(payload, dict):
                raise ValueError("payload must be a JSON object.")
        except RequestEntityTooLarge as exc:
            self.respond_json({"error": str(exc)}, status=HTTPStatus.REQUEST_ENTITY_TOO_LARGE)
            return
        except ValueError as exc:
            self.respond_json({"error": str(exc)}, status=HTTPStatus.BAD_REQUEST)
            return

        with ASYNC_JOBS_LOCK:
            pending_cnt = sum(1 for v in ASYNC_JOBS.values() if not v["future"].done())
            if pending_cnt >= MAX_PENDING_ASYNC_JOBS:
                self.respond_json(
                    {"error": "Async worker queue is full. Please wait for running jobs to finish."},
                    status=HTTPStatus.TOO_MANY_REQUESTS,
                )
                return

        staged_baseline_path: Path | None = None
        staged_baseline_label: str | None = None
        staged_observed_path: Path | None = None
        staged_observed_label: str | None = None
        try:
            payload = dict(payload)
            if endpoint == "/api/analyze" and payload.get("baselineRnaToken"):
                staged_baseline_path, staged_baseline_label = self.pop_staged_baseline(payload.get("baselineRnaToken"))
            elif endpoint == "/api/options/reverse-mirage" and payload.get("observedRnaToken"):
                staged_observed_path, staged_observed_label = self.pop_staged_baseline(payload.get("observedRnaToken"))
        except ValueError as exc:
            if staged_baseline_path is not None:
                staged_baseline_path.unlink(missing_ok=True)
            if staged_observed_path is not None:
                staged_observed_path.unlink(missing_ok=True)
            self.respond_json({"error": str(exc)}, status=HTTPStatus.BAD_REQUEST)
            return

        async_id = uuid.uuid4().hex
        created_at = time.monotonic()
        db_p = db_path()
        res_p = results_dir()
        res_p.mkdir(parents=True, exist_ok=True)
        cancel_ev = threading.Event()
        cancel_flag_dir = res_p / ".cancel_flags"
        cancel_flag_dir.mkdir(parents=True, exist_ok=True)
        cancel_flag_path = cancel_flag_dir / f"{async_id}.cancel"
        job_rec: dict[str, Any] = {
            "asyncJobId": async_id,
            "endpoint": endpoint,
            "createdAt": created_at,
            "started": False,
            "cancelRequested": False,
            "cancelledBeforeStart": False,
            "cancelEvent": cancel_ev,
            "cancelFlagPath": cancel_flag_path,
            "future": None,
        }

        def _run_managed_async_task() -> dict[str, Any]:
            if cancel_ev.is_set():
                if staged_baseline_path is not None:
                    staged_baseline_path.unlink(missing_ok=True)
                if staged_observed_path is not None:
                    staged_observed_path.unlink(missing_ok=True)
                job_rec["cancelledBeforeStart"] = True
                raise JobCancelledError("Cancelled before execution.")
            # Acquire parent-side `ANALYSIS_SEMAPHORE` uniformly for BOTH thread and process executors!
            sem_ok = False
            deadline_s = time.monotonic() + max(120.0, SYNC_QUEUE_TIMEOUT_SEC * 6.0)
            while time.monotonic() < deadline_s:
                if cancel_ev.is_set():
                    if staged_baseline_path is not None:
                        staged_baseline_path.unlink(missing_ok=True)
                    if staged_observed_path is not None:
                        staged_observed_path.unlink(missing_ok=True)
                    job_rec["cancelledBeforeStart"] = True
                    raise JobCancelledError("Cancelled while queued.")
                if ANALYSIS_SEMAPHORE.acquire(timeout=0.10):
                    sem_ok = True
                    break
            if not sem_ok:
                if staged_baseline_path is not None:
                    staged_baseline_path.unlink(missing_ok=True)
                if staged_observed_path is not None:
                    staged_observed_path.unlink(missing_ok=True)
                raise ValueError("Server worker queue timed out while waiting for a slot.")
            try:
                if cancel_ev.is_set():
                    if staged_baseline_path is not None:
                        staged_baseline_path.unlink(missing_ok=True)
                    if staged_observed_path is not None:
                        staged_observed_path.unlink(missing_ok=True)
                    job_rec["cancelledBeforeStart"] = True
                    raise JobCancelledError("Cancelled before worker start.")
                job_rec["started"] = True
                worker_exec = _get_async_executor()
                if isinstance(worker_exec, ProcessPoolExecutor):
                    inner_fut = worker_exec.submit(
                        _dispatch_sync_endpoint,
                        endpoint,
                        payload,
                        db_p,
                        res_p,
                        transient_baseline_path=staged_baseline_path,
                        transient_baseline_label=staged_baseline_label,
                        transient_observed_path=staged_observed_path,
                        transient_observed_label=staged_observed_label,
                        acquire_semaphore=False,
                        cancel_flag_path=cancel_flag_path,
                    )
                    out = inner_fut.result()
                else:
                    set_current_thread_cancel_event(cancel_ev)
                    try:
                        out = _dispatch_sync_endpoint(
                            endpoint,
                            payload,
                            db_p,
                            res_p,
                            transient_baseline_path=staged_baseline_path,
                            transient_baseline_label=staged_baseline_label,
                            transient_observed_path=staged_observed_path,
                            transient_observed_label=staged_observed_label,
                            acquire_semaphore=False,
                            cancel_flag_path=cancel_flag_path,
                        )
                    finally:
                        set_current_thread_cancel_event(None)
                # If cancellation arrived during execution of `/api/analyze`, clean up newly created orphan job dir
                if cancel_ev.is_set() or cancel_flag_path.exists():
                    if endpoint == "/api/analyze" and isinstance(out, dict) and out.get("jobId"):
                        shutil.rmtree(res_p / str(out["jobId"]), ignore_errors=True)
                    raise JobCancelledError("Cancelled during execution.")
                return out
            finally:
                cancel_flag_path.unlink(missing_ok=True)
                ANALYSIS_SEMAPHORE.release()

        fut = _get_async_coordinator_pool().submit(_run_managed_async_task)
        job_rec["future"] = fut

        with ASYNC_JOBS_LOCK:
            if len(ASYNC_JOBS) >= MAX_ASYNC_JOB_RECORDS:
                done_keys = [k for k, v in ASYNC_JOBS.items() if v["future"].done()]
                if done_keys:
                    ASYNC_JOBS.pop(done_keys[0], None)
            ASYNC_JOBS[async_id] = job_rec
        self.respond_json(
            {
                "asyncJobId": async_id,
                "endpoint": endpoint,
                "status": "queued",
                "pollUrl": f"/api/jobs/{async_id}",
                "cancelUrl": f"/api/jobs/{async_id}",
            },
            status=HTTPStatus.ACCEPTED,
        )

    def do_DELETE(self) -> None:  # noqa: N802
        if not self._verify_request_host_and_origin(is_mutating=True):
            return
        parsed = urlparse(self.path)
        parts = [unquote(p) for p in parsed.path.split("/") if p]
        if len(parts) != 3 or parts[0] != "api" or parts[1] != "jobs":
            self.respond_json({"error": "Not found"}, status=HTTPStatus.NOT_FOUND)
            return
        async_id = parts[2]
        with ASYNC_JOBS_LOCK:
            rec = ASYNC_JOBS.get(async_id)
            if rec is None:
                self.respond_json({"error": "Async job not found"}, status=HTTPStatus.NOT_FOUND)
                return
            rec["cancelRequested"] = True
            rec["cancelEvent"].set()
            flag_p = rec.get("cancelFlagPath")
            if isinstance(flag_p, Path):
                try:
                    flag_p.parent.mkdir(parents=True, exist_ok=True)
                    flag_p.write_bytes(b"1")
                except OSError:
                    pass
            fut = rec["future"]
            cancelled_before_start = bool(fut.cancel()) or (not bool(rec.get("started")) and fut.done())
            if cancelled_before_start:
                rec["cancelledBeforeStart"] = True
            is_still_running = bool(rec.get("started") and not fut.done())
        if is_still_running:
            self.respond_json(
                {
                    "asyncJobId": async_id,
                    "status": "cancelling",
                    "cancelledBeforeStart": False,
                },
                status=HTTPStatus.ACCEPTED,
            )
            return
        self.respond_json(
            {
                "asyncJobId": async_id,
                "status": "cancelled",
                "cancelledBeforeStart": bool(rec.get("cancelledBeforeStart") or not rec.get("started")),
            }
        )

    def serve_async_job_status(self, path: str) -> None:
        parts = [unquote(p) for p in path.split("/") if p]
        if len(parts) != 3:
            self.respond_json({"error": "Invalid job status path"}, status=HTTPStatus.NOT_FOUND)
            return
        async_id = parts[2]
        with ASYNC_JOBS_LOCK:
            rec = ASYNC_JOBS.get(async_id)
        if rec is None:
            self.respond_json({"error": "Async job not found"}, status=HTTPStatus.NOT_FOUND)
            return
        fut = rec["future"]
        elapsed = round(time.monotonic() - float(rec["createdAt"]), 3)
        cancel_req = bool(rec.get("cancelRequested") or fut.cancelled())
        if not fut.done():
            st_live = "cancelling" if cancel_req else ("running" if bool(rec.get("started")) else "queued")
            self.respond_json(
                {
                    "asyncJobId": async_id,
                    "endpoint": rec["endpoint"],
                    "status": st_live,
                    "elapsedSeconds": elapsed,
                }
            )
            return
        if cancel_req:
            self.respond_json(
                {
                    "asyncJobId": async_id,
                    "endpoint": rec["endpoint"],
                    "status": "cancelled",
                    "cancelledBeforeStart": bool(rec.get("cancelledBeforeStart")),
                    "elapsedSeconds": elapsed,
                }
            )
            return
        try:
            out_res = fut.result()
            self.respond_json(
                {
                    "asyncJobId": async_id,
                    "endpoint": rec["endpoint"],
                    "status": "completed",
                    "elapsedSeconds": elapsed,
                    "result": out_res,
                }
            )
        except JobCancelledError:
            self.respond_json(
                {
                    "asyncJobId": async_id,
                    "endpoint": rec["endpoint"],
                    "status": "cancelled",
                    "cancelledBeforeStart": bool(rec.get("cancelledBeforeStart")),
                    "elapsedSeconds": elapsed,
                }
            )
        except ValueError as exc:
            self.respond_json(
                {
                    "asyncJobId": async_id,
                    "endpoint": rec["endpoint"],
                    "status": "failed",
                    "elapsedSeconds": elapsed,
                    "error": str(exc),
                },
                status=HTTPStatus.BAD_REQUEST,
            )
        except Exception as exc:  # pragma: no cover
            self.log_error("Async worker error: %s", exc)
            self.respond_json(
                {
                    "asyncJobId": async_id,
                    "endpoint": rec["endpoint"],
                    "status": "failed",
                    "elapsedSeconds": elapsed,
                    "error": "Internal worker error.",
                },
                status=HTTPStatus.INTERNAL_SERVER_ERROR,
            )

    def cleanup_expired_staged_baselines(self) -> None:
        now = time.monotonic()
        expired: list[Path] = []
        with STAGED_BASELINE_LOCK:
            for token, (path, _label, created) in list(STAGED_BASELINE_FILES.items()):
                if now - created > 600.0:
                    STAGED_BASELINE_FILES.pop(token, None)
                    expired.append(path)
        for path in expired:
            path.unlink(missing_ok=True)

    def pop_staged_baseline(self, raw_token: object) -> tuple[Path | None, str | None]:
        self.cleanup_expired_staged_baselines()
        token = str(raw_token or "").strip()
        if not token:
            return None, None
        with STAGED_BASELINE_LOCK:
            entry = STAGED_BASELINE_FILES.pop(token, None)
        if entry is None:
            raise ValueError("Staged Control RNA-seq token expired or was not found. Please retry.")
        return entry[0], entry[1]

    def stage_baseline_rna(self) -> dict:
        self.cleanup_expired_staged_baselines()
        content_type = self.headers.get("Content-Type", "").split(";", 1)[0].strip().lower()
        if content_type != "application/octet-stream":
            raise ValueError("Control RNA-seq upload Content-Type must be application/octet-stream.")
        try:
            length = int(self.headers.get("Content-Length", "0"))
        except ValueError as exc:
            raise ValueError("Control RNA-seq upload Content-Length is invalid.") from exc
        if length <= 0:
            raise ValueError("Uploaded Control RNA-seq file is empty.")
        if length > MAX_BASELINE_RNA_BYTES:
            raise RequestEntityTooLarge(f"Control RNA-seq file exceeds the {MAX_BASELINE_RNA_BYTES}-byte limit.")

        raw_name = unquote(self.headers.get("X-Mir-File-Name", "control_rnaseq.csv"))
        if "\x00" in raw_name:
            raise ValueError("Control RNA-seq file name is invalid.")
        file_name = raw_name.replace("\\", "/").rsplit("/", 1)[-1].strip() or "control_rnaseq.csv"
        lower_name = file_name.lower()
        suffix = next((item for item in SUPPORTED_BASELINE_RNA_SUFFIXES if lower_name.endswith(item)), None)
        if suffix is None:
            raise ValueError("Control RNA-seq upload must be a CSV, TSV, TXT, or .gz table.")

        temporary_root = upload_temp_dir()
        temporary_root.mkdir(mode=0o700, parents=True, exist_ok=True)
        temporary_root.chmod(0o700)
        descriptor, temporary_name = tempfile.mkstemp(prefix="mir-baseline-", suffix=suffix, dir=temporary_root)
        temporary_path = Path(temporary_name)
        try:
            remaining = length
            with os.fdopen(descriptor, "wb") as handle:
                while remaining:
                    chunk = self.rfile.read(min(UPLOAD_CHUNK_BYTES, remaining))
                    if not chunk:
                        raise ValueError("Control RNA-seq upload ended prematurely.")
                    handle.write(chunk)
                    remaining -= len(chunk)
        except Exception:
            temporary_path.unlink(missing_ok=True)
            raise

        token = uuid.uuid4().hex
        with STAGED_BASELINE_LOCK:
            STAGED_BASELINE_FILES[token] = (temporary_path, file_name, time.monotonic())
        return {"baselineRnaToken": token, "fileName": file_name}

    def run_uploaded_analysis(self, *, acquire_analysis_semaphore: bool = False) -> dict:
        content_type = self.headers.get("Content-Type", "").split(";", 1)[0].strip().lower()
        if content_type != "application/octet-stream":
            raise ValueError("File upload Content-Type must be application/octet-stream.")
        try:
            length = int(self.headers.get("Content-Length", "0"))
        except ValueError as exc:
            raise ValueError("File upload Content-Length is invalid.") from exc
        if length <= 0:
            raise ValueError("Uploaded file is empty.")
        if length > MAX_UPLOAD_BYTES:
            raise RequestEntityTooLarge(f"Uploaded file exceeds the {MAX_UPLOAD_BYTES}-byte server limit.")

        raw_file_name = self.headers.get("X-Mir-File-Name", "")
        raw_metadata = self.headers.get("X-Mir-Analysis", "")
        if not raw_file_name or len(raw_file_name) > MAX_UPLOAD_HEADER_CHARS:
            raise ValueError("Uploaded file name is missing or too long.")
        if not raw_metadata or len(raw_metadata) > MAX_UPLOAD_HEADER_CHARS:
            raise ValueError("Analysis metadata is missing or too long.")

        decoded_name = unquote(raw_file_name)
        if "\x00" in decoded_name:
            raise ValueError("Uploaded file name is invalid.")
        file_name = decoded_name.replace("\\", "/").rsplit("/", 1)[-1].strip()
        if not file_name or len(file_name) > 255:
            raise ValueError("Uploaded file name is invalid.")
        lower_name = file_name.lower()
        suffix = next((item for item in SUPPORTED_UPLOAD_SUFFIXES if lower_name.endswith(item)), None)
        if suffix is None:
            raise ValueError("Unsupported upload type. Use a table, FASTA, FASTQ, gzip, or ZIP file.")

        try:
            payload = json.loads(unquote(raw_metadata))
        except (json.JSONDecodeError, UnicodeDecodeError) as exc:
            raise ValueError("Analysis metadata is invalid.") from exc
        if not isinstance(payload, dict):
            raise ValueError("Analysis metadata must be a JSON object.")
        for key in ("fileContentBase64", "fileText", "pastedText", "serverFilePath", "demoInput"):
            payload.pop(key, None)
        payload["fileName"] = file_name

        staged_baseline_path, staged_baseline_label = self.pop_staged_baseline(payload.get("baselineRnaToken"))
        temporary_root = upload_temp_dir()
        temporary_root.mkdir(mode=0o700, parents=True, exist_ok=True)
        temporary_root.chmod(0o700)
        descriptor, temporary_name = tempfile.mkstemp(prefix="mir-upload-", suffix=suffix, dir=temporary_root)
        temporary_path = Path(temporary_name)
        digest = hashlib.sha256()
        try:
            up_ok = UPLOAD_SEMAPHORE.acquire(timeout=SYNC_QUEUE_TIMEOUT_SEC)
            if not up_ok:
                os.close(descriptor)
                raise RuntimeError("Upload worker queue is full. Please retry shortly.")
            try:
                remaining = length
                with os.fdopen(descriptor, "wb") as handle:
                    while remaining:
                        chunk = self.rfile.read(min(UPLOAD_CHUNK_BYTES, remaining))
                        if not chunk:
                            raise ValueError("Uploaded file ended before Content-Length bytes were received.")
                        handle.write(chunk)
                        digest.update(chunk)
                        remaining -= len(chunk)
            finally:
                UPLOAD_SEMAPHORE.release()

            sem_acq = False
            if acquire_analysis_semaphore:
                sem_acq = ANALYSIS_SEMAPHORE.acquire(timeout=SYNC_QUEUE_TIMEOUT_SEC)
                if not sem_acq:
                    raise RuntimeError("Server worker queue is full. Use /api/jobs/submit or retry shortly.")
            try:
                return run_analysis(
                    db_path(),
                    payload,
                    results_dir(),
                    transient_input_path=temporary_path,
                    transient_source_label=file_name,
                    input_digest=digest.hexdigest(),
                    transient_baseline_path=staged_baseline_path,
                    transient_baseline_label=staged_baseline_label,
                )
            finally:
                if sem_acq:
                    ANALYSIS_SEMAPHORE.release()
        finally:
            temporary_path.unlink(missing_ok=True)
            if staged_baseline_path is not None:
                staged_baseline_path.unlink(missing_ok=True)

    def read_json_body(self) -> dict:
        content_type = self.headers.get("Content-Type", "").split(";", 1)[0].strip().lower()
        if content_type != "application/json":
            raise ValueError("Request Content-Type must be application/json.")
        length = int(self.headers.get("Content-Length", "0"))
        if length <= 0:
            raise ValueError("Request body is empty.")
        if length > MAX_BODY_BYTES:
            raise ValueError("Request body is too large.")
        raw = self.rfile.read(length)
        try:
            payload = json.loads(raw.decode("utf-8"))
        except json.JSONDecodeError as exc:
            raise ValueError("Request body must be JSON.") from exc
        if not isinstance(payload, dict):
            raise ValueError("Request body must be a JSON object.")
        return payload

    def get_config(self) -> dict:
        """E-06: Cached `/api/config` keyed by O(1) DB file fingerprint (0 SQL queries on warm hit)."""
        path = db_path()
        db_ready = path.exists()
        fp = get_fast_db_file_fingerprint(path) if db_ready else None
        allow_srv_path = os.environ.get("MIRAGE_ALLOW_SERVER_PATH") == "1"
        demo_enabled = os.environ.get("MIRAGE_ENABLE_HCT116_DEMO") == "1" or ENABLE_HCT116_DEMO
        cache_key = f"{path.resolve() if db_ready else 'none'}|{fp}|{demo_enabled}|{allow_srv_path}|{MODEL_VERSION}"
        cached_cfg = get_cached_api_config(cache_key)
        if cached_cfg is not None:
            return cached_cfg

        tissues = []
        mirnas = []
        targetscan_mirnas = []
        mirna_families: dict[str, str] = {}
        family_sizes: dict[str, int] = {}
        verified_isomir_catalog: dict[str, list[dict]] = {}
        stats = {
            "mirnaNames": 0,
            "targetFamilies": 0,
            "targetPredictions": 0,
            "expressionProfiles": 0,
            "targetscanMirnas": 0,
            "verifiedIsomirMirnas": 0,
        }
        if db_ready:
            conn = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
            conn.row_factory = sqlite3.Row
            try:
                rows = conn.execute(
                    """
                    SELECT t.tissue_code, t.display_name, t.display_order,
                           MAX(CASE WHEN p.condition = 'normal' THEN 1 ELSE 0 END) AS has_normal,
                           MAX(CASE WHEN p.condition = 'cancer' THEN 1 ELSE 0 END) AS has_cancer
                    FROM tissue_catalog t
                    LEFT JOIN expression_profile p ON p.tissue_code = t.tissue_code
                    GROUP BY t.tissue_code, t.display_name, t.display_order
                    ORDER BY t.display_order, t.display_name
                    """
                ).fetchall()
                tissues = [
                    {
                        "code": row["tissue_code"],
                        "name": row["display_name"],
                        "hasNormal": bool(row["has_normal"]),
                        "hasCancer": bool(row["has_cancer"]),
                    }
                    for row in rows
                ]
                stats["mirnaNames"] = conn.execute(
                    "SELECT COUNT(*) FROM mirna_catalog WHERE canonical_name GLOB 'hsa-*'"
                ).fetchone()[0]
                stats["targetFamilies"] = conn.execute(
                    "SELECT COUNT(DISTINCT targetscan_family) FROM target_prediction"
                ).fetchone()[0]
                stats["targetPredictions"] = conn.execute("SELECT COUNT(*) FROM target_prediction").fetchone()[0]
                stats["expressionProfiles"] = conn.execute("SELECT COUNT(*) FROM expression_profile").fetchone()[0]
                mirnas = [
                    row["canonical_name"]
                    for row in conn.execute(
                        """
                        SELECT canonical_name
                        FROM mirna_catalog
                        WHERE canonical_name GLOB 'hsa-*'
                        ORDER BY canonical_name
                        """
                    )
                ]
                targetscan_mirnas = [
                    row["canonical_name"]
                    for row in conn.execute(
                        """
                        SELECT DISTINCT m.canonical_name
                        FROM targetscan_family_member m
                        JOIN target_prediction p ON p.targetscan_family = m.targetscan_family
                        WHERE m.canonical_name GLOB 'hsa-*'
                        ORDER BY canonical_name
                        """
                    )
                ]
                stats["targetscanMirnas"] = len(targetscan_mirnas)
                for row in conn.execute(
                    """
                    SELECT canonical_name, targetscan_family
                    FROM targetscan_family_member
                    WHERE canonical_name GLOB 'hsa-*'
                    ORDER BY canonical_name, targetscan_family
                    """
                ):
                    cname = str(row["canonical_name"])
                    fam = str(row["targetscan_family"])
                    mirna_families.setdefault(cname, fam)
                    family_sizes[fam] = family_sizes.get(fam, 0) + 1
                verified_isomir_catalog = discover_verified_isomir_catalog(conn)
                stats["verifiedIsomirMirnas"] = len(verified_isomir_catalog)
                has_bs = conn.execute(
                    "SELECT 1 FROM sqlite_master WHERE type='table' AND name='target_binding_site'"
                ).fetchone()
                has_ps = conn.execute(
                    "SELECT 1 FROM sqlite_master WHERE type='table' AND name='target_physical_site'"
                ).fetchone()
                site_records = (
                    int(conn.execute("SELECT COUNT(*) FROM target_binding_site").fetchone()[0]) if has_bs else 0
                )
                phys_coords = (
                    int(conn.execute("SELECT COUNT(*) FROM target_physical_site").fetchone()[0]) if has_ps else 0
                )
                distinct_coords = (
                    phys_coords
                    if phys_coords > 0
                    else (
                        int(
                            conn.execute(
                                "SELECT COUNT(*) FROM ("
                                "SELECT DISTINCT gene_symbol, transcript_id, utr_start, utr_end FROM target_binding_site"
                                ")"
                            ).fetchone()[0]
                        )
                        if has_bs
                        else 0
                    )
                )
                stats["targetBindingSites"] = site_records
                stats["targetBindingSiteRecords"] = site_records
                stats["distinctBindingCoordinates"] = distinct_coords
            finally:
                conn.close()
        built = {
            "toolName": TOOL_NAME,
            "modelVersion": MODEL_VERSION,
            "codeVersion": CODE_PROVENANCE_VERSION,
            "dbReady": db_ready,
            "mirnaNamingScheme": MIRNA_NAMING_SCHEME,
            "defaultAgo2PoolMode": DEFAULT_AGO2_POOL_MODE,
            "defaultStoichiometryRatio": DEFAULT_STOICHIOMETRY_RATIO,
            "defaultPresetProfile": DEFAULT_CANONICAL_PRESET_ID,
            "analysisPresets": list(ANALYSIS_PRESET_PROFILES.values()),
            "signatureShowcases": SIGNATURE_DISCOVERY_SHOWCASES,
            "asyncJobsSupported": True,
            "ago2PoolModes": [
                {"code": "proportional", "label": "比例AGO2装填 + 1分子動的優先度 (Proportional)"},
                {"code": "ranked_cutoff", "label": "上位カットオフ方式 (Legacy Ranked Cutoff)"},
            ],
            "maxUploadBytes": MAX_UPLOAD_BYTES,
            "serverPathInputEnabled": allow_srv_path,
            "demoInputs": [
                {
                    "id": "HCT116_miRNA.fastq",
                    "label": "HCT116 miRNA FASTQ",
                    "tissue": "colon",
                    "condition": "cancer",
                    "inputType": "ngs",
                }
            ]
            if demo_enabled and DEMO_FASTQ_PATH.exists()
            else [],
            "tissues": tissues,
            "conditions": [
                {"code": "normal", "name": "Normal"},
                {"code": "cancer", "name": "Cancer"},
            ],
            "perturbationPresets": [
                preset
                for code, preset in PERTURBATION_PRESETS.items()
                if code not in {"weak", "strong"}
            ],
            "genomicClusters": [
                {"id": cid, "label": info["label"], "stems": info["stems"], "loci": info.get("loci", [])}
                for cid, info in GENOMIC_MIRNA_CLUSTERS.items()
            ],
            "multiLocusPrecursors": HUMAN_MULTI_LOCUS_PRECURSORS,
            "mirnas": mirnas,
            "targetscanMirnas": targetscan_mirnas,
            "mirnaFamilies": mirna_families,
            "familySizes": family_sizes,
            "verifiedIsomirCatalog": verified_isomir_catalog,
            "stats": stats,
        }
        set_cached_api_config(cache_key, built)
        return built

    def serve_result(self, path: str) -> None:
        """E-06: Stream CSV/JSON result files in 256 KB chunks (`O(1)` memory instead of `target.read_bytes()`)."""
        parts = [unquote(part) for part in path.split("/") if part]
        if len(parts) != 4:
            self.respond_json({"error": "Invalid result path"}, status=HTTPStatus.NOT_FOUND)
            return
        _, _, job_id, filename = parts
        try:
            validate_job_id(job_id)
        except ValueError:
            self.respond_json({"error": "Invalid result path"}, status=HTTPStatus.NOT_FOUND)
            return
        if not is_safe_result_filename(filename):
            self.respond_json({"error": "Invalid file name"}, status=HTTPStatus.BAD_REQUEST)
            return
        target = (results_dir() / job_id / filename).resolve()
        root = results_dir().resolve()
        if root not in target.parents or not target.exists():
            self.respond_json({"error": "Result file not found"}, status=HTTPStatus.NOT_FOUND)
            return
        file_size = target.stat().st_size
        ctype = "application/json; charset=utf-8" if filename.lower().endswith(".json") else "text/csv; charset=utf-8"
        self.send_response(HTTPStatus.OK)
        self.send_security_headers()
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Disposition", f'attachment; filename="{filename}"')
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Length", str(file_size))
        self.end_headers()
        try:
            with target.open("rb") as fh:
                shutil.copyfileobj(fh, self.wfile, length=DOWNLOAD_STREAM_CHUNK_BYTES)
        except (BrokenPipeError, ConnectionResetError):
            return

    def serve_static(self, path: str) -> None:
        if path in {"", "/"}:
            path = "/index.html"
        requested = unquote(path).lstrip("/")
        if ".." in Path(requested).parts:
            self.respond_json({"error": "Invalid path"}, status=HTTPStatus.BAD_REQUEST)
            return
        target = (PUBLIC_DIR / requested).resolve()
        if PUBLIC_DIR.resolve() not in target.parents and target != PUBLIC_DIR.resolve():
            self.respond_json({"error": "Invalid path"}, status=HTTPStatus.BAD_REQUEST)
            return
        if not target.exists() or not target.is_file():
            self.respond_json({"error": "Not found"}, status=HTTPStatus.NOT_FOUND)
            return
        content_type = mimetypes.guess_type(str(target))[0] or "application/octet-stream"
        file_size = target.stat().st_size
        self.send_response(HTTPStatus.OK)
        self.send_security_headers()
        self.send_header("Content-Type", content_type)
        self.send_header("Cache-Control", "no-cache" if requested.endswith((".html", ".js", ".css")) else "public, max-age=3600")
        self.send_header("Content-Length", str(file_size))
        self.end_headers()
        try:
            with target.open("rb") as fh:
                shutil.copyfileobj(fh, self.wfile, length=DOWNLOAD_STREAM_CHUNK_BYTES)
        except (BrokenPipeError, ConnectionResetError):
            return

    def respond_json(self, payload: dict, status: int = HTTPStatus.OK) -> None:
        status_code, body, content_type = json_bytes(payload, int(status))
        try:
            self.send_response(status_code)
            self.send_security_headers()
            self.send_header("Content-Type", content_type)
            self.send_header("Cache-Control", "no-store")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
        except (BrokenPipeError, ConnectionResetError):
            return

    def send_security_headers(self) -> None:
        if getattr(self, "_security_headers_sent", False):
            return
        for name, value in SECURITY_HEADERS.items():
            self.send_header(name, value)
        self._security_headers_sent = True


class BoundedThreadingHTTPServer(ThreadingHTTPServer):
    """G-19: ThreadingHTTPServer bounded by a fixed ThreadPoolExecutor to prevent unbounded thread exhaustion."""

    def __init__(self, server_address: tuple[str, int], RequestHandlerClass: Any, max_workers: int = MAX_HTTP_WORKER_THREADS) -> None:
        super().__init__(server_address, RequestHandlerClass)
        self._http_pool = ThreadPoolExecutor(max_workers=max(4, int(max_workers)), thread_name_prefix="mirage-http")

    def process_request(self, request: Any, client_address: Any) -> None:
        self._http_pool.submit(self.process_request_thread, request, client_address)

    def server_close(self) -> None:
        try:
            self._http_pool.shutdown(wait=False, cancel_futures=True)
        finally:
            super().server_close()


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run the MiRAGE web server.")
    parser.add_argument("--host", default=os.environ.get("MIRAGE_HOST", "127.0.0.1"))
    parser.add_argument("--port", type=int, default=int(os.environ.get("MIRAGE_PORT", "8080")))
    parser.add_argument("--db", type=Path, default=None, help="Optional path to reference.sqlite")
    parser.add_argument("--results", type=Path, default=None, help="Optional writable results directory")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    if args.db is not None:
        os.environ["MIRAGE_DB"] = str(args.db.expanduser().resolve())
    if args.results is not None:
        os.environ["MIRAGE_RESULTS"] = str(args.results.expanduser().resolve())
    results_dir().mkdir(parents=True, exist_ok=True)
    cleanup_stale_result_dirs(force=True)
    server = BoundedThreadingHTTPServer((args.host, args.port), MiRAGEHandler)
    print(f"Serving MiRAGE v{MODEL_VERSION} at http://{args.host}:{args.port}")
    print(f"Using database: {db_path()}")
    print(f"Using results dir: {results_dir()}")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nServer stopped.")
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
