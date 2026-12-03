from __future__ import annotations

import argparse
import hashlib
import json
import mimetypes
import os
import sqlite3
import tempfile
import threading
import time
import uuid
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import unquote, urlparse

from analysis import (
    ANALYSIS_PRESET_PROFILES,
    CODE_PROVENANCE_VERSION,
    DEFAULT_AGO2_POOL_MODE,
    DEFAULT_STOICHIOMETRY_RATIO,
    GENOMIC_MIRNA_CLUSTERS,
    HUMAN_MULTI_LOCUS_PRECURSORS,
    MIRNA_NAMING_SCHEME,
    MODEL_VERSION,
    PERTURBATION_PRESETS,
    TOOL_NAME,
    discover_verified_isomir_catalog,
    is_safe_result_filename,
    run_analysis,
    run_option_isomir,
    run_option_mediation_verification,
    run_option_mimic_dose_response,
    run_option_mirna_perturbation,
    run_option_reverse_mirage,
    run_option_stoichiometry_sensitivity,
    validate_job_id,
)


BASE_DIR = Path(__file__).resolve().parents[1]
PUBLIC_DIR = BASE_DIR / "public"
DATA_DIR = BASE_DIR / "data"
DEFAULT_DB_PATH = DATA_DIR / "reference.sqlite"
DEFAULT_RESULTS_DIR = DATA_DIR / "results"
DEMO_FASTQ_PATH = DATA_DIR / "demo" / "HCT116_miRNA.fastq"
ENABLE_HCT116_DEMO = os.environ.get("MIRAGE_ENABLE_HCT116_DEMO") == "1"
MAX_BODY_BYTES = 32 * 1024 * 1024
MAX_BASELINE_RNA_BYTES = 64 * 1024 * 1024
MAX_UPLOAD_BYTES = int(os.environ.get("MIRAGE_MAX_UPLOAD_BYTES", str(8 * 1024 * 1024 * 1024)))
UPLOAD_CHUNK_BYTES = 1024 * 1024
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
MAX_CONCURRENT_ANALYSES = int(os.environ.get("MIRAGE_MAX_CONCURRENT_ANALYSES", "2"))
ANALYSIS_SEMAPHORE = threading.BoundedSemaphore(MAX_CONCURRENT_ANALYSES)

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
    if DEFAULT_DB_PATH.exists():
        return DEFAULT_DB_PATH
    parent_db = BASE_DIR.parent / "data" / "reference.sqlite"
    if parent_db.exists():
        return parent_db
    return DEFAULT_DB_PATH


def results_dir() -> Path:
    return Path(os.environ.get("MIRAGE_RESULTS", DEFAULT_RESULTS_DIR))


def upload_temp_dir() -> Path:
    configured = os.environ.get("MIRAGE_UPLOAD_TMP")
    return Path(configured) if configured else Path(tempfile.gettempdir()) / "mirage-uploads"


class RequestEntityTooLarge(ValueError):
    pass


def json_bytes(payload: dict, status: int = 200) -> tuple[int, bytes, str]:
    return status, json.dumps(payload, ensure_ascii=False).encode("utf-8"), "application/json; charset=utf-8"


class MiRAGEHandler(BaseHTTPRequestHandler):
    server_version = "MiRAGEHTTP"
    sys_version = ""

    def log_message(self, format: str, *args) -> None:  # noqa: A002
        if os.environ.get("MIRAGE_QUIET") == "1":
            return
        super().log_message(format, *args)

    def end_headers(self) -> None:
        self.send_security_headers()
        super().end_headers()

    def do_GET(self) -> None:  # noqa: N802
        parsed = urlparse(self.path)
        path = parsed.path
        if path == "/api/health":
            self.respond_json({"status": "ok", "dbReady": db_path().exists()})
            return
        if path == "/api/config":
            self.respond_json(self.get_config())
            return
        if path.startswith("/api/results/"):
            self.serve_result(path)
            return
        self.serve_static(path)

    def do_POST(self) -> None:  # noqa: N802
        parsed = urlparse(self.path)
        if parsed.path not in {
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
        }:
            self.respond_json({"error": "Not found"}, status=HTTPStatus.NOT_FOUND)
            return
        acquired = ANALYSIS_SEMAPHORE.acquire(blocking=False)
        if not acquired:
            self.respond_json(
                {"error": "Server is busy. Please retry after the current analysis finishes."},
                status=HTTPStatus.TOO_MANY_REQUESTS,
            )
            return
        try:
            try:
                if parsed.path == "/api/stage-baseline-rna":
                    result = self.stage_baseline_rna()
                elif parsed.path == "/api/analyze-upload":
                    result = self.run_uploaded_analysis()
                else:
                    payload = self.read_json_body()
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
                    elif parsed.path in {"/api/options/mirna-perturbation", "/api/options/mirna-amplification"}:
                        result = run_option_mirna_perturbation(db_path(), payload, results_dir())
                    elif parsed.path == "/api/options/dose-response":
                        result = run_option_mimic_dose_response(db_path(), payload, results_dir())
                    elif parsed.path == "/api/options/reverse-mirage":
                        staged_obs, staged_obs_label = self.pop_staged_baseline(payload.get("observedRnaToken"))
                        try:
                            if staged_obs is not None:
                                raw_b = staged_obs.read_bytes()
                                payload = dict(payload)
                                payload["observedRnaBase64"] = __import__("base64").b64encode(raw_b).decode("ascii")
                                payload["observedRnaFileName"] = staged_obs_label or "observed_rnaseq.csv"
                            result = run_option_reverse_mirage(db_path(), payload, results_dir())
                        finally:
                            if staged_obs is not None:
                                staged_obs.unlink(missing_ok=True)
                    elif parsed.path == "/api/options/isomir":
                        result = run_option_isomir(db_path(), payload, results_dir())
                    elif parsed.path == "/api/options/stoichiometry-sensitivity":
                        result = run_option_stoichiometry_sensitivity(db_path(), payload, results_dir())
                    elif parsed.path == "/api/options/mediation-verification":
                        result = run_option_mediation_verification(db_path(), payload, results_dir())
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

    def run_uploaded_analysis(self) -> dict:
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
            remaining = length
            with os.fdopen(descriptor, "wb") as handle:
                while remaining:
                    chunk = self.rfile.read(min(UPLOAD_CHUNK_BYTES, remaining))
                    if not chunk:
                        raise ValueError("Uploaded file ended before Content-Length bytes were received.")
                    handle.write(chunk)
                    digest.update(chunk)
                    remaining -= len(chunk)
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
        path = db_path()
        tissues = []
        mirnas = []
        targetscan_mirnas = []
        mirna_families: dict[str, str] = {}
        family_sizes: dict[str, int] = {}
        verified_isomir_catalog: dict[str, list[dict]] = {}
        db_ready = path.exists()
        stats = {
            "mirnaNames": 0,
            "targetFamilies": 0,
            "targetPredictions": 0,
            "expressionProfiles": 0,
            "targetscanMirnas": 0,
            "verifiedIsomirMirnas": 0,
        }
        if db_ready:
            conn = sqlite3.connect(path)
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
                        ORDER BY m.canonical_name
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
                site_records = (
                    int(conn.execute("SELECT COUNT(*) FROM target_binding_site").fetchone()[0]) if has_bs else 0
                )
                distinct_coords = (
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
                stats["targetBindingSites"] = site_records
                stats["targetBindingSiteRecords"] = site_records
                stats["distinctBindingCoordinates"] = distinct_coords
            finally:
                conn.close()
        return {
            "toolName": TOOL_NAME,
            "modelVersion": MODEL_VERSION,
            "codeVersion": CODE_PROVENANCE_VERSION,
            "dbReady": db_ready,
            "mirnaNamingScheme": MIRNA_NAMING_SCHEME,
            "defaultAgo2PoolMode": DEFAULT_AGO2_POOL_MODE,
            "defaultStoichiometryRatio": DEFAULT_STOICHIOMETRY_RATIO,
            "analysisPresets": list(ANALYSIS_PRESET_PROFILES.values()),
            "ago2PoolModes": [
                {"code": "proportional", "label": "比例AGO2装填 + 1分子動的優先度 (Proportional)"},
                {"code": "ranked_cutoff", "label": "上位カットオフ方式 (Legacy Ranked Cutoff)"},
            ],
            "maxUploadBytes": MAX_UPLOAD_BYTES,
            "serverPathInputEnabled": os.environ.get("MIRAGE_ALLOW_SERVER_PATH") == "1",
            "demoInputs": [
                {
                    "id": "HCT116_miRNA.fastq",
                    "label": "HCT116 miRNA FASTQ",
                    "tissue": "colon",
                    "condition": "cancer",
                    "inputType": "ngs",
                }
            ]
            if ENABLE_HCT116_DEMO and DEMO_FASTQ_PATH.exists()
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

    def serve_result(self, path: str) -> None:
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
        data = target.read_bytes()
        ctype = "application/json; charset=utf-8" if filename.lower().endswith(".json") else "text/csv; charset=utf-8"
        self.send_response(HTTPStatus.OK)
        self.send_security_headers()
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Disposition", f'attachment; filename="{filename}"')
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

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
        data = target.read_bytes()
        self.send_response(HTTPStatus.OK)
        self.send_security_headers()
        self.send_header("Content-Type", content_type)
        self.send_header("Cache-Control", "no-cache" if requested.endswith((".html", ".js", ".css")) else "public, max-age=3600")
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def respond_json(self, payload: dict, status: int = HTTPStatus.OK) -> None:
        status_code, body, content_type = json_bytes(payload, int(status))
        self.send_response(status_code)
        self.send_security_headers()
        self.send_header("Content-Type", content_type)
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def send_security_headers(self) -> None:
        if getattr(self, "_security_headers_sent", False):
            return
        for name, value in SECURITY_HEADERS.items():
            self.send_header(name, value)
        self._security_headers_sent = True


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run the MiRAGE web server.")
    parser.add_argument("--host", default=os.environ.get("MIRAGE_HOST", "127.0.0.1"))
    parser.add_argument("--port", type=int, default=int(os.environ.get("MIRAGE_PORT", "8080")))
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    results_dir().mkdir(parents=True, exist_ok=True)
    server = ThreadingHTTPServer((args.host, args.port), MiRAGEHandler)
    print(f"Serving MiRAGE at http://{args.host}:{args.port}")
    print(f"Using database: {db_path()}")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nServer stopped.")


if __name__ == "__main__":
    main()
