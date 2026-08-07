#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import sqlite3
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DB = ROOT / "data" / "reference.sqlite"
DEFAULT_DOWNLOAD_DIR = ROOT / "data" / "downloads"

MIRGENEDB_HSA_MATURE = "https://mirgenedb.org/fasta/hsa?mat=1"
TARGETSCAN_BASE = "https://www.targetscan.org"
TARGETSCAN_FAMILY_INFO = (
    "https://www.targetscan.org/vert_80/vert_80_data_download/miR_Family_Info.txt.zip"
)
TARGETSCAN_CONTEXT_SCORES = (
    "https://www.targetscan.org/vert_80/vert_80_data_download/"
    "Predicted_Targets_Context_Scores.default_predictions.txt.zip"
)

MIRBASE_TARGETSCAN_SOURCE = "miRBase via TargetScanHuman 8.0"
MIRGENEDB_ALIAS_SOURCE = "MirGeneDB 3.0 compatibility alias"
MIRGENEDB_SEQUENCE_SOURCE = "MirGeneDB 3.0 compatibility sequence"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_source_manifest(path: Path, url: str, downloaded_now: bool) -> None:
    manifest_path = path.with_name(f"{path.name}.source.json")
    existing: dict = {}
    if manifest_path.exists():
        try:
            existing = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            existing = {}
    observed_at = datetime.now(timezone.utc).replace(microsecond=0).isoformat()
    manifest = {
        "source_url": url,
        "sha256": sha256_file(path),
        "size_bytes": path.stat().st_size,
        "retrieved_at": observed_at if downloaded_now else existing.get("retrieved_at"),
        "observed_at": observed_at,
    }
    if not manifest["retrieved_at"]:
        manifest["retrieved_at"] = "unknown (pre-existing cache)"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def name_key(value: str) -> str:
    value = value.strip().lower().replace("_", "-")
    value = re.sub(r"\s+", "", value)
    return value


def download(url: str, destination: Path, force: bool = False) -> Path:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and not force:
        write_source_manifest(destination, url, downloaded_now=False)
        return destination
    print(f"Downloading {url}", flush=True)
    temporary = destination.with_name(f"{destination.name}.part")
    if temporary.exists():
        temporary.unlink()
    with urllib.request.urlopen(url, timeout=120) as response, temporary.open("wb") as handle:
        total = int(response.headers.get("Content-Length") or 0)
        downloaded = 0
        next_report = 25 * 1024 * 1024
        while True:
            chunk = response.read(1024 * 1024)
            if not chunk:
                break
            handle.write(chunk)
            downloaded += len(chunk)
            if downloaded >= next_report:
                if total:
                    print(f"  downloaded {downloaded / 1024 / 1024:.0f} / {total / 1024 / 1024:.0f} MB", flush=True)
                else:
                    print(f"  downloaded {downloaded / 1024 / 1024:.0f} MB", flush=True)
                next_report += 25 * 1024 * 1024
    temporary.replace(destination)
    write_source_manifest(destination, url, downloaded_now=True)
    return destination


def open_text_file(path: Path) -> io.TextIOBase:
    if path.suffix == ".gz":
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="replace")
    if path.suffix == ".zip":
        archive = ZipFile(path)
        names = [name for name in archive.namelist() if not name.endswith("/")]
        if not names:
            raise ValueError(f"No files found inside {path}")
        return io.TextIOWrapper(archive.open(names[0], "r"), encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def find_column(fieldnames: list[str], candidates: list[str], contains: list[str] | None = None) -> str:
    by_lower = {field.strip().lower(): field for field in fieldnames}
    for candidate in candidates:
        if candidate.lower() in by_lower:
            return by_lower[candidate.lower()]
    if contains:
        terms = [term.lower() for term in contains]
        for field in fieldnames:
            lower = field.strip().lower()
            if all(term in lower for term in terms):
                return field
    raise ValueError(f"Required column not found. Tried {candidates}. Available: {fieldnames}")


def normalize_mature_sequence(value: str) -> str:
    return re.sub(r"[^ACGTU]", "", (value or "").upper()).replace("T", "U")


def fasta_records(text: str) -> list[tuple[str, str, str]]:
    records: list[tuple[str, str, str]] = []
    header = ""
    sequence: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header:
                records.append((header, header.split()[0], "".join(sequence).upper()))
            header = line[1:]
            sequence = []
        else:
            sequence.append(line)
    if header:
        records.append((header, header.split()[0], "".join(sequence).upper()))
    return records


def mirna_arm(canonical: str) -> str | None:
    match = re.search(r"-(3p|5p)(?:\.\d+)?$", canonical, flags=re.IGNORECASE)
    return match.group(1).lower() if match else None


def add_mirbase_mirna(
    conn: sqlite3.Connection,
    canonical: str,
    aliases: set[str],
    sequence: str,
) -> None:
    """Register one TargetScan-supplied miRBase ID as the canonical name."""
    sequence = normalize_mature_sequence(sequence)
    conn.execute(
        """
        INSERT INTO mirna_catalog(canonical_name, sequence, arm, source)
        VALUES (?, ?, ?, ?)
        ON CONFLICT(canonical_name) DO UPDATE SET
          sequence = excluded.sequence,
          arm = excluded.arm,
          source = excluded.source,
          imported_at = CURRENT_TIMESTAMP
        """,
        (canonical, sequence, mirna_arm(canonical), MIRBASE_TARGETSCAN_SOURCE),
    )
    for alias in aliases | {canonical}:
        if not alias:
            continue
        conn.execute(
            """
            INSERT OR REPLACE INTO mirna_name_map(alias_key, canonical_name, original_alias, source)
            VALUES (?, ?, ?, ?)
            """,
            (name_key(alias), canonical, alias, MIRBASE_TARGETSCAN_SOURCE),
        )
    if sequence:
        conn.execute(
            """
            INSERT OR IGNORE INTO mirna_sequence_map(sequence, canonical_name, source)
            VALUES (?, ?, ?)
            """,
            (sequence, canonical, MIRBASE_TARGETSCAN_SOURCE),
        )


def canonical_candidates_for_alias(conn: sqlite3.Connection, alias: str) -> list[str]:
    keys = [name_key(alias)]
    if name_key(alias).startswith("hsa-"):
        keys.append(name_key(alias)[4:])
    else:
        keys.append(name_key(f"hsa-{alias}"))
    for key in keys:
        rows = conn.execute(
            "SELECT canonical_name FROM mirna_name_map WHERE alias_key = ? ORDER BY canonical_name",
            (key,),
        ).fetchall()
        if rows:
            return [row[0] for row in rows]
    return []


def add_legacy_aliases(
    conn: sqlite3.Connection,
    aliases: set[str],
    canonicals: list[str],
) -> None:
    for alias in aliases:
        if not alias:
            continue
        alias_variants = {alias}
        if name_key(alias).startswith("hsa-"):
            alias_variants.add(alias[4:])
        for variant in alias_variants:
            for canonical in canonicals:
                conn.execute(
                    """
                    INSERT OR REPLACE INTO mirna_legacy_name_map(
                      alias_key, canonical_name, original_alias, source
                    )
                    VALUES (?, ?, ?, ?)
                    """,
                    (name_key(variant), canonical, variant, MIRGENEDB_ALIAS_SOURCE),
                )


def import_mirgenedb_compatibility(conn: sqlite3.Connection, download_dir: Path, force: bool) -> None:
    """Map MirGeneDB read sequences and legacy names onto miRBase canonicals.

    Direct name matches take precedence. Otherwise exact mature-sequence matches
    are used, followed by a conservative 3'-length-only (prefix) match. Ambiguous
    matches are retained as many-to-many mappings so read/input counts can be
    split without choosing an arbitrary miRBase ID.
    """
    path = download(MIRGENEDB_HSA_MATURE, download_dir / "mirgenedb_hsa_mature.fa", force)
    text = path.read_text(encoding="utf-8", errors="replace")
    target_rows = conn.execute(
        """
        SELECT canonical_name, sequence
        FROM mirna_catalog
        WHERE canonical_name GLOB 'hsa-*' AND sequence IS NOT NULL AND sequence <> ''
        ORDER BY canonical_name
        """
    ).fetchall()
    exact_index: dict[str, list[str]] = {}
    targets: list[tuple[str, str]] = []
    for canonical, raw_sequence in target_rows:
        sequence = normalize_mature_sequence(raw_sequence)
        exact_index.setdefault(sequence, []).append(canonical)
        targets.append((canonical, sequence))

    mapped = 0
    ambiguous = 0
    prefix_mapped = 0
    unmapped = 0
    for header, record_id, raw_sequence in fasta_records(text):
        sequence = normalize_mature_sequence(raw_sequence)
        aliases = {record_id.strip()}
        for token in re.split(r"[\s|,;]+", header):
            if token.lower().startswith(("hsa-", "let-", "mir-")):
                aliases.add(token)

        canonicals = canonical_candidates_for_alias(conn, record_id)
        match_method = "name"
        if not canonicals:
            canonicals = list(exact_index.get(sequence, []))
            match_method = "exact"
        if not canonicals:
            canonicals = sorted(
                {
                    canonical
                    for canonical, target_sequence in targets
                    if sequence.startswith(target_sequence) or target_sequence.startswith(sequence)
                }
            )
            match_method = "prefix"
        if not canonicals:
            unmapped += 1
            continue

        if len(canonicals) > 1:
            ambiguous += 1
        if match_method == "prefix":
            prefix_mapped += 1
        mapped += 1
        add_legacy_aliases(conn, aliases, canonicals)
        for canonical in canonicals:
            conn.execute(
                """
                INSERT OR IGNORE INTO mirna_sequence_map(sequence, canonical_name, source)
                VALUES (?, ?, ?)
                """,
                (sequence, canonical, MIRGENEDB_SEQUENCE_SOURCE),
            )

    print(
        "Mapped "
        f"{mapped} MirGeneDB mature records to miRBase IDs "
        f"({prefix_mapped} by 3'-length-compatible prefix; {ambiguous} ambiguous); "
        f"{unmapped} had no TargetScan-compatible miRBase ID."
    )


def canonical_for_alias(conn: sqlite3.Connection, alias: str) -> str | None:
    candidates = canonical_candidates_for_alias(conn, alias)
    if len(candidates) == 1:
        return candidates[0]
    return None


def import_targetscan_families(conn: sqlite3.Connection, download_dir: Path, force: bool) -> None:
    path = download(TARGETSCAN_FAMILY_INFO, download_dir / "targetscan_mir_family_info.txt.zip", force)
    imported = 0
    with open_text_file(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError("TargetScan family file has no header.")
        family_col = find_column(reader.fieldnames, ["miR family", "miRNA family", "Family"], ["family"])
        species_col = find_column(reader.fieldnames, ["Species ID", "Species_ID", "species_id"], ["species"])
        mirna_col = find_column(
            reader.fieldnames,
            ["MiRBase ID", "miRBase ID", "miRNA ID", "miRNA", "Mature miRNA"],
            ["mir"],
        )
        sequence_col = None
        try:
            sequence_col = find_column(
                reader.fieldnames,
                ["Mature sequence", "Mature Sequence", "Sequence", "miRNA sequence"],
                ["sequence"],
            )
        except ValueError:
            sequence_col = None
        for row in reader:
            if row.get(species_col, "").strip() != "9606":
                continue
            family = row.get(family_col, "").strip()
            mirna_id = row.get(mirna_col, "").strip()
            if not family or not mirna_id:
                continue
            canonical = mirna_id
            sequence = normalize_mature_sequence(row.get(sequence_col, "")) if sequence_col else ""
            aliases = {canonical}
            if canonical.startswith("hsa-"):
                aliases.add(canonical[4:])
            add_mirbase_mirna(conn, canonical, aliases, sequence)
            conn.execute(
                """
                INSERT OR IGNORE INTO targetscan_family_member(canonical_name, targetscan_family, source)
                VALUES (?, ?, 'TargetScanHuman 8.0')
                """,
                (canonical, family),
            )
            imported += 1
    print(f"Imported {imported} TargetScan human family memberships.")


def targetscan_families_for_alias(conn: sqlite3.Connection, mirna_alias: str) -> list[str]:
    canonical = canonical_for_alias(conn, mirna_alias)
    if canonical is None:
        return []
    rows = conn.execute(
        """
        SELECT targetscan_family
        FROM targetscan_family_member
        WHERE canonical_name = ?
        ORDER BY targetscan_family
        """,
        (canonical,),
    ).fetchall()
    return [row[0] for row in rows]


def as_float(value: str) -> float | None:
    value = (value or "").strip()
    if not value:
        return None
    try:
        return float(value)
    except ValueError:
        return None


def import_targetscan_predictions(conn: sqlite3.Connection, download_dir: Path, force: bool) -> None:
    path = download(TARGETSCAN_CONTEXT_SCORES, download_dir / "targetscan_context_scores.txt.zip", force)
    processed = 0
    inserted = 0
    unmapped_mirnas: set[str] = set()
    with open_text_file(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError("TargetScan prediction file has no header.")
        mirna_col = find_column(
            reader.fieldnames,
            ["miRNA family", "miR family", "miRNA", "miRBase ID", "Mature miRNA"],
            ["mir"],
        )
        gene_col = find_column(reader.fieldnames, ["Gene Symbol", "Gene_Symbol", "gene_symbol"], ["gene", "symbol"])
        species_col = find_column(
            reader.fieldnames,
            ["Gene Tax ID", "Gene_Tax_ID", "Species ID", "Species_ID", "species_id", "Tax ID"],
            ["tax"],
        )
        context_col = find_column(reader.fieldnames, ["context++ score", "Context++ score"], ["context", "score"])
        context_pct_col = find_column(
            reader.fieldnames,
            ["context++ score percentile", "Context++ score percentile"],
            ["context", "percentile"],
        )
        weighted_col = find_column(
            reader.fieldnames,
            ["weighted context++ score", "Weighted context++ score"],
            ["weighted", "score"],
        )
        weighted_pct_col = find_column(
            reader.fieldnames,
            ["weighted context++ score percentile", "Weighted context++ score percentile"],
            ["weighted", "percentile"],
        )
        sql = """
        INSERT INTO target_prediction (
          targetscan_family, gene_symbol, context_score, context_score_percentile,
          weighted_context_score, weighted_context_score_percentile, site_count, source
        )
        VALUES (?, ?, ?, ?, ?, ?, 1, 'TargetScanHuman 8.0')
        ON CONFLICT(targetscan_family, gene_symbol) DO UPDATE SET
          site_count = target_prediction.site_count + 1,
          context_score = CASE
            WHEN COALESCE(excluded.weighted_context_score, excluded.context_score, 999) <
                 COALESCE(target_prediction.weighted_context_score, target_prediction.context_score, 999)
            THEN excluded.context_score ELSE target_prediction.context_score END,
          context_score_percentile = CASE
            WHEN COALESCE(excluded.weighted_context_score, excluded.context_score, 999) <
                 COALESCE(target_prediction.weighted_context_score, target_prediction.context_score, 999)
            THEN excluded.context_score_percentile ELSE target_prediction.context_score_percentile END,
          weighted_context_score = CASE
            WHEN COALESCE(excluded.weighted_context_score, excluded.context_score, 999) <
                 COALESCE(target_prediction.weighted_context_score, target_prediction.context_score, 999)
            THEN excluded.weighted_context_score ELSE target_prediction.weighted_context_score END,
          weighted_context_score_percentile = CASE
            WHEN COALESCE(excluded.weighted_context_score, excluded.context_score, 999) <
                 COALESCE(target_prediction.weighted_context_score, target_prediction.context_score, 999)
            THEN excluded.weighted_context_score_percentile
            ELSE target_prediction.weighted_context_score_percentile END
        """
        for row in reader:
            if row.get(species_col, "").strip() != "9606":
                continue
            mirna = row.get(mirna_col, "").strip()
            gene = row.get(gene_col, "").strip()
            if not mirna or not gene:
                continue
            families = targetscan_families_for_alias(conn, mirna)
            if not families:
                unmapped_mirnas.add(mirna)
                continue
            for family in families:
                conn.execute(
                    sql,
                    (
                        family,
                        gene,
                        as_float(row.get(context_col, "")),
                        as_float(row.get(context_pct_col, "")),
                        as_float(row.get(weighted_col, "")),
                        as_float(row.get(weighted_pct_col, "")),
                    ),
                )
                inserted += 1
            processed += 1
            if processed % 100000 == 0:
                print(f"  processed {processed} human TargetScan rows")
    if unmapped_mirnas:
        examples = ", ".join(sorted(unmapped_mirnas)[:20])
        raise ValueError(
            f"{len(unmapped_mirnas)} human TargetScan miRBase IDs had no direct family mapping: {examples}"
        )
    pair_count = conn.execute("SELECT COUNT(*) FROM target_prediction").fetchone()[0]
    print(
        f"Processed {processed} human TargetScan prediction rows; "
        f"applied {inserted} family mappings and stored {pair_count} unique family-gene pairs."
    )


def reset_mirna_reference(conn: sqlite3.Connection) -> None:
    """Replace the miRNA/TargetScan reference atomically while preserving mRNA profiles."""
    conn.execute("DELETE FROM target_prediction")
    conn.execute("DELETE FROM targetscan_family_member")
    conn.execute("DELETE FROM mirna_legacy_name_map")
    conn.execute("DELETE FROM mirna_sequence_map")
    conn.execute("DELETE FROM mirna_name_map")
    conn.execute("DELETE FROM mirna_catalog")


def verify_targetscan_reference(conn: sqlite3.Connection) -> dict[str, int]:
    """Fail unless every canonical miRNA reaches TargetScan by direct miRBase ID."""
    checks = {
        "mirbase_mirnas": conn.execute("SELECT COUNT(*) FROM mirna_catalog").fetchone()[0],
        "family_memberships": conn.execute("SELECT COUNT(*) FROM targetscan_family_member").fetchone()[0],
        "prediction_pairs": conn.execute("SELECT COUNT(*) FROM target_prediction").fetchone()[0],
        "prediction_families": conn.execute(
            "SELECT COUNT(DISTINCT targetscan_family) FROM target_prediction"
        ).fetchone()[0],
        "matchable_mirnas": conn.execute(
            """
            SELECT COUNT(DISTINCT m.canonical_name)
            FROM targetscan_family_member m
            JOIN target_prediction p ON p.targetscan_family = m.targetscan_family
            """
        ).fetchone()[0],
    }
    invalid_canonical = conn.execute(
        "SELECT COUNT(*) FROM mirna_catalog WHERE canonical_name NOT GLOB 'hsa-*'"
    ).fetchone()[0]
    missing_family = conn.execute(
        """
        SELECT COUNT(*)
        FROM mirna_catalog c
        LEFT JOIN targetscan_family_member m ON m.canonical_name = c.canonical_name
        WHERE m.canonical_name IS NULL
        """
    ).fetchone()[0]
    orphan_membership = conn.execute(
        """
        SELECT COUNT(*)
        FROM targetscan_family_member m
        LEFT JOIN mirna_catalog c ON c.canonical_name = m.canonical_name
        WHERE c.canonical_name IS NULL
        """
    ).fetchone()[0]
    orphan_prediction_family = conn.execute(
        """
        SELECT COUNT(DISTINCT p.targetscan_family)
        FROM target_prediction p
        LEFT JOIN targetscan_family_member m ON m.targetscan_family = p.targetscan_family
        WHERE m.targetscan_family IS NULL
        """
    ).fetchone()[0]
    missing_sequence = conn.execute(
        "SELECT COUNT(*) FROM mirna_catalog WHERE sequence IS NULL OR sequence = ''"
    ).fetchone()[0]
    problems = {
        "non_miRBase_canonical_names": invalid_canonical,
        "canonical_names_without_family": missing_family,
        "orphan_family_memberships": orphan_membership,
        "orphan_prediction_families": orphan_prediction_family,
        "canonical_names_without_sequence": missing_sequence,
    }
    failed = {name: value for name, value in problems.items() if value}
    if failed:
        detail = ", ".join(f"{name}={value}" for name, value in failed.items())
        raise ValueError(f"TargetScan/miRBase reference integrity check failed: {detail}")
    if not checks["mirbase_mirnas"] or not checks["prediction_pairs"] or not checks["matchable_mirnas"]:
        raise ValueError(f"TargetScan/miRBase reference is empty or unusable: {checks}")
    print(
        "Verified direct miRBase -> TargetScan matching: "
        f"{checks['mirbase_mirnas']} miRBase IDs, "
        f"{checks['matchable_mirnas']} with default predictions, "
        f"{checks['prediction_pairs']} family-gene pairs."
    )
    return checks


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Import miRBase canonical IDs, MirGeneDB compatibility sequences, and TargetScan data."
    )
    parser.add_argument("--db", type=Path, default=DEFAULT_DB)
    parser.add_argument("--download-dir", type=Path, default=DEFAULT_DOWNLOAD_DIR)
    parser.add_argument("--force-download", action="store_true")
    parser.add_argument("--skip-mirgenedb", action="store_true")
    parser.add_argument("--skip-targetscan", action="store_true")
    parser.add_argument("--verify-only", action="store_true")
    parser.add_argument(
        "--acknowledge-third-party-terms",
        action="store_true",
        help="Confirm review of TargetScan and MirGeneDB data terms/citation requirements.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not args.db.exists():
        raise SystemExit(f"Database not found: {args.db}. Run scripts/init_db.py first.")
    conn = sqlite3.connect(args.db)
    try:
        if args.verify_only:
            verify_targetscan_reference(conn)
            return
        if not args.acknowledge_third_party_terms:
            raise SystemExit(
                "Third-party data are downloaded at build time. Review "
                "https://www.targetscan.org/faqs.Release_8.html and, unless "
                "--skip-mirgenedb is used, the MirGeneDB CC0/citation information, "
                "then rerun with --acknowledge-third-party-terms."
            )
        if args.skip_targetscan:
            raise ValueError("TargetScan family data is required because its miRBase IDs are canonical.")
        reset_mirna_reference(conn)
        import_targetscan_families(conn, args.download_dir, args.force_download)
        if not args.skip_mirgenedb:
            import_mirgenedb_compatibility(conn, args.download_dir, args.force_download)
        import_targetscan_predictions(conn, args.download_dir, args.force_download)
        verify_targetscan_reference(conn)
        conn.commit()
    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()


if __name__ == "__main__":
    main()
