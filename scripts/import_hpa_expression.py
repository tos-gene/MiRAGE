#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import sqlite3
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DB = ROOT / "data" / "reference.sqlite"
DEFAULT_DOWNLOAD_DIR = ROOT / "data" / "downloads"

HPA_NORMAL_URL = "https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip"
HPA_CANCER_URL = "https://www.proteinatlas.org/download/tsv/rna_cancer_sample.tsv.gz"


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


def download(url: str, destination: Path, force: bool = False) -> Path:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and not force:
        write_source_manifest(destination, url, downloaded_now=False)
        return destination
    print(f"Downloading {url}", flush=True)
    temporary = destination.with_name(f"{destination.name}.part")
    if temporary.exists():
        temporary.unlink()
    with urllib.request.urlopen(url, timeout=180) as response, temporary.open("wb") as handle:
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


def parse_float(value: str) -> float | None:
    value = (value or "").strip().replace(",", "")
    if not value:
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    if not math.isfinite(parsed) or parsed < 0:
        return None
    return parsed


def ensembl_root(value: str) -> str:
    return (value or "").strip().split(".", 1)[0]


def looks_like_ensembl_gene_id(value: str) -> bool:
    return ensembl_root(value).upper().startswith("ENSG")


def load_hpa_gene_symbol_map(download_dir: Path, force: bool = False) -> dict[str, str]:
    path = download(HPA_NORMAL_URL, download_dir / "rna_tissue_consensus.tsv.zip", force)
    symbols: dict[str, str] = {}
    with open_text_file(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"No header found in {path}")
        ensembl_col = find_column(reader.fieldnames, ["Gene", "Ensembl", "Gene ID"], ["gene"])
        symbol_col = find_column(reader.fieldnames, ["Gene name", "Gene Name", "gene_name"], ["gene", "name"])
        for row in reader:
            ensembl = ensembl_root(row.get(ensembl_col, ""))
            symbol = (row.get(symbol_col) or "").strip()
            if ensembl and symbol:
                symbols.setdefault(ensembl, symbol)
    return symbols


def resolve_gene_symbol(raw_gene: str, gene_symbol_map: dict[str, str] | None) -> str:
    gene = (raw_gene or "").strip()
    if gene_symbol_map:
        mapped = gene_symbol_map.get(ensembl_root(gene))
        if mapped and not looks_like_ensembl_gene_id(mapped):
            return mapped
    if looks_like_ensembl_gene_id(gene):
        return ""
    return gene


def split_tissue_names(tissue_name: str) -> list[str]:
    return [
        item.strip().lower()
        for item in tissue_name.replace("|", ";").split(";")
        if item.strip()
    ]


def largest_remainder_counts(weights: dict[str, float], total: int) -> dict[str, int]:
    positive = {name: value for name, value in weights.items() if value > 0}
    if not positive:
        return {}
    denom = sum(positive.values())
    exact = {name: value / denom * total for name, value in positive.items()}
    counts = {name: int(math.floor(amount)) for name, amount in exact.items()}
    delta = total - sum(counts.values())
    ordered = sorted(
        positive,
        key=lambda name: (exact[name] - math.floor(exact[name]), positive[name], name),
        reverse=True,
    )
    for name in ordered[: max(0, delta)]:
        counts[name] += 1
    return counts


def source_path_for_condition(args: argparse.Namespace) -> tuple[Path, str]:
    if args.source_file:
        return args.source_file, args.source_url or str(args.source_file)
    if args.condition == "normal":
        return (
            download(HPA_NORMAL_URL, args.download_dir / "rna_tissue_consensus.tsv.zip", args.force_download),
            HPA_NORMAL_URL,
        )
    return (
        download(HPA_CANCER_URL, args.download_dir / "rna_cancer_sample.tsv.gz", args.force_download),
        HPA_CANCER_URL,
    )


def tissue_rows(conn: sqlite3.Connection, condition: str, tissue_code: str | None, all_tissues: bool) -> list[dict]:
    conn.row_factory = sqlite3.Row
    if tissue_code:
        row = conn.execute(
            "SELECT * FROM tissue_catalog WHERE tissue_code = ?",
            (tissue_code,),
        ).fetchone()
        if not row:
            raise ValueError(f"Unknown tissue code: {tissue_code}")
        return [dict(row)]
    if all_tissues:
        return [
            dict(row)
            for row in conn.execute("SELECT * FROM tissue_catalog ORDER BY display_order, tissue_code")
        ]
    raise ValueError("Specify --tissue-code or --all-tissues.")


def aggregate_expression(
    source_file: Path,
    condition: str,
    tissue_name: str,
    gene_column: str | None,
    tissue_column: str | None,
    tpm_column: str | None,
    gene_symbol_map: dict[str, str] | None = None,
) -> dict[str, float]:
    target_names = set(split_tissue_names(tissue_name))
    if not target_names:
        raise ValueError("Tissue name is empty.")
    sums: dict[str, float] = {}
    counts: dict[str, int] = {}
    with open_text_file(source_file) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"No header found in {source_file}")
        gene_col = gene_column or find_column(
            reader.fieldnames,
            ["Gene name", "Gene Name", "gene_name", "Gene_Symbol", "Gene Symbol", "Gene"],
            ["gene"],
        )
        if tissue_column:
            tissue_col = tissue_column
        elif condition == "normal":
            tissue_col = find_column(reader.fieldnames, ["Tissue", "tissue"], ["tissue"])
        else:
            tissue_col = find_column(reader.fieldnames, ["Cancer", "Cancer type", "cancer"], ["cancer"])
        value_col = tpm_column or find_column(
            reader.fieldnames,
            ["NX", "nTPM", "TPM", "pTPM", "tpm", "Transcripts per million"],
            ["tpm"],
        )
        for row in reader:
            row_tissue = (row.get(tissue_col) or "").strip().lower()
            if row_tissue not in target_names:
                continue
            gene = resolve_gene_symbol(row.get(gene_col, ""), gene_symbol_map)
            tpm = parse_float(row.get(value_col, ""))
            if not gene or tpm is None:
                continue
            sums[gene] = sums.get(gene, 0.0) + tpm
            counts[gene] = counts.get(gene, 0) + 1
    return {gene: sums[gene] / counts[gene] for gene in sums if counts[gene] > 0}


def aggregate_expression_many(
    source_file: Path,
    condition: str,
    target_names_by_code: dict[str, str],
    gene_column: str | None,
    tissue_column: str | None,
    tpm_column: str | None,
    gene_symbol_map: dict[str, str] | None = None,
) -> dict[str, dict[str, float]]:
    alias_to_codes: dict[str, list[str]] = {}
    for tissue_code, tissue_name in target_names_by_code.items():
        names = split_tissue_names(tissue_name)
        if not names:
            raise ValueError(f"Tissue name is empty for {tissue_code}.")
        for name in names:
            alias_to_codes.setdefault(name, []).append(tissue_code)

    sums: dict[str, dict[str, float]] = {code: {} for code in target_names_by_code}
    counts: dict[str, dict[str, int]] = {code: {} for code in target_names_by_code}
    with open_text_file(source_file) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"No header found in {source_file}")
        gene_col = gene_column or find_column(
            reader.fieldnames,
            ["Gene name", "Gene Name", "gene_name", "Gene_Symbol", "Gene Symbol", "Gene"],
            ["gene"],
        )
        if tissue_column:
            tissue_col = tissue_column
        elif condition == "normal":
            tissue_col = find_column(reader.fieldnames, ["Tissue", "tissue"], ["tissue"])
        else:
            tissue_col = find_column(reader.fieldnames, ["Cancer", "Cancer type", "cancer"], ["cancer"])
        value_col = tpm_column or find_column(
            reader.fieldnames,
            ["NX", "nTPM", "TPM", "pTPM", "tpm", "Transcripts per million"],
            ["tpm"],
        )
        processed = 0
        for row in reader:
            processed += 1
            if processed % 5_000_000 == 0:
                print(f"  scanned {processed} {condition} expression rows", flush=True)
            row_tissue = (row.get(tissue_col) or "").strip().lower()
            tissue_codes = alias_to_codes.get(row_tissue)
            if not tissue_codes:
                continue
            gene = resolve_gene_symbol(row.get(gene_col, ""), gene_symbol_map)
            tpm = parse_float(row.get(value_col, ""))
            if not gene or tpm is None:
                continue
            for tissue_code in tissue_codes:
                tissue_sums = sums[tissue_code]
                tissue_counts = counts[tissue_code]
                tissue_sums[gene] = tissue_sums.get(gene, 0.0) + tpm
                tissue_counts[gene] = tissue_counts.get(gene, 0) + 1

    return {
        tissue_code: {
            gene: sums[tissue_code][gene] / counts[tissue_code][gene]
            for gene in sums[tissue_code]
            if counts[tissue_code][gene] > 0
        }
        for tissue_code in target_names_by_code
    }


def insert_profile(
    conn: sqlite3.Connection,
    tissue_code: str,
    condition: str,
    rows: dict[str, float],
    source_name: str,
    source_url: str,
    molecule_total: int,
) -> None:
    if not rows:
        raise ValueError(f"No expression rows found for {tissue_code}/{condition}.")
    conn.execute(
        """
        INSERT INTO expression_profile (
          tissue_code, condition, source_name, source_url, molecule_total, gene_count
        )
        VALUES (?, ?, ?, ?, ?, ?)
        ON CONFLICT(tissue_code, condition) DO UPDATE SET
          source_name = excluded.source_name,
          source_url = excluded.source_url,
          molecule_total = excluded.molecule_total,
          gene_count = excluded.gene_count,
          imported_at = CURRENT_TIMESTAMP
        """,
        (tissue_code, condition, source_name, source_url, molecule_total, len(rows)),
    )
    profile_id = conn.execute(
        "SELECT profile_id FROM expression_profile WHERE tissue_code = ? AND condition = ?",
        (tissue_code, condition),
    ).fetchone()[0]
    conn.execute("DELETE FROM mrna_expression WHERE profile_id = ?", (profile_id,))
    counts = largest_remainder_counts(rows, molecule_total)
    ordered = sorted(rows, key=lambda gene: (-rows[gene], gene))
    conn.executemany(
        """
        INSERT INTO mrna_expression(profile_id, gene_symbol, tpm, virtual_count, expression_rank)
        VALUES (?, ?, ?, ?, ?)
        """,
        [
            (profile_id, gene, rows[gene], counts.get(gene, 0), idx + 1)
            for idx, gene in enumerate(ordered)
        ],
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Import HPA/TCGA mRNA TPM profiles into the SQLite database.")
    parser.add_argument("--db", type=Path, default=DEFAULT_DB)
    parser.add_argument("--condition", choices=["normal", "cancer"], required=True)
    parser.add_argument("--tissue-code")
    parser.add_argument("--all-tissues", action="store_true")
    parser.add_argument("--tissue-name", help="Override the HPA tissue/cancer name for one import.")
    parser.add_argument("--source-file", type=Path)
    parser.add_argument("--source-url")
    parser.add_argument("--download-dir", type=Path, default=DEFAULT_DOWNLOAD_DIR)
    parser.add_argument("--force-download", action="store_true")
    parser.add_argument("--gene-column")
    parser.add_argument("--tissue-column")
    parser.add_argument("--tpm-column")
    parser.add_argument("--molecule-total", type=int, default=100000)
    parser.add_argument("--allow-missing", action="store_true", help="Skip tissues with no matching source rows.")
    parser.add_argument(
        "--acknowledge-third-party-terms",
        action="store_true",
        help="Confirm review of HPA licence/citation and applicable upstream data terms.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not args.acknowledge_third_party_terms:
        raise SystemExit(
            "Review https://www.proteinatlas.org/about/licence and applicable "
            "upstream terms (including TCGA for cancer data), then rerun with "
            "--acknowledge-third-party-terms."
        )
    if not args.db.exists():
        raise SystemExit(f"Database not found: {args.db}. Run scripts/init_db.py first.")
    source_file, source_url = source_path_for_condition(args)
    conn = sqlite3.connect(args.db)
    try:
        targets = tissue_rows(conn, args.condition, args.tissue_code, args.all_tissues)
        tissue_names = {
            target["tissue_code"]: args.tissue_name
            or (target["hpa_normal_name"] if args.condition == "normal" else target["hpa_cancer_name"])
            for target in targets
        }
        gene_symbol_map = None
        if args.condition == "cancer" and not args.gene_column:
            gene_symbol_map = load_hpa_gene_symbol_map(args.download_dir, args.force_download)
            print(f"Loaded {len(gene_symbol_map)} Ensembl-to-symbol mappings for cancer RNA profiles.")
        aggregated = aggregate_expression_many(
            source_file,
            args.condition,
            tissue_names,
            args.gene_column,
            args.tissue_column,
            args.tpm_column,
            gene_symbol_map,
        )
        for target in targets:
            tissue_name = tissue_names[target["tissue_code"]]
            print(f"Importing {target['tissue_code']}/{args.condition} from {tissue_name}")
            rows = aggregated[target["tissue_code"]]
            if not rows and args.allow_missing:
                print(
                    f"  WARNING: no expression rows found for {target['tissue_code']}/{args.condition}; skipped",
                    flush=True,
                )
                continue
            insert_profile(
                conn,
                target["tissue_code"],
                args.condition,
                rows,
                f"HPA {args.condition} RNA ({tissue_name})",
                source_url,
                args.molecule_total,
            )
            conn.commit()
            print(f"  inserted {len(rows)} genes")
    finally:
        conn.close()


if __name__ == "__main__":
    main()
