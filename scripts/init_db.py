#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import math
import sqlite3
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DB = ROOT / "data" / "reference.sqlite"
SCHEMA = ROOT / "sql" / "schema.sql"
TISSUES = ROOT / "data" / "tissues.tsv"


def name_key(value: str) -> str:
    return value.strip().lower().replace("_", "-").replace(" ", "")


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


def apply_schema(conn: sqlite3.Connection) -> None:
    conn.executescript(SCHEMA.read_text(encoding="utf-8"))


def seed_tissues(conn: sqlite3.Connection) -> None:
    with TISSUES.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            conn.execute(
                """
                INSERT INTO tissue_catalog (
                  tissue_code, display_name, hpa_normal_name, hpa_cancer_name,
                  display_order, notes
                )
                VALUES (?, ?, ?, ?, ?, ?)
                ON CONFLICT(tissue_code) DO UPDATE SET
                  display_name = excluded.display_name,
                  hpa_normal_name = excluded.hpa_normal_name,
                  hpa_cancer_name = excluded.hpa_cancer_name,
                  display_order = excluded.display_order,
                  notes = excluded.notes
                """,
                (
                    row["tissue_code"],
                    row["display_name"],
                    row["hpa_normal_name"],
                    row["hpa_cancer_name"],
                    int(row["display_order"]),
                    row.get("notes", ""),
                ),
            )


def add_mirna(conn: sqlite3.Connection, canonical: str, sequence: str, aliases: list[str]) -> None:
    conn.execute(
        """
        INSERT INTO mirna_catalog(canonical_name, sequence, source)
        VALUES (?, ?, 'demo')
        ON CONFLICT(canonical_name) DO UPDATE SET sequence = excluded.sequence
        """,
        (canonical, sequence),
    )
    all_aliases = {canonical, canonical[4:] if canonical.startswith("hsa-") else canonical, *aliases}
    for alias in all_aliases:
        conn.execute(
            """
            INSERT OR REPLACE INTO mirna_name_map(alias_key, canonical_name, original_alias, source)
            VALUES (?, ?, ?, 'demo')
            """,
            (name_key(alias), canonical, alias),
        )
    conn.execute(
        """
        INSERT OR IGNORE INTO mirna_sequence_map(sequence, canonical_name, source)
        VALUES (?, ?, 'demo miRBase sequence')
        """,
        (sequence, canonical),
    )


def add_family(conn: sqlite3.Connection, canonical: str, family: str) -> None:
    conn.execute(
        """
        INSERT OR IGNORE INTO targetscan_family_member(canonical_name, targetscan_family, source)
        VALUES (?, ?, 'demo')
        """,
        (canonical, family),
    )


def add_prediction(
    conn: sqlite3.Connection,
    family: str,
    gene: str,
    weighted_context_score: float,
    percentile: float,
) -> None:
    conn.execute(
        """
        INSERT OR REPLACE INTO target_prediction (
          targetscan_family, gene_symbol, context_score, context_score_percentile,
          weighted_context_score, weighted_context_score_percentile, site_count, source
        )
        VALUES (?, ?, ?, ?, ?, ?, 1, 'demo')
        """,
        (family, gene, weighted_context_score, percentile, weighted_context_score, percentile),
    )


def add_expression_profile(
    conn: sqlite3.Connection,
    tissue_code: str,
    condition: str,
    source_name: str,
    rows: dict[str, float],
    molecule_total: int = 100000,
) -> None:
    conn.execute(
        """
        INSERT INTO expression_profile (
          tissue_code, condition, source_name, source_url, molecule_total, gene_count
        )
        VALUES (?, ?, ?, '', ?, ?)
        ON CONFLICT(tissue_code, condition) DO UPDATE SET
          source_name = excluded.source_name,
          molecule_total = excluded.molecule_total,
          gene_count = excluded.gene_count,
          imported_at = CURRENT_TIMESTAMP
        """,
        (tissue_code, condition, source_name, molecule_total, len(rows)),
    )
    profile_id = conn.execute(
        "SELECT profile_id FROM expression_profile WHERE tissue_code = ? AND condition = ?",
        (tissue_code, condition),
    ).fetchone()[0]
    conn.execute("DELETE FROM mrna_expression WHERE profile_id = ?", (profile_id,))
    counts = largest_remainder_counts(rows, molecule_total)
    ordered = sorted(rows, key=lambda gene: (-rows[gene], gene))
    ranks = {gene: idx + 1 for idx, gene in enumerate(ordered)}
    conn.executemany(
        """
        INSERT INTO mrna_expression(profile_id, gene_symbol, tpm, virtual_count, expression_rank)
        VALUES (?, ?, ?, ?, ?)
        """,
        [
            (profile_id, gene, rows[gene], counts.get(gene, 0), ranks[gene])
            for gene in ordered
        ],
    )


def seed_demo_data(conn: sqlite3.Connection) -> None:
    # These identifiers, sequences, gene symbols, scores, and expression values
    # are intentionally synthetic. The MIT-licensed demo must not embed or imply
    # redistribution of TargetScan, miRBase, MirGeneDB, HPA, or TCGA records.
    demo_mirnas = {
        "hsa-miR-demo-a-5p": ("ACGUACGUACGUACGUACGUAC", ["miR-demo-a-5p"]),
        "hsa-miR-demo-b-5p": ("UGCAUGCAUGCAUGCAUGCAUG", ["miR-demo-b-5p"]),
        "hsa-miR-demo-c-3p": ("AACCGGUUAACCGGUUAACCGG", ["miR-demo-c-3p"]),
        "hsa-miR-demo-d-5p": ("UUGGAACCUUGGAACCUUGGAA", ["miR-demo-d-5p"]),
    }
    families = {
        "hsa-miR-demo-a-5p": "demo-family-a",
        "hsa-miR-demo-b-5p": "demo-family-b",
        "hsa-miR-demo-c-3p": "demo-family-c",
        "hsa-miR-demo-d-5p": "demo-family-d",
    }
    for canonical, (sequence, aliases) in demo_mirnas.items():
        add_mirna(conn, canonical, sequence, aliases)
        add_family(conn, canonical, families[canonical])

    predictions = [
        ("demo-family-a", "DEMO_GENE_01", -0.48, 99),
        ("demo-family-a", "DEMO_GENE_02", -0.31, 95),
        ("demo-family-a", "DEMO_GENE_03", -0.27, 92),
        ("demo-family-a", "DEMO_GENE_04", -0.42, 98),
        ("demo-family-b", "DEMO_GENE_05", -0.34, 96),
        ("demo-family-b", "DEMO_GENE_06", -0.29, 91),
        ("demo-family-b", "DEMO_GENE_02", -0.24, 88),
        ("demo-family-c", "DEMO_GENE_07", -0.32, 94),
        ("demo-family-c", "DEMO_GENE_05", -0.23, 84),
        ("demo-family-d", "DEMO_GENE_08", -0.39, 98),
        ("demo-family-d", "DEMO_GENE_09", -0.25, 90),
        ("demo-family-d", "DEMO_GENE_10", -0.21, 82),
    ]
    for family, gene, score, percentile in predictions:
        add_prediction(conn, family, gene, score, percentile)

    normal_liver = {
        "DEMO_GENE_11": 9000,
        "DEMO_GENE_12": 4200,
        "DEMO_GENE_13": 2100,
        "DEMO_GENE_01": 310,
        "DEMO_GENE_02": 280,
        "DEMO_GENE_05": 220,
        "DEMO_GENE_08": 180,
        "DEMO_GENE_09": 150,
        "DEMO_GENE_10": 95,
        "DEMO_GENE_04": 70,
        "DEMO_GENE_03": 65,
        "DEMO_GENE_07": 42,
        "DEMO_GENE_06": 35,
    }
    cancer_liver = {
        "DEMO_GENE_11": 2600,
        "DEMO_GENE_12": 900,
        "DEMO_GENE_13": 700,
        "DEMO_GENE_02": 740,
        "DEMO_GENE_10": 520,
        "DEMO_GENE_09": 410,
        "DEMO_GENE_01": 390,
        "DEMO_GENE_03": 340,
        "DEMO_GENE_05": 190,
        "DEMO_GENE_08": 160,
        "DEMO_GENE_04": 120,
        "DEMO_GENE_07": 80,
        "DEMO_GENE_06": 25,
    }
    add_expression_profile(conn, "liver", "normal", "demo liver normal profile", normal_liver)
    add_expression_profile(conn, "liver", "cancer", "demo liver cancer profile", cancer_liver)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Create the SQLite reference database.")
    parser.add_argument("--db", type=Path, default=DEFAULT_DB)
    parser.add_argument("--with-demo-data", action="store_true")
    parser.add_argument("--reset", action="store_true", help="Delete the existing database first.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.db.parent.mkdir(parents=True, exist_ok=True)
    if args.reset and args.db.exists():
        args.db.unlink()
    conn = sqlite3.connect(args.db)
    try:
        apply_schema(conn)
        seed_tissues(conn)
        if args.with_demo_data:
            seed_demo_data(conn)
        conn.commit()
    finally:
        conn.close()
    print(f"Initialized {args.db}")


if __name__ == "__main__":
    main()
