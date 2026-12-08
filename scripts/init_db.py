#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import math
import sqlite3
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
_IN_SITE_PACKAGES = ("site-packages" in ROOT.parts) or ("dist-packages" in ROOT.parts) or (Path(__file__).resolve().parent.name == "_scripts")
DEFAULT_DB = (Path.cwd() / "data" / "reference.sqlite") if _IN_SITE_PACKAGES else (ROOT / "data" / "reference.sqlite")
SCHEMA = (
    (ROOT / "sql" / "schema.sql")
    if (ROOT / "sql" / "schema.sql").is_file()
    else (
        (ROOT / "_resources" / "sql" / "schema.sql")
        if (ROOT / "_resources" / "sql" / "schema.sql").is_file()
        else (ROOT / "mirage_core" / "_resources" / "sql" / "schema.sql")
    )
)
TISSUES = (
    (ROOT / "data" / "tissues.tsv")
    if (ROOT / "data" / "tissues.tsv").is_file()
    else (
        (ROOT / "_resources" / "data" / "tissues.tsv")
        if (ROOT / "_resources" / "data" / "tissues.tsv").is_file()
        else (ROOT / "mirage_core" / "_resources" / "data" / "tissues.tsv")
    )
)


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


LN2 = math.log(2.0)


def compute_weighted_cs_from_air(context_score: float, site_air: float) -> float:
    """TargetScan forward site formula: WCS = log2(1 + AIR * (2^CS - 1))."""
    u = max(0.0, min(1.0, float(site_air)))
    c = float(context_score)
    if u <= 0.0 or c >= 0.0:
        return 0.0 if u <= 0.0 else c * u
    prod = u * math.expm1(c * LN2)
    if prod <= -1.0 + 1e-15:
        return c
    return math.log1p(prod) / LN2


def apply_schema(conn: sqlite3.Connection) -> None:
    conn.executescript(SCHEMA.read_text(encoding="utf-8"))
    existing_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(target_prediction)").fetchall()}
    migrations = [
        ("agarwal_cwcs", "REAL"),
        ("representative_transcript_id", "TEXT NOT NULL DEFAULT ''"),
        ("site_type_summary", "TEXT NOT NULL DEFAULT ''"),
        ("utr_span", "TEXT NOT NULL DEFAULT ''"),
        ("mean_isoform_ratio", "REAL NOT NULL DEFAULT 1.0"),
    ]
    for col_name, col_def in migrations:
        if col_name not in existing_cols:
            conn.execute(f"ALTER TABLE target_prediction ADD COLUMN {col_name} {col_def}")
    tx_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(target_transcript_prediction)").fetchall()}
    if tx_cols and "agarwal_cwcs" not in tx_cols:
        conn.execute("ALTER TABLE target_transcript_prediction ADD COLUMN agarwal_cwcs REAL")
    bs_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(target_binding_site)").fetchall()}
    for col_name, col_def in [
        ("air_source", "TEXT NOT NULL DEFAULT 'targetscan_expm1_inverted'"),
        ("air_rounding_uncertainty", "REAL NOT NULL DEFAULT 0.0"),
    ]:
        if bs_cols and col_name not in bs_cols:
            conn.execute(f"ALTER TABLE target_binding_site ADD COLUMN {col_name} {col_def}")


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
    site_count: int = 1,
    representative_transcript_id: str = "",
    site_type_summary: str = "",
    utr_span: str = "",
    mean_isoform_ratio: float = 1.0,
) -> None:
    conn.execute(
        """
        INSERT OR REPLACE INTO target_prediction (
          targetscan_family, gene_symbol, context_score, context_score_percentile,
          weighted_context_score, weighted_context_score_percentile, site_count,
          representative_transcript_id, site_type_summary, utr_span, mean_isoform_ratio, source
        )
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 'demo')
        """,
        (
            family,
            gene,
            weighted_context_score,
            percentile,
            weighted_context_score,
            percentile,
            site_count,
            representative_transcript_id,
            site_type_summary,
            utr_span,
            mean_isoform_ratio,
        ),
    )


def add_binding_site(
    conn: sqlite3.Connection,
    family: str,
    gene: str,
    transcript_id: str,
    utr_start: int,
    utr_end: int,
    site_type: str,
    context_score: float,
    weighted_context_score: float | None = None,
    default_site_air: float = 1.0,
    predicted_ln_kd: float | None = None,
    air_source: str = "explicit_or_demo",
    air_rounding_uncertainty: float = 0.0,
) -> None:
    eff_w = (
        weighted_context_score
        if weighted_context_score is not None
        else round(compute_weighted_cs_from_air(context_score, default_site_air), 6)
    )
    bs_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(target_binding_site)").fetchall()}
    if "air_source" in bs_cols:
        conn.execute(
            """
            INSERT OR REPLACE INTO target_binding_site (
              targetscan_family, gene_symbol, transcript_id, utr_start, utr_end,
              site_type, context_score, weighted_context_score, default_site_air,
              air_source, air_rounding_uncertainty, predicted_ln_kd, source
            )
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 'demo')
            """,
            (
                family,
                gene,
                transcript_id,
                int(utr_start),
                int(utr_end),
                site_type,
                float(context_score),
                float(eff_w),
                float(default_site_air),
                str(air_source),
                float(air_rounding_uncertainty),
                float(predicted_ln_kd) if predicted_ln_kd is not None else None,
            ),
        )
    else:
        conn.execute(
            """
            INSERT OR REPLACE INTO target_binding_site (
              targetscan_family, gene_symbol, transcript_id, utr_start, utr_end,
              site_type, context_score, weighted_context_score, default_site_air, predicted_ln_kd, source
            )
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 'demo')
            """,
            (
                family,
                gene,
                transcript_id,
                int(utr_start),
                int(utr_end),
                site_type,
                float(context_score),
                float(eff_w),
                float(default_site_air),
                float(predicted_ln_kd) if predicted_ln_kd is not None else None,
            ),
        )


def add_guide_binding_site(
    conn: sqlite3.Connection,
    canonical_name: str,
    family: str,
    gene: str,
    transcript_id: str,
    utr_start: int,
    utr_end: int,
    site_type: str,
    context_score: float,
    weighted_context_score: float | None = None,
    default_site_air: float = 1.0,
    predicted_ln_kd: float | None = None,
    air_source: str = "explicit_or_demo",
    air_rounding_uncertainty: float = 0.0,
    affinity_source: str | None = None,
) -> None:
    eff_w = (
        weighted_context_score
        if weighted_context_score is not None
        else round(compute_weighted_cs_from_air(context_score, default_site_air), 6)
    )
    aff_src = affinity_source or (
        "targetscan_kd_biochemical" if predicted_ln_kd is not None else "targetscan_context_score_fallback"
    )
    conn.execute(
        """
        INSERT OR REPLACE INTO target_guide_binding_site (
          canonical_name, targetscan_family, gene_symbol, transcript_id, utr_start, utr_end,
          site_type, context_score, weighted_context_score, default_site_air,
          air_source, air_rounding_uncertainty, predicted_ln_kd, affinity_source, source
        )
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 'demo')
        """,
        (
            canonical_name,
            family,
            gene,
            transcript_id,
            int(utr_start),
            int(utr_end),
            site_type,
            float(context_score),
            float(eff_w),
            float(default_site_air),
            str(air_source),
            float(air_rounding_uncertainty),
            float(predicted_ln_kd) if predicted_ln_kd is not None else None,
            str(aff_src),
        ),
    )
    conn.execute(
        """
        INSERT OR REPLACE INTO target_physical_site (
          gene_symbol, transcript_id, utr_start, utr_end,
          default_site_air, air_source, air_rounding_uncertainty, source
        )
        VALUES (?, ?, ?, ?, ?, ?, ?, 'demo')
        """,
        (
            gene,
            transcript_id,
            int(utr_start),
            int(utr_end),
            float(default_site_air),
            str(air_source),
            float(air_rounding_uncertainty),
        ),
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
        "hsa-miR-demo-iso-3p.1": ("UGUAGUGUUUCCUACUUUAUGGA", ["miR-demo-iso-3p.1"]),
        "hsa-miR-demo-iso-3p.2": ("GUAGUGUUUCCUACUUUAUGGA", ["miR-demo-iso-3p.2"]),
    }
    families = {
        "hsa-miR-demo-a-5p": "demo-family-a",
        "hsa-miR-demo-b-5p": "demo-family-b",
        "hsa-miR-demo-c-3p": "demo-family-c",
        "hsa-miR-demo-d-5p": "demo-family-d",
        "hsa-miR-demo-iso-3p.1": "demo-family-iso-1",
        "hsa-miR-demo-iso-3p.2": "demo-family-iso-2",
    }
    for canonical, (sequence, aliases) in demo_mirnas.items():
        add_mirna(conn, canonical, sequence, aliases)
        add_family(conn, canonical, families[canonical])

    predictions = [
        ("demo-family-a", "DEMO_GENE_01", -0.92, 99, 3),
        ("demo-family-a", "DEMO_GENE_02", -0.31, 95, 1),
        ("demo-family-a", "DEMO_GENE_03", -0.27, 92, 1),
        ("demo-family-a", "DEMO_GENE_04", -0.68, 98, 2),
        ("demo-family-b", "DEMO_GENE_05", -0.58, 96, 2),
        ("demo-family-b", "DEMO_GENE_06", -0.29, 91, 1),
        ("demo-family-b", "DEMO_GENE_02", -0.24, 88, 1),
        ("demo-family-c", "DEMO_GENE_07", -0.52, 94, 2),
        ("demo-family-c", "DEMO_GENE_05", -0.23, 84, 1),
        ("demo-family-d", "DEMO_GENE_08", -0.64, 98, 2),
        ("demo-family-d", "DEMO_GENE_09", -0.25, 90, 1),
        ("demo-family-d", "DEMO_GENE_10", -0.21, 82, 1),
        ("demo-family-iso-1", "DEMO_GENE_01", -0.74, 98, 2),
        ("demo-family-iso-1", "DEMO_GENE_03", -0.41, 93, 1),
        ("demo-family-iso-2", "DEMO_GENE_06", -0.78, 98, 2),
        ("demo-family-iso-2", "DEMO_GENE_07", -0.46, 94, 1),
    ]
    for family, gene, score, percentile, site_count in predictions:
        add_prediction(conn, family, gene, score, percentile, site_count)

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
