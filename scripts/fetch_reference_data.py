#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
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
TARGETSCAN_NONCONSERVED_SCORES = (
    "https://www.targetscan.org/vert_80/vert_80_data_download/"
    "Predicted_Targets_Context_Scores.nonconserved_predictions.txt.zip"
)
GUIDE_SPECIFIC_3PRIME_COMP_TYPES: frozenset[str] = frozenset(
    {"-2", "-3", "3prime_comp_2", "3prime_comp_3"}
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


def compute_site_air_from_targetscan_scores(
    context_score: float,
    weighted_context_score: float,
    *,
    rounding_half_ulp: float = 0.0005,
) -> tuple[float, str, float]:
    """Invert TargetScan's site formula WCS = log2(1 + AIR * (2^CS - 1)) via expm1, with rounding uncertainty."""
    c = float(context_score)
    w = float(weighted_context_score)
    if c >= -1e-4:
        air_unid = 0.0 if (c < 0.0 and abs(w) <= 1e-9) else 1.0
        return air_unid, "unidentifiable_near_zero_cs", 1.0
    denom = math.expm1(c * LN2)
    numer = math.expm1(min(0.0, max(c, w)) * LN2)
    air_pt = min(1.0, max(0.0, numer / denom))
    if rounding_half_ulp <= 0.0:
        return round(air_pt, 6), "targetscan_expm1_inverted", 0.0
    c_corners = (c - rounding_half_ulp, min(-1e-7, c + rounding_half_ulp))
    w_corners = (w - rounding_half_ulp, min(0.0, w + rounding_half_ulp))
    corner_airs: list[float] = []
    for c_try in c_corners:
        d_try = math.expm1(c_try * LN2)
        if d_try >= -1e-12:
            corner_airs.extend([0.0, 1.0])
            continue
        for w_try in w_corners:
            w_clamped = min(0.0, max(c_try, w_try))
            corner_airs.append(min(1.0, max(0.0, math.expm1(w_clamped * LN2) / d_try)))
    ci_width = round(max(corner_airs) - min(corner_airs), 6) if corner_airs else 1.0
    src = "targetscan_expm1_low_precision_small_cs" if ci_width > 0.25 else "targetscan_expm1_inverted"
    return round(air_pt, 6), src, ci_width


def compute_agarwal_cwcs(site_cs_and_air: list[tuple[int, float, float]]) -> float:
    """Agarwal et al. (eLife 2015) isoform-partitioned cumulative weighted context++ score along a 3'UTR."""
    if not site_cs_and_air:
        return 0.0
    ordered = sorted(site_cs_and_air, key=lambda item: (item[0], -item[2]))
    mono_airs: list[float] = []
    running_min = 1.0
    for _end_pos, _cs, air_v in ordered:
        running_min = min(running_min, max(0.0, min(1.0, float(air_v))))
        mono_airs.append(running_min)
    surv_total = 1.0 - mono_airs[0]
    cum_cs = 0.0
    for idx, (_end_pos, cs_v, _air_raw) in enumerate(ordered):
        cum_cs += min(0.0, float(cs_v))
        next_air = mono_airs[idx + 1] if (idx + 1) < len(ordered) else 0.0
        share_k = max(0.0, mono_airs[idx] - next_air)
        if share_k > 0.0:
            surv_total += share_k * math.pow(2.0, max(-30.0, cum_cs))
    if surv_total <= 1e-12:
        return max(-30.0, cum_cs)
    return round(math.log2(min(1.0, surv_total)), 6)


def _load_direct_air_overrides(direct_air_tsv: Path | None) -> dict[tuple[str, str, int], float]:
    """Optional direct 3P-seq / APA site-AIR table keyed by (gene_symbol, transcript_base, utr_end) or (gene_symbol, '', utr_end)."""
    if direct_air_tsv is None or not direct_air_tsv.exists():
        return {}
    out: dict[tuple[str, str, int], float] = {}
    with open_text_file(direct_air_tsv) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            return out
        g_col = find_column(reader.fieldnames, ["gene_symbol", "Gene_Symbol", "Gene Symbol"], ["gene"])
        e_col = find_column(reader.fieldnames, ["utr_end", "UTR end", "UTR_end", "end"], ["end"])
        a_col = find_column(reader.fieldnames, ["air", "AIR", "site_air", "affected_isoform_ratio"], ["air"])
        tx_col: str | None = None
        try:
            tx_col = find_column(reader.fieldnames, ["transcript_id", "Transcript ID"], ["transcript"])
        except ValueError:
            tx_col = None
        for r in reader:
            gn = (r.get(g_col) or "").strip()
            ue_s = (r.get(e_col) or "").strip()
            av = as_float(r.get(a_col, ""))
            if gn and ue_s.isdigit() and av is not None:
                tx_b = (r.get(tx_col) or "").strip().split(".", 1)[0] if tx_col else ""
                air_clamped = round(max(0.0, min(1.0, av)), 6)
                out[(gn, tx_b, int(ue_s))] = air_clamped
                if (gn, "", int(ue_s)) not in out:
                    out[(gn, "", int(ue_s))] = air_clamped
    return out


def import_targetscan_predictions(
    conn: sqlite3.Connection,
    download_dir: Path,
    force: bool,
    *,
    direct_air_tsv: Path | None = None,
    include_nonconserved: bool = False,
    nonconserved_max_context_score: float = -0.10,
) -> None:
    """Import human TargetScan predictions into a two-layer physical-site + guide-specific affinity schema."""
    pred_archives: list[tuple[Path, bool]] = [
        (download(TARGETSCAN_CONTEXT_SCORES, download_dir / "targetscan_context_scores.txt.zip", force), False)
    ]
    if include_nonconserved:
        pred_archives.append(
            (
                download(
                    TARGETSCAN_NONCONSERVED_SCORES,
                    download_dir / "targetscan_nonconserved_context_scores.txt.zip",
                    force,
                ),
                True,
            )
        )
    direct_air_map = _load_direct_air_overrides(direct_air_tsv)
    processed = 0
    unmapped_mirnas: set[str] = set()
    canonical_cache: dict[str, str | None] = {}
    family_cache: dict[str, list[str]] = {}
    SITE_TYPE_LABELS = {
        "3": "8mer",
        "2": "7mer-m8",
        "1": "7mer-A1",
        "4": "6mer",
        "-2": "3prime_comp_2",
        "-3": "3prime_comp_3",
    }
    per_transcript_sites: dict[tuple[str, str, str], dict[str, object]] = {}
    physical_sites: dict[tuple[str, str, int, int], tuple[float, float, str, float]] = {}
    raw_guide_sites: list[tuple[str, list[str], str, str, int, int, str, float, float, float | None]] = []

    for path, is_nonconserved_archive in pred_archives:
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
            transcript_col: str | None = None
            try:
                transcript_col = find_column(
                    reader.fieldnames,
                    ["Transcript ID", "Transcript_ID", "transcript_id"],
                    ["transcript"],
                )
            except ValueError:
                transcript_col = None
            site_type_col: str | None = None
            try:
                site_type_col = find_column(reader.fieldnames, ["Site Type", "Site_Type", "site_type"], ["site", "type"])
            except ValueError:
                site_type_col = None
            utr_start_col: str | None = None
            utr_end_col: str | None = None
            try:
                utr_start_col = find_column(reader.fieldnames, ["UTR_start", "UTR start", "utr_start"], ["utr", "start"])
                utr_end_col = find_column(reader.fieldnames, ["UTR end", "UTR_end", "utr_end"], ["utr", "end"])
            except ValueError:
                utr_start_col = None
                utr_end_col = None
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
            rel_kd_col: str | None = None
            try:
                rel_kd_col = find_column(
                    reader.fieldnames,
                    ["Predicted relative KD", "predicted_relative_kd", "relative_kd"],
                    ["relative", "kd"],
                )
            except ValueError:
                rel_kd_col = None

            for row in reader:
                if row.get(species_col, "").strip() != "9606":
                    continue
                mirna = row.get(mirna_col, "").strip()
                gene = row.get(gene_col, "").strip()
                if not mirna or not gene:
                    continue
                ctx = as_float(row.get(context_col, ""))
                if is_nonconserved_archive and (ctx is None or ctx > nonconserved_max_context_score):
                    continue
                if mirna not in canonical_cache:
                    canonical_cache[mirna] = canonical_for_alias(conn, mirna)
                    family_cache[mirna] = targetscan_families_for_alias(conn, mirna)
                can_mir = canonical_cache[mirna]
                fams_mir = family_cache[mirna]
                if not can_mir or not fams_mir:
                    unmapped_mirnas.add(mirna)
                    continue
                if can_mir not in family_cache:
                    family_cache[can_mir] = fams_mir
                transcript = row.get(transcript_col, "").strip() if transcript_col else ""
                raw_st = row.get(site_type_col, "").strip() if site_type_col else ""
                st_label = SITE_TYPE_LABELS.get(raw_st, raw_st) if raw_st else ""
                is_guide_only_3prime_comp = st_label in GUIDE_SPECIFIC_3PRIME_COMP_TYPES or raw_st in GUIDE_SPECIFIC_3PRIME_COMP_TYPES
                u_start = row.get(utr_start_col, "").strip() if utr_start_col else ""
                u_end = row.get(utr_end_col, "").strip() if utr_end_col else ""
                ctx_pct = as_float(row.get(context_pct_col, ""))
                weighted = as_float(row.get(weighted_col, ""))
                weighted_pct = as_float(row.get(weighted_pct_col, ""))
                rel_kd = as_float(row.get(rel_kd_col, "")) if rel_kd_col else None
                row_site_air = 1.0
                if u_start.isdigit() and u_end.isdigit() and ctx is not None:
                    us_int = int(u_start)
                    ue_int = int(u_end)
                    eff_w_site = weighted if weighted is not None else ctx
                    tx_b = transcript.split(".", 1)[0] if transcript else ""
                    direct_override = direct_air_map.get((gene, tx_b, ue_int), direct_air_map.get((gene, "", ue_int)))
                    if direct_override is not None:
                        s_air, s_src, s_unc = direct_override, "direct_3p_seq_air", 0.0
                        abs_c_rank = 1e9
                    else:
                        s_air, s_src, s_unc = compute_site_air_from_targetscan_scores(ctx, eff_w_site)
                        abs_c_rank = abs(ctx)
                    row_site_air = s_air
                    pkey = (gene, transcript, us_int, ue_int)
                    prev_phys = physical_sites.get(pkey)
                    if prev_phys is None or abs_c_rank > prev_phys[0]:
                        physical_sites[pkey] = (abs_c_rank, s_air, s_src, s_unc)
                    raw_guide_sites.append(
                        (can_mir, fams_mir, gene, transcript, us_int, ue_int, st_label, ctx, eff_w_site, rel_kd)
                    )
                elif ctx is not None:
                    eff_w_site = weighted if weighted is not None else ctx
                    row_site_air, _, _ = compute_site_air_from_targetscan_scores(ctx, eff_w_site)

                processed += 1
                if processed % 100000 == 0:
                    print(f"  processed {processed} human TargetScan rows")

                # Paralog-specific 3'-compensatory sites (`-2`/`-3`) are stored in `target_guide_binding_site` ONLY;
                # never pool them into seed-family-wide `target_prediction`!
                if is_guide_only_3prime_comp:
                    continue

                key = (can_mir, transcript, gene)
                acc = per_transcript_sites.get(key)
                if acc is None:
                    acc = {
                        "count": 0,
                        "has_ctx": False,
                        "ctx_sum": 0.0,
                        "max_ctx_pct": 0.0,
                        "has_w": False,
                        "w_sum": 0.0,
                        "max_w_pct": 0.0,
                        "site_types": {},
                        "spans": [],
                        "site_cs_air": [],
                    }
                    per_transcript_sites[key] = acc
                acc["count"] = int(acc["count"]) + 1  # type: ignore[arg-type]
                if ctx is not None:
                    acc["has_ctx"] = True
                    acc["ctx_sum"] = float(acc["ctx_sum"]) + ctx  # type: ignore[arg-type]
                    ue_for_cwcs = int(u_end) if u_end.isdigit() else int(acc["count"])  # type: ignore[arg-type]
                    acc["site_cs_air"].append((ue_for_cwcs, ctx, row_site_air))  # type: ignore[attr-defined]
                if ctx_pct is not None and ctx_pct > float(acc["max_ctx_pct"]):  # type: ignore[arg-type]
                    acc["max_ctx_pct"] = ctx_pct
                effective_w = weighted if weighted is not None else ctx
                if effective_w is not None:
                    acc["has_w"] = True
                    acc["w_sum"] = float(acc["w_sum"]) + effective_w  # type: ignore[arg-type]
                if weighted_pct is not None and weighted_pct > float(acc["max_w_pct"]):  # type: ignore[arg-type]
                    acc["max_w_pct"] = weighted_pct
                if st_label:
                    st_map = acc["site_types"]  # type: ignore[assignment]
                    st_map[st_label] = int(st_map.get(st_label, 0)) + 1  # type: ignore[index]
                if u_start and u_end:
                    spans_list = acc["spans"]  # type: ignore[assignment]
                    span_str = f"{u_start}-{u_end}"
                    if len(spans_list) < 6 and span_str not in spans_list:  # type: ignore[arg-type]
                        spans_list.append(span_str)  # type: ignore[attr-defined]

    if unmapped_mirnas:
        examples = ", ".join(sorted(unmapped_mirnas)[:20])
        raise ValueError(
            f"{len(unmapped_mirnas)} human TargetScan miRBase IDs had no direct family mapping: {examples}"
        )

    best_by_family_site: dict[
        tuple[str, str, str, int, int],
        tuple[tuple[float, float], tuple[object, ...]],
    ] = {}
    best_by_guide_site: dict[
        tuple[str, str, str, int, int],
        tuple[tuple[float, float], tuple[object, ...]],
    ] = {}
    for can_mir, fams_mir, gene, transcript, us_int, ue_int, st_label, ctx, eff_w_site, rel_kd in raw_guide_sites:
        _abs_c, phys_air, phys_air_src, phys_air_unc = physical_sites[(gene, transcript, us_int, ue_int)]
        aff_src = "targetscan_kd_biochemical" if rel_kd is not None else "targetscan_context_score_fallback"
        rk_site = (rel_kd if rel_kd is not None else 999.0, eff_w_site)
        g_key = (can_mir, gene, transcript, us_int, ue_int)
        cur_g = best_by_guide_site.get(g_key)
        if cur_g is None or rk_site < cur_g[0]:
            best_by_guide_site[g_key] = (
                rk_site,
                (
                    can_mir,
                    fams_mir[0],
                    gene,
                    transcript,
                    us_int,
                    ue_int,
                    st_label,
                    ctx,
                    eff_w_site,
                    phys_air,
                    phys_air_src,
                    phys_air_unc,
                    rel_kd,
                    aff_src,
                ),
            )
        if st_label not in GUIDE_SPECIFIC_3PRIME_COMP_TYPES:
            for fam_s in fams_mir:
                s_key = (fam_s, gene, transcript, us_int, ue_int)
                cur_s = best_by_family_site.get(s_key)
                fam_rk = (eff_w_site, rel_kd if rel_kd is not None else 999.0)
                if cur_s is None or fam_rk < cur_s[0]:
                    best_by_family_site[s_key] = (
                        fam_rk,
                        (
                            fam_s,
                            gene,
                            transcript,
                            us_int,
                            ue_int,
                            st_label,
                            ctx,
                            eff_w_site,
                            phys_air,
                            phys_air_src,
                            phys_air_unc,
                            rel_kd,
                        ),
                    )

    best_by_family_gene: dict[
        tuple[str, str],
        tuple[tuple[float, float, float, int], tuple[object, ...]],
    ] = {}
    best_by_family_tx_gene: dict[
        tuple[str, str, str],
        tuple[tuple[float, float, float, int], tuple[object, ...]],
    ] = {}
    applied = 0
    for (can_mir, transcript, gene), acc in per_transcript_sites.items():
        site_count = int(acc["count"])  # type: ignore[arg-type]
        ctx_sum = round(float(acc["ctx_sum"]), 6) if acc["has_ctx"] else None  # type: ignore[arg-type]
        ctx_pct = float(acc["max_ctx_pct"]) if float(acc["max_ctx_pct"]) > 0 else None  # type: ignore[arg-type]
        w_sum = round(float(acc["w_sum"]), 6) if acc["has_w"] else None  # type: ignore[arg-type]
        w_pct = float(acc["max_w_pct"]) if float(acc["max_w_pct"]) > 0 else None  # type: ignore[arg-type]
        st_map = acc["site_types"]  # type: ignore[assignment]
        st_summary = ";".join(
            f"{k}:{st_map[k]}"
            for k in sorted(st_map, key=lambda x: (0 if x == "8mer" else (1 if x == "7mer-m8" else 2), x))
        )
        utr_span = ";".join(acc["spans"])  # type: ignore[arg-type]
        site_cs_air_list: list[tuple[int, float, float]] = acc["site_cs_air"]  # type: ignore[assignment]
        if site_cs_air_list:
            abs_cs_tot = sum(abs(float(x[1])) for x in site_cs_air_list)
            iso_ratio = round(
                (sum(abs(float(x[1])) * float(x[2]) for x in site_cs_air_list) / abs_cs_tot)
                if abs_cs_tot > 1e-12
                else (sum(float(x[2]) for x in site_cs_air_list) / len(site_cs_air_list)),
                4,
            )
            ag_cwcs: float | None = compute_agarwal_cwcs(site_cs_air_list)
        else:
            iso_ratio = 1.0
            ag_cwcs = w_sum
        rank_key = (
            w_sum if w_sum is not None else (ctx_sum if ctx_sum is not None else 999.0),
            ctx_sum if ctx_sum is not None else 999.0,
            -(w_pct if w_pct is not None else (ctx_pct or 0.0)),
            -site_count,
        )
        for family in family_cache[can_mir]:
            fg_key = (family, gene)
            applied += 1
            current = best_by_family_gene.get(fg_key)
            if current is None or rank_key < current[0]:
                best_by_family_gene[fg_key] = (
                    rank_key,
                    (
                        family,
                        gene,
                        ctx_sum,
                        ctx_pct,
                        w_sum,
                        w_pct,
                        ag_cwcs,
                        site_count,
                        transcript,
                        st_summary,
                        utr_span,
                        iso_ratio,
                    ),
                )
            if transcript:
                ftg_key = (family, transcript, gene)
                cur_tx = best_by_family_tx_gene.get(ftg_key)
                if cur_tx is None or rank_key < cur_tx[0]:
                    best_by_family_tx_gene[ftg_key] = (
                        rank_key,
                        (family, transcript, gene, ctx_sum, w_sum, ag_cwcs, site_count, st_summary, utr_span, iso_ratio),
                    )

    existing_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(target_prediction)").fetchall()}
    for col_name, col_def in [
        ("agarwal_cwcs", "REAL"),
        ("representative_transcript_id", "TEXT NOT NULL DEFAULT ''"),
        ("site_type_summary", "TEXT NOT NULL DEFAULT ''"),
        ("utr_span", "TEXT NOT NULL DEFAULT ''"),
        ("mean_isoform_ratio", "REAL NOT NULL DEFAULT 1.0"),
    ]:
        if col_name not in existing_cols:
            conn.execute(f"ALTER TABLE target_prediction ADD COLUMN {col_name} {col_def}")

    conn.execute(
        """
        CREATE TABLE IF NOT EXISTS target_transcript_prediction (
          targetscan_family TEXT NOT NULL,
          transcript_id TEXT NOT NULL,
          gene_symbol TEXT NOT NULL,
          context_score REAL,
          weighted_context_score REAL,
          agarwal_cwcs REAL,
          site_count INTEGER NOT NULL DEFAULT 1,
          site_type_summary TEXT NOT NULL DEFAULT '',
          utr_span TEXT NOT NULL DEFAULT '',
          mean_isoform_ratio REAL NOT NULL DEFAULT 1.0,
          source TEXT NOT NULL DEFAULT 'TargetScanHuman 8.0',
          PRIMARY KEY (targetscan_family, transcript_id, gene_symbol)
        )
        """
    )
    tx_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(target_transcript_prediction)").fetchall()}
    if "agarwal_cwcs" not in tx_cols:
        conn.execute("ALTER TABLE target_transcript_prediction ADD COLUMN agarwal_cwcs REAL")

    conn.executemany(
        """
        INSERT INTO target_prediction (
          targetscan_family, gene_symbol, context_score, context_score_percentile,
          weighted_context_score, weighted_context_score_percentile, agarwal_cwcs, site_count,
          representative_transcript_id, site_type_summary, utr_span, mean_isoform_ratio, source
        )
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 'TargetScanHuman 8.0')
        ON CONFLICT(targetscan_family, gene_symbol) DO UPDATE SET
          context_score = excluded.context_score,
          context_score_percentile = excluded.context_score_percentile,
          weighted_context_score = excluded.weighted_context_score,
          weighted_context_score_percentile = excluded.weighted_context_score_percentile,
          agarwal_cwcs = excluded.agarwal_cwcs,
          site_count = excluded.site_count,
          representative_transcript_id = excluded.representative_transcript_id,
          site_type_summary = excluded.site_type_summary,
          utr_span = excluded.utr_span,
          mean_isoform_ratio = excluded.mean_isoform_ratio,
          source = excluded.source
        """,
        [item[1] for item in best_by_family_gene.values()],
    )
    if best_by_family_tx_gene:
        conn.executemany(
            """
            INSERT INTO target_transcript_prediction (
              targetscan_family, transcript_id, gene_symbol, context_score,
              weighted_context_score, agarwal_cwcs, site_count, site_type_summary, utr_span, mean_isoform_ratio, source
            )
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 'TargetScanHuman 8.0')
            ON CONFLICT(targetscan_family, transcript_id, gene_symbol) DO UPDATE SET
              context_score = excluded.context_score,
              weighted_context_score = excluded.weighted_context_score,
              agarwal_cwcs = excluded.agarwal_cwcs,
              site_count = excluded.site_count,
              site_type_summary = excluded.site_type_summary,
              utr_span = excluded.utr_span,
              mean_isoform_ratio = excluded.mean_isoform_ratio,
              source = excluded.source
            """,
            [item[1] for item in best_by_family_tx_gene.values()],
        )

    conn.execute(
        """
        CREATE TABLE IF NOT EXISTS target_physical_site (
          gene_symbol TEXT NOT NULL,
          transcript_id TEXT NOT NULL,
          utr_start INTEGER NOT NULL,
          utr_end INTEGER NOT NULL,
          default_site_air REAL NOT NULL DEFAULT 1.0,
          air_source TEXT NOT NULL DEFAULT 'targetscan_expm1_inverted',
          air_rounding_uncertainty REAL NOT NULL DEFAULT 0.0,
          source TEXT NOT NULL DEFAULT 'TargetScanHuman 8.0',
          PRIMARY KEY (gene_symbol, transcript_id, utr_start, utr_end)
        )
        """
    )
    conn.execute("CREATE INDEX IF NOT EXISTS idx_target_physical_site_gene ON target_physical_site(gene_symbol)")
    if physical_sites:
        conn.executemany(
            """
            INSERT OR REPLACE INTO target_physical_site (
              gene_symbol, transcript_id, utr_start, utr_end,
              default_site_air, air_source, air_rounding_uncertainty, source
            )
            VALUES (?, ?, ?, ?, ?, ?, ?, 'TargetScanHuman 8.0')
            """,
            [
                (g_p, tx_p, us_p, ue_p, vals_p[1], vals_p[2], vals_p[3])
                for (g_p, tx_p, us_p, ue_p), vals_p in physical_sites.items()
            ],
        )

    conn.execute(
        """
        CREATE TABLE IF NOT EXISTS target_binding_site (
          targetscan_family TEXT NOT NULL,
          gene_symbol TEXT NOT NULL,
          transcript_id TEXT NOT NULL,
          utr_start INTEGER NOT NULL,
          utr_end INTEGER NOT NULL,
          site_type TEXT NOT NULL DEFAULT '',
          context_score REAL NOT NULL,
          weighted_context_score REAL NOT NULL,
          default_site_air REAL NOT NULL DEFAULT 1.0,
          air_source TEXT NOT NULL DEFAULT 'targetscan_expm1_inverted',
          air_rounding_uncertainty REAL NOT NULL DEFAULT 0.0,
          predicted_ln_kd REAL,
          source TEXT NOT NULL DEFAULT 'TargetScanHuman 8.0',
          PRIMARY KEY (targetscan_family, gene_symbol, transcript_id, utr_start, utr_end)
        )
        """
    )
    bs_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(target_binding_site)").fetchall()}
    for col_name, col_def in [
        ("air_source", "TEXT NOT NULL DEFAULT 'targetscan_expm1_inverted'"),
        ("air_rounding_uncertainty", "REAL NOT NULL DEFAULT 0.0"),
    ]:
        if col_name not in bs_cols:
            conn.execute(f"ALTER TABLE target_binding_site ADD COLUMN {col_name} {col_def}")
    conn.execute("CREATE INDEX IF NOT EXISTS idx_target_binding_site_fam_gene ON target_binding_site(targetscan_family, gene_symbol)")
    conn.execute("CREATE INDEX IF NOT EXISTS idx_target_binding_site_gene_coord ON target_binding_site(gene_symbol, utr_start, utr_end)")
    if best_by_family_site:
        conn.executemany(
            """
            INSERT OR REPLACE INTO target_binding_site (
              targetscan_family, gene_symbol, transcript_id, utr_start, utr_end,
              site_type, context_score, weighted_context_score, default_site_air,
              air_source, air_rounding_uncertainty, predicted_ln_kd, source
            )
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 'TargetScanHuman 8.0')
            """,
            [item[1] for item in best_by_family_site.values()],
        )

    conn.execute(
        """
        CREATE TABLE IF NOT EXISTS target_guide_binding_site (
          canonical_name TEXT NOT NULL,
          targetscan_family TEXT NOT NULL,
          gene_symbol TEXT NOT NULL,
          transcript_id TEXT NOT NULL,
          utr_start INTEGER NOT NULL,
          utr_end INTEGER NOT NULL,
          site_type TEXT NOT NULL DEFAULT '',
          context_score REAL NOT NULL,
          weighted_context_score REAL NOT NULL,
          default_site_air REAL NOT NULL DEFAULT 1.0,
          air_source TEXT NOT NULL DEFAULT 'targetscan_expm1_inverted',
          air_rounding_uncertainty REAL NOT NULL DEFAULT 0.0,
          predicted_ln_kd REAL,
          affinity_source TEXT NOT NULL DEFAULT 'targetscan_kd_biochemical',
          source TEXT NOT NULL DEFAULT 'TargetScanHuman 8.0',
          PRIMARY KEY (canonical_name, gene_symbol, transcript_id, utr_start, utr_end)
        )
        """
    )
    conn.execute("CREATE INDEX IF NOT EXISTS idx_target_guide_binding_site_mirna_gene ON target_guide_binding_site(canonical_name, gene_symbol)")
    conn.execute("CREATE INDEX IF NOT EXISTS idx_target_guide_binding_site_gene_coord ON target_guide_binding_site(gene_symbol, utr_start, utr_end)")
    if best_by_guide_site:
        conn.executemany(
            """
            INSERT OR REPLACE INTO target_guide_binding_site (
              canonical_name, targetscan_family, gene_symbol, transcript_id, utr_start, utr_end,
              site_type, context_score, weighted_context_score, default_site_air,
              air_source, air_rounding_uncertainty, predicted_ln_kd, affinity_source, source
            )
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 'TargetScanHuman 8.0')
            """,
            [item[1] for item in best_by_guide_site.values()],
        )

    pair_count = conn.execute("SELECT COUNT(*) FROM target_prediction").fetchone()[0]
    print(
        f"Processed {processed} human TargetScan prediction rows; "
        f"aggregated {applied} multi-site transcript records into {pair_count} unique family-gene pairs "
        f"({len(physical_sites)} physical sites, {len(best_by_guide_site)} guide-specific site rows)."
    )


def reset_mirna_reference(conn: sqlite3.Connection) -> None:
    """Replace the miRNA/TargetScan reference atomically while preserving mRNA profiles."""
    tables = {str(r[0]) for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
    for tbl in ("target_guide_binding_site", "target_physical_site", "target_binding_site", "target_transcript_prediction"):
        if tbl in tables:
            conn.execute(f"DELETE FROM {tbl}")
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
        "--direct-air-tsv",
        type=Path,
        default=None,
        help="Optional TSV of direct 3P-seq / APA site AIR values (gene_symbol, transcript_id, utr_end, air).",
    )
    parser.add_argument(
        "--include-nonconserved",
        action="store_true",
        help="Optionally ingest TargetScan non-conserved human predictions covering all 2,064 seed families.",
    )
    parser.add_argument(
        "--nonconserved-max-context-score",
        type=float,
        default=-0.10,
        help="Maximum context++ score cutoff when --include-nonconserved is enabled (default: -0.10).",
    )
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
        import_targetscan_predictions(
            conn,
            args.download_dir,
            args.force_download,
            direct_air_tsv=args.direct_air_tsv,
            include_nonconserved=bool(args.include_nonconserved),
            nonconserved_max_context_score=float(args.nonconserved_max_context_score),
        )
        verify_targetscan_reference(conn)
        conn.commit()
    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()


if __name__ == "__main__":
    main()
