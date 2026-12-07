"""Unified Human Small-RNA / AQ-seq / AGO2-IP Token & QC-Artifact Resolver (`R-05`, `R-06`).

Shared identically by `parse_mirna_table` (`ngs`, `aqseq`, `microarray`) and
`_parse_ago2_ip_table_preserving_denominator` (`ago2_ip`) with zero dependency on `server.*`.

Handles:
1. Sequencing library-prep QC artifacts & exogenous non-human miRBase spike-ins
   (`18nt_marker`, `30nt_marker`, `5p_adapter`, `3p_adapter`, `Unmapped`, `dme-miR-14-5p`, `xtr-miR-427`, etc.)
   without misclassifying genuine unknown human/synthetic guides (e.g. `UNANNOT_SPIKE_X`, `novel-unannotated-guide-x`).
2. Slash-joined paralog clusters (`let-7a/let-7c`, `miR-18a/miR-18b`, `miR-19b-1*/miR-19b-2-5p`,
   `hsa-let-7a-5p/7c-5p`, `hsa-miR-103a-3p/107`, `hsa-miR-106a-5p/17-5p`), splitting counts equally across
   distinct canonical miRBase IDs without count loss or crash.
3. Bartel/miRBase legacy arm-omitted mature stems (`miR-155` -> `hsa-miR-155-5p`, `miR-1` -> `hsa-miR-1-3p`,
   `let-7a` -> `hsa-let-7a-5p`, `miR-124` -> `hsa-miR-124-3p.1`) using within-table companion-arm disambiguation
   followed by conserved major guide arm lookup (`target_prediction` JOIN `targetscan_family_member`).
4. Passenger star-strand notation (`let-7a*` -> `hsa-let-7a-3p`, `miR-17*` -> `hsa-miR-17-3p`,
   `miR-19b-1*` -> `hsa-miR-19b-1-5p`).
5. `.1` major 5'-isomiR catalog fallback (`hsa-miR-101-3p` -> `hsa-miR-101-3p.1`) and miRBase v22->v21
   single-arm precursor fallback (`hsa-miR-137-3p` -> `hsa-miR-137`).
"""
from __future__ import annotations

import re
import sqlite3
import threading
from typing import Any

_QC_ARTIFACT_EXACT: frozenset[str] = frozenset(
    {
        "unmapped",
        "unaligned",
        "ambiguous",
        "no_feature",
        "nofeature",
        "__no_feature",
        "__ambiguous",
        "__too_low_aqual",
        "__not_aligned",
        "__alignment_not_unique",
        "rrna",
        "trna",
        "snorna",
        "snrna",
        "adapter",
        "adapter_dimer",
        "5p_adapter",
        "3p_adapter",
    }
)

_QC_ARTIFACT_RE = re.compile(
    r"^(?:"
    r"\d+nt[_-]?marker"
    r"|(?:5p|3p)[_-]?adapter(?:[_-]?dimer)?"
    r"|adapter[_-]?(?:dimer|spike[_-]?in)"
    r"|(?!hsa-)[a-z]{3}-(?:mir|let|lin|lsy|bantam)[-0-9a-z*./]+"
    r")$",
    re.IGNORECASE,
)

_LOCUS_STEM_RE = re.compile(r"^(hsa-(?:mir|let)-[0-9]+[a-z]*)-([0-9]+)$", re.IGNORECASE)

_RESOLVER_META_BY_ALIAS_ID: dict[int, tuple[frozenset[str], frozenset[str]]] = {}
_RESOLVER_META_LOCK = threading.Lock()


def register_alias_map_metadata(
    alias_map: dict[str, Any],
    catalog_canonicals: set[str] | frozenset[str],
    conserved_major_guides: set[str] | frozenset[str],
) -> None:
    """Associate `(catalog_canonicals, conserved_major_guides)` with a cached `alias_map` instance."""
    with _RESOLVER_META_LOCK:
        if len(_RESOLVER_META_BY_ALIAS_ID) >= 32:
            _RESOLVER_META_BY_ALIAS_ID.pop(next(iter(_RESOLVER_META_BY_ALIAS_ID)), None)
        _RESOLVER_META_BY_ALIAS_ID[id(alias_map)] = (
            frozenset(catalog_canonicals),
            frozenset(conserved_major_guides),
        )


def query_catalog_and_major_guides(conn: sqlite3.Connection) -> tuple[frozenset[str], frozenset[str]]:
    """Read human `mirna_catalog` canonicals and conserved TargetScan major guide arms from `conn`."""
    cat_set: set[str] = set()
    has_cat = conn.execute(
        "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'mirna_catalog'"
    ).fetchone()
    if has_cat:
        for r in conn.execute("SELECT canonical_name FROM mirna_catalog WHERE canonical_name GLOB 'hsa-*'"):
            if r[0]:
                cat_set.add(str(r[0]).strip())
    major_set: set[str] = set()
    has_tp = conn.execute(
        "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'target_prediction'"
    ).fetchone()
    has_tfm = conn.execute(
        "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'targetscan_family_member'"
    ).fetchone()
    if has_tp and has_tfm:
        for r in conn.execute(
            "SELECT DISTINCT canonical_name FROM targetscan_family_member "
            "WHERE canonical_name GLOB 'hsa-*' "
            "AND targetscan_family IN (SELECT DISTINCT targetscan_family FROM target_prediction)"
        ):
            if r[0]:
                major_set.add(str(r[0]).strip())
    return frozenset(cat_set), frozenset(major_set)


def _norm_key(value: str) -> str:
    v = value.strip().lower().replace("_", "-")
    return re.sub(r"\s+", "", v)


def _candidate_keys(raw_name: str) -> list[str]:
    key = _norm_key(raw_name)
    candidates = [key]
    if key.startswith("hsa-"):
        candidates.append(key[4:])
    else:
        candidates.append(f"hsa-{key}")
    candidates.append(key.replace("mir-", "mir"))
    candidates.append(key.replace("mir", "mir-"))
    seen: set[str] = set()
    out: list[str] = []
    for item in candidates:
        if item and item not in seen:
            out.append(item)
            seen.add(item)
    return out


def is_sequencing_qc_artifact_token(raw_label: str) -> bool:
    """Return True iff `raw_label` is a library-prep marker/adapter/aligner bin or non-human miRBase spike-in."""
    clean = raw_label.strip()
    if not clean:
        return False
    low_u = clean.lower().replace(" ", "_")
    if low_u in _QC_ARTIFACT_EXACT:
        return True
    low_h = clean.lower().replace(" ", "_")
    return bool(_QC_ARTIFACT_RE.match(low_h))


def expand_slash_paralog_tokens(raw_label: str) -> list[str]:
    """Expand slash-joined miRNA clusters (`let-7a/let-7c`, `hsa-let-7a-5p/7c-5p`, `hsa-miR-103a-3p/107`)."""
    parts = [p.strip() for p in raw_label.strip().split("/") if p.strip()]
    if len(parts) <= 1:
        return parts
    out = [parts[0]]
    p0_low = parts[0].lower().replace("_", "-")
    if "let-" in p0_low:
        pref = "hsa-let-" if p0_low.startswith("hsa-") else "let-"
    elif "mir-" in p0_low:
        pref = "hsa-miR-" if p0_low.startswith("hsa-") else "miR-"
    else:
        pref = ""
    for p in parts[1:]:
        pl = p.lower().replace("_", "-")
        if pl.startswith(("hsa-", "mir-", "let-")):
            out.append(p)
        elif pref and pl[0].isdigit():
            out.append(pref + p)
        else:
            out.append(p)
    return out


def _lookup_alias_set(key: str, alias_map: dict[str, tuple[str, ...] | str]) -> set[str]:
    hit = alias_map.get(key)
    if hit is None:
        return set()
    return {hit} if isinstance(hit, str) else set(hit)


def _resolve_single_subtoken(
    sub_token: str,
    alias_map: dict[str, tuple[str, ...] | str],
    major_guides: frozenset[str],
    table_raw_lower: set[str] | None,
) -> list[str]:
    t = sub_token.strip()
    if not t:
        return []
    # Explicit non-human organism prefix (e.g. `mmu-miR-test-5p`) must NEVER fall through to `hsa-` prefixing!
    t_norm_pre = _norm_key(t.rstrip("*"))
    if re.match(r"^(?!hsa-)[a-z]{3}-(?:mir|let|lin|lsy|bantam)-", t_norm_pre):
        return []

    is_star = t.endswith("*")
    if is_star:
        t = t[:-1].strip()
    if not t:
        return []

    if not is_star:
        for ck in _candidate_keys(t):
            if ck in alias_map:
                mapped = alias_map[ck]
                return [mapped] if isinstance(mapped, str) else list(mapped)
        # `.1` major 5'-isomiR fallback (e.g. `hsa-miR-101-3p` -> `hsa-miR-101-3p.1`)
        for ck in _candidate_keys(t):
            dot1 = f"{ck}.1"
            if dot1 in alias_map:
                mapped = alias_map[dot1]
                return [mapped] if isinstance(mapped, str) else list(mapped)

    tl = _norm_key(t)
    hsa_tl = f"hsa-{tl}" if (not tl.startswith("hsa-") and tl.startswith(("mir-", "let-"))) else tl

    # miRBase v22 -> v21 single-arm precursor fallback (e.g. `hsa-miR-137-3p` -> `hsa-miR-137` when only bare stem exists)
    if not is_star and (hsa_tl.endswith("-5p") or hsa_tl.endswith("-3p")):
        bare_stem = hsa_tl[:-3]
        opp_arm = f"{bare_stem}-3p" if hsa_tl.endswith("-5p") else f"{bare_stem}-5p"
        opp_in_table = bool(
            table_raw_lower is not None
            and (opp_arm in table_raw_lower or (opp_arm.startswith("hsa-") and opp_arm[4:] in table_raw_lower))
        )
        if not opp_in_table and bare_stem in alias_map and opp_arm not in alias_map:
            mapped = alias_map[bare_stem]
            return [mapped] if isinstance(mapped, str) else list(mapped)

    # Bartel / legacy arm-omitted stem or passenger `*` resolution
    c5 = _lookup_alias_set(f"{hsa_tl}-5p", alias_map) | _lookup_alias_set(f"{hsa_tl}-5p.1", alias_map)
    c3 = _lookup_alias_set(f"{hsa_tl}-3p", alias_map) | _lookup_alias_set(f"{hsa_tl}-3p.1", alias_map)
    m_loc = _LOCUS_STEM_RE.match(hsa_tl)
    if m_loc and not (c5 and c3):
        stem_base, loc_num = m_loc.group(1), m_loc.group(2)
        c5 = (
            c5
            | _lookup_alias_set(f"{stem_base}-{loc_num}-5p", alias_map)
            | _lookup_alias_set(f"{stem_base}-{loc_num}-5p.1", alias_map)
            | _lookup_alias_set(f"{stem_base}-5p", alias_map)
            | _lookup_alias_set(f"{stem_base}-5p.1", alias_map)
        )
        c3 = (
            c3
            | _lookup_alias_set(f"{stem_base}-{loc_num}-3p", alias_map)
            | _lookup_alias_set(f"{stem_base}-{loc_num}-3p.1", alias_map)
            | _lookup_alias_set(f"{stem_base}-3p", alias_map)
            | _lookup_alias_set(f"{stem_base}-3p.1", alias_map)
        )

    if is_star:
        if m_loc:
            loc5 = _lookup_alias_set(f"{m_loc.group(1)}-{m_loc.group(2)}-5p", alias_map)
            loc3 = _lookup_alias_set(f"{m_loc.group(1)}-{m_loc.group(2)}-3p", alias_map)
            if loc5 and not loc3:
                return sorted(loc5)
            if loc3 and not loc5:
                return sorted(loc3)
        tp5 = {x for x in c5 if x in major_guides}
        tp3 = {x for x in c3 if x in major_guides}
        if tp5 and not tp3 and c3:
            return sorted(c3)
        if tp3 and not tp5 and c5:
            return sorted(c5)
        if c3 and not c5:
            return sorted(c3)
        if c5 and not c3:
            return sorted(c5)
        return sorted(c3) if c3 else sorted(c5)

    if c5 and not c3:
        return sorted(c5)
    if c3 and not c5:
        return sorted(c3)
    if c5 and c3:
        if table_raw_lower is not None:
            short_tl = hsa_tl[4:] if hsa_tl.startswith("hsa-") else hsa_tl
            has_3p = (f"{hsa_tl}-3p" in table_raw_lower) or (f"{short_tl}-3p" in table_raw_lower)
            has_5p = (f"{hsa_tl}-5p" in table_raw_lower) or (f"{short_tl}-5p" in table_raw_lower)
            if has_3p and not has_5p:
                return sorted(c5)
            if has_5p and not has_3p:
                return sorted(c3)
        tp5 = {x for x in c5 if x in major_guides}
        tp3 = {x for x in c3 if x in major_guides}
        if tp5 and not tp3:
            return sorted(tp5)
        if tp3 and not tp5:
            return sorted(tp3)
        return sorted(c5 | c3)
    return []


def resolve_human_mirna_token(
    raw_name: str,
    alias_map: dict[str, tuple[str, ...] | str],
    *,
    conn: sqlite3.Connection | None = None,
    table_raw_lower: set[str] | None = None,
) -> tuple[list[str], bool]:
    """Resolve a raw miRNA label (including slash paralogs, arm-omitted Bartel stems, and `*` strands) to canonical IDs."""
    clean = raw_name.strip()
    if not clean or is_sequencing_qc_artifact_token(clean):
        fallback = clean if _norm_key(clean).startswith("hsa-") else f"hsa-{clean}"
        return ([fallback] if clean else []), False

    with _RESOLVER_META_LOCK:
        meta = _RESOLVER_META_BY_ALIAS_ID.get(id(alias_map))
    if meta is not None:
        _cat_set, major_guides = meta
    elif conn is not None:
        cat_s, maj_s = query_catalog_and_major_guides(conn)
        register_alias_map_metadata(alias_map, cat_s, maj_s)
        major_guides = maj_s
    else:
        major_guides = frozenset()

    sub_tokens = expand_slash_paralog_tokens(clean)
    resolved: list[str] = []
    for st in sub_tokens:
        resolved.extend(_resolve_single_subtoken(st, alias_map, major_guides, table_raw_lower))
    unique_resolved = list(dict.fromkeys(resolved))
    if unique_resolved:
        return unique_resolved, True

    fallback = clean
    if not _norm_key(fallback).startswith("hsa-"):
        fallback = f"hsa-{fallback}"
    return [fallback], False
