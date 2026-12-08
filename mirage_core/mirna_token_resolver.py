"""Unified Human Small-RNA / AQ-seq / AGO2-IP Token & QC-Artifact Resolver (`R-05`, `R-06`, `G-03`).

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
5. `.1` major 5'-isomiR catalog fallback (`hsa-miR-101-3p` -> `hsa-miR-101-3p.1`), miRBase v22+/v23.1 GFF3
   locus-infixed arm names (`hsa-miR-1-2-3p` -> `hsa-miR-1-3p`, `hsa-miR-194-1-5p` -> `hsa-miR-194-5p`),
   and arm-verified miRBase v22->v21 bare-stem resolution (`hsa-miR-107-3p` -> `hsa-miR-107`,
   `hsa-miR-320a-3p` -> `hsa-miR-320a`, `hsa-miR-421-3p` -> `hsa-miR-421`, without merging passenger arms).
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
_LOCUS_ARM_RE = re.compile(r"^(hsa-(?:mir|let)-[0-9]+[a-z]*)-([0-9]+)-(5p|3p(?:\.[0-9]+)?)$", re.IGNORECASE)

# Sequence-verified miRBase v21->v23 arm identity for single-stem TargetScan IDs not in MirGeneDB legacy map (`G-03`)
_STATIC_BARE_STEM_VERIFIED_ARMS: dict[str, str] = {
    "hsa-mir-107": "3p",
    "hsa-mir-133b": "3p",
    "hsa-mir-137": "3p",
    "hsa-mir-147b": "3p",
    "hsa-mir-151b": "5p",
    "hsa-mir-184": "3p",
    "hsa-mir-190b": "5p",
    "hsa-mir-206": "3p",
    "hsa-mir-217": "5p",
    "hsa-mir-23c": "3p",
    "hsa-mir-302e": "5p",
    "hsa-mir-320a": "3p",
    "hsa-mir-320b": "3p",
    "hsa-mir-320c": "3p",
    "hsa-mir-320d": "3p",
    "hsa-mir-326": "3p",
    "hsa-mir-346": "5p",
    "hsa-mir-375": "3p",
    "hsa-mir-378b": "3p",
    "hsa-mir-378c": "5p",
    "hsa-mir-378d": "5p",
    "hsa-mir-378e": "3p",
    "hsa-mir-378f": "3p",
    "hsa-mir-378h": "5p",
    "hsa-mir-378i": "5p",
    "hsa-mir-421": "3p",
    "hsa-mir-422a": "5p",
    "hsa-mir-429": "3p",
    "hsa-mir-448": "3p",
    "hsa-mir-449a": "5p",
    "hsa-mir-451a": "5p",
    "hsa-mir-496": "3p",
    "hsa-mir-520b": "3p",
    "hsa-mir-520e": "3p",
    "hsa-mir-543": "3p",
    "hsa-mir-544a": "3p",
    "hsa-mir-551a": "3p",
    "hsa-mir-577": "5p",
    "hsa-mir-760": "3p",
    "hsa-mir-802": "5p",
}

_RESOLVER_META_BY_ALIAS_ID: dict[int, tuple[frozenset[str], frozenset[str], dict[str, str]]] = {}
_RESOLVER_META_LOCK = threading.Lock()


def register_alias_map_metadata(
    alias_map: dict[str, Any],
    catalog_canonicals: set[str] | frozenset[str],
    conserved_major_guides: set[str] | frozenset[str],
    bare_stem_arms: dict[str, str] | None = None,
) -> None:
    """Associate `(catalog_canonicals, conserved_major_guides, bare_stem_arms)` with a cached `alias_map` instance."""
    merged_arms = dict(_STATIC_BARE_STEM_VERIFIED_ARMS)
    if bare_stem_arms:
        merged_arms.update({str(k).lower(): str(v).lower() for k, v in bare_stem_arms.items()})
    with _RESOLVER_META_LOCK:
        if len(_RESOLVER_META_BY_ALIAS_ID) >= 32:
            _RESOLVER_META_BY_ALIAS_ID.pop(next(iter(_RESOLVER_META_BY_ALIAS_ID)), None)
        _RESOLVER_META_BY_ALIAS_ID[id(alias_map)] = (
            frozenset(catalog_canonicals),
            frozenset(conserved_major_guides),
            merged_arms,
        )


def query_catalog_and_major_guides(conn: sqlite3.Connection) -> tuple[frozenset[str], frozenset[str], dict[str, str]]:
    """Read human `mirna_catalog` canonicals, conserved TargetScan major guide arms, and single-stem arm identities."""
    cat_set: set[str] = set()
    bare_arms: dict[str, str] = dict(_STATIC_BARE_STEM_VERIFIED_ARMS)
    has_cat = conn.execute(
        "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'mirna_catalog'"
    ).fetchone()
    if has_cat:
        try:
            cat_rows = conn.execute("SELECT canonical_name, arm FROM mirna_catalog WHERE canonical_name GLOB 'hsa-*'").fetchall()
        except sqlite3.OperationalError:
            cat_rows = conn.execute("SELECT canonical_name, NULL FROM mirna_catalog WHERE canonical_name GLOB 'hsa-*'").fetchall()
        for r in cat_rows:
            if r[0]:
                cn = str(r[0]).strip()
                cat_set.add(cn)
                if len(r) > 1 and r[1] in ("5p", "3p") and not cn.lower().endswith(("-5p", "-3p")):
                    bare_arms[cn.lower().split(".", 1)[0]] = str(r[1])
    has_leg = conn.execute(
        "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'mirna_legacy_name_map'"
    ).fetchone()
    if has_leg:
        arm_votes: dict[str, set[str]] = {}
        for r in conn.execute("SELECT canonical_name, original_alias FROM mirna_legacy_name_map WHERE canonical_name GLOB 'hsa-*'"):
            cn = str(r[0] or "").strip().lower()
            oa = str(r[1] or "").strip().lower()
            if not cn or cn.endswith(("-5p", "-3p")):
                continue
            stem_k = cn.split(".", 1)[0]
            if oa.endswith("_5p"):
                arm_votes.setdefault(stem_k, set()).add("5p")
            elif oa.endswith("_3p"):
                arm_votes.setdefault(stem_k, set()).add("3p")
        for sk, vset in arm_votes.items():
            if len(vset) == 1:
                bare_arms[sk] = next(iter(vset))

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
    return frozenset(cat_set), frozenset(major_set), bare_arms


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
    bare_stem_arms: dict[str, str] | None = None,
) -> list[str]:
    t = sub_token.strip()
    if not t:
        return []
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
        for ck in _candidate_keys(t):
            dot1 = f"{ck}.1"
            if dot1 in alias_map:
                mapped = alias_map[dot1]
                return [mapped] if isinstance(mapped, str) else list(mapped)

    tl = _norm_key(t)
    hsa_tl = f"hsa-{tl}" if (not tl.startswith("hsa-") and tl.startswith(("mir-", "let-"))) else tl

    # G-03a: miRBase v22/v23.1 GFF3 locus-infixed arm names (e.g. `hsa-miR-1-2-3p` -> `hsa-miR-1-3p`,
    # `hsa-miR-194-1-5p` -> `hsa-miR-194-5p`, `hsa-miR-101-2-3p` -> `hsa-miR-101-3p.1`)
    if not is_star:
        m_loc_arm = _LOCUS_ARM_RE.match(hsa_tl)
        if m_loc_arm:
            stem_base, _loc_n, arm_sfx = m_loc_arm.group(1), m_loc_arm.group(2), m_loc_arm.group(3)
            for cand_la in (f"{stem_base}-{arm_sfx}", f"{stem_base}-{arm_sfx}.1"):
                if cand_la in alias_map:
                    mapped = alias_map[cand_la]
                    return [mapped] if isinstance(mapped, str) else list(mapped)
            # Also check if stripped locus stem resolves via arm-verified bare stem (e.g. `hsa-mir-320b-1-3p` -> `hsa-mir-320b`)
            hsa_tl = f"{stem_base}-{arm_sfx}"

    # G-03b: miRBase v22+ -> v21 single-arm precursor resolution (`hsa-miR-107-3p` -> `hsa-miR-107`,
    # `hsa-miR-320a-3p` -> `hsa-miR-320a`, `hsa-miR-137-3p` -> `hsa-miR-137`)
    if not is_star and (hsa_tl.endswith("-5p") or hsa_tl.endswith("-3p")):
        req_arm = hsa_tl[-2:]
        bare_stem = hsa_tl[:-3]
        opp_arm = f"{bare_stem}-3p" if req_arm == "5p" else f"{bare_stem}-5p"
        bare_cand = bare_stem if bare_stem in alias_map else (f"{bare_stem}.1" if f"{bare_stem}.1" in alias_map else "")
        if bare_cand and opp_arm not in alias_map:
            known_arm = (bare_stem_arms or _STATIC_BARE_STEM_VERIFIED_ARMS).get(bare_stem)
            if known_arm is not None:
                # Exact arm verification: map ONLY the true guide arm; reject passenger arm cleanly!
                if known_arm == req_arm:
                    mapped = alias_map[bare_cand]
                    return [mapped] if isinstance(mapped, str) else list(mapped)
            else:
                opp_in_table = bool(
                    table_raw_lower is not None
                    and (opp_arm in table_raw_lower or (opp_arm.startswith("hsa-") and opp_arm[4:] in table_raw_lower))
                )
                if not opp_in_table:
                    mapped = alias_map[bare_cand]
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
    if meta is None and conn is not None:
        cat_s, maj_s, bare_arms = query_catalog_and_major_guides(conn)
        register_alias_map_metadata(alias_map, cat_s, maj_s, bare_arms)
        meta = (cat_s, maj_s, bare_arms)
    major_guides = meta[1] if meta is not None else frozenset()
    bare_arms_map = meta[2] if meta is not None else _STATIC_BARE_STEM_VERIFIED_ARMS

    sub_tokens = expand_slash_paralog_tokens(clean)
    resolved: list[str] = []
    seen: set[str] = set()
    for sub in sub_tokens:
        for cid in _resolve_single_subtoken(sub, alias_map, major_guides, table_raw_lower, bare_arms_map):
            if cid not in seen:
                resolved.append(cid)
                seen.add(cid)

    if resolved:
        return resolved, True
    fallback = clean if _norm_key(clean).startswith("hsa-") else f"hsa-{clean}"
    return [fallback], False
