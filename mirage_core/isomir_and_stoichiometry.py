"""Precursor-conserving 5'-isomiR seed rewiring, 3'UTR sequence scanning, stoichiometry sweeps & tie-aware rank metrics."""
from __future__ import annotations

from collections import Counter
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import sqlite3
from typing import Any
import uuid

from mirage_core._runtime import engine_proxy as _ec

__all__ = [
    '_EXPERIMENTAL_SITE_TYPE_PRIORS',
    '_RNA_REVCOMP_TABLE',
    '_align_5p_cleavage_shift',
    '_annotate_verified_db_sites_on_utr_profiles',
    '_average_ranks',
    '_classify_db_gene_affinity_source',
    '_derive_shifted_seed_sites_for_pair',
    '_normalize_canonical_site_type_label',
    '_normalize_custom_mature_sequence',
    '_parse_experimental_isomir_sites',
    '_parse_optional_chimera_reads',
    '_resolve_experimental_site_affinity',
    '_rna_revcomp',
    '_scan_canonical_mirna_hits_in_utr',
    '_spearman_corr_pure',
    'compute_standard_average_precision',
    'compute_tie_aware_roc_auc',
    'compute_tie_aware_topk_metrics',
    'consolidate_gene_utr_sequence_isoforms',
    'discover_verified_isomir_catalog',
    'isomir_precursor_arm_key',
    'isomir_weights',
    'parse_utr_sequences_payload',
    'percentage_value',
    'run_option_isomir',
    'run_option_stoichiometry_sensitivity',
    'scan_utr_sequences_for_mirna_sites',
    'verify_5p_isomir_relationship',
]

def percentage_value(value: Any, label: str) -> int:
    parsed = int(value)
    allowed = {0, 10, 20, 30, 40, 50}
    if parsed not in allowed:
        raise ValueError(f"{label} must be one of 0, 10, 20, 30, 40, 50.")
    return parsed


def isomir_precursor_arm_key(canonical_name: str) -> str:
    """Return normalized precursor+arm identifier stripping .1/.2/.3 or |+1/_iso+1/-iso5p+1 5'-isomiR isoform suffixes."""
    s = canonical_name.strip().lower()
    return re.sub(
        r"(?:[|_](?:5p[_-]?)?iso(?:mir)?(?:[_-]?5p)?[_+-]*\d+|-(?:iso(?:mir)?(?:[_-]?5p)?|5p[_-]iso(?:mir)?)[_+-]*\d+|\|[+-]?\d+|\.\d+)$",
        "",
        s,
    )


def _align_5p_cleavage_shift(seq_orig: str, seq_cand: str) -> tuple[int | None, int]:
    """Check if seq_cand arises from seq_orig by a +/-1..3 nt 5' cleavage shift with identical internal core."""
    s0 = seq_orig.strip().upper().replace("T", "U")
    sc = seq_cand.strip().upper().replace("T", "U")
    if len(s0) < 15 or len(sc) < 15:
        return None, 0
    for shift in (1, -1, 2, -2, 3, -3):
        if shift > 0:
            overlap = min(len(s0) - shift, len(sc))
            if overlap >= 14 and s0[shift : shift + overlap] == sc[:overlap]:
                return shift, overlap
        else:
            off = -shift
            overlap = min(len(s0), len(sc) - off)
            if overlap >= 14 and s0[:overlap] == sc[off : off + overlap]:
                return shift, overlap
    return None, 0


def _normalize_custom_mature_sequence(raw_seq: Any, label: str) -> str | None:
    if raw_seq is None:
        return None
    s_clean = str(raw_seq).strip().upper().replace("T", "U")
    if not s_clean:
        return None
    if len(s_clean) < 18 or len(s_clean) > 30 or any(ch not in {"A", "C", "G", "U"} for ch in s_clean):
        raise ValueError(f"{label} must be an 18..30 nt mature RNA sequence over A/C/G/U/T.")
    return s_clean


def verify_5p_isomir_relationship(
    conn: sqlite3.Connection,
    original_canonical: str,
    candidate_canonical: str,
    *,
    original_sequence_override: str | None = None,
    candidate_sequence_override: str | None = None,
    allow_unindexed_candidate: bool = False,
) -> dict[str, Any]:
    """Validate that candidate_canonical is a genuine same-precursor 5'-cleavage isomiR of original_canonical."""
    if original_canonical == candidate_canonical:
        raise ValueError("originalMirna and 5' isomiR candidate must be distinct.")

    orig_row = conn.execute(
        "SELECT sequence, arm FROM mirna_catalog WHERE canonical_name = ?",
        (original_canonical,),
    ).fetchone()
    cand_row = conn.execute(
        "SELECT sequence, arm FROM mirna_catalog WHERE canonical_name = ?",
        (candidate_canonical,),
    ).fetchone()
    if (orig_row is None or not orig_row[0]) and not original_sequence_override:
        raise ValueError(f"Mature RNA sequence is missing in mirna_catalog for {original_canonical}.")
    if cand_row is None or not cand_row[0]:
        if not (allow_unindexed_candidate and candidate_sequence_override):
            raise ValueError(f"Mature RNA sequence is missing in mirna_catalog for {candidate_canonical}.")

    stem_orig = isomir_precursor_arm_key(original_canonical)
    stem_cand = isomir_precursor_arm_key(candidate_canonical)
    if stem_orig != stem_cand:
        raise ValueError(
            f"Invalid 5' isomiR pair ({original_canonical} -> {candidate_canonical}): "
            "both isoforms must derive from the same precursor arm (different miRNA genes or opposite -5p/-3p arms cannot be analyzed as 5' cleavage shifts)."
        )

    s0_db = str(orig_row[0]).strip().upper().replace("T", "U") if (orig_row and orig_row[0]) else ""
    sc_db = str(cand_row[0]).strip().upper().replace("T", "U") if (cand_row and cand_row[0]) else ""
    s0 = original_sequence_override if original_sequence_override else s0_db
    sc = candidate_sequence_override if candidate_sequence_override else sc_db

    if s0_db and s0[1:8] != s0_db[1:8]:
        raise ValueError(
            f"originalSequence ({s0}) 2-8 nt seed ({s0[1:8]}) does not match {original_canonical} reference DB seed ({s0_db[1:8]})."
        )
    if sc_db and sc[1:8] != sc_db[1:8]:
        raise ValueError(
            f"isomiR sequence override ({sc}) 2-8 nt seed ({sc[1:8]}) does not match {candidate_canonical} reference DB seed ({sc_db[1:8]})."
        )

    shift_nt, overlap_nt = _align_5p_cleavage_shift(s0, sc)
    if shift_nt is None:
        raise ValueError(
            f"Invalid 5' isomiR sequence alignment ({original_canonical}: {s0} vs {candidate_canonical}: {sc}): "
            "candidate does not match a +/-1..3 nt 5'-end cleavage shift with conserved mature core."
        )
    seed_orig = s0[1:8]
    seed_cand = sc[1:8]
    if seed_orig == seed_cand:
        raise ValueError(
            f"{candidate_canonical} has the same 2-8 nt seed ({seed_orig}) as {original_canonical} and is not a 5' seed-shifted isomiR."
        )

    bias_orig = _ec.AGO2_5P_NT_AFFINITY.get(s0[0], 0.85)
    bias_cand = _ec.AGO2_5P_NT_AFFINITY.get(sc[0], 0.85)
    db_bias_orig = _ec.AGO2_5P_NT_AFFINITY.get(s0_db[0], 0.85) if s0_db else bias_orig
    db_bias_cand = _ec.AGO2_5P_NT_AFFINITY.get(sc_db[0], 0.85) if sc_db else bias_cand
    return {
        "original": original_canonical,
        "isomir": candidate_canonical,
        "precursorArmKey": stem_orig,
        "shiftNt": shift_nt,
        "shiftLabel": f"{shift_nt:+d} nt ({'5p-trimmed downstream' if shift_nt > 0 else '5p-extended upstream'})",
        "coreOverlapNt": overlap_nt,
        "originalSequence": s0,
        "isomirSequence": sc,
        "referenceDbOriginalSequence": s0_db or None,
        "referenceDbIsomirSequence": sc_db or None,
        "isomirInReferenceCatalog": bool(sc_db),
        "original5pNt": s0[0],
        "isomir5pNt": sc[0],
        "originalAgo2Bias": bias_orig,
        "isomirAgo2Bias": bias_cand,
        "ago2BiasRatio": round(bias_cand / max(0.01, bias_orig), 4),
        "originalSeed": seed_orig,
        "isomirSeed": seed_cand,
        "externalSequenceCorrespondence": {
            "original": {
                "name": original_canonical,
                "shiftNt": 0,
                "referenceDbSequence": s0_db or None,
                "appliedSequence": s0,
                "customSequenceProvided": bool(original_sequence_override),
                "seedMatch": (s0[1:8] == s0_db[1:8]) if s0_db else True,
                "fullMatureSequenceMatch": (s0 == s0_db) if s0_db else True,
                "first5pNucleotideMatch": (s0[0] == s0_db[0]) if s0_db else True,
                "referenceDb5pNt": s0_db[0] if s0_db else s0[0],
                "applied5pNt": s0[0],
                "referenceDbAgo2Bias": db_bias_orig,
                "appliedAgo2Bias": bias_orig,
            },
            "isomir": {
                "name": candidate_canonical,
                "shiftNt": shift_nt,
                "referenceDbSequence": sc_db or None,
                "appliedSequence": sc,
                "customSequenceProvided": bool(candidate_sequence_override),
                "seedMatch": (sc[1:8] == sc_db[1:8]) if sc_db else True,
                "fullMatureSequenceMatch": (sc == sc_db) if sc_db else True,
                "first5pNucleotideMatch": (sc[0] == sc_db[0]) if sc_db else True,
                "referenceDb5pNt": sc_db[0] if sc_db else sc[0],
                "applied5pNt": sc[0],
                "referenceDbAgo2Bias": db_bias_cand,
                "appliedAgo2Bias": bias_cand,
            },
        },
    }


def discover_verified_isomir_catalog(conn: sqlite3.Connection) -> dict[str, list[dict[str, Any]]]:
    """Return {original_mirna: [verified_5p_isomir_metadata, ...]} across all TargetScan-indexed mature miRNAs."""
    rows = conn.execute(
        """
        SELECT DISTINCT c.canonical_name, c.sequence
        FROM mirna_catalog c
        JOIN targetscan_family_member m ON m.canonical_name = c.canonical_name
        JOIN (SELECT DISTINCT targetscan_family FROM target_prediction) tp ON tp.targetscan_family = m.targetscan_family
        WHERE c.canonical_name GLOB 'hsa-*'
          AND c.sequence IS NOT NULL AND c.sequence <> ''
        ORDER BY c.canonical_name
        """
    ).fetchall()
    by_arm: dict[str, list[tuple[str, str]]] = {}
    for row in rows:
        cname = str(row[0])
        seq = str(row[1]).strip().upper().replace("T", "U")
        by_arm.setdefault(isomir_precursor_arm_key(cname), []).append((cname, seq))

    catalog: dict[str, list[dict[str, Any]]] = {}
    for _arm_key, members in sorted(by_arm.items()):
        if len(members) < 2:
            continue
        for cname_a, seq_a in members:
            partners: list[dict[str, Any]] = []
            for cname_b, seq_b in members:
                if cname_a == cname_b:
                    continue
                shift_nt, overlap_nt = _align_5p_cleavage_shift(seq_a, seq_b)
                if shift_nt is None or seq_a[1:8] == seq_b[1:8]:
                    continue
                partners.append(
                    {
                        "isomir": cname_b,
                        "shiftNt": shift_nt,
                        "coreOverlapNt": overlap_nt,
                        "original5pNt": seq_a[0],
                        "isomir5pNt": seq_b[0],
                        "originalSeed": seq_a[1:8],
                        "isomirSeed": seq_b[1:8],
                        "originalSequence": seq_a,
                        "isomirSequence": seq_b,
                    }
                )
            if partners:
                catalog[cname_a] = partners
    return catalog


def isomir_weights(
    base_weights: dict[str, float],
    original: str,
    isomir_a: str,
    isomir_b: str,
    percent_a: int,
    percent_b: int,
    scenario: str,
) -> dict[str, float]:
    iso_keys = [k for k in (original, isomir_a, isomir_b) if k]
    source_total = sum(max(0.0, float(base_weights.get(k, 0.0))) for k in iso_keys)
    if source_total <= 0:
        source_total = _ec.min_positive_expression(base_weights)
    original_percent = 100 - percent_a - percent_b
    weights = dict(base_weights)
    weights[original] = source_total * original_percent / 100.0
    weights[isomir_a] = source_total * percent_a / 100.0
    if isomir_b:
        weights[isomir_b] = source_total * percent_b / 100.0
    if scenario == "no_original":
        weights[original] = 0.0
    elif scenario == "no_isomir":
        weights[isomir_a] = 0.0
        if isomir_b:
            weights[isomir_b] = 0.0
    elif scenario == "only_original":
        weights[original] = source_total
        weights[isomir_a] = 0.0
        if isomir_b:
            weights[isomir_b] = 0.0
    elif scenario == "only_isomir_a":
        weights[original] = 0.0
        weights[isomir_a] = source_total
        if isomir_b:
            weights[isomir_b] = 0.0
    elif scenario == "neither":
        weights[original] = 0.0
        weights[isomir_a] = 0.0
        if isomir_b:
            weights[isomir_b] = 0.0
    elif scenario != "coexist":
        raise ValueError(f"Unknown isomiR scenario: {scenario}")
    return weights


_EXPERIMENTAL_SITE_TYPE_PRIORS: dict[str, tuple[float, float]] = {
    "8mer": (-0.38, math.exp(3.80)),
    "8mer-1a": (-0.38, math.exp(3.80)),
    "7mer-m8": (-0.26, math.exp(2.90)),
    "7mer-a1": (-0.20, math.exp(2.40)),
    "6mer": (-0.11, math.exp(1.50)),
    "offset-6mer": (-0.06, math.exp(1.00)),
    "offset6mer": (-0.06, math.exp(1.00)),
    "3p-compensatory": (-0.22, math.exp(2.50)),
    "3p_supplementary": (-0.22, math.exp(2.50)),
}


def _resolve_experimental_site_affinity(
    exp_meta: dict[str, Any],
    affinity_mode: str = "depth_invariant_prior",
) -> tuple[float, float, str]:
    """Return `(context_score_equiv, ka_rel, affinity_source)` for an experimental CLIP/chimera binding site.

    By default (`depth_invariant_prior`), CLIP read depth is treated strictly as binding evidence and never
    inflates biochemical binding affinity (`K_D`) or repression strength when sequencing depth increases.
    Explicitly supplied `lnKd`, `contextScore`, or sequence `siteType` overrides the generic MRE prior cleanly.
    """
    ln_kd_raw = exp_meta.get("lnKd")
    cs_raw = exp_meta.get("contextScore")
    stype_raw = str(exp_meta.get("siteType") or "").strip().lower()
    if ln_kd_raw is not None:
        ln_kd_val = float(ln_kd_raw)
        exp_ka = math.exp(min(6.5, max(-3.0, -ln_kd_val)))
        exp_cs = float(cs_raw) if cs_raw is not None else max(-0.65, min(-0.02, ln_kd_val / 8.0))
        return min(-0.01, exp_cs), exp_ka, "calibrated_experimental_kd"
    if cs_raw is not None:
        cs_val = min(-0.01, float(cs_raw))
        exp_ka = math.exp(min(6.5, max(-3.0, -_ec._fallback_ln_kd_from_context_score(stype_raw, cs_val))))
        return cs_val, exp_ka, "sequence_context_experimental_site"
    if stype_raw and stype_raw in _EXPERIMENTAL_SITE_TYPE_PRIORS:
        cs_p, ka_p = _EXPERIMENTAL_SITE_TYPE_PRIORS[stype_raw]
        return cs_p, ka_p, "sequence_site_type_model"
    if affinity_mode == "legacy_read_depth_proxy":
        raw_r_val = exp_meta.get("reads")
        if raw_r_val is None or float(raw_r_val) <= 0.0:
            raise ValueError(
                f"experimentalAffinityMode='legacy_read_depth_proxy' requires positive chimeraReads (> 0) "
                f"for experimental site on gene {exp_meta.get('gene')!r}."
            )
        reads_v = float(raw_r_val)
        exp_cs = -min(0.45, 0.14 + 0.05 * math.log1p(reads_v))
        exp_ka = math.exp(min(5.0, 2.2 + 0.35 * math.log1p(reads_v)))
        return exp_cs, exp_ka, "chimera_read_empirical_proxy"
    return -0.20, math.exp(2.40), "depth_invariant_experimental_mre_prior"


def _classify_db_gene_affinity_source(
    site_bundle: dict[str, Any],
    families: list[str],
    gene_symbol: str,
    *,
    canonical_name: str | None = None,
    gene_isoform_ratios: dict[str, float] | None = None,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = None,
    site_isoform_ratios: dict[str, dict[str, float]] | None = None,
    shifted_mode: int | None = None,
) -> str:
    """Inspect actual `raw_ln_kd` (`rec[9]`) availability across active DB binding sites for `(canonical_name, families, gene_symbol)`."""
    prefix = "shifted_seed_attenuated" if shifted_mode is not None else "targetscan"
    if not site_bundle.get("has_sites"):
        return f"{prefix}_aggregate_context_fallback"
    resolved_recs, _had_raw = _ec._resolve_canonical_guide_gene_db_site_records(
        site_bundle, canonical_name, families, gene_symbol
    )
    all_recs: list[tuple[Any, ...]] = []
    active_recs: list[tuple[Any, ...]] = []
    cs_cutoff = -0.30 if shifted_mode == 1 else (-0.48 if shifted_mode == -1 else None)
    for rec in resolved_recs:
        stype = str(rec[4] or "")
        unadj_cs = float(rec[5])
        if shifted_mode == 1 and stype not in {"8mer", "7mer-m8"}:
            continue
        if shifted_mode == -1 and stype != "8mer":
            continue
        if cs_cutoff is not None and unadj_cs > cs_cutoff:
            continue
        all_recs.append(rec)
        u_gs, _ = _ec.resolve_site_availability_for_gene(
            gene_symbol,
            int(rec[2]),
            int(rec[3]),
            float(rec[7]),
            site_transcript_id=str(rec[1] or ""),
            gene_isoform_ratios=gene_isoform_ratios,
            utr_isoform_profiles=utr_isoform_profiles,
            site_isoform_ratios=site_isoform_ratios,
        )
        if u_gs > _ec.ACTIVE_SITE_AVAILABILITY_MIN:
            active_recs.append(rec)
    used_recs = active_recs if active_recs else all_recs
    if not used_recs:
        return f"{prefix}_aggregate_context_fallback"
    n_kd = sum(1 for r in used_recs if r[9] is not None)
    n_null = sum(1 for r in used_recs if r[9] is None)
    if shifted_mode is not None:
        if n_kd > 0 and n_null == 0:
            return "shifted_seed_attenuated_kd"
        if n_kd > 0 and n_null > 0:
            return "shifted_seed_attenuated_kd_plus_context_fallback"
        return "shifted_seed_attenuated_context_fallback"
    if n_kd > 0 and n_null == 0:
        return "targetscan_kd_biochemical"
    if n_kd > 0 and n_null > 0:
        return "targetscan_kd_plus_context_fallback"
    return "targetscan_context_score_fallback"


def _parse_optional_chimera_reads(raw_val: Any, context_desc: str) -> float | None:
    """Parse optional experimental binding site read count, distinguishing omitted (`None`) from invalid (`<= 0` / non-finite)."""
    if raw_val is None:
        return None
    if isinstance(raw_val, bool):
        raise ValueError(f"Invalid chimeraReads={raw_val!r} in {context_desc}: boolean is not a valid read count.")
    if isinstance(raw_val, str):
        s_trim = raw_val.strip()
        if not s_trim:
            return None
        fval = _ec.parse_float(s_trim)
        if fval is None or not math.isfinite(fval) or fval <= 0.0:
            raise ValueError(
                f"Invalid chimeraReads={raw_val!r} in {context_desc}: experimental binding read count must be finite and > 0 (or omitted)."
            )
        return float(fval)
    try:
        fval = float(raw_val)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Invalid chimeraReads={raw_val!r} in {context_desc}: must be numeric > 0 or omitted.") from exc
    if not math.isfinite(fval) or fval <= 0.0:
        raise ValueError(
            f"Invalid chimeraReads={raw_val!r} in {context_desc}: experimental binding read count must be finite and > 0 (or omitted)."
        )
    return fval


def _parse_experimental_isomir_sites(
    conn: sqlite3.Connection,
    raw_exp: Any,
    *,
    allowed_custom_names: dict[str, str] | None = None,
) -> dict[str, list[dict[str, Any]]]:
    """Parse optional experimental AGO-chimera / CLIP binding observations keyed order-invariantly by (mirna, gene, tx, start, end).

    Repeated observations of the exact same `(mirna, gene, transcript_base, utrStart, utrEnd)` sum reads order-invariantly,
    whereas distinct coordinates on the same `(mirna, gene)` are retained as separate physical sites.
    """
    if raw_exp is None:
        return {}
    if isinstance(raw_exp, str):
        s_exp = raw_exp.strip()
        if not s_exp:
            return {}
        if s_exp.startswith(("{", "[")):
            try:
                raw_exp = json.loads(s_exp)
            except json.JSONDecodeError as exc:
                raise ValueError("Invalid JSON in experimentalBindingSites.") from exc
        else:
            list_exp: list[dict[str, Any]] = []
            d_exp = _ec.sniff_dialect(s_exp)
            r_exp = [r for r in csv.reader(io.StringIO(s_exp), d_exp) if any(c.strip() for c in r)]
            st_e = 1 if r_exp and r_exp[0][0].strip().lower() in {"mirna", "mirna_name", "isoform"} else 0
            hdr_map = {c.strip().lower(): idx for idx, c in enumerate(r_exp[0])} if st_e == 1 else {}
            for r_line_idx, row_e in enumerate(r_exp[st_e:], start=st_e + 1):
                if len(row_e) < 2:
                    continue
                item_e: dict[str, Any] = {"mirna": row_e[0].strip(), "geneSymbol": row_e[1].strip()}
                if hdr_map:
                    for hk, field_k in (
                        ("transcript_id", "transcriptId"),
                        ("transcriptid", "transcriptId"),
                        ("site_type", "siteType"),
                        ("sitetype", "siteType"),
                    ):
                        if hk in hdr_map and hdr_map[hk] < len(row_e) and row_e[hdr_map[hk]].strip():
                            item_e[field_k] = row_e[hdr_map[hk]].strip()
                    for hk, field_k in (
                        ("reads", "chimeraReads"),
                        ("chimerareads", "chimeraReads"),
                        ("chimera_reads", "chimeraReads"),
                    ):
                        if hk in hdr_map and hdr_map[hk] < len(row_e) and row_e[hdr_map[hk]].strip() != "":
                            item_e[field_k] = _parse_optional_chimera_reads(
                                row_e[hdr_map[hk]], f"experimentalSitesText line {r_line_idx}"
                            )
                    for hk, field_k in (
                        ("utr_start", "utrStart"),
                        ("utrstart", "utrStart"),
                        ("start", "utrStart"),
                        ("utr_end", "utrEnd"),
                        ("utrend", "utrEnd"),
                        ("end", "utrEnd"),
                        ("ln_kd", "lnKd"),
                        ("lnkd", "lnKd"),
                        ("predicted_ln_kd", "lnKd"),
                        ("context_score", "contextScore"),
                        ("contextscore", "contextScore"),
                    ):
                        if hk in hdr_map and hdr_map[hk] < len(row_e) and row_e[hdr_map[hk]].strip() != "":
                            fv = _ec.parse_float(row_e[hdr_map[hk]])
                            if fv is None or not math.isfinite(fv):
                                raise ValueError(
                                    f"Invalid numeric value {row_e[hdr_map[hk]]!r} for {hk} on experimentalSitesText line {r_line_idx}."
                                )
                            item_e[field_k] = int(round(fv)) if field_k in {"utrStart", "utrEnd"} else fv
                elif len(row_e) == 3:
                    if row_e[2].strip() != "":
                        item_e["chimeraReads"] = _parse_optional_chimera_reads(
                            row_e[2], f"experimentalSitesText line {r_line_idx}"
                        )
                elif len(row_e) >= 4:
                    c2_f = _ec.parse_float(row_e[2])
                    c3_f = _ec.parse_float(row_e[3])
                    if c2_f is not None and c3_f is not None:
                        item_e["utrStart"] = int(round(c2_f))
                        item_e["utrEnd"] = int(round(c3_f))
                        if len(row_e) >= 5 and row_e[4].strip() != "":
                            item_e["chimeraReads"] = _parse_optional_chimera_reads(
                                row_e[4], f"experimentalSitesText line {r_line_idx}"
                            )
                    elif len(row_e) >= 5:
                        # Format: mirna, gene, transcript_id, start, end[, reads]
                        item_e["transcriptId"] = row_e[2].strip()
                        s_f = _ec.parse_float(row_e[3])
                        e_f = _ec.parse_float(row_e[4])
                        if s_f is not None and e_f is not None:
                            item_e["utrStart"] = int(round(s_f))
                            item_e["utrEnd"] = int(round(e_f))
                        if len(row_e) >= 6 and row_e[5].strip() != "":
                            item_e["chimeraReads"] = _parse_optional_chimera_reads(
                                row_e[5], f"experimentalSitesText line {r_line_idx}"
                            )
                list_exp.append(item_e)
            raw_exp = list_exp

    agg_by_coord: dict[tuple[str, str, str, int, int], dict[str, Any]] = {}

    def _extract_opt_float(obj: dict[str, Any], keys: tuple[str, ...]) -> float | None:
        for k in keys:
            if k in obj and obj[k] is not None and str(obj[k]).strip() != "":
                if isinstance(obj[k], bool):
                    raise ValueError(f"Invalid boolean value for {k} in experimentalBindingSites.")
                fv = _ec.parse_float(str(obj[k])) if isinstance(obj[k], str) else float(obj[k])
                if fv is None or not math.isfinite(fv):
                    raise ValueError(f"Invalid non-finite value {obj[k]!r} for {k} in experimentalBindingSites.")
                return float(fv)
        return None

    def _extract_opt_reads_from_dict(obj: dict[str, Any], ctx: str) -> float | None:
        for rk in ("chimeraReads", "chimera_reads", "reads"):
            if rk in obj:
                return _parse_optional_chimera_reads(obj[rk], f"{ctx}.{rk}")
        return None

    def _accumulate_site(
        m_can: str,
        gnorm: str,
        tx_raw: str,
        us_raw: int,
        ue_raw: int,
        reads_val: float | None,
        *,
        ln_kd_val: float | None = None,
        cs_val: float | None = None,
        site_type_val: str = "",
    ) -> None:
        if us_raw < 0 or ue_raw < 0:
            raise ValueError(
                f"Negative 3'UTR site coordinate ({us_raw}, {ue_raw}) for ({m_can}, {gnorm}) in experimentalBindingSites."
            )
        tx_str = str(tx_raw or "").strip()
        tx_base = tx_str.split(".", 1)[0] if tx_str else ""
        tx_key = _ec._normalize_site_override_tx_selector(tx_str) if tx_str else ""
        us_c = int(us_raw)
        ue_c = int(ue_raw)
        if ue_c > 0 and us_c > ue_c:
            us_c, ue_c = ue_c, us_c
        ckey = (m_can, gnorm, tx_key, us_c, ue_c)
        prev = agg_by_coord.get(ckey)
        if prev is None:
            agg_by_coord[ckey] = {
                "gene": gnorm,
                "transcriptId": tx_str,
                "txBase": tx_base,
                "utrStart": us_c,
                "utrEnd": ue_c,
                "reads": float(reads_val) if reads_val is not None else None,
                "observationCount": 1,
                "_lnKds": [ln_kd_val] if ln_kd_val is not None else [],
                "_contextScores": [cs_val] if cs_val is not None else [],
                "_siteTypes": [site_type_val.strip()] if site_type_val.strip() else [],
            }
        else:
            if reads_val is not None:
                prev["reads"] = (
                    float(reads_val)
                    if prev["reads"] is None
                    else math.fsum([float(prev["reads"]), float(reads_val)])
                )
            prev["observationCount"] = int(prev["observationCount"]) + 1
            if not prev["transcriptId"] and tx_str:
                prev["transcriptId"] = tx_str
            if ln_kd_val is not None:
                prev["_lnKds"].append(ln_kd_val)
            if cs_val is not None:
                prev["_contextScores"].append(cs_val)
            if site_type_val.strip():
                prev["_siteTypes"].append(site_type_val.strip())

    if isinstance(raw_exp, list):
        for idx_it, item in enumerate(raw_exp):
            if not isinstance(item, dict):
                continue
            m_raw = str(item.get("mirna") or "").strip()
            g_raw = str(item.get("geneSymbol") or item.get("gene") or "").strip()
            if not m_raw or not g_raw:
                continue
            m_can = (
                allowed_custom_names[m_raw.strip().lower()]
                if (allowed_custom_names and m_raw.strip().lower() in allowed_custom_names)
                else _ec.canonical_from_payload(conn, m_raw)
            )
            gnorm = _ec.normalize_gene_symbol(g_raw)
            if not gnorm:
                continue
            reads = _extract_opt_reads_from_dict(item, f"experimentalBindingSites[{idx_it}]")
            tx_id = str(item.get("transcriptId") or item.get("transcript_id") or "")
            us = int(item.get("utrStart") or 0)
            ue = int(item.get("utrEnd") or 0)
            _accumulate_site(
                m_can,
                gnorm,
                tx_id,
                us,
                ue,
                reads,
                ln_kd_val=_extract_opt_float(item, ("lnKd", "ln_kd", "predictedLnKd", "predicted_ln_kd")),
                cs_val=_extract_opt_float(item, ("contextScore", "context_score")),
                site_type_val=str(item.get("siteType") or item.get("site_type") or ""),
            )
    elif isinstance(raw_exp, dict):
        for m_raw, gdict in raw_exp.items():
            if not isinstance(gdict, dict):
                continue
            m_can = (
                allowed_custom_names[str(m_raw).strip().lower()]
                if (allowed_custom_names and str(m_raw).strip().lower() in allowed_custom_names)
                else _ec.canonical_from_payload(conn, str(m_raw))
            )
            for g_raw, val in gdict.items():
                gnorm = _ec.normalize_gene_symbol(str(g_raw))
                if not gnorm:
                    continue
                if isinstance(val, list):
                    for idx_sv, sub_v in enumerate(val):
                        if isinstance(sub_v, dict):
                            reads = _extract_opt_reads_from_dict(sub_v, f"experimentalBindingSites[{m_raw!r}][{gnorm!r}][{idx_sv}]")
                            tx_id = str(sub_v.get("transcriptId") or sub_v.get("transcript_id") or "")
                            us = int(sub_v.get("utrStart") or 0)
                            ue = int(sub_v.get("utrEnd") or 0)
                            _accumulate_site(
                                m_can,
                                gnorm,
                                tx_id,
                                us,
                                ue,
                                reads,
                                ln_kd_val=_extract_opt_float(sub_v, ("lnKd", "ln_kd", "predictedLnKd", "predicted_ln_kd")),
                                cs_val=_extract_opt_float(sub_v, ("contextScore", "context_score")),
                                site_type_val=str(sub_v.get("siteType") or sub_v.get("site_type") or ""),
                            )
                elif isinstance(val, dict):
                    reads = _extract_opt_reads_from_dict(val, f"experimentalBindingSites[{m_raw!r}][{gnorm!r}]")
                    tx_id = str(val.get("transcriptId") or val.get("transcript_id") or "")
                    us = int(val.get("utrStart") or 0)
                    ue = int(val.get("utrEnd") or 0)
                    _accumulate_site(
                        m_can,
                        gnorm,
                        tx_id,
                        us,
                        ue,
                        reads,
                        ln_kd_val=_extract_opt_float(val, ("lnKd", "ln_kd", "predictedLnKd", "predicted_ln_kd")),
                        cs_val=_extract_opt_float(val, ("contextScore", "context_score")),
                        site_type_val=str(val.get("siteType") or val.get("site_type") or ""),
                    )
                else:
                    reads = _parse_optional_chimera_reads(val, f"experimentalBindingSites[{m_raw!r}][{gnorm!r}]")
                    if reads is None:
                        raise ValueError(
                            f"Missing numeric chimeraReads value for experimentalBindingSites[{m_raw!r}][{gnorm!r}]."
                        )
                    _accumulate_site(m_can, gnorm, "", 0, 0, reads)
    else:
        raise ValueError("experimentalBindingSites must be a list of site objects or a mirna->gene map.")

    out: dict[str, list[dict[str, Any]]] = {}
    for (m_can, _gn, _txb, _us, _ue), rec in sorted(agg_by_coord.items(), key=lambda x: x[0]):
        lnk_list = sorted(rec.pop("_lnKds", []))
        cs_list = sorted(rec.pop("_contextScores", []))
        st_list = sorted(rec.pop("_siteTypes", []))
        rec["lnKd"] = math.fsum(lnk_list) / len(lnk_list) if lnk_list else None
        rec["contextScore"] = math.fsum(cs_list) / len(cs_list) if cs_list else None
        rec["siteType"] = st_list[0] if st_list else None
        out.setdefault(m_can, []).append(rec)
    return out


def _derive_shifted_seed_sites_for_pair(
    conn: sqlite3.Connection,
    src_mirna: str,
    dst_mirna: str,
    shift_src_to_dst: int,
    dst_db_genes: set[str],
    expressed_genes: set[str],
    *,
    gene_isoform_ratios: dict[str, float] | None = None,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = None,
    site_isoform_ratios: dict[str, dict[str, float]] | None = None,
    dst_existing_intervals_by_gene: dict[str, list[tuple[str, int, int]]] | None = None,
    sequence_overrides: dict[str, str] | None = None,
) -> tuple[list[TargetCandidate], list[tuple[str, str, int, int, str, float, float, float]]]:
    """Derive attenuated sequence-verified shifted-seed (6mer / offset-6mer) candidates from high-context DB sites.

    Deduplicates at `(gene, transcript_base, utr_start, utr_end, dst_mirna)` rather than whole-gene exclusion so
    non-overlapping shifted-seed 6mer sites on genes that also carry a distinct `dst_mirna` DB site elsewhere in the
    3'UTR (e.g., 8 non-overlapping sites on `hsa-miR-140-3p.2 -> .1`) are preserved after verifying exact 6-nt seed
    sequence alignment against `mirna_catalog`.
    """
    if shift_src_to_dst not in {-1, 1}:
        return [], []
    src_fams = _ec.target_families_for_mirna(conn, src_mirna)
    if not src_fams:
        return [], []
    dst_fams = _ec.target_families_for_mirna(conn, dst_mirna)
    dst_fam_label = dst_fams[0] if dst_fams else f"shifted:{dst_mirna}"

    # Verify exact 6-nt shifted seed alignment between reference mature sequences (or explicit overrides)
    def _lookup_mature_rna(m_can: str) -> str:
        if sequence_overrides and m_can in sequence_overrides:
            return str(sequence_overrides[m_can]).strip().upper().replace("T", "U")
        r_seq = conn.execute("SELECT sequence FROM mirna_catalog WHERE canonical_name = ?", (m_can,)).fetchone()
        return str(r_seq[0] or "").strip().upper().replace("T", "U") if r_seq else ""

    src_seq = _lookup_mature_rna(src_mirna)
    dst_seq = _lookup_mature_rna(dst_mirna)
    if len(src_seq) >= 8 and len(dst_seq) >= 8:
        if shift_src_to_dst == 1 and dst_seq[1:7] != src_seq[2:8]:
            return [], []
        if shift_src_to_dst == -1 and dst_seq[2:8] != src_seq[1:7]:
            return [], []

    site_bundle = _ec._get_db_binding_site_bundle(conn)
    if not site_bundle["has_sites"]:
        return [], []

    # Build coordinate-level interval map for `dst_mirna` if caller did not supply one
    dst_ivs_map: dict[str, list[tuple[str, int, int]]]
    if dst_existing_intervals_by_gene is not None:
        dst_ivs_map = dst_existing_intervals_by_gene
    else:
        dst_ivs_map = {}
        for dst_list in _ec._resolve_canonical_guide_db_site_records(site_bundle, dst_mirna, dst_fams):
            for gn_d, tx_d, us_d, ue_d, *_rest_d in dst_list:
                if ue_d > 0:
                    txb_d = tx_d.split(".", 1)[0] if tx_d else ""
                    dst_ivs_map.setdefault(gn_d, []).append((txb_d, min(max(1, us_d), ue_d), ue_d))

    cs_cutoff = -0.30 if shift_src_to_dst == 1 else -0.48
    cs_atten = 0.34 if shift_src_to_dst == 1 else 0.16
    ln_kd_penalty = 1.55 if shift_src_to_dst == 1 else 2.40
    derived_type = "6mer_shifted_from_8mer" if shift_src_to_dst == 1 else "offset6mer_shifted_from_8mer"

    src_site_lists = _ec._resolve_canonical_guide_db_site_records(site_bundle, src_mirna, src_fams)
    extra_sites_by_gene: dict[str, list[tuple[str, str, int, int, str, float, float, float]]] = {}
    seen_cand_coords: set[tuple[str, str, int, int]] = set()
    for src_list in src_site_lists:
        for gn, tx, us, ue, stype, unadj_cs, _wcs_db, def_air, ka_rel, _ln_kd in src_list:
            if gn not in expressed_genes:
                continue
            tx_base = tx.split(".", 1)[0] if tx else ""
            if ue <= 0:
                if gn in dst_db_genes:
                    continue
                s_norm = max(0, us)
            else:
                s_norm = min(max(1, us), ue)
                overlaps_dst_db = False
                for txb_0, s_0, e_0 in dst_ivs_map.get(gn, []):
                    tx_ok = (not tx_base) or (not txb_0) or (tx_base == txb_0)
                    if tx_ok and max(s_norm, s_0) <= min(ue, e_0):
                        overlaps_dst_db = True
                        break
                if overlaps_dst_db:
                    continue
            ck_cand = (gn, tx_base, s_norm, ue)
            if ck_cand in seen_cand_coords:
                continue
            if shift_src_to_dst == 1 and stype not in {"8mer", "7mer-m8"}:
                continue
            if shift_src_to_dst == -1 and stype != "8mer":
                continue
            if unadj_cs > cs_cutoff:
                continue
            u_gs, _ = _ec.resolve_site_availability_for_gene(
                gn,
                us,
                ue,
                def_air,
                site_transcript_id=tx,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=utr_isoform_profiles,
                site_isoform_ratios=site_isoform_ratios,
            )
            if u_gs <= _ec.ACTIVE_SITE_AVAILABILITY_MIN:
                continue
            seen_cand_coords.add(ck_cand)
            att_cs = unadj_cs * cs_atten
            att_ka = max(0.05, ka_rel * math.exp(-ln_kd_penalty))
            us_shifted = max(1, int(us) - int(shift_src_to_dst)) if int(ue) > 0 else int(us)
            ue_shifted = max(us_shifted, int(ue) - int(shift_src_to_dst)) if int(ue) > 0 else int(ue)
            extra_sites_by_gene.setdefault(gn, []).append(
                (gn, tx, us_shifted, ue_shifted, derived_type, att_cs, def_air, att_ka)
            )

    cands_out: list[TargetCandidate] = []
    flat_sites: list[tuple[str, str, int, int, str, float, float, float]] = []
    for gn, gs_list in sorted(extra_sites_by_gene.items()):
        flat_sites.extend(gs_list)
        tot_unadj = math.fsum(x[5] for x in gs_list)
        tot_w = 0.0
        u_vals: list[float] = []
        spans: list[str] = []
        for _g, _tx, us, ue, _st, acs, dair, _aka in gs_list:
            u_gs, _ = _ec.resolve_site_availability_for_gene(
                gn,
                us,
                ue,
                dair,
                site_transcript_id=_tx,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=utr_isoform_profiles,
                site_isoform_ratios=site_isoform_ratios,
            )
            tot_w += _ec.compute_weighted_cs_from_air(acs, u_gs)
            u_vals.append(u_gs)
            if ue > 0:
                spans.append(f"{us}-{ue}")
        if tot_w >= -1e-6:
            continue
        cands_out.append(
            _ec.TargetCandidate(
                gene_symbol=gn,
                targetscan_family=dst_fam_label,
                context_score=round(tot_unadj, 6),
                context_score_percentile=65,
                weighted_context_score=round(tot_w, 6),
                weighted_context_score_percentile=65,
                prediction_rank=9999,
                site_count=len(gs_list),
                representative_transcript_id=gs_list[0][1],
                site_type_summary=derived_type,
                utr_span=";".join(spans[:4]),
                mean_isoform_ratio=round(sum(u_vals) / max(1, len(u_vals)), 4),
            )
        )
    return cands_out, flat_sites


_RNA_REVCOMP_TABLE = str.maketrans({"A": "U", "U": "A", "G": "C", "C": "G", "T": "A", "N": "N"})


def _rna_revcomp(seq: str) -> str:
    return seq.upper().replace("T", "U").translate(_RNA_REVCOMP_TABLE)[::-1]


def parse_utr_sequences_payload(raw_utr: Any) -> list[dict[str, str]]:
    """Parse 3'UTR sequences from FASTA text (`>GENE|ENST...`), CSV/TSV (`Gene_Symbol,transcript_id,utr_sequence`), dict, or list."""
    if raw_utr is None:
        return []
    entries: list[dict[str, str]] = []
    valid_chars = {"A", "C", "G", "U", "T", "N"}

    def _add_entry(gene_raw: str, tx_raw: str, seq_raw: str, share_raw: float | None = None) -> None:
        gnorm = _ec.normalize_gene_symbol(gene_raw)
        if not gnorm:
            return
        sclean = re.sub(r"\s+", "", str(seq_raw or "")).upper()
        if not sclean:
            return
        bad_ch = [ch for ch in sclean if ch not in valid_chars]
        if bad_ch:
            raise ValueError(
                f"Invalid nucleotide character {bad_ch[0]!r} in 3'UTR sequence for {gnorm}; use A/C/G/U/T/N."
            )
        srna = sclean.replace("T", "U")
        if len(srna) < 6:
            raise ValueError(f"3'UTR sequence for {gnorm} is too short ({len(srna)} < 6 nt).")
        rec_u: dict[str, Any] = {"gene": gnorm, "transcriptId": str(tx_raw or "").strip(), "sequence": srna}
        if share_raw is not None:
            if not math.isfinite(share_raw) or share_raw < 0.0 or share_raw > 1.0:
                raise ValueError(f"Invalid FASTA isoform share {share_raw!r} for {gnorm}; expected [0.0, 1.0].")
            rec_u["explicitShare"] = float(share_raw)
        entries.append(rec_u)

    if isinstance(raw_utr, dict):
        for g_k, val in raw_utr.items():
            if isinstance(val, dict):
                sh_d = val.get("expressionShare")
                _add_entry(
                    str(g_k),
                    str(val.get("transcriptId") or val.get("transcript_id") or ""),
                    str(val.get("sequence") or val.get("utrSequence") or val.get("utr_sequence") or ""),
                    float(sh_d) if sh_d is not None else None,
                )
            else:
                _add_entry(str(g_k), "", str(val))
        return entries

    if isinstance(raw_utr, list):
        for item in raw_utr:
            if not isinstance(item, dict):
                continue
            sh_i = item.get("expressionShare")
            _add_entry(
                str(item.get("geneSymbol") or item.get("gene") or item.get("Gene_Symbol") or ""),
                str(item.get("transcriptId") or item.get("transcript_id") or ""),
                str(item.get("sequence") or item.get("utrSequence") or item.get("utr_sequence") or ""),
                float(sh_i) if sh_i is not None else None,
            )
        return entries

    if not isinstance(raw_utr, str):
        raise ValueError("utrSequences must be FASTA/CSV text, a gene->sequence dict, or a list of sequence objects.")
    txt = raw_utr.strip()
    if not txt:
        return []
    if txt.startswith(("{", "[")):
        try:
            parsed_json = json.loads(txt)
        except json.JSONDecodeError as exc:
            raise ValueError("Invalid JSON in utrSequencesText.") from exc
        return parse_utr_sequences_payload(parsed_json)

    if txt.startswith(">"):
        cur_gene = ""
        cur_tx = ""
        cur_share: float | None = None
        cur_chunks: list[str] = []
        for raw_ln in txt.splitlines():
            ln = raw_ln.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                if cur_gene and cur_chunks:
                    _add_entry(cur_gene, cur_tx, "".join(cur_chunks), cur_share)
                hdr = ln[1:].strip()
                cur_share = None
                if "|" in hdr:
                    p_pipe = [p.strip() for p in hdr.split("|")]
                    cur_gene = p_pipe[0] if p_pipe else ""
                    cur_tx = ""
                    if len(p_pipe) >= 2 and p_pipe[1]:
                        if re.fullmatch(r"[+-]?(?:\d+\.?\d*|\.\d+)", p_pipe[1]):
                            cur_share = float(p_pipe[1])
                        else:
                            cur_tx = p_pipe[1]
                    if len(p_pipe) >= 3 and p_pipe[2] and re.fullmatch(r"[+-]?(?:\d+\.?\d*|\.\d+)", p_pipe[2]):
                        cur_share = float(p_pipe[2])
                else:
                    parts = re.split(r"[\s,;]+", hdr)
                    cur_gene = parts[0] if parts else ""
                    cur_tx = (
                        parts[1]
                        if (
                            len(parts) >= 2
                            and (
                                parts[1].upper().startswith(("ENST", "NM_", "XM_", "NR_", "XR_", "TX", "ISO", "MSTRG", "__UTR_SEQ_"))
                                or bool(re.search(r"\.\d+$", parts[1]))
                            )
                        )
                        else ""
                    )
                cur_chunks = []
            else:
                cur_chunks.append(ln)
        if cur_gene and cur_chunks:
            _add_entry(cur_gene, cur_tx, "".join(cur_chunks), cur_share)
        return entries

    dialect = _ec.sniff_dialect(txt)
    rows = [r for r in csv.reader(io.StringIO(txt), dialect) if any(c.strip() for c in r)]
    if not rows:
        return []
    h0 = [c.strip().lower() for c in rows[0]]
    has_hdr = any(k in h0 for k in ("gene", "gene_symbol", "genesymbol", "sequence", "utr_sequence", "utrsequence"))
    start_i = 1 if has_hdr else 0
    for r in rows[start_i:]:
        if len(r) == 2:
            _add_entry(r[0], "", r[1])
        elif len(r) >= 3:
            if has_hdr and "sequence" in h0:
                g_i = next((i for i, k in enumerate(h0) if k in {"gene", "gene_symbol", "genesymbol"}), 0)
                t_i = next((i for i, k in enumerate(h0) if k in {"transcript", "transcript_id", "transcriptid"}), -1)
                s_i = next((i for i, k in enumerate(h0) if k in {"sequence", "utr_sequence", "utrsequence"}), 2)
                _add_entry(r[g_i], r[t_i] if 0 <= t_i < len(r) else "", r[s_i])
            else:
                _add_entry(r[0], r[1], r[2])
    return entries


def consolidate_gene_utr_sequence_isoforms(
    utr_entries: list[dict[str, str]],
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = None,
    gene_isoform_ratios: dict[str, float] | None = None,
) -> tuple[
    list[dict[str, str]],
    dict[str, list[dict[str, Any]]] | None,
    dict[str, dict[str, Any]],
]:
    """Collapse identical 3'UTR sequences within each gene and partition distinct sequences across isoform shares.

    Physical invariant (Reviewer Item 4): splitting the same gene mRNA abundance and identical 3'UTR sequence across
    1, 2, 4, or N transcript IDs does NOT create additional physical binding sites per mRNA molecule. Identical
    normalized RNA sequences within a gene are collapsed into a single canonical sequence class; distinct 3'UTR
    sequences within a gene allocate the gene's mRNA across transcript sequence classes (`sum_c w_c <= 1`) so
    binding is solved per transcript isoform and surviving mRNA is summed by expression share.
    """
    if not utr_entries:
        return [], utr_isoform_profiles, {}

    # Idempotence check if already consolidated
    if all(str(e.get("transcriptId") or "").startswith("__utr_seq_") for e in utr_entries):
        meta_passthrough: dict[str, dict[str, Any]] = {}
        by_g_chk: dict[str, list[dict[str, str]]] = {}
        for e in utr_entries:
            by_g_chk.setdefault(str(e["gene"]), []).append(e)
        for gn, elist in by_g_chk.items():
            has_exp = utr_isoform_profiles is not None and gn in utr_isoform_profiles
            k_d = len(elist)
            ambig_b_pt: set[str] = set()
            base_cnt_pt: Counter[str] = Counter()
            prof_pt = (utr_isoform_profiles or {}).get(gn) or elist
            for ep_pt in prof_pt:
                bases_ep: set[str] = set()
                for sb_p in (ep_pt.get("sourceTranscriptBases") or ()):
                    if str(sb_p).strip():
                        bases_ep.add(str(sb_p).strip())
                for st_p in (ep_pt.get("sourceTranscriptIds") or ()):
                    st_sp = str(st_p).strip()
                    if st_sp and not st_sp.startswith("__utr_seq_"):
                        bases_ep.add(st_sp.split(".", 1)[0].strip())
                for bp_k in bases_ep:
                    if bp_k:
                        base_cnt_pt[bp_k] += 1
            for bp_k, cnt_bp in base_cnt_pt.items():
                if cnt_bp >= 2:
                    ambig_b_pt.add(bp_k)
            meta_passthrough[gn] = {
                "inputTranscriptCount": k_d,
                "distinctSequenceCount": k_d,
                "collapsedDuplicateCount": 0,
                "ambiguousTranscriptBases": sorted(ambig_b_pt),
                "shareStatus": (
                    "explicit_shares"
                    if has_exp
                    else ("single_unique_utr_sequence" if k_d == 1 else "unknown_shares_admissible_range")
                ),
                "classEntries": elist,
            }
        return utr_entries, utr_isoform_profiles, meta_passthrough

    entries_by_gene: dict[str, list[dict[str, str]]] = {}
    gene_order: list[str] = []
    for u_ent in utr_entries:
        gn = str(u_ent["gene"])
        if gn not in entries_by_gene:
            entries_by_gene[gn] = []
            gene_order.append(gn)
        entries_by_gene[gn].append(u_ent)

    eff_profiles: dict[str, list[dict[str, Any]]] = (
        {k: [dict(x) for x in v] for k, v in utr_isoform_profiles.items()}
        if utr_isoform_profiles is not None
        else {}
    )
    consolidated_out: list[dict[str, str]] = []
    gene_consolidation_meta: dict[str, dict[str, Any]] = {}

    for gn in sorted(gene_order):
        g_list = entries_by_gene[gn]
        seq_groups: dict[str, list[str]] = {}
        for item in g_list:
            s_norm = str(item["sequence"]).strip().upper().replace("T", "U")
            tx_raw = str(item.get("transcriptId") or "").strip()
            seq_groups.setdefault(s_norm, [])
            if tx_raw and tx_raw not in seq_groups[s_norm]:
                seq_groups[s_norm].append(tx_raw)

        # Deterministic SHA-256 sequence ordering guarantees strict invariance to FASTA / table row order!
        seq_order = sorted(
            seq_groups.keys(),
            key=lambda sq: (hashlib.sha256(sq.encode("ascii")).hexdigest(), sq),
        )
        k_distinct = len(seq_order)
        collapsed_dups = max(0, len(g_list) - k_distinct)
        common_pref_nt = 0
        if k_distinct >= 2:
            min_slen = min(len(s) for s in seq_order)
            for p_i in range(min_slen):
                ch0 = seq_order[0][p_i]
                if all(s[p_i] == ch0 for s in seq_order[1:]):
                    common_pref_nt += 1
                else:
                    break
        elif k_distinct == 1:
            common_pref_nt = len(seq_order[0])

        # Track whether an unversioned base transcript ID maps uniquely to 1 sequence class vs >=2 distinct sequences
        base_class_cnt: Counter[str] = Counter()
        per_seq_bases: dict[str, list[str]] = {}
        for s_norm in seq_order:
            src_txs_sorted = sorted(seq_groups[s_norm])
            seq_groups[s_norm] = src_txs_sorted
            bs_list = list(dict.fromkeys(tx.split(".", 1)[0].strip() for tx in src_txs_sorted if tx.split(".", 1)[0].strip()))
            per_seq_bases[s_norm] = bs_list
            for b_nm in bs_list:
                base_class_cnt[b_nm] += 1
        ambig_bases = sorted(b_nm for b_nm, cnt_b in base_class_cnt.items() if cnt_b >= 2)

        class_objs: list[dict[str, Any]] = []
        for c_idx, s_norm in enumerate(seq_order):
            seq_sha_full = hashlib.sha256(s_norm.encode("ascii")).hexdigest()
            syn_tx = f"__utr_seq_{seq_sha_full[:16]}__"
            src_txs = seq_groups[s_norm]
            src_bases = per_seq_bases[s_norm]
            unambig_bases = [b_nm for b_nm in src_bases if base_class_cnt[b_nm] == 1]
            c_ent = {
                "gene": gn,
                "transcriptId": syn_tx,
                "sequence": s_norm,
                "utrSequenceSha256": seq_sha_full,
            }
            consolidated_out.append(c_ent)
            class_objs.append(
                {
                    "classIndex": c_idx,
                    "transcriptId": syn_tx,
                    "utrSequenceSha256": seq_sha_full,
                    "sequence": s_norm,
                    "utrLengthNt": len(s_norm),
                    "sourceTranscriptIds": src_txs,
                    "sourceTranscriptBases": src_bases,
                    "unambiguousSourceTranscriptBases": unambig_bases,
                    "commonProximalPrefixNt": common_pref_nt,
                    "distinctSequenceCount": k_distinct,
                }
            )

        user_g_prof = utr_isoform_profiles.get(gn) if utr_isoform_profiles is not None else None
        has_all_inline_shares = bool(g_list) and all(item.get("explicitShare") is not None for item in g_list)
        if user_g_prof:
            class_shares = [0.0] * k_distinct
            matched_verified_by_ci: dict[int, dict[str, Any]] = {}
            unmatched_prof_entries: list[dict[str, Any]] = []
            for p_ent in user_g_prof:
                p_tx = str(p_ent.get("transcriptId") or "").strip()
                p_base = p_tx.split(".", 1)[0].strip() if p_tx else ""
                p_seq_cls = str(p_ent.get("sequenceClassId") or "").strip()
                p_seq_sha = str(p_ent.get("utrSequenceSha256") or "").strip().lower()
                if p_seq_sha.startswith("sha256:"):
                    p_seq_sha = p_seq_sha.split(":", 1)[1].strip()
                elif p_seq_sha.startswith("seqsha256:"):
                    p_seq_sha = p_seq_sha.split(":", 1)[1].strip()
                p_seq_raw = str(p_ent.get("sequence") or "").strip().upper().replace("T", "U")
                p_sh = max(0.0, float(p_ent.get("expressionShare") or 0.0))
                matched_c: int | None = None
                if p_seq_cls or p_seq_sha or p_tx or p_base or p_seq_raw:
                    # Exact class ID / sequence SHA / versioned transcript ID match FIRST
                    for co in class_objs:
                        if (
                            (p_seq_cls and p_seq_cls == co["transcriptId"])
                            or (p_seq_sha and co["utrSequenceSha256"].startswith(p_seq_sha))
                            or (p_tx and p_tx == co["transcriptId"])
                            or (p_tx and p_tx in co["sourceTranscriptIds"])
                            or (p_seq_raw and p_seq_raw == co["sequence"])
                        ):
                            matched_c = int(co["classIndex"])
                            break
                    if matched_c is None and p_base:
                        if p_base in ambig_bases and p_tx == p_base:
                            raise ValueError(
                                f"Ambiguous unversioned transcriptId {p_tx!r} in utrIsoformProfiles[{gn!r}] matches "
                                "multiple distinct 3'UTR sequences; specify versioned transcriptId or sequenceClassId."
                            )
                        for co in class_objs:
                            if p_base in co["unambiguousSourceTranscriptBases"]:
                                matched_c = int(co["classIndex"])
                                break
                if matched_c is None and p_ent.get("utrLengthNt") is not None and not p_ent.get("shareMapOnly"):
                    p_len = int(p_ent["utrLengthNt"])
                    if p_len > 0:
                        len_matches = [int(co["classIndex"]) for co in class_objs if int(co["utrLengthNt"]) == p_len]
                        if len(len_matches) == 1:
                            matched_c = len_matches[0]
                if matched_c is not None:
                    class_shares[matched_c] += p_sh
                    if "verifiedPhysicalDbSitesByOwner" in p_ent or "verifiedDbSitesByOwner" in p_ent:
                        matched_verified_by_ci.setdefault(matched_c, p_ent)
                else:
                    unmatched_prof_entries.append(dict(p_ent))

            syn_prof_g: list[dict[str, Any]] = []
            tot_matched_sh = math.fsum(class_shares)
            for co in class_objs:
                ci = int(co["classIndex"])
                # Always retain EVERY sequence class in `syn_prof_g` (even `expressionShare == 0.0`) with its
                # exact RNA sequence so 0%-expressed motif-bearing exons never vanish or leak sites onto 100% ALE exons!
                if tot_matched_sh > 0.0:
                    sh_use = class_shares[ci]
                elif k_distinct == 1 and not unmatched_prof_entries:
                    sh_use = 1.0
                else:
                    sh_use = 0.0
                syn_e_ci: dict[str, Any] = {
                    "transcriptId": co["transcriptId"],
                    "utrSequenceSha256": co["utrSequenceSha256"],
                    "utrLengthNt": int(co["utrLengthNt"]),
                    "expressionShare": sh_use,
                    "isoformType": "ale",
                    "sequence": co["sequence"],
                    "sourceTranscriptIds": list(co["sourceTranscriptIds"]),
                    "sourceTranscriptBases": co["sourceTranscriptBases"],
                    "unambiguousSourceTranscriptBases": co["unambiguousSourceTranscriptBases"],
                    "commonProximalPrefixNt": common_pref_nt,
                    "distinctSequenceCount": k_distinct,
                }
                v_prev = matched_verified_by_ci.get(ci)
                if v_prev is not None:
                    for vk_cp in ("verifiedPhysicalDbSitesByOwner", "verifiedDbSitesByOwner", "verifiedDbSiteCoords", "dbSitesSequenceVerified"):
                        if vk_cp in v_prev:
                            syn_e_ci[vk_cp] = v_prev[vk_cp]
                syn_prof_g.append(syn_e_ci)
            syn_prof_g.extend(unmatched_prof_entries)
            eff_profiles[gn] = syn_prof_g
            share_status = "explicit_shares"
        elif has_all_inline_shares:
            inline_sh_by_seq: dict[str, float] = {s_k: 0.0 for s_k in seq_order}
            for item in g_list:
                s_k = str(item["sequence"]).strip().upper().replace("T", "U")
                inline_sh_by_seq[s_k] += max(0.0, float(item.get("explicitShare") or 0.0))
            tot_inline = math.fsum(inline_sh_by_seq.values())
            if tot_inline > 1.0 + 1e-6:
                raise ValueError(f"Explicit FASTA isoform shares for {gn} sum to {tot_inline:.6f} (> 1.0).")
            eff_profiles[gn] = [
                {
                    "transcriptId": co["transcriptId"],
                    "utrSequenceSha256": co["utrSequenceSha256"],
                    "utrLengthNt": int(co["utrLengthNt"]),
                    "expressionShare": inline_sh_by_seq[str(co["sequence"])],
                    "isoformType": "ale",
                    "sequence": co["sequence"],
                    "sourceTranscriptIds": list(co["sourceTranscriptIds"]),
                    "sourceTranscriptBases": co["sourceTranscriptBases"],
                    "unambiguousSourceTranscriptBases": co["unambiguousSourceTranscriptBases"],
                    "commonProximalPrefixNt": common_pref_nt,
                    "distinctSequenceCount": k_distinct,
                }
                for co in class_objs
            ]
            share_status = "single_unique_utr_sequence" if k_distinct == 1 else "explicit_shares"
        elif k_distinct == 1:
            u_gene_scale_1 = (
                max(0.0, min(1.0, float(gene_isoform_ratios[gn])))
                if (gene_isoform_ratios is not None and gn in gene_isoform_ratios)
                else 1.0
            )
            eff_profiles[gn] = [
                {
                    "transcriptId": class_objs[0]["transcriptId"],
                    "utrSequenceSha256": class_objs[0]["utrSequenceSha256"],
                    "utrLengthNt": int(class_objs[0]["utrLengthNt"]),
                    "expressionShare": u_gene_scale_1,
                    "isoformType": "ale",
                    "sequence": class_objs[0]["sequence"],
                    "sourceTranscriptIds": list(class_objs[0]["sourceTranscriptIds"]),
                    "sourceTranscriptBases": class_objs[0]["sourceTranscriptBases"],
                    "unambiguousSourceTranscriptBases": class_objs[0]["unambiguousSourceTranscriptBases"],
                    "commonProximalPrefixNt": common_pref_nt,
                    "distinctSequenceCount": 1,
                }
            ]
            share_status = "single_unique_utr_sequence"
        else:
            u_gene_scale = (
                max(0.0, min(1.0, float(gene_isoform_ratios[gn])))
                if (gene_isoform_ratios is not None and gn in gene_isoform_ratios)
                else 1.0
            )
            eq_share = u_gene_scale / float(k_distinct)
            eff_profiles[gn] = [
                {
                    "transcriptId": co["transcriptId"],
                    "utrSequenceSha256": co["utrSequenceSha256"],
                    "utrLengthNt": int(co["utrLengthNt"]),
                    "expressionShare": eq_share,
                    "isoformType": "ale",
                    "sequence": co["sequence"],
                    "sourceTranscriptIds": list(co["sourceTranscriptIds"]),
                    "sourceTranscriptBases": co["sourceTranscriptBases"],
                    "unambiguousSourceTranscriptBases": co["unambiguousSourceTranscriptBases"],
                    "commonProximalPrefixNt": common_pref_nt,
                    "distinctSequenceCount": k_distinct,
                }
                for co in class_objs
            ]
            share_status = "unknown_shares_admissible_range"

        gene_consolidation_meta[gn] = {
            "inputTranscriptCount": len(g_list),
            "distinctSequenceCount": k_distinct,
            "collapsedDuplicateCount": collapsed_dups,
            "commonProximalPrefixNt": common_pref_nt,
            "ambiguousTranscriptBases": ambig_bases,
            "shareStatus": share_status,
            "classObjects": class_objs,
        }

    return consolidated_out, (eff_profiles if eff_profiles else None), gene_consolidation_meta


def _normalize_canonical_site_type_label(raw_stype: str) -> str | None:
    st = str(raw_stype or "").strip().lower()
    if st in {"8mer", "8mer-1a", "3"}:
        return "8mer"
    if st in {"7mer-m8", "2"}:
        return "7mer-m8"
    if st in {"7mer-a1", "7mer-1a", "1"}:
        return "7mer-A1"
    if st in {"6mer", "-2"}:
        return "6mer"
    if st in {"offset-6mer", "6mer-offset", "-3"}:
        return "offset-6mer"
    return None


def _scan_canonical_mirna_hits_in_utr(
    seq: str,
    guide_rna: str,
    *,
    include_offset_6mer: bool = True,
) -> list[tuple[int, int, str]]:
    """Return deduplicated 1-based inclusive `(us_1, ue_1, site_type)` canonical matches in `seq`."""
    g_seq = guide_rna.strip().upper().replace("T", "U")
    if len(g_seq) < 8 or not seq:
        return []
    seq_len = len(seq)
    rc_2_8 = _rna_revcomp(g_seq[1:8])
    rc_2_7 = rc_2_8[1:7]
    rc_3_8 = rc_2_8[0:6]
    raw_hits: list[tuple[int, int, str]] = []
    m8_core_starts: set[int] = set()
    p_core = seq.find(rc_2_7, 0)
    while p_core != -1:
        has_m8 = (p_core >= 1) and (seq[p_core - 1] == rc_2_8[0])
        has_a1 = (p_core + 6 < seq_len) and (seq[p_core + 6] == "A")
        if has_m8 and has_a1:
            raw_hits.append((p_core - 1, p_core + 7, "8mer"))
            m8_core_starts.add(p_core)
        elif has_m8:
            raw_hits.append((p_core - 1, p_core + 6, "7mer-m8"))
            m8_core_starts.add(p_core)
        elif has_a1:
            raw_hits.append((p_core, p_core + 7, "7mer-A1"))
        else:
            raw_hits.append((p_core, p_core + 6, "6mer"))
        p_core = seq.find(rc_2_7, p_core + 1)
    if include_offset_6mer:
        p_off = seq.find(rc_3_8, 0)
        while p_off != -1:
            if (p_off + 1) not in m8_core_starts:
                raw_hits.append((p_off, p_off + 6, "offset-6mer"))
            p_off = seq.find(rc_3_8, p_off + 1)
    dedup_1based: list[tuple[int, int, str]] = []
    seen_raw: set[tuple[int, int, str]] = set()
    for pos, end0, stype in raw_hits:
        if (pos, end0, stype) in seen_raw:
            continue
        seen_raw.add((pos, end0, stype))
        dedup_1based.append((pos + 1, end0, stype))
    return dedup_1based


def _annotate_verified_db_sites_on_utr_profiles(
    conn: sqlite3.Connection,
    site_bundle: dict[str, Any],
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None,
    utr_consolidation_meta: dict[str, dict[str, Any]],
    *,
    sequence_overrides: dict[str, str] | None = None,
    reclassified_out: dict[tuple[str, str], list[tuple[str, int, int, str, str]]] | None = None,
) -> dict[tuple[str, str], list[tuple[str, int, int]]]:
    """Map Reference-DB binding sites onto sequence-backed UTR isoform classes by owner-keyed canonical motif + site-type verification.

    Enforces two strict biological invariants (Reviewer Item 2 / Stage 2):
      1. Owner isolation: verification is keyed per `(guide:<canonical> | fam:<family>, utr_class, coord)` in
         `verifiedDbSitesByOwner` — a motif belonging to `miR-125b` at `120-127` NEVER validates `miR-411` at `120-127`.
      2. Site-type preservation vs reclassification: if a DB `8mer` (`100-107`) is weakened to a `6mer` (`101-106`) in the
         provided 3'UTR FASTA, it is NOT retained with stale `8mer` biochemical `K_D`; instead it is omitted from
         `verifiedDbSitesByOwner` and `mapped_class_intervals` so `scan_utr_sequences_for_mirna_sites` emits the exact
         reclassified `6mer` site (`reclassified_out`).
    """
    mapped_class_intervals: dict[tuple[str, str], list[tuple[str, int, int]]] = {}
    if not utr_isoform_profiles or not utr_consolidation_meta or not site_bundle.get("has_sites"):
        return mapped_class_intervals

    seq_by_mir: dict[str, str] = {}
    tables = {str(r[0]) for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
    if "mirna_sequence_map" in tables:
        for r_ms in conn.execute("SELECT canonical_name, sequence FROM mirna_sequence_map").fetchall():
            cm_s = str(r_ms[0] or "").strip()
            ms_s = str(r_ms[1] or "").strip().upper().replace("T", "U")
            if cm_s and len(ms_s) >= 8:
                seq_by_mir[cm_s] = ms_s
    if "mirna_catalog" in tables:
        cat_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(mirna_catalog)").fetchall()}
        if {"canonical_name", "sequence"} <= cat_cols:
            for r_mc in conn.execute("SELECT canonical_name, sequence FROM mirna_catalog").fetchall():
                cm_c = str(r_mc[0] or "").strip()
                ms_c = str(r_mc[1] or "").strip().upper().replace("T", "U")
                if cm_c and len(ms_c) >= 8 and cm_c not in seq_by_mir:
                    seq_by_mir[cm_c] = ms_c
    if sequence_overrides:
        for k_ov, v_ov in sequence_overrides.items():
            if v_ov and len(v_ov) >= 8:
                seq_by_mir[str(k_ov)] = str(v_ov).strip().upper().replace("T", "U")

    fams_to_mirs: dict[str, list[str]] = {}
    if "targetscan_family_member" in tables:
        for r_fm in conn.execute("SELECT targetscan_family, canonical_name FROM targetscan_family_member").fetchall():
            fams_to_mirs.setdefault(str(r_fm[0]), []).append(str(r_fm[1]))

    owner_seqs_cache: dict[str, tuple[str, ...]] = {}

    def _get_owner_seqs(owner_tag: str) -> tuple[str, ...]:
        if owner_tag not in owner_seqs_cache:
            if owner_tag.startswith("guide:"):
                gm_k = owner_tag[6:]
                s_g = seq_by_mir.get(gm_k)
                owner_seqs_cache[owner_tag] = (s_g,) if s_g else ()
            elif owner_tag.startswith("fam:"):
                fk_k = owner_tag[4:]
                uniq_sq: list[str] = []
                for m_f in fams_to_mirs.get(fk_k, ()):
                    sq_f = seq_by_mir.get(m_f)
                    if sq_f and sq_f not in uniq_sq:
                        uniq_sq.append(sq_f)
                owner_seqs_cache[owner_tag] = tuple(uniq_sq)
            else:
                owner_seqs_cache[owner_tag] = ()
        return owner_seqs_cache[owner_tag]

    scanned_genes = set(utr_consolidation_meta.keys()) & set(utr_isoform_profiles.keys())
    if not scanned_genes:
        return mapped_class_intervals

    explicit_aff_source_by_row: dict[tuple[str, str, str, int, int], str] = {}
    ph_sc = ",".join("?" for _ in scanned_genes)
    default_schema_aff_sources = {"targetscan_kd_biochemical", "targetscan_context_plus_plus", "targetscan"}
    for tbl_nm, owner_col, pfx_ow in (
        ("target_guide_binding_site", "canonical_name", "guide:"),
        ("target_binding_site", "targetscan_family", "fam:"),
    ):
        if tbl_nm in tables:
            t_cols = {str(r[1]) for r in conn.execute(f"PRAGMA table_info({tbl_nm})").fetchall()}
            src_col_nm = next((c for c in ("affinity_source", "evidence_source", "affinity_provenance") if c in t_cols), None)
            if src_col_nm is not None:
                for rw_src in conn.execute(
                    f"SELECT {owner_col}, gene_symbol, transcript_id, utr_start, utr_end, {src_col_nm} "
                    f"FROM {tbl_nm} WHERE gene_symbol IN ({ph_sc}) AND {src_col_nm} IS NOT NULL AND TRIM({src_col_nm}) != ''",
                    tuple(sorted(scanned_genes)),
                ).fetchall():
                    raw_lbl = str(rw_src[5]).strip()
                    if raw_lbl.lower() in default_schema_aff_sources:
                        continue
                    k_src = (
                        f"{pfx_ow}{str(rw_src[0] or '')}",
                        str(rw_src[1] or ""),
                        str(rw_src[2] or ""),
                        int(rw_src[3] or 0),
                        int(rw_src[4] or 0),
                    )
                    explicit_aff_source_by_row[k_src] = raw_lbl

    db_sites_by_gene: dict[
        str,
        list[tuple[str, str, int, int, str, float, float, float, float, float | None, str, tuple[str, ...]]],
    ] = {g: [] for g in scanned_genes}
    by_gene_guide_b = site_bundle.get("by_gene_guide")
    by_gene_family_b = site_bundle.get("by_gene_family")
    if isinstance(by_gene_guide_b, dict) and isinstance(by_gene_family_b, dict):
        # Fast O(|scanned_genes|) indexed lookup (`E-02`: avoids scanning all 348,725 DB tuples per FASTA call)
        for gn_s in sorted(scanned_genes):
            for gm, r_db in by_gene_guide_b.get(gn_s, ()):
                ot_g = f"guide:{gm}"
                gm_seqs = _get_owner_seqs(ot_g)
                _gn_r, tx_s, us_s, ue_s, st_s, ucs_s, wcs_s, dair_s, ka_s = r_db[:9]
                lnkd_s = float(r_db[9]) if (len(r_db) >= 10 and r_db[9] is not None) else None
                aff_src_s = str(r_db[10] or "").strip() if (len(r_db) >= 11 and r_db[10] is not None) else ""
                if ue_s > 0:
                    if not aff_src_s and explicit_aff_source_by_row:
                        aff_src_s = explicit_aff_source_by_row.get(
                            (ot_g, str(gn_s), str(tx_s or ""), int(us_s), int(ue_s)), ""
                        )
                    db_sites_by_gene[gn_s].append(
                        (
                            ot_g,
                            str(tx_s or ""),
                            int(us_s),
                            int(ue_s),
                            str(st_s or ""),
                            float(ucs_s),
                            float(wcs_s),
                            float(dair_s),
                            float(ka_s),
                            lnkd_s,
                            aff_src_s,
                            gm_seqs,
                        )
                    )
            for fk, r_db in by_gene_family_b.get(gn_s, ()):
                ot_f = f"fam:{fk}"
                fk_seqs = _get_owner_seqs(ot_f)
                _gn_r, tx_s, us_s, ue_s, st_s, ucs_s, wcs_s, dair_s, ka_s = r_db[:9]
                if site_bundle.get("has_guide_sites") and _ec._is_guide_specific_3prime_compensatory_site(str(st_s or "")):
                    continue
                lnkd_s = float(r_db[9]) if (len(r_db) >= 10 and r_db[9] is not None) else None
                aff_src_s = str(r_db[10] or "").strip() if (len(r_db) >= 11 and r_db[10] is not None) else ""
                if ue_s > 0:
                    if not aff_src_s and explicit_aff_source_by_row:
                        aff_src_s = explicit_aff_source_by_row.get(
                            (ot_f, str(gn_s), str(tx_s or ""), int(us_s), int(ue_s)), ""
                        )
                    db_sites_by_gene[gn_s].append(
                        (
                            ot_f,
                            str(tx_s or ""),
                            int(us_s),
                            int(ue_s),
                            str(st_s or ""),
                            float(ucs_s),
                            float(wcs_s),
                            float(dair_s),
                            float(ka_s),
                            lnkd_s,
                            aff_src_s,
                            fk_seqs,
                        )
                    )
    else:
        for gm, g_rows in (site_bundle.get("by_guide") or {}).items():
            ot_g = f"guide:{gm}"
            gm_seqs = _get_owner_seqs(ot_g)
            for r_db in g_rows:
                gn_s, tx_s, us_s, ue_s, st_s, ucs_s, wcs_s, dair_s, ka_s = r_db[:9]
                lnkd_s = float(r_db[9]) if (len(r_db) >= 10 and r_db[9] is not None) else None
                aff_src_s = str(r_db[10] or "").strip() if (len(r_db) >= 11 and r_db[10] is not None) else ""
                if gn_s in db_sites_by_gene and ue_s > 0:
                    if not aff_src_s and explicit_aff_source_by_row:
                        aff_src_s = explicit_aff_source_by_row.get(
                            (ot_g, str(gn_s), str(tx_s or ""), int(us_s), int(ue_s)), ""
                        )
                    db_sites_by_gene[gn_s].append(
                        (
                            ot_g,
                            str(tx_s or ""),
                            int(us_s),
                            int(ue_s),
                            str(st_s or ""),
                            float(ucs_s),
                            float(wcs_s),
                            float(dair_s),
                            float(ka_s),
                            lnkd_s,
                            aff_src_s,
                            gm_seqs,
                        )
                    )
        for fk, f_rows in (site_bundle.get("by_family") or {}).items():
            ot_f = f"fam:{fk}"
            fk_seqs = _get_owner_seqs(ot_f)
            for r_db in f_rows:
                gn_s, tx_s, us_s, ue_s, st_s, ucs_s, wcs_s, dair_s, ka_s = r_db[:9]
                if site_bundle.get("has_guide_sites") and _ec._is_guide_specific_3prime_compensatory_site(str(st_s or "")):
                    continue
                lnkd_s = float(r_db[9]) if (len(r_db) >= 10 and r_db[9] is not None) else None
                aff_src_s = str(r_db[10] or "").strip() if (len(r_db) >= 11 and r_db[10] is not None) else ""
                if gn_s in db_sites_by_gene and ue_s > 0:
                    if not aff_src_s and explicit_aff_source_by_row:
                        aff_src_s = explicit_aff_source_by_row.get(
                            (ot_f, str(gn_s), str(tx_s or ""), int(us_s), int(ue_s)), ""
                        )
                    db_sites_by_gene[gn_s].append(
                        (
                            ot_f,
                            str(tx_s or ""),
                            int(us_s),
                            int(ue_s),
                            str(st_s or ""),
                            float(ucs_s),
                            float(wcs_s),
                            float(dair_s),
                            float(ka_s),
                            lnkd_s,
                            aff_src_s,
                            fk_seqs,
                        )
                    )

    def _geom_median_pos(vals: list[float]) -> float:
        s_v = sorted(max(1e-18, float(x)) for x in vals)
        n_v = len(s_v)
        if n_v == 1 or (s_v[-1] - s_v[0]) <= 1e-12 * max(1.0, s_v[-1]):
            return float(vals[0])
        mid_v = n_v // 2
        return s_v[mid_v] if (n_v % 2 == 1) else math.sqrt(s_v[mid_v - 1] * s_v[mid_v])

    eff_reclass_out: dict[tuple[str, str], list[tuple[str, int, int, str, str]]] = (
        reclassified_out if reclassified_out is not None else {}
    )
    wc_pairs = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")}
    wobble_pairs = {("G", "U"), ("U", "G")}

    def _verify_3prime_compensatory_site_in_utr(
        utr_rna_in: str,
        guide_seqs_in: tuple[str, ...],
        db_us_in: int,
        db_ue_in: int,
    ) -> tuple[int, int] | None:
        """Verify guide-specific 3'-compensatory pairing (`g12..g18` WC >= 4 contiguous overlapping `g13..g16`) AND imperfect seed."""
        u_seq = utr_rna_in.upper().replace("T", "U")
        u_len = len(u_seq)
        for g_raw in guide_seqs_in:
            g_s = g_raw.strip().upper().replace("T", "U")
            if len(g_s) < 17:
                continue
            # 1) Check imperfect/wobble seed alignment near `[db_us_in .. db_ue_in]` (g2..g8 antiparallel against 7-nt UTR window):
            #    Requires >= 4 WC/wobble pairs AND at least 1 mismatch/wobble in g2..g7 (NOT an intact canonical 6mer/7mer/8mer!).
            seed_g2_g7 = g_s[1:7]  # 6 nt: g2..g7
            seed_ok_pos: tuple[int, int] | None = None
            for delta_s in (0, -1, 1, -2, 2):
                s0 = (db_us_in - 1) + delta_s
                # g7..g2 pairs antiparallel at u_seq[s0 + 1 : s0 + 7] (when span is 8 nt: g8..g1) or u_seq[s0 : s0 + 6] (when span is 7 nt)
                for off_w in (0, 1):
                    w_st = s0 + off_w
                    w_en = w_st + 6
                    if w_st < 0 or w_en > u_len:
                        continue
                    wc_cnt = 0
                    pair_cnt = 0
                    for k_sd in range(6):
                        g_nt = seed_g2_g7[k_sd]  # g2..g7
                        u_nt = u_seq[w_en - 1 - k_sd]  # antiparallel 3'->5'
                        if (g_nt, u_nt) in wc_pairs:
                            wc_cnt += 1
                            pair_cnt += 1
                        elif (g_nt, u_nt) in wobble_pairs:
                            pair_cnt += 1
                    # Must have partial seed complementarity (>= 4 WC/wobble pairs, >= 3 WC) AND NOT a perfect 6/6 WC canonical core
                    if pair_cnt >= 4 and wc_cnt >= 3 and wc_cnt < 6:
                        seed_ok_pos = (max(1, db_us_in + delta_s), min(u_len, db_ue_in + delta_s))
                        break
                if seed_ok_pos is not None:
                    break
            if seed_ok_pos is None:
                continue

            # 2) Verify strong guide-specific 3' Watson-Crick pairing (`g12..g22`, 0-based `11..22`, centered on `g13..g17` `12..16`
            #    or extensive distal `g15..g22` `>=5` contiguous WC such as `let-7`/`LIN41`) within coherent antiparallel registers
            #    `d_off in [max(11, seed_start0), seed_start0 + 11]` (`P1-05`: prevents random distant upstream homopolymer hits).
            seed_start0 = seed_ok_pos[0] - 1
            up_lo = max(0, seed_start0 - 25)
            up_hi = seed_start0
            if up_hi - up_lo < 4:
                continue
            g3_end = min(len(g_s), 23)  # up to g23 (0-based 11..22)
            found_3p_wc = False
            for d_off in range(max(11, seed_start0), seed_start0 + 12):
                run_wc = 0
                core_wc = 0
                distal_wc = 0
                best_run = 0
                best_core = 0
                best_distal = 0
                for g_idx in range(11, g3_end):
                    u_idx = d_off - g_idx
                    if up_lo <= u_idx < up_hi and (g_s[g_idx], u_seq[u_idx]) in wc_pairs:
                        run_wc += 1
                        if 12 <= g_idx <= 16:
                            core_wc += 1
                        if g_idx >= 14:
                            distal_wc += 1
                        if run_wc > best_run:
                            best_run = run_wc
                            best_core = max(best_core, core_wc)
                            best_distal = max(best_distal, distal_wc)
                    else:
                        run_wc = 0
                        core_wc = 0
                        distal_wc = 0
                if (best_run >= 4 and best_core >= 2) or (best_run >= 5 and best_distal >= 4):
                    found_3p_wc = True
                    break
            if found_3p_wc:
                return seed_ok_pos
        return None

    for gn in sorted(scanned_genes):
        prof_list = utr_isoform_profiles[gn]
        seq_entries_g = [e for e in prof_list if str(e.get("sequence") or "")]
        if not seq_entries_g:
            continue
        all_src_bases = {
            sb
            for ge in seq_entries_g
            for sb in (ge.get("sourceTranscriptBases") or ())
            if sb
        }
        for iso_e in seq_entries_g:
            seq_e = str(iso_e.get("sequence") or "")
            e_len = len(seq_e)
            src_bases_e = set(iso_e.get("sourceTranscriptBases") or ())
            common_pref = int(iso_e.get("commonProximalPrefixNt") or 0)
            syn_tx_id = str(iso_e.get("transcriptId") or "").split(".", 1)[0].strip()
            sh_e = float(iso_e.get("expressionShare") or 0.0)
            v_by_owner: dict[str, set[str]] = {}
            v_all_legacy: set[str] = set()
            phys_groups_by_owner: dict[tuple[str, int, int, str], list[dict[str, Any]]] = {}
            hits_cache_e: dict[str, list[tuple[int, int, str]]] = {}

            for (
                owner_tag,
                tx_s,
                us_s,
                ue_s,
                raw_db_st,
                ucs_s,
                wcs_s,
                dair_s,
                ka_s,
                lnkd_s,
                aff_src_s,
                ow_seqs,
            ) in db_sites_by_gene.get(gn, ()):
                if e_len + 2 < ue_s or e_len < max(1, us_s - 2) or not ow_seqs:
                    continue
                tx_b = tx_s.split(".", 1)[0].strip() if tx_s else ""
                if tx_b and all_src_bases and tx_b in all_src_bases and tx_b not in src_bases_e and common_pref < ue_s:
                    continue
                if owner_tag not in hits_cache_e:
                    merged_h: list[tuple[int, int, str]] = []
                    seen_h: set[tuple[int, int, str]] = set()
                    for sq_o in ow_seqs:
                        for h_tup in _scan_canonical_mirna_hits_in_utr(seq_e, sq_o, include_offset_6mer=True):
                            if h_tup not in seen_h:
                                seen_h.add(h_tup)
                                merged_h.append(h_tup)
                    hits_cache_e[owner_tag] = merged_h
                cand_hits = hits_cache_e[owner_tag]

                aligned_hits: list[tuple[int, int, str]] = []
                for h_us, h_ue, h_st in cand_hits:
                    ov_len = min(h_ue, ue_s) - max(h_us, us_s) + 1
                    if (
                        (us_s <= h_us and h_ue <= ue_s)
                        or (h_us <= us_s and ue_s <= h_ue)
                        or (ov_len >= 6 and abs(h_us - us_s) <= 2 and abs(h_ue - ue_s) <= 2)
                    ):
                        aligned_hits.append((h_us, h_ue, h_st))

                is_3p_comp_db = _ec._is_guide_specific_3prime_compensatory_site(raw_db_st)
                if is_3p_comp_db:
                    norm_3p_lbl = "3prime_comp_3" if str(raw_db_st).strip().endswith("3") else "3prime_comp_2"
                    # NEVER transfer 3'-compensatory DB contextScore/kaRel onto a core canonical seed hit (`8mer`, `7mer-m8`, `7mer-A1`, `6mer`),
                    # while preserving classic g2-mismatch `3prime_comp_2/3` sites whose g3..g8 pairing also matches `"offset-6mer"` (`S-02`)!
                    core_canonical_hits = [
                        ht for ht in aligned_hits if ht[2] not in {"offset-6mer", "offset_6mer"}
                    ]
                    comp_verified = (
                        None
                        if core_canonical_hits
                        else _verify_3prime_compensatory_site_in_utr(seq_e, ow_seqs, us_s, ue_s)
                    )
                    if comp_verified is not None:
                        phys_us, phys_ue = comp_verified
                        # Remove overlapping offset-6mer fallback hit so the verified 3prime_comp_2/3 site is not duplicated or demoted
                        if aligned_hits and owner_tag in hits_cache_e:
                            hits_cache_e[owner_tag] = [
                                ht_c for ht_c in hits_cache_e[owner_tag]
                                if not (
                                    ht_c[2] in {"offset-6mer", "offset_6mer"}
                                    and abs(ht_c[0] - phys_us) <= 2
                                    and abs(ht_c[1] - phys_ue) <= 2
                                )
                            ]
                        local_flank_ctx = seq_e[max(0, phys_us - 1 - 18) : min(e_len, phys_ue + 15)]
                        phys_groups_by_owner.setdefault((owner_tag, phys_us, phys_ue, norm_3p_lbl), []).append(
                            {
                                "transcriptId": tx_s,
                                "txBase": tx_b,
                                "utrStart": us_s,
                                "utrEnd": ue_s,
                                "siteType": norm_3p_lbl,
                                "contextScore": ucs_s,
                                "weightedContextScore": wcs_s,
                                "defaultSiteAir": dair_s,
                                "kaRel": ka_s,
                                "predictedLnKd": lnkd_s,
                                "affinitySourceId": aff_src_s,
                                "localFlankContext": local_flank_ctx,
                            }
                        )
                        for ck in {f"{us_s}-{ue_s}", f"{phys_us}-{phys_ue}"}:
                            ow_set = v_by_owner.setdefault(owner_tag, set())
                            ow_set.add(ck)
                            v_all_legacy.add(ck)
                            if tx_b:
                                ow_set.add(f"{tx_b}:{ck}")
                                v_all_legacy.add(f"{tx_b}:{ck}")
                        if syn_tx_id and sh_e > _ec.ACTIVE_SITE_AVAILABILITY_MIN:
                            iv_list = mapped_class_intervals.setdefault((owner_tag, gn), [])
                            iv_tup = (syn_tx_id, phys_us, phys_ue)
                            if iv_tup not in iv_list:
                                iv_list.append(iv_tup)
                    elif aligned_hits and syn_tx_id and sh_e > _ec.ACTIVE_SITE_AVAILABILITY_MIN:
                        rc_list = eff_reclass_out.setdefault((owner_tag, gn), [])
                        for h_us, h_ue, h_st in aligned_hits:
                            rc_tup = (syn_tx_id, min(max(1, h_us), h_ue), h_ue, norm_3p_lbl, h_st)
                            if rc_tup not in rc_list:
                                rc_list.append(rc_tup)
                    continue

                if not aligned_hits:
                    continue

                db_st_norm = _normalize_canonical_site_type_label(raw_db_st)
                exact_type_hits = [
                    ht for ht in aligned_hits if (db_st_norm is None or ht[2] == db_st_norm)
                ]
                if exact_type_hits:
                    best_ht = min(
                        exact_type_hits,
                        key=lambda ht: (abs(ht[0] - us_s) + abs(ht[1] - ue_s), ht[0], ht[1]),
                    )
                    phys_us = min(max(1, int(best_ht[0])), int(best_ht[1]))
                    phys_ue = int(best_ht[1])
                    phys_st = str(best_ht[2])
                    local_flank_ctx = seq_e[max(0, phys_us - 1 - 15) : min(e_len, phys_ue + 15)]
                    phys_groups_by_owner.setdefault((owner_tag, phys_us, phys_ue, phys_st), []).append(
                        {
                            "transcriptId": tx_s,
                            "txBase": tx_b,
                            "utrStart": us_s,
                            "utrEnd": ue_s,
                            "siteType": raw_db_st or phys_st,
                            "contextScore": ucs_s,
                            "weightedContextScore": wcs_s,
                            "defaultSiteAir": dair_s,
                            "kaRel": ka_s,
                            "predictedLnKd": lnkd_s,
                            "affinitySourceId": aff_src_s,
                            "localFlankContext": local_flank_ctx,
                        }
                    )
                    for ck in {f"{us_s}-{ue_s}", f"{phys_us}-{phys_ue}"}:
                        ow_set = v_by_owner.setdefault(owner_tag, set())
                        ow_set.add(ck)
                        v_all_legacy.add(ck)
                        if tx_b:
                            ow_set.add(f"{tx_b}:{ck}")
                            v_all_legacy.add(f"{tx_b}:{ck}")
                    if syn_tx_id and sh_e > _ec.ACTIVE_SITE_AVAILABILITY_MIN:
                        iv_list = mapped_class_intervals.setdefault((owner_tag, gn), [])
                        iv_tup = (syn_tx_id, phys_us, phys_ue)
                        if iv_tup not in iv_list:
                            iv_list.append(iv_tup)
                elif syn_tx_id and sh_e > _ec.ACTIVE_SITE_AVAILABILITY_MIN and db_st_norm is not None:
                    rc_list = eff_reclass_out.setdefault((owner_tag, gn), [])
                    for h_us, h_ue, h_st in aligned_hits:
                        rc_tup = (syn_tx_id, min(max(1, h_us), h_ue), h_ue, db_st_norm, h_st)
                        if rc_tup not in rc_list:
                            rc_list.append(rc_tup)

            phys_by_owner_out: dict[str, list[dict[str, Any]]] = {}
            for (ok_p, p_us, p_ue, p_st), grp_rows in sorted(phys_groups_by_owner.items()):
                dedup_annots: list[dict[str, Any]] = []
                seen_ann_k: set[tuple[str, int, int, str, float, float | None, str]] = set()
                # Separate independent affinity-evidence provenance from transcript-projection duplicates (Reviewer Priority 1):
                # Replicating an identical affinity estimate across 1, 2, or 10 transcript IDs or shifted transcript coordinates
                # on the same physical sequence context gets exactly ONE vote in `indep_evidence_pool`.
                indep_evidence_pool: list[dict[str, Any]] = []
                seen_indep_ev_k: set[tuple[str, str, str, float, float | None, float]] = set()
                for ar in sorted(
                    grp_rows,
                    key=lambda r_a: (
                        str(r_a.get("affinitySourceId") or ""),
                        float(r_a["kaRel"]),
                        str(r_a["transcriptId"]),
                        int(r_a["utrStart"]),
                        int(r_a["utrEnd"]),
                    ),
                ):
                    src_id_norm = str(ar.get("affinitySourceId") or "").strip()
                    ak_sig = (
                        str(ar["transcriptId"]),
                        int(ar["utrStart"]),
                        int(ar["utrEnd"]),
                        str(ar["siteType"]),
                        round(float(ar["kaRel"]), 12),
                        round(float(ar["predictedLnKd"]), 12) if ar["predictedLnKd"] is not None else None,
                        src_id_norm,
                    )
                    if ak_sig not in seen_ann_k:
                        seen_ann_k.add(ak_sig)
                        dedup_annots.append(ar)
                    model_basis = (
                        src_id_norm
                        if src_id_norm
                        else (
                            "biochemical_ln_kd_model"
                            if ar["predictedLnKd"] is not None
                            else "targetscan_context_plus_plus_model"
                        )
                    )
                    ev_prov_sig = (
                        model_basis,
                        str(ar.get("localFlankContext") or ""),
                        str(p_st),
                        round(float(ar["kaRel"]), 9),
                        round(float(ar["predictedLnKd"]), 9) if ar["predictedLnKd"] is not None else None,
                        round(float(ar["contextScore"]), 6),
                    )
                    if ev_prov_sig not in seen_indep_ev_k:
                        seen_indep_ev_k.add(ev_prov_sig)
                        indep_evidence_pool.append({**ar, "resolvedAffinitySource": model_basis})
                biochem_pool = [r_a for r_a in indep_evidence_pool if r_a["predictedLnKd"] is not None]
                active_pool = biochem_pool if biochem_pool else indep_evidence_pool
                ka_vals = [float(r_a["kaRel"]) for r_a in active_pool]
                ucs_vals = [float(r_a["contextScore"]) for r_a in active_pool]
                dair_vals = [float(r_a["defaultSiteAir"]) for r_a in active_pool]
                adopted_ka = _geom_median_pos(ka_vals)
                if max(ucs_vals) - min(ucs_vals) <= 1e-12:
                    adopted_ucs = ucs_vals[0]
                else:
                    adopted_ucs = _ec._median_float(ucs_vals)
                adopted_dair = max(dair_vals) if dair_vals else 1.0
                if biochem_pool:
                    lnkd_vals = [float(r_a["predictedLnKd"]) for r_a in biochem_pool if r_a["predictedLnKd"] is not None]
                    if max(lnkd_vals) - min(lnkd_vals) <= 1e-12:
                        adopted_lnkd: float | None = lnkd_vals[0]
                    else:
                        adopted_lnkd = -math.log(max(1e-18, adopted_ka))
                    res_rule = "biochemical_kd_median_across_independent_affinity_evidence"
                else:
                    lnkd_vals = []
                    adopted_lnkd = None
                    res_rule = "context_score_median_across_independent_affinity_evidence"
                all_ka_all = [float(r_a["kaRel"]) for r_a in indep_evidence_pool]
                all_ucs_all = [float(r_a["contextScore"]) for r_a in indep_evidence_pool]
                has_disc = bool(
                    len(indep_evidence_pool) >= 2
                    and (
                        (max(all_ka_all) - min(all_ka_all)) > 1e-9 * max(1.0, max(all_ka_all))
                        or (max(all_ucs_all) - min(all_ucs_all)) > 1e-9
                    )
                )
                phys_by_owner_out.setdefault(ok_p, []).append(
                    {
                        "utrStart": p_us,
                        "utrEnd": p_ue,
                        "siteType": p_st,
                        "adoptedContextScore": adopted_ucs,
                        "adoptedDefaultAir": adopted_dair,
                        "adoptedKaRel": adopted_ka,
                        "adoptedLnKd": adopted_lnkd,
                        "hasBiochemKd": bool(biochem_pool),
                        "affinityResolutionRule": res_rule,
                        "affinityDiscrepancy": has_disc,
                        "minKaRel": min(all_ka_all),
                        "maxKaRel": max(all_ka_all),
                        "minContextScore": min(all_ucs_all),
                        "maxContextScore": max(all_ucs_all),
                        "minLnKd": min(lnkd_vals) if lnkd_vals else None,
                        "maxLnKd": max(lnkd_vals) if lnkd_vals else None,
                        "independentAffinityEvidenceCount": len(indep_evidence_pool),
                        "corroboratingAnnotationCount": len(dedup_annots),
                        "independentAffinityEvidence": [
                            {
                                "affinitySource": str(r_i["resolvedAffinitySource"]),
                                "siteType": str(p_st),
                                "contextScore": round(float(r_i["contextScore"]), 6),
                                "kaRel": round(float(r_i["kaRel"]), 8),
                                "predictedLnKd": (
                                    round(float(r_i["predictedLnKd"]), 6)
                                    if r_i["predictedLnKd"] is not None
                                    else None
                                ),
                            }
                            for r_i in indep_evidence_pool
                        ],
                        "corroboratingDbAnnotations": [
                            {
                                "transcriptId": str(r_a["transcriptId"]),
                                "utrStart": int(r_a["utrStart"]),
                                "utrEnd": int(r_a["utrEnd"]),
                                "siteType": str(r_a["siteType"]),
                                "affinitySourceId": str(r_a.get("affinitySourceId") or ""),
                                "contextScore": round(float(r_a["contextScore"]), 6),
                                "kaRel": round(float(r_a["kaRel"]), 8),
                                "predictedLnKd": (
                                    round(float(r_a["predictedLnKd"]), 6)
                                    if r_a["predictedLnKd"] is not None
                                    else None
                                ),
                            }
                            for r_a in dedup_annots
                        ],
                    }
                )

            tx_cls_e = str(iso_e.get("transcriptId") or "")
            iso_e["verifiedPhysicalDbSitesByOwner"] = phys_by_owner_out
            iso_e["verifiedDbSitesByOwner"] = {ok_k: sorted(ok_v) for ok_k, ok_v in sorted(v_by_owner.items())}
            iso_e["reclassifiedDbSitesByOwner"] = {
                ok_r[0]: [list(tr_x) for tr_x in rv_list]
                for ok_r, rv_list in sorted(eff_reclass_out.items())
                if ok_r[1] == gn and any(tr_x[0] in {tx_cls_e, syn_tx_id} for tr_x in rv_list)
            }
            iso_e["verifiedDbSiteCoords"] = sorted(v_all_legacy)
            iso_e["dbSitesSequenceVerified"] = True

    return mapped_class_intervals


def scan_utr_sequences_for_mirna_sites(
    mirna_name: str,
    guide_rna: str,
    utr_entries: list[dict[str, str]],
    expressed_genes: set[str],
    *,
    gene_isoform_ratios: dict[str, float] | None = None,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = None,
    site_isoform_ratios: dict[str, dict[str, float]] | None = None,
    existing_intervals_by_gene: dict[str, list[tuple[str, int, int]]] | None = None,
    reclassified_intervals_by_gene: dict[str, list[tuple[str, int, int, str, str]]] | None = None,
    include_offset_6mer: bool = True,
    corroborated_out: dict[str, Any] | None = None,
) -> tuple[list[TargetCandidate], list[tuple[str, str, int, int, str, float, float, float]], dict[str, int]]:
    """Scan actual 3'UTR sequences to determine exact 1-based coordinates of 8mer, 7mer-m8, 7mer-A1, and 6mer sites.

    Consolidates identical 3'UTR sequences within each gene first so duplicate transcript IDs never multiply binding
    sites, and partitions distinct 3'UTR sequences by expression share. Evaluates the single maximal canonical match
    (`8mer > 7mer-m8 > 7mer-A1 > 6mer`) at EVERY distinct `g2..g7` core alignment without masking partially overlapping
    neighbor sites (resolved by 1D interval DP). Identical physical sites with identical canonical site type in
    `existing_intervals_by_gene` are merged into ONE site with combined provenance rather than double-counted, while
    sites whose canonical site type changed in FASTA (`8mer -> 6mer`, `reclassified_intervals_by_gene`) replace the
    stale DB site with exact sequence-derived site parameters.
    """
    g_seq = guide_rna.strip().upper().replace("T", "U")
    if len(g_seq) < 8 or not utr_entries:
        if corroborated_out is not None:
            corroborated_out["corroboratedSiteCount"] = 0
            corroborated_out["corroboratedGenes"] = set()
            corroborated_out["reclassifiedSiteCount"] = 0
            corroborated_out["reclassifiedGenes"] = set()
        return [], [], {}
    utr_entries, utr_isoform_profiles, _scan_meta = consolidate_gene_utr_sequence_isoforms(
        utr_entries,
        utr_isoform_profiles=utr_isoform_profiles,
        gene_isoform_ratios=gene_isoform_ratios,
    )
    type_params: dict[str, tuple[float, float]] = {
        "8mer": (-0.46, -4.10),
        "7mer-m8": (-0.28, -3.05),
        "7mer-A1": (-0.19, -2.55),
        "6mer": (-0.08, -1.45),
        "offset-6mer": (-0.04, -0.85),
        "3prime_comp": (-0.22, -2.65),
    }

    scanned_sites_by_gene: dict[str, list[tuple[str, str, int, int, str, float, float, float]]] = {}
    type_counts: Counter[str] = Counter()
    corroborated_genes: set[str] = set()
    corroborated_site_cnt = 0
    reclassified_genes: set[str] = set()
    reclassified_site_cnt = 0
    tdmd_sites_out: list[dict[str, Any]] = []
    wc_scan_pairs = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")}
    wob_scan_pairs = wc_scan_pairs | {("G", "U"), ("U", "G")}

    for u_ent in utr_entries:
        gn = str(u_ent["gene"])
        if gn not in expressed_genes:
            continue
        tx = str(u_ent["transcriptId"] or "")
        tx_base = tx.split(".", 1)[0] if tx else ""
        seq = str(u_ent["sequence"])
        seq_len = len(seq)
        known_ivs = (existing_intervals_by_gene or {}).get(gn, [])
        reclass_ivs = (reclassified_intervals_by_gene or {}).get(gn, [])

        hits_1based = _scan_canonical_mirna_hits_in_utr(seq, g_seq, include_offset_6mer=include_offset_6mer)
        # De novo 3'-compensatory site scan (`P1-05`: 5-6 WC/wobble imperfect seed + >=5 contiguous WC 3' helix with >=2 distinct bases)
        if len(g_seq) >= 19 and seq_len >= 22:
            canon_cov = [(h_s, h_e) for h_s, h_e, _hst in hits_1based]
            g3_lim = min(len(g_seq), 23)
            s0 = 12
            while s0 <= seq_len - 7:
                us_c = s0 + 1
                ue_c = s0 + 7
                if any(not (ue_c < cs_0 or us_c > ce_0) for cs_0, ce_0 in canon_cov):
                    s0 += 1
                    continue
                wc_seed = 0
                pair_seed = 0
                seed_bases: set[str] = set()
                for k_sd in range(7):
                    g_ch = g_seq[7 - k_sd]
                    u_ch = seq[s0 + k_sd]
                    if (g_ch, u_ch) in wc_scan_pairs:
                        wc_seed += 1
                        pair_seed += 1
                        seed_bases.add(u_ch)
                    elif (g_ch, u_ch) in wob_scan_pairs:
                        pair_seed += 1
                if wc_seed >= 5 and pair_seed >= 6 and len(seed_bases) >= 2:
                    up_lo_c = max(0, s0 - 25)
                    matched_3p_c = False
                    for d_off_c in range(max(11, s0), s0 + 12):
                        run_3p = 0
                        core_3p = 0
                        best_3p = 0
                        best_core_3p = 0
                        bases_3p: set[str] = set()
                        for gi_3 in range(11, g3_lim):
                            ui_3 = d_off_c - gi_3
                            if up_lo_c <= ui_3 < s0 and (g_seq[gi_3], seq[ui_3]) in wc_scan_pairs:
                                run_3p += 1
                                bases_3p.add(seq[ui_3])
                                if 12 <= gi_3 <= 16:
                                    core_3p += 1
                                if run_3p > best_3p:
                                    best_3p = run_3p
                                    best_core_3p = max(best_core_3p, core_3p)
                            else:
                                run_3p = 0
                                core_3p = 0
                        if len(bases_3p) >= 2 and best_3p >= 5 and best_core_3p >= 3:
                            matched_3p_c = True
                            break
                    if matched_3p_c:
                        hits_1based.append((us_c, ue_c, "3prime_comp"))
                        canon_cov.append((us_c, ue_c))
                        s0 += 7
                        continue
                s0 += 1

        found_for_entry: list[tuple[int, int, str, float, float]] = []
        for us_1, ue_1, stype in hits_1based:
            if stype != "3prime_comp" and len(g_seq) >= 19:
                td_chk = _ec.detect_tdmd_susceptible_pairing(seq, g_seq, us_1, ue_1)
                if td_chk is not None and td_chk.get("tdmdSusceptible"):
                    tdmd_sites_out.append(
                        {
                            "gene": gn,
                            "transcriptId": tx,
                            "utrStart": us_1,
                            "utrEnd": ue_1,
                            "siteType": stype,
                            **td_chk,
                        }
                    )
            pos = us_1 - 1
            end0 = ue_1
            enclosed_in_db = False
            for txb_0, s_0, e_0 in known_ivs:
                tx_ok = (not tx_base) or (not txb_0) or (tx_base == txb_0)
                if not tx_ok:
                    continue
                ov_len = min(ue_1, e_0) - max(us_1, s_0) + 1
                if (s_0 <= us_1 and ue_1 <= e_0) or (ov_len >= 6 and abs(us_1 - s_0) <= 1 and abs(ue_1 - e_0) <= 1):
                    enclosed_in_db = True
                    break
            if enclosed_in_db:
                u_cor, _ = _ec.resolve_site_availability_for_gene(
                    gn,
                    us_1,
                    ue_1,
                    1.0,
                    site_transcript_id=tx,
                    gene_isoform_ratios=gene_isoform_ratios,
                    utr_isoform_profiles=utr_isoform_profiles,
                    site_isoform_ratios=site_isoform_ratios,
                )
                if u_cor > _ec.ACTIVE_SITE_AVAILABILITY_MIN:
                    corroborated_site_cnt += 1
                    corroborated_genes.add(gn)
            else:
                base_cs, base_ln_kd = type_params[stype]
                flank = seq[max(0, pos - 30) : pos] + seq[end0 : min(seq_len, end0 + 30)]
                au_frac = (
                    sum(1 for ch in flank if ch in {"A", "U"}) / float(len(flank))
                    if flank
                    else 0.55
                )
                au_mult = max(0.65, min(1.45, 1.0 + 0.90 * (au_frac - 0.55)))
                eff_cs = base_cs * au_mult
                eff_ka = math.exp(-base_ln_kd) * au_mult
                found_for_entry.append((us_1, ue_1, stype, eff_cs, eff_ka))
                type_counts[stype] += 1
                for txb_r, sr_0, er_0, _old_st, new_st in reclass_ivs:
                    txr_ok = (not tx_base) or (not txb_r) or (tx_base == txb_r)
                    if txr_ok and sr_0 == us_1 and er_0 == ue_1 and new_st == stype:
                        reclassified_site_cnt += 1
                        reclassified_genes.add(gn)
                        break

        found_for_entry.sort(key=lambda x: (x[0], x[1], x[2]))
        for us_1, ue_1, stype, eff_cs, eff_ka in found_for_entry:
            u_gs, _ = _ec.resolve_site_availability_for_gene(
                gn,
                us_1,
                ue_1,
                1.0,
                site_transcript_id=tx,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=utr_isoform_profiles,
                site_isoform_ratios=site_isoform_ratios,
            )
            if u_gs <= _ec.ACTIVE_SITE_AVAILABILITY_MIN:
                continue
            scanned_sites_by_gene.setdefault(gn, []).append(
                (gn, tx, us_1, ue_1, stype, round(eff_cs, 6), 1.0, round(eff_ka, 8))
            )

    cands_out: list[TargetCandidate] = []
    flat_sites: list[tuple[str, str, int, int, str, float, float, float]] = []
    for gn, gs_list in sorted(scanned_sites_by_gene.items()):
        flat_sites.extend(gs_list)
        tot_unadj = math.fsum(x[5] for x in gs_list)
        tot_w = 0.0
        u_vals: list[float] = []
        spans: list[str] = []
        stypes_seen: list[str] = []
        for _g, _tx, us_1, ue_1, stype, acs, dair, _aka in gs_list:
            u_gs, _ = _ec.resolve_site_availability_for_gene(
                gn,
                us_1,
                ue_1,
                dair,
                site_transcript_id=_tx,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=utr_isoform_profiles,
                site_isoform_ratios=site_isoform_ratios,
            )
            tot_w += _ec.compute_weighted_cs_from_air(acs, u_gs)
            u_vals.append(u_gs)
            spans.append(f"{us_1}-{ue_1}")
            if stype not in stypes_seen:
                stypes_seen.append(stype)
        if tot_w >= -1e-6:
            continue
        cands_out.append(
            _ec.TargetCandidate(
                gene_symbol=gn,
                targetscan_family=f"utr_scan:{mirna_name}",
                context_score=round(tot_unadj, 6),
                context_score_percentile=72,
                weighted_context_score=round(tot_w, 6),
                weighted_context_score_percentile=72,
                prediction_rank=9997,
                site_count=len(gs_list),
                representative_transcript_id=gs_list[0][1],
                site_type_summary="+".join(stypes_seen),
                utr_span=";".join(spans[:6]),
                mean_isoform_ratio=round(sum(u_vals) / max(1, len(u_vals)), 4),
            )
        )
    if corroborated_out is not None:
        corroborated_out["corroboratedSiteCount"] = corroborated_site_cnt
        corroborated_out["corroboratedGenes"] = corroborated_genes
        corroborated_out["reclassifiedSiteCount"] = reclassified_site_cnt
        corroborated_out["reclassifiedGenes"] = reclassified_genes
        corroborated_out["tdmdSusceptibleSites"] = tdmd_sites_out
    return cands_out, flat_sites, dict(type_counts)


def run_option_isomir(db_path: Path, payload: dict[str, Any], results_root: Path) -> dict[str, Any]:
    job_id = str(payload.get("jobId") or "").strip()
    raw_original = str(payload.get("originalMirna") or "").strip()
    raw_isomir_a = str(payload.get("isomirA") or "").strip()
    raw_isomir_b = str(payload.get("isomirB") or "").strip()
    if not all([job_id, raw_original, raw_isomir_a]):
        raise ValueError("jobId, originalMirna, and isomirA are required.")
    raw_pct_a = payload.get("isomirAPercent") if payload.get("isomirAPercent") is not None else payload.get("percentA", 20)
    raw_pct_b = payload.get("isomirBPercent") if payload.get("isomirBPercent") is not None else payload.get("percentB", 0)
    percent_a = percentage_value(raw_pct_a, "isomirAPercent")
    percent_b = percentage_value(raw_pct_b, "isomirBPercent") if raw_isomir_b else 0
    if percent_a + percent_b > 100:
        raise ValueError("The combined 5' isomiR percentage cannot exceed 100%.")
    if percent_a + percent_b <= 0:
        raise ValueError("At least one 5' isomiR percentage must be > 0%.")
    cand_mode = str(payload.get("isomirCandidateMode") or "db_plus_sequence_shifted").strip().lower()
    if cand_mode not in {
        "db_only",
        "db_plus_sequence_shifted",
        "db_plus_experimental",
        "db_plus_utr_sequence_scan",
        "utr_sequence_scan",
    }:
        raise ValueError(
            "isomirCandidateMode must be 'db_only', 'db_plus_sequence_shifted', 'db_plus_experimental', "
            "'db_plus_utr_sequence_scan', or 'utr_sequence_scan'."
        )
    exp_affinity_mode = str(payload.get("experimentalAffinityMode") or "depth_invariant_prior").strip().lower()
    if exp_affinity_mode not in {"depth_invariant_prior", "legacy_read_depth_proxy"}:
        raise ValueError(
            "experimentalAffinityMode must be 'depth_invariant_prior' or 'legacy_read_depth_proxy'."
        )
    raw_utr_seq_input = (
        payload.get("utrSequences")
        if payload.get("utrSequences") is not None
        else payload.get("utrSequencesText")
    )
    step2_supplied_iso_utr_seqs = bool(
        raw_utr_seq_input is not None and (not isinstance(raw_utr_seq_input, str) or raw_utr_seq_input.strip())
    )
    utr_seq_entries = parse_utr_sequences_payload(raw_utr_seq_input)
    option_run_id = uuid.uuid4().hex[:10]

    in_mem_iso = payload.get("_inMemoryState")
    state = in_mem_iso if isinstance(in_mem_iso, dict) else _ec.load_analysis_state(results_root, job_id)
    if not utr_seq_entries and isinstance(state.get("utrSequenceEntries"), list) and state["utrSequenceEntries"]:
        utr_seq_entries = [dict(x) for x in state["utrSequenceEntries"] if isinstance(x, dict)]
    if cand_mode in {"db_plus_utr_sequence_scan", "utr_sequence_scan"} and not utr_seq_entries:
        raise ValueError(f"isomirCandidateMode={cand_mode!r} requires non-empty utrSequences or utrSequencesText.")
    with _ec._open_pinned_reference_snapshot(db_path) as (conn, _pinned_bundle, pinned_db_hash):
        _ec._check_state_with_pinned_conn(state, db_path, conn, pinned_db_hash)
        ctx_iso = _ec.resolve_step2_execution_context(conn, state, payload)
        eff_cfg_iso = ctx_iso["eff_cfg"]
        eff_hash_iso = str(ctx_iso["eff_hash"])
        saved_hash_iso = str(ctx_iso["saved_hash"])
        needs_recomp_iso = bool(ctx_iso["needs_recompute_a"])
        overridden_fields_iso = list(ctx_iso["overridden_fields"])
        is_ago2_ip_iso = bool(ctx_iso["is_ago2_ip_input"])
        baseline_tpm = {str(k): float(v) for k, v in (state.get("baselineTpm") or state.get("dataA") or {}).items()}
        eff_mm_iso = str(ctx_iso["matching_mode"])
        eff_nmir_iso = int(ctx_iso["max_mirna_molecules"])
        eff_nmrna_iso = int(ctx_iso["max_mrna_molecules"])
        repression = float(ctx_iso["repression_strength"])
        repression_mode = str(ctx_iso["repression_mode"])
        ago2_loading_mode = str(ctx_iso["ago2_loading_mode"])
        ago2_pool_mode = str(ctx_iso["ago2_pool_mode"])
        continuous_survival_formula = str(ctx_iso["continuous_survival_formula"])
        coupled_kinetic_calibration_mode = str(ctx_iso["coupled_kinetic_calibration_mode"])
        post_binding_efficacy_mode = str(ctx_iso["post_binding_efficacy_mode"])
        masked_target_mirnas = ctx_iso["masked_target_mirnas"]
        masked_site_keys = ctx_iso["masked_site_keys"]
        close_site_interaction_mode = str(ctx_iso["close_site_interaction_mode"])
        steric_exclusion_gap_nt = ctx_iso["steric_exclusion_gap_nt"]
        unindexed_guide_bg_sink = float(ctx_iso["unindexed_guide_bg_sink"])
        unindexed_guide_bg_sink_mode = str(ctx_iso["unindexed_guide_bg_sink_mode"])
        gene_isoform_ratios = ctx_iso["gene_isoform_ratios"]
        user_utr_isoform_profiles = ctx_iso["utr_isoform_profiles"]
        site_isoform_ratios = ctx_iso["site_isoform_ratios"]
        user_site_aff_overrides = ctx_iso["site_affinity_overrides"]

        raw_utr_seq_entries_orig = [dict(x) for x in utr_seq_entries]
        raw_input_utr_count = len(utr_seq_entries)
        utr_seq_entries, utr_isoform_profiles, utr_consolidation_meta = consolidate_gene_utr_sequence_isoforms(
            utr_seq_entries,
            utr_isoform_profiles=user_utr_isoform_profiles,
            gene_isoform_ratios=gene_isoform_ratios,
        )
        _ec.validate_site_affinity_overrides_against_utr_profiles(
            user_site_aff_overrides,
            utr_isoform_profiles,
            utr_consolidation_meta,
        )
        raw_state_weights_init = state.get("rawMirnaWeights")
        if is_ago2_ip_iso:
            base_mirna_weight_sum = (
                float(state["baseMirnaWeightSum"])
                if state.get("baseMirnaWeightSum") is not None and isinstance(state.get("baselineAgo2IpMeasurement"), dict)
                else math.fsum(
                    max(0.0, float(v))
                    for v in (raw_state_weights_init if isinstance(raw_state_weights_init, dict) and raw_state_weights_init else state["mirnaWeights"]).values()
                )
            )
        elif (
            ago2_loading_mode != _ec.parse_ago2_loading_mode(state["ago2LoadingMode"])
            and isinstance(raw_state_weights_init, dict)
            and raw_state_weights_init
        ):
            recal_base_iso = _ec.calibrate_mirna_weights_for_ago2(
                conn,
                {str(k): float(v) for k, v in raw_state_weights_init.items()},
                ago2_loading_mode,
            )
            base_mirna_weight_sum = math.fsum(max(0.0, float(v)) for v in recal_base_iso.values())
        else:
            base_mirna_weight_sum = (
                float(state["baseMirnaWeightSum"])
                if state.get("baseMirnaWeightSum") is not None
                else math.fsum(max(0.0, float(v)) for v in state["mirnaWeights"].values())
            )
        rank_coupling_beta = float(ctx_iso["rank_coupling_beta"])
        active_fraction = float(ctx_iso["active_mirna_fraction"])
        seed = int(ctx_iso["seed"])
        pre_warnings: list[str] = []
        if overridden_fields_iso:
            pre_warnings.append(
                f"モデル設定統合解決注記 [unified_step2_config_applied]: 5' isomiR解析でモデル設定 "
                f"({', '.join(overridden_fields_iso)}) を反映しました。"
            )

        orig_seq_override = _normalize_custom_mature_sequence(payload.get("originalSequence"), "originalSequence")
        iso_a_seq_override = _normalize_custom_mature_sequence(payload.get("isomirASequence"), "isomirASequence")
        iso_b_seq_override = _normalize_custom_mature_sequence(payload.get("isomirBSequence"), "isomirBSequence") if raw_isomir_b else None

        has_external_site_evidence = bool(
            utr_seq_entries
            or payload.get("experimentalBindingSites") is not None
            or payload.get("experimentalSites") is not None
            or str(payload.get("experimentalSitesText") or "").strip()
        )
        original = _ec.canonical_from_payload(conn, raw_original)
        orig_in_db_iso = _ec.is_targetscan_registered(conn, original)
        try:
            isomir_a = _ec.canonical_from_payload(conn, raw_isomir_a)
        except ValueError:
            if (has_external_site_evidence or orig_in_db_iso) and iso_a_seq_override:
                isomir_a = raw_isomir_a.strip()
            else:
                raise
        if raw_isomir_b:
            try:
                isomir_b = _ec.canonical_from_payload(conn, raw_isomir_b)
            except ValueError:
                if (has_external_site_evidence or orig_in_db_iso) and iso_b_seq_override:
                    isomir_b = raw_isomir_b.strip()
                else:
                    raise
        else:
            isomir_b = ""

        chosen = [original, isomir_a] + ([isomir_b] if isomir_b else [])
        if len(set(chosen)) != len(chosen):
            raise ValueError("originalMirna and 5' isomiR isoform(s) must be distinct.")
        if not _ec.is_targetscan_registered(conn, original) and not utr_seq_entries:
            raise ValueError(
                f"Original miRNA has no TargetScan default predictions in the reference DB: {original}"
            )
        allow_virtual_seq_a = bool(has_external_site_evidence or (orig_in_db_iso and cand_mode != "db_only" and iso_a_seq_override))
        allow_virtual_seq_b = bool(has_external_site_evidence or (orig_in_db_iso and cand_mode != "db_only" and iso_b_seq_override))
        for idx_iso_c, item in enumerate(chosen[1:]):
            if not _ec.is_targetscan_registered(conn, item):
                allow_this_v = allow_virtual_seq_a if idx_iso_c == 0 else allow_virtual_seq_b
                if not allow_this_v or cand_mode == "db_only":
                    raise ValueError(f"5' isomiR has no TargetScan default predictions: {item}")
                pre_warnings.append(
                    f"参照DB未収録5' isomiR解析 [{item}]: TargetScan標準ファミリー予測には未登録ですが、"
                    "提供された5'シフト成熟配列・3'UTR配列走査・実験的結合部位データから直接結合座標と親和性を確定して評価します。"
                )

        cleavage_a = verify_5p_isomir_relationship(
            conn,
            original,
            isomir_a,
            original_sequence_override=orig_seq_override,
            candidate_sequence_override=iso_a_seq_override,
            allow_unindexed_candidate=allow_virtual_seq_a,
        )
        cleavage_b = (
            verify_5p_isomir_relationship(
                conn,
                original,
                isomir_b,
                original_sequence_override=orig_seq_override,
                candidate_sequence_override=iso_b_seq_override,
                allow_unindexed_candidate=allow_virtual_seq_b,
            )
            if isomir_b
            else None
        )
        cleavage_diagnostics = [cleavage_a] + ([cleavage_b] if cleavage_b is not None else [])
        resolved_mature_seq_by_iso: dict[str, str] = {
            original: str(cleavage_a["originalSequence"]),
            isomir_a: str(cleavage_a["isomirSequence"]),
        }
        if isomir_b and cleavage_b is not None:
            resolved_mature_seq_by_iso[isomir_b] = str(cleavage_b["isomirSequence"])
        seq_overrides_map: dict[str, str] = {}
        if orig_seq_override:
            seq_overrides_map[original] = orig_seq_override
        if iso_a_seq_override or not bool(cleavage_a.get("isomirInReferenceCatalog", True)):
            seq_overrides_map[isomir_a] = str(cleavage_a["isomirSequence"])
        if isomir_b and cleavage_b is not None and (iso_b_seq_override or not bool(cleavage_b.get("isomirInReferenceCatalog", True))):
            seq_overrides_map[isomir_b] = str(cleavage_b["isomirSequence"])
        external_seq_correspondence: dict[str, dict[str, Any]] = {}
        for cd in cleavage_diagnostics:
            ext_c = cd.get("externalSequenceCorrespondence") or {}
            for role_k in ("original", "isomir"):
                rc = ext_c.get(role_k) or {}
                if rc.get("name"):
                    external_seq_correspondence[str(rc["name"])] = {
                        **rc,
                        "mirnaName": rc["name"],
                        "db5pNt": rc["referenceDb5pNt"],
                        "input5pNt": rc["applied5pNt"],
                        "dbAgo2Bias": rc["referenceDbAgo2Bias"],
                    }
                if rc.get("customSequenceProvided") and not rc.get("fullMatureSequenceMatch"):
                    pre_warnings.append(
                        f"成熟配列指定注記 [{rc['name']}]: 2-8 nt seed ({cd['originalSeed' if role_k == 'original' else 'isomirSeed']}) は"
                        f"参照DBと一致 (seedMatch=True) していますが、全長成熟配列は参照DBと異なります "
                        f"(DB 5'-{rc['referenceDb5pNt']} -> 指定配列 5'-{rc['applied5pNt']}, "
                        f"AGO2装填係数 {rc['referenceDbAgo2Bias']:.2f} -> {rc['appliedAgo2Bias']:.2f})。"
                    )

        if payload.get("experimentalBindingSites") is not None:
            raw_exp_sites = payload.get("experimentalBindingSites")
        elif payload.get("experimentalSites") is not None:
            raw_exp_sites = payload.get("experimentalSites")
        else:
            raw_exp_sites = payload.get("experimentalSitesText")
        allowed_custom_iso_map = {m_i.lower(): m_i for m_i in chosen}
        exp_sites_map = _parse_experimental_isomir_sites(
            conn, raw_exp_sites, allowed_custom_names=allowed_custom_iso_map
        )
        expressed_genes = {g for g, v in baseline_tpm.items() if float(v) > 0.0}
        gene_ranks = {g: idx + 1 for idx, g in enumerate(sorted(baseline_tpm, key=lambda k: (-baseline_tpm[k], k)))}
        site_bundle = _ec._get_db_binding_site_bundle(conn)
        utr_scanned_genes = {str(ent["gene"]) for ent in utr_seq_entries}

        # Tier 1: Reference DB conserved targets per isoform (skipped only when pure utr_sequence_scan is requested)
        db_targets_by_iso: dict[str, set[str]] = {m_iso: set() for m_iso in chosen}
        evidence_by_iso_gene: dict[str, dict[str, str]] = {m_iso: {} for m_iso in chosen}
        affinity_source_by_iso_gene: dict[str, dict[str, str]] = {m_iso: {} for m_iso in chosen}
        exp_reads_by_iso_gene: dict[str, dict[str, float | None]] = {m_iso: {} for m_iso in chosen}
        exp_site_cnt_by_iso_gene: dict[str, dict[str, int]] = {m_iso: {} for m_iso in chosen}
        existing_intervals_by_iso_gene: dict[str, dict[str, list[tuple[str, int, int]]]] = {
            m_iso: {} for m_iso in chosen
        }
        extra_cands_by_mirna: dict[str, list[TargetCandidate]] = {}
        extra_sites_by_mirna: dict[str, list[tuple[Any, ...]]] = {}
        fams_by_iso: dict[str, list[str]] = {m_iso: _ec.target_families_for_mirna(conn, m_iso) for m_iso in chosen}

        verified_db_class_ivs: dict[tuple[str, str], list[tuple[str, int, int]]] = {}
        reclass_db_class_ivs: dict[tuple[str, str], list[tuple[str, int, int, str, str]]] = {}
        reclassified_by_iso_gene: dict[str, dict[str, list[tuple[str, int, int, str, str]]]] = {
            m_iso: {} for m_iso in chosen
        }
        if utr_seq_entries:
            verified_db_class_ivs = _annotate_verified_db_sites_on_utr_profiles(
                conn,
                site_bundle,
                utr_isoform_profiles,
                utr_consolidation_meta,
                sequence_overrides=seq_overrides_map,
                reclassified_out=(reclass_db_class_ivs if cand_mode != "utr_sequence_scan" else None),
            )

        if cand_mode != "utr_sequence_scan":
            for m_iso in chosen:
                db_cands = _ec.load_candidates(
                    conn,
                    m_iso,
                    gene_ranks,
                    gene_isoform_ratios=gene_isoform_ratios,
                    utr_isoform_profiles=utr_isoform_profiles,
                    site_isoform_ratios=site_isoform_ratios,
                    masked_site_keys=masked_site_keys,
                    physical_site_affinity_overrides=user_site_aff_overrides,
                    auto_scan_utr_sequences=False,
                )
                db_set = {c.gene_symbol for c in db_cands if c.gene_symbol in expressed_genes}
                db_targets_by_iso[m_iso] = db_set
                evidence_by_iso_gene[m_iso] = {g: "reference_db" for g in db_set}
                iso_fams = fams_by_iso[m_iso]
                for g_db in db_set:
                    affinity_source_by_iso_gene[m_iso][g_db] = _classify_db_gene_affinity_source(
                        site_bundle,
                        iso_fams,
                        g_db,
                        canonical_name=m_iso,
                        gene_isoform_ratios=gene_isoform_ratios,
                        utr_isoform_profiles=utr_isoform_profiles,
                        site_isoform_ratios=site_isoform_ratios,
                    )
                if site_bundle["has_sites"]:
                    iso_site_lists = _ec._resolve_canonical_guide_db_site_records(site_bundle, m_iso, iso_fams)
                    for s_list_iso in iso_site_lists:
                        for gn_s, tx_s, us_s, ue_s, *_rest in s_list_iso:
                            if gn_s in expressed_genes and ue_s > 0:
                                if gn_s in utr_consolidation_meta:
                                    owner_keys = [(f"guide:{m_iso}", gn_s)] + [(f"fam:{fk}", gn_s) for fk in iso_fams]
                                    for ok_tup in owner_keys:
                                        if gn_s in db_set:
                                            for syn_tx_v, s_v, e_v in verified_db_class_ivs.get(ok_tup, ()):
                                                iv_target = (syn_tx_v, s_v, e_v)
                                                iv_dst = existing_intervals_by_iso_gene[m_iso].setdefault(gn_s, [])
                                                if iv_target not in iv_dst:
                                                    iv_dst.append(iv_target)
                                        for rc_tup in reclass_db_class_ivs.get(ok_tup, ()):
                                            rc_dst = reclassified_by_iso_gene[m_iso].setdefault(gn_s, [])
                                            if rc_tup not in rc_dst:
                                                rc_dst.append(rc_tup)
                                elif gn_s in db_set:
                                    txb_s = tx_s.split(".", 1)[0] if tx_s else ""
                                    existing_intervals_by_iso_gene[m_iso].setdefault(gn_s, []).append(
                                        (txb_s, min(max(1, us_s), ue_s), ue_s)
                                    )

        # Tier 2A: De novo 3'UTR sequence scanning (independent exact coordinates of retained 6mer and de novo 8mer/7mer sites!)
        collapsed_dup_total = sum(int(m["collapsedDuplicateCount"]) for m in utr_consolidation_meta.values())
        unknown_share_multi_seq_genes = sorted(
            gn_u
            for gn_u, m_u in utr_consolidation_meta.items()
            if m_u["shareStatus"] == "unknown_shares_admissible_range" and gn_u in expressed_genes
        )
        iso_share_guarantee_labels_ext = {
            **_ec.ISOFORM_SHARE_BOUND_GUARANTEE_LABELS,
            "coupled_antisymmetric_and_vertex_inner_range": (
                "連成系・反位相＋頂点探索による達成内界（外側保証なし・同符号時は未確定）"
            ),
        }
        phys_raw_db_ann_cnt = 0
        phys_dedup_site_cnt = 0
        phys_discrepancy_sites: list[dict[str, Any]] = []
        if utr_isoform_profiles:
            for gn_ps, plist_ps in sorted(utr_isoform_profiles.items()):
                for ie_ps in plist_ps:
                    pm_ps = ie_ps.get("verifiedPhysicalDbSitesByOwner")
                    if not isinstance(pm_ps, dict):
                        continue
                    for ok_ps, recs_ps in sorted(pm_ps.items()):
                        for pr_ps in recs_ps:
                            phys_dedup_site_cnt += 1
                            phys_raw_db_ann_cnt += int(pr_ps.get("corroboratingAnnotationCount") or 1)
                            if bool(pr_ps.get("affinityDiscrepancy")):
                                phys_discrepancy_sites.append(
                                    {
                                        "gene": gn_ps,
                                        "utrSequenceClass": str(ie_ps.get("transcriptId") or ""),
                                        "ownerTag": ok_ps,
                                        "utrStart": int(pr_ps["utrStart"]),
                                        "utrEnd": int(pr_ps["utrEnd"]),
                                        "siteType": str(pr_ps["siteType"]),
                                        "affinityResolutionRule": str(pr_ps.get("affinityResolutionRule") or ""),
                                        "adoptedKaRel": round(float(pr_ps["adoptedKaRel"]), 8),
                                        "minKaRel": round(float(pr_ps["minKaRel"]), 8),
                                        "maxKaRel": round(float(pr_ps["maxKaRel"]), 8),
                                        "independentAffinityEvidenceCount": int(
                                            pr_ps.get("independentAffinityEvidenceCount")
                                            or pr_ps.get("corroboratingAnnotationCount")
                                            or 1
                                        ),
                                        "corroboratingAnnotationCount": int(pr_ps.get("corroboratingAnnotationCount") or 1),
                                    }
                                )
        utr_scan_summary: dict[str, Any] = {
            "utrSequencesProvided": bool(utr_seq_entries),
            "rawInputTranscriptCount": raw_input_utr_count,
            "scannedTranscriptCount": len(utr_seq_entries),
            "consolidatedSequenceClassCount": len(utr_seq_entries),
            "collapsedDuplicateTranscriptCount": collapsed_dup_total,
            "unknownShareMultiSequenceGenes": unknown_share_multi_seq_genes,
            "scannedExpressedGeneCount": len(utr_scanned_genes & expressed_genes),
            "physicalSiteConsolidation": {
                "rawMatchedDbAnnotationCount": phys_raw_db_ann_cnt,
                "consolidatedPhysicalDbSiteCount": phys_dedup_site_cnt,
                "deduplicatedRedundantDbAnnotationCount": max(0, phys_raw_db_ann_cnt - phys_dedup_site_cnt),
                "affinityDiscrepancyPhysicalSiteCount": len(phys_discrepancy_sites),
                "affinityDiscrepancySites": phys_discrepancy_sites[:50],
            },
            "coordinateDerivationMode": (
                "de_novo_utr_sequence_scan_exclusive_db_replaced"
                if cand_mode == "utr_sequence_scan"
                else (
                    "de_novo_utr_sequence_scan_merged_with_db"
                    if utr_seq_entries
                    else ("partner_db_site_coordinate_projection" if cand_mode != "db_only" else "reference_db_only")
                )
            ),
            "affinityPriorBasis": "sequence_motif_au_heuristic_prior" if utr_seq_entries else "not_applicable",
            "affinityPriorLabel": (
                "配列モチーフ種別定数＋周辺30nt AU率からの事前値（生化学的実測K_Dではない）"
                if utr_seq_entries
                else "not_applicable"
            ),
            "shareBoundGuaranteeLabels": iso_share_guarantee_labels_ext,
            "referenceDbSitesReplacedForChosenGuides": cand_mode == "utr_sequence_scan",
            "scannedSitesByIsoform": {},
            "scannedSitesByMirna": {},
        }
        if utr_seq_entries and cand_mode != "db_only":
            for m_iso in chosen:
                m_seq_scan = resolved_mature_seq_by_iso.get(m_iso, "")
                corrob_info: dict[str, Any] = {}
                sc_cands, sc_sites, sc_type_cnts = scan_utr_sequences_for_mirna_sites(
                    m_iso,
                    m_seq_scan,
                    utr_seq_entries,
                    expressed_genes,
                    gene_isoform_ratios=gene_isoform_ratios,
                    utr_isoform_profiles=utr_isoform_profiles,
                    site_isoform_ratios=site_isoform_ratios,
                    existing_intervals_by_gene=existing_intervals_by_iso_gene[m_iso],
                    reclassified_intervals_by_gene=reclassified_by_iso_gene[m_iso],
                    corroborated_out=corrob_info,
                )
                corrob_genes_m: set[str] = set(corrob_info.get("corroboratedGenes") or ())
                corrob_sites_m = int(corrob_info.get("corroboratedSiteCount") or 0)
                reclass_genes_m: set[str] = set(corrob_info.get("reclassifiedGenes") or ())
                reclass_sites_m = int(corrob_info.get("reclassifiedSiteCount") or 0)
                utr_scan_summary["scannedSitesByIsoform"][m_iso] = {
                    "addedSiteCount": len(sc_sites),
                    "addedGeneCount": len(sc_cands),
                    "corroboratedDbSiteCount": corrob_sites_m,
                    "corroboratedDbGeneCount": len(corrob_genes_m),
                    "reclassifiedDbSiteCount": reclass_sites_m,
                    "reclassifiedDbGeneCount": len(reclass_genes_m),
                    "siteTypeCounts": sc_type_cnts,
                }
                utr_scan_summary["scannedSitesByMirna"][m_iso] = len(sc_sites)
                for g_cor in sorted(corrob_genes_m):
                    if g_cor in db_targets_by_iso[m_iso]:
                        evidence_by_iso_gene[m_iso][g_cor] = "reference_db+utr_sequence_scan_corroborated"
                if sc_sites:
                    extra_sites_by_mirna.setdefault(m_iso, []).extend(sc_sites)
                    for gn_s, tx_s, us_s, ue_s, *_r in sc_sites:
                        if ue_s > 0:
                            existing_intervals_by_iso_gene[m_iso].setdefault(gn_s, []).append(
                                (tx_s.split(".", 1)[0] if tx_s else "", min(max(1, us_s), ue_s), ue_s)
                            )
                for c_sc in sc_cands:
                    is_reclass_g = c_sc.gene_symbol in reclass_genes_m
                    if c_sc.gene_symbol in db_targets_by_iso[m_iso]:
                        evidence_by_iso_gene[m_iso][c_sc.gene_symbol] = (
                            "reference_db+utr_sequence_reclassified_site"
                            if is_reclass_g
                            else "reference_db+utr_sequence_scanned_site"
                        )
                        prev_lbl = affinity_source_by_iso_gene[m_iso].get(c_sc.gene_symbol) or "targetscan_kd_biochemical"
                        add_aff_lbl = (
                            "sequence_reclassified_motif_au_prior"
                            if is_reclass_g
                            else "sequence_motif_au_heuristic_prior"
                        )
                        if add_aff_lbl not in prev_lbl.split("+"):
                            affinity_source_by_iso_gene[m_iso][c_sc.gene_symbol] = f"{prev_lbl}+{add_aff_lbl}"
                    else:
                        extra_cands_by_mirna.setdefault(m_iso, []).append(c_sc)
                        evidence_by_iso_gene[m_iso][c_sc.gene_symbol] = (
                            "reference_db_coord_reclassified_by_utr_sequence"
                            if is_reclass_g
                            else "utr_sequence_scanned_site"
                        )
                        affinity_source_by_iso_gene[m_iso][c_sc.gene_symbol] = (
                            "sequence_reclassified_motif_au_prior"
                            if is_reclass_g
                            else "sequence_motif_au_heuristic_prior"
                        )

        # Tier 2B: Partner DB-site coordinate projection for genes WITHOUT explicit 3'UTR sequences
        if cand_mode in {"db_plus_sequence_shifted", "db_plus_experimental", "db_plus_utr_sequence_scan"}:
            non_scanned_expressed = expressed_genes - utr_scanned_genes

            def _register_shifted_pair(src_m: str, dst_m: str, sh_nt: int) -> None:
                if not non_scanned_expressed:
                    return
                c_pair, s_pair = _derive_shifted_seed_sites_for_pair(
                    conn,
                    src_m,
                    dst_m,
                    sh_nt,
                    db_targets_by_iso[dst_m],
                    non_scanned_expressed,
                    gene_isoform_ratios=gene_isoform_ratios,
                    utr_isoform_profiles=utr_isoform_profiles,
                    site_isoform_ratios=site_isoform_ratios,
                    dst_existing_intervals_by_gene=existing_intervals_by_iso_gene[dst_m],
                    sequence_overrides=seq_overrides_map,
                )
                if not c_pair and not s_pair:
                    return
                if s_pair:
                    extra_sites_by_mirna.setdefault(dst_m, []).extend(s_pair)
                    for gn_s, tx_s, us_s, ue_s, *_r in s_pair:
                        if ue_s > 0:
                            existing_intervals_by_iso_gene[dst_m].setdefault(gn_s, []).append(
                                (tx_s.split(".", 1)[0] if tx_s else "", min(max(1, us_s), ue_s), ue_s)
                            )
                for c in c_pair:
                    sh_aff_lbl = _classify_db_gene_affinity_source(
                        site_bundle,
                        fams_by_iso[src_m],
                        c.gene_symbol,
                        gene_isoform_ratios=gene_isoform_ratios,
                        utr_isoform_profiles=utr_isoform_profiles,
                        site_isoform_ratios=site_isoform_ratios,
                        shifted_mode=sh_nt,
                    )
                    if c.gene_symbol in db_targets_by_iso[dst_m]:
                        evidence_by_iso_gene[dst_m][c.gene_symbol] = "reference_db+sequence_derived_distinct_site"
                        prev_lbl = affinity_source_by_iso_gene[dst_m].get(c.gene_symbol) or "targetscan_kd_biochemical"
                        if sh_aff_lbl not in prev_lbl.split("+"):
                            affinity_source_by_iso_gene[dst_m][c.gene_symbol] = f"{prev_lbl}+{sh_aff_lbl}"
                    else:
                        extra_cands_by_mirna.setdefault(dst_m, []).append(c)
                        evidence_by_iso_gene[dst_m][c.gene_symbol] = "sequence_derived_shifted_seed"
                        affinity_source_by_iso_gene[dst_m][c.gene_symbol] = sh_aff_lbl

            shift_a = int(cleavage_a["shiftNt"])
            _register_shifted_pair(original, isomir_a, shift_a)
            _register_shifted_pair(isomir_a, original, -shift_a)
            if isomir_b and cleavage_b is not None:
                shift_b = int(cleavage_b["shiftNt"])
                _register_shifted_pair(original, isomir_b, shift_b)
                _register_shifted_pair(isomir_b, original, -shift_b)

        # Tier 3: Experimental binding observations (AGO-chimera / CLEAR-CLIP / CLASH) keyed by (mirna, gene, tx, start, end)
        if exp_sites_map and cand_mode != "db_only":
            for m_iso in chosen:
                new_exp_cands_by_gene: dict[str, list[tuple[str, int, int, float, float, float | None]]] = {}
                for exp_meta in (exp_sites_map.get(m_iso) or []):
                    g_exp = str(exp_meta["gene"])
                    if g_exp not in expressed_genes:
                        continue
                    reads_opt = exp_meta.get("reads")
                    reads_v: float | None = float(reads_opt) if reads_opt is not None else None
                    tx_v = str(exp_meta.get("transcriptId") or "")
                    txb_v = str(exp_meta.get("txBase") or "")
                    us_v = int(exp_meta["utrStart"])
                    ue_v = int(exp_meta["utrEnd"])
                    prev_r_gene = exp_reads_by_iso_gene[m_iso].get(g_exp)
                    if reads_v is not None:
                        exp_reads_by_iso_gene[m_iso][g_exp] = (
                            reads_v if prev_r_gene is None else math.fsum([prev_r_gene, reads_v])
                        )
                    elif g_exp not in exp_reads_by_iso_gene[m_iso]:
                        exp_reads_by_iso_gene[m_iso][g_exp] = None
                    exp_site_cnt_by_iso_gene[m_iso][g_exp] = exp_site_cnt_by_iso_gene[m_iso].get(g_exp, 0) + 1

                    existing_tier = evidence_by_iso_gene[m_iso].get(g_exp)
                    known_ivs = existing_intervals_by_iso_gene[m_iso].get(g_exp, [])
                    exact_same_site = False
                    if ue_v <= 0 and existing_tier is not None:
                        exact_same_site = True
                    elif ue_v > 0:
                        s_norm = min(max(1, us_v), ue_v)
                        for txb_0, s_0, e_0 in known_ivs:
                            tx_ok = (not txb_v) or (not txb_0) or (txb_v == txb_0)
                            if tx_ok and s_norm == s_0 and ue_v == e_0:
                                exact_same_site = True
                                break

                    has_explicit_exp_affinity = (
                        exp_meta.get("lnKd") is not None
                        or exp_meta.get("contextScore") is not None
                        or bool(str(exp_meta.get("siteType") or "").strip())
                        or exp_affinity_mode == "legacy_read_depth_proxy"
                    )
                    if exact_same_site:
                        # Exact same physical site (or unpositioned gene tag): corroborate without duplicating occupancy,
                        # while applying explicit experimental affinity (`lnKd` / `contextScore` / `siteType`) if supplied!
                        if has_explicit_exp_affinity:
                            exp_cs, exp_ka, exp_aff_src = _resolve_experimental_site_affinity(
                                exp_meta,
                                affinity_mode=exp_affinity_mode,
                            )
                            extra_sites_by_mirna.setdefault(m_iso, []).append(
                                (g_exp, tx_v, us_v, ue_v, "experimental_chimera", exp_cs, 1.0, exp_ka, True)
                            )
                            prev_aff_src = affinity_source_by_iso_gene[m_iso].get(g_exp)
                            if len(known_ivs) <= 1 or not prev_aff_src:
                                affinity_source_by_iso_gene[m_iso][g_exp] = exp_aff_src
                            elif exp_aff_src not in prev_aff_src.split("+"):
                                affinity_source_by_iso_gene[m_iso][g_exp] = f"{prev_aff_src}+{exp_aff_src}"
                        if existing_tier and existing_tier.startswith("reference_db"):
                            evidence_by_iso_gene[m_iso][g_exp] = "reference_db+experimental_binding"
                        elif existing_tier and existing_tier.startswith("sequence_derived"):
                            evidence_by_iso_gene[m_iso][g_exp] = "sequence_derived+experimental_binding"
                    else:
                        # Distinct physical binding site (including partially overlapping distinct coordinates, which
                        # sterically compete via the 1D interval transfer-matrix partition function!)
                        u_gs, _ = _ec.resolve_site_availability_for_gene(
                            g_exp,
                            us_v,
                            ue_v,
                            1.0,
                            site_transcript_id=tx_v,
                            gene_isoform_ratios=gene_isoform_ratios,
                            utr_isoform_profiles=utr_isoform_profiles,
                            site_isoform_ratios=site_isoform_ratios,
                        )
                        if u_gs <= _ec.ACTIVE_SITE_AVAILABILITY_MIN:
                            continue
                        exp_cs, exp_ka, exp_aff_src = _resolve_experimental_site_affinity(
                            exp_meta,
                            affinity_mode=exp_affinity_mode,
                        )
                        extra_sites_by_mirna.setdefault(m_iso, []).append(
                            (g_exp, tx_v, us_v, ue_v, "experimental_chimera", exp_cs, 1.0, exp_ka, False)
                        )
                        if ue_v > 0:
                            existing_intervals_by_iso_gene[m_iso].setdefault(g_exp, []).append(
                                (txb_v, min(max(1, us_v), ue_v), ue_v)
                            )
                        new_exp_cands_by_gene.setdefault(g_exp, []).append((tx_v, us_v, ue_v, exp_cs, u_gs, reads_v))
                        prev_aff_src = affinity_source_by_iso_gene[m_iso].get(g_exp)
                        if existing_tier and existing_tier.startswith("reference_db"):
                            evidence_by_iso_gene[m_iso][g_exp] = "reference_db+experimental_distinct_site"
                            base_lbl = prev_aff_src or "targetscan_kd_biochemical"
                            if exp_aff_src not in base_lbl.split("+"):
                                affinity_source_by_iso_gene[m_iso][g_exp] = f"{base_lbl}+{exp_aff_src}"
                        elif existing_tier and existing_tier.startswith("sequence_derived"):
                            evidence_by_iso_gene[m_iso][g_exp] = "sequence_derived+experimental_distinct_site"
                            base_lbl = prev_aff_src or "shifted_seed_attenuated_kd"
                            if exp_aff_src not in base_lbl.split("+"):
                                affinity_source_by_iso_gene[m_iso][g_exp] = f"{base_lbl}+{exp_aff_src}"
                        else:
                            evidence_by_iso_gene[m_iso][g_exp] = "experimental_binding_observed"
                            if prev_aff_src and exp_aff_src not in prev_aff_src.split("+"):
                                affinity_source_by_iso_gene[m_iso][g_exp] = f"{prev_aff_src}+{exp_aff_src}"
                            else:
                                affinity_source_by_iso_gene[m_iso][g_exp] = exp_aff_src

                for g_exp, site_items in sorted(new_exp_cands_by_gene.items()):
                    tot_cs = math.fsum(it[3] for it in site_items)
                    tot_wcs = math.fsum(_ec.compute_weighted_cs_from_air(it[3], it[4]) for it in site_items)
                    mean_u = sum(it[4] for it in site_items) / len(site_items)
                    spans_e = [f"{it[1]}-{it[2]}" for it in site_items if it[2] > 0]
                    extra_cands_by_mirna.setdefault(m_iso, []).append(
                        _ec.TargetCandidate(
                            gene_symbol=g_exp,
                            targetscan_family=f"exp:{m_iso}",
                            context_score=round(tot_cs, 6),
                            context_score_percentile=75,
                            weighted_context_score=round(tot_wcs, 6),
                            weighted_context_score_percentile=75,
                            prediction_rank=9998,
                            site_count=len(site_items),
                            representative_transcript_id=site_items[0][0],
                            site_type_summary="experimental_chimera",
                            utr_span=";".join(spans_e[:4]),
                            mean_isoform_ratio=round(mean_u, 4),
                        )
                    )

        orig_targets = set(evidence_by_iso_gene[original].keys())
        iso_targets: set[str] = set()
        for iso_name in chosen[1:]:
            iso_targets.update(evidence_by_iso_gene[iso_name].keys())

        raw_state_weights = state.get("rawMirnaWeights")
        use_raw_calibration = (
            isinstance(raw_state_weights, dict)
            and bool(raw_state_weights)
            and not is_ago2_ip_iso
        )
        source_weights = (
            {str(k): float(v) for k, v in raw_state_weights.items()}
            if isinstance(raw_state_weights, dict) and bool(raw_state_weights)
            else {str(k): float(v) for k, v in state["mirnaWeights"].items()}
        )

        meas_orig = max(0.0, float(source_weights.get(original, 0.0)))
        meas_iso_a = max(0.0, float(source_weights.get(isomir_a, 0.0)))
        meas_iso_b = max(0.0, float(source_weights.get(isomir_b, 0.0))) if isomir_b else 0.0
        meas_total = meas_orig + meas_iso_a + meas_iso_b
        if meas_total > 0.0:
            imputed_val: float | None = None
            measured_iso_share_pct: float | None = round(100.0 * (meas_iso_a + meas_iso_b) / meas_total, 2)
            if meas_orig > 0.0 and (meas_iso_a + meas_iso_b) > 0.0:
                abundance_source_mode = "measured_coexpression_reallocated"
            else:
                abundance_source_mode = "measured_single_isoform_virtual_split"
                pre_warnings.append(
                    f"5' isomiR量配分注記 [{abundance_source_mode}]: 入力ではヘアピン総量 ({meas_total:g}) のうち片方のみ検出されていたため、"
                    f"指定仮想比率 ({100 - percent_a - percent_b}% : {percent_a}%"
                    + (f" : {percent_b}%" if isomir_b else "")
                    + ") で配分しました。"
                )
        else:
            imputed_val = _ec.min_positive_expression(source_weights)
            measured_iso_share_pct = None
            abundance_source_mode = "imputed_from_absent_baseline"
            pre_warnings.append(
                f"未検出からの補完注意 [{abundance_source_mode}]: {original} / {isomir_a} は基準入力で未検出 (0) のため、"
                f"最小正値 ({imputed_val:g}) を仮想総量として補完し指定比率 ({100 - percent_a - percent_b}% : {percent_a}%) を適用しました。"
            )

        abundance_provenance = {
            "sourceMode": abundance_source_mode,
            "measuredOriginalAbundance": meas_orig,
            "measuredIsomirAAbundance": meas_iso_a,
            "measuredIsomirBAbundance": meas_iso_b if isomir_b else None,
            "measuredHairpinTotal": meas_total,
            "precursorTotalAbundance": meas_total if meas_total > 0.0 else imputed_val,
            "measuredIsomirSharePct": measured_iso_share_pct,
            "specifiedCanonicalPercent": 100 - percent_a - percent_b,
            "specifiedIsomirAPercent": percent_a,
            "specifiedIsomirBPercent": percent_b,
            "imputedTotalAbundance": imputed_val,
        }

        replace_db_mirnas_set = set(chosen) if cand_mode == "utr_sequence_scan" else None
        eff_site_ov_iso = (
            str(eff_cfg_iso["siteOverlapMode"])
            if eff_cfg_iso.get("siteOverlapMode") in _ec.VALID_SITE_OVERLAP_MODES
            else None
        )
        phys_cfg_iso = _ec.resolve_continuous_physics_config(
            eff_mm_iso,
            site_overlap_mode=eff_site_ov_iso,
            continuous_survival_formula=continuous_survival_formula,
            close_site_interaction_mode=close_site_interaction_mode,
            steric_exclusion_gap_nt=steric_exclusion_gap_nt,
        )
        eff_ov_iso = str(phys_cfg_iso["site_overlap_mode"])
        eff_gap_iso = int(phys_cfg_iso["steric_exclusion_gap_nt"])

        precomp_iso_mrna = (
            _ec.build_mrna_profile_from_weights(
                baseline_tpm,
                eff_nmrna_iso,
                seed=seed,
                include_molecule_stream=False,
            )
            if (eff_mm_iso in _ec.CONTINUOUS_MATCHING_MODES and baseline_tpm)
            else None
        )
        iso_unknown_set: set[str] | None = set(unknown_share_multi_seq_genes) if unknown_share_multi_seq_genes else None
        warm_ff_iso: list[dict[str, float] | None] = [None]

        def _run_isomir_scenario_sim(
            scenario_name: str,
            custom_utr_profiles: dict[str, list[dict[str, Any]]] | None,
            *,
            is_base_iso: bool = False,
            base_cal_iso: dict[str, dict[str, Any]] | None = None,
            affinity_bound_mode: str = "adopted",
            site_affinity_overrides: dict[tuple[str, str, int, int], tuple[float, float | None]] | None = None,
            inherit_user_overrides: bool = True,
        ) -> dict[str, Any]:
            if inherit_user_overrides:
                eff_aff_ov_iso = (
                    {**(user_site_aff_overrides or {}), **(site_affinity_overrides or {})}
                    if (user_site_aff_overrides or site_affinity_overrides)
                    else None
                )
            else:
                eff_aff_ov_iso = dict(site_affinity_overrides) if site_affinity_overrides else None
            split_w = isomir_weights(
                source_weights,
                original,
                isomir_a,
                isomir_b,
                percent_a,
                percent_b,
                scenario_name,
            )
            if use_raw_calibration:
                eff_weights = _ec.calibrate_mirna_weights_for_ago2(
                    conn,
                    split_w,
                    ago2_loading_mode,
                    sequence_overrides=seq_overrides_map if seq_overrides_map else None,
                )
                # Preserve precursor hairpin mass conservation under sublinear library compression (`W_hairpin^0.72`)
                # across BOTH single-isoform virtual split AND measured coexpression reallocation (`B-06` — eliminates `1.214x` phantom RISC!)
                if (
                    abundance_source_mode in {"measured_single_isoform_virtual_split", "measured_coexpression_reallocated"}
                    and ago2_loading_mode in {"calibrated", "calibrated_strict"}
                    and meas_total > 0.0
                ):
                    iso_active_keys = [k_i for k_i in (original, isomir_a, isomir_b) if k_i and split_w.get(k_i, 0.0) > 0.0]
                    if len(iso_active_keys) >= 2:
                        full_hairpin_mag = math.pow(meas_total, _ec.DEFAULT_AGO2_LOADING_GAMMA)
                        for k_i in iso_active_keys:
                            raw_share_k = float(split_w[k_i]) / meas_total
                            seq_k = (seq_overrides_map.get(k_i) if seq_overrides_map else None) or resolved_mature_seq_by_iso.get(k_i, "")
                            bias_k = _ec.AGO2_5P_NT_AFFINITY.get(seq_k[:1], 0.85) if seq_k else 0.85
                            eff_weights[k_i] = full_hairpin_mag * raw_share_k * bias_k
            else:
                eff_weights = dict(split_w)
                eff_iso_lm = (
                    _ec.parse_ago2_loading_mode(payload["ago2LoadingMode"])
                    if payload.get("ago2LoadingMode") not in (None, "")
                    else ago2_loading_mode
                )
                if seq_overrides_map and eff_iso_lm in {"calibrated", "calibrated_strict", "5nt_linear"}:
                    for cd_s in cleavage_diagnostics:
                        ext_s = cd_s.get("externalSequenceCorrespondence") or {}
                        orig_rc_s = ext_s.get("original") or {}
                        for rk_s in ("original", "isomir"):
                            rc_s = ext_s.get(rk_s) or {}
                            m_nm = str(rc_s.get("name") or "")
                            if m_nm in seq_overrides_map and eff_weights.get(m_nm, 0.0) > 0.0:
                                if rk_s == "isomir" and not bool(cd_s.get("isomirInReferenceCatalog", True)):
                                    ref_b = max(
                                        0.01,
                                        float(orig_rc_s.get("appliedAgo2Bias") or orig_rc_s.get("referenceDbAgo2Bias") or 0.85),
                                    )
                                else:
                                    ref_b = max(0.01, float(rc_s.get("referenceDbAgo2Bias") or 0.85))
                                app_b = float(rc_s.get("appliedAgo2Bias") or ref_b)
                                eff_weights[m_nm] *= app_b / ref_b
                    for m_nm, seq_ov_s in seq_overrides_map.items():
                        if m_nm != original and eff_weights.get(m_nm, 0.0) > 0.0 and not any(
                            str(((cd_x.get("externalSequenceCorrespondence") or {}).get("isomir") or {}).get("name") or "") == m_nm
                            for cd_x in cleavage_diagnostics
                        ):
                            orig_seq_ref = resolved_mature_seq_by_iso.get(original, "")
                            ref_b_o = _ec.AGO2_5P_NT_AFFINITY.get(orig_seq_ref[:1], 0.85) if orig_seq_ref else 0.85
                            app_b_i = _ec.AGO2_5P_NT_AFFINITY.get(seq_ov_s[:1], 0.85) if seq_ov_s else 0.85
                            eff_weights[m_nm] *= app_b_i / max(0.01, ref_b_o)
            eff_sum_now_iso = math.fsum(max(0.0, float(v_w)) for v_w in eff_weights.values())
            eff_base_w_sum_iso = (
                eff_sum_now_iso if (is_base_iso and not is_ago2_ip_iso and eff_sum_now_iso > 0.0) else base_mirna_weight_sum
            )
            is_cont_iso = eff_mm_iso in _ec.CONTINUOUS_MATCHING_MODES
            need_gm_maps = scenario_name in {"coexist", "only_original", "only_isomir_a"}
            sim_iso_out = _ec.simulate_expression_profile(
                conn,
                profile_id=int(state["profileId"]),
                input_type=str(state["inputType"]),
                mirna_weights=eff_weights,
                matching_mode=eff_mm_iso,
                max_mirna_molecules=eff_nmir_iso,
                max_mrna_molecules=eff_nmrna_iso,
                active_mirna_fraction=active_fraction,
                observed_cellular_occupancy_measured=bool(eff_cfg_iso.get("cellularOccupancyObserved", False)),
                repression_strength=repression,
                repression_mode=repression_mode,
                rank_coupling_beta=rank_coupling_beta,
                ago2_pool_mode=ago2_pool_mode,
                seed=seed,
                baseline_tpm=baseline_tpm if baseline_tpm else None,
                raw_mirna_weights=source_weights,
                continuous_survival_formula=continuous_survival_formula,
                coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
                is_baseline_state=is_base_iso,
                baseline_subpop_calibration_by_gene=(None if is_base_iso else base_cal_iso),
                post_binding_efficacy_mode=post_binding_efficacy_mode,
                masked_target_mirnas=masked_target_mirnas,
                masked_site_keys=masked_site_keys,
                close_site_interaction_mode=close_site_interaction_mode,
                steric_exclusion_gap_nt=steric_exclusion_gap_nt,
                unindexed_guide_background_sink=unindexed_guide_bg_sink,
                unindexed_guide_background_sink_mode=unindexed_guide_bg_sink_mode,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=custom_utr_profiles,
                site_isoform_ratios=site_isoform_ratios,
                base_mirna_weight_sum=eff_base_w_sum_iso,
                site_overlap_mode=eff_site_ov_iso,
                extra_candidates_by_mirna=extra_cands_by_mirna if extra_cands_by_mirna else None,
                extra_sites_by_mirna=extra_sites_by_mirna if extra_sites_by_mirna else None,
                replace_db_for_mirnas=replace_db_mirnas_set,
                physical_site_affinity_bound_mode=affinity_bound_mode,
                physical_site_affinity_overrides=eff_aff_ov_iso,
                include_match_rows=(not is_cont_iso),
                point_prediction_only=bool(is_cont_iso and not iso_unknown_set),
                skip_cf_sites=bool(is_cont_iso and not iso_unknown_set),
                cf_only_for_genes=(iso_unknown_set if (is_cont_iso and iso_unknown_set) else None),
                skip_isoform_bounds_and_alloc=bool(is_cont_iso and not iso_unknown_set),
                skip_per_mirna_gene_maps=bool(is_cont_iso and not need_gm_maps and not iso_unknown_set),
                auto_scan_utr_sequences=False,
                apo_ago2_turnover_ratio=float(eff_cfg_iso.get("apoAgo2TurnoverRatio", _ec.DEFAULT_APO_AGO2_TURNOVER_RATIO)),
                cds_decoy_demand_fraction=float(eff_cfg_iso.get("cdsDecoyDemandFraction", 0.0)),
                nonconserved_seed_sponge_fraction=float(eff_cfg_iso.get("nonconservedSeedSpongeFraction", 0.0)),
                cds_sponge_overlap_mode=str(eff_cfg_iso.get("cdsSpongeOverlapMode") or "non_overlapping_r07"),
                local_accessibility_mode=str(eff_cfg_iso.get("localAccessibilityMode") or "off"),
                precomputed_mrna_profile_and_ranks=(precomp_iso_mrna if custom_utr_profiles is utr_isoform_profiles else None),
                initial_f_free_by_guide=warm_ff_iso[0],
                tissue_code=str(state.get("tissue") or "") or None,
            )
            eq_iso_cur = sim_iso_out.get("per_guide_equilibrium")
            if isinstance(eq_iso_cur, dict) and eq_iso_cur:
                warm_ff_iso[0] = {
                    str(mk): float(vk.get("freeAgo2PerMrna", 0.0))
                    for mk, vk in eq_iso_cur.items()
                    if isinstance(vk, dict) and float(vk.get("freeAgo2PerMrna", 0.0)) > 0.0
                } or warm_ff_iso[0]
            return sim_iso_out

        coexist_base_w_sum_ref: list[float] = [base_mirna_weight_sum]
        simulations: dict[str, dict[str, Any]] = {}
        simulations["coexist"] = _run_isomir_scenario_sim("coexist", utr_isoform_profiles, is_base_iso=True)
        coexist_cal_iso = simulations["coexist"].get("baseline_subpop_calibration_by_gene")
        non_base_sim_memo: dict[tuple[tuple[str, float], ...], dict[str, Any]] = {}
        for scenario in ["no_original", "no_isomir", "only_original", "only_isomir_a", "neither"]:
            sw_key_m = tuple(
                sorted(
                    (str(k_m), round(float(v_m), 12))
                    for k_m, v_m in isomir_weights(
                        source_weights, original, isomir_a, isomir_b, percent_a, percent_b, scenario
                    ).items()
                    if float(v_m) > 0.0
                )
            )
            if sw_key_m in non_base_sim_memo:
                simulations[scenario] = non_base_sim_memo[sw_key_m]
            else:
                sim_sc = _run_isomir_scenario_sim(
                    scenario,
                    utr_isoform_profiles,
                    base_cal_iso=coexist_cal_iso,
                )
                non_base_sim_memo[sw_key_m] = sim_sc
                simulations[scenario] = sim_sc

        # Admissible range across unknown expression shares when ANY gene in the competitive pool has >= 2 distinct 3'UTR sequences (Reviewer Item 1)
        import itertools as _itertools

        unknown_pool_genes = list(unknown_share_multi_seq_genes)
        unknown_target_genes = [
            gn_u for gn_u in unknown_pool_genes if gn_u in (orig_targets | iso_targets)
        ]
        if not unknown_pool_genes:
            unknown_share_regime = "not_applicable"
        elif not bool(phys_cfg_iso["target_depletion"]):
            unknown_share_regime = "exact_uncoupled_simplex_vertices"
        elif len(unknown_pool_genes) <= 12:
            unknown_share_regime = "coupled_antisymmetric_saddle_plus_simplex_inner_range"
        else:
            unknown_share_regime = "coupled_antisymmetric_saddle_plus_conditional_inner_range"
        utr_scan_summary["unknownShareEvaluationRegime"] = unknown_share_regime
        utr_scan_summary["unknownSharePoolGeneCount"] = len(unknown_pool_genes)
        utr_scan_summary["unknownShareTargetGeneCount"] = len(unknown_target_genes)

        def _scenario_convergence_tuple(sims_map: dict[str, dict[str, Any]], sc_keys: tuple[str, ...]) -> tuple[bool, float, float]:
            max_ago2_r = 0.0
            max_mrna_r = 0.0
            all_conv_s = True
            for sk in sc_keys:
                md_s = sims_map[sk]["matching_diagnostics"]
                mc_ok = md_s.get("massConservationConverged") in {True, "not_applicable"}
                ms_ok = md_s.get("mrnaSteadyStateConverged", True) in {True, "not_applicable"}
                ar_v = float(md_s["massConservationMaxError"]) if isinstance(md_s.get("massConservationMaxError"), (int, float)) else 0.0
                mr_v = float(md_s["mrnaSteadyStateMaxResidual"]) if isinstance(md_s.get("mrnaSteadyStateMaxResidual"), (int, float)) else 0.0
                if not mc_ok or not ms_ok or ar_v > 1e-12 or mr_v > 1e-12:
                    all_conv_s = False
                if ar_v > max_ago2_r:
                    max_ago2_r = ar_v
                if mr_v > max_mrna_r:
                    max_mrna_r = mr_v
            return all_conv_s, max_ago2_r, max_mrna_r

        def _primary_tx_id_for_entry(e_u: dict[str, Any], idx_u: int) -> str:
            src_ids = e_u.get("sourceTranscriptIds") or ()
            if src_ids:
                return str(src_ids[0])
            return str(e_u.get("transcriptId") or f"__utr_seq_{idx_u}__")

        def _extract_unknown_share_snapshot(prof_src: dict[str, list[dict[str, Any]]] | None) -> dict[str, dict[str, float]]:
            if not prof_src or not unknown_pool_genes:
                return {}
            out_snap: dict[str, dict[str, float]] = {}
            for gn_u in unknown_pool_genes:
                g_map: dict[str, float] = {}
                for idx_u, e_u in enumerate(prof_src.get(gn_u) or ()):
                    tx_lbl = _primary_tx_id_for_entry(e_u, idx_u)
                    g_map[tx_lbl] = g_map.get(tx_lbl, 0.0) + float(e_u.get("expressionShare") or 0.0)
                out_snap[gn_u] = {k_tx: round(v_sh, 12) for k_tx, v_sh in g_map.items()}
            return out_snap

        def _override_single_gene_in_snapshot(
            base_snap: dict[str, dict[str, float]],
            gsym_ov: str,
            cls_objs_ov: list[dict[str, Any]],
            wv_ov: list[float],
        ) -> dict[str, dict[str, float]]:
            new_snap = {gk_s: dict(gv_s) for gk_s, gv_s in base_snap.items()}
            g_ov_map: dict[str, float] = {}
            for co_ov in cls_objs_ov:
                ci_ov = int(co_ov["classIndex"])
                src_ids_ov = co_ov.get("sourceTranscriptIds") or ()
                tx_lbl_ov = str(src_ids_ov[0]) if src_ids_ov else str(co_ov.get("transcriptId") or f"__utr_seq_{ci_ov}__")
                g_ov_map[tx_lbl_ov] = round(float(wv_ov[ci_ov]), 12)
            new_snap[gsym_ov] = g_ov_map
            return new_snap

        def _build_reproducible_profiles_from_snapshot(
            snap_in: dict[str, dict[str, float]],
        ) -> dict[str, list[dict[str, Any]]]:
            out_rep_p: dict[str, list[dict[str, Any]]] = {}
            for gn_r, sh_map_r in sorted(snap_in.items()):
                cls_r = (utr_consolidation_meta.get(gn_r) or {}).get("classObjects") or []
                rows_r: list[dict[str, Any]] = []
                if cls_r:
                    for co_r in cls_r:
                        ci_r = int(co_r["classIndex"])
                        src_ids_r = co_r.get("sourceTranscriptIds") or ()
                        tx_lbl_r = str(src_ids_r[0]) if src_ids_r else str(co_r.get("transcriptId") or f"__utr_seq_{ci_r}__")
                        sh_r = float(sh_map_r.get(tx_lbl_r, sh_map_r.get(str(co_r.get("transcriptId") or ""), 0.0)))
                        rows_r.append(
                            {
                                "transcriptId": tx_lbl_r,
                                "sequenceClassId": str(co_r.get("transcriptId") or ""),
                                "utrLengthNt": int(co_r.get("utrLengthNt") or 0),
                                "expressionShare": round(sh_r, 12),
                                "isoformType": "ale",
                            }
                        )
                else:
                    for tx_k_r, sh_v_r in sh_map_r.items():
                        rows_r.append(
                            {
                                "transcriptId": str(tx_k_r),
                                "utrLengthNt": 0,
                                "expressionShare": round(float(sh_v_r), 12),
                                "isoformType": "ale",
                                "shareMapOnly": True,
                            }
                        )
                out_rep_p[gn_r] = rows_r
            return out_rep_p

        nom_conv_ok, nom_ago2_res, nom_mrna_res = _scenario_convergence_tuple(
            simulations, ("coexist", "neither", "only_original", "only_isomir_a")
        )
        nom_share_snapshot = _extract_unknown_share_snapshot(utr_isoform_profiles)

        def _build_class_entries_with_shares(
            gn_key: str,
            cls_objs_g: list[dict[str, Any]],
            wv_g: list[float],
        ) -> list[dict[str, Any]]:
            existing_by_tx: dict[str, dict[str, Any]] = {}
            if utr_isoform_profiles is not None and gn_key in utr_isoform_profiles:
                for p_old in utr_isoform_profiles[gn_key]:
                    existing_by_tx[str(p_old.get("transcriptId") or "")] = p_old
            out_cls_e: list[dict[str, Any]] = []
            for co_g in cls_objs_g:
                tx_id_g = str(co_g["transcriptId"])
                old_e = existing_by_tx.get(tx_id_g) or {}
                new_e: dict[str, Any] = {
                    "transcriptId": tx_id_g,
                    "utrLengthNt": int(co_g["utrLengthNt"]),
                    "expressionShare": float(wv_g[int(co_g["classIndex"])]),
                    "isoformType": "ale",
                    "sequence": str(co_g["sequence"]),
                    "sourceTranscriptIds": list(co_g.get("sourceTranscriptIds") or ()),
                    "sourceTranscriptBases": list(co_g["sourceTranscriptBases"]),
                    "commonProximalPrefixNt": int(co_g.get("commonProximalPrefixNt") or 0),
                    "distinctSequenceCount": int(co_g.get("distinctSequenceCount") or len(cls_objs_g)),
                }
                if "verifiedPhysicalDbSitesByOwner" in old_e and isinstance(old_e["verifiedPhysicalDbSitesByOwner"], dict):
                    new_e["verifiedPhysicalDbSitesByOwner"] = {
                        str(ok_k): [dict(pr) for pr in ok_v]
                        for ok_k, ok_v in old_e["verifiedPhysicalDbSitesByOwner"].items()
                    }
                if "verifiedDbSitesByOwner" in old_e and isinstance(old_e["verifiedDbSitesByOwner"], dict):
                    new_e["verifiedDbSitesByOwner"] = {
                        str(ok_k): list(ok_v) for ok_k, ok_v in old_e["verifiedDbSitesByOwner"].items()
                    }
                if "verifiedDbSiteCoords" in old_e:
                    new_e["verifiedDbSiteCoords"] = list(old_e["verifiedDbSiteCoords"])
                if "dbSitesSequenceVerified" in old_e:
                    new_e["dbSitesSequenceVerified"] = bool(old_e["dbSitesSequenceVerified"])
                out_cls_e.append(new_e)
            return out_cls_e

        cf_owner_keys_cache: dict[str, tuple[str, ...]] = {}

        def _owner_keys_for_cf_mirna(m_nm_cf: str) -> tuple[str, ...]:
            if m_nm_cf not in cf_owner_keys_cache:
                fms_cf = fams_by_iso.get(m_nm_cf)
                if fms_cf is None:
                    fms_cf = _ec.target_families_for_mirna(conn, m_nm_cf)
                cf_owner_keys_cache[m_nm_cf] = (f"guide:{m_nm_cf}", *(f"fam:{fk}" for fk in fms_cf))
            return cf_owner_keys_cache[m_nm_cf]

        def _eval_trial_profile_lfcs(
            prof_trial_in: dict[str, list[dict[str, Any]]],
            *,
            site_aff_ov_in: dict[tuple[str, str, int, int], tuple[float, float | None]] | None = None,
            inherit_user_overrides: bool = True,
        ) -> tuple[
            dict[str, float],
            dict[str, float],
            dict[str, Any],
            dict[str, Any],
            dict[str, Any],
            bool,
            float,
            float,
            dict[str, dict[str, float]],
        ]:
            sim_c_t = _run_isomir_scenario_sim(
                "coexist", prof_trial_in, is_base_iso=True, site_affinity_overrides=site_aff_ov_in, inherit_user_overrides=inherit_user_overrides
            )
            cal_c_t = sim_c_t.get("baseline_subpop_calibration_by_gene")
            sim_n_t = _run_isomir_scenario_sim(
                "neither", prof_trial_in, base_cal_iso=cal_c_t, site_affinity_overrides=site_aff_ov_in, inherit_user_overrides=inherit_user_overrides
            )
            sim_o_t = _run_isomir_scenario_sim(
                "only_original", prof_trial_in, base_cal_iso=cal_c_t, site_affinity_overrides=site_aff_ov_in, inherit_user_overrides=inherit_user_overrides
            )
            sim_a_t = _run_isomir_scenario_sim(
                "only_isomir_a", prof_trial_in, base_cal_iso=cal_c_t, site_affinity_overrides=site_aff_ov_in, inherit_user_overrides=inherit_user_overrides
            )
            t_sims = {
                "coexist": sim_c_t,
                "neither": sim_n_t,
                "only_original": sim_o_t,
                "only_isomir_a": sim_a_t,
            }
            conv_t, ago2_res_t, mrna_res_t = _scenario_convergence_tuple(
                t_sims, ("coexist", "neither", "only_original", "only_isomir_a")
            )
            _, nr_t, nda_t, _ = _ec.compute_correction_and_data_a(sim_n_t["expression_rows"])
            nv_t = float(sim_n_t["summary"]["correctedVirtualMrnaMolecules"])
            oo_r, _, _, _ = _ec.apply_correction_for_data_b(
                sim_o_t["expression_rows"],
                nr_t,
                nda_t,
                matched_data_a=sim_n_t["matched_counts_by_gene"],
                corrected_virtual_mrna_a=nv_t,
                repression_data_a=sim_n_t["repression_sums_by_gene"],
            )
            oa_r, _, _, _ = _ec.apply_correction_for_data_b(
                sim_a_t["expression_rows"],
                nr_t,
                nda_t,
                matched_data_a=sim_n_t["matched_counts_by_gene"],
                corrected_virtual_mrna_a=nv_t,
                repression_data_a=sim_n_t["repression_sums_by_gene"],
            )
            lo_map_t = {
                str(r["Gene_Symbol"]): (
                    float(r["log2_fold_change"])
                    if isinstance(r["log2_fold_change"], (int, float)) and math.isfinite(float(r["log2_fold_change"]))
                    else 0.0
                )
                for r in oo_r
            }
            la_map_t = {
                str(r["Gene_Symbol"]): (
                    float(r["log2_fold_change"])
                    if isinstance(r["log2_fold_change"], (int, float)) and math.isfinite(float(r["log2_fold_change"]))
                    else 0.0
                )
                for r in oa_r
            }
            return (
                lo_map_t,
                la_map_t,
                sim_n_t.get("counterfactual_gene_state") or {},
                sim_o_t.get("counterfactual_gene_state") or {},
                sim_a_t.get("counterfactual_gene_state") or {},
                conv_t,
                ago2_res_t,
                mrna_res_t,
                _extract_unknown_share_snapshot(prof_trial_in),
            )

        coupled_trial_records_by_gene: dict[str, list[dict[str, Any]]] = {}
        joint_pool_cf_states: list[tuple[dict[str, Any], dict[str, Any], dict[str, Any]]] = []
        joint_pool_bg_profiles: list[dict[str, list[dict[str, Any]]]] = []
        utr_trial_profile_catalog: list[tuple[str, dict[str, list[dict[str, Any]]], dict[str, dict[str, float]]]] = []
        if unknown_pool_genes and utr_isoform_profiles is not None:
            seen_trial_keys: set[str] = {
                json.dumps(nom_share_snapshot, sort_keys=True)
            }

            def _run_and_record_trial(prof_cand: dict[str, list[dict[str, Any]]], lbl_t: str, *, keep_cf: bool = False) -> None:
                snap_obj = _extract_unknown_share_snapshot(prof_cand)
                snap_k = json.dumps(snap_obj, sort_keys=True)
                if snap_k in seen_trial_keys:
                    return
                seen_trial_keys.add(snap_k)
                utr_trial_profile_catalog.append(
                    (lbl_t, {k_bg: [dict(x_bg) for x_bg in v_bg] for k_bg, v_bg in prof_cand.items()}, snap_obj)
                )
                lo_t, la_t, cfn_t, cfo_t, cfa_t, conv_t, a_res_t, m_res_t, sh_vec_t = _eval_trial_profile_lfcs(prof_cand)
                if keep_cf:
                    joint_pool_cf_states.append((cfn_t, cfo_t, cfa_t))
                    joint_pool_bg_profiles.append({k_bg: [dict(x_bg) for x_bg in v_bg] for k_bg, v_bg in prof_cand.items()})
                for gn_all in (set(lo_t.keys()) | set(la_t.keys())):
                    lv_o = lo_t.get(gn_all, 0.0)
                    lv_a = la_t.get(gn_all, 0.0)
                    coupled_trial_records_by_gene.setdefault(gn_all, []).append(
                        {
                            "label": lbl_t,
                            "lo": lv_o,
                            "la": lv_a,
                            "sel": lv_a - lv_o,
                            "converged": conv_t,
                            "ago2Res": a_res_t,
                            "mrnaRes": m_res_t,
                            "fromForwardSolver": True,
                            "shareVector": sh_vec_t,
                            "siteAffinities": {},
                        }
                    )

            nom_cf_orig = simulations["only_original"].get("counterfactual_gene_state") or {}
            nom_cf_iso_a = simulations["only_isomir_a"].get("counterfactual_gene_state") or {}
            nom_cf_neither = simulations["neither"].get("counterfactual_gene_state") or {}
            orig_cf_set = {original}
            iso_cf_set = set(chosen[1:])

            prof_joint_hi = {k: [dict(x) for x in v] for k, v in utr_isoform_profiles.items()}
            prof_joint_lo = {k: [dict(x) for x in v] for k, v in utr_isoform_profiles.items()}
            prof_orig_hi_iso_lo = {k: [dict(x) for x in v] for k, v in utr_isoform_profiles.items()}
            prof_iso_hi_orig_lo = {k: [dict(x) for x in v] for k, v in utr_isoform_profiles.items()}
            pure_vertices_by_gene: dict[str, list[list[float]]] = {}

            for gn_u in unknown_pool_genes:
                cls_objs_u = utr_consolidation_meta[gn_u]["classObjects"]
                k_u = len(cls_objs_u)
                u_scale = (
                    max(0.0, min(1.0, float(gene_isoform_ratios[gn_u])))
                    if (gene_isoform_ratios is not None and gn_u in gene_isoform_ratios)
                    else 1.0
                )
                verts_u: list[list[float]] = []
                for ci_v in range(k_u):
                    wv_v = [0.0] * k_u
                    wv_v[ci_v] = u_scale
                    verts_u.append(wv_v)
                pure_vertices_by_gene[gn_u] = verts_u

                cls_entries_100 = _build_class_entries_with_shares(gn_u, cls_objs_u, [u_scale] * k_u)
                class_sc_triples: list[tuple[float, float, float, int]] = []
                for c_i, ce_100 in enumerate(cls_entries_100):
                    sc_o = 0.0
                    for ent_u in (nom_cf_orig.get(gn_u) or ()):
                        if str(ent_u[0]) in orig_cf_set and _ec._isoform_entry_retains_site(
                            ce_100,
                            int(ent_u[2]),
                            int(ent_u[3]),
                            str(ent_u[1] or ""),
                            site_owner_keys=_owner_keys_for_cf_mirna(str(ent_u[0])),
                        ):
                            sc_o += float(ent_u[5])
                    sc_i = 0.0
                    for ent_u in (nom_cf_iso_a.get(gn_u) or ()):
                        if str(ent_u[0]) in iso_cf_set and _ec._isoform_entry_retains_site(
                            ce_100,
                            int(ent_u[2]),
                            int(ent_u[3]),
                            str(ent_u[1] or ""),
                            site_owner_keys=_owner_keys_for_cf_mirna(str(ent_u[0])),
                        ):
                            sc_i += float(ent_u[5])
                    sc_oth = 0.0
                    for ent_u in (nom_cf_neither.get(gn_u) or ()):
                        if _ec._isoform_entry_retains_site(
                            ce_100,
                            int(ent_u[2]),
                            int(ent_u[3]),
                            str(ent_u[1] or ""),
                            site_owner_keys=_owner_keys_for_cf_mirna(str(ent_u[0])),
                        ):
                            sc_oth += float(ent_u[5])
                    class_sc_triples.append((sc_o, sc_i, sc_oth, c_i))

                hi_idx = max(class_sc_triples, key=lambda x: (x[0] + x[1], x[2], -x[3]))[3]
                lo_idx = min(class_sc_triples, key=lambda x: (x[0] + x[1], x[2], x[3]))[3]
                oh_il_idx = max(class_sc_triples, key=lambda x: (x[0] - x[1], x[0], -x[1], -x[3]))[3]
                ih_ol_idx = max(class_sc_triples, key=lambda x: (x[1] - x[0], x[1], -x[0], -x[3]))[3]

                prof_joint_hi[gn_u] = _build_class_entries_with_shares(gn_u, cls_objs_u, verts_u[hi_idx])
                prof_joint_lo[gn_u] = _build_class_entries_with_shares(gn_u, cls_objs_u, verts_u[lo_idx])
                prof_orig_hi_iso_lo[gn_u] = _build_class_entries_with_shares(gn_u, cls_objs_u, verts_u[oh_il_idx])
                prof_iso_hi_orig_lo[gn_u] = _build_class_entries_with_shares(gn_u, cls_objs_u, verts_u[ih_ol_idx])

            for prof_j, lbl_j in (
                (prof_joint_hi, "joint_pool_high_load"),
                (prof_joint_lo, "joint_pool_low_load"),
                (prof_orig_hi_iso_lo, "antisymmetric_canonical_sink_high_isomir_sink_low"),
                (prof_iso_hi_orig_lo, "antisymmetric_isomir_sink_high_canonical_sink_low"),
            ):
                _run_and_record_trial(prof_j, lbl_j, keep_cf=True)

            # Exact multi-gene Cartesian simplex vertices when the unknown pool has <= 4 genes and <= 16 total combinations
            if bool(phys_cfg_iso["target_depletion"]) and len(unknown_pool_genes) <= 4:
                prod_verts = 1
                for gn_u in unknown_pool_genes:
                    prod_verts *= len(pure_vertices_by_gene[gn_u])
                if prod_verts <= 16:
                    for comb_idx, wv_tuple in enumerate(
                        _itertools.product(*(pure_vertices_by_gene[gn_u] for gn_u in unknown_pool_genes))
                    ):
                        prof_cart = {k: [dict(x) for x in v] for k, v in utr_isoform_profiles.items()}
                        for gn_u, wv_c in zip(unknown_pool_genes, wv_tuple):
                            prof_cart[gn_u] = _build_class_entries_with_shares(
                                gn_u, utr_consolidation_meta[gn_u]["classObjects"], wv_c
                            )
                        _run_and_record_trial(prof_cart, f"cartesian_vertex_{comb_idx}")

            if len(unknown_pool_genes) <= 12:
                for gn_u in unknown_pool_genes:
                    u_meta = utr_consolidation_meta[gn_u]
                    cls_objs_u = u_meta["classObjects"]
                    u_scale = (
                        max(0.0, min(1.0, float(gene_isoform_ratios[gn_u])))
                        if (gene_isoform_ratios is not None and gn_u in gene_isoform_ratios)
                        else 1.0
                    )
                    weight_vectors: list[list[float]] = list(pure_vertices_by_gene[gn_u])
                    k_u = len(cls_objs_u)
                    if k_u == 2:
                        weight_vectors.append([0.25 * u_scale, 0.75 * u_scale])
                        weight_vectors.append([0.75 * u_scale, 0.25 * u_scale])
                    for w_idx, wv in enumerate(weight_vectors):
                        prof_trial = {k: [dict(x) for x in v] for k, v in utr_isoform_profiles.items()}
                        prof_trial[gn_u] = _build_class_entries_with_shares(gn_u, cls_objs_u, wv)
                        _run_and_record_trial(prof_trial, f"single_gene_simplex_{gn_u}_{w_idx}")
            elif bool(phys_cfg_iso["target_depletion"]):
                # For >=13 unknown-share genes in coupled mode, promote any gene whose conditional vertex flips sign
                # into an explicit full-pool forward-solver trial so constructive witnesses carry real solver shares!
                bg_prof_candidates = [utr_isoform_profiles] + joint_pool_bg_profiles
                bg_cf_candidates = [(nom_cf_neither, nom_cf_orig, nom_cf_iso_a)] + joint_pool_cf_states
                for gn_u in unknown_target_genes:
                    cls_objs_u = utr_consolidation_meta[gn_u]["classObjects"]
                    u_scale = (
                        max(0.0, min(1.0, float(gene_isoform_ratios[gn_u])))
                        if (gene_isoform_ratios is not None and gn_u in gene_isoform_ratios)
                        else 1.0
                    )
                    pure_es_u = _build_class_entries_with_shares(gn_u, cls_objs_u, [u_scale] * len(cls_objs_u))
                    best_neg_cand: tuple[float, int, int] | None = None
                    best_pos_cand: tuple[float, int, int] | None = None
                    for p_i_u, pe_u in enumerate(pure_es_u):
                        for bg_i_u, (cfn_b, cfo_b, cfa_b) in enumerate(bg_cf_candidates):
                            raw_n = cfn_b.get(gn_u) or []
                            raw_o = cfo_b.get(gn_u) or []
                            raw_a = cfa_b.get(gn_u) or []
                            if not raw_o and not raw_a:
                                continue
                            # Lightweight check of pure-vertex survival ratio on background `bg_i_u`
                            def _quick_surv(raw_cf_q: list[list[Any]]) -> float:
                                if not raw_cf_q or u_scale <= 1e-12:
                                    return 1.0
                                act_q = [
                                    (
                                        str(ent[1] or ""),
                                        int(ent[2]),
                                        int(ent[3]),
                                        float(ent[5]),
                                        float(ent[6]),
                                        int(ent[8]) if len(ent) >= 9 else -1,
                                        int(ent[7]) >= 1 if len(ent) >= 8 else False,
                                    )
                                    for ent in raw_cf_q
                                    if _ec._isoform_entry_retains_site(
                                        pe_u,
                                        int(ent[2]),
                                        int(ent[3]),
                                        str(ent[1] or ""),
                                        site_owner_keys=_owner_keys_for_cf_mirna(str(ent[0])),
                                    )
                                ]
                                if not act_q:
                                    return 1.0
                                s_q, _ = _ec._eval_subpop_survival_and_thetas_from_activities(
                                    act_q,
                                    overlap_mode=eff_ov_iso,
                                    steric_gap_nt=eff_gap_iso,
                                    survival_formula=continuous_survival_formula,
                                    close_site_mode=close_site_interaction_mode,
                                    collapse_tx_bucket=True,
                                )
                                return (1.0 - u_scale) + u_scale * s_q

                            sn_q = _quick_surv(raw_n)
                            so_q = _quick_surv(raw_o)
                            sa_q = _quick_surv(raw_a)
                            sel_q = math.log2(max(1e-12, sa_q) / max(1e-12, sn_q)) - math.log2(max(1e-12, so_q) / max(1e-12, sn_q))
                            if sel_q < -1e-6 and (best_neg_cand is None or sel_q < best_neg_cand[0]):
                                best_neg_cand = (sel_q, p_i_u, bg_i_u)
                            if sel_q > 1e-6 and (best_pos_cand is None or sel_q > best_pos_cand[0]):
                                best_pos_cand = (sel_q, p_i_u, bg_i_u)
                    if best_neg_cand is not None and best_pos_cand is not None:
                        for cand_tup, tag_s in ((best_neg_cand, "neg"), (best_pos_cand, "pos")):
                            _, pi_sel, bgi_sel = cand_tup
                            base_bg_p = bg_prof_candidates[min(bgi_sel, len(bg_prof_candidates) - 1)]
                            prof_prom = {k_p: [dict(x_p) for x_p in v_p] for k_p, v_p in base_bg_p.items()}
                            prof_prom[gn_u] = _build_class_entries_with_shares(
                                gn_u, cls_objs_u, pure_vertices_by_gene[gn_u][pi_sel]
                            )
                            _run_and_record_trial(prof_prom, f"coupled_cond_vertex_{gn_u}_{pi_sel}_{tag_s}")

        # Multi-site independent vs shared-calibration affinity + joint `(UTR share, site affinity)` evaluation (Round-18/19 Item 1):
        # Solves canonical & isomiR jointly on identical `(utr_profile, site_affinity_assignment)` states so selectivity delta
        # and 1.5x candidate status capture cross-site competition and UTR-composition coupling consistently!
        aff_corr_mode_iso = str(payload.get("affinityCorrelationMode") or "independent_per_site").strip().lower()
        discrepant_genes_iso: set[str] = set()
        iso_site_vars: list[dict[str, Any]] = []
        raw_disc_candidates_iso = {str(d["gene"]) for d in phys_discrepancy_sites if str(d["gene"]) in expressed_genes}
        if utr_isoform_profiles and raw_disc_candidates_iso:
            if raw_disc_candidates_iso:
                active_owner_tags_iso: set[str] = set()
                guide_fams_by_act_iso: dict[str, tuple[str, ...]] = {}
                has_g_sites_iso = bool(site_bundle.get("has_guide_sites"))
                by_g_map_iso = site_bundle.get("by_guide") or {}
                for m_act_i in sorted(set((state.get("mirnaWeights") or {}).keys()) | set(chosen)):
                    fams_act_i = tuple(_ec.target_families_for_mirna(conn, m_act_i))
                    if has_g_sites_iso and m_act_i in by_g_map_iso:
                        active_owner_tags_iso.add(f"guide:{m_act_i}")
                        guide_fams_by_act_iso[f"guide:{m_act_i}"] = tuple(f"fam:{fk_i}" for fk_i in fams_act_i)
                    else:
                        for fk_act_i in fams_act_i:
                            active_owner_tags_iso.add(f"fam:{fk_act_i}")
                shared_cal_groups_iso: dict[str, dict[str, Any]] = {}
                seen_phys_var_keys: set[tuple[Any, ...]] = set()
                for gn_iv, plist_iv in sorted(utr_isoform_profiles.items()):
                    if gn_iv not in expressed_genes:
                        continue
                    for ie_iv in plist_iv:
                        tx_cls_iv = str(ie_iv.get("transcriptId") or "").strip()
                        src_ids_iv = [str(s) for s in (ie_iv.get("sourceTranscriptIds") or ()) if str(s).strip()]
                        seq_sha_iv = str(ie_iv.get("utrSequenceSha256") or "").strip().lower()
                        tx_aliases_iv = (
                            ([f"seqsha256:{seq_sha_iv[:16]}", f"sha256:{seq_sha_iv}"] if seq_sha_iv else [])
                            + src_ids_iv
                            + [str(b) for b in (ie_iv.get("unambiguousSourceTranscriptBases") or ()) if str(b).strip()]
                        )
                        tx_tok_iv = src_ids_iv[0] if src_ids_iv else (f"seqsha256:{seq_sha_iv[:16]}" if seq_sha_iv else tx_cls_iv)
                        pm_iv = ie_iv.get("verifiedPhysicalDbSitesByOwner")
                        if not isinstance(pm_iv, dict):
                            continue
                        cov_g_coords_iv: dict[str, set[tuple[int, int]]] = {}
                        for g_ow_i, f_tags_i in guide_fams_by_act_iso.items():
                            g_cs_i = {(int(rx["utrStart"]), int(rx["utrEnd"])) for rx in pm_iv.get(g_ow_i, ())}
                            for ft_i in f_tags_i:
                                cov_g_coords_iv.setdefault(ft_i, set()).update(g_cs_i)
                        for ok_iv, recs_iv in sorted(pm_iv.items()):
                            is_dir_act_i = (not active_owner_tags_iso) or (ok_iv in active_owner_tags_iso)
                            is_supp_fam_i = ok_iv in cov_g_coords_iv
                            if not is_dir_act_i and not is_supp_fam_i:
                                continue
                            for pr_iv in recs_iv:
                                if not is_dir_act_i and (int(pr_iv["utrStart"]), int(pr_iv["utrEnd"])) in cov_g_coords_iv.get(ok_iv, set()):
                                    continue
                            if not bool(pr_iv.get("affinityDiscrepancy")):
                                continue
                            us_iv = int(pr_iv["utrStart"])
                            ue_iv = int(pr_iv["utrEnd"])
                            if _ec._lookup_site_affinity_override(
                                user_site_aff_overrides,
                                str(gn_iv),
                                tx_cls_iv,
                                str(ok_iv),
                                "",
                                us_iv,
                                ue_iv,
                                tx_aliases=tx_aliases_iv,
                            ) is not None:
                                continue
                            discrepant_genes_iso.add(str(gn_iv))
                            ev_iv = list(pr_iv.get("independentAffinityEvidence") or [])
                            cands_iv = [
                                (
                                    float(ex_i["kaRel"]),
                                    float(ex_i["contextScore"]),
                                    ex_i.get("predictedLnKd"),
                                    str(ex_i.get("affinitySource") or ""),
                                )
                                for ex_i in ev_iv
                            ]
                            if len(cands_iv) < 2:
                                cands_iv = [
                                    (float(pr_iv["minKaRel"]), float(pr_iv["maxContextScore"]), pr_iv.get("maxLnKd"), "min_bound"),
                                    (float(pr_iv["maxKaRel"]), float(pr_iv["minContextScore"]), pr_iv.get("minLnKd"), "max_bound"),
                                ]
                            cands_iv.sort(key=lambda t_c: t_c[0])
                            sk_iv: SiteAffinityOverrideKey = (
                                str(gn_iv),
                                str(tx_tok_iv or "*"),
                                _ec._normalize_site_override_owner(ok_iv),
                                "utr_1based",
                                us_iv,
                                ue_iv,
                            )
                            if aff_corr_mode_iso == "shared_across_common_prefix":
                                phys_var_key: tuple[Any, ...] = (str(gn_iv), _ec._normalize_site_override_owner(ok_iv), us_iv, ue_iv)
                            else:
                                phys_var_key = (
                                    str(gn_iv),
                                    str(tx_cls_iv or tx_tok_iv or "*"),
                                    _ec._normalize_site_override_owner(ok_iv),
                                    "utr_1based",
                                    us_iv,
                                    ue_iv,
                                )
                            cal_grp_iv = next(
                                (str(ex_i.get("affinitySource")) for ex_i in ev_iv if str(ex_i.get("affinitySource") or "").startswith("shared_cal:")),
                                None,
                            )
                            if aff_corr_mode_iso == "shared_global_calibration":
                                cal_grp_iv = "shared_cal:__global__"
                            if cal_grp_iv:
                                grp_iv = shared_cal_groups_iso.setdefault(
                                    cal_grp_iv,
                                    {"varId": cal_grp_iv, "genes": set(), "sites": [], "isContinuous": bool(pr_iv.get("continuousAffinityInterval"))},
                                )
                                grp_iv["genes"].add(str(gn_iv))
                                grp_iv["sites"].append((sk_iv, cands_iv, str(ok_iv)))
                            else:
                                existing_phys_v = next(
                                    (vx for vx in iso_site_vars if vx.get("physKey") == phys_var_key),
                                    None,
                                )
                                if existing_phys_v is not None:
                                    existing_phys_v["sites"].append((sk_iv, cands_iv, str(ok_iv)))
                                else:
                                    seen_phys_var_keys.add(phys_var_key)
                                    iso_site_vars.append(
                                        {
                                            "varId": _ec._format_canonical_site_override_key(sk_iv),
                                            "physKey": phys_var_key,
                                            "genes": {str(gn_iv)},
                                            "sites": [(sk_iv, cands_iv, str(ok_iv))],
                                            "isContinuous": bool(pr_iv.get("continuousAffinityInterval")) or (aff_corr_mode_iso == "continuous_interval"),
                                        }
                                    )
            iso_site_vars.extend(shared_cal_groups_iso.values())

        def _desc_key_for_site(sk_d: tuple[Any, ...], _ow_d: str) -> str:
            return _ec._format_canonical_site_override_key(sk_d)

        aff_trials_iso: list[dict[str, Any]] = []
        iso_aff_certified_global = True
        iso_aff_certified_by_gene: dict[str, bool] = {}
        iso_aff_guarantee_label = "not_applicable_single_affinity"
        joint_utr_aff_cartesian_complete = True
        base_user_aff_serialized_iso = _ec._serialize_site_affinity_overrides(user_site_aff_overrides) or {}
        if iso_site_vars:
            def _eval_iso_aff_trial(
                lbl_af: str,
                ov_af: dict[tuple[str, str, int, int], tuple[float, float | None]],
                desc_af: dict[str, Any],
                *,
                utr_prof_af: dict[str, list[dict[str, Any]]] | None = utr_isoform_profiles,
                share_vec_af: dict[str, dict[str, float]] | None = None,
            ) -> None:
                eff_sh_af = nom_share_snapshot if share_vec_af is None else share_vec_af
                sim_c_af = _run_isomir_scenario_sim("coexist", utr_prof_af, is_base_iso=True, site_affinity_overrides=ov_af)
                cal_c_af = sim_c_af.get("baseline_subpop_calibration_by_gene")
                sim_n_af = _run_isomir_scenario_sim("neither", utr_prof_af, base_cal_iso=cal_c_af, site_affinity_overrides=ov_af)
                sim_o_af = _run_isomir_scenario_sim("only_original", utr_prof_af, base_cal_iso=cal_c_af, site_affinity_overrides=ov_af)
                sim_a_af = _run_isomir_scenario_sim("only_isomir_a", utr_prof_af, base_cal_iso=cal_c_af, site_affinity_overrides=ov_af)
                sim_no_o_af = _run_isomir_scenario_sim("no_original", utr_prof_af, base_cal_iso=cal_c_af, site_affinity_overrides=ov_af)
                sim_no_a_af = _run_isomir_scenario_sim("no_isomir", utr_prof_af, base_cal_iso=cal_c_af, site_affinity_overrides=ov_af)
                conv_af, ar_af, mr_af = _scenario_convergence_tuple(
                    {
                        "coexist": sim_c_af,
                        "neither": sim_n_af,
                        "only_original": sim_o_af,
                        "only_isomir_a": sim_a_af,
                    },
                    ("coexist", "neither", "only_original", "only_isomir_a"),
                )
                _, nr_af, nda_af, _ = _ec.compute_correction_and_data_a(sim_n_af["expression_rows"])
                nv_af = float(sim_n_af["summary"]["correctedVirtualMrnaMolecules"])
                _, cr_af, cda_af, _ = _ec.compute_correction_and_data_a(sim_c_af["expression_rows"])
                cv_af = float(sim_c_af["summary"]["correctedVirtualMrnaMolecules"])
                oo_af, _, _, _ = _ec.apply_correction_for_data_b(
                    sim_o_af["expression_rows"], nr_af, nda_af,
                    matched_data_a=sim_n_af["matched_counts_by_gene"],
                    corrected_virtual_mrna_a=nv_af,
                    repression_data_a=sim_n_af["repression_sums_by_gene"],
                )
                oa_af, _, _, _ = _ec.apply_correction_for_data_b(
                    sim_a_af["expression_rows"], nr_af, nda_af,
                    matched_data_a=sim_n_af["matched_counts_by_gene"],
                    corrected_virtual_mrna_a=nv_af,
                    repression_data_a=sim_n_af["repression_sums_by_gene"],
                )
                noo_af, _, _, _ = _ec.apply_correction_for_data_b(
                    sim_no_o_af["expression_rows"], cr_af, cda_af,
                    matched_data_a=sim_c_af["matched_counts_by_gene"],
                    corrected_virtual_mrna_a=cv_af,
                    repression_data_a=sim_c_af["repression_sums_by_gene"],
                )
                noa_af, _, _, _ = _ec.apply_correction_for_data_b(
                    sim_no_a_af["expression_rows"], cr_af, cda_af,
                    matched_data_a=sim_c_af["matched_counts_by_gene"],
                    corrected_virtual_mrna_a=cv_af,
                    repression_data_a=sim_c_af["repression_sums_by_gene"],
                )
                oo_map_af = {str(r["Gene_Symbol"]): float(r["log2_fold_change"] or 0.0) for r in oo_af}
                oa_map_af = {str(r["Gene_Symbol"]): float(r["log2_fold_change"] or 0.0) for r in oa_af}
                noo_map_af = {str(r["Gene_Symbol"]): float(r["log2_fold_change"] or 0.0) for r in noo_af}
                noa_map_af = {str(r["Gene_Symbol"]): float(r["log2_fold_change"] or 0.0) for r in noa_af}
                aff_trials_iso.append(
                    {
                        "label": lbl_af,
                        "assignment": desc_af,
                        "shareVector": eff_sh_af,
                        "converged": conv_af,
                        "ago2Res": ar_af,
                        "mrnaRes": mr_af,
                        "only_original": oo_map_af,
                        "only_isomir_a": oa_map_af,
                        "no_original": noo_map_af,
                        "no_isomir": noa_map_af,
                    }
                )
                # Feed EVERY joint `(UTR share, site affinity)` trial into `coupled_trial_records_by_gene` so selectivity
                # delta (`la - lo`) and min/max canonical/isomiR bounds are evaluated on identical joint states!
                for gn_af in (set(oo_map_af.keys()) | set(oa_map_af.keys())):
                    lv_o_af = oo_map_af.get(gn_af, 0.0)
                    lv_a_af = oa_map_af.get(gn_af, 0.0)
                    coupled_trial_records_by_gene.setdefault(gn_af, []).append(
                        {
                            "label": lbl_af,
                            "lo": lv_o_af,
                            "la": lv_a_af,
                            "sel": lv_a_af - lv_o_af,
                            "converged": conv_af,
                            "ago2Res": ar_af,
                            "mrnaRes": mr_af,
                            "fromForwardSolver": True,
                            "shareVector": eff_sh_af,
                            "siteAffinities": desc_af,
                        }
                    )

            any_cont_iso = any(bool(v_i["isContinuous"]) for v_i in iso_site_vars)
            prod_iso = 1
            for v_i in iso_site_vars:
                prod_iso *= max(2, max(len(c_l) for _, c_l, _ in v_i["sites"]))
            is_coupled_iso = bool(phys_cfg_iso["target_depletion"])

            aff_specs_list: list[tuple[str, dict[tuple[str, str, int, int], tuple[float, float | None]], dict[str, Any]]] = []
            if not any_cont_iso and prod_iso <= 32:
                iso_aff_certified_global = True
                for gn_c in discrepant_genes_iso:
                    iso_aff_certified_by_gene[gn_c] = True
                iso_aff_guarantee_label = "exact_discrete_cartesian_combinations"
                idx_ranges_iso = [range(max(len(c_l) for _, c_l, _ in v_i["sites"])) for v_i in iso_site_vars]
                for c_idx_iso, ch_tup in enumerate(_itertools.product(*idx_ranges_iso)):
                    ov_map_c: dict[tuple[str, str, int, int], tuple[float, float | None]] = {}
                    desc_map_c: dict[str, Any] = {}
                    for v_i, ch_k in zip(iso_site_vars, ch_tup):
                        for sk_s, c_l, ow_s in v_i["sites"]:
                            c_sel = c_l[min(ch_k, len(c_l) - 1)]
                            ov_map_c[sk_s] = (c_sel[0], c_sel[1])
                            desc_map_c[_desc_key_for_site(sk_s, ow_s)] = {
                                "kaRel": float(c_sel[0]),
                                "contextScore": float(c_sel[1]),
                                "predictedLnKd": c_sel[2],
                                "source": c_sel[3],
                            }
                    aff_specs_list.append((f"cartesian_affinity_{c_idx_iso}", ov_map_c, desc_map_c))
            elif not is_coupled_iso:
                # UNCOUPLED (`loading_competition_only`, `no_competition`): multiplex each gene's full local Cartesian product!
                shared_vars_iso = [v_i for v_i in iso_site_vars if len(v_i["genes"]) > 1]
                local_vars_iso: dict[str, list[dict[str, Any]]] = {}
                for v_i in iso_site_vars:
                    if len(v_i["genes"]) == 1:
                        local_vars_iso.setdefault(next(iter(v_i["genes"])), []).append(v_i)
                sh_cont_i = any(bool(v_i["isContinuous"]) for v_i in shared_vars_iso)
                sh_prod_i = 1
                for v_i in shared_vars_iso:
                    sh_prod_i *= max(2, max(len(c_l) for _, c_l, _ in v_i["sites"]))
                sh_specs_i: list[tuple[dict[tuple[str, str, int, int], tuple[float, float | None]], dict[str, Any]]] = [({}, {})]
                if shared_vars_iso and not sh_cont_i and sh_prod_i <= 8:
                    sh_specs_i = []
                    sh_rng_i = [range(max(len(c_l) for _, c_l, _ in v_i["sites"])) for v_i in shared_vars_iso]
                    for sh_tp in _itertools.product(*sh_rng_i):
                        ov_sh_i: dict[tuple[str, str, int, int], tuple[float, float | None]] = {}
                        dc_sh_i: dict[str, Any] = {}
                        for v_i, ch_i in zip(shared_vars_iso, sh_tp):
                            for sk_s, c_l, ow_s in v_i["sites"]:
                                c_sel = c_l[min(ch_i, len(c_l) - 1)]
                                ov_sh_i[sk_s] = (c_sel[0], c_sel[1])
                                dc_sh_i[_desc_key_for_site(sk_s, ow_s)] = {
                                    "kaRel": float(c_sel[0]),
                                    "contextScore": float(c_sel[1]),
                                    "predictedLnKd": c_sel[2],
                                    "source": c_sel[3],
                                }
                        sh_specs_i.append((ov_sh_i, dc_sh_i))
                local_specs_by_g: dict[str, list[tuple[dict[tuple[str, str, int, int], tuple[float, float | None]], dict[str, Any]]]] = {}
                for gn_c in sorted(discrepant_genes_iso):
                    l_vs = local_vars_iso.get(gn_c) or []
                    l_cont = sh_cont_i or any(bool(vx["isContinuous"]) for vx in l_vs)
                    l_prod = 1
                    for vx in l_vs:
                        l_prod *= max(2, max(len(c_l) for _, c_l, _ in vx["sites"]))
                    if (not l_cont) and (sh_prod_i * l_prod <= 64):
                        iso_aff_certified_by_gene[gn_c] = True
                        l_rng = [range(max(len(c_l) for _, c_l, _ in vx["sites"])) for vx in l_vs]
                        g_sp: list[tuple[dict[tuple[str, str, int, int], tuple[float, float | None]], dict[str, Any]]] = []
                        for l_tp in _itertools.product(*l_rng):
                            ov_g: dict[tuple[str, str, int, int], tuple[float, float | None]] = {}
                            dc_g: dict[str, Any] = {}
                            for vx, ch_x in zip(l_vs, l_tp):
                                for sk_s, c_l, ow_s in vx["sites"]:
                                    c_sel = c_l[min(ch_x, len(c_l) - 1)]
                                    ov_g[sk_s] = (c_sel[0], c_sel[1])
                                    dc_g[_desc_key_for_site(sk_s, ow_s)] = {
                                        "kaRel": float(c_sel[0]),
                                        "contextScore": float(c_sel[1]),
                                        "predictedLnKd": c_sel[2],
                                        "source": c_sel[3],
                                    }
                            g_sp.append((ov_g, dc_g))
                        local_specs_by_g[gn_c] = g_sp or [({}, {})]
                    else:
                        iso_aff_certified_by_gene[gn_c] = False
                        g_sp = []
                        for ix_e in (0, -1):
                            ov_g = {}
                            dc_g = {}
                            for vx in l_vs:
                                for sk_s, c_l, ow_s in vx["sites"]:
                                    c_sel = c_l[ix_e]
                                    ov_g[sk_s] = (c_sel[0], c_sel[1])
                                    dc_g[_desc_key_for_site(sk_s, ow_s)] = {
                                        "kaRel": float(c_sel[0]),
                                        "contextScore": float(c_sel[1]),
                                        "predictedLnKd": c_sel[2],
                                        "source": c_sel[3],
                                    }
                            g_sp.append((ov_g, dc_g))
                        local_specs_by_g[gn_c] = g_sp or [({}, {})]
                iso_aff_certified_global = all(iso_aff_certified_by_gene.values()) if iso_aff_certified_by_gene else True
                iso_aff_guarantee_label = (
                    "exact_uncoupled_per_gene_cartesian"
                    if iso_aff_certified_global
                    else "explored_inner_saddle_no_global_enclosure"
                )
                k_mux_i = max((len(v_sp) for v_sp in local_specs_by_g.values()), default=1)
                for sh_idx_i, (ov_sh_b, dc_sh_b) in enumerate(sh_specs_i):
                    for m_i in range(k_mux_i):
                        ov_m_i = dict(ov_sh_b)
                        dc_m_i = dict(dc_sh_b)
                        for gn_c, v_sp in local_specs_by_g.items():
                            ov_add, dc_add = v_sp[m_i % len(v_sp)]
                            ov_m_i.update(ov_add)
                            dc_m_i.update(dc_add)
                        aff_specs_list.append((f"uncoupled_mux_{sh_idx_i}_{m_i}", ov_m_i, dc_m_i))
            else:
                iso_aff_certified_global = False
                for gn_c in discrepant_genes_iso:
                    iso_aff_certified_by_gene[gn_c] = False
                iso_aff_guarantee_label = "explored_inner_saddle_no_global_enclosure"
                seen_ov_sigs: set[str] = set()

                def _add_ov_spec(lbl_s: str, pick_hi_fn: Any) -> None:
                    ov_s: dict[tuple[str, str, int, int], tuple[float, float | None]] = {}
                    desc_s: dict[str, Any] = {}
                    for v_i in iso_site_vars:
                        use_hi = bool(pick_hi_fn(v_i))
                        for sk_s, c_l, ow_s in v_i["sites"]:
                            c_sel = c_l[-1] if use_hi else c_l[0]
                            ov_s[sk_s] = (c_sel[0], c_sel[1])
                            desc_s[_desc_key_for_site(sk_s, ow_s)] = {
                                "kaRel": float(c_sel[0]),
                                "contextScore": float(c_sel[1]),
                                "predictedLnKd": c_sel[2],
                                "source": c_sel[3],
                            }
                    sig_s = json.dumps(desc_s, sort_keys=True)
                    if sig_s not in seen_ov_sigs:
                        seen_ov_sigs.add(sig_s)
                        aff_specs_list.append((lbl_s, ov_s, desc_s))

                _add_ov_spec("all_min_affinity", lambda _v: False)
                _add_ov_spec("all_max_affinity", lambda _v: True)
                focus_genes_af = sorted(
                    (orig_targets | iso_targets) & expressed_genes,
                    key=lambda g_f: (0 if g_f in discrepant_genes_iso else 1, -float(baseline_tpm.get(g_f, 0.0)), g_f),
                )[:12]
                for g_foc in focus_genes_af:
                    _add_ov_spec(f"antiphase_{g_foc}_self_max_comp_min", lambda v_x, gf=g_foc: gf in v_x["genes"])
                    _add_ov_spec(f"antiphase_{g_foc}_self_min_comp_max", lambda v_x, gf=g_foc: gf not in v_x["genes"])

            # Evaluate all affinity assignments on the nominal UTR profile AND jointly across UTR simplex profiles!
            for lbl_af0, ov_af0, desc_af0 in aff_specs_list:
                _eval_iso_aff_trial(lbl_af0, ov_af0, desc_af0, utr_prof_af=utr_isoform_profiles, share_vec_af=nom_share_snapshot)

            if utr_trial_profile_catalog:
                if len(utr_trial_profile_catalog) * len(aff_specs_list) <= 64:
                    joint_utr_aff_cartesian_complete = True
                    for utr_lbl_j, utr_prof_j, sh_snap_j in utr_trial_profile_catalog:
                        for lbl_af_j, ov_af_j, desc_af_j in aff_specs_list:
                            _eval_iso_aff_trial(
                                f"{utr_lbl_j}__{lbl_af_j}",
                                ov_af_j,
                                desc_af_j,
                                utr_prof_af=utr_prof_j,
                                share_vec_af=sh_snap_j,
                            )
                else:
                    joint_utr_aff_cartesian_complete = False
                    for utr_lbl_j, utr_prof_j, sh_snap_j in utr_trial_profile_catalog[:8]:
                        for lbl_af_j, ov_af_j, desc_af_j in aff_specs_list[:6]:
                            _eval_iso_aff_trial(
                                f"{utr_lbl_j}__{lbl_af_j}",
                                ov_af_j,
                                desc_af_j,
                                utr_prof_af=utr_prof_j,
                                share_vec_af=sh_snap_j,
                            )

        # Also promote pure UTR trials into `aff_trials_iso` when unknown UTR shares coexist with affinity discrepancies
        if unknown_pool_genes and iso_site_vars and utr_trial_profile_catalog:
            for utr_lbl_p, _utr_prof_p, sh_snap_p in utr_trial_profile_catalog:
                lo_u_map: dict[str, float] = {}
                la_u_map: dict[str, float] = {}
                conv_u_p = True
                ar_u_p = 0.0
                mr_u_p = 0.0
                for gn_k_u, recs_k_u in coupled_trial_records_by_gene.items():
                    for rc_u in recs_k_u:
                        if rc_u["label"] == utr_lbl_p and not rc_u.get("siteAffinities"):
                            lo_u_map[gn_k_u] = float(rc_u["lo"])
                            la_u_map[gn_k_u] = float(rc_u["la"])
                            conv_u_p = bool(rc_u["converged"])
                            ar_u_p = float(rc_u["ago2Res"])
                            mr_u_p = float(rc_u["mrnaRes"])
                            break
                if lo_u_map or la_u_map:
                    aff_trials_iso.append(
                        {
                            "label": f"{utr_lbl_p}__adopted_affinity",
                            "assignment": {},
                            "shareVector": sh_snap_p,
                            "converged": conv_u_p,
                            "ago2Res": ar_u_p,
                            "mrnaRes": mr_u_p,
                            "only_original": lo_u_map,
                            "only_isomir_a": la_u_map,
                            "no_original": {},
                            "no_isomir": {},
                        }
                    )

        utr_scan_summary["physicalSiteConsolidation"]["affinityCorrelationMode"] = aff_corr_mode_iso
        utr_scan_summary["physicalSiteConsolidation"]["independentAffinityVariableCount"] = len(iso_site_vars)
        utr_scan_summary["physicalSiteConsolidation"]["affinityBoundGuarantee"] = iso_aff_guarantee_label
        utr_scan_summary["physicalSiteConsolidation"]["affinityEnclosureCertified"] = iso_aff_certified_global

        # Mandatory standalone replay verifier for joint `(UTR share vector, site affinity override)` witnesses (Round-20 Item 2):
        # Evaluates `{**orig_payload, **reproduciblePayloadOverrides}` semantics strictly WITHOUT secretly inheriting
        # `user_site_aff_overrides` or `user_utr_isoform_profiles` when overridden in `reproduciblePayloadOverrides`!
        witness_replay_cache: dict[str, tuple[dict[str, float], dict[str, float], bool, float, float]] = {}

        def _replay_verify_witness_state(
            repro_payload_overrides: dict[str, Any],
        ) -> tuple[dict[str, float], dict[str, float], bool, float, float]:
            nonlocal conn
            cache_k_rep = json.dumps(repro_payload_overrides or {}, sort_keys=True)
            if cache_k_rep in witness_replay_cache:
                return witness_replay_cache[cache_k_rep]
            if "utrIsoformProfiles" in repro_payload_overrides:
                eff_w_utr = _ec.parse_utr_isoform_profiles(repro_payload_overrides["utrIsoformProfiles"])
            else:
                eff_w_utr = user_utr_isoform_profiles
            if "siteAffinityOverrides" in repro_payload_overrides:
                eff_w_aff = _ec.parse_site_affinity_overrides(repro_payload_overrides["siteAffinityOverrides"])
            else:
                eff_w_aff = user_site_aff_overrides
            _, rebuilt_prof_w, rebuilt_meta_w = consolidate_gene_utr_sequence_isoforms(
                [dict(x) for x in raw_utr_seq_entries_orig],
                utr_isoform_profiles=eff_w_utr,
                gene_isoform_ratios=gene_isoform_ratios,
            )
            with _ec._open_pinned_reference_snapshot(db_path) as (conn_rep, _, _):
                prev_conn_rep = conn
                conn = conn_rep
                try:
                    if rebuilt_prof_w:
                        _annotate_verified_db_sites_on_utr_profiles(
                            conn_rep,
                            site_bundle,
                            rebuilt_prof_w,
                            rebuilt_meta_w,
                            sequence_overrides=seq_overrides_map,
                        )
                    lo_rep, la_rep, _, _, _, conv_rep, ar_rep, mr_rep, _ = _eval_trial_profile_lfcs(
                        rebuilt_prof_w or {},
                        site_aff_ov_in=eff_w_aff,
                        inherit_user_overrides=False,
                    )
                finally:
                    conn = prev_conn_rep
            res_rep = (lo_rep, la_rep, conv_rep, ar_rep, mr_rep)
            witness_replay_cache[cache_k_rep] = res_rep
            return res_rep

    _coexist_rows, coexist_r, coexist_data_a, _ = _ec.compute_correction_and_data_a(
        simulations["coexist"]["expression_rows"]
    )
    coexist_matched = simulations["coexist"]["matched_counts_by_gene"]
    coexist_rep = simulations["coexist"]["repression_sums_by_gene"]
    coexist_virtual_mrna = float(simulations["coexist"]["summary"]["correctedVirtualMrnaMolecules"])
    _, no_orig_1_5x, no_orig_2_0x, _no_original_data_b = _ec.apply_correction_for_data_b(
        simulations["no_original"]["expression_rows"],
        coexist_r,
        coexist_data_a,
        matched_data_a=coexist_matched,
        corrected_virtual_mrna_a=coexist_virtual_mrna,
        repression_data_a=coexist_rep,
    )
    _, no_iso_1_5x, no_iso_2_0x, _no_isomir_data_b = _ec.apply_correction_for_data_b(
        simulations["no_isomir"]["expression_rows"],
        coexist_r,
        coexist_data_a,
        matched_data_a=coexist_matched,
        corrected_virtual_mrna_a=coexist_virtual_mrna,
        repression_data_a=coexist_rep,
    )

    # Individual isoform repression curves relative to hairpin-free ("neither") state
    _neither_rows, neither_r, neither_data_a, _ = _ec.compute_correction_and_data_a(
        simulations["neither"]["expression_rows"]
    )
    neither_matched = simulations["neither"]["matched_counts_by_gene"]
    neither_rep = simulations["neither"]["repression_sums_by_gene"]
    neither_virtual_mrna = float(simulations["neither"]["summary"]["correctedVirtualMrnaMolecules"])
    only_orig_rows, _, _, _ = _ec.apply_correction_for_data_b(
        simulations["only_original"]["expression_rows"],
        neither_r,
        neither_data_a,
        matched_data_a=neither_matched,
        corrected_virtual_mrna_a=neither_virtual_mrna,
        repression_data_a=neither_rep,
    )
    only_iso_a_rows, _, _, _ = _ec.apply_correction_for_data_b(
        simulations["only_isomir_a"]["expression_rows"],
        neither_r,
        neither_data_a,
        matched_data_a=neither_matched,
        corrected_virtual_mrna_a=neither_virtual_mrna,
        repression_data_a=neither_rep,
    )
    orig_only_lfc = {
        str(r["Gene_Symbol"]): (
            float(r["log2_fold_change"])
            if isinstance(r["log2_fold_change"], (int, float)) and math.isfinite(float(r["log2_fold_change"]))
            else 0.0
        )
        for r in only_orig_rows
    }
    iso_a_only_lfc = {
        str(r["Gene_Symbol"]): (
            float(r["log2_fold_change"])
            if isinstance(r["log2_fold_change"], (int, float)) and math.isfinite(float(r["log2_fold_change"]))
            else 0.0
        )
        for r in only_iso_a_rows
    }

    def _rewiring_role(gene_sym: str) -> str:
        in_orig = gene_sym in orig_targets
        in_iso = gene_sym in iso_targets
        if in_orig and in_iso:
            return "shared_dual_target"
        if in_orig:
            return "canonical_only_target"
        if in_iso:
            return "de_novo_isomir_target"
        return "indirect_ago2_competition"

    def _gene_evidence_summary(gene_sym: str) -> tuple[str, str, str]:
        t_orig = evidence_by_iso_gene[original].get(gene_sym, "none")
        t_iso_a = evidence_by_iso_gene[isomir_a].get(gene_sym, "none")
        tiers = {t for t in (t_orig, t_iso_a) if t != "none"}
        if any("experimental" in t for t in tiers):
            summary_t = "experimental_binding_observed"
        elif any("reclassified" in t for t in tiers) and any(t.startswith("reference_db+") for t in tiers):
            summary_t = "reference_db+utr_sequence_reclassified_site"
        elif any("reclassified" in t for t in tiers):
            summary_t = "reference_db_coord_reclassified_by_utr_sequence"
        elif any("utr_sequence_scanned_site" in t for t in tiers) and any(t.startswith("reference_db") for t in tiers):
            summary_t = "reference_db+utr_sequence_scanned_site"
        elif any("utr_sequence_scanned_site" in t for t in tiers):
            summary_t = "utr_sequence_scanned_site"
        elif "reference_db+utr_sequence_scan_corroborated" in tiers:
            summary_t = "reference_db+utr_sequence_scan_corroborated"
        elif "sequence_derived_shifted_seed" in tiers and any(t.startswith("reference_db") for t in tiers):
            summary_t = "reference_db+sequence_derived_shifted_seed"
        elif "sequence_derived_shifted_seed" in tiers:
            summary_t = "sequence_derived_shifted_seed"
        elif any(t.startswith("reference_db") for t in tiers):
            summary_t = "reference_db"
        else:
            summary_t = "indirect_no_direct_site"
        return t_orig, t_iso_a, summary_t

    # Separate evaluation of (1) candidate addition by tier vs (2) repression strength by tier
    def _build_iso_tier_breakdown(m_iso: str, lfc_map: dict[str, float]) -> dict[str, Any]:
        ev_map = evidence_by_iso_gene.get(m_iso, {})
        tiers_dict: dict[str, list[float]] = {
            "reference_db": [],
            "utr_sequence_scanned_site": [],
            "sequence_derived_shifted_seed": [],
            "experimental_binding_observed": [],
        }
        for g_sym, tier_lbl in ev_map.items():
            val = lfc_map.get(g_sym, 0.0)
            if "experimental" in tier_lbl:
                tiers_dict["experimental_binding_observed"].append(val)
            if "utr_sequence_scanned_site" in tier_lbl or "reclassified" in tier_lbl:
                tiers_dict["utr_sequence_scanned_site"].append(val)
            if tier_lbl.startswith("reference_db") and tier_lbl != "reference_db_coord_reclassified_by_utr_sequence":
                tiers_dict["reference_db"].append(val)
            elif tier_lbl.startswith("sequence_derived"):
                tiers_dict["sequence_derived_shifted_seed"].append(val)
        out_b: dict[str, Any] = {}
        for tk, vals in tiers_dict.items():
            out_b[tk] = {
                "candidateCount": len(vals),
                "meanPredictedLog2FC": round(math.fsum(vals) / len(vals), 4) if vals else 0.0,
                "medianPredictedLog2FC": round(_ec._median_float(vals), 4) if vals else 0.0,
                "repressedAtLeast1_15xCount": sum(1 for v in vals if v <= -math.log2(1.15)),
            }
        return out_b

    target_evidence_breakdown = {
        "candidateMode": cand_mode,
        "experimentalAffinityMode": exp_affinity_mode,
        "original": _build_iso_tier_breakdown(original, orig_only_lfc),
        "isomirA": _build_iso_tier_breakdown(isomir_a, iso_a_only_lfc),
    }

    def _fmt_exp_reads(iso_k: str, g_k: str) -> float | None:
        if exp_site_cnt_by_iso_gene[iso_k].get(g_k, 0) == 0:
            return 0.0
        rv_opt = exp_reads_by_iso_gene[iso_k].get(g_k)
        return round(float(rv_opt), 2) if rv_opt is not None else None

    cf_neither_map = simulations["neither"].get("counterfactual_gene_state") or {}
    cf_orig_map = simulations["only_original"].get("counterfactual_gene_state") or {}
    cf_iso_a_map = simulations["only_isomir_a"].get("counterfactual_gene_state") or {}
    all_cf_triples_for_cond = [(cf_neither_map, cf_orig_map, cf_iso_a_map)] + joint_pool_cf_states

    def _eval_pure_class_surv(cf_map_sc: dict[str, list[list[Any]]], gsym: str, iso_cls_e: dict[str, Any], u_scale_v: float) -> float:
        raw_cf = cf_map_sc.get(gsym) or []
        if not raw_cf or u_scale_v <= 1e-12:
            return 1.0
        act_items: list[tuple[str, int, int, float, float, int, bool]] = []
        for ent in raw_cf:
            tx_e = str(ent[1] or "")
            us_e = int(ent[2])
            ue_e = int(ent[3])
            if _ec._isoform_entry_retains_site(
                iso_cls_e,
                us_e,
                ue_e,
                tx_e,
                site_owner_keys=_owner_keys_for_cf_mirna(str(ent[0])),
            ):
                act_items.append(
                    (
                        tx_e,
                        us_e,
                        ue_e,
                        float(ent[5]),
                        float(ent[6]),
                        int(ent[8]) if len(ent) >= 9 else -1,
                        int(ent[7]) >= 1 if len(ent) >= 8 else False,
                    )
                )
        if not act_items:
            return 1.0
        s_cls, _ = _ec._eval_subpop_survival_and_thetas_from_activities(
            act_items,
            overlap_mode=eff_ov_iso,
            steric_gap_nt=eff_gap_iso,
            survival_formula=continuous_survival_formula,
            close_site_mode=close_site_interaction_mode,
            collapse_tx_bucket=True,
        )
        return (1.0 - u_scale_v) + u_scale_v * s_cls

    def _build_gene_comp_record(gsym: str) -> dict[str, Any]:
        t_orig, t_iso_a, t_sum = _gene_evidence_summary(gsym)
        lo = orig_only_lfc.get(gsym, 0.0)
        la = iso_a_only_lfc.get(gsym, 0.0)
        sel_d = la - lo
        c_meta = utr_consolidation_meta.get(gsym)
        if c_meta is not None:
            k_dist = int(c_meta["distinctSequenceCount"])
            dup_cnt = int(c_meta["collapsedDuplicateCount"])
            sh_status = str(c_meta["shareStatus"])
        else:
            k_dist = 0
            dup_cnt = 0
            sh_status = "no_utr_sequence_provided"

        lo_vals = [lo]
        la_vals = [la]
        sel_vals = [sel_d]
        forward_trials_g: list[dict[str, Any]] = [
            {
                "label": "equal_share_nominal",
                "lo": lo,
                "la": la,
                "sel": sel_d,
                "converged": nom_conv_ok,
                "ago2Res": nom_ago2_res,
                "mrnaRes": nom_mrna_res,
                "fromForwardSolver": True,
                "shareVector": nom_share_snapshot,
                "siteAffinities": {},
            }
        ]
        for tr_rec in coupled_trial_records_by_gene.get(gsym, ()):
            lo_vals.append(float(tr_rec["lo"]))
            la_vals.append(float(tr_rec["la"]))
            sel_vals.append(float(tr_rec["sel"]))
            forward_trials_g.append(tr_rec)

        if sh_status == "unknown_shares_admissible_range" and c_meta is not None:
            if not bool(phys_cfg_iso["target_depletion"]):
                share_guar = "exact_uncoupled_simplex_vertices"
                if len(unknown_pool_genes) > 12:
                    u_sc = (
                        max(0.0, min(1.0, float(gene_isoform_ratios[gsym])))
                        if (gene_isoform_ratios is not None and gsym in gene_isoform_ratios)
                        else 1.0
                    )
                    cls_objs_g = c_meta["classObjects"]
                    pure_entries_g = _build_class_entries_with_shares(gsym, cls_objs_g, [u_sc] * len(cls_objs_g))
                    for p_idx, pure_e in enumerate(pure_entries_g):
                        sn_v = _eval_pure_class_surv(cf_neither_map, gsym, pure_e, u_sc)
                        so_v = _eval_pure_class_surv(cf_orig_map, gsym, pure_e, u_sc)
                        sa_v = _eval_pure_class_surv(cf_iso_a_map, gsym, pure_e, u_sc)
                        lo_c = math.log2(max(1e-12, so_v) / max(1e-12, sn_v))
                        la_c = math.log2(max(1e-12, sa_v) / max(1e-12, sn_v))
                        lo_vals.append(lo_c)
                        la_vals.append(la_c)
                        sel_vals.append(la_c - lo_c)
                        wv_pure_v = [u_sc if idx_pv == p_idx else 0.0 for idx_pv in range(len(cls_objs_g))]
                        vertex_share_vec = _override_single_gene_in_snapshot(
                            nom_share_snapshot, gsym, cls_objs_g, wv_pure_v
                        )
                        forward_trials_g.append(
                            {
                                "label": f"uncoupled_pure_vertex_{p_idx}",
                                "lo": lo_c,
                                "la": la_c,
                                "sel": la_c - lo_c,
                                "converged": nom_conv_ok,
                                "ago2Res": nom_ago2_res,
                                "mrnaRes": nom_mrna_res,
                                "fromForwardSolver": nom_conv_ok,
                                "shareVector": vertex_share_vec,
                                "siteAffinities": {},
                            }
                        )
            else:
                if len(unknown_pool_genes) <= 12:
                    share_guar = "coupled_single_gene_simplex_plus_joint_pool_extremes"
                else:
                    share_guar = "conditional_simplex_vertices_plus_joint_pool_extremes"
                    u_sc = (
                        max(0.0, min(1.0, float(gene_isoform_ratios[gsym])))
                        if (gene_isoform_ratios is not None and gsym in gene_isoform_ratios)
                        else 1.0
                    )
                    cls_objs_g = c_meta["classObjects"]
                    pure_entries_g = _build_class_entries_with_shares(gsym, cls_objs_g, [u_sc] * len(cls_objs_g))
                    for pure_e in pure_entries_g:
                        for cfn_s, cfo_s, cfa_s in all_cf_triples_for_cond:
                            sn_v = _eval_pure_class_surv(cfn_s, gsym, pure_e, u_sc)
                            so_v = _eval_pure_class_surv(cfo_s, gsym, pure_e, u_sc)
                            sa_v = _eval_pure_class_surv(cfa_s, gsym, pure_e, u_sc)
                            lo_c = math.log2(max(1e-12, so_v) / max(1e-12, sn_v))
                            la_c = math.log2(max(1e-12, sa_v) / max(1e-12, sn_v))
                            lo_vals.append(lo_c)
                            la_vals.append(la_c)
                            sel_vals.append(la_c - lo_c)
        elif unknown_pool_genes and bool(phys_cfg_iso["target_depletion"]):
            share_guar = "joint_pool_extremes_indirect_range"
        else:
            share_guar = "not_applicable_single_or_explicit_utr"

        min_sel = min(sel_vals)
        max_sel = max(sel_vals)
        conv_fwd_trials = [
            tr_c for tr_c in forward_trials_g if bool(tr_c.get("converged")) and bool(tr_c.get("fromForwardSolver"))
        ]
        neg_witness = min(conv_fwd_trials, key=lambda tr_c: float(tr_c["sel"])) if conv_fwd_trials else None
        pos_witness = max(conv_fwd_trials, key=lambda tr_c: float(tr_c["sel"])) if conv_fwd_trials else None

        is_coupled_aff_g = bool(phys_cfg_iso["target_depletion"])
        has_aff_effect_g = bool(aff_trials_iso) and (is_coupled_aff_g or (gsym in discrepant_genes_iso))
        has_utr_effect_g = bool(
            sh_status == "unknown_shares_admissible_range" or (unknown_pool_genes and is_coupled_aff_g)
        )
        utr_enclosure_ok_g = bool(
            share_guar in {"not_applicable_single_or_explicit_utr", "exact_uncoupled_simplex_vertices"}
        )
        aff_enclosure_ok_g = (
            bool(iso_aff_certified_by_gene.get(gsym, iso_aff_certified_global))
            if has_aff_effect_g
            else True
        )
        joint_product_ok_g = bool(not (has_utr_effect_g and has_aff_effect_g) or joint_utr_aff_cartesian_complete)
        has_certified_global_enclosure = bool(
            utr_enclosure_ok_g
            and aff_enclosure_ok_g
            and joint_product_ok_g
            and nom_conv_ok
            and all(bool(tr_c.get("converged")) for tr_c in forward_trials_g)
        )
        uncertified_axes: list[str] = []
        if not utr_enclosure_ok_g:
            uncertified_axes.append(f"utr_isoform_shares:{share_guar}")
        if not aff_enclosure_ok_g:
            uncertified_axes.append(f"site_affinities:{iso_aff_guarantee_label}")
        if not joint_product_ok_g:
            uncertified_axes.append("joint_utr_x_affinity_subsampled")
        cond_assumptions_note = ";".join(uncertified_axes) if uncertified_axes else "certified_admissible_domain_enclosed"

        def _build_repro_utr_profiles_merged(
            sv_w: dict[str, dict[str, float]],
        ) -> dict[str, list[dict[str, Any]]] | None:
            merged_u: dict[str, list[dict[str, Any]]] = {}
            if user_utr_isoform_profiles:
                for gn_uu, el_uu in sorted(user_utr_isoform_profiles.items()):
                    merged_u[str(gn_uu)] = [dict(x_uu) for x_uu in (el_uu or ())]
            if sv_w:
                snap_prof = _build_reproducible_profiles_from_snapshot(sv_w)
                for gn_su, el_su in sorted(snap_prof.items()):
                    merged_u[str(gn_su)] = el_su
            return merged_u or None

        def _build_repro_payload_overrides(
            sv_w: dict[str, dict[str, float]],
            af_w: dict[str, Any],
        ) -> dict[str, Any]:
            """Build COMPLETE effective overrides merging user-fixed affinities/UTR profiles + explored witness choices (Round-20 Item 2)."""
            ov_p: dict[str, Any] = {}
            merged_utr_out = _build_repro_utr_profiles_merged(sv_w)
            if merged_utr_out:
                ov_p["utrIsoformProfiles"] = merged_utr_out
                if step2_supplied_iso_utr_seqs and raw_utr_seq_entries_orig:
                    # Preserve full coupled sequence panel up to 500 entries so competing sponge transcripts remain exact (`test_r19_01`);
                    # filter to referenced genes only on massive transcriptome-wide dumps (`E-05`).
                    if len(raw_utr_seq_entries_orig) <= 500:
                        ov_p["utrSequences"] = [dict(x_sq) for x_sq in raw_utr_seq_entries_orig]
                    else:
                        rel_genes_u = set(merged_utr_out.keys())
                        ov_p["utrSequences"] = [
                            dict(x_sq) for x_sq in raw_utr_seq_entries_orig if str(x_sq.get("gene") or "") in rel_genes_u
                        ]
            merged_aff_out = {**base_user_aff_serialized_iso, **(af_w or {})}
            if merged_aff_out:
                ov_p["siteAffinityOverrides"] = merged_aff_out
            return ov_p

        thr_1_5x_iso = math.log2(1.5)

        selectivity_witness_audit: dict[str, Any] | None = None
        if (
            neg_witness is not None
            and pos_witness is not None
            and float(neg_witness["sel"]) < -1e-6
            and float(pos_witness["sel"]) > 1e-6
        ):
            neg_sv = dict(neg_witness.get("shareVector") or {})
            pos_sv = dict(pos_witness.get("shareVector") or {})
            neg_af = dict(neg_witness.get("siteAffinities") or {})
            pos_af = dict(pos_witness.get("siteAffinities") or {})
            neg_repro_ov = _build_repro_payload_overrides(neg_sv, neg_af)
            pos_repro_ov = _build_repro_payload_overrides(pos_sv, pos_af)
            neg_rep_lo, neg_rep_la, neg_rep_conv, neg_rep_ar, neg_rep_mr = _replay_verify_witness_state(neg_repro_ov)
            pos_rep_lo, pos_rep_la, pos_rep_conv, pos_rep_ar, pos_rep_mr = _replay_verify_witness_state(pos_repro_ov)
            neg_rep_sel = float(neg_rep_la.get(gsym, 0.0)) - float(neg_rep_lo.get(gsym, 0.0))
            pos_rep_sel = float(pos_rep_la.get(gsym, 0.0)) - float(pos_rep_lo.get(gsym, 0.0))
            neg_rep_err = abs(neg_rep_sel - float(neg_witness["sel"]))
            pos_rep_err = abs(pos_rep_sel - float(pos_witness["sel"]))
            replay_ok = bool(
                neg_rep_conv
                and pos_rep_conv
                and neg_rep_err <= 1e-8
                and pos_rep_err <= 1e-8
                and neg_rep_sel < -1e-6
                and pos_rep_sel > 1e-6
            )
            sel_dir_status = "sign_flip_confirmed" if replay_ok else "unresolved"
            selectivity_witness_audit = {
                "witnessVerified": replay_ok,
                "standaloneReplayToleranceLog2FC": 1e-8,
                "negativeWitnessShareByGene": neg_sv,
                "positiveWitnessShareByGene": pos_sv,
                "negativeWitnessSiteAffinities": neg_repro_ov.get("siteAffinityOverrides", {}),
                "positiveWitnessSiteAffinities": pos_repro_ov.get("siteAffinityOverrides", {}),
                "negativeWitnessSelectivityDeltaUnrounded": float(neg_witness["sel"]),
                "positiveWitnessSelectivityDeltaUnrounded": float(pos_witness["sel"]),
                "replayedNegativeWitnessSelectivityDeltaUnrounded": float(neg_rep_sel),
                "replayedPositiveWitnessSelectivityDeltaUnrounded": float(pos_rep_sel),
                "negativeWitness": {
                    "trialLabel": str(neg_witness["label"]),
                    "canonicalOnlyLog2FC": round(float(neg_witness["lo"]), 8),
                    "isomirOnlyLog2FC": round(float(neg_witness["la"]), 8),
                    "selectivityDeltaLog2FC": round(float(neg_witness["sel"]), 8),
                    "replayedSelectivityDeltaLog2FC": round(neg_rep_sel, 8),
                    "replayAbsErrorLog2FC": float(f"{neg_rep_err:.3e}"),
                    "replaySameSign": bool(neg_rep_sel < -1e-6),
                    "maxAgo2Residual": max(float(neg_witness["ago2Res"]), float(neg_rep_ar)),
                    "maxMrnaSteadyStateResidual": max(float(neg_witness["mrnaRes"]), float(neg_rep_mr)),
                    "unknownGeneIsoformShares": neg_sv,
                    "siteAffinities": neg_repro_ov.get("siteAffinityOverrides", {}),
                    "reproducibleUtrIsoformProfiles": neg_repro_ov.get("utrIsoformProfiles") or {},
                    "reproduciblePayloadOverrides": neg_repro_ov,
                },
                "positiveWitness": {
                    "trialLabel": str(pos_witness["label"]),
                    "canonicalOnlyLog2FC": round(float(pos_witness["lo"]), 8),
                    "isomirOnlyLog2FC": round(float(pos_witness["la"]), 8),
                    "selectivityDeltaLog2FC": round(float(pos_witness["sel"]), 8),
                    "replayedSelectivityDeltaLog2FC": round(pos_rep_sel, 8),
                    "replayAbsErrorLog2FC": float(f"{pos_rep_err:.3e}"),
                    "replaySameSign": bool(pos_rep_sel > 1e-6),
                    "maxAgo2Residual": max(float(pos_witness["ago2Res"]), float(pos_rep_ar)),
                    "maxMrnaSteadyStateResidual": max(float(pos_witness["mrnaRes"]), float(pos_rep_mr)),
                    "unknownGeneIsoformShares": pos_sv,
                    "siteAffinities": pos_repro_ov.get("siteAffinityOverrides", {}),
                    "reproducibleUtrIsoformProfiles": pos_repro_ov.get("utrIsoformProfiles") or {},
                    "reproduciblePayloadOverrides": pos_repro_ov,
                },
            }
        elif has_certified_global_enclosure and (
            min_sel > 1e-6 or max_sel < -1e-6 or (abs(min_sel) <= 1e-9 and abs(max_sel) <= 1e-9)
        ):
            sel_dir_status = "sign_flip_excluded"
        else:
            sel_dir_status = "unresolved"

        def _joint_15_status(vmin: float, vmax: float) -> str:
            min_abs_v = 0.0 if (vmin <= 0.0 <= vmax) else min(abs(vmin), abs(vmax))
            max_abs_v = max(abs(vmin), abs(vmax))
            if min_abs_v < thr_1_5x_iso - 1e-9 and max_abs_v >= thr_1_5x_iso - 1e-9:
                if has_utr_effect_g and has_aff_effect_g:
                    return "joint_utr_and_affinity_assumption_dependent"
                if has_aff_effect_g:
                    return "affinity_assumption_dependent"
                return "utr_share_assumption_dependent"
            if not has_certified_global_enclosure:
                if (not aff_enclosure_ok_g) and utr_enclosure_ok_g:
                    return "undetermined_unbounded_affinity_space"
                if (not utr_enclosure_ok_g) and aff_enclosure_ok_g and not has_aff_effect_g:
                    return "undetermined_coupled_utr_share_space"
                return "undetermined_joint_utr_affinity_space"
            if min_abs_v >= thr_1_5x_iso - 1e-9 and (vmin * vmax > 0.0):
                return "robustly_included_1_5x"
            return "robustly_excluded_1_5x"

        affinity_witness_audit: dict[str, Any] | None = None
        if has_aff_effect_g:
            orig_candidates_af = [("adopted_median", {}, nom_share_snapshot, lo)] + [
                (str(tr_f["label"]), dict(tr_f.get("siteAffinities") or {}), dict(tr_f.get("shareVector") or {}), float(tr_f["lo"]))
                for tr_f in conv_fwd_trials
            ]
            iso_candidates_af = [("adopted_median", {}, nom_share_snapshot, la)] + [
                (str(tr_f["label"]), dict(tr_f.get("siteAffinities") or {}), dict(tr_f.get("shareVector") or {}), float(tr_f["la"]))
                for tr_f in conv_fwd_trials
            ]
            min_orig_w = min(orig_candidates_af, key=lambda x: x[3])
            max_orig_w = max(orig_candidates_af, key=lambda x: x[3])
            min_iso_w = min(iso_candidates_af, key=lambda x: x[3])
            max_iso_w = max(iso_candidates_af, key=lambda x: x[3])
            orig_aff_min = min(float(min_orig_w[3]), min(lo_vals))
            orig_aff_max = max(float(max_orig_w[3]), max(lo_vals))
            iso_aff_min = min(float(min_iso_w[3]), min(la_vals))
            iso_aff_max = max(float(max_iso_w[3]), max(la_vals))
            can_15_aff_status = _joint_15_status(orig_aff_min, orig_aff_max)
            iso_15_aff_status = _joint_15_status(iso_aff_min, iso_aff_max)
            noo_vals_af = [float(tr_a["no_original"].get(gsym, 0.0)) for tr_a in aff_trials_iso if gsym in tr_a["no_original"]]
            noa_vals_af = [float(tr_a["no_isomir"].get(gsym, 0.0)) for tr_a in aff_trials_iso if gsym in tr_a["no_isomir"]]
            coex_15_dep = bool(
                (noo_vals_af and _joint_15_status(min(noo_vals_af), max(noo_vals_af)).endswith("_assumption_dependent"))
                or (noa_vals_af and _joint_15_status(min(noa_vals_af), max(noa_vals_af)).endswith("_assumption_dependent"))
            )
            aff_dep_15_flag = bool(
                can_15_aff_status.endswith("_assumption_dependent")
                or iso_15_aff_status.endswith("_assumption_dependent")
                or coex_15_dep
            )
            aff_guar_g = iso_aff_guarantee_label

            # Standalone public-equivalent replay verification of ALL FOUR extrema (`canonicalMin/Max`, `isomirMin/Max`)
            # using ONLY emitted `reproduciblePayloadOverrides` (checking `<= 1e-8` log2FC AND 0 `1.5x`-status mismatches!)
            min_orig_ov = _build_repro_payload_overrides(min_orig_w[2], min_orig_w[1])
            max_orig_ov = _build_repro_payload_overrides(max_orig_w[2], max_orig_w[1])
            min_iso_ov = _build_repro_payload_overrides(min_iso_w[2], min_iso_w[1])
            max_iso_ov = _build_repro_payload_overrides(max_iso_w[2], max_iso_w[1])
            min_rep_lo, _, min_rep_conv, min_rep_ar, min_rep_mr = _replay_verify_witness_state(min_orig_ov)
            max_rep_lo, _, max_rep_conv, max_rep_ar, max_rep_mr = _replay_verify_witness_state(max_orig_ov)
            _, min_rep_la, min_iso_conv, min_iso_ar, min_iso_mr = _replay_verify_witness_state(min_iso_ov)
            _, max_rep_la, max_iso_conv, max_iso_ar, max_iso_mr = _replay_verify_witness_state(max_iso_ov)
            min_orig_rep_v = float(min_rep_lo.get(gsym, 0.0))
            max_orig_rep_v = float(max_rep_lo.get(gsym, 0.0))
            min_iso_rep_v = float(min_rep_la.get(gsym, 0.0))
            max_iso_rep_v = float(max_rep_la.get(gsym, 0.0))
            min_orig_rep_err = abs(min_orig_rep_v - float(min_orig_w[3]))
            max_orig_rep_err = abs(max_orig_rep_v - float(max_orig_w[3]))
            min_iso_rep_err = abs(min_iso_rep_v - float(min_iso_w[3]))
            max_iso_rep_err = abs(max_iso_rep_v - float(max_iso_w[3]))

            def _meets_15_pt(val_x: float) -> bool:
                return abs(val_x) >= thr_1_5x_iso - 1e-9

            mismatch_15_cnt = sum(
                1
                for pred_x, rep_x in (
                    (float(min_orig_w[3]), min_orig_rep_v),
                    (float(max_orig_w[3]), max_orig_rep_v),
                    (float(min_iso_w[3]), min_iso_rep_v),
                    (float(max_iso_w[3]), max_iso_rep_v),
                )
                if abs(abs(pred_x) - thr_1_5x_iso) > 1e-9 and (_meets_15_pt(pred_x) != _meets_15_pt(rep_x))
            )
            aff_replay_ok = bool(
                min_rep_conv
                and max_rep_conv
                and min_iso_conv
                and max_iso_conv
                and min_orig_rep_err <= 1e-8
                and max_orig_rep_err <= 1e-8
                and min_iso_rep_err <= 1e-8
                and max_iso_rep_err <= 1e-8
                and mismatch_15_cnt == 0
            )
            affinity_witness_audit = {
                "witnessVerified": aff_replay_ok,
                "standaloneReplayToleranceLog2FC": 1e-8,
                "candidate1_5xReplayMismatchCount": mismatch_15_cnt,
                "affinityEnclosureCertified": bool(has_certified_global_enclosure),
                "affinityBoundGuarantee": aff_guar_g,
                "conditionalAssumptionsNote": cond_assumptions_note,
                "canonicalMinWitness": {
                    "trialLabel": min_orig_w[0],
                    "predictedLog2FC": round(float(min_orig_w[3]), 9),
                    "replayedPredictedLog2FC": round(min_orig_rep_v, 9),
                    "replayAbsErrorLog2FC": float(f"{min_orig_rep_err:.3e}"),
                    "replay1_5xConsistent": bool(_meets_15_pt(float(min_orig_w[3])) == _meets_15_pt(min_orig_rep_v)),
                    "maxAgo2Residual": float(min_rep_ar),
                    "maxMrnaSteadyStateResidual": float(min_rep_mr),
                    "unknownGeneIsoformShares": min_orig_w[2],
                    "siteAffinities": min_orig_ov.get("siteAffinityOverrides", {}),
                    "reproduciblePayloadOverrides": min_orig_ov,
                },
                "canonicalMaxWitness": {
                    "trialLabel": max_orig_w[0],
                    "predictedLog2FC": round(float(max_orig_w[3]), 9),
                    "replayedPredictedLog2FC": round(max_orig_rep_v, 9),
                    "replayAbsErrorLog2FC": float(f"{max_orig_rep_err:.3e}"),
                    "replay1_5xConsistent": bool(_meets_15_pt(float(max_orig_w[3])) == _meets_15_pt(max_orig_rep_v)),
                    "maxAgo2Residual": float(max_rep_ar),
                    "maxMrnaSteadyStateResidual": float(max_rep_mr),
                    "unknownGeneIsoformShares": max_orig_w[2],
                    "siteAffinities": max_orig_ov.get("siteAffinityOverrides", {}),
                    "reproduciblePayloadOverrides": max_orig_ov,
                },
                "isomirMinWitness": {
                    "trialLabel": min_iso_w[0],
                    "predictedLog2FC": round(float(min_iso_w[3]), 9),
                    "replayedPredictedLog2FC": round(min_iso_rep_v, 9),
                    "replayAbsErrorLog2FC": float(f"{min_iso_rep_err:.3e}"),
                    "replay1_5xConsistent": bool(_meets_15_pt(float(min_iso_w[3])) == _meets_15_pt(min_iso_rep_v)),
                    "maxAgo2Residual": float(min_iso_ar),
                    "maxMrnaSteadyStateResidual": float(min_iso_mr),
                    "unknownGeneIsoformShares": min_iso_w[2],
                    "siteAffinities": min_iso_ov.get("siteAffinityOverrides", {}),
                    "reproduciblePayloadOverrides": min_iso_ov,
                },
                "isomirMaxWitness": {
                    "trialLabel": max_iso_w[0],
                    "predictedLog2FC": round(float(max_iso_w[3]), 9),
                    "replayedPredictedLog2FC": round(max_iso_rep_v, 9),
                    "replayAbsErrorLog2FC": float(f"{max_iso_rep_err:.3e}"),
                    "replay1_5xConsistent": bool(_meets_15_pt(float(max_iso_w[3])) == _meets_15_pt(max_iso_rep_v)),
                    "maxAgo2Residual": float(max_iso_ar),
                    "maxMrnaSteadyStateResidual": float(max_iso_mr),
                    "unknownGeneIsoformShares": max_iso_w[2],
                    "siteAffinities": max_iso_ov.get("siteAffinityOverrides", {}),
                    "reproduciblePayloadOverrides": max_iso_ov,
                },
            }
        else:
            orig_aff_min = min(lo_vals)
            orig_aff_max = max(lo_vals)
            iso_aff_min = min(la_vals)
            iso_aff_max = max(la_vals)
            can_15_aff_status = _joint_15_status(orig_aff_min, orig_aff_max)
            iso_15_aff_status = _joint_15_status(iso_aff_min, iso_aff_max)
            aff_dep_15_flag = False
            aff_guar_g = "not_applicable_single_affinity"

        orig_bnd_g = float((simulations["only_original"].get("bound_ago2_by_gene_mirna", {}).get(gsym) or {}).get(original, 0.0))
        iso_a_bnd_g = float((simulations["only_isomir_a"].get("bound_ago2_by_gene_mirna", {}).get(gsym) or {}).get(isomir_a, 0.0))

        rec_out_iso: dict[str, Any] = {
            "Gene_Symbol": gsym,
            "expressed_in_background": gsym in expressed_genes,
            "baseline_tpm": round(float(baseline_tpm.get(gsym, 0.0)), 4),
            "rewiring_class": _rewiring_role(gsym),
            "canonical_evidence_tier": t_orig,
            "isomir_a_evidence_tier": t_iso_a,
            "target_evidence_summary": t_sum,
            "canonical_affinity_source": affinity_source_by_iso_gene[original].get(gsym, "none"),
            "isomir_a_affinity_source": affinity_source_by_iso_gene[isomir_a].get(gsym, "none"),
            "canonical_experimental_site_count": int(exp_site_cnt_by_iso_gene[original].get(gsym, 0)),
            "canonical_experimental_chimera_reads": _fmt_exp_reads(original, gsym),
            "isomir_a_experimental_site_count": int(exp_site_cnt_by_iso_gene[isomir_a].get(gsym, 0)),
            "isomir_a_experimental_chimera_reads": _fmt_exp_reads(isomir_a, gsym),
            "distinct_utr_sequence_count": k_dist,
            "collapsed_duplicate_transcript_count": dup_cnt,
            "utr_isoform_share_status": sh_status,
            "utr_isoform_share_bound_guarantee": share_guar,
            "utr_isoform_share_bound_guarantee_label": iso_share_guarantee_labels_ext.get(share_guar, share_guar),
            "selectivity_direction_status": sel_dir_status,
            "canonical_only_bound_ago2_per_mrna": round(orig_bnd_g, 8),
            "isomir_a_only_bound_ago2_per_mrna": round(iso_a_bnd_g, 8),
            "canonical_only_predicted_log2fc": round(lo, 9),
            "min_canonical_only_predicted_log2fc": round(min(lo_vals), 9),
            "max_canonical_only_predicted_log2fc": round(max(lo_vals), 9),
            "canonical_affinity_min_predicted_log2fc": round(orig_aff_min, 9),
            "canonical_affinity_max_predicted_log2fc": round(orig_aff_max, 9),
            "canonical_1_5x_candidate_status": can_15_aff_status,
            "isomir_a_only_predicted_log2fc": round(la, 9),
            "min_isomir_a_only_predicted_log2fc": round(min(la_vals), 9),
            "max_isomir_a_only_predicted_log2fc": round(max(la_vals), 9),
            "isomir_a_affinity_min_predicted_log2fc": round(iso_aff_min, 9),
            "isomir_a_affinity_max_predicted_log2fc": round(iso_aff_max, 9),
            "isomir_a_1_5x_candidate_status": iso_15_aff_status,
            "affinity_bound_guarantee": aff_guar_g,
            "affinity_assumption_dependent_1_5x": aff_dep_15_flag,
            "joint_enclosure_certified": has_certified_global_enclosure,
            "conditional_assumptions_note": cond_assumptions_note,
            "selectivity_delta_log2fc_isomir_minus_canonical": round(sel_d, 9),
            "min_selectivity_delta_log2fc_isomir_minus_canonical": round(min_sel, 9),
            "max_selectivity_delta_log2fc_isomir_minus_canonical": round(max_sel, 9),
            "effective_model_config_hash": eff_hash_iso,
        }
        if selectivity_witness_audit is not None:
            rec_out_iso["selectivity_witness_audit"] = selectivity_witness_audit
        if affinity_witness_audit is not None:
            rec_out_iso["affinity_witness_audit"] = affinity_witness_audit
        return rec_out_iso

    union_direct = sorted(orig_targets | iso_targets)
    gene_level_comparison: list[dict[str, Any]] = [_build_gene_comp_record(gsym) for gsym in union_direct]
    gene_level_comparison.sort(
        key=lambda r: (
            -max(abs(float(r["canonical_only_predicted_log2fc"])), abs(float(r["isomir_a_only_predicted_log2fc"]))),
            str(r["Gene_Symbol"]),
        )
    )

    raw_panel_genes = payload.get("panelGenes")
    panel_gene_comparison: list[dict[str, Any]] = []
    if isinstance(raw_panel_genes, (list, tuple)):
        for pg_raw in raw_panel_genes:
            pg_norm = _ec.normalize_gene_symbol(str(pg_raw))
            if pg_norm:
                panel_gene_comparison.append(_build_gene_comp_record(pg_norm))
    elif isinstance(raw_panel_genes, str) and raw_panel_genes.strip():
        for pg_raw in re.split(r"[,;\s]+", raw_panel_genes.strip()):
            pg_norm = _ec.normalize_gene_symbol(pg_raw)
            if pg_norm:
                panel_gene_comparison.append(_build_gene_comp_record(pg_norm))
    if not panel_gene_comparison and gene_level_comparison:
        panel_gene_comparison = [dict(r_def) for r_def in gene_level_comparison[:15]]

    change_rows = []
    for comp_name, subset_15, subset_20 in [
        ("no_original_miRNA_vs_coexist", no_orig_1_5x, no_orig_2_0x),
        ("no_5p_isomiR_vs_coexist", no_iso_1_5x, no_iso_2_0x),
    ]:
        for threshold, subset in ((1.5, subset_15), (2.0, subset_20)):
            for item in subset:
                gsym = str(item["Gene_Symbol"])
                t_orig, t_iso_a, t_sum = _gene_evidence_summary(gsym)
                change_rows.append(
                    {
                        "comparison": comp_name,
                        "threshold": threshold,
                        "Gene_Symbol": gsym,
                        "rewiring_class": _rewiring_role(gsym),
                        "canonical_evidence_tier": t_orig,
                        "isomir_a_evidence_tier": t_iso_a,
                        "target_evidence_summary": t_sum,
                        "reference_tpm": item["dataA_tpm"],
                        "variant_tpm": item["dataB_tpm"],
                        "direction": item["direction"],
                        "fold_change": item["fold_change"],
                        "log2_fold_change": item.get("log2_fold_change"),
                        "compositional_tpm_log2fc": item.get("compositional_tpm_log2fc"),
                    }
                )
    change_rows.sort(key=lambda row: (row["comparison"], float(row["threshold"]), row["Gene_Symbol"]))
    for row in change_rows:
        row["original_miRNA"] = original
        row["isomir_a"] = isomir_a
        row["isomir_a_percent"] = percent_a
        row["isomir_b"] = isomir_b
        row["isomir_b_percent"] = percent_b
        row["abundance_source_mode"] = abundance_source_mode
        row["effective_model_config_hash"] = eff_hash_iso

    iso_b_slug = _ec.safe_slug(isomir_b) if isomir_b else "none"
    filename = (
        f"option_5p_isomir_{_ec.safe_slug(original)}_"
        f"{_ec.safe_slug(isomir_a)}_{percent_a}_{iso_b_slug}_{percent_b}_{option_run_id}.csv"
    )
    gene_comp_filename = (
        f"option_5p_isomir_gene_comparison_{_ec.safe_slug(original)}_"
        f"{_ec.safe_slug(isomir_a)}_{option_run_id}.csv"
    )
    iso_csv_rows_out = []
    for r_csv in gene_level_comparison:
        r_copy = {k: v for k, v in r_csv.items() if k not in {"selectivity_witness_audit", "affinity_witness_audit"}}
        w_bundle_iso: dict[str, Any] = {}
        if isinstance(r_csv.get("selectivity_witness_audit"), dict):
            sw_a = r_csv["selectivity_witness_audit"]
            w_bundle_iso["selectivity"] = {
                "negativeWitness": (sw_a.get("negativeWitness") or {}).get("reproduciblePayloadOverrides"),
                "positiveWitness": (sw_a.get("positiveWitness") or {}).get("reproduciblePayloadOverrides"),
            }
        if isinstance(r_csv.get("affinity_witness_audit"), dict):
            aw_a = r_csv["affinity_witness_audit"]
            w_bundle_iso["affinity"] = {
                k_aw: (aw_a.get(k_aw) or {}).get("reproduciblePayloadOverrides")
                for k_aw in ("canonicalMinWitness", "canonicalMaxWitness", "isomirMinWitness", "isomirMaxWitness")
                if isinstance(aw_a.get(k_aw), dict)
            }
        r_copy["witness_reproducible_overrides_json"] = (
            json.dumps(w_bundle_iso, ensure_ascii=False, sort_keys=True) if w_bundle_iso else ""
        )
        iso_csv_rows_out.append(r_copy)
    _ec.write_csv(
        results_root / job_id / gene_comp_filename,
        [
            "Gene_Symbol",
            "expressed_in_background",
            "baseline_tpm",
            "rewiring_class",
            "canonical_evidence_tier",
            "isomir_a_evidence_tier",
            "target_evidence_summary",
            "canonical_affinity_source",
            "isomir_a_affinity_source",
            "canonical_experimental_site_count",
            "canonical_experimental_chimera_reads",
            "isomir_a_experimental_site_count",
            "isomir_a_experimental_chimera_reads",
            "distinct_utr_sequence_count",
            "collapsed_duplicate_transcript_count",
            "utr_isoform_share_status",
            "utr_isoform_share_bound_guarantee",
            "utr_isoform_share_bound_guarantee_label",
            "selectivity_direction_status",
            "canonical_only_bound_ago2_per_mrna",
            "isomir_a_only_bound_ago2_per_mrna",
            "canonical_only_predicted_log2fc",
            "min_canonical_only_predicted_log2fc",
            "max_canonical_only_predicted_log2fc",
            "canonical_affinity_min_predicted_log2fc",
            "canonical_affinity_max_predicted_log2fc",
            "canonical_1_5x_candidate_status",
            "isomir_a_only_predicted_log2fc",
            "min_isomir_a_only_predicted_log2fc",
            "max_isomir_a_only_predicted_log2fc",
            "isomir_a_affinity_min_predicted_log2fc",
            "isomir_a_affinity_max_predicted_log2fc",
            "isomir_a_1_5x_candidate_status",
            "affinity_bound_guarantee",
            "affinity_assumption_dependent_1_5x",
            "joint_enclosure_certified",
            "conditional_assumptions_note",
            "selectivity_delta_log2fc_isomir_minus_canonical",
            "min_selectivity_delta_log2fc_isomir_minus_canonical",
            "max_selectivity_delta_log2fc_isomir_minus_canonical",
            "witness_reproducible_overrides_json",
            "effective_model_config_hash",
        ],
        iso_csv_rows_out,
    )
    provenance_obj, prov_filename = _ec.build_option_provenance(
        db_path,
        results_root,
        state,
        "isomir",
        option_run_id,
        {
            "originalMirna": original,
            "isomirA": isomir_a,
            "isomirAPercent": percent_a,
            "isomirB": isomir_b or None,
            "isomirBPercent": percent_b,
            "validationMaturityTier": "exploratory_rewiring_hypothesis",
            "isomirCandidateMode": cand_mode,
            "experimentalAffinityMode": exp_affinity_mode,
            "utrSequenceScanSummary": utr_scan_summary,
            "sequenceOverrides": seq_overrides_map or None,
            "cleavageDiagnostics": cleavage_diagnostics,
            "abundanceProvenance": abundance_provenance,
            "effectiveModelConfigHash": eff_hash_iso,
            "savedBaselineModelConfigHash": saved_hash_iso,
            "baselineRecomputedForModelOverride": needs_recomp_iso,
            "overriddenModelConfigFields": overridden_fields_iso,
        },
        db_content_hash=pinned_db_hash,
        executed_effective_config_hash=eff_hash_iso,
        validation_maturity_tier="exploratory_rewiring_hypothesis",
        overridden_config_fields=overridden_fields_iso,
    )
    _ec.write_csv(
        results_root / job_id / filename,
        [
            "comparison",
            "threshold",
            "Gene_Symbol",
            "rewiring_class",
            "canonical_evidence_tier",
            "isomir_a_evidence_tier",
            "target_evidence_summary",
            "reference_tpm",
            "variant_tpm",
            "direction",
            "fold_change",
            "log2_fold_change",
            "compositional_tpm_log2fc",
            "original_miRNA",
            "isomir_a",
            "isomir_a_percent",
            "isomir_b",
            "isomir_b_percent",
            "abundance_source_mode",
            "effective_model_config_hash",
        ],
        change_rows,
    )
    counts: dict[str, int] = {}
    for row in change_rows:
        key = f"{row['comparison']}_{row['threshold']}x"
        counts[key] = counts.get(key, 0) + 1

    de_novo_derepressed_on_iso_loss = sum(
        1
        for r in no_iso_1_5x
        if r["direction"] == "up" and str(r["Gene_Symbol"]) in (iso_targets - orig_targets)
    )
    canonical_derepressed_on_orig_loss = sum(
        1
        for r in no_orig_1_5x
        if r["direction"] == "up" and str(r["Gene_Symbol"]) in (orig_targets - iso_targets)
    )

    top_changes = sorted(
        [row for row in change_rows if float(row["threshold"]) == 1.5],
        key=lambda row: (-float(row["fold_change"]) if row["fold_change"] != "inf" else -math.inf, row["Gene_Symbol"]),
    )[:30]
    warnings: list[str] = list(pre_warnings)
    for scenario in ["coexist", "no_original", "no_isomir"]:
        warnings.extend(f"{scenario}: {warning}" for warning in simulations[scenario]["warnings"])

    solver_bnd_orig_genes = {
        gn_chk
        for gn_chk, bmap_chk in (simulations["only_original"].get("bound_ago2_by_gene_mirna") or {}).items()
        if float(bmap_chk.get(original, 0.0)) > 0.0
    }
    solver_bnd_iso_genes = {
        gn_chk
        for gn_chk, bmap_chk in (simulations["coexist"].get("bound_ago2_by_gene_mirna") or {}).items()
        if any(float(bmap_chk.get(m_i, 0.0)) > 0.0 for m_i in chosen[1:])
    } | {
        gn_chk
        for gn_chk, bmap_chk in (simulations["only_isomir_a"].get("bound_ago2_by_gene_mirna") or {}).items()
        if float(bmap_chk.get(isomir_a, 0.0)) > 0.0
    }
    resolved_site_table_summary = {
        "candidateMode": cand_mode,
        "referenceDbSitesReplacedForChosenGuides": bool(replace_db_mirnas_set),
        "canonicalResolvedTargetGeneCount": len(orig_targets),
        "isomirResolvedTargetGeneCount": len(iso_targets),
        "solverCanonicalBoundGeneCount": len(solver_bnd_orig_genes),
        "solverIsomirBoundGeneCount": len(solver_bnd_iso_genes),
        "solverBoundSubsetOfResolvedCandidates": (
            solver_bnd_orig_genes.issubset(orig_targets) and solver_bnd_iso_genes.issubset(iso_targets)
        ),
    }

    return {
        "jobId": job_id,
        "optionRunId": option_run_id,
        "status": "completed",
        "option": "isomir",
        "validationMaturityTier": "mechanistic_post_hoc",
        "effectiveModelConfigHash": eff_hash_iso,
        "executedEffectiveModelConfigHash": eff_hash_iso,
        "savedBaselineModelConfigHash": saved_hash_iso,
        "baselineRecomputedForModelOverride": needs_recomp_iso,
        "overriddenModelConfigFields": overridden_fields_iso,
        "originalMirna": original,
        "isomirA": isomir_a,
        "isomirAPercent": percent_a,
        "isomirB": isomir_b or None,
        "isomirBPercent": percent_b,
        "isomirCandidateMode": cand_mode,
        "experimentalAffinityMode": exp_affinity_mode,
        "utrSequenceScanSummary": utr_scan_summary,
        "resolvedSiteTableSummary": resolved_site_table_summary,
        "scenarioDiagnostics": {sc_k: simulations[sc_k]["matching_diagnostics"] for sc_k in simulations},
        "ago2MassConservationCheck": {
            "allScenariosConverged": all(
                simulations[sc]["matching_diagnostics"].get("massConservationConverged") in {True, "not_applicable"}
                for sc in simulations
            ),
            "maxGuideConservationDrift": max(
                (
                    float(simulations[sc]["matching_diagnostics"]["massConservationMaxError"])
                    for sc in simulations
                    if isinstance(simulations[sc]["matching_diagnostics"].get("massConservationMaxError"), (int, float))
                ),
                default=0.0,
            ),
        },
        "abundanceProvenance": abundance_provenance,
        "provenance": provenance_obj,
        "cleavageDiagnostics": cleavage_diagnostics,
        "externalSequenceCorrespondence": external_seq_correspondence,
        "sequenceOverrides": seq_overrides_map or None,
        "targetEvidenceBreakdown": target_evidence_breakdown,
        "geneLevelTotalCount": len(gene_level_comparison),
        "geneLevelIsomirComparison": gene_level_comparison[:200],
        "panelGeneComparison": panel_gene_comparison,
        "affinitySensitivitySummary": {
            "discrepantGeneCount": len(discrepant_genes_iso),
            "affinityAssumptionDependent1_5xGeneCount": sum(
                1 for r_af in gene_level_comparison if bool(r_af.get("affinity_assumption_dependent_1_5x"))
            ),
            "affinityAssumptionDependent1_5xGenes": [
                str(r_af["Gene_Symbol"])
                for r_af in gene_level_comparison
                if bool(r_af.get("affinity_assumption_dependent_1_5x"))
            ],
        },
        "rewiringSummary": {
            "canonicalExclusiveTargets": len(orig_targets - iso_targets),
            "deNovoIsomirExclusiveTargets": len(iso_targets - orig_targets),
            "sharedTargets": len(orig_targets & iso_targets),
            "referenceDbSharedTargets": len(db_targets_by_iso[original] & set().union(*(db_targets_by_iso[m] for m in chosen[1:]))),
            "sequenceDerivedAddedSharedTargets": len(orig_targets & iso_targets)
            - len(db_targets_by_iso[original] & set().union(*(db_targets_by_iso[m] for m in chosen[1:]))),
            "canonicalDerepressed1_5xOnOriginalLoss": canonical_derepressed_on_orig_loss,
            "deNovoDerepressed1_5xOnIsomirLoss": de_novo_derepressed_on_iso_loss,
        },
        "file": f"/api/results/{job_id}/{filename}",
        "geneComparisonFile": f"/api/results/{job_id}/{gene_comp_filename}",
        "provenanceFile": f"/api/results/{job_id}/{prov_filename}",
        "summary": {
            "totalRows": len(change_rows),
            "counts": counts,
            "coexistMatchedPairs": simulations["coexist"]["summary"]["matchedPairs"],
            "noOriginalMatchedPairs": simulations["no_original"]["summary"]["matchedPairs"],
            "noIsomirMatchedPairs": simulations["no_isomir"]["summary"]["matchedPairs"],
        },
        "warnings": warnings,
        "topChanges": top_changes,
    }


def _average_ranks(values: list[float]) -> list[float]:
    indexed = sorted(enumerate(values), key=lambda item: item[1])
    ranks = [0.0] * len(values)
    i = 0
    n = len(indexed)
    while i < n:
        j = i + 1
        while j < n and indexed[j][1] == indexed[i][1]:
            j += 1
        avg_rank = 0.5 * (i + 1 + j)
        for k in range(i, j):
            ranks[indexed[k][0]] = avg_rank
        i = j
    return ranks


def _spearman_corr_pure(xs: list[float], ys: list[float]) -> float | None:
    if len(xs) != len(ys) or len(xs) < 2:
        return None
    rx = _average_ranks(xs)
    ry = _average_ranks(ys)
    mx = math.fsum(rx) / len(rx)
    my = math.fsum(ry) / len(ry)
    cov = math.fsum((a - mx) * (b - my) for a, b in zip(rx, ry))
    vx = math.fsum((a - mx) ** 2 for a in rx)
    vy = math.fsum((b - my) ** 2 for b in ry)
    if vx <= 1e-18 or vy <= 1e-18:
        return None
    return max(-1.0, min(1.0, cov / math.sqrt(vx * vy)))


def run_option_stoichiometry_sensitivity(db_path: Path, payload: dict[str, Any], results_root: Path) -> dict[str, Any]:
    """Separate fixed-ratio discretization convergence from fixed-resolution biological miRNA:mRNA stoichiometry sensitivity."""
    job_id = str(payload.get("jobId") or "").strip()
    raw_mirna = str(payload.get("mirna") or "").strip()
    raw_effect = str(payload.get("effect") or "mimic_25pct").strip()
    perturb_family = _ec.parse_bool_flag(payload.get("perturbFamily"), default=False)
    point_prediction_only_s2 = _ec.parse_bool_flag(payload.get("pointPredictionOnly"), default=False)
    raw_locus_id = str(payload.get("locusId") or "").strip() or None
    parsed_locus_share = _ec.parse_locus_share_param(payload.get("locusShare"))
    locus_share_mode = str(payload.get("locusShareMode") or "auto").strip().lower() or "auto"
    if not job_id or not raw_mirna:
        raise ValueError("jobId and mirna are required.")
    option_run_id = uuid.uuid4().hex[:10]

    preset = _ec.parse_perturbation_preset(raw_effect)
    preset_code = str(preset["code"])
    direction = str(preset["direction"])
    tf_cascade_mode, tf_cascade_eta = _ec.parse_tf_cascade_eta(
        payload.get("tfCascadeMode"),
        float(preset.get("default_eta", 0.0)),
    )
    tf_cascade_control = str(payload.get("tfCascadeControl") or "normal").strip().lower() or "normal"
    if tf_cascade_control not in {"normal", "sign_flipped", "zero_tf"}:
        raise ValueError("tfCascadeControl must be 'normal', 'sign_flipped', or 'zero_tf'.")
    raw_masked_tf_drivers = payload.get("maskedTfDrivers")
    if isinstance(raw_masked_tf_drivers, str):
        masked_tf_drivers_pert = {
            _ec.normalize_gene_symbol(tok) for tok in re.split(r"[,;\s]+", raw_masked_tf_drivers) if _ec.normalize_gene_symbol(tok)
        } or None
    elif isinstance(raw_masked_tf_drivers, (list, tuple, set)):
        masked_tf_drivers_pert = {
            _ec.normalize_gene_symbol(str(tok)) for tok in raw_masked_tf_drivers if _ec.normalize_gene_symbol(str(tok))
        } or None
    else:
        masked_tf_drivers_pert = None

    in_mem_iso = payload.get("_inMemoryState")
    state = in_mem_iso if isinstance(in_mem_iso, dict) else _ec.load_analysis_state(results_root, job_id)
    with _ec._open_pinned_reference_snapshot(db_path) as (conn, _pinned_bundle, pinned_db_hash):
        _ec._check_state_with_pinned_conn(state, db_path, conn, pinned_db_hash)
        ctx_st = _ec.resolve_step2_execution_context(conn, state, payload)
        eff_cfg_stoich = ctx_st["eff_cfg"]
        eff_hash_stoich = str(ctx_st["eff_hash"])
        saved_hash_stoich = str(ctx_st["saved_hash"])
        needs_recomp_stoich = bool(ctx_st["needs_recompute_a"])
        overridden_fields_stoich = list(ctx_st["overridden_fields"])
        is_ago2_ip_st = bool(ctx_st["is_ago2_ip_input"])
        baseline_tpm = {str(k): float(v) for k, v in (state.get("baselineTpm") or state.get("dataA") or {}).items()}
        saved_base_w_st = {str(k): float(v) for k, v in state["mirnaWeights"].items()}
        raw_base_weights = {str(k): float(v) for k, v in (state.get("rawMirnaWeights") or saved_base_w_st).items()}
        eff_mm_stoich = str(ctx_st["matching_mode"])
        repression_mode = str(ctx_st["repression_mode"])
        ago2_loading_mode = str(ctx_st["ago2_loading_mode"])
        if is_ago2_ip_st:
            base_weights = (
                saved_base_w_st
                if isinstance(state.get("baselineAgo2IpMeasurement"), dict)
                else dict(raw_base_weights)
            )
            base_mirna_weight_sum = (
                float(state["baseMirnaWeightSum"])
                if state.get("baseMirnaWeightSum") is not None and isinstance(state.get("baselineAgo2IpMeasurement"), dict)
                else math.fsum(max(0.0, float(v)) for v in base_weights.values())
            )
        elif ago2_loading_mode != _ec.parse_ago2_loading_mode(state["ago2LoadingMode"]) and state.get("rawMirnaWeights"):
            base_weights = _ec.calibrate_mirna_weights_for_ago2(conn, raw_base_weights, ago2_loading_mode)
            base_mirna_weight_sum = math.fsum(max(0.0, float(v)) for v in base_weights.values())
        else:
            base_weights = saved_base_w_st
            base_mirna_weight_sum = (
                float(state["baseMirnaWeightSum"])
                if state.get("baseMirnaWeightSum") is not None
                else math.fsum(max(0.0, v) for v in base_weights.values())
            )
        ago2_pool_mode = str(ctx_st["ago2_pool_mode"])
        site_overlap_mode = ctx_st["site_overlap_mode"]
        continuous_survival_formula = str(ctx_st["continuous_survival_formula"])
        coupled_kinetic_calibration_mode = str(ctx_st["coupled_kinetic_calibration_mode"])
        post_binding_efficacy_mode = str(ctx_st["post_binding_efficacy_mode"])
        masked_target_mirnas = ctx_st["masked_target_mirnas"]
        masked_site_keys = ctx_st["masked_site_keys"]
        close_site_interaction_mode = str(ctx_st["close_site_interaction_mode"])
        steric_exclusion_gap_nt = ctx_st["steric_exclusion_gap_nt"]
        phys_cfg_stoich = ctx_st["phys_cfg"]
        eff_ov_stoich = str(phys_cfg_stoich["site_overlap_mode"])
        eff_steric_gap_stoich = int(phys_cfg_stoich["steric_exclusion_gap_nt"])
        unindexed_guide_bg_sink = float(ctx_st["unindexed_guide_bg_sink"])
        unindexed_guide_bg_sink_mode = str(ctx_st["unindexed_guide_bg_sink_mode"])
        gene_isoform_ratios = ctx_st["gene_isoform_ratios"]
        utr_isoform_profiles = ctx_st.get("utr_isoform_profiles_with_step2_seqs") or ctx_st["utr_isoform_profiles"]
        site_isoform_ratios = ctx_st["site_isoform_ratios"]
        site_affinity_overrides = ctx_st["site_affinity_overrides"]
        rank_coupling_beta = float(ctx_st["rank_coupling_beta"])
        repression_strength = float(ctx_st["repression_strength"])
        active_fraction = float(ctx_st["active_mirna_fraction"])
        seed = int(ctx_st["seed"])

        base_n_mrna = int(eff_cfg_stoich["maxMrnaMolecules"])
        base_n_mirna = int(eff_cfg_stoich["maxMirnaMolecules"])
        explicit_fixed_ratio = _ec.parse_stoichiometry_ratio(payload.get("fixedRatio"))
        fixed_ratio = explicit_fixed_ratio if explicit_fixed_ratio is not None else (base_n_mirna / max(1, base_n_mrna))

        raw_res_list = payload.get("resolutionMrnaMolecules")
        if isinstance(raw_res_list, list) and raw_res_list:
            conv_mrna_grid = [max(1000, min(_ec.MAX_MRNA_MOLECULES, int(x))) for x in raw_res_list]
        else:
            min_mrna_for_floor = max(1000, int(math.ceil(100.0 / max(1e-9, fixed_ratio))))
            max_mrna_for_ceil = min(
                _ec.MAX_MRNA_MOLECULES,
                max(min_mrna_for_floor, int(math.floor(_ec.MAX_MIRNA_MOLECULES / max(1e-9, fixed_ratio)))),
            )
            ref_res = min(
                max_mrna_for_ceil,
                max(min_mrna_for_floor * 2, 4_000, base_n_mrna if base_n_mrna <= 50_000 else 10_000),
            )
            conv_mrna_grid = sorted(
                {
                    max(min_mrna_for_floor, ref_res // 2),
                    ref_res,
                    min(max_mrna_for_ceil, ref_res * 2),
                }
            )

        raw_ratios = payload.get("stoichiometryRatios")
        if isinstance(raw_ratios, list) and raw_ratios:
            ratio_grid = [float(_ec.parse_stoichiometry_ratio(x) or 0.048) for x in raw_ratios]
        else:
            ratio_grid = [0.024, 0.048, 0.10, 0.20]

        min_ratio_in_grid = min(ratio_grid) if ratio_grid else fixed_ratio
        default_eval_mrna = max(
            conv_mrna_grid[len(conv_mrna_grid) // 2],
            min(40_000, int(math.ceil(100.0 / max(1e-9, min_ratio_in_grid)))),
        )
        eval_mrna_res = int(payload.get("evalMrnaMolecules") or default_eval_mrna)
        eval_mrna_res = max(1000, min(_ec.MAX_MRNA_MOLECULES, eval_mrna_res))

        excluded_conv_resolutions: list[dict[str, Any]] = []
        valid_conv_pairs: list[tuple[int, int]] = []
        for n_mrna in conv_mrna_grid:
            exact_mirna = n_mrna * fixed_ratio
            rounded_mirna = int(round(exact_mirna))
            realized_unclamped = rounded_mirna / max(1, n_mrna)
            rel_err = abs(realized_unclamped - fixed_ratio) / max(1e-12, fixed_ratio)
            if (
                exact_mirna < 100.0 - 1e-9
                or rounded_mirna < 100
                or exact_mirna > _ec.MAX_MIRNA_MOLECULES + 1e-9
                or rounded_mirna > _ec.MAX_MIRNA_MOLECULES
                or rel_err > 0.015
            ):
                clamped_m = max(100, min(_ec.MAX_MIRNA_MOLECULES, rounded_mirna))
                reason_code = (
                    "below_min_mirna_molecule_floor"
                    if rounded_mirna < 100 or exact_mirna < 100.0 - 1e-9
                    else (
                        "above_max_mirna_molecule_ceiling"
                        if rounded_mirna > _ec.MAX_MIRNA_MOLECULES or exact_mirna > _ec.MAX_MIRNA_MOLECULES + 1e-9
                        else "discretization_ratio_deviation"
                    )
                )
                excluded_conv_resolutions.append(
                    {
                        "mrnaMolecules": n_mrna,
                        "requestedFixedRatio": round(fixed_ratio, 6),
                        "idealMirnaMolecules": round(exact_mirna, 3),
                        "clampedMirnaMolecules": clamped_m,
                        "clampedRealizedRatio": round(clamped_m / max(1, n_mrna), 6),
                        "reason": reason_code,
                    }
                )
            else:
                valid_conv_pairs.append((rounded_mirna, n_mrna))

        raw_stage_override = str(payload.get("perturbationStage") or "").strip() or None
        plan = _ec.resolve_perturbation_plan_and_weights(
            conn,
            raw_mirna=raw_mirna,
            preset=preset,
            perturb_family=perturb_family,
            raw_locus_id=raw_locus_id,
            parsed_locus_share=parsed_locus_share,
            base_weights=base_weights,
            raw_base_weights=raw_base_weights,
            ago2_loading_mode=ago2_loading_mode,
            locus_share_mode=locus_share_mode,
            sister_arm_replicate_counts=payload.get("sisterArmReplicateCounts"),
            perturbation_stage_override=raw_stage_override,
        )
        canonical = str(plan["canonical"])
        families = list(plan["families"])
        family_members = list(plan["family_members"])
        perturb_family = bool(plan["perturb_family"])
        perturbed_members = list(plan["perturbed_members"])
        target_accessible_fractions: dict[str, float] | None = plan.get("target_accessible_fractions")
        per_arm_retention = plan["per_arm_retention"]
        deleted_loci_info = list(plan["deleted_loci_info"])
        variant_weights = dict(plan["variant_weights"])
        warnings: list[str] = list(plan["warnings"])
        post_ip_stoich = _ec.parse_post_perturbation_ago2_ip(
            conn,
            payload.get("postPerturbationAgo2Ip"),
            raw_measured_flag=_ec.parse_bool_flag(payload.get("measuredPostAgo2Ip"), default=False),
            baseline_input_type=str(state["inputType"]),
            base_weights=base_weights,
            perturbed_members=perturbed_members,
            canonical=canonical,
        )
        if post_ip_stoich["warnings"]:
            warnings.extend(post_ip_stoich["warnings"])
        if post_ip_stoich["measured"] and post_ip_stoich["override_weights"] is not None:
            variant_weights = dict(post_ip_stoich["override_weights"])

        gene_ranks = {g: idx + 1 for idx, g in enumerate(sorted(baseline_tpm, key=lambda k: (-baseline_tpm[k], k)))}
        direct_targets: set[str] = set()
        candidate_meta_by_gene: dict[str, dict[str, Any]] = {}
        for pm in perturbed_members:
            for cand in _ec.load_candidates(
                conn,
                pm,
                gene_ranks,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=utr_isoform_profiles,
                site_isoform_ratios=site_isoform_ratios,
                masked_site_keys=masked_site_keys,
                physical_site_affinity_overrides=site_affinity_overrides,
            ):
                direct_targets.add(cand.gene_symbol)
                if cand.gene_symbol not in candidate_meta_by_gene:
                    candidate_meta_by_gene[cand.gene_symbol] = {
                        "representative_transcript_id": cand.representative_transcript_id,
                        "site_type_summary": cand.site_type_summary,
                        "utr_span": cand.utr_span,
                        "mean_isoform_ratio": cand.mean_isoform_ratio,
                    }

        ordered_genes = sorted(baseline_tpm)
        eval_cache: dict[tuple[int, int], dict[str, Any]] = {}
        occ_obs_stoich_a = bool(eff_cfg_stoich.get("cellularOccupancyObserved", False))

        def _eval_pair(n_mirna: int, n_mrna: int) -> dict[str, Any]:
            cache_key = (n_mirna, n_mrna)
            if cache_key in eval_cache:
                return eval_cache[cache_key]
            sim_a = _ec.simulate_expression_profile(
                conn,
                profile_id=int(state["profileId"]),
                input_type=str(state["inputType"]),
                mirna_weights=base_weights,
                matching_mode=eff_mm_stoich,
                max_mirna_molecules=n_mirna,
                max_mrna_molecules=n_mrna,
                active_mirna_fraction=active_fraction,
                observed_cellular_occupancy_measured=occ_obs_stoich_a,
                repression_strength=repression_strength,
                repression_mode=repression_mode,
                rank_coupling_beta=rank_coupling_beta,
                ago2_pool_mode=ago2_pool_mode,
                seed=seed,
                baseline_tpm=baseline_tpm,
                raw_mirna_weights=raw_base_weights,
                continuous_survival_formula=continuous_survival_formula,
                coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
                is_baseline_state=True,
                close_site_interaction_mode=close_site_interaction_mode,
                steric_exclusion_gap_nt=steric_exclusion_gap_nt,
                unindexed_guide_background_sink=unindexed_guide_bg_sink,
                unindexed_guide_background_sink_mode=unindexed_guide_bg_sink_mode,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=utr_isoform_profiles,
                site_isoform_ratios=site_isoform_ratios,
                base_mirna_weight_sum=base_mirna_weight_sum,
                site_overlap_mode=site_overlap_mode,
                post_binding_efficacy_mode=post_binding_efficacy_mode,
                masked_target_mirnas=masked_target_mirnas,
                masked_site_keys=masked_site_keys,
                physical_site_affinity_overrides=site_affinity_overrides,
                apo_ago2_turnover_ratio=float(eff_cfg_stoich.get("apoAgo2TurnoverRatio", _ec.DEFAULT_APO_AGO2_TURNOVER_RATIO)),
                cds_decoy_demand_fraction=float(eff_cfg_stoich.get("cdsDecoyDemandFraction", 0.0)),
                nonconserved_seed_sponge_fraction=float(eff_cfg_stoich.get("nonconservedSeedSpongeFraction", 0.0)),
                cds_sponge_overlap_mode=str(eff_cfg_stoich.get("cdsSpongeOverlapMode") or "non_overlapping_r07"),
                local_accessibility_mode=str(eff_cfg_stoich.get("localAccessibilityMode") or "off"),
                tissue_code=str(state.get("tissue") or "") or None,
            )
            _da_rows, corr_r_local, data_a_local, _ = _ec.compute_correction_and_data_a(sim_a["expression_rows"])
            fix_b_stoich: dict[str, float] | None = None
            eff_act_stoich = active_fraction
            occ_obs_stoich_b = occ_obs_stoich_a
            if post_ip_stoich["measured"] and isinstance(post_ip_stoich.get("composition_by_mirna"), dict):
                pi_st: dict[str, float] = post_ip_stoich["composition_by_mirna"]
                obs_occ_st = post_ip_stoich.get("observed_cellular_occupancy")
                rho_loc = float(n_mirna) / max(1.0, float(n_mrna))
                ld_a_st = float(sim_a["matching_diagnostics"].get("loadedAgo2PerMrna", 0.0))
                base_occ_st = (ld_a_st / rho_loc) if (eff_mm_stoich in _ec.CONTINUOUS_MATCHING_MODES and rho_loc > 0.0) else active_fraction
                eff_act_stoich = float(obs_occ_st) if obs_occ_st is not None else base_occ_st
                occ_obs_stoich_b = bool(obs_occ_st is not None or occ_obs_stoich_a)
                if eff_mm_stoich in _ec.CONTINUOUS_MATCHING_MODES:
                    fix_b_stoich = {m_k: rho_loc * eff_act_stoich * float(pi_st.get(m_k, 0.0)) for m_k in sorted(set(variant_weights) | set(pi_st))}
            sim_b = _ec.simulate_expression_profile(
                conn,
                profile_id=int(state["profileId"]),
                input_type=str(state["inputType"]),
                mirna_weights=variant_weights,
                matching_mode=eff_mm_stoich,
                max_mirna_molecules=n_mirna,
                max_mrna_molecules=n_mrna,
                active_mirna_fraction=eff_act_stoich,
                observed_cellular_occupancy_measured=occ_obs_stoich_b,
                repression_strength=repression_strength,
                repression_mode=repression_mode,
                rank_coupling_beta=rank_coupling_beta,
                ago2_pool_mode=ago2_pool_mode,
                seed=seed,
                baseline_tpm=baseline_tpm,
                raw_mirna_weights=raw_base_weights,
                target_accessible_fractions=target_accessible_fractions,
                continuous_survival_formula=continuous_survival_formula,
                coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
                baseline_subpop_calibration_by_gene=sim_a.get("baseline_subpop_calibration_by_gene"),
                close_site_interaction_mode=close_site_interaction_mode,
                steric_exclusion_gap_nt=steric_exclusion_gap_nt,
                unindexed_guide_background_sink=unindexed_guide_bg_sink,
                unindexed_guide_background_sink_mode=unindexed_guide_bg_sink_mode,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=utr_isoform_profiles,
                site_isoform_ratios=site_isoform_ratios,
                base_mirna_weight_sum=base_mirna_weight_sum,
                site_overlap_mode=site_overlap_mode,
                fixed_loaded_risc_by_mirna=fix_b_stoich,
                post_binding_efficacy_mode=post_binding_efficacy_mode,
                masked_target_mirnas=masked_target_mirnas,
                masked_site_keys=masked_site_keys,
                physical_site_affinity_overrides=site_affinity_overrides,
                apo_ago2_turnover_ratio=float(eff_cfg_stoich.get("apoAgo2TurnoverRatio", _ec.DEFAULT_APO_AGO2_TURNOVER_RATIO)),
                cds_decoy_demand_fraction=float(eff_cfg_stoich.get("cdsDecoyDemandFraction", 0.0)),
                nonconserved_seed_sponge_fraction=float(eff_cfg_stoich.get("nonconservedSeedSpongeFraction", 0.0)),
                cds_sponge_overlap_mode=str(eff_cfg_stoich.get("cdsSpongeOverlapMode") or "non_overlapping_r07"),
                local_accessibility_mode=str(eff_cfg_stoich.get("localAccessibilityMode") or "off"),
                tissue_code=str(state.get("tissue") or "") or None,
            )
            stage1_rows_local, _s1_15, _s1_20, _ = _ec.apply_correction_for_data_b(
                sim_b["expression_rows"],
                corr_r_local,
                data_a_local,
                matched_data_a=sim_a["matched_counts_by_gene"],
                corrected_virtual_mrna_a=float(sim_a["summary"]["correctedVirtualMrnaMolecules"]),
                repression_data_a=sim_a["repression_sums_by_gene"],
            )
            rows_b, c15, c20, _, _, _ = _ec.enrich_perturbation_rows_and_recommendations(
                db_path,
                stage1_rows_local,
                baseline_tpm=baseline_tpm,
                data_a=data_a_local,
                correction_r=corr_r_local,
                matched_data_a=sim_a["matched_counts_by_gene"],
                direct_target_genes=direct_targets,
                direction_of_perturbation=direction,
                tf_cascade_eta=tf_cascade_eta,
                repression_strength=repression_strength,
                tf_control_mode=tf_cascade_control,
                repression_by_gene_mirna_a=sim_a["repression_by_gene_mirna"],
                repression_by_gene_mirna_b=sim_b["repression_by_gene_mirna"],
                bound_ago2_by_mirna_a=sim_a.get("bound_ago2_by_gene_mirna"),
                bound_ago2_by_mirna_b=sim_b.get("bound_ago2_by_gene_mirna"),
                counterfactual_sites_a=sim_a.get("counterfactual_gene_state") if eff_mm_stoich in _ec.CONTINUOUS_MATCHING_MODES else None,
                counterfactual_sites_b=sim_b.get("counterfactual_gene_state") if eff_mm_stoich in _ec.CONTINUOUS_MATCHING_MODES else None,
                utr_isoform_profiles=utr_isoform_profiles,
                baseline_subpop_calibration_by_gene=sim_a.get("baseline_subpop_calibration_by_gene"),
                continuous_survival_formula=continuous_survival_formula,
                site_overlap_mode=eff_ov_stoich,
                steric_exclusion_gap_nt=eff_steric_gap_stoich,
                close_site_interaction_mode=close_site_interaction_mode,
                perturbed_members_set=set(perturbed_members),
                sibling_family_set=set(family_members),
                candidate_meta_by_gene=candidate_meta_by_gene,
                conn=conn,
            )
            funnel_local, _layers_local = _ec.compute_prediction_funnel_and_layers(
                rows_b,
                direct_target_genes=direct_targets,
                repression_data_a=sim_a["repression_sums_by_gene"],
                repression_data_b=sim_b["repression_sums_by_gene"],
            )
            lfc_by_gene: dict[str, float] = {}
            for r in rows_b:
                gsym = str(r["Gene_Symbol"])
                rlfc = r["log2_fold_change"]
                lfc_by_gene[gsym] = float(rlfc) if isinstance(rlfc, (int, float)) and math.isfinite(float(rlfc)) else 0.0
            if direction == "up":
                ranked_cands = sorted(ordered_genes, key=lambda g: (lfc_by_gene.get(g, 0.0), g))
            else:
                ranked_cands = sorted(ordered_genes, key=lambda g: (-lfc_by_gene.get(g, 0.0), g))
            changed_any = [g for g in ranked_cands if abs(lfc_by_gene.get(g, 0.0)) > 1e-9]
            top20 = changed_any[:20]
            direct_lfcs = [lfc_by_gene[g] for g in sorted(direct_targets) if g in lfc_by_gene]
            med_direct_lfc = _ec._median_float(direct_lfcs) if direct_lfcs else 0.0
            p90_abs_direct = (
                sorted(abs(x) for x in direct_lfcs)[min(len(direct_lfcs) - 1, int(0.9 * len(direct_lfcs)))]
                if direct_lfcs
                else 0.0
            )
            out_obj = {
                "n_mirna": n_mirna,
                "n_mrna": n_mrna,
                "ratio": round(n_mirna / max(1, n_mrna), 6),
                "changedAnyCount": len(changed_any),
                "changed1_5x": len(c15),
                "changed2_0x": len(c20),
                "down1_5x": sum(1 for r in c15 if r["direction"] == "down"),
                "up1_5x": sum(1 for r in c15 if r["direction"] == "up"),
                "medianDirectLog2FC": round(med_direct_lfc, 4),
                "p90DirectAbsLog2FC": round(p90_abs_direct, 4),
                "predictionFunnel": funnel_local,
                "lfc_vec": [lfc_by_gene.get(g, 0.0) for g in ordered_genes],
                "lfc_by_gene": lfc_by_gene,
                "top20": top20,
            }
            eval_cache[cache_key] = out_obj
            return out_obj

        conv_runs = [_eval_pair(n_mirna, n_mrna) for n_mirna, n_mrna in valid_conv_pairs]

        ratio_runs = []
        for r_val in ratio_grid:
            rounded_r_m = int(round(eval_mrna_res * r_val))
            n_mirna = max(100, min(_ec.MAX_MIRNA_MOLECULES, rounded_r_m))
            run_r = dict(_eval_pair(n_mirna, eval_mrna_res))
            run_r["requestedRatio"] = round(r_val, 6)
            run_r["ratioClampedByBounds"] = bool(rounded_r_m < 100 or rounded_r_m > _ec.MAX_MIRNA_MOLECULES)
            ratio_runs.append(run_r)

        if explicit_fixed_ratio is None and eval_mrna_res == base_n_mrna:
            eval_fixed_mirna = base_n_mirna
        else:
            eval_fixed_mirna = max(100, min(_ec.MAX_MIRNA_MOLECULES, int(round(eval_mrna_res * fixed_ratio))))
        eval_condition_run = _eval_pair(eval_fixed_mirna, eval_mrna_res)

    if excluded_conv_resolutions:
        excl_desc = ", ".join(
            f"{item['mrnaMolecules']}分子 (実現量比 {item['clampedRealizedRatio']})"
            for item in excluded_conv_resolutions
        )
        warnings.append(
            f"固定量比収束評価の除外条件: mRNA分子数 [{excl_desc}] では miRNA分子数の下限(100分子)・上限または丸め誤差により"
            f"指定固定量比 ρ={fixed_ratio:.6g} を維持できないため、固定比率収束テーブルから除外しました。"
        )

    def _compare_pair_metrics(
        run: dict[str, Any],
        ref_run: dict[str, Any],
    ) -> tuple[int | None, float | None, str, float | None, str]:
        sp_raw = _spearman_corr_pure(run["lfc_vec"], ref_run["lfc_vec"])
        sp_val = round(sp_raw, 4) if sp_raw is not None else None
        sp_status = "ok" if sp_raw is not None else "算出不能"
        if int(run["changedAnyCount"]) == 0 or int(ref_run["changedAnyCount"]) == 0:
            return None, None, "評価対象なし", sp_val, sp_status
        set_a = set(run["top20"])
        set_b = set(ref_run["top20"])
        overlap = len(set_a & set_b)
        union = max(1, len(set_a | set_b))
        return overlap, round(overlap / union, 4), "ok", sp_val, sp_status

    convergence_table: list[dict[str, Any]] = []
    if conv_runs:
        ref_conv = conv_runs[-1]
        for run in conv_runs:
            overlap, jaccard, top20_status, sp_val, sp_status = _compare_pair_metrics(run, ref_conv)
            convergence_table.append(
                {
                    "sweepType": "fixed_ratio_convergence",
                    "mirnaMolecules": run["n_mirna"],
                    "mrnaMolecules": run["n_mrna"],
                    "stoichiometryRatio": run["ratio"],
                    "changedAnyCount": run["changedAnyCount"],
                    "changed1_5x": run["changed1_5x"],
                    "changed2_0x": run["changed2_0x"],
                    "down1_5x": run["down1_5x"],
                    "up1_5x": run["up1_5x"],
                    "top20OverlapWithMaxRes": overlap,
                    "top20Jaccard": jaccard,
                    "top20Status": top20_status,
                    "spearmanRankCorr": sp_val,
                    "spearmanStatus": sp_status,
                    "medianDirectLog2FC": run["medianDirectLog2FC"],
                    "p90DirectAbsLog2FC": run["p90DirectAbsLog2FC"],
                    "predictionFunnel": run["predictionFunnel"],
                }
            )

    if not conv_runs:
        convergence_status = "no_valid_fixed_ratio_resolutions"
    elif all(int(r["changedAnyCount"]) == 0 for r in conv_runs):
        convergence_status = "indeterminate_no_changed_genes"
        warnings.append(
            "収束指標注記: 実効摂動による変動遺伝子が0件（全遺伝子無変動・同順位）のため、"
            "Spearman順位相関は「算出不能」、上位変動集合一致度は「評価対象なし」としました。"
        )
    elif len(conv_runs) == 1:
        convergence_status = "single_valid_resolution"
    else:
        convergence_status = "evaluated"

    # Deduplicate ratio_runs by distinct realized (n_mirna, n_mrna) so clamped identical ratios are counted once
    unique_realized_runs: list[dict[str, Any]] = []
    seen_realized_keys: dict[tuple[int, int], int] = {}
    for run in ratio_runs:
        rkey = (int(run["n_mirna"]), int(run["n_mrna"]))
        if rkey not in seen_realized_keys:
            seen_realized_keys[rkey] = len(unique_realized_runs)
            u_run = dict(run)
            u_run["mergedRequestedRatios"] = [run["requestedRatio"]]
            unique_realized_runs.append(u_run)
            run["duplicateRealizedRatio"] = False
        else:
            unique_realized_runs[seen_realized_keys[rkey]]["mergedRequestedRatios"].append(run["requestedRatio"])
            run["duplicateRealizedRatio"] = True

    distinct_realized_count = len(unique_realized_runs)
    ref_ratio = unique_realized_runs[distinct_realized_count // 2]
    sensitivity_table: list[dict[str, Any]] = []
    for run in ratio_runs:
        overlap, jaccard, top20_status, sp_val, sp_status = _compare_pair_metrics(run, ref_ratio)
        sensitivity_table.append(
            {
                "sweepType": "fixed_resolution_ratio_sensitivity",
                "mirnaMolecules": run["n_mirna"],
                "mrnaMolecules": run["n_mrna"],
                "requestedStoichiometryRatio": run["requestedRatio"],
                "stoichiometryRatio": run["ratio"],
                "ratioClampedByBounds": run["ratioClampedByBounds"],
                "duplicateRealizedRatio": run["duplicateRealizedRatio"],
                "changedAnyCount": run["changedAnyCount"],
                "changed1_5x": run["changed1_5x"],
                "changed2_0x": run["changed2_0x"],
                "down1_5x": run["down1_5x"],
                "up1_5x": run["up1_5x"],
                "top20OverlapWithMidRatio": overlap,
                "top20Jaccard": jaccard,
                "top20Status": top20_status,
                "spearmanRankCorr": sp_val,
                "spearmanStatus": sp_status,
                "medianDirectLog2FC": run["medianDirectLog2FC"],
                "p90DirectAbsLog2FC": run["p90DirectAbsLog2FC"],
                "predictionFunnel": run["predictionFunnel"],
            }
        )

    robust_targets: list[dict[str, Any]] = []
    if distinct_realized_count < 2:
        robustness_status = "indeterminate_fewer_than_two_distinct_realized_ratios"
        only_ratio = unique_realized_runs[0]["ratio"] if unique_realized_runs else fixed_ratio
        warnings.append(
            f"量比頑健性の判定不能注記 [indeterminate_fewer_than_two_distinct_realized_ratios]: "
            f"指定された {len(ratio_runs)} 個の分子数比は mRNA={eval_mrna_res}分子における miRNA分子数の上下限 (100〜{_ec.MAX_MIRNA_MOLECULES}) により、"
            f"すべて同一の実現量比 ({only_ratio}) に丸められました（独立な実現量比数 = {distinct_realized_count} < 2）。"
            "異なる複数量比での頑健性は判定不能です。"
        )
    elif all(int(u["changedAnyCount"]) == 0 for u in unique_realized_runs):
        robustness_status = "indeterminate_no_changed_genes"
    else:
        robustness_status = "evaluated"
        if distinct_realized_count < len(ratio_runs):
            warnings.append(
                f"実現量比の重複排除注記: 指定された {len(ratio_runs)} 条件のうち一部が分子数上下限により同一の実現量比となったため、"
                f"重複排除後の独立な実現量比 {distinct_realized_count} 条件 ({', '.join(str(u['ratio']) for u in unique_realized_runs)}) で頑健性を集計しました。"
            )
        min_support = max(2, int(math.ceil(0.75 * distinct_realized_count)))
        top_pos: Counter[str] = Counter()
        top_neg: Counter[str] = Counter()
        for u_run in unique_realized_runs:
            for g in u_run["top20"]:
                lval = float(u_run["lfc_by_gene"].get(g, 0.0))
                if lval > 1e-6:
                    top_pos[g] += 1
                elif lval < -1e-6:
                    top_neg[g] += 1
        cand_genes = sorted(set(top_pos) | set(top_neg))
        scored_robust: list[tuple[int, str, list[float]]] = []
        for g in cand_genes:
            lfcs_unique = [float(u_run["lfc_by_gene"].get(g, 0.0)) for u_run in unique_realized_runs]
            has_pos = any(v > 1e-6 for v in lfcs_unique)
            has_neg = any(v < -1e-6 for v in lfcs_unique)
            if has_pos and has_neg:
                continue
            dom_cnt = max(top_pos.get(g, 0), top_neg.get(g, 0))
            if dom_cnt < min_support:
                continue
            scored_robust.append((dom_cnt, g, lfcs_unique))
        scored_robust.sort(key=lambda item: (-item[0], item[1]))
        for dom_cnt, g, lfcs_unique in scored_robust:
            robust_targets.append(
                {
                    "Gene_Symbol": g,
                    "isDirectTarget": g in direct_targets,
                    "ratiosInTop20": dom_cnt,
                    "testedRatios": distinct_realized_count,
                    "distinctRealizedRatios": distinct_realized_count,
                    "requestedRatioCount": len(ratio_runs),
                    "directionConsistent": True,
                    "supportFraction": round(dom_cnt / max(1, distinct_realized_count), 3),
                    "minLog2FC": round(min(lfcs_unique), 4),
                    "maxLog2FC": round(max(lfcs_unique), 4),
                    "medianLog2FC": round(_ec._median_float(lfcs_unique), 4),
                }
            )

    csv_rows = [
        {
            "sweepType": r["sweepType"],
            "mirnaMolecules": r["mirnaMolecules"],
            "mrnaMolecules": r["mrnaMolecules"],
            "stoichiometryRatio": r["stoichiometryRatio"],
            "changed1_5x": r["changed1_5x"],
            "changed2_0x": r["changed2_0x"],
            "down1_5x": r["down1_5x"],
            "up1_5x": r["up1_5x"],
            "top20OverlapWithMaxRes": r["top20OverlapWithMaxRes"],
            "top20Jaccard": r["top20Jaccard"],
            "top20Status": r["top20Status"],
            "spearmanRankCorr": r["spearmanRankCorr"],
            "spearmanStatus": r["spearmanStatus"],
            "medianDirectLog2FC": r["medianDirectLog2FC"],
            "p90DirectAbsLog2FC": r["p90DirectAbsLog2FC"],
            "effective_model_config_hash": eff_hash_stoich,
        }
        for r in convergence_table
    ] + [
        {
            "sweepType": r["sweepType"],
            "mirnaMolecules": r["mirnaMolecules"],
            "mrnaMolecules": r["mrnaMolecules"],
            "stoichiometryRatio": r["stoichiometryRatio"],
            "changed1_5x": r["changed1_5x"],
            "changed2_0x": r["changed2_0x"],
            "down1_5x": r["down1_5x"],
            "up1_5x": r["up1_5x"],
            "top20OverlapWithMaxRes": r["top20OverlapWithMidRatio"],
            "top20Jaccard": r["top20Jaccard"],
            "top20Status": r["top20Status"],
            "spearmanRankCorr": r["spearmanRankCorr"],
            "spearmanStatus": r["spearmanStatus"],
            "medianDirectLog2FC": r["medianDirectLog2FC"],
            "p90DirectAbsLog2FC": r["p90DirectAbsLog2FC"],
            "effective_model_config_hash": eff_hash_stoich,
        }
        for r in sensitivity_table
    ]
    locus_slug = ""
    if deleted_loci_info:
        locus_slug = "_" + "_".join(_ec.safe_slug(str(d["locusId"])) for d in deleted_loci_info[:2])
    filename = f"stoichiometry_sensitivity_{_ec.safe_slug(canonical)}{locus_slug}_{preset_code}_{option_run_id}.csv"
    provenance_obj, prov_filename = _ec.build_option_provenance(
        db_path,
        results_root,
        state,
        "stoichiometry_sensitivity",
        option_run_id,
        {
            "mirna": canonical,
            "effect": preset_code,
            "validationMaturityTier": "sensitivity_diagnostic",
            "perturbFamily": perturb_family,
            "locusId": raw_locus_id,
            "locusShare": parsed_locus_share,
            "deletedLoci": deleted_loci_info,
            "perArmRetention": per_arm_retention,
            "tfCascadeMode": tf_cascade_mode,
            "tfCascadeEta": round(tf_cascade_eta, 4),
            "tfCascadeControl": tf_cascade_control,
            "fixedRatio": fixed_ratio,
            "convMrnaGrid": conv_mrna_grid,
            "excludedFixedRatioResolutions": excluded_conv_resolutions,
            "evalMrnaMolecules": eval_mrna_res,
            "stoichiometryRatios": ratio_grid,
            "distinctRealizedRatios": [u["ratio"] for u in unique_realized_runs],
            "distinctRealizedRatioCount": distinct_realized_count,
            "robustnessStatus": robustness_status,
            "effectiveModelConfigHash": eff_hash_stoich,
            "savedBaselineModelConfigHash": saved_hash_stoich,
            "baselineRecomputedForModelOverride": needs_recomp_stoich,
            "overriddenModelConfigFields": overridden_fields_stoich,
        },
        db_content_hash=pinned_db_hash,
        executed_effective_config_hash=eff_hash_stoich,
        validation_maturity_tier="sensitivity_diagnostic",
        overridden_config_fields=overridden_fields_stoich,
    )
    _ec.write_csv(
        results_root / job_id / filename,
        [
            "sweepType",
            "mirnaMolecules",
            "mrnaMolecules",
            "stoichiometryRatio",
            "changed1_5x",
            "changed2_0x",
            "down1_5x",
            "up1_5x",
            "top20OverlapWithMaxRes",
            "top20Jaccard",
            "top20Status",
            "spearmanRankCorr",
            "spearmanStatus",
            "medianDirectLog2FC",
            "p90DirectAbsLog2FC",
            "effective_model_config_hash",
        ],
        csv_rows,
    )
    return {
        "jobId": job_id,
        "optionRunId": option_run_id,
        "status": "completed",
        "option": "stoichiometry_sensitivity",
        "validationMaturityTier": "mechanistic_post_hoc",
        "effectiveModelConfigHash": eff_hash_stoich,
        "executedEffectiveModelConfigHash": eff_hash_stoich,
        "savedBaselineModelConfigHash": saved_hash_stoich,
        "baselineRecomputedForModelOverride": needs_recomp_stoich,
        "overriddenModelConfigFields": overridden_fields_stoich,
        "mirna": canonical,
        "effect": preset_code,
        "perturbFamily": perturb_family,
        "locusId": raw_locus_id,
        "deletedLoci": deleted_loci_info,
        "perArmRetention": per_arm_retention,
        "perturbedMirnas": perturbed_members,
        "targetFamilies": families,
        "tfCascadeMode": tf_cascade_mode,
        "tfCascadeEta": round(tf_cascade_eta, 4),
        "tfCascadeControl": tf_cascade_control,
        "fixedRatio": round(fixed_ratio, 6),
        "evalMrnaMolecules": eval_mrna_res,
        "evalMirnaMoleculesAtFixedRatio": eval_fixed_mirna,
        "requestedRatioCount": len(ratio_grid),
        "distinctRealizedRatioCount": distinct_realized_count,
        "distinctRealizedRatios": [u["ratio"] for u in unique_realized_runs],
        "robustnessStatus": robustness_status,
        "convergenceStatus": convergence_status,
        "excludedFixedRatioResolutions": excluded_conv_resolutions,
        "fixedRatioConvergence": convergence_table,
        "stoichiometryRatioSweep": sensitivity_table,
        "stoichiometryRobustTargets": robust_targets[:25],
        "evalConditionGeneLog2FC": {
            g: round(val, 8) for g, val in eval_condition_run["lfc_by_gene"].items()
        },
        "effectSizeRange": {
            "minChanged1_5xAcrossRatios": min((r["changed1_5x"] for r in sensitivity_table), default=0),
            "maxChanged1_5xAcrossRatios": max((r["changed1_5x"] for r in sensitivity_table), default=0),
            "minMedianDirectLog2FC": min((r["medianDirectLog2FC"] for r in sensitivity_table), default=0.0),
            "maxMedianDirectLog2FC": max((r["medianDirectLog2FC"] for r in sensitivity_table), default=0.0),
        },
        "warnings": warnings,
        "provenance": provenance_obj,
        "file": f"/api/results/{job_id}/{filename}",
        "provenanceFile": f"/api/results/{job_id}/{prov_filename}",
    }


def compute_tie_aware_roc_auc(scores: Sequence[float], labels: Sequence[int]) -> float | None:
    """Exact tie-aware Mann–Whitney U / trapezoidal ROC-AUC in [0, 1], or None if degenerate."""
    n = len(scores)
    if n == 0 or len(labels) != n:
        return None
    n_pos = sum(1 for y in labels if int(y) == 1)
    n_neg = n - n_pos
    if n_pos == 0 or n_neg == 0:
        return None
    pairs = sorted(((float(s), 1 if int(y) == 1 else 0) for s, y in zip(scores, labels)), key=lambda x: x[0])
    rank_sum_pos = 0.0
    idx = 0
    while idx < n:
        j = idx
        pos_in_tie = 0
        while j < n and pairs[j][0] == pairs[idx][0]:
            pos_in_tie += pairs[j][1]
            j += 1
        avg_rank = 0.5 * ((idx + 1) + j)
        rank_sum_pos += pos_in_tie * avg_rank
        idx = j
    u_stat = rank_sum_pos - (n_pos * (n_pos + 1)) / 2.0
    return u_stat / (n_pos * n_neg)


def compute_standard_average_precision(scores: Sequence[float], labels: Sequence[int]) -> float | None:
    """
    Standard threshold-grouped Average Precision (identical to scikit-learn average_precision_score):
      AP = sum_{g=1..G} (R_g - R_{g-1}) * P_g
         = (1 / N_pos) * sum_{g=1..G} tp_g * (TP_g / N_g),
    where tied scores are collapsed into a single threshold group g before computing P_g and R_g.
    Guaranteed in (0, 1] for all N_pos >= 1, invariant to input order of tied items, and None when N_pos == 0.
    """
    n = len(scores)
    if n == 0 or len(labels) != n:
        return None
    n_pos = sum(1 for y in labels if int(y) == 1)
    if n_pos == 0:
        return None
    pairs = sorted(((float(s), 1 if int(y) == 1 else 0) for s, y in zip(scores, labels)), key=lambda x: -x[0])
    cum_n = 0
    cum_tp = 0
    ap_num = 0.0
    idx = 0
    while idx < n:
        j = idx
        tp_g = 0
        while j < n and pairs[j][0] == pairs[idx][0]:
            tp_g += pairs[j][1]
            j += 1
        c_g = j - idx
        cum_n += c_g
        cum_tp += tp_g
        if tp_g > 0:
            ap_num += tp_g * (cum_tp / cum_n)
        idx = j
    return ap_num / n_pos


def compute_tie_aware_topk_metrics(
    scores: Sequence[float],
    labels: Sequence[int],
    k: int = 50,
) -> dict[str, float | int | None]:
    """
    Order-invariant, tie-aware Top-K Precision@K and Recall@K using exact hypergeometric expectation
    across any tied score group straddling rank K_eff = min(K, N), regardless of whether the tied score
    is zero or non-zero. Returns recall_at_k=None when N_pos == 0.
    """
    n = len(scores)
    if n == 0 or len(labels) != n or k <= 0:
        return {"n_eval": n, "n_pos": 0, "k_eff": 0, "expected_tp_at_k": 0.0, "precision_at_k": None, "recall_at_k": None}
    n_pos = sum(1 for y in labels if int(y) == 1)
    k_eff = min(int(k), n)
    pairs = sorted(((float(s), 1 if int(y) == 1 else 0) for s, y in zip(scores, labels)), key=lambda x: -x[0])
    cum_n = 0
    expected_tp = 0.0
    idx = 0
    while idx < n and cum_n < k_eff:
        j = idx
        tp_g = 0
        while j < n and pairs[j][0] == pairs[idx][0]:
            tp_g += pairs[j][1]
            j += 1
        c_g = j - idx
        if cum_n + c_g <= k_eff:
            expected_tp += float(tp_g)
            cum_n += c_g
        else:
            rem = k_eff - cum_n
            expected_tp += rem * (tp_g / c_g)
            cum_n = k_eff
            break
        idx = j
    prec = expected_tp / k_eff
    rec = (expected_tp / n_pos) if n_pos > 0 else None
    return {
        "n_eval": n,
        "n_pos": n_pos,
        "k_eff": k_eff,
        "expected_tp_at_k": expected_tp,
        "precision_at_k": prec,
        "recall_at_k": rec,
    }
