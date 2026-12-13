"""3'UTR isoform profiles, site-level coordinate/affinity overrides, and guide-specific MRE candidate scanning."""
from __future__ import annotations

from collections import Counter, OrderedDict, defaultdict
import contextlib
import copy
import csv
import functools
import gzip
import hashlib
import io
import itertools
import json
import math
import os
from pathlib import Path
import random
import re
import shutil
import sqlite3
import struct
import sys
import tempfile
import threading
import time
from typing import Any
import uuid

from mirage_core._runtime import engine_proxy as _ec
from mirage_core.biophysics import (
    CALIBRATED_DEGRADATION_GAIN,
    CALIBRATED_FREE_AGO2_ACTIVITY_SCALE,
    CALIBRATED_INDIRECT_GAIN,
    COOPERATIVE_CLOSE_SITE_MODES,
    COOP_CATALYTIC_BURST_BOLTZMANN,
    COOP_CATALYTIC_BURST_PROXIMATE,
    DEFAULT_AGO2_FOOTPRINT_NT,
    DEFAULT_CDS_DECOY_DEMAND_FRACTION,
    DEFAULT_COOP_STERIC_CLASH_NT,
    compile_batched_coop_newton_plan,
    compile_transfer_matrix_topology,
    cooperative_boltzmann_factor,
    eval_batched_coop_newton_step,
    eval_cooperative_transfer_matrix,
    eval_cooperative_transfer_matrix_with_adjacent_pairs,
    eval_subpop_all_marginal_ba_ratios,
    exact_adjacent_pair_cooccupancy_from_marginals,
    resolve_effective_steric_clash_gap_nt,
    resolve_interaction_horizon_nt,
    update_batched_coop_newton_plan_masses,
)
from mirage_core.types_and_constants import (
    AGO2_5P_NT_AFFINITY,
    DEFAULT_ACTIVE_MIRNA_FRACTION,
    DEFAULT_AGO2_IP_REPLICATE_AGGREGATION_MODE,
    DEFAULT_AGO2_LOADING_MODE,
    DEFAULT_AGO2_POOL_MODE,
    DEFAULT_AMPLITUDE_CALIBRATION_MODE,
    DEFAULT_APO_AGO2_TURNOVER_RATIO,
    DEFAULT_BACKGROUND_SINK_MODE,
    DEFAULT_CLOSE_SITE_INTERACTION_MODE,
    DEFAULT_CONTINUOUS_SURVIVAL_FORMULA,
    DEFAULT_COUNTERFACTUAL_EQUILIBRIUM_MODE,
    DEFAULT_COUPLED_KINETIC_CALIBRATION_MODE,
    DEFAULT_MAX_MIRNA_MOLECULES,
    DEFAULT_MAX_MRNA_MOLECULES,
    DEFAULT_POST_BINDING_EFFICACY_MODE,
    DEFAULT_RANK_COUPLING_BETA,
    DEFAULT_REPRESSION_MODE,
    DEFAULT_REPRESSION_STRENGTH,
    DEFAULT_STOICHIOMETRY_RATIO,
    DEFAULT_TF_CASCADE_MODE,
    DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY,
    HUMAN_TF_REGULATORS,
    MAX_EXACT_ISOFORM_LFP_AMBIGUOUS_SITES,
    POST_TRANSCRIPTIONAL_AND_CELL_CYCLE_COFACTORS,
)

__all__ = [
    'SiteAffinityOverrideKey',
    'VALID_SITE_COORDINATE_SYSTEMS',
    '_auto_scan_utr_profiles_for_guide',
    '_compute_utr_profile_site_retention',
    '_format_canonical_site_override_key',
    '_isoform_entry_retains_site',
    '_json_loads_reject_duplicate_keys',
    '_lookup_site_affinity_override',
    '_lookup_site_isoform_override',
    '_normalize_site_coordinate_system',
    '_normalize_site_override_owner',
    '_normalize_site_override_tx_selector',
    '_serialize_site_affinity_overrides',
    'determine_utr_usage_mode',
    'evaluate_family_gene_with_site_usage',
    'load_candidates',
    'parse_site_affinity_overrides',
    'parse_site_isoform_ratios',
    'parse_utr_isoform_profiles',
    'resolve_site_availability_for_gene',
    'validate_site_affinity_overrides_against_utr_profiles',
]

def parse_utr_isoform_profiles(raw_profiles: Any, *, allow_share_map_entries: bool = False) -> dict[str, list[dict[str, Any]]] | None:
    """Parse per-gene 3'UTR transcript length, isoform type (tandem_apa vs ale), and expression share profiles.

    Accepts:
      - JSON/dict: {"GENE": [{"transcriptId": "ENST...", "utrLengthNt": 650, "expressionShare": 0.85, "isoformType": "tandem_apa"}, ...]}
      - JSON string or CSV/TSV text: Gene_Symbol,Transcript_ID,UTR_Length_nt,Expression_Share[,Isoform_Type]
    If 'tpm' is supplied (or shares sum > 1.0001), normalizes shares across the gene's listed transcripts.
    """
    if raw_profiles is None:
        return None
    if isinstance(raw_profiles, str):
        s_clean = raw_profiles.strip()
        if not s_clean:
            return None
        if s_clean.startswith("{"):
            try:
                raw_profiles = json.loads(s_clean)
            except json.JSONDecodeError as exc:
                raise ValueError("Invalid JSON in utrIsoformProfiles.") from exc
        else:
            grouped: dict[str, list[dict[str, Any]]] = {}
            dialect = _ec.sniff_dialect(s_clean)
            rows_csv = [r for r in csv.reader(io.StringIO(s_clean), dialect) if any(c.strip() for c in r)]
            start_i = 1 if rows_csv and _ec.parse_float(rows_csv[0][2] if len(rows_csv[0]) > 2 else "") is None else 0
            for r_idx, row in enumerate(rows_csv[start_i:], start=start_i + 1):
                if len(row) < 4:
                    raise ValueError(
                        f"utrIsoformProfiles table line {r_idx} requires at least 4 columns: Gene, Transcript_ID, UTR_Length_nt, Share."
                    )
                gnorm = _ec.normalize_gene_symbol(row[0])
                if not gnorm:
                    continue
                tx_id = row[1].strip() or f"iso_{r_idx}"
                len_v = _ec.parse_float(row[2])
                sh_v = _ec.parse_float(row[3])
                if len_v is None or sh_v is None:
                    raise ValueError(f"Invalid numeric UTR length or share on line {r_idx} of utrIsoformProfiles.")
                iso_type = row[4].strip().lower() if len(row) >= 5 and row[4].strip() else "tandem_apa"
                grouped.setdefault(gnorm, []).append(
                    {
                        "transcriptId": tx_id,
                        "utrLengthNt": int(round(len_v)),
                        "expressionShare": sh_v,
                        "isoformType": iso_type,
                    }
                )
            raw_profiles = grouped

    if not isinstance(raw_profiles, dict):
        raise ValueError("utrIsoformProfiles must be an object or CSV/TSV table mapping Gene_Symbol to isoform lists.")
    parsed: dict[str, list[dict[str, Any]]] = {}
    for gk, raw_list in raw_profiles.items():
        gnorm = _ec.normalize_gene_symbol(str(gk))
        if not gnorm:
            continue
        if isinstance(raw_list, dict) and raw_list:
            # Support direct `{transcriptId: share}` witness maps (e.g., `unknownGeneIsoformShares`)
            raw_list = [
                {
                    "transcriptId": str(tx_k).strip(),
                    "utrLengthNt": 0,
                    "expressionShare": float(sh_val),
                    "isoformType": "ale",
                    "shareMapOnly": True,
                }
                for tx_k, sh_val in raw_list.items()
                if str(tx_k).strip()
            ]
        if not isinstance(raw_list, list) or not raw_list:
            raise ValueError(f"utrIsoformProfiles[{gk!r}] must be a non-empty list of transcript isoform entries.")
        entries: list[dict[str, Any]] = []
        used_tpm = False
        for idx, item in enumerate(raw_list):
            if not isinstance(item, dict):
                raise ValueError(f"utrIsoformProfiles[{gk!r}][{idx}] must be an object.")
            tx_id = str(item.get("transcriptId") or item.get("transcript_id") or f"iso_{idx + 1}").strip()
            if "siteCoordinates" in item and item.get("siteCoordinates") is not None:
                raw_coords = item.get("siteCoordinates")
            elif "retainedSites" in item and item.get("retainedSites") is not None:
                raw_coords = item.get("retainedSites")
            else:
                raw_coords = None
            if isinstance(raw_coords, (list, tuple, set)):
                coords_list: list[str] | None = []
                for c in raw_coords:
                    if isinstance(c, (list, tuple)) and len(c) == 2:
                        coords_list.append(f"{int(c[0])}-{int(c[1])}")
                    elif str(c).strip():
                        coords_list.append(str(c).strip())
            else:
                coords_list = None
            raw_type_probe = str(item.get("isoformType") or item.get("utrType") or "").strip().lower()
            is_ale_or_share_map = bool(
                allow_share_map_entries
                or item.get("shareMapOnly")
                or item.get("sequenceClassId")
                or item.get("sequence")
                or item.get("alternativeLastExon") is True
                or raw_type_probe in {"ale", "alternative_last_exon"}
            )
            raw_len = item.get("utrLengthNt")
            if raw_len is None:
                raw_len = item.get("utrLength", item.get("utr_length"))
            inferred_share_map_only = False
            if raw_len is None:
                if coords_list is not None or is_ale_or_share_map:
                    raw_len = 0
                    if coords_list is None and allow_share_map_entries:
                        inferred_share_map_only = True
                else:
                    raise ValueError(f"utrIsoformProfiles[{gk!r}][{idx}] requires utrLengthNt (or explicit siteCoordinates).")
            utr_len = int(float(raw_len))
            if utr_len < 0:
                raise ValueError(f"utrIsoformProfiles[{gk!r}][{idx}] utrLengthNt must be >= 0.")
            raw_share = item.get("expressionShare")
            if raw_share is None:
                raw_share = item.get("share", item.get("usageFraction", item.get("fraction")))
            if raw_share is None and item.get("tpm") is not None:
                raw_share = item.get("tpm")
                used_tpm = True
            if raw_share is None:
                raise ValueError(f"utrIsoformProfiles[{gk!r}][{idx}] requires expressionShare (or tpm).")
            sval = float(raw_share)
            if not math.isfinite(sval) or sval < 0.0:
                raise ValueError(f"utrIsoformProfiles[{gk!r}][{idx}] expressionShare must be >= 0.")
            raw_type = str(item.get("isoformType") or item.get("utrType") or "").strip().lower()
            if (
                item.get("alternativeLastExon") is True
                or raw_type in {"ale", "alternative_last_exon"}
                or item.get("shareMapOnly")
                or inferred_share_map_only
            ):
                iso_type = "ale"
            else:
                iso_type = "tandem_apa"
            entry_obj: dict[str, Any] = {
                "transcriptId": tx_id,
                "utrLengthNt": utr_len,
                "expressionShare": sval,
                "isoformType": iso_type,
            }
            if item.get("shareMapOnly") or inferred_share_map_only:
                entry_obj["shareMapOnly"] = True
            if item.get("sequenceClassId") is not None:
                entry_obj["sequenceClassId"] = str(item["sequenceClassId"]).strip()
            if item.get("utrSequenceSha256") is not None:
                entry_obj["utrSequenceSha256"] = str(item["utrSequenceSha256"]).strip().lower()
            if item.get("sourceTranscriptIds") is not None:
                entry_obj["sourceTranscriptIds"] = [str(st) for st in item["sourceTranscriptIds"] if str(st).strip()]
            if coords_list is not None:
                entry_obj["siteCoordinates"] = coords_list
            if item.get("sequence") is not None:
                entry_obj["sequence"] = str(item["sequence"]).strip().upper().replace("T", "U")
            if item.get("sourceTranscriptBases") is not None:
                entry_obj["sourceTranscriptBases"] = [str(sb) for sb in item["sourceTranscriptBases"] if str(sb).strip()]
            if item.get("unambiguousSourceTranscriptBases") is not None:
                entry_obj["unambiguousSourceTranscriptBases"] = [
                    str(ub) for ub in item["unambiguousSourceTranscriptBases"] if str(ub).strip()
                ]
            if item.get("commonProximalPrefixNt") is not None:
                entry_obj["commonProximalPrefixNt"] = int(item["commonProximalPrefixNt"])
            if item.get("distinctSequenceCount") is not None:
                entry_obj["distinctSequenceCount"] = int(item["distinctSequenceCount"])
            if item.get("verifiedDbSiteCoords") is not None:
                entry_obj["verifiedDbSiteCoords"] = [str(vc) for vc in item["verifiedDbSiteCoords"]]
            if isinstance(item.get("verifiedDbSitesByOwner"), dict):
                entry_obj["verifiedDbSitesByOwner"] = {
                    str(ok_k): [str(vc_k) for vc_k in (ok_v or ())]
                    for ok_k, ok_v in item["verifiedDbSitesByOwner"].items()
                }
            if isinstance(item.get("verifiedPhysicalDbSitesByOwner"), dict):
                entry_obj["verifiedPhysicalDbSitesByOwner"] = {
                    str(ok_k): [dict(rec_v) for rec_v in (ok_v or ()) if isinstance(rec_v, dict)]
                    for ok_k, ok_v in item["verifiedPhysicalDbSitesByOwner"].items()
                }
            if item.get("dbSitesSequenceVerified") is not None:
                entry_obj["dbSitesSequenceVerified"] = bool(item["dbSitesSequenceVerified"])
            entries.append(entry_obj)
        tot_s = math.fsum(e["expressionShare"] for e in entries)
        if used_tpm or tot_s > 1.0 + 1e-6:
            if tot_s > 0.0:
                for e in entries:
                    e["expressionShare"] = e["expressionShare"] / tot_s
        parsed[gnorm] = entries
    return parsed or None


def parse_site_isoform_ratios(raw_site_ratios: Any) -> dict[str, dict[str, float]] | None:
    """Parse explicit per-binding-site 3'UTR availability ratios.

    Accepts flat keys {"GENE:start-end": ratio}, nested {"GENE": {"start-end": ratio}}, or CSV/TSV text (Gene,Start-End,Share).
    """
    if raw_site_ratios is None:
        return None
    if isinstance(raw_site_ratios, str):
        s_clean = raw_site_ratios.strip()
        if not s_clean:
            return None
        if s_clean.startswith("{"):
            try:
                raw_site_ratios = json.loads(s_clean)
            except json.JSONDecodeError as exc:
                raise ValueError("Invalid JSON in siteIsoformRatios.") from exc
        else:
            nested: dict[str, dict[str, float]] = {}
            dialect = _ec.sniff_dialect(s_clean)
            rows_csv = [r for r in csv.reader(io.StringIO(s_clean), dialect) if any(c.strip() for c in r)]
            start_i = 1 if rows_csv and _ec.parse_float(rows_csv[0][-1]) is None else 0
            for r_idx, row in enumerate(rows_csv[start_i:], start=start_i + 1):
                cells = [c.strip() for c in row]
                if len(cells) == 2 and ":" in cells[0]:
                    gp, cp = cells[0].split(":", 1)
                    rv = _ec.parse_float(cells[1])
                    tx_opt = ""
                elif len(cells) == 3:
                    gp, cp = cells[0], cells[1]
                    rv = _ec.parse_float(cells[2])
                    tx_opt = ""
                elif len(cells) == 4:
                    # 4-column format documented in Web GUI: `Gene_Symbol, utr_start, utr_end, effective_ratio`
                    gp = cells[0]
                    try:
                        s_i4 = int(float(cells[1]))
                        e_i4 = int(float(cells[2]))
                    except ValueError as exc:
                        raise ValueError(
                            f"Invalid integer utr_start/utr_end in 4-column siteIsoformRatios on line {r_idx}."
                        ) from exc
                    if s_i4 <= 0 or e_i4 < s_i4:
                        raise ValueError(
                            f"Invalid site coordinate span {s_i4}-{e_i4} in siteIsoformRatios on line {r_idx}."
                        )
                    cp = f"{s_i4}-{e_i4}"
                    rv = _ec.parse_float(cells[3])
                    tx_opt = ""
                elif len(cells) >= 5:
                    # 5-column transcript-aware format: `Gene_Symbol, transcript_id, utr_start, utr_end, effective_ratio`
                    gp = cells[0]
                    tx_opt = cells[1]
                    try:
                        s_i5 = int(float(cells[2]))
                        e_i5 = int(float(cells[3]))
                    except ValueError as exc:
                        raise ValueError(
                            f"Invalid integer utr_start/utr_end in 5-column siteIsoformRatios on line {r_idx}."
                        ) from exc
                    if s_i5 <= 0 or e_i5 < s_i5:
                        raise ValueError(
                            f"Invalid site coordinate span {s_i5}-{e_i5} in siteIsoformRatios on line {r_idx}."
                        )
                    cp = f"{s_i5}-{e_i5}"
                    rv = _ec.parse_float(cells[4])
                else:
                    raise ValueError(
                        f"siteIsoformRatios table line {r_idx} requires (Gene, Start-End, Share) or (Gene, utr_start, utr_end, Share)."
                    )
                gn = _ec.normalize_gene_symbol(gp)
                if not gn or rv is None or not (0.0 <= rv <= 1.0):
                    raise ValueError(f"Invalid siteIsoformRatios value on line {r_idx} (must be in [0, 1]).")
                g_sub = nested.setdefault(gn, {})
                cp_clean = cp.strip()
                if tx_opt and tx_opt != "*":
                    g_sub[f"{tx_opt}:{cp_clean}"] = rv
                    if cp_clean not in g_sub:
                        g_sub[cp_clean] = rv
                else:
                    g_sub[cp_clean] = rv
            return nested or None
    if not isinstance(raw_site_ratios, dict):
        raise ValueError("siteIsoformRatios must be an object or CSV/TSV table.")
    parsed: dict[str, dict[str, float]] = {}
    for k, v in raw_site_ratios.items():
        if isinstance(v, dict):
            gnorm = _ec.normalize_gene_symbol(str(k))
            if not gnorm:
                continue
            sub = parsed.setdefault(gnorm, {})
            for coord_k, rv in v.items():
                rval = float(rv)
                if not math.isfinite(rval) or not (0.0 <= rval <= 1.0):
                    raise ValueError(f"siteIsoformRatios[{k!r}][{coord_k!r}] must be in [0.0, 1.0].")
                if isinstance(coord_k, (tuple, list)) and len(coord_k) == 2:
                    coord_str = f"{int(coord_k[0])}-{int(coord_k[1])}"
                else:
                    coord_str = str(coord_k).strip()
                sub[coord_str] = rval
        else:
            raw_k = str(k).strip()
            if ":" not in raw_k:
                raise ValueError(f"Flat siteIsoformRatios key {raw_k!r} must have format 'GENE:start-end'.")
            g_part, coord_part = raw_k.split(":", 1)
            gnorm = _ec.normalize_gene_symbol(g_part)
            if not gnorm:
                continue
            rval = float(v)
            if not math.isfinite(rval) or not (0.0 <= rval <= 1.0):
                raise ValueError(f"siteIsoformRatios[{raw_k!r}] must be in [0.0, 1.0].")
            parsed.setdefault(gnorm, {})[coord_part.strip()] = rval
    return parsed or None


SiteAffinityOverrideKey = tuple[str, str, str, str, int, int]


VALID_SITE_COORDINATE_SYSTEMS: frozenset[str] = frozenset(
    {"utr_1based", "cdna_1based", "genomic_hg38_1based", "genomic_hg19_1based"}
)


def _normalize_site_coordinate_system(raw_cs: Any, *, default_empty: bool = False) -> str:
    cs = str(raw_cs or "").strip().lower()
    if not cs:
        return "" if default_empty else "utr_1based"
    if cs in {"utr_1based", "3utr_1based", "utr", "3'utr_1based", "3utr"}:
        return "utr_1based"
    if cs in {"cdna_1based", "transcript_1based", "mrna_1based"}:
        return "cdna_1based"
    if cs in {"genomic_hg38_1based", "hg38_1based", "grch38_1based"}:
        return "genomic_hg38_1based"
    if cs in {"genomic_hg19_1based", "hg19_1based", "grch37_1based"}:
        return "genomic_hg19_1based"
    raise ValueError(
        f"Unsupported site coordinateSystem {raw_cs!r}; expected one of {sorted(VALID_SITE_COORDINATE_SYSTEMS)}."
    )


def _normalize_site_override_owner(raw_owner: Any) -> str:
    ow = str(raw_owner or "").strip()
    if not ow or ow == "*":
        return "*"
    if ow.startswith(("guide:", "fam:")):
        tail = ow.split(":", 1)[1].strip()
        if not tail or tail == "*":
            return "*"
        return f"{ow.split(':', 1)[0]}:{tail}"
    return f"guide:{ow}"


def _normalize_site_override_tx_selector(
    raw_tx: Any = None,
    *,
    raw_seq_class: Any = None,
    raw_seq_sha256: Any = None,
) -> str:
    tx_s = str(raw_tx or "").strip()
    if tx_s and tx_s != "*":
        if tx_s.lower().startswith("sha256:"):
            hx = tx_s.split(":", 1)[1].strip().lower()
            return f"seqsha256:{hx[:16]}" if len(hx) >= 16 else tx_s
        if tx_s.lower().startswith("seqsha256:"):
            hx = tx_s.split(":", 1)[1].strip().lower()
            return f"seqsha256:{hx[:16]}" if len(hx) >= 16 else tx_s
        return tx_s
    sc_s = str(raw_seq_class or "").strip()
    if sc_s and sc_s != "*":
        return sc_s
    sh_s = str(raw_seq_sha256 or "").strip().lower()
    if sh_s.startswith("sha256:"):
        sh_s = sh_s.split(":", 1)[1].strip()
    elif sh_s.startswith("seqsha256:"):
        sh_s = sh_s.split(":", 1)[1].strip()
    if sh_s and sh_s != "*":
        return f"seqsha256:{sh_s[:16]}"
    return "*"


def _json_loads_reject_duplicate_keys(raw_json_str: str, context_label: str) -> Any:
    def _pairs_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out_d: dict[str, Any] = {}
        for k_p, v_p in pairs:
            if k_p in out_d:
                raise ValueError(
                    f"Duplicate JSON key {k_p!r} in {context_label} (order-dependent silent overwrite forbidden)."
                )
            out_d[k_p] = v_p
        return out_d

    return json.loads(raw_json_str, object_pairs_hook=_pairs_hook)


def parse_site_affinity_overrides(
    raw_overrides: Any,
) -> dict[SiteAffinityOverrideKey, tuple[float, float | None]] | None:
    """Parse explicit per-site affinity overrides (`siteAffinityOverrides`) preserving full 6-part site identity.

    Canonical key tuple: `(gene, transcript_or_seq_selector, owner_selector, coordinate_system, utr_start, utr_end)`.
    Supports:
      - Canonical 5-part keys `"GENE|transcriptOrSeqHash|guide:<mirna>|utr_1based|start-end"`
      - 4-part keys `"GENE|transcriptOrSeqHash|guide:<mirna>|start-end"`
      - Unambiguous shorthand `"GENE:start-end"` or `"GENE|guide:<mirna>|start-end"` (`transcript = "*"`)
      - List of dicts `[{"gene": ..., "transcriptId": ..., "utrSequenceSha256": ..., "guide": ..., "coordinateSystem": ..., "utrStart": ..., "utrEnd": ..., "lnKd": ...}, ...]`
      - CSV/TSV text with explicit columns (requiring `transcriptId` / `utrSequenceSha256` whenever 2 rows share `(gene, guide, coordSystem, start, end)`).
    Explicitly rejects duplicate or transcript-ambiguous rows so input row order NEVER changes predictions.
    """
    if raw_overrides is None:
        return None
    if isinstance(raw_overrides, str):
        s_clean = raw_overrides.strip()
        if not s_clean:
            return None
        if s_clean[0] in {"{", "["}:
            try:
                raw_overrides = _json_loads_reject_duplicate_keys(s_clean, "siteAffinityOverrides")
            except json.JSONDecodeError as exc:
                raise ValueError("Invalid JSON in siteAffinityOverrides.") from exc
        else:
            dialect = _ec.sniff_dialect(s_clean)
            rows_csv = [r for r in csv.reader(io.StringIO(s_clean), dialect) if any(c.strip() for c in r)]
            if not rows_csv:
                return None
            hdr_lc = [c.strip().lower() for c in rows_csv[0]]
            has_hdr = any(h in {"gene", "gene_symbol", "genesymbol", "lnkd", "predictedlnkd", "karel", "ka_rel"} for h in hdr_lc)
            if not has_hdr:
                raise ValueError(
                    "Tabular siteAffinityOverrides requires a header row specifying gene, transcriptId (or utrSequenceSha256), guide/owner, start, end, and lnKd/kaRel."
                )
            parsed_list_csv: list[dict[str, Any]] = []
            for r_i, r_vals in enumerate(rows_csv[1:], start=2):
                row_map = {hdr_lc[j]: r_vals[j].strip() for j in range(min(len(hdr_lc), len(r_vals)))}
                st_raw = row_map.get("utrstart") or row_map.get("utr_start") or row_map.get("start") or ""
                en_raw = row_map.get("utrend") or row_map.get("utr_end") or row_map.get("end") or ""
                coord_comb = row_map.get("coord") or row_map.get("coordinates") or row_map.get("span") or ""
                if (not st_raw or not en_raw) and "-" in coord_comb:
                    st_raw, en_raw = coord_comb.split("-", 1)
                item_csv: dict[str, Any] = {
                    "gene": row_map.get("gene") or row_map.get("gene_symbol") or row_map.get("genesymbol") or "",
                    "transcriptId": row_map.get("transcriptid") or row_map.get("transcript_id") or row_map.get("transcript") or "",
                    "sequenceClassId": row_map.get("sequenceclassid") or row_map.get("sequence_class_id") or "",
                    "utrSequenceSha256": row_map.get("utrsequencesha256") or row_map.get("sequence_sha256") or row_map.get("sequencehash") or "",
                    "owner": row_map.get("guide") or row_map.get("owner") or row_map.get("mirna") or "*",
                    "coordinateSystem": row_map.get("coordinatesystem") or row_map.get("coordinate_system") or "utr_1based",
                    "utrStart": int(st_raw) if st_raw else 0,
                    "utrEnd": int(en_raw) if en_raw else 0,
                }
                if row_map.get("karel") or row_map.get("ka_rel"):
                    item_csv["kaRel"] = float(row_map.get("karel") or row_map["ka_rel"])
                if row_map.get("lnkd") or row_map.get("predictedlnkd") or row_map.get("predicted_ln_kd"):
                    item_csv["lnKd"] = float(row_map.get("lnkd") or row_map.get("predictedlnkd") or row_map["predicted_ln_kd"])
                if row_map.get("contextscore") or row_map.get("context_score"):
                    item_csv["contextScore"] = float(row_map.get("contextscore") or row_map["context_score"])
                parsed_list_csv.append(item_csv)
            raw_overrides = parsed_list_csv

    def _resolve_ka_and_cs(val_obj: Any, ctx_lbl: str) -> tuple[float, float | None]:
        if isinstance(val_obj, bool):
            raise ValueError(f"Boolean is invalid for siteAffinityOverrides[{ctx_lbl!r}].")
        if isinstance(val_obj, (int, float)):
            lnkd_f = float(val_obj)
            if not math.isfinite(lnkd_f):
                raise ValueError(f"Non-finite predictedLnKd in siteAffinityOverrides[{ctx_lbl!r}].")
            return math.exp(min(6.5, max(-3.0, -lnkd_f))), None
        if isinstance(val_obj, (list, tuple)) and len(val_obj) >= 1:
            ka_f = float(val_obj[0])
            if not math.isfinite(ka_f) or ka_f <= 0.0:
                raise ValueError(f"kaRel in siteAffinityOverrides[{ctx_lbl!r}] must be finite and > 0.")
            cs_f = float(val_obj[1]) if (len(val_obj) >= 2 and val_obj[1] is not None) else None
            if cs_f is not None and not math.isfinite(cs_f):
                raise ValueError(f"contextScore in siteAffinityOverrides[{ctx_lbl!r}] must be finite.")
            return ka_f, cs_f
        if isinstance(val_obj, dict):
            raw_ka = val_obj.get("kaRel", val_obj.get("ka_rel"))
            raw_lnkd = val_obj.get("predictedLnKd", val_obj.get("lnKd", val_obj.get("predicted_ln_kd")))
            raw_cs = val_obj.get("contextScore", val_obj.get("context_score"))
            cs_f = None
            if raw_cs is not None:
                if isinstance(raw_cs, bool) or not math.isfinite(float(raw_cs)):
                    raise ValueError(f"Invalid contextScore in siteAffinityOverrides[{ctx_lbl!r}].")
                cs_f = float(raw_cs)
            if raw_ka is not None:
                if isinstance(raw_ka, bool):
                    raise ValueError(f"Invalid kaRel in siteAffinityOverrides[{ctx_lbl!r}].")
                ka_f = float(raw_ka)
                if not math.isfinite(ka_f) or ka_f <= 0.0:
                    raise ValueError(f"kaRel in siteAffinityOverrides[{ctx_lbl!r}] must be finite and > 0.")
                return ka_f, cs_f
            if raw_lnkd is not None:
                if isinstance(raw_lnkd, bool) or not math.isfinite(float(raw_lnkd)):
                    raise ValueError(f"Invalid predictedLnKd in siteAffinityOverrides[{ctx_lbl!r}].")
                return math.exp(min(6.5, max(-3.0, -float(raw_lnkd)))), cs_f
            if cs_f is not None:
                raw_st_ov = str(val_obj.get("siteType") or val_obj.get("site_type") or "")
                eff_lnkd_ov = _ec._fallback_ln_kd_from_context_score(raw_st_ov, cs_f)
                return math.exp(min(6.5, max(-3.0, -eff_lnkd_ov))), cs_f
        raise ValueError(
            f"siteAffinityOverrides[{ctx_lbl!r}] must specify numeric predictedLnKd or dict with kaRel / predictedLnKd / contextScore."
        )

    def _split_legacy_tx_and_owner(raw_tok: str) -> tuple[str, str]:
        tok = str(raw_tok or "").strip()
        if not tok or tok == "*":
            return "*", "*"
        if tok.startswith(("guide:", "fam:")):
            return "*", _normalize_site_override_owner(tok)
        if ":guide:" in tok:
            tx_p, ow_p = tok.split(":guide:", 1)
            return _normalize_site_override_tx_selector(tx_p), _normalize_site_override_owner(f"guide:{ow_p}")
        if ":fam:" in tok:
            tx_p, ow_p = tok.split(":fam:", 1)
            return _normalize_site_override_tx_selector(tx_p), _normalize_site_override_owner(f"fam:{ow_p}")
        if tok.endswith(":*"):
            return _normalize_site_override_tx_selector(tok[:-2]), "*"
        if ":" in tok and not tok.lower().startswith(("sha256:", "seqsha256:")):
            tx_p, ow_p = tok.split(":", 1)
            return _normalize_site_override_tx_selector(tx_p), _normalize_site_override_owner(ow_p)
        low_tok = tok.lower()
        if low_tok.startswith(("__utr_seq_", "seqsha256:", "sha256:", "enst", "ensm", "nm_", "nr_", "xm_", "xr_", "uc0")):
            return _normalize_site_override_tx_selector(tok), "*"
        return "*", _normalize_site_override_owner(tok)

    def _register_override_entry(
        target_map: dict[SiteAffinityOverrideKey, tuple[float, float | None]],
        ck: SiteAffinityOverrideKey,
        val_pair: tuple[float, float | None],
        ctx_lbl: str,
    ) -> None:
        if ck in target_map:
            if ck[1] == "*":
                raise ValueError(
                    f"Ambiguous duplicate siteAffinityOverrides rows at {ck[0]} {ck[4]}-{ck[5]} ({ck[2]}, {ck[3]}) "
                    f"without transcriptId or utrSequenceSha256 in {ctx_lbl!r}; specify versioned transcriptId or sequence hash per row."
                )
            raise ValueError(
                f"Duplicate siteAffinityOverrides entry for canonical site key {ck!r} in {ctx_lbl!r} (row-order overwrite forbidden)."
            )
        target_map[ck] = val_pair

    out_ov: dict[SiteAffinityOverrideKey, tuple[float, float | None]] = {}
    if isinstance(raw_overrides, list):
        for idx_o, item_o in enumerate(raw_overrides):
            if not isinstance(item_o, dict):
                raise ValueError(f"siteAffinityOverrides[{idx_o}] must be a dict.")
            gn_o = _ec.normalize_gene_symbol(str(item_o.get("gene") or item_o.get("geneSymbol") or item_o.get("gene_symbol") or ""))
            if not gn_o:
                raise ValueError(f"Missing gene in siteAffinityOverrides[{idx_o}].")
            tx_o = _normalize_site_override_tx_selector(
                item_o.get("transcriptId", item_o.get("transcript_id", item_o.get("transcript"))),
                raw_seq_class=item_o.get("sequenceClassId", item_o.get("sequence_class_id")),
                raw_seq_sha256=item_o.get("utrSequenceSha256", item_o.get("sequenceHash", item_o.get("sequence_sha256"))),
            )
            raw_ow_o = item_o.get("guide") or item_o.get("owner") or item_o.get("ownerTag") or item_o.get("mirna") or "*"
            if tx_o == "*" and ":" in str(raw_ow_o) and not str(raw_ow_o).startswith(("guide:", "fam:")):
                tx_o, ow_o = _split_legacy_tx_and_owner(str(raw_ow_o))
            else:
                ow_o = _normalize_site_override_owner(raw_ow_o)
            cs_o = _normalize_site_coordinate_system(
                item_o.get("coordinateSystem", item_o.get("coordinate_system", "utr_1based"))
            )
            us_o = int(item_o.get("utrStart") or item_o.get("utr_start") or item_o.get("start") or 0)
            ue_o = int(item_o.get("utrEnd") or item_o.get("utr_end") or item_o.get("end") or 0)
            if us_o < 1 or ue_o < us_o:
                raise ValueError(f"Invalid coordinates {us_o}-{ue_o} in siteAffinityOverrides[{idx_o}].")
            ck_l: SiteAffinityOverrideKey = (gn_o, tx_o, ow_o, cs_o, us_o, ue_o)
            _register_override_entry(out_ov, ck_l, _resolve_ka_and_cs(item_o, f"item_{idx_o}"), f"item_{idx_o}")
        return out_ov or None

    if isinstance(raw_overrides, dict):
        for raw_k, raw_v in raw_overrides.items():
            if isinstance(raw_k, tuple):
                if len(raw_k) == 6:
                    gn_t = _ec.normalize_gene_symbol(str(raw_k[0]))
                    tx_t = _normalize_site_override_tx_selector(raw_k[1])
                    ow_t = _normalize_site_override_owner(raw_k[2])
                    cs_t = _normalize_site_coordinate_system(raw_k[3])
                    us_t, ue_t = int(raw_k[4]), int(raw_k[5])
                    if gn_t and us_t >= 1 and ue_t >= us_t:
                        _register_override_entry(out_ov, (gn_t, tx_t, ow_t, cs_t, us_t, ue_t), _resolve_ka_and_cs(raw_v, str(raw_k)), str(raw_k))
                    continue
                if len(raw_k) == 4:
                    gn_t = _ec.normalize_gene_symbol(str(raw_k[0]))
                    tx_t, ow_t = _split_legacy_tx_and_owner(str(raw_k[1] or "*"))
                    us_t, ue_t = int(raw_k[2]), int(raw_k[3])
                    if gn_t and us_t >= 1 and ue_t >= us_t:
                        _register_override_entry(out_ov, (gn_t, tx_t, ow_t, "utr_1based", us_t, ue_t), _resolve_ka_and_cs(raw_v, str(raw_k)), str(raw_k))
                    continue
            ks = str(raw_k).strip()
            if not ks:
                continue
            tx_from_val = "*"
            cs_from_val = "utr_1based"
            if isinstance(raw_v, dict):
                tx_from_val = _normalize_site_override_tx_selector(
                    raw_v.get("transcriptId", raw_v.get("transcript_id", raw_v.get("transcript"))),
                    raw_seq_class=raw_v.get("sequenceClassId", raw_v.get("sequence_class_id")),
                    raw_seq_sha256=raw_v.get("utrSequenceSha256", raw_v.get("sequenceHash", raw_v.get("sequence_sha256"))),
                )
                if raw_v.get("coordinateSystem") or raw_v.get("coordinate_system"):
                    cs_from_val = _normalize_site_coordinate_system(
                        raw_v.get("coordinateSystem", raw_v.get("coordinate_system"))
                    )
            tx_p = "*"
            ow_p = "*"
            cs_p = cs_from_val
            if "|" in ks:
                parts = [p.strip() for p in ks.split("|")]
                if len(parts) == 5 and "-" in parts[4]:
                    gn_p = _ec.normalize_gene_symbol(parts[0])
                    tx_p = _normalize_site_override_tx_selector(parts[1])
                    ow_p = _normalize_site_override_owner(parts[2])
                    cs_p = _normalize_site_coordinate_system(parts[3])
                    sp_a, sp_b = parts[4].split("-", 1)
                elif len(parts) == 4 and "-" in parts[3]:
                    gn_p = _ec.normalize_gene_symbol(parts[0])
                    tx_p = _normalize_site_override_tx_selector(parts[1])
                    ow_p = _normalize_site_override_owner(parts[2])
                    sp_a, sp_b = parts[3].split("-", 1)
                elif len(parts) == 3 and "-" in parts[2]:
                    gn_p = _ec.normalize_gene_symbol(parts[0])
                    tx_p, ow_p = _split_legacy_tx_and_owner(parts[1])
                    sp_a, sp_b = parts[2].split("-", 1)
                elif len(parts) == 2 and "-" in parts[1]:
                    gn_p = _ec.normalize_gene_symbol(parts[0])
                    if ":" in parts[1] and "-" in parts[1].rsplit(":", 1)[1]:
                        ow_p_raw, coord_p2 = parts[1].rsplit(":", 1)
                        tx_p, ow_p = _split_legacy_tx_and_owner(ow_p_raw)
                        sp_a, sp_b = coord_p2.split("-", 1)
                    else:
                        sp_a, sp_b = parts[1].split("-", 1)
                else:
                    raise ValueError(
                        f"Invalid siteAffinityOverrides key {ks!r}; expected 'GENE:start-end', 'GENE|guide|start-end', or 'GENE|transcriptId|guide|coordSystem|start-end'."
                    )
            elif ":" in ks and "-" in ks.rsplit(":", 1)[1]:
                g_head, coord_tail = ks.rsplit(":", 1)
                if ":" in g_head:
                    gp0, ow_raw = g_head.split(":", 1)
                    gn_p = _ec.normalize_gene_symbol(gp0)
                    tx_p, ow_p = _split_legacy_tx_and_owner(ow_raw)
                else:
                    gn_p = _ec.normalize_gene_symbol(g_head)
                sp_a, sp_b = coord_tail.split("-", 1)
            else:
                raise ValueError(
                    f"Invalid siteAffinityOverrides key {ks!r}; expected 'GENE:start-end' or 'GENE|transcriptId|guide|coordSystem|start-end'."
                )
            if tx_p == "*" and tx_from_val != "*":
                tx_p = tx_from_val
            elif tx_p != "*" and tx_from_val != "*" and tx_p != tx_from_val:
                raise ValueError(
                    f"Conflicting transcript identifiers {tx_p!r} vs {tx_from_val!r} in siteAffinityOverrides[{ks!r}]."
                )
            us_p, ue_p = int(sp_a.strip()), int(sp_b.strip())
            if not gn_p or us_p < 1 or ue_p < us_p:
                raise ValueError(f"Invalid gene or coordinates in siteAffinityOverrides key {ks!r}.")
            _register_override_entry(out_ov, (gn_p, tx_p, ow_p, cs_p, us_p, ue_p), _resolve_ka_and_cs(raw_v, ks), ks)
        return out_ov or None
    raise ValueError("siteAffinityOverrides must be a dict, list, or JSON string.")


def _format_canonical_site_override_key(ck: tuple[Any, ...]) -> str:
    if len(ck) == 6:
        gn, tx, ow, cs, us, ue = str(ck[0]), str(ck[1] or "*"), str(ck[2] or "*"), str(ck[3] or "utr_1based"), int(ck[4]), int(ck[5])
    elif len(ck) == 4:
        gn = str(ck[0])
        tx = "*"
        ow = str(ck[1] or "*")
        cs = "utr_1based"
        us, ue = int(ck[2]), int(ck[3])
    else:
        raise ValueError(f"Unexpected site override tuple shape: {ck!r}")
    if tx in {"", "*"} and ow in {"", "*"} and cs in {"", "utr_1based"}:
        return f"{gn}:{us}-{ue}"
    if tx in {"", "*"} and cs in {"", "utr_1based"}:
        return f"{gn}|{ow}|{us}-{ue}"
    return f"{gn}|{tx or '*'}|{ow or '*'}|{cs or 'utr_1based'}|{us}-{ue}"


def _serialize_site_affinity_overrides(
    overrides: dict[Any, tuple[float, float | None]] | None,
) -> dict[str, dict[str, Any]] | None:
    if not overrides:
        return None
    out_s: dict[str, dict[str, Any]] = {}
    for raw_ck, val_t in sorted(overrides.items(), key=lambda kv: _ec._format_canonical_site_override_key(kv[0])):
        key_s = _ec._format_canonical_site_override_key(raw_ck)
        ka_v = float(val_t[0])
        cs_v = float(val_t[1]) if (len(val_t) >= 2 and val_t[1] is not None) else None
        rec_s: dict[str, Any] = {
            "kaRel": ka_v,
            "contextScore": cs_v,
        }
        if len(raw_ck) == 6:
            gn_c, tx_c, ow_c, cs_sys_c, us_c, ue_c = raw_ck
            rec_s["gene"] = str(gn_c)
            if str(tx_c) not in {"", "*"}:
                if str(tx_c).startswith("seqsha256:"):
                    rec_s["utrSequenceSha256"] = str(tx_c)
                elif str(tx_c).startswith("__utr_seq_"):
                    rec_s["sequenceClassId"] = str(tx_c)
                else:
                    rec_s["transcriptId"] = str(tx_c)
            if str(ow_c) not in {"", "*"}:
                rec_s["owner"] = str(ow_c)
            rec_s["coordinateSystem"] = str(cs_sys_c or "utr_1based")
            rec_s["utrStart"] = int(us_c)
            rec_s["utrEnd"] = int(ue_c)
        out_s[key_s] = rec_s
    return out_s


def validate_site_affinity_overrides_against_utr_profiles(
    overrides: dict[Any, tuple[float, float | None]] | None,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None,
    utr_consolidation_meta: dict[str, dict[str, Any]] | None = None,
    *,
    context_label: str = "",
) -> None:
    """Reject transcript-omitted overrides on multi-sequence genes or unversioned overrides matching >=2 distinct 3'UTR sequences."""
    if not overrides or not utr_isoform_profiles:
        return
    ctx_suffix = f" ({context_label})" if context_label else ""
    for raw_ck in overrides:
        if len(raw_ck) != 6:
            continue
        gn_v, tx_v, _ow_v, _cs_v, us_v, ue_v = raw_ck
        prof_g = utr_isoform_profiles.get(str(gn_v))
        if not prof_g:
            continue
        if not tx_v or tx_v == "*":
            if len(prof_g) >= 2:
                spanning_entries = [
                    e_p
                    for e_p in prof_g
                    if (
                        (isinstance(e_p.get("sequence"), str) and len(str(e_p["sequence"])) >= int(ue_v))
                        or (
                            not isinstance(e_p.get("sequence"), str)
                            and int(e_p.get("utrLengthNt") or (int(ue_v) + 1)) >= int(ue_v)
                        )
                    )
                ]
                if len(spanning_entries) >= 2:
                    raise ValueError(
                        f"Ambiguous transcript-omitted siteAffinityOverrides for {gn_v}:{us_v}-{ue_v}{ctx_suffix} across "
                        f"{len(spanning_entries)} distinct 3'UTR isoform sequences; specify versioned transcriptId, "
                        "sequenceClassId, or utrSequenceSha256."
                    )
            continue
        meta_g = (utr_consolidation_meta or {}).get(str(gn_v)) or {}
        ambig_bases_g = set(meta_g.get("ambiguousTranscriptBases") or ())
        if len(prof_g) >= 2:
            base_to_seq_classes: dict[str, set[str]] = {}
            for idx_ep, e_p in enumerate(prof_g):
                cls_sig = str(
                    e_p.get("utrSequenceSha256")
                    or e_p.get("sequenceClassId")
                    or e_p.get("sequence")
                    or e_p.get("transcriptId")
                    or f"idx_{idx_ep}"
                )
                cand_bases_ep: set[str] = set()
                for sb_ep in (e_p.get("sourceTranscriptBases") or ()):
                    if str(sb_ep).strip():
                        cand_bases_ep.add(str(sb_ep).strip())
                for st_ep in (e_p.get("sourceTranscriptIds") or ()):
                    st_s = str(st_ep).strip()
                    if st_s and not st_s.startswith("__utr_seq_"):
                        cand_bases_ep.add(st_s.split(".", 1)[0].strip())
                tx_ep = str(e_p.get("transcriptId") or "").strip()
                if tx_ep and not tx_ep.startswith(("__utr_seq_", "seqsha256:", "sha256:")):
                    cand_bases_ep.add(tx_ep.split(".", 1)[0].strip())
                for cb_k in cand_bases_ep:
                    if cb_k:
                        base_to_seq_classes.setdefault(cb_k, set()).add(cls_sig)
            for cb_k, cls_set in base_to_seq_classes.items():
                if len(cls_set) >= 2:
                    ambig_bases_g.add(cb_k)
        if tx_v in ambig_bases_g:
            raise ValueError(
                f"Ambiguous unversioned transcriptId {tx_v!r} for {gn_v}:{us_v}-{ue_v}{ctx_suffix} matches multiple distinct 3'UTR sequences; "
                "specify versioned transcriptId or utrSequenceSha256."
            )


def _lookup_site_affinity_override(
    overrides: dict[Any, tuple[float, float | None]] | None,
    gene: str,
    tx_cls: str,
    owner_tag: str,
    mirna_name: str,
    us: int,
    ue: int,
    *,
    tx_aliases: tuple[str, ...] | list[str] | None = None,
    coord_system: str = "utr_1based",
) -> tuple[float, float | None] | None:
    if not overrides:
        return None
    cs_norm = _normalize_site_coordinate_system(coord_system)
    tx_specific_tokens: list[str] = []
    for raw_tok in ([tx_cls] + list(tx_aliases or [])):
        t_s = str(raw_tok or "").strip()
        if t_s and t_s != "*" and t_s not in tx_specific_tokens:
            tx_specific_tokens.append(t_s)
    owner_specific_tokens: list[str] = []
    for raw_ow in (
        owner_tag,
        _normalize_site_override_owner(owner_tag) if owner_tag else "",
        f"guide:{mirna_name}" if mirna_name else "",
        mirna_name,
        owner_tag[6:] if str(owner_tag or "").startswith("guide:") else "",
    ):
        o_s = str(raw_ow or "").strip()
        if o_s and o_s != "*" and o_s not in owner_specific_tokens:
            owner_specific_tokens.append(o_s)

    # 1. Check transcript-specific overrides across ALL aliases of this sequence class; reject conflicting values across aliases!
    matched_specific_vals: list[tuple[Any, tuple[float, float | None]]] = []
    seen_matched_keys: set[Any] = set()
    for tx_tok in tx_specific_tokens:
        for ow_tok in owner_specific_tokens:
            for cand_k in (
                (gene, tx_tok, ow_tok, cs_norm, us, ue),
                (gene, f"{tx_tok}:{ow_tok}", us, ue),
            ):
                if cand_k in overrides and cand_k not in seen_matched_keys:
                    seen_matched_keys.add(cand_k)
                    matched_specific_vals.append((cand_k, overrides[cand_k]))
    if not matched_specific_vals:
        for tx_tok in tx_specific_tokens:
            for cand_k_w in (
                (gene, tx_tok, "*", cs_norm, us, ue),
                (gene, f"{tx_tok}:*", us, ue),
            ):
                if cand_k_w in overrides and cand_k_w not in seen_matched_keys:
                    seen_matched_keys.add(cand_k_w)
                    matched_specific_vals.append((cand_k_w, overrides[cand_k_w]))
    if matched_specific_vals:
        v0 = matched_specific_vals[0][1]
        for k_other, v_other in matched_specific_vals[1:]:
            cs_same = (v0[1] is None and v_other[1] is None) or (
                v0[1] is not None and v_other[1] is not None and abs(float(v0[1]) - float(v_other[1])) <= 1e-9
            )
            if abs(float(v0[0]) - float(v_other[0])) > 1e-9 * max(1.0, abs(float(v0[0]))) or not cs_same:
                raise ValueError(
                    f"Conflicting siteAffinityOverrides ({matched_specific_vals[0][0]!r} vs {k_other!r}) target the same "
                    f"consolidated 3'UTR sequence class on {gene}:{us}-{ue}."
                )
        return v0

    # 2. Fallback to transcript-wildcard overrides (`tx == "*"`)
    for ow_tok in owner_specific_tokens:
        for cand_w in (
            (gene, "*", ow_tok, cs_norm, us, ue),
            (gene, ow_tok, us, ue),
        ):
            if cand_w in overrides:
                return overrides[cand_w]
    for cand_all in (
        (gene, "*", "*", cs_norm, us, ue),
        (gene, "*", us, ue),
    ):
        if cand_all in overrides:
            return overrides[cand_all]
    return None


def _lookup_site_isoform_override(
    gene: str,
    utr_start: int,
    utr_end: int,
    site_transcript_id: str,
    site_isoform_ratios: dict[str, dict[str, float]] | None,
) -> float | None:
    """Return explicit per-site override in `[0, 1]` ONLY if `site_isoform_ratios[gene]` matches `(utr_start, utr_end)`."""
    if site_isoform_ratios is None or gene not in site_isoform_ratios:
        return None
    g_map = site_isoform_ratios[gene]
    coord_key = f"{utr_start}-{utr_end}"
    tx_coord_key = f"{site_transcript_id}:{coord_key}" if site_transcript_id else ""
    tx_base = site_transcript_id.split(".", 1)[0].strip() if site_transcript_id else ""
    txb_coord_key = f"{tx_base}:{coord_key}" if tx_base else ""
    if tx_coord_key and tx_coord_key in g_map:
        return max(0.0, min(1.0, float(g_map[tx_coord_key])))
    if txb_coord_key and txb_coord_key in g_map:
        return max(0.0, min(1.0, float(g_map[txb_coord_key])))
    if coord_key in g_map:
        return max(0.0, min(1.0, float(g_map[coord_key])))
    if utr_end > 0:
        end_key = str(utr_end)
        if end_key in g_map:
            return max(0.0, min(1.0, float(g_map[end_key])))
    return None


def _isoform_entry_retains_site(
    iso_entry: dict[str, Any],
    utr_start: int,
    utr_end: int,
    site_transcript_id: str = "",
    *,
    site_seed_motifs: tuple[str, ...] | None = None,
    site_owner_keys: tuple[str, ...] | None = None,
    all_gene_entries: list[dict[str, Any]] | None = None,
) -> bool:
    """Return True iff `iso_entry` physically retains the binding site `(utr_start, utr_end)` for its owning guide/seed.

    Physical rules (Reviewer Items 2 & 3):
      1. Sequence-backed UTR isoform entries (`__utr_seq_*` or `sequence` attached):
         - Sites produced directly on `__utr_seq_c__` match iff `entry_tx_base == site_tx_base` and `len >= utr_end`.
         - Reference-DB sites verified against sequence store owner-keyed verification (`verifiedDbSitesByOwner` keyed by
           `guide:<canonical>` and `fam:<family>`), NEVER sharing verification across distinct guides/seeds at the same coordinate!
      2. Explicit `siteCoordinates` list: retained iff `(utr_start, utr_end)` is listed.
      3. Length-only `utrIsoformProfiles`: length-based retention (`utrLengthNt >= utr_end`) applies ONLY to
         `tandem_apa` isoforms sharing proximal sequence; for `ale` (alternative last exon), distinct transcripts do NOT
         inherit sites by length alone unless `entry_tx_base == site_tx_base` (both non-empty).
    """
    if utr_end <= 0:
        return True
    coord_key = f"{utr_start}-{utr_end}"
    site_tx_base = site_transcript_id.split(".", 1)[0].strip() if site_transcript_id else ""
    entry_tx_base = str(iso_entry.get("transcriptId") or "").split(".", 1)[0].strip()
    seq_e = str(iso_entry.get("sequence") or "")
    if site_tx_base.startswith("__utr_seq_") or entry_tx_base.startswith("__utr_seq_") or seq_e:
        e_len_syn = len(seq_e) if seq_e else int(iso_entry.get("utrLengthNt") or iso_entry.get("utrLength") or 0)
        if site_tx_base.startswith("__utr_seq_"):
            return bool(entry_tx_base == site_tx_base and e_len_syn >= utr_end)
        if e_len_syn < utr_end:
            return False
        verified_by_owner = iso_entry.get("verifiedDbSitesByOwner")
        if isinstance(verified_by_owner, dict):
            if site_owner_keys:
                for ok_chk in site_owner_keys:
                    ok_coords = verified_by_owner.get(ok_chk)
                    if ok_coords and (
                        coord_key in ok_coords or (site_tx_base and f"{site_tx_base}:{coord_key}" in ok_coords)
                    ):
                        return True
                return False
            if iso_entry.get("dbSitesSequenceVerified") is True and not site_seed_motifs:
                return False
        verified_coords = iso_entry.get("verifiedDbSiteCoords")
        if isinstance(verified_coords, (set, frozenset, list, tuple)) and not site_owner_keys:
            if coord_key in verified_coords or (site_tx_base and f"{site_tx_base}:{coord_key}" in verified_coords):
                return True
            if verified_coords or iso_entry.get("dbSitesSequenceVerified") is True:
                return False
        src_bases_e = set(iso_entry.get("sourceTranscriptBases") or ())
        if all_gene_entries:
            all_src_bases = {
                sb
                for ge in all_gene_entries
                for sb in (ge.get("sourceTranscriptBases") or ())
                if sb
            }
        else:
            all_src_bases = set(src_bases_e)
        if site_tx_base and all_src_bases and site_tx_base in all_src_bases and site_tx_base not in src_bases_e:
            common_pref = int(iso_entry.get("commonProximalPrefixNt") or 0)
            if common_pref < utr_end:
                return False
        if seq_e and site_seed_motifs:
            w_lo = max(0, utr_start - 3)
            w_hi = min(len(seq_e), utr_end + 2)
            win_seq = seq_e[w_lo:w_hi]
            return any(mot and (mot in win_seq) for mot in site_seed_motifs)
        if site_tx_base and site_tx_base in src_bases_e and not seq_e:
            return True
        common_pref = int(iso_entry.get("commonProximalPrefixNt") or 0)
        if common_pref >= utr_end and not seq_e:
            return True
        return bool(
            not entry_tx_base.startswith("__utr_seq_")
            and int(iso_entry.get("distinctSequenceCount") or 1) <= 1
            and not seq_e
        )
    explicit_coords = iso_entry.get("siteCoordinates")
    if explicit_coords is not None:
        return bool(
            coord_key in explicit_coords
            or (site_transcript_id and f"{site_transcript_id}:{coord_key}" in explicit_coords)
            or (site_tx_base and f"{site_tx_base}:{coord_key}" in explicit_coords)
        )
    iso_type = str(iso_entry.get("isoformType") or "tandem_apa").lower()
    if iso_type == "ale":
        if not (site_tx_base and entry_tx_base and entry_tx_base == site_tx_base):
            return False
    e_len_raw = iso_entry.get("utrLengthNt") if iso_entry.get("utrLengthNt") is not None else iso_entry.get("utrLength")
    return int(e_len_raw or 0) >= utr_end


def _compute_utr_profile_site_retention(
    entries: list[dict[str, Any]],
    utr_start: int,
    utr_end: int,
    site_transcript_id: str = "",
    *,
    site_seed_motifs: tuple[str, ...] | None = None,
    site_owner_keys: tuple[str, ...] | None = None,
) -> tuple[float, str]:
    if utr_end > 0:
        retained_share = math.fsum(
            float(e["expressionShare"])
            for e in entries
            if _isoform_entry_retains_site(
                e,
                utr_start,
                utr_end,
                site_transcript_id,
                site_seed_motifs=site_seed_motifs,
                site_owner_keys=site_owner_keys,
                all_gene_entries=entries,
            )
        )
        return max(0.0, min(1.0, retained_share)), "site_level_isoform_sum"
    total_share = math.fsum(float(e["expressionShare"]) for e in entries)
    return max(0.0, min(1.0, total_share)), "gene_level_fallback"


def resolve_site_availability_for_gene(
    gene: str,
    utr_start: int,
    utr_end: int,
    default_site_air: float,
    *,
    site_transcript_id: str = "",
    gene_isoform_ratios: dict[str, float] | None = None,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = None,
    site_isoform_ratios: dict[str, dict[str, float]] | None = None,
    site_owner_keys: tuple[str, ...] | None = None,
) -> tuple[float, str]:
    """Compute site-specific 3'UTR availability u_{g,s} in [0, 1] without double-counting reference DB AIR."""
    site_ov = _lookup_site_isoform_override(gene, utr_start, utr_end, site_transcript_id, site_isoform_ratios)
    if utr_isoform_profiles is not None and gene in utr_isoform_profiles:
        utr_ret, utr_mode = _compute_utr_profile_site_retention(
            utr_isoform_profiles[gene],
            utr_start,
            utr_end,
            site_transcript_id,
            site_owner_keys=site_owner_keys,
        )
        if site_ov is not None:
            if abs(site_ov - utr_ret) > 1e-4:
                raise ValueError(
                    f"Contradictory isoform inputs for {gene} site {utr_start}-{utr_end}: "
                    f"siteIsoformRatios specifies {site_ov:.4f}, whereas utrIsoformProfiles implies marginal retention {utr_ret:.4f}. "
                    "Joint co-occurrence is unidentifiable under conflicting marginals."
                )
            return site_ov, "site_level_isoform_sum"
        return utr_ret, utr_mode

    if site_ov is not None:
        return site_ov, "site_level_isoform_sum"

    if gene_isoform_ratios is not None and gene in gene_isoform_ratios:
        return max(0.0, min(1.0, float(gene_isoform_ratios[gene]))), "gene_level_fallback"

    return max(0.0, min(1.0, float(default_site_air))), "reference_db_default"


def determine_utr_usage_mode(
    conn: sqlite3.Connection,
    *,
    gene_isoform_ratios: dict[str, float] | None = None,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = None,
    site_isoform_ratios: dict[str, dict[str, float]] | None = None,
) -> str:
    bundle = _ec._get_db_binding_site_bundle(conn)
    if bundle["has_sites"] and (utr_isoform_profiles or site_isoform_ratios):
        return "site_level_isoform_sum"
    if gene_isoform_ratios or utr_isoform_profiles or site_isoform_ratios:
        return "gene_level_fallback"
    return "reference_db_default"


def evaluate_family_gene_with_site_usage(
    row: sqlite3.Row | dict[str, Any],
    site_records: list[tuple[str, str, int, int, str, float, float, float, float, float | None]] | None,
    *,
    has_prov: bool = True,
    gene_isoform_ratios: dict[str, float] | None = None,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = None,
    site_isoform_ratios: dict[str, dict[str, float]] | None = None,
    site_owner_keys: tuple[str, ...] | None = None,
    site_records_authoritative: bool = False,
    canonical_name: str | None = None,
    masked_site_keys: set[Any] | None = None,
    physical_site_affinity_overrides: dict[Any, tuple[float, float | None]] | None = None,
) -> tuple[float | None, float | None, float, float, int, str, str, bool, str]:
    """Compute (eff_unadj_cs, eff_weighted, eff_aff, eff_air, active_sites, site_types, utr_span, ratio_applied, usage_mode).

    Applies sample-specific site availability u_{g,s} strictly via TargetScan's exact non-linear site relation
    `WCS = log2(1 + u_{g,s} * (2^CS - 1))` on unadjusted site context_score (c_{f,g,s}), after merging DB and
    FASTA-verified physical sites and applying `masked_site_keys` and `physical_site_affinity_overrides` ONCE.
    """
    gene = str(row["gene_symbol"])
    row_keys = set(row.keys())
    def_types = str(row["site_type_summary"] or "") if has_prov and "site_type_summary" in row_keys else ""
    def_span = str(row["utr_span"] or "") if has_prov and "utr_span" in row_keys else ""
    def_sites = max(1, int(row["site_count"] or 1))
    def_unadj_cs = float(row["context_score"]) if ("context_score" in row_keys and row["context_score"] is not None) else None

    def _equiv_ucs_for_ka_override(old_ucs: float, old_ka: float, new_ka: float, explicit_cs: float | None) -> float:
        if explicit_cs is not None:
            return float(explicit_cs)
        if new_ka <= 1.0001:
            return 0.0
        if old_ka > 1.05 and old_ucs < -1e-4:
            return max(-4.0, min(0.0, float(old_ucs) * (math.log(max(1.0001, new_ka)) / math.log(old_ka))))
        return max(-4.0, min(0.0, -math.log(max(1.0001, new_ka)) / 6.0))

    has_site_input = (
        (site_isoform_ratios is not None and gene in site_isoform_ratios)
        or (utr_isoform_profiles is not None and gene in utr_isoform_profiles)
        or (gene_isoform_ratios is not None and gene in gene_isoform_ratios)
    )
    if site_records and (has_site_input or site_records_authoritative or bool(masked_site_keys) or bool(physical_site_affinity_overrides)):
        eff_site_records = list(site_records)
        used_seq_prof = False
        if utr_isoform_profiles is not None and gene in utr_isoform_profiles and site_owner_keys:
            seq_prof_g = [e_p for e_p in utr_isoform_profiles[gene] if isinstance(e_p.get("verifiedPhysicalDbSitesByOwner"), dict)]
            if seq_prof_g:
                used_seq_prof = True
                dedup_phys_recs: list[tuple[str, str, int, int, str, float, float, float, float, float | None]] = []
                seen_phys_cand: set[tuple[str, int, int, str]] = set()
                guide_owners = [ok_p for ok_p in site_owner_keys if str(ok_p).startswith("guide:")]
                fam_owners = [ok_p for ok_p in site_owner_keys if not str(ok_p).startswith("guide:")]
                cand_guide_names = list(dict.fromkeys(([canonical_name] if canonical_name else []) + [ok_p[6:] for ok_p in guide_owners]))
                eff_guide_nm = cand_guide_names[0] if cand_guide_names else ""
                for e_p in seq_prof_g:
                    tx_cls_p = str(e_p.get("transcriptId") or "")
                    tx_cls_b = tx_cls_p.split(".", 1)[0].strip()
                    tx_aliases_p: list[str] = (
                        [tx_cls_b] if (len(seq_prof_g) == 1 and tx_cls_b and tx_cls_b != tx_cls_p) else []
                    )
                    seq_sha_p = str(e_p.get("utrSequenceSha256") or "").strip().lower()
                    if seq_sha_p:
                        tx_aliases_p.append(f"seqsha256:{seq_sha_p[:16]}")
                        tx_aliases_p.append(f"sha256:{seq_sha_p}")
                    for st_id_p in (e_p.get("sourceTranscriptIds") or ()):
                        if str(st_id_p).strip():
                            tx_aliases_p.append(str(st_id_p).strip())
                    unamb_p = (
                        e_p["unambiguousSourceTranscriptBases"]
                        if "unambiguousSourceTranscriptBases" in e_p
                        else (e_p.get("sourceTranscriptBases") or ())
                    )
                    for sb_id_p in (unamb_p or ()):
                        if str(sb_id_p).strip():
                            tx_aliases_p.append(str(sb_id_p).strip())
                    phys_map_p = e_p.get("verifiedPhysicalDbSitesByOwner") or {}
                    guide_coords_ep = {
                        (int(pr_g["utrStart"]), int(pr_g["utrEnd"]))
                        for ok_g in guide_owners
                        for pr_g in phys_map_p.get(ok_g, ())
                    }
                    merged_p_recs: list[tuple[str, dict[str, Any]]] = []
                    for ok_g in guide_owners:
                        for pr_g in phys_map_p.get(ok_g, ()):
                            merged_p_recs.append((ok_g, pr_g))
                    for ok_f in fam_owners:
                        for pr_f in phys_map_p.get(ok_f, ()):
                            if guide_owners and _ec._is_guide_specific_3prime_compensatory_site(str(pr_f.get("siteType") or "")):
                                continue
                            if (int(pr_f["utrStart"]), int(pr_f["utrEnd"])) not in guide_coords_ep:
                                merged_p_recs.append((ok_f, pr_f))
                    for ot_p, p_rec in merged_p_recs:
                        p_us_i = int(p_rec["utrStart"])
                        p_ue_i = int(p_rec["utrEnd"])
                        p_st_s = str(p_rec["siteType"])
                        corr_aliases = list(tx_aliases_p)
                        if len(seq_prof_g) == 1:
                            for ca_r in (p_rec.get("corroboratingDbAnnotations") or ()):
                                ca_tx = str(ca_r.get("transcriptId") or "").strip()
                                if ca_tx:
                                    corr_aliases.append(ca_tx)
                                    ca_b = ca_tx.split(".", 1)[0]
                                    if ca_b and ca_b != ca_tx:
                                        corr_aliases.append(ca_b)
                        if masked_site_keys and any(
                            _ec._is_site_masked(
                                masked_site_keys,
                                g_chk,
                                gene,
                                p_us_i,
                                p_ue_i,
                                tx_cls=tx_cls_p or tx_cls_b,
                                tx_aliases=corr_aliases or None,
                            )
                            for g_chk in (cand_guide_names or ([eff_guide_nm] if eff_guide_nm else []))
                        ):
                            continue
                        pk_c = (tx_cls_b, p_us_i, p_ue_i, p_st_s)
                        if pk_c in seen_phys_cand:
                            continue
                        seen_phys_cand.add(pk_c)
                        p_ucs = float(p_rec["adoptedContextScore"])
                        p_air = float(p_rec["adoptedDefaultAir"])
                        p_ka = float(p_rec["adoptedKaRel"])
                        p_lnkd = p_rec.get("adoptedLnKd")
                        if physical_site_affinity_overrides:
                            ov_phys = None
                            for g_chk in (cand_guide_names or ([eff_guide_nm] if eff_guide_nm else [])):
                                ov_phys = _lookup_site_affinity_override(
                                    physical_site_affinity_overrides,
                                    gene,
                                    tx_cls_p or tx_cls_b,
                                    ot_p if ot_p.startswith("guide:") else f"guide:{g_chk}",
                                    g_chk,
                                    p_us_i,
                                    p_ue_i,
                                    tx_aliases=corr_aliases or None,
                                )
                                if ov_phys is not None:
                                    break
                            if ov_phys is not None:
                                old_ka_p = p_ka
                                p_ka = float(ov_phys[0])
                                p_ucs = _equiv_ucs_for_ka_override(p_ucs, old_ka_p, p_ka, ov_phys[1])
                        dedup_phys_recs.append(
                            (
                                gene,
                                tx_cls_p,
                                p_us_i,
                                p_ue_i,
                                p_st_s,
                                p_ucs,
                                _ec.compute_weighted_cs_from_air(p_ucs, p_air),
                                p_air,
                                p_ka,
                                float(p_lnkd) if p_lnkd is not None else None,
                            )
                        )
                eff_site_records = dedup_phys_recs
        if not eff_site_records:
            return (0.0, 0.0, 0.0, 0.0, 0, "", "", True, "site_level_empty_after_sequence_or_mask")
        if not used_seq_prof:
            if not (utr_isoform_profiles is not None and gene in utr_isoform_profiles):
                distinct_tx_ids = {str(sr_t[1] or "").strip() for sr_t in eff_site_records if str(sr_t[1] or "").strip()}
                if len(distinct_tx_ids) > 1:
                    rep_tx_row = str(row["representative_transcript_id"] or "").strip() if ("representative_transcript_id" in row_keys) else ""
                    if rep_tx_row and rep_tx_row in distinct_tx_ids:
                        chosen_tx_id = rep_tx_row
                    else:
                        tx_sums: dict[str, float] = {}
                        for sr_t in eff_site_records:
                            tk_t = str(sr_t[1] or "").strip()
                            if tk_t:
                                tx_sums[tk_t] = tx_sums.get(tk_t, 0.0) + float(sr_t[6])
                        chosen_tx_id = min(tx_sums, key=lambda k_x: (tx_sums[k_x], k_x))
                    eff_site_records = [sr_t for sr_t in eff_site_records if str(sr_t[1] or "").strip() in {"", chosen_tx_id}]
            # P2-02: Apply `masked_site_keys` and `physical_site_affinity_overrides` (including `kaRel`-only overrides!)
            # to non-FASTA DB site records so Reverse MiRAGE without custom FASTA honors masks & overrides identically!
            if masked_site_keys or physical_site_affinity_overrides:
                db_guide_cands = list(
                    dict.fromkeys(
                        ([canonical_name] if canonical_name else [])
                        + [str(ok_d)[6:] for ok_d in (site_owner_keys or ()) if str(ok_d).startswith("guide:")]
                    )
                )
                filtered_db_recs: list[tuple[Any, ...]] = []
                for sr_d in eff_site_records:
                    g_d, tx_d, us_d, ue_d, st_d, ucs_d, wcs_d, air_d, ka_d, lnkd_d = sr_d[:10]
                    tx_f_d = str(tx_d or "").strip()
                    tx_b_d = tx_f_d.split(".", 1)[0] if tx_f_d else ""
                    tx_al_d = [tx_b_d] if (tx_b_d and tx_b_d != tx_f_d) else None
                    if masked_site_keys and db_guide_cands and any(
                        _ec._is_site_masked(masked_site_keys, gc_d, gene, int(us_d), int(ue_d), tx_cls=tx_f_d or tx_b_d, tx_aliases=tx_al_d)
                        for gc_d in db_guide_cands
                    ):
                        continue
                    eff_ucs_d = float(ucs_d)
                    eff_ka_d = float(ka_d)
                    if physical_site_affinity_overrides and db_guide_cands:
                        ov_d = None
                        for gc_d in db_guide_cands:
                            ov_d = _lookup_site_affinity_override(
                                physical_site_affinity_overrides,
                                gene,
                                tx_f_d or tx_b_d,
                                f"guide:{gc_d}",
                                gc_d,
                                int(us_d),
                                int(ue_d),
                                tx_aliases=tx_al_d,
                            )
                            if ov_d is not None:
                                break
                        if ov_d is not None:
                            old_ka_d = eff_ka_d
                            eff_ka_d = float(ov_d[0])
                            eff_ucs_d = _equiv_ucs_for_ka_override(eff_ucs_d, old_ka_d, eff_ka_d, ov_d[1])
                    filtered_db_recs.append(
                        (
                            g_d,
                            tx_d,
                            int(us_d),
                            int(ue_d),
                            st_d,
                            eff_ucs_d,
                            _ec.compute_weighted_cs_from_air(eff_ucs_d, float(air_d)),
                            float(air_d),
                            eff_ka_d,
                            lnkd_d,
                        )
                    )
                eff_site_records = filtered_db_recs
                if not eff_site_records:
                    return (0.0, 0.0, 0.0, 0.0, 0, "", "", True, "site_level_empty_after_sequence_or_mask")
        eff_unadj_sum = 0.0
        eff_w_sum = 0.0
        abs_c_sum = 0.0
        weighted_air_num = 0.0
        air_list: list[float] = []
        active_types: list[str] = []
        active_spans: list[str] = []
        active_cnt = 0
        modes_seen: set[str] = set()
        for _g, _tx, us, ue, stype, unadj_cs, _wcs_db, def_air, _ka_rel, _ln_kd in eff_site_records:
            u_gs, smode = resolve_site_availability_for_gene(
                gene,
                us,
                ue,
                def_air,
                site_transcript_id=_tx,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=utr_isoform_profiles,
                site_isoform_ratios=site_isoform_ratios,
                site_owner_keys=site_owner_keys,
            )
            modes_seen.add(smode)
            eff_w_sum += _ec.compute_weighted_cs_from_air(unadj_cs, u_gs)
            c_mag = abs(unadj_cs)
            abs_c_sum += c_mag
            weighted_air_num += c_mag * u_gs
            air_list.append(u_gs)
            if u_gs > _ec.ACTIVE_SITE_AVAILABILITY_MIN:
                eff_unadj_sum += float(unadj_cs)
                active_cnt += 1
                if stype:
                    active_types.append(stype)
                if ue > 0:
                    active_spans.append(f"{us}-{ue}")
        eff_air = (weighted_air_num / abs_c_sum) if abs_c_sum > 1e-12 else (sum(air_list) / max(1, len(air_list)))
        eff_aff = max(0.0, -eff_w_sum)
        mode_out = "site_level_isoform_sum" if "site_level_isoform_sum" in modes_seen else "gene_level_fallback"
        return (
            eff_unadj_sum,
            eff_w_sum,
            eff_aff,
            eff_air,
            max(0, active_cnt),
            ";".join(active_types[:8]) if active_types else def_types,
            ";".join(active_spans[:8]) if active_spans else def_span,
            True,
            mode_out,
        )

    eff_gene_ratios = gene_isoform_ratios
    if utr_isoform_profiles is not None and gene in utr_isoform_profiles:
        tot_u = max(0.0, min(1.0, math.fsum(float(e["expressionShare"]) for e in utr_isoform_profiles[gene])))
        eff_gene_ratios = {**(gene_isoform_ratios or {}), gene: tot_u}

    eff_w, eff_aff, eff_air, applied = _ec.compute_effective_target_score_and_affinity(
        row,
        eff_gene_ratios,
        has_prov=has_prov,
    )
    return (
        def_unadj_cs,
        eff_w,
        eff_aff,
        eff_air,
        def_sites if eff_aff > 1e-9 else 0,
        def_types,
        def_span,
        applied,
        "gene_level_fallback" if applied else "reference_db_default",
    )


def _auto_scan_utr_profiles_for_guide(
    conn: sqlite3.Connection,
    site_bundle: dict[str, Any],
    canonical_name: str,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None,
    expressed_genes: set[str],
    *,
    gene_isoform_ratios: dict[str, float] | None = None,
    site_isoform_ratios: dict[str, dict[str, float]] | None = None,
    masked_site_keys: set[Any] | None = None,
    physical_site_affinity_overrides: dict[Any, tuple[float, float | None]] | None = None,
) -> tuple[list[TargetCandidate], list[tuple[str, str, int, int, str, float, float, float]]]:
    """Scan sequence-backed `utr_isoform_profiles` for de novo and reclassified canonical sites of `canonical_name`."""
    if not utr_isoform_profiles or not expressed_genes:
        return [], []
    has_any_seq = any(
        str(e_u.get("sequence") or "")
        for gk_u, el_u in utr_isoform_profiles.items()
        if gk_u in expressed_genes
        for e_u in el_u
    )
    if not has_any_seq:
        return [], []
    seq_row = conn.execute("SELECT sequence FROM mirna_catalog WHERE canonical_name = ?", (canonical_name,)).fetchone()
    if seq_row is None or not str(seq_row[0] or "").strip():
        return [], []
    m_seq = str(seq_row[0]).strip()
    local_profiles = utr_isoform_profiles
    reclass_local: dict[tuple[str, str], list[tuple[str, int, int, str, str]]] = {}
    if site_bundle.get("has_sites") and any(
        str(e_u.get("sequence") or "") and not isinstance(e_u.get("verifiedDbSitesByOwner"), dict)
        for el_u in local_profiles.values()
        for e_u in el_u
    ):
        local_profiles = {gk_u: [dict(e_u) for e_u in el_u] for gk_u, el_u in local_profiles.items()}
        synth_m = {
            gk_u: {"classObjects": [dict(e_u, classIndex=i_u) for i_u, e_u in enumerate(el_u)]}
            for gk_u, el_u in local_profiles.items()
            if any(str(e_u.get("sequence") or "") for e_u in el_u)
        }
        _ec._annotate_verified_db_sites_on_utr_profiles(
            conn, site_bundle, local_profiles, synth_m, reclassified_out=reclass_local
        )
    fams_g = _ec.target_families_for_mirna(conn, canonical_name)
    owner_keys = [f"guide:{canonical_name}"] + [f"fam:{fk}" for fk in fams_g]
    utr_entries_sc: list[dict[str, str]] = []
    existing_ivs_by_g: dict[str, list[tuple[str, int, int]]] = {}
    reclass_ivs_by_g: dict[str, list[tuple[str, int, int, str, str]]] = {}
    aliases_by_gene_tx: dict[tuple[str, str], list[str]] = {}
    aliases_by_gene_all: dict[str, list[str]] = {}
    for gk_u, el_u in sorted(local_profiles.items()):
        if gk_u not in expressed_genes:
            continue
        for e_u in el_u:
            seq_s = str(e_u.get("sequence") or "")
            if not seq_s:
                continue
            tx_id_u = str(e_u.get("transcriptId") or "")
            tx_b_u = tx_id_u.split(".", 1)[0] if tx_id_u else ""
            utr_entries_sc.append({"gene": gk_u, "transcriptId": tx_id_u, "sequence": seq_s})
            al_list: list[str] = [tx_id_u] if tx_id_u else []
            if tx_b_u and tx_b_u not in al_list:
                al_list.append(tx_b_u)
            sh_u = str(e_u.get("utrSequenceSha256") or "").strip().lower()
            if sh_u:
                al_list.append(f"seqsha256:{sh_u[:16]}")
                al_list.append(f"sha256:{sh_u}")
            al_list.extend(str(s_x) for s_x in (e_u.get("sourceTranscriptIds") or ()) if str(s_x))
            unamb_u = (
                e_u["unambiguousSourceTranscriptBases"]
                if "unambiguousSourceTranscriptBases" in e_u
                else (e_u.get("sourceTranscriptBases") or ())
            )
            al_list.extend(str(s_b) for s_b in (unamb_u or ()) if str(s_b))
            aliases_by_gene_tx[(gk_u, tx_id_u)] = al_list
            if tx_b_u:
                aliases_by_gene_tx.setdefault((gk_u, tx_b_u), al_list)
            if len(el_u) == 1:
                aliases_by_gene_all[gk_u] = al_list
            phys_map = e_u.get("verifiedPhysicalDbSitesByOwner") or {}
            for ok_x in owner_keys:
                for pr_x in phys_map.get(ok_x, ()):
                    iv_t = (tx_b_u, int(pr_x["utrStart"]), int(pr_x["utrEnd"]))
                    dst_iv = existing_ivs_by_g.setdefault(gk_u, [])
                    if iv_t not in dst_iv:
                        dst_iv.append(iv_t)
            rc_map = e_u.get("reclassifiedDbSitesByOwner") or {}
            for ok_x in owner_keys:
                for rc_item in rc_map.get(ok_x, ()):
                    rc_t = (str(rc_item[0]), int(rc_item[1]), int(rc_item[2]), str(rc_item[3]), str(rc_item[4]))
                    dst_rc = reclass_ivs_by_g.setdefault(gk_u, [])
                    if rc_t not in dst_rc:
                        dst_rc.append(rc_t)
                for rc_item2 in reclass_local.get((ok_x, gk_u), ()):
                    if rc_item2 not in reclass_ivs_by_g.setdefault(gk_u, []):
                        reclass_ivs_by_g[gk_u].append(rc_item2)
    if not utr_entries_sc:
        return [], []
    sc_cands, sc_sites, _ = _ec.scan_utr_sequences_for_mirna_sites(
        canonical_name,
        m_seq,
        utr_entries_sc,
        expressed_genes,
        gene_isoform_ratios=gene_isoform_ratios,
        utr_isoform_profiles=local_profiles,
        site_isoform_ratios=site_isoform_ratios,
        existing_intervals_by_gene=existing_ivs_by_g,
        reclassified_intervals_by_gene=reclass_ivs_by_g,
    )
    if (masked_site_keys or physical_site_affinity_overrides) and sc_sites:
        kept_sites: list[tuple[str, str, int, int, str, float, float, float]] = []
        kept_genes_w: dict[str, list[tuple[float, float, str, int, int, float]]] = {}
        for st_tup in sc_sites:
            gn_s, tx_s, us_s, ue_s, stype_s, ucs_s, dair_s, ka_s = st_tup[:8]
            tx_f_s = str(tx_s or "").strip()
            tx_b_s = tx_f_s.split(".", 1)[0] if tx_f_s else ""
            al_sc = aliases_by_gene_tx.get((gn_s, tx_f_s)) or aliases_by_gene_tx.get((gn_s, tx_b_s)) or aliases_by_gene_all.get(gn_s)
            if masked_site_keys and _ec._is_site_masked(
                masked_site_keys,
                canonical_name,
                gn_s,
                int(us_s),
                int(ue_s),
                tx_cls=tx_f_s or tx_b_s,
                tx_aliases=al_sc,
            ):
                continue
            eff_ucs_s = float(ucs_s)
            eff_ka_s = float(ka_s)
            if physical_site_affinity_overrides:
                ov_sc = _lookup_site_affinity_override(
                    physical_site_affinity_overrides,
                    gn_s,
                    tx_f_s or tx_b_s,
                    f"guide:{canonical_name}",
                    canonical_name,
                    int(us_s),
                    int(ue_s),
                    tx_aliases=al_sc,
                )
                if ov_sc is not None:
                    eff_ka_s = float(ov_sc[0])
                    if ov_sc[1] is not None:
                        eff_ucs_s = float(ov_sc[1])
            kept_sites.append((gn_s, tx_s, int(us_s), int(ue_s), str(stype_s), round(eff_ucs_s, 6), float(dair_s), round(eff_ka_s, 8)))
            u_av, _ = resolve_site_availability_for_gene(
                gn_s,
                int(us_s),
                int(ue_s),
                float(dair_s),
                site_transcript_id=tx_f_s,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=local_profiles,
                site_isoform_ratios=site_isoform_ratios,
            )
            kept_genes_w.setdefault(gn_s, []).append(
                (eff_ucs_s, _ec.compute_weighted_cs_from_air(eff_ucs_s, u_av), str(stype_s), int(us_s), int(ue_s), u_av)
            )
        sc_sites = kept_sites
        rebuilt_cands: list[TargetCandidate] = []
        for c_orig in sc_cands:
            kw_l = kept_genes_w.get(c_orig.gene_symbol)
            if not kw_l:
                continue
            abs_c_kw = math.fsum(abs(x[0]) for x in kw_l)
            mean_air_kw = (
                math.fsum(abs(x[0]) * x[5] for x in kw_l) / abs_c_kw
                if abs_c_kw > 1e-12
                else math.fsum(x[5] for x in kw_l) / len(kw_l)
            )
            rebuilt_cands.append(
                _ec.TargetCandidate(
                    gene_symbol=c_orig.gene_symbol,
                    targetscan_family=c_orig.targetscan_family,
                    context_score=math.fsum(x[0] for x in kw_l),
                    context_score_percentile=c_orig.context_score_percentile,
                    weighted_context_score=math.fsum(x[1] for x in kw_l),
                    weighted_context_score_percentile=c_orig.weighted_context_score_percentile,
                    prediction_rank=c_orig.prediction_rank,
                    site_count=len(kw_l),
                    representative_transcript_id=c_orig.representative_transcript_id,
                    site_type_summary=";".join(x[2] for x in kw_l[:8]),
                    utr_span=";".join(f"{x[3]}-{x[4]}" for x in kw_l[:8]),
                    mean_isoform_ratio=round(mean_air_kw, 4),
                )
            )
        sc_cands = rebuilt_cands
    return sc_cands, sc_sites


def load_candidates(
    conn: sqlite3.Connection,
    canonical_name: str,
    gene_ranks: dict[str, int],
    mrna_profile: dict[str, dict[str, Any]] | None = None,
    gene_isoform_ratios: dict[str, float] | None = None,
    *,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = None,
    site_isoform_ratios: dict[str, dict[str, float]] | None = None,
    extra_candidates: list[TargetCandidate] | None = None,
    skip_db_candidates: bool = False,
    masked_site_keys: set[Any] | None = None,
    physical_site_affinity_overrides: dict[Any, tuple[float, float | None]] | None = None,
    auto_scan_utr_sequences: bool = True,
) -> list[TargetCandidate]:
    """Load TargetScan candidates ordered 1st by cumulative multi-site score, 2nd by mRNA molecule rank."""
    families = [] if skip_db_candidates else _ec.target_families_for_mirna(conn, canonical_name)
    rows: list[Any] = []
    has_prov = _ec._target_prediction_has_provenance(conn)
    site_bundle = (
        _ec._get_db_binding_site_bundle(conn)
        if not skip_db_candidates
        else {"has_sites": False, "has_guide_sites": False, "by_family": {}, "by_family_gene": {}, "by_guide": {}, "by_guide_gene": {}}
    )
    if (
        utr_isoform_profiles is not None
        and site_bundle.get("has_sites")
        and any(
            str(e_u.get("sequence") or "") and not isinstance(e_u.get("verifiedPhysicalDbSitesByOwner"), dict)
            for gk_u, el_u in utr_isoform_profiles.items()
            if gk_u in gene_ranks
            for e_u in el_u
        )
    ):
        utr_isoform_profiles = {gk_u: [dict(e_u) for e_u in el_u] for gk_u, el_u in utr_isoform_profiles.items()}
        synth_m_lc = {
            gk_u: {"classObjects": [dict(e_u, classIndex=i_u) for i_u, e_u in enumerate(el_u)]}
            for gk_u, el_u in utr_isoform_profiles.items()
            if gk_u in gene_ranks and any(str(e_u.get("sequence") or "") for e_u in el_u)
        }
        if synth_m_lc:
            _ec._annotate_verified_db_sites_on_utr_profiles(conn, site_bundle, utr_isoform_profiles, synth_m_lc)
    if families:
        placeholders = ",".join("?" for _ in families)
        prov_select = (
            ", representative_transcript_id, site_type_summary, utr_span, mean_isoform_ratio"
            if has_prov
            else ""
        )
        rows = list(
            conn.execute(
                f"""
                SELECT targetscan_family, gene_symbol, context_score, context_score_percentile,
                       weighted_context_score, weighted_context_score_percentile, site_count{prov_select}
                FROM target_prediction
                WHERE targetscan_family IN ({placeholders})
                """,
                families,
            ).fetchall()
        )

    # Synthesize candidate rows for guide-specific targets (e.g. paralog-isolated 3'-compensatory `-2`/`-3` targets in
    # `target_guide_binding_site`) when `target_prediction` excludes family-wide 3'-compensatory leakage.
    if not skip_db_candidates and site_bundle.get("has_guide_sites") and canonical_name in (site_bundle.get("by_guide") or {}):
        covered_pred_genes = {str(r["gene_symbol"]) for r in rows}
        by_gg_cand = site_bundle.get("by_guide_gene") or {}
        default_fam_lbl = families[0] if families else f"guide:{canonical_name}"
        guide_genes_sorted = sorted({str(gr[0]) for gr in site_bundle["by_guide"][canonical_name]})
        for g_only in guide_genes_sorted:
            if g_only in covered_pred_genes or g_only not in gene_ranks:
                continue
            g_site_rows = by_gg_cand.get((canonical_name, g_only), [])
            if not g_site_rows:
                continue
            sum_ucs = math.fsum(float(sr[5]) for sr in g_site_rows)
            sum_wcs = math.fsum(float(sr[6]) for sr in g_site_rows)
            abs_ucs_g = math.fsum(abs(float(sr[5])) for sr in g_site_rows)
            mean_air_g = (
                math.fsum(abs(float(sr[5])) * float(sr[7]) for sr in g_site_rows) / abs_ucs_g
                if abs_ucs_g > 1e-12
                else math.fsum(float(sr[7]) for sr in g_site_rows) / max(1, len(g_site_rows))
            )
            rows.append(
                {
                    "targetscan_family": default_fam_lbl,
                    "gene_symbol": g_only,
                    "context_score": sum_ucs,
                    "context_score_percentile": None,
                    "weighted_context_score": sum_wcs,
                    "weighted_context_score_percentile": None,
                    "site_count": len(g_site_rows),
                    "representative_transcript_id": str(g_site_rows[0][1] or ""),
                    "site_type_summary": ";".join(str(sr[4]) for sr in g_site_rows[:8] if sr[4]),
                    "utr_span": ";".join(f"{int(sr[2])}-{int(sr[3])}" for sr in g_site_rows[:8] if int(sr[3]) > 0),
                    "mean_isoform_ratio": mean_air_g,
                }
            )

    def _filter_and_override_site_recs(
        gene_sym: str,
        raw_s_recs: list[Any],
    ) -> tuple[list[Any], bool]:
        if not raw_s_recs or (not masked_site_keys and not physical_site_affinity_overrides):
            return raw_s_recs, False
        changed = False
        kept_recs: list[Any] = []
        for sr in raw_s_recs:
            gn_r, tx_r, us_r, ue_r, st_r, ucs_r, wcs_r, dair_r, ka_r, lnkd_r = sr[:10]
            tx_full_r = str(tx_r or "").strip()
            tx_base_r = tx_full_r.split(".", 1)[0] if tx_full_r else ""
            tx_al_r = [tx_base_r] if tx_base_r and tx_base_r != tx_full_r else None
            if masked_site_keys and _ec._is_site_masked(
                masked_site_keys,
                canonical_name,
                gene_sym,
                int(us_r),
                int(ue_r),
                tx_cls=tx_full_r or tx_base_r,
                tx_aliases=tx_al_r,
            ):
                changed = True
                continue
            if physical_site_affinity_overrides:
                ov_r = _lookup_site_affinity_override(
                    physical_site_affinity_overrides,
                    gene_sym,
                    tx_full_r or tx_base_r,
                    f"guide:{canonical_name}",
                    canonical_name,
                    int(us_r),
                    int(ue_r),
                    tx_aliases=tx_al_r,
                )
                if ov_r is not None:
                    ka_r = float(ov_r[0])
                    if ov_r[1] is not None:
                        ucs_r = float(ov_r[1])
                        wcs_r = _ec.compute_weighted_cs_from_air(ucs_r, float(dair_r))
                    changed = True
            kept_recs.append((gn_r, tx_r, us_r, ue_r, st_r, ucs_r, wcs_r, dair_r, ka_r, lnkd_r))
        return kept_recs, changed

    best_by_gene: dict[
        str, tuple[tuple[float, float, float, int], dict[str, Any], float | None, float, int, str, str]
    ] = {}
    for row in rows:
        gene = str(row["gene_symbol"])
        if gene not in gene_ranks:
            continue
        fam_str = str(row["targetscan_family"])
        had_raw_sites = False
        site_recs_modified = False
        if site_bundle["has_sites"]:
            s_recs_raw, had_raw_sites = _ec._resolve_canonical_guide_gene_db_site_records(
                site_bundle, canonical_name, (fam_str,), gene
            )
            if had_raw_sites and not s_recs_raw:
                # Sibling-paralog 3'-compensatory-only gene (`-2`/`-3` not owned by `canonical_name`): exclude cleanly!
                continue
            s_recs, site_recs_modified = _filter_and_override_site_recs(gene, s_recs_raw)
            if had_raw_sites and not s_recs:
                # Every binding site on `(canonical_name, gene)` was explicitly masked out!
                continue
            if had_raw_sites and len(s_recs) != len(
                (site_bundle.get("by_family_gene") or {}).get((fam_str, gene), ())
            ):
                site_recs_modified = True
        else:
            s_recs = None

        if not had_raw_sites and masked_site_keys:
            raw_span_str = str(row["utr_span"] or "") if (has_prov and "utr_span" in set(row.keys())) else ""
            span_ivs: list[tuple[int, int]] = []
            for sp_tok in raw_span_str.split(";"):
                if "-" in sp_tok:
                    p_a, p_b = sp_tok.split("-", 1)
                    if p_a.strip().isdigit() and p_b.strip().isdigit():
                        span_ivs.append((int(p_a.strip()), int(p_b.strip())))
            if not span_ivs:
                span_ivs = [(1, 1)]
            rep_tx_m = str(row["representative_transcript_id"] or "") if has_prov else ""
            rep_tx_b = rep_tx_m.split(".", 1)[0] if rep_tx_m else ""
            if all(
                _ec._is_site_masked(
                    masked_site_keys,
                    canonical_name,
                    gene,
                    iv_s,
                    iv_e,
                    tx_cls=rep_tx_m or rep_tx_b,
                    tx_aliases=[rep_tx_b] if rep_tx_b and rep_tx_b != rep_tx_m else None,
                )
                for iv_s, iv_e in span_ivs
            ):
                continue

        guide_has_specific_tgbs = bool(
            site_bundle.get("has_guide_sites") and (canonical_name, gene) in (site_bundle.get("by_guide_gene") or {})
        )
        (
            eff_unadj_cs,
            eff_weighted,
            eff_aff,
            eff_air,
            eff_sites,
            eff_types,
            eff_span,
            ratio_applied,
            _usage_mode,
        ) = _ec.evaluate_family_gene_with_site_usage(
            row,
            s_recs if s_recs else None,
            has_prov=has_prov,
            gene_isoform_ratios=gene_isoform_ratios,
            utr_isoform_profiles=utr_isoform_profiles,
            site_isoform_ratios=site_isoform_ratios,
            site_owner_keys=(f"guide:{canonical_name}", f"fam:{fam_str}"),
            site_records_authoritative=bool(s_recs and (site_recs_modified or guide_has_specific_tgbs)),
            canonical_name=canonical_name,
            masked_site_keys=masked_site_keys,
            physical_site_affinity_overrides=physical_site_affinity_overrides,
        )
        if ratio_applied:
            if eff_aff <= 1e-9 or eff_sites <= 0:
                continue
            row_dict = {
                "targetscan_family": fam_str,
                "context_score": eff_unadj_cs if eff_unadj_cs is not None else row["context_score"],
                "context_score_percentile": row["context_score_percentile"],
                "weighted_context_score": eff_weighted,
                "weighted_context_score_percentile": row["weighted_context_score_percentile"],
                "site_count": max(1, eff_sites),
                "representative_transcript_id": row["representative_transcript_id"] if has_prov else "",
            }
            score_key = _ec.row_target_score_tuple(row_dict)
        else:
            row_dict = {
                "targetscan_family": fam_str,
                "context_score": row["context_score"],
                "context_score_percentile": row["context_score_percentile"],
                "weighted_context_score": row["weighted_context_score"],
                "weighted_context_score_percentile": row["weighted_context_score_percentile"],
                "site_count": int(row["site_count"] or 1),
                "representative_transcript_id": row["representative_transcript_id"] if has_prov else "",
            }
            score_key = _ec.row_target_score_tuple(row)
        existing = best_by_gene.get(gene)
        if existing is None or (score_key, fam_str) < (
            existing[0],
            str(existing[1]["targetscan_family"]),
        ):
            best_by_gene[gene] = (
                score_key,
                row_dict,
                eff_weighted,
                eff_air,
                max(1, eff_sites),
                eff_types,
                eff_span,
            )

    eff_extra_candidates = list(extra_candidates) if extra_candidates else []
    if auto_scan_utr_sequences and extra_candidates is None and not skip_db_candidates and utr_isoform_profiles:
        auto_cands_lc, _ = _ec._auto_scan_utr_profiles_for_guide(
            conn,
            site_bundle,
            canonical_name,
            utr_isoform_profiles,
            set(gene_ranks.keys()),
            gene_isoform_ratios=gene_isoform_ratios,
            site_isoform_ratios=site_isoform_ratios,
            masked_site_keys=masked_site_keys,
            physical_site_affinity_overrides=physical_site_affinity_overrides,
        )
        if auto_cands_lc:
            eff_extra_candidates.extend(auto_cands_lc)

    if eff_extra_candidates:
        for ec in eff_extra_candidates:
            gene = str(ec.gene_symbol)
            if gene not in gene_ranks:
                continue
            ec_dict = {
                "targetscan_family": ec.targetscan_family,
                "context_score": ec.context_score,
                "context_score_percentile": ec.context_score_percentile,
                "weighted_context_score": ec.weighted_context_score,
                "weighted_context_score_percentile": ec.weighted_context_score_percentile,
                "site_count": max(1, int(ec.site_count or 1)),
                "representative_transcript_id": ec.representative_transcript_id,
            }
            skey = _ec.candidate_score_tuple(ec)
            existing = best_by_gene.get(gene)
            if existing is not None and str(ec.targetscan_family).startswith("exp:"):
                prev_rdict = dict(existing[1])
                prev_w = float(existing[2] if existing[2] is not None else (prev_rdict.get("weighted_context_score") or 0.0))
                add_w = float(ec.weighted_context_score or 0.0)
                new_w = prev_w + add_w
                prev_c = float(prev_rdict.get("context_score") or prev_w)
                add_c = float(ec.context_score if ec.context_score is not None else add_w)
                new_scnt = int(existing[4]) + max(1, int(ec.site_count or 1))
                prev_rdict["weighted_context_score"] = new_w
                prev_rdict["context_score"] = prev_c + add_c
                prev_rdict["site_count"] = new_scnt
                new_skey = _ec.row_target_score_tuple(prev_rdict)
                merged_types = (
                    f"{existing[5]};{ec.site_type_summary}"
                    if existing[5] and ec.site_type_summary and ec.site_type_summary not in existing[5]
                    else (existing[5] or ec.site_type_summary)
                )
                merged_span = (
                    f"{existing[6]};{ec.utr_span}"
                    if existing[6] and ec.utr_span
                    else (existing[6] or ec.utr_span)
                )
                best_by_gene[gene] = (
                    new_skey,
                    prev_rdict,
                    new_w,
                    float(existing[3]),
                    new_scnt,
                    merged_types,
                    merged_span,
                )
            elif existing is None or (skey, str(ec.targetscan_family)) < (
                existing[0],
                str(existing[1]["targetscan_family"]),
            ):
                best_by_gene[gene] = (
                    skey,
                    ec_dict,
                    ec.weighted_context_score,
                    float(ec.mean_isoform_ratio),
                    max(1, int(ec.site_count or 1)),
                    ec.site_type_summary,
                    ec.utr_span,
                )

    ranked_rows = []
    for gene, (score_key, rdict, eff_weighted, eff_air, eff_sites, eff_types, eff_span) in best_by_gene.items():
        first_mol_rank = gene_ranks[gene]
        if mrna_profile is not None:
            mol_ids = mrna_profile.get(gene, {}).get("molecule_ids") or []
            first_mol_rank = (int(mol_ids[0]) + 1) if mol_ids else (10**12 + gene_ranks[gene])
        ranked_rows.append((*score_key, first_mol_rank, gene, rdict, eff_weighted, eff_air, eff_sites, eff_types, eff_span))
    ranked_rows.sort()

    candidates: list[TargetCandidate] = []
    for idx, (*_, gene, rdict, eff_weighted, eff_air, eff_sites, eff_types, eff_span) in enumerate(ranked_rows, start=1):
        candidates.append(
            _ec.TargetCandidate(
                gene_symbol=gene,
                targetscan_family=str(rdict["targetscan_family"]),
                context_score=rdict["context_score"],
                context_score_percentile=rdict["context_score_percentile"],
                weighted_context_score=eff_weighted,
                weighted_context_score_percentile=rdict["weighted_context_score_percentile"],
                prediction_rank=idx,
                site_count=int(eff_sites),
                representative_transcript_id=str(rdict.get("representative_transcript_id") or ""),
                site_type_summary=eff_types,
                utr_span=eff_span,
                mean_isoform_ratio=round(eff_air, 4),
            )
        )
    return candidates

