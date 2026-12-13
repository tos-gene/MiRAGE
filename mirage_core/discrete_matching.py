"""Discrete 1:1 Gale-Shapley Stable Deferred-Acceptance (`stable_da`) and greedy rank-coupled matching."""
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
    'build_candidate_molecules',
    'build_family_molecule_schedule',
    'count_blocking_pairs_1to1',
    'match_row',
    'molecule_acceptance_quality',
    'run_greedy_matching',
    'run_stable_da_matching',
]

def molecule_acceptance_quality(
    score_tuple: tuple[float, float, float, int],
    applicant_id: int,
) -> tuple[float, float, float, int, int]:
    """Receiver-side (mRNA molecule) acceptance priority: cumulative TargetScan score, then miRNA molecule rank."""
    primary, secondary, neg_pct, neg_sites = score_tuple
    return (-primary, -secondary, -neg_pct, -neg_sites, -applicant_id)


def build_candidate_molecules(
    candidates: list[TargetCandidate],
    mrna_profile: dict[str, dict[str, Any]],
) -> list[tuple[tuple[float, float, float, int], int, TargetCandidate]]:
    """Expand gene-level candidates into 1-by-1 ranked mRNA molecules.

    Ordering:
    1. Cumulative multi-site TargetScan score within the gene (strongest first).
    2. Individual virtual mRNA molecule dynamic rank (highest rank / smallest mol_id first).
    """
    expanded: list[tuple[tuple[float, float, float, int], int, TargetCandidate]] = []
    for candidate in candidates:
        state = mrna_profile.get(candidate.gene_symbol)
        if not state:
            continue
        mol_ids = state.get("molecule_ids")
        if mol_ids is None:
            continue
        score_key = _ec.candidate_score_tuple(candidate)
        for mol_id in mol_ids:
            expanded.append((score_key, int(mol_id), candidate))
    expanded.sort(key=lambda item: (item[0], item[1]))
    return expanded


def match_row(
    rank: int,
    canonical: str,
    selected: TargetCandidate,
    mrna_molecule_rank: int,
    gene_ranks: dict[str, int],
) -> dict[str, Any]:
    return {
        "miRNA_rank": rank,
        "miRNA": canonical,
        "Gene_Symbol": selected.gene_symbol,
        "mRNA_molecule_rank": mrna_molecule_rank,
        "mRNA_expression_rank": gene_ranks[selected.gene_symbol],
        "TargetScan_family": selected.targetscan_family,
        "TargetScan_site_count": int(selected.site_count or 1),
        "TargetScan_candidate_rank": selected.prediction_rank,
        "Representative_Transcript_ID": selected.representative_transcript_id,
        "TargetScan_site_types": selected.site_type_summary,
        "TargetScan_utr_span": selected.utr_span,
        "Isoform_usage_ratio": selected.mean_isoform_ratio,
    }


def build_family_molecule_schedule(
    candidates: list[TargetCandidate],
    mrna_profile: dict[str, dict[str, Any]],
    total_mrna_molecules: int,
    rank_coupling_beta: float = DEFAULT_RANK_COUPLING_BETA,
) -> tuple[Any, Any, list[TargetCandidate], Any]:
    """Build molecule-level preference schedule for a TargetScan family (NumPy-accelerated when available)."""
    beta = max(0.0, float(rank_coupling_beta))
    inv_n_mrna = 1.0 / max(1, total_mrna_molecules)
    aff_list: list[float] = []
    for cand in candidates:
        raw_w = (
            cand.weighted_context_score
            if cand.weighted_context_score is not None
            else (cand.context_score or 0.0)
        )
        aff_list.append(max(0.0, -float(raw_w)))

    if _ec.HAS_NUMPY and beta > 0.0:
        mol_chunks = []
        cidx_chunks = []
        util_chunks = []
        for c_idx, cand in enumerate(candidates):
            aff = aff_list[c_idx]
            if aff <= 0.0:
                continue
            state = mrna_profile.get(cand.gene_symbol)
            mids = state.get("molecule_ids") if state else None
            if not mids:
                continue
            vc = len(mids)
            mids_arr = _ec.np.asarray(mids, dtype=_ec.np.int32)
            k_arr = _ec.np.arange(vc, dtype=_ec.np.float64)
            util_arr = (
                aff
                * _ec.np.power((vc - k_arr) / (vc + 1.0), beta)
                * (1.0 - 0.15 * (mids_arr * inv_n_mrna))
            )
            mol_chunks.append(mids_arr)
            cidx_chunks.append(_ec.np.full(vc, c_idx, dtype=_ec.np.int32))
            util_chunks.append(util_arr)
        if mol_chunks:
            all_mols = _ec.np.concatenate(mol_chunks)
            all_cidx = _ec.np.concatenate(cidx_chunks)
            all_utils = _ec.np.concatenate(util_chunks)
            order = _ec.np.lexsort((all_mols, -all_utils))
            return all_mols[order], all_cidx[order], candidates, _ec.np.asarray(aff_list, dtype=_ec.np.float64)
        return _ec.np.empty(0, dtype=_ec.np.int32), _ec.np.empty(0, dtype=_ec.np.int32), candidates, _ec.np.asarray(aff_list, dtype=_ec.np.float64)

    # Pure-Python schedule (also used when beta == 0.0 for exact lexicographic order)
    rows: list[tuple[Any, int, int]] = []
    for c_idx, cand in enumerate(candidates):
        state = mrna_profile.get(cand.gene_symbol)
        mids = state.get("molecule_ids") if state else None
        if not mids:
            continue
        if beta > 0.0:
            aff = aff_list[c_idx]
            if aff <= 0.0:
                continue
            vc = len(mids)
            for k_idx, mol_id in enumerate(mids):
                mid_int = int(mol_id)
                util = aff * math.pow((vc - k_idx) / (vc + 1.0), beta) * (1.0 - 0.15 * (mid_int * inv_n_mrna))
                rows.append((-util, mid_int, c_idx))
        else:
            skey = _ec.candidate_score_tuple(cand)
            for mol_id in mids:
                rows.append((skey, int(mol_id), c_idx))
    rows.sort(key=lambda item: (item[0], item[1]))
    mol_out = [item[1] for item in rows]
    cidx_out = [item[2] for item in rows]
    return mol_out, cidx_out, candidates, aff_list


def run_greedy_matching(
    conn: sqlite3.Connection,
    mirna_stream: list[str],
    mrna_profile: dict[str, dict[str, Any]],
    gene_ranks: dict[str, int],
    *,
    rank_coupling_beta: float = DEFAULT_RANK_COUPLING_BETA,
    repression_strength: float = DEFAULT_REPRESSION_STRENGTH,
    repression_mode: str = DEFAULT_REPRESSION_MODE,
    gene_isoform_ratios: dict[str, float] | None = None,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = None,
    site_isoform_ratios: dict[str, dict[str, float]] | None = None,
    extra_candidates_by_mirna: dict[str, list[TargetCandidate]] | None = None,
    replace_db_for_mirnas: set[str] | None = None,
    masked_target_mirnas: set[str] | None = None,
    masked_site_keys: set[Any] | None = None,
    physical_site_affinity_overrides: dict[Any, tuple[float, float | None]] | None = None,
) -> tuple[list[dict[str, Any]], set[str], dict[str, Any]]:
    total_mrna_molecules = sum(int(st["virtual_count"]) for st in mrna_profile.values())
    fam_cache: dict[tuple[Any, ...], tuple[Any, Any, list[TargetCandidate], Any]] = {}
    mirna_to_key: dict[str, tuple[Any, ...]] = {}
    cursor_by_mirna: dict[str, int] = {}
    claimed_molecules: set[int] = set()
    match_rows: list[dict[str, Any]] = []
    no_target_mirnas: set[str] = set()

    for state in mrna_profile.values():
        state["matched"] = 0
        state["repression_sum"] = 0.0
        state["repression_by_mirna"] = {}
        state["continuous_surviving_fraction"] = None
        state["remaining"] = int(state["virtual_count"])

    proposals = 0
    for rank, canonical in enumerate(mirna_stream, start=1):
        if canonical not in mirna_to_key:
            is_masked_m = masked_target_mirnas is not None and canonical in masked_target_mirnas
            skip_db_c = is_masked_m or (replace_db_for_mirnas is not None and canonical in replace_db_for_mirnas)
            fams = () if skip_db_c else tuple(_ec.target_families_for_mirna(conn, canonical))
            extra_c = None if is_masked_m else (extra_candidates_by_mirna or {}).get(canonical)
            per_guide_ov = bool(extra_c or skip_db_c or masked_site_keys or physical_site_affinity_overrides)
            ckey = (fams, canonical if per_guide_ov else "", skip_db_c)
            mirna_to_key[canonical] = ckey
            cursor_by_mirna[canonical] = 0
            if ckey not in fam_cache:
                cands = (
                    _ec.load_candidates(
                        conn,
                        canonical,
                        gene_ranks,
                        mrna_profile,
                        gene_isoform_ratios=gene_isoform_ratios,
                        utr_isoform_profiles=utr_isoform_profiles,
                        site_isoform_ratios=site_isoform_ratios,
                        extra_candidates=extra_c,
                        skip_db_candidates=skip_db_c,
                        masked_site_keys=masked_site_keys,
                        physical_site_affinity_overrides=physical_site_affinity_overrides,
                    )
                    if (not is_masked_m and (fams or extra_c or utr_isoform_profiles))
                    else []
                )
                fam_cache[ckey] = build_family_molecule_schedule(
                    cands,
                    mrna_profile,
                    total_mrna_molecules,
                    rank_coupling_beta=rank_coupling_beta,
                )
            if not fam_cache[ckey][2]:
                no_target_mirnas.add(canonical)

        mols_seq, cidx_seq, cands, _affs = fam_cache[mirna_to_key[canonical]]
        n_mols = len(mols_seq)
        idx = cursor_by_mirna[canonical]
        chosen_mol: int | None = None
        chosen_cand: TargetCandidate | None = None
        while idx < n_mols:
            proposals += 1
            mol_id = int(mols_seq[idx])
            c_idx = int(cidx_seq[idx])
            idx += 1
            if mol_id not in claimed_molecules:
                chosen_mol = mol_id
                chosen_cand = cands[c_idx]
                break
        cursor_by_mirna[canonical] = idx
        if chosen_mol is None or chosen_cand is None:
            continue

        claimed_molecules.add(chosen_mol)
        state = mrna_profile[chosen_cand.gene_symbol]
        state["remaining"] = int(state["remaining"]) - 1
        state["matched"] = int(state["matched"]) + 1
        eff_rep = (
            repression_strength
            if repression_mode == "fixed"
            else _ec.effective_match_repression(
                chosen_cand,
                repression_strength,
                repression_mode=repression_mode,
            )
        )
        state["repression_sum"] = float(state["repression_sum"] or 0.0) + eff_rep
        rep_map = state["repression_by_mirna"]
        rep_map[canonical] = float(rep_map.get(canonical, 0.0)) + eff_rep
        match_rows.append(match_row(rank, canonical, chosen_cand, chosen_mol + 1, gene_ranks))

    saturated_genes = sum(
        1
        for state in mrna_profile.values()
        if int(state["matched"]) > 0 and int(state["remaining"]) <= 0
    )
    diagnostics = {
        "matching_mode": "greedy",
        "rank_coupling_beta": rank_coupling_beta,
        "repression_mode": repression_mode,
        "proposals": proposals,
        "rejections": proposals - len(match_rows),
        "unmatched_mirna_molecules": len(mirna_stream) - len(match_rows),
        "blocking_pairs_checked": "not_applicable",
        "blocking_pairs": "not_applicable",
        "saturated_genes": saturated_genes,
    }
    return match_rows, no_target_mirnas, diagnostics


def count_blocking_pairs_1to1(
    mirna_stream: list[str],
    applicant_match: dict[int, tuple[int, TargetCandidate]],
    molecule_cache: dict[str, list[tuple[tuple[float, float, float, int], int, TargetCandidate]]],
    held_by_molecule: dict[int, tuple[tuple[float, float, float, int, int], int, TargetCandidate]],
    *,
    limit: int = 1_000_000,
) -> tuple[int, int]:
    checked = 0
    blocking = 0
    for aid, canonical in enumerate(mirna_stream):
        matched = applicant_match.get(aid)
        matched_mol_id = matched[0] if matched is not None else None
        mols = molecule_cache.get(canonical, [])
        for score_key, mol_id, _candidate in mols:
            if checked >= limit:
                return checked, blocking
            if matched_mol_id is not None and mol_id == matched_mol_id:
                break
            checked += 1
            current = held_by_molecule.get(mol_id)
            quality = molecule_acceptance_quality(score_key, aid)
            if current is None or quality > current[0]:
                blocking += 1
    return checked, blocking


def run_stable_da_matching(
    conn: sqlite3.Connection,
    mirna_stream: list[str],
    mirna_weights: dict[str, float],
    mrna_profile: dict[str, dict[str, Any]],
    gene_ranks: dict[str, int],
    *,
    rank_coupling_beta: float = DEFAULT_RANK_COUPLING_BETA,
    repression_strength: float = DEFAULT_REPRESSION_STRENGTH,
    repression_mode: str = DEFAULT_REPRESSION_MODE,
    gene_isoform_ratios: dict[str, float] | None = None,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = None,
    site_isoform_ratios: dict[str, dict[str, float]] | None = None,
    extra_candidates_by_mirna: dict[str, list[TargetCandidate]] | None = None,
    replace_db_for_mirnas: set[str] | None = None,
    masked_target_mirnas: set[str] | None = None,
    masked_site_keys: set[Any] | None = None,
    physical_site_affinity_overrides: dict[Any, tuple[float, float | None]] | None = None,
) -> tuple[list[dict[str, Any]], set[str], dict[str, Any]]:
    """Exact 1-to-1 molecule-level Gale-Shapley Deferred Acceptance matching (coupled mass-action or lexicographic)."""
    _ = mirna_weights
    beta = max(0.0, float(rank_coupling_beta))
    total_mrna_molecules = sum(int(st["virtual_count"]) for st in mrna_profile.values())
    n_app = len(mirna_stream)

    for state in mrna_profile.values():
        state["matched"] = 0
        state["repression_sum"] = 0.0
        state["repression_by_mirna"] = {}
        state["continuous_surviving_fraction"] = None
        state["remaining"] = int(state["virtual_count"])

    if n_app == 0 or total_mrna_molecules <= 0:
        return [], set(), {
            "matching_mode": "stable_da",
            "rank_coupling_beta": beta,
            "repression_mode": repression_mode,
            "proposals": 0,
            "rejections": 0,
            "unmatched_mirna_molecules": n_app,
            "blocking_pairs_checked": 0,
            "blocking_pairs": 0,
            "saturated_genes": 0,
        }

    # Exact lexicographic path when beta == 0.0
    if beta == 0.0:
        candidate_cache: dict[str, list[TargetCandidate]] = {}
        molecule_cache: dict[str, list[tuple[tuple[float, float, float, int], int, TargetCandidate]]] = {}
        no_target_mirnas: set[str] = set()
        mirna_applicant_ids: dict[str, list[int]] = {}
        pos_in_mirna = [0] * n_app
        for aid, canonical in enumerate(mirna_stream):
            alist = mirna_applicant_ids.setdefault(canonical, [])
            pos_in_mirna[aid] = len(alist)
            alist.append(aid)
            if canonical not in candidate_cache:
                is_masked_m = masked_target_mirnas is not None and canonical in masked_target_mirnas
                skip_db_c = is_masked_m or (replace_db_for_mirnas is not None and canonical in replace_db_for_mirnas)
                cands = (
                    []
                    if is_masked_m
                    else _ec.load_candidates(
                        conn,
                        canonical,
                        gene_ranks,
                        mrna_profile,
                        gene_isoform_ratios=gene_isoform_ratios,
                        utr_isoform_profiles=utr_isoform_profiles,
                        site_isoform_ratios=site_isoform_ratios,
                        extra_candidates=(extra_candidates_by_mirna or {}).get(canonical),
                        skip_db_candidates=skip_db_c,
                        masked_site_keys=masked_site_keys,
                        physical_site_affinity_overrides=physical_site_affinity_overrides,
                    )
                )
                candidate_cache[canonical] = cands
                if not cands:
                    no_target_mirnas.add(canonical)
                molecule_cache[canonical] = build_candidate_molecules(cands, mrna_profile)

        next_choice = [0] * n_app
        unmatched = _ec.deque(range(n_app))
        applicant_match: dict[int, tuple[int, TargetCandidate]] = {}
        held_by_molecule: dict[int, tuple[tuple[float, float, float, int, int], int, TargetCandidate]] = {}
        proposals = 0
        rejections = 0

        while unmatched:
            aid = unmatched.popleft()
            canonical = mirna_stream[aid]
            mols = molecule_cache[canonical]
            pos = pos_in_mirna[aid]
            if pos > 0:
                prev_aid = mirna_applicant_ids[canonical][pos - 1]
                if next_choice[prev_aid] > next_choice[aid]:
                    skipped = next_choice[prev_aid] - next_choice[aid]
                    proposals += skipped
                    rejections += skipped
                    next_choice[aid] = next_choice[prev_aid]

            idx = next_choice[aid]
            accepted = False
            while idx < len(mols):
                score_key, mol_id, candidate = mols[idx]
                idx += 1
                proposals += 1
                quality = molecule_acceptance_quality(score_key, aid)
                current = held_by_molecule.get(mol_id)
                if current is None:
                    held_by_molecule[mol_id] = (quality, aid, candidate)
                    applicant_match[aid] = (mol_id, candidate)
                    accepted = True
                    break
                if quality > current[0]:
                    old_aid = current[1]
                    held_by_molecule[mol_id] = (quality, aid, candidate)
                    applicant_match[aid] = (mol_id, candidate)
                    applicant_match.pop(old_aid, None)
                    rejections += 1
                    old_canonical = mirna_stream[old_aid]
                    if next_choice[old_aid] < len(molecule_cache[old_canonical]):
                        unmatched.append(old_aid)
                    accepted = True
                    break
                rejections += 1

            next_choice[aid] = idx
            if not accepted:
                applicant_match.pop(aid, None)

        match_rows: list[dict[str, Any]] = []
        for aid in sorted(applicant_match):
            mol_id, selected = applicant_match[aid]
            canonical = mirna_stream[aid]
            state = mrna_profile[selected.gene_symbol]
            state["matched"] = int(state["matched"]) + 1
            state["remaining"] = int(state["remaining"]) - 1
            eff_rep = (
                repression_strength
                if repression_mode == "fixed"
                else _ec.effective_match_repression(
                    selected,
                    repression_strength,
                    repression_mode=repression_mode,
                )
            )
            state["repression_sum"] = float(state["repression_sum"] or 0.0) + eff_rep
            rep_map = state["repression_by_mirna"]
            rep_map[canonical] = float(rep_map.get(canonical, 0.0)) + eff_rep
            match_rows.append(match_row(aid + 1, canonical, selected, mol_id + 1, gene_ranks))

        blocking_checked, blocking_pairs = count_blocking_pairs_1to1(
            mirna_stream,
            applicant_match,
            molecule_cache,
            held_by_molecule,
        )
        saturated_genes = sum(
            1
            for state in mrna_profile.values()
            if int(state["matched"]) > 0 and int(state["remaining"]) <= 0
        )
        return match_rows, no_target_mirnas, {
            "matching_mode": "stable_da",
            "rank_coupling_beta": 0.0,
            "repression_mode": repression_mode,
            "proposals": proposals,
            "rejections": rejections,
            "unmatched_mirna_molecules": n_app - len(match_rows),
            "blocking_pairs_checked": blocking_checked,
            "blocking_pairs": blocking_pairs,
            "saturated_genes": saturated_genes,
        }

    # Coupled affinity x dynamic molecule-rank DA matching (beta > 0)
    fam_cache: dict[tuple[Any, ...], tuple[Any, Any, list[TargetCandidate], Any]] = {}
    mirna_to_key: dict[str, tuple[Any, ...]] = {}
    no_target_mirnas = set()
    mirna_applicant_ids = {}
    pos_in_mirna = [0] * n_app
    inv_n_app = 1.0 / max(1, n_app)

    for aid, canonical in enumerate(mirna_stream):
        alist = mirna_applicant_ids.setdefault(canonical, [])
        pos_in_mirna[aid] = len(alist)
        alist.append(aid)
        if canonical not in mirna_to_key:
            is_masked_m = masked_target_mirnas is not None and canonical in masked_target_mirnas
            skip_db_c = is_masked_m or (replace_db_for_mirnas is not None and canonical in replace_db_for_mirnas)
            fams = () if skip_db_c else tuple(_ec.target_families_for_mirna(conn, canonical))
            extra_c = None if is_masked_m else (extra_candidates_by_mirna or {}).get(canonical)
            per_guide_ov = bool(extra_c or skip_db_c or masked_site_keys or physical_site_affinity_overrides)
            ckey = (fams, canonical if per_guide_ov else "", skip_db_c)
            mirna_to_key[canonical] = ckey
            if ckey not in fam_cache:
                cands = (
                    _ec.load_candidates(
                        conn,
                        canonical,
                        gene_ranks,
                        mrna_profile,
                        gene_isoform_ratios=gene_isoform_ratios,
                        utr_isoform_profiles=utr_isoform_profiles,
                        site_isoform_ratios=site_isoform_ratios,
                        extra_candidates=extra_c,
                        skip_db_candidates=skip_db_c,
                        masked_site_keys=masked_site_keys,
                        physical_site_affinity_overrides=physical_site_affinity_overrides,
                    )
                    if (not is_masked_m and (fams or extra_c or utr_isoform_profiles))
                    else []
                )
                fam_cache[ckey] = build_family_molecule_schedule(
                    cands,
                    mrna_profile,
                    total_mrna_molecules,
                    rank_coupling_beta=beta,
                )
            if not fam_cache[ckey][2]:
                no_target_mirnas.add(canonical)

    next_choice = [0] * n_app
    unmatched = _ec.deque(range(n_app))
    coupled_match: dict[int, tuple[int, TargetCandidate]] = {}
    if _ec.HAS_NUMPY:
        held_qual: Any = _ec.np.full(total_mrna_molecules, -1e18, dtype=_ec.np.float64)
        held_aid: Any = _ec.np.full(total_mrna_molecules, -1, dtype=_ec.np.int32)
    else:  # pragma: no cover
        held_qual = [-1e18] * total_mrna_molecules
        held_aid = [-1] * total_mrna_molecules

    proposals = 0
    rejections = 0
    while unmatched:
        aid = unmatched.popleft()
        canonical = mirna_stream[aid]
        mols_seq, cidx_seq, cands, aff_seq = fam_cache[mirna_to_key[canonical]]
        n_mols = len(mols_seq)
        pos = pos_in_mirna[aid]
        if pos > 0:
            prev_aid = mirna_applicant_ids[canonical][pos - 1]
            if next_choice[prev_aid] > next_choice[aid]:
                skipped = next_choice[prev_aid] - next_choice[aid]
                proposals += skipped
                rejections += skipped
                next_choice[aid] = next_choice[prev_aid]

        idx = next_choice[aid]
        app_factor = 1.0 - 0.25 * (aid * inv_n_app)
        accepted = False
        while idx < n_mols:
            mol_id = int(mols_seq[idx])
            c_idx = int(cidx_seq[idx])
            idx += 1
            proposals += 1
            qual = float(aff_seq[c_idx]) * app_factor
            cur_aid = int(held_aid[mol_id])
            if cur_aid == -1:
                held_aid[mol_id] = aid
                held_qual[mol_id] = qual
                coupled_match[aid] = (mol_id, cands[c_idx])
                accepted = True
                break
            cur_qual = float(held_qual[mol_id])
            if qual > cur_qual or (qual == cur_qual and aid < cur_aid):
                held_aid[mol_id] = aid
                held_qual[mol_id] = qual
                coupled_match[aid] = (mol_id, cands[c_idx])
                coupled_match.pop(cur_aid, None)
                rejections += 1
                old_ckey = mirna_to_key[mirna_stream[cur_aid]]
                if next_choice[cur_aid] < len(fam_cache[old_ckey][0]):
                    unmatched.append(cur_aid)
                accepted = True
                break
            rejections += 1

        next_choice[aid] = idx
        if not accepted:
            coupled_match.pop(aid, None)

    match_rows = []
    for aid in sorted(coupled_match):
        mol_id, selected = coupled_match[aid]
        canonical = mirna_stream[aid]
        state = mrna_profile[selected.gene_symbol]
        state["matched"] = int(state["matched"]) + 1
        state["remaining"] = int(state["remaining"]) - 1
        eff_rep = (
            repression_strength
            if repression_mode == "fixed"
            else _ec.effective_match_repression(
                selected,
                repression_strength,
                repression_mode=repression_mode,
            )
        )
        state["repression_sum"] = float(state["repression_sum"] or 0.0) + eff_rep
        rep_map = state["repression_by_mirna"]
        rep_map[canonical] = float(rep_map.get(canonical, 0.0)) + eff_rep
        match_rows.append(match_row(aid + 1, canonical, selected, mol_id + 1, gene_ranks))

    # Verify 1-to-1 Gale-Shapley stability (blocking_pairs == 0)
    checked = 0
    blocking = 0
    check_limit = 1_000_000
    for aid, canonical in enumerate(mirna_stream):
        if checked >= check_limit:
            break
        matched_entry = coupled_match.get(aid)
        matched_mol = matched_entry[0] if matched_entry is not None else None
        mols_seq, cidx_seq, _cands, aff_seq = fam_cache[mirna_to_key[canonical]]
        app_factor = 1.0 - 0.25 * (aid * inv_n_app)
        for idx_check in range(len(mols_seq)):
            if checked >= check_limit:
                break
            mol_id = int(mols_seq[idx_check])
            if matched_mol is not None and mol_id == matched_mol:
                break
            checked += 1
            cur_aid = int(held_aid[mol_id])
            qual = float(aff_seq[int(cidx_seq[idx_check])]) * app_factor
            if cur_aid == -1:
                blocking += 1
            else:
                cur_qual = float(held_qual[mol_id])
                if qual > cur_qual or (qual == cur_qual and aid < cur_aid):
                    blocking += 1

    saturated_genes = sum(
        1
        for state in mrna_profile.values()
        if int(state["matched"]) > 0 and int(state["remaining"]) <= 0
    )
    diagnostics = {
        "matching_mode": "stable_da",
        "rank_coupling_beta": beta,
        "repression_mode": repression_mode,
        "proposals": proposals,
        "rejections": rejections,
        "unmatched_mirna_molecules": n_app - len(match_rows),
        "blocking_pairs_checked": checked,
        "blocking_pairs": blocking,
        "saturated_genes": saturated_genes,
    }
    return match_rows, no_target_mirnas, diagnostics

