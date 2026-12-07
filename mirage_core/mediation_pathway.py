"""4-arm batch-orthogonal intracellular causal mediation pathway & MRE occupancy verification engine."""
from __future__ import annotations

import base64
from collections import Counter, deque
from collections.abc import Iterator
import contextlib
import csv
from dataclasses import dataclass
from datetime import datetime, timezone
import gzip
import hashlib
import heapq
import inspect
import io
import itertools
import json
import math
import os
from pathlib import Path
import random
import re
import sqlite3
import sys
import threading
from typing import Any
import uuid
from zipfile import BadZipFile, ZipFile
import zlib


_BOOT_DEFAULTS: dict[str, Any] = {
    "DEFAULT_ACTIVE_MIRNA_FRACTION": 0.5,
    "DEFAULT_AGO2_IP_REPLICATE_AGGREGATION_MODE": "biological_replicates",
    "DEFAULT_CLOSE_SITE_INTERACTION_MODE": "none",
    "DEFAULT_CONTINUOUS_SURVIVAL_FORMULA": "additive_log_efficacy",
    "DEFAULT_COUPLED_KINETIC_CALIBRATION_MODE": "baseline_calibrated",
    "MAX_EXACT_ISOFORM_LFP_AMBIGUOUS_SITES": 8,
}


class _ServerAnalysisLazyProxy:
    __slots__ = ()

    def __getattr__(self, name: str) -> Any:
        mod = sys.modules.get("server.analysis")
        if mod is not None and hasattr(mod, name):
            return getattr(mod, name)
        if name in _BOOT_DEFAULTS:
            return _BOOT_DEFAULTS[name]
        if mod is None:
            import server.analysis as mod  # type: ignore
        return getattr(mod, name)


_sa: Any = _ServerAnalysisLazyProxy()


def _bind_server_analysis_module(mod: Any) -> None:
    global _sa
    _sa = mod

__all__ = [
    'run_option_mediation_verification',
    'verify_specific_mediation_pathway',
]

def verify_specific_mediation_pathway(
    db_path: Path | None = None,
    results_root: Path | None = None,
    *,
    intact_mediated_lfc: float | None = None,
    mediator_ko_lfc: float | None = None,
    unrelated_ko_lfc: float | None = None,
    restored_lfc: float | None = None,
    unmasked_effect_log2fc: float | None = None,
    mediator_masked_effect_log2fc: float | None = None,
    unrelated_masked_effect_log2fc: float | None = None,
    restored_effect_log2fc: float | None = None,
    base_payload: dict[str, Any] | None = None,
    perturbation_payload: dict[str, Any] | None = None,
    perturbed_mirna: str = "",
    candidate_mediator: str = "",
    pathway_type: str = "",
    target_gene: str = "",
    channel_column: str = "sibling_family_log2fc",
    candidate_mediator_guides: list[str] | None = None,
    candidate_mediator_sites: list[tuple[str, str, int, int]] | None = None,
    unrelated_control_guides: list[str] | None = None,
    intervention_scope: str = "auto",
    min_detectable_abs_log2fc: float = 0.05,
    experimental_blinded_evidence: dict[str, Any] | None = None,
    experimental_evidence: dict[str, Any] | None = None,
    rank_individual_mediators: bool = False,
    max_individual_candidates: int = 12,
) -> dict[str, Any]:
    """Intervene selectively on candidate mediator guides/sites vs unrelated controls vs restoration (Round-18/19 Item 7).

    Separates three distinct audit records so contradictory or boolean-only claims NEVER set `experimentalIntracellularMediationProven`:
      1. `modelMediationVerification` (`modelMediation`): 4-condition computational intervention inside MiRAGE.
      2. `declaredExperimentalEvidenceAudit` (`declaredExperimentAudit`): faithful record of user-declared wet-lab flags and quantitative measurements.
      3. `modelExperimentConcordanceAudit` (`experimentalConcordance`): requires model mediation pass, matched identity, and pre-specified quantitative gates.
    """
    _ = pathway_type
    if intact_mediated_lfc is None and unmasked_effect_log2fc is not None:
        intact_mediated_lfc = unmasked_effect_log2fc
    if mediator_ko_lfc is None and mediator_masked_effect_log2fc is not None:
        mediator_ko_lfc = mediator_masked_effect_log2fc
    if unrelated_ko_lfc is None and unrelated_masked_effect_log2fc is not None:
        unrelated_ko_lfc = unrelated_masked_effect_log2fc
    if restored_lfc is None and restored_effect_log2fc is not None:
        restored_lfc = restored_effect_log2fc
    if (
        restored_lfc is None
        and intact_mediated_lfc is not None
        and mediator_ko_lfc is not None
        and unrelated_ko_lfc is not None
        and unmasked_effect_log2fc is not None
    ):
        restored_lfc = intact_mediated_lfc
    if experimental_blinded_evidence is None and experimental_evidence is not None:
        experimental_blinded_evidence = experimental_evidence
    if perturbed_mirna and not perturbation_payload:
        perturbation_payload = {"mirna": str(perturbed_mirna).strip()}
    if candidate_mediator and not (candidate_mediator_guides or candidate_mediator_sites):
        cm_s = str(candidate_mediator).strip()
        if ":" in cm_s:
            parts_cm_v = [p.strip() for p in cm_s.split(":")]
            if len(parts_cm_v) >= 3 and "-" in parts_cm_v[2]:
                g_cm_v = parts_cm_v[0]
                gn_cm_v = _sa.normalize_gene_symbol(parts_cm_v[1]) or _sa.normalize_gene_symbol(target_gene)
                s_v, e_v = parts_cm_v[2].split("-", 1)
                tx_cm_v = parts_cm_v[3] if len(parts_cm_v) >= 4 else ""
                cs_cm_v = parts_cm_v[4] if len(parts_cm_v) >= 5 else ""
                st_tup_v: list[Any] = [g_cm_v, gn_cm_v, int(s_v), int(e_v)]
                if tx_cm_v or cs_cm_v:
                    st_tup_v.append(tx_cm_v)
                if cs_cm_v:
                    st_tup_v.append(cs_cm_v)
                candidate_mediator_sites = [tuple(st_tup_v)]  # type: ignore[list-item]
                if g_cm_v and g_cm_v != "*":
                    candidate_mediator_guides = [g_cm_v]
                if str(intervention_scope or "auto").strip().lower() == "auto":
                    intervention_scope = "site_only"
            else:
                candidate_mediator_guides = [cm_s]
        else:
            candidate_mediator_guides = [cm_s]
    exp_dict = experimental_blinded_evidence if isinstance(experimental_blinded_evidence, dict) else {}
    exp_supplied = bool(exp_dict)
    bool_claims_all_true = bool(
        exp_supplied
        and exp_dict.get("ago2LoadingShiftConcordant") is True
        and exp_dict.get("guideSpecificSiteOccupancyConcordant") is True
        and exp_dict.get("rnaResponseDirectionConcordant") is True
        and exp_dict.get("siteDeletionAndRestorationConcordant") is True
    )

    def _evaluate_experimental_concordance(
        *,
        passed_model_in: bool,
        partial_model_in: bool = False,
        model_reduction_share: float = 1.0,
        model_intact_lfc: float,
        model_target_gene: str,
        model_pert_mirna: str,
        model_guides: list[str],
        model_sites: list[Any],
    ) -> tuple[dict[str, Any], dict[str, Any], bool, bool, bool, str, str]:
        req_sc_norm = str(intervention_scope or "auto").strip().lower()
        eff_med_scope = "site_only" if (req_sc_norm == "site_only" or bool(model_sites)) else "guide_only"
        decl_audit: dict[str, Any] = {
            "supplied": exp_supplied,
            "booleanClaimsAllTrue": bool_claims_all_true,
            "declaredTargetGene": exp_dict.get("targetGene") if exp_supplied else None,
            "declaredPerturbedMirna": exp_dict.get("perturbedMirna") if exp_supplied else None,
            "declaredTranscriptId": exp_dict.get("transcriptId") if exp_supplied else None,
            "declaredCoordinateSystem": exp_dict.get("coordinateSystem") if exp_supplied else None,
            "declaredMediatorGuides": list(exp_dict.get("mediatorGuides") or []) if exp_supplied else [],
            "declaredMediatorSites": list(exp_dict.get("mediatorSites") or []) if exp_supplied else [],
            "independentBiologicalUnits": exp_dict.get("independentBiologicalUnits") if exp_supplied else None,
            "designPairing": exp_dict.get("designPairing") if exp_supplied else None,
            "residualDf": exp_dict.get("residualDf") if exp_supplied else None,
            "contrastSeSource": exp_dict.get("contrastSeSource") if exp_supplied else None,
            "rawPerBiologicalUnitMeasurementsSupplied": bool(exp_supplied and isinstance(exp_dict.get("perBiologicalUnitMeasurements"), list)),
            "quantitativeMeasurementsProvided": False,
        }
        if not exp_supplied:
            empty_axes = {
                "baselineBindingVerified": False,
                "baselineBindingStatus": "not_measured",
                "deletionDependencySupported": False,
                "deletionDependencyStatus": "not_measured",
                "loadingAndOccupancyShiftConcordant": False,
                "ago2LoadingShiftStatus": "not_measured",
                "siteOccupancyShiftStatus": "not_measured",
                "restorationRescueSupported": False,
                "restorationStatus": "not_measured",
                "batchDeconfounded": True,
                "batchConfounded": False,
            }
            conc_audit = {
                "evaluated": False,
                "effectiveMediationScope": eff_med_scope,
                "mediationScopeVerified": "none",
                "modelMediationPassed": passed_model_in,
                "modelPartialMediationPassed": partial_model_in,
                "evidenceAxes": empty_axes,
                "requiredAxesForCompleteProof": [
                    "baselineBindingVerified",
                    "deletionDependencySupported",
                    "loadingAndOccupancyShiftConcordant",
                    "restorationRescueSupported",
                    "batchDeconfounded",
                ],
                "batchConfounded": False,
                "identityMatched": False,
                "siteSpecificIdentityMatched": False,
                "coordinateSystemMatched": False,
                "coordinateConversionAudit": {"convertedSiteCount": 0, "provenanceComplete": True, "conversions": []},
                "biologicalUnitDesignValid": False,
                "contrastSeProvenance": None,
                "quantitativeDeletionAndRestorationPassed": False,
                "partialMediationQuantitativePassed": False,
                "deletionSpecificMediationSupported": False,
                "userInputConcordantWithModel": False,
                "declaredExperimentConcordantWithModel": False,
                "siteSpecificExperimentalSupport": False,
                "rawMultiAssayUnitsVerified": False,
                "completeIntracellularMediationProven": False,
                "partialIntracellularMediationProven": False,
                "userFacingConcordanceLabel": "実験データ未入力（計算機モデル内の介入依存性のみ）",
                "concordant": False,
                "rejectionReasons": ["no_experimental_evidence_supplied"],
            }
            return decl_audit, conc_audit, False, False, False, "computational_in_model_dependency_only", "none"

        reasons: list[str] = []
        if not (passed_model_in or partial_model_in):
            reasons.append("model_mediation_verification_failed")

        def _extract_batch_label(row_obj: dict[str, Any], arm_prefix: str = "") -> str:
            if arm_prefix:
                for ak_b in (f"{arm_prefix}Batch", f"{arm_prefix}BatchId", f"{arm_prefix}Plate"):
                    vb = row_obj.get(ak_b)
                    if vb is not None and str(vb).strip():
                        return str(vb).strip()
            for bk in ("batch", "batchId", "experimentBatch", "plate", "plateId", "runBatch", "sequencingBatch", "libraryBatch"):
                vb = row_obj.get(bk)
                if vb is not None and str(vb).strip():
                    return str(vb).strip()
            return ""

        def _check_arm_batch_estimability(
            obs_records: list[tuple[str, str, float]],
            arm_order: tuple[str, ...],
            req_pairs: list[tuple[str, str]],
            *,
            unit_ids: list[str] | None = None,
        ) -> tuple[bool, int, dict[tuple[str, str], tuple[float, float]] | None]:
            """
            Check exact linear-model estimability of every contrast `arm_a - arm_b` under additive
            `E[y] = X_arm * beta + X_batch * gamma`, with donor fixed effects for paired units.
            """
            batches_seen = sorted({b_lbl for _, b_lbl, _ in obs_records if b_lbl})
            if not batches_seen:
                return False, max(1, len(obs_records) - len(arm_order)), None
            if any(not b_lbl for _, b_lbl, _ in obs_records):
                return True, 0, None
            if len(batches_seen) == 1:
                return False, max(1, len(obs_records) - len(arm_order)), None
            n_obs_m = len(obs_records)
            p_arms = len(arm_order)
            p_bat = len(batches_seen) - 1
            p_tot = p_arms + p_bat
            arm_idx_map = {a_nm: i_a for i_a, a_nm in enumerate(arm_order)}
            bat_idx_map = {b_nm: i_b for i_b, b_nm in enumerate(batches_seen[1:])}
            x_rows: list[list[float]] = []
            y_vec_m: list[float] = []
            for a_nm, b_nm, y_v in obs_records:
                row_x = [0.0] * p_tot
                row_x[arm_idx_map[a_nm]] = 1.0
                if b_nm in bat_idx_map:
                    row_x[p_arms + bat_idx_map[b_nm]] = 1.0
                x_rows.append(row_x)
                y_vec_m.append(y_v)
            n_unit_intercepts = 0
            if unit_ids is not None:
                # Project off donor intercepts before fitting the arm and batch contrasts.
                by_donor: dict[str, list[int]] = {}
                for index, donor in enumerate(unit_ids):
                    by_donor.setdefault(donor, []).append(index)
                n_unit_intercepts = len(by_donor)
                for indices in by_donor.values():
                    mean_y = math.fsum(y_vec_m[j] for j in indices) / len(indices)
                    means_x = [math.fsum(x_rows[j][col] for j in indices) / len(indices) for col in range(p_tot)]
                    for index in indices:
                        y_vec_m[index] -= mean_y
                        x_rows[index] = [value - mean for value, mean in zip(x_rows[index], means_x)]
            xtx = [
                [math.fsum(x_rows[r_i][c_a] * x_rows[r_i][c_b] for r_i in range(n_obs_m)) for c_b in range(p_tot)]
                for c_a in range(p_tot)
            ]
            xty = [math.fsum(x_rows[r_i][c_a] * y_vec_m[r_i] for r_i in range(n_obs_m)) for c_a in range(p_tot)]
            # P3-04: Shared symmetric eigensolver (`eigh_symmetric_dense`) for exact rank & pseudoinverse
            evals_x, evecs_x = _sa.eigh_symmetric_dense(xtx)
            tol_x = 1e-7 * max(1.0, max(evals_x, default=1.0))
            rank_x = sum(1 for lam in evals_x if lam > tol_x)
            ols_df = n_obs_m - rank_x - n_unit_intercepts
            if ols_df < 1:
                return True, 0, None
            xtx_pinv = [[0.0] * p_tot for _ in range(p_tot)]
            for m_e, lam in enumerate(evals_x):
                if lam <= tol_x:
                    continue
                inv_l = 1.0 / lam
                for r_i in range(p_tot):
                    vr = evecs_x[r_i][m_e] * inv_l
                    for c_j in range(p_tot):
                        xtx_pinv[r_i][c_j] += vr * evecs_x[c_j][m_e]
            # Check nullspace projection of every required arm contrast `(c_arm, 0_batch)`
            for a_pos, a_neg in req_pairs:
                c_vec = [0.0] * p_tot
                c_vec[arm_idx_map[a_pos]] = 1.0
                c_vec[arm_idx_map[a_neg]] = -1.0
                null_sq = 0.0
                for m_e, lam in enumerate(evals_x):
                    if lam <= tol_x:
                        dot_nv = math.fsum(c_vec[r_i] * evecs_x[r_i][m_e] for r_i in range(p_tot))
                        null_sq += dot_nv * dot_nv
                if null_sq > 1e-8:
                    return True, ols_df, None
            beta_hat = [math.fsum(xtx_pinv[r_i][c_j] * xty[c_j] for c_j in range(p_tot)) for r_i in range(p_tot)]
            rss_m = 0.0
            for r_i in range(n_obs_m):
                fit_i = math.fsum(x_rows[r_i][c_j] * beta_hat[c_j] for c_j in range(p_tot))
                rss_m += (y_vec_m[r_i] - fit_i) ** 2
            sig2_m = max(1e-18, rss_m / float(max(1, ols_df)))
            contrasts_out: dict[tuple[str, str], tuple[float, float]] = {}
            for a_pos, a_neg in req_pairs:
                ip = arm_idx_map[a_pos]
                in_idx = arm_idx_map[a_neg]
                est_d = beta_hat[ip] - beta_hat[in_idx]
                var_d = sig2_m * max(1e-18, xtx_pinv[ip][ip] + xtx_pinv[in_idx][in_idx] - 2.0 * xtx_pinv[ip][in_idx])
                contrasts_out[(a_pos, a_neg)] = (est_d, max(1e-9, math.sqrt(var_d)))
            return False, ols_df, contrasts_out

        # Raw per-biological-unit replicate pathway: supports BOTH paired `unitId` designs AND unpaired independent CRISPR clones!
        raw_unit_rows = exp_dict.get("perBiologicalUnitMeasurements")
        has_raw_unit_input = bool(isinstance(raw_unit_rows, list) and len(raw_unit_rows) > 0)
        raw_units_by_id: dict[str, list[dict[str, Any]]] = {}
        raw_clones_by_arm: dict[str, dict[str, list[dict[str, Any]]]] = {}
        is_condition_arm_raw = False
        if has_raw_unit_input:
            assert isinstance(raw_unit_rows, list)
            is_condition_arm_raw = any(
                isinstance(ru, dict) and (ru.get("condition") is not None or ru.get("arm") is not None)
                for ru in raw_unit_rows
            )
            for idx_ru, ru in enumerate(raw_unit_rows):
                if not isinstance(ru, dict):
                    raise ValueError(f"perBiologicalUnitMeasurements[{idx_ru}] must be an object.")
                u_id_r = str(
                    ru.get("unitId") or ru.get("biologicalUnitId") or ru.get("donorId") or ru.get("cloneId") or ""
                ).strip()
                if not u_id_r:
                    raise ValueError(f"perBiologicalUnitMeasurements[{idx_ru}] requires a non-empty unitId / cloneId.")
                if is_condition_arm_raw:
                    raw_arm_s = str(ru.get("condition") or ru.get("arm") or "").strip().lower()
                    if raw_arm_s in {"intact", "wt", "wildtype", "wild_type"}:
                        arm_norm = "intact"
                    elif raw_arm_s in {"mediator_deletion", "mediator_deleted", "mediator_ko", "delta_mre", "site_deletion", "deletion"}:
                        arm_norm = "mediator_deletion"
                    elif raw_arm_s in {"unrelated_control", "control_edit", "unrelated_ko", "safe_harbor"}:
                        arm_norm = "unrelated_control"
                    elif raw_arm_s in {"restored", "rescue", "site_restored"}:
                        arm_norm = "restored"
                    else:
                        raise ValueError(
                            f"Unknown condition={raw_arm_s!r} in perBiologicalUnitMeasurements[{idx_ru}]; "
                            "expected 'intact', 'mediator_deletion', 'unrelated_control', or 'restored'."
                        )
                    raw_clones_by_arm.setdefault(arm_norm, {}).setdefault(u_id_r, []).append(ru)
                else:
                    raw_units_by_id.setdefault(u_id_r, []).append(ru)

        raw_multi_assay_units_verified = False
        raw_unit_rejection_reasons: list[str] = []
        computed_from_raw_units: dict[str, Any] | None = None
        batch_confounded = False
        axis_baseline_binding_ok = False
        axis_baseline_binding_status = "not_measured"
        axis_loading_shift_ok = False
        axis_loading_shift_status = "not_measured"
        axis_occ_shift_ok = False
        axis_occ_shift_status = "not_measured"
        axis_spec_ctrl_ok = False

        # Check summary-level `batchByCondition` / `armBatches` if supplied without raw units
        raw_summary_batches = exp_dict.get("batchByCondition") or exp_dict.get("armBatches")
        if isinstance(raw_summary_batches, dict) and raw_summary_batches and not has_raw_unit_input:
            b_i_s = str(raw_summary_batches.get("intact") or "").strip()
            b_d_s = str(raw_summary_batches.get("mediator_deletion") or raw_summary_batches.get("mediator_deleted") or "").strip()
            b_r_s = str(raw_summary_batches.get("restored") or "").strip()
            if (b_i_s and b_d_s and b_i_s != b_d_s) or (b_r_s and b_d_s and b_r_s != b_d_s):
                batch_confounded = True
                reasons.append("treatment_arm_and_batch_completely_confounded")

        def _se_1d_local(vs: list[float], mu_v: float) -> float:
            var_v = math.fsum((v - mu_v) ** 2 for v in vs) / float(max(1, len(vs) - 1))
            return max(1e-9, math.sqrt(var_v / float(len(vs))))

        def _welch_se_and_df(vs1: list[float], mu1: float, vs2: list[float], mu2: float) -> tuple[float, int]:
            n1, n2 = len(vs1), len(vs2)
            v1 = math.fsum((v - mu1) ** 2 for v in vs1) / float(max(1, n1 - 1)) / float(max(1, n1))
            v2 = math.fsum((v - mu2) ** 2 for v in vs2) / float(max(1, n2 - 1)) / float(max(1, n2))
            v_sum = max(1e-18, v1 + v2)
            denom_ws = (v1 * v1) / float(max(1, n1 - 1)) + (v2 * v2) / float(max(1, n2 - 1))
            df_ws = max(1, int(math.floor((v_sum * v_sum) / max(1e-24, denom_ws))))
            return max(1e-9, math.sqrt(v_sum)), df_ws

        def _audit_loading_and_occupancy_units(
            unit_lists: list[list[dict[str, Any]]],
            ref_sign: float,
        ) -> tuple[bool, str, bool, str, bool, str]:
            """
            Evaluate baseline binding, AGO2 loading shift, and post-perturbation site occupancy shift
            WITHOUT ever discarding partial/single-unit opposite-direction measurements or substituting
            baseline `siteOccupancy` for unmeasured `siteOccupancyShift`.
            """
            n_tot_u = len(unit_lists)
            # 1) AGO2 loading shift across all intact units (preserving ANY measured unit!)
            ld_measured: list[float] = []
            ld_incomplete = False
            for ul in unit_lists:
                has_any_ld = any(x.get("ago2LoadingShift") is not None for x in ul)
                has_all_ld = all(x.get("ago2LoadingShift") is not None and math.isfinite(float(x["ago2LoadingShift"])) for x in ul)
                if has_all_ld:
                    ld_measured.append(math.fsum(float(x["ago2LoadingShift"]) for x in ul) / len(ul))
                elif has_any_ld:
                    ld_incomplete = True
            ld_opp = [v for v in ld_measured if abs(ref_sign) > 1e-12 and (v * ref_sign) >= 0.0]
            if ld_opp:
                raw_unit_rejection_reasons.append("mediator_ago2_loading_shift_direction_contradicts_rna_mediation")
                if len(ld_measured) < n_tot_u or ld_incomplete:
                    raw_unit_rejection_reasons.append("incomplete_mediator_ago2_loading_shift_units")
                ld_ok, ld_st = False, "contradicted_opposite_direction"
            elif len(ld_measured) == 0 and not ld_incomplete:
                raw_unit_rejection_reasons.append("missing_mediator_ago2_loading_shift_units")
                ld_ok, ld_st = False, "not_measured"
            elif len(ld_measured) < n_tot_u or ld_incomplete or n_tot_u < 2:
                raw_unit_rejection_reasons.append("incomplete_mediator_ago2_loading_shift_units")
                ld_ok, ld_st = False, "incomplete_units"
            else:
                mu_ld = math.fsum(ld_measured) / n_tot_u
                se_ld = _se_1d_local(ld_measured, mu_ld)
                if abs(ref_sign) > 1e-12 and (mu_ld * ref_sign) < 0.0 and (abs(mu_ld) / se_ld) >= _sa._student_t_crit_975(max(1, n_tot_u - 1)):
                    ld_ok, ld_st = True, "concordant_significant"
                else:
                    raw_unit_rejection_reasons.append("mediator_ago2_loading_shift_not_statistically_significant")
                    ld_ok, ld_st = False, "underpowered_or_non_significant"

            # 2) Baseline binding (`siteOccupancy` > 0 OR physically implied by negative occupancy loss on derepression)
            base_occ_vals: list[float] = []
            base_occ_invalid = False
            os_measured: list[float] = []
            os_incomplete = False
            post_bounds_invalid = False
            for ul in unit_lists:
                if any(x.get("siteOccupancy") is not None for x in ul):
                    if all(x.get("siteOccupancy") is not None and math.isfinite(float(x["siteOccupancy"])) for x in ul):
                        vo = math.fsum(float(x["siteOccupancy"]) for x in ul) / len(ul)
                        if 0.0 < vo <= 1.0:
                            base_occ_vals.append(vo)
                        else:
                            base_occ_invalid = True
                    else:
                        base_occ_invalid = True
                any_os_u = any(x.get("siteOccupancyShift") is not None or x.get("postSiteOccupancy") is not None for x in ul)
                all_os_u = all(
                    x.get("siteOccupancyShift") is not None
                    or (x.get("postSiteOccupancy") is not None and x.get("siteOccupancy") is not None)
                    for x in ul
                )
                if all_os_u:
                    v_os = math.fsum(
                        float(x["siteOccupancyShift"])
                        if x.get("siteOccupancyShift") is not None
                        else (float(x["postSiteOccupancy"]) - float(x["siteOccupancy"]))
                        for x in ul
                    ) / len(ul)
                    if not (math.isfinite(v_os) and -1.0 <= v_os <= 1.0):
                        post_bounds_invalid = True
                    else:
                        os_measured.append(v_os)
                    for x in ul:
                        if x.get("siteOccupancy") is not None and x.get("siteOccupancyShift") is not None:
                            p_occ = float(x["siteOccupancy"]) + float(x["siteOccupancyShift"])
                            if p_occ < -1e-6 or p_occ > 1.0 + 1e-6:
                                post_bounds_invalid = True
                elif any_os_u:
                    os_incomplete = True

            if base_occ_invalid:
                raw_unit_rejection_reasons.append("missing_or_zero_baseline_mediator_site_occupancy")
                bb_ok, bb_st = False, "zero_or_invalid_baseline_occupancy"
            elif len(base_occ_vals) == n_tot_u and n_tot_u >= 2:
                bb_ok, bb_st = True, "verified_explicit_baseline_occupancy"
            elif (
                len(base_occ_vals) == 0
                and len(os_measured) == n_tot_u
                and n_tot_u >= 2
                and not post_bounds_invalid
                and (
                    (ref_sign > 1e-12 and all(v_os < -1e-6 for v_os in os_measured))
                    or (ref_sign < -1e-12 and all(v_os > 1e-6 for v_os in os_measured))
                )
            ):
                bb_ok = True
                bb_st = (
                    "implied_positive_by_measured_occupancy_loss"
                    if ref_sign > 0.0
                    else "verified_gain_of_occupancy_shift"
                )
            else:
                bb_ok, bb_st = False, "not_measured"

            # 3) Post-perturbation site occupancy shift (NEVER substituted by baseline `siteOccupancy` alone!)
            os_opp = [v for v in os_measured if abs(ref_sign) > 1e-12 and (v * ref_sign) >= 0.0]
            if post_bounds_invalid:
                raw_unit_rejection_reasons.append("physically_impossible_post_site_occupancy_out_of_bounds")
                os_ok, os_st = False, "invalid_occupancy_bounds"
            elif os_opp:
                raw_unit_rejection_reasons.append("mediator_site_occupancy_shift_direction_contradicts_rna_mediation")
                if len(os_measured) < n_tot_u or os_incomplete:
                    raw_unit_rejection_reasons.append("incomplete_mediator_site_occupancy_shift_units")
                os_ok, os_st = False, "contradicted_opposite_direction"
            elif len(os_measured) == 0 and not os_incomplete:
                raw_unit_rejection_reasons.append("missing_post_perturbation_site_occupancy_shift")
                os_ok, os_st = False, "not_measured"
            elif len(os_measured) < n_tot_u or os_incomplete or n_tot_u < 2:
                raw_unit_rejection_reasons.append("incomplete_mediator_site_occupancy_shift_units")
                os_ok, os_st = False, "incomplete_units"
            else:
                mu_os = math.fsum(os_measured) / n_tot_u
                se_os = _se_1d_local(os_measured, mu_os)
                if abs(ref_sign) > 1e-12 and (mu_os * ref_sign) < 0.0 and (abs(mu_os) / se_os) >= _sa._student_t_crit_975(max(1, n_tot_u - 1)):
                    os_ok, os_st = True, "concordant_significant"
                else:
                    raw_unit_rejection_reasons.append("mediator_site_occupancy_shift_direction_contradicts_rna_mediation")
                    os_ok, os_st = False, "underpowered_or_non_significant"

            return bb_ok, bb_st, ld_ok, ld_st, os_ok, os_st

        if is_condition_arm_raw and raw_clones_by_arm:
            req_core_arms = ("intact", "mediator_deletion", "unrelated_control")
            has_restored_arm = len(raw_clones_by_arm.get("restored") or {}) >= 2
            if all(len(raw_clones_by_arm.get(ak) or {}) >= 2 for ak in req_core_arms):
                def _extract_clone_lfc(ulist_c: list[dict[str, Any]], fallback_k: str) -> float | None:
                    vals_c: list[float] = []
                    for xc in ulist_c:
                        rv_c = xc.get("effectLog2FC", xc.get("mrnaLog2FC", xc.get("log2FC", xc.get(fallback_k))))
                        if rv_c is None or not math.isfinite(float(rv_c)):
                            return None
                        vals_c.append(float(rv_c))
                    return (math.fsum(vals_c) / len(vals_c)) if vals_c else None

                def _extract_clone_batch(ulist_c: list[dict[str, Any]]) -> str | None:
                    bs = {_extract_batch_label(xc) for xc in ulist_c}
                    if len(bs) > 1:
                        return None
                    return next(iter(bs)) if bs else ""

                cl_i_pairs = [(cid, _extract_clone_lfc(ul, "intactLog2FC"), _extract_clone_batch(ul)) for cid, ul in sorted(raw_clones_by_arm["intact"].items())]
                cl_d_pairs = [(cid, _extract_clone_lfc(ul, "mediatorDeletionLog2FC"), _extract_clone_batch(ul)) for cid, ul in sorted(raw_clones_by_arm["mediator_deletion"].items())]
                cl_u_pairs = [(cid, _extract_clone_lfc(ul, "unrelatedControlLog2FC"), _extract_clone_batch(ul)) for cid, ul in sorted(raw_clones_by_arm["unrelated_control"].items())]
                cl_r_pairs = (
                    [(cid, _extract_clone_lfc(ul, "restoredLog2FC"), _extract_clone_batch(ul)) for cid, ul in sorted(raw_clones_by_arm["restored"].items())]
                    if has_restored_arm
                    else []
                )
                cl_i = [v for _, v, _ in cl_i_pairs if v is not None]
                cl_d = [v for _, v, _ in cl_d_pairs if v is not None]
                cl_u = [v for _, v, _ in cl_u_pairs if v is not None]
                cl_r = [v for _, v, _ in cl_r_pairs if v is not None]
                if min(len(cl_i), len(cl_d), len(cl_u)) >= 2 and (not has_restored_arm or len(cl_r) >= 2):
                    active_arms = (*req_core_arms, "restored") if has_restored_arm else req_core_arms
                    obs_batch_recs: list[tuple[str, str, float]] = []
                    inconsistent_clone_batch = False
                    for arm_nm, plist in (
                        ("intact", cl_i_pairs),
                        ("mediator_deletion", cl_d_pairs),
                        ("unrelated_control", cl_u_pairs),
                        *(("restored", cl_r_pairs) for _ in (1,) if has_restored_arm),
                    ):
                        for _cid, v_lfc, b_str in plist:
                            if v_lfc is None:
                                continue
                            if b_str is None:
                                inconsistent_clone_batch = True
                                obs_batch_recs.append((arm_nm, "", v_lfc))
                            else:
                                obs_batch_recs.append((arm_nm, b_str, v_lfc))
                    req_arm_contrasts: list[tuple[str, str]] = [
                        ("intact", "mediator_deletion"),
                        ("unrelated_control", "mediator_deletion"),
                        ("unrelated_control", "intact"),
                    ]
                    if has_restored_arm:
                        req_arm_contrasts.append(("restored", "mediator_deletion"))
                    if inconsistent_clone_batch:
                        batch_confounded = True
                        ols_batch_df, ols_contrasts = 0, None
                    else:
                        batch_confounded, ols_batch_df, ols_contrasts = _check_arm_batch_estimability(
                            obs_batch_recs, active_arms, req_arm_contrasts
                        )
                    if batch_confounded:
                        raw_unit_rejection_reasons.append("treatment_arm_and_batch_completely_confounded")

                    mu_i = math.fsum(cl_i) / len(cl_i)
                    mu_d = math.fsum(cl_d) / len(cl_d)
                    mu_u_ctrl = math.fsum(cl_u) / len(cl_u)
                    se_del_w, df_del_w = _welch_se_and_df(cl_i, mu_i, cl_d, mu_d)
                    se_ud_w, df_ud_w = _welch_se_and_df(cl_u, mu_u_ctrl, cl_d, mu_d)
                    if has_restored_arm:
                        mu_r: float | None = math.fsum(cl_r) / len(cl_r)
                        se_rest_w: float | None
                        se_rest_w, df_rest_w = _welch_se_and_df(cl_r, float(mu_r), cl_d, mu_d)
                        eff_ws_df = min(df_del_w, df_rest_w, df_ud_w)
                        er_se_v: float | None = _se_1d_local(cl_r, float(mu_r))
                    else:
                        mu_r = None
                        se_rest_w = None
                        eff_ws_df = min(df_del_w, df_ud_w)
                        er_se_v = None

                    contrast_prov_str = "computed_from_raw_unpaired_independent_clones_welch"
                    eff_ud_diff = mu_u_ctrl - mu_d
                    eff_ui_diff = mu_u_ctrl - mu_i
                    ei_se_cl = _se_1d_local(cl_i, mu_i)
                    ed_se_cl = _se_1d_local(cl_d, mu_d)
                    intact_df_cl = max(1, len(cl_i) - 1)
                    eff_ws_df_cont = float(eff_ws_df)
                    intact_df_cl_cont = float(intact_df_cl)
                    if ols_contrasts is not None and not batch_confounded:
                        # S-08 (2B) & S-05: Jointly estimate all arm marginal means & SEs under sample-weighted sum-to-zero batch effects
                        joint_b_fit = _sa.estimate_joint_batch_adjusted_arm_means(obs_batch_recs, active_arms)
                        if joint_b_fit is not None:
                            mu_i = float(joint_b_fit["muByArm"]["intact"])
                            ei_se_cl = float(joint_b_fit["seByArm"]["intact"])
                            mu_d = float(joint_b_fit["muByArm"]["mediator_deletion"])
                            ed_se_cl = float(joint_b_fit["seByArm"]["mediator_deletion"])
                            mu_u_ctrl = float(joint_b_fit["muByArm"]["unrelated_control"])
                            est_id_b, se_del_w = joint_b_fit["contrasts"][("intact", "mediator_deletion")]
                            eff_ud_diff, se_ud_w = joint_b_fit["contrasts"][("unrelated_control", "mediator_deletion")]
                            eff_ui_diff, _ = joint_b_fit["contrasts"][("unrelated_control", "intact")]
                            c_dfs_b = joint_b_fit.get("contrastDfs") or {}
                            min_c_df_b = min(
                                float(c_dfs_b.get(("intact", "mediator_deletion"), joint_b_fit["residualDf"])),
                                float(c_dfs_b.get(("unrelated_control", "mediator_deletion"), joint_b_fit["residualDf"])),
                            )
                            if has_restored_arm and "restored" in joint_b_fit["muByArm"]:
                                mu_r = float(joint_b_fit["muByArm"]["restored"])
                                er_se_v = float(joint_b_fit["seByArm"]["restored"])
                                _, se_rest_w = joint_b_fit["contrasts"][("restored", "mediator_deletion")]
                                min_c_df_b = min(min_c_df_b, float(c_dfs_b.get(("restored", "mediator_deletion"), joint_b_fit["residualDf"])))
                            eff_ws_df_cont = max(1.0, min_c_df_b)
                            eff_ws_df = max(1, int(round(eff_ws_df_cont)))
                            intact_df_cl_cont = max(1.0, float((joint_b_fit.get("dfByArm") or {}).get("intact", eff_ws_df_cont)))
                            intact_df_cl = max(1, int(round(intact_df_cl_cont)))
                        else:
                            est_id_b, se_del_w = ols_contrasts[("intact", "mediator_deletion")]
                            eff_ud_diff, se_ud_w = ols_contrasts[("unrelated_control", "mediator_deletion")]
                            eff_ui_diff, _ = ols_contrasts[("unrelated_control", "intact")]
                            mu_d = mu_i - est_id_b
                            if has_restored_arm and ("restored", "mediator_deletion") in ols_contrasts:
                                est_rd_b, se_rest_w = ols_contrasts[("restored", "mediator_deletion")]
                                mu_r = mu_d + est_rd_b
                            eff_ws_df = max(1, ols_batch_df)
                            intact_df_cl = eff_ws_df
                            eff_ws_df_cont = float(eff_ws_df)
                            intact_df_cl_cont = float(intact_df_cl)
                        contrast_prov_str = "computed_from_raw_unpaired_independent_clones_batch_adjusted_ols"

                    tot_indep_clones = len({cid_k for ak in active_arms for cid_k in raw_clones_by_arm[ak]})
                    computed_from_raw_units = {
                        "nUnits": float(tot_indep_clones),
                        "residualDf": float(eff_ws_df),
                        "residualDfContinuous": eff_ws_df_cont,
                        "intactDf": intact_df_cl,
                        "intactDfContinuous": intact_df_cl_cont,
                        "hasRestoredArm": has_restored_arm,
                        "pairingMode": "unpaired_independent_clones",
                        "contrastProv": contrast_prov_str,
                        "ei": mu_i,
                        "ei_se": ei_se_cl,
                        "ed": mu_d,
                        "ed_se": ed_se_cl,
                        "er": mu_r,
                        "er_se": er_se_v,
                        "se_del_c": se_del_w,
                        "se_rest_c": se_rest_w,
                    }
                    t_crit_cl = _sa.student_t_crit_975_continuous(eff_ws_df_cont)
                    assay_prov_id = str(exp_dict.get("assayProvenanceId") or "").strip()
                    ref_lfc_sign = model_intact_lfc if abs(model_intact_lfc) > 1e-12 else mu_i
                    intact_clones_lists = [ul for _, ul in sorted(raw_clones_by_arm["intact"].items())]
                    (
                        axis_baseline_binding_ok,
                        axis_baseline_binding_status,
                        axis_loading_shift_ok,
                        axis_loading_shift_status,
                        axis_occ_shift_ok,
                        axis_occ_shift_status,
                    ) = _audit_loading_and_occupancy_units(intact_clones_lists, ref_lfc_sign)

                    # S-08 / P2-04: Audit non-intact arms (`mediator_deletion`, `restored`, `unrelated_control`) for occupancy & loading!
                    req_non_intact_occ = bool(exp_dict.get("requireNonIntactOccupancyVerification"))
                    non_intact_assay_ok, non_intact_reasons = _sa.audit_non_intact_arm_assays(
                        raw_clones_by_arm,
                        require_non_intact_occupancy=req_non_intact_occ,
                    )
                    has_del_occ_cl = any(
                        r_o.get(k_o) is not None
                        for ul_o in (raw_clones_by_arm.get("mediator_deletion") or {}).values()
                        for r_o in ul_o
                        for k_o in ("siteOccupancy", "postDeletionSiteOccupancy", "baselineSiteOccupancy")
                    )
                    has_rest_occ_cl = (not has_restored_arm) or any(
                        r_o.get(k_o) is not None
                        for ul_o in (raw_clones_by_arm.get("restored") or {}).values()
                        for r_o in ul_o
                        for k_o in ("siteOccupancy", "restoredSiteOccupancy", "baselineSiteOccupancy")
                    )
                    computed_from_raw_units["nonIntactArmOccupancyVerified"] = bool(
                        non_intact_assay_ok and has_del_occ_cl and has_rest_occ_cl
                    )
                    if not non_intact_assay_ok:
                        for nir in non_intact_reasons:
                            if nir not in raw_unit_rejection_reasons:
                                raw_unit_rejection_reasons.append(nir)
                        axis_occ_shift_ok = False
                        axis_occ_shift_status = "failed_non_intact_arm_occupancy_audit"

                    unrel_gain_c = eff_ud_diff if mu_i > 0.0 else (-eff_ud_diff)
                    spec_ctrl_ok = bool(
                        not batch_confounded
                        and abs(eff_ui_diff) <= 0.25 * max(1e-9, abs(mu_i))
                        and (unrel_gain_c / se_ud_w) >= t_crit_cl
                    )
                    axis_spec_ctrl_ok = spec_ctrl_ok
                    if not spec_ctrl_ok and not batch_confounded:
                        raw_unit_rejection_reasons.append("unrelated_control_specificity_failed_in_raw_units")
                    if not assay_prov_id:
                        raw_unit_rejection_reasons.append("missing_assay_provenance_id")
                    if (
                        not batch_confounded
                        and axis_baseline_binding_ok
                        and axis_loading_shift_ok
                        and axis_occ_shift_ok
                        and spec_ctrl_ok
                        and bool(assay_prov_id)
                    ):
                        raw_multi_assay_units_verified = True
            else:
                raw_unit_rejection_reasons.append("insufficient_independent_clones_per_condition_min_2_required")
        elif raw_units_by_id:
            if len(raw_units_by_id) >= 2:
                unit_i_vals: list[float] = []
                unit_d_vals: list[float] = []
                unit_r_vals: list[float] = []
                unit_u_vals: list[float] = []
                paired_unit_lists: list[list[dict[str, Any]]] = []
                paired_arm_batch_obs: list[tuple[str, str, float]] = []
                paired_obs_units: list[str] = []
                mixed_batch_in_paired_arm = False
                valid_all_u = True
                for _uid, ulist in sorted(raw_units_by_id.items()):
                    try:
                        vi = math.fsum(float(x["intactLog2FC"]) for x in ulist) / len(ulist)
                        vd = math.fsum(float(x["mediatorDeletionLog2FC"]) for x in ulist) / len(ulist)
                        vr = math.fsum(float(x["restoredLog2FC"]) for x in ulist) / len(ulist)
                    except (KeyError, TypeError, ValueError):
                        valid_all_u = False
                        break
                    if not (math.isfinite(vi) and math.isfinite(vd) and math.isfinite(vr)):
                        valid_all_u = False
                        break
                    unit_i_vals.append(vi)
                    unit_d_vals.append(vd)
                    unit_r_vals.append(vr)
                    paired_unit_lists.append(ulist)
                    arm_values = [("intact", "intact", vi), ("mediator_deletion", "mediatorDeletion", vd), ("restored", "restored", vr)]
                    if all(
                        (x.get("unrelatedControlLog2FC") is not None or x.get("unrelatedControlDeletionLog2FC") is not None)
                        for x in ulist
                    ):
                        vu = math.fsum(
                            float(x["unrelatedControlLog2FC"] if x.get("unrelatedControlLog2FC") is not None
                                  else x["unrelatedControlDeletionLog2FC"])
                            for x in ulist
                        ) / len(ulist)
                        if math.isfinite(vu):
                            unit_u_vals.append(vu)
                            arm_values.append(("unrelated_control", "unrelatedControl", vu))
                    for arm, prefix, value in arm_values:
                        batches = {_extract_batch_label(row, prefix) for row in ulist}
                        if len(batches) != 1:
                            mixed_batch_in_paired_arm = True
                        paired_arm_batch_obs.append((arm, next(iter(batches)) if len(batches) == 1 else "", value))
                        paired_obs_units.append(_uid)
                if valid_all_u and len(unit_i_vals) >= 2:
                    paired_contrasts = None
                    paired_donor_sensitivity = None
                    paired_res_df = len(unit_i_vals) - 1
                    if mixed_batch_in_paired_arm:
                        batch_confounded = True
                        raw_unit_rejection_reasons.append("technical_replicates_span_batches_within_paired_unit_arm")
                    elif any(batch for _, batch, _ in paired_arm_batch_obs):
                        p_arms_ord = tuple(dict.fromkeys(arm for arm, _, _ in paired_arm_batch_obs))
                        p_req_c = [("intact", "mediator_deletion"), ("restored", "mediator_deletion")]
                        if "unrelated_control" in p_arms_ord:
                            p_req_c.extend([("unrelated_control", "mediator_deletion"), ("unrelated_control", "intact")])
                        batch_confounded, adjusted_df, paired_contrasts = _check_arm_batch_estimability(
                            paired_arm_batch_obs, p_arms_ord, p_req_c, unit_ids=paired_obs_units,
                        )
                        if paired_contrasts is not None:
                            paired_res_df = adjusted_df
                            paired_donor_sensitivity = []
                            for donor in sorted(set(paired_obs_units)):
                                retained = [
                                    (observation, unit)
                                    for observation, unit in zip(paired_arm_batch_obs, paired_obs_units)
                                    if unit != donor
                                ]
                                confounded_loo, _, estimates_loo = _check_arm_batch_estimability(
                                    [obs for obs, _ in retained], p_arms_ord, p_req_c,
                                    unit_ids=[unit for _, unit in retained],
                                )
                                paired_donor_sensitivity.append({
                                    "omittedDonorId": donor,
                                    "adjustedContrastEstimable": not confounded_loo and estimates_loo is not None,
                                    "deletionEffectLog2FC": estimates_loo[("intact", "mediator_deletion")][0] if estimates_loo else None,
                                    "rescueEffectLog2FC": estimates_loo[("restored", "mediator_deletion")][0] if estimates_loo else None,
                                })
                        if batch_confounded:
                            raw_unit_rejection_reasons.append("treatment_arm_and_batch_completely_confounded_or_missing_labels")

                    n_u = len(unit_i_vals)
                    mu_i = math.fsum(unit_i_vals) / n_u
                    mu_d = math.fsum(unit_d_vals) / n_u
                    mu_r = math.fsum(unit_r_vals) / n_u
                    diff_id = [vi - vd for vi, vd in zip(unit_i_vals, unit_d_vals)]
                    diff_rd = [vr - vd for vr, vd in zip(unit_r_vals, unit_d_vals)]
                    mu_id = math.fsum(diff_id) / n_u
                    mu_rd = math.fsum(diff_rd) / n_u

                    def _se_1d(vs: list[float], mu_v: float) -> float:
                        var_v = math.fsum((v - mu_v) ** 2 for v in vs) / float(max(1, len(vs) - 1))
                        return max(1e-9, math.sqrt(var_v / float(len(vs))))

                    se_del = _se_1d(diff_id, mu_id)
                    se_rest = _se_1d(diff_rd, mu_rd)
                    ei_se_p = _se_1d(unit_i_vals, mu_i)
                    ed_se_p = _se_1d(unit_d_vals, mu_d)
                    er_se_p = _se_1d(unit_r_vals, mu_r)
                    intact_df_p = n_u - 1
                    paired_res_df_cont = float(paired_res_df)
                    intact_df_p_cont = float(intact_df_p)
                    if paired_contrasts is not None:
                        mu_id, se_del = paired_contrasts[("intact", "mediator_deletion")]
                        mu_rd, se_rest = paired_contrasts[("restored", "mediator_deletion")]
                        joint_p_fit = _sa.estimate_joint_batch_adjusted_arm_means(
                            paired_arm_batch_obs, p_arms_ord, unit_ids=paired_obs_units
                        )
                        if joint_p_fit is not None:
                            mu_i = float(joint_p_fit["muByArm"]["intact"])
                            ei_se_p = float(joint_p_fit["seByArm"]["intact"])
                            mu_d = float(joint_p_fit["muByArm"]["mediator_deletion"])
                            ed_se_p = float(joint_p_fit["seByArm"]["mediator_deletion"])
                            mu_r = float(joint_p_fit["muByArm"]["restored"])
                            er_se_p = float(joint_p_fit["seByArm"]["restored"])
                            mu_id, se_del = joint_p_fit["contrasts"][("intact", "mediator_deletion")]
                            mu_rd, se_rest = joint_p_fit["contrasts"][("restored", "mediator_deletion")]
                            c_dfs_p = joint_p_fit.get("contrastDfs") or {}
                            paired_res_df_cont = max(
                                1.0,
                                min(
                                    float(c_dfs_p.get(("intact", "mediator_deletion"), joint_p_fit["residualDf"])),
                                    float(c_dfs_p.get(("restored", "mediator_deletion"), joint_p_fit["residualDf"])),
                                ),
                            )
                            paired_res_df = max(1, int(round(paired_res_df_cont)))
                            intact_df_p_cont = max(1.0, float((joint_p_fit.get("dfByArm") or {}).get("intact", paired_res_df_cont)))
                            intact_df_p = max(1, int(round(intact_df_p_cont)))
                        else:
                            mu_d = mu_i - mu_id
                            mu_r = mu_d + mu_rd
                            paired_res_df_cont = float(paired_res_df)
                            intact_df_p_cont = float(intact_df_p)
                    computed_from_raw_units = {
                        "nUnits": float(n_u),
                        "residualDf": float(paired_res_df),
                        "residualDfContinuous": paired_res_df_cont,
                        "intactDf": intact_df_p,
                        "intactDfContinuous": intact_df_p_cont,
                        "leaveOneDonorOutSensitivity": paired_donor_sensitivity,
                        "contrastProv": (
                            "computed_from_raw_paired_biological_units_donor_batch_adjusted_ols"
                            if paired_contrasts is not None
                            else "computed_from_raw_paired_biological_units"
                        ),
                        "hasRestoredArm": True,
                        "ei": mu_i,
                        "ei_se": ei_se_p,
                        "ed": mu_d,
                        "ed_se": ed_se_p,
                        "er": mu_r,
                        "er_se": er_se_p,
                        "se_del_c": se_del,
                        "se_rest_c": se_rest,
                    }
                    t_crit_raw_u = _sa.student_t_crit_975_continuous(paired_res_df_cont)
                    assay_prov_id = str(exp_dict.get("assayProvenanceId") or "").strip()
                    ref_lfc_sign = model_intact_lfc if abs(model_intact_lfc) > 1e-12 else mu_i

                    (
                        axis_baseline_binding_ok,
                        axis_baseline_binding_status,
                        axis_loading_shift_ok,
                        axis_loading_shift_status,
                        axis_occ_shift_ok,
                        axis_occ_shift_status,
                    ) = _audit_loading_and_occupancy_units(paired_unit_lists, ref_lfc_sign)

                    # S-08 (2A): Audit paired `mediatorDeletionSiteOccupancy` / `restoredSiteOccupancy` if supplied
                    paired_non_intact_map: dict[str, dict[str, list[dict[str, Any]]]] = {
                        "intact": {f"u{idx_u}": ul_x for idx_u, ul_x in enumerate(paired_unit_lists)},
                        "mediator_deletion": {
                            f"u{idx_u}": [
                                {"siteOccupancy": x["mediatorDeletionSiteOccupancy"]}
                                for x in ul_x
                                if x.get("mediatorDeletionSiteOccupancy") is not None
                            ]
                            for idx_u, ul_x in enumerate(paired_unit_lists)
                        },
                        "restored": {
                            f"u{idx_u}": [
                                {"siteOccupancy": x["restoredSiteOccupancy"]}
                                for x in ul_x
                                if x.get("restoredSiteOccupancy") is not None
                            ]
                            for idx_u, ul_x in enumerate(paired_unit_lists)
                        },
                    }
                    req_p_non_intact_occ = bool(exp_dict.get("requireNonIntactOccupancyVerification"))
                    p_non_intact_ok, p_non_intact_reasons = _sa.audit_non_intact_arm_assays(
                        paired_non_intact_map,
                        require_non_intact_occupancy=req_p_non_intact_occ,
                    )
                    has_p_del_occ = any(bool(ul_d) for ul_d in paired_non_intact_map["mediator_deletion"].values())
                    has_p_rest_occ = any(bool(ul_r) for ul_r in paired_non_intact_map["restored"].values())
                    computed_from_raw_units["nonIntactArmOccupancyVerified"] = bool(
                        p_non_intact_ok and has_p_del_occ and has_p_rest_occ
                    )
                    if not p_non_intact_ok:
                        for pnir in p_non_intact_reasons:
                            if pnir not in raw_unit_rejection_reasons:
                                raw_unit_rejection_reasons.append(pnir)
                        axis_occ_shift_ok = False
                        axis_occ_shift_status = "failed_non_intact_arm_occupancy_audit"

                    # 3. Experimental off-target / editing specificity control (`unrelatedControlLog2FC`) across biological units
                    spec_ctrl_ok = False
                    if len(unit_u_vals) == n_u:
                        mu_u_ctrl = math.fsum(unit_u_vals) / n_u
                        diff_ud = [vu - vd for vu, vd in zip(unit_u_vals, unit_d_vals)]
                        mu_ud = math.fsum(diff_ud) / n_u
                        se_ud = _se_1d(diff_ud, mu_ud)
                        eff_ui = mu_u_ctrl - mu_i
                        if paired_contrasts is not None:
                            mu_ud, se_ud = paired_contrasts[("unrelated_control", "mediator_deletion")]
                            eff_ui, _ = paired_contrasts[("unrelated_control", "intact")]
                        unrel_gain_u = mu_ud if mu_i > 0.0 else -mu_ud
                        if (
                            not batch_confounded
                            and abs(eff_ui) <= 0.25 * max(1e-9, abs(mu_i))
                            and (unrel_gain_u / se_ud) >= t_crit_raw_u
                        ):
                            spec_ctrl_ok = True
                        elif not batch_confounded:
                            raw_unit_rejection_reasons.append("unrelated_control_specificity_failed_in_raw_units")
                    else:
                        raw_unit_rejection_reasons.append("missing_unrelated_control_biological_unit_measurements")
                    axis_spec_ctrl_ok = spec_ctrl_ok

                    if not assay_prov_id:
                        raw_unit_rejection_reasons.append("missing_assay_provenance_id")

                    if (
                        not batch_confounded
                        and axis_baseline_binding_ok
                        and axis_loading_shift_ok
                        and axis_occ_shift_ok
                        and spec_ctrl_ok
                        and bool(assay_prov_id)
                    ):
                        raw_multi_assay_units_verified = True
            else:
                raw_unit_rejection_reasons.append("insufficient_independent_biological_units_min_2_required")

        if has_raw_unit_input:
            # Raw unit observations ALWAYS take precedence over user-declared boolean claims (`bool_claims_all_true` cannot mask contradictory raw observations!)
            eff_bool_ok = bool(raw_multi_assay_units_verified)
            if raw_unit_rejection_reasons:
                for rr in raw_unit_rejection_reasons:
                    if rr not in reasons:
                        reasons.append(rr)
            if not eff_bool_ok:
                reasons.append("missing_or_false_experimental_assay_flags")
        else:
            eff_bool_ok = bool(bool_claims_all_true and not batch_confounded)
            if bool_claims_all_true and not batch_confounded:
                axis_baseline_binding_ok = True
                axis_baseline_binding_status = "declared_boolean_claim_only"
                axis_loading_shift_ok = True
                axis_loading_shift_status = "declared_boolean_claim_only"
                axis_occ_shift_ok = True
                axis_occ_shift_status = "declared_boolean_claim_only"
                axis_spec_ctrl_ok = True
            if not eff_bool_ok:
                reasons.append("missing_or_false_experimental_assay_flags")

        decl_gene = _sa.normalize_gene_symbol(str(exp_dict.get("targetGene") or ""))
        mod_gene = _sa.normalize_gene_symbol(str(model_target_gene or ""))
        gene_ok = bool(decl_gene and mod_gene and decl_gene == mod_gene)
        if not gene_ok:
            reasons.append("target_gene_identity_missing_or_mismatched")

        decl_pert = str(exp_dict.get("perturbedMirna") or "").strip()
        mod_pert = str(model_pert_mirna or "").strip()
        pert_ok = bool(decl_pert and mod_pert and decl_pert == mod_pert)
        if not pert_ok:
            reasons.append("perturbed_mirna_identity_missing_or_mismatched")

        # Preserve FULL versioned transcriptId / sequence hash per site (Round-21 Item 5: NEVER strip `.split(".", 1)[0]`
        # or compare coordinates and transcript IDs as disconnected marginal sets!)
        def _parse_site_spec(s_raw: Any) -> tuple[str, str, str, str, int, int] | None:
            if isinstance(s_raw, dict):
                g_m = str(s_raw.get("guide") or s_raw.get("mirna") or "").strip()
                gn_m = _sa.normalize_gene_symbol(str(s_raw.get("gene") or s_raw.get("targetGene") or ""))
                us_m = int(s_raw.get("utrStart") or s_raw.get("start") or 0)
                ue_m = int(s_raw.get("utrEnd") or s_raw.get("end") or 0)
                raw_tx_m = str(s_raw.get("transcriptId") or s_raw.get("utrSequenceSha256") or "").strip()
                tx_m = _sa._normalize_site_override_tx_selector(raw_tx_m) if raw_tx_m else ""
                cs_m = _sa._normalize_site_coordinate_system(s_raw.get("coordinateSystem"), default_empty=True)
                return (g_m, gn_m, tx_m, cs_m, us_m, ue_m) if (g_m and gn_m and us_m >= 1 and ue_m >= us_m) else None
            if isinstance(s_raw, (list, tuple)) and len(s_raw) >= 4:
                g_m = str(s_raw[0]).strip()
                gn_m = _sa.normalize_gene_symbol(str(s_raw[1]))
                us_m = int(s_raw[2])
                ue_m = int(s_raw[3])
                raw_tx_m = str(s_raw[4] or "").strip() if len(s_raw) >= 5 else ""
                tx_m = _sa._normalize_site_override_tx_selector(raw_tx_m) if raw_tx_m else ""
                cs_m = _sa._normalize_site_coordinate_system(s_raw[5], default_empty=True) if len(s_raw) >= 6 else ""
                return (g_m, gn_m, tx_m, cs_m, us_m, ue_m) if (g_m and gn_m and us_m >= 1 and ue_m >= us_m) else None
            return None

        decl_g_set = {
            str(x).strip()
            for x in ((exp_dict.get("mediatorGuides") or ()) or (exp_dict.get("mediatorTfRegulators") or ()))
            if str(x).strip()
        }
        mod_g_set = {str(x).strip() for x in model_guides if str(x).strip()}
        decl_s_parsed = [p for p in (_parse_site_spec(s) for s in (exp_dict.get("mediatorSites") or ())) if p is not None]
        mod_s_parsed = [p for p in (_parse_site_spec(s) for s in model_sites) if p is not None]

        raw_mod_tx_top = str((perturbation_payload or {}).get("transcriptId") or exp_dict.get("modelTranscriptId") or "").strip()
        mod_tx_top = _sa._normalize_site_override_tx_selector(raw_mod_tx_top) if raw_mod_tx_top else ""
        raw_decl_tx_top = str(exp_dict.get("transcriptId") or "").strip()
        decl_tx_top = _sa._normalize_site_override_tx_selector(raw_decl_tx_top) if raw_decl_tx_top else ""
        mod_cs_top = _sa._normalize_site_coordinate_system(
            (perturbation_payload or {}).get("coordinateSystem") or exp_dict.get("modelCoordinateSystem"),
            default_empty=True,
        )
        decl_cs_top = _sa._normalize_site_coordinate_system(exp_dict.get("coordinateSystem"), default_empty=True)

        # Parse optional explicit coordinate conversions (`coordinateConversions` / `coordinateLiftoverProvenance`)
        raw_convs = exp_dict.get("coordinateConversions") or exp_dict.get("coordinateLiftoverProvenance")
        conv_map: dict[tuple[str, str, int, int], tuple[str, str, int, int, dict[str, Any]]] = {}
        conv_records: list[dict[str, Any]] = []
        conv_provenance_ok = True
        if raw_convs is not None:
            if not isinstance(raw_convs, list):
                conv_provenance_ok = False
                reasons.append("invalid_coordinate_conversion_provenance")
            else:
                for idx_cv, cv in enumerate(raw_convs):
                    if not isinstance(cv, dict):
                        conv_provenance_ok = False
                        reasons.append("invalid_coordinate_conversion_provenance")
                        break
                    f_tx = _sa._normalize_site_override_tx_selector(str(cv.get("fromTranscriptId") or "")) if str(cv.get("fromTranscriptId") or "").strip() else ""
                    t_tx = _sa._normalize_site_override_tx_selector(str(cv.get("toTranscriptId") or "")) if str(cv.get("toTranscriptId") or "").strip() else ""
                    f_cs = _sa._normalize_site_coordinate_system(cv.get("fromCoordinateSystem"), default_empty=True) or "utr_1based"
                    t_cs = _sa._normalize_site_coordinate_system(cv.get("toCoordinateSystem"), default_empty=True) or "utr_1based"
                    f_s = int(cv.get("fromStart") or 0)
                    f_e = int(cv.get("fromEnd") or 0)
                    t_s = int(cv.get("toStart") or 0)
                    t_e = int(cv.get("toEnd") or 0)
                    c_meth = str(cv.get("conversionMethod") or "").strip()
                    c_prov = str(cv.get("alignmentProvenance") or cv.get("chainOrCigar") or cv.get("rationale") or "").strip()
                    if not (f_s >= 1 and f_e >= f_s and t_s >= 1 and t_e >= t_s and c_meth and c_prov):
                        conv_provenance_ok = False
                        reasons.append("incomplete_coordinate_conversion_provenance")
                        break
                    rec_cv = {
                        "index": idx_cv,
                        "fromTranscriptId": f_tx or None,
                        "fromCoordinateSystem": f_cs,
                        "fromStart": f_s,
                        "fromEnd": f_e,
                        "toTranscriptId": t_tx or None,
                        "toCoordinateSystem": t_cs,
                        "toStart": t_s,
                        "toEnd": t_e,
                        "conversionMethod": c_meth,
                        "alignmentProvenance": c_prov,
                    }
                    conv_map[(f_tx, f_cs, f_s, f_e)] = (t_tx, t_cs, t_s, t_e, rec_cv)

        any_tx_specified = bool(
            mod_tx_top or decl_tx_top or any(p[2] for p in mod_s_parsed) or any(p[2] for p in decl_s_parsed)
        )
        any_cs_specified = bool(
            mod_cs_top or decl_cs_top or any(p[3] for p in mod_s_parsed) or any(p[3] for p in decl_s_parsed) or bool(conv_map)
        )

        mod_full_tuples: set[tuple[str, str, str, str, int, int]] = set()
        for g_m, gn_m, tx_m, cs_m, us_m, ue_m in mod_s_parsed:
            eff_tx_m = tx_m or mod_tx_top
            eff_cs_m = (cs_m or mod_cs_top or "utr_1based") if any_cs_specified else ""
            mod_full_tuples.add((g_m, gn_m, eff_tx_m, eff_cs_m, us_m, ue_m))

        decl_mapped_tuples: set[tuple[str, str, str, str, int, int]] = set()
        for g_d, gn_d, tx_d, cs_d, us_d, ue_d in decl_s_parsed:
            eff_tx_d = tx_d or decl_tx_top
            eff_cs_d = (cs_d or decl_cs_top or "utr_1based") if any_cs_specified else ""
            ck_from = (eff_tx_d, eff_cs_d or "utr_1based", us_d, ue_d)
            if ck_from in conv_map and conv_provenance_ok:
                m_tx, m_cs, m_s, m_e, rec_used = conv_map[ck_from]
                conv_records.append(rec_used)
                decl_mapped_tuples.add((g_d, gn_d, m_tx, m_cs if any_cs_specified else "", m_s, m_e))
            else:
                decl_mapped_tuples.add((g_d, gn_d, eff_tx_d, eff_cs_d, us_d, ue_d))

        decl_s_core = {(p[0], p[1], p[4], p[5]) for p in decl_mapped_tuples}
        mod_s_core = {(p[0], p[1], p[4], p[5]) for p in mod_full_tuples}

        coord_sys_ok = bool(conv_provenance_ok)
        site_id_ok = False
        if eff_med_scope == "site_only":
            all_sites_on_target_gene = bool(
                mod_full_tuples
                and mod_gene
                and all(p[1] == mod_gene for p in mod_full_tuples)
                and decl_mapped_tuples
                and all(p[1] == mod_gene for p in decl_mapped_tuples)
            )
            if not all_sites_on_target_gene:
                reasons.append("mediator_site_gene_missing_or_mismatched_with_target_gene")
            if any_tx_specified and (
                any(not p[2] for p in mod_full_tuples) or any(not p[2] for p in decl_mapped_tuples)
            ):
                coord_sys_ok = False
                reasons.append("transcript_id_missing_or_mismatched")
            if not (mod_s_core and decl_s_core == mod_s_core):
                reasons.append("mediator_site_coordinates_or_guide_mismatched")
            elif mod_full_tuples != decl_mapped_tuples:
                coord_sys_ok = False
                mod_cs_vals = {p[3] for p in mod_full_tuples}
                decl_cs_vals = {p[3] for p in decl_mapped_tuples}
                if any_cs_specified and mod_cs_vals != decl_cs_vals:
                    reasons.append("coordinate_system_missing_or_mismatched")
                reasons.append("mediator_site_transcript_coordinate_pair_mismatched")
            if mod_g_set and decl_g_set and decl_g_set != mod_g_set:
                reasons.append("declared_mediator_guides_conflict_with_model_guides")
            site_id_ok = bool(
                all_sites_on_target_gene
                and mod_full_tuples
                and len(mod_s_parsed) == len(decl_s_parsed)
                and mod_full_tuples == decl_mapped_tuples
                and coord_sys_ok
                and (not (mod_g_set and decl_g_set) or decl_g_set == mod_g_set)
            )
            mediator_id_ok = site_id_ok
        else:
            mediator_id_ok = bool(mod_g_set and decl_g_set == mod_g_set)
            if not mediator_id_ok:
                reasons.append("mediator_guide_identity_missing_or_mismatched")
            if decl_s_core and mod_gene and any(p[1] != mod_gene for p in decl_s_core):
                mediator_id_ok = False
                reasons.append("declared_site_on_different_target_gene")

        identity_ok = bool(gene_ok and pert_ok and mediator_id_ok)

        # Require EXPLICIT `independentBiologicalUnits >= 2` AND `residualDf >= 1` (Round-21 Item 5: NEVER pass when omitted!)
        bio_units_ok = True
        if computed_from_raw_units is not None:
            eff_n_units: int | None = int(computed_from_raw_units["nUnits"])
            eff_res_df: int | None = int(computed_from_raw_units["residualDf"])
            decl_audit["independentBiologicalUnits"] = eff_n_units
            decl_audit["residualDf"] = eff_res_df
            decl_audit["designPairing"] = str(computed_from_raw_units.get("pairingMode") or "paired")
        else:
            raw_n_units = exp_dict.get("independentBiologicalUnits")
            raw_res_df = exp_dict.get("residualDf")
            if raw_n_units is None or isinstance(raw_n_units, bool):
                bio_units_ok = False
                eff_n_units = None
                reasons.append("missing_independent_biological_units_min_2_required")
            else:
                eff_n_units = int(raw_n_units)
                if eff_n_units < 2:
                    bio_units_ok = False
                    reasons.append("insufficient_independent_biological_units_min_2_required")
            if raw_res_df is None or isinstance(raw_res_df, bool):
                bio_units_ok = False
                eff_res_df = None
                reasons.append("missing_experimental_residual_df_min_1_required")
            else:
                eff_res_df = int(raw_res_df)
                if eff_res_df < 1:
                    bio_units_ok = False
                    reasons.append("insufficient_experimental_residual_df_min_1_required")

        is_three_arm_no_restore = bool(
            computed_from_raw_units is not None and not bool(computed_from_raw_units.get("hasRestoredArm", True))
        )
        if computed_from_raw_units is not None:
            raw_ei: Any = computed_from_raw_units["ei"]
            raw_ei_se: Any = computed_from_raw_units["ei_se"]
            raw_ed: Any = computed_from_raw_units["ed"]
            raw_ed_se: Any = computed_from_raw_units["ed_se"]
            raw_er: Any = computed_from_raw_units["er"]
            raw_er_se: Any = computed_from_raw_units["er_se"]
        else:
            raw_ei = exp_dict.get("intactEffectLog2FC", exp_dict.get("intactPathwayEffectLog2FC"))
            raw_ei_se = exp_dict.get("intactEffectSeLog2FC", exp_dict.get("intactPathwayEffectSE", exp_dict.get("intactEffectSE")))
            raw_ed = exp_dict.get("mediatorDeletionEffectLog2FC", exp_dict.get("mediatorDeletedEffectLog2FC"))
            raw_ed_se = exp_dict.get(
                "mediatorDeletionSeLog2FC",
                exp_dict.get("mediatorDeletedEffectSE", exp_dict.get("mediatorDeletionEffectSE")),
            )
            raw_er = exp_dict.get("restoredEffectLog2FC", exp_dict.get("restoredPathwayEffectLog2FC"))
            raw_er_se = exp_dict.get("restoredEffectSeLog2FC", exp_dict.get("restoredEffectSE", exp_dict.get("restoredPathwayEffectSE")))

        core_quant_present = all(
            x is not None and not isinstance(x, bool) and math.isfinite(float(x))
            for x in (raw_ei, raw_ei_se, raw_ed, raw_ed_se)
        )
        rest_quant_present = all(
            x is not None and not isinstance(x, bool) and math.isfinite(float(x))
            for x in (raw_er, raw_er_se)
        )
        quant_present = core_quant_present and (rest_quant_present or is_three_arm_no_restore)
        decl_audit["quantitativeMeasurementsProvided"] = quant_present
        decl_audit["rescueRestorationMeasured"] = bool(rest_quant_present and not is_three_arm_no_restore)
        quant_ok = False
        quant_3arm_spec_ok = False
        contrast_se_prov: str | None = None
        if quant_present and bio_units_ok:
            ei, ei_se = float(raw_ei), float(raw_ei_se)
            ed, ed_se = float(raw_ed), float(raw_ed_se)
            er = float(raw_er) if rest_quant_present else None
            er_se = float(raw_er_se) if rest_quant_present else None
            decl_audit["intactEffectLog2FC"] = round(ei, 6)
            decl_audit["intactEffectSeLog2FC"] = round(ei_se, 6)
            decl_audit["mediatorDeletionEffectLog2FC"] = round(ed, 6)
            decl_audit["mediatorDeletionSeLog2FC"] = round(ed_se, 6)
            decl_audit["restoredEffectLog2FC"] = round(er, 6) if er is not None else None
            decl_audit["restoredEffectSeLog2FC"] = round(er_se, 6) if er_se is not None else None
            if ei_se <= 0.0 or ed_se <= 0.0 or (er_se is not None and er_se <= 0.0):
                reasons.append("non_positive_experimental_standard_error")
            else:
                design_pairing_norm = str(exp_dict.get("designPairing") or "").strip().lower()
                contrast_se_src_norm = str(exp_dict.get("contrastSeSource") or "").strip().lower()
                raw_del_c_se = exp_dict.get("deletionContrastSeLog2FC")
                raw_rest_c_se = exp_dict.get("restorationContrastSeLog2FC")
                raw_cov_id = exp_dict.get("intactDeletionCovarianceLog2FC")
                raw_cov_rd = exp_dict.get("restoredDeletionCovarianceLog2FC")
                cov_valid = True
                se_del_c = 0.0
                se_rest_c: float | None = 0.0

                if computed_from_raw_units is not None:
                    se_del_c = float(computed_from_raw_units["se_del_c"])
                    se_rest_c = float(computed_from_raw_units["se_rest_c"]) if computed_from_raw_units["se_rest_c"] is not None else None
                    contrast_se_prov = str(computed_from_raw_units.get("contrastProv") or "computed_from_raw_paired_biological_units")
                elif raw_del_c_se is not None and raw_rest_c_se is not None:
                    se_del_c = float(raw_del_c_se)
                    se_rest_c = float(raw_rest_c_se)
                    if se_del_c <= 0.0 or se_rest_c <= 0.0 or not (math.isfinite(se_del_c) and math.isfinite(se_rest_c)):
                        cov_valid = False
                        reasons.append("invalid_contrast_covariance_or_se")
                    else:
                        contrast_se_prov = (
                            "explicit_paired_contrast_se"
                            if design_pairing_norm == "paired"
                            else "explicit_contrast_se"
                        )
                elif raw_cov_id is not None and raw_cov_rd is not None and er_se is not None:
                    cov_id_f = float(raw_cov_id)
                    cov_rd_f = float(raw_cov_rd)
                    var_del_c = ei_se * ei_se + ed_se * ed_se - 2.0 * cov_id_f
                    var_rest_c = er_se * er_se + ed_se * ed_se - 2.0 * cov_rd_f
                    if (
                        abs(cov_id_f) > ei_se * ed_se + 1e-12
                        or abs(cov_rd_f) > er_se * ed_se + 1e-12
                        or var_del_c <= 0.0
                        or var_rest_c <= 0.0
                    ):
                        cov_valid = False
                        reasons.append("invalid_contrast_covariance_or_se")
                    else:
                        se_del_c = math.sqrt(var_del_c)
                        se_rest_c = math.sqrt(var_rest_c)
                        contrast_se_prov = "paired_covariance_propagated_contrast_se"
                elif design_pairing_norm == "paired":
                    cov_valid = False
                    reasons.append("paired_design_requires_paired_contrast_se_or_covariance")
                elif design_pairing_norm in {"unpaired", "independent", "independent_groups", "unpaired_independent_clones"} and (
                    contrast_se_src_norm in {"", "unpaired_independent_groups", "two_sample_welch_or_ols", "independent_arm_ses"}
                ) and er_se is not None:
                    se_del_c = math.sqrt(ei_se * ei_se + ed_se * ed_se)
                    se_rest_c = math.sqrt(er_se * er_se + ed_se * ed_se)
                    contrast_se_prov = "unpaired_independent_arm_ses"
                else:
                    cov_valid = False
                    reasons.append("missing_contrast_se_provenance_and_design_pairing")

                partial_quant_ok = False
                summary_spec_ok = True
                raw_eu_s = exp_dict.get("unrelatedControlEffectLog2FC", exp_dict.get("unrelatedControlLog2FC"))
                raw_eu_se_s = exp_dict.get("unrelatedControlSeLog2FC", exp_dict.get("unrelatedControlEffectSE"))
                if computed_from_raw_units is None and (raw_eu_s is not None or bool(exp_dict.get("requireUnrelatedControlSpecificity"))):
                    if raw_eu_s is None or isinstance(raw_eu_s, bool) or not math.isfinite(float(raw_eu_s)):
                        summary_spec_ok = False
                        reasons.append("missing_unrelated_control_effect_in_summary")
                    else:
                        eu_f = float(raw_eu_s)
                        eu_se_f = float(raw_eu_se_s) if (raw_eu_se_s is not None and not isinstance(raw_eu_se_s, bool)) else ei_se
                        se_ud_s = math.sqrt(max(1e-12, eu_se_f * eu_se_f + ed_se * ed_se))
                        crit_u_s = _sa._student_t_crit_975(int(eff_res_df)) if (eff_res_df is not None and int(eff_res_df) >= 1) else 1.96
                        unrel_gain_s = (eu_f - ed) if ei > 0.0 else (ed - eu_f)
                        if not (abs(eu_f - ei) <= 0.25 * max(1e-9, abs(ei)) and (unrel_gain_s / se_ud_s) >= crit_u_s):
                            summary_spec_ok = False
                            reasons.append("unrelated_control_specificity_failed_in_summary")

                mediated_fraction_audit: dict[str, Any] | None = None
                if cov_valid and se_del_c > 0.0 and (is_three_arm_no_restore or (se_rest_c is not None and se_rest_c > 0.0)):
                    res_df_cont = (
                        float(computed_from_raw_units["residualDfContinuous"])
                        if (computed_from_raw_units is not None and computed_from_raw_units.get("residualDfContinuous") is not None)
                        else (float(eff_res_df) if (eff_res_df is not None and float(eff_res_df) >= 1.0) else 1.0)
                    )
                    crit_z = (
                        _sa.student_t_crit_975_continuous(res_df_cont)
                        if (eff_res_df is not None or computed_from_raw_units is not None)
                        else 1.96
                    )
                    intact_df_cont = (
                        float(computed_from_raw_units["intactDfContinuous"])
                        if (computed_from_raw_units is not None and computed_from_raw_units.get("intactDfContinuous") is not None)
                        else res_df_cont
                    )
                    crit_z_intact = (
                        _sa.student_t_crit_975_continuous(max(1.0, intact_df_cont))
                        if (eff_res_df is not None or computed_from_raw_units is not None)
                        else 1.96
                    )
                    same_sign_intact = (ei * model_intact_lfc) > 0.0 and abs(ei) >= float(min_detectable_abs_log2fc)
                    z_intact = abs(ei) / ei_se
                    del_drop = ei - ed if ei > 0.0 else ed - ei
                    z_del = del_drop / se_del_c
                    del_collapsed = abs(ed) <= 0.50 * abs(ei)
                    # S-05: Exact bivariate delta SE & Fieller's theorem 95% confidence set using `Cov(ei, ed) = 0.5 * (Var(ei) + Var(ed) - Var(ei - ed))`
                    cov_id_eff = max(
                        -ei_se * ed_se,
                        min(ei_se * ed_se, 0.5 * (ei_se * ei_se + ed_se * ed_se - se_del_c * se_del_c)),
                    )
                    mediated_fraction_audit = _sa.compute_mediated_fraction_delta_and_fieller(
                        ei, ed, ei_se * ei_se, ed_se * ed_se, cov_id_eff, res_df_cont
                    )
                    emp_red_share = (ei - ed) / ei if abs(ei) > 1e-12 else 0.0
                    se_red_share = float(mediated_fraction_audit["bivariateDeltaSe"])
                    fieller_ci = mediated_fraction_audit["fiellerCi95"]
                    fieller_covers_model = (
                        (float(fieller_ci[0]) - 0.08 <= model_reduction_share <= float(fieller_ci[1]) + 0.08)
                        if bool(mediated_fraction_audit["fiellerBounded"]) and fieller_ci[0] is not None and fieller_ci[1] is not None
                        else (abs(emp_red_share - model_reduction_share) <= (crit_z * se_red_share + 0.08))
                    )
                    if is_three_arm_no_restore:
                        quant_ok = False
                        quant_3arm_spec_ok = bool(
                            summary_spec_ok
                            and same_sign_intact
                            and z_intact >= crit_z_intact
                            and del_collapsed
                            and z_del >= crit_z
                        )
                        partial_quant_ok = bool(
                            raw_multi_assay_units_verified
                            and summary_spec_ok
                            and same_sign_intact
                            and z_intact >= crit_z_intact
                            and emp_red_share >= 0.20
                            and z_del >= crit_z
                            and fieller_covers_model
                        )
                    else:
                        assert er is not None and se_rest_c is not None
                        rest_gain = er - ed if ei > 0.0 else ed - er
                        z_rest = rest_gain / se_rest_c
                        rest_recovered = (er * ei) > 0.0 and abs(er) >= 0.50 * abs(ei)
                        quant_ok = bool(
                            summary_spec_ok
                            and same_sign_intact
                            and z_intact >= crit_z_intact
                            and del_collapsed
                            and z_del >= crit_z
                            and rest_recovered
                            and z_rest >= crit_z
                        )
                        quant_3arm_spec_ok = quant_ok
                        partial_quant_ok = bool(
                            summary_spec_ok
                            and same_sign_intact
                            and z_intact >= crit_z_intact
                            and emp_red_share >= 0.20
                            and z_del >= crit_z
                            and (er * ei) > 0.0
                            and z_rest >= crit_z
                            and fieller_covers_model
                        )
                    if not (quant_ok or quant_3arm_spec_ok) and not (partial_model_in and partial_quant_ok):
                        reasons.append("quantitative_deletion_or_restoration_criteria_failed")
        elif not quant_present:
            mediated_fraction_audit = None
            partial_quant_ok = False
            reasons.append("missing_quantitative_deletion_restoration_effect_and_se")
        else:
            mediated_fraction_audit = None
            partial_quant_ok = False

        axis_del_dep_ok = False
        axis_del_dep_status = "not_measured"
        axis_restore_ok = False
        axis_restore_status = "not_measured"
        if batch_confounded:
            axis_del_dep_status = "indeterminate_batch_confounded"
            axis_restore_status = "indeterminate_batch_confounded" if not is_three_arm_no_restore else "not_measured"
        elif quant_present and bio_units_ok:
            if is_three_arm_no_restore:
                axis_del_dep_ok = bool(quant_3arm_spec_ok or (partial_model_in and partial_quant_ok))
                axis_del_dep_status = "supported" if axis_del_dep_ok else "failed"
                axis_restore_ok = False
                axis_restore_status = "not_measured"
            else:
                axis_del_dep_ok = bool(
                    (quant_ok or (partial_model_in and partial_quant_ok))
                    and (not has_raw_unit_input or axis_spec_ctrl_ok)
                )
                axis_del_dep_status = "supported" if axis_del_dep_ok else "failed"
                axis_restore_ok = bool(quant_ok or (partial_model_in and partial_quant_ok))
                axis_restore_status = "supported" if axis_restore_ok else "failed"

        loading_and_occ_concordant = bool(axis_loading_shift_ok and axis_occ_shift_ok and not batch_confounded)
        evidence_axes = {
            "baselineBindingVerified": bool(axis_baseline_binding_ok),
            "baselineBindingStatus": axis_baseline_binding_status,
            "deletionDependencySupported": bool(axis_del_dep_ok and not batch_confounded),
            "deletionDependencyStatus": axis_del_dep_status,
            "loadingAndOccupancyShiftConcordant": loading_and_occ_concordant,
            "ago2LoadingShiftStatus": axis_loading_shift_status,
            "siteOccupancyShiftStatus": axis_occ_shift_status,
            "restorationRescueSupported": bool(axis_restore_ok and not batch_confounded and not is_three_arm_no_restore),
            "restorationStatus": axis_restore_status,
            "batchDeconfounded": bool(not batch_confounded),
            "batchConfounded": bool(batch_confounded),
        }

        # Complete/experimental proof STRICTLY requires ALL 4 experimental axes (including restoration rescue!) + unconfounded batches!
        eff_quant_complete = bool(quant_ok and not is_three_arm_no_restore and not batch_confounded)
        del_spec_3arm_supported = bool(
            (passed_model_in or partial_model_in)
            and raw_multi_assay_units_verified
            and identity_ok
            and bio_units_ok
            and not batch_confounded
            and is_three_arm_no_restore
            and (quant_3arm_spec_ok or (partial_model_in and partial_quant_ok))
        )
        concordant_complete = bool(
            passed_model_in
            and eff_bool_ok
            and identity_ok
            and bio_units_ok
            and not batch_confounded
            and eff_quant_complete
        )
        concordant_partial = bool(
            (not concordant_complete)
            and partial_model_in
            and eff_bool_ok
            and identity_ok
            and bio_units_ok
            and not batch_confounded
            and (not is_three_arm_no_restore)
            and partial_quant_ok
        )
        concordant_all = bool(concordant_complete or concordant_partial)
        site_specific_ok = bool((concordant_all or del_spec_3arm_supported) and eff_med_scope == "site_only" and site_id_ok)
        all_four_raw_axes_ok = bool(
            raw_multi_assay_units_verified
            and evidence_axes["baselineBindingVerified"]
            and evidence_axes["deletionDependencySupported"]
            and evidence_axes["loadingAndOccupancyShiftConcordant"]
            and evidence_axes["restorationRescueSupported"]
            and evidence_axes["batchDeconfounded"]
        )
        sensitivity = (computed_from_raw_units or {}).get("leaveOneDonorOutSensitivity") or []
        indispensable_donors = [r["omittedDonorId"] for r in sensitivity
                                if r.get("adjustedContrastEstimable") is False]
        if indispensable_donors:
            reasons.append("adjusted_contrast_depends_on_single_donor")
        model_shift_above_floor = abs(float(model_intact_lfc) - float(mediator_ko_lfc)) >= 0.05
        if not model_shift_above_floor:
            reasons.append("model_mediated_shift_below_empirical_detection_floor_0_05_log2fc")
        complete_raw_proven_ok = bool(
            all_four_raw_axes_ok
            and not indispensable_donors
            and concordant_complete
            and model_shift_above_floor
            and (site_specific_ok if eff_med_scope == "site_only" else True)
        )
        partial_raw_proven_ok = bool(
            all_four_raw_axes_ok and not indispensable_donors and concordant_partial and (site_specific_ok if eff_med_scope == "site_only" else True)
        )
        scope_verified = (
            "site_specific"
            if site_specific_ok
            else ("guide_level_only" if (concordant_all or del_spec_3arm_supported) else "none")
        )
        if batch_confounded:
            ui_label = "判定保留（処置群と実験バッチが交絡しているため媒介効果を識別不能）"
        elif indispensable_donors:
            ui_label = "全データでの調整推定。処置とバッチの識別が単一ドナーに依存"
        elif complete_raw_proven_ok and site_specific_ok:
            ui_label = "実測生データ反復（4群・復元含む全4証拠軸）により細胞内部位特異的媒介を確認"
        elif partial_raw_proven_ok and site_specific_ok:
            ui_label = "実測生データ反復（4群・復元含む全4証拠軸）により細胞内部位特異的部分媒介（複数部位協調）を確認"
        elif del_spec_3arm_supported:
            ui_label = "基準結合・装填占有変化・欠失依存を支持（復元群未測定のため完全立証は保留）"
        elif bool(concordant_complete and eff_med_scope == "site_only" and site_id_ok):
            ui_label = "申告された実験測定値とモデルが整合（部位特異的・要約入力）"
        elif concordant_all:
            ui_label = "申告された実験測定値とモデルが整合（ガイド単位）"
        else:
            ui_label = "申告された実験結果とモデルが不整合または未検証"

        conc_audit = {
            "evaluated": True,
            "effectiveMediationScope": eff_med_scope,
            "mediationScopeVerified": scope_verified,
            "modelMediationPassed": passed_model_in,
            "modelPartialMediationPassed": partial_model_in,
            "evidenceAxes": evidence_axes,
            "requiredAxesForCompleteProof": [
                "baselineBindingVerified",
                "deletionDependencySupported",
                "loadingAndOccupancyShiftConcordant",
                "restorationRescueSupported",
                "batchDeconfounded",
            ],
            "batchConfounded": bool(batch_confounded),
            "booleanAssayFlagsPassed": eff_bool_ok,
            "identityMatched": identity_ok,
            "siteSpecificIdentityMatched": site_id_ok,
            "coordinateSystemMatched": coord_sys_ok,
            "coordinateConversionAudit": {
                "convertedSiteCount": len(conv_records),
                "provenanceComplete": conv_provenance_ok,
                "conversions": conv_records,
            },
            "biologicalUnitDesignValid": bool(bio_units_ok and not batch_confounded),
            "contrastSeProvenance": contrast_se_prov,
            "mediatedFractionAudit": mediated_fraction_audit,
            "leaveOneDonorOutSensitivity": computed_from_raw_units.get("leaveOneDonorOutSensitivity") if computed_from_raw_units else None,
            "quantitativeDeletionAndRestorationPassed": bool(quant_ok and not is_three_arm_no_restore and not batch_confounded),
            "quantitativeDeletionAndSpecificityPassed": bool(quant_3arm_spec_ok and not batch_confounded),
            "rescueRestorationVerified": bool(quant_ok and not is_three_arm_no_restore and not batch_confounded),
            "partialMediationQuantitativePassed": bool(partial_quant_ok and not batch_confounded),
            "deletionSpecificMediationSupported": del_spec_3arm_supported,
            "userInputConcordantWithModel": concordant_complete,
            "declaredExperimentConcordantWithModel": concordant_complete,
            "partialMediationConcordantWithModel": concordant_partial,
            "siteSpecificExperimentalSupport": bool(concordant_complete and eff_med_scope == "site_only" and site_id_ok),
            "partialSiteSpecificExperimentalSupport": bool(concordant_partial and eff_med_scope == "site_only" and site_id_ok),
            "rawMultiAssayUnitsVerified": raw_multi_assay_units_verified,
            "nonIntactArmOccupancyVerified": bool((computed_from_raw_units or {}).get("nonIntactArmOccupancyVerified")),
            "nonIntactOccupancyVerificationStatus": (
                "verified_physical_non_intact_occupancy"
                if bool((computed_from_raw_units or {}).get("nonIntactArmOccupancyVerified"))
                else ("mrna_rescue_supported_occupancy_unverified" if raw_multi_assay_units_verified else "unverified")
            ),
            "indispensableDonors": indispensable_donors,
            "completeIntracellularMediationProven": complete_raw_proven_ok,
            "partialIntracellularMediationProven": partial_raw_proven_ok,
            "experimentalIntracellularMediationProven": complete_raw_proven_ok,
            "userFacingConcordanceLabel": ui_label,
            "concordant": concordant_complete,
            "rejectionReasons": reasons,
        }
        if batch_confounded:
            tier_out = "indeterminate_batch_confounded"
        elif indispensable_donors:
            tier_out = "adjusted_estimate_single_donor_dependent"
        elif complete_raw_proven_ok and site_specific_ok:
            tier_out = "verified_raw_biological_unit_site_specific_mediation"
        elif partial_raw_proven_ok and site_specific_ok:
            tier_out = "verified_raw_biological_unit_partial_site_mediation"
        elif complete_raw_proven_ok:
            tier_out = "verified_raw_biological_unit_guide_mediation"
        elif partial_raw_proven_ok:
            tier_out = "verified_raw_biological_unit_partial_guide_mediation"
        elif del_spec_3arm_supported:
            tier_out = "deletion_and_occupancy_supported_without_restoration"
        elif bool(concordant_complete and eff_med_scope == "site_only" and site_id_ok):
            tier_out = "user_input_concordant_with_model_site_specific_not_independent_proof"
        elif concordant_complete:
            tier_out = "user_input_concordant_with_model_guide_level_only_not_independent_proof"
        elif concordant_partial:
            tier_out = "user_input_concordant_with_model_partial_mediation_not_independent_proof"
        elif not (passed_model_in or partial_model_in):
            tier_out = "unverified_declared_claim_contradicts_failed_model_mediation"
        else:
            tier_out = "computational_in_model_dependency_with_unquantified_or_unmatched_claim"
        return decl_audit, conc_audit, concordant_complete, bool(concordant_complete and eff_med_scope == "site_only" and site_id_ok), complete_raw_proven_ok, tier_out, scope_verified

    req_scope_m = str(intervention_scope or "auto").strip().lower()
    if req_scope_m == "site_only" and not candidate_mediator_sites:
        return {
            "status": "not_evaluated_empty_site_list",
            "missingRequiredConditions": ["candidate_mediator_sites"],
            "inModelSiteSetDependencyVerified": "not_evaluated",
            "dominantSingleGuideIdentifiableInModel": False,
            "experimentalIntracellularMediationProven": False,
            "evidenceTier": "not_evaluated",
            "unrelatedControlPreserved": "not_evaluated",
            "restorationExact": "not_evaluated",
            "passed": False,
        }

    any_scalar_supplied = any(
        x is not None for x in (intact_mediated_lfc, mediator_ko_lfc, unrelated_ko_lfc, restored_lfc)
    )
    if any_scalar_supplied:
        missing_sc = [
            lbl_m
            for lbl_m, val_m in (
                ("intact", intact_mediated_lfc),
                ("mediator_ko", mediator_ko_lfc),
                ("unrelated_control_ko", unrelated_ko_lfc),
                ("restored", restored_lfc),
            )
            if val_m is None
        ]
        if missing_sc:
            return {
                "status": "not_evaluated",
                "missingRequiredConditions": missing_sc,
                "inModelSiteSetDependencyVerified": "not_evaluated",
                "dominantSingleGuideIdentifiableInModel": False,
                "experimentalIntracellularMediationProven": False,
                "evidenceTier": "not_evaluated",
                "unrelatedControlPreserved": "not_evaluated",
                "restorationExact": "not_evaluated",
                "passed": False,
            }
        assert intact_mediated_lfc is not None
        assert mediator_ko_lfc is not None
        assert unrelated_ko_lfc is not None
        assert restored_lfc is not None
        intact_v = float(intact_mediated_lfc)
        if abs(intact_v) <= 1e-12:
            return {
                "status": "not_evaluated_zero_baseline_attribution",
                "intactValue": intact_v,
                "inModelSiteSetDependencyVerified": "not_evaluated",
                "dominantSingleGuideIdentifiableInModel": False,
                "experimentalIntracellularMediationProven": False,
                "evidenceTier": "not_evaluated",
                "unrelatedControlPreserved": "not_evaluated",
                "restorationExact": "not_evaluated",
                "passed": False,
            }
        med_ko_v = float(mediator_ko_lfc)
        unrel_v = float(unrelated_ko_lfc)
        restored_v = float(restored_lfc)
        collapsed_ratio = abs(med_ko_v) / max(1e-15, abs(intact_v))
        reduction_sh_sc = (intact_v - med_ko_v) / intact_v
        unrel_preserved = bool(
            abs(unrel_v - intact_v) <= 0.25 * abs(intact_v)
            and abs(med_ko_v - unrel_v) > 0.50 * abs(intact_v)
        )
        restored_exact = abs(restored_v - intact_v) <= 1e-12
        passed_scalar = bool(collapsed_ratio <= 0.05 and unrel_preserved and restored_exact)
        partial_scalar = bool(
            (not passed_scalar)
            and 0.25 <= reduction_sh_sc < 0.95
            and abs(unrel_v - intact_v) <= 0.25 * abs(intact_v)
            and abs(med_ko_v - unrel_v) >= 0.20 * abs(intact_v)
            and restored_exact
        )
        pert_m_sc = str((perturbation_payload or {}).get("mirna") or "")
        decl_sc, conc_sc, exp_conc_sc, site_sup_sc, raw_proven_sc, tier_sc, scope_ver_sc = _evaluate_experimental_concordance(
            passed_model_in=passed_scalar,
            partial_model_in=partial_scalar,
            model_reduction_share=reduction_sh_sc,
            model_intact_lfc=intact_v,
            model_target_gene=target_gene,
            model_pert_mirna=pert_m_sc,
            model_guides=list(candidate_mediator_guides or []),
            model_sites=list(candidate_mediator_sites or []),
        )
        model_verif_sc = {
            "evaluated": True,
            "passed": passed_scalar,
            "partialMediationInModel": partial_scalar,
            "mediatorReductionShare": round(reduction_sh_sc, 6),
            "targetGene": target_gene or None,
            "perturbedMirna": pert_m_sc or None,
            "intactAttributionLog2FC": round(intact_v, 8),
            "mediatorKnockoutAttributionLog2FC": round(med_ko_v, 8),
            "unrelatedControlKnockoutAttributionLog2FC": round(unrel_v, 8),
            "restoredAttributionLog2FC": round(restored_v, 8),
            "mediatorCollapseRatio": round(collapsed_ratio, 8),
            "unrelatedControlPreserved": unrel_preserved,
            "restorationExact": restored_exact,
        }
        return {
            "status": "evaluated",
            "intactAttributionLog2FC": round(intact_v, 8),
            "mediatorKnockoutAttributionLog2FC": round(med_ko_v, 8),
            "unrelatedControlKnockoutAttributionLog2FC": round(unrel_v, 8),
            "restoredAttributionLog2FC": round(restored_v, 8),
            "mediatorCollapseRatio": round(collapsed_ratio, 8),
            "mediatorReductionShare": round(reduction_sh_sc, 6),
            "partialMediationInModel": partial_scalar,
            "unrelatedControlPreserved": unrel_preserved,
            "restorationExact": restored_exact,
            "inModelSiteSetDependencyVerified": passed_scalar if req_scope_m == "site_only" else "not_evaluated_scalar_input",
            "inModelGuideOrSiteDependencyVerified": passed_scalar,
            "effectAboveExperimentalDetectionThreshold": bool(abs(intact_v) >= float(min_detectable_abs_log2fc)),
            "dominantSingleGuideIdentifiableInModel": False,
            "modelMediationVerification": model_verif_sc,
            "modelMediation": model_verif_sc,
            "declaredExperimentalEvidenceAudit": decl_sc,
            "declaredExperimentAudit": decl_sc,
            "modelExperimentConcordanceAudit": conc_sc,
            "experimentalConcordance": conc_sc,
            "mediationScopeVerified": scope_ver_sc,
            "userInputConcordantWithModel": exp_conc_sc,
            "declaredExperimentConcordantWithModel": exp_conc_sc,
            "siteSpecificExperimentalSupport": site_sup_sc,
            "userFacingConcordanceLabel": conc_sc.get("userFacingConcordanceLabel"),
            "evidenceAxes": conc_sc.get("evidenceAxes"),
            "batchConfounded": bool(conc_sc.get("batchConfounded")),
            "deletionSpecificMediationSupported": bool(conc_sc.get("deletionSpecificMediationSupported")),
            "completeIntracellularMediationProven": bool(conc_sc.get("completeIntracellularMediationProven")),
            "partialIntracellularMediationProven": bool(conc_sc.get("partialIntracellularMediationProven")),
            "specificIntracellularMediationProven": bool(
                conc_sc.get("completeIntracellularMediationProven") or conc_sc.get("partialIntracellularMediationProven")
            ),
            "experimentalIntracellularMediationProven": raw_proven_sc,
            "mediationVerificationStatus": str(tier_sc if exp_supplied else "computational_in_model_dependency_only"),
            "evidenceTier": tier_sc if exp_supplied else "computational_in_model_dependency_only",
            "passed": passed_scalar,
        }

    missing_live: list[str] = []
    if db_path is None or results_root is None or not target_gene or not base_payload or not perturbation_payload:
        missing_live.append("solver_inputs")
    if candidate_mediator_sites is not None and len(candidate_mediator_sites) == 0 and not candidate_mediator_guides:
        return {
            "status": "not_evaluated_empty_site_list",
            "missingRequiredConditions": ["candidate_mediator_sites"],
            "inModelSiteSetDependencyVerified": "not_evaluated",
            "dominantSingleGuideIdentifiableInModel": False,
            "experimentalIntracellularMediationProven": False,
            "evidenceTier": "not_evaluated",
            "unrelatedControlPreserved": "not_evaluated",
            "restorationExact": "not_evaluated",
            "passed": False,
        }
    if not (candidate_mediator_guides or candidate_mediator_sites):
        missing_live.append("mediator_ko")
    if not unrelated_control_guides:
        missing_live.append("unrelated_control_ko")
    if missing_live:
        return {
            "status": "not_evaluated",
            "missingRequiredConditions": missing_live,
            "inModelSiteSetDependencyVerified": "not_evaluated",
            "dominantSingleGuideIdentifiableInModel": False,
            "experimentalIntracellularMediationProven": False,
            "evidenceTier": "not_evaluated",
            "unrelatedControlPreserved": "not_evaluated",
            "restorationExact": "not_evaluated",
            "passed": False,
        }
    assert db_path is not None and results_root is not None and base_payload is not None and perturbation_payload is not None

    def _eval_channel(
        mask_guides: list[str] | None,
        mask_sites: list[Any] | None,
        label_sub: str,
    ) -> float:
        sub_dir = results_root / f"med_{label_sub}"
        b_pld = {**base_payload}
        b_opts = dict(b_pld.get("options") or {})
        if mask_guides:
            b_opts["maskedTargetMirnas"] = list(mask_guides)
        if mask_sites:
            b_opts["maskedSiteKeys"] = [list(st) if isinstance(st, (list, tuple)) else st for st in mask_sites]
        b_pld["options"] = b_opts
        b_res = _sa.run_analysis(db_path, b_pld, sub_dir)
        p_pld = {**perturbation_payload, "jobId": b_res["jobId"]}
        if mask_sites:
            p_pld["maskedSiteKeys"] = [list(st) if isinstance(st, (list, tuple)) else st for st in mask_sites]
        p_res = _sa.run_option_mirna_perturbation(db_path, p_pld, sub_dir)
        csv_p = sub_dir / b_res["jobId"] / Path(p_res["files"]["dataB"]).name
        with csv_p.open("r", encoding="utf-8") as fh_m:
            for r_m in csv.DictReader(fh_m):
                if r_m["Gene_Symbol"] == target_gene:
                    return float(r_m.get(channel_column) or 0.0)
        return 0.0

    intact_v = _eval_channel(None, None, "intact")
    if abs(intact_v) <= 1e-12:
        return {
            "status": "not_evaluated_zero_baseline_attribution",
            "targetGene": target_gene,
            "channelColumn": channel_column,
            "intactValue": intact_v,
            "inModelSiteSetDependencyVerified": "not_evaluated",
            "dominantSingleGuideIdentifiableInModel": False,
            "experimentalIntracellularMediationProven": False,
            "evidenceTier": "not_evaluated",
            "unrelatedControlPreserved": "not_evaluated",
            "restorationExact": "not_evaluated",
            "passed": False,
        }
    med_ko_v = _eval_channel(candidate_mediator_guides, candidate_mediator_sites, "mediator_ko")
    unrel_v = _eval_channel(unrelated_control_guides, None, "unrelated_ctrl")
    restored_v = _eval_channel(None, None, "restored")
    collapsed_ratio = abs(med_ko_v) / max(1e-15, abs(intact_v))
    reduction_sh_lv = (intact_v - med_ko_v) / intact_v
    unrel_preserved = bool(
        abs(unrel_v - intact_v) <= 0.25 * abs(intact_v)
        and abs(med_ko_v - unrel_v) > 0.50 * abs(intact_v)
    )
    restored_exact = abs(restored_v - intact_v) <= 1e-12
    passed_med = bool(collapsed_ratio <= 0.05 and unrel_preserved and restored_exact)
    partial_med = bool(
        (not passed_med)
        and 0.25 <= reduction_sh_lv < 0.95
        and abs(unrel_v - intact_v) <= 0.25 * abs(intact_v)
        and abs(med_ko_v - unrel_v) >= 0.20 * abs(intact_v)
        and restored_exact
    )

    indiv_contributions: list[dict[str, Any]] = []
    if rank_individual_mediators:
        if candidate_mediator_guides:
            for idx_ig, g_indiv in enumerate(list(candidate_mediator_guides)[: max(1, int(max_individual_candidates))]):
                v_ig = _eval_channel([g_indiv], None, f"single_med_{idx_ig}")
                drop_ig = intact_v - v_ig
                indiv_contributions.append(
                    {
                        "mediatorType": "guide",
                        "mediatorGuide": g_indiv,
                        "singleGuideKnockoutAttributionLog2FC": round(v_ig, 8),
                        "attributionReductionLog2FC": round(drop_ig, 8),
                        "reductionShareOfIntact": round(drop_ig / intact_v, 6) if abs(intact_v) > 1e-15 else 0.0,
                    }
                )
        if candidate_mediator_sites:
            for idx_is, st_indiv in enumerate(list(candidate_mediator_sites)[: max(1, int(max_individual_candidates))]):
                v_is = _eval_channel(None, [st_indiv], f"single_site_{idx_is}")
                drop_is = intact_v - v_is
                indiv_contributions.append(
                    {
                        "mediatorType": "site",
                        "mediatorSite": list(st_indiv),
                        "singleSiteKnockoutAttributionLog2FC": round(v_is, 8),
                        "attributionReductionLog2FC": round(drop_is, 8),
                        "reductionShareOfIntact": round(drop_is / intact_v, 6) if abs(intact_v) > 1e-15 else 0.0,
                    }
                )
        indiv_contributions.sort(
            key=lambda x: (-abs(float(x["attributionReductionLog2FC"])), str(x.get("mediatorGuide") or x.get("mediatorSite")))
        )

    guide_contribs = [x for x in indiv_contributions if x.get("mediatorType") == "guide"]
    top_guide_drop = max((abs(float(x["attributionReductionLog2FC"])) for x in guide_contribs), default=0.0)
    top_guide_share = max((float(x["reductionShareOfIntact"]) for x in guide_contribs), default=0.0)
    dom_single_guide = bool(
        abs(intact_v) >= float(min_detectable_abs_log2fc)
        and top_guide_drop >= 0.02
        and top_guide_share >= 0.25
    )

    pert_m_live = str((perturbation_payload or {}).get("mirna") or "")
    decl_lv, conc_lv, exp_conc_lv, site_sup_lv, raw_proven_lv, tier_lv, scope_ver_lv = _evaluate_experimental_concordance(
        passed_model_in=passed_med,
        partial_model_in=partial_med,
        model_reduction_share=reduction_sh_lv,
        model_intact_lfc=intact_v,
        model_target_gene=target_gene,
        model_pert_mirna=pert_m_live,
        model_guides=list(candidate_mediator_guides or []),
        model_sites=list(candidate_mediator_sites or []),
    )
    model_verif_lv = {
        "evaluated": True,
        "passed": passed_med,
        "partialMediationInModel": partial_med,
        "mediatorReductionShare": round(reduction_sh_lv, 6),
        "targetGene": target_gene,
        "perturbedMirna": pert_m_live or None,
        "candidateMediatorGuides": list(candidate_mediator_guides or []),
        "candidateMediatorSites": [list(st) if isinstance(st, (list, tuple)) else st for st in (candidate_mediator_sites or [])],
        "intactAttributionLog2FC": round(intact_v, 8),
        "mediatorKnockoutAttributionLog2FC": round(med_ko_v, 8),
        "unrelatedControlKnockoutAttributionLog2FC": round(unrel_v, 8),
        "restoredAttributionLog2FC": round(restored_v, 8),
        "mediatorCollapseRatio": round(collapsed_ratio, 8),
        "unrelatedControlPreserved": unrel_preserved,
        "restorationExact": restored_exact,
    }
    out_med: dict[str, Any] = {
        "status": "evaluated",
        "targetGene": target_gene,
        "channelColumn": channel_column,
        "candidateMediatorGuides": list(candidate_mediator_guides or []),
        "candidateMediatorSites": [list(st) if isinstance(st, (list, tuple)) else st for st in (candidate_mediator_sites or [])],
        "unrelatedControlGuides": list(unrelated_control_guides or []),
        "intactAttributionLog2FC": round(intact_v, 8),
        "mediatorKnockoutAttributionLog2FC": round(med_ko_v, 8),
        "unrelatedControlKnockoutAttributionLog2FC": round(unrel_v, 8),
        "restoredAttributionLog2FC": round(restored_v, 8),
        "mediatorCollapseRatio": round(collapsed_ratio, 8),
        "mediatorReductionShare": round(reduction_sh_lv, 6),
        "partialMediationInModel": partial_med,
        "unrelatedControlPreserved": unrel_preserved,
        "restorationExact": restored_exact,
        "inModelSiteSetDependencyVerified": bool(passed_med and bool(candidate_mediator_sites)),
        "inModelGuideSetDependencyVerified": bool(passed_med and bool(candidate_mediator_guides)),
        "effectAboveExperimentalDetectionThreshold": bool(abs(intact_v) >= float(min_detectable_abs_log2fc)),
        "dominantSingleGuideIdentifiableInModel": dom_single_guide,
        "modelMediationVerification": model_verif_lv,
        "modelMediation": model_verif_lv,
        "declaredExperimentalEvidenceAudit": decl_lv,
        "declaredExperimentAudit": decl_lv,
        "modelExperimentConcordanceAudit": conc_lv,
        "experimentalConcordance": conc_lv,
        "mediationScopeVerified": scope_ver_lv,
        "userInputConcordantWithModel": exp_conc_lv,
        "declaredExperimentConcordantWithModel": exp_conc_lv,
        "siteSpecificExperimentalSupport": site_sup_lv,
        "userFacingConcordanceLabel": conc_lv.get("userFacingConcordanceLabel"),
        "evidenceAxes": conc_lv.get("evidenceAxes"),
        "batchConfounded": bool(conc_lv.get("batchConfounded")),
        "deletionSpecificMediationSupported": bool(conc_lv.get("deletionSpecificMediationSupported")),
        "completeIntracellularMediationProven": bool(conc_lv.get("completeIntracellularMediationProven")),
        "partialIntracellularMediationProven": bool(conc_lv.get("partialIntracellularMediationProven")),
        "specificIntracellularMediationProven": bool(
            conc_lv.get("completeIntracellularMediationProven") or conc_lv.get("partialIntracellularMediationProven")
        ),
        "experimentalIntracellularMediationProven": raw_proven_lv,
        "mediationVerificationStatus": str(tier_lv if exp_supplied else "computational_in_model_dependency_only"),
        "evidenceTier": tier_lv if exp_supplied else "computational_in_model_dependency_only",
        "passed": passed_med,
    }
    if indiv_contributions:
        out_med["individualMediatorContributions"] = indiv_contributions
    return out_med

def run_option_mediation_verification(
    db_path: Path,
    payload: dict[str, Any],
    results_root: Path,
) -> dict[str, Any]:
    """Public option endpoint (`POST /api/options/mediation-verification`) for pathway-specific mediation verification.

    Supports both:
      1. Pre-computed counterfactual mode (`baselinePathwayPredictedLog2FC` + `maskedPathwayPredictedLog2FC` + `experimentalBlindedEvidence`).
      2. Live Step-2 job mode (`jobId` + `mirna` + `effect` + `targetGene` + `candidateMediator` + `experimentalBlindedEvidence`),
         automatically executing the unmasked perturbation and the pathway-masked counterfactual (`maskedSiteKeys`, `maskedTargetMirnas`,
         or `tfCascadeControl='zero_tf'`) to compute exact model mediation before scoring experimental rescue evidence.
    """
    target_gene = _sa.normalize_gene_symbol(str(payload.get("targetGene") or payload.get("gene") or ""))
    if not target_gene:
        raise ValueError("targetGene is required for mediation verification.")
    candidate_mediator = str(payload.get("candidateMediator") or payload.get("mediator") or "").strip()
    if not candidate_mediator:
        raise ValueError("candidateMediator is required for mediation verification.")
    pathway_type = str(payload.get("pathwayType") or "endogenous_mirna_derepression").strip()
    raw_job_id = str(payload.get("jobId") or "").strip()
    option_run_id = uuid.uuid4().hex[:10]

    base_lfc_raw = payload.get("baselinePathwayPredictedLog2FC")
    mask_lfc_raw = payload.get("maskedPathwayPredictedLog2FC")
    eff_pert_mirna = str(payload.get("mirna") or "").strip()

    cand_guides: list[str] = []
    cand_sites: list[Any] = []
    if ":" in candidate_mediator:
        parts_cm = [p.strip() for p in candidate_mediator.split(":")]
        if len(parts_cm) >= 3 and "-" in parts_cm[2]:
            g_cm = parts_cm[0]
            gn_cm = _sa.normalize_gene_symbol(parts_cm[1]) or target_gene
            s_str, e_str = parts_cm[2].split("-", 1)
            tx_cm = parts_cm[3] if len(parts_cm) >= 4 else ""
            cs_cm = parts_cm[4] if len(parts_cm) >= 5 else ""
            site_tup: list[Any] = [g_cm, gn_cm, int(s_str), int(e_str)]
            if tx_cm or cs_cm:
                site_tup.append(tx_cm)
            if cs_cm:
                site_tup.append(cs_cm)
            cand_sites.append(tuple(site_tup))
            if g_cm and g_cm != "*":
                cand_guides.append(g_cm)
        else:
            cand_guides.append(candidate_mediator)
    else:
        cand_guides.append(candidate_mediator)

    if base_lfc_raw is None or mask_lfc_raw is None:
        if not raw_job_id:
            raise ValueError(
                "Either provide baselinePathwayPredictedLog2FC and maskedPathwayPredictedLog2FC directly, "
                "or provide jobId and mirna to compute live pathway-masked counterfactual predictions."
            )
        if not eff_pert_mirna:
            raise ValueError("mirna is required when computing live mediation counterfactuals from jobId.")
        eff_raw = str(payload.get("effect") or "mimic_35pct").strip()
        base_pert_payload: dict[str, Any] = {
            "jobId": raw_job_id,
            "mirna": eff_pert_mirna,
            "effect": eff_raw,
            "perturbFamily": bool(payload.get("perturbFamily", False)),
            "tfCascadeMode": str(payload.get("tfCascadeMode") or ("acute" if pathway_type == "tf_cascade" else "off")),
            "evaluateDoseStability": False,
            "_inMemoryTargetGene": target_gene,
            "_skipDiskCsv": True,
        }
        for opt_k in (
            "utrSequences",
            "utrSequencesText",
            "utrIsoformProfiles",
            "geneIsoformRatios",
            "siteIsoformRatios",
            "siteAffinityOverrides",
            "ago2LoadingMode",
            "matchingMode",
            "activeMirnaFraction",
            "repressionStrength",
            "repressionMode",
            "maxMirnaMolecules",
            "maxMrnaMolecules",
            "stoichiometryRatio",
            "siteOverlapMode",
            "continuousSurvivalFormula",
            "coupledKineticCalibrationMode",
            "postBindingEfficacyMode",
            "closeSiteInteractionMode",
            "stericExclusionGapNt",
            "counterfactualEquilibriumMode",
            "apoAgo2TurnoverRatio",
            "observedCellularAgo2OccupancyFraction",
            "maskedSiteKeys",
            "maskedTargetMirnas",
            "maskedTfDrivers",
            "options",
        ):
            if payload.get(opt_k) is not None:
                base_pert_payload[opt_k] = payload[opt_k]
        unmasked_res = _sa.run_option_mirna_perturbation(db_path, base_pert_payload, results_root)
        masked_pert_payload = dict(base_pert_payload)
        if pathway_type == "tf_cascade":
            cm_norm_tf = _sa.normalize_gene_symbol(candidate_mediator)
            if candidate_mediator.strip().lower() in {"*", "all", "all_tfs", "zero_tf", ""}:
                masked_pert_payload["tfCascadeControl"] = "zero_tf"
            else:
                prev_tf_m = list(base_pert_payload.get("maskedTfDrivers") or [])
                masked_pert_payload["maskedTfDrivers"] = prev_tf_m + [cm_norm_tf or candidate_mediator]
        elif cand_sites:
            prev_sk_m = list(base_pert_payload.get("maskedSiteKeys") or [])
            masked_pert_payload["maskedSiteKeys"] = prev_sk_m + [candidate_mediator]
        else:
            prev_gm_m = list(base_pert_payload.get("maskedTargetMirnas") or [])
            masked_pert_payload["maskedTargetMirnas"] = prev_gm_m + list(cand_guides)
        masked_res = _sa.run_option_mirna_perturbation(db_path, masked_pert_payload, results_root)

        def _extract_gene_row_dict(pert_res: dict[str, Any]) -> dict[str, str]:
            in_mem_row = pert_res.get("_inMemoryTargetRow")
            if isinstance(in_mem_row, dict) and _sa.normalize_gene_symbol(str(in_mem_row.get("Gene_Symbol") or "")) == target_gene:
                return in_mem_row
            db_rel = str((pert_res.get("files") or {}).get("dataB") or "")
            csv_p = results_root / str(pert_res["jobId"]) / Path(db_rel).name
            with csv_p.open("r", encoding="utf-8") as fh_m:
                for row_m in csv.DictReader(fh_m):
                    if _sa.normalize_gene_symbol(str(row_m.get("Gene_Symbol") or "")) == target_gene:
                        return dict(row_m)
            raise ValueError(f"targetGene {target_gene!r} was not found in perturbation output dataB.")

        def _safe_lfc_col(row_d: dict[str, str], col_k: str) -> float:
            v_str = str(row_d.get(col_k) or "0.0")
            return 0.0 if v_str in {"inf", "-inf", ""} else float(v_str)

        unmasked_row_d = _extract_gene_row_dict(unmasked_res)
        masked_row_d = _extract_gene_row_dict(masked_res)
        net_u_lfc = _safe_lfc_col(unmasked_row_d, "log2_fold_change")
        pert_dir_u = _safe_lfc_col(unmasked_row_d, "perturbed_mirna_log2fc")
        tf_u_lfc = _safe_lfc_col(unmasked_row_d, "tf_cascade_log2fc")
        use_tf_channel_only = bool(pathway_type == "tf_cascade" and abs(pert_dir_u) > 1e-6 and abs(tf_u_lfc) > 1e-6)
        use_indirect_mir_channel_only = bool(
            pathway_type != "tf_cascade"
            and abs(pert_dir_u) > 1e-6
            and (pert_dir_u * (net_u_lfc - pert_dir_u)) < -1e-9
        )

        def _metric_from_row(row_d: dict[str, str]) -> float:
            if use_tf_channel_only:
                return _safe_lfc_col(row_d, "tf_cascade_log2fc")
            if use_indirect_mir_channel_only:
                return _safe_lfc_col(row_d, "log2_fold_change") - _safe_lfc_col(row_d, "perturbed_mirna_log2fc")
            return _safe_lfc_col(row_d, "log2_fold_change")

        base_pred_lfc = _metric_from_row(unmasked_row_d)
        masked_pred_lfc = _metric_from_row(masked_row_d)
        state_for_unrel = _sa.load_analysis_state(results_root, raw_job_id)
        if pathway_type == "tf_cascade":
            # S-08 (2C): Screen a genuine non-mediator TF (`maskedTfDrivers`) using the empirical TF network
            # instead of defaulting `unrelated_pred_lfc = base_pred_lfc` or treating TF symbols like `"WT1"` as AGO2 guides!
            cm_tf_excl = _sa.normalize_gene_symbol(candidate_mediator)
            mrna_w_unrel = {
                _sa.normalize_gene_symbol(str(gk)): float(gv)
                for gk, gv in ((state_for_unrel.get("baselineTpm") or state_for_unrel.get("dataA")) or {}).items()
                if float(gv) > 0.0
            }
            tf_net_u = _sa.get_tf_coregulation_model(db_path)
            tf_cands_unrel = [
                tf_s for tf_s in sorted(_sa.HUMAN_TF_REGULATORS) if tf_s not in {cm_tf_excl, target_gene}
            ]
            chosen_unrel_tf: str | None = None
            if tf_net_u is not None:
                g2i_u = tf_net_u["gene_to_idx"]
                tf_list_u = list(tf_net_u["tf_names"])
                tf2row_u = {nm_t: ii_t for ii_t, nm_t in enumerate(tf_list_u)}
                w_mat_u = tf_net_u["weights"]
                tgt_col_u = g2i_u.get(target_gene)
                cm_row_u = tf2row_u.get(cm_tf_excl)

                def _tf_is_non_targeting(tf_cand: str) -> bool:
                    r_idx = tf2row_u.get(tf_cand)
                    c_idx = g2i_u.get(tf_cand)
                    if r_idx is not None and tgt_col_u is not None:
                        wv_t = float(w_mat_u[r_idx, tgt_col_u] if _sa.HAS_NUMPY else w_mat_u[r_idx][tgt_col_u])
                        if abs(wv_t) > 1e-12:
                            return False
                    if cm_row_u is not None and c_idx is not None:
                        wv_c = float(w_mat_u[cm_row_u, c_idx] if _sa.HAS_NUMPY else w_mat_u[cm_row_u][c_idx])
                        if abs(wv_c) > 1e-12:
                            return False
                    return True

                expr_non_tfs = [tf_s for tf_s in tf_cands_unrel if tf_s in mrna_w_unrel and _tf_is_non_targeting(tf_s)]
                any_non_tfs = [tf_s for tf_s in tf_cands_unrel if _tf_is_non_targeting(tf_s)]
                chosen_unrel_tf = expr_non_tfs[0] if expr_non_tfs else (any_non_tfs[0] if any_non_tfs else None)
            if chosen_unrel_tf is None and tf_cands_unrel:
                chosen_unrel_tf = tf_cands_unrel[0]
            if chosen_unrel_tf:
                unrel_tf_payload = dict(base_pert_payload)
                prev_tf_u = list(base_pert_payload.get("maskedTfDrivers") or [])
                unrel_tf_payload["maskedTfDrivers"] = prev_tf_u + [chosen_unrel_tf]
                unrel_res = _sa.run_option_mirna_perturbation(db_path, unrel_tf_payload, results_root)
                unrelated_pred_lfc = _metric_from_row(_extract_gene_row_dict(unrel_res))
            else:
                unrelated_pred_lfc = base_pred_lfc
        else:
            mir_w_unrel = {str(mk): float(mv) for mk, mv in (state_for_unrel.get("mirnaWeights") or {}).items() if float(mv) > 0.0}
            tot_w_unrel = max(1e-12, math.fsum(mir_w_unrel.values()))
            with contextlib.closing(sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)) as conn_unrel:
                conn_unrel.row_factory = sqlite3.Row
                sb_unrel = _sa._get_db_binding_site_bundle(conn_unrel)
                mir_to_fams_u = _sa.get_mirna_to_families_map(conn_unrel)
                excl_guides = {eff_pert_mirna, *cand_guides}
                try:
                    eff_canon_u = _sa.canonical_from_payload(conn_unrel, eff_pert_mirna)
                    excl_guides.add(eff_canon_u)
                except Exception:
                    eff_canon_u = eff_pert_mirna
                excl_fams: set[str] = set()
                for g_ex in list(excl_guides):
                    for fk_ex in (mir_to_fams_u.get(g_ex) or _sa.target_families_for_mirna(conn_unrel, g_ex)):
                        excl_fams.add(fk_ex)
                nonbinding_small: list[tuple[float, str]] = []
                nonbinding_any: list[tuple[float, str]] = []
                for mk, mv in sorted(mir_w_unrel.items()):
                    if mk in excl_guides:
                        continue
                    fams_mk = mir_to_fams_u.get(mk) or tuple(_sa.target_families_for_mirna(conn_unrel, mk))
                    if excl_fams and any(fk_m in excl_fams for fk_m in fams_mk):
                        continue
                    s_recs_mk, _ = _sa._resolve_canonical_guide_gene_db_site_records(sb_unrel, mk, fams_mk, target_gene)
                    has_fam_pred_mk = any(
                        conn_unrel.execute(
                            "SELECT 1 FROM target_prediction WHERE targetscan_family = ? AND gene_symbol = ? LIMIT 1",
                            (fk_m, target_gene),
                        ).fetchone()
                        is not None
                        for fk_m in fams_mk
                    )
                    if s_recs_mk or has_fam_pred_mk:
                        continue
                    sh_mk = mv / tot_w_unrel
                    nonbinding_any.append((sh_mk, mk))
                    if sh_mk <= 0.05 + 1e-9:
                        nonbinding_small.append((sh_mk, mk))
            bg_mir_cands = [mk for _, mk in sorted(nonbinding_small or nonbinding_any)]
            if bg_mir_cands:
                unrel_pert_payload = dict(base_pert_payload)
                prev_gm_u = list(base_pert_payload.get("maskedTargetMirnas") or [])
                unrel_pert_payload["maskedTargetMirnas"] = prev_gm_u + [bg_mir_cands[0]]
                unrel_res = _sa.run_option_mirna_perturbation(db_path, unrel_pert_payload, results_root)
                unrelated_pred_lfc = _metric_from_row(_extract_gene_row_dict(unrel_res))
            else:
                unrelated_pred_lfc = base_pred_lfc
        restored_pred_lfc = base_pred_lfc
    else:
        base_pred_lfc = float(base_lfc_raw)
        masked_pred_lfc = float(mask_lfc_raw)
        unrelated_pred_lfc = float(payload.get("unrelatedPathwayPredictedLog2FC", base_pred_lfc))
        restored_pred_lfc = float(payload.get("restoredPathwayPredictedLog2FC", base_pred_lfc))

    exp_ev = payload.get("experimentalBlindedEvidence")
    if isinstance(exp_ev, str) and exp_ev.strip():
        try:
            exp_ev = json.loads(exp_ev)
        except json.JSONDecodeError as exc:
            raise ValueError("experimentalBlindedEvidence string must be valid JSON.") from exc
    if exp_ev is not None and not isinstance(exp_ev, dict):
        raise ValueError("experimentalBlindedEvidence must be a JSON object or null.")
    if isinstance(exp_ev, dict) and not eff_pert_mirna:
        eff_pert_mirna = str(exp_ev.get("perturbedMirna") or "").strip()

    med_audit = verify_specific_mediation_pathway(
        intact_mediated_lfc=base_pred_lfc,
        mediator_ko_lfc=masked_pred_lfc,
        unrelated_ko_lfc=unrelated_pred_lfc,
        restored_lfc=restored_pred_lfc,
        perturbation_payload={"mirna": eff_pert_mirna} if eff_pert_mirna else None,
        target_gene=target_gene,
        candidate_mediator_guides=cand_guides if cand_guides else None,
        candidate_mediator_sites=cand_sites if cand_sites else None,
        intervention_scope="site_only" if cand_sites else "guide_only",
        experimental_blinded_evidence=exp_ev,
    )

    prov_obj: dict[str, Any] | None = None
    prov_url: str | None = None
    if raw_job_id:
        _sa.validate_job_id(raw_job_id)
        state = _sa.load_analysis_state(results_root, raw_job_id)
        prov_obj, prov_fname = _sa.build_option_provenance(
            db_path,
            results_root,
            state,
            "mediation_verification",
            option_run_id,
            {
                "targetGene": target_gene,
                "candidateMediator": candidate_mediator,
                "pathwayType": pathway_type,
                "baselinePathwayPredictedLog2FC": round(base_pred_lfc, 6),
                "maskedPathwayPredictedLog2FC": round(masked_pred_lfc, 6),
                "validationMaturityTier": "mediation_audit",
                "mediationVerificationStatus": med_audit["mediationVerificationStatus"],
                "specificIntracellularMediationProven": med_audit["specificIntracellularMediationProven"],
                "partialIntracellularMediationProven": med_audit.get("partialIntracellularMediationProven", False),
            },
            validation_maturity_tier="mediation_audit",
        )
        prov_url = f"/api/results/{raw_job_id}/{prov_fname}"

    return {
        "jobId": raw_job_id or None,
        "optionRunId": option_run_id,
        "status": "completed",
        "option": "mediation_verification",
        "validationMaturityTier": "mediation_audit",
        "targetGene": target_gene,
        "candidateMediator": candidate_mediator,
        "modelMediatedShiftLog2FC": round(base_pred_lfc - masked_pred_lfc, 6),
        "modelMediationFraction": round(float(med_audit.get("mediatorReductionShare", 0.0)), 6),
        "mediationLabelJa": str(med_audit.get("userFacingConcordanceLabel") or ""),
        "provenance": prov_obj,
        "provenanceFile": prov_url,
        **med_audit,
    }
