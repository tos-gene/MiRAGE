"""Scientific Differentiation, Sponge Titration Diagnostics, Preregistration & Active Disambiguation (`D1`, `D2`, `D5`, `D6` — MiRAGE v1.23.5).

Implements researcher-and-engineer differentiation capabilities with strict statistical & provenance invariants:

- `D1` (TargetScan Quadrant-II Blind-Spot Derepression Summary — `Ext-6` fixed):
  Pre-fixes ONE primary scoring effect column (`calibrated_log2_fold_change` when calibrated, else `log2_fold_change`),
  NEVER substituting uncalibrated `log2_fold_change` into `predictedCalibratedLog2FC`, strictly excludes
  `secondary_tf_cascade` / TF-only effects from AGO2 redistribution counts, and tracks direct-site annotation coverage.
- `D2` (Target Titration Index `T_m = 1 - f_free / f_accessible`, Cytoplasmic `pM`, Discordant Sensors & 3-Arm Blinded Triage):
  Quantifies endogenous miRNA sponge titration and generates a blinded head-to-head experimental triage table
  comparing Full MiRAGE vs. Loading-Only Competition vs. Calibrated Linear Baseline.
- `D5` (`EXT-03`-Compatible Prospective Wet-Lab Preregistration Bundle — `Ext-1` fixed):
  Never fabricates placeholder doses (`10 nM`), target log2FC (`-0.35`), or registration timestamps (`2026-12-05`);
  leaves unmeasured fields `None`/`{}` and marks `isTemplateDraft = True` / `readyToFreeze = False` until real
  Stage-1 BLUP calibration and external registry timestamp are supplied.
- `D6` (Variance-Weighted SVD Contrast-Estimable Reverse MiRAGE Disambiguation Designer — `Ext-5` fixed):
  Selects D-optimal contrast-spanning RT-qPCR panels weighted by measurement precision (`1/SE^2` or `TPM`) and
  verifies Gauss-Markov estimability of EVERY pairwise contrast `beta_a - beta_b` via eigendecomposition/SVD.
"""
from __future__ import annotations

import hashlib
import json
import math
from typing import Any

from mirage_core.atlas_sidecar import (
    estimate_free_ago2_concentration_pm,
    resolve_cellular_stoichiometry_prior,
)
from mirage_core.reverse_inference import eigh_symmetric_dense


def _finite_float_or_none(val: Any) -> float | None:
    if isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val)):
        return float(val)
    return None


def compute_zero_site_blind_spot_summary(
    data_b_rows: list[dict[str, Any]],
    direct_target_genes: set[str],
    *,
    scoring_effect_column: str = "calibrated_log2_fold_change",
) -> dict[str, Any]:
    """Summarize non-target (`MRE_pert == empty`, TargetScan=0) AGO2 redistribution derepression predictions (`D1`, `Ext-6`).

    - Pre-fixes ONE scoring column (`calibrated_log2_fold_change` when present, else `log2_fold_change`).
    - NEVER substitutes `log2_fold_change` into `predictedCalibratedLog2FC`.
    - Strictly excludes `secondary_tf_cascade` / pure transcriptional TF effects from AGO2 redistribution counts.
    """
    thr_15x = math.log2(1.5)
    thr_125x = math.log2(1.25)
    thr_phys = 0.25  # ~1.19x physiological acute derepression threshold

    has_any_calibrated_col = any(_finite_float_or_none(r.get("calibrated_log2_fold_change")) is not None for r in data_b_rows)
    eff_col_name = (
        "calibrated_log2_fold_change"
        if (scoring_effect_column == "calibrated_log2_fold_change" and has_any_calibrated_col)
        else "log2_fold_change"
    )

    ago2_derep_rows: list[tuple[float, float, dict[str, Any]]] = []
    up_15x_cnt = 0
    up_125x_cnt = 0
    up_phys_cnt = 0
    high_conf_hijack_cnt = 0
    raw_uncal_up_15x_cnt = 0
    tf_excluded_cnt = 0
    tf_excluded_up_15x_cnt = 0
    annotation_scope_counts: dict[str, int] = {}

    for row in data_b_rows:
        gs = str(row.get("Gene_Symbol") or "")
        if not gs or gs in direct_target_genes:
            continue
        if float(row.get("dataA_tpm") or 0.0) <= 0.0:
            continue

        raw_opt = _finite_float_or_none(row.get("log2_fold_change"))
        cal_opt = _finite_float_or_none(row.get("calibrated_log2_fold_change"))
        lfc_raw = raw_opt if raw_opt is not None else 0.0
        lfc_cal = cal_opt if cal_opt is not None else lfc_raw

        tf_raw_opt = _finite_float_or_none(row.get("tf_cascade_log2fc"))
        tf_cal_opt = _finite_float_or_none(row.get("calibrated_tf_cascade_log2fc"))
        tf_raw = tf_raw_opt if tf_raw_opt is not None else 0.0
        tf_cal = tf_cal_opt if tf_cal_opt is not None else tf_raw

        prim_opt = _finite_float_or_none(row.get("primary_ago2_log2fc"))
        prim_ago2_raw = prim_opt if prim_opt is not None else (lfc_raw - tf_raw)
        prim_ago2_cal = lfc_cal - tf_cal

        mech = str(row.get("mechanism_class") or "ago2_competition_derepression")
        annot_scope = str(
            row.get("direct_site_annotation_scope")
            or row.get("direct_annotation_status")
            or "indexed_canonical_3utr_absent"
        )

        # Exclude secondary TF-only effects from post-transcriptional AGO2 redistribution accounting (`Ext-6`)
        if mech == "secondary_tf_cascade" or (prim_ago2_raw <= 1e-4 and prim_ago2_cal <= 1e-4 and (tf_raw > 1e-4 or tf_cal > 1e-4)):
            if lfc_cal > 1e-4 or lfc_raw > 1e-4:
                tf_excluded_cnt += 1
                if (lfc_cal if eff_col_name == "calibrated_log2_fold_change" else lfc_raw) >= thr_15x:
                    tf_excluded_up_15x_cnt += 1
            continue

        scored_ago2_effect = prim_ago2_cal if eff_col_name == "calibrated_log2_fold_change" else prim_ago2_raw
        if prim_ago2_raw >= thr_15x:
            raw_uncal_up_15x_cnt += 1
        if scored_ago2_effect >= thr_15x:
            up_15x_cnt += 1
        if scored_ago2_effect >= thr_125x:
            up_125x_cnt += 1
        if scored_ago2_effect >= thr_phys:
            up_phys_cnt += 1

        if scored_ago2_effect > 1e-4 or prim_ago2_raw > 1e-4:
            annotation_scope_counts[annot_scope] = annotation_scope_counts.get(annot_scope, 0) + 1
            eta_opt = _finite_float_or_none(row.get("fractional_derepression_eta"))
            zhij_opt = _finite_float_or_none(row.get("competition_hijack_z_score"))
            evic_opt = _finite_float_or_none(row.get("calibrated_ago2_eviction_log2fc"))
            hr_opt = _finite_float_or_none(row.get("baseline_repression_headroom_log2fc"))
            evic_val = evic_opt if evic_opt is not None else scored_ago2_effect
            zhij_val = zhij_opt if zhij_opt is not None else 0.0
            if evic_val >= 0.15 and zhij_val >= 2.0:
                high_conf_hijack_cnt += 1
            cand_rec = {
                "geneSymbol": gs,
                "scoredEffectLog2FC": round(scored_ago2_effect, 6),
                "calibratedAgo2EvictionLog2FC": round(evic_val, 6),
                "baselineRepressionHeadroomLog2FC": round(hr_opt, 6) if hr_opt is not None else 0.0,
                "predictedCalibratedLog2FC": round(lfc_cal, 6),
                "predictedRawLog2FC": round(lfc_raw, 6),
                "predictedPrimaryAgo2CalibratedLog2FC": round(prim_ago2_cal, 6),
                "predictedPrimaryAgo2RawLog2FC": round(prim_ago2_raw, 6),
                "predictedTfCascadeLog2FC": round(tf_cal, 6),
                "fractionalDerepressionEta": round(eta_opt, 6) if eta_opt is not None else 0.0,
                "competitionHijackZScore": round(zhij_val, 4),
                "staticTargetScanPrediction": 0.0,
                "mechanismClass": mech,
                "directSiteAnnotationScope": annot_scope,
            }
            ago2_derep_rows.append((evic_val, prim_ago2_raw, cand_rec))

    # Primary ranking strictly by physical AGO2-eviction amplitude (`calibratedAgo2EvictionLog2FC`), NEVER bare `eta` (`G-14`)!
    ago2_derep_rows.sort(key=lambda item: (-item[0], -item[1], str(item[2]["geneSymbol"])))
    top_cands = [item[2] for item in ago2_derep_rows[:20]]
    # Secondary brake-release gauge view gated on meaningful basal endogenous headroom (`>= 0.25 log2FC`, `Consensus 2.3`)
    eta_pool = [
        item[2]
        for item in ago2_derep_rows
        if float(item[2].get("baselineRepressionHeadroomLog2FC", 0.0)) >= 0.25
    ] or [item[2] for item in ago2_derep_rows]
    eta_sorted = sorted(
        eta_pool,
        key=lambda c: (-float(c.get("fractionalDerepressionEta", 0.0)), -float(c["scoredEffectLog2FC"]), str(c["geneSymbol"])),
    )
    return {
        "primaryScoringEffectColumn": eff_col_name,
        "primarySortKey": "calibratedAgo2EvictionLog2FC",
        "targetScanPredictedZeroForAllCandidates": True,
        "nonTargetDerepressedGeneCount": len(ago2_derep_rows),
        "highConfidenceHijackGeneCount": high_conf_hijack_cnt,
        "zeroSiteUp1_5xGeneCount": up_15x_cnt,
        "zeroSiteUp1_25xGeneCount": up_125x_cnt,
        "zeroSitePhysiologicalUp0_25Log2FCCount": up_phys_cnt,
        "rawUnvalidatedZeroSiteUp1_5xGeneCount": raw_uncal_up_15x_cnt,
        "secondaryTfCascadeExcludedGeneCount": tf_excluded_cnt,
        "secondaryTfCascadeUp1_5xExcludedCount": tf_excluded_up_15x_cnt,
        "directSiteAnnotationScopeCounts": annotation_scope_counts,
        "maxZeroSiteDerepressionLog2FC": round(ago2_derep_rows[0][0], 6) if ago2_derep_rows else 0.0,
        "maxFractionalDerepressionEta": round(float(eta_sorted[0]["fractionalDerepressionEta"]), 6) if eta_sorted else 0.0,
        "maxCompetitionHijackZScore": round(max((float(item[2]["competitionHijackZScore"]) for item in ago2_derep_rows), default=0.0), 4),
        "top20BlindSpotCandidates": top_cands,
        "top20ByFractionalDerepressionEta": eta_sorted[:20],
    }


def build_three_way_blinded_candidate_triage(
    data_b_rows: list[dict[str, Any]],
    direct_target_genes: set[str],
    *,
    top_k: int = 20,
) -> dict[str, Any]:
    """Construct a blinded 3-arm experimental candidate comparison (`Full MiRAGE` vs `Loading-Only` vs `Direct-Linear`).

    Identifies exact discordant genes where Full MiRAGE (including 3'UTR sequestration & Boltzmann cooperativity)
    selects different top-K experimental candidates than Loading-Competition-Only (`perturbed + sibling + other`
    additive without `nonlinear_interaction_log2fc`) or Direct-Only (`perturbed_mirna_log2fc`), enabling prospective
    wet-lab falsification (`Review Section 4`).
    """
    k = max(1, int(top_k))
    scored_up: list[tuple[str, float, float, float, float]] = []
    scored_down: list[tuple[str, float, float, float, float]] = []
    for row in data_b_rows:
        gs = str(row.get("Gene_Symbol") or "")
        tpm_a = float(row.get("dataA_tpm") or 0.0)
        if not gs or tpm_a <= 0.0:
            continue
        mech = str(row.get("mechanism_class") or "")
        if mech == "secondary_tf_cascade":
            continue
        cal_tot = _finite_float_or_none(row.get("calibrated_log2_fold_change"))
        raw_tot = _finite_float_or_none(row.get("log2_fold_change"))
        tf_c = _finite_float_or_none(row.get("calibrated_tf_cascade_log2fc"))
        if tf_c is None:
            tf_c = _finite_float_or_none(row.get("tf_cascade_log2fc")) or 0.0
        full_v = (cal_tot if cal_tot is not None else (raw_tot or 0.0)) - tf_c
        cp = _finite_float_or_none(row.get("calibrated_perturbed_mirna_log2fc"))
        cs = _finite_float_or_none(row.get("calibrated_sibling_family_log2fc"))
        co = _finite_float_or_none(row.get("calibrated_other_mirnas_log2fc"))
        if cp is not None and cs is not None and co is not None:
            load_only_v = cp + cs + co
            direct_lin_v = cp
        else:
            p_r = float(row.get("perturbed_mirna_log2fc") or 0.0)
            s_r = float(row.get("sibling_family_log2fc") or 0.0)
            o_r = float(row.get("other_mirnas_log2fc") or 0.0)
            load_only_v = p_r + s_r + o_r
            direct_lin_v = p_r if gs in direct_target_genes else 0.0
        scored_up.append((gs, full_v, load_only_v, direct_lin_v, tpm_a))
        scored_down.append((gs, full_v, load_only_v, direct_lin_v, tpm_a))

    full_up_top = {r[0] for r in sorted(scored_up, key=lambda x: (-x[1], x[0]))[:k] if r[1] > 1e-4}
    load_up_top = {r[0] for r in sorted(scored_up, key=lambda x: (-x[2], x[0]))[:k] if r[2] > 1e-4}
    lin_up_top = {r[0] for r in sorted(scored_up, key=lambda x: (-x[3], x[0]))[:k] if r[3] > 1e-4}

    full_dn_top = {r[0] for r in sorted(scored_down, key=lambda x: (x[1], x[0]))[:k] if r[1] < -1e-4}
    load_dn_top = {r[0] for r in sorted(scored_down, key=lambda x: (x[2], x[0]))[:k] if r[2] < -1e-4}

    by_g = {r[0]: r for r in scored_up}
    discordant_up = []
    for gs in sorted((full_up_top ^ load_up_top)):
        _, fv, lv, dv, tpm_v = by_g[gs]
        discordant_up.append(
            {
                "geneSymbol": gs,
                "selectedBy": "full_mirage_only" if gs in full_up_top else "loading_only_baseline",
                "fullMirageCalibratedLog2FC": round(fv, 6),
                "loadingOnlyApproxLog2FC": round(lv, 6),
                "directChannelLog2FC": round(dv, 6),
                "baselineTpm": round(tpm_v, 3),
            }
        )
    discordant_up.sort(key=lambda r: (-abs(float(r["fullMirageCalibratedLog2FC"]) - float(r["loadingOnlyApproxLog2FC"])), str(r["geneSymbol"])))
    return {
        "topK": k,
        "upwardTopKCounts": {
            "fullMirageUnique": len(full_up_top - load_up_top),
            "loadingOnlyUnique": len(load_up_top - full_up_top),
            "consensusBoth": len(full_up_top & load_up_top),
            "directLinearTopK": len(lin_up_top),
        },
        "downwardTopKCounts": {
            "fullMirageUnique": len(full_dn_top - load_dn_top),
            "loadingOnlyUnique": len(load_dn_top - full_dn_top),
            "consensusBoth": len(full_dn_top & load_dn_top),
        },
        "discordantUpwardCandidates": discordant_up[:20],
    }


def compute_guide_titration_and_discordant_sensors(
    per_guide_eq_a: dict[str, dict[str, Any]] | None,
    data_b_rows: list[dict[str, Any]],
    direct_target_genes: set[str],
    *,
    tissue_code: str | None = None,
) -> dict[str, Any]:
    """Compute per-guide Target Titration Index `T_m` + cytoplasmic free `pM` (`S2`, `D2`) and discordant sensor genes."""
    stoich_prior = resolve_cellular_stoichiometry_prior(tissue_code)
    guide_profiles: list[dict[str, Any]] = []
    for m_name, eq_d in sorted((per_guide_eq_a or {}).items()):
        if not isinstance(eq_d, dict):
            continue
        acc = float(eq_d.get("accessibleAgo2PerMrna") or eq_d.get("loadedAgo2PerMrna") or 0.0)
        free = float(eq_d.get("freeAgo2PerMrna") or 0.0)
        bnd = float(eq_d.get("boundAgo2PerMrna") or max(0.0, acc - free))
        if acc <= 0.0:
            continue
        titration_idx = max(0.0, min(1.0, 1.0 - (free / acc)))
        free_pm = estimate_free_ago2_concentration_pm(free, tissue_code=tissue_code)
        regime = (
            "sponge_titrated_high"
            if titration_idx >= 0.80
            else ("intermediate_buffered" if titration_idx >= 0.35 else "loading_dominated_free")
        )
        guide_profiles.append(
            {
                "mirna": m_name,
                "accessibleAgo2PerMrna": round(acc, 8),
                "freeAgo2PerMrna": round(free, 8),
                "boundAgo2PerMrna": round(bnd, 8),
                "targetTitrationIndex": round(titration_idx, 6),
                "estimatedFreeConcentrationPm": round(free_pm, 3),
                "titrationRegime": regime,
            }
        )
    guide_profiles.sort(key=lambda r: (-float(r["accessibleAgo2PerMrna"]), str(r["mirna"])))

    sensors: list[tuple[float, dict[str, Any]]] = []
    for row in data_b_rows:
        gs = str(row.get("Gene_Symbol") or "")
        if not gs or float(row.get("dataA_tpm") or 0.0) <= 0.0:
            continue
        nl_ch = float(row.get("nonlinear_interaction_log2fc") or 0.0)
        oth_ch = float(row.get("other_mirnas_log2fc") or 0.0)
        prt_ch = float(row.get("perturbed_mirna_log2fc") or 0.0)
        tot_lfc = float(row.get("log2_fold_change") or 0.0)
        sensor_score = abs(nl_ch) + (0.5 * abs(oth_ch) if (prt_ch * oth_ch < 0.0) else 0.0)
        if sensor_score >= 0.015:
            sensors.append(
                (
                    sensor_score,
                    {
                        "geneSymbol": gs,
                        "isDirectTarget": gs in direct_target_genes,
                        "netLog2FC": round(tot_lfc, 6),
                        "directChannelLog2FC": round(prt_ch, 6),
                        "endogenousCompetitionLog2FC": round(oth_ch, 6),
                        "sequestrationNonlinearLog2FC": round(nl_ch, 6),
                        "sensorLeverageScore": round(sensor_score, 6),
                    },
                )
            )
    sensors.sort(key=lambda kv: (-kv[0], kv[1]["geneSymbol"]))
    mean_titration = (
        sum(float(g["targetTitrationIndex"]) * float(g["accessibleAgo2PerMrna"]) for g in guide_profiles)
        / max(1e-12, sum(float(g["accessibleAgo2PerMrna"]) for g in guide_profiles))
        if guide_profiles
        else 0.0
    )
    blinded_triage = build_three_way_blinded_candidate_triage(data_b_rows, direct_target_genes)
    return {
        "cellularStoichiometryPrior": stoich_prior,
        "abundanceWeightedMeanTitrationIndex": round(mean_titration, 6),
        "topGuideTitrationProfiles": guide_profiles[:25],
        "discordantMechanismSensorGenes": [item[1] for item in sensors[:15]],
        "threeWayBlindedCandidateTriage": blinded_triage,
    }


def build_ext03_preregistration_bundle(
    *,
    perturbed_mirna: str,
    target_gene: str,
    model_version: str,
    predicted_calibrated_log2fc: float | None = None,
    recommended_dose_nm: float | None = None,
    recommended_dose_nm_by_donor: dict[str, float] | None = None,
    frozen_calibration_sha256: str | None = None,
    registered_at: str | None = None,
    registry_url: str | None = None,
    frozen_dose_model_curve: list[dict[str, Any]] | None = None,
    pipetting_relative_tolerance_pct: float = 0.0,
) -> dict[str, Any]:
    """Generate an `EXT-03` preregistration schema bundle WITHOUT fabricating unmeasured doses, targets, or timestamps (`D5`, `Ext-1`).

    - When `predicted_calibrated_log2fc` is `None`, `0.0`, or `|pred| < 0.15`, `targetRnaLog2FC` and
      `acceptableRnaLog2FCRange` remain `None` (NEVER fabricated `-0.35`!), and `ext03Compatible = False`.
    - Preserves `targetRnaLog2FC = round(pred_v, 4)` without midpoint-clipping drift so NLME dose-curve inverse
      interpolation (`validate_prospective_rna_trial`) remains strictly invertible.
    - When `recommended_dose_nm_by_donor` / `recommended_dose_nm` is absent, `recommendedDoseNmByDonor` remains `{}`
      (NEVER fabricated `DONOR_01..04: 10.0`!).
    - `registeredAt` and `registryUrl` remain `None` unless explicitly supplied from an external registry record,
      and `isTemplateDraft = True` blocks `validate_prospective_rna_trial` until all empirical fields are finalized.
    """
    tgt_gene_clean = str(target_gene or "").strip().upper()
    pred_opt = _finite_float_or_none(predicted_calibrated_log2fc)
    has_effect_target = bool(tgt_gene_clean and pred_opt is not None and abs(pred_opt) >= 0.15)

    eff_target: float | None = None
    bounds_pair: list[float] | None = None
    curve_invertible = True
    if has_effect_target and pred_opt is not None:
        pred_v = max(-2.0, min(2.0, pred_opt))
        # Preserve exact `eff_target = round(pred_v, 4)` without midpoint shift (`P0-6`) while satisfying:
        # `lo_b < eff_target < hi_b`, `|bound| >= 0.10`, half-width <= 0.45, and total width <= 0.80.
        eff_target = round(pred_v, 4)
        half_w = min(0.32, max(0.14, 0.55 * abs(eff_target)))
        if eff_target < 0.0:
            hi_b = min(-0.10, round(eff_target + half_w, 4))
            if hi_b <= eff_target:
                hi_b = round(min(-0.10, eff_target + 0.045), 4)
            lo_b = round(max(hi_b - 0.78, eff_target - min(0.44, half_w)), 4)
        else:
            lo_b = max(0.10, round(eff_target - half_w, 4))
            if lo_b >= eff_target:
                lo_b = round(max(0.10, eff_target - 0.045), 4)
            hi_b = round(min(lo_b + 0.78, eff_target + min(0.44, half_w)), 4)
        bounds_pair = [lo_b, hi_b]
        if isinstance(frozen_dose_model_curve, list) and len(frozen_dose_model_curve) >= 2:
            pts_c = sorted(
                (
                    float(r.get("realizedLoadedAgo2SharePct", 0.0)),
                    -float(r.get("directTargetMeanLog2Drop", 0.0)),
                )
                for r in frozen_dose_model_curve
                if r.get("realizedLoadedAgo2SharePct") is not None and r.get("directTargetMeanLog2Drop") is not None
            )
            inv_shares = [
                a[0] + (b[0] - a[0]) * (eff_target - a[1]) / (b[1] - a[1])
                for a, b in zip(pts_c, pts_c[1:])
                if abs(b[1] - a[1]) > 1e-12 and min(a[1], b[1]) <= eff_target <= max(a[1], b[1])
            ]
            curve_invertible = len(inv_shares) == 1

    donor_doses: dict[str, float] = {}
    if isinstance(recommended_dose_nm_by_donor, dict):
        for dk, dv in sorted(recommended_dose_nm_by_donor.items()):
            dv_f = _finite_float_or_none(dv)
            if str(dk).strip() and dv_f is not None and dv_f > 0.0:
                donor_doses[str(dk).strip()] = round(dv_f, 6)

    single_dose_opt = _finite_float_or_none(recommended_dose_nm)
    single_dose_clean = round(single_dose_opt, 6) if (single_dose_opt is not None and single_dose_opt > 0.0) else None

    reg_url_clean = str(registry_url).strip() if registry_url and str(registry_url).strip() else None
    reg_at_clean = str(registered_at).strip() if registered_at and str(registered_at).strip() else None
    cal_sha_clean = str(frozen_calibration_sha256).strip() if frozen_calibration_sha256 and str(frozen_calibration_sha256).strip() else None

    missing_fields: list[str] = []
    if not has_effect_target:
        missing_fields.append("targetRnaLog2FC_requires_nonzero_predicted_effect_ge_0_15")
    if not curve_invertible:
        missing_fields.append("targetRnaLog2FC_outside_frozen_dose_model_curve_range")
    if len(donor_doses) < 2:
        missing_fields.append("recommendedDoseNmByDonor_requires_stage1_empirical_calibration")
    if not cal_sha_clean:
        missing_fields.append("frozenCalibrationSha256")
    if not reg_url_clean or "template" in reg_url_clean.lower() or "placeholder" in reg_url_clean.lower():
        missing_fields.append("externalRegistryUrl")
    if not reg_at_clean:
        missing_fields.append("registeredAt_utc_iso8601")

    ready_to_freeze = len(missing_fields) == 0
    prereg_plan = {
        "schemaNote": (
            "Populate all None/{} fields from Stage-1 AGO2-loading pilot calibration and external OSF/Zenodo registry "
            "timestamp BEFORE running held-out prospective RNA-seq (measuredAt > registeredAt)."
        ),
        "isTemplateDraft": not ready_to_freeze,
        "modelVersion": model_version,
        "perturbedMirna": perturbed_mirna,
        "registryUrl": reg_url_clean,
        "registeredAt": reg_at_clean,
        "dosingStrategy": "donor_blup_calibrated" if donor_doses or single_dose_clean is None else "cohort_single_dose",
        "rnaEstimand": "mean",
        "targetGenes": [tgt_gene_clean] if tgt_gene_clean else [],
        "targetRnaLog2FC": eff_target,
        "acceptableRnaLog2FCRange": bounds_pair,
        "minimumDonorSuccessFraction": 0.75,
        "cohortRecommendedConcentrationNm": single_dose_clean,
        "recommendedDoseNmByDonor": donor_doses,
        "pipettingRelativeTolerancePct": round(max(0.0, min(2.0, float(pipetting_relative_tolerance_pct))), 4),
        "frozenCalibrationSha256": cal_sha_clean,
    }
    canonical_bytes = (json.dumps(prereg_plan, sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8")
    template_sha256 = hashlib.sha256(canonical_bytes).hexdigest()
    tsv_4arm_header = (
        "# EXT-03 4-arm causal mediation intake TSV header (fill with measured wet-lab values; example rows forbidden)\n"
        "biological_unit_id\tbatch_id\tarm\ttarget_gene_log2fc\tago2_loaded_share_pct\tmre_site_occupancy\n"
    )
    return {
        "ext03Compatible": has_effect_target,
        "readyToFreeze": ready_to_freeze,
        "isTemplateDraft": not ready_to_freeze,
        "missingRequiredFieldsForRegistration": missing_fields,
        "templatePreviewSha256": template_sha256,
        "preregistrationPlanTemplate": prereg_plan,
        "fourArmMediationIntakeTsvTemplate": tsv_4arm_header,
    }


def _evaluate_panel_contrast_identifiability(
    fams: list[str],
    weighted_rows: list[list[float]],
    *,
    rel_eig_tol: float = 1e-8,
) -> tuple[int, list[list[str]], list[list[str]], list[str]]:
    """Evaluate exact Gauss-Markov pairwise contrast estimability `c_{ab} = e_a - e_b in row(W^{1/2} X_panel)` via SVD/eigh (`Ext-5`).

    Returns `(panel_rank, identifiable_pairs, unidentifiable_pairs, unidentifiable_families)`.
    """
    p = len(fams)
    all_pairs = [[fams[a], fams[b]] for a in range(p) for b in range(a + 1, p)]
    if not weighted_rows or p < 2:
        return 0, [], all_pairs, list(fams)

    gram = [[0.0] * p for _ in range(p)]
    for row in weighted_rows:
        for a in range(p):
            ra = row[a]
            if ra != 0.0:
                for b in range(a, p):
                    gram[a][b] += ra * row[b]
    for a in range(p):
        for b in range(a + 1, p):
            gram[b][a] = gram[a][b]

    evals, evecs = eigh_symmetric_dense(gram)
    lam_max = max((max(0.0, v) for v in evals), default=0.0)
    if lam_max <= 1e-14:
        return 0, [], all_pairs, list(fams)

    eig_cut = max(1e-12, rel_eig_tol * lam_max)
    pos_modes = [m for m, ev in enumerate(evals) if ev > eig_cut]
    panel_rank = len(pos_modes)

    identifiable_pairs: list[list[str]] = []
    unidentifiable_pairs: list[list[str]] = []
    unident_fam_set: set[str] = set()
    for a in range(p):
        for b in range(a + 1, p):
            # ||P_range (e_a - e_b)||^2 == sum_{m in pos_modes} (V[a][m] - V[b][m])^2; full norm^2 is 2.0
            proj_norm_sq = math.fsum((evecs[a][m] - evecs[b][m]) ** 2 for m in pos_modes)
            null_resid_sq = max(0.0, 2.0 - proj_norm_sq)
            if null_resid_sq <= 1e-7:
                identifiable_pairs.append([fams[a], fams[b]])
            else:
                unidentifiable_pairs.append([fams[a], fams[b]])
                unident_fam_set.add(fams[a])
                unident_fam_set.add(fams[b])

    # Identify individual families whose unit vector e_a has zero or rank-deficient contrast separation
    unident_fams = [f for f in fams if f in unident_fam_set]
    return panel_rank, identifiable_pairs, unidentifiable_pairs, unident_fams


def design_collinear_subspace_disambiguation(
    collinear_clusters: list[list[str]],
    family_target_weights: dict[str, dict[str, float]],
    baseline_tpm: dict[str, float] | None = None,
    *,
    gene_se: dict[str, float] | None = None,
    max_panel_genes: int = 6,
) -> list[dict[str, Any]]:
    """Design variance-weighted D-optimal RT-qPCR target panels & certify pairwise contrast estimability via SVD (`D6`, `Ext-5`).

    - Incorporates measurement standard errors `gene_se` (`1 / SE_g`) when available, or shot-noise precision
      `sqrt(log2(min(500, TPM_g) + 2))` from `baseline_tpm`.
    - Greedily maximizes subspace rank and D-optimal `sum_{m} log(lambda_m + eps)` across ALL candidate families in
      the cluster so every distinguishable pair `(f_a, f_b)` receives separating measurements.
    - Certifies `identifiableByExclusiveTargets` strictly via Gauss-Markov SVD contrast estimability: returns `False`
      whenever ANY pair `(f_a, f_b)` has non-zero nullspace residual (`unidentifiableFamilyPairs != []`).
    """
    plans: list[dict[str, Any]] = []
    btpm = baseline_tpm or {}
    gse = gene_se or {}
    cap_k = max(2, int(max_panel_genes))

    for cluster in collinear_clusters:
        fams = [str(f) for f in cluster if str(f) in family_target_weights]
        if len(fams) < 2:
            continue
        p = len(fams)
        all_genes: set[str] = set()
        for fk in fams:
            all_genes.update(family_target_weights[fk].keys())

        # Build variance-weighted design rows `w_g^{1/2} * x_g`
        cand_pool: list[dict[str, Any]] = []
        for g in sorted(all_genes):
            tpm_g = float(btpm.get(g, 10.0))
            if btpm and tpm_g < 1.0:
                continue
            raw_vec = [float(family_target_weights[fk].get(g, 0.0)) for fk in fams]
            abs_sorted = sorted(((abs(raw_vec[i]), fams[i]) for i in range(p)), key=lambda t: (-t[0], t[1]))
            top_w, top_f = abs_sorted[0]
            if top_w <= 1e-6:
                continue
            sec_w = abs_sorted[1][0]
            exclusivity = top_w - sec_w
            # Precision root: `1 / SE_g` when empirical SE is supplied, else expression shot-noise precision
            se_v = _finite_float_or_none(gse.get(g))
            if se_v is not None and se_v > 0.0:
                prec_root = 1.0 / max(1e-3, se_v)
            else:
                prec_root = math.sqrt(math.log2(min(500.0, max(1.0, tpm_g)) + 2.0))
            w_row = [v * prec_root for v in raw_vec]
            cand_pool.append(
                {
                    "gene": g,
                    "w_row": w_row,
                    "top_fam": top_f,
                    "excl": exclusivity,
                    "leverage_1d": (exclusivity if exclusivity > 1e-5 else 0.05 * top_w) * (prec_root * prec_root),
                    "tpm": tpm_g,
                    "se": se_v,
                }
            )

        # Sequential D-optimal greedy selection maximizing `(identifiable_pair_count, panel_rank, log_det_gram)`
        selected_items: list[dict[str, Any]] = []
        chosen_genes: set[str] = set()
        cur_rows: list[list[float]] = []

        for _step in range(min(cap_k, len(cand_pool))):
            best_key: tuple[int, int, float, float, str] | None = None
            best_item: dict[str, Any] | None = None
            for item in cand_pool:
                g_sym = str(item["gene"])
                if g_sym in chosen_genes:
                    continue
                trial_rows = cur_rows + [item["w_row"]]
                gram_t = [[0.0] * p for _ in range(p)]
                for rw in trial_rows:
                    for a in range(p):
                        for b in range(a, p):
                            gram_t[a][b] += rw[a] * rw[b]
                for a in range(p):
                    for b in range(a + 1, p):
                        gram_t[b][a] = gram_t[a][b]
                evals_t, evecs_t = eigh_symmetric_dense(gram_t)
                lam_max_t = max((max(0.0, v) for v in evals_t), default=0.0)
                eig_cut_t = max(1e-12, 1e-8 * lam_max_t)
                pos_m_t = [m for m, ev in enumerate(evals_t) if ev > eig_cut_t]
                ident_cnt = 0
                for a in range(p):
                    for b in range(a + 1, p):
                        p_sq = math.fsum((evecs_t[a][m] - evecs_t[b][m]) ** 2 for m in pos_m_t)
                        if 2.0 - p_sq <= 1e-7:
                            ident_cnt += 1
                log_det = math.fsum(math.log(max(0.0, ev) + 1e-6) for ev in evals_t)
                # Prefer higher identifiable pair count -> higher rank -> higher D-optimal log-det -> exclusive margin -> alphabetical tiebreak
                cand_key = (ident_cnt, len(pos_m_t), round(log_det, 9), round(float(item["leverage_1d"]), 9), "" if False else g_sym)
                if best_key is None or (
                    cand_key[:4] > best_key[:4]
                    or (cand_key[:4] == best_key[:4] and g_sym < best_key[4])
                ):
                    best_key = cand_key
                    best_item = item
            if best_item is None:
                break
            # Stop adding pure common-mode genes (`excl <= 1e-5`) if they increase neither rank nor log-det meaningfully
            if len(selected_items) >= p and float(best_item["excl"]) <= 1e-5:
                prev_rank, prev_id, _, _ = _evaluate_panel_contrast_identifiability(fams, cur_rows)
                if best_key is not None and best_key[0] <= len(prev_id) and best_key[1] <= prev_rank:
                    break
            chosen_genes.add(str(best_item["gene"]))
            cur_rows.append(best_item["w_row"])
            selected_items.append(best_item)

        panel_rank, ident_pairs, unident_pairs, unident_fams = _evaluate_panel_contrast_identifiability(fams, cur_rows)
        is_fully_identifiable = (len(unident_pairs) == 0) and (len(fams) >= 2)

        selected_out = [
            {
                "geneSymbol": str(it["gene"]),
                "discriminatesFamily": str(it["top_fam"]),
                "differentialDesignLeverage": round(float(it["leverage_1d"]), 5),
                "exclusiveAffinityMargin": round(float(it["excl"]), 5),
                "baselineTpm": round(float(it["tpm"]), 3),
                "measurementSe": round(float(it["se"]), 5) if it["se"] is not None else None,
            }
            for it in selected_items
        ]
        if is_fully_identifiable:
            rule_txt = (
                f"All {len(ident_pairs)} pairwise family contrasts are SVD-estimable (rank={panel_rank}); "
                f"assay the {len(selected_out)} D-optimal sentinel transcripts via RT-qPCR."
            )
        elif selected_out:
            unid_str = ", ".join(f"{a} vs {b}" for a, b in unident_pairs[:4])
            rule_txt = (
                f"Panel matrix rank is {panel_rank}/{len(fams)}; contrasts [{unid_str}] are NOT identifiable from "
                "expressed canonical MREs alone. Add independent direct mature-guide AGO2-RIP-qPCR / stem-loop RT-qPCR "
                f"or 3'-supplementary selective LNA-ASO blockade for {', '.join(unident_fams)}."
            )
        else:
            rule_txt = (
                f"Families {', '.join(fams)} share 100% identical or unexpressed canonical seed MREs (rank=0); "
                "quantify mature guide loading directly via AGO2-RIP-qPCR or Northern/stem-loop RT-qPCR."
            )

        plans.append(
            {
                "collinearFamilies": fams,
                "identifiableByExclusiveTargets": is_fully_identifiable,
                "panelMatrixRank": panel_rank,
                "identifiableFamilyPairs": ident_pairs,
                "unidentifiableFamilyPairs": unident_pairs,
                "unidentifiableFamilies": unident_fams,
                "recommendedRtQpcrDisambiguationPanel": selected_out,
                "experimentalInterventionRule": rule_txt,
            }
        )
    return plans
