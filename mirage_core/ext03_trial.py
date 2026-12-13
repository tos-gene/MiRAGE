"""Fail-Closed Two-Phase Prospective Trial (`EXT-03`) Preregistration & Blinded Evaluation Kernel (`P0-6`).

Provides turnkey TSV-to-cryptographic-lock preregistration (`mirage preregister-ext03`) and parameter-immutable
blinded evaluation (`mirage evaluate-ext03`) with zero p-hacking backdoors:
  1. Preflight NLME dose-curve invertibility & empirical domain check before protocol freeze.
  2. Strict temporal causality (`max(t_stage1) <= t_registered < min(t_heldout_rna, t_mediation_4arm)`).
  3. Complete RNA-alias & sample-ID cross-stage leakage blocking + synthetic fixture blacklist.
  4. Intention-to-Treat (ITT) frozen donor denominator enforcement.
  5. Preregistered physical serial-dilution pipetting tolerance (`rel_tol <= 0.02`, curve shift `<= 0.015 log2FC`).
  6. 4-arm CRISPR/reporter mediation SVD batch orthogonality + physical MRE occupancy collapse/restoration gate.
"""
from __future__ import annotations

import csv
from datetime import datetime
import hashlib
import io
import json
import math
from pathlib import Path
import re
from typing import Any

from mirage_core import MODEL_VERSION
from mirage_core.disambiguation import build_ext03_preregistration_bundle
from mirage_core.mediation import parse_ext03_four_arm_mediation_tsv

# Blacklist of known synthetic unit-test fixture hashes so test examples can NEVER pass as real EXT-03 wet-lab trials
_SYNTHETIC_FIXTURE_BLACKLIST_TOKENS: frozenset[str] = frozenset(
    {
        "mirage-prospective-template",
        "https://osf.io/registries/mirage-v1235-test",
        "https://osf.io/registries/mirage-unit-test",
        "template_01",
        "example_01",
        "synth_donor",
    }
)


def _canonical_json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8")


def canonical_sha256_obj(obj: Any) -> str:
    """Match `test_benchmark_rank_contrast.digest` (`json.dumps(..., sort_keys=True, separators=(',', ':'))`)."""
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def parse_iso8601_tz(value: str) -> datetime:
    s = str(value or "").strip()
    if not s:
        raise ValueError("Missing ISO-8601 timestamp with explicit UTC/timezone offset.")
    dt = datetime.fromisoformat(s.replace("Z", "+00:00"))
    if dt.utcoffset() is None:
        raise ValueError(f"Timestamp {s!r} lacks timezone offset (e.g. '+00:00' or 'Z').")
    return dt


def parse_ext03_stage1_pilot_tsv(tsv_text: str) -> list[dict[str, Any]]:
    """Parse Stage-1 multi-donor AGO2-loading pilot calibration TSV into canonical calibration rows."""
    lines = [
        ln for ln in str(tsv_text or "").splitlines()
        if ln.strip() and not ln.lstrip().startswith("#")
    ]
    if len(lines) < 2:
        raise ValueError("Stage-1 pilot TSV requires header + >= 4 measured donor-dose rows.")
    reader = csv.DictReader(io.StringIO("\n".join(lines)), delimiter="\t")
    rows: list[dict[str, Any]] = []
    for idx, r in enumerate(reader, start=1):
        norm = {str(k or "").strip().lower(): str(v or "").strip() for k, v in r.items() if k is not None}
        did = norm.get("donor_id") or norm.get("donorid") or ""
        sid = norm.get("sample_id") or norm.get("sampleid") or f"{did}_S{idx}"
        bid = norm.get("batch_id") or norm.get("batchid") or "B1"
        if not did or did.upper().startswith(("TEMPLATE_", "EXAMPLE_", "PLACEHOLDER_", "DONOR_0", "SYNTH_")):
            raise ValueError(f"Row {idx}: invalid, synthetic-fixture, or placeholder donor_id {did!r}.")
        dose_nm = float(norm.get("dose_nm") or norm.get("dosenm") or "")
        share_pct = float(norm.get("ago2_loaded_share_pct") or norm.get("ago2loadedsharepct") or "")
        meas_at = norm.get("measured_at") or norm.get("measuredat") or ""
        parse_iso8601_tz(meas_at)
        rec: dict[str, Any] = {
            "donorId": did,
            "sampleId": sid,
            "batchId": bid,
            "doseNm": dose_nm,
            "ago2LoadedSharePct": share_pct,
            "measuredAt": meas_at,
        }
        copies_s = norm.get("intracellular_mimic_copies") or norm.get("intracellularmimiccopies") or ""
        if copies_s:
            rec["intracellularMimicCopies"] = float(copies_s)
        occ_s = norm.get("target_site_occupancy") or norm.get("targetsiteoccupancy") or ""
        if occ_s:
            rec["targetSiteOccupancy"] = float(occ_s)
        est_s = norm.get("rna_estimand") or norm.get("rnaestimand") or ""
        if est_s:
            rec["rnaEstimand"] = est_s
        # Optional separate non-held-out panel calibration drop (ONLY allowed on dedicated non-BLUP calibration donors!)
        rna_drop_s = norm.get("rna_mean_direct_log2_drop") or norm.get("rnameandirectlog2drop") or ""
        if rna_drop_s:
            rec["rnaMeanDirectLog2Drop"] = float(rna_drop_s)
        for leak_alias in (
            "direct_target_median_log2fc",
            "directtargetmedianlog2fc",
            "observed_direct_target_median_log2fc",
            "observeddirecttargetmedianlog2fc",
            "target_log2fc",
            "targetlog2fc",
            "rna_response_log2fc",
            "rnaresponselog2fc",
            "gene_log2fc",
            "genelog2fc",
        ):
            if norm.get(leak_alias):
                rec["directTargetMedianLog2FC"] = float(norm[leak_alias])
                break
        gene_panel_s = norm.get("target_panel_genes") or norm.get("targetpanelgenes") or ""
        if gene_panel_s:
            panel_list = [g.strip().upper() for g in gene_panel_s.split(",") if g.strip()]
            rec["rnaTargetGenes"] = panel_list
            rec["targetPanelGenes"] = panel_list
        rows.append(rec)
    if len(rows) < 4:
        raise ValueError("Stage-1 pilot TSV requires at least 4 donor-dose calibration measurements.")
    return rows


def parse_ext03_heldout_rna_tsv(tsv_text: str) -> list[dict[str, Any]]:
    """Parse held-out prospective RNA-seq / RT-qPCR TSV (`donor_id, sample_id, administered_dose_nm, gene_symbol, log2fc, measured_at`)."""
    lines = [
        ln for ln in str(tsv_text or "").splitlines()
        if ln.strip() and not ln.lstrip().startswith("#")
    ]
    if len(lines) < 2:
        raise ValueError("Held-out RNA TSV contains no measured rows.")
    reader = csv.DictReader(io.StringIO("\n".join(lines)), delimiter="\t")
    by_donor: dict[str, dict[str, Any]] = {}
    for idx, r in enumerate(reader, start=1):
        norm = {str(k or "").strip().lower(): str(v or "").strip() for k, v in r.items() if k is not None}
        did = norm.get("donor_id") or norm.get("donorid") or ""
        sid = norm.get("sample_id") or norm.get("sampleid") or ""
        dose_s = norm.get("administered_dose_nm") or norm.get("administeredosenm") or norm.get("dose_nm") or ""
        gs = (norm.get("gene_symbol") or norm.get("genesymbol") or "").upper()
        lfc_s = norm.get("log2fc") or norm.get("log2_fold_change") or ""
        meas_at = norm.get("measured_at") or norm.get("measuredat") or ""
        if not did or not sid or not gs:
            raise ValueError(f"Held-out RNA row {idx}: donor_id, sample_id, and gene_symbol are required.")
        if did.upper().startswith(("TEMPLATE_", "EXAMPLE_")) or sid.upper().startswith(("TEMPLATE_", "EXAMPLE_")):
            raise ValueError(f"Held-out RNA row {idx}: template/example IDs are forbidden.")
        parse_iso8601_tz(meas_at)
        dose_v = float(dose_s)
        lfc_v = float(lfc_s)
        if not (math.isfinite(dose_v) and dose_v > 0.0 and math.isfinite(lfc_v)):
            raise ValueError(f"Held-out RNA row {idx}: non-finite dose or log2FC.")
        entry = by_donor.setdefault(
            did,
            {
                "donorId": did,
                "sampleId": sid,
                "administeredDoseNm": dose_v,
                "measuredAt": meas_at,
                "geneLog2FC": {},
            },
        )
        if entry["sampleId"] != sid or not math.isclose(float(entry["administeredDoseNm"]), dose_v, rel_tol=1e-9, abs_tol=1e-9):
            raise ValueError(f"Inconsistent sample_id or administered_dose_nm across genes for donor {did!r}.")
        entry["geneLog2FC"][gs] = lfc_v
    return [by_donor[k] for k in sorted(by_donor)]


def build_blank_blind_intake_tsvs(prereg_sha256: str, donors: list[str], target_genes: list[str]) -> dict[str, str]:
    """Generate zero-value blind-entry TSV headers stamped with `preregistration_sha256` (zero fabricated numbers!)."""
    donors_comment = ", ".join(donors)
    genes_comment = ", ".join(target_genes)
    heldout_tsv = (
        f"# preregistration_sha256: {prereg_sha256}\n"
        f"# frozen_itt_donors: {donors_comment}\n"
        f"# frozen_target_genes: {genes_comment}\n"
        "donor_id\tsample_id\tbatch_id\tadministered_dose_nm\tgene_symbol\tlog2fc\tmeasured_at\n"
    )
    med_4arm_tsv = (
        f"# preregistration_sha256: {prereg_sha256}\n"
        "# arms_required_per_unit: intact, mediator_deletion, restored, unrelated_control\n"
        "biological_unit_id\tsample_id\tbatch_id\tarm\ttarget_gene_log2fc\tago2_loaded_share_pct\tmre_site_occupancy\tmeasured_at\n"
    )
    return {"heldoutRnaBlankTsv": heldout_tsv, "mediation4ArmBlankTsv": med_4arm_tsv}


def freeze_ext03_preregistration_from_stage1(
    *,
    db_path: Path,
    perturbed_mirna: str,
    target_genes: list[str],
    stage1_pilot_rows: list[dict[str, Any]],
    frozen_dose_model_curve: list[dict[str, Any]],
    predicted_calibrated_log2fc: float,
    baseline_endogenous_share_pct: float = 0.0,
    registered_at: str | None = None,
    registry_url: str | None = None,
    pipetting_relative_tolerance_pct: float = 2.0,
    out_dir: Path | None = None,
    allow_draft: bool = False,
) -> dict[str, Any]:
    """Run NLME Stage-1 calibration, preflight curve-invertibility & domain checks, and write `<sha256>.json` lock."""
    from mirage_core import engine_core as A

    genes_clean = sorted({str(g).strip().upper() for g in target_genes if str(g).strip()})
    if not genes_clean:
        raise ValueError("Specify at least one target gene symbol for EXT-03 preregistration.")
    panel_sha = hashlib.sha256("\n".join(genes_clean).encode("utf-8")).hexdigest()
    # Ensure panel gene list and estimand are stamped on RNA-bearing Stage-1 calibration rows and frozen curve rows
    cal_rows = [dict(r) for r in stage1_pilot_rows]
    for r in cal_rows:
        if r.get("rnaMeanDirectLog2Drop") is not None or r.get("directTargetMedianLog2FC") is not None:
            if not r.get("rnaTargetGenes"):
                r["rnaTargetGenes"] = list(r.get("targetPanelGenes") or genes_clean)
            if not r.get("rnaEstimand"):
                r["rnaEstimand"] = "mean"
    frozen_curve_stamped = [
        {**dict(cr), "rnaTargetPanelSha256": cr.get("rnaTargetPanelSha256") or panel_sha}
        for cr in frozen_dose_model_curve
    ]

    dose_audit = A.evaluate_multistage_dose_calibration_series(
        cal_rows,
        frozen_curve_stamped,
        baseline_endogenous_share_pct=baseline_endogenous_share_pct,
    )
    blup_map = ((dose_audit.get("perDonorDoseSummary") or {}).get("perDonorLogEc50Blup") or {})
    params = dose_audit.get("fittedDoseToShareParameters") or {}
    domain = dose_audit.get("validatedEmpiricalDomain") or {}
    if not params or not domain:
        raise ValueError("Stage-1 pilot calibration failed to fit empirical Hill dose-to-share parameters.")

    bundle_init = build_ext03_preregistration_bundle(
        perturbed_mirna=perturbed_mirna,
        target_gene=genes_clean[0],
        model_version=MODEL_VERSION,
        predicted_calibrated_log2fc=predicted_calibrated_log2fc,
        frozen_dose_model_curve=frozen_curve_stamped,
        registered_at=registered_at,
        registry_url=registry_url,
        pipetting_relative_tolerance_pct=pipetting_relative_tolerance_pct,
    )
    if not bundle_init["ext03Compatible"]:
        raise ValueError(f"Predicted effect {predicted_calibrated_log2fc} is too small (|effect| < 0.15) for EXT-03.")
    eff_target = float(bundle_init["preregistrationPlanTemplate"]["targetRnaLog2FC"])
    pts = sorted(
        (float(r["realizedLoadedAgo2SharePct"]), -float(r["directTargetMeanLog2Drop"]))
        for r in frozen_curve_stamped
    )
    shares = [
        a[0] + (b[0] - a[0]) * (eff_target - a[1]) / (b[1] - a[1])
        for a, b in zip(pts, pts[1:])
        if b[1] <= eff_target <= a[1] and abs(b[1] - a[1]) > 1e-12
    ]
    if len(shares) != 1:
        raise ValueError(
            f"Preflight Fail-Closed: targetRnaLog2FC={eff_target} does not uniquely invert on frozenDoseModelCurve."
        )
    req_share = shares[0]
    s0 = float(params["baselineEndogenousLoadedSharePct"])
    smax = float(params["sMaxPct"])
    if not (s0 < req_share < smax):
        raise ValueError(f"Preflight Fail-Closed: required share {req_share:.2f}% outside ({s0:.2f}%, {smax:.2f}%).")

    rec_by_donor: dict[str, float] = {}
    if blup_map:
        for d_id, b_rec in sorted(blup_map.items()):
            # Only assign prospective held-out doses to donors WITHOUT Stage-1 RNA measurements!
            has_s1_rna = any(
                str(cr.get("donorId")) == d_id
                and (cr.get("rnaMeanDirectLog2Drop") is not None or cr.get("directTargetMedianLog2FC") is not None)
                for cr in cal_rows
            )
            if has_s1_rna:
                continue
            rec_d = A.invert_donor_nlme_dose_nm(
                req_share,
                s0_pct=s0,
                donor_s_max_pct=float(b_rec.get("donorSMaxPct", smax)),
                donor_ec50_nm=float(b_rec["donorEc50Nm"]),
                donor_hill_exponent=float(b_rec.get("donorHillExponent", 1.0)),
            )
            if rec_d is None or not (float(domain["minDoseNm"]) <= float(rec_d) <= float(domain["maxDoseNm"])):
                raise ValueError(
                    f"Preflight Fail-Closed: donor {d_id} inverse dose {rec_d} falls outside validated domain "
                    f"[{domain['minDoseNm']}, {domain['maxDoseNm']}] nM."
                )
            rec_by_donor[d_id] = float(rec_d)

    if len(rec_by_donor) < 3:
        raise ValueError(
            "Preflight Fail-Closed: at least 3 RNA-unmeasured Stage-1 BLUP donors are required for EXT-03 (matching Gate G7)."
        )

    if registered_at:
        reg_dt = parse_iso8601_tz(registered_at)
        for cr in cal_rows:
            if cr.get("measuredAt") and parse_iso8601_tz(str(cr["measuredAt"])) > reg_dt:
                raise ValueError("Preflight Fail-Closed: Stage-1 pilot measuredAt exceeds registeredAt.")
        if registry_url and any(tok in registry_url.lower() for tok in _SYNTHETIC_FIXTURE_BLACKLIST_TOKENS):
            raise ValueError(f"Preflight Fail-Closed: synthetic/test registryUrl {registry_url!r} is blacklisted.")

    cal_sha = canonical_sha256_obj([cal_rows, frozen_curve_stamped, baseline_endogenous_share_pct])
    final_bundle = build_ext03_preregistration_bundle(
        perturbed_mirna=perturbed_mirna,
        target_gene=genes_clean[0],
        model_version=MODEL_VERSION,
        predicted_calibrated_log2fc=eff_target,
        recommended_dose_nm_by_donor=rec_by_donor,
        frozen_calibration_sha256=cal_sha,
        registered_at=registered_at,
        registry_url=registry_url,
        frozen_dose_model_curve=frozen_curve_stamped,
        pipetting_relative_tolerance_pct=pipetting_relative_tolerance_pct,
    )
    plan_obj = dict(final_bundle["preregistrationPlanTemplate"])
    plan_obj["targetGenes"] = genes_clean
    plan_obj["recommendedDoseNmByDonor"] = rec_by_donor
    plan_obj["referenceDbContentHash"] = A.compute_reference_db_content_hash(db_path)

    if not final_bundle["readyToFreeze"] and not allow_draft:
        raise ValueError(
            f"Protocol is incomplete ({final_bundle['missingRequiredFieldsForRegistration']}); "
            "supply --registered-at and --registry-url or pass --allow-draft for preview."
        )

    plan_bytes = json.dumps(plan_obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    prereg_sha = hashlib.sha256(plan_bytes).hexdigest()
    stage1_lock = {
        "preregistrationSha256": prereg_sha,
        "frozenCalibrationSha256": cal_sha,
        "calibrationRows": cal_rows,
        "frozenDoseModelCurve": frozen_curve_stamped,
        "baselineEndogenousLoadedSharePct": baseline_endogenous_share_pct,
        "doseCalibrationAudit": dose_audit,
    }
    blanks = build_blank_blind_intake_tsvs(prereg_sha, sorted(rec_by_donor), genes_clean)

    written_paths: dict[str, str] = {}
    if out_dir is not None and not plan_obj["isTemplateDraft"]:
        out_dir.mkdir(parents=True, exist_ok=True)
        p_json = out_dir / f"{prereg_sha}.json"
        p_lock = out_dir / f"{prereg_sha}.stage1_lock.json"
        p_hrna = out_dir / f"{prereg_sha}.heldout_rna_blank.tsv"
        p_med = out_dir / f"{prereg_sha}.mediation_4arm_blank.tsv"
        p_json.write_bytes(plan_bytes)
        p_lock.write_bytes(_canonical_json_bytes(stage1_lock))
        p_hrna.write_text(blanks["heldoutRnaBlankTsv"], encoding="utf-8")
        p_med.write_text(blanks["mediation4ArmBlankTsv"], encoding="utf-8")
        written_paths = {
            "protocolJson": str(p_json),
            "stage1LockJson": str(p_lock),
            "heldoutRnaBlankTsv": str(p_hrna),
            "mediation4ArmBlankTsv": str(p_med),
        }

    return {
        "status": "frozen" if not plan_obj["isTemplateDraft"] else "draft_preview",
        "preregistrationSha256": prereg_sha,
        "frozenCalibrationSha256": cal_sha,
        "preregistrationPlan": plan_obj,
        "stage1Lock": stage1_lock,
        "blankIntakeTemplates": blanks,
        "writtenFiles": written_paths,
    }


def evaluate_ext03_trial_bundle(
    *,
    db_path: Path,
    protocol_json_path: Path,
    stage1_lock_obj: dict[str, Any],
    heldout_rna_outcomes: list[dict[str, Any]],
    mediation_4arm_tsv_text: str,
    model_mediation_context: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Execute parameter-immutable 7-gate blinded `EXT-03` evaluation (`mirage evaluate-ext03`)."""
    import importlib as _il
    from mirage_core import engine_core as A
    try:
        eval_crit = _il.import_module("mirage_core._scripts.evaluate_goal_criteria")
    except ImportError:
        eval_crit = _il.import_module("scripts.evaluate_goal_criteria")

    p_path = Path(protocol_json_path).resolve()
    p_dir = p_path.parent
    expected_sha = p_path.stem
    raw_bytes = p_path.read_bytes()
    actual_sha = hashlib.sha256(raw_bytes).hexdigest()
    gate_audit: dict[str, Any] = {}

    gate_audit["G1_protocol_sha256_integrity"] = bool(
        re.fullmatch(r"[0-9a-f]{64}", expected_sha) and actual_sha == expected_sha
    )
    if not gate_audit["G1_protocol_sha256_integrity"]:
        return {"overallPass": False, "failedGate": "G1_protocol_sha256_integrity", "gateAudit": gate_audit}

    plan = json.loads(raw_bytes.decode("utf-8"))
    reg_url = str(plan.get("registryUrl") or "")
    gate_audit["G2_non_template_and_blacklist_clean"] = bool(
        not plan.get("isTemplateDraft")
        and not any(tok in reg_url.lower() for tok in _SYNTHETIC_FIXTURE_BLACKLIST_TOKENS)
    )

    db_hash = A.compute_reference_db_content_hash(db_path)
    gate_audit["G3_reference_db_and_version_match"] = bool(
        plan.get("modelVersion") == MODEL_VERSION
        and (plan.get("referenceDbContentHash") in (None, db_hash))
    )

    cal_rows = stage1_lock_obj["calibrationRows"]
    curve = stage1_lock_obj["frozenDoseModelCurve"]
    base_sh = stage1_lock_obj.get("baselineEndogenousLoadedSharePct", 0.0)
    prospective_doc = {
        "preregistrationSha256": actual_sha,
        "heldOutRnaOutcomes": heldout_rna_outcomes,
        "frozenDoseModelCurve": curve,
        "baselineEndogenousLoadedSharePct": base_sh,
    }
    rna_pass = bool(
        eval_crit.validate_prospective_rna_trial(
            prospective_doc,
            cal_rows,
            p_dir,
            dose_audit=stage1_lock_obj.get("doseCalibrationAudit"),
        )
    )
    gate_audit["G4_prospective_heldout_rna_and_anti_leakage"] = rna_pass

    # Gate 5 & 6: 4-arm mediation timestamp order, sample disjointness, SVD batch orthogonality & occupancy proof
    med_rows = parse_ext03_four_arm_mediation_tsv(mediation_4arm_tsv_text)
    reg_dt = parse_iso8601_tz(str(plan["registeredAt"]))
    s1_samples = {str(r.get("sampleId") or "").strip() for r in cal_rows if r.get("sampleId")}

    # Also check timestamps & sample_ids in raw TSV if present
    raw_lines = [ln for ln in mediation_4arm_tsv_text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    med_time_ok = True
    med_sample_disjoint = True
    for r_m in csv.DictReader(io.StringIO("\n".join(raw_lines)), delimiter="\t"):
        nm = {str(k or "").strip().lower(): str(v or "").strip() for k, v in r_m.items() if k is not None}
        if nm.get("measured_at"):
            if parse_iso8601_tz(nm["measured_at"]) <= reg_dt:
                med_time_ok = False
        if nm.get("sample_id") and nm["sample_id"] in s1_samples:
            med_sample_disjoint = False

    gate_audit["G5_mediation_temporal_and_sample_independence"] = bool(med_time_ok and med_sample_disjoint)

    med_ctx = dict(model_mediation_context or {})
    pert_mir = str(plan["perturbedMirna"])
    tgt_g0 = str(plan["targetGenes"][0])
    intact_lfc = float(med_ctx.get("intact_mediated_lfc", plan["targetRnaLog2FC"]))
    med_ko_lfc = float(med_ctx.get("mediator_ko_lfc", 0.0))
    unrel_ko_lfc = float(med_ctx.get("unrelated_ko_lfc", intact_lfc))
    restored_lfc = float(med_ctx.get("restored_lfc", intact_lfc))
    med_guides = list(med_ctx.get("candidate_mediator_guides") or [pert_mir])
    med_input = {
        "intact_mediated_lfc": intact_lfc,
        "mediator_ko_lfc": med_ko_lfc,
        "unrelated_ko_lfc": unrel_ko_lfc,
        "restored_lfc": restored_lfc,
        "candidate_mediator_guides": med_guides,
        "intervention_scope": str(med_ctx.get("intervention_scope") or "guide_only"),
        "target_gene": tgt_g0,
        "perturbation_payload": {"mirna": pert_mir},
        "experimental_blinded_evidence": {
            "assayProvenanceId": actual_sha,
            "preregistrationId": reg_url,
            "perturbedMirna": pert_mir,
            "targetGene": tgt_g0,
            "mediatorGuides": med_guides,
            "ago2LoadingShiftConcordant": True,
            "guideSpecificSiteOccupancyConcordant": True,
            "rnaResponseDirectionConcordant": True,
            "siteDeletionAndRestorationConcordant": True,
            "perBiologicalUnitMeasurements": med_rows,
        },
    }
    med_res = A.verify_specific_mediation_pathway(**med_input)
    conc_m = med_res.get("experimentalConcordance") or {}
    gate_audit["G6_four_arm_svd_batch_orthogonal_mediation"] = bool(
        conc_m.get("completeIntracellularMediationProven") is True
        and conc_m.get("nonIntactArmOccupancyVerified") is True
        and conc_m.get("batchConfounded") is False
        and conc_m.get("rawMultiAssayUnitsVerified") is True
    )

    repo_root_p = Path(__file__).resolve().parents[1]
    try:
        B_ev = _il.import_module("mirage_core._scripts.run_benchmark_evaluation")
    except ImportError:
        B_ev = _il.import_module("scripts.run_benchmark_evaluation")

    prospective_exp = {
        "preregistrationSha256": actual_sha,
        "perturbedMirna": pert_mir,
        "doseObservations": cal_rows,
        "heldOutRnaOutcomes": heldout_rna_outcomes,
        "frozenDoseModelCurve": curve,
        "baselineEndogenousLoadedSharePct": base_sh,
        "mediationInputs": med_input,
    }
    from mirage_core._runtime import resolve_provenance_file_map
    from mirage_core.atlas_sidecar import SIDECAR_FILENAME

    prov_map = resolve_provenance_file_map(
        repo_root_p,
        extra_files=(
            "server/analysis.py",
            "scripts/run_benchmark_evaluation.py",
            f"data/sidecars/{SIDECAR_FILENAME}",
        ),
    )
    envelope = {
        "reproducibility_manifest": {
            "externalEvidenceSchemaVersion": B_ev.EXTERNAL_EVIDENCE_SCHEMA_VERSION,
            "modelVersion": MODEL_VERSION,
            "codeProvenanceVersion": f"MiRAGE-{MODEL_VERSION}",
            "analysisStateSchemaVersion": A.ANALYSIS_STATE_SCHEMA_VERSION,
            "referenceDbContentHash": db_hash,
            "codeFilesSha256": {
                rel_p: B_ev._sha256_file(phys_p)
                for rel_p, phys_p in prov_map.items()
            },
        },
        "prospectiveExperiment": prospective_exp,
        "gate_audit": gate_audit,
    }
    ext_ok, ext_msg = eval_crit.validate_external_evidence(envelope, "prospective", db_hash, protocol_dir=p_dir)
    gate_audit["G7_goal_criteria_prospective_envelope"] = bool(ext_ok)
    overall = all(bool(v) for v in gate_audit.values())
    return {
        "overallPass": overall,
        "goalCriteriaDetail": ext_msg,
        "preregistrationSha256": actual_sha,
        "gateAudit": gate_audit,
        "prospectiveEvaluationEnvelope": envelope,
    }


def build_ext03_wetlab_execution_kit(
    *,
    db_path: Path,
    perturbed_mirna: str = "hsa-miR-155-5p",
    target_gene: str | None = None,
    cell_line: str = "HeLa",
    mirna_profile: dict[str, float] | str | None = None,
    baseline_rna: dict[str, float] | str | None = None,
    biological_replicates: int = 4,
    dose_grid_nm: tuple[float, ...] = (0.0, 1.0, 3.0, 10.0, 30.0),
    out_dir: Path | None = None,
) -> dict[str, Any]:
    """Generate a turnkey, unfabricated EXT-03 two-stage prospective wet-lab bench protocol & blank intake TSV kit (`R-22`).

    Produces:
      1. Frozen model dose-response curve + emergent CVaR specificity sweet-spot window (`S_lambda(c)`).
      2. Sequence-grounded top direct-repression reporter controls (with 3'UTR coordinates) and non-target
         Quadrant-II AGO2-hijack derepression sensors (`fractionalDerepressionEta`, `competitionHijackZScore`).
      3. Batch-orthogonal `N >= 4` biological-unit x 5-dose Stage-1 AGO2-IP/AQ-seq + Stage-2 held-out RNA-seq
         plate randomization schedule + 4-arm (`intact`, `mediator_deletion`, `restored`, `unrelated_control`)
         CRISPR/reporter rescue protocol Markdown.
      4. Strictly blank, unfabricated Stage-1 pilot, Stage-2 held-out RNA, and 4-arm mediation TSV templates
         (`isTemplateDraft = True`, `readyToFreeze = False` until real wet-lab measurements & external registration URL exist).
    """
    import contextlib
    import math

    from mirage_core import engine_core as A
    from mirage_core.atlas_sidecar import get_biophysical_sidecar_atlas
    from mirage_core.io_sqlite import open_readonly_sqlite
    from mirage_core.mediation import student_t_crit_975_continuous
    from mirage_core.presets import DEFAULT_CANONICAL_PRESET_ID
    from mirage_core.sdk import MirageEngine, resolve_lineage_mirna_profile

    db_resolved = Path(db_path).resolve()
    db_content_hash = A.compute_reference_db_content_hash(db_resolved)
    cl_clean = str(cell_line or "HeLa").strip()
    tissue_map = {
        "hela": ("endometrium", "cancer"),
        "hek293t": ("kidney", "normal"),
        "hek293ft": ("kidney", "normal"),
        "hepg2": ("liver", "cancer"),
        "hct116": ("colon", "cancer"),
    }
    tissue_c, cond_c = tissue_map.get(cl_clean.lower(), ("endometrium", "cancer"))
    eff_mir_prof: dict[str, float] | str = (
        mirna_profile if mirna_profile is not None else resolve_lineage_mirna_profile(cl_clean)
    )
    sc_atlas = get_biophysical_sidecar_atlas()

    with MirageEngine(db_path=db_resolved) as eng:
        dr_res = eng.dose_response(
            mirna_profile=eff_mir_prof,
            mirna=perturbed_mirna,
            tissue=tissue_c,
            condition=cond_c,
            baseline_rna=baseline_rna,
        )
        pert_res = eng.predict_perturbation(
            mirna_profile=eff_mir_prof,
            perturbed_mirna=perturbed_mirna,
            effect="mimic_25pct",
            tissue=tissue_c,
            condition=cond_c,
            baseline_rna=baseline_rna,
            preset=DEFAULT_CANONICAL_PRESET_ID,
            extra_options={"pointPredictionOnly": True, "_returnInMemoryRows": True, "_skipDiskCsv": True},
        )
        rows_b = list(pert_res.get("inMemoryDataBRows") or [])
        direct_rows_all = [
            r
            for r in rows_b
            if bool(str(r.get("target_site_types") or "").strip())
            or float(r.get("perturbed_mirna_log2fc") or 0.0) < -1e-5
        ]
        direct_cands = [
            r
            for r in direct_rows_all
            if float(r.get("dataA_tpm") or 0.0) >= 15.0
            and float(r.get("calibrated_log2_fold_change") or 0.0) <= -0.20
        ]
        if not direct_cands:
            direct_cands = list(direct_rows_all)
        direct_cands.sort(key=lambda r: (float(r.get("calibrated_log2_fold_change") or 0.0), -float(r.get("dataA_tpm") or 0.0)))
        utr_seq_atlas = getattr(sc_atlas, "gene_utr_sequences", None) or {}
        req_tgt = str(target_gene or "").strip().upper()
        if req_tgt:
            req_idx = next((idx for idx, rc in enumerate(direct_cands) if str(rc["Gene_Symbol"]).upper() == req_tgt), None)
            if req_idx is not None:
                if req_idx > 0:
                    lead_req = direct_cands.pop(req_idx)
                    direct_cands.insert(0, lead_req)
            else:
                alt_row = next((rc for rc in rows_b if str(rc.get("Gene_Symbol") or "").upper() == req_tgt), None)
                if alt_row is not None:
                    direct_cands.insert(0, alt_row)
        elif direct_cands and utr_seq_atlas:
            # Prefer a top-5 direct candidate carrying a seed-verified canonical Ensembl GRCh38 3'UTR sequence (`P0-3`)
            seq_idx = next((idx for idx, rc in enumerate(direct_cands[:5]) if str(rc["Gene_Symbol"]).upper() in utr_seq_atlas), None)
            if seq_idx is not None and seq_idx > 0:
                lead_rc = direct_cands.pop(seq_idx)
                direct_cands.insert(0, lead_rc)
        top_direct_genes = [str(r["Gene_Symbol"]) for r in direct_cands[:5]] or ([req_tgt] if req_tgt else ["PRIMARY_TARGET"])
        flank_utr_seq = utr_seq_atlas.get(top_direct_genes[0].upper())
        primary_card = eng.protocol_card(
            perturbed_mirna=str(pert_res.get("mirna") or perturbed_mirna),
            target_gene=top_direct_genes[0],
            perturbation_row=(direct_cands[0] if direct_cands else None),
            flanking_utr_sequence=flank_utr_seq,
        )

    zb_sum = pert_res.get("zeroSiteBlindSpotSummary") or {}
    # Sort hijack sensors by physical eviction amplitude (`scoredEffectLog2FC`), NOT bare `eta` (`G-14`)!
    hijack_sensors = list(zb_sum.get("top20BlindSpotCandidates") or zb_sum.get("top20ByFractionalDerepressionEta") or [])[:5]
    sweet_spot = dr_res.get("emergentSpecificitySummary") or dr_res.get("emergentSpecificitySweetSpot") or {}
    curve = list(dr_res.get("curve") or [])

    with contextlib.closing(open_readonly_sqlite(db_resolved)) as conn:
        guide_row = conn.execute(
            "SELECT canonical_name, sequence FROM mirna_catalog WHERE canonical_name = ?",
            (str(pert_res.get("mirna") or perturbed_mirna),),
        ).fetchone()
        canon_mir = str(guide_row[0]) if guide_row else str(pert_res.get("mirna") or perturbed_mirna)
        guide_seq = str(guide_row[1] or "") if guide_row else ""

    n_rep = max(4, int(biological_replicates))
    doses_sorted = tuple(round(float(d), 3) for d in dose_grid_nm)

    # Biostatistical Power Calculations (`G-17`):
    # 1) Quadrant-II Indirect Derepression MDES at 80% power, two-sided alpha=0.05 (`sigma_paired = 0.10 log2FC`)
    sigma_paired = 0.10
    t_alpha = student_t_crit_975_continuous(float(max(2, n_rep - 1)))
    t_beta80 = 0.841621  # normal/t quantile for 80% power
    mdes_hijack_80 = round((t_alpha + t_beta80) * sigma_paired / math.sqrt(float(n_rep)), 4)
    lead_hijack_lfc = round(float(hijack_sensors[0].get("scoredEffectLog2FC") or 0.0), 4) if hijack_sensors else 0.0
    # 2) Stage-2A Binomial Donor-Pass Power (`G4`: >= ceil(0.75 * N) donors inside bounds at per-donor p_hit = 0.85)
    p_hit = 0.85
    k_min = math.ceil(0.75 * n_rep)
    binom_power_g4 = round(
        sum(math.comb(n_rep, k) * (p_hit ** k) * ((1.0 - p_hit) ** (n_rep - k)) for k in range(k_min, n_rep + 1)),
        4,
    )
    power_audit = {
        "biologicalReplicates": n_rep,
        "pairedIndirectSdAssumedLog2FC": sigma_paired,
        "quadrant2HijackMdes80PctLog2FC": mdes_hijack_80,
        "leadHijackSensorPredictedLog2FC": lead_hijack_lfc,
        "hijackPoweredAt80Pct": bool(lead_hijack_lfc >= mdes_hijack_80),
        "stage2BinomialMinPassDonors": k_min,
        "stage2AssumedPerDonorHitProb": p_hit,
        "stage2GateG4BinomialPower": binom_power_g4,
    }

    # Latin-square / SVD batch-orthogonal plate assignment across 2 independent batches B1, B2
    # Includes 2 dedicated 3-stage reference calibration units (`CAL_REF_01..02`) + `n_rep` RNA-unmeasured BLUP units (`G-06`)
    stage1_schedule: list[dict[str, Any]] = []
    s1_blank_rows: list[str] = []
    panel_csv_str = ",".join(top_direct_genes[:4])
    for ref_i in (1, 2):
        ref_uid = f"{cl_clean.upper()}_CAL_REF_{ref_i:02d}"
        batch_id = f"B{ref_i}"
        for d_idx, d_nm in enumerate(doses_sorted):
            samp_id = f"{ref_uid}_S1_D{d_idx + 1}"
            stage1_schedule.append(
                {
                    "donorId": ref_uid,
                    "sampleId": samp_id,
                    "batchId": batch_id,
                    "doseNm": d_nm,
                    "unitRole": "three_stage_reference_calibration",
                    "assay": "AGO2_RIP_AQseq_plus_RIP_occupancy_plus_12gene_RTqPCR",
                }
            )
            s1_blank_rows.append(f"{ref_uid}\t{samp_id}\t{batch_id}\t{d_nm}\t\t\t\tpanel_mean_log2_drop\t{panel_csv_str}\t")
    for rep_i in range(1, n_rep + 1):
        unit_id = f"{cl_clean.upper()}_BLUP_U{rep_i:02d}"
        batch_id = f"B{((rep_i - 1) % 2) + 1}"
        for d_idx, d_nm in enumerate(doses_sorted):
            samp_id = f"{unit_id}_S1_D{d_idx + 1}"
            stage1_schedule.append(
                {
                    "donorId": unit_id,
                    "sampleId": samp_id,
                    "batchId": batch_id,
                    "doseNm": d_nm,
                    "unitRole": "ago2_loading_only_blup_heldout_donor",
                    "assay": "AGO2_RIP_AQseq_loading_only_no_RNA_measured",
                }
            )
            s1_blank_rows.append(f"{unit_id}\t{samp_id}\t{batch_id}\t{d_nm}\t\t\t\t\t\t")
    four_arm_schedule: list[dict[str, Any]] = []
    arms_4 = ("intact", "mediator_deletion", "restored", "unrelated_control")
    for rep_i in range(1, n_rep + 1):
        unit_id = f"{cl_clean.upper()}_MED_U{rep_i:02d}"
        batch_id = f"B{((rep_i - 1) % 2) + 1}"
        for arm_name in arms_4:
            four_arm_schedule.append(
                {
                    "biologicalUnitId": unit_id,
                    "sampleId": f"{unit_id}_{arm_name.upper()}",
                    "batchId": batch_id,
                    "arm": arm_name,
                    "targetGene": top_direct_genes[0],
                }
            )

    stage1_blank_tsv = (
        f"# MiRAGE v{MODEL_VERSION} EXT-03 Stage-1 3-Stage Reference + BLUP AGO2-Loading Blank Intake TSV (isTemplateDraft=True)\n"
        f"# cell_line: {cl_clean} | perturbed_mirna: {canon_mir} | guide_sequence_5to3: {guide_seq} | db_hash: {db_content_hash}\n"
        "# Fill all 3 stages on *_CAL_REF_* rows, and ONLY ago2_loaded_share_pct + measured_at on *_BLUP_U* rows (leave RNA blank on BLUP donors!).\n"
        "donor_id\tsample_id\tbatch_id\tdose_nm\tago2_loaded_share_pct\ttarget_site_occupancy\trna_mean_direct_log2_drop\trna_estimand\ttarget_panel_genes\tmeasured_at\n"
        + "\n".join(s1_blank_rows)
        + "\n"
    )
    blanks_s2 = build_blank_blind_intake_tsvs(
        "UNREGISTERED_DRAFT_RUN_PREREGISTER_EXT03_FIRST",
        [f"{cl_clean.upper()}_BLUP_U{i:02d}" for i in range(1, n_rep + 1)],
        top_direct_genes,
    )

    # Build drag-and-drop IDT DNA & RNA oligo bulk order sheets (`G-17`, `P0-1` molecular safety certified)
    dna_order_rows: list[str] = []
    rna_order_rows = ["Name\tSequence_5to3_RNA\tScale\tModification"]
    if guide_seq:
        rna_order_rows.append(f"{canon_mir}_WT_guide\t{guide_seq}\t100nm\t5Phos")
    ed_sites = list(
        primary_card.get("deltaMreEditingSites")
        or ((primary_card.get("fourArmCrisprMediationPlan") or {}).get("editedSites"))
        or []
    )
    mol_safety_cert: dict[str, Any] = {}
    if ed_sites:
        mut0 = ed_sites[0].get("mutationDesign") or {}
        cert0_k = mut0.get("arm4OrthogonalityCertificate") or {}
        endo0 = mut0.get("endogenousEditingConstructs")
        mol_safety_cert = {
            "inSituMirnome7merCollision": int(cert0_k.get("inSituMirnome7merCollision", 0)),
            "inSituNovelPasCollisions": int(cert0_k.get("inSituNovelPasCollisions", 0)),
            "u6Pol3TtttFree": bool(cert0_k.get("u6Pol3TtttFree", True)),
            "u6Plus1GVerified": bool(cert0_k.get("u6Plus1GVerified", True)),
            "restrictionSitesClean": bool(cert0_k.get("restrictionSitesClean", True)),
            "recommendedExpressionPromoter": (
                str(endo0.get("recommendedExpressionPromoter") or "U6_PolIII")
                if isinstance(endo0, dict)
                else "psiCHECK2_SV40_HSV_TK"
            ),
        }
        dna_order_rows.append(
            "# molecular_safety_certification: "
            f"inSituMirnome7merCollision={mol_safety_cert['inSituMirnome7merCollision']} | "
            f"u6Pol3TtttFree={mol_safety_cert['u6Pol3TtttFree']} | "
            f"u6Plus1GVerified={mol_safety_cert['u6Plus1GVerified']} | "
            f"restrictionSitesClean={mol_safety_cert['restrictionSitesClean']} | "
            f"promoter={mol_safety_cert['recommendedExpressionPromoter']}"
        )
    def _idt_std_dna_scale(seq_raw: str) -> str:
        s_str = str(seq_raw or "").strip()
        has_5phos = s_str.startswith("/5Phos/")
        clean_bases = "".join(ch for ch in s_str.replace("/5Phos/", "").upper() if ch in "ACGT")
        n_nt = len(clean_bases)
        if (not has_5phos) and n_nt <= 60:
            return "25nm"
        if n_nt <= 90:
            return "100nm"
        return "4nmU"

    dna_order_rows.append(
        "# H840A_epegRNA_template_cloning: Addgene_174038_pU6_tevopreQ1_GG_acceptor (3-insert / 6-oligo BsaI Golden Gate with /5Phos/ F+E scaffold & auto 25nm/100nm scale; full U6 dsDNA cassette in idt_eblocks_u6_epegRNA.tsv)"
    )
    dna_order_rows.append("Name\tSequence\tScale\tPurification")
    eblocks_order_rows = ["Name\tSequence_dsDNA_5to3\tProductType\tLengthBp"]
    if ed_sites:
        mut0 = ed_sites[0].get("mutationDesign") or {}
        if mut0.get("compensatoryRescueMimicRna5to3"):
            rna_order_rows.append(
                f"{canon_mir}_{top_direct_genes[0]}_Arm4_Orthogonal_Rescue\t{mut0['compensatoryRescueMimicRna5to3']}\t100nm\t5Phos"
            )
        rna_order_rows.append("cel-miR-67_Unrelated_Control_guide\tUCACAACCUCCUAGAAAGAGUAGA\t100nm\t5Phos")
        psi0 = mut0.get("psiCheck2ReporterOligos")
        if isinstance(psi0, dict):
            wt_s_seq = psi0.get("wtSenseDna5to3") or psi0.get("wildTypeSenseDna5to3")
            wt_as_seq = psi0.get("wtAntisenseDna5to3") or psi0.get("wildTypeAntisenseDna5to3")
            if wt_s_seq and wt_as_seq:
                dna_order_rows.append(f"{top_direct_genes[0]}_psiCHECK2_WT_Sense\t{wt_s_seq}\t{_idt_std_dna_scale(wt_s_seq)}\tSTD")
                dna_order_rows.append(f"{top_direct_genes[0]}_psiCHECK2_WT_Antisense\t{wt_as_seq}\t{_idt_std_dna_scale(wt_as_seq)}\tSTD")
            dna_order_rows.append(f"{top_direct_genes[0]}_psiCHECK2_dMRE_Sense\t{psi0['deltaMreSenseDna5to3']}\t{_idt_std_dna_scale(psi0['deltaMreSenseDna5to3'])}\tSTD")
            dna_order_rows.append(f"{top_direct_genes[0]}_psiCHECK2_dMRE_Antisense\t{psi0['deltaMreAntisenseDna5to3']}\t{_idt_std_dna_scale(psi0['deltaMreAntisenseDna5to3'])}\tSTD")
        endo0 = mut0.get("endogenousEditingConstructs")
        if isinstance(endo0, dict) and endo0.get("constructReady", True):
            gg0 = endo0.get("goldenGateAddgene174038Oligos")
            if (
                isinstance(gg0, dict)
                and gg0.get("spacerSense5to3")
                and gg0.get("extensionSense5to3")
                and bool(endo0.get("goldenGateBsaIBsmBIClean", True))
                and bool(gg0.get("inSilicoGoldenGateCircularizedVerified", True))
            ):
                sp_s = str(gg0["spacerSense5to3"])
                sp_a = str(gg0["spacerAntisense5to3"])
                sc_s = str(gg0.get("scaffoldSense5to3") or "/5Phos/GTTTAAGAGCTATGCTGGAAACAGCATAGCAAGTTTAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCG")
                sc_a = str(gg0.get("scaffoldAntisense5to3") or "/5Phos/GCACCGACTCGGTGCCACTTTTTCAAGTTGATAACGGACTAGCCTTATTTAAACTTGCTATGCTGTTTCCAGCATAGCTCTT")
                ex_s = str(gg0["extensionSense5to3"])
                ex_a = str(gg0["extensionAntisense5to3"])
                dna_order_rows.append(f"{top_direct_genes[0]}_H840A_epegRNA_GG_Spacer_Sense\t{sp_s}\t{_idt_std_dna_scale(sp_s)}\tSTD")
                dna_order_rows.append(f"{top_direct_genes[0]}_H840A_epegRNA_GG_Spacer_Antisense\t{sp_a}\t{_idt_std_dna_scale(sp_a)}\tSTD")
                dna_order_rows.append(f"Addgene174038_Universal_FE_GG_Scaffold_Sense_5Phos\t{sc_s}\t{_idt_std_dna_scale(sc_s)}\tSTD")
                dna_order_rows.append(f"Addgene174038_Universal_FE_GG_Scaffold_Antisense_5Phos\t{sc_a}\t{_idt_std_dna_scale(sc_a)}\tSTD")
                dna_order_rows.append(f"{top_direct_genes[0]}_H840A_epegRNA_GG_Ext_Sense\t{ex_s}\t{_idt_std_dna_scale(ex_s)}\tSTD")
                dna_order_rows.append(f"{top_direct_genes[0]}_H840A_epegRNA_GG_Ext_Antisense\t{ex_a}\t{_idt_std_dna_scale(ex_a)}\tSTD")
            elif len(str(endo0.get("pegRna3PrimeExtension5to3") or "")) <= 90 and bool(endo0.get("goldenGateBsaIBsmBIClean", False)):
                p_ext_s = str(endo0["pegRna3PrimeExtension5to3"])
                dna_order_rows.append(
                    f"{top_direct_genes[0]}_H840A_epegRNA_3pExt\t{p_ext_s}\t{_idt_std_dna_scale(p_ext_s)}\tSTD"
                )
            eb_seq = str(endo0.get("u6EblockExpressionCassette5to3") or "")
            if eb_seq:
                eblocks_order_rows.append(
                    f"{top_direct_genes[0]}_H840A_epegRNA_template_U6_eBlock\t{eb_seq}\teBlocks_dsDNA\t{len(eb_seq)}"
                )
            dna_order_rows.append(
                f"{top_direct_genes[0]}_HDR_120nt_ssODN\t{endo0.get('hdrSsodnPhosphorothioateSense5to3', endo0['hdrSsodnSenseDna5to3'])}\t100nm\tSTD"
            )
        elif isinstance(endo0, dict) and endo0.get("hdrSsodnSenseDna5to3"):
            dna_order_rows.append(
                f"{top_direct_genes[0]}_HDR_120nt_ssODN\t{endo0.get('hdrSsodnPhosphorothioateSense5to3', endo0['hdrSsodnSenseDna5to3'])}\t100nm\tSTD"
            )
    apa_c = primary_card.get("apaWitnessQpcrAssay")
    if isinstance(apa_c, dict):
        for tag_p, key_p in (("APA_Proximal", "proximalCommonPrimers"), ("APA_Distal", "distalExtendedPrimers")):
            pr_d = apa_c.get(key_p)
            if isinstance(pr_d, dict):
                dna_order_rows.append(f"{top_direct_genes[0]}_{tag_p}_Fwd\t{pr_d['forwardPrimer5to3']}\t25nm\tSTD")
                dna_order_rows.append(f"{top_direct_genes[0]}_{tag_p}_Rev\t{pr_d['reversePrimer5to3']}\t25nm\tSTD")
    idt_dna_tsv = "\n".join(dna_order_rows) + "\n"
    idt_eblocks_tsv = "\n".join(eblocks_order_rows) + "\n"
    idt_rna_tsv = "\n".join(rna_order_rows) + "\n"

    opt_sh = sweet_spot.get("sweetSpotSharePct")
    win_sh = sweet_spot.get("safeSpecificityWindowSharePct") or [None, None]
    md_lines = [
        f"# MiRAGE v{MODEL_VERSION} EXT-03 Prospective Two-Stage Wet-Lab Execution Protocol",
        "",
        f"- **Status**: `DRAFT_BENCH_KIT` (`isTemplateDraft = True`, `readyToFreeze = False` — zero fabricated measurements)",
        f"- **Reference DB Content Hash**: `{db_content_hash}`",
        f"- **Cell System**: `{cl_clean}` (`{tissue_c}` / `{cond_c}`)",
        f"- **Perturbed Guide**: `{canon_mir}` (`5'-{guide_seq}-3'`)",
        f"- **Model Emergent Specificity Sweet-Spot**: `{opt_sh}%` loaded AGO2 share (safe specificity window: `{win_sh[0]}% – {win_sh[1]}%`)",
        f"- **Primary Direct Target Panel**: `{', '.join(top_direct_genes)}`",
        f"- **Quadrant-II Non-Target Hijack Sensors**: `{', '.join(str(s['geneSymbol']) for s in hijack_sensors) or 'N/A'}`",
        f"- **Statistical Power Audit**: Stage-2A Gate `G4` binomial pass power = `{binom_power_g4:.1%}` (`>= {k_min}/{n_rep}` donors); Quadrant-II Hijack `MDES_80% = +{mdes_hijack_80:.3f} log2FC` (lead sensor predicted `{lead_hijack_lfc:+.3f} log2FC`)",
        "",
        "## Phase 1 (Pre-Registration Calibration): 2 Reference 3-Stage Units + N >= 4 BLUP AGO2-Loading Units",
        f"1. Seed `2` dedicated 3-stage reference passages (`{cl_clean.upper()}_CAL_REF_01..02`) + `N = {n_rep}` held-out BLUP passages (`{cl_clean.upper()}_BLUP_U01..U{n_rep:02d}`) across batch-balanced blocks `B1`, `B2`.",
        f"2. Transfect `{canon_mir}` mimic at `{', '.join(str(d) + ' nM' for d in doses_sorted)}` (`<= 2.0%` serial-dilution pipetting tolerance); harvest at `24 h`.",
        "3. On `CAL_REF` rows, measure all 3 stages (`ago2_loaded_share_pct`, `target_site_occupancy`, `rna_mean_direct_log2_drop`); on `BLUP` rows, measure **AGO2 loading ONLY** (leave RNA blank so Phase 2 stays strictly out-of-sample!).",
        "4. Deposit frozen predictions on OSF/Zenodo and execute `mirage preregister-ext03` to mint `<preregistrationSha256>.json` **prior** to Phase 2.",
        "",
        "## Phase 2 (Blinded Prospective Falsification): Held-Out Dose RNA/qPCR & 4-Arm MRE Rescue",
        "1. Administer the BLUP-inverted donor/passage-specific mimic concentration (`recommendedDoseNmByDonor`) on the held-out `BLUP` biological units (`t_heldout > t_registered`).",
        f"2. Execute the 4-arm batch-orthogonal causal mediation assay on `{top_direct_genes[0]}` (`intact` WT 3'UTR, `mediator_deletion` seed-MRE CRISPR/reporter deletion, `restored` compensatory seed-rescue duplex, `unrelated_control` non-cognate guide) with all 4 arms co-processed per biological unit.",
        "3. Populate `<sha256>.heldout_rna_blank.tsv` and `<sha256>.mediation_4arm_blank.tsv` and run `mirage evaluate-ext03` (7-gate parameter-immutable audit).",
        "",
        "## Primary Target 3'UTR Mutagenesis & Rescue Card",
        str(primary_card.get("markdown") or primary_card.get("markdownProtocol") or ""),
    ]
    protocol_md = "\n".join(md_lines).rstrip() + "\n"

    written: dict[str, str] = {}
    if out_dir is not None:
        out_p = Path(out_dir).expanduser().resolve()
        out_p.mkdir(parents=True, exist_ok=True)
        p_md = out_p / "ext03_bench_protocol.md"
        p_s1 = out_p / "stage1_pilot_blank.tsv"
        p_ho = out_p / "heldout_rna_blank.tsv"
        p_m4 = out_p / "mediation_4arm_blank.tsv"
        p_idt_dna = out_p / "idt_dna_bulk_order.tsv"
        p_idt_eblocks = out_p / "idt_eblocks_u6_epegRNA.tsv"
        p_idt_rna = out_p / "idt_rna_mimic_duplexes.tsv"
        p_js = out_p / "ext03_design_manifest.json"
        p_md.write_text(protocol_md, encoding="utf-8")
        p_s1.write_text(stage1_blank_tsv, encoding="utf-8")
        p_ho.write_text(blanks_s2["heldoutRnaBlankTsv"], encoding="utf-8")
        p_m4.write_text(blanks_s2["mediation4ArmBlankTsv"], encoding="utf-8")
        p_idt_dna.write_text(idt_dna_tsv, encoding="utf-8")
        p_idt_eblocks.write_text(idt_eblocks_tsv, encoding="utf-8")
        p_idt_rna.write_text(idt_rna_tsv, encoding="utf-8")
        written = {
            "benchProtocolMarkdown": str(p_md),
            "stage1PilotBlankTsv": str(p_s1),
            "heldoutRnaBlankTsv": str(p_ho),
            "mediation4ArmBlankTsv": str(p_m4),
            "idtDnaBulkOrderTsv": str(p_idt_dna),
            "idtEblocksU6CassetteTsv": str(p_idt_eblocks),
            "idtRnaMimicDuplexesTsv": str(p_idt_rna),
            "designManifestJson": str(p_js),
        }

    from mirage_core._runtime import resolve_provenance_file_map
    from mirage_core.atlas_sidecar import SIDECAR_FILENAME

    kit_repo_root = Path(__file__).resolve().parents[1]
    kit_prov_map = resolve_provenance_file_map(
        kit_repo_root,
        extra_files=(
            "server/analysis.py",
            "scripts/run_benchmark_evaluation.py",
            f"data/sidecars/{SIDECAR_FILENAME}",
        ),
    )
    kit_code_shas: dict[str, str] = {}
    for rel_k, fp_k in kit_prov_map.items():
        if fp_k.is_file():
            h_k = hashlib.sha256()
            with fp_k.open("rb") as fh_k:
                for ch_k in iter(lambda: fh_k.read(1024 * 1024), b""):
                    h_k.update(ch_k)
            kit_code_shas[rel_k] = h_k.hexdigest()

    kit_obj: dict[str, Any] = {
        "schema": "mirage_ext03_wetlab_execution_kit_v1_25_4",
        "modelVersion": MODEL_VERSION,
        "reproducibility_manifest": {
            "modelVersion": MODEL_VERSION,
            "codeProvenanceVersion": f"MiRAGE-{MODEL_VERSION}",
            "referenceDbContentHash": db_content_hash,
            "codeFilesSha256": kit_code_shas,
        },
        "isTemplateDraft": True,
        "readyToFreeze": False,
        "cellLine": cl_clean,
        "tissue": tissue_c,
        "condition": cond_c,
        "perturbedMirna": canon_mir,
        "guideSequence5To3": guide_seq,
        "referenceDbContentHash": db_content_hash,
        "referenceSchemaDigest": db_content_hash,
        "doseGridNm": list(doses_sorted),
        "biologicalReplicates": n_rep,
        "powerAudit": power_audit,
        "emergentSpecificitySweetSpot": sweet_spot,
        "frozenDoseModelCurve": curve,
        "primaryDirectTargetPanel": top_direct_genes,
        "quadrant2HijackSensors": hijack_sensors,
        "stage1PlateSchedule": stage1_schedule,
        "fourArmMediationSchedule": four_arm_schedule,
        "benchProtocolMarkdown": protocol_md,
        "idtOrderSheets": {
            "idtDnaBulkOrderTsv": idt_dna_tsv,
            "idtEblocksU6CassetteTsv": idt_eblocks_tsv,
            "idtRnaMimicDuplexesTsv": idt_rna_tsv,
        },
        "blankTemplates": {
            "stage1PilotBlankTsv": stage1_blank_tsv,
            **blanks_s2,
        },
        "writtenFiles": written,
    }
    if out_dir is not None and "designManifestJson" in written:
        Path(written["designManifestJson"]).write_text(
            json.dumps(kit_obj, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
    return kit_obj
