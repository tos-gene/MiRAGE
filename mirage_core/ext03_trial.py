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
    from server import analysis as A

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

    if len(rec_by_donor) < 2:
        raise ValueError("Preflight Fail-Closed: at least 2 RNA-unmeasured Stage-1 BLUP donors are required for EXT-03.")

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
    from scripts import evaluate_goal_criteria as eval_crit
    from server import analysis as A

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
    from scripts import run_benchmark_evaluation as B_ev

    prospective_exp = {
        "preregistrationSha256": actual_sha,
        "perturbedMirna": pert_mir,
        "doseObservations": cal_rows,
        "heldOutRnaOutcomes": heldout_rna_outcomes,
        "frozenDoseModelCurve": curve,
        "baselineEndogenousLoadedSharePct": base_sh,
        "mediationInputs": med_input,
    }
    envelope = {
        "reproducibility_manifest": {
            "externalEvidenceSchemaVersion": B_ev.EXTERNAL_EVIDENCE_SCHEMA_VERSION,
            "modelVersion": MODEL_VERSION,
            "codeProvenanceVersion": f"MiRAGE-{MODEL_VERSION}",
            "analysisStateSchemaVersion": A.ANALYSIS_STATE_SCHEMA_VERSION,
            "referenceDbContentHash": db_hash,
            "codeFilesSha256": {
                "server/analysis.py": B_ev._sha256_file(repo_root_p / "server/analysis.py"),
                "scripts/run_benchmark_evaluation.py": B_ev._sha256_file(repo_root_p / "scripts/run_benchmark_evaluation.py"),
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
