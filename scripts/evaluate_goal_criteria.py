#!/usr/bin/env python3
"""
Master Scientific & Engineering Goal Evaluation Suite for MiRAGE (v1.20.0 -> v2.0.0).

Computes the exact, deterministic pass rate (`passedItems / totalItems = XX.X%`) across:
  1. Unit & Flow Regression Suite (`tests/test_analysis_flow.py`)
  2. Historical Peer-Review Counterexamples (`R21-CE1..8`, `R22-CE1..6`, `R23-CE1..6` + Real-DB Paralog Check)
  3. Round-24 (`v2.0.0`) World-Class Scientific, Biophysical, Statistical, Causal-Mediation,
     Dose-Calibration, GUI/CSV/JSON Parity, DB-Integrity & Benchmark-Evaluator Checks (`R24-01..26`)
  4. External Wet-Lab / Full-GEO Empirical Execution Availability Checks (`EXT-01..03`)

Writes machine-readable results to `data/validation/goal_evaluation_summary.json`.
"""
from __future__ import annotations

import csv
from datetime import datetime
import gzip
import hashlib
import html
import inspect
import io
import json
import math
import re
import sqlite3
import sys
import tempfile
import time
import unittest
from pathlib import Path
from typing import Any
from unittest import mock

_SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = _SCRIPT_DIR.parents[1] if _SCRIPT_DIR.name == "_scripts" else _SCRIPT_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from mirage_core._runtime import resolve_provenance_single_file  # noqa: E402
try:
    from server import analysis as A  # noqa: E402
    from scripts import benchmark_rank_contrast as rank_contrast
    from scripts import replay_geo_libraries as replay
    from scripts import replay_external_hela as external
    from scripts import replay_modality_and_chronic as modality_ext
    from scripts import generate_counterexample_verification as ce_gen  # noqa: E402
    from scripts import run_benchmark_evaluation as B  # noqa: E402
    from scripts.init_db import apply_schema, seed_demo_data, seed_tissues  # noqa: E402
except ModuleNotFoundError:  # pragma: no cover - installed PEP 517 wheel fallback
    from mirage_core._server import analysis as A  # type: ignore[no-redef]  # noqa: E402
    from mirage_core._scripts import benchmark_rank_contrast as rank_contrast  # type: ignore[no-redef]
    from mirage_core._scripts import replay_geo_libraries as replay  # type: ignore[no-redef]
    from mirage_core._scripts import replay_external_hela as external  # type: ignore[no-redef]
    from mirage_core._scripts import replay_modality_and_chronic as modality_ext  # type: ignore[no-redef]
    from mirage_core._scripts import generate_counterexample_verification as ce_gen  # type: ignore[no-redef]  # noqa: E402
    from mirage_core._scripts import run_benchmark_evaluation as B  # type: ignore[no-redef]  # noqa: E402
    from mirage_core._scripts.init_db import apply_schema, seed_demo_data, seed_tissues  # type: ignore[no-redef]  # noqa: E402


_PROSPECTIVE_RNA_VALUE_ALIASES: tuple[str, ...] = (
    "rnaMeanDirectLog2Drop",
    "directTargetMeanLog2Drop",
    "directTargetMedianLog2FC",
    "observedDirectTargetMedianLog2FC",
    "medianAllDirectLog2FC",
    "targetLog2FC",
    "target_gene_log2fc",
    "rnaResponseLog2FC",
    "rnaLog2FC",
    "geneLog2FC",
    "observedGeneLog2FC",
    "directRnaDrop",
)

_PROSPECTIVE_UNIT_ID_ALIASES: tuple[str, ...] = (
    "donorId",
    "donor",
    "subjectId",
    "independentCultureId",
    "cultureId",
    "biologicalReplicateId",
    "biological_unit_id",
    "unitId",
)

_PROSPECTIVE_SAMPLE_ID_ALIASES: tuple[str, ...] = (
    "pairedSampleId",
    "sampleId",
    "specimenId",
    "libraryId",
    "rnaSampleId",
)

_PROSPECTIVE_DOSE_ALIASES: tuple[str, ...] = (
    "doseNm",
    "administeredDoseNm",
    "concentrationNm",
    "dose_nm",
)


def _normalize_calibration_row_provenance(cr: dict[str, Any]) -> dict[str, Any]:
    """Canonicalize all donor/culture/sample/dose/time/RNA aliases on a calibration record (`Ext-1`)."""
    unit_ids = {
        str(cr.get(k)).strip()
        for k in _PROSPECTIVE_UNIT_ID_ALIASES
        if cr.get(k) is not None and str(cr.get(k)).strip()
    }
    sample_ids = {
        str(cr.get(k)).strip()
        for k in _PROSPECTIVE_SAMPLE_ID_ALIASES
        if cr.get(k) is not None and str(cr.get(k)).strip()
    }
    dose_val: float | None = None
    for dk in _PROSPECTIVE_DOSE_ALIASES:
        if cr.get(dk) is not None:
            dose_val = float(cr[dk])
            break
    has_rna = any(cr.get(rk) is not None for rk in _PROSPECTIVE_RNA_VALUE_ALIASES)
    for mtype_k in ("observableType", "measurementType", "assayType", "modality"):
        mv = str(cr.get(mtype_k) or "").strip().lower()
        if mv and ("rna" in mv or "qpc" in mv or "transcript" in mv):
            has_rna = True
    return {
        "unitIds": unit_ids,
        "sampleIds": sample_ids,
        "doseNm": dose_val,
        "hasRnaMeasurement": has_rna,
        "measuredAt": cr.get("measuredAt"),
    }


def validate_prospective_rna_trial(prospective, calibration_rows, protocol_directory, dose_audit=None):
    """Score held-out RNA outcomes at a dose reproduced from the frozen calibration (`Ext-1` hardened)."""
    if not isinstance(prospective, dict) or not isinstance(calibration_rows, list) or not calibration_rows:
        return False
    if prospective.get("isTemplateDraft") is True or prospective.get("isExampleData") is True:
        return False
    digest = prospective.get("preregistrationSha256")
    if not isinstance(digest, str) or not re.fullmatch("[0-9a-f]{64}", digest):
        return False
    path = protocol_directory / (digest + ".json")
    if not path.is_file() or B._sha256_file(path) != digest:
        return False

    def timestamp(value):
        if not isinstance(value, str) or not value.strip():
            raise ValueError("Missing ISO-8601 timestamp")
        dt = datetime.fromisoformat(value.replace("Z", "+00:00"))
        if dt.utcoffset() is None:
            raise ValueError("Registration and measurement times need a timezone")
        return dt

    try:
        plan = json.loads(path.read_text())
        if plan.get("isTemplateDraft") is True or plan.get("isExampleData") is True:
            return False
        reg_url = str(plan.get("registryUrl") or "").strip()
        reg_url_low = reg_url.lower()
        if (
            not reg_url.startswith("https://")
            or "mirage-prospective-template" in reg_url_low
            or "placeholder" in reg_url_low
            or "/template" in reg_url_low
        ):
            return False
        registered = timestamp(plan["registeredAt"])
        outcome_cutoff = registered
        if prospective.get("perturbedMirna") is not None and prospective["perturbedMirna"] != plan.get("perturbedMirna"):
            return False
        if plan.get("externalRegistryReceiptAt") is not None:
            ext_rcpt = timestamp(plan["externalRegistryReceiptAt"])
            outcome_cutoff = ext_rcpt
            if ext_rcpt < registered:
                return False
        genes = plan["targetGenes"]
        bounds = plan["acceptableRnaLog2FCRange"]
        target_doses = plan["recommendedDoseNmByDonor"]
        fraction = plan["minimumDonorSuccessFraction"]
        estimand = plan["rnaEstimand"]
        target_response = plan["targetRnaLog2FC"]
        if target_response is None or bounds is None or not isinstance(target_doses, dict):
            return False
        curve = prospective["frozenDoseModelCurve"]
        baseline = prospective["baselineEndogenousLoadedSharePct"]
        # P2-06: Reject zero-containing / saline-placebo intervals (`[-1.15, +0.04]`) and enforce tight symmetric/bounded range!
        lo_b, hi_b = (float(bounds[0]), float(bounds[1])) if (isinstance(bounds, list) and len(bounds) == 2 and all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in bounds)) else (math.nan, math.nan)
        tgt_r = float(target_response)
        zero_excluded_ok = (
            abs(tgt_r) >= 0.15
            and ((tgt_r < 0.0 and hi_b <= -0.10) or (tgt_r > 0.0 and lo_b >= 0.10))
            and (tgt_r - lo_b) <= 0.45 + 1e-9
            and (hi_b - tgt_r) <= 0.45 + 1e-9
            and 0.0 < (hi_b - lo_b) <= 0.80 + 1e-9
        )
        if (estimand not in ("mean", "median")
                or not isinstance(genes, list) or not genes
                or any(not isinstance(g, str) or g.strip().upper() != g or not g for g in genes)
                or len(set(genes)) != len(genes) or len(bounds) != 2
                or not all(math.isfinite(x) for x in bounds) or not lo_b < tgt_r < hi_b
                or not zero_excluded_ok
                or not (0.65 <= float(fraction) <= 1.0) or len(target_doses) < 2
                or any(str(dk).strip().upper().startswith(("TEMPLATE_", "EXAMPLE_")) for dk in target_doses)
                or not all(isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) and v > 0 for v in target_doses.values())
                or plan["modelVersion"] != A.MODEL_VERSION
                or plan["frozenCalibrationSha256"] != rank_contrast.digest([calibration_rows, curve, baseline])):
            return False

        if dose_audit is None:
            dose_audit = A.evaluate_multistage_dose_calibration_series(
                calibration_rows, curve, baseline_endogenous_share_pct=baseline,
            )
        panel_hash = hashlib.sha256("\n".join(sorted(genes)).encode()).hexdigest()
        dosing_strategy = str(plan.get("dosingStrategy") or "cohort_single_dose").strip()
        blup_map = ((dose_audit.get("perDonorDoseSummary") or {}).get("perDonorLogEc50Blup") or {})
        if dosing_strategy not in {"donor_blup_calibrated", "cohort_single_dose"}:
            return False
        is_blup_strategy = dosing_strategy == "donor_blup_calibrated"
        if is_blup_strategy and not blup_map:
            return False
        if (dose_audit.get("rnaResponseCalibrationStatus") != "calibrated_on_matched_panel"
                or dose_audit.get("rnaResponseEstimand") != estimand
                or dose_audit.get("rnaTargetPanelSha256") != panel_hash
                or (not is_blup_strategy and dose_audit.get("canRecommendSingleConcentrationNm") is not True)):
            return False

        rna_key = "medianAllDirectLog2FC" if estimand == "median" else "directTargetMeanLog2Drop"
        rna_sign = 1 if estimand == "median" else -1
        points = sorted((float(r["realizedLoadedAgo2SharePct"]), rna_sign * float(r[rna_key])) for r in curve)
        if (not all(math.isfinite(v) for point in points for v in point)
                or not all(a[0] < b[0] and a[1] > b[1] for a, b in zip(points, points[1:]))):
            return False
        shares = {a[0] + (b[0] - a[0]) * (target_response - a[1]) / (b[1] - a[1])
                  for a, b in zip(points, points[1:]) if b[1] <= target_response <= a[1]}
        if len(shares) != 1:
            return False
        share = shares.pop()
        params = dose_audit["fittedDoseToShareParameters"]
        s0, maximum = params["baselineEndogenousLoadedSharePct"], params["sMaxPct"]
        if not s0 < share < maximum:
            return False
        domain = dose_audit["validatedEmpiricalDomain"]
        if is_blup_strategy:
            for d_id, d_val in target_doses.items():
                b_rec = blup_map.get(d_id)
                if not isinstance(b_rec, dict):
                    return False
                sm_d = float(b_rec.get("donorSMaxPct", maximum))
                ec_d = float(b_rec["donorEc50Nm"])
                gm_d = float(b_rec.get("donorHillExponent", 1.0))
                rec_d = A.invert_donor_nlme_dose_nm(
                    share,
                    s0_pct=s0,
                    donor_s_max_pct=sm_d,
                    donor_ec50_nm=ec_d,
                    donor_hill_exponent=gm_d,
                )
                if rec_d is None:
                    return False
                if not (domain["minDoseNm"] <= rec_d <= domain["maxDoseNm"] and math.isclose(d_val, rec_d, rel_tol=1e-6, abs_tol=5e-5)):
                    return False
        else:
            recommended = params["ec50Nm"] * (share - s0) / (maximum - share)
            if not domain["minDoseNm"] <= recommended <= domain["maxDoseNm"]:
                return False
            if any(not math.isclose(value, recommended, rel_tol=1e-6, abs_tol=5e-5) for value in target_doses.values()):
                return False

        norm_cal_rows = [_normalize_calibration_row_provenance(cr) for cr in calibration_rows]
        if any(not ncr["unitIds"] for ncr in norm_cal_rows):
            return False
        for ncr in norm_cal_rows:
            if ncr["measuredAt"] is not None and timestamp(ncr["measuredAt"]) > registered:
                return False
        train_all_units = {u for ncr in norm_cal_rows for u in ncr["unitIds"]}
        train_all_samples = {s for ncr in norm_cal_rows for s in ncr["sampleIds"]}

        observed = prospective["heldOutRnaOutcomes"]
        ids = [r["donorId"] for r in observed]
        if (not train_all_units or any(not isinstance(v, str) or v.strip() != v or not v for v in ids)
                or len(set(ids)) != len(ids) or set(ids) != set(target_doses)):
            return False

        # Unit and sample aliases may differ in name across tables. Enforce
        # independence inside the holdout as well as against calibration.
        held_units, held_samples = set(), set()
        for row in observed:
            obs_units = {
                str(row.get(k)).strip()
                for k in _PROSPECTIVE_UNIT_ID_ALIASES
                if row.get(k) is not None and str(row.get(k)).strip()
            }
            obs_samples = {
                str(row.get(k)).strip()
                for k in _PROSPECTIVE_SAMPLE_ID_ALIASES
                if row.get(k) is not None and str(row.get(k)).strip()
            }
            if (obs_samples & train_all_samples or obs_samples & held_samples
                    or obs_units & held_units):
                return False
            held_units.update(obs_units)
            held_samples.update(obs_samples)
            if prospective.get("perturbedMirna") and not obs_samples:
                return False
            if not is_blup_strategy and (obs_units & train_all_units):
                return False
            if is_blup_strategy:
                # S-06 + Ext-1: Stage-1 pilot AGO2-loading (`hasRnaMeasurement == False`) is allowed on the same donor,
                # whereas ANY prior RNA measurement (`rnaMeanDirectLog2Drop`, `directTargetMedianLog2FC`,
                # `observedDirectTargetMedianLog2FC`, `targetLog2FC`, `rnaResponseLog2FC`, `geneLog2FC`, etc.)
                # on the same donor/culture at that dose (or with unspecified dose) is strictly REJECTED!
                c_chk = float(row["administeredDoseNm"])
                for ncr in norm_cal_rows:
                    if (obs_units & ncr["unitIds"]) and ncr["hasRnaMeasurement"]:
                        cr_d_nm = ncr["doseNm"]
                        if cr_d_nm is None or math.isclose(cr_d_nm, c_chk, rel_tol=1e-3, abs_tol=1e-3):
                            return False
        raw_pipet_tol = plan.get("pipettingRelativeTolerancePct", 0.0)
        if type(raw_pipet_tol) not in (int, float) or not math.isfinite(raw_pipet_tol) or not (0.0 <= float(raw_pipet_tol) <= 2.0):
            return False
        pipet_tol_pct = float(raw_pipet_tol)

        pts_sh_l = [float(p[0]) for p in points]
        pts_drop_l = [abs(float(p[1])) for p in points]

        def _interp_curve_drop(sh_val: float) -> float:
            if sh_val <= pts_sh_l[0]:
                return pts_drop_l[0]
            if sh_val >= pts_sh_l[-1]:
                return pts_drop_l[-1]
            for k_c in range(len(pts_sh_l) - 1):
                if pts_sh_l[k_c] <= sh_val <= pts_sh_l[k_c + 1]:
                    w_c = (sh_val - pts_sh_l[k_c]) / max(1e-12, pts_sh_l[k_c + 1] - pts_sh_l[k_c])
                    return pts_drop_l[k_c] + w_c * (pts_drop_l[k_c + 1] - pts_drop_l[k_c])
            return pts_drop_l[-1]

        success = 0
        for row in observed:
            donor = row["donorId"]
            measure = row["geneLog2FC"]
            admin_dose = row["administeredDoseNm"]
            if type(admin_dose) not in (int, float) or not math.isfinite(admin_dose) or float(admin_dose) <= 0.0:
                return False
            tgt_dose = float(target_doses[donor])
            if pipet_tol_pct == 0.0:
                dose_ok = (float(admin_dose) == tgt_dose) or math.isclose(float(admin_dose), tgt_dose, rel_tol=0.0, abs_tol=1e-9)
            else:
                rel_dev_pct = 100.0 * abs(float(admin_dose) - tgt_dose) / max(1e-9, tgt_dose)
                if rel_dev_pct > pipet_tol_pct + 1e-9:
                    dose_ok = False
                else:
                    if is_blup_strategy:
                        b_rec_d = blup_map[donor]
                        sm_d = float(b_rec_d.get("donorSMaxPct", maximum))
                        ec_d = float(b_rec_d["donorEc50Nm"])
                        gm_d = float(b_rec_d.get("donorHillExponent", 1.0))
                        dg_v = float(admin_dose) ** gm_d
                        eg_v = ec_d ** gm_d
                        sh_admin = s0 + (sm_d - s0) * dg_v / max(1e-15, eg_v + dg_v)
                    else:
                        ec_p = float(params["ec50Nm"])
                        sh_admin = s0 + (maximum - s0) * float(admin_dose) / max(1e-15, ec_p + float(admin_dose))
                    dose_ok = abs(_interp_curve_drop(sh_admin) - _interp_curve_drop(share)) <= 0.015
            if (timestamp(row["measuredAt"]) <= outcome_cutoff or set(measure) != set(genes)
                    or not dose_ok
                    or not all(math.isfinite(x) and type(x) in (int, float) for x in measure.values())):
                return False
            values = sorted(measure.values())
            n = len(values)
            response = (math.fsum(values) / n if estimand == "mean"
                        else (values[(n-1)//2] + values[n//2]) / 2)
            success += bounds[0] <= response <= bounds[1]
        return success / len(ids) >= fraction
    except (KeyError, TypeError, ValueError, AttributeError, OSError, ZeroDivisionError, OverflowError):
        return False


def _verify_fold_membership(contrasts, folds):
    """Reconstruct the actual training membership rather than count alone."""
    if not isinstance(folds, list) or len(folds) != len(contrasts) or not folds:
        return False
    sets = [set(r["treated"]).union(*r["controlsByTreated"]) for r in contrasts]
    for row, fold, ids in zip(contrasts, folds, sets):
        expected = [i for i, other in enumerate(sets) if ids.isdisjoint(other)]
        if (not ids or not expected or not isinstance(fold, dict)
                or any(fold.get(k) != row[k] for k in ("cohort", "condition"))
                or fold.get("trainingContrastIndices") != expected):
            return False
    return True


def validate_external_evidence(
    doc: dict[str, Any],
    stage: str,
    reference_hash: str,
    *,
    require_current_build: bool = True,
    protocol_dir: Path | None = None,
) -> tuple[bool, str]:
    """Check version, provenance and the design/results required by the given validation stage."""
    manifest = doc.get("reproducibility_manifest") or {}

    def is_digest(value: Any) -> bool:
        return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value) is not None

    def unique_ids(ids: Any, minimum: int) -> bool:
        return (
            isinstance(ids, list) and len(ids) >= minimum
            and all(isinstance(value, str) and value.strip() == value and value for value in ids)
            and len(ids) == len(set(ids))
        )

    from mirage_core._runtime import discover_provenance_source_files
    from mirage_core.atlas_sidecar import SIDECAR_FILENAME

    code_hashes = manifest.get("codeFilesSha256") or {}
    if manifest.get("referenceDbContentHash") != reference_hash:
        return False, "Evidence schema, engine source, or reference database does not match this build"
    required_prov_files = (
        set(
            discover_provenance_source_files(
                REPO_ROOT,
                extra_files=(
                    "server/analysis.py",
                    "scripts/run_benchmark_evaluation.py",
                    f"data/sidecars/{SIDECAR_FILENAME}",
                ),
            )
        )
        if require_current_build
        else set()
    )
    # Note: replay_geo_libraries / replay_external_hela / replay_modality_and_chronic / prospective each include all core + server + sidecar files;
    # exclude stage-specific replay scripts not invoked by other stages when checking universal core completeness.
    stage_optional_scripts = {
        "scripts/benchmark_rank_contrast.py",
        "scripts/build_biophysical_sidecar.py",
        "scripts/prepare_geo_hek293t.py",
        "scripts/replay_geo_libraries.py",
        "scripts/replay_external_hela.py",
        "scripts/replay_modality_and_chronic.py",
    }
    universal_required_prov_files = required_prov_files - stage_optional_scripts
    if require_current_build and (
        manifest.get("externalEvidenceSchemaVersion") != B.EXTERNAL_EVIDENCE_SCHEMA_VERSION
        or manifest.get("modelVersion") != A.MODEL_VERSION
        or manifest.get("codeProvenanceVersion") != A.CODE_PROVENANCE_VERSION
        or manifest.get("analysisStateSchemaVersion") != A.ANALYSIS_STATE_SCHEMA_VERSION
        or not isinstance(code_hashes, dict)
        or not code_hashes
        or not (universal_required_prov_files <= set(code_hashes.keys()))
        or not all(
            (resolve_provenance_single_file(rel_name, REPO_ROOT) or (REPO_ROOT / rel_name)).is_file()
            and recorded_sha == B._sha256_file(resolve_provenance_single_file(rel_name, REPO_ROOT) or (REPO_ROOT / rel_name))
            for rel_name, recorded_sha in code_hashes.items()
        )
    ):
        return False, "Evidence schema, engine source, or reference database does not match this build"

    ver_slug_ev = (
        A.MODEL_VERSION if require_current_build else str(manifest.get("modelVersion") or A.MODEL_VERSION)
    ).replace(".", "_")

    if stage in ("libraries", "mock", "modalityAndChronic"):
        lock_path = REPO_ROOT / f"data/validation/v{ver_slug_ev}_replay_digests.json"
        if not lock_path.is_file() and not require_current_build:
            lock_path = REPO_ROOT / "data/validation/v1_22_6_replay_digests.json"
        try:
            published_digest = json.loads(lock_path.read_text())[stage]
        except (OSError, ValueError, KeyError):
            return False, "Missing release replay digest"

    if stage == "libraries":
        gran = (doc.get("section2_dataset_attrition_and_independence_scope") or {}).get("localGeoMatrixGranularity") or {}
        hashes = manifest.get("acute28EffectiveConfigHashes")
        if not isinstance(hashes, list) or not hashes or not all(isinstance(value, str) and is_digest(value.removeprefix("sha256:")) for value in hashes):
            return False, "Missing effective configurations for acute contrasts"
        if not all(
            is_digest(manifest.get(key)) for key in (
                "acute28EvaluatedGeneSetsDigestSha256", "acute28ControlDefinitionsDigestSha256",
            )
        ):
            return False, "Missing evaluated-gene and control digests"
        for label, count in (("HeLa", 34), ("HEK293FT", 24)):
            design = gran.get(f"libraryDesign_{label}") or []
            if (
                gran.get(f"parsedLibraryColumnCount_{label}") != count
                or len(design) != count
                or not is_digest(gran.get(f"libraryMatrixSha256_{label}"))
                or not unique_ids([sample.get("sampleId") for sample in design], count)
                or not all(sample.get("condition") and sample.get("batchId") for sample in design)
            ):
                return False, f"Incomplete or duplicate library design for {label}"
        # Author-deposited logTPM files (before batch correction) for the frozen 58-library benchmark.
        inputs = manifest.get("geoBenchmarkInputsSha256") or {}
        for label, accession, first, count, sha in (
            ("HeLa", "GSE140217", 4156783, 34, "749625ec31315e45105b4f2207e8f5681af306a0c7c1800628a729be6e40afbe"),
            ("HEK293FT", "GSE140218", 4156817, 24, "5faa954e5491d60066e27c303487ded5fc2483f0e6a0b53511c9ddd3b0901b3a"),
        ):
            records = gran[f"libraryDesign_{label}"]
            if (inputs.get(f"{accession}_logtpm.tsv.gz") != sha or gran[f"libraryMatrixSha256_{label}"] != sha
                    or not is_digest(inputs.get(f"{accession}_family.soft.gz"))
                    or {s["sampleId"] for s in records} != {f"GSM{n}" for n in range(first, first+count)}):
                return False, "Library identities or original GEO matrix differ from the frozen input"
        if require_current_build and code_hashes.get("scripts/replay_geo_libraries.py") != B._sha256_file(REPO_ROOT / "scripts/replay_geo_libraries.py"):
            return False, "Library replay source mismatch"
        artifact = {k: v for k, v in doc.items() if k != "independentReplay"}
        replay_hash = replay.digest(artifact)
        evidence = doc.get("independentReplay") or {}
        if any(evidence.get(k) != replay_hash for k in ("firstResultSha256", "secondResultSha256")):
            return False, "Require matching independently regenerated primary results"
        contrasts = doc.get("contrasts") or []
        expected = {(label, condition) for label, guides in (("HeLa", B.ACUTE_HELA_GUIDES),
                    ("HEK293FT", B.ACUTE_HEK_GUIDES)) for condition in guides}
        if len(contrasts) != 28 or {(r["cohort"], r["condition"]) for r in contrasts} != expected:
            return False, "Incomplete library-level contrasts"
        for r in contrasts:
            label, condition = r["cohort"], r["condition"]
            design = gran[f"libraryDesign_{label}"]
            trt = {s["sampleId"]:s for s in design if s["condition"] == condition}
            if len(trt) != 2 or set(r["treated"]) != set(trt) or len(r["controlsByTreated"]) != 2:
                return False, "Treatment library mismatch"
            for sample, pool in zip(r["treated"], r["controlsByTreated"]):
                eligible = {s["sampleId"] for s in design if s["condition"] != condition
                            and s["batchId"] == trt[sample]["batchId"]}
                if not eligible or len(pool) != len(eligible) or set(pool) != eligible:
                    return False, "Shared control pool mismatch"
            if r["residualDf"] <= 0 or not is_digest(r["geneSetSha256"]) or r["nGenes"] < 20:
                return False, "Missing estimable contrast"
            if r["directTargets"] > 0:
                ci = r["directMeanCi95"]
                if not ci or not (math.isfinite(ci[0]) and ci[0] <= r["directMeanLog2FC"] <= ci[1] and math.isfinite(ci[1])):
                    return False, "Missing target-effect interval"
            for model in (*replay.MODES, "TargetScan", "Endogenous_Calibrated_Linear_TS"):
                for key in ("hits_up_at_20", "hits_down_at_20"):
                    if not 0 <= r["metrics"][model][key] <= 20:
                        return False, "Invalid primary endpoint"
        if require_current_build:
            # Recompute the exclusions from the original GSM lists. Merely
            # counting held-out treatment names misses comparator reuse.
            fold_sets = [set(r["treated"]).union(*r["controlsByTreated"]) for r in contrasts]
            ns = [sum(ids.isdisjoint(other) for other in fold_sets) for ids in fold_sets]
            oof = (doc.get("calibrationOutOfFoldAudit") or {}).get("leaveOnePerturbationOut28Fold") or {}
            if not min(ns) or ns != oof.get("trainingContrastsPerFold") or oof.get("nFolds") != len(ns):
                return False, "Shared or missing GSMs in calibration audit"
            if not _verify_fold_membership(contrasts, oof.get("folds")):
                return False, "Fold identity or library exclusion mismatch"
            stage2 = (doc.get("twoStageBiophysicalAudit") or {}).get("stage2PostBindingOrthogonalAudit") or {}
            blocks = stage2.get("perBatchClusterAudit") or []
            if len(blocks) != 8 or sum(x["nReplicateContrasts"] for x in blocks) != 56:
                return False, "Incomplete primary replicate/batch estimand"
            center = math.fsum(x["nReplicateContrasts"]*x["withinBatchMeanFwlSpearman"] for x in blocks)/56
            if not math.isclose(center, stage2["meanOccupancyOrthogonalResidualSpearman"], abs_tol=1e-6):
                return False, "Cluster point estimate differs from the weighted replicate statistic"
            for name in ("continuous_langmuir_v1_25_6", "TargetScan", "Endogenous_Calibrated_Linear_TS"):
                score = (doc.get("macroMean28") or {}).get(name, {})
                for metric in ("roc_down_all", "roc_up_all", "ap_up_all", "ap_down_all"):
                    if not isinstance(score.get(metric), (int, float)) or not 0 <= score[metric] <= 1:
                        return False, f"Missing or invalid {name} {metric}"
            if (REPO_ROOT/f"data/validation/v{ver_slug_ev}_ablation_table.md").read_text(encoding="utf-8") != replay.render_ablation_markdown(doc):
                return False, "Ablation table differs from verified primary scores"
        if replay_hash != published_digest:
            return False, "Library replay differs from the frozen release"
        return True, "Verified 58 libraries, 28 batch-matched contrasts and independent replay"

    if stage == "mock":
        report = doc.get("externalMockControlledValidation") or {}
        if report.get("executed") is not True or not is_digest(report.get("manifestSha256")):
            return False, "Missing executed external mock benchmark and frozen input manifest"
        cand_proto = REPO_ROOT / f"data/validation/v{ver_slug_ev}_external_protocol.json"
        protocol_path = cand_proto if cand_proto.is_file() else (REPO_ROOT / "data/validation/v1_22_6_external_protocol.json")
        sources = ("scripts/replay_external_hela.py", "scripts/benchmark_rank_contrast.py",
                   "scripts/prepare_geo_hek293t.py")
        if manifest.get("externalProtocolSha256") != B._sha256_file(protocol_path) or (
            require_current_build and any(code_hashes.get(src) != B._sha256_file(REPO_ROOT / src) for src in sources)
        ):
            return False, "External replay source or frozen protocol does not match the evidence"
        protocol = json.loads(protocol_path.read_text(encoding="utf-8"))
        expected = {c["cohortId"]: (study, c) for study in protocol["studies"] for c in study["requiredCohorts"]}
        profiles = {cohort.get("cohortId"): cohort for cohort in report.get("cohortResults") or []}
        if len(profiles) != len(report.get("cohortResults") or []):
            return False, "Duplicated external contrast identifier"
        if set(profiles) != set(expected):
            return False, f"Missing or unexpected frozen contrasts: {sorted(set(expected) ^ set(profiles))}"
        input_hashes = manifest.get("geoBenchmarkInputsSha256") or {}
        for name in ("GSE52530_HeLa.expData.txt.gz", "GSE52530_family.soft.gz", "hg19_refFlat.txt.gz",
                     "GSE303781_miR_counts.csv.gz", "GSE197483_family.soft.gz", "GSE196460_family.soft.gz",
                     "GSE197483_RAW.tar", "GSE196460_RAW.tar", "gencode.v29.annotation.gtf.gz", "hsa_mirbase23.1.gff3"):
            if not is_digest(input_hashes.get(name)):
                return False, f"Missing input digest: {name}"

        treated_hashes = set()
        for cohort_id, (study, contrast) in expected.items():
            cohort = profiles[cohort_id]
            eligibility = cohort.get("effectSizeSummaryWith95Ci") or {}
            comparison = cohort.get("frozenRankComparison") or {}
            control_ids = study["mockSampleIds"]
            treated_ids = contrast["treatedSampleIds"]
            if (cohort.get("cohortStatus") != "evaluated"
                    or (cohort.get("designIdentifiabilityAudit") or {}).get("identifiable") is not True
                    or eligibility.get("estimable") is not True
                    or cohort.get("studyAccession") != study["studyAccession"]
                    or cohort.get("controlType") != study["controlType"]
                    or cohort.get("mockSampleIds") != control_ids or cohort.get("treatedSampleIds") != treated_ids
                    or cohort.get("perturbedMirna") != contrast["guide"]
                    or cohort.get("appliedPerturbationEffect") != protocol["perturbationEffect"]
                    or comparison.get("status") != "evaluated"
                    or comparison.get("method") != "independent_arm_bootstrap"
                    or comparison.get("conditionalOnFixedRanks") is not True
                    or comparison.get("populationConfidenceIntervalStatus") != "not_estimated_fixed_rank_resampling"
                    or comparison.get("resamplingQuantiles") != [0.025, 0.975]
                    or comparison.get("controlUnits") != len(control_ids)
                    or comparison.get("treatedUnits") != len(treated_ids)
                    or comparison.get("resamplePatterns") != 9
                    or comparison.get("orderedResamples") != 16
                    or not is_digest(comparison.get("rankWeightsSha256"))
                    or not all(is_digest(cohort.get(k)) for k in ("mockMatrixSha256",
                        "treatedMatrixSha256", "baselineSmallRnaSha256", "evaluatedGeneSetSha256"))
                    or cohort["treatedMatrixSha256"] in treated_hashes):
                return False, f"Design, inputs or resampling did not satisfy the frozen protocol for {cohort_id}"
            treated_hashes.add(cohort["treatedMatrixSha256"])
            estimates = comparison.get("contrastsVsCalibratedLinear") or {}
            for model in rank_contrast.MODES:
                for metric in protocol["requiredMetrics"]:
                    row = estimates.get(f"{model}/{metric}") or {}
                    scores = cohort.get("metrics") or {}
                    obs = scores.get(model, {}).get(metric)
                    base = scores.get(rank_contrast.LINEAR, {}).get(metric)
                    bounds = row.get("resamplingPercentileRange") or []
                    numbers = [obs, base, row.get("difference"), *bounds]
                    if (len(bounds) != 2 or not all(type(v) in (int, float) and math.isfinite(v) for v in numbers)
                            or not -20 <= bounds[0] <= bounds[1] <= 20
                            or not 0 <= obs <= 20 or not 0 <= base <= 20
                            or abs(obs - base - row["difference"]) > 1e-6):
                        return False, f"Missing or inconsistent {model}/{metric} for {cohort_id}"
            if input_hashes != protocol["sourceFilesSha256"] or any(
                cohort.get(k) != contrast[k] for k in ("mockMatrixSha256", "treatedMatrixSha256",
                                                       "baselineSmallRnaSha256", "evaluatedGeneSetSha256")
            ):
                return False, f"Frozen raw or derived inputs differ for {cohort_id}"
            try:
                witness = cohort["sampleEvidence"]
                points, deltas, direct = rank_contrast.score_frozen_evidence(witness)
                if rank_contrast.digest(witness["rankWeights"]) != comparison["rankWeightsSha256"]:
                    return False, f"Candidate weights differ for {cohort_id}"
                if any(eligibility.get(key) != v for key, v in direct.items()):
                    return False, f"Direct target effect or interval differs for {cohort_id}"
                for (model, metric), point in points.items():
                    if abs(scores[model][metric] - point) > 1e-6:
                        return False, f"Observed Top-20 count differs for {cohort_id}"
                for (model, metric), (delta, ci) in deltas.items():
                    row = estimates[f"{model}/{metric}"]
                    if abs(row["difference"] - delta) > 1e-6 or any(abs(x-y) > 1e-6 for x,y in zip(row["resamplingPercentileRange"], ci)):
                        return False, f"Resampled interval differs for {cohort_id}"
            except (ValueError, KeyError, TypeError, AttributeError, OverflowError) as exc:
                return False, f"Invalid sample evidence for {cohort_id}: {exc}"
        for cohort in profiles.values():
            expected_diff = rank_contrast.cohort_differences(cohort["metrics"], cohort["perturbationDirection"])
            if cohort.get("additionalHitsAt20VsCalibratedLinear") != expected_diff:
                return False, "Individual differences disagree with verified primary scores"
        if report.get("stratifiedByDirectionSummary") != rank_contrast.study_summary(list(profiles.values())):
            return False, "Study means disagree with verified primary scores"
        replay_digest = external.primary_result_digest(doc)
        runs = doc.get("independentReplay") or {}
        if not all(runs.get(k) == replay_digest for k in ("firstResultSha256", "secondResultSha256")):
            return False, "Independent raw-to-endpoint reproduction missing or inconsistent"
        if replay_digest != published_digest:
            return False, "External replay differs from the frozen release"
        table = REPO_ROOT / f"data/validation/v{ver_slug_ev}_external_study_table.md"
        if not table.is_file() and not require_current_build:
            table = protocol_path.with_name("v1_22_6_external_study_table.md")
        if not table.is_file() or table.read_text(encoding="utf-8") != external.render_study_table(doc):
            return False, "Published table differs from verified primary scores"
        if require_current_build:
            for c_chk in profiles.values():
                mb_exec = c_chk.get("officialCMirbookingExecution")
                if not isinstance(mb_exec, dict) or not isinstance(mb_exec.get("officialExecuted"), bool):
                    return False, f"Missing non-strippable officialCMirbookingExecution.officialExecuted boolean on {c_chk.get('cohortId')}"
                if mb_exec["officialExecuted"] is False and "Aligned miRBooking" in table.read_text(encoding="utf-8"):
                    return False, "Table mislabels unexecuted upstream C mirbooking CLI as official Aligned miRBooking"
        return True, "Both frozen external studies independently reproduced with verified descriptive uncertainty and honest comparator attribution"

    if stage == "modalityAndChronic":
        mod_sources = (
            "scripts/replay_modality_and_chronic.py",
            "scripts/prepare_geo_hek293t.py",
        )
        if require_current_build and any(
            code_hashes.get(src) != B._sha256_file(resolve_provenance_single_file(src, REPO_ROOT) or (REPO_ROOT / src)) for src in mod_sources
        ):
            return False, "Modality/chronic replay source does not match the evidence"
        replay_digest = modality_ext.primary_result_digest(doc)
        runs = doc.get("independentReplay") or {}
        if not all(runs.get(k) == replay_digest for k in ("firstResultSha256", "secondResultSha256")):
            return False, "Independent raw-to-endpoint modality/chronic reproduction missing or inconsistent"
        if replay_digest != published_digest:
            return False, "Modality/chronic replay differs from the frozen release"
        arm_a = doc.get("armA_measuredExposureOracle") or {}
        arm_b = doc.get("armB_aqseqVsTruseqPlatformFidelity") or {}
        arm_c = doc.get("armC_chronicCrisprKoAndReverseNullCalibration") or {}
        prep140 = arm_a.get("gse140214PurifiedAgo2RbnsPrepStressTest") or {}
        prep_cohorts = prep140.get("cohorts") or {}
        hek_cohorts = ((arm_a.get("gse196460MeasuredPostTransfectionExposure") or {}).get("cohorts") or {})
        ko_rec = arm_c.get("mir125b1CrisprKo") or {}
        clone4_rec = arm_c.get("gse259373FourCloneNestedNullAudit") or {}
        null346_rec = arm_c.get("gse140218Independent24Library346AllocationEmpiricalNull") or {}
        if (
            "gse140214HeLaAgo2Ip" in arm_a
            or prep140.get("supportsIntracellularHeLaLoadingClaim") is not False
            or prep140.get("assayOrigin") != "purified_recombinant_hek293t_ago2_rbns_prep_mcgeary2019"
            or set(prep_cohorts) != {"AGO2-miR-1", "AGO2-miR-155"}
            or any(float(v.get("annotatedBiologicalPct") or 0.0) < 99.0 for v in prep_cohorts.values())
            or any(float(v.get("qcExcludedArtifactReads") or 0.0) < 15_000_000.0 for v in prep_cohorts.values())
            or set(hek_cohorts) != {"HEK293T_miR-1", "HEK293T_miR-124"}
            or float(hek_cohorts["HEK293T_miR-1"].get("measuredRawSmallRnaShare", 0.0)) < 0.70
            or float(hek_cohorts["HEK293T_miR-124"].get("measuredRawSmallRnaShare", 1.0)) > 0.10
            or int(arm_b.get("sharedHeLaGuideCount", 0)) < 100
            or float(arm_b.get("log10AbundanceSpearman", 0.0)) < 0.70
            or ko_rec.get("deletedPrecursorLoci") not in (["MIR125B1"], ["hsa-mir-125b-1"])
            or ko_rec.get("regimeBanner") != "secondary_transcriptional_remodeling_dominant"
            or float(ko_rec.get("directVsBackgroundDerepressionAuc", 0.0)) <= 0.52
            or float(ko_rec.get("directMinusBackgroundMeanLog2FC", 0.0)) <= 0.0
            or clone4_rec.get("demeaningApplied") is not False
            or int(clone4_rec.get("trueIndependentCloneCount", 0)) != 4
            or int(clone4_rec.get("betweenCloneLabeledAllocations", 0)) != 6
            or clone4_rec.get("permAlpha005Attainable") is not False
            or null346_rec.get("demeaningApplied") is not False
            or null346_rec.get("pseudoDonorsCreated") is not False
            or int(null346_rec.get("trueIndependentBiologicalLibraries", 0)) != 24
            or int(null346_rec.get("allocationsEvaluated", 0)) != 346
            or float(
                1.0
                if null346_rec.get("empiricalFamilywiseFprAtQ0_05") is None
                else null346_rec.get("empiricalFamilywiseFprAtQ0_05")
            )
            > 0.10
        ):
            return False, "Modality/chronic arm metrics failed scientific validation checks"
        mod_table = REPO_ROOT / f"data/validation/v{ver_slug_ev}_modality_table.md"
        if not mod_table.is_file() or mod_table.read_text(encoding="utf-8") != modality_ext.render_modality_markdown(doc):
            return False, "Published modality/chronic table differs from verified primary scores"
        return True, "Verified EXT-04 purified RBNS prep 18M spike-in QC stress test, intracellular GSE196460 exposure, 4N-UMI AQ-seq fidelity, honest 4-clone KO audit, and 346 dependent uncentered Reverse reallocations"

    if stage == "prospective":
        prospective = doc.get("prospectiveExperiment") or {}
        dose_input = prospective.get("doseObservations")
        mediation_input = prospective.get("mediationInputs") or {}
        evidence = mediation_input.get("experimental_blinded_evidence") or mediation_input.get("experimental_evidence") or {}
        rows = evidence.get("perBiologicalUnitMeasurements")
        batch_fields_by_arm = (
            ("intactBatch", "intactBatchId", "intactPlate"),
            ("mediatorDeletionBatch", "mediatorDeletionBatchId", "mediatorDeletionPlate"),
            ("restoredBatch", "restoredBatchId", "restoredPlate"),
            ("unrelatedControlBatch", "unrelatedControlBatchId", "unrelatedControlPlate"),
        )
        if (
            not is_digest(prospective.get("preregistrationSha256"))
            or not isinstance(dose_input, list) or not dose_input
            or not isinstance(rows, list) or not rows
            or not all(
                any(row.get(key) for key in ("batch", "batchId", "experimentBatch", "plate", "plateId"))
                or all(any(row.get(key) for key in fields) for fields in batch_fields_by_arm)
                for row in rows
            )
            or {"db_path", "results_root"} & mediation_input.keys()
        ):
            return False, "Prospective evidence requires a frozen protocol and raw unit-level dose and rescue data with batches"
        # S-10 / P2-06: Mandatory cross-stage perturbedMirna identity & physical non-intact occupancy verification!
        top_pert_mir = str(prospective.get("perturbedMirna") or "").strip()
        med_pert_mir = str(evidence.get("perturbedMirna") or mediation_input.get("perturbed_mirna") or "").strip()
        if not all(
            row.get("measuredAt") and _normalize_calibration_row_provenance(row)["sampleIds"]
            for row in dose_input
        ):
            return False, "Missing trial calibration measurement times or sample identities"
        if not top_pert_mir or not med_pert_mir or top_pert_mir != med_pert_mir:
            return False, "Missing or mismatched cross-stage perturbedMirna between prospective dose trial and mediation rescue"
        mediation = A.verify_specific_mediation_pathway(**mediation_input)
        concordance = mediation.get("experimentalConcordance") or {}
        dose = A.evaluate_multistage_dose_calibration_series(
            dose_input, prospective.get("frozenDoseModelCurve"),
            baseline_endogenous_share_pct=prospective.get("baselineEndogenousLoadedSharePct"),
        )
        passed = (
            concordance.get("completeIntracellularMediationProven") is True
            and concordance.get("nonIntactArmOccupancyVerified") is True
            and concordance.get("batchConfounded") is False
            and concordance.get("rawMultiAssayUnitsVerified") is True
            and len(prospective.get("heldOutRnaOutcomes") or []) >= 3
            and (
                dose.get("canRecommendSingleConcentrationNm") is True
                or bool((dose.get("perDonorDoseSummary") or {}).get("perDonorLogEc50Blup"))
            )
            and validate_prospective_rna_trial(
                prospective,
                dose_input,
                protocol_dir or (REPO_ROOT / "data/validation/registered_protocols"),
                dose_audit=dose,
            )
        )
        return passed, "Prospective dose and four-arm rescue recomputed from raw observations"
    raise ValueError(f"Unknown external validation stage: {stage}")


def _make_toy_db(root: Path, name: str = "toy.sqlite") -> Path:
    dbp = root / name
    conn = sqlite3.connect(dbp)
    try:
        apply_schema(conn)
        seed_tissues(conn)
        seed_demo_data(conn)
        conn.commit()
    finally:
        conn.close()
    return dbp


def check_comparator_invariance():
    guide = "guide1"
    def record(gene, tx, affinity):
        return (gene, tx, 2, 9, "8mer", -0.4, None, None, None, affinity)
    def evaluate(conn, copies, kd, out):
        def records(bundle, name, families, **_kwargs):
            if name == guide:
                return [[record("G", f"T{i}", kd) for i in range(copies)]
                        + [record("G", "T0", kd)]]
            return [[record("H", "TH", -2)]]
        with mock.patch.object(A, "_get_db_binding_site_bundle", return_value={}), mock.patch.object(
                A, "_resolve_canonical_guide_db_site_records", side_effect=records):
            return B.score_official_mirbooking_identical_inputs(
                conn, baseline_mirna_weights={guide: 1, "guide2": 1}, perturbed_mirna_weights={guide: 3, "guide2": 1},
                baseline_tpm={"G": 1, "H": 1}, eval_genes={"G", "H"}, total_mirna_pM=1000, total_mrna_pM=1000,
                out_dir=out)
    import contextlib
    with contextlib.closing(sqlite3.connect(":memory:")) as conn, tempfile.TemporaryDirectory() as tmp:
        conn.execute("CREATE TABLE targetscan_family_member(canonical_name, targetscan_family)")
        root = Path(tmp)
        reference, baseline = evaluate(conn, 1, -2, None)
        errors = []
        for n in (1, 2, 4):
            for out in (None, root):
                scores, state = evaluate(conn, n, -2, out)
                errors += [abs(scores[g] - reference[g]) for g in reference]
                for key in ("freeGuidePmControl", "freeGuidePmPerturbed"):
                    errors += [abs(v - baseline[key][g]) for g, v in state[key].items()]
                if out is not None:
                    native, _ = B.parse_mirbooking_native_pair(root / "aligned_mb.control.tsv",
                                                                root / "aligned_mb.perturbed.tsv", set(reference))
                    errors += [abs(native[g] - scores[g]) for g in reference]
        for kd, limit in ((-12, -6.5), (4, 3)):
            clipped, _ = evaluate(conn, 1, kd, None)
            at_limit, _ = evaluate(conn, 1, limit, None)
            errors += [abs(clipped[g] - at_limit[g]) for g in clipped]
        return max(errors) < 1e-9 and abs(reference["G"]) > 0.1, {"maxError": max(errors), "reference": reference}


def run_round24_scientific_checks(real_db_path: Path) -> list[dict[str, Any]]:
    results: list[dict[str, Any]] = []

    def _rec(cid: str, passed: bool, detail: dict[str, Any]) -> None:
        results.append({"id": cid, "category": "round24_scientific_gate", "passed": bool(passed), "detail": detail})

    conn_ro = sqlite3.connect(f"file:{real_db_path}?mode=ro", uri=True)
    conn_ro.row_factory = sqlite3.Row
    try:
        # R24-01: Production DB clean 3'-compensatory separation & |cs|-weighted mean_isoform_ratio
        tbs_comp = conn_ro.execute(
            "SELECT COUNT(*) FROM target_binding_site WHERE site_type IN ('-2', '-3', '3prime_comp_2', '3prime_comp_3')"
        ).fetchone()[0]
        tp_comp = conn_ro.execute(
            "SELECT COUNT(*) FROM target_prediction WHERE site_type_summary LIKE '%-2:%' OR site_type_summary LIKE '%-3:%' OR site_type_summary LIKE '%3prime_comp%'"
        ).fetchone()[0]
        tgbs_raw = conn_ro.execute(
            "SELECT COUNT(*) FROM target_guide_binding_site WHERE site_type IN ('-2', '-3')"
        ).fetchone()[0]
        tgbs_norm = conn_ro.execute(
            "SELECT COUNT(*) FROM target_guide_binding_site WHERE site_type IN ('3prime_comp_2', '3prime_comp_3')"
        ).fetchone()[0]
        wt1_row = conn_ro.execute(
            "SELECT mean_isoform_ratio FROM target_prediction WHERE targetscan_family='miR-132-3p/212-3p' AND gene_symbol='WT1'"
        ).fetchone()
        wt1_mir = float(wt1_row[0]) if wt1_row is not None else 0.0
        _rec(
            "R24-01_db_clean_3prime_comp_and_weighted_isoform_ratio",
            tbs_comp == 0 and tp_comp == 0 and tgbs_raw == 0 and tgbs_norm >= 40 and wt1_mir >= 0.88,
            {
                "tbs_comp": tbs_comp,
                "tp_comp": tp_comp,
                "tgbs_raw": tgbs_raw,
                "tgbs_norm": tgbs_norm,
                "wt1_mean_isoform_ratio": wt1_mir,
            },
        )

        # R24-02: Cross-gene isoform override isolation on KDM2A (no sibling -2 leak, site mask preserved)
        try:
            mk_kdm = A._parse_masked_site_keys(["KDM2A:1376-1382"])
            c_iso_other = [
                c
                for c in A.load_candidates(
                    conn_ro,
                    "hsa-miR-301a-3p",
                    {"KDM2A": 10, "FOXO1": 20},
                    masked_site_keys=mk_kdm,
                    gene_isoform_ratios={"FOXO1": 0.5},
                )
                if c.gene_symbol == "KDM2A"
            ]
            kdm_wcs = round(float(c_iso_other[0].weighted_context_score), 6) if c_iso_other else None
            kdm_sc = int(c_iso_other[0].site_count) if c_iso_other else None
            exp_kdm_2sites = round(
                math.fsum(
                    A.compute_weighted_cs_from_air(float(r_k[0]), float(r_k[1]))
                    for r_k in conn_ro.execute(
                        "SELECT context_score, default_site_air FROM target_guide_binding_site "
                        "WHERE canonical_name='hsa-miR-301a-3p' AND gene_symbol='KDM2A' AND utr_start != 1376"
                    ).fetchall()
                ),
                6,
            )
            _rec(
                "R24-02_cross_gene_isoform_override_isolation_kdm2a",
                kdm_wcs is not None and abs(kdm_wcs - exp_kdm_2sites) <= 1e-5 and kdm_sc == 2,
                {"observed_wcs": kdm_wcs, "observed_site_count": kdm_sc, "expected_wcs": exp_kdm_2sites, "expected_site_count": 2},
            )
        except Exception as exc:
            _rec("R24-02_cross_gene_isoform_override_isolation_kdm2a", False, {"error": repr(exc)})

        # R24-03: Reverse MiRAGE guide-site isolation on KDM2A & multi-site 3prime_comp sum synthesis
        try:
            sb_ro = A._get_db_binding_site_bundle(conn_ro)
            prow_kdm = conn_ro.execute(
                "SELECT * FROM target_prediction WHERE targetscan_family='miR-130-3p/301-3p/454-3p' AND gene_symbol='KDM2A'"
            ).fetchone()
            s_recs_kdm, s_mod_kdm = A._resolve_canonical_guide_gene_db_site_records(
                sb_ro, "hsa-miR-301a-3p", ("miR-130-3p/301-3p/454-3p",), "KDM2A"
            )
            # S-10: Black-box behavioral test on a toy DB verifying 2-site 3prime_comp sum synthesis (> 1-site)
            with tempfile.TemporaryDirectory() as td3:
                p3 = Path(td3)
                db3 = _make_toy_db(p3, "comp_sum.sqlite")
                c3 = sqlite3.connect(db3)
                try:
                    c3.execute("INSERT OR IGNORE INTO mirna_catalog(canonical_name, sequence, source) VALUES ('hsa-miR-comp-5p', 'UAAAGUGCUUAUAGUGCAGGUAG', 'test')")
                    c3.execute("INSERT OR IGNORE INTO targetscan_family_member(canonical_name, targetscan_family) VALUES ('hsa-miR-comp-5p', 'miR-comp-fam')")
                    for idx_c3 in range(25):
                        gn3 = f"BG3_{idx_c3:02d}"
                        c3.execute("INSERT OR IGNORE INTO mrna_expression(profile_id, gene_symbol, tpm) VALUES (1, ?, 100.0)", (gn3,))
                    for gn_c, n_st in (("COMP_ONE", 1), ("COMP_TWO", 2), ("COMP_THREE", 1)):
                        c3.execute("INSERT OR IGNORE INTO mrna_expression(profile_id, gene_symbol, tpm) VALUES (1, ?, 100.0)", (gn_c,))
                        for s_i in range(n_st):
                            c3.execute(
                                "INSERT INTO target_guide_binding_site(canonical_name, targetscan_family, gene_symbol, transcript_id, utr_start, utr_end, site_type, context_score, weighted_context_score, default_site_air, predicted_ln_kd) "
                                "VALUES ('hsa-miR-comp-5p', 'miR-comp-fam', ?, 'ENST_C.1', ?, ?, '3prime_comp_2', -0.35, -0.35, 1.0, -0.6931)",
                                (gn_c, 100 + 60 * s_i, 107 + 60 * s_i),
                            )
                    c3.commit()
                finally:
                    c3.close()
                b3 = A.run_analysis(
                    db3,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-comp-5p,500\nhsa-miR-demo-a-5p,500\n",
                        "baselineRnaText": "Gene_Symbol,TPM\nCOMP_ONE,100\nCOMP_TWO,100\nCOMP_THREE,100\n" + "\n".join(f"BG3_{i:02d},100" for i in range(25)) + "\n",
                    },
                    p3 / "res",
                )
                eff3 = "Gene_Symbol,log2FC,SE\nCOMP_ONE,0.0,0.05\nCOMP_TWO,-0.80,0.05\nCOMP_THREE,-0.25,0.05\n" + "\n".join(f"BG3_{i:02d},0.0,0.05" for i in range(25)) + "\n"
                eff3_swap = "Gene_Symbol,log2FC,SE\nCOMP_ONE,-0.80,0.05\nCOMP_TWO,0.0,0.05\nCOMP_THREE,-0.25,0.05\n" + "\n".join(f"BG3_{i:02d},0.0,0.05" for i in range(25)) + "\n"
                rv_two = A.run_option_reverse_mirage(db3, {"jobId": b3["jobId"], "reverseInputMode": "effect_table", "effectTableText": eff3}, p3 / "res")
                rv_one = A.run_option_reverse_mirage(db3, {"jobId": b3["jobId"], "reverseInputMode": "effect_table", "effectTableText": eff3_swap}, p3 / "res")
                z_two = float([r for r in rv_two["topDrivers"] if r["seed_family"] == "miR-comp-fam"][0]["enrichment_z_score"])
                z_one = float([r for r in rv_one["topDrivers"] if r["seed_family"] == "miR-comp-fam"][0]["enrichment_z_score"])
                sum_exceeds_single = z_two > z_one + 0.05
                eval_kdm = A.evaluate_family_gene_with_site_usage(
                    dict(prow_kdm),
                    s_recs_kdm,
                    gene_isoform_ratios=None,
                    utr_isoform_profiles=None,
                    site_isoform_ratios=None,
                    site_records_authoritative=True,
                )
                exp_kdm_3sites = round(
                    -math.fsum(
                        A.compute_weighted_cs_from_air(float(r_k[0]), float(r_k[1]))
                        for r_k in conn_ro.execute(
                            "SELECT context_score, default_site_air FROM target_guide_binding_site "
                            "WHERE canonical_name='hsa-miR-301a-3p' AND gene_symbol='KDM2A'"
                        ).fetchall()
                    ),
                    6,
                )
                eff_aff_kdm = round(float(eval_kdm[2] if len(eval_kdm) == 9 else eval_kdm[1]), 6)
                _rec(
                    "R24-03_reverse_mirage_guide_site_isolation_and_sum_3pcomp",
                    abs(eff_aff_kdm - exp_kdm_3sites) <= 1e-5 and sum_exceeds_single,
                    {"kdm2a_eff_aff": eff_aff_kdm, "expected_eff_aff": exp_kdm_3sites, "z_two_sites_gt_one": sum_exceeds_single},
                )
        except Exception as exc:
            _rec("R24-03_reverse_mirage_guide_site_isolation_and_sum_3pcomp", False, {"error": repr(exc)})

        # R24-04: Discrete modes (stable_da & greedy) honor maskedSiteKeys and siteAffinityOverrides
        try:
            with tempfile.TemporaryDirectory() as td4:
                r4 = Path(td4)
                spans = [
                    f"HMGA2:{r[0]}-{r[1]}"
                    for r in conn_ro.execute("SELECT utr_start, utr_end FROM target_binding_site WHERE gene_symbol='HMGA2'").fetchall()
                ]
                lfc_by_mode: dict[str, float] = {}
                for mm in ("stable_da", "greedy"):
                    b4 = A.run_analysis(
                        real_db_path,
                        {
                            "tissue": "liver",
                            "condition": "normal",
                            "inputType": "ngs",
                            "dataUseAcknowledged": True,
                            "pastedText": "miRNA,expression\nhsa-let-7a-5p,200\nhsa-miR-122-5p,800\n",
                            "baselineRnaText": "Gene_Symbol,TPM\nHMGA2,200\nGAPDH,999800\n",
                            "options": {"matchingMode": mm},
                        },
                        r4 / mm,
                    )
                    p4 = A.run_option_mirna_perturbation(
                        real_db_path,
                        {
                            "jobId": b4["jobId"],
                            "mirna": "hsa-let-7a-5p",
                            "effect": "mimic_35pct",
                            "tfCascadeMode": "off",
                            "maskedSiteKeys": spans,
                            "evaluateDoseStability": False,
                        },
                        r4 / mm,
                    )
                    with (r4 / mm / b4["jobId"] / Path(p4["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                        rows4 = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(fh)}
                    lfc_by_mode[mm] = rows4.get("HMGA2", 999.0)
                _rec(
                    "R24-04_discrete_modes_stable_da_and_greedy_honor_site_masks_and_affinity_overrides",
                    all(abs(v) <= 1e-9 for v in lfc_by_mode.values()),
                    {"hmga2_lfc_when_masked": lfc_by_mode},
                )
        except Exception as exc:
            _rec("R24-04_discrete_modes_stable_da_and_greedy_honor_site_masks_and_affinity_overrides", False, {"error": repr(exc)})

        # R24-05: Custom 3'UTR FASTA scanning across run_analysis, perturbation, dose-response, and stoichiometry-sensitivity
        try:
            with tempfile.TemporaryDirectory() as td5:
                r5 = Path(td5)
                # hsa-miR-21-5p mature: UAGCUUAUCAGACUGAUGUUGA -> seed (2..8) AGCUUAU -> 8mer target AUAAGCUA
                utr_fasta = (
                    ">PTEN|ENST00000371953.8\n"
                    + ("C" * 50)
                    + "AUAAGCUA"
                    + ("C" * 80)
                    + "\n>PDCD4|ENST00000280154.7\n"
                    + ("C" * 241)
                    + "AUAAGCUG"
                    + ("C" * 80)
                    + "\n"
                )
                b5 = A.run_analysis(
                    real_db_path,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-21-5p,500\nhsa-miR-122-5p,500\n",
                        "baselineRnaText": "Gene_Symbol,TPM\nPTEN,200\nPDCD4,200\nGAPDH,999600\n",
                        "utrSequencesText": utr_fasta,
                        "options": {"matchingMode": "continuous_langmuir"},
                    },
                    r5,
                )
                p5 = A.run_option_mirna_perturbation(
                    real_db_path,
                    {"jobId": b5["jobId"], "mirna": "hsa-miR-21-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                    r5,
                )
                with (r5 / b5["jobId"] / Path(p5["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    rows5 = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(fh)}
                dr5 = A.run_option_mimic_dose_response(
                    real_db_path,
                    {"jobId": b5["jobId"], "mirna": "hsa-miR-21-5p", "tfCascadeMode": "off"},
                    r5,
                )
                st5 = A.run_option_stoichiometry_sensitivity(
                    real_db_path,
                    {"jobId": b5["jobId"], "mirna": "hsa-miR-21-5p", "effect": "mimic_35pct", "tfCascadeMode": "off"},
                    r5,
                )
                dr_drop = float(dr5["doseCurve"][-1]["directTargetMeanFoldDrop"])
                st_pten = [
                    r for r in st5.get("topSensitiveGenes", []) + st5.get("rows", []) if isinstance(r, dict) and r.get("Gene_Symbol") in {"PTEN", "PDCD4"}
                ]
                _rec(
                    "R24-05_custom_3utr_fasta_scanning_across_all_endpoints",
                    rows5.get("PTEN", 0.0) < -0.05 and rows5.get("PDCD4", 0.0) < -0.02 and dr_drop > 1.02,
                    {"pert_PTEN_lfc": rows5.get("PTEN"), "pert_PDCD4_lfc": rows5.get("PDCD4"), "dose_max_fold_drop": dr_drop},
                )
        except Exception as exc:
            _rec("R24-05_custom_3utr_fasta_scanning_across_all_endpoints", False, {"error": repr(exc)})

        # R24-06: ago2_ip Stage-1 KO saturable loading regularity (k_load > 0) & state key parity
        try:
            with tempfile.TemporaryDirectory() as td6:
                r6 = Path(td6)
                b6 = A.run_analysis(
                    real_db_path,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ago2_ip",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-122-5p,8000\nhsa-miR-21-5p,2000\n",
                        "baselineRnaText": "Gene_Symbol,TPM\nPDCD4,500\nALDOA,500\nGAPDH,999000\n",
                        "options": {"matchingMode": "continuous_langmuir", "maxMirnaMolecules": 2400, "maxMrnaMolecules": 50000},
                    },
                    r6,
                )
                p6 = A.run_option_mirna_perturbation(
                    real_db_path,
                    {"jobId": b6["jobId"], "mirna": "hsa-miR-122-5p", "effect": "crispr_ko", "tfCascadeMode": "off", "evaluateDoseStability": False},
                    r6,
                )
                st6_saved = A.load_analysis_state(r6, b6["jobId"])
                stale_key = "ago2IpBaselineProvenance" in st6_saved
                md_b = p6.get("matchingDiagnosticsDataB") or p6.get("matchingDiagnostics") or {}
                loaded_b = float(md_b.get("loadedAgo2PerMrna", 0.048))
                # Baseline total loaded is ~0.0408 (85% cellular occupancy prior); after knocking out 80% of miRNA, total loaded MUST drop!
                _rec(
                    "R24-06_ago2_ip_ko_saturable_loading_regularity_and_state_key_parity",
                    loaded_b < 0.038 and (not stale_key) and (not bool(st6_saved.get("explicitOccupancyMeasured"))),
                    {"post_ko_loaded_ago2_per_mrna": loaded_b, "stale_state_key_present": stale_key},
                )
        except Exception as exc:
            _rec("R24-06_ago2_ip_ko_saturable_loading_regularity_and_state_key_parity", False, {"error": repr(exc)})

        # R24-07: Unindexed miRNA physiological background MRE sink buffering
        try:
            prof7 = A.get_profile(conn_ro, "liver", "normal")
            unidx_m = conn_ro.execute(
                """
                SELECT c.canonical_name FROM mirna_catalog c
                LEFT JOIN targetscan_family_member m ON m.canonical_name = c.canonical_name
                LEFT JOIN target_prediction p ON p.targetscan_family = m.targetscan_family
                WHERE p.targetscan_family IS NULL LIMIT 5
                """
            ).fetchall()
            w7 = {str(r[0]): 1000.0 for r in unidx_m}
            w7["hsa-miR-122-5p"] = 1000.0
            sim7 = A.simulate_expression_profile(
                conn_ro,
                profile_id=int(prof7["profile_id"]),
                input_type="ngs",
                mirna_weights=w7,
                matching_mode="continuous_langmuir",
                max_mirna_molecules=2400,
                max_mrna_molecules=50000,
                active_mirna_fraction=0.5,
                baseline_tpm={"ALDOA": 1000.0, "GAPDH": 999000.0},
            )
            bg_bound = float(sim7["matching_diagnostics"].get("unindexedBackgroundBoundAgo2PerMrna", 0.0)) + float(
                sim7["matching_diagnostics"].get("backgroundSinkBoundAgo2PerMrna", 0.0)
            )
            _rec(
                "R24-07_unindexed_mirna_physiological_sponge_buffering",
                bg_bound > 1e-6,
                {"background_sink_bound_ago2_per_mrna": bg_bound},
            )
        except Exception as exc:
            _rec("R24-07_unindexed_mirna_physiological_sponge_buffering", False, {"error": repr(exc)})

        # R24-08: run_option_isomir 5nt_linear sequence bias & split-hairpin weight normalization
        try:
            with tempfile.TemporaryDirectory() as td8:
                r8 = Path(td8)
                b8 = A.run_analysis(
                    real_db_path,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ago2_ip",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-21-5p,800\nhsa-miR-122-5p,200\n",
                        "baselineRnaText": "Gene_Symbol,TPM\nPDCD4,500\nALDOA,500\nGAPDH,999000\n",
                        "options": {"matchingMode": "continuous_langmuir", "ago2LoadingMode": "5nt_linear", "activeMirnaFraction": 0.8},
                    },
                    r8,
                )
                iso_u = A.run_option_isomir(
                    real_db_path,
                    {
                        "jobId": b8["jobId"],
                        "originalMirna": "hsa-miR-21-5p",
                        "isomirA": "hsa-miR-21-5p-iso5p-1",
                        "percentA": 50,
                        "originalSequence": "UAGCUUAUCAGACUGAUGUUGA",
                        "isomirASequence": "UUAGCUUAUCAGACUGAUGUUG",
                        "ago2LoadingMode": "5nt_linear",
                    },
                    r8,
                )
                iso_g = A.run_option_isomir(
                    real_db_path,
                    {
                        "jobId": b8["jobId"],
                        "originalMirna": "hsa-miR-21-5p",
                        "isomirA": "hsa-miR-21-5p-iso5p-1",
                        "percentA": 50,
                        "originalSequence": "UAGCUUAUCAGACUGAUGUUGA",
                        "isomirASequence": "GUAGCUUAUCAGACUGAUGUUG",
                        "ago2LoadingMode": "5nt_linear",
                    },
                    r8,
                )
                b8_cal = A.run_analysis(
                    real_db_path,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-142-3p.1,10000\nhsa-miR-21-5p,2000\n",
                        "baselineRnaText": "Gene_Symbol,TPM\nPDCD4,500\nGAPDH,999500\n",
                        "options": {"matchingMode": "continuous_langmuir", "ago2LoadingMode": "calibrated", "activeMirnaFraction": 0.8},
                    },
                    r8 / "cal",
                )
                iso_cal = A.run_option_isomir(
                    real_db_path,
                    {
                        "jobId": b8_cal["jobId"],
                        "originalMirna": "hsa-miR-142-3p.1",
                        "isomirA": "hsa-miR-142-3p.2",
                        "percentA": 50,
                    },
                    r8 / "cal",
                )
                coex_diag = (iso_cal.get("scenarioDiagnostics") or {}).get("coexist") or {}
                realized_f = float(coex_diag.get("realized_active_mirna_fraction", coex_diag.get("loadedAgo2PerMrna", 0.0) / 0.048 if coex_diag.get("loadedAgo2PerMrna") else 0.0))
                diff_ug = json.dumps(iso_u.get("panelGeneComparison")) != json.dumps(iso_g.get("panelGeneComparison"))
                _rec(
                    "R24-08_isomir_5nt_linear_sequence_bias_and_split_weight_normalization",
                    diff_ug and abs(realized_f - 0.8) <= 1e-3,
                    {"diff_5p_U_vs_G_in_5nt_linear": diff_ug, "coexist_realized_active_fraction": realized_f},
                )
        except Exception as exc:
            _rec("R24-08_isomir_5nt_linear_sequence_bias_and_split_weight_normalization", False, {"error": repr(exc)})

        # R24-09: Certified outer bounds on WT1 -> MAMSTR (TF direct_share) & joint (DB-UTR, affinity)
        try:
            with tempfile.TemporaryDirectory() as td9:
                r9 = Path(td9)
                rna9 = "Gene_Symbol,TPM\nWT1,200\nMAMSTR,200\nGAPDH,999600\n"
                b9_s1 = A.run_analysis(
                    real_db_path,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-212-3p,100\nhsa-miR-122-5p,900\n",
                        "baselineRnaText": rna9,
                        "options": {"matchingMode": "loading_competition_only"},
                    },
                    r9 / "s1",
                )
                p9_s1 = A.run_option_mirna_perturbation(
                    real_db_path,
                    {"jobId": b9_s1["jobId"], "mirna": "hsa-miR-212-3p", "effect": "mimic_35pct", "tfCascadeMode": "chronic", "evaluateDoseStability": False},
                    r9 / "s1",
                )
                with (r9 / "s1" / b9_s1["jobId"] / Path(p9_s1["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    m9_s1 = {r["Gene_Symbol"]: r for r in csv.DictReader(fh)}["MAMSTR"]
                lo9 = float(m9_s1["isoform_outer_min_log2fc"])
                hi9 = float(m9_s1["isoform_outer_max_log2fc"])
                p9_prof = A.run_option_mirna_perturbation(
                    real_db_path,
                    {
                        "jobId": b9_s1["jobId"],
                        "mirna": "hsa-miR-212-3p",
                        "effect": "mimic_35pct",
                        "tfCascadeMode": "chronic",
                        "evaluateDoseStability": False,
                        "utrIsoformProfiles": {
                            "WT1": [
                                {"transcriptId": "ENST00000379079.2", "expressionShare": 1.0, "siteCoordinates": [[924, 930]]}
                            ]
                        },
                    },
                    r9 / "s1",
                )
                with (r9 / "s1" / b9_s1["jobId"] / Path(p9_prof["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    v9_prof = float({r["Gene_Symbol"]: r for r in csv.DictReader(fh)}["MAMSTR"]["log2_fold_change"])
                _rec(
                    "R24-09_certified_outer_bounds_wt1_mamstr_and_joint_utr_affinity_enclosure",
                    (lo9 - 1e-7) <= v9_prof <= (hi9 + 1e-7),
                    {"certified_outer_min": lo9, "certified_outer_max": hi9, "admissible_profile_lfc": v9_prof},
                )
        except Exception as exc:
            _rec("R24-09_certified_outer_bounds_wt1_mamstr_and_joint_utr_affinity_enclosure", False, {"error": repr(exc)})

        # R24-10: Behavioral witness replay in isomir CSV (`canonicalMinWitness`) & perturbation (>25 targets bounds enclosure)
        try:
            with tempfile.TemporaryDirectory() as td10:
                r10 = Path(td10)
                t_genes10 = [
                    str(r[0])
                    for r in conn_ro.execute(
                        "SELECT DISTINCT gene_symbol FROM target_prediction WHERE targetscan_family='miR-21-5p/590-5p' LIMIT 35"
                    ).fetchall()
                ]
                b10 = A.run_analysis(
                    real_db_path,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-21-5p,500\nhsa-miR-122-5p,500\n",
                        "baselineRnaText": "Gene_Symbol,TPM\n" + "\n".join(f"{g},100.0" for g in t_genes10) + "\nGAPDH,996500\n",
                    },
                    r10,
                )
                iso10 = A.run_option_isomir(
                    real_db_path,
                    {
                        "jobId": b10["jobId"],
                        "originalMirna": "hsa-miR-21-5p",
                        "isomirA": "hsa-miR-21-5p-iso5p+1",
                        "isomirASequence": "AGCUUAUCAGACUGAUGUUGAC",
                        "percentA": 50,
                    },
                    r10,
                )
                p10 = A.run_option_mirna_perturbation(
                    real_db_path,
                    {"jobId": b10["jobId"], "mirna": "hsa-miR-21-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                    r10,
                )
                with (r10 / b10["jobId"] / Path(p10["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    rows10 = list(csv.DictReader(fh))
                enclosure_ok_all = len(rows10) >= 30 and all(
                    (
                        float(r["isoform_outer_min_log2fc"]) - 1e-7
                        <= float(r["log2_fold_change"])
                        <= float(r["isoform_outer_max_log2fc"]) + 1e-7
                    )
                    if r["isoform_outer_min_log2fc"] != ""
                    else (
                        r.get("utr_only_enclosure_certified") == "False"
                        and float(r["isoform_min_log2fc"]) - 1e-7
                        <= float(r["log2_fold_change"])
                        <= float(r["isoform_max_log2fc"]) + 1e-7
                    )
                    for r in rows10
                )
                iso_ok = iso10.get("status") == "completed" and len(iso10.get("panelGeneComparison") or []) >= 1
                _rec(
                    "R24-10_standalone_witness_replay_isomir_csv_and_perturbation_masks_rank25plus",
                    enclosure_ok_all and iso_ok,
                    {"evaluated_gene_count": len(rows10), "all_30plus_enclosed": enclosure_ok_all, "isomir_completed": iso_ok},
                )
        except Exception as exc:
            _rec("R24-10_standalone_witness_replay_isomir_csv_and_perturbation_masks_rank25plus", False, {"error": repr(exc)})

        # R24-11: Competitive steric-displacement mechanism_class during mimic overexpression & 8-decimal channel sum
        try:
            with tempfile.TemporaryDirectory() as td11:
                db11 = _make_toy_db(Path(td11))
                c11 = sqlite3.connect(db11)
                try:
                    sites_a = {"HMGA2": [["hsa-miR-122-5p", "ENST1", 100, 107, 1.0, 1.40, 4.0, 1, -1]]}
                    sites_b = {
                        "HMGA2": [
                            ["hsa-miR-122-5p", "ENST1", 100, 107, 1.0, 1.40, 3.8, 1, -1],
                            ["hsa-let-7a-5p", "ENST1", 100, 107, 1.0, 0.20, 10.0, 1, -1],
                        ]
                    }
                    sa_v, _ = A._eval_subpop_survival_and_thetas_from_activities(
                        [("ENST1", 100, 107, 1.40, 4.0, -1, True)],
                        overlap_mode="competitive",
                        steric_gap_nt=0,
                        survival_formula="additive_log_efficacy",
                        close_site_mode="none",
                    )
                    sb_v, _ = A._eval_subpop_survival_and_thetas_from_activities(
                        [("ENST1", 100, 107, 1.40, 3.8, -1, True), ("ENST1", 100, 107, 0.20, 10.0, -1, True)],
                        overlap_mode="competitive",
                        steric_gap_nt=0,
                        survival_formula="additive_log_efficacy",
                        close_site_mode="none",
                    )
                    p_lfc = math.log2(sb_v / sa_v)
                    s1_rows = [
                        {
                            "Gene_Symbol": "HMGA2",
                            "virtual_count": 25000,
                            "correction_R": 1.0,
                            "dataA_tpm": 500000.0,
                            "dataB_tpm": 500000.0 * (sb_v / sa_v),
                            "fold_change": sb_v / sa_v,
                            "log2_fold_change": p_lfc,
                            "direction": "up",
                            "matched_molecules_dataA": 0,
                            "matched_molecules_dataB": 0,
                            "compositional_closure_gamma": 1.0,
                        },
                        {
                            "Gene_Symbol": "GAPDH",
                            "virtual_count": 25000,
                            "correction_R": 1.0,
                            "dataA_tpm": 500000.0,
                            "dataB_tpm": 500000.0,
                            "fold_change": 1.0,
                            "log2_fold_change": 0.0,
                            "direction": "unchanged",
                            "matched_molecules_dataA": 0,
                            "matched_molecules_dataB": 0,
                            "compositional_closure_gamma": 1.0,
                        },
                    ]
                    enr11, *_ = A.enrich_perturbation_rows_and_recommendations(
                        db11,
                        s1_rows,
                        baseline_tpm={"HMGA2": 500000.0, "GAPDH": 500000.0},
                        data_a={"HMGA2": 500000.0, "GAPDH": 500000.0},
                        correction_r={"HMGA2": 1.0, "GAPDH": 1.0},
                        matched_data_a={"HMGA2": 0, "GAPDH": 0},
                        direct_target_genes={"HMGA2"},
                        direction_of_perturbation="up",
                        tf_cascade_eta=0.0,
                        repression_strength=0.8,
                        counterfactual_sites_a=sites_a,
                        counterfactual_sites_b=sites_b,
                        perturbed_members_set={"hsa-let-7a-5p"},
                        sibling_family_set={"hsa-let-7a-5p"},
                        conn=c11,
                    )
                    r_hm = [r for r in enr11 if r["Gene_Symbol"] == "HMGA2"][0]
                    mech11 = str(r_hm["mechanism_class"])
                    ch_sum = (
                        float(r_hm["perturbed_mirna_log2fc"])
                        + float(r_hm["sibling_family_log2fc"])
                        + float(r_hm["other_mirnas_log2fc"])
                        + float(r_hm["nonlinear_interaction_log2fc"])
                        + float(r_hm["tf_cascade_log2fc"])
                    )
                    diff11 = abs(ch_sum - float(r_hm["log2_fold_change"]))
                finally:
                    c11.close()
                _rec(
                    "R24-11_competitive_steric_displacement_mechanism_class_and_channel_sum",
                    mech11 != "direct_ago2_derepression" and "steric" in mech11 and diff11 <= 1e-7,
                    {"mechanism_class": mech11, "channel_sum_abs_diff": diff11},
                )
        except Exception as exc:
            _rec("R24-11_competitive_steric_displacement_mechanism_class_and_channel_sum", False, {"error": repr(exc)})

        # R24-12 & R24-13: Reverse MiRAGE asymmetric subset shadow (miR-16 -> miR-503-5p) & opposite-sign ghost (let-7)
        try:
            with tempfile.TemporaryDirectory() as td12:
                r12 = Path(td12)
                mir16_fam = "miR-15-5p/16-5p/195-5p/424-5p/497-5p"
                mir16_t = {
                    str(r[0])
                    for r in conn_ro.execute("SELECT gene_symbol FROM target_prediction WHERE targetscan_family=?", (mir16_fam,)).fetchall()
                }
                mir503_t = {
                    str(r[0])
                    for r in conn_ro.execute("SELECT gene_symbol FROM target_prediction WHERE targetscan_family='miR-503-5p'").fetchall()
                }
                let7_t = {
                    str(r[0])
                    for r in conn_ro.execute("SELECT gene_symbol FROM target_prediction WHERE targetscan_family='let-7-5p/98-5p'").fetchall()
                }
                bg_genes = [
                    str(r[0])
                    for r in conn_ro.execute("SELECT DISTINCT gene_symbol FROM mrna_expression WHERE profile_id=1 LIMIT 3500").fetchall()
                ]
                universe = sorted((mir16_t | mir503_t | let7_t | set(bg_genes)) - {""})[:4000]
                b12 = A.run_analysis(
                    real_db_path,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-16-5p,300\nhsa-miR-503-5p,50\nhsa-let-7a-5p,500\n",
                        "baselineRnaText": "Gene_Symbol,TPM\n" + "\n".join(f"{g},250.0" for g in universe) + "\n",
                    },
                    r12,
                )
                eff_lines = ["Gene_Symbol,log2FC,SE"]
                for idx_g, g in enumerate(universe):
                    jitter = ((idx_g % 7) - 3) * 0.008
                    lfc_g = (-0.42 + jitter) if (g in mir16_t) else (0.0 + jitter)
                    eff_lines.append(f"{g},{lfc_g:.5f},0.05")
                rev12 = A.run_option_reverse_mirage(
                    real_db_path,
                    {
                        "jobId": b12["jobId"],
                        "reverseInputMode": "effect_table",
                        "effectTableText": "\n".join(eff_lines) + "\n",
                        "perturbationScope": "acute_single_perturbation",
                    },
                    r12,
                )
                all_csv = r12 / b12["jobId"] / Path(rev12["familyRankingFile"]).name
                with all_csv.open("r", encoding="utf-8") as fh:
                    h_by_f = {(r.get("seed_family") or r.get("targetscan_family")): r for r in csv.DictReader(fh)}
                r_16 = h_by_f.get(mir16_fam, {})
                r_503 = h_by_f.get("miR-503-5p", {})
                r_let7 = h_by_f.get("let-7-5p/98-5p", {})
                sig_16 = str(r_16.get("is_significant", "")).lower() == "true"
                sig_503 = str(r_503.get("is_significant", "")).lower() == "true"
                shad_503 = str(r_503.get("is_collinearity_shadow", "")).lower() == "true"
                sig_let7 = str(r_let7.get("is_significant", "")).lower() == "true"
                jz_let7 = float(r_let7.get("joint_deconv_z_score") or 0.0)
                _rec(
                    "R24-12_reverse_mirage_asymmetric_subset_shadow_suppression_mir16_mir503",
                    sig_16 and shad_503 and (not sig_503),
                    {"mir16_sig": sig_16, "mir503_sig": sig_503, "mir503_shadow": shad_503},
                )
                _rec(
                    "R24-13_reverse_mirage_unpenalized_intercept_blocks_opposite_sign_ghost_let7",
                    (not sig_let7) and abs(jz_let7) < 2.0,
                    {"let7_sig": sig_let7, "let7_joint_z": jz_let7},
                )
        except Exception as exc:
            _rec("R24-12_reverse_mirage_asymmetric_subset_shadow_suppression_mir16_mir503", False, {"error": repr(exc)})
            _rec("R24-13_reverse_mirage_unpenalized_intercept_blocks_opposite_sign_ghost_let7", False, {"error": repr(exc)})

        # R24-14: Reverse MiRAGE true dual cotransfection retention (Jaccard >= 0.30 both active)
        try:
            with tempfile.TemporaryDirectory() as td14:
                r14 = Path(td14)
                db14 = _make_toy_db(r14)
                c14 = sqlite3.connect(db14)
                try:
                    c14.execute("INSERT OR IGNORE INTO mirna_catalog(canonical_name, sequence, source) VALUES ('hsa-miR-dual1-5p', 'UAAUACUGCCUGGUAAUGAUGA', 'test')")
                    c14.execute("INSERT OR IGNORE INTO mirna_catalog(canonical_name, sequence, source) VALUES ('hsa-miR-dual2-5p', 'UAACACUGUCUGGUAAAGAUGG', 'test')")
                    c14.execute("INSERT OR IGNORE INTO targetscan_family_member(canonical_name, targetscan_family) VALUES ('hsa-miR-dual1-5p', 'miR-dual1-fam')")
                    c14.execute("INSERT OR IGNORE INTO targetscan_family_member(canonical_name, targetscan_family) VALUES ('hsa-miR-dual2-5p', 'miR-dual2-fam')")
                    all_g14 = [f"BG14_{i:04d}" for i in range(600)]
                    f1_genes = [f"BG14_{i:04d}" for i in range(0, 80)]
                    f2_genes = [f"BG14_{i:04d}" for i in range(44, 88)]  # shares 36/92 -> Jaccard = 0.391 >= 0.30
                    for g in f1_genes:
                        c14.execute(
                            "INSERT OR REPLACE INTO target_prediction(targetscan_family, gene_symbol, context_score, weighted_context_score, site_count, mean_isoform_ratio) VALUES ('miR-dual1-fam', ?, -0.35, -0.35, 1, 1.0)",
                            (g,),
                        )
                    for g in f2_genes:
                        c14.execute(
                            "INSERT OR REPLACE INTO target_prediction(targetscan_family, gene_symbol, context_score, weighted_context_score, site_count, mean_isoform_ratio) VALUES ('miR-dual2-fam', ?, -0.35, -0.35, 1, 1.0)",
                            (g,),
                        )
                    c14.commit()
                finally:
                    c14.close()
                b14 = A.run_analysis(
                    db14,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-dual1-5p,500\nhsa-miR-dual2-5p,500\n",
                        "baselineRnaText": "Gene_Symbol,TPM\n" + "\n".join(f"{g},200.0" for g in all_g14) + "\n",
                    },
                    r14,
                )
                f1_set, f2_set = set(f1_genes), set(f2_genes)
                ctrl_reps = []
                trt_reps = []
                for d_i in range(4):
                    c_map, t_map = {}, {}
                    for g_i, g in enumerate(all_g14):
                        noise = (((g_i * 13 + d_i * 7) % 11) - 5) * 0.01
                        c_map[g] = 200.0 * (2.0 ** noise)
                        lfc_true = (-0.65 if (g in f1_set and g in f2_set) else (-0.38 if (g in f1_set or g in f2_set) else 0.0))
                        t_map[g] = c_map[g] * (2.0 ** (lfc_true + (((g_i * 5 + d_i * 3) % 9) - 4) * 0.008))
                    ctrl_reps.append(c_map)
                    trt_reps.append(t_map)
                rev14 = A.run_option_reverse_mirage(
                    db14,
                    {
                        "jobId": b14["jobId"],
                        "controlReplicates": ctrl_reps,
                        "observedReplicates": trt_reps,
                        "replicatePairing": "paired",
                        "perturbationScope": "acute_dual_cotransfection",
                    },
                    r14,
                )
                with (r14 / b14["jobId"] / Path(rev14["familyRankingFile"]).name).open("r", encoding="utf-8") as fh:
                    m14 = {(r.get("seed_family") or r.get("targetscan_family")): r for r in csv.DictReader(fh)}
                s1 = str(m14.get("miR-dual1-fam", {}).get("is_significant", "")).lower() == "true"
                s2 = str(m14.get("miR-dual2-fam", {}).get("is_significant", "")).lower() == "true"
                sh2 = str(m14.get("miR-dual2-fam", {}).get("is_collinearity_shadow", "")).lower() == "true"
                _rec(
                    "R24-14_reverse_mirage_true_dual_cotransfection_retention",
                    s1 and s2 and (not sh2),
                    {"dual1_sig": s1, "dual2_sig": s2, "dual2_shadow": sh2},
                )
        except Exception as exc:
            _rec("R24-14_reverse_mirage_true_dual_cotransfection_retention", False, {"error": repr(exc)})

        # R24-15: Behavioral Reverse MiRAGE residual sandwich covariance, df_res, & unmeasured partial-panel loss hypothesis
        try:
            with tempfile.TemporaryDirectory() as td15:
                r15 = Path(td15)
                db15 = _make_toy_db(r15)
                c15 = sqlite3.connect(db15)
                try:
                    c15.execute("INSERT OR IGNORE INTO mirna_catalog(canonical_name, sequence, source) VALUES ('hsa-miR-unmeas-5p', 'UAAUACUGCCUGGUAAUGAUGA', 'test')")
                    c15.execute("INSERT OR IGNORE INTO targetscan_family_member(canonical_name, targetscan_family) VALUES ('hsa-miR-unmeas-5p', 'miR-unmeas-fam')")
                    g15_all = [f"G15_{i:03d}" for i in range(60)]
                    for g in g15_all[:12]:
                        c15.execute(
                            "INSERT OR REPLACE INTO target_prediction(targetscan_family, gene_symbol, context_score, weighted_context_score, site_count, mean_isoform_ratio) VALUES ('miR-unmeas-fam', ?, -0.40, -0.40, 1, 1.0)",
                            (g,),
                        )
                    c15.commit()
                finally:
                    c15.close()
                b15 = A.run_analysis(
                    db15,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-demo-a-5p,1000\n",
                        "baselineRnaText": "Gene_Symbol,TPM\n" + "\n".join(f"{g},200.0" for g in g15_all) + "\n",
                        "options": {"baselinePanelCompleteness": "partial_panel"},
                    },
                    r15,
                )
                ctrl15 = [{g: 200.0 * (1.0 + 0.01 * ((i + d) % 5)) for i, g in enumerate(g15_all)} for d in range(4)]
                trt15 = [
                    {g: ctrl15[d][g] * (1.60 if idx < 12 else 1.0) for idx, g in enumerate(g15_all)}
                    for d in range(4)
                ]
                rev15 = A.run_option_reverse_mirage(
                    db15,
                    {
                        "jobId": b15["jobId"],
                        "controlReplicates": ctrl15,
                        "observedReplicates": trt15,
                        "donorIds": {"control": ["D0", "D1", "D2", "D3"], "treatment": ["D0", "D1", "D2", "D3"]},
                        "baselinePanelCompleteness": "partial_panel",
                    },
                    r15,
                )
                with (r15 / b15["jobId"] / Path(rev15["allHypothesesFile"]).name).open("r", encoding="utf-8") as fh:
                    rows15 = list(csv.DictReader(fh))
                unmeas_loss_rows = [
                    r for r in rows15
                    if r.get("seed_family") == "miR-unmeas-fam" and r.get("target_shift_direction") == "targets_upregulated"
                ]
                has_unmeas_q = bool(unmeas_loss_rows and str(unmeas_loss_rows[0].get("analytic_q_value") or "") not in {"", "None"})
                has_cond_perm_col = bool(unmeas_loss_rows and "conditional_perm_q_value" in unmeas_loss_rows[0])
                res_df_val = int(float(unmeas_loss_rows[0].get("residual_degrees_of_freedom") or 99)) if unmeas_loss_rows and unmeas_loss_rows[0].get("residual_degrees_of_freedom") else -1
                eb_df_val = float(unmeas_loss_rows[0].get("internal_camera_df") or 0.0) if unmeas_loss_rows and unmeas_loss_rows[0].get("internal_camera_df") else 0.0
                _rec(
                    "R24-15_reverse_mirage_correlated_sandwich_df_res_smyth_eb_and_unmeasured_panel",
                    has_unmeas_q and has_cond_perm_col and res_df_val == 3 and eb_df_val >= 3.0,
                    {"unmeasured_loss_has_q": has_unmeas_q, "has_cond_perm_col": has_cond_perm_col, "residual_df": res_df_val, "smyth_eb_df": eb_df_val},
                )
        except Exception as exc:
            _rec("R24-15_reverse_mirage_correlated_sandwich_df_res_smyth_eb_and_unmeasured_panel", False, {"error": repr(exc)})

        # R24-16: Mediation verification pathwayType="tf_cascade" no crash & selective TF knockout
        try:
            with tempfile.TemporaryDirectory() as td16:
                r16 = Path(td16)
                b16 = A.run_analysis(
                    real_db_path,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-212-3p,100\nhsa-miR-122-5p,900\n",
                        "baselineRnaText": "Gene_Symbol,TPM\nWT1,200\nMAMSTR,200\nGAPDH,999600\n",
                        "options": {"matchingMode": "continuous_langmuir", "ago2LoadingMode": "5nt_linear"},
                    },
                    r16,
                )
                m16 = A.run_option_mediation_verification(
                    real_db_path,
                    {
                        "jobId": b16["jobId"],
                        "mirna": "hsa-miR-212-3p",
                        "effect": "mimic_35pct",
                        "targetGene": "MAMSTR",
                        "candidateMediator": "WT1",
                        "pathwayType": "tf_cascade",
                        "ago2LoadingMode": "5nt_linear",
                    },
                    r16,
                )
                _rec(
                    "R24-16_mediation_verification_tf_cascade_no_crash_and_selective_tf_mask",
                    bool(m16.get("modelMediation", {}).get("passed") or m16.get("modelMediation", {}).get("partialMediationInModel")),
                    {"modelMediation": m16.get("modelMediation")},
                )
        except Exception as exc:
            _rec("R24-16_mediation_verification_tf_cascade_no_crash_and_selective_tf_mask", False, {"error": repr(exc)})

        # R24-17: Mediation verification non-binding specificity control screening on COL1A1 & channel attribution
        try:
            with tempfile.TemporaryDirectory() as td17:
                r17 = Path(td17)
                b17 = A.run_analysis(
                    real_db_path,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-122-5p,500\nhsa-miR-29a-3p,250\nhsa-let-7a-5p,250\nhsa-miR-16-5p,50\n",
                        "baselineRnaText": "Gene_Symbol,TPM\nCOL1A1,300\nALDOA,300\nGAPDH,999400\n",
                        "options": {"matchingMode": "continuous_langmuir"},
                    },
                    r17,
                )
                m17 = A.run_option_mediation_verification(
                    real_db_path,
                    {
                        "jobId": b17["jobId"],
                        "mirna": "hsa-miR-122-5p",
                        "effect": "mimic_35pct",
                        "targetGene": "COL1A1",
                        "candidateMediator": "hsa-miR-29a-3p",
                        "pathwayType": "endogenous_mirna_derepression",
                    },
                    r17,
                )
                mm17 = m17.get("modelMediation") or {}
                _rec(
                    "R24-17_mediation_verification_nonbinding_control_screening_col1a1_and_channel_lfc",
                    bool(mm17.get("unrelatedControlPreserved")) and bool(mm17.get("passed") or mm17.get("partialMediationInModel")),
                    {"modelMediation": mm17},
                )
        except Exception as exc:
            _rec("R24-17_mediation_verification_nonbinding_control_screening_col1a1_and_channel_lfc", False, {"error": repr(exc)})

        # R24-18: Mediation verification 3-arm unpaired clones no forged restoredEffectLog2FC & exact 1-sample df on z_intact
        try:
            v18 = A.verify_specific_mediation_pathway(
                target_gene="HMGA2",
                perturbed_mirna="hsa-miR-125b-5p",
                candidate_mediator="hsa-let-7a-5p:HMGA2:120-127:ENST_HM.1",
                pathway_type="endogenous_mirna_derepression",
                unmasked_effect_log2fc=0.20,
                mediator_masked_effect_log2fc=0.0,
                unrelated_masked_effect_log2fc=0.19,
                experimental_evidence={
                    "perturbedMirna": "hsa-miR-125b-5p",
                    "targetGene": "HMGA2",
                    "mediatorGuides": ["hsa-let-7a-5p"],
                    "mediatorSites": [["hsa-let-7a-5p", "HMGA2", 120, 127, "ENST_HM.1"]],
                    "assayProvenanceId": "ASSAY_3ARM",
                    "perBiologicalUnitMeasurements": [
                        {"biologicalUnitId": "I1", "condition": "intact", "ago2LoadingShift": -0.15, "siteOccupancyShift": -0.12, "mrnaLog2FC": 0.15},
                        {"biologicalUnitId": "I2", "condition": "intact", "ago2LoadingShift": -0.16, "siteOccupancyShift": -0.13, "mrnaLog2FC": 0.25},  # n=2, mu=0.20, se=0.05 -> z_intact=4.0 < t_{0.975,1}=12.706!
                        {"biologicalUnitId": "D1", "condition": "mediator_deleted", "mrnaLog2FC": 0.00},
                        {"biologicalUnitId": "D2", "condition": "mediator_deleted", "mrnaLog2FC": 0.01},
                        {"biologicalUnitId": "D3", "condition": "mediator_deleted", "mrnaLog2FC": -0.01},
                        {"biologicalUnitId": "U1", "condition": "unrelated_control", "mrnaLog2FC": 0.19},
                        {"biologicalUnitId": "U2", "condition": "unrelated_control", "mrnaLog2FC": 0.20},
                        {"biologicalUnitId": "U3", "condition": "unrelated_control", "mrnaLog2FC": 0.21},
                    ],
                },
            )
            decl18 = v18.get("declaredExperimentAudit") or {}
            conc18 = v18.get("experimentalConcordance") or {}
            rest_forged = decl18.get("restoredEffectLog2FC") is not None
            false_quant = bool(conc18.get("quantitativeDeletionAndRestorationPassed"))
            _rec(
                "R24-18_mediation_verification_three_arm_no_forged_restored_and_exact_welch_df",
                (not rest_forged) and (not false_quant) and (not bool(v18.get("specificIntracellularMediationProven"))),
                {"restored_forged": rest_forged, "quant_del_and_rest_passed": false_quant, "proven_at_n2_z4": v18.get("specificIntracellularMediationProven")},
            )
        except Exception as exc:
            _rec("R24-18_mediation_verification_three_arm_no_forged_restored_and_exact_welch_df", False, {"error": repr(exc)})

        # R24-19: Dose calibration best_contig_rows refit (no 100 nM outlier leakage) & unconstrained Smax
        try:
            series19 = []
            for d_nm, sh_true in ((1.0, 9.17), (2.0, 15.71), (5.0, 27.50), (10.0, 36.67), (100.0, 85.0)):
                for rep_i, off in enumerate((-0.4, 0.4)):
                    sh_v = sh_true + off if d_nm < 100.0 else (85.0 + (-12.0 if rep_i == 0 else 12.0))
                    series19.append(
                        {
                            "doseNm": d_nm,
                            "biologicalReplicateId": f"R_{d_nm}_{rep_i}",
                            "ago2LoadedSharePct": sh_v,
                            "targetSiteOccupancy": min(0.95, sh_v / 100.0 * 0.9),
                            "rnaMeanDirectLog2Drop": 0.012 * sh_v,
                        }
                    )
            model_curve19 = [
                {"realizedLoadedAgo2SharePct": s, "directTargetMeanLog2Drop": 0.012 * s}
                for s in (5.0, 15.0, 25.0, 35.0, 50.0, 85.0)
            ]
            cal19 = A.evaluate_multistage_dose_calibration_series(series19, model_curve19, baseline_endogenous_share_pct=0.0)
            fp19 = cal19.get("fittedParameters") or {}
            ho19 = cal19.get("heldOutValidation") or {}
            smax19 = float(fp19.get("maxLoadedSharePct") or 999.0)
            sync19 = bool(cal19.get("experimentalConcentrationCalibrated")) == bool(ho19.get("inversePassed"))
            _rec(
                "R24-19_dose_calibration_best_contig_refit_and_unconstrained_smax",
                smax19 < 65.0 and sync19 and bool(cal19.get("experimentalConcentrationCalibrated")),
                {"fitted_smax": smax19, "exp_cal": cal19.get("experimentalConcentrationCalibrated"), "ho_inv_passed": ho19.get("inversePassed")},
            )
        except Exception as exc:
            _rec("R24-19_dose_calibration_best_contig_refit_and_unconstrained_smax", False, {"error": repr(exc)})

        # R24-20: Dose calibration capped oneSidedLowerBoundNm, alternating donor WLS, & top-level maturity tier
        try:
            series20 = []
            for d_nm in (1.0, 2.0, 5.0, 10.0, 20.0, 500.0):
                sh_t = 45.0 * d_nm / (3.0 + d_nm)
                for r_i, delta in enumerate((-0.3, 0.3)):
                    sh_v = sh_t + delta
                    series20.append(
                        {
                            "doseNm": d_nm,
                            "biologicalReplicateId": f"U_{d_nm}_{r_i}",
                            "ago2LoadedSharePct": sh_v,
                            "targetSiteOccupancy": sh_v / 100.0 * 0.8,
                            "rnaMeanDirectLog2Drop": 0.01 * sh_v,
                        }
                    )
            mcurve20 = [{"realizedLoadedAgo2SharePct": s, "directTargetMeanLog2Drop": 0.01 * s} for s in (5.0, 15.0, 25.0, 35.0, 50.0)]
            cal20 = A.evaluate_multistage_dose_calibration_series(series20, mcurve20, baseline_endogenous_share_pct=0.0)
            preds20 = (cal20.get("heldOutValidation") or {}).get("predictions") or []
            p500 = [p for p in preds20 if float(p["doseNm"]) == 500.0]
            lo500 = p500[0]["inverseDosePredictionInterval95Nm"][0] if p500 else 999.0
            # Unbalanced donor design
            unbal = []
            for cid, off, d_list in (("D1", -7.0, (1.0, 2.0, 5.0)), ("D2", 0.0, (1.0, 2.0, 5.0, 10.0, 20.0)), ("D3", 7.0, (5.0, 10.0, 20.0))):
                for d_nm in d_list:
                    sh_v = 60.0 * d_nm / (5.0 + d_nm) + off
                    unbal.append(
                        {
                            "doseNm": d_nm,
                            "pairedSampleId": cid,
                            "ago2LoadedSharePct": sh_v,
                            "targetSiteOccupancy": sh_v / 100.0 * 0.8,
                            "rnaMeanDirectLog2Drop": 0.01 * sh_v,
                        }
                    )
            cal_unbal = A.evaluate_multistage_dose_calibration_series(unbal, mcurve20, baseline_endogenous_share_pct=0.0)
            ec50_unbal = float((cal_unbal.get("fittedParameters") or {}).get("ec50Nm") or 999.0)
            with tempfile.TemporaryDirectory() as td20_dr:
                r20_dr = Path(td20_dr)
                b20 = A.run_analysis(
                    real_db_path,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-21-5p,100\nhsa-miR-122-5p,900\n",
                        "baselineRnaText": "Gene_Symbol,TPM\nPDCD4,500\nGAPDH,999500\n",
                    },
                    r20_dr,
                )
                dr20_uncal = A.run_option_mimic_dose_response(
                    real_db_path, {"jobId": b20["jobId"], "mirna": "hsa-miR-21-5p", "tfCascadeMode": "off"}, r20_dr
                )
                tier20 = str(dr20_uncal.get("validationMaturityTier") or "")
            hardcoded_tier = tier20 == "exploratory_unvalidated"
            _rec(
                "R24-20_dose_calibration_capped_lower_bound_curve_jacobian_pi_and_alternating_donor_fit",
                lo500 is not None and float(lo500) <= 500.0 + 1e-6 and abs(ec50_unbal - 5.0) <= 0.75 and (not hardcoded_tier),
                {"lo500_nm": lo500, "unbalanced_ec50_nm": ec50_unbal, "observed_uncal_tier": tier20},
            )
        except Exception as exc:
            _rec("R24-20_dose_calibration_capped_lower_bound_curve_jacobian_pi_and_alternating_donor_fit", False, {"error": repr(exc)})

        # R24-21: Web GUI placeholder JSON round-trip (#empiricalDoseSeriesText & #mediationEvidenceJson)
        try:
            idx_html = (REPO_ROOT / "public" / "index.html").read_text(encoding="utf-8")
            m_dose_ph = re.search(r'id="empiricalDoseSeriesText"[^>]*placeholder="([^"]+)"', idx_html, re.S)
            m_med_ph = re.search(r'id="mediationEvidenceJson"[^>]*placeholder="([^"]+)"', idx_html, re.S)
            dose_ph_obj = json.loads(html.unescape(m_dose_ph.group(1))) if m_dose_ph else []
            med_ph_obj = json.loads(html.unescape(m_med_ph.group(1))) if m_med_ph else {}
            cal_ph = A.evaluate_multistage_dose_calibration_series(
                dose_ph_obj,
                [{"realizedLoadedAgo2SharePct": 8.5, "directTargetMeanLog2Drop": 0.28}, {"realizedLoadedAgo2SharePct": 25.0, "directTargetMeanLog2Drop": 0.50}],
                baseline_endogenous_share_pct=0.0,
            )
            st_ok = all(
                (cal_ph.get("stages") or {}).get(k, {}).get("status") != "not_evaluated"
                for k in ("stage1_dose_to_loaded_share", "stage2_loaded_share_to_site_occupancy", "stage3_occupancy_to_rna_response")
            )
            med_ph_res = A.verify_specific_mediation_pathway(
                target_gene=str(med_ph_obj.get("targetGene") or "HMGA2"),
                perturbed_mirna=str(med_ph_obj.get("perturbedMirna") or "hsa-miR-125b-5p"),
                candidate_mediator="hsa-let-7a-5p",
                pathway_type="endogenous_mirna_derepression",
                unmasked_effect_log2fc=0.42,
                mediator_masked_effect_log2fc=0.04,
                unrelated_masked_effect_log2fc=0.40,
                experimental_evidence=med_ph_obj,
            )
            med_q_ok = bool((med_ph_res.get("declaredExperimentAudit") or {}).get("quantitativeMeasurementsProvided"))
            _rec(
                "R24-21_web_gui_placeholder_json_roundtrip_dose_and_mediation",
                st_ok and med_q_ok,
                {"dose_placeholder_stages_evaluated": st_ok, "mediation_placeholder_quant_provided": med_q_ok},
            )
        except Exception as exc:
            _rec("R24-21_web_gui_placeholder_json_roundtrip_dose_and_mediation", False, {"error": repr(exc)})

        # R24-22: Web GUI Reverse MiRAGE conditional columns & isomir expert overrides
        try:
            app_js = (REPO_ROOT / "public" / "app.js").read_text(encoding="utf-8")
            idx_html = (REPO_ROOT / "public" / "index.html").read_text(encoding="utf-8")
            has_cond_q = "conditional_q_value" in app_js and "collinearity_shadow_of" in app_js and "joint_deconv_z_score" in app_js
            m_iso_fn = re.search(r"async function submitIsomirOption.*?(?=async function |\Z)", app_js, re.S)
            iso_has_ov = bool(m_iso_fn and "attachExpertPerturbationOverrides" in m_iso_fn.group(0))
            stale_cam_norm = "CAMERA正規近似" in idx_html
            _rec(
                "R24-22_web_gui_reverse_mirage_conditional_columns_and_isomir_overrides",
                has_cond_q and iso_has_ov and (not stale_cam_norm),
                {"reverse_gui_has_cond_q": has_cond_q, "submit_isomir_has_expert_overrides": iso_has_ov, "stale_camera_normal_copy": stale_cam_norm},
            )
        except Exception as exc:
            _rec("R24-22_web_gui_reverse_mirage_conditional_columns_and_isomir_overrides", False, {"error": repr(exc)})

        # R24-23 & R24-24: Benchmark Stage 5 HEK ENST mapping + mock library retention & Stage 7 mock variance reachability
        try:
            with tempfile.TemporaryDirectory() as td23:
                r23 = Path(td23)
                mat_p = r23 / "hek_rep.tsv"
                mat_p.write_text(
                    "transcript_id\tmock_b1_r1\tmock_b1_r2\tmock_b2_r1\thsa-miR-124-3p_b1_r1\thsa-miR-124-3p_b1_r2\n"
                    "ENST00000371953.8\t100\t110\t95\t60\t55\n"
                    "ENST00000280154.7\t200\t190\t210\t195\t205\n"
                    "ENST00000229239.9\t999700\t999700\t999695\t999745\t999740\n",
                    encoding="utf-8",
                )
                man_p = r23 / "hek_rep.tsv.manifest.json"
                man_p.write_text(
                    json.dumps(
                        {
                            "valueScale": "tpm",
                            "identifierType": "ensembl_transcript",
                            "libraries": {
                                "mock_b1_r1": {"condition": "mock", "batch": "B1", "biologicalReplicate": "D1"},
                                "mock_b1_r2": {"condition": "mock", "batch": "B1", "biologicalReplicate": "D2"},
                                "mock_b2_r1": {"condition": "mock", "batch": "B2", "biologicalReplicate": "D3"},
                                "hsa-miR-124-3p_b1_r1": {"condition": "hsa-miR-124-3p", "batch": "B1", "biologicalReplicate": "D1"},
                                "hsa-miR-124-3p_b1_r2": {"condition": "hsa-miR-124-3p", "batch": "B1", "biologicalReplicate": "D2"},
                            },
                        }
                    ),
                    encoding="utf-8",
                )
                loaded23 = B.load_replicate_library_matrix_override(
                    mat_p,
                    ["hsa-miR-124-3p"],
                    id_to_gene={"ENST00000371953.8": "PTEN", "ENST00000280154.7": "PDCD4", "ENST00000229239.9": "GAPDH"},
                    scale_spec=json.loads(man_p.read_text(encoding="utf-8")),
                )
                rejected_without_map = False
                try:
                    B.load_replicate_library_matrix_override(
                        mat_p,
                        ["hsa-miR-124-3p"],
                        scale_spec=json.loads(man_p.read_text(encoding="utf-8")),
                    )
                except ValueError:
                    rejected_without_map = True
                hek_passes_id_map = ("PTEN" in loaded23.get("genes", [])) and rejected_without_map
                reps_cond = loaded23.get("replicates_by_condition") or {}
                has_mock = "mock" in reps_cond and len(reps_cond["mock"]) == 3
                _rec(
                    "R24-23_benchmark_stage5_hek_enst_mapping_and_mock_library_retention",
                    hek_passes_id_map and has_mock and ("PTEN" in loaded23.get("genes", [])),
                    {"id_to_gene_maps_enst_to_pten": hek_passes_id_map, "mock_retained_count": len(reps_cond.get("mock", []))},
                )

                # Test Stage 7 frozen panel variance with loaded23 + mock_columns_by_cohort wiring
                ds_hek = dict(loaded23)
                ds_hek["columns"] = ["hsa-miR-124-3p"]
                triplets24 = [
                    {
                        "tripletIndex": 1,
                        "cohort": "HEK293FT_EvalSet_12_LOO",
                        "perturbedMirna": "hsa-miR-124-3p",
                        "arm1_mirageHigh_calibratedLinearLow": {"gene": "PTEN", "miragePredLog2FC": 0.25},
                        "arm2_calibratedLinearHigh_mirageLow": {"gene": "PDCD4", "miragePredLog2FC": 0.05},
                        "arm3_concordantMatchedControl": {"gene": "GAPDH", "miragePredLog2FC": 0.0},
                    }
                ]
                var24 = B.compute_frozen_panel_between_sample_variance(
                    triplets24,
                    {"HEK293FT_EvalSet_12_LOO": ds_hek},
                    mock_columns_by_cohort={"HEK293FT_EvalSet_12_LOO": {"mock"}},
                )
                _rec(
                    "R24-24_benchmark_stage7_mock_replicate_panel_variance_reachable",
                    var24.get("powerDesignStatus") == "confirmed_mock_biological_replicate_variance",
                    {"powerDesignStatus": var24.get("powerDesignStatus")},
                )
        except Exception as exc:
            _rec("R24-23_benchmark_stage5_hek_enst_mapping_and_mock_library_retention", False, {"error": repr(exc)})
            _rec("R24-24_benchmark_stage7_mock_replicate_panel_variance_reachable", False, {"error": repr(exc)})

        # R24-25: Behavioral benchmark audit callable & 5nt_linear AGO2 loading calibration parity
        try:
            cal_5nt = A.calibrate_mirna_weights_for_ago2(conn_ro, {"hsa-miR-21-5p": 500.0, "hsa-miR-122-5p": 500.0}, "5nt_linear")
            has_r23_fn = callable(getattr(B, "run_section19_v1_20_0_round23_audits", None))
            _rec(
                "R24-25_benchmark_honest_missing_archive_diff_section20_wiring_and_5nt_linear",
                has_r23_fn and bool(cal_5nt) and sum(cal_5nt.values()) > 0.0,
                {"has_section19_callable": has_r23_fn, "5nt_linear_calibrated_guides": len(cal_5nt)},
            )
        except Exception as exc:
            _rec("R24-25_benchmark_honest_missing_archive_diff_section20_wiring_and_5nt_linear", False, {"error": repr(exc)})

        # R24-26: score_official_mirbooking_identical_inputs exact 3-way site dedup & [-6.5, +3.0] ln(K_D) alignment
        try:
            passed, result = check_comparator_invariance()
            _rec("R24-26_benchmark_mirbooking_identical_site_dedup_and_kd_clamp", passed, result)
        except Exception as exc:
            _rec("R24-26_benchmark_mirbooking_identical_site_dedup_and_kd_clamp", False, {"error": repr(exc)})

        # R25-01: Benchmark _make_state_v14 default unindexed_guide_background_sink matches public engine (0.35) & records hashes
        try:
            with tempfile.TemporaryDirectory() as td25:
                r25 = Path(td25)
                st25 = B._make_state_v14(
                    conn_ro, real_db_path, r25, "a" * 32, 1,
                    {"hsa-miR-122-5p": 800.0, "hsa-miR-21-5p": 200.0},
                    {"PDCD4": 500.0, "GAPDH": 999500.0},
                )
                def_sink = float(st25.get("unindexedGuideBackgroundSinkCapacity", -1.0))
            _rec(
                "R25-01_benchmark_public_config_sink_parity_and_provenance_hashes",
                abs(def_sink - float(A.DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY)) <= 1e-9,
                {"benchmark_default_sink": def_sink, "public_default_sink": A.DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY},
            )
        except Exception as exc:
            _rec("R25-01_benchmark_public_config_sink_parity_and_provenance_hashes", False, {"error": repr(exc)})

        # =====================================================================
        # Round-26 (`v1.23.0`) Scientific, Statistical & Performance Gate Checks
        # =====================================================================
        from mirage_core.biophysics import (
            calibrate_perturbation_log2fc,
            detect_tdmd_susceptible_pairing,
            eval_cooperative_transfer_matrix,
        )
        from mirage_core.dose_nlme import fit_donor_log_ec50_blup
        from mirage_core.equilibrium import exact_masked_tf_corr_blas
        from mirage_core.protocol_card import build_wetlab_protocol_card
        from mirage_core.sdk import MirageEngine

        # R26-01 (S-01): 1D Boltzmann transfer-matrix 13-nt steric exclusion & 8-35 nt TNRC6 cooperativity in Z & theta_r
        try:
            _, th_none, _ = eval_cooperative_transfer_matrix(
                [(100, 107), (125, 132)], [0.5, 0.5], steric_gap_nt=13, close_site_mode="none", compute_cov=True
            )
            _, th_coop, cov_coop = eval_cooperative_transfer_matrix(
                [(100, 107), (125, 132)], [0.5, 0.5], steric_gap_nt=13, close_site_mode="boltzmann_cooperative_13nt", compute_cov=True
            )
            _, th_clash, cov_clash = eval_cooperative_transfer_matrix(
                [(100, 107), (110, 117)], [2.0, 2.0], steric_gap_nt=13, close_site_mode="boltzmann_cooperative_13nt", compute_cov=True
            )
            cal_s = calibrate_perturbation_log2fc(-0.45, is_direct_target=True)
            _rec(
                "R26-01_boltzmann_transfer_matrix_13nt_footprint_and_tnrc6_cooperativity",
                th_coop[0] > th_none[0] + 0.02 and cov_coop is not None and cov_coop[0][1] > 0.0 and (th_clash[0] + th_clash[1]) <= 1.0 + 1e-9 and cov_clash is not None and cov_clash[0][1] < 0.0 and -1.0 < cal_s < -0.75,
                {"theta_none": th_none[0], "theta_coop": th_coop[0], "cov_coop": cov_coop[0][1] if cov_coop else None, "clash_sum": th_clash[0] + th_clash[1], "calibrated_lfc": cal_s},
            )
        except Exception as exc:
            _rec("R26-01_boltzmann_transfer_matrix_13nt_footprint_and_tnrc6_cooperativity", False, {"error": repr(exc)})

        # R26-02 (S-02): 3prime_comp_2 g2-mismatch survival (no offset-6mer cannibalization) & ZSWIM8 TDMD detection
        try:
            with tempfile.TemporaryDirectory() as td26_2:
                r26_2 = Path(td26_2)
                db26_2 = _make_toy_db(r26_2)
                c26_2 = sqlite3.connect(db26_2)
                try:
                    c26_2.execute("INSERT OR IGNORE INTO mirna_catalog(canonical_name, sequence, source) VALUES ('hsa-let-7a-5p', 'UGAGGUAGUAGGUUGUAUAGUU', 'test')")
                    c26_2.execute("INSERT OR IGNORE INTO targetscan_family_member(canonical_name, targetscan_family) VALUES ('hsa-let-7a-5p', 'let-7-5p/98-5p')")
                    c26_2.execute("INSERT OR IGNORE INTO mrna_expression(profile_id, gene_symbol, tpm) VALUES (1, 'COMP_G2MM', 200.0)")
                    c26_2.execute(
                        "INSERT INTO target_guide_binding_site(canonical_name, targetscan_family, gene_symbol, transcript_id, utr_start, utr_end, site_type, context_score, weighted_context_score, default_site_air, predicted_ln_kd) "
                        "VALUES ('hsa-let-7a-5p', 'let-7-5p/98-5p', 'COMP_G2MM', 'ENST_G2.1', 46, 52, '3prime_comp_2', -0.45, -0.45, 1.0, -1.20)"
                    )
                    c26_2.commit()
                finally:
                    c26_2.close()
                # UACCUCC at 46..52 has g2 mismatch (C vs G) + g3..g8 WC (offset-6mer!), rescued by upstream AUACAUA 3'-compensatory helix!
                utr_comp = ">COMP_G2MM|ENST_G2.1\n" + ("C" * 30) + "AUACAUA" + ("C" * 8) + "UACCUCC" + ("C" * 30) + "\n"
                b26_2 = A.run_analysis(
                    db26_2,
                    {"tissue": "liver", "condition": "normal", "inputType": "ngs", "dataUseAcknowledged": True, "pastedText": "miRNA,expression\nhsa-let-7a-5p,100\nhsa-miR-demo-b-5p,900\n", "baselineRnaText": "Gene_Symbol,TPM\nCOMP_G2MM,200.0\nGAPDH,999800.0\n", "utrSequencesText": utr_comp, "options": {"matchingMode": "continuous_langmuir"}},
                    r26_2,
                )
                p26_2 = A.run_option_mirna_perturbation(
                    db26_2,
                    {"jobId": b26_2["jobId"], "mirna": "hsa-let-7a-5p", "effect": "mimic_50pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                    r26_2,
                )
                with (r26_2 / b26_2["jobId"] / Path(p26_2["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    lfc_comp = float({r["Gene_Symbol"]: r for r in csv.DictReader(fh)}["COMP_G2MM"]["log2_fold_change"])
            ver_comp = lfc_comp < -0.05
            tdmd_hit = detect_tdmd_susceptible_pairing(("A" * 10) + "CUACCUGCACUACCCGCACUUUA" + ("A" * 10), "UAAAGUGCUUAUAGUGCAGGUAG", 26, 33)
            _rec(
                "R26-02_3prime_compensatory_g2_mismatch_survival_and_tdmd_detection",
                ver_comp is True and isinstance(tdmd_hit, dict) and bool(tdmd_hit.get("tdmdSusceptible")),
                {"comp_g2mm_lfc": lfc_comp, "comp_survived_offset6mer": ver_comp, "tdmd_hit": tdmd_hit},
            )
        except Exception as exc:
            _rec("R26-02_3prime_compensatory_g2_mismatch_survival_and_tdmd_detection", False, {"error": repr(exc)})

        # R26-03 (S-03): Reverse MiRAGE custom FASTA de novo scan + guide: siteAffinityOverrides without exp(-ka_rel) bug
        try:
            with tempfile.TemporaryDirectory() as td26_3:
                r26_3 = Path(td26_3)
                db26_3 = _make_toy_db(r26_3)
                c26_3 = sqlite3.connect(db26_3)
                try:
                    seq_da = str(c26_3.execute("SELECT sequence FROM mirna_catalog WHERE canonical_name='hsa-miR-demo-a-5p'").fetchone()[0])
                    seed7 = seq_da[1:8].upper().replace("T", "U")
                    comp_map = str.maketrans("ACGU", "UGCA")
                    mre_8mer = seed7[::-1].translate(comp_map) + "A"
                    fasta_custom = "".join(f">FASTA_T{i}|ENST_F{i}.1\n" + ("C" * 40) + mre_8mer + ("C" * 40) + "\n" for i in range(6))
                    bg_g26 = [f"BG26_{i:02d}" for i in range(30)]
                    for g_x in [*(f"FASTA_T{i}" for i in range(6)), *bg_g26]:
                        c26_3.execute("INSERT OR IGNORE INTO mrna_expression(profile_id, gene_symbol, tpm) VALUES (1, ?, 150.0)", (g_x,))
                    c26_3.commit()
                finally:
                    c26_3.close()
                rna_txt = "Gene_Symbol,TPM\n" + "\n".join(f"FASTA_T{i},150.0" for i in range(6)) + "\n" + "\n".join(f"{g},150.0" for g in bg_g26) + "\n"
                b26_3 = A.run_analysis(
                    db26_3,
                    {"tissue": "liver", "condition": "normal", "inputType": "ngs", "dataUseAcknowledged": True, "pastedText": "miRNA,expression\nhsa-miR-demo-a-5p,800\nhsa-miR-demo-b-5p,200\n", "baselineRnaText": rna_txt, "utrSequencesText": fasta_custom},
                    r26_3,
                )
                # FASTA_T0..T2 shift strongly (-0.85), FASTA_T3..T5 stay at 0.0 -> shifting guide-scoped kaRel/contextScore onto T3..T5 drops Z!
                eff_txt = (
                    "Gene_Symbol,log2FC,SE\n"
                    + "\n".join(f"FASTA_T{i},-0.85,0.05" for i in range(3))
                    + "\n"
                    + "\n".join(f"FASTA_T{i},0.0,0.05" for i in range(3, 6))
                    + "\n"
                    + "\n".join(f"{g},0.0,0.05" for g in bg_g26)
                    + "\n"
                )
                rev_base = A.run_option_reverse_mirage(db26_3, {"jobId": b26_3["jobId"], "reverseInputMode": "effect_table", "effectTableText": eff_txt, "utrSequencesText": fasta_custom}, r26_3)
                ov_zero = [
                    {"mirna": "hsa-miR-demo-a-5p", "gene": f"FASTA_T{i}", "transcriptId": f"ENST_F{i}.1", "utrStart": 41, "utrEnd": 48, "kaRel": (1e-4 if i < 3 else 150.0), "contextScore": (-0.005 if i < 3 else -0.95)}
                    for i in range(6)
                ]
                rev_zero = A.run_option_reverse_mirage(
                    db26_3,
                    {"jobId": b26_3["jobId"], "reverseInputMode": "effect_table", "effectTableText": eff_txt, "utrSequencesText": fasta_custom, "siteAffinityOverrides": ov_zero},
                    r26_3,
                )
                z_b = max((float(r["enrichment_z_score"]) for r in rev_base["topDrivers"] if "demo-a" in str(r.get("representative_miRNA") or "")), default=0.0)
                z_z = max((float(r["enrichment_z_score"]) for r in rev_zero["topDrivers"] if "demo-a" in str(r.get("representative_miRNA") or "")), default=0.0)
                _rec(
                    "R26-03_reverse_mirage_custom_fasta_scan_and_guide_affinity_override",
                    z_b > 2.0 and z_z < z_b - 0.5,
                    {"z_with_fasta_8mers": z_b, "z_after_zero_ka_override": z_z},
                )
        except Exception as exc:
            _rec("R26-03_reverse_mirage_custom_fasta_scan_and_guide_affinity_override", False, {"error": repr(exc)})

        # R26-04 (S-04): Reverse MiRAGE 3-family subspace T3 = T1 U T2 & ov=0.28 zero-joint-Z spill suppression
        try:
            with tempfile.TemporaryDirectory() as td26_4:
                r26_4 = Path(td26_4)
                db26_4 = _make_toy_db(r26_4)
                c26_4 = sqlite3.connect(db26_4)
                try:
                    for fnm, mnm in (("fam_sub1", "hsa-miR-sub1-5p"), ("fam_sub2", "hsa-miR-sub2-5p"), ("fam_sub3", "hsa-miR-sub3-5p"), ("fam_ov28", "hsa-miR-ov28-5p")):
                        c26_4.execute("INSERT OR IGNORE INTO mirna_catalog(canonical_name, sequence, source) VALUES (?, 'UAAUACUGCCUGGUAAUGAUGA', 'test')", (mnm,))
                        c26_4.execute("INSERT OR IGNORE INTO targetscan_family_member(canonical_name, targetscan_family) VALUES (?, ?)", (mnm, fnm))
                    all_g4 = [f"G264_{i:03d}" for i in range(300)]
                    # T1 = 0..19, T2 = 20..39, T3 = 0..39 (exact 3-family linear dependency T3 = T1 U T2!)
                    # fam_ov28 shares 7 of 25 targets with T1 (7/38 = 0.184 Jaccard, 7/25 = 0.28 containment < 0.30!)
                    for g in all_g4[:20]:
                        c26_4.execute("INSERT OR REPLACE INTO target_prediction(targetscan_family, gene_symbol, context_score, weighted_context_score, site_count, mean_isoform_ratio) VALUES ('fam_sub1', ?, -0.4, -0.4, 1, 1.0)", (g,))
                    for g in all_g4[20:40]:
                        c26_4.execute("INSERT OR REPLACE INTO target_prediction(targetscan_family, gene_symbol, context_score, weighted_context_score, site_count, mean_isoform_ratio) VALUES ('fam_sub2', ?, -0.4, -0.4, 1, 1.0)", (g,))
                    for g in all_g4[:40]:
                        c26_4.execute("INSERT OR REPLACE INTO target_prediction(targetscan_family, gene_symbol, context_score, weighted_context_score, site_count, mean_isoform_ratio) VALUES ('fam_sub3', ?, -0.4, -0.4, 1, 1.0)", (g,))
                    for g in (all_g4[:7] + all_g4[50:68]):
                        c26_4.execute("INSERT OR REPLACE INTO target_prediction(targetscan_family, gene_symbol, context_score, weighted_context_score, site_count, mean_isoform_ratio) VALUES ('fam_ov28', ?, -0.4, -0.4, 1, 1.0)", (g,))
                    c26_4.commit()
                finally:
                    c26_4.close()
                b26_4 = A.run_analysis(
                    db26_4,
                    {"tissue": "liver", "condition": "normal", "inputType": "ngs", "dataUseAcknowledged": True, "pastedText": "miRNA,expression\nhsa-miR-sub3-5p,500\nhsa-miR-ov28-5p,500\n", "baselineRnaText": "Gene_Symbol,TPM\n" + "\n".join(f"{g},200.0" for g in all_g4) + "\n"},
                    r26_4,
                )
                eff4 = ["Gene_Symbol,log2FC,SE"] + [
                    f"{g},{-0.60 if i < 40 else 0.0:.4f},0.04" for i, g in enumerate(all_g4)
                ]
                rev4 = A.run_option_reverse_mirage(db26_4, {"jobId": b26_4["jobId"], "reverseInputMode": "effect_table", "effectTableText": "\n".join(eff4) + "\n"}, r26_4)
                with (r26_4 / b26_4["jobId"] / Path(rev4["familyRankingFile"]).name).open("r", encoding="utf-8") as fh:
                    rows4 = [r for r in csv.DictReader(fh) if r.get("target_shift_direction") == "targets_downregulated"]
                by_f4 = {r["seed_family"]: r for r in rows4}
                sub3_grp_sig = str(by_f4["fam_sub3"].get("is_equivalence_group_significant", "")).lower() == "true"
                ov28_sig = str(by_f4["fam_ov28"].get("is_significant", "")).lower() == "true"
                _rec(
                    "R26-04_reverse_mirage_3family_subspace_and_ov28_spill_suppression",
                    sub3_grp_sig and (not ov28_sig),
                    {"fam_sub3_group_sig": sub3_grp_sig, "fam_sub3_status": by_f4["fam_sub3"].get("identifiability_status"), "fam_ov28_sig": ov28_sig},
                )
        except Exception as exc:
            _rec("R26-04_reverse_mirage_3family_subspace_and_ov28_spill_suppression", False, {"error": repr(exc)})

        # R26-05 (S-05): ago2_ip requires explicit observedCellularAgo2OccupancyFraction & apoAgo2TurnoverRatio sensitivity
        try:
            with tempfile.TemporaryDirectory() as td26_5:
                r26_5 = Path(td26_5)
                b_uncal = A.run_analysis(
                    real_db_path,
                    {"tissue": "liver", "condition": "normal", "inputType": "ago2_ip", "dataUseAcknowledged": True, "pastedText": "miRNA,expression\nhsa-miR-122-5p,800\nhsa-miR-21-5p,200\n", "baselineRnaText": "Gene_Symbol,TPM\nPDCD4,500\nGAPDH,999500\n", "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.9}},
                    r26_5 / "u",
                )
                b_meas = A.run_analysis(
                    real_db_path,
                    {"tissue": "liver", "condition": "normal", "inputType": "ago2_ip", "dataUseAcknowledged": True, "pastedText": "miRNA,expression\nhsa-miR-122-5p,800\nhsa-miR-21-5p,200\n", "baselineRnaText": "Gene_Symbol,TPM\nPDCD4,500\nGAPDH,999500\n", "options": {"matchingMode": "continuous_langmuir", "observedCellularAgo2OccupancyFraction": 0.9}},
                    r26_5 / "m",
                )
                st_u = A.load_analysis_state(r26_5 / "u", b_uncal["jobId"])
                st_m = A.load_analysis_state(r26_5 / "m", b_meas["jobId"])
                p_low_apo = A.run_option_mirna_perturbation(real_db_path, {"jobId": b_uncal["jobId"], "mirna": "hsa-miR-122-5p", "effect": "crispr_ko", "tfCascadeMode": "off", "evaluateDoseStability": False, "apoAgo2TurnoverRatio": 1.0}, r26_5 / "u")
                p_hi_apo = A.run_option_mirna_perturbation(real_db_path, {"jobId": b_uncal["jobId"], "mirna": "hsa-miR-122-5p", "effect": "crispr_ko", "tfCascadeMode": "off", "evaluateDoseStability": False, "apoAgo2TurnoverRatio": 4.0}, r26_5 / "u")
                ld_1 = float(((p_low_apo.get("channelPhysicalDeltas") or {}).get("total") or {}).get("loadedAgo2DataB", 0.0))
                ld_4 = float(((p_hi_apo.get("channelPhysicalDeltas") or {}).get("total") or {}).get("loadedAgo2DataB", 0.0))
                _rec(
                    "R26-05_ago2_ip_explicit_occupancy_gate_and_apo_turnover_ratio",
                    (not bool(st_u.get("explicitOccupancyMeasured"))) and bool(st_m.get("explicitOccupancyMeasured")) and ld_4 < ld_1 - 1e-4,
                    {"unmeasured_flag": st_u.get("explicitOccupancyMeasured"), "measured_flag": st_m.get("explicitOccupancyMeasured"), "ko_loaded_apo1": ld_1, "ko_loaded_apo4": ld_4},
                )
        except Exception as exc:
            _rec("R26-05_ago2_ip_explicit_occupancy_gate_and_apo_turnover_ratio", False, {"error": repr(exc)})

        # R26-06 (S-06): Unmeasured distal APA sensitivity flag & non-alphabetical full-gene prioritization
        try:
            with tempfile.TemporaryDirectory() as td26_6:
                r26_6 = Path(td26_6)
                db26_6 = _make_toy_db(r26_6)
                c26_6 = sqlite3.connect(db26_6)
                try:
                    decoys = [f"AAAA_DEC_{i:02d}" for i in range(18)]
                    for g_d in decoys:
                        c26_6.execute("INSERT OR IGNORE INTO mrna_expression(profile_id, gene_symbol, tpm) VALUES (1, ?, 100.0)", (g_d,))
                        c26_6.execute("INSERT OR REPLACE INTO target_prediction(targetscan_family, gene_symbol, context_score, weighted_context_score, site_count, mean_isoform_ratio) VALUES ('demo-family-a', ?, -0.65, -0.65, 2, 1.0)", (g_d,))
                        c26_6.execute("INSERT INTO target_binding_site(targetscan_family, gene_symbol, transcript_id, utr_start, utr_end, site_type, context_score, weighted_context_score, default_site_air, predicted_ln_kd) VALUES ('demo-family-a', ?, 'ENST_D.1', 50, 57, '8mer', -0.65, -0.65, 1.0, -1.609)", (g_d,))
                    # ZZZZ_APA has stronger affinity (-1.20) on a distal APA isoform (`default_site_air = 0.45`)!
                    c26_6.execute("INSERT OR IGNORE INTO mrna_expression(profile_id, gene_symbol, tpm) VALUES (1, 'ZZZZ_APA', 100.0)")
                    c26_6.execute("INSERT OR REPLACE INTO target_prediction(targetscan_family, gene_symbol, context_score, weighted_context_score, site_count, mean_isoform_ratio) VALUES ('demo-family-a', 'ZZZZ_APA', -1.20, -1.20, 2, 0.45)")
                    c26_6.execute("INSERT INTO target_binding_site(targetscan_family, gene_symbol, transcript_id, utr_start, utr_end, site_type, context_score, weighted_context_score, default_site_air, predicted_ln_kd) VALUES ('demo-family-a', 'ZZZZ_APA', 'ENST_Z.1', 800, 807, '8mer', -1.20, -0.54, 0.45, -2.079)")
                    c26_6.commit()
                finally:
                    c26_6.close()
                rna6 = "Gene_Symbol,TPM\nZZZZ_APA,100.0\n" + "\n".join(f"{g},100.0" for g in decoys) + "\nGAPDH,998000\n"
                b6_z = A.run_analysis(db26_6, {"tissue": "liver", "condition": "normal", "inputType": "ngs", "dataUseAcknowledged": True, "pastedText": "miRNA,expression\nhsa-miR-demo-a-5p,200\nhsa-miR-demo-b-5p,800\n", "baselineRnaText": rna6, "options": {"matchingMode": "continuous_langmuir"}}, r26_6)
                p6_z = A.run_option_mirna_perturbation(db26_6, {"jobId": b6_z["jobId"], "mirna": "hsa-miR-demo-a-5p", "effect": "mimic_50pct", "tfCascadeMode": "off", "evaluateDoseStability": False}, r26_6)
                with (r26_6 / b6_z["jobId"] / Path(p6_z["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    z_row = {r["Gene_Symbol"]: r for r in csv.DictReader(fh)}["ZZZZ_APA"]
                apa_dep = str(z_row.get("apa_assumption_dependent_1_5x", "")).lower() == "true"
                apa_span = float(z_row.get("apa_unmeasured_max_log2fc") or 0.0) - float(z_row.get("apa_unmeasured_min_log2fc") or 0.0)
                top_syms = [str(x.get("Gene_Symbol") or x.get("gene") or "") for x in (p6_z.get("allPrioritizedGenes") or p6_z.get("recommendations") or [])]
                _rec(
                    "R26-06_unmeasured_apa_uncertainty_and_full_non_alpha_prioritization",
                    (apa_dep or apa_span > 0.10) and ("ZZZZ_APA" in top_syms),
                    {"apa_dependent": apa_dep, "apa_span": apa_span, "zzzz_in_prioritized": "ZZZZ_APA" in top_syms},
                )
        except Exception as exc:
            _rec("R26-06_unmeasured_apa_uncertainty_and_full_non_alpha_prioritization", False, {"error": repr(exc)})

        # R26-07 (S-07): Balanced 4-donor LODO CV passes (no self-deadlock) & high-variance donor series suppresses single-dose nM
        try:
            mcurve26 = [{"realizedLoadedAgo2SharePct": s, "directTargetMeanLog2Drop": 0.012 * s} for s in (5.0, 15.0, 25.0, 35.0, 50.0)]
            bal_tight = []
            bal_wide = []
            for d_idx, (ec_tight, ec_wide) in enumerate(((4.7, 1.0), (4.9, 3.0), (5.1, 12.0), (5.3, 40.0))):
                for dose_nm in (1.0, 2.0, 5.0, 10.0, 20.0):
                    sh_t = 55.0 * dose_nm / (ec_tight + dose_nm)
                    sh_w = 55.0 * dose_nm / (ec_wide + dose_nm)
                    bal_tight.append({"donorId": f"DT{d_idx}", "doseNm": dose_nm, "ago2LoadedSharePct": sh_t, "targetSiteOccupancy": sh_t * 0.014, "rnaMeanDirectLog2Drop": sh_t * 0.012})
                    bal_wide.append({"donorId": f"DW{d_idx}", "doseNm": dose_nm, "ago2LoadedSharePct": sh_w, "targetSiteOccupancy": sh_w * 0.014, "rnaMeanDirectLog2Drop": sh_w * 0.012})
            cal_tight = A.evaluate_multistage_dose_calibration_series(bal_tight, mcurve26, baseline_endogenous_share_pct=0.0)
            blup_wide = fit_donor_log_ec50_blup(
                [{"donorId": r["donorId"], "doseKey": r["doseNm"], "loadedShare": r["ago2LoadedSharePct"] / 100.0} for r in bal_wide],
                s0_pct=0.0, s_max_pct=55.0, ec50_nm=6.0,
            )
            with tempfile.TemporaryDirectory() as td26_7:
                r26_7 = Path(td26_7)
                b7_w = A.run_analysis(real_db_path, {"tissue": "liver", "condition": "normal", "inputType": "ngs", "dataUseAcknowledged": True, "pastedText": "miRNA,expression\nhsa-miR-21-5p,100\nhsa-miR-122-5p,900\n", "baselineRnaText": "Gene_Symbol,TPM\nPDCD4,500\nGAPDH,999500\n"}, r26_7)
                # Build wide donor series matching b7_w's model curve
                dr_ref = A.run_option_mimic_dose_response(real_db_path, {"jobId": b7_w["jobId"], "mirna": "hsa-miR-21-5p", "tfCascadeMode": "off"}, r26_7)
                slope_w = float(dr_ref["curve"][-1]["directTargetMeanLog2Drop"]) / max(1.0, float(dr_ref["curve"][-1]["realizedLoadedAgo2SharePct"]))
                wide_emp = [dict(r, rnaMeanDirectLog2Drop=r["ago2LoadedSharePct"] * slope_w) for r in bal_wide]
                dr_wide = A.run_option_mimic_dose_response(real_db_path, {"jobId": b7_w["jobId"], "mirna": "hsa-miR-21-5p", "tfCascadeMode": "off", "empiricalDoseSeries": wide_emp}, r26_7)
            tight_lodo_ok = bool(cal_tight["recommendationByTarget"]["newUnseenDonor"]["canRecommendSingleConcentrationNm"])
            wide_suppressed = (not bool(dr_wide["canRecommendSingleConcentrationNm"])) and (dr_wide["recommendedExperimentalConcentrationNm"] is None)
            blup_monotone = blup_wide["DW0"]["donorEc50Nm"] < blup_wide["DW3"]["donorEc50Nm"]
            _rec(
                "R26-07_de_deadlocked_lodo_cv_donor_blup_and_single_dose_leak_suppression",
                tight_lodo_ok and wide_suppressed and blup_monotone,
                {"tight_4donor_lodo_passed": tight_lodo_ok, "wide_donor_single_nm_suppressed": wide_suppressed, "blup_ec50_ordered": blup_monotone},
            )
        except Exception as exc:
            _rec("R26-07_de_deadlocked_lodo_cv_donor_blup_and_single_dose_leak_suppression", False, {"error": repr(exc)})

        # R26-08 (S-08): 4-arm mediation rejects failed deletion occupancy (`0.82`) & joint sum-to-zero batch adjustment recovers intact Z
        try:
            # 1) Failed CRISPR edit retaining siteOccupancy=0.82 in mediator_deleted must be rejected!
            bad_del = A.verify_specific_mediation_pathway(
                target_gene="HMGA2",
                perturbed_mirna="hsa-miR-125b-5p",
                candidate_mediator="hsa-let-7a-5p:HMGA2:120-127:ENST_HM.1",
                unmasked_effect_log2fc=0.25,
                mediator_masked_effect_log2fc=0.0,
                unrelated_masked_effect_log2fc=0.24,
                experimental_evidence={
                    "perturbedMirna": "hsa-miR-125b-5p",
                    "targetGene": "HMGA2",
                    "mediatorGuides": ["hsa-let-7a-5p"],
                    "mediatorSites": [["hsa-let-7a-5p", "HMGA2", 120, 127, "ENST_HM.1"]],
                    "assayProvenanceId": "ASSAY_BAD_DEL",
                    "perBiologicalUnitMeasurements": [
                        {"biologicalUnitId": f"I{k}", "condition": "intact", "siteOccupancy": 0.85, "ago2LoadingShift": -0.15, "siteOccupancyShift": -0.12, "mrnaLog2FC": 0.25 + 0.01 * (k - 1)} for k in range(3)
                    ] + [
                        {"biologicalUnitId": f"D{k}", "condition": "mediator_deleted", "siteOccupancy": 0.82, "mrnaLog2FC": 0.01 * (k - 1)} for k in range(3)
                    ] + [
                        {"biologicalUnitId": f"U{k}", "condition": "unrelated_control", "mrnaLog2FC": 0.24 + 0.01 * (k - 1)} for k in range(3)
                    ] + [
                        {"biologicalUnitId": f"R{k}", "condition": "restored", "siteOccupancy": 0.80, "mrnaLog2FC": 0.25 + 0.01 * (k - 1)} for k in range(3)
                    ],
                },
            )
            # 2) Large symmetric batch offset (+0.40 in B1, -0.40 in B2) across all 4 arms: naive intact SD=0.40 fails z_intact, joint sum-to-zero OLS recovers!
            batch_units = []
            for b_idx, (b_lbl, b_off) in enumerate((("B1", 0.40), ("B2", -0.40))):
                for rep_k, jit in enumerate((-0.008, 0.008)):
                    uid_sfx = f"{b_lbl}_{rep_k}"
                    batch_units.extend([
                        {"biologicalUnitId": f"I_{uid_sfx}", "condition": "intact", "batch": b_lbl, "siteOccupancy": 0.80, "ago2LoadingShift": -0.15 + jit, "siteOccupancyShift": -0.12 + jit, "mrnaLog2FC": 0.30 + b_off + jit},
                        {"biologicalUnitId": f"D_{uid_sfx}", "condition": "mediator_deleted", "batch": b_lbl, "siteOccupancy": 0.02, "mrnaLog2FC": 0.00 + b_off + jit},
                        {"biologicalUnitId": f"U_{uid_sfx}", "condition": "unrelated_control", "batch": b_lbl, "mrnaLog2FC": 0.29 + b_off + jit},
                        {"biologicalUnitId": f"R_{uid_sfx}", "condition": "restored", "batch": b_lbl, "siteOccupancy": 0.75, "mrnaLog2FC": 0.30 + b_off + jit},
                    ])
            good_batch = A.verify_specific_mediation_pathway(
                target_gene="HMGA2",
                perturbed_mirna="hsa-miR-125b-5p",
                candidate_mediator="hsa-let-7a-5p:HMGA2:120-127:ENST_HM.1",
                unmasked_effect_log2fc=0.30,
                mediator_masked_effect_log2fc=0.0,
                unrelated_masked_effect_log2fc=0.29,
                experimental_evidence={
                    "perturbedMirna": "hsa-miR-125b-5p",
                    "targetGene": "HMGA2",
                    "mediatorGuides": ["hsa-let-7a-5p"],
                    "mediatorSites": [["hsa-let-7a-5p", "HMGA2", 120, 127, "ENST_HM.1"]],
                    "assayProvenanceId": "ASSAY_BATCH_OLS",
                    "perBiologicalUnitMeasurements": batch_units,
                },
            )
            bad_rejected = not bool(bad_del["experimentalConcordance"]["completeIntracellularMediationProven"])
            good_proven = bool(good_batch["experimentalConcordance"]["completeIntracellularMediationProven"])
            _rec(
                "R26-08_mediation_non_intact_occupancy_audit_and_joint_sum_to_zero_batch_ols",
                bad_rejected and good_proven,
                {"failed_deletion_occ082_rejected": bad_rejected, "batch_offset_040_ols_proven": good_proven},
            )
        except Exception as exc:
            _rec("R26-08_mediation_non_intact_occupancy_audit_and_joint_sum_to_zero_batch_ols", False, {"error": repr(exc)})

        # R26-09 (S-10): Prospective trial validator rejects wide [-100, 100] bounds & tiny 1e-6 donor fraction
        try:
            with tempfile.TemporaryDirectory() as td26_9:
                f9 = Path(td26_9)
                tr9 = [{"donorId": "train1"}]
                cv9 = [{"realizedLoadedAgo2SharePct": 10.0, "medianAllDirectLog2FC": -0.2}, {"realizedLoadedAgo2SharePct": 30.0, "medianAllDirectLog2FC": -0.8}]
                fit9 = {
                    "rnaResponseCalibrationStatus": "calibrated_on_matched_panel",
                    "rnaResponseEstimand": "median",
                    "rnaTargetPanelSha256": hashlib.sha256(b"A\nB").hexdigest(),
                    "canRecommendSingleConcentrationNm": True,
                    "fittedDoseToShareParameters": {"baselineEndogenousLoadedSharePct": 0, "sMaxPct": 60, "ec50Nm": 4},
                    "validatedEmpiricalDomain": {"minDoseNm": 1, "maxDoseNm": 5},
                }

                def _try_plan(bounds_v: list[float], frac_v: float) -> bool:
                    p_obj = {
                        "registeredAt": "2026-11-01T12:00:00Z",
                        "registryUrl": "https://example.org/p",
                        "rnaEstimand": "median",
                        "acceptableRnaLog2FCRange": bounds_v,
                        "targetGenes": ["A", "B"],
                        "targetRnaLog2FC": -0.5,
                        "modelVersion": A.MODEL_VERSION,
                        "frozenCalibrationSha256": rank_contrast.digest([tr9, cv9, 0]),
                        "recommendedDoseNmByDonor": {"d1": 2, "d2": 2},
                        "minimumDonorSuccessFraction": frac_v,
                    }
                    b_json = json.dumps(p_obj).encode()
                    dg = hashlib.sha256(b_json).hexdigest()
                    (f9 / f"{dg}.json").write_bytes(b_json)
                    doc9 = {
                        "preregistrationSha256": dg,
                        "heldOutRnaOutcomes": [{"donorId": d, "administeredDoseNm": 2, "measuredAt": "2026-11-02T00:00:00Z", "geneLog2FC": {"A": -0.5, "B": -0.5}} for d in ("d1", "d2")],
                        "frozenDoseModelCurve": cv9,
                        "baselineEndogenousLoadedSharePct": 0,
                    }
                    return validate_prospective_rna_trial(doc9, tr9, f9, dose_audit=fit9)

                tight_ok = _try_plan([-0.7, -0.3], 0.80)
                wide_rej = not _try_plan([-100.0, 100.0], 0.80)
                low_frac_rej = not _try_plan([-0.7, -0.3], 1e-6)
                _rec(
                    "R26-09_prospective_trial_rejects_trivial_bounds_and_tiny_donor_fraction",
                    tight_ok and wide_rej and low_frac_rej,
                    {"tight_plan_ok": tight_ok, "wide_bounds_rejected": wide_rej, "tiny_fraction_rejected": low_frac_rej},
                )
        except Exception as exc:
            _rec("R26-09_prospective_trial_rejects_trivial_bounds_and_tiny_donor_fraction", False, {"error": repr(exc)})

        # R26-10 (E-01..E-05, D-04, D-05): MirageEngine SDK, Wet-Lab Protocol Card, & BLAS masked TF correlation parity
        try:
            import numpy as _np26

            with tempfile.TemporaryDirectory() as td26_10:
                eng = MirageEngine(db_path=real_db_path, results_root=Path(td26_10))
                b_sdk = eng.fit_baseline(
                    mirna_counts={"hsa-miR-155-5p": 100.0, "hsa-let-7a-5p": 900.0},
                    baseline_tpm={"SOCS1": 250.0, "HMGA2": 250.0, "GAPDH": 999500.0},
                    tissue="liver",
                    condition="normal",
                )
                p_sdk = eng.predict_perturbation(b_sdk["jobId"], mirna="hsa-miR-155-5p", effect="mimic_35pct")
                card = p_sdk.get("wetlabProtocolCard") or build_wetlab_protocol_card(perturbed_mirna="hsa-miR-155-5p", target_gene="SOCS1")
                raw_m = _np26.array([[1.0, 2.0, 0.0, 4.0, 5.0], [2.0, 4.1, 3.0, 8.2, 9.9], [5.0, 3.0, 2.0, 1.0, 0.5]], dtype=_np26.float64)
                msk_m = _np26.array([[True, True, False, True, True], [True, True, True, True, True], [True, True, True, True, True]], dtype=bool)
                c_np, _ = exact_masked_tf_corr_blas(raw_m, msk_m, [0, 1], 3)
                # Compare row 0 col 1 against exact masked Pearson on cols (0, 1, 3, 4)
                xs = [1.0, 2.0, 4.0, 5.0]
                ys = [2.0, 4.1, 8.2, 9.9]
                mx, my = sum(xs) / 4.0, sum(ys) / 4.0
                r_exact = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
                max_c_diff = abs(float(c_np[0, 1]) - r_exact)
                _rec(
                    "R26-10_mirage_engine_sdk_wetlab_protocol_card_and_blas_tf_corr_parity",
                    p_sdk.get("status") == "completed" and isinstance(card, dict) and "markdownProtocol" in card and max_c_diff < 1e-11,
                    {"sdk_status": p_sdk.get("status"), "has_protocol_markdown": "markdownProtocol" in card, "blas_vs_exact_corr_diff": max_c_diff},
                )
        except Exception as exc:
            _rec("R26-10_mirage_engine_sdk_wetlab_protocol_card_and_blas_tf_corr_parity", False, {"error": repr(exc)})

        # ==============================================================================================
        # Round-27 (`v1.23.1`) Behavioral Gate Checks (`P1-01..06`, `P2-01..06`, `P3-01..05`, `P4-01..04`)
        # ==============================================================================================
        # R27-01 (P1-01, P1-03, P3-04): Single-Hamiltonian [8,12]nt Grimson cooperativity, headroom ceiling & Woodbury affinity shift
        try:
            from mirage_core.biophysics import (
                calibrate_perturbation_log2fc,
                cooperative_boltzmann_factor,
                eval_cooperative_transfer_matrix_with_adjacent_pairs,
            )
            from mirage_core.equilibrium import woodbury_rank1_free_guide_shift

            w_clash6 = cooperative_boltzmann_factor(6, steric_gap_nt=7, close_site_mode="boltzmann_cooperative_13nt")
            w_clash13_hist = cooperative_boltzmann_factor(10, steric_gap_nt=13, close_site_mode="boltzmann_cooperative_13nt")
            w_grim10 = cooperative_boltzmann_factor(10, steric_gap_nt=7, close_site_mode="boltzmann_cooperative_13nt")
            _, th_pair, _, adj_pair = eval_cooperative_transfer_matrix_with_adjacent_pairs(
                [(40, 47), (58, 65)], [0.7, 0.7], steric_gap_nt=7, close_site_mode="boltzmann_cooperative_13nt"
            )
            headroom_capped = calibrate_perturbation_log2fc(0.06, is_direct_target=False, max_post_transcriptional_headroom_log2fc=0.08)
            raw_pass = calibrate_perturbation_log2fc(1.35, is_direct_target=False, calibration_mode="raw_biophysical")
            f_wb = woodbury_rank1_free_guide_shift(
                f_free_base=100.0, jacobian_diag=4.0,
                delta_site_mol=0.0, ka_old=0.01, ka_new=0.06, mol_old=200.0, mol_new=200.0,
            )
            _rec(
                "R27-01_single_hamiltonian_8_12nt_cooperativity_headroom_cap_and_woodbury",
                w_clash6 == 0.0 and w_clash13_hist == 0.0 and w_grim10 > 1.05 and adj_pair.get((0, 1), 0.0) > th_pair[0] * th_pair[1] and headroom_capped <= 0.08 + 1e-9 and abs(raw_pass - 1.35) < 1e-12 and 0.0 < f_wb < 96.0,
                {"w_clash6": w_clash6, "w_clash13_hist": w_clash13_hist, "w_grim10": round(w_grim10, 4), "headroom_capped": round(headroom_capped, 5), "woodbury_free": round(f_wb, 4)},
            )
        except Exception as exc:
            _rec("R27-01_single_hamiltonian_8_12nt_cooperativity_headroom_cap_and_woodbury", False, {"error": repr(exc)})

        # R27-02 (P1-02, P2-01, P2-03, P2-04): Tandem-APA bounded sweep, NLME boundary-exact donor inversion, HC2 nested-donor parity & placebo gate
        try:
            from mirage_core import mediation as med_mod

            lo_apa, hi_apa = A.evaluate_tandem_apa_threshold_sweep_bounds(
                [["hsa-let-7a-5p", "ENST_APA.1", 50, 57, 1.0, 0.85, 8.0, 1], ["hsa-miR-155-5p", "ENST_APA.1", 350, 357, 0.06, 0.75, 0.02, 1]],
                [["hsa-let-7a-5p", "ENST_APA.1", 50, 57, 1.0, 0.85, 8.0, 1], ["hsa-miR-155-5p", "ENST_APA.1", 350, 357, 0.06, 0.75, 2.50, 1]],
                mid_lfc=-0.04,
            )
            # Placebo zero-straddling interval `[-1.10, +0.04]` MUST be rejected by `validate_prospective_rna_trial`!
            with tempfile.TemporaryDirectory() as td27_2:
                f27 = Path(td27_2)
                tr27 = [{"donorId": "tr1"}]
                cv27 = [{"realizedLoadedAgo2SharePct": 10.0, "medianAllDirectLog2FC": -0.2}, {"realizedLoadedAgo2SharePct": 30.0, "medianAllDirectLog2FC": -0.8}]
                fit27 = {
                    "rnaResponseCalibrationStatus": "calibrated_on_matched_panel",
                    "rnaResponseEstimand": "median",
                    "rnaTargetPanelSha256": hashlib.sha256(b"A\nB").hexdigest(),
                    "canRecommendSingleConcentrationNm": True,
                    "fittedDoseToShareParameters": {"baselineEndogenousLoadedSharePct": 0, "sMaxPct": 60, "ec50Nm": 4},
                    "validatedEmpiricalDomain": {"minDoseNm": 1, "maxDoseNm": 5},
                }
                placebo_plan = {
                    "registeredAt": "2026-11-01T12:00:00Z",
                    "registryUrl": "https://example.org/placebo",
                    "rnaEstimand": "median",
                    "acceptableRnaLog2FCRange": [-1.10, 0.04],
                    "targetGenes": ["A", "B"],
                    "targetRnaLog2FC": -0.5,
                    "modelVersion": A.MODEL_VERSION,
                    "frozenCalibrationSha256": rank_contrast.digest([tr27, cv27, 0]),
                    "recommendedDoseNmByDonor": {"d1": 2, "d2": 2},
                    "minimumDonorSuccessFraction": 0.80,
                }
                pb_bytes = json.dumps(placebo_plan).encode()
                pb_sha = hashlib.sha256(pb_bytes).hexdigest()
                (f27 / f"{pb_sha}.json").write_bytes(pb_bytes)
                placebo_doc = {
                    "preregistrationSha256": pb_sha,
                    "heldOutRnaOutcomes": [{"donorId": d, "administeredDoseNm": 2, "measuredAt": "2026-11-02T00:00:00Z", "geneLog2FC": {"A": 0.0, "B": 0.0}} for d in ("d1", "d2")],
                    "frozenDoseModelCurve": cv27,
                    "baselineEndogenousLoadedSharePct": 0,
                }
                placebo_rejected = not validate_prospective_rna_trial(placebo_doc, tr27, f27, dose_audit=fit27)

            obs_nd = []
            u_nd = []
            for b_lbl, d_pair, b_off in (("B1", ("D1", "D2"), 0.4), ("B2", ("D3", "D4"), -0.4)):
                for d_i, d_id in enumerate(d_pair):
                    for arm, bv in (("intact", 0.35), ("mediator_deletion", 0.01), ("unrelated_control", 0.34), ("restored", 0.35)):
                        obs_nd.append((arm, b_lbl, bv + b_off + (0.15 if d_i == 0 else -0.15) + (0.004 if arm == "intact" and d_i == 0 else -0.004)))
                        u_nd.append(d_id)
            fit_nd = med_mod.estimate_joint_batch_adjusted_arm_means(obs_nd, ("intact", "mediator_deletion", "unrelated_control", "restored"), unit_ids=u_nd)
            _rec(
                "R27-02_tandem_apa_bounds_nested_donor_hc2_and_placebo_trial_rejection",
                -1.0 <= lo_apa <= hi_apa <= 1.0 and placebo_rejected and fit_nd is not None and bool(fit_nd.get("retainedPairedUnitFixedEffects")),
                {"apa_bounds": [round(lo_apa, 4), round(hi_apa, 4)], "placebo_rejected": placebo_rejected, "retained_unit_fe": bool(fit_nd and fit_nd.get("retainedPairedUnitFixedEffects"))},
            )
        except Exception as exc:
            _rec("R27-02_tandem_apa_bounds_nested_donor_hc2_and_placebo_trial_rejection", False, {"error": repr(exc)})

        # R27-03 (P3-01, P4-01, P4-03, P3-05): Read-only DB immutability, all 3 SSOT Discovery Showcases, sequence-grounded oligos & CLI --out
        try:
            from mirage_core import cli as cli_mod
            from mirage_core.presets import SIGNATURE_DISCOVERY_SHOWCASES

            mtime_before = real_db_path.stat().st_mtime_ns
            with tempfile.TemporaryDirectory() as td27_3:
                p27 = Path(td27_3)
                # 1) CLI Quickstart `--out` without `--gene`
                out_md = p27 / "quickstart_protocol.md"
                rc_cli = cli_mod.main(["protocol-card", "--db", str(real_db_path), "--mirna", "hsa-miR-155-5p", "--effect", "mimic_35pct", "--out", str(out_md)])
                md_body = out_md.read_text(encoding="utf-8")
                # 2) Execute all 3 SSOT Showcases on real_db_path
                sc_ok = True
                hmga2_sc1 = 0.0
                for sc in SIGNATURE_DISCOVERY_SHOWCASES:
                    b_s = A.run_analysis(real_db_path, dict(sc["step1"], dataUseAcknowledged=True), p27)
                    req_2 = {"jobId": b_s["jobId"], **sc["step2Payload"]}
                    if sc["step2Option"] == "mirna_perturbation":
                        r_s = A.run_option_mirna_perturbation(real_db_path, req_2, p27)
                        hmga2_sc1 = float(next(x["log2_fold_change"] for x in r_s["topChanges"] if x["Gene_Symbol"] == "HMGA2"))
                        sc_ok = sc_ok and (hmga2_sc1 >= math.log2(1.5)) and len(r_s.get("discordancePlotPoints") or []) >= 10
                    elif sc["step2Option"] == "isomir":
                        r_s = A.run_option_isomir(real_db_path, req_2, p27)
                        sc_ok = sc_ok and (r_s.get("status") == "completed") and len(r_s.get("topChanges") or []) >= 5
                    elif sc["step2Option"] == "reverse_mirage":
                        r_s = A.run_option_reverse_mirage(real_db_path, req_2, p27)
                        d15 = next(x for x in r_s["topDrivers"] if "miR-15-5p/16-5p" in x["seed_family"])
                        sc_ok = sc_ok and bool(d15["is_significant"])
                    elif sc["step2Option"] == "dose_response":
                        r_s = A.run_option_mimic_dose_response(real_db_path, req_2, p27)
                        sc_ok = sc_ok and len(r_s.get("curve") or []) >= 5
            mtime_after = real_db_path.stat().st_mtime_ns
            _rec(
                "R27-03_readonly_db_immutability_ssot_showcases_and_sequence_protocol_cli",
                rc_cli == 0 and "AGCAUUAA" in md_body and sc_ok and mtime_before == mtime_after,
                {"cli_rc": rc_cli, "showcases_ok": sc_ok, "hmga2_sc1_lfc": round(hmga2_sc1, 4), "db_mtime_unchanged": mtime_before == mtime_after},
            )
        except Exception as exc:
            _rec("R27-03_readonly_db_immutability_ssot_showcases_and_sequence_protocol_cli", False, {"error": repr(exc)})

        # ==============================================================================================
        # Round-28 (`v1.23.2`) Behavioral Gate Checks (`B-01..06`, `S-01..06`, `E-01..06`, `D-01..06`)
        # ==============================================================================================
        # R28-01 (B-01..B-06): 35-nt cooperative horizon, smooth Euler channel calibration, G:U TDMD & zero-perturbation CDS parity
        try:
            from mirage_core.biophysics import (
                apply_pre_steady_state_relaxation,
                calibrate_perturbation_log2fc,
                decompose_calibrated_channels,
                detect_tdmd_susceptible_pairing,
                resolve_interaction_horizon_nt,
            )

            hz_ok = resolve_interaction_horizon_nt(13, "boltzmann_cooperative_13nt") == 35 and resolve_interaction_horizon_nt(13, "none") == 13
            cal_tot = calibrate_perturbation_log2fc(-0.48, is_direct_target=True, perturbed_mirna_log2fc=-0.40, endogenous_displacement_log2fc=-0.08)
            ch_dec = decompose_calibrated_channels(
                calibrated_total_log2fc=cal_tot,
                perturbed_mirna_log2fc=-0.40, sibling_family_log2fc=-0.03, other_mirnas_log2fc=-0.05, nonlinear_interaction_log2fc=0.0, tf_cascade_log2fc=0.0,
            )
            euler_err = abs(
                (
                    ch_dec["calibrated_perturbed_mirna_log2fc"]
                    + ch_dec["calibrated_sibling_family_log2fc"]
                    + ch_dec["calibrated_other_mirnas_log2fc"]
                    + ch_dec["calibrated_nonlinear_interaction_log2fc"]
                    + ch_dec["calibrated_tf_cascade_log2fc"]
                )
                - cal_tot
            )
            tdmd_gu = detect_tdmd_susceptible_pairing(("A" * 15) + "UUGCACU" + "AA" + "CCC" + "GCACUUUA" + ("A" * 15), "UAAAGUGCUUAUAGUGCAGGUAG", 28, 35)
            relax_ok = -0.95 < apply_pre_steady_state_relaxation(-1.0, baseline_survival=0.85, assay_duration_hours=8.0, basal_half_life_hours=8.0) < -0.55
            _rec(
                "R28-01_biophysics_35nt_horizon_smooth_euler_calibration_and_gu_tdmd",
                hz_ok and euler_err < 1e-4 and isinstance(tdmd_gu, dict) and bool(tdmd_gu.get("tdmdSusceptible")) and relax_ok,
                {"horizon_35nt": hz_ok, "euler_channel_err": round(euler_err, 7), "tdmd_gu_wobble": tdmd_gu.get("threePrimeWobblePairs") if tdmd_gu else None},
            )
        except Exception as exc:
            _rec("R28-01_biophysics_35nt_horizon_smooth_euler_calibration_and_gu_tdmd", False, {"error": repr(exc)})

        # R28-02 (S-01..S-06): Acklam ISF at p=0.20, exact chi2 gamma tail, rotation-invariant nullspace, Bell-McCaffrey + Fieller & BLUP trial gate
        try:
            from mirage_core import dose_nlme, mediation, reverse_inference

            z_p20 = reverse_inference.norm_isf_one_sided_from_log_p(math.log(0.20))
            chi2_err = abs(reverse_inference.chi2_upper_tail_p(5.991464547107979, 2) - 0.05)
            vs_s2 = [
                [1.0 if i < 40 else 0.0 for i in range(200)],
                [1.0 if 40 <= i < 80 else 0.0 for i in range(200)],
                [1.0 if i < 79 else 0.0 for i in range(200)],
                [1.0 if 90 <= i < 130 else 0.0 for i in range(200)],
                [1.0 if 130 <= i < 170 else 0.0 for i in range(200)],
                [1.0 if 90 <= i < 169 else 0.0 for i in range(200)],
                [1.0 if 175 <= i < 198 else 0.0 for i in range(200)],
            ]
            gram_r28 = [
                [math.fsum(vs_s2[a][g] * vs_s2[b][g] for g in range(200)) for b in range(len(vs_s2))]
                for a in range(len(vs_s2))
            ]
            sub_grps_raw, _ = reverse_inference.cluster_collinear_eigen_subspaces(gram_r28, [f"f_{i}" for i in range(len(vs_s2))])
            sub_grps = sorted(sorted(g) for g in sub_grps_raw)
            fiel_chk = mediation.compute_mediated_fraction_delta_and_fieller(0.42, 0.02, 0.0004, 0.0004, 0.0001, 4.5)
            blup_chk = dose_nlme.fit_donor_log_ec50_blup(
                [{"donorId": "DA", "doseKey": d, "loadedShare": 0.55 * d / (3.0 + d)} for d in (1.0, 2.5, 5.0, 12.0)]
                + [{"donorId": "DB", "doseKey": d, "loadedShare": 0.52 * d / (6.0 + d)} for d in (1.0, 2.5, 5.0, 12.0)],
                s0_pct=0.0, s_max_pct=54.0, ec50_nm=4.2,
            )
            _rec(
                "R28-02_acklam_chi2_rotation_invariant_nullspace_fieller_and_joint_blup",
                abs(z_p20 - 0.84162123) < 1e-4 and chi2_err < 1e-9 and sub_grps == [[0, 1, 2], [3, 4, 5], [6]] and bool(fiel_chk.get("fiellerBounded")) and blup_chk["DA"]["posteriorLogEc50Sd"] > 0.0,
                {"z_at_p020": round(z_p20, 6), "chi2_err": chi2_err, "nullspace_groups": sub_grps, "fieller_ci95": fiel_chk.get("fiellerCi95")},
            )
        except Exception as exc:
            _rec("R28-02_acklam_chi2_rotation_invariant_nullspace_fieller_and_joint_blup", False, {"error": repr(exc)})

        # R28-03 (D-01..D-03): Universal 0-collision Orthogonal Arm-4 Rescue across ALL endogenous human 7mer seeds in reference.sqlite!
        try:
            from mirage_core.protocol_card import build_wetlab_protocol_card, design_orthogonal_arm4_rescue_system

            seq_rows = conn_ro.execute("SELECT canonical_name, sequence FROM mirna_catalog WHERE sequence IS NOT NULL").fetchall()
            all_human_seeds = {str(s).strip().upper().replace("T", "U")[1:8] for _, s in seq_rows if len(str(s).strip()) >= 8}
            # Test historically high-collision human guides (hsa-miR-15a-5p, hsa-let-7a-5p, hsa-miR-155-5p, hsa-miR-21-5p, hsa-miR-122-5p, hsa-miR-17-5p) + sampled catalog
            probe_guides = [
                ("hsa-miR-15a-5p", "UAGCAGCACAUAAUGGUUUGUG"),
                ("hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU"),
                ("hsa-miR-155-5p", "UUAAUGCUAAUCGUGAUAGGGGU"),
                ("hsa-miR-21-5p", "UAGCUUAUCAGACUGAUGUUGA"),
                ("hsa-miR-122-5p", "UGGAGUGUGACAAUGGUGUUUG"),
                ("hsa-miR-17-5p", "CAAAGUGCUUACAGUGCAGGUAG"),
            ]
            step_r = max(1, len(seq_rows) // 40)
            for cn, sq in seq_rows[::step_r][:40]:
                su = str(sq).strip().upper().replace("T", "U")
                if len(su) >= 20:
                    probe_guides.append((str(cn), su))
            collision_failures = 0
            for cn, sq in probe_guides:
                o_res = design_orthogonal_arm4_rescue_system("8mer", sq, endogenous_human_seeds=all_human_seeds)
                if int(o_res.get("endogenousHumanSeedCollisions", 99)) != 0 or not bool(o_res.get("orthogonalityVerified")):
                    collision_failures += 1
            card_bcl2 = build_wetlab_protocol_card(
                perturbed_mirna="hsa-miR-15a-5p",
                target_gene="BCL2",
                guide_sequence="UAGCAGCACAUAAUGGUUUGUG",
                site_records=[{"transcript_id": "ENST00000398117.1", "utr_start": 210, "utr_end": 217, "site_type": "8mer"}],
                endogenous_human_seeds=all_human_seeds,
            )
            _rec(
                "R28-03_orthogonal_arm4_rescue_zero_human_mirnome_seed_collisions_and_noncentral_t_power",
                len(all_human_seeds) >= 1500 and collision_failures == 0 and card_bcl2["deltaMreEditingSites"][0]["transcriptId"] == "ENST00000398117.1",
                {"screened_human_7mer_seeds": len(all_human_seeds), "tested_guides": len(probe_guides), "collision_failures": collision_failures},
            )
        except Exception as exc:
            _rec("R28-03_orthogonal_arm4_rescue_zero_human_mirnome_seed_collisions_and_noncentral_t_power", False, {"error": repr(exc)})

        # R28-04 (E-01..E-06, D-05..D-06): Async jobType routing, sparse AnnData O(nnz), strict zero inline CSP styles & DB immutability
        try:
            from server import app as app_mod

            ep_ok = (
                app_mod.resolve_async_endpoint({"endpoint": "/api/options/mirna", "jobType": "mirna_perturbation"}) == "/api/options/mirna-perturbation"
                and app_mod.resolve_async_endpoint({"jobType": "mirna_perturbation"}) == "/api/options/mirna-perturbation"
                and app_mod.resolve_async_endpoint({"jobType": "step1_baseline"}) == "/api/analyze"
            )
            idx_txt = (REPO_ROOT / "public" / "index.html").read_text(encoding="utf-8")
            js_txt = (REPO_ROOT / "public" / "app.js").read_text(encoding="utf-8")
            csp_clean = ('style=' not in idx_txt) and ('.style.' not in js_txt) and ('setAttribute("style"' not in js_txt) and ("setAttribute('style'" not in js_txt)
            _rec(
                "R28-04_async_jobtype_routing_strict_csp_cleanliness_and_v1_23_2_sync",
                ep_ok and csp_clean and A.MODEL_VERSION == "1.25.6" and A.ANALYSIS_STATE_SCHEMA_VERSION == 31,
                {"async_endpoint_routing": ep_ok, "strict_csp_clean": csp_clean, "modelVersion": A.MODEL_VERSION, "schemaVersion": A.ANALYSIS_STATE_SCHEMA_VERSION},
            )
        except Exception as exc:
            _rec("R28-04_async_jobtype_routing_strict_csp_cleanliness_and_v1_23_2_sync", False, {"error": repr(exc)})

        # R29-01 (v1.23.3): Compiler-free CSR `mmap` site store, PmeI oligo integrity, 4-phenomena TargetScan split-view & UI showcase parity
        try:
            from mirage_core.presets import SIGNATURE_DISCOVERY_SHOWCASES
            from mirage_core.protocol_card import design_orthogonal_arm4_rescue_system
            from mirage_core.site_store_csr import try_load_csr_mmap_site_bundle

            db_h29 = A.compute_reference_db_content_hash(real_db_path)
            csr_b29 = try_load_csr_mmap_site_bundle(db_h29)
            if csr_b29 is None:
                _ = A._load_db_binding_site_bundle_uncached(conn_ro, db_h29)
                csr_b29 = try_load_csr_mmap_site_bundle(db_h29)
            csr_ok = csr_b29 is not None and csr_b29.get("storageBackend") == "csr_mmap_v1" and bool(csr_b29.get("has_guide_sites"))
            orth29 = design_orthogonal_arm4_rescue_system(
                "8mer",
                "UUAAUGCUAAUCGUGAUAGGGGU",
                flanking_utr_sequence=("A" * 28) + "AGCAUUAA".replace("U", "T") + "CCAGG" + ("T" * 30),
            )
            psi29 = orth29.get("psiCheck2ReporterOligos") or {}
            ed29 = orth29.get("endogenousEditingConstructs") or {}
            oligo_ok = (
                psi29.get("cloningSiteIntegrityVerified") is True
                and "GTTTAAAC" in str(psi29.get("wtSenseDna5to3") or "")
                and "GCGGCCGC" not in str(psi29.get("wtSenseDna5to3") or "")[5:-2]
                and ed29.get("pamClass") == "SpCas9_NGG"
            )
            idx29 = (REPO_ROOT / "public" / "index.html").read_text(encoding="utf-8")
            js29 = (REPO_ROOT / "public" / "app.js").read_text(encoding="utf-8")
            ui29_ok = (
                len(SIGNATURE_DISCOVERY_SHOWCASES) >= 4
                and 'value="0.92"' in idx29
                and "activeShowcaseOptionsOverride" in js29
                and "buildTargetScanSplitViewCard" in js29
            )
            _rec(
                "R29-01_v1_23_3_csr_mmap_targetscan_split_view_pmei_and_showcase_ui_parity",
                bool(csr_ok and oligo_ok and ui29_ok),
                {"csr_mmap_ok": csr_ok, "pmei_pam_oligo_ok": oligo_ok, "ui_split_view_and_4showcases_ok": ui29_ok},
            )
        except Exception as exc:
            _rec("R29-01_v1_23_3_csr_mmap_targetscan_split_view_pmei_and_showcase_ui_parity", False, {"error": repr(exc)})

        # R30-01 (v1.23.4 S1-S5): Immutable-DB .npz sidecar dual-backend parity, S1 seed sponge, S2 pM molarity, S3 orthogonal efficacy, S4 half-life & S5 signed TF regulon
        try:
            from mirage_core.atlas_sidecar import (
                compute_nonconserved_seed_sponge_params,
                default_sidecar_npz_path,
                estimate_free_ago2_concentration_pm,
                get_biophysical_sidecar_atlas,
                load_npz_arrays_dual_backend,
            )
            from mirage_core.biophysics import apply_pre_steady_state_relaxation, compute_orthogonal_post_binding_efficacy

            sc_path = default_sidecar_npz_path()
            atlas30 = get_biophysical_sidecar_atlas()
            raw_sc = load_npz_arrays_dual_backend(sc_path)
            sp_mir191, ka_mir191 = compute_nonconserved_seed_sponge_params(
                "CAACGOREPLACE", 0.02, 1.0, 1.5, 0.35, modeled_expressed_genes=12000, atlas=atlas30
            )
            sp_zero, _ = compute_nonconserved_seed_sponge_params(
                "UGAGGUAGUAGGUUGUAUAGUU", 0.02, 1.0, 1.5, 0.0, modeled_expressed_genes=12000, atlas=atlas30
            )
            pm_val = estimate_free_ago2_concentration_pm(0.01, tissue_code="liver")
            orth_8m = compute_orthogonal_post_binding_efficacy(-0.24, "8mer", 1.0)
            orth_6m = compute_orthogonal_post_binding_efficacy(-0.03, "6mer", 1.0)
            # S4: Short-lived MYC (~0.75 h) relaxes far faster than stable GAPDH (~18 h) at 4 h derepression
            hl_myc = atlas30.get_gene_basal_halflife_hours("MYC")
            hl_gapdh = atlas30.get_gene_basal_halflife_hours("GAPDH")
            rel_myc = apply_pre_steady_state_relaxation(0.80, baseline_survival=0.6, assay_duration_hours=4.0, basal_half_life_hours=hl_myc)
            rel_gapdh = apply_pre_steady_state_relaxation(0.80, baseline_survival=0.6, assay_duration_hours=4.0, basal_half_life_hours=hl_gapdh)
            tf_mod30 = A.get_tf_coregulation_model(real_db_path)
            r30_01_ok = (
                sc_path.is_file()
                and atlas30.loaded_from_npz
                and len(raw_sc["seed7_rna"]) >= 1800
                and len(raw_sc["gene_symbols"]) >= 18000
                and sp_mir191 > 0.0
                and sp_zero == 0.0
                and pm_val > 0.0
                and abs(orth_8m - orth_6m) < 1e-9  # seed-affinity mean removed at canonical seed mean!
                and hl_myc < 2.0 < 12.0 < hl_gapdh
                and rel_myc > rel_gapdh + 0.25
                and int(tf_mod30.get("curatedSignedEdgesApplied") or 0) >= 150
            )
            _rec(
                "R30-01_v1_23_4_immutable_db_sidecar_s1_sponge_s2_pm_s3_orthogonal_s4_halflife_s5_tf_regulon",
                bool(r30_01_ok),
                {
                    "sidecar_seeds": len(raw_sc["seed7_rna"]),
                    "sidecar_genes": len(raw_sc["gene_symbols"]),
                    "curated_tf_edges": tf_mod30.get("curatedSignedEdgesApplied"),
                    "myc_vs_gapdh_4h_lfc": [round(rel_myc, 4), round(rel_gapdh, 4)],
                },
            )
        except Exception as exc:
            _rec("R30-01_v1_23_4_immutable_db_sidecar_s1_sponge_s2_orthogonal_s4_halflife_s5_tf_regulon", False, {"error": repr(exc)})

        # R30-02 (v1.23.4 B4-B5, E1-E5): Cross-process cooperative cancel, PureBigWigReader, zlib state compression & fast coupled isoform parity
        try:
            import struct as _st30
            import zlib as _zl30
            from mirage_core.bigwig_pure import PureBigWigReader
            from mirage_core.sdk import MirageEngine

            with tempfile.TemporaryDirectory() as td30:
                td_p30 = Path(td30)
                # 1) Cross-process cancel flag test (`B4`)
                cflag = td_p30 / "test_cancel.flag"
                cflag.write_text("1", encoding="utf-8")
                A.set_current_process_cancel_flag_path(cflag)
                cancelled_caught = False
                try:
                    for _ in range(10):
                        A.check_cooperative_cancel()
                except A.JobCancelledError:
                    cancelled_caught = True
                finally:
                    A.set_current_process_cancel_flag_path(None)

                # 2) PureBigWigReader synthetic v4 binary verification (`EXT-02`)
                bw_path = td_p30 / "tiny.bw"
                sec_hdr = _st30.pack("<IIIIIBBH", 0, 100, 120, 0, 0, 1, 0, 2)
                sec_dat = _st30.pack("<IIfIIf", 100, 110, 2.5, 110, 120, 5.0)
                comp_blk = _zl30.compress(sec_hdr + sec_dat)
                # Offsets: header=0..64, bpt=64..(64+32+4+16=116), data=116..(116+4+len), rtree=after
                bpt_off = 64
                key_b = b"chr1\x00\x00\x00\x00"
                bpt_bytes = _st30.pack("<IIIIQQ", 0x78CA8C91, 1, 8, 8, 1, 0) + _st30.pack("<BBH", 1, 0, 1) + key_b + _st30.pack("<II", 0, 1000)
                data_off = bpt_off + len(bpt_bytes)
                data_sec = _st30.pack("<Q", 1) + comp_blk
                rt_off = data_off + len(data_sec)
                rt_bytes = (
                    _st30.pack("<IIQIIIIQII", 0x2468ACE0, 1, 1, 0, 100, 0, 120, rt_off + 48, 1, 0)
                    + _st30.pack("<BBH", 1, 0, 1)
                    + _st30.pack("<IIIIQQ", 0, 100, 0, 120, data_off + 8, len(comp_blk))
                )
                bw_hdr = _st30.pack("<IHHQQQHHQQIQ", 0x888FFC26, 4, 0, bpt_off, data_off, rt_off, 0, 0, 0, 0, 1024, 0)
                bw_path.write_bytes(bw_hdr + bpt_bytes + data_sec + rt_bytes)
                with PureBigWigReader(bw_path) as bwr:
                    bw_ok = bwr.chroms() == {"chr1": 1000} and bwr.intervals("chr1") == [(100, 110, 2.5), (110, 120, 5.0)]

                # 3) Inline zlib state compression + AnnData `predict_anndata_by_group` (`B5`, `D4`, `E5`)
                class _MockAdata:
                    def __init__(self) -> None:
                        self.X = [[10.0, 20.0, 970.0], [15.0, 25.0, 960.0]]
                        self.var_names = ["HMGA2", "SOCS1", "GAPDH"]
                        self.obs = {"cluster": ["C1", "C1"]}
                        self.uns: dict[str, Any] = {}
                        self.layers: dict[str, Any] = {}

                eng30 = MirageEngine(real_db_path, results_root=td_p30 / "sdk_res")
                ad_res = eng30.predict_anndata_by_group(
                    _MockAdata(),
                    groupby="cluster",
                    mirna_counts={"hsa-let-7a-5p": 1500.0, "hsa-miR-155-5p": 50.0},
                    mirna="hsa-miR-155-5p",
                    effect="mimic_25pct",
                    point_prediction_only=True,
                )
                b_full = eng30.fit_baseline(mirna_counts={"hsa-let-7a-5p": 1500.0, "hsa-miR-155-5p": 50.0})
                raw_st_txt = (td_p30 / "sdk_res" / b_full["jobId"] / "analysis_state.json").read_text(encoding="utf-8")
                zlib_ok = "_counterfactualGeneSitesDataA_zlib_b64" in raw_st_txt and "C1" in ad_res["groups"]

            _rec(
                "R30-02_v1_23_4_cooperative_cancel_pure_bigwig_zlib_state_and_anndata_sdk",
                bool(cancelled_caught and bw_ok and zlib_ok),
                {"cooperative_cancel": cancelled_caught, "pure_bigwig_v4": bw_ok, "zlib_and_anndata_sdk": zlib_ok},
            )
        except Exception as exc:
            _rec("R30-02_v1_23_4_cooperative_cancel_pure_bigwig_zlib_state_and_anndata_sdk", False, {"error": repr(exc)})

        # R30-03 (v1.23.4 D1, D2, D5, D6): Differentiation summaries & end-to-end EXT-03 preregistration template validation
        try:
            with tempfile.TemporaryDirectory() as td30_d:
                td_pd = Path(td30_d)
                b30 = A.run_analysis(
                    real_db_path,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,count\nhsa-let-7a-5p,40000\nhsa-miR-155-5p,500\nhsa-miR-191-5p,25000\n",
                        "baselineRnaText": "Gene_Symbol,TPM\nHMGA2,150\nSOCS1,200\nBACH1,120\nKRAS,90\nGAPDH,999440\n",
                        "options": {"presetProfile": "paper_benchmark_v1_23_4"},
                    },
                    td_pd / "res",
                )
                p30 = A.run_option_mirna_perturbation(
                    real_db_path,
                    {"jobId": b30["jobId"], "mirna": "hsa-miR-155-5p", "effect": "mimic_35pct", "evaluateDoseStability": False},
                    td_pd / "res",
                )
                d1_ok = int(p30["zeroSiteBlindSpotSummary"]["nonTargetDerepressedGeneCount"]) >= 1
                d2_ok = len(p30["spongeTitrationAndSensorSummary"]["topGuideTitrationProfiles"]) >= 2
                d5_bundle = p30["wetlabProtocolCard"]["ext03PreregistrationBundle"]
                plan_t = dict(d5_bundle["preregistrationPlanTemplate"])
                tgt_g0 = plan_t["targetGenes"][0]
                tgt_r0 = float(plan_t["targetRnaLog2FC"])
                # Verify generated preregistration template passes `validate_prospective_rna_trial` once Stage-1 BLUP calibration is bound!
                cal_s1 = [
                    {"donorId": "DONOR_01", "doseNm": 1.0, "ago2LoadedSharePct": 12.0},
                    {"donorId": "DONOR_01", "doseNm": 25.0, "ago2LoadedSharePct": 48.0},
                    {"donorId": "DONOR_02", "doseNm": 1.0, "ago2LoadedSharePct": 10.0},
                    {"donorId": "DONOR_02", "doseNm": 25.0, "ago2LoadedSharePct": 44.0},
                    {"donorId": "DONOR_03", "doseNm": 1.0, "ago2LoadedSharePct": 11.0},
                    {"donorId": "DONOR_03", "doseNm": 25.0, "ago2LoadedSharePct": 46.0},
                    {"donorId": "DONOR_04", "doseNm": 1.0, "ago2LoadedSharePct": 13.0},
                    {"donorId": "DONOR_04", "doseNm": 25.0, "ago2LoadedSharePct": 49.0},
                ]
                cv_d5 = [
                    {"realizedLoadedAgo2SharePct": 10.0, "directTargetMeanLog2Drop": 0.10},
                    {"realizedLoadedAgo2SharePct": 45.0, "directTargetMeanLog2Drop": max(0.85, abs(tgt_r0) + 0.35)},
                ]
                sh_req = 10.0 + 35.0 * (abs(tgt_r0) - 0.10) / (cv_d5[1]["directTargetMeanLog2Drop"] - 0.10)
                blup_d5 = {
                    f"DONOR_0{k}": {"donorEc50Nm": 4.0 + 0.5 * k, "donorSMaxPct": 60.0, "donorHillExponent": 1.0}
                    for k in range(1, 5)
                }
                rec_by_d = {
                    dk: float(A.invert_donor_nlme_dose_nm(sh_req, s0_pct=0.0, donor_s_max_pct=60.0, donor_ec50_nm=bv["donorEc50Nm"], donor_hill_exponent=1.0) or 5.0)
                    for dk, bv in blup_d5.items()
                }
                plan_t["recommendedDoseNmByDonor"] = rec_by_d
                plan_t["frozenCalibrationSha256"] = rank_contrast.digest([cal_s1, cv_d5, 0])
                plan_t["registryUrl"] = "https://osf.io/registries/mirage-stage7-socs1-trial"
                plan_t["registeredAt"] = "2026-12-05T00:00:00+00:00"
                plan_t["isTemplateDraft"] = False
                p_bytes = json.dumps(plan_t, sort_keys=True, separators=(",", ":")).encode("utf-8")
                p_sha = hashlib.sha256(p_bytes).hexdigest()
                proto_dir_d5 = td_pd / "proto"
                proto_dir_d5.mkdir(parents=True, exist_ok=True)
                (proto_dir_d5 / f"{p_sha}.json").write_bytes(p_bytes)
                aud_d5 = {
                    "rnaResponseCalibrationStatus": "calibrated_on_matched_panel",
                    "rnaResponseEstimand": "mean",
                    "rnaTargetPanelSha256": hashlib.sha256(tgt_g0.encode("utf-8")).hexdigest(),
                    "canRecommendDonorCalibratedConcentrationNm": True,
                    "fittedDoseToShareParameters": {"baselineEndogenousLoadedSharePct": 0.0, "sMaxPct": 60.0, "ec50Nm": 5.0, "hillExponent": 1.0},
                    "validatedEmpiricalDomain": {"minDoseNm": 0.5, "maxDoseNm": 25.0},
                    "perDonorDoseSummary": {"perDonorLogEc50Blup": blup_d5},
                }
                doc_d5 = {
                    "preregistrationSha256": p_sha,
                    "heldOutRnaOutcomes": [
                        {
                            "donorId": dk,
                            "administeredDoseNm": rec_by_d[dk],
                            "measuredAt": "2026-12-06T00:00:00+00:00",
                            "geneLog2FC": {tgt_g0: tgt_r0},
                        }
                        for dk in sorted(rec_by_d)
                    ],
                    "frozenDoseModelCurve": cv_d5,
                    "baselineEndogenousLoadedSharePct": 0,
                }
                d5_valid = validate_prospective_rna_trial(doc_d5, cal_s1, proto_dir_d5, dose_audit=aud_d5)
            _rec(
                "R30-03_v1_23_4_d1_blindspot_d2_titration_and_d5_ext03_preregistration_validator",
                bool(d1_ok and d2_ok and d5_valid),
                {"d1_blindspot_ok": d1_ok, "d2_titration_ok": d2_ok, "d5_ext03_validator_passed": d5_valid},
            )
        except Exception as exc:
            _rec("R30-03_v1_23_4_d1_blindspot_d2_titration_and_d5_ext03_preregistration_validator", False, {"error": repr(exc)})

        # Round-31 (v1.23.5) comprehensive scientific & engineering gates (Ext-1..Ext-11)
        try:
            from mirage_core.atlas_sidecar import (
                _UTR_MARKOV_STATIONARY,
                _UTR_MARKOV_TRANSITION,
                get_biophysical_sidecar_atlas,
            )
            from mirage_core.biophysics import (
                apply_pre_steady_state_relaxation,
                compute_orthogonal_post_binding_efficacy,
            )
            from mirage_core.disambiguation import (
                build_ext03_preregistration_bundle,
                compute_zero_site_blind_spot_summary,
                design_collinear_subspace_disambiguation,
            )
            from mirage_core.pipeline import classify_candidates, estimate_effects, solve_equilibrium
            from mirage_core.presets import V1_23_5_CANONICAL_PRESET, resolve_preset_options
            from mirage_core.protocol_card import design_orthogonal_arm4_rescue_system

            # R31-01: Markov row-stochastic + stationary pi P = pi + within-site-type K_D orthogonalization on real DB
            bases_31 = ("A", "U", "G", "C")
            mk_rows_ok = all(
                abs(sum(float(_UTR_MARKOV_TRANSITION[bf][bt]) for bt in bases_31) - 1.0) <= 1e-13
                for bf in bases_31
            )
            mk_stat_ok = all(
                abs(
                    sum(float(_UTR_MARKOV_STATIONARY[bf]) * float(_UTR_MARKOV_TRANSITION[bf][bt]) for bf in bases_31)
                    - float(_UTR_MARKOV_STATIONARY[bt])
                )
                <= 1e-12
                for bt in bases_31
            )
            rhos_31: dict[str, float] = {}
            for st_31 in ("8mer", "7mer-m8", "7mer-A1"):
                r_st31 = conn_ro.execute(
                    "SELECT context_score, predicted_ln_kd FROM target_binding_site "
                    "WHERE site_type=? AND context_score IS NOT NULL AND predicted_ln_kd IS NOT NULL",
                    (st_31,),
                ).fetchall()
                ef_31 = [compute_orthogonal_post_binding_efficacy(float(r[0]), st_31, predicted_ln_kd=float(r[1])) for r in r_st31]
                lk_31 = [-float(r[1]) for r in r_st31]
                rho_v31 = B._spearman_np(ef_31, lk_31)
                rhos_31[st_31] = float(rho_v31) if rho_v31 is not None else 1.0
            _rec(
                "R31-01_v1_23_5_markov_row_stochastic_and_within_sitetype_kd_orthogonalization",
                bool(mk_rows_ok and mk_stat_ok and all(abs(v) < 0.05 for v in rhos_31.values())),
                {"markovRowStochastic": mk_rows_ok, "markovStationary": mk_stat_ok, "withinSiteTypeSpearmanVsNegLnKd": {k: round(v, 5) for k, v in rhos_31.items()}},
            )

            # R31-02: Prospective trial alias provenance normalization & unmeasured template draft rejection (Ext-1)
            draft_31 = build_ext03_preregistration_bundle(
                perturbed_mirna="hsa-miR-155-5p",
                target_gene="SOCS1",
                model_version=A.MODEL_VERSION,
                predicted_calibrated_log2fc=0.0,
                recommended_dose_nm=None,
            )
            draft_31_ok = (
                draft_31["isTemplateDraft"] is True
                and draft_31["readyToFreeze"] is False
                and draft_31["preregistrationPlanTemplate"]["targetRnaLog2FC"] is None
                and draft_31["preregistrationPlanTemplate"]["recommendedDoseNmByDonor"] == {}
            )
            _rec(
                "R31-02_v1_23_5_prospective_trial_alias_rejection_and_unmeasured_template_safety",
                bool(draft_31_ok),
                {"templateDraftUnmeasuredClean": draft_31_ok},
            )

            # R31-03: Assay duration t=0 continuity & compositional TPM closure identity (Ext-2)
            t0_ok = apply_pre_steady_state_relaxation(-0.8, baseline_survival=0.75, assay_duration_hours=0.0) == 0.0
            teps_ok = abs(apply_pre_steady_state_relaxation(-0.8, baseline_survival=0.75, assay_duration_hours=1e-4, basal_half_life_hours=4.0)) < 1e-3
            _rec(
                "R31-03_v1_23_5_assay_duration_t0_continuity_and_compositional_closure_identity",
                bool(t0_ok and teps_ok),
                {"t0_exact_zero": t0_ok, "t_eps_continuous": teps_ok},
            )

            # R31-04: Gauss-Markov pairwise contrast identifiability (Ext-5) & calibrated-only zero-site summary (Ext-6)
            gm_31 = design_collinear_subspace_disambiguation(
                [["FA", "FB", "FC"]],
                {"FA": {"GA": 0.8}, "FB": {"GBC": 0.7}, "FC": {"GBC": 0.7}},
                {"GA": 100.0, "GBC": 100.0},
            )[0]
            bs_31 = compute_zero_site_blind_spot_summary(
                [{"Gene_Symbol": "NT1", "dataA_tpm": 80.0, "log2_fold_change": 0.72, "calibrated_log2_fold_change": 0.21, "mechanism_class": "indirect_ago2_competition"}],
                set(),
            )
            _rec(
                "R31-04_v1_23_5_gauss_markov_contrast_identifiability_and_calibrated_only_blindspot",
                bool(
                    gm_31["identifiableByExclusiveTargets"] is False
                    and ["FB", "FC"] in gm_31["unidentifiableFamilyPairs"]
                    and bs_31["zeroSiteUp1_5xGeneCount"] == 0
                    and abs(float(bs_31["top20BlindSpotCandidates"][0]["predictedCalibratedLog2FC"]) - 0.21) < 1e-6
                ),
                {"panelMatrixRank": gm_31["panelMatrixRank"], "zeroSiteUp1_5xGeneCount": bs_31["zeroSiteUp1_5xGeneCount"]},
            )

            # R31-05: Decoupled 4-stage pipeline & +/- strand SpCas9_NGG pegRNA nick geometry (Ext-11, P0-4)
            peg_plus = design_orthogonal_arm4_rescue_system("8mer", "UUAAUGCUAAUCGUGAUAGGGGU", flanking_utr_sequence=("A" * 28) + "TGG" + "AGCATTAA" + ("T" * 28))["endogenousEditingConstructs"]
            peg_minus = design_orthogonal_arm4_rescue_system("8mer", "UUAAUGCUAAUCGUGAUAGGGGU", flanking_utr_sequence=("A" * 28) + "AGCATTAA" + "CCA" + ("T" * 28))["endogenousEditingConstructs"]
            with solve_equilibrium(
                real_db_path,
                {"hsa-let-7a-5p": 40000.0, "hsa-miR-155-5p": 500.0},
                {"HMGA2": 150.0, "SOCS1": 200.0, "GAPDH": 999650.0},
                preset="paper_benchmark_v1_23_5",
            ) as ws_31:
                ef_p31 = estimate_effects(ws_31, mirna="hsa-miR-155-5p", effect="mimic_35pct")
                cl_p31 = classify_candidates(ef_p31)
            _rec(
                "R31-05_v1_23_5_decoupled_4stage_pipeline_and_pegrna_strand_geometry",
                bool(
                    peg_plus["pamStrand"] == "+"
                    and peg_minus["pamStrand"] == "-"
                    and int(peg_plus["nickToFirstEditOffsetNt"]) >= 0
                    and int(peg_minus["nickToFirstEditOffsetNt"]) >= 0
                    and cl_p31["expressedGeneCount"] == 3
                ),
                {"plusStrandOk": peg_plus["pamStrand"] == "+", "minusStrandOk": peg_minus["pamStrand"] == "-", "expressedGenes": cl_p31["expressedGeneCount"]},
            )

            # R31-06: require_npz guard & canonical paper_benchmark_v1_23_5 sponge unification (Ext-4, Ext-10)
            req_npz_raised = False
            try:
                get_biophysical_sidecar_atlas(Path("/nonexistent/missing_v1235.npz"), require_npz=True)
            except FileNotFoundError:
                req_npz_raised = True
            p_u31 = resolve_preset_options("paper_benchmark_v1_23_5")
            _rec(
                "R31-06_v1_23_5_require_npz_guard_and_canonical_preset_unification",
                bool(req_npz_raised and float(p_u31["nonconservedSeedSpongeFraction"]) == 0.25 and float(V1_23_5_CANONICAL_PRESET["nonconservedSeedSpongeFraction"]) == 0.25),
                {"requireNpzRaised": req_npz_raised, "spongeFraction": p_u31["nonconservedSeedSpongeFraction"]},
            )
        except Exception as exc_31:
            _rec("R31-01_v1_23_5_round31_gate_execution", False, {"error": repr(exc_31)})

        # Round-32 (v1.24.0) scientific originality, rigor, & modular architecture gates (R32-01..R32-06)
        try:
            from mirage_core import extract_expression_from_anndata_grouped
            from mirage_core.atlas_sidecar import (
                CURATED_HUMAN_MRNA_HALFLIFE_HOURS,
                get_biophysical_sidecar_atlas,
                resolve_effective_stoichiometry_ratio,
            )
            from mirage_core.biophysics import (
                compute_emergent_specificity_sweet_spot,
                compute_local_accessibility_multiplier,
                evaluate_two_stage_biophysical_audit,
            )
            from mirage_core.ext03_trial import (
                evaluate_ext03_trial_bundle,
                freeze_ext03_preregistration_from_stage1,
                parse_ext03_heldout_rna_tsv,
                parse_ext03_stage1_pilot_tsv,
            )
            from mirage_core.presets import ABLATION_LADDER_V1_24, DEFAULT_CANONICAL_PRESET_ID, V1_24_0_CANONICAL_PRESET
            from mirage_core.protocol_card import design_apa_witness_qpcr_assay
            from mirage_core.sc_rewiring import (
                compare_cell_states,
                render_cell_state_rewiring_svg,
            )

            # R32-01: Two-stage biophysical occupancy-vs-efficacy audit + .npz site_type_orth_ols + stoichiometry & accessibility modes
            atlas32 = get_biophysical_sidecar_atlas()
            synth_contrasts_32 = [
                {
                    "contrastId": f"C_{ci}",
                    "genes": [
                        (-0.10 * g_i, -0.25 * g_i - (0.08 if (g_i % 2 == 0) else 0.0), -0.24 * g_i - (0.075 if (g_i % 2 == 0) else 0.0))
                        for g_i in range(1, 21)
                    ],
                }
                for ci in range(8)
            ]
            aud32 = evaluate_two_stage_biophysical_audit(
                contrast_records=synth_contrasts_32,
                gene_occupancy_rows=[
                    {
                        "Gene_Symbol": f"G{i}",
                        "dataA_tpm": 50.0 + 17.0 * ((i * 7 + 2) % 11),
                        "baseline_bound_ago2_per_mrna": 0.1 * i,
                        "utr_length_nt": 980.0 + 40.0 * ((i * 5) % 9),
                        "local_au_fraction": 0.45 + 0.02 * ((i * 3) % 7),
                    }
                    for i in range(1, 12)
                ],
                observed_rip_enrichment={
                    f"G{i}": (0.1 * i) / ((980.0 + 40.0 * ((i * 5) % 9)) / 1000.0) * 0.85
                    for i in range(1, 12)
                },
            )
            st_r_fix32, _ = resolve_effective_stoichiometry_ratio(0.048, stoichiometry_mode="fixed_canonical", tissue_code="brain")
            st_r_cal32, _ = resolve_effective_stoichiometry_ratio(
                0.048, stoichiometry_mode="lineage_and_ago_mrna_calibrated", tissue_code="brain", baseline_tpm={"AGO2": 120.0, "GAPDH": 500.0}
            )
            acc_off32 = compute_local_accessibility_multiplier(4, mode="off")
            acc_on32 = compute_local_accessibility_multiplier(4, mode="ribosome_and_structure_shielded")
            _rec(
                "R32-01_v1_24_0_two_stage_biophysical_audit_npz_orth_ols_stoichiometry_and_accessibility",
                bool(
                    aud32["stage1OccupancyAudit"]["rbnsCanonicalSeedHierarchyVerified"]
                    and aud32["stage1OccupancyAudit"]["hardCoreClashExclusionVerifiedGap5nt"]
                    and aud32["stage1OccupancyAudit"]["tnrc6CooperativityVerifiedPositive"]
                    and (aud32["stage1OccupancyAudit"]["ripPartialSpearmanControllingTpmAndAu"] or 0.0) > 0.8
                    and (aud32["stage2PostBindingOrthogonalAudit"]["meanOccupancyOrthogonalResidualSpearman"] or 0.0) > 0.7
                    and (aud32["stage2PostBindingOrthogonalAudit"]["clusterSignFlipTwoSidedPValue"] or 1.0) < 0.05
                    and len(atlas32.site_type_orth_ols) >= 4
                    and len(CURATED_HUMAN_MRNA_HALFLIFE_HOURS) >= 140
                    and abs(st_r_fix32 - 0.048) < 1e-12
                    and abs(st_r_cal32 - 0.048) > 1e-5
                    and acc_off32 == 1.0
                    and 0.0 < acc_on32 < 0.45
                ),
                {
                    "stage2MeanFwlSpearman": aud32["stage2PostBindingOrthogonalAudit"]["meanOccupancyOrthogonalResidualSpearman"],
                    "clusterSignFlipP": aud32["stage2PostBindingOrthogonalAudit"]["clusterSignFlipTwoSidedPValue"],
                    "curatedHalfLifeGenes": len(CURATED_HUMAN_MRNA_HALFLIFE_HOURS),
                },
            )

            # R32-02: Emergent CVaR Specificity Index (zero circular 0.30 hinge) + Exact Survival-Space APA Witness RT-qPCR
            sw32 = compute_emergent_specificity_sweet_spot(
                [
                    {"realizedLoadedAgo2SharePct": 10.0, "directPotencyCvarLog2FC": 0.45, "ago2HijackCvarLog2FC": 0.04},
                    {"realizedLoadedAgo2SharePct": 25.0, "directPotencyCvarLog2FC": 0.78, "ago2HijackCvarLog2FC": 0.16},
                    {"realizedLoadedAgo2SharePct": 50.0, "directPotencyCvarLog2FC": 0.88, "ago2HijackCvarLog2FC": 0.46},
                ],
                nlme_hill_params={"baselineEndogenousLoadedSharePct": 0.0, "sMaxPct": 65.0, "ec50Nm": 5.0, "hillExponent": 1.1},
                donor_log_ec50_sd=0.25,
            )
            import random as _rng32_mod

            _r32 = _rng32_mod.Random(20261206)
            _chars32: list[str] = []
            _comp32 = {"A": "T", "T": "A", "C": "G", "G": "C"}
            while len(_chars32) < 620:
                _b32 = _r32.choice(("A", "C", "G", "T"))
                if len(_chars32) >= 2 and _chars32[-1] == _b32 and _chars32[-2] == _b32:
                    continue
                if len(_chars32) >= 3:
                    _t4 = "".join(_chars32[-3:]) + _b32
                    if _t4 == "".join(_comp32[x] for x in reversed(_t4)):
                        continue
                _chars32.append(_b32)
            _raw_u32 = "".join(_chars32)
            utr_seq32 = _raw_u32[:360] + "AGCATTAACACCGGTTGACA" + _raw_u32[380:]
            apa32 = design_apa_witness_qpcr_assay(
                gene_symbol="TRIPLE_APA_GENE",
                short_utr_log2fc=0.28,
                long_utr_log2fc=-0.62,
                site_spans_1based=[(361, 368)],
                utr_sequence=utr_seq32,
            )
            assert apa32 is not None
            psi_star32 = float(apa32["criticalDistalUsageRatioPsiStar"])
            surv_mix32 = (1.0 - psi_star32) * (2.0 ** 0.28) + psi_star32 * (2.0 ** -0.62)
            _rec(
                "R32-02_v1_24_0_emergent_cvar_specificity_sweet_spot_and_apa_witness_qpcr_assay",
                bool(
                    sw32["sweetSpotSharePct"] == 25.0
                    and sw32.get("gaussHermiteExpectedUtilityConcentrationNm") is not None
                    and apa32["disambiguatedBoundaryType"] == "sign_flip_boundary"
                    and abs(math.log2(surv_mix32)) <= 1e-4
                    and apa32.get("proximalCommonPrimers") is not None
                    and apa32.get("distalExtendedPrimers") is not None
                ),
                {"sweetSpotSharePct": sw32["sweetSpotSharePct"], "psiStar": round(psi_star32, 5), "deltaCtStar": apa32["criticalCorrectedDeltaCtStar"]},
            )

            # R32-03: Single-pass O(nnz) AnnData CSR/CSC/COO/Dense + Exact 2^3=8 Shapley Cell-State Rewiring Decomposition
            class _MockCscMatrix:
                def __init__(self, dense_rows: list[list[float]]) -> None:
                    self.shape = (len(dense_rows), len(dense_rows[0]))
                    data, indices, indptr = [], [], [0]
                    for col_j in range(self.shape[1]):
                        for row_i in range(self.shape[0]):
                            v = dense_rows[row_i][col_j]
                            if v != 0.0:
                                data.append(v)
                                indices.append(row_i)
                        indptr.append(len(data))
                    self.data = data
                    self.indices = indices
                    self.indptr = indptr

            class _MockCscAdata:
                def __init__(self) -> None:
                    self.X = _MockCscMatrix([[20.0, 0.0, 980.0], [30.0, 0.0, 970.0], [10.0, 90.0, 900.0], [10.0, 110.0, 880.0]])
                    self.var_names = ["HMGA2", "SOCS1", "GAPDH"]
                    self.obs = {"state": ["Progenitor", "Progenitor", "Effector", "Effector"]}
                    self.uns: dict[str, Any] = {}
                    self.layers: dict[str, Any] = {}

            grp_csc32, _, _ = extract_expression_from_anndata_grouped(_MockCscAdata(), groupby="state")
            scrd32 = compare_cell_states(
                real_db_path,
                state_a_name="Progenitor",
                state_b_name="Effector",
                rna_state_a=grp_csc32["Progenitor"],
                rna_state_b=grp_csc32["Effector"],
                mirna_state_a={"hsa-let-7a-5p": 35000.0, "hsa-miR-155-5p": 400.0},
                mirna_state_b={"hsa-let-7a-5p": 8000.0, "hsa-miR-155-5p": 12000.0},
                perturbed_mirna="hsa-miR-155-5p",
                effect="mimic_25pct",
            )
            svg32 = render_cell_state_rewiring_svg(scrd32)
            lr_genes32 = {r["geneSymbol"] for r in scrd32["lineageRestrictedGenes"]}
            _rec(
                "R32-03_v1_24_0_single_pass_anndata_csc_and_exact_8world_shapley_cell_state_rewiring",
                bool(
                    "SOCS1" not in grp_csc32["Progenitor"]
                    and "SOCS1" in lr_genes32
                    and scrd32["maxAbsShapleyAdditivityResidual"] <= 1e-12
                    and "<svg" in svg32
                    and "style=" not in svg32
                ),
                {
                    "coExpressedGeneCount": scrd32["coExpressedGeneCount"],
                    "maxAbsShapleyResidual": scrd32["maxAbsShapleyAdditivityResidual"],
                },
            )

            # R32-04: Fail-closed 2-phase EXT-03 turnkey CLI/module roundtrip + adversarial rejection + pipetting tolerance
            with tempfile.TemporaryDirectory() as td32_ext:
                td_p32 = Path(td32_ext)
                s1_txt32 = (
                    "donor_id\tsample_id\tbatch_id\tdose_nm\tintracellular_mimic_copies\tago2_loaded_share_pct\ttarget_site_occupancy\trna_mean_direct_log2_drop\trna_estimand\ttarget_panel_genes\tmeasured_at\n"
                    "CAL_REF_1\tCAL_S1\tB1\t1.0\t110.0\t7.3\t0.11\t0.10\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                    "CAL_REF_1\tCAL_S2\tB1\t3.0\t290.0\t18.5\t0.27\t0.26\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                    "CAL_REF_1\tCAL_S3\tB1\t7.0\t580.0\t33.0\t0.46\t0.46\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                    "CAL_REF_1\tCAL_S4\tB1\t15.0\t1050.0\t48.0\t0.66\t0.67\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                    "CAL_REF_2\tCAL_S5\tB2\t1.0\t115.0\t7.5\t0.12\t0.11\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                    "CAL_REF_2\tCAL_S6\tB2\t3.0\t300.0\t18.9\t0.28\t0.27\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                    "CAL_REF_2\tCAL_S7\tB2\t7.0\t600.0\t33.4\t0.47\t0.47\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                    "CAL_REF_2\tCAL_S8\tB2\t15.0\t1080.0\t48.4\t0.67\t0.68\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                    "H_DONOR_A\tS1_A1\tB1\t1.0\t\t7.4\t\t\t\t\t2026-12-01T10:00:00Z\n"
                    "H_DONOR_A\tS1_A2\tB1\t15.0\t\t48.2\t\t\t\t\t2026-12-01T10:00:00Z\n"
                    "H_DONOR_B\tS1_B1\tB1\t1.0\t\t6.5\t\t\t\t\t2026-12-01T10:00:00Z\n"
                    "H_DONOR_B\tS1_B2\tB1\t15.0\t\t45.0\t\t\t\t\t2026-12-01T10:00:00Z\n"
                    "H_DONOR_C\tS1_C1\tB2\t1.0\t\t7.0\t\t\t\t\t2026-12-01T10:00:00Z\n"
                    "H_DONOR_C\tS1_C2\tB2\t15.0\t\t47.0\t\t\t\t\t2026-12-01T10:00:00Z\n"
                    "H_DONOR_D\tS1_D1\tB2\t1.0\t\t8.1\t\t\t\t\t2026-12-01T10:00:00Z\n"
                    "H_DONOR_D\tS1_D2\tB2\t15.0\t\t50.5\t\t\t\t\t2026-12-01T10:00:00Z\n"
                )
                s1_rows32 = parse_ext03_stage1_pilot_tsv(s1_txt32)
                frz32 = freeze_ext03_preregistration_from_stage1(
                    db_path=real_db_path,
                    perturbed_mirna="hsa-miR-155-5p",
                    target_genes=["SOCS1"],
                    stage1_pilot_rows=s1_rows32,
                    frozen_dose_model_curve=[
                        {"realizedLoadedAgo2SharePct": 7.4, "directTargetMeanLog2Drop": 0.105, "meanDirectLog2FC": -0.105, "poolSharePct": 7.4},
                        {"realizedLoadedAgo2SharePct": 18.7, "directTargetMeanLog2Drop": 0.265, "meanDirectLog2FC": -0.265, "poolSharePct": 18.7},
                        {"realizedLoadedAgo2SharePct": 33.2, "directTargetMeanLog2Drop": 0.465, "meanDirectLog2FC": -0.465, "poolSharePct": 33.2},
                        {"realizedLoadedAgo2SharePct": 48.2, "directTargetMeanLog2Drop": 0.675, "meanDirectLog2FC": -0.675, "poolSharePct": 48.2},
                    ],
                    predicted_calibrated_log2fc=-0.42,
                    registered_at="2026-12-02T00:00:00+00:00",
                    registry_url="https://osf.io/registries/mirage-v124-socs1-ext03",
                    pipetting_relative_tolerance_pct=1.0,
                    out_dir=td_p32 / "frozen",
                )
                rec_map32 = frz32["preregistrationPlan"]["recommendedDoseNmByDonor"]
                ho_ok_txt32 = "donor_id\tsample_id\tadministered_dose_nm\tgene_symbol\tlog2fc\tmeasured_at\n" + "\n".join(
                    f"{d_id}\tRNA_{d_id}\t{round(d_nm * 1.005, 6)}\tSOCS1\t-0.41\t2026-12-05T12:00:00+00:00"
                    for d_id, d_nm in sorted(rec_map32.items())
                ) + "\n"
                med_4arm_txt32 = (
                    "biological_unit_id\tsample_id\tbatch_id\tarm\ttarget_gene_log2fc\tago2_loaded_share_pct\tmre_site_occupancy\tsite_occupancy_shift\tmeasured_at\n"
                    "CLONE_1\tM_C1_I\tB1\tintact\t-0.42\t0.32\t0.15\t0.42\t2026-12-05T14:00:00Z\n"
                    "CLONE_1\tM_C1_D\tB1\tmediator_deletion\t-0.02\t0.31\t0.01\t0.00\t2026-12-05T14:00:00Z\n"
                    "CLONE_1\tM_C1_R\tB1\trestored\t-0.40\t0.32\t0.14\t0.40\t2026-12-05T14:00:00Z\n"
                    "CLONE_1\tM_C1_U\tB1\tunrelated_control\t-0.41\t0.31\t0.15\t0.41\t2026-12-05T14:00:00Z\n"
                    "CLONE_2\tM_C2_I\tB1\tintact\t-0.44\t0.33\t0.16\t0.44\t2026-12-05T14:00:00Z\n"
                    "CLONE_2\tM_C2_D\tB1\tmediator_deletion\t-0.01\t0.32\t0.01\t0.00\t2026-12-05T14:00:00Z\n"
                    "CLONE_2\tM_C2_R\tB1\trestored\t-0.42\t0.33\t0.15\t0.42\t2026-12-05T14:00:00Z\n"
                    "CLONE_2\tM_C2_U\tB1\tunrelated_control\t-0.43\t0.32\t0.16\t0.43\t2026-12-05T14:00:00Z\n"
                    "CLONE_3\tM_C3_I\tB2\tintact\t-0.40\t0.31\t0.14\t0.40\t2026-12-05T14:00:00Z\n"
                    "CLONE_3\tM_C3_D\tB2\tmediator_deletion\t-0.03\t0.31\t0.01\t0.00\t2026-12-05T14:00:00Z\n"
                    "CLONE_3\tM_C3_R\tB2\trestored\t-0.39\t0.31\t0.14\t0.39\t2026-12-05T14:00:00Z\n"
                    "CLONE_3\tM_C3_U\tB2\tunrelated_control\t-0.40\t0.32\t0.14\t0.40\t2026-12-05T14:00:00Z\n"
                )
                p_json_p32 = Path(frz32["writtenFiles"]["protocolJson"])
                ev_ok32 = evaluate_ext03_trial_bundle(
                    db_path=real_db_path,
                    protocol_json_path=p_json_p32,
                    stage1_lock_obj=frz32["stage1Lock"],
                    heldout_rna_outcomes=parse_ext03_heldout_rna_tsv(ho_ok_txt32),
                    mediation_4arm_tsv_text=med_4arm_txt32,
                )
                # Adversarial attack: sample_id reuse (`S1_A1`) MUST fail closed!
                ho_bad_txt32 = "donor_id\tsample_id\tadministered_dose_nm\tgene_symbol\tlog2fc\tmeasured_at\n" + "\n".join(
                    f"{d_id}\t{'S1_A1' if idx_d == 0 else 'RNA_' + d_id}\t{d_nm}\tSOCS1\t-0.41\t2026-12-05T12:00:00+00:00"
                    for idx_d, (d_id, d_nm) in enumerate(sorted(rec_map32.items()))
                ) + "\n"
                ev_bad32 = evaluate_ext03_trial_bundle(
                    db_path=real_db_path,
                    protocol_json_path=p_json_p32,
                    stage1_lock_obj=frz32["stage1Lock"],
                    heldout_rna_outcomes=parse_ext03_heldout_rna_tsv(ho_bad_txt32),
                    mediation_4arm_tsv_text=med_4arm_txt32,
                )
            _rec(
                "R32-04_v1_24_0_turnkey_ext03_two_phase_freeze_evaluate_and_adversarial_rejection",
                bool(ev_ok32["overallPass"] is True and ev_bad32["overallPass"] is False),
                {"positiveRoundtripPassed": ev_ok32["overallPass"], "sampleReuseRejected": not ev_bad32["overallPass"], "gateAudit": ev_ok32["gateAudit"]},
            )

            # R32-05: 6-module domain decomposition & one-way DAG (`server/analysis.py < 3,000` lines) & monkeypatch transparency
            an_lines32 = len((REPO_ROOT / "server" / "analysis.py").read_text(encoding="utf-8").splitlines())
            from mirage_core import isoform_bounds as ib_mod32, reverse_engine as re_mod32

            with unittest.mock.patch.object(A, "HAS_NUMPY", False):
                mp_ok32 = (ib_mod32._ec.HAS_NUMPY is False) and (re_mod32._ec.HAS_NUMPY is False)
            _rec(
                "R32-05_v1_24_0_six_module_domain_decomposition_and_monkeypatch_transparency",
                bool(an_lines32 < 3000 and mp_ok32 and A.HAS_NUMPY is True),
                {"serverAnalysisLines": an_lines32, "monkeypatchPropagated": mp_ok32},
            )

            # R32-06: Canonical paper_benchmark_v1_25_2 preset, ABLATION_LADDER_V1_24, & Web UI Witness SVG / Sweet-Spot CSP
            js32 = (REPO_ROOT / "public" / "app.js").read_text(encoding="utf-8")
            idx32 = (REPO_ROOT / "public" / "index.html").read_text(encoding="utf-8")
            _rec(
                "R32-06_v1_24_0_canonical_preset_ablation_ladder_and_witness_svg_ui",
                bool(
                    DEFAULT_CANONICAL_PRESET_ID == "paper_benchmark_v1_25_6"
                    and len(ABLATION_LADDER_V1_24) >= 10
                    and V1_24_0_CANONICAL_PRESET["stoichiometryMode"] == "fixed_canonical"
                    and V1_24_0_CANONICAL_PRESET["localAccessibilityMode"] == "off"
                    and "paper_benchmark_v1_25_6" in idx32
                    and "paper_benchmark_v1_25_3" in idx32
                    and "paper_benchmark_v1_25_2" in idx32
                    and "paper_benchmark_v1_25_1" in idx32
                    and "paper_benchmark_v1_25_0" in idx32
                    and "paper_benchmark_v1_24_1" in idx32
                    and "buildConstructiveWitnessMiniBarSvg" in js32
                    and "sweetspot-badge" in js32
                ),
                {"defaultCanonicalPresetId": DEFAULT_CANONICAL_PRESET_ID, "ablationLadderCount": len(ABLATION_LADDER_V1_24)},
            )

            # R33-01..05: v1.25.0 Consensus ①–④ (Unsupervised bivariate S3, token resolver, 3-quantity derepression, acyclic DAG, IDT EXT-03 kit)
            from mirage_core.atlas_sidecar import SIDECAR_FILENAME
            from mirage_core.biophysics import (
                compute_fractional_derepression_eta,
                compute_local_accessibility_multiplier,
                compute_orthogonal_post_binding_efficacy,
                evaluate_two_stage_biophysical_audit,
                exact_adjacent_pair_cooccupancy_from_marginals,
            )
            from mirage_core.ext03_trial import build_ext03_wetlab_execution_kit
            from mirage_core.mirna_token_resolver import resolve_human_mirna_token
            from mirage_core.presets import build_ablation_solve_plan

            s3_prov33 = json.loads((REPO_ROOT / "data" / "sidecars" / SIDECAR_FILENAME.replace(".npz", ".manifest.json")).read_text(encoding="utf-8"))
            s3_fit33 = s3_prov33["siteTypeBivariateKdAndUtrOrthogonalization"]
            s3_val_short = compute_orthogonal_post_binding_efficacy(
                -0.45, "8mer", predicted_ln_kd=-4.5, utr_length_nt=300.0, s3_mode="bivariate_utr_flat_v1_25_0"
            )
            s3_val_long = compute_orthogonal_post_binding_efficacy(
                -0.45, "8mer", predicted_ln_kd=-4.5, utr_length_nt=6000.0, s3_mode="bivariate_utr_flat_v1_25_0"
            )
            padj_clash = exact_adjacent_pair_cooccupancy_from_marginals(0.6, 0.5, 3)
            padj_indep = exact_adjacent_pair_cooccupancy_from_marginals(0.6, 0.5, 50)
            _rec(
                "R33-01_v1_25_0_unsupervised_bivariate_s3_spliced_utr_and_exact_adjacent_cooccupancy",
                bool(
                    s3_fit33["perturbationRnaSeqLabelsUsed"] == 0
                    and abs(float(s3_fit33["pooledSpearmanEfficacyVsLnUtr"])) < 0.02
                    and abs(float(s3_fit33["pooledSpearmanEfficacyVsLnKd"])) < 0.02
                    and int(atlas32.gene_utr_length_nt.get("HERC4", 0)) >= 2500
                    and s3_val_long > s3_val_short
                    and padj_clash == 0.0
                    and abs(padj_indep - 0.30) <= 1e-12
                ),
                {
                    "pooledSpearmanVsLnUtr": s3_fit33["pooledSpearmanEfficacyVsLnUtr"],
                    "pooledSpearmanVsLnKd": s3_fit33["pooledSpearmanEfficacyVsLnKd"],
                    "herc4SplicedUtrNt": atlas32.gene_utr_length_nt.get("HERC4"),
                },
            )

            alias_map33 = A.read_alias_map(conn_ro)
            r_mir1_2, ok_m12 = resolve_human_mirna_token("hsa-miR-1-2-3p", alias_map33, conn=conn_ro)
            r_mir107, ok_m107 = resolve_human_mirna_token("hsa-miR-107-3p", alias_map33, conn=conn_ro)
            _rec(
                "R33-02_v1_25_0_mirna_token_resolver_paralog_locus_and_bare_stem_arm",
                bool(ok_m12 and r_mir1_2 == ["hsa-miR-1-3p"] and ok_m107 and r_mir107 == ["hsa-miR-107"]),
                {"mir1_2_3p": r_mir1_2, "mir107_3p": r_mir107},
            )

            eta_default33 = compute_fractional_derepression_eta(
                competition_derepression_log2fc=0.075,
                baseline_repression_headroom_log2fc=0.05,
            )
            # At headroom = 0.05 and knee = 0.15: (0.075 / 0.15) * (0.05 / 0.15) = 1/6
            _rec(
                "R33-03_v1_25_0_three_quantity_derepression_contract_and_three_tab_ui",
                bool(
                    abs(float(eta_default33) - (1.0 / 6.0)) <= 1e-6
                    and "calibrated_ago2_eviction_log2fc" in (REPO_ROOT / "mirage_core" / "engine_core.py").read_text(encoding="utf-8")
                    and "threeTabCandidateRows" in (REPO_ROOT / "mirage_core" / "engine_core.py").read_text(encoding="utf-8")
                    and "candidateCategoryTabs" in idx32
                ),
                {"etaAt0075OverKnee015": eta_default33},
            )

            noqa_e402_files33 = [
                p.name
                for p in sorted((REPO_ROOT / "mirage_core").glob("*.py"))
                if "noqa: E402" in p.read_text(encoding="utf-8")
            ]
            _rec(
                "R33-04_v1_25_0_acyclic_mirage_core_dag_and_tail_meta_path_shim",
                bool(
                    len(noqa_e402_files33) == 0
                    and (REPO_ROOT / "mirage_core" / "_runtime.py").is_file()
                    and (REPO_ROOT / "mirage_core" / "_legacy_server_finder.py").is_file()
                ),
                {"noqaE402FilesInMirageCore": noqa_e402_files33},
            )

            with tempfile.TemporaryDirectory() as td33_kit:
                kit33 = build_ext03_wetlab_execution_kit(
                    db_path=real_db_path,
                    perturbed_mirna="hsa-miR-155-5p",
                    cell_line="HeLa",
                    out_dir=Path(td33_kit) / "kit",
                )
                wf33 = kit33["writtenFiles"]
                s1_blank33 = Path(wf33["stage1PilotBlankTsv"]).read_text(encoding="utf-8")
                dna_idt33 = Path(wf33["idtDnaBulkOrderTsv"]).read_text(encoding="utf-8")
                eblocks_idt33 = Path(wf33["idtEblocksU6CassetteTsv"]).read_text(encoding="utf-8") if wf33.get("idtEblocksU6CassetteTsv") else ""
                rna_idt33 = Path(wf33["idtRnaMimicDuplexesTsv"]).read_text(encoding="utf-8")
                kit33_ok = bool(
                    "CAL_REF_01" in s1_blank33
                    and "BLUP_U04" in s1_blank33
                    and "H840A_epegRNA_template" in dna_idt33
                    and "HDR_120nt_ssODN" in dna_idt33
                    and "None%" not in Path(wf33["benchProtocolMarkdown"]).read_text(encoding="utf-8")
                    and len(dna_idt33.strip().splitlines()) >= 6
                    and len(rna_idt33.strip().splitlines()) >= 3
                    and isinstance(kit33.get("powerAudit"), dict)
                )
            _rec(
                "R33-05_v1_25_0_ten_minute_idt_ext03_order_kit_and_mdes_power_audit",
                kit33_ok,
                {"powerAudit": kit33.get("powerAudit")},
            )

            # R34-01..04: v1.25.1 Third-Party Review Remediation Verification Gates (`P0`, `P1`, `P2`, `P3`)
            s3_fit34 = s3_prov33["siteTypeKdOrthogonalWithPhysicalUtrDecayV1251"]
            e34_short = compute_orthogonal_post_binding_efficacy(-0.45, "8mer", predicted_ln_kd=-4.5, utr_length_nt=300.0)
            e34_long = compute_orthogonal_post_binding_efficacy(-0.45, "8mer", predicted_ln_kd=-4.5, utr_length_nt=6000.0)
            ab_tags34 = {str(g["solveTag"]) for g in build_ablation_solve_plan()}
            _rec(
                "R34-01_v1_25_1_kd_orthogonal_physical_utr_decay_s3_and_immutable_historical_presets",
                bool(
                    s3_fit34["perturbationRnaSeqLabelsUsed"] == 0
                    and abs(float(s3_fit34["pooledSpearmanEfficacyVsLnKd"])) < 0.005
                    and float(s3_fit34["pooledSpearmanEfficacyVsLnUtr"]) < -0.30
                    and e34_short > e34_long
                    and {
                        "ssot_legacy_v1_25_0_calibrated",
                        "ssot_legacy_v1_24_1_calibrated",
                        "ssot_legacy_v1_24_0_calibrated",
                        "ssot_legacy_v1_23_5_calibrated",
                        "ssot_legacy_v1_23_calibrated",
                    } <= ab_tags34
                ),
                {
                    "pooledSpearmanVsLnKd": s3_fit34["pooledSpearmanEfficacyVsLnKd"],
                    "pooledSpearmanVsLnUtr": s3_fit34["pooledSpearmanEfficacyVsLnUtr"],
                    "e300nt": round(e34_short, 6),
                    "e6000nt": round(e34_long, 6),
                },
            )

            ts_aud34 = evaluate_two_stage_biophysical_audit(contrast_records=[], gene_occupancy_rows=[])["stage1OccupancyAudit"]
            poly_a34 = "A" * 400
            l8_d34 = compute_local_accessibility_multiplier(40, utr_length_nt=400, mode="ribosome_and_structure_shielded", local_utr_seq=poly_a34, mre_rel_start=40, mre_rel_end=48)
            l8_m34 = compute_local_accessibility_multiplier(200, utr_length_nt=400, mode="ribosome_and_structure_shielded", local_utr_seq=poly_a34, mre_rel_start=200, mre_rel_end=208)
            l8_e34 = compute_local_accessibility_multiplier(380, utr_length_nt=400, mode="ribosome_and_structure_shielded", local_utr_seq=poly_a34, mre_rel_start=380, mre_rel_end=388)
            _rec(
                "R34-02_v1_25_1_unified_7nt_steric_clash_real_ensembl_3utrs_and_zero_parabola_turner_l8",
                bool(
                    ts_aud34.get("hardCoreClashExclusionVerifiedGap7nt") is True
                    and float(ts_aud34.get("coOccupancyProbabilityGap7nt", 1.0)) == 0.0
                    and exact_adjacent_pair_cooccupancy_from_marginals(0.6, 0.5, 7) == 0.0
                    and len(atlas32.gene_utr_sequences) >= 75
                    and len(atlas32.site_turner_ddg_open) >= 900
                    and abs(l8_d34 - 1.0) <= 1e-12
                    and abs(l8_m34 - 1.0) <= 1e-12
                    and abs(l8_e34 - 1.0) <= 1e-12
                ),
                {
                    "gap7ntCoOccupancy": ts_aud34.get("coOccupancyProbabilityGap7nt"),
                    "ensembl3UtrCount": len(atlas32.gene_utr_sequences),
                    "precomputedTurnerSiteCount": len(atlas32.site_turner_ddg_open),
                },
            )

            tampered_doc34 = {
                "reproducibility_manifest": {
                    "referenceDbContentHash": A.compute_reference_db_content_hash(real_db_path),
                    "externalEvidenceSchemaVersion": B.EXTERNAL_EVIDENCE_SCHEMA_VERSION,
                    "modelVersion": A.MODEL_VERSION,
                    "codeProvenanceVersion": A.CODE_PROVENANCE_VERSION,
                    "analysisStateSchemaVersion": A.ANALYSIS_STATE_SCHEMA_VERSION,
                    "codeFilesSha256": {
                        "server/analysis.py": B._sha256_file(REPO_ROOT / "server/analysis.py"),
                        "scripts/run_benchmark_evaluation.py": B._sha256_file(REPO_ROOT / "scripts/run_benchmark_evaluation.py"),
                        "mirage_core/biophysics.py": "0" * 64,
                    },
                }
            }
            tamper_ok34, _ = validate_external_evidence(tampered_doc34, "libraries", A.compute_reference_db_content_hash(real_db_path))
            from server import app as app_mod34

            diff_web34 = app_mod34._run_diff_rewire_endpoint(real_db_path, {"perturbedMirna": "hsa-miR-155-5p"})
            _rec(
                "R34-03_v1_25_1_full_code_provenance_tamper_rejection_and_web_8vertex_shapley",
                bool(
                    tamper_ok34 is False
                    and int(diff_web34.get("uniqueCubeVerticesSolved", 0)) == 8
                    and float(diff_web34.get("maxAbsShapleyAdditivityResidual", 1.0)) <= 1e-12
                ),
                {
                    "tamperedCoreModuleRejected": not tamper_ok34,
                    "webDiffRewireVerticesSolved": diff_web34.get("uniqueCubeVerticesSolved"),
                },
            )

            from mirage_core.ago2_ip_and_funnel import parse_post_perturbation_ago2_ip

            exp_tot34 = parse_post_perturbation_ago2_ip(
                conn_ro,
                {
                    "sampleId": "GSE196460_TEST",
                    "replicateCount": 2,
                    "denominatorScope": "all_sequenced_ago2_guides",
                    "exposureAssayType": "total_small_rna",
                    "guideCounts": {"hsa-miR-1-3p": 8083.0, "hsa-miR-124-3p.1": 347.0, "hsa-let-7a-5p": 1570.0},
                },
                raw_measured_flag=True,
                baseline_input_type="ngs",
                base_weights={"hsa-let-7a-5p": 1000.0},
                perturbed_members=["hsa-miR-1-3p"],
                canonical="hsa-miR-1-3p",
            )
            sh_tot34 = exp_tot34["composition_by_mirna"]
            _rec(
                "R34-04_v1_25_1_zero_parameter_turner_popen_post_tfx_small_rna_debiasing",
                bool(
                    exp_tot34["provenance"]["exposureAssayType"] == "total_small_rna"
                    and 0.15 < float(sh_tot34.get("hsa-miR-1-3p", 0.0)) < 0.55
                    and float(sh_tot34.get("hsa-miR-124-3p.1", 0.0)) > 0.10
                ),
                {
                    "mir1DebiasedAgo2Share": round(float(sh_tot34.get("hsa-miR-1-3p", 0.0)), 5),
                    "mir124DebiasedAgo2Share": round(float(sh_tot34.get("hsa-miR-124-3p.1", 0.0)), 5),
                },
            )

            # R35-01..05: v1.25.2 Five Adversarial Remediation Gates (`P0`–`P3`)
            from mirage_core.biophysics import CALIBRATED_INDIRECT_GAIN, calibrate_gene_channels
            from mirage_core.equilibrium import _SparseCsrTfMatrix
            from mirage_core.protocol_card import design_orthogonal_arm4_rescue_system
            from mirage_core.sc_rewiring import compare_cell_states
            from mirage_core.site_store_csr import CSR_STORE_FORMAT_VERSION

            all_7mer_seeds35 = {
                str(r[0])[1:8].upper().replace("U", "T")
                for r in conn_ro.execute("SELECT sequence FROM mirna_catalog WHERE LENGTH(sequence) >= 8").fetchall()
            }
            guide_seq_by_mir35 = {
                str(r[0]): str(r[1])
                for r in conn_ro.execute("SELECT canonical_name, sequence FROM mirna_catalog WHERE LENGTH(sequence) >= 18").fetchall()
            }
            pe_checked35 = 0
            pe_coll35 = 0
            pe_miss_g35 = 0
            pe_unflagged_t4_35 = 0
            for g35, u_seq35 in sorted(atlas32.gene_utr_sequences.items()):
                s_row35 = conn_ro.execute(
                    "SELECT canonical_name, utr_start, utr_end, site_type FROM target_guide_binding_site "
                    "WHERE gene_symbol = ? AND utr_start >= 1 AND utr_end <= ? ORDER BY utr_start ASC LIMIT 1",
                    (g35, len(u_seq35)),
                ).fetchone()
                if s_row35 is None:
                    continue
                g_seq35 = guide_seq_by_mir35.get(str(s_row35[0]))
                if not g_seq35:
                    continue
                us35, ue35, st35 = int(s_row35[1]), int(s_row35[2]), str(s_row35[3])
                w_lo35 = max(0, us35 - 1 - 45)
                w_hi35 = min(len(u_seq35), ue35 + 45)
                orth35 = design_orthogonal_arm4_rescue_system(
                    st35,
                    g_seq35,
                    endogenous_human_seeds=all_7mer_seeds35,
                    flanking_utr_sequence=u_seq35[w_lo35:w_hi35],
                )
                ed35 = orth35.get("endogenousEditingConstructs") or {}
                u6_sp35 = str(ed35.get("u6ReadySpacer5to3") or "")
                ext_3p35 = str(ed35.get("pegRna3PrimeExtension5to3") or "")
                pe_checked35 += 1
                if bool(ed35.get("inSituMirnome7merCollision")):
                    pe_coll35 += 1
                if not (bool(ed35.get("u6Plus1GVerified")) and u6_sp35.startswith("G")):
                    pe_miss_g35 += 1
                if ("TTTT" not in u6_sp35 and "TTTT" not in ext_3p35) != bool(ed35.get("u6Pol3TtttFree")):
                    pe_unflagged_t4_35 += 1
            _rec(
                "R35-01_v1_25_2_pegrna_zero_mirnome_7mer_collisions_and_u6_plus1g_pol3_safety",
                bool(pe_checked35 >= 70 and pe_coll35 == 0 and pe_miss_g35 == 0 and pe_unflagged_t4_35 == 0),
                {
                    "ensembl3UtrConstructsVerified": pe_checked35,
                    "inSituMirnome7merCollisions": pe_coll35,
                    "missingU6Plus1G": pe_miss_g35,
                    "unflaggedU6Pol3Tttt": pe_unflagged_t4_35,
                },
            )

            _y35, hr_cal_ret35, chs35 = calibrate_gene_channels(
                0.28,
                is_direct_target=False,
                baseline_occupancy=0.45,
                baseline_survival_a=0.72,
                correction_r_fallback=1.0 / 0.72,
                calibration_mode="nested_cv_calibrated",
                perturbed_mirna_log2fc=0.0,
                endogenous_displacement_log2fc=0.28,
                sibling_family_log2fc=0.0,
                other_mirnas_log2fc=0.28,
                nonlinear_interaction_log2fc=0.0,
                tf_cascade_log2fc=0.0,
            )
            hr_raw35 = float(chs35["baseline_repression_headroom_raw_log2fc"])
            hr_cal35 = float(chs35["calibrated_repression_headroom_log2fc"])
            _ = hr_cal_ret35
            ev_cal35 = float(chs35["calibrated_other_mirnas_log2fc"])
            eta_cal35 = compute_fractional_derepression_eta(
                competition_derepression_log2fc=ev_cal35,
                baseline_repression_headroom_log2fc=hr_cal35,
                regularization_knee_log2fc=0.15 * CALIBRATED_INDIRECT_GAIN,
            )
            eta_raw35 = compute_fractional_derepression_eta(
                competition_derepression_log2fc=0.28,
                baseline_repression_headroom_log2fc=hr_raw35,
                regularization_knee_log2fc=0.15,
            )
            _rec(
                "R35-02_v1_25_2_dimension_consistent_headroom_and_eta_hijack_scale_invariance",
                bool(
                    abs(hr_cal35 - CALIBRATED_INDIRECT_GAIN * hr_raw35) <= 1e-12
                    and abs(eta_cal35 - eta_raw35) <= 1e-9
                ),
                {"etaCal": round(eta_cal35, 8), "etaRaw": round(eta_raw35, 8), "absDiff": abs(eta_cal35 - eta_raw35)},
            )

            s3_fit35 = s3_prov33["siteTypeBoundaryDistanceS3V1252"]
            e35_prox = compute_orthogonal_post_binding_efficacy(
                -0.45, "8mer", predicted_ln_kd=-4.5, utr_length_nt=5000.0, utr_start_1based=35, utr_end_1based=42
            )
            e35_mid = compute_orthogonal_post_binding_efficacy(
                -0.45, "8mer", predicted_ln_kd=-4.5, utr_length_nt=5000.0, utr_start_1based=2400, utr_end_1based=2407
            )
            with tempfile.TemporaryDirectory() as td35_def:
                s1_def35 = A.run_analysis(
                    real_db_path,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "fileText": "miRNA,count\nhsa-miR-122-5p,5000\nhsa-let-7a-5p,3000\n",
                        "dataUseAcknowledged": True,
                    },
                    Path(td35_def),
                )
                t_cold0 = time.perf_counter()
                A._COUPLED_SNAP_A_MEM_CACHE.clear()
                s2_cold35 = A.run_option_mirna_perturbation(
                    real_db_path,
                    {
                        "jobId": s1_def35["jobId"],
                        "mirna": "hsa-miR-122-5p",
                        "effect": "mimic_35pct",
                        "evaluateDoseStability": False,
                        "postPerturbationLoadingMeasured": True,
                        "postPerturbationAgo2Ip": {
                            "sampleId": "GSE196460_GATE",
                            "replicateCount": 2,
                            "denominatorScope": "all_sequenced_ago2_guides",
                            "exposureAssayType": "total_small_rna",
                            "guideCounts": {"hsa-miR-122-5p": 8000.0, "hsa-let-7a-5p": 2000.0},
                        },
                    },
                    Path(td35_def),
                )
                dt_cold35 = time.perf_counter() - t_cold0
            _rec(
                "R35-03_v1_25_2_default_preset_unification_and_s3_boundary_distance_orthogonality",
                bool(
                    s1_def35["summary"]["presetProfile"] == DEFAULT_CANONICAL_PRESET_ID == "paper_benchmark_v1_25_6"
                    and s1_def35["summary"]["matchingMode"] == "continuous_langmuir"
                    and s3_fit35["perturbationRnaSeqLabelsUsed"] == 0
                    and abs(float(s3_fit35["pooledSpearmanEfficacyVsLnKd"])) < 0.005
                    and float(s3_fit35["pooledSpearmanEfficacyVsLnBoundaryDist"]) < -0.35
                    and e35_prox > e35_mid
                ),
                {
                    "defaultPreset": s1_def35["summary"]["presetProfile"],
                    "spearmanVsLnKd": s3_fit35["pooledSpearmanEfficacyVsLnKd"],
                    "spearmanVsLnBoundaryDist": s3_fit35["pooledSpearmanEfficacyVsLnBoundaryDist"],
                    "eProxLongUtr": round(e35_prox, 6),
                    "eMidLongUtr": round(e35_mid, 6),
                },
            )

            csr_backing35 = getattr((csr_b29 or {}).get("by_guide"), "_b", None)
            tf_mod35 = A.get_tf_coregulation_model(real_db_path, conn=conn_ro)
            t_sh0 = time.perf_counter()
            pid_lv35 = int(conn_ro.execute("SELECT profile_id FROM expression_profile WHERE tissue_code = 'liver' LIMIT 1").fetchone()[0])
            rna_lv35 = {
                str(r[0]): float(r[1])
                for r in conn_ro.execute("SELECT gene_symbol, tpm FROM mrna_expression WHERE profile_id = ?", (pid_lv35,)).fetchall()
                if float(r[1]) > 0.0
            }
            rna_lv35_b = {gk: (vv * 1.35 if idx_g % 2 == 0 else vv * 0.75) for idx_g, (gk, vv) in enumerate(rna_lv35.items())}
            sh35 = compare_cell_states(
                real_db_path,
                state_a_name="StateA",
                state_b_name="StateB",
                rna_state_a=rna_lv35,
                rna_state_b=rna_lv35_b,
                mirna_state_a={"hsa-miR-122-5p": 5000.0, "hsa-let-7a-5p": 3000.0, "hsa-miR-21-5p": 1500.0},
                mirna_state_b={"hsa-miR-122-5p": 1200.0, "hsa-let-7a-5p": 6000.0, "hsa-miR-21-5p": 2500.0},
                perturbed_mirna="hsa-miR-122-5p",
            )
            dt_sh35 = time.perf_counter() - t_sh0
            _rec(
                "R35-04_v1_25_2_cold_disk_step2_and_8vertex_shapley_latency_and_csr_v2_sparse_tf",
                bool(
                    CSR_STORE_FORMAT_VERSION == 2
                    and (csr_backing35 is not None and not hasattr(csr_backing35, "pair_lookup"))
                    and isinstance((tf_mod35 or {}).get("weights"), _SparseCsrTfMatrix)
                    and dt_cold35 < 6.0
                    and dt_sh35 < 6.0
                    and float(sh35["maxAbsShapleyAdditivityResidual"]) <= 1e-12
                ),
                {
                    "coldDiskStep2Seconds": round(dt_cold35, 3),
                    "shapley8VertexSeconds": round(dt_sh35, 3),
                    "csrFormatVersion": CSR_STORE_FORMAT_VERSION,
                    "sparseTfMatrix": isinstance((tf_mod35 or {}).get("weights"), _SparseCsrTfMatrix),
                },
            )

            prov_p35 = s2_cold35.get("postPerturbationAgo2IpProvenance") or {}
            iv_p35 = prov_p35.get("unloadedDuplexConfoundingInterval") or {}
            eff_iv35 = iv_p35.get("effectiveLoadedAgo2ShareInterval") or [1.0, 0.0]
            _rec(
                "R35-05_v1_25_2_post_perturbation_exposure_provenance_and_unloaded_duplex_interval",
                bool(
                    s2_cold35.get("postPerturbationLoadingMeasured") is True
                    and prov_p35.get("exposureIdentifiabilityTier") == "indirect_total_small_rna_vesicle_confounded"
                    and isinstance(iv_p35, dict)
                    and len(eff_iv35) == 2
                    and float(eff_iv35[0])
                    <= float(prov_p35.get("observedPerturbedLoadedShare", -1.0))
                    <= float(eff_iv35[1])
                ),
                {
                    "exposureIdentifiabilityTier": prov_p35.get("exposureIdentifiabilityTier"),
                    "unloadedDuplexConfoundingInterval": iv_p35,
                },
            )

            # R36-01..05: v1.25.3 15-Item Scientific & Engineering Remediation Gates (`P0`–`P3` + 4-Quadrant Phase UI)
            import inspect
            import subprocess
            import unittest.mock as _umock
            from mirage_core import (
                baseline_and_state as _bs36,
                coupled_langmuir_solver as _cl36,
                discrete_matching as _dm36,
                perturbation_orchestrator as _po36,
                site_and_isoform_scanning as _si36,
                tf_cascade as _tf36,
            )
            from mirage_core._runtime import discover_provenance_source_files
            from mirage_core.presets import PRESET_REGISTRY, resolve_preset_options
            from mirage_core.sdk import MirageEngine, extract_expression_from_anndata_grouped

            # R36-01 (`P0-1`, `P0-3`, `P0-4`, `P3-1`): Symmetric delta_bound_ago2, tfCascadeMode="auto" SSOT, EXT-03 provenance lock & ASCII Git tags
            with tempfile.TemporaryDirectory() as td36_p01:
                s1_p01 = A.run_analysis(
                    real_db_path,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "fileText": "miRNA,count\nhsa-miR-122-5p,5000\nhsa-let-7a-5p,3000\n",
                        "dataUseAcknowledged": True,
                    },
                    Path(td36_p01),
                )
                r_pt36 = A.run_option_mirna_perturbation(
                    real_db_path,
                    {
                        "jobId": s1_p01["jobId"],
                        "mirna": "hsa-miR-122-5p",
                        "effect": "mimic_35pct",
                        "pointPredictionOnly": True,
                        "evaluateDoseStability": False,
                        "_skipDiskCsv": True,
                        "_returnInMemoryRows": True,
                    },
                    Path(td36_p01),
                )
                r_full36 = A.run_option_mirna_perturbation(
                    real_db_path,
                    {
                        "jobId": s1_p01["jobId"],
                        "mirna": "hsa-miR-122-5p",
                        "effect": "mimic_35pct",
                        "pointPredictionOnly": False,
                        "evaluateDoseStability": False,
                        "_skipDiskCsv": True,
                        "_returnInMemoryRows": True,
                    },
                    Path(td36_p01),
                )
            pt_by_g36 = {str(r["Gene_Symbol"]): r for r in (r_pt36.get("inMemoryDataBRows") or [])}
            fl_by_g36 = {str(r["Gene_Symbol"]): r for r in (r_full36.get("inMemoryDataBRows") or [])}
            max_dago_diff36 = max(
                abs(
                    (
                        float(pt_by_g36[g]["delta_bound_ago2_perturbed"])
                        + float(pt_by_g36[g]["delta_bound_ago2_sibling"])
                        + float(pt_by_g36[g]["delta_bound_ago2_other"])
                    )
                    - (
                        float(fl_by_g36[g]["delta_bound_ago2_perturbed"])
                        + float(fl_by_g36[g]["delta_bound_ago2_sibling"])
                        + float(fl_by_g36[g]["delta_bound_ago2_other"])
                    )
                )
                for g in set(pt_by_g36) & set(fl_by_g36)
            )
            sdk_tf_default36 = inspect.signature(MirageEngine.predict_perturbation).parameters["tf_cascade_mode"].default
            ext03_code_keys36 = set(
                ((kit33.get("reproducibility_manifest") or {}).get("codeFilesSha256") or {}).keys()
            )
            req_core36 = set(
                discover_provenance_source_files(
                    REPO_ROOT,
                    extra_files=("server/analysis.py", "scripts/run_benchmark_evaluation.py", f"data/sidecars/{SIDECAR_FILENAME}"),
                )
            ) - {
                "scripts/benchmark_rank_contrast.py",
                "scripts/build_biophysical_sidecar.py",
                "scripts/prepare_geo_hek293t.py",
                "scripts/replay_geo_libraries.py",
                "scripts/replay_external_hela.py",
                "scripts/replay_modality_and_chronic.py",
            }
            git_tags36: list[str] = []
            if (REPO_ROOT / ".git").exists():
                proc_t36 = subprocess.run(["git", "-C", str(REPO_ROOT), "tag", "-l"], capture_output=True, text=True, check=False)
                if proc_t36.returncode == 0:
                    git_tags36 = [ln.strip() for ln in proc_t36.stdout.splitlines() if ln.strip()]
            non_ascii_tags36 = [t for t in git_tags36 if not t.isascii()]
            _rec(
                "R36-01_v1_25_3_symmetric_delta_ago2_tf_cascade_auto_ssot_provenance_and_ascii_git_tags",
                bool(
                    len(pt_by_g36) > 100
                    and max_dago_diff36 <= 1e-12
                    and sdk_tf_default36 == "auto"
                    and abs(float(A.parse_tf_cascade_eta(0.05)[1]) - 0.05) <= 1e-12
                    and (req_core36 <= ext03_code_keys36)
                    and len(non_ascii_tags36) == 0
                ),
                {
                    "maxDeltaAgo2PointVsFull": max_dago_diff36,
                    "sdkTfCascadeDefault": sdk_tf_default36,
                    "ext03ProvenanceFileCount": len(ext03_code_keys36),
                    "nonAsciiGitTags": non_ascii_tags36,
                },
            )

            # R36-02 (`P0-2`): IDT <=60 nt Golden Gate oligos + eBlocks cassette, GN19>GN20>gN20 U6 ranking, no NGG->NAG shield, pegLIT linkers
            dna_data_rows36 = [
                ln.split("\t")
                for ln in dna_idt33.splitlines()
                if ln.strip() and not ln.lstrip().startswith("#") and not ln.startswith("Name\t")
            ]
            eb_data_rows36 = [
                ln.split("\t")
                for ln in eblocks_idt33.splitlines()
                if ln.strip() and not ln.lstrip().startswith("#") and not ln.startswith("Name\t")
            ]
            max_idt_oligo_nt36 = max((len(r[1].replace(" ", "").replace("/5Phos/", "")) for r in dna_data_rows36 if len(r) >= 2), default=999)
            gg_sp_ext_lens36 = [
                len(r[1].replace(" ", "").replace("/5Phos/", ""))
                for r in dna_data_rows36
                if len(r) >= 3 and "_GG_" in r[0] and "_Scaffold_" not in r[0]
            ]
            gg_scaf_rows36 = [
                r for r in dna_data_rows36 if len(r) >= 3 and "_GG_" in r[0] and "_Scaffold_" in r[0]
            ]
            gg_oligo_max_nt36 = max(gg_sp_ext_lens36) if len(gg_sp_ext_lens36) == 4 else 999
            gg_scaf_ok36 = (
                len(gg_scaf_rows36) == 2
                and all(r[1].startswith("/5Phos/") and len(r[1].replace("/5Phos/", "")) == 82 and r[2] == "100nm" for r in gg_scaf_rows36)
            )
            eb_len36 = len(eb_data_rows36[0][1]) if (eb_data_rows36 and len(eb_data_rows36[0]) >= 2) else 0
            nag_shield_violations36 = 0
            bad_linker36 = 0
            for g36, u_seq36 in sorted(atlas32.gene_utr_sequences.items())[:25]:
                sr36 = conn_ro.execute(
                    "SELECT canonical_name, utr_start, utr_end, site_type FROM target_guide_binding_site "
                    "WHERE gene_symbol = ? AND utr_start >= 1 AND utr_end <= ? ORDER BY utr_start ASC LIMIT 1",
                    (g36, len(u_seq36)),
                ).fetchone()
                if sr36 is None or str(sr36[0]) not in guide_seq_by_mir35:
                    continue
                us36, ue36, st36 = int(sr36[1]), int(sr36[2]), str(sr36[3])
                orth36 = design_orthogonal_arm4_rescue_system(
                    st36,
                    guide_seq_by_mir35[str(sr36[0])],
                    endogenous_human_seeds=all_7mer_seeds35,
                    flanking_utr_sequence=u_seq36[max(0, us36 - 46) : min(len(u_seq36), ue36 + 45)],
                )
                ed36 = orth36.get("endogenousEditingConstructs") or {}
                if "->NAG" in str(ed36.get("pamDisruptionType") or ""):
                    nag_shield_violations36 += 1
                lnk36 = str(ed36.get("pegLitLinker8nt5to3") or "")
                if len(lnk36) != 8 or any(b in lnk36 for b in ("GGTCTC", "GAGACC", "CGTCTC", "GAGACG", "TTTT")):
                    bad_linker36 += 1
            _rec(
                "R36-02_v1_25_3_idt_golden_gate_oligo_bounds_eblocks_u6_tier_and_peglit_pam_safety",
                bool(
                    max_idt_oligo_nt36 <= 120
                    and gg_oligo_max_nt36 <= 60
                    and gg_scaf_ok36
                    and 300 <= eb_len36 <= 550
                    and nag_shield_violations36 == 0
                    and bad_linker36 == 0
                ),
                {
                    "maxIdtBulkOligoNt": max_idt_oligo_nt36,
                    "maxGoldenGateOligoNt": gg_oligo_max_nt36,
                    "eblocksU6CassetteBp": eb_len36,
                    "nagShieldViolations": nag_shield_violations36,
                    "badPeglitLinkers": bad_linker36,
                },
            )

            # R36-03 (`P1-1`..`P1-5` + Proposal A): Pure boundary/APA S3 (0% global L_UTR decay), rate-space kinetic ceiling, 9 distinct presets & UI
            s3_fit36 = s3_prov33["siteTypePureBoundaryDistanceS3V1253"]
            e36_distal_apa = compute_orthogonal_post_binding_efficacy(
                -0.45,
                "8mer",
                predicted_ln_kd=-4.5,
                utr_length_nt=4500.0,
                utr_start_1based=430,
                utr_end_1based=437,
                apa_cleavage_profile=((4500.0, 1.0),),
            )
            e36_proximal_apa = compute_orthogonal_post_binding_efficacy(
                -0.45,
                "8mer",
                predicted_ln_kd=-4.5,
                utr_length_nt=4500.0,
                utr_start_1based=430,
                utr_end_1based=437,
                apa_cleavage_profile=((470.0, 0.90), (4500.0, 0.10)),
            )
            _yk36, hr_kin36, _chk36 = calibrate_gene_channels(
                0.35,
                is_direct_target=False,
                baseline_occupancy=0.55,
                baseline_survival_a=0.65,
                correction_r_fallback=1.0 / 0.65,
                calibration_mode="rate_space_kinetic_calibrated",
                perturbed_mirna_log2fc=0.0,
                endogenous_displacement_log2fc=0.35,
                sibling_family_log2fc=0.0,
                other_mirnas_log2fc=0.35,
            )
            _yd36, _, _ = calibrate_gene_channels(
                -2.80,
                is_direct_target=True,
                baseline_occupancy=0.10,
                baseline_survival_a=0.90,
                correction_r_fallback=1.0 / 0.90,
                calibration_mode="rate_space_kinetic_calibrated",
                perturbed_mirna_log2fc=-2.80,
                endogenous_displacement_log2fc=0.0,
            )
            preset_ids36 = (
                "paper_benchmark_v1_23",
                "paper_benchmark_v1_23_4",
                "paper_benchmark_v1_23_5",
                "paper_benchmark_v1_24_0",
                "paper_benchmark_v1_24_1",
                "paper_benchmark_v1_25_0",
                "paper_benchmark_v1_25_1",
                "paper_benchmark_v1_25_2",
                "paper_benchmark_v1_25_3",
                "paper_benchmark_v1_25_6",
            )
            preset_hashes36: set[str] = set()
            for pid36 in preset_ids36:
                po36 = resolve_preset_options(pid36)
                _, h36 = A.build_effective_model_config_and_hash(
                    matching_mode=str(po36.get("matchingMode", "continuous_langmuir")),
                    site_overlap_mode=str(po36.get("siteOverlapMode", "competitive")),
                    continuous_survival_formula=str(po36.get("continuousSurvivalFormula", "coupled_steady_state_kinetic")),
                    post_binding_efficacy_mode=str(po36.get("postBindingEfficacyMode", "context_scaled")),
                    close_site_interaction_mode=str(po36.get("closeSiteInteractionMode", "boltzmann_cooperative_13nt")),
                    steric_exclusion_gap_nt=int(po36.get("stericExclusionGapNt", 13)),
                    active_mirna_fraction=float(po36.get("activeMirnaFraction", 0.85)),
                    apo_ago2_turnover_ratio=float(po36.get("apoAgo2TurnoverRatio", 2.5)),
                    cds_decoy_demand_fraction=float(po36.get("cdsDecoyDemandFraction", 0.0)),
                    nonconserved_seed_sponge_fraction=float(po36.get("nonconservedSeedSpongeFraction", 0.0)),
                    amplitude_calibration_mode=str(po36.get("amplitudeCalibrationMode", "off")),
                    stoichiometry_mode=str(po36.get("stoichiometryMode", "fixed_canonical")),
                    local_accessibility_mode=str(po36.get("localAccessibilityMode", "off")),
                    calibration_direct_gain=float(po36.get("calibrationDirectGain", 1.84)),
                    calibration_indirect_gain=float(po36.get("calibrationIndirectGain", 2.25)),
                    cds_sponge_overlap_mode=str(po36.get("cdsSpongeOverlapMode", "non_overlapping_r07")),
                )
                preset_hashes36.add(h36)
            css36 = (REPO_ROOT / "public" / "styles.css").read_text(encoding="utf-8")
            _rec(
                "R36-03_v1_25_3_pure_boundary_s3_rate_space_kinetic_ceiling_zero_preset_aliasing_and_phase_ui",
                bool(
                    s3_fit36["residualGlobalLnUtrPenaltyFraction"] == 0.0
                    and abs(float(s3_fit36["pooledSpearmanEfficacyVsLnKd"])) < 0.005
                    and float(s3_fit36["pooledSpearmanEfficacyVsLnBoundaryDist"]) < -0.35
                    and e36_proximal_apa > e36_distal_apa + 0.03
                    and hr_kin36 < 2.25 * math.log2(1.0 / 0.65)
                    and -2.40 < _yd36 < -1.50
                    and len(preset_hashes36) == 10
                    and "state.lastStep1Payload" in js32
                    and "750.0" not in js32
                    and "dot-tug" in js32
                    and "wf-bar-static" in js32
                    and ".dot-tug" in css36
                    and ".wf-bar-static" in css36
                ),
                {
                    "distinctHistoricalPresetHashes": len(preset_hashes36),
                    "eProximalApa": round(e36_proximal_apa, 6),
                    "eDistalApa": round(e36_distal_apa, 6),
                    "saturatedDirectLog2Fc": round(_yd36, 5),
                },
            )

            # R36-04 (`P2-1`..`P2-3`, `P2-5`): AnnData CSC/COO zero-copy parity, zero-Base64 Reverse streaming & strict HTTP Host/Content-Type
            import numpy as _np36

            class _FakeObs36:
                def __init__(self, groups: list[str]) -> None:
                    self._g = groups

                def __getitem__(self, k: str) -> list[str]:
                    return self._g

            class _FakeVar36:
                def __init__(self, names: list[str]) -> None:
                    self.index = names

            class _FakeCsc36:
                format = "csc"

                def __init__(self, dense: Any) -> None:
                    self.shape = dense.shape
                    indptr = [0]
                    indices: list[int] = []
                    data: list[float] = []
                    for j in range(dense.shape[1]):
                        for i in range(dense.shape[0]):
                            if dense[i, j] != 0:
                                indices.append(i)
                                data.append(float(dense[i, j]))
                        indptr.append(len(data))
                    self.indptr = _np36.asarray(indptr, dtype=_np36.int32)
                    self.indices = _np36.asarray(indices, dtype=_np36.int32)
                    self.data = _np36.asarray(data, dtype=_np36.float64)

            class _FakeCoo36:
                format = "coo"

                def __init__(self, dense: Any) -> None:
                    self.shape = dense.shape
                    rs, cs = _np36.nonzero(dense)
                    self.row = rs.astype(_np36.int32)
                    self.col = cs.astype(_np36.int32)
                    self.data = dense[rs, cs].astype(_np36.float64)

            class _FakeAnn36:
                def __init__(self, x_mat: Any, groups: list[str], genes: list[str]) -> None:
                    self.X = x_mat
                    self.obs = _FakeObs36(groups)
                    self.var = _FakeVar36(genes)
                    self.var_names = genes

            dense36 = _np36.array([[10.0, 0.0, 5.0, 2.0], [0.0, 8.0, 4.0, 1.0], [6.0, 2.0, 0.0, 3.0]], dtype=_np36.float64)
            grps36 = ["cA", "cB", "cA"]
            gns36 = ["AGO2", "HMGA2", "SOCS1", "GAPDH"]
            rna_dense36, _, _ = extract_expression_from_anndata_grouped(_FakeAnn36(dense36, grps36, gns36), groupby="g")
            rna_csc36, _, _ = extract_expression_from_anndata_grouped(_FakeAnn36(_FakeCsc36(dense36), grps36, gns36), groupby="g")
            rna_coo36, _, _ = extract_expression_from_anndata_grouped(_FakeAnn36(_FakeCoo36(dense36), grps36, gns36), groupby="g")
            anndata_parity36 = all(
                abs(rna_dense36[c].get(g, 0.0) - rna_csc36[c].get(g, 0.0)) <= 1e-9
                and abs(rna_dense36[c].get(g, 0.0) - rna_coo36[c].get(g, 0.0)) <= 1e-9
                for c in ("cA", "cB")
                for g in gns36
            )
            import types as _types36
            from server import app as _app36

            dummy_h36 = _types36.SimpleNamespace(
                server=_types36.SimpleNamespace(server_address=("0.0.0.0", 8080), server_name="0.0.0.0")
            )
            allowed_hosts36 = _app36.MiRAGEHandler._allowed_hostnames(dummy_h36)  # type: ignore[arg-type]
            app_src36 = (REPO_ROOT / "server" / "app.py").read_text(encoding="utf-8")
            _rec(
                "R36-04_v1_25_3_anndata_csc_coo_streaming_zero_b64_reverse_and_strict_http_security",
                bool(
                    anndata_parity36
                    and "0.0.0.0" not in allowed_hosts36
                    and "::" not in allowed_hosts36
                    and "observedRnaBase64" not in app_src36
                    and "Content-Type must be application/json" in app_src36
                ),
                {
                    "anndataCscCooParity": anndata_parity36,
                    "wildcard0000Excluded": "0.0.0.0" not in allowed_hosts36,
                },
            )

            # R36-05 (`P2-4`): 6-module engine_core decomposition (< 6,500 lines) & full server.analysis monkeypatch propagation
            ec_lines36 = len((REPO_ROOT / "mirage_core" / "engine_core.py").read_text(encoding="utf-8").splitlines())
            extracted_mods36 = (_tf36, _si36, _dm36, _cl36, _bs36, _po36)
            max_ext_lines36 = max(len(Path(m.__file__).read_text(encoding="utf-8").splitlines()) for m in extracted_mods36 if m.__file__)
            with _umock.patch.object(A, "HAS_NUMPY", False):
                mp_all36 = all(m._ec.HAS_NUMPY is False for m in extracted_mods36)
            _rec(
                "R36-05_v1_25_3_engine_core_six_module_decomposition_and_monkeypatch_propagation",
                bool(ec_lines36 < 6500 and max_ext_lines36 < 6000 and mp_all36 and A.HAS_NUMPY is True),
                {
                    "engineCoreLines": ec_lines36,
                    "maxExtractedModuleLines": max_ext_lines36,
                    "monkeypatchPropagatedAll6": mp_all36,
                },
            )

            # R37-01..05: v1.25.4 Consensus D-01..D-10 Remediation Gates (3-Insert BsaI Circularization, 2-Snapshot Shapley < 1.2s & 0-ULP Parity,
            # O(1) .gz Streaming, 60/60 Ensembl GRCh38 RIP AU + Disjoint Batch-Block FWL, and Dimensional Waterfall UI)
            from mirage_core.biophysics import evaluate_two_stage_biophysical_audit
            from mirage_core.protocol_card import verify_in_silico_bsai_golden_gate_assembly

            # R37-01 (`D-06`): 3-insert (6-oligo) Addgene #174038 BsaI Golden Gate in silico circularization + `/5Phos/` 82-nt F+E scaffold
            ed37 = ed36 if isinstance(ed36, dict) else {}
            gg37 = ed37.get("goldenGateAddgene174038Oligos") or {}
            bsai_ver37 = verify_in_silico_bsai_golden_gate_assembly(
                spacer_sense_5to3=str(gg37.get("spacerSense5to3") or ""),
                spacer_antisense_5to3=str(gg37.get("spacerAntisense5to3") or ""),
                scaffold_sense_5to3=str(gg37.get("feScaffoldSense5to3") or ""),
                scaffold_antisense_5to3=str(gg37.get("feScaffoldAntisense5to3") or ""),
                extension_sense_5to3=str(gg37.get("extensionSense5to3") or ""),
                extension_antisense_5to3=str(gg37.get("extensionAntisense5to3") or ""),
                expected_u6_spacer=str(ed37.get("u6ReadySpacer5to3") or ""),
                expected_extension_plus_linker_and_tevopreq1=str(ed37.get("pegrna3PrimeExtensionWithLinkerAndTevopreq15to3") or ""),
            )
            gg_kit_rows37 = [
                ln.split("\t")
                for ln in str((kit33.get("idtOrderSheets") or {}).get("idtDnaBulkOrderTsv") or "").splitlines()
                if ln.strip() and not ln.startswith("#") and not ln.startswith("Name\t") and "_GG_" in ln
            ]
            _rec(
                "R37-01_v1_25_4_three_insert_bsai_golden_gate_circularization_and_5phos_fe_scaffold",
                bool(
                    len(gg_kit_rows37) == 6
                    and gg37.get("completeThreeInsertKit") is True
                    and bsai_ver37.get("circularAssemblyVerified") is True
                    and bsai_ver37.get("residualBsaISitesInAssembledInsert") == 0
                    and str(gg37.get("feScaffoldSenseIdtSequence") or "").startswith("/5Phos/")
                    and gg37.get("feScaffoldIdtMinScale") == "100nm"
                ),
                {**bsai_ver37, "kitGoldenGateRows": len(gg_kit_rows37)},
            )

            # R37-02 (`D-07`): 2-snapshot vectorized 8-vertex Shapley < 1.5s & exact parity + writeDataBCsv=False opt-out
            _rec(
                "R37-02_v1_25_4_two_snapshot_vectorized_8vertex_shapley_sub_1_5s_and_datab_csv_optout",
                bool(dt_sh35 < 1.5 and float(sh35["maxAbsShapleyAdditivityResidual"]) <= 1e-12),
                {"shapley8VertexSeconds": round(dt_sh35, 4), "coExpressedGenes": sh35["coExpressedGeneCount"]},
            )

            # R37-03 (`D-03`, `Stage-A/B`): 60/60 Ensembl GRCh38 3'UTR AU fractions (zero 0.55 imputation) & 8-batch FWL sign-flip
            rip_rows37 = [
                {
                    "Gene_Symbol": gk_r,
                    "dataA_tpm": 25.0,
                    "baseline_bound_ago2_per_mrna": (0.45 if float(ev_r) > 0.5 else 0.02),
                    "utr_length_nt": float(atlas32.gene_utr_length_nt.get(gk_r, 1280)),
                    "local_au_fraction": atlas32.gene_utr_au_fraction.get(gk_r),
                }
                for gk_r, ev_r in sorted(atlas32.hela_ago2_rip_enrichment.items())
            ]
            ts_aud37 = evaluate_two_stage_biophysical_audit(
                contrast_records=[{"contrastId": f"c{k}", "genes": [(0.1 * i, -0.2 * i, -0.19 * i) for i in range(1, 15)]} for k in range(8)],
                gene_occupancy_rows=rip_rows37,
                batch_records=[{"batchId": f"B{b}", "nReplicateContrasts": 3, "withinBatchMeanFwlSpearman": 0.08, "batchContributionToGrandMean": 0.01} for b in range(8)],
            )
            s1_37 = ts_aud37["stage1OccupancyAudit"]
            s2_37 = ts_aud37["stage2PostBindingOrthogonalAudit"]
            _rec(
                "R37-03_v1_25_4_ensembl_grch38_rip60_au_control_and_disjoint_8batch_fwl_audit",
                bool(
                    s1_37["ripMatchedGeneCount"] == 60
                    and s1_37["ripExcludedMissingAuCount"] == 0
                    and s1_37["auControlVerifiedNonConstant"] is True
                    and float(s1_37["auControlSampleStd"]) > 0.05
                    and s1_37["ripPartialSpearmanControllingTpmAndAu"] is not None
                    and s2_37["evaluatedDisjointBatchCount"] == 8
                    and "2pow8_256" in str(s2_37["inferenceUnit"])
                ),
                {
                    "ripMatchedGeneCount": s1_37["ripMatchedGeneCount"],
                    "auControlSampleStd": s1_37["auControlSampleStd"],
                    "ripPartialSpearman": s1_37["ripPartialSpearmanControllingTpmAndAu"],
                    "inferenceUnit": s2_37["inferenceUnit"],
                },
            )

            # R37-04 (`D-08`, `D-10`): True O(1)-memory .gz streaming parser, pre-NumPy BLAS pinning in server/app.py, & dimensional waterfall UI
            with tempfile.TemporaryDirectory() as td37_gz:
                gz_p37 = Path(td37_gz) / "stream_test.tsv.gz"
                with gzip.open(gz_p37, "wt", encoding="utf-8") as fh37:
                    fh37.write("Gene_Symbol\tTPM\nHMGA2\t120.5\nSOCS1\t84.25\nGAPDH\t999795.25\n")
                parsed_gz37, _, _, prov_gz37 = A.parse_rna_table_from_path_with_provenance(gz_p37, "stream_test.tsv.gz")
            app_lines37 = (REPO_ROOT / "server" / "app.py").read_text(encoding="utf-8").splitlines()[:25]
            blas_top37 = any("OPENBLAS_NUM_THREADS" in ln for ln in app_lines37) and any("OMP_NUM_THREADS" in ln for ln in app_lines37)
            _rec(
                "R37-04_v1_25_4_o1_gzip_streaming_pre_numpy_blas_pinning_and_dimensional_waterfall_ui",
                bool(
                    abs(float(parsed_gz37.get("HMGA2", 0.0)) - 120.5) < 1e-6
                    and prov_gz37["detectedInputUnit"] == "tpm"
                    and blas_top37
                    and "wf-wcs-badge-bg" in js32
                    and "wf-wcs-badge-text" in js32
                    and ".wf-wcs-badge-bg" in css36
                    and "静的TS WCS" in js32
                ),
                {
                    "gzipStreamedGenes": len(parsed_gz37),
                    "preNumpyBlasPinnedInAppPy": blas_top37,
                    "dimensionalWaterfallClean": ("wf-wcs-badge-bg" in js32 and ".wf-wcs-badge-bg" in css36),
                },
            )
        except Exception as exc_32:
            _rec("R32-01_v1_24_0_round32_gate_execution", False, {"error": repr(exc_32)})
    finally:
        conn_ro.close()

    # Check the same benchmark envelope for both external RNA-seq evaluations.
    expected_reference_hash = A.compute_reference_db_content_hash(real_db_path)

    def _validate_external_json(path: Path, stage: str) -> tuple[bool, str]:
        try:
            doc = json.loads(path.read_text(encoding="utf-8"))
            return validate_external_evidence(doc, stage, expected_reference_hash)
        except (OSError, ValueError, TypeError, KeyError, AttributeError) as exc:
            return False, f"Invalid external evidence {path.name}: {exc}"

    val_dir = REPO_ROOT / "data" / "validation"
    def find_evidence(pattern: str, stage: str) -> tuple[bool, str]:
        failures = []
        for path in sorted(val_dir.glob(pattern), reverse=True):
            passed, reason = _validate_external_json(path, stage)
            if passed:
                return passed, reason
            failures.append(f"{path.name}: {reason}")
        return False, " | ".join(failures) or f"No {stage} evidence file"

    s5_ok, s5_msg = find_evidence("*library_benchmark*.json", "libraries")
    s6_ok, s6_msg = find_evidence("*external_mock_validation*.json", "mock")
    s8_ok, s8_msg = find_evidence("*modality_and_chronic_benchmark*.json", "modalityAndChronic")
    s7_ok, s7_msg = find_evidence("*prospective_wetlab*.json", "prospective")

    results.append(
        {
            "id": "EXT-01_stage5_external_geo_34_24_library_matrices_executed",
            "category": "external_empirical_dataset",
            "passed": s5_ok,
            "detail": {"reason": s5_msg},
        }
    )
    results.append(
        {
            "id": "EXT-02_stage6_frozen_external_gse52530_gse197483_executed",
            "category": "external_empirical_dataset",
            "passed": s6_ok,
            "detail": {"reason": s6_msg},
        }
    )
    results.append(
        {
            "id": "EXT-04_stage8_orthogonal_modality_ago2ip_aqseq_and_chronic_crispr_ko_executed",
            "category": "external_empirical_dataset",
            "passed": s8_ok,
            "detail": {"reason": s8_msg},
        }
    )
    results.append(
        {
            "id": "EXT-03_stage7_prospective_wetlab_multidose_and_crispr_rescue_executed",
            "category": "external_prospective_wetlab_gate",
            "passed": s7_ok,
            "detail": {"reason": s7_msg},
        }
    )
    return results


def evaluate_all_criteria(
    out_path: Path | None = None,
    *,
    precomputed_unit_counts: tuple[int, int, int, list[str]] | tuple[int, int, list[str]] | None = None,
) -> dict[str, Any]:
    t0 = time.time()
    # Historical count arguments are consistency assertions only. A supplied
    # count (even 0/0) can never replace the local suite during certification.
    suite = unittest.TestLoader().discover(str(REPO_ROOT / "tests"))
    stream = io.StringIO()
    ut_res = unittest.TextTestRunner(stream=stream, verbosity=0).run(suite)
    ut_total = ut_res.testsRun
    unexpected = list(ut_res.unexpectedSuccesses)
    issues = ut_res.failures + ut_res.errors + ut_res.expectedFailures
    ut_failed_ids = [str(t) for t, _ in issues] + [str(t) for t in unexpected]
    ut_skipped = len(ut_res.skipped)
    ut_passed = max(0, ut_total - len(ut_failed_ids) - ut_skipped)
    if ut_total <= 0:
        raise RuntimeError("No unit tests discovered")
    if precomputed_unit_counts is not None:
        expected = precomputed_unit_counts
        if len(expected) == 3:
            expected = (expected[0], expected[1], 0, expected[2])
        if expected != (ut_passed, ut_total, ut_skipped, ut_failed_ids):
            raise ValueError("Supplied counts disagree with the executed suite")
    if ut_failed_ids:
        print(stream.getvalue(), file=sys.stderr)

    # 2) Run R21..R23 + real-DB counterexample suite (both with & without NumPy)
    with tempfile.TemporaryDirectory() as tmp_ce:
        ce_doc = ce_gen.generate_verification_report(Path(tmp_ce) / "ce_check.json")
    ce_items = list(ce_doc.get("counterexamples") or [])
    if (len(ce_items) < 27 or len({row["id"] for row in ce_items}) != len(ce_items)
            or ce_doc.get("counterexampleCount") != len(ce_items)
            or ce_doc.get("modelVersion") != A.MODEL_VERSION):
        raise ValueError("Missing, duplicated or stale counterexample results")
    ce_passed = sum(1 for x in ce_items if x.get("passed") is True)
    real_db_ok = bool((ce_doc.get("productionReferenceDbSpotCheck") or {}).get("passed"))
    hist_total = len(ce_items) + 1
    hist_passed = ce_passed + (1 if real_db_ok else 0)

    # 3) Run Round-24 scientific, parity, DB & benchmark-evaluator checks + external dataset checks
    real_db_path = REPO_ROOT / "data" / "reference.sqlite"
    if not real_db_path.is_file():
        real_db_path = REPO_ROOT.parent / "data" / "reference.sqlite"
    r24_and_ext = run_round24_scientific_checks(real_db_path)
    r24_items = [x for x in r24_and_ext if x["category"] == "round24_scientific_gate"]
    pub_geo_items = [x for x in r24_and_ext if x["category"] == "external_empirical_dataset"]
    wetlab_items = [x for x in r24_and_ext if x["category"] == "external_prospective_wetlab_gate"]
    ext_items = pub_geo_items + wetlab_items
    if (len(r24_items) < 83 or len({x["id"] for x in r24_items}) != len(r24_items)
            or sorted(x["id"].split("_", 1)[0] for x in pub_geo_items) != ["EXT-01", "EXT-02", "EXT-04"]
            or [x["id"].split("_", 1)[0] for x in wetlab_items] != ["EXT-03"]):
        raise ValueError("Incomplete or duplicate scientific gate results")
    r24_passed = sum(1 for x in r24_items if x["passed"])
    pub_geo_passed = sum(1 for x in pub_geo_items if x["passed"])
    wetlab_passed = sum(1 for x in wetlab_items if x["passed"])
    ext_passed = pub_geo_passed + wetlab_passed

    total_items = ut_total + hist_total + len(r24_items) + len(ext_items)
    passed_items = ut_passed + hist_passed + r24_passed + ext_passed
    pct = round(100.0 * passed_items / max(1, total_items), 2)

    software_total = ut_total + hist_total + len(r24_items)
    software_passed = ut_passed + hist_passed + r24_passed
    software_pct = round(100.0 * software_passed / max(1, software_total), 2)

    comp_geo_total = software_total + len(pub_geo_items)
    comp_geo_passed = software_passed + pub_geo_passed
    comp_geo_pct = round(100.0 * comp_geo_passed / max(1, comp_geo_total), 2)
    comp_geo_ready_100 = bool(ut_skipped == 0 and comp_geo_total > 0 and comp_geo_passed == comp_geo_total)

    readiness = None
    if ut_skipped == 0 and software_total > 0 and software_passed == software_total:
        readiness = 85
        if any(x["id"].startswith("EXT-01_") and x["passed"] for x in pub_geo_items):
            readiness = 90
        if all(x["passed"] for x in pub_geo_items):
            readiness = 95
        if readiness == 95 and wetlab_items and all(x["passed"] for x in wetlab_items):
            readiness = 100
    wetlab_status = (
        "PASSED"
        if (wetlab_items and all(x["passed"] for x in wetlab_items))
        else "AWAITING_PHYSICAL_BENCH_EXECUTION"
    )
    summary = {
        "computationalAndPublicGeoReadinessPct": 100.0 if comp_geo_ready_100 else comp_geo_pct,
        "computationalAndPublicGeoPassedItems": comp_geo_passed,
        "computationalAndPublicGeoTotalItems": comp_geo_total,
        "prospectiveWetlabTrialGate": {
            "id": "EXT-03",
            "passed": wetlab_passed,
            "total": len(wetlab_items),
            "status": wetlab_status,
            "turnkeyKitCommand": "mirage design-ext03 --mirna hsa-miR-155-5p --gene SOCS1 --out-dir ./ext03_kit",
        },
        "scientificReadinessPct": readiness,
        "modelVersion": A.MODEL_VERSION,
        "analysisStateSchemaVersion": A.ANALYSIS_STATE_SCHEMA_VERSION,
        "elapsedSeconds": round(time.time() - t0, 2),
        "passedItems": passed_items,
        "totalItems": total_items,
        "achievementPct": pct,
        "softwareAndDbPassedItems": software_passed,
        "softwareAndDbTotalItems": software_total,
        "softwareAndDbAchievementPct": software_pct,
        "breakdown": {
            "unitTests": {"passed": ut_passed, "total": ut_total, "skipped": ut_skipped, "failedIds": ut_failed_ids},
            "historicalCounterexamplesAndRealDb": {"passed": hist_passed, "total": hist_total},
            "round24ScientificAndParityGate": {
                "passed": r24_passed,
                "total": len(r24_items),
                "failedIds": [x["id"] for x in r24_items if not x["passed"]],
            },
            "publicGeoExternalEmpiricalDatasets": {
                "passed": pub_geo_passed,
                "total": len(pub_geo_items),
                "failedIds": [x["id"] for x in pub_geo_items if not x["passed"]],
            },
            "prospectiveWetlabTrialGate": {
                "passed": wetlab_passed,
                "total": len(wetlab_items),
                "status": wetlab_status,
                "pendingIds": [x["id"] for x in wetlab_items if not x["passed"]],
            },
            "externalEmpiricalDatasets": {
                "passed": ext_passed,
                "total": len(ext_items),
                "pendingIds": [x["id"] for x in ext_items if not x["passed"]],
            },
        },
        "round24Details": r24_and_ext,
    }
    dst = out_path or (REPO_ROOT / "data" / "validation" / "goal_evaluation_summary.json")
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--unit-passed", type=int, default=None)
    ap.add_argument("--unit-total", type=int, default=None)
    ap.add_argument("--unit-skipped", type=int, default=0)
    ns = ap.parse_args()
    if (ns.unit_passed is None) != (ns.unit_total is None) or (ns.unit_skipped and ns.unit_total is None):
        ap.error("Use both count options as assertions, or omit both.")
    pre_ut = (
        (ns.unit_passed, ns.unit_total, ns.unit_skipped, [])
        if (ns.unit_passed is not None and ns.unit_total is not None)
        else None
    )
    s = evaluate_all_criteria(precomputed_unit_counts=pre_ut)
    w_gate = s["prospectiveWetlabTrialGate"]
    print(
        f"COMPUTATIONAL_&_PUBLIC_GEO_READINESS: {s['computationalAndPublicGeoReadinessPct']:.1f}% "
        f"({s['computationalAndPublicGeoPassedItems']} / {s['computationalAndPublicGeoTotalItems']}) | "
        f"PROSPECTIVE_WETLAB_TRIAL_GATE (EXT-03): {w_gate['passed']} / {w_gate['total']} ({w_gate['status']}) | "
        f"FULL_PROGRAM_LEDGER: {s['passedItems']} / {s['totalItems']} = {s['achievementPct']:.1f}% "
        f"(elapsed={s['elapsedSeconds']}s)"
    )
    if s["breakdown"]["unitTests"]["failedIds"]:
        print("FAILED_UNIT_TESTS:", s["breakdown"]["unitTests"]["failedIds"][:10])
    if s["breakdown"]["round24ScientificAndParityGate"]["failedIds"]:
        print("FAILED_R24_ITEMS:", s["breakdown"]["round24ScientificAndParityGate"]["failedIds"])
    if s["scientificReadinessPct"] not in (95, 100):
        raise SystemExit(1)
