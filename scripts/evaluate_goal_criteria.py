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

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from server import analysis as A  # noqa: E402
from scripts import benchmark_rank_contrast as rank_contrast
from scripts import replay_geo_libraries as replay
from scripts import replay_external_hela as external
from scripts import generate_counterexample_verification as ce_gen  # noqa: E402
from scripts import run_benchmark_evaluation as B  # noqa: E402
from scripts.init_db import apply_schema, seed_demo_data, seed_tissues  # noqa: E402


def validate_prospective_rna_trial(prospective, calibration_rows, protocol_directory):
    """Score an independently archived plan against post-registration donor outcomes."""
    digest = prospective.get("preregistrationSha256")
    if not isinstance(digest, str) or not re.fullmatch("[0-9a-f]{64}", digest):
        return False
    path = protocol_directory / (digest + ".json")
    if not path.is_file() or B._sha256_file(path) != digest:
        return False
    def timestamp(value):
        dt = datetime.fromisoformat(value.replace("Z", "+00:00"))
        if dt.utcoffset() is None:
            raise ValueError("Registration and measurement times need a timezone")
        return dt

    try:
        plan = json.loads(path.read_text())
        registered = timestamp(plan["registeredAt"])
        if not plan["registryUrl"].startswith("https://"):
            return False
        genes = plan["targetGenes"]
        bounds = plan["acceptableRnaLog2FCRange"]
        target_doses = plan["recommendedDoseNmByDonor"]
        fraction = plan["minimumDonorSuccessFraction"]
        if (not genes or len(set(genes)) != len(genes) or len(bounds) != 2
                or not all(math.isfinite(x) for x in bounds) or bounds[0] >= bounds[1]
                or not 0 < fraction <= 1 or len(target_doses) < 2
                or not all(math.isfinite(v) and v > 0 for v in target_doses.values())):
            return False
        observed = prospective["heldOutRnaOutcomes"]
        ids = [r["donorId"] for r in observed]
        train = {str(r.get("donorId") or r.get("donor") or r.get("subjectId") or "").strip() for r in calibration_rows}
        if ("" in train or len(set(ids)) != len(ids) or set(ids) != set(target_doses)
                or set(ids) & train or plan["rnaEstimand"] not in ("mean", "median")):
            return False
        success = 0
        for row in observed:
            donor = row["donorId"]
            measure = row["geneLog2FC"]
            if (timestamp(row["measuredAt"]) <= registered or set(measure) != set(genes)
                    or row["administeredDoseNm"] != target_doses[donor]
                    or not all(math.isfinite(x) and type(x) in (int, float) for x in measure.values())):
                return False
            values = sorted(measure.values())
            n = len(values)
            response = (math.fsum(values) / n if plan["rnaEstimand"] == "mean"
                        else (values[(n-1)//2] + values[n//2]) / 2)
            success += bounds[0] <= response <= bounds[1]
        return success / len(ids) >= fraction
    except (KeyError, TypeError, ValueError, AttributeError, OSError):
        return False


def validate_external_evidence(doc: dict[str, Any], stage: str, reference_hash: str) -> tuple[bool, str]:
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

    code_hashes = manifest.get("codeFilesSha256") or {}
    if (
        manifest.get("externalEvidenceSchemaVersion") != B.EXTERNAL_EVIDENCE_SCHEMA_VERSION
        or manifest.get("modelVersion") != A.MODEL_VERSION
        or manifest.get("codeProvenanceVersion") != A.CODE_PROVENANCE_VERSION
        or manifest.get("analysisStateSchemaVersion") != A.ANALYSIS_STATE_SCHEMA_VERSION
        or manifest.get("referenceDbContentHash") != reference_hash
        or not all(code_hashes.get(name) == B._sha256_file(REPO_ROOT / name) for name in (
            "server/analysis.py", "scripts/run_benchmark_evaluation.py",
        ))
    ):
        return False, "Evidence schema, engine source, or reference database does not match this build"

    if stage in ("libraries", "mock"):
        lock_path = REPO_ROOT / "data/validation/v1_22_5_replay_digests.json"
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
        if code_hashes.get("scripts/replay_geo_libraries.py") != B._sha256_file(REPO_ROOT / "scripts/replay_geo_libraries.py"):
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
        if replay_hash != published_digest:
            return False, "Library replay differs from the frozen release"
        return True, "Verified 58 libraries, 28 batch-matched contrasts and independent replay"

    if stage == "mock":
        report = doc.get("externalMockControlledValidation") or {}
        if report.get("executed") is not True or not is_digest(report.get("manifestSha256")):
            return False, "Missing executed external mock benchmark and frozen input manifest"
        protocol_path = REPO_ROOT / "data/validation/v1_22_5_external_protocol.json"
        sources = ("scripts/replay_external_hela.py", "scripts/benchmark_rank_contrast.py",
                   "scripts/prepare_geo_hek293t.py")
        if (manifest.get("externalProtocolSha256") != B._sha256_file(protocol_path)
                or any(code_hashes.get(src) != B._sha256_file(REPO_ROOT / src) for src in sources)):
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
                    or eligibility.get("estimable") is not True or eligibility.get("ciEstimable") is not True
                    or cohort.get("studyAccession") != study["studyAccession"]
                    or cohort.get("controlType") != study["controlType"]
                    or cohort.get("mockSampleIds") != control_ids or cohort.get("treatedSampleIds") != treated_ids
                    or cohort.get("perturbedMirna") != contrast["guide"]
                    or cohort.get("appliedPerturbationEffect") != protocol["perturbationEffect"]
                    or comparison.get("status") != "evaluated"
                    or comparison.get("method") != "independent_arm_bootstrap"
                    or comparison.get("conditionalOnFixedRanks") is not True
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
                    bounds = row.get("ci95") or []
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
                    if abs(row["difference"] - delta) > 1e-6 or any(abs(x-y) > 1e-6 for x,y in zip(row["ci95"], ci)):
                        return False, f"Resampled interval differs for {cohort_id}"
            except (ValueError, KeyError, TypeError, AttributeError, OverflowError) as exc:
                return False, f"Invalid sample evidence for {cohort_id}: {exc}"
        replay_digest = external.primary_result_digest(doc)
        runs = doc.get("independentReplay") or {}
        if not all(runs.get(k) == replay_digest for k in ("firstResultSha256", "secondResultSha256")):
            return False, "Independent raw-to-endpoint reproduction missing or inconsistent"
        if replay_digest != published_digest:
            return False, "External replay differs from the frozen release"
        return True, "Both frozen external studies complete, all four contrasts scored in both directions"

    if stage == "prospective":
        prospective = doc.get("prospectiveExperiment") or {}
        dose_input = prospective.get("doseObservations")
        mediation_input = prospective.get("mediationInputs") or {}
        evidence = mediation_input.get("experimental_blinded_evidence") or {}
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
        mediation = A.verify_specific_mediation_pathway(**mediation_input)
        concordance = mediation.get("experimentalConcordance") or {}
        dose = A.evaluate_multistage_dose_calibration_series(
            dose_input, prospective.get("frozenDoseModelCurve"),
            baseline_endogenous_share_pct=prospective.get("baselineEndogenousLoadedSharePct"),
        )
        passed = (
            concordance.get("completeIntracellularMediationProven") is True
            and concordance.get("batchConfounded") is False
            and concordance.get("rawMultiAssayUnitsVerified") is True
            and dose.get("canRecommendSingleConcentrationNm") is True
            and validate_prospective_rna_trial(prospective, dose_input, REPO_ROOT / "data/validation/registered_protocols")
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
        def records(bundle, name, families):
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
    with sqlite3.connect(":memory:") as conn, tempfile.TemporaryDirectory() as tmp:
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
            # Check how Reverse MiRAGE evaluates KDM2A & pure 3prime_comp targets
            with tempfile.TemporaryDirectory() as td3:
                p3 = Path(td3)
                # Build synthetic expression shift on MARCH4 (pure 3'-comp for miR-17-5p) & KDM2A
                rev_src = inspect.getsource(A._run_option_reverse_mirage_impl)
                uses_min_bug = "min(float(r_d[6]) for r_d in recs_gn_dom)" in rev_src
                eval_kdm = A.evaluate_family_gene_with_site_usage(
                    dict(prow_kdm),
                    s_recs_kdm,
                    gene_isoform_ratios=None,
                    utr_isoform_profiles=None,
                    site_isoform_ratios=None,
                    **(
                        {"site_records_authoritative": True}
                        if "site_records_authoritative" in inspect.signature(A.evaluate_family_gene_with_site_usage).parameters
                        else {}
                    ),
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
                    abs(eff_aff_kdm - exp_kdm_3sites) <= 1e-5 and (not uses_min_bug),
                    {"kdm2a_eff_aff": eff_aff_kdm, "expected_eff_aff": exp_kdm_3sites, "uses_min_bug": uses_min_bug},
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
                src_a = inspect.getsource(A)
                stale_key = '"ago2IpBaselineProvenance"' in src_a
                md_b = p6.get("matchingDiagnosticsDataB") or p6.get("matchingDiagnostics") or {}
                loaded_b = float(md_b.get("loadedAgo2PerMrna", 0.048))
                # Baseline total loaded is 0.048; after knocking out 80% of miRNA, total loaded MUST drop (< 0.044), NOT stay at 0.048!
                _rec(
                    "R24-06_ago2_ip_ko_saturable_loading_regularity_and_state_key_parity",
                    loaded_b < 0.044 and (not stale_key),
                    {"post_ko_loaded_ago2_per_mrna": loaded_b, "baseline_loaded": 0.048, "stale_state_key_present": stale_key},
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

        # R24-10: Standalone witness replay in isomir CSV (`canonicalMinWitness`) & perturbation (>25 sign flips + masks)
        try:
            src_iso = inspect.getsource(A.run_option_isomir)
            has_typo = '"minCanonicalWitness"' in src_iso
            src_pert = inspect.getsource(A.run_option_mirna_perturbation)
            trunc25_bug = 'for item in top_ambiguous_genes' in src_pert and 'amb_witness_by_gene' in src_pert
            _rec(
                "R24-10_standalone_witness_replay_isomir_csv_and_perturbation_masks_rank25plus",
                (not has_typo) and (not trunc25_bug),
                {"isomir_csv_key_typo_present": has_typo, "stage1_witness_truncated_at_top25": trunc25_bug},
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

        # R24-15: Reverse MiRAGE residual sandwich covariance, df_res, chi2-unbiased s0_sq & unmeasured baseline
        try:
            rev_src = inspect.getsource(A._run_option_reverse_mirage_impl)
            has_bad_df = "min(int(round(d0_eb)) + int(df_res)" in rev_src
            has_unmeas_bug = 'has_base_loss = float(c["fam_share"]) > 0.0' in rev_src
            has_perm_cond = "conditional_perm_q_value" in rev_src or "perm_cond_z" in rev_src
            _rec(
                "R24-15_reverse_mirage_correlated_sandwich_df_res_smyth_eb_and_unmeasured_panel",
                (not has_bad_df) and (not has_unmeas_bug) and has_perm_cond,
                {"bad_4_plus_df_res_present": has_bad_df, "unmeasured_loss_drop_bug": has_unmeas_bug, "has_perm_cond": has_perm_cond},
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
                            "directTargetMedianLog2FC": -0.012 * sh_v,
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
                            "directTargetMedianLog2FC": -0.01 * sh_v,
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
                            "directTargetMedianLog2FC": -0.01 * sh_v,
                        }
                    )
            cal_unbal = A.evaluate_multistage_dose_calibration_series(unbal, mcurve20, baseline_endogenous_share_pct=0.0)
            ec50_unbal = float((cal_unbal.get("fittedParameters") or {}).get("ec50Nm") or 999.0)
            dr_src = inspect.getsource(A.run_option_mimic_dose_response)
            hardcoded_tier = '"validationMaturityTier": "exploratory_unvalidated"' in dr_src
            _rec(
                "R24-20_dose_calibration_capped_lower_bound_curve_jacobian_pi_and_alternating_donor_fit",
                lo500 is not None and float(lo500) <= 500.0 + 1e-6 and abs(ec50_unbal - 5.0) <= 0.75 and (not hardcoded_tier),
                {"lo500_nm": lo500, "unbalanced_ec50_nm": ec50_unbal, "hardcoded_exploratory_tier": hardcoded_tier},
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
                b_src = inspect.getsource(B.main)
                hek_passes_id_map = "id_to_gene=hek.get(" in b_src
                loaded23 = B.load_replicate_library_matrix_override(
                    mat_p,
                    ["hsa-miR-124-3p"],
                    id_to_gene={"ENST00000371953.8": "PTEN", "ENST00000280154.7": "PDCD4", "ENST00000229239.9": "GAPDH"},
                    scale_spec=json.loads(man_p.read_text(encoding="utf-8")),
                )
                reps_cond = loaded23.get("replicates_by_condition") or {}
                has_mock = "mock" in reps_cond and len(reps_cond["mock"]) == 3
                _rec(
                    "R24-23_benchmark_stage5_hek_enst_mapping_and_mock_library_retention",
                    hek_passes_id_map and has_mock and ("PTEN" in loaded23.get("genes", [])),
                    {"main_passes_hek_id_to_gene": hek_passes_id_map, "mock_retained_count": len(reps_cond.get("mock", []))},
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
                main_passes_mock_cols = "mock_columns_by_cohort=" in b_src
                var24 = B.compute_frozen_panel_between_sample_variance(
                    triplets24,
                    {"HEK293FT_EvalSet_12_LOO": ds_hek},
                    mock_columns_by_cohort={"HEK293FT_EvalSet_12_LOO": {"mock"}},
                )
                _rec(
                    "R24-24_benchmark_stage7_mock_replicate_panel_variance_reachable",
                    main_passes_mock_cols and var24.get("powerDesignStatus") == "confirmed_mock_biological_replicate_variance",
                    {"main_passes_mock_cols": main_passes_mock_cols, "powerDesignStatus": var24.get("powerDesignStatus")},
                )
        except Exception as exc:
            _rec("R24-23_benchmark_stage5_hek_enst_mapping_and_mock_library_retention", False, {"error": repr(exc)})
            _rec("R24-24_benchmark_stage7_mock_replicate_panel_variance_reachable", False, {"error": repr(exc)})

        # R24-25: Benchmark honest missing-archive diff, active audit wiring & 5nt_linear acute benchmark
        try:
            b_src = inspect.getsource(B.main)
            fake_self_diff = "else dict(live_v112_row)" in b_src
            calls_r23 = "run_section19_v1_20_0_round23_audits(" in b_src
            runs_5nt_acute = '"5nt_linear"' in b_src
            _rec(
                "R24-25_benchmark_honest_missing_archive_diff_section20_wiring_and_5nt_linear",
                (not fake_self_diff) and calls_r23 and runs_5nt_acute,
                {"fake_self_diff_present": fake_self_diff, "calls_section19": calls_r23, "runs_5nt_linear_acute": runs_5nt_acute},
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
            sig_m14 = inspect.signature(B._make_state_v14)
            def_sink = sig_m14.parameters["unindexed_guide_background_sink"].default
            _rec(
                "R25-01_benchmark_public_config_sink_parity_and_provenance_hashes",
                abs(float(def_sink) - float(A.DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY)) <= 1e-9,
                {"benchmark_default_sink": def_sink, "public_default_sink": A.DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY},
            )
        except Exception as exc:
            _rec("R25-01_benchmark_public_config_sink_parity_and_provenance_hashes", False, {"error": repr(exc)})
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
            "id": "EXT-03_stage7_prospective_wetlab_multidose_and_crispr_rescue_executed",
            "category": "external_empirical_dataset",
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
    if precomputed_unit_counts is not None:
        if len(precomputed_unit_counts) == 4:
            ut_passed, ut_total, ut_skipped, ut_failed_ids = precomputed_unit_counts  # type: ignore[misc]
        else:
            ut_passed, ut_total, ut_failed_ids = precomputed_unit_counts  # type: ignore[misc]
            ut_skipped = 0
    else:
        # 1) Run unittest suite silently and capture per-test pass/fail/skip count (NEVER count skipped as passed!)
        loader = unittest.TestLoader()
        suite = loader.discover(str(REPO_ROOT / "tests"))
        stream = io.StringIO()
        runner = unittest.TextTestRunner(stream=stream, verbosity=0)
        ut_res = runner.run(suite)
        ut_total = int(ut_res.testsRun)
        ut_failed = len(ut_res.failures) + len(ut_res.errors)
        ut_skipped = len(ut_res.skipped)
        ut_passed = max(0, ut_total - ut_failed - ut_skipped)
        ut_failed_ids = [str(t[0]) for t in (ut_res.failures + ut_res.errors)]

    # 2) Run R21..R23 + real-DB counterexample suite (both with & without NumPy)
    with tempfile.TemporaryDirectory() as tmp_ce:
        ce_doc = ce_gen.generate_verification_report(Path(tmp_ce) / "ce_check.json")
    ce_items = list(ce_doc.get("counterexamples") or [])
    ce_passed = sum(1 for x in ce_items if bool(x.get("passed")))
    real_db_ok = bool((ce_doc.get("productionReferenceDbSpotCheck") or {}).get("passed"))
    hist_total = len(ce_items) + 1
    hist_passed = ce_passed + (1 if real_db_ok else 0)

    # 3) Run Round-24 scientific, parity, DB & benchmark-evaluator checks + external dataset checks
    real_db_path = REPO_ROOT / "data" / "reference.sqlite"
    if not real_db_path.is_file():
        real_db_path = REPO_ROOT.parent / "data" / "reference.sqlite"
    r24_and_ext = run_round24_scientific_checks(real_db_path)
    r24_items = [x for x in r24_and_ext if x["category"] == "round24_scientific_gate"]
    ext_items = [x for x in r24_and_ext if x["category"] == "external_empirical_dataset"]
    r24_passed = sum(1 for x in r24_items if x["passed"])
    ext_passed = sum(1 for x in ext_items if x["passed"])

    total_items = ut_total + hist_total + len(r24_items) + len(ext_items)
    passed_items = ut_passed + hist_passed + r24_passed + ext_passed
    pct = round(100.0 * passed_items / max(1, total_items), 2)

    software_total = ut_total + hist_total + len(r24_items)
    software_passed = ut_passed + hist_passed + r24_passed
    software_pct = round(100.0 * software_passed / max(1, software_total), 2)

    readiness = None
    if precomputed_unit_counts is None and software_total > 0 and software_passed == software_total:
        readiness = 85
        for target, item in zip((90, 95, 100), ext_items):
            if not item["passed"]:
                break
            readiness = target
    summary = {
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
    pre_ut = (
        (ns.unit_passed, ns.unit_total, ns.unit_skipped, [])
        if (ns.unit_passed is not None and ns.unit_total is not None)
        else None
    )
    s = evaluate_all_criteria(precomputed_unit_counts=pre_ut)
    print(
        f"SCIENTIFIC_READINESS: {s['scientificReadinessPct']} | CHECKS: {s['passedItems']} / {s['totalItems']} = {s['achievementPct']:.1f}% "
        f"(software+DB: {s['softwareAndDbPassedItems']} / {s['softwareAndDbTotalItems']} = {s['softwareAndDbAchievementPct']:.1f}%, "
        f"elapsed={s['elapsedSeconds']}s)"
    )
    if s["breakdown"]["unitTests"]["failedIds"]:
        print("FAILED_UNIT_TESTS:", s["breakdown"]["unitTests"]["failedIds"][:10])
    if s["breakdown"]["round24ScientificAndParityGate"]["failedIds"]:
        print("FAILED_R24_ITEMS:", s["breakdown"]["round24ScientificAndParityGate"]["failedIds"])
