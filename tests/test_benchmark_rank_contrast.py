import csv
import itertools
import math
import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts import benchmark_rank_contrast as rank
from scripts import prepare_geo_hek293t as coverage
from server.analysis import assess_sample_design_identifiability


class BiologicalRankContrastTests(unittest.TestCase):
    def test_paired_contrast_drops_donor_as_a_unit(self):
        genes = [f"G{i:02d}" for i in range(40)]
        control = [{g: scale for g in genes} for scale in (2.0, 10.0, 20.0)]
        treated = [{g: c[g] * (3.0 if g in genes[:20] and i == 0 else 1.0) for g in genes}
                   for i, c in enumerate(control)]
        obs = {g: sum(math.log2((t[g] + 0.1) / (c[g] + 0.1))
                      for c, t in zip(control, treated)) / len(control) for g in genes}
        # Use a lower response threshold here so the donor-specific effect crosses it.
        predictions = {model: {g: 1.0 if g in genes[:20] else 0.0 for g in genes} for model in rank.MODES}
        predictions[rank.LINEAR] = {g: 1.0 if g in genes[20:] else 0.0 for g in genes}
        ids = ["d1", "d2", "d3"]
        design = assess_sample_design_identifiability(["c1", "c2", "c3"], ["t1", "t2", "t3"],
                                                       control_units=ids, treatment_units=ids)
        result = rank.compare(obs, predictions, control, treated, design, threshold=0.4)
        self.assertEqual(result["method"], "paired_donor_bootstrap")
        self.assertEqual(result["resamplePatterns"], 10)
        self.assertEqual(result["orderedResamples"], 27)
        row = result["contrastsVsCalibratedLinear"]["continuous_langmuir/hits_up_at_20"]
        self.assertEqual(row["difference"], 20.0)
        self.assertEqual(row["leaveOneDonorOutDifference"], [0.0, 20.0, 20.0])
        del control[0][genes[0]]
        self.assertEqual(rank.compare(obs, predictions, control, treated, design)["reason"],
                         "missing_topk_expression_values")

    def test_two_per_arm_resampling_extrema_are_not_a_population_interval(self):
        evidence = {
            "rankWeights": {key: {model: {str(g): 1.0 for g in range(20)}
                                  for model in (*rank.MODES, rank.LINEAR)} for key in rank.METRICS},
            "observedDirectionsByDraw": {str(g): "000000000" for g in range(20)},
        }
        zero_in_range = 0
        values = {1, 2, 3, 4}
        for control in itertools.combinations(sorted(values), 2):
            evidence["libraryTargetMinusBackground"] = [*control, *sorted(values.difference(control))]
            _, _, effect = rank.score_frozen_evidence(evidence)
            lo, hi = effect["observedLibraryResamplingRange"]
            zero_in_range += lo <= 0 <= hi
            self.assertFalse(effect["ciEstimable"])
            self.assertEqual(effect["ci95"], [None, None])
        self.assertEqual(zero_in_range, 4)

    def test_top_k_uses_fractional_boundary_ties(self):
        genes = {str(i) for i in range(40)}
        weights = rank.top_weights({"0": 1.0}, genes, 1)
        self.assertEqual(weights["0"], 1.0)
        self.assertAlmostEqual(weights["1"], 19 / 39)
        self.assertAlmostEqual(sum(weights.values()), 20.0)

    def test_coverage_unions_isoforms_and_excludes_ambiguous_bases(self):
        features = {("chr1", "+"): [(0, 8, "A"), (4, 12, "A"), (8, 16, "B")]}
        self.assertEqual(coverage.exclusive_intervals(features),
                         {("chr1", "+"): [(0, 8, "A"), (12, 16, "B")]})

    def test_aligned_export_preserves_transcripts_and_deduplicates_annotations(self):
        from scripts import run_benchmark_evaluation as benchmark

        guide = "hsa-miR-1-3p"
        records = [
            ("G", "TX1", 2, 9, "8mer", -0.9, None, None, None, -2.0),
            ("G", "TX1", 2, 9, "7mer-m8", -0.3, None, None, None, -1.0),
            ("G", "TX2", 2, 9, "8mer", -0.8, None, None, None, -2.0),
        ]
        import contextlib
        with (contextlib.closing(sqlite3.connect(":memory:")) as conn, tempfile.TemporaryDirectory() as temp,
              mock.patch.object(benchmark.analysis_mod, "_get_db_binding_site_bundle", return_value={}),
              mock.patch.object(benchmark.analysis_mod, "_resolve_canonical_guide_db_site_records",
                                return_value=[records])):
            conn.execute("CREATE TABLE targetscan_family_member(canonical_name, targetscan_family)")
            folder = Path(temp)
            _, result = benchmark.score_official_mirbooking_identical_inputs(
                conn, baseline_mirna_weights={guide: 1.0}, perturbed_mirna_weights={guide: 2.0},
                baseline_tpm={"G": 1.0}, eval_genes={"G"}, out_dir=folder,
            )
            self.assertTrue(result["threeWayInputAlignmentAudit"]["threeWayInputAlignmentVerified"])
            with (folder / "aligned_mb.control.tsv").open() as fh:
                accessions = [r["target_accession"] for r in csv.DictReader(fh, delimiter="\t")]
            self.assertEqual(accessions, ["TX1:2-9", "TX2:2-9"])


class ReleaseEvidenceTests(unittest.TestCase):
    def test_comparator_is_invariant_to_alias_count_and_export(self):
        from scripts.evaluate_goal_criteria import check_comparator_invariance
        passed, detail = check_comparator_invariance()
        self.assertTrue(passed, detail)

    def test_comparator_is_continuous_at_zero_and_solves_near_stoichiometric_binding(self):
        from scripts import run_benchmark_evaluation as benchmark

        guides = {
            "m": [("G", "TX1", 1, 8, "8mer", -0.5, None, None, None, -6.5)],
            "competitor": [("H", "TX3", 1, 8, "8mer", -0.5, None, None, None, -2.0)],
            "trace": [("G", "TX2", 1, 8, "8mer", -0.5, None, None, None, -2.0)],
        }
        import contextlib
        with (contextlib.closing(sqlite3.connect(":memory:")) as conn, tempfile.TemporaryDirectory() as temp,
              mock.patch.object(benchmark.analysis_mod, "_get_db_binding_site_bundle",
                                return_value={"has_guide_sites": True, "by_guide": guides})):
            folder = Path(temp)
            conn.execute("CREATE TABLE targetscan_family_member(canonical_name,targetscan_family)")
            result = []
            for amount in (None, 0.0, 1e-15, 1e-9):
                ctrl, trt = {"m": 1, "competitor": 1}, {"m": 3, "competitor": 1}
                if amount is not None:
                    ctrl["trace"] = trt["trace"] = amount
                pred, meta = benchmark.score_official_mirbooking_identical_inputs(
                    conn, baseline_mirna_weights=ctrl, perturbed_mirna_weights=trt,
                    baseline_tpm={"G": 1, "H": 1}, eval_genes={"G", "H"},
                    total_mirna_pM=1000, total_mrna_pM=1000, out_dir=folder,
                )
                roundtrip, _ = benchmark.parse_mirbooking_native_pair(
                    folder / "aligned_mb.control.tsv", folder / "aligned_mb.perturbed.tsv", {"G", "H"}
                )
                self.assertAlmostEqual(pred["G"], roundtrip["G"], places=10)
                self.assertTrue(meta["massBalanceAudit"]["control"]["converged"])
                result.append(pred["G"])
            for value in result[1:]:
                self.assertAlmostEqual(value, result[0], places=7)
            del guides["trace"]  # Single annotated isoform for the analytic comparison.
            _, meta = benchmark.score_official_mirbooking_identical_inputs(
                conn, baseline_mirna_weights={"m": 1}, perturbed_mirna_weights={"m": 1},
                baseline_tpm={"G": 4.8, "background": 95.2}, eval_genes={"G"},
            )
            analytic = 24000 / (1 + math.sqrt(1 + 4 * math.exp(6.5) / 500 * 12000))
            self.assertAlmostEqual(meta["freeGuidePmControl"]["m"], analytic, places=8)
            self.assertTrue(meta["massBalanceAudit"]["control"]["converged"])

    def test_comparator_shared_site_matches_symmetric_two_guide_solution(self):
        from scripts import run_benchmark_evaluation as benchmark

        record = ("G", "TX1", 1, 8, "8mer", -0.5, None, None, None, -6.5)
        bundle = {"has_guide_sites": True, "by_guide": {"a": [record], "b": [record]}}
        import contextlib
        with (contextlib.closing(sqlite3.connect(":memory:")) as conn,
              mock.patch.object(benchmark.analysis_mod, "_get_db_binding_site_bundle", return_value=bundle)):
            conn.execute("CREATE TABLE targetscan_family_member(canonical_name,targetscan_family)")
            pred, meta = benchmark.score_official_mirbooking_identical_inputs(
                conn, baseline_mirna_weights={"a": 1, "b": 1}, perturbed_mirna_weights={"a": 1, "b": 1},
                baseline_tpm={"G": 4.8, "background": 95.2}, eval_genes={"G"},
            )
        analytic = 12000 / (1 + math.sqrt(1 + 4 * math.exp(6.5) / 500 * 12000))
        self.assertEqual(pred["G"], 0.0)
        for guide in ("a", "b"):
            self.assertAlmostEqual(meta["freeGuidePmControl"][guide], analytic, places=8)
        self.assertTrue(meta["massBalanceAudit"]["control"]["converged"])

    def test_rna_estimand_panel_and_donor_weighting_gate(self):
        import hashlib
        from server.analysis import evaluate_multistage_dose_calibration_series as evaluate

        curve = [{"realizedLoadedAgo2SharePct": s, "directTargetMeanLog2Drop": .015 * s,
                  "rnaTargetPanelSha256": hashlib.sha256(b"A").hexdigest()}
                 for s in (5, 10, 20, 30, 40, 50, 60)]
        def series(cultures, response_key, gene):
            rows = []
            for donor in range(4):
                for culture in range(cultures if donor == 0 else 1):
                    for dose in (1, 2, 5, 10, 20):
                        s = 60 * dose / ((2 if donor == 0 else 8) + dose)
                        rows.append({"donorId": str(donor), "cultureId": str(culture), "doseNm": dose,
                                     "ago2LoadedSharePct": s, "targetSiteOccupancy": .014 * s,
                                     "rnaTargetGenes": [gene],
                                     response_key: -.015 * s if response_key.startswith("direct") else .015 * s})
            return rows
        eval_rows = []
        for repeats in (1, 12):
            out = evaluate(series(repeats, "directTargetMedianLog2FC", "A"), curve, baseline_endogenous_share_pct=0)
            self.assertFalse(out["forwardResponseCalibrated"])
            self.assertFalse(out["experimentalConcentrationCalibrated"])
            self.assertTrue(out["loadingShareCurveEvaluated"])
            eval_rows.append(out["leaveOneDonorOutValidation"]["folds"])
        self.assertEqual(eval_rows[0], eval_rows[1])
        unmatched = evaluate(series(1, "rnaMeanDirectLog2Drop", "B"), curve, baseline_endogenous_share_pct=0)
        self.assertTrue(unmatched["rnaResponseCurveEstimandMatched"])
        self.assertEqual(unmatched["rnaResponseCalibrationStatus"], "estimand_or_panel_mismatch")
        self.assertFalse(unmatched["experimentalConcentrationCalibrated"])

    def test_donors_and_cultures_are_distinct_units(self):
        from server.analysis import evaluate_multistage_dose_calibration_series
        curve = [{"realizedLoadedAgo2SharePct": s, "directTargetMeanLog2Drop": 0.015*s} for s in (10,20,30,40,50)]
        for design, expected in (("one_donor", 1), ("four_donors", 4), ("unknown", 0)):
            rows = []
            for i in range(4):
                for dose in (1,2,5,10,20):
                    share = 60*dose/(5+dose)
                    row = {"doseNm":dose, "ago2LoadedSharePct":share, "targetSiteOccupancy":share*.014,
                           "rnaMeanDirectLog2Drop":share*.015, "cultureId":"C" if design=="four_donors" else f"C{i}"}
                    if design != "unknown":
                        row["donorId"] = f"D{i}" if design=="four_donors" else "D0"
                    rows.append(row)
            audit = evaluate_multistage_dose_calibration_series(rows, curve, baseline_endogenous_share_pct=0)
            donor = audit["recommendationByTarget"]["newUnseenDonor"]
            self.assertEqual(donor["identifiedDonors"], expected)
            cv = donor["leaveOneDonorOutValidation"] or {}
            self.assertEqual(cv.get("nDonorsHeldOut", 0), 4 if expected==4 else 0)
            for fold in cv.get("folds", []):
                self.assertNotIn(fold["donorId"], fold["trainingDonorIds"])
            self.assertTrue(audit["rnaResponseCurveEstimandMatched"])
            self.assertFalse(audit["prospectiveRnaTargetAttainmentVerified"])
        rows[0]["directTargetMedianLog2FC"] = -1
        with self.assertRaisesRegex(ValueError, "estimand"):
            evaluate_multistage_dose_calibration_series(rows, curve, baseline_endogenous_share_pct=0)

    def test_inconsistent_intervals_and_shared_controls_are_rejected(self):
        import json
        from copy import deepcopy
        from scripts import evaluate_goal_criteria as gate
        from scripts.replay_external_hela import primary_result_digest
        path = Path(__file__).resolve().parents[1] / "data/validation/v1_22_6_external_mock_validation.json"
        original = json.loads(path.read_text())
        ref = original["reproducibility_manifest"]["referenceDbContentHash"]
        # Live v1.23.0 build gate rejects archived v1.22.6 envelopes until re-executed on raw GEO inputs:
        self.assertFalse(gate.validate_external_evidence(original, "mock", ref, require_current_build=True)[0])
        # Semantic validator accepts intact archived v1.22.6 evidence and catches all 5 tamper modes:
        self.assertTrue(gate.validate_external_evidence(original, "mock", ref, require_current_build=False)[0])
        for problem, reason in (("interval", "Direct target"), ("control", "Frozen raw"),
                                ("rank", "Resampled interval"), ("cohort", "Individual differences"),
                                ("study", "Study means")):
            doc = deepcopy(original)
            results = doc["externalMockControlledValidation"]["cohortResults"]
            if problem == "interval":
                results[0]["effectSizeSummaryWith95Ci"]["ci95"] = None
            elif problem == "control":
                results[1]["mockMatrixSha256"] = results[2]["mockMatrixSha256"]
            elif problem == "cohort":
                results[0]["additionalHitsAt20VsCalibratedLinear"]["hits_up_at_20_LC_minus_CalibratedLinear"] = -8
            elif problem == "study":
                summary = doc["externalMockControlledValidation"]["stratifiedByDirectionSummary"]
                summary["gain_of_function"]["studyMeans"]["loading_competition_only/hits_up_at_20"]["GSE52530"] = -8
            else:
                key = "loading_competition_only/hits_up_at_20"
                results[0]["frozenRankComparison"]["contrastsVsCalibratedLinear"][key]["resamplingPercentileRange"] = [-20,-20]
            # The semantic check must detect the inconsistency even if the envelope is rehashed.
            digest = primary_result_digest(doc)
            doc["independentReplay"] = {"firstResultSha256":digest, "secondResultSha256":digest}
            passed, detail = gate.validate_external_evidence(doc, "mock", ref, require_current_build=False)
            self.assertFalse(passed)
            self.assertIn(reason, detail)

    def test_prospective_rna_goal_recomputes_dose_and_checks_independent_donors(self):
        import hashlib
        import json
        from scripts.evaluate_goal_criteria import validate_prospective_rna_trial
        from server.analysis import MODEL_VERSION

        train = [{"donorId": "training"}]
        curve = [{"realizedLoadedAgo2SharePct": 10.0, "medianAllDirectLog2FC": -.2},
                 {"realizedLoadedAgo2SharePct": 30.0, "medianAllDirectLog2FC": -.8}]
        panel_hash = hashlib.sha256(b"A\nB\nC").hexdigest()
        fitted = {"rnaResponseCalibrationStatus": "calibrated_on_matched_panel", "rnaResponseEstimand": "median",
                  "rnaTargetPanelSha256": panel_hash, "canRecommendSingleConcentrationNm": True,
                  "fittedDoseToShareParameters": {"baselineEndogenousLoadedSharePct": 0, "sMaxPct": 60, "ec50Nm": 4},
                  "validatedEmpiricalDomain": {"minDoseNm": 1, "maxDoseNm": 5}}
        plan = {"registeredAt": "2026-11-01T12:00:00Z", "registryUrl": "https://example.org/study",
                "rnaEstimand": "median", "acceptableRnaLog2FCRange": [-.6, -.4],
                "targetGenes": ["A", "B", "C"], "targetRnaLog2FC": -.5,
                "modelVersion": MODEL_VERSION, "frozenCalibrationSha256": rank.digest([train, curve, 0]),
                "recommendedDoseNmByDonor": {"new1": 2, "new2": 2}, "minimumDonorSuccessFraction": 1}
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)

            def validate(overrides):
                prereg = {**plan, **overrides}
                data = json.dumps(prereg).encode()
                digest = hashlib.sha256(data).hexdigest()
                (folder / (digest + ".json")).write_bytes(data)
                obs = [{"donorId": donor, "administeredDoseNm": dose, "measuredAt": "2026-11-03T00:00:00Z",
                        "geneLog2FC": {"A": -.5, "B": -.5, "C": -2.0}}
                       for donor, dose in prereg["recommendedDoseNmByDonor"].items()]
                doc = {"preregistrationSha256": digest, "heldOutRnaOutcomes": obs,
                       "frozenDoseModelCurve": curve, "baselineEndogenousLoadedSharePct": 0}
                return validate_prospective_rna_trial(doc, train, folder, dose_audit=fitted)

            self.assertTrue(validate({}))
            self.assertFalse(validate({"recommendedDoseNmByDonor": {"training": 2, "new2": 2}}))
            self.assertFalse(validate({"recommendedDoseNmByDonor": {"training ": 2, "new2": 2}}))
            self.assertFalse(validate({"recommendedDoseNmByDonor": {"new1": 3, "new2": 3}}))
            self.assertFalse(validate({"frozenCalibrationSha256": "f" * 64}))
