import csv
import math
import sqlite3
import tempfile
import unittest
from pathlib import Path
from unittest import mock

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
        with (sqlite3.connect(":memory:") as conn, tempfile.TemporaryDirectory() as temp,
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
        path = Path(__file__).resolve().parents[1] / "data/validation/v1_22_5_external_mock_validation.json"
        original = json.loads(path.read_text())
        ref = original["reproducibility_manifest"]["referenceDbContentHash"]
        self.assertTrue(gate.validate_external_evidence(original, "mock", ref)[0])
        for problem, reason in (("interval", "Direct target"), ("control", "Frozen raw"), ("rank", "Resampled interval")):
            doc = deepcopy(original)
            results = doc["externalMockControlledValidation"]["cohortResults"]
            if problem == "interval":
                results[0]["effectSizeSummaryWith95Ci"]["ci95"] = None
            elif problem == "control":
                results[1]["mockMatrixSha256"] = results[2]["mockMatrixSha256"]
            else:
                key = "loading_competition_only/hits_up_at_20"
                results[0]["frozenRankComparison"]["contrastsVsCalibratedLinear"][key]["ci95"] = [-20,-20]
            # The semantic check must detect the inconsistency even if the envelope is rehashed.
            digest = primary_result_digest(doc)
            doc["independentReplay"] = {"firstResultSha256":digest, "secondResultSha256":digest}
            passed, detail = gate.validate_external_evidence(doc, "mock", ref)
            self.assertFalse(passed)
            self.assertIn(reason, detail)

    def test_prospective_rna_goal_uses_frozen_outcomes_and_new_donors(self):
        import hashlib
        import json
        from scripts.evaluate_goal_criteria import validate_prospective_rna_trial
        plan = {"registeredAt":"2026-11-01T12:00:00Z", "registryUrl":"https://example.org/study",
                "rnaEstimand":"median", "acceptableRnaLog2FCRange":[-.6,-.4], "targetGenes":["A","B","C"],
                "recommendedDoseNmByDonor":{"new1":2,"new2":3}, "minimumDonorSuccessFraction":1}
        with tempfile.TemporaryDirectory() as tmp:
            data = json.dumps(plan).encode()
            digest = hashlib.sha256(data).hexdigest()
            folder = Path(tmp)
            (folder/(digest+".json")).write_bytes(data)
            obs = [{"donorId":donor,"administeredDoseNm":dose,"measuredAt":"2026-11-03T00:00:00Z",
                    "geneLog2FC":{"A":-.5,"B":-.5,"C":-2.0}} for donor,dose in plan["recommendedDoseNmByDonor"].items()]
            doc = {"preregistrationSha256":digest,"heldOutRnaOutcomes":obs}
            self.assertTrue(validate_prospective_rna_trial(doc, [{"donorId":"training"}], folder))
            self.assertFalse(validate_prospective_rna_trial(doc, [{"donorId":"new1"}], folder))
            obs[0]["geneLog2FC"] = {"A":0,"B":0,"C":-1.5}
            self.assertFalse(validate_prospective_rna_trial(doc, [{"donorId":"training"}], folder))
