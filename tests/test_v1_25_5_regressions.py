"""MiRAGE 1.25.5 regression tests with analytically checkable answers."""
from __future__ import annotations

import math
import tempfile
import unittest
from pathlib import Path

from mirage_core.biophysics import (
    apply_pre_steady_state_relaxation,
    calibrate_gene_channels,
    calibrate_perturbation_log2fc,
    evaluate_two_stage_biophysical_audit,
)
from mirage_core.presets import DEFAULT_CANONICAL_PRESET_ID, PRESET_REGISTRY


class ScientificRegressionTests(unittest.TestCase):
    def test_bidirectional_cancellation_and_channel_closure(self):
        for direction in (-1, 1):
            for e in (0.0, -1e-14, 1e-14, -1e-10, 1e-10, -1e-4, 1e-4):
                direct = direction * 0.1
                displacement = -direct + e
                total, _, ch = calibrate_gene_channels(
                    e, baseline_survival_a=0.5, is_direct_target=True,
                    perturbed_mirna_log2fc=direct,
                    endogenous_displacement_log2fc=displacement,
                )
                self.assertLessEqual(abs(total), 2.25 * abs(e))
                self.assertGreaterEqual(total * e, 0)
                self.assertGreater(direction * ch["calibrated_perturbed_mirna_log2fc"], 0.18)
                self.assertLess(direction * ch["calibrated_other_mirnas_log2fc"], -0.18)
                self.assertAlmostEqual(sum(v for k, v in ch.items() if k.startswith("calibrated_")
                                           and "headroom" not in k), total, places=14)

    def test_tf_offset_survives_raw_total_zero(self):
        y, _, channels = calibrate_gene_channels(
            0.0, tf_cascade_log2fc=0.1, perturbed_mirna_log2fc=-0.1,
            is_direct_target=True, baseline_survival_a=0.5,
        )
        self.assertAlmostEqual(y, -0.084)
        self.assertAlmostEqual(channels["calibrated_tf_cascade_log2fc"], 0.1)

    def test_zero_ceiling_and_invalid_effect(self):
        y, _, ch = calibrate_gene_channels(0.1, baseline_survival_a=1.0,
                                           perturbed_mirna_log2fc=0.1)
        self.assertEqual(y, 0.0)
        self.assertEqual(ch["calibrated_perturbed_mirna_log2fc"], 0.0)
        with self.assertRaises(ValueError):
            calibrate_perturbation_log2fc(float("nan"))

    def test_tiny_time_matches_first_order_limit(self):
        for effect in (-1.0, 1.0):
            ans = apply_pre_steady_state_relaxation(effect, baseline_survival=0.5,
                                                    assay_duration_hours=1e-17)
            first = (2**effect - 1) * 1e-17 / (9 * 0.5 * 2**effect)
            self.assertAlmostEqual(ans / first, 1.0, places=13)

    def test_batch_jackknife_and_signed_test_share_the_estimator(self):
        rows = [{"batchId": str(i), "nReplicateContrasts": n,
                 "withinBatchMeanFwlSpearman": z, "batchContributionToGrandMean": n*z/6}
                for i, (n, z) in enumerate(((1, 0.1), (2, -0.2), (3, 0.5)))]
        audit = evaluate_two_stage_biophysical_audit(
            contrast_records=[], gene_occupancy_rows=[], batch_records=rows,
        )["stage2PostBindingOrthogonalAudit"]
        self.assertAlmostEqual(audit["meanOccupancyOrthogonalResidualSpearman"], 0.2)
        deleted = [1.1/5, 1.6/4, -0.3/3]
        se = math.sqrt(2/3 * sum((v - sum(deleted)/3)**2 for v in deleted))
        self.assertAlmostEqual(audit["batchBlockJackknifeSe"], se, places=6)
        with self.assertRaises(ValueError):
            evaluate_two_stage_biophysical_audit(contrast_records=[], gene_occupancy_rows=[],
                batch_records=rows, leave_one_batch_out_means=[0, 0, 0])

    def test_fold_excludes_treatment_and_shared_controls(self):
        from scripts.replay_geo_libraries import _disjoint_training_indices
        ids = list(map(frozenset, ["ab", "ca", "db", "ef"]))
        self.assertEqual(_disjoint_training_indices(ids, 0), (3,))
        with self.assertRaises(ValueError):
            _disjoint_training_indices(ids[:3], 0)

    def test_null_fpr_is_not_the_leader_q(self):
        from scripts.replay_modality_and_chronic import _null_min_q
        data = {"topDrivers": [{"analytic_q_value": 0.9}], "_minimumAnalyticQ": 0.04999993}
        self.assertLess(_null_min_q(data), 0.05)
        for missing in (None, math.nan, math.inf, -1.0):
            with self.assertRaises(ValueError):
                _null_min_q({"_minimumAnalyticQ": missing})

    def test_auc_alias_is_real_metric(self):
        from scripts.run_benchmark_evaluation import evaluate_perturbation_metrics_v14
        observed = {str(i): (-1.0 if i < 5 else 0.0) for i in range(20)}
        scores = evaluate_perturbation_metrics_v14(observed, observed, set(), set(), math.log2(1.5))
        self.assertEqual(scores["roc_down_all"], 1.0)
        self.assertEqual(scores["roc_down"], scores["roc_down_all"])

    def test_accession_not_mre_amounts(self):
        from scripts.run_official_mirbooking_cli import _quantity_rows
        with tempfile.TemporaryDirectory() as tmp:
            fa, tsv = Path(tmp)/"target.fa", Path(tmp)/"quant.tsv"
            fa.write_text(">TX1\nACGU\n")
            head = "target_accession\ttarget_quantity\n"
            tsv.write_text(head + "TX1\t3\n")
            self.assertEqual(_quantity_rows(tsv, fa, "target"), {"TX1": 3.0})
            for bad in ("TX1\t3\nTX1\t3\n", "TX1:1-2\t4\n", "TX1\tNaN\n"):
                tsv.write_text(head + bad)
                with self.assertRaises(ValueError):
                    _quantity_rows(tsv, fa, "target")

    def test_release_does_not_refit_gains_or_drop_previous_profile(self):
        self.assertEqual(DEFAULT_CANONICAL_PRESET_ID, "paper_benchmark_v1_25_6")
        opts = lambda k: {f: v for f, v in PRESET_REGISTRY[k].items()
                          if f not in {"id", "label", "presetFidelityScope"}}
        self.assertEqual(opts("paper_benchmark_v1_25_4"), opts(DEFAULT_CANONICAL_PRESET_ID))
        self.assertEqual(opts("paper_benchmark"), opts(DEFAULT_CANONICAL_PRESET_ID))

    def test_negative_non_target_is_not_derepression(self):
        from server import analysis as analysis
        if __package__:
            from .test_v1_25_4_comprehensive import _build_v1254_fixture_db
        else:
            from test_v1_25_4_comprehensive import _build_v1254_fixture_db
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = _build_v1254_fixture_db(root / "demo.sqlite")
            run = analysis.run_analysis(db, {
                "tissue": "liver", "condition": "normal", "inputType": "ngs",
                "dataUseAcknowledged": True, "options": {"presetProfile": DEFAULT_CANONICAL_PRESET_ID},
                "pastedText": "miRNA,expression\nhsa-let-7a-5p,900\nhsa-miR-155-5p,1400\n",
                "baselineRnaText": "Gene_Symbol,TPM\nHMGA2,100\nSOCS1,100\nGAPDH,999800\n",
            }, root / "jobs")
            for effect, sign in (("down_ko", -1), ("mimic_50pct", 1)):
                result = analysis.run_option_mirna_perturbation(db, {
                    "jobId": run["jobId"], "mirna": "hsa-miR-155-5p", "effect": effect,
                    "tfCascadeMode": "off", "evaluateDoseStability": False, "_returnInMemoryRows": True,
                }, root / "jobs")
                row = next(r for r in result["inMemoryDataBRows"] if r["Gene_Symbol"] == "HMGA2")
                self.assertGreater(row["calibrated_log2_fold_change"] * sign, 0.15)
                self.assertEqual(row["nonlinear_phenomenon_class"] == "phenomenon_1_ago2_hijack_derepression", sign > 0)

    def test_partition_against_enumerated_microstates(self):
        """Check both the closed-form and dynamic-programming paths."""
        import random
        from mirage_core.biophysics import (
            cooperative_boltzmann_factor as omega,
            eval_cooperative_transfer_matrix_with_adjacent_pairs as solve,
        )
        rng = random.Random(1255)
        for case in range(360):
            n, gap = 2 + case % 7, (0, 7, 13)[case % 3]
            starts = [rng.randrange(160) for _ in range(n)]
            spans = sorted(((a, a+rng.randrange(5, 9)) for a in starts), key=lambda t: t[1])
            activity = [10**rng.uniform(-6, 6) for _ in range(n)]
            ln_z, occupancy, cov, pairs = solve(spans, activity, steric_gap_nt=gap, compute_cov=True)
            weights = []
            for mask in range(1 << n):
                ids = [i for i in range(n) if mask & (1 << i)]
                w = math.prod(activity[i] for i in ids)
                w *= math.prod(omega(spans[j][0]-spans[i][1]-1, steric_gap_nt=gap)
                               for i, j in zip(ids, ids[1:]))
                weights.append(w)
            partition = math.fsum(weights)
            def probability(required, mask):
                return math.fsum(w for k, w in enumerate(weights) if k & mask == required) / partition
            self.assertAlmostEqual(math.log(partition), ln_z, delta=1e-11)
            expected = [probability(1 << i, 1 << i) for i in range(n)]
            for i in range(n):
                self.assertAlmostEqual(occupancy[i], expected[i], delta=1e-11)
                for j in range(i, n):
                    both = (1 << i) | (1 << j)
                    joint = probability(both, both)
                    self.assertAlmostEqual(cov[i][j], joint - expected[i] * expected[j], delta=1e-11)
                    if i < j and 8 <= spans[j][0] - spans[i][1] - 1 <= 35:
                        adj = probability(both, (1 << (j+1)) - (1 << i))
                        self.assertAlmostEqual(pairs.get((i, j), 0.0), adj, delta=1e-11)
