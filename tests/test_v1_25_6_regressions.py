"""Release 1.25.6. Numerical identities, audit independence and ranking."""
import math
import random
import unittest

from mirage_core import biophysics as physics
from mirage_core import sc_rewiring
from mirage_core.perturbation_orchestrator import _time_align_uncertainty, _tf_time_gate
from mirage_core.presets import DEFAULT_CANONICAL_PRESET_ID, resolve_preset_options
from scripts import benchmark_rank_contrast as rank
from scripts import evaluate_goal_criteria as criteria
from scripts import replay_geo_libraries as replay


class CalibrationAndTimeTests(unittest.TestCase):
    def test_profiles_remain_compatible(self):
        self.assertEqual(DEFAULT_CANONICAL_PRESET_ID, "paper_benchmark_v1_25_6")
        self.assertEqual(resolve_preset_options(DEFAULT_CANONICAL_PRESET_ID),
                         resolve_preset_options("paper_benchmark_v1_25_5"))

    def test_internal_cancellation_retains_opposing_channels(self):
        for mode, expected in (("rate_space_kinetic_calibrated", 0.45), ("raw_biophysical", 0.2)):
            y, _, channels = physics.calibrate_gene_channels(
                0.0, baseline_survival_a=0.7, calibration_mode=mode,
                perturbed_mirna_log2fc=0, sibling_family_log2fc=-0.2, other_mirnas_log2fc=0.2)
            self.assertEqual(y, 0.0)
            self.assertAlmostEqual(channels["calibrated_sibling_family_log2fc"], -expected)
            self.assertAlmostEqual(channels["calibrated_other_mirnas_log2fc"], expected)
            self.assertEqual(channels["calibrated_nonlinear_interaction_log2fc"], 0)

    def test_nonfinite_channels_are_rejected(self):
        for key in ("perturbed_mirna_log2fc", "endogenous_displacement_log2fc", "tf_cascade_log2fc"):
            with self.assertRaises(ValueError):
                physics.calibrate_gene_channels(0.0, **{key: float("nan")})

    def test_raw_mode_scalar_vector_parity(self):
        for mode in physics.RAW_AMPLITUDE_MODES:
            raw = [-0.8, 0.0, 0.25]
            self.assertEqual([physics.calibrate_gene_channels(
                x, baseline_survival_a=0.7, calibration_mode=mode)[0] for x in raw], raw)
            if sc_rewiring.np is not None:
                self.assertEqual(sc_rewiring._calibrate_nondirect_genes_vec(
                    sc_rewiring.np.array(raw), sc_rewiring.np.full(3, 0.7),
                    calibration_mode=mode, indirect_gain=2.25).tolist(), raw)

    def test_extreme_ratios_and_short_half_life(self):
        for ratio in (2.0**-30, 0.25, 1.0, 4.0, 2.0**30):
            sa = min(0.5, 0.9 / ratio)
            half = 0.1
            for t in (0, 0.01, 0.1, 1e6):
                value = physics.apply_pre_steady_state_relaxation(
                    math.log2(ratio), baseline_survival=sa, assay_duration_hours=t,
                    basal_half_life_hours=half)
                e = 2 ** (-t/(half * sa * ratio))
                self.assertAlmostEqual(value, math.log2(e + (1-e)*ratio), places=9)
        for invalid in (0, -1, float("inf"), float("nan")):
            with self.assertRaises(ValueError):
                physics.apply_pre_steady_state_relaxation(
                    -1, baseline_survival=0.75, assay_duration_hours=1, basal_half_life_hours=invalid)

    def test_envelope_contains_scenario_specific_primary_and_delayed_tf(self):
        rng = random.Random(625)
        for t in (0, 1e-6, 0.1, 2.0, 24, 400):
            for tf in (False, True):
                for _ in range(20):
                    ss = [(rng.uniform(0.02, 0.98), rng.uniform(0.02, 0.98),
                           rng.uniform(-0.3, 0.3) if tf else 0.0) for _ in range(8)]
                    ps = [math.log2(b/a) for a, b, _ in ss]
                    ys = [v+z for v, (_, _, z) in zip(ps, ss)]
                    pt = [physics.apply_pre_steady_state_relaxation(
                        v, baseline_survival=a, assay_duration_hours=t)
                        for v, (a, _, _) in zip(ps, ss)]
                    yt = [v+z*_tf_time_gate(t, 9) for v, (_, _, z) in zip(pt, ss)]
                    row = dict(log2_fold_change=ys[0], primary_ago2_log2fc=ps[0],
                               isoform_min_log2fc=min(ys), isoform_max_log2fc=max(ys),
                               primary_isoform_min_log2fc=min(ps), primary_isoform_max_log2fc=max(ps))
                    _time_align_uncertainty(row, pt[0], yt[0], t, 9, tf)
                    for prefix, values in (("isoform", yt), ("primary_isoform", pt)):
                        self.assertLessEqual(row[prefix+"_min_log2fc"], min(values)+1e-12)
                        self.assertGreaterEqual(row[prefix+"_max_log2fc"], max(values)-1e-12)
                        if t:
                            self.assertIsNone(row[prefix+"_outer_min_log2fc"])
                            self.assertIsNone(row[prefix+"_achieved_max_log2fc"])


class StatisticalAuditTests(unittest.TestCase):
    def test_fold_identity_beats_equal_cardinality(self):
        rows = [dict(cohort="A", condition=str(i), treated=[f"t{i}"],
                     controlsByTreated=[[ctrl]]) for i, ctrl in enumerate(["x", "x", "y", "z"])]
        folds = [dict(condition=str(i), cohort="A", trainingContrastIndices=indices)
                 for i, indices in enumerate([[2,3], [2,3], [0,1,3], [0,1,2]])]
        self.assertTrue(criteria._verify_fold_membership(rows, folds))
        folds[0]["trainingContrastIndices"] = [1, 3]
        self.assertFalse(criteria._verify_fold_membership(rows, folds))
        self.assertFalse(criteria._verify_fold_membership(rows, []))

    def test_directional_topk_exact_fraction_for_ties(self):
        rng = random.Random(23)
        for n in [0, 2, 20, 41, 300]:
            scores = {i:rng.choice([-1, -1, 0, 0, 0, 1, 2]) for i in range(n)}
            for k in [1, 10, 20, 50]:
                for sign in (-1, 1):
                    out = rank.top_weights(scores, list(scores), sign, k)
                    self.assertAlmostEqual(math.fsum(out.values()), min(n,k))
                    for g, v in scores.items():
                        tied = list(scores.values()).count(v)
                        above = sum(sign*x > sign*v for x in scores.values())
                        self.assertEqual(out.get(g, 0), max(0, min(1, (k-above)/tied)))
        with self.assertRaises(ValueError):
            rank.top_weights({"a":float("nan")}, ["a"], 1)

    def test_fold_model_recovery_and_scalar_parity(self):
        # The standalone library benchmark requires NumPy. In a pure Python
        # installation the missing-dependency error must not become a zero fit.
        if sc_rewiring.np is None:
            with self.assertRaises(ImportError):
                replay._fit_closed_gains([])
            return
        rng = random.Random(1526)
        packed = []
        for i in range(3):
            weights, channels, raw = {}, {}, {}
            for g in range(96):
                d, j = rng.uniform(-1, 1), rng.uniform(-1, 1)
                h = rng.uniform(.05, 1.5)
                weights[g] = rng.uniform(1, 125)
                channels[g] = d+j, d, j, h
                raw[g] = physics.calibrate_gene_channels(
                    d+j, baseline_survival_a=2**-h, perturbed_mirna_log2fc=d,
                    endogenous_displacement_log2fc=j, direct_gain=1.65, indirect_gain=2.85)[0]
            shift = -math.log2(sum(weights[g]*2**y for g,y in raw.items())/sum(weights.values()))
            obs = {g:y+shift for g,y in raw.items()}
            record = ("A", i, obs, set(), channels, weights)
            fold = replay._prepare_calibration_fold(record)
            values, _ = replay._closed_prediction(fold, 1.65, 2.85)
            self.assertLess(max(abs(values-fold[-1])), 1e-12)
            self.assertAlmostEqual(fold[-2] @ 2**values, 1.0, places=13)
            packed.append(fold)
            with self.assertRaises(ValueError):
                replay._prepare_calibration_fold(("A", i, obs, set(), {}, weights))
        self.assertEqual(replay._fit_closed_gains(packed), (1.65, 2.85))
