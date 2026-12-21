"""Comprehensive regression and counterexample test suite for MiRAGE v1.23.5 (schema 30).

Covers all 11 external reviewer counterexamples (Ext-1..Ext-11), Prime Editing pegRNA
strand/PAM/nick physics, decoupled 4-stage in-memory pipeline parity, SDK/CLI/Web option
unification, and clean-room Wheel installation and execution under both NumPy and Pure-Python.
"""
from __future__ import annotations

import csv
import io
import json
import math
import os
import sqlite3
import subprocess
import sys
import tempfile
import unittest
import zipfile
from contextlib import redirect_stdout
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from mirage_core import (  # noqa: E402
    ANALYSIS_STATE_SCHEMA_VERSION,
    CODE_PROVENANCE_VERSION,
    MODEL_VERSION,
    MirageEngine,
    classify_candidates,
    estimate_effects,
    export_files,
    solve_equilibrium,
)
from mirage_core.atlas_sidecar import (  # noqa: E402
    _UTR_MARKOV_STATIONARY,
    _UTR_MARKOV_TRANSITION,
    default_sidecar_npz_path,
    get_biophysical_sidecar_atlas,
    load_npz_arrays_dual_backend,
)
from mirage_core.biophysics import (  # noqa: E402
    apply_pre_steady_state_relaxation,
    compute_orthogonal_post_binding_efficacy,
)
from mirage_core.cli import main as cli_main  # noqa: E402
from mirage_core.coupled_isoform_fast import solve_single_gene_coupled_isoform_fast  # noqa: E402
from mirage_core.disambiguation import (  # noqa: E402
    build_ext03_preregistration_bundle,
    build_three_way_blinded_candidate_triage,
    compute_zero_site_blind_spot_summary,
    design_collinear_subspace_disambiguation,
)
from mirage_core.mediation import parse_ext03_four_arm_mediation_tsv  # noqa: E402
from mirage_core.presets import (  # noqa: E402
    CALIBRATION_COEFFICIENT_PROVENANCE,
    DEFAULT_CANONICAL_PRESET_ID,
    V1_23_5_CANONICAL_PRESET,
    resolve_preset_options,
)
from mirage_core.protocol_card import design_orthogonal_arm4_rescue_system  # noqa: E402
from scripts import evaluate_goal_criteria as eval_crit  # noqa: E402
from scripts import replay_external_hela as replay_hela  # noqa: E402
from scripts import replay_geo_libraries as replay_libs  # noqa: E402
from scripts import run_benchmark_evaluation as bench_mod  # noqa: E402
from scripts.init_db import (  # noqa: E402
    add_binding_site,
    add_family,
    add_mirna,
    add_prediction,
    apply_schema,
    seed_tissues,
)
from server import analysis as analysis_mod  # noqa: E402


def _revcomp_dna(seq: str) -> str:
    tr = str.maketrans("ACGTUacgtu", "TGCAAtgcaa")
    return seq.translate(tr)[::-1].upper()


def _build_test_reference_db(db_path: Path) -> Path:
    conn = sqlite3.connect(db_path)
    try:
        apply_schema(conn)
        seed_tissues(conn)
        add_mirna(conn, "hsa-miR-155-5p", "UUAAUGCUAAUCGUGAUAGGGGU", ["miR-155-5p"])
        add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
        add_mirna(conn, "hsa-miR-21-5p", "UAGCUUAUCAGACUGAUGUUGA", ["miR-21-5p"])
        add_family(conn, "hsa-miR-155-5p", "miR-155-5p")
        add_family(conn, "hsa-let-7a-5p", "let-7-5p/98-5p")
        add_family(conn, "hsa-miR-21-5p", "miR-21-5p/590-5p")

        add_prediction(conn, "miR-155-5p", "SOCS1", -0.62, 99, 2, "ENST_S1.1", "8mer;7mer-m8", "100-107;420-426", 0.75)
        add_binding_site(conn, "miR-155-5p", "SOCS1", "ENST_S1.1", 100, 107, "8mer", -0.35, -0.30, 0.85, -5.85)
        add_binding_site(conn, "miR-155-5p", "SOCS1", "ENST_S1.1", 420, 426, "7mer-m8", -0.27, -0.18, 0.55, -4.75)

        add_prediction(conn, "let-7-5p/98-5p", "HMGA2", -0.78, 99, 2, "ENST_H2.1", "8mer;8mer", "120-127;360-367", 0.95)
        add_binding_site(conn, "let-7-5p/98-5p", "HMGA2", "ENST_H2.1", 120, 127, "8mer", -0.42, -0.40, 0.95, -6.15)
        add_binding_site(conn, "let-7-5p/98-5p", "HMGA2", "ENST_H2.1", 360, 367, "8mer", -0.36, -0.34, 0.90, -5.90)

        add_prediction(conn, "let-7-5p/98-5p", "HIC2", -0.58, 99, 1, "ENST_HIC2.1", "8mer", "180-187", 0.92)
        add_binding_site(conn, "let-7-5p/98-5p", "HIC2", "ENST_HIC2.1", 180, 187, "8mer", -0.58, -0.55, 0.92, -5.95)

        add_prediction(conn, "miR-21-5p/590-5p", "PDCD4", -0.52, 99, 1, "ENST_PD4.1", "8mer", "210-217", 0.88)
        add_binding_site(conn, "miR-21-5p/590-5p", "PDCD4", "ENST_PD4.1", 210, 217, "8mer", -0.52, -0.50, 0.88, -5.70)
        conn.commit()
    finally:
        conn.close()
    return db_path


class TestMirageV1235Comprehensive(unittest.TestCase):
    """End-to-end verification of all MiRAGE v1.23.5 scientific & engineering upgrades."""

    def test_version_and_schema_bump_v1_23_5(self) -> None:
        self.assertEqual(MODEL_VERSION, "1.25.6")
        self.assertEqual(CODE_PROVENANCE_VERSION, f"MiRAGE-{MODEL_VERSION}")
        self.assertEqual(ANALYSIS_STATE_SCHEMA_VERSION, 31)
        self.assertEqual(DEFAULT_CANONICAL_PRESET_ID, "paper_benchmark_v1_25_6")

    def test_ext01_prospective_trial_alias_provenance_and_template_rejection(self) -> None:
        # 1. Empty/unmeasured template bundle MUST NOT fabricate -0.35, 10 nM, or fixed timestamps
        draft = build_ext03_preregistration_bundle(
            perturbed_mirna="hsa-miR-155-5p",
            target_gene="SOCS1",
            model_version=MODEL_VERSION,
            predicted_calibrated_log2fc=0.0,
            recommended_dose_nm=None,
        )
        self.assertFalse(draft["ext03Compatible"])
        self.assertFalse(draft["readyToFreeze"])
        self.assertTrue(draft["isTemplateDraft"])
        plan_t = draft["preregistrationPlanTemplate"]
        self.assertIsNone(plan_t["targetRnaLog2FC"])
        self.assertIsNone(plan_t["acceptableRnaLog2FCRange"])
        self.assertEqual(plan_t["recommendedDoseNmByDonor"], {})
        self.assertIsNone(plan_t["cohortRecommendedConcentrationNm"])
        self.assertIsNone(plan_t["registeredAt"])
        self.assertIsNone(plan_t["registryUrl"])

        # 2. Verify EVERY RNA alias and sampleId reuse is caught while genuine AGO2-loading-only BLUP passes
        with tempfile.TemporaryDirectory() as td:
            pdir = Path(td)
            cal_clean_stage1 = [
                {"donorId": "D1", "sampleId": "S1_PILOT", "doseNm": 1.0, "ago2LoadedSharePct": 12.0, "measuredAt": "2026-12-01T00:00:00+00:00"},
                {"donorId": "D1", "sampleId": "S2_PILOT", "doseNm": 10.0, "ago2LoadedSharePct": 35.0, "measuredAt": "2026-12-01T00:00:00+00:00"},
                {"donorId": "D2", "sampleId": "S3_PILOT", "doseNm": 1.0, "ago2LoadedSharePct": 11.0, "measuredAt": "2026-12-01T00:00:00+00:00"},
                {"donorId": "D2", "sampleId": "S4_PILOT", "doseNm": 10.0, "ago2LoadedSharePct": 34.0, "measuredAt": "2026-12-01T00:00:00+00:00"},
            ]
            curve = [
                {"realizedLoadedAgo2SharePct": 10.0, "directTargetMeanLog2Drop": 0.10},
                {"realizedLoadedAgo2SharePct": 45.0, "directTargetMeanLog2Drop": 0.85},
            ]
            valid_bundle = build_ext03_preregistration_bundle(
                perturbed_mirna="hsa-miR-155-5p",
                target_gene="SOCS1",
                model_version=MODEL_VERSION,
                predicted_calibrated_log2fc=-0.48,
                recommended_dose_nm_by_donor={"D1": 10.0, "D2": 10.0},
                frozen_calibration_sha256=eval_crit.rank_contrast.digest([cal_clean_stage1, curve, 0]),
                registered_at="2026-12-03T00:00:00+00:00",
                registry_url="https://osf.io/registries/mirage-v1235-test",
            )
            self.assertTrue(valid_bundle["readyToFreeze"])
            self.assertFalse(valid_bundle["isTemplateDraft"])
            prereg_obj = dict(valid_bundle["preregistrationPlanTemplate"])
            tgt_mid = float(prereg_obj["targetRnaLog2FC"])
            sh_req = 10.0 + 35.0 * (abs(tgt_mid) - 0.10) / (0.85 - 0.10)
            blup_map = {
                "D1": {"donorEc50Nm": 5.0, "donorSMaxPct": 60.0, "donorHillExponent": 1.0},
                "D2": {"donorEc50Nm": 5.5, "donorSMaxPct": 60.0, "donorHillExponent": 1.0},
            }
            rec_by_d = {
                dk: float(
                    analysis_mod.invert_donor_nlme_dose_nm(
                        sh_req, s0_pct=0.0, donor_s_max_pct=60.0, donor_ec50_nm=bv["donorEc50Nm"], donor_hill_exponent=1.0
                    )
                    or 5.0
                )
                for dk, bv in blup_map.items()
            }
            prereg_obj["recommendedDoseNmByDonor"] = rec_by_d
            # Also align second pilot dose with `rec_by_d` so dose-matching provenance check fires sharply!
            cal_clean_stage1[1]["doseNm"] = rec_by_d["D1"]
            cal_clean_stage1[3]["doseNm"] = rec_by_d["D2"]
            prereg_obj["frozenCalibrationSha256"] = eval_crit.rank_contrast.digest([cal_clean_stage1, curve, 0])
            prereg_bytes = json.dumps(prereg_obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
            prereg_sha = eval_crit.hashlib.sha256(prereg_bytes).hexdigest()
            (pdir / f"{prereg_sha}.json").write_bytes(prereg_bytes)

            dose_audit = {
                "dosingStrategy": "donor_blup_calibrated",
                "pilotMeasurementScope": "donor_pilot_loading_blup_only",
                "rnaResponseCalibrationStatus": "calibrated_on_matched_panel",
                "rnaResponseEstimand": "mean",
                "rnaTargetPanelSha256": eval_crit.hashlib.sha256(b"SOCS1").hexdigest(),
                "canRecommendDonorCalibratedConcentrationNm": True,
                "fittedDoseToShareParameters": {"baselineEndogenousLoadedSharePct": 0.0, "sMaxPct": 60.0, "ec50Nm": 5.0, "hillExponent": 1.0},
                "validatedEmpiricalDomain": {"minDoseNm": 0.5, "maxDoseNm": 25.0},
                "perDonorDoseSummary": {"perDonorLogEc50Blup": blup_map},
            }
            prospective_doc = {
                "preregistrationSha256": prereg_sha,
                "heldOutRnaOutcomes": [
                    {"donorId": "D1", "sampleId": "S1_HELDOUT", "administeredDoseNm": rec_by_d["D1"], "measuredAt": "2026-12-05T00:00:00+00:00", "geneLog2FC": {"SOCS1": tgt_mid}},
                    {"donorId": "D2", "sampleId": "S2_HELDOUT", "administeredDoseNm": rec_by_d["D2"], "measuredAt": "2026-12-05T00:00:00+00:00", "geneLog2FC": {"SOCS1": tgt_mid}},
                ],
                "frozenDoseModelCurve": curve,
                "baselineEndogenousLoadedSharePct": 0,
            }
            # Genuine Stage-1 loading-only pilot passes:
            self.assertTrue(eval_crit.validate_prospective_rna_trial(prospective_doc, cal_clean_stage1, pdir, dose_audit=dose_audit))

            # Cross-alias collisions inside the held-out set are not independent.
            for alias in ("libraryId", "specimenId", "sampleId"):
                duplicate = dict(prospective_doc)
                first, second = prospective_doc["heldOutRnaOutcomes"]
                duplicate["heldOutRnaOutcomes"] = [first, {**second, alias: first["sampleId"]}]
                self.assertFalse(eval_crit.validate_prospective_rna_trial(
                    duplicate, cal_clean_stage1, pdir, dose_audit=dose_audit))
            delayed = {**prereg_obj, "externalRegistryReceiptAt": "2026-12-06T00:00:00Z"}
            delayed_bytes = json.dumps(delayed).encode()
            delayed_sha = eval_crit.hashlib.sha256(delayed_bytes).hexdigest()
            (pdir / (delayed_sha + ".json")).write_bytes(delayed_bytes)
            self.assertFalse(eval_crit.validate_prospective_rna_trial(
                {**prospective_doc, "preregistrationSha256": delayed_sha}, cal_clean_stage1, pdir,
                dose_audit=dose_audit))

            # Every RNA measurement alias on D1 @ administered dose MUST be rejected!
            for rna_alias in (
                "rnaMeanDirectLog2Drop",
                "directTargetMedianLog2FC",
                "observedDirectTargetMedianLog2FC",
                "targetLog2FC",
                "rnaResponseLog2FC",
                "geneLog2FC",
            ):
                leaked_cal = [dict(r) for r in cal_clean_stage1]
                leaked_cal[1][rna_alias] = {"SOCS1": -0.45} if rna_alias == "geneLog2FC" else -0.45
                leaked_prereg = {
                    **prereg_obj,
                    "frozenCalibrationSha256": eval_crit.rank_contrast.digest([leaked_cal, curve, 0]),
                }
                leaked_p_bytes = json.dumps(leaked_prereg, sort_keys=True, separators=(",", ":")).encode("utf-8")
                leaked_p_sha = eval_crit.hashlib.sha256(leaked_p_bytes).hexdigest()
                (pdir / f"{leaked_p_sha}.json").write_bytes(leaked_p_bytes)
                leaked_doc = {**prospective_doc, "preregistrationSha256": leaked_p_sha}
                self.assertFalse(
                    eval_crit.validate_prospective_rna_trial(leaked_doc, leaked_cal, pdir, dose_audit=dose_audit),
                    msg=f"Alias {rna_alias} should be strictly rejected!",
                )

            # Sample-ID reuse (`S2_PILOT` reused in held-out outcomes) MUST also be rejected!
            reused_sample_doc = {
                **prospective_doc,
                "heldOutRnaOutcomes": [
                    {**prospective_doc["heldOutRnaOutcomes"][0], "sampleId": "S2_PILOT"},
                    prospective_doc["heldOutRnaOutcomes"][1],
                ],
            }
            self.assertFalse(eval_crit.validate_prospective_rna_trial(reused_sample_doc, cal_clean_stage1, pdir, dose_audit=dose_audit))

            # Template draft (`isTemplateDraft = True`) MUST also be rejected even if fields are spoofed!
            draft_spoof = {**prereg_obj, "isTemplateDraft": True}
            ds_bytes = json.dumps(draft_spoof, sort_keys=True, separators=(",", ":")).encode("utf-8")
            ds_sha = eval_crit.hashlib.sha256(ds_bytes).hexdigest()
            (pdir / f"{ds_sha}.json").write_bytes(ds_bytes)
            ds_doc = {**prospective_doc, "preregistrationSha256": ds_sha}
            self.assertFalse(eval_crit.validate_prospective_rna_trial(ds_doc, cal_clean_stage1, pdir, dose_audit=dose_audit))

    def test_ext02_assay_duration_continuity_and_cross_entrypoint_parity(self) -> None:
        # Negative time raises ValueError
        with self.assertRaises(ValueError):
            apply_pre_steady_state_relaxation(0.5, baseline_survival=0.8, assay_duration_hours=-0.1)
        # Exact t=0 returns 0.0 log2FC (zero change from baseline), and t -> 0+ is smooth
        self.assertEqual(apply_pre_steady_state_relaxation(-0.8, baseline_survival=0.8, assay_duration_hours=0.0), 0.0)
        lfc_eps = apply_pre_steady_state_relaxation(-0.8, baseline_survival=0.8, assay_duration_hours=1e-4, basal_half_life_hours=4.0)
        self.assertLess(abs(lfc_eps), 1e-3)

        with tempfile.TemporaryDirectory() as td:
            rp = Path(td)
            db = _build_test_reference_db(rp / "t_time.sqlite")
            mir_counts = {"hsa-let-7a-5p": 900.0, "hsa-miR-155-5p": 20.0}
            base_tpm = {"SOCS1": 400.0, "HMGA2": 400.0, "GAPDH": 999200.0}

            with MirageEngine(db) as eng:
                # 1) t = 0 across SDK 1-shot, 2-step server API, and CLI -> exact zero change & identical HMGA2 output
                sdk_t0 = eng.predict_perturbation(
                    mirna_profile=mir_counts,
                    perturbed_mirna="hsa-miR-155-5p",
                    effect="mimic_50pct",
                    baseline_rna=base_tpm,
                    preset="paper_benchmark_v1_23_5",
                    tf_cascade_mode="off",
                    assay_duration_hours=0.0,
                    extra_options={"maxMirnaMolecules": 18000, "_returnInMemoryRows": True},
                )
                self.assertEqual(sdk_t0["effectiveModelConfig"]["maxMirnaMolecules"], 18000)
                self.assertEqual(len(sdk_t0["inMemoryChanged1_5xRows"]), 0)
                for rw in sdk_t0["inMemoryDataBRows"]:
                    self.assertAlmostEqual(float(rw["log2_fold_change"]), 0.0, places=9)
                    self.assertAlmostEqual(float(rw["compositional_tpm_log2fc"]), 0.0, places=9)
                    self.assertAlmostEqual(float(rw["compositional_closure_gamma"]), 1.0, places=9)
                    self.assertAlmostEqual(float(rw["dataB_tpm"]), float(rw["dataA_tpm"]), places=6)

                # 2) t = 0.0001h -> continuous near 0; t = 0.5h & t = 6.0h -> SDK 1-shot == 2-step == CLI & compositional identity holds!
                sdk_tiny = eng.predict_perturbation(
                    mirna_profile=mir_counts,
                    perturbed_mirna="hsa-miR-155-5p",
                    effect="mimic_50pct",
                    baseline_rna=base_tpm,
                    preset="paper_benchmark_v1_23_5",
                    tf_cascade_mode="off",
                    assay_duration_hours=0.0001,
                    extra_options={"_returnInMemoryRows": True},
                )
                hm_tiny = next(r for r in sdk_tiny["inMemoryDataBRows"] if r["Gene_Symbol"] == "HMGA2")
                self.assertLess(abs(float(hm_tiny["log2_fold_change"])), 1e-3)

                sdk_05 = eng.predict_perturbation(
                    mirna_profile=mir_counts,
                    perturbed_mirna="hsa-miR-155-5p",
                    effect="mimic_50pct",
                    baseline_rna=base_tpm,
                    preset="paper_benchmark_v1_23_5",
                    tf_cascade_mode="off",
                    assay_duration_hours=0.5,
                    extra_options={"_returnInMemoryRows": True},
                )
                for rw in sdk_05["inMemoryDataBRows"]:
                    if float(rw["dataA_tpm"]) > 0.0:
                        lhs = float(rw["compositional_tpm_log2fc"])
                        rhs = float(rw["log2_fold_change"]) + math.log2(float(rw["compositional_closure_gamma"]))
                        self.assertAlmostEqual(lhs, rhs, places=5)

                sdk_6 = eng.predict_perturbation(
                    mirna_profile=mir_counts,
                    perturbed_mirna="hsa-miR-155-5p",
                    effect="mimic_50pct",
                    baseline_rna=base_tpm,
                    preset="paper_benchmark_v1_23_5",
                    tf_cascade_mode="off",
                    assay_duration_hours=6.0,
                    extra_options={"_returnInMemoryRows": True},
                )
                sdk_ss = eng.predict_perturbation(
                    mirna_profile=mir_counts,
                    perturbed_mirna="hsa-miR-155-5p",
                    effect="mimic_50pct",
                    baseline_rna=base_tpm,
                    preset="paper_benchmark_v1_23_5",
                    tf_cascade_mode="off",
                    extra_options={"_returnInMemoryRows": True},
                )
                hm_6 = next(r for r in sdk_6["inMemoryDataBRows"] if r["Gene_Symbol"] == "HMGA2")
                hm_ss = next(r for r in sdk_ss["inMemoryDataBRows"] if r["Gene_Symbol"] == "HMGA2")
                self.assertGreater(float(hm_6["log2_fold_change"]), 0.01)
                self.assertLess(float(hm_6["log2_fold_change"]), float(hm_ss["log2_fold_change"]))

            # 2-step server API & CLI parity at t = 6.0h
            mir_csv = rp / "mir.csv"
            mir_csv.write_text("miRNA,count\nhsa-let-7a-5p,900\nhsa-miR-155-5p,20\n", encoding="utf-8")
            rna_csv = rp / "rna.csv"
            rna_csv.write_text("Gene_Symbol,TPM\nSOCS1,400\nHMGA2,400\nGAPDH,999200\n", encoding="utf-8")
            cli_json_p = rp / "cli_out.json"
            rc = cli_main(
                [
                    "predict",
                    "--db", str(db),
                    "--mirna-csv", str(mir_csv),
                    "--baseline-rna", str(rna_csv),
                    "--mirna", "hsa-miR-155-5p",
                    "--effect", "mimic_50pct",
                    "--preset", "paper_benchmark_v1_23_5",
                    "--tf-cascade", "off",
                    "--assay-hours", "6.0",
                    "--include-rows",
                    "--out", str(cli_json_p),
                ]
            )
            self.assertEqual(rc, 0)
            cli_out = json.loads(cli_json_p.read_text(encoding="utf-8"))
            hm_cli = next(r for r in cli_out["inMemoryDataBRows"] if r["Gene_Symbol"] == "HMGA2")
            self.assertAlmostEqual(float(hm_cli["log2_fold_change"]), float(hm_6["log2_fold_change"]), places=8)

    def test_ext03_fast_coupled_isoform_solver_mass_balance_and_zero_threshold_flips(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            rp = Path(td)
            db = _build_test_reference_db(rp / "t_iso.sqlite")
            # Construct high-affinity boundary case straddling 1.5x (+0.58496 log2FC) plus complete KO (0.0)
            conn = sqlite3.connect(db)
            try:
                add_prediction(conn, "let-7-5p/98-5p", "ISCA2_LIKE", -0.58, 99, 1, "ENST_ISC.1", "8mer", "280-287", 1.0)
                add_binding_site(conn, "let-7-5p/98-5p", "ISCA2_LIKE", "ENST_ISC.1", 280, 287, "8mer", -0.58, -0.56, 1.0, -5.92)
                conn.commit()
            finally:
                conn.close()

            iso_mix = {
                "ISCA2_LIKE": [
                    {"transcriptId": "ENST_ISC.1", "utrLengthNt": 150, "expressionShare": 0.25, "isoformType": "tandem_apa"},
                    {"transcriptId": "ENST_ISC.1", "utrLengthNt": 500, "expressionShare": 0.75, "isoformType": "tandem_apa"},
                ],
                "HMGA2": [
                    {"transcriptId": "ENST_H2.1", "utrLengthNt": 200, "expressionShare": 0.40, "isoformType": "tandem_apa"},
                    {"transcriptId": "ENST_H2.1", "utrLengthNt": 600, "expressionShare": 0.60, "isoformType": "tandem_apa"},
                ],
            }
            for eff_mode in ("crispr_ko", "mimic_50pct"):
                mir_target = "hsa-let-7a-5p" if eff_mode == "crispr_ko" else "hsa-miR-155-5p"
                b_job = analysis_mod.run_analysis(
                    db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-let-7a-5p,900\nhsa-miR-155-5p,100\n",
                        "baselineRnaText": "Gene_Symbol,TPM\nISCA2_LIKE,1200\nHMGA2,800\nSOCS1,500\nGAPDH,997500\n",
                        "utrIsoformProfiles": iso_mix,
                        "options": {"presetProfile": "paper_benchmark_v1_23_5"},
                    },
                    rp / f"fast_{eff_mode}",
                )
                res_fast = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {
                        "jobId": b_job["jobId"],
                        "mirna": mir_target,
                        "effect": eff_mode,
                        "tfCascadeMode": "off",
                        "evaluateDoseStability": False,
                        "_returnInMemoryRows": True,
                    },
                    rp / f"fast_{eff_mode}",
                )
                # Force full solver by temporarily mocking `solve_single_gene_coupled_isoform_fast` -> None
                orig_fn = analysis_mod.solve_single_gene_coupled_isoform_fast
                try:
                    analysis_mod.solve_single_gene_coupled_isoform_fast = lambda *a, **kw: None
                    res_full = analysis_mod.run_option_mirna_perturbation(
                        db,
                        {
                            "jobId": b_job["jobId"],
                            "mirna": mir_target,
                            "effect": eff_mode,
                            "tfCascadeMode": "off",
                            "evaluateDoseStability": False,
                            "_returnInMemoryRows": True,
                        },
                        rp / f"fast_{eff_mode}",
                    )
                finally:
                    analysis_mod.solve_single_gene_coupled_isoform_fast = orig_fn

                rows_fast = {r["Gene_Symbol"]: r for r in res_fast["inMemoryDataBRows"]}
                rows_full = {r["Gene_Symbol"]: r for r in res_full["inMemoryDataBRows"]}
                for gs in ("ISCA2_LIKE", "HMGA2", "SOCS1"):
                    self.assertEqual(
                        rows_fast[gs].get("isoform_candidate_1_5x_status"),
                        rows_full[gs].get("isoform_candidate_1_5x_status"),
                        msg=f"Zero 1.5x candidate status flips allowed on {gs} ({eff_mode})!",
                    )
                    self.assertEqual(
                        rows_fast[gs].get("isoform_sign_status"),
                        rows_full[gs].get("isoform_sign_status"),
                    )

    def test_ext04_canonical_preset_unification_and_calibration_provenance(self) -> None:
        p_opts = resolve_preset_options("paper_benchmark_v1_23_5")
        self.assertEqual(float(p_opts["nonconservedSeedSpongeFraction"]), 0.25)
        self.assertEqual(float(V1_23_5_CANONICAL_PRESET["nonconservedSeedSpongeFraction"]), 0.25)
        self.assertIn("GSE140217", CALIBRATION_COEFFICIENT_PROVENANCE["trainingCohortSeries"][0])
        self.assertIn("GSE52530", CALIBRATION_COEFFICIENT_PROVENANCE["strictlyHeldOutExternalStudies"][0])
        self.assertIn("continuous_langmuir_v1_24_0", replay_libs.MODES)

        with tempfile.TemporaryDirectory() as td:
            rp = Path(td)
            db = _build_test_reference_db(rp / "t_preset.sqlite")
            with MirageEngine(db) as eng:
                sdk_out = eng.predict_perturbation(
                    mirna_profile={"hsa-let-7a-5p": 900.0, "hsa-miR-155-5p": 20.0},
                    perturbed_mirna="hsa-miR-155-5p",
                    effect="mimic_35pct",
                    baseline_rna={"SOCS1": 500.0, "HMGA2": 500.0, "GAPDH": 999000.0},
                    preset="paper_benchmark_v1_23_5",
                )
            b_srv = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-let-7a-5p,900\nhsa-miR-155-5p,20\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nSOCS1,500\nHMGA2,500\nGAPDH,999000\n",
                    "options": {"presetProfile": "paper_benchmark_v1_23_5"},
                },
                rp / "srv",
            )
            st_srv = analysis_mod.load_analysis_state(rp / "srv", b_srv["jobId"])
            self.assertEqual(sdk_out["effectiveModelConfigHash"], st_srv["effectiveModelConfigHash"])

    def test_ext05_reverse_mirage_gauss_markov_pairwise_identifiability_and_variance_weighting(self) -> None:
        # Counterexample: 3 families [FAM_A, FAM_B, FAM_C] where FAM_B and FAM_C share identical target columns (rank 2 < 3)
        plans_unid = design_collinear_subspace_disambiguation(
            [["FAM_A", "FAM_B", "FAM_C"]],
            {
                "FAM_A": {"G_EXCL_A": 0.80, "G_SHARED": 0.40},
                "FAM_B": {"G_BC_1": 0.70, "G_BC_2": 0.55, "G_SHARED": 0.40},
                "FAM_C": {"G_BC_1": 0.70, "G_BC_2": 0.55, "G_SHARED": 0.40},
            },
            {"G_EXCL_A": 100.0, "G_BC_1": 100.0, "G_BC_2": 100.0, "G_SHARED": 100.0},
        )
        self.assertEqual(len(plans_unid), 1)
        p0 = plans_unid[0]
        self.assertFalse(p0["identifiableByExclusiveTargets"])
        self.assertEqual(p0["panelMatrixRank"], 2)
        self.assertIn(["FAM_B", "FAM_C"], p0["unidentifiableFamilyPairs"])
        self.assertIn("FAM_B", p0["unidentifiableFamilies"])
        self.assertIn("FAM_C", p0["unidentifiableFamilies"])

        # Add an independent gene distinguishing FAM_B vs FAM_C -> rank 3 == 3, identifiableByExclusiveTargets == True!
        plans_id = design_collinear_subspace_disambiguation(
            [["FAM_A", "FAM_B", "FAM_C"]],
            {
                "FAM_A": {"G_EXCL_A": 0.80, "G_SHARED": 0.40},
                "FAM_B": {"G_BC_1": 0.70, "G_EXCL_B": 0.75, "G_SHARED": 0.40},
                "FAM_C": {"G_BC_1": 0.70, "G_SHARED": 0.40},
            },
            {"G_EXCL_A": 100.0, "G_BC_1": 100.0, "G_EXCL_B": 100.0, "G_SHARED": 100.0},
        )
        self.assertTrue(plans_id[0]["identifiableByExclusiveTargets"])
        self.assertEqual(plans_id[0]["panelMatrixRank"], 3)
        self.assertEqual(plans_id[0]["unidentifiableFamilyPairs"], [])

        # Variance weighting (`gene_se`) prefers low-SE gene over high-SE gene with identical design leverage
        plans_var = design_collinear_subspace_disambiguation(
            [["FAM_1", "FAM_2"]],
            {
                "FAM_1": {"LOW_NOISE_G": 0.65, "HIGH_NOISE_G": 0.65},
                "FAM_2": {"FAM2_G": 0.70},
            },
            {"LOW_NOISE_G": 80.0, "HIGH_NOISE_G": 80.0, "FAM2_G": 80.0},
            gene_se={"LOW_NOISE_G": 0.04, "HIGH_NOISE_G": 0.90, "FAM2_G": 0.05},
            max_panel_genes=2,
        )
        chosen = [g["geneSymbol"] for g in plans_var[0]["recommendedRtQpcrDisambiguationPanel"]]
        self.assertIn("LOW_NOISE_G", chosen)
        self.assertNotIn("HIGH_NOISE_G", chosen)

    def test_ext06_zero_site_summary_strictly_calibrated_and_tf_cascade_separated(self) -> None:
        rows = [
            {
                "Gene_Symbol": "RAW_HIGH_CAL_LOW",
                "dataA_tpm": 120.0,
                "log2_fold_change": 0.70,
                "calibrated_log2_fold_change": 0.20,
                "primary_ago2_log2fc": 0.70,
                "tf_cascade_log2fc": 0.0,
                "calibrated_tf_cascade_log2fc": 0.0,
                "mechanism_class": "indirect_ago2_competition",
            },
            {
                "Gene_Symbol": "TF_CASCADE_ONLY_GENE",
                "dataA_tpm": 90.0,
                "log2_fold_change": 0.85,
                "calibrated_log2_fold_change": 0.85,
                "primary_ago2_log2fc": 0.0,
                "tf_cascade_log2fc": 0.85,
                "calibrated_tf_cascade_log2fc": 0.85,
                "mechanism_class": "secondary_tf_cascade",
            },
            {
                "Gene_Symbol": "DIRECT_TGT",
                "dataA_tpm": 150.0,
                "log2_fold_change": -0.60,
                "calibrated_log2_fold_change": -0.65,
                "primary_ago2_log2fc": -0.60,
                "perturbed_mirna_log2fc": -0.60,
                "calibrated_perturbed_mirna_log2fc": -0.65,
                "calibrated_sibling_family_log2fc": 0.0,
                "calibrated_other_mirnas_log2fc": 0.0,
                "mechanism_class": "direct_target",
            },
        ]
        summary = compute_zero_site_blind_spot_summary(rows, {"DIRECT_TGT"})
        self.assertEqual(summary["primaryScoringEffectColumn"], "calibrated_log2_fold_change")
        self.assertEqual(summary["zeroSiteUp1_5xGeneCount"], 0)
        self.assertEqual(summary["secondaryTfCascadeExcludedGeneCount"], 1)
        self.assertEqual(summary["nonTargetDerepressedGeneCount"], 1)
        top_nt = summary["top20BlindSpotCandidates"][0]
        self.assertEqual(top_nt["geneSymbol"], "RAW_HIGH_CAL_LOW")
        self.assertAlmostEqual(float(top_nt["predictedCalibratedLog2FC"]), 0.20, places=6)
        self.assertAlmostEqual(float(top_nt["predictedRawLog2FC"]), 0.70, places=6)

        triage = build_three_way_blinded_candidate_triage(rows, {"DIRECT_TGT"}, top_k=5)
        self.assertEqual(triage["topK"], 5)
        self.assertGreaterEqual(triage["downwardTopKCounts"]["consensusBoth"], 1)

    def test_ext07_markov_row_stochastic_within_sitetype_orthogonality_and_halflife_provenance(self) -> None:
        raw_npz = load_npz_arrays_dual_backend(default_sidecar_npz_path())
        self.assertIn("site_type_orth_slope", raw_npz)
        # 1. Exact row-stochastic Markov transition matrix (`row_sum == 1.0`) and stationary `pi P = pi`
        bases = ("A", "U", "G", "C")
        for b_from in bases:
            r_sum = sum(float(_UTR_MARKOV_TRANSITION[b_from][b_to]) for b_to in bases)
            self.assertAlmostEqual(r_sum, 1.0, places=14)
        self.assertAlmostEqual(sum(float(_UTR_MARKOV_STATIONARY[b]) for b in bases), 1.0, places=14)
        for b_to in bases:
            lhs_j = sum(float(_UTR_MARKOV_STATIONARY[b_from]) * float(_UTR_MARKOV_TRANSITION[b_from][b_to]) for b_from in bases)
            self.assertAlmostEqual(lhs_j, float(_UTR_MARKOV_STATIONARY[b_to]), places=13)

        # 2. Half-life provenance & MRE-count independence
        atlas = get_biophysical_sidecar_atlas()
        myc_prov = atlas.get_gene_halflife_provenance("MYC")
        self.assertEqual(myc_prov["tierLabel"], "measured_literature_slamseq_consensus")
        self.assertGreater(float(myc_prov["sdHours"]), 0.0)
        self.assertIn("Herzog", myc_prov["source"])

        # 3. Within-site-type K_D orthogonalization (`predicted_ln_kd` threaded)
        # Stronger 8mer (`ln_kd = -6.0`) vs weaker 8mer (`ln_kd = -3.0`) lying on the OLS trendline give identical efficacy!
        slope_8 = 0.048601
        inter_8 = -0.025968
        e_strong = compute_orthogonal_post_binding_efficacy(inter_8 + slope_8 * (-6.0), "8mer", predicted_ln_kd=-6.0)
        e_weak = compute_orthogonal_post_binding_efficacy(inter_8 + slope_8 * (-3.0), "8mer", predicted_ln_kd=-3.0)
        self.assertAlmostEqual(e_strong, e_weak, places=4)

        # Also verify across all 119,901 sites in production reference.sqlite when available
        real_db = REPO_ROOT.parent / "data" / "reference.sqlite"
        if not real_db.is_file():
            real_db = REPO_ROOT / "data" / "reference.sqlite"
        if real_db.is_file():
            conn = sqlite3.connect(f"file:{real_db}?mode=ro", uri=True)
            try:
                for st_lbl in ("8mer", "7mer-m8", "7mer-A1"):
                    rows_st = conn.execute(
                        "SELECT context_score, predicted_ln_kd FROM target_binding_site "
                        "WHERE site_type=? AND context_score IS NOT NULL AND predicted_ln_kd IS NOT NULL",
                        (st_lbl,),
                    ).fetchall()
                    effs = [compute_orthogonal_post_binding_efficacy(float(r[0]), st_lbl, predicted_ln_kd=float(r[1])) for r in rows_st]
                    neg_ln_kds = [-float(r[1]) for r in rows_st]
                    rho = bench_mod._spearman_np(effs, neg_ln_kds)
                    assert rho is not None
                    self.assertLess(abs(rho), 0.05, msg=f"Within-site-type K_D confounding remained in {st_lbl}: rho={rho}")
            finally:
                conn.close()

    def test_ext08_mirbooking_identical_input_export_and_runner_contract(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            rp = Path(td)
            db = _build_test_reference_db(rp / "t_mb.sqlite")
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                base_mir = {"hsa-let-7a-5p": 800.0, "hsa-miR-155-5p": 200.0}
                pert_mir = {"hsa-let-7a-5p": 800.0, "hsa-miR-155-5p": 700.0}
                base_tpm = {"SOCS1": 300.0, "HMGA2": 300.0, "GAPDH": 999400.0}
                exp_dict = bench_mod.export_mirbooking_identical_inputs(rp / "mb_out", "COH_155", base_mir, base_tpm)
                self.assertIsInstance(exp_dict, dict)
                self.assertIn("exportDir", exp_dict)
                coh_dir = Path(exp_dict["exportDir"])
                pred_mb, meta_mb = bench_mod.score_official_mirbooking_identical_inputs(
                    conn,
                    baseline_mirna_weights=base_mir,
                    perturbed_mirna_weights=pert_mir,
                    baseline_tpm=base_tpm,
                    eval_genes=set(base_tpm.keys()),
                    out_dir=coh_dir,
                    cohort_tag="COH_155",
                )
                self.assertEqual(meta_mb["status"], "evaluated")
                self.assertLess(pred_mb["SOCS1"], 0.0)
                for fn in ("mirbooking_control_mirna.tsv", "mirbooking_perturbed_mirna.tsv", "mirbooking_targets.tsv"):
                    self.assertTrue((coh_dir / fn).is_file())
                c_res = replay_hela.run_official_c_mirbooking_if_available(
                    coh_dir, set(base_tpm.keys()), mirbooking_bin="__nonexistent_mirbooking__"
                )
                self.assertFalse(c_res["officialExecuted"])
                self.assertEqual(c_res["upstreamImplementationLanguage"], "C_Meson_GLib_CLI")
                self.assertIn(
                    c_res["status"],
                    {
                        "not_installed_in_environment",
                        "upstream_c_mirbooking_binary_not_installed",
                        "upstream_c_mirbooking_cli_not_installed",
                    },
                )
            finally:
                conn.close()

    def test_ext09_applicability_scope_audit_and_lineage_tf_separation(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            rp = Path(td)
            db = _build_test_reference_db(rp / "t_scope.sqlite")
            # Populate >= 6 profiles and >= 200 genes so curated TF sidecar overlay (`S5`) is active without coexpression noise
            conn = sqlite3.connect(db)
            try:
                p_ids: list[int] = []
                for idx_p, (tc, cond) in enumerate(
                    (("liver", "normal"), ("liver", "cancer"), ("lung", "normal"), ("lung", "cancer"), ("colon", "normal"), ("colon", "cancer")),
                    start=1,
                ):
                    conn.execute(
                        "INSERT OR IGNORE INTO expression_profile (tissue_code, condition, source_name) VALUES (?, ?, ?)",
                        (tc, cond, f"synth_{idx_p}"),
                    )
                    pid_row = conn.execute(
                        "SELECT profile_id FROM expression_profile WHERE tissue_code=? AND condition=?",
                        (tc, cond),
                    ).fetchone()
                    p_ids.append(int(pid_row[0]))
                all_g = ["HIC2", "BCL11A", "HMGA2", "SOCS1", "GAPDH"] + [f"BG_TF_{k:03d}" for k in range(205)]
                rows_ins = [(pid_v, gs, 20.0) for pid_v in p_ids for gs in all_g]
                conn.executemany("INSERT OR REPLACE INTO mrna_expression (profile_id, gene_symbol, tpm) VALUES (?, ?, ?)", rows_ins)
                conn.commit()
            finally:
                conn.close()

            b_job = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-let-7a-5p,900\nhsa-miR-155-5p,100\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nHIC2,150\nBCL11A,250\nHMGA2,200\nGAPDH,999400\n",
                    "options": {"presetProfile": "paper_benchmark_v1_23_5"},
                },
                rp / "runs",
            )
            # 1) Acute mimic with matched baseline RNA -> inside primary domain
            r_acute = analysis_mod.run_option_mirna_perturbation(
                db,
                {"jobId": b_job["jobId"], "mirna": "hsa-miR-155-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                rp / "runs",
            )
            self.assertTrue(r_acute["applicabilityScopeAudit"]["isWithinPrimaryValidatedRegime"])

            # 2) Chronic tough-decoy inhibition -> flagged outside acute quantitative domain, AND default pan-tissue TF excludes HIC2 -| BCL11A
            r_chr_generic = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": b_job["jobId"],
                    "mirna": "hsa-let-7a-5p",
                    "effect": "tough_decoy",
                    "tfCascadeMode": "chronic",
                    "excludeLineageSpecificTfEdges": True,
                    "evaluateDoseStability": False,
                    "_returnInMemoryRows": True,
                },
                rp / "runs",
            )
            self.assertFalse(r_chr_generic["applicabilityScopeAudit"]["isWithinPrimaryValidatedRegime"])
            bcl_gen = next(r for r in r_chr_generic["inMemoryDataBRows"] if r["Gene_Symbol"] == "BCL11A")
            self.assertAlmostEqual(float(bcl_gen["tf_cascade_log2fc"]), 0.0, places=6)

            # 3) Explicit erythroid lineage literature TF edge (`PMID:35926165`) represses BCL11A when HIC2 is derepressed
            r_chr_ery = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": b_job["jobId"],
                    "mirna": "hsa-let-7a-5p",
                    "effect": "tough_decoy",
                    "tfCascadeMode": "chronic",
                    "excludeLineageSpecificTfEdges": False,
                    "evaluateDoseStability": False,
                    "_returnInMemoryRows": True,
                },
                rp / "runs",
            )
            hic2_ery = next(r for r in r_chr_ery["inMemoryDataBRows"] if r["Gene_Symbol"] == "HIC2")
            bcl_ery = next(r for r in r_chr_ery["inMemoryDataBRows"] if r["Gene_Symbol"] == "BCL11A")
            self.assertGreater(float(hic2_ery["primary_ago2_log2fc"]), 0.05)
            self.assertLess(float(bcl_ery["tf_cascade_log2fc"]), -0.01)

    def test_ext10_missing_sidecar_error_and_cleanroom_wheel_roundtrip(self) -> None:
        # 1) Missing sidecar raises FileNotFoundError when require_npz=True
        with self.assertRaises(FileNotFoundError):
            get_biophysical_sidecar_atlas(Path("/nonexistent/mirage_missing_sidecar.npz"), require_npz=True)

        # 2) Build actual `.whl`, unpack into isolated clean-room target dir, and verify execution with cwd=/tmp & without REPO_ROOT!
        with tempfile.TemporaryDirectory() as td:
            rp = Path(td)
            wheel_dir = rp / "wheelhouse"
            wheel_dir.mkdir()
            proc_w = subprocess.run(
                [sys.executable, "-m", "pip", "wheel", "--no-deps", "--no-build-isolation", "-w", str(wheel_dir), str(REPO_ROOT)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc_w.returncode, 0, msg=f"pip wheel failed: {proc_w.stderr}\n{proc_w.stdout}")
            wheels = list(wheel_dir.glob("mirage_core-*.whl"))
            self.assertEqual(len(wheels), 1)

            site_dir = rp / "site_packages"
            with zipfile.ZipFile(wheels[0], "r") as zf:
                names = set(zf.namelist())
                self.assertIn("mirage_core/_resources/sidecars/mirage_biophysical_atlas_v1_25_4.npz", names)
                self.assertIn("mirage_core/_resources/sql/schema.sql", names)
                self.assertIn("mirage_core/_resources/data/tissues.tsv", names)
                self.assertIn("mirage_core/_resources/public/index.html", names)
                zf.extractall(site_dir)

            db = _build_test_reference_db(rp / "cleanroom.sqlite")
            with MirageEngine(db) as eng_in:
                in_tree = eng_in.predict_perturbation(
                    mirna_profile={"hsa-let-7a-5p": 900.0, "hsa-miR-155-5p": 20.0},
                    perturbed_mirna="hsa-miR-155-5p",
                    effect="mimic_35pct",
                    baseline_rna={"SOCS1": 500.0, "HMGA2": 500.0, "GAPDH": 999000.0},
                    preset="paper_benchmark_v1_23_5",
                    extra_options={"_returnInMemoryRows": True},
                )
            in_tree_hmga2 = next(r for r in in_tree["inMemoryDataBRows"] if r["Gene_Symbol"] == "HMGA2")

            empty_cwd = rp / "empty_cwd"
            empty_cwd.mkdir()
            env_clean = dict(os.environ)
            env_clean["PYTHONPATH"] = str(site_dir)
            probe_code = (
                "import json, sys\n"
                "from pathlib import Path\n"
                "import mirage_core\n"
                "from mirage_core import MirageEngine\n"
                "from mirage_core.atlas_sidecar import default_sidecar_npz_path\n"
                f"db = Path({str(db)!r})\n"
                "sc = default_sidecar_npz_path()\n"
                "assert sc.is_file(), f'missing packaged sidecar: {sc}'\n"
                "with MirageEngine(db) as eng:\n"
                "    out = eng.predict_perturbation(\n"
                "        mirna_profile={'hsa-let-7a-5p': 900.0, 'hsa-miR-155-5p': 20.0},\n"
                "        perturbed_mirna='hsa-miR-155-5p',\n"
                "        effect='mimic_35pct',\n"
                "        baseline_rna={'SOCS1': 500.0, 'HMGA2': 500.0, 'GAPDH': 999000.0},\n"
                "        preset='paper_benchmark_v1_23_5',\n"
                "        extra_options={'_returnInMemoryRows': True},\n"
                "    )\n"
                "hm = next(r for r in out['inMemoryDataBRows'] if r['Gene_Symbol'] == 'HMGA2')\n"
                "print(json.dumps({'mod': mirage_core.__file__, 'cfg': out['effectiveModelConfigHash'], 'hm_cal': hm['calibrated_log2_fold_change']}))\n"
            )
            proc_run = subprocess.run(
                [sys.executable, "-I", "-c", f"import sys; sys.path.insert(0, {str(site_dir)!r})\n" + probe_code],
                cwd=str(empty_cwd),
                env=env_clean,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc_run.returncode, 0, msg=f"Clean-room wheel execution failed: {proc_run.stderr}")
            clean_res = json.loads(proc_run.stdout.strip().splitlines()[-1])
            self.assertTrue(str(clean_res["mod"]).startswith(str(site_dir)))
            self.assertEqual(clean_res["cfg"], in_tree["effectiveModelConfigHash"])
            self.assertAlmostEqual(float(clean_res["hm_cal"]), float(in_tree_hmga2["calibrated_log2_fold_change"]), places=9)

    def test_ext11_decoupled_four_stage_in_memory_pipeline_parity(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            rp = Path(td)
            db = _build_test_reference_db(rp / "t_pipe.sqlite")
            mir_w = {"hsa-let-7a-5p": 900.0, "hsa-miR-155-5p": 20.0}
            base_tpm = {"SOCS1": 500.0, "HMGA2": 500.0, "ZERO_G": 0.0, "GAPDH": 999000.0}

            # Stage 1 -> Stage 2 -> Stage 3 in memory (0 CSV files written!)
            with solve_equilibrium(
                db,
                mirna_w := mir_w,
                baseline_rna=base_tpm,
                preset="paper_benchmark_v1_23_5",
            ) as eq_ws:
                eff = estimate_effects(eq_ws, mirna="hsa-miR-155-5p", effect="mimic_50pct")
                classified = classify_candidates(eff)
                self.assertEqual(classified["expressedGeneCount"], 3)
                self.assertEqual(classified["unexpressedMissingGeneCount"], 1)

                # Stage 4 export_files + compare against monolithic disk pathway
                exp_dir = rp / "exported"
                files_p = export_files(eff, exp_dir)
                self.assertTrue(Path(files_p["dataB"]).is_file())
            _ = mirna_w

            mono_dir = rp / "mono"
            b_m = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-let-7a-5p,900\nhsa-miR-155-5p,20\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nSOCS1,500\nHMGA2,500\nZERO_G,0\nGAPDH,999000\n",
                    "options": {"presetProfile": "paper_benchmark_v1_23_5"},
                },
                mono_dir,
            )
            r_m = analysis_mod.run_option_mirna_perturbation(
                db,
                {"jobId": b_m["jobId"], "mirna": "hsa-miR-155-5p", "effect": "mimic_50pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                mono_dir,
            )
            with (mono_dir / b_m["jobId"] / Path(r_m["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                mono_rows = {r["Gene_Symbol"]: r for r in csv.DictReader(fh)}
            pipe_rows = {str(r["Gene_Symbol"]): r for r in eff["inMemoryDataBRows"]}
            self.assertEqual(set(pipe_rows.keys()), set(mono_rows.keys()))
            for gs, mr in mono_rows.items():
                pr = pipe_rows[gs]
                self.assertAlmostEqual(float(pr["log2_fold_change"]), float(mr["log2_fold_change"]), places=8)
                self.assertAlmostEqual(float(pr["calibrated_log2_fold_change"]), float(mr["calibrated_log2_fold_change"]), places=8)
                self.assertEqual(str(pr["mechanism_class"]), str(mr["mechanism_class"]))

            with (mono_dir / b_m["jobId"] / Path(r_m["files"]["changed1_5x"]).name).open("r", encoding="utf-8") as fh_c:
                mono_c15 = [r["Gene_Symbol"] for r in csv.DictReader(fh_c)]
            pipe_c15 = [str(r["Gene_Symbol"]) for r in eff["inMemoryChanged1_5xRows"]]
            self.assertEqual(pipe_c15, mono_c15)

    def test_pegrna_plus_minus_strand_and_spry_geometry(self) -> None:
        mir155 = "UUAAUGCUAAUCGUGAUAGGGGU"  # 8mer WT motif = AGCAUUAA -> DNA AGCATTAA
        # 1) Plus-strand NGG PAM upstream of edit (`nickToFirstEditOffsetNt >= 0` on `+` strand: H840A nicks 5' of edit!)
        flank_plus_ngg = ("A" * 28) + "TGG" + "AGCATTAA" + ("T" * 28)
        card_plus = design_orthogonal_arm4_rescue_system(
            "8mer",
            mir155,
            flanking_utr_sequence=flank_plus_ngg,
        )
        ed_p = card_plus["endogenousEditingConstructs"]
        self.assertEqual(ed_p["pamClass"], "SpCas9_NGG")
        self.assertEqual(ed_p["pamStrand"], "+")
        self.assertGreaterEqual(int(ed_p["nickToFirstEditOffsetNt"]), 0)
        self.assertIn(ed_p["pegRnaSpacer20nt5to3"], flank_plus_ngg)

        # 2) Minus-strand CCN PAM downstream on `+` strand (`CCN` on `+` == `NGG` 5' of edit on `-` strand!)
        flank_minus_ccn = ("A" * 28) + "AGCATTAA" + "CCA" + ("T" * 28)
        card_minus = design_orthogonal_arm4_rescue_system(
            "8mer",
            mir155,
            flanking_utr_sequence=flank_minus_ccn,
        )
        ed_m = card_minus["endogenousEditingConstructs"]
        self.assertEqual(ed_m["pamClass"], "SpCas9_NGG")
        self.assertEqual(ed_m["pamStrand"], "-")
        self.assertGreaterEqual(int(ed_m["nickToFirstEditOffsetNt"]), 0)
        rc_wt = _revcomp_dna(flank_minus_ccn)
        self.assertIn(ed_m["pegRnaSpacer20nt5to3"], rc_wt)
        sp_pos = rc_wt.index(ed_m["pegRnaSpacer20nt5to3"])
        nick_m = sp_pos + 17
        self.assertEqual(ed_m["primeEditingPbs13nt5to3"], _revcomp_dna(rc_wt[nick_m - 13 : nick_m]))

        # 3) Strictly GC-free AT-only target + flank falls back cleanly to SpRY_near_pamless with valid nicked geometry
        at_guide = "UAUAUAUAUAUAUAUAUAUAUA"  # 8mer WT motif = UAUAUAUA -> DNA TATATATA (zero G/C on both strands)
        flank_spry = ("AA" * 14) + "TATATATA" + ("AA" * 14)
        card_spry = design_orthogonal_arm4_rescue_system(
            "8mer",
            at_guide,
            flanking_utr_sequence=flank_spry,
        )
        ed_s = card_spry["endogenousEditingConstructs"]
        self.assertEqual(ed_s["pamClass"], "SpRY_near_pamless")
        self.assertGreaterEqual(int(ed_s["nickToFirstEditOffsetNt"]), 0)

    def test_ext03_four_arm_mediation_tsv_parser_roundtrip(self) -> None:
        tsv_text = (
            "# Measured 4-arm mediation dataset\n"
            "biological_unit_id\tbatch_id\tarm\ttarget_gene_log2fc\tago2_loaded_share_pct\tmre_site_occupancy\n"
            "D1\tB1\tintact\t-0.64\t36.0\t0.85\n"
            "D1\tB1\tmediator_deletion\t-0.03\t35.8\t0.02\n"
            "D1\tB1\trestored\t-0.61\t35.9\t0.82\n"
            "D1\tB1\tunrelated_control\t-0.63\t36.1\t0.84\n"
            "D2\tB1\tintact\t-0.59\t34.5\t0.84\n"
            "D2\tB1\tmediator_deletion\t-0.05\t35.1\t0.03\n"
            "D2\tB1\trestored\t-0.57\t34.8\t0.80\n"
            "D2\tB1\tunrelated_control\t-0.60\t34.7\t0.83\n"
        )
        parsed = parse_ext03_four_arm_mediation_tsv(tsv_text)
        self.assertEqual(len(parsed), 8)
        self.assertEqual(parsed[0]["biologicalUnitId"], "D1")
        self.assertAlmostEqual(float(parsed[0]["siteOccupancy"]), 0.85, places=6)

        # Placeholder `TEMPLATE_01` rows or header-only templates MUST raise ValueError!
        with self.assertRaises(ValueError):
            parse_ext03_four_arm_mediation_tsv(
                "biological_unit_id\tbatch_id\tarm\ttarget_gene_log2fc\n"
                "TEMPLATE_01\tB1\tintact\t-0.50\n"
            )
        with self.assertRaises(ValueError):
            parse_ext03_four_arm_mediation_tsv("# header only\nbiological_unit_id\tbatch_id\tarm\ttarget_gene_log2fc\n")


if __name__ == "__main__":
    unittest.main()
