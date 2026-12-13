"""Comprehensive adversarial regression suite for MiRAGE v1.25.4 (`D-01`..`D-10`, External Peer-Review & 100% Readiness)."""
from __future__ import annotations

import gzip
import json
import math
import os
from pathlib import Path
import sqlite3
import stat
import subprocess
import sys
import tempfile
import time
import unittest
import zipfile

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))


def _build_v1254_fixture_db(db_path: Path) -> Path:
    from scripts.init_db import (
        add_binding_site,
        add_expression_profile,
        add_family,
        add_guide_binding_site,
        add_mirna,
        add_prediction,
        apply_schema,
        seed_demo_data,
        seed_tissues,
    )

    conn = sqlite3.connect(db_path)
    try:
        apply_schema(conn)
        seed_tissues(conn)
        seed_demo_data(conn)
        add_mirna(conn, "hsa-miR-155-5p", "UUAAUGCUAAUCGUGAUAGGGGUU", ["miR-155-5p"])
        add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
        add_family(conn, "hsa-miR-155-5p", "miR-155-5p")
        add_family(conn, "hsa-let-7a-5p", "let-7-5p/98-5p")
        add_prediction(conn, "miR-155-5p", "SOCS1", -0.62, 99, 1, "ENST00000332029.2", "8mer", "24-31", 1.0)
        add_binding_site(conn, "miR-155-5p", "SOCS1", "ENST00000332029.2", 24, 31, "8mer", -0.62, -0.62, 1.0, -5.8)
        add_guide_binding_site(
            conn, "hsa-miR-155-5p", "miR-155-5p", "SOCS1", "ENST00000332029.2", 24, 31, "8mer", -0.62, -0.62, 1.0, -5.8
        )
        add_prediction(conn, "miR-155-5p", "CEBPB", -0.55, 98, 1, "ENST00000303004.3", "8mer", "554-561", 1.0)
        add_binding_site(conn, "miR-155-5p", "CEBPB", "ENST00000303004.3", 554, 561, "8mer", -0.55, -0.55, 1.0, -5.5)
        add_guide_binding_site(
            conn, "hsa-miR-155-5p", "miR-155-5p", "CEBPB", "ENST00000303004.3", 554, 561, "8mer", -0.55, -0.55, 1.0, -5.5
        )
        add_prediction(conn, "let-7-5p/98-5p", "HMGA2", -1.45, 99, 2, "ENST00000403681.3", "8mer;8mer", "21-28;2850-2857", 1.0)
        add_binding_site(conn, "let-7-5p/98-5p", "HMGA2", "ENST00000403681.3", 21, 28, "8mer", -0.72, -0.72, 1.0, -6.2)
        add_binding_site(conn, "let-7-5p/98-5p", "HMGA2", "ENST00000403681.3", 2850, 2857, "8mer", -0.73, -0.73, 1.0, -6.3)
        add_guide_binding_site(
            conn, "hsa-let-7a-5p", "let-7-5p/98-5p", "HMGA2", "ENST00000403681.3", 21, 28, "8mer", -0.72, -0.72, 1.0, -6.2
        )
        add_guide_binding_site(
            conn, "hsa-let-7a-5p", "let-7-5p/98-5p", "HMGA2", "ENST00000403681.3", 2850, 2857, "8mer", -0.73, -0.73, 1.0, -6.3
        )
        expr_dict = {
            "SOCS1": 120.0,
            "CEBPB": 110.0,
            "HMGA2": 140.0,
            "AGO2": 95.0,
            "AGO1": 60.0,
            "TNRC6A": 45.0,
            "GAPDH": 999430.0,
        }
        for g_sym, tpm_v in expr_dict.items():
            conn.execute(
                "INSERT OR REPLACE INTO mrna_expression(profile_id, gene_symbol, tpm) VALUES (1, ?, ?)",
                (g_sym, tpm_v),
            )
        add_expression_profile(conn, "endometrium", "cancer", "synthetic_demo_hela", expr_dict)
        conn.commit()
    finally:
        conn.close()
    return db_path


class TestV1254Comprehensive(unittest.TestCase):
    """End-to-end adversarial verification of MiRAGE v1.25.4 (`D-01`..`D-10`)."""

    def test_01_three_insert_bsai_golden_gate_circularization_and_idt_scales(self) -> None:
        from mirage_core.atlas_sidecar import get_biophysical_sidecar_atlas
        from mirage_core.ext03_trial import build_ext03_wetlab_execution_kit
        from mirage_core.protocol_card import (
            design_orthogonal_arm4_rescue_system,
            verify_in_silico_bsai_golden_gate_assembly,
        )

        atlas = get_biophysical_sidecar_atlas()
        checked = 0
        for g_sym, u_seq in sorted(atlas.gene_utr_sequences.items()):
            if len(u_seq) < 60:
                continue
            u_clean = u_seq.upper().replace("U", "T")
            pos_mre = u_clean[:95].find("AGCATTAA")
            flank_95 = u_clean[:95] if (24 <= pos_mre <= 70) else (u_clean[:42] + "AGCATTAA" + u_clean[42:87])
            orth = design_orthogonal_arm4_rescue_system(
                "8mer",
                "UUAAUGCUAAUCGUGAUAGGGGUU",
                flanking_utr_sequence=flank_95,
            )
            ed = orth["endogenousEditingConstructs"]
            gg = ed["goldenGateAddgene174038Oligos"]
            self.assertTrue(gg["completeThreeInsertKit"])
            self.assertTrue(str(gg["feScaffoldSenseIdtSequence"]).startswith("/5Phos/"))
            self.assertTrue(str(gg["feScaffoldAntisenseIdtSequence"]).startswith("/5Phos/"))
            self.assertEqual(gg["feScaffoldIdtMinScale"], "100nm")
            ver = verify_in_silico_bsai_golden_gate_assembly(
                spacer_sense_5to3=gg["spacerSense5to3"],
                spacer_antisense_5to3=gg["spacerAntisense5to3"],
                scaffold_sense_5to3=gg["feScaffoldSense5to3"],
                scaffold_antisense_5to3=gg["feScaffoldAntisense5to3"],
                extension_sense_5to3=gg["extensionSense5to3"],
                extension_antisense_5to3=gg["extensionAntisense5to3"],
                expected_u6_spacer=ed["u6ReadySpacer5to3"],
                expected_extension_plus_linker_and_tevopreq1=ed["pegrna3PrimeExtensionWithLinkerAndTevopreq15to3"],
            )
            self.assertTrue(ver["circularAssemblyVerified"], f"BsaI circularization failed on {g_sym}: {ver}")
            self.assertEqual(ver["residualBsaISitesInAssembledInsert"], 0)
            checked += 1
        self.assertGreaterEqual(checked, 40)

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            db = _build_v1254_fixture_db(tmp / "gg.sqlite")
            kit = build_ext03_wetlab_execution_kit(
                db_path=db,
                perturbed_mirna="hsa-miR-155-5p",
                target_gene="CEBPB",
                cell_line="HeLa",
                out_dir=tmp / "kit",
            )
            tsv_rows = [
                ln.split("\t")
                for ln in Path(kit["writtenFiles"]["idtDnaBulkOrderTsv"]).read_text(encoding="utf-8").splitlines()
                if ln.strip() and not ln.startswith("#") and not ln.startswith("Name\t")
            ]
            gg_rows = [r for r in tsv_rows if "_GG_" in r[0]]
            self.assertEqual(len(gg_rows), 6)

    def test_02_sdk_and_webui_reproduce_script_exec_parity(self) -> None:
        from mirage_core.sdk import MirageEngine

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            db = _build_v1254_fixture_db(tmp / "sdk.sqlite")
            repro_code = f"""
from mirage_core import MirageEngine
with MirageEngine({str(db)!r}, preset="paper_benchmark_v1_25_4") as eng:
    fwd = eng.predict_perturbation(
        mirna_profile={{"hsa-let-7a-5p": 6000.0, "hsa-miR-155-5p": 1200.0}},
        perturbed_mirna="hsa-miR-155-5p",
        effect="mimic_35pct",
        tissue="endometrium",
        condition="cancer",
        custom_utr_sequences=[{{"gene": "SOCS1", "transcriptId": "ENST00000332029.2", "sequence": "A" * 23 + "AGCAUUAA" + "U" * 80}}],
        post_perturbation_ago2_ip={{"sampleId": "IP_TEST", "replicateCount": 1, "denominatorScope": "all_sequenced_ago2_guides", "guideCounts": {{"hsa-miR-155-5p": 3500.0, "hsa-let-7a-5p": 6500.0}}}},
        evaluate_dose_stability=False,
    )
    rev = eng.deconvolve_reverse(
        mirna_profile={{"hsa-let-7a-5p": 6000.0, "hsa-miR-155-5p": 1200.0}},
        observed_lfc={{"SOCS1": -0.85, "CEBPB": -0.70, "HMGA2": 0.35, "GAPDH": 0.01, "AGO2": 0.0, "AGO1": 0.0, "TNRC6A": 0.0}},
        tissue="endometrium",
        condition="cancer",
    )
    iso = eng.predict_5p_isomir_shift(
        mirna_profile={{"hsa-let-7a-5p": 6000.0, "hsa-miR-155-5p": 1200.0}},
        mirna="hsa-miR-155-5p",
        shift_5p=-1,
        variant_fraction=0.5,
        tissue="endometrium",
        condition="cancer",
    )
"""
            ns: dict[str, object] = {}
            exec(repro_code, ns)  # noqa: S102
            self.assertIn("fwd", ns)
            self.assertIn("rev", ns)
            self.assertIn("iso", ns)

            class _FakeAnn:
                def __init__(self) -> None:
                    self.X = [[100.0, 90.0, 120.0, 999690.0], [110.0, 80.0, 130.0, 999680.0]]
                    self.obs = {"cluster": ["C1", "C2"]}
                    self.var_names = ["SOCS1", "CEBPB", "HMGA2", "GAPDH"]

            with MirageEngine(db) as eng:
                by_grp = eng.predict_anndata_by_group(
                    _FakeAnn(),
                    groupby="cluster",
                    mirna_profiles_by_group={
                        "C1": {"hsa-let-7a-5p": 5000.0, "hsa-miR-155-5p": 1000.0},
                        "C2": {"hsa-let-7a-5p": 2000.0, "hsa-miR-155-5p": 4000.0},
                    },
                    perturbed_mirna="hsa-miR-155-5p",
                    effect="mimic_35pct",
                    tissue="endometrium",
                    condition="cancer",
                )
                self.assertEqual(set(by_grp["groupPredictions"].keys()), {"C1", "C2"})

            # Also verify exact Web UI `buildReproducibilityScriptText` (`fit_baseline` -> `predict_perturbation` -> `protocol_card`) shape
            webui_repro = f"""
import json
from mirage_core import MirageEngine
with MirageEngine({str(db)!r}) as engine:
    baseline = engine.fit_baseline(
        mirna_counts="miRNA,count\\nhsa-miR-155-5p,1200\\nhsa-let-7a-5p,6000\\n",
        tissue="endometrium",
        condition="cancer",
        input_type="ngs",
        preset="paper_benchmark_v1_25_4",
    )
    perturbation = engine.predict_perturbation(
        baseline["jobId"],
        mirna="hsa-miR-155-5p",
        effect="mimic_35pct",
        tf_cascade_mode="auto",
        perturb_family=False,
    )
    protocol = perturbation.get("wetlabProtocolCard") or engine.protocol_card(
        perturbed_mirna="hsa-miR-155-5p",
        target_gene="CEBPB",
    )
"""
            ns_ui: dict[str, object] = {}
            exec(webui_repro, ns_ui)  # noqa: S102
            self.assertEqual(ns_ui["baseline"]["summary"]["presetProfile"], "paper_benchmark_v1_25_4")  # type: ignore[index]
            self.assertIn("markdownProtocol", ns_ui["protocol"])  # type: ignore[operator]

    def test_03_readonly_wheel_provenance_and_ext03_g7_lock(self) -> None:
        import _mirage_build_backend as backend

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            whl_dir = tmp / "dist"
            whl_name = backend.build_wheel(str(whl_dir))
            site_dir = tmp / "ro_site"
            with zipfile.ZipFile(whl_dir / whl_name, "r") as zf:
                zf.extractall(site_dir)
            db = _build_v1254_fixture_db(tmp / "wheel_g7.sqlite")
            kit_out = tmp / "kit_wheel"

            # Make installed wheel site-packages directory read-only (`0555`) to simulate system/container wheel install
            all_dirs = [site_dir, *sorted((p for p in site_dir.rglob("*") if p.is_dir()), reverse=True)]
            for p_f in site_dir.rglob("*"):
                if p_f.is_file():
                    os.chmod(p_f, stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)
            for p_d in all_dirs:
                os.chmod(p_d, stat.S_IRUSR | stat.S_IXUSR | stat.S_IRGRP | stat.S_IXGRP | stat.S_IROTH | stat.S_IXOTH)
            try:
                cmd = [
                    sys.executable,
                    "-c",
                    (
                        "import json, sys; "
                        f"sys.path[:] = [{str(site_dir)!r}] + [p for p in sys.path if 'MiRAGE' not in p]; "
                        "from mirage_core._runtime import resolve_provenance_file_map; "
                        "from mirage_core.ext03_trial import build_ext03_wetlab_execution_kit; "
                        "fmap = resolve_provenance_file_map(); "
                        "assert 'server/analysis.py' in fmap and 'scripts/run_benchmark_evaluation.py' in fmap, list(fmap); "
                        f"kit = build_ext03_wetlab_execution_kit(db_path={str(db)!r}, perturbed_mirna='hsa-miR-155-5p', target_gene='CEBPB', cell_line='HeLa', out_dir={str(kit_out)!r}); "
                        "shas = kit['reproducibility_manifest']['codeFilesSha256']; "
                        "assert len(shas) >= 35 and 'server/analysis.py' in shas and 'scripts/replay_geo_libraries.py' in shas; "
                        "print(json.dumps({'files': len(shas)}))"
                    ),
                ]
                proc = subprocess.run(cmd, cwd=str(tmp), capture_output=True, text=True, check=False)
                self.assertEqual(proc.returncode, 0, f"Read-only wheel G7 check failed: {proc.stderr}\n{proc.stdout}")
            finally:
                for p_d in reversed(all_dirs):
                    os.chmod(p_d, stat.S_IRWXU)
                for p_f in site_dir.rglob("*"):
                    if p_f.is_file():
                        os.chmod(p_f, stat.S_IRUSR | stat.S_IWUSR)

    def test_04_o1_gzip_streaming_cds_sponge_historical_mode_and_fast_isoform_ftot_none(self) -> None:
        from mirage_core.biophysics import (
            compute_cds_decoy_demand_params,
            compute_nonconserved_seed_sponge_params,
            compute_orthogonal_post_binding_efficacy,
        )
        from mirage_core.coupled_isoform_fast import solve_single_gene_coupled_isoform_fast
        from server import analysis as A

        # 1) Tandem-APA closed-loop + boundary S3 (`v1.25.4`): proximal APA shortening (`L_p = 500 nt` vs `6000 nt`) increases post-binding efficacy!
        e_v1254_prox_apa = compute_orthogonal_post_binding_efficacy(
            -0.45, "8mer", predicted_ln_kd=-4.5, utr_length_nt=6000.0, utr_start_1based=250, utr_end_1based=257,
            s3_mode="closed_loop_boundary_apa_decay", apa_cleavage_profile=((500.0, 1.0),),
        )
        e_v1254_dist_apa = compute_orthogonal_post_binding_efficacy(
            -0.45, "8mer", predicted_ln_kd=-4.5, utr_length_nt=6000.0, utr_start_1based=250, utr_end_1based=257,
            s3_mode="closed_loop_boundary_apa_decay", apa_cleavage_profile=((6000.0, 1.0),),
        )
        self.assertGreater(e_v1254_prox_apa, e_v1254_dist_apa)

        # 2) Historical `v1.24.0` additive CDS+S1 vs `R-07` non-overlapping mode (`D-10`)
        c_bm_r07, c_ka_r07 = compute_cds_decoy_demand_params(
            "UGAGGUAGUAGGUUGUAUAGUU", 0.05, 1.0, 2.0, 0.30, nonconserved_sponge_fraction=0.25, cds_sponge_overlap_mode="non_overlapping_r07"
        )
        s_bm_r07, s_ka_r07 = compute_nonconserved_seed_sponge_params(
            "UGAGGUAGUAGGUUGUAUAGUU", 0.05, 1.0, 2.0, 0.25, cds_decoy_effective_demand=c_bm_r07 * c_ka_r07, cds_sponge_overlap_mode="non_overlapping_r07"
        )
        c_bm_leg, c_ka_leg = compute_cds_decoy_demand_params(
            "UGAGGUAGUAGGUUGUAUAGUU", 0.05, 1.0, 2.0, 0.30, nonconserved_sponge_fraction=0.25, cds_sponge_overlap_mode="additive_legacy_v1_24_0"
        )
        s_bm_leg, s_ka_leg = compute_nonconserved_seed_sponge_params(
            "UGAGGUAGUAGGUUGUAUAGUU", 0.05, 1.0, 2.0, 0.25, cds_decoy_effective_demand=c_bm_leg * c_ka_leg, cds_sponge_overlap_mode="additive_legacy_v1_24_0"
        )
        self.assertGreater(c_bm_leg * c_ka_leg + s_bm_leg * s_ka_leg, c_bm_r07 * c_ka_r07 + s_bm_r07 * s_ka_r07)

        # 3) `coupled_isoform_fast` safe reconstruction when `rec["f_tot"]` is None (`D-10`)
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            gz_path = tmp / "obs.csv.gz"
            with gzip.open(gz_path, "wt", encoding="utf-8") as fh:
                fh.write("Gene_Symbol,TPM\nSOCS1,45.0\nCEBPB,55.0\nHMGA2,180.0\nGAPDH,999720.0\n")
            tpm_map, _, _, prov = A.parse_rna_table_from_path_with_provenance(gz_path, "obs.csv.gz")
            self.assertAlmostEqual(tpm_map["HMGA2"], 180.0, places=6)
            self.assertEqual(prov["detectedInputUnit"], "tpm")

            db = _build_v1254_fixture_db(tmp / "iso_fast.sqlite")
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                sim_a = A.simulate_expression_profile(
                    conn, profile_id=1, input_type="ngs", mirna_weights={"hsa-let-7a-5p": 6000.0, "hsa-miR-155-5p": 1200.0},
                    matching_mode="continuous_langmuir", max_mirna_molecules=12000, max_mrna_molecules=250000,
                    active_mirna_fraction=0.85, continuous_survival_formula="coupled_steady_state_kinetic",
                    is_baseline_state=True, include_coupled_snapshot=True, include_match_rows=False,
                )
                sim_b = A.simulate_expression_profile(
                    conn, profile_id=1, input_type="ngs", mirna_weights={"hsa-let-7a-5p": 3900.0, "hsa-miR-155-5p": 4200.0},
                    matching_mode="continuous_langmuir", max_mirna_molecules=12000, max_mrna_molecules=250000,
                    active_mirna_fraction=0.85, continuous_survival_formula="coupled_steady_state_kinetic",
                    is_baseline_state=False,
                    baseline_subpop_calibration_by_gene=sim_a["baseline_subpop_calibration_by_gene"],
                    include_coupled_snapshot=True, include_match_rows=False,
                )
                snap_a = sim_a["_coupled_solver_snapshot"]
                snap_b = sim_b["_coupled_solver_snapshot"]
                iso_prof = [
                    {"transcriptId": "HMGA2_short", "lengthNt": 500, "expressionShare": 0.5},
                    {"transcriptId": "HMGA2_long", "lengthNt": 3200, "expressionShare": 0.5},
                ]
                ret_fn = lambda iso_e, us, ue, _tx, **_kw: int(ue) <= int(iso_e["lengthNt"])
                ref_sol = solve_single_gene_coupled_isoform_fast(
                    "HMGA2", iso_prof, snap_a, snap_b,
                    isoform_retains_site_fn=ret_fn,
                    base_surv_ratio_sum_other=1_000_000.0, t0_tpm_g=140.0, orig_surv_ratio_g=1.18, data_a_tpm_g=140.0,
                )
                for r_a in snap_a["active_group_records"]:
                    r_a["f_tot"] = None
                for r_b in snap_b["active_group_records"]:
                    r_b["f_tot"] = None
                none_ftot_sol = solve_single_gene_coupled_isoform_fast(
                    "HMGA2", iso_prof, snap_a, snap_b,
                    isoform_retains_site_fn=ret_fn,
                    base_surv_ratio_sum_other=1_000_000.0, t0_tpm_g=140.0, orig_surv_ratio_g=1.18, data_a_tpm_g=140.0,
                )
                self.assertIsNotNone(ref_sol)
                self.assertIsNotNone(none_ftot_sol)
                assert ref_sol is not None and none_ftot_sol is not None
                self.assertAlmostEqual(ref_sol[0], none_ftot_sol[0], places=12)
            finally:
                conn.close()


if __name__ == "__main__":
    unittest.main()
