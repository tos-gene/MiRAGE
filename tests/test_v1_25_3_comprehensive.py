"""Comprehensive adversarial regression suite for MiRAGE v1.25.3 (15-Item 100/100 Third-Party Review Remediation & Phase Portrait UI)."""
from __future__ import annotations

import contextlib
import inspect
import io
import json
import math
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))


def _build_v1253_fixture_db(db_path: Path) -> Path:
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

    with contextlib.closing(sqlite3.connect(db_path)) as conn:
        apply_schema(conn)
        seed_tissues(conn)
        seed_demo_data(conn)
        add_mirna(conn, "hsa-miR-1-3p", "UGGAAUGUAAAGAAGUAUGUAU", ["hsa-miR-1", "miR-1-3p"])
        add_mirna(conn, "hsa-miR-124-3p.1", "UAAGGCACGCGGUGAAUGCC", ["hsa-miR-124-3p", "miR-124"])
        add_mirna(conn, "hsa-miR-155-5p", "UUAAUGCUAAUCGUGAUAGGGGUU", ["miR-155-5p"])
        add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
        add_family(conn, "hsa-miR-1-3p", "miR-1-3p/206")
        add_family(conn, "hsa-miR-124-3p.1", "miR-124-3p.1")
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
        add_prediction(conn, "miR-155-5p", "BACH1", -0.58, 98, 1, "ENST00000286800.5", "8mer", "240-247", 1.0)
        add_binding_site(conn, "miR-155-5p", "BACH1", "ENST00000286800.5", 240, 247, "8mer", -0.58, -0.58, 1.0, -5.6)
        add_guide_binding_site(
            conn, "hsa-miR-155-5p", "miR-155-5p", "BACH1", "ENST00000286800.5", 240, 247, "8mer", -0.58, -0.58, 1.0, -5.6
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
            "BACH1": 100.0,
            "HMGA2": 140.0,
            "AGO2": 95.0,
            "AGO1": 60.0,
            "TNRC6A": 45.0,
            "GAPDH": 999330.0,
        }
        for g_sym, tpm_v in expr_dict.items():
            conn.execute(
                "INSERT OR REPLACE INTO mrna_expression(profile_id, gene_symbol, tpm) VALUES (1, ?, ?)",
                (g_sym, tpm_v),
            )
        add_expression_profile(conn, "endometrium", "cancer", "synthetic_demo_hela", expr_dict)
        conn.commit()
    return db_path


class TestV1253Comprehensive(unittest.TestCase):
    """End-to-end verification of MiRAGE v1.25.3 (`P0-1`..`P0-4`, `P1-1`..`P1-5`, `P2-1`..`P2-5`, `P3-1`, & Proposal A)."""

    def test_phase1_p0_symmetric_delta_ago2_tf_auto_ssot_provenance_and_git_tags(self) -> None:
        from mirage_core import MODEL_VERSION
        from mirage_core._runtime import discover_provenance_source_files
        from mirage_core.atlas_sidecar import SIDECAR_FILENAME
        from mirage_core.ext03_trial import build_ext03_wetlab_execution_kit
        from mirage_core.sdk import MirageEngine
        from server import analysis as A

        self.assertEqual(MODEL_VERSION, "1.25.6")
        self.assertEqual(
            inspect.signature(MirageEngine.predict_perturbation).parameters["tf_cascade_mode"].default,
            "auto",
        )
        self.assertAlmostEqual(float(A.parse_tf_cascade_eta(0.05)[1]), 0.05, places=12)

        if (REPO_ROOT / ".git").exists():
            proc = subprocess.run(["git", "-C", str(REPO_ROOT), "tag", "-l"], capture_output=True, text=True, check=False)
            if proc.returncode == 0:
                for tag_s in proc.stdout.splitlines():
                    if tag_s.strip():
                        self.assertTrue(tag_s.strip().isascii(), f"Non-ASCII Git tag found: {tag_s!r}")

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            db = _build_v1253_fixture_db(tmp / "p0.sqlite")
            s1 = A.run_analysis(
                db,
                {
                    "tissue": "endometrium",
                    "condition": "cancer",
                    "inputType": "ngs",
                    "fileText": "miRNA,count\nhsa-let-7a-5p,6000\nhsa-miR-155-5p,1200\n",
                    "dataUseAcknowledged": True,
                },
                tmp,
            )
            res_pt = A.run_option_mirna_perturbation(
                db,
                {
                    "jobId": s1["jobId"],
                    "mirna": "hsa-miR-155-5p",
                    "effect": "mimic_35pct",
                    "pointPredictionOnly": True,
                    "evaluateDoseStability": False,
                    "_skipDiskCsv": True,
                    "_returnInMemoryRows": True,
                },
                tmp,
            )
            res_fl = A.run_option_mirna_perturbation(
                db,
                {
                    "jobId": s1["jobId"],
                    "mirna": "hsa-miR-155-5p",
                    "effect": "mimic_35pct",
                    "pointPredictionOnly": False,
                    "evaluateDoseStability": False,
                    "_skipDiskCsv": True,
                    "_returnInMemoryRows": True,
                },
                tmp,
            )
            pt_rows = {str(r["Gene_Symbol"]): r for r in (res_pt.get("inMemoryDataBRows") or [])}
            fl_rows = {str(r["Gene_Symbol"]): r for r in (res_fl.get("inMemoryDataBRows") or [])}
            self.assertIn("HMGA2", pt_rows)
            for gk in set(pt_rows) & set(fl_rows):
                for col in ("delta_bound_ago2_perturbed", "delta_bound_ago2_sibling", "delta_bound_ago2_other"):
                    self.assertAlmostEqual(float(pt_rows[gk][col]), float(fl_rows[gk][col]), places=12)
            # Evicted non-target HMGA2 under miR-155 mimic MUST have negative delta_bound_ago2_other (< 0), never +B_g^(B) corruption!
            self.assertLess(float(pt_rows["HMGA2"]["delta_bound_ago2_other"]), 0.0)

            kit = build_ext03_wetlab_execution_kit(
                db_path=db,
                perturbed_mirna="hsa-miR-155-5p",
                target_gene="CEBPB",
                cell_line="HeLa",
                out_dir=tmp / "ext03",
            )
            code_shas = kit["reproducibility_manifest"]["codeFilesSha256"]
            req_core = set(
                discover_provenance_source_files(
                    REPO_ROOT,
                    extra_files=("server/analysis.py", f"data/sidecars/{SIDECAR_FILENAME}"),
                )
            )
            self.assertTrue(req_core <= set(code_shas.keys()))

            dna_lines = Path(kit["writtenFiles"]["idtDnaBulkOrderTsv"]).read_text(encoding="utf-8").splitlines()
            data_rows = [
                ln.split("\t")
                for ln in dna_lines
                if ln.strip() and not ln.lstrip().startswith("#") and not ln.startswith("Name\t")
            ]
            self.assertGreaterEqual(len(data_rows), 8)
            gg_cnt = 0
            for row in data_rows:
                seq_s = row[1].replace(" ", "")
                raw_nt = len(seq_s.replace("/5Phos/", ""))
                self.assertLessEqual(raw_nt, 120, f"IDT bulk DNA oligo exceeds 120 nt: {row[0]} ({raw_nt} nt)")
                if "_GG_" in row[0]:
                    gg_cnt += 1
                    if "_Scaffold_" in row[0]:
                        self.assertTrue(seq_s.startswith("/5Phos/"))
                        self.assertEqual(raw_nt, 82)
                        self.assertEqual(row[2], "100nm")
                    else:
                        self.assertLessEqual(raw_nt, 90, f"Golden Gate spacer/extension exceeds 90 nt standard IDT limit: {row[0]} ({raw_nt} nt)")
                        self.assertEqual(row[2], "25nm" if raw_nt <= 60 else "100nm")
            self.assertEqual(gg_cnt, 6)
            eb_path = Path(kit["writtenFiles"]["idtEblocksU6CassetteTsv"])
            self.assertTrue(eb_path.is_file())
            eb_rows = [
                ln.split("\t")
                for ln in eb_path.read_text(encoding="utf-8").splitlines()
                if ln.strip() and not ln.lstrip().startswith("#") and not ln.startswith("Name\t")
            ]
            self.assertEqual(len(eb_rows), 1)
            self.assertTrue(300 <= len(eb_rows[0][1]) <= 550)

    def test_phase1_p02_pegrna_u6_tier_no_nag_shield_spg_shield_and_peglit_linker(self) -> None:
        from mirage_core.protocol_card import design_orthogonal_arm4_rescue_system

        # Flanking 3'UTR where a native +1G 19-nt protospacer + NGG exists alongside non-G spacers
        flank = "A" * 28 + "GCTAGCATGCATGCA" + "AGCATTA" + "A" + "CCAGG" + "T" * 35
        orth = design_orthogonal_arm4_rescue_system(
            "8mer",
            "UUAAUGCUAAUCGUGAUAGGGGUU",
            flanking_utr_sequence=flank,
        )
        ed = orth["endogenousEditingConstructs"]
        self.assertTrue(str(ed["u6ReadySpacer5to3"]).startswith("G"))
        self.assertIn(ed["u6InitiationMatchTier"], ("native_20nt_GN19", "genomic_matched_21nt_GN20", "prepended_21nt_gN20"))
        self.assertNotIn("->NAG", str(ed.get("pamDisruptionType") or ""))
        lnk = str(ed["pegLitLinker8nt5to3"])
        self.assertEqual(len(lnk), 8)
        for forbidden in ("GGTCTC", "GAGACC", "CGTCTC", "GAGACG", "TTTT"):
            self.assertNotIn(forbidden, lnk)
        gg = ed["goldenGateAddgene174038Oligos"]
        self.assertTrue(bool(gg["idt25nmStdSynthesisAccepted"]))
        for k_ol in (
            "spacerSense5to3",
            "spacerAntisense5to3",
            "extensionSense5to3",
            "extensionAntisense5to3",
        ):
            self.assertLessEqual(len(str(gg[k_ol])), 60)

    def test_phase2_p1_pure_boundary_s3_rate_space_ceiling_non_aliased_presets_and_ui(self) -> None:
        from mirage_core.biophysics import (
            CALIBRATED_INDIRECT_GAIN,
            calibrate_gene_channels,
            compute_orthogonal_post_binding_efficacy,
        )
        from mirage_core.presets import DEFAULT_CANONICAL_PRESET_ID, resolve_preset_options
        from server import analysis as A

        self.assertEqual(DEFAULT_CANONICAL_PRESET_ID, "paper_benchmark_v1_25_6")

        # 1) Tandem-APA dynamic boundary distance (`P1-1`): proximal poly(A) cleavage increases S3 efficacy of upstream MRE
        e_dist = compute_orthogonal_post_binding_efficacy(
            -0.45,
            "8mer",
            predicted_ln_kd=-4.5,
            utr_length_nt=4800.0,
            utr_start_1based=450,
            utr_end_1based=457,
            apa_cleavage_profile=((4800.0, 1.0),),
        )
        e_prox = compute_orthogonal_post_binding_efficacy(
            -0.45,
            "8mer",
            predicted_ln_kd=-4.5,
            utr_length_nt=4800.0,
            utr_start_1based=450,
            utr_end_1based=457,
            apa_cleavage_profile=((490.0, 0.92), (4800.0, 0.08)),
        )
        self.assertGreater(e_prox, e_dist + 0.03)

        # 2) Rate-space kinetic ceiling & saturating direct deadenylation (`P1-2`) vs historical nested_cv_calibrated
        _yk, hr_kin, ch_kin = calibrate_gene_channels(
            0.40,
            is_direct_target=False,
            baseline_occupancy=0.60,
            baseline_survival_a=0.62,
            correction_r_fallback=1.0 / 0.62,
            calibration_mode="rate_space_kinetic_calibrated",
            perturbed_mirna_log2fc=0.0,
            endogenous_displacement_log2fc=0.40,
            other_mirnas_log2fc=0.40,
        )
        hr_raw = float(ch_kin["baseline_repression_headroom_raw_log2fc"])
        expected_kin = math.log2(1.0 + CALIBRATED_INDIRECT_GAIN * (math.pow(2.0, hr_raw) - 1.0))
        self.assertAlmostEqual(hr_kin, expected_kin, places=12)
        self.assertLess(hr_kin, CALIBRATED_INDIRECT_GAIN * hr_raw)

        y_sat, _, _ = calibrate_gene_channels(
            -3.0,
            is_direct_target=True,
            baseline_occupancy=0.10,
            baseline_survival_a=0.92,
            correction_r_fallback=1.0 / 0.92,
            calibration_mode="rate_space_kinetic_calibrated",
            perturbed_mirna_log2fc=-3.0,
            endogenous_displacement_log2fc=0.0,
        )
        self.assertGreater(y_sat, -2.40)

        # 3) Zero historical preset aliasing across 9 canonical presets (`P1-4`)
        preset_ids = (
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
        hashes = set()
        for pid in preset_ids:
            po = resolve_preset_options(pid)
            _, h = A.build_effective_model_config_and_hash(
                matching_mode=str(po.get("matchingMode", "continuous_langmuir")),
                site_overlap_mode=str(po.get("siteOverlapMode", "competitive")),
                continuous_survival_formula=str(po.get("continuousSurvivalFormula", "coupled_steady_state_kinetic")),
                post_binding_efficacy_mode=str(po.get("postBindingEfficacyMode", "context_scaled")),
                close_site_interaction_mode=str(po.get("closeSiteInteractionMode", "boltzmann_cooperative_13nt")),
                steric_exclusion_gap_nt=int(po.get("stericExclusionGapNt", 13)),
                active_mirna_fraction=float(po.get("activeMirnaFraction", 0.85)),
                apo_ago2_turnover_ratio=float(po.get("apoAgo2TurnoverRatio", 2.5)),
                cds_decoy_demand_fraction=float(po.get("cdsDecoyDemandFraction", 0.0)),
                nonconserved_seed_sponge_fraction=float(po.get("nonconservedSeedSpongeFraction", 0.0)),
                amplitude_calibration_mode=str(po.get("amplitudeCalibrationMode", "off")),
                stoichiometry_mode=str(po.get("stoichiometryMode", "fixed_canonical")),
                local_accessibility_mode=str(po.get("localAccessibilityMode", "off")),
                calibration_direct_gain=float(po.get("calibrationDirectGain", 1.84)),
                calibration_indirect_gain=float(po.get("calibrationIndirectGain", 2.25)),
                cds_sponge_overlap_mode=str(po.get("cdsSpongeOverlapMode", "non_overlapping_r07")),
            )
            hashes.add(h)
        self.assertEqual(len(hashes), 10)

        # 4) Web UI real-input reproducibility script & 4-quadrant phase portrait (`P1-5` & Proposal A)
        js_txt = (REPO_ROOT / "public" / "app.js").read_text(encoding="utf-8")
        css_txt = (REPO_ROOT / "public" / "styles.css").read_text(encoding="utf-8")
        self.assertIn("state.lastStep1Payload", js_txt)
        self.assertIn("effectiveModelConfigHash", js_txt)
        self.assertNotIn('"hsa-let-7a-5p": 750.0', js_txt)
        self.assertIn("dot-tug", js_txt)
        self.assertIn("wf-bar-static", js_txt)
        self.assertIn(".dot-tug", css_txt)
        self.assertIn(".wf-bar-static", css_txt)

    def test_phase3_p2_anndata_streaming_reverse_transient_path_decomposition_and_security(self) -> None:
        from mirage_core import (
            baseline_and_state,
            coupled_langmuir_solver,
            discrete_matching,
            perturbation_orchestrator,
            site_and_isoform_scanning,
            tf_cascade,
        )
        from mirage_core.sdk import extract_expression_from_anndata_grouped
        from server import analysis as A
        from server import app as app_mod

        # 1) Monolith decomposition (< 6,500 lines) & server.analysis monkeypatch propagation (`P2-4`)
        ec_lines = len((REPO_ROOT / "mirage_core" / "engine_core.py").read_text(encoding="utf-8").splitlines())
        self.assertLess(ec_lines, 6500)
        extracted = (
            tf_cascade,
            site_and_isoform_scanning,
            discrete_matching,
            coupled_langmuir_solver,
            baseline_and_state,
            perturbation_orchestrator,
        )
        for mod in extracted:
            assert mod.__file__ is not None
            self.assertLess(len(Path(mod.__file__).read_text(encoding="utf-8").splitlines()), 6000)
        orig_np = A.HAS_NUMPY
        with mock.patch.object(A, "HAS_NUMPY", False):
            for mod in extracted:
                self.assertFalse(mod._ec.HAS_NUMPY)
        self.assertEqual(A.HAS_NUMPY, orig_np)

        # 2) AnnData CSC & COO pseudobulk parity across both NumPy and pure-Python stdlib fallback (`P2-1`)
        class _Obs:
            def __init__(self, g: list[str]) -> None:
                self._g = g

            def __getitem__(self, _k: str) -> list[str]:
                return self._g

        class _Var:
            def __init__(self, names: list[str]) -> None:
                self.index = names

        class _Csr:
            format = "csr"

            def __init__(self, rows: list[list[float]]) -> None:
                self.shape = (len(rows), len(rows[0]))
                self.indptr = [0]
                self.indices: list[int] = []
                self.data: list[float] = []
                for r in rows:
                    for j, v in enumerate(r):
                        if v != 0.0:
                            self.indices.append(j)
                            self.data.append(v)
                    self.indptr.append(len(self.data))

        class _Csc:
            format = "csc"

            def __init__(self, rows: list[list[float]]) -> None:
                self.shape = (len(rows), len(rows[0]))
                self.indptr = [0]
                self.indices: list[int] = []
                self.data: list[float] = []
                for j in range(self.shape[1]):
                    for i in range(self.shape[0]):
                        if rows[i][j] != 0.0:
                            self.indices.append(i)
                            self.data.append(rows[i][j])
                    self.indptr.append(len(self.data))

        class _Coo:
            format = "coo"

            def __init__(self, rows: list[list[float]]) -> None:
                self.shape = (len(rows), len(rows[0]))
                self.row: list[int] = []
                self.col: list[int] = []
                self.data: list[float] = []
                for i, r in enumerate(rows):
                    for j, v in enumerate(r):
                        if v != 0.0:
                            self.row.append(i)
                            self.col.append(j)
                            self.data.append(v)

        class _Ann:
            def __init__(self, x: object, grp: list[str], gns: list[str]) -> None:
                self.X = x
                self.obs = _Obs(grp)
                self.var = _Var(gns)
                self.var_names = gns

        mat_rows = [[12.0, 0.0, 6.0, 2.0], [0.0, 9.0, 3.0, 3.0], [4.0, 4.0, 0.0, 8.0]]
        grps = ["G1", "G2", "G1"]
        gns = ["AGO2", "HMGA2", "SOCS1", "GAPDH"]
        r_csr, _, _ = extract_expression_from_anndata_grouped(_Ann(_Csr(mat_rows), grps, gns), groupby="g")
        r_csc, _, _ = extract_expression_from_anndata_grouped(_Ann(_Csc(mat_rows), grps, gns), groupby="g")
        r_coo, _, _ = extract_expression_from_anndata_grouped(_Ann(_Coo(mat_rows), grps, gns), groupby="g")
        for c_k in ("G1", "G2"):
            for g_k in gns:
                self.assertAlmostEqual(r_csr[c_k].get(g_k, 0.0), r_csc[c_k].get(g_k, 0.0), places=9)
                self.assertAlmostEqual(r_csr[c_k].get(g_k, 0.0), r_coo[c_k].get(g_k, 0.0), places=9)

        # 3) Zero-Base64 transient_observed_path Reverse MiRAGE streaming (`P2-3`) & Host/Content-Type security (`P2-5`)
        import types as _types

        dummy_h = _types.SimpleNamespace(
            server=_types.SimpleNamespace(server_address=("0.0.0.0", 8080), server_name="0.0.0.0")
        )
        allowed_h = app_mod.MiRAGEHandler._allowed_hostnames(dummy_h)  # type: ignore[arg-type]
        self.assertNotIn("0.0.0.0", allowed_h)
        self.assertNotIn("::", allowed_h)
        self.assertNotIn("observedRnaBase64", (REPO_ROOT / "server" / "app.py").read_text(encoding="utf-8"))

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            db = _build_v1253_fixture_db(tmp / "rev.sqlite")
            s1 = A.run_analysis(
                db,
                {
                    "tissue": "endometrium",
                    "condition": "cancer",
                    "inputType": "ngs",
                    "fileText": "miRNA,count\nhsa-let-7a-5p,5000\nhsa-miR-155-5p,1500\n",
                    "dataUseAcknowledged": True,
                },
                tmp,
            )
            obs_txt = (
                "Gene_Symbol\tTPM\nSOCS1\t42.0\nCEBPB\t40.0\nBACH1\t38.0\n"
                "HMGA2\t195.0\nGAPDH\t999540.0\nAGO2\t94.0\nAGO1\t60.0\nTNRC6A\t46.0\n"
            )
            obs_file = tmp / "observed_stream.tsv"
            obs_file.write_text(obs_txt, encoding="utf-8")
            rv_mem = A.run_option_reverse_mirage(
                db,
                {"jobId": s1["jobId"], "observedRnaText": obs_txt, "_skipDiskCsv": True},
                tmp,
            )
            rv_file = A.run_option_reverse_mirage(
                db,
                {"jobId": s1["jobId"], "_skipDiskCsv": True},
                tmp,
                transient_observed_path=obs_file,
                transient_observed_label="observed_stream.tsv",
            )
            self.assertGreaterEqual(len(rv_file["topDrivers"]), 1)
            self.assertEqual(rv_mem["topDrivers"][0]["seed_family"], rv_file["topDrivers"][0]["seed_family"])
            self.assertEqual(rv_mem["topDrivers"], rv_file["topDrivers"])


if __name__ == "__main__":
    unittest.main()
