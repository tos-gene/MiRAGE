"""Comprehensive regression suite for MiRAGE v1.25.1 (`P0`, `P1`, `P2`, `P3` Third-Party Review Remediations)."""
from __future__ import annotations

import contextlib
import io
import json
import os
from pathlib import Path
import sqlite3
import sys
import tempfile
import unittest
from unittest import mock

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))


class _NonClosingBytesIO(io.BytesIO):
    def close(self) -> None:
        pass


class _InMemoryHttpSocket:
    def __init__(self, req_bytes: bytes) -> None:
        self._r = _NonClosingBytesIO(req_bytes)
        self._w = _NonClosingBytesIO()

    def makefile(self, mode: str, *_args: object, **_kwargs: object) -> io.BytesIO:
        return self._r if "r" in mode else self._w

    def sendall(self, data: bytes) -> None:
        self._w.write(data)

    def close(self) -> None:
        pass

    def response_bytes(self) -> bytes:
        return self._w.getvalue()


def _build_fixture_db(db_path: Path) -> Path:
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
        add_prediction(conn, "miR-155-5p", "SOCS1", -0.62, 99, 1, "ENST00000332029.3", "8mer", "120-127", 1.0)
        add_binding_site(conn, "miR-155-5p", "SOCS1", "ENST00000332029.3", 120, 127, "8mer", -0.62, -0.62, 1.0, -5.8)
        add_guide_binding_site(
            conn, "hsa-miR-155-5p", "miR-155-5p", "SOCS1", "ENST00000332029.3", 120, 127, "8mer", -0.62, -0.62, 1.0, -5.8
        )
        add_prediction(conn, "let-7-5p/98-5p", "HMGA2", -1.45, 99, 2, "ENST00000403681.3", "8mer;8mer", "60-67;180-187", 1.0)
        add_binding_site(conn, "let-7-5p/98-5p", "HMGA2", "ENST00000403681.3", 60, 67, "8mer", -0.72, -0.72, 1.0, -6.2)
        add_binding_site(conn, "let-7-5p/98-5p", "HMGA2", "ENST00000403681.3", 180, 187, "8mer", -0.73, -0.73, 1.0, -6.3)
        add_guide_binding_site(
            conn, "hsa-let-7a-5p", "let-7-5p/98-5p", "HMGA2", "ENST00000403681.3", 60, 67, "8mer", -0.72, -0.72, 1.0, -6.2
        )
        add_guide_binding_site(
            conn, "hsa-let-7a-5p", "let-7-5p/98-5p", "HMGA2", "ENST00000403681.3", 180, 187, "8mer", -0.73, -0.73, 1.0, -6.3
        )
        expr_dict = {
            "SOCS1": 120.0,
            "HMGA2": 140.0,
            "AGO2": 95.0,
            "AGO1": 60.0,
            "TNRC6A": 45.0,
            "GAPDH": 999540.0,
        }
        for g_sym, tpm_v in expr_dict.items():
            conn.execute(
                "INSERT OR REPLACE INTO mrna_expression(profile_id, gene_symbol, tpm) VALUES (1, ?, ?)",
                (g_sym, tpm_v),
            )
        add_expression_profile(conn, "endometrium", "cancer", "synthetic_demo_hela", expr_dict)
        conn.commit()
    return db_path


class TestV1251Comprehensive(unittest.TestCase):
    """End-to-end verification of all `v1.25.1` remediations from the third-party strict audit."""

    def test_p0_1_full_code_files_sha256_provenance_enforcement(self) -> None:
        from scripts import evaluate_goal_criteria as eval_crit
        from scripts import run_benchmark_evaluation as B
        from server import analysis as A

        fake_ref_hash = "sha256:" + ("a" * 64)
        base_manifest = {
            "referenceDbContentHash": fake_ref_hash,
            "externalEvidenceSchemaVersion": B.EXTERNAL_EVIDENCE_SCHEMA_VERSION,
            "modelVersion": A.MODEL_VERSION,
            "codeProvenanceVersion": A.CODE_PROVENANCE_VERSION,
            "analysisStateSchemaVersion": A.ANALYSIS_STATE_SCHEMA_VERSION,
            "codeFilesSha256": {
                "server/analysis.py": B._sha256_file(REPO_ROOT / "server/analysis.py"),
                "scripts/run_benchmark_evaluation.py": B._sha256_file(REPO_ROOT / "scripts/run_benchmark_evaluation.py"),
                "mirage_core/biophysics.py": "f" * 64,
            },
        }
        ok, msg = eval_crit.validate_external_evidence(
            {"reproducibility_manifest": base_manifest},
            "libraries",
            fake_ref_hash,
            require_current_build=True,
        )
        self.assertFalse(ok)
        self.assertIn("does not match this build", msg)

    def test_p0_2_and_p0_3_ext03_kit_complete_oligos_and_cli_doctor_sidecar_sha(self) -> None:
        from mirage_core.cli import _format_quick_benchmark_scorecard, main as cli_main
        from mirage_core.ext03_trial import build_ext03_wetlab_execution_kit

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            db = _build_fixture_db(tmp / "p0.sqlite")
            kit = build_ext03_wetlab_execution_kit(
                db_path=db,
                perturbed_mirna="hsa-miR-155-5p",
                target_gene="SOCS1",
                cell_line="HeLa",
                mirna_profile={"hsa-let-7a-5p": 12000.0, "hsa-miR-155-5p": 150.0},
                baseline_rna={"SOCS1": 120.0, "HMGA2": 140.0, "AGO2": 95.0, "GAPDH": 999645.0},
                out_dir=tmp / "kit",
            )
            wf = kit["writtenFiles"]
            dna_txt = Path(wf["idtDnaBulkOrderTsv"]).read_text(encoding="utf-8")
            md_txt = Path(wf["benchProtocolMarkdown"]).read_text(encoding="utf-8")
            self.assertIn("H840A_epegRNA_template", dna_txt)
            self.assertIn("HDR_120nt_ssODN", dna_txt)
            self.assertNotIn("None%", md_txt)
            self.assertIsNotNone(kit["emergentSpecificitySweetSpot"].get("sweetSpotSharePct"))

            buf_doc = io.StringIO()
            with contextlib.redirect_stdout(buf_doc):
                rc_doc = cli_main(["doctor", "--db", str(db), "--json"])
            self.assertEqual(rc_doc, 0)
            doc_json = json.loads(buf_doc.getvalue())
            self.assertEqual(doc_json["modelVersion"], "1.25.5")
            self.assertTrue(doc_json.get("sidecarSha256"))

        fake_q = {
            "modelVersion": "1.25.5",
            "referenceDbContentHash": "sha256:" + ("3" * 64),
            "elapsedSeconds": 0.5,
            "allPillarsPassed": True,
            "pillars": [
                {"showcaseId": "showcase_indirect_derepression", "passed": True, "elapsedMs": 12.0, "metrics": {"hmga2Log2FC": 0.48}},
                {"showcaseId": "showcase_5p_isomir_rewiring", "passed": True, "elapsedMs": 10.0, "metrics": {"rewiredGenes": 14}},
                {"showcaseId": "showcase_reverse_driver_vs_shadow", "passed": True, "elapsedMs": 8.0, "metrics": {"condQ": 1.2e-6}},
                {"showcaseId": "showcase_saturation_and_apa_flip", "passed": True, "elapsedMs": 15.0, "metrics": {"sweetSpot": 20.0}},
                {"showcaseId": "biophysical_stage1_invariants_and_arm4_orthogonality", "passed": True, "elapsedMs": 4.0, "metrics": {"collisions": 0}},
                {"showcaseId": "cell_context_paradox_shapley_rewiring", "passed": True, "elapsedMs": 18.0, "metrics": {"maxAbsShapleyResidual": 0.0, "rewiredGeneCount": 4}},
            ],
        }
        txt_sc = _format_quick_benchmark_scorecard(fake_q)
        self.assertEqual(txt_sc.count("[PASS]"), 6)
        self.assertNotIn("None", txt_sc)

    def test_p0_4_and_p3_2_web_8vertex_shapley_and_null_origin_csrf_rejection(self) -> None:
        from server import app as app_mod

        def _raw_http(method: str, path_s: str, headers: dict[str, str], body_obj: dict | None = None) -> tuple[int, dict]:
            body_b = json.dumps(body_obj).encode("utf-8") if body_obj is not None else b""
            hdr_lines = [f"{method} {path_s} HTTP/1.1"]
            for hk, hv in headers.items():
                hdr_lines.append(f"{hk}: {hv}")
            if body_obj is not None:
                hdr_lines.append("Content-Type: application/json")
                hdr_lines.append(f"Content-Length: {len(body_b)}")
            hdr_lines.append("Connection: close")
            raw = ("\r\n".join(hdr_lines) + "\r\n\r\n").encode("ascii") + body_b
            sock = _InMemoryHttpSocket(raw)
            app_mod.MiRAGEHandler(sock, ("127.0.0.1", 54321), None)
            hdr_b, json_b = sock.response_bytes().split(b"\r\n\r\n", 1)
            code = int(hdr_b.splitlines()[0].decode("ascii").split()[1])
            return code, json.loads(json_b.decode("utf-8"))

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            db = _build_fixture_db(tmp / "web.sqlite")
            with mock.patch.dict(os.environ, {"MIRAGE_DB": str(db), "MIRAGE_RESULTS": str(tmp / "res"), "MIRAGE_QUIET": "1"}, clear=False):
                os.environ.pop("MIRAGE_ALLOW_NULL_ORIGIN", None)
                # Sandboxed iframe / file:// Origin: null CSRF attack MUST return 403
                st_null, _ = _raw_http(
                    "POST",
                    "/api/options/diff-rewire",
                    {"Host": "127.0.0.1:8080", "Origin": "null"},
                    {"perturbedMirna": "hsa-miR-155-5p"},
                )
                self.assertEqual(st_null, 403)

                # Default Web payload with cellLineA/cellLineB solves all 8 vertices
                st_ok, diff_out = _raw_http(
                    "POST",
                    "/api/options/diff-rewire",
                    {"Host": "127.0.0.1:8080", "Origin": "http://127.0.0.1:8080"},
                    {"perturbedMirna": "hsa-miR-155-5p"},
                )
                self.assertEqual(st_ok, 200, diff_out)
                self.assertEqual(int(diff_out.get("uniqueCubeVerticesSolved", 0)), 8)
                self.assertLessEqual(float(diff_out["maxAbsShapleyAdditivityResidual"]), 1e-12)

    def test_p1_1_through_p1_5_and_p2_biophysics_calibration_and_in_memory_parity(self) -> None:
        from mirage_core import MirageEngine
        from mirage_core.ago2_ip_and_funnel import parse_post_perturbation_ago2_ip
        from mirage_core.atlas_sidecar import get_biophysical_sidecar_atlas
        from mirage_core.biophysics import (
            compute_local_accessibility_multiplier,
            compute_orthogonal_post_binding_efficacy,
            evaluate_two_stage_biophysical_audit,
            exact_adjacent_pair_cooccupancy_from_marginals,
        )
        from mirage_core.presets import build_ablation_solve_plan
        from server import analysis as A

        atlas = get_biophysical_sidecar_atlas()
        self.assertGreaterEqual(len(atlas.gene_utr_sequences), 79)
        self.assertGreaterEqual(len(atlas.site_turner_ddg_open), 900)

        # P1-1: Canonical S3 restores physical UTR distance decay while preserving K_D orthogonality
        e_300 = compute_orthogonal_post_binding_efficacy(-0.45, "8mer", predicted_ln_kd=-4.5, utr_length_nt=300.0)
        e_6000 = compute_orthogonal_post_binding_efficacy(-0.45, "8mer", predicted_ln_kd=-4.5, utr_length_nt=6000.0)
        self.assertGreater(e_300, e_6000)

        # P1-2: Zero heuristic U-shaped parabola on unstructured sequence in canonical Turner/McCaskill L8
        poly_a = "A" * 300
        m_50 = compute_local_accessibility_multiplier(50, utr_length_nt=300, mode="ribosome_and_structure_shielded", local_utr_seq=poly_a, mre_rel_start=50, mre_rel_end=58)
        m_150 = compute_local_accessibility_multiplier(150, utr_length_nt=300, mode="ribosome_and_structure_shielded", local_utr_seq=poly_a, mre_rel_start=150, mre_rel_end=158)
        m_280 = compute_local_accessibility_multiplier(280, utr_length_nt=300, mode="ribosome_and_structure_shielded", local_utr_seq=poly_a, mre_rel_start=280, mre_rel_end=288)
        self.assertEqual(m_50, 1.0)
        self.assertEqual(m_150, 1.0)
        self.assertEqual(m_280, 1.0)

        # P1-3: Unified 7-nt steric clash across transfer matrix & two-stage audit
        self.assertEqual(exact_adjacent_pair_cooccupancy_from_marginals(0.7, 0.6, 7), 0.0)
        self.assertGreater(exact_adjacent_pair_cooccupancy_from_marginals(0.7, 0.6, 8), 0.42)
        s1_aud = evaluate_two_stage_biophysical_audit(contrast_records=[], gene_occupancy_rows=[])["stage1OccupancyAudit"]
        self.assertTrue(s1_aud["hardCoreClashExclusionVerifiedGap7nt"])
        self.assertEqual(float(s1_aud["coOccupancyProbabilityGap7nt"]), 0.0)

        # P2-5: Non-aliased historical solve groups
        plan = build_ablation_solve_plan()
        tags = {str(g["solveTag"]) for g in plan}
        self.assertIn("ssot_legacy_v1_25_0_calibrated", tags)
        self.assertIn("ssot_legacy_v1_24_1_calibrated", tags)
        self.assertIn("ssot_legacy_v1_24_0_calibrated", tags)
        self.assertIn("ssot_legacy_v1_23_5_calibrated", tags)
        self.assertIn("ssot_legacy_v1_23_calibrated", tags)

        # P1-5 & P2-2: Zero-parameter Turner P_open exposure de-biasing & zero-tempdir 0-ULP parity
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            db = _build_fixture_db(tmp / "p12.sqlite")
            with contextlib.closing(sqlite3.connect(db)) as conn:
                exp_tot = parse_post_perturbation_ago2_ip(
                    conn,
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
                self.assertEqual(exp_tot["provenance"]["exposureAssayType"], "total_small_rna")
                self.assertLess(float(exp_tot["composition_by_mirna"]["hsa-miR-1-3p"]), 0.50)
                self.assertGreater(float(exp_tot["composition_by_mirna"]["hsa-miR-124-3p.1"]), 0.12)

            mem_eng = MirageEngine(db)
            self.assertIsNone(mem_eng._tmp_obj)
            res_mem = mem_eng.predict_perturbation(
                mirna_profile={"hsa-let-7a-5p": 12000.0, "hsa-miR-155-5p": 150.0},
                baseline_rna={"SOCS1": 120.0, "HMGA2": 140.0, "AGO2": 95.0, "GAPDH": 999645.0},
                mirna="hsa-miR-155-5p",
                effect="mimic_35pct",
                extra_options={"_returnInMemoryRows": True},
            )
            self.assertIsNone(mem_eng._tmp_obj)

            with MirageEngine(db, results_root=tmp / "disk_res") as disk_eng:
                res_disk = disk_eng.predict_perturbation(
                    mirna_profile={"hsa-let-7a-5p": 12000.0, "hsa-miR-155-5p": 150.0},
                    baseline_rna={"SOCS1": 120.0, "HMGA2": 140.0, "AGO2": 95.0, "GAPDH": 999645.0},
                    mirna="hsa-miR-155-5p",
                    effect="mimic_35pct",
                    extra_options={"_returnInMemoryRows": True},
                )
            m_map = {r["Gene_Symbol"]: float(r["calibrated_log2_fold_change"]) for r in res_mem["inMemoryDataBRows"]}
            d_map = {r["Gene_Symbol"]: float(r["calibrated_log2_fold_change"]) for r in res_disk["inMemoryDataBRows"]}
            self.assertEqual(m_map, d_map)


if __name__ == "__main__":
    unittest.main()
