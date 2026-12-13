"""Comprehensive adversarial regression suite for MiRAGE v1.25.2 (`P0`–`P3` 20-Item Third-Party Audit Remediation)."""
from __future__ import annotations

import contextlib
import io
import json
from pathlib import Path
import sqlite3
import struct
import sys
import tarfile
import tempfile
import time
import unittest
import zlib

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))


def _build_v1252_fixture_db(db_path: Path) -> Path:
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


class TestV1252Comprehensive(unittest.TestCase):
    """Adversarial regression gates (`P3-4(a)`–`(e)`) and `P0`–`P3` architectural checks for MiRAGE `v1.25.2`."""

    def test_gate_a_pegrna_zero_7mer_collisions_plus1g_pol3_tttt_and_pam_hierarchy(self) -> None:
        from mirage_core.atlas_sidecar import get_biophysical_sidecar_atlas
        from mirage_core.protocol_card import design_orthogonal_arm4_rescue_system

        atlas = get_biophysical_sidecar_atlas()
        self.assertGreaterEqual(len(atlas.gene_utr_sequences), 79)

        real_db = REPO_ROOT.parent / "data" / "reference.sqlite"
        if not real_db.is_file():
            real_db = REPO_ROOT / "data" / "reference.sqlite"

        if real_db.is_file():
            with contextlib.closing(sqlite3.connect(f"file:{real_db}?mode=ro", uri=True)) as conn:
                all_seeds = {
                    str(r[0])[1:8].upper().replace("U", "T")
                    for r in conn.execute("SELECT sequence FROM mirna_catalog WHERE LENGTH(sequence) >= 8").fetchall()
                }
                g_seqs = {
                    str(r[0]): str(r[1])
                    for r in conn.execute("SELECT canonical_name, sequence FROM mirna_catalog WHERE LENGTH(sequence) >= 18").fetchall()
                }
                checked = 0
                for g_sym, u_seq in sorted(atlas.gene_utr_sequences.items()):
                    row = conn.execute(
                        "SELECT canonical_name, utr_start, utr_end, site_type FROM target_guide_binding_site "
                        "WHERE gene_symbol = ? AND utr_start >= 1 AND utr_end <= ? ORDER BY utr_start ASC LIMIT 1",
                        (g_sym, len(u_seq)),
                    ).fetchone()
                    if row is None or str(row[0]) not in g_seqs:
                        continue
                    us, ue, st = int(row[1]), int(row[2]), str(row[3])
                    w_lo = max(0, us - 1 - 45)
                    w_hi = min(len(u_seq), ue + 45)
                    orth = design_orthogonal_arm4_rescue_system(
                        st,
                        g_seqs[str(row[0])],
                        endogenous_human_seeds=all_seeds,
                        flanking_utr_sequence=u_seq[w_lo:w_hi],
                    )
                    ed = orth["endogenousEditingConstructs"]
                    u6_sp = str(ed["u6ReadySpacer5to3"])
                    ext_3p = str(ed.get("pegRna3PrimeExtension5to3") or "")
                    self.assertFalse(ed["inSituMirnome7merCollision"], f"7mer collision on {g_sym}")
                    self.assertTrue(ed["u6Plus1GVerified"], f"Missing +1 G on {g_sym}")
                    self.assertTrue(u6_sp.startswith("G"), f"U6 spacer lacks +1 G on {g_sym}: {u6_sp}")
                    self.assertEqual(("TTTT" not in u6_sp and "TTTT" not in ext_3p), bool(ed["u6Pol3TtttFree"]))
                    checked += 1
                self.assertGreaterEqual(checked, 75)

        # Zero-GC (`0% GC` -> `AU/UA`-only seed) escape & SpCas9_NGG primary preference over SpRY
        orth_0gc = design_orthogonal_arm4_rescue_system(
            "8mer",
            "AUAAUAAUAGGGGUAAUAAUAA",
            endogenous_human_seeds={"UAAUAAU", "AAUAAUA"},
            flanking_utr_sequence=("C" * 30) + "ATTATTAA" + "CCAGG" + ("C" * 30),
        )
        ed_0gc = orth_0gc["endogenousEditingConstructs"]
        self.assertFalse(ed_0gc["inSituMirnome7merCollision"])
        self.assertEqual(ed_0gc["pamClass"], "SpCas9_NGG")
        self.assertTrue(str(ed_0gc["u6ReadySpacer5to3"]).startswith("G"))

    def test_gate_b_eta_hijack_scale_invariance_and_dual_headroom_columns(self) -> None:
        from mirage_core.biophysics import (
            CALIBRATED_INDIRECT_GAIN,
            calibrate_gene_channels,
            compute_fractional_derepression_eta,
        )

        for raw_disp, surv_a in ((0.08, 0.88), (0.22, 0.74), (0.45, 0.55)):
            _y, hr_cal_ret, chs = calibrate_gene_channels(
                raw_disp,
                is_direct_target=False,
                baseline_occupancy=1.0 - surv_a,
                baseline_survival_a=surv_a,
                correction_r_fallback=1.0 / surv_a,
                calibration_mode="nested_cv_calibrated",
                perturbed_mirna_log2fc=0.0,
                endogenous_displacement_log2fc=raw_disp,
                sibling_family_log2fc=0.0,
                other_mirnas_log2fc=raw_disp,
                nonlinear_interaction_log2fc=0.0,
                tf_cascade_log2fc=0.0,
            )
            hr_raw = float(chs["baseline_repression_headroom_raw_log2fc"])
            hr_cal = float(chs["calibrated_repression_headroom_log2fc"])
            self.assertAlmostEqual(hr_cal, hr_cal_ret, places=12)
            ev_cal = float(chs["calibrated_other_mirnas_log2fc"])
            self.assertAlmostEqual(hr_cal, CALIBRATED_INDIRECT_GAIN * hr_raw, places=12)
            eta_cal = compute_fractional_derepression_eta(
                competition_derepression_log2fc=ev_cal,
                baseline_repression_headroom_log2fc=hr_cal,
                regularization_knee_log2fc=0.15 * CALIBRATED_INDIRECT_GAIN,
            )
            eta_raw = compute_fractional_derepression_eta(
                competition_derepression_log2fc=raw_disp,
                baseline_repression_headroom_log2fc=hr_raw,
                regularization_knee_log2fc=0.15,
            )
            self.assertLess(abs(eta_cal - eta_raw), 1e-12)

    def test_gate_c_default_preset_unification_and_s3_boundary_distance(self) -> None:
        from mirage_core import MODEL_VERSION
        from mirage_core.biophysics import compute_orthogonal_post_binding_efficacy
        from mirage_core.presets import DEFAULT_CANONICAL_PRESET_ID, build_ablation_solve_plan
        from server import analysis as A

        self.assertEqual(MODEL_VERSION, "1.25.4")
        self.assertEqual(DEFAULT_CANONICAL_PRESET_ID, "paper_benchmark_v1_25_4")
        tags = {str(g["solveTag"]) for g in build_ablation_solve_plan()}
        self.assertIn("ssot_legacy_v1_25_2_calibrated", tags)
        self.assertIn("ssot_legacy_v1_25_1_calibrated", tags)

        # Boundary-proximal sites on long 3'UTRs retain substantially higher efficacy than deep-interior sites
        e_stop_prox = compute_orthogonal_post_binding_efficacy(
            -0.50, "8mer", predicted_ln_kd=-5.2, utr_length_nt=4500.0, utr_start_1based=25, utr_end_1based=32
        )
        e_polya_prox = compute_orthogonal_post_binding_efficacy(
            -0.50, "8mer", predicted_ln_kd=-5.2, utr_length_nt=4500.0, utr_start_1based=4465, utr_end_1based=4472
        )
        e_deep_mid = compute_orthogonal_post_binding_efficacy(
            -0.50, "8mer", predicted_ln_kd=-5.2, utr_length_nt=4500.0, utr_start_1based=2200, utr_end_1based=2207
        )
        self.assertGreater(e_stop_prox, e_deep_mid + 0.05)
        self.assertGreater(e_polya_prox, e_deep_mid + 0.05)

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            db = _build_v1252_fixture_db(tmp / "def.sqlite")
            res = A.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "fileText": "miRNA,count\nhsa-let-7a-5p,9000\nhsa-miR-155-5p,200\n",
                    "dataUseAcknowledged": True,
                },
                tmp / "res",
            )
            self.assertEqual(res["summary"]["presetProfile"], DEFAULT_CANONICAL_PRESET_ID)
            self.assertEqual(res["summary"]["matchingMode"], "continuous_langmuir")

    def test_gate_d_and_e_latency_csr_v2_sparse_tf_streaming_bigwig_and_exposure_provenance(self) -> None:
        from mirage_core.bigwig_pure import BPT_MAGIC, BIGWIG_MAGIC_LE, CIR_MAGIC, TarTrackSlice
        from mirage_core.equilibrium import _SparseCsrTfMatrix
        from mirage_core.sc_rewiring import compare_cell_states
        from mirage_core.site_store_csr import CSR_STORE_FORMAT_VERSION, save_and_mmap_csr_site_bundle
        from server import analysis as A

        self.assertEqual(CSR_STORE_FORMAT_VERSION, 2)

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            db = _build_v1252_fixture_db(tmp / "gate_de.sqlite")
            with contextlib.closing(sqlite3.connect(db)) as conn:
                db_h = A.compute_reference_db_content_hash(db)
                raw_b = A._load_db_binding_site_bundle_uncached(conn, db_h)
                if A.HAS_NUMPY:
                    csr_b = save_and_mmap_csr_site_bundle(db_h, dict(raw_b["by_family"]), dict(raw_b["by_guide"]))
                    self.assertIsNotNone(csr_b)
                    assert csr_b is not None
                    self.assertEqual(csr_b["storageBackend"], "csr_mmap_v1")
                    self.assertNotIn("pair_lookup", dir(csr_b["by_guide"]._b))
                    self.assertEqual(len(csr_b["by_guide_gene"][("hsa-miR-155-5p", "SOCS1")]), 1)

                from scripts.init_db import add_expression_profile

                for idx_t, extra_tis in enumerate(("brain", "kidney", "lung", "heart", "colon", "stomach", "pancreas", "spleen"), start=1):
                    add_expression_profile(
                        conn,
                        extra_tis,
                        "normal",
                        "synth",
                        {"MYC": 40.0 + idx_t * 5.0, "STAT3": 30.0 + idx_t * 3.0, "SOCS1": 25.0 + idx_t * 2.0, "HMGA2": 50.0 + idx_t * 4.0},
                    )
                conn.commit()
                tf_m = A.get_tf_coregulation_model(db, conn=conn)
                self.assertIsNotNone(tf_m)
                assert tf_m is not None
                if A.HAS_NUMPY:
                    self.assertIsInstance(tf_m["weights"], _SparseCsrTfMatrix)
                else:
                    self.assertIsInstance(tf_m["weights"], list)

            s1 = A.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "fileText": "miRNA,count\nhsa-let-7a-5p,9000\nhsa-miR-155-5p,200\n",
                    "dataUseAcknowledged": True,
                },
                tmp / "res",
            )
            A._COUPLED_SNAP_A_MEM_CACHE.clear()
            t0 = time.perf_counter()
            s2 = A.run_option_mirna_perturbation(
                db,
                {
                    "jobId": s1["jobId"],
                    "mirna": "hsa-miR-155-5p",
                    "effect": "mimic_35pct",
                    "evaluateDoseStability": False,
                    "postPerturbationLoadingMeasured": True,
                    "postPerturbationAgo2Ip": {
                        "sampleId": "GSE196460_SYNTH",
                        "replicateCount": 2,
                        "denominatorScope": "all_sequenced_ago2_guides",
                        "exposureAssayType": "total_small_rna",
                        "guideCounts": {"hsa-miR-155-5p": 8100.0, "hsa-let-7a-5p": 1900.0},
                    },
                },
                tmp / "res",
            )
            self.assertLess(time.perf_counter() - t0, 3.0)
            self.assertTrue(s2["postPerturbationLoadingMeasured"])
            prov = s2["postPerturbationAgo2IpProvenance"]
            self.assertEqual(prov["exposureIdentifiabilityTier"], "indirect_total_small_rna_vesicle_confounded")
            iv = prov["unloadedDuplexConfoundingInterval"]
            lo_sh, hi_sh = iv["effectiveLoadedAgo2ShareInterval"]
            self.assertLessEqual(float(lo_sh), float(prov["observedPerturbedLoadedShare"]))
            self.assertLessEqual(float(prov["observedPerturbedLoadedShare"]), float(hi_sh))

            t1 = time.perf_counter()
            sh = compare_cell_states(
                db,
                state_a_name="A",
                state_b_name="B",
                rna_state_a={"SOCS1": 120.0, "HMGA2": 140.0, "AGO2": 95.0, "GAPDH": 999645.0},
                rna_state_b={"SOCS1": 90.0, "HMGA2": 280.0, "AGO2": 45.0, "GAPDH": 999585.0},
                mirna_state_a={"hsa-let-7a-5p": 9000.0, "hsa-miR-155-5p": 200.0},
                mirna_state_b={"hsa-let-7a-5p": 1800.0, "hsa-miR-155-5p": 1200.0},
                perturbed_mirna="hsa-miR-155-5p",
            )
            self.assertLess(time.perf_counter() - t1, 5.0)
            self.assertLessEqual(float(sh["maxAbsShapleyAdditivityResidual"]), 1e-12)

            # Verify zero-extraction TarTrackSlice + PureBigWigReader.iter_intervals
            bw_buf = io.BytesIO()
            chrom_tree_off = 64
            key_sz = 8
            bpt = struct.pack("<IIIIQQ", BPT_MAGIC, 1, key_sz, 8, 1, 0) + struct.pack("<BBH", 1, 0, 1) + b"chr1\x00\x00\x00\x00" + struct.pack("<II", 0, 1000)
            full_data_off = chrom_tree_off + len(bpt)
            raw_sec = struct.pack("<IIIIIBBH", 0, 10, 50, 0, 0, 1, 0, 2) + struct.pack("<IIf", 10, 20, 3.5) + struct.pack("<IIf", 30, 50, 7.0)
            comp_sec = zlib.compress(raw_sec)
            data_block = struct.pack("<Q", 2) + comp_sec
            full_idx_off = full_data_off + len(data_block)
            rtree = (
                struct.pack("<IIQIIIIQII", CIR_MAGIC, 1, 1, 0, 10, 0, 50, full_idx_off + 48, 1, 0)
                + struct.pack("<BBH", 1, 0, 1)
                + struct.pack("<IIIIQQ", 0, 10, 0, 50, full_data_off + 8, len(comp_sec))
            )
            hdr = struct.pack("<IHHQQQHHQQIQ", BIGWIG_MAGIC_LE, 4, 0, chrom_tree_off, full_data_off, full_idx_off, 3, 3, 0, 0, len(raw_sec) + 16, 0)
            bw_buf.write(hdr + bpt + data_block + rtree)
            bw_bytes = bw_buf.getvalue()

            tar_p = tmp / "test_raw.tar"
            with tarfile.open(tar_p, "w") as tf:
                ti = tarfile.TarInfo(name="GSM123456_sample.pos.bw")
                ti.size = len(bw_bytes)
                tf.addfile(ti, io.BytesIO(bw_bytes))
            with tarfile.open(tar_p, "r") as tf:
                m0 = tf.getmembers()[0]
                sl = TarTrackSlice(tar_p, int(m0.offset_data), int(m0.size), m0.name)
            with sl.open_reader() as rdr:
                self.assertEqual(rdr.chroms(), {"chr1": 1000})
                self.assertEqual(list(rdr.iter_intervals("chr1") or ()), [(10, 20, 3.5), (30, 50, 7.0)])


if __name__ == "__main__":
    unittest.main()
