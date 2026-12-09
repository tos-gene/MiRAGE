"""Comprehensive regression, biophysical, statistical, performance, and clean-architecture test suite for MiRAGE v1.24.1.

Covers all 22 strict peer-review items (`R-01` through `R-22`):
  - Tier 1 (`R-01`..`R-06`): Step-2 config inheritance & hash symmetry, physical `L8` 3'UTR accessibility,
    external canonical table unification, SSOT `build_ablation_solve_plan`, real small-RNA / AGO2-IP artifact
    exclusion & paralog splitting, and `inputType='aqseq'` (`5nt_linear`).
  - Tier 2 (`R-07`..`R-10`): Non-overlapping unified `S1+CDS` sink & LOO-CV gains, two-layer derepression
    (`fractional_derepression_eta` & `competition_hijack_z_score`), 261-TF / 1,688-edge signed TF regulon +
    chronic regime banner, and `paper_benchmark_v1_24_1_lineage_stoich` (`L9`).
  - Tier 3 (`R-11`..`R-16`): Zero-tuple CSR slice arrays, State-A -> State-B warm-start & vectorized `m=1,2,3`
    Newton/linear-DP parity vs pure-Python fallback, zero-tempdir `compare_cell_states(tissue_a, tissue_b)`,
    strict `server/ -> mirage_core/` one-way DAG (`0` `_ServerAnalysisLazyProxy`, `server/analysis.py < 3000` lines),
    and `spawn`-safe multiprocessing workers.
  - Tier 4 & 5 (`R-17`..`R-22`): `pyproject.toml == MODEL_VERSION == '1.24.1'`, wheel build with top-level `server`
    compatibility alias shim & dynamic `_resources`, zero AST duplicate dict keys repo-wide,
    `GSE197483_HEK293T_mock` metadata fix, zero SQLite `ResourceWarning`s, and `mirage design-ext03` bench kit.
"""
from __future__ import annotations

import ast
import contextlib
from contextlib import redirect_stdout
import io
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import tomllib
import unittest
from unittest import mock
import warnings
import zipfile

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from mirage_core import (  # noqa: E402
    ANALYSIS_STATE_SCHEMA_VERSION,
    CODE_PROVENANCE_VERSION,
    MODEL_VERSION,
    MirageEngine,
)
from mirage_core.ago2_ip_and_funnel import _parse_ago2_ip_table_preserving_denominator  # noqa: E402
from mirage_core.atlas_sidecar import (  # noqa: E402
    CURATED_HUMAN_MRNA_HALFLIFE_HOURS,
    SIDECAR_FILENAME,
    compute_nonconserved_seed_sponge_params,
    default_sidecar_npz_path,
    get_biophysical_sidecar_atlas,
)
from mirage_core.biophysics import (  # noqa: E402
    CALIBRATED_DEGRADATION_GAIN,
    CALIBRATED_INDIRECT_GAIN,
    compute_cds_decoy_demand_params,
    compute_fractional_derepression_eta,
    compute_local_accessibility_multiplier,
)
from mirage_core.cli import main as cli_main  # noqa: E402
from mirage_core.ext03_trial import build_ext03_wetlab_execution_kit  # noqa: E402
from mirage_core.mirna_token_resolver import (  # noqa: E402
    is_sequencing_qc_artifact_token,
    resolve_human_mirna_token,
)
from mirage_core.pipeline import estimate_effects, solve_equilibrium  # noqa: E402
from mirage_core.presets import (  # noqa: E402
    ABLATION_LADDER_V1_24,
    CALIBRATION_COEFFICIENT_PROVENANCE,
    DEFAULT_CANONICAL_PRESET_ID,
    V1_24_1_CANONICAL_PRESET,
    V1_24_1_LINEAGE_STOICH_PRESET,
    build_ablation_solve_plan,
    resolve_preset_options,
)
from mirage_core.sc_rewiring import compare_cell_states  # noqa: E402
from scripts.init_db import (  # noqa: E402
    add_binding_site,
    add_expression_profile,
    add_family,
    add_guide_binding_site,
    add_mirna,
    add_prediction,
    apply_schema,
    seed_tissues,
)
from server import analysis as analysis_mod  # noqa: E402


def _build_v1241_fixture_db(db_path: Path) -> Path:
    with contextlib.closing(sqlite3.connect(db_path)) as conn:
        apply_schema(conn)
        seed_tissues(conn)
        add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["hsa-let-7a", "let-7a-5p", "let-7a"])
        add_mirna(conn, "hsa-let-7c-5p", "UGAGGUAGUAGGUUGUAUGGUU", ["hsa-let-7c", "let-7c-5p", "let-7c"])
        add_mirna(conn, "hsa-miR-155-5p", "UUAAUGCUAAUCGUGAUAGGGGU", ["hsa-miR-155", "miR-155-5p"])
        add_mirna(conn, "hsa-miR-155-3p", "CUCCUACAUAUUAGCAUUAACA", ["hsa-miR-155*", "miR-155-3p"])
        add_mirna(conn, "hsa-miR-1-3p", "UGGAAUGUAAAGAAGUAUGUAU", ["hsa-miR-1", "miR-1-3p"])
        add_mirna(conn, "hsa-miR-21-5p", "UAGCUUAUCAGACUGAUGUUGA", ["hsa-miR-21", "miR-21-5p"])

        add_family(conn, "hsa-let-7a-5p", "let-7-5p/98-5p")
        add_family(conn, "hsa-let-7c-5p", "let-7-5p/98-5p")
        add_family(conn, "hsa-miR-155-5p", "miR-155-5p")
        add_family(conn, "hsa-miR-1-3p", "miR-1-3p/206")
        add_family(conn, "hsa-miR-21-5p", "miR-21-5p/590-5p")

        # SOCS1: cooperative pair of miR-155 sites at gap 16 nt (utr_start >= 15)
        add_prediction(conn, "miR-155-5p", "SOCS1", -0.62, 99, 2, "ENST_SOCS1.1", "8mer", "120-127;144-151", 1.0)
        add_binding_site(conn, "miR-155-5p", "SOCS1", "ENST_SOCS1.1", 120, 127, "8mer", -0.35, -0.35, 1.0, -5.8)
        add_guide_binding_site(conn, "hsa-miR-155-5p", "miR-155-5p", "SOCS1", "ENST_SOCS1.1", 120, 127, "8mer", -0.35, -0.35, 1.0, -5.8)
        add_binding_site(conn, "miR-155-5p", "SOCS1", "ENST_SOCS1.1", 144, 151, "7mer-m8", -0.27, -0.27, 1.0, -4.6)
        add_guide_binding_site(conn, "hsa-miR-155-5p", "miR-155-5p", "SOCS1", "ENST_SOCS1.1", 144, 151, "7mer-m8", -0.27, -0.27, 1.0, -4.6)

        # CEBPB: direct TF target of miR-155 in a central region of a 2,600-nt 3'UTR (tests L8 accessibility on utr_start >= 15)
        add_prediction(conn, "miR-155-5p", "CEBPB", -0.44, 98, 1, "ENST_CEBPB.1", "8mer", "1300-1307", 1.0)
        add_binding_site(conn, "miR-155-5p", "CEBPB", "ENST_CEBPB.1", 1300, 1307, "8mer", -0.10, -0.10, 1.0, -5.2)
        add_guide_binding_site(conn, "hsa-miR-155-5p", "miR-155-5p", "CEBPB", "ENST_CEBPB.1", 1300, 1307, "8mer", -0.10, -0.10, 1.0, -5.2)

        # HMGA2: high-affinity non-target (let-7 3-site cluster -> tests m=3 cooperative batching & fractional derepression eta)
        add_prediction(conn, "let-7-5p/98-5p", "HMGA2", -1.15, 99, 3, "ENST_HMGA2.1", "8mer", "90-97;112-119;135-142", 1.0)
        for st_h, en_h, lkd_h in ((90, 97, -6.4), (112, 119, -5.9), (135, 142, -5.6)):
            add_binding_site(conn, "let-7-5p/98-5p", "HMGA2", "ENST_HMGA2.1", st_h, en_h, "8mer", -0.42, -0.42, 1.0, lkd_h)
            add_guide_binding_site(conn, "hsa-let-7a-5p", "let-7-5p/98-5p", "HMGA2", "ENST_HMGA2.1", st_h, en_h, "8mer", -0.42, -0.42, 1.0, lkd_h)
            add_guide_binding_site(conn, "hsa-let-7c-5p", "let-7-5p/98-5p", "HMGA2", "ENST_HMGA2.1", st_h, en_h, "8mer", -0.42, -0.42, 1.0, lkd_h)

        # PDCD4: miR-21 target
        add_prediction(conn, "miR-21-5p/590-5p", "PDCD4", -0.48, 98, 1, "ENST_PDCD4.1", "8mer", "240-247", 1.0)
        add_binding_site(conn, "miR-21-5p/590-5p", "PDCD4", "ENST_PDCD4.1", 240, 247, "8mer", -0.48, -0.48, 1.0, -5.5)
        add_guide_binding_site(conn, "hsa-miR-21-5p", "miR-21-5p/590-5p", "PDCD4", "ENST_PDCD4.1", 240, 247, "8mer", -0.48, -0.48, 1.0, -5.5)

        base_expr = {
            "SOCS1": 180.0,
            "CEBPB": 220.0,
            "HMGA2": 140.0,
            "PDCD4": 200.0,
            "IL6": 80.0,
            "AGO2": 95.0,
            "TNRC6A": 60.0,
            "GAPDH": 999025.0,
        }
        add_expression_profile(conn, "liver", "normal", "fixture_v1241", base_expr)
        add_expression_profile(conn, "endometrium", "cancer", "fixture_v1241", base_expr)
        add_expression_profile(conn, "kidney", "normal", "fixture_v1241", base_expr)
        conn.commit()
    return db_path


class TestMirageV1241All22Items(unittest.TestCase):
    """End-to-end verification of all 22 v1.24.0 strict-review remediations in MiRAGE v1.24.1."""

    def test_tier1_r01_to_r06_inheritance_accessibility_ssot_parsers_and_aqseq(self) -> None:
        with warnings.catch_warnings():
            warnings.simplefilter("error", ResourceWarning)
            with tempfile.TemporaryDirectory() as td:
                rp = Path(td)
                db = _build_v1241_fixture_db(rp / "ref.sqlite")

                # R-01: Step-1 -> Step-2 config inheritance & exact hash symmetry (zero false needsRecomputeA!)
                with MirageEngine(db, results_root=rp / "res_r01") as eng:
                    b_res = eng.fit_baseline(
                        mirna_counts={"hsa-let-7a-5p": 6000.0, "hsa-miR-21-5p": 4000.0, "hsa-miR-155-5p": 150.0},
                        tissue="endometrium",
                        condition="cancer",
                        preset="paper_benchmark_v1_24_1_lineage_stoich",
                        extra_options={"localAccessibilityMode": "ribosome_and_utr_position"},
                    )
                    state = analysis_mod.load_analysis_state(rp / "res_r01", b_res["jobId"])
                    self.assertEqual(state["stoichiometryMode"], "lineage_and_ago_mrna_calibrated")
                    self.assertEqual(state["localAccessibilityMode"], "ribosome_and_utr_position")
                    p_res = eng.predict_perturbation(
                        job_id=b_res["jobId"],
                        mirna="hsa-miR-155-5p",
                        effect="mimic_35pct",
                        extra_options={"pointPredictionOnly": True, "_skipDiskCsv": True, "_returnInMemoryRows": True},
                    )
                    self.assertEqual(p_res["effectiveModelConfigHash"], b_res["effectiveModelConfigHash"])
                    self.assertFalse(p_res.get("recomputedDataA", False))

                    # R-02: L8 physical accessibility produces a genuine non-zero shift on utr_start >= 15 sites
                    p_off = eng.predict_perturbation(
                        mirna_profile={"hsa-let-7a-5p": 6000.0, "hsa-miR-21-5p": 4000.0, "hsa-miR-155-5p": 150.0},
                        mirna="hsa-miR-155-5p",
                        effect="mimic_35pct",
                        tissue="endometrium",
                        condition="cancer",
                        extra_options={"localAccessibilityMode": "off", "pointPredictionOnly": True, "_returnInMemoryRows": True},
                    )
                    p_l8 = eng.predict_perturbation(
                        mirna_profile={"hsa-let-7a-5p": 6000.0, "hsa-miR-21-5p": 4000.0, "hsa-miR-155-5p": 150.0},
                        mirna="hsa-miR-155-5p",
                        effect="mimic_35pct",
                        tissue="endometrium",
                        condition="cancer",
                        extra_options={"localAccessibilityMode": "ribosome_and_utr_position", "pointPredictionOnly": True, "_returnInMemoryRows": True},
                    )
                    lfc_off = {r["Gene_Symbol"]: r["calibrated_log2_fold_change"] for r in p_off["inMemoryDataBRows"]}
                    lfc_l8 = {r["Gene_Symbol"]: r["calibrated_log2_fold_change"] for r in p_l8["inMemoryDataBRows"]}
                    self.assertNotEqual(lfc_off["CEBPB"], lfc_l8["CEBPB"])

                # R-02 direct biophysical curve checks (80S shadow + central long-UTR attenuation)
                m_shadow = compute_local_accessibility_multiplier(5, utr_length_nt=1800, mode="ribosome_and_utr_position")
                m_edge = compute_local_accessibility_multiplier(60, utr_length_nt=2800, mode="ribosome_and_utr_position")
                m_mid = compute_local_accessibility_multiplier(1400, utr_length_nt=2800, mode="ribosome_and_utr_position")
                self.assertLess(m_shadow, 0.25)
                self.assertLess(m_mid, m_edge)

                # R-03 & R-04: SSOT ablation solve plan & external canonical study table headers
                plan_ssot = build_ablation_solve_plan()
                self.assertGreaterEqual(len(plan_ssot), 7)
                all_plan_targets = {t for grp in plan_ssot for t in (*grp["rawTargets"], *grp["calTargets"])}
                for req_t in ("L3_Hamiltonian_Base_Raw", "continuous_langmuir_v1_24_1", "L8_Plus_Ribosome_Shielding_Probe", "L9_Plus_Lineage_Stoichiometry_Probe"):
                    self.assertIn(req_t, all_plan_targets)
                import inspect
                from scripts import replay_external_hela as ext_mod
                self.assertIn("Full model (Canonical)", inspect.getsource(ext_mod.render_study_table))

                # R-05: Real small-RNA / AGO2-IP artifact exclusion, slash-paralog split, and arm-less mature resolution
                self.assertTrue(is_sequencing_qc_artifact_token("18nt_marker"))
                self.assertTrue(is_sequencing_qc_artifact_token("3p_adapter_dimer"))
                self.assertFalse(is_sequencing_qc_artifact_token("let-7a/let-7c"))
                ago_tsv = (
                    "miRNA\tHeLa_rep1\tHEK293_rep1\n"
                    "18nt_marker\t5000000\t4000000\n"
                    "adapter_spike_in\t1500000\t1000000\n"
                    "let-7a/let-7c\t2000\t1000\n"
                    "miR-155\t400\t50\n"
                    "miR-155*\t20\t5\n"
                    "miR-1\t100\t20\n"
                )
                with contextlib.closing(sqlite3.connect(f"file:{db}?mode=ro", uri=True)) as conn_ro:
                    conn_ro.row_factory = sqlite3.Row
                    alias_map = analysis_mod.read_alias_map(conn_ro)
                    cans_7, ok_7 = resolve_human_mirna_token("let-7a/let-7c", alias_map, conn=conn_ro)
                    self.assertTrue(ok_7)
                    self.assertEqual(set(cans_7), {"hsa-let-7a-5p", "hsa-let-7c-5p"})
                    rows_ip, _ip_warns = analysis_mod.parse_mirna_table(ago_tsv, alias_map, value_column="HeLa_rep1")
                    w_ip: dict[str, float] = {}
                    for r_i in rows_ip:
                        w_ip[r_i.canonical_name] = w_ip.get(r_i.canonical_name, 0.0) + float(r_i.value)
                    self.assertAlmostEqual(w_ip["hsa-let-7a-5p"], 1000.0, places=6)
                    self.assertAlmostEqual(w_ip["hsa-let-7c-5p"], 1000.0, places=6)
                    self.assertAlmostEqual(w_ip["hsa-miR-155-5p"], 400.0, places=6)
                    self.assertAlmostEqual(w_ip["hsa-miR-155-3p"], 20.0, places=6)
                    self.assertAlmostEqual(w_ip["hsa-miR-1-3p"], 100.0, places=6)
                    ip_denom = _parse_ago2_ip_table_preserving_denominator(
                        conn_ro,
                        raw_csv=ago_tsv,
                        sample_column="HeLa_rep1",
                    )
                    self.assertAlmostEqual(float(ip_denom["qcExcludedArtifactReads"]), 6_500_000.0, places=4)
                    self.assertAlmostEqual(float(ip_denom["unannotatedReads"]), 0.0, places=6)

                # R-06: inputType='aqseq' forces ago2LoadingMode='5nt_linear' over preset 'calibrated'
                with solve_equilibrium(
                    db,
                    {"hsa-let-7a-5p": 5000.0, "hsa-miR-155-5p": 250.0},
                    input_type="aqseq",
                    tissue="endometrium",
                    condition="cancer",
                ) as ws_aq:
                    self.assertEqual(ws_aq.baseline_result["inputType"], "aqseq")
                    self.assertEqual(ws_aq.baseline_result["effectiveModelConfig"]["ago2LoadingMode"], "5nt_linear")

    def test_tier2_r07_to_r10_unified_sink_derepression_eta_expanded_tf_and_lineage_stoich(self) -> None:
        # R-07: Unified S1+CDS sink avoids double-counting & uses LOO-CV recalibrated gains
        self.assertAlmostEqual(CALIBRATED_DEGRADATION_GAIN, 1.84, places=4)
        self.assertAlmostEqual(CALIBRATED_INDIRECT_GAIN, 2.25, places=4)
        seq_let7 = "UGAGGUAGUAGGUUGUAUAGUU"
        cds_alone_m, cds_ka = compute_cds_decoy_demand_params(seq_let7, 0.12, 1.0, 2.5, 0.30, modeled_expressed_genes=5000, nonconserved_sponge_fraction=0.0)
        cds_co_m, _ = compute_cds_decoy_demand_params(seq_let7, 0.12, 1.0, 2.5, 0.30, modeled_expressed_genes=5000, nonconserved_sponge_fraction=0.25)
        sp_alone_m, sp_ka = compute_nonconserved_seed_sponge_params(seq_let7, 0.12, 1.0, 2.5, 0.25, modeled_expressed_genes=5000, cds_decoy_effective_demand=0.0)
        sp_co_m, _ = compute_nonconserved_seed_sponge_params(seq_let7, 0.12, 1.0, 2.5, 0.25, modeled_expressed_genes=5000, cds_decoy_effective_demand=cds_co_m * cds_ka)
        self.assertLess(cds_co_m * cds_ka + sp_co_m * sp_ka, cds_alone_m * cds_ka + sp_alone_m * sp_ka)

        # R-08: Fractional derepression eta in [0, 1] & hijack Z-score
        self.assertAlmostEqual(
            compute_fractional_derepression_eta(
                competition_derepression_log2fc=0.25,
                baseline_repression_headroom_log2fc=0.50,
            ),
            0.50,
            places=6,
        )
        self.assertEqual(
            compute_fractional_derepression_eta(
                competition_derepression_log2fc=0.0,
                baseline_repression_headroom_log2fc=0.50,
            ),
            0.0,
        )

        # R-09: Sidecar NPZ >= 250 TFs & >= 1,600 signed edges + chronic secondary remodeling banner
        atlas = get_biophysical_sidecar_atlas(require_npz=True)
        distinct_tfs = {tf for tf, _dst in atlas.tf_regulon_by_pair}
        self.assertGreaterEqual(len(distinct_tfs), 250)
        self.assertGreaterEqual(len(atlas.tf_regulon_by_pair), 1600)

        with tempfile.TemporaryDirectory() as td:
            rp = Path(td)
            db = _build_v1241_fixture_db(rp / "ref_t2.sqlite")
            with solve_equilibrium(
                db,
                {"hsa-let-7a-5p": 6000.0, "hsa-miR-21-5p": 3000.0, "hsa-miR-155-5p": 1500.0},
                tissue="endometrium",
                condition="cancer",
                preset=V1_24_1_LINEAGE_STOICH_PRESET["id"],
            ) as ws:
                eff_acute = estimate_effects(ws, mirna="hsa-miR-155-5p", effect="mimic_35pct")
                hm_row = next(r for r in eff_acute["inMemoryDataBRows"] if r["Gene_Symbol"] == "HMGA2")
                self.assertGreater(float(hm_row["fractional_derepression_eta"]), 0.0)
                self.assertLessEqual(float(hm_row["fractional_derepression_eta"]), 1.0)
                self.assertIn("competition_hijack_z_score", hm_row)
                zb = eff_acute["zeroSiteBlindSpotSummary"]
                self.assertTrue(len(zb.get("top20ByFractionalDerepressionEta") or []) >= 1)

                eff_chronic = estimate_effects(ws, mirna="hsa-miR-155-5p", effect="crispr_ko", tf_cascade_mode="auto")
                self.assertEqual(eff_chronic["applicabilityScopeAudit"]["regimeBanner"], "secondary_transcriptional_remodeling_dominant")

    def test_tier3_r11_to_r16_csr_numpy_pure_python_parity_zero_tempdir_scrd_and_oneway_dag(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            rp = Path(td)
            db = _build_v1241_fixture_db(rp / "ref_t3.sqlite")

            # R-11: Zero-tuple CSR NumPy slice extraction
            with contextlib.closing(sqlite3.connect(f"file:{db}?mode=ro", uri=True)) as conn:
                conn.row_factory = sqlite3.Row
                bundle_csr = analysis_mod._get_db_binding_site_bundle(conn)
                if analysis_mod.HAS_NUMPY and hasattr(bundle_csr["by_guide"], "backing"):
                    by_g_csr = bundle_csr["by_guide"]
                    bk_csr = by_g_csr.backing
                    self.assertIsNotNone(bk_csr)
                    assert bk_csr is not None
                    gmap = bk_csr.build_gene_sim_index_map({"SOCS1": 0, "HMGA2": 1, "PDCD4": 2})
                    bnds = by_g_csr.get_owner_bounds("hsa-let-7a-5p")
                    assert bnds is not None
                    sl = bk_csr.extract_expressed_slice_arrays(bnds[0], bnds[1], gmap)
                    self.assertEqual(sl["size"], 3)
                    self.assertEqual(len(sl["sim_gi"]), 3)

            # R-12 & R-13: Vectorized NumPy solver vs Pure-Python fallback (`HAS_NUMPY=False`) bit-level parity (`<= 1e-12`)
            with MirageEngine(db, results_root=rp / "np_on") as eng_np:
                out_np = eng_np.predict_perturbation(
                    mirna_profile={"hsa-let-7a-5p": 5000.0, "hsa-let-7c-5p": 2000.0, "hsa-miR-21-5p": 3000.0, "hsa-miR-155-5p": 200.0},
                    mirna="hsa-miR-155-5p",
                    effect="mimic_35pct",
                    extra_options={"pointPredictionOnly": True, "_returnInMemoryRows": True},
                )
            with mock.patch.object(analysis_mod, "HAS_NUMPY", False):
                with MirageEngine(db, results_root=rp / "np_off") as eng_py:
                    out_py = eng_py.predict_perturbation(
                        mirna_profile={"hsa-let-7a-5p": 5000.0, "hsa-let-7c-5p": 2000.0, "hsa-miR-21-5p": 3000.0, "hsa-miR-155-5p": 200.0},
                        mirna="hsa-miR-155-5p",
                        effect="mimic_35pct",
                        extra_options={"pointPredictionOnly": True, "_returnInMemoryRows": True},
                    )
            map_np = {r["Gene_Symbol"]: float(r["calibrated_log2_fold_change"]) for r in out_np["inMemoryDataBRows"]}
            map_py = {r["Gene_Symbol"]: float(r["calibrated_log2_fold_change"]) for r in out_py["inMemoryDataBRows"]}
            for gs_k in map_np:
                self.assertAlmostEqual(map_np[gs_k], map_py[gs_k], places=12)

            # R-14: Zero-tempdir single-connection `compare_cell_states` with distinct `tissue_a` / `tissue_b`
            rna_a = {"SOCS1": 180.0, "HMGA2": 140.0, "PDCD4": 200.0, "AGO2": 140.0, "GAPDH": 999340.0}
            rna_b = {"SOCS1": 180.0, "HMGA2": 420.0, "PDCD4": 120.0, "AGO2": 45.0, "GAPDH": 999235.0}
            with mock.patch("tempfile.TemporaryDirectory", side_effect=AssertionError("compare_cell_states must create 0 tempdirs!")):
                scrd = compare_cell_states(
                    db,
                    state_a_name="Epithelial_Kidney",
                    state_b_name="Cancer_Endometrium",
                    rna_state_a=rna_a,
                    rna_state_b=rna_b,
                    mirna_state_a={"hsa-let-7a-5p": 8000.0, "hsa-miR-155-5p": 100.0},
                    mirna_state_b={"hsa-let-7a-5p": 1500.0, "hsa-miR-155-5p": 1200.0},
                    perturbed_mirna="hsa-miR-155-5p",
                    tissue_a="kidney",
                    condition_a="normal",
                    tissue_b="endometrium",
                    condition_b="cancer",
                )
            self.assertEqual(scrd["tissueA"], "kidney")
            self.assertEqual(scrd["tissueB"], "endometrium")
            self.assertLessEqual(float(scrd["maxAbsShapleyAdditivityResidual"]), 1e-12)

        # R-15: Strict one-way `server/ -> mirage_core/` DAG, zero `_ServerAnalysisLazyProxy`, `server/analysis.py < 3000` lines
        self.assertLess(len((REPO_ROOT / "server" / "analysis.py").read_text(encoding="utf-8").splitlines()), 3000)
        for p_mc in sorted((REPO_ROOT / "mirage_core").glob("*.py")):
            src_mc = p_mc.read_text(encoding="utf-8")
            self.assertNotIn("_ServerAnalysisLazyProxy", src_mc, msg=f"Lazy proxy left in {p_mc.name}")
            tree_mc = ast.parse(src_mc)
            for node in ast.walk(tree_mc):
                if isinstance(node, ast.Import):
                    for al in node.names:
                        self.assertFalse(al.name.startswith(("server", "scripts")), msg=f"{p_mc.name} imports {al.name}")
                elif isinstance(node, ast.ImportFrom):
                    mod_s = node.module or ""
                    self.assertFalse(mod_s.startswith(("server", "scripts")), msg=f"{p_mc.name} imports from {mod_s}")

        # R-16: Zero `get_context("fork")` across repo + spawn-safe BigWig quantification worker
        from scripts import prepare_geo_hek293t as prep_bw
        self.assertTrue(callable(prep_bw._signal_worker))
        for sub_d in ("mirage_core", "server", "scripts"):
            for p_py in (REPO_ROOT / sub_d).glob("*.py"):
                self.assertNotIn('get_context("fork")', p_py.read_text(encoding="utf-8"))
                self.assertNotIn("get_context('fork')", p_py.read_text(encoding="utf-8"))

    def test_tier4_and_tier5_r17_to_r22_packaging_shim_dedup_provenance_and_ext03_kit(self) -> None:
        # R-17 & R-18 & G-05: Version sync, no duplicate tracked `mirage_core/_resources`, and non-shadowing `.pth` wheel `server` compatibility shim
        self.assertEqual(MODEL_VERSION, "1.25.2")
        self.assertEqual(CODE_PROVENANCE_VERSION, f"MiRAGE-{MODEL_VERSION}")
        self.assertEqual(ANALYSIS_STATE_SCHEMA_VERSION, 31)
        self.assertEqual(DEFAULT_CANONICAL_PRESET_ID, "paper_benchmark_v1_25_2")
        with (REPO_ROOT / "pyproject.toml").open("rb") as fh_toml:
            pyproj = tomllib.load(fh_toml)
        self.assertEqual(pyproj["project"]["version"], MODEL_VERSION)
        self.assertFalse((REPO_ROOT / "mirage_core" / "_resources").exists())
        self.assertEqual(default_sidecar_npz_path().name, SIDECAR_FILENAME)

        # R-19: AST check proving ZERO duplicate dictionary keys across all repo Python files
        for sub_d in ("mirage_core", "server", "scripts"):
            for p_py in sorted((REPO_ROOT / sub_d).glob("*.py")):
                tree_py = ast.parse(p_py.read_text(encoding="utf-8"))
                for node in ast.walk(tree_py):
                    if isinstance(node, ast.Dict):
                        seen_keys: set[object] = set()
                        for k_node in node.keys:
                            if isinstance(k_node, ast.Constant):
                                kv = (type(k_node.value), k_node.value)
                                self.assertNotIn(kv, seen_keys, msg=f"Duplicate dict key {k_node.value!r} in {p_py.name}:{k_node.lineno}")
                                seen_keys.add(kv)
        self.assertEqual(len(CURATED_HUMAN_MRNA_HALFLIFE_HOURS), 166)

        # R-20: Corrected external study metadata (`GSE197483_HEK293T_mock`, not HeLa)
        held_out = CALIBRATION_COEFFICIENT_PROVENANCE["strictlyHeldOutExternalStudies"]
        self.assertIn("GSE197483_HEK293T_mock", held_out)
        self.assertNotIn("GSE197483_HeLa_mock", held_out)

        # R-17 & R-21 & R-22: Build wheel, verify `server` alias shim in clean-room, zero ResourceWarnings, and `design-ext03`
        with warnings.catch_warnings():
            warnings.simplefilter("error", ResourceWarning)
            with tempfile.TemporaryDirectory() as td:
                rp = Path(td)
                db = _build_v1241_fixture_db(rp / "clean.sqlite")

                # R-22: Turnkey unfabricated EXT-03 wet-lab execution kit via API & CLI
                kit_dir = rp / "ext03_kit"
                kit = build_ext03_wetlab_execution_kit(
                    db_path=db,
                    perturbed_mirna="hsa-miR-155-5p",
                    cell_line="HeLa",
                    biological_replicates=4,
                    out_dir=kit_dir,
                )
                self.assertTrue(kit["isTemplateDraft"])
                self.assertFalse(kit["readyToFreeze"])
                self.assertEqual(len(kit["fourArmMediationSchedule"]), 16)
                self.assertTrue((kit_dir / "ext03_bench_protocol.md").is_file())
                buf_cli = io.StringIO()
                with redirect_stdout(buf_cli):
                    rc_ext = cli_main(["design-ext03", "--db", str(db), "--mirna", "hsa-miR-155-5p", "--out-dir", str(rp / "cli_kit")])
                self.assertEqual(rc_ext, 0)

                # R-17: Build PEP 517 wheel and verify BOTH `mirage_core` and legacy `from server import analysis` shim outside REPO_ROOT
                whl_dir = rp / "wheelhouse"
                whl_dir.mkdir()
                proc_w = subprocess.run(
                    [sys.executable, "-m", "pip", "wheel", "--no-deps", "--no-build-isolation", "-w", str(whl_dir), str(REPO_ROOT)],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(proc_w.returncode, 0, msg=proc_w.stderr)
                wheels = list(whl_dir.glob(f"mirage_core-{MODEL_VERSION}-*.whl"))
                self.assertEqual(len(wheels), 1)
                site_dir = rp / "site_pkg"
                with zipfile.ZipFile(wheels[0], "r") as zf:
                    wnames = set(zf.namelist())
                    self.assertIn(f"mirage_core/_resources/sidecars/{SIDECAR_FILENAME}", wnames)
                    self.assertIn("mirage_core/_server/analysis.py", wnames)
                    self.assertIn("mirage_core_server_compat.pth", wnames)
                    self.assertNotIn("server/__init__.py", wnames)
                    self.assertNotIn("scripts/init_db.py", wnames)
                    zf.extractall(site_dir)

                clean_cwd = rp / "clean_cwd"
                clean_cwd.mkdir()
                env_c = dict(os.environ)
                env_c["PYTHONPATH"] = str(site_dir)
                shim_probe = (
                    "import site, sys\n"
                    f"site.addsitedir({str(site_dir)!r})\n"
                    "import mirage_core\n"
                    "from server import analysis as A\n"
                    "import mirage_core._server.analysis as _A_internal\n"
                    "assert A is _A_internal\n"
                    f"assert mirage_core.MODEL_VERSION == {MODEL_VERSION!r}\n"
                    f"assert A.MODEL_VERSION == {MODEL_VERSION!r}\n"
                    "print('WHEEL_SHIM_OK')\n"
                )
                proc_s = subprocess.run(
                    [sys.executable, "-W", "error::ResourceWarning", "-c", shim_probe],
                    cwd=str(clean_cwd),
                    env=env_c,
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(proc_s.returncode, 0, msg=f"{proc_s.stderr}\n{proc_s.stdout}")
                self.assertIn("WHEEL_SHIM_OK", proc_s.stdout)


if __name__ == "__main__":
    unittest.main()
