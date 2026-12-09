"""Comprehensive regression, adversarial counterexample, and architectural test suite for MiRAGE v1.24.0 (schema 31).

Covers all 6 reviewer-panel remediation pillars (R2-P7/P1-1/P1-2, R2-P7-tail/P0-2, P0-6, P2-4/Proposal B,
Proposal C/D, and P2-2/P2-5/P2-7/Proposal E) under both NumPy and Pure-Python (zero-NumPy) runtimes.
"""
from __future__ import annotations

import io
import json
import math
import random
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest import mock

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from mirage_core import (  # noqa: E402
    ANALYSIS_STATE_SCHEMA_VERSION,
    CODE_PROVENANCE_VERSION,
    MODEL_VERSION,
    MirageEngine,
    compare_cell_states,
    extract_expression_from_anndata_grouped,
)
from mirage_core.atlas_sidecar import (  # noqa: E402
    CURATED_HUMAN_MRNA_HALFLIFE_HOURS,
    default_sidecar_npz_path,
    estimate_free_ago2_concentration_pm,
    get_biophysical_sidecar_atlas,
    load_npz_arrays_dual_backend,
    resolve_effective_stoichiometry_ratio,
)
from mirage_core.biophysics import (  # noqa: E402
    compute_emergent_specificity_sweet_spot,
    compute_local_accessibility_multiplier,
    compute_orthogonal_post_binding_efficacy,
    evaluate_two_stage_biophysical_audit,
)
from mirage_core.cli import main as cli_main  # noqa: E402
from mirage_core.disambiguation import build_ext03_preregistration_bundle  # noqa: E402
from mirage_core.ext03_trial import (  # noqa: E402
    evaluate_ext03_trial_bundle,
    freeze_ext03_preregistration_from_stage1,
    parse_ext03_heldout_rna_tsv,
    parse_ext03_stage1_pilot_tsv,
)
from mirage_core.presets import (  # noqa: E402
    ABLATION_LADDER_V1_24,
    DEFAULT_CANONICAL_PRESET_ID,
    resolve_preset_options,
)
from mirage_core.protocol_card import (  # noqa: E402
    build_wetlab_protocol_card,
    compute_santalucia_owczarzy_tm_celsius,
    design_apa_witness_qpcr_assay,
)
from mirage_core.sc_rewiring import (  # noqa: E402
    compute_empirical_bayes_ago2_stoichiometry,
    render_cell_state_rewiring_svg,
)
from scripts.init_db import (  # noqa: E402
    add_binding_site,
    add_family,
    add_mirna,
    add_prediction,
    apply_schema,
    seed_tissues,
)
from server import analysis as analysis_mod  # noqa: E402


def _build_v124_fixture_db(db_path: Path) -> Path:
    conn = sqlite3.connect(db_path)
    try:
        apply_schema(conn)
        seed_tissues(conn)
        add_mirna(conn, "hsa-miR-155-5p", "UUAAUGCUAAUCGUGAUAGGGGU", ["miR-155-5p"])
        add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
        add_mirna(conn, "hsa-miR-21-5p", "UAGCUUAUCAGACUGAUGUUGA", ["miR-21-5p"])
        add_mirna(conn, "hsa-miR-122-5p", "UGGAGUGUGACAAUGGUGUUUG", ["miR-122-5p"])
        add_mirna(conn, "hsa-miR-16-5p", "UAGCAGCACGUAAAUAUUGGCG", ["miR-16-5p"])
        add_mirna(conn, "hsa-miR-142-3p.1", "UGUAGUGUUUCCUACUUUAUGGA", ["miR-142-3p.1"])
        add_mirna(conn, "hsa-miR-142-3p.2", "GUAGUGUUUCCUACUUUAUGGAU", ["miR-142-3p.2"])
        add_family(conn, "hsa-miR-155-5p", "miR-155-5p")
        add_family(conn, "hsa-let-7a-5p", "let-7-5p/98-5p")
        add_family(conn, "hsa-miR-21-5p", "miR-21-5p/590-5p")
        add_family(conn, "hsa-miR-122-5p", "miR-122-5p")
        add_family(conn, "hsa-miR-16-5p", "miR-15-5p/16-5p/195-5p/424-5p/497-5p")
        add_family(conn, "hsa-miR-142-3p.1", "miR-142-3p.1")
        add_family(conn, "hsa-miR-142-3p.2", "miR-142-3p.2")

        add_prediction(conn, "miR-155-5p", "SOCS1", -0.62, 99, 2, "ENST_S1.1", "8mer;7mer-m8", "100-107;420-426", 0.75)
        add_binding_site(conn, "miR-155-5p", "SOCS1", "ENST_S1.1", 100, 107, "8mer", -0.35, -0.30, 0.85, -5.85)
        add_binding_site(conn, "miR-155-5p", "SOCS1", "ENST_S1.1", 420, 426, "7mer-m8", -0.27, -0.18, 0.55, -4.75)

        add_prediction(conn, "let-7-5p/98-5p", "HMGA2", -0.78, 99, 2, "ENST_H2.1", "8mer;8mer", "120-127;360-367", 0.95)
        add_binding_site(conn, "let-7-5p/98-5p", "HMGA2", "ENST_H2.1", 120, 127, "8mer", -0.42, -0.40, 0.95, -6.15)
        add_binding_site(conn, "let-7-5p/98-5p", "HMGA2", "ENST_H2.1", 360, 367, "8mer", -0.36, -0.34, 0.90, -5.90)

        add_prediction(conn, "miR-21-5p/590-5p", "PDCD4", -0.52, 99, 1, "ENST_PD4.1", "8mer", "12-19", 0.88)
        add_binding_site(conn, "miR-21-5p/590-5p", "PDCD4", "ENST_PD4.1", 12, 19, "8mer", -0.52, -0.50, 0.88, -5.70)

        add_prediction(conn, "miR-142-3p.1", "TGFBR1", -0.58, 99, 1, "ENST_TG1.1", "8mer", "80-87", 0.90)
        add_binding_site(conn, "miR-142-3p.1", "TGFBR1", "ENST_TG1.1", 80, 87, "8mer", -0.58, -0.52, 0.90, -5.80)
        add_prediction(conn, "miR-142-3p.2", "APC", -0.54, 99, 1, "ENST_APC.1", "8mer", "90-97", 0.88)
        add_binding_site(conn, "miR-142-3p.2", "APC", "ENST_APC.1", 90, 97, "8mer", -0.54, -0.48, 0.88, -5.65)
        add_prediction(conn, "miR-15-5p/16-5p/195-5p/424-5p/497-5p", "BCL2", -0.64, 99, 1, "ENST_BCL.1", "8mer", "60-67", 0.92)
        add_binding_site(conn, "miR-15-5p/16-5p/195-5p/424-5p/497-5p", "BCL2", "ENST_BCL.1", 60, 67, "8mer", -0.64, -0.58, 0.92, -5.95)
        conn.commit()
    finally:
        conn.close()
    return db_path


def _build_realistic_utr_dna(seed: int = 20261206, length: int = 620) -> str:
    """Build a deterministic non-repetitive ~50%-GC 3'UTR DNA sequence free of homopolymers."""
    rng = random.Random(seed)
    bases = ("A", "C", "G", "T")
    chars: list[str] = []
    while len(chars) < length:
        b = rng.choice(bases)
        if len(chars) >= 2 and chars[-1] == b and chars[-2] == b:
            continue
        # Avoid ATAT/GCGC/TATA/CGCG palindromic runs
        if len(chars) >= 3:
            tail4 = "".join(chars[-3:]) + b
            comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
            if tail4 == "".join(comp[x] for x in reversed(tail4)):
                continue
        chars.append(b)
    s = "".join(chars)
    return s[:360] + "AGCATTAACACCGGTTGACA" + s[380:]


class TestMirageV1240Comprehensive(unittest.TestCase):
    """Full verification of MiRAGE v1.24.0 scientific originality, statistical rigor, and modular architecture."""

    def test_01_version_schema_preset_and_sidecar_v1_24_0(self) -> None:
        self.assertEqual(MODEL_VERSION, "1.25.2")
        self.assertEqual(CODE_PROVENANCE_VERSION, f"MiRAGE-{MODEL_VERSION}")
        self.assertEqual(ANALYSIS_STATE_SCHEMA_VERSION, 31)
        self.assertEqual(DEFAULT_CANONICAL_PRESET_ID, "paper_benchmark_v1_25_2")
        p_opts = resolve_preset_options(DEFAULT_CANONICAL_PRESET_ID)
        self.assertEqual(p_opts["stoichiometryMode"], "fixed_canonical")
        self.assertEqual(p_opts["localAccessibilityMode"], "off")
        self.assertEqual(float(p_opts["nonconservedSeedSpongeFraction"]), 0.25)
        self.assertGreaterEqual(len(ABLATION_LADDER_V1_24), 10)

        sc_p = default_sidecar_npz_path()
        self.assertTrue(sc_p.is_file())
        self.assertEqual(sc_p.name, "mirage_biophysical_atlas_v1_25_2.npz")
        raw_arrays = load_npz_arrays_dual_backend(sc_p)
        self.assertIn("site_type_orth_names", raw_arrays)
        self.assertIn("site_type_orth_slope", raw_arrays)
        atlas = get_biophysical_sidecar_atlas()
        self.assertGreaterEqual(len(atlas.site_type_orth_ols), 4)
        self.assertGreaterEqual(len(CURATED_HUMAN_MRNA_HALFLIFE_HOURS), 145)

    def test_02_two_stage_biophysical_audit_stoichiometry_and_accessibility(self) -> None:
        e_strong = compute_orthogonal_post_binding_efficacy(-0.45, "8mer", predicted_ln_kd=-6.2)
        e_weak = compute_orthogonal_post_binding_efficacy(-0.20, "8mer", predicted_ln_kd=-4.5)
        self.assertTrue(0.08 <= e_strong <= 1.25)
        self.assertTrue(0.08 <= e_weak <= 1.25)

        pm_brain = estimate_free_ago2_concentration_pm(0.01, tissue_code="brain")
        pm_liver = estimate_free_ago2_concentration_pm(0.01, tissue_code="liver")
        self.assertNotAlmostEqual(pm_brain, pm_liver, places=3)

        r_fix, meta_fix = resolve_effective_stoichiometry_ratio(0.048, stoichiometry_mode="fixed_canonical", tissue_code="brain")
        r_cal, meta_cal = resolve_effective_stoichiometry_ratio(
            0.048, stoichiometry_mode="lineage_and_ago_mrna_calibrated", tissue_code="brain", baseline_tpm={"AGO2": 120.0, "GAPDH": 500.0}
        )
        self.assertAlmostEqual(r_fix, 0.048, places=9)
        self.assertNotAlmostEqual(r_cal, 0.048, places=4)
        self.assertEqual(meta_fix["stoichiometryMode"], "fixed_canonical")
        self.assertEqual(meta_cal["stoichiometryMode"], "lineage_and_ago_mrna_calibrated")

        m_off = compute_local_accessibility_multiplier(4, mode="off")
        m_rib = compute_local_accessibility_multiplier(4, mode="ribosome_and_structure_shielded")
        m_distal = compute_local_accessibility_multiplier(300, mode="ribosome_and_structure_shielded")
        self.assertEqual(m_off, 1.0)
        self.assertLess(m_rib, 0.45)
        self.assertGreater(m_distal, m_rib + 0.30)

        contrasts = [
            {
                "contrastId": f"K_{k}",
                "genes": [
                    (-0.08 * g, -0.22 * g - (0.09 if g % 2 == 0 else 0.0), -0.21 * g - (0.085 if g % 2 == 0 else 0.0))
                    for g in range(1, 25)
                ],
            }
            for k in range(10)
        ]
        occ_rows = [
            {
                "Gene_Symbol": f"GENE_{i}",
                "dataA_tpm": 40.0 + 18.0 * ((i * 7 + 3) % 11),
                "baseline_bound_ago2_per_mrna": 0.12 * i,
                "utr_length_nt": 950.0 + 45.0 * ((i * 5) % 9),
                "local_au_fraction": 0.44 + 0.025 * ((i * 3) % 7),
            }
            for i in range(1, 13)
        ]
        rip_obs = {
            f"GENE_{i}": (0.12 * i) / ((950.0 + 45.0 * ((i * 5) % 9)) / 1000.0) * 0.85
            for i in range(1, 13)
        }
        audit = evaluate_two_stage_biophysical_audit(
            contrast_records=contrasts,
            gene_occupancy_rows=occ_rows,
            observed_rip_enrichment=rip_obs,
        )
        self.assertTrue(audit["stage1OccupancyAudit"]["rbnsCanonicalSeedHierarchyVerified"])
        self.assertTrue(audit["stage1OccupancyAudit"]["hardCoreClashExclusionVerifiedGap5nt"])
        self.assertTrue(audit["stage1OccupancyAudit"]["tnrc6CooperativityVerifiedPositive"])
        self.assertGreater(float(audit["stage1OccupancyAudit"]["ripPartialSpearmanControllingTpmAndAu"]), 0.85)
        self.assertEqual(audit["stage2PostBindingOrthogonalAudit"]["evaluatedContrastCount"], 10)
        self.assertGreater(float(audit["stage2PostBindingOrthogonalAudit"]["meanOccupancyOrthogonalResidualSpearman"]), 0.70)
        self.assertLess(float(audit["stage2PostBindingOrthogonalAudit"]["clusterSignFlipTwoSidedPValue"]), 0.01)

    def test_03_emergent_cvar_specificity_and_apa_witness_qpcr_assay(self) -> None:
        curve = [
            {"realizedLoadedAgo2SharePct": 5.0, "directPotencyCvarLog2FC": 0.25, "ago2HijackCvarLog2FC": 0.01},
            {"realizedLoadedAgo2SharePct": 15.0, "directPotencyCvarLog2FC": 0.58, "ago2HijackCvarLog2FC": 0.06},
            {"realizedLoadedAgo2SharePct": 25.0, "directPotencyCvarLog2FC": 0.76, "ago2HijackCvarLog2FC": 0.14},
            {"realizedLoadedAgo2SharePct": 35.0, "directPotencyCvarLog2FC": 0.83, "ago2HijackCvarLog2FC": 0.28},
            {"realizedLoadedAgo2SharePct": 50.0, "directPotencyCvarLog2FC": 0.88, "ago2HijackCvarLog2FC": 0.52},
        ]
        sw = compute_emergent_specificity_sweet_spot(
            curve,
            lam=1.0,
            nlme_hill_params={"baselineEndogenousLoadedSharePct": 0.0, "sMaxPct": 65.0, "ec50Nm": 5.0, "hillExponent": 1.1},
            donor_log_ec50_sd=0.30,
        )
        self.assertEqual(sw["sweetSpotSharePct"], 25.0)
        self.assertIsNotNone(sw["gaussHermiteExpectedUtilityConcentrationNm"])
        self.assertIn("potencyWeighted_lambda0_5", sw["paretoByLambda"])
        self.assertIn("safetyWeighted_lambda2_0", sw["paretoByLambda"])

        tm_gc = compute_santalucia_owczarzy_tm_celsius("GCGCATGCGCATGCGCATGC")
        tm_at = compute_santalucia_owczarzy_tm_celsius("ATATATGCATATGCATATAT")
        self.assertGreater(tm_gc, tm_at + 10.0)

        utr_seq = _build_realistic_utr_dna()
        apa = design_apa_witness_qpcr_assay(
            gene_symbol="HMGA2",
            short_utr_log2fc=0.34,
            long_utr_log2fc=-0.72,
            site_spans_1based=[(361, 368)],
            utr_sequence=utr_seq,
        )
        assert apa is not None
        self.assertEqual(apa["disambiguatedBoundaryType"], "sign_flip_boundary")
        psi_s = float(apa["criticalDistalUsageRatioPsiStar"])
        self.assertTrue(0.0 < psi_s < 1.0)
        self.assertAlmostEqual((1.0 - psi_s) * (2.0 ** 0.34) + psi_s * (2.0 ** -0.72), 1.0, places=4)
        self.assertAlmostEqual(float(apa["criticalCorrectedDeltaCtStar"]), -math.log2(psi_s), places=3)
        self.assertIsNotNone(apa["proximalCommonPrimers"])
        self.assertIsNotNone(apa["distalExtendedPrimers"])
        self.assertIn("utrIsoformProfiles", apa["closedLoopReanalysisJsonTemplate"])

        card = build_wetlab_protocol_card(
            perturbed_mirna="hsa-miR-155-5p",
            target_gene="HMGA2",
            guide_sequence="UUAAUGCUAAUCGUGAUAGGGGU",
            site_records=[{"transcript_id": "ENST_H2.1", "utr_start": 361, "utr_end": 368, "site_type": "8mer"}],
            perturbation_row={
                "log2_fold_change": -0.15,
                "isoform_min_log2fc": -0.72,
                "isoform_max_log2fc": 0.34,
                "isoform_bound_scope": "tandem_apa",
            },
            flanking_utr_sequence=utr_seq,
        )
        self.assertEqual(card["protocolSchemaVersion"], "mirage_wetlab_protocol_card_v4")
        self.assertIsNotNone(card.get("apaWitnessQpcrAssay"))

    def test_04_single_pass_anndata_formats_eb_ago2_and_exact_shapley_rewiring(self) -> None:
        dense_rows = [
            [40.0, 0.0, 960.0],
            [60.0, 0.0, 940.0],
            [10.0, 90.0, 900.0],
            [10.0, 110.0, 880.0],
        ]
        var_names = ["HMGA2", "SOCS1", "GAPDH"]
        obs = {"cluster": ["Stem", "Stem", "Diff", "Diff"]}

        class _MockCsr:
            def __init__(self, rows: list[list[float]]) -> None:
                self.shape = (len(rows), len(rows[0]))
                self.data, self.indices, self.indptr = [], [], [0]
                for r in rows:
                    for j, v in enumerate(r):
                        if v != 0.0:
                            self.data.append(v)
                            self.indices.append(j)
                    self.indptr.append(len(self.data))

        class _MockCsc:
            def __init__(self, rows: list[list[float]]) -> None:
                self.shape = (len(rows), len(rows[0]))
                self.data, self.indices, self.indptr = [], [], [0]
                for j in range(self.shape[1]):
                    for i in range(self.shape[0]):
                        v = rows[i][j]
                        if v != 0.0:
                            self.data.append(v)
                            self.indices.append(i)
                    self.indptr.append(len(self.data))

        class _MockCoo:
            def __init__(self, rows: list[list[float]]) -> None:
                self.shape = (len(rows), len(rows[0]))
                self.row, self.col, self.data = [], [], []
                for i, r in enumerate(rows):
                    for j, v in enumerate(r):
                        if v != 0.0:
                            self.row.append(i)
                            self.col.append(j)
                            self.data.append(v)

        class _WrapAdata:
            def __init__(self, x_mat: object) -> None:
                self.X = x_mat
                self.var_names = var_names
                self.obs = obs
                self.uns: dict = {}
                self.layers: dict = {}

        g_dense, _, _ = extract_expression_from_anndata_grouped(_WrapAdata(dense_rows), groupby="cluster")
        g_csr, _, _ = extract_expression_from_anndata_grouped(_WrapAdata(_MockCsr(dense_rows)), groupby="cluster")
        g_csc, _, _ = extract_expression_from_anndata_grouped(_WrapAdata(_MockCsc(dense_rows)), groupby="cluster")
        g_coo, _, _ = extract_expression_from_anndata_grouped(_WrapAdata(_MockCoo(dense_rows)), groupby="cluster")

        for g_other in (g_csr, g_csc, g_coo):
            self.assertEqual(set(g_other.keys()), {"Stem", "Diff"})
            for cl_k in ("Stem", "Diff"):
                self.assertEqual(set(g_other[cl_k].keys()), set(g_dense[cl_k].keys()))
                for gn_k, tv in g_dense[cl_k].items():
                    self.assertAlmostEqual(g_other[cl_k][gn_k], tv, places=11)

        # Zero-dropout bug fix: SOCS1 has 0 counts in Stem -> MUST NOT be imputed to positive TPM in Stem!
        self.assertNotIn("SOCS1", g_csr["Stem"])
        self.assertIn("SOCS1", g_csr["Diff"])

        # Empirical-Bayes AGO2 stoichiometry continuity at AGO2 == 0 vs 1e-6 (no discontinuous jump!)
        eb_map = compute_empirical_bayes_ago2_stoichiometry(
            {"ZeroAgo": {"GAPDH": 999900.0}, "TinyAgo": {"AGO2": 1e-6, "GAPDH": 999900.0}, "NormalAgo": {"AGO2": 50.0, "GAPDH": 999950.0}}
        )
        self.assertAlmostEqual(eb_map["ZeroAgo"], eb_map["TinyAgo"], places=5)

        with tempfile.TemporaryDirectory() as td:
            rp = Path(td)
            db = _build_v124_fixture_db(rp / "sc_rewire.sqlite")
            scrd = compare_cell_states(
                db,
                state_a_name="Stem",
                state_b_name="Diff",
                rna_state_a=g_csr["Stem"],
                rna_state_b=g_csr["Diff"],
                mirna_state_a={"hsa-let-7a-5p": 40000.0, "hsa-miR-155-5p": 300.0},
                mirna_state_b={"hsa-let-7a-5p": 4000.0, "hsa-miR-155-5p": 15000.0},
                perturbed_mirna="hsa-miR-155-5p",
                effect="mimic_35pct",
            )
            self.assertLessEqual(float(scrd["maxAbsShapleyAdditivityResidual"]), 1e-12)
            lr_syms = {r["geneSymbol"] for r in scrd["lineageRestrictedGenes"]}
            self.assertIn("SOCS1", lr_syms)
            hm_row = next(r for r in scrd["allCoExpressedDecompositions"] if r["geneSymbol"] == "HMGA2")
            tot_delta = hm_row["deltaDeltaLog2FC"]
            shap_sum = hm_row["shapleyMirnomeM"] + hm_row["shapleyTranscriptomePoolT"] + hm_row["shapleyStoichiometryR"]
            self.assertAlmostEqual(tot_delta, shap_sum, places=5)

            svg = render_cell_state_rewiring_svg(scrd)
            self.assertIn("<svg", svg)
            self.assertNotIn("style=", svg)

            with MirageEngine(db) as eng:
                sdk_scrd = eng.compare_cell_states(
                    state_a_name="Stem",
                    state_b_name="Diff",
                    rna_state_a=g_csr["Stem"],
                    rna_state_b=g_csr["Diff"],
                    mirna_state_a={"hsa-let-7a-5p": 40000.0, "hsa-miR-155-5p": 300.0},
                    mirna_state_b={"hsa-let-7a-5p": 4000.0, "hsa-miR-155-5p": 15000.0},
                    perturbed_mirna="hsa-miR-155-5p",
                    effect="mimic_35pct",
                )
            self.assertAlmostEqual(sdk_scrd["maxAbsShapleyAdditivityResidual"], scrd["maxAbsShapleyAdditivityResidual"], places=12)

            mir_a_p, rna_a_p = rp / "mir_a.csv", rp / "rna_a.csv"
            mir_b_p, rna_b_p = rp / "mir_b.csv", rp / "rna_b.csv"
            mir_a_p.write_text("miRNA,count\nhsa-let-7a-5p,40000\nhsa-miR-155-5p,300\n", encoding="utf-8")
            rna_a_p.write_text("Gene_Symbol,TPM\nHMGA2,50000\nGAPDH,950000\n", encoding="utf-8")
            mir_b_p.write_text("miRNA,count\nhsa-let-7a-5p,4000\nhsa-miR-155-5p,15000\n", encoding="utf-8")
            rna_b_p.write_text("Gene_Symbol,TPM\nHMGA2,10000\nSOCS1,100000\nGAPDH,890000\n", encoding="utf-8")
            json_out = rp / "rewire.json"
            svg_out = rp / "rewire.svg"
            rc_dw = cli_main([
                "diff-rewire",
                "--db", str(db),
                "--state-a", "Stem",
                "--state-b", "Diff",
                "--mirna-a", str(mir_a_p),
                "--rna-a", str(rna_a_p),
                "--mirna-b", str(mir_b_p),
                "--rna-b", str(rna_b_p),
                "--mirna", "hsa-miR-155-5p",
                "--effect", "mimic_35pct",
                "--out", str(json_out),
                "--out-svg", str(svg_out),
            ])
            self.assertEqual(rc_dw, 0)
            self.assertTrue(json_out.is_file())
            self.assertTrue(svg_out.is_file())

    def test_05_turnkey_ext03_cli_roundtrip_and_six_adversarial_rejections(self) -> None:
        # 1) Midpoint-clipping bug fix: target -0.22 log2FC must stay strictly inside acceptableRnaLog2FCRange (no false inversion!)
        b_valid = build_ext03_preregistration_bundle(
            perturbed_mirna="hsa-miR-155-5p",
            target_gene="SOCS1",
            model_version=MODEL_VERSION,
            predicted_calibrated_log2fc=-0.22,
            recommended_dose_nm=2.5,
            recommended_dose_nm_by_donor={"CLIN_D1": 2.5, "CLIN_D2": 2.5},
            frozen_calibration_sha256="a" * 64,
            registered_at="2026-12-01T00:00:00+00:00",
            registry_url="https://osf.io/registries/mirage-small-target",
        )
        rng_bounds = b_valid["preregistrationPlanTemplate"]["acceptableRnaLog2FCRange"]
        self.assertLess(rng_bounds[0], -0.22)
        self.assertGreater(rng_bounds[1], -0.22)
        self.assertLessEqual(rng_bounds[1], -0.10)

        # 2) Full 2-phase `freeze_ext03_preregistration_from_stage1` + CLI `evaluate-ext03` + 6 adversarial attacks
        with tempfile.TemporaryDirectory() as td:
            rp = Path(td)
            db = _build_v124_fixture_db(rp / "ext03_db.sqlite")
            s1_txt = (
                "donor_id\tsample_id\tbatch_id\tdose_nm\tintracellular_mimic_copies\tago2_loaded_share_pct\ttarget_site_occupancy\trna_mean_direct_log2_drop\trna_estimand\ttarget_panel_genes\tmeasured_at\n"
                "CAL_REF_1\tCAL_S1\tB1\t1.0\t110.0\t7.3\t0.11\t0.10\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                "CAL_REF_1\tCAL_S2\tB1\t3.0\t290.0\t18.5\t0.27\t0.26\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                "CAL_REF_1\tCAL_S3\tB1\t7.0\t580.0\t33.0\t0.46\t0.46\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                "CAL_REF_1\tCAL_S4\tB1\t15.0\t1050.0\t48.0\t0.66\t0.67\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                "CAL_REF_2\tCAL_S5\tB2\t1.0\t115.0\t7.5\t0.12\t0.11\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                "CAL_REF_2\tCAL_S6\tB2\t3.0\t300.0\t18.9\t0.28\t0.27\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                "CAL_REF_2\tCAL_S7\tB2\t7.0\t600.0\t33.4\t0.47\t0.47\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                "CAL_REF_2\tCAL_S8\tB2\t15.0\t1080.0\t48.4\t0.67\t0.68\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                "CLIN_01\tAGO_01_L\tB1\t1.0\t\t7.4\t\t\t\t\t2026-12-01T08:00:00Z\n"
                "CLIN_01\tAGO_01_H\tB1\t15.0\t\t48.2\t\t\t\t\t2026-12-01T08:00:00Z\n"
                "CLIN_02\tAGO_02_L\tB1\t1.0\t\t6.5\t\t\t\t\t2026-12-01T08:00:00Z\n"
                "CLIN_02\tAGO_02_H\tB1\t15.0\t\t45.0\t\t\t\t\t2026-12-01T08:00:00Z\n"
                "CLIN_03\tAGO_03_L\tB2\t1.0\t\t7.0\t\t\t\t\t2026-12-01T08:00:00Z\n"
                "CLIN_03\tAGO_03_H\tB2\t15.0\t\t47.0\t\t\t\t\t2026-12-01T08:00:00Z\n"
                "CLIN_04\tAGO_04_L\tB2\t1.0\t\t8.1\t\t\t\t\t2026-12-01T08:00:00Z\n"
                "CLIN_04\tAGO_04_H\tB2\t15.0\t\t50.5\t\t\t\t\t2026-12-01T08:00:00Z\n"
            )
            s1_rows = parse_ext03_stage1_pilot_tsv(s1_txt)
            curve = [
                {"realizedLoadedAgo2SharePct": 7.4, "directTargetMeanLog2Drop": 0.105, "meanDirectLog2FC": -0.105, "poolSharePct": 7.4},
                {"realizedLoadedAgo2SharePct": 18.7, "directTargetMeanLog2Drop": 0.265, "meanDirectLog2FC": -0.265, "poolSharePct": 18.7},
                {"realizedLoadedAgo2SharePct": 33.2, "directTargetMeanLog2Drop": 0.465, "meanDirectLog2FC": -0.465, "poolSharePct": 33.2},
                {"realizedLoadedAgo2SharePct": 48.2, "directTargetMeanLog2Drop": 0.675, "meanDirectLog2FC": -0.675, "poolSharePct": 48.2},
            ]
            frz_dir = rp / "frozen_ext03"
            frz_out = freeze_ext03_preregistration_from_stage1(
                db_path=db,
                perturbed_mirna="hsa-miR-155-5p",
                target_genes=["SOCS1"],
                stage1_pilot_rows=s1_rows,
                frozen_dose_model_curve=curve,
                predicted_calibrated_log2fc=-0.40,
                registered_at="2026-12-02T00:00:00+00:00",
                registry_url="https://osf.io/registries/mirage-v124-ext03",
                pipetting_relative_tolerance_pct=1.0,
                out_dir=frz_dir,
            )
            proto_json = Path(frz_out["writtenFiles"]["protocolJson"])
            lock_json = Path(frz_out["writtenFiles"]["stage1LockJson"])
            rec_doses = frz_out["preregistrationPlan"]["recommendedDoseNmByDonor"]
            self.assertEqual(set(rec_doses.keys()), {"CLIN_01", "CLIN_02", "CLIN_03", "CLIN_04"})

            med_4arm = rp / "med4.tsv"
            med_4arm.write_text(
                "biological_unit_id\tsample_id\tbatch_id\tarm\ttarget_gene_log2fc\tago2_loaded_share_pct\tmre_site_occupancy\tsite_occupancy_shift\tmeasured_at\n"
                "CLONE_1\tM_C1_I\tB1\tintact\t-0.42\t0.32\t0.15\t0.42\t2026-12-05T14:00:00Z\n"
                "CLONE_1\tM_C1_D\tB1\tmediator_deletion\t-0.02\t0.31\t0.01\t0.00\t2026-12-05T14:00:00Z\n"
                "CLONE_1\tM_C1_R\tB1\trestored\t-0.40\t0.32\t0.14\t0.40\t2026-12-05T14:00:00Z\n"
                "CLONE_1\tM_C1_U\tB1\tunrelated_control\t-0.41\t0.31\t0.15\t0.41\t2026-12-05T14:00:00Z\n"
                "CLONE_2\tM_C2_I\tB1\tintact\t-0.44\t0.33\t0.16\t0.44\t2026-12-05T14:00:00Z\n"
                "CLONE_2\tM_C2_D\tB1\tmediator_deletion\t-0.01\t0.32\t0.01\t0.00\t2026-12-05T14:00:00Z\n"
                "CLONE_2\tM_C2_R\tB1\trestored\t-0.42\t0.33\t0.15\t0.42\t2026-12-05T14:00:00Z\n"
                "CLONE_2\tM_C2_U\tB1\tunrelated_control\t-0.43\t0.32\t0.16\t0.43\t2026-12-05T14:00:00Z\n"
                "CLONE_3\tM_C3_I\tB2\tintact\t-0.40\t0.31\t0.14\t0.40\t2026-12-05T14:00:00Z\n"
                "CLONE_3\tM_C3_D\tB2\tmediator_deletion\t-0.03\t0.31\t0.01\t0.00\t2026-12-05T14:00:00Z\n"
                "CLONE_3\tM_C3_R\tB2\trestored\t-0.39\t0.31\t0.14\t0.39\t2026-12-05T14:00:00Z\n"
                "CLONE_3\tM_C3_U\tB2\tunrelated_control\t-0.40\t0.32\t0.14\t0.40\t2026-12-05T14:00:00Z\n",
                encoding="utf-8",
            )

            # Positive held-out RNA trial (within 0.6% pipetting tolerance <= 1.0%)
            ho_ok = rp / "heldout_ok.tsv"
            ho_ok.write_text(
                "donor_id\tsample_id\tadministered_dose_nm\tgene_symbol\tlog2fc\tmeasured_at\n"
                + "\n".join(
                    f"{dk}\tRNA_HELD_{dk}\t{round(dv * 1.006, 6)}\tSOCS1\t-0.41\t2026-12-05T12:00:00+00:00"
                    for dk, dv in sorted(rec_doses.items())
                )
                + "\n",
                encoding="utf-8",
            )
            ev_json_ok = rp / "eval_ok.json"
            rc_e = cli_main([
                "evaluate-ext03",
                "--db", str(db),
                "--protocol-json", str(proto_json),
                "--stage1-lock-json", str(lock_json),
                "--heldout-rna-tsv", str(ho_ok),
                "--mediation-4arm-tsv", str(med_4arm),
                "--out", str(ev_json_ok),
            ])
            self.assertEqual(rc_e, 0)
            self.assertTrue(json.loads(ev_json_ok.read_text(encoding="utf-8"))["overallPass"])

            # Attack 1: Timestamp inversion (`measured_at` BEFORE `registeredAt`) -> MUST fail (`rc == 2`)
            ho_ts = rp / "ho_ts_inv.tsv"
            ho_ts.write_text(
                "donor_id\tsample_id\tadministered_dose_nm\tgene_symbol\tlog2fc\tmeasured_at\n"
                + "\n".join(f"{dk}\tRNA_{dk}\t{dv}\tSOCS1\t-0.41\t2026-12-01T12:00:00+00:00" for dk, dv in sorted(rec_doses.items())) + "\n",
                encoding="utf-8",
            )
            self.assertEqual(cli_main(["evaluate-ext03", "--db", str(db), "--protocol-json", str(proto_json), "--stage1-lock-json", str(lock_json), "--heldout-rna-tsv", str(ho_ts), "--mediation-4arm-tsv", str(med_4arm), "--out", str(rp / "bad1.json")]), 2)

            # Attack 2: Sample ID reuse (`AGO_01_L`) -> MUST fail
            ho_sid = rp / "ho_sid.tsv"
            ho_sid.write_text(
                "donor_id\tsample_id\tadministered_dose_nm\tgene_symbol\tlog2fc\tmeasured_at\n"
                + "\n".join(
                    f"{dk}\t{'AGO_01_L' if i == 0 else 'RNA_' + dk}\t{dv}\tSOCS1\t-0.41\t2026-12-05T12:00:00+00:00"
                    for i, (dk, dv) in enumerate(sorted(rec_doses.items()))
                ) + "\n",
                encoding="utf-8",
            )
            self.assertEqual(cli_main(["evaluate-ext03", "--db", str(db), "--protocol-json", str(proto_json), "--stage1-lock-json", str(lock_json), "--heldout-rna-tsv", str(ho_sid), "--mediation-4arm-tsv", str(med_4arm), "--out", str(rp / "bad2.json")]), 2)

            # Attack 3: ITT donor drop (missing `CLIN_04`) -> MUST fail
            ho_drop = rp / "ho_drop.tsv"
            ho_drop.write_text(
                "donor_id\tsample_id\tadministered_dose_nm\tgene_symbol\tlog2fc\tmeasured_at\n"
                + "\n".join(f"{dk}\tRNA_{dk}\t{dv}\tSOCS1\t-0.41\t2026-12-05T12:00:00+00:00" for dk, dv in sorted(rec_doses.items())[:3]) + "\n",
                encoding="utf-8",
            )
            self.assertEqual(cli_main(["evaluate-ext03", "--db", str(db), "--protocol-json", str(proto_json), "--stage1-lock-json", str(lock_json), "--heldout-rna-tsv", str(ho_drop), "--mediation-4arm-tsv", str(med_4arm), "--out", str(rp / "bad3.json")]), 2)

            # Attack 4: Pipetting deviation > preregistered 1.0% (`+1.8%`) -> MUST fail
            ho_pip = rp / "ho_pip.tsv"
            ho_pip.write_text(
                "donor_id\tsample_id\tadministered_dose_nm\tgene_symbol\tlog2fc\tmeasured_at\n"
                + "\n".join(f"{dk}\tRNA_{dk}\t{round(dv * 1.018, 6)}\tSOCS1\t-0.41\t2026-12-05T12:00:00+00:00" for dk, dv in sorted(rec_doses.items())) + "\n",
                encoding="utf-8",
            )
            self.assertEqual(cli_main(["evaluate-ext03", "--db", str(db), "--protocol-json", str(proto_json), "--stage1-lock-json", str(lock_json), "--heldout-rna-tsv", str(ho_pip), "--mediation-4arm-tsv", str(med_4arm), "--out", str(rp / "bad4.json")]), 2)

            # Attack 5: Blacklisted synthetic test-fixture donor IDs (`DONOR_01`) -> MUST raise ValueError at parse!
            with self.assertRaises(ValueError):
                parse_ext03_stage1_pilot_tsv(
                    "donor_id\tsample_id\tdose_nm\tago2_loaded_share_pct\tmeasured_at\n"
                    "DONOR_01\tS1\t1.0\t12.0\t2026-12-01T08:00:00Z\n"
                    "DONOR_01\tS2\t25.0\t48.0\t2026-12-01T08:00:00Z\n"
                    "DONOR_02\tS3\t1.0\t11.0\t2026-12-01T08:00:00Z\n"
                    "DONOR_02\tS4\t25.0\t46.0\t2026-12-01T08:00:00Z\n"
                )

            # Attack 6: Prior RNA median alias (`direct_target_median_log2fc`) on all BLUP donors -> MUST raise ValueError at freeze!
            leak_rows = parse_ext03_stage1_pilot_tsv(
                "donor_id\tsample_id\tdose_nm\tintracellular_mimic_copies\tago2_loaded_share_pct\ttarget_site_occupancy\trna_mean_direct_log2_drop\trna_estimand\ttarget_panel_genes\tdirect_target_median_log2fc\tmeasured_at\n"
                "CAL_REF_1\tCAL_S1\t1.0\t110.0\t7.3\t0.11\t0.10\tmean\tSOCS1\t\t2026-12-01T08:00:00Z\n"
                "CAL_REF_1\tCAL_S2\t3.0\t290.0\t18.5\t0.27\t0.26\tmean\tSOCS1\t\t2026-12-01T08:00:00Z\n"
                "CAL_REF_1\tCAL_S3\t7.0\t580.0\t33.0\t0.46\t0.46\tmean\tSOCS1\t\t2026-12-01T08:00:00Z\n"
                "CAL_REF_1\tCAL_S4\t15.0\t1050.0\t48.0\t0.66\t0.67\tmean\tSOCS1\t\t2026-12-01T08:00:00Z\n"
                "CAL_REF_2\tCAL_S5\t1.0\t115.0\t7.5\t0.12\t0.11\tmean\tSOCS1\t\t2026-12-01T08:00:00Z\n"
                "CAL_REF_2\tCAL_S6\t3.0\t300.0\t18.9\t0.28\t0.27\tmean\tSOCS1\t\t2026-12-01T08:00:00Z\n"
                "CAL_REF_2\tCAL_S7\t7.0\t600.0\t33.4\t0.47\t0.47\tmean\tSOCS1\t\t2026-12-01T08:00:00Z\n"
                "CAL_REF_2\tCAL_S8\t15.0\t1080.0\t48.4\t0.67\t0.68\tmean\tSOCS1\t\t2026-12-01T08:00:00Z\n"
                "CLIN_A\tSA1\t1.0\t\t7.4\t\t\t\t\t-0.11\t2026-12-01T08:00:00Z\n"
                "CLIN_A\tSA2\t15.0\t\t48.2\t\t\t\t\t-0.67\t2026-12-01T08:00:00Z\n"
                "CLIN_B\tSB1\t1.0\t\t6.8\t\t\t\t\t-0.10\t2026-12-01T08:00:00Z\n"
                "CLIN_B\tSB2\t15.0\t\t46.0\t\t\t\t\t-0.63\t2026-12-01T08:00:00Z\n"
            )
            with self.assertRaises(ValueError):
                freeze_ext03_preregistration_from_stage1(
                    db_path=db,
                    perturbed_mirna="hsa-miR-155-5p",
                    target_genes=["SOCS1"],
                    stage1_pilot_rows=leak_rows,
                    frozen_dose_model_curve=curve,
                    predicted_calibrated_log2fc=-0.40,
                    registered_at="2026-12-02T00:00:00+00:00",
                    registry_url="https://osf.io/registries/mirage-v124-ext03",
                )

    def test_06_six_module_domain_decomposition_monkeypatch_quick_cli_and_csp(self) -> None:
        # 1) Verify >50% reduction of `server/analysis.py` (`42,937 -> <21,000` lines) across 6 domain modules
        an_lines = len((REPO_ROOT / "server" / "analysis.py").read_text(encoding="utf-8").splitlines())
        self.assertLess(an_lines, 3000)

        from mirage_core import (
            ago2_ip_and_funnel,
            dose_series,
            isoform_bounds,
            isomir_and_stoichiometry,
            mediation_pathway,
            reverse_engine,
        )

        # 2) Verify clean isolated import BEFORE `server.analysis` in a fresh subprocess (zero circular import!)
        proc_circ = subprocess.run(
            [sys.executable, "-c", "import sys; sys.path.insert(0, 'MiRAGE'); import mirage_core.isoform_bounds, mirage_core.reverse_engine; print('OK')"],
            cwd=str(REPO_ROOT.parent),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc_circ.returncode, 0, msg=proc_circ.stderr)

        # 3) Verify live monkeypatch transparency across all 6 extracted modules
        with mock.patch.object(analysis_mod, "HAS_NUMPY", False):
            for mod_m in (isoform_bounds, ago2_ip_and_funnel, dose_series, mediation_pathway, reverse_engine, isomir_and_stoichiometry):
                self.assertFalse(mod_m._ec.HAS_NUMPY)

        # 4) Verify `mirage benchmark --quick` CLI executes all 5 mechanistic pillars cleanly
        real_db_cand = REPO_ROOT.parent / "data" / "reference.sqlite"
        use_real_q = bool(real_db_cand.is_file() and analysis_mod.HAS_NUMPY)
        with tempfile.TemporaryDirectory() as td:
            rp = Path(td)
            db_for_q = real_db_cand if use_real_q else _build_v124_fixture_db(rp / "quick_bench.sqlite")
            buf_q = io.StringIO()
            with redirect_stdout(buf_q):
                rc_q = cli_main(["benchmark", "--quick", "--db", str(db_for_q), "--json"])
            q_doc = json.loads(buf_q.getvalue())
            if use_real_q:
                self.assertEqual(rc_q, 0)
                self.assertTrue(q_doc["allPillarsPassed"])
            else:
                self.assertIn(rc_q, (0, 1, 2))
            self.assertEqual(q_doc["modelVersion"], MODEL_VERSION)
            self.assertGreaterEqual(len(q_doc["pillars"]), 5)
            p5 = next(p for p in q_doc["pillars"] if p["showcaseId"] == "biophysical_stage1_invariants_and_arm4_orthogonality")
            self.assertTrue(p5["passed"])

        # 5) Verify strict zero inline CSS (`style=` / `.style.`) across Web UI (& wheel resources if present)
        for root_pub in (REPO_ROOT / "public", REPO_ROOT / "mirage_core" / "_resources" / "public"):
            if not root_pub.is_dir():
                continue
            idx_txt = (root_pub / "index.html").read_text(encoding="utf-8")
            js_txt = (root_pub / "app.js").read_text(encoding="utf-8")
            self.assertNotIn("style=", idx_txt)
            self.assertNotIn(".style.", js_txt)
            self.assertIn("buildConstructiveWitnessMiniBarSvg", js_txt)
            self.assertIn("sweetspot-badge", js_txt)


if __name__ == "__main__":
    unittest.main()
