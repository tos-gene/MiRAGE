from __future__ import annotations

import base64
import csv
import gzip
import io
import json
import math
import os
import random
import sqlite3
import tempfile
import unittest
from pathlib import Path
from unittest import mock
from zipfile import ZipFile

from scripts.fetch_reference_data import (
    import_mirgenedb_compatibility,
    import_targetscan_families,
    import_targetscan_predictions,
    reset_mirna_reference,
    verify_targetscan_reference,
)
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
from server import analysis as analysis_mod
from server.analysis import (
    MODEL_VERSION,
    TPM_TOTAL,
    TOOL_NAME,
    apply_correction_for_data_b,
    build_mrna_profile_from_weights,
    calculate_matched_expression_rows,
    calibrate_mirna_weights_for_ago2,
    compute_correction_and_data_a,
    compute_reference_db_content_hash,
    compute_standard_average_precision,
    compute_tie_aware_roc_auc,
    compute_tie_aware_topk_metrics,
    discover_verified_isomir_catalog,
    effective_match_repression,
    is_targetscan_registered,
    largest_remainder_counts,
    load_candidates,
    normalize_weights_to_tpm,
    parse_baseline_rna_table,
    parse_mirna_path,
    parse_mirna_payload,
    parse_reads_zip_bytes,
    parse_rna_table_with_provenance,
    propagate_tf_cascade,
    ranked_molecule_stream,
    release_matching_effect,
    require_compatible_analysis_state,
    require_current_mirna_naming,
    run_analysis,
    run_option_isomir,
    run_option_mimic_dose_response,
    run_option_mirna_perturbation,
    run_option_reverse_mirage,
    run_option_stoichiometry_sensitivity,
    seed_family_members_for_mirna,
    simulate_expression_profile,
    stem_sister_arms_for_mirna,
    target_families_for_mirna,
    verify_5p_isomir_relationship,
)


TEST_SEQUENCE = "ACGTACGTACGTACGTACGT"
TEST_FASTQ = f"@read-1\n{TEST_SEQUENCE}\n+\n{'I' * len(TEST_SEQUENCE)}\n"


class BrandingTests(unittest.TestCase):
    def test_mirage_name_and_targetscan_attribution_are_published(self) -> None:
        self.assertEqual(
            TOOL_NAME,
            "MiRAGE:MicroRNA and RNA matching Algorithm for Global transcriptome evaluator",
        )
        root = Path(__file__).resolve().parents[1]
        html = (root / "public" / "index.html").read_text(encoding="utf-8")
        self.assertIn("<h1>MiRAGE</h1>", html)
        self.assertIn("MiRAGE uses", html)
        self.assertIn("TargetScan publication(s)", html)
        self.assertIn("https://www.targetscan.org/faqs.Release_8.html", html)
        self.assertIn('id="dataUseAcknowledged"', html)
        self.assertIn("not covered by that licence", html)
        self.assertIn('href="/data-use-notice.html"', html)
        # Verify GUI exposes 50% default Ago2 fraction, repression strength/mode, beta, high-res scaling, custom RNA-seq upload, and presets
        self.assertIn('<option value="0.5" selected>', html)
        self.assertIn('id="repressionStrength"', html)
        self.assertIn('id="repressionMode"', html)
        self.assertIn('id="ago2LoadingMode"', html)
        self.assertIn('id="rankCouplingBeta"', html)
        self.assertIn('id="baselineRnaFile"', html)
        self.assertIn('id="tfCascadeMode"', html)
        self.assertIn('id="doseResponseButton"', html)
        self.assertIn('id="reverseMirageForm"', html)
        self.assertIn('value="cooperative"', html)
        self.assertIn('value="12000"', html)
        self.assertIn('value="250000"', html)
        self.assertIn('id="optionPerturbFamily"', html)
        # Verify v1.0 Hybrid Bench-to-Informatics Studio controls & strict CSP cleanliness
        self.assertIn('id="simpleModeBtn"', html)
        self.assertIn('id="expertModeBtn"', html)
        self.assertIn('id="mirnaDropzone"', html)
        self.assertIn('id="baselineDropzone"', html)
        self.assertIn('id="observedDropzone"', html)
        self.assertIn('id="modalityCardGrid"', html)
        self.assertIn('id="vizBentoGrid"', html)
        self.assertIn('id="validationDesignerPanel"', html)
        self.assertIn('id="versionPill"', html)
        self.assertIn("v1.22.5", html)
        self.assertNotIn("v2.0.0", html)
        self.assertIn('value="paper_benchmark_v1_22_2"', html)
        self.assertIn('value="5nt_linear"', html)
        self.assertIn('id="mediationVerifyButton"', html)
        self.assertIn('id="postAgo2IpReplicateAggregationMode"', html)
        self.assertIn('id="reversePerturbationTimeframe"', html)
        self.assertIn('id="postAgo2IpDrawer"', html)
        self.assertIn('id="postAgo2IpSampleId"', html)
        self.assertIn('id="postAgo2IpCsvText"', html)
        self.assertIn('id="postBindingEfficacyMode"', html)
        self.assertIn('id="continuousSurvivalFormula"', html)
        self.assertIn('id="closeSiteInteractionMode"', html)
        self.assertIn('id="reverseEstimandMode"', html)
        self.assertIn('id="utrSequencesText"', html)
        self.assertIn('id="presetProfileSelect"', html)
        self.assertIn('id="presetTaskGuidanceNote"', html)
        self.assertIn('id="replicateDesignLiveSummary"', html)
        self.assertIn('id="originalSequenceInput"', html)
        self.assertIn('id="isomirASequenceInput"', html)
        self.assertIn('value="loading_competition_only"', html)
        self.assertIn('value="target_depletion_only"', html)
        self.assertIn('id="siteOverlapMode"', html)
        self.assertIn('id="utrIsoformProfilesText"', html)
        self.assertIn('id="observedEffectText"', html)
        self.assertIn('id="replicateMatrixText"', html)
        self.assertIn('id="replicateDesignText"', html)
        self.assertIn('id="isomirCandidateMode"', html)
        self.assertIn('id="experimentalSitesText"', html)
        self.assertNotIn("style=", html)
        js = (root / "public" / "app.js").read_text(encoding="utf-8")
        self.assertNotIn(".style.", js)
        self.assertNotIn('setAttribute("style"', js)
        css = (root / "public" / "styles.css").read_text(encoding="utf-8")
        self.assertIn("[hidden]", css)
        self.assertIn("@media (prefers-color-scheme: dark)", css)
        for preset in (
            "up_10x",
            "up_100x",
            "up_1000x",
            "mimic_5pct",
            "mimic_10pct",
            "mimic_15pct",
            "mimic_25pct",
            "mimic_35pct",
            "mimic_50pct",
            "lentiviral_oe",
            "crispr_ko",
            "crispr_all_loci_ko",
            "lna_antagomir",
            "tough_decoy",
            "cluster_ko",
            "cluster_oe",
            "down_0_1x",
            "down_0_01x",
            "down_0_001x",
            "down_ko",
        ):
            self.assertIn(f'value="{preset}"', html)
        notice = (root / "public" / "data-use-notice.html").read_text(encoding="utf-8")
        self.assertIn("does not automatically expire", notice)
        self.assertIn("NOT YET PROVIDED", notice)


class DataUseBoundaryTests(unittest.TestCase):
    def test_non_demo_analysis_requires_explicit_data_rights_acknowledgement(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, "authorized to analyze"):
                run_analysis(
                    Path(directory) / "not-opened.sqlite",
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "pastedText": "miRNA,expression\nhsa-miR-test-5p,1\n",
                    },
                    Path(directory) / "results",
                )

    def test_hct116_demo_requires_operator_opt_in_before_database_access(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            with mock.patch.dict(os.environ, {"MIRAGE_ENABLE_HCT116_DEMO": "0"}):
                with self.assertRaisesRegex(ValueError, "HCT116 SRA demo is disabled"):
                    run_analysis(
                        Path(directory) / "not-opened.sqlite",
                        {"demoInput": "HCT116_miRNA.fastq"},
                        Path(directory) / "results",
                    )

    def test_synthetic_end_to_end_exports_attribution_but_not_raw_targetscan_scores(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "reference.sqlite"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                conn.commit()
            finally:
                conn.close()

            result = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": (
                        "miRNA,expression\n"
                        "hsa-miR-demo-a-5p,42\n"
                        "hsa-miR-demo-b-5p,31\n"
                    ),
                    "options": {
                        "matchingMode": "stable_da",
                        "maxMirnaMolecules": 100,
                        "maxMrnaMolecules": 1000,
                        "activeMirnaFraction": 0.5,
                        "randomSeed": 7,
                    },
                },
                root / "results",
            )

            self.assertEqual(
                set(result["files"]),
                {
                    "data_a.csv",
                    "match_pairs.csv",
                    "normalized_mirna.csv",
                    "matching_diagnostics.csv",
                    "data_attribution.csv",
                },
            )
            self.assertEqual(result["summary"]["matchingDiagnostics"]["blocking_pairs"], 0)
            self.assertAlmostEqual(result["summary"]["dataATpmTotal"], TPM_TOTAL, places=3)

            job_root = root / "results" / result["jobId"]
            match_header = (job_root / "match_pairs.csv").read_text(encoding="utf-8").splitlines()[0]
            self.assertIn("mRNA_molecule_rank", match_header)
            self.assertIn("TargetScan_family", match_header)
            self.assertIn("TargetScan_candidate_rank", match_header)
            self.assertNotIn("context_score", match_header)
            self.assertNotIn("percentile", match_header)
            self.assertNotIn("PCT", match_header)
            attribution = (job_root / "data_attribution.csv").read_text(encoding="utf-8")
            self.assertIn("Synthetic demonstration fixture", attribution)
            self.assertIn("no TargetScan, HPA, TCGA, miRBase, or MirGeneDB records", attribution)
            self.assertNotIn("TargetScanHuman 8.0 default predictions", attribution)


def sequence_database() -> sqlite3.Connection:
    conn = sqlite3.connect(":memory:")
    conn.row_factory = sqlite3.Row
    conn.executescript(
        """
        CREATE TABLE mirna_catalog (
          canonical_name TEXT PRIMARY KEY,
          sequence TEXT
        );
        CREATE TABLE mirna_name_map (
          alias_key TEXT PRIMARY KEY,
          canonical_name TEXT NOT NULL
        );
        CREATE TABLE mirna_legacy_name_map (
          alias_key TEXT NOT NULL,
          canonical_name TEXT NOT NULL,
          original_alias TEXT NOT NULL,
          source TEXT NOT NULL,
          PRIMARY KEY (alias_key, canonical_name)
        );
        CREATE TABLE mirna_sequence_map (
          sequence TEXT NOT NULL,
          canonical_name TEXT NOT NULL,
          source TEXT NOT NULL,
          PRIMARY KEY (sequence, canonical_name, source)
        );
        """
    )
    conn.execute(
        "INSERT INTO mirna_catalog (canonical_name, sequence) VALUES (?, ?)",
        ("hsa-miR-test-5p", TEST_SEQUENCE),
    )
    conn.execute(
        "INSERT INTO mirna_name_map (alias_key, canonical_name) VALUES (?, ?)",
        ("hsa-mir-test-5p", "hsa-miR-test-5p"),
    )
    conn.execute(
        "INSERT INTO mirna_sequence_map (sequence, canonical_name, source) VALUES (?, ?, ?)",
        (TEST_SEQUENCE, "hsa-miR-test-5p", "test miRBase sequence"),
    )
    return conn


class SequenceInputTests(unittest.TestCase):
    def test_inline_gzip_fastq_maps_to_mirbase_name(self) -> None:
        conn = sequence_database()
        try:
            result = parse_mirna_payload(
                conn,
                {
                    "fileName": "sample.fastq.gz",
                    "fileContentBase64": base64.b64encode(gzip.compress(TEST_FASTQ.encode())).decode(),
                },
            )
        finally:
            conn.close()

        self.assertEqual(result.input_format, "FASTQ")
        self.assertEqual(result.rows[0].canonical_name, "hsa-miR-test-5p")
        self.assertEqual(result.rows[0].value, 1.0)

    def test_streamed_gzip_fastq_path_maps_without_extraction(self) -> None:
        conn = sequence_database()
        try:
            with tempfile.TemporaryDirectory() as directory:
                path = Path(directory) / "sample.fastq.gz"
                path.write_bytes(gzip.compress((TEST_FASTQ * 2).encode()))
                result = parse_mirna_path(conn, path, "sample.fastq.gz")
        finally:
            conn.close()

        self.assertEqual(result.rows[0].canonical_name, "hsa-miR-test-5p")
        self.assertEqual(result.rows[0].value, 2.0)
        self.assertEqual(result.source_label, "sample.fastq.gz")

    def test_zip_archive_accepts_fastq_members(self) -> None:
        raw = io.BytesIO()
        with ZipFile(raw, "w") as archive:
            archive.writestr("reads/sample.fastq", TEST_FASTQ)

        conn = sequence_database()
        try:
            result = parse_reads_zip_bytes(conn, raw.getvalue(), "sample-fastq.zip")
        finally:
            conn.close()

        self.assertEqual(result.rows[0].canonical_name, "hsa-miR-test-5p")
        self.assertEqual(result.rows[0].value, 1.0)
        self.assertIn("0 FASTA and 1 FASTQ", result.warnings[0])

    def test_sequence_shared_by_mirbase_ids_is_split_without_count_loss(self) -> None:
        conn = sequence_database()
        try:
            conn.execute(
                "INSERT INTO mirna_catalog (canonical_name, sequence) VALUES (?, ?)",
                ("hsa-miR-test-b-5p", TEST_SEQUENCE),
            )
            conn.execute(
                "INSERT INTO mirna_sequence_map (sequence, canonical_name, source) VALUES (?, ?, ?)",
                (TEST_SEQUENCE, "hsa-miR-test-b-5p", "test miRBase sequence"),
            )
            result = parse_mirna_payload(conn, {"fileName": "sample.fastq", "fileText": TEST_FASTQ})
        finally:
            conn.close()

        self.assertEqual({row.value for row in result.rows}, {0.5})
        self.assertEqual(sum(row.value for row in result.rows), 1.0)
        self.assertTrue(any("multiple miRBase IDs" in warning for warning in result.warnings))


class MiRBaseNameNormalizationTests(unittest.TestCase):
    def test_legacy_analysis_state_requires_rerun(self) -> None:
        with self.assertRaisesRegex(ValueError, "legacy MirGeneDB naming scheme"):
            require_current_mirna_naming({"mirnaWeights": {"Hsa-Mir-21_5p": 1}})
        with self.assertRaisesRegex(ValueError, "correction parameter R"):
            require_current_mirna_naming({"mirnaNamingScheme": "miRBase/TargetScanHuman-8.0"})
        require_current_mirna_naming(
            {
                "mirnaNamingScheme": "miRBase/TargetScanHuman-8.0",
                "correctionR": {"DEMO_GENE_01": 1.1},
            }
        )

    def test_mirgenedb_spelling_and_mirbase_spelling_converge(self) -> None:
        conn = sequence_database()
        try:
            result = parse_mirna_payload(
                conn,
                {
                    "pastedText": (
                        "miRNA,expression\n"
                        "Hsa-Mir-Test_5p,3\n"
                        "hsa-miR-test-5p,7\n"
                        "HSA-MIR-TEST-5P,2\n"
                    )
                },
            )
        finally:
            conn.close()

        self.assertEqual({row.canonical_name for row in result.rows}, {"hsa-miR-test-5p"})
        self.assertEqual(sum(row.value for row in result.rows), 12.0)
        self.assertFalse(result.warnings)

    def test_nonhuman_or_unknown_name_is_skipped(self) -> None:
        conn = sequence_database()
        try:
            result = parse_mirna_payload(
                conn,
                {
                    "pastedText": (
                        "miRNA,expression\n"
                        "mmu-miR-test-5p,3\n"
                        "hsa-miR-test-5p,7\n"
                    )
                },
            )
        finally:
            conn.close()

        self.assertEqual(
            [(row.canonical_name, row.value) for row in result.rows],
            [("hsa-miR-test-5p", 7.0)],
        )
        self.assertTrue(any("was skipped" in warning for warning in result.warnings))

    def test_ambiguous_legacy_name_is_split_across_mirbase_ids(self) -> None:
        conn = sequence_database()
        try:
            conn.execute(
                "INSERT INTO mirna_catalog (canonical_name, sequence) VALUES (?, ?)",
                ("hsa-miR-test-b-5p", "TTTTTTTTTTTTTTTTTTTT"),
            )
            conn.executemany(
                """
                INSERT INTO mirna_legacy_name_map(
                  alias_key, canonical_name, original_alias, source
                ) VALUES (?, ?, ?, ?)
                """,
                [
                    ("hsa-mir-legacy-5p", "hsa-miR-test-5p", "Hsa-Mir-Legacy_5p", "test"),
                    ("hsa-mir-legacy-5p", "hsa-miR-test-b-5p", "Hsa-Mir-Legacy_5p", "test"),
                ],
            )
            result = parse_mirna_payload(
                conn,
                {"pastedText": "miRNA,expression\nHsa-Mir-Legacy_5p,10\n"},
            )
        finally:
            conn.close()

        self.assertEqual([row.value for row in result.rows], [5.0, 5.0])
        self.assertEqual(
            {row.canonical_name for row in result.rows},
            {"hsa-miR-test-5p", "hsa-miR-test-b-5p"},
        )
        self.assertTrue(any("split equally" in warning for warning in result.warnings))


class TargetScanMiRBaseIntegrationTests(unittest.TestCase):
    FAMILY_HEADER = (
        "miR family\tSeed+m8\tSpecies ID\tMiRBase ID\tMature sequence\t"
        "Family Conservation?\tMiRBase Accession\n"
    )
    PREDICTION_HEADER = (
        "Gene ID\tGene Symbol\tTranscript ID\tGene Tax ID\tmiRNA\tSite Type\t"
        "UTR_start\tUTR end\tcontext++ score\tcontext++ score percentile\t"
        "weighted context++ score\tweighted context++ score percentile\t"
        "Predicted relative KD\n"
    )

    def setUp(self) -> None:
        self.directory = tempfile.TemporaryDirectory()
        self.root = Path(self.directory.name)
        self.conn = sqlite3.connect(":memory:")
        self.conn.row_factory = sqlite3.Row
        schema = Path(__file__).resolve().parents[1] / "sql" / "schema.sql"
        self.conn.executescript(schema.read_text(encoding="utf-8"))

        family_text = self.FAMILY_HEADER + "".join(
            [
                "demo-family-a\tCGUACGU\t9606\thsa-miR-test-a-5p\tACGUACGUACGUACGUACGUAC\t0\tTEST000001\n",
                "demo-family-a\tCGUACGU\t9606\thsa-miR-test-a2-5p\tACGUACGUACGUACGUACGUAA\t0\tTEST000005\n",
                "demo-family-b\tCAUGCAU\t9606\thsa-miR-test-b-3p\tUGCAUGCAUGCAUGCAUGCAUG\t0\tTEST000002\n",
                "demo-family-c\tCCGGUUA\t9606\thsa-miR-test-c-5p\tAACCGGUUAACCGGUUAACCGG\t0\tTEST000003\n",
                "demo-family-a\tCGUACGU\t10090\tmmu-miR-test-a-5p\tACGUACGUACGUACGUACGUAC\t0\tTEST000004\n",
            ]
        )
        # DEMO_GENE_MULTI has two binding sites on the same transcript (-0.35 + -0.30 = -0.65)
        # shared by two members of demo-family-a; family members must NOT be summed together.
        # DEMO_GENE_SINGLE has higher TPM rank (1) but weaker single-site score (-0.40).
        prediction_text = self.PREDICTION_HEADER + "".join(
            [
                "TESTGENE1\tDEMO_GENE_SINGLE\tTESTTX1\t9606\thsa-miR-test-a-5p\t8mer\t1\t8\t-0.40\t98\t-0.40\t97\t-3.0\n",
                "TESTGENE2\tDEMO_GENE_MULTI\tTESTTX2\t9606\thsa-miR-test-a-5p\t8mer\t10\t17\t-0.35\t96\t-0.35\t95\t-2.5\n",
                "TESTGENE2\tDEMO_GENE_MULTI\tTESTTX2\t9606\thsa-miR-test-a-5p\t7mer-m8\t50\t57\t-0.30\t94\t-0.30\t93\t-2.2\n",
                "TESTGENE2\tDEMO_GENE_MULTI\tTESTTX2\t9606\thsa-miR-test-a2-5p\t8mer\t10\t17\t-0.34\t96\t-0.34\t95\t-2.5\n",
                "TESTGENE2\tDEMO_GENE_MULTI\tTESTTX2\t9606\thsa-miR-test-a2-5p\t7mer-m8\t50\t57\t-0.30\t94\t-0.30\t93\t-2.2\n",
                "TESTMOUSE1\tDemoGene01\tTESTMOUSETX1\t10090\tmmu-miR-test-a-5p\t8mer\t1\t8\t-0.40\t98\t-0.35\t97\t-3.0\n",
            ]
        )
        with ZipFile(self.root / "targetscan_mir_family_info.txt.zip", "w") as archive:
            archive.writestr("miR_Family_Info.txt", family_text)
        with ZipFile(self.root / "targetscan_context_scores.txt.zip", "w") as archive:
            archive.writestr("Predicted_Targets_Context_Scores.default_predictions.txt", prediction_text)

    def tearDown(self) -> None:
        self.conn.close()
        self.directory.cleanup()

    def test_multisite_sum_is_primary_priority_without_family_double_counting(self) -> None:
        import_targetscan_families(self.conn, self.root, force=False)
        import_targetscan_predictions(self.conn, self.root, force=False)
        stats = verify_targetscan_reference(self.conn)

        self.assertEqual(stats["matchable_mirnas"], 2)
        multi_row = self.conn.execute(
            "SELECT weighted_context_score, site_count FROM target_prediction WHERE gene_symbol = 'DEMO_GENE_MULTI'"
        ).fetchone()
        self.assertAlmostEqual(multi_row["weighted_context_score"], -0.65, places=6)
        self.assertEqual(multi_row["site_count"], 2)

        # Even when DEMO_GENE_SINGLE has higher mRNA rank (1) than DEMO_GENE_MULTI (2),
        # cumulative multi-site TargetScan score (-0.65 vs -0.40) ranks DEMO_GENE_MULTI first.
        candidates = load_candidates(
            self.conn,
            "hsa-miR-test-a-5p",
            {"DEMO_GENE_SINGLE": 1, "DEMO_GENE_MULTI": 2},
        )
        self.assertEqual(
            [item.gene_symbol for item in candidates],
            ["DEMO_GENE_MULTI", "DEMO_GENE_SINGLE"],
        )
        self.assertTrue(is_targetscan_registered(self.conn, "hsa-miR-test-a-5p"))
        self.assertFalse(is_targetscan_registered(self.conn, "hsa-miR-test-b-3p"))

    def test_reference_replacement_removes_legacy_canonical_rows(self) -> None:
        self.conn.execute(
            "INSERT INTO mirna_catalog(canonical_name, sequence, source) VALUES (?, ?, ?)",
            ("Hsa-Mir-Old_5p", TEST_SEQUENCE, "MirGeneDB 3.0"),
        )
        reset_mirna_reference(self.conn)
        import_targetscan_families(self.conn, self.root, force=False)

        self.assertEqual(
            self.conn.execute(
                "SELECT COUNT(*) FROM mirna_catalog WHERE canonical_name GLOB 'Hsa-*'"
            ).fetchone()[0],
            0,
        )

    def test_mirgenedb_gene_name_becomes_mirbase_compatibility_alias(self) -> None:
        import_targetscan_families(self.conn, self.root, force=False)
        (self.root / "mirgenedb_hsa_mature.fa").write_text(
            ">Hsa-Mir-Test-C_5p\nAACCGGUUAACCGGUUAACCGG\n",
            encoding="utf-8",
        )
        import_mirgenedb_compatibility(self.conn, self.root, force=False)

        mapped = self.conn.execute(
            """
            SELECT canonical_name
            FROM mirna_legacy_name_map
            WHERE alias_key = 'hsa-mir-test-c-5p'
            """
        ).fetchall()
        self.assertEqual([row[0] for row in mapped], ["hsa-miR-test-c-5p"])
        result = parse_mirna_payload(
            self.conn,
            {"pastedText": "miRNA,expression\nHsa-Mir-Test-C_5p,9\n"},
        )
        self.assertEqual(
            [(row.canonical_name, row.value) for row in result.rows],
            [("hsa-miR-test-c-5p", 9.0)],
        )


class SpecificationModelTests(unittest.TestCase):
    def test_minimum_positive_allocation_helper_preserves_requested_total(self) -> None:
        weights = {"high": 1000.0, **{f"low-{index}": 0.001 for index in range(400)}}
        counts = largest_remainder_counts(weights, 10_000, min_positive=True)
        self.assertEqual(sum(counts.values()), 10_000)
        self.assertTrue(all(count >= 1 for count in counts.values()))

    def test_dynamic_per_molecule_ranking_places_last_molecule_of_top_gene_in_bottom_tier(self) -> None:
        stream = ranked_molecule_stream({"TOP": 5, "MID": 3, "LOW": 1}, seed=11)
        self.assertEqual(len(stream), 9)
        # First molecule of TOP is rank 1 (index 0), while its last molecule is in the bottom 3 (remaining=1 tier)
        self.assertEqual(stream[0], "TOP")
        last_top_index = max(idx for idx, name in enumerate(stream) if name == "TOP")
        self.assertGreaterEqual(last_top_index, 6)

        profile, _ = build_mrna_profile_from_weights({"TOP_GENE": 500.0, "MID_GENE": 300.0, "LOW_GENE": 200.0}, 10, seed=11)
        self.assertEqual(profile["TOP_GENE"]["molecule_ids"][0], 0)
        self.assertGreaterEqual(profile["TOP_GENE"]["molecule_ids"][-1], 7)

    def test_correction_parameter_r_restores_data_a_and_preserves_identity_for_data_b(self) -> None:
        weights = {"HIGH": 900.0, "MID": 99.85, "LOW": 0.15}
        expected_tpm = normalize_weights_to_tpm(weights, TPM_TOTAL)
        # At total=1000 molecules, LOW has 0.15 baseline units; if rounded or matched, proportional depletion never goes negative
        profile, _ = build_mrna_profile_from_weights(weights, 1000, seed=3)
        profile["HIGH"]["matched"] = 80
        profile["MID"]["matched"] = 40

        matched_rows, _ = calculate_matched_expression_rows(profile, repression_strength=0.8)
        data_a_rows, correction_r, data_a_map, summary = compute_correction_and_data_a(matched_rows)
        self.assertLess(summary["dataAMaxAbsTpmDifference"], 1e-8)
        for gene, tpm in expected_tpm.items():
            self.assertAlmostEqual(data_a_map[gene], tpm, places=6)

        # Backward-compatible wrapper check
        compat_rows, compat_summary = release_matching_effect(matched_rows)
        self.assertEqual(len(compat_rows), len(data_a_rows))
        self.assertLess(compat_summary["deltaData1MaxAbsTpmDifference"], 1e-8)

        # Identity check: applying R_g when Step-2 matching equals Step-1 matching yields Data B == Data A (0 changed genes)
        data_b_rows, changed_1_5x, changed_2_0x, data_b_map = apply_correction_for_data_b(
            matched_rows,
            correction_r,
            data_a_map,
        )
        self.assertEqual(len(changed_1_5x), 0)
        self.assertEqual(len(changed_2_0x), 0)
        for gene in expected_tpm:
            self.assertAlmostEqual(data_b_map[gene], data_a_map[gene], places=6)
        self.assertEqual(len(data_b_rows), 3)

    def test_upregulation_and_downregulation_presets_and_non_duplicated_csv_exports(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "reference.sqlite"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                conn.commit()
            finally:
                conn.close()

            results_dir = root / "results"
            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": (
                        "miRNA,expression\n"
                        "hsa-miR-demo-a-5p,60\n"
                        "hsa-miR-demo-b-5p,40\n"
                    ),
                    "options": {
                        "matchingMode": "stable_da",
                        "ago2LoadingMode": "linear",
                        "maxMirnaMolecules": 400,
                        "maxMrnaMolecules": 1000,
                        "activeMirnaFraction": 0.5,
                        "repressionStrength": 0.8,
                        "randomSeed": 42,
                    },
                },
                results_dir,
            )
            job_id = base["jobId"]

            # 1. Strong upregulation of demo-c-3p (absent in input -> uses min positive * 1000) represses its target DEMO_GENE_07
            up_res = run_option_mirna_perturbation(
                db,
                {"jobId": job_id, "mirna": "hsa-miR-demo-c-3p", "effect": "up_1000x"},
                results_dir,
            )
            self.assertGreater(up_res["summary"]["changed1_5x"], 0)
            self.assertGreater(up_res["summary"]["changed2x"], 0)
            down_targets = {row["Gene_Symbol"]: row for row in up_res["topChanges"] if row["direction"] == "down"}
            self.assertIn("DEMO_GENE_07", down_targets)

            # Verify CSV files have unique Gene_Symbol rows (no duplicate threshold rows)
            csv_1_5_path = results_dir / job_id / Path(up_res["files"]["changed1_5x"]).name
            with csv_1_5_path.open("r", encoding="utf-8") as handle:
                genes_1_5 = [row["Gene_Symbol"] for row in csv.DictReader(handle)]
            self.assertEqual(len(genes_1_5), len(set(genes_1_5)))

            # 2. Knockout (down_ko) of abundant demo-a-5p de-represses its primary multi-site target DEMO_GENE_01 (direction == 'up')
            ko_res = run_option_mirna_perturbation(
                db,
                {"jobId": job_id, "mirna": "hsa-miR-demo-a-5p", "effect": "down_ko"},
                results_dir,
            )
            up_targets = {row["Gene_Symbol"]: row for row in ko_res["topChanges"] if row["direction"] == "up"}
            self.assertIn("DEMO_GENE_01", up_targets)
            self.assertGreaterEqual(float(up_targets["DEMO_GENE_01"]["fold_change"]), 2.0)

            # 3. Downregulating a miRNA that was already 0 in input leaves profile unchanged (0 changed genes)
            absent_down = run_option_mirna_perturbation(
                db,
                {"jobId": job_id, "mirna": "hsa-miR-demo-d-5p", "effect": "down_0_01x"},
                results_dir,
            )
            self.assertEqual(absent_down["summary"]["changed1_5x"], 0)
            self.assertTrue(any("zero expression" in w for w in absent_down["warnings"]))

            # 4. Deterministic seed check: re-running KO produces identical summary and fold changes
            ko_res_repeat = run_option_mirna_perturbation(
                db,
                {"jobId": job_id, "mirna": "hsa-miR-demo-a-5p", "effect": "down_ko"},
                results_dir,
            )
            self.assertEqual(ko_res["topChanges"], ko_res_repeat["topChanges"])

            # 5. 5' isomiR option enforces same-precursor 5' cleavage shift and runs cleanly on .1/.2 pair
            with self.assertRaises(ValueError):
                run_option_isomir(
                    db,
                    {
                        "jobId": job_id,
                        "originalMirna": "hsa-miR-demo-a-5p",
                        "isomirA": "hsa-miR-demo-b-5p",
                        "isomirAPercent": 20,
                        "isomirB": "hsa-miR-demo-c-3p",
                        "isomirBPercent": 20,
                    },
                    results_dir,
                )
            iso_res = run_option_isomir(
                db,
                {
                    "jobId": job_id,
                    "originalMirna": "hsa-miR-demo-iso-3p.1",
                    "isomirA": "hsa-miR-demo-iso-3p.2",
                    "isomirAPercent": 20,
                },
                results_dir,
            )
            self.assertEqual(iso_res["status"], "completed")
            self.assertIsNone(iso_res["isomirB"])

    def test_mimic_occupancy_overcomes_deep_sequencing_dilution(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "reference.sqlite"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                conn.commit()
            finally:
                conn.close()

            results_dir = root / "results"
            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": (
                        "miRNA,expression\n"
                        "hsa-miR-demo-a-5p,1000000\n"
                        "hsa-miR-demo-b-5p,1\n"
                    ),
                    "options": {
                        "matchingMode": "stable_da",
                        "ago2LoadingMode": "linear",
                        "maxMirnaMolecules": 400,
                        "maxMrnaMolecules": 1000,
                        "activeMirnaFraction": 0.5,
                        "repressionStrength": 0.8,
                        "randomSeed": 42,
                    },
                },
                results_dir,
            )
            job_id = base["jobId"]

            # Fold x100 on absent demo-c-3p gives 1 * 100 / 1,000,101 (~0.01%), allocating 0 virtual molecules
            fold_res = run_option_mirna_perturbation(
                db,
                {"jobId": job_id, "mirna": "hsa-miR-demo-c-3p", "effect": "up_100x"},
                results_dir,
            )
            self.assertEqual(fold_res["summary"]["changed1_5x"], 0)
            self.assertLess(fold_res["postPerturbationPoolShare"], 0.001)

            # Exogenous mimic 35% occupancy reaches exact 0.35 share and strongly represses DEMO_GENE_07
            mimic_res = run_option_mirna_perturbation(
                db,
                {"jobId": job_id, "mirna": "hsa-miR-demo-c-3p", "effect": "mimic_35pct"},
                results_dir,
            )
            self.assertEqual(mimic_res["mode"], "mimic_occupancy")
            self.assertAlmostEqual(mimic_res["postPerturbationPoolShare"], 0.35, places=5)
            down_targets = {row["Gene_Symbol"]: row for row in mimic_res["topChanges"] if row["direction"] == "down"}
            self.assertIn("DEMO_GENE_07", down_targets)
            self.assertGreaterEqual(float(down_targets["DEMO_GENE_07"]["fold_change"]), 2.0)

    def test_seed_family_simultaneous_perturbation_and_paralog_compensation(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "reference.sqlite"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                add_mirna(conn, "hsa-miR-demo-a2-5p", "ACGUACGUACGUACGUACGUAA", ["miR-demo-a2-5p"])
                add_family(conn, "hsa-miR-demo-a2-5p", "demo-family-a")
                conn.commit()
                fams, members = seed_family_members_for_mirna(conn, "hsa-miR-demo-a-5p")
                self.assertEqual(fams, ["demo-family-a"])
                self.assertEqual(members, ["hsa-miR-demo-a-5p", "hsa-miR-demo-a2-5p"])
            finally:
                conn.close()

            results_dir = root / "results"
            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": (
                        "miRNA,expression\n"
                        "hsa-miR-demo-a-5p,50\n"
                        "hsa-miR-demo-a2-5p,50\n"
                        "hsa-miR-demo-b-5p,10\n"
                    ),
                    "options": {
                        "matchingMode": "stable_da",
                        "ago2LoadingMode": "linear",
                        "maxMirnaMolecules": 400,
                        "maxMrnaMolecules": 1000,
                        "activeMirnaFraction": 0.5,
                        "repressionStrength": 0.8,
                        "randomSeed": 42,
                    },
                },
                results_dir,
            )
            job_id = base["jobId"]

            # 1. Single-isoform KO leaves sibling demo-a2-5p intact -> compensates DEMO_GENE_01 repression + warns
            single_ko = run_option_mirna_perturbation(
                db,
                {"jobId": job_id, "mirna": "hsa-miR-demo-a-5p", "effect": "down_ko", "perturbFamily": False},
                results_dir,
            )
            self.assertFalse(single_ko["perturbFamily"])
            self.assertEqual(single_ko["perturbedMirnas"], ["hsa-miR-demo-a-5p"])
            self.assertTrue(any("sibling miRNA" in w for w in single_ko["warnings"]))
            single_up = {row["Gene_Symbol"] for row in single_ko["topChanges"] if row["direction"] == "up"}
            self.assertNotIn("DEMO_GENE_01", single_up)

            # 2. Seed-family simultaneous KO suppresses both demo-a-5p and demo-a2-5p -> de-represses DEMO_GENE_01
            family_ko = run_option_mirna_perturbation(
                db,
                {"jobId": job_id, "mirna": "hsa-miR-demo-a-5p", "effect": "down_ko", "perturbFamily": True},
                results_dir,
            )
            self.assertTrue(family_ko["perturbFamily"])
            self.assertEqual(family_ko["perturbedMirnas"], ["hsa-miR-demo-a-5p", "hsa-miR-demo-a2-5p"])
            self.assertIn("_family_", family_ko["files"]["changed1_5x"])
            family_up = {row["Gene_Symbol"]: row for row in family_ko["topChanges"] if row["direction"] == "up"}
            self.assertIn("DEMO_GENE_01", family_up)
            self.assertGreaterEqual(float(family_up["DEMO_GENE_01"]["fold_change"]), 2.0)

    def test_unchanged_molecule_genes_have_zero_compositional_drift_and_rounding_noise(self) -> None:
        # G1 (50% of transcriptome) is 80%-repressed in Data A (R=5x) and completely released in Data B.
        # Untouched non-targets G2..G5 have 0 matches in both Data A and Data B:
        # without compositional drift removal, G2..G5 would drop to ~0.55x (1.8x false-positive 'down' DEGs)!
        weights = {"G1": 500.0, "G2": 200.0, "G3": 150.0, "G4": 100.0, "G5": 50.0}
        profile_a, _ = build_mrna_profile_from_weights(weights, 1000, seed=9)
        profile_a["G1"]["matched"] = profile_a["G1"]["virtual_count"]
        rows_a, sum_a = calculate_matched_expression_rows(profile_a, repression_strength=0.8)
        _, corr_r, data_a_map, _ = compute_correction_and_data_a(rows_a)
        matched_a = {str(r["Gene_Symbol"]): int(r["matched_molecules"]) for r in rows_a}

        profile_b, _ = build_mrna_profile_from_weights(weights, 1000, seed=9)
        profile_b["G1"]["matched"] = 0  # complete de-repression of G1
        rows_b, _ = calculate_matched_expression_rows(profile_b, repression_strength=0.8)

        data_b_rows, changed_1_5x, changed_2_0x, data_b_map = apply_correction_for_data_b(
            rows_b,
            corr_r,
            data_a_map,
            matched_data_a=matched_a,
            corrected_virtual_mrna_a=sum_a["matchedVirtualMrnaMolecules"],
        )
        self.assertAlmostEqual(sum(data_b_map.values()), TPM_TOTAL, places=6)

        by_gene = {row["Gene_Symbol"]: row for row in data_b_rows}
        # G1 recovers its exact 5.0x de-repression
        self.assertEqual(by_gene["G1"]["direction"], "up")
        self.assertAlmostEqual(float(by_gene["G1"]["fold_change"]), 5.0, places=6)

        # Untouched genes G2..G5 have exact fold_change=1.0, log2_fold_change=0.0, and zero false-positive DEGs
        for untouched in ("G2", "G3", "G4", "G5"):
            self.assertEqual(by_gene[untouched]["direction"], "unchanged")
            self.assertEqual(by_gene[untouched]["fold_change"], 1.0)
            self.assertEqual(by_gene[untouched]["log2_fold_change"], 0.0)
        self.assertEqual([r["Gene_Symbol"] for r in changed_1_5x], ["G1"])
        self.assertEqual([r["Gene_Symbol"] for r in changed_2_0x], ["G1"])

    def _build_custom_db(self, db: Path) -> None:
        conn = sqlite3.connect(db)
        try:
            apply_schema(conn)
            seed_tissues(conn)
            seed_demo_data(conn)
            add_mirna(conn, "hsa-miR-custom-1p", "ACGUACGUACGUACGUACGUCC", ["miR-custom-1p"])
            add_family(conn, "hsa-miR-custom-1p", "custom-family-1")
            add_mirna(conn, "hsa-miR-custom-2p", "UGCAUGCAUGCAUGCAUGCAUU", ["miR-custom-2p"])
            add_family(conn, "hsa-miR-custom-2p", "custom-family-2")
            add_prediction(conn, "custom-family-1", "GENE_MULTI", -0.90, 99, 3)
            add_prediction(conn, "custom-family-1", "GENE_SINGLE", -0.80, 96, 1)
            add_prediction(conn, "custom-family-1", "GENE_WEAK", -0.05, 60, 1)
            add_prediction(conn, "custom-family-2", "DEMO_GENE_05", -0.55, 92, 2)
            conn.commit()
        finally:
            conn.close()

    def test_coupled_utility_beta_spills_ago2_across_secondary_targets_while_preserving_stability(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            db = Path(directory) / "coupled.sqlite"
            results_dir = Path(directory) / "results"
            self._build_custom_db(db)

            # In _build_custom_db, hsa-miR-custom-1p targets GENE_MULTI (CWCS=-0.90) and GENE_SINGLE (CWCS=-0.80).
            # Give both genes 500 virtual molecules each, with 400 active miRNA molecules (800 total * 0.5).
            custom_tpm = {"GENE_MULTI": 500_000.0, "GENE_SINGLE": 500_000.0}

            lex_res = run_analysis(
                db,
                {
                    "inputType": "ngs",
                    "tissue": "liver",
                    "condition": "normal",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-custom-1p,100\n",
                    "customBaselineTpm": custom_tpm,
                    "options": {
                        "matchingMode": "stable_da",
                        "maxMirnaMolecules": 800,
                        "maxMrnaMolecules": 1000,
                        "activeMirnaFraction": 0.5,
                        "repressionStrength": 0.8,
                        "repressionMode": "fixed",
                        "rankCouplingBeta": 0.0,
                        "randomSeed": 42,
                    },
                },
                results_dir,
            )
            lex_matched = {
                row["Gene_Symbol"]: int(row["matched_molecules"])
                for row in lex_res["topMatchedGenes"]
            }
            self.assertEqual(lex_res["summary"]["matchingDiagnostics"]["blocking_pairs"], 0)
            # Under strict lexicographic preference (beta=0), all 400 active molecules saturate GENE_MULTI first!
            self.assertEqual(lex_matched.get("GENE_MULTI", 0), 400)
            self.assertEqual(lex_matched.get("GENE_SINGLE", 0), 0)

            coupled_res = run_analysis(
                db,
                {
                    "inputType": "ngs",
                    "tissue": "liver",
                    "condition": "normal",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-custom-1p,100\n",
                    "customBaselineTpm": custom_tpm,
                    "options": {
                        "matchingMode": "stable_da",
                        "maxMirnaMolecules": 800,
                        "maxMrnaMolecules": 1000,
                        "activeMirnaFraction": 0.5,
                        "repressionStrength": 0.8,
                        "repressionMode": "fixed",
                        "rankCouplingBeta": 1.5,
                        "randomSeed": 42,
                    },
                },
                results_dir,
            )
            coupled_matched = {
                row["Gene_Symbol"]: int(row["matched_molecules"])
                for row in coupled_res["topMatchedGenes"]
            }
            self.assertEqual(coupled_res["summary"]["matchingDiagnostics"]["blocking_pairs"], 0)
            # Under coupled mass-action utility (beta=1.5), marginal saturation of GENE_MULTI spills Ago2 onto GENE_SINGLE!
            self.assertGreater(coupled_matched.get("GENE_MULTI", 0), 0)
            self.assertGreater(coupled_matched.get("GENE_SINGLE", 0), 0)
            self.assertEqual(
                coupled_matched.get("GENE_MULTI", 0) + coupled_matched.get("GENE_SINGLE", 0),
                400,
            )

    def test_variable_repression_scales_with_targetscan_cumulative_affinity_and_preserves_data_a(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            db = Path(directory) / "var_rep.sqlite"
            results_dir = Path(directory) / "results"
            self._build_custom_db(db)
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                cands = load_candidates(conn, "hsa-miR-custom-1p", {"GENE_MULTI": 1, "GENE_WEAK": 2})
            finally:
                conn.close()
            by_gene = {c.gene_symbol: c for c in cands}
            eff_strong = effective_match_repression(by_gene["GENE_MULTI"], 0.8, "variable")
            eff_weak = effective_match_repression(by_gene["GENE_WEAK"], 0.8, "variable")
            eff_fixed = effective_match_repression(by_gene["GENE_WEAK"], 0.8, "fixed")

            self.assertGreater(eff_strong, eff_weak)
            self.assertGreater(eff_strong, 0.70)
            self.assertLess(eff_weak, 0.35)
            self.assertAlmostEqual(eff_fixed, 0.8, places=6)

            base = run_analysis(
                db,
                {
                    "inputType": "ngs",
                    "tissue": "liver",
                    "condition": "normal",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-demo-a-5p,80\nhsa-miR-custom-2p,20\n",
                    "options": {
                        "matchingMode": "stable_da",
                        "maxMirnaMolecules": 200,
                        "maxMrnaMolecules": 1000,
                        "activeMirnaFraction": 0.5,
                        "repressionStrength": 0.8,
                        "repressionMode": "variable",
                        "rankCouplingBeta": 1.5,
                        "randomSeed": 42,
                    },
                },
                results_dir,
            )
            self.assertEqual(base["summary"]["repressionMode"], "variable")
            self.assertAlmostEqual(base["summary"]["dataAMaxAbsTpmDifference"], 0.0, places=6)

            pert = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-demo-a-5p", "effect": "mimic_35pct"},
                results_dir,
            )
            self.assertEqual(pert["repressionMode"], "variable")
            self.assertAlmostEqual(pert["summary"]["dataBTpmTotal"], TPM_TOTAL, places=5)

    def test_custom_control_rnaseq_upload_overrides_tissue_profile_in_analysis(self) -> None:
        raw_tsv = (
            "gene_id\ttpm\n"
            "ENSG00000111111_GENE_MULTI\t300.0\n"
            "ENSG00000111112_GENE_MULTI\t100.0\n"
            "GENE_SINGLE\t400.0\n"
            "CUSTOM_ONLY_HOUSEKEEPING\t200.0\n"
        )
        parsed_tpm, warnings = parse_baseline_rna_table(raw_tsv, "unit_test.tsv")
        self.assertEqual(warnings, [])
        self.assertAlmostEqual(sum(parsed_tpm.values()), TPM_TOTAL, places=5)
        # Duplicate ENSG_GENE_MULTI rows (300 + 100 = 400) sum cleanly to 40% of 1,000,000 TPM
        self.assertAlmostEqual(parsed_tpm["GENE_MULTI"], 400_000.0, places=3)
        self.assertAlmostEqual(parsed_tpm["CUSTOM_ONLY_HOUSEKEEPING"], 200_000.0, places=3)

        gz_bytes = gzip.compress(raw_tsv.encode("utf-8"))
        b64_payload = base64.b64encode(gz_bytes).decode("ascii")

        with tempfile.TemporaryDirectory() as directory:
            db = Path(directory) / "custom_rna.sqlite"
            results_dir = Path(directory) / "results"
            self._build_custom_db(db)

            # Query a tissue/condition ('brain/cancer') that has NO built-in mRNA profile in custom_rna.sqlite;
            # custom Control RNA-seq upload should satisfy the baseline profile cleanly!
            res = run_analysis(
                db,
                {
                    "inputType": "ngs",
                    "tissue": "brain",
                    "condition": "cancer",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-custom-1p,100\n",
                    "baselineRnaFileName": "control_tpm.tsv.gz",
                    "baselineRnaBase64": b64_payload,
                    "options": {
                        "matchingMode": "stable_da",
                        "maxMirnaMolecules": 200,
                        "maxMrnaMolecules": 1000,
                        "activeMirnaFraction": 0.5,
                        "repressionMode": "variable",
                        "rankCouplingBeta": 1.5,
                        "randomSeed": 42,
                    },
                },
                results_dir,
            )
            self.assertTrue(res["customBaselineUsed"])
            self.assertIn("control_tpm.tsv.gz", res["profileSource"])

            pert = run_option_mirna_perturbation(
                db,
                {"jobId": res["jobId"], "mirna": "hsa-miR-custom-1p", "effect": "down_ko"},
                results_dir,
            )
            self.assertAlmostEqual(pert["summary"]["dataBTpmTotal"], TPM_TOTAL, places=5)

    def test_high_resolution_mrna_scaling_protects_low_tpm_genes_from_zero_molecule_dropout(self) -> None:
        # Construct a realistic skewed transcriptome where abundant genes dominate 99.99% of TPM
        # and low-expressed regulatory genes sit at 1.0 TPM and 2.5 TPM (which at 100k molecules = 0.10 and 0.25 copies -> 0!).
        raw_tpm: dict[str, float] = {
            "ABUNDANT_1": 500_000.0,
            "ABUNDANT_2": 499_996.3,
            "LOW_TF_1TPM": 1.0,
            "LOW_TF_2_5TPM": 2.5,
            "TRACE_NOISE_0_2TPM": 0.2,
        }
        # Fill dummy genes so total gene count reflects multi-gene transcriptome condition
        profile_250k, norm_tpm = build_mrna_profile_from_weights(raw_tpm, 250_000, seed=42)
        total_virtual = sum(int(item["virtual_count"]) for item in profile_250k.values())
        self.assertEqual(total_virtual, 250_000)
        self.assertGreaterEqual(int(profile_250k["LOW_TF_1TPM"]["virtual_count"]), 1)
        self.assertGreaterEqual(int(profile_250k["LOW_TF_2_5TPM"]["virtual_count"]), 1)

        # Even if a gene has 1.2 TPM where 1.2e-6 * 250,000 = 0.30 (<1), viable floor protection guarantees >=1 copy!
        skewed_tpm: dict[str, float] = {f"HOUSE_{i}": 999.0 for i in range(1000)}
        skewed_tpm["LOW_REGULATOR_1_1TPM"] = 1.15
        skewed_tpm["TRACE_0_1TPM"] = 0.10
        profile_skewed, norm_skewed = build_mrna_profile_from_weights(skewed_tpm, 250_000, seed=42)
        self.assertGreaterEqual(norm_skewed["LOW_REGULATOR_1_1TPM"], 1.0)
        self.assertEqual(sum(int(v["virtual_count"]) for v in profile_skewed.values()), 250_000)
        self.assertGreaterEqual(int(profile_skewed["LOW_REGULATOR_1_1TPM"]["virtual_count"]), 1)
        self.assertEqual(int(profile_skewed["TRACE_0_1TPM"]["virtual_count"]), 0)

    def test_biochemical_ago2_calibration_weights_5p_nucleotide_and_compresses_hyper_ligated_outliers(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            db = Path(directory) / "ago2_cal.sqlite"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                add_mirna(conn, "hsa-miR-test-u-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["miR-test-u-5p"])
                add_mirna(conn, "hsa-miR-test-g-5p", "GGAGGUAGUAGGUUGUAUAGUU", ["miR-test-g-5p"])
                conn.commit()

                # Equal raw read counts (1000 vs 1000): 5'-U guide loads with higher Ago2 MID-domain affinity than 5'-G
                cal_equal = calibrate_mirna_weights_for_ago2(
                    conn,
                    {"hsa-miR-test-u-5p": 1000.0, "hsa-miR-test-g-5p": 1000.0},
                    mode="calibrated_strict",
                )
                self.assertGreater(cal_equal["hsa-miR-test-u-5p"], cal_equal["hsa-miR-test-g-5p"] * 1.5)

                # Hyper-ligated 100:1 raw read outlier compresses sublinearly (100^0.72 ~ 27.5x instead of 100x)
                cal_skew = calibrate_mirna_weights_for_ago2(
                    conn,
                    {"hsa-miR-test-u-5p": 10_000.0, "hsa-miR-test-g-5p": 100.0},
                    mode="calibrated_strict",
                )
                ratio = cal_skew["hsa-miR-test-u-5p"] / cal_skew["hsa-miR-test-g-5p"]
                self.assertLess(ratio, 60.0)
                self.assertGreater(ratio, 15.0)
            finally:
                conn.close()

    def test_cooperative_multisite_repression_rewards_multisite_targets_and_buffers_weak_single_sites(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            db = Path(directory) / "coop.sqlite"
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                apply_schema(conn)
                add_mirna(conn, "hsa-miR-coop-5p", "UGAGGUAGUAGGUUGUAUAGUU", [])
                add_family(conn, "hsa-miR-coop-5p", "coop-fam")
                # Same cumulative score (-0.30), but MULTI_3 has 3 sites while SINGLE_1 has 1 site, and SPONGE_WEAK has -0.04
                add_prediction(conn, "coop-fam", "MULTI_3", -0.30, 95, 3)
                add_prediction(conn, "coop-fam", "SINGLE_1", -0.30, 90, 1)
                add_prediction(conn, "coop-fam", "SPONGE_WEAK", -0.04, 55, 1)
                conn.commit()
                cands = {
                    c.gene_symbol: c
                    for c in load_candidates(conn, "hsa-miR-coop-5p", {"MULTI_3": 1, "SINGLE_1": 2, "SPONGE_WEAK": 3})
                }
            finally:
                conn.close()

            eff_multi = effective_match_repression(cands["MULTI_3"], 0.8, "cooperative")
            eff_single = effective_match_repression(cands["SINGLE_1"], 0.8, "cooperative")
            eff_sponge = effective_match_repression(cands["SPONGE_WEAK"], 0.8, "cooperative")
            eff_sponge_var = effective_match_repression(cands["SPONGE_WEAK"], 0.8, "variable")

            # Multi-site cooperativity gives stronger per-match repression than an equal-score single site
            self.assertGreater(eff_multi, eff_single)
            # Weak single-site sponge exerts minimal mRNA cleavage (< 0.08) — even lower than v0.4 variable mode
            self.assertLess(eff_sponge, 0.08)
            self.assertLess(eff_sponge, eff_sponge_var)

    def test_crispr_ko_knocks_out_both_precursor_arms_and_emits_paralog_compensation_diagnostics(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "crispr.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                # Register precursor locus hsa-miR-18a (-5p and -3p arms) plus paralog hsa-miR-18b-5p sharing seed family
                add_mirna(conn, "hsa-miR-18a-5p", "UAAGGUGCAUCUAGUGCAGAUAG", ["miR-18a-5p"])
                add_mirna(conn, "hsa-miR-18a-3p", "ACUGCCCUAAGUGCUCCUUCUGG", ["miR-18a-3p"])
                add_mirna(conn, "hsa-miR-18b-5p", "UAAGGUGCAUCUAGUGCAGUUAG", ["miR-18b-5p"])
                add_family(conn, "hsa-miR-18a-5p", "miR-18-5p")
                add_family(conn, "hsa-miR-18b-5p", "miR-18-5p")
                add_family(conn, "hsa-miR-18a-3p", "miR-18a-3p")
                add_prediction(conn, "miR-18-5p", "DEMO_GENE_01", -0.85, 99, 3)
                add_prediction(conn, "miR-18a-3p", "DEMO_GENE_07", -0.95, 99, 3)
                conn.commit()
                self.assertEqual(
                    stem_sister_arms_for_mirna(conn, "hsa-miR-18a-5p"),
                    ["hsa-miR-18a-3p", "hsa-miR-18a-5p"],
                )
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": (
                        "miRNA,expression\n"
                        "hsa-miR-18a-5p,30\n"
                        "hsa-miR-18a-3p,50\n"
                        "hsa-miR-18b-5p,70\n"
                    ),
                    "options": {
                        "matchingMode": "stable_da",
                        "maxMirnaMolecules": 400,
                        "maxMrnaMolecules": 1000,
                        "activeMirnaFraction": 0.5,
                        "randomSeed": 42,
                    },
                },
                results_dir,
            )

            crispr_res = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-18a-5p", "effect": "crispr_ko"},
                results_dir,
            )
            # Both -5p and -3p arms of MIR18A are knocked out simultaneously
            self.assertEqual(crispr_res["perturbedMirnas"], ["hsa-miR-18a-3p", "hsa-miR-18a-5p"])
            # Sister arm target DEMO_GENE_07 (which has no paralog!) is strongly de-repressed
            up_by_gene = {r["Gene_Symbol"]: r for r in crispr_res["topChanges"] if r["direction"] == "up"}
            self.assertIn("DEMO_GENE_07", up_by_gene)
            self.assertEqual(up_by_gene["DEMO_GENE_07"]["mechanism_class"], "direct_ago2_derepression")
            # Paralog Compensation Diagnostic detects hsa-miR-18b-5p share under default calibrated Ago2 loading:
            # 70^0.72 / (30^0.72 + 70^0.72) = 21.3203 / 32.8926 = 0.6482
            pd = crispr_res["paralogDiagnostics"]
            self.assertIsNotNone(pd)
            expected_cal_pci = math.pow(70.0, 0.72) / (math.pow(30.0, 0.72) + math.pow(70.0, 0.72))
            self.assertAlmostEqual(pd["paralogCompensationIndex"], expected_cal_pci, places=3)
            self.assertEqual(pd["compensationRisk"], "high")
            self.assertIsIn("validationRecommendations", crispr_res) if hasattr(self, "assertIsIn") else self.assertIn("validationRecommendations", crispr_res)

            # LNA-Antagomir automatically inhibits the entire miR-18-5p seed family (both 18a-5p and 18b-5p)
            lna_res = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-18a-5p", "effect": "lna_antagomir"},
                results_dir,
            )
            self.assertTrue(lna_res["perturbFamily"])
            self.assertEqual(lna_res["perturbedMirnas"], ["hsa-miR-18a-5p", "hsa-miR-18b-5p"])
            lna_up = {r["Gene_Symbol"] for r in lna_res["topChanges"] if r["direction"] == "up"}
            self.assertIn("DEMO_GENE_01", lna_up)

    def test_two_stage_tf_cascade_propagates_direct_target_tf_to_downstream_regulon(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "tf_cascade.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                add_mirna(conn, "hsa-miR-let7-test-5p", "UGAGGUAGUAGGUUGUAUAGUU", [])
                add_family(conn, "hsa-miR-let7-test-5p", "let7-test-fam")
                # Direct target is canonical human TF MYC; DOWNSTREAM_ACT is positively co-regulated with MYC across tissues,
                # while DOWNSTREAM_REP is negatively co-regulated with MYC, and neither is a direct miRNA target!
                add_prediction(conn, "let7-test-fam", "MYC", -0.92, 99, 3)

                tissues = ["liver", "lung", "colon", "breast"]
                levels = [10.0, 30.0, 90.0, 270.0]
                for idx, tcode in enumerate(tissues):
                    m_normal = levels[idx]
                    m_cancer = levels[idx] * 3.0
                    add_expression_profile(
                        conn,
                        tcode,
                        "normal",
                        f"Synth {tcode} normal",
                        {
                            "MYC": m_normal,
                            "DOWNSTREAM_ACT": m_normal * 2.0,
                            "DOWNSTREAM_REP": 1000.0 / m_normal,
                            "HOUSEKEEPING_CONST": 500.0,
                        },
                    )
                    add_expression_profile(
                        conn,
                        tcode,
                        "cancer",
                        f"Synth {tcode} cancer",
                        {
                            "MYC": m_cancer,
                            "DOWNSTREAM_ACT": m_cancer * 2.0,
                            "DOWNSTREAM_REP": 1000.0 / m_cancer,
                            "HOUSEKEEPING_CONST": 500.0,
                        },
                    )
                conn.commit()
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "cancer",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-let7-test-5p,100\n",
                    "options": {
                        "matchingMode": "stable_da",
                        "maxMirnaMolecules": 400,
                        "maxMrnaMolecules": 2000,
                        "activeMirnaFraction": 0.5,
                        "randomSeed": 42,
                    },
                },
                results_dir,
            )
            ko_res = run_option_mirna_perturbation(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-let7-test-5p",
                    "effect": "crispr_ko",
                    "tfCascadeMode": "chronic",
                },
                results_dir,
            )
            self.assertGreater(ko_res["summary"]["tfCascadeDriversActive"], 0)
            data_b_path = results_dir / base["jobId"] / Path(ko_res["files"]["dataB"]).name
            with data_b_path.open("r", encoding="utf-8") as handle:
                by_gene = {row["Gene_Symbol"]: row for row in csv.DictReader(handle)}

            # MYC is de-repressed directly, driving DOWNSTREAM_ACT up and DOWNSTREAM_REP down via secondary_tf_cascade!
            self.assertEqual(by_gene["MYC"]["direction"], "up")
            self.assertEqual(by_gene["MYC"]["gene_role"], "TF_Regulator")
            self.assertEqual(by_gene["DOWNSTREAM_ACT"]["direction"], "up")
            self.assertEqual(by_gene["DOWNSTREAM_ACT"]["mechanism_class"], "secondary_tf_cascade")
            self.assertEqual(by_gene["DOWNSTREAM_REP"]["direction"], "down")
            self.assertEqual(by_gene["DOWNSTREAM_REP"]["mechanism_class"], "secondary_tf_cascade")
            # Verify plotPoints payload for v1.0 SVG bidirectional MA scatter plot
            self.assertTrue(ko_res["plotPoints"])
            plot_by_gene = {pt["g"]: pt for pt in ko_res["plotPoints"]}
            self.assertEqual(plot_by_gene["MYC"]["m"], "direct_ago2_derepression")
            self.assertEqual(plot_by_gene["DOWNSTREAM_ACT"]["m"], "secondary_tf_cascade")

    def test_mimic_dose_response_curve_identifies_sweet_spot_and_exports_csv(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "dose.sqlite"
            results_dir = root / "results"
            self._build_custom_db(db)

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-demo-a-5p,80\nhsa-miR-demo-b-5p,20\n",
                    "options": {
                        "matchingMode": "stable_da",
                        "maxMirnaMolecules": 400,
                        "maxMrnaMolecules": 1000,
                        "activeMirnaFraction": 0.5,
                        "randomSeed": 42,
                    },
                },
                results_dir,
            )
            dr = run_option_mimic_dose_response(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-demo-c-3p"},
                results_dir,
            )
            self.assertEqual(dr["option"], "dose_response")
            self.assertEqual([r["occupancyPct"] for r in dr["curve"]], [5, 15, 25, 35, 50])
            self.assertIn(dr["recommendedSweetSpot"]["occupancyPct"], {5, 15, 25, 35, 50})
            # Direct target drop increases monotonically from 5% to 50%
            self.assertGreaterEqual(
                dr["curve"][-1]["meanDirectFoldDrop"],
                dr["curve"][0]["meanDirectFoldDrop"],
            )

    def test_reverse_mirage_recovers_causal_driver_mirna_and_direction_from_observed_rnaseq(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "reverse.sqlite"
            results_dir = root / "results"
            self._build_custom_db(db)

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": (
                        "miRNA,expression\n"
                        "hsa-miR-demo-a-5p,50\n"
                        "hsa-miR-demo-b-5p,30\n"
                        "hsa-miR-demo-c-3p,10\n"
                        "hsa-miR-demo-d-5p,10\n"
                    ),
                    "options": {
                        "matchingMode": "stable_da",
                        "maxMirnaMolecules": 400,
                        "maxMrnaMolecules": 1000,
                        "activeMirnaFraction": 0.5,
                        "randomSeed": 42,
                    },
                },
                results_dir,
            )
            # Simulate an experiment where demo-d-5p targets (DEMO_GENE_08, 09, 10) strongly drop!
            data_a_csv = results_dir / base["jobId"] / "data_a.csv"
            with data_a_csv.open("r", encoding="utf-8") as handle:
                obs_map = {row["Gene_Symbol"]: float(row["dataA_tpm"]) for row in csv.DictReader(handle)}
            for g in ("DEMO_GENE_08", "DEMO_GENE_09", "DEMO_GENE_10"):
                obs_map[g] *= 0.25
            obs_text = "Gene_Symbol,TPM\n" + "\n".join(f"{g},{v}" for g, v in obs_map.items())

            rev = run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "observedRnaText": obs_text},
                results_dir,
            )
            self.assertEqual(rev["option"], "reverse_mirage")
            # v1.8.0 separates single-table observational target enrichment from sample/population significance:
            self.assertFalse(rev["estimableTreatmentContrast"])
            self.assertFalse(rev["significantDriverDetected"])
            self.assertTrue(rev["profileEnrichmentCandidateDetected"])
            self.assertGreaterEqual(len(rev["topDrivers"]), 1)
            top1 = rev["topDrivers"][0]
            self.assertEqual(top1["seed_family"], "demo-family-d")
            self.assertEqual(top1["representative_miRNA"], "hsa-miR-demo-d-5p")
            self.assertEqual(top1["inferred_direction"], "upregulated_driver")
            self.assertFalse(top1["is_significant"])
            self.assertIsNone(top1["q_value"])
            self.assertTrue(top1["within_profile_enrichment_notable"])
            self.assertLess(top1["within_profile_enrichment_q_value"], 0.05)
            self.assertIn("DEMO_GENE_08", top1["top_explained_targets"])

    def test_single_locus_crispr_ko_preserves_distinct_chromosomal_locus_and_proportions_shared_mature_arm(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "mir16_loci.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                add_mirna(conn, "hsa-miR-16-5p", "UAGCAGCACGUAAAUAUUGGCG", ["miR-16-5p"])
                add_mirna(conn, "hsa-miR-16-1-3p", "CCAGUAUUAACUGUGCUGCUGA", ["miR-16-1-3p"])
                add_mirna(conn, "hsa-miR-16-2-3p", "CCAAUAUUACUGUGCUGCUUUA", ["miR-16-2-3p"])
                add_mirna(conn, "hsa-miR-15a-5p", "UAGCAGCACAUAAUGGUUUGUG", ["miR-15a-5p"])
                add_mirna(conn, "hsa-miR-15a-3p", "CAGGCCAUAUUGUGCUGCCUCA", ["miR-15a-3p"])
                add_family(conn, "hsa-miR-16-5p", "miR-15-5p/16-5p")
                add_family(conn, "hsa-miR-15a-5p", "miR-15-5p/16-5p")
                add_family(conn, "hsa-miR-16-1-3p", "miR-16-1-3p-fam")
                add_family(conn, "hsa-miR-16-2-3p", "miR-16-2-3p-fam")
                add_prediction(conn, "miR-16-1-3p-fam", "DEMO_GENE_01", -0.90, 99, 3)
                add_prediction(conn, "miR-16-2-3p-fam", "DEMO_GENE_07", -0.90, 99, 3)
                add_prediction(conn, "miR-15-5p/16-5p", "DEMO_GENE_08", -0.85, 99, 3)
                conn.commit()
                # Fix A1: MIR16-1 (13q14.2) must NEVER pull in MIR16-2's hsa-miR-16-2-3p (3q25.33)
                self.assertEqual(
                    stem_sister_arms_for_mirna(conn, "hsa-miR-16-1-3p"),
                    ["hsa-miR-16-1-3p", "hsa-miR-16-5p"],
                )
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": (
                        "miRNA,expression\n"
                        "hsa-miR-16-5p,100\n"
                        "hsa-miR-16-1-3p,80\n"
                        "hsa-miR-16-2-3p,80\n"
                    ),
                    "options": {
                        "matchingMode": "stable_da",
                        "ago2LoadingMode": "linear",
                        "maxMirnaMolecules": 600,
                        "maxMrnaMolecules": 1000,
                        "activeMirnaFraction": 0.5,
                        "randomSeed": 42,
                    },
                },
                results_dir,
            )

            # Single-locus MIR16-1 KO via hsa-miR-16-1-3p:
            # - hsa-miR-16-1-3p -> 0.0 (DEMO_GENE_01 strongly de-repressed)
            # - hsa-miR-16-2-3p -> untouched (DEMO_GENE_07 must NOT be falsely de-repressed as direct target!)
            # - hsa-miR-16-5p -> 0.50 (1 of 2 encoding loci deleted)
            ko_loc1 = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-16-1-3p", "effect": "crispr_ko", "tfCascadeMode": "off"},
                results_dir,
            )
            self.assertEqual(ko_loc1["deletedPrecursorLoci"], ["MIR16-1"])
            self.assertEqual(ko_loc1["perturbedMirnas"], ["hsa-miR-16-1-3p", "hsa-miR-16-5p"])
            self.assertAlmostEqual(ko_loc1["perArmRetention"]["hsa-miR-16-1-3p"], 0.0)
            self.assertAlmostEqual(ko_loc1["perArmRetention"]["hsa-miR-16-5p"], 0.5)
            self.assertNotIn("hsa-miR-16-2-3p", ko_loc1["perturbedMirnas"])
            up_genes_loc1 = {r["Gene_Symbol"]: r for r in ko_loc1["topChanges"] if r["direction"] == "up"}
            self.assertIn("DEMO_GENE_01", up_genes_loc1)
            self.assertNotIn("DEMO_GENE_07", up_genes_loc1)

            # Selecting MIR16-2 explicitly via locusId deletes hsa-miR-16-2-3p and spares hsa-miR-16-1-3p
            ko_loc2 = run_option_mirna_perturbation(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-16-5p",
                    "effect": "crispr_ko",
                    "locusId": "MIR16-2",
                    "tfCascadeMode": "off",
                },
                results_dir,
            )
            self.assertEqual(ko_loc2["deletedPrecursorLoci"], ["MIR16-2"])
            self.assertEqual(ko_loc2["perturbedMirnas"], ["hsa-miR-16-2-3p", "hsa-miR-16-5p"])
            self.assertAlmostEqual(ko_loc2["perArmRetention"]["hsa-miR-16-2-3p"], 0.0)
            self.assertAlmostEqual(ko_loc2["perArmRetention"]["hsa-miR-16-5p"], 0.5)

            # Multi-locus crispr_all_loci_ko on hsa-miR-16-5p deletes BOTH MIR16-1 and MIR16-2 completely
            ko_all = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-16-5p", "effect": "crispr_all_loci_ko", "tfCascadeMode": "off"},
                results_dir,
            )
            self.assertEqual(ko_all["deletedPrecursorLoci"], ["MIR16-1", "MIR16-2"])
            self.assertAlmostEqual(ko_all["perArmRetention"]["hsa-miR-16-5p"], 0.0)
            self.assertAlmostEqual(ko_all["perArmRetention"]["hsa-miR-16-1-3p"], 0.0)
            self.assertAlmostEqual(ko_all["perArmRetention"]["hsa-miR-16-2-3p"], 0.0)

            # Cluster KO on hsa-miR-15a-5p (13q14.2 miR-15a~16-1 cluster) spares chr3 hsa-miR-16-2-3p
            cluster_ko = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-15a-5p", "effect": "cluster_ko", "tfCascadeMode": "off"},
                results_dir,
            )
            self.assertNotIn("hsa-miR-16-2-3p", cluster_ko["perturbedMirnas"])
            self.assertAlmostEqual(cluster_ko["perArmRetention"]["hsa-miR-16-5p"], 0.5)

    def test_ago2_calibration_is_invariant_across_8_to_7_species_ko_transition(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            db = Path(directory) / "invariance.sqlite"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                species = [
                    ("hsa-miR-21-5p", "UAGCUUAUCAGACUGAUGUUGA", 1000.0),
                    ("hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", 10.0),
                    ("hsa-miR-451a", "AAACCGUUACCAUUACUGAGUU", 50.0),
                    ("hsa-miR-16-5p", "UAGCAGCACGUAAAUAUUGGCG", 20.0),
                    ("hsa-miR-22-3p", "AAGCUGCCAGUUGAAGAACUGU", 15.0),
                    ("hsa-miR-29a-3p", "UAGCACCAUCUGAAAUCGGUUA", 12.0),
                    ("hsa-miR-30a-5p", "UGUAAACAUCCUCGACUGGAAG", 11.0),
                    ("hsa-miR-122-5p", "UGGAGUGUGACAAUGGUGUUUG", 9.0),
                ]
                for cname, seq, _w in species:
                    add_mirna(conn, cname, seq, [cname.replace("hsa-", "")])
                conn.commit()

                w8 = {cname: val for cname, _seq, val in species}
                w7 = dict(w8)
                w7["hsa-miR-451a"] = 0.0

                cal8 = calibrate_mirna_weights_for_ago2(conn, w8, mode="calibrated")
                cal7 = calibrate_mirna_weights_for_ago2(conn, w7, mode="calibrated")

                ratio8 = cal8["hsa-miR-21-5p"] / cal8["hsa-let-7a-5p"]
                ratio7 = cal7["hsa-miR-21-5p"] / cal7["hsa-let-7a-5p"]
                self.assertAlmostEqual(ratio8, math.pow(100.0, 0.72), places=6)
                self.assertAlmostEqual(ratio8, ratio7, places=12)
                for cname, _seq, _val in species:
                    if cname != "hsa-miR-451a":
                        self.assertAlmostEqual(cal8[cname], cal7[cname], places=12)
            finally:
                conn.close()

    def test_single_mimic_perturbation_and_dose_response_curve_are_identical_on_narrow_targetome(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "narrow451.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                add_mirna(conn, "hsa-miR-21-5p", "UAGCUUAUCAGACUGAUGUUGA", ["miR-21-5p"])
                add_mirna(conn, "hsa-miR-451a", "AAACCGUUACCAUUACUGAGUU", ["miR-451a"])
                add_family(conn, "hsa-miR-21-5p", "miR-21-5p")
                add_family(conn, "hsa-miR-451a", "miR-451a")
                expr = {}
                # Populate >500 predictions total so any legacy <80 target guard would have fired on miR-451a (29 targets)
                for i in range(1, 560):
                    g = f"GENE_{i:04d}"
                    expr[g] = 50.0 if i <= 120 else 10.0
                    add_prediction(conn, "miR-21-5p", g, -0.45, 90, 1)
                    if i <= 29:
                        add_prediction(conn, "miR-451a", g, -0.80, 99, 2)
                add_expression_profile(conn, "liver", "normal", "Synth 560g", expr)
                conn.commit()
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-21-5p,500\n",
                    "options": {
                        "matchingMode": "stable_da",
                        "maxMirnaMolecules": 1000,
                        "maxMrnaMolecules": 5000,
                        "activeMirnaFraction": 0.5,
                        "randomSeed": 42,
                    },
                },
                results_dir,
            )
            dr = run_option_mimic_dose_response(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-451a"},
                results_dir,
            )
            single_35 = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-451a", "effect": "mimic_35pct"},
                results_dir,
            )
            row_35 = next(r for r in dr["curve"] if r["occupancyPct"] == 35)
            # Fix C: exact 35% specified pool weight share (never silently scaled to 12.7%) & bit-for-bit agreement!
            self.assertAlmostEqual(single_35["postPerturbationPoolShare"], 0.35, places=6)
            self.assertAlmostEqual(single_35["realizedActiveAgo2Share"] * 100.0, row_35["realizedActiveAgo2Pct"], places=2)
            self.assertAlmostEqual(single_35["realizedMatchedRiscShare"] * 100.0, row_35["realizedMatchedRiscPct"], places=2)
            c15_path = results_dir / base["jobId"] / Path(single_35["files"]["changed1_5x"]).name
            with c15_path.open("r", encoding="utf-8") as handle:
                c15_rows = list(csv.DictReader(handle))
            single_direct_down_15 = sum(
                1 for r in c15_rows if r["direction"] == "down" and int(r["Gene_Symbol"].split("_")[1]) <= 29
            )
            single_indirect_up_15 = sum(
                1 for r in c15_rows if r["direction"] == "up" and int(r["Gene_Symbol"].split("_")[1]) > 29
            )
            self.assertEqual(single_direct_down_15, row_35["directDown1_5x"])
            self.assertEqual(single_indirect_up_15, row_35["indirectAgo2HijackUp1_5x"])

    def test_db_coverage_distinguishes_unindexed_mirna_from_unexpressed_sample_targets(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "coverage.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                add_mirna(conn, "hsa-miR-cov-exp-5p", "UAGCUUAUCAGACUGAUGUUGA", ["miR-cov-exp-5p"])
                add_mirna(conn, "hsa-miR-cov-unexp-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["miR-cov-unexp-5p"])
                add_mirna(conn, "hsa-miR-unindexed-3p", "CUAUACGACCUGCUGCCUUUCU", ["miR-unindexed-3p"])
                add_family(conn, "hsa-miR-cov-exp-5p", "fam-exp")
                add_family(conn, "hsa-miR-cov-unexp-5p", "fam-unexp")
                add_family(conn, "hsa-miR-unindexed-3p", "fam-nonconserved-empty")
                add_prediction(conn, "fam-exp", "EXPRESSED_GENE", -0.75, 98, 2)
                add_prediction(conn, "fam-unexp", "ABSENT_IN_TISSUE_GENE", -0.80, 99, 2)
                add_expression_profile(
                    conn,
                    "liver",
                    "normal",
                    "Synth coverage",
                    {"EXPRESSED_GENE": 500.0, "HOUSEKEEPING": 500.0},
                )
                conn.commit()
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": (
                        "miRNA,expression\n"
                        "hsa-miR-cov-exp-5p,50\n"
                        "hsa-miR-cov-unexp-5p,30\n"
                        "hsa-miR-unindexed-3p,20\n"
                    ),
                    "options": {"maxMirnaMolecules": 200, "maxMrnaMolecules": 1000, "randomSeed": 7},
                },
                results_dir,
            )
            self.assertEqual(base["summary"]["predictionCoveredInputMirnas"], 2)
            self.assertEqual(base["summary"]["dbUnindexedInputMirnas"], 1)
            self.assertEqual(base["summary"]["sampleUnexpressedTargetInputMirnas"], 1)

            norm_csv = results_dir / base["jobId"] / "normalized_mirna.csv"
            with norm_csv.open("r", encoding="utf-8") as handle:
                by_m = {r["miRNA"]: r for r in csv.DictReader(handle)}
            self.assertEqual(by_m["hsa-miR-cov-exp-5p"]["target_coverage_status"], "predicted_with_expressed_targets")
            self.assertEqual(by_m["hsa-miR-cov-unexp-5p"]["target_coverage_status"], "predicted_targets_unexpressed")
            self.assertEqual(by_m["hsa-miR-unindexed-3p"]["target_coverage_status"], "db_unindexed_family")

            res_unindexed = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-unindexed-3p", "effect": "mimic_35pct"},
                results_dir,
            )
            self.assertEqual(res_unindexed["targetCoverageStatus"], "db_unindexed_family")
            self.assertEqual(res_unindexed["dbPredictedTargetCount"], 0)
            self.assertTrue(any("db_unindexed_family" in w for w in res_unindexed["warnings"]))

            res_unexp = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-cov-unexp-5p", "effect": "mimic_35pct"},
                results_dir,
            )
            self.assertEqual(res_unexp["targetCoverageStatus"], "predicted_targets_unexpressed")
            self.assertEqual(res_unexp["dbPredictedTargetCount"], 1)
            self.assertEqual(res_unexp["sampleExpressedTargetCount"], 0)
            self.assertTrue(any("predicted_targets_unexpressed" in w for w in res_unexp["warnings"]))

    def test_dual_log2fc_columns_satisfy_exact_compositional_gamma_identity(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "dual_lfc.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                conn.commit()
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-demo-a-5p,90\nhsa-miR-demo-b-5p,10\n",
                    "options": {"maxMirnaMolecules": 400, "maxMrnaMolecules": 1000, "randomSeed": 42},
                },
                results_dir,
            )
            pert = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-demo-a-5p", "effect": "down_ko"},
                results_dir,
            )
            offset = float(pert["summary"]["compositionalClosureLog2Offset"])
            data_b_csv = results_dir / base["jobId"] / Path(pert["files"]["dataB"]).name
            with data_b_csv.open("r", encoding="utf-8") as handle:
                for row in csv.DictReader(handle):
                    tpm_a = float(row["dataA_tpm"])
                    tpm_b = float(row["dataB_tpm"])
                    if tpm_a > 0 and tpm_b > 0:
                        reg_lfc = float(row["log2_fold_change"])
                        comp_lfc = float(row["compositional_tpm_log2fc"])
                        self.assertAlmostEqual(comp_lfc, math.log2(tpm_b / tpm_a), places=6)
                        self.assertAlmostEqual(comp_lfc - reg_lfc, offset, places=6)

    def test_reverse_mirage_seed_family_primary_and_rejects_negative_controls(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "rev_negctrl.sqlite"
            results_dir = root / "results"
            rng = random.Random(2026)
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                # Build 20 seed families (family 0 has 2 paralogs to verify seed_family non-identifiability!) and 220 expressed genes
                expr = {f"GENE_{g:03d}": 20.0 + (g % 50) * 5.0 for g in range(1, 221)}
                add_expression_profile(conn, "liver", "normal", "Synth 220g", expr)
                for f_idx in range(20):
                    fam = f"fam-test-{f_idx:02d}"
                    m1 = f"hsa-miR-9{f_idx:02d}a-5p"
                    add_mirna(conn, m1, "UGAGGUAGUAGGUUGUAUAGUU", [m1.replace("hsa-", "")])
                    add_family(conn, m1, fam)
                    if f_idx == 0:
                        m2 = "hsa-miR-900b-5p"
                        add_mirna(conn, m2, "UGAGGUAGUAGGUUGUAUGGUU", [m2.replace("hsa-", "")])
                        add_family(conn, m2, fam)
                    # Genes 1..60 are long-3'UTR promiscuous genes targeted by almost all families;
                    # each family also has 8 distinct specific target genes!
                    for g_prom in range(1, 35):
                        if (g_prom + f_idx) % 2 == 0:
                            add_prediction(conn, fam, f"GENE_{g_prom:03d}", -0.35, 85, 1)
                    start_spec = 40 + f_idx * 8
                    for g_spec in range(start_spec, start_spec + 8):
                        add_prediction(conn, fam, f"GENE_{g_spec:03d}", -0.75, 98, 2)
                conn.commit()
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-900a-5p,60\nhsa-miR-900b-5p,40\nhsa-miR-901a-5p,50\n",
                    "options": {"maxMirnaMolecules": 400, "maxMrnaMolecules": 4000, "randomSeed": 11},
                },
                results_dir,
            )
            data_a_csv = results_dir / base["jobId"] / "data_a.csv"
            with data_a_csv.open("r", encoding="utf-8") as handle:
                base_tpm = {r["Gene_Symbol"]: float(r["dataA_tpm"]) for r in csv.DictReader(handle)}

            # 1. Mock / technical replicate jitter (±4%): must NOT call any significant driver!
            mock_obs = {g: v * (1.0 + rng.uniform(-0.04, 0.04)) for g, v in base_tpm.items()}
            rev_mock = run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "customObservedTpm": mock_obs},
                results_dir,
            )
            self.assertFalse(rev_mock["significantDriverDetected"])
            self.assertEqual(rev_mock["significantDriversCount"], 0)

            # 2. Non-miRNA 3'UTR-length confounded shift (all promiscuous long-3'UTR genes GENE_001..034 drop 2.2x together!):
            # Covariate de-confounding + empirical null must prevent false-positive miRNA calls!
            utr_confounded_obs = {
                g: (v * 0.45 if int(g.split("_")[1]) <= 34 else v * (1.0 + rng.uniform(-0.05, 0.05)))
                for g, v in base_tpm.items()
            }
            rev_confounded = run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "customObservedTpm": utr_confounded_obs},
                results_dir,
            )
            self.assertTrue(rev_confounded["covariateDeconfounded"])
            self.assertFalse(rev_confounded["significantDriverDetected"])

            # 3. True perturbation of fam-test-00 specific targets (GENE_040..047 drop to 0.25x):
            # Recovers fam-test-00 as significant #1 and flags seed_family_level_only identifiability!
            true_obs = {
                g: (v * 0.25 if 40 <= int(g.split("_")[1]) < 48 else v * (1.0 + rng.uniform(-0.04, 0.04)))
                for g, v in base_tpm.items()
            }
            rev_true = run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "customObservedTpm": true_obs},
                results_dir,
            )
            self.assertFalse(rev_true["significantDriverDetected"])
            self.assertTrue(rev_true["profileEnrichmentCandidateDetected"])
            top = rev_true["topDrivers"][0]
            self.assertEqual(top["seed_family"], "fam-test-00")
            self.assertFalse(top["is_significant"])
            self.assertIsNone(top["q_value"])
            self.assertTrue(top["within_profile_enrichment_notable"])
            self.assertLess(top["within_profile_enrichment_q_value"], 0.05)
            self.assertEqual(top["identifiability_status"], "seed_family_level_only")
            self.assertIn("hsa-miR-900a-5p", top["expressed_family_members"])
            self.assertIn("hsa-miR-900b-5p", top["expressed_family_members"])

    def test_reverse_mirage_preserves_measured_zero_targets_and_distinguishes_unmeasured_genes(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "rev_zero.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                # Build 528-gene synthetic RNA-seq (29 targets of miR-451-like family + 499 background genes across 20 families)
                expr = {f"GENE_{g:03d}": 30.0 + (g % 40) * 3.0 for g in range(1, 529)}
                add_expression_profile(conn, "liver", "normal", "Synth 528g", expr)

                add_mirna(conn, "hsa-miR-451a", "AAACCGUUACCAUUACUGAGUU", ["miR-451a"])
                add_family(conn, "hsa-miR-451a", "miR-451")
                for g_idx in range(1, 30):
                    add_prediction(conn, "miR-451", f"GENE_{g_idx:03d}", -0.55, 96, 2)

                for f_idx in range(1, 20):
                    fam = f"fam-bg-{f_idx:02d}"
                    mname = f"hsa-miR-8{f_idx:02d}-5p"
                    add_mirna(conn, mname, "UGAGGUAGUAGGUUGUAUAGUU", [mname.replace("hsa-", "")])
                    add_family(conn, mname, fam)
                    start_g = 30 + (f_idx - 1) * 20
                    for g_idx in range(start_g, start_g + 12):
                        add_prediction(conn, fam, f"GENE_{g_idx:03d}", -0.45, 92, 1)
                conn.commit()
            finally:
                conn.close()

            ctrl_text = "Gene_Symbol,TPM\n" + "\n".join(
                [f"GENE_{g:03d},{30.0 + (g % 40) * 3.0}" for g in range(1, 529)]
                + [f"SILENCED_CTRL_{k:02d},0" for k in range(1, 16)]
            )
            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-451a,10\nhsa-miR-801-5p,90\n",
                    "baselineRnaText": ctrl_text,
                    "options": {"maxMirnaMolecules": 400, "maxMrnaMolecules": 4000, "randomSeed": 7},
                },
                results_dir,
            )

            # 1. All 29 miR-451 targets explicitly recorded as 0 in pasted observed RNA-seq text:
            # Must retain all 528 genes (measuredZeroInObserved == 29) and detect miR-451 as #1 significant!
            obs_zero_lines = ["Gene_Symbol,TPM"]
            obs_tiny_lines = ["Gene_Symbol,TPM"]
            obs_omitted_lines = ["Gene_Symbol,TPM"]
            for g in range(1, 529):
                gname = f"GENE_{g:03d}"
                bg_val = 30.0 + (g % 40) * 3.0
                if g <= 29:
                    obs_zero_lines.append(f"{gname},0")
                    obs_tiny_lines.append(f"{gname},0.000001")
                else:
                    obs_zero_lines.append(f"{gname},{bg_val}")
                    obs_tiny_lines.append(f"{gname},{bg_val}")
                    obs_omitted_lines.append(f"{gname},{bg_val}")

            rev_zero = run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "observedRnaText": "\n".join(obs_zero_lines)},
                results_dir,
            )
            rev_tiny = run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "observedRnaText": "\n".join(obs_tiny_lines)},
                results_dir,
            )
            self.assertEqual(rev_zero["commonGenes"], 528)
            self.assertEqual(rev_zero["measuredZeroInObserved"], 29)
            self.assertEqual(rev_zero["unmeasuredInObservedExcluded"], 0)
            self.assertFalse(rev_zero["significantDriverDetected"])
            self.assertTrue(rev_zero["profileEnrichmentCandidateDetected"])
            self.assertEqual(rev_zero["topDrivers"][0]["seed_family"], "miR-451")
            self.assertFalse(rev_zero["topDrivers"][0]["is_significant"])
            self.assertTrue(rev_zero["topDrivers"][0]["within_profile_enrichment_notable"])
            # Continuity check: 0 vs 0.000001 yields identical rank and near-identical Z-score
            self.assertEqual(rev_tiny["commonGenes"], 528)
            self.assertEqual(rev_tiny["topDrivers"][0]["seed_family"], "miR-451")
            self.assertAlmostEqual(
                rev_zero["topDrivers"][0]["concordance_z_score"],
                rev_tiny["topDrivers"][0]["concordance_z_score"],
                places=2,
            )

            # 2. When the 29 target rows are genuinely omitted (unmeasured, 499 rows total):
            # Only 499 genes remain, unmeasuredInObservedExcluded == 29, and miR-451 is NOT detected!
            rev_omitted = run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "observedRnaText": "\n".join(obs_omitted_lines)},
                results_dir,
            )
            self.assertEqual(rev_omitted["commonGenes"], 499)
            self.assertEqual(rev_omitted["measuredZeroInObserved"], 0)
            self.assertEqual(rev_omitted["unmeasuredInObservedExcluded"], 29)
            self.assertFalse(rev_omitted["significantDriverDetected"])

            # 3. Symmetric baseline-zero retention: 15 SILENCED_CTRL genes had 0 in Control and rise to 25 TPM in observed
            obs_denovo_lines = obs_omitted_lines + [f"SILENCED_CTRL_{k:02d},25.0" for k in range(1, 16)]
            rev_denovo = run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "observedRnaText": "\n".join(obs_denovo_lines)},
                results_dir,
            )
            self.assertEqual(rev_denovo["measuredZeroInControl"], 15)
            self.assertEqual(rev_denovo["commonGenes"], 499 + 15)

            # 4. Negative abundance values (e.g. accidental log2FC table upload) are rejected explicitly
            with self.assertRaises(ValueError):
                run_option_reverse_mirage(
                    db,
                    {"jobId": base["jobId"], "observedRnaText": "Gene_Symbol,TPM\nGENE_001,-1.5\nGENE_002,10.0\n"},
                    results_dir,
                )

    def test_isomir_enforces_same_precursor_5p_shift_and_supports_single_partner_comparison(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "isomir_strict.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                # Add real-sequence miR-142-3p.1 (5'-U) & miR-142-3p.2 (+1nt 5'-G) plus unrelated miR-21-5p & let-7a-5p
                add_mirna(conn, "hsa-miR-142-3p.1", "UGUAGUGUUUCCUACUUUAUGGA", ["miR-142-3p.1"])
                add_mirna(conn, "hsa-miR-142-3p.2", "GUAGUGUUUCCUACUUUAUGGA", ["miR-142-3p.2"])
                add_mirna(conn, "hsa-miR-142-5p", "CAUAAAGUAGAAAGCACUACU", ["miR-142-5p"])
                add_mirna(conn, "hsa-miR-21-5p", "UAGCUUAUCAGACUGAUGUUGA", ["miR-21-5p"])
                add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
                add_family(conn, "hsa-miR-142-3p.1", "miR-142-3p.1")
                add_family(conn, "hsa-miR-142-3p.2", "miR-142-3p.2")
                add_family(conn, "hsa-miR-142-5p", "miR-142-5p")
                add_family(conn, "hsa-miR-21-5p", "miR-21-5p")
                add_family(conn, "hsa-let-7a-5p", "let-7-5p")
                add_prediction(conn, "miR-142-3p.1", "DEMO_GENE_01", -0.88, 99, 3)
                add_prediction(conn, "miR-142-3p.2", "DEMO_GENE_05", -0.86, 99, 3)
                add_prediction(conn, "miR-142-5p", "DEMO_GENE_08", -0.70, 95, 2)
                add_prediction(conn, "miR-21-5p", "DEMO_GENE_02", -0.75, 96, 2)
                add_prediction(conn, "let-7-5p", "DEMO_GENE_03", -0.80, 97, 2)
                conn.commit()

                cat = discover_verified_isomir_catalog(conn)
                self.assertIn("hsa-miR-142-3p.1", cat)
                self.assertEqual(cat["hsa-miR-142-3p.1"][0]["isomir"], "hsa-miR-142-3p.2")
                self.assertNotIn("hsa-miR-21-5p", cat)
                meta = verify_5p_isomir_relationship(conn, "hsa-miR-142-3p.1", "hsa-miR-142-3p.2")
                self.assertEqual(meta["shiftNt"], 1)
                self.assertEqual(meta["original5pNt"], "U")
                self.assertEqual(meta["isomir5pNt"], "G")
                self.assertEqual(meta["originalSeed"], "GUAGUGU")
                self.assertEqual(meta["isomirSeed"], "UAGUGUU")
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-142-3p.1,80\nhsa-miR-21-5p,20\n",
                    "options": {"maxMirnaMolecules": 600, "maxMrnaMolecules": 2000, "randomSeed": 42},
                },
                results_dir,
            )

            # Unrelated miRNAs (miR-21-5p -> let-7a-5p + miR-142-3p.1) MUST be rejected
            with self.assertRaises(ValueError):
                run_option_isomir(
                    db,
                    {
                        "jobId": base["jobId"],
                        "originalMirna": "hsa-miR-21-5p",
                        "isomirA": "hsa-let-7a-5p",
                        "isomirAPercent": 20,
                        "isomirB": "hsa-miR-142-3p.1",
                        "isomirBPercent": 20,
                    },
                    results_dir,
                )
            # Opposite precursor arm (-5p vs -3p) MUST also be rejected
            with self.assertRaises(ValueError):
                run_option_isomir(
                    db,
                    {
                        "jobId": base["jobId"],
                        "originalMirna": "hsa-miR-142-3p.1",
                        "isomirA": "hsa-miR-142-5p",
                        "isomirAPercent": 20,
                    },
                    results_dir,
                )

            # Valid same-precursor 1-to-1 5' cleavage shift (isomirB omitted!) succeeds with rewiring classes
            valid_iso = run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-142-3p.1",
                    "isomirA": "hsa-miR-142-3p.2",
                    "isomirAPercent": 40,
                },
                results_dir,
            )
            self.assertEqual(valid_iso["status"], "completed")
            self.assertIsNone(valid_iso["isomirB"])
            self.assertEqual(valid_iso["cleavageDiagnostics"][0]["shiftNt"], 1)
            self.assertEqual(valid_iso["rewiringSummary"]["canonicalExclusiveTargets"], 1)
            self.assertEqual(valid_iso["rewiringSummary"]["deNovoIsomirExclusiveTargets"], 1)
            roles = {r["Gene_Symbol"]: r["rewiring_class"] for r in valid_iso["topChanges"]}
            self.assertEqual(roles.get("DEMO_GENE_01"), "canonical_only_target")
            self.assertEqual(roles.get("DEMO_GENE_05"), "de_novo_isomir_target")

    def test_mimic_dose_response_returns_indeterminate_null_when_direct_targets_zero_or_unexpressed(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "dose_null.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                # 1. Registered passenger miRNA whose family has 0 TargetScan predictions (like hsa-let-7a-2-3p)
                add_mirna(conn, "hsa-let-7a-2-3p", "CUGUACAGCCUCCUAGCUUUCC", ["let-7a-2-3p"])
                add_family(conn, "hsa-let-7a-2-3p", "let-7a-2-3p-unindexed")
                # 2. Registered miRNA whose predicted target is unexpressed in normal liver
                add_mirna(conn, "hsa-miR-unexp-5p", "UAGCAGCACGUAAAUAUUGGCG", ["miR-unexp-5p"])
                add_family(conn, "hsa-miR-unexp-5p", "fam-unexp")
                add_prediction(conn, "fam-unexp", "NON_EXPRESSED_GENE_XYZ", -0.85, 99, 2)
                conn.commit()
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-demo-b-5p,80\nhsa-miR-demo-c-3p,20\n",
                    "options": {"maxMirnaMolecules": 400, "maxMrnaMolecules": 1000, "randomSeed": 42},
                },
                results_dir,
            )

            # Case 1: DB-unindexed family (0 direct targets, all sweetSpotScore == 0) -> recommendedSweetSpot MUST be None!
            dr_unindexed = run_option_mimic_dose_response(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-let-7a-2-3p"},
                results_dir,
            )
            self.assertEqual(dr_unindexed["targetCoverageStatus"], "db_unindexed_family")
            self.assertTrue(all(float(r["sweetSpotScore"]) == 0.0 for r in dr_unindexed["curve"]))
            self.assertIsNone(dr_unindexed["recommendedSweetSpot"])
            self.assertEqual(dr_unindexed["recommendationStatus"], "indeterminate_db_unindexed")
            self.assertTrue(bool(dr_unindexed["recommendationReason"]))

            # Case 2: Predicted targets exist in DB but are unexpressed in sample -> recommendedSweetSpot MUST be None!
            dr_unexp = run_option_mimic_dose_response(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-unexp-5p"},
                results_dir,
            )
            self.assertEqual(dr_unexp["targetCoverageStatus"], "predicted_targets_unexpressed")
            self.assertIsNone(dr_unexp["recommendedSweetSpot"])
            self.assertEqual(dr_unexp["recommendationStatus"], "indeterminate_targets_unexpressed")

            # Case 3: Expressed unsaturated targets -> returns valid positive sweet spot recommendation
            dr_valid = run_option_mimic_dose_response(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-demo-a-5p"},
                results_dir,
            )
            self.assertEqual(dr_valid["recommendationStatus"], "recommended")
            self.assertIsNotNone(dr_valid["recommendedSweetSpot"])
            self.assertGreater(float(dr_valid["recommendedSweetSpot"]["sweetSpotScore"]), 0.0)


class Round3PeerReviewRegressionTests(unittest.TestCase):
    """Comprehensive regression tests verifying all 10 Round-3 peer-review acceptance criteria."""

    def test_r3_01_rna_column_permutation_invariance_and_raw_counts_length_requirement(self) -> None:
        # 1. Exact reviewer case: counts,TPM vs TPM,counts MUST produce identical results & provenance
        table_counts_first = "Gene_Symbol,counts,TPM\nGENE_A,100,200\nGENE_B,100,100\n"
        table_tpm_first = "Gene_Symbol,TPM,counts\nGENE_A,200,100\nGENE_B,100,100\n"
        tpm_1, _, _, prov_1 = parse_rna_table_with_provenance(table_counts_first, "counts_first.csv")
        tpm_2, _, _, prov_2 = parse_rna_table_with_provenance(table_tpm_first, "tpm_first.csv")
        self.assertAlmostEqual(tpm_1["GENE_A"], 200.0 / 300.0 * TPM_TOTAL, places=5)
        self.assertAlmostEqual(tpm_1["GENE_B"], 100.0 / 300.0 * TPM_TOTAL, places=5)
        self.assertEqual(tpm_1, tpm_2)
        self.assertEqual(prov_1["selectedValueColumn"], "TPM")
        self.assertEqual(prov_2["selectedValueColumn"], "TPM")
        self.assertEqual(prov_1["detectedInputUnit"], "tpm")
        self.assertEqual(prov_1["conversionFormula"], "molar_tpm_scaled_to_1e6")

        # 2. Raw counts without effective_length MUST be rejected unless inputUnit='cpm' is explicitly acknowledged
        with self.assertRaises(ValueError):
            parse_rna_table_with_provenance("Gene_Symbol,counts\nGENE_A,100\nGENE_B,100\n", "raw_no_len.csv")

        # 3. Raw counts WITH effective_length converts RPK = count / (len_bp / 1000) to exact molar TPM regardless of column order
        counts_len_a = "Gene_Symbol,counts,effective_length\nGENE_A,100,1000\nGENE_B,100,2000\n"
        counts_len_b = "effective_length,TPM_unused_absent,counts,Gene_Symbol\n"  # check clean 3-col swap
        counts_len_b = "effective_length,counts,Gene_Symbol\n1000,100,GENE_A\n2000,100,GENE_B\n"
        tpm_ca, _, _, prov_ca = parse_rna_table_with_provenance(counts_len_a, "counts_len_a.csv")
        tpm_cb, _, _, prov_cb = parse_rna_table_with_provenance(counts_len_b, "counts_len_b.csv")
        self.assertAlmostEqual(tpm_ca["GENE_A"], 2.0 / 3.0 * TPM_TOTAL, places=5)
        self.assertAlmostEqual(tpm_ca["GENE_B"], 1.0 / 3.0 * TPM_TOTAL, places=5)
        self.assertEqual(tpm_ca, tpm_cb)
        self.assertEqual(prov_ca["selectedLengthColumn"], "effective_length")
        self.assertEqual(prov_ca["detectedInputUnit"], "counts")
        self.assertEqual(prov_ca["conversionFormula"], "rpk_from_counts_over_length_kb_scaled_to_tpm_1e6")
        self.assertEqual(prov_cb["selectedGeneColumn"], "Gene_Symbol")

        # 4. Ambiguous multi-sample columns require explicit valueColumn selection
        ambig = "Gene_Symbol,Sample_1,Sample_2\nGENE_A,10,50\nGENE_B,90,50\n"
        with self.assertRaises(ValueError):
            parse_rna_table_with_provenance(ambig, "ambig.csv")
        tpm_s2, _, _, prov_s2 = parse_rna_table_with_provenance(
            ambig, "ambig.csv", value_column="Sample_2", input_unit="tpm"
        )
        self.assertAlmostEqual(tpm_s2["GENE_A"], 500_000.0, places=5)
        self.assertEqual(prov_s2["selectedValueColumn"], "Sample_2")

    def test_r3_02_sequential_option_runs_mint_unique_ids_without_overwriting_saved_links(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "non_overwrite.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                add_mirna(conn, "hsa-miR-16-5p", "UAGCAGCACGUAAAUAUUGGCG", ["miR-16-5p"])
                add_mirna(conn, "hsa-miR-16-1-3p", "CCAGUAUUAACUGUGCUGCUGA", ["miR-16-1-3p"])
                add_mirna(conn, "hsa-miR-16-2-3p", "CCAAUAUUACUGUGCUGCUUUA", ["miR-16-2-3p"])
                add_family(conn, "hsa-miR-16-5p", "miR-15-5p/16-5p")
                add_family(conn, "hsa-miR-16-1-3p", "miR-16-1-3p-fam")
                add_family(conn, "hsa-miR-16-2-3p", "miR-16-2-3p-fam")
                add_prediction(conn, "miR-16-1-3p-fam", "DEMO_GENE_01", -0.60, 98, 2)
                add_prediction(conn, "miR-16-2-3p-fam", "DEMO_GENE_02", -0.60, 98, 2)
                conn.commit()
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-16-5p,40\nhsa-miR-16-1-3p,30\nhsa-miR-16-2-3p,30\n",
                    "options": {"maxMirnaMolecules": 400, "maxMrnaMolecules": 1000, "randomSeed": 42},
                },
                results_dir,
            )
            ko_loc1 = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-16-5p", "effect": "crispr_ko", "locusId": "MIR16-1"},
                results_dir,
            )
            ko_loc2 = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-16-5p", "effect": "crispr_ko", "locusId": "MIR16-2"},
                results_dir,
            )
            self.assertNotEqual(ko_loc1["optionRunId"], ko_loc2["optionRunId"])
            self.assertNotEqual(ko_loc1["files"]["dataB"], ko_loc2["files"]["dataB"])

            path_1 = results_dir / base["jobId"] / ko_loc1["files"]["dataB"].split("/")[-1]
            path_2 = results_dir / base["jobId"] / ko_loc2["files"]["dataB"].split("/")[-1]
            self.assertTrue(path_1.exists() and path_2.exists())
            with path_1.open(encoding="utf-8") as h1, path_2.open(encoding="utf-8") as h2:
                rows_1 = {r["Gene_Symbol"]: r for r in csv.DictReader(h1)}
                rows_2 = {r["Gene_Symbol"]: r for r in csv.DictReader(h2)}
            self.assertEqual(rows_1["DEMO_GENE_01"]["direction"], "up")
            self.assertNotEqual(rows_1["DEMO_GENE_01"]["dataB_tpm"], rows_2["DEMO_GENE_01"]["dataB_tpm"])
            self.assertEqual(ko_loc1["provenance"]["optionParameters"]["deletedPrecursorLoci"], ["MIR16-1"])
            self.assertEqual(ko_loc2["provenance"]["optionParameters"]["deletedPrecursorLoci"], ["MIR16-2"])
            self.assertTrue(bool(ko_loc1["provenance"]["inputSignature"]))
            self.assertTrue(bool(ko_loc1["provenance"]["dbSignature"]))

    def test_r3_03_stoichiometry_ratio_decoupled_from_resolution_and_sensitivity_sweep(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "stoich.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                expr = {f"GENE_{g:03d}": 25.0 + (g % 35) * 4.0 for g in range(1, 529)}
                add_expression_profile(conn, "liver", "normal", "Synth 528g", expr)
                add_mirna(conn, "hsa-miR-451a", "AAACCGUUACCAUUACUGAGUU", ["miR-451a"])
                add_mirna(conn, "hsa-miR-21-5p", "UAGCUUAUCAGACUGAUGUUGA", ["miR-21-5p"])
                add_family(conn, "hsa-miR-451a", "miR-451")
                add_family(conn, "hsa-miR-21-5p", "miR-21-5p")
                for g_idx in range(1, 30):
                    add_prediction(conn, "miR-451", f"GENE_{g_idx:03d}", -0.20 - 0.02 * g_idx, 95, 2 if g_idx <= 12 else 1)
                for g_idx in range(30, 80):
                    add_prediction(conn, "miR-21-5p", f"GENE_{g_idx:03d}", -0.35, 92, 1)
                conn.commit()
            finally:
                conn.close()

            # Fixed stoichiometry ratio rho = 0.2 (1:5) across 5,000 vs 10,000 mRNA molecules
            b5k = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-451a,10\nhsa-miR-21-5p,90\n",
                    "options": {"maxMrnaMolecules": 5000, "stoichiometryRatio": 0.20, "randomSeed": 42},
                },
                results_dir,
            )
            b10k = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-451a,10\nhsa-miR-21-5p,90\n",
                    "options": {"maxMrnaMolecules": 10000, "stoichiometryRatio": 0.20, "randomSeed": 42},
                },
                results_dir,
            )
            self.assertEqual(b5k["summary"]["mirnaVirtualMolecules"], 1000)
            self.assertEqual(b10k["summary"]["mirnaVirtualMolecules"], 2000)
            self.assertAlmostEqual(b5k["summary"]["stoichiometryRatio"], 0.20, places=6)
            self.assertAlmostEqual(b10k["summary"]["stoichiometryRatio"], 0.20, places=6)

            sens = run_option_stoichiometry_sensitivity(
                db,
                {
                    "jobId": b5k["jobId"],
                    "mirna": "hsa-miR-451a",
                    "effect": "mimic_35pct",
                    "fixedRatio": 0.20,
                    "resolutionMrnaMolecules": [5000, 10000],
                    "evalMrnaMolecules": 5000,
                    "stoichiometryRatios": [0.048, 0.10, 0.20],
                },
                results_dir,
            )
            conv0 = sens["fixedRatioConvergence"][0]
            self.assertGreaterEqual(conv0["top20OverlapWithMaxRes"], 16)
            self.assertGreaterEqual(conv0["spearmanRankCorr"], 0.95)
            self.assertEqual(len(sens["stoichiometryRatioSweep"]), 3)
            self.assertGreater(len(sens["stoichiometryRobustTargets"]), 0)

    def test_r3_04_proportional_vs_ranked_cutoff_ago2_pool_and_compositional_ceiling_diagnostics(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "pool_mode.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                conn.commit()
            finally:
                conn.close()

            # 1. 90 : 10 molecules with activeMirnaFraction = 0.5 -> proportional gives 45 : 5, ranked_cutoff gives 50 : 0
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                sim_prop = simulate_expression_profile(
                    conn,
                    profile_id=1,
                    input_type="ngs",
                    mirna_weights={"hsa-miR-demo-a-5p": 90.0, "hsa-miR-demo-b-5p": 10.0},
                    matching_mode="stable_da",
                    max_mirna_molecules=100,
                    max_mrna_molecules=1000,
                    active_mirna_fraction=0.5,
                    ago2_pool_mode="proportional",
                    seed=42,
                )
                sim_cut = simulate_expression_profile(
                    conn,
                    profile_id=1,
                    input_type="ngs",
                    mirna_weights={"hsa-miR-demo-a-5p": 90.0, "hsa-miR-demo-b-5p": 10.0},
                    matching_mode="stable_da",
                    max_mirna_molecules=100,
                    max_mrna_molecules=1000,
                    active_mirna_fraction=0.5,
                    ago2_pool_mode="ranked_cutoff",
                    seed=42,
                )
            finally:
                conn.close()
            self.assertEqual(sim_prop["active_counts_by_mirna"], {"hsa-miR-demo-a-5p": 45, "hsa-miR-demo-b-5p": 5})
            self.assertEqual(sim_cut["active_counts_by_mirna"], {"hsa-miR-demo-a-5p": 50})

            # 2. Single-miRNA 10x fold perturbation hits compositional ceiling (deltaActiveMolecules == 0)
            single_base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-demo-a-5p,100\n",
                    "options": {"maxMirnaMolecules": 200, "maxMrnaMolecules": 1000, "randomSeed": 7},
                },
                results_dir,
            )
            single_up10 = run_option_mirna_perturbation(
                db,
                {"jobId": single_base["jobId"], "mirna": "hsa-miR-demo-a-5p", "effect": "up_10x"},
                results_dir,
            )
            pr = single_up10["perturbationRealization"]
            self.assertFalse(pr["effectivePerturbationRealized"])
            self.assertEqual(pr["deltaActiveMolecules"], 0)
            self.assertEqual(pr["perturbationStatus"], "zero_effective_perturbation_compositional_ceiling")

            # 3. Direct AGO2-IP inputType defaults activeMirnaFraction=1.0 and linear loading
            ip_base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ago2_ip",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-demo-a-5p,70\nhsa-miR-demo-b-5p,30\n",
                    "options": {"maxMirnaMolecules": 200, "maxMrnaMolecules": 1000},
                },
                results_dir,
            )
            self.assertAlmostEqual(ip_base["summary"]["activeMirnaFraction"], 1.0, places=6)
            self.assertEqual(ip_base["summary"]["activeMirnaMolecules"], 200)
            self.assertEqual(ip_base["summary"]["ago2LoadingMode"], "linear")

    def test_r3_05_seed_and_tie_breaking_invariance_to_filename_row_order_and_csv_tsv(self) -> None:
        # 1. Direct check on 4 tied miRNA species: reversing dict insertion order preserves exact stream
        fwd_counts = {"m1": 10, "m2": 10, "m3": 10, "m4": 10}
        rev_counts = {"m4": 10, "m3": 10, "m2": 10, "m1": 10}
        self.assertEqual(ranked_molecule_stream(fwd_counts, 42), ranked_molecule_stream(rev_counts, 42))

        # 2. End-to-end invariance across filename rename, row reversal, and CSV <-> TSV conversion
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "invariance.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                conn.commit()
            finally:
                conn.close()

            mir_rows = [
                ("hsa-miR-demo-a-5p", "25"),
                ("hsa-miR-demo-b-5p", "25"),
                ("hsa-miR-demo-c-3p", "25"),
                ("hsa-miR-demo-d-5p", "25"),
            ]
            rna_rows = [(f"DEMO_GENE_{i:02d}", "50") for i in range(1, 13)]

            csv_mir = "miRNA,expression\n" + "\n".join(f"{k},{v}" for k, v in mir_rows)
            tsv_mir_rev = "miRNA\texpression\n" + "\n".join(f"{k}\t{v}" for k, v in reversed(mir_rows))
            csv_rna = "Gene_Symbol,TPM\n" + "\n".join(f"{k},{v}" for k, v in rna_rows)
            tsv_rna_rev = "Gene_Symbol\tTPM\n" + "\n".join(f"{k}\t{v}" for k, v in reversed(rna_rows))

            run_csv = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "fileName": "alpha_input.csv",
                    "fileText": csv_mir,
                    "baselineRnaFileName": "ctrl_a.csv",
                    "baselineRnaText": csv_rna,
                    "options": {"maxMirnaMolecules": 100, "maxMrnaMolecules": 1000},
                },
                results_dir,
            )
            run_tsv_rev = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "fileName": "omega_renamed.tsv",
                    "fileText": tsv_mir_rev,
                    "baselineRnaFileName": "ctrl_renamed_reversed.tsv",
                    "baselineRnaText": tsv_rna_rev,
                    "options": {"maxMirnaMolecules": 100, "maxMrnaMolecules": 1000},
                },
                results_dir,
            )
            self.assertEqual(run_csv["randomSeed"], run_tsv_rev["randomSeed"])
            self.assertEqual(run_csv["inputSignature"], run_tsv_rev["inputSignature"])
            da_1 = (results_dir / run_csv["jobId"] / "data_a.csv").read_text(encoding="utf-8")
            da_2 = (results_dir / run_tsv_rev["jobId"] / "data_a.csv").read_text(encoding="utf-8")
            mp_1 = (results_dir / run_csv["jobId"] / "match_pairs.csv").read_text(encoding="utf-8")
            mp_2 = (results_dir / run_tsv_rev["jobId"] / "match_pairs.csv").read_text(encoding="utf-8")
            self.assertEqual(da_1, da_2)
            self.assertEqual(mp_1, mp_2)

    def test_r3_06_mechanism_class_verified_from_four_channel_causal_repression_decomposition(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "mech_4ch.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                expr = {"GENE_SHARED": 100.0, "GENE_DECOY": 300.0, "GENE_BG": 600.0}
                add_expression_profile(conn, "liver", "normal", "3-gene mech fixture", expr)
                add_mirna(conn, "hsa-miR-pert-5p", "UAGCUUAUCAGACUGAUGUUGA", ["miR-pert-5p"])
                add_mirna(conn, "hsa-miR-other-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["miR-other-5p"])
                add_family(conn, "hsa-miR-pert-5p", "fam-pert")
                add_family(conn, "hsa-miR-other-5p", "fam-other")
                # GENE_DECOY strongly sequesters hsa-miR-pert-5p; GENE_SHARED has weak site for pert-5p and strong site for other-5p
                add_prediction(conn, "fam-pert", "GENE_DECOY", -0.85, 99, 3)
                add_prediction(conn, "fam-pert", "GENE_SHARED", -0.05, 60, 1)
                add_prediction(conn, "fam-other", "GENE_SHARED", -0.75, 99, 3)
                conn.commit()
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-pert-5p,80\nhsa-miR-other-5p,20\n",
                    "options": {"maxMirnaMolecules": 200, "maxMrnaMolecules": 1000, "randomSeed": 11},
                },
                results_dir,
            )
            # KO of hsa-miR-pert-5p frees AGO2 slots for hsa-miR-other-5p, which increases repression on GENE_SHARED!
            # Even though GENE_SHARED is in direct_target_genes of hsa-miR-pert-5p, its drop is caused by other-5p!
            ko_res = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-pert-5p", "effect": "down_ko", "tfCascadeMode": "off"},
                results_dir,
            )
            db_csv = results_dir / base["jobId"] / ko_res["files"]["dataB"].split("/")[-1]
            with db_csv.open(encoding="utf-8") as h_db:
                rows = {r["Gene_Symbol"]: r for r in csv.DictReader(h_db)}
            for r in rows.values():
                tot = float(r["log2_fold_change"])
                c_sum = (
                    float(r["perturbed_mirna_log2fc"])
                    + float(r["sibling_family_log2fc"])
                    + float(r["other_mirnas_log2fc"])
                    + float(r["tf_cascade_log2fc"])
                )
                self.assertAlmostEqual(tot, c_sum, places=4)
            shared_row = rows["GENE_SHARED"]
            self.assertEqual(shared_row["direction"], "down")
            self.assertLess(float(shared_row["other_mirnas_log2fc"]), -0.1)
            self.assertEqual(shared_row["mechanism_class"], "freed_ago2_redistribution")

    def test_r3_07_tf_cascade_pure_python_parity_diagnostics_and_sign_flipped_control(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "tf_parity.sqlite"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                tc_codes = [str(r[0]) for r in conn.execute("SELECT tissue_code FROM tissue_catalog ORDER BY display_order LIMIT 4").fetchall()]
                tissues = [(tc, cond) for tc in tc_codes for cond in ("normal", "cancer")]
                for idx, (tc, cond) in enumerate(tissues, start=1):
                    myc = 20.0 + idx * 15.0
                    add_expression_profile(
                        conn,
                        tc,
                        cond,
                        f"Ref {idx}",
                        {"MYC": myc, "TARGET_POS": 10.0 + 1.8 * myc, "TARGET_NEG": 300.0 - 1.5 * myc, "HOUSEKEEP": 100.0},
                    )
                conn.commit()
            finally:
                conn.close()

            baseline = {"MYC": 80.0, "TARGET_POS": 120.0, "TARGET_NEG": 90.0, "HOUSEKEEP": 100.0}
            primary_fc = {"MYC": -1.2, "TARGET_POS": 0.0, "TARGET_NEG": 0.0, "HOUSEKEEP": 0.0}

            analysis_mod._TF_MATRIX_CACHE.clear()
            delta_np, _drv_np, diag_np = propagate_tf_cascade(db, primary_fc, baseline, {"MYC"}, 0.28)
            self.assertEqual(diag_np["status"], "applied")

            with mock.patch.object(analysis_mod, "HAS_NUMPY", False):
                analysis_mod._TF_MATRIX_CACHE.clear()
                delta_py, _drv_py, diag_py = propagate_tf_cascade(db, primary_fc, baseline, {"MYC"}, 0.28)
            analysis_mod._TF_MATRIX_CACHE.clear()

            self.assertEqual(diag_py["backend"], "pure_python")
            self.assertEqual(diag_py["status"], "applied")
            for g in set(delta_np) | set(delta_py):
                self.assertAlmostEqual(delta_np.get(g, 0.0), delta_py.get(g, 0.0), places=6)

            delta_flip, _drv_flip, diag_flip = propagate_tf_cascade(
                db, primary_fc, baseline, {"MYC"}, 0.28, tf_control_mode="sign_flipped"
            )
            self.assertEqual(diag_flip["status"], "applied_sign_flipped_control")
            self.assertAlmostEqual(delta_flip["TARGET_POS"], -delta_np["TARGET_POS"], places=6)

    def test_r3_08_reverse_mirage_gates_loss_of_function_when_baseline_share_is_zero(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "rev_gate.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                expr = {f"GENE_{g:03d}": 40.0 + (g % 25) * 2.0 for g in range(1, 529)}
                add_expression_profile(conn, "liver", "normal", "Synth 528g", expr)
                add_mirna(conn, "hsa-miR-21-5p", "UAGCUUAUCAGACUGAUGUUGA", ["miR-21-5p"])
                add_mirna(conn, "hsa-miR-451a", "AAACCGUUACCAUUACUGAGUU", ["miR-451a"])
                add_family(conn, "hsa-miR-21-5p", "miR-21-5p")
                add_family(conn, "hsa-miR-451a", "miR-451")
                for g_idx in range(1, 30):
                    add_prediction(conn, "miR-451", f"GENE_{g_idx:03d}", -0.55, 96, 2)
                for f_idx in range(1, 18):
                    fam = f"fam-bg-{f_idx:02d}"
                    mname = f"hsa-miR-9{f_idx:02d}-5p"
                    add_mirna(conn, mname, "UGAGGUAGUAGGUUGUAUAGUU", [mname.replace("hsa-", "")])
                    add_family(conn, mname, fam)
                    for g_idx in range(30 + (f_idx - 1) * 20, 42 + (f_idx - 1) * 20):
                        add_prediction(conn, fam, f"GENE_{g_idx:03d}", -0.45, 92, 1)
                conn.commit()
            finally:
                conn.close()

            # Baseline has ONLY miR-21-5p (miR-451 share == 0%)
            base_absent = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-21-5p,100\n",
                    "options": {"maxMirnaMolecules": 400, "maxMrnaMolecules": 4000, "randomSeed": 42},
                },
                results_dir,
            )
            obs_lines = ["Gene_Symbol,TPM"]
            for g in range(1, 529):
                val = (40.0 + (g % 25) * 2.0) * (1.15 if g <= 29 else 1.0)
                obs_lines.append(f"GENE_{g:03d},{val}")
            rev_absent = run_option_reverse_mirage(
                db,
                {"jobId": base_absent["jobId"], "observedRnaText": "\n".join(obs_lines)},
                results_dir,
            )
            self.assertFalse(rev_absent["significantDriverDetected"])
            self.assertFalse(rev_absent["profileEnrichmentCandidateDetected"])
            self.assertIn("miR-451", rev_absent["gatedBaselineAbsentLossFamilies"])
            m451_row = next(r for r in rev_absent["topDrivers"] if r["seed_family"] == "miR-451")
            self.assertFalse(m451_row["target_shift_significant"])
            self.assertLess(m451_row["within_profile_enrichment_q_value"], 0.05)
            self.assertFalse(m451_row["within_profile_enrichment_notable"])
            self.assertFalse(m451_row["baseline_loss_supported"])
            self.assertFalse(m451_row["is_significant"])
            self.assertEqual(m451_row["hypothesis_support"], "target_upregulation_without_baseline_mirna")
            self.assertEqual(m451_row["baseline_mirna_status"], "unmeasured_in_baseline_panel")

            # When miR-451a IS present at baseline, loss-of-function hypothesis IS supported within profile enrichment
            base_present = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-21-5p,80\nhsa-miR-451a,20\n",
                    "options": {"maxMirnaMolecules": 400, "maxMrnaMolecules": 4000, "randomSeed": 42},
                },
                results_dir,
            )
            rev_present = run_option_reverse_mirage(
                db,
                {"jobId": base_present["jobId"], "observedRnaText": "\n".join(obs_lines)},
                results_dir,
            )
            self.assertFalse(rev_present["significantDriverDetected"])
            self.assertTrue(rev_present["profileEnrichmentCandidateDetected"])
            top1 = rev_present["topDrivers"][0]
            self.assertEqual(top1["seed_family"], "miR-451")
            self.assertTrue(top1["baseline_loss_supported"])
            self.assertFalse(top1["is_significant"])
            self.assertTrue(top1["within_profile_enrichment_notable"])

    def test_r3_09_transcript_provenance_isoform_ratio_reweighting_and_isomir_abundance_provenance(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "utr_isomir_prov.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                expr = {"GENE_DISTAL": 120.0, "GENE_PROX": 120.0, "GENE_BG": 760.0}
                add_expression_profile(conn, "liver", "normal", "APA fixture", expr)
                add_mirna(conn, "hsa-miR-140-3p.1", "UACCACAGGGUAGAACCACGG", ["miR-140-3p.1"])
                add_mirna(conn, "hsa-miR-140-3p.2", "ACCACAGGGUAGAACCACGGAC", ["miR-140-3p.2"])
                add_family(conn, "hsa-miR-140-3p.1", "miR-140-3p.1")
                add_family(conn, "hsa-miR-140-3p.2", "miR-140-3p.2")
                add_prediction(
                    conn, "miR-140-3p.1", "GENE_DISTAL", -0.60, 97, 2,
                    representative_transcript_id="ENST00000111111.5",
                    site_type_summary="8mer:2",
                    utr_span="1850-2410",
                    mean_isoform_ratio=1.0,
                )
                add_prediction(
                    conn, "miR-140-3p.1", "GENE_PROX", -0.35, 90, 1,
                    representative_transcript_id="ENST00000222222.3",
                    site_type_summary="7mer-m8:1",
                    utr_span="120-127",
                    mean_isoform_ratio=1.0,
                )
                add_prediction(
                    conn, "miR-140-3p.2", "GENE_PROX", -0.50, 95, 2,
                    representative_transcript_id="ENST00000222222.3",
                    site_type_summary="8mer:1;7mer-A1:1",
                    utr_span="85-210",
                    mean_isoform_ratio=1.0,
                )
                conn.commit()
            finally:
                conn.close()

            # 1. Full 3'UTR usage vs APA shortening of GENE_DISTAL (geneIsoformRatios={"GENE_DISTAL": 0.05})
            base_full = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-140-3p.1,80\nhsa-miR-140-3p.2,20\n",
                    "options": {"maxMirnaMolecules": 150, "maxMrnaMolecules": 1000, "randomSeed": 5},
                },
                results_dir,
            )
            base_apa = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-140-3p.1,80\nhsa-miR-140-3p.2,20\n",
                    "geneIsoformRatios": {"GENE_DISTAL": 0.05, "GENE_PROX": 1.0},
                    "options": {"maxMirnaMolecules": 150, "maxMrnaMolecules": 1000, "randomSeed": 5},
                },
                results_dir,
            )
            with (results_dir / base_full["jobId"] / "match_pairs.csv").open(encoding="utf-8") as h_mp:
                mp_rows = list(csv.DictReader(h_mp))
            distal_mp = [r for r in mp_rows if r["Gene_Symbol"] == "GENE_DISTAL"]
            self.assertGreater(len(distal_mp), 0)
            self.assertEqual(distal_mp[0]["Representative_Transcript_ID"], "ENST00000111111.5")
            self.assertEqual(distal_mp[0]["TargetScan_site_types"], "8mer:2")

            with (results_dir / base_full["jobId"] / "data_a.csv").open(encoding="utf-8") as h_f, (results_dir / base_apa["jobId"] / "data_a.csv").open(encoding="utf-8") as h_a:
                da_full = {r["Gene_Symbol"]: float(r["correction_R"]) for r in csv.DictReader(h_f)}
                da_apa = {r["Gene_Symbol"]: float(r["correction_R"]) for r in csv.DictReader(h_a)}
            self.assertGreater(da_full["GENE_DISTAL"], da_apa["GENE_DISTAL"])

            # 2. 5' isomiR abundanceProvenance: measured co-expression vs absent imputation
            iso_meas = run_option_isomir(
                db,
                {"jobId": base_full["jobId"], "originalMirna": "hsa-miR-140-3p.1", "isomirA": "hsa-miR-140-3p.2", "isomirAPercent": 30},
                results_dir,
            )
            self.assertEqual(iso_meas["abundanceProvenance"]["sourceMode"], "measured_coexpression_reallocated")
            self.assertAlmostEqual(iso_meas["abundanceProvenance"]["measuredIsomirSharePct"], 20.0, places=2)

    def test_r3_10_unbiased_all_target_dose_response_metrics_and_residual_family_weight_ratio(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "dose_unbiased.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                expr = {f"TARG_{i:02d}": 10.0 for i in range(1, 11)}
                expr["BG_MAIN"] = 900.0
                add_expression_profile(conn, "liver", "normal", "10-target fixture", expr)
                add_mirna(conn, "hsa-miR-test-a-5p", "UAGCUUAUCAGACUGAUGUUGA", ["miR-test-a-5p"])
                add_mirna(conn, "hsa-miR-test-b-5p", "UAGCUUAUCAGACUGAUGUUGG", ["miR-test-b-5p"])
                add_mirna(conn, "hsa-miR-endo-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["miR-endo-5p"])
                add_family(conn, "hsa-miR-test-a-5p", "fam-test")
                add_family(conn, "hsa-miR-test-b-5p", "fam-test")
                add_family(conn, "hsa-miR-endo-5p", "fam-endo")
                # 1 strong target + 9 ultra-weak targets so at 5% mimic only a small subset is repressed
                add_prediction(conn, "fam-test", "TARG_01", -0.90, 99, 3)
                for i in range(2, 11):
                    add_prediction(conn, "fam-test", f"TARG_{i:02d}", -0.02, 55, 1)
                add_prediction(conn, "fam-endo", "BG_MAIN", -0.40, 90, 1)
                conn.commit()
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-test-a-5p,20\nhsa-miR-test-b-5p,20\nhsa-miR-endo-5p,960\n",
                    "options": {"maxMirnaMolecules": 100, "maxMrnaMolecules": 1000, "randomSeed": 42},
                },
                results_dir,
            )
            dr = run_option_mimic_dose_response(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-test-a-5p"},
                results_dir,
            )
            r5 = dr["curve"][0]
            self.assertEqual(r5["directTargetCount"], 10)
            self.assertLess(r5["repressedDirectTargetFractionPct"], 100.0)
            # Unbiased mean across all 10 expressed targets MUST be strictly smaller than repressed-only average!
            self.assertLess(r5["meanDirectFoldDrop"], r5["meanRepressedOnlyFoldDrop"])
            self.assertIn("medianAllDirectFoldDrop", r5)
            self.assertIn("medianNonTargetAbsLog2FC", r5)

            ko_single = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-test-a-5p", "effect": "down_ko"},
                results_dir,
            )
            pd = ko_single["paralogDiagnostics"]
            self.assertIn("residualFamilyWeightRatio", pd)
            self.assertIn("metricDefinition", pd)
            self.assertGreater(pd["residualFamilyWeightRatio"], 0.4)


class Round4PeerReviewRegressionTests(unittest.TestCase):
    def test_r4_01_normal_perturbation_and_stoichiometry_sensitivity_match_gene_by_gene_across_loci_and_tf(self) -> None:
        js_src = (Path(__file__).resolve().parents[1] / "public" / "app.js").read_text(encoding="utf-8")
        stoich_fn = js_src.split("async function submitStoichiometrySensitivity()", 1)[1].split("async function ", 1)[0]
        self.assertIn("locusId", stoich_fn)
        self.assertIn("tfCascadeMode", stoich_fn)

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r4_locus_stoich.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                tissues = ["liver", "colon", "lung", "breast"]
                for idx, tcode in enumerate(tissues):
                    for cond_idx, cond in enumerate(("normal", "cancer")):
                        scale = float(idx + 1) * (2.2 if cond == "cancer" else 1.0)
                        add_expression_profile(
                            conn,
                            tcode,
                            cond,
                            f"{tcode}_{cond}_r4",
                            {
                                "MYC": 40.0 * scale,
                                "DOWNSTREAM_POS": 30.0 * scale,
                                "TARG_16_1_3P": 12.0,
                                "TARG_16_2_3P": 12.0,
                                "TARG_16_5P": 20.0,
                                "BG_HOUSE": 600.0 + 5.0 * cond_idx,
                            },
                        )
                add_mirna(conn, "hsa-miR-16-5p", "UAGCAGCACGUAAAUAUUGGCG", ["miR-16-5p"])
                add_mirna(conn, "hsa-miR-16-1-3p", "CCAGUAUUAACUGUGCUGCUGA", ["miR-16-1-3p"])
                add_mirna(conn, "hsa-miR-16-2-3p", "CCAAUAUUACUGUGCUGCUUUA", ["miR-16-2-3p"])
                add_mirna(conn, "hsa-miR-endo-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["miR-endo-5p"])
                add_family(conn, "hsa-miR-16-5p", "fam-16-5p")
                add_family(conn, "hsa-miR-16-1-3p", "fam-16-1-3p")
                add_family(conn, "hsa-miR-16-2-3p", "fam-16-2-3p")
                add_family(conn, "hsa-miR-endo-5p", "fam-endo")
                add_prediction(conn, "fam-16-1-3p", "TARG_16_1_3P", -0.80, 99, 2)
                add_prediction(conn, "fam-16-1-3p", "MYC", -0.75, 98, 2)
                add_prediction(conn, "fam-16-2-3p", "TARG_16_2_3P", -0.80, 99, 2)
                add_prediction(conn, "fam-16-5p", "TARG_16_5P", -0.70, 97, 2)
                add_prediction(conn, "fam-endo", "BG_HOUSE", -0.35, 85, 1)
                conn.commit()
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": (
                        "miRNA,expression\n"
                        "hsa-miR-16-5p,300\n"
                        "hsa-miR-16-1-3p,250\n"
                        "hsa-miR-16-2-3p,250\n"
                        "hsa-miR-endo-5p,400\n"
                    ),
                    "options": {"maxMirnaMolecules": 1200, "maxMrnaMolecules": 5000, "randomSeed": 77},
                },
                results_dir,
            )
            job_id = base["jobId"]

            lfc_norm_by_locus: dict[str, dict[str, float]] = {}
            lfc_sens_by_locus: dict[str, dict[str, float]] = {}
            for loc_id in ("MIR16-1", "MIR16-2", "ALL_LOCI"):
                norm_res = run_option_mirna_perturbation(
                    db,
                    {
                        "jobId": job_id,
                        "mirna": "hsa-miR-16-5p",
                        "effect": "crispr_ko",
                        "locusId": loc_id,
                        "tfCascadeMode": "subacute",
                    },
                    results_dir,
                )
                csv_name = norm_res["files"]["dataB"].rsplit("/", 1)[-1]
                with (results_dir / job_id / csv_name).open("r", encoding="utf-8") as fh:
                    norm_lfc = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(fh)}

                sens_res = run_option_stoichiometry_sensitivity(
                    db,
                    {
                        "jobId": job_id,
                        "mirna": "hsa-miR-16-5p",
                        "effect": "crispr_ko",
                        "locusId": loc_id,
                        "tfCascadeMode": "subacute",
                        "evalMrnaMolecules": 5000,
                    },
                    results_dir,
                )
                sens_lfc = sens_res["evalConditionGeneLog2FC"]
                self.assertEqual(set(norm_lfc.keys()), set(sens_lfc.keys()))
                for gene, val_norm in norm_lfc.items():
                    self.assertAlmostEqual(
                        val_norm,
                        sens_lfc[gene],
                        places=6,
                        msg=f"Mismatch on {gene} under locus {loc_id}",
                    )
                lfc_norm_by_locus[loc_id] = norm_lfc
                lfc_sens_by_locus[loc_id] = sens_lfc

            # MIR16-1 vs MIR16-2 single-locus KOs MUST diverge in BOTH normal perturbation AND stoichiometry sensitivity!
            self.assertGreater(lfc_sens_by_locus["MIR16-1"]["TARG_16_1_3P"], 0.30)
            self.assertLessEqual(lfc_sens_by_locus["MIR16-2"]["TARG_16_1_3P"], 0.0)
            self.assertGreater(lfc_sens_by_locus["MIR16-2"]["TARG_16_2_3P"], 0.30)
            self.assertLessEqual(lfc_sens_by_locus["MIR16-1"]["TARG_16_2_3P"], 0.0)

    def test_r4_02_legacy_state_rejected_and_absent_mirna_ko_yields_exact_zero_log2fc_across_modes(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r4_legacy_state.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                add_expression_profile(
                    conn,
                    "liver",
                    "normal",
                    "state_parity_fixture",
                    {f"GENE_{i:02d}": float(20 + 10 * i) for i in range(1, 16)},
                )
                for i in range(1, 10):
                    mname = f"hsa-miR-p{i}-5p"
                    add_mirna(conn, mname, f"UAGCUUAUCAGACUGAUGUUG{'ACGU'[i % 4]}", [f"miR-p{i}-5p"])
                    add_family(conn, mname, f"fam-p{i}")
                    add_prediction(conn, f"fam-p{i}", f"GENE_{i:02d}", -0.45 - 0.03 * i, 92, 1)
                add_mirna(conn, "hsa-miR-absent-5p", "CAACGGAAUCCCAAAAGCAGCU", ["miR-absent-5p"])
                add_family(conn, "hsa-miR-absent-5p", "fam-absent")
                add_prediction(conn, "fam-absent", "GENE_12", -0.80, 99, 2)
                conn.commit()
            finally:
                conn.close()

            pasted = "miRNA,expression\n" + "\n".join(
                f"hsa-miR-p{i}-5p,{120 - 11 * i}" for i in range(1, 9)
            )
            for pool_mode in ("proportional", "ranked_cutoff"):
                base = run_analysis(
                    db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": pasted,
                        "options": {
                            "maxMirnaMolecules": 180,
                            "maxMrnaMolecules": 3000,
                            "ago2PoolMode": pool_mode,
                            "randomSeed": 123,
                        },
                    },
                    results_dir,
                )
                jid = base["jobId"]
                ko_res = run_option_mirna_perturbation(
                    db,
                    {"jobId": jid, "mirna": "hsa-miR-absent-5p", "effect": "crispr_ko"},
                    results_dir,
                )
                self.assertEqual(ko_res["summary"]["perturbationStatus"], "zero_effective_perturbation_already_absent")
                self.assertEqual(ko_res["summary"]["changed1_5x"], 0)
                self.assertEqual(ko_res["summary"]["moleculeChangedGenes"], 0)
                csv_name = ko_res["files"]["dataB"].rsplit("/", 1)[-1]
                with (results_dir / jid / csv_name).open("r", encoding="utf-8") as fh:
                    for row in csv.DictReader(fh):
                        self.assertEqual(float(row["log2_fold_change"]), 0.0)
                        self.assertEqual(float(row["compositional_tpm_log2fc"]), 0.0)

            # Strip newly added provenance fields from ranked_cutoff job to mimic legacy pre-v1.1 state
            state_path = results_dir / jid / "analysis_state.json"
            legacy_state = json.loads(state_path.read_text(encoding="utf-8"))
            for k in ("ago2PoolMode", "repressionByGeneMirnaDataA", "activeCountsByMirnaDataA", "modelVersion"):
                legacy_state.pop(k, None)
            state_path.write_text(json.dumps(legacy_state), encoding="utf-8")

            with self.assertRaisesRegex(ValueError, "predates v1.1 model/allocation provenance"):
                require_compatible_analysis_state(legacy_state)
            with self.assertRaisesRegex(ValueError, "Step 1 basic analysis again"):
                run_option_mirna_perturbation(
                    db,
                    {"jobId": jid, "mirna": "hsa-miR-absent-5p", "effect": "crispr_ko"},
                    results_dir,
                )
            with self.assertRaisesRegex(ValueError, "Step 1 basic analysis again"):
                run_option_stoichiometry_sensitivity(
                    db,
                    {"jobId": jid, "mirna": "hsa-miR-absent-5p", "effect": "crispr_ko"},
                    results_dir,
                )

    def test_r4_03_gene_isoform_ratios_shared_between_forward_and_reverse_mirage_with_explicit_scope(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r4_isoform_reverse.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                expr: dict[str, float] = {}
                for i in range(1, 30):
                    expr[f"T451_{i:02d}"] = 40.0
                for f_idx in range(1, 18):
                    for g_idx in range(1, 9):
                        expr[f"BG_F{f_idx:02d}_{g_idx:02d}"] = 25.0 + 3.0 * g_idx
                for u_idx in range(1, 81):
                    expr[f"UNTARG_{u_idx:03d}"] = 30.0 + (u_idx % 15)
                add_expression_profile(conn, "liver", "normal", "isoform_rev_fixture", expr)
                add_mirna(conn, "hsa-miR-451a", "AAACCGUUACCAUUACUGAGUU", ["miR-451a"])
                add_family(conn, "hsa-miR-451a", "miR-451")
                for i in range(1, 30):
                    add_prediction(conn, "miR-451", f"T451_{i:02d}", -0.65, 97, 2, mean_isoform_ratio=1.0)
                for f_idx in range(1, 18):
                    m_bg = f"hsa-miR-bg{f_idx}-5p"
                    f_bg = f"fam-bg{f_idx}"
                    add_mirna(conn, m_bg, f"UGAGGUAGUAGGUUGUAUAG{'ACGU'[f_idx % 4]}U", [f"miR-bg{f_idx}-5p"])
                    add_family(conn, m_bg, f_bg)
                    for g_idx in range(1, 9):
                        add_prediction(
                            conn,
                            f_bg,
                            f"BG_F{f_idx:02d}_{g_idx:02d}",
                            -0.25 - 0.05 * f_idx,
                            88,
                            1 + (f_idx % 2),
                            mean_isoform_ratio=1.0,
                        )
                conn.commit()
            finally:
                conn.close()

            zero_iso_for_451 = {f"T451_{i:02d}": 0.0 for i in range(1, 30)}
            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-451a,200\nhsa-miR-bg1-5p,800\n",
                    "options": {
                        "maxMirnaMolecules": 200,
                        "maxMrnaMolecules": 4000,
                        "geneIsoformRatios": zero_iso_for_451,
                        "randomSeed": 19,
                    },
                },
                results_dir,
            )
            jid = base["jobId"]

            # 1. Forward perturbation sees 0 targetable 3'UTR candidates for hsa-miR-451a
            fwd = run_option_mirna_perturbation(
                db,
                {"jobId": jid, "mirna": "hsa-miR-451a", "effect": "mimic_25pct"},
                results_dir,
            )
            self.assertEqual(fwd["sampleExpressedTargetCount"], 0)

            # 2. Observed RNA-seq has strong 4-fold repression of all 29 T451 genes, yet sample geneIsoformRatios=0
            rng = random.Random(55)
            obs_lines = ["Gene_Symbol,TPM"]
            for g, v in sorted(expr.items()):
                if g.startswith("T451_"):
                    obs_lines.append(f"{g},{v * 0.22:.4f}")
                else:
                    obs_lines.append(f"{g},{v * math.pow(2.0, rng.gauss(0.0, 0.08)):.4f}")
            obs_text = "\n".join(obs_lines)

            rev_sample = run_option_reverse_mirage(
                db,
                {"jobId": jid, "observedRnaText": obs_text},
                results_dir,
            )
            self.assertEqual(rev_sample["targetScoreScope"], "sample_isoform_weighted")
            self.assertTrue(rev_sample["sampleIsoformRatiosApplied"])
            self.assertEqual(rev_sample["isoformSilencedTargetPairs"], 29)
            self.assertFalse(rev_sample["significantDriverDetected"])
            self.assertIn("miR-451", rev_sample["isoformSilencedReferenceOnlyFamilies"])

            # 3. Reference-DB-unadjusted scope evaluates all 29 DB targets AND explicitly marks significance as reference_db_unadjusted_only!
            rev_ref = run_option_reverse_mirage(
                db,
                {
                    "jobId": jid,
                    "observedRnaText": obs_text,
                    "targetScoreScope": "reference_db_unadjusted",
                },
                results_dir,
            )
            self.assertEqual(rev_ref["targetScoreScope"], "reference_db_unadjusted")
            self.assertFalse(rev_ref["significantDriverDetected"])
            self.assertTrue(rev_ref["profileEnrichmentCandidateDetected"])
            top1 = rev_ref["topDrivers"][0]
            self.assertEqual(top1["seed_family"], "miR-451")
            self.assertEqual(top1["evaluated_targets"], 29)
            self.assertFalse(top1["is_significant"])
            self.assertTrue(top1["within_profile_enrichment_notable"])
            self.assertTrue(top1["reference_db_enrichment_notable"])
            self.assertFalse(top1["sample_isoform_enrichment_notable"])
            self.assertEqual(top1["significance_scope_summary"], "reference_db_unadjusted_only")

    def test_r4_04_zero_perturbation_convergence_is_indeterminate_and_floor_violating_resolutions_excluded(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r4_conv_zero.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                conn.commit()
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-demo-a-5p,100\n",
                    "options": {"maxMirnaMolecules": 192, "maxMrnaMolecules": 4000, "randomSeed": 33},
                },
                results_dir,
            )
            # KO of absent hsa-miR-demo-c-3p -> zero effective perturbation; fixedRatio=0.048 on [1000, 2000, 4000]
            sens = run_option_stoichiometry_sensitivity(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-demo-c-3p",
                    "effect": "crispr_ko",
                    "fixedRatio": 0.048,
                    "resolutionMrnaMolecules": [1000, 2000, 4000],
                    "evalMrnaMolecules": 5000,
                },
                results_dir,
            )
            # 1000 (48<100 -> 0.100) and 2000 (96<100 -> 0.050) MUST be excluded from fixedRatioConvergence!
            excl_mrna = [x["mrnaMolecules"] for x in sens["excludedFixedRatioResolutions"]]
            self.assertEqual(excl_mrna, [1000, 2000])
            self.assertEqual(len(sens["fixedRatioConvergence"]), 1)
            only_row = sens["fixedRatioConvergence"][0]
            self.assertEqual(only_row["mrnaMolecules"], 4000)
            self.assertAlmostEqual(only_row["stoichiometryRatio"], 0.048, places=6)

            # Zero-change data MUST report None ("算出不能" / "評価対象なし"), NEVER 1.0!
            self.assertEqual(sens["convergenceStatus"], "indeterminate_no_changed_genes")
            self.assertIsNone(only_row["spearmanRankCorr"])
            self.assertEqual(only_row["spearmanStatus"], "算出不能")
            self.assertIsNone(only_row["top20Jaccard"])
            self.assertIsNone(only_row["top20OverlapWithMaxRes"])
            self.assertEqual(only_row["top20Status"], "評価対象なし")
            for srow in sens["stoichiometryRatioSweep"]:
                self.assertIsNone(srow["spearmanRankCorr"])
                self.assertIsNone(srow["top20Jaccard"])
                self.assertEqual(srow["top20Status"], "評価対象なし")

    def test_r4_05_headerless_three_column_rna_table_resolves_col_n_and_swaps_sample_predictions(self) -> None:
        headerless_3col = "\n".join(
            [
                "DEMO_GENE_01,100,900",
                "DEMO_GENE_02,900,100",
                "DEMO_GENE_03,200,200",
                "DEMO_GENE_04,200,200",
                "DEMO_GENE_05,200,200",
            ]
        )
        # Ambiguous without valueColumn
        with self.assertRaisesRegex(ValueError, "specify valueColumn"):
            parse_rna_table_with_provenance(headerless_3col, "headerless.csv")
        # Out-of-bounds or named column on headerless table must fail cleanly
        with self.assertRaisesRegex(ValueError, "out of range"):
            parse_rna_table_with_provenance(headerless_3col, "headerless.csv", value_column="col_4")
        with self.assertRaisesRegex(ValueError, "no column names"):
            parse_rna_table_with_provenance(headerless_3col, "headerless.csv", value_column="TPM")

        tpm_col2, _, _, prov2 = parse_rna_table_with_provenance(
            headerless_3col, "headerless.csv", value_column="col_2"
        )
        tpm_col3, _, _, prov3 = parse_rna_table_with_provenance(
            headerless_3col, "headerless.csv", value_column="col_3"
        )
        self.assertEqual(prov2["selectedValueColumn"], "col_2")
        self.assertEqual(prov3["selectedValueColumn"], "col_3")
        self.assertAlmostEqual(tpm_col2["DEMO_GENE_01"], tpm_col3["DEMO_GENE_02"], places=6)
        self.assertAlmostEqual(tpm_col2["DEMO_GENE_02"], tpm_col3["DEMO_GENE_01"], places=6)
        self.assertNotAlmostEqual(tpm_col2["DEMO_GENE_01"], tpm_col3["DEMO_GENE_01"], places=2)

        # End-to-end run_analysis + perturbation swaps Data A & Data B TPMs when col_2 vs col_3 is selected!
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r4_headerless_e2e.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                conn.commit()
            finally:
                conn.close()

            b64_rna = base64.b64encode(headerless_3col.encode("utf-8")).decode("ascii")
            res_c2 = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-demo-a-5p,80\nhsa-miR-demo-b-5p,20\n",
                    "baselineRnaBase64": b64_rna,
                    "baselineRnaFileName": "two_samples_noheader.csv",
                    "baselineValueColumn": "col_2",
                    "options": {"maxMirnaMolecules": 120, "maxMrnaMolecules": 2000, "randomSeed": 11},
                },
                results_dir,
            )
            res_c3 = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-demo-a-5p,80\nhsa-miR-demo-b-5p,20\n",
                    "baselineRnaBase64": b64_rna,
                    "baselineRnaFileName": "two_samples_noheader.csv",
                    "baselineValueColumn": "col_3",
                    "options": {"maxMirnaMolecules": 120, "maxMrnaMolecules": 2000, "randomSeed": 11},
                },
                results_dir,
            )
            self.assertEqual(res_c2["rnaInputProvenance"]["selectedValueColumn"], "col_2")
            self.assertEqual(res_c3["rnaInputProvenance"]["selectedValueColumn"], "col_3")
            pert_c2 = run_option_mirna_perturbation(
                db,
                {"jobId": res_c2["jobId"], "mirna": "hsa-miR-demo-a-5p", "effect": "mimic_25pct"},
                results_dir,
            )
            pert_c3 = run_option_mirna_perturbation(
                db,
                {"jobId": res_c3["jobId"], "mirna": "hsa-miR-demo-a-5p", "effect": "mimic_25pct"},
                results_dir,
            )
            with (results_dir / res_c2["jobId"] / pert_c2["files"]["dataB"].rsplit("/", 1)[-1]).open() as f2:
                map2 = {r["Gene_Symbol"]: float(r["dataB_tpm"]) for r in csv.DictReader(f2)}
            with (results_dir / res_c3["jobId"] / pert_c3["files"]["dataB"].rsplit("/", 1)[-1]).open() as f3:
                map3 = {r["Gene_Symbol"]: float(r["dataB_tpm"]) for r in csv.DictReader(f3)}
            self.assertLess(map2["DEMO_GENE_01"], map2["DEMO_GENE_02"])
            self.assertGreater(map3["DEMO_GENE_01"], map3["DEMO_GENE_02"])


class Round5V120ScientificRegressionTests(unittest.TestCase):
    """Regression suite for Round-5 v1.2.0 reproducibility, site-level 3'UTR, continuous Langmuir, isomiR & locus fixes."""

    def test_r5_01_db_content_hash_and_model_version_verification_and_zero_perturbation_identity(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db1 = root / "ref_v1.sqlite"
            db2 = root / "ref_v2_mutated.sqlite"
            results_dir = root / "results"

            for db_target, extra_pred in ((db1, False), (db2, True)):
                conn = sqlite3.connect(db_target)
                try:
                    apply_schema(conn)
                    seed_tissues(conn)
                    seed_demo_data(conn)
                    add_mirna(conn, "hsa-miR-absent-5p", "UAAAGUGCUUAUAGUGCAGGUAG", ["miR-absent-5p"])
                    add_family(conn, "hsa-miR-absent-5p", "fam-absent")
                    add_prediction(conn, "fam-absent", "DEMO_GENE_01", -0.55, 97, 2)
                    if extra_pred:
                        # Different DB target repertoire on an expressed miRNA
                        add_prediction(conn, "demo-family-a", "DEMO_GENE_04", -0.88, 99, 3)
                    conn.commit()
                finally:
                    conn.close()

            self.assertNotEqual(
                compute_reference_db_content_hash(db1),
                compute_reference_db_content_hash(db2),
            )

            for match_mode in ("stable_da", "continuous_langmuir", "no_competition"):
                base = run_analysis(
                    db1,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-demo-a-5p,70\nhsa-miR-demo-b-5p,30\n",
                        "options": {
                            "matchingMode": match_mode,
                            "maxMirnaMolecules": 200,
                            "maxMrnaMolecules": 4000,
                            "randomSeed": 42,
                        },
                    },
                    results_dir,
                )
                jid = base["jobId"]
                self.assertEqual(base["modelVersion"], MODEL_VERSION)
                self.assertEqual(base["dbContentHash"], compute_reference_db_content_hash(db1))

                # 1. Zero perturbation ("no_change" and absent-miRNA KO) must yield exact 0.0 log2FC across 100% of genes
                for eff_code, mir_name in (("no_change", "hsa-miR-demo-a-5p"), ("crispr_ko", "hsa-miR-absent-5p")):
                    zero_res = run_option_mirna_perturbation(
                        db1,
                        {"jobId": jid, "mirna": mir_name, "effect": eff_code, "tfCascadeMode": "off"},
                        results_dir,
                    )
                    self.assertEqual(zero_res["summary"]["moleculeChangedGenes"], 0)
                    csv_name = zero_res["files"]["dataB"].rsplit("/", 1)[-1]
                    with (results_dir / jid / csv_name).open("r", encoding="utf-8") as fh:
                        for row in csv.DictReader(fh):
                            self.assertEqual(float(row["log2_fold_change"]), 0.0)
                            self.assertEqual(float(row["compositional_tpm_log2fc"]), 0.0)

                # 2. Swapping to db2 with different target predictions MUST be rejected before computing Data B!
                with self.assertRaisesRegex(ValueError, "Reference database content mismatch"):
                    run_option_mirna_perturbation(
                        db2,
                        {"jobId": jid, "mirna": "hsa-miR-absent-5p", "effect": "crispr_ko"},
                        results_dir,
                    )

            # 3. Missing modelVersion or modelVersion="0.1.0" with all other provenance keys present MUST fail!
            state_path = results_dir / jid / "analysis_state.json"
            orig_state = json.loads(state_path.read_text(encoding="utf-8"))
            for bad_ver in (None, "0.1.0"):
                tampered = dict(orig_state)
                if bad_ver is None:
                    tampered.pop("modelVersion", None)
                else:
                    tampered["modelVersion"] = bad_ver
                state_path.write_text(json.dumps(tampered), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "Model version mismatch"):
                    run_option_mirna_perturbation(
                        db1,
                        {"jobId": jid, "mirna": "hsa-miR-absent-5p", "effect": "crispr_ko"},
                        results_dir,
                    )

    def test_r5_02_deduplicated_realized_stoichiometry_ratios_guard_clamped_sweeps(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r5_stoich.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                conn.commit()
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-demo-a-5p,60\nhsa-miR-demo-b-5p,40\n",
                    "options": {"maxMirnaMolecules": 120, "maxMrnaMolecules": 2500, "randomSeed": 7},
                },
                results_dir,
            )

            # Exact review scenario: mRNA=1000, ratios=[0.01, 0.03, 0.05] -> all clamp to 100/1000 = 0.10 (1 distinct ratio!)
            clamped = run_option_stoichiometry_sensitivity(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-demo-a-5p",
                    "effect": "mimic_25pct",
                    "evalMrnaMolecules": 1000,
                    "stoichiometryRatios": [0.01, 0.03, 0.05],
                },
                results_dir,
            )
            self.assertEqual(clamped["requestedRatioCount"], 3)
            self.assertEqual(clamped["distinctRealizedRatioCount"], 1)
            self.assertEqual(clamped["distinctRealizedRatios"], [0.1])
            self.assertEqual(
                clamped["robustnessStatus"],
                "indeterminate_fewer_than_two_distinct_realized_ratios",
            )
            self.assertEqual(clamped["stoichiometryRobustTargets"], [])

            # Partial clamping: [0.01, 0.03, 0.15, 0.25] at mRNA=1000 -> realized [0.10, 0.15, 0.25] (3 distinct ratios!)
            partial = run_option_stoichiometry_sensitivity(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-demo-a-5p",
                    "effect": "mimic_25pct",
                    "evalMrnaMolecules": 1000,
                    "stoichiometryRatios": [0.01, 0.03, 0.15, 0.25],
                },
                results_dir,
            )
            self.assertEqual(partial["requestedRatioCount"], 4)
            self.assertEqual(partial["distinctRealizedRatioCount"], 3)
            self.assertEqual(partial["distinctRealizedRatios"], [0.1, 0.15, 0.25])
            self.assertEqual(partial["robustnessStatus"], "evaluated")
            for rob in partial["stoichiometryRobustTargets"]:
                self.assertEqual(rob["testedRatios"], 3)
                self.assertLessEqual(rob["ratiosInTop20"], 3)
                self.assertTrue(rob["directionConsistent"])

    def test_r5_03_within_gene_binding_site_utr_shortening_without_air_double_counting(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r5_site_utr.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                apply_schema(conn)
                seed_tissues(conn)
                expr = {"GENE_APA": 200.0}
                for idx in range(1, 25):
                    expr[f"BG_GENE_{idx:02d}"] = 100.0
                add_expression_profile(conn, "liver", "normal", "demo liver", expr)

                add_mirna(conn, "hsa-miR-prox-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["miR-prox-5p"])
                add_mirna(conn, "hsa-miR-dist-5p", "UACCCUGUAGAUCCGAAUUUGUG", ["miR-dist-5p"])
                add_family(conn, "hsa-miR-prox-5p", "fam-prox")
                add_family(conn, "hsa-miR-dist-5p", "fam-dist")

                # Same gene GENE_APA carries BOTH a proximal site (180-187) and a distal site (2200-2207).
                # Reference DB has default_site_air=0.50 (so weighted_context_score = -0.22 while unadjusted = -0.44).
                for fam_k, us, ue in (("fam-prox", 180, 187), ("fam-dist", 2200, 2207)):
                    conn.execute(
                        """
                        INSERT OR REPLACE INTO target_prediction (
                          targetscan_family, gene_symbol, context_score, context_score_percentile,
                          weighted_context_score, weighted_context_score_percentile, site_count,
                          representative_transcript_id, site_type_summary, utr_span, mean_isoform_ratio, source
                        ) VALUES (?, 'GENE_APA', -0.44, 98, -0.22, 95, 1, 'TX_LONG', '8mer', ?, 0.50, 'demo')
                        """,
                        (fam_k, f"{us}-{ue}"),
                    )
                    add_binding_site(
                        conn,
                        fam_k,
                        "GENE_APA",
                        "TX_LONG",
                        us,
                        ue,
                        "8mer",
                        -0.44,
                        weighted_context_score=-0.22,
                        default_site_air=0.50,
                        predicted_ln_kd=-4.6,
                    )
                for idx in range(1, 6):
                    add_prediction(conn, "fam-prox", f"BG_GENE_{idx:02d}", -0.35, 95, 1)
                    add_prediction(conn, "fam-dist", f"BG_GENE_{idx + 5:02d}", -0.35, 95, 1)
                conn.commit()

                # Direct check of zero AIR double-counting on load_candidates:
                # In a sample expressing 100% short 3'UTR (utrLengthNt=600), proximal site gets u=1.0 -> -0.44 (NOT -0.22!),
                # whereas distal site (2200-2207 > 600) on the EXACT SAME GENE gets u=0.0 -> excluded!
                utr_short = {
                    "GENE_APA": [
                        {"transcriptId": "TX_SHORT", "utrLengthNt": 600, "expressionShare": 1.0},
                        {"transcriptId": "TX_LONG", "utrLengthNt": 3000, "expressionShare": 0.0},
                    ]
                }
                granks = {g: i + 1 for i, g in enumerate(sorted(expr))}
                prox_cands = load_candidates(conn, "hsa-miR-prox-5p", granks, utr_isoform_profiles=utr_short)
                dist_cands = load_candidates(conn, "hsa-miR-dist-5p", granks, utr_isoform_profiles=utr_short)
                prox_by_g = {c.gene_symbol: c for c in prox_cands}
                dist_by_g = {c.gene_symbol: c for c in dist_cands}
                self.assertIn("GENE_APA", prox_by_g)
                self.assertAlmostEqual(float(prox_by_g["GENE_APA"].weighted_context_score or 0.0), -0.44, places=5)
                self.assertNotIn("GENE_APA", dist_by_g)
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-prox-5p,50\nhsa-miR-dist-5p,50\n",
                    "utrIsoformProfiles": utr_short,
                    "options": {
                        "matchingMode": "continuous_langmuir",
                        "maxMirnaMolecules": 300,
                        "maxMrnaMolecules": 5000,
                        "randomSeed": 19,
                    },
                },
                results_dir,
            )
            self.assertEqual(base["utrUsageMode"], "site_level_isoform_sum")

            pert_prox = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-prox-5p", "effect": "mimic_25pct", "tfCascadeMode": "off"},
                results_dir,
            )
            pert_dist = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-dist-5p", "effect": "mimic_25pct", "tfCascadeMode": "off"},
                results_dir,
            )
            with (results_dir / base["jobId"] / pert_prox["files"]["dataB"].rsplit("/", 1)[-1]).open() as f_p:
                lfc_prox_apa = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(f_p)}["GENE_APA"]
            with (results_dir / base["jobId"] / pert_dist["files"]["dataB"].rsplit("/", 1)[-1]).open() as f_d:
                lfc_dist_apa = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(f_d)}["GENE_APA"]
            # Within the exact same gene GENE_APA, proximal MRE is repressed on mimic & strongly de-repressed on KO,
            # while distal MRE (silenced by 3'UTR shortening) experiences zero direct repression or KO de-repression!
            self.assertLess(lfc_prox_apa, -0.04)
            self.assertGreater(lfc_dist_apa, 0.0)

            ko_prox = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-prox-5p", "effect": "crispr_ko", "tfCascadeMode": "off"},
                results_dir,
            )
            ko_dist = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-dist-5p", "effect": "crispr_ko", "tfCascadeMode": "off"},
                results_dir,
            )
            with (results_dir / base["jobId"] / ko_prox["files"]["dataB"].rsplit("/", 1)[-1]).open() as f_kp:
                ko_lfc_prox = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(f_kp)}["GENE_APA"]
            with (results_dir / base["jobId"] / ko_dist["files"]["dataB"].rsplit("/", 1)[-1]).open() as f_kd:
                ko_lfc_dist = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(f_kd)}["GENE_APA"]
            self.assertGreater(ko_lfc_prox, 0.10)
            self.assertLessEqual(ko_lfc_dist, 0.0)

    def test_r5_04_four_stage_prediction_funnel_and_continuous_langmuir_vs_no_competition(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r5_funnel.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                expr: dict[str, float] = {}
                for i in range(1, 41):
                    expr[f"TARG_{i:02d}"] = 20.0 if i <= 10 else 2.0
                for i in range(1, 21):
                    expr[f"ENDO_TARG_{i:02d}"] = 50.0
                add_expression_profile(conn, "liver", "normal", "demo liver", expr)
                add_mirna(conn, "hsa-miR-exo-5p", "UUAAUGCUAAUCGUGAUAGGGGU", ["miR-exo-5p"])
                add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
                add_family(conn, "hsa-miR-exo-5p", "fam-exo")
                add_family(conn, "hsa-let-7a-5p", "fam-let7")
                for i in range(1, 41):
                    cs = -0.55 if i <= 8 else (-0.12 - 0.005 * (40 - i))
                    add_prediction(conn, "fam-exo", f"TARG_{i:02d}", cs, 90, 1)
                    add_binding_site(conn, "fam-exo", f"TARG_{i:02d}", "ENST_EXO", 100, 107, "8mer", cs, weighted_context_score=cs, predicted_ln_kd=cs * 8.5)
                for i in range(1, 21):
                    add_prediction(conn, "fam-let7", f"ENDO_TARG_{i:02d}", -0.50, 98, 2)
                    add_binding_site(conn, "fam-let7", f"ENDO_TARG_{i:02d}", "ENST_LET7", 150, 157, "8mer", -0.50, weighted_context_score=-0.50, predicted_ln_kd=-4.8)
                conn.commit()
            finally:
                conn.close()

            # Discrete stable_da at low resolution exhibits Stage-3 integer occupancy cutoff zeros on weak targets
            base_da = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-let-7a-5p,1000\n",
                    "options": {"matchingMode": "stable_da", "maxMirnaMolecules": 100, "maxMrnaMolecules": 1500, "randomSeed": 5},
                },
                results_dir,
            )
            pert_da = run_option_mirna_perturbation(
                db,
                {"jobId": base_da["jobId"], "mirna": "hsa-miR-exo-5p", "effect": "mimic_15pct", "tfCascadeMode": "off"},
                results_dir,
            )
            f_da = pert_da["predictionFunnel"]
            self.assertEqual(f_da["stage1DbCandidateGenes"], 40)
            self.assertGreater(f_da["dropoutStage3UnchangedAgo2Occupancy"], 0)

            # Continuous Langmuir eliminates Stage-3 discretization zeros AND captures endogenous let-7 AGO2 relief!
            base_cl = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-let-7a-5p,1000\n",
                    "options": {"matchingMode": "continuous_langmuir", "maxMirnaMolecules": 100, "maxMrnaMolecules": 1500, "randomSeed": 5},
                },
                results_dir,
            )
            pert_cl = run_option_mirna_perturbation(
                db,
                {"jobId": base_cl["jobId"], "mirna": "hsa-miR-exo-5p", "effect": "mimic_25pct", "tfCascadeMode": "off"},
                results_dir,
            )
            f_cl = pert_cl["predictionFunnel"]
            self.assertEqual(f_cl["stage1DbCandidateGenes"], 40)
            self.assertEqual(f_cl["dropoutStage3UnchangedAgo2Occupancy"], 0)
            self.assertEqual(f_cl["stage4NonzeroPredictedLog2fc"], 40)

            # No-competition control produces exact 0.0 shift on ENDO_TARG_* non-targets
            base_nc = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-let-7a-5p,1000\n",
                    "options": {"matchingMode": "no_competition", "maxMirnaMolecules": 100, "maxMrnaMolecules": 1500, "randomSeed": 5},
                },
                results_dir,
            )
            pert_nc = run_option_mirna_perturbation(
                db,
                {"jobId": base_nc["jobId"], "mirna": "hsa-miR-exo-5p", "effect": "mimic_25pct", "tfCascadeMode": "off"},
                results_dir,
            )
            with (results_dir / base_cl["jobId"] / pert_cl["files"]["dataB"].rsplit("/", 1)[-1]).open() as f1:
                cl_endo = float({r["Gene_Symbol"]: r["log2_fold_change"] for r in csv.DictReader(f1)}["ENDO_TARG_01"])
            with (results_dir / base_nc["jobId"] / pert_nc["files"]["dataB"].rsplit("/", 1)[-1]).open() as f2:
                nc_endo = float({r["Gene_Symbol"]: r["log2_fold_change"] for r in csv.DictReader(f2)}["ENDO_TARG_01"])
            self.assertGreater(cl_endo, 0.005)
            self.assertEqual(nc_endo, 0.0)

    def test_r5_05_isomir_three_tier_evidence_and_locus_contribution_uncertainty_and_reverse_replicates(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r5_isomir_locus.sqlite"
            results_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                expr = {"REEP5": 150.0, "DAAM1": 150.0, "ALDH1A3": 150.0, "CHIMERA_GENE": 120.0, "TARG_125B": 180.0}
                for idx in range(1, 35):
                    expr[f"BG_{idx:02d}"] = 100.0
                add_expression_profile(conn, "liver", "normal", "demo liver", expr)

                # Chondrocyte miR-140-3p.2 (UACCACAGGGUAGAACCACGG) vs +1 nt trimmed miR-140-3p.1 (ACCACAGGGUAGAACCACGGAC)
                add_mirna(conn, "hsa-miR-140-3p.2", "UACCACAGGGUAGAACCACGG", ["miR-140-3p.2"])
                add_mirna(conn, "hsa-miR-140-3p.1", "ACCACAGGGUAGAACCACGGAC", ["miR-140-3p.1"])
                add_family(conn, "hsa-miR-140-3p.2", "fam-140-3p.2")
                add_family(conn, "hsa-miR-140-3p.1", "fam-140-3p.1")
                # REEP5 registered only under .2 as strong 8mer (-0.504) -> .1 retains 6mer via shifted seed!
                add_prediction(conn, "fam-140-3p.2", "REEP5", -0.504, 99, 1, site_type_summary="8mer", utr_span="611-618")
                add_binding_site(conn, "fam-140-3p.2", "REEP5", "ENST_REEP5", 611, 618, "8mer", -0.504, weighted_context_score=-0.504, predicted_ln_kd=-5.2)
                # DAAM1 & ALDH1A3 have strong .1 sites (-0.295, -0.220) and weak .2 sites (-0.06)
                add_prediction(conn, "fam-140-3p.1", "DAAM1", -0.295, 96, 1, site_type_summary="8mer", utr_span="1389-1396")
                add_binding_site(conn, "fam-140-3p.1", "DAAM1", "ENST_DAAM1", 1389, 1396, "8mer", -0.295, weighted_context_score=-0.295, predicted_ln_kd=-5.08)
                add_prediction(conn, "fam-140-3p.2", "DAAM1", -0.060, 60, 1, site_type_summary="7mer-A1", utr_span="1716-1722")
                add_binding_site(conn, "fam-140-3p.2", "DAAM1", "ENST_DAAM1", 1716, 1722, "7mer-A1", -0.060, weighted_context_score=-0.050, predicted_ln_kd=-1.8)
                add_prediction(conn, "fam-140-3p.1", "ALDH1A3", -0.220, 93, 1, site_type_summary="7mer-m8", utr_span="1749-1755")
                add_binding_site(conn, "fam-140-3p.1", "ALDH1A3", "ENST_ALDH1A3", 1749, 1755, "7mer-m8", -0.220, weighted_context_score=-0.220, predicted_ln_kd=-3.8)

                # Multi-locus hsa-miR-125b-5p across MIR125B1 (125b-1-3p) & MIR125B2 (125b-2-3p)
                add_mirna(conn, "hsa-miR-125b-5p", "UCCCUGAGACCCUAACUUGUGA", ["miR-125b-5p"])
                add_mirna(conn, "hsa-miR-125b-1-3p", "ACGGGUUAGGCUCUUGGGAGCU", ["miR-125b-1-3p"])
                add_mirna(conn, "hsa-miR-125b-2-3p", "UCACAAGUCAGGCUCUUGGGAC", ["miR-125b-2-3p"])
                add_family(conn, "hsa-miR-125b-5p", "fam-125b-5p")
                add_prediction(conn, "fam-125b-5p", "TARG_125B", -0.60, 99, 2)
                add_binding_site(conn, "fam-125b-5p", "TARG_125B", "ENST_T125", 300, 307, "8mer", -0.60, weighted_context_score=-0.60, predicted_ln_kd=-5.4)
                for idx in range(1, 7):
                    add_prediction(conn, "fam-125b-5p", f"BG_{idx:02d}", -0.45, 96, 1)
                    add_binding_site(conn, "fam-125b-5p", f"BG_{idx:02d}", f"ENST_BG{idx}", 400, 407, "8mer", -0.45, weighted_context_score=-0.45, predicted_ln_kd=-4.5)
                conn.commit()
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": (
                        "miRNA,expression\n"
                        "hsa-miR-140-3p.2,250\n"
                        "hsa-miR-140-3p.1,750\n"
                        "hsa-miR-125b-5p,1200\n"
                        "hsa-miR-125b-1-3p,980\n"
                        "hsa-miR-125b-2-3p,2\n"
                    ),
                    "options": {"matchingMode": "continuous_langmuir", "maxMirnaMolecules": 400, "maxMrnaMolecules": 5000, "randomSeed": 13},
                },
                results_dir,
            )

            # A. 5' isomiR: db_only misses shared REEP5 on .1, whereas db_plus_sequence_shifted recovers shared REEP5
            # while preserving .1 selectivity on DAAM1 & ALDH1A3, and Tier 3 experimentalBindingSites tags CHIMERA_GENE!
            iso_db_only = run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_only",
                },
                results_dir,
            )
            comp_db_only = {r["Gene_Symbol"]: r for r in iso_db_only["geneLevelIsomirComparison"]}
            self.assertEqual(comp_db_only["REEP5"]["rewiring_class"], "canonical_only_target")

            iso_3tier = run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_experimental",
                    "experimentalBindingSites": [
                        {"mirna": "hsa-miR-140-3p.1", "geneSymbol": "CHIMERA_GENE", "chimeraReads": 40, "utrStart": 500, "utrEnd": 508}
                    ],
                },
                results_dir,
            )
            comp_3tier = {r["Gene_Symbol"]: r for r in iso_3tier["geneLevelIsomirComparison"]}
            self.assertEqual(comp_3tier["REEP5"]["rewiring_class"], "shared_dual_target")
            self.assertEqual(comp_3tier["REEP5"]["canonical_evidence_tier"], "reference_db")
            self.assertEqual(comp_3tier["REEP5"]["isomir_a_evidence_tier"], "sequence_derived_shifted_seed")
            self.assertLess(comp_3tier["REEP5"]["canonical_only_predicted_log2fc"], -0.10)
            # Under v1.3.0 single-guide AGO2 conservation (no __extra__ double-counting), hsa-miR-140-3p.1 shares
            # one finite AGO2 pool across its 8mer DB targets (DAAM1, ALDH1A3) and REEP5's retained 6mer (-0.0205).
            self.assertLess(comp_3tier["REEP5"]["isomir_a_only_predicted_log2fc"], -0.015)
            # DAAM1 & ALDH1A3 remain strongly .1-selective
            self.assertLess(comp_3tier["DAAM1"]["selectivity_delta_log2fc_isomir_minus_canonical"], -0.095)
            self.assertLess(comp_3tier["ALDH1A3"]["selectivity_delta_log2fc_isomir_minus_canonical"], -0.025)
            self.assertGreaterEqual(comp_3tier["ALDH1A3"]["canonical_only_predicted_log2fc"], -0.002)
            # Tier 3 experimental binding site
            self.assertEqual(comp_3tier["CHIMERA_GENE"]["isomir_a_evidence_tier"], "experimental_binding_observed")

            # B. Multi-locus MIR125B1 KO uses empirical opposite-arm proxy (125b-1-3p=980 vs 125b-2-3p=2 -> ~98% loss)
            # and reports [min, max] locus-share prediction bounds!
            ko_m125_proxy = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-125b-5p", "effect": "crispr_ko", "locusId": "MIR125B1", "tfCascadeMode": "off"},
                results_dir,
            )
            ldiag = ko_m125_proxy["locusContributionDiagnostics"]
            self.assertEqual(ldiag["locusShareBasis"], "sister_arm_empirical_proxy")
            self.assertLess(ko_m125_proxy["perArmRetention"]["hsa-miR-125b-5p"], 0.05)
            self.assertGreaterEqual(ldiag["locusDirectionRobustDirectTargetCount"], 1)

            # C. Multi-replicate Reverse MiRAGE with donor blocks computes CAMERA VIF & block-preserving permutation p-values
            rng = random.Random(99)
            ctrl_reps = []
            trt_reps = []
            blocks = ["donor_1", "donor_2", "donor_3", "donor_4"]
            for b_i in range(4):
                donor_shift = 1.0 + 0.15 * b_i
                c_r = {g: v * donor_shift * (1.0 + rng.uniform(-0.04, 0.04)) for g, v in expr.items()}
                t_r = dict(c_r)
                t_r["TARG_125B"] *= 2.4
                for idx in range(1, 7):
                    t_r[f"BG_{idx:02d}"] *= 2.1
                ctrl_reps.append(c_r)
                trt_reps.append(t_r)
            rev_rep = run_option_reverse_mirage(
                db,
                {
                    "jobId": base["jobId"],
                    "controlReplicates": ctrl_reps,
                    "treatmentReplicates": trt_reps,
                    "replicateBlocks": {"control": blocks, "treatment": blocks},
                    "permutationCount": 80,
                },
                results_dir,
            )
            self.assertEqual(rev_rep["statisticalInputMode"], "multi_replicate_matrix")
            self.assertGreater(rev_rep["permutationsEvaluated"], 0)
            self.assertEqual(rev_rep["topDrivers"][0]["seed_family"], "fam-125b-5p")
            self.assertEqual(rev_rep["topDrivers"][0]["inferred_direction"], "downregulated_driver")
            self.assertIsNotNone(rev_rep["topDrivers"][0]["empirical_permutation_p_value"])
            self.assertGreaterEqual(rev_rep["topDrivers"][0]["camera_vif"], 1.0)


class Round6V130ScientificRegressionTests(unittest.TestCase):
    def _build_r6_db(self, db_path: Path) -> None:
        conn = sqlite3.connect(db_path)
        try:
            apply_schema(conn)
            seed_tissues(conn)
            expr = {
                "SHARED_TARGET": 120.0,
                "EXTRA_TARGET": 80.0,
                "SPONGE_HIGH": 4500.0,
                "BYSTANDER_TARG": 40.0,
                "ALE_GENE": 60.0,
                "APA_GENE": 60.0,
                "MIR125_TARG": 45.0,
            }
            for idx in range(1, 26):
                expr[f"BG_R6_{idx:02d}"] = 100.0 + idx * 5.0
            for tcode in ("liver", "colon", "lung", "breast"):
                for cond in ("normal", "cancer"):
                    add_expression_profile(conn, tcode, cond, f"{tcode}_{cond}_r6", expr)

            add_mirna(conn, "hsa-miR-140-3p.2", "UACCACAGGGUAGAACCACGG", ["miR-140-3p.2"])
            add_mirna(conn, "hsa-miR-140-3p.1", "ACCACAGGGUAGAACCACGGAC", ["miR-140-3p.1"])
            add_mirna(conn, "hsa-miR-21-5p", "UAGCUUAUCAGACUGAUGUUGA", ["miR-21-5p"])
            add_mirna(conn, "hsa-miR-125b-5p", "UCCCUGAGACCCUAACUUGUGA", ["miR-125b-5p"])
            add_mirna(conn, "hsa-miR-125b-1-3p", "ACGGGUUAGGCUCUUGGGAGCU", ["miR-125b-1-3p"])
            add_mirna(conn, "hsa-miR-125b-2-3p", "UCACAAGUCAGGCUCUUGGGAC", ["miR-125b-2-3p"])

            add_family(conn, "hsa-miR-140-3p.2", "fam-140-3p.2")
            add_family(conn, "hsa-miR-140-3p.1", "fam-140-3p.1")
            add_family(conn, "hsa-miR-21-5p", "fam-21-5p")
            add_family(conn, "hsa-miR-125b-5p", "fam-125b-5p")
            add_family(conn, "hsa-miR-125b-1-3p", "fam-125b-1-3p")
            add_family(conn, "hsa-miR-125b-2-3p", "fam-125b-2-3p")

            # Identical coordinate (100, 108) on SHARED_TARGET shared by two distinct families (steric overlap test)
            add_prediction(conn, "fam-140-3p.2", "SHARED_TARGET", -0.52, 97, 1, "ENST_SHARED.1", "8mer", "100-108", 1.0)
            add_binding_site(conn, "fam-140-3p.2", "SHARED_TARGET", "ENST_SHARED.1", 100, 108, "8mer", -0.52, -0.52, 1.0, -4.6)
            add_prediction(conn, "fam-21-5p", "SHARED_TARGET", -0.50, 96, 1, "ENST_SHARED.1", "8mer", "100-108", 1.0)
            add_binding_site(conn, "fam-21-5p", "SHARED_TARGET", "ENST_SHARED.1", 100, 108, "8mer", -0.50, -0.50, 1.0, -4.5)

            add_prediction(conn, "fam-21-5p", "BYSTANDER_TARG", -0.48, 95, 1, "ENST_BYST.1", "8mer", "150-158", 1.0)
            add_binding_site(conn, "fam-21-5p", "BYSTANDER_TARG", "ENST_BYST.1", 150, 158, "8mer", -0.48, -0.48, 1.0, -4.4)

            add_prediction(conn, "fam-140-3p.2", "SPONGE_HIGH", -0.45, 94, 2, "ENST_SPONGE.1", "8mer", "80-140", 1.0)
            add_binding_site(conn, "fam-140-3p.2", "SPONGE_HIGH", "ENST_SPONGE.1", 80, 88, "8mer", -0.25, -0.25, 1.0, -4.8)
            add_binding_site(conn, "fam-140-3p.2", "SPONGE_HIGH", "ENST_SPONGE.1", 132, 140, "8mer", -0.20, -0.20, 1.0, -4.8)

            add_prediction(conn, "fam-140-3p.1", "EXTRA_TARGET", -0.40, 92, 1, "ENST_EXTRA.1", "8mer", "200-208", 1.0)
            add_binding_site(conn, "fam-140-3p.1", "EXTRA_TARGET", "ENST_EXTRA.1", 200, 208, "8mer", -0.40, -0.40, 1.0, -4.2)

            # ALE vs Tandem APA test sites at utr_start=200..208 on transcript ENST_ALE_A.1 and ENST_APA.1
            add_prediction(conn, "fam-140-3p.2", "ALE_GENE", -0.42, 93, 1, "ENST_ALE_A.1", "8mer", "200-208", 1.0)
            add_binding_site(conn, "fam-140-3p.2", "ALE_GENE", "ENST_ALE_A.1", 200, 208, "8mer", -0.42, -0.42, 1.0, -4.3)
            add_prediction(conn, "fam-140-3p.2", "APA_GENE", -0.42, 93, 1, "ENST_APA.1", "8mer", "200-208", 1.0)
            add_binding_site(conn, "fam-140-3p.2", "APA_GENE", "ENST_APA.1", 200, 208, "8mer", -0.42, -0.42, 1.0, -4.3)

            add_prediction(conn, "fam-125b-5p", "MIR125_TARG", -0.55, 98, 2, "ENST_125.1", "8mer", "90-180", 1.0)
            add_binding_site(conn, "fam-125b-5p", "MIR125_TARG", "ENST_125.1", 90, 98, "8mer", -0.30, -0.30, 1.0, -4.7)
            add_binding_site(conn, "fam-125b-5p", "MIR125_TARG", "ENST_125.1", 172, 180, "7mer-m8", -0.25, -0.25, 1.0, -3.9)
            conn.commit()
        finally:
            conn.close()

    def test_r6_01_single_guide_ago2_conservation_site_dedup_and_shared_coordinate_competition(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r6_ago2.sqlite"
            results_dir = root / "results"
            self._build_r6_db(db)

            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                pid_row = conn.execute(
                    "SELECT profile_id FROM expression_profile WHERE tissue_code = 'liver' AND condition = 'normal'"
                ).fetchone()
                pid = int(pid_row["profile_id"])
                base_tpm = {"SHARED_TARGET": 120.0, "EXTRA_TARGET": 80.0, "BG_R6_01": 800.0}
                mirna_w = {"hsa-miR-140-3p.2": 100.0}
                sim_before = simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights=mirna_w,
                    matching_mode="continuous_langmuir",
                    max_mirna_molecules=240,
                    max_mrna_molecules=5000,
                    active_mirna_fraction=0.5,
                    repression_strength=0.8,
                    seed=17,
                    baseline_tpm=base_tpm,
                    extra_sites_by_mirna=None,
                )
                sim_after = simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights=mirna_w,
                    matching_mode="continuous_langmuir",
                    max_mirna_molecules=240,
                    max_mrna_molecules=5000,
                    active_mirna_fraction=0.5,
                    repression_strength=0.8,
                    seed=17,
                    baseline_tpm=base_tpm,
                    extra_sites_by_mirna={
                        "hsa-miR-140-3p.2": [("EXTRA_TARGET", "ENST_EXTRA.1", 200, 208, "6mer", -0.15, 1.0, 8.0)]
                    },
                )
                # (1) Total loaded guide AGO2 per mRNA is strictly invariant (0.024 -> 0.024) before vs after adding sites
                diag_before = sim_before["matching_diagnostics"]
                diag_after = sim_after["matching_diagnostics"]
                self.assertAlmostEqual(diag_before["loadedAgo2PerMrna"], 0.024, places=8)
                self.assertAlmostEqual(diag_before["loadedAgo2PerMrna"], diag_after["loadedAgo2PerMrna"], places=8)
                # (2) Exact mass conservation: free + bound == loaded (error < 1e-12)
                self.assertLess(diag_after["massConservationMaxError"], 1e-12)
                self.assertAlmostEqual(
                    diag_after["loadedAgo2PerMrna"],
                    diag_after["freeAgo2PerMrna"] + diag_after["boundAgo2PerMrna"],
                    places=7,
                )
                self.assertFalse(any(k.startswith("__extra__:") for k in sim_after["continuous_active_by_mirna"]))

                # (3) Adding experimental annotation onto an ALREADY EXISTING site (SHARED_TARGET 100..108)
                # must NOT increase total physical site count or loaded AGO2
                sim_dup_annot = simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights=mirna_w,
                    matching_mode="continuous_langmuir",
                    max_mirna_molecules=240,
                    max_mrna_molecules=5000,
                    active_mirna_fraction=0.5,
                    repression_strength=0.8,
                    seed=17,
                    baseline_tpm=base_tpm,
                    extra_sites_by_mirna={
                        "hsa-miR-140-3p.2": [("SHARED_TARGET", "ENST_SHARED.1", 100, 108, "8mer", -0.52, 1.0, math.exp(4.6))]
                    },
                )
                diag_dup = sim_dup_annot["matching_diagnostics"]
                self.assertEqual(diag_before["activePhysicalSiteCount"], diag_dup["activePhysicalSiteCount"])
                self.assertAlmostEqual(diag_before["loadedAgo2PerMrna"], diag_dup["loadedAgo2PerMrna"], places=8)
                self.assertAlmostEqual(
                    sim_before["bound_ago2_by_gene"]["SHARED_TARGET"],
                    sim_dup_annot["bound_ago2_by_gene"]["SHARED_TARGET"],
                    places=10,
                )

                # (4) Coupled steric competition vs independent occupancy on shared coordinate (SHARED_TARGET 100..108)
                dual_w = {"hsa-miR-140-3p.2": 500.0, "hsa-miR-21-5p": 500.0}
                sim_comp = simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights=dual_w,
                    matching_mode="continuous_langmuir",
                    max_mirna_molecules=2500,
                    max_mrna_molecules=5000,
                    active_mirna_fraction=0.8,
                    repression_strength=0.8,
                    seed=17,
                    baseline_tpm=base_tpm,
                    site_overlap_mode="competitive",
                )
                sim_ind = simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights=dual_w,
                    matching_mode="continuous_langmuir",
                    max_mirna_molecules=2500,
                    max_mrna_molecules=5000,
                    active_mirna_fraction=0.8,
                    repression_strength=0.8,
                    seed=17,
                    baseline_tpm=base_tpm,
                    site_overlap_mode="independent",
                )
                # Under steric exclusion on a single 8mer site, total bound AGO2 per copy cannot exceed 1.0
                self.assertEqual(sim_comp["matching_diagnostics"]["competitiveSharedLociCount"], 1)
                self.assertLess(sim_comp["bound_ago2_by_gene"]["SHARED_TARGET"], 1.0)
                self.assertLess(
                    sim_comp["bound_ago2_by_gene"]["SHARED_TARGET"],
                    sim_ind["bound_ago2_by_gene"]["SHARED_TARGET"],
                )
            finally:
                conn.close()

            # Also verify CSV experimentalSitesText on run_option_isomir preserves mass conservation
            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-140-3p.2,400\nhsa-miR-140-3p.1,400\nhsa-miR-21-5p,200\n",
                    "options": {"matchingMode": "continuous_langmuir", "maxMirnaMolecules": 400, "maxMrnaMolecules": 5000},
                },
                results_dir,
            )
            iso_res = run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_experimental",
                    "experimentalSitesText": "mirna,Gene_Symbol,utr_start,utr_end,reads\nhsa-miR-140-3p.2,SHARED_TARGET,100,108,50\n",
                },
                results_dir,
            )
            self.assertGreaterEqual(iso_res["geneLevelTotalCount"], 2)
            gene_csv_name = iso_res["geneComparisonFile"].rsplit("/", 1)[-1]
            with (results_dir / base["jobId"] / gene_csv_name).open("r", encoding="utf-8") as fh:
                csv_rows = list(csv.DictReader(fh))
            self.assertEqual(len(csv_rows), iso_res["geneLevelTotalCount"])

    def test_r6_02_reverse_mirage_exact_unique_block_permutations_dual_q_and_browser_inputs(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r6_rev.sqlite"
            results_dir = root / "results"
            self._build_r6_db(db)

            # Add 3 targets per family so multiple families are evaluable
            conn = sqlite3.connect(db)
            try:
                for idx in range(1, 5):
                    add_prediction(conn, "fam-125b-5p", f"BG_R6_{idx:02d}", -0.45, 95, 2)
                    add_prediction(conn, "fam-21-5p", f"BG_R6_{idx + 5:02d}", -0.42, 94, 1)
                    add_prediction(conn, "fam-140-3p.2", f"BG_R6_{idx + 10:02d}", -0.38, 92, 1)
                conn.commit()
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "colon",
                    "condition": "cancer",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,1000\nhsa-miR-21-5p,500\nhsa-miR-140-3p.2,300\n",
                    "options": {"matchingMode": "continuous_langmuir", "maxMirnaMolecules": 500, "maxMrnaMolecules": 5000},
                },
                results_dir,
            )

            # Exact 3-block design (like GSE259373 blocks 1, 3, 4: 3 parental vs 6 DKO across 3 blocks => 2^3 = 8 allocations)
            genes = ["MIR125_TARG", "SHARED_TARGET", "BYSTANDER_TARG"] + [f"BG_R6_{i:02d}" for i in range(1, 26)]
            header = ["Gene_Symbol", "CCCR_1", "CCCR_3", "CCCR_4", "C55_1", "C55_4", "D82_1", "D82_3", "D84_3", "D84_4"]
            mat_lines = [",".join(header)]
            for g in genes:
                is_125_targ = g in {"MIR125_TARG", "BG_R6_01", "BG_R6_02", "BG_R6_03", "BG_R6_04"}
                vals = []
                for s_name in header[1:]:
                    blk = int(s_name.rsplit("_", 1)[1])
                    base_v = 60.0 + blk * 4.0
                    if not s_name.startswith("CCCR") and is_125_targ:
                        base_v *= 2.8
                    vals.append(f"{base_v:.3f}")
                mat_lines.append(",".join([g] + vals))

            # 1) Unnested 3-block design (independent biological samples within 3 blocks => 2^3 = 8 allocations)
            design_unnested_3blk = "\n".join(
                [
                    "sample,group,block",
                    "CCCR_1,control,1",
                    "CCCR_3,control,3",
                    "CCCR_4,control,4",
                    "C55_1,treatment,1",
                    "C55_4,treatment,4",
                    "D82_1,treatment,1",
                    "D82_3,treatment,3",
                    "D84_3,treatment,3",
                    "D84_4,treatment,4",
                ]
            )
            rev_unnested = run_option_reverse_mirage(
                db,
                {
                    "jobId": base["jobId"],
                    "replicateMatrixText": "\n".join(mat_lines),
                    "replicateDesignText": design_unnested_3blk,
                    "permutationCount": 120,
                },
                results_dir,
            )
            p_unnested = rev_unnested["permutationDesignSummary"]
            # 1 control + 2 treatment per block across 3 independent blocks => comb(3,1)^3 = 27 stratified allocations
            self.assertEqual(p_unnested["totalDistinctExchangeableAllocations"], 27)
            self.assertEqual(p_unnested["distinctAllocationsEvaluated"], 27)
            self.assertAlmostEqual(p_unnested["minAchievablePermutationP"], 1.0 / 27.0, places=6)
            self.assertTrue(p_unnested["singleHypothesisP005Achievable"])
            # With 3 families (6 directional hypotheses) and 27 allocations, single-hypothesis min BH q = 6/27 = 0.2222 > 0.05
            self.assertFalse(p_unnested["fdrResolutionSufficient"])

            # 2) Nested biological unit (1 parental CCCR repeated across 3 passages vs 3 DKO clones => comb(4, 3) = 4 allocations)
            design_text = "\n".join(
                [
                    "sample,group,block,clone",
                    "CCCR_1,control,1,CCCR",
                    "CCCR_3,control,3,CCCR",
                    "CCCR_4,control,4,CCCR",
                    "C55_1,treatment,1,C55",
                    "C55_4,treatment,4,C55",
                    "D82_1,treatment,1,D82",
                    "D82_3,treatment,3,D82",
                    "D84_3,treatment,3,D84",
                    "D84_4,treatment,4,D84",
                ]
            )
            rev_3blk = run_option_reverse_mirage(
                db,
                {
                    "jobId": base["jobId"],
                    "replicateMatrixText": "\n".join(mat_lines),
                    "replicateDesignText": design_text,
                    "permutationCount": 120,
                },
                results_dir,
            )
            p_sum = rev_3blk["permutationDesignSummary"]
            self.assertEqual(rev_3blk["designIdentifiability"], "repeated_measures_single_biological_unit_in_group")
            self.assertEqual(p_sum["totalDistinctExchangeableAllocations"], 4)
            self.assertEqual(p_sum["distinctAllocationsEvaluated"], 4)
            self.assertAlmostEqual(p_sum["minAchievablePermutationP"], 0.25, places=6)
            self.assertFalse(p_sum["fdrResolutionSufficient"])
            self.assertFalse(p_sum["singleDriverFdr005Achievable"])
            top_row = rev_3blk["topDrivers"][0]
            self.assertEqual(top_row["seed_family"], "fam-125b-5p")
            self.assertGreaterEqual(top_row["empirical_permutation_p_value"], 0.25)
            self.assertIsNotNone(top_row["empirical_permutation_q_value"])
            self.assertGreaterEqual(top_row["empirical_permutation_q_value"], 0.25)
            self.assertIn("analytic_q_value", top_row)

            # Verify observedEffectText (log2FC + SE) pathway also works end-to-end
            eff_lines = ["Gene_Symbol,log2FC,SE"]
            for g in genes:
                lfc_v = 1.35 if g in {"MIR125_TARG", "BG_R6_01", "BG_R6_02", "BG_R6_03", "BG_R6_04"} else 0.02
                eff_lines.append(f"{g},{lfc_v},0.12")
            rev_eff = run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "observedEffectText": "\n".join(eff_lines)},
                results_dir,
            )
            self.assertEqual(rev_eff["statisticalInputMode"], "effect_size_and_se")
            self.assertEqual(rev_eff["topDrivers"][0]["seed_family"], "fam-125b-5p")

    def test_r6_03_full_column_type_tagged_db_hash_and_exact_prerounding_funnel_stage3(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r6_hash.sqlite"
            results_dir = root / "results"
            self._build_r6_db(db)

            h0 = compute_reference_db_content_hash(db)
            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-140-3p.2,400\nhsa-miR-21-5p,600\n",
                    "options": {"matchingMode": "continuous_langmuir", "maxMirnaMolecules": 100, "maxMrnaMolecules": 100000},
                },
                results_dir,
            )
            # Check Stage 3 funnel uses pre-rounding bound_ago2 even when integer matched_molecules stays 0
            pert = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-140-3p.2", "effect": "mimic_10pct", "tfCascadeMode": "off"},
                results_dir,
            )
            funnel = pert["predictionFunnel"]
            self.assertGreaterEqual(funnel["stage3ChangedAgo2Occupancy"], 1)
            self.assertEqual(funnel["stage3MeasurementBasis"], "pre_rounding_per_guide_bound_ago2")

            # Mutate ONLY weighted_context_score_percentile -> hash MUST change and Step 2 MUST reject!
            analysis_mod._DB_CONTENT_HASH_CACHE.clear()
            conn = sqlite3.connect(db)
            try:
                conn.execute(
                    "UPDATE target_prediction SET weighted_context_score_percentile = 11 WHERE gene_symbol = 'SHARED_TARGET' AND targetscan_family = 'fam-140-3p.2'"
                )
                conn.commit()
            finally:
                conn.close()
            analysis_mod._DB_CONTENT_HASH_CACHE.clear()
            h1 = compute_reference_db_content_hash(db)
            self.assertNotEqual(h0, h1)
            with self.assertRaisesRegex(ValueError, "Reference database content mismatch"):
                run_option_mirna_perturbation(
                    db,
                    {"jobId": base["jobId"], "mirna": "hsa-miR-140-3p.2", "effect": "mimic_10pct"},
                    results_dir,
                )

            # Mutate 0.0 vs NULL distinction -> hash MUST change!
            conn = sqlite3.connect(db)
            try:
                conn.execute("UPDATE target_binding_site SET predicted_ln_kd = 0.0 WHERE gene_symbol = 'SHARED_TARGET'")
                conn.commit()
            finally:
                conn.close()
            analysis_mod._DB_CONTENT_HASH_CACHE.clear()
            h_zero = compute_reference_db_content_hash(db)
            conn = sqlite3.connect(db)
            try:
                conn.execute("UPDATE target_binding_site SET predicted_ln_kd = NULL WHERE gene_symbol = 'SHARED_TARGET'")
                conn.commit()
            finally:
                conn.close()
            analysis_mod._DB_CONTENT_HASH_CACHE.clear()
            h_null = compute_reference_db_content_hash(db)
            self.assertNotEqual(h_zero, h_null)

    def test_r6_04_orthogonal_2x2_competition_modes_ale_utr_and_locus_intervals(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r6_2x2.sqlite"
            results_dir = root / "results"
            self._build_r6_db(db)

            # 1. Orthogonal 2x2 competition modes
            bystander_lfc_by_mode: dict[str, float] = {}
            for m_mode in ("continuous_langmuir", "loading_competition_only", "target_depletion_only", "no_competition"):
                b = run_analysis(
                    db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": (
                            "miRNA,expression\n"
                            "hsa-miR-140-3p.2,200\n"
                            "hsa-miR-21-5p,800\n"
                            "hsa-miR-125b-5p,1000\n"
                            "hsa-miR-125b-1-3p,980\n"
                            "hsa-miR-125b-2-3p,2\n"
                        ),
                        "options": {
                            "matchingMode": m_mode,
                            "maxMirnaMolecules": 1200,
                            "maxMrnaMolecules": 10000,
                            "utrIsoformProfiles": (
                                "Gene_Symbol,transcript_id,utr_length,usage_fraction,isoform_type\n"
                                "ALE_GENE,ENST_ALE_B.1,1500,1.0,ale\n"
                                "APA_GENE,ENST_APA_LONG.1,1500,1.0,tandem_apa\n"
                            ),
                        },
                    },
                    results_dir,
                )
                # Absent miRNA KO -> exact 0.0 across all genes
                zero_ko = run_option_mirna_perturbation(
                    db,
                    {"jobId": b["jobId"], "mirna": "hsa-miR-140-3p.1", "effect": "down_ko", "tfCascadeMode": "off"},
                    results_dir,
                )
                z_csv = zero_ko["files"]["dataB"].rsplit("/", 1)[-1]
                with (results_dir / b["jobId"] / z_csv).open("r", encoding="utf-8") as fh:
                    max_abs_zero = max(abs(float(r["log2_fold_change"])) for r in csv.DictReader(fh))
                self.assertEqual(max_abs_zero, 0.0)

                mim = run_option_mirna_perturbation(
                    db,
                    {"jobId": b["jobId"], "mirna": "hsa-miR-140-3p.2", "effect": "mimic_50pct", "tfCascadeMode": "off"},
                    results_dir,
                )
                d_csv = mim["files"]["dataB"].rsplit("/", 1)[-1]
                with (results_dir / b["jobId"] / d_csv).open("r", encoding="utf-8") as fh:
                    lfc_map = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(fh)}
                bystander_lfc_by_mode[m_mode] = lfc_map["BYSTANDER_TARG"]

                # 2. ALE vs Tandem APA: ALE_GENE uses ENST_ALE_B.1 (different last exon than ENST_ALE_A.1 -> unrepressed),
                # whereas APA_GENE uses 1500nt tandem_apa (>= 208 -> repressed)!
                self.assertEqual(lfc_map["ALE_GENE"], 0.0)
                self.assertLess(lfc_map["APA_GENE"], -0.01)

                if m_mode == "continuous_langmuir":
                    # 3. Locus statistical interval vs 5-point sensitivity interval + exploratory TF layer status
                    ko_125 = run_option_mirna_perturbation(
                        db,
                        {"jobId": b["jobId"], "mirna": "hsa-miR-125b-5p", "effect": "crispr_ko", "locusId": "MIR125B1", "tfCascadeMode": "chronic"},
                        results_dir,
                    )
                    ld = ko_125["locusContributionDiagnostics"]
                    # Unclamped empirical estimate: (980 + 0.5) / (982 + 1.0) > 0.997 (NOT clamped at 0.98!)
                    self.assertGreater(ld["effectiveDeletedLocusShareByArm"]["hsa-miR-125b-5p"], 0.99)
                    stat_ci = ld["statisticalInterval95ByArm"]["hsa-miR-125b-5p"]
                    self.assertIsNotNone(stat_ci)
                    self.assertGreater(stat_ci["lower95"], 0.98)
                    sens_b = ld["sensitivityShareBoundsByArm"]["hsa-miR-125b-5p"]
                    self.assertGreaterEqual(len(sens_b["evaluatedGridShares"]), 5)
                    self.assertIn("interiorSignFlipDirectTargetCount", ld)
                    tf_layer = ko_125["responseLayerSummary"]["secondaryTfCascadeHypothesisLayer"]
                    self.assertEqual(tf_layer["layerStatus"], "exploratory_hypothesis_generation")

            # Loading competition ON (continuous_langmuir, loading_competition_only) derepresses BYSTANDER_TARG (> 0),
            # whereas Loading competition OFF without shared-site displacement (no_competition) gives exact 0.0,
            # and target_depletion_only with shared-site steric competition displaces miR-21 from SHARED_TARGET onto BYSTANDER_TARG (< 0)!
            self.assertGreater(bystander_lfc_by_mode["continuous_langmuir"], 0.004)
            self.assertGreater(bystander_lfc_by_mode["loading_competition_only"], 0.004)
            self.assertLess(bystander_lfc_by_mode["target_depletion_only"], 0.0)
            self.assertEqual(bystander_lfc_by_mode["no_competition"], 0.0)

            # And under independent shared-site mode, target_depletion_only gives exact 0.0 on BYSTANDER_TARG:
            b_ind = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-140-3p.2,200\nhsa-miR-21-5p,800\n",
                    "options": {"matchingMode": "target_depletion_only", "siteOverlapMode": "independent", "maxMirnaMolecules": 1200, "maxMrnaMolecules": 10000},
                },
                results_dir,
            )
            mim_ind = run_option_mirna_perturbation(
                db,
                {"jobId": b_ind["jobId"], "mirna": "hsa-miR-140-3p.2", "effect": "mimic_50pct", "tfCascadeMode": "off"},
                results_dir,
            )
            ind_csv = mim_ind["files"]["dataB"].rsplit("/", 1)[-1]
            with (results_dir / b_ind["jobId"] / ind_csv).open("r", encoding="utf-8") as fh:
                ind_lfc_map = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(fh)}
            self.assertEqual(ind_lfc_map["BYSTANDER_TARG"], 0.0)


class Round7V140ScientificRegressionTests(unittest.TestCase):
    def _build_r7_db(self, db_path: Path) -> None:
        conn = sqlite3.connect(db_path)
        try:
            apply_schema(conn)
            seed_tissues(conn)
            expr = {
                "SHARED_TARGET": 120.0,
                "BYSTANDER_TARG": 45.0,
                "TRIPLE_OVERLAP_GENE": 80.0,
                "DB_CLIP_GENE": 70.0,
                "NOVEL_CLIP_GENE": 65.0,
                "MIR125_TARG": 50.0,
                "AP4E1": 35.0,
                "CPD": 90.0,
                "OCRL": 55.0,
                "PIK3C2A": 48.0,
            }
            for idx in range(1, 31):
                expr[f"BG_R7_{idx:02d}"] = 95.0 + idx * 4.0
            for tcode in ("liver", "colon", "lung", "breast", "pancreas"):
                for cond in ("normal", "cancer"):
                    add_expression_profile(conn, tcode, cond, f"{tcode}_{cond}_r7", expr)

            add_mirna(conn, "hsa-miR-140-3p.2", "UACCACAGGGUAGAACCACGG", ["miR-140-3p.2"])
            add_mirna(conn, "hsa-miR-140-3p.1", "ACCACAGGGUAGAACCACGGAC", ["miR-140-3p.1"])
            add_mirna(conn, "hsa-miR-21-5p", "UAGCUUAUCAGACUGAUGUUGA", ["miR-21-5p"])
            add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
            add_mirna(conn, "hsa-miR-125b-5p", "UCCCUGAGACCCUAACUUGUGA", ["miR-125b-5p"])
            add_mirna(conn, "hsa-miR-125b-1-3p", "ACGGGUUAGGCUCUUGGGAGCU", ["miR-125b-1-3p"])
            add_mirna(conn, "hsa-miR-125b-2-3p", "UCACAAGUCAGGCUCUUGGGAC", ["miR-125b-2-3p"])
            # miR-411 canonical 5p.1 vs DB 5'-G 5p.2 (Diabetologia 2025 extended mimic uses 5'-A AUAGUAGACCGUAUAGCGUACG)
            add_mirna(conn, "hsa-miR-411-5p.1", "UAGUAGACCGUAUAGCGUACG", ["miR-411-5p.1"])
            add_mirna(conn, "hsa-miR-411-5p.2", "GUAGUAGACCGUAUAGCGUACG", ["miR-411-5p.2"])

            add_family(conn, "hsa-miR-140-3p.2", "fam-140-3p.2")
            add_family(conn, "hsa-miR-140-3p.1", "fam-140-3p.1")
            add_family(conn, "hsa-miR-21-5p", "fam-21-5p")
            add_family(conn, "hsa-let-7a-5p", "fam-let-7")
            add_family(conn, "hsa-miR-125b-5p", "fam-125b-5p")
            add_family(conn, "hsa-miR-125b-1-3p", "fam-125b-1-3p")
            add_family(conn, "hsa-miR-125b-2-3p", "fam-125b-2-3p")
            add_family(conn, "hsa-miR-411-5p.1", "fam-411-5p.1")
            add_family(conn, "hsa-miR-411-5p.2", "fam-411-5p.2")

            # Shared exact coordinate (100, 108) on SHARED_TARGET
            add_prediction(conn, "fam-140-3p.2", "SHARED_TARGET", -0.52, 97, 1, "ENST_SHARED.1", "8mer", "100-108", 1.0)
            add_binding_site(conn, "fam-140-3p.2", "SHARED_TARGET", "ENST_SHARED.1", 100, 108, "8mer", -0.52, -0.52, 1.0, -4.6)
            add_prediction(conn, "fam-21-5p", "SHARED_TARGET", -0.50, 96, 1, "ENST_SHARED.1", "8mer", "100-108", 1.0)
            add_binding_site(conn, "fam-21-5p", "SHARED_TARGET", "ENST_SHARED.1", 100, 108, "8mer", -0.50, -0.50, 1.0, -4.5)

            add_prediction(conn, "fam-21-5p", "BYSTANDER_TARG", -0.48, 95, 1, "ENST_BYST.1", "8mer", "150-158", 1.0)
            add_binding_site(conn, "fam-21-5p", "BYSTANDER_TARG", "ENST_BYST.1", 150, 158, "8mer", -0.48, -0.48, 1.0, -4.4)

            # Partial interval overlap chain on TRIPLE_OVERLAP_GENE:
            # Site A (fam-140-3p.2): [100, 107] (strong)
            # Site B (fam-let-7):    [104, 111] (bridges A and C)
            # Site C (fam-21-5p):    [110, 117] (strong, disjoint from A!)
            add_prediction(conn, "fam-140-3p.2", "TRIPLE_OVERLAP_GENE", -0.60, 99, 1, "ENST_TRIP.1", "8mer", "100-107", 1.0)
            add_binding_site(conn, "fam-140-3p.2", "TRIPLE_OVERLAP_GENE", "ENST_TRIP.1", 100, 107, "8mer", -0.60, -0.60, 1.0, -6.2)
            add_prediction(conn, "fam-let-7", "TRIPLE_OVERLAP_GENE", -0.35, 90, 1, "ENST_TRIP.1", "7mer-m8", "104-111", 1.0)
            add_binding_site(conn, "fam-let-7", "TRIPLE_OVERLAP_GENE", "ENST_TRIP.1", 104, 111, "7mer-m8", -0.35, -0.35, 1.0, -2.5)
            add_prediction(conn, "fam-21-5p", "TRIPLE_OVERLAP_GENE", -0.60, 99, 1, "ENST_TRIP.1", "8mer", "110-117", 1.0)
            add_binding_site(conn, "fam-21-5p", "TRIPLE_OVERLAP_GENE", "ENST_TRIP.1", 110, 117, "8mer", -0.60, -0.60, 1.0, -6.2)

            # Existing DB target for multi-coordinate CLIP addition test
            add_prediction(conn, "fam-140-3p.1", "DB_CLIP_GENE", -0.35, 91, 1, "ENST_DBCLIP.1", "8mer", "80-88", 1.0)
            add_binding_site(conn, "fam-140-3p.1", "DB_CLIP_GENE", "ENST_DBCLIP.1", 80, 88, "8mer", -0.35, -0.35, 1.0, -4.0)

            # miR-125b targets for Reverse MiRAGE and replicate locus tests
            add_prediction(conn, "fam-125b-5p", "MIR125_TARG", -0.58, 98, 2, "ENST_125.1", "8mer", "90-180", 1.0)
            add_binding_site(conn, "fam-125b-5p", "MIR125_TARG", "ENST_125.1", 90, 98, "8mer", -0.32, -0.32, 1.0, -4.8)
            add_binding_site(conn, "fam-125b-5p", "MIR125_TARG", "ENST_125.1", 172, 180, "7mer-m8", -0.26, -0.26, 1.0, -4.1)
            for idx in range(1, 7):
                add_prediction(conn, "fam-125b-5p", f"BG_R7_{idx:02d}", -0.46, 95, 1, f"ENST_BG_{idx}.1", "8mer", "50-58", 1.0)
                add_prediction(conn, "fam-21-5p", f"BG_R7_{idx + 8:02d}", -0.44, 94, 1, f"ENST_BG_{idx + 8}.1", "8mer", "50-58", 1.0)
                add_prediction(conn, "fam-140-3p.2", f"BG_R7_{idx + 16:02d}", -0.40, 92, 1, f"ENST_BG_{idx + 16}.1", "8mer", "50-58", 1.0)

            # miR-411 Fig. 4 gene panel (AP4E1, CPD, OCRL, PIK3C2A)
            add_prediction(conn, "fam-411-5p.1", "AP4E1", -0.32, 91, 1, "ENST_AP4E1.1", "8mer", "120-128", 1.0)
            add_binding_site(conn, "fam-411-5p.1", "AP4E1", "ENST_AP4E1.1", 120, 128, "8mer", -0.32, -0.32, 1.0, -4.1)
            add_prediction(conn, "fam-411-5p.2", "CPD", -0.48, 96, 2, "ENST_CPD.1", "8mer", "140-260", 1.0)
            add_binding_site(conn, "fam-411-5p.2", "CPD", "ENST_CPD.1", 140, 148, "8mer", -0.28, -0.28, 1.0, -4.6)
            add_binding_site(conn, "fam-411-5p.2", "CPD", "ENST_CPD.1", 252, 260, "7mer-m8", -0.20, -0.20, 1.0, -4.0)
            add_prediction(conn, "fam-411-5p.2", "OCRL", -0.36, 93, 1, "ENST_OCRL.1", "8mer", "180-188", 1.0)
            add_binding_site(conn, "fam-411-5p.2", "OCRL", "ENST_OCRL.1", 180, 188, "8mer", -0.36, -0.36, 1.0, -4.2)
            add_prediction(conn, "fam-411-5p.1", "PIK3C2A", -0.29, 89, 1, "ENST_PIK3.1", "7mer-m8", "210-217", 1.0)
            add_binding_site(conn, "fam-411-5p.1", "PIK3C2A", "ENST_PIK3.1", 210, 217, "7mer-m8", -0.29, -0.29, 1.0, -3.8)
            add_prediction(conn, "fam-411-5p.2", "PIK3C2A", -0.34, 92, 1, "ENST_PIK3.1", "8mer", "310-318", 1.0)
            add_binding_site(conn, "fam-411-5p.2", "PIK3C2A", "ENST_PIK3.1", 310, 318, "8mer", -0.34, -0.34, 1.0, -4.1)

            conn.commit()
        finally:
            conn.close()

    def test_r7_01_numpy_vs_pure_python_ago2_conservation_and_not_applicable(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r7_np.sqlite"
            results_dir = root / "results"
            self._build_r7_db(db)

            # 1) Exact reviewer reproduction: 2 guides (50:50) sharing SHARED_TARGET with maxMirna=100, maxMrna=1000, active=0.8 -> 0.40 uM each
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                pid = int(
                    conn.execute(
                        "SELECT profile_id FROM expression_profile WHERE tissue_code = 'liver' AND condition = 'normal'"
                    ).fetchone()["profile_id"]
                )
                mir_w = {"hsa-miR-140-3p.2": 500_000.0, "hsa-miR-21-5p": 500_000.0}
                base_tpm = {"SHARED_TARGET": 700_000.0, "BYSTANDER_TARG": 300_000.0}

                sim_np = simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights=mir_w,
                    max_mirna_molecules=100,
                    max_mrna_molecules=1000,
                    active_mirna_fraction=0.8,
                    repression_strength=0.8,
                    seed=11,
                    baseline_tpm=base_tpm,
                    matching_mode="continuous_langmuir",
                    site_overlap_mode="competitive",
                )
                with mock.patch.object(analysis_mod, "HAS_NUMPY", False):
                    sim_py = simulate_expression_profile(
                        conn,
                        profile_id=pid,
                        input_type="ngs",
                        mirna_weights=mir_w,
                        max_mirna_molecules=100,
                        max_mrna_molecules=1000,
                        active_mirna_fraction=0.8,
                        repression_strength=0.8,
                        seed=11,
                        baseline_tpm=base_tpm,
                        matching_mode="continuous_langmuir",
                        site_overlap_mode="competitive",
                    )

                for sim_res in (sim_np, sim_py):
                    diag = sim_res["matching_diagnostics"]
                    self.assertTrue(diag["massConservationApplicable"])
                    self.assertIsInstance(diag["massConservationMaxError"], float)
                    self.assertLess(diag["massConservationMaxError"], 1e-12)
                    for m_name in ("hsa-miR-140-3p.2", "hsa-miR-21-5p"):
                        pg = diag["perGuideAgo2PerMrna"][m_name]
                        loaded = pg["loadedAgo2PerMrna"]
                        reconstructed = pg["freeAgo2PerMrna"] + pg["boundAgo2PerMrna"]
                        # 100 miRNA / 1000 mRNA * 0.8 active * 0.5 share = 0.04 per mRNA (= 0.40 on 10x scale)
                        self.assertAlmostEqual(loaded, 0.04, places=10)
                        self.assertAlmostEqual(loaded, reconstructed, places=11)

                for g_name in ("SHARED_TARGET", "BYSTANDER_TARG"):
                    self.assertAlmostEqual(
                        sim_np["bound_ago2_by_gene"][g_name],
                        sim_py["bound_ago2_by_gene"][g_name],
                        places=11,
                    )

                # 2) When target-binding depletion is OFF (no_competition / loading_competition_only),
                # massConservationMaxError MUST be "not_applicable" rather than 0.0
                for nc_mode in ("no_competition", "loading_competition_only"):
                    sim_nc = simulate_expression_profile(
                        conn,
                        profile_id=pid,
                        input_type="ngs",
                        mirna_weights=mir_w,
                        max_mirna_molecules=100,
                        max_mrna_molecules=1000,
                        active_mirna_fraction=0.8,
                        repression_strength=0.8,
                        seed=11,
                        baseline_tpm=base_tpm,
                        matching_mode=nc_mode,
                        site_overlap_mode="competitive",
                    )
                    self.assertFalse(sim_nc["matching_diagnostics"]["massConservationApplicable"])
                    self.assertEqual(sim_nc["matching_diagnostics"]["massConservationMaxError"], "not_applicable")
            finally:
                conn.close()

            # 3) Full end-to-end target_depletion_only bystander shift parity under HAS_NUMPY=False
            with mock.patch.object(analysis_mod, "HAS_NUMPY", False):
                b_py = run_analysis(
                    db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-140-3p.2,200\nhsa-miR-21-5p,800\n",
                        "options": {"matchingMode": "target_depletion_only", "maxMirnaMolecules": 1200, "maxMrnaMolecules": 10000},
                    },
                    results_dir / "py_only",
                )
                mim_py = run_option_mirna_perturbation(
                    db,
                    {"jobId": b_py["jobId"], "mirna": "hsa-miR-140-3p.2", "effect": "mimic_50pct", "tfCascadeMode": "off"},
                    results_dir / "py_only",
                )
            b_np = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-140-3p.2,200\nhsa-miR-21-5p,800\n",
                    "options": {"matchingMode": "target_depletion_only", "maxMirnaMolecules": 1200, "maxMrnaMolecules": 10000},
                },
                results_dir / "np_only",
            )
            mim_np = run_option_mirna_perturbation(
                db,
                {"jobId": b_np["jobId"], "mirna": "hsa-miR-140-3p.2", "effect": "mimic_50pct", "tfCascadeMode": "off"},
                results_dir / "np_only",
            )
            with (results_dir / "py_only" / b_py["jobId"] / mim_py["files"]["dataB"].rsplit("/", 1)[-1]).open() as f_py:
                lfc_py = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(f_py)}
            with (results_dir / "np_only" / b_np["jobId"] / mim_np["files"]["dataB"].rsplit("/", 1)[-1]).open() as f_np:
                lfc_np = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(f_np)}
            self.assertLess(lfc_py["BYSTANDER_TARG"], 0.0)
            for gk in lfc_np:
                self.assertAlmostEqual(lfc_py[gk], lfc_np[gk], places=10)

    def test_r7_02_reverse_confounded_batch_paired_camera_vif_and_dual_csvs(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r7_rev.sqlite"
            results_dir = root / "results"
            self._build_r7_db(db)

            base = run_analysis(
                db,
                {
                    "tissue": "colon",
                    "condition": "cancer",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,1000\nhsa-miR-21-5p,600\nhsa-miR-140-3p.2,300\n",
                    "options": {"presetProfile": "paper_benchmark_v1_4"},
                },
                results_dir,
            )
            self.assertEqual(base["summary"]["presetProfile"], "paper_benchmark_v1_4")
            self.assertEqual(base["summary"]["matchingMode"], "continuous_langmuir")

            genes = ["MIR125_TARG"] + [f"BG_R7_{i:02d}" for i in range(1, 31)]

            # (A) Perfectly batch-confounded design: 3 control in Batch A vs 3 treatment in Batch B -> UNESTIMABLE!
            conf_header = ["Gene_Symbol", "C1", "C2", "C3", "T1", "T2", "T3"]
            conf_lines = [",".join(conf_header)]
            for g in genes:
                is_125 = g in {"MIR125_TARG", "BG_R7_01", "BG_R7_02", "BG_R7_03", "BG_R7_04", "BG_R7_05", "BG_R7_06"}
                row_vals = [
                    "50.0", "52.0", "48.0",
                    *(["160.0", "165.0", "158.0"] if is_125 else ["51.0", "49.0", "50.5"]),
                ]
                conf_lines.append(",".join([g] + row_vals))
            conf_design = "\n".join(
                [
                    "sample,group,block",
                    "C1,control,BatchA",
                    "C2,control,BatchA",
                    "C3,control,BatchA",
                    "T1,treatment,BatchB",
                    "T2,treatment,BatchB",
                    "T3,treatment,BatchB",
                ]
            )
            rev_conf = run_option_reverse_mirage(
                db,
                {
                    "jobId": base["jobId"],
                    "replicateMatrixText": "\n".join(conf_lines),
                    "replicateDesignText": conf_design,
                },
                results_dir,
            )
            self.assertEqual(rev_conf["designIdentifiability"], "unestimable_batch_confounded")
            self.assertFalse(rev_conf["estimableTreatmentContrast"])
            self.assertEqual(rev_conf["significantDriversCount"], 0)
            for row in rev_conf["topDrivers"]:
                self.assertFalse(row["is_significant"])
                self.assertIsNone(row["analytic_q_value"])
                self.assertIsNone(row["empirical_permutation_p_value"])
                self.assertEqual(row["evaluability_status"], "推定不能（バッチ完全交絡）")

            # (B) Paired 1:1 design across 4 blocks (8 samples: df_res = 3 > 0 under ~ block + treatment!)
            # Inject strong correlated pair-difference noise across fam-125b-5p targets -> CAMERA VIF MUST exceed 2.5!
            pair_header = ["Gene_Symbol", "C_B1", "T_B1", "C_B2", "T_B2", "C_B3", "T_B3", "C_B4", "T_B4"]
            pair_lines = [",".join(pair_header)]
            shared_pair_shocks = [0.85, -0.75, 0.65, -0.75]
            rng = random.Random(123)
            for idx_g, g in enumerate(genes):
                is_125 = g in {"MIR125_TARG", "BG_R7_01", "BG_R7_02", "BG_R7_03", "BG_R7_04", "BG_R7_05", "BG_R7_06"}
                vals = []
                for b_idx in range(4):
                    c_log2 = 6.0 + 0.3 * b_idx + rng.gauss(0.0, 0.03)
                    if is_125:
                        # Strong shared co-fluctuation across the 7 targets in fam-125b-5p + modest mean shift
                        diff_b = 0.55 + shared_pair_shocks[b_idx] + rng.gauss(0.0, 0.02)
                    else:
                        diff_b = rng.gauss(0.0, 0.08)
                    t_log2 = c_log2 + diff_b
                    vals.append(f"{(2.0 ** c_log2) - 1.0:.4f}")
                    vals.append(f"{(2.0 ** t_log2) - 1.0:.4f}")
                pair_lines.append(",".join([g] + vals))
            pair_design = "\n".join(
                [
                    "sample,group,block",
                    "C_B1,control,B1",
                    "T_B1,treatment,B1",
                    "C_B2,control,B2",
                    "T_B2,treatment,B2",
                    "C_B3,control,B3",
                    "T_B3,treatment,B3",
                    "C_B4,control,B4",
                    "T_B4,treatment,B4",
                ]
            )
            rev_pair = run_option_reverse_mirage(
                db,
                {
                    "jobId": base["jobId"],
                    "replicateMatrixText": "\n".join(pair_lines),
                    "replicateDesignText": pair_design,
                    "permutationCount": 100,
                },
                results_dir,
            )
            self.assertEqual(rev_pair["designIdentifiability"], "estimable_additive_block_treatment")
            self.assertTrue(rev_pair["estimableTreatmentContrast"])
            self.assertEqual(rev_pair["permutationDesignSummary"]["totalDistinctExchangeableAllocations"], 16)
            fam125_rows = [r for r in rev_pair["topDrivers"] if r["seed_family"] == "fam-125b-5p"]
            self.assertTrue(fam125_rows)
            # Under paired 1:1 additive ~ block + treatment, correlated pair differences produce VIF >> 1.0 (not 1.0!)
            self.assertGreater(fam125_rows[0]["camera_vif"], 3.0)

            # Verify Dual CSV Exports: familyRankingFile (1 row per evaluable family) vs allHypothesesFile (2x rows)
            n_fams = rev_pair["candidatesEvaluated"]
            self.assertEqual(rev_pair["familyRankingRowCount"], n_fams)
            self.assertEqual(rev_pair["allHypothesesRowCount"], 2 * n_fams)
            fam_csv_path = results_dir / base["jobId"] / rev_pair["familyRankingFile"].rsplit("/", 1)[-1]
            all_csv_path = results_dir / base["jobId"] / rev_pair["allHypothesesFile"].rsplit("/", 1)[-1]
            with fam_csv_path.open("r", encoding="utf-8") as fh:
                fam_rows = list(csv.DictReader(fh))
            with all_csv_path.open("r", encoding="utf-8") as fh:
                all_rows = list(csv.DictReader(fh))
            self.assertEqual(len(fam_rows), n_fams)
            self.assertEqual(len({r["seed_family"] for r in fam_rows}), n_fams)
            self.assertEqual(len(all_rows), 2 * n_fams)
            self.assertIn("significance_basis", fam_rows[0])
            self.assertIn("evaluability_status", fam_rows[0])

            # (C) Unbalanced blocks (2:1 in B1, 1:3 in B2, 2:2 in B3 -> comb(3,2)*comb(4,1)*comb(4,2) = 3*4*6 = 72 allocations)
            unbal_header = ["Gene_Symbol", "B1_C1", "B1_C2", "B1_T1", "B2_C1", "B2_T1", "B2_T2", "B2_T3", "B3_C1", "B3_C2", "B3_T1", "B3_T2"]
            unbal_lines = [",".join(unbal_header)]
            # Put distinct block differences on MIR125_TARG so unweighted block mean vs harmonic-weighted OLS differ!
            # B1 (2:1, w=2/3): diff = +0.6; B2 (1:3, w=3/4): diff = +1.8; B3 (2:2, w=1): diff = +1.2
            # Exact OLS ~ 0 + block + treatment beta = (2/3*0.6 + 3/4*1.8 + 1*1.2) / (2/3 + 3/4 + 1) = 2.95 / (29/12) = 35.4 / 29 = 1.220689655...
            for g in genes:
                if g == "MIR125_TARG":
                    l2_vals = [
                        5.0, 5.0, 5.6,
                        6.0, 7.8, 7.8, 7.8,
                        7.0, 7.0, 8.2, 8.2,
                    ]
                else:
                    l2_vals = [6.0] * 11
                unbal_lines.append(",".join([g] + [f"{(2.0 ** v) - 1.0:.6f}" for v in l2_vals]))
            unbal_design = "\n".join(
                [
                    "sample,group,block",
                    "B1_C1,control,B1",
                    "B1_C2,control,B1",
                    "B1_T1,treatment,B1",
                    "B2_C1,control,B2",
                    "B2_T1,treatment,B2",
                    "B2_T2,treatment,B2",
                    "B2_T3,treatment,B2",
                    "B3_C1,control,B3",
                    "B3_C2,control,B3",
                    "B3_T1,treatment,B3",
                    "B3_T2,treatment,B3",
                ]
            )
            rev_unbal = run_option_reverse_mirage(
                db,
                {
                    "jobId": base["jobId"],
                    "replicateMatrixText": "\n".join(unbal_lines),
                    "replicateDesignText": unbal_design,
                    "permutationCount": 100,
                },
                results_dir,
            )
            self.assertEqual(rev_unbal["permutationDesignSummary"]["mode"], "exact_stratified_within_block_enumeration")
            self.assertEqual(rev_unbal["permutationDesignSummary"]["totalDistinctExchangeableAllocations"], 72)

    def test_r7_03_isomir_custom_5p_sequence_correspondence_and_loading_bias(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r7_iso411.sqlite"
            results_dir = root / "results"
            self._build_r7_db(db)

            base = run_analysis(
                db,
                {
                    "tissue": "pancreas",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-411-5p.1,400\nhsa-miR-21-5p,600\n",
                    "options": {"matchingMode": "continuous_langmuir", "maxMirnaMolecules": 800, "maxMrnaMolecules": 8000},
                },
                results_dir,
            )
            # 1) Default DB sequence for hsa-miR-411-5p.2 starts with 5'-G (GUAGUAGACCGUAUAGCGUACG -> bias 0.58)
            iso_db = run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-411-5p.1",
                    "isomirA": "hsa-miR-411-5p.2",
                    "isomirAPercent": 50,
                    "panelGenes": ["AP4E1", "CPD", "OCRL", "PIK3C2A"],
                },
                results_dir,
            )
            # 2) External mimic sequence from Diabetologia 2025 starts with 5'-A (AUAGUAGACCGUAUAGCGUACG -> bias 0.94, identical seed UAGUAGA!)
            iso_5pA = run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-411-5p.1",
                    "isomirA": "hsa-miR-411-5p.2",
                    "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                    "isomirAPercent": 50,
                    "panelGenes": ["AP4E1", "CPD", "OCRL", "PIK3C2A"],
                },
                results_dir,
            )
            corr = iso_5pA["externalSequenceCorrespondence"]["hsa-miR-411-5p.2"]
            self.assertEqual(corr["db5pNt"], "G")
            self.assertEqual(corr["input5pNt"], "A")
            self.assertTrue(corr["seedMatch"])
            self.assertFalse(corr["fullMatureSequenceMatch"])
            self.assertAlmostEqual(corr["dbAgo2Bias"], 0.58, places=6)
            self.assertAlmostEqual(corr["appliedAgo2Bias"], 0.94, places=6)

            # All 4 Fig. 4 genes MUST be returned in panelGeneComparison
            panel_db = {r["Gene_Symbol"]: r for r in iso_db["panelGeneComparison"]}
            panel_5pA = {r["Gene_Symbol"]: r for r in iso_5pA["panelGeneComparison"]}
            self.assertEqual(set(panel_5pA.keys()), {"AP4E1", "CPD", "OCRL", "PIK3C2A"})

            # 5'-A increases AGO2 loading of hsa-miR-411-5p.2 (0.94 vs 0.58), strengthening CPD & OCRL selectivity!
            self.assertLess(
                panel_5pA["CPD"]["selectivity_delta_log2fc_isomir_minus_canonical"],
                panel_db["CPD"]["selectivity_delta_log2fc_isomir_minus_canonical"],
            )
            self.assertLess(
                panel_5pA["OCRL"]["selectivity_delta_log2fc_isomir_minus_canonical"],
                panel_db["OCRL"]["selectivity_delta_log2fc_isomir_minus_canonical"],
            )

    def test_r7_04_benchmark_standard_ap_and_tie_aware_topk(self) -> None:
        # Reviewer's exact tie test cases:
        self.assertAlmostEqual(compute_standard_average_precision([1.0, 1.0], [1, 1]), 1.0, places=12)
        self.assertAlmostEqual(compute_standard_average_precision([1.0, 1.0], [1, 0]), 0.5, places=12)
        self.assertAlmostEqual(compute_standard_average_precision([1.0, 1.0], [0, 1]), 0.5, places=12)
        # All tied -> exact base rate N_pos / N, strictly order-invariant
        self.assertAlmostEqual(compute_standard_average_precision([0.0, 0.0, 0.0, 0.0, 0.0], [1, 0, 1, 0, 0]), 0.4, places=12)
        self.assertAlmostEqual(compute_standard_average_precision([0.0, 0.0, 0.0, 0.0, 0.0], [0, 0, 0, 1, 1]), 0.4, places=12)
        # All positive -> 1.0 regardless of ties
        self.assertAlmostEqual(compute_standard_average_precision([3.0, 2.0, 2.0, 0.0], [1, 1, 1, 1]), 1.0, places=12)
        # Zero positive -> None (explicitly undefined, never 0.0 or ZeroDivisionError)
        self.assertIsNone(compute_standard_average_precision([2.0, 1.0, 0.0], [0, 0, 0]))
        self.assertIsNone(compute_tie_aware_roc_auc([2.0, 1.0, 0.0], [0, 0, 0]))

        # Non-zero AND zero boundary ties at K=2 must use identical hypergeometric expectation and be order-invariant:
        # Top item (score=5.0, y=1) + 4 tied items at score=0.25 with 2 positives -> K=3 picks 2 of 4 tied -> E[TP] = 1 + 2*(2/4) = 2.0
        scores_nz = [5.0, 0.25, 0.25, 0.25, 0.25, 0.0]
        labels_fwd = [1, 1, 1, 0, 0, 0]
        labels_rev = [1, 0, 0, 1, 1, 0]
        m_fwd = compute_tie_aware_topk_metrics(scores_nz, labels_fwd, k=3)
        m_rev = compute_tie_aware_topk_metrics(scores_nz, labels_rev, k=3)
        self.assertAlmostEqual(m_fwd["expected_tp_at_k"], 2.0, places=12)
        self.assertAlmostEqual(m_fwd["precision_at_k"], 2.0 / 3.0, places=12)
        self.assertAlmostEqual(m_fwd["recall_at_k"], 2.0 / 3.0, places=12)
        self.assertAlmostEqual(m_fwd["precision_at_k"], m_rev["precision_at_k"], places=12)
        self.assertAlmostEqual(m_fwd["recall_at_k"], m_rev["recall_at_k"], places=12)

    def test_r7_05_sqlite_wal_external_commit_sync_and_lossless_64hex_hash(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r7_wal.sqlite"
            results_dir = root / "results"
            self._build_r7_db(db)

            # Switch DB to WAL mode and keep a reader/writer open so <db>-wal and <db>-shm stay live
            keep_conn = sqlite3.connect(db)
            try:
                mode = keep_conn.execute("PRAGMA journal_mode=WAL").fetchone()[0]
                self.assertEqual(str(mode).lower(), "wal")
                keep_conn.execute(
                    "UPDATE target_binding_site SET predicted_ln_kd = -4.0 WHERE gene_symbol = 'SHARED_TARGET' AND targetscan_family = 'fam-140-3p.2'"
                )
                keep_conn.commit()

                # 1) Step 1 analysis under predicted_ln_kd = -4.0
                b1 = run_analysis(
                    db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-140-3p.2,600\nhsa-miR-21-5p,400\n",
                        "options": {"matchingMode": "continuous_langmuir", "maxMirnaMolecules": 500, "maxMrnaMolecules": 5000},
                    },
                    results_dir / "run1",
                )
                h1 = compute_reference_db_content_hash(db)
                self.assertTrue(h1.startswith("sha256:"))
                self.assertEqual(len(h1.split(":", 1)[1]), 64)

                # Lossless IEEE-754 float check: 1e-16 perturbation beyond .12g precision MUST change hash!
                tiny_val = math.nextafter(-4.0, -5.0)
                keep_conn.execute(
                    "UPDATE target_binding_site SET predicted_ln_kd = ? WHERE gene_symbol = 'SHARED_TARGET' AND targetscan_family = 'fam-140-3p.2'",
                    (tiny_val,),
                )
                keep_conn.commit()
                h_ulp = compute_reference_db_content_hash(db)
                self.assertNotEqual(h1, h_ulp)

                # 2) External WAL commit changing predicted_ln_kd from -4.0 to -6.0 WITHOUT clearing any Python caches!
                ext_writer = sqlite3.connect(db)
                try:
                    ext_writer.execute(
                        "UPDATE target_binding_site SET predicted_ln_kd = -6.0 WHERE gene_symbol = 'SHARED_TARGET' AND targetscan_family = 'fam-140-3p.2'"
                    )
                    ext_writer.commit()
                finally:
                    ext_writer.close()

                # Old job MUST fail DB content hash check immediately (even without manual cache clear!)
                with self.assertRaisesRegex(ValueError, "Reference database content mismatch"):
                    run_option_mirna_perturbation(
                        db,
                        {"jobId": b1["jobId"], "mirna": "hsa-miR-140-3p.2", "effect": "mimic_10pct"},
                        results_dir / "run1",
                    )

                # And a fresh analysis MUST read predicted_ln_kd = -6.0 in its binding-site bundle (stronger SHARED_TARGET binding)!
                b2 = run_analysis(
                    db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-140-3p.2,600\nhsa-miR-21-5p,400\n",
                        "options": {"matchingMode": "continuous_langmuir", "maxMirnaMolecules": 500, "maxMrnaMolecules": 5000},
                    },
                    results_dir / "run2",
                )
                with (results_dir / "run1" / b1["jobId"] / "data_a.csv").open() as f1:
                    r1_shared = next(r for r in csv.DictReader(f1) if r["Gene_Symbol"] == "SHARED_TARGET")
                with (results_dir / "run2" / b2["jobId"] / "data_a.csv").open() as f2:
                    r2_shared = next(r for r in csv.DictReader(f2) if r["Gene_Symbol"] == "SHARED_TARGET")
                # Stronger affinity (-6.0 vs -4.0) increases baseline correction_R on SHARED_TARGET!
                self.assertGreater(float(r2_shared["correction_R"]), float(r1_shared["correction_R"]))
            finally:
                keep_conn.close()

    def test_r7_06_partial_interval_overlap_dp_multisite_clip_and_replicate_sister_counts(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r7_bio.sqlite"
            results_dir = root / "results"
            self._build_r7_db(db)

            # (A) Partial 1D interval overlap on TRIPLE_OVERLAP_GENE:
            # A=[100,107] (miR-140-3p.2, strong), B=[104,111] (let-7a, weak bridge), C=[110,117] (miR-21, strong)
            # Under exact 1D transfer-matrix exclusion, A and C are disjoint so BOTH co-occupy (> 0.7 each, sum > 1.5),
            # while bridging site B overlaps both A and C and is sterically suppressed (< 0.05)!
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                pid = int(
                    conn.execute(
                        "SELECT profile_id FROM expression_profile WHERE tissue_code = 'liver' AND condition = 'normal'"
                    ).fetchone()["profile_id"]
                )
                mir_w = {
                    "hsa-miR-140-3p.2": 400_000.0,
                    "hsa-let-7a-5p": 200_000.0,
                    "hsa-miR-21-5p": 400_000.0,
                }
                base_tpm = {"TRIPLE_OVERLAP_GENE": 1_000_000.0}
                sim_comp = simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights=mir_w,
                    max_mirna_molecules=2000,
                    max_mrna_molecules=1000,
                    active_mirna_fraction=0.9,
                    repression_strength=0.8,
                    seed=7,
                    baseline_tpm=base_tpm,
                    matching_mode="continuous_langmuir",
                    site_overlap_mode="competitive",
                )
                per_m_trip = sim_comp["bound_ago2_by_gene_mirna"]["TRIPLE_OVERLAP_GENE"]
                occ_a = per_m_trip.get("hsa-miR-140-3p.2", 0.0)
                occ_b = per_m_trip.get("hsa-let-7a-5p", 0.0)
                occ_c = per_m_trip.get("hsa-miR-21-5p", 0.0)
                # Loaded A=0.72 and C=0.72 per mRNA -> disjoint sites A and C co-occupy (> 1.40 total, well above 1.0 cap!),
                # while overlapping pairs (A+B and B+C) strictly obey steric mutual exclusion (<= 1.0) and B is strongly suppressed!
                self.assertGreater(occ_a, 0.70)
                self.assertGreater(occ_c, 0.70)
                self.assertGreater(occ_a + occ_c, 1.40)
                self.assertLessEqual(occ_a + occ_b, 1.0 + 1e-9)
                self.assertLessEqual(occ_b + occ_c, 1.0 + 1e-9)
                # Under exact_coordinate_only, [100,107], [104,111], [110,117] have distinct (start,end) so B is NOT sterically excluded
                sim_exact_only = simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights=mir_w,
                    max_mirna_molecules=2000,
                    max_mrna_molecules=1000,
                    active_mirna_fraction=0.9,
                    repression_strength=0.8,
                    seed=7,
                    baseline_tpm=base_tpm,
                    matching_mode="continuous_langmuir",
                    site_overlap_mode="exact_coordinate_only",
                )
                per_m_exact = sim_exact_only["bound_ago2_by_gene_mirna"]["TRIPLE_OVERLAP_GENE"]
                occ_b_exact_only = per_m_exact.get("hsa-let-7a-5p", 0.0)
                self.assertGreater(occ_b_exact_only, occ_b * 2.0)
                self.assertGreater(per_m_exact.get("hsa-miR-140-3p.2", 0.0) + occ_b_exact_only, 1.05)
            finally:
                conn.close()

            # (B) Multi-coordinate order-invariant CLIP sites + DB-targeted gene distinct coordinate addition
            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": (
                        "miRNA,expression\n"
                        "hsa-miR-140-3p.2,400\n"
                        "hsa-miR-140-3p.1,400\n"
                        "hsa-miR-125b-5p,500\n"
                        "hsa-miR-125b-1-3p,980.5\n"
                        "hsa-miR-125b-2-3p,2.2\n"
                    ),
                    "options": {"matchingMode": "continuous_langmuir", "maxMirnaMolecules": 1000, "maxMrnaMolecules": 8000},
                },
                results_dir,
            )
            clip_rows = [
                "hsa-miR-140-3p.1,DB_CLIP_GENE,300,308,45",
                "hsa-miR-140-3p.1,NOVEL_CLIP_GENE,120,128,30",
                "hsa-miR-140-3p.1,NOVEL_CLIP_GENE,450,458,80",
            ]
            iso_single = run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_experimental",
                    "experimentalSitesText": "mirna,Gene_Symbol,utr_start,utr_end,reads\nhsa-miR-140-3p.1,NOVEL_CLIP_GENE,120,128,30\n",
                    "panelGenes": ["DB_CLIP_GENE", "NOVEL_CLIP_GENE"],
                },
                results_dir,
            )
            iso_fwd = run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_experimental",
                    "experimentalSitesText": "mirna,Gene_Symbol,utr_start,utr_end,reads\n" + "\n".join(clip_rows) + "\n",
                    "panelGenes": ["DB_CLIP_GENE", "NOVEL_CLIP_GENE"],
                },
                results_dir,
            )
            iso_rev = run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_experimental",
                    "experimentalSitesText": "mirna,Gene_Symbol,utr_start,utr_end,reads\n" + "\n".join(reversed(clip_rows)) + "\n",
                    "panelGenes": ["DB_CLIP_GENE", "NOVEL_CLIP_GENE"],
                },
                results_dir,
            )
            p_single = {r["Gene_Symbol"]: r for r in iso_single["panelGeneComparison"]}
            p_fwd = {r["Gene_Symbol"]: r for r in iso_fwd["panelGeneComparison"]}
            p_rev = {r["Gene_Symbol"]: r for r in iso_rev["panelGeneComparison"]}
            # Order-invariant across forward vs reversed CLIP table rows
            for gk in ("DB_CLIP_GENE", "NOVEL_CLIP_GENE"):
                self.assertEqual(
                    p_fwd[gk]["selectivity_delta_log2fc_isomir_minus_canonical"],
                    p_rev[gk]["selectivity_delta_log2fc_isomir_minus_canonical"],
                )
            # Two distinct CLIP sites on NOVEL_CLIP_GENE produce stronger 5'-isomiR shift than single site
            self.assertLess(
                p_fwd["NOVEL_CLIP_GENE"]["selectivity_delta_log2fc_isomir_minus_canonical"],
                p_single["NOVEL_CLIP_GENE"]["selectivity_delta_log2fc_isomir_minus_canonical"],
            )
            self.assertEqual(p_fwd["NOVEL_CLIP_GENE"]["isomir_a_experimental_site_count"], 2)
            self.assertAlmostEqual(p_fwd["NOVEL_CLIP_GENE"]["isomir_a_experimental_chimera_reads"], 110.0, places=4)
            # DB_CLIP_GENE already had 1 DB site at [80,88] and gained 1 distinct CLIP site at [300,308]
            self.assertEqual(p_fwd["DB_CLIP_GENE"]["isomir_a_experimental_site_count"], 1)
            self.assertLess(
                p_fwd["DB_CLIP_GENE"]["selectivity_delta_log2fc_isomir_minus_canonical"],
                p_single["DB_CLIP_GENE"]["selectivity_delta_log2fc_isomir_minus_canonical"],
            )

            # (C) Pre-averaged float sister-arm abundances suppress binomial CI, whereas integer replicate counts
            # pool exact integer counts (1323/1333) and separate sampling error, replicate dispersion, and conversion sensitivity
            ko_float = run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-125b-5p", "effect": "crispr_ko", "locusId": "MIR125B1", "tfCascadeMode": "off"},
                results_dir,
            )
            ld_float = ko_float["locusContributionDiagnostics"]
            stat_float = ld_float["statisticalInterval95ByArm"]["hsa-miR-125b-5p"]
            self.assertEqual(stat_float["countInputType"], "pre_averaged_or_normalized_non_integer")
            self.assertIsNone(stat_float["lower95"])
            self.assertIsNone(stat_float["upper95"])
            self.assertIsNone(stat_float["countSamplingInterval95"])

            ko_rep = run_option_mirna_perturbation(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "crispr_ko",
                    "locusId": "MIR125B1",
                    "sisterArmReplicateCounts": {"MIR125B1": [745, 371, 207], "MIR125B2": [3, 6, 1]},
                    "tfCascadeMode": "off",
                },
                results_dir,
            )
            ld_rep = ko_rep["locusContributionDiagnostics"]
            unc = ld_rep["statisticalInterval95ByArm"]["hsa-miR-125b-5p"]
            self.assertEqual(unc["countInputType"], "per_replicate_integer_counts")
            self.assertEqual(unc["deletedOppositeArmReads"], 1323)
            self.assertEqual(unc["totalOppositeArmReads"], 1333)
            self.assertIsNotNone(unc["countSamplingInterval95"])
            self.assertEqual(unc["countSamplingInterval95"]["pooledTrials"], 1333)
            self.assertIsNotNone(unc["betweenReplicateVariation"])
            self.assertEqual(unc["replicateCount"], 3)
            self.assertIsNotNone(unc["conversionAssumptionSensitivityRange"])
            sens_arm = ld_rep["sensitivityShareBoundsByArm"]["hsa-miR-125b-5p"]
            self.assertGreaterEqual(sens_arm["evaluatedGridPointCount"], 5)


class Round8V150ScientificRegressionTests(unittest.TestCase):
    """Round-8 peer-review regression suite verifying every v1.5.0 scientific, statistical, and numerical fix."""

    def _build_r7_db(self, db_path: Path) -> None:
        Round7V140ScientificRegressionTests()._build_r7_db(db_path)

    def test_r8_01_reverse_inter_clone_controls_df0_na_and_paired_donor_units(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r8_rev.sqlite"
            results_dir = root / "results"
            self._build_r7_db(db)

            base = run_analysis(
                db,
                {
                    "tissue": "colon",
                    "condition": "cancer",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,1000\nhsa-miR-21-5p,600\nhsa-miR-140-3p.2,300\n",
                    "options": {"presetProfile": "paper_benchmark_v1_5"},
                },
                results_dir,
            )
            self.assertEqual(base["summary"]["presetProfile"], "paper_benchmark_v1_5")

            genes = ["MIR125_TARG"] + [f"BG_R7_{i:02d}" for i in range(1, 31)]
            rng = random.Random(20261123)

            def _make_clone_matrix_and_design(ctrl_clones: list[str], trt_clones: list[str]) -> tuple[str, str]:
                passages = ["p1", "p3", "p4"]
                sample_cols: list[str] = []
                design_lines = ["sample,group,block,clone"]
                for cl in ctrl_clones:
                    for ps in passages:
                        sname = f"{cl}_{ps}"
                        sample_cols.append(sname)
                        design_lines.append(f"{sname},control,{ps},{cl}")
                for cl in trt_clones:
                    for ps in passages:
                        sname = f"{cl}_{ps}"
                        sample_cols.append(sname)
                        design_lines.append(f"{sname},treatment,{ps},{cl}")
                mat_lines = [",".join(["Gene_Symbol"] + sample_cols)]
                for g in genes:
                    is_125 = g in {"MIR125_TARG", "BG_R7_01", "BG_R7_02", "BG_R7_03", "BG_R7_04", "BG_R7_05", "BG_R7_06"}
                    vals: list[str] = []
                    for sname in sample_cols:
                        cl_id = sname.split("_", 1)[0]
                        is_t = cl_id in trt_clones
                        base_l2 = 6.2 + (0.45 if (is_t and is_125) else 0.0) + rng.gauss(0.0, 0.12)
                        vals.append(f"{(2.0 ** base_l2) - 1.0:.4f}")
                    mat_lines.append(",".join([g] + vals))
                return "\n".join(mat_lines), "\n".join(design_lines)

            # (1) A12+A13 vs A17+A22 (2 vs 2 clones across 3 passages): comb(4,2) = 6 allocations, min_p = 1/6 = 0.166667
            mat_a, des_a = _make_clone_matrix_and_design(["A12", "A13"], ["A17", "A22"])
            rev_a = run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "replicateMatrixText": mat_a, "replicateDesignText": des_a, "permutationCount": 100},
                results_dir,
            )
            self.assertTrue(rev_a["estimableTreatmentContrast"])
            self.assertEqual(rev_a["permutationDesignSummary"]["totalDistinctExchangeableAllocations"], 6)
            self.assertAlmostEqual(rev_a["permutationDesignSummary"]["minAchievablePermutationP"], 1.0 / 6.0, places=5)

            # (2) B30 vs B34 (1 vs 1 clone across 3 passages): residual df = 0 -> estimableTreatmentContrast=False,
            # analytic_q_value=None (NA), descriptive family ranking preserved, clone allocations = 2, min_p = 0.5
            mat_b, des_b = _make_clone_matrix_and_design(["B30"], ["B34"])
            rev_b = run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "replicateMatrixText": mat_b, "replicateDesignText": des_b, "permutationCount": 100},
                results_dir,
            )
            self.assertFalse(rev_b["estimableTreatmentContrast"])
            self.assertEqual(rev_b["designIdentifiability"], "pseudoreplicated_single_unit_per_group")
            self.assertEqual(rev_b["significantDriversCount"], 0)
            self.assertEqual(rev_b["permutationDesignSummary"]["totalDistinctExchangeableAllocations"], 2)
            self.assertAlmostEqual(rev_b["permutationDesignSummary"]["minAchievablePermutationP"], 0.5, places=6)
            self.assertTrue(rev_b["topDrivers"])
            self.assertEqual(rev_b["topDrivers"][0]["seed_family"], "fam-125b-5p")
            for row in rev_b["topDrivers"]:
                self.assertFalse(row["is_significant"])
                self.assertIsNone(row["analytic_q_value"])
                self.assertIsNone(row["q_value"])
                self.assertIsNotNone(row["concordance_z_score"])
                self.assertAlmostEqual(row["empirical_permutation_p_value"], 0.5, places=6)

            # (3) C55 vs D82+D84 (1 vs 2 clones across 3 passages): comb(3,1) = 3 allocations, min_p = 1/3 = 0.333333
            mat_c, des_c = _make_clone_matrix_and_design(["C55"], ["D82", "D84"])
            rev_c = run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "replicateMatrixText": mat_c, "replicateDesignText": des_c, "permutationCount": 100},
                results_dir,
            )
            self.assertTrue(rev_c["estimableTreatmentContrast"])
            self.assertEqual(rev_c["permutationDesignSummary"]["totalDistinctExchangeableAllocations"], 3)
            self.assertAlmostEqual(rev_c["permutationDesignSummary"]["minAchievablePermutationP"], 1.0 / 3.0, places=5)

            # (4) Paired 3 donors (D1, D2, D3 pre/post): passing donor IDs via replicateUnits ALONE (`clone` column)
            # MUST yield paired 2^3 = 8 allocations (p_min = 0.125), identical to passing `block`!
            donor_samples = ["D1_pre", "D1_post", "D2_pre", "D2_post", "D3_pre", "D3_post"]
            donor_mat_lines = [",".join(["Gene_Symbol"] + donor_samples)]
            for g in genes:
                is_125 = g in {"MIR125_TARG", "BG_R7_01", "BG_R7_02", "BG_R7_03", "BG_R7_04", "BG_R7_05", "BG_R7_06"}
                d_vals: list[str] = []
                for d_idx in range(3):
                    pre_l2 = 6.0 + 0.5 * d_idx + rng.gauss(0.0, 0.05)
                    post_l2 = pre_l2 + (0.85 if is_125 else rng.gauss(0.0, 0.06))
                    d_vals.append(f"{(2.0 ** pre_l2) - 1.0:.4f}")
                    d_vals.append(f"{(2.0 ** post_l2) - 1.0:.4f}")
                donor_mat_lines.append(",".join([g] + d_vals))
            donor_mat_txt = "\n".join(donor_mat_lines)
            des_units_only = "\n".join(
                [
                    "sample,group,clone",
                    "D1_pre,control,D1",
                    "D1_post,treatment,D1",
                    "D2_pre,control,D2",
                    "D2_post,treatment,D2",
                    "D3_pre,control,D3",
                    "D3_post,treatment,D3",
                ]
            )
            des_blocks = "\n".join(
                [
                    "sample,group,block",
                    "D1_pre,control,D1",
                    "D1_post,treatment,D1",
                    "D2_pre,control,D2",
                    "D2_post,treatment,D2",
                    "D3_pre,control,D3",
                    "D3_post,treatment,D3",
                ]
            )
            rev_u = run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "replicateMatrixText": donor_mat_txt, "replicateDesignText": des_units_only, "permutationCount": 100},
                results_dir,
            )
            rev_bl = run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "replicateMatrixText": donor_mat_txt, "replicateDesignText": des_blocks, "permutationCount": 100},
                results_dir,
            )
            self.assertEqual(rev_u["designIdentifiability"], "estimable_paired_biological_units")
            self.assertEqual(rev_u["permutationDesignSummary"]["totalDistinctExchangeableAllocations"], 8)
            self.assertAlmostEqual(rev_u["permutationDesignSummary"]["minAchievablePermutationP"], 0.125, places=6)
            self.assertAlmostEqual(
                rev_u["topDrivers"][0]["concordance_z_score"],
                rev_bl["topDrivers"][0]["concordance_z_score"],
                places=6,
            )
            self.assertAlmostEqual(
                rev_u["topDrivers"][0]["analytic_q_value"],
                rev_bl["topDrivers"][0]["analytic_q_value"],
                places=6,
            )

    def test_r8_02_utr_isoform_mixture_steric_occupancy_exact_numbers(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r8_isomix.sqlite"
            self._build_r7_db(db)

            # Add ISO_MIX_GENE with proximal site A=[100,107] (fam-140-3p.2) and overlapping distal site B=[104,111] (fam-let-7),
            # calibrated so z_A = 1.0 and z_B = 1.0 at fixed free guide (f_tot = 0.25 each, s_ka = 4.0 -> ln_kd = -ln(4/3)).
            ln_kd_unit_z = -math.log(4.0 / 3.0)
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                add_prediction(conn, "fam-140-3p.2", "ISO_MIX_GENE", -0.40, 95, 1, "ENST_MIX.1", "8mer", "100-107", 1.0)
                add_binding_site(conn, "fam-140-3p.2", "ISO_MIX_GENE", "ENST_MIX.1", 100, 107, "8mer", -0.40, -0.40, 1.0, ln_kd_unit_z)
                add_prediction(conn, "fam-let-7", "ISO_MIX_GENE", -0.40, 95, 1, "ENST_MIX.1", "8mer", "104-111", 1.0)
                add_binding_site(conn, "fam-let-7", "ISO_MIX_GENE", "ENST_MIX.1", 104, 111, "8mer", -0.40, -0.40, 1.0, ln_kd_unit_z)
                conn.commit()

                pid = int(
                    conn.execute(
                        "SELECT profile_id FROM expression_profile WHERE tissue_code = 'liver' AND condition = 'normal'"
                    ).fetchone()["profile_id"]
                )
                mir_w = {"hsa-miR-140-3p.2": 500.0, "hsa-let-7a-5p": 500.0}
                base_tpm = {"ISO_MIX_GENE": 1_000_000.0}

                expected_table = [
                    (0.00, 0.5000),
                    (0.01, 0.4983),
                    (0.50, 0.4167),
                    (1.00, 0.3333),
                ]
                for long_share, expected_occ_a in expected_table:
                    short_share = round(1.0 - long_share, 6)
                    utr_profiles = {
                        "ISO_MIX_GENE": [
                            {"transcriptId": "ENST_MIX.1", "utrLength": 108, "expressionShare": short_share, "isoformType": "tandem_apa"},
                            {"transcriptId": "ENST_MIX.1", "utrLength": 500, "expressionShare": long_share, "isoformType": "tandem_apa"},
                        ]
                    }
                    sim_fixed = simulate_expression_profile(
                        conn,
                        profile_id=pid,
                        input_type="ngs",
                        mirna_weights=mir_w,
                        max_mirna_molecules=1000,
                        max_mrna_molecules=1000,
                        active_mirna_fraction=0.5,
                        repression_strength=0.8,
                        seed=1,
                        baseline_tpm=base_tpm,
                        utr_isoform_profiles=utr_profiles,
                        matching_mode="loading_competition_only",
                        site_overlap_mode="competitive",
                    )
                    occ_a_utr = sim_fixed["bound_ago2_by_gene_mirna"]["ISO_MIX_GENE"]["hsa-miR-140-3p.2"]
                    exact_expected = short_share * 0.5 + long_share * (1.0 / 3.0)
                    self.assertAlmostEqual(occ_a_utr, exact_expected, places=10)
                    self.assertAlmostEqual(round(occ_a_utr, 4), expected_occ_a, places=4)

                    # Site-ratio nested tandem APA fallback MUST produce the identical occupancy & disclose its assumption!
                    site_ratios = {"ISO_MIX_GENE": {"100-107": 1.0, "104-111": long_share}}
                    sim_nested = simulate_expression_profile(
                        conn,
                        profile_id=pid,
                        input_type="ngs",
                        mirna_weights=mir_w,
                        max_mirna_molecules=1000,
                        max_mrna_molecules=1000,
                        active_mirna_fraction=0.5,
                        repression_strength=0.8,
                        seed=1,
                        baseline_tpm=base_tpm,
                        site_isoform_ratios=site_ratios,
                        matching_mode="loading_competition_only",
                        site_overlap_mode="competitive",
                    )
                    occ_a_nested = sim_nested["bound_ago2_by_gene_mirna"]["ISO_MIX_GENE"]["hsa-miR-140-3p.2"]
                    self.assertAlmostEqual(occ_a_nested, exact_expected, places=10)
                    if 0.0 < long_share < 1.0:
                        self.assertEqual(sim_fixed["matching_diagnostics"]["isoformCooccurrenceMode"], "explicit_utr_isoform_profiles")
                        self.assertEqual(sim_nested["matching_diagnostics"]["isoformCooccurrenceMode"], "nested_tandem_apa_monotonic")

                # Verify full coupled mass conservation under 50%/50% short/long mixture in continuous_langmuir
                sim_coupled = simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights=mir_w,
                    max_mirna_molecules=1000,
                    max_mrna_molecules=1000,
                    active_mirna_fraction=0.5,
                    repression_strength=0.8,
                    seed=1,
                    baseline_tpm=base_tpm,
                    utr_isoform_profiles={
                        "ISO_MIX_GENE": [
                            {"transcriptId": "ENST_MIX.1", "utrLength": 108, "expressionShare": 0.5, "isoformType": "tandem_apa"},
                            {"transcriptId": "ENST_MIX.1", "utrLength": 500, "expressionShare": 0.5, "isoformType": "tandem_apa"},
                        ]
                    },
                    matching_mode="continuous_langmuir",
                    site_overlap_mode="competitive",
                )
                self.assertTrue(sim_coupled["matching_diagnostics"]["massConservationConverged"])
                self.assertLessEqual(sim_coupled["matching_diagnostics"]["massConservationMaxError"], 1e-13)
            finally:
                conn.close()

    def test_r8_03_concurrent_wal_commit_after_compatibility_check_zero_no_change(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r8_wal_race.sqlite"
            results_dir = root / "results"
            self._build_r7_db(db)

            keep_conn = sqlite3.connect(db)
            try:
                mode = keep_conn.execute("PRAGMA journal_mode=WAL").fetchone()[0]
                self.assertEqual(str(mode).lower(), "wal")
                keep_conn.commit()

                base = run_analysis(
                    db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-140-3p.2,500\nhsa-miR-21-5p,500\nhsa-miR-125b-5p,400\n",
                        "options": {"matchingMode": "continuous_langmuir", "maxMirnaMolecules": 1200, "maxMrnaMolecules": 10000},
                    },
                    results_dir,
                )

                orig_check = analysis_mod.require_compatible_analysis_state
                injected_commits = {"count": 0}

                def _hooked_check(state: dict[str, Any], db_path: Path | None = None, *, conn: sqlite3.Connection | None = None) -> None:
                    orig_check(state, db_path=db_path, conn=conn)
                    # Inject an external WAL commit right AFTER compatibility check passes and BEFORE simulation!
                    writer = sqlite3.connect(db)
                    try:
                        writer.execute(
                            "UPDATE target_binding_site SET predicted_ln_kd = -6.4, weighted_context_score = -0.85 "
                            "WHERE gene_symbol IN ('SHARED_TARGET', 'BYSTANDER_TARG', 'MIR125_TARG')"
                        )
                        writer.execute(
                            "UPDATE target_prediction SET weighted_context_score = -0.85, context_score = -0.85 "
                            "WHERE gene_symbol IN ('SHARED_TARGET', 'BYSTANDER_TARG', 'MIR125_TARG')"
                        )
                        writer.commit()
                        injected_commits["count"] += 1
                    finally:
                        writer.close()

                with mock.patch.object(analysis_mod, "require_compatible_analysis_state", side_effect=_hooked_check):
                    nc = run_option_mirna_perturbation(
                        db,
                        {"jobId": base["jobId"], "mirna": "hsa-miR-140-3p.2", "effect": "no_change", "tfCascadeMode": "off"},
                        results_dir,
                    )
                self.assertEqual(injected_commits["count"], 1)
                self.assertEqual(nc["summary"]["changed1_5x"], 0)
                nc_csv = results_dir / base["jobId"] / nc["files"]["dataB"].rsplit("/", 1)[-1]
                with nc_csv.open("r", encoding="utf-8") as fh:
                    rows_nc = list(csv.DictReader(fh))
                self.assertGreaterEqual(len(rows_nc), 40)
                max_abs_lfc = max(abs(float(r["log2_fold_change"])) for r in rows_nc)
                self.assertEqual(max_abs_lfc, 0.0)
                # Provenance JSON must record the exact Step 1 snapshot hash!
                self.assertEqual(nc["provenance"]["dbContentHash"], nc["provenance"]["baseDbContentHash"])

                # Now that the external WAL commit has landed, any NEW Step 2 request on the stale job MUST reject!
                with self.assertRaisesRegex(ValueError, "Reference database content mismatch"):
                    run_option_mirna_perturbation(
                        db,
                        {"jobId": base["jobId"], "mirna": "hsa-miR-140-3p.2", "effect": "no_change", "tfCascadeMode": "off"},
                        results_dir,
                    )
            finally:
                keep_conn.close()

    def test_r8_04_sister_arm_df2_t_interval_strict_integer_validation_and_0998021_endpoint(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r8_locus.sqlite"
            results_dir = root / "results"
            self._build_r7_db(db)

            base = run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,500\nhsa-miR-125b-1-3p,980\nhsa-miR-125b-2-3p,2\n",
                    "options": {"matchingMode": "continuous_langmuir", "maxMirnaMolecules": 1000, "maxMrnaMolecules": 8000},
                },
                results_dir,
            )

            # 1) Exact MIR125B1 [745, 371, 207] vs MIR125B2 [3, 6, 1] -> df = 2, t(0.975, 2) = 4.3027 -> [0.9574, 0.9984]
            ko = run_option_mirna_perturbation(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "crispr_ko",
                    "locusId": "MIR125B1",
                    "sisterArmReplicateCounts": {"MIR125B1": [745, 371, 207], "MIR125B2": [3, 6, 1]},
                    "tfCascadeMode": "off",
                },
                results_dir,
            )
            ld = ko["locusContributionDiagnostics"]
            unc = ld["statisticalInterval95ByArm"]["hsa-miR-125b-5p"]
            rep_var = unc["betweenReplicateVariation"]
            self.assertEqual(rep_var["degreesOfFreedom"], 2)
            self.assertAlmostEqual(rep_var["tCritical975"], 4.302653, places=5)
            self.assertAlmostEqual(rep_var["lower95"], 0.9574, places=4)
            self.assertAlmostEqual(rep_var["upper95"], 0.9984, places=4)

            # 2) Sensitivity grid MUST include upper conversion endpoint 0.998021 (not clamped at 0.995!) and record shares in CSV
            conv_hi = unc["conversionAssumptionSensitivityRange"]["implied5pShareBounds"][1]
            self.assertAlmostEqual(conv_hi, 0.998021, places=6)
            sens_bounds = ld["sensitivityShareBoundsByArm"]["hsa-miR-125b-5p"]
            self.assertGreaterEqual(sens_bounds["maxDeletedShare"], 0.998021)
            self.assertIn(round(conv_hi, 6), [round(x, 6) for x in ld["evaluatedGridShares"]])
            ko_csv = results_dir / base["jobId"] / ko["files"]["dataB"].rsplit("/", 1)[-1]
            with ko_csv.open("r", encoding="utf-8") as fh:
                first_row = next(csv.DictReader(fh))
            self.assertIn("locus_evaluated_grid_shares", first_row)
            self.assertIn("0.998021", first_row["locus_evaluated_grid_shares"])
            self.assertEqual(int(first_row["locus_evaluated_grid_points"]), len(ld["evaluatedGridShares"]))

            # 3) Non-integer floats, negative numbers, and booleans MUST raise ValueError instead of rounding/clamping
            for bad_counts in (
                {"MIR125B1": [745.4, 371, 207], "MIR125B2": [3, 6, 1]},
                {"MIR125B1": ["745.2", "371", "207"], "MIR125B2": [3, 6, 1]},
                {"MIR125B1": [-5, 371, 207], "MIR125B2": [3, 6, 1]},
                {"MIR125B1": [True, 371, 207], "MIR125B2": [3, 6, 1]},
            ):
                with self.assertRaisesRegex(ValueError, "sisterArmReplicateCounts"):
                    run_option_mirna_perturbation(
                        db,
                        {
                            "jobId": base["jobId"],
                            "mirna": "hsa-miR-125b-5p",
                            "effect": "crispr_ko",
                            "locusId": "MIR125B1",
                            "sisterArmReplicateCounts": bad_counts,
                            "tfCascadeMode": "off",
                        },
                        results_dir,
                    )

    def test_r8_05_clip_depth_invariance_null_kd_source_and_solver_1e13_convergence(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r8_clip_conv.sqlite"
            results_dir = root / "results"
            self._build_r7_db(db)

            # Add a DB target with NULL predicted_ln_kd and a DB target with mixed NULL + non-NULL predicted_ln_kd
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                add_prediction(conn, "fam-140-3p.2", "BG_R7_01", -0.36, 92, 1, "ENST_NULLKD.1", "8mer", "120-128", 1.0)
                add_binding_site(conn, "fam-140-3p.2", "BG_R7_01", "ENST_NULLKD.1", 120, 128, "8mer", -0.36, -0.36, 1.0, None)

                add_prediction(conn, "fam-140-3p.2", "BG_R7_02", -0.52, 96, 2, "ENST_MIXKD.1", "8mer", "120-220", 1.0)
                add_binding_site(conn, "fam-140-3p.2", "BG_R7_02", "ENST_MIXKD.1", 120, 128, "8mer", -0.30, -0.30, 1.0, -4.2)
                add_binding_site(conn, "fam-140-3p.2", "BG_R7_02", "ENST_MIXKD.1", 212, 220, "7mer-m8", -0.22, -0.22, 1.0, None)

                # Stiff shared site with ln KD = -6.0 (exact reviewer counterexample: 2 guides, 1 shared site)
                conn.execute(
                    "UPDATE target_binding_site SET predicted_ln_kd = -6.0 WHERE gene_symbol = 'SHARED_TARGET'"
                )
                conn.commit()

                pid = int(
                    conn.execute(
                        "SELECT profile_id FROM expression_profile WHERE tissue_code = 'liver' AND condition = 'normal'"
                    ).fetchone()["profile_id"]
                )
                np_modes = (True, False) if getattr(analysis_mod, "np", None) is not None else (False,)
                for use_np in np_modes:
                    with mock.patch.object(analysis_mod, "HAS_NUMPY", use_np):
                        sim_stiff = simulate_expression_profile(
                            conn,
                            profile_id=pid,
                            input_type="ngs",
                            mirna_weights={"hsa-miR-140-3p.2": 500.0, "hsa-miR-21-5p": 500.0},
                            max_mirna_molecules=1000,
                            max_mrna_molecules=1000,
                            active_mirna_fraction=0.8,
                            repression_strength=0.8,
                            seed=5,
                            baseline_tpm={"SHARED_TARGET": 1_000_000.0},
                            matching_mode="continuous_langmuir",
                            site_overlap_mode="competitive",
                        )
                    diag_s = sim_stiff["matching_diagnostics"]
                    self.assertTrue(diag_s["massConservationConverged"])
                    self.assertLessEqual(diag_s["massConservationMaxError"], 1e-13)
            finally:
                conn.close()

            base = run_analysis(
                db,
                {
                    "tissue": "colon",
                    "condition": "cancer",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-140-3p.2,400\nhsa-miR-140-3p.1,400\n",
                    "options": {"matchingMode": "continuous_langmuir", "maxMirnaMolecules": 1000, "maxMrnaMolecules": 8000},
                },
                results_dir,
            )
            # Check saved tissueLabel & conditionLabel for GUI #analysisStamp accuracy
            self.assertEqual(base["summary"]["tissue"], "colon")
            self.assertTrue(base["summary"]["tissueLabel"])
            self.assertEqual(base["summary"]["condition"], "cancer")
            self.assertIn("Cancer", base["summary"]["conditionLabel"])

            iso_low_depth = run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_experimental",
                    "experimentalSitesText": "mirna,Gene_Symbol,utr_start,utr_end,reads\nhsa-miR-140-3p.1,NOVEL_CLIP_GENE,120,128,5\n",
                    "panelGenes": ["NOVEL_CLIP_GENE", "BG_R7_01", "BG_R7_02", "SHARED_TARGET"],
                },
                results_dir,
            )
            iso_high_depth = run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_experimental",
                    "experimentalSitesText": "mirna,Gene_Symbol,utr_start,utr_end,reads\nhsa-miR-140-3p.1,NOVEL_CLIP_GENE,120,128,5000\n",
                    "panelGenes": ["NOVEL_CLIP_GENE", "BG_R7_01", "BG_R7_02", "SHARED_TARGET"],
                },
                results_dir,
            )
            p_lo = {r["Gene_Symbol"]: r for r in iso_low_depth["panelGeneComparison"]}
            p_hi = {r["Gene_Symbol"]: r for r in iso_high_depth["panelGeneComparison"]}

            # Sequencing depth (5 reads vs 5000 reads) is recorded as binding evidence, while predicted LFC is strictly invariant!
            self.assertAlmostEqual(p_lo["NOVEL_CLIP_GENE"]["isomir_a_experimental_chimera_reads"], 5.0, places=4)
            self.assertAlmostEqual(p_hi["NOVEL_CLIP_GENE"]["isomir_a_experimental_chimera_reads"], 5000.0, places=4)
            self.assertEqual(
                p_lo["NOVEL_CLIP_GENE"]["isomir_a_only_predicted_log2fc"],
                p_hi["NOVEL_CLIP_GENE"]["isomir_a_only_predicted_log2fc"],
            )
            self.assertEqual(
                p_lo["NOVEL_CLIP_GENE"]["selectivity_delta_log2fc_isomir_minus_canonical"],
                p_hi["NOVEL_CLIP_GENE"]["selectivity_delta_log2fc_isomir_minus_canonical"],
            )
            self.assertEqual(
                p_lo["NOVEL_CLIP_GENE"]["isomir_a_affinity_source"],
                "depth_invariant_experimental_mre_prior",
            )

            # Truthful DB affinity_source labels when predicted_ln_kd IS NULL vs mixed vs non-NULL
            self.assertEqual(p_lo["BG_R7_01"]["canonical_affinity_source"], "targetscan_context_score_fallback")
            self.assertEqual(p_lo["BG_R7_02"]["canonical_affinity_source"], "targetscan_kd_plus_context_fallback")
            self.assertEqual(p_lo["SHARED_TARGET"]["canonical_affinity_source"], "targetscan_kd_biochemical")


class Round9V160ScientificRegressionTests(unittest.TestCase):
    """Round-9 peer-review regression suite verifying every v1.6.0 scientific, statistical, numerical, and provenance fix."""

    def _build_r7_db(self, db_path: Path) -> None:
        Round7V140ScientificRegressionTests()._build_r7_db(db_path)

    def test_r9_01_coexisting_donor_and_batch_rank_identifiability_and_stratified_units(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r9_design.sqlite"
            results_dir = root / "results"
            self._build_r7_db(db)

            base = run_analysis(
                db,
                {
                    "tissue": "colon",
                    "condition": "cancer",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,1000\nhsa-miR-21-5p,600\nhsa-miR-140-3p.2,300\n",
                    "options": {"presetProfile": "paper_benchmark_v1_6"},
                },
                results_dir,
            )
            self.assertEqual(base["summary"]["presetProfile"], "paper_benchmark_v1_6")

            conn = sqlite3.connect(db)
            try:
                genes = [str(r[0]) for r in conn.execute("SELECT DISTINCT gene_symbol FROM mrna_expression ORDER BY gene_symbol")]
            finally:
                conn.close()

            rng = random.Random(20261124)
            samples_6 = ["S1", "S2", "S3", "S4", "S5", "S6"]
            mat_lines = [",".join(["Gene_Symbol"] + samples_6)]
            for g in genes:
                is_125 = g in {"MIR125_TARG", "BG_R7_01", "BG_R7_02", "BG_R7_03", "BG_R7_04", "BG_R7_05"}
                vals: list[str] = []
                for s_i in range(6):
                    is_trt = (s_i % 2 == 1)
                    l2 = 6.0 + 0.3 * (s_i // 2) + ((0.9 if is_125 else 0.0) if is_trt else 0.0) + rng.gauss(0.0, 0.05)
                    vals.append(f"{(2.0 ** l2) - 1.0:.4f}")
                mat_lines.append(",".join([g] + vals))
            mat_txt = "\n".join(mat_lines)

            # (a) 3 paired donors (D1..D3) where ALL controls are in BatchA and ALL treatments are in BatchB -> unestimable!
            des_confounded_donor_batch = "\n".join(
                [
                    "sample,group,donor,batch",
                    "S1,control,D1,BatchA",
                    "S2,treatment,D1,BatchB",
                    "S3,control,D2,BatchA",
                    "S4,treatment,D2,BatchB",
                    "S5,control,D3,BatchA",
                    "S6,treatment,D3,BatchB",
                ]
            )
            rev_conf = run_option_reverse_mirage(
                db,
                {
                    "jobId": base["jobId"],
                    "replicateMatrixText": mat_txt,
                    "replicateDesignText": des_confounded_donor_batch,
                    "permutationCount": 100,
                },
                results_dir,
            )
            self.assertFalse(rev_conf["estimableTreatmentContrast"])
            self.assertEqual(rev_conf["designIdentifiability"], "unestimable_batch_confounded")
            self.assertEqual(rev_conf["significantDriversCount"], 0)
            self.assertEqual(rev_conf["permutationDesignSummary"]["residualDegreesOfFreedom"], 0)
            for row in rev_conf["topDrivers"]:
                self.assertFalse(row["is_significant"])
                self.assertIsNone(row["analytic_q_value"])
                self.assertIsNone(row["empirical_permutation_p_value"])

            # (b) 3 batches (B1..B3), each with 1 control + 1 treated independent person (U1..U6) -> df=2 and 2^3 = 8 allocations (NOT 20)!
            des_stratified_units = "\n".join(
                [
                    "sample,group,unit,batch",
                    "S1,control,U1,B1",
                    "S2,treatment,U2,B1",
                    "S3,control,U3,B2",
                    "S4,treatment,U4,B2",
                    "S5,control,U5,B3",
                    "S6,treatment,U6,B3",
                ]
            )
            rev_strat = run_option_reverse_mirage(
                db,
                {
                    "jobId": base["jobId"],
                    "replicateMatrixText": mat_txt,
                    "replicateDesignText": des_stratified_units,
                    "permutationCount": 100,
                },
                results_dir,
            )
            self.assertTrue(rev_strat["estimableTreatmentContrast"])
            self.assertEqual(rev_strat["designIdentifiability"], "estimable_block_stratified_biological_units")
            self.assertEqual(rev_strat["permutationDesignSummary"]["residualDegreesOfFreedom"], 2)
            self.assertEqual(rev_strat["permutationDesignSummary"]["totalDistinctExchangeableAllocations"], 8)
            self.assertAlmostEqual(rev_strat["permutationDesignSummary"]["minAchievablePermutationP"], 0.125, places=6)

            # (c) Metadata row/length mismatch MUST raise ValueError instead of falling back to independent 2-group!
            c_dicts = [{g: 50.0 for g in genes} for _ in range(3)]
            t_dicts = [{g: 55.0 for g in genes} for _ in range(3)]
            with self.assertRaises(ValueError):
                run_option_reverse_mirage(
                    db,
                    {
                        "jobId": base["jobId"],
                        "controlReplicates": c_dicts,
                        "treatmentReplicates": t_dicts,
                        "replicateUnits": {"control": ["U1", "U2"], "treatment": ["U3", "U4", "U5"]},
                    },
                    results_dir,
                )
            with self.assertRaises(ValueError):
                run_option_reverse_mirage(
                    db,
                    {
                        "jobId": base["jobId"],
                        "controlReplicates": c_dicts,
                        "treatmentReplicates": t_dicts,
                        "replicateBlocks": {"control": ["B1", "B2", "B3"], "treatment": ["B1", "B2"]},
                    },
                    results_dir,
                )

    def test_r9_02_reverse_mirage_exact_permutation_uniformity_all_20_allocations_and_fdr_cap(self) -> None:
        from itertools import combinations

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r9_perm.sqlite"
            results_dir = root / "results"
            self._build_r7_db(db)

            base = run_analysis(
                db,
                {
                    "tissue": "colon",
                    "condition": "cancer",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,1000\nhsa-miR-21-5p,600\nhsa-miR-140-3p.2,300\n",
                },
                results_dir,
            )
            conn = sqlite3.connect(db)
            try:
                genes = [str(r[0]) for r in conn.execute("SELECT DISTINCT gene_symbol FROM mrna_expression ORDER BY gene_symbol")]
            finally:
                conn.close()

            # Build 6 exchangeable null samples with heteroscedastic gene variances (where fixing observed EB weights previously broke exact uniformity)
            rng = random.Random(20261199)
            six_samples: list[dict[str, float]] = [{} for _ in range(6)]
            for gi, g in enumerate(genes):
                sigma_g = 0.08 if (gi % 3 == 0) else (0.55 if (gi % 3 == 1) else 0.25)
                base_tpm_g = 20.0 + 15.0 * (gi % 7)
                for si in range(6):
                    six_samples[si][g] = base_tpm_g * (2.0 ** rng.gauss(0.0, sigma_g))

            np_modes = (True, False) if getattr(analysis_mod, "np", None) is not None else (False,)
            for use_np in np_modes:
                pvals_by_hyp: dict[tuple[str, str], list[float]] = {}
                with mock.patch.object(analysis_mod, "HAS_NUMPY", use_np):
                    for trt_tuple in combinations(range(6), 3):
                        t_set = set(trt_tuple)
                        c_reps = [six_samples[i] for i in range(6) if i not in t_set]
                        t_reps = [six_samples[i] for i in range(6) if i in t_set]
                        res_20 = run_option_reverse_mirage(
                            db,
                            {
                                "jobId": base["jobId"],
                                "controlReplicates": c_reps,
                                "treatmentReplicates": t_reps,
                                "permutationCount": 100,
                            },
                            results_dir,
                        )
                        all_csv = results_dir / base["jobId"] / Path(res_20["allHypothesesFile"]).name
                        with all_csv.open("r", encoding="utf-8") as fh:
                            for row in csv.DictReader(fh):
                                key = (row["seed_family"], row["hypothesis_direction"])
                                pvals_by_hyp.setdefault(key, []).append(float(row["empirical_permutation_p_value"]))

                self.assertTrue(pvals_by_hyp)
                for hyp_key, pv_list in pvals_by_hyp.items():
                    self.assertEqual(len(pv_list), 20)
                    hits_005 = sum(1 for pv in pv_list if pv <= 0.05 + 1e-12)
                    self.assertLessEqual(
                        hits_005,
                        1,
                        msg=f"use_np={use_np}, hypothesis={hyp_key} had {hits_005}/20 with perm_p <= 0.05",
                    )

            # Verify server honors up to MAX_REVERSE_PERMUTATIONS = 2000 (1999 non-identity + 1 identity) and hypothesis-aware FDR resolution!
            c_12 = [{g: 40.0 + rng.gauss(0.0, 2.0) for g in genes} for _ in range(12)]
            t_12 = [{g: 40.0 + rng.gauss(0.0, 2.0) for g in genes} for _ in range(12)]
            res_2000 = run_option_reverse_mirage(
                db,
                {
                    "jobId": base["jobId"],
                    "controlReplicates": c_12,
                    "treatmentReplicates": t_12,
                    "permutationCount": 2000,
                },
                results_dir,
            )
            p_sum_2000 = res_2000["permutationDesignSummary"]
            self.assertEqual(p_sum_2000["requestedPermutations"], 2000)
            self.assertEqual(res_2000["permutationsEvaluated"], 2000)
            self.assertEqual(p_sum_2000["distinctAllocationsEvaluated"], 2001)
            self.assertAlmostEqual(p_sum_2000["minAchievablePermutationP"], 1.0 / 2001.0, places=6)
            self.assertTrue(p_sum_2000["singleHypothesisP005Achievable"])
            self.assertTrue(p_sum_2000["fdrResolutionSufficient"])

    def test_r9_03_mutually_exclusive_complete_and_partial_isoforms_smooth_continuity_at_50pct(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r9_iso50.sqlite"
            self._build_r7_db(db)

            ln_kd_unit_z = -math.log(4.0 / 3.0)
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                # Include both transcript-tagged and empty-transcriptId DB sites to verify explicit isoform profiles govern both!
                add_prediction(conn, "fam-140-3p.2", "ISO_50_GENE", -0.40, 95, 1, "", "8mer", "100-107", 1.0)
                add_binding_site(conn, "fam-140-3p.2", "ISO_50_GENE", "", 100, 107, "8mer", -0.40, -0.40, 1.0, ln_kd_unit_z)
                add_prediction(conn, "fam-let-7", "ISO_50_GENE", -0.40, 95, 1, "", "8mer", "104-111", 1.0)
                add_binding_site(conn, "fam-let-7", "ISO_50_GENE", "", 104, 111, "8mer", -0.40, -0.40, 1.0, ln_kd_unit_z)
                conn.commit()

                pid = int(
                    conn.execute(
                        "SELECT profile_id FROM expression_profile WHERE tissue_code = 'liver' AND condition = 'normal'"
                    ).fetchone()["profile_id"]
                )
                mir_w = {"hsa-miR-140-3p.2": 500.0, "hsa-let-7a-5p": 500.0}
                base_tpm = {"ISO_50_GENE": 1_000_000.0}

                for s_val in (0.4999, 0.5000, 0.5001):
                    # 1. Mutually exclusive isoforms: exact occupancy = s * (1/2) -> 0.24995, 0.25000, 0.25005
                    sim_excl = simulate_expression_profile(
                        conn,
                        profile_id=pid,
                        input_type="ngs",
                        mirna_weights=mir_w,
                        max_mirna_molecules=1000,
                        max_mrna_molecules=1000,
                        active_mirna_fraction=0.5,
                        repression_strength=0.8,
                        seed=1,
                        baseline_tpm=base_tpm,
                        utr_isoform_profiles={
                            "ISO_50_GENE": [
                                {"transcriptId": "TX_A", "expressionShare": s_val, "isoformType": "ale", "siteCoordinates": [[100, 107]]},
                                {"transcriptId": "TX_B", "expressionShare": round(1.0 - s_val, 6), "isoformType": "ale", "siteCoordinates": [[104, 111]]},
                            ]
                        },
                        matching_mode="loading_competition_only",
                        site_overlap_mode="competitive",
                    )
                    occ_excl = sim_excl["bound_ago2_by_gene_mirna"]["ISO_50_GENE"]["hsa-miR-140-3p.2"]
                    self.assertAlmostEqual(occ_excl, 0.5 * s_val, places=10)

                    # 2. Complete co-occurrence: exact occupancy = s * (1/3) -> 0.166633, 0.166667, 0.166700
                    sim_co = simulate_expression_profile(
                        conn,
                        profile_id=pid,
                        input_type="ngs",
                        mirna_weights=mir_w,
                        max_mirna_molecules=1000,
                        max_mrna_molecules=1000,
                        active_mirna_fraction=0.5,
                        repression_strength=0.8,
                        seed=1,
                        baseline_tpm=base_tpm,
                        utr_isoform_profiles={
                            "ISO_50_GENE": [
                                {"transcriptId": "TX_AB", "expressionShare": s_val, "isoformType": "ale", "siteCoordinates": [[100, 107], [104, 111]]},
                                {"transcriptId": "TX_0", "expressionShare": round(1.0 - s_val, 6), "isoformType": "ale", "siteCoordinates": []},
                            ]
                        },
                        matching_mode="loading_competition_only",
                        site_overlap_mode="competitive",
                    )
                    occ_co = sim_co["bound_ago2_by_gene_mirna"]["ISO_50_GENE"]["hsa-miR-140-3p.2"]
                    self.assertAlmostEqual(occ_co, s_val / 3.0, places=10)

                    # 3. Partial co-occurrence: exact occupancy = (s - 0.25)*(1/2) + 0.25*(1/3) = s/2 - 1/24 -> 0.208283, 0.208333, 0.208383
                    sim_part = simulate_expression_profile(
                        conn,
                        profile_id=pid,
                        input_type="ngs",
                        mirna_weights=mir_w,
                        max_mirna_molecules=1000,
                        max_mrna_molecules=1000,
                        active_mirna_fraction=0.5,
                        repression_strength=0.8,
                        seed=1,
                        baseline_tpm=base_tpm,
                        utr_isoform_profiles={
                            "ISO_50_GENE": [
                                {"transcriptId": "TX_A", "expressionShare": round(s_val - 0.25, 6), "isoformType": "ale", "siteCoordinates": [[100, 107]]},
                                {"transcriptId": "TX_B", "expressionShare": round(0.75 - s_val, 6), "isoformType": "ale", "siteCoordinates": [[104, 111]]},
                                {"transcriptId": "TX_AB", "expressionShare": 0.25, "isoformType": "ale", "siteCoordinates": [[100, 107], [104, 111]]},
                            ]
                        },
                        matching_mode="loading_competition_only",
                        site_overlap_mode="competitive",
                    )
                    occ_part = sim_part["bound_ago2_by_gene_mirna"]["ISO_50_GENE"]["hsa-miR-140-3p.2"]
                    self.assertAlmostEqual(occ_part, 0.5 * s_val - (1.0 / 24.0), places=10)
            finally:
                conn.close()

    def test_r9_04_wal_three_connection_interleaving_rejects_stale_hash(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r9_wal3c.sqlite"
            results_dir = root / "results"
            self._build_r7_db(db)

            w0 = sqlite3.connect(db)
            w0.execute("PRAGMA journal_mode=WAL").fetchone()
            w0.execute(
                "UPDATE target_binding_site SET predicted_ln_kd = -4.6 WHERE gene_symbol = 'SHARED_TARGET' AND targetscan_family = 'fam-140-3p.2'"
            )
            w0.commit()
            w0.close()

            step1 = run_analysis(
                db,
                {
                    "tissue": "colon",
                    "condition": "cancer",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-140-3p.2,500\nhsa-miR-140-3p.1,500\n",
                },
                results_dir,
            )
            h_step1 = analysis_mod.load_analysis_state(results_dir, step1["jobId"])["dbContentHash"]

            orig_tok = analysis_mod._read_sqlite_wal_snapshot_token
            state_3c = {"calls": 0, "reader_c_val": None}

            def _interleave_at_tok_post(p_str: str):
                if state_3c["calls"] == 1:
                    wb = sqlite3.connect(db)
                    wb.execute(
                        "UPDATE target_binding_site SET predicted_ln_kd = -6.4 WHERE gene_symbol = 'SHARED_TARGET' AND targetscan_family = 'fam-140-3p.2'"
                    )
                    wb.commit()
                    wb.close()
                    rc = sqlite3.connect(db)
                    state_3c["reader_c_val"] = float(
                        rc.execute(
                            "SELECT predicted_ln_kd FROM target_binding_site WHERE gene_symbol = 'SHARED_TARGET' AND targetscan_family = 'fam-140-3p.2'"
                        ).fetchone()[0]
                    )
                    rc.close()
                state_3c["calls"] += 1
                return orig_tok(p_str)

            analysis_mod._DB_CONTENT_HASH_CACHE.clear()
            with mock.patch.object(analysis_mod, "_read_sqlite_wal_snapshot_token", side_effect=_interleave_at_tok_post):
                h_reader_a = compute_reference_db_content_hash(db)

            self.assertAlmostEqual(state_3c["reader_c_val"], -6.4, places=8)
            self.assertEqual(h_reader_a, h_step1)

            # Subsequent connections MUST see the updated -6.4 content hash and reject the stale Step 1 state!
            h_subsequent = compute_reference_db_content_hash(db)
            conn_fresh = sqlite3.connect(db)
            try:
                sql_kd = float(
                    conn_fresh.execute(
                        "SELECT predicted_ln_kd FROM target_binding_site WHERE gene_symbol = 'SHARED_TARGET' AND targetscan_family = 'fam-140-3p.2'"
                    ).fetchone()[0]
                )
                h_sql_recomputed = analysis_mod.compute_reference_db_content_hash_from_conn(conn_fresh)
            finally:
                conn_fresh.close()

            self.assertAlmostEqual(sql_kd, -6.4, places=8)
            self.assertNotEqual(h_subsequent, h_step1)
            self.assertEqual(h_subsequent, h_sql_recomputed)

            with self.assertRaisesRegex(ValueError, "Reference database content mismatch"):
                run_option_mirna_perturbation(
                    db,
                    {"jobId": step1["jobId"], "mirna": "hsa-miR-140-3p.2", "effect": "no_change", "tfCascadeMode": "off"},
                    results_dir,
                )

    def test_r9_05_clip_reads_validation_exact_vs_partial_overlap_and_abc_chain_spd_hessian(self) -> None:
        # (1) 3-site chain A=[100,107], B=[104,111], C=[110,117] with z=(1,1,1): exact 8-state Z=5 & d_theta_A / dz_C = +0.04 > 0
        ln_z, thetas, dth_dz = analysis_mod._eval_interval_dp_lnz_occupancies_and_jacobian([0, 0, 1], [1.0, 1.0, 1.0])
        self.assertAlmostEqual(math.exp(ln_z), 5.0, places=12)
        self.assertAlmostEqual(thetas[0], 0.40, places=12)
        self.assertAlmostEqual(thetas[1], 0.20, places=12)
        self.assertAlmostEqual(thetas[2], 0.40, places=12)
        self.assertAlmostEqual(dth_dz[0][2], +0.04, places=12)
        self.assertAlmostEqual(dth_dz[2][0], +0.04, places=12)

        # Central finite-difference check of log-concentration occupancy-covariance Hessian
        eps = 1e-5
        cov_dp = [[1.0 * dth_dz[i][j] for j in range(3)] for i in range(3)]
        for i_c in range(3):
            u_p = [0.0, 0.0, 0.0]
            u_m = [0.0, 0.0, 0.0]
            u_p[i_c] = eps
            u_m[i_c] = -eps
            _, th_p, _ = analysis_mod._eval_interval_dp_lnz_occupancies_and_jacobian([0, 0, 1], [math.exp(u) for u in u_p])
            _, th_m, _ = analysis_mod._eval_interval_dp_lnz_occupancies_and_jacobian([0, 0, 1], [math.exp(u) for u in u_m])
            for j_c in range(3):
                fd_ij = (th_p[j_c] - th_m[j_c]) / (2.0 * eps)
                self.assertAlmostEqual(cov_dp[j_c][i_c], fd_ij, places=9)

        # Verify pure-Python Cholesky SPD solver matches NumPy Cholesky solver to machine precision
        spd_h = [[1.24, -0.08, 0.04], [-0.08, 1.16, -0.08], [0.04, -0.08, 1.24]]
        rhs_v = [0.3, -0.2, 0.5]
        with mock.patch.object(analysis_mod, "HAS_NUMPY", False):
            sol_py = analysis_mod._solve_spd_linear_system_cholesky(spd_h, rhs_v)
        if getattr(analysis_mod, "np", None) is not None:
            with mock.patch.object(analysis_mod, "HAS_NUMPY", True):
                sol_np = analysis_mod._solve_spd_linear_system_cholesky(spd_h, rhs_v)
            for a_v, b_v in zip(sol_np, sol_py):
                self.assertAlmostEqual(a_v, b_v, places=13)
        else:
            # Verify `spd_h @ sol_py == rhs_v` directly when NumPy is absent
            for r_i in range(3):
                lhs_i = sum(spd_h[r_i][c_j] * sol_py[c_j] for c_j in range(3))
                self.assertAlmostEqual(lhs_i, rhs_v[r_i], places=13)

        # (2) Strict chimeraReads validation & exact-coordinate affinity override vs partial-overlap steric site
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r9_clip.sqlite"
            results_dir = root / "results"
            self._build_r7_db(db)

            base = run_analysis(
                db,
                {
                    "tissue": "colon",
                    "condition": "cancer",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-140-3p.2,400\nhsa-miR-140-3p.1,400\n",
                    "options": {"matchingMode": "continuous_langmuir", "maxMirnaMolecules": 1000, "maxMrnaMolecules": 8000},
                },
                results_dir,
            )
            # Zero, negative, and boolean chimeraReads MUST raise ValueError in both list/TSV and dict inputs
            for bad_payload in (
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirCandidateMode": "db_plus_experimental",
                    "experimentalSites": [{"mirna": "hsa-miR-140-3p.1", "gene": "NOVEL_CLIP_GENE", "utrStart": 120, "utrEnd": 128, "chimeraReads": 0}],
                },
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirCandidateMode": "db_plus_experimental",
                    "experimentalSites": {"hsa-miR-140-3p.1": {"NOVEL_CLIP_GENE": 0}},
                },
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirCandidateMode": "db_plus_experimental",
                    "experimentalSites": {"hsa-miR-140-3p.1": {"NOVEL_CLIP_GENE": -3}},
                },
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirCandidateMode": "db_plus_experimental",
                    "experimentalSites": [{"mirna": "hsa-miR-140-3p.1", "gene": "NOVEL_CLIP_GENE", "utrStart": 120, "utrEnd": 128, "chimeraReads": False}],
                },
            ):
                with self.assertRaises(ValueError):
                    run_option_isomir(db, bad_payload, results_dir)

            # Omitted chimeraReads succeeds with None
            iso_omit = run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_experimental",
                    "experimentalSites": [{"mirna": "hsa-miR-140-3p.1", "gene": "NOVEL_CLIP_GENE", "utrStart": 120, "utrEnd": 128}],
                    "panelGenes": ["NOVEL_CLIP_GENE"],
                },
                results_dir,
            )
            self.assertIsNone(iso_omit["panelGeneComparison"][0]["isomir_a_experimental_chimera_reads"])

            # Exact-coordinate match on DB_CLIP_GENE (DB has fam-140-3p.1 at [80, 88] with lnKd=-4.0 in _build_r7_db)
            iso_db_only = run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirAPercent": 50,
                    "panelGenes": ["DB_CLIP_GENE"],
                },
                results_dir,
            )
            conn_chk = sqlite3.connect(db)
            try:
                st_row = conn_chk.execute(
                    "SELECT utr_start, utr_end FROM target_binding_site WHERE gene_symbol = 'DB_CLIP_GENE' AND targetscan_family = 'fam-140-3p.1' LIMIT 1"
                ).fetchone()
            finally:
                conn_chk.close()
            s_ex, e_ex = int(st_row[0]), int(st_row[1])

            iso_exact_override = run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_experimental",
                    "experimentalSites": [
                        {"mirna": "hsa-miR-140-3p.1", "gene": "DB_CLIP_GENE", "utrStart": s_ex, "utrEnd": e_ex, "lnKd": -6.5, "chimeraReads": 12}
                    ],
                    "panelGenes": ["DB_CLIP_GENE"],
                },
                results_dir,
            )
            iso_partial_overlap = run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_experimental",
                    "experimentalSites": [
                        {"mirna": "hsa-miR-140-3p.1", "gene": "DB_CLIP_GENE", "utrStart": s_ex + 4, "utrEnd": e_ex + 4, "lnKd": -6.5, "chimeraReads": 12}
                    ],
                    "panelGenes": ["DB_CLIP_GENE"],
                },
                results_dir,
            )
            lfc_db = float(iso_db_only["panelGeneComparison"][0]["isomir_a_only_predicted_log2fc"])
            lfc_ex = float(iso_exact_override["panelGeneComparison"][0]["isomir_a_only_predicted_log2fc"])
            lfc_po = float(iso_partial_overlap["panelGeneComparison"][0]["isomir_a_only_predicted_log2fc"])
            # Stronger affinity lnKd=-6.5 on exact coordinate increases repression over DB lnKd, and partial-overlap distinct site also applies its explicit lnKd!
            self.assertLess(lfc_ex, lfc_db - 0.02)
            self.assertIn("calibrated_experimental_kd", iso_exact_override["panelGeneComparison"][0]["isomir_a_affinity_source"])
            self.assertLess(lfc_po, lfc_db - 0.02)
            self.assertNotAlmostEqual(lfc_po, lfc_ex, places=4)

    def test_r9_06_mirbooking_strict_importers_ci_bounds_and_saved_only_gui_stamp(self) -> None:
        from scripts.run_benchmark_evaluation import (
            _mean_se_ci_optional,
            parse_mirbooking_gene_lfc_tsv,
            parse_mirbooking_native_pair,
        )

        # (1) _mean_se_ci_optional: n=1 returns None CI (never zero-width); n=3 uses exact df=2 t_0.975 = 4.30265
        ci_n1 = _mean_se_ci_optional([0.6123], total_runs=1)
        self.assertEqual(ci_n1["n"], 1)
        self.assertIsNone(ci_n1["se"])
        self.assertIsNone(ci_n1["ci95_lo"])
        self.assertIsNone(ci_n1["ci95_hi"])

        ci_n3 = _mean_se_ci_optional([0.40, 0.50, 0.60], total_runs=3)
        self.assertEqual(ci_n3["n"], 3)
        # sample sd = 0.10, se = 0.10 / sqrt(3) = 0.057735, half-width = 4.30265 * 0.057735 = 0.2484 (not 1.96 * 0.0577 = 0.1132!)
        self.assertAlmostEqual(ci_n3["ci95_hi"] - ci_n3["mean"], 0.2484, places=3)

        # (2) Official major-lab/mirbooking MRE TSV passed to gene-LFC parser MUST raise ValueError (never 0 genes / AUC=0.5!)
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            native_single = root / "native_official.tsv"
            native_single.write_text(
                "gene_accession\tgene_name\tmirna_accession\tmirna_name\tscore\tmirna_bound\ttarget_amount\n"
                "NM_001\tTP53\tMIMAT0000076\thsa-miR-21-5p\t125.4\t5.0\t20.0\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "native major-lab/mirbooking"):
                parse_mirbooking_gene_lfc_tsv(native_single, {"TP53", "PTEN"})

            ambig_score = root / "ambig_score.tsv"
            ambig_score.write_text("Gene_Symbol\tscore\nTP53\t-0.4\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "unit ambiguity"):
                parse_mirbooking_gene_lfc_tsv(ambig_score, {"TP53"})

            dup_tsv = root / "dup_gene.tsv"
            dup_tsv.write_text("Gene_Symbol\tpred_log2fc\nTP53\t-0.4\nTP53\t-0.1\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Duplicate gene"):
                parse_mirbooking_gene_lfc_tsv(dup_tsv, {"TP53"})

            valid_ctrl = root / "c.control.tsv"
            valid_pert = root / "c.perturbed.tsv"
            valid_ctrl.write_text(
                "gene_accession\tgene_name\tmirna_accession\tposition\tscore\tmirna_bound\ttarget_amount\n"
                "NM_001\tTP53\tMIMAT0001\t120\t80.0\t2.0\t20.0\n"
                "NM_002\tPTEN\tMIMAT0002\t340\t90.0\t10.0\t20.0\n",
                encoding="utf-8",
            )
            valid_pert.write_text(
                "gene_accession\tgene_name\tmirna_accession\tposition\tscore\tmirna_bound\ttarget_amount\n"
                "NM_001\tTP53\tMIMAT0001\t120\t80.0\t12.0\t20.0\n"
                "NM_002\tPTEN\tMIMAT0002\t340\t90.0\t4.0\t20.0\n",
                encoding="utf-8",
            )
            pred_nb, meta_nb = parse_mirbooking_native_pair(valid_ctrl, valid_pert, {"TP53", "PTEN", "MYC"})
            self.assertLess(pred_nb["TP53"], 0.0)
            self.assertGreater(pred_nb["PTEN"], 0.0)
            self.assertEqual(meta_nb["mappedEvaluationGenes"], 2)

        # (3) GUI renderAnalysisStamp MUST NOT fall back to live form `els.*` controls!
        app_js = (Path(__file__).resolve().parents[1] / "public" / "app.js").read_text(encoding="utf-8")
        stamp_idx = app_js.index("function renderAnalysisStamp(")
        stamp_body = app_js[stamp_idx : app_js.index("function renderResult(", stamp_idx)]
        self.assertNotIn("els.tissueSelect", stamp_body)
        self.assertNotIn("els.conditionSelect", stamp_body)
        self.assertNotIn("els.matchingMode", stamp_body)
        self.assertNotIn("els.maxMirna", stamp_body)
        self.assertNotIn("els.utrIsoformProfilesText", stamp_body)


class Round10V170ScientificRegressionTests(unittest.TestCase):
    """Round-10 peer-review regression suite verifying every v1.7.0 scientific, statistical, numerical, and provenance fix."""

    def _build_r10_db(self, root: Path) -> Path:
        db = root / "r10_ref.sqlite"
        conn = sqlite3.connect(db)
        try:
            apply_schema(conn)
            seed_tissues(conn)
            add_mirna(conn, "hsa-miR-16-5p", "UAGCAGCACGUAAAUAUUGGCG", ["miR-16-5p"])
            add_mirna(conn, "hsa-miR-424-5p", "CAGCAGCAAUUCAUGUUUUGAA", ["miR-424-5p"])
            add_mirna(conn, "hsa-miR-451a", "AAACCGUUACCAUUACUGAGUU", ["miR-451a"])
            add_mirna(conn, "hsa-miR-140-3p.2", "UACCACAGGGUAGAACCACGG", ["miR-140-3p.2"])
            add_mirna(conn, "hsa-miR-140-3p.1", "ACCACAGGGUAGAACCACGGAC", ["miR-140-3p.1"])
            add_mirna(conn, "hsa-miR-125b-5p", "UCCCUGAGACCCUAACUUGUGA", ["miR-125b-5p"])
            add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])

            add_family(conn, "hsa-miR-16-5p", "miR-15-5p/16-5p/195-5p/424-5p/497-5p")
            add_family(conn, "hsa-miR-424-5p", "miR-15-5p/16-5p/195-5p/424-5p/497-5p")
            add_family(conn, "hsa-miR-451a", "miR-451a")
            add_family(conn, "hsa-miR-140-3p.2", "miR-140-3p.2")
            add_family(conn, "hsa-miR-140-3p.1", "miR-140-3p.1")
            add_family(conn, "hsa-miR-125b-5p", "miR-125-5p")
            add_family(conn, "hsa-let-7a-5p", "let-7-5p/98-5p")

            # PSMB8 miR-451a site [229, 236] with exact expm1-recovered AIR (CS = -1.094, WCS = -0.550)
            air_psmb8, air_src_psmb8, air_unc_psmb8 = analysis_mod.compute_site_air_from_targetscan_scores(-1.094, -0.550)
            add_prediction(conn, "miR-451a", "PSMB8", -0.550, 99, 1)
            add_binding_site(
                conn, "miR-451a", "PSMB8", "ENST00000374859.4", 229, 236, "8mer",
                -1.094, -0.550, air_psmb8, -5.060, air_src_psmb8, air_unc_psmb8,
            )
            add_guide_binding_site(
                conn, "hsa-miR-451a", "miR-451a", "PSMB8", "ENST00000374859.4", 229, 236, "8mer",
                -1.094, -0.550, air_psmb8, -5.060, air_src_psmb8, air_unc_psmb8,
            )
            for idx_extra in range(1, 4):
                gn_451 = f"MIR451_T{idx_extra}"
                add_prediction(conn, "miR-451a", gn_451, -0.45, 95, 1)
                add_binding_site(conn, "miR-451a", gn_451, f"ENST_451_{idx_extra}", 100, 107, "8mer", -0.45, -0.45, 1.0, -4.5)
                add_guide_binding_site(conn, "hsa-miR-451a", "miR-451a", gn_451, f"ENST_451_{idx_extra}", 100, 107, "8mer", -0.45, -0.45, 1.0, -4.5)

            # AMMECR1L [1847, 1853]: shared seed family, distinct guide-specific biochemical KD (-3.5608 vs -5.2701)
            fam_15 = "miR-15-5p/16-5p/195-5p/424-5p/497-5p"
            add_prediction(conn, fam_15, "AMMECR1L", -0.42, 96, 1)
            add_binding_site(conn, fam_15, "AMMECR1L", "ENST00000377010.3", 1847, 1853, "7mer-m8", -0.42, -0.42, 1.0, -4.415)
            add_guide_binding_site(
                conn, "hsa-miR-16-5p", fam_15, "AMMECR1L", "ENST00000377010.3", 1847, 1853, "7mer-m8",
                -0.35, -0.35, 1.0, -3.5608,
            )
            add_guide_binding_site(
                conn, "hsa-miR-424-5p", fam_15, "AMMECR1L", "ENST00000377010.3", 1847, 1853, "7mer-m8",
                -0.49, -0.49, 1.0, -5.2701,
            )
            for idx_15 in range(1, 4):
                gn_15 = f"MIR15_T{idx_15}"
                add_prediction(conn, fam_15, gn_15, -0.38, 92, 1)
                add_binding_site(conn, fam_15, gn_15, f"ENST_15_{idx_15}", 150, 157, "8mer", -0.38, -0.38, 1.0, -4.0)
                add_guide_binding_site(conn, "hsa-miR-16-5p", fam_15, gn_15, f"ENST_15_{idx_15}", 150, 157, "8mer", -0.38, -0.38, 1.0, -4.0)
                add_guide_binding_site(conn, "hsa-miR-424-5p", fam_15, gn_15, f"ENST_15_{idx_15}", 150, 157, "8mer", -0.38, -0.38, 1.0, -4.0)

            # miR-125-5p 7 targets + let-7 4 targets + miR-140-3p.2/.1 targets for Reverse & isomiR tests
            for idx_125 in range(1, 8):
                gn_125 = f"MIR125_T{idx_125}"
                add_prediction(conn, "miR-125-5p", gn_125, -0.52, 98, 1)
                add_binding_site(conn, "miR-125-5p", gn_125, f"ENST_125_{idx_125}", 120, 127, "8mer", -0.52, -0.52, 1.0, -4.8)
                add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", gn_125, f"ENST_125_{idx_125}", 120, 127, "8mer", -0.52, -0.52, 1.0, -4.8)

            for idx_l7 in range(1, 5):
                gn_l7 = f"LET7_T{idx_l7}"
                add_prediction(conn, "let-7-5p/98-5p", gn_l7, -0.48, 97, 1)
                add_binding_site(conn, "let-7-5p/98-5p", gn_l7, f"ENST_L7_{idx_l7}", 140, 147, "8mer", -0.48, -0.48, 1.0, -4.6)
                add_guide_binding_site(conn, "hsa-let-7a-5p", "let-7-5p/98-5p", gn_l7, f"ENST_L7_{idx_l7}", 140, 147, "8mer", -0.48, -0.48, 1.0, -4.6)

            # Dual-locus gene for miR-140-3p.2 -> .1 coordinate-level shifted-seed deduplication test:
            # DUAL_140_GENE ALREADY has a conserved .1 site at [500, 507] AND a strong .2 8mer site at [120, 127] (non-overlapping!)
            add_prediction(conn, "miR-140-3p.1", "DUAL_140_GENE", -0.40, 95, 1)
            add_binding_site(conn, "miR-140-3p.1", "DUAL_140_GENE", "ENST_DUAL140.1", 500, 507, "8mer", -0.40, -0.40, 1.0, -4.2)
            add_guide_binding_site(conn, "hsa-miR-140-3p.1", "miR-140-3p.1", "DUAL_140_GENE", "ENST_DUAL140.1", 500, 507, "8mer", -0.40, -0.40, 1.0, -4.2)
            add_prediction(conn, "miR-140-3p.2", "DUAL_140_GENE", -0.46, 97, 1)
            add_binding_site(conn, "miR-140-3p.2", "DUAL_140_GENE", "ENST_DUAL140.1", 120, 127, "8mer", -0.46, -0.46, 1.0, -4.7)
            add_guide_binding_site(conn, "hsa-miR-140-3p.2", "miR-140-3p.2", "DUAL_140_GENE", "ENST_DUAL140.1", 120, 127, "8mer", -0.46, -0.46, 1.0, -4.7)

            expr = {
                "PSMB8": 150.0,
                "AMMECR1L": 140.0,
                "DUAL_140_GENE": 160.0,
                **{f"MIR451_T{i}": 100.0 for i in range(1, 4)},
                **{f"MIR15_T{i}": 100.0 for i in range(1, 4)},
                **{f"MIR125_T{i}": 120.0 for i in range(1, 8)},
                **{f"LET7_T{i}": 110.0 for i in range(1, 5)},
                **{f"BG_GENE_{i:02d}": 200.0 for i in range(1, 35)},
            }
            add_expression_profile(conn, "liver", "normal", "r10 synthetic profile", expr)
            conn.commit()
        finally:
            conn.close()
        return db

    def test_r10_01_four_level_replicate_hierarchy_and_remeasurement_invariance(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r10_db(root)
            res_dir = root / "res"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,600\nhsa-let-7a-5p,400\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_dir,
            )
            genes = [f"MIR125_T{i}" for i in range(1, 8)] + [f"LET7_T{i}" for i in range(1, 5)] + [f"BG_GENE_{i:02d}" for i in range(1, 35)]

            # (A) 1 donor measured across 3 batches (2 biosamples, 6 measurements) => df=0, q=None, 2 descriptive allocations!
            mat_1d = ["Gene_Symbol,D1_C_b1,D1_C_b2,D1_C_b3,D1_T_b1,D1_T_b2,D1_T_b3"]
            for g in genes:
                c_v = 100.0
                t_v = 320.0 if g.startswith("MIR125_T") else 100.0
                mat_1d.append(f"{g},{c_v},{c_v*1.4},{c_v*0.8},{t_v},{t_v*1.4},{t_v*0.8}")
            des_1d = "\n".join(
                [
                    "sample,group,donor,biosample,batch",
                    "D1_C_b1,control,Donor1,D1_ctrl,Batch1",
                    "D1_C_b2,control,Donor1,D1_ctrl,Batch2",
                    "D1_C_b3,control,Donor1,D1_ctrl,Batch3",
                    "D1_T_b1,treatment,Donor1,D1_trt,Batch1",
                    "D1_T_b2,treatment,Donor1,D1_trt,Batch2",
                    "D1_T_b3,treatment,Donor1,D1_trt,Batch3",
                ]
            )
            r_1d = analysis_mod.run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "replicateMatrixText": "\n".join(mat_1d), "replicateDesignText": des_1d},
                res_dir,
            )
            self.assertFalse(r_1d["estimableTreatmentContrast"])
            self.assertEqual(r_1d["designIdentifiability"], "pseudoreplicated_single_paired_unit")
            self.assertEqual(r_1d["permutationDesignSummary"]["totalDistinctExchangeableAllocations"], 2)
            self.assertEqual(r_1d["significantDriversCount"], 0)
            for drv in r_1d["topDrivers"]:
                self.assertIsNone(drv["analytic_q_value"])
                self.assertIsNone(drv["empirical_permutation_q_value"])

            # (B) 3 donors measured across K=1, 2, 5 technical batches => strictly invariant unit count (3), biosample count (6), df (2), & allocation count (2^3 = 8)!
            allocs_by_k = []
            donors_by_k = []
            biosamples_by_k = []
            df_by_k = []
            for k_batches in (1, 2, 5):
                s_cols = []
                d_lines = ["sample,group,donor,biosample,batch"]
                for d_i in (1, 2, 3):
                    for grp, bio_tag in (("control", "ctrl"), ("treatment", "trt")):
                        for b_i in range(1, k_batches + 1):
                            sname = f"D{d_i}_{bio_tag}_B{b_i}"
                            s_cols.append((sname, d_i, grp, b_i))
                            d_lines.append(f"{sname},{grp},Donor{d_i},D{d_i}_{bio_tag},Batch{b_i}")
                m_lines = ["Gene_Symbol," + ",".join(x[0] for x in s_cols)]
                for gi, g in enumerate(genes):
                    vals = []
                    for _sn, d_i, grp, b_i in s_cols:
                        donor_mult = 1.0 + 0.06 * d_i + 0.01 * ((gi + d_i) % 5)
                        batch_mult = 1.0 + 0.25 * (b_i - 1)
                        trt_mult = (2.8 + 0.1 * d_i) if (grp == "treatment" and g.startswith("MIR125_T")) else 1.0
                        vals.append(f"{100.0 * donor_mult * batch_mult * trt_mult:.4f}")
                    m_lines.append(g + "," + ",".join(vals))
                rk = analysis_mod.run_option_reverse_mirage(
                    db,
                    {"jobId": base["jobId"], "replicateMatrixText": "\n".join(m_lines), "replicateDesignText": "\n".join(d_lines)},
                    res_dir,
                )
                self.assertTrue(rk["estimableTreatmentContrast"])
                allocs_by_k.append(rk["permutationDesignSummary"]["totalDistinctExchangeableAllocations"])
                donors_by_k.append(rk["permutationDesignSummary"]["biologicalUnitSummary"]["totalDistinctDonorsOrUnits"])
                biosamples_by_k.append(rk["permutationDesignSummary"]["biologicalUnitSummary"]["independentBiosampleCount"])
                df_by_k.append(rk["permutationDesignSummary"]["residualDegreesOfFreedom"])
            self.assertEqual(allocs_by_k, [8, 8, 8])
            self.assertEqual(donors_by_k, [3, 3, 3])
            self.assertEqual(biosamples_by_k, [6, 6, 6])
            self.assertEqual(df_by_k, [2, 2, 2])

    def test_r10_02_exact_expm1_targetscan_air_and_wcs_roundtrip(self) -> None:
        air_p, src_p, unc_p = analysis_mod.compute_site_air_from_targetscan_scores(-1.094, -0.550)
        # Exact expm1 recovery gives 0.596343 (NOT linear WCS/CS = 0.502742!)
        self.assertAlmostEqual(air_p, 0.596343, places=5)
        self.assertEqual(src_p, "targetscan_expm1_inverted")
        self.assertLess(unc_p, 0.005)
        wcs_rt = analysis_mod.compute_weighted_cs_from_air(-1.094, air_p)
        self.assertAlmostEqual(wcs_rt, -0.550000, places=6)
        unadj_rt = analysis_mod.compute_unadjusted_cs_from_wcs_and_air(-0.550, air_p)
        self.assertAlmostEqual(unadj_rt, -1.094000, places=5)

        # Near-zero CS (-0.002) explicitly records rounding uncertainty from 3-decimal TargetScan truncation
        _air_tiny, _src_tiny, unc_tiny = analysis_mod.compute_site_air_from_targetscan_scores(-0.002, -0.001)
        self.assertGreater(unc_tiny, 0.10)

    def test_r10_03_same_seed_paralog_guide_specific_kd_selectivity_and_unit_capacity(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r10_db(root)
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                pid = int(conn.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])
                btpm = {"AMMECR1L": 100.0, "BG_GENE_01": 999_900.0}
                # Equal calibrated loaded AGO2 (both inputType='ago2_ip' => linear raw weight, no 5'-nt bias confound!)
                sim_16 = analysis_mod.simulate_expression_profile(
                    conn, profile_id=pid, input_type="ago2_ip", mirna_weights={"hsa-miR-16-5p": 1000.0},
                    max_mirna_molecules=12_000, max_mrna_molecules=250_000, active_mirna_fraction=0.5, repression_strength=0.8,
                    baseline_tpm=btpm, matching_mode="continuous_langmuir",
                )
                sim_424 = analysis_mod.simulate_expression_profile(
                    conn, profile_id=pid, input_type="ago2_ip", mirna_weights={"hsa-miR-424-5p": 1000.0},
                    max_mirna_molecules=12_000, max_mrna_molecules=250_000, active_mirna_fraction=0.5, repression_strength=0.8,
                    baseline_tpm=btpm, matching_mode="continuous_langmuir",
                )
                sim_both = analysis_mod.simulate_expression_profile(
                    conn, profile_id=pid, input_type="ago2_ip",
                    mirna_weights={"hsa-miR-16-5p": 500.0, "hsa-miR-424-5p": 500.0},
                    max_mirna_molecules=12_000, max_mrna_molecules=250_000, active_mirna_fraction=0.5, repression_strength=0.8,
                    baseline_tpm=btpm, matching_mode="continuous_langmuir",
                )
            finally:
                conn.close()
            occ_16 = float(sim_16["bound_ago2_by_gene"]["AMMECR1L"])
            occ_424 = float(sim_424["bound_ago2_by_gene"]["AMMECR1L"])
            occ_both = float(sim_both["bound_ago2_by_gene"]["AMMECR1L"])
            self.assertGreater(occ_424, occ_16 + 0.15)
            self.assertLess(float(sim_424["survival_factor"]["AMMECR1L"]), float(sim_16["survival_factor"]["AMMECR1L"]) - 0.10)
            # Single physical interval [1847, 1853] has unit capacity <= 1.0 even when both paralogs co-exist!
            self.assertLess(occ_both, 1.0)
            self.assertGreater(occ_both, occ_16)
            self.assertLess(occ_both, occ_424)

    def test_r10_04_coexisting_isoform_inputs_and_transcript_linear_survival_sum(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r10_db(root)
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                pid = int(conn.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])
                # (A) PSMB8 short (180 nt, excludes [229,236]) vs long (500 nt, includes [229,236]) vs 50:50 mixture
                btpm_p = {"PSMB8": 100.0, "BG_GENE_01": 999_900.0}
                for check_mode, tol_places in (("loading_competition_only", 8), ("continuous_langmuir", 3)):
                    s_short = analysis_mod.simulate_expression_profile(
                        conn, profile_id=pid, input_type="ngs", mirna_weights={"hsa-miR-451a": 1000.0},
                        max_mirna_molecules=12_000, max_mrna_molecules=250_000, active_mirna_fraction=0.5, repression_strength=0.8,
                        baseline_tpm=btpm_p, matching_mode=check_mode,
                        utr_isoform_profiles={"PSMB8": [{"transcriptId": "ENST00000374859.4", "utrLengthNt": 180, "expressionShare": 1.0, "isoformType": "tandem_apa"}]},
                    )["survival_factor"]["PSMB8"]
                    s_long = analysis_mod.simulate_expression_profile(
                        conn, profile_id=pid, input_type="ngs", mirna_weights={"hsa-miR-451a": 1000.0},
                        max_mirna_molecules=12_000, max_mrna_molecules=250_000, active_mirna_fraction=0.5, repression_strength=0.8,
                        baseline_tpm=btpm_p, matching_mode=check_mode,
                        utr_isoform_profiles={"PSMB8": [{"transcriptId": "ENST00000374859.4", "utrLengthNt": 500, "expressionShare": 1.0, "isoformType": "tandem_apa"}]},
                    )["survival_factor"]["PSMB8"]
                    s_mix = analysis_mod.simulate_expression_profile(
                        conn, profile_id=pid, input_type="ngs", mirna_weights={"hsa-miR-451a": 1000.0},
                        max_mirna_molecules=12_000, max_mrna_molecules=250_000, active_mirna_fraction=0.5, repression_strength=0.8,
                        baseline_tpm=btpm_p, matching_mode=check_mode,
                        utr_isoform_profiles={
                            "PSMB8": [
                                {"transcriptId": "ENST00000374859.4", "utrLengthNt": 180, "expressionShare": 0.5, "isoformType": "tandem_apa"},
                                {"transcriptId": "ENST00000374859.4", "utrLengthNt": 500, "expressionShare": 0.5, "isoformType": "tandem_apa"},
                            ]
                        },
                    )["survival_factor"]["PSMB8"]
                    self.assertAlmostEqual(float(s_short), 1.0, places=8)
                    self.assertLess(float(s_long), 0.50)
                    # Exact linear transcript survival sum: S_mix = 0.5 * 1.0 + 0.5 * S_long (NOT geometric mean sqrt(S_long)!)
                    self.assertAlmostEqual(float(s_mix), 0.5 * (1.0 + float(s_long)), places=tol_places)
                    self.assertGreater(float(s_mix) - math.sqrt(float(s_long)), 0.05)

                # (B) Coexisting utrIsoformProfiles + siteIsoformRatios on mutually exclusive sites [100,107] & [104,111]
                ln_kd_z1 = -math.log(4.0 / 3.0)  # gives z = 1.0 when active_mirna_fraction = 0.5, 500:500 calibrated equal
                add_prediction(conn, "miR-125-5p", "COEX_GENE", -0.4, 95, 1)
                add_prediction(conn, "let-7-5p/98-5p", "COEX_GENE", -0.4, 95, 1)
                add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", "COEX_GENE", "", 100, 107, "8mer", -0.4, -0.4, 1.0, ln_kd_z1)
                add_guide_binding_site(conn, "hsa-let-7a-5p", "let-7-5p/98-5p", "COEX_GENE", "", 104, 111, "8mer", -0.4, -0.4, 1.0, ln_kd_z1)
                conn.commit()
                analysis_mod._DB_CONTENT_HASH_CACHE.clear()

                excl_profiles = {
                    "COEX_GENE": [
                        {"transcriptId": "ENST_CX1", "expressionShare": 0.5, "isoformType": "ale", "siteCoordinates": [[100, 107]]},
                        {"transcriptId": "ENST_CX2", "expressionShare": 0.5, "isoformType": "ale", "siteCoordinates": [[104, 111]]},
                    ]
                }
                sim_prof_only = analysis_mod.simulate_expression_profile(
                    conn, profile_id=pid, input_type="ago2_ip",
                    mirna_weights={"hsa-miR-125b-5p": 500.0, "hsa-let-7a-5p": 500.0},
                    max_mirna_molecules=1000, max_mrna_molecules=1000, active_mirna_fraction=0.5, repression_strength=0.8,
                    baseline_tpm={"COEX_GENE": 1_000_000.0}, utr_isoform_profiles=excl_profiles,
                    matching_mode="loading_competition_only",
                )
                sim_with_consistent_and_unrelated = analysis_mod.simulate_expression_profile(
                    conn, profile_id=pid, input_type="ago2_ip",
                    mirna_weights={"hsa-miR-125b-5p": 500.0, "hsa-let-7a-5p": 500.0},
                    max_mirna_molecules=1000, max_mrna_molecules=1000, active_mirna_fraction=0.5, repression_strength=0.8,
                    baseline_tpm={"COEX_GENE": 1_000_000.0}, utr_isoform_profiles=excl_profiles,
                    site_isoform_ratios={"COEX_GENE": {(100, 107): 0.5, (900, 907): 0.5}},
                    matching_mode="loading_competition_only",
                )
                self.assertAlmostEqual(sim_prof_only["bound_ago2_by_gene_mirna"]["COEX_GENE"]["hsa-miR-125b-5p"], 0.25, places=5)
                self.assertAlmostEqual(
                    sim_with_consistent_and_unrelated["bound_ago2_by_gene_mirna"]["COEX_GENE"]["hsa-miR-125b-5p"], 0.25, places=5
                )
                with self.assertRaisesRegex(ValueError, "Contradictory isoform inputs"):
                    analysis_mod.simulate_expression_profile(
                        conn, profile_id=pid, input_type="ago2_ip",
                        mirna_weights={"hsa-miR-125b-5p": 500.0, "hsa-let-7a-5p": 500.0},
                        max_mirna_molecules=1000, max_mrna_molecules=1000, active_mirna_fraction=0.5, repression_strength=0.8,
                        baseline_tpm={"COEX_GENE": 1_000_000.0}, utr_isoform_profiles=excl_profiles,
                        site_isoform_ratios={"COEX_GENE": {(100, 107): 0.10}},
                        matching_mode="loading_competition_only",
                    )

                # Marginals-only (0.5, 0.5) without utrIsoformProfiles reports Fréchet co-occurrence width [0.0, 0.5]
                sim_marg_only = analysis_mod.simulate_expression_profile(
                    conn, profile_id=pid, input_type="ago2_ip",
                    mirna_weights={"hsa-miR-125b-5p": 500.0, "hsa-let-7a-5p": 500.0},
                    max_mirna_molecules=1000, max_mrna_molecules=1000, active_mirna_fraction=0.5, repression_strength=0.8,
                    baseline_tpm={"COEX_GENE": 1_000_000.0},
                    site_isoform_ratios={"COEX_GENE": {(100, 107): 0.5, (104, 111): 0.5}},
                    matching_mode="loading_competition_only",
                )
                self.assertGreaterEqual(sim_marg_only["matching_diagnostics"]["frechetUnidentifiableComponentCount"], 1)
                self.assertAlmostEqual(sim_marg_only["matching_diagnostics"]["maxFrechetCooccurrenceWidth"], 0.5, places=5)
            finally:
                conn.close()

    def test_r10_05_always_computed_bh_perm_q_6435_crossover_dp_and_job_independent_seed(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r10_q.sqlite"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                # 4 expressed miRNAs => 4 gain + 4 loss = 8 directional hypotheses!
                for idx_m in range(1, 5):
                    mname = f"hsa-miR-test{idx_m}-5p"
                    fname = f"fam-test-{idx_m}"
                    add_mirna(conn, mname, f"UAGCAGCACGUAAAUAUUGG{idx_m % 2 and 'A' or 'C'}G", [mname])
                    add_family(conn, mname, fname)
                    for t_i in range(1, 6):
                        gn = f"F{idx_m}_T{t_i}"
                        add_prediction(conn, fname, gn, -0.55, 98, 1)
                        add_binding_site(conn, fname, gn, f"ENST_{gn}", 100, 107, "8mer", -0.55, -0.55, 1.0, -5.0)
                expr = {
                    **{f"F{m_i}_T{t_i}": 100.0 for m_i in range(1, 5) for t_i in range(1, 6)},
                    **{f"BG_{b_i:02d}": 150.0 for b_i in range(1, 41)},
                }
                add_expression_profile(conn, "liver", "normal", "4fam profile", expr)
                conn.commit()
            finally:
                conn.close()

            res_dir = root / "res_q"
            pasted = "miRNA,expression\n" + "\n".join(f"hsa-miR-test{i}-5p,250" for i in range(1, 5)) + "\n"
            base_a = analysis_mod.run_analysis(
                db, {"tissue": "liver", "condition": "normal", "inputType": "ngs", "dataUseAcknowledged": True, "pastedText": pasted}, res_dir
            )
            base_b = analysis_mod.run_analysis(
                db, {"tissue": "liver", "condition": "normal", "inputType": "ngs", "dataUseAcknowledged": True, "pastedText": pasted}, res_dir
            )
            self.assertNotEqual(base_a["jobId"], base_b["jobId"])

            # (A) 4-vs-4 independent units => C(8,4) = 70 allocations; all 4 families strongly repressed in treatment (4 hits at p=1/70 among H=8!)
            # Single-driver bound H/M = 8/70 = 0.114286 > 0.05, YET 4 simultaneous hits give BH q = (1/70)*8/4 = 2/70 = 0.028571 < 0.05!
            ctrl_4 = []
            trt_4 = []
            for r_i in range(4):
                cd = {g: 100.0 * (1.0 + 0.02 * ((r_i + i_g) % 3)) for i_g, g in enumerate(sorted(expr))}
                td = {
                    g: (18.0 if g.startswith(("F1_", "F2_", "F3_", "F4_")) else 100.0) * (1.0 + 0.02 * ((r_i + i_g) % 3))
                    for i_g, g in enumerate(sorted(expr))
                }
                ctrl_4.append(cd)
                trt_4.append(td)
            rev_4v4 = analysis_mod.run_option_reverse_mirage(
                db, {"jobId": base_a["jobId"], "controlReplicates": ctrl_4, "treatmentReplicates": trt_4, "permutationCount": 200}, res_dir
            )
            psum = rev_4v4["permutationDesignSummary"]
            self.assertEqual(psum["totalDistinctExchangeableAllocations"], 70)
            self.assertEqual(psum["directionalHypothesesTested"], 8)
            self.assertFalse(psum["singleDriverFdr005Achievable"])
            self.assertAlmostEqual(psum["minSingleDriverAchievablePermutationQ"], round(8 / 70, 6), places=5)
            # BH empirical_permutation_q_value MUST be computed (2/70 = 0.028571), NOT None!
            top_qs = [d["empirical_permutation_q_value"] for d in rev_4v4["topDrivers"]]
            self.assertTrue(all(q is not None for q in top_qs))
            self.assertAlmostEqual(float(top_qs[0]), round(2 / 70, 6), places=5)

            # (B) 15-donor AB/BA crossover across Period1 & Period2 (8 AB, 7 BA) => exact subset-sum DP gives C(15, 8) = 6,435 (NOT 32,768!)
            c_15 = []
            t_15 = []
            c_units_15 = []
            t_units_15 = []
            c_batches_15 = []
            t_batches_15 = []
            for d_i in range(1, 16):
                d_lbl = f"Donor{d_i:02d}"
                cd = {g: 100.0 * (1.0 + 0.01 * ((d_i + i_g) % 5)) for i_g, g in enumerate(sorted(expr))}
                td = {g: (35.0 if g.startswith("F1_") else 100.0) * (1.0 + 0.01 * ((d_i + i_g) % 5)) for i_g, g in enumerate(sorted(expr))}
                c_15.append(cd)
                t_15.append(td)
                c_units_15.append(d_lbl)
                t_units_15.append(d_lbl)
                if d_i <= 8:
                    # Sequence AB: Period1 = control, Period2 = treatment
                    c_batches_15.append("Period1")
                    t_batches_15.append("Period2")
                else:
                    # Sequence BA: Period2 = control, Period1 = treatment
                    c_batches_15.append("Period2")
                    t_batches_15.append("Period1")

            rev_15a = analysis_mod.run_option_reverse_mirage(
                db,
                {
                    "jobId": base_a["jobId"],
                    "controlReplicates": c_15,
                    "treatmentReplicates": t_15,
                    "replicateUnits": {"control": c_units_15, "treatment": t_units_15},
                    "replicateBatches": {"control": c_batches_15, "treatment": t_batches_15},
                    "permutationCount": 150,
                    "permutationSeed": 20261124,
                },
                res_dir,
            )
            rev_15b = analysis_mod.run_option_reverse_mirage(
                db,
                {
                    "jobId": base_b["jobId"],
                    "controlReplicates": c_15,
                    "treatmentReplicates": t_15,
                    "replicateUnits": {"control": c_units_15, "treatment": t_units_15},
                    "replicateBatches": {"control": c_batches_15, "treatment": t_batches_15},
                    "permutationCount": 150,
                    "permutationSeed": 20261124,
                },
                res_dir,
            )
            self.assertEqual(rev_15a["permutationDesignSummary"]["totalDistinctExchangeableAllocations"], 6435)
            # Identical permutationSeed across two distinct jobIds gives identical permutation p-values!
            self.assertEqual(
                [d["empirical_permutation_p_value"] for d in rev_15a["topDrivers"]],
                [d["empirical_permutation_p_value"] for d in rev_15b["topDrivers"]],
            )

    def test_r10_06_replicate_dict_explicit_zero_vs_unmeasured_missing_and_validation(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r10_db(root)
            res_dir = root / "res_miss"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,600\nhsa-let-7a-5p,400\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_dir,
            )
            all_genes = [f"MIR125_T{i}" for i in range(1, 8)] + [f"LET7_T{i}" for i in range(1, 5)] + [f"BG_GENE_{i:02d}" for i in range(1, 35)]
            rng = random.Random(42)
            ctrl_dicts = []
            trt_dicts_omitted = []
            for _r in range(3):
                cd = {g: 100.0 * (1.0 + rng.uniform(-0.04, 0.04)) for g in all_genes}
                # Pure null treatment EXCEPT all 7 MIR125_T* keys are omitted (missing/unmeasured, NOT measured 0.0!)
                td = {g: 100.0 * (1.0 + rng.uniform(-0.04, 0.04)) for g in all_genes if not g.startswith("MIR125_T")}
                ctrl_dicts.append(cd)
                trt_dicts_omitted.append(td)

            rev_omit = analysis_mod.run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "controlReplicates": ctrl_dicts, "treatmentReplicates": trt_dicts_omitted, "permutationCount": 50},
                res_dir,
            )
            self.assertEqual(rev_omit["unmeasuredInReplicatesExcluded"], 7)
            self.assertEqual(rev_omit["significantDriversCount"], 0)
            self.assertTrue(all(d["seed_family"] != "miR-125-5p" for d in rev_omit["topDrivers"]))

            # Negative or NaN replicate dict values MUST raise ValueError
            bad_ctrl = [dict(ctrl_dicts[0], BG_GENE_01=-1.5), ctrl_dicts[1], ctrl_dicts[2]]
            with self.assertRaisesRegex(ValueError, ">= 0"):
                analysis_mod.run_option_reverse_mirage(
                    db, {"jobId": base["jobId"], "controlReplicates": bad_ctrl, "treatmentReplicates": ctrl_dicts}, res_dir
                )
            nan_ctrl = [dict(ctrl_dicts[0], BG_GENE_01=float("nan")), ctrl_dicts[1], ctrl_dicts[2]]
            with self.assertRaisesRegex(ValueError, "finite"):
                analysis_mod.run_option_reverse_mirage(
                    db, {"jobId": base["jobId"], "controlReplicates": nan_ctrl, "treatmentReplicates": ctrl_dicts}, res_dir
                )

            # sparseZeroFill=True without measuredGeneUniverse MUST raise ValueError
            with self.assertRaisesRegex(ValueError, "measuredGeneUniverse"):
                analysis_mod.run_option_reverse_mirage(
                    db,
                    {
                        "jobId": base["jobId"],
                        "controlReplicates": ctrl_dicts,
                        "treatmentReplicates": trt_dicts_omitted,
                        "sparseZeroFill": True,
                    },
                    res_dir,
                )

    def test_r10_07_long_chain_log_domain_dp_finite_convergence_and_zero_effect_reasons(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "r10_chain.sqlite"
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                apply_schema(conn)
                seed_tissues(conn)
                add_mirna(conn, "hsa-miR-16-5p", "UAGCAGCACGUAAAUAUUGGCG", ["miR-16-5p"])
                add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
                add_family(conn, "hsa-miR-16-5p", "fam-16")
                add_family(conn, "hsa-let-7a-5p", "fam-let7")
                add_prediction(conn, "fam-16", "LONG_CHAIN_GENE", -0.80, 99, 300)
                add_prediction(conn, "fam-let7", "LONG_CHAIN_GENE", -0.80, 99, 300)
                # 600 overlapping sites in a single connected 1D chain: naive partition function Z > 2^600 > 1e180,
                # and at z = 20 naive Z > 10^600 >> float64 max (1.8e308)!
                for i in range(600):
                    fam = "fam-16" if (i % 2 == 0) else "fam-let7"
                    can = "hsa-miR-16-5p" if (i % 2 == 0) else "hsa-let-7a-5p"
                    s_pos = 10 * i + 1
                    e_pos = s_pos + 14  # overlaps i-1 and i+1!
                    add_binding_site(conn, fam, "LONG_CHAIN_GENE", "ENST_CHAIN.1", s_pos, e_pos, "8mer", -0.5, -0.5, 1.0, -5.5)
                    add_guide_binding_site(conn, can, fam, "LONG_CHAIN_GENE", "ENST_CHAIN.1", s_pos, e_pos, "8mer", -0.5, -0.5, 1.0, -5.5)
                add_prediction(conn, "fam-16", "MOD_TARG_GENE", -0.45, 95, 1)
                add_binding_site(conn, "fam-16", "MOD_TARG_GENE", "ENST_MOD.1", 100, 107, "8mer", -0.45, -0.45, 1.0, -4.2)
                add_guide_binding_site(conn, "hsa-miR-16-5p", "fam-16", "MOD_TARG_GENE", "ENST_MOD.1", 100, 107, "8mer", -0.45, -0.45, 1.0, -4.2)
                add_expression_profile(
                    conn, "liver", "normal", "chain profile",
                    {"LONG_CHAIN_GENE": 500.0, "MOD_TARG_GENE": 500.0, "NO_SITE_GENE": 500.0, "ZERO_BASE_GENE": 100.0},
                )
                conn.commit()

                pid = int(conn.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])
                sim_chain = analysis_mod.simulate_expression_profile(
                    conn, profile_id=pid, input_type="ngs",
                    mirna_weights={"hsa-miR-16-5p": 5000.0, "hsa-let-7a-5p": 5000.0},
                    max_mirna_molecules=12_000, max_mrna_molecules=250_000, active_mirna_fraction=0.8, repression_strength=0.8,
                    baseline_tpm={"LONG_CHAIN_GENE": 500_000.0, "NO_SITE_GENE": 500_000.0},
                    matching_mode="continuous_langmuir", site_overlap_mode="competitive",
                )
            finally:
                conn.close()
            diag = sim_chain["matching_diagnostics"]
            self.assertTrue(diag["allOccupanciesAndResidualsFinite"])
            self.assertTrue(diag["massConservationConverged"])
            self.assertLessEqual(float(diag["massConservationMaxError"]), 1e-12)

            # Verify all 4 Forward Perturbation zero_effect_reason values & zeroEffectBreakdown
            res_dir = root / "res_chain"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-16-5p,500\nhsa-let-7a-5p,500\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nLONG_CHAIN_GENE,500\nMOD_TARG_GENE,500\nNO_SITE_GENE,500\nZERO_BASE_GENE,0\n",
                    "options": {"matchingMode": "no_competition"},
                },
                res_dir,
            )
            pert = analysis_mod.run_option_mirna_perturbation(
                db, {"jobId": base["jobId"], "mirna": "hsa-miR-16-5p", "effect": "mimic_25pct", "tfCascadeMode": "off"}, res_dir
            )
            zb = pert["predictionFunnel"]["zeroEffectBreakdown"]
            self.assertGreaterEqual(zb["noConservedOrRegisteredSiteGenes"], 1)
            self.assertGreaterEqual(zb["inputUnmeasuredOrZeroBaselineGenes"], 1)
            self.assertGreaterEqual(zb["computedZeroNetShiftGenes"], 1)
            data_b_csv = res_dir / base["jobId"] / Path(pert["files"]["dataB"]).name
            with data_b_csv.open("r", encoding="utf-8") as fh_b:
                b_rows = {r["Gene_Symbol"]: r for r in csv.DictReader(fh_b)}
            self.assertEqual(b_rows["NO_SITE_GENE"]["zero_effect_reason"], "no_conserved_or_registered_site")
            self.assertEqual(b_rows["ZERO_BASE_GENE"]["zero_effect_reason"], "input_unmeasured_or_zero_baseline")
            self.assertEqual(b_rows["LONG_CHAIN_GENE"]["zero_effect_reason"], "computed_zero_net_shift")
            self.assertEqual(b_rows["MOD_TARG_GENE"]["zero_effect_reason"], "nonzero_predicted_shift")

    def test_r10_08_isomir_coordinate_deduplication_and_official_mirbooking_6col_fixture(self) -> None:
        from scripts.run_benchmark_evaluation import parse_mirbooking_native_pair

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r10_db(root)
            res_dir = root / "res_iso"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-140-3p.2,500\nhsa-miR-140-3p.1,500\nhsa-let-7a-5p,500\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_dir,
            )
            iso_db_only = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_only",
                    "panelGenes": ["DUAL_140_GENE"],
                },
                res_dir,
            )
            iso_seq_shifted = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-140-3p.2",
                    "isomirA": "hsa-miR-140-3p.1",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_sequence_shifted",
                    "panelGenes": ["DUAL_140_GENE"],
                },
                res_dir,
            )
            lfc_1_db = float(iso_db_only["panelGeneComparison"][0]["isomir_a_only_predicted_log2fc"])
            lfc_1_seq = float(iso_seq_shifted["panelGeneComparison"][0]["isomir_a_only_predicted_log2fc"])
            # Coordinate-level deduplication recovers the retained 6mer site at [120, 127] on DUAL_140_GENE
            # even though DUAL_140_GENE already had a conserved .1 site at [500, 507]!
            self.assertLess(lfc_1_seq, lfc_1_db - 0.002)

        # Official major-lab/mirbooking 6-column sample fixture verification
        fixture_dir = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "mirbooking_official_sample"
        self.assertTrue((fixture_dir / "sample.control.tsv").exists())
        self.assertTrue((fixture_dir / "sample.perturbed.tsv").exists())
        pred_lfc, meta = parse_mirbooking_native_pair(
            fixture_dir / "sample.control.tsv",
            fixture_dir / "sample.perturbed.tsv",
            {"SYNTH_GENE_A", "SYNTH_GENE_B", "SYNTH_GENE_C", "SYNTH_GENE_D"},
        )
        self.assertEqual(meta["format"], "official_major_lab_mirbooking_6col_tsv")
        self.assertEqual(meta["mappedEvaluationGenes"], 4)
        self.assertLess(pred_lfc["SYNTH_GENE_A"], 0.0)
        self.assertGreater(pred_lfc["SYNTH_GENE_B"], 0.0)
        self.assertLess(meta["rawNegDeltaOccupancyByGene"]["SYNTH_GENE_A"], 0.0)
        self.assertGreater(meta["rawNegDeltaOccupancyByGene"]["SYNTH_GENE_B"], 0.0)


class Round11V180ScientificRegressionTests(unittest.TestCase):
    """Round-11 expert peer-review regression suite verifying every v1.8.0 scientific, statistical, and mechanistic fix."""

    def _build_r11_db(self, root: Path) -> Path:
        db = root / "r11_scientific.sqlite"
        conn = sqlite3.connect(db)
        try:
            apply_schema(conn)
            seed_tissues(conn)
            add_mirna(conn, "hsa-miR-140-5p", "CAGUGGUUUUACCCUAUGGUAG", ["miR-140-5p"])
            add_mirna(conn, "hsa-miR-140-3p.2", "UACCACAGGGUAGAACCACGG", ["miR-140-3p.2"])
            add_mirna(conn, "hsa-miR-125b-5p", "UCCCUGAGACCCUAACUUGUGA", ["miR-125b-5p"])
            add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
            add_mirna(conn, "hsa-miR-unindexed-5p", "UGGAAUGUAAAGAAGUAUGUAU", ["miR-unindexed-5p"])
            # Canonical + DB-unindexed +1 nt 5' isomiR pair on the same precursor arm:
            # canonical: UAGUAGACCGUAUAGCGUACG (seed g2-g8 = AGUAGAC -> 8mer RC = GUCUACUA)
            # +1 isomiR:  AGUAGACCGUAUAGCGUACGA (seed g2-g8 = GUAGACC -> 8mer RC = GGUCUACU)
            add_mirna(conn, "hsa-miR-synth411-5p.1", "UAGUAGACCGUAUAGCGUACG", ["miR-synth411-5p.1"])
            add_mirna(conn, "hsa-miR-synth411-5p.2", "AGUAGACCGUAUAGCGUACGA", ["miR-synth411-5p.2"])

            add_family(conn, "hsa-miR-140-5p", "miR-140-5p")
            add_family(conn, "hsa-miR-140-3p.2", "miR-140-3p.2")
            add_family(conn, "hsa-miR-125b-5p", "miR-125-5p")
            add_family(conn, "hsa-let-7a-5p", "let-7-5p")
            add_family(conn, "hsa-miR-unindexed-5p", "fam-unindexed-nosite")
            add_family(conn, "hsa-miR-synth411-5p.1", "fam-synth411-1")
            add_family(conn, "hsa-miR-synth411-5p.2", "fam-synth411-2-unindexed")

            # Distant 2-site gene for Counterexample ① & Item ⑤:
            add_prediction(conn, "miR-140-5p", "DUAL_MIR140_DISTANT", -0.55, 97, 1, "ENST_D140.1", "8mer", "120-127", 1.0)
            add_prediction(conn, "miR-140-3p.2", "DUAL_MIR140_DISTANT", -0.55, 97, 1, "ENST_D140.1", "8mer", "620-627", 1.0)
            add_binding_site(conn, "miR-140-5p", "DUAL_MIR140_DISTANT", "ENST_D140.1", 120, 127, "8mer", -0.55, -0.55, 1.0, -4.8)
            add_binding_site(conn, "miR-140-3p.2", "DUAL_MIR140_DISTANT", "ENST_D140.1", 620, 627, "8mer", -0.55, -0.55, 1.0, -4.8)
            add_guide_binding_site(conn, "hsa-miR-140-5p", "miR-140-5p", "DUAL_MIR140_DISTANT", "ENST_D140.1", 120, 127, "8mer", -0.55, -0.55, 1.0, -4.8)
            add_guide_binding_site(conn, "hsa-miR-140-3p.2", "miR-140-3p.2", "DUAL_MIR140_DISTANT", "ENST_D140.1", 620, 627, "8mer", -0.55, -0.55, 1.0, -4.8)

            # Close non-overlapping 4-nt gap gene (`[100, 107]` and `[112, 119]`) and proximate 15-nt gap gene (`[100, 107]` and `[123, 130]`) for Item ⑥:
            add_prediction(conn, "miR-140-5p", "CLOSE_4NT_GENE", -0.52, 96, 1, "ENST_C4.1", "8mer", "100-107", 1.0)
            add_prediction(conn, "miR-140-3p.2", "CLOSE_4NT_GENE", -0.52, 96, 1, "ENST_C4.1", "8mer", "112-119", 1.0)
            add_binding_site(conn, "miR-140-5p", "CLOSE_4NT_GENE", "ENST_C4.1", 100, 107, "8mer", -0.52, -0.52, 1.0, -4.8)
            add_binding_site(conn, "miR-140-3p.2", "CLOSE_4NT_GENE", "ENST_C4.1", 112, 119, "8mer", -0.52, -0.52, 1.0, -4.8)
            add_guide_binding_site(conn, "hsa-miR-140-5p", "miR-140-5p", "CLOSE_4NT_GENE", "ENST_C4.1", 100, 107, "8mer", -0.52, -0.52, 1.0, -4.8)
            add_guide_binding_site(conn, "hsa-miR-140-3p.2", "miR-140-3p.2", "CLOSE_4NT_GENE", "ENST_C4.1", 112, 119, "8mer", -0.52, -0.52, 1.0, -4.8)

            add_prediction(conn, "miR-140-5p", "PROX_15NT_GENE", -0.52, 96, 1, "ENST_P15.1", "8mer", "100-107", 1.0)
            add_prediction(conn, "miR-140-3p.2", "PROX_15NT_GENE", -0.52, 96, 1, "ENST_P15.1", "8mer", "123-130", 1.0)
            add_binding_site(conn, "miR-140-5p", "PROX_15NT_GENE", "ENST_P15.1", 100, 107, "8mer", -0.52, -0.52, 1.0, -4.8)
            add_binding_site(conn, "miR-140-3p.2", "PROX_15NT_GENE", "ENST_P15.1", 123, 130, "8mer", -0.52, -0.52, 1.0, -4.8)
            add_guide_binding_site(conn, "hsa-miR-140-5p", "miR-140-5p", "PROX_15NT_GENE", "ENST_P15.1", 100, 107, "8mer", -0.52, -0.52, 1.0, -4.8)
            add_guide_binding_site(conn, "hsa-miR-140-3p.2", "miR-140-3p.2", "PROX_15NT_GENE", "ENST_P15.1", 123, 130, "8mer", -0.52, -0.52, 1.0, -4.8)

            # 7 targets of miR-125-5p + bystander let-7 target + canonical synth411 target (while synth411.2 is completely unindexed in DB!)
            for idx_t in range(1, 8):
                gn = f"MIR125_T{idx_t:02d}"
                add_prediction(conn, "miR-125-5p", gn, -0.58, 98, 1, f"ENST_{gn}.1", "8mer", "150-157", 1.0)
                add_binding_site(conn, "miR-125-5p", gn, f"ENST_{gn}.1", 150, 157, "8mer", -0.58, -0.58, 1.0, -4.9)
                add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", gn, f"ENST_{gn}.1", 150, 157, "8mer", -0.58, -0.58, 1.0, -4.9)

            for idx_l in range(1, 5):
                gl = f"LET7_BYST_{idx_l:02d}"
                add_prediction(conn, "let-7-5p", gl, -0.52, 96, 1, f"ENST_{gl}.1", "8mer", "200-207", 1.0)
                add_binding_site(conn, "let-7-5p", gl, f"ENST_{gl}.1", 200, 207, "8mer", -0.52, -0.52, 1.0, -4.7)
                add_guide_binding_site(conn, "hsa-let-7a-5p", "let-7-5p", gl, f"ENST_{gl}.1", 200, 207, "8mer", -0.52, -0.52, 1.0, -4.7)

            add_prediction(conn, "fam-synth411-1", "CANON_411_GENE", -0.50, 95, 1, "ENST_C411.1", "8mer", "80-87", 1.0)
            add_binding_site(conn, "fam-synth411-1", "CANON_411_GENE", "ENST_C411.1", 80, 87, "8mer", -0.50, -0.50, 1.0, -4.6)
            add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "fam-synth411-1", "CANON_411_GENE", "ENST_C411.1", 80, 87, "8mer", -0.50, -0.50, 1.0, -4.6)

            expr = {
                "DUAL_MIR140_DISTANT": 120.0,
                "CLOSE_4NT_GENE": 100.0,
                "PROX_15NT_GENE": 100.0,
                "CANON_411_GENE": 100.0,
                "DENOVO_ISOMIR_UTR_GENE": 110.0,
                **{f"MIR125_T{i:02d}": 100.0 for i in range(1, 8)},
                **{f"LET7_BYST_{i:02d}": 110.0 for i in range(1, 5)},
                **{f"BG_R11_{i:03d}": 90.0 + (i % 20) * 4.0 for i in range(1, 111)},
            }
            add_expression_profile(conn, "liver", "normal", "R11 profile", expr)
            conn.commit()
        finally:
            conn.close()
        return db

    def test_r11_01_counterfactual_survival_attribution_zero_other_under_no_competition_and_physical_deltas(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r11_db(root)
            res_dir = root / "res_01"
            for surv_formula in ("additive_log_efficacy", "multiplicative_destabilization"):
                base = analysis_mod.run_analysis(
                    db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-140-5p,200\nhsa-miR-140-3p.2,800\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n",
                        "options": {"matchingMode": "no_competition", "continuousSurvivalFormula": surv_formula},
                    },
                    res_dir,
                )
                pert = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {"jobId": base["jobId"], "mirna": "hsa-miR-140-5p", "effect": "up_10x", "tfCascadeMode": "off"},
                    res_dir,
                )
                data_b_csv = res_dir / base["jobId"] / Path(pert["files"]["dataB"]).name
                with data_b_csv.open("r", encoding="utf-8") as fh:
                    rows_by_g = {r["Gene_Symbol"]: r for r in csv.DictReader(fh)}
                r_dual = rows_by_g["DUAL_MIR140_DISTANT"]
                # Unperturbed guide occupancy delta MUST be exact zero under `no_competition`!
                self.assertEqual(float(r_dual["delta_bound_ago2_other"]), 0.0)
                self.assertEqual(float(r_dual["delta_bound_ago2_sibling"]), 0.0)
                self.assertGreater(float(r_dual["delta_bound_ago2_perturbed"]), 0.05)
                # Potential-outcomes counterfactual `other_mirnas_log2fc` MUST be exact 0.0 (whereas legacy proportional split was > 0)!
                self.assertEqual(float(r_dual["other_mirnas_log2fc"]), 0.0)
                self.assertEqual(float(r_dual["sibling_family_log2fc"]), 0.0)
                self.assertGreater(float(r_dual["proportional_allocation_other_log2fc"]), 0.01)
                self.assertEqual(r_dual["mechanism_class"], "direct_ago2_repression")
                # Exact 4-part primary log2FC identity: perturbed + sibling + other + nonlinear == primary_ago2_log2fc
                decomp_sum = (
                    float(r_dual["perturbed_mirna_log2fc"])
                    + float(r_dual["sibling_family_log2fc"])
                    + float(r_dual["other_mirnas_log2fc"])
                    + float(r_dual["nonlinear_interaction_log2fc"])
                )
                self.assertAlmostEqual(decomp_sum, float(r_dual["primary_ago2_log2fc"]), places=8)
                if surv_formula == "multiplicative_destabilization":
                    # On a single homogeneous transcript where guide 2's occupancy is unchanged, (1 - d2) cancels identically in log2(S_B / S_A)!
                    self.assertEqual(float(r_dual["nonlinear_interaction_log2fc"]), 0.0)
                # Verify perGuidePhysicalDeltas & channelPhysicalDeltas are populated and physically consistent
                self.assertIn("perGuidePhysicalDeltas", pert)
                self.assertIn("channelPhysicalDeltas", pert)
                self.assertEqual(
                    float(pert["channelPhysicalDeltas"]["other_endogenous_mirnas"]["deltaBoundAgo2PerMrna"]),
                    0.0,
                )

            # When BOTH guides shift simultaneously on an isoform-mixed gene (`continuous_langmuir` + 50%/50% tandem APA),
            # `other_mirnas_log2fc > 0` AND `nonlinear_interaction_log2fc != 0`, while the 4-term sum equals `primary_ago2_log2fc`!
            base_cl_mix = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-140-5p,200\nhsa-miR-140-3p.2,800\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n",
                    "utrIsoformProfiles": {
                        "DUAL_MIR140_DISTANT": [
                            {"transcriptId": "ENST_D140.1", "utrLengthNt": 50, "expressionShare": 0.5, "isoformType": "tandem_apa"},
                            {"transcriptId": "ENST_D140.1", "utrLengthNt": 800, "expressionShare": 0.5, "isoformType": "tandem_apa"},
                        ]
                    },
                    "options": {"matchingMode": "continuous_langmuir", "continuousSurvivalFormula": "multiplicative_destabilization"},
                },
                res_dir,
            )
            pert_cl_mix = analysis_mod.run_option_mirna_perturbation(
                db,
                {"jobId": base_cl_mix["jobId"], "mirna": "hsa-miR-140-5p", "effect": "mimic_35pct", "tfCascadeMode": "off"},
                res_dir,
            )
            with (res_dir / base_cl_mix["jobId"] / Path(pert_cl_mix["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                r_mix = next(r for r in csv.DictReader(fh) if r["Gene_Symbol"] == "DUAL_MIR140_DISTANT")
            self.assertGreater(float(r_mix["other_mirnas_log2fc"]), 0.0)
            self.assertNotEqual(float(r_mix["nonlinear_interaction_log2fc"]), 0.0)
            self.assertAlmostEqual(
                float(r_mix["perturbed_mirna_log2fc"])
                + float(r_mix["sibling_family_log2fc"])
                + float(r_mix["other_mirnas_log2fc"])
                + float(r_mix["nonlinear_interaction_log2fc"]),
                float(r_mix["primary_ago2_log2fc"]),
                places=5,
            )

    def test_r11_02_reverse_mirage_scale_aware_se_propagation_single_table_separation_and_limma_camera(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r11_db(root)
            res_dir = root / "res_02"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,600\nhsa-let-7a-5p,400\nhsa-miR-140-5p,200\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_dir,
            )
            st = analysis_mod.load_analysis_state(res_dir, base["jobId"])
            all_genes = sorted(st["baselineTpm"].keys())
            rng = random.Random(20261124)
            lfc_map = {
                g: (-0.60 if g.startswith("MIR125_T") else rng.gauss(0.0, 0.025))
                for g in all_genes
            }

            # (A) Single-table without SE or replicates: within-profile enrichment #1, population q = None!
            rev_single = analysis_mod.run_option_reverse_mirage(
                db, {"jobId": base["jobId"], "customObservedLfc": lfc_map}, res_dir
            )
            self.assertFalse(rev_single["estimableTreatmentContrast"])
            self.assertEqual(rev_single["populationInferenceStatus"], "unestimable_without_replicates_or_se")
            self.assertEqual(rev_single["significantDriversCount"], 0)
            self.assertGreaterEqual(rev_single["profileEnrichmentNotableCount"], 1)
            self.assertIsNone(rev_single["topDrivers"][0]["analytic_q_value"])
            self.assertFalse(rev_single["topDrivers"][0]["is_significant"])
            self.assertTrue(rev_single["topDrivers"][0]["within_profile_enrichment_notable"])
            self.assertEqual(rev_single["topDrivers"][0]["enrichment_rank"], 1)

            # (B) Uniformly scaling lfcSE: 0.06 -> 0.6 -> 6.0 -> 60.0 MUST attenuate population Z & q while keeping enrichment_rank == 1!
            sig_counts: list[int] = []
            pop_qs: list[float] = []
            pop_zs: list[float] = []
            for se_v in (0.06, 0.6, 6.0, 60.0):
                eff_txt = "Gene_Symbol,log2FC,lfcSE\n" + "\n".join(f"{g},{lfc_map[g]:.6f},{se_v}" for g in all_genes)
                rev_se = analysis_mod.run_option_reverse_mirage(
                    db, {"jobId": base["jobId"], "observedEffectText": eff_txt}, res_dir
                )
                top = rev_se["topDrivers"][0]
                self.assertEqual(top["seed_family"], "miR-125-5p")
                self.assertEqual(top["enrichment_rank"], 1)
                self.assertTrue(top["within_profile_enrichment_notable"])
                sig_counts.append(int(rev_se["significantDriversCount"]))
                pop_qs.append(float(top["analytic_q_value"]))
                pop_zs.append(float(top["population_z_score"]))
                self.assertIn("0.00", rev_se["assumedCorrelationSensitivity"])
                self.assertIn("0.01", rev_se["assumedCorrelationSensitivity"])
                self.assertIn("0.05", rev_se["assumedCorrelationSensitivity"])
            self.assertEqual(sig_counts, [1, 0, 0, 0])
            self.assertLess(pop_qs[0], 0.01)
            self.assertGreater(pop_qs[1], 0.05)
            self.assertGreater(pop_qs[2], 0.45)
            self.assertGreater(pop_qs[3], 0.45)
            self.assertGreater(pop_zs[0], pop_zs[1])
            self.assertGreater(pop_zs[1], pop_zs[2])
            self.assertGreater(pop_zs[2], pop_zs[3])

            # (C) Multi-replicate matrix: compare directly against Wu & Smyth (2012) limma::camera moderated-t
            ctrl_reps = []
            trt_reps = []
            for r_k in range(4):
                cd = {g: 100.0 * (1.0 + 0.03 * ((r_k + i_g) % 3 - 1)) for i_g, g in enumerate(all_genes)}
                td = {
                    g: cd[g] * (0.45 if g.startswith("MIR125_T") else 1.0)
                    for g in all_genes
                }
                ctrl_reps.append(cd)
                trt_reps.append(td)
            rev_cam = analysis_mod.run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "controlReplicates": ctrl_reps, "treatmentReplicates": trt_reps, "permutationCount": 50},
                res_dir,
            )
            cam_cmp = rev_cam["cameraReferenceComparison"]
            self.assertIsNotNone(cam_cmp)
            self.assertTrue(cam_cmp["applicable"])
            self.assertEqual(cam_cmp["top1FamilyMirage"], "miR-125-5p")
            self.assertEqual(cam_cmp["top1FamilyLimmaCamera"], "miR-125-5p")
            self.assertTrue(cam_cmp["top1Agreement"])
            self.assertIsNotNone(rev_cam["topDrivers"][0]["limma_camera_q_value"])

    def test_r11_03_donor_population_estimand_invariance_to_unbalanced_biosamples_and_lodo_sign_flip(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r11_db(root)
            res_dir = root / "res_03"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,600\nhsa-let-7a-5p,400\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_dir,
            )
            all_genes = sorted(analysis_mod.load_analysis_state(res_dir, base["jobId"])["baselineTpm"].keys())

            def _build_3donor_data(donor_a_n: int) -> tuple[list[dict[str, float]], list[dict[str, float]], list[str], list[str]]:
                c_l: list[dict[str, float]] = []
                t_l: list[dict[str, float]] = []
                u_c: list[str] = []
                u_t: list[str] = []
                for d_id, n_b, mult in (("DonorA", donor_a_n, 4.0), ("DonorB", 1, 0.25), ("DonorC", 1, 0.25)):
                    for b_i in range(n_b):
                        jit = 1.0 + 0.01 * (b_i - 0.5)
                        cd = {g: 100.0 * jit for g in all_genes}
                        td = {g: 100.0 * jit * (mult if g.startswith("MIR125_T") else 1.0) for g in all_genes}
                        c_l.append(cd)
                        t_l.append(td)
                        u_c.append(d_id)
                        u_t.append(d_id)
                return c_l, t_l, u_c, u_t

            c1, t1, uc1, ut1 = _build_3donor_data(1)
            c3, t3, uc3, ut3 = _build_3donor_data(3)

            # Balanced 1+1 per donor => mean log2FC = (+2 - 2 - 2)/3 = -0.6667 (upregulated_driver, df=2, 8 allocs)
            rev_bal = analysis_mod.run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "controlReplicates": c1, "treatmentReplicates": t1, "replicateUnits": {"control": uc1, "treatment": ut1}},
                res_dir,
            )
            # Unbalanced DonorA 3+3, DonorB 1+1, DonorC 1+1 under default `donor_population_mean`:
            # MUST remain -0.6667 (upregulated_driver, df=2, 8 allocs), NOT flip to +0.4000!
            rev_unb_donor = analysis_mod.run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "controlReplicates": c3, "treatmentReplicates": t3, "replicateUnits": {"control": uc3, "treatment": ut3}},
                res_dir,
            )
            # Explicit `treated_biosample_mean` weights biosamples (3*(+2) + 1*(-2) + 1*(-2))/5 = +0.4000 (df=6) and flags LODO sign flip!
            rev_unb_bio = analysis_mod.run_option_reverse_mirage(
                db,
                {
                    "jobId": base["jobId"],
                    "controlReplicates": c3,
                    "treatmentReplicates": t3,
                    "replicateUnits": {"control": uc3, "treatment": ut3},
                    "estimandMode": "treated_biosample_mean",
                },
                res_dir,
            )
            r_b = next(d for d in rev_bal["topDrivers"] if d["seed_family"] == "miR-125-5p")
            r_ud = next(d for d in rev_unb_donor["topDrivers"] if d["seed_family"] == "miR-125-5p")
            r_ub = next(d for d in rev_unb_bio["topDrivers"] if d["seed_family"] == "miR-125-5p")

            self.assertEqual(rev_unb_donor["estimandMode"], "donor_population_mean")
            self.assertEqual(rev_unb_donor["residualDegreesOfFreedom"], 2)
            self.assertEqual(rev_unb_donor["permutationDesignSummary"]["totalDistinctExchangeableAllocations"], 8)
            self.assertAlmostEqual(float(r_b["mean_target_shift_log2fc"]), -0.6667, places=2)
            self.assertAlmostEqual(float(r_ud["mean_target_shift_log2fc"]), float(r_b["mean_target_shift_log2fc"]), places=3)
            self.assertEqual(r_ud["inferred_direction"], "upregulated_driver")
            self.assertIn("DonorA:+", r_ud["per_donor_target_shifts"])

            self.assertEqual(rev_unb_bio["estimandMode"], "treated_biosample_mean")
            self.assertEqual(rev_unb_bio["residualDegreesOfFreedom"], 6)
            self.assertAlmostEqual(float(r_ub["mean_target_shift_log2fc"]), +0.4000, places=2)
            self.assertEqual(r_ub["inferred_direction"], "downregulated_driver")
            self.assertTrue(r_ub["leave_one_donor_out_sign_flip"])
            self.assertIn("DonorA", r_ub["influential_sign_flip_donors"])

            # Also verify DerSimonian-Laird random_effects_dl across D = 5 heterogeneous donors (with multi-biosample Donor 1)
            c5 = []
            t5 = []
            u5 = []
            bs_c5 = []
            bs_t5 = []
            for d_idx, (n_bio, lfc_d) in enumerate(((3, -0.2), (1, -1.2), (1, -1.0), (1, -0.9), (1, -0.7)), start=1):
                for b_k in range(n_bio):
                    u5.append(f"D{d_idx}")
                    bs_c5.append(f"D{d_idx}_C{b_k}")
                    bs_t5.append(f"D{d_idx}_T{b_k}")
                    jit5 = 1.0 + 0.015 * (b_k - 1)
                    c5.append({g: 100.0 * jit5 for g in all_genes})
                    t5.append({g: 100.0 * jit5 * (2.0 ** lfc_d if g.startswith("MIR125_T") else 1.0) for g in all_genes})
            rev_dl = analysis_mod.run_option_reverse_mirage(
                db,
                {
                    "jobId": base["jobId"],
                    "controlReplicates": c5,
                    "treatmentReplicates": t5,
                    "replicateUnits": {"control": u5, "treatment": u5},
                    "replicateBiosamples": {"control": bs_c5, "treatment": bs_t5},
                    "estimandMode": "donor_population_mean",
                    "donorAggregationMethod": "random_effects_dl",
                },
                res_dir,
            )
            self.assertEqual(rev_dl["donorAggregationMethod"], "random_effects_dl")
            r_dl = next(d for d in rev_dl["topDrivers"] if d["seed_family"] == "miR-125-5p")
            self.assertIsNotNone(r_dl["random_effects_mean_target_log2fc"])

    def test_r11_04_three_stage_perturbation_symmetry_steric_lna_vs_degradation_and_dose_stability(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r11_db(root)
            res_dir = root / "res_04"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,600\nhsa-let-7a-5p,400\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_dir,
            )
            st = analysis_mod.load_analysis_state(res_dir, base["jobId"])
            w0 = float(st["mirnaWeights"]["hsa-miR-125b-5p"])

            conn = sqlite3.connect(db)
            try:
                p_up = analysis_mod.resolve_perturbation_plan_and_weights(
                    conn,
                    raw_mirna="hsa-miR-125b-5p",
                    preset=analysis_mod.PERTURBATION_PRESETS["up_10x"],
                    perturb_family=False,
                    raw_locus_id=None,
                    parsed_locus_share=None,
                    base_weights=st["mirnaWeights"],
                    raw_base_weights=st["rawMirnaWeights"],
                    ago2_loading_mode="calibrated",
                )
                p_dn = analysis_mod.resolve_perturbation_plan_and_weights(
                    conn,
                    raw_mirna="hsa-miR-125b-5p",
                    preset=analysis_mod.PERTURBATION_PRESETS["down_0_1x"],
                    perturb_family=False,
                    raw_locus_id=None,
                    parsed_locus_share=None,
                    base_weights=st["mirnaWeights"],
                    raw_base_weights=st["rawMirnaWeights"],
                    ago2_loading_mode="calibrated",
                )
            finally:
                conn.close()
            mult_up = float(p_up["variant_weights"]["hsa-miR-125b-5p"]) / w0
            mult_dn = float(p_dn["variant_weights"]["hsa-miR-125b-5p"]) / w0
            # Exact symmetric Stage-1 power law: 10^0.72 = 5.248075, 0.1^0.72 = 0.190546, product == 1.0!
            self.assertAlmostEqual(mult_up, 10.0 ** 0.72, places=6)
            self.assertAlmostEqual(mult_dn, 0.1 ** 0.72, places=6)
            self.assertAlmostEqual(mult_up * mult_dn, 1.0, places=9)

            # Stage-3 steric blocking (`lna_antagomir`) vs Stage-2 guide degradation (`antagomir_degradation`):
            lna_res = analysis_mod.run_option_mirna_perturbation(
                db, {"jobId": base["jobId"], "mirna": "hsa-miR-125b-5p", "effect": "lna_antagomir", "tfCascadeMode": "off"}, res_dir
            )
            deg_res = analysis_mod.run_option_mirna_perturbation(
                db, {"jobId": base["jobId"], "mirna": "hsa-miR-125b-5p", "effect": "antagomir_degradation", "tfCascadeMode": "off"}, res_dir
            )
            self.assertEqual(lna_res["perturbationStage"], "target_accessible_guide")
            self.assertEqual(deg_res["perturbationStage"], "ago2_loaded_guide")
            # Under Stage-3 steric blocking, endogenous let-7a-5p loaded AGO2 is strictly invariant (delta == 0.0),
            # whereas Stage-2 degradation releases cellular AGO2 to let-7a-5p (delta > 0.0 -> bystander repression < 0)!
            self.assertEqual(
                float(lna_res["channelPhysicalDeltas"]["other_endogenous_mirnas"]["deltaLoadedAgo2PerMrna"]),
                0.0,
            )
            self.assertGreater(
                float(deg_res["channelPhysicalDeltas"]["other_endogenous_mirnas"]["deltaLoadedAgo2PerMrna"]),
                0.003,
            )
            lna_csv = res_dir / base["jobId"] / Path(lna_res["files"]["dataB"]).name
            deg_csv = res_dir / base["jobId"] / Path(deg_res["files"]["dataB"]).name
            with lna_csv.open("r", encoding="utf-8") as fh:
                lna_byst = float(next(r["log2_fold_change"] for r in csv.DictReader(fh) if r["Gene_Symbol"] == "LET7_BYST_01"))
            with deg_csv.open("r", encoding="utf-8") as fh:
                deg_byst = float(next(r["log2_fold_change"] for r in csv.DictReader(fh) if r["Gene_Symbol"] == "LET7_BYST_01"))
            self.assertEqual(lna_byst, 0.0)
            self.assertLess(deg_byst, -0.01)

            # Verify [5%, 50%] exogenous mimic doseRangeStability
            mim_res = analysis_mod.run_option_mirna_perturbation(
                db, {"jobId": base["jobId"], "mirna": "hsa-miR-125b-5p", "effect": "mimic_25pct", "tfCascadeMode": "off"}, res_dir
            )
            ds = mim_res["doseRangeStability"]
            self.assertTrue(ds["applicable"])
            self.assertEqual(ds["evaluatedPoolShareRange"], [0.05, 0.5])
            self.assertEqual(ds["signConsistentDirectPct"], 100.0)

    def test_r11_05_whole_gene_distant_multisite_isoform_frechet_bounds(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r11_db(root)
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                pid = int(conn.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])
                # Co-occurring (50% short without either site, 50% long with both distant sites [120,127] & [620,627])
                sim_cooc = analysis_mod.simulate_expression_profile(
                    conn, profile_id=pid, input_type="ago2_ip",
                    mirna_weights={"hsa-miR-140-5p": 500.0, "hsa-miR-140-3p.2": 500.0},
                    max_mirna_molecules=1000, max_mrna_molecules=1000, active_mirna_fraction=1.0, repression_strength=0.8,
                    baseline_tpm={"DUAL_MIR140_DISTANT": 100_000.0, "BG_R11_001": 900_000.0},
                    utr_isoform_profiles={
                        "DUAL_MIR140_DISTANT": [
                            {"transcriptId": "ENST_D140.1", "utrLengthNt": 50, "expressionShare": 0.5, "isoformType": "tandem_apa"},
                            {"transcriptId": "ENST_D140.1", "utrLengthNt": 800, "expressionShare": 0.5, "isoformType": "tandem_apa"},
                        ]
                    },
                    matching_mode="no_competition",
                    continuous_survival_formula="multiplicative_destabilization",
                )
                # Mutually exclusive ALE isoforms (50% site 1 only, 50% site 2 only) -> identical mean occupancies, lower survival!
                sim_excl = analysis_mod.simulate_expression_profile(
                    conn, profile_id=pid, input_type="ago2_ip",
                    mirna_weights={"hsa-miR-140-5p": 500.0, "hsa-miR-140-3p.2": 500.0},
                    max_mirna_molecules=1000, max_mrna_molecules=1000, active_mirna_fraction=1.0, repression_strength=0.8,
                    baseline_tpm={"DUAL_MIR140_DISTANT": 100_000.0, "BG_R11_001": 900_000.0},
                    utr_isoform_profiles={
                        "DUAL_MIR140_DISTANT": [
                            {"transcriptId": "ENST_A", "expressionShare": 0.5, "isoformType": "ale", "siteCoordinates": [[120, 127]]},
                            {"transcriptId": "ENST_B", "expressionShare": 0.5, "isoformType": "ale", "siteCoordinates": [[620, 627]]},
                        ]
                    },
                    matching_mode="no_competition",
                    continuous_survival_formula="multiplicative_destabilization",
                )
                # Marginal retention ratios ONLY (`0.5` each, co-occurrence unknown): MUST flag frechetUnidentifiableComponentCount >= 1
                # and return exact [surv_excl, surv_cooc] bounds!
                sim_marg = analysis_mod.simulate_expression_profile(
                    conn, profile_id=pid, input_type="ago2_ip",
                    mirna_weights={"hsa-miR-140-5p": 500.0, "hsa-miR-140-3p.2": 500.0},
                    max_mirna_molecules=1000, max_mrna_molecules=1000, active_mirna_fraction=1.0, repression_strength=0.8,
                    baseline_tpm={"DUAL_MIR140_DISTANT": 100_000.0, "BG_R11_001": 900_000.0},
                    site_isoform_ratios={"DUAL_MIR140_DISTANT": {(120, 127): 0.5, (620, 627): 0.5}},
                    matching_mode="no_competition",
                    continuous_survival_formula="multiplicative_destabilization",
                )
            finally:
                conn.close()

            s_cooc = float(sim_cooc["survival_factor"]["DUAL_MIR140_DISTANT"])
            s_excl = float(sim_excl["survival_factor"]["DUAL_MIR140_DISTANT"])
            self.assertGreater(s_cooc, s_excl + 0.03)
            self.assertGreaterEqual(sim_marg["matching_diagnostics"]["frechetUnidentifiableComponentCount"], 1)
            self.assertAlmostEqual(sim_marg["matching_diagnostics"]["maxFrechetCooccurrenceWidth"], 0.5, places=5)
            bounds = sim_marg["survival_bounds_by_gene"]["DUAL_MIR140_DISTANT"]
            self.assertAlmostEqual(float(bounds[0]), s_excl, places=5)
            self.assertAlmostEqual(float(bounds[1]), s_cooc, places=5)

    def test_r11_06_survival_formula_reconciliation_and_close_site_distance_regimes(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r11_db(root)
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                pid = int(conn.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])
                common_kw = dict(
                    profile_id=pid,
                    input_type="ago2_ip",
                    mirna_weights={"hsa-miR-140-5p": 500.0, "hsa-miR-140-3p.2": 500.0},
                    max_mirna_molecules=1000,
                    max_mrna_molecules=1000,
                    active_mirna_fraction=1.0,
                    repression_strength=0.8,
                    baseline_tpm={"CLOSE_4NT_GENE": 300_000.0, "PROX_15NT_GENE": 300_000.0, "BG_R11_001": 400_000.0},
                    matching_mode="no_competition",
                )
                sim_none = analysis_mod.simulate_expression_profile(conn, close_site_interaction_mode="none", **common_kw)
                sim_fp8 = analysis_mod.simulate_expression_profile(conn, close_site_interaction_mode="ago2_footprint_steric", **common_kw)
                sim_coop = analysis_mod.simulate_expression_profile(conn, close_site_interaction_mode="proximate_cooperative", **common_kw)
                sim_mult = analysis_mod.simulate_expression_profile(
                    conn, close_site_interaction_mode="none", continuous_survival_formula="multiplicative_destabilization", **common_kw
                )
            finally:
                conn.close()
            # 4-nt gap (`CLOSE_4NT_GENE`): AGO2 footprint steric exclusion reduces total bound AGO2 vs independent seed overlap
            self.assertLess(
                float(sim_fp8["bound_ago2_by_gene"]["CLOSE_4NT_GENE"]),
                float(sim_none["bound_ago2_by_gene"]["CLOSE_4NT_GENE"]) - 0.05,
            )
            # 15-nt gap (`PROX_15NT_GENE`): proximate cooperativity lowers mRNA survival vs independent `none`
            self.assertLess(
                float(sim_coop["survival_factor"]["PROX_15NT_GENE"]),
                float(sim_none["survival_factor"]["PROX_15NT_GENE"]) - 0.02,
            )
            # Multiplicative destabilization vs additive log efficacy produce distinct multi-site survival values
            self.assertNotAlmostEqual(
                float(sim_mult["survival_factor"]["PROX_15NT_GENE"]),
                float(sim_none["survival_factor"]["PROX_15NT_GENE"]),
                places=3,
            )

    def test_r11_07_ago2_pool_coverage_background_sink_and_true_utr_sequence_scanner_for_unindexed_isomir(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r11_db(root)
            res_dir = root / "res_07"
            # Include high-expression unindexed miRNA (`hsa-miR-unindexed-5p`) + `<200 CPM` low-expression species (`hsa-miR-140-5p`)
            base_sink0 = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": (
                        "miRNA,expression\n"
                        "hsa-miR-125b-5p,450000\n"
                        "hsa-let-7a-5p,270000\n"
                        "hsa-miR-unindexed-5p,199900\n"
                        "hsa-miR-synth411-5p.1,80000\n"
                        "hsa-miR-140-5p,100\n"
                    ),
                    "options": {"matchingMode": "continuous_langmuir", "unindexedGuideBackgroundSinkCapacity": 0.0},
                },
                res_dir,
            )
            cov = base_sink0["summary"]["ago2PoolCoverageSummary"]
            self.assertIsNotNone(cov)
            self.assertGreater(float(cov["unindexedNoSiteSharePct"]), 5.0)
            self.assertGreater(
                float(cov["below200CpmCalibratedSharePct"]),
                float(cov["below200CpmRawSharePct"]),
            )

            # De novo 3'UTR FASTA sequence scan for DB-unindexed `+1 nt` 5' isomiR `hsa-miR-synth411-5p.2`
            # (`AGUAGACCGUAUAGCGUACGA`, seed g2-g8 = `GUAGACC`, 7-nt RC = `GGUCUAC` + `A` at t1 -> 8mer `GGUCUACA`):
            #   - For `.2` (`GUAGACC`): `GGUCUACA` matches g2-g8 RC + `A` at t1 => two de novo `8mer` sites!
            #   - For `.1` (`AGUAGAC`, offset g3-g8 RC = `GUCUAC`): `GGUCUACA` only matches weak `offset-6mer`!
            utr_seq = ("C" * 90) + "GGUCUACA" + ("C" * 80) + "GGUCUACA" + ("G" * 80)
            iso_scan = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": base_sink0["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_utr_sequence_scan",
                    "utrSequencesText": f">DENOVO_ISOMIR_UTR_GENE|ENST_DN.1\n{utr_seq}\n",
                    "panelGenes": ["DENOVO_ISOMIR_UTR_GENE", "CANON_411_GENE"],
                },
                res_dir,
            )
            scan_sum = iso_scan["utrSequenceScanSummary"]
            self.assertIsNotNone(scan_sum)
            self.assertEqual(scan_sum["scannedTranscriptCount"], 1)
            self.assertGreaterEqual(scan_sum["scannedSitesByMirna"]["hsa-miR-synth411-5p.2"], 2)
            dn_row = next(r for r in iso_scan["panelGeneComparison"] if r["Gene_Symbol"] == "DENOVO_ISOMIR_UTR_GENE")
            # Unindexed +1 isomiR gains strong 8mer sites and represses DENOVO_ISOMIR_UTR_GENE more strongly than canonical!
            self.assertLess(float(dn_row["selectivity_delta_log2fc_isomir_minus_canonical"]), -0.005)
            self.assertLessEqual(float(iso_scan["ago2MassConservationCheck"]["maxGuideConservationDrift"]), 1e-12)

    def test_r11_08_mirbooking_exclusive_same_site_summation_and_official_targetscan_loader(self) -> None:
        from scripts.run_benchmark_evaluation import (
            parse_mirbooking_native_pair,
            parse_official_targetscan_ranking_tsv,
        )

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            # (A) Explicit same-position 0.8 (1 guide) vs 0.4 + 0.4 (2 guides) => exact 0.000000 log2FC!
            c_pos = root / "same_pos.ctrl.tsv"
            p_pos = root / "same_pos.pert.tsv"
            c_pos.write_text(
                "target_accession\ttarget_quantity\tmirna_accession\tmirna_quantity\tscore\tquantity\tposition\n"
                "GENE_SAME\t100.0\thsa-miR-16-5p\t500.0\t40.0\t80.0\t250\n",
                encoding="utf-8",
            )
            p_pos.write_text(
                "target_accession\ttarget_quantity\tmirna_accession\tmirna_quantity\tscore\tquantity\tposition\n"
                "GENE_SAME\t100.0\thsa-miR-16-5p\t250.0\t40.0\t40.0\t250\n"
                "GENE_SAME\t100.0\thsa-miR-15a-5p\t250.0\t40.0\t40.0\t250\n",
                encoding="utf-8",
            )
            lfc_pos, meta_pos = parse_mirbooking_native_pair(c_pos, p_pos, {"GENE_SAME"})
            self.assertAlmostEqual(lfc_pos["GENE_SAME"], 0.0, places=12)
            self.assertAlmostEqual(meta_pos["rawNegDeltaOccupancyByGene"]["GENE_SAME"], 0.0, places=12)

            # (B) 6-column official format without `position`: 0.8 vs 0.4 + 0.4 ALSO yields exact 0.000000 log2FC!
            c_6 = root / "same_6col.ctrl.tsv"
            p_6 = root / "same_6col.pert.tsv"
            c_6.write_text(
                "target_accession\ttarget_quantity\tmirna_accession\tmirna_quantity\tscore\tquantity\n"
                "GENE_SAME\t100.0\thsa-miR-16-5p\t500.0\t40.0\t80.0\n",
                encoding="utf-8",
            )
            p_6.write_text(
                "target_accession\ttarget_quantity\tmirna_accession\tmirna_quantity\tscore\tquantity\n"
                "GENE_SAME\t100.0\thsa-miR-16-5p\t250.0\t40.0\t40.0\n"
                "GENE_SAME\t100.0\thsa-miR-15a-5p\t250.0\t40.0\t40.0\n",
                encoding="utf-8",
            )
            lfc_6, meta_6 = parse_mirbooking_native_pair(c_6, p_6, {"GENE_SAME"})
            self.assertAlmostEqual(lfc_6["GENE_SAME"], 0.0, places=12)
            self.assertAlmostEqual(meta_6["rawNegDeltaOccupancyByGene"]["GENE_SAME"], 0.0, places=12)

            # (C) Official TargetScan ranking table verbatim loader & paper_benchmark_v1_8 preset check
            off_tsv = root / "ts_official.tsv"
            off_tsv.write_text(
                "Target gene\tCumulative weighted context++ score\n"
                "GENE_A\t-0.62\n"
                "GENE_B\t-0.18\n",
                encoding="utf-8",
            )
            ts_scores, ts_meta = parse_official_targetscan_ranking_tsv(off_tsv, {"GENE_A", "GENE_B"})
            self.assertEqual(ts_meta["mappedEvaluationGenes"], 2)
            self.assertAlmostEqual(ts_scores["GENE_A"], -0.62, places=6)

            db = self._build_r11_db(root)
            res_p18 = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,500\n",
                    "options": {"presetProfile": "paper_benchmark_v1_20"},
                },
                root / "res_p20",
            )
            self.assertEqual(res_p18["modelVersion"], "1.22.5")
            self.assertEqual(res_p18["analysisStateSchemaVersion"], 24)
            self.assertEqual(res_p18["summary"]["presetProfile"], "paper_benchmark_v1_20")
            # Backward-compatible historical preset aliases `paper_benchmark_v1_19`, `paper_benchmark_v1_18`, `paper_benchmark_v1_17`, & `paper_benchmark_v1_16` remain valid
            res_p15_alias = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,500\n",
                    "options": {"presetProfile": "paper_benchmark_v1_19"},
                },
                root / "res_p15_alias",
            )
            self.assertEqual(res_p15_alias["modelVersion"], "1.22.5")
            self.assertEqual(res_p15_alias["analysisStateSchemaVersion"], 24)
            self.assertEqual(res_p15_alias["summary"]["presetProfile"], "paper_benchmark_v1_19")


class Round12V190ScientificRegressionTests(unittest.TestCase):
    """
    Round-12 (v1.9.0) end-to-end regression suite covering all 7 scientific &
    statistical counterexample groups from the v1.8.0 expert review:
      1) Shared-configuration Charnes-Cooper LFP 3-site [0.5, 0.5, 0.5] sign flip
         (where nested & dispersed are both > 0 while {1}+{2,3} < 0 and {2}+{1,3} > 0),
         coupled target-depletion re-solving, and K_amb > 8 'indeterminate' guarantee
      2) Reverse MiRAGE zero missing-SE imputation & per-family SE coverage gating
         (126 genes, 7 miR-125 targets: 5 background SEs -> enrichment #1, population q=None)
      3) Unified `utr_sequence_scan` site table (zero DB-site leak into solver on 0-match UTR)
         + unmasked overlapping dual `8mer`s on `AUAAGCUAUAAGCUA` for `hsa-miR-21-5p`
         + `sequence_motif_au_heuristic_prior` affinity provenance
      4) Identical-physics attribution parity (`no_competition` + `ago2_footprint_steric`
         auto vs explicit `competitive`), zero identical-site pooling under `independent`,
         separated `attribution_reconstruction_error_log2fc`, & `resolved_supply_intervention`
      5) Exact per-permutation DerSimonian-Laird `tau^2_DL` across all 16 donor sign-flip
         allocations (D=4 with 1, 2, 3, 4 biosamples/group), `internal_camera_moderated_t`
         with `df = min(residual_df, G - 2)`, and exact enrichment Z variance (`2.0x` on 100+100)
      6) Exclusive-state partition-function `multiplicative_destabilization` invariance on
         shared sites (1 guide vs 2 guides at total occupancy 0.750799 -> delta = 0.0),
         Boltzmann covariance joint occupancy, and `steady_state_kinetic_rate`
      7) Structured `postPerturbationAgo2Ip` provenance gating (bare `measuredPostAgo2Ip=True`
         emits warning & keeps 7-point `doseRangeStability` active), 3 explicit AGO2 shares,
         and `shared_competitive_pool` unindexed background sink
    """

    def _build_r12_db(self, root: Path) -> Path:
        return Round11V180ScientificRegressionTests()._build_r11_db(root)

    def test_r12_01_charnes_cooper_shared_isoform_bounds_3site_sign_flip_coupled_depletion_and_k9_indeterminate(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r12_db(root)
            conn = sqlite3.connect(db)
            try:
                # 3 distant sites on TRIPLE_50_SIGNFLIP, each at 50% marginal retention:
                # Site 1 [100,107]: mimic target (hsa-miR-140-5p, moderate efficacy)
                # Site 2 [400,407]: unsaturated endogenous target (hsa-miR-125b-5p, derepressed under 35% mimic)
                # Site 3 [700,707]: saturated high-affinity endogenous target (hsa-let-7a-5p, damps co-occurring site)
                for fam, mir, s, e, cs, kd in (
                    ("miR-140-5p", "hsa-miR-140-5p", 100, 107, -0.02, -3.5),
                    ("miR-125-5p", "hsa-miR-125b-5p", 400, 407, -1.35, -3.6),
                    ("let-7-5p", "hsa-let-7a-5p", 700, 707, -1.35, -8.5),
                ):
                    add_prediction(conn, fam, "TRIPLE_50_SIGNFLIP", cs, 98, 1, "ENST_T3.1", "8mer", f"{s}-{e}", 1.0)
                    add_binding_site(conn, fam, "TRIPLE_50_SIGNFLIP", "ENST_T3.1", s, e, "8mer", cs, cs, 1.0, kd)
                    add_guide_binding_site(conn, mir, fam, "TRIPLE_50_SIGNFLIP", "ENST_T3.1", s, e, "8mer", cs, cs, 1.0, kd)
                conn.commit()
            finally:
                conn.close()

            run_idx = [0]

            def _eval_triple(utr_prof=None, site_rat=None, mode: str = "loading_competition_only"):
                run_idx[0] += 1
                rd = root / f"r12_01_{run_idx[0]}"
                b = analysis_mod.run_analysis(
                    db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n",
                        "baselineRnaText": "Gene_Symbol,TPM\nTRIPLE_50_SIGNFLIP,100.0\nBG_R11_001,999900.0\n",
                        "utrIsoformProfiles": utr_prof,
                        "siteIsoformRatios": site_rat,
                        "options": {"matchingMode": mode},
                    },
                    rd,
                )
                p = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {
                        "jobId": b["jobId"],
                        "mirna": "hsa-miR-140-5p",
                        "effect": "mimic_35pct",
                        "tfCascadeMode": "off",
                        "evaluateDoseStability": False,
                    },
                    rd,
                )
                with (rd / b["jobId"] / Path(p["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    row = next(r for r in csv.DictReader(fh) if r["Gene_Symbol"] == "TRIPLE_50_SIGNFLIP")
                return row, p

            r_marg, p_marg = _eval_triple(site_rat={"TRIPLE_50_SIGNFLIP": {"100-107": 0.5, "400-407": 0.5, "700-707": 0.5}})
            r_1_23, _ = _eval_triple(
                utr_prof={
                    "TRIPLE_50_SIGNFLIP": [
                        {"transcriptId": "T_A", "expressionShare": 0.5, "isoformType": "ale", "siteCoordinates": [[100, 107]]},
                        {"transcriptId": "T_B", "expressionShare": 0.5, "isoformType": "ale", "siteCoordinates": [[400, 407], [700, 707]]},
                    ]
                }
            )
            r_2_13, _ = _eval_triple(
                utr_prof={
                    "TRIPLE_50_SIGNFLIP": [
                        {"transcriptId": "T_A", "expressionShare": 0.5, "isoformType": "ale", "siteCoordinates": [[400, 407]]},
                        {"transcriptId": "T_B", "expressionShare": 0.5, "isoformType": "ale", "siteCoordinates": [[100, 107], [700, 707]]},
                    ]
                }
            )
            top_amb = p_marg["isoformCooccurrenceSummary"]["topAmbiguousGenes"][0]
            lfc_1_23 = float(r_1_23["log2_fold_change"])
            lfc_2_13 = float(r_2_13["log2_fold_change"])
            # Heuristic 2-point endpoints (`nested` and shared `dispersed`) are BOTH strictly positive (> 0),
            # whereas explicit 50% {1} + 50% {2,3} is negative (< -0.015) and 50% {2} + 50% {1,3} is positive (> +0.04)!
            self.assertGreater(float(top_amb["nestedLog2FC"]), 0.0)
            self.assertGreater(float(top_amb["dispersedLog2FC"]), 0.005)
            self.assertLess(lfc_1_23, -0.015)
            self.assertGreater(lfc_2_13, 0.04)
            # Charnes-Cooper LFP global bounds capture BOTH extremizers and mark robustness False + signFlipCount == 1!
            self.assertAlmostEqual(float(r_marg["isoform_min_log2fc"]), lfc_1_23, places=4)
            self.assertAlmostEqual(float(r_marg["isoform_max_log2fc"]), lfc_2_13, places=4)
            self.assertEqual(r_marg["isoform_bound_guarantee"], "exact_charnes_cooper_lfp")
            self.assertEqual(r_marg["isoform_candidate_inclusion_robust"], "False")
            self.assertEqual(p_marg["isoformCooccurrenceSummary"]["signFlipCount"], 1)

            # Coupled target-depletion re-solving when overlapping ambiguous sites alter free guide equilibrium (`continuous_langmuir`):
            conn2 = sqlite3.connect(db)
            try:
                add_prediction(conn2, "miR-140-5p", "OVERLAP_DEPL_GENE", -0.55, 98, 1, "ENST_OV.1", "8mer", "200-207", 1.0)
                add_prediction(conn2, "miR-125-5p", "OVERLAP_DEPL_GENE", -0.65, 98, 1, "ENST_OV.1", "8mer", "204-211", 1.0)
                add_binding_site(conn2, "miR-140-5p", "OVERLAP_DEPL_GENE", "ENST_OV.1", 200, 207, "8mer", -0.55, -0.55, 1.0, -5.5)
                add_binding_site(conn2, "miR-125-5p", "OVERLAP_DEPL_GENE", "ENST_OV.1", 204, 211, "8mer", -0.65, -0.65, 1.0, -5.5)
                add_guide_binding_site(conn2, "hsa-miR-140-5p", "miR-140-5p", "OVERLAP_DEPL_GENE", "ENST_OV.1", 200, 207, "8mer", -0.55, -0.55, 1.0, -5.5)
                add_guide_binding_site(conn2, "hsa-miR-125b-5p", "miR-125-5p", "OVERLAP_DEPL_GENE", "ENST_OV.1", 204, 211, "8mer", -0.65, -0.65, 1.0, -5.5)
                conn2.commit()
            finally:
                conn2.close()
            rd_ov = root / "r12_01_ov_depl"
            b_ov = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nOVERLAP_DEPL_GENE,250000.0\nBG_R11_001,750000.0\n",
                    "siteIsoformRatios": {"OVERLAP_DEPL_GENE": {"200-207": 0.5, "204-211": 0.5}},
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                rd_ov,
            )
            p_ov = analysis_mod.run_option_mirna_perturbation(
                db,
                {"jobId": b_ov["jobId"], "mirna": "hsa-miR-140-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                rd_ov,
            )
            self.assertGreaterEqual(p_ov["isoformCooccurrenceSummary"]["coupledDepletionReSolvedGeneCount"], 1)
            self.assertEqual(
                p_ov["isoformCooccurrenceSummary"]["topAmbiguousGenes"][0]["boundGuarantee"],
                "exact_coupled_interval_bnb_1d",
            )

            # Large problem K_amb = 9 (> 8): MUST NOT claim exact bounds or `robust = True` -> returns `sampled_shared_configurations_range_only` & `indeterminate`!
            sites_k9 = [
                ["hsa-miR-125b-5p", "ENST_K9.1", 100 + 30 * j, 107 + 30 * j, 0.5, 0.2, 0.3, 1]
                for j in range(9)
            ]
            sites_k9_b = [
                ["hsa-miR-125b-5p", "ENST_K9.1", 100 + 30 * j, 107 + 30 * j, 0.5, 0.2, 0.6, 1]
                for j in range(9)
            ]
            b_k9 = analysis_mod.evaluate_shared_isoform_lfc_bounds(sites_k9, sites_k9_b, mid_lfc=-0.10)
            self.assertFalse(b_k9["certifiedGlobalBounds"])
            self.assertEqual(b_k9["boundGuarantee"], "sampled_shared_configurations_range_only")

            conn_k9 = sqlite3.connect(db)
            try:
                for j in range(9):
                    s9, e9 = 100 + 30 * j, 107 + 30 * j
                    add_prediction(conn_k9, "miR-125-5p", "NINE_SITE_AMB", -0.25, 95, 1, "ENST_K9.1", "8mer", f"{s9}-{e9}", 1.0)
                    add_binding_site(conn_k9, "miR-125-5p", "NINE_SITE_AMB", "ENST_K9.1", s9, e9, "8mer", -0.25, -0.25, 1.0, -4.5)
                    add_guide_binding_site(conn_k9, "hsa-miR-125b-5p", "miR-125-5p", "NINE_SITE_AMB", "ENST_K9.1", s9, e9, "8mer", -0.25, -0.25, 1.0, -4.5)
                conn_k9.commit()
            finally:
                conn_k9.close()
            rd_k9 = root / "r12_01_k9"
            b_9 = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,500\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nNINE_SITE_AMB,100.0\nBG_R11_001,999900.0\n",
                    "siteIsoformRatios": {"NINE_SITE_AMB": {f"{100 + 30 * j}-{107 + 30 * j}": 0.5 for j in range(9)}},
                    "options": {"matchingMode": "loading_competition_only"},
                },
                rd_k9,
            )
            p_9 = analysis_mod.run_option_mirna_perturbation(
                db,
                {"jobId": b_9["jobId"], "mirna": "hsa-miR-125b-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                rd_k9,
            )
            with (rd_k9 / b_9["jobId"] / Path(p_9["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                r9_csv = next(r for r in csv.DictReader(fh) if r["Gene_Symbol"] == "NINE_SITE_AMB")
            self.assertEqual(r9_csv["isoform_bound_guarantee"], "sampled_shared_configurations_range_only")
            self.assertEqual(r9_csv["isoform_candidate_inclusion_robust"], "indeterminate")
            self.assertEqual(p_9["isoformCooccurrenceSummary"]["indeterminateRobustnessGeneCount"], 1)

    def test_r12_02_reverse_mirage_zero_se_imputation_and_missing_target_se_gating(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r12_db(root)
            res_dir = root / "r12_02"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,600\nhsa-let-7a-5p,400\nhsa-miR-140-5p,200\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_dir,
            )
            all_genes = sorted(analysis_mod.load_analysis_state(res_dir, base["jobId"])["baselineTpm"].keys())
            self.assertEqual(len(all_genes), 126)
            rng = random.Random(20261124)
            lfc_map = {g: (-0.60 if g.startswith("MIR125_T") else rng.gauss(0.0, 0.025)) for g in all_genes}
            bg_only_5 = [g for g in all_genes if g.startswith("BG_R11_")][:5]

            # Case 1: All SE missing -> enrichment #1, population q = None
            txt_none = "Gene_Symbol,log2FC,lfcSE\n" + "\n".join(f"{g},{lfc_map[g]:.6f}," for g in all_genes)
            r_none = analysis_mod.run_option_reverse_mirage(db, {"jobId": base["jobId"], "observedEffectText": txt_none}, res_dir)
            self.assertEqual(r_none["topDrivers"][0]["seed_family"], "miR-125-5p")
            self.assertEqual(r_none["topDrivers"][0]["enrichment_rank"], 1)
            self.assertIsNone(r_none["topDrivers"][0]["analytic_q_value"])
            self.assertEqual(r_none["significantDriversCount"], 0)

            # Case 2 (Reviewer Counterexample 2): ONLY 5 background genes have SE = 0.06 (0/7 target SEs observed!)
            # MUST preserve enrichment_rank == 1 while returning analytic_q_value = None, is_significant = False, significantDriversCount = 0!
            txt_bg5 = "Gene_Symbol,log2FC,lfcSE\n" + "\n".join(
                f"{g},{lfc_map[g]:.6f},{'0.06' if g in bg_only_5 else ''}" for g in all_genes
            )
            r_bg5 = analysis_mod.run_option_reverse_mirage(db, {"jobId": base["jobId"], "observedEffectText": txt_bg5}, res_dir)
            top_bg5 = r_bg5["topDrivers"][0]
            self.assertEqual(top_bg5["seed_family"], "miR-125-5p")
            self.assertEqual(top_bg5["enrichment_rank"], 1)
            self.assertEqual(top_bg5["evaluated_targets"], 7)
            self.assertEqual(top_bg5["se_observed_targets"], 0)
            self.assertEqual(top_bg5["se_observed_target_weight_share"], 0.0)
            self.assertEqual(top_bg5["background_se_observed_genes"], 5)
            self.assertIsNone(top_bg5["population_z_score"])
            self.assertIsNone(top_bg5["analytic_q_value"])
            self.assertFalse(top_bg5["is_significant"])
            self.assertEqual(r_bg5["significantDriversCount"], 0)

            # Even if 60 background genes have SE = 0.06 (>50% background SE coverage) while 0/7 miR-125 targets have SE,
            # miR-125 MUST STILL return analytic_q_value = None and is_significant = False!
            bg_60 = set([g for g in all_genes if g.startswith("BG_R11_")][:60])
            txt_bg60 = "Gene_Symbol,log2FC,lfcSE\n" + "\n".join(
                f"{g},{lfc_map[g]:.6f},{'0.06' if g in bg_60 else ''}" for g in all_genes
            )
            r_bg60 = analysis_mod.run_option_reverse_mirage(db, {"jobId": base["jobId"], "observedEffectText": txt_bg60}, res_dir)
            top_bg60 = next(d for d in r_bg60["topDrivers"] if d["seed_family"] == "miR-125-5p")
            self.assertEqual(top_bg60["enrichment_rank"], 1)
            self.assertEqual(top_bg60["se_observed_targets"], 0)
            self.assertIsNone(top_bg60["analytic_q_value"])
            self.assertFalse(top_bg60["is_significant"])
            self.assertEqual(r_bg60["significantDriversCount"], 0)

            # Case 3: All 126 genes have SE = 0.06 -> 1 significant (miR-125-5p)
            txt_all006 = "Gene_Symbol,log2FC,lfcSE\n" + "\n".join(f"{g},{lfc_map[g]:.6f},0.06" for g in all_genes)
            r_all006 = analysis_mod.run_option_reverse_mirage(db, {"jobId": base["jobId"], "observedEffectText": txt_all006}, res_dir)
            self.assertEqual(r_all006["significantDriversCount"], 1)
            self.assertEqual(r_all006["topDrivers"][0]["se_observed_targets"], 7)
            self.assertEqual(r_all006["topDrivers"][0]["background_se_coverage_pct"], 100.0)

            # Case 4: Target SE = 6.0, background SE = 0.06 -> 0 significant
            txt_t6 = "Gene_Symbol,log2FC,lfcSE\n" + "\n".join(
                f"{g},{lfc_map[g]:.6f},{'6.0' if g.startswith('MIR125_T') else '0.06'}" for g in all_genes
            )
            r_t6 = analysis_mod.run_option_reverse_mirage(db, {"jobId": base["jobId"], "observedEffectText": txt_t6}, res_dir)
            self.assertEqual(r_t6["significantDriversCount"], 0)

    def test_r12_03_isomir_utr_sequence_scan_replaces_db_sites_and_preserves_overlapping_8mers(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r12_db(root)
            res_dir = root / "r12_03"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500000\nhsa-miR-125b-5p,500000\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_dir,
            )
            # `CANON_411_GENE` has a strong DB site for `hsa-miR-synth411-5p.1`, but we supply a 3'UTR lacking ANY seed match!
            no_seed_utr = "C" * 180
            iso_scan_only = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "utr_sequence_scan",
                    "utrSequencesText": f">CANON_411_GENE|ENST_C411.1\n{no_seed_utr}\n",
                    "panelGenes": ["CANON_411_GENE"],
                },
                res_dir,
            )
            iso_db_plus_scan = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_utr_sequence_scan",
                    "utrSequencesText": f">CANON_411_GENE|ENST_C411.1\n{no_seed_utr}\n",
                    "panelGenes": ["CANON_411_GENE"],
                },
                res_dir,
            )
            row_only = next(r for r in iso_scan_only["panelGeneComparison"] if r["Gene_Symbol"] == "CANON_411_GENE")
            row_plus = next(r for r in iso_db_plus_scan["panelGeneComparison"] if r["Gene_Symbol"] == "CANON_411_GENE")
            # Under BOTH `utr_sequence_scan` and `db_plus_utr_sequence_scan` (v1.11.0 sequence-verified UTR retention),
            # an explicit motif-free 3'UTR (`'C' * 180`) on `CANON_411_GENE` MUST NOT inherit a phantom DB site by length alone!
            self.assertTrue(iso_scan_only["resolvedSiteTableSummary"]["solverBoundSubsetOfResolvedCandidates"])
            self.assertEqual(row_only["rewiring_class"], "indirect_ago2_competition")
            self.assertAlmostEqual(float(row_only["canonical_only_predicted_log2fc"]), 0.0, places=9)
            self.assertEqual(row_plus["rewiring_class"], "indirect_ago2_competition")
            self.assertAlmostEqual(float(row_plus["canonical_only_predicted_log2fc"]), 0.0, places=9)

            # Meanwhile, when FASTA is supplied for a different gene (`DENOVO_ISOMIR_UTR_GENE`) rather than overriding
            # `CANON_411_GENE` with a motif-free sequence, `utr_sequence_scan` replaces DB sites (`0.0`) whereas
            # `db_plus_utr_sequence_scan` retains `CANON_411_GENE`'s Reference-DB site (`canonical_only_target`):
            iso_other_scan_only = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "utr_sequence_scan",
                    "utrSequencesText": f">DENOVO_ISOMIR_UTR_GENE|ENST_DN.1\n{no_seed_utr}\n",
                    "panelGenes": ["CANON_411_GENE"],
                },
                res_dir,
            )
            iso_other_db_plus = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_utr_sequence_scan",
                    "utrSequencesText": f">DENOVO_ISOMIR_UTR_GENE|ENST_DN.1\n{no_seed_utr}\n",
                    "panelGenes": ["CANON_411_GENE"],
                },
                res_dir,
            )
            row_other_only = next(r for r in iso_other_scan_only["panelGeneComparison"] if r["Gene_Symbol"] == "CANON_411_GENE")
            row_other_plus = next(r for r in iso_other_db_plus["panelGeneComparison"] if r["Gene_Symbol"] == "CANON_411_GENE")
            self.assertEqual(row_other_only["rewiring_class"], "indirect_ago2_competition")
            self.assertAlmostEqual(float(row_other_only["canonical_only_predicted_log2fc"]), 0.0, places=9)
            self.assertEqual(row_other_plus["canonical_evidence_tier"], "reference_db")
            self.assertIn(row_other_plus["rewiring_class"], {"canonical_only_target", "shared_dual_target"})
            self.assertLess(float(row_other_plus["canonical_only_predicted_log2fc"]), -0.10)

            # Overlapping 8mers on `AUAAGCUAUAAGCUA` (15 nt) for `hsa-miR-21-5p` (`UAGCUUAUCAGACUGAUGUUGA`, seed g2-g8 = `AGCUUAU`, 8mer = `AUAAGCUA`):
            # Positions 1-8 AND 8-15 (sharing nucleotide 8 = `A`) MUST BOTH be detected as `8mer` with `sequence_motif_au_heuristic_prior`!
            cands_21, sites_21, n_21 = analysis_mod.scan_utr_sequences_for_mirna_sites(
                "hsa-miR-21-5p",
                "UAGCUUAUCAGACUGAUGUUGA",
                [{"gene": "OVERLAP_8MER_GENE", "transcriptId": "ENST_OV8.1", "sequence": "AUAAGCUAUAAGCUA"}],
                {"OVERLAP_8MER_GENE"},
            )
            self.assertEqual(n_21, {"8mer": 2})
            coords_types = [(s[2], s[3], s[4]) for s in sites_21]
            self.assertEqual(coords_types, [(1, 8, "8mer"), (8, 15, "8mer")])
            self.assertEqual(cands_21[0].site_type_summary, "8mer")
            # Also verify `sequence_motif_au_heuristic_prior` label in `run_option_isomir` when a sequence site is found:
            iso_hit = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "utr_sequence_scan",
                    "utrSequencesText": f">CANON_411_GENE|ENST_C411.1\n{'C' * 50}GGUCUACA{'C' * 50}\n",
                    "panelGenes": ["CANON_411_GENE"],
                },
                res_dir,
            )
            row_hit = next(r for r in iso_hit["panelGeneComparison"] if r["Gene_Symbol"] == "CANON_411_GENE")
            self.assertEqual(row_hit["isomir_a_affinity_source"], "sequence_motif_au_heuristic_prior")

    def test_r12_04_identical_physics_attribution_parity_unpooled_independent_control_and_resolved_intervention(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r12_db(root)
            res_dir = root / "r12_04"

            # (A) `no_competition` + `ago2_footprint_steric` (8 nt) on 4-nt-gap `CLOSE_4NT_GENE`:
            # Auto overlap vs explicit `siteOverlapMode="competitive"` MUST yield identical counterfactual attribution!
            def _run_close4(explicit_ov):
                opts = {"matchingMode": "no_competition", "closeSiteInteractionMode": "ago2_footprint_steric"}
                if explicit_ov is not None:
                    opts["siteOverlapMode"] = explicit_ov
                rd = res_dir / ("auto" if explicit_ov is None else explicit_ov)
                b = analysis_mod.run_analysis(
                    db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-140-5p,300\nhsa-miR-140-3p.2,700\n",
                        "options": opts,
                    },
                    rd,
                )
                p = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {"jobId": b["jobId"], "mirna": "hsa-miR-140-5p", "effect": "up_10x", "tfCascadeMode": "off", "evaluateDoseStability": False},
                    rd,
                )
                with (rd / b["jobId"] / Path(p["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    return next(r for r in csv.DictReader(fh) if r["Gene_Symbol"] == "CLOSE_4NT_GENE")

            r_auto = _run_close4(None)
            r_comp = _run_close4("competitive")
            for col in ("primary_ago2_log2fc", "perturbed_mirna_log2fc", "other_mirnas_log2fc", "nonlinear_interaction_log2fc"):
                self.assertAlmostEqual(float(r_auto[col]), float(r_comp[col]), places=9)
            # Under activity-intervention semantics with `no_competition` + `ago2_footprint_steric`,
            # guide 2's chemical activity is invariant (`other_mirnas_log2fc == 0.0`), while its physical bound occupancy drops (< -0.10)
            # due to guide 1's steric footprint (`perturbed_mirna_log2fc == primary_ago2_log2fc`, `nonlinear_interaction_log2fc == 0.0`)!
            self.assertLess(float(r_auto["delta_bound_ago2_other"]), -0.10)
            self.assertAlmostEqual(float(r_auto["other_mirnas_log2fc"]), 0.0, places=9)
            self.assertAlmostEqual(float(r_auto["nonlinear_interaction_log2fc"]), 0.0, places=9)
            self.assertLessEqual(abs(float(r_auto["attribution_reconstruction_error_log2fc"])), 1e-9)

            # (B) `siteOverlapMode="independent"` on two guides sharing the EXACT same physical site & affinity:
            # Scaling guide B from 1 -> 8 under `no_competition` (`ago2PoolMode="fixed_per_mirna"` / `ago2_ip` or fixed loaded count)
            # MUST NOT pool guides or reduce guide A's occupancy!
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                add_mirna(conn, "hsa-miR-15a-5p", "UAGCAGCACAUAAUGGUUUGUG", ["miR-15a-5p"])
                add_mirna(conn, "hsa-miR-16-5p", "UAGCAGCACGUAAAUAUUGGCG", ["miR-16-5p"])
                add_family(conn, "hsa-miR-15a-5p", "miR-15-5p/16-5p")
                add_family(conn, "hsa-miR-16-5p", "miR-15-5p/16-5p")
                add_prediction(conn, "miR-15-5p/16-5p", "SHARED_1SITE_GENE", -0.60, 98, 1, "ENST_SH1.1", "8mer", "300-307", 1.0)
                add_binding_site(conn, "miR-15-5p/16-5p", "SHARED_1SITE_GENE", "ENST_SH1.1", 300, 307, "8mer", -0.60, -0.60, 1.0, -5.0)
                add_guide_binding_site(conn, "hsa-miR-15a-5p", "miR-15-5p/16-5p", "SHARED_1SITE_GENE", "ENST_SH1.1", 300, 307, "8mer", -0.60, -0.60, 1.0, -5.0)
                add_guide_binding_site(conn, "hsa-miR-16-5p", "miR-15-5p/16-5p", "SHARED_1SITE_GENE", "ENST_SH1.1", 300, 307, "8mer", -0.60, -0.60, 1.0, -5.0)
                conn.commit()
                pid = int(conn.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])
                # Hold guide 15a's absolute loaded molecules constant (max_mirna_molecules scales with total weight so F_15a == 100 in both!)
                sim_w1 = analysis_mod.simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ago2_ip",
                    mirna_weights={"hsa-miR-15a-5p": 1.0, "hsa-miR-16-5p": 1.0},
                    max_mirna_molecules=200,
                    max_mrna_molecules=1000,
                    active_mirna_fraction=1.0,
                    repression_strength=0.8,
                    baseline_tpm={"SHARED_1SITE_GENE": 100_000.0, "BG_R11_001": 900_000.0},
                    matching_mode="no_competition",
                    site_overlap_mode="independent",
                )
                sim_w8 = analysis_mod.simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ago2_ip",
                    mirna_weights={"hsa-miR-15a-5p": 1.0, "hsa-miR-16-5p": 8.0},
                    max_mirna_molecules=900,
                    max_mrna_molecules=1000,
                    active_mirna_fraction=1.0,
                    repression_strength=0.8,
                    baseline_tpm={"SHARED_1SITE_GENE": 100_000.0, "BG_R11_001": 900_000.0},
                    matching_mode="no_competition",
                    site_overlap_mode="independent",
                )
            finally:
                conn.close()
            occ_15a_w1 = float(sim_w1["bound_ago2_by_gene_mirna"]["SHARED_1SITE_GENE"]["hsa-miR-15a-5p"])
            occ_15a_w8 = float(sim_w8["bound_ago2_by_gene_mirna"]["SHARED_1SITE_GENE"]["hsa-miR-15a-5p"])
            self.assertGreater(occ_15a_w1, 0.25)
            self.assertAlmostEqual(occ_15a_w1, occ_15a_w8, places=12)

            # (C) Supply-intervention equilibrium re-solve (`counterfactualEquilibriumMode="resolved_supply_intervention"`):
            rd_si = res_dir / "supply_int"
            b_si = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,600\nhsa-let-7a-5p,400\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                rd_si,
            )
            p_si = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": b_si["jobId"],
                    "mirna": "hsa-miR-140-5p",
                    "effect": "mimic_35pct",
                    "tfCascadeMode": "off",
                    "evaluateDoseStability": False,
                    "counterfactualEquilibriumMode": "resolved_supply_intervention",
                },
                rd_si,
            )
            self.assertEqual(p_si["counterfactualEquilibriumSummary"]["counterfactualEquilibriumMode"], "resolved_supply_intervention")
            with (rd_si / b_si["jobId"] / Path(p_si["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                r_byst = next(r for r in csv.DictReader(fh) if r["Gene_Symbol"] == "LET7_BYST_01")
            self.assertNotEqual(float(r_byst["other_mirnas_log2fc"]), 0.0)

    def test_r12_05_reverse_mirage_exact_dl_permutation_internal_camera_df_and_enrichment_z_variance(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r12_db(root)
            res_dir = root / "r12_05"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,600\nhsa-let-7a-5p,400\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_dir,
            )
            all_genes = sorted(analysis_mod.load_analysis_state(res_dir, base["jobId"])["baselineTpm"].keys())

            # (A) 4 paired donors with 1, 2, 3, 4 biosamples/group and heterogeneous donor effects:
            # Verify `empirical_permutation_p_value` under `random_effects_dl` matches exact enumeration across ALL 16 sign-flip allocations!
            donor_specs = [
                ("D1", 1, -0.05),
                ("D2", 2, -0.35),
                ("D3", 3, -0.95),
                ("D4", 4, +0.20),
            ]
            c_base: list[dict[str, float]] = []
            t_base: list[dict[str, float]] = []
            units: list[str] = []
            bs_c: list[str] = []
            bs_t: list[str] = []
            donor_idx_slices: list[list[int]] = []
            for d_id, n_b, d_lfc in donor_specs:
                idxs_d = []
                for b_k in range(n_b):
                    idxs_d.append(len(c_base))
                    units.append(d_id)
                    bs_c.append(f"{d_id}_C{b_k}")
                    bs_t.append(f"{d_id}_T{b_k}")
                    jit = 1.0 + 0.02 * (b_k - (n_b - 1) / 2.0)
                    c_base.append({g: 100.0 * jit for g in all_genes})
                    t_base.append({g: 100.0 * jit * (2.0 ** d_lfc if g.startswith("MIR125_T") else 1.0) for g in all_genes})
                donor_idx_slices.append(idxs_d)

            # Compute observed DL test statistic across ALL 16 donor sign-flip allocations independently,
            # then verify the reported `empirical_permutation_p_value` matches the exact 16-allocation tail count for every allocation!
            obs_dl_stats: list[float] = []
            reported_perm_ps: list[float] = []
            for mask in range(16):
                c_m = list(c_base)
                t_m = list(t_base)
                for d_i in range(4):
                    if (mask >> d_i) & 1:
                        for k_i in donor_idx_slices[d_i]:
                            c_m[k_i], t_m[k_i] = t_m[k_i], c_m[k_i]
                rev_m = analysis_mod.run_option_reverse_mirage(
                    db,
                    {
                        "jobId": base["jobId"],
                        "controlReplicates": c_m,
                        "treatmentReplicates": t_m,
                        "replicateUnits": {"control": units, "treatment": units},
                        "replicateBiosamples": {"control": bs_c, "treatment": bs_t},
                        "estimandMode": "donor_population_mean",
                        "donorAggregationMethod": "random_effects_dl",
                        "permutationCount": 100,
                    },
                    res_dir,
                )
                all_hyp_csv = res_dir / base["jobId"] / Path(rev_m["allHypothesesFile"]).name
                with all_hyp_csv.open("r", encoding="utf-8") as fh_h:
                    row_125_gain = next(
                        r for r in csv.DictReader(fh_h)
                        if r["seed_family"] == "miR-125-5p" and r["hypothesis_direction"] == "gain_of_function"
                    )
                obs_dl_stats.append(float(row_125_gain["population_z_score"]))
                reported_perm_ps.append(float(row_125_gain["empirical_permutation_p_value"]))

            for mask in range(16):
                z0 = obs_dl_stats[mask]
                exact_p = sum(1 for zv in obs_dl_stats if zv >= z0 - 1e-12) / 16.0
                self.assertAlmostEqual(reported_perm_ps[mask], round(exact_p, 6), places=5)

            # (B) Internal CAMERA moderated-t DF == min(residual_df, G - 2) (so residual_df = 2 on 2-vs-2 DKO gives cam_df = 2, NOT 1!)
            c_dko = [{g: 100.0 * (1.0 + 0.02 * (k - 0.5)) for g in all_genes} for k in range(2)]
            t_dko = [{g: c_dko[k][g] * (2.2 if g.startswith("MIR125_T") else 1.0) for g in all_genes} for k in range(2)]
            rev_dko = analysis_mod.run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "controlReplicates": c_dko, "treatmentReplicates": t_dko, "permutationCount": 20},
                res_dir,
            )
            cam_ref = rev_dko["cameraReferenceComparison"]
            self.assertEqual(rev_dko["residualDegreesOfFreedom"], 2)
            self.assertEqual(cam_ref["referenceMethod"], "internal_camera_moderated_t")
            self.assertFalse(cam_ref["externalLimmaVerified"])
            self.assertEqual(cam_ref["cameraDegreesOfFreedom"], 2)
            self.assertEqual(rev_dko["topDrivers"][0]["internal_camera_df"], 2)

            # (C) Exact enrichment Z variance on 100 equal-weight targets + 100 equal-variance background genes:
            # Var(sum_{i in T} w_i x_i - (sum w_i) * mean_bg) = sigma^2 * [sum w_i^2 + (sum w_i)^2 / n_bg].
            # With w_i = 1/100 (100 equal-weight targets) and n_bg = 100:
            #   sum w_i^2 + (sum w_i)^2 / n_bg = 0.01 + 0.01 = 0.02 (exact 2.0x of target-only 0.01!).
            db_eq = root / "db_eq_200.sqlite"
            ceq = sqlite3.connect(db_eq)
            try:
                apply_schema(ceq)
                seed_tissues(ceq)
                add_mirna(ceq, "hsa-miR-125b-5p", "UCCCUGAGACCCUAACUUGUGA", ["miR-125b-5p"])
                add_mirna(ceq, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
                add_family(ceq, "hsa-miR-125b-5p", "miR-125-5p")
                add_family(ceq, "hsa-let-7a-5p", "let-7-5p")
                expr_eq = {}
                for i in range(1, 101):
                    gt = f"T_{i:04d}"
                    gb = f"B_{i:04d}"
                    expr_eq[gt] = 100.0
                    expr_eq[gb] = 100.0
                    add_prediction(ceq, "miR-125-5p", gt, -0.50, 95, 1, f"ENST_{gt}.1", "8mer", "100-107", 1.0)
                    add_binding_site(ceq, "miR-125-5p", gt, f"ENST_{gt}.1", 100, 107, "8mer", -0.50, -0.50, 1.0, -4.8)
                    add_guide_binding_site(ceq, "hsa-miR-125b-5p", "miR-125-5p", gt, f"ENST_{gt}.1", 100, 107, "8mer", -0.50, -0.50, 1.0, -4.8)
                    add_prediction(ceq, "let-7-5p", gb, -0.50, 95, 1, f"ENST_{gb}.1", "8mer", "100-107", 1.0)
                    add_binding_site(ceq, "let-7-5p", gb, f"ENST_{gb}.1", 100, 107, "8mer", -0.50, -0.50, 1.0, -4.8)
                    add_guide_binding_site(ceq, "hsa-let-7a-5p", "let-7-5p", gb, f"ENST_{gb}.1", 100, 107, "8mer", -0.50, -0.50, 1.0, -4.8)
                add_expression_profile(ceq, "liver", "normal", "200 equal genes", expr_eq)
                ceq.commit()
            finally:
                ceq.close()
            beq = analysis_mod.run_analysis(
                db_eq,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n",
                    "options": {"matchingMode": "no_competition"},
                },
                root / "res_eq_200",
            )
            lfc_eq = {}
            for i in range(1, 101):
                eps = 0.50 if (i % 2 == 0) else -0.50
                lfc_eq[f"T_{i:04d}"] = -0.10 + eps
                lfc_eq[f"B_{i:04d}"] = +0.10 + eps
            rev_eq = analysis_mod.run_option_reverse_mirage(
                db_eq, {"jobId": beq["jobId"], "customObservedLfc": lfc_eq}, root / "res_eq_200"
            )
            r125 = next(r for r in rev_eq["topDrivers"] if r["seed_family"] == "miR-125-5p")
            z_obs_200 = abs(float(r125["enrichment_z_score"]))
            # Exact analytical solution: sigma = sqrt((100 * 0.6^2 + 100 * 0.4^2) / 199) = sqrt(52/199),
            # difference of means = 0.20, exact variance multiplier = 1/100 + 1/100 = 0.02 (2.0x of 0.01!).
            sigma_exact = math.sqrt(52.0 / 199.0)
            expected_z_2x = 0.20 / (sigma_exact * math.sqrt(0.01 + 0.01))
            self.assertAlmostEqual(z_obs_200, expected_z_2x, places=3)

    def test_r12_06_partition_function_multiplicative_invariance_boltzmann_cov_and_steady_state_kinetic_rate(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r12_db(root)
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                add_mirna(conn, "hsa-miR-15a-5p", "UAGCAGCACAUAAUGGUUUGUG", ["miR-15a-5p"])
                add_mirna(conn, "hsa-miR-16-5p", "UAGCAGCACGUAAAUAUUGGCG", ["miR-16-5p"])
                add_family(conn, "hsa-miR-15a-5p", "miR-15-5p/16-5p")
                add_family(conn, "hsa-miR-16-5p", "miR-15-5p/16-5p")
                add_prediction(conn, "miR-15-5p/16-5p", "SHARED_SPLIT_GENE", -0.625, 98, 1, "ENST_SS.1", "8mer", "250-257", 1.0)
                add_binding_site(conn, "miR-15-5p/16-5p", "SHARED_SPLIT_GENE", "ENST_SS.1", 250, 257, "8mer", -0.625, -0.625, 1.0, -5.0)
                add_guide_binding_site(conn, "hsa-miR-15a-5p", "miR-15-5p/16-5p", "SHARED_SPLIT_GENE", "ENST_SS.1", 250, 257, "8mer", -0.625, -0.625, 1.0, -5.0)
                add_guide_binding_site(conn, "hsa-miR-16-5p", "miR-15-5p/16-5p", "SHARED_SPLIT_GENE", "ENST_SS.1", 250, 257, "8mer", -0.625, -0.625, 1.0, -5.0)
                conn.commit()
                pid = int(conn.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])

                for formula in ("additive_log_efficacy", "multiplicative_destabilization", "steady_state_kinetic_rate"):
                    sim_1g = analysis_mod.simulate_expression_profile(
                        conn,
                        profile_id=pid,
                        input_type="ago2_ip",
                        mirna_weights={"hsa-miR-15a-5p": 1000.0},
                        max_mirna_molecules=735,
                        max_mrna_molecules=100_000,
                        active_mirna_fraction=1.0,
                        repression_strength=0.8,
                        baseline_tpm={"SHARED_SPLIT_GENE": 100.0, "BG_R11_001": 999_900.0},
                        matching_mode="loading_competition_only",
                        continuous_survival_formula=formula,
                    )
                    sim_2g = analysis_mod.simulate_expression_profile(
                        conn,
                        profile_id=pid,
                        input_type="ago2_ip",
                        mirna_weights={"hsa-miR-15a-5p": 500.0, "hsa-miR-16-5p": 500.0},
                        max_mirna_molecules=735,
                        max_mrna_molecules=100_000,
                        active_mirna_fraction=1.0,
                        repression_strength=0.8,
                        baseline_tpm={"SHARED_SPLIT_GENE": 100.0, "BG_R11_001": 999_900.0},
                        matching_mode="loading_competition_only",
                        continuous_survival_formula=formula,
                    )
                    occ_tot = float(sim_2g["bound_ago2_by_gene"]["SHARED_SPLIT_GENE"])
                    self.assertGreater(occ_tot, 0.74)
                    self.assertLess(occ_tot, 0.76)
                    s1 = float(sim_1g["survival_factor"]["SHARED_SPLIT_GENE"])
                    s2 = float(sim_2g["survival_factor"]["SHARED_SPLIT_GENE"])
                    # Splitting total occupancy ~0.7508 across 2 identical guides on 1 shared site MUST yield delta_log2FC == 0.0!
                    self.assertAlmostEqual(math.log2(s2 / s1), 0.0, places=12)
                    if formula == "steady_state_kinetic_rate":
                        # Verify exact first-order steady-state formula S = 1 / (1 + (2^e - 1) * theta) with raw_e = 0.18 + 1.35 * 0.625
                        raw_e = 0.18 + 1.35 * 0.625
                        expected_ss = 1.0 / (1.0 + (2.0 ** raw_e - 1.0) * occ_tot)
                        self.assertAlmostEqual(s1, expected_ss, places=12)
            finally:
                conn.close()

    def test_r12_07_post_perturbation_ago2_ip_provenance_7point_dose_grid_and_shared_background_pool(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r12_db(root)
            res_dir = root / "r12_07"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ago2_ip",
                    "dataUseAcknowledged": True,
                    "pastedText": (
                        "miRNA,expression\n"
                        "hsa-miR-125b-5p,500000\n"
                        "hsa-let-7a-5p,300000\n"
                        "hsa-miR-unindexed-5p,200000\n"
                    ),
                    "options": {
                        "matchingMode": "continuous_langmuir",
                        "unindexedGuideBackgroundSinkCapacity": 1.0,
                        "unindexedGuideBackgroundSinkMode": "shared_competitive_pool",
                    },
                },
                res_dir,
            )
            self.assertEqual(
                base["summary"]["matchingDiagnostics"]["unindexedGuideBackgroundSinkMode"],
                "shared_competitive_pool",
            )
            self.assertGreater(
                float(base["summary"]["matchingDiagnostics"]["unindexedBackgroundBoundAgo2PerMrna"]),
                0.0,
            )

            # (A) Bare `measuredPostAgo2Ip=True` WITHOUT structured `postPerturbationAgo2Ip` evidence:
            # MUST NOT set `postPerturbationLoadingMeasured = True`, MUST emit a warning, and MUST keep 7-point `doseRangeStability` active!
            p_bare = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "mimic_25pct",
                    "tfCascadeMode": "off",
                    "measuredPostAgo2Ip": True,
                },
                res_dir,
            )
            self.assertFalse(p_bare["perturbationRealization"]["postPerturbationLoadingMeasured"])
            self.assertTrue(any("postPerturbationAgo2Ip" in w for w in p_bare["warnings"]))
            ds_bare = p_bare["doseRangeStability"]
            self.assertTrue(ds_bare["applicable"])
            self.assertEqual(ds_bare["evaluatedDoseGridShares"], [0.05, 0.1, 0.15, 0.25, 0.35, 0.45, 0.5])
            self.assertIn("top20StableAcrossAllGridPointsCount", ds_bare)
            self.assertIn("top20StableAcross5To50Count", ds_bare)
            # Verify all 3 distinct share definitions on endogenous + exogenous mimic (`hsa-miR-125b-5p` was 50% at baseline + 25% added!):
            pr = p_bare["perturbationRealization"]
            self.assertGreater(float(pr["exogenousAddedGuideShare"]), 0.05)
            self.assertGreater(float(pr["perturbedGuideTotalLoadedShare"]), 0.55)
            self.assertGreater(float(pr["cellularAgo2OccupancyFractionDataB"]), 0.90)

            # (B) Valid structured `postPerturbationAgo2Ip` with sampleId, replicateCount, denominatorScope, and observed counts:
            # Applies measured share (400 / 1000 = 0.40 total share), records provenance, and suppresses synthetic dose sweep!
            p_meas = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "mimic_25pct",
                    "tfCascadeMode": "off",
                    "postPerturbationAgo2Ip": {
                        "sampleId": "GSM_POST_AGO2IP_REP1_2",
                        "replicateCount": 2,
                        "denominatorScope": "all_sequenced_ago2_guides",
                        "guideCounts": {
                            "hsa-miR-125b-5p": 400000.0,
                            "hsa-let-7a-5p": 360000.0,
                            "hsa-miR-unindexed-5p": 240000.0,
                        },
                    },
                },
                res_dir,
            )
            self.assertTrue(p_meas["perturbationRealization"]["postPerturbationLoadingMeasured"])
            self.assertFalse(p_meas["doseRangeStability"]["applicable"])
            self.assertAlmostEqual(float(p_meas["perturbationRealization"]["perturbedGuideTotalLoadedShare"]), 0.40, places=3)
            self.assertEqual(p_meas["perturbationRealization"]["postPerturbationAgo2IpProvenance"]["sampleId"], "GSM_POST_AGO2IP_REP1_2")


class Round13V1100ScientificRegressionTests(unittest.TestCase):
    """
    Round-13 (v1.10.0) end-to-end regression suite covering all 5 priority review
    counterexamples and scientific challenge controls from the v1.9.0 expert review:
      1) Post-perturbation AGO2-IP input format & 10x sequencing depth invariance
         (50:50 -> 40:60 across scalar `0.40`, `400:600`, `4000:6000`, and `csvText`,
         response to `observedCellularAgo2OccupancyFraction` 0.20 vs 0.80, partial-panel
         unknown outside mass bounds, and Web UI `postPerturbationAgo2Ip` wiring)
      2) Coupled 2-site 1D interval branch-and-bound (`exact_coupled_interval_bnb_1d`)
         enclosing interior `p_11 = 0.528` sign flip (`[0.61327, 0.65892]` retentions),
         3-site coupled `sampled_shared_configurations_range_only` + `indeterminate`,
         per-gene `utrIsoformProfiles` gating, and unified GUI/CSV guarantee & scope enums
      3) Pre-loading counterfactual intervention (`<= 100%` cellular AGO2 capacity across
         all counterfactuals vs `139.92%` in `fixed_post_loading_virtual`), empirical
         reconstruction residual, and `data_b.csv` vs `changed_*.csv` `mechanism_class` sync
      4) Duplicate transcript-ID invariance (`1 == 2 == 4` IDs) in `utr_sequence_scan`
         plus admissible `[min, max]` selectivity range on distinct UTRs with unknown shares
      5) Reverse MiRAGE SE-observed subspace isolation (4 SE-observed targets at `-0.6`
         and 3 SE-missing targets varied `+0.6`, `+0.8`, `+1.0`, `+25.0` -> identical Z, q,
         mean shift, & significance) and signed directional effect-size gate
      6) `maskedTargetMirnas` loading-invariant target masking, `uniform_constant`
         post-binding efficacy control, and `coupled_steady_state_kinetic` target mRNA update
    """

    def _build_r13_db(self, root: Path) -> Path:
        return Round11V180ScientificRegressionTests()._build_r11_db(root)

    def test_r13_01_post_ago2_ip_format_parity_10x_depth_invariance_cellular_occupancy_and_partial_panel(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r13_db(root)
            res_dir = root / "r13_01"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ago2_ip",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,50\nhsa-let-7a-5p,50\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_dir,
            )

            def _run_post(post_obj: dict) -> tuple[dict, float]:
                p = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {
                        "jobId": base["jobId"],
                        "mirna": "hsa-miR-125b-5p",
                        "effect": "mimic_25pct",
                        "tfCascadeMode": "off",
                        "postPerturbationAgo2Ip": post_obj,
                    },
                    res_dir,
                )
                with (res_dir / base["jobId"] / Path(p["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    t1_lfc = float(next(r["log2_fold_change"] for r in csv.DictReader(fh) if r["Gene_Symbol"] == "MIR125_T01"))
                return p, t1_lfc

            p_scalar, lfc_scalar = _run_post(
                {
                    "sampleId": "POST_SCALAR_040",
                    "replicateCount": 1,
                    "denominatorScope": "all_sequenced_ago2_guides",
                    "observedPerturbedLoadedShare": 0.40,
                }
            )
            p_400, lfc_400 = _run_post(
                {
                    "sampleId": "POST_DICT_400_600",
                    "replicateCount": 1,
                    "denominatorScope": "all_sequenced_ago2_guides",
                    "guideCounts": {"hsa-miR-125b-5p": 400.0, "hsa-let-7a-5p": 600.0},
                }
            )
            p_4000, lfc_4000 = _run_post(
                {
                    "sampleId": "POST_DICT_4000_6000",
                    "replicateCount": 1,
                    "denominatorScope": "all_sequenced_ago2_guides",
                    "guideCounts": {"hsa-miR-125b-5p": 4000.0, "hsa-let-7a-5p": 6000.0},
                }
            )
            p_csv, lfc_csv = _run_post(
                {
                    "sampleId": "POST_CSV_400_600",
                    "replicateCount": 1,
                    "denominatorScope": "all_sequenced_ago2_guides",
                    "csvText": "miRNA,reads\nhsa-miR-125b-5p,400\nhsa-let-7a-5p,600\n",
                }
            )

            # Reviewer Counterexample 1: ALL FOUR formats (scalar 0.40, 400:600, 4000:6000, CSV) MUST produce
            # 40.0% miR-125b share, identical cellular AGO2 occupancy, and positive derepression log2FC!
            self.assertGreater(lfc_400, 0.0)
            for p_chk, lfc_chk in ((p_scalar, lfc_scalar), (p_4000, lfc_4000), (p_csv, lfc_csv)):
                self.assertAlmostEqual(
                    float(p_chk["perturbationRealization"]["perturbedGuideTotalLoadedShare"]),
                    0.40,
                    places=6,
                )
                self.assertAlmostEqual(
                    float(p_chk["perturbationRealization"]["cellularAgo2OccupancyFractionDataB"]),
                    float(p_400["perturbationRealization"]["cellularAgo2OccupancyFractionDataB"]),
                    places=6,
                )
                self.assertAlmostEqual(lfc_chk, lfc_400, places=9)

            # Measured absolute cellular AGO2 occupancy (`0.20` vs `0.80`) MUST change cellular occupancy & target LFC!
            p_occ20, lfc_occ20 = _run_post(
                {
                    "sampleId": "POST_OCC_020",
                    "replicateCount": 1,
                    "denominatorScope": "all_sequenced_ago2_guides",
                    "guideCounts": {"hsa-miR-125b-5p": 400.0, "hsa-let-7a-5p": 600.0},
                    "observedCellularAgo2OccupancyFraction": 0.20,
                }
            )
            p_occ80, lfc_occ80 = _run_post(
                {
                    "sampleId": "POST_OCC_080",
                    "replicateCount": 1,
                    "denominatorScope": "all_sequenced_ago2_guides",
                    "guideCounts": {"hsa-miR-125b-5p": 400.0, "hsa-let-7a-5p": 600.0},
                    "observedCellularAgo2OccupancyFraction": 0.80,
                }
            )
            self.assertAlmostEqual(float(p_occ20["perturbationRealization"]["cellularAgo2OccupancyFractionDataB"]), 0.20, places=6)
            self.assertAlmostEqual(float(p_occ80["perturbationRealization"]["cellularAgo2OccupancyFractionDataB"]), 0.80, places=6)
            self.assertGreater(lfc_occ20, lfc_occ80 + 0.05)

            # Partial panel (`targeted_partial_panel`) leaves outside-panel mass as an explicit unknown interval:
            p_part, _ = _run_post(
                {
                    "sampleId": "POST_PARTIAL_PANEL",
                    "replicateCount": 1,
                    "denominatorScope": "targeted_partial_panel",
                    "guideCounts": {"hsa-miR-125b-5p": 400.0},
                }
            )
            prov_part = p_part["perturbationRealization"]["postPerturbationAgo2IpProvenance"]
            self.assertTrue(prov_part["outsidePanelMassUnknown"])
            self.assertEqual(prov_part["outsidePanelShareBounds"]["evaluatedPanelShares"], [0.05, 0.25, 0.5, 0.75, 0.95])

            # Verify Web UI (`public/app.js`) wires `postPerturbationAgo2Ip` into `submitMirnaOption` & `submitStoichiometrySensitivity`
            repo_root = Path(__file__).resolve().parents[1]
            app_js = (repo_root / "public" / "app.js").read_text(encoding="utf-8")
            self.assertIn("function attachPostPerturbationAgo2IpToPayload(reqPayload)", app_js)
            self.assertIn("reqPayload.postPerturbationAgo2Ip = postObj;", app_js)

    def test_r13_02_coupled_2site_interval_bnb_interior_sign_flip_k3_sampled_indeterminate_and_per_gene_utr_profile_gating(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r13_db(root)
            conn = sqlite3.connect(db)
            try:
                # Overlapping 2-site system on `COUPLED_2SITE_SIGNFLIP` with marginal retentions 0.61327 and 0.65892
                add_prediction(conn, "miR-140-5p", "COUPLED_2SITE_SIGNFLIP", -0.24, 96, 1, "ENST_C2S.1", "8mer", "150-157", 1.0)
                add_prediction(conn, "miR-125-5p", "COUPLED_2SITE_SIGNFLIP", -0.68, 98, 1, "ENST_C2S.1", "8mer", "154-161", 1.0)
                add_binding_site(conn, "miR-140-5p", "COUPLED_2SITE_SIGNFLIP", "ENST_C2S.1", 150, 157, "8mer", -0.24, -0.24, 1.0, -6.4)
                add_binding_site(conn, "miR-125-5p", "COUPLED_2SITE_SIGNFLIP", "ENST_C2S.1", 154, 161, "8mer", -0.68, -0.68, 1.0, -6.8)
                add_guide_binding_site(conn, "hsa-miR-140-5p", "miR-140-5p", "COUPLED_2SITE_SIGNFLIP", "ENST_C2S.1", 150, 157, "8mer", -0.24, -0.24, 1.0, -6.4)
                add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", "COUPLED_2SITE_SIGNFLIP", "ENST_C2S.1", 154, 161, "8mer", -0.68, -0.68, 1.0, -6.8)

                # Coupled 3-ambiguous-site overlapping system (`COUPLED_3SITE_RANGE`)
                for fam, mir, s, e in (
                    ("miR-140-5p", "hsa-miR-140-5p", 300, 307),
                    ("miR-125-5p", "hsa-miR-125b-5p", 304, 311),
                    ("let-7-5p", "hsa-let-7a-5p", 308, 315),
                ):
                    add_prediction(conn, fam, "COUPLED_3SITE_RANGE", -0.45, 97, 1, "ENST_C3S.1", "8mer", f"{s}-{e}", 1.0)
                    add_binding_site(conn, fam, "COUPLED_3SITE_RANGE", "ENST_C3S.1", s, e, "8mer", -0.45, -0.45, 1.0, -5.8)
                    add_guide_binding_site(conn, mir, fam, "COUPLED_3SITE_RANGE", "ENST_C3S.1", s, e, "8mer", -0.45, -0.45, 1.0, -5.8)
                conn.commit()
            finally:
                conn.close()

            u1, u2 = 0.61327, 0.65892
            rd_2s = root / "r13_02_2s"
            b_2s = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nCOUPLED_2SITE_SIGNFLIP,350000.0\nBG_R11_001,650000.0\n",
                    "siteIsoformRatios": {"COUPLED_2SITE_SIGNFLIP": {"150-157": u1, "154-161": u2}},
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                rd_2s,
            )
            p_2s = analysis_mod.run_option_mirna_perturbation(
                db,
                {"jobId": b_2s["jobId"], "mirna": "hsa-miR-140-5p", "effect": "mimic_15pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                rd_2s,
            )
            with (rd_2s / b_2s["jobId"] / Path(p_2s["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                r2s_csv = next(r for r in csv.DictReader(fh) if r["Gene_Symbol"] == "COUPLED_2SITE_SIGNFLIP")
            self.assertEqual(r2s_csv["isoform_bound_guarantee"], "exact_coupled_interval_bnb_1d")
            self.assertEqual(r2s_csv["isoform_bound_scope"], "conditional_single_gene_other_genes_fixed")
            lo_bnb = float(r2s_csv["isoform_min_log2fc"])
            hi_bnb = float(r2s_csv["isoform_max_log2fc"])

            # Verify certified 1D interval BnB strictly encloses explicit `p_11 = 0.528` AND an interior grid across [u1+u2-1, min(u1,u2)]!
            x_lo = max(0.0, u1 + u2 - 1.0)
            x_hi = min(u1, u2)
            test_p11s = [0.528] + [x_lo + (x_hi - x_lo) * (k / 12.0) for k in range(13)]
            for idx_p, p11 in enumerate(test_p11s):
                rd_p = root / f"r13_02_p_{idx_p}"
                prof_p = {
                    "COUPLED_2SITE_SIGNFLIP": [
                        {"transcriptId": "ISO_00", "expressionShare": max(0.0, 1.0 - u1 - u2 + p11), "isoformType": "ale", "siteCoordinates": []},
                        {"transcriptId": "ISO_10", "expressionShare": max(0.0, u1 - p11), "isoformType": "ale", "siteCoordinates": [[150, 157]]},
                        {"transcriptId": "ISO_01", "expressionShare": max(0.0, u2 - p11), "isoformType": "ale", "siteCoordinates": [[154, 161]]},
                        {"transcriptId": "ISO_11", "expressionShare": p11, "isoformType": "ale", "siteCoordinates": [[150, 157], [154, 161]]},
                    ]
                }
                bp = analysis_mod.run_analysis(
                    db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n",
                        "baselineRnaText": "Gene_Symbol,TPM\nCOUPLED_2SITE_SIGNFLIP,350000.0\nBG_R11_001,650000.0\n",
                        "utrIsoformProfiles": prof_p,
                        "options": {"matchingMode": "continuous_langmuir"},
                    },
                    rd_p,
                )
                pp = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {"jobId": bp["jobId"], "mirna": "hsa-miR-140-5p", "effect": "mimic_15pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                    rd_p,
                )
                with (rd_p / bp["jobId"] / Path(pp["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    lfc_p = float(next(r["log2_fold_change"] for r in csv.DictReader(fh) if r["Gene_Symbol"] == "COUPLED_2SITE_SIGNFLIP"))
                self.assertLessEqual(lo_bnb, lfc_p + 1e-6)
                self.assertGreaterEqual(hi_bnb, lfc_p - 1e-6)

            # Reviewer Counterexample 2B: Adding `utrIsoformProfiles` ONLY for an unrelated background gene (`BG_R11_001`)
            # MUST NOT collapse `COUPLED_2SITE_SIGNFLIP`'s interval to a point (`exact_unique_configuration`)!
            rd_bg_prof = root / "r13_02_bg_prof"
            b_bg = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nCOUPLED_2SITE_SIGNFLIP,350000.0\nBG_R11_001,650000.0\n",
                    "siteIsoformRatios": {"COUPLED_2SITE_SIGNFLIP": {"150-157": u1, "154-161": u2}},
                    "utrIsoformProfiles": {
                        "BG_R11_001": [{"transcriptId": "ENST_BG.1", "utrLengthNt": 500, "expressionShare": 1.0, "isoformType": "tandem_apa"}]
                    },
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                rd_bg_prof,
            )
            p_bg = analysis_mod.run_option_mirna_perturbation(
                db,
                {"jobId": b_bg["jobId"], "mirna": "hsa-miR-140-5p", "effect": "mimic_15pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                rd_bg_prof,
            )
            with (rd_bg_prof / b_bg["jobId"] / Path(p_bg["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                rows_bg = {r["Gene_Symbol"]: r for r in csv.DictReader(fh)}
            self.assertEqual(rows_bg["BG_R11_001"]["isoform_bound_scope"], "explicit_gene_transcript_profile")
            self.assertEqual(rows_bg["COUPLED_2SITE_SIGNFLIP"]["isoform_bound_guarantee"], "exact_coupled_interval_bnb_1d")
            self.assertAlmostEqual(float(rows_bg["COUPLED_2SITE_SIGNFLIP"]["isoform_min_log2fc"]), lo_bnb, places=6)
            self.assertAlmostEqual(float(rows_bg["COUPLED_2SITE_SIGNFLIP"]["isoform_max_log2fc"]), hi_bnb, places=6)
            self.assertGreater(hi_bnb - lo_bnb, 1e-4)

            # Reviewer Counterexample 2C: Coupled >= 3 ambiguous overlapping sites MUST report `sampled_shared_configurations_range_only` & `indeterminate`!
            rd_3s = root / "r13_02_3s"
            b_3s = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nCOUPLED_3SITE_RANGE,300000.0\nBG_R11_001,700000.0\n",
                    "siteIsoformRatios": {"COUPLED_3SITE_RANGE": {"300-307": 0.5, "304-311": 0.5, "308-315": 0.5}},
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                rd_3s,
            )
            p_3s = analysis_mod.run_option_mirna_perturbation(
                db,
                {"jobId": b_3s["jobId"], "mirna": "hsa-miR-140-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                rd_3s,
            )
            with (rd_3s / b_3s["jobId"] / Path(p_3s["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                r3s_csv = next(r for r in csv.DictReader(fh) if r["Gene_Symbol"] == "COUPLED_3SITE_RANGE")
            self.assertEqual(r3s_csv["isoform_bound_guarantee"], "sampled_shared_configurations_range_only")
            self.assertEqual(r3s_csv["isoform_candidate_inclusion_robust"], "indeterminate")

            # Verify GUI (`public/app.js`) defines the exact same guarantee & scope enum keys as `server/analysis.py`
            app_js = (Path(__file__).resolve().parents[1] / "public" / "app.js").read_text(encoding="utf-8")
            for k_enum in analysis_mod.ISOFORM_BOUND_GUARANTEE_LABELS:
                self.assertIn(k_enum, app_js)
            for s_enum in analysis_mod.ISOFORM_BOUND_SCOPE_LABELS:
                self.assertIn(s_enum, app_js)

    def test_r13_03_pre_loading_counterfactual_ago2_capacity_empirical_residual_and_mechanism_table_sync(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r13_db(root)
            res_dir = root / "r13_03"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,600\nhsa-let-7a-5p,400\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 1.0},
                },
                res_dir,
            )
            p_pre = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-140-5p",
                    "effect": "mimic_50pct",
                    "tfCascadeMode": "off",
                    "evaluateDoseStability": False,
                    "counterfactualEquilibriumMode": "resolved_supply_intervention",
                },
                res_dir,
            )
            cf_pre = p_pre["counterfactualEquilibriumSummary"]
            self.assertEqual(
                cf_pre["counterfactualInterventionStage"],
                "pre_loading_guide_supply_under_common_cellular_ago2_capacity",
            )
            self.assertLessEqual(float(cf_pre["maxCounterfactualCellularAgo2OccupancyFraction"]), 1.0 + 1e-12)
            self.assertEqual(float(cf_pre["virtualExcessAgo2FractionOverCellularCapacity"]), 0.0)
            self.assertLessEqual(float(cf_pre["maxEmpiricalReconstructionResidualLog2FC"]), 1e-9)

            # Virtual post-loading experiment explicitly reports the excess cellular AGO2 (`~ +39.92%` > 0):
            p_virt = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-140-5p",
                    "effect": "mimic_50pct",
                    "tfCascadeMode": "off",
                    "evaluateDoseStability": False,
                    "counterfactualEquilibriumMode": "fixed_post_loading_virtual",
                },
                res_dir,
            )
            self.assertGreater(
                float(p_virt["counterfactualEquilibriumSummary"]["virtualExcessAgo2FractionOverCellularCapacity"]),
                0.35,
            )

            # Verify 100% synchronization of `mechanism_class` across `data_b.csv`, `changed_1_5x.csv`, `changed_2_0x.csv`, & `topChanges`!
            with (res_dir / base["jobId"] / Path(p_pre["files"]["dataB"]).name).open("r", encoding="utf-8") as fh_b:
                mech_full = {r["Gene_Symbol"]: r["mechanism_class"] for r in csv.DictReader(fh_b)}
            with (res_dir / base["jobId"] / Path(p_pre["files"]["changed1_5x"]).name).open("r", encoding="utf-8") as fh_15:
                for r15 in csv.DictReader(fh_15):
                    self.assertEqual(r15["mechanism_class"], mech_full[r15["Gene_Symbol"]])
            for r_top in p_pre["topChanges"]:
                self.assertEqual(r_top["mechanism_class"], mech_full[r_top["Gene_Symbol"]])

    def test_r13_04_isomir_utr_sequence_scan_duplicate_transcript_id_invariance_and_unknown_share_range(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r13_db(root)
            res_dir = root / "r13_04"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500000\nhsa-miR-125b-5p,500000\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_dir,
            )
            # `hsa-miR-synth411-5p.2` 8mer = `GGUCUACA`
            same_utr = f"{'C' * 50}GGUCUACA{'C' * 50}"
            results_by_n: dict[int, tuple[dict, list[str]]] = {}
            for n_ids in (1, 2, 4):
                fasta_txt = "".join(f">CANON_411_GENE|ENST_DUP_{k}.1\n{same_utr}\n" for k in range(1, n_ids + 1))
                fasta_txt += f">MIR125_T01|ENST_OTHER.1\n{'C' * 40}GGUCUACA{'C' * 40}\n"
                iso_res = analysis_mod.run_option_isomir(
                    db,
                    {
                        "jobId": base["jobId"],
                        "originalMirna": "hsa-miR-synth411-5p.1",
                        "isomirA": "hsa-miR-synth411-5p.2",
                        "isomirAPercent": 50,
                        "isomirCandidateMode": "utr_sequence_scan",
                        "utrSequencesText": fasta_txt,
                        "panelGenes": ["CANON_411_GENE"],
                    },
                    res_dir,
                )
                with (res_dir / base["jobId"] / Path(iso_res["geneComparisonFile"]).name).open("r", encoding="utf-8") as fh:
                    rows = list(csv.DictReader(fh))
                row_c = next(r for r in rows if r["Gene_Symbol"] == "CANON_411_GENE")
                rank_order = [r["Gene_Symbol"] for r in rows]
                results_by_n[n_ids] = (row_c, rank_order)

            ref_row, ref_order = results_by_n[1]
            self.assertEqual(int(ref_row["distinct_utr_sequence_count"]), 1)
            self.assertEqual(int(results_by_n[4][0]["collapsed_duplicate_transcript_count"]), 3)
            for n_chk in (2, 4):
                r_chk, ord_chk = results_by_n[n_chk]
                self.assertEqual(ord_chk, ref_order)
                for k_col in (
                    "canonical_only_bound_ago2_per_mrna",
                    "isomir_a_only_bound_ago2_per_mrna",
                    "canonical_only_predicted_log2fc",
                    "isomir_a_only_predicted_log2fc",
                    "selectivity_delta_log2fc_isomir_minus_canonical",
                ):
                    self.assertAlmostEqual(float(r_chk[k_col]), float(ref_row[k_col]), places=12)

            # Distinct 3'UTR sequences (proximal without 8mer vs distal with 8mer) without explicit shares:
            # Must report `unknown_shares_admissible_range` and span from distal selectivity (< -0.10) to 0.0!
            prox_utr = "C" * 80
            dist_utr = same_utr
            iso_multi = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "utr_sequence_scan",
                    "utrSequencesText": (
                        f">CANON_411_GENE|ENST_PROX.1\n{prox_utr}\n"
                        f">CANON_411_GENE|ENST_DIST_A.1\n{dist_utr}\n"
                        f">CANON_411_GENE|ENST_DIST_B.1\n{dist_utr}\n"
                        f">MIR125_T01|ENST_OTHER.1\n{'C' * 40}GGUCUACA{'C' * 40}\n"
                    ),
                    "panelGenes": ["CANON_411_GENE"],
                },
                res_dir,
            )
            rm = next(r for r in iso_multi["panelGeneComparison"] if r["Gene_Symbol"] == "CANON_411_GENE")
            self.assertEqual(rm["distinct_utr_sequence_count"], 2)
            self.assertEqual(rm["collapsed_duplicate_transcript_count"], 1)
            self.assertEqual(rm["utr_isoform_share_status"], "unknown_shares_admissible_range")
            self.assertAlmostEqual(
                float(rm["min_selectivity_delta_log2fc_isomir_minus_canonical"]),
                float(ref_row["selectivity_delta_log2fc_isomir_minus_canonical"]),
                places=5,
            )
            self.assertAlmostEqual(float(rm["max_selectivity_delta_log2fc_isomir_minus_canonical"]), 0.0, places=5)

    def test_r13_05_reverse_mirage_se_observed_subspace_invariance_and_signed_directional_gate(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r13_db(root)
            res_dir = root / "r13_05"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,600\nhsa-let-7a-5p,400\nhsa-miR-140-5p,200\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_dir,
            )
            all_genes = sorted(analysis_mod.load_analysis_state(res_dir, base["jobId"])["baselineTpm"].keys())
            mir125_targets = sorted(g for g in all_genes if g.startswith("MIR125_T"))
            self.assertEqual(len(mir125_targets), 7)
            se_obs_4 = set(mir125_targets[:4])
            se_miss_3 = set(mir125_targets[4:])
            rng = random.Random(20261125)
            bg_lfc = {g: rng.gauss(0.0, 0.02) for g in all_genes if g not in mir125_targets}

            # Reviewer Counterexample 5: 4 SE-observed targets fixed at -0.60 (SE=0.06), 3 SE-missing targets varied
            # across +0.60, +0.80, +1.00, +25.00! Population Z, q, SE-observed mean shift, concordant count, and
            # `is_significant` MUST BE 100% IDENTICAL across all 4 settings!
            snapshots: list[dict] = []
            desc_shifts: list[float] = []
            for miss_val in (0.60, 0.80, 1.00, 25.00):
                lines = ["Gene_Symbol,log2FC,lfcSE"]
                for g in all_genes:
                    if g in se_obs_4:
                        lines.append(f"{g},-0.600000,0.06")
                    elif g in se_miss_3:
                        lines.append(f"{g},{miss_val:.6f},")
                    else:
                        lines.append(f"{g},{bg_lfc[g]:.6f},0.06")
                rev = analysis_mod.run_option_reverse_mirage(
                    db,
                    {"jobId": base["jobId"], "observedEffectText": "\n".join(lines)},
                    res_dir,
                )
                with (res_dir / base["jobId"] / Path(rev["allHypothesesFile"]).name).open("r", encoding="utf-8") as fh:
                    row_gain = next(
                        r for r in csv.DictReader(fh)
                        if r["seed_family"] == "miR-125-5p" and r["hypothesis_direction"] == "gain_of_function"
                    )
                snapshots.append(row_gain)
                desc_shifts.append(float(row_gain["all_targets_descriptive_mean_shift_log2fc"]))

            ref0 = snapshots[0]
            self.assertEqual(ref0["is_significant"], "True")
            self.assertLess(float(ref0["se_observed_mean_target_shift_log2fc"]), -0.55)
            self.assertEqual(int(ref0["se_observed_concordant_targets"]), 4)
            for snap in snapshots[1:]:
                for inv_col in (
                    "population_z_score",
                    "analytic_p_value",
                    "analytic_q_value",
                    "se_observed_mean_target_shift_log2fc",
                    "mean_target_shift_log2fc",
                    "se_observed_concordant_targets",
                    "target_shift_significant",
                    "is_significant",
                ):
                    self.assertEqual(snap[inv_col], ref0[inv_col])
            # Whole-profile descriptive mean shift moves monotonically from negative (< 0) to positive (> +0.08):
            self.assertLess(desc_shifts[0], 0.0)
            self.assertGreater(desc_shifts[2], 0.08)

            # Signed directional gate: positive shift on `gain_of_function` MUST NEVER be marked significant!
            lines_pos = ["Gene_Symbol,log2FC,lfcSE"]
            for g in all_genes:
                lines_pos.append(f"{g},{0.60 if g in mir125_targets else bg_lfc[g]:.6f},0.06")
            rev_pos = analysis_mod.run_option_reverse_mirage(
                db, {"jobId": base["jobId"], "observedEffectText": "\n".join(lines_pos)}, res_dir
            )
            with (res_dir / base["jobId"] / Path(rev_pos["allHypothesesFile"]).name).open("r", encoding="utf-8") as fh:
                rows_pos = list(csv.DictReader(fh))
                rg_pos = next(
                    r for r in rows_pos
                    if r["seed_family"] == "miR-125-5p" and r["hypothesis_direction"] == "gain_of_function"
                )
                rl_pos = next(
                    r for r in rows_pos
                    if r["seed_family"] == "miR-125-5p" and r["hypothesis_direction"] == "loss_of_function"
                )
            self.assertEqual(rg_pos["is_significant"], "False")
            self.assertEqual(rl_pos["is_significant"], "True")

    def test_r13_06_masked_target_mirnas_nested_monotonicity_uniform_efficacy_and_coupled_steady_state_kinetics(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r13_db(root)
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                pid = int(conn.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])
                raw_w = {"hsa-miR-125b-5p": 600.0, "hsa-let-7a-5p": 400.0, "hsa-miR-140-5p": 200.0}
                cal_w = analysis_mod.calibrate_mirna_weights_for_ago2(conn, raw_w, "calibrated")

                # (A) `maskedTargetMirnas` keeps guide ID, 5'-nt bias, and w^0.72 calibrated AGO2 loading 100% invariant!
                sim_full = analysis_mod.simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights=cal_w,
                    max_mirna_molecules=12000,
                    max_mrna_molecules=250000,
                    active_mirna_fraction=0.5,
                    repression_strength=0.8,
                    raw_mirna_weights=raw_w,
                    matching_mode="continuous_langmuir",
                )
                sim_mask = analysis_mod.simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights=cal_w,
                    max_mirna_molecules=12000,
                    max_mrna_molecules=250000,
                    active_mirna_fraction=0.5,
                    repression_strength=0.8,
                    raw_mirna_weights=raw_w,
                    matching_mode="continuous_langmuir",
                    masked_target_mirnas={"hsa-let-7a-5p"},
                )
                for m_k in raw_w:
                    self.assertAlmostEqual(
                        float(sim_mask["per_guide_equilibrium"][m_k]["loadedAgo2PerMrna"]),
                        float(sim_full["per_guide_equilibrium"][m_k]["loadedAgo2PerMrna"]),
                        places=12,
                    )
                self.assertEqual(float(sim_mask["per_guide_equilibrium"]["hsa-let-7a-5p"]["boundAgo2PerMrna"]), 0.0)
                self.assertGreater(float(sim_full["per_guide_equilibrium"]["hsa-let-7a-5p"]["boundAgo2PerMrna"]), 0.0)

                # (B) `postBindingEfficacyMode="uniform_constant"` preserves exact site occupancy while changing post-binding survival!
                sim_uni = analysis_mod.simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights=cal_w,
                    max_mirna_molecules=12000,
                    max_mrna_molecules=250000,
                    active_mirna_fraction=0.5,
                    repression_strength=0.8,
                    raw_mirna_weights=raw_w,
                    matching_mode="continuous_langmuir",
                    post_binding_efficacy_mode="uniform_constant",
                )
                self.assertAlmostEqual(
                    float(sim_uni["bound_ago2_by_gene"]["MIR125_T01"]),
                    float(sim_full["bound_ago2_by_gene"]["MIR125_T01"]),
                    places=12,
                )
                self.assertNotAlmostEqual(
                    float(sim_uni["survival_factor"]["MIR125_T01"]),
                    float(sim_full["survival_factor"]["MIR125_T01"]),
                    places=4,
                )

                # (C) `coupled_steady_state_kinetic` updates high-TPM target concentration `m_g = m_g^(0) * S_g(theta)` in mass conservation:
                hi_tpm = {"MIR125_T01": 500_000.0, "BG_R11_001": 500_000.0}
                sim_ss_fixed = analysis_mod.simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights={"hsa-miR-125b-5p": 1000.0},
                    max_mirna_molecules=120_000,
                    max_mrna_molecules=250_000,
                    active_mirna_fraction=0.8,
                    repression_strength=0.8,
                    baseline_tpm=hi_tpm,
                    matching_mode="continuous_langmuir",
                    continuous_survival_formula="steady_state_kinetic_rate",
                )
                sim_ss_coupled = analysis_mod.simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights={"hsa-miR-125b-5p": 1000.0},
                    max_mirna_molecules=120_000,
                    max_mrna_molecules=250_000,
                    active_mirna_fraction=0.8,
                    repression_strength=0.8,
                    baseline_tpm=hi_tpm,
                    matching_mode="continuous_langmuir",
                    continuous_survival_formula="coupled_steady_state_kinetic",
                )
                self.assertTrue(sim_ss_coupled["matching_diagnostics"]["massConservationConverged"])
                self.assertLessEqual(
                    float(sim_ss_coupled["matching_diagnostics"]["massConservationMaxError"]),
                    1e-12,
                )
                # Degrading 500,000-TPM MIR125_T1 reduces steady-state mRNA concentration, releasing more free guide:
                self.assertGreater(
                    float(sim_ss_coupled["per_guide_equilibrium"]["hsa-miR-125b-5p"]["freeAgo2PerMrna"]),
                    float(sim_ss_fixed["per_guide_equilibrium"]["hsa-miR-125b-5p"]["freeAgo2PerMrna"]) + 0.01,
                )
            finally:
                conn.close()


class Round14V1110ScientificRegressionTests(unittest.TestCase):
    """
    Round-14 (v1.11.0) end-to-end regression suite covering all analytical counterexamples
    and statistical/mechanistic invariants from the v1.10.0 expert review:
      1) Symmetric Data A / Data B model-config recomputation (`no_change -> 0.0` under
         `postBindingEfficacyMode`, `maskedTargetMirnas`, and `continuousSurvivalFormula`
         overrides) and `< 1e-12` parity between batch scans (`doseRangeStability`,
         `dose_response`, `stoichiometry_sensitivity`) and standalone jobs
      2) Coupled steady-state kinetic (`coupled_steady_state_kinetic`) non-overlapping
         2-site `[0.58, 0.64]` sign flip enclosed by 1D Krawczyk interval BnB
         (`exact_coupled_kinetic_krawczyk_bnb_1d`) + separated outer vs achieved bounds
         and separated `isoform_sign_status` vs `isoform_candidate_1_5x_status`
      3) Sequence-verified UTR exon retention (`0%` DB-motif transcript + `100%` equal-length
         motif-free ALE -> `0.0` in `db_plus_utr_sequence_scan`), corroborated DB+FASTA site
         merging into 1 site, and explicit guarantees across `12` vs `13` unknown-share genes
      4) Post-perturbation AGO2-IP denominator preservation when baseline lacks outside-panel
         guides (`8%` not `40%`) or when `80` unannotated guide reads enter (`dict == CSV`),
         contradictory input rejection, and replicate variance status reporting
      5) Non-binding sibling guide (`hsa-miR-125a-5p` on `LET7_BYST_01`) strictly `0.0`
         attribution under capacity-feasible isolated counterfactuals (`<= 100%` capacity)
         + `permAlpha005Attainable` exposure in Reverse MiRAGE
      6) Independent verification of BOTH AGO2 mass conservation (`<= 1e-13`) and mRNA
         steady-state fixed-point residual (`<= 1e-12`), baseline `M_A` calibration, and
         isoform-selective survival ratio (`M_{g,c}^(B) = M_{g,c}^(A) S_{g,c}^(B) / S_{g,c}^(A)`)
    """

    def _build_r14_db(self, root: Path) -> Path:
        db = Round11V180ScientificRegressionTests()._build_r11_db(root)
        conn = sqlite3.connect(db)
        try:
            # Add sibling guide `hsa-miR-125a-5p` in `miR-125-5p` family (binds miR-125 targets, ZERO sites on `LET7_BYST_*`)
            add_mirna(conn, "hsa-miR-125a-5p", "UCCCUGAGACCCUUUAACCUGUGA", ["miR-125a-5p"])
            add_family(conn, "hsa-miR-125a-5p", "miR-125-5p")
            for idx_t in range(1, 8):
                gn = f"MIR125_T{idx_t:02d}"
                add_guide_binding_site(
                    conn, "hsa-miR-125a-5p", "miR-125-5p", gn, f"ENST_{gn}.1", 150, 157, "8mer", -0.56, -0.56, 1.0, -4.75
                )

            # Non-overlapping 2-site gene (`100-107` for `miR-140-5p`, `250-257` for `miR-125-5p`, >140 nt apart) for Item 2:
            add_prediction(conn, "miR-140-5p", "KINETIC_NONOVERLAP_2SITE", -0.36, 90, 1, "ENST_KNO2.1", "7mer-m8", "100-107", 1.0)
            add_prediction(conn, "miR-125-5p", "KINETIC_NONOVERLAP_2SITE", -0.62, 99, 1, "ENST_KNO2.1", "8mer", "250-257", 1.0)
            add_binding_site(conn, "miR-140-5p", "KINETIC_NONOVERLAP_2SITE", "ENST_KNO2.1", 100, 107, "7mer-m8", -0.36, -0.36, 1.0, -3.55)
            add_binding_site(conn, "miR-125-5p", "KINETIC_NONOVERLAP_2SITE", "ENST_KNO2.1", 250, 257, "8mer", -0.62, -0.62, 1.0, -5.20)
            add_guide_binding_site(conn, "hsa-miR-140-5p", "miR-140-5p", "KINETIC_NONOVERLAP_2SITE", "ENST_KNO2.1", 100, 107, "7mer-m8", -0.36, -0.36, 1.0, -3.55)
            add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", "KINETIC_NONOVERLAP_2SITE", "ENST_KNO2.1", 250, 257, "8mer", -0.62, -0.62, 1.0, -5.20)

            pid = int(conn.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])
            conn.execute(
                "INSERT OR REPLACE INTO mrna_expression (profile_id, gene_symbol, tpm) VALUES (?, ?, ?)",
                (pid, "KINETIC_NONOVERLAP_2SITE", 120.0),
            )
            conn.commit()
        finally:
            conn.close()
        return db

    def test_r14_01_symmetric_model_config_override_zero_no_change_and_exact_batch_scan_parity(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r14_db(root)
            res_dir = root / "r14_01"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,600\nhsa-let-7a-5p,400\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_dir,
            )
            self.assertIn("effectiveModelConfigHash", base)

            # Counterexample 1A: `effect="no_change"` with Step 2 model overrides MUST yield identically 0.0 on EVERY gene!
            for ov_payload in (
                {"postBindingEfficacyMode": "uniform_constant"},
                {"maskedTargetMirnas": ["hsa-miR-125b-5p"]},
                {"continuousSurvivalFormula": "coupled_steady_state_kinetic"},
            ):
                p_nc = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {
                        "jobId": base["jobId"],
                        "mirna": "hsa-miR-125b-5p",
                        "effect": "no_change",
                        "tfCascadeMode": "off",
                        **ov_payload,
                    },
                    res_dir,
                )
                self.assertTrue(p_nc["baselineRecomputedForModelOverride"])
                self.assertEqual(p_nc["summary"]["changed1_5x"], 0)
                self.assertEqual(p_nc["summary"]["moleculeChangedGenes"], 0)
                with (res_dir / base["jobId"] / Path(p_nc["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    max_abs = max(abs(float(r["log2_fold_change"])) for r in csv.DictReader(fh))
                self.assertEqual(max_abs, 0.0)

            # Counterexample 1B: `Data A` created WITH `maskedTargetMirnas=["hsa-miR-125b-5p"]` ->
            # both standalone jobs at `5, 10, 15, 25, 35, 50%` AND automatic `dose_range_stability` MUST give `[0.0, 0.0]` on `MIR125_T07`!
            res_mask_dir = root / "r14_01_mask"
            base_masked = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,600\nhsa-let-7a-5p,400\n",
                    "maskedTargetMirnas": ["hsa-miR-125b-5p"],
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_mask_dir,
            )
            p_m25 = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": base_masked["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "mimic_25pct",
                    "tfCascadeMode": "off",
                    "evaluateDoseStability": True,
                    "doseGridShares": [0.05, 0.15, 0.25, 0.35, 0.50],
                },
                res_mask_dir,
            )
            with (res_mask_dir / base_masked["jobId"] / Path(p_m25["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                rows_m25 = {r["Gene_Symbol"]: r for r in csv.DictReader(fh)}
            self.assertEqual(float(rows_m25["MIR125_T07"]["log2_fold_change"]), 0.0)
            self.assertEqual(float(rows_m25["MIR125_T07"]["dose_min_log2fc"]), 0.0)
            self.assertEqual(float(rows_m25["MIR125_T07"]["dose_max_log2fc"]), 0.0)

            # Exact parity between batch `dose_range_stability` and standalone jobs under `postBindingEfficacyMode="uniform_constant"`:
            p_uni_25 = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "mimic_25pct",
                    "tfCascadeMode": "off",
                    "postBindingEfficacyMode": "uniform_constant",
                    "evaluateDoseStability": True,
                    "doseGridShares": [0.05, 0.15, 0.25, 0.35, 0.50],
                },
                res_dir,
            )
            with (res_dir / base["jobId"] / Path(p_uni_25["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                rows_uni_batch = {r["Gene_Symbol"]: r for r in csv.DictReader(fh)}
            standalone_by_dose: dict[str, list[float]] = {g: [] for g in rows_uni_batch}
            for eff_code in ("mimic_5pct", "mimic_15pct", "mimic_25pct", "mimic_35pct", "mimic_50pct"):
                p_st = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {
                        "jobId": base["jobId"],
                        "mirna": "hsa-miR-125b-5p",
                        "effect": eff_code,
                        "tfCascadeMode": "off",
                        "postBindingEfficacyMode": "uniform_constant",
                        "evaluateDoseStability": False,
                    },
                    res_dir,
                )
                with (res_dir / base["jobId"] / Path(p_st["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    for r_st in csv.DictReader(fh):
                        standalone_by_dose[r_st["Gene_Symbol"]].append(float(r_st["log2_fold_change"]))
            for g_chk, vals_st in standalone_by_dose.items():
                self.assertAlmostEqual(float(rows_uni_batch[g_chk]["dose_min_log2fc"]), min(vals_st), places=6)
                self.assertAlmostEqual(float(rows_uni_batch[g_chk]["dose_max_log2fc"]), max(vals_st), places=6)

            # Stoichiometry sensitivity `no_change` with override MUST also be identically zero across all ratios,
            # AND `evalConditionGeneLog2FC` with override must match standalone perturbation gene-by-gene:
            st_nc = analysis_mod.run_option_stoichiometry_sensitivity(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "no_change",
                    "tfCascadeMode": "off",
                    "postBindingEfficacyMode": "uniform_constant",
                },
                res_dir,
            )
            for r_st_row in st_nc["stoichiometryRatioSweep"]:
                self.assertEqual(r_st_row["changed1_5x"], 0)
                self.assertEqual(r_st_row["medianDirectLog2FC"], 0.0)
            for _g_st, v_st in st_nc["evalConditionGeneLog2FC"].items():
                self.assertAlmostEqual(float(v_st), 0.0, places=8)

    def test_r14_02_coupled_steady_state_kinetic_non_overlapping_2site_krawczyk_sign_flip_and_status_separation(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r14_db(root)
            res_dir = root / "r14_02"
            # Non-overlapping sites (`100-107` miR-140-5p, `250-257` miR-125b-5p) with retentions `[0.58, 0.64]` (`p_11 in [0.22, 0.58]`):
            # High TPM (`450,000`) ensures surviving mRNA feeds back into free guides under `coupled_steady_state_kinetic`.
            base_tpm_str = "Gene_Symbol,TPM\nKINETIC_NONOVERLAP_2SITE,450000.0\nMIR125_T01,250000.0\nBG_R11_001,300000.0\n"
            mir_txt = "miRNA,expression\nhsa-miR-125b-5p,850\nhsa-let-7a-5p,150\n"

            for cal_mode, cs_val, lk_val in (
                ("unrepressed_input", -0.412, -3.96),
                ("baseline_calibrated", -0.420, -4.02),
            ):
                conn = sqlite3.connect(db)
                try:
                    conn.execute("DELETE FROM target_prediction WHERE gene_symbol = 'KINETIC_NONOVERLAP_2SITE'")
                    conn.execute("DELETE FROM target_binding_site WHERE gene_symbol = 'KINETIC_NONOVERLAP_2SITE'")
                    conn.execute("DELETE FROM target_guide_binding_site WHERE gene_symbol = 'KINETIC_NONOVERLAP_2SITE'")
                    add_prediction(conn, "miR-140-5p", "KINETIC_NONOVERLAP_2SITE", cs_val, 85, 1, "ENST_KNO2.1", "7mer-m8", "100-107", 1.0)
                    add_prediction(conn, "miR-125-5p", "KINETIC_NONOVERLAP_2SITE", -0.78, 99, 1, "ENST_KNO2.1", "8mer", "250-257", 1.0)
                    add_binding_site(conn, "miR-140-5p", "KINETIC_NONOVERLAP_2SITE", "ENST_KNO2.1", 100, 107, "7mer-m8", cs_val, cs_val, 1.0, lk_val)
                    add_binding_site(conn, "miR-125-5p", "KINETIC_NONOVERLAP_2SITE", "ENST_KNO2.1", 250, 257, "8mer", -0.78, -0.78, 1.0, -6.20)
                    add_guide_binding_site(conn, "hsa-miR-140-5p", "miR-140-5p", "KINETIC_NONOVERLAP_2SITE", "ENST_KNO2.1", 100, 107, "7mer-m8", cs_val, cs_val, 1.0, lk_val)
                    add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", "KINETIC_NONOVERLAP_2SITE", "ENST_KNO2.1", 250, 257, "8mer", -0.78, -0.78, 1.0, -6.20)
                    conn.commit()
                finally:
                    conn.close()

                def _eval_explicit_p11(p11_val: float) -> float:
                    u0, u1 = 0.58, 0.64
                    prof_g = [
                        {"transcriptId": "TX_00", "utrLengthNt": 400, "expressionShare": round(1.0 - u0 - u1 + p11_val, 8), "isoformType": "ale", "siteCoordinates": []},
                        {"transcriptId": "TX_10", "utrLengthNt": 400, "expressionShare": round(u0 - p11_val, 8), "isoformType": "ale", "siteCoordinates": ["100-107"]},
                        {"transcriptId": "TX_01", "utrLengthNt": 400, "expressionShare": round(u1 - p11_val, 8), "isoformType": "ale", "siteCoordinates": ["250-257"]},
                        {"transcriptId": "TX_11", "utrLengthNt": 400, "expressionShare": round(p11_val, 8), "isoformType": "ale", "siteCoordinates": ["100-107", "250-257"]},
                    ]
                    prof_g = [e for e in prof_g if float(e["expressionShare"]) > 1e-12]
                    sub_dir = res_dir / f"exp_{cal_mode}_{p11_val:.3f}"
                    b_e = analysis_mod.run_analysis(
                        db,
                        {
                            "tissue": "liver",
                            "condition": "normal",
                            "inputType": "ngs",
                            "dataUseAcknowledged": True,
                            "pastedText": mir_txt,
                            "baselineRnaText": base_tpm_str,
                            "utrIsoformProfiles": {"KINETIC_NONOVERLAP_2SITE": prof_g},
                            "options": {
                                "matchingMode": "continuous_langmuir",
                                "continuousSurvivalFormula": "coupled_steady_state_kinetic",
                                "coupledKineticCalibrationMode": cal_mode,
                                "activeMirnaFraction": 0.8,
                            },
                        },
                        sub_dir,
                    )
                    p_e = analysis_mod.run_option_mirna_perturbation(
                        db,
                        {"jobId": b_e["jobId"], "mirna": "hsa-miR-140-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                        sub_dir,
                    )
                    with (sub_dir / b_e["jobId"] / Path(p_e["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                        return float(next(r["log2_fold_change"] for r in csv.DictReader(fh) if r["Gene_Symbol"] == "KINETIC_NONOVERLAP_2SITE"))

                v022 = _eval_explicit_p11(0.22)
                v028 = _eval_explicit_p11(0.28)
                v058 = _eval_explicit_p11(0.58)
                self.assertLess(v022, -5e-5)
                self.assertLess(v028, -5e-5)
                self.assertGreater(v058, 5e-5)

                sub_unk = res_dir / f"unk_{cal_mode}"
                b_u = analysis_mod.run_analysis(
                    db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": mir_txt,
                        "baselineRnaText": base_tpm_str,
                        "siteIsoformRatios": {"KINETIC_NONOVERLAP_2SITE": {"100-107": 0.58, "250-257": 0.64}},
                        "options": {
                            "matchingMode": "continuous_langmuir",
                            "continuousSurvivalFormula": "coupled_steady_state_kinetic",
                            "coupledKineticCalibrationMode": cal_mode,
                            "activeMirnaFraction": 0.8,
                        },
                    },
                    sub_unk,
                )
                p_u = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {"jobId": b_u["jobId"], "mirna": "hsa-miR-140-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                    sub_unk,
                )
                with (sub_unk / b_u["jobId"] / Path(p_u["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    r_k = next(r for r in csv.DictReader(fh) if r["Gene_Symbol"] == "KINETIC_NONOVERLAP_2SITE")
                self.assertEqual(r_k["isoform_bound_guarantee"], "exact_coupled_kinetic_krawczyk_bnb_1d")
                out_lo = float(r_k["isoform_outer_min_log2fc"])
                out_hi = float(r_k["isoform_outer_max_log2fc"])
                ach_lo = float(r_k["isoform_achieved_min_log2fc"])
                ach_hi = float(r_k["isoform_achieved_max_log2fc"])
                for v_exp in (v022, v028, v058):
                    self.assertLessEqual(out_lo, v_exp + 1e-6)
                    self.assertGreaterEqual(out_hi, v_exp - 1e-6)
                self.assertLess(ach_lo, -5e-5)
                self.assertGreater(ach_hi, 5e-5)
                self.assertEqual(r_k["isoform_sign_status"], "sign_flip_confirmed")
                self.assertEqual(r_k["isoform_direction_robust"], "False")
                self.assertEqual(r_k["isoform_candidate_inclusion_robust"], "False")
                self.assertEqual(r_k["isoform_candidate_1_5x_status"], "robustly_excluded_1_5x")
                self.assertEqual(r_k["isoform_threshold_1_5x_robust"], "True")

    def test_r14_03_db_plus_utr_scan_zero_share_exon_isolation_corroboration_and_12_vs_13_unknown_share_boundary(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r14_db(root)
            res_dir = root / "r14_03"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500000\nhsa-miR-125b-5p,500000\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_dir,
            )
            # `CANON_411_GENE` has DB 8mer at `80-87` on `ENST_C411.1` for `hsa-miR-synth411-5p.1` (8mer motif = `GUCUACUA`).
            # Construct equal-length (`140 nt`) Transcript A (`0%`, carries `GUCUACUA` at `80-87`) + Transcript B (`100%`, motif-free ALE `'C'*140`)!
            utr_a_motif = f"{'C' * 79}GUCUACUA{'C' * 53}"
            utr_b_motif_free = "C" * 140
            self.assertEqual(len(utr_a_motif), len(utr_b_motif_free))

            for mode_chk in ("utr_sequence_scan", "db_plus_utr_sequence_scan"):
                iso_0_100 = analysis_mod.run_option_isomir(
                    db,
                    {
                        "jobId": base["jobId"],
                        "originalMirna": "hsa-miR-synth411-5p.1",
                        "isomirA": "hsa-miR-synth411-5p.2",
                        "isomirAPercent": 50,
                        "isomirCandidateMode": mode_chk,
                        "utrSequencesText": (
                            f">CANON_411_GENE|ENST_C411.1\n{utr_a_motif}\n"
                            f">CANON_411_GENE|ENST_C411_ALE.1\n{utr_b_motif_free}\n"
                            f">DENOVO_ISOMIR_UTR_GENE|ENST_DN.1\n{'C' * 40}GGUCUACA{'C' * 40}\n"
                        ),
                        "utrIsoformProfiles": {
                            "CANON_411_GENE": [
                                {"transcriptId": "ENST_C411.1", "utrLengthNt": 140, "expressionShare": 0.0, "isoformType": "ale"},
                                {"transcriptId": "ENST_C411_ALE.1", "utrLengthNt": 140, "expressionShare": 1.0, "isoformType": "ale"},
                            ]
                        },
                        "panelGenes": ["CANON_411_GENE"],
                    },
                    res_dir,
                )
                rc_0 = next(r for r in iso_0_100["panelGeneComparison"] if r["Gene_Symbol"] == "CANON_411_GENE")
                self.assertEqual(float(rc_0["canonical_only_bound_ago2_per_mrna"]), 0.0, msg=f"Leaked site in {mode_chk}")
                self.assertEqual(float(rc_0["canonical_only_predicted_log2fc"]), 0.0, msg=f"Leaked repression in {mode_chk}")

            # Counterexample 3B: When `ENST_C411.1` has `100%` share, `db_plus_utr_sequence_scan` merges the corroborated site
            # into ONE physical site (`addedSiteCount == 0`, `corroboratedDbSiteCount == 1`) rather than doubling occupancy!
            iso_db_only = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_experimental",
                    "experimentalSites": [{"mirna": "hsa-miR-synth411-5p.2", "gene": "DENOVO_ISOMIR_UTR_GENE", "utrStart": 41, "utrEnd": 48, "siteType": "8mer"}],
                    "panelGenes": ["CANON_411_GENE"],
                },
                res_dir,
            )
            iso_corrob = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_utr_sequence_scan",
                    "utrSequencesText": f">CANON_411_GENE|ENST_C411.1\n{utr_a_motif}\n",
                    "panelGenes": ["CANON_411_GENE"],
                },
                res_dir,
            )
            sc_orig_info = iso_corrob["utrSequenceScanSummary"]["scannedSitesByIsoform"]["hsa-miR-synth411-5p.1"]
            self.assertEqual(int(sc_orig_info["addedSiteCount"]), 0)
            self.assertEqual(int(sc_orig_info["corroboratedDbSiteCount"]), 1)
            rc_cor = next(r for r in iso_corrob["panelGeneComparison"] if r["Gene_Symbol"] == "CANON_411_GENE")
            rc_dbo = next(r for r in iso_db_only["panelGeneComparison"] if r["Gene_Symbol"] == "CANON_411_GENE")
            self.assertEqual(rc_cor["canonical_evidence_tier"], "reference_db+utr_sequence_scan_corroborated")
            self.assertAlmostEqual(
                float(rc_cor["canonical_only_bound_ago2_per_mrna"]),
                float(rc_dbo["canonical_only_bound_ago2_per_mrna"]),
                places=5,
            )

            # Counterexample 3C: `12` vs `13` unknown-share multi-UTR genes must report explicit guarantee labels & `"unresolved"` direction status
            for n_unk, exp_guar in (
                (12, "coupled_single_gene_simplex_plus_joint_pool_extremes"),
                (13, "conditional_simplex_vertices_plus_joint_pool_extremes"),
            ):
                fasta_blocks: list[str] = []
                for idx_bg in range(1, n_unk + 1):
                    gn_bg = f"BG_R11_{idx_bg:03d}"
                    fasta_blocks.append(f">{gn_bg}|TX_PROX_{idx_bg}.1\n{'C' * 80}\n")
                    fasta_blocks.append(f">{gn_bg}|TX_DIST_{idx_bg}.1\n{'C' * 40}GGUCUACA{'C' * 40}\n")
                iso_n = analysis_mod.run_option_isomir(
                    db,
                    {
                        "jobId": base["jobId"],
                        "originalMirna": "hsa-miR-synth411-5p.1",
                        "isomirA": "hsa-miR-synth411-5p.2",
                        "isomirAPercent": 50,
                        "isomirCandidateMode": "utr_sequence_scan",
                        "utrSequencesText": "".join(fasta_blocks),
                        "panelGenes": ["BG_R11_001"],
                    },
                    res_dir,
                )
                r_b1 = next(r for r in iso_n["panelGeneComparison"] if r["Gene_Symbol"] == "BG_R11_001")
                self.assertEqual(r_b1["utr_isoform_share_bound_guarantee"], exp_guar)
                self.assertEqual(r_b1["selectivity_direction_status"], "unresolved")
                self.assertLess(float(r_b1["min_selectivity_delta_log2fc_isomir_minus_canonical"]), -0.05)
                self.assertGreaterEqual(float(r_b1["max_selectivity_delta_log2fc_isomir_minus_canonical"]), -1e-6)

    def test_r14_04_post_ago2_ip_outside_panel_and_unannotated_denominator_dict_csv_parity_and_contradiction_guard(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r14_db(root)
            res_dir = root / "r14_04"
            # Baseline has ONLY the 2 panel guides (zero named outside-panel guides in Data A!)
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ago2_ip",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,50\nhsa-let-7a-5p,50\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                res_dir,
            )

            # Counterexample 4A: Partial panel representing 20% of loaded AGO2 (`400:600` inside panel -> true share `0.20 * 0.40 = 0.08`, NOT `0.40`!)
            for post_spec in (
                {
                    "sampleId": "PARTIAL_DICT_20PCT",
                    "replicateCount": 3,
                    "denominatorScope": "targeted_partial_panel",
                    "observedPanelLoadedShare": 0.20,
                    "guideCounts": {"hsa-miR-125b-5p": 400.0, "hsa-let-7a-5p": 600.0},
                },
                {
                    "sampleId": "PARTIAL_CSV_20PCT",
                    "replicateCount": 3,
                    "denominatorScope": "targeted_partial_panel",
                    "observedPanelLoadedShare": 0.20,
                    "csvText": "miRNA,reads\nhsa-miR-125b-5p,400\nhsa-let-7a-5p,600\n",
                },
            ):
                p_part = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {"jobId": base["jobId"], "mirna": "hsa-miR-125b-5p", "effect": "mimic_25pct", "tfCascadeMode": "off", "postPerturbationAgo2Ip": post_spec},
                    res_dir,
                )
                prov_p = p_part["perturbationRealization"]["postPerturbationAgo2IpProvenance"]
                self.assertAlmostEqual(float(prov_p["observedPerturbedLoadedShare"]), 0.08, places=6)
                self.assertAlmostEqual(float(prov_p["outsidePanelLoadedShare"]), 0.80, places=6)
                self.assertAlmostEqual(float(p_part["perturbationRealization"]["perturbedGuideTotalLoadedShare"]), 0.08, places=5)
                self.assertEqual(prov_p["replicateUncertaintyStatus"], "summary_counts_only_between_replicate_variance_unestimated")

            # Uncalibrated partial panel without `observedPanelLoadedShare` MUST set `outsidePanelMassUnknown=True` even with 0 named outside baseline guides!
            p_unk_part = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "mimic_25pct",
                    "tfCascadeMode": "off",
                    "postPerturbationAgo2Ip": {
                        "sampleId": "PARTIAL_UNK",
                        "replicateCount": 1,
                        "denominatorScope": "targeted_partial_panel",
                        "guideCounts": {"hsa-miR-125b-5p": 400.0, "hsa-let-7a-5p": 600.0},
                    },
                },
                res_dir,
            )
            self.assertTrue(p_unk_part["perturbationRealization"]["postPerturbationAgo2IpProvenance"]["outsidePanelMassUnknown"])

            # Counterexample 4B: `all_sequenced_ago2_guides` with `8` + `12` annotated and `80` unannotated guide reads -> `8%` in BOTH dict and CSV!
            p_un_dict = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "mimic_25pct",
                    "tfCascadeMode": "off",
                    "postPerturbationAgo2Ip": {
                        "sampleId": "ALL_SEQ_DICT",
                        "replicateCount": 2,
                        "denominatorScope": "all_sequenced_ago2_guides",
                        "guideCounts": {"hsa-miR-125b-5p": 8.0, "hsa-let-7a-5p": 12.0, "novel-unannotated-guide-x": 80.0},
                        "replicateGuideCounts": [
                            {"hsa-miR-125b-5p": 7.0, "hsa-let-7a-5p": 13.0, "novel-unannotated-guide-x": 80.0},
                            {"hsa-miR-125b-5p": 9.0, "hsa-let-7a-5p": 11.0, "novel-unannotated-guide-x": 80.0},
                        ],
                    },
                },
                res_dir,
            )
            p_un_csv = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": base["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "mimic_25pct",
                    "tfCascadeMode": "off",
                    "postPerturbationAgo2Ip": {
                        "sampleId": "ALL_SEQ_CSV",
                        "replicateCount": 1,
                        "denominatorScope": "all_sequenced_ago2_guides",
                        "csvText": "miRNA,reads\nhsa-miR-125b-5p,8\nhsa-let-7a-5p,12\nnovel-unannotated-guide-x,80\n",
                    },
                },
                res_dir,
            )
            prov_d = p_un_dict["perturbationRealization"]["postPerturbationAgo2IpProvenance"]
            prov_c = p_un_csv["perturbationRealization"]["postPerturbationAgo2IpProvenance"]
            self.assertAlmostEqual(float(prov_d["observedPerturbedLoadedShare"]), 0.08, places=6)
            self.assertAlmostEqual(float(prov_c["observedPerturbedLoadedShare"]), 0.08, places=6)
            self.assertAlmostEqual(float(prov_d["unannotatedLoadedShare"]), 0.80, places=6)
            self.assertEqual(prov_d["replicateUncertaintyStatus"], "per_replicate_empirical_se_estimated")
            with (res_dir / base["jobId"] / Path(p_un_dict["files"]["dataB"]).name).open("r", encoding="utf-8") as fhd, (
                res_dir / base["jobId"] / Path(p_un_csv["files"]["dataB"]).name
            ).open("r", encoding="utf-8") as fhc:
                lfc_d = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(fhd)}
                lfc_c = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(fhc)}
            for gk in lfc_d:
                self.assertAlmostEqual(lfc_d[gk], lfc_c[gk], places=12)

            # Counterexample 4C: Contradictory count + scalar share MUST raise ValueError!
            with self.assertRaises(ValueError):
                analysis_mod.run_option_mirna_perturbation(
                    db,
                    {
                        "jobId": base["jobId"],
                        "mirna": "hsa-miR-125b-5p",
                        "effect": "mimic_25pct",
                        "tfCascadeMode": "off",
                        "postPerturbationAgo2Ip": {
                            "sampleId": "BAD_CONTRADICTION",
                            "replicateCount": 1,
                            "denominatorScope": "all_sequenced_ago2_guides",
                            "guideCounts": {"hsa-miR-125b-5p": 400.0, "hsa-let-7a-5p": 600.0},
                            "observedPerturbedLoadedShare": 0.10,
                        },
                    },
                    res_dir,
                )

    def test_r14_05_non_binding_sibling_guide_strictly_zero_attribution_and_reverse_perm_alpha005_flag(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r14_db(root)
            res_dir = root / "r14_05"
            # Baseline co-expresses `hsa-miR-125b-5p` (perturbed), `hsa-miR-125a-5p` (sibling), and `hsa-let-7a-5p` (other).
            # `LET7_BYST_01` has sites ONLY for `hsa-let-7a-5p` (ZERO binding path from `hsa-miR-125b-5p` or `hsa-miR-125a-5p`!).
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,300\nhsa-miR-125a-5p,300\nhsa-let-7a-5p,400\n",
                    "options": {"matchingMode": "loading_competition_only"},
                },
                res_dir,
            )
            for eff_test, exp_sign in (("mimic_35pct", 1), ("down_0_1x", -1)):
                p_res = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {
                        "jobId": base["jobId"],
                        "mirna": "hsa-miR-125b-5p",
                        "effect": eff_test,
                        "perturbFamily": False,
                        "tfCascadeMode": "off",
                        "evaluateDoseStability": False,
                        "counterfactualEquilibriumMode": "resolved_supply_intervention",
                    },
                    res_dir,
                )
                cf_s = p_res["counterfactualEquilibriumSummary"]
                self.assertTrue(cf_s["cellularCapacityRespectedAllStates"])
                self.assertLessEqual(float(cf_s["maxCounterfactualCellularAgo2OccupancyFraction"]), 1.0 + 1e-12)
                with (res_dir / base["jobId"] / Path(p_res["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    r_let7 = next(r for r in csv.DictReader(fh) if r["Gene_Symbol"] == "LET7_BYST_01")
                tot_lfc = float(r_let7["log2_fold_change"])
                self.assertGreater(tot_lfc * exp_sign, 1e-3)
                self.assertEqual(float(r_let7["perturbed_mirna_log2fc"]), 0.0)
                self.assertEqual(float(r_let7["sibling_family_log2fc"]), 0.0)
                self.assertAlmostEqual(float(r_let7["other_mirnas_log2fc"]), tot_lfc, places=6)
                self.assertAlmostEqual(float(r_let7["endogenous_displacement_log2fc"]), tot_lfc, places=6)
                self.assertAlmostEqual(float(r_let7["nonlinear_interaction_log2fc"]), 0.0, places=6)

            # Verify `permAlpha005Attainable` on Reverse MiRAGE (`2+2` -> `C(4,2)=6` -> False; `3+3` -> `C(6,3)=20` -> True)
            all_genes = sorted(analysis_mod.load_analysis_state(res_dir, base["jobId"])["baselineTpm"].keys())
            mat_2v2 = ["Gene_Symbol,ctrl_1,ctrl_2,trt_1,trt_2"] + [
                f"{g},100,102,{55 if g.startswith('MIR125_T') else 101},{57 if g.startswith('MIR125_T') else 99}"
                for g in all_genes
            ]
            rev_2v2 = analysis_mod.run_option_reverse_mirage(
                db, {"jobId": base["jobId"], "replicateMatrixText": "\n".join(mat_2v2)}, res_dir
            )
            self.assertFalse(rev_2v2["permutationDesignSummary"]["permAlpha005Attainable"])

            mat_3v3 = ["Gene_Symbol,ctrl_1,ctrl_2,ctrl_3,trt_1,trt_2,trt_3"] + [
                f"{g},100,102,99,{55 if g.startswith('MIR125_T') else 101},{57 if g.startswith('MIR125_T') else 99},{54 if g.startswith('MIR125_T') else 100}"
                for g in all_genes
            ]
            rev_3v3 = analysis_mod.run_option_reverse_mirage(
                db, {"jobId": base["jobId"], "replicateMatrixText": "\n".join(mat_3v3)}, res_dir
            )
            self.assertTrue(rev_3v3["permutationDesignSummary"]["permAlpha005Attainable"])

    def test_r14_06_coupled_steady_state_dual_residual_convergence_baseline_ma_calibration_and_isoform_selective_ratio(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r14_db(root)
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                pid = int(conn.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])
                # Counterexample 6A: High-coupling 1-guide 1-site problem -> BOTH AGO2 mass conservation (`<= 1e-13`)
                # AND mRNA steady-state fixed-point residual (`<= 1e-12`, NOT `2.39e-8`!) MUST converge!
                hi_1g1s = {"MIR125_T01": 900_000.0, "BG_R11_001": 100_000.0}
                sim_1g1s = analysis_mod.simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ago2_ip",
                    mirna_weights={"hsa-miR-125b-5p": 1000.0},
                    max_mirna_molecules=240_000,
                    max_mrna_molecules=250_000,
                    active_mirna_fraction=1.0,
                    repression_strength=0.8,
                    baseline_tpm=hi_1g1s,
                    matching_mode="continuous_langmuir",
                    continuous_survival_formula="coupled_steady_state_kinetic",
                    coupled_kinetic_calibration_mode="unrepressed_input",
                    include_coupled_snapshot=True,
                )
                md = sim_1g1s["matching_diagnostics"]
                self.assertTrue(md["massConservationConverged"])
                self.assertTrue(md["mrnaSteadyStateConverged"])
                self.assertTrue(md["coupledSystemConverged"])
                self.assertLessEqual(float(md["massConservationMaxError"]), 1e-13)
                self.assertLessEqual(float(md["mrnaSteadyStateMaxResidual"]), 1e-12)

                # Counterexample 6B: Baseline `M_A` calibration + isoform-selective survival ratio (`50%` short motif-free + `50%` long repressed):
                iso_prof = {
                    "MIR125_T01": [
                        {"transcriptId": "SHORT_UTR", "utrLengthNt": 80, "expressionShare": 0.5, "isoformType": "tandem_apa"},
                        {"transcriptId": "LONG_UTR", "utrLengthNt": 500, "expressionShare": 0.5, "isoformType": "tandem_apa"},
                    ]
                }
                tpm_iso = {"MIR125_T01": 500_000.0, "BG_R11_001": 500_000.0}
                sim_base_cal = analysis_mod.simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ago2_ip",
                    mirna_weights={"hsa-miR-125b-5p": 800.0, "hsa-let-7a-5p": 200.0},
                    max_mirna_molecules=100_000,
                    max_mrna_molecules=250_000,
                    active_mirna_fraction=1.0,
                    repression_strength=0.8,
                    baseline_tpm=tpm_iso,
                    utr_isoform_profiles=iso_prof,
                    matching_mode="continuous_langmuir",
                    continuous_survival_formula="coupled_steady_state_kinetic",
                    coupled_kinetic_calibration_mode="baseline_calibrated",
                    is_baseline_state=True,
                    include_coupled_snapshot=True,
                )
                snap_a = sim_base_cal["_coupled_solver_snapshot"]
                gi_t1 = snap_a["g2i"]["MIR125_T01"]
                # In baseline_calibrated mode, steady-state mRNA concentration in Data A equals measured M_A (`0.5`) identically!
                self.assertAlmostEqual(float(snap_a["m_conc_ss_by_gi"][gi_t1]), 0.5, places=12)

                # Upon knocking out `hsa-miR-125b-5p` (`0` weight), short isoform stays at `0.5 * 1.0`, while long isoform
                # derepresses by `1.0 / S_long^(A) > 1.0`, so `M_B / M_A = 0.5 + 0.5 / S_long^(A) > 1.0`!
                cal_a_dict = sim_base_cal["baseline_subpop_calibration_by_gene"]
                s_long_a = float(cal_a_dict["MIR125_T01"]["entries"][1]["survivalA"])
                self.assertLess(s_long_a, 0.90)
                sim_ko_cal = analysis_mod.simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ago2_ip",
                    mirna_weights={"hsa-miR-125b-5p": 0.0, "hsa-let-7a-5p": 200.0},
                    max_mirna_molecules=100_000,
                    max_mrna_molecules=250_000,
                    active_mirna_fraction=1.0,
                    repression_strength=0.8,
                    baseline_tpm=tpm_iso,
                    utr_isoform_profiles=iso_prof,
                    matching_mode="continuous_langmuir",
                    continuous_survival_formula="coupled_steady_state_kinetic",
                    coupled_kinetic_calibration_mode="baseline_calibrated",
                    baseline_subpop_calibration_by_gene=cal_a_dict,
                    include_coupled_snapshot=True,
                )
                snap_b = sim_ko_cal["_coupled_solver_snapshot"]
                self.assertTrue(sim_ko_cal["matching_diagnostics"]["coupledSystemConverged"])
                expected_m_b = 0.5 * (0.5 * 1.0 + 0.5 * (1.0 / s_long_a))
                self.assertAlmostEqual(float(snap_b["m_conc_ss_by_gi"][gi_t1]), expected_m_b, places=10)
                # Surviving isoform shares shift toward the derepressed long 3'UTR in Data B:
                surv_shares_b = sim_ko_cal["surviving_isoform_shares_by_gene"]["MIR125_T01"]
                self.assertGreater(surv_shares_b[1], 0.52)
            finally:
                conn.close()


class Round15V1120ScientificRegressionTests(unittest.TestCase):
    """
    Round-15 (v1.12.0) end-to-end regression suite covering all analytical counterexamples
    and 7-stage completion gates from the v1.11.0 expert review:
      1) Symmetric baseline/post AGO2-IP denominator (`8:12 + 80` unannotated at `92%` occ -> `0.0`),
         `ago2LoadingMode='calibrated'` bypass on already-loaded `ago2_ip` (`8:12` -> `0.0`),
         and partial-panel `0.0`-count continuity (`1e-4 -> 1e-8 -> 0.0` without outside-panel leakage)
      2) Owner-keyed (`guide`/`fam`) UTR sequence verification (`miR-411` vs `miR-125b` at `120-127` -> `0.0`),
         `8mer -> 6mer` site-type weakening reclassification (`100-107` -> `101-106`, `1.5x` excluded),
         `corroborated = 1, added = 0` exact `8mer` positive control, and `0%/100%` ALE exclusion
      3) Exact calibrated kinetic survival-ratio LP (`exact_calibrated_survival_ratio_lp`) under fixed `f`
         (`[+0.000298, +0.001454]`, `sign_flip_excluded` vs false LFP negative), constructive forward A/B
         witness verification (`<= 1e-13` AGO2 & `<= 1e-12` steady-state residuals) on high-load coupled
         kinetic sign flip, and inner-point residual convergence gate
      4) Unified Step 1 + Step 2 execution context resolver across Perturbation, Dose-Response (per-gene UTR
         profile merge preserving 7 motif-free targets), 5' isomiR (`activeMirnaFraction` `0.15 -> 0.92`),
         and Stoichiometry Sensitivity, plus 3-way delivery parity & Stage 7 dose-unit separation
      5) Per-channel intervention variable provenance (`interventionStageByChannel`) and falsifiable
         multi-hop mediation knockout for non-binding sibling attribution under `continuous_langmuir`
    """

    def _build_r15_db(self, root: Path) -> Path:
        return Round11V180ScientificRegressionTests()._build_r11_db(root)

    def test_r15_01_ago2_ip_symmetry_unannotated_80_calibrated_bypass_and_zero_panel_continuity(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r15_db(root)

            # (A) Reviewer Counterexample 1A: `8:12 + 80` unannotated reads at `0.92` occupancy in BOTH A and B -> max |log2FC| == 0.0!
            rd_unannot = root / "r15_01_unannot"
            ip_csv_8_12_80 = (
                "miRNA,reads\n"
                "hsa-miR-125b-5p,8\n"
                "hsa-let-7a-5p,12\n"
                "UNANNOT_SPIKE_X,80\n"
            )
            base_u = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ago2_ip",
                    "dataUseAcknowledged": True,
                    "pastedText": ip_csv_8_12_80,
                    "options": {
                        "matchingMode": "continuous_langmuir",
                        "activeMirnaFraction": 0.92,
                        "ago2LoadingMode": "calibrated",
                    },
                },
                rd_unannot,
            )
            self.assertEqual(base_u["effectiveModelConfig"]["ago2LoadingMode"], "linear")
            p_u = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": base_u["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "mimic_25pct",
                    "tfCascadeMode": "off",
                    "postPerturbationAgo2Ip": {
                        "sampleId": "POST_IDENTICAL_8_12_80",
                        "replicateCount": 1,
                        "denominatorScope": "all_sequenced_ago2_guides",
                        "csvText": ip_csv_8_12_80,
                        "observedCellularAgo2OccupancyFraction": 0.92,
                    },
                },
                rd_unannot,
            )
            self.assertEqual(p_u["inferenceTimingMode"], "post_perturbation_ago2_ip_explanatory")
            self.assertAlmostEqual(
                float(p_u["perturbationRealization"]["perturbedGuideTotalLoadedShare"]),
                0.08,
                places=9,
            )
            self.assertAlmostEqual(
                float(p_u["perturbationRealization"]["cellularAgo2OccupancyFractionDataA"]),
                0.92,
                places=9,
            )
            self.assertAlmostEqual(
                float(p_u["perturbationRealization"]["cellularAgo2OccupancyFractionDataB"]),
                0.92,
                places=9,
            )
            with (rd_unannot / base_u["jobId"] / Path(p_u["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                max_abs_u = max(abs(float(r["log2_fold_change"])) for r in csv.DictReader(fh))
            self.assertLessEqual(max_abs_u, 1e-12)
            self.assertEqual(p_u["summary"]["changed1_5x"], 0)

            # (B) Reviewer Counterexample 1B: `8:12` annotated reads with `ago2LoadingMode='calibrated'` -> bypasses 5'-nt * w^0.72!
            rd_cal = root / "r15_01_cal_bypass"
            ip_csv_8_12 = "miRNA,reads\nhsa-miR-125b-5p,8\nhsa-let-7a-5p,12\n"
            base_c = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ago2_ip",
                    "dataUseAcknowledged": True,
                    "pastedText": ip_csv_8_12,
                    "options": {
                        "matchingMode": "continuous_langmuir",
                        "activeMirnaFraction": 0.50,
                        "ago2LoadingMode": "calibrated",
                    },
                },
                rd_cal,
            )
            p_c = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": base_c["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "mimic_25pct",
                    "tfCascadeMode": "off",
                    "postPerturbationAgo2Ip": {
                        "sampleId": "POST_IDENTICAL_8_12",
                        "replicateCount": 1,
                        "denominatorScope": "all_sequenced_ago2_guides",
                        "csvText": ip_csv_8_12,
                    },
                },
                rd_cal,
            )
            self.assertAlmostEqual(
                float(p_c["perturbationRealization"]["perturbedGuideTotalLoadedShare"]),
                0.40,
                places=9,
            )
            with (rd_cal / base_c["jobId"] / Path(p_c["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                max_abs_c = max(abs(float(r["log2_fold_change"])) for r in csv.DictReader(fh))
            self.assertLessEqual(max_abs_c, 1e-12)

            # (C) Reviewer Counterexample 1C: Partial panel (`20%` coverage) with `miR-125b = 1e-4, 1e-8, 0.0`!
            rd_pp = root / "r15_01_partial_zero"
            base_pp = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ago2_ip",
                    "dataUseAcknowledged": True,
                    "pastedText": (
                        "miRNA,reads\n"
                        "hsa-miR-125b-5p,20\n"
                        "hsa-let-7a-5p,20\n"
                        "hsa-miR-140-5p,60\n"
                    ),
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.50},
                },
                rd_pp,
            )
            lfcs_pp: dict[float, float] = {}
            shares_pp: dict[float, float] = {}
            for cnt_125 in (1e-4, 1e-8, 0.0):
                p_pp = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {
                        "jobId": base_pp["jobId"],
                        "mirna": "hsa-miR-125b-5p",
                        "effect": "down_ko",
                        "tfCascadeMode": "off",
                        "postPerturbationAgo2Ip": {
                            "sampleId": f"PP_{cnt_125}",
                            "replicateCount": 1,
                            "denominatorScope": "targeted_partial_panel",
                            "observedPanelLoadedShare": 0.20,
                            "guideCounts": {"hsa-miR-125b-5p": cnt_125, "hsa-let-7a-5p": 100.0},
                        },
                    },
                    rd_pp,
                )
                shares_pp[cnt_125] = float(p_pp["perturbationRealization"]["perturbedGuideTotalLoadedShare"])
                if cnt_125 == 0.0:
                    self.assertIn(
                        "hsa-miR-125b-5p",
                        p_pp["perturbationRealization"]["postPerturbationAgo2IpProvenance"]["zeroMeasuredPanelGuides"],
                    )
                with (rd_pp / base_pp["jobId"] / Path(p_pp["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    lfcs_pp[cnt_125] = float(
                        next(r["log2_fold_change"] for r in csv.DictReader(fh) if r["Gene_Symbol"] == "MIR125_T01")
                    )
            self.assertAlmostEqual(shares_pp[0.0], 0.0, places=9)
            self.assertGreater(lfcs_pp[0.0], 0.08)
            self.assertLess(abs(lfcs_pp[0.0] - lfcs_pp[1e-8]), 1e-6)
            self.assertLess(abs(lfcs_pp[1e-8] - lfcs_pp[1e-4]), 1e-4)

    def test_r15_02_db_plus_utr_scan_cross_guide_isolation_8mer_to_6mer_reclassification_and_corroboration(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r15_db(root)
            conn = sqlite3.connect(db)
            try:
                add_mirna(conn, "hsa-miR-125b-5p.2", "CCCUGAGACCCUAACUUGUGA", ["miR-125b-5p.2"])
                add_family(conn, "hsa-miR-125b-5p.2", "miR-125-iso2")
                # 1) Shared coordinate `120-127` registered in DB for BOTH `hsa-miR-125b-5p` and `hsa-miR-synth411-5p.1`!
                for fam, mir in (
                    ("miR-125-5p", "hsa-miR-125b-5p"),
                    ("miR-synth411-canon", "hsa-miR-synth411-5p.1"),
                ):
                    add_prediction(conn, fam, "GENE_SHARED_120", -0.55, 98, 1, "ENST_SH.1", "8mer", "120-127", 1.0)
                    add_binding_site(conn, fam, "GENE_SHARED_120", "ENST_SH.1", 120, 127, "8mer", -0.55, -0.55, 1.0, -4.8)
                    add_guide_binding_site(conn, mir, fam, "GENE_SHARED_120", "ENST_SH.1", 120, 127, "8mer", -0.55, -0.55, 1.0, -4.8)

                # 2) `GENE_WEAKENED_6MER` has a strong DB `8mer` at `100-107` for `hsa-miR-synth411-5p.1`
                add_prediction(conn, "miR-synth411-canon", "GENE_WEAKENED_6MER", -0.52, 98, 1, "ENST_WK.1", "8mer", "100-107", 1.0)
                add_binding_site(conn, "miR-synth411-canon", "GENE_WEAKENED_6MER", "ENST_WK.1", 100, 107, "8mer", -0.52, -0.52, 1.0, -4.6)
                add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-canon", "GENE_WEAKENED_6MER", "ENST_WK.1", 100, 107, "8mer", -0.52, -0.52, 1.0, -4.6)

                # 3) `GENE_ALE_MISMATCH` has DB `8mer` at `120-127` on `ENST_ALE_0.1`
                add_prediction(conn, "miR-synth411-canon", "GENE_ALE_MISMATCH", -0.52, 98, 1, "ENST_ALE_0.1", "8mer", "120-127", 1.0)
                add_binding_site(conn, "miR-synth411-canon", "GENE_ALE_MISMATCH", "ENST_ALE_0.1", 120, 127, "8mer", -0.52, -0.52, 1.0, -4.6)
                add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-canon", "GENE_ALE_MISMATCH", "ENST_ALE_0.1", 120, 127, "8mer", -0.52, -0.52, 1.0, -4.6)
                conn.commit()
            finally:
                conn.close()

            rd = root / "r15_02"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500000\nhsa-miR-125b-5p,500000\n",
                    "baselineRnaText": (
                        "Gene_Symbol,TPM\n"
                        "GENE_SHARED_120,100.0\n"
                        "GENE_WEAKENED_6MER,100.0\n"
                        "GENE_ALE_MISMATCH,100.0\n"
                        "BG_R11_001,999700.0\n"
                    ),
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.90},
                },
                rd,
            )

            # `hsa-miR-125b-5p` (`UCCCUGAG...`) 8mer = `CUCAGGGA` placed at 1-based `120..127` (`119` 0-based)!
            utr_shared_125_only = f"{'C' * 119}CUCAGGGA{'C' * 80}"
            # `hsa-miR-synth411-5p.1` (`UAGUAGAC...`) 8mer = `GUCUACUA`; weaken m8 (`G`->`C`) & A1 (`A`->`C`) -> `CUCUACUC` (`6mer` `UCUACU` at `101..106`)!
            utr_weakened_6mer = f"{'C' * 99}CUCUACUC{'C' * 80}"
            utr_411_8mer_120 = f"{'C' * 119}GUCUACUA{'C' * 80}"
            utr_motif_free = "C" * 207

            fasta_all = (
                f">GENE_SHARED_120|ENST_SH.1\n{utr_shared_125_only}\n"
                f">GENE_WEAKENED_6MER|ENST_WK.1\n{utr_weakened_6mer}\n"
                f">GENE_ALE_MISMATCH|ENST_ALE_0.1\n{utr_411_8mer_120}\n"
                f">GENE_ALE_MISMATCH|ENST_ALE_100.1\n{utr_motif_free}\n"
            )
            ale_prof = {
                "GENE_ALE_MISMATCH": [
                    {"transcriptId": "ENST_ALE_0.1", "utrLengthNt": 207, "expressionShare": 0.0, "isoformType": "ale"},
                    {"transcriptId": "ENST_ALE_100.1", "utrLengthNt": 207, "expressionShare": 1.0, "isoformType": "ale"},
                ]
            }

            iso_411_merged = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_utr_sequence_scan",
                    "utrSequencesText": fasta_all,
                    "utrIsoformProfiles": ale_prof,
                    "panelGenes": ["GENE_SHARED_120", "GENE_WEAKENED_6MER", "GENE_ALE_MISMATCH"],
                },
                rd,
            )
            iso_411_pure = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "utr_sequence_scan",
                    "utrSequencesText": fasta_all,
                    "utrIsoformProfiles": ale_prof,
                    "panelGenes": ["GENE_SHARED_120", "GENE_WEAKENED_6MER", "GENE_ALE_MISMATCH"],
                },
                rd,
            )
            pm_411 = {r["Gene_Symbol"]: r for r in iso_411_merged["panelGeneComparison"]}
            pp_411 = {r["Gene_Symbol"]: r for r in iso_411_pure["panelGeneComparison"]}

            # (A) Cross-guide isolation: `miR-411` MUST NOT bind `GENE_SHARED_120` via `miR-125b`'s motif!
            # Its bound AGO2 is identically 0.0 and its indirect AGO2-competition shift matches `utr_sequence_scan` to <= 1e-9
            # (and is identically 0.0 under `matchingMode="no_competition"`).
            self.assertEqual(float(pm_411["GENE_SHARED_120"]["canonical_only_bound_ago2_per_mrna"]), 0.0)
            self.assertEqual(pm_411["GENE_SHARED_120"]["canonical_evidence_tier"], "none")
            self.assertAlmostEqual(
                float(pm_411["GENE_SHARED_120"]["canonical_only_predicted_log2fc"]),
                float(pp_411["GENE_SHARED_120"]["canonical_only_predicted_log2fc"]),
                places=9,
            )
            iso_411_nc = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_utr_sequence_scan",
                    "utrSequencesText": fasta_all,
                    "utrIsoformProfiles": ale_prof,
                    "options": {"matchingMode": "no_competition"},
                    "panelGenes": ["GENE_SHARED_120"],
                },
                rd,
            )
            self.assertAlmostEqual(
                float(iso_411_nc["panelGeneComparison"][0]["canonical_only_predicted_log2fc"]),
                0.0,
                places=12,
            )

            # (B) `8mer -> 6mer` reclassification: `db_plus_utr_sequence_scan` matches `utr_sequence_scan` identically and excludes `1.5x`!
            sc_sum_411 = iso_411_merged["utrSequenceScanSummary"]["scannedSitesByIsoform"]["hsa-miR-synth411-5p.1"]
            self.assertEqual(sc_sum_411["reclassifiedDbSiteCount"], 1)
            self.assertEqual(sc_sum_411["corroboratedDbSiteCount"], 0)
            self.assertEqual(
                pm_411["GENE_WEAKENED_6MER"]["canonical_evidence_tier"],
                "reference_db_coord_reclassified_by_utr_sequence",
            )
            self.assertEqual(
                pm_411["GENE_WEAKENED_6MER"]["canonical_affinity_source"],
                "sequence_reclassified_motif_au_prior",
            )
            self.assertAlmostEqual(
                float(pm_411["GENE_WEAKENED_6MER"]["canonical_only_predicted_log2fc"]),
                float(pp_411["GENE_WEAKENED_6MER"]["canonical_only_predicted_log2fc"]),
                places=9,
            )
            self.assertLess(abs(float(pm_411["GENE_WEAKENED_6MER"]["canonical_only_predicted_log2fc"])), 0.10)
            self.assertNotIn("GENE_WEAKENED_6MER", {r["Gene_Symbol"] for r in iso_411_merged["topChanges"]})

            # (C) 0% motif-bearing transcript vs 100% motif-free ALE -> 0.0!
            self.assertEqual(float(pm_411["GENE_ALE_MISMATCH"]["canonical_only_bound_ago2_per_mrna"]), 0.0)
            self.assertAlmostEqual(float(pm_411["GENE_ALE_MISMATCH"]["canonical_only_predicted_log2fc"]), 0.0, places=9)

            # (D) Positive control: `hsa-miR-125b-5p` on `GENE_SHARED_120` has exact `8mer` at `120-127` -> `corroborated = 1, added = 0`!
            iso_125_pos = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": base["jobId"],
                    "originalMirna": "hsa-miR-125b-5p",
                    "isomirA": "hsa-miR-125b-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_utr_sequence_scan",
                    "utrSequencesText": f">GENE_SHARED_120|ENST_SH.1\n{utr_shared_125_only}\n",
                    "panelGenes": ["GENE_SHARED_120"],
                },
                rd,
            )
            sc_sum_125 = iso_125_pos["utrSequenceScanSummary"]["scannedSitesByIsoform"]["hsa-miR-125b-5p"]
            self.assertEqual(sc_sum_125["corroboratedDbSiteCount"], 1)
            self.assertEqual(sc_sum_125["addedSiteCount"], 0)
            p_row_125 = iso_125_pos["panelGeneComparison"][0]
            self.assertEqual(p_row_125["canonical_evidence_tier"], "reference_db+utr_sequence_scan_corroborated")
            self.assertLess(float(p_row_125["canonical_only_predicted_log2fc"]), -0.25)

    def test_r15_03_calibrated_kinetic_fixed_f_lp_high_load_witness_verification_and_residual_gate(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r15_db(root)
            conn = sqlite3.connect(db)
            try:
                # Non-overlapping 2-site system (`100-107` weak miR-140-5p, `250-257` strong miR-125b-5p) where
                # calibrated survival-ratio LP `sum p_c (S_B,c / S_A,c)` is strictly > 0 across ALL `p11 in [0.22, 0.58]`,
                # whereas uncalibrated LFP `(sum p_c S_B,c) / (sum p_c S_A,c)` dips < 0 at `p11 = 0.22`!
                add_prediction(conn, "miR-140-5p", "GENE_CAL_LP", -0.02, 85, 1, "ENST_CLP.1", "6mer", "100-107", 1.0)
                add_prediction(conn, "miR-125-5p", "GENE_CAL_LP", -0.85, 99, 1, "ENST_CLP.1", "8mer", "250-257", 1.0)
                add_binding_site(conn, "miR-140-5p", "GENE_CAL_LP", "ENST_CLP.1", 100, 107, "6mer", -0.02, -0.02, 1.0, 0.35)
                add_binding_site(conn, "miR-125-5p", "GENE_CAL_LP", "ENST_CLP.1", 250, 257, "8mer", -0.85, -0.85, 1.0, -6.50)
                add_guide_binding_site(conn, "hsa-miR-140-5p", "miR-140-5p", "GENE_CAL_LP", "ENST_CLP.1", 100, 107, "6mer", -0.02, -0.02, 1.0, 0.35)
                add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", "GENE_CAL_LP", "ENST_CLP.1", 250, 257, "8mer", -0.85, -0.85, 1.0, -6.50)

                # High-load coupled kinetic sign-flip gene `GENE_KIN_SIGNFLIP` (`200-207` miR-140-5p, `350-357` miR-125b-5p)
                add_prediction(conn, "miR-140-5p", "GENE_KIN_SIGNFLIP", -0.420, 85, 1, "ENST_KSF.1", "7mer-m8", "200-207", 1.0)
                add_prediction(conn, "miR-125-5p", "GENE_KIN_SIGNFLIP", -0.78, 99, 1, "ENST_KSF.1", "8mer", "350-357", 1.0)
                add_binding_site(conn, "miR-140-5p", "GENE_KIN_SIGNFLIP", "ENST_KSF.1", 200, 207, "7mer-m8", -0.420, -0.420, 1.0, -4.02)
                add_binding_site(conn, "miR-125-5p", "GENE_KIN_SIGNFLIP", "ENST_KSF.1", 350, 357, "8mer", -0.78, -0.78, 1.0, -6.20)
                add_guide_binding_site(conn, "hsa-miR-140-5p", "miR-140-5p", "GENE_KIN_SIGNFLIP", "ENST_KSF.1", 200, 207, "7mer-m8", -0.420, -0.420, 1.0, -4.02)
                add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", "GENE_KIN_SIGNFLIP", "ENST_KSF.1", 350, 357, "8mer", -0.78, -0.78, 1.0, -6.20)
                conn.commit()
            finally:
                conn.close()

            # (A) Fixed-`f` (`loading_competition_only`) + `coupled_steady_state_kinetic` (`baseline_calibrated`)
            # with `u0=0.58, u1=0.64` (`p11 in [0.22, 0.58]`): ALL admissible configurations are strictly > 0!
            u0, u1 = 0.58, 0.64
            base_tpm_lp = "Gene_Symbol,TPM\nGENE_CAL_LP,450000.0\nMIR125_T01,250000.0\nBG_R11_001,300000.0\n"
            mir_txt_lp = "miRNA,expression\nhsa-miR-125b-5p,850\nhsa-let-7a-5p,150\n"
            explicit_lfcs: dict[float, float] = {}
            for p11_v in (0.22, 0.28, 0.58):
                rd_ex = root / f"r15_03_lp_ex_{int(round(p11_v * 100))}"
                prof_raw = [
                    {"transcriptId": "TX_00", "utrLengthNt": 400, "expressionShare": round(1.0 - u0 - u1 + p11_v, 8), "isoformType": "ale", "siteCoordinates": []},
                    {"transcriptId": "TX_10", "utrLengthNt": 400, "expressionShare": round(u0 - p11_v, 8), "isoformType": "ale", "siteCoordinates": ["100-107"]},
                    {"transcriptId": "TX_01", "utrLengthNt": 400, "expressionShare": round(u1 - p11_v, 8), "isoformType": "ale", "siteCoordinates": ["250-257"]},
                    {"transcriptId": "TX_11", "utrLengthNt": 400, "expressionShare": round(p11_v, 8), "isoformType": "ale", "siteCoordinates": ["100-107", "250-257"]},
                ]
                prof_ex = {"GENE_CAL_LP": [e for e in prof_raw if float(e["expressionShare"]) > 1e-12]}
                b_ex = analysis_mod.run_analysis(
                    db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": mir_txt_lp,
                        "baselineRnaText": base_tpm_lp,
                        "utrIsoformProfiles": prof_ex,
                        "options": {
                            "matchingMode": "loading_competition_only",
                            "continuousSurvivalFormula": "coupled_steady_state_kinetic",
                            "coupledKineticCalibrationMode": "baseline_calibrated",
                            "activeMirnaFraction": 0.8,
                        },
                    },
                    rd_ex,
                )
                p_ex = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {"jobId": b_ex["jobId"], "mirna": "hsa-miR-140-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                    rd_ex,
                )
                with (rd_ex / b_ex["jobId"] / Path(p_ex["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    explicit_lfcs[p11_v] = float(next(r["log2_fold_change"] for r in csv.DictReader(fh) if r["Gene_Symbol"] == "GENE_CAL_LP"))

            # Verify ALL explicit admissible vertices (`0.22, 0.28, 0.58`) are strictly positive and linear in `p11`!
            self.assertGreater(explicit_lfcs[0.22], 1e-4)
            self.assertGreater(explicit_lfcs[0.28], explicit_lfcs[0.22])
            self.assertGreater(explicit_lfcs[0.58], explicit_lfcs[0.28])

            # Confirm that uncalibrated LFP (`unrepressed_input`, optimizing `(sum p_c S_B)/(sum p_c S_A)`) dips < 0 (`sign_flip_confirmed`),
            # whereas `baseline_calibrated` (`exact_calibrated_survival_ratio_lp`, optimizing `sum p_c (S_B/S_A)`) is strictly > 0 (`sign_flip_excluded`)!
            rd_unrep = root / "r15_03_lfp_unrep"
            b_unrep = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": mir_txt_lp,
                    "baselineRnaText": base_tpm_lp,
                    "siteIsoformRatios": {"GENE_CAL_LP": {"100-107": u0, "250-257": u1}},
                    "options": {
                        "matchingMode": "loading_competition_only",
                        "continuousSurvivalFormula": "coupled_steady_state_kinetic",
                        "coupledKineticCalibrationMode": "unrepressed_input",
                        "activeMirnaFraction": 0.8,
                    },
                },
                rd_unrep,
            )
            p_unrep = analysis_mod.run_option_mirna_perturbation(
                db,
                {"jobId": b_unrep["jobId"], "mirna": "hsa-miR-140-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                rd_unrep,
            )
            with (rd_unrep / b_unrep["jobId"] / Path(p_unrep["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                r_unrep = next(r for r in csv.DictReader(fh) if r["Gene_Symbol"] == "GENE_CAL_LP")
            self.assertEqual(r_unrep["isoform_bound_guarantee"], "exact_charnes_cooper_lfp")
            self.assertLess(float(r_unrep["isoform_min_log2fc"]), -1e-4)
            self.assertGreater(float(r_unrep["isoform_max_log2fc"]), 1e-4)

            # Now evaluate `baseline_calibrated` with marginal `siteIsoformRatios` ONLY (`u0=0.58, u1=0.64`):
            rd_lp = root / "r15_03_lp_marg"
            b_lp = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": mir_txt_lp,
                    "baselineRnaText": base_tpm_lp,
                    "siteIsoformRatios": {"GENE_CAL_LP": {"100-107": u0, "250-257": u1}},
                    "options": {
                        "matchingMode": "loading_competition_only",
                        "continuousSurvivalFormula": "coupled_steady_state_kinetic",
                        "coupledKineticCalibrationMode": "baseline_calibrated",
                        "activeMirnaFraction": 0.8,
                    },
                },
                rd_lp,
            )
            p_lp = analysis_mod.run_option_mirna_perturbation(
                db,
                {"jobId": b_lp["jobId"], "mirna": "hsa-miR-140-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                rd_lp,
            )
            with (rd_lp / b_lp["jobId"] / Path(p_lp["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                r_lp = next(r for r in csv.DictReader(fh) if r["Gene_Symbol"] == "GENE_CAL_LP")
            self.assertEqual(r_lp["isoform_bound_guarantee"], "exact_calibrated_survival_ratio_lp")
            self.assertEqual(r_lp["isoform_sign_status"], "sign_flip_excluded")
            self.assertEqual(r_lp["isoform_direction_robust"], "True")
            self.assertAlmostEqual(float(r_lp["isoform_min_log2fc"]), explicit_lfcs[0.22], places=5)
            self.assertAlmostEqual(float(r_lp["isoform_max_log2fc"]), explicit_lfcs[0.58], places=5)

            # (B) High-load coupled kinetic sign flip (`continuous_langmuir + coupled_steady_state_kinetic`):
            # Forward witness verification MUST certify `sign_flip_confirmed` with converged equilibrium witnesses!
            uk1, uk2 = 0.58, 0.64
            rd_ksf = root / "r15_03_ksf"
            b_ksf = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,850\nhsa-let-7a-5p,150\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nGENE_KIN_SIGNFLIP,450000.0\nMIR125_T01,250000.0\nBG_R11_001,300000.0\n",
                    "siteIsoformRatios": {"GENE_KIN_SIGNFLIP": {"200-207": uk1, "350-357": uk2}},
                    "options": {
                        "matchingMode": "continuous_langmuir",
                        "continuousSurvivalFormula": "coupled_steady_state_kinetic",
                        "coupledKineticCalibrationMode": "baseline_calibrated",
                        "activeMirnaFraction": 0.8,
                    },
                },
                rd_ksf,
            )
            p_ksf = analysis_mod.run_option_mirna_perturbation(
                db,
                {"jobId": b_ksf["jobId"], "mirna": "hsa-miR-140-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                rd_ksf,
            )
            with (rd_ksf / b_ksf["jobId"] / Path(p_ksf["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                r_ksf = next(r for r in csv.DictReader(fh) if r["Gene_Symbol"] == "GENE_KIN_SIGNFLIP")
            self.assertEqual(r_ksf["isoform_bound_guarantee"], "exact_coupled_kinetic_krawczyk_bnb_1d")
            self.assertEqual(r_ksf["isoform_sign_status"], "sign_flip_confirmed")
            self.assertLess(float(r_ksf["isoform_achieved_min_log2fc"]), -5e-5)
            self.assertGreater(float(r_ksf["isoform_achieved_max_log2fc"]), 5e-5)

    def test_r15_04_unified_step2_config_resolver_3way_parity_dose_response_and_isomir(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r15_db(root)

            # (A) Reviewer Counterexample 4A: Step 1 sets all 7 `miR-125b` direct targets to 100% motif-free short 3'UTR (50 nt),
            # and Step 2 `run_option_mimic_dose_response` passes `utrIsoformProfiles` ONLY for `BG_R11_001`!
            short_utrs_7 = {
                f"MIR125_T{i:02d}": [
                    {"transcriptId": f"ENST_SHORT_{i}.1", "utrLengthNt": 50, "expressionShare": 1.0, "isoformType": "tandem_apa"}
                ]
                for i in range(1, 8)
            }
            rd_dr = root / "r15_04_dr"
            b_dr = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,200\nhsa-let-7a-5p,800\n",
                    "utrIsoformProfiles": short_utrs_7,
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                rd_dr,
            )
            dr_res = analysis_mod.run_option_mimic_dose_response(
                db,
                {
                    "jobId": b_dr["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "utrIsoformProfiles": {
                        "BG_R11_001": [
                            {"transcriptId": "ENST_BG_LONG.1", "utrLengthNt": 500, "expressionShare": 1.0, "isoformType": "tandem_apa"}
                        ]
                    },
                },
                rd_dr,
            )
            self.assertTrue(str(dr_res["recommendationStatus"]).startswith("indeterminate_"))
            self.assertIsNone(dr_res["recommendedSweetSpot"])
            self.assertEqual(dr_res["doseUnitType"], "model_internal_pool_share_pct")
            self.assertFalse(dr_res["experimentalConcentrationCalibrated"])
            self.assertEqual(dr_res["recommendationScope"], "model_internal_pool_share_sensitivity_only")
            self.assertTrue(all(int(r["directTargetCount"]) == 0 and float(r["meanDirectLog2Drop"]) == 0.0 for r in dr_res["curve"]))

            # (B) Reviewer Counterexample 4B: `run_option_isomir` overriding `activeMirnaFraction` (`0.15 -> 0.92`)!
            rd_iso_15 = root / "r15_04_iso_15"
            b_iso_15 = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500000\nhsa-miR-125b-5p,500000\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.15},
                },
                rd_iso_15,
            )
            rd_iso_92 = root / "r15_04_iso_92"
            b_iso_92 = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500000\nhsa-miR-125b-5p,500000\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.92},
                },
                rd_iso_92,
            )
            utr_c411_txt = f">CANON_411_GENE|ENST_C1.1\n{'C' * 40}GGUCUACA{'C' * 40}\n"
            iso_override = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": b_iso_15["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "utr_sequence_scan",
                    "utrSequencesText": utr_c411_txt,
                    "options": {"activeMirnaFraction": 0.92},
                    "panelGenes": ["CANON_411_GENE"],
                },
                rd_iso_15,
            )
            iso_direct92 = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": b_iso_92["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "utr_sequence_scan",
                    "utrSequencesText": utr_c411_txt,
                    "panelGenes": ["CANON_411_GENE"],
                },
                rd_iso_92,
            )
            iso_stay15 = analysis_mod.run_option_isomir(
                db,
                {
                    "jobId": b_iso_15["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "utr_sequence_scan",
                    "utrSequencesText": utr_c411_txt,
                    "panelGenes": ["CANON_411_GENE"],
                },
                rd_iso_15,
            )
            self.assertEqual(iso_override["executedEffectiveModelConfigHash"], iso_direct92["executedEffectiveModelConfigHash"])
            r_ov = iso_override["panelGeneComparison"][0]
            r_92 = iso_direct92["panelGeneComparison"][0]
            r_15 = iso_stay15["panelGeneComparison"][0]
            self.assertAlmostEqual(
                float(r_ov["isomir_a_only_bound_ago2_per_mrna"]),
                float(r_92["isomir_a_only_bound_ago2_per_mrna"]),
                places=9,
            )
            self.assertGreater(
                float(r_ov["isomir_a_only_bound_ago2_per_mrna"]),
                float(r_15["isomir_a_only_bound_ago2_per_mrna"]) * 2.0,
            )
            with (rd_iso_15 / b_iso_15["jobId"] / Path(iso_override["geneComparisonFile"]).name).open("r", encoding="utf-8") as fh:
                csv_hashes = {r["effective_model_config_hash"] for r in csv.DictReader(fh)}
            self.assertEqual(csv_hashes, {iso_override["executedEffectiveModelConfigHash"]})

            # (C) 3-way delivery parity (`Step 1` vs `Step 1 + Step 2 delta` vs `Step 2 full resend`) on Stoichiometry Sensitivity:
            st_ov = analysis_mod.run_option_stoichiometry_sensitivity(
                db,
                {
                    "jobId": b_iso_15["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "mimic_25pct",
                    "tfCascadeMode": "off",
                    "options": {"activeMirnaFraction": 0.92},
                },
                rd_iso_15,
            )
            st_92 = analysis_mod.run_option_stoichiometry_sensitivity(
                db,
                {
                    "jobId": b_iso_92["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "mimic_25pct",
                    "tfCascadeMode": "off",
                },
                rd_iso_92,
            )
            self.assertEqual(st_ov["executedEffectiveModelConfigHash"], st_92["executedEffectiveModelConfigHash"])
            self.assertEqual(st_ov["evalConditionGeneLog2FC"], st_92["evalConditionGeneLog2FC"])

    def test_r15_05_per_channel_intervention_stage_and_non_binding_sibling_mediation_knockout(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r15_db(root)
            conn = sqlite3.connect(db)
            try:
                # Sibling paralog `hsa-miR-125a-5p` shares `miR-125-5p` family, binds `GENE_SPONGE` ONLY (NOT `GENE_MEDIATED`)!
                add_mirna(conn, "hsa-miR-125a-5p", "UCCCUGAGACCCUUUAACCUGUGA", ["miR-125a-5p"])
                add_family(conn, "hsa-miR-125a-5p", "miR-125-5p")

                # `GENE_SPONGE` binds `hsa-miR-125a-5p` (`100-107`) AND `hsa-let-7a-5p` (`104-111`, overlapping steric competition!)
                add_prediction(conn, "miR-125-5p", "GENE_SPONGE", -0.60, 99, 1, "ENST_SPG.1", "8mer", "100-107", 1.0)
                add_binding_site(conn, "miR-125-5p", "GENE_SPONGE", "ENST_SPG.1", 100, 107, "8mer", -0.60, -0.60, 1.0, -6.5)
                add_guide_binding_site(conn, "hsa-miR-125a-5p", "miR-125-5p", "GENE_SPONGE", "ENST_SPG.1", 100, 107, "8mer", -0.60, -0.60, 1.0, -6.5)

                add_prediction(conn, "let-7-5p", "GENE_SPONGE", -0.60, 99, 1, "ENST_SPG.1", "8mer", "104-111", 1.0)
                add_binding_site(conn, "let-7-5p", "GENE_SPONGE", "ENST_SPG.1", 104, 111, "8mer", -0.60, -0.60, 1.0, -6.5)
                add_guide_binding_site(conn, "hsa-let-7a-5p", "let-7-5p", "GENE_SPONGE", "ENST_SPG.1", 104, 111, "8mer", -0.60, -0.60, 1.0, -6.5)

                # `GENE_MEDIATED` has ONLY a `let-7-5p` site (`200-207`), ZERO `miR-125` sites!
                add_prediction(conn, "let-7-5p", "GENE_MEDIATED", -0.65, 99, 1, "ENST_MED.1", "8mer", "200-207", 1.0)
                add_binding_site(conn, "let-7-5p", "GENE_MEDIATED", "ENST_MED.1", 200, 207, "8mer", -0.65, -0.65, 1.0, -6.5)
                add_guide_binding_site(conn, "hsa-let-7a-5p", "let-7-5p", "GENE_MEDIATED", "ENST_MED.1", 200, 207, "8mer", -0.65, -0.65, 1.0, -6.5)
                conn.commit()
            finally:
                conn.close()

            def _eval_sib_lfc(*, sponge_tpm: float, matching_mode: str, masked: list[str] | None = None) -> tuple[dict, float]:
                rd_m = root / f"r15_05_{matching_mode}_{int(sponge_tpm)}_{len(masked or [])}"
                b_m = analysis_mod.run_analysis(
                    db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": (
                            "miRNA,expression\n"
                            "hsa-miR-125b-5p,100\n"
                            "hsa-miR-125a-5p,600\n"
                            "hsa-let-7a-5p,300\n"
                        ),
                        "baselineRnaText": (
                            "Gene_Symbol,TPM\n"
                            f"GENE_SPONGE,{sponge_tpm}\n"
                            "GENE_MEDIATED,20000.0\n"
                            f"BG_R11_001,{980000.0 - sponge_tpm}\n"
                        ),
                        "options": {
                            "matchingMode": matching_mode,
                            "activeMirnaFraction": 0.90,
                            **({"maskedTargetMirnas": masked} if masked else {}),
                        },
                    },
                    rd_m,
                )
                p_m = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {
                        "jobId": b_m["jobId"],
                        "mirna": "hsa-miR-125b-5p",
                        "perturbFamily": False,
                        "effect": "mimic_50pct",
                        "tfCascadeMode": "off",
                        "evaluateDoseStability": False,
                        "counterfactualEquilibriumMode": "resolved_supply_intervention",
                    },
                    rd_m,
                )
                with (rd_m / b_m["jobId"] / Path(p_m["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    sib_val = float(
                        next(r["sibling_family_log2fc"] for r in csv.DictReader(fh) if r["Gene_Symbol"] == "GENE_MEDIATED")
                    )
                return p_m, sib_val

            p_cl_intact, sib_cl_intact = _eval_sib_lfc(sponge_tpm=350000.0, matching_mode="continuous_langmuir")
            _, sib_lco = _eval_sib_lfc(sponge_tpm=350000.0, matching_mode="loading_competition_only")
            _, sib_no_sponge = _eval_sib_lfc(sponge_tpm=0.0, matching_mode="continuous_langmuir")
            _, sib_masked_med = _eval_sib_lfc(
                sponge_tpm=350000.0,
                matching_mode="continuous_langmuir",
                masked=["hsa-let-7a-5p"],
            )

            # Check explicit per-channel intervention variable provenance (`interventionStageByChannel`):
            stg_map = p_cl_intact["counterfactualEquilibriumSummary"]["interventionStageByChannel"]
            self.assertEqual(stg_map["perturbed_mirna_log2fc"], "pre_loading_guide_supply")
            self.assertEqual(
                stg_map["endogenous_displacement_log2fc"],
                "pre_loading_competitive_ago2_slot_displacement",
            )
            self.assertEqual(
                stg_map["sibling_family_log2fc"],
                "post_loading_loaded_risc_under_cellular_capacity",
            )
            self.assertEqual(
                stg_map["other_mirnas_log2fc"],
                "post_loading_loaded_risc_under_cellular_capacity",
            )

            # Intact multi-hop target-depletion network (`hsa-miR-125a-5p -> GENE_SPONGE -> free let-7 -> GENE_MEDIATED`)
            # produces non-zero indirect sibling effect ONLY when target_depletion, GENE_SPONGE, and let-7 sites are ALL active;
            # severing ANY link in the mediating chain collapses `sibling_family_log2fc` to identically `0.0`!
            self.assertGreater(abs(sib_cl_intact), 1e-4)
            self.assertAlmostEqual(sib_lco, 0.0, places=12)
            self.assertAlmostEqual(sib_no_sponge, 0.0, places=12)
            self.assertAlmostEqual(sib_masked_med, 0.0, places=12)

    def test_r15_06_inner_kinetic_convergence_gate_strict_6state_cf_negative_tests_and_replicate_matrix_loader(self) -> None:
        from scripts.run_benchmark_evaluation import (
            _run_strict_cf_audit_negative_control_self_tests,
            load_replicate_library_matrix_override,
        )

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = self._build_r15_db(root)

            # (A) Inner kinetic state residual gate (`fin_gnorm <= 1e-12`) & unverified sign-flip downgrade to `unresolved`:
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                add_prediction(conn, "miR-140-5p", "KIN_GATE_GENE", -0.42, 85, 1, "ENST_KG.1", "7mer-m8", "100-107", 1.0)
                add_prediction(conn, "miR-125-5p", "KIN_GATE_GENE", -0.78, 99, 1, "ENST_KG.1", "8mer", "250-257", 1.0)
                add_binding_site(conn, "miR-140-5p", "KIN_GATE_GENE", "ENST_KG.1", 100, 107, "7mer-m8", -0.42, -0.42, 1.0, -4.02)
                add_binding_site(conn, "miR-125-5p", "KIN_GATE_GENE", "ENST_KG.1", 250, 257, "8mer", -0.78, -0.78, 1.0, -6.20)
                add_guide_binding_site(conn, "hsa-miR-140-5p", "miR-140-5p", "KIN_GATE_GENE", "ENST_KG.1", 100, 107, "7mer-m8", -0.42, -0.42, 1.0, -4.02)
                add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", "KIN_GATE_GENE", "ENST_KG.1", 250, 257, "8mer", -0.78, -0.78, 1.0, -6.20)
                conn.commit()

                pid = int(conn.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])
                btpm_k = {"KIN_GATE_GENE": 450000.0, "MIR125_TARG_01": 250000.0, "BG_R11_001": 300000.0}
                srat_k = {"KIN_GATE_GENE": {"100-107": 0.58, "250-257": 0.64}}
                cal_a = analysis_mod.calibrate_mirna_weights_for_ago2(conn, {"hsa-miR-125b-5p": 850.0, "hsa-let-7a-5p": 150.0}, "calibrated")
                base_sum = sum(cal_a.values())
                sim_a = analysis_mod.simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights=cal_a,
                    matching_mode="continuous_langmuir",
                    max_mirna_molecules=12000,
                    max_mrna_molecules=250000,
                    repression_strength=0.8,
                    continuous_survival_formula="coupled_steady_state_kinetic",
                    coupled_kinetic_calibration_mode="baseline_calibrated",
                    is_baseline_state=True,
                    active_mirna_fraction=0.8,
                    baseline_tpm=btpm_k,
                    site_isoform_ratios=srat_k,
                    base_mirna_weight_sum=base_sum,
                    include_coupled_snapshot=True,
                )
                w_b, _ = analysis_mod.build_exogenous_pool_share_weights(cal_a, ["hsa-miR-140-5p"], "hsa-miR-140-5p", 0.35)
                sim_b = analysis_mod.simulate_expression_profile(
                    conn,
                    profile_id=pid,
                    input_type="ngs",
                    mirna_weights=w_b,
                    matching_mode="continuous_langmuir",
                    max_mirna_molecules=12000,
                    max_mrna_molecules=250000,
                    repression_strength=0.8,
                    continuous_survival_formula="coupled_steady_state_kinetic",
                    coupled_kinetic_calibration_mode="baseline_calibrated",
                    is_baseline_state=False,
                    baseline_subpop_calibration_by_gene=sim_a.get("baseline_subpop_calibration_by_gene"),
                    active_mirna_fraction=0.8,
                    baseline_tpm=btpm_k,
                    site_isoform_ratios=srat_k,
                    base_mirna_weight_sum=base_sum,
                    include_coupled_snapshot=True,
                )
            finally:
                conn.close()

            cf_a = sim_a["counterfactual_gene_state"]["KIN_GATE_GENE"]
            cf_b = sim_b["counterfactual_gene_state"]["KIN_GATE_GENE"]
            res_iso_0 = analysis_mod.evaluate_shared_isoform_lfc_bounds(
                cf_a,
                cf_b,
                mid_lfc=0.0,
                survival_formula="coupled_steady_state_kinetic",
                coupled_kinetic_calibration_mode="baseline_calibrated",
            )
            conv_bnb = analysis_mod._evaluate_1d_coupled_kinetic_2site_krawczyk_bounds(
                "KIN_GATE_GENE",
                res_iso_0,
                sim_a["_coupled_solver_snapshot"],
                sim_b["_coupled_solver_snapshot"],
                max_inner_newton_iters=28,
            )
            unconv_bnb = analysis_mod._evaluate_1d_coupled_kinetic_2site_krawczyk_bounds(
                "KIN_GATE_GENE",
                res_iso_0,
                sim_a["_coupled_solver_snapshot"],
                sim_b["_coupled_solver_snapshot"],
                max_inner_newton_iters=0,
            )
            self.assertTrue(conv_bnb["certifiedGlobalBounds"])
            self.assertEqual(conv_bnb["boundGuarantee"], "exact_coupled_kinetic_krawczyk_bnb_1d")
            self.assertFalse(unconv_bnb["allInnerPointsConverged"])
            self.assertFalse(unconv_bnb["certifiedGlobalBounds"])
            self.assertEqual(unconv_bnb["boundGuarantee"], "sampled_shared_configurations_range_only")

            # (B) Strict 6-state counterfactual audit negative-control self-tests:
            rd_cf = root / "r15_06_cf"
            b_cf = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.92},
                },
                rd_cf,
            )
            p_cf = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": b_cf["jobId"],
                    "mirna": "hsa-miR-140-5p",
                    "effect": "mimic_50pct",
                    "tfCascadeMode": "off",
                    "evaluateDoseStability": False,
                    "counterfactualEquilibriumMode": "resolved_supply_intervention",
                },
                rd_cf,
            )
            neg_audit = _run_strict_cf_audit_negative_control_self_tests(p_cf["counterfactualEquilibriumSummary"])
            self.assertTrue(neg_audit["positiveControlPassed"])
            self.assertTrue(neg_audit["negativeControl_missingState_rejected"])
            self.assertTrue(neg_audit["negativeControl_occupancyGt1_rejected"])
            self.assertTrue(neg_audit["negativeControl_residual1_0_rejected"])
            self.assertTrue(neg_audit["allNegativeControlsRejected"])

            # (C) `--hela-replicate-matrix` / `--hek-replicate-matrix` ingestion sensitivity:
            # Changing replicate library values MUST alter LOO controls, gene rankings, and `Hits@20`!
            conds = ["mir122", "mir138", "mir200b"]
            genes_rep = [f"G_{k:02d}" for k in range(1, 31)]
            mat_a = root / "rep_a.tsv"
            mat_b = root / "rep_b.tsv"
            hdr = "gene_id\tmir122_rep1\tmir122_rep2\tmir138_rep1\tmir138_rep2\tmir200b_rep1\tmir200b_rep2\n"
            rows_a = [hdr]
            rows_b = [hdr]
            for idx_g, gn in enumerate(genes_rep):
                base_v = 20.0 + idx_g
                m122_a = base_v * (2.2 if idx_g < 5 else 1.0)
                m122_b = base_v * (2.2 if 10 <= idx_g < 15 else 1.0)
                c138_b = base_v * (3.0 if idx_g < 5 else 1.0)
                rows_a.append(f"{gn}\t{m122_a:.2f}\t{m122_a * 1.04:.2f}\t{base_v:.2f}\t{base_v * 0.98:.2f}\t{base_v:.2f}\t{base_v * 1.02:.2f}\n")
                rows_b.append(f"{gn}\t{m122_b:.2f}\t{m122_b * 1.04:.2f}\t{c138_b:.2f}\t{c138_b * 0.98:.2f}\t{c138_b:.2f}\t{c138_b * 1.02:.2f}\n")
            mat_a.write_text("".join(rows_a), encoding="utf-8")
            mat_b.write_text("".join(rows_b), encoding="utf-8")

            spec_lin = {"inputScale": "linear_tpm", "pseudocount": 0.0, "identifierType": "gene_symbol"}
            ds_a = load_replicate_library_matrix_override(mat_a, conds, scale_spec=spec_lin)
            ds_b = load_replicate_library_matrix_override(mat_b, conds, scale_spec=spec_lin)
            self.assertEqual(ds_a["totalLibraryColumnsParsed"], 6)
            ctrl_a = [0.5 * (ds_a["tpm_matrix"][i, 1] + ds_a["tpm_matrix"][i, 2]) for i in range(len(genes_rep))]
            ctrl_b = [0.5 * (ds_b["tpm_matrix"][i, 1] + ds_b["tpm_matrix"][i, 2]) for i in range(len(genes_rep))]
            self.assertNotEqual(ctrl_a[:5], ctrl_b[:5])
            y_up_a = [1 if math.log2((ds_a["tpm_matrix"][i, 0] + 0.1) / (ctrl_a[i] + 0.1)) >= math.log2(1.5) else 0 for i in range(len(genes_rep))]
            y_up_b = [1 if math.log2((ds_b["tpm_matrix"][i, 0] + 0.1) / (ctrl_b[i] + 0.1)) >= math.log2(1.5) else 0 for i in range(len(genes_rep))]
            fixed_scores = [float(30 - i) if i < 5 else 0.0 for i in range(len(genes_rep))]
            h20_a = analysis_mod.compute_tie_aware_topk_metrics(fixed_scores, y_up_a, k=5)["expected_tp_at_k"]
            h20_b = analysis_mod.compute_tie_aware_topk_metrics(fixed_scores, y_up_b, k=5)["expected_tp_at_k"]
            self.assertGreater(h20_a, h20_b + 3.0)


class Round16V1130ScientificRegressionTests(unittest.TestCase):
    """
    Round-16 (v1.13.0, schema 14) scientific regression suite verifying all 8 items
    from the v1.12.0 review (4 pre-release counterexample blockers + 4 statistical/scope upgrades)
    across both NumPy and pure-Python solver paths:
      1) Coupled 5' isomiR selectivity sign-flip discovery & zero false exclusion
      2) Post-alignment physical MRE deduplication on 3'UTR FASTA & 1.5x invariance
      3) Measured (0, 1] cellular AGO2 occupancy symmetry & biological-replicate compositional pooling
      4) Explicit-scale replicate-matrix loader with transcript-first linear inversion
      5-8) Mediation intervention gate, multistage dose audit, Reverse MiRAGE scope & static WCS parity
    """

    def _build_r16_db(self, root: Path) -> Path:
        from scripts.init_db import (
            add_binding_site,
            add_expression_profile,
            add_family,
            add_guide_binding_site,
            add_mirna,
            add_prediction,
            apply_schema,
            seed_tissues,
        )

        db = root / "r16_test.sqlite"
        conn = sqlite3.connect(db)
        apply_schema(conn)
        seed_tissues(conn)
        add_mirna(conn, "hsa-miR-125b-5p", "UCCCUGAGACCCUAACUUGUGA", ["miR-125b-5p"])
        add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
        add_mirna(conn, "hsa-miR-synth411-5p.1", "UAGUAGACCGUAUAGCGUACG", ["miR-synth411-5p.1"])
        add_mirna(conn, "hsa-miR-synth411-5p.2", "AUAGUAGACCGUAUAGCGUACG", ["miR-synth411-5p.2"])
        add_family(conn, "hsa-miR-125b-5p", "miR-125-5p")
        add_family(conn, "hsa-let-7a-5p", "let-7-5p")
        add_family(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1")
        add_family(conn, "hsa-miR-synth411-5p.2", "miR-synth411-5p.2")

        for i in range(1, 8):
            g125 = f"MIR125_T{i:02d}"
            add_prediction(conn, "miR-125-5p", g125, -0.58, 98, 1, f"ENST_{g125}.1", "8mer", "150-157", 1.0)
            add_binding_site(conn, "miR-125-5p", g125, f"ENST_{g125}.1", 150, 157, "8mer", -0.58, -0.58, 1.0, -4.9)
            add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", g125, f"ENST_{g125}.1", 150, 157, "8mer", -0.58, -0.58, 1.0, -4.9)

        add_prediction(conn, "let-7-5p", "LET7_T01", -0.52, 96, 1, "ENST_L7.1", "8mer", "200-207", 1.0)
        add_binding_site(conn, "let-7-5p", "LET7_T01", "ENST_L7.1", 200, 207, "8mer", -0.52, -0.52, 1.0, -4.7)
        add_guide_binding_site(conn, "hsa-let-7a-5p", "let-7-5p", "LET7_T01", "ENST_L7.1", 200, 207, "8mer", -0.52, -0.52, 1.0, -4.7)

        add_prediction(conn, "miR-synth411-5p.1", "DB_SINGLE_8MER", -0.52, 99, 1, "ENST_A.1", "8mer", "80-87", 1.0)
        add_binding_site(conn, "miR-synth411-5p.1", "DB_SINGLE_8MER", "ENST_A.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -4.2)
        add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", "DB_SINGLE_8MER", "ENST_A.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -4.2)

        expr = {
            "ISO_REPORTER": 100.0,
            "BG_CANON_SINK": 100.0,
            "BG_ISOMIR_SINK": 100.0,
            "DB_SINGLE_8MER": 100.0,
            "LET7_T01": 100.0,
            **{f"MIR125_T{i:02d}": 100.0 for i in range(1, 8)},
            **{f"BG_G{i:03d}": 100.0 for i in range(1, 115)},
        }
        add_expression_profile(conn, "liver", "normal", "r16 profile", expr)
        conn.commit()
        conn.close()
        return db

    def test_r16_01_coupled_isomir_antisymmetric_sign_flip_and_zero_false_exclusion(self) -> None:
        """Reviewer Item 1: coupled high-load background UTRs discover both signs (`sign_flip_confirmed`) and NEVER return `sign_flip_excluded` on finite same-sign trials."""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db = self._build_r16_db(root)
            rep_seq = f"{'C' * 40}GUCUACUA{'C' * 40}UCUACUAU{'C' * 40}"
            canon_bind = f"{'C' * 30}GUCUACUA{'C' * 30}GUCUACUA{'C' * 30}"
            iso_bind = f"{'C' * 30}UCUACUAU{'C' * 30}UCUACUAU{'C' * 30}"
            free_utr = "C" * 106
            utr_fasta = (
                f">ISO_REPORTER|ENST_REP.1\n{rep_seq}\n"
                f">BG_CANON_SINK|ENST_BGC_BIND.1\n{canon_bind}\n"
                f">BG_CANON_SINK|ENST_BGC_FREE.1\n{free_utr}\n"
                f">BG_ISOMIR_SINK|ENST_BGI_BIND.1\n{iso_bind}\n"
                f">BG_ISOMIR_SINK|ENST_BGI_FREE.1\n{free_utr}\n"
            )
            np_modes = (True, False) if getattr(analysis_mod, "np", None) is not None else (False,)
            for use_np in np_modes:
                with mock.patch.object(analysis_mod, "HAS_NUMPY", use_np):
                    rd = root / f"iso_np_{use_np}"
                    b = analysis_mod.run_analysis(
                        db,
                        {
                            "tissue": "liver",
                            "condition": "normal",
                            "inputType": "ngs",
                            "dataUseAcknowledged": True,
                            "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500\nhsa-miR-synth411-5p.2,500\n",
                            "baselineRnaText": "Gene_Symbol,TPM\nISO_REPORTER,1000.0\nBG_CANON_SINK,499500.0\nBG_ISOMIR_SINK,499500.0\n",
                            "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.50},
                        },
                        rd,
                    )
                    res_unk = analysis_mod.run_option_isomir(
                        db,
                        {
                            "jobId": b["jobId"],
                            "originalMirna": "hsa-miR-synth411-5p.1",
                            "isomirA": "hsa-miR-synth411-5p.2",
                            "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                            "isomirAPercent": 50,
                            "isomirCandidateMode": "utr_sequence_scan",
                            "utrSequencesText": utr_fasta,
                            "panelGenes": ["ISO_REPORTER"],
                        },
                        rd,
                    )
                    res_100_0 = analysis_mod.run_option_isomir(
                        db,
                        {
                            "jobId": b["jobId"],
                            "originalMirna": "hsa-miR-synth411-5p.1",
                            "isomirA": "hsa-miR-synth411-5p.2",
                            "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                            "isomirAPercent": 50,
                            "isomirCandidateMode": "utr_sequence_scan",
                            "utrSequencesText": utr_fasta,
                            "utrIsoformProfiles": {
                                "BG_CANON_SINK": [
                                    {"transcriptId": "ENST_BGC_BIND.1", "utrLengthNt": 106, "expressionShare": 1.0, "isoformType": "ale"},
                                    {"transcriptId": "ENST_BGC_FREE.1", "utrLengthNt": 106, "expressionShare": 0.0, "isoformType": "ale"},
                                ],
                                "BG_ISOMIR_SINK": [
                                    {"transcriptId": "ENST_BGI_BIND.1", "utrLengthNt": 106, "expressionShare": 0.0, "isoformType": "ale"},
                                    {"transcriptId": "ENST_BGI_FREE.1", "utrLengthNt": 106, "expressionShare": 1.0, "isoformType": "ale"},
                                ],
                            },
                            "panelGenes": ["ISO_REPORTER"],
                        },
                        rd,
                    )
                    res_0_100 = analysis_mod.run_option_isomir(
                        db,
                        {
                            "jobId": b["jobId"],
                            "originalMirna": "hsa-miR-synth411-5p.1",
                            "isomirA": "hsa-miR-synth411-5p.2",
                            "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                            "isomirAPercent": 50,
                            "isomirCandidateMode": "utr_sequence_scan",
                            "utrSequencesText": utr_fasta,
                            "utrIsoformProfiles": {
                                "BG_CANON_SINK": [
                                    {"transcriptId": "ENST_BGC_BIND.1", "utrLengthNt": 106, "expressionShare": 0.0, "isoformType": "ale"},
                                    {"transcriptId": "ENST_BGC_FREE.1", "utrLengthNt": 106, "expressionShare": 1.0, "isoformType": "ale"},
                                ],
                                "BG_ISOMIR_SINK": [
                                    {"transcriptId": "ENST_BGI_BIND.1", "utrLengthNt": 106, "expressionShare": 1.0, "isoformType": "ale"},
                                    {"transcriptId": "ENST_BGI_FREE.1", "utrLengthNt": 106, "expressionShare": 0.0, "isoformType": "ale"},
                                ],
                            },
                            "panelGenes": ["ISO_REPORTER"],
                        },
                        rd,
                    )
                    r_unk = res_unk["panelGeneComparison"][0]
                    r_neg = res_100_0["panelGeneComparison"][0]
                    r_pos = res_0_100["panelGeneComparison"][0]
                    sel_neg = float(r_neg["selectivity_delta_log2fc_isomir_minus_canonical"])
                    sel_pos = float(r_pos["selectivity_delta_log2fc_isomir_minus_canonical"])
                    self.assertLess(sel_neg, -1e-4)
                    self.assertGreater(sel_pos, 1e-4)
                    self.assertNotEqual(r_unk["selectivity_direction_status"], "sign_flip_excluded")
                    self.assertEqual(r_unk["selectivity_direction_status"], "sign_flip_confirmed")
                    self.assertLessEqual(float(r_unk["min_selectivity_delta_log2fc_isomir_minus_canonical"]), sel_neg + 1e-6)
                    self.assertGreaterEqual(float(r_unk["max_selectivity_delta_log2fc_isomir_minus_canonical"]), sel_pos - 1e-6)
                    wit = r_unk.get("selectivity_witness_audit")
                    self.assertIsInstance(wit, dict)
                    self.assertTrue(wit["witnessVerified"])

                    # Coupled same-sign finite evaluation MUST return `unresolved`, NEVER `sign_flip_excluded`:
                    same_sign_fasta = (
                        f">ISO_REPORTER|ENST_REP_ONLY_ORIG.1\n{'C' * 40}GUCUACUA{'C' * 40}\n"
                        f">BG_CANON_SINK|ENST_BGC_BIND.1\n{canon_bind}\n"
                        f">BG_CANON_SINK|ENST_BGC_FREE.1\n{free_utr}\n"
                    )
                    res_same_sign = analysis_mod.run_option_isomir(
                        db,
                        {
                            "jobId": b["jobId"],
                            "originalMirna": "hsa-miR-synth411-5p.1",
                            "isomirA": "hsa-miR-synth411-5p.2",
                            "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                            "isomirAPercent": 50,
                            "isomirCandidateMode": "utr_sequence_scan",
                            "utrSequencesText": same_sign_fasta,
                            "panelGenes": ["ISO_REPORTER"],
                        },
                        rd,
                    )
                    self.assertEqual(
                        res_same_sign["panelGeneComparison"][0]["selectivity_direction_status"],
                        "unresolved",
                    )

    def test_r16_02_physical_mre_deduplication_invariance_and_two_motif_positive_control(self) -> None:
        """Reviewer Item 2: adding DB row `81-88` (`ENST_B.1`) matching the same `80-87` 8mer leaves bound AGO2, log2FC, and 1.5x status invariant; 2nd physical motif increases binding."""
        import shutil
        from scripts.init_db import add_binding_site, add_guide_binding_site

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db1 = self._build_r16_db(root)
            db2 = root / "r16_2rows.sqlite"
            shutil.copy2(db1, db2)
            c2 = sqlite3.connect(db2)
            add_binding_site(c2, "miR-synth411-5p.1", "DB_SINGLE_8MER", "ENST_B.1", 81, 88, "8mer", -0.52, -0.52, 1.0, -4.2)
            add_guide_binding_site(c2, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", "DB_SINGLE_8MER", "ENST_B.1", 81, 88, "8mer", -0.52, -0.52, 1.0, -4.2)
            c2.commit()
            c2.close()

            utr_1motif = f"{'C' * 79}GUCUACUA{'C' * 53}"
            utr_2motif = f"{'C' * 79}GUCUACUA{'C' * 32}GUCUACUA{'C' * 21}"
            fc_1_5 = math.log2(1.5)

            np_modes = (True, False) if getattr(analysis_mod, "np", None) is not None else (False,)
            for use_np in np_modes:
                with mock.patch.object(analysis_mod, "HAS_NUMPY", use_np):
                    b1 = analysis_mod.run_analysis(
                        db1,
                        {
                            "tissue": "liver",
                            "condition": "normal",
                            "inputType": "ngs",
                            "dataUseAcknowledged": True,
                            "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,800\nhsa-let-7a-5p,200\n",
                            "baselineRnaText": "Gene_Symbol,TPM\nDB_SINGLE_8MER,100.0\nBG_G001,999900.0\n",
                            "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                        },
                        root / f"d1_{use_np}",
                    )
                    b2 = analysis_mod.run_analysis(
                        db2,
                        {
                            "tissue": "liver",
                            "condition": "normal",
                            "inputType": "ngs",
                            "dataUseAcknowledged": True,
                            "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,800\nhsa-let-7a-5p,200\n",
                            "baselineRnaText": "Gene_Symbol,TPM\nDB_SINGLE_8MER,100.0\nBG_G001,999900.0\n",
                            "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                        },
                        root / f"d2_{use_np}",
                    )
                    iso1 = analysis_mod.run_option_isomir(
                        db1,
                        {
                            "jobId": b1["jobId"],
                            "originalMirna": "hsa-miR-synth411-5p.1",
                            "isomirA": "hsa-miR-synth411-5p.2",
                            "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                            "isomirAPercent": 50,
                            "isomirCandidateMode": "db_plus_utr_sequence_scan",
                            "utrSequencesText": f">DB_SINGLE_8MER|ENST_A.1\n{utr_1motif}\n",
                            "panelGenes": ["DB_SINGLE_8MER"],
                        },
                        root / f"d1_{use_np}",
                    )
                    iso2 = analysis_mod.run_option_isomir(
                        db2,
                        {
                            "jobId": b2["jobId"],
                            "originalMirna": "hsa-miR-synth411-5p.1",
                            "isomirA": "hsa-miR-synth411-5p.2",
                            "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                            "isomirAPercent": 50,
                            "isomirCandidateMode": "db_plus_utr_sequence_scan",
                            "utrSequencesText": f">DB_SINGLE_8MER|ENST_A.1\n{utr_1motif}\n",
                            "panelGenes": ["DB_SINGLE_8MER"],
                        },
                        root / f"d2_{use_np}",
                    )
                    iso_pos2 = analysis_mod.run_option_isomir(
                        db2,
                        {
                            "jobId": b2["jobId"],
                            "originalMirna": "hsa-miR-synth411-5p.1",
                            "isomirA": "hsa-miR-synth411-5p.2",
                            "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                            "isomirAPercent": 50,
                            "isomirCandidateMode": "db_plus_utr_sequence_scan",
                            "utrSequencesText": f">DB_SINGLE_8MER|ENST_A.1\n{utr_2motif}\n",
                            "panelGenes": ["DB_SINGLE_8MER"],
                        },
                        root / f"d2_{use_np}",
                    )
                    r1 = iso1["panelGeneComparison"][0]
                    r2 = iso2["panelGeneComparison"][0]
                    r_pos = iso_pos2["panelGeneComparison"][0]
                    self.assertAlmostEqual(
                        float(r1["canonical_only_bound_ago2_per_mrna"]),
                        float(r2["canonical_only_bound_ago2_per_mrna"]),
                        places=8,
                    )
                    self.assertAlmostEqual(
                        float(r1["canonical_only_predicted_log2fc"]),
                        float(r2["canonical_only_predicted_log2fc"]),
                        places=6,
                    )
                    self.assertLess(abs(float(r2["canonical_only_predicted_log2fc"])), fc_1_5)
                    self.assertGreater(
                        float(r_pos["canonical_only_bound_ago2_per_mrna"]),
                        float(r2["canonical_only_bound_ago2_per_mrna"]) + 0.20,
                    )
                    self.assertGreater(abs(float(r_pos["canonical_only_predicted_log2fc"])), fc_1_5)

                    # Also check standard perturbation pathway with sequence-backed utrIsoformProfiles:
                    p1 = analysis_mod.run_option_mirna_perturbation(
                        db1,
                        {
                            "jobId": b1["jobId"],
                            "mirna": "hsa-miR-synth411-5p.1",
                            "effect": "down_ko",
                            "tfCascadeMode": "off",
                            "evaluateDoseStability": False,
                            "utrIsoformProfiles": {
                                "DB_SINGLE_8MER": [{"transcriptId": "ENST_A.1", "utrLengthNt": 140, "expressionShare": 1.0, "isoformType": "ale", "sequence": utr_1motif}]
                            },
                        },
                        root / f"d1_{use_np}",
                    )
                    p2 = analysis_mod.run_option_mirna_perturbation(
                        db2,
                        {
                            "jobId": b2["jobId"],
                            "mirna": "hsa-miR-synth411-5p.1",
                            "effect": "down_ko",
                            "tfCascadeMode": "off",
                            "evaluateDoseStability": False,
                            "utrIsoformProfiles": {
                                "DB_SINGLE_8MER": [{"transcriptId": "ENST_A.1", "utrLengthNt": 140, "expressionShare": 1.0, "isoformType": "ale", "sequence": utr_1motif}]
                            },
                        },
                        root / f"d2_{use_np}",
                    )
                    with (root / f"d1_{use_np}" / b1["jobId"] / Path(p1["files"]["changed1_5x"]).name).open("r", encoding="utf-8") as fh1:
                        c15_1 = [x["Gene_Symbol"] for x in csv.DictReader(fh1)]
                    with (root / f"d2_{use_np}" / b2["jobId"] / Path(p2["files"]["changed1_5x"]).name).open("r", encoding="utf-8") as fh2:
                        c15_2 = [x["Gene_Symbol"] for x in csv.DictReader(fh2)]
                    self.assertEqual("DB_SINGLE_8MER" in c15_1, "DB_SINGLE_8MER" in c15_2)
                    with (root / f"d1_{use_np}" / b1["jobId"] / Path(p1["files"]["dataB"]).name).open("r", encoding="utf-8") as fdb1:
                        lfc1 = next(float(x["log2_fold_change"]) for x in csv.DictReader(fdb1) if x["Gene_Symbol"] == "DB_SINGLE_8MER")
                    with (root / f"d2_{use_np}" / b2["jobId"] / Path(p2["files"]["dataB"]).name).open("r", encoding="utf-8") as fdb2:
                        lfc2 = next(float(x["log2_fold_change"]) for x in csv.DictReader(fdb2) if x["Gene_Symbol"] == "DB_SINGLE_8MER")
                    self.assertAlmostEqual(lfc1, lfc2, places=6)

    def test_r16_03_ago2_ip_measured_occupancy_symmetry_and_biological_replicate_pooling(self) -> None:
        """Reviewer Item 3: identical A/B across (0, 1] gives |log2FC| <= 1e-10; 100x resequencing of 1 biological replicate preserves equal-weight composition."""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db = self._build_r16_db(root)
            ip_csv = "miRNA,reads\nhsa-miR-125b-5p,8\nhsa-let-7a-5p,12\nUNANNOTATED_X,80\n"
            for occ_val in (0.10, 0.50, 0.92, 0.98, 1.00):
                rd = root / f"occ_{occ_val}"
                b = analysis_mod.run_analysis(
                    db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ago2_ip",
                        "dataUseAcknowledged": True,
                        "pastedText": ip_csv,
                        "options": {
                            "matchingMode": "continuous_langmuir",
                            "observedCellularAgo2OccupancyFraction": occ_val,
                        },
                    },
                    rd,
                )
                p = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {
                        "jobId": b["jobId"],
                        "mirna": "hsa-miR-125b-5p",
                        "effect": "mimic_35pct",
                        "tfCascadeMode": "off",
                        "evaluateDoseStability": False,
                        "postPerturbationAgo2Ip": {
                            "sampleId": f"SAME_{occ_val}",
                            "replicateCount": 1,
                            "denominatorScope": "all_sequenced_ago2_guides",
                            "observedCellularAgo2OccupancyFraction": occ_val,
                            "csvText": ip_csv,
                        },
                    },
                    rd,
                )
                rz = p["perturbationRealization"]
                self.assertAlmostEqual(float(rz["cellularAgo2OccupancyFractionDataA"]), occ_val, places=6)
                self.assertAlmostEqual(float(rz["cellularAgo2OccupancyFractionDataB"]), occ_val, places=6)
                with (rd / b["jobId"] / Path(p["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                    max_abs = max(abs(float(r["log2_fold_change"])) for r in csv.DictReader(fh))
                self.assertLessEqual(max_abs, 1e-10)

            # Biological replicates `80:20` & `20:80` vs 100x depth on rep2 (`2000:8000`)
            rep_eq = "miRNA,rep1,rep2\nhsa-miR-125b-5p,80,20\nhsa-let-7a-5p,20,80\n"
            rep_100x = "miRNA,rep1,rep2\nhsa-miR-125b-5p,80,2000\nhsa-let-7a-5p,20,8000\n"
            rd_rep = root / "rep_bio"
            b_bio = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ago2_ip",
                    "dataUseAcknowledged": True,
                    "pastedText": rep_eq,
                    "options": {
                        "matchingMode": "continuous_langmuir",
                        "replicateAggregationMode": "biological_replicates",
                        "observedCellularAgo2OccupancyFraction": 0.85,
                    },
                },
                rd_rep,
            )
            p_bio = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": b_bio["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "mimic_25pct",
                    "tfCascadeMode": "off",
                    "evaluateDoseStability": False,
                    "postPerturbationAgo2Ip": {
                        "sampleId": "BIO_100X",
                        "replicateCount": 2,
                        "replicateAggregationMode": "biological_replicates",
                        "denominatorScope": "all_sequenced_ago2_guides",
                        "observedCellularAgo2OccupancyFraction": 0.85,
                        "csvText": rep_100x,
                    },
                },
                rd_rep,
            )
            self.assertAlmostEqual(
                float(p_bio["perturbationRealization"]["perturbedGuideTotalLoadedShare"]),
                0.50,
                places=8,
            )
            post_prov = p_bio["perturbationRealization"]["postPerturbationAgo2IpProvenance"]
            self.assertEqual(post_prov["replicateAggregationMode"], "biological_replicates")
            self.assertAlmostEqual(float(post_prov["perReplicateShareSeByGuide"]["hsa-miR-125b-5p"]), 0.30, places=5)
            with (rd_rep / b_bio["jobId"] / Path(p_bio["files"]["dataB"]).name).open("r", encoding="utf-8") as fh_b:
                max_bio_lfc = max(abs(float(r["log2_fold_change"])) for r in csv.DictReader(fh_b))
            self.assertLessEqual(max_bio_lfc, 1e-10)

            p_pool = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": b_bio["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "effect": "mimic_25pct",
                    "tfCascadeMode": "off",
                    "evaluateDoseStability": False,
                    "postPerturbationAgo2Ip": {
                        "sampleId": "TECH_POOL_100X",
                        "replicateCount": 2,
                        "replicateAggregationMode": "technical_pool",
                        "denominatorScope": "all_sequenced_ago2_guides",
                        "observedCellularAgo2OccupancyFraction": 0.85,
                        "csvText": rep_100x,
                    },
                },
                rd_rep,
            )
            self.assertAlmostEqual(
                float(p_pool["perturbationRealization"]["perturbedGuideTotalLoadedShare"]),
                2080.0 / 10100.0,
                places=6,
            )

    def test_r16_04_replicate_matrix_loader_transcript_first_linear_inversion_and_manifest_gate(self) -> None:
        """Reviewer Item 4: (4, 4) -> (7.75, 0.25) across 2 transcripts yields 8 -> 8 (log2FC = 0.0) in linear, ln, and log2; missing spec raises ValueError."""
        try:
            import numpy as _np_opt
        except ImportError:
            _np_opt = None
        from scripts.run_benchmark_evaluation import load_replicate_library_matrix_override

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            tx_to_gene = {"ENST_TX1": "ISO_SWITCH_G", "ENST_TX2": "ISO_SWITCH_G"}
            for use_np in ((True, False) if _np_opt is not None else (False,)):
                with mock.patch("scripts.run_benchmark_evaluation.np", _np_opt if use_np else None):
                    for scale_name, fn in (
                        ("linear_tpm", lambda x: x),
                        ("ln", lambda x: math.log(x)),
                        ("log2", lambda x: math.log2(x)),
                        ("log10", lambda x: math.log10(x)),
                    ):
                        p_mat = root / f"mat_{scale_name}_{use_np}.tsv"
                        p_mat.write_text(
                            "tx_id\tctrl_rep1\tctrl_rep2\ttrt_rep1\ttrt_rep2\n"
                            f"ENST_TX1\t{fn(4.0):.12f}\t{fn(4.0):.12f}\t{fn(7.75):.12f}\t{fn(7.75):.12f}\n"
                            f"ENST_TX2\t{fn(4.0):.12f}\t{fn(4.0):.12f}\t{fn(0.25):.12f}\t{fn(0.25):.12f}\n"
                            f"UNMAPPED_TX\t{fn(5.0):.12f}\t{fn(5.0):.12f}\t{fn(5.0):.12f}\t{fn(5.0):.12f}\n",
                            encoding="utf-8",
                        )
                        if scale_name == "ln":
                            # Verify companion `.manifest.json` auto-loading as well
                            (root / f"mat_{scale_name}_{use_np}.tsv.manifest.json").write_text(
                                json.dumps({"inputScale": "ln", "pseudocount": 0.0, "identifierType": "transcript_id"}),
                                encoding="utf-8",
                            )
                            res_m = load_replicate_library_matrix_override(p_mat, ["ctrl", "trt"], id_to_gene=tx_to_gene)
                        else:
                            res_m = load_replicate_library_matrix_override(
                                p_mat,
                                ["ctrl", "trt"],
                                id_to_gene=tx_to_gene,
                                scale_spec={"inputScale": scale_name, "pseudocount": 0.0, "identifierType": "transcript_id"},
                            )
                        c_tpm = float(res_m["tpm_matrix"][0, 0])
                        t_tpm = float(res_m["tpm_matrix"][0, 1])
                        self.assertAlmostEqual(c_tpm, 8.0, places=7)
                        self.assertAlmostEqual(t_tpm, 8.0, places=7)
                        lfc_obs = math.log2((t_tpm + 0.1) / (c_tpm + 0.1))
                        self.assertAlmostEqual(lfc_obs, 0.0, places=10)
                        self.assertEqual(res_m["unmappedRowCount"], 1)
                        self.assertEqual(res_m["multiMappedGeneCount"], 1)

            # Missing scale_spec and missing manifest MUST raise ValueError (even when all entries are positive log values!)
            pos_ln_mat = root / "pos_only_ln.tsv"
            pos_ln_mat.write_text("tx_id\tctrl_rep1\ttrt_rep1\nENST_TX1\t1.386294\t2.047693\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                load_replicate_library_matrix_override(pos_ln_mat, ["ctrl", "trt"], id_to_gene=tx_to_gene)

    def test_r16_05_specific_mediation_multistage_dose_and_reverse_scope_static_wcs(self) -> None:
        """Reviewer Items 6 & 7: non-vacuous specific mediation gate, 4-stage dose calibration audit, and Reverse MiRAGE scope + static WCS rank."""
        # (A) Unevaluated mediation MUST be `not_evaluated` (`passed=False`), NEVER vacuous `True`!
        uneval = analysis_mod.verify_specific_mediation_pathway(intact_mediated_lfc=None, mediator_ko_lfc=None)
        self.assertEqual(uneval["status"], "not_evaluated")
        self.assertFalse(uneval["passed"])

        eval_ok = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=-0.045,
            mediator_ko_lfc=0.0,
            unrelated_ko_lfc=-0.044,
            restored_lfc=-0.045,
        )
        self.assertEqual(eval_ok["status"], "evaluated")
        self.assertTrue(eval_ok["passed"])

        # Non-selective collapse when unrelated control KO also collapses -> MUST fail specificity!
        eval_nonspec = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=-0.045,
            mediator_ko_lfc=0.0,
            unrelated_ko_lfc=0.0,
            restored_lfc=-0.045,
        )
        self.assertFalse(eval_nonspec["passed"])

        # (B) Multistage dose calibration series audit & Reverse MiRAGE chronic scope + static WCS rank:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db = self._build_r16_db(root)
            b = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,600\nhsa-let-7a-5p,400\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                root / "rev_dr",
            )
            dr_uncal = analysis_mod.run_option_mimic_dose_response(
                db,
                {"jobId": b["jobId"], "mirna": "hsa-miR-125b-5p", "dosePreset": "standard"},
                root / "rev_dr",
            )
            self.assertFalse(dr_uncal["experimentalConcentrationCalibrated"])
            self.assertEqual(dr_uncal["experimentalDoseCalibrationAudit"]["status"], "uncalibrated_model_internal_only")

            # Without measured `targetSiteOccupancy`, must be `observational_dose_dependence_only` (`experimentalConcentrationCalibrated=False`)!
            dr_obs_only = analysis_mod.run_option_mimic_dose_response(
                db,
                {
                    "jobId": b["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "dosePreset": "standard",
                    "empiricalDoseSeries": [
                        {"extracellularConcentrationNm": 1.0, "intracellularMatureCopies": 800, "ago2LoadedSharePct": 12.0, "directTargetMedianLog2FC": -0.18},
                        {"extracellularConcentrationNm": 5.0, "intracellularMatureCopies": 2600, "ago2LoadedSharePct": 28.0, "directTargetMedianLog2FC": -0.42},
                        {"extracellularConcentrationNm": 25.0, "intracellularMatureCopies": 6500, "ago2LoadedSharePct": 46.0, "directTargetMedianLog2FC": -0.68},
                    ],
                },
                root / "rev_dr",
            )
            self.assertFalse(dr_obs_only["experimentalConcentrationCalibrated"])
            self.assertEqual(dr_obs_only["experimentalDoseCalibrationAudit"]["calibrationStatus"], "observational_dose_dependence_only")

            curve_by_spec = {
                int(round(float(cr["specifiedPoolSharePct"]))): cr
                for cr in dr_uncal["curve"]
            }
            s0_b = float(dr_uncal.get("baselineEndogenousLoadedSharePct") or curve_by_spec[15]["baselineEndogenousLoadedSharePct"])
            emp_rows_cal = []
            for idx_q, (q_spec, occ_v, cp_v) in enumerate(((15, 0.16, 600), (25, 0.28, 1250), (35, 0.42, 2500), (50, 0.58, 4800))):
                r_sh = float(curve_by_spec[q_spec]["realizedLoadedAgo2SharePct"])
                y_lfc = -float(curve_by_spec[q_spec]["meanDirectLog2Drop"])
                c_nm = round(5.0 * max(0.05, r_sh - s0_b) / max(0.2, 99.5 - r_sh), 6)
                emp_rows_cal.append(
                    {
                        "extracellularConcentrationNm": c_nm + idx_q * 1e-6,
                        "intracellularMatureCopies": cp_v,
                        "ago2LoadedSharePct": r_sh,
                        "targetSiteOccupancy": occ_v,
                        "directTargetMedianLog2FC": y_lfc,
                    }
                )
            dr_cal = analysis_mod.run_option_mimic_dose_response(
                db,
                {
                    "jobId": b["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "dosePreset": "standard",
                    "empiricalDoseSeries": emp_rows_cal,
                },
                root / "rev_dr",
            )
            self.assertTrue(dr_cal["experimentalConcentrationCalibrated"])
            self.assertEqual(dr_cal["experimentalDoseCalibrationAudit"]["calibrationStatus"], "experimentally_calibrated_with_heldout_validation")
            self.assertEqual(dr_cal["experimentalDoseCalibrationAudit"]["calibratedShareAxis"], "realizedLoadedAgo2SharePct")

            obs_lfc = {
                **{f"MIR125_T{i:02d}": -0.55 for i in range(1, 8)},
                "LET7_T01": 0.05,
                **{f"BG_G{i:03d}": 0.0 for i in range(1, 115)},
            }
            rev_chronic = analysis_mod.run_option_reverse_mirage(
                db,
                {
                    "jobId": b["jobId"],
                    "customObservedLfc": obs_lfc,
                    "perturbationTimeframe": "chronic",
                },
                root / "rev_dr",
            )
            self.assertFalse(rev_chronic["applicabilityScope"]["inValidatedPrimaryDomain"])
            self.assertEqual(
                rev_chronic["applicabilityScope"]["domainClassification"],
                "out_of_domain_secondary_remodeling_dominated",
            )
            self.assertTrue(any("適用範囲外" in w for w in rev_chronic["warnings"]))
            top0 = rev_chronic["topDrivers"][0]
            self.assertEqual(top0["seed_family"], "miR-125-5p")
            self.assertIn("static_wcs_rank", top0)
            self.assertEqual(int(top0["static_wcs_rank"]), 1)
            self.assertGreater(float(top0["static_wcs_z_score"]), 2.0)


class Round17V1140ScientificRegressionTests(unittest.TestCase):
    """
    Round-17 (v1.14.0, schema 15) scientific regression suite verifying all 6 items
    from the v1.13.0 peer review across both NumPy and pure-Python solver paths:
      1) Priority 1: Physical MRE vs independent affinity-evidence provenance separation;
         1/2/10 transcript-ID replications keep point prediction, range, and
         `affinity_assumption_dependent` 1.5x status invariant while a genuinely
         independent 3rd measurement updates the estimate
      2) Priority 2: >=13 unknown-UTR genes (`12` & `13` genes) save exact witness
         transcript share maps and pass mandatory standalone forward-solver replay
         (`|replayed - reported| <= 1e-8`, identical sign; corrupted shares fail-close)
      3) Challenge 5: Replicate-library loader rejects unnormalized `linear_counts`
         (`10x` depth -> `+3.32 log2FC`), supports `raw_counts_library_size_normalized`
         & `counts_with_effective_length_to_tpm` (`0.0 log2FC` at `10x` depth), and
         aligns `(sampleId, condition, biologicalReplicate, batchId)` across batches
      4) Challenge 6: Fail-closed 4-condition mediation (`status='not_evaluated'` when
         `restored_lfc` or `unrelated_ko_lfc` is `None`), site-level `maskedSiteKeys`
         knockout + individual mediator ranking, and 5-observable dose calibration gate
         (`observational_dose_dependence_only` without `targetSiteOccupancy`,
         `discordant_with_model_curve` on opposite curves)
      5) Challenge 7: Reverse MiRAGE unspecified/auto/unknown timeframe returns
         `domainClassification == 'unknown_scope'` and `inValidatedPrimaryDomain == False`
         while preserving descriptive rankings
      6) Challenge 8: Frozen 6-triplet empirical between-sample covariance SD (immune
         to between-triplet constant heterogeneity), `0`-candidate external cohort
         support with effect-size 95% CIs, and 3-way aligned `miRBooking` scoring
    """

    def _build_r17_db(self, root: Path) -> Path:
        from scripts.init_db import (
            add_binding_site,
            add_expression_profile,
            add_family,
            add_guide_binding_site,
            add_mirna,
            add_prediction,
            apply_schema,
            seed_tissues,
        )

        db_path = root / "r17_ref.sqlite"
        conn = sqlite3.connect(db_path)
        try:
            apply_schema(conn)
            seed_tissues(conn)
            add_mirna(conn, "hsa-miR-125b-5p", "UCCCUGAGACCCUAACUUGUGA", ["miR-125b-5p"])
            add_mirna(conn, "hsa-miR-125a-5p", "UCCCUGAGACCCUUUAACCUGUGA", ["miR-125a-5p"])
            add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
            add_mirna(conn, "hsa-miR-155-5p", "UUAAUGCUAAUCGUGAUAGGGGUU", ["miR-155-5p"])
            add_mirna(conn, "hsa-miR-synth411-5p.1", "UAGUAGACCGUAUAGCGUACG", ["miR-synth411-5p.1"])
            add_mirna(conn, "hsa-miR-synth411-5p.2", "AUAGUAGACCGUAUAGCGUACG", ["miR-synth411-5p.2"])
            add_family(conn, "hsa-miR-125b-5p", "miR-125-5p")
            add_family(conn, "hsa-miR-125a-5p", "miR-125-5p")
            add_family(conn, "hsa-let-7a-5p", "let-7-5p")
            add_family(conn, "hsa-miR-155-5p", "miR-155-5p")
            add_family(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1")
            add_family(conn, "hsa-miR-synth411-5p.2", "miR-synth411-5p.2")
            expr_map: dict[str, float] = {}
            for idx_m in range(1, 8):
                gn = f"MIR125_T{idx_m:02d}"
                expr_map[gn] = 50.0
                add_prediction(conn, "miR-125-5p", gn, -0.58, 99, 1, f"ENST_M{idx_m}.1", "8mer", "60-67", 1.0)
                add_binding_site(conn, "miR-125-5p", gn, f"ENST_M{idx_m}.1", 60, 67, "8mer", -0.58, -0.58, 1.0, -5.0)
                add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", gn, f"ENST_M{idx_m}.1", 60, 67, "8mer", -0.58, -0.58, 1.0, -5.0)
            expr_map["LET7_T01"] = 80.0
            add_prediction(conn, "let-7-5p", "LET7_T01", -0.62, 99, 1, "ENST_L1.1", "8mer", "70-77", 1.0)
            add_binding_site(conn, "let-7-5p", "LET7_T01", "ENST_L1.1", 70, 77, "8mer", -0.62, -0.62, 1.0, -5.2)
            add_guide_binding_site(conn, "hsa-let-7a-5p", "let-7-5p", "LET7_T01", "ENST_L1.1", 70, 77, "8mer", -0.62, -0.62, 1.0, -5.2)
            for idx_b in range(1, 45):
                expr_map[f"BG_G{idx_b:03d}"] = 120.0
            add_expression_profile(conn, "liver", "normal", "Liver", expr_map)
            conn.commit()
        finally:
            conn.close()
        return db_path

    def test_r17_01_discrepant_affinity_provenance_duplication_invariance_and_assumption_dependent_status(self) -> None:
        """Priority 1: 1, 2, 10 transcript-ID copies of lnKd=-4.6 alongside lnKd=-7.5 remain invariant and flag affinity_assumption_dependent; independent 3rd measurement updates."""
        import shutil

        utr_seq_1motif = f"{'C' * 79}GUCUACUA{'C' * 53}"
        fc_15 = math.log2(1.5)
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            base_db = self._build_r17_db(root)

            def _run_affinity_case(tag: str, rows_spec: list[tuple[str, int, int, float, str | None]], use_np: bool = True) -> dict:
                cdb = root / f"db_{tag}_{use_np}.sqlite"
                shutil.copy2(base_db, cdb)
                conn = sqlite3.connect(cdb)
                try:
                    pid = int(conn.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])
                    conn.execute(
                        "INSERT OR REPLACE INTO mrna_expression (profile_id, gene_symbol, tpm, virtual_count, expression_rank) VALUES (?, 'CAND_AFF_G', 100.0, 100, 1)",
                        (pid,),
                    )
                    if any(r[4] is not None for r in rows_spec):
                        for tbl_a in ("target_guide_binding_site", "target_binding_site"):
                            cols_a = {str(r[1]) for r in conn.execute(f"PRAGMA table_info({tbl_a})").fetchall()}
                            if "affinity_source" not in cols_a:
                                conn.execute(f"ALTER TABLE {tbl_a} ADD COLUMN affinity_source TEXT")
                    add_prediction(conn, "miR-synth411-5p.1", "CAND_AFF_G", -0.52, 99, 1, "ENST_A.1", "8mer", "80-87", 1.0)
                    for tx_id, us_i, ue_i, lnkd_i, src_i in rows_spec:
                        add_binding_site(conn, "miR-synth411-5p.1", "CAND_AFF_G", tx_id, us_i, ue_i, "8mer", -0.52, -0.52, 1.0, lnkd_i)
                        add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", "CAND_AFF_G", tx_id, us_i, ue_i, "8mer", -0.52, -0.52, 1.0, lnkd_i)
                        if src_i is not None:
                            conn.execute(
                                "UPDATE target_guide_binding_site SET affinity_source = ? WHERE gene_symbol = 'CAND_AFF_G' AND transcript_id = ?",
                                (src_i, tx_id),
                            )
                            conn.execute(
                                "UPDATE target_binding_site SET affinity_source = ? WHERE gene_symbol = 'CAND_AFF_G' AND transcript_id = ?",
                                (src_i, tx_id),
                            )
                    conn.commit()
                finally:
                    conn.close()
                with mock.patch.object(analysis_mod, "HAS_NUMPY", bool(use_np and getattr(analysis_mod, "np", None) is not None)):
                    rdir = root / f"run_{tag}_{use_np}"
                    b = analysis_mod.run_analysis(
                        cdb,
                        {
                            "tissue": "liver",
                            "condition": "normal",
                            "inputType": "ngs",
                            "dataUseAcknowledged": True,
                            "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500\nhsa-let-7a-5p,500\n",
                            "baselineRnaText": "Gene_Symbol,TPM\nCAND_AFF_G,100.0\nBG_G001,999900.0\n",
                            "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                        },
                        rdir,
                    )
                    iso = analysis_mod.run_option_isomir(
                        cdb,
                        {
                            "jobId": b["jobId"],
                            "originalMirna": "hsa-miR-synth411-5p.1",
                            "isomirA": "hsa-miR-synth411-5p.2",
                            "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                            "isomirAPercent": 50,
                            "isomirCandidateMode": "db_plus_utr_sequence_scan",
                            "utrSequencesText": f">CAND_AFF_G|ENST_A.1\n{utr_seq_1motif}\n",
                            "panelGenes": ["CAND_AFF_G"],
                        },
                        rdir,
                    )
                    return iso["panelGeneComparison"][0]

            # 1) Single estimate lnKd = -4.6 -> < 1.5x, excluded
            r_only_46 = _run_affinity_case("only46", [("ENST_A.1", 80, 87, -4.6, None)])
            self.assertLess(abs(float(r_only_46["canonical_only_predicted_log2fc"])), fc_15)
            self.assertEqual(r_only_46["canonical_1_5x_candidate_status"], "robustly_excluded_1_5x")

            # 2) Add discrepant estimate lnKd = -7.5, then replicate lnKd = -4.6 across 1, 2, 10 transcript IDs & shifted coords
            results_by_dup: dict[tuple[int, bool], dict] = {}
            for use_np in (True, False):
                for n_dup in (1, 2, 10):
                    rows = [("ENST_STRONG.1", 80, 87, -7.5, None)] + [
                        (f"ENST_ORIG_{k + 1}.1", 80 + (k % 2), 87 + (k % 2), -4.6, None) for k in range(n_dup)
                    ]
                    results_by_dup[(n_dup, use_np)] = _run_affinity_case(f"dup{n_dup}", rows, use_np=use_np)

            ref_pt = float(results_by_dup[(1, True)]["canonical_only_predicted_log2fc"])
            ref_lo = float(results_by_dup[(1, True)]["canonical_affinity_min_predicted_log2fc"])
            ref_hi = float(results_by_dup[(1, True)]["canonical_affinity_max_predicted_log2fc"])
            self.assertGreaterEqual(abs(ref_pt), fc_15)
            self.assertLess(abs(ref_hi), fc_15)
            self.assertGreaterEqual(abs(ref_lo), fc_15)
            for key_d, rec_d in results_by_dup.items():
                self.assertAlmostEqual(float(rec_d["canonical_only_predicted_log2fc"]), ref_pt, places=9, msg=str(key_d))
                self.assertAlmostEqual(float(rec_d["canonical_affinity_min_predicted_log2fc"]), ref_lo, places=9, msg=str(key_d))
                self.assertAlmostEqual(float(rec_d["canonical_affinity_max_predicted_log2fc"]), ref_hi, places=9, msg=str(key_d))
                self.assertEqual(rec_d["canonical_1_5x_candidate_status"], "affinity_assumption_dependent")
                self.assertTrue(rec_d["affinity_assumption_dependent_1_5x"])

            # 3) Adding a genuinely independent new measurement (either new lnKd=-7.2 OR explicit distinct affinity_source) updates point prediction!
            r_indep_val = _run_affinity_case(
                "indep_val",
                [("ENST_STRONG.1", 80, 87, -7.5, None)]
                + [(f"ENST_ORIG_{k + 1}.1", 80, 87, -4.6, None) for k in range(10)]
                + [("ENST_RBNS_NEW.1", 80, 87, -7.2, None)],
            )
            self.assertGreater(abs(float(r_indep_val["canonical_only_predicted_log2fc"]) - ref_pt), 0.01)

            r_indep_src = _run_affinity_case(
                "indep_src",
                [("ENST_STRONG.1", 80, 87, -7.5, "cnn_mcgeary_2019")]
                + [(f"ENST_ORIG_{k + 1}.1", 80, 87, -4.6, "legacy_prior_v1") for k in range(10)]
                + [("ENST_RBNS_WETLAB.1", 80, 87, -7.5, "rbns_wetlab_2026")],
            )
            self.assertGreater(abs(float(r_indep_src["canonical_only_predicted_log2fc"])), abs(ref_pt) + 0.02)

    def test_r17_02_witness_share_vector_standalone_replay_12_and_13_unknown_utr_genes(self) -> None:
        """Priority 2: Both 12 and 13 unknown-UTR genes replay negative & positive witnesses within <= 1e-8 and identical sign."""
        utr_orig = f"{'C' * 35}GUCUACUA{'C' * 35}"
        utr_iso = f"{'C' * 35}UCUACUAU{'C' * 35}"
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db = self._build_r17_db(root)
            conn = sqlite3.connect(db)
            try:
                pid = int(conn.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])
                for i_g in range(1, 14):
                    conn.execute(
                        "INSERT OR REPLACE INTO mrna_expression (profile_id, gene_symbol, tpm, virtual_count, expression_rank) VALUES (?, ?, 1000.0, 1000, 1)",
                        (pid, f"RPT_{i_g:02d}"),
                    )
                conn.commit()
            finally:
                conn.close()

            np_modes = (True, False) if getattr(analysis_mod, "np", None) is not None else (False,)
            for use_np in np_modes:
                with mock.patch.object(analysis_mod, "HAS_NUMPY", use_np):
                    for n_genes in ((12, 13) if use_np else (13,)):
                        rna_txt = "Gene_Symbol,TPM\n" + "".join(f"RPT_{i_g:02d},1000.0\n" for i_g in range(1, n_genes + 1))
                        fasta_txt = "".join(
                            f">RPT_{i_g:02d}|ENST_RPT_{i_g:02d}_ORIG.1\n{utr_orig}\n"
                            f">RPT_{i_g:02d}|ENST_RPT_{i_g:02d}_ISO.1\n{utr_iso}\n"
                            for i_g in range(1, n_genes + 1)
                        )
                        for mm in (("loading_competition_only", "no_competition") if use_np else ("loading_competition_only",)):
                            rdir = root / f"p2_{use_np}_{n_genes}_{mm[:4]}"
                            b = analysis_mod.run_analysis(
                                db,
                                {
                                    "tissue": "liver",
                                    "condition": "normal",
                                    "inputType": "ngs",
                                    "dataUseAcknowledged": True,
                                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,600\nhsa-let-7a-5p,400\n",
                                    "baselineRnaText": rna_txt,
                                    "options": {
                                        "matchingMode": mm,
                                        "activeMirnaFraction": 0.50,
                                        "maxMirnaMolecules": 4000,
                                        "maxMrnaMolecules": 10000,
                                    },
                                },
                                rdir,
                            )
                            unk = analysis_mod.run_option_isomir(
                                db,
                                {
                                    "jobId": b["jobId"],
                                    "originalMirna": "hsa-miR-synth411-5p.1",
                                    "isomirA": "hsa-miR-synth411-5p.2",
                                    "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                                    "isomirAPercent": 50,
                                    "isomirCandidateMode": "utr_sequence_scan",
                                    "utrSequencesText": fasta_txt,
                                    "panelGenes": ["RPT_01"],
                                },
                                rdir,
                            )
                            rec = unk["panelGeneComparison"][0]
                            wit = rec["selectivity_witness_audit"]
                            self.assertEqual(rec["selectivity_direction_status"], "sign_flip_confirmed")
                            self.assertTrue(wit["witnessVerified"])
                            neg_shares = wit["negativeWitnessShareByGene"]
                            pos_shares = wit["positiveWitnessShareByGene"]
                            # Saved shares for RPT_01 MUST NOT be nominal 50:50!
                            self.assertNotAlmostEqual(float(neg_shares["RPT_01"]["ENST_RPT_01_ORIG.1"]), 0.5, places=2)

                            # Standalone forward replay using saved witness shares directly
                            rep_neg = analysis_mod.run_option_isomir(
                                db,
                                {
                                    "jobId": b["jobId"],
                                    "originalMirna": "hsa-miR-synth411-5p.1",
                                    "isomirA": "hsa-miR-synth411-5p.2",
                                    "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                                    "isomirAPercent": 50,
                                    "isomirCandidateMode": "utr_sequence_scan",
                                    "utrSequencesText": fasta_txt,
                                    "utrIsoformProfiles": neg_shares,
                                    "panelGenes": ["RPT_01"],
                                },
                                rdir,
                            )["panelGeneComparison"][0]
                            rep_pos = analysis_mod.run_option_isomir(
                                db,
                                {
                                    "jobId": b["jobId"],
                                    "originalMirna": "hsa-miR-synth411-5p.1",
                                    "isomirA": "hsa-miR-synth411-5p.2",
                                    "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                                    "isomirAPercent": 50,
                                    "isomirCandidateMode": "utr_sequence_scan",
                                    "utrSequencesText": fasta_txt,
                                    "utrIsoformProfiles": pos_shares,
                                    "panelGenes": ["RPT_01"],
                                },
                                rdir,
                            )["panelGeneComparison"][0]
                            v_neg_rep = float(rep_neg["selectivity_delta_log2fc_isomir_minus_canonical"])
                            v_pos_rep = float(rep_pos["selectivity_delta_log2fc_isomir_minus_canonical"])
                            v_neg_target = float(wit["negativeWitnessSelectivityDeltaUnrounded"])
                            v_pos_target = float(wit["positiveWitnessSelectivityDeltaUnrounded"])
                            self.assertLess(v_neg_rep, -1e-4)
                            self.assertGreater(v_pos_rep, 1e-4)
                            self.assertLessEqual(abs(v_neg_rep - v_neg_target), 1e-8)
                            self.assertLessEqual(abs(v_pos_rep - v_pos_target), 1e-8)

    def test_r17_03_replicate_loader_count_depth_invariance_and_batch_alignment(self) -> None:
        """Challenge 5: Reject unnormalized linear_counts; verify 10x sequencing-depth invariance on CPM & effective-length TPM."""
        try:
            import numpy as _np_opt
        except ImportError:
            _np_opt = None
        from scripts.run_benchmark_evaluation import load_replicate_library_matrix_override

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            p_cnt = root / "counts_10x.tsv"
            p_cnt.write_text(
                "tx_id\teffective_length\tctrl_b1_r1\tctrl_b2_r1\ttrt_b1_r1\ttrt_b2_r1\n"
                "TX_G1_A\t1000\t400\t4000\t4000\t400\n"
                "TX_G1_B\t1000\t400\t4000\t4000\t400\n"
                "TX_G2\t2000\t1200\t12000\t12000\t1200\n",
                encoding="utf-8",
            )
            tx_map = {"TX_G1_A": "GENE_1", "TX_G1_B": "GENE_1", "TX_G2": "GENE_2"}
            with self.assertRaises(ValueError):
                load_replicate_library_matrix_override(
                    p_cnt,
                    ["ctrl", "trt"],
                    id_to_gene=tx_map,
                    scale_spec={"inputScale": "linear_counts", "pseudocount": 0.0, "identifierType": "transcript_id"},
                )
            for use_np in ((True, False) if _np_opt is not None else (False,)):
                with mock.patch("scripts.run_benchmark_evaluation.np", _np_opt if use_np else None):
                    for sc_mode in ("raw_counts_library_size_normalized", "counts_with_effective_length_to_tpm"):
                        res_c = load_replicate_library_matrix_override(
                            p_cnt,
                            ["ctrl", "trt"],
                            id_to_gene=tx_map,
                            scale_spec={
                                "inputScale": sc_mode,
                                "pseudocount": 0.0,
                                "identifierType": "transcript_id",
                                "libraryDesign": [
                                    {"column": "ctrl_b1_r1", "sampleId": "GSM1", "condition": "ctrl", "biologicalReplicate": "r1", "batchId": "b1"},
                                    {"column": "ctrl_b2_r1", "sampleId": "GSM2", "condition": "ctrl", "biologicalReplicate": "r1", "batchId": "b2"},
                                    {"column": "trt_b1_r1", "sampleId": "GSM3", "condition": "trt", "biologicalReplicate": "r1", "batchId": "b1"},
                                    {"column": "trt_b2_r1", "sampleId": "GSM4", "condition": "trt", "biologicalReplicate": "r1", "batchId": "b2"},
                                ],
                            },
                        )
                        self.assertEqual(res_c["appliedScaleSpec"]["distinctBatchesDetected"], ["b1", "b2"])
                        for gi in range(2):
                            c_v = float(res_c["tpm_matrix"][gi, 0])
                            t_v = float(res_c["tpm_matrix"][gi, 1])
                            self.assertAlmostEqual(math.log2((t_v + 0.1) / (c_v + 0.1)), 0.0, places=10)

    def test_r17_04_four_condition_mediation_site_knockout_and_five_observable_dose_calibration_gates(self) -> None:
        """Challenge 6: Fail-closed mediation when restored/unrelated missing + site-level knockout + 5-observable dose calibration gates."""
        # (A) Partial scalar mediation inputs MUST return `status='not_evaluated'`, `passed=False`!
        part_med = analysis_mod.verify_specific_mediation_pathway(intact_mediated_lfc=0.04, mediator_ko_lfc=0.0)
        self.assertEqual(part_med["status"], "not_evaluated")
        self.assertEqual(part_med["restorationExact"], "not_evaluated")
        self.assertFalse(part_med["passed"])

        # (B) Dose calibration negative & positive gates:
        no_occ = analysis_mod.evaluate_multistage_dose_calibration_series(
            [
                {"doseNm": 1.0, "ago2LoadedSharePct": 10.0, "targetLog2FC": -0.15},
                {"doseNm": 5.0, "ago2LoadedSharePct": 25.0, "targetLog2FC": -0.38},
                {"doseNm": 25.0, "ago2LoadedSharePct": 48.0, "targetLog2FC": -0.66},
            ],
            model_curve_rows=[
                {"poolSharePct": 10.0, "meanDirectLog2FC": -0.14},
                {"poolSharePct": 25.0, "meanDirectLog2FC": -0.37},
                {"poolSharePct": 48.0, "meanDirectLog2FC": -0.65},
            ],
        )
        self.assertFalse(no_occ["experimentalConcentrationCalibrated"])
        self.assertEqual(no_occ["calibrationStatus"], "observational_dose_dependence_only")

        opp_curve = analysis_mod.evaluate_multistage_dose_calibration_series(
            [
                {"doseNm": 1.0, "ago2LoadedSharePct": 10.0, "targetSiteOccupancy": 0.12, "targetLog2FC": -0.15},
                {"doseNm": 5.0, "ago2LoadedSharePct": 25.0, "targetSiteOccupancy": 0.30, "targetLog2FC": -0.38},
                {"doseNm": 25.0, "ago2LoadedSharePct": 48.0, "targetSiteOccupancy": 0.55, "targetLog2FC": -0.66},
            ],
            model_curve_rows=[
                {"poolSharePct": 10.0, "meanDirectLog2FC": -0.70},
                {"poolSharePct": 25.0, "meanDirectLog2FC": -0.30},
                {"poolSharePct": 48.0, "meanDirectLog2FC": +0.15},
            ],
        )
        self.assertFalse(opp_curve["experimentalConcentrationCalibrated"])
        self.assertEqual(opp_curve["calibrationStatus"], "discordant_with_model_curve")

        # (C) Live site-level mediation (`maskedSiteKeys`) + individual mediator ranking:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db = self._build_r17_db(root)
            conn = sqlite3.connect(db)
            try:
                pid = int(conn.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])
                conn.execute(
                    "INSERT OR REPLACE INTO mrna_expression (profile_id, gene_symbol, tpm, virtual_count, expression_rank) VALUES (?, 'GENE_SPONGE', 350000.0, 350000, 1)",
                    (pid,),
                )
                conn.execute(
                    "INSERT OR REPLACE INTO mrna_expression (profile_id, gene_symbol, tpm, virtual_count, expression_rank) VALUES (?, 'GENE_MEDIATED', 20000.0, 20000, 1)",
                    (pid,),
                )
                add_prediction(conn, "miR-125-5p", "GENE_SPONGE", -0.60, 99, 1, "ENST_SPG.1", "8mer", "100-107", 1.0)
                add_binding_site(conn, "miR-125-5p", "GENE_SPONGE", "ENST_SPG.1", 100, 107, "8mer", -0.60, -0.60, 1.0, -6.5)
                add_guide_binding_site(conn, "hsa-miR-125a-5p", "miR-125-5p", "GENE_SPONGE", "ENST_SPG.1", 100, 107, "8mer", -0.60, -0.60, 1.0, -6.5)
                add_prediction(conn, "let-7-5p", "GENE_SPONGE", -0.60, 99, 1, "ENST_SPG.1", "8mer", "104-111", 1.0)
                add_binding_site(conn, "let-7-5p", "GENE_SPONGE", "ENST_SPG.1", 104, 111, "8mer", -0.60, -0.60, 1.0, -6.5)
                add_guide_binding_site(conn, "hsa-let-7a-5p", "let-7-5p", "GENE_SPONGE", "ENST_SPG.1", 104, 111, "8mer", -0.60, -0.60, 1.0, -6.5)
                add_prediction(conn, "let-7-5p", "GENE_MEDIATED", -0.65, 99, 1, "ENST_MED.1", "8mer", "200-207", 1.0)
                add_binding_site(conn, "let-7-5p", "GENE_MEDIATED", "ENST_MED.1", 200, 207, "8mer", -0.65, -0.65, 1.0, -6.5)
                add_guide_binding_site(conn, "hsa-let-7a-5p", "let-7-5p", "GENE_MEDIATED", "ENST_MED.1", 200, 207, "8mer", -0.65, -0.65, 1.0, -6.5)
                conn.commit()
            finally:
                conn.close()

            live_med = analysis_mod.verify_specific_mediation_pathway(
                db,
                root / "med_live",
                base_payload={
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,100\nhsa-miR-125a-5p,600\nhsa-let-7a-5p,300\nhsa-miR-155-5p,50\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nGENE_SPONGE,350000.0\nGENE_MEDIATED,20000.0\nBG_G001,630000.0\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.90},
                },
                perturbation_payload={
                    "mirna": "hsa-miR-125b-5p",
                    "perturbFamily": False,
                    "effect": "mimic_50pct",
                    "tfCascadeMode": "off",
                    "evaluateDoseStability": False,
                    "counterfactualEquilibriumMode": "resolved_supply_intervention",
                },
                target_gene="GENE_MEDIATED",
                channel_column="sibling_family_log2fc",
                candidate_mediator_sites=[("hsa-let-7a-5p", "GENE_MEDIATED", 200, 207)],
                unrelated_control_guides=["hsa-miR-155-5p"],
                rank_individual_mediators=True,
            )
            self.assertEqual(live_med["status"], "evaluated")
            self.assertTrue(live_med["passed"])
            self.assertAlmostEqual(float(live_med["mediatorKnockoutAttributionLog2FC"]), 0.0, places=10)
            self.assertTrue(live_med["restorationExact"])
            self.assertEqual(len(live_med["individualMediatorContributions"]), 1)

    def test_r17_05_reverse_mirage_unknown_scope_gate(self) -> None:
        """Challenge 7: Unspecified/auto/unknown timeframe MUST return domainClassification='unknown_scope' and inValidatedPrimaryDomain=False."""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db = self._build_r17_db(root)
            b = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,600\nhsa-let-7a-5p,400\n",
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                root / "rev_scope",
            )
            obs_lfc = {
                **{f"MIR125_T{i:02d}": -0.55 for i in range(1, 8)},
                "LET7_T01": 0.05,
                **{f"BG_G{i:03d}": 0.0 for i in range(1, 45)},
            }
            for tf_opt in (None, "auto", "unknown"):
                req = {"jobId": b["jobId"], "customObservedLfc": obs_lfc}
                if tf_opt is not None:
                    req["perturbationTimeframe"] = tf_opt
                res_u = analysis_mod.run_option_reverse_mirage(db, req, root / "rev_scope")
                self.assertFalse(res_u["inValidatedPrimaryDomain"])
                self.assertEqual(res_u["domainClassification"], "unknown_scope")
                self.assertEqual(res_u["topDrivers"][0]["seed_family"], "miR-125-5p")

            res_acute = analysis_mod.run_option_reverse_mirage(
                db,
                {"jobId": b["jobId"], "customObservedLfc": obs_lfc, "perturbationTimeframe": "acute"},
                root / "rev_scope",
            )
            self.assertTrue(res_acute["inValidatedPrimaryDomain"])
            self.assertEqual(res_acute["domainClassification"], "validated_primary_acute_domain")

    def test_r17_06_between_sample_panel_variance_zero_candidate_external_cohort_and_3way_mirbooking(self) -> None:
        """Challenge 8: Between-sample frozen triplet variance separates sample noise from between-triplet spread; external evaluator handles 0-candidate cohorts + 3-way miRBooking."""
        import random as _py_random
        from scripts.run_benchmark_evaluation import (
            compute_frozen_panel_between_sample_variance,
            evaluate_external_mock_validation_manifest,
        )

        # (A) Huge between-triplet mean differences (+3.0 vs -3.0) with tight within-gene between-sample noise (~0.02)
        # MUST yield betweenSampleCompositeContrastSdLog2FC ~ 0.02, NOT ~ 3.0!
        rng_py = _py_random.Random(42)
        genes_syn = ["A1_1", "A2_1", "A1_2", "A2_2", "A1_3", "A2_3"]
        base_means = [200.0, 25.0, 25.0, 200.0, 150.0, 40.0]
        mat_syn = [[bm * (2.0 ** rng_py.gauss(0.0, 0.02)) for _ in range(12)] for bm in base_means]
        triplets_syn = [
            {
                "cohort": "SYN_COH",
                "perturbedMirna": "hsa-let-7a-5p",
                "arm1_mirageHigh_calibratedLinearLow": {"gene": f"A1_{k}"},
                "arm2_calibratedLinearHigh_mirageLow": {"gene": f"A2_{k}"},
            }
            for k in (1, 2, 3)
        ]
        var_res = compute_frozen_panel_between_sample_variance(
            triplets_syn,
            {"SYN_COH": {"genes": genes_syn, "columns": [f"s{j}" for j in range(12)], "tpm_matrix": mat_syn}},
        )
        self.assertLess(float(var_res["betweenSampleCompositeContrastSdLog2FC"]), 0.05)

        # (B) External mock manifest with both a multi-target cohort AND a 0-candidate cohort (`cel-lsy-6`)
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db = self._build_r17_db(root)
            (root / "srna.csv").write_text("miRNA,reads\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n", encoding="utf-8")
            mock_lines = ["gene\tm1\tm2\tm3"] + [f"MIR125_T{i:02d}\t50.0\t51.0\t49.0" for i in range(1, 8)] + [
                f"BG_G{i:03d}\t120.0\t121.0\t119.0" for i in range(1, 15)
            ]
            trt_lines = ["gene\tt1\tt2\tt3"] + [f"MIR125_T{i:02d}\t30.0\t31.0\t29.0" for i in range(1, 8)] + [
                f"BG_G{i:03d}\t120.5\t120.0\t119.5" for i in range(1, 15)
            ]
            (root / "mock.tsv").write_text("\n".join(mock_lines) + "\n", encoding="utf-8")
            (root / "trt.tsv").write_text("\n".join(trt_lines) + "\n", encoding="utf-8")
            manifest = root / "ext_manifest.json"
            manifest.write_text(
                json.dumps(
                    {
                        "cohorts": [
                            {
                                "cohortId": "EXT_POS_MIR125",
                                "cellLine": "HeLa",
                                "perturbedMirna": "hsa-miR-125b-5p",
                                "perturbationTimeframe": "acute",
                                "baselineSmallRnaCsv": "srna.csv",
                                "mockControlTsv": "mock.tsv",
                                "treatedTsv": "trt.tsv",
                            },
                            {
                                "cohortId": "EXT_ZERO_CAND_LSY6",
                                "cellLine": "HeLa",
                                "perturbedMirna": "cel-lsy-6",
                                "perturbationTimeframe": "acute",
                                "baselineSmallRnaCsv": "srna.csv",
                                "mockControlTsv": "mock.tsv",
                                "treatedTsv": "trt.tsv",
                            },
                        ]
                    }
                ),
                encoding="utf-8",
            )
            conn = sqlite3.connect(db)
            try:
                db_hash = analysis_mod.compute_reference_db_content_hash(db)
                ext_out = evaluate_external_mock_validation_manifest(manifest, conn, db, root / "ext_runs", db_hash)
            finally:
                conn.close()
            self.assertTrue(ext_out["executed"])
            c_pos, c_zero = ext_out["cohortResults"]
            self.assertGreater(c_pos["directTargetCandidateCount"], 0)
            self.assertIsNotNone(c_pos["effectSizeSummaryWith95Ci"]["ci95"][0])
            self.assertTrue(c_pos["threeWayMirbookingInputAlignment"]["threeWayInputAlignmentVerified"])
            self.assertEqual(c_zero["directTargetCandidateCount"], 0)
            self.assertTrue(c_zero["zeroCandidateCondition"])
            self.assertTrue(c_zero["threeWayMirbookingInputAlignment"]["threeWayInputAlignmentVerified"])


class Round18V1150ScientificRegressionTests(unittest.TestCase):
    """
    Round-18 (v1.15.0, schema 16) scientific regression suite verifying all 7 items
    from the v1.14.0 peer review across both NumPy and pure-Python solver paths:
      1) Item 1: Multi-site independent affinity bounds (`REP_G` 100 TPM + `COMP_G` 15,000 TPM,
         each with independent `lnKd in {-3, -8}`): captures anti-phase `(-8, -3) -> -0.768020`
         (`> 1.5x`) and `(-3, -8) -> -0.015991`, flags `affinity_assumption_dependent` instead of
         false `robustly_excluded_1_5x`, verifies competitor-only discrepancy propagation,
         shared-calibration lockstep mode, and `undetermined_unbounded_affinity_space` for >32 combinations
      2) Item 2: Unseen unique-dose holdout (`1, 1, 10, 10 nM` rejected; shared-dose & shared-culture
         replicates held out together) and unified `realizedLoadedAgo2SharePct` calibration axis
         (`discordant_realized_share_domain` when empirical share `9..67%` misses model `>=96%`)
      3) Item 3: Pre-mapping full-library denominator locking in `load_replicate_library_matrix_override`
         (`100`-count reporter in `1,000`-count library stays `log2FC == 0.0` whether `800/0` gene is
         in `id_to_gene` or not; positive-count missing `effective_length` fails closed; mapped/unmapped
         mass recorded; `median_of_ratios` DE separated from molar `tpm_matrix`)
      4) Item 4: Unified `assess_sample_design_identifiability` (`ctrl` batchA vs `trt` batchB returns `NA`
         for treatment effect and 95% CI; omitted timeframe -> `unknown_scope`; sample/donor-unit 95% CI)
      5) Item 5: Zero excluded-column leakage in `compute_frozen_panel_between_sample_variance`
         (`4th` excluded column `10 -> 1000` gives `0.0` change in both single-triplet SD and composite SD;
         chi-square 95% CI + `exploratory_proxy_pending_mock_replicates`)
      6) Item 6: External `miRBooking` provenance verification, `0`-overlap `NA` (`None`), partial-overlap
         shared-subset comparison, and `inhibitor` (`down_kd`) modality support
      7) Item 7: Empty `candidate_mediator_sites` fails closed (`not_evaluated_empty_site_list`, `passed=False`)
         and separates `inModelSiteSetDependencyVerified`, `dominantSingleGuideIdentifiableInModel`,
         and `experimentalIntracellularMediationProven`
    """

    def _build_r18_db(self, root: Path) -> Path:
        from scripts.init_db import (
            add_binding_site,
            add_expression_profile,
            add_family,
            add_guide_binding_site,
            add_mirna,
            add_prediction,
            apply_schema,
            seed_tissues,
        )

        db = root / "r18_ref.sqlite"
        conn = sqlite3.connect(db)
        try:
            apply_schema(conn)
            seed_tissues(conn)
            add_mirna(conn, "hsa-miR-125b-5p", "UCCCUGAGACCCUAACUUGUGA", ["miR-125b-5p"])
            add_mirna(conn, "hsa-miR-125a-5p", "UCCCUGAGACCCUUUAACCUGUGA", ["miR-125a-5p"])
            add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
            add_mirna(conn, "hsa-miR-155-5p", "UUAAUGCUAAUCGUGAUAGGGGUU", ["miR-155-5p"])
            add_mirna(conn, "hsa-miR-synth411-5p.1", "UAGUAGACCGUAUAGCGUACG", ["miR-synth411-5p.1"])
            add_mirna(conn, "hsa-miR-synth411-5p.2", "AUAGUAGACCGUAUAGCGUACG", ["miR-synth411-5p.2"])
            add_family(conn, "hsa-miR-125b-5p", "miR-125-5p")
            add_family(conn, "hsa-miR-125a-5p", "miR-125-5p")
            add_family(conn, "hsa-let-7a-5p", "let-7-5p")
            add_family(conn, "hsa-miR-155-5p", "miR-155-5p")
            add_family(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1")
            add_family(conn, "hsa-miR-synth411-5p.2", "miR-synth411-5p.2")
            expr_map: dict[str, float] = {}
            for i in range(1, 8):
                g = f"MIR125_T{i:02d}"
                expr_map[g] = 40.0
                add_prediction(conn, "miR-125-5p", g, -0.55, 99, 1, f"ENST_M125_{i}.1", "8mer", "120-127", 1.0)
                add_binding_site(conn, "miR-125-5p", g, f"ENST_M125_{i}.1", 120, 127, "8mer", -0.55, -0.55, 1.0, -5.0)
                add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", g, f"ENST_M125_{i}.1", 120, 127, "8mer", -0.55, -0.55, 1.0, -5.0)
            for j in range(1, 35):
                expr_map[f"BG_G{j:03d}"] = 100.0
            add_expression_profile(conn, "liver", "normal", "Normal Liver", expr_map)
            conn.commit()
        finally:
            conn.close()
        return db

    def test_r18_01_multi_site_independent_affinity_antiphase_witness_and_unbounded_gate(self) -> None:
        """Item 1: Exact reviewer counterexample (`REP_G` 100 TPM + `COMP_G` 15,000 TPM, `lnKd in {-3, -8}`) across NumPy & pure-Python."""
        import shutil
        from scripts.init_db import add_binding_site, add_guide_binding_site, add_prediction
        orig_np = analysis_mod.np
        utr_1m = f"{'C' * 79}GUCUACUA{'C' * 53}"
        fc_15 = math.log2(1.5)
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # (A) Exact 2-gene independent multi-site counterexample + shared-calibration lockstep mode
            db = self._build_r18_db(root)
            conn = sqlite3.connect(db)
            try:
                pid = int(conn.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])
                for gn, tpm_v in (("REP_G", 100.0), ("COMP_G", 15000.0)):
                    conn.execute(
                        "INSERT OR REPLACE INTO mrna_expression (profile_id, gene_symbol, tpm, virtual_count, expression_rank) VALUES (?, ?, ?, 100, 1)",
                        (pid, gn, tpm_v),
                    )
                    add_prediction(conn, "miR-synth411-5p.1", gn, -0.52, 99, 1, f"{gn}_TXA.1", "8mer", "80-87", 1.0)
                    add_binding_site(conn, "miR-synth411-5p.1", gn, f"{gn}_TXA.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -3.0)
                    add_binding_site(conn, "miR-synth411-5p.1", gn, f"{gn}_TXB.1", 81, 88, "8mer", -0.52, -0.52, 1.0, -8.0)
                    add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", gn, f"{gn}_TXA.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -3.0)
                    add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", gn, f"{gn}_TXB.1", 81, 88, "8mer", -0.52, -0.52, 1.0, -8.0)
                conn.commit()
            finally:
                conn.close()

            np_modes = (True, False) if getattr(analysis_mod, "np", None) is not None else (False,)
            for use_np in np_modes:
                with mock.patch.object(analysis_mod, "HAS_NUMPY", use_np):
                    b = analysis_mod.run_analysis(
                        db,
                        {
                            "tissue": "liver",
                            "condition": "normal",
                            "inputType": "ngs",
                            "dataUseAcknowledged": True,
                            "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500\nhsa-let-7a-5p,500\n",
                            "baselineRnaText": "Gene_Symbol,TPM\nREP_G,100.0\nCOMP_G,15000.0\nBG_G001,984900.0\n",
                            "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                        },
                        root / f"runs_np_{use_np}",
                    )
                    iso_ind = analysis_mod.run_option_isomir(
                        db,
                        {
                            "jobId": b["jobId"],
                            "originalMirna": "hsa-miR-synth411-5p.1",
                            "isomirA": "hsa-miR-synth411-5p.2",
                            "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                            "isomirAPercent": 50,
                            "isomirCandidateMode": "db_plus_utr_sequence_scan",
                            "utrSequencesText": f">REP_G|REP_G_TXA.1\n{utr_1m}\n>COMP_G|COMP_G_TXA.1\n{utr_1m}\n",
                            "panelGenes": ["REP_G", "COMP_G"],
                        },
                        root / f"runs_np_{use_np}",
                    )
                    rep_row = next(r for r in iso_ind["panelGeneComparison"] if r["Gene_Symbol"] == "REP_G")
                    self.assertAlmostEqual(float(rep_row["canonical_affinity_min_predicted_log2fc"]), -0.768020, places=5)
                    self.assertAlmostEqual(float(rep_row["canonical_affinity_max_predicted_log2fc"]), -0.015991, places=5)
                    self.assertLess(float(rep_row["canonical_affinity_min_predicted_log2fc"]), -fc_15)
                    self.assertEqual(rep_row["canonical_1_5x_candidate_status"], "affinity_assumption_dependent")
                    self.assertTrue(rep_row["affinity_assumption_dependent_1_5x"])
                    self.assertEqual(rep_row["affinity_bound_guarantee"], "exact_discrete_cartesian_combinations")
                    self.assertTrue(rep_row["affinity_witness_audit"]["witnessVerified"])

                    # Explicit `shared_global_calibration` couples both sites (`[-0.332731, -0.150702]`)
                    iso_shr = analysis_mod.run_option_isomir(
                        db,
                        {
                            "jobId": b["jobId"],
                            "originalMirna": "hsa-miR-synth411-5p.1",
                            "isomirA": "hsa-miR-synth411-5p.2",
                            "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                            "isomirAPercent": 50,
                            "isomirCandidateMode": "db_plus_utr_sequence_scan",
                            "affinityCorrelationMode": "shared_global_calibration",
                            "utrSequencesText": f">REP_G|REP_G_TXA.1\n{utr_1m}\n>COMP_G|COMP_G_TXA.1\n{utr_1m}\n",
                            "panelGenes": ["REP_G", "COMP_G"],
                        },
                        root / f"runs_np_{use_np}",
                    )
                    rep_shr = next(r for r in iso_shr["panelGeneComparison"] if r["Gene_Symbol"] == "REP_G")
                    self.assertAlmostEqual(float(rep_shr["canonical_affinity_min_predicted_log2fc"]), -0.332731, places=5)
                    self.assertAlmostEqual(float(rep_shr["canonical_affinity_max_predicted_log2fc"]), -0.150702, places=5)

            # (B) Competitor-only discrepancy (`REP_SINGLE` has single exact `lnKd=-8.0`; `COMP_G` has `{-3.0, -8.0}`)
            db_comp_only = root / "r18_comp_only.sqlite"
            shutil.copy2(db, db_comp_only)
            conn2 = sqlite3.connect(db_comp_only)
            try:
                pid2 = int(conn2.execute("SELECT profile_id FROM expression_profile LIMIT 1").fetchone()[0])
                conn2.execute(
                    "INSERT OR REPLACE INTO mrna_expression (profile_id, gene_symbol, tpm, virtual_count, expression_rank) VALUES (?, 'REP_SINGLE', 100.0, 100, 1)",
                    (pid2,),
                )
                add_prediction(conn2, "miR-synth411-5p.1", "REP_SINGLE", -0.52, 99, 1, "REP_SINGLE_TX.1", "8mer", "80-87", 1.0)
                add_binding_site(conn2, "miR-synth411-5p.1", "REP_SINGLE", "REP_SINGLE_TX.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -8.0)
                add_guide_binding_site(conn2, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", "REP_SINGLE", "REP_SINGLE_TX.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -8.0)
                # Also add 6 more multi-affinity genes (`2^7 = 128 > 32` combinations) for unbounded test
                for k_m in range(1, 7):
                    gm = f"MULTI_C{k_m}"
                    conn2.execute(
                        "INSERT OR REPLACE INTO mrna_expression (profile_id, gene_symbol, tpm, virtual_count, expression_rank) VALUES (?, ?, 500.0, 100, 1)",
                        (pid2, gm),
                    )
                    add_prediction(conn2, "miR-synth411-5p.1", gm, -0.52, 99, 1, f"{gm}_A.1", "8mer", "80-87", 1.0)
                    add_binding_site(conn2, "miR-synth411-5p.1", gm, f"{gm}_A.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -3.0)
                    add_binding_site(conn2, "miR-synth411-5p.1", gm, f"{gm}_B.1", 81, 88, "8mer", -0.52, -0.52, 1.0, -6.0)
                    add_guide_binding_site(conn2, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", gm, f"{gm}_A.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -3.0)
                    add_guide_binding_site(conn2, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", gm, f"{gm}_B.1", 81, 88, "8mer", -0.52, -0.52, 1.0, -6.0)
                conn2.commit()
            finally:
                conn2.close()

            b_co = analysis_mod.run_analysis(
                db_comp_only,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500\nhsa-let-7a-5p,500\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nREP_SINGLE,100.0\nCOMP_G,15000.0\nBG_G001,984900.0\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                },
                root / "comp_only",
            )
            iso_co = analysis_mod.run_option_isomir(
                db_comp_only,
                {
                    "jobId": b_co["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_utr_sequence_scan",
                    "utrSequencesText": f">REP_SINGLE|REP_SINGLE_TX.1\n{utr_1m}\n>COMP_G|COMP_G_TXA.1\n{utr_1m}\n",
                    "panelGenes": ["REP_SINGLE"],
                },
                root / "comp_only",
            )
            rep_co = iso_co["panelGeneComparison"][0]
            self.assertEqual(rep_co["canonical_1_5x_candidate_status"], "affinity_assumption_dependent")
            self.assertAlmostEqual(float(rep_co["canonical_affinity_min_predicted_log2fc"]), -0.768020, places=5)
            self.assertAlmostEqual(float(rep_co["canonical_affinity_max_predicted_log2fc"]), -0.332731, places=5)

            # (C) >32 discrete combinations (`2^6 = 64` weak sites): NEVER returns `robustly_excluded_1_5x`!
            b_many = analysis_mod.run_analysis(
                db_comp_only,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500\nhsa-let-7a-5p,500\n",
                    "baselineRnaText": (
                        "Gene_Symbol,TPM\n"
                        + "".join(f"MULTI_C{k},500.0\n" for k in range(1, 7))
                        + "BG_G001,997000.0\n"
                    ),
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.05},
                },
                root / "many_sites",
            )
            utr_many = "".join(f">MULTI_C{k}|MULTI_C{k}_A.1\n{utr_1m}\n" for k in range(1, 7))
            iso_many = analysis_mod.run_option_isomir(
                db_comp_only,
                {
                    "jobId": b_many["jobId"],
                    "originalMirna": "hsa-miR-synth411-5p.1",
                    "isomirA": "hsa-miR-synth411-5p.2",
                    "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                    "isomirAPercent": 50,
                    "isomirCandidateMode": "db_plus_utr_sequence_scan",
                    "utrSequencesText": utr_many,
                    "panelGenes": ["MULTI_C1"],
                },
                root / "many_sites",
            )
            row_m1 = iso_many["panelGeneComparison"][0]
            self.assertEqual(row_m1["affinity_bound_guarantee"], "explored_inner_saddle_no_global_enclosure")
            self.assertEqual(row_m1["canonical_1_5x_candidate_status"], "undetermined_unbounded_affinity_space")
            self.assertNotEqual(row_m1["canonical_1_5x_candidate_status"], "robustly_excluded_1_5x")

    def test_r18_02_unseen_unique_dose_holdout_and_realized_share_calibration_axis(self) -> None:
        """Item 2: Duplicate doses (`1, 1, 10, 10 nM`), shared-dose leak, and discordant `realizedLoadedAgo2SharePct` rejected."""
        # (A) Duplicate doses `1, 1, 10, 10 nM` (`4` rows, `2` unique doses) MUST NOT pass LODO CV!
        dup_2doses = analysis_mod.evaluate_multistage_dose_calibration_series(
            [
                {"doseNm": 1.0, "ago2LoadedSharePct": 12.0, "targetSiteOccupancy": 0.15, "targetLog2FC": -0.18},
                {"doseNm": 1.0, "ago2LoadedSharePct": 12.1, "targetSiteOccupancy": 0.15, "targetLog2FC": -0.18},
                {"doseNm": 10.0, "ago2LoadedSharePct": 45.0, "targetSiteOccupancy": 0.50, "targetLog2FC": -0.60},
                {"doseNm": 10.0, "ago2LoadedSharePct": 44.9, "targetSiteOccupancy": 0.50, "targetLog2FC": -0.60},
            ],
            model_curve_rows=[
                {"realizedLoadedAgo2SharePct": 12.0, "meanDirectLog2FC": -0.18},
                {"realizedLoadedAgo2SharePct": 45.0, "meanDirectLog2FC": -0.60},
            ],
        )
        self.assertFalse(dup_2doses["experimentalConcentrationCalibrated"])
        self.assertEqual(dup_2doses["uniqueDoseCount"], 2)
        self.assertEqual(dup_2doses["calibrationStatus"], "insufficient_unique_doses_for_heldout_validation")

        # (B) Marking `heldOut=True` on only 1 of 2 replicates at `10 nM` holds out BOTH `10 nM` replicates (`2` unique training doses -> rejected!)
        same_dose_ho = analysis_mod.evaluate_multistage_dose_calibration_series(
            [
                {"doseNm": 1.0, "ago2LoadedSharePct": 10.0, "targetSiteOccupancy": 0.12, "targetLog2FC": -0.15},
                {"doseNm": 3.0, "ago2LoadedSharePct": 24.0, "targetSiteOccupancy": 0.28, "targetLog2FC": -0.35},
                {"doseNm": 10.0, "ago2LoadedSharePct": 48.0, "targetSiteOccupancy": 0.52, "targetLog2FC": -0.62, "heldOut": False},
                {"doseNm": 10.0, "ago2LoadedSharePct": 48.2, "targetSiteOccupancy": 0.53, "targetLog2FC": -0.63, "heldOut": True},
            ],
            model_curve_rows=[
                {"realizedLoadedAgo2SharePct": 10.0, "meanDirectLog2FC": -0.15},
                {"realizedLoadedAgo2SharePct": 24.0, "meanDirectLog2FC": -0.35},
                {"realizedLoadedAgo2SharePct": 48.0, "meanDirectLog2FC": -0.62},
            ],
        )
        self.assertFalse(same_dose_ho["experimentalConcentrationCalibrated"])
        self.assertTrue(same_dose_ho["heldOutValidation"]["sameDoseReplicateLeakageBlocked"])

        # (C) Live `run_option_mimic_dose_response`: high endogenous `miR-125b-5p` (~96% realized share) vs `9..67%` empirical share -> rejected!
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db = self._build_r18_db(root)
            b_hi = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,9500\nhsa-let-7a-5p,500\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.50},
                },
                root / "hi_endo",
            )
            dr_disc = analysis_mod.run_option_mimic_dose_response(
                db,
                {
                    "jobId": b_hi["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "dosePreset": "standard",
                    "empiricalDoseSeries": [
                        {"doseNm": 1.0, "ago2LoadedSharePct": 9.0, "targetSiteOccupancy": 0.12, "targetLog2FC": -0.02},
                        {"doseNm": 3.0, "ago2LoadedSharePct": 23.0, "targetSiteOccupancy": 0.25, "targetLog2FC": -0.05},
                        {"doseNm": 10.0, "ago2LoadedSharePct": 45.0, "targetSiteOccupancy": 0.48, "targetLog2FC": -0.09},
                        {"doseNm": 30.0, "ago2LoadedSharePct": 67.0, "targetSiteOccupancy": 0.68, "targetLog2FC": -0.14},
                    ],
                },
                root / "hi_endo",
            )
            self.assertFalse(dr_disc["experimentalConcentrationCalibrated"])
            self.assertEqual(dr_disc["experimentalDoseCalibrationAudit"]["calibrationStatus"], "discordant_realized_share_domain")
            self.assertTrue(all(cr["experimentalConcentrationNm"] is None for cr in dr_disc["curve"]))

    def test_r18_03_pre_mapping_library_denominator_and_composition_robust_de(self) -> None:
        """Item 3: Exact 100-count reporter in 1,000-count library stays 0.0 log2FC regardless of id_to_gene filtering."""
        try:
            import numpy as _np_opt
        except ImportError:
            _np_opt = None
        from scripts.run_benchmark_evaluation import load_replicate_library_matrix_override

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            p_tsv = root / "lib_1000.tsv"
            p_tsv.write_text(
                "tx_id\teffective_length\tctrl_r1\tctrl_r2\ttrt_r1\ttrt_r2\n"
                "TX_REP\t1000\t100\t100\t100\t100\n"
                "TX_A\t1000\t100\t100\t900\t900\n"
                "TX_B\t1000\t800\t800\t0\t0\n",
                encoding="utf-8",
            )
            for use_np in ((True, False) if _np_opt is not None else (False,)):
                with mock.patch("scripts.run_benchmark_evaluation.np", _np_opt if use_np else None):
                    for sc_mode in ("raw_counts_library_size_normalized", "counts_with_effective_length_to_tpm"):
                        spec = {"inputScale": sc_mode, "pseudocount": 0.0, "identifierType": "transcript_id"}
                        r_all = load_replicate_library_matrix_override(
                            p_tsv, ["ctrl", "trt"], id_to_gene={"TX_REP": "G_REP", "TX_A": "G_A", "TX_B": "G_B"}, scale_spec=spec
                        )
                        r_sub = load_replicate_library_matrix_override(
                            p_tsv, ["ctrl", "trt"], id_to_gene={"TX_REP": "G_REP", "TX_A": "G_A"}, scale_spec=spec
                        )
                        i_all = r_all["genes"].index("G_REP")
                        i_sub = r_sub["genes"].index("G_REP")
                        self.assertAlmostEqual(float(r_all["tpm_matrix"][i_all, 0]), 100_000.0, places=6)
                        self.assertAlmostEqual(float(r_sub["tpm_matrix"][i_sub, 0]), 100_000.0, places=6)
                        self.assertAlmostEqual(float(r_sub["tpm_matrix"][i_sub, 1]), 100_000.0, places=6)
                        lfc_sub = math.log2((float(r_sub["tpm_matrix"][i_sub, 1]) + 0.1) / (float(r_sub["tpm_matrix"][i_sub, 0]) + 0.1))
                        self.assertAlmostEqual(lfc_sub, 0.0, places=12)
                        self.assertAlmostEqual(r_sub["per_library_mapped_unmapped_audit"][0]["mappedMassFraction"], 0.2, places=9)
                        self.assertAlmostEqual(r_sub["per_library_mapped_unmapped_audit"][0]["unmappedMassFraction"], 0.8, places=9)

            # Missing effective length on a positive-count UNMAPPED row MUST fail closed!
            p_bad_len = root / "bad_len.tsv"
            p_bad_len.write_text(
                "tx_id\teffective_length\tctrl_r1\ttrt_r1\n"
                "TX_REP\t1000\t100\t100\n"
                "TX_UNMAPPED_NO_LEN\t0\t500\t0\n",
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                load_replicate_library_matrix_override(
                    p_bad_len,
                    ["ctrl", "trt"],
                    id_to_gene={"TX_REP": "G_REP"},
                    scale_spec={"inputScale": "counts_with_effective_length_to_tpm", "pseudocount": 0.0, "identifierType": "transcript_id"},
                )

    def test_r18_04_and_06_external_confounded_batch_na_unknown_timeframe_and_zero_overlap_mirbooking(self) -> None:
        """Items 4 & 6: Confounded batches return NA; omitted timeframe -> unknown_scope; 0-overlap miRBooking -> None (NA); inhibitor -> down_kd."""
        from scripts.run_benchmark_evaluation import evaluate_external_mock_validation_manifest

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db = self._build_r18_db(root)
            (root / "srna.csv").write_text("miRNA,reads\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n", encoding="utf-8")
            mock_lines = ["gene\tm1\tm2\tm3"] + [f"MIR125_T{i:02d}\t50.0\t51.0\t49.0" for i in range(1, 8)] + [
                f"BG_G{i:03d}\t120.0\t121.0\t119.0" for i in range(1, 15)
            ]
            trt_lines = ["gene\tt1\tt2\tt3"] + [f"MIR125_T{i:02d}\t30.0\t31.0\t29.0" for i in range(1, 8)] + [
                f"BG_G{i:03d}\t120.0\t121.0\t119.0" for i in range(1, 15)
            ]
            (root / "mock.tsv").write_text("\n".join(mock_lines) + "\n", encoding="utf-8")
            (root / "trt.tsv").write_text("\n".join(trt_lines) + "\n", encoding="utf-8")
            (root / "mb_unlisted.tsv").write_text("gene_symbol\tlog2FC\nUNLISTED_GENE\t-0.90\n", encoding="utf-8")
            (root / "mb_partial.tsv").write_text("gene_symbol\tlog2FC\nMIR125_T01\t-0.50\nMIR125_T02\t0.0\nBG_G001\t0.0\n", encoding="utf-8")
            manifest = root / "manifest_r18.json"
            manifest.write_text(
                json.dumps(
                    {
                        "cohorts": [
                            {
                                "cohortId": "CONF_BATCH_AB",
                                "cellLine": "HeLa",
                                "perturbedMirna": "hsa-miR-125b-5p",
                                "baselineSmallRnaCsv": "srna.csv",
                                "mockControlTsv": "mock.tsv",
                                "treatedTsv": "trt.tsv",
                                "mockBatches": ["batchA", "batchA", "batchA"],
                                "treatedBatches": ["batchB", "batchB", "batchB"],
                            },
                            {
                                "cohortId": "INHIB_DONOR_PAIRED",
                                "cellLine": "PrimaryDonor",
                                "perturbedMirna": "hsa-miR-125b-5p",
                                "perturbationModality": "inhibitor",
                                "baselineSmallRnaCsv": "srna.csv",
                                "mockControlTsv": "mock.tsv",
                                "treatedTsv": "trt.tsv",
                                "mockDonors": ["D1", "D2", "D3"],
                                "treatedDonors": ["D1", "D2", "D3"],
                                "mirbookingGeneLfcTsv": "mb_unlisted.tsv",
                            },
                            {
                                "cohortId": "PARTIAL_MB_COHORT",
                                "cellLine": "HeLa",
                                "perturbedMirna": "hsa-miR-125b-5p",
                                "perturbationTimeframe": "acute",
                                "baselineSmallRnaCsv": "srna.csv",
                                "mockControlTsv": "mock.tsv",
                                "treatedTsv": "trt.tsv",
                                "mirbookingGeneLfcTsv": "mb_partial.tsv",
                            },
                        ]
                    }
                ),
                encoding="utf-8",
            )
            conn = sqlite3.connect(db)
            try:
                db_hash = analysis_mod.compute_reference_db_content_hash(db)
                ext_res = evaluate_external_mock_validation_manifest(manifest, conn, db, root / "ext_runs", db_hash)
            finally:
                conn.close()

            self.assertEqual(ext_res["status"], "partially_evaluated_with_non_identifiable_cohorts")
            c_conf, c_inh, c_part = ext_res["cohortResults"]
            # Confounded batch -> NA effect, NA CI, None metrics, unknown timeframe!
            self.assertEqual(c_conf["cohortStatus"], "non_identifiable_batch_confounded")
            self.assertIsNone(c_conf["effectSizeSummaryWith95Ci"]["meanDirectMinusBackgroundLog2FC"])
            self.assertEqual(c_conf["effectSizeSummaryWith95Ci"]["ci95"], [None, None])
            self.assertIsNone(c_conf["metrics"])
            self.assertEqual(c_conf["perturbationTimeframe"], "unknown")
            self.assertEqual(c_conf["reverseMirageReplicateSummary"]["domainClassification"], "unknown_scope")
            self.assertEqual(c_conf["reverseMirageReplicateSummary"]["designIdentifiability"], "unestimable_batch_confounded")
            self.assertFalse(c_conf["reverseMirageReplicateSummary"]["estimableTreatmentContrast"])

            # Inhibitor + 0-overlap miRBooking -> `lna_antagomir`, donor-unit bootstrap, `External_majorLab_miRBooking` is None (`NA`)!
            self.assertEqual(c_inh["appliedPerturbationEffect"], "lna_antagomir")
            self.assertEqual(c_inh["effectSizeSummaryWith95Ci"]["bootstrapResamplingUnit"], "paired_biological_donors")
            self.assertIsNone(c_inh["metrics"]["External_majorLab_miRBooking"])
            self.assertEqual(c_inh["externalOfficialMirbookingProvenanceAudit"]["status"], "NA_zero_gene_overlap")
            self.assertFalse(c_inh["externalOfficialMirbookingProvenanceAudit"]["officialThreeWayInputAlignmentVerified"])

            # Partial overlap -> full-set `External_majorLab_miRBooking` is None while `SharedGenesOnly` & explicit zeros are tracked!
            self.assertIsNone(c_part["metrics"]["External_majorLab_miRBooking"])
            self.assertIn("External_majorLab_miRBooking_SharedGenesOnly", c_part["metrics"])
            self.assertEqual(c_part["externalOfficialMirbookingProvenanceAudit"]["overlappingEvaluatedGenesCount"], 3)
            self.assertEqual(c_part["externalOfficialMirbookingProvenanceAudit"]["explicitZeroPredictedGenesCount"], 2)

    def test_r18_05_frozen_panel_excluded_column_zero_leakage(self) -> None:
        """Item 5: Changing an excluded 4th column from 10 to 1,000 has 0.0 effect on both single-triplet SD and composite panel SD."""
        from scripts.run_benchmark_evaluation import compute_frozen_panel_between_sample_variance

        triplets = [
            {
                "cohort": "SYN_COH",
                "perturbedMirna": "hsa-miR-155-5p",
                "arm1_mirageHigh_calibratedLinearLow": {"gene": "G1"},
                "arm2_calibratedLinearHigh_mirageLow": {"gene": "G2"},
            },
            {
                "cohort": "SYN_COH",
                "perturbedMirna": "hsa-let-7a-5p",
                "arm1_mirageHigh_calibratedLinearLow": {"gene": "G3"},
                "arm2_calibratedLinearHigh_mirageLow": {"gene": "G4"},
            },
        ]
        mat_a = [
            [10.0, 10.001, 9.999, 10.0],
            [10.0, 9.999, 10.001, 10.0],
            [20.0, 20.002, 19.998, 20.0],
            [20.0, 19.998, 20.002, 20.0],
        ]
        mat_b = [list(r_v) for r_v in mat_a]
        mat_b[0][3] = 1000.0
        mat_b[2][3] = 1000.0
        dt_excl = {("SYN_COH", 3): {"G1", "G3"}}

        res_a = compute_frozen_panel_between_sample_variance(
            triplets,
            {"SYN_COH": {"genes": ["G1", "G2", "G3", "G4"], "columns": ["s0", "s1", "s2", "s3"], "tpm_matrix": mat_a}},
            direct_targets_by_cohort_col=dt_excl,
        )
        res_b = compute_frozen_panel_between_sample_variance(
            triplets,
            {"SYN_COH": {"genes": ["G1", "G2", "G3", "G4"], "columns": ["s0", "s1", "s2", "s3"], "tpm_matrix": mat_b}},
            direct_targets_by_cohort_col=dt_excl,
        )
        self.assertLess(float(res_a["betweenSampleCompositeContrastSdLog2FC"]), 0.001)
        self.assertEqual(res_a["meanSingleTripletBetweenSampleSdLog2FC"], res_b["meanSingleTripletBetweenSampleSdLog2FC"])
        self.assertEqual(res_a["betweenSampleCompositeContrastSdLog2FC"], res_b["betweenSampleCompositeContrastSdLog2FC"])
        self.assertEqual(res_a["betweenSampleCompositeContrastSdCi95Log2FC"], res_b["betweenSampleCompositeContrastSdCi95Log2FC"])
        self.assertEqual(res_a["powerDesignStatus"], "exploratory_proxy_pending_mock_replicates")

    def test_r18_07_empty_site_fail_closed_and_separated_mediation_evidence_tiers(self) -> None:
        """Item 7: Empty `candidate_mediator_sites` fails closed; tiny in-model site-set dependency never claims single-guide or wet-lab proof."""
        empty_site = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=0.05,
            mediator_ko_lfc=0.0,
            unrelated_ko_lfc=0.05,
            restored_lfc=0.05,
            candidate_mediator_sites=[],
            intervention_scope="site_only",
        )
        self.assertEqual(empty_site["status"], "not_evaluated_empty_site_list")
        self.assertFalse(empty_site["passed"])

        tiny_med = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=0.000162,
            mediator_ko_lfc=0.0,
            unrelated_ko_lfc=0.000162,
            restored_lfc=0.000162,
            candidate_mediator_sites=[("*", "GATA6", 100, 107)],
            intervention_scope="site_only",
        )
        self.assertEqual(tiny_med["status"], "evaluated")
        self.assertTrue(tiny_med["inModelSiteSetDependencyVerified"])
        self.assertFalse(tiny_med["effectAboveExperimentalDetectionThreshold"])
        self.assertFalse(tiny_med["dominantSingleGuideIdentifiableInModel"])
        self.assertFalse(tiny_med["experimentalIntracellularMediationProven"])
        self.assertEqual(tiny_med["evidenceTier"], "computational_in_model_dependency_only")


class Round19V1160ScientificRegressionTests(unittest.TestCase):
    """
    Round-19 (v1.16.0, schema 17) scientific regression suite verifying all 7 items
    from the v1.15.0 peer review across both NumPy and pure-Python solver paths:
      1) Item 1: Joint `(site_affinity, utr_isoform_share)` evaluation across all `5' isomiR`
         states + public `siteAffinityOverrides` + replay-verified witnesses:
         - 1A: `REP_G` (100 TPM, canonical `80-87` `lnKd in {-3, -8}` + scanned isomiR site `UCUACUAU`)
           + `COMP_G` (15,000 TPM, canonical `80-87` `lnKd in {-3, -8}`) -> `sign_flip_confirmed`
           (`[-0.093457, +0.682733]`) instead of false `sign_flip_excluded`, with exact replay
         - 1B: Adding a motif-free 2nd 3'UTR to `REP_G` with unknown UTR shares ->
           `joint_utr_and_affinity_assumption_dependent` (`min = -0.768020 < -log2(1.5)`)
           instead of false `robustly_excluded_1_5x`, with standalone forward witness replay
      2) Item 2: Simultaneous Donor+Batch design-matrix rank identifiability (`rank([X0, t]) > rank(X0)`)
         and technical-replicate cell collapse:
         - 2A: Staggered 3-donor chain `D1: A->B, D2: B->C, D3: C->D` (`2x` batch drift, `0` true effect)
           returns `NA` (`None`) for treatment effect and 95% CI despite non-empty `sharedBatches` & `pairedUnits`
         - 2B: `1` biological individual per arm measured `3` or `10` times technically suppresses 95% CI (`[None, None]`)
      3) Item 3: Per-row empirical dose/share domain gating (`experimentalConcentrationNm = None` on
         extrapolated `50%`-share points above `4.004 nM`, moved to `extrapolatedConcentrationEstimateNm`
         with 95% PI and excluded from `recommendedExperimentalConcentrationNm`) + strict `[0, 1]`
         `targetSiteOccupancy` (`ValueError` on `> 1`) vs `[-1, 1]` `siteOccupancyDelta`
      4) Item 4: End-to-end separation of substrate stoichiometry (`tpm_matrix`) from composition-robust /
         batch-adjusted DE (`de_condition_matrix` / `de_replicates_by_condition`) on the 6-gene
         (`5 x 100->100` + `1 x 100->1000`) counterexample across primary, calibration, and bootstrap
      5) Item 5: Perturbation-bound official `miRBooking` provenance (rejecting mimic TSV/hashes reused on
         `inhibitor`) and `0.0`-KO continuity (`1e-8` vs `0.0` vs omitted key) in internal `miRBooking`
      6) Item 6: Fail-closed `NA` (`None`) overall composite panel SD when ANY pre-specified cohort lacks
         `>= 2` mock samples (`unestimable_missing_cohort_variance`), without halving evaluable cohorts' SD
      7) Item 7: Separation of `modelMediationVerification`, `declaredExperimentalEvidenceAudit`, and
         `modelExperimentConcordanceAudit` (`0.06 / 0.06 / 0.06` + 4 `True` booleans -> `Proven == False`)
    """

    def _build_r19_db(self, root: Path) -> Path:
        from scripts.init_db import (
            add_binding_site,
            add_expression_profile,
            add_family,
            add_guide_binding_site,
            add_mirna,
            add_prediction,
            apply_schema,
            seed_tissues,
        )

        db = root / "r19_ref.sqlite"
        conn = sqlite3.connect(db)
        try:
            apply_schema(conn)
            seed_tissues(conn)
            add_mirna(conn, "hsa-miR-125b-5p", "UCCCUGAGACCCUAACUUGUGA", ["miR-125b-5p"])
            add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
            add_mirna(conn, "hsa-miR-synth411-5p.1", "UAGUAGACCGUAUAGCGUACG", ["miR-synth411-5p.1"])
            add_mirna(conn, "hsa-miR-synth411-5p.2", "AUAGUAGACCGUAUAGCGUACG", ["miR-synth411-5p.2"])
            add_family(conn, "hsa-miR-125b-5p", "miR-125-5p")
            add_family(conn, "hsa-let-7a-5p", "let-7-5p")
            add_family(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1")
            add_family(conn, "hsa-miR-synth411-5p.2", "miR-synth411-5p.2")
            expr_map: dict[str, float] = {"REP_G": 100.0, "COMP_G": 15000.0}
            for i in range(1, 8):
                g = f"MIR125_T{i:02d}"
                expr_map[g] = 40.0
                add_prediction(conn, "miR-125-5p", g, -0.55, 99, 1, f"ENST_M125_{i}.1", "8mer", "120-127", 1.0)
                add_binding_site(conn, "miR-125-5p", g, f"ENST_M125_{i}.1", 120, 127, "8mer", -0.55, -0.55, 1.0, -5.5)
                add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", g, f"ENST_M125_{i}.1", 120, 127, "8mer", -0.55, -0.55, 1.0, -5.5)
            for gn in ("REP_G", "COMP_G"):
                add_prediction(conn, "miR-synth411-5p.1", gn, -0.52, 99, 1, f"{gn}_TXA.1", "8mer", "80-87", 1.0)
                add_binding_site(conn, "miR-synth411-5p.1", gn, f"{gn}_TXA.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -3.0)
                add_binding_site(conn, "miR-synth411-5p.1", gn, f"{gn}_TXB.1", 81, 88, "8mer", -0.52, -0.52, 1.0, -8.0)
                add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", gn, f"{gn}_TXA.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -3.0)
                add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", gn, f"{gn}_TXB.1", 81, 88, "8mer", -0.52, -0.52, 1.0, -8.0)
            for j in range(1, 25):
                expr_map[f"BG_G{j:03d}"] = 100.0
            add_expression_profile(conn, "liver", "normal", "Normal Liver", expr_map)
            conn.commit()
        finally:
            conn.close()
        return db

    def test_r19_01_joint_isomir_site_affinity_utr_isoform_sign_flip_and_witness_replay(self) -> None:
        """Item 1: Exact Counterexamples 1A (dual-site sign flip) & 1B (joint UTR+affinity 1.5x) + siteAffinityOverrides replay."""
        utr_rep_dual = f"{'C' * 79}GUCUACUA{'C' * 15}UCUACUAU{'C' * 30}"
        utr_comp_can = f"{'C' * 79}GUCUACUA{'C' * 53}"
        fc_15 = math.log2(1.5)
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db = self._build_r19_db(root)
            np_modes = (True, False) if getattr(analysis_mod, "np", None) is not None else (False,)
            for use_np in np_modes:
                with mock.patch.object(analysis_mod, "HAS_NUMPY", use_np):
                    rdir = root / f"runs_np_{use_np}"
                    b = analysis_mod.run_analysis(
                        db,
                        {
                            "tissue": "liver",
                            "condition": "normal",
                            "inputType": "ngs",
                            "dataUseAcknowledged": True,
                            "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500\nhsa-let-7a-5p,500\n",
                            "baselineRnaText": "Gene_Symbol,TPM\nREP_G,100.0\nCOMP_G,15000.0\nBG_G001,984900.0\n",
                            "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                        },
                        rdir,
                    )
                    # Counterexample 1A: Dual-site reporter (`GUCUACUA` + `UCUACUAU`) MUST detect selectivity sign flip `[-0.093457, +0.682733]`!
                    iso_1a = analysis_mod.run_option_isomir(
                        db,
                        {
                            "jobId": b["jobId"],
                            "originalMirna": "hsa-miR-synth411-5p.1",
                            "isomirA": "hsa-miR-synth411-5p.2",
                            "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                            "isomirAPercent": 50,
                            "isomirCandidateMode": "db_plus_utr_sequence_scan",
                            "utrSequencesText": f">REP_G|REP_G_TXA.1\n{utr_rep_dual}\n>COMP_G|COMP_G_TXA.1\n{utr_comp_can}\n",
                            "panelGenes": ["REP_G", "COMP_G"],
                        },
                        rdir,
                    )
                    rep_1a = next(r for r in iso_1a["panelGeneComparison"] if r["Gene_Symbol"] == "REP_G")
                    self.assertEqual(rep_1a["selectivity_direction_status"], "sign_flip_confirmed")
                    self.assertNotEqual(rep_1a["selectivity_direction_status"], "sign_flip_excluded")
                    self.assertAlmostEqual(float(rep_1a["min_selectivity_delta_log2fc_isomir_minus_canonical"]), -0.093457, places=5)
                    self.assertAlmostEqual(float(rep_1a["max_selectivity_delta_log2fc_isomir_minus_canonical"]), 0.682733, places=5)
                    self.assertTrue(rep_1a["selectivity_witness_audit"]["witnessVerified"])
                    self.assertTrue(rep_1a["affinity_witness_audit"]["witnessVerified"])
                    self.assertTrue(rep_1a["joint_enclosure_certified"])

                    # Standalone forward replay via both `reproduciblePayloadOverrides` AND shorthand `siteAffinityOverrides`
                    neg_ov = rep_1a["selectivity_witness_audit"]["negativeWitness"]["reproduciblePayloadOverrides"]
                    pos_ov = rep_1a["selectivity_witness_audit"]["positiveWitness"]["reproduciblePayloadOverrides"]
                    replay_neg = analysis_mod.run_option_isomir(
                        db,
                        {
                            "jobId": b["jobId"],
                            "originalMirna": "hsa-miR-synth411-5p.1",
                            "isomirA": "hsa-miR-synth411-5p.2",
                            "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                            "isomirAPercent": 50,
                            "isomirCandidateMode": "db_plus_utr_sequence_scan",
                            "utrSequencesText": f">REP_G|REP_G_TXA.1\n{utr_rep_dual}\n>COMP_G|COMP_G_TXA.1\n{utr_comp_can}\n",
                            "panelGenes": ["REP_G"],
                            **neg_ov,
                        },
                        rdir,
                    )["panelGeneComparison"][0]
                    replay_pos_short = analysis_mod.run_option_isomir(
                        db,
                        {
                            "jobId": b["jobId"],
                            "originalMirna": "hsa-miR-synth411-5p.1",
                            "isomirA": "hsa-miR-synth411-5p.2",
                            "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                            "isomirAPercent": 50,
                            "isomirCandidateMode": "db_plus_utr_sequence_scan",
                            "utrSequencesText": f">REP_G|REP_G_TXA.1\n{utr_rep_dual}\n>COMP_G|COMP_G_TXA.1\n{utr_comp_can}\n",
                            "panelGenes": ["REP_G"],
                            "siteAffinityOverrides": {"REP_G:80-87": -8.0, "COMP_G:80-87": -3.0},
                        },
                        rdir,
                    )["panelGeneComparison"][0]
                    self.assertAlmostEqual(
                        float(replay_neg["selectivity_delta_log2fc_isomir_minus_canonical"]),
                        float(rep_1a["min_selectivity_delta_log2fc_isomir_minus_canonical"]),
                        places=6,
                    )
                    self.assertAlmostEqual(
                        float(replay_pos_short["selectivity_delta_log2fc_isomir_minus_canonical"]),
                        float(rep_1a["max_selectivity_delta_log2fc_isomir_minus_canonical"]),
                        places=6,
                    )
                    self.assertIn("siteAffinityOverrides", pos_ov)

                    # Counterexample 1B: Adding a motif-free 2nd 3'UTR with unknown shares MUST NOT return `robustly_excluded_1_5x`!
                    iso_1b = analysis_mod.run_option_isomir(
                        db,
                        {
                            "jobId": b["jobId"],
                            "originalMirna": "hsa-miR-synth411-5p.1",
                            "isomirA": "hsa-miR-synth411-5p.2",
                            "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                            "isomirAPercent": 50,
                            "isomirCandidateMode": "db_plus_utr_sequence_scan",
                            "utrSequencesText": (
                                f">REP_G|REP_G_TXA.1\n{utr_comp_can}\n"
                                f">REP_G|REP_G_TX_NOMOTIF.1\n{'C' * 140}\n"
                                f">COMP_G|COMP_G_TXA.1\n{utr_comp_can}\n"
                            ),
                            "panelGenes": ["REP_G", "COMP_G"],
                        },
                        rdir,
                    )
                    rep_1b = next(r for r in iso_1b["panelGeneComparison"] if r["Gene_Symbol"] == "REP_G")
                    self.assertNotEqual(rep_1b["canonical_1_5x_candidate_status"], "robustly_excluded_1_5x")
                    self.assertEqual(rep_1b["canonical_1_5x_candidate_status"], "joint_utr_and_affinity_assumption_dependent")
                    self.assertLess(float(rep_1b["canonical_affinity_min_predicted_log2fc"]), -fc_15)
                    self.assertAlmostEqual(float(rep_1b["canonical_affinity_min_predicted_log2fc"]), -0.768020, places=5)
                    self.assertFalse(rep_1b["joint_enclosure_certified"])
                    min_ov_1b = rep_1b["affinity_witness_audit"]["canonicalMinWitness"]["reproduciblePayloadOverrides"]
                    replay_1b = analysis_mod.run_option_isomir(
                        db,
                        {
                            "jobId": b["jobId"],
                            "originalMirna": "hsa-miR-synth411-5p.1",
                            "isomirA": "hsa-miR-synth411-5p.2",
                            "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                            "isomirAPercent": 50,
                            "isomirCandidateMode": "db_plus_utr_sequence_scan",
                            "utrSequencesText": (
                                f">REP_G|REP_G_TXA.1\n{utr_comp_can}\n"
                                f">REP_G|REP_G_TX_NOMOTIF.1\n{'C' * 140}\n"
                                f">COMP_G|COMP_G_TXA.1\n{utr_comp_can}\n"
                            ),
                            "panelGenes": ["REP_G"],
                            **min_ov_1b,
                        },
                        rdir,
                    )["panelGeneComparison"][0]
                    self.assertAlmostEqual(
                        float(replay_1b["canonical_only_predicted_log2fc"]),
                        float(rep_1b["canonical_affinity_min_predicted_log2fc"]),
                        places=6,
                    )

                    # Also verify `run_option_mirna_perturbation` accepts `utrSequencesText` + `siteAffinityOverrides`
                    pert_strong = analysis_mod.run_option_mirna_perturbation(
                        db,
                        {
                            "jobId": b["jobId"],
                            "mirna": "hsa-miR-synth411-5p.1",
                            "effect": "down_ko",
                            "tfCascadeMode": "off",
                            "evaluateDoseStability": False,
                            "utrSequencesText": f">REP_G|REP_G_TXA.1\n{utr_comp_can}\n>COMP_G|COMP_G_TXA.1\n{utr_comp_can}\n",
                            "siteAffinityOverrides": {"REP_G:80-87": -8.0, "COMP_G:80-87": -3.0},
                        },
                        rdir,
                    )
                    pert_weak = analysis_mod.run_option_mirna_perturbation(
                        db,
                        {
                            "jobId": b["jobId"],
                            "mirna": "hsa-miR-synth411-5p.1",
                            "effect": "down_ko",
                            "tfCascadeMode": "off",
                            "evaluateDoseStability": False,
                            "utrSequencesText": f">REP_G|REP_G_TXA.1\n{utr_comp_can}\n>COMP_G|COMP_G_TXA.1\n{utr_comp_can}\n",
                            "siteAffinityOverrides": {"REP_G:80-87": -3.0, "COMP_G:80-87": -8.0},
                        },
                        rdir,
                    )
                    self.assertGreaterEqual(pert_strong["summary"]["up1_5x"], 1)
                    self.assertEqual(pert_weak["summary"]["up1_5x"], 0)

    def test_r19_02_staggered_donor_batch_confounding_and_single_individual_tech_replicates(self) -> None:
        """Item 2: Staggered `D1:A->B, D2:B->C, D3:C->D` -> NA; 1 biological individual per arm x 3/10 tech reps -> `ci95 = [None, None]`."""
        from scripts.run_benchmark_evaluation import evaluate_external_mock_validation_manifest

        # Direct unit check on `10` technical replicates of `1` individual per arm
        des_10x10 = analysis_mod.assess_sample_design_identifiability(
            [f"c_tech_{k}" for k in range(10)],
            [f"t_tech_{k}" for k in range(10)],
            control_units=["DonorCtrl_Only"] * 10,
            treatment_units=["DonorTrt_Only"] * 10,
        )
        self.assertTrue(des_10x10["identifiable"])
        self.assertFalse(des_10x10["ciEstimable"])
        self.assertTrue(des_10x10["technicalReplicatesCollapsed"])
        self.assertEqual(des_10x10["collapsedCellCount"], 2)
        self.assertEqual(des_10x10["residualDf"], 0)

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db = self._build_r19_db(root)
            (root / "srna.csv").write_text("miRNA,reads\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n", encoding="utf-8")
            stag_mock = ["gene\tc1\tc2\tc3"] + [f"MIR125_T{i:02d}\t25.0\t50.0\t100.0" for i in range(1, 8)] + [
                f"BG_G{i:03d}\t60.0\t120.0\t240.0" for i in range(1, 15)
            ]
            stag_trt = ["gene\tt1\tt2\tt3"] + [f"MIR125_T{i:02d}\t50.0\t100.0\t200.0" for i in range(1, 8)] + [
                f"BG_G{i:03d}\t120.0\t240.0\t480.0" for i in range(1, 15)
            ]
            (root / "stag_mock.tsv").write_text("\n".join(stag_mock) + "\n", encoding="utf-8")
            (root / "stag_trt.tsv").write_text("\n".join(stag_trt) + "\n", encoding="utf-8")
            tech_mock = ["gene\tm1\tm2\tm3"] + [f"MIR125_T{i:02d}\t40.0\t40.4\t39.6" for i in range(1, 8)] + [
                f"BG_G{i:03d}\t100.0\t100.5\t99.5" for i in range(1, 15)
            ]
            tech_trt = ["gene\tt1\tt2\tt3"] + [f"MIR125_T{i:02d}\t65.0\t65.5\t64.5" for i in range(1, 8)] + [
                f"BG_G{i:03d}\t100.0\t100.5\t99.5" for i in range(1, 15)
            ]
            (root / "tech_mock.tsv").write_text("\n".join(tech_mock) + "\n", encoding="utf-8")
            (root / "tech_trt.tsv").write_text("\n".join(tech_trt) + "\n", encoding="utf-8")
            manifest = root / "manifest_r19_2.json"
            manifest.write_text(
                json.dumps(
                    {
                        "cohorts": [
                            {
                                "cohortId": "STAGGERED_CHAIN_D123_ABCD",
                                "cellLine": "PrimaryDonor",
                                "perturbedMirna": "hsa-miR-125b-5p",
                                "perturbationTimeframe": "acute",
                                "baselineSmallRnaCsv": "srna.csv",
                                "mockControlTsv": "stag_mock.tsv",
                                "treatedTsv": "stag_trt.tsv",
                                "mockDonors": ["D1", "D2", "D3"],
                                "treatedDonors": ["D1", "D2", "D3"],
                                "mockBatches": ["batchA", "batchB", "batchC"],
                                "treatedBatches": ["batchB", "batchC", "batchD"],
                            },
                            {
                                "cohortId": "SINGLE_UNIT_TECH_3X3",
                                "cellLine": "PrimaryDonor",
                                "perturbedMirna": "hsa-miR-125b-5p",
                                "perturbationModality": "inhibitor",
                                "perturbationTimeframe": "acute",
                                "baselineSmallRnaCsv": "srna.csv",
                                "mockControlTsv": "tech_mock.tsv",
                                "treatedTsv": "tech_trt.tsv",
                                "mockUnits": ["Ind_C1", "Ind_C1", "Ind_C1"],
                                "treatedUnits": ["Ind_T1", "Ind_T1", "Ind_T1"],
                            },
                        ]
                    }
                ),
                encoding="utf-8",
            )
            conn = sqlite3.connect(db)
            try:
                db_hash = analysis_mod.compute_reference_db_content_hash(db)
                ext_out = evaluate_external_mock_validation_manifest(manifest, conn, db, root / "ext_runs", db_hash)
            finally:
                conn.close()

            c_stag, c_tech = ext_out["cohortResults"]
            self.assertEqual(c_stag["designIdentifiabilityAudit"]["sharedBatches"], ["batchB", "batchC"])
            self.assertEqual(c_stag["designIdentifiabilityAudit"]["pairedUnits"], ["D1", "D2", "D3"])
            self.assertFalse(c_stag["designIdentifiabilityAudit"]["identifiable"])
            self.assertEqual(c_stag["cohortStatus"], "non_identifiable_donor_batch_confounded")
            self.assertIsNone(c_stag["effectSizeSummaryWith95Ci"]["meanDirectMinusBackgroundLog2FC"])
            self.assertEqual(c_stag["effectSizeSummaryWith95Ci"]["ci95"], [None, None])
            self.assertIsNone(c_stag["metrics"])
            self.assertFalse(c_stag["reverseMirageReplicateSummary"]["estimableTreatmentContrast"])

            self.assertTrue(c_tech["designIdentifiabilityAudit"]["identifiable"])
            self.assertFalse(c_tech["designIdentifiabilityAudit"]["ciEstimable"])
            self.assertIsNotNone(c_tech["effectSizeSummaryWith95Ci"]["meanDirectMinusBackgroundLog2FC"])
            self.assertEqual(c_tech["effectSizeSummaryWith95Ci"]["ci95"], [None, None])
            self.assertEqual(c_tech["effectSizeSummaryWith95Ci"]["bootstrapResamplingUnit"], "none_insufficient_biological_units")

    def test_r19_03_empirical_dose_domain_extrapolation_exclusion_and_occupancy_bounds(self) -> None:
        """Item 3: Extrapolated `50%`-share points set `experimentalConcentrationNm = None`; `targetSiteOccupancy > 1` raises ValueError."""
        for bad_occ in (2.5, 1.01, -0.05):
            with self.assertRaises(ValueError):
                analysis_mod.evaluate_multistage_dose_calibration_series(
                    [
                        {"doseNm": 1.0, "ago2LoadedSharePct": 10.0, "targetSiteOccupancy": bad_occ, "targetLog2FC": -0.15},
                        {"doseNm": 3.0, "ago2LoadedSharePct": 22.0, "targetSiteOccupancy": 0.25, "targetLog2FC": -0.30},
                        {"doseNm": 10.0, "ago2LoadedSharePct": 45.0, "targetSiteOccupancy": 0.50, "targetLog2FC": -0.55},
                        {"doseNm": 30.0, "ago2LoadedSharePct": 65.0, "targetSiteOccupancy": 0.70, "targetLog2FC": -0.75},
                    ]
                )
        with self.assertRaises(ValueError):
            analysis_mod.evaluate_multistage_dose_calibration_series(
                [
                    {"doseNm": 1.0, "ago2LoadedSharePct": 10.0, "siteOccupancyDelta": -1.5, "targetLog2FC": -0.15},
                    {"doseNm": 3.0, "ago2LoadedSharePct": 22.0, "siteOccupancyDelta": -0.25, "targetLog2FC": -0.30},
                ]
            )
        # Signed `siteOccupancyDelta` in `[-1, 1]` without `[0, 1]` absolute occupancy stays observational (never claims occupancy calibration)
        delta_only = analysis_mod.evaluate_multistage_dose_calibration_series(
            [
                {"doseNm": 1.0, "ago2LoadedSharePct": 10.0, "siteOccupancyDelta": -0.12, "targetLog2FC": -0.15},
                {"doseNm": 3.0, "ago2LoadedSharePct": 22.0, "siteOccupancyDelta": -0.25, "targetLog2FC": -0.30},
                {"doseNm": 10.0, "ago2LoadedSharePct": 45.0, "siteOccupancyDelta": -0.50, "targetLog2FC": -0.55},
                {"doseNm": 30.0, "ago2LoadedSharePct": 65.0, "siteOccupancyDelta": -0.70, "targetLog2FC": -0.75},
            ]
        )
        self.assertFalse(delta_only["experimentalConcentrationCalibrated"])
        self.assertEqual(delta_only["calibrationStatus"], "observational_dose_dependence_only")

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db = self._build_r19_db(root)
            b = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,50\nhsa-let-7a-5p,950\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                },
                root / "dr_r19",
            )
            probe = analysis_mod.run_option_mimic_dose_response(
                db, {"jobId": b["jobId"], "mirna": "hsa-miR-125b-5p", "dosePreset": "standard"}, root / "dr_r19"
            )
            c5, c10, c15 = probe["curve"][0], probe["curve"][1], probe["curve"][2]
            s_pts = [
                float(c5["realizedLoadedAgo2SharePct"]),
                0.5 * (float(c5["realizedLoadedAgo2SharePct"]) + float(c10["realizedLoadedAgo2SharePct"])),
                0.5 * (float(c10["realizedLoadedAgo2SharePct"]) + float(c15["realizedLoadedAgo2SharePct"])),
                float(c15["realizedLoadedAgo2SharePct"]),
            ]
            lfc_pts = [
                -float(c5["meanDirectLog2Drop"]),
                -0.5 * (float(c5["meanDirectLog2Drop"]) + float(c10["meanDirectLog2Drop"])),
                -0.5 * (float(c10["meanDirectLog2Drop"]) + float(c15["meanDirectLog2Drop"])),
                -float(c15["meanDirectLog2Drop"]),
            ]
            s0_e = max(0.0, s_pts[0] - 4.5)
            emp_low = [
                {
                    "doseNm": round(15.0 * (sp - s0_e) / (75.0 - sp), 4),
                    "ago2LoadedSharePct": round(sp, 4),
                    "targetSiteOccupancy": round(0.015 * sp, 4),
                    "targetLog2FC": round(lp, 5),
                }
                for sp, lp in zip(s_pts, lfc_pts)
            ]
            max_emp_nm = max(d["doseNm"] for d in emp_low)
            dr_cal = analysis_mod.run_option_mimic_dose_response(
                db,
                {
                    "jobId": b["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "dosePreset": "standard",
                    "empiricalDoseSeries": emp_low,
                },
                root / "dr_r19",
            )
            self.assertTrue(dr_cal["experimentalConcentrationCalibrated"])
            r_in = dr_cal["curve"][0]  # 5% share (inside ~5..15% domain)
            r_ex = dr_cal["curve"][-1]  # 50% share (~22.8 nM, >5x above max empirical dose!)
            self.assertTrue(r_in["inValidatedEmpiricalDomain"])
            self.assertFalse(r_in["isExtrapolatedConcentration"])
            self.assertIsNotNone(r_in["experimentalConcentrationNm"])

            self.assertFalse(r_ex["inValidatedEmpiricalDomain"])
            self.assertTrue(r_ex["isExtrapolatedConcentration"])
            self.assertIsNone(r_ex["experimentalConcentrationNm"])
            self.assertGreater(float(r_ex["extrapolatedConcentrationEstimateNm"]), max_emp_nm * 3.0)
            self.assertIsInstance(r_ex["concentrationPredictionInterval95Nm"], list)
            self.assertIsNotNone(dr_cal["recommendedExperimentalConcentrationNm"])
            self.assertLessEqual(float(dr_cal["recommendedExperimentalConcentrationNm"]), max_emp_nm + 1e-6)

    def test_r19_04_stoichiometry_vs_de_separation_6gene_and_batch_covariate(self) -> None:
        """Item 4: Exact 6-gene (`5 x 100->100` + `1 x 100->1000`) test gives 0 false `1.5x`-down positives across primary & bootstrap."""
        try:
            import numpy as _np_opt
        except ImportError:
            _np_opt = None
        from scripts.run_benchmark_evaluation import (
            evaluate_cohort_stoichiometry_vs_de_separation,
            load_replicate_library_matrix_override,
        )

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            p_6g = root / "six_genes.tsv"
            p_6g.write_text(
                "gene_id\teffective_length\tctrl_b1\tctrl_b2\ttrt_b1\ttrt_b2\n"
                + "".join(f"G{i}\t1000\t100\t200\t100\t200\n" for i in range(1, 6))
                + "G6\t1000\t100\t200\t1000\t2000\n",
                encoding="utf-8",
            )
            spec = {
                "inputScale": "counts_with_effective_length_to_tpm",
                "pseudocount": 0.0,
                "identifierType": "gene_symbol",
                "sampleDesign": [
                    {"column": "ctrl_b1", "condition": "ctrl", "biologicalReplicate": "u_c1", "batchId": "B1"},
                    {"column": "ctrl_b2", "condition": "ctrl", "biologicalReplicate": "u_c2", "batchId": "B2"},
                    {"column": "trt_b1", "condition": "trt", "biologicalReplicate": "u_t1", "batchId": "B1"},
                    {"column": "trt_b2", "condition": "trt", "biologicalReplicate": "u_t2", "batchId": "B2"},
                ],
            }
            for use_np in ((True, False) if _np_opt is not None else (False,)):
                with mock.patch("scripts.run_benchmark_evaluation.np", _np_opt if use_np else None):
                    ds = load_replicate_library_matrix_override(p_6g, ["ctrl", "trt"], scale_spec=spec)
                    res = evaluate_cohort_stoichiometry_vs_de_separation(
                        ds,
                        ctrl_cond="ctrl",
                        trt_cond="trt",
                        pred_map={f"G{i}": 0.0 for i in range(1, 6)} | {"G6": 1.5},
                        direct_genes={f"G{i}" for i in range(1, 7)},
                        n_boot=30,
                    )
                    # Naive compositional TPM falsely calls all 5 unchanged genes `>=1.5x` down (`-1.321928`)
                    self.assertEqual(res["down1_5xPositiveGenes_naiveCompositionalTpm"], ["G1", "G2", "G3", "G4", "G5"])
                    # Separated stoichiometry (`tpm_matrix`) + DE (`de_replicates_by_condition` / `de_condition_matrix`) gives 0 false positives!
                    self.assertEqual(res["down1_5xPositiveGenes_deSeparated"], [])
                    self.assertEqual(res["up1_5xPositiveGenes_deSeparated"], ["G6"])
                    for i in range(1, 6):
                        self.assertAlmostEqual(res["deObservedLog2FC"][f"G{i}"], 0.0, places=6)
                        self.assertAlmostEqual(res["baselineStoichiometryTpm"][f"G{i}"], 1000000.0 / 6.0, places=2)
                        self.assertEqual(res["bootstrapDown1_5xPositiveCountsByGene"][f"G{i}"], 0)
                    self.assertGreater(res["deObservedLog2FC"]["G6"], 3.0)
                    self.assertEqual(res["bootstrapUp1_5xPositiveCountsByGene"]["G6"], 30)

    def test_r19_05_mirbooking_perturbation_bound_provenance_and_zero_ko_continuity(self) -> None:
        """Item 5: Reused mimic miRBooking on inhibitor fails closed (`None`); internal `1e-8` vs `0.0` KO stays continuous."""
        import hashlib
        from scripts.run_benchmark_evaluation import (
            evaluate_external_mock_validation_manifest,
            load_mirna_weights_from_dict,
            score_official_mirbooking_identical_inputs,
        )

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db = self._build_r19_db(root)
            conn = sqlite3.connect(db)
            try:
                base_w = load_mirna_weights_from_dict(conn, {"hsa-miR-125b-5p": 500.0, "hsa-let-7a-5p": 500.0})
                ctpm = {f"MIR125_T{i:02d}": 40.0 for i in range(1, 8)} | {f"BG_G{i:03d}": 100.0 for i in range(1, 15)}
                # 5B: Continuity at `0.0` KO vs `1e-8` KD vs omitted guide key
                p_1e8, _ = score_official_mirbooking_identical_inputs(
                    conn,
                    baseline_mirna_weights=base_w,
                    perturbed_mirna_weights={"hsa-miR-125b-5p": 1e-8, "hsa-let-7a-5p": base_w["hsa-let-7a-5p"]},
                    baseline_tpm=ctpm,
                    eval_genes=set(ctpm.keys()),
                )
                p_zero, _ = score_official_mirbooking_identical_inputs(
                    conn,
                    baseline_mirna_weights=base_w,
                    perturbed_mirna_weights={"hsa-miR-125b-5p": 0.0, "hsa-let-7a-5p": base_w["hsa-let-7a-5p"]},
                    baseline_tpm=ctpm,
                    eval_genes=set(ctpm.keys()),
                )
                p_omit, _ = score_official_mirbooking_identical_inputs(
                    conn,
                    baseline_mirna_weights=base_w,
                    perturbed_mirna_weights={"hsa-let-7a-5p": base_w["hsa-let-7a-5p"]},
                    baseline_tpm=ctpm,
                    eval_genes=set(ctpm.keys()),
                )
                self.assertGreater(p_zero["MIR125_T01"], 0.05)
                self.assertAlmostEqual(p_zero["MIR125_T01"], p_1e8["MIR125_T01"], places=5)
                self.assertAlmostEqual(p_zero["MIR125_T01"], p_omit["MIR125_T01"], places=12)

                # 5A: Mimic TSV + mimic hashes reused on `inhibitor` cohort MUST fail closed!
                tot_w = sum(base_w.values())
                mimic_w = dict(base_w)
                mimic_w["hsa-miR-125b-5p"] += tot_w * (0.35 / 0.65)
                _, mimic_meta = score_official_mirbooking_identical_inputs(
                    conn, baseline_mirna_weights=base_w, perturbed_mirna_weights=mimic_w, baseline_tpm=ctpm, eval_genes=set(ctpm.keys())
                )
                m_al = mimic_meta["threeWayInputAlignmentAudit"]

                (root / "srna.csv").write_text("miRNA,reads\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n", encoding="utf-8")
                mock_t = ["gene\tm1\tm2\tm3"] + [f"MIR125_T{i:02d}\t40.0\t40.0\t40.0" for i in range(1, 8)] + [
                    f"BG_G{i:03d}\t100.0\t100.0\t100.0" for i in range(1, 15)
                ]
                trt_t = ["gene\tt1\tt2\tt3"] + [f"MIR125_T{i:02d}\t65.0\t65.0\t65.0" for i in range(1, 8)] + [
                    f"BG_G{i:03d}\t100.0\t100.0\t100.0" for i in range(1, 15)
                ]
                (root / "mock.tsv").write_text("\n".join(mock_t) + "\n", encoding="utf-8")
                (root / "trt.tsv").write_text("\n".join(trt_t) + "\n", encoding="utf-8")
                mb_p = root / "mb_mimic.tsv"
                mb_p.write_text(
                    "\n".join(["gene_symbol\tlog2FC"] + [f"MIR125_T{i:02d}\t-0.55" for i in range(1, 8)] + [f"BG_G{i:03d}\t0.0" for i in range(1, 15)]) + "\n",
                    encoding="utf-8",
                )
                mb_sha = hashlib.sha256(mb_p.read_bytes()).hexdigest()
                mf = root / "mf_5a.json"
                mf.write_text(
                    json.dumps(
                        {
                            "cohorts": [
                                {
                                    "cohortId": "INHIB_WRONG_MIMIC_MB",
                                    "cellLine": "HeLa",
                                    "perturbedMirna": "hsa-miR-125b-5p",
                                    "perturbationModality": "inhibitor",
                                    "perturbationTimeframe": "acute",
                                    "baselineSmallRnaCsv": "srna.csv",
                                    "mockControlTsv": "mock.tsv",
                                    "treatedTsv": "trt.tsv",
                                    "mirbookingGeneLfcTsv": "mb_mimic.tsv",
                                    "mirbookingProvenance": {
                                        "officialPackageVersion": "mirbooking-1.0",
                                        "perturbedMirna": "hsa-miR-125b-5p",
                                        "appliedPerturbationEffect": "mimic_35pct",
                                        "perturbationDirection": "gain_of_function",
                                        "baselineMirnaSha256": m_al["baselineMirnaSha256"],
                                        "perturbedMirnaSha256": m_al["perturbedMirnaSha256"],
                                        "siteTableSha256": m_al["siteTableSha256"],
                                        "baselineExpressionSha256": m_al["baselineExpressionSha256"],
                                        "evaluatedGeneSetSha256": m_al["evaluatedGeneSetSha256"],
                                        "outputTsvSha256": mb_sha,
                                    },
                                }
                            ]
                        }
                    ),
                    encoding="utf-8",
                )
                db_hash = analysis_mod.compute_reference_db_content_hash(db)
                ext_5a = evaluate_external_mock_validation_manifest(mf, conn, db, root / "runs_5a", db_hash)
            finally:
                conn.close()

            row_5a = ext_5a["cohortResults"][0]
            self.assertEqual(row_5a["externalOfficialMirbookingProvenanceAudit"]["status"], "rejected_perturbation_or_provenance_mismatch")
            self.assertFalse(row_5a["externalOfficialMirbookingProvenanceAudit"]["officialThreeWayInputAlignmentVerified"])
            self.assertIsNone(row_5a["metrics"]["External_majorLab_miRBooking"])
            self.assertIsNone(row_5a["metrics"]["External_majorLab_miRBooking_SharedGenesOnly"])

    def test_r19_06_frozen_panel_missing_cohort_variance_fail_closed(self) -> None:
        """Item 6: Cohort 1 (`3` mock samples) + Cohort 2 (`1` mock sample) returns `None` overall SD instead of halving Cohort 1's SD."""
        from scripts.run_benchmark_evaluation import compute_frozen_panel_between_sample_variance

        triplets = [
            {
                "cohort": "COH_A_3MOCK",
                "perturbedMirna": "hsa-miR-155-5p",
                "arm1_mirageHigh_calibratedLinearLow": {"gene": "G1"},
                "arm2_calibratedLinearHigh_mirageLow": {"gene": "G2"},
            },
            {
                "cohort": "COH_B_1MOCK",
                "perturbedMirna": "hsa-let-7a-5p",
                "arm1_mirageHigh_calibratedLinearLow": {"gene": "G3"},
                "arm2_calibratedLinearHigh_mirageLow": {"gene": "G4"},
            },
        ]
        out = compute_frozen_panel_between_sample_variance(
            triplets,
            {
                "COH_A_3MOCK": {
                    "genes": ["G1", "G2"],
                    "columns": ["m1", "m2", "m3"],
                    "tpm_matrix": [[10.0, 10.8, 9.3], [10.0, 10.0, 10.0]],
                },
                "COH_B_1MOCK": {
                    "genes": ["G3", "G4"],
                    "columns": ["m_single"],
                    "tpm_matrix": [[20.0], [20.0]],
                },
            },
        )
        self.assertIsNone(out["betweenSampleCompositeContrastSdLog2FC"])
        self.assertEqual(out["betweenSampleCompositeContrastSdCi95Log2FC"], [None, None])
        self.assertEqual(out["powerDesignStatus"], "unestimable_missing_cohort_variance")
        coh_a_sd = float(out["perCohortBetweenSampleAudit"]["COH_A_3MOCK"]["cohortCompositeContrastBetweenSampleSdLog2FC"])
        self.assertGreater(coh_a_sd, 0.04)
        self.assertIsNone(out["perCohortBetweenSampleAudit"]["COH_B_1MOCK"]["cohortCompositeContrastBetweenSampleSdLog2FC"])
        self.assertAlmostEqual(
            float(out["evaluableCohortsOnlySubsetAudit"]["subsetCompositeContrastSdLog2FC"]),
            coh_a_sd,
            places=6,
        )

    def test_r19_07_separated_declared_wetlab_vs_model_mediation_concordance_gate(self) -> None:
        """Item 7: Unmediated `0.06/0.06/0.06` + 4 `True` booleans NEVER sets `experimentalIntracellularMediationProven = True`."""
        unmed = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=0.06,
            mediator_ko_lfc=0.06,
            unrelated_ko_lfc=0.06,
            restored_lfc=0.06,
            candidate_mediator_guides=["hsa-let-7a-5p"],
            intervention_scope="guide_only",
            target_gene="GATA6",
            perturbation_payload={"mirna": "hsa-miR-125b-5p"},
            experimental_blinded_evidence={
                "ago2LoadingShiftConcordant": True,
                "guideSpecificSiteOccupancyConcordant": True,
                "rnaResponseDirectionConcordant": True,
                "siteDeletionAndRestorationConcordant": True,
                "targetGene": "GATA6",
                "perturbedMirna": "hsa-miR-125b-5p",
                "mediatorGuides": ["hsa-let-7a-5p"],
                "intactEffectLog2FC": 0.06,
                "intactEffectSeLog2FC": 0.01,
                "mediatorDeletionEffectLog2FC": 0.0,
                "mediatorDeletionSeLog2FC": 0.01,
                "restoredEffectLog2FC": 0.06,
                "restoredEffectSeLog2FC": 0.01,
            },
        )
        self.assertFalse(unmed["passed"])
        self.assertFalse(unmed["modelMediationVerification"]["passed"])
        self.assertTrue(unmed["declaredExperimentalEvidenceAudit"]["booleanClaimsAllTrue"])
        self.assertFalse(unmed["modelExperimentConcordanceAudit"]["concordant"])
        self.assertFalse(unmed["experimentalIntracellularMediationProven"])

        # Mismatched targetGene even when model mediation passes -> `experimentalIntracellularMediationProven == False`!
        wrong_gene = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=0.12,
            mediator_ko_lfc=0.002,
            unrelated_ko_lfc=0.12,
            restored_lfc=0.12,
            candidate_mediator_guides=["hsa-let-7a-5p"],
            intervention_scope="guide_only",
            target_gene="GATA6",
            perturbation_payload={"mirna": "hsa-miR-125b-5p"},
            experimental_blinded_evidence={
                "ago2LoadingShiftConcordant": True,
                "guideSpecificSiteOccupancyConcordant": True,
                "rnaResponseDirectionConcordant": True,
                "siteDeletionAndRestorationConcordant": True,
                "targetGene": "WRONG_GENE",
                "perturbedMirna": "hsa-miR-125b-5p",
                "mediatorGuides": ["hsa-let-7a-5p"],
                "intactEffectLog2FC": 0.12,
                "intactEffectSeLog2FC": 0.02,
                "mediatorDeletionEffectLog2FC": 0.002,
                "mediatorDeletionSeLog2FC": 0.02,
                "restoredEffectLog2FC": 0.12,
                "restoredEffectSeLog2FC": 0.02,
            },
        )
        self.assertTrue(wrong_gene["passed"])
        self.assertFalse(wrong_gene["modelExperimentConcordanceAudit"]["identityMatched"])
        self.assertFalse(wrong_gene["experimentalIntracellularMediationProven"])

        # Full quantitative + identity + replication design concordance -> `userInputConcordantWithModel == True` (summary input != raw proof)
        ok_med = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=0.12,
            mediator_ko_lfc=0.002,
            unrelated_ko_lfc=0.12,
            restored_lfc=0.12,
            candidate_mediator_guides=["hsa-let-7a-5p"],
            intervention_scope="guide_only",
            target_gene="GATA6",
            perturbation_payload={"mirna": "hsa-miR-125b-5p"},
            experimental_blinded_evidence={
                "ago2LoadingShiftConcordant": True,
                "guideSpecificSiteOccupancyConcordant": True,
                "rnaResponseDirectionConcordant": True,
                "siteDeletionAndRestorationConcordant": True,
                "targetGene": "GATA6",
                "perturbedMirna": "hsa-miR-125b-5p",
                "mediatorGuides": ["hsa-let-7a-5p"],
                "independentBiologicalUnits": 3,
                "residualDf": 4,
                "designPairing": "unpaired",
                "contrastSeSource": "unpaired_independent_groups",
                "intactEffectLog2FC": 0.12,
                "intactEffectSeLog2FC": 0.02,
                "mediatorDeletionEffectLog2FC": 0.002,
                "mediatorDeletionSeLog2FC": 0.02,
                "restoredEffectLog2FC": 0.12,
                "restoredEffectSeLog2FC": 0.02,
            },
        )
        self.assertTrue(ok_med["passed"])
        self.assertTrue(ok_med["modelExperimentConcordanceAudit"]["concordant"])
        self.assertTrue(ok_med["userInputConcordantWithModel"])
        self.assertFalse(ok_med["experimentalIntracellularMediationProven"])


class Round20V1170ScientificRegressionTests(unittest.TestCase):
    """
    Round-20 (v1.17.0, schema 18) scientific regression suite verifying all 7 items:
      1) Forward perturbation joint `(UTR, affinity)` sign-flip certification (`utr_only_*` separated)
         AND exact uncoupled per-gene Cartesian enumeration (`0` leakage on mixed within-gene states for `>32` combos)
      2) `5' isomiR` `reproduciblePayloadOverrides` merges user-fixed `siteAffinityOverrides` + `utrIsoformProfiles`
         and replays canonical/isomiR/selectivity witnesses via public `run_option_isomir` within `<= 1e-8`
      3) Three-stage empirical dose domain (`threeStageSupportedRnaDomain`) blocks loading-only `100 nM` domain expansion
         and reports held-out inverse dose MAE & 95% PI coverage
      4) Unified SVD rank-revealing design matrix invariant to constant batch `"B1"`, paired-donor resampling (`0` false
         `1.5x` hits on identical paired donors), and `np.nan` missingness mask (`0` negative shift vs `-9.96723`)
      5) Unified single-pass perturbation resolver across MiRAGE & `miRBooking` (`no_change -> 0.0`, `down_0_1x -> 500->50`,
         steric comparability flag) + provenance-valid opposite-sign scoring without censoring
      6) Frozen panel between-sample variance collapses technical replicates per biological unit (`1` individual -> `SD = None`)
         and fails closed (`SD = None`) when any pre-registered cohort or panel gene is missing
      7) `verify_specific_mediation_pathway` enforces exact `(targetGene, perturbedMirna, transcriptId, site)` identity under
         `site_only`, separates `"guide_level_only"` (`siteSpecificExperimentalSupport = False`), links SEs to biological units,
         and labels concordance `"申告された実験結果とモデルが整合"`
    """

    def _build_r20_db(self, root: Path) -> Path:
        db = root / "r20_ref.sqlite"
        conn = sqlite3.connect(db)
        try:
            apply_schema(conn)
            seed_tissues(conn)
            add_mirna(conn, "hsa-miR-125b-5p", "UCCCUGAGACCCUAACUUGUGA", ["miR-125b-5p"])
            add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
            add_mirna(conn, "hsa-miR-synth411-5p.1", "UAGUAGACCGUAUAGCGUACG", ["miR-synth411-5p.1"])
            add_mirna(conn, "hsa-miR-synth411-5p.2", "AUAGUAGACCGUAUAGCGUACG", ["miR-synth411-5p.2"])
            add_family(conn, "hsa-miR-125b-5p", "miR-125-5p")
            add_family(conn, "hsa-let-7a-5p", "let-7-5p")
            add_family(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1")
            add_family(conn, "hsa-miR-synth411-5p.2", "miR-synth411-5p.2")
            expr: dict[str, float] = {"REP_G": 100.0, "COMP_G": 15000.0, "MULTI_SITE_G": 120.0}
            for i in range(1, 8):
                g_m = f"MIR125_T{i:02d}"
                expr[g_m] = 40.0
                add_prediction(conn, "miR-125-5p", g_m, -0.55, 99, 1, f"ENST_M125_{i}.1", "8mer", "120-127", 1.0)
                add_binding_site(conn, "miR-125-5p", g_m, f"ENST_M125_{i}.1", 120, 127, "8mer", -0.55, -0.55, 1.0, -5.5)
                add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", g_m, f"ENST_M125_{i}.1", 120, 127, "8mer", -0.55, -0.55, 1.0, -5.5)
            for gn_p in ("REP_G", "COMP_G"):
                add_prediction(conn, "miR-synth411-5p.1", gn_p, -0.52, 99, 1, f"{gn_p}_TXA.1", "8mer", "80-87", 1.0)
                add_binding_site(conn, "miR-synth411-5p.1", gn_p, f"{gn_p}_TXA.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -3.0)
                add_binding_site(conn, "miR-synth411-5p.1", gn_p, f"{gn_p}_TXB.1", 81, 88, "8mer", -0.52, -0.52, 1.0, -8.0)
                add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", gn_p, f"{gn_p}_TXA.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -3.0)
                add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", gn_p, f"{gn_p}_TXB.1", 81, 88, "8mer", -0.52, -0.52, 1.0, -8.0)
            add_prediction(conn, "let-7-5p", "REP_G", -0.52, 99, 1, "REP_G_TXA.1", "8mer", "103-110", 1.0)
            add_binding_site(conn, "let-7-5p", "REP_G", "REP_G_TXA.1", 103, 110, "8mer", -0.52, -0.52, 1.0, -8.0)
            add_guide_binding_site(conn, "hsa-let-7a-5p", "let-7-5p", "REP_G", "REP_G_TXA.1", 103, 110, "8mer", -0.52, -0.52, 1.0, -8.0)
            add_prediction(conn, "miR-synth411-5p.1", "MULTI_SITE_G", -0.80, 99, 2, "MULTI_TXA.1", "8mer", "80-87,120-127", 1.0)
            for st_m, en_m in ((80, 87), (120, 127)):
                add_binding_site(conn, "miR-synth411-5p.1", "MULTI_SITE_G", "MULTI_TXA.1", st_m, en_m, "8mer", -0.45, -0.45, 1.0, -3.0)
                add_binding_site(conn, "miR-synth411-5p.1", "MULTI_SITE_G", "MULTI_TXB.1", st_m + 1, en_m + 1, "8mer", -0.45, -0.45, 1.0, -8.0)
                add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", "MULTI_SITE_G", "MULTI_TXA.1", st_m, en_m, "8mer", -0.45, -0.45, 1.0, -3.0)
                add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", "MULTI_SITE_G", "MULTI_TXB.1", st_m + 1, en_m + 1, "8mer", -0.45, -0.45, 1.0, -8.0)
            for j_x in range(1, 6):
                gx = f"EXTRA_AFF_G{j_x}"
                expr[gx] = 80.0
                add_prediction(conn, "miR-synth411-5p.1", gx, -0.45, 99, 1, f"{gx}_TXA.1", "8mer", "80-87", 1.0)
                add_binding_site(conn, "miR-synth411-5p.1", gx, f"{gx}_TXA.1", 80, 87, "8mer", -0.45, -0.45, 1.0, -3.0)
                add_binding_site(conn, "miR-synth411-5p.1", gx, f"{gx}_TXB.1", 81, 88, "8mer", -0.45, -0.45, 1.0, -8.0)
                add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", gx, f"{gx}_TXA.1", 80, 87, "8mer", -0.45, -0.45, 1.0, -3.0)
                add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", gx, f"{gx}_TXB.1", 81, 88, "8mer", -0.45, -0.45, 1.0, -8.0)
            for j in range(1, 25):
                expr[f"BG_G{j:03d}"] = 100.0
            add_expression_profile(conn, "liver", "normal", "Normal Liver", expr)
            conn.commit()
        finally:
            conn.close()
        return db

    def test_r20_01_forward_perturbation_joint_sign_flip_and_uncoupled_per_gene_cartesian_enclosure(self) -> None:
        """Item 1A & 1B: Forward perturbation confirms joint sign flip (`utr_only_*` separated) and encloses 100% of mixed within-gene states under uncoupled modes."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r20_db(root)

            # Counterexample 1A: `REP_G` + 2nd guide 8mer (`up_100x`, `continuous_langmuir`) realizes negative & positive `log2FC`
            utr_rep_1a = f"{'C' * 79}GUCUACUA{'C' * 15}CUACCUCA{'C' * 30}"
            utr_comp_1a = f"{'C' * 79}GUCUACUA{'C' * 53}"
            utr_ms_1b = f"{'C' * 79}GUCUACUA{'C' * 32}GUCUACUA{'C' * 20}"
            utr_text_1a = f">REP_G|REP_G_TXA.1\n{utr_rep_1a}\n>COMP_G|COMP_G_TXA.1\n{utr_comp_1a}\n"
            utr_text_1b = (
                utr_text_1a
                + f">MULTI_SITE_G|MULTI_TXA.1\n{utr_ms_1b}\n"
                + "".join(f">EXTRA_AFF_G{j_x}|EXTRA_AFF_G{j_x}_TXA.1\n{utr_comp_1a}\n" for j_x in range(1, 6))
            )
            b_1a = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500\nhsa-let-7a-5p,500\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nREP_G,100.0\nCOMP_G,15000.0\nBG_G001,984900.0\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                },
                root / "r1a",
            )
            orig_pert_1a = {
                "jobId": b_1a["jobId"],
                "mirna": "hsa-miR-synth411-5p.1",
                "effect": "up_100x",
                "tfCascadeMode": "off",
                "evaluateDoseStability": False,
                "utrSequencesText": utr_text_1a,
            }
            p_1a = analysis_mod.run_option_mirna_perturbation(db, orig_pert_1a, root / "r1a")
            csv_1a = root / "r1a" / b_1a["jobId"] / Path(p_1a["files"]["dataB"]).name
            with csv_1a.open("r", encoding="utf-8") as fh:
                rows_1a = {r["Gene_Symbol"]: r for r in csv.DictReader(fh)}
            rep_row = rows_1a["REP_G"]
            self.assertLess(float(rep_row["isoform_achieved_min_log2fc"]), -0.15)
            self.assertGreater(float(rep_row["isoform_achieved_max_log2fc"]), 0.05)
            self.assertEqual(rep_row["isoform_sign_status"], "sign_flip_confirmed")
            self.assertEqual(rep_row["isoform_direction_robust"].lower(), "false")
            self.assertEqual(rep_row["utr_only_sign_status"], "sign_flip_excluded")
            self.assertEqual(rep_row["utr_only_direction_robust"].lower(), "true")

            jw_rep = p_1a["isoformCooccurrenceSummary"]["jointSignAndAffinityWitnessesByGene"]["REP_G"]
            for wk, sign_mult in (("negativeWitness", -1.0), ("positiveWitness", 1.0)):
                w_obj = jw_rep[wk]
                self.assertTrue(w_obj["witnessVerified"])
                p_rep = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {**orig_pert_1a, **w_obj["reproduciblePayloadOverrides"]},
                    root / "r1a",
                )
                csv_rep = root / "r1a" / b_1a["jobId"] / Path(p_rep["files"]["dataB"]).name
                with csv_rep.open("r", encoding="utf-8") as fh_r:
                    lfc_rep = float(next(r["log2_fold_change"] for r in csv.DictReader(fh_r) if r["Gene_Symbol"] == "REP_G"))
                self.assertGreater(sign_mult * lfc_rep, 0.05)
                self.assertAlmostEqual(lfc_rep, float(w_obj["predictedLog2FC"]), places=7)

            # Counterexample 1B: `loading_competition_only` with `>32` global site combos (`prod_p = 256`) encloses all mixed within-gene states!
            b_1b = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500\nhsa-let-7a-5p,500\n",
                    "baselineRnaText": (
                        "Gene_Symbol,TPM\nREP_G,100.0\nCOMP_G,15000.0\nMULTI_SITE_G,120.0\n"
                        + "".join(f"EXTRA_AFF_G{j_x},80.0\n" for j_x in range(1, 6))
                        + "BG_G001,984000.0\n"
                    ),
                    "options": {"matchingMode": "loading_competition_only", "activeMirnaFraction": 0.25},
                },
                root / "r1b",
            )
            orig_pert_1b = {
                "jobId": b_1b["jobId"],
                "mirna": "hsa-miR-synth411-5p.1",
                "effect": "up_100x",
                "tfCascadeMode": "off",
                "evaluateDoseStability": False,
                "utrSequencesText": utr_text_1b,
            }
            p_1b = analysis_mod.run_option_mirna_perturbation(db, orig_pert_1b, root / "r1b")
            self.assertTrue(p_1b["isoformCooccurrenceSummary"]["affinityEnclosureCertified"])
            csv_1b = root / "r1b" / b_1b["jobId"] / Path(p_1b["files"]["dataB"]).name
            with csv_1b.open("r", encoding="utf-8") as fh_b:
                ms_row = next(r for r in csv.DictReader(fh_b) if r["Gene_Symbol"] == "MULTI_SITE_G")
            self.assertEqual(ms_row["isoform_bound_guarantee"], "exact_uncoupled_per_gene_affinity_cartesian")
            lo_1b = float(ms_row["isoform_outer_min_log2fc"])
            hi_1b = float(ms_row["isoform_outer_max_log2fc"])
            for k1_ln in (-3.0, -8.0):
                for k2_ln in (-3.0, -8.0):
                    p_mix = analysis_mod.run_option_mirna_perturbation(
                        db,
                        {
                            **orig_pert_1b,
                            "siteAffinityOverrides": {
                                "MULTI_SITE_G:80-87": k1_ln,
                                "MULTI_SITE_G:120-127": k2_ln,
                            },
                        },
                        root / "r1b",
                    )
                    csv_mix = root / "r1b" / b_1b["jobId"] / Path(p_mix["files"]["dataB"]).name
                    with csv_mix.open("r", encoding="utf-8") as fh_m:
                        v_mix = float(next(r["log2_fold_change"] for r in csv.DictReader(fh_m) if r["Gene_Symbol"] == "MULTI_SITE_G"))
                    self.assertGreaterEqual(v_mix, lo_1b - 1e-8)
                    self.assertLessEqual(v_mix, hi_1b + 1e-8)

    def test_r20_02_isomir_reproducible_payload_overrides_merges_fixed_user_affinities_and_replays_exact(self) -> None:
        """Item 2: Overlaying `reproduciblePayloadOverrides` onto `orig_payload` preserves user-fixed `REP_G:80-87 = -8.0` and replays within `<= 1e-8`."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r20_db(root)
            b_res = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500\nhsa-let-7a-5p,500\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nREP_G,100.0\nCOMP_G,15000.0\nBG_G001,984900.0\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                },
                root / "r2",
            )
            utr_can = f"{'C' * 79}GUCUACUA{'C' * 53}"
            orig_payload = {
                "jobId": b_res["jobId"],
                "originalMirna": "hsa-miR-synth411-5p.1",
                "isomirA": "hsa-miR-synth411-5p.2",
                "isomirASequence": "AUAGUAGACCGUAUAGCGUACG",
                "isomirAPercent": 50,
                "isomirCandidateMode": "db_plus_utr_sequence_scan",
                "utrSequencesText": f">REP_G|REP_G_TXA.1\n{utr_can}\n>COMP_G|COMP_G_TXA.1\n{utr_can}\n",
                "siteAffinityOverrides": {"REP_G:80-87": -8.0},
                "panelGenes": ["REP_G", "COMP_G"],
            }
            iso = analysis_mod.run_option_isomir(db, orig_payload, root / "r2")
            rep_row = next(r for r in iso["panelGeneComparison"] if r["Gene_Symbol"] == "REP_G")
            aw = rep_row["affinity_witness_audit"]
            self.assertTrue(aw["witnessVerified"])
            fc_15 = math.log2(1.5)
            for wk_name, col_key in (
                ("canonicalMinWitness", "canonical_only_predicted_log2fc"),
                ("canonicalMaxWitness", "canonical_only_predicted_log2fc"),
                ("isomirMinWitness", "isomir_a_only_predicted_log2fc"),
                ("isomirMaxWitness", "isomir_a_only_predicted_log2fc"),
            ):
                w = aw[wk_name]
                repro_ov = w["reproduciblePayloadOverrides"]
                self.assertIn("REP_G:80-87", repro_ov["siteAffinityOverrides"])
                replayed = next(
                    r
                    for r in analysis_mod.run_option_isomir(db, {**orig_payload, **repro_ov}, root / "r2")["panelGeneComparison"]
                    if r["Gene_Symbol"] == "REP_G"
                )
                rep_lfc = float(replayed[col_key])
                exp_lfc = float(w["predictedLog2FC"])
                self.assertLessEqual(abs(rep_lfc - exp_lfc), 1e-8)
                self.assertEqual(abs(rep_lfc) >= fc_15 - 1e-12, abs(exp_lfc) >= fc_15 - 1e-12)

    def test_r20_03_three_stage_dose_domain_blocks_loading_only_high_dose_expansion_and_evaluates_inverse_pi(self) -> None:
        """Item 3: Appending loading-only `100 nM` (`75%` share) NEVER expands RNA-validated `validatedEmpiricalDomain` or `experimentalConcentrationNm`."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r20_db(root)
            b_dr = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,50\nhsa-let-7a-5p,950\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                },
                root / "r3",
            )
            dr_probe = analysis_mod.run_option_mimic_dose_response(
                db, {"jobId": b_dr["jobId"], "mirna": "hsa-miR-125b-5p", "dosePreset": "standard"}, root / "r3"
            )
            c5, c10, c15 = dr_probe["curve"][0], dr_probe["curve"][1], dr_probe["curve"][2]
            s_pts = [
                float(c5["realizedLoadedAgo2SharePct"]),
                0.5 * (float(c5["realizedLoadedAgo2SharePct"]) + float(c10["realizedLoadedAgo2SharePct"])),
                0.5 * (float(c10["realizedLoadedAgo2SharePct"]) + float(c15["realizedLoadedAgo2SharePct"])),
                float(c15["realizedLoadedAgo2SharePct"]),
            ]
            lfc_pts = [
                -float(c5["meanDirectLog2Drop"]),
                -0.5 * (float(c5["meanDirectLog2Drop"]) + float(c10["meanDirectLog2Drop"])),
                -0.5 * (float(c10["meanDirectLog2Drop"]) + float(c15["meanDirectLog2Drop"])),
                -float(c15["meanDirectLog2Drop"]),
            ]
            s0 = max(0.0, s_pts[0] - 4.5)
            series_4pt = [
                {
                    "doseNm": round(15.0 * (sp - s0) / max(1e-6, 75.0 - sp), 4),
                    "intracellularMirnaCopiesPerCell": round(400.0 + 350.0 * sp, 2),
                    "ago2LoadedSharePct": round(sp, 4),
                    "targetSiteOccupancy": round(min(0.95, 0.015 * sp), 4),
                    "targetLog2FC": round(lp, 5),
                }
                for sp, lp in zip(s_pts, lfc_pts)
            ]
            dr_base = analysis_mod.run_option_mimic_dose_response(
                db,
                {"jobId": b_dr["jobId"], "mirna": "hsa-miR-125b-5p", "dosePreset": "standard", "empiricalDoseSeries": series_4pt},
                root / "r3",
            )
            dr_plus100 = analysis_mod.run_option_mimic_dose_response(
                db,
                {
                    "jobId": b_dr["jobId"],
                    "mirna": "hsa-miR-125b-5p",
                    "dosePreset": "standard",
                    "empiricalDoseSeries": series_4pt + [{"doseNm": 100.0, "ago2LoadedSharePct": 75.0}],
                },
                root / "r3",
            )
            dc_base = dr_base["experimentalDoseCalibrationAudit"]
            dc_plus = dr_plus100["experimentalDoseCalibrationAudit"]
            self.assertEqual(dc_plus["validatedEmpiricalDomain"]["maxDoseNm"], dc_base["validatedEmpiricalDomain"]["maxDoseNm"])
            self.assertLess(float(dc_plus["validatedEmpiricalDomain"]["maxDoseNm"]), 10.0)
            self.assertEqual(float(dc_plus["stageDomains"]["doseNm_to_loadedShare"]["maxDoseNm"]), 100.0)
            self.assertIsNone(dr_plus100["curve"][-1]["experimentalConcentrationNm"])
            self.assertTrue(dr_plus100["curve"][-1]["isExtrapolatedConcentration"])
            self.assertEqual(dr_plus100["recommendedExperimentalConcentrationNm"], dr_base["recommendedExperimentalConcentrationNm"])
            self.assertIsNotNone(dc_plus["heldOutValidation"]["heldOutInverseDoseMaeNm"])
            self.assertGreaterEqual(float(dc_plus["heldOutValidation"]["heldOutInverseDosePi95Coverage"]), 0.0)

    def test_r20_04_shared_svd_design_constant_batch_invariance_paired_bootstrap_and_nan_missingness(self) -> None:
        """Item 4A, 4B, & 4C: Constant batch `B1` invariance (`CI = [-1, 1]`), `0` false hits on identical paired donors, & `np.nan` missingness (`0.0`)."""
        from scripts.run_benchmark_evaluation import (
            evaluate_cohort_stoichiometry_vs_de_separation,
            evaluate_external_mock_validation_manifest,
            load_replicate_library_matrix_override,
        )

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r20_db(root)
            (root / "srna.csv").write_text("miRNA,reads\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n", encoding="utf-8")
            (root / "paired_mock.tsv").write_text(
                "\n".join(
                    ["gene\tm_d1\tm_d2\tm_d3"]
                    + [f"MIR125_T{i:02d}\t199999.9\t399999.9\t799999.9" for i in range(1, 8)]
                    + [f"BG_G{i:03d}\t100000.0\t100000.0\t100000.0" for i in range(1, 15)]
                )
                + "\n",
                encoding="utf-8",
            )
            (root / "paired_trt.tsv").write_text(
                "\n".join(
                    ["gene\tt_d1\tt_d2\tt_d3"]
                    + [f"MIR125_T{i:02d}\t99999.9\t399999.9\t1599999.9" for i in range(1, 8)]
                    + [f"BG_G{i:03d}\t100000.0\t100000.0\t100000.0" for i in range(1, 15)]
                )
                + "\n",
                encoding="utf-8",
            )
            (root / "miss_mock.tsv").write_text(
                "\n".join(
                    ["gene\tm1\tm2\tm3"]
                    + [f"MIR125_T{i:02d}\t100.0\t100.0\t100.0" for i in range(1, 8)]
                    + [f"BG_G{i:03d}\t100.0\t100.0\t100.0" for i in range(1, 15)]
                )
                + "\n",
                encoding="utf-8",
            )
            (root / "miss_trt_1obs.tsv").write_text(
                "\n".join(
                    ["gene\tt1\tt2\tt3"]
                    + [f"MIR125_T{i:02d}\t100.0\t\t" for i in range(1, 8)]
                    + [f"BG_G{i:03d}\t100.0\t100.0\t100.0" for i in range(1, 15)]
                )
                + "\n",
                encoding="utf-8",
            )
            (root / "miss_mock_4.tsv").write_text(
                "\n".join(
                    ["gene\tm1\tm2\tm3\tm4"]
                    + [f"MIR125_T{i:02d}\t100.0\t100.0\t100.0\t100.0" for i in range(1, 8)]
                    + [f"BG_G{i:03d}\t100.0\t100.0\t100.0\t100.0" for i in range(1, 15)]
                )
                + "\n",
                encoding="utf-8",
            )
            (root / "miss_trt_2of4.tsv").write_text(
                "\n".join(
                    ["gene\tt1\tt2\tt3\tt4"]
                    + [f"MIR125_T{i:02d}\t100.0\t100.0\t\t" for i in range(1, 8)]
                    + [f"BG_G{i:03d}\t100.0\t100.0\t100.0\t100.0" for i in range(1, 15)]
                )
                + "\n",
                encoding="utf-8",
            )
            manifest = root / "manifest_r20_4.json"
            manifest.write_text(
                json.dumps(
                    {
                        "cohorts": [
                            {
                                "cohortId": "PAIRED_NO_BATCH",
                                "cellLine": "PrimaryDonor",
                                "perturbedMirna": "hsa-miR-125b-5p",
                                "perturbationTimeframe": "acute",
                                "baselineSmallRnaCsv": "srna.csv",
                                "mockControlTsv": "paired_mock.tsv",
                                "treatedTsv": "paired_trt.tsv",
                                "mockDonors": ["D1", "D2", "D3"],
                                "treatedDonors": ["D1", "D2", "D3"],
                            },
                            {
                                "cohortId": "PAIRED_CONST_BATCH_B1",
                                "cellLine": "PrimaryDonor",
                                "perturbedMirna": "hsa-miR-125b-5p",
                                "perturbationTimeframe": "acute",
                                "baselineSmallRnaCsv": "srna.csv",
                                "mockControlTsv": "paired_mock.tsv",
                                "treatedTsv": "paired_trt.tsv",
                                "mockDonors": ["D1", "D2", "D3"],
                                "treatedDonors": ["D1", "D2", "D3"],
                                "mockBatches": ["B1", "B1", "B1"],
                                "treatedBatches": ["B1", "B1", "B1"],
                            },
                            {
                                "cohortId": "MISSING_2OF3_TRT_1OBS",
                                "cellLine": "HeLa",
                                "perturbedMirna": "hsa-miR-125b-5p",
                                "perturbationTimeframe": "acute",
                                "baselineSmallRnaCsv": "srna.csv",
                                "mockControlTsv": "miss_mock.tsv",
                                "treatedTsv": "miss_trt_1obs.tsv",
                            },
                            {
                                "cohortId": "MISSING_2OF4_TRT_2OBS",
                                "cellLine": "HeLa",
                                "perturbedMirna": "hsa-miR-125b-5p",
                                "perturbationTimeframe": "acute",
                                "baselineSmallRnaCsv": "srna.csv",
                                "mockControlTsv": "miss_mock_4.tsv",
                                "treatedTsv": "miss_trt_2of4.tsv",
                            },
                        ]
                    }
                ),
                encoding="utf-8",
            )
            conn = sqlite3.connect(db)
            try:
                db_hash = analysis_mod.compute_reference_db_content_hash(db)
                ext = evaluate_external_mock_validation_manifest(manifest, conn, db, root / "runs", db_hash)
            finally:
                conn.close()
            c_no_b, c_const_b, c_miss_1obs, c_miss_2obs = ext["cohortResults"]
            self.assertAlmostEqual(float(c_no_b["effectSizeSummaryWith95Ci"]["meanDirectMinusBackgroundLog2FC"]), 0.0, places=4)
            self.assertAlmostEqual(float(c_const_b["effectSizeSummaryWith95Ci"]["meanDirectMinusBackgroundLog2FC"]), 0.0, places=4)
            self.assertAlmostEqual(float(c_no_b["effectSizeSummaryWith95Ci"]["ci95"][0]), -1.0, places=3)
            self.assertAlmostEqual(float(c_const_b["effectSizeSummaryWith95Ci"]["ci95"][0]), -1.0, places=3)
            self.assertAlmostEqual(float(c_const_b["effectSizeSummaryWith95Ci"]["ci95"][1]), 1.0, places=3)
            self.assertAlmostEqual(float(c_miss_1obs["effectSizeSummaryWith95Ci"]["meanDirectMinusBackgroundLog2FC"]), 0.0, places=6)
            self.assertEqual(c_miss_1obs["effectSizeSummaryWith95Ci"]["ci95"], [None, None])
            self.assertAlmostEqual(float(c_miss_2obs["effectSizeSummaryWith95Ci"]["meanDirectMinusBackgroundLog2FC"]), 0.0, places=6)
            self.assertEqual(c_miss_2obs["effectSizeSummaryWith95Ci"]["ci95"], [0.0, 0.0])

            # 4B: Paired 3 donors `10, 100, 1000` identical pre/post across 2,000 bootstrap draws -> `0` false `1.5x` hits!
            tsv_4b = root / "ident_paired.tsv"
            tsv_4b.write_text(
                "gene_id\teffective_length\tc_d1\tc_d2\tc_d3\tt_d1\tt_d2\tt_d3\n"
                + "".join(f"G_ID{i}\t1000\t10\t100\t1000\t10\t100\t1000\n" for i in range(1, 7)),
                encoding="utf-8",
            )
            ds_4b = load_replicate_library_matrix_override(
                tsv_4b,
                ["c", "t"],
                scale_spec={
                    "inputScale": "counts_with_effective_length_to_tpm",
                    "pseudocount": 0.0,
                    "identifierType": "gene_symbol",
                    "sampleDesign": [
                        {"sampleId": "c_d1", "condition": "c", "biologicalReplicate": "D1", "batchId": "B1"},
                        {"sampleId": "c_d2", "condition": "c", "biologicalReplicate": "D2", "batchId": "B1"},
                        {"sampleId": "c_d3", "condition": "c", "biologicalReplicate": "D3", "batchId": "B1"},
                        {"sampleId": "t_d1", "condition": "t", "biologicalReplicate": "D1", "batchId": "B1"},
                        {"sampleId": "t_d2", "condition": "t", "biologicalReplicate": "D2", "batchId": "B1"},
                        {"sampleId": "t_d3", "condition": "t", "biologicalReplicate": "D3", "batchId": "B1"},
                    ],
                },
            )
            sep_4b = evaluate_cohort_stoichiometry_vs_de_separation(
                ds_4b,
                ctrl_cond="c",
                trt_cond="t",
                pred_map={f"G_ID{i}": 0.0 for i in range(1, 7)},
                direct_genes={f"G_ID{i}" for i in range(1, 7)},
                n_boot=2000,
            )
            self.assertEqual(sum(sep_4b["bootstrapDown1_5xPositiveCountsByGene"].values()), 0)
            self.assertEqual(sum(sep_4b["bootstrapUp1_5xPositiveCountsByGene"].values()), 0)

    def test_r20_05_unified_mirbooking_perturbation_no_change_zero_down_0_1x_and_wrong_sign_scoring(self) -> None:
        """Item 5A & 5B: `no_change -> 0.0`, `down_0_1x -> 500->50`, steric comparability flag, & provenance-valid opposite-sign scoring."""
        import hashlib
        from scripts.run_benchmark_evaluation import (
            evaluate_external_mock_validation_manifest,
            load_mirna_weights_from_dict,
            resolve_shared_perturbation_for_comparators,
            score_official_mirbooking_identical_inputs,
            verify_external_mirbooking_provenance,
        )

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r20_db(root)
            (root / "srna.csv").write_text("miRNA,reads\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n", encoding="utf-8")
            (root / "mock.tsv").write_text(
                "\n".join(["gene\tm1\tm2\tm3"] + [f"MIR125_T{i:02d}\t40.0\t41.0\t39.0" for i in range(1, 8)] + [f"BG_G{i:03d}\t100.0\t101.0\t99.0" for i in range(1, 15)]) + "\n",
                encoding="utf-8",
            )
            (root / "trt_mimic.tsv").write_text(
                "\n".join(["gene\tt1\tt2\tt3"] + [f"MIR125_T{i:02d}\t22.0\t23.0\t21.0" for i in range(1, 8)] + [f"BG_G{i:03d}\t100.0\t101.0\t99.0" for i in range(1, 15)]) + "\n",
                encoding="utf-8",
            )
            mb_opp = root / "mb_opp.tsv"
            mb_opp.write_text(
                "\n".join(["gene_symbol\tlog2FC"] + [f"MIR125_T{i:02d}\t+0.45" for i in range(1, 8)] + [f"BG_G{i:03d}\t0.0" for i in range(1, 15)]) + "\n",
                encoding="utf-8",
            )
            mb_opp_sha = hashlib.sha256(mb_opp.read_bytes()).hexdigest()

            conn = sqlite3.connect(db)
            try:
                db_hash = analysis_mod.compute_reference_db_content_hash(db)
                base_w = load_mirna_weights_from_dict(conn, {"hsa-miR-125b-5p": 500.0, "hsa-let-7a-5p": 500.0})
                sp_nc = resolve_shared_perturbation_for_comparators(conn, raw_mirna="hsa-miR-125b-5p", effect_code="no_change", raw_mirna_weights=base_w)
                sp_d01 = resolve_shared_perturbation_for_comparators(conn, raw_mirna="hsa-miR-125b-5p", effect_code="down_0_1x", raw_mirna_weights=base_w)
                sp_lna = resolve_shared_perturbation_for_comparators(conn, raw_mirna="hsa-miR-125b-5p", effect_code="lna_antagomir", raw_mirna_weights=base_w)
                sp_mim = resolve_shared_perturbation_for_comparators(conn, raw_mirna="hsa-miR-125b-5p", effect_code="mimic_35pct", raw_mirna_weights=base_w)
                self.assertEqual(sp_nc["perturbedMirnaWeightsForMirbooking"]["hsa-miR-125b-5p"], 500.0)
                self.assertAlmostEqual(sp_d01["perturbedMirnaWeightsForMirbooking"]["hsa-miR-125b-5p"], 50.0, places=9)
                self.assertEqual(sp_lna["mirbookingStageComparability"], "approximate_abundance_surrogate_for_post_loading_steric_inhibitor")

                ctpm = {f"MIR125_T{i:02d}": 40.0 for i in range(1, 8)} | {f"BG_G{i:03d}": 100.0 for i in range(1, 15)}
                pred_nc, _ = score_official_mirbooking_identical_inputs(
                    conn,
                    baseline_mirna_weights=sp_nc["baselineMirnaWeights"],
                    perturbed_mirna_weights=sp_nc["perturbedMirnaWeightsForMirbooking"],
                    baseline_tpm=ctpm,
                    eval_genes=set(ctpm.keys()),
                )
                self.assertLessEqual(max(abs(v) for v in pred_nc.values()), 1e-12)

                _, mim_meta = score_official_mirbooking_identical_inputs(
                    conn,
                    baseline_mirna_weights=sp_mim["baselineMirnaWeights"],
                    perturbed_mirna_weights=sp_mim["perturbedMirnaWeightsForMirbooking"],
                    baseline_tpm=ctpm,
                    eval_genes=set(ctpm.keys()),
                )
                al = mim_meta["threeWayInputAlignmentAudit"]
                # Unverified provenance (missing sidecar) returns `officialProvenanceVerified == False`
                unver = verify_external_mirbooking_provenance(
                    None,
                    expected_mirna="hsa-miR-125b-5p",
                    expected_effect="mimic_35pct",
                    expected_direction="gain_of_function",
                    internal_alignment_audit=al,
                    output_tsv_sha256=mb_opp_sha,
                    overlap_count=len(ctpm),
                )
                self.assertFalse(unver["officialProvenanceVerified"])

                manifest = root / "manifest_r20_5.json"
                manifest.write_text(
                    json.dumps(
                        {
                            "cohorts": [
                                {
                                    "cohortId": "NO_CHANGE_COH",
                                    "cellLine": "HeLa",
                                    "perturbedMirna": "hsa-miR-125b-5p",
                                    "perturbationEffect": "no_change",
                                    "perturbationTimeframe": "acute",
                                    "baselineSmallRnaCsv": "srna.csv",
                                    "mockControlTsv": "mock.tsv",
                                    "treatedTsv": "mock.tsv",
                                },
                                {
                                    "cohortId": "WRONG_SIGN_PROVENANCE_VALID",
                                    "cellLine": "HeLa",
                                    "perturbedMirna": "hsa-miR-125b-5p",
                                    "perturbationEffect": "mimic_35pct",
                                    "perturbationTimeframe": "acute",
                                    "baselineSmallRnaCsv": "srna.csv",
                                    "mockControlTsv": "mock.tsv",
                                    "treatedTsv": "trt_mimic.tsv",
                                    "mirbookingGeneLfcTsv": "mb_opp.tsv",
                                    "mirbookingProvenance": {
                                        "officialPackageVersion": "mirbooking-1.0",
                                        "perturbedMirna": "hsa-miR-125b-5p",
                                        "appliedPerturbationEffect": "mimic_35pct",
                                        "perturbationDirection": "gain_of_function",
                                        "baselineMirnaSha256": al["baselineMirnaSha256"],
                                        "perturbedMirnaSha256": al["perturbedMirnaSha256"],
                                        "siteTableSha256": al["siteTableSha256"],
                                        "baselineExpressionSha256": al["baselineExpressionSha256"],
                                        "evaluatedGeneSetSha256": al["evaluatedGeneSetSha256"],
                                        "outputTsvSha256": mb_opp_sha,
                                    },
                                },
                            ]
                        }
                    ),
                    encoding="utf-8",
                )
                ext = evaluate_external_mock_validation_manifest(manifest, conn, db, root / "runs", db_hash)
            finally:
                conn.close()
            c_nc, c_opp = ext["cohortResults"]
            self.assertEqual(c_nc["appliedPerturbationEffect"], "no_change")
            self.assertTrue(c_opp["externalOfficialMirbookingProvenanceAudit"]["officialThreeWayInputAlignmentVerified"])
            self.assertTrue(c_opp["externalOfficialMirbookingProvenanceAudit"]["directTargetSignContradicted"])
            self.assertIsNotNone(c_opp["metrics"]["External_majorLab_miRBooking"])

    def test_r20_06_frozen_panel_technical_replicate_collapse_and_missing_cohort_or_gene_fail_closed(self) -> None:
        """Item 6A & 6B: `1` individual x `3`/`10` technical replicates -> `SD = None`; missing pre-registered cohort or gene -> `SD = None`."""
        import random as _py_random
        from scripts.run_benchmark_evaluation import compute_frozen_panel_between_sample_variance

        t1 = [
            {
                "cohort": "COH_A",
                "perturbedMirna": "hsa-miR-125b-5p",
                "arm1_mirageHigh_calibratedLinearLow": {"gene": "G1"},
                "arm2_calibratedLinearHigh_mirageLow": {"gene": "G2"},
            }
        ]
        for k_reps in (3, 10):
            rng_py = _py_random.Random(100 + k_reps)
            mat_k = [[10.0 + rng_py.gauss(0.0, 0.8) for _ in range(k_reps)], [10.0 + rng_py.gauss(0.0, 0.8) for _ in range(k_reps)]]
            cols_k = [f"m{i}" for i in range(k_reps)]
            out_k = compute_frozen_panel_between_sample_variance(
                t1,
                {"COH_A": {"genes": ["G1", "G2"], "columns": cols_k, "tpm_matrix": mat_k}},
                mock_columns_by_cohort={"COH_A": set(cols_k)},
                biological_units_by_cohort={"COH_A": ["Ind_1"] * k_reps},
            )
            self.assertEqual(out_k["independentEligibleSampleCount"], 1)
            self.assertIsNone(out_k["betweenSampleCompositeContrastSdLog2FC"])
            self.assertNotEqual(out_k["powerDesignStatus"], "confirmed_mock_biological_replicate_variance")

        t2 = t1 + [
            {
                "cohort": "COH_B",
                "perturbedMirna": "hsa-let-7a-5p",
                "arm1_mirageHigh_calibratedLinearLow": {"gene": "G3"},
                "arm2_calibratedLinearHigh_mirageLow": {"gene": "G4"},
            }
        ]
        ds_a = {
            "genes": ["G1", "G2"],
            "columns": ["m1", "m2", "m3"],
            "tpm_matrix": [[10.0, 11.2, 8.9], [10.0, 9.4, 10.7]],
        }
        out_miss_coh = compute_frozen_panel_between_sample_variance(t2, {"COH_A": ds_a})
        self.assertIsNone(out_miss_coh["betweenSampleCompositeContrastSdLog2FC"])
        self.assertIsNotNone(out_miss_coh["evaluableCohortsOnlySubsetAudit"]["subsetCompositeContrastSdLog2FC"])

        out_miss_gene = compute_frozen_panel_between_sample_variance(
            t2,
            {
                "COH_A": ds_a,
                "COH_B": {"genes": ["G3"], "columns": ["b1", "b2", "b3"], "tpm_matrix": [[10.0, 11.0, 9.2]]},
            },
        )
        self.assertIsNone(out_miss_gene["betweenSampleCompositeContrastSdLog2FC"])
        self.assertTrue(any(not r["evaluable"] for r in out_miss_gene["tripletEvaluabilityAudit"]))

    def test_r20_07_site_only_mediation_strict_gene_coord_pert_mirna_identity_and_paired_se(self) -> None:
        """Item 7: `site_only` rejects `OTHER_GENE:888-895` and empty `perturbedMirna`; `guide_only -> guide_level_only`; valid `site_only` passes."""
        exp_base = {
            "ago2LoadingShiftConcordant": True,
            "guideSpecificSiteOccupancyConcordant": True,
            "rnaResponseDirectionConcordant": True,
            "siteDeletionAndRestorationConcordant": True,
            "targetGene": "GATA6",
            "perturbedMirna": "hsa-miR-125b-5p",
            "mediatorGuides": ["hsa-let-7a-5p"],
            "intactEffectLog2FC": 0.24,
            "intactEffectSeLog2FC": 0.03,
            "mediatorDeletionEffectLog2FC": 0.01,
            "mediatorDeletionSeLog2FC": 0.03,
            "restoredEffectLog2FC": 0.24,
            "restoredEffectSeLog2FC": 0.03,
            "independentBiologicalUnits": 3,
            "residualDf": 4,
            "designPairing": "unpaired",
            "contrastSeSource": "unpaired_independent_groups",
        }
        # 1) Reviewer exact counterexample: `site_only` with model `GATA6:100-107`, declared `OTHER_GENE:888-895`, matching guide + empty `model_pert_mirna`
        bad_site = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=0.25,
            mediator_ko_lfc=0.005,
            unrelated_ko_lfc=0.24,
            restored_lfc=0.25,
            candidate_mediator_guides=["hsa-let-7a-5p"],
            candidate_mediator_sites=[("hsa-let-7a-5p", "GATA6", 100, 107)],
            intervention_scope="site_only",
            target_gene="GATA6",
            perturbation_payload={"mirna": ""},
            experimental_blinded_evidence={**exp_base, "mediatorSites": [["hsa-let-7a-5p", "OTHER_GENE", 888, 895]]},
        )
        self.assertFalse(bad_site["modelExperimentConcordanceAudit"]["identityMatched"])
        self.assertFalse(bad_site["siteSpecificExperimentalSupport"])
        self.assertFalse(bad_site["experimentalIntracellularMediationProven"])

        # 2) Same `OTHER_GENE:888-895` even with non-empty matching `perturbedMirna` MUST still fail `site_only`!
        bad_coord = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=0.25,
            mediator_ko_lfc=0.005,
            unrelated_ko_lfc=0.24,
            restored_lfc=0.25,
            candidate_mediator_guides=["hsa-let-7a-5p"],
            candidate_mediator_sites=[("hsa-let-7a-5p", "GATA6", 100, 107)],
            intervention_scope="site_only",
            target_gene="GATA6",
            perturbation_payload={"mirna": "hsa-miR-125b-5p"},
            experimental_blinded_evidence={**exp_base, "mediatorSites": [["hsa-let-7a-5p", "OTHER_GENE", 888, 895]]},
        )
        self.assertFalse(bad_coord["siteSpecificExperimentalSupport"])
        self.assertFalse(bad_coord["experimentalIntracellularMediationProven"])

        # 3) Insufficient biological units (`independentBiologicalUnits = 1`) MUST fail!
        one_unit = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=0.25,
            mediator_ko_lfc=0.005,
            unrelated_ko_lfc=0.24,
            restored_lfc=0.25,
            candidate_mediator_guides=["hsa-let-7a-5p"],
            candidate_mediator_sites=[("hsa-let-7a-5p", "GATA6", 100, 107)],
            intervention_scope="site_only",
            target_gene="GATA6",
            perturbation_payload={"mirna": "hsa-miR-125b-5p"},
            experimental_blinded_evidence={
                **exp_base,
                "independentBiologicalUnits": 1,
                "mediatorSites": [["hsa-let-7a-5p", "GATA6", 100, 107]],
            },
        )
        self.assertFalse(one_unit["siteSpecificExperimentalSupport"])
        self.assertFalse(one_unit["experimentalIntracellularMediationProven"])

        # 4) `guide_only` scope -> `mediationScopeVerified == "guide_level_only"`, `siteSpecificExperimentalSupport == False`
        guide_ok = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=0.25,
            mediator_ko_lfc=0.005,
            unrelated_ko_lfc=0.24,
            restored_lfc=0.25,
            candidate_mediator_guides=["hsa-let-7a-5p"],
            intervention_scope="guide_only",
            target_gene="GATA6",
            perturbation_payload={"mirna": "hsa-miR-125b-5p"},
            experimental_blinded_evidence=exp_base,
        )
        self.assertTrue(guide_ok["userInputConcordantWithModel"])
        self.assertFalse(guide_ok["experimentalIntracellularMediationProven"])
        self.assertFalse(guide_ok["siteSpecificExperimentalSupport"])
        self.assertEqual(guide_ok["mediationScopeVerified"], "guide_level_only")
        self.assertEqual(guide_ok["userFacingConcordanceLabel"], "申告された実験測定値とモデルが整合（ガイド単位）")

        # 5) Exact `site_only` match (`GATA6:100-107`, `ENST_GATA6.1`, `3` biological units, paired covariance) -> `siteSpecificExperimentalSupport == True`
        site_ok = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=0.25,
            mediator_ko_lfc=0.005,
            unrelated_ko_lfc=0.24,
            restored_lfc=0.25,
            candidate_mediator_guides=["hsa-let-7a-5p"],
            candidate_mediator_sites=[("hsa-let-7a-5p", "GATA6", 100, 107)],
            intervention_scope="site_only",
            target_gene="GATA6",
            perturbation_payload={"mirna": "hsa-miR-125b-5p", "transcriptId": "ENST_GATA6.1"},
            experimental_blinded_evidence={
                **exp_base,
                "designPairing": "paired",
                "transcriptId": "ENST_GATA6.1",
                "intactDeletionCovarianceLog2FC": 0.0004,
                "restoredDeletionCovarianceLog2FC": 0.0004,
                "mediatorSites": [["hsa-let-7a-5p", "GATA6", 100, 107, "ENST_GATA6.1"]],
            },
        )
        self.assertTrue(site_ok["userInputConcordantWithModel"])
        self.assertTrue(site_ok["siteSpecificExperimentalSupport"])
        self.assertFalse(site_ok["experimentalIntracellularMediationProven"])
        self.assertEqual(site_ok["mediationScopeVerified"], "site_specific")
        self.assertEqual(site_ok["userFacingConcordanceLabel"], "申告された実験測定値とモデルが整合（部位特異的・要約入力）")


class Round21V1180ScientificRegressionTests(unittest.TestCase):
    """
    Round-21 (v1.18.0, schema 19) scientific regression suite verifying all 8 review items & broader invariants:
      1) Separated primary MRE (`primary_isoform_*`) vs TF-propagated total-effect (`isoform_*`) bounds,
         `candidateTableEffectLayer`, `250:750` `MYC`+`REP_G` `1.5x` enclosure (`-0.60130719`), `400:600`
         public replay certification (`<= 1e-8`, 0 sign/1.5x mismatches), & uncoupled TF regulator promotion
      2) Canonical 6-part site identity `(gene, versioned_transcript_or_seq_hash, guide, coord_system, start, end)`,
         row-order & FASTA-order invariance on `REP_G` `80-87`, ambiguous transcript-omitted rejection, & alias non-amplification
      3) Stage-paired `(dose, pairedSampleId/cultureId, batchId)` dose domain gating (`Culture A/B/C` at `28.6793 nM`
         blocked from expanding `7.9917 nM`) & saturated `[1, 2, 4, 10, 100 nM]` (`[10, 20, 24, 25, 26]%`) decoupled
         forward vs inverse identifiability (`recommendedExperimentalConcentrationNm = None`, one-sided lower bound)
      4) Unified estimand across point estimate & 1,000 paired-donor bootstrap resamples on 20-donor unequal missingness
         (`-0.71429` with CI `[-0.71429, -0.71429]` under `equal_gene_weight`; `+0.88571` under `equal_donor_weight`)
         + empirical CI coverage simulation across missingness rates
      5) Full per-site tuple identity (blocking swapped `(TX1:100-107, TX2:200-207)` vs `(TX2:100-107, TX1:200-207)`),
         mandatory `independentBiologicalUnits >= 2` + `residualDf >= 1` + `contrastSeProvenance`, coordinate-conversion
         provenance audit, & separated `userInputConcordantWithModel` vs raw multi-assay `experimentalIntracellularMediationProven`
      6) Global donor-ID collapse across all mock conditions (`N = 2`, `df = 1`, `SD` invariant under cross-mock duplication
         and additive timepoint shifts) & `exploratory_proxy_pending_mock_replicates` when explicit donor IDs are omitted
      7) Separated `miRBooking` provenance vs gene coverage (`1/100` partial pre-converted TSV passes provenance, reports
         `0.01` coverage + shared-subset metrics, and sets full-gene metrics to `None` / `NA` without `0.0` imputation)
      8) Unified single-pass final-table uncertainty aggregation (`signFlipCount = 1`, `candidateInclusionFlipCount1_5x = 0`
         on 3-gene sub-1.5x sign-flip test) & direct GUI `uncertainGeneRows` navigation
    """

    def _build_r21_db(self, root: Path) -> Path:
        db = root / "r21_ref.sqlite"
        conn = sqlite3.connect(db)
        try:
            apply_schema(conn)
            seed_tissues(conn)
            add_mirna(conn, "hsa-miR-synth411-5p.1", "UAGUAGACCGUAUAGCGUACG", ["miR-synth411-5p.1"])
            add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
            add_mirna(conn, "hsa-miR-125b-5p", "UCCCUGAGACCCUAACUUGUGA", ["miR-125b-5p"])
            add_family(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1")
            add_family(conn, "hsa-let-7a-5p", "let-7-5p/98-5p")
            add_family(conn, "hsa-miR-125b-5p", "miR-125-5p")

            # `REP_G`, `MYC` (TF regulator), and `COMP_G` with multi-affinity DB sites (`lnKd = -3.0` vs `-8.0`)
            for gsym in ("REP_G", "MYC", "COMP_G"):
                add_prediction(conn, "miR-synth411-5p.1", gsym, -0.52, 99, 1, f"{gsym}_TXA.1", "8mer", "80-87", 1.0)
                add_binding_site(conn, "miR-synth411-5p.1", gsym, f"{gsym}_TXA.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -3.0)
                add_binding_site(conn, "miR-synth411-5p.1", gsym, f"{gsym}_TXB.1", 81, 88, "8mer", -0.52, -0.52, 1.0, -8.0)
                add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", gsym, f"{gsym}_TXA.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -3.0)
                add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", gsym, f"{gsym}_TXB.1", 81, 88, "8mer", -0.52, -0.52, 1.0, -8.0)

            add_prediction(conn, "let-7-5p/98-5p", "REP_G", -0.52, 99, 1, "REP_G_TXA.1", "8mer", "103-110", 1.0)
            add_binding_site(conn, "let-7-5p/98-5p", "REP_G", "REP_G_TXA.1", 103, 110, "8mer", -0.52, -0.52, 1.0, -8.0)
            add_guide_binding_site(conn, "hsa-let-7a-5p", "let-7-5p/98-5p", "REP_G", "REP_G_TXA.1", 103, 110, "8mer", -0.52, -0.52, 1.0, -8.0)

            for i_m in range(1, 8):
                gm = f"MIR125_T{i_m:02d}"
                add_prediction(conn, "miR-125-5p", gm, -0.52, 99, 1, f"ENST_M{i_m:02d}.1", "8mer", "60-67", 1.0)
                add_binding_site(conn, "miR-125-5p", gm, f"ENST_M{i_m:02d}.1", 60, 67, "8mer", -0.52, -0.52, 1.0, -5.0)
                add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", gm, f"ENST_M{i_m:02d}.1", 60, 67, "8mer", -0.52, -0.52, 1.0, -5.0)

            # 6 HPA expression profiles (`>= 6` required by `propagate_tf_cascade`) where `MYC` and `REP_G` strongly co-vary (`r = +1.0`)
            scales = [10.0, 25.0, 60.0, 140.0, 320.0, 750.0]
            tissues = [
                ("liver", "normal", "Liver Normal"),
                ("liver", "cancer", "Liver Cancer"),
                ("colon", "normal", "Colon Normal"),
                ("colon", "cancer", "Colon Cancer"),
                ("lung", "normal", "Lung Normal"),
                ("lung", "cancer", "Lung Cancer"),
            ]
            for sc, (tc, cd, lbl) in zip(scales, tissues):
                expr_p: dict[str, float] = {
                    "REP_G": sc,
                    "MYC": sc * 2.0,
                    "COMP_G": 15000.0,
                }
                for i_m in range(1, 8):
                    expr_p[f"MIR125_T{i_m:02d}"] = 120.0
                for j_bg in range(1, 20):
                    expr_p[f"BG_G{j_bg:03d}"] = 100.0
                add_expression_profile(conn, tc, cd, lbl, expr_p)
            conn.commit()
        finally:
            conn.close()
        return db

    def test_r21_01_tf_cascade_separated_bounds_zero_false_exclusion_and_exact_public_replay(self) -> None:
        """Item 1: TF cascade (`chronic`, `250:750` & `400:600` & uncoupled `loading_competition_only`) encloses `-0.60130719` & replays `<= 1e-8`."""
        fc_15 = math.log2(1.5)
        utr_rep = f"{'C' * 79}GUCUACUA{'C' * 15}CUACCUCA{'C' * 30}"
        utr_single = f"{'C' * 79}GUCUACUA{'C' * 53}"
        utr_text = (
            f">REP_G|REP_G_TXA.1\n{utr_rep}\n"
            f">MYC|MYC_TXA.1\n{utr_single}\n"
            f">COMP_G|COMP_G_TXA.1\n{utr_single}\n"
        )
        base_rna = "Gene_Symbol,TPM\nREP_G,100.0\nMYC,200.0\nCOMP_G,15000.0\nBG_G001,984700.0\n"

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r21_db(root)

            # 1A: Exact reviewer counterexample (`250:750`, `continuous_langmuir`, `up_100x`, `tfCascadeMode="chronic"`)
            b_250 = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,250\nhsa-let-7a-5p,750\n",
                    "baselineRnaText": base_rna,
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                },
                root / "c250",
            )
            orig_250 = {
                "jobId": b_250["jobId"],
                "mirna": "hsa-miR-synth411-5p.1",
                "effect": "up_100x",
                "tfCascadeMode": "chronic",
                "evaluateDoseStability": False,
                "utrSequencesText": utr_text,
            }
            p_250 = analysis_mod.run_option_mirna_perturbation(db, orig_250, root / "c250")
            self.assertEqual(p_250["candidateTableEffectLayer"], "total_primary_plus_tf_cascade")
            csv_250 = root / "c250" / b_250["jobId"] / Path(p_250["files"]["dataB"]).name
            with csv_250.open("r", encoding="utf-8") as fh:
                rows_250 = {r["Gene_Symbol"]: r for r in csv.DictReader(fh)}
            rep_250 = rows_250["REP_G"]

            # Replay admissible `lnKd = -8.0` state via public `run_option_mirna_perturbation`:
            # Primary MRE alone is `< 1.5x` (`-0.560762 > -0.584963`), whereas TF-propagated total exceeds `1.5x` (`-0.717716 < -0.584963`)!
            p_250_fixed8 = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    **orig_250,
                    "siteAffinityOverrides": {
                        "REP_G|REP_G_TXA.1|guide:hsa-miR-synth411-5p.1|utr_1based|80-87": -8.0,
                        "MYC|MYC_TXA.1|guide:hsa-miR-synth411-5p.1|utr_1based|80-87": -8.0,
                        "COMP_G|COMP_G_TXA.1|guide:hsa-miR-synth411-5p.1|utr_1based|80-87": -8.0,
                    },
                },
                root / "c250",
            )
            csv_250_f8 = root / "c250" / b_250["jobId"] / Path(p_250_fixed8["files"]["dataB"]).name
            with csv_250_f8.open("r", encoding="utf-8") as fh:
                lfc_250_fix8 = float({r["Gene_Symbol"]: r for r in csv.DictReader(fh)}["REP_G"]["log2_fold_change"])
            self.assertLess(lfc_250_fix8, -fc_15)
            # Total outer bounds MUST be certified non-empty, enclose `lfc_250_fix8`, and NEVER claim `robustly_excluded_1_5x`!
            self.assertLessEqual(float(rep_250["isoform_outer_min_log2fc"]), lfc_250_fix8 + 1e-8)
            self.assertGreaterEqual(float(rep_250["isoform_outer_max_log2fc"]), lfc_250_fix8 - 1e-8)
            self.assertEqual(rep_250["isoform_candidate_1_5x_status"], "affinity_assumption_dependent")
            self.assertNotEqual(rep_250["isoform_candidate_1_5x_status"], "robustly_excluded_1_5x")
            # Primary MRE bounds are preserved separately in `primary_isoform_*` (`> -0.584963`, `robustly_excluded_1_5x`)!
            self.assertGreater(float(rep_250["primary_isoform_outer_min_log2fc"]), -fc_15)
            self.assertEqual(rep_250["primary_isoform_candidate_1_5x_status"], "robustly_excluded_1_5x")
            self.assertGreater(float(rep_250["primary_isoform_outer_min_log2fc"]), float(rep_250["isoform_outer_min_log2fc"]) + 0.10)

            # 1B: Exact reviewer `400:600` witness replay test (0 false `witnessVerified=True`, `<= 1e-8` replay accuracy)
            b_400 = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,400\nhsa-let-7a-5p,600\n",
                    "baselineRnaText": base_rna,
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                },
                root / "c400",
            )
            orig_400 = {
                "jobId": b_400["jobId"],
                "mirna": "hsa-miR-synth411-5p.1",
                "effect": "up_100x",
                "tfCascadeMode": "chronic",
                "evaluateDoseStability": False,
                "utrSequencesText": utr_text,
            }
            p_400 = analysis_mod.run_option_mirna_perturbation(db, orig_400, root / "c400")
            for run_lbl, rdir_w, orig_pld, p_res, jid_r in (
                ("250", root / "c250", orig_250, p_250, b_250["jobId"]),
                ("400", root / "c400", orig_400, p_400, b_400["jobId"]),
            ):
                jw_all = p_res["isoformCooccurrenceSummary"]["jointSignAndAffinityWitnessesByGene"]
                for g_w, wdict in jw_all.items():
                    for wk_k, wrec in wdict.items():
                        if not isinstance(wrec, dict) or not wrec.get("witnessVerified"):
                            continue
                        rep_run = analysis_mod.run_option_mirna_perturbation(
                            db, {**orig_pld, **wrec["reproduciblePayloadOverrides"]}, rdir_w
                        )
                        csv_rp = rdir_w / jid_r / Path(rep_run["files"]["dataB"]).name
                        with csv_rp.open("r", encoding="utf-8") as fh:
                            rep_val = float({r["Gene_Symbol"]: r for r in csv.DictReader(fh)}[g_w]["log2_fold_change"])
                        exp_val = float(wrec["predictedLog2FC"])
                        self.assertLessEqual(abs(rep_val - exp_val), 1e-8)
                        self.assertFalse((rep_val > 1e-9 and exp_val < -1e-9) or (rep_val < -1e-9 and exp_val > 1e-9))
                        self.assertEqual(abs(rep_val) >= fc_15 - 1e-12, abs(exp_val) >= fc_15 - 1e-12)

            # 1C: Uncoupled `loading_competition_only` + `tfCascadeMode="chronic"` STILL couples `MYC` affinity into `REP_G` bounds!
            b_lc = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,250\nhsa-let-7a-5p,750\n",
                    "baselineRnaText": base_rna,
                    "options": {"matchingMode": "loading_competition_only", "activeMirnaFraction": 0.25},
                },
                root / "clc",
            )
            orig_lc = {
                "jobId": b_lc["jobId"],
                "mirna": "hsa-miR-synth411-5p.1",
                "effect": "up_100x",
                "tfCascadeMode": "chronic",
                "evaluateDoseStability": False,
                "utrSequencesText": utr_text,
            }
            p_lc = analysis_mod.run_option_mirna_perturbation(db, orig_lc, root / "clc")
            csv_lc = root / "clc" / b_lc["jobId"] / Path(p_lc["files"]["dataB"]).name
            with csv_lc.open("r", encoding="utf-8") as fh:
                rep_lc = {r["Gene_Symbol"]: r for r in csv.DictReader(fh)}["REP_G"]
            for myc_kd in (-3.0, -8.0):
                for rep_kd in (-3.0, -8.0):
                    p_chk = analysis_mod.run_option_mirna_perturbation(
                        db,
                        {
                            **orig_lc,
                            "siteAffinityOverrides": {
                                "REP_G|REP_G_TXA.1|guide:hsa-miR-synth411-5p.1|utr_1based|80-87": rep_kd,
                                "MYC|MYC_TXA.1|guide:hsa-miR-synth411-5p.1|utr_1based|80-87": myc_kd,
                            },
                        },
                        root / "clc",
                    )
                    csv_c = root / "clc" / b_lc["jobId"] / Path(p_chk["files"]["dataB"]).name
                    with csv_c.open("r", encoding="utf-8") as fh:
                        v_c = float({r["Gene_Symbol"]: r for r in csv.DictReader(fh)}["REP_G"]["log2_fold_change"])
                    self.assertLessEqual(float(rep_lc["isoform_outer_min_log2fc"]), v_c + 1e-8)
                    self.assertGreaterEqual(float(rep_lc["isoform_outer_max_log2fc"]), v_c - 1e-8)

    def test_r21_02_canonical_6part_site_key_order_invariance_ambiguous_rejection_and_alias_non_amplification(self) -> None:
        """Item 2: Distinct transcripts at `80-87` are invariant to row order & FASTA order, independent per transcript, reject ambiguity, and never amplify aliases."""
        utr_tx1 = f"{'C' * 79}GUCUACUA{'C' * 15}CUACCUCA{'C' * 30}"
        utr_tx2 = f"{'A' * 79}GUCUACUA{'A' * 53}"
        utr_comp = f"{'C' * 79}GUCUACUA{'C' * 53}"
        fasta_12 = f">REP_G|REP_G_TX1.1|0.5\n{utr_tx1}\n>REP_G|REP_G_TX2.2|0.5\n{utr_tx2}\n>COMP_G|COMP_G_TXA.1|1.0\n{utr_comp}\n"
        fasta_21 = f">COMP_G|COMP_G_TXA.1|1.0\n{utr_comp}\n>REP_G|REP_G_TX2.2|0.5\n{utr_tx2}\n>REP_G|REP_G_TX1.1|0.5\n{utr_tx1}\n"

        row_tx1_weak = {
            "gene": "REP_G",
            "transcriptId": "REP_G_TX1.1",
            "guide": "hsa-miR-synth411-5p.1",
            "coordinateSystem": "utr_1based",
            "utrStart": 80,
            "utrEnd": 87,
            "predictedLnKd": -3.0,
        }
        row_tx2_strong = {
            "gene": "REP_G",
            "transcriptId": "REP_G_TX2.2",
            "guide": "hsa-miR-synth411-5p.1",
            "coordinateSystem": "utr_1based",
            "utrStart": 80,
            "utrEnd": 87,
            "predictedLnKd": -8.0,
        }

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r21_db(root)
            b_res = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,400\nhsa-let-7a-5p,600\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nREP_G,100.0\nCOMP_G,15000.0\nBG_G001,984900.0\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                },
                root / "b2",
            )

            def _run_lfc(fasta_s: str, ov_in: object, _sub: str) -> float:
                pr = analysis_mod.run_option_mirna_perturbation(
                    db,
                    {
                        "jobId": b_res["jobId"],
                        "mirna": "hsa-miR-synth411-5p.1",
                        "effect": "up_100x",
                        "tfCascadeMode": "off",
                        "evaluateDoseStability": False,
                        "utrSequencesText": fasta_s,
                        "siteAffinityOverrides": ov_in,
                    },
                    root / "b2",
                )
                cp = root / "b2" / b_res["jobId"] / Path(pr["files"]["dataB"]).name
                with cp.open("r", encoding="utf-8") as fh:
                    return float({r["Gene_Symbol"]: r for r in csv.DictReader(fh)}["REP_G"]["log2_fold_change"])

            lfc_order_ab_f12 = _run_lfc(fasta_12, [row_tx1_weak, row_tx2_strong], "ab_f12")
            lfc_order_ba_f12 = _run_lfc(fasta_12, [row_tx2_strong, row_tx1_weak], "ba_f12")
            lfc_order_ab_f21 = _run_lfc(fasta_21, [row_tx1_weak, row_tx2_strong], "ab_f21")
            lfc_order_ba_f21 = _run_lfc(fasta_21, [row_tx2_strong, row_tx1_weak], "ba_f21")
            self.assertAlmostEqual(lfc_order_ab_f12, lfc_order_ba_f12, places=12)
            self.assertAlmostEqual(lfc_order_ab_f12, lfc_order_ab_f21, places=12)
            self.assertAlmostEqual(lfc_order_ab_f12, lfc_order_ba_f21, places=12)

            # Moving `TX1.1` and `TX2.2` independently moves `REP_G` separately, and `(TX1=-3, TX2=-8)` != `(TX1=-8, TX2=-3)`
            lfc_both_strong = _run_lfc(fasta_12, [{**row_tx1_weak, "predictedLnKd": -8.0}, row_tx2_strong], "both_strong")
            lfc_both_weak = _run_lfc(fasta_12, [row_tx1_weak, {**row_tx2_strong, "predictedLnKd": -3.0}], "both_weak")
            lfc_1s_2w = _run_lfc(
                fasta_12,
                [{**row_tx1_weak, "predictedLnKd": -8.0}, {**row_tx2_strong, "predictedLnKd": -3.0}],
                "1s_2w",
            )
            self.assertGreater(abs(lfc_both_strong - lfc_order_ab_f12), 0.05)
            self.assertGreater(abs(lfc_both_weak - lfc_order_ab_f12), 0.05)
            self.assertGreater(abs(lfc_order_ab_f12 - lfc_1s_2w), 0.05)

            # Ambiguous 2 rows without `transcriptId` OR 1 transcript-omitted row on a 2-sequence gene MUST raise `ValueError`!
            with self.assertRaises(ValueError):
                analysis_mod.parse_site_affinity_overrides(
                    [
                        {"gene": "REP_G", "guide": "hsa-miR-synth411-5p.1", "utrStart": 80, "utrEnd": 87, "predictedLnKd": -3.0},
                        {"gene": "REP_G", "guide": "hsa-miR-synth411-5p.1", "utrStart": 80, "utrEnd": 87, "predictedLnKd": -8.0},
                    ]
                )
            with self.assertRaises(ValueError):
                _run_lfc(
                    fasta_12,
                    [{"gene": "REP_G", "guide": "hsa-miR-synth411-5p.1", "utrStart": 80, "utrEnd": 87, "predictedLnKd": -8.0}],
                    "ambig_multi_seq",
                )

            # Registering the SAME sequence under 1 vs 3 versioned transcript aliases NEVER amplifies the predicted shift
            fasta_alias_1 = f">REP_G|REP_G_ALIAS.1|1.0\n{utr_tx1}\n>COMP_G|COMP_G_TXA.1|1.0\n{utr_comp}\n"
            fasta_alias_3 = (
                f">REP_G|REP_G_ALIAS.1|0.2\n{utr_tx1}\n"
                f">REP_G|REP_G_ALIAS.2|0.3\n{utr_tx1}\n"
                f">REP_G|REP_G_ALIAS.3|0.5\n{utr_tx1}\n"
                f">COMP_G|COMP_G_TXA.1|1.0\n{utr_comp}\n"
            )
            lfc_al_1 = _run_lfc(fasta_alias_1, [{"gene": "REP_G", "transcriptId": "REP_G_ALIAS.1", "guide": "hsa-miR-synth411-5p.1", "utrStart": 80, "utrEnd": 87, "predictedLnKd": -8.0}], "al1")
            lfc_al_3 = _run_lfc(fasta_alias_3, [{"gene": "REP_G", "transcriptId": "REP_G_ALIAS.2", "guide": "hsa-miR-synth411-5p.1", "utrStart": 80, "utrEnd": 87, "predictedLnKd": -8.0}], "al3")
            self.assertAlmostEqual(lfc_al_1, lfc_al_3, places=12)

    def test_r21_03_dose_stage_pairing_blocks_disjoint_cultures_and_saturated_series_gates_inverse_nm(self) -> None:
        """Item 3A & 3B: Disjoint `Culture A/B/C` at `28.6793 nM` never expands `7.9917 nM`, and saturated `[1,2,4,10,100 nM]` returns `recommendedExperimentalConcentrationNm=None` + one-sided lower bound."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r21_db(root)
            b_dr = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,50\nhsa-let-7a-5p,950\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                },
                root / "dr",
            )
            dr_probe = analysis_mod.run_option_mimic_dose_response(
                db, {"jobId": b_dr["jobId"], "mirna": "hsa-miR-125b-5p", "dosePreset": "standard"}, root / "dr"
            )
            c5, c15, c25, c35 = dr_probe["curve"][0], dr_probe["curve"][1], dr_probe["curve"][2], dr_probe["curve"][3]
            s_pts = [
                float(c5["realizedLoadedAgo2SharePct"]),
                0.5 * (float(c5["realizedLoadedAgo2SharePct"]) + float(c15["realizedLoadedAgo2SharePct"])),
                0.5 * (float(c15["realizedLoadedAgo2SharePct"]) + float(c25["realizedLoadedAgo2SharePct"])),
                float(c25["realizedLoadedAgo2SharePct"]),
            ]
            lfc_pts = [
                -float(c5["meanDirectLog2Drop"]),
                -0.5 * (float(c5["meanDirectLog2Drop"]) + float(c15["meanDirectLog2Drop"])),
                -0.5 * (float(c15["meanDirectLog2Drop"]) + float(c25["meanDirectLog2Drop"])),
                -float(c25["meanDirectLog2Drop"]),
            ]
            s0 = max(0.0, s_pts[0] - 4.5)
            series_4pt = [
                {
                    "doseNm": round(15.0 * (sp - s0) / max(1e-6, 75.0 - sp), 4),
                    "intracellularMirnaCopiesPerCell": round(400.0 + 350.0 * sp, 2),
                    "ago2LoadedSharePct": round(sp, 4),
                    "targetSiteOccupancy": round(min(0.95, 0.015 * sp), 4),
                    "targetLog2FC": round(lp, 5),
                }
                for sp, lp in zip(s_pts, lfc_pts)
            ]
            dr_4pt = analysis_mod.run_option_mimic_dose_response(
                db,
                {"jobId": b_dr["jobId"], "mirna": "hsa-miR-125b-5p", "empiricalDoseSeries": series_4pt},
                root / "dr",
            )
            max_4pt = float(dr_4pt["experimentalDoseCalibrationAudit"]["validatedEmpiricalDomain"]["maxDoseNm"])
            self.assertAlmostEqual(max_4pt, 7.9917, places=3)

            # Counterexample 3A: Append Culture A (loading only), Culture B (site occupancy only), Culture C (RNA only) at `28.6793 nM`
            sp_hi = float(c35["realizedLoadedAgo2SharePct"])
            disjoint_3abc = [
                {"doseNm": 28.6793, "cultureId": "Culture_A", "ago2LoadedSharePct": round(sp_hi, 4)},
                {"doseNm": 28.6793, "cultureId": "Culture_B", "targetSiteOccupancy": round(min(0.95, 0.015 * sp_hi), 4)},
                {"doseNm": 28.6793, "cultureId": "Culture_C", "targetLog2FC": round(-float(c35["meanDirectLog2Drop"]), 5)},
            ]
            dr_3abc = analysis_mod.run_option_mimic_dose_response(
                db,
                {"jobId": b_dr["jobId"], "mirna": "hsa-miR-125b-5p", "empiricalDoseSeries": series_4pt + disjoint_3abc},
                root / "dr",
            )
            aud_3abc = dr_3abc["experimentalDoseCalibrationAudit"]
            self.assertEqual(float(aud_3abc["validatedEmpiricalDomain"]["maxDoseNm"]), max_4pt)
            self.assertEqual(aud_3abc["unpairedStageIntegrationAudit"]["unpairedDosesNm"], [28.6793])
            self.assertFalse(aud_3abc["unpairedStageIntegrationAudit"]["expandsValidatedEmpiricalDomain"])
            self.assertLessEqual(float(dr_3abc["recommendedExperimentalConcentrationNm"]), max_4pt + 1e-6)
            self.assertIsNone(dr_3abc["curve"][3]["experimentalConcentrationNm"])

            # Counterexample 3B: Saturated `[1, 2, 4, 10, 100 nM]`, `loadedShare = [10, 20, 24, 25, 26]%`, `100 nM` held out
            sat_series = [
                {
                    "doseNm": float(d_v),
                    "ago2LoadedSharePct": float(sh_v),
                    "targetSiteOccupancy": round(0.02 * sh_v, 4),
                    "rnaMeanDirectLog2Drop": round(0.015 * sh_v, 5),
                    "heldOut": (d_v == 100),
                }
                for d_v, sh_v in ((1, 10), (2, 20), (4, 24), (10, 25), (100, 26))
            ]
            sat_curve_mock = [
                {
                    "occupancy": q_v,
                    "occupancyPct": int(q_v * 100),
                    "realizedLoadedAgo2SharePct": sh_v,
                    "meanDirectLog2Drop": round(0.015 * sh_v, 5),
                    "baselineEndogenousLoadedSharePct": 0.0,
                    "sweetSpotScore": round(0.1 * sh_v, 4),
                }
                for q_v, sh_v in ((0.05, 12.0), (0.15, 20.0), (0.25, 24.5), (0.35, 25.5), (0.50, 26.0))
            ]
            sat_aud = analysis_mod.evaluate_multistage_dose_calibration_series(
                sat_series, sat_curve_mock, baseline_endogenous_share_pct=0.0
            )
            self.assertTrue(sat_aud["forwardResponseCalibrated"])
            self.assertFalse(sat_aud["inverseConcentrationCalibrated"])
            self.assertFalse(sat_aud["experimentalConcentrationCalibrated"])
            self.assertEqual(sat_aud["calibrationStatus"], "forward_calibrated_inverse_unidentifiable_saturation")
            ho_pred_100 = sat_aud["heldOutValidation"]["predictions"][0]
            self.assertFalse(ho_pred_100["twoSidedIdentifiablePi95Covered"])
            self.assertFalse(ho_pred_100["inverseDoseCoveredByPi95"])
            self.assertGreater(float(ho_pred_100["foldErrorInverseDose"]), 7.5)
            self.assertGreater(float(ho_pred_100["oneSidedLowerBoundNm"]), 0.5)

            # End-to-end `run_option_mimic_dose_response` on a saturated series NEVER returns a single recommended `nM`
            sat_emp_for_dr = [
                {
                    "doseNm": float(d_v),
                    "ago2LoadedSharePct": round(s0 + frac_s * (float(c25["realizedLoadedAgo2SharePct"]) - s0), 4),
                    "targetSiteOccupancy": round(0.10 + 0.30 * frac_s, 4),
                    "targetLog2FC": round(-(0.02 + frac_s * float(c25["meanDirectLog2Drop"])), 5),
                    "heldOut": (d_v == 100),
                }
                for d_v, frac_s in ((1, 0.38), (2, 0.77), (4, 0.92), (10, 0.96), (100, 1.00))
            ]
            dr_sat = analysis_mod.run_option_mimic_dose_response(
                db,
                {"jobId": b_dr["jobId"], "mirna": "hsa-miR-125b-5p", "empiricalDoseSeries": sat_emp_for_dr},
                root / "dr",
            )
            self.assertTrue(dr_sat["forwardResponseCalibrated"])
            self.assertFalse(dr_sat["experimentalConcentrationCalibrated"])
            self.assertIsNone(dr_sat["recommendedExperimentalConcentrationNm"])
            self.assertTrue(all(r["experimentalConcentrationNm"] is None for r in dr_sat["curve"]))
            self.assertIsNotNone(dr_sat["recommendedConcentrationLowerBoundNm"])

    def test_r21_04_paired_donor_missingness_unified_estimand_and_ci_coverage(self) -> None:
        """Item 4: 20 paired donors (`T1=+1` in 20, `T2..T7=-1` in 2 & missing in 18, `BG=0`) gives `-0.71429` & matching CI + empirical coverage."""
        import random as _py_random
        from scripts.run_benchmark_evaluation import evaluate_external_mock_validation_manifest

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r21_db(root)
            (root / "srna.csv").write_text("miRNA,reads\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n", encoding="utf-8")
            donors_20 = [f"D{k:02d}" for k in range(1, 21)]
            mock_cols = [f"m_{d}" for d in donors_20]
            trt_cols = [f"t_{d}" for d in donors_20]

            # Exact reviewer counterexample:
            # `log2(trt + 0.1) - log2(mock + 0.1) = +1.0` on `MIR125_T01` in all 20 donors (`99.9 -> 199.9`),
            # `-1.0` on `MIR125_T02..T07` in `D01, D02` (`199.9 -> 99.9`) & missing (`""`) in `D03..D20`,
            # `0.0` on `BG_G001..BG_G014` (`100.0 -> 100.0`) in all 20 donors!
            mock_lines = ["gene\t" + "\t".join(mock_cols)]
            trt_lines = ["gene\t" + "\t".join(trt_cols)]
            mock_lines.append("MIR125_T01\t" + "\t".join(["99.9"] * 20))
            trt_lines.append("MIR125_T01\t" + "\t".join(["199.9"] * 20))
            for i_t in range(2, 8):
                mock_lines.append(f"MIR125_T{i_t:02d}\t" + "\t".join(["199.9", "199.9"] + ["199.9"] * 18))
                trt_lines.append(f"MIR125_T{i_t:02d}\t" + "\t".join(["99.9", "99.9"] + [""] * 18))
            for i_b in range(1, 15):
                mock_lines.append(f"BG_G{i_b:03d}\t" + "\t".join(["100.0"] * 20))
                trt_lines.append(f"BG_G{i_b:03d}\t" + "\t".join(["100.0"] * 20))
            (root / "m20.tsv").write_text("\n".join(mock_lines) + "\n", encoding="utf-8")
            (root / "t20.tsv").write_text("\n".join(trt_lines) + "\n", encoding="utf-8")

            manifest = root / "m20.json"
            base_coh = {
                "cellLine": "PrimaryDonor",
                "perturbedMirna": "hsa-miR-125b-5p",
                "perturbationTimeframe": "acute",
                "baselineSmallRnaCsv": "srna.csv",
                "mockControlTsv": "m20.tsv",
                "treatedTsv": "t20.tsv",
                "mockDonors": donors_20,
                "treatedDonors": donors_20,
            }
            manifest.write_text(
                json.dumps(
                    {
                        "cohorts": [
                            {**base_coh, "cohortId": "EQ_GENE_UNEST"},
                            {**base_coh, "cohortId": "EQ_DONOR", "estimandWeighting": "equal_donor_weight"},
                            {**base_coh, "cohortId": "FAIL_CLOSED", "missingGeneResamplePolicy": "fail_closed_incomplete_panel"},
                        ]
                    }
                ),
                encoding="utf-8",
            )
            conn = sqlite3.connect(db)
            try:
                db_hash = analysis_mod.compute_reference_db_content_hash(db)
                ext = evaluate_external_mock_validation_manifest(manifest, conn, db, root / "runs", db_hash)
            finally:
                conn.close()
            c_gene, c_donor, c_fc = ext["cohortResults"]
            es_gene = c_gene["effectSizeSummaryWith95Ci"]
            es_donor = c_donor["effectSizeSummaryWith95Ci"]
            es_fc = c_fc["effectSizeSummaryWith95Ci"]

            # Hand calculation: `(1 + 6 * (-1)) / 7 = -5/7 = -0.71429` AND 95% CI is `[-0.71429, -0.71429]`!
            self.assertAlmostEqual(float(es_gene["meanDirectMinusBackgroundLog2FC"]), -5.0 / 7.0, places=5)
            self.assertAlmostEqual(float(es_gene["ci95"][0]), -5.0 / 7.0, places=5)
            self.assertAlmostEqual(float(es_gene["ci95"][1]), -5.0 / 7.0, places=5)

            # Donor-equal-weight: 2 donors have `(1 - 6)/7 = -5/7`, 18 donors have `+1.0` -> `(2*(-5/7) + 18*1)/20 = +0.82857` enclosed in CI!
            expected_donor_mean = (2.0 * (-5.0 / 7.0) + 18.0 * 1.0) / 20.0
            self.assertAlmostEqual(float(es_donor["meanDirectMinusBackgroundLog2FC"]), expected_donor_mean, places=5)
            self.assertLessEqual(float(es_donor["ci95"][0]), expected_donor_mean + 1e-6)
            self.assertGreaterEqual(float(es_donor["ci95"][1]), expected_donor_mean - 1e-6)

            self.assertFalse(es_fc["estimable"])
            self.assertIsNone(es_fc["meanDirectMinusBackgroundLog2FC"])
            self.assertEqual(es_fc["ci95"], [None, None])

            # Empirical 95% CI coverage check across `0%` and `40%` missingness under the unified `equal_gene_weight` estimator
            rng_sim = _py_random.Random(20261201)
            true_means = [1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0]
            true_theta = sum(true_means) / len(true_means)
            for miss_rate in (0.0, 0.40):
                covered_cnt = 0
                valid_trials = 0
                for _ in range(120):
                    mat_d = [[tm + rng_sim.gauss(0.0, 0.35) for _ in range(20)] for tm in true_means]
                    if miss_rate > 0.0:
                        for r_i in range(1, 7):
                            mask_r = [rng_sim.random() < miss_rate for _ in range(20)]
                            if sum(1 for m_f in mask_r if not m_f) < 4:
                                for keep_j in rng_sim.sample(range(20), 4):
                                    mask_r[keep_j] = False
                            for c_j in range(20):
                                if mask_r[c_j]:
                                    mat_d[r_i][c_j] = float("nan")
                    b_draws: list[float] = []
                    for _k_b in range(300):
                        sel_c = [rng_sim.randrange(20) for _ in range(20)]
                        g_means: list[float] = []
                        ok_draw = True
                        for r_i in range(7):
                            vs_r = [mat_d[r_i][c_j] for c_j in sel_c if math.isfinite(mat_d[r_i][c_j])]
                            if not vs_r:
                                ok_draw = False
                                break
                            g_means.append(sum(vs_r) / len(vs_r))
                        if ok_draw:
                            b_draws.append(sum(g_means) / len(g_means))
                    if len(b_draws) >= 50:
                        valid_trials += 1
                        b_draws.sort()
                        m_q = len(b_draws)
                        p_lo = 0.025 * (m_q - 1)
                        p_hi = 0.975 * (m_q - 1)
                        i_lo, i_hi = int(math.floor(p_lo)), int(math.floor(p_hi))
                        lo_s = b_draws[i_lo] * (1.0 - (p_lo - i_lo)) + b_draws[min(m_q - 1, i_lo + 1)] * (p_lo - i_lo)
                        hi_s = b_draws[i_hi] * (1.0 - (p_hi - i_hi)) + b_draws[min(m_q - 1, i_hi + 1)] * (p_hi - i_hi)
                        if lo_s <= true_theta <= hi_s:
                            covered_cnt += 1
                self.assertGreaterEqual(covered_cnt / float(max(1, valid_trials)), 0.88)

    def test_r21_05_swapped_transcript_site_pairs_omitted_design_and_summary_vs_raw_mediation(self) -> None:
        """Item 5: Swapped `(TX1:100-107, TX2:200-207)` & omitted DF/units/SE provenance fail; valid summary vs raw unit proof are separated."""
        model_sites_2 = [
            ("hsa-let-7a-5p", "GATA6", 100, 107, "ENST_GATA6_TX1.1", "utr_1based"),
            ("hsa-let-7a-5p", "GATA6", 200, 207, "ENST_GATA6_TX2.1", "utr_1based"),
        ]
        exp_valid_base = {
            "ago2LoadingShiftConcordant": True,
            "guideSpecificSiteOccupancyConcordant": True,
            "rnaResponseDirectionConcordant": True,
            "siteDeletionAndRestorationConcordant": True,
            "targetGene": "GATA6",
            "perturbedMirna": "hsa-miR-125b-5p",
            "mediatorGuides": ["hsa-let-7a-5p"],
            "independentBiologicalUnits": 3,
            "residualDf": 2,
            "designPairing": "paired",
            "intactDeletionCovarianceLog2FC": 0.0005,
            "restoredDeletionCovarianceLog2FC": 0.0005,
            "intactEffectLog2FC": 0.25,
            "intactEffectSeLog2FC": 0.03,
            "mediatorDeletionEffectLog2FC": 0.01,
            "mediatorDeletionSeLog2FC": 0.03,
            "restoredEffectLog2FC": 0.24,
            "restoredEffectSeLog2FC": 0.03,
        }

        # 5A: Exact reviewer counterexample — swapped `(TX2:100-107, TX1:200-207)` MUST fail!
        swapped = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=0.25,
            mediator_ko_lfc=0.005,
            unrelated_ko_lfc=0.24,
            restored_lfc=0.25,
            candidate_mediator_guides=["hsa-let-7a-5p"],
            candidate_mediator_sites=model_sites_2,  # type: ignore[arg-type]
            intervention_scope="site_only",
            target_gene="GATA6",
            perturbation_payload={"mirna": "hsa-miR-125b-5p"},
            experimental_blinded_evidence={
                **exp_valid_base,
                "mediatorSites": [
                    ["hsa-let-7a-5p", "GATA6", 100, 107, "ENST_GATA6_TX2.1", "utr_1based"],
                    ["hsa-let-7a-5p", "GATA6", 200, 207, "ENST_GATA6_TX1.1", "utr_1based"],
                ],
            },
        )
        self.assertFalse(swapped["siteSpecificExperimentalSupport"])
        self.assertFalse(swapped["userInputConcordantWithModel"])
        self.assertFalse(swapped["experimentalIntracellularMediationProven"])
        self.assertIn(
            "mediator_site_transcript_coordinate_pair_mismatched",
            swapped["modelExperimentConcordanceAudit"]["rejectionReasons"],
        )

        # 5B: Exact reviewer counterexample — correct sites with omitted `independentBiologicalUnits` & `residualDf` MUST fail!
        exp_omitted_design = {
            k: v
            for k, v in exp_valid_base.items()
            if k not in {"independentBiologicalUnits", "residualDf"}
        }
        omitted_df = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=0.25,
            mediator_ko_lfc=0.005,
            unrelated_ko_lfc=0.24,
            restored_lfc=0.25,
            candidate_mediator_guides=["hsa-let-7a-5p"],
            candidate_mediator_sites=model_sites_2,  # type: ignore[arg-type]
            intervention_scope="site_only",
            target_gene="GATA6",
            perturbation_payload={"mirna": "hsa-miR-125b-5p"},
            experimental_blinded_evidence={
                **exp_omitted_design,
                "mediatorSites": [list(s) for s in model_sites_2],
            },
        )
        self.assertFalse(omitted_df["siteSpecificExperimentalSupport"])
        self.assertFalse(omitted_df["userInputConcordantWithModel"])
        self.assertFalse(omitted_df["experimentalIntracellularMediationProven"])

        # 5C: Paired design omitting paired contrast SE / covariance MUST fail!
        exp_unpaired_se_on_paired = {
            k: v
            for k, v in exp_valid_base.items()
            if k not in {"intactDeletionCovarianceLog2FC", "restoredDeletionCovarianceLog2FC"}
        }
        bad_paired_se = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=0.25,
            mediator_ko_lfc=0.005,
            unrelated_ko_lfc=0.24,
            restored_lfc=0.25,
            candidate_mediator_guides=["hsa-let-7a-5p"],
            candidate_mediator_sites=model_sites_2,  # type: ignore[arg-type]
            intervention_scope="site_only",
            target_gene="GATA6",
            perturbation_payload={"mirna": "hsa-miR-125b-5p"},
            experimental_blinded_evidence={
                **exp_unpaired_se_on_paired,
                "mediatorSites": [list(s) for s in model_sites_2],
            },
        )
        self.assertFalse(bad_paired_se["siteSpecificExperimentalSupport"])

        # 5D: Valid summary positive control (+ coordinate liftover provenance) passes `siteSpecificExperimentalSupport`
        # while keeping `experimentalIntracellularMediationProven == False`
        valid_summary = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=0.25,
            mediator_ko_lfc=0.005,
            unrelated_ko_lfc=0.24,
            restored_lfc=0.25,
            candidate_mediator_guides=["hsa-let-7a-5p"],
            candidate_mediator_sites=model_sites_2,  # type: ignore[arg-type]
            intervention_scope="site_only",
            target_gene="GATA6",
            perturbation_payload={"mirna": "hsa-miR-125b-5p"},
            experimental_blinded_evidence={
                **exp_valid_base,
                "mediatorSites": [
                    ["hsa-let-7a-5p", "GATA6", 1500, 1507, "ENST_GATA6_TX1.1", "cdna_1based"],
                    ["hsa-let-7a-5p", "GATA6", 200, 207, "ENST_GATA6_TX2.1", "utr_1based"],
                ],
                "coordinateConversions": [
                    {
                        "fromTranscriptId": "ENST_GATA6_TX1.1",
                        "fromCoordinateSystem": "cdna_1based",
                        "fromStart": 1500,
                        "fromEnd": 1507,
                        "toTranscriptId": "ENST_GATA6_TX1.1",
                        "toCoordinateSystem": "utr_1based",
                        "toStart": 100,
                        "toEnd": 107,
                        "conversionMethod": "cds_stop_offset_1400nt",
                        "alignmentProvenance": "GENCODE_v46_CDS_1_1400",
                    }
                ],
            },
        )
        self.assertTrue(valid_summary["userInputConcordantWithModel"])
        self.assertTrue(valid_summary["siteSpecificExperimentalSupport"])
        self.assertEqual(valid_summary["modelExperimentConcordanceAudit"]["coordinateConversionAudit"]["convertedSiteCount"], 1)
        self.assertFalse(valid_summary["experimentalIntracellularMediationProven"])

        # 5E: Verified raw per-biological-unit multi-assay replicates (`>= 3` units + `assayProvenanceId` + opposing loading/occupancy shift + specificity control)
        valid_raw = analysis_mod.verify_specific_mediation_pathway(
            intact_mediated_lfc=0.25,
            mediator_ko_lfc=0.005,
            unrelated_ko_lfc=0.24,
            restored_lfc=0.25,
            candidate_mediator_guides=["hsa-let-7a-5p"],
            candidate_mediator_sites=model_sites_2,  # type: ignore[arg-type]
            intervention_scope="site_only",
            target_gene="GATA6",
            perturbation_payload={"mirna": "hsa-miR-125b-5p"},
            experimental_blinded_evidence={
                "targetGene": "GATA6",
                "perturbedMirna": "hsa-miR-125b-5p",
                "mediatorGuides": ["hsa-let-7a-5p"],
                "mediatorSites": [list(s) for s in model_sites_2],
                "assayProvenanceId": "GEO_RAW_MEDIATION_ASSAY_001",
                "perBiologicalUnitMeasurements": [
                    {"unitId": "Clone_1", "ago2LoadingShift": -0.18, "siteOccupancyShift": -0.20, "unrelatedControlLog2FC": 0.23, "intactLog2FC": 0.24, "mediatorDeletionLog2FC": 0.01, "restoredLog2FC": 0.23},
                    {"unitId": "Clone_2", "ago2LoadingShift": -0.20, "siteOccupancyShift": -0.22, "unrelatedControlLog2FC": 0.25, "intactLog2FC": 0.26, "mediatorDeletionLog2FC": 0.00, "restoredLog2FC": 0.25},
                    {"unitId": "Clone_3", "ago2LoadingShift": -0.19, "siteOccupancyShift": -0.21, "unrelatedControlLog2FC": 0.24, "intactLog2FC": 0.25, "mediatorDeletionLog2FC": 0.02, "restoredLog2FC": 0.24},
                    {"unitId": "Clone_4", "ago2LoadingShift": -0.21, "siteOccupancyShift": -0.23, "unrelatedControlLog2FC": 0.24, "intactLog2FC": 0.25, "mediatorDeletionLog2FC": 0.01, "restoredLog2FC": 0.25},
                ],
            },
        )
        self.assertTrue(valid_raw["userInputConcordantWithModel"])
        self.assertTrue(valid_raw["siteSpecificExperimentalSupport"])
        self.assertTrue(valid_raw["experimentalIntracellularMediationProven"])

    def test_r21_06_frozen_panel_global_mock_donor_collapse_and_omitted_donor_id_exploratory_status(self) -> None:
        """Item 6: Duplicating the same 2 donors across two mock conditions preserves `N=2, df=1, SD`, and omitted donor IDs return `exploratory`."""
        from scripts.run_benchmark_evaluation import compute_frozen_panel_between_sample_variance

        triplets = [
            {
                "cohort": "COH_A",
                "perturbedMirna": "hsa-miR-125b-5p",
                "arm1_mirageHigh_calibratedLinearLow": {"gene": "G1"},
                "arm2_calibratedLinearHigh_mirageLow": {"gene": "G2"},
            }
        ]
        # 2 donors (`D1, D2`) where `log2(G1+0.1) - log2(G2+0.1)` differs across the 2 donors (`SD ~ 0.92867`)
        m_2don = [
            [199.9, 99.9],
            [99.9, 152.1],
            [100.0, 100.0],
        ]
        m_mean_1 = [[0.5 * (r[0] + r[1])] for r in m_2don]
        m_mean_2 = [[0.5 * (r[0] + r[1]), 0.5 * (r[0] + r[1])] for r in m_2don]
        ds_single_mock = {
            "genes": ["G1", "G2", "G3"],
            "columns": ["mock_1"],
            "tpm_matrix": m_mean_1,
            "de_replicates_by_condition": {"mock_1": m_2don},
            "biological_units_by_condition": {"mock_1": ["D1", "D2"]},
        }
        ds_dup_two_mocks = {
            "genes": ["G1", "G2", "G3"],
            "columns": ["mock_1", "mock_2"],
            "tpm_matrix": m_mean_2,
            "de_replicates_by_condition": {"mock_1": m_2don, "mock_2": [list(r) for r in m_2don]},
            "biological_units_by_condition": {"mock_1": ["D1", "D2"], "mock_2": ["D1", "D2"]},
        }
        # Same 2 donors at `mock_48h` with a 2x global expression shift `(y + 0.1) * 2 - 0.1` (`+1.0` additive shift in `log2(y+0.1)`)
        m_2don_shifted = [[(v + 0.1) * 2.0 - 0.1 for v in r] for r in m_2don]
        m_mean_tp = [[0.5 * (m_2don[i][0] + m_2don[i][1]), 0.5 * (m_2don_shifted[i][0] + m_2don_shifted[i][1])] for i in range(3)]
        ds_timepoint_mocks = {
            "genes": ["G1", "G2", "G3"],
            "columns": ["mock_24h", "mock_48h"],
            "tpm_matrix": m_mean_tp,
            "de_replicates_by_condition": {"mock_24h": m_2don, "mock_48h": m_2don_shifted},
            "biological_units_by_condition": {"mock_24h": ["D1", "D2"], "mock_48h": ["D1", "D2"]},
        }
        ds_omitted_ids = {
            "genes": ["G1", "G2", "G3"],
            "columns": ["mock_1"],
            "tpm_matrix": m_mean_1,
            "de_replicates_by_condition": {"mock_1": m_2don},
        }

        v_single = compute_frozen_panel_between_sample_variance(
            triplets, {"COH_A": ds_single_mock}, mock_columns_by_cohort={"COH_A": {"mock_1"}}
        )
        v_dup2 = compute_frozen_panel_between_sample_variance(
            triplets, {"COH_A": ds_dup_two_mocks}, mock_columns_by_cohort={"COH_A": {"mock_1", "mock_2"}}
        )
        v_tp = compute_frozen_panel_between_sample_variance(
            triplets, {"COH_A": ds_timepoint_mocks}, mock_columns_by_cohort={"COH_A": {"mock_24h", "mock_48h"}}
        )
        v_no_id = compute_frozen_panel_between_sample_variance(
            triplets, {"COH_A": ds_omitted_ids}, mock_columns_by_cohort={"COH_A": {"mock_1"}}
        )

        self.assertEqual(v_single["independentEligibleSampleCount"], 2)
        self.assertEqual(v_dup2["independentEligibleSampleCount"], 2)
        self.assertEqual(v_tp["independentEligibleSampleCount"], 2)
        self.assertEqual(float(v_single["effectiveDegreesOfFreedom"]), 1.0)
        self.assertEqual(float(v_dup2["effectiveDegreesOfFreedom"]), 1.0)
        self.assertEqual(float(v_tp["effectiveDegreesOfFreedom"]), 1.0)
        self.assertEqual(v_single["betweenSampleCompositeContrastSdLog2FC"], v_dup2["betweenSampleCompositeContrastSdLog2FC"])
        self.assertEqual(v_single["betweenSampleCompositeContrastSdLog2FC"], v_tp["betweenSampleCompositeContrastSdLog2FC"])
        self.assertEqual(v_single["powerDesignStatus"], "confirmed_mock_biological_replicate_variance")
        self.assertEqual(v_dup2["powerDesignStatus"], "confirmed_mock_biological_replicate_variance")
        self.assertEqual(v_no_id["powerDesignStatus"], "exploratory_proxy_pending_mock_replicates")

    def test_r21_07_partial_mirbooking_1_of_100_provenance_verified_full_gene_metrics_na(self) -> None:
        """Item 7: Provenance-valid `1/100` converted `miRBooking` TSV passes provenance, reports `0.01` coverage, and sets full-gene metrics to `None` (`NA`)."""
        import hashlib
        from scripts.run_benchmark_evaluation import (
            parse_mirbooking_gene_lfc_tsv,
            score_official_mirbooking_identical_inputs,
            score_single_perturbation_external_mirbooking,
        )

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r21_db(root)
            eval_100 = {f"MIR125_T{i:02d}" for i in range(1, 8)} | {f"G_EVAL_{k:03d}" for k in range(1, 94)}
            self.assertEqual(len(eval_100), 100)
            ctpm_100 = {g: 100.0 for g in sorted(eval_100)}
            obs_100 = {
                g: (-0.85 if g.startswith("MIR125_T") or g in {"G_EVAL_001", "G_EVAL_002", "G_EVAL_003"} else 0.02)
                for g in sorted(eval_100)
            }
            base_mir = {"hsa-miR-125b-5p": 50.0, "hsa-let-7a-5p": 950.0}
            pert_mir = {"hsa-miR-125b-5p": 588.461538, "hsa-let-7a-5p": 950.0}

            conn = sqlite3.connect(db)
            try:
                _, mb_meta = score_official_mirbooking_identical_inputs(
                    conn,
                    baseline_mirna_weights=base_mir,
                    perturbed_mirna_weights=pert_mir,
                    baseline_tpm=ctpm_100,
                    eval_genes=eval_100,
                )
            finally:
                conn.close()
            align_100 = mb_meta["threeWayInputAlignmentAudit"]

            # 1-gene partial TSV with 100% valid SHA-256 provenance
            tsv_1 = root / "partial_1of100.tsv"
            tsv_1.write_text("Gene_Symbol\tpred_log2fc\nMIR125_T01\t-0.90\n", encoding="utf-8")
            sha_1 = hashlib.sha256(tsv_1.read_bytes()).hexdigest()
            prov_1 = {
                "officialPackageVersion": "major-lab/mirbooking-1.0",
                "perturbedMirna": "hsa-miR-125b-5p",
                "appliedPerturbationEffect": "mimic_35pct",
                "perturbationDirection": "gain_of_function",
                "baselineMirnaSha256": align_100["baselineMirnaSha256"],
                "perturbedMirnaSha256": align_100["perturbedMirnaSha256"],
                "siteTableSha256": align_100["siteTableSha256"],
                "baselineExpressionSha256": align_100["baselineExpressionSha256"],
                "evaluatedGeneSetSha256": align_100["evaluatedGeneSetSha256"],
                "outputTsvSha256": sha_1,
            }
            parsed_1, meta_1 = parse_mirbooking_gene_lfc_tsv(tsv_1, eval_100)
            self.assertEqual(meta_1["evaluationCoverageRate"], 0.01)
            scored_1 = score_single_perturbation_external_mirbooking(
                obs_lfc=obs_100,
                direct_genes={f"MIR125_T{i:02d}" for i in range(1, 8)},
                coexp_overlap_genes=set(),
                fc_threshold=math.log2(1.5),
                pred_map=parsed_1,
                raw_delta_map=None,
                input_format="preconverted_gene_log2fc",
                prov_decl=prov_1,
                expected_mirna="hsa-miR-125b-5p",
                expected_effect="mimic_35pct",
                expected_direction="gain_of_function",
                internal_alignment_audit=align_100,
                output_tsv_sha256=sha_1,
            )
            self.assertTrue(scored_1["officialProvenanceVerified"])
            self.assertFalse(scored_1["fullGeneMetricsEligible"])
            self.assertEqual(scored_1["evaluationCoverageRate"], 0.01)
            self.assertIsNone(scored_1["fullGeneMetrics"])
            self.assertIsNotNone(scored_1["sharedSubsetMetrics"])
            self.assertIsNone(scored_1["sharedSubsetMetrics"]["roc_down"])

            # Full 100/100 explicit TSV passes BOTH provenance AND coverage -> non-null `fullGeneMetrics`
            tsv_100 = root / "full_100of100.tsv"
            tsv_100.write_text(
                "Gene_Symbol\tpred_log2fc\n"
                + "\n".join(f"{g}\t{-0.60 if g.startswith('MIR125_T') else 0.0}" for g in sorted(eval_100))
                + "\n",
                encoding="utf-8",
            )
            sha_100 = hashlib.sha256(tsv_100.read_bytes()).hexdigest()
            parsed_100, _ = parse_mirbooking_gene_lfc_tsv(tsv_100, eval_100)
            scored_100 = score_single_perturbation_external_mirbooking(
                obs_lfc=obs_100,
                direct_genes={f"MIR125_T{i:02d}" for i in range(1, 8)},
                coexp_overlap_genes=set(),
                fc_threshold=math.log2(1.5),
                pred_map=parsed_100,
                raw_delta_map=None,
                input_format="preconverted_gene_log2fc",
                prov_decl={**prov_1, "outputTsvSha256": sha_100},
                expected_mirna="hsa-miR-125b-5p",
                expected_effect="mimic_35pct",
                expected_direction="gain_of_function",
                internal_alignment_audit=align_100,
                output_tsv_sha256=sha_100,
            )
            self.assertTrue(scored_100["officialProvenanceVerified"])
            self.assertTrue(scored_100["fullGeneMetricsEligible"])
            self.assertIsNotNone(scored_100["fullGeneMetrics"])
            self.assertGreater(float(scored_100["fullGeneMetrics"]["roc_down"]), 0.70)

    def test_r21_08_sub_1_5x_sign_flip_unified_counts_and_gui_uncertain_gene_navigation(self) -> None:
        """Item 8: 3-gene TF-off run where 1 gene flips sign `< 1.5x` reports `signFlipCount=1, candidateInclusionFlipCount1_5x=0, ambiguousGeneCount=1` + `uncertainGeneRows`."""
        utr_rep = f"{'C' * 79}GUCUACUA{'C' * 15}CUACCUCA{'C' * 30}"
        utr_comp = f"{'C' * 79}GUCUACUA{'C' * 53}"
        utr_text = f">REP_G|REP_G_TXA.1\n{utr_rep}\n>COMP_G|COMP_G_TXA.1\n{utr_comp}\n"

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r21_db(root)
            b_8 = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,500\nhsa-let-7a-5p,500\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nREP_G,100.0\nCOMP_G,15000.0\nBG_G001,984900.0\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                },
                root / "r8",
            )
            p_8 = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": b_8["jobId"],
                    "mirna": "hsa-miR-synth411-5p.1",
                    "effect": "up_100x",
                    "tfCascadeMode": "off",
                    "evaluateDoseStability": False,
                    "utrSequencesText": utr_text,
                },
                root / "r8",
            )
            csv_8 = root / "r8" / b_8["jobId"] / Path(p_8["files"]["dataB"]).name
            with csv_8.open("r", encoding="utf-8") as fh:
                rows_8 = list(csv.DictReader(fh))
            by_g = {r["Gene_Symbol"]: r for r in rows_8}
            self.assertEqual(len(rows_8), 3)
            self.assertEqual(by_g["REP_G"]["isoform_sign_status"], "sign_flip_confirmed")
            self.assertTrue(all(r["isoform_candidate_1_5x_status"] == "robustly_excluded_1_5x" for r in rows_8))

            ic = p_8["isoformCooccurrenceSummary"]
            self.assertEqual(ic["signFlipCount"], 1)
            self.assertEqual(ic["candidateInclusionFlipCount1_5x"], 0)
            self.assertEqual(ic["indeterminateRobustnessGeneCount"], 0)
            self.assertEqual(ic["ambiguousGeneCount"], 1)
            self.assertEqual([g["Gene_Symbol"] for g in ic["topAmbiguousGenes"]], ["REP_G"])
            self.assertEqual(p_8["summary"]["changed1_5x"], 0)
            self.assertEqual([r["Gene_Symbol"] for r in p_8["uncertainGeneRows"]], ["REP_G"])
            app_js = (Path(__file__).resolve().parents[1] / "public" / "app.js").read_text(encoding="utf-8")
            self.assertIn("result.isoformCooccurrenceSummary.signFlipCount", app_js)
            self.assertIn("option-gene-row-", app_js)


class Round22V1190ScientificRegressionTests(unittest.TestCase):
    """
    Round-22 (v1.19.0, schema 20) end-to-end scientific regression suite verifying all 6
    peer-review counterexamples via public user pathways across both NumPy and pure-Python modes:
      1) Continuous TF cascade drive across `0.0 vs 1e-7` UTR share & `|fc1| = 0.15` + exact
         4-corner box outer enclosure of interior `(0.5, 0.5)` mixtures (`CCND1` under `MYC`)
      2) Per-coordinate `by_guide` + `by_family` hybrid site resolution (`hsa-miR-17-5p`
         represses `CTDSPL` / `SIX6` / `MARCH4` while preserving `AMMECR1L` guide-specific KD)
      3) 2-Step (`Step 1 utrSequencesText -> Step 2 siteAffinityOverrides`) ambiguous base
         transcript ID rejection (`ENST_DV` when `ENST_DV.1` & `ENST_DV.2` differ), empty-list
         truthiness guard (`unambiguousSourceTranscriptBases == []`), & 5-tuple `maskedSiteKeys`
      4) Per-dose local LODO inverse-identifiability gate (blocking `heldOut=2 nM` on saturated
         `[1, 2, 4, 10, 100 nM]`) & capping `oneSidedConcentrationLowerBoundNm` at `maxTestedDoseNm`
      5) Causal direction (`ago2LoadingShift` opposing target `log2FC`, concordant `siteOccupancyShift`)
         & off-target `unrelatedControlLog2FC` specificity gate in `perBiologicalUnitMeasurements`
      6) Locked target-panel denominator (`estimable=False` when `6/7` targets are missing in
         crossover OLS) & donor-cluster HC2 wild bootstrap in `evaluate_external_mock_validation_manifest`
      7) Full `run_section17_v1_18_0_round21_audits` + `run_section18_v1_19_0_round22_audits`
         parity across NumPy & pure-Python + machine-readable counterexample JSON verification
    """

    def _build_r22_db(self, root: Path) -> Path:
        from scripts.init_db import (
            add_binding_site,
            add_expression_profile,
            add_family,
            add_guide_binding_site,
            add_mirna,
            add_prediction,
            apply_schema,
            seed_tissues,
        )

        db_path = root / "r22_ref.sqlite"
        conn = sqlite3.connect(db_path)
        try:
            apply_schema(conn)
            seed_tissues(conn)
            add_mirna(conn, "hsa-miR-synth411-5p.1", "UAGUAGACCGUAUAGCGUACG", ["miR-synth411-5p.1"])
            add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
            add_mirna(conn, "hsa-miR-17-5p", "CAAAGUGCUUACAGUGCAGGUAG", ["miR-17-5p"])
            add_mirna(conn, "hsa-miR-125b-5p", "UCCCUGAGACCCUAACUUGUGA", ["miR-125b-5p"])
            add_family(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1")
            add_family(conn, "hsa-let-7a-5p", "let-7-5p/98-5p")
            add_family(conn, "hsa-miR-17-5p", "miR-17-5p/20-5p/93-5p/106-5p/519-3p")
            add_family(conn, "hsa-miR-125b-5p", "miR-125-5p")

            add_prediction(conn, "miR-synth411-5p.1", "MYC", -0.55, 99, 1, "MYC_TX1.1", "8mer", "80-87", 1.0)
            add_binding_site(conn, "miR-synth411-5p.1", "MYC", "MYC_TX1.1", 80, 87, "8mer", -0.55, -0.55, 1.0, -7.2)
            add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", "MYC", "MYC_TX1.1", 80, 87, "8mer", -0.55, -0.55, 1.0, -7.2)

            add_prediction(conn, "let-7-5p/98-5p", "CCND1", -0.35, 95, 1, "CCND1_TX1.1", "8mer", "103-110", 1.0)
            add_binding_site(conn, "let-7-5p/98-5p", "CCND1", "CCND1_TX1.1", 103, 110, "8mer", -0.35, -0.35, 1.0, -5.0)
            add_guide_binding_site(conn, "hsa-let-7a-5p", "let-7-5p/98-5p", "CCND1", "CCND1_TX1.1", 103, 110, "8mer", -0.35, -0.35, 1.0, -5.0)

            # Guide vs family discrepancy fixture: `AMMECR1L` in both (guide KD=-7.8 vs family KD=-3.5), `AMMECR_WEAK_FAM` with `-3.5` only, `CTDSPL`, `SIX6`, `MARCH4` ONLY in `target_binding_site`!
            add_prediction(conn, "miR-17-5p/20-5p/93-5p/106-5p/519-3p", "AMMECR1L", -0.50, 98, 1, "ENST_AMM.1", "8mer", "60-67", 1.0)
            add_binding_site(conn, "miR-17-5p/20-5p/93-5p/106-5p/519-3p", "AMMECR1L", "ENST_AMM.1", 60, 67, "8mer", -0.50, -0.50, 1.0, -3.5)
            add_guide_binding_site(conn, "hsa-miR-17-5p", "miR-17-5p/20-5p/93-5p/106-5p/519-3p", "AMMECR1L", "ENST_AMM.1", 60, 67, "8mer", -0.50, -0.50, 1.0, -7.8)
            add_prediction(conn, "miR-17-5p/20-5p/93-5p/106-5p/519-3p", "AMMECR_WEAK_FAM", -0.50, 98, 1, "ENST_AMMW.1", "8mer", "60-67", 1.0)
            add_binding_site(conn, "miR-17-5p/20-5p/93-5p/106-5p/519-3p", "AMMECR_WEAK_FAM", "ENST_AMMW.1", 60, 67, "8mer", -0.50, -0.50, 1.0, -3.5)
            for g_fam_only in ("CTDSPL", "SIX6", "MARCH4"):
                add_prediction(conn, "miR-17-5p/20-5p/93-5p/106-5p/519-3p", g_fam_only, -0.82, 99, 2, f"ENST_{g_fam_only}.1", "8mer", "120-127", 1.0)
                add_binding_site(conn, "miR-17-5p/20-5p/93-5p/106-5p/519-3p", g_fam_only, f"ENST_{g_fam_only}.1", 120, 127, "8mer", -0.45, -0.45, 1.0, -6.8)
                add_binding_site(conn, "miR-17-5p/20-5p/93-5p/106-5p/519-3p", g_fam_only, f"ENST_{g_fam_only}.1", 220, 227, "8mer", -0.40, -0.40, 1.0, -6.5)

            # Dual-version same base ENST gene `DUAL_VER_G` (`ENST_DV.1` vs `ENST_DV.2`)
            add_prediction(conn, "miR-synth411-5p.1", "DUAL_VER_G", -0.52, 99, 1, "ENST_DV.1", "8mer", "80-87", 1.0)
            add_binding_site(conn, "miR-synth411-5p.1", "DUAL_VER_G", "ENST_DV.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -3.0)
            add_binding_site(conn, "miR-synth411-5p.1", "DUAL_VER_G", "ENST_DV.2", 80, 87, "8mer", -0.52, -0.52, 1.0, -8.0)
            add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", "DUAL_VER_G", "ENST_DV.1", 80, 87, "8mer", -0.52, -0.52, 1.0, -3.0)
            add_guide_binding_site(conn, "hsa-miR-synth411-5p.1", "miR-synth411-5p.1", "DUAL_VER_G", "ENST_DV.2", 80, 87, "8mer", -0.52, -0.52, 1.0, -8.0)

            for i_m in range(1, 8):
                gm = f"MIR125_T{i_m:02d}"
                add_prediction(conn, "miR-125-5p", gm, -0.52, 99, 1, f"ENST_M{i_m:02d}.1", "8mer", "60-67", 1.0)
                add_binding_site(conn, "miR-125-5p", gm, f"ENST_M{i_m:02d}.1", 60, 67, "8mer", -0.52, -0.52, 1.0, -5.0)
                add_guide_binding_site(conn, "hsa-miR-125b-5p", "miR-125-5p", gm, f"ENST_M{i_m:02d}.1", 60, 67, "8mer", -0.52, -0.52, 1.0, -5.0)

            for sc22, (tc22, cd22, lbl22) in zip(
                [10.0, 25.0, 60.0, 140.0, 320.0, 750.0],
                [("liver", "normal", "LN"), ("liver", "cancer", "LC"), ("colon", "normal", "CN"), ("colon", "cancer", "CC"), ("lung", "normal", "LuN"), ("lung", "cancer", "LuC")],
            ):
                ep = {
                    "MYC": sc22 * 2.0,
                    "CCND1": sc22,
                    "AMMECR1L": 60.0,
                    "AMMECR_WEAK_FAM": 60.0,
                    "CTDSPL": 60.0,
                    "SIX6": 60.0,
                    "MARCH4": 60.0,
                    "DUAL_VER_G": 100.0,
                }
                for i_m in range(1, 8):
                    ep[f"MIR125_T{i_m:02d}"] = 100.0
                for j_b in range(1, 20):
                    ep[f"BG_G{j_b:03d}"] = 100.0
                add_expression_profile(conn, tc22, cd22, lbl22, ep)
            conn.commit()
        finally:
            conn.close()
        return db_path

    def test_r22_01_continuous_tf_cascade_gate_free_drive_and_4corner_outer_enclosure(self) -> None:
        """Item 1: Zero step jump at `0.0 vs 1e-7` UTR share & `|fc1|=0.15`, and `[outer_min, outer_max]` encloses interior `(0.5, 0.5)`."""
        # Direct continuity check around `|fc1| = 0.15` and `direct_share = 0`
        d_below = analysis_mod._compute_continuous_tf_drive(-0.149999, 0.0)[0]
        d_above = analysis_mod._compute_continuous_tf_drive(-0.150001, 0.0)[0]
        self.assertLessEqual(abs(d_above - d_below), 1e-5)
        self.assertEqual(analysis_mod._compute_continuous_tf_drive(-0.50, 0.0)[0], analysis_mod._compute_continuous_tf_drive(-0.50, 0.0)[0])
        self.assertLessEqual(
            abs(analysis_mod._compute_continuous_tf_drive(-0.50, 1e-7)[0] - analysis_mod._compute_continuous_tf_drive(-0.50, 0.0)[0]),
            1e-6,
        )

        utr_myc_motif = f"{'C' * 79}GUCUACUA{'C' * 53}"
        utr_ccnd1 = f"{'C' * 102}CUACCUCA{'C' * 30}"
        utr_txt = f">MYC|MYC_TX1.1\n{utr_myc_motif}\n>MYC|MYC_TX_FREE.1\n{'C' * 140}\n>CCND1|CCND1_TX1.1\n{utr_ccnd1}\n"

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r22_db(root)
            np_modes = (True, False) if getattr(analysis_mod, "np", None) is not None else (False,)
            for use_np in np_modes:
                with mock.patch.object(analysis_mod, "HAS_NUMPY", use_np):
                    for mm in ("loading_competition_only", "continuous_langmuir"):
                        rdir = root / f"tf_{mm[:4]}_{use_np}"
                        b = analysis_mod.run_analysis(
                            db,
                            {
                                "tissue": "liver",
                                "condition": "normal",
                                "inputType": "ngs",
                                "dataUseAcknowledged": True,
                                "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,150\nhsa-let-7a-5p,850\n",
                                "baselineRnaText": "Gene_Symbol,TPM\nMYC,80.0\nCCND1,80.0\nBG_G001,999840.0\n",
                                "options": {"matchingMode": mm, "activeMirnaFraction": 0.5},
                            },
                            rdir,
                        )

                        def _run_myc_share(sh_v: float | None) -> dict[str, str]:
                            pld: dict = {
                                "jobId": b["jobId"],
                                "mirna": "hsa-miR-synth411-5p.1",
                                "effect": "mimic_35pct",
                                "tfCascadeMode": "chronic",
                                "evaluateDoseStability": False,
                                "utrSequencesText": utr_txt,
                                "utrIsoformProfiles": (
                                    {"MYC": {"MYC_TX1.1": sh_v, "MYC_TX_FREE.1": 1.0 - sh_v}, "CCND1": {"CCND1_TX1.1": 1.0}}
                                    if sh_v is not None
                                    else {"CCND1": {"CCND1_TX1.1": 1.0}}
                                ),
                            }
                            res = analysis_mod.run_option_mirna_perturbation(db, pld, rdir)
                            with (rdir / b["jobId"] / Path(res["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                                return {r["Gene_Symbol"]: r for r in csv.DictReader(fh)}["CCND1"]

                        r_s0 = float(_run_myc_share(0.0)["log2_fold_change"])
                        r_eps = float(_run_myc_share(1e-7)["log2_fold_change"])
                        r_05 = float(_run_myc_share(0.5)["log2_fold_change"])
                        r_unk = _run_myc_share(None)
                        self.assertLessEqual(abs(r_eps - r_s0), 1e-5)
                        self.assertLessEqual(float(r_unk["isoform_min_log2fc"]), r_05 + 1e-8)
                        self.assertGreaterEqual(float(r_unk["isoform_max_log2fc"]), r_05 - 1e-8)
                        if mm == "loading_competition_only":
                            self.assertLessEqual(float(r_unk["isoform_outer_min_log2fc"]), r_05 + 1e-8)
                            self.assertGreaterEqual(float(r_unk["isoform_outer_max_log2fc"]), r_05 - 1e-8)

    def test_r22_02_hybrid_per_coordinate_guide_plus_family_site_resolution(self) -> None:
        """Item 2: `hsa-miR-17-5p` represses `CTDSPL`, `SIX6`, `MARCH4` via `by_family` supplement while preserving `AMMECR1L` guide-specific KD."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r22_db(root)
            np_modes = (True, False) if getattr(analysis_mod, "np", None) is not None else (False,)
            for use_np in np_modes:
                with mock.patch.object(analysis_mod, "HAS_NUMPY", use_np):
                    rdir = root / f"m17_{use_np}"
                    b = analysis_mod.run_analysis(
                        db,
                        {
                            "tissue": "liver",
                            "condition": "normal",
                            "inputType": "ngs",
                            "dataUseAcknowledged": True,
                            "pastedText": "miRNA,expression\nhsa-miR-17-5p,50\nhsa-let-7a-5p,950\n",
                            "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.5},
                        },
                        rdir,
                    )
                    p = analysis_mod.run_option_mirna_perturbation(
                        db,
                        {"jobId": b["jobId"], "mirna": "hsa-miR-17-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                        rdir,
                    )
                    with (rdir / b["jobId"] / Path(p["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                        by_g = {r["Gene_Symbol"]: r for r in csv.DictReader(fh)}
                    for g_fam_only in ("CTDSPL", "SIX6", "MARCH4"):
                        self.assertLess(float(by_g[g_fam_only]["log2_fold_change"]), -0.08)
                        self.assertGreater(float(by_g[g_fam_only]["perturbed_mirna_log2fc"]), -2.0)
                        self.assertLess(float(by_g[g_fam_only]["perturbed_mirna_log2fc"]), -0.08)
                    # `AMMECR1L` retains strong guide-specific KD (`-7.8`), >3x stronger repression than `AMMECR_WEAK_FAM` (`-3.5`)!
                    amm_lfc = float(by_g["AMMECR1L"]["log2_fold_change"])
                    weak_lfc = float(by_g["AMMECR_WEAK_FAM"]["log2_fold_change"])
                    self.assertLess(amm_lfc, -0.05)
                    self.assertLess(amm_lfc, 3.0 * weak_lfc)

    def test_r22_03_two_step_ambiguous_base_transcript_rejection_empty_list_guard_and_5tuple_site_mask(self) -> None:
        """Item 3: Step 1 `utrSequencesText` -> Step 2 unversioned `ENST_DV` raises `ValueError`; 5-tuple `maskedSiteKeys` masks `ENST_DV.1` only."""
        utr_1 = f"{'C' * 79}GUCUACUA{'C' * 53}"
        utr_2 = f"{'A' * 79}GUCUACUA{'A' * 53}"
        utr_dv = f">DUAL_VER_G|ENST_DV.1|0.5\n{utr_1}\n>DUAL_VER_G|ENST_DV.2|0.5\n{utr_2}\n"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r22_db(root)
            b = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-synth411-5p.1,400\nhsa-let-7a-5p,600\n",
                    "utrSequencesText": utr_dv,
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.5},
                },
                root / "s1",
            )
            # Step 2 omitting `utrSequencesText` while passing unversioned `ENST_DV` MUST raise ValueError!
            with self.assertRaises(ValueError):
                analysis_mod.run_option_mirna_perturbation(
                    db,
                    {
                        "jobId": b["jobId"],
                        "mirna": "hsa-miR-synth411-5p.1",
                        "effect": "mimic_35pct",
                        "tfCascadeMode": "off",
                        "evaluateDoseStability": False,
                        "siteAffinityOverrides": [
                            {"gene": "DUAL_VER_G", "transcriptId": "ENST_DV", "guide": "hsa-miR-synth411-5p.1", "utrStart": 80, "utrEnd": 87, "predictedLnKd": -8.0}
                        ],
                    },
                    root / "s1",
                )
            # Explicit versioned `ENST_DV.1` and `ENST_DV.2` succeeds and preserves distinct affinities!
            p_ver = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": b["jobId"],
                    "mirna": "hsa-miR-synth411-5p.1",
                    "effect": "mimic_35pct",
                    "tfCascadeMode": "off",
                    "evaluateDoseStability": False,
                    "siteAffinityOverrides": [
                        {"gene": "DUAL_VER_G", "transcriptId": "ENST_DV.1", "guide": "hsa-miR-synth411-5p.1", "utrStart": 80, "utrEnd": 87, "predictedLnKd": -3.0},
                        {"gene": "DUAL_VER_G", "transcriptId": "ENST_DV.2", "guide": "hsa-miR-synth411-5p.1", "utrStart": 80, "utrEnd": 87, "predictedLnKd": -8.0},
                    ],
                },
                root / "s1",
            )
            with (root / "s1" / b["jobId"] / Path(p_ver["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                lfc_unmasked = float({r["Gene_Symbol"]: r for r in csv.DictReader(fh)}["DUAL_VER_G"]["log2_fold_change"])

            # 5-tuple `maskedSiteKeys` masks ONLY `ENST_DV.1` while leaving `ENST_DV.2` active!
            p_m1 = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": b["jobId"],
                    "mirna": "hsa-miR-synth411-5p.1",
                    "effect": "mimic_35pct",
                    "tfCascadeMode": "off",
                    "evaluateDoseStability": False,
                    "maskedSiteKeys": [["hsa-miR-synth411-5p.1", "DUAL_VER_G", 80, 87, "ENST_DV.1"]],
                },
                root / "s1",
            )
            p_mboth = analysis_mod.run_option_mirna_perturbation(
                db,
                {
                    "jobId": b["jobId"],
                    "mirna": "hsa-miR-synth411-5p.1",
                    "effect": "mimic_35pct",
                    "tfCascadeMode": "off",
                    "evaluateDoseStability": False,
                    "maskedSiteKeys": [["hsa-miR-synth411-5p.1", "DUAL_VER_G", 80, 87]],
                },
                root / "s1",
            )
            with (root / "s1" / b["jobId"] / Path(p_m1["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                lfc_m1 = float({r["Gene_Symbol"]: r for r in csv.DictReader(fh)}["DUAL_VER_G"]["log2_fold_change"])
            with (root / "s1" / b["jobId"] / Path(p_mboth["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                lfc_mboth = float({r["Gene_Symbol"]: r for r in csv.DictReader(fh)}["DUAL_VER_G"]["log2_fold_change"])
            self.assertLess(lfc_unmasked, lfc_m1 - 0.01)
            self.assertLess(lfc_m1, lfc_mboth - 0.05)

    def test_r22_04_local_lodo_dose_identifiability_heldout_2nm_and_empirical_lower_bound_cap(self) -> None:
        """Item 4: Saturated `[1, 2, 4, 10, 100 nM]` with `heldOut=2 nM` blocks `100 nM` domain & caps lower bound at `maxTestedDoseNm = 100`."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r22_db(root)
            b = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,50\nhsa-let-7a-5p,950\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": 0.25},
                },
                root / "dr",
            )
            probe = analysis_mod.run_option_mimic_dose_response(db, {"jobId": b["jobId"], "mirna": "hsa-miR-125b-5p"}, root / "dr")
            c25 = probe["curve"][2]
            s0 = float(c25["baselineEndogenousLoadedSharePct"])
            s_hi = float(c25["realizedLoadedAgo2SharePct"])
            sat_ho2 = [
                {
                    "doseNm": float(dv),
                    "ago2LoadedSharePct": round(s0 + frac_s * (s_hi - s0), 4),
                    "targetSiteOccupancy": round(0.10 + 0.30 * frac_s, 4),
                    "targetLog2FC": round(-(0.02 + frac_s * float(c25["meanDirectLog2Drop"])), 5),
                    "heldOut": (dv == 2),
                }
                for dv, frac_s in ((1, 0.38), (2, 0.77), (4, 0.92), (10, 0.96), (100, 1.00))
            ]
            dr_ho2 = analysis_mod.run_option_mimic_dose_response(
                db,
                {"jobId": b["jobId"], "mirna": "hsa-miR-125b-5p", "empiricalDoseSeries": sat_ho2},
                root / "dr",
            )
            self.assertTrue(dr_ho2["forwardResponseCalibrated"])
            self.assertFalse(dr_ho2["experimentalConcentrationCalibrated"])
            self.assertIsNone(dr_ho2["recommendedExperimentalConcentrationNm"])
            self.assertTrue(all(r["experimentalConcentrationNm"] is None for r in dr_ho2["curve"]))
            lbs = [float(r["oneSidedConcentrationLowerBoundNm"]) for r in dr_ho2["curve"] if r.get("oneSidedConcentrationLowerBoundNm") is not None]
            self.assertTrue(len(lbs) >= 1)
            self.assertTrue(all(v <= 100.0 + 1e-6 for v in lbs))
            self.assertTrue(
                any(r.get("concentrationCalibrationStatus") == "unreachable_above_max_tested_dose_one_sided_bound" for r in dr_ho2["curve"])
            )

    def test_r22_05_raw_mediation_causal_direction_occupancy_shift_and_specificity_control(self) -> None:
        """Item 5: Wrong-sign loading shift, concordant occupancy gain on derepression, or collapsed unrelated control all fail `experimentalIntracellularMediationProven`."""
        ms = [("hsa-let-7a-5p", "GATA6", 100, 107, "ENST_GATA6_TX1.1", "utr_1based")]
        common_kw = dict(
            intact_mediated_lfc=0.25,
            mediator_ko_lfc=0.005,
            unrelated_ko_lfc=0.24,
            restored_lfc=0.25,
            candidate_mediator_guides=["hsa-let-7a-5p"],
            candidate_mediator_sites=ms,
            intervention_scope="site_only",
            target_gene="GATA6",
            perturbation_payload={"mirna": "hsa-miR-125b-5p"},
        )
        base_ev = {
            "targetGene": "GATA6",
            "perturbedMirna": "hsa-miR-125b-5p",
            "mediatorGuides": ["hsa-let-7a-5p"],
            "mediatorSites": [list(s) for s in ms],
            "assayProvenanceId": "GEO_RAW_22",
        }
        # 5A: Wrong-sign `+0.19` loading shift on `+0.25` derepression MUST fail!
        bad_load = analysis_mod.verify_specific_mediation_pathway(
            **common_kw,  # type: ignore[arg-type]
            experimental_blinded_evidence={
                **base_ev,
                "perBiologicalUnitMeasurements": [
                    {"unitId": f"U{k}", "ago2LoadingShift": 0.19, "siteOccupancyShift": -0.20, "unrelatedControlLog2FC": 0.24, "intactLog2FC": 0.25, "mediatorDeletionLog2FC": 0.01, "restoredLog2FC": 0.24}
                    for k in range(4)
                ],
            },
        )
        self.assertFalse(bad_load["experimentalIntracellularMediationProven"])

        # 5B: Wrong-sign `+0.15` occupancy gain on `+0.25` derepression MUST fail!
        bad_occ = analysis_mod.verify_specific_mediation_pathway(
            **common_kw,  # type: ignore[arg-type]
            experimental_blinded_evidence={
                **base_ev,
                "perBiologicalUnitMeasurements": [
                    {"unitId": f"U{k}", "ago2LoadingShift": -0.19, "siteOccupancyShift": 0.15, "unrelatedControlLog2FC": 0.24, "intactLog2FC": 0.25, "mediatorDeletionLog2FC": 0.01, "restoredLog2FC": 0.24}
                    for k in range(4)
                ],
            },
        )
        self.assertFalse(bad_occ["experimentalIntracellularMediationProven"])

        # 5C: Non-specific off-target control collapse (`unrelatedControlLog2FC = 0.01`) MUST fail!
        bad_ctrl = analysis_mod.verify_specific_mediation_pathway(
            **common_kw,  # type: ignore[arg-type]
            experimental_blinded_evidence={
                **base_ev,
                "perBiologicalUnitMeasurements": [
                    {"unitId": f"U{k}", "ago2LoadingShift": -0.19, "siteOccupancyShift": -0.20, "unrelatedControlLog2FC": 0.01, "intactLog2FC": 0.25, "mediatorDeletionLog2FC": 0.01, "restoredLog2FC": 0.24}
                    for k in range(4)
                ],
            },
        )
        self.assertFalse(bad_ctrl["experimentalIntracellularMediationProven"])

        # 5D: Physically valid opposing loading (`-0.19`), occupancy loss (`-0.21`), & preserved specificity control (`0.24`) PASSES!
        ok_raw = analysis_mod.verify_specific_mediation_pathway(
            **common_kw,  # type: ignore[arg-type]
            experimental_blinded_evidence={
                **base_ev,
                "perBiologicalUnitMeasurements": [
                    {"unitId": "U1", "ago2LoadingShift": -0.18, "siteOccupancyShift": -0.20, "unrelatedControlLog2FC": 0.23, "intactLog2FC": 0.24, "mediatorDeletionLog2FC": 0.01, "restoredLog2FC": 0.23},
                    {"unitId": "U2", "ago2LoadingShift": -0.20, "siteOccupancyShift": -0.22, "unrelatedControlLog2FC": 0.25, "intactLog2FC": 0.26, "mediatorDeletionLog2FC": 0.00, "restoredLog2FC": 0.25},
                    {"unitId": "U3", "ago2LoadingShift": -0.19, "siteOccupancyShift": -0.21, "unrelatedControlLog2FC": 0.24, "intactLog2FC": 0.25, "mediatorDeletionLog2FC": 0.02, "restoredLog2FC": 0.24},
                    {"unitId": "U4", "ago2LoadingShift": -0.21, "siteOccupancyShift": -0.23, "unrelatedControlLog2FC": 0.24, "intactLog2FC": 0.25, "mediatorDeletionLog2FC": 0.01, "restoredLog2FC": 0.25},
                ],
            },
        )
        self.assertTrue(ok_raw["experimentalIntracellularMediationProven"])

    def test_r22_06_crossover_donor_batch_ols_locked_panel_denominator_and_cluster_wild_bootstrap(self) -> None:
        """Item 6: AB/BA crossover with `6/7` rank-deficient targets fails closed (`estimable=False, directTargetCount=7`); complete crossover runs donor-cluster wild bootstrap."""
        try:
            import numpy as _np_opt
        except ImportError:
            _np_opt = None
        from scripts.run_benchmark_evaluation import evaluate_external_mock_validation_manifest

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r22_db(root)
            (root / "srna.csv").write_text("miRNA,reads\nhsa-miR-125b-5p,500\nhsa-let-7a-5p,500\n", encoding="utf-8")
            m_miss = ["gene\tm_d1\tm_d2\tm_d3\tm_d4", "MIR125_T01\t99.9\t99.9\t199.9\t199.9"] + [
                f"MIR125_T{i:02d}\t199.9\t199.9\t\t" for i in range(2, 8)
            ] + [f"BG_G{i:03d}\t99.9\t99.9\t199.9\t199.9" for i in range(1, 15)]
            t_miss = ["gene\tt_d1\tt_d2\tt_d3\tt_d4", "MIR125_T01\t399.9\t399.9\t199.9\t199.9"] + [
                f"MIR125_T{i:02d}\t99.9\t\t\t" for i in range(2, 8)
            ] + [f"BG_G{i:03d}\t199.9\t199.9\t99.9\t99.9" for i in range(1, 15)]
            m_comp = ["gene\tm_d1\tm_d2\tm_d3\tm_d4"] + [
                f"MIR125_T{i:02d}\t99.9\t99.9\t199.9\t199.9" for i in range(1, 8)
            ] + [f"BG_G{i:03d}\t99.9\t99.9\t199.9\t199.9" for i in range(1, 15)]
            t_comp = ["gene\tt_d1\tt_d2\tt_d3\tt_d4"] + [
                f"MIR125_T{i:02d}\t95.0\t105.0\t47.5\t52.4" for i in range(1, 8)
            ] + [f"BG_G{i:03d}\t199.9\t199.9\t99.9\t99.9" for i in range(1, 15)]
            (root / "m_miss.tsv").write_text("\n".join(m_miss) + "\n", encoding="utf-8")
            (root / "t_miss.tsv").write_text("\n".join(t_miss) + "\n", encoding="utf-8")
            (root / "m_comp.tsv").write_text("\n".join(m_comp) + "\n", encoding="utf-8")
            (root / "t_comp.tsv").write_text("\n".join(t_comp) + "\n", encoding="utf-8")
            man = root / "man_xo.json"
            man.write_text(
                json.dumps(
                    {
                        "cohorts": [
                            {
                                "cohortId": "XO_MISS",
                                "cellLine": "Primary",
                                "perturbedMirna": "hsa-miR-125b-5p",
                                "perturbationTimeframe": "acute",
                                "baselineSmallRnaCsv": "srna.csv",
                                "mockControlTsv": "m_miss.tsv",
                                "treatedTsv": "t_miss.tsv",
                                "mockDonors": ["D1", "D2", "D3", "D4"],
                                "treatedDonors": ["D1", "D2", "D3", "D4"],
                                "mockBatches": ["B1", "B1", "B2", "B2"],
                                "treatedBatches": ["B2", "B2", "B1", "B1"],
                            },
                            {
                                "cohortId": "XO_COMP",
                                "cellLine": "Primary",
                                "perturbedMirna": "hsa-miR-125b-5p",
                                "perturbationTimeframe": "acute",
                                "baselineSmallRnaCsv": "srna.csv",
                                "mockControlTsv": "m_comp.tsv",
                                "treatedTsv": "t_comp.tsv",
                                "mockDonors": ["D1", "D2", "D3", "D4"],
                                "treatedDonors": ["D1", "D2", "D3", "D4"],
                                "mockBatches": ["B1", "B1", "B2", "B2"],
                                "treatedBatches": ["B2", "B2", "B1", "B1"],
                            },
                        ]
                    }
                ),
                encoding="utf-8",
            )
            for use_np in ((True, False) if _np_opt is not None else (False,)):
                with mock.patch("scripts.run_benchmark_evaluation.np", _np_opt if use_np else None):
                    conn = sqlite3.connect(db)
                    try:
                        ext = evaluate_external_mock_validation_manifest(
                            man, conn, db, root / f"runs_{use_np}", analysis_mod.compute_reference_db_content_hash(db)
                        )
                    finally:
                        conn.close()
                    es_m, es_c = [c["effectSizeSummaryWith95Ci"] for c in ext["cohortResults"]]
                    self.assertFalse(es_m["estimable"])
                    self.assertEqual(es_m["directTargetCount"], 7)
                    self.assertIsNone(es_m["meanDirectMinusBackgroundLog2FC"])
                    self.assertTrue(es_c["estimable"])
                    self.assertTrue(es_c["ciEstimable"])
                    self.assertEqual(es_c["bootstrapResamplingUnit"], "joint_donor_cluster_hc2_wild_bootstrap")
                    self.assertAlmostEqual(float(es_c["meanDirectMinusBackgroundLog2FC"]), -1.0, places=2)
                    self.assertLessEqual(float(es_c["ci95"][0]), float(es_c["meanDirectMinusBackgroundLog2FC"]))
                    self.assertGreaterEqual(float(es_c["ci95"][1]), float(es_c["meanDirectMinusBackgroundLog2FC"]))

    def test_r22_07_round21_and_round22_audit_runners_and_counterexample_artifact(self) -> None:
        """Item 7: `run_section17_v1_18_0_round21_audits`, `run_section18_v1_19_0_round22_audits`, and `counterexample_verification_v1_19_0.json` pass."""
        try:
            import numpy as _np_opt
        except ImportError:
            _np_opt = None
        from scripts.run_benchmark_evaluation import (
            run_section17_v1_18_0_round21_audits,
            run_section18_v1_19_0_round22_audits,
        )

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = self._build_r22_db(root)
            for use_np in ((True, False) if _np_opt is not None else (False,)):
                with mock.patch("scripts.run_benchmark_evaluation.np", _np_opt if use_np else None):
                    with mock.patch.object(analysis_mod, "HAS_NUMPY", bool(use_np and _np_opt is not None)):
                        conn = sqlite3.connect(db)
                        try:
                            dbh = analysis_mod.compute_reference_db_content_hash(db)
                            r21 = run_section17_v1_18_0_round21_audits(conn, db, root / f"a21_{use_np}", dbh)
                            r22 = run_section18_v1_19_0_round22_audits(conn, db, root / f"a22_{use_np}", dbh)
                        finally:
                            conn.close()
                        self.assertTrue(r21["allRound21AuditsPassed"])
                        self.assertTrue(r22["allRound22AuditsPassed"])

        art_path = Path(__file__).resolve().parents[1] / "data" / "validation" / "counterexample_verification_v1_19_0.json"
        if art_path.exists():
            art_doc = json.loads(art_path.read_text(encoding="utf-8"))
            self.assertEqual(art_doc["modelVersion"], "1.19.0")
            self.assertEqual(art_doc["analysisStateSchemaVersion"], 20)
            self.assertTrue(art_doc["allCounterexamplesPassedWithNumpy"])
            self.assertTrue(art_doc["allCounterexamplesPassedWithoutNumpy"])
            for ce_rec in art_doc["counterexamples"]:
                self.assertIn("input", ce_rec)
                self.assertIn("expected", ce_rec)
                self.assertIn("observed", ce_rec)
                self.assertTrue(ce_rec["passed"])


class Round23V1200ScientificRegressionTests(unittest.TestCase):
    """
    Round-23 (v1.20.0, schema 21) end-to-end scientific regression suite verifying all 9
    peer-review upgrades across NumPy and genuine pure-Python (`HAS_NUMPY=False`, `np=None`) backends,
    including HTTP `POST /api/options/mediation-verification` and `counterexample_verification_v1_20_0.json`.
    """

    def test_r23_01_paralog_isolated_3prime_compensatory_fallback_kd_and_5nt_linear(self) -> None:
        try:
            import numpy as _np_opt
        except ImportError:
            _np_opt = None
        from scripts.run_benchmark_evaluation import run_section19_v1_20_0_round23_audits

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = root / "boot23.sqlite"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                conn.commit()
                dbh = analysis_mod.compute_reference_db_content_hash(db)
                for use_np in ((True, False) if _np_opt is not None else (False,)):
                    with mock.patch("scripts.run_benchmark_evaluation.np", _np_opt if use_np else None):
                        with mock.patch.object(analysis_mod, "HAS_NUMPY", bool(use_np and _np_opt is not None)):
                            r23 = run_section19_v1_20_0_round23_audits(conn, db, root / f"r23_{use_np}", dbh)
                            self.assertTrue(r23["allRound23AuditsPassed"], msg=json.dumps(r23, indent=2))
            finally:
                conn.close()

    def test_r23_02_http_mediation_verification_endpoint_and_counterexample_v1_20_artifact(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = root / "http_med.sqlite"
            res_dir = root / "results"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                add_mirna(conn, "hsa-miR-125b-5p", "UCCCUGAGACCCUAACUUGUGA", ["miR-125b-5p"])
                add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
                add_family(conn, "hsa-miR-125b-5p", "miR-125-5p")
                add_family(conn, "hsa-let-7a-5p", "let-7-5p/98-5p")
                add_prediction(conn, "miR-125-5p", "COMP_SINK", -0.65, 99, 1, "ENST_CS.1", "8mer", "60-67", 1.0)
                add_binding_site(conn, "miR-125-5p", "COMP_SINK", "ENST_CS.1", 60, 67, "8mer", -0.65, -0.65, 1.0, -6.5)
                add_prediction(conn, "let-7-5p/98-5p", "HMGA2", -0.60, 99, 1, "ENST_HM.1", "8mer", "120-127", 1.0)
                add_binding_site(conn, "let-7-5p/98-5p", "HMGA2", "ENST_HM.1", 120, 127, "8mer", -0.60, -0.60, 1.0, -6.2)
                add_expression_profile(
                    conn,
                    "liver",
                    "normal",
                    "Mediation test",
                    {"COMP_SINK": 200.0, "HMGA2": 100.0, "GAPDH": 1000.0},
                )
                conn.commit()
            finally:
                conn.close()

            server_dir = str(Path(__file__).resolve().parents[1] / "server")
            if server_dir not in os.sys.path:
                os.sys.path.insert(0, server_dir)
            from server import app as app_mod

            class _InMemorySocket:
                def __init__(self, req_bytes: bytes) -> None:
                    self._r = io.BytesIO(req_bytes)
                    self._w = io.BytesIO()

                def makefile(self, mode: str, *_args: object, **_kwargs: object) -> io.BytesIO:
                    return self._r if "r" in mode else self._w

                def sendall(self, data: bytes) -> None:
                    self._w.write(data)

                def close(self) -> None:
                    pass

                def response_bytes(self) -> bytes:
                    return self._w.getvalue()

            def _invoke_post_json(path_str: str, body_obj: dict) -> tuple[int, dict]:
                body_b = json.dumps(body_obj).encode("utf-8")
                raw_req = (
                    f"POST {path_str} HTTP/1.1\r\n"
                    f"Host: 127.0.0.1\r\n"
                    f"Content-Type: application/json\r\n"
                    f"Content-Length: {len(body_b)}\r\n"
                    f"Connection: close\r\n\r\n"
                ).encode("ascii") + body_b
                sock = _InMemorySocket(raw_req)
                app_mod.MiRAGEHandler(sock, ("127.0.0.1", 54321), None)
                raw_resp = sock.response_bytes()
                hdr_b, json_b = raw_resp.split(b"\r\n\r\n", 1)
                status_line = hdr_b.splitlines()[0].decode("ascii")
                status_code = int(status_line.split()[1])
                return status_code, json.loads(json_b.decode("utf-8"))

            with mock.patch.dict(os.environ, {"MIRAGE_DB": str(db), "MIRAGE_RESULTS": str(res_dir), "MIRAGE_QUIET": "1"}):
                st_a, out_a = _invoke_post_json(
                    "/api/analyze",
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-125b-5p,100\nhsa-let-7a-5p,900\n",
                        "options": {"presetProfile": "paper_benchmark_v1_20"},
                    },
                )
                self.assertEqual(st_a, 200)
                self.assertEqual(out_a["modelVersion"], "1.22.5")
                self.assertEqual(out_a["analysisStateSchemaVersion"], 24)

                st_m, out_m = _invoke_post_json(
                    "/api/options/mediation-verification",
                    {
                        "jobId": out_a["jobId"],
                        "mirna": "hsa-miR-125b-5p",
                        "effect": "mimic_35pct",
                        "targetGene": "HMGA2",
                        "candidateMediator": "hsa-let-7a-5p:HMGA2:120-127:ENST_HM.1",
                        "experimentalBlindedEvidence": {
                            "perturbedMirna": "hsa-miR-125b-5p",
                            "targetGene": "HMGA2",
                            "mediatorGuides": ["hsa-let-7a-5p"],
                            "mediatorSites": [["hsa-let-7a-5p", "HMGA2", 120, 127, "ENST_HM.1"]],
                            "assayProvenanceId": "CRISPR_HTTP_MED_23",
                            "perBiologicalUnitMeasurements": [
                                {"biologicalUnitId": "WT1", "condition": "intact", "ago2LoadingShift": -0.15, "siteOccupancyShift": -0.12, "mrnaLog2FC": 0.18},
                                {"biologicalUnitId": "WT2", "condition": "intact", "ago2LoadingShift": -0.16, "siteOccupancyShift": -0.13, "mrnaLog2FC": 0.20},
                                {"biologicalUnitId": "WT3", "condition": "intact", "ago2LoadingShift": -0.14, "siteOccupancyShift": -0.11, "mrnaLog2FC": 0.19},
                                {"biologicalUnitId": "KO1", "condition": "mediator_deleted", "mrnaLog2FC": 0.01},
                                {"biologicalUnitId": "KO2", "condition": "mediator_deleted", "mrnaLog2FC": -0.01},
                                {"biologicalUnitId": "KO3", "condition": "mediator_deleted", "mrnaLog2FC": 0.00},
                                {"biologicalUnitId": "UR1", "condition": "unrelated_control", "mrnaLog2FC": 0.18},
                                {"biologicalUnitId": "UR2", "condition": "unrelated_control", "mrnaLog2FC": 0.19},
                                {"biologicalUnitId": "UR3", "condition": "unrelated_control", "mrnaLog2FC": 0.20},
                                {"biologicalUnitId": "RS1", "condition": "restored", "mrnaLog2FC": 0.18},
                                {"biologicalUnitId": "RS2", "condition": "restored", "mrnaLog2FC": 0.20},
                                {"biologicalUnitId": "RS3", "condition": "restored", "mrnaLog2FC": 0.19},
                            ],
                        },
                    },
                )
                self.assertEqual(st_m, 200)
                self.assertEqual(out_m["option"], "mediation_verification")
                self.assertEqual(out_m["validationMaturityTier"], "mediation_audit")
                self.assertTrue(out_m["specificIntracellularMediationProven"])
                self.assertTrue(out_m["completeIntracellularMediationProven"])
                self.assertIsNotNone(out_m["provenanceFile"])

        art20_path = Path(__file__).resolve().parents[1] / "data" / "validation" / "counterexample_verification_v1_20_0.json"
        if art20_path.exists():
            art20_doc = json.loads(art20_path.read_text(encoding="utf-8"))
            self.assertEqual(art20_doc["modelVersion"], "1.20.0")
            self.assertEqual(art20_doc["analysisStateSchemaVersion"], 21)
            self.assertEqual(art20_doc["counterexampleCount"], 20)
            self.assertTrue(art20_doc["allCounterexamplesPassedWithNumpy"])
            self.assertTrue(art20_doc["allCounterexamplesPassedWithoutNumpy"])
            for ce_rec in art20_doc["counterexamples"]:
                self.assertTrue(ce_rec["passed"], msg=ce_rec["id"])


class TestRound24Loop1CorePhysicsAndStats(unittest.TestCase):
    """Round 24 Loop 1 regression suite covering R24-01..R24-15 core biophysical, DB, and statistical upgrades."""

    def test_r24_l1_01_production_db_seed_purification_and_weighted_air(self) -> None:
        real_db = Path(__file__).resolve().parents[1] / "data" / "reference.sqlite"
        if not real_db.is_file():
            real_db = Path(__file__).resolve().parents[2] / "data" / "reference.sqlite"
        if not real_db.is_file():
            self.skipTest("Production reference.sqlite not present")
        conn = sqlite3.connect(real_db)
        try:
            bad_p = conn.execute(
                "SELECT COUNT(*) FROM target_prediction WHERE targetscan_family LIKE '%-2' OR targetscan_family LIKE '%-3'"
            ).fetchone()[0]
            bad_s = conn.execute(
                "SELECT COUNT(*) FROM target_binding_site WHERE targetscan_family LIKE '%-2' OR targetscan_family LIKE '%-3'"
            ).fetchone()[0]
            wt1_air = conn.execute(
                "SELECT mean_isoform_ratio FROM target_prediction WHERE targetscan_family='miR-132-3p/212-3p' AND gene_symbol='WT1'"
            ).fetchone()
            self.assertEqual(bad_p, 0)
            self.assertEqual(bad_s, 0)
            self.assertIsNotNone(wt1_air)
            self.assertGreaterEqual(float(wt1_air[0]), 0.88)
        finally:
            conn.close()

    def test_r24_l1_02_discrete_matching_site_and_guide_masks(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            db = Path(td) / "demo.sqlite"
            conn = sqlite3.connect(db)
            conn.row_factory = sqlite3.Row
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
                add_family(conn, "hsa-let-7a-5p", "let-7-5p/98-5p")
                add_prediction(conn, "let-7-5p/98-5p", "HMGA2", -0.60, 99, 1, "ENST_HM.1", "8mer", "120-127", 1.0)
                add_binding_site(conn, "let-7-5p/98-5p", "HMGA2", "ENST_HM.1", 120, 127, "8mer", -0.60, -0.60, 1.0, -6.2)
                conn.commit()
                prof = analysis_mod.get_profile(conn, "liver", "normal")
                sim_g = analysis_mod.simulate_expression_profile(
                    conn,
                    profile_id=int(prof["profile_id"]),
                    input_type="ngs",
                    mirna_weights={"hsa-let-7a-5p": 1000.0},
                    matching_mode="greedy",
                    max_mirna_molecules=500,
                    max_mrna_molecules=5000,
                    active_mirna_fraction=0.5,
                    baseline_tpm={"HMGA2": 1000.0, "GAPDH": 999000.0},
                    masked_target_mirnas={"hsa-let-7a-5p"},
                )
                sim_d = analysis_mod.simulate_expression_profile(
                    conn,
                    profile_id=int(prof["profile_id"]),
                    input_type="ngs",
                    mirna_weights={"hsa-let-7a-5p": 1000.0},
                    matching_mode="stable_da",
                    max_mirna_molecules=500,
                    max_mrna_molecules=5000,
                    active_mirna_fraction=0.5,
                    baseline_tpm={"HMGA2": 1000.0, "GAPDH": 999000.0},
                    masked_site_keys={("hsa-let-7a-5p", "HMGA2", 120, 127, "ENST_HM.1")},
                )
                self.assertEqual(int(sim_g["matched_counts_by_gene"].get("HMGA2", 0)), 0)
                self.assertEqual(int(sim_d["matched_counts_by_gene"].get("HMGA2", 0)), 0)
            finally:
                conn.close()

    def test_r24_l1_03_custom_3utr_fasta_auto_scan_across_perturbation_and_dose(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            rdir = Path(td)
            db = rdir / "demo.sqlite"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                add_mirna(conn, "hsa-miR-21-5p", "UAGCUUAUCAGACUGAUGUUGA", ["miR-21-5p"])
                add_mirna(conn, "hsa-miR-122-5p", "UGGAGUGUGACAAUGGUGUUUG", ["miR-122-5p"])
                conn.commit()
            finally:
                conn.close()
            utr_fa = ">PTEN|ENST_PTEN_NOVEL.1|share=1.0\n" + ("C" * 80) + "ATAAGCTA" + ("C" * 80) + "\n"
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-21-5p,10\nhsa-miR-122-5p,990\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nPTEN,500\nGAPDH,999500\n",
                    "utrSequencesText": utr_fa,
                    "options": {"matchingMode": "continuous_langmuir"},
                },
                rdir,
            )
            pert = analysis_mod.run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-21-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
                rdir,
            )
            dr = analysis_mod.run_option_mimic_dose_response(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-21-5p", "tfCascadeMode": "off"},
                rdir,
            )
            with (rdir / base["jobId"] / Path(pert["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                pten_lfc = float({r["Gene_Symbol"]: r for r in csv.DictReader(fh)}["PTEN"]["log2_fold_change"])
            self.assertLess(pten_lfc, -0.05)
            self.assertGreater(float(dr["doseCurve"][-1]["directTargetMeanFoldDrop"]), 1.02)

    def test_r24_l1_04_ago2_ip_ko_loading_drop_and_unindexed_background_sink(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            rdir = Path(td)
            db = rdir / "demo.sqlite"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                add_mirna(conn, "hsa-miR-122-5p", "UGGAGUGUGACAAUGGUGUUUG", ["miR-122-5p"])
                add_family(conn, "hsa-miR-122-5p", "miR-122-5p")
                add_prediction(conn, "miR-122-5p", "GENE1", -0.50, 95, 1, "ENST_G1.1", "8mer", "50-57", 1.0)
                add_binding_site(conn, "miR-122-5p", "GENE1", "ENST_G1.1", 50, 57, "8mer", -0.50, -0.50, 1.0, -5.8)
                add_mirna(conn, "hsa-miR-unidx-5p", "CCCCCCCCCCCCCCCCCCCCCC", ["miR-unidx-5p"])
                conn.commit()
            finally:
                conn.close()
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ago2_ip",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-122-5p,8000\nhsa-miR-unidx-5p,2000\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nGENE1,500\nGAPDH,999500\n",
                    "options": {"matchingMode": "continuous_langmuir", "maxMirnaMolecules": 2400, "maxMrnaMolecules": 50000},
                },
                rdir,
            )
            md_a = (base.get("summary") or {}).get("matchingDiagnostics") or {}
            self.assertGreater(float(md_a.get("backgroundSinkBoundAgo2PerMrna", 0.0)), 1e-6)
            pert = analysis_mod.run_option_mirna_perturbation(
                db,
                {"jobId": base["jobId"], "mirna": "hsa-miR-122-5p", "effect": "down_ko", "tfCascadeMode": "off", "evaluateDoseStability": False},
                rdir,
            )
            md_b = pert.get("matchingDiagnosticsDataB") or {}
            self.assertLess(float(md_b.get("loadedAgo2PerMrna", 0.048)), 0.044)

    def test_r24_l1_05_reverse_mirage_asymmetric_shadow_unpenalized_intercept_and_dual_cotransfection(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            rdir = Path(td)
            db = rdir / "demo.sqlite"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                for m_id, seq, fam in [
                    ("hsa-miR-hub-5p", "UAGCAGCACGUAAAUAUUGGCG", "miR-hub-fam"),
                    ("hsa-miR-sub-5p", "UAGCAGCGGGAACAGUUCUGCA", "miR-sub-fam"),
                    ("hsa-miR-ghost-5p", "UGAGGUAGUAGGUUGUAUAGUU", "miR-ghost-fam"),
                ]:
                    add_mirna(conn, m_id, seq, [m_id])
                    add_family(conn, m_id, fam)
                universe = [f"G24_{i:04d}" for i in range(500)]
                hub_t = set(universe[0:150])
                sub_t = set(universe[0:20]) | set(universe[150:158])
                ghost_t = set(universe[160:280])
                for g in hub_t:
                    add_prediction(conn, "miR-hub-fam", g, -0.40, 95, 1, f"ENST_{g}.1", "8mer", "50-57", 1.0)
                for g in sub_t:
                    add_prediction(conn, "miR-sub-fam", g, -0.35, 90, 1, f"ENST_{g}.1", "8mer", "50-57", 1.0)
                for g in ghost_t:
                    add_prediction(conn, "miR-ghost-fam", g, -0.38, 92, 1, f"ENST_{g}.1", "8mer", "80-87", 1.0)
                conn.commit()
            finally:
                conn.close()
            base = analysis_mod.run_analysis(
                db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-hub-5p,400\nhsa-miR-sub-5p,50\nhsa-miR-ghost-5p,550\n",
                    "baselineRnaText": "Gene_Symbol,TPM\n" + "\n".join(f"{g},200.0" for g in universe) + "\n",
                },
                rdir,
            )
            eff_lines = ["Gene_Symbol,log2FC,SE"]
            for i_g, g in enumerate(universe):
                jit = ((i_g % 5) - 2) * 0.006
                eff_lines.append(f"{g},{(-0.42 + jit) if g in hub_t else jit:.5f},0.05")
            rev = analysis_mod.run_option_reverse_mirage(
                db,
                {"jobId": base["jobId"], "effectTableText": "\n".join(eff_lines) + "\n", "perturbationScope": "acute_single_perturbation"},
                rdir,
            )
            by_f = {r["seed_family"]: r for r in rev["topDrivers"]}
            self.assertTrue(bool(by_f["miR-hub-fam"]["is_significant"]))
            self.assertTrue(bool(by_f["miR-sub-fam"]["is_collinearity_shadow"]))
            self.assertFalse(bool(by_f["miR-sub-fam"]["is_significant"]))
            self.assertFalse(bool(by_f["miR-ghost-fam"]["is_significant"]))
            self.assertLess(abs(float(by_f["miR-ghost-fam"]["joint_deconv_z_score"])), 2.0)


class TestRound24Loop2MediationDoseGuiBenchmark(unittest.TestCase):
    """Round 24 Loop 2 (provisional MiRAGE v1.22.0 -> v1.22.1, schema 23) regression suite covering virtual 5' isomiRs, FWL deconvolution, mediation, dose calibration, GUI & benchmark parity."""

    def test_r24_l2_01_v1_22_1_schema_and_virtual_5p_isomir_5nt_linear_bias(self) -> None:
        self.assertEqual(analysis_mod.MODEL_VERSION, "1.22.5")
        self.assertEqual(analysis_mod.CODE_PROVENANCE_VERSION, "MiRAGE-1.22.5")
        self.assertEqual(analysis_mod.ANALYSIS_STATE_SCHEMA_VERSION, 24)
        real_db = Path(__file__).resolve().parents[1] / "data" / "reference.sqlite"
        if not real_db.is_file():
            real_db = Path(__file__).resolve().parents[2] / "data" / "reference.sqlite"
        if not real_db.is_file():
            self.skipTest("Production reference.sqlite not present")
        with tempfile.TemporaryDirectory() as td:
            rdir = Path(td)
            b_ip = analysis_mod.run_analysis(
                real_db,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ago2_ip",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-21-5p,800\nhsa-miR-122-5p,200\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nPDCD4,500\nALDOA,500\nGAPDH,999000\n",
                    "options": {"presetProfile": "paper_benchmark_v1_22_1", "ago2LoadingMode": "5nt_linear", "activeMirnaFraction": 0.8},
                },
                rdir / "ip",
            )
            iso_u = analysis_mod.run_option_isomir(
                real_db,
                {
                    "jobId": b_ip["jobId"],
                    "originalMirna": "hsa-miR-21-5p",
                    "isomirA": "hsa-miR-21-5p-iso5p-1",
                    "percentA": 50,
                    "originalSequence": "UAGCUUAUCAGACUGAUGUUGA",
                    "isomirASequence": "UUAGCUUAUCAGACUGAUGUUG",
                    "ago2LoadingMode": "5nt_linear",
                },
                rdir / "ip",
            )
            iso_g = analysis_mod.run_option_isomir(
                real_db,
                {
                    "jobId": b_ip["jobId"],
                    "originalMirna": "hsa-miR-21-5p",
                    "isomirA": "hsa-miR-21-5p-iso5p-1",
                    "percentA": 50,
                    "originalSequence": "UAGCUUAUCAGACUGAUGUUGA",
                    "isomirASequence": "GUAGCUUAUCAGACUGAUGUUG",
                    "ago2LoadingMode": "5nt_linear",
                },
                rdir / "ip",
            )
            self.assertNotEqual(json.dumps(iso_u["panelGeneComparison"]), json.dumps(iso_g["panelGeneComparison"]))
            self.assertIn("coexist", iso_u["scenarioDiagnostics"])

    def test_r24_l2_02_mediation_tf_cascade_selective_mask_and_three_arm_unpaired_clones(self) -> None:
        v3_low_df = analysis_mod.verify_specific_mediation_pathway(
            target_gene="HMGA2",
            perturbed_mirna="hsa-miR-125b-5p",
            candidate_mediator="hsa-let-7a-5p:HMGA2:120-127:ENST_HM.1",
            pathway_type="endogenous_mirna_derepression",
            unmasked_effect_log2fc=0.20,
            mediator_masked_effect_log2fc=0.0,
            unrelated_masked_effect_log2fc=0.19,
            experimental_evidence={
                "perturbedMirna": "hsa-miR-125b-5p",
                "targetGene": "HMGA2",
                "mediatorGuides": ["hsa-let-7a-5p"],
                "mediatorSites": [["hsa-let-7a-5p", "HMGA2", 120, 127, "ENST_HM.1"]],
                "assayProvenanceId": "ASSAY_3ARM_N2",
                "perBiologicalUnitMeasurements": [
                    {"biologicalUnitId": "I1", "condition": "intact", "ago2LoadingShift": -0.15, "siteOccupancyShift": -0.12, "mrnaLog2FC": 0.15},
                    {"biologicalUnitId": "I2", "condition": "intact", "ago2LoadingShift": -0.16, "siteOccupancyShift": -0.13, "mrnaLog2FC": 0.25},
                    {"biologicalUnitId": "D1", "condition": "mediator_deleted", "mrnaLog2FC": 0.00},
                    {"biologicalUnitId": "D2", "condition": "mediator_deleted", "mrnaLog2FC": 0.01},
                    {"biologicalUnitId": "D3", "condition": "mediator_deleted", "mrnaLog2FC": -0.01},
                    {"biologicalUnitId": "U1", "condition": "unrelated_control", "mrnaLog2FC": 0.19},
                    {"biologicalUnitId": "U2", "condition": "unrelated_control", "mrnaLog2FC": 0.20},
                    {"biologicalUnitId": "U3", "condition": "unrelated_control", "mrnaLog2FC": 0.21},
                ],
            },
        )
        self.assertIsNone(v3_low_df["declaredExperimentAudit"]["restoredEffectLog2FC"])
        self.assertFalse(v3_low_df["experimentalConcordance"]["quantitativeDeletionAndRestorationPassed"])
        self.assertFalse(v3_low_df["specificIntracellularMediationProven"])

        real_db = Path(__file__).resolve().parents[1] / "data" / "reference.sqlite"
        if real_db.exists():
            with tempfile.TemporaryDirectory() as td:
                rdir = Path(td)
                b_tf = analysis_mod.run_analysis(
                    real_db,
                    {
                        "tissue": "liver",
                        "condition": "normal",
                        "inputType": "ngs",
                        "dataUseAcknowledged": True,
                        "pastedText": "miRNA,expression\nhsa-miR-212-3p,100\nhsa-miR-122-5p,900\n",
                        "baselineRnaText": "Gene_Symbol,TPM\nWT1,200\nMAMSTR,200\nGAPDH,999600\n",
                        "options": {"matchingMode": "continuous_langmuir", "ago2LoadingMode": "5nt_linear"},
                    },
                    rdir,
                )
                m_tf = analysis_mod.run_option_mediation_verification(
                    real_db,
                    {
                        "jobId": b_tf["jobId"],
                        "mirna": "hsa-miR-212-3p",
                        "effect": "mimic_35pct",
                        "targetGene": "MAMSTR",
                        "candidateMediator": "WT1",
                        "pathwayType": "tf_cascade",
                        "ago2LoadingMode": "5nt_linear",
                    },
                    rdir,
                )
                self.assertTrue(m_tf["modelMediation"]["passed"] or m_tf["modelMediation"]["partialMediationInModel"])

    def test_r24_l2_03_dose_calibration_prefix_refit_capped_lower_bound_and_alternating_donor_wls(self) -> None:
        series19 = []
        for d_nm, sh_true in ((1.0, 9.17), (2.0, 15.71), (5.0, 27.50), (10.0, 36.67), (100.0, 85.0)):
            for rep_i, off in enumerate((-0.4, 0.4)):
                sh_v = sh_true + off if d_nm < 100.0 else (85.0 + (-12.0 if rep_i == 0 else 12.0))
                series19.append(
                    {
                        "doseNm": d_nm,
                        "biologicalReplicateId": f"R_{d_nm}_{rep_i}",
                        "ago2LoadedSharePct": sh_v,
                        "targetSiteOccupancy": min(0.95, sh_v / 100.0 * 0.9),
                        "directTargetMedianLog2FC": -0.012 * sh_v,
                    }
                )
        mcurve = [{"realizedLoadedAgo2SharePct": s, "directTargetMeanLog2Drop": 0.012 * s} for s in (5.0, 15.0, 25.0, 35.0, 50.0, 85.0)]
        cal19 = analysis_mod.evaluate_multistage_dose_calibration_series(series19, mcurve, baseline_endogenous_share_pct=0.0)
        self.assertTrue(cal19["experimentalConcentrationCalibrated"])
        self.assertTrue(cal19["heldOutValidation"]["inversePassed"])
        self.assertLess(float(cal19["fittedParameters"]["maxLoadedSharePct"]), 65.0)

        unbal = []
        for cid, off, d_list in (("D1", -7.0, (1.0, 2.0, 5.0)), ("D2", 0.0, (1.0, 2.0, 5.0, 10.0, 20.0)), ("D3", 7.0, (5.0, 10.0, 20.0))):
            for d_nm in d_list:
                sh_v = 60.0 * d_nm / (5.0 + d_nm) + off
                unbal.append(
                    {
                        "doseNm": d_nm,
                        "pairedSampleId": cid,
                        "ago2LoadedSharePct": sh_v,
                        "targetSiteOccupancy": sh_v / 100.0 * 0.8,
                        "directTargetMedianLog2FC": -0.012 * sh_v,
                    }
                )
        cal_unbal = analysis_mod.evaluate_multistage_dose_calibration_series(unbal, mcurve, baseline_endogenous_share_pct=0.0)
        self.assertLessEqual(abs(float(cal_unbal["fittedParameters"]["ec50Nm"]) - 5.0), 0.75)

    def test_r24_l2_04_web_gui_placeholders_roundtrip_and_csp_clean(self) -> None:
        import html as _html
        import re as _re

        repo_root = Path(__file__).resolve().parents[1]
        idx_html = (repo_root / "public" / "index.html").read_text(encoding="utf-8")
        app_js = (repo_root / "public" / "app.js").read_text(encoding="utf-8")
        self.assertNotIn("style=", idx_html)
        self.assertNotIn(".style.", app_js)
        self.assertNotIn("CAMERA正規近似", idx_html)
        self.assertIn("conditional_q_value", app_js)
        self.assertIn("collinearity_shadow_of", app_js)
        self.assertIn("joint_deconv_z_score", app_js)
        m_dose = _re.search(r'id="empiricalDoseSeriesText"[^>]*placeholder="([^"]+)"', idx_html, _re.S)
        m_med = _re.search(r'id="mediationEvidenceJson"[^>]*placeholder="([^"]+)"', idx_html, _re.S)
        self.assertIsNotNone(m_dose)
        self.assertIsNotNone(m_med)
        dose_obj = json.loads(_html.unescape(m_dose.group(1)))
        med_obj = json.loads(_html.unescape(m_med.group(1)))
        cal_ph = analysis_mod.evaluate_multistage_dose_calibration_series(
            dose_obj,
            [{"realizedLoadedAgo2SharePct": 8.5, "directTargetMeanLog2Drop": 0.22}, {"realizedLoadedAgo2SharePct": 36.5, "directTargetMeanLog2Drop": 0.68}],
            baseline_endogenous_share_pct=0.0,
        )
        for st_k in ("stage1_dose_to_loaded_share", "stage2_loaded_share_to_site_occupancy", "stage3_occupancy_to_rna_response"):
            self.assertNotEqual(cal_ph["stages"][st_k]["status"], "not_evaluated")
        med_ph = analysis_mod.verify_specific_mediation_pathway(
            target_gene=str(med_obj["targetGene"]),
            perturbed_mirna=str(med_obj["perturbedMirna"]),
            candidate_mediator="hsa-let-7a-5p",
            unmasked_effect_log2fc=0.42,
            mediator_masked_effect_log2fc=0.04,
            unrelated_masked_effect_log2fc=0.40,
            experimental_evidence=med_obj,
        )
        self.assertTrue(med_ph["declaredExperimentAudit"]["quantitativeMeasurementsProvided"])

    def test_r24_l2_05_benchmark_hek_mock_retention_and_mirbooking_kd_alignment(self) -> None:
        from scripts import run_benchmark_evaluation as bench_mod

        with tempfile.TemporaryDirectory() as td:
            rdir = Path(td)
            mat_p = rdir / "hek_rep.tsv"
            mat_p.write_text(
                "transcript_id\tmock_b1_r1\tmock_b1_r2\tmock_b2_r1\thsa-miR-124-3p_b1_r1\thsa-miR-124-3p_b1_r2\n"
                "ENST00000371953.8\t100\t110\t95\t60\t55\n"
                "ENST00000280154.7\t200\t190\t210\t195\t205\n"
                "ENST00000229239.9\t999700\t999700\t999695\t999745\t999740\n",
                encoding="utf-8",
            )
            spec = {
                "valueScale": "tpm",
                "identifierType": "ensembl_transcript",
                "libraries": {
                    "mock_b1_r1": {"condition": "mock", "batch": "B1", "biologicalReplicate": "D1"},
                    "mock_b1_r2": {"condition": "mock", "batch": "B1", "biologicalReplicate": "D2"},
                    "mock_b2_r1": {"condition": "mock", "batch": "B2", "biologicalReplicate": "D3"},
                    "hsa-miR-124-3p_b1_r1": {"condition": "hsa-miR-124-3p", "batch": "B1", "biologicalReplicate": "D1"},
                    "hsa-miR-124-3p_b1_r2": {"condition": "hsa-miR-124-3p", "batch": "B1", "biologicalReplicate": "D2"},
                },
            }
            loaded = bench_mod.load_replicate_library_matrix_override(
                mat_p,
                ["hsa-miR-124-3p"],
                id_to_gene={"ENST00000371953.8": "PTEN", "ENST00000280154.7": "PDCD4", "ENST00000229239.9": "GAPDH"},
                scale_spec=spec,
            )
            self.assertIn("mock", loaded["replicates_by_condition"])
            var_out = bench_mod.compute_frozen_panel_between_sample_variance(
                [
                    {
                        "tripletIndex": 1,
                        "cohort": "HEK293FT_EvalSet_12_LOO",
                        "perturbedMirna": "hsa-miR-124-3p",
                        "arm1_mirageHigh_calibratedLinearLow": {"gene": "PTEN", "miragePredLog2FC": 0.25},
                        "arm2_calibratedLinearHigh_mirageLow": {"gene": "PDCD4", "miragePredLog2FC": 0.05},
                        "arm3_concordantMatchedControl": {"gene": "GAPDH", "miragePredLog2FC": 0.0},
                    }
                ],
                {"HEK293FT_EvalSet_12_LOO": loaded},
                mock_columns_by_cohort={"HEK293FT_EvalSet_12_LOO": {"mock"}},
            )
            self.assertEqual(var_out["powerDesignStatus"], "confirmed_mock_biological_replicate_variance")


class TestRound25PeerReviewFixesV1_22_1(unittest.TestCase):
    """Round 25 (MiRAGE v1.22.1, schema 23) regression suite covering all 6 peer-review findings across NumPy & pure-Python backends."""

    def test_r25_01_partial_site_mask_matches_fasta_motif_deletion_across_solvers(self) -> None:
        from scripts.generate_counterexample_verification import _run_round25_v1_22_1_audits

        real_db = Path(__file__).resolve().parents[1] / "data" / "reference.sqlite"
        real_opt = real_db if real_db.exists() else None
        try:
            import numpy as _np_opt
        except ImportError:
            _np_opt = None
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            for use_np in ((True, False) if _np_opt is not None else (False,)):
                with mock.patch.object(analysis_mod, "HAS_NUMPY", bool(use_np and _np_opt is not None)):
                    out25 = _run_round25_v1_22_1_audits(root / f"r25_{use_np}", real_opt)
                    self.assertTrue(out25["ce1"]["passed"], msg=json.dumps(out25["ce1"], indent=2))
                    self.assertTrue(out25["ce2"]["passed"], msg=json.dumps(out25["ce2"], indent=2))
                    self.assertTrue(out25["ce3"]["passed"], msg=json.dumps(out25["ce3"], indent=2))
                    self.assertTrue(out25["ce4"]["passed"], msg=json.dumps(out25["ce4"], indent=2))
                    self.assertTrue(out25["ce5"]["passed"], msg=json.dumps(out25["ce5"], indent=2))
                    self.assertTrue(out25["ce6"]["passed"], msg=json.dumps(out25["ce6"], indent=2))
                    self.assertTrue(out25["ce7"]["passed"], msg=json.dumps(out25["ce7"], indent=2))
                    self.assertTrue(out25["allRound25AuditsPassed"])

    def test_r25_02_provisional_v1_22_0_and_v1_22_1_counterexample_manifests(self) -> None:
        val_dir = Path(__file__).resolve().parents[1] / "data" / "validation"
        self.assertFalse((val_dir / "counterexample_verification_v2_0_0.json").exists())
        self.assertFalse((Path(__file__).resolve().parents[1] / "GITHUB_RELEASE_GUIDE_v2.0.0.json").exists())
        self.assertFalse((Path(__file__).resolve().parents[1] / "GITHUB_RELEASE_GUIDE_v2.0.0.md").exists())
        v1220 = val_dir / "counterexample_verification_v1_22_0.json"
        if v1220.exists():
            doc0 = json.loads(v1220.read_text(encoding="utf-8"))
            self.assertEqual(doc0["modelVersion"], "1.22.0")
        v1221 = val_dir / "counterexample_verification_v1_22_1.json"
        if v1221.exists():
            doc1 = json.loads(v1221.read_text(encoding="utf-8"))
            self.assertEqual(doc1["modelVersion"], "1.22.1")
            self.assertEqual(doc1["analysisStateSchemaVersion"], 23)
            self.assertTrue(doc1["allCounterexamplesPassedWithNumpy"])
            self.assertTrue(doc1["allCounterexamplesPassedWithoutNumpy"])
            for ce_rec in doc1["counterexamples"]:
                self.assertTrue(ce_rec["passed"], msg=ce_rec["id"])



class TestV1222ScientificCorrections(unittest.TestCase):
    def test_same_ago2_ip_composition_reconstructs_both_endpoints(self) -> None:
        mi = "hsa-miR-125b-5p"
        let7 = "hsa-let-7a-5p"
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = Round20V1170ScientificRegressionTests()._build_r20_db(root)
            for measured in (None, 0.98, 1.0):
                options = {"matchingMode": "continuous_langmuir", "maxMrnaMolecules": 50_000, "maxMirnaMolecules": 2_400}
                post = {"sampleId": "POST", "replicateCount": 1, "denominatorScope": "all_sequenced_ago2_guides"}
                if measured is not None:
                    options["observedCellularAgo2OccupancyFraction"] = measured
                    post["observedCellularAgo2OccupancyFraction"] = measured
                base = analysis_mod.run_analysis(db, {
                    "tissue": "liver", "condition": "normal", "inputType": "ago2_ip",
                    "dataUseAcknowledged": True, "pastedText": f"miRNA,expression\n{mi},800\n{let7},200\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nMIR125_T01,1000\nREP_G,2000\nBG_G001,997000\n",
                    "options": options,
                }, root)
                for depth in (1, 10):
                    result = analysis_mod.run_option_mirna_perturbation(db, {
                        "jobId": base["jobId"], "mirna": mi, "effect": "mimic_25pct",
                        "tfCascadeMode": "off", "evaluateDoseStability": False,
                        "postPerturbationAgo2Ip": {**post, "guideCounts": {mi: 800 * depth, let7: 200 * depth}},
                        "counterfactualEquilibriumMode": "resolved_supply_intervention",
                    }, root)
                    diagnostic = result["counterfactualEquilibriumSummary"]
                    self.assertTrue(diagnostic["attributionReconstructionPassed"], diagnostic)
                    self.assertLessEqual(diagnostic["maxEndpointLoadedAgo2ErrorPerMrna"], 1e-8, diagnostic)
                    states = diagnostic["counterfactualCellularAgo2OccupancyFractions"]
                    self.assertAlmostEqual(states["AAA"], states["BBB"], places=6)
                    with (root / base["jobId"] / Path(result["files"]["dataB"]).name).open() as handle:
                        for row in csv.DictReader(handle):
                            for key in ("log2_fold_change", "perturbed_mirna_log2fc", "endogenous_displacement_log2fc",
                                        "sibling_family_log2fc", "other_mirnas_log2fc", "nonlinear_interaction_log2fc"):
                                self.assertAlmostEqual(float(row[key]), 0.0, places=8, msg=(measured, key, row["Gene_Symbol"]))

    def test_paired_mediation_adjusts_for_batch_instead_of_just_checking_rank(self) -> None:
        gene, guide, perturbation = "HMGA2", "hsa-let-7a-5p", "hsa-miR-125b-5p"
        site = (guide, gene, 120, 127, "ENST_HM.1")
        for genuine, bridges in ((False, 1), (True, 1), (True, 2)):
            rows = []
            for i in range(12):
                batches = ("A", "B", "A", "A") if i < 12 - bridges else ("B", "A", "B", "B")
                row = {"biologicalUnitId": f"D{i}", "ago2LoadingShift": -0.18, "siteOccupancy": 0.6, "siteOccupancyShift": -0.2}
                for arm, batch in zip(("intact", "mediatorDeletion", "restored", "unrelatedControl"), batches):
                    row[f"{arm}Batch"] = batch
                    effect = (0.01 if arm == "mediatorDeletion" else 0.40) if genuine else 0.0
                    row[f"{arm}Log2FC"] = effect + ((0.04 if genuine else 0.40) if batch == "A" else 0.0) + (i % 3 - 1) * 0.001
                rows.append(row)
            report = analysis_mod.verify_specific_mediation_pathway(
                intact_mediated_lfc=0.40, mediator_ko_lfc=0.01, unrelated_ko_lfc=0.39, restored_lfc=0.40,
                target_gene=gene, perturbation_payload={"mirna": perturbation}, candidate_mediator_guides=[guide],
                candidate_mediator_sites=[site], intervention_scope="site_only",
                experimental_blinded_evidence={"perturbedMirna": perturbation, "targetGene": gene,
                                               "mediatorGuides": [guide], "mediatorSites": [list(site)],
                                               "assayProvenanceId": "TEST", "perBiologicalUnitMeasurements": rows},
            )
            audit = report["experimentalConcordance"]
            self.assertFalse(audit["batchConfounded"])
            self.assertEqual(audit["completeIntracellularMediationProven"], genuine and bridges == 2, audit)
            self.assertEqual(audit["indispensableDonors"], ["D11"] if bridges == 1 else [])
            self.assertIn("donor_batch_adjusted", audit["contrastSeProvenance"])
            sensitivity = {row["omittedDonorId"]: row for row in audit["leaveOneDonorOutSensitivity"]}
            self.assertEqual(sensitivity["D11"]["adjustedContrastEstimable"], bridges == 2)
            self.assertTrue(sensitivity["D0"]["adjustedContrastEstimable"])
            self.assertAlmostEqual(sensitivity["D0"]["deletionEffectLog2FC"], 0.39 if genuine else 0.0, places=8)

    def test_donor_holdout_training_fit_is_invariant_to_heldout_outcomes(self) -> None:
        curve = [{"realizedLoadedAgo2SharePct": share, "directTargetMeanLog2Drop": 0.015 * share}
                 for share in (10.0, 20.0, 30.0, 40.0, 50.0)]
        for single_dose in (True, False):
            folds = []
            for shift in (0.0, 2.0):
                rows = []
                doses = (1.0, 2.0, 5.0, 10.0, 20.0)
                for donor in range(10 if single_dose else 4):
                    selected = (doses[donor % len(doses)],) if single_dose else doses
                    for dose in selected:
                        share = 60.0 * dose / (5.0 + dose) + (shift if donor == 0 else (donor % 3 - 1) * 0.05)
                        rows.append({"doseNm": dose, "donorId": str(donor), "ago2LoadedSharePct": share,
                                     "targetSiteOccupancy": 0.014 * share, "directTargetMedianLog2FC": -0.015 * share})
                audit = analysis_mod.evaluate_multistage_dose_calibration_series(
                    rows, curve, baseline_endogenous_share_pct=0.0,
                )["recommendationByTarget"]["newUnseenDonor"]["leaveOneDonorOutValidation"]
                self.assertEqual(audit["nDonorsHeldOut"], 10 if single_dose else 4)
                fold = next(f for f in audit["folds"] if f["donorId"] == "0")
                self.assertNotIn("0", fold["trainingDonorIds"])
                folds.append(fold)
            self.assertEqual(*folds)

    def test_external_evidence_uses_benchmark_keys_and_rejects_duplicate_studies(self) -> None:
        from scripts import evaluate_goal_criteria as evaluator
        from scripts import run_benchmark_evaluation as benchmark

        h = "a" * 64
        reference = f"sha256:{h}"
        manifest = {
            "externalEvidenceSchemaVersion": benchmark.EXTERNAL_EVIDENCE_SCHEMA_VERSION,
            "modelVersion": analysis_mod.MODEL_VERSION,
            "codeProvenanceVersion": analysis_mod.CODE_PROVENANCE_VERSION,
            "analysisStateSchemaVersion": analysis_mod.ANALYSIS_STATE_SCHEMA_VERSION,
            "referenceDbContentHash": reference,
            "codeFilesSha256": {name: benchmark._sha256_file(evaluator.REPO_ROOT / name)
                                for name in ("server/analysis.py", "scripts/run_benchmark_evaluation.py")},
            "acute28EffectiveConfigHashes": [h],
            "acute28EvaluatedGeneSetsDigestSha256": h,
            "acute28ControlDefinitionsDigestSha256": h,
        }
        gran = {}
        for label, count in (("HeLa", 34), ("HEK293FT", 24)):
            gran[f"parsedLibraryColumnCount_{label}"] = count
            gran[f"libraryMatrixSha256_{label}"] = h
            gran[f"libraryDesign_{label}"] = [
                {"sampleId": f"{label}{i}", "condition": "mock" if i == 0 else "treatment", "batchId": "1"}
                for i in range(count)
            ]
        doc = {"reproducibility_manifest": manifest,
               "section2_dataset_attrition_and_independence_scope": {"localGeoMatrixGranularity": gran}}
        # Sample counts and plausible-looking digests alone cannot certify a replay.
        self.assertFalse(evaluator.validate_external_evidence(doc, "libraries", reference)[0])
        self.assertFalse(evaluator.validate_external_evidence(doc, "libraries", "different-db")[0])
        gran["libraryDesign_HeLa"][0] = gran["libraryDesign_HeLa"][1]
        self.assertFalse(evaluator.validate_external_evidence(doc, "libraries", reference)[0])
        rec = {
            "cohortId": "test1", "studyAccession": "GSE1", "cohortStatus": "evaluated",
            "mockSampleIds": ["GSM1", "GSM2"], "treatedSampleIds": ["GSM3", "GSM4"],
            "mockMatrixSha256": h, "treatedMatrixSha256": "b" * 64, "baselineSmallRnaSha256": h,
            "effectSizeSummaryWith95Ci": {"estimable": True, "ciEstimable": True, "ci95": [-0.3, 0.4]},
            "designIdentifiabilityAudit": {"identifiable": True},
        }
        doc["externalMockControlledValidation"] = {"executed": True, "manifestSha256": h, "cohortResults": [rec]}
        self.assertFalse(evaluator.validate_external_evidence(doc, "mock", reference)[0])
        metric = "hits_up_at_20"
        modes = ("continuous_langmuir", "loading_competition_only")
        rec.update({
            "additionalHitsAt20VsCalibratedLinear": {"primaryHitMetric": metric},
            "metrics": {m: {metric: 1.0} for m in (*modes, "Endogenous_Calibrated_Linear_TS")},
            "frozenRankComparison": {"method": "biological-unit bootstrap", "contrastsVsCalibratedLinear": {
                f"{m}/{metric}": {"difference": 0.0, "ci95": [-1.0, 1.0]} for m in modes}},
        })
        second = {**rec, "cohortId": "test2", "studyAccession": "GSE2", "mockSampleIds": ["GSM5", "GSM6"],
                  "treatedSampleIds": ["GSM7", "GSM8"], "treatedMatrixSha256": "c" * 64}
        doc["externalMockControlledValidation"] = {"executed": True, "manifestSha256": h, "cohortResults": [rec, second]}
        # Two nominal studies with one selected direction cannot certify the frozen cohort panel.
        self.assertFalse(evaluator.validate_external_evidence(doc, "mock", reference)[0])
        doc["externalMockControlledValidation"]["cohortResults"] = [rec, {**rec, "cohortId": "test2"}]
        self.assertFalse(evaluator.validate_external_evidence(doc, "mock", reference)[0])
        doc["completeIntracellularMediationProven"] = True
        doc["experimentalDoseCalibrationAudit"] = {"canRecommendSingleConcentrationNm": True}
        self.assertFalse(evaluator.validate_external_evidence(doc, "prospective", reference)[0])


    def test_mask_and_sequence_deletion_match_at_real_candidate_threshold(self) -> None:
        from scripts.init_db import add_binding_site, add_family, add_mirna, add_prediction, apply_schema, seed_demo_data, seed_tissues

        mir, family, tx, gene = "hsa-miR-21-5p", "TEST21", "TXPAIR.1", "TESTPAIR"
        seq = "C" * 49 + "ATAAGCTA" + "C" * 42 + "ATAAGCTA" + "C" * 50
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = root / "test.sqlite"
            conn = sqlite3.connect(db)
            try:
                apply_schema(conn)
                seed_tissues(conn)
                seed_demo_data(conn)
                add_mirna(conn, mir, "UAGCUUAUCAGACUGAUGUUGA", [mir])
                add_family(conn, mir, family)
                add_prediction(conn, family, gene, -0.8, 95, 2, tx, "8mer;8mer", "50-57;100-107", 1.0)
                for start in (50, 100):
                    add_binding_site(conn, family, gene, tx, start, start + 7, "8mer", -0.4, -0.4, 1.0, -5.8)
                add_prediction(conn, family, "CONTROL", -0.6, 95, 1, "TXCTRL", "8mer", "100-107", 1.0)
                add_binding_site(conn, family, "CONTROL", "TXCTRL", 100, 107, "8mer", -0.6, -0.6, 1.0, -5.8)
                conn.commit()
            finally:
                conn.close()
            outcomes = []
            for fasta, masks in ((seq, []), (seq, [[mir, gene, 50, 57, tx]]), (seq[:49] + "C" * 8 + seq[57:], [])):
                base = analysis_mod.run_analysis(db, {
                    "tissue": "liver", "condition": "normal", "inputType": "ngs", "dataUseAcknowledged": True,
                    "pastedText": f"miRNA,expression\n{mir},1000\n",
                    "baselineRnaText": f"Gene_Symbol,TPM\n{gene},500000\nCONTROL,500000\n",
                    "utrSequencesText": f">{gene}|{tx}|share=1.0\n{fasta}",
                    "options": {"matchingMode": "stable_da", "maxMrnaMolecules": 5000,
                                "maxMirnaMolecules": 5000, "maskedSiteKeys": masks},
                }, root)
                result = analysis_mod.run_option_mirna_perturbation(db, {
                    "jobId": base["jobId"], "mirna": mir, "effect": "down_ko",
                    "tfCascadeMode": "off", "evaluateDoseStability": False,
                }, root)
                with (root / base["jobId"] / Path(result["files"]["dataB"]).name).open() as handle:
                    effects = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(handle)}
                with (root / base["jobId"] / Path(result["files"]["changed1_5x"]).name).open() as handle:
                    candidates = {r["Gene_Symbol"] for r in csv.DictReader(handle)}
                self.assertEqual(candidates, {g for g, value in effects.items() if value >= math.log2(1.5)})
                outcomes.append((effects, candidates))
            self.assertEqual(outcomes[0][1], {"TESTPAIR"})
            self.assertEqual(outcomes[1][1], {"CONTROL"})
            self.assertEqual(outcomes[1], outcomes[2])

    def test_equivalence_group_permutation_is_invariant_to_identical_family(self) -> None:
        from scripts.init_db import add_family, add_mirna, add_prediction, apply_schema, seed_demo_data, seed_tissues

        genes = [f"R{i:03d}" for i in range(400)]
        guides = [("hsa-miR-ra-5p", "UAGCAGCACGUAAAUAUUGGCG", "RA"),
                  ("hsa-miR-rb-5p", "UGAGGUAGUAGGUUGUAUAGUU", "RB"),
                  ("hsa-miR-rc-5p", "UAUUGCACUUGUCCCGGCCUGU", "RC")]
        values = []
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for members in (guides[:2], guides):
                db = root / f"{len(members)}.sqlite"
                conn = sqlite3.connect(db)
                try:
                    apply_schema(conn)
                    seed_tissues(conn)
                    seed_demo_data(conn)
                    for mir, seq, family in members:
                        add_mirna(conn, mir, seq, [mir])
                        add_family(conn, mir, family)
                        for gene in genes[:120]:
                            add_prediction(conn, family, gene, -0.4, 95, 1, f"ENST_{gene}.1", "8mer", "50-57", 1.0)
                    conn.commit()
                finally:
                    conn.close()
                base = analysis_mod.run_analysis(db, {
                    "tissue": "liver", "condition": "normal", "inputType": "ngs", "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\n" + "\n".join(f"{mir},500" for mir, _, _ in members),
                    "baselineRnaText": "Gene_Symbol,TPM\n" + "\n".join(f"{gene},200" for gene in genes),
                }, root)

                def replicates(treated: bool) -> list[dict[str, float]]:
                    return [
                        {gene: 100.0 + i * 0.333 + ((k + i) % 3) * 0.17 - (40 if treated and k < 120 else 0)
                         for k, gene in enumerate(genes)}
                        for i in range(5)
                    ]

                result = analysis_mod.run_option_reverse_mirage(db, {
                    "jobId": base["jobId"], "controlReplicates": replicates(False), "treatmentReplicates": replicates(True),
                    "replicateBlocks": {"control": list("abcde"), "treatment": list("abcde")},
                    "replicateInputScale": "log2", "perturbationScope": "acute_single_perturbation", "permutationCount": 32,
                }, root)
                group = result["jointDeconvolutionSummary"]["collinearEquivalenceGroups"][0]
                p_nominal, q_adjusted, min_p = (group[k] for k in ("groupPermutationPValue", "groupPermutationQValue", "groupMinPermutationP"))
                self.assertEqual(min_p, 1 / 32)
                self.assertLessEqual(p_nominal, q_adjusted)
                for row in result["topDrivers"]:
                    if row["seed_family"] in group["members"]:
                        self.assertIsNone(row["conditional_q_value"])
                        self.assertEqual(row["equivalence_group_permutation_p_value"], p_nominal)
                values.append((p_nominal, q_adjusted))
        self.assertEqual(*values)


    def test_native_utr_audit_requires_exact_transcript_version(self) -> None:
        from scripts.init_db import add_family, add_guide_binding_site, add_mirna, apply_schema
        from scripts.run_benchmark_evaluation import audit_native_3prime_comp

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            db = sqlite3.connect(":memory:")
            try:
                apply_schema(db)
                mi, family, seq, tx = "hsa-miR-33b-5p", "miR-33-5p", "GUGCAUUGCUGUUGCAUUGC", "ENST00000261733.5"
                add_mirna(db, mi, seq, [mi])
                add_family(db, mi, family)
                add_guide_binding_site(db, mi, family, "ANO4", tx, 99, 105, "3prime_comp_2", -0.491, -0.491, 1.0, None)
                base = [seq[13]] * 160
                complement = str.maketrans("AUGC", "UACG")
                base[98:105] = seq[6] + seq[1:6][::-1].translate(complement) + "C"
                base[88:94] = seq[11:17][::-1].translate(complement)
                utr = root / "utr.fa"
                utr.write_text(f">ANO4|{tx}\n{''.join(base)}\n>NEG|{tx}\n{'C' * 160}\n")
                controls = root / "controls.tsv"
                controls.write_text(
                    "guide\tgene\ttranscriptId\tstart\tend\tsiteType\tbindingObserved\tevidenceId\n"
                    f"{mi}\tANO4\t{tx}\t99\t105\t3prime_comp_2\t1\tpositive\n"
                    f"{mi}\tNEG\t{tx}\t99\t105\t3prime_comp_2\t0\tnegative\n"
                    f"{mi}\tANO4\tENST00000261733.6\t99\t105\t3prime_comp_2\t1\tmissing_version\n"
                )
                audit = audit_native_3prime_comp(db, utr, controls, "test-assembly/test-annotation")
                self.assertEqual(audit["referenceAttrition"], {"corroborated": 1})
                self.assertEqual(audit["bindingControlMetrics"]["sensitivity"]["total"], 2)
                self.assertEqual(audit["bindingControlMetrics"]["sensitivity"]["evaluable"], 1)
                self.assertEqual(audit["bindingControlMetrics"]["sensitivity"]["estimate"], 1.0)
                self.assertEqual(audit["bindingControlMetrics"]["falsePositiveRate"]["estimate"], 0.0)
            finally:
                db.close()

    def test_geo_library_join_uses_sample_annotations_and_reports_ambiguity(self):
        import gzip
        from scripts import replay_geo_libraries as replay

        with tempfile.TemporaryDirectory() as tmp:
            soft, mat = Path(tmp) / "family.soft.gz", Path(tmp) / "logtpm.gz"
            names, records = [], []
            for j in range(12):
                for rep in (1, 2):
                    batch = (j + rep) % 3 + 1
                    prefix = f"mir{j}_rep{rep}" if (j, rep) != (0, 1) else "mir0"
                    names.append(f"{prefix}_batch{batch}")
                    records.append(f"^SAMPLE = GSM{100 + j * 2 + rep}\n"
                                   f"!Sample_characteristics_ch1 = cell line: HEK293FT\n"
                                   f"!Sample_characteristics_ch1 = miRNA: miR-{j}\n"
                                   f"!Sample_characteristics_ch1 = batch: {batch}\n"
                                   f"!Sample_characteristics_ch1 = rep: {rep}\n")
            with gzip.open(mat, "wt") as fh:
                fh.write("\t" + "\t".join(names) + "\n")
            with gzip.open(soft, "wt") as fh:
                fh.writelines(reversed(records))
            result = replay.read_library_design(mat, soft, "HEK293FT")
            self.assertEqual((result[0]["sampleId"], result[0]["biologicalReplicate"]), ("GSM101", "1"))
            with gzip.open(soft, "at") as fh:
                fh.write(records[0].replace("GSM101", "GSM999"))
            with self.assertRaisesRegex(ValueError, "ambiguous"):
                replay.read_library_design(mat, soft, "HEK293FT")


if __name__ == "__main__":
    unittest.main()
