from __future__ import annotations

import base64
import gzip
import io
import os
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
from scripts.init_db import apply_schema, seed_demo_data, seed_tissues
from server.analysis import (
    TOOL_NAME,
    build_mrna_profile_from_weights,
    calculate_matched_expression_rows,
    is_targetscan_registered,
    largest_remainder_counts,
    load_candidates,
    parse_mirna_path,
    parse_mirna_payload,
    parse_reads_zip_bytes,
    release_matching_effect,
    require_current_mirna_naming,
    run_analysis,
    target_families_for_mirna,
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

            self.assertEqual(set(result["files"]), {
                "corrected_expression.csv",
                "delta_data_1.csv",
                "match_pairs.csv",
                "normalized_mirna.csv",
                "matching_diagnostics.csv",
                "data_attribution.csv",
            })
            job_root = root / "results" / result["jobId"]
            match_header = (job_root / "match_pairs.csv").read_text(encoding="utf-8").splitlines()[0]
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
        require_current_mirna_naming({"mirnaNamingScheme": "miRBase/TargetScanHuman-8.0"})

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

        self.assertEqual([(row.canonical_name, row.value) for row in result.rows], [
            ("hsa-miR-test-5p", 7.0)
        ])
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
                "demo-family-b\tCAUGCAU\t9606\thsa-miR-test-b-3p\tUGCAUGCAUGCAUGCAUGCAUG\t0\tTEST000002\n",
                "demo-family-c\tCCGGUUA\t9606\thsa-miR-test-c-5p\tAACCGGUUAACCGGUUAACCGG\t0\tTEST000003\n",
                "demo-family-a\tCGUACGU\t10090\tmmu-miR-test-a-5p\tACGUACGUACGUACGUACGUAC\t0\tTEST000004\n",
            ]
        )
        prediction_text = self.PREDICTION_HEADER + "".join(
            [
                "TESTGENE1\tDEMO_GENE_01\tTESTTX1\t9606\thsa-miR-test-a-5p\t8mer\t1\t8\t-0.4\t98\t-0.35\t97\t-3.0\n",
                "TESTMOUSE1\tDemoGene01\tTESTMOUSETX1\t10090\tmmu-miR-test-a-5p\t8mer\t1\t8\t-0.4\t98\t-0.35\t97\t-3.0\n",
            ]
        )
        with ZipFile(self.root / "targetscan_mir_family_info.txt.zip", "w") as archive:
            archive.writestr("miR_Family_Info.txt", family_text)
        with ZipFile(self.root / "targetscan_context_scores.txt.zip", "w") as archive:
            archive.writestr("Predicted_Targets_Context_Scores.default_predictions.txt", prediction_text)

    def tearDown(self) -> None:
        self.conn.close()
        self.directory.cleanup()

    def test_mirbase_id_directly_reaches_targetscan_prediction(self) -> None:
        import_targetscan_families(self.conn, self.root, force=False)
        import_targetscan_predictions(self.conn, self.root, force=False)
        stats = verify_targetscan_reference(self.conn)

        canonicals = {
            row[0] for row in self.conn.execute("SELECT canonical_name FROM mirna_catalog")
        }
        self.assertEqual(
            canonicals,
            {"hsa-miR-test-a-5p", "hsa-miR-test-b-3p", "hsa-miR-test-c-5p"},
        )
        self.assertEqual(
            target_families_for_mirna(self.conn, "hsa-miR-test-a-5p"),
            ["demo-family-a"],
        )
        candidates = load_candidates(self.conn, "hsa-miR-test-a-5p", {"DEMO_GENE_01": 1})
        self.assertEqual([(item.gene_symbol, item.targetscan_family) for item in candidates], [
            ("DEMO_GENE_01", "demo-family-a")
        ])
        self.assertTrue(is_targetscan_registered(self.conn, "hsa-miR-test-a-5p"))
        self.assertFalse(is_targetscan_registered(self.conn, "hsa-miR-test-b-3p"))
        self.assertEqual(stats["matchable_mirnas"], 1)
        self.assertIsNone(
            self.conn.execute(
                "SELECT 1 FROM mirna_catalog WHERE canonical_name LIKE 'mmu-%'"
            ).fetchone()
        )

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


class DeltaDataRestorationTests(unittest.TestCase):
    def test_minimum_positive_allocation_preserves_requested_total(self) -> None:
        weights = {"high": 1000.0, **{f"low-{index}": 0.001 for index in range(400)}}
        counts = largest_remainder_counts(weights, 10_000, min_positive=True)

        self.assertEqual(sum(counts.values()), 10_000)
        self.assertTrue(all(count >= 1 for count in counts.values()))

    def test_release_is_inverse_of_matching_effect_with_rounding_residuals(self) -> None:
        weights = {"HIGH": 900.0, "MID": 99.9, "LOW": 0.1}
        profile, _ = build_mrna_profile_from_weights(weights, 100)
        profile["HIGH"]["matched"] = 8
        profile["MID"]["matched"] = 1

        matched_rows, _ = calculate_matched_expression_rows(profile)
        delta_rows, summary = release_matching_effect(matched_rows)
        restored = {row["Gene_Symbol"]: row["deltaData1_tpm"] for row in delta_rows}

        self.assertEqual(set(restored), set(weights))
        for gene, original in weights.items():
            self.assertAlmostEqual(restored[gene], original, places=8)
        self.assertLess(summary["deltaData1MaxAbsTpmDifference"], 1e-10)


if __name__ == "__main__":
    unittest.main()
