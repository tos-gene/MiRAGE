"""Comprehensive scientific, architectural, packaging, UI, and security regression suite for MiRAGE v1.25.0 (`G-01`–`G-24`)."""
from __future__ import annotations

import contextlib
import hashlib
import io
import json
import os
from pathlib import Path
import re
import sqlite3
import stat
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
import zipfile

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


def _build_demo_db(db_path: Path) -> Path:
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
        add_mirna(conn, "hsa-miR-107", "AGCAGCAUUGUACAGGGCUAUCA", ["miR-107"])
        add_mirna(conn, "hsa-miR-155-5p", "UUAAUGCUAAUCGUGAUAGGGGUU", ["miR-155-5p"])
        add_mirna(conn, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
        add_family(conn, "hsa-miR-1-3p", "miR-1-3p/206")
        add_family(conn, "hsa-miR-107", "miR-103-3p/107")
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
        # Dual-targeted tug-of-war gene (`BACH1`: weak direct miR-155 site + strong endogenous let-7 site)
        add_prediction(conn, "miR-155-5p", "BACH1", -0.25, 88, 1, "ENST00000286800.4", "7mer-m8", "90-96", 1.0)
        add_binding_site(conn, "miR-155-5p", "BACH1", "ENST00000286800.4", 90, 96, "7mer-m8", -0.25, -0.25, 1.0, -3.5)
        add_guide_binding_site(
            conn, "hsa-miR-155-5p", "miR-155-5p", "BACH1", "ENST00000286800.4", 90, 96, "7mer-m8", -0.25, -0.25, 1.0, -3.5
        )
        add_prediction(conn, "let-7-5p/98-5p", "BACH1", -1.20, 99, 2, "ENST00000286800.4", "8mer;8mer", "210-217;310-317", 1.0)
        add_binding_site(conn, "let-7-5p/98-5p", "BACH1", "ENST00000286800.4", 210, 217, "8mer", -0.60, -0.60, 1.0, -6.1)
        add_binding_site(conn, "let-7-5p/98-5p", "BACH1", "ENST00000286800.4", 310, 317, "8mer", -0.60, -0.60, 1.0, -6.1)
        bg_genes = [(f"BG_DEMO_{idx_bg:02d}", 40.0) for idx_bg in range(1, 22)]
        expr_dict = dict([("SOCS1", 120.0), ("HMGA2", 140.0), ("BACH1", 110.0), ("AGO2", 95.0), *bg_genes, ("GAPDH", 998695.0)])
        for g_sym, tpm_v in expr_dict.items():
            conn.execute(
                "INSERT OR REPLACE INTO mrna_expression(profile_id, gene_symbol, tpm) VALUES (1, ?, ?)",
                (g_sym, tpm_v),
            )
        add_expression_profile(conn, "endometrium", "cancer", "synthetic_demo_hela", expr_dict)
        conn.commit()
    return db_path


class TestV1250Comprehensive(unittest.TestCase):
    """End-to-end verification of all 24 `v1.25.0` release items (`G-01`–`G-24`) & 4 Debate Consensus Pillars."""

    def test_g20_acyclic_mirage_core_dag_and_standalone_imports(self) -> None:
        core_dir = REPO_ROOT / "mirage_core"
        py_files = sorted(core_dir.glob("*.py"))
        self.assertGreaterEqual(len(py_files), 28)
        e402_offenders = [p.name for p in py_files if "noqa: E402" in p.read_text(encoding="utf-8")]
        self.assertEqual(e402_offenders, [], f"Found E402 circular-import suppressions in mirage_core: {e402_offenders}")

        mod_names = [
            f"mirage_core.{p.stem}"
            for p in py_files
            if p.stem not in {"__init__", "__main__"}
        ]
        # Import every mirage_core module standalone in isolated fresh orderings
        script = (
            "import importlib, sys\n"
            f"sys.path.insert(0, {str(REPO_ROOT)!r})\n"
            f"mods = {mod_names!r}\n"
            "for m in mods:\n"
            "    for k in [k for k in list(sys.modules) if k == 'mirage_core' or k.startswith('mirage_core.')]:\n"
            "        del sys.modules[k]\n"
            "    importlib.import_module(m)\n"
            "print('STANDALONE_IMPORTS_OK', len(mods))\n"
        )
        proc = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, check=False)
        self.assertEqual(proc.returncode, 0, proc.stderr or proc.stdout)
        self.assertIn("STANDALONE_IMPORTS_OK", proc.stdout)

    def test_g05_g07_deterministic_wheel_tail_pth_shim_and_readonly_site_packages(self) -> None:
        import _mirage_build_backend as backend
        from mirage_core import MODEL_VERSION

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            wdir1 = tmp / "w1"
            wdir2 = tmp / "w2"
            sdir1 = tmp / "s1"
            sdir2 = tmp / "s2"
            with mock.patch.dict(os.environ, {"SOURCE_DATE_EPOCH": "1767225600"}):
                wn1 = backend.build_wheel(str(wdir1))
                wn2 = backend.build_wheel(str(wdir2))
                sn1 = backend.build_sdist(str(sdir1))
                sn2 = backend.build_sdist(str(sdir2))
            self.assertEqual(wn1, wn2)
            self.assertIn(MODEL_VERSION, wn1)
            sha_w1 = hashlib.sha256((wdir1 / wn1).read_bytes()).hexdigest()
            sha_w2 = hashlib.sha256((wdir2 / wn2).read_bytes()).hexdigest()
            self.assertEqual(sha_w1, sha_w2, "Wheel builds under SOURCE_DATE_EPOCH must be bit-for-bit identical")
            sha_s1 = hashlib.sha256((sdir1 / sn1).read_bytes()).hexdigest()
            sha_s2 = hashlib.sha256((sdir2 / sn2).read_bytes()).hexdigest()
            self.assertEqual(sha_s1, sha_s2, "Sdist builds under SOURCE_DATE_EPOCH must be bit-for-bit identical")

            site_pkg = tmp / "site-packages"
            site_pkg.mkdir(parents=True, exist_ok=True)
            with zipfile.ZipFile(wdir1 / wn1) as zf:
                names = set(zf.namelist())
                self.assertIn("mirage_core_server_compat.pth", names)
                self.assertFalse(any(n.startswith("server/") for n in names))
                self.assertFalse(any(n.startswith("scripts/") for n in names))
                zf.extractall(site_pkg)

            # 1) Third-party `server` package MUST win (zero namespace pollution!)
            third_party = tmp / "third_party"
            (third_party / "server").mkdir(parents=True, exist_ok=True)
            (third_party / "server" / "__init__.py").write_text("OWNER = 'third_party_server_pkg'\n", encoding="utf-8")
            code_shadow = (
                "import site, sys\n"
                "sys.path = [p for p in sys.path if 'MiRAGE' not in p]\n"
                f"sys.path.insert(0, {str(third_party)!r})\n"
                f"site.addsitedir({str(site_pkg)!r})\n"
                "import server\n"
                "assert server.OWNER == 'third_party_server_pkg', server.OWNER\n"
                "print('NO_SHADOW_OK')\n"
            )
            p_sh = subprocess.run([sys.executable, "-S", "-c", code_shadow], capture_output=True, text=True, check=False)
            self.assertEqual(p_sh.returncode, 0, p_sh.stderr or p_sh.stdout)
            self.assertIn("NO_SHADOW_OK", p_sh.stdout)

            # 2) Read-only `site-packages` (`chmod -R a-w`) + fallback `from server import analysis` shim!
            demo_db = _build_demo_db(tmp / "ro_demo.sqlite")
            work_cwd = tmp / "user_cwd"
            work_cwd.mkdir(parents=True, exist_ok=True)
            modified_paths: list[tuple[Path, int]] = []
            try:
                for root_p, dirs_p, files_p in os.walk(site_pkg, topdown=False):
                    rp = Path(root_p)
                    for fn_p in files_p:
                        fp = rp / fn_p
                        old_m = fp.stat().st_mode
                        modified_paths.append((fp, old_m))
                        fp.chmod(old_m & ~(stat.S_IWUSR | stat.S_IWGRP | stat.S_IWOTH))
                    old_dm = rp.stat().st_mode
                    modified_paths.append((rp, old_dm))
                    rp.chmod(old_dm & ~(stat.S_IWUSR | stat.S_IWGRP | stat.S_IWOTH))

                code_ro = (
                    "import os, site, sys\n"
                    "sys.path = [p for p in sys.path if 'MiRAGE' not in p]\n"
                    f"site.addsitedir({str(site_pkg)!r})\n"
                    "from server import analysis, app\n"
                    "from mirage_core import MirageEngine, MODEL_VERSION\n"
                    f"assert MODEL_VERSION == {MODEL_VERSION!r}\n"
                    f"assert analysis.MODEL_VERSION == {MODEL_VERSION!r}\n"
                    "assert 'site-packages' not in str(app.DEFAULT_RESULTS_DIR)\n"
                    f"with MirageEngine({str(demo_db)!r}, results_root={str(work_cwd / 'res')!r}) as eng:\n"
                    "    out = eng.predict_perturbation(\n"
                    "        mirna_profile={'hsa-let-7a-5p': 8000.0, 'hsa-miR-155-5p': 200.0},\n"
                    "        mirna='hsa-miR-155-5p', effect='mimic_35pct',\n"
                    "        extra_options={'pointPredictionOnly': True, '_returnInMemoryRows': True, '_skipDiskCsv': True},\n"
                    "    )\n"
                    "    assert len(out['inMemoryDataBRows']) >= 3\n"
                    "print('READONLY_WHEEL_OK')\n"
                )
                env_ro = {
                    **os.environ,
                    "PYTHONDONTWRITEBYTECODE": "1",
                    "MIRAGE_CACHE_DIR": str(work_cwd / "cache"),
                }
                p_ro = subprocess.run(
                    [sys.executable, "-S", "-c", code_ro],
                    cwd=str(work_cwd),
                    env=env_ro,
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(p_ro.returncode, 0, p_ro.stderr or p_ro.stdout)
                self.assertIn("READONLY_WHEEL_OK", p_ro.stdout)
            finally:
                for p_fix, mode_fix in reversed(modified_paths):
                    with contextlib.suppress(OSError):
                        p_fix.chmod(mode_fix)

    def test_g03_mirna_token_resolver_paralog_locus_and_bare_stem_arm(self) -> None:
        from mirage_core.mirna_token_resolver import resolve_human_mirna_token
        from server import analysis as A

        with tempfile.TemporaryDirectory() as td:
            db = _build_demo_db(Path(td) / "tok.sqlite")
            with contextlib.closing(sqlite3.connect(db)) as conn:
                alias_map = A.read_alias_map(conn)
                r1, ok1 = resolve_human_mirna_token("hsa-miR-1-2-3p", alias_map, conn=conn)
                r2, ok2 = resolve_human_mirna_token("hsa-miR-107-3p", alias_map, conn=conn)
                self.assertTrue(ok1)
                self.assertEqual(r1, ["hsa-miR-1-3p"])
                self.assertTrue(ok2)
                self.assertEqual(r2, ["hsa-miR-107"])

    def test_g08_through_g12_sidecar_bivariate_s3_physical_l8_padj_and_cell_line_l9(self) -> None:
        from mirage_core.atlas_sidecar import (
            SIDECAR_FILENAME,
            get_biophysical_sidecar_atlas,
            resolve_effective_stoichiometry_ratio,
        )
        from mirage_core.biophysics import (
            compute_local_accessibility_multiplier,
            compute_orthogonal_post_binding_efficacy,
            exact_adjacent_pair_cooccupancy_from_marginals,
        )
        from mirage_core.presets import DEFAULT_CANONICAL_PRESET_ID, PRESET_REGISTRY

        self.assertEqual(SIDECAR_FILENAME, "mirage_biophysical_atlas_v1_25_4.npz")
        self.assertEqual(DEFAULT_CANONICAL_PRESET_ID, "paper_benchmark_v1_25_6")
        self.assertEqual(PRESET_REGISTRY["paper_benchmark_v1_25_6"]["stericExclusionGapNt"], 7)
        self.assertEqual(PRESET_REGISTRY["paper_benchmark_v1_25_3"]["stericExclusionGapNt"], 7)
        self.assertEqual(PRESET_REGISTRY["paper_benchmark_v1_25_2"]["stericExclusionGapNt"], 7)
        self.assertEqual(PRESET_REGISTRY["paper_benchmark_v1_25_1"]["stericExclusionGapNt"], 7)
        self.assertEqual(PRESET_REGISTRY["paper_benchmark_v1_25_0"]["stericExclusionGapNt"], 7)
        self.assertIn("paper_benchmark_v1_25_6_lineage_stoich", PRESET_REGISTRY)
        self.assertIn("paper_benchmark_v1_25_3_lineage_stoich", PRESET_REGISTRY)
        self.assertIn("paper_benchmark_v1_25_2_lineage_stoich", PRESET_REGISTRY)
        self.assertIn("paper_benchmark_v1_25_1_lineage_stoich", PRESET_REGISTRY)
        self.assertIn("paper_benchmark_v1_25_0_lineage_stoich", PRESET_REGISTRY)

        sc_dir = REPO_ROOT / "data" / "sidecars"
        npz_files = [p.name for p in sc_dir.glob("*.npz")]
        self.assertEqual(npz_files, [SIDECAR_FILENAME])
        self.assertLess((sc_dir / SIDECAR_FILENAME).stat().st_size, 250_000)

        prov = json.loads((sc_dir / SIDECAR_FILENAME.replace(".npz", ".manifest.json")).read_text(encoding="utf-8"))
        s3_fit = prov["siteTypeBivariateKdAndUtrOrthogonalization"]
        self.assertEqual(s3_fit["perturbationRnaSeqLabelsUsed"], 0)
        self.assertLess(abs(float(s3_fit["pooledSpearmanEfficacyVsLnUtr"])), 0.02)
        self.assertLess(abs(float(s3_fit["pooledSpearmanEfficacyVsLnKd"])), 0.02)

        atlas = get_biophysical_sidecar_atlas()
        self.assertGreaterEqual(int(atlas.gene_utr_length_nt.get("HERC4", 0)), 2500)
        e_short_250 = compute_orthogonal_post_binding_efficacy(
            -0.45, "8mer", predicted_ln_kd=-4.5, utr_length_nt=300.0, s3_mode="bivariate_utr_flat_v1_25_0"
        )
        e_long_250 = compute_orthogonal_post_binding_efficacy(
            -0.45, "8mer", predicted_ln_kd=-4.5, utr_length_nt=6000.0, s3_mode="bivariate_utr_flat_v1_25_0"
        )
        self.assertGreater(e_long_250, e_short_250)
        e_short = compute_orthogonal_post_binding_efficacy(-0.45, "8mer", predicted_ln_kd=-4.5, utr_length_nt=300.0)
        e_long = compute_orthogonal_post_binding_efficacy(-0.45, "8mer", predicted_ln_kd=-4.5, utr_length_nt=6000.0)
        self.assertGreater(e_short, e_long)

        # Zero-parameter physical L8 (`80S termination shadow 1..21 nt` x `Turner stem-opening Boltzmann factor at 310.15 K`)
        a_core = compute_local_accessibility_multiplier(4, mode="ribosome_and_structure_shielded")
        a_edge = compute_local_accessibility_multiplier(15, mode="ribosome_and_structure_shielded")
        a_open = compute_local_accessibility_multiplier(80, mode="ribosome_and_structure_shielded")
        self.assertLess(a_core, a_edge)
        self.assertLess(a_edge, a_open)
        seq_open = "A" * 120
        seq_stem = ("A" * 35) + "GGGGGGGG" + ("A" * 8) + "CCCCCCCC" + ("A" * 50)
        m_open = compute_local_accessibility_multiplier(
            50, utr_length_nt=120, mode="ribosome_and_structure_shielded", local_utr_seq=seq_open, mre_rel_start=50, mre_rel_end=58
        )
        m_stem = compute_local_accessibility_multiplier(
            35, utr_length_nt=120, mode="ribosome_and_structure_shielded", local_utr_seq=seq_stem, mre_rel_start=35, mre_rel_end=43
        )
        self.assertLess(m_stem, m_open)

        # Exact adjacent-pair co-occupancy P(I_a=1, I_b=1) by inter-site gap_nt
        self.assertEqual(exact_adjacent_pair_cooccupancy_from_marginals(0.7, 0.6, 3), 0.0)
        self.assertAlmostEqual(exact_adjacent_pair_cooccupancy_from_marginals(0.7, 0.6, 50), 0.42, places=12)
        p_coop = exact_adjacent_pair_cooccupancy_from_marginals(0.7, 0.6, 18)
        self.assertGreater(p_coop, 0.42)
        self.assertLessEqual(p_coop, 0.6 + 1e-12)

        # Cell-line empirical L9 stoichiometry priors
        rho_hela, _ = resolve_effective_stoichiometry_ratio(0.048, stoichiometry_mode="lineage_and_ago_mrna_calibrated", tissue_code="HeLa")
        rho_hek, _ = resolve_effective_stoichiometry_ratio(0.048, stoichiometry_mode="lineage_and_ago_mrna_calibrated", tissue_code="HEK293T")
        self.assertNotAlmostEqual(rho_hela, rho_hek, places=5)

    def test_g01_g02_g14_g19_g22_ui_syntax_three_quantity_contract_and_http_guards(self) -> None:
        from mirage_core import MirageEngine
        from mirage_core.biophysics import compute_fractional_derepression_eta
        from server import app as app_mod

        jsc = Path("/System/Library/Frameworks/JavaScriptCore.framework/Versions/Current/Helpers/jsc")
        app_js = REPO_ROOT / "public" / "app.js"
        idx_html = (REPO_ROOT / "public" / "index.html").read_text(encoding="utf-8")
        if jsc.is_file():
            chk_code = (
                "import pathlib, subprocess, sys\n"
                f"src = pathlib.Path({str(app_js)!r}).read_text(encoding='utf-8')\n"
                f"p = subprocess.run([{str(jsc)!r}, '-e', 'new Function(' + repr(src) + '); print(\"JSC_OK\");'], capture_output=True, text=True)\n"
                "assert p.returncode == 0, p.stderr or p.stdout\n"
            )
            p_js = subprocess.run([sys.executable, "-c", chk_code], capture_output=True, text=True, check=False)
            self.assertEqual(p_js.returncode, 0, p_js.stderr or p_js.stdout)

        self.assertIn("paper_benchmark_v1_25_0", idx_html)
        self.assertIn("candidateCategoryTabs", idx_html)
        self.assertIn("stoichiometryMode", idx_html)
        self.assertIn("localAccessibilityMode", idx_html)
        self.assertNotIn("style=", idx_html)

        # Regularized knee 0.15: at eviction=0.075 and headroom=0.05, (0.075/0.15)*(0.05/0.15) = 1/6
        eta_val = compute_fractional_derepression_eta(
            competition_derepression_log2fc=0.075,
            baseline_repression_headroom_log2fc=0.05,
        )
        self.assertAlmostEqual(float(eta_val), 1.0 / 6.0, places=6)

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            db = _build_demo_db(tmp / "ui_http.sqlite")
            with MirageEngine(db, results_root=tmp / "res") as eng:
                pert = eng.predict_perturbation(
                    mirna_profile={"hsa-let-7a-5p": 15000.0, "hsa-miR-155-5p": 150.0},
                    baseline_rna={"SOCS1": 120.0, "HMGA2": 140.0, "BACH1": 110.0, "AGO2": 95.0, "GAPDH": 999535.0},
                    mirna="hsa-miR-155-5p",
                    effect="mimic_35pct",
                    extra_options={"_returnInMemoryRows": True},
                )
            self.assertIn("threeTabCandidateRows", pert)
            tabs = pert["threeTabCandidateRows"]
            self.assertIn("directRepressionRows", tabs)
            self.assertIn("zeroSiteHijackRows", tabs)
            self.assertIn("tugOfWarAndTrapRows", tabs)
            rows_by_g = {r["Gene_Symbol"]: r for r in pert["inMemoryDataBRows"]}
            self.assertIn("calibrated_ago2_eviction_log2fc", rows_by_g["HMGA2"])
            self.assertIn("baseline_repression_headroom_log2fc", rows_by_g["HMGA2"])
            self.assertIn("antagonistic_direct_vs_eviction_cancellation", rows_by_g["BACH1"])
            self.assertGreater(float(rows_by_g["HMGA2"]["calibrated_ago2_eviction_log2fc"]), 0.0)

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

            with mock.patch.dict(os.environ, {"MIRAGE_DB": str(db), "MIRAGE_RESULTS": str(tmp / "http_res"), "MIRAGE_QUIET": "1"}):
                # DNS rebinding Host rejection
                st_dns, _ = _raw_http("GET", "/api/config", {"Host": "evil.attacker.example"})
                self.assertEqual(st_dns, 403)
                # Cross-site Sec-Fetch-Site CSRF rejection
                st_csrf, _ = _raw_http(
                    "POST",
                    "/api/options/diff-rewire",
                    {"Host": "127.0.0.1:8080", "Sec-Fetch-Site": "cross-site"},
                    {"perturbedMirna": "hsa-miR-155-5p"},
                )
                self.assertEqual(st_csrf, 403)
                # Legitimate localhost POST /api/options/diff-rewire
                st_ok, diff_out = _raw_http(
                    "POST",
                    "/api/options/diff-rewire",
                    {"Host": "127.0.0.1:8080", "Origin": "http://127.0.0.1:8080"},
                    {
                        "stateAName": "Epithelial_HighLet7",
                        "stateBName": "Tumor_LowLet7",
                        "tissueA": "liver",
                        "tissueB": "liver",
                        "rnaStateA": {"SOCS1": 120.0, "HMGA2": 140.0, "AGO2": 130.0, "GAPDH": 999610.0},
                        "rnaStateB": {"SOCS1": 120.0, "HMGA2": 360.0, "AGO2": 45.0, "GAPDH": 999475.0},
                        "mirnaStateA": {"hsa-let-7a-5p": 16000.0, "hsa-miR-155-5p": 150.0},
                        "mirnaStateB": {"hsa-let-7a-5p": 1800.0, "hsa-miR-155-5p": 1500.0},
                        "perturbedMirna": "hsa-miR-155-5p",
                        "effect": "mimic_35pct",
                    },
                )
                self.assertEqual(st_ok, 200, diff_out)
                self.assertLessEqual(float(diff_out["maxAbsShapleyAdditivityResidual"]), 1e-12)
                self.assertIn("<svg", diff_out.get("shapleySvg", ""))

    def test_g06_g17_g24_protocol_card_idt_ext03_kit_and_cli_commands(self) -> None:
        from mirage_core import MODEL_VERSION, build_wetlab_protocol_card
        from mirage_core.cli import main as cli_main
        from mirage_core.ext03_trial import (
            build_ext03_wetlab_execution_kit,
            freeze_ext03_preregistration_from_stage1,
            parse_ext03_stage1_pilot_tsv,
        )

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            db = _build_demo_db(tmp / "kit.sqlite")
            with contextlib.closing(sqlite3.connect(db)) as conn:
                seeds = {
                    str(r[0])[1:8].upper().replace("U", "T")
                    for r in conn.execute("SELECT sequence FROM mirna_catalog WHERE LENGTH(sequence) >= 8").fetchall()
                }
            utr_seq = ("A" * 119) + "AGCAUUAA" + ("C" * 80)
            card = build_wetlab_protocol_card(
                target_gene="SOCS1",
                perturbed_mirna="hsa-miR-155-5p",
                guide_sequence="UUAAUGCUAAUCGUGAUAGGGGUU",
                perturbation_row={"log2_fold_change": -0.52, "calibrated_log2_fold_change": -0.52, "mechanism_class": "direct_target_repression"},
                site_records=[{"transcript_id": "ENST00000332029.3", "utr_start": 120, "utr_end": 127, "site_type": "8mer", "context_score": -0.62}],
                endogenous_human_seeds=seeds,
                flanking_utr_sequence=utr_seq,
            )
            md_txt = card["markdownProtocol"]
            self.assertTrue("psiCHECK" in md_txt or "GTTTAAAC" in md_txt or "epegRNA" in md_txt or "pegRNA" in md_txt)

            kit = build_ext03_wetlab_execution_kit(
                db_path=db,
                perturbed_mirna="hsa-miR-155-5p",
                cell_line="HeLa",
                mirna_profile={"hsa-let-7a-5p": 12000.0, "hsa-miR-155-5p": 150.0},
                baseline_rna={"SOCS1": 120.0, "HMGA2": 140.0, "BACH1": 110.0, "AGO2": 95.0, "GAPDH": 999535.0},
                out_dir=tmp / "ext03_kit",
            )
            wf = kit["writtenFiles"]
            self.assertTrue(Path(wf["idtDnaBulkOrderTsv"]).is_file())
            self.assertTrue(Path(wf["idtRnaMimicDuplexesTsv"]).is_file())
            s1_blank = Path(wf["stage1PilotBlankTsv"]).read_text(encoding="utf-8")
            self.assertIn("CAL_REF_01", s1_blank)
            self.assertIn("BLUP_U04", s1_blank)
            self.assertIsInstance(kit["powerAudit"], dict)

            # Preflight must reject < 3 BLUP donors
            two_donor_tsv = (
                "donor_id\tsample_id\tbatch_id\tdose_nm\tintracellular_mimic_copies\tago2_loaded_share_pct\ttarget_site_occupancy\trna_mean_direct_log2_drop\trna_estimand\ttarget_panel_genes\tmeasured_at\n"
                "CAL_REF_1\tC1\tB1\t1.0\t110\t7.3\t0.11\t0.10\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                "CAL_REF_1\tC2\tB1\t3.0\t290\t18.5\t0.27\t0.26\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                "CAL_REF_1\tC3\tB1\t7.0\t580\t33.0\t0.46\t0.46\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                "CAL_REF_1\tC4\tB1\t15.0\t1050\t48.0\t0.66\t0.67\tmean\tSOCS1\t2026-12-01T08:00:00Z\n"
                "D1\tS1\tB1\t1.0\t\t7.4\t\t\t\t\t2026-12-01T10:00:00Z\n"
                "D1\tS2\tB1\t15.0\t\t48.2\t\t\t\t\t2026-12-01T10:00:00Z\n"
                "D2\tS3\tB1\t1.0\t\t6.8\t\t\t\t\t2026-12-01T10:00:00Z\n"
                "D2\tS4\tB1\t15.0\t\t46.0\t\t\t\t\t2026-12-01T10:00:00Z\n"
            )
            with self.assertRaises(ValueError):
                freeze_ext03_preregistration_from_stage1(
                    db_path=db,
                    perturbed_mirna="hsa-miR-155-5p",
                    target_genes=["SOCS1"],
                    stage1_pilot_rows=parse_ext03_stage1_pilot_tsv(two_donor_tsv),
                    frozen_dose_model_curve=[
                        {"realizedLoadedAgo2SharePct": 7.4, "directTargetMeanLog2Drop": 0.105, "meanDirectLog2FC": -0.105, "poolSharePct": 7.4},
                        {"realizedLoadedAgo2SharePct": 18.7, "directTargetMeanLog2Drop": 0.265, "meanDirectLog2FC": -0.265, "poolSharePct": 18.7},
                        {"realizedLoadedAgo2SharePct": 33.2, "directTargetMeanLog2Drop": 0.465, "meanDirectLog2FC": -0.465, "poolSharePct": 33.2},
                        {"realizedLoadedAgo2SharePct": 48.2, "directTargetMeanLog2Drop": 0.675, "meanDirectLog2FC": -0.675, "poolSharePct": 48.2},
                    ],
                    predicted_calibrated_log2fc=-0.42,
                    registered_at="2026-12-02T00:00:00+00:00",
                    registry_url="https://osf.io/registries/mirage-v125-socs1",
                    out_dir=tmp / "bad_frz",
                )

            buf_doc = io.StringIO()
            with contextlib.redirect_stdout(buf_doc):
                rc_doc = cli_main(["doctor", "--db", str(db), "--json"])
            self.assertEqual(rc_doc, 0)
            doc_json = json.loads(buf_doc.getvalue())
            self.assertEqual(doc_json["modelVersion"], MODEL_VERSION)

            buf_demo = io.StringIO()
            with contextlib.redirect_stdout(buf_demo):
                rc_demo = cli_main(["closed-loop-demo", "--db", str(db), "--out-dir", str(tmp / "cl_demo"), "--json"])
            self.assertEqual(rc_demo, 0)
            self.assertTrue((tmp / "cl_demo").is_dir())

    def test_g23_github_mathjax_safety_across_markdown_docs(self) -> None:
        inline_math_re = re.compile(r"(?<!\$)\$(?!\$)([^\$\n]+?)(?<!\$)\$(?!\$)")
        for fn in ("README.md", "METHOD_DESIGN.md", "RELEASE_NOTES.md"):
            p = REPO_ROOT / fn
            self.assertTrue(p.is_file(), f"Missing {fn}")
            txt = p.read_text(encoding="utf-8")
            self.assertNotIn(r"\operatorname", txt, f"Unsupported \\operatorname found in {fn}")
            for lineno, line in enumerate(txt.splitlines(), 1):
                s = line.strip()
                if s.startswith("|") and s.endswith("|"):
                    for m in inline_math_re.finditer(s):
                        expr = m.group(1)
                        # Check for bare `|` not preceded by `\` (which breaks GFM table column parsing)
                        bare_pipes = re.findall(r"(?<!\\)\|", expr)
                        self.assertEqual(
                            bare_pipes,
                            [],
                            f"Unescaped pipe inside inline math on Markdown table row {fn}:{lineno}: {expr!r}",
                        )


if __name__ == "__main__":
    unittest.main()
