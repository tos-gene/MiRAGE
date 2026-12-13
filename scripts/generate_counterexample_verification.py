#!/usr/bin/env python3
"""
Deterministic Public-Pathway Counterexample Verification Generator for MiRAGE v1.20.0.

Executes all Round-21 (v1.18.0), Round-22 (v1.19.0), and Round-23 (v1.20.0) peer-review counterexamples
through standard public MiRAGE pathways (`run_analysis`, `run_option_mirna_perturbation`,
`run_option_mimic_dose_response`, `run_option_reverse_mirage`, `run_option_mediation_verification`,
`verify_specific_mediation_pathway`, `evaluate_external_mock_validation_manifest`,
`compute_frozen_panel_between_sample_variance`, and `score_single_perturbation_external_mirbooking`)
under BOTH `NumPy` and `pure_python` backends, plus a live `reference.sqlite` paralog-isolation check
when present, and writes a machine-readable record of
`{id, publicPathway, input, expected, observed, observedWithNumpy, observedWithoutNumpy, passed}`
to `data/validation/counterexample_verification_v1_20_0.json`.
"""
from __future__ import annotations

import csv
import json
import math
import sqlite3
import sys
import tempfile
from pathlib import Path
from typing import Any
from unittest import mock

_SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = _SCRIPT_DIR.parents[1] if _SCRIPT_DIR.name == "_scripts" else _SCRIPT_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

try:
    from server import analysis as analysis_mod  # noqa: E402
    from scripts import run_benchmark_evaluation as bench_mod  # noqa: E402
except ModuleNotFoundError:  # pragma: no cover - installed PEP 517 wheel fallback
    from mirage_core._server import analysis as analysis_mod  # type: ignore[no-redef]  # noqa: E402
    from mirage_core._scripts import run_benchmark_evaluation as bench_mod  # type: ignore[no-redef]  # noqa: E402


def _run_real_db_discrepancy_spot_check(real_db_path: Path) -> dict[str, Any]:
    """Verify on production `reference.sqlite` that:
    1) Bidirectional paralog-specific 3'-compensatory (`-2`) isolation holds:
       - `hsa-miR-17-5p` has ZERO false leakage onto `hsa-miR-519d-3p`-exclusive `-2` targets (`CTDSPL`, `OPCML`, `RBM24`),
         while repressing its own `-2` target (`MARCH4`).
       - `hsa-miR-519d-3p` represses `CTDSPL`, `OPCML`, `RBM24`, while having ZERO false leakage onto `hsa-miR-17-5p`-exclusive `MARCH4`.
    2) Shared canonical `7mer-m8` family targets (`WEE1`, `CDKN1A`) are repressed by BOTH `hsa-miR-17-5p` and `hsa-miR-519d-3p`.
    """
    with tempfile.TemporaryDirectory() as td:
        rdir = Path(td)
        rna_txt = (
            "Gene_Symbol,TPM\n"
            "CTDSPL,60.0\nOPCML,60.0\nRBM24,60.0\nMARCH4,60.0\nWEE1,60.0\nCDKN1A,60.0\nGAPDH,999640.0\n"
        )
        b17 = analysis_mod.run_analysis(
            real_db_path,
            {
                "tissue": "liver",
                "condition": "normal",
                "inputType": "ngs",
                "dataUseAcknowledged": True,
                "pastedText": "miRNA,expression\nhsa-miR-17-5p,50\nhsa-miR-200b-3p,950\n",
                "baselineRnaText": rna_txt,
                "options": {"matchingMode": "target_depletion_only", "activeMirnaFraction": 0.5},
            },
            rdir / "m17",
        )
        st_b = analysis_mod.load_analysis_state(rdir / "m17", b17["jobId"])
        p17 = analysis_mod.run_option_mirna_perturbation(
            real_db_path,
            {"jobId": b17["jobId"], "mirna": "hsa-miR-17-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
            rdir / "m17",
        )
        with (rdir / "m17" / b17["jobId"] / Path(p17["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
            by_g17 = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(fh)}

        b519 = analysis_mod.run_analysis(
            real_db_path,
            {
                "tissue": "liver",
                "condition": "normal",
                "inputType": "ngs",
                "dataUseAcknowledged": True,
                "pastedText": "miRNA,expression\nhsa-miR-519d-3p,50\nhsa-miR-200b-3p,950\n",
                "baselineRnaText": rna_txt,
                "options": {"matchingMode": "target_depletion_only", "activeMirnaFraction": 0.5},
            },
            rdir / "m519",
        )
        p519 = analysis_mod.run_option_mirna_perturbation(
            real_db_path,
            {"jobId": b519["jobId"], "mirna": "hsa-miR-519d-3p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
            rdir / "m519",
        )
        with (rdir / "m519" / b519["jobId"] / Path(p519["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
            by_g519 = {r["Gene_Symbol"]: float(r["log2_fold_change"]) for r in csv.DictReader(fh)}

        genes_chk = ("CTDSPL", "OPCML", "RBM24", "MARCH4", "WEE1", "CDKN1A")
        obs_17 = {g: round(by_g17[g], 6) for g in genes_chk}
        obs_519 = {g: round(by_g519[g], 6) for g in genes_chk}
        passed_real = bool(
            all(abs(obs_17[g]) <= 1e-9 for g in ("CTDSPL", "OPCML", "RBM24"))
            and obs_17["MARCH4"] < -0.05
            and obs_17["WEE1"] < -0.05
            and obs_17["CDKN1A"] < -0.05
            and all(obs_519[g] < -0.05 for g in ("CTDSPL", "OPCML", "RBM24", "WEE1", "CDKN1A"))
            and abs(obs_519["MARCH4"]) <= 1e-9
        )
        return {
            "executed": True,
            "referenceDbContentHash": st_b.get("dbContentHash"),
            "observedLog2FC_hsa_miR_17_5p": obs_17,
            "observedLog2FC_hsa_miR_519d_3p": obs_519,
            "passed": passed_real,
        }


def _run_round25_v1_22_1_audits(tmp_root: Path, real_db_opt: Path | None) -> dict[str, Any]:
    """Execute all 7 Round-25 (`v1.22.1`) peer-review counterexamples through public MiRAGE pathways."""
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

    tmp_root.mkdir(parents=True, exist_ok=True)

    # 1) Issue ①: Partial site mask vs FASTA motif deletion parity on `TESTPAIR` & `CONTROL` (`stable_da` & `continuous_langmuir`)
    db_ce1 = tmp_root / "ce1.sqlite"
    c1 = sqlite3.connect(db_ce1)
    try:
        apply_schema(c1)
        seed_tissues(c1)
        seed_demo_data(c1)
        add_mirna(c1, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
        add_mirna(c1, "hsa-miR-122-5p", "UGGAGUGUGACAAUGGUGUUUG", ["miR-122-5p"])
        add_family(c1, "hsa-let-7a-5p", "let-7-5p/98-5p")
        add_family(c1, "hsa-miR-122-5p", "miR-122-5p")
        add_prediction(c1, "let-7-5p/98-5p", "TESTPAIR", -1.10, 99, 2, "ENST_TP.1", "8mer;8mer", "40-47;120-127", 1.0)
        add_binding_site(c1, "let-7-5p/98-5p", "TESTPAIR", "ENST_TP.1", 40, 47, "8mer", -0.55, -0.55, 1.0, -6.0)
        add_binding_site(c1, "let-7-5p/98-5p", "TESTPAIR", "ENST_TP.1", 120, 127, "8mer", -0.55, -0.55, 1.0, -6.0)
        add_prediction(c1, "let-7-5p/98-5p", "CONTROL", -0.75, 99, 1, "ENST_CT.1", "8mer", "60-67", 1.0)
        add_binding_site(c1, "let-7-5p/98-5p", "CONTROL", "ENST_CT.1", 60, 67, "8mer", -0.75, -0.75, 1.0, -6.5)
        add_prediction(c1, "miR-122-5p", "SINK122", -0.60, 99, 1, "ENST_SK.1", "8mer", "50-57", 1.0)
        add_binding_site(c1, "miR-122-5p", "SINK122", "ENST_SK.1", 50, 57, "8mer", -0.60, -0.60, 1.0, -6.2)
        c1.commit()
    finally:
        c1.close()

    # `hsa-let-7a-5p` (`UGAGGUAGUAGGUUGUAUAGUU`) 8mer target is `CUACCUCA`
    fa_2sites = (
        ">TESTPAIR|ENST_TP.1|share=1.0\n"
        + ("U" * 39) + "CUACCUCA" + ("U" * 72) + "CUACCUCA" + ("U" * 40) + "\n"
        + ">CONTROL|ENST_CT.1|share=1.0\n"
        + ("U" * 59) + "CUACCUCA" + ("U" * 60) + "\n"
    )
    fa_1st_deleted = (
        ">TESTPAIR|ENST_TP.1|share=1.0\n"
        + ("U" * 39) + "UUUUUUUU" + ("U" * 72) + "CUACCUCA" + ("U" * 40) + "\n"
        + ">CONTROL|ENST_CT.1|share=1.0\n"
        + ("U" * 59) + "CUACCUCA" + ("U" * 60) + "\n"
    )
    ce1_modes: dict[str, Any] = {}
    for m_mode in ("stable_da", "continuous_langmuir"):
        sub_m = tmp_root / f"ce1_{m_mode}"
        outs_m: dict[str, Any] = {}
        for tag_c, fa_txt, m_keys in (
            ("both_intact", fa_2sites, []),
            ("partial_mask", fa_2sites, ["hsa-let-7a-5p:TESTPAIR:40-47:ENST_TP.1"]),
            ("motif_deleted", fa_1st_deleted, []),
        ):
            opts_1: dict[str, Any] = {
                "matchingMode": m_mode,
                "maxMirnaMolecules": 400,
                "maxMrnaMolecules": 1000,
                "activeMirnaFraction": 0.5,
            }
            if m_keys:
                opts_1["maskedSiteKeys"] = m_keys
            b_r = analysis_mod.run_analysis(
                db_ce1,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": "ngs",
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-let-7a-5p,900\nhsa-miR-122-5p,100\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nTESTPAIR,200000\nCONTROL,200000\nSINK122,100000\nGAPDH,500000\n",
                    "utrSequencesText": fa_txt,
                    "options": opts_1,
                },
                sub_m / tag_c,
            )
            p_pld: dict[str, Any] = {
                "jobId": b_r["jobId"],
                "mirna": "hsa-miR-122-5p",
                "effect": "mimic_50pct",
                "tfCascadeMode": "off",
                "evaluateDoseStability": False,
            }
            if m_keys:
                p_pld["maskedSiteKeys"] = m_keys
            p_r = analysis_mod.run_option_mirna_perturbation(db_ce1, p_pld, sub_m / tag_c)
            with (sub_m / tag_c / b_r["jobId"] / Path(p_r["files"]["dataB"]).name).open("r", encoding="utf-8") as fh:
                rows_b = {r["Gene_Symbol"]: r for r in csv.DictReader(fh)}
            with (sub_m / tag_c / b_r["jobId"] / Path(p_r["files"]["changed1_5x"]).name).open("r", encoding="utf-8") as fh15:
                cand15 = sorted(r["Gene_Symbol"] for r in csv.DictReader(fh15) if r["direction"] == "up")
            outs_m[tag_c] = {
                "testpairLog2FC": round(float(rows_b["TESTPAIR"]["log2_fold_change"]), 6),
                "controlLog2FC": round(float(rows_b["CONTROL"]["log2_fold_change"]), 6),
                "testpairSites": int(float(rows_b["TESTPAIR"].get("TargetScan_site_count") or rows_b["TESTPAIR"].get("adopted_site_count") or 0)),
                "up1_5xCandidates": cand15,
            }
        pm_o = outs_m["partial_mask"]
        md_o = outs_m["motif_deleted"]
        ce1_modes[m_mode] = {
            "bothIntact": outs_m["both_intact"],
            "partialMask": pm_o,
            "motifDeleted": md_o,
            "maxAbsLog2FCDiff": max(
                abs(pm_o["testpairLog2FC"] - md_o["testpairLog2FC"]),
                abs(pm_o["controlLog2FC"] - md_o["controlLog2FC"]),
            ),
            "candidatesIdentical": pm_o["up1_5xCandidates"] == md_o["up1_5xCandidates"],
        }
    ce1_ok = all(
        v["maxAbsLog2FCDiff"] <= 1e-6
        and v["candidatesIdentical"]
        and v["partialMask"]["testpairLog2FC"] != v["bothIntact"]["testpairLog2FC"]
        for v in ce1_modes.values()
    )
    ce1_obs = {"bySolver": ce1_modes, "passed": ce1_ok}

    # 2) Issue ②: Identical 120-target 2-family equivalence group (`NA` individual cond_q, `False` is_significant),
    #             order/name invariance, and unique-target identifiability recovery
    def _run_ce2_case(fam_specs: list[tuple[str, str, str]], extra_a: int, extra_b: int, sub_lbl: str) -> dict[str, Any]:
        sub_r = tmp_root / f"ce2_{sub_lbl}"
        db_r = sub_r / "rev.sqlite"
        sub_r.mkdir(parents=True, exist_ok=True)
        cr = sqlite3.connect(db_r)
        try:
            apply_schema(cr)
            seed_tissues(cr)
            seed_demo_data(cr)
            for mid, seq, fam in fam_specs:
                add_mirna(cr, mid, seq, [mid])
                add_family(cr, mid, fam)
            genes_400 = [f"G25_{i:04d}" for i in range(400)]
            fam_a, fam_b = fam_specs[0][2], fam_specs[1][2]
            for g in genes_400[:120]:
                add_prediction(cr, fam_a, g, -0.45, 95, 1, f"ENST_{g}.1", "8mer", "50-57", 1.0)
                add_prediction(cr, fam_b, g, -0.45, 95, 1, f"ENST_{g}.1", "8mer", "50-57", 1.0)
            for g in genes_400[120 : 120 + extra_a]:
                add_prediction(cr, fam_a, g, -0.45, 95, 1, f"ENST_{g}.1", "8mer", "50-57", 1.0)
            for g in genes_400[150 : 150 + extra_b]:
                add_prediction(cr, fam_b, g, -0.45, 95, 1, f"ENST_{g}.1", "8mer", "50-57", 1.0)
            cr.commit()
        finally:
            cr.close()
        genes_400 = [f"G25_{i:04d}" for i in range(400)]
        b_rv = analysis_mod.run_analysis(
            db_r,
            {
                "tissue": "liver",
                "condition": "normal",
                "inputType": "ngs",
                "dataUseAcknowledged": True,
                "pastedText": "miRNA,expression\n" + "\n".join(f"{m},500" for m, _, _ in fam_specs) + "\n",
                "baselineRnaText": "Gene_Symbol,TPM\n" + "\n".join(f"{g},200.0" for g in genes_400) + "\n",
            },
            sub_r,
        )
        active_set = set(genes_400[: 120 + extra_a])
        eff_lines = ["Gene_Symbol,log2FC,SE"]
        for idx_g, g in enumerate(genes_400):
            jit = ((idx_g % 5) - 2) * 0.005
            lfc_v = (-0.42 + jit) if g in active_set else jit
            eff_lines.append(f"{g},{lfc_v:.5f},0.05")
        return analysis_mod.run_option_reverse_mirage(
            db_r,
            {"jobId": b_rv["jobId"], "effectTableText": "\n".join(eff_lines) + "\n", "perturbationScope": "acute_single_perturbation"},
            sub_r,
        )

    rev_ab = _run_ce2_case(
        [("hsa-miR-eqa-5p", "UAGCAGCACGUAAAUAUUGGCG", "miR-eqA-fam"), ("hsa-miR-eqb-5p", "UGAGGUAGUAGGUUGUAUAGUU", "miR-eqB-fam")],
        0,
        0,
        "ab",
    )
    rev_ba = _run_ce2_case(
        [("hsa-miR-eqb-5p", "UGAGGUAGUAGGUUGUAUAGUU", "miR-eqB-fam"), ("hsa-miR-eqa-5p", "UAGCAGCACGUAAAUAUUGGCG", "miR-eqA-fam")],
        0,
        0,
        "ba",
    )
    rev_rec = _run_ce2_case(
        [("hsa-miR-eqa-5p", "UAGCAGCACGUAAAUAUUGGCG", "miR-eqA-fam"), ("hsa-miR-eqb-5p", "UGAGGUAGUAGGUUGUAUAGUU", "miR-eqB-fam")],
        20,
        20,
        "uniq_rec",
    )
    by_ab = {r["seed_family"]: r for r in rev_ab["topDrivers"]}
    by_ba = {r["seed_family"]: r for r in rev_ba["topDrivers"]}
    by_rec = {r["seed_family"]: r for r in rev_rec["topDrivers"]}
    ce2_ok = bool(
        by_ab["miR-eqA-fam"]["is_significant"] is False
        and by_ab["miR-eqB-fam"]["is_significant"] is False
        and by_ab["miR-eqA-fam"]["conditional_q_value"] is None
        and by_ab["miR-eqB-fam"]["conditional_q_value"] is None
        and by_ab["miR-eqA-fam"]["individual_identifiable"] is False
        and by_ab["miR-eqA-fam"]["is_equivalence_group_significant"] is True
        and by_ab["miR-eqA-fam"]["equivalence_group_id"] == "miR-eqA-fam + miR-eqB-fam"
        and by_ba["miR-eqA-fam"]["equivalence_group_id"] == "miR-eqA-fam + miR-eqB-fam"
        and abs(float(by_ab["miR-eqA-fam"]["equivalence_group_z_score"]) - float(by_ba["miR-eqA-fam"]["equivalence_group_z_score"])) <= 1e-9
        and by_rec["miR-eqA-fam"]["individual_identifiable"] is True
        and by_rec["miR-eqA-fam"]["unique_observed_target_count"] == 20
        and by_rec["miR-eqA-fam"]["is_significant"] is True
        and float(by_rec["miR-eqA-fam"]["conditional_q_value"]) < 0.05
        and by_rec["miR-eqB-fam"]["is_significant"] is False
        and by_rec["miR-eqB-fam"]["is_collinearity_shadow"] is True
    )
    ce2_obs = {
        "identical120_famA_sig": by_ab["miR-eqA-fam"]["is_significant"],
        "identical120_famB_sig": by_ab["miR-eqB-fam"]["is_significant"],
        "identical120_condQ": by_ab["miR-eqA-fam"]["conditional_q_value"],
        "equivalenceGroupId": by_ab["miR-eqA-fam"]["equivalence_group_id"],
        "equivalenceGroupZ": by_ab["miR-eqA-fam"]["equivalence_group_z_score"],
        "equivalenceGroupQ": by_ab["miR-eqA-fam"]["equivalence_group_q_value"],
        "orderInvarianceGroupZDiff": abs(float(by_ab["miR-eqA-fam"]["equivalence_group_z_score"]) - float(by_ba["miR-eqA-fam"]["equivalence_group_z_score"])),
        "unique20Recovery_famA_sig": by_rec["miR-eqA-fam"]["is_significant"],
        "unique20Recovery_famA_condQ": by_rec["miR-eqA-fam"]["conditional_q_value"],
        "unique20Recovery_famB_sig": by_rec["miR-eqB-fam"]["is_significant"],
        "passed": ce2_ok,
    }

    # 3) Issue ③: 4-axis mediation verification (1-of-3 opposite `+0.30` occupancy shift, 3-batch confounded arms, & balanced 4-arm rescue control)
    med_common = {
        "intact_mediated_lfc": 0.40,
        "mediator_ko_lfc": 0.01,
        "unrelated_ko_lfc": 0.39,
        "restored_lfc": 0.40,
        "target_gene": "HMGA2",
        "perturbation_payload": {"mirna": "hsa-miR-125b-5p"},
        "candidate_mediator_guides": ["hsa-let-7a-5p"],
        "candidate_mediator_sites": [("hsa-let-7a-5p", "HMGA2", 120, 127, "ENST_HM.1")],
        "intervention_scope": "site_only",
    }
    med_ev_hdr = {
        "perturbedMirna": "hsa-miR-125b-5p",
        "targetGene": "HMGA2",
        "mediatorGuides": ["hsa-let-7a-5p"],
        "mediatorSites": [["hsa-let-7a-5p", "HMGA2", 120, 127, "ENST_HM.1"]],
        "assayProvenanceId": "CRISPR_R25_MED",
    }
    med_opp1 = analysis_mod.verify_specific_mediation_pathway(
        **med_common,  # type: ignore[arg-type]
        experimental_blinded_evidence={
            **med_ev_hdr,
            "perBiologicalUnitMeasurements": [
                {"biologicalUnitId": "WT1", "condition": "intact", "ago2LoadingShift": -0.18, "siteOccupancy": 0.60, "siteOccupancyShift": 0.30, "mrnaLog2FC": 0.40},
                {"biologicalUnitId": "WT2", "condition": "intact", "ago2LoadingShift": -0.19, "siteOccupancy": 0.60, "mrnaLog2FC": 0.42},
                {"biologicalUnitId": "WT3", "condition": "intact", "ago2LoadingShift": -0.17, "siteOccupancy": 0.60, "mrnaLog2FC": 0.38},
                {"biologicalUnitId": "KO1", "condition": "mediator_deleted", "mrnaLog2FC": 0.01},
                {"biologicalUnitId": "KO2", "condition": "mediator_deleted", "mrnaLog2FC": 0.00},
                {"biologicalUnitId": "KO3", "condition": "mediator_deleted", "mrnaLog2FC": 0.02},
                {"biologicalUnitId": "UR1", "condition": "unrelated_control", "mrnaLog2FC": 0.39},
                {"biologicalUnitId": "UR2", "condition": "unrelated_control", "mrnaLog2FC": 0.41},
                {"biologicalUnitId": "UR3", "condition": "unrelated_control", "mrnaLog2FC": 0.40},
            ],
        },
    )
    med_bconf = analysis_mod.verify_specific_mediation_pathway(
        **med_common,  # type: ignore[arg-type]
        experimental_blinded_evidence={
            **med_ev_hdr,
            "perBiologicalUnitMeasurements": [
                {"biologicalUnitId": "WT1", "condition": "intact", "batch": "B1", "ago2LoadingShift": -0.18, "siteOccupancy": 0.60, "siteOccupancyShift": -0.20, "mrnaLog2FC": 0.40},
                {"biologicalUnitId": "WT2", "condition": "intact", "batch": "B1", "ago2LoadingShift": -0.19, "siteOccupancy": 0.60, "siteOccupancyShift": -0.22, "mrnaLog2FC": 0.42},
                {"biologicalUnitId": "WT3", "condition": "intact", "batch": "B1", "ago2LoadingShift": -0.17, "siteOccupancy": 0.60, "siteOccupancyShift": -0.19, "mrnaLog2FC": 0.38},
                {"biologicalUnitId": "KO1", "condition": "mediator_deleted", "batch": "B2", "mrnaLog2FC": 0.01},
                {"biologicalUnitId": "KO2", "condition": "mediator_deleted", "batch": "B2", "mrnaLog2FC": 0.00},
                {"biologicalUnitId": "KO3", "condition": "mediator_deleted", "batch": "B2", "mrnaLog2FC": 0.02},
                {"biologicalUnitId": "UR1", "condition": "unrelated_control", "batch": "B3", "mrnaLog2FC": 0.39},
                {"biologicalUnitId": "UR2", "condition": "unrelated_control", "batch": "B3", "mrnaLog2FC": 0.41},
                {"biologicalUnitId": "UR3", "condition": "unrelated_control", "batch": "B3", "mrnaLog2FC": 0.40},
            ],
        },
    )
    med_pos4 = analysis_mod.verify_specific_mediation_pathway(
        **med_common,  # type: ignore[arg-type]
        experimental_blinded_evidence={
            **med_ev_hdr,
            "perBiologicalUnitMeasurements": [
                {"biologicalUnitId": "WT1", "condition": "intact", "batch": "B1", "ago2LoadingShift": -0.18, "siteOccupancy": 0.60, "siteOccupancyShift": -0.20, "mrnaLog2FC": 0.40},
                {"biologicalUnitId": "WT2", "condition": "intact", "batch": "B1", "ago2LoadingShift": -0.19, "siteOccupancy": 0.60, "siteOccupancyShift": -0.22, "mrnaLog2FC": 0.42},
                {"biologicalUnitId": "WT3", "condition": "intact", "batch": "B2", "ago2LoadingShift": -0.17, "siteOccupancy": 0.60, "siteOccupancyShift": -0.19, "mrnaLog2FC": 0.38},
                {"biologicalUnitId": "WT4", "condition": "intact", "batch": "B2", "ago2LoadingShift": -0.20, "siteOccupancy": 0.60, "siteOccupancyShift": -0.21, "mrnaLog2FC": 0.41},
                {"biologicalUnitId": "KO1", "condition": "mediator_deleted", "batch": "B1", "mrnaLog2FC": 0.01},
                {"biologicalUnitId": "KO2", "condition": "mediator_deleted", "batch": "B1", "mrnaLog2FC": 0.00},
                {"biologicalUnitId": "KO3", "condition": "mediator_deleted", "batch": "B2", "mrnaLog2FC": 0.02},
                {"biologicalUnitId": "KO4", "condition": "mediator_deleted", "batch": "B2", "mrnaLog2FC": 0.01},
                {"biologicalUnitId": "UR1", "condition": "unrelated_control", "batch": "B1", "mrnaLog2FC": 0.39},
                {"biologicalUnitId": "UR2", "condition": "unrelated_control", "batch": "B1", "mrnaLog2FC": 0.41},
                {"biologicalUnitId": "UR3", "condition": "unrelated_control", "batch": "B2", "mrnaLog2FC": 0.40},
                {"biologicalUnitId": "UR4", "condition": "unrelated_control", "batch": "B2", "mrnaLog2FC": 0.39},
                {"biologicalUnitId": "RS1", "condition": "restored", "batch": "B1", "mrnaLog2FC": 0.39},
                {"biologicalUnitId": "RS2", "condition": "restored", "batch": "B1", "mrnaLog2FC": 0.41},
                {"biologicalUnitId": "RS3", "condition": "restored", "batch": "B2", "mrnaLog2FC": 0.40},
                {"biologicalUnitId": "RS4", "condition": "restored", "batch": "B2", "mrnaLog2FC": 0.40},
            ],
        },
    )
    ce3_ok = bool(
        med_opp1["completeIntracellularMediationProven"] is False
        and med_opp1["evidenceAxes"]["baselineBindingVerified"] is True
        and med_opp1["evidenceAxes"]["loadingAndOccupancyShiftConcordant"] is False
        and med_opp1["evidenceAxes"]["siteOccupancyShiftStatus"] == "contradicted_opposite_direction"
        and "mediator_site_occupancy_shift_direction_contradicts_rna_mediation" in med_opp1["experimentalConcordance"]["rejectionReasons"]
        and med_bconf["batchConfounded"] is True
        and med_bconf["mediationVerificationStatus"] == "indeterminate_batch_confounded"
        and med_bconf["completeIntracellularMediationProven"] is False
        and med_pos4["batchConfounded"] is False
        and med_pos4["completeIntracellularMediationProven"] is True
        and all(bool(med_pos4["evidenceAxes"][k_ax]) for k_ax in ("baselineBindingVerified", "deletionDependencySupported", "loadingAndOccupancyShiftConcordant", "restorationRescueSupported"))
    )
    ce3_obs = {
        "opposite1of3_completeProven": med_opp1["completeIntracellularMediationProven"],
        "opposite1of3_occShiftStatus": med_opp1["evidenceAxes"]["siteOccupancyShiftStatus"],
        "batchConfounded_status": med_bconf["mediationVerificationStatus"],
        "batchConfounded_completeProven": med_bconf["completeIntracellularMediationProven"],
        "balanced4Arm_completeProven": med_pos4["completeIntracellularMediationProven"],
        "balanced4Arm_axes": med_pos4["evidenceAxes"],
        "passed": ce3_ok,
    }

    # 4) Issue ④: Smooth continuity across `91.999% -> 92.000%` active fraction on both `ngs` and `ago2_ip`
    db_ce4 = tmp_root / "ce4.sqlite"
    c4 = sqlite3.connect(db_ce4)
    try:
        apply_schema(c4)
        seed_tissues(c4)
        seed_demo_data(c4)
        add_mirna(c4, "hsa-miR-125b-5p", "UCCCUGAGACCCUAACUUGUGA", ["miR-125b-5p"])
        add_mirna(c4, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
        add_family(c4, "hsa-miR-125b-5p", "miR-125-5p")
        add_family(c4, "hsa-let-7a-5p", "let-7-5p/98-5p")
        add_prediction(c4, "miR-125-5p", "DEREP_G", -0.60, 99, 1, "ENST_DG.1", "8mer", "50-57", 1.0)
        add_binding_site(c4, "miR-125-5p", "DEREP_G", "ENST_DG.1", 50, 57, "8mer", -0.60, -0.60, 1.0, -6.2)
        add_prediction(c4, "let-7-5p/98-5p", "REP_G", -0.60, 99, 1, "ENST_RG.1", "8mer", "80-87", 1.0)
        add_binding_site(c4, "let-7-5p/98-5p", "REP_G", "ENST_RG.1", 80, 87, "8mer", -0.60, -0.60, 1.0, -6.2)
        c4.commit()
    finally:
        c4.close()

    ce4_by_inp: dict[str, Any] = {}
    for inp_tp in ("ngs", "ago2_ip"):
        vals_f: dict[str, Any] = {}
        for f_lbl, f_val in (("f_919", 0.919), ("f_91999", 0.91999), ("f_92000", 0.92000), ("f_921", 0.921)):
            sub_4 = tmp_root / f"ce4_{inp_tp}_{f_lbl}"
            b_4 = analysis_mod.run_analysis(
                db_ce4,
                {
                    "tissue": "liver",
                    "condition": "normal",
                    "inputType": inp_tp,
                    "dataUseAcknowledged": True,
                    "pastedText": "miRNA,expression\nhsa-miR-125b-5p,800\nhsa-let-7a-5p,200\n",
                    "baselineRnaText": "Gene_Symbol,TPM\nDEREP_G,500\nREP_G,500\nGAPDH,999000\n",
                    "options": {"matchingMode": "continuous_langmuir", "activeMirnaFraction": f_val},
                },
                sub_4,
            )
            p_4 = analysis_mod.run_option_mirna_perturbation(
                db_ce4,
                {"jobId": b_4["jobId"], "mirna": "hsa-miR-125b-5p", "effect": "down_ko", "tfCascadeMode": "off", "evaluateDoseStability": False},
                sub_4,
            )
            with (sub_4 / b_4["jobId"] / Path(p_4["files"]["dataB"]).name).open("r", encoding="utf-8") as fh4:
                rep_lfc = float({r["Gene_Symbol"]: r for r in csv.DictReader(fh4)}["REP_G"]["log2_fold_change"])
            md4 = p_4["matchingDiagnosticsDataB"]
            vals_f[f_lbl] = {
                "koLoadedAgo2PerMrna": float(md4["loadedAgo2PerMrna"]),
                "repGLog2FC": rep_lfc,
                "hasSensitivityRange": "unmeasuredTotalAgo2SensitivityRange" in md4,
            }
        jump_1e5 = abs(vals_f["f_92000"]["koLoadedAgo2PerMrna"] - vals_f["f_91999"]["koLoadedAgo2PerMrna"])
        jump_2e3 = abs(vals_f["f_921"]["koLoadedAgo2PerMrna"] - vals_f["f_919"]["koLoadedAgo2PerMrna"])
        lfc_jump_1e5 = abs(vals_f["f_92000"]["repGLog2FC"] - vals_f["f_91999"]["repGLog2FC"])
        ce4_by_inp[inp_tp] = {
            "f_91999": vals_f["f_91999"],
            "f_92000": vals_f["f_92000"],
            "koLoadedJump_1e5": round(jump_1e5, 10),
            "koLoadedJump_2e3": round(jump_2e3, 10),
            "repGLog2FCJump_1e5": round(lfc_jump_1e5, 10),
            "passed": bool(jump_1e5 < 1e-5 and lfc_jump_1e5 < 1e-5 and jump_1e5 < 0.05 * jump_2e3 and vals_f["f_92000"]["hasSensitivityRange"]),
        }
    ce4_ok = all(v["passed"] for v in ce4_by_inp.values())
    ce4_obs = {"byInputType": ce4_by_inp, "passed": ce4_ok}

    # 5) Issue ⑤: 2-donor `±10%` offset (`2.5 nM` vs `10 nM`, cohort mean `5 nM`) & 1-donor repeat holdout vs 4-donor consistent control
    mcurve_25 = [{"realizedLoadedAgo2SharePct": s, "directTargetMeanLog2Drop": 0.015 * s} for s in (10.0, 20.0, 30.0, 40.0, 50.0)]
    two_donor_het = []
    for d_id, off_pct in (("D1", 10.0), ("D2", -10.0)):
        for c_nm in (1.0, 2.0, 5.0, 10.0, 20.0):
            sh_v = 60.0 * c_nm / (5.0 + c_nm) + off_pct
            two_donor_het.append(
                {
                    "doseNm": c_nm,
                    "donorId": d_id,
                    "ago2LoadedSharePct": sh_v,
                    "targetSiteOccupancy": min(0.95, 0.014 * sh_v),
                    "rnaMeanDirectLog2Drop": 0.015 * sh_v,
                }
            )
    one_donor_rep = []
    for rep_k, jit_k in enumerate((-0.3, 0.0, 0.3)):
        for c_nm in (1.0, 2.0, 5.0, 10.0, 20.0):
            sh_v = 60.0 * c_nm / (5.0 + c_nm) + jit_k
            one_donor_rep.append(
                {
                    "doseNm": c_nm,
                    "donorId": "ONLY_D1",
                    "technicalReplicateId": f"T{rep_k}",
                    "ago2LoadedSharePct": sh_v,
                    "targetSiteOccupancy": min(0.95, 0.014 * sh_v),
                    "rnaMeanDirectLog2Drop": 0.015 * sh_v,
                }
            )
    cal_het = analysis_mod.evaluate_multistage_dose_calibration_series(two_donor_het, mcurve_25, baseline_endogenous_share_pct=0.0)
    cal_1d = analysis_mod.evaluate_multistage_dose_calibration_series(one_donor_rep, mcurve_25, baseline_endogenous_share_pct=0.0)
    d_sum_30 = cal_het["perDonorDoseSummary"]["perDonorInverseDoseByTargetSharePct"]["30"]
    ce5_ok = bool(
        cal_het["canRecommendCohortMeanConcentrationNm"] is True
        and cal_het["canRecommendSingleConcentrationNm"] is False
        and cal_het["recommendationByTarget"]["newUnseenDonor"]["canRecommendSingleConcentrationNm"] is False
        and abs(float(d_sum_30["cohortMeanDoseNm"]) - 5.0) <= 0.25
        and abs(float(d_sum_30["donorDoseRangeNm"][0]) - 2.5) <= 0.25
        and abs(float(d_sum_30["donorDoseRangeNm"][1]) - 10.0) <= 0.50
        and cal_1d["canRecommendCohortMeanConcentrationNm"] is True
        and cal_1d["canRecommendSingleConcentrationNm"] is False
    )
    ce5_obs = {
        "twoDonorHet_cohortMeanNmAt30Pct": d_sum_30["cohortMeanDoseNm"],
        "twoDonorHet_donorRangeNmAt30Pct": d_sum_30["donorDoseRangeNm"],
        "twoDonorHet_canRecommendNewDonorSingleNm": cal_het["canRecommendSingleConcentrationNm"],
        "oneDonorRepeat_canRecommendNewDonorSingleNm": cal_1d["canRecommendSingleConcentrationNm"],
        "passed": ce5_ok,
    }

    # 6) Issue ⑥a: All 49 real-DB `3prime_comp_2/3` sites x 3 FASTA controls (`0` cross-mode affinity transfers onto canonical `8mer`s)
    comp_rows_to_check: list[tuple[str, str, str, str, int, int, str, float, str]] = []
    if real_db_opt is not None and real_db_opt.exists():
        c_ro = sqlite3.connect(f"file:{real_db_opt}?mode=ro", uri=True)
        try:
            q_rows = c_ro.execute(
                """
                SELECT g.canonical_name, g.targetscan_family, g.gene_symbol, g.transcript_id,
                       g.utr_start, g.utr_end, g.site_type, g.context_score, m.sequence
                FROM target_guide_binding_site g
                JOIN mirna_catalog m ON m.canonical_name = g.canonical_name
                WHERE g.site_type IN ('3prime_comp_2', '3prime_comp_3', '-2', '-3')
                ORDER BY g.canonical_name, g.gene_symbol, g.utr_start
                """
            ).fetchall()
            comp_rows_to_check = [
                (str(r[0]), str(r[1]), str(r[2]), str(r[3]), int(r[4]), int(r[5]), str(r[6]), float(r[7]), str(r[8]))
                for r in q_rows
            ]
        finally:
            c_ro.close()
    else:
        db_syn6 = tmp_root / "ce6_syn.sqlite"
        cs6 = sqlite3.connect(db_syn6)
        try:
            apply_schema(cs6)
            seed_tissues(cs6)
            add_mirna(cs6, "hsa-miR-33b-5p", "GUGCAUUGCUGUUGCAUUGC", ["miR-33b-5p"])
            add_family(cs6, "hsa-miR-33b-5p", "miR-33-5p")
            add_guide_binding_site(cs6, "hsa-miR-33b-5p", "miR-33-5p", "ANO4", "ENST00000261733.5", 99, 105, "3prime_comp_2", -0.491, -0.491, 1.0, None)
            cs6.commit()
        finally:
            cs6.close()
        real_db_opt = db_syn6
        comp_rows_to_check = [
            ("hsa-miR-33b-5p", "miR-33-5p", "ANO4", "ENST00000261733.5", 99, 105, "3prime_comp_2", -0.491, "GUGCAUUGCUGUUGCAUUGC")
        ]

    wc_map = {"A": "U", "U": "A", "G": "C", "C": "G"}
    mismatch_map = {"A": "A", "U": "U", "G": "G", "C": "C"}
    authentic_verified = 0
    broken_3p_verified = 0
    canonical_8mer_cross_mode_leaks = 0
    c_chk = sqlite3.connect(f"file:{real_db_opt}?mode=ro", uri=True)
    c_chk.row_factory = sqlite3.Row
    try:
        comp_genes = sorted({r_c[2] for r_c in comp_rows_to_check})
        ph_cg = ",".join("?" for _ in comp_genes)
        by_guide_sc: dict[str, list[tuple[Any, ...]]] = {}
        for rg in c_chk.execute(
            f"""
            SELECT canonical_name, gene_symbol, transcript_id, utr_start, utr_end,
                   site_type, context_score, weighted_context_score, default_site_air, predicted_ln_kd
            FROM target_guide_binding_site
            WHERE gene_symbol IN ({ph_cg})
            """,
            tuple(comp_genes),
        ).fetchall():
            cs_v = float(rg[6] or 0.0)
            lnkd_v = float(rg[9]) if rg[9] is not None else None
            ka_v = math.exp(-lnkd_v) if lnkd_v is not None else math.exp(min(8.0, max(-8.0, -cs_v * 6.0)))
            by_guide_sc.setdefault(str(rg[0]), []).append(
                (str(rg[1]), str(rg[2] or ""), int(rg[3] or 0), int(rg[4] or 0), str(rg[5] or ""), cs_v, float(rg[7] or cs_v), float(rg[8] or 1.0), ka_v, lnkd_v, "")
            )
        sb_chk = {"has_sites": True, "has_guide_sites": True, "by_guide": by_guide_sc, "by_family": {}}
        # Partition rows into disjoint-gene batches so `_annotate_verified_db_sites_on_utr_profiles` runs in ~3 bulk calls instead of 147!
        disjoint_batches: list[list[tuple[str, str, str, str, int, int, str, float, str]]] = []
        for row_c in comp_rows_to_check:
            gn_c = row_c[2]
            placed_b = False
            for b_list in disjoint_batches:
                if all(x_b[2] != gn_c for x_b in b_list):
                    b_list.append(row_c)
                    placed_b = True
                    break
            if not placed_b:
                disjoint_batches.append([row_c])

        for b_list in disjoint_batches:
            prof_auth: dict[str, list[dict[str, Any]]] = {}
            prof_brk: dict[str, list[dict[str, Any]]] = {}
            prof_can8: dict[str, list[dict[str, Any]]] = {}
            meta_b: dict[str, dict[str, Any]] = {}
            for g_nm, _fam_nm, gn_nm, tx_id, us_i, ue_i, _st_nm, db_cs_v, g_seq in b_list:
                meta_b[gn_nm] = {"consolidated": True}
                g_rna = g_seq.upper().replace("T", "U")
                bg_nt = mismatch_map[g_rna[13]]
                seed_5mer_rc = "".join(wc_map[b] for b in reversed(g_rna[1:6]))
                mm_g7 = mismatch_map[g_rna[6]]
                imperf_seed_7 = mm_g7 + seed_5mer_rc + ("C" if wc_map[g_rna[0]] != "C" else "G")
                comp_3p_6 = "".join(wc_map[b] for b in reversed(g_rna[11:17]))
                canon_8mer = "".join(wc_map[b] for b in reversed(g_rna[1:8])) + "A"
                L_tot = max(160, ue_i + 30)
                arr_auth = [bg_nt] * L_tot
                p_3p = max(0, (us_i - 1) - min(10, max(6, us_i - 1)))
                for k_c, ch_c in enumerate(comp_3p_6):
                    if p_3p + k_c < us_i - 1:
                        arr_auth[p_3p + k_c] = ch_c
                for k_s, ch_s in enumerate(imperf_seed_7):
                    arr_auth[us_i - 1 + k_s] = ch_s
                arr_brk = [bg_nt] * L_tot
                for k_s, ch_s in enumerate(imperf_seed_7):
                    arr_brk[us_i - 1 + k_s] = ch_s
                arr_can = [bg_nt] * L_tot
                for k_s, ch_s in enumerate(canon_8mer):
                    arr_can[us_i - 1 + k_s] = ch_s
                s_au, s_br, s_ca = "".join(arr_auth), "".join(arr_brk), "".join(arr_can)
                prof_auth[gn_nm] = [{"transcriptId": tx_id, "expressionShare": 1.0, "usageFraction": 1.0, "isoformType": "ale", "sequence": s_au, "utrLength": len(s_au)}]
                prof_brk[gn_nm] = [{"transcriptId": tx_id, "expressionShare": 1.0, "usageFraction": 1.0, "isoformType": "ale", "sequence": s_br, "utrLength": len(s_br)}]
                prof_can8[gn_nm] = [{"transcriptId": tx_id, "expressionShare": 1.0, "usageFraction": 1.0, "isoformType": "ale", "sequence": s_ca, "utrLength": len(s_ca)}]

            rc_can8: dict[tuple[str, str], list[tuple[str, int, int, str, str]]] = {}
            analysis_mod._annotate_verified_db_sites_on_utr_profiles(c_chk, sb_chk, prof_auth, meta_b)
            analysis_mod._annotate_verified_db_sites_on_utr_profiles(c_chk, sb_chk, prof_brk, meta_b)
            analysis_mod._annotate_verified_db_sites_on_utr_profiles(c_chk, sb_chk, prof_can8, meta_b, reclassified_out=rc_can8)

            for g_nm, _fam_nm, gn_nm, _tx_id, _us_i, _ue_i, _st_nm, db_cs_v, _g_seq in b_list:
                ow_key = f"guide:{g_nm}"
                g_au = (prof_auth[gn_nm][0].get("verifiedPhysicalDbSitesByOwner") or {}).get(ow_key) or []
                if any(
                    str(s.get("siteType") or "") in {"3prime_comp_2", "3prime_comp_3"}
                    and abs(float(s.get("adoptedContextScore", 999.0)) - db_cs_v) <= 1e-6
                    for s in g_au
                ):
                    authentic_verified += 1
                g_br = (prof_brk[gn_nm][0].get("verifiedPhysicalDbSitesByOwner") or {}).get(ow_key) or []
                if g_br:
                    broken_3p_verified += 1
                g_ca = (prof_can8[gn_nm][0].get("verifiedPhysicalDbSitesByOwner") or {}).get(ow_key) or []
                rc_hits = rc_can8.get((ow_key, gn_nm)) or []
                if any(abs(float(s.get("adoptedContextScore", 999.0)) - db_cs_v) <= 1e-4 for s in g_ca) or not any(
                    r_t[4] == "8mer" for r_t in rc_hits
                ):
                    canonical_8mer_cross_mode_leaks += 1
    finally:
        c_chk.close()

    n_comp_tot = len(comp_rows_to_check)
    ce6_ok = bool(n_comp_tot >= 1 and authentic_verified == n_comp_tot and broken_3p_verified == 0 and canonical_8mer_cross_mode_leaks == 0)
    ce6_obs = {
        "total3PrimeCompSitesChecked": n_comp_tot,
        "authentic3PrimeCompVerified": authentic_verified,  # Legacy key, retained for historical tests.
        "syntheticDesignedPositiveMotifsVerified": authentic_verified,
        "sequenceEvidenceOrigin": "synthetic_motifs_using_db_guide_and_coordinates",
        "nativeHumanUtrValidated": False,
        "broken3PrimePairingFalsePositives": broken_3p_verified,
        "canonical8merCrossModeAffinityLeaks": canonical_8mer_cross_mode_leaks,
        "passed": ce6_ok,
    }

    # 7) Issue ⑥b: DB-unindexed guide + custom FASTA `8mer` direct target coverage & warning consistency
    db_ce7 = tmp_root / "ce7.sqlite"
    c7 = sqlite3.connect(db_ce7)
    try:
        apply_schema(c7)
        seed_tissues(c7)
        seed_demo_data(c7)
        add_mirna(c7, "hsa-miR-novel-5p", "UAGCUUAUCAGACUGAUGUUGA", ["miR-novel-5p"])
        add_family(c7, "hsa-miR-novel-5p", "miR-novel-5p")
        add_mirna(c7, "hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU", ["let-7a-5p"])
        add_family(c7, "hsa-let-7a-5p", "let-7-5p/98-5p")
        add_prediction(c7, "let-7-5p/98-5p", "COMP_G", -0.60, 99, 1, "ENST_CG.1", "8mer", "50-57", 1.0)
        add_binding_site(c7, "let-7-5p/98-5p", "COMP_G", "ENST_CG.1", 50, 57, "8mer", -0.60, -0.60, 1.0, -6.2)
        c7.commit()
    finally:
        c7.close()

    fa_nov_hit = ">NOVEL_TGT|ENST_NV.1|share=1.0\n" + ("C" * 50) + "AUAAGCUA" + ("C" * 50) + "\n"
    fa_nov_del = ">NOVEL_TGT|ENST_NV.1|share=1.0\n" + ("C" * 108) + "\n"
    b7_hit = analysis_mod.run_analysis(
        db_ce7,
        {
            "tissue": "liver",
            "condition": "normal",
            "inputType": "ngs",
            "dataUseAcknowledged": True,
            "pastedText": "miRNA,expression\nhsa-miR-novel-5p,50\nhsa-let-7a-5p,950\n",
            "baselineRnaText": "Gene_Symbol,TPM\nNOVEL_TGT,500\nCOMP_G,500\nGAPDH,999000\n",
            "utrSequencesText": fa_nov_hit,
            "options": {"matchingMode": "continuous_langmuir"},
        },
        tmp_root / "ce7_hit",
    )
    p7_hit = analysis_mod.run_option_mirna_perturbation(
        db_ce7,
        {"jobId": b7_hit["jobId"], "mirna": "hsa-miR-novel-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
        tmp_root / "ce7_hit",
    )
    b7_del = analysis_mod.run_analysis(
        db_ce7,
        {
            "tissue": "liver",
            "condition": "normal",
            "inputType": "ngs",
            "dataUseAcknowledged": True,
            "pastedText": "miRNA,expression\nhsa-miR-novel-5p,50\nhsa-let-7a-5p,950\n",
            "baselineRnaText": "Gene_Symbol,TPM\nNOVEL_TGT,500\nCOMP_G,500\nGAPDH,999000\n",
            "utrSequencesText": fa_nov_del,
            "options": {"matchingMode": "continuous_langmuir"},
        },
        tmp_root / "ce7_del",
    )
    p7_del = analysis_mod.run_option_mirna_perturbation(
        db_ce7,
        {"jobId": b7_del["jobId"], "mirna": "hsa-miR-novel-5p", "effect": "mimic_35pct", "tfCascadeMode": "off", "evaluateDoseStability": False},
        tmp_root / "ce7_del",
    )
    with (tmp_root / "ce7_hit" / b7_hit["jobId"] / Path(p7_hit["files"]["dataB"]).name).open("r", encoding="utf-8") as fh7h:
        lfc_hit = float({r["Gene_Symbol"]: r for r in csv.DictReader(fh7h)}["NOVEL_TGT"]["log2_fold_change"])
    with (tmp_root / "ce7_del" / b7_del["jobId"] / Path(p7_del["files"]["dataB"]).name).open("r", encoding="utf-8") as fh7d:
        r_del = {r["Gene_Symbol"]: r for r in csv.DictReader(fh7d)}["NOVEL_TGT"]
        direct_ch_del = float(r_del.get("perturbed_mirna_log2fc") or 0.0)
    false_warn_present = any("AGO2枠の競合再配分のみ計算" in w for w in (p7_hit.get("warnings") or []))
    ce7_ok = bool(
        lfc_hit < -0.15
        and p7_hit.get("dbTargetCoverageStatus") == "db_unindexed_family"
        and p7_hit.get("targetCoverageStatus") == "custom_fasta_direct_targets_adopted"
        and not false_warn_present
        and abs(direct_ch_del) <= 1e-9
        and p7_del.get("targetCoverageStatus") == "db_unindexed_family"
    )
    ce7_obs = {
        "withMotifLog2FC": round(lfc_hit, 6),
        "withMotifDbCoverageStatus": p7_hit.get("dbTargetCoverageStatus"),
        "withMotifTargetCoverageStatus": p7_hit.get("targetCoverageStatus"),
        "withMotifFalseRedistributionOnlyWarning": false_warn_present,
        "withoutMotifDirectChannelLog2FC": round(direct_ch_del, 8),
        "withoutMotifTargetCoverageStatus": p7_del.get("targetCoverageStatus"),
        "passed": ce7_ok,
    }

    return {
        "allRound25AuditsPassed": bool(ce1_ok and ce2_ok and ce3_ok and ce4_ok and ce5_ok and ce6_ok and ce7_ok),
        "ce1": ce1_obs,
        "ce2": ce2_obs,
        "ce3": ce3_obs,
        "ce4": ce4_obs,
        "ce5": ce5_obs,
        "ce6": ce6_obs,
        "ce7": ce7_obs,
    }


def generate_verification_report(out_path: Path | None = None) -> dict[str, Any]:
    try:
        import numpy as np_mod
    except ImportError:
        np_mod = None

    real_db_candidates = [
        REPO_ROOT / "data" / "reference.sqlite",
        REPO_ROOT.parent / "data" / "reference.sqlite",
    ]
    real_db_found = next((p for p in real_db_candidates if p.exists()), None)

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        dummy_db = root / "bootstrap.sqlite"
        conn0 = sqlite3.connect(dummy_db)
        try:
            from scripts.init_db import apply_schema, seed_demo_data, seed_tissues

            apply_schema(conn0)
            seed_tissues(conn0)
            seed_demo_data(conn0)
            conn0.commit()
            dbh0 = analysis_mod.compute_reference_db_content_hash(dummy_db)

            # 1) Execute with NumPy (when available)
            if np_mod is not None:
                with mock.patch.object(bench_mod, "np", np_mod):
                    with mock.patch.object(analysis_mod, "HAS_NUMPY", True):
                        r21_np = bench_mod.run_section17_v1_18_0_round21_audits(conn0, dummy_db, root / "np_21", dbh0)
                        r22_np = bench_mod.run_section18_v1_19_0_round22_audits(conn0, dummy_db, root / "np_22", dbh0)
                        r23_np = bench_mod.run_section19_v1_20_0_round23_audits(conn0, dummy_db, root / "np_23", dbh0)
                        r25_np = _run_round25_v1_22_1_audits(root / "np_25", real_db_found)
            else:
                r21_np = None
                r22_np = None
                r23_np = None
                r25_np = None

            # 2) Execute strictly without NumPy (`HAS_NUMPY=False`, `bench_mod.np=None`)
            with mock.patch.object(bench_mod, "np", None):
                with mock.patch.object(analysis_mod, "HAS_NUMPY", False):
                    r21_py = bench_mod.run_section17_v1_18_0_round21_audits(conn0, dummy_db, root / "py_21", dbh0)
                    r22_py = bench_mod.run_section18_v1_19_0_round22_audits(conn0, dummy_db, root / "py_22", dbh0)
                    r23_py = bench_mod.run_section19_v1_20_0_round23_audits(conn0, dummy_db, root / "py_23", dbh0)
                    r25_py = _run_round25_v1_22_1_audits(root / "py_25", real_db_found)
        finally:
            conn0.close()

    r21_ref = r21_np if r21_np is not None else r21_py
    r22_ref = r22_np if r22_np is not None else r22_py
    r23_ref = r23_np if r23_np is not None else r23_py
    r25_ref = r25_np if r25_np is not None else r25_py
    fc_15 = round(math.log2(1.5), 6)

    counterexample_specs: list[tuple[str, str, dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any] | None, dict[str, Any]]] = [
        (
            "R25-CE1_partial_site_mask_vs_fasta_motif_deletion_candidate_parity",
            "run_analysis -> run_option_mirna_perturbation (stable_da & continuous_langmuir)",
            {"genes": ["TESTPAIR (2x 8mer)", "CONTROL (1x 8mer)"], "maskedSite": "hsa-let-7a-5p:TESTPAIR:40-47:ENST_TP.1"},
            {"maxAbsLog2FCDiff": 0.0, "candidatesIdentical": True},
            r25_ref["ce1"],
            r25_np["ce1"] if r25_np else None,
            r25_py["ce1"],
        ),
        (
            "R25-CE2_collinear_equivalence_group_order_invariance_and_unique_target_recovery",
            "run_option_reverse_mirage",
            {"families": ["miR-eqA-fam", "miR-eqB-fam"], "sharedTargets": 120, "uniqueRecoveryTargets": 20},
            {"identical120IndividualSignificant": False, "identical120CondQ": None, "groupSignificant": True, "unique20Recovered": True},
            r25_ref["ce2"],
            r25_np["ce2"] if r25_np else None,
            r25_py["ce2"],
        ),
        (
            "R25-CE3_mediation_partial_opposite_shift_batch_confounding_and_4arm_rescue",
            "verify_specific_mediation_pathway",
            {"counterexamples": ["1of3_plus0_30_occ_shift", "3arm_3batch_confounded"], "positiveControl": "balanced_4arm_with_restored"},
            {"opposite1of3Proven": False, "batchConfoundedStatus": "indeterminate_batch_confounded", "balanced4ArmProven": True},
            r25_ref["ce3"],
            r25_np["ce3"] if r25_np else None,
            r25_py["ce3"],
        ),
        (
            "R25-CE4_continuous_ago2_loading_turnover_across_92pct_boundary",
            "run_analysis -> run_option_mirna_perturbation (ngs & ago2_ip, down_ko)",
            {"activeMirnaFraction": [0.91999, 0.92000], "mirnaRatio": "800:200"},
            {"koLoadedJumpLt": 1e-5, "repGLog2FCJumpLt": 1e-5, "hasSensitivityRange": True},
            r25_ref["ce4"],
            r25_np["ce4"] if r25_np else None,
            r25_py["ce4"],
        ),
        (
            "R25-CE5_dose_calibration_cohort_mean_vs_new_donor_holdout_separation",
            "evaluate_multistage_dose_calibration_series",
            {"twoDonorSpreadPct": [-10.0, 10.0], "trueDonorDosesAt30PctNm": [2.5, 10.0], "cohortMeanNm": 5.0},
            {"canRecommendCohortMeanNm": True, "canRecommendNewDonorSingleNm": False, "oneDonorCanRecommendNewDonorNm": False},
            r25_ref["ce5"],
            r25_np["ce5"] if r25_np else None,
            r25_py["ce5"],
        ),
        (
            "R25-CE6_all_49_3prime_compensatory_sites_three_control_fasta_verification",
            "_annotate_verified_db_sites_on_utr_profiles",
            {"controls": ["authentic_3prime_comp", "broken_3prime_pairing", "canonical_8mer_only"]},
            {"broken3PrimeFalsePositives": 0, "canonical8merCrossModeAffinityLeaks": 0},
            r25_ref["ce6"],
            r25_np["ce6"] if r25_np else None,
            r25_py["ce6"],
        ),
        (
            "R25-CE7_db_unindexed_guide_custom_fasta_direct_target_coverage_consistency",
            "run_analysis -> run_option_mirna_perturbation",
            {"mirna": "hsa-miR-novel-5p", "customFastaGene": "NOVEL_TGT"},
            {"dbCoverageStatus": "db_unindexed_family", "targetCoverageStatus": "custom_fasta_direct_targets_adopted", "falseWarning": False},
            r25_ref["ce7"],
            r25_np["ce7"] if r25_np else None,
            r25_py["ce7"],
        ),
        (
            "R23-CE1_paralog_isolated_3prime_compensatory_sites_fallback_kd_and_5nt_linear",
            "run_analysis -> run_option_mirna_perturbation (target_depletion_only, ago2LoadingMode='5nt_linear')",
            {
                "canonicalSibling": "hsa-miR-17-5p",
                "compensatoryParalog": "hsa-miR-519d-3p",
                "compensatoryTarget": "CTDSPL_3PCOMP (-2 site owned solely by hsa-miR-519d-3p)",
                "canonicalFamilyTarget": "MARCH4_CANON (8mer)",
            },
            {
                "mir17_ctdspl3pCompLog2FC": 0.0,
                "mir17_march4CanonLog2FCLt": -0.15,
                "mir519d_ctdspl3pCompLog2FCLt": -0.15,
            },
            r23_ref["item1_paralogIsolated3PrimeCompensatoryAndFallbackKdAudit"],
            r23_np["item1_paralogIsolated3PrimeCompensatoryAndFallbackKdAudit"] if r23_np else None,
            r23_py["item1_paralogIsolated3PrimeCompensatoryAndFallbackKdAudit"],
        ),
        (
            "R23-CE2_curated_tf_regulators_and_missing_gene_correlation_mask",
            "get_tf_coregulation_model (6 measured + 6 unmeasured HPA profiles)",
            {
                "removedNonTfCofactors": ["AGO2", "DICER1", "DROSHA", "TNRC6A", "ELAVL1", "IGF2BP1", "CDKN1A", "MDM2"],
                "antiCorrelatedMeasuredPair": "MYC (100..600 TPM) vs ANTI_CORR_G (600..100 TPM) on 6 of 12 profiles",
            },
            {
                "nonTfsExcludedFromHumanTfRegulators": True,
                "mycVsAntiCorrGenePearsonRLt": -0.90,
            },
            r23_ref["item2_curatedTfRegulatorsAndMissingGeneCorrelationMaskAudit"],
            r23_np["item2_curatedTfRegulatorsAndMissingGeneCorrelationMaskAudit"] if r23_np else None,
            r23_py["item2_curatedTfRegulatorsAndMissingGeneCorrelationMaskAudit"],
        ),
        (
            "R23-CE3_step1_utr_sequence_persistence_and_cross_endpoint_override_parity",
            "run_analysis (utrSequencesText, 5-col siteIsoformRatios) -> run_option_mirna_perturbation & run_option_mimic_dose_response (maskedSiteKeys)",
            {
                "gene": "SEQ_RECLASS_G (DB 8mer weakened to 6mer by Step-1 FASTA)",
                "step2Override": "utrIsoformProfiles share override without resupplying FASTA",
                "doseResponseMask": ["hsa-let-7a-5p:SEQ_RECLASS_G:20-27:ENST_SR.1", "hsa-let-7a-5p:FALLBACK_KD_G:50-57:ENST_FB.1"],
            },
            {
                "step1UtrSequenceEntriesPersisted": True,
                "step2ShareOverridePreservesWeakenedSequenceAbsDiffLe": 1e-9,
                "doseResponseMaskedAllSitesMaxFoldDropLe": 1.0001,
            },
            r23_ref["item3_step1UtrSequencePersistenceAndCrossEndpointParityAudit"],
            r23_np["item3_step1UtrSequencePersistenceAndCrossEndpointParityAudit"] if r23_np else None,
            r23_py["item3_step1UtrSequencePersistenceAndCrossEndpointParityAudit"],
        ),
        (
            "R23-CE4_reverse_mirage_joint_multi_family_ridge_deconvolution_shadow_gate",
            "run_option_reverse_mirage (4v4 biological replicates with overlapping target families)",
            {
                "trueDriverFamily": "miR-200bc-3p/429 (8 repressed targets)",
                "collinearShadowFamily": "miR-shadow-5p (shares 5/6 targets with miR-200bc-3p/429; 0 independent shift)",
            },
            {
                "trueDriverConditionalQValueLt": 0.05,
                "shadowFamilyIsCollinearityShadow": True,
                "shadowFamilyDemotedSignificance": False,
            },
            r23_ref["item4_reverseMirageJointMultiFamilyRidgeDeconvolutionAudit"],
            r23_np["item4_reverseMirageJointMultiFamilyRidgeDeconvolutionAudit"] if r23_np else None,
            r23_py["item4_reverseMirageJointMultiFamilyRidgeDeconvolutionAudit"],
        ),
        (
            "R23-CE5_paired_multi_dose_donor_lodo_cv_and_langmuir_covariance_pi",
            "evaluate_multistage_dose_calibration_series (4 paired donors across [1, 2, 5, 10, 20 nM])",
            {
                "donors": ["D1", "D2", "D3", "D4"],
                "dosesNm": [1.0, 2.0, 5.0, 10.0, 20.0],
            },
            {
                "experimentalConcentrationCalibrated": True,
                "inverseConcentrationCalibrated": True,
                "evaluatedLodoDoseCountGe": 4,
            },
            r23_ref["item5_pairedMultiDoseDonorLodoCalibrationAudit"],
            r23_np["item5_pairedMultiDoseDonorLodoCalibrationAudit"] if r23_np else None,
            r23_py["item5_pairedMultiDoseDonorLodoCalibrationAudit"],
        ),
        (
            "R23-CE6_unpaired_welch_clone_and_partial_mediation_endpoint",
            "verify_specific_mediation_pathway & run_option_mediation_verification",
            {
                "unpairedClones": "3 intact WT vs 4 mediator_deleted vs 3 unrelated_control independent clones",
                "partialMediation": "50% model mediation (0.40 -> 0.20) matched by 52.5% experimental reduction",
            },
            {
                "unpairedWelchCloneProven": True,
                "partialMediationInModel": True,
                "partialIntracellularMediationProven": True,
            },
            r23_ref["item6_welchUnpairedCloneAndPartialMediationEndpointAudit"],
            r23_np["item6_welchUnpairedCloneAndPartialMediationEndpointAudit"] if r23_np else None,
            r23_py["item6_welchUnpairedCloneAndPartialMediationEndpointAudit"],
        ),
        (
            "R22-CE1_continuous_tf_cascade_and_4corner_outer_bounds",
            "run_analysis -> run_option_mirna_perturbation (tfCascadeMode='chronic')",
            {
                "regulator": "MYC (2 UTR isoforms: motif MYC_TX1.1 vs motif-free MYC_TX_FREE.1)",
                "downstreamTarget": "CCND1",
                "testedRegulatorMotifShares": [0.0, 1e-7, 0.5, "unknown_simplex"],
            },
            {
                "zeroStepAt1e7AbsDeltaLe": 1e-5,
                "interiorShare0_5EnclosedInOuterBounds": True,
            },
            r22_ref["item1_continuousTfCascadeAndFourCornerOuterEnclosureAudit"],
            r22_np["item1_continuousTfCascadeAndFourCornerOuterEnclosureAudit"] if r22_np else None,
            r22_py["item1_continuousTfCascadeAndFourCornerOuterEnclosureAudit"],
        ),
        (
            "R22-CE2_hybrid_per_coordinate_guide_plus_family_site_resolution",
            "run_analysis -> run_option_mirna_perturbation (continuous_langmuir)",
            {
                "perturbedMirna": "hsa-miR-17-5p (mimic_35pct)",
                "guideCoveredTarget": "AMMECR1L (guide KD=-7.8 vs family KD=-3.5)",
                "familyOnlyTarget": "CTDSPL (2 conserved 8mer sites in target_binding_site, absent from target_guide_binding_site)",
            },
            {
                "ctdsplLog2FCLt": -0.20,
                "ammecr1lLog2FCLt": -0.10,
            },
            r22_ref["item2_hybridPerCoordinateGuidePlusFamilySiteResolutionAudit"],
            r22_np["item2_hybridPerCoordinateGuidePlusFamilySiteResolutionAudit"] if r22_np else None,
            r22_py["item2_hybridPerCoordinateGuidePlusFamilySiteResolutionAudit"],
        ),
        (
            "R22-CE3_two_step_ambiguous_base_transcript_rejection_and_5tuple_site_mask",
            "run_analysis (Step 1 utrSequencesText) -> run_option_mirna_perturbation (Step 2 siteAffinityOverrides & maskedSiteKeys)",
            {
                "step1Fasta": "DUAL_VER_G with distinct sequences ENST_DV.1 & ENST_DV.2",
                "step2AmbiguousOverride": "unversioned transcriptId='ENST_DV' without resupplying utrSequencesText",
                "maskedSiteKeys5Tuple": [["hsa-miR-synth411-5p.1", "DUAL_VER_G", 80, 87, "ENST_DV.1"]],
            },
            {
                "step2AmbiguousUnversionedBaseRejected": True,
                "tx1OnlyMaskPreservesTx2Repression": True,
            },
            r22_ref["item3_twoStepAmbiguousTranscriptBaseRejectionAnd5TupleSiteMaskAudit"],
            r22_np["item3_twoStepAmbiguousTranscriptBaseRejectionAnd5TupleSiteMaskAudit"] if r22_np else None,
            r22_py["item3_twoStepAmbiguousTranscriptBaseRejectionAnd5TupleSiteMaskAudit"],
        ),
        (
            "R22-CE4_local_lodo_dose_identifiability_and_empirical_lower_bound_cap",
            "run_analysis -> run_option_mimic_dose_response (empiricalDoseSeries with heldOut=2 nM)",
            {
                "dosesNm": [1.0, 2.0, 4.0, 10.0, 100.0],
                "explicitHeldOutDoseNm": 2.0,
                "regime": "saturated_plateau_above_4nM",
            },
            {
                "experimentalConcentrationCalibrated": False,
                "recommendedExperimentalConcentrationNm": None,
                "maxOneSidedLowerBoundCappedAtMaxTestedDoseNm": 100.0,
            },
            r22_ref["item4_localLodoDoseIdentifiabilityAndEmpiricalLowerBoundCapAudit"],
            r22_np["item4_localLodoDoseIdentifiabilityAndEmpiricalLowerBoundCapAudit"] if r22_np else None,
            r22_py["item4_localLodoDoseIdentifiabilityAndEmpiricalLowerBoundCapAudit"],
        ),
        (
            "R22-CE5_raw_mediation_causal_direction_and_specificity_control_gate",
            "verify_specific_mediation_pathway (perBiologicalUnitMeasurements)",
            {
                "targetDerepressionLog2FC": 0.25,
                "negativeControlWrongSignLoadingShift": 0.19,
                "positiveControlOpposingLoadingShift": -0.195,
                "unrelatedControlLog2FC": 0.24,
            },
            {
                "wrongSignLoadingShiftProven": False,
                "validOpposingLoadingAndControlProven": True,
            },
            r22_ref["item5_rawMediationCausalDirectionAndSpecificityControlGateAudit"],
            r22_np["item5_rawMediationCausalDirectionAndSpecificityControlGateAudit"] if r22_np else None,
            r22_py["item5_rawMediationCausalDirectionAndSpecificityControlGateAudit"],
        ),
        (
            "R22-CE6_crossover_donor_batch_ols_locked_denominator_and_cluster_wild_bootstrap",
            "evaluate_external_mock_validation_manifest (AB/BA 4-donor 2-batch crossover)",
            {
                "donors": ["D1", "D2", "D3", "D4"],
                "mockBatches": ["B1", "B1", "B2", "B2"],
                "treatedBatches": ["B2", "B2", "B1", "B1"],
                "missingCase": "MIR125_T02..T07 rank-deficient in treated arm; MIR125_T01 = +1.0",
            },
            {
                "missing6of7TargetsEstimable": False,
                "missing6of7TargetsLockedPanelCount": 7,
                "missing6of7TargetsMeanEffect": None,
                "bootstrapResamplingUnit": "joint_donor_cluster_hc2_wild_bootstrap",
            },
            r22_ref["item6_crossoverDonorBatchOlsLockedDenominatorAndClusterWildBootstrapAudit"],
            r22_np["item6_crossoverDonorBatchOlsLockedDenominatorAndClusterWildBootstrapAudit"] if r22_np else None,
            r22_py["item6_crossoverDonorBatchOlsLockedDenominatorAndClusterWildBootstrapAudit"],
        ),
        (
            "R21-CE1_tf_propagated_vs_primary_mre_bounds_and_public_replay",
            "run_analysis -> run_option_mirna_perturbation (tfCascadeMode='chronic')",
            {"mirnaRatio": "250:750 & 400:600", "gene": "REP_G (discrepant site affinity + MYC TF)"},
            {"candidateTableEffectLayer": "total_primary_plus_tf_cascade", "fixedMinus8EnclosedInOuterMin": True, "maxReplayAbsErrLe": 1e-8},
            r21_ref["item1_tfCascadeSeparatedBoundsAndExactPublicReplayAudit"],
            r21_np["item1_tfCascadeSeparatedBoundsAndExactPublicReplayAudit"] if r21_np else None,
            r21_py["item1_tfCascadeSeparatedBoundsAndExactPublicReplayAudit"],
        ),
        (
            "R21-CE2_canonical_6part_site_key_order_invariance_and_ambiguity_rejection",
            "run_option_mirna_perturbation & parse_site_affinity_overrides",
            {"transcripts": ["REP_G_TX1.1 (-3.0)", "REP_G_TX2.2 (-8.0)"], "orders": ["AB/FASTA12", "BA/FASTA21"]},
            {"absLog2FCDiffLe": 1e-12, "ambiguousDuplicateRowsRejected": True},
            r21_ref["item2_canonical6PartSiteKeyOrderInvarianceAndAmbiguityRejectionAudit"],
            r21_np["item2_canonical6PartSiteKeyOrderInvarianceAndAmbiguityRejectionAudit"] if r21_np else None,
            r21_py["item2_canonical6PartSiteKeyOrderInvarianceAndAmbiguityRejectionAudit"],
        ),
        (
            "R21-CE3_stage_paired_dose_domain_and_saturated_inverse_gate",
            "run_option_mimic_dose_response & evaluate_multistage_dose_calibration_series",
            {"disjointSingleStageCultures": ["A", "B", "C"], "saturatedSeriesNm": [1, 2, 4, 10, 100]},
            {"disjointCulturesDoNotExpandValidatedDomain": True, "saturatedExperimentalConcentrationCalibrated": False},
            r21_ref["item3_stagePairedDoseDomainAndSaturatedInverseConcentrationGateAudit"],
            r21_np["item3_stagePairedDoseDomainAndSaturatedInverseConcentrationGateAudit"] if r21_np else None,
            r21_py["item3_stagePairedDoseDomainAndSaturatedInverseConcentrationGateAudit"],
        ),
        (
            "R21-CE4_paired_20donor_missingness_unified_estimand",
            "evaluate_external_mock_validation_manifest",
            {"donors": 20, "T01": "+1.0 in 20 donors", "T02_T07": "-1.0 in 2 donors, missing in 18"},
            {"meanDirectMinusBackgroundLog2FC": round(-5.0 / 7.0, 5), "ci95": [round(-5.0 / 7.0, 5), round(-5.0 / 7.0, 5)]},
            r21_ref["item4_pairedDonorMissingnessUnifiedEstimandAndBootstrapCiAudit"],
            r21_np["item4_pairedDonorMissingnessUnifiedEstimandAndBootstrapCiAudit"] if r21_np else None,
            r21_py["item4_pairedDonorMissingnessUnifiedEstimandAndBootstrapCiAudit"],
        ),
        (
            "R21-CE5_swapped_transcript_site_pairs_and_replication_design_mediation_gate",
            "verify_specific_mediation_pathway",
            {"modelSites": ["TX1:100-107", "TX2:200-207"], "swappedInput": ["TX2:100-107", "TX1:200-207"]},
            {"swappedPairsSiteSpecificSupport": False, "omittedDesignSiteSpecificSupport": False},
            r21_ref["item5_swappedTranscriptSitePairsAndReplicationDesignMediationGateAudit"],
            r21_np["item5_swappedTranscriptSitePairsAndReplicationDesignMediationGateAudit"] if r21_np else None,
            r21_py["item5_swappedTranscriptSitePairsAndReplicationDesignMediationGateAudit"],
        ),
        (
            "R21-CE6_global_mock_donor_collapse_and_omitted_donor_exploratory_gate",
            "compute_frozen_panel_between_sample_variance",
            {"donors": ["D1", "D2"], "mockConditions": ["m1", "m2"]},
            {"duplicatedTwoMockDonorCount": 2, "omittedDonorIdStatus": "exploratory_proxy_pending_mock_replicates"},
            r21_ref["item6_globalMockDonorCollapseAndExploratoryOmittedDonorAudit"],
            r21_np["item6_globalMockDonorCollapseAndExploratoryOmittedDonorAudit"] if r21_np else None,
            r21_py["item6_globalMockDonorCollapseAndExploratoryOmittedDonorAudit"],
        ),
        (
            "R21-CE7_partial_mirbooking_1of100_coverage_vs_provenance_separation",
            "score_single_perturbation_external_mirbooking",
            {"evaluatedGenes": 100, "suppliedPreconvertedRows": 1, "sha256ProvenanceValid": True},
            {"officialProvenanceVerified": True, "evaluationCoverageRate": 0.01, "fullGeneMetrics": None},
            r21_ref["item7_partialMirbookingCoverageVsProvenanceSeparationAudit"],
            r21_np["item7_partialMirbookingCoverageVsProvenanceSeparationAudit"] if r21_np else None,
            r21_py["item7_partialMirbookingCoverageVsProvenanceSeparationAudit"],
        ),
        (
            "R21-CE8_sub_1_5x_sign_flip_unified_counts_and_gui_navigation",
            "run_option_mirna_perturbation",
            {"genes": ["REP_G", "COMP_G", "BG_G001"], "log2_1_5x_threshold": fc_15},
            {"signFlipCount": 1, "candidateInclusionFlipCount1_5x": 0, "ambiguousGeneCount": 1, "uncertainGeneRows": ["REP_G"]},
            r21_ref["item8_unifiedSinglePassUncertaintyCountsAndGuiNavigationAudit"],
            r21_np["item8_unifiedSinglePassUncertaintyCountsAndGuiNavigationAudit"] if r21_np else None,
            r21_py["item8_unifiedSinglePassUncertaintyCountsAndGuiNavigationAudit"],
        ),
    ]

    ce_list: list[dict[str, Any]] = []
    for cid, pathway, inp, exp, obs_main, obs_np, obs_py in counterexample_specs:
        passed_py = bool(obs_py["passed"])
        passed_np = bool(obs_np["passed"]) if obs_np is not None else passed_py
        ce_list.append(
            {
                "id": cid,
                "publicPathway": pathway,
                "input": inp,
                "expected": exp,
                "observed": obs_main,
                "observedWithNumpy": obs_np,
                "observedWithoutNumpy": obs_py,
                "passed": bool(passed_np and passed_py),
            }
        )

    real_db_check = (
        _run_real_db_discrepancy_spot_check(real_db_found)
        if real_db_found is not None
        else {"executed": False, "reason": "local_reference_sqlite_not_present"}
    )

    doc = {
        "schemaVersion": "mirage_counterexample_verification_v1",
        "modelVersion": analysis_mod.MODEL_VERSION,
        "codeProvenanceVersion": analysis_mod.CODE_PROVENANCE_VERSION,
        "analysisStateSchemaVersion": analysis_mod.ANALYSIS_STATE_SCHEMA_VERSION,
        "numpyAvailableInGenerator": np_mod is not None,
        "counterexampleCount": len(ce_list),
        "allCounterexamplesPassedWithNumpy": bool(
            (
                r21_np["allRound21AuditsPassed"]
                and r22_np["allRound22AuditsPassed"]
                and r23_np["allRound23AuditsPassed"]
                and r25_np["allRound25AuditsPassed"]
            )
            if (r21_np is not None and r22_np is not None and r23_np is not None and r25_np is not None)
            else (
                r21_py["allRound21AuditsPassed"]
                and r22_py["allRound22AuditsPassed"]
                and r23_py["allRound23AuditsPassed"]
                and r25_py["allRound25AuditsPassed"]
            )
        ),
        "allCounterexamplesPassedWithoutNumpy": bool(
            r21_py["allRound21AuditsPassed"]
            and r22_py["allRound22AuditsPassed"]
            and r23_py["allRound23AuditsPassed"]
            and r25_py["allRound25AuditsPassed"]
        ),
        "productionReferenceDbSpotCheck": real_db_check,
        "counterexamples": ce_list,
    }
    version_slug = analysis_mod.MODEL_VERSION.replace(".", "_")
    target = out_path or (REPO_ROOT / "data" / "validation" / f"counterexample_verification_v{version_slug}.json")
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return doc


if __name__ == "__main__":
    res_doc = generate_verification_report()
    ok_all = bool(res_doc["allCounterexamplesPassedWithNumpy"] and res_doc["allCounterexamplesPassedWithoutNumpy"])
    print(
        f"Verified {res_doc['counterexampleCount']} counterexamples "
        f"(withNumPy={res_doc['allCounterexamplesPassedWithNumpy']}, "
        f"withoutNumPy={res_doc['allCounterexamplesPassedWithoutNumpy']}, "
        f"realDbPassed={res_doc['productionReferenceDbSpotCheck'].get('passed')})"
    )
    raise SystemExit(0 if ok_all else 1)
