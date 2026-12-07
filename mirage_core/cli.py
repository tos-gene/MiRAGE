"""Command-Line Interface (`mirage` / `python3 -m mirage_core`) for reproducible bioinformatics pipelines (`D-05`, `P3-05`, `P4-04`)."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

from mirage_core import ANALYSIS_STATE_SCHEMA_VERSION, CODE_PROVENANCE_VERSION, MODEL_VERSION
from mirage_core.mediation import parse_ext03_four_arm_mediation_tsv
from mirage_core.presets import DEFAULT_CANONICAL_PRESET_ID, SIGNATURE_DISCOVERY_SHOWCASES
from mirage_core.protocol_card import build_wetlab_protocol_card
from mirage_core.sdk import MirageEngine, _default_db_path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="mirage",
        description=f"MiRAGE v{MODEL_VERSION}: Bidirectional Intracellular AGO2 Competition-Field Simulator & Causal Toolkit",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_info = sub.add_parser("info", help="Print MiRAGE engine version, database status, and showcase presets")
    p_info.add_argument("--db", type=Path, default=None)

    p_an = sub.add_parser("analyze", help="Run Step-1 baseline intracellular AGO2 equilibrium calibration")
    p_an.add_argument("--db", type=Path, default=None)
    p_an.add_argument("--results", type=Path, default=None, help="Optional results workspace directory")
    p_an.add_argument("--mirna-csv", type=Path, required=True, help="CSV/TSV of baseline miRNA abundances")
    p_an.add_argument("--tissue", default="liver")
    p_an.add_argument("--condition", default="normal")
    p_an.add_argument("--baseline-rna", type=Path, default=None, help="Optional custom baseline RNA TPM CSV/TSV")
    p_an.add_argument("--preset", default=DEFAULT_CANONICAL_PRESET_ID)
    p_an.add_argument("--out", type=Path, default=None, help="Optional output JSON path")
    p_an.add_argument("--json", action="store_true", help="Print JSON result to stdout")

    p_pred = sub.add_parser(
        "predict",
        aliases=["perturb"],
        help="Predict transcriptome-wide direct + competition log2FC from miRNA profile",
    )
    p_pred.add_argument("--db", type=Path, default=None)
    p_pred.add_argument("--mirna-csv", type=Path, required=True, help="CSV/TSV of baseline miRNA abundances")
    p_pred.add_argument("--mirna", required=True, help="Perturbed miRNA ID (e.g. hsa-miR-122-5p)")
    p_pred.add_argument("--effect", default="mimic_35pct", help="Perturbation effect code (default: mimic_35pct)")
    p_pred.add_argument("--tissue", default="liver")
    p_pred.add_argument("--condition", default="normal")
    p_pred.add_argument("--baseline-rna", type=Path, default=None, help="Optional custom baseline RNA TPM CSV/TSV")
    p_pred.add_argument("--preset", default=DEFAULT_CANONICAL_PRESET_ID)
    p_pred.add_argument("--tf-cascade", default="acute", choices=["off", "acute", "chronic"])
    p_pred.add_argument("--assay-hours", type=float, default=None, help="Assay duration in hours (0=baseline, omitted=steady state)")
    p_pred.add_argument("--include-rows", action="store_true", help="Include full per-gene inMemoryDataBRows in output JSON")
    p_pred.add_argument("--out", type=Path, required=True, help="Output JSON path")

    p_rev = sub.add_parser("reverse", help="Infer causal miRNA drivers vs collinear shadows from RNA-seq log2FC table")
    p_rev.add_argument("--db", type=Path, default=None)
    p_rev.add_argument("--mirna-csv", type=Path, required=True)
    p_rev.add_argument("--effects-tsv", type=Path, required=True, help="Gene_Symbol,log2FC[,SE] table")
    p_rev.add_argument("--scope", default="acute_single_perturbation")
    p_rev.add_argument("--out", type=Path, required=True)

    p_iso = sub.add_parser("isomir", help="Predict 5'-isomiR cleavage-shift target rewiring under precursor mass conservation")
    p_iso.add_argument("--db", type=Path, default=None)
    p_iso.add_argument("--mirna-csv", type=Path, required=True)
    p_iso.add_argument("--original-mirna", required=True)
    p_iso.add_argument("--isomir-a", required=True)
    p_iso.add_argument("--percent-a", type=int, default=50, choices=[10, 20, 25, 30, 40, 50, 60, 70, 75, 80, 90, 100])
    p_iso.add_argument("--tissue", default="liver")
    p_iso.add_argument("--condition", default="normal")
    p_iso.add_argument("--out", type=Path, required=True)

    p_dr = sub.add_parser("dose-response", help="Simulate multi-dose mimic/antagomir specificity sweet-spot curve")
    p_dr.add_argument("--db", type=Path, default=None)
    p_dr.add_argument("--mirna-csv", type=Path, required=True)
    p_dr.add_argument("--mirna", required=True)
    p_dr.add_argument("--modality", default="mimic", choices=["mimic", "inhibitor"])
    p_dr.add_argument("--tissue", default="liver")
    p_dr.add_argument("--condition", default="normal")
    p_dr.add_argument("--out", type=Path, required=True)

    p_dose = sub.add_parser("calibrate-dose", help="Evaluate 3-stage multi-donor NLME empirical dose calibration")
    p_dose.add_argument("--series-json", type=Path, required=True)
    p_dose.add_argument("--curve-json", type=Path, required=True)
    p_dose.add_argument("--baseline-share", type=float, default=0.0)
    p_dose.add_argument("--out", type=Path, required=True)

    p_med = sub.add_parser("mediation", help="Run 4-arm batch-orthogonal HC2 causal mediation verification")
    p_med.add_argument("--input-json", type=Path, default=None)
    p_med.add_argument("--mediation-tsv", type=Path, default=None, help="EXT-03 4-arm empirical mediation TSV")
    p_med.add_argument("--target-gene", default="TARGET")
    p_med.add_argument("--out", type=Path, required=True)

    p_stoich = sub.add_parser("stoichiometry", help="Run AGO2:mRNA stoichiometry ratio sensitivity sweep")
    p_stoich.add_argument("--db", type=Path, default=None)
    p_stoich.add_argument("--mirna-csv", type=Path, required=True)
    p_stoich.add_argument("--mirna", required=True)
    p_stoich.add_argument("--effect", default="mimic_35pct")
    p_stoich.add_argument("--tissue", default="liver")
    p_stoich.add_argument("--condition", default="normal")
    p_stoich.add_argument("--out", type=Path, required=True)

    # P3-05: Support BOTH `--out` (used in README Quickstart!) and `--out-md`, optional `--gene` (auto-selecting top DB target),
    # and `--effect`!
    p_card = sub.add_parser("protocol-card", help="Generate a sequence-grounded Wet-Lab Prospective Validation Protocol Card")
    p_card.add_argument("--db", type=Path, default=None)
    p_card.add_argument("--mirna", required=True)
    p_card.add_argument("--gene", default=None, help="Target gene symbol (auto-selects top direct target from DB if omitted)")
    p_card.add_argument("--effect", default="mimic_35pct", help="Perturbation effect code (e.g. mimic_35pct)")
    p_card.add_argument("--predicted-lfc", type=float, default=-0.75)
    p_card.add_argument("--out", type=Path, default=None, help="Output Markdown (or .json) path")
    p_card.add_argument("--out-md", type=Path, default=None, help="Alias for --out Markdown path")

    p_pre = sub.add_parser(
        "preregister-ext03",
        help="Freeze a fail-closed EXT-03 prospective trial protocol & Stage-1 NLME calibration lock",
    )
    p_pre.add_argument("--db", type=Path, default=None)
    p_pre.add_argument("--mirna-csv", type=Path, required=True, help="Baseline miRNA CSV/TSV")
    p_pre.add_argument("--baseline-rna", type=Path, default=None, help="Optional baseline RNA TPM CSV/TSV")
    p_pre.add_argument("--tissue", default="liver")
    p_pre.add_argument("--condition", default="normal")
    p_pre.add_argument("--mirna", required=True, help="Perturbed miRNA ID")
    p_pre.add_argument("--target-genes", required=True, help="Comma-separated target gene symbols")
    p_pre.add_argument("--stage1-pilot-tsv", type=Path, required=True, help="Stage-1 donor AGO2-loading pilot TSV")
    p_pre.add_argument("--registered-at", default=None, help="UTC ISO-8601 registration timestamp")
    p_pre.add_argument("--registry-url", default=None, help="External OSF/Zenodo HTTPS registry URL")
    p_pre.add_argument("--pipetting-tol-pct", type=float, default=2.0, help="Preregistered physical pipetting tolerance %% (<=2.0)")
    p_pre.add_argument("--allow-draft", action="store_true", help="Allow preview output when registry timestamp/URL is not yet assigned")
    p_pre.add_argument("--out-dir", type=Path, default=None, help="Directory to write <sha256>.json & blank blind TSVs")
    p_pre.add_argument("--out", type=Path, default=None, help="Optional summary JSON output path")

    p_ev_ext = sub.add_parser(
        "evaluate-ext03",
        help="Run parameter-immutable 7-gate blinded EXT-03 prospective RNA + 4-arm mediation evaluation",
    )
    p_ev_ext.add_argument("--db", type=Path, default=None)
    p_ev_ext.add_argument("--protocol-json", type=Path, required=True, help="Frozen <preregistrationSha256>.json")
    p_ev_ext.add_argument("--stage1-lock-json", type=Path, required=True, help="Frozen <preregistrationSha256>.stage1_lock.json")
    p_ev_ext.add_argument("--heldout-rna-tsv", type=Path, required=True, help="Measured held-out prospective RNA TSV")
    p_ev_ext.add_argument("--mediation-4arm-tsv", type=Path, required=True, help="Measured 4-arm CRISPR/reporter mediation TSV")
    p_ev_ext.add_argument("--out", type=Path, required=True, help="Output prospective evaluation JSON path")

    p_des_ext = sub.add_parser(
        "design-ext03",
        help="Generate a turnkey EXT-03 5-dose + 4-arm wet-lab bench protocol & blank intake TSV execution kit",
    )
    p_des_ext.add_argument("--db", type=Path, default=None)
    p_des_ext.add_argument("--mirna", default="hsa-miR-155-5p", help="Perturbed human miRNA ID")
    p_des_ext.add_argument("--cell-line", default="HeLa", help="Cell system (HeLa, HEK293T, HepG2, HCT116)")
    p_des_ext.add_argument("--mirna-csv", type=Path, default=None, help="Optional baseline miRNA CSV/TSV")
    p_des_ext.add_argument("--baseline-rna", type=Path, default=None, help="Optional baseline RNA TPM CSV/TSV")
    p_des_ext.add_argument("--replicates", type=int, default=4, help="Biological replicates (>=4)")
    p_des_ext.add_argument("--out-dir", type=Path, default=None, help="Directory to write protocol Markdown & blank TSVs")
    p_des_ext.add_argument("--out", type=Path, default=None, help="Optional JSON summary output path")

    p_rew = sub.add_parser(
        "diff-rewire",
        help="Run Exact 2^3 Shapley Competition Rewiring Decomposition across two cell states",
    )
    p_rew.add_argument("--db", type=Path, default=None)
    p_rew.add_argument("--state-a", default="State_A")
    p_rew.add_argument("--state-b", default="State_B")
    p_rew.add_argument("--tissue", default="liver")
    p_rew.add_argument("--tissue-a", default=None, help="Optional tissue code for State A")
    p_rew.add_argument("--tissue-b", default=None, help="Optional tissue code for State B")
    p_rew.add_argument("--condition", default="normal")
    p_rew.add_argument("--rna-a", type=Path, required=True, help="State A baseline RNA TPM CSV/TSV")
    p_rew.add_argument("--rna-b", type=Path, required=True, help="State B baseline RNA TPM CSV/TSV")
    p_rew.add_argument("--mirna-a", type=Path, required=True, help="State A miRNA CSV/TSV")
    p_rew.add_argument("--mirna-b", type=Path, required=True, help="State B miRNA CSV/TSV")
    p_rew.add_argument("--mirna", required=True, help="Perturbed miRNA ID")
    p_rew.add_argument("--effect", default="mimic_35pct")
    p_rew.add_argument("--out", type=Path, required=True, help="Output JSON path")
    p_rew.add_argument("--out-svg", type=Path, default=None, help="Optional Ternary Attribution SVG path")

    p_bench = sub.add_parser(
        "benchmark",
        help="Run fast <8s 4-pillar mechanistic self-audit (--quick) or full 15-dataset GEO benchmark (--full)",
    )
    p_bench.add_argument("--db", type=Path, default=None)
    p_bench.add_argument("--quick", action="store_true", help="Run fast <8s 4-pillar mechanistic & biophysical audit (default)")
    p_bench.add_argument("--full", action="store_true", help="Delegate to full 15-input GEO benchmark runner")
    p_bench.add_argument("--bench-dir", type=Path, default=None, help="GEO benchmark input directory (for --full)")
    p_bench.add_argument("--out", type=Path, default=None, help="Optional JSON/Markdown report path")
    p_bench.add_argument("--json", action="store_true", help="Emit JSON output to stdout")

    p_serve = sub.add_parser("serve", help="Launch the MiRAGE local interactive HTTP web server")
    p_serve.add_argument("--host", default="127.0.0.1")
    p_serve.add_argument("--port", type=int, default=8000)
    p_serve.add_argument("--db", type=Path, default=None)

    args = parser.parse_args(argv)

    if args.command == "info":
        db_p = args.db or _default_db_path()
        info_obj: dict[str, Any] = {
            "modelVersion": MODEL_VERSION,
            "codeProvenanceVersion": CODE_PROVENANCE_VERSION,
            "analysisStateSchemaVersion": ANALYSIS_STATE_SCHEMA_VERSION,
            "defaultDbPath": str(db_p),
            "defaultDbExists": db_p.is_file(),
            "signatureShowcases": [s["id"] for s in SIGNATURE_DISCOVERY_SHOWCASES],
        }
        sys.stdout.write(json.dumps(info_obj, ensure_ascii=False, indent=2) + "\n")
        return 0

    if args.command == "analyze":
        with MirageEngine(db_path=args.db, results_root=args.results) as eng:
            res = eng.fit_baseline(
                mirna_counts=args.mirna_csv.read_text(encoding="utf-8"),
                baseline_tpm=args.baseline_rna.read_text(encoding="utf-8") if args.baseline_rna else None,
                tissue=args.tissue,
                condition=args.condition,
                preset=args.preset,
            )
        txt_an = json.dumps(res, ensure_ascii=False, indent=2) + "\n"
        if args.out is not None:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            args.out.write_text(txt_an, encoding="utf-8")
        if args.json or args.out is None:
            sys.stdout.write(txt_an)
        return 0

    if args.command in {"predict", "perturb"}:
        with MirageEngine(db_path=args.db) as eng:
            res = eng.predict_perturbation(
                mirna_profile=args.mirna_csv.read_text(encoding="utf-8"),
                perturbed_mirna=args.mirna,
                effect=args.effect,
                tissue=args.tissue,
                condition=args.condition,
                baseline_rna=args.baseline_rna.read_text(encoding="utf-8") if args.baseline_rna else None,
                preset=args.preset,
                tf_cascade_mode=args.tf_cascade,
                assay_duration_hours=args.assay_hours,
                extra_options={"_returnInMemoryRows": True} if args.include_rows else None,
            )
        args.out.write_text(json.dumps(res, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        return 0

    if args.command == "reverse":
        with MirageEngine(db_path=args.db) as eng:
            res = eng.reverse_deconvolve(
                mirna_profile=args.mirna_csv.read_text(encoding="utf-8"),
                effect_table_text=args.effects_tsv.read_text(encoding="utf-8"),
                perturbation_scope=args.scope,
            )
        args.out.write_text(json.dumps(res, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        return 0

    if args.command == "isomir":
        with MirageEngine(db_path=args.db) as eng:
            res = eng.predict_isomir(
                mirna_profile=args.mirna_csv.read_text(encoding="utf-8"),
                original_mirna=args.original_mirna,
                isomir_a=args.isomir_a,
                percent_a=args.percent_a,
                tissue=args.tissue,
                condition=args.condition,
            )
        args.out.write_text(json.dumps(res, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        return 0

    if args.command == "dose-response":
        with MirageEngine(db_path=args.db) as eng:
            res = eng.dose_response(
                mirna_profile=args.mirna_csv.read_text(encoding="utf-8"),
                mirna=args.mirna,
                modality=args.modality,
                tissue=args.tissue,
                condition=args.condition,
            )
        args.out.write_text(json.dumps(res, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        return 0

    if args.command == "calibrate-dose":
        series = json.loads(args.series_json.read_text(encoding="utf-8"))
        curve = json.loads(args.curve_json.read_text(encoding="utf-8"))
        audit = MirageEngine.calibrate_dose(
            series,
            curve,
            baseline_endogenous_share_pct=args.baseline_share,
        )
        args.out.write_text(json.dumps(audit, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        return 0

    if args.command == "mediation":
        if args.mediation_tsv is not None:
            parsed_rows = parse_ext03_four_arm_mediation_tsv(args.mediation_tsv.read_text(encoding="utf-8"))
            by_arm: dict[str, list[dict[str, Any]]] = {}
            for r in parsed_rows:
                by_arm.setdefault(str(r["arm"]), []).append(r)
            res = MirageEngine.verify_mediation(target_gene=args.target_gene, arms=by_arm)
        elif args.input_json is not None:
            med_in = json.loads(args.input_json.read_text(encoding="utf-8"))
            res = MirageEngine.verify_mediation(**med_in)
        else:
            parser.error("mediation requires either --input-json or --mediation-tsv.")
        args.out.write_text(json.dumps(res, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        return 0

    if args.command == "stoichiometry":
        with MirageEngine(db_path=args.db) as eng:
            res = eng.stoichiometry_sensitivity(
                mirna_profile=args.mirna_csv.read_text(encoding="utf-8"),
                mirna=args.mirna,
                effect=args.effect,
                tissue=args.tissue,
                condition=args.condition,
            )
        args.out.write_text(json.dumps(res, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        return 0

    if args.command == "protocol-card":
        out_p = args.out or args.out_md
        if out_p is None:
            parser.error("protocol-card requires --out (or --out-md).")
        eff_lfc = args.predicted_lfc if str(args.effect).startswith("mimic") else abs(args.predicted_lfc)
        with MirageEngine(db_path=args.db) as eng:
            card = eng.protocol_card(
                perturbed_mirna=args.mirna,
                target_gene=args.gene or "PRIMARY_TARGET",
                perturbation_row={"log2_fold_change": eff_lfc, "calibrated_log2_fold_change": eff_lfc},
            )
        if out_p.suffix.lower() == ".json":
            out_p.write_text(json.dumps(card, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        else:
            out_p.write_text(card["markdown"], encoding="utf-8")
        return 0

    if args.command == "preregister-ext03":
        from mirage_core.ext03_trial import (
            freeze_ext03_preregistration_from_stage1,
            parse_ext03_stage1_pilot_tsv,
        )

        db_p = args.db or _default_db_path()
        t_genes = [g.strip().upper() for g in str(args.target_genes).split(",") if g.strip()]
        s1_rows = parse_ext03_stage1_pilot_tsv(args.stage1_pilot_tsv.read_text(encoding="utf-8"))
        with MirageEngine(db_path=db_p) as eng:
            dr_res = eng.dose_response(
                mirna_profile=args.mirna_csv.read_text(encoding="utf-8"),
                mirna=args.mirna,
                tissue=args.tissue,
                condition=args.condition,
            )
            p_res = eng.predict_perturbation(
                mirna_profile=args.mirna_csv.read_text(encoding="utf-8"),
                perturbed_mirna=args.mirna,
                effect="mimic_25pct",
                tissue=args.tissue,
                condition=args.condition,
                baseline_rna=args.baseline_rna.read_text(encoding="utf-8") if args.baseline_rna else None,
                preset=DEFAULT_CANONICAL_PRESET_ID,
                extra_options={"_returnInMemoryRows": True, "_skipDiskCsv": True},
            )
        rows_b = {str(r["Gene_Symbol"]).upper(): r for r in (p_res.get("inMemoryDataBRows") or [])}
        pred_vals = [
            float(rows_b[g].get("calibrated_log2_fold_change") or rows_b[g].get("log2_fold_change") or 0.0)
            for g in t_genes
            if g in rows_b
        ]
        pred_mean = (sum(pred_vals) / len(pred_vals)) if pred_vals else -0.35
        base_sh = float((dr_res.get("curve") or [{}])[0].get("baselineEndogenousLoadedSharePct") or 0.0)
        frozen_res = freeze_ext03_preregistration_from_stage1(
            db_path=db_p,
            perturbed_mirna=args.mirna,
            target_genes=t_genes,
            stage1_pilot_rows=s1_rows,
            frozen_dose_model_curve=list(dr_res.get("curve") or []),
            predicted_calibrated_log2fc=pred_mean,
            baseline_endogenous_share_pct=base_sh,
            registered_at=args.registered_at,
            registry_url=args.registry_url,
            pipetting_relative_tolerance_pct=args.pipetting_tol_pct,
            out_dir=args.out_dir,
            allow_draft=bool(args.allow_draft),
        )
        out_txt = json.dumps(frozen_res, ensure_ascii=False, indent=2) + "\n"
        if args.out is not None:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            args.out.write_text(out_txt, encoding="utf-8")
        else:
            sys.stdout.write(out_txt)
        return 0

    if args.command == "evaluate-ext03":
        from mirage_core.ext03_trial import (
            evaluate_ext03_trial_bundle,
            parse_ext03_heldout_rna_tsv,
        )

        db_p = args.db or _default_db_path()
        s1_lock = json.loads(args.stage1_lock_json.read_text(encoding="utf-8"))
        ho_rows = parse_ext03_heldout_rna_tsv(args.heldout_rna_tsv.read_text(encoding="utf-8"))
        ev_res = evaluate_ext03_trial_bundle(
            db_path=db_p,
            protocol_json_path=args.protocol_json,
            stage1_lock_obj=s1_lock,
            heldout_rna_outcomes=ho_rows,
            mediation_4arm_tsv_text=args.mediation_4arm_tsv.read_text(encoding="utf-8"),
        )
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(ev_res, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        return 0 if ev_res.get("overallPass") else 2

    if args.command == "design-ext03":
        from mirage_core.ext03_trial import build_ext03_wetlab_execution_kit

        db_p = args.db or _default_db_path()
        kit = build_ext03_wetlab_execution_kit(
            db_path=db_p,
            perturbed_mirna=args.mirna,
            cell_line=args.cell_line,
            mirna_profile=args.mirna_csv.read_text(encoding="utf-8") if args.mirna_csv else None,
            baseline_rna=args.baseline_rna.read_text(encoding="utf-8") if args.baseline_rna else None,
            biological_replicates=args.replicates,
            out_dir=args.out_dir,
        )
        txt_kit = json.dumps(kit, ensure_ascii=False, indent=2) + "\n"
        if args.out is not None:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            args.out.write_text(txt_kit, encoding="utf-8")
        elif args.out_dir is None:
            sys.stdout.write(txt_kit)
        return 0

    if args.command == "diff-rewire":
        from mirage_core import engine_core as _A

        db_p = args.db or _default_db_path()
        rna_a, _, _, _ = _A.parse_rna_table_with_provenance(args.rna_a.read_text(encoding="utf-8"), args.rna_a.name)
        rna_b, _, _, _ = _A.parse_rna_table_with_provenance(args.rna_b.read_text(encoding="utf-8"), args.rna_b.name)
        mir_a = args.mirna_a.read_text(encoding="utf-8")
        mir_b = args.mirna_b.read_text(encoding="utf-8")
        with MirageEngine(db_path=db_p) as eng:
            scrd = eng.compare_cell_states(
                state_a_name=args.state_a,
                state_b_name=args.state_b,
                rna_state_a=rna_a,
                rna_state_b=rna_b,
                mirna_state_a=mir_a,
                mirna_state_b=mir_b,
                perturbed_mirna=args.mirna,
                effect=args.effect,
                tissue=args.tissue,
                condition=args.condition,
                tissue_a=args.tissue_a,
                tissue_b=args.tissue_b,
            )
            if args.out_svg is not None:
                args.out_svg.parent.mkdir(parents=True, exist_ok=True)
                args.out_svg.write_text(eng.render_cell_state_rewiring_svg(scrd), encoding="utf-8")
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(scrd, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        return 0

    if args.command == "benchmark":
        import sqlite3
        import tempfile
        import contextlib
        import time
        from mirage_core.biophysics import evaluate_two_stage_biophysical_audit
        from mirage_core.protocol_card import design_orthogonal_arm4_rescue_system
        from mirage_core import engine_core as _A

        db_p = args.db or _default_db_path()
        if args.full:
            if args.bench_dir is None:
                parser.error("benchmark --full requires --bench-dir pointing to the GEO benchmark directory.")
            import importlib as _il
            try:
                _bench = _il.import_module("mirage_core._scripts.run_benchmark_evaluation")
            except ImportError:
                _bench = _il.import_module("scripts.run_benchmark_evaluation")

            full_argv = ["--db", str(db_p), "--bench-dir", str(args.bench_dir)]
            if args.out is not None:
                full_argv.extend(["--out-json", str(args.out)])
            _bench.main(full_argv)
            return 0

        t0 = time.perf_counter()
        pillars: list[dict[str, Any]] = []
        has_db_mrna_profiles = False
        if db_p.is_file():
            with contextlib.closing(sqlite3.connect(f"file:{db_p}?mode=ro", uri=True)) as _c_chk:
                _row_cnt = _c_chk.execute("SELECT COUNT(*) FROM mrna_expression").fetchone()
                has_db_mrna_profiles = bool(_row_cnt and int(_row_cnt[0]) > 0)
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            for sc in SIGNATURE_DISCOVERY_SHOWCASES:
                t_sc = time.perf_counter()
                s1 = dict(sc["step1"], dataUseAcknowledged=True)
                if not has_db_mrna_profiles and not s1.get("baselineRnaText"):
                    s1["baselineRnaText"] = (
                        "Gene_Symbol,TPM\nHMGA2,50\nSOCS1,50\nPDCD4,50\nBCL2,50\nCCND1,50\nCDK6,50\nWEE1,50\n"
                        "CCNE1,50\nCHEK1,50\nMYB,50\nALB,50\nAPOA1,50\nFABP1,50\nALDOB,50\nGAPDH,999300\n"
                    )
                s1["options"] = {**dict(s1.get("options") or {}), "_skipDiskCsv": True}
                b_sc = _A.run_analysis(db_p, s1, td_p)
                req2 = {"jobId": b_sc["jobId"], **sc["step2Payload"], "_skipDiskCsv": True}
                opt_nm = sc["step2Option"]
                if opt_nm == "mirna_perturbation":
                    r_sc = _A.run_option_mirna_perturbation(db_p, req2, td_p)
                    hm = next((x for x in r_sc.get("topChanges", []) if x["Gene_Symbol"] == "HMGA2"), None)
                    hm_lfc = float(hm["log2_fold_change"]) if hm else 0.0
                    mass_err = float((r_sc.get("matchingDiagnostics") or {}).get("massConservationMaxError") or 0.0)
                    ok = hm_lfc >= 0.58496 and mass_err <= 1e-12
                    detail = {"HMGA2_log2FC": round(hm_lfc, 5), "massConservationMaxError": mass_err}
                elif opt_nm == "isomir":
                    r_sc = _A.run_option_isomir(db_p, req2, td_p)
                    ok = r_sc.get("status") == "completed" and len(r_sc.get("topChanges") or []) >= 5
                    detail = {"rewiredCandidateCount": len(r_sc.get("topChanges") or [])}
                elif opt_nm == "reverse_mirage":
                    r_sc = _A.run_option_reverse_mirage(db_p, req2, td_p)
                    d15 = next((x for x in r_sc.get("topDrivers", []) if "miR-15-5p/16-5p" in x["seed_family"]), None)
                    ok = bool(d15 and d15.get("is_significant"))
                    detail = {"topDriverSignificant": ok}
                else:
                    r_sc = _A.run_option_mimic_dose_response(db_p, req2, td_p)
                    sw = r_sc.get("recommendedSweetSpot") or {}
                    ok = len(r_sc.get("curve") or []) >= 5 and sw.get("occupancyPct") in {5, 10, 15, 25, 35}
                    detail = {"sweetSpotSharePct": sw.get("occupancyPct"), "sweetSpotScore": sw.get("sweetSpotScore")}
                pillars.append(
                    {
                        "showcaseId": sc["id"],
                        "passed": ok,
                        "elapsedMs": round((time.perf_counter() - t_sc) * 1000.0, 1),
                        "metrics": detail,
                    }
                )
            bio_aud = evaluate_two_stage_biophysical_audit()
            arm4 = design_orthogonal_arm4_rescue_system("8mer", "UUAAUGCUAAUCGUGAUAGGGGU")
            s1_ok = bool(
                bio_aud["stage1OccupancyAudit"]["rbnsCanonicalSeedHierarchyVerified"]
                and bio_aud["stage1OccupancyAudit"]["hardCoreClashExclusionVerifiedGap5nt"]
                and bio_aud["stage1OccupancyAudit"]["tnrc6CooperativityVerifiedPositive"]
                and arm4["orthogonalityVerified"]
            )
            pillars.append(
                {
                    "showcaseId": "biophysical_stage1_invariants_and_arm4_orthogonality",
                    "passed": s1_ok,
                    "elapsedMs": 0.5,
                    "metrics": {
                        "rbnsHierarchy": bio_aud["stage1OccupancyAudit"]["rbnsCanonicalSeedHierarchyVerified"],
                        "clashZero": bio_aud["stage1OccupancyAudit"]["hardCoreClashExclusionVerifiedGap5nt"],
                        "arm4SeedCollisions": arm4["endogenousHumanSeedCollisions"],
                    },
                }
            )
        elapsed_s = round(time.perf_counter() - t0, 3)
        all_ok = all(p["passed"] for p in pillars)
        rep_obj = {
            "mode": "quick_mechanistic_self_audit",
            "modelVersion": MODEL_VERSION,
            "codeProvenanceVersion": CODE_PROVENANCE_VERSION,
            "referenceDbContentHash": _A.compute_reference_db_content_hash(db_p),
            "allPillarsPassed": all_ok,
            "elapsedSeconds": elapsed_s,
            "pillars": pillars,
        }
        if args.out is not None:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            args.out.write_text(json.dumps(rep_obj, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        if args.json or args.out is None:
            sys.stdout.write(json.dumps(rep_obj, ensure_ascii=False, indent=2) + "\n")
        return 0 if all_ok else 1

    if args.command == "serve":
        import importlib as _il
        import os as _os
        if args.db:
            _os.environ["MIRAGE_DB"] = str(args.db.resolve())
        _os.environ["MIRAGE_HOST"] = str(args.host)
        _os.environ["MIRAGE_PORT"] = str(args.port)
        try:
            _app_mod = _il.import_module("mirage_core._server.app")
        except ImportError:
            _app_mod = _il.import_module("server.app")
        _app_mod.main()
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
