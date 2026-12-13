"""Reproduce the Stage 5 acute benchmark from author-deposited individual libraries.

Run twice in fresh processes; --compare-with requires matching inputs and results.
NumPy is needed only for this benchmark. See the README for data sources.
"""
from __future__ import annotations

import os

os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
import re
import shutil
import sqlite3
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

_SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = _SCRIPT_DIR.parents[1] if _SCRIPT_DIR.name == "_scripts" else _SCRIPT_DIR.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from mirage_core._runtime import discover_provenance_source_files, resolve_provenance_single_file
from mirage_core.atlas_sidecar import SIDECAR_FILENAME, get_biophysical_sidecar_atlas
from mirage_core.biophysics import (
    _ols_residualize_1d,
    _spearman_corr_1d,
    calibrate_perturbation_log2fc,
    evaluate_two_stage_biophysical_audit,
)
from mirage_core.presets import (
    ABLATION_LADDER_V1_24,
    CALIBRATION_COEFFICIENT_PROVENANCE,
    DEFAULT_CANONICAL_PRESET_ID,
    V1_25_0_CANONICAL_PRESET,
    V1_25_1_CANONICAL_PRESET,
    V1_25_2_CANONICAL_PRESET,
    V1_25_3_CANONICAL_PRESET,
    V1_25_4_CANONICAL_PRESET,
    build_ablation_solve_plan,
)
try:
    from scripts import benchmark_rank_contrast as ranking
    from scripts import run_benchmark_evaluation as B
except ModuleNotFoundError:  # pragma: no cover - installed PEP 517 wheel fallback
    from mirage_core._scripts import benchmark_rank_contrast as ranking  # type: ignore[no-redef]
    from mirage_core._scripts import run_benchmark_evaluation as B  # type: ignore[no-redef]

COHORTS = {"HeLa": ("GSE140217", 34, 5), "HEK293FT": ("GSE140218", 24, 3)}
MODES = (
    "continuous_langmuir",
    "loading_competition_only",
    "continuous_langmuir_v1_23",
    "continuous_langmuir_v1_23_5",
    "L3_Hamiltonian_Base_Raw",
    "L4_Plus_CDS_Sweep_Raw",
    "L5_Plus_KD_Orthogonal_S3_Raw",
    "L6_Plus_Nonconserved_Sponge_S1_Raw",
    "continuous_langmuir_v1_24_0",
    "continuous_langmuir_v1_24_1",
    "continuous_langmuir_v1_25_0",
    "continuous_langmuir_v1_25_1",
    "continuous_langmuir_v1_25_2",
    "continuous_langmuir_v1_25_2_eviction",
    "continuous_langmuir_v1_25_3",
    "continuous_langmuir_v1_25_3_eviction",
    "continuous_langmuir_v1_25_4",
    "continuous_langmuir_v1_25_4_eviction",
    "L7_minus_CDS",
    "L7_minus_S3",
    "L7_minus_S1",
    "L7_minus_Calibration",
    "L8_Plus_Ribosome_Shielding_Probe",
    "L9_Plus_Lineage_Stoichiometry_Probe",
)
SEQUENTIAL_ABLATION_CHAIN = (
    ("L0_Static_TargetScan", "TargetScan"),
    ("L1_AGO2_Calibrated_Linear", "Endogenous_Calibrated_Linear_TS"),
    ("L2_Loading_Competition_Only", "loading_competition_only"),
    ("L3_Hamiltonian_Base_Raw", "L3_Hamiltonian_Base_Raw"),
    ("L4_Plus_CDS_Sweep_Raw", "L4_Plus_CDS_Sweep_Raw"),
    ("L5_Plus_KD_Orthogonal_S3_Raw", "L5_Plus_KD_Orthogonal_S3_Raw"),
    ("L6_Plus_Nonconserved_Sponge_S1_Raw", "L6_Plus_Nonconserved_Sponge_S1_Raw"),
    ("L7_Full_Canonical_v1_25_4", "continuous_langmuir_v1_25_4"),
    ("L8_Plus_Ribosome_Shielding_Probe", "L8_Plus_Ribosome_Shielding_Probe"),
    ("L9_Plus_Lineage_Stoichiometry_Probe", "L9_Plus_Lineage_Stoichiometry_Probe"),
)
LOLO_DROP_ONE_PAIRS = (
    ("drop_CDS_30pct", "continuous_langmuir_v1_25_4", "L7_minus_CDS"),
    ("drop_KD_Orthogonal_S3", "continuous_langmuir_v1_25_4", "L7_minus_S3"),
    ("drop_Nonconserved_Sponge_S1", "continuous_langmuir_v1_25_4", "L7_minus_S1"),
    ("drop_Amplitude_Calibration", "continuous_langmuir_v1_25_4", "L7_minus_Calibration"),
)
METRICS = (
    "hits_up_at_20",
    "hits_down_at_20",
    "roc_up_all",
    "ap_up_all",
    "roc_down_all",
    "ap_down_all",
    "prec_up_1_5x",
    "rec_up_1_5x",
    "cand_count_up_1_5x",
    "prec_down_1_5x",
    "rec_down_1_5x",
    "cand_count_down_1_5x",
    "cal_slope_all",
)
SOURCE_FILES = discover_provenance_source_files(
    ROOT,
    extra_files=(
        "scripts/replay_geo_libraries.py",
        "scripts/run_benchmark_evaluation.py",
        "scripts/benchmark_rank_contrast.py",
        "server/analysis.py",
        f"data/sidecars/{SIDECAR_FILENAME}",
    ),
)


def digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def read_library_design(matrix, soft, cell):
    accession, count, n_batches = COHORTS[cell]
    with gzip.open(matrix, "rt") as fh:
        columns = next(csv.reader(fh, delimiter="\t"))[1:]
    records = {}
    sample_id = None
    with gzip.open(soft, "rt") as fh:
        for line in fh:
            if line.startswith("^"):
                sample_id = None
            if line.startswith("^SAMPLE = "):
                sample_id = line.strip().split(" = ")[1]
                if sample_id in records:
                    raise ValueError(f"Duplicate GEO sample {sample_id}")
                records[sample_id] = {}
            if sample_id and line.startswith("!Sample_characteristics_ch1 = "):
                key, sep, val = line.strip().split(" = ", 1)[1].partition(": ")
                if sep:
                    records[sample_id][key.lower()] = val
    design = []
    for col in columns:
        match = re.fullmatch(r"([a-z0-9]+)(?:_rep(\d+))?_batch(\d+)", col)
        if not match:
            raise ValueError(f"Unsupported library name {col}")
        cond, rep, batch = match.groups()
        matches = []
        for gsm, meta in records.items():
            guide = meta["mirna"].lower().replace("-", "")
            if guide == "let7a":
                guide = "let7"
            if (meta["cell line"] == cell and guide == cond and meta["batch"] == batch
                    and (rep is None or meta["rep"] == rep)):
                matches.append((gsm, meta["rep"]))
        if len(matches) != 1:
            raise ValueError(f"{accession}: ambiguous or missing SOFT match for {col}")
        gsm, rep = matches[0]
        design.append(dict(column=col, sampleId=gsm, condition=cond, biologicalReplicate=rep, batchId=batch))
    if (len(columns) != count or len(set(columns)) != count or len(records) != count
            or {r["sampleId"] for r in design} != records.keys()
            or len({r["batchId"] for r in design}) != n_batches
            or any(n != 2 for n in Counter(r["condition"] for r in design).values())):
        raise ValueError(f"{accession}: library coverage mismatch")
    return design


def joint_design(design, log_expression):
    """Residual variance for biological libraries under the additive batch + condition model."""
    import numpy as np
    x = np.column_stack([np.ones(len(design))] + [
        [int(row[field] == value) for row in design]
        for field in ("condition", "batchId") for value in sorted({r[field] for r in design})[1:]
    ])
    coeff, _, rank, _ = np.linalg.lstsq(x, log_expression.T, rcond=None)
    df = len(design) - rank
    if rank != x.shape[1] or df < 1:
        raise ValueError("Aliased batch/condition design or zero residual degrees of freedom")
    return (log_expression.T - x @ coeff).T, int(df)


def controls(design, condition):
    import numpy as np
    treated = [i for i, r in enumerate(design) if r["condition"] == condition]
    pools = [[i for i, r in enumerate(design) if r["condition"] != condition
              and r["batchId"] == design[t]["batchId"]] for t in treated]
    if not treated or not all(pools):
        raise ValueError(f"No within-batch comparator for {condition}")
    weights = np.zeros(len(design))
    for t, pool in zip(treated, pools):
        weights[t] += 1.0 / len(treated)
        weights[pool] -= 1.0 / (len(treated) * len(pool))
    return treated, pools, weights


def _run_single_contrast_modes(conn, db: Path, temp: Path, dbhash: str, pid: int, profile: dict, cell: str, guide: str, competition_tpm: dict, ctpm_keys: set[str]):
    preds_modes = {}
    configs = {}
    delta_occ_canonical = {}
    base_occ_canonical = {}
    oof_channels_canonical = {}
    eviction_canonical = {}
    _ = (
        ABLATION_LADDER_V1_24,
        DEFAULT_CANONICAL_PRESET_ID,
        V1_25_0_CANONICAL_PRESET,
        V1_25_1_CANONICAL_PRESET,
        V1_25_2_CANONICAL_PRESET,
        V1_25_3_CANONICAL_PRESET,
        V1_25_4_CANONICAL_PRESET,
    )
    cell_line_code = "HeLa" if cell == "HeLa" else "HEK293T"
    # `[P2-6]` Build virtual mRNA profile once per contrast and chain warm-start free-guide equilibrium across modes
    precomp_mrna = B.analysis_mod.build_mrna_profile_from_weights(
        competition_tpm, 250_000, seed=42, include_molecule_stream=False
    )
    warm_ff_a: dict[str, float] | None = None

    def _extract_raw_and_cal(pred_raw: dict[str, float], rows_b: list[dict]) -> tuple[dict[str, float], dict[str, float]]:
        cal_p = {
            str(r_b["Gene_Symbol"]): float(
                r_b["calibrated_log2_fold_change"]
                if r_b.get("calibrated_log2_fold_change") not in (None, "")
                else r_b["log2_fold_change"]
            )
            for r_b in (rows_b or [])
            if r_b.get("Gene_Symbol")
        }
        if not (ctpm_keys <= cal_p.keys()):
            cal_p = dict(pred_raw)
        return dict(pred_raw), cal_p

    for base_mode in ("continuous_langmuir", "loading_competition_only"):
        jid = hashlib.sha256(f"{cell}/{guide}/{base_mode}".encode()).hexdigest()[:32]
        st = B._make_state_v14(
            conn, db, temp, jid, pid, profile, competition_tpm,
            matching_mode=base_mode, site_overlap_mode="competitive", cached_db_hash=dbhash,
            tissue_code_override=cell_line_code, persist_disk=False,
            precomputed_mrna_profile_and_ranks=precomp_mrna,
            initial_f_free_by_guide=warm_ff_a,
        )
        eq_a_bm = st.get("perGuideEquilibriumDataA") or {}
        if eq_a_bm:
            warm_ff_a = {
                str(mk): float(vk["freeAgo2PerMrna"])
                for mk, vk in eq_a_bm.items()
                if isinstance(vk, dict) and float(vk.get("freeAgo2PerMrna", 0.0)) > 0.0
            } or warm_ff_a
        res = B.run_option_mirna_perturbation(
            db,
            dict(
                jobId=jid, _inMemoryState=st, mirna=guide, effect="mimic_35pct", tfCascadeMode="off",
                evaluateDoseStability=False, pointPredictionOnly=True,
                _skipDiskCsv=True, _returnInMemoryRows=True,
                counterfactualEquilibriumMode="fixed_endpoint_activities",
                isoformCooccurrenceAssumption="tandem_apa_nested",
            ),
            temp,
        )
        pred_b, *_ = B._read_pred_and_rows(temp, jid, res)
        if not ctpm_keys <= pred_b.keys():
            raise ValueError("Model output lacks evaluated genes")
        preds_modes[base_mode] = pred_b
        configs[base_mode] = st["effectiveModelConfigHash"]
        shutil.rmtree(temp / jid, ignore_errors=True)

    # Single Source of Truth (`R-04`): drive all ablation solves directly from `presets.build_ablation_solve_plan()`!
    for plan_grp in build_ablation_solve_plan():
        stag = str(plan_grp["solveTag"])
        s_opts = dict(plan_grp["options"])
        raw_targets = tuple(plan_grp["rawTargets"])
        cal_targets = tuple(plan_grp["calTargets"])
        rec_occ = bool(plan_grp["recordCanonicalOccupancy"])
        jid = hashlib.sha256(f"{cell}/{guide}/{stag}".encode()).hexdigest()[:32]
        st = B._make_state_v14(
            conn, db, temp, jid, pid, profile, competition_tpm,
            matching_mode=str(s_opts.get("matchingMode", "continuous_langmuir")),
            site_overlap_mode=str(s_opts.get("siteOverlapMode", "competitive")),
            cached_db_hash=dbhash,
            close_site_interaction_mode=str(s_opts.get("closeSiteInteractionMode", "boltzmann_cooperative_13nt")),
            steric_exclusion_gap_nt=int(s_opts.get("stericExclusionGapNt", 7)),
            continuous_survival_formula=str(s_opts.get("continuousSurvivalFormula", "coupled_steady_state_kinetic")),
            active_mirna_fraction=float(s_opts.get("activeMirnaFraction", 0.85)),
            apo_ago2_turnover_ratio=float(s_opts.get("apoAgo2TurnoverRatio", 2.5)),
            cds_decoy_demand_fraction=float(s_opts.get("cdsDecoyDemandFraction", 0.0)),
            post_binding_efficacy_mode=str(s_opts.get("postBindingEfficacyMode", "pure_context_orthogonal")),
            nonconserved_seed_sponge_fraction=float(s_opts.get("nonconservedSeedSpongeFraction", 0.0)),
            amplitude_calibration_mode=str(s_opts.get("amplitudeCalibrationMode", "rate_space_kinetic_calibrated")),
            stoichiometry_mode=str(s_opts.get("stoichiometryMode", "fixed_canonical")),
            local_accessibility_mode=str(s_opts.get("localAccessibilityMode", "off")),
            calibration_direct_gain=float(s_opts.get("calibrationDirectGain", 1.84)),
            calibration_indirect_gain=float(s_opts.get("calibrationIndirectGain", 2.25)),
            cds_sponge_overlap_mode=str(s_opts.get("cdsSpongeOverlapMode", "non_overlapping_r07")),
            tissue_code_override=cell_line_code,
            persist_disk=False,
            precomputed_mrna_profile_and_ranks=precomp_mrna,
            initial_f_free_by_guide=warm_ff_a,
        )
        eq_a_pl = st.get("perGuideEquilibriumDataA") or {}
        if eq_a_pl:
            warm_ff_a = {
                str(mk): float(vk["freeAgo2PerMrna"])
                for mk, vk in eq_a_pl.items()
                if isinstance(vk, dict) and float(vk.get("freeAgo2PerMrna", 0.0)) > 0.0
            } or warm_ff_a
        req_s = dict(
            jobId=jid, _inMemoryState=st, mirna=guide, effect="mimic_35pct", tfCascadeMode="off",
            evaluateDoseStability=False, pointPredictionOnly=True,
            _skipDiskCsv=True, _returnInMemoryRows=True,
            counterfactualEquilibriumMode="fixed_endpoint_activities",
            isoformCooccurrenceAssumption="tandem_apa_nested",
            closeSiteInteractionMode=str(s_opts.get("closeSiteInteractionMode", "boltzmann_cooperative_13nt")),
            stericExclusionGapNt=int(s_opts.get("stericExclusionGapNt", 7)),
            continuousSurvivalFormula=str(s_opts.get("continuousSurvivalFormula", "coupled_steady_state_kinetic")),
            activeMirnaFraction=float(s_opts.get("activeMirnaFraction", 0.85)),
            apoAgo2TurnoverRatio=float(s_opts.get("apoAgo2TurnoverRatio", 2.5)),
            cdsDecoyDemandFraction=float(s_opts.get("cdsDecoyDemandFraction", 0.0)),
            postBindingEfficacyMode=str(s_opts.get("postBindingEfficacyMode", "pure_context_orthogonal")),
            nonconservedSeedSpongeFraction=float(s_opts.get("nonconservedSeedSpongeFraction", 0.0)),
            amplitudeCalibrationMode=str(s_opts.get("amplitudeCalibrationMode", "rate_space_kinetic_calibrated")),
            stoichiometryMode=str(s_opts.get("stoichiometryMode", "fixed_canonical")),
            localAccessibilityMode=str(s_opts.get("localAccessibilityMode", "off")),
            calibrationDirectGain=float(s_opts.get("calibrationDirectGain", 1.84)),
            calibrationIndirectGain=float(s_opts.get("calibrationIndirectGain", 2.25)),
            cdsSpongeOverlapMode=str(s_opts.get("cdsSpongeOverlapMode", "non_overlapping_r07")),
        )
        res = B.run_option_mirna_perturbation(db, req_s, temp)
        pred_raw, rows_b, *_ = B._read_pred_and_rows(temp, jid, res)
        raw_p, cal_p = _extract_raw_and_cal(pred_raw, rows_b)
        for rm_name in raw_targets:
            if not ctpm_keys <= raw_p.keys():
                raise ValueError(f"Model {rm_name} lacks evaluated genes")
            preds_modes[rm_name] = raw_p
            configs[rm_name] = st["effectiveModelConfigHash"]
        for cm_name in cal_targets:
            if not ctpm_keys <= cal_p.keys():
                raise ValueError(f"Model {cm_name} lacks evaluated genes")
            preds_modes[cm_name] = cal_p
            configs[cm_name] = st["effectiveModelConfigHash"]
        if rec_occ:
            b_map_a = st.get("boundAgo2ByGeneDataA") or {}
            base_occ_canonical = {str(gk): float(b_map_a.get(gk, 0.0)) for gk in competition_tpm}
            for r_b in (rows_b or []):
                gs_b = str(r_b.get("Gene_Symbol") or "")
                if gs_b in ctpm_keys:
                    delta_occ_canonical[gs_b] = (
                        float(r_b.get("delta_bound_ago2_perturbed") or 0.0)
                        + float(r_b.get("delta_bound_ago2_sibling") or 0.0)
                        + float(r_b.get("delta_bound_ago2_other") or 0.0)
                    )
                    oof_channels_canonical[gs_b] = (
                        float(r_b.get("log2_fold_change") or 0.0),
                        float(r_b.get("perturbed_mirna_log2fc") or 0.0),
                        float(r_b.get("endogenous_displacement_log2fc") or 0.0),
                        float(
                            r_b.get("baseline_repression_headroom_raw_log2fc")
                            if r_b.get("baseline_repression_headroom_raw_log2fc") is not None
                            else (r_b.get("baseline_repression_headroom_log2fc") or 0.0)
                        ),
                    )
                    eviction_canonical[gs_b] = float(r_b.get("calibrated_ago2_eviction_log2fc") or 0.0)
            evic_full_map = {str(gk): 0.0 for gk in cal_p}
            for r_b in (rows_b or []):
                gs_e = str(r_b.get("Gene_Symbol") or "")
                if gs_e:
                    ev_raw_v = float(r_b.get("calibrated_ago2_eviction_log2fc") or 0.0)
                    cal_net_v = float(cal_p.get(gs_e, r_b.get("calibrated_log2_fold_change") or 0.0))
                    is_dir_e = bool(r_b.get("is_direct_target"))
                    evic_full_map[gs_e] = min(cal_net_v, ev_raw_v) if is_dir_e else ev_raw_v
            preds_modes["continuous_langmuir_v1_25_4_eviction"] = evic_full_map
            configs["continuous_langmuir_v1_25_4_eviction"] = st["effectiveModelConfigHash"]
        elif "continuous_langmuir_v1_25_3" in cal_targets:
            evic_v1253_map = {str(gk): 0.0 for gk in cal_p}
            for r_b in (rows_b or []):
                gs_e = str(r_b.get("Gene_Symbol") or "")
                if gs_e:
                    ev_raw_v = float(r_b.get("calibrated_ago2_eviction_log2fc") or 0.0)
                    cal_net_v = float(cal_p.get(gs_e, r_b.get("calibrated_log2_fold_change") or 0.0))
                    is_dir_e = bool(r_b.get("is_direct_target"))
                    evic_v1253_map[gs_e] = min(cal_net_v, ev_raw_v) if is_dir_e else ev_raw_v
            preds_modes["continuous_langmuir_v1_25_3_eviction"] = evic_v1253_map
            configs["continuous_langmuir_v1_25_3_eviction"] = st["effectiveModelConfigHash"]
        elif "continuous_langmuir_v1_25_2" in cal_targets:
            evic_v1252_map = {str(gk): 0.0 for gk in cal_p}
            for r_b in (rows_b or []):
                gs_e = str(r_b.get("Gene_Symbol") or "")
                if gs_e:
                    ev_raw_v = float(r_b.get("calibrated_ago2_eviction_log2fc") or 0.0)
                    cal_net_v = float(cal_p.get(gs_e, r_b.get("calibrated_log2_fold_change") or 0.0))
                    is_dir_e = bool(r_b.get("is_direct_target"))
                    evic_v1252_map[gs_e] = min(cal_net_v, ev_raw_v) if is_dir_e else ev_raw_v
            preds_modes["continuous_langmuir_v1_25_2_eviction"] = evic_v1252_map
            configs["continuous_langmuir_v1_25_2_eviction"] = st["effectiveModelConfigHash"]
        shutil.rmtree(temp / jid, ignore_errors=True)

    return preds_modes, configs, delta_occ_canonical, base_occ_canonical, oof_channels_canonical, eviction_canonical


def _run_worker_shard(spec_in: Path, spec_out: Path) -> None:
    payload = json.loads(spec_in.read_text(encoding="utf-8"))
    db = Path(payload["db"])
    dbhash = str(payload["dbhash"])
    pid = int(payload["pid"])
    profile = payload["profile"]
    cell = str(payload["cell"])
    out_by_cond = {}
    conn = sqlite3.connect(db.as_uri() + "?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    try:
        with tempfile.TemporaryDirectory() as wtmp:
            wtmp_p = Path(wtmp)
            for item in payload["tasks"]:
                cond = item["cond"]
                guide = item["guide"]
                comp_tpm = item["competition_tpm"]
                ctpm_set = set(item["ctpm_keys"])
                p_modes, cfgs, d_occ, b_occ, oof_chs, evic_c = _run_single_contrast_modes(
                    conn, db, wtmp_p, dbhash, pid, profile, cell, guide, comp_tpm, ctpm_set
                )
                out_by_cond[cond] = {
                    "preds": p_modes,
                    "configs": cfgs,
                    "delta_occ": d_occ,
                    "base_occ": b_occ,
                    "oof_channels": oof_chs,
                    "eviction": evic_c,
                }
                print(f"{cell} {cond}: {len(ctpm_set)} genes", flush=True)
    finally:
        conn.close()
    spec_out.write_text(json.dumps(out_by_cond, ensure_ascii=False), encoding="utf-8")


def run(args):
    import numpy as np
    db, bench, geo = args.db.resolve(), args.bench_dir, args.library_dir
    dbhash = B.compute_reference_db_content_hash(db)
    conn = sqlite3.connect(db.as_uri() + "?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    profiles = B.load_gse303781_mirna_profiles(conn, bench)
    families, sites = B._build_family_target_wcs_map(conn)
    gran, contrasts, scores, input_hashes = {}, [], {}, {}
    for name in ("hg19_refFlat.txt.gz", "hg38_refFlat.txt.gz", "GSE140218_gtf.gz",
                 "GSE140217_batchnorm.txt.gz", "GSE140218_batchnorm.txt.gz", "GSE303781_miR_counts.csv.gz"):
        input_hashes[name] = B._sha256_file(bench / name)
    n_workers = max(1, int(getattr(args, "workers", 0) or min(8, os.cpu_count() or 1)))
    with tempfile.TemporaryDirectory() as temp:
        temp = Path(temp)
        for cell, (accession, _, _) in COHORTS.items():
            matrix, soft = (geo / f"{accession}_{suffix}" for suffix in ("logtpm.tsv.gz", "family.soft.gz"))
            design = read_library_design(matrix, soft, cell)
            for f in (matrix, soft):
                input_hashes[f.name] = B._sha256_file(f)
            hela = cell == "HeLa"
            guides = B.ACUTE_HELA_GUIDES if hela else B.ACUTE_HEK_GUIDES
            legacy = B.load_gse140217_hela_refseq_direct(conn, bench) if hela else B.load_gse140218_hek293_transfections(bench)
            identifier = "refseq_accession" if hela else "ensembl_transcript"
            spec = dict(inputScale="ln", pseudocount=0, identifierType=identifier, libraryDesign=design)
            ds = B.load_replicate_library_matrix_override(matrix, legacy["columns"], scale_spec=spec,
                    id_to_gene=legacy["nm_to_sym" if hela else "enst_to_gene"])
            totals = [row["fullLibraryDenominatorBeforeMapping"] for row in ds["per_library_mapped_unmapped_audit"]]
            if len(totals) != len(design) or any(abs(total - 1_000_000) > 0.01 for total in totals):
                raise ValueError("Deposited logTPM scale does not reconstruct one million TPM per library")
            genes = ds["genes"]
            sample_values = {gsm: block[:, j] for cond, block in ds["replicates_by_condition"].items()
                             for j, gsm in enumerate(ds["sample_ids_by_condition"][cond])}
            expr = np.column_stack([sample_values[r["sampleId"]] for r in design])
            if not np.isfinite(expr).all() or set(guides) != set(legacy["columns"]) - {"lsy6"}:
                raise ValueError("Incomplete acute expression matrix or guide mapping")
            log_expr = np.log2(expr + 0.1)
            residual, df = joint_design(design, log_expr)
            profile = profiles["HeLa" if hela else "HEK_293T"]
            cal = B.calibrate_mirna_weights_for_ago2(conn, profile, "calibrated")
            pid = B.get_pid(conn, "endometrium", "cancer") if hela else B.get_pid(conn, "kidney", "normal")
            gran.update({f"parsedLibraryColumnCount_{cell}": len(design), f"libraryDesign_{cell}": design,
                         f"libraryMatrixSha256_{cell}": input_hashes[matrix.name],
                         f"residualDf_{cell}": df, f"mappedGenes_{cell}": len(genes)})
            batches = sorted({r["batchId"] for r in design})
            batch_index = [batches.index(r["batchId"]) for r in design]
            signs = np.array(list(itertools.product((-1, 1), repeat=len(batches))))[:, batch_index]
            study_score_differences = {f"{mode}/{metric}": [] for mode in MODES for metric in ranking.METRICS}

            sorted_guides = sorted(guides.items())
            prepped_by_cond = {}
            for cond, guide in sorted_guides:
                treated, pools, w = controls(design, cond)
                base = np.mean([np.mean(expr[:, pool], axis=1) for pool in pools], axis=0)
                competition_tpm = {g: float(v) for g, v in zip(genes, base) if v > 0}
                ctpm = {g: v for g, v in competition_tpm.items() if v >= 1}
                prepped_by_cond[cond] = (guide, treated, pools, w, competition_tpm, ctpm)

            solved_by_cond = {}
            if n_workers > 1 and len(sorted_guides) > 1:
                eff_w = min(n_workers, len(sorted_guides))
                procs = []
                shard_outs = []
                script_self = str(Path(__file__).resolve())
                for s_idx in range(eff_w):
                    shard_items = sorted_guides[s_idx::eff_w]
                    in_p = temp / f"shard_in_{cell}_{s_idx}.json"
                    out_p = temp / f"shard_out_{cell}_{s_idx}.json"
                    in_p.write_text(
                        json.dumps(
                            {
                                "db": str(db),
                                "dbhash": dbhash,
                                "pid": pid,
                                "profile": profile,
                                "cell": cell,
                                "tasks": [
                                    {
                                        "cond": c_k,
                                        "guide": g_k,
                                        "competition_tpm": prepped_by_cond[c_k][4],
                                        "ctpm_keys": sorted(prepped_by_cond[c_k][5]),
                                    }
                                    for c_k, g_k in shard_items
                                ],
                            },
                            ensure_ascii=False,
                        ),
                        encoding="utf-8",
                    )
                    procs.append(subprocess.Popen([sys.executable, script_self, "--worker-spec", str(in_p), str(out_p)]))
                    shard_outs.append(out_p)
                rc_list = [p.wait() for p in procs]
                if any(rc != 0 for rc in rc_list):
                    raise RuntimeError(f"Replay worker shard failed for {cell}: {rc_list}")
                for out_p in shard_outs:
                    solved_by_cond.update(json.loads(out_p.read_text(encoding="utf-8")))
            else:
                for cond, guide in sorted_guides:
                    _, _, _, _, competition_tpm, ctpm = prepped_by_cond[cond]
                    p_modes, cfgs, d_occ, b_occ, oof_chs, evic_c = _run_single_contrast_modes(
                        conn, db, temp, dbhash, pid, profile, cell, guide, competition_tpm, set(ctpm)
                    )
                    solved_by_cond[cond] = {
                        "preds": p_modes,
                        "configs": cfgs,
                        "delta_occ": d_occ,
                        "base_occ": b_occ,
                        "oof_channels": oof_chs,
                        "eviction": evic_c,
                    }
                    print(f"{cell} {cond}: {len(ctpm)} genes", flush=True)

            for cond, guide in sorted_guides:
                _, treated, pools, w, competition_tpm, ctpm = prepped_by_cond[cond]
                estimated = log_expr @ w
                observed = {g: float(v) for g, v in zip(genes, estimated) if g in ctpm}
                fam = set(families.get(guide, []))
                direct = {g: -max(sites[f].get(g, 0) for f in fam) for g in ctpm if any(g in sites[f] for f in fam)}
                preds = {"TargetScan": direct, "Endogenous_Calibrated_Linear_TS":
                         B.compute_parameter_free_endogenous_score(cal, fam, direct, set(ctpm), families, sites)}
                preds.update(solved_by_cond[cond]["preds"])
                configs = solved_by_cond[cond]["configs"]
                d_occ_c = solved_by_cond[cond].get("delta_occ") or {}
                b_occ_c = solved_by_cond[cond].get("base_occ") or {}
                oof_chs_c = solved_by_cond[cond].get("oof_channels") or {}
                evic_map_c = solved_by_cond[cond].get("eviction") or {}
                vals = {}
                for model, pred in preds.items():
                    ev = B.evaluate_perturbation_metrics_v14(observed, pred, set(direct), set(), math.log2(1.5),
                                                             is_calibrated_lfc=model in MODES)
                    vals[model] = {k: None if ev.get(k) is None else round(float(ev[k]), 8) for k in METRICS}
                # G-14: Zero-Site Blind-Spot (`MRE_pert == 0`) indirect derepression evaluation
                nontarget_obs = {g: float(observed[g]) for g in ctpm if g not in direct}
                zero_site_metrics = {}
                for zs_m, zs_pred_src in (
                    ("TargetScan", {g: 0.0 for g in nontarget_obs}),
                    ("loading_competition_only", {g: float(preds["loading_competition_only"][g]) for g in nontarget_obs}),
                    ("continuous_langmuir_v1_25_3_eviction", {g: float(preds["continuous_langmuir_v1_25_3_eviction"].get(g, preds["continuous_langmuir_v1_25_3"][g])) for g in nontarget_obs}),
                    ("continuous_langmuir_v1_25_4_eviction", {g: float(evic_map_c.get(g, preds["continuous_langmuir_v1_25_4"][g])) for g in nontarget_obs}),
                ):
                    ev_zs = B.evaluate_perturbation_metrics_v14(
                        nontarget_obs, zs_pred_src, set(), set(), math.log2(1.5), is_calibrated_lfc=True
                    )
                    phys_cands = [g for g, pv in zs_pred_src.items() if pv >= 0.25]
                    phys_tp = sum(1 for g in phys_cands if nontarget_obs[g] >= 0.25)
                    zero_site_metrics[zs_m] = {
                        "roc_up_zero_site": round(float(ev_zs["roc_up_all"]), 8) if ev_zs.get("roc_up_all") is not None else None,
                        "ap_up_zero_site": round(float(ev_zs["ap_up_all"]), 8) if ev_zs.get("ap_up_all") is not None else None,
                        "hits_up_at_20_zero_site": round(float(ev_zs["hits_up_at_20"]), 8) if ev_zs.get("hits_up_at_20") is not None else None,
                        "physiological_up_0_25_cand_count": len(phys_cands),
                        "physiological_up_0_25_precision": round(phys_tp / len(phys_cands), 8) if phys_cands else None,
                    }
                eval_genes = sorted(observed)
                indexes = {g: i for i, g in enumerate(genes)}
                eidx = [indexes[g] for g in eval_genes]
                w_pert = signs * w
                bootstrap_lfc = estimated[eidx] + w_pert @ residual[eidx].T
                for metric, sign in zip(ranking.METRICS, (1, -1)):
                    masks = sign * bootstrap_lfc >= math.log2(1.5)
                    base_top = ranking.top_weights(preds[ranking.LINEAR], eval_genes, sign)
                    for mode in MODES:
                        top = ranking.top_weights(preds[mode], eval_genes, sign)
                        delta = np.array([top.get(g, 0.0) - base_top.get(g, 0.0) for g in eval_genes])
                        study_score_differences[f"{mode}/{metric}"].append(masks @ delta)
                panel = [i for i,g in enumerate(genes) if g in direct]
                ci = effect = None
                if panel:
                    effect = float(estimated[panel].mean())
                    se = np.linalg.norm(residual[panel].mean(axis=0)) * np.linalg.norm(w) / math.sqrt(df)
                    half = B.analysis_mod._student_t_crit_975(df) * se
                    ci = [round(effect-half, 9), round(effect+half, 9)]
                    effect = round(effect, 9)
                # Per-batch replicate FWL Spearmans for strictly disjoint batch-block sign-flip & library-level delete-1-batch jackknife
                wb_sp_by_batch = {}
                d_occ_vec_e = [float(d_occ_c.get(g, 0.0)) for g in eval_genes]
                p_l7_vec_e = [float(preds["continuous_langmuir_v1_25_4"][g]) for g in eval_genes]
                res_pred_e = _ols_residualize_1d(p_l7_vec_e, [d_occ_vec_e]) if len(eval_genes) >= 8 else []
                for t_i, pool_i in zip(treated, pools):
                    b_tag = f"{cell}:batch{design[t_i]['batchId']}"
                    wb_lfc_e = (log_expr[eidx, t_i] - np.mean(log_expr[eidx][:, pool_i], axis=1)).tolist()
                    if len(eval_genes) >= 8:
                        res_obs_b = _ols_residualize_1d(wb_lfc_e, [d_occ_vec_e])
                        wb_sp_by_batch[b_tag] = float(_spearman_corr_1d(res_pred_e, res_obs_b))
                rec = dict(cohort=cell, condition=cond, guide=guide, configHashes=configs, nGenes=len(ctpm),
                           competitionBackgroundGeneCount=len(competition_tpm),
                           geneSetSha256=B._sha256_gene_list(set(ctpm)), directTargets=len(direct),
                           directMeanLog2FC=effect, directMeanCi95=ci, residualDf=df,
                           controlType="within_batch_other_transfections_LOO", treated=[design[i]["sampleId"] for i in treated],
                           controlsByTreated=[[design[i]["sampleId"] for i in pool] for pool in pools],
                           metrics=vals,
                           zeroSiteBlindSpotMetrics=zero_site_metrics,
                           _fwlTriples=[(float(d_occ_c.get(g, 0.0)), float(preds["continuous_langmuir_v1_25_4"][g]), float(observed[g])) for g in eval_genes],
                           _wbFwlSpearmanByBatch=wb_sp_by_batch,
                           _oofPayload=(dict(observed), set(direct), dict(oof_chs_c), dict(ctpm)),
                           _baseOccSample=(competition_tpm, b_occ_c) if (hela and cond == sorted_guides[0][0]) else None)
                matched_pairs = [(t, c) for t in treated for c, lib in enumerate(design)
                                 if lib["condition"] == "lsy6" and lib["batchId"] == design[t]["batchId"]]
                lsy_observed = {}
                if matched_pairs:
                    lsy_lfc = np.mean([log_expr[:, t] - log_expr[:, c] for t, c in matched_pairs], axis=0)
                    lsy_observed = {g: float(v) for g, v in zip(genes, lsy_lfc) if g in ctpm}
                rec["measuredNegativeControl"] = {
                    "matchedTreatedLibraryCount": len({t for t, _ in matched_pairs}),
                    "rankSource": "fixed_within_batch_other_transfections_LOO",
                    "metricsOnSameGeneSet": {
                        m: {key: value for key, value in B.evaluate_perturbation_metrics_v14(
                            lsy_observed, pred, set(direct), set(), math.log2(1.5),
                            is_calibrated_lfc=m in MODES).items() if key in ranking.METRICS}
                        for m, pred in preds.items()
                    } if lsy_observed else None,
                    "condition": "lsy6" if hela else None,
                    "matchedSamplePairs": [[design[t]["sampleId"], design[c]["sampleId"]] for t, c in matched_pairs],
                    "sameBatchDirectMeanLog2FC": (
                        round(float(np.mean([np.mean(log_expr[panel,t] - log_expr[panel,c])
                                            for t,c in matched_pairs])), 9) if matched_pairs and panel else None),
                }
                contrasts.append(rec)
            if hela and any(r["condition"] == "lsy6" for r in design):
                lsy_trt, lsy_pools, lsy_w = controls(design, "lsy6")
                lsy_est = log_expr @ lsy_w
                lsy_base = np.mean([np.mean(expr[:, pool], axis=1) for pool in lsy_pools], axis=0)
                lsy_genes = [g for g, v in zip(genes, lsy_base) if v >= 1.0]
                lsy_obs = {g: float(v) for g, v in zip(genes, lsy_est) if g in set(lsy_genes)}
                gran["lsy6StandaloneNegativeControlContrast_HeLa"] = {
                    "condition": "lsy6",
                    "treatedSampleIds": [design[i]["sampleId"] for i in lsy_trt],
                    "nEvaluatedGenes": len(lsy_obs),
                    "observedUp1_5xGeneCount": sum(1 for v in lsy_obs.values() if v >= math.log2(1.5)),
                    "observedDown1_5xGeneCount": sum(1 for v in lsy_obs.values() if v <= -math.log2(1.5)),
                    "medianAbsLog2FC": round(float(np.median(np.abs(list(lsy_obs.values())))), 6) if lsy_obs else 0.0,
                }
            gran[f"pairedModelBatchSensitivity_{cell}"] = {
                "method": "joint_Rademacher_batch_residual_perturbation_fixed_ranks",
                "rankRecomputationStatus": "conditional_on_fixed_ranks_unless_recomputed",
                "batchCount": len(batches),
                "signPatterns": len(signs),
                "qualification": "few_batches_descriptive_not_confirmatory",
                "central95PercentOfPatterns": {
                    key: np.quantile(np.mean(rows, axis=0), [0.025, 0.975]).round(8).tolist()
                    for key, rows in study_score_differences.items()
                },
            }
    conn.close()
    atlas_v124 = get_biophysical_sidecar_atlas()
    fwl_contrast_records = []
    occ_preview_rows = []
    oof_records = []
    wb_sps_by_batch_all: dict[str, list[float]] = {}
    contrast_wb_maps: list[tuple[str, dict[str, float], float]] = []
    for r in contrasts:
        fwl_triples = r.pop("_fwlTriples", None) or []
        wb_b_map = r.pop("_wbFwlSpearmanByBatch", None) or {}
        oof_tup = r.pop("_oofPayload", None)
        base_occ_tup = r.pop("_baseOccSample", None)
        cid_s = f"{r['cohort']}:{r['condition']}"
        fwl_contrast_records.append({"contrastId": cid_s, "genes": fwl_triples})
        if len(fwl_triples) >= 8:
            d_v = [float(t[0]) for t in fwl_triples]
            p_v = [float(t[1]) for t in fwl_triples]
            y_v = [float(t[2]) for t in fwl_triples]
            c_sp = float(_spearman_corr_1d(_ols_residualize_1d(p_v, [d_v]), _ols_residualize_1d(y_v, [d_v])))
        else:
            c_sp = 0.0
        contrast_wb_maps.append((cid_s, wb_b_map, c_sp))
        for bk, sp_bv in wb_b_map.items():
            wb_sps_by_batch_all.setdefault(bk, []).append(float(sp_bv))
        if oof_tup is not None:
            oof_records.append((r["cohort"], r["condition"], oof_tup[0], oof_tup[1], oof_tup[2], oof_tup[3]))
        if base_occ_tup is not None and not occ_preview_rows:
            ctpm_s, b_occ_s = base_occ_tup
            for gk, tv in sorted(ctpm_s.items()):
                gk_u = str(gk).strip().upper()
                occ_preview_rows.append(
                    {
                        "Gene_Symbol": gk_u,
                        "dataA_tpm": float(tv),
                        "baseline_bound_ago2_per_mrna": float(b_occ_s.get(gk, 0.0)),
                        "utr_length_nt": float(atlas_v124.gene_utr_length_nt.get(gk_u, 1280.0)),
                        "local_au_fraction": atlas_v124.gene_utr_au_fraction.get(gk_u),
                    }
                )
    ordered_batch_ids = sorted(wb_sps_by_batch_all.keys())
    tot_wb_reps = max(1, sum(len(v) for v in wb_sps_by_batch_all.values()))
    batch_audit_records = []
    lob_jackknife_means = []
    for bk in ordered_batch_ids:
        b_vals = wb_sps_by_batch_all[bk]
        z_b = float(sum(b_vals) / len(b_vals))
        w_b = float(sum(b_vals) / tot_wb_reps)
        batch_audit_records.append(
            {
                "batchId": bk,
                "nReplicateContrasts": len(b_vals),
                "withinBatchMeanFwlSpearman": z_b,
                "batchContributionToGrandMean": w_b,
            }
        )
        # Library-level delete-1-batch block jackknife across all 28 contrasts when batch `bk` is completely dropped
        lob_c_sps = []
        for _cid_s, wb_map_k, full_sp_k in contrast_wb_maps:
            if bk not in wb_map_k:
                lob_c_sps.append(full_sp_k)
            else:
                rem_sps = [sv for b_other, sv in wb_map_k.items() if b_other != bk]
                if rem_sps:
                    lob_c_sps.append(float(sum(rem_sps) / len(rem_sps)))
        lob_jackknife_means.append(float(sum(lob_c_sps) / max(1, len(lob_c_sps))))
    two_stage_audit = evaluate_two_stage_biophysical_audit(
        contrast_records=fwl_contrast_records,
        gene_occupancy_rows=occ_preview_rows,
        batch_records=batch_audit_records,
        leave_one_batch_out_means=lob_jackknife_means,
    )

    # G-13 & D-05: Symmetric Out-of-Fold LOPO (28-fold) and Cross-Cell-Line LOCO (2-fold: HeLa <-> HEK293FT) Calibration Audit
    # Uses label-free physical baseline-TPM simplex closure `Delta_simplex(gd, gi) = -log2(sum_g (TPM_0,g / sum TPM_0) * 2^{y_open_g})`
    # identically in BOTH training and held-out test folds (`0` test-fold RNA-seq labels!), plus transparent audit of within-batch
    # LOO-mimic shared-control eviction cancellation (`(M_b - 1) / M_b` common endogenous displacement subtracted by mimic controls).
    def _predict_open_and_closed_lfc_for_contrast(
        ctpm_map: dict[str, float],
        obs_keys,
        dir_set: set[str],
        chs_map: dict[str, tuple[float, float, float, float]],
        gd: float,
        gi: float,
    ) -> tuple[dict[str, float], float]:
        y_open_map: dict[str, float] = {}
        w_tot = 0.0
        w_surv = 0.0
        for gk in obs_keys:
            raw_v, p_ch, i_ch, hr_v = chs_map.get(gk, (0.0, 0.0, 0.0, 0.0))
            hr_kin = (
                math.log2(1.0 + max(0.0, float(gi)) * (math.pow(2.0, min(6.0, hr_v)) - 1.0))
                if hr_v > 0.0
                else 0.0
            )
            yo = calibrate_perturbation_log2fc(
                raw_v,
                is_direct_target=(gk in dir_set),
                direct_gain=gd,
                indirect_gain=gi,
                calibration_mode="rate_space_kinetic_calibrated",
                perturbed_mirna_log2fc=p_ch,
                endogenous_displacement_log2fc=i_ch,
                max_post_transcriptional_headroom_log2fc=hr_kin,
            )
            y_open_map[gk] = yo
            tpm0 = max(0.0, float(ctpm_map.get(gk, 0.0)))
            if tpm0 > 0.0:
                w_tot += tpm0
                w_surv += tpm0 * math.pow(2.0, max(-8.0, min(8.0, yo)))
        simplex_shift = -math.log2(max(1e-12, w_surv / w_tot)) if w_tot > 0.0 else 0.0
        y_closed_map = {gk: yo + simplex_shift for gk, yo in y_open_map.items()}
        return y_closed_map, simplex_shift

    def _fit_channel_gains_ols(train_indices: list[int]) -> tuple[float, float]:
        gd_cur, gi_cur = 1.84, 2.25
        for _it_ols in range(2):
            num_d = den_d = num_i = den_i = 0.0
            for idx_tr in train_indices:
                _coh, _cnd, obs_tr, dir_tr, chs_tr, ctpm_tr = oof_records[idx_tr]
                _, sim_shift = _predict_open_and_closed_lfc_for_contrast(ctpm_tr, obs_tr.keys(), dir_tr, chs_tr, gd_cur, gi_cur)
                for gk, y_obs in obs_tr.items():
                    y_open_est = float(y_obs) - sim_shift
                    raw_v, p_ch, i_ch, hr_v = chs_tr.get(gk, (0.0, 0.0, 0.0, 0.0))
                    if gk in dir_tr and p_ch < -1e-4:
                        num_d += p_ch * y_open_est
                        den_d += p_ch * p_ch
                    elif gk not in dir_tr and i_ch > 0.005 and hr_v >= 0.03:
                        num_i += i_ch * y_open_est
                        den_i += i_ch * i_ch
            gd_cur = max(0.8, min(3.2, (num_d / den_d) if den_d > 1e-9 else 1.84))
            gi_cur = max(0.8, min(3.5, (num_i / den_i) if den_i > 1e-9 else 2.25))
        return round(float(gd_cur), 4), round(float(gi_cur), 4)

    def _score_contrast_with_gains(idx_te: int, gd: float, gi: float) -> dict[str, float]:
        _coh, _cnd, obs_te, dir_te, chs_te, ctpm_te = oof_records[idx_te]
        pred_te, sim_shift_te = _predict_open_and_closed_lfc_for_contrast(ctpm_te, obs_te.keys(), dir_te, chs_te, gd, gi)
        sq_errs = [(float(y_obs) - pred_te[gk]) ** 2 for gk, y_obs in obs_te.items()]
        ev_te = B.evaluate_perturbation_metrics_v14(obs_te, pred_te, dir_te, set(), math.log2(1.5), is_calibrated_lfc=True)
        return {
            "cal_slope_all": float(ev_te["cal_slope_all"]) if ev_te.get("cal_slope_all") is not None else 0.0,
            "rmse_all": math.sqrt(sum(sq_errs) / max(1, len(sq_errs))),
            "simplexClosureShiftLog2FC": round(float(sim_shift_te), 6),
            "cand_count_down_1_5x": float(ev_te.get("cand_count_down_1_5x") or 0.0),
            "cand_count_up_1_5x": float(ev_te.get("cand_count_up_1_5x") or 0.0),
            "prec_down_1_5x": float(ev_te["prec_down_1_5x"]) if ev_te.get("prec_down_1_5x") is not None else float("nan"),
        }

    lopo_fold_rows = []
    for k_oof in range(len(oof_records)):
        tr_idx = [j for j in range(len(oof_records)) if j != k_oof]
        gd_k, gi_k = _fit_channel_gains_ols(tr_idx)
        sc_k = _score_contrast_with_gains(k_oof, gd_k, gi_k)
        lopo_fold_rows.append({"cohort": oof_records[k_oof][0], "condition": oof_records[k_oof][1], "fittedDirectGain": gd_k, "fittedIndirectGain": gi_k, **sc_k})

    hela_idxs = [j for j, r_o in enumerate(oof_records) if r_o[0] == "HeLa"]
    hek_idxs = [j for j, r_o in enumerate(oof_records) if r_o[0] == "HEK293FT"]
    gd_train_hela, gi_train_hela = _fit_channel_gains_ols(hela_idxs)
    gd_train_hek, gi_train_hek = _fit_channel_gains_ols(hek_idxs)
    loco_on_hek = [_score_contrast_with_gains(j, gd_train_hela, gi_train_hela) for j in hek_idxs]
    loco_on_hela = [_score_contrast_with_gains(j, gd_train_hek, gi_train_hek) for j in hela_idxs]
    loco_all = loco_on_hela + loco_on_hek

    def _agg_oof(rows_o: list[dict]) -> dict[str, float | None]:
        out_a = {}
        for k_o in ("cal_slope_all", "rmse_all", "cand_count_down_1_5x", "cand_count_up_1_5x", "prec_down_1_5x"):
            vs = [float(x[k_o]) for x in rows_o if math.isfinite(float(x[k_o]))]
            out_a[k_o] = round(float(np.mean(vs)), 6) if vs else None
        return out_a

    calibration_oof_audit = {
        "closureMethodology": "symmetric_train_and_test_label_free_baseline_tpm_simplex_closure",
        "fixedCanonicalGains": {
            "directGain": 1.84,
            "indirectGain": 2.25,
            "referenceContrastType": "mock_controlled_perturbation_vs_untransfected_or_mock_baseline",
        },
        "looSharedMimicControlAttenuationNote": (
            "In GSE140217/GSE140218 acute28 contrasts, each comparator pool consists of other exogenous miRNA transfections "
            "within the same batch (within_batch_other_transfections_LOO) rather than an untransfected/mock control; because "
            "every comparator mimic library also displaces ~27% of endogenous AGO2 guides, shared endogenous eviction cancels "
            "in LOO-mimic contrasts relative to true Mock-referenced transfections (EXT-02 GSE52530/GSE197483)."
        ),
        "leaveOnePerturbationOut28Fold": {
            "nFolds": len(lopo_fold_rows),
            "macroMeanOutOfFold": _agg_oof(lopo_fold_rows),
            "meanFittedDirectGain": round(float(np.mean([x["fittedDirectGain"] for x in lopo_fold_rows])), 4),
            "meanFittedIndirectGain": round(float(np.mean([x["fittedIndirectGain"] for x in lopo_fold_rows])), 4),
        },
        "leaveOneCellLineOut2Fold": {
            "trainHeLa16_evalHEK293FT12": {
                "fittedDirectGain": gd_train_hela,
                "fittedIndirectGain": gi_train_hela,
                "heldOutMetrics": _agg_oof(loco_on_hek),
            },
            "trainHEK293FT12_evalHeLa16": {
                "fittedDirectGain": gd_train_hek,
                "fittedIndirectGain": gi_train_hek,
                "heldOutMetrics": _agg_oof(loco_on_hela),
            },
            "macroMean28CrossCellLine": _agg_oof(loco_all),
        },
    }

    zero_site_macro: dict[str, dict[str, float | None]] = {}
    for zs_m in ("TargetScan", "loading_competition_only", "continuous_langmuir_v1_25_3_eviction", "continuous_langmuir_v1_25_4_eviction"):
        zero_site_macro[zs_m] = {}
        for zk in ("roc_up_zero_site", "ap_up_zero_site", "hits_up_at_20_zero_site", "physiological_up_0_25_cand_count", "physiological_up_0_25_precision"):
            zvs = [
                float(r["zeroSiteBlindSpotMetrics"][zs_m][zk])
                for r in contrasts
                if r["zeroSiteBlindSpotMetrics"][zs_m].get(zk) is not None
                and math.isfinite(float(r["zeroSiteBlindSpotMetrics"][zs_m][zk]))
            ]
            zero_site_macro[zs_m][zk] = round(float(np.mean(zvs)), 8) if zvs else None

    for model in contrasts[0]["metrics"]:
        scores[model] = {}
        for k in METRICS:
            vals_k = [
                float(r["metrics"][model][k])
                for r in contrasts
                if r["metrics"][model].get(k) is not None and math.isfinite(float(r["metrics"][model][k]))
            ]
            scores[model][k] = round(float(np.mean(vals_k)), 8) if vals_k else None

    def _pair_delta_ledger(m_to: str, m_from: str) -> dict:
        out_m = {}
        for mk in ("hits_up_at_20", "hits_down_at_20", "roc_up_all", "ap_up_all", "cand_count_up_1_5x", "cal_slope_all"):
            ds = []
            imp = wor = tie = 0
            for r in contrasts:
                va = r["metrics"][m_to].get(mk)
                vb = r["metrics"][m_from].get(mk)
                if va is None or vb is None:
                    continue
                dv = float(va) - float(vb)
                ds.append(dv)
                if mk == "cal_slope_all":
                    err_a, err_b = abs(float(va) - 1.0), abs(float(vb) - 1.0)
                    if err_a < err_b - 1e-9:
                        imp += 1
                    elif err_a > err_b + 1e-9:
                        wor += 1
                    else:
                        tie += 1
                else:
                    if dv > 1e-9:
                        imp += 1
                    elif dv < -1e-9:
                        wor += 1
                    else:
                        tie += 1
            out_m[mk] = {
                "meanDelta": round(float(np.mean(ds)), 8) if ds else None,
                "improvedCount": imp,
                "worsenedCount": wor,
                "tiedCount": tie,
            }
        return out_m

    seq_transitions = []
    for idx_c in range(1, len(SEQUENTIAL_ABLATION_CHAIN)):
        prev_lbl, prev_key = SEQUENTIAL_ABLATION_CHAIN[idx_c - 1]
        cur_lbl, cur_key = SEQUENTIAL_ABLATION_CHAIN[idx_c]
        seq_transitions.append({
            "fromLayer": prev_lbl,
            "toLayer": cur_lbl,
            "fromModelKey": prev_key,
            "toModelKey": cur_key,
            "metricsDelta": _pair_delta_ledger(cur_key, prev_key),
        })
    lolo_contrasts = []
    for drop_lbl, full_k, minus_k in LOLO_DROP_ONE_PAIRS:
        lolo_contrasts.append({
            "ablationId": drop_lbl,
            "fullModelKey": full_k,
            "ablatedModelKey": minus_k,
            "contributionFullMinusAblated": _pair_delta_ledger(full_k, minus_k),
        })
    stepwise_ledger = {
        "evaluationScope": "58_deposited_libraries_28_batch_matched_acute_contrasts_uncensored_gains_and_losses",
        "sequentialLayerChain": [
            {"layerId": lbl, "modelKey": mk, "macroMean28": scores.get(mk)}
            for lbl, mk in SEQUENTIAL_ABLATION_CHAIN
        ],
        "sequentialTransitions": seq_transitions,
        "dropOneLoloContrasts": lolo_contrasts,
    }

    manifest = dict(externalEvidenceSchemaVersion=B.EXTERNAL_EVIDENCE_SCHEMA_VERSION, modelVersion=B.MODEL_VERSION,
        analysisStateSchemaVersion=B.ANALYSIS_STATE_SCHEMA_VERSION, codeProvenanceVersion=B.CODE_PROVENANCE_VERSION,
        referenceDbContentHash=dbhash, codeFilesSha256={name: B._sha256_file(resolve_provenance_single_file(name, ROOT) or (ROOT / name)) for name in SOURCE_FILES},
        calibrationCoefficientProvenance=dict(CALIBRATION_COEFFICIENT_PROVENANCE),
        geoBenchmarkInputsSha256=input_hashes, acute28EffectiveConfigHashes=sorted({v for r in contrasts for v in r["configHashes"].values()}),
        acute28EvaluatedGeneSetsDigestSha256=digest([r["geneSetSha256"] for r in contrasts]),
        acute28ControlDefinitionsDigestSha256=digest([[r["treated"],r["controlsByTreated"]] for r in contrasts]))
    report = dict(reproducibility_manifest=manifest, section2_dataset_attrition_and_independence_scope={"localGeoMatrixGranularity":gran},
                  contrasts=contrasts, macroMean28=scores, stepwiseAblationLedger=stepwise_ledger,
                  twoStageBiophysicalAudit=two_stage_audit,
                  calibrationOutOfFoldAudit=calibration_oof_audit,
                  zeroSiteBlindSpotMacroMean28=zero_site_macro)
    if args.compare_with:
        prior = json.loads(args.compare_with.read_text())
        prior.pop("independentReplay", None)
        if digest(prior) != digest(report):
            raise ValueError("Independent replay disagrees with the first report")
        report["independentReplay"] = {"firstResultSha256":digest(prior), "secondResultSha256":digest(report)}
    args.out.write_text(json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    if getattr(args, "ablation_md_out", None):
        args.ablation_md_out.write_text(render_ablation_markdown(report), encoding="utf-8")


def render_ablation_markdown(report: dict) -> str:
    scores = report["macroMean28"]
    lolo_contrasts = report["stepwiseAblationLedger"]["dropOneLoloContrasts"]
    two_stage_audit = report["twoStageBiophysicalAudit"]
    ver_s = report["reproducibility_manifest"]["modelVersion"]

    def _fmt_opt(val, dg: int = 4) -> str:
        return f"{float(val):.{dg}f}" if val is not None else "NA"

    md_ab = [
        f"# MiRAGE v{ver_s} Controlled Layer Ablation & Two-Stage Biophysical Audit (58 Libraries, 28 Perturbations)",
        "",
        "## 1. Sequential Layer Progression (`L0` -> `L9`, Uncensored Gains & Losses)",
        "",
        "| Layer | Model Key | Up ROC-AUC | Up AP | Up Hits@20 | Down Hits@20 | Down >=1.5x Cands | Up >=1.5x Cands | Calib Slope |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for lbl, mk in SEQUENTIAL_ABLATION_CHAIN:
        sc_m = scores[mk]
        md_ab.append(
            f"| `{lbl}` | `{mk}` | {_fmt_opt(sc_m.get('roc_up_all'), 4)} | {_fmt_opt(sc_m.get('ap_up_all'), 4)} "
            f"| {_fmt_opt(sc_m.get('hits_up_at_20'), 2)} | {_fmt_opt(sc_m.get('hits_down_at_20'), 2)} "
            f"| {_fmt_opt(sc_m.get('cand_count_down_1_5x'), 2)} | {_fmt_opt(sc_m.get('cand_count_up_1_5x'), 2)} "
            f"| {_fmt_opt(sc_m.get('cal_slope_all'), 4)} |"
        )
    md_ab.extend([
        "",
        "## 2. Leave-One-Layer-Out (LOLO) Marginal Contribution (`Full L7 - Ablated`)",
        "",
        "| Dropped Component | Delta Up ROC-AUC (W/L/T) | Delta Up AP (W/L/T) | Delta Up Hits@20 (W/L/T) | Delta Down Hits@20 (W/L/T) | Delta Calib Slope |",
        "|---|---:|---:|---:|---:|---:|",
    ])
    for lc_row in lolo_contrasts:
        cm = lc_row["contributionFullMinusAblated"]

        def _f_wl(d_obj, dg=4):
            mv = d_obj.get("meanDelta")
            ms = f"{float(mv):+.{dg}f}" if mv is not None else "NA"
            return f"{ms} ({d_obj['improvedCount']}/{d_obj['worsenedCount']}/{d_obj['tiedCount']})"

        md_ab.append(
            f"| `{lc_row['ablationId']}` | {_f_wl(cm['roc_up_all'])} | {_f_wl(cm['ap_up_all'])} "
            f"| {_f_wl(cm['hits_up_at_20'], 2)} | {_f_wl(cm['hits_down_at_20'], 2)} | {_f_wl(cm['cal_slope_all'], 4)} |"
        )
    s1_a = two_stage_audit["stage1OccupancyAudit"]
    s2_b = two_stage_audit["stage2PostBindingOrthogonalAudit"]
    sp_mean = s2_b.get("meanOccupancyOrthogonalResidualSpearman")
    sp_s = f"{float(sp_mean):+.6f}" if sp_mean is not None else "NA"
    md_ab.extend([
        "",
        "## 3. Two-Stage Orthogonal Biophysical Audit (`Stage-A` Occupancy vs `Stage-B` Exploratory Disjoint-Batch FWL Residual)",
        "",
        f"- **Stage-A Occupancy & Sequence-Derived GRCh38 3'UTR AU Control**: RBNS hierarchy = `{s1_a['rbnsCanonicalSeedHierarchyVerified']}`, "
        f"5-nt / 7-nt steric clash co-occupancy = `{s1_a['coOccupancyProbabilityGap5nt']}` / `{s1_a.get('coOccupancyProbabilityGap7nt', 0.0)}`, "
        f"18-nt TNRC6 cooperativity gain = `{s1_a['tnrc6CooperativityOccupancyGainGap18nt']:+.6f}`, "
        f"HeLa AGO2-RIP partial Spearman controlling `log2(TPM+1)` & real GRCh38 3'UTR AU (`N = {s1_a.get('ripMatchedGeneCount')}` expressed RIP genes, `std(AU) = {s1_a.get('auFractionStd')}`) = `{s1_a.get('ripPartialSpearmanControllingTpmAndAu')}` (`0` constant-`0.55` imputations).",
        f"- **Stage-B Exploratory FWL Occupancy-Conditioned Post-Binding Residual (`N = {s2_b['evaluatedContrastCount']}` Contrasts Across `G = {s2_b.get('disjointBatchCount')}` Disjoint Batches)**: "
        f"mean FWL Spearman = `{sp_s}` (`delete-1-batch block-jackknife t_7 95% CI = {s2_b['residualSpearman95PctCi']}`), "
        f"positive batches = `{s2_b.get('positiveBatchCount')}/{s2_b.get('disjointBatchCount')}`, "
        f"exact $2^8 = 256$ disjoint-batch sign-flip two-sided `p = {s2_b['clusterSignFlipTwoSidedPValue']}` (`{s2_b.get('evidenceQualification')}`).",
    ])
    oof_a = report.get("calibrationOutOfFoldAudit") or {}
    if oof_a:
        lopo_m = (oof_a.get("leaveOnePerturbationOut28Fold") or {}).get("macroMeanOutOfFold") or {}
        loco_m = (oof_a.get("leaveOneCellLineOut2Fold") or {}).get("macroMean28CrossCellLine") or {}
        md_ab.extend([
            "",
            "## 4. Symmetric Out-of-Fold Amplitude Calibration Audit (28-Fold LOPO & 2-Fold Cross-Cell-Line LOCO)",
            "",
            "| Evaluation Regime | Mean Calib Slope | Mean RMSE (log2FC) | Down >=1.5x Cands | Down >=1.5x Precision |",
            "|---|---:|---:|---:|---:|",
            f"| Fixed Canonical (`1.84 / 2.25`, Mock-referenced prior) | {_fmt_opt(scores['continuous_langmuir_v1_25_4'].get('cal_slope_all'), 4)} | NA | {_fmt_opt(scores['continuous_langmuir_v1_25_4'].get('cand_count_down_1_5x'), 2)} | {_fmt_opt(scores['continuous_langmuir_v1_25_4'].get('prec_down_1_5x'), 4)} |",
            f"| **28-Fold Leave-One-Perturbation-Out (`LOPO OOF`, symmetric simplex closure)** | {_fmt_opt(lopo_m.get('cal_slope_all'), 4)} | {_fmt_opt(lopo_m.get('rmse_all'), 4)} | {_fmt_opt(lopo_m.get('cand_count_down_1_5x'), 2)} | {_fmt_opt(lopo_m.get('prec_down_1_5x'), 4)} |",
            f"| **2-Fold Leave-One-Cell-Line-Out (`HeLa <-> HEK293FT LOCO`, symmetric simplex closure)** | {_fmt_opt(loco_m.get('cal_slope_all'), 4)} | {_fmt_opt(loco_m.get('rmse_all'), 4)} | {_fmt_opt(loco_m.get('cand_count_down_1_5x'), 2)} | {_fmt_opt(loco_m.get('prec_down_1_5x'), 4)} |",
        ])
    zs_a = report.get("zeroSiteBlindSpotMacroMean28") or {}
    if zs_a:
        md_ab.extend([
            "",
            "## 5. Zero-Site Blind-Spot (`MRE_pert = 0`) Indirect Derepression Audit",
            "",
            "| Model (Evaluated Strictly on Non-Targets `MRE_pert = 0`) | Zero-Site Up ROC-AUC | Zero-Site Up AP | Zero-Site Up Hits@20 | Physiological `+0.25 log2FC` Cands | Physiological `+0.25 log2FC` Precision |",
            "|---|---:|---:|---:|---:|---:|",
        ])
        for zs_k, zs_lbl in (
            ("TargetScan", "Static TargetScan 8.0 (`0.0` blind spot)"),
            ("loading_competition_only", "MiRAGE `loading_competition_only` (`L2` — Recommended Top-20 Derepression Screener)"),
            ("continuous_langmuir_v1_25_4_eviction", "MiRAGE `v1.25.4` Physical Eviction Head (`calibrated_ago2_eviction_log2fc` on `MRE_pert = 0`)"),
        ):
            zr = zs_a.get(zs_k) or {}
            md_ab.append(
                f"| {zs_lbl} | {_fmt_opt(zr.get('roc_up_zero_site'), 4)} | {_fmt_opt(zr.get('ap_up_zero_site'), 4)} "
                f"| {_fmt_opt(zr.get('hits_up_at_20_zero_site'), 2)} | {_fmt_opt(zr.get('physiological_up_0_25_cand_count'), 2)} "
                f"| {_fmt_opt(zr.get('physiological_up_0_25_precision'), 4)} |"
            )
    if "continuous_langmuir_v1_25_4" in scores and "continuous_langmuir_v1_25_4_eviction" in scores:
        sc_net = scores["continuous_langmuir_v1_25_4"]
        sc_evi = scores["continuous_langmuir_v1_25_4_eviction"]
        sc_v1253 = scores.get("continuous_langmuir_v1_25_3") or {}
        sc_v1252 = scores.get("continuous_langmuir_v1_25_2") or {}
        sc_v1251 = scores.get("continuous_langmuir_v1_25_1") or {}
        sc_v1250 = scores.get("continuous_langmuir_v1_25_0") or {}
        sc_v1241 = scores.get("continuous_langmuir_v1_24_1") or {}
        sc_v1240 = scores.get("continuous_langmuir_v1_24_0") or {}
        sc_v1235 = scores.get("continuous_langmuir_v1_23_5") or {}
        sc_l2 = scores.get("loading_competition_only") or {}
        md_ab.extend([
            "",
            "## 6. Dual Causal Head & 8-Version Historical Preset Comparison (`v1.23.5` .. `v1.25.4`)",
            "",
            "| Causal Head / Historical Preset | Down Hits@20 | Up Hits@20 | Up ROC-AUC | Up AP | Calib Slope |",
            "|---|---:|---:|---:|---:|---:|",
            f"| `continuous_langmuir_v1_23_5` (Historical `v1.23.5`, 7-nt clash, additive CDS+S1, 1D `ln K_D` S3) | {_fmt_opt(sc_v1235.get('hits_down_at_20'), 2)} | {_fmt_opt(sc_v1235.get('hits_up_at_20'), 2)} | {_fmt_opt(sc_v1235.get('roc_up_all'), 4)} | {_fmt_opt(sc_v1235.get('ap_up_all'), 4)} | {_fmt_opt(sc_v1235.get('cal_slope_all'), 4)} |",
            f"| `continuous_langmuir_v1_24_0` (Historical `v1.24.0`, 13-nt clash, additive CDS+S1, 1D `ln K_D` S3) | {_fmt_opt(sc_v1240.get('hits_down_at_20'), 2)} | {_fmt_opt(sc_v1240.get('hits_up_at_20'), 2)} | {_fmt_opt(sc_v1240.get('roc_up_all'), 4)} | {_fmt_opt(sc_v1240.get('ap_up_all'), 4)} | {_fmt_opt(sc_v1240.get('cal_slope_all'), 4)} |",
            f"| `continuous_langmuir_v1_24_1` (Historical `v1.24.1`, 13-nt clash, R-07 non-overlapping CDS+S1, 1D `ln K_D` S3) | {_fmt_opt(sc_v1241.get('hits_down_at_20'), 2)} | {_fmt_opt(sc_v1241.get('hits_up_at_20'), 2)} | {_fmt_opt(sc_v1241.get('roc_up_all'), 4)} | {_fmt_opt(sc_v1241.get('ap_up_all'), 4)} | {_fmt_opt(sc_v1241.get('cal_slope_all'), 4)} |",
            f"| `continuous_langmuir_v1_25_0` (Historical `v1.25.0`, 7-nt clash, bivariate flat-UTR S3) | {_fmt_opt(sc_v1250.get('hits_down_at_20'), 2)} | {_fmt_opt(sc_v1250.get('hits_up_at_20'), 2)} | {_fmt_opt(sc_v1250.get('roc_up_all'), 4)} | {_fmt_opt(sc_v1250.get('ap_up_all'), 4)} | {_fmt_opt(sc_v1250.get('cal_slope_all'), 4)} |",
            f"| `continuous_langmuir_v1_25_1` (Historical `v1.25.1`, 7-nt clash, full-`L_UTR` decay S3) | {_fmt_opt(sc_v1251.get('hits_down_at_20'), 2)} | {_fmt_opt(sc_v1251.get('hits_up_at_20'), 2)} | {_fmt_opt(sc_v1251.get('roc_up_all'), 4)} | {_fmt_opt(sc_v1251.get('ap_up_all'), 4)} | {_fmt_opt(sc_v1251.get('cal_slope_all'), 4)} |",
            f"| `continuous_langmuir_v1_25_2` (Historical `v1.25.2`, 7-nt clash, geometric-mean `d_bound` S3) | {_fmt_opt(sc_v1252.get('hits_down_at_20'), 2)} | {_fmt_opt(sc_v1252.get('hits_up_at_20'), 2)} | {_fmt_opt(sc_v1252.get('roc_up_all'), 4)} | {_fmt_opt(sc_v1252.get('ap_up_all'), 4)} | {_fmt_opt(sc_v1252.get('cal_slope_all'), 4)} |",
            f"| `continuous_langmuir_v1_25_3` (Historical `v1.25.3`, 7-nt clash, pure `d_bound` S3 without closed-loop `L_UTR`) | {_fmt_opt(sc_v1253.get('hits_down_at_20'), 2)} | {_fmt_opt(sc_v1253.get('hits_up_at_20'), 2)} | {_fmt_opt(sc_v1253.get('roc_up_all'), 4)} | {_fmt_opt(sc_v1253.get('ap_up_all'), 4)} | {_fmt_opt(sc_v1253.get('cal_slope_all'), 4)} |",
            f"| **`continuous_langmuir_v1_25_4` (Canonical Net Transcriptome Head, Tandem-APA closed-loop `L_UTR` + `d_bound` S3)** | **{_fmt_opt(sc_net.get('hits_down_at_20'), 2)}** | **{_fmt_opt(sc_net.get('hits_up_at_20'), 2)}** | **{_fmt_opt(sc_net.get('roc_up_all'), 4)}** | **{_fmt_opt(sc_net.get('ap_up_all'), 4)}** | **{_fmt_opt(sc_net.get('cal_slope_all'), 4)}** |",
            f"| **`continuous_langmuir_v1_25_4_eviction` (Domain-Consistent Physical Eviction Derepression Head)** | {_fmt_opt(sc_evi.get('hits_down_at_20'), 2)} | **{_fmt_opt(sc_evi.get('hits_up_at_20'), 2)}** | **{_fmt_opt(sc_evi.get('roc_up_all'), 4)}** | **{_fmt_opt(sc_evi.get('ap_up_all'), 4)}** | {_fmt_opt(sc_evi.get('cal_slope_all'), 4)} |",
            "",
            "## 7. Task-Specific Model Selection Guide (`L2` Top-20 Derepression Screener vs `L7` Coupled Transcriptome Physics)",
            "",
            f"- **Top-20 Indirect Derepression Candidate Selection (`Up Hits@20`)**: Use `loading_competition_only` (`L2`, `Up Hits@20 = {_fmt_opt(sc_l2.get('hits_up_at_20'), 2)}`, `Up AP = {_fmt_opt(sc_l2.get('ap_up_all'), 4)}`). Under `35%` exogenous mimic loading with `f_eff = 0.85` and `tau = 2.5`, shared apo-AGO2 turnover bounds global endogenous guide eviction to `27.2%` (`~ +0.10 to +0.35 log2FC`), which is physically below a `1.5x` (`+0.585 log2FC`) amplitude threshold (`0` genes predicted `>= +0.585 log2FC` purely by passive eviction) while `L2` isolates pure high-affinity endogenous loading displacement.",
            f"- **Direct Repression Ranking (`Down Hits@20`), Whole-Transcriptome `Up ROC-AUC`, Quantitative Calibration, & 4-Arm Rescue**: Use `continuous_langmuir_v1_25_4` (`L7`, `Down Hits@20 = {_fmt_opt(sc_net.get('hits_down_at_20'), 2)}`, `Up ROC-AUC = {_fmt_opt(sc_net.get('roc_up_all'), 4)}`, `Calib Slope = {_fmt_opt(sc_net.get('cal_slope_all'), 4)}`).",
        ])
    return "\n".join(md_ab) + "\n"


    # (kept below inside run via render_ablation_markdown)


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "--worker-spec":
        _run_worker_shard(Path(sys.argv[2]), Path(sys.argv[3]))
        sys.exit(0)
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ("db", "bench-dir", "library-dir", "out"):
        parser.add_argument("--" + opt, type=Path, required=True)
    parser.add_argument("--compare-with", type=Path)
    parser.add_argument("--ablation-md-out", type=Path)
    parser.add_argument("--workers", type=int, default=0)
    run(parser.parse_args())
