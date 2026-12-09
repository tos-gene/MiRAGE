#!/usr/bin/env python3
"""Reproduce EXT-04: Multi-Modality Exposure Oracle (AGO2-IP & Post-Tfx Small-RNA), 4N-UMI AQ-seq Fidelity, & Chronic CRISPR KO / 70-Allocation Reverse Null Lock.

Separates post-perturbation measured exposure (`GSE140214` HeLa AGO2-IP and `GSE196460` HEK293T post-transfection
small-RNA BigWigs `80.8%` miR-1 vs `3.1%` miR-124), 4N-UMI AQ-seq (`GSE310325` vs `GSE303781` TruSeq), and chronic
precursor CRISPR KO (`GSE259373`/`GSE259374` `MIR125B1` KO + exact 70-allocation Reverse MiRAGE null calibration)
strictly outside the blind `EXT-02` holdout table (`Consensus 1 & 4`, `G-15`).

Run twice in fresh processes; `--compare-with` verifies bit-identical `primaryResultSha256`.
"""
from __future__ import annotations

import os

os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import contextlib
import csv
import gzip
import hashlib
import itertools
import json
import math
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
import sqlite3
import sys
import tempfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from mirage_core._runtime import discover_provenance_source_files
from mirage_core.ago2_ip_and_funnel import _parse_ago2_ip_table_preserving_denominator
from mirage_core.atlas_sidecar import SIDECAR_FILENAME
from mirage_core.io_sqlite import get_secure_user_cache_dir
from mirage_core.presets import CALIBRATION_COEFFICIENT_PROVENANCE, DEFAULT_CANONICAL_PRESET_ID
from scripts import prepare_geo_hek293t as prepare
from scripts import run_benchmark_evaluation as B
from server import analysis as A


def digest(obj: Any) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    ).hexdigest()


def primary_result_digest(doc: dict[str, Any]) -> str:
    return digest({k: v for k, v in doc.items() if k != "independentReplay"})


def _ext04_arm_b_worker(task: dict[str, Any]) -> tuple[str, dict[str, Any]]:
    db_p = Path(str(task["db"]))
    tmp_p = Path(str(task["tmp"]))
    tag_m = str(task["tag"])
    cond_k = str(task["cond"])
    mir_g = str(task["mirna"])
    eval_16 = set(task["eval_genes"])
    obs_16 = dict(task["obs_lfc"])
    dir_16 = set(task["dir_genes"])
    with contextlib.closing(sqlite3.connect(db_p.as_uri() + "?mode=ro", uri=True)) as w_conn:
        w_conn.row_factory = sqlite3.Row
        st_m = B._make_state_v14(
            w_conn, db_p, tmp_p, f"ext04_{tag_m}_{cond_k}", int(task["pid"]), dict(task["prof"]), dict(task["comp_tpm"]),
            matching_mode="continuous_langmuir", site_overlap_mode="competitive",
            ago2_loading_mode=str(task["load_mode"]), cached_db_hash=str(task["dbhash"]),
            close_site_interaction_mode="boltzmann_cooperative_13nt", steric_exclusion_gap_nt=7,
            continuous_survival_formula="coupled_steady_state_kinetic", active_mirna_fraction=0.85,
            apo_ago2_turnover_ratio=2.5, cds_decoy_demand_fraction=0.30,
            post_binding_efficacy_mode="pure_context_orthogonal", nonconserved_seed_sponge_fraction=0.25,
            amplitude_calibration_mode="nested_cv_calibrated", tissue_code_override="HeLa", persist_disk=False,
        )
        res_m = A.run_option_mirna_perturbation(
            db_p,
            dict(
                jobId=st_m["jobId"], _inMemoryState=st_m, mirna=mir_g, effect="mimic_35pct",
                tfCascadeMode="off", evaluateDoseStability=False, pointPredictionOnly=True,
                _skipDiskCsv=True, _returnInMemoryRows=True, _skipSibOthChannels=True,
                closeSiteInteractionMode="boltzmann_cooperative_13nt", stericExclusionGapNt=7,
                continuousSurvivalFormula="coupled_steady_state_kinetic", activeMirnaFraction=0.85,
                apoAgo2TurnoverRatio=2.5, cdsDecoyDemandFraction=0.30,
                postBindingEfficacyMode="pure_context_orthogonal", nonconservedSeedSpongeFraction=0.25,
                amplitudeCalibrationMode="nested_cv_calibrated",
            ),
            tmp_p,
        )
        pm_16 = {
            str(r["Gene_Symbol"]): float(r.get("calibrated_log2_fold_change") or r["log2_fold_change"])
            for r in (res_m.get("inMemoryDataBRows") or [])
            if r.get("Gene_Symbol") in eval_16
        }
        return tag_m, B.evaluate_perturbation_metrics_v14(obs_16, pm_16, dir_16, set(), math.log2(1.5), is_calibrated_lfc=True)


def _ext04_null_chunk_worker(task: dict[str, Any]) -> tuple[int, float]:
    db_p = Path(str(task["db"]))
    tmp_p = Path(str(task["tmp"]))
    st_c = dict(task["st_crc"])
    g_list = list(task["g_list"])
    eff_chunks: list[tuple[list[float], list[float]]] = task["eff_chunks"]
    fp_cnt = 0
    min_q = 1.0
    for diff_l, se_l in eff_chunks:
        eff_lines = ["Gene_Symbol\tlog2FC\tSE"] + [
            f"{g_list[i]}\t{diff_l[i]:.5f}\t{se_l[i]:.5f}" for i in range(len(g_list))
        ]
        rv_k = A.run_option_reverse_mirage(
            db_p,
            {
                "jobId": st_c["jobId"],
                "_inMemoryState": st_c,
                "observedEffectText": "\n".join(eff_lines) + "\n",
                "perturbationTimeframe": "chronic",
                "_skipDiskCsv": True,
            },
            tmp_p,
        )
        top_d_k = (rv_k.get("topDrivers") or [{}])[0]
        q_k = top_d_k.get("analytic_q_value")
        if isinstance(q_k, (int, float)) and math.isfinite(float(q_k)):
            fq = float(q_k)
            if fq < min_q:
                min_q = fq
            if fq < 0.05:
                fp_cnt += 1
    return fp_cnt, min_q


def _quantify_gse196460_post_tfx_shares(conn: sqlite3.Connection, ext_dir: Path) -> dict[str, Any]:
    """Quantify post-transfection small-RNA loaded shares from `GSE196460_RAW.tar` (`GSM5884621..624`) (`Consensus 1.4`, `P2-6`)."""
    base_cache_root = get_secure_user_cache_dir()
    tar_p = ext_dir / "GSE196460_RAW.tar"
    gff_p = ext_dir / "hsa_mirbase23.1.gff3"
    gtf_p = ext_dir / "gencode.v29.annotation.gtf.gz"
    key = hashlib.sha256(f"{B._sha256_file(tar_p)}|{B._sha256_file(gff_p)}".encode("utf-8")).hexdigest()[:24]
    cache_dir = base_cache_root / "gse196460_post_tfx_v1_25_2"
    cache_json = cache_dir / f"post_tfx_{key}.json"
    legacy_json = base_cache_root / "gse196460_post_tfx_v1_25_1" / f"post_tfx_{key}.json"
    if cache_json.is_file():
        raw_by_gsm = json.loads(cache_json.read_text(encoding="utf-8"))
    elif legacy_json.is_file():
        raw_by_gsm = json.loads(legacy_json.read_text(encoding="utf-8"))
    else:
        _, mirna_segs = prepare.annotations(gtf_p, gff_p)
        post_gsms = ("GSM5884617", "GSM5884618", "GSM5884621", "GSM5884622", "GSM5884623", "GSM5884624")
        tracks = prepare.index_tar_tracks(tar_p, post_gsms)
        raw_by_gsm = {
            gsm: prepare.signal(tracks, mirna_segs, gsm, sum_mature_loci=True)
            for gsm in post_gsms
        }
        try:
            cache_dir.mkdir(parents=True, exist_ok=True)
            cache_json.write_text(json.dumps(raw_by_gsm, sort_keys=True), encoding="utf-8")
        except OSError:
            pass

    alias_map = A.read_alias_map(conn)
    out: dict[str, Any] = {}
    for label, gsms, target_canon in (
        ("Mock", ("GSM5884617", "GSM5884618"), None),
        ("HEK293T_miR-1", ("GSM5884621", "GSM5884622"), "hsa-miR-1-3p"),
        ("HEK293T_miR-124", ("GSM5884623", "GSM5884624"), "hsa-miR-124-3p.1"),
    ):
        all_keys = sorted(set(raw_by_gsm[gsms[0]]) | set(raw_by_gsm[gsms[1]]))
        lines = ["miRNA,tpm"]
        for k_m in all_keys:
            mv = 0.5 * (float(raw_by_gsm[gsms[0]].get(k_m, 0.0)) + float(raw_by_gsm[gsms[1]].get(k_m, 0.0)))
            if mv > 0.0:
                lines.append(f"{k_m},{mv:.8f}")
        parsed_rows, _ = A.parse_mirna_table("\n".join(lines) + "\n", alias_map)
        by_canon: dict[str, float] = {}
        for pr in parsed_rows:
            by_canon[pr.canonical_name] = by_canon.get(pr.canonical_name, 0.0) + float(pr.value)
        tot_mapped = max(1e-12, math.fsum(by_canon.values()))
        cal_w = A.calibrate_mirna_weights_for_ago2(conn, by_canon, "calibrated")
        tot_cal = max(1e-12, math.fsum(cal_w.values()))
        raw_share = (by_canon.get(target_canon, 0.0) / tot_mapped) if target_canon else None
        cal_share = (cal_w.get(target_canon, 0.0) / tot_cal) if target_canon else None
        out[label] = {
            "sampleIds": list(gsms),
            "targetGuide": target_canon,
            "measuredRawSmallRnaShare": round(float(raw_share), 6) if raw_share is not None else None,
            "measuredCalibratedAgo2Share": round(float(cal_share), 6) if cal_share is not None else None,
            "mappedGuideCount": len(by_canon),
            "weightsByCanon": by_canon,
        }
    return out


def render_modality_markdown(report: dict[str, Any]) -> str:
    ver_s = report["reproducibility_manifest"]["modelVersion"]
    arm_a = report["armA_measuredExposureOracle"]
    arm_b = report["armB_aqseqVsTruseqPlatformFidelity"]
    arm_c = report["armC_chronicCrisprKoAndReverseNullCalibration"]
    ip140 = arm_a["gse140214HeLaAgo2Ip"]
    hek_exp = arm_a["gse196460MeasuredPostTransfectionExposure"]

    lines = [
        f"# MiRAGE v{ver_s} Orthogonal Multi-Modality & Chronic Validation (`EXT-04`)",
        "",
        "Strictly separated from the blind pre-perturbation `EXT-02` holdout table (`Consensus 1 & 4`).",
        "",
        "## 1. Arm A — Post-Perturbation Measured Exposure Oracle (`GSE140214` Real `AGO2-IP` & `GSE196460` Post-Tfx Small-RNA)",
        "",
        "| Study & Cohort | Exposure Assay | Measured Perturbed Share | Blind `35%` Calib Slope / RMSE | Measured-Exposure Calib Slope / RMSE | Down / Up `Hits@20` (Measured) |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for sample_k, rec_ip in sorted(ip140["cohorts"].items()):
        b_m = rec_ip["blindMimic35PctMetrics"]
        o_m = rec_ip["measuredAgo2IpMetrics"]
        lines.append(
            f"| `GSE140214` `{sample_k}` (HeLa) | Empirical `AGO2-IP` (`{rec_ip['annotatedBiologicalPct']:.2f}%` mapped) "
            f"| `{100.0 * rec_ip['targetGuideLoadedShare']:.2f}%` "
            f"| `{b_m['cal_slope_all']:.4f}` / `{b_m['rmse_all']:.4f}` "
            f"| `{o_m['cal_slope_all']:.4f}` / `{o_m['rmse_all']:.4f}` "
            f"| `{o_m['hits_down_at_20']:.2f}` / `{o_m['hits_up_at_20']:.2f}` |"
        )
    for coh_k, rec_hk in sorted(hek_exp["cohorts"].items()):
        b_m = rec_hk["blindMimic35PctMetrics"]
        o_m = rec_hk["measuredSmallRnaShareMetrics"]
        eff_ago_sh = rec_hk.get("effectiveLoadedAgo2Share")
        sh_disp = (
            f"`{100.0 * rec_hk['measuredRawSmallRnaShare']:.2f}%` raw → `{100.0 * float(eff_ago_sh):.2f}%` AGO2"
            if eff_ago_sh is not None
            else f"`{100.0 * rec_hk['measuredRawSmallRnaShare']:.2f}%`"
        )
        lines.append(
            f"| `GSE197483` `{coh_k}` (HEK293T) | `GSE196460` Post-Tfx Small-RNA (`{','.join(rec_hk['postTfxSampleIds'])}`) "
            f"| {sh_disp} "
            f"| `{b_m['cal_slope_all']:.4f}` / `{b_m['rmse_all']:.4f}` "
            f"| `{o_m['cal_slope_all']:.4f}` / `{o_m['rmse_all']:.4f}` "
            f"| `{o_m['hits_down_at_20']:.2f}` / `{o_m['hits_up_at_20']:.2f}` |"
        )

    lines.extend([
        "",
        "## 2. Arm B — 4N-UMI `AQ-seq` (`GSE310325`) vs Ligation `TruSeq` (`GSE303781`) Across 16 HeLa Acute Contrasts",
        "",
        f"- Shared mature guides quantified: `{arm_b['sharedHeLaGuideCount']}` (`log10` abundance Spearman = `{arm_b['log10AbundanceSpearman']:.4f}`).",
        "",
        "| Baseline Small-RNA Modality | Loading Mode | Mean `Down Hits@20` | Mean `Up Hits@20` | Mean `Up ROC-AUC` | Mean `Calib Slope` |",
        "|---|---|---:|---:|---:|---:|",
        f"| `GSE303781` Ligation `TruSeq` | `calibrated` ($R^{{0.72}}$) | `{arm_b['truseqMacroMean16']['hits_down_at_20']:.2f}` | `{arm_b['truseqMacroMean16']['hits_up_at_20']:.2f}` | `{arm_b['truseqMacroMean16']['roc_up_all']:.4f}` | `{arm_b['truseqMacroMean16']['cal_slope_all']:.4f}` |",
        f"| `GSE310325` 4N-UMI `AQ-seq` (3 reps) | `5nt_linear` ($R^{{1.0}}$) | `{arm_b['aqseqMacroMean16']['hits_down_at_20']:.2f}` | `{arm_b['aqseqMacroMean16']['hits_up_at_20']:.2f}` | `{arm_b['aqseqMacroMean16']['roc_up_all']:.4f}` | `{arm_b['aqseqMacroMean16']['cal_slope_all']:.4f}` |",
        "",
        "## 3. Arm C — Chronic Precursor CRISPR KO (`GSE259373`/`GSE259374`) & Exact 70-Allocation Reverse Null Calibration",
        "",
        f"- **`MIR125B1` Single-Locus CRISPR KO**: `regimeBanner = {arm_c['mir125b1CrisprKo']['regimeBanner']}`, "
        f"deleted precursor loci = `{arm_c['mir125b1CrisprKo']['deletedPrecursorLoci']}`, "
        f"direct-vs-background derepression Mann-Whitney AUC = `{arm_c['mir125b1CrisprKo']['directVsBackgroundDerepressionAuc']:.4f}` "
        f"($\\Delta\\text{{mean log}}_2\\text{{FC}} = {arm_c['mir125b1CrisprKo']['directMinusBackgroundMeanLog2FC']:+.4f}$), "
        f"whole-transcriptome `>=1.5x` ROC-AUC (`primary` / `chronic`) = `{arm_c['mir125b1CrisprKo']['wholeTranscriptome1_5xRocAucPrimary']:.4f}` / `{arm_c['mir125b1CrisprKo']['directDerepressionRocAuc']:.4f}`.",
        f"- **Exact $\\binom{{8}}{{4}} = 70$-Allocation Demeaned Reverse MiRAGE Null Calibration (`4v4` Balanced Split of `MIR125B1` KO Clones)**: "
        f"distinct exchangeable allocations evaluated = `{arm_c['reverseNullCalibration70Allocations']['allocationsEvaluated']}`, "
        f"false-positive significant allocations (`BH-FDR q < 0.05`) = `{arm_c['reverseNullCalibration70Allocations']['falsePositiveAllocationsAtQ0_05']}/{arm_c['reverseNullCalibration70Allocations']['allocationsEvaluated']}` "
        f"(`FPR = {arm_c['reverseNullCalibration70Allocations']['empiricalFamilywiseFprAtQ0_05']:.4f}`).",
    ])
    return "\n".join(lines) + "\n"


def execute(db_path: Path, bench_dir: Path, ext_dir: Path, out_path: Path, *, compare_with: Path | None = None, md_out: Path | None = None) -> dict[str, Any]:
    import itertools
    import numpy as np

    db = db_path.resolve()
    dbhash = B.compute_reference_db_content_hash(db)
    req_inputs = {
        "GSE140214_smallRNA_counts.txt.gz": bench_dir / "GSE140214_smallRNA_counts.txt.gz",
        "GSE310325_HeLa_AQseq_counts.csv.gz": bench_dir / "GSE310325_HeLa_AQseq_counts.csv.gz",
        "GSE303781_miR_counts.csv.gz": bench_dir / "GSE303781_miR_counts.csv.gz",
        "GSE140217_batchnorm.txt.gz": bench_dir / "GSE140217_batchnorm.txt.gz",
        "GSE259373_raw_counts.txt.gz": bench_dir / "GSE259373_raw_counts.txt.gz",
        "GSE259374_smallRNA_counts.txt.gz": bench_dir / "GSE259374_smallRNA_counts.txt.gz",
        "hg19_refFlat.txt.gz": bench_dir / "hg19_refFlat.txt.gz",
        "GSE197483_RAW.tar": ext_dir / "GSE197483_RAW.tar",
        "GSE196460_RAW.tar": ext_dir / "GSE196460_RAW.tar",
        "gencode.v29.annotation.gtf.gz": ext_dir / "gencode.v29.annotation.gtf.gz",
        "hsa_mirbase23.1.gff3": ext_dir / "hsa_mirbase23.1.gff3",
    }
    input_hashes = {k: B._sha256_file(p) for k, p in req_inputs.items()}
    sources_used = discover_provenance_source_files(
        ROOT,
        extra_files=(
            "server/analysis.py",
            "scripts/run_benchmark_evaluation.py",
            "scripts/prepare_geo_hek293t.py",
            "scripts/replay_modality_and_chronic.py",
            f"data/sidecars/{SIDECAR_FILENAME}",
        ),
    )
    code_hashes = {p: B._sha256_file(ROOT / p) for p in sources_used}

    with contextlib.closing(sqlite3.connect(db.as_uri() + "?mode=ro", uri=True)) as conn, tempfile.TemporaryDirectory() as td:
        conn.row_factory = sqlite3.Row
        tmp = Path(td)
        profiles = B.load_gse303781_mirna_profiles(conn, bench_dir)
        hela_truseq = profiles["HeLa"]
        hela_ds = B.load_gse140217_hela_refseq_direct(conn, bench_dir)
        families, sites = B._build_family_target_wcs_map(conn)
        pid_hela = B.get_pid(conn, "endometrium", "cancer")
        pid_hek = B.get_pid(conn, "kidney", "normal")
        pid_colon = B.get_pid(conn, "colon", "cancer")

        # ------------------------------------------------------------------
        # Arm A.1: Real GSE140214 HeLa AGO2-IP (`AGO2-miR-1` & `AGO2-miR-155`)
        # ------------------------------------------------------------------
        with gzip.open(req_inputs["GSE140214_smallRNA_counts.txt.gz"], "rt", encoding="utf-8") as fh_140:
            gse140214_txt = fh_140.read()

        mat_h = hela_ds["tpm_matrix"]
        cols_h = hela_ds["columns"]
        genes_h = hela_ds["genes"]
        cal_truseq_hela = A.calibrate_mirna_weights_for_ago2(conn, hela_truseq, "calibrated")
        tot_cal_hela = max(1e-12, math.fsum(cal_truseq_hela.values()))
        base_let7_share = sum(v for k, v in cal_truseq_hela.items() if "let-7" in k or "miR-98-" in k) / tot_cal_hela

        ip140_cohorts: dict[str, Any] = {}
        for ip_col, cond_h, mir_canon in (
            ("AGO2-miR-1", "mir1", "hsa-miR-1-3p"),
            ("AGO2-miR-155", "mir155", "hsa-miR-155-5p"),
        ):
            parsed_ip = _parse_ago2_ip_table_preserving_denominator(conn, raw_csv=gse140214_txt, sample_column=ip_col)
            bio_tot = float(parsed_ip["totalReads"])
            ann_tot = float(parsed_ip["annotatedReads"])
            by_g_ip = parsed_ip["annotatedByGuide"]
            tgt_share = float(by_g_ip.get(mir_canon, 0.0)) / max(1.0, bio_tot)
            post_let7_share = sum(float(v) for k, v in by_g_ip.items() if "let-7" in k or "miR-98-" in k) / max(1.0, bio_tot)
            let7_eviction_pct = max(0.0, 100.0 * (1.0 - post_let7_share / max(1e-9, base_let7_share)))

            c_idx = cols_h.index(cond_h)
            loo_idxs = [j for j in range(len(cols_h)) if j != c_idx]
            ctrl_vec = np.median(mat_h[:, loo_idxs], axis=1)
            comp_tpm = {genes_h[i]: float(ctrl_vec[i]) for i in range(len(genes_h)) if ctrl_vec[i] > 0.0}
            eval_genes = {genes_h[i] for i in range(len(genes_h)) if ctrl_vec[i] >= 1.0}
            obs_lfc = {
                genes_h[i]: float(math.log2((float(mat_h[i, c_idx]) + 0.1) / (float(ctrl_vec[i]) + 0.1)))
                for i in range(len(genes_h))
                if genes_h[i] in eval_genes
            }
            fam_set = set(families.get(mir_canon, []))
            direct_set = {g for g in eval_genes if any(g in sites[f] for f in fam_set)}

            st_h = B._make_state_v14(
                conn, db, tmp, f"ext04_140_{cond_h}", pid_hela, hela_truseq, comp_tpm,
                matching_mode="continuous_langmuir", site_overlap_mode="competitive", cached_db_hash=dbhash,
                close_site_interaction_mode="boltzmann_cooperative_13nt", steric_exclusion_gap_nt=7,
                continuous_survival_formula="coupled_steady_state_kinetic", active_mirna_fraction=0.85,
                apo_ago2_turnover_ratio=2.5, cds_decoy_demand_fraction=0.30,
                post_binding_efficacy_mode="pure_context_orthogonal", nonconserved_seed_sponge_fraction=0.25,
                amplitude_calibration_mode="nested_cv_calibrated", tissue_code_override="HeLa", persist_disk=False,
            )
            common_req = dict(
                jobId=st_h["jobId"], _inMemoryState=st_h, mirna=mir_canon, effect="mimic_35pct",
                tfCascadeMode="off", evaluateDoseStability=False, pointPredictionOnly=True,
                _skipDiskCsv=True, _returnInMemoryRows=True, _skipSibOthChannels=True,
                closeSiteInteractionMode="boltzmann_cooperative_13nt", stericExclusionGapNt=7,
                continuousSurvivalFormula="coupled_steady_state_kinetic", activeMirnaFraction=0.85,
                apoAgo2TurnoverRatio=2.5, cdsDecoyDemandFraction=0.30,
                postBindingEfficacyMode="pure_context_orthogonal", nonconservedSeedSpongeFraction=0.25,
                amplitudeCalibrationMode="nested_cv_calibrated",
            )
            res_blind = A.run_option_mirna_perturbation(db, common_req, tmp)
            res_ip = A.run_option_mirna_perturbation(
                db,
                {
                    **common_req,
                    "postPerturbationAgo2Ip": {
                        "sampleId": ip_col,
                        "replicateCount": 1,
                        "denominatorScope": "all_sequenced_ago2_guides",
                        "csvText": "miRNA,reads\n" + "\n".join(f"{k},{v}" for k, v in sorted(by_g_ip.items()) if float(v) > 0.0),
                    },
                },
                tmp,
            )

            def _score_res(res_d: dict[str, Any]) -> dict[str, float]:
                p_map = {
                    str(r["Gene_Symbol"]): float(r.get("calibrated_log2_fold_change") or r["log2_fold_change"])
                    for r in (res_d.get("inMemoryDataBRows") or [])
                    if r.get("Gene_Symbol") in eval_genes
                }
                ev = B.evaluate_perturbation_metrics_v14(obs_lfc, p_map, direct_set, set(), math.log2(1.5), is_calibrated_lfc=True)
                rmse = math.sqrt(sum((obs_lfc[g] - p_map[g]) ** 2 for g in eval_genes) / max(1, len(eval_genes)))
                return {
                    "hits_down_at_20": round(float(ev["hits_down_at_20"]), 6),
                    "hits_up_at_20": round(float(ev["hits_up_at_20"]), 6),
                    "roc_up_all": round(float(ev["roc_up_all"]), 6),
                    "ap_down_all": round(float(ev["ap_down_all"]), 6),
                    "cal_slope_all": round(float(ev["cal_slope_all"]), 6),
                    "rmse_all": round(rmse, 6),
                }

            ip140_cohorts[ip_col] = {
                "targetGuide": mir_canon,
                "biologicalReadsTotal": round(bio_tot, 2),
                "annotatedBiologicalPct": round(100.0 * ann_tot / max(1.0, bio_tot), 4),
                "qcExcludedArtifactReads": round(float(parsed_ip.get("qcExcludedArtifactReads") or 0.0), 2),
                "targetGuideLoadedShare": round(tgt_share, 6),
                "endogenousLet7EvictionPct": round(let7_eviction_pct, 2),
                "blindMimic35PctMetrics": _score_res(res_blind),
                "measuredAgo2IpMetrics": _score_res(res_ip),
            }

        # ------------------------------------------------------------------
        # Arm A.2: GSE196460 Post-Transfection Small-RNA (`80.8%` vs `3.1%`) on GSE197483 HEK293T
        # ------------------------------------------------------------------
        prep_dir = tmp / "hek_prep"
        prep_dir.mkdir(parents=True, exist_ok=True)
        prepare.quantify(ext_dir, req_inputs["gencode.v29.annotation.gtf.gz"], req_inputs["hsa_mirbase23.1.gff3"], prep_dir)
        post_tfx_196460 = _quantify_gse196460_post_tfx_shares(conn, ext_dir)
        mock_mir_hek = post_tfx_196460["Mock"]["weightsByCanon"]

        def _read_two_rep_tsv(tsv_p: Path) -> dict[str, float]:
            out_m: dict[str, float] = {}
            with tsv_p.open("r", encoding="utf-8") as fh_t:
                rdr = csv.reader(fh_t, delimiter="\t")
                next(rdr, None)
                for rw in rdr:
                    out_m[rw[0].strip().upper()] = 0.5 * (float(rw[1]) + float(rw[2]))
            return out_m

        hek_mock_rna = _read_two_rep_tsv(prep_dir / "HEK293T_Mock.tsv")
        hek_comp_tpm = {g: v for g, v in hek_mock_rna.items() if v > 0.0}
        hek_eval_genes = {g for g, v in hek_mock_rna.items() if v >= 1.0}
        st_hek = B._make_state_v14(
            conn, db, tmp, "ext04_hek_base", pid_hek, mock_mir_hek, hek_comp_tpm,
            matching_mode="continuous_langmuir", site_overlap_mode="competitive", cached_db_hash=dbhash,
            close_site_interaction_mode="boltzmann_cooperative_13nt", steric_exclusion_gap_nt=7,
            continuous_survival_formula="coupled_steady_state_kinetic", active_mirna_fraction=0.85,
            apo_ago2_turnover_ratio=2.5, cds_decoy_demand_fraction=0.30,
            post_binding_efficacy_mode="pure_context_orthogonal", nonconserved_seed_sponge_fraction=0.25,
            amplitude_calibration_mode="nested_cv_calibrated", tissue_code_override="HEK293T", persist_disk=False,
        )
        hek_exposure_cohorts: dict[str, Any] = {}
        for coh_id, mir_c in (("HEK293T_miR-1", "hsa-miR-1-3p"), ("HEK293T_miR-124", "hsa-miR-124-3p.1")):
            trt_rna = _read_two_rep_tsv(prep_dir / f"{coh_id}.tsv")
            obs_hk = {
                g: math.log2((trt_rna.get(g, 0.0) + 0.1) / (hek_mock_rna[g] + 0.1))
                for g in hek_eval_genes
            }
            fam_hk = set(families.get(mir_c, []))
            dir_hk = {g for g in hek_eval_genes if any(g in sites[f] for f in fam_hk)}
            pt_info = post_tfx_196460[coh_id]
            raw_sh_hk = float(pt_info["measuredRawSmallRnaShare"])

            base_hk_req = dict(
                jobId=st_hek["jobId"], _inMemoryState=st_hek, mirna=mir_c, effect="mimic_35pct",
                tfCascadeMode="off", evaluateDoseStability=False, pointPredictionOnly=True,
                _skipDiskCsv=True, _returnInMemoryRows=True, _skipSibOthChannels=True,
                closeSiteInteractionMode="boltzmann_cooperative_13nt", stericExclusionGapNt=7,
                continuousSurvivalFormula="coupled_steady_state_kinetic", activeMirnaFraction=0.85,
                apoAgo2TurnoverRatio=2.5, cdsDecoyDemandFraction=0.30,
                postBindingEfficacyMode="pure_context_orthogonal", nonconservedSeedSpongeFraction=0.25,
                amplitudeCalibrationMode="nested_cv_calibrated",
            )
            res_hk_blind = A.run_option_mirna_perturbation(db, base_hk_req, tmp)
            res_hk_meas = A.run_option_mirna_perturbation(
                db,
                {
                    **base_hk_req,
                    "postPerturbationAgo2Ip": {
                        "sampleId": "_".join(pt_info["sampleIds"]),
                        "replicateCount": 2,
                        "denominatorScope": "all_sequenced_ago2_guides",
                        "exposureAssayType": "total_small_rna",
                        "guideCounts": pt_info["weightsByCanon"],
                        "observedPerturbedRawSmallRnaShare": raw_sh_hk,
                    },
                },
                tmp,
            )

            def _score_hk(res_d: dict[str, Any]) -> dict[str, float]:
                p_m = {
                    str(r["Gene_Symbol"]): float(r.get("calibrated_log2_fold_change") or r["log2_fold_change"])
                    for r in (res_d.get("inMemoryDataBRows") or [])
                    if r.get("Gene_Symbol") in hek_eval_genes
                }
                ev = B.evaluate_perturbation_metrics_v14(obs_hk, p_m, dir_hk, set(), math.log2(1.5), is_calibrated_lfc=True)
                rmse = math.sqrt(sum((obs_hk[g] - p_m[g]) ** 2 for g in hek_eval_genes) / max(1, len(hek_eval_genes)))
                dir_obs_mean = sum(obs_hk[g] for g in dir_hk) / max(1, len(dir_hk))
                dir_pred_mean = sum(p_m[g] for g in dir_hk) / max(1, len(dir_hk))
                return {
                    "hits_down_at_20": round(float(ev["hits_down_at_20"]), 6),
                    "hits_up_at_20": round(float(ev["hits_up_at_20"]), 6),
                    "ap_down_all": round(float(ev["ap_down_all"]), 6),
                    "ap_up_all": round(float(ev["ap_up_all"]), 6),
                    "cal_slope_all": round(float(ev["cal_slope_all"]), 6),
                    "rmse_all": round(rmse, 6),
                    "directTargetMeanObservedLog2FC": round(dir_obs_mean, 6),
                    "directTargetMeanPredictedLog2FC": round(dir_pred_mean, 6),
                }

            post_prov_hk = res_hk_meas.get("postPerturbationAgo2IpProvenance") or {}
            eff_loaded_hk = float(
                res_hk_meas.get("postPerturbationPoolShare")
                or post_prov_hk.get("observedPerturbedLoadedShare")
                or pt_info["measuredCalibratedAgo2Share"]
                or raw_sh_hk
            )
            hek_exposure_cohorts[coh_id] = {
                "targetGuide": mir_c,
                "postTfxSampleIds": pt_info["sampleIds"],
                "exposureAssayType": "total_small_rna",
                "exposureIdentifiabilityTier": post_prov_hk.get("exposureIdentifiabilityTier"),
                "unloadedDuplexConfoundingInterval": post_prov_hk.get("unloadedDuplexConfoundingInterval"),
                "measuredRawSmallRnaShare": round(raw_sh_hk, 6),
                "measuredCalibratedAgo2Share": pt_info["measuredCalibratedAgo2Share"],
                "effectiveLoadedAgo2Share": round(eff_loaded_hk, 6),
                "blindMimic35PctMetrics": _score_hk(res_hk_blind),
                "measuredSmallRnaShareMetrics": _score_hk(res_hk_meas),
            }

        # ------------------------------------------------------------------
        # Arm B: GSE310325 4N-UMI AQ-seq vs GSE303781 Ligation TruSeq on 16 HeLa Contrasts
        # ------------------------------------------------------------------
        med_hela_vec = np.median(mat_h, axis=1)
        hela_rna_tsv = "Gene_Symbol\tTPM\n" + "\n".join(
            f"{genes_h[i]}\t{float(med_hela_vec[i]):.6f}" for i in range(len(genes_h)) if float(med_hela_vec[i]) > 0.0
        )
        aq_base = A.run_analysis(
            db,
            {
                "tissue": "endometrium",
                "condition": "cancer",
                "inputType": "aqseq",
                "baselineRnaText": hela_rna_tsv,
                "dataUseAcknowledged": True,
                "options": {"presetProfile": DEFAULT_CANONICAL_PRESET_ID},
            },
            tmp / "aqseq_s1",
            transient_input_path=req_inputs["GSE310325_HeLa_AQseq_counts.csv.gz"],
            transient_source_label="GSE310325_HeLa_AQseq_counts.csv.gz",
        )
        st_aq_loaded = A.load_analysis_state(tmp / "aqseq_s1", aq_base["jobId"])
        aq_raw_mir = {str(k): float(v) for k, v in (st_aq_loaded.get("rawMirnaWeights") or {}).items() if float(v) > 0.0}
        shared_guides = sorted(set(aq_raw_mir) & {k for k, v in hela_truseq.items() if float(v) > 0.0})
        sp_aq = float(
            B._spearman_np(
                [math.log10(aq_raw_mir[g]) for g in shared_guides],
                [math.log10(float(hela_truseq[g])) for g in shared_guides],
            )
        )

        arm_b_tasks: list[dict[str, Any]] = []
        for c_idx, cond_k in enumerate(cols_h):
            if cond_k not in B.ACUTE_HELA_GUIDES:
                continue
            mir_g = B.ACUTE_HELA_GUIDES[cond_k]
            loo_j = [j for j in range(len(cols_h)) if j != c_idx]
            c_vec = np.median(mat_h[:, loo_j], axis=1)
            comp_16 = {genes_h[i]: float(c_vec[i]) for i in range(len(genes_h)) if c_vec[i] > 0.0}
            eval_16 = tuple(sorted(genes_h[i] for i in range(len(genes_h)) if c_vec[i] >= 1.0))
            eval_16_set = set(eval_16)
            obs_16 = {
                genes_h[i]: float(math.log2((float(mat_h[i, c_idx]) + 0.1) / (float(c_vec[i]) + 0.1)))
                for i in range(len(genes_h))
                if genes_h[i] in eval_16_set
            }
            fam_16 = set(families.get(mir_g, []))
            dir_16 = tuple(sorted(g for g in eval_16_set if any(g in sites[f] for f in fam_16)))
            for tag_m, prof_m, load_m in (
                ("truseq", hela_truseq, "calibrated"),
                ("aqseq", aq_raw_mir, "5nt_linear"),
            ):
                arm_b_tasks.append({
                    "db": str(db),
                    "tmp": str(tmp),
                    "tag": tag_m,
                    "cond": cond_k,
                    "mirna": mir_g,
                    "pid": int(pid_hela),
                    "prof": prof_m,
                    "comp_tpm": comp_16,
                    "load_mode": load_m,
                    "dbhash": dbhash,
                    "eval_genes": eval_16,
                    "obs_lfc": obs_16,
                    "dir_genes": dir_16,
                })
        truseq_rows_16 = []
        aqseq_rows_16 = []
        with ProcessPoolExecutor(
            max_workers=min(len(arm_b_tasks), os.cpu_count() or 4),
            mp_context=mp.get_context("spawn"),
        ) as pool_b:
            for tag_out, ev_out in pool_b.map(_ext04_arm_b_worker, arm_b_tasks):
                if tag_out == "truseq":
                    truseq_rows_16.append(ev_out)
                else:
                    aqseq_rows_16.append(ev_out)

        def _avg_m16(rows_m: list[dict[str, Any]]) -> dict[str, float]:
            out_avg: dict[str, float] = {}
            for k in ("hits_down_at_20", "hits_up_at_20", "roc_up_all", "ap_up_all", "roc_down_all", "ap_down_all", "cal_slope_all"):
                src_k = "roc_down" if (k == "roc_down_all" and rows_m and rows_m[0].get("roc_down_all") is None) else k
                vals_k = [float(r[src_k]) for r in rows_m if r.get(src_k) is not None and math.isfinite(float(r[src_k]))]
                out_avg[k] = round(float(np.mean(vals_k)), 6) if vals_k else 0.0
            return out_avg

        # ------------------------------------------------------------------
        # Arm C: Chronic GSE259373/GSE259374 MIR125B1 CRISPR KO + 70-Allocation Null
        # ------------------------------------------------------------------
        crc_ko = B.load_gse259375_colorectal_ko(conn, bench_dir)
        crc_genes = crc_ko["genes"]
        wt_tpm = {crc_genes[i]: float(crc_ko["tpm_wt"][i]) for i in range(len(crc_genes)) if float(crc_ko["tpm_wt"][i]) > 0.0}
        eval_crc = {crc_genes[i] for i in range(len(crc_genes)) if float(crc_ko["tpm_wt"][i]) >= 1.0}
        obs_125b = {
            crc_genes[i]: float(math.log2((float(crc_ko["tpm_ko_125b"][i]) + 0.1) / (float(crc_ko["tpm_wt"][i]) + 0.1)))
            for i in range(len(crc_genes))
            if crc_genes[i] in eval_crc
        }
        fam_125 = set(families.get("hsa-miR-125b-5p", []))
        dir_125 = {g for g in eval_crc if any(g in sites[f] for f in fam_125)}

        jid_crc = hashlib.md5(b"ext04_crc_125b").hexdigest()
        st_crc = B._make_state_v14(
            conn, db, tmp, jid_crc, pid_colon, crc_ko["mirna_weights"], wt_tpm,
            matching_mode="continuous_langmuir", site_overlap_mode="competitive", cached_db_hash=dbhash,
            close_site_interaction_mode="boltzmann_cooperative_13nt", steric_exclusion_gap_nt=7,
            continuous_survival_formula="coupled_steady_state_kinetic", active_mirna_fraction=0.85,
            apo_ago2_turnover_ratio=2.5, cds_decoy_demand_fraction=0.30,
            post_binding_efficacy_mode="pure_context_orthogonal", nonconserved_seed_sponge_fraction=0.25,
            amplitude_calibration_mode="nested_cv_calibrated", persist_disk=False,
        )
        res_ko = A.run_option_mirna_perturbation(
            db,
            dict(
                jobId=st_crc["jobId"], _inMemoryState=st_crc, mirna="hsa-miR-125b-5p", effect="crispr_ko",
                locusId="MIR125B1", locusShareMode="auto",
                sisterArmReplicateCounts={
                    "hsa-miR-125b-1-3p": crc_ko["cccr_rep_counts_by_mir"].get("hsa-miR-125b-1-3p", [12, 14, 11]),
                    "hsa-miR-125b-2-3p": crc_ko["cccr_rep_counts_by_mir"].get("hsa-miR-125b-2-3p", [8, 9, 10]),
                },
                tfCascadeMode="chronic", evaluateDoseStability=False, pointPredictionOnly=True,
                _skipDiskCsv=True, _returnInMemoryRows=True, _skipSibOthChannels=True,
                closeSiteInteractionMode="boltzmann_cooperative_13nt", stericExclusionGapNt=7,
                continuousSurvivalFormula="coupled_steady_state_kinetic", activeMirnaFraction=0.85,
                apoAgo2TurnoverRatio=2.5, cdsDecoyDemandFraction=0.30,
                postBindingEfficacyMode="pure_context_orthogonal", nonconservedSeedSpongeFraction=0.25,
                amplitudeCalibrationMode="nested_cv_calibrated",
            ),
            tmp,
        )
        res_ko_primary = A.run_option_mirna_perturbation(
            db,
            dict(
                jobId=st_crc["jobId"], _inMemoryState=st_crc, mirna="hsa-miR-125b-5p", effect="crispr_ko",
                locusId="MIR125B1", locusShareMode="auto",
                sisterArmReplicateCounts={
                    "hsa-miR-125b-1-3p": crc_ko["cccr_rep_counts_by_mir"].get("hsa-miR-125b-1-3p", [12, 14, 11]),
                    "hsa-miR-125b-2-3p": crc_ko["cccr_rep_counts_by_mir"].get("hsa-miR-125b-2-3p", [8, 9, 10]),
                },
                tfCascadeMode="off", evaluateDoseStability=False, pointPredictionOnly=True,
                _skipDiskCsv=True, _returnInMemoryRows=True, _skipSibOthChannels=True,
                closeSiteInteractionMode="boltzmann_cooperative_13nt", stericExclusionGapNt=7,
                continuousSurvivalFormula="coupled_steady_state_kinetic", activeMirnaFraction=0.85,
                apoAgo2TurnoverRatio=2.5, cdsDecoyDemandFraction=0.30,
                postBindingEfficacyMode="pure_context_orthogonal", nonconservedSeedSpongeFraction=0.25,
                amplitudeCalibrationMode="nested_cv_calibrated",
            ),
            tmp,
        )
        pred_ko_primary = {
            str(r["Gene_Symbol"]): float(r.get("calibrated_log2_fold_change") or r["log2_fold_change"])
            for r in (res_ko_primary.get("inMemoryDataBRows") or [])
            if r.get("Gene_Symbol") in eval_crc
        }
        ev_ko_primary = B.evaluate_perturbation_metrics_v14(obs_125b, pred_ko_primary, dir_125, set(), math.log2(1.5), is_calibrated_lfc=True)
        pred_ko = {
            str(r["Gene_Symbol"]): float(r.get("calibrated_log2_fold_change") or r["log2_fold_change"])
            for r in (res_ko.get("inMemoryDataBRows") or [])
            if r.get("Gene_Symbol") in eval_crc
        }
        ev_ko = B.evaluate_perturbation_metrics_v14(obs_125b, pred_ko, dir_125, set(), math.log2(1.5), is_calibrated_lfc=True)
        d_obs_125 = [obs_125b[g_x] for g_x in dir_125]
        b_obs_125 = [obs_125b[g_x] for g_x in eval_crc if g_x not in dir_125]
        all_sorted_125 = sorted((obs_125b[g_x], 1 if g_x in dir_125 else 0) for g_x in eval_crc)
        sum_r_pos_125 = sum(idx_r + 1 for idx_r, (_v_r, y_r) in enumerate(all_sorted_125) if y_r == 1)
        n1_125, n0_125 = len(d_obs_125), len(b_obs_125)
        mw_auc_125 = (sum_r_pos_125 - n1_125 * (n1_125 + 1) / 2.0) / max(1, n1_125 * n0_125)
        delta_mean_125 = float(np.mean(d_obs_125) - np.mean(b_obs_125))

        # Exact C(8, 4) = 70 demeaned within-condition biological unit null calibration (`4` MIR125B1 KO clones x 2 passages = 8 units demeaned by clone)
        with gzip.open(req_inputs["GSE259373_raw_counts.txt.gz"], "rt", encoding="utf-8") as fh_raw:
            hdr_r = fh_raw.readline().strip().split("\t")
            s_names = hdr_r[7:]
            ko8_cols = [s_names.index(c_nm) for c_nm in ("A12_1", "A12_3", "A13_1", "A13_3", "A17_1", "A17_4", "A22_1", "A22_3")]
            g_list_n: list[str] = []
            len_kb_n: list[float] = []
            mat_n_rows: list[list[float]] = []
            for ln in fh_raw:
                pts = ln.strip().split("\t")
                if pts[5] != "protein_coding" or not pts[6].strip() or float(pts[1]) <= 0:
                    continue
                g_sym = pts[6].strip().upper()
                if g_sym in eval_crc and g_sym not in set(g_list_n):
                    g_list_n.append(g_sym)
                    len_kb_n.append(float(pts[1]) / 1000.0)
                    vals_all = pts[7:]
                    mat_n_rows.append([float(vals_all[ci]) for ci in ko8_cols])
        arr_8 = np.asarray(mat_n_rows, dtype=np.float64)
        rpk_8 = arr_8 / np.asarray(len_kb_n, dtype=np.float64)[:, None]
        tpm_8 = rpk_8 / np.sum(rpk_8, axis=0, keepdims=True) * 1e6
        log_8 = np.log2(tpm_8 + 0.1)
        # Demean each 2-passage clone pair so all 8 residualized columns are exchangeable zero-treatment-effect units
        for cl_j in range(0, 8, 2):
            mu_pair = 0.5 * (log_8[:, cl_j] + log_8[:, cl_j + 1])[:, None]
            log_8[:, cl_j : cl_j + 2] -= mu_pair
        grand_mu = np.mean(np.log2(tpm_8 + 0.1), axis=1, keepdims=True)
        demeaned_tpm_8 = np.maximum(0.0, (2.0 ** (grand_mu + log_8)) - 0.1)

        unit_names_8 = [f"U{u_i + 1}" for u_i in range(8)]
        mat_lines = ["Gene_Symbol\t" + "\t".join(unit_names_8)]
        for gi_n, gs_n in enumerate(g_list_n):
            mat_lines.append(gs_n + "\t" + "\t".join(f"{float(demeaned_tpm_8[gi_n, uj]):.4f}" for uj in range(8)))
        mat_txt_8 = "\n".join(mat_lines) + "\n"

        # Evaluate Reverse MiRAGE on the canonical balanced 4v4 split (with internal exact 70-allocation permutation calibration)
        # AND directly across all C(8,4)=70 analytic contrast splits!
        des_lines = ["sample\tgroup\tdonor\tbiosample\tbatch"]
        for uj, unm in enumerate(unit_names_8):
            grp_u = "control" if uj < 4 else "treatment"
            des_lines.append(f"{unm}\t{grp_u}\tD{uj + 1}\tBS{uj + 1}\tB1")
        rv_null = A.run_option_reverse_mirage(
            db,
            {
                "jobId": st_crc["jobId"],
                "_inMemoryState": st_crc,
                "replicateMatrixText": mat_txt_8,
                "replicateDesignText": "\n".join(des_lines) + "\n",
                "permutationCount": 70,
                "perturbationTimeframe": "chronic",
                "_skipDiskCsv": True,
            },
            tmp,
        )
        # Fast parallel check of BH-FDR false-positive count across all C(8, 4) = 70 splits using summary effect+SE
        fp_70_count = 0
        min_q_across_70 = 1.0
        all_70_combos = list(itertools.combinations(range(8), 4))
        prepared_70: list[tuple[list[float], list[float]]] = []
        for ctrl_tuple in all_70_combos:
            c_set = set(ctrl_tuple)
            t_idx = [u for u in range(8) if u not in c_set]
            c_idx_l = list(ctrl_tuple)
            diff_v = (np.mean(log_8[:, t_idx], axis=1) - np.mean(log_8[:, c_idx_l], axis=1)).tolist()
            var_c = np.var(log_8[:, c_idx_l], axis=1, ddof=1)
            var_t = np.var(log_8[:, t_idx], axis=1, ddof=1)
            se_v = np.maximum(0.05, np.sqrt(var_c / 4.0 + var_t / 4.0)).tolist()
            prepared_70.append((diff_v, se_v))
        n_null_workers = min(10, os.cpu_count() or 4)
        chunk_sz = max(1, (len(prepared_70) + n_null_workers - 1) // n_null_workers)
        null_tasks = [
            {
                "db": str(db),
                "tmp": str(tmp),
                "st_crc": st_crc,
                "g_list": g_list_n,
                "eff_chunks": prepared_70[s_i : s_i + chunk_sz],
            }
            for s_i in range(0, len(prepared_70), chunk_sz)
        ]
        with ProcessPoolExecutor(
            max_workers=len(null_tasks),
            mp_context=mp.get_context("spawn"),
        ) as pool_null:
            for fp_c, mq_c in pool_null.map(_ext04_null_chunk_worker, null_tasks):
                fp_70_count += int(fp_c)
                if mq_c < min_q_across_70:
                    min_q_across_70 = float(mq_c)

    report: dict[str, Any] = {
        "reproducibility_manifest": {
            "externalEvidenceSchemaVersion": B.EXTERNAL_EVIDENCE_SCHEMA_VERSION,
            "modelVersion": B.MODEL_VERSION,
            "codeProvenanceVersion": B.CODE_PROVENANCE_VERSION,
            "analysisStateSchemaVersion": B.ANALYSIS_STATE_SCHEMA_VERSION,
            "referenceDbContentHash": dbhash,
            "geoBenchmarkInputsSha256": input_hashes,
            "calibrationCoefficientProvenance": dict(CALIBRATION_COEFFICIENT_PROVENANCE),
            "codeFilesSha256": code_hashes,
        },
        "designScope": (
            "EXT-04 orthogonal public-GEO multi-modality and chronic validation lock: "
            "(A) post-perturbation measured exposure oracle (GSE140214 real HeLa AGO2-IP & GSE196460 HEK293T post-transfection small-RNA BigWigs), "
            "(B) 4N-UMI AQ-seq (GSE310325) vs ligation TruSeq (GSE303781) across 16 HeLa acute contrasts, and "
            "(C) chronic precursor CRISPR KO (GSE259373/GSE259374 MIR125B1) + exact C(8,4)=70 demeaned Reverse MiRAGE null calibration."
        ),
        "armA_measuredExposureOracle": {
            "gse140214HeLaAgo2Ip": {"studyAccession": "GSE140214", "cohorts": ip140_cohorts},
            "gse196460MeasuredPostTransfectionExposure": {"studyAccession": "GSE196460_on_GSE197483", "cohorts": hek_exposure_cohorts},
        },
        "armB_aqseqVsTruseqPlatformFidelity": {
            "aqseqAccession": "GSE310325",
            "truseqAccession": "GSE303781",
            "perturbationSeriesAccession": "GSE140217",
            "nContrastsEvaluated": len(aqseq_rows_16),
            "sharedHeLaGuideCount": len(shared_guides),
            "log10AbundanceSpearman": round(sp_aq, 6),
            "truseqMacroMean16": _avg_m16(truseq_rows_16),
            "aqseqMacroMean16": _avg_m16(aqseq_rows_16),
        },
        "armC_chronicCrisprKoAndReverseNullCalibration": {
            "mir125b1CrisprKo": {
                "rnaAccession": "GSE259373",
                "smallRnaAccession": "GSE259374",
                "deletedPrecursorLoci": res_ko.get("deletedPrecursorLoci"),
                "regimeBanner": (res_ko.get("applicabilityScopeAudit") or {}).get("regimeBanner"),
                "perArmRetention": res_ko.get("perArmRetention"),
                "directVsBackgroundDerepressionAuc": round(float(mw_auc_125), 6),
                "directMinusBackgroundMeanLog2FC": round(float(delta_mean_125), 6),
                "wholeTranscriptome1_5xRocAucPrimary": round(float(ev_ko_primary["roc_up_all"]), 6),
                "directDerepressionRocAuc": round(float(ev_ko["roc_up_all"]), 6),
                "directDerepressionHitsUpAt20": round(float(ev_ko["hits_up_at_20"]), 6),
            },
            "reverseNullCalibration70Allocations": {
                "allocationsEvaluated": len(all_70_combos),
                "falsePositiveAllocationsAtQ0_05": fp_70_count,
                "empiricalFamilywiseFprAtQ0_05": round(fp_70_count / max(1, len(all_70_combos)), 6),
                "minObservedAnalyticQAcross70NullSplits": round(min_q_across_70, 6),
                "canonicalSplitPermutationSummary": rv_null.get("permutationDesignSummary"),
            },
        },
    }
    if compare_with is not None:
        prior = json.loads(compare_with.read_text(encoding="utf-8"))
        first_d = primary_result_digest(prior)
        second_d = primary_result_digest(report)
        if first_d != second_d:
            raise ValueError(f"Independent EXT-04 replays disagree: {first_d} != {second_d}")
        report["independentReplay"] = {"firstResultSha256": first_d, "secondResultSha256": second_d}

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    if md_out is not None:
        md_out.parent.mkdir(parents=True, exist_ok=True)
        md_out.write_text(render_modality_markdown(report), encoding="utf-8")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path, required=True)
    parser.add_argument("--bench-dir", type=Path, required=True)
    parser.add_argument("--ext-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--compare-with", type=Path, default=None)
    parser.add_argument("--md-out", type=Path, default=None)
    ns = parser.parse_args()
    execute(ns.db, ns.bench_dir, ns.ext_dir, ns.out, compare_with=ns.compare_with, md_out=ns.md_out)
