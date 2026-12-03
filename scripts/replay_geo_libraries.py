"""Reproduce the Stage 5 acute benchmark from author-deposited individual libraries.

Run twice in fresh processes; --compare-with requires matching inputs and results.
NumPy is needed only for this benchmark. See the README for data sources.
"""
from __future__ import annotations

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
import sys
import tempfile
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts import benchmark_rank_contrast as ranking
from scripts import run_benchmark_evaluation as B

COHORTS = {"HeLa": ("GSE140217", 34, 5), "HEK293FT": ("GSE140218", 24, 3)}
MODES = ("continuous_langmuir", "loading_competition_only")
METRICS = ("hits_up_at_20", "hits_down_at_20", "roc_up_all", "ap_up_all")
SOURCE_FILES = ("scripts/replay_geo_libraries.py", "scripts/run_benchmark_evaluation.py",
                "scripts/benchmark_rank_contrast.py", "server/analysis.py")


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
            # Draw one sign per batch and apply it to every library in that batch.
            # The same residual perturbation propagates through every contrast that shares a library.
            batches = sorted({r["batchId"] for r in design})
            batch_index = [batches.index(r["batchId"]) for r in design]
            signs = np.array(list(itertools.product((-1, 1), repeat=len(batches))))[:, batch_index]
            study_score_differences = {f"{mode}/{metric}": [] for mode in MODES for metric in ranking.METRICS}
            for cond, guide in sorted(guides.items()):
                treated, pools, w = controls(design, cond)
                # Each focal replicate contributes equally; its entire control pool is from the same batch.
                base = np.mean([np.mean(expr[:, pool], axis=1) for pool in pools], axis=0)
                competition_tpm = {g: float(v) for g, v in zip(genes, base) if v > 0}
                ctpm = {g: v for g, v in competition_tpm.items() if v >= 1}
                estimated = log_expr @ w
                observed = {g: float(v) for g, v in zip(genes, estimated) if g in ctpm}
                fam = set(families.get(guide, []))
                direct = {g: -max(sites[f].get(g, 0) for f in fam) for g in ctpm if any(g in sites[f] for f in fam)}
                preds = {"TargetScan": direct, "Endogenous_Calibrated_Linear_TS":
                         B.compute_parameter_free_endogenous_score(cal, fam, direct, set(ctpm), families, sites)}
                configs = {}
                for mode in MODES:
                    jid = hashlib.sha256(f"{cell}/{guide}/{mode}".encode()).hexdigest()[:32]
                    state = B._make_state_v14(conn, db, temp, jid, pid, profile, competition_tpm,
                                              matching_mode=mode, site_overlap_mode="competitive", cached_db_hash=dbhash)
                    req = dict(jobId=jid, mirna=guide, effect="mimic_35pct", tfCascadeMode="off",
                               evaluateDoseStability=False, counterfactualEquilibriumMode="fixed_endpoint_activities",
                               isoformCooccurrenceAssumption="tandem_apa_nested")
                    res = B.run_option_mirna_perturbation(db, req, temp)
                    pred, *_ = B._read_pred_and_rows(temp, jid, res)
                    if not set(ctpm) <= pred.keys():
                        raise ValueError("Model output lacks evaluated genes")
                    preds[mode] = pred
                    configs[mode] = state["effectiveModelConfigHash"]
                    shutil.rmtree(temp / jid)
                vals = {}
                for model, pred in preds.items():
                    ev = B.evaluate_perturbation_metrics_v14(observed, pred, set(direct), set(), math.log2(1.5),
                                                              is_calibrated_lfc=model in MODES)
                    vals[model] = {k: None if ev[k] is None else round(ev[k], 8) for k in METRICS}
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
                # One bounded CI per perturbation for a pre-specified biological estimand.
                # Average within each library first, preserving covariance between target genes.
                panel = [i for i,g in enumerate(genes) if g in direct]
                ci = effect = None
                if panel:
                    effect = float(estimated[panel].mean())
                    se = np.linalg.norm(residual[panel].mean(axis=0)) * np.linalg.norm(w) / math.sqrt(df)
                    half = B.analysis_mod._student_t_crit_975(df) * se
                    ci = [round(effect-half, 9), round(effect+half, 9)]
                    effect = round(effect, 9)
                rec = dict(cohort=cell, condition=cond, guide=guide, configHashes=configs, nGenes=len(ctpm),
                           competitionBackgroundGeneCount=len(competition_tpm),
                           geneSetSha256=B._sha256_gene_list(set(ctpm)), directTargets=len(direct),
                           directMeanLog2FC=effect, directMeanCi95=ci, residualDf=df,
                           controlType="within_batch_other_transfections_LOO", treated=[design[i]["sampleId"] for i in treated],
                           controlsByTreated=[[design[i]["sampleId"] for i in pool] for pool in pools],
                           metrics=vals)
                # lsy-6 is a transfected exogenous negative control in HeLa. Only estimate
                # the observed contrast for batches where both libraries were measured.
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
                print(f"{cell} {cond}: {len(ctpm)} genes", flush=True)
            gran[f"pairedModelBatchSensitivity_{cell}"] = {
                "method": "joint_Rademacher_batch_residual_perturbation_fixed_ranks",
                "batchCount": len(batches),
                "signPatterns": len(signs),
                "qualification": "few_batches_descriptive_not_confirmatory",
                "central95PercentOfPatterns": {
                    key: np.quantile(np.mean(rows, axis=0), [0.025, 0.975]).round(8).tolist()
                    for key, rows in study_score_differences.items()
                },
            }
    conn.close()
    for model in contrasts[0]["metrics"]:
        scores[model] = {k: round(float(np.mean([r["metrics"][model][k] for r in contrasts
                         if r["metrics"][model][k] is not None])), 8) for k in METRICS}
    manifest = dict(externalEvidenceSchemaVersion=B.EXTERNAL_EVIDENCE_SCHEMA_VERSION, modelVersion=B.MODEL_VERSION,
        analysisStateSchemaVersion=B.ANALYSIS_STATE_SCHEMA_VERSION, codeProvenanceVersion=B.CODE_PROVENANCE_VERSION,
        referenceDbContentHash=dbhash, codeFilesSha256={name:B._sha256_file(ROOT / name) for name in SOURCE_FILES},
        geoBenchmarkInputsSha256=input_hashes, acute28EffectiveConfigHashes=sorted({v for r in contrasts for v in r["configHashes"].values()}),
        acute28EvaluatedGeneSetsDigestSha256=digest([r["geneSetSha256"] for r in contrasts]),
        acute28ControlDefinitionsDigestSha256=digest([[r["treated"],r["controlsByTreated"]] for r in contrasts]))
    report = dict(reproducibility_manifest=manifest, section2_dataset_attrition_and_independence_scope={"localGeoMatrixGranularity":gran},
                  contrasts=contrasts, macroMean28=scores)
    if args.compare_with:
        prior = json.loads(args.compare_with.read_text())
        prior.pop("independentReplay", None)
        if digest(prior) != digest(report):
            raise ValueError("Independent replay disagrees with the first report")
        report["independentReplay"] = {"firstResultSha256":digest(prior), "secondResultSha256":digest(report)}
    args.out.write_text(json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ("db", "bench-dir", "library-dir", "out"):
        parser.add_argument("--" + opt, type=Path, required=True)
    parser.add_argument("--compare-with", type=Path)
    run(parser.parse_args())
