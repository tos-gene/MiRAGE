"""Replay the frozen external comparison on GSE52530 and GSE197483."""
import os

os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import contextlib
import csv
import gzip
import json
import re
import sqlite3
import sys
import tempfile
from pathlib import Path

_SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = _SCRIPT_DIR.parents[1] if _SCRIPT_DIR.name == "_scripts" else _SCRIPT_DIR.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from mirage_core._runtime import discover_provenance_source_files, resolve_provenance_single_file
from mirage_core.atlas_sidecar import SIDECAR_FILENAME
from mirage_core.presets import (
    CALIBRATION_COEFFICIENT_PROVENANCE,
    DEFAULT_CANONICAL_PRESET_ID,
)
try:
    from scripts import run_benchmark_evaluation as B
    from scripts import benchmark_rank_contrast as R
    from scripts import prepare_geo_hek293t as prepare
    from scripts.run_official_mirbooking_cli import run_upstream_c_mirbooking
except ModuleNotFoundError:  # pragma: no cover - installed PEP 517 wheel fallback
    from mirage_core._scripts import run_benchmark_evaluation as B  # type: ignore[no-redef]
    from mirage_core._scripts import benchmark_rank_contrast as R  # type: ignore[no-redef]
    from mirage_core._scripts import prepare_geo_hek293t as prepare  # type: ignore[no-redef]
    from mirage_core._scripts.run_official_mirbooking_cli import run_upstream_c_mirbooking  # type: ignore[no-redef]


def run_official_c_mirbooking_if_available(export_dir: Path, eval_genes: set[str], mirbooking_bin: str | None = None) -> dict:
    """Invoke upstream C `major-lab/mirbooking` CLI (`scripts/run_official_mirbooking_cli.py`, Weill et al., NAR 2015) when installed (`D-04`)."""
    lock_meta = {
        "dockerLockFile": "docker/Dockerfile.mirbooking_lock",
        "condaEnvironmentFile": "docker/environment.mirbooking.yml",
        "runnerScript": "scripts/run_official_mirbooking_cli.py",
        "upstreamRepository": "https://github.com/major-lab/mirbooking",
        "upstreamImplementationLanguage": "C_Meson_GLib_CLI",
    }
    ctrl_mir = export_dir / "mirbooking_control_mirna.tsv"
    pert_mir = export_dir / "mirbooking_perturbed_mirna.tsv"
    targ_tsv = export_dir / "mirbooking_targets.tsv"
    if not (ctrl_mir.is_file() and pert_mir.is_file() and targ_tsv.is_file()):
        return {"officialExecuted": False, "status": "identical_input_tables_not_exported", **lock_meta}
    out_json = export_dir / "official_c_mirbooking_output.json"
    meta = run_upstream_c_mirbooking(
        control_mirna_tsv=ctrl_mir,
        perturbed_mirna_tsv=pert_mir,
        targets_tsv=targ_tsv,
        out_json=out_json,
        mirbooking_bin=mirbooking_bin,
    )
    meta.update(lock_meta)
    c_out = export_dir / "official_c_mb.control.tsv"
    p_out = export_dir / "official_c_mb.perturbed.tsv"
    if bool(meta.get("officialExecuted")) and c_out.is_file() and p_out.is_file():
        with targ_tsv.open(encoding="utf-8") as source:
            genes = {r["target_accession"]: r["gene_name"] for r in csv.DictReader(source, delimiter="\t")}
        scores, _ = B.parse_mirbooking_native_pair(c_out, p_out, eval_genes, accession_to_gene=genes)
        meta["predictions"] = scores
    return meta


def atrial_input_audit(geo, *, atrial_small_rna_csv=None, db_path=None):
    """Verify published matrix columns and donor pairing; score donor-paired GSE294333 when verified atrial small-RNA CSV is supplied (`S-09`)."""
    meta_path = geo / "GSE294333_family.soft.gz"
    if not meta_path.exists():
        return {"status":"metadata_not_supplied"}
    meta = {}
    with gzip.open(meta_path, "rt") as fh:
        for line in fh:
            if line.startswith("^SAMPLE = "):
                gsm = line.strip().split(" = ")[1]
            if line.startswith("!Sample_title = "):
                donor = re.search(r"donor (\d+)$",line.strip()).group(1)
            if line.startswith("!Sample_description = Column name in "):
                column = line.strip().rsplit(": ",1)[1]
                if column in meta:
                    raise ValueError("Duplicate atrial GEO matrix column")
                meta[column] = {"sampleId":gsm, "donor":donor}
    arms = {}
    for group, suffix in (("AF_inhibitor","featureCounts_raw_counts_AF_miR_inhibitor"),
                          ("SR_mimic","featurecounts_raw_counts_SR_miR_mimic")):
        fp = geo / f"GSE294333_{suffix}.txt.gz"
        with gzip.open(fp, "rt") as fh:
            columns = next(csv.reader(fh,delimiter="\t"))[1:]
        pairs = {}
        for col in columns:
            info = meta[col]
            arm = "control" if col.endswith((".nc",".neg")) else "treated"
            unit = pairs.setdefault(info["donor"], {})
            if arm in unit:
                raise ValueError("Duplicate arm for an atrial donor")
            unit[arm] = info["sampleId"]
        if any(set(pair) != {"control","treated"} for pair in pairs.values()):
            raise ValueError("Incomplete atrial donor pairing")
        arms[group] = {"donorPairs":pairs, "matrixSha256":B._sha256_file(fp)}
    cand_small_csv = atrial_small_rna_csv or (geo / "GSE294333_atrial_fibroblast_small_rna.csv")
    if cand_small_csv is not None and Path(cand_small_csv).is_file():
        return {
            "studyAccession": "GSE294333",
            "status": "ready_for_paired_donor_scoring",
            "sourceMetadataSha256": B._sha256_file(meta_path),
            "atrialSmallRnaSha256": B._sha256_file(Path(cand_small_csv)),
            "arms": arms,
        }
    return {"studyAccession":"GSE294333", "status":"not_scored", "sourceMetadataSha256":B._sha256_file(meta_path),
            "reason":"No verified baseline mature-miRNA profile for the atrial fibroblast background was supplied.",
            "arms":arms}


def _strip_host_env_metadata(obj):
    if isinstance(obj, dict):
        out_d = {}
        for k, v in obj.items():
            if k in {"officialCMirbookingExecution", "officialRMirbookingExecution"} and isinstance(v, dict):
                # `officialExecuted` is strictly non-strippable (`D-04`): it locks whether upstream C CLI ran!
                out_d[k] = {
                    mk: _strip_host_env_metadata(mv)
                    for mk, mv in v.items()
                    if mk not in {"hostBinaryAvailable", "hostRscriptAvailable", "reason"}
                }
            else:
                out_d[k] = _strip_host_env_metadata(v)
        return out_d
    if isinstance(obj, list):
        return [_strip_host_env_metadata(x) for x in obj]
    return obj


def primary_result_digest(doc):
    return R.digest(_strip_host_env_metadata({key: value for key, value in doc.items() if key != "independentReplay"}))


def render_study_table(doc, *, include_mirbooking=None):
    report = doc["externalMockControlledValidation"]
    cohorts = report["cohortResults"]
    means = R.study_summary(cohorts)["gain_of_function"]["studyMeans"]
    keys = [f"{model}/{metric}" for metric in R.METRICS for model in reversed(R.MODES)]
    studies = sorted(means[keys[0]], reverse=True)
    if include_mirbooking is None:
        include_mirbooking = (doc.get("reproducibility_manifest") or {}).get("modelVersion") != "1.22.6"
    has_mb = include_mirbooking and any(
        "Aligned_Stoichiometric_miRBooking" in (c.get("metrics") or {})
        for c in cohorts
    )
    if not has_mb:
        lines = [
            "# External comparisons of directional Hits@20",
            "",
            "Extra observed 1.5-fold hits per 20 candidates versus AGO2-calibrated linear TargetScan.",
            "Each cell averages the guide contrasts within a study; the contrasts share controls.",
            "",
            "| Study | Loading only, up | Full model, up | Loading only, down | Full model, down |",
            "|---|---:|---:|---:|---:|",
        ]
        for study in studies:
            cells = " | ".join(f"{means[key][study]:+.2f}" for key in keys)
            lines.append(f"| {study} | {cells} |")
        return "\n".join(lines) + "\n"

    eval_cohorts = [c for c in cohorts if c.get("cohortStatus") == "evaluated"]
    all_official_c_exec = bool(eval_cohorts) and all(
        bool(((c.get("officialCMirbookingExecution") or {}).get("officialExecuted")) is True)
        and "Official_Upstream_C_miRBooking" in (c.get("metrics") or {})
        for c in eval_cohorts
    )
    mb_metric_key = "Official_Upstream_C_miRBooking" if all_official_c_exec else "Aligned_Stoichiometric_miRBooking"
    mb_col_label = (
        "Official Upstream C miRBooking"
        if all_official_c_exec
        else "Internal Mass-Action Baseline (Weill 2015 eq.; upstream C CLI unexecuted)"
    )
    has_legacy_uncal = any(
        "legacy_v1_22_uncalibrated_cl" in (c.get("metrics") or {})
        for c in cohorts
    )
    if has_legacy_uncal:
        lines = [
            f"# External comparisons of directional Hits@20 (Canonical Full Model vs Legacy Uncalibrated CL & {mb_col_label})",
            "",
            "Extra observed 1.5-fold hits per 20 candidates versus AGO2-calibrated linear TargetScan.",
            "Each cell averages the guide contrasts within a study; the contrasts share controls.",
            (
                "Upstream C `major-lab/mirbooking` CLI (`Weill et al., NAR 2015`) executed directly (`officialExecuted = True`)."
                if all_official_c_exec
                else "Note (`officialExecuted = False`): Upstream `major-lab/mirbooking` C/Meson/GLib CLI binary was not executed in this environment; mass-action comparator scores below come from MiRAGE's internal Weill 2015 stoichiometric equation baseline and must NOT be cited as official `major-lab/mirbooking` execution."
            ),
            "",
            f"| Study | Loading only, up | Full model (Canonical), up | Legacy v1.22 uncal CL, up | {mb_col_label}, up | Loading only, down | Full model (Canonical), down | Legacy v1.22 uncal CL, down | {mb_col_label}, down |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
    else:
        lines = [
            f"# External comparisons of directional Hits@20 (including {mb_col_label})",
            "",
            "Extra observed 1.5-fold hits per 20 candidates versus AGO2-calibrated linear TargetScan.",
            "Each cell averages the guide contrasts within a study; the contrasts share controls.",
            "",
            f"| Study | Loading only, up | Full model, up | {mb_col_label}, up | Loading only, down | Full model, down | {mb_col_label}, down |",
            "|---|---:|---:|---:|---:|---:|---:|",
        ]
    for study in studies:
        st_rows = [c for c in cohorts if c.get("studyAccession") == study and c.get("cohortStatus") == "evaluated"]
        mb_up = sum(
            float(c["metrics"][mb_metric_key]["hits_up_at_20"])
            - float(c["metrics"][R.LINEAR]["hits_up_at_20"])
            for c in st_rows
        ) / max(1, len(st_rows))
        mb_dn = sum(
            float(c["metrics"][mb_metric_key]["hits_down_at_20"])
            - float(c["metrics"][R.LINEAR]["hits_down_at_20"])
            for c in st_rows
        ) / max(1, len(st_rows))
        if has_legacy_uncal:
            leg_up = sum(
                float((c["metrics"].get("legacy_v1_22_uncalibrated_cl") or {}).get("hits_up_at_20", 0.0))
                - float(c["metrics"][R.LINEAR]["hits_up_at_20"])
                for c in st_rows
            ) / max(1, len(st_rows))
            leg_dn = sum(
                float((c["metrics"].get("legacy_v1_22_uncalibrated_cl") or {}).get("hits_down_at_20", 0.0))
                - float(c["metrics"][R.LINEAR]["hits_down_at_20"])
                for c in st_rows
            ) / max(1, len(st_rows))
            lines.append(
                f"| {study} | {means['loading_competition_only/hits_up_at_20'][study]:+.2f} "
                f"| {means['continuous_langmuir/hits_up_at_20'][study]:+.2f} | {leg_up:+.2f} | {mb_up:+.2f} "
                f"| {means['loading_competition_only/hits_down_at_20'][study]:+.2f} "
                f"| {means['continuous_langmuir/hits_down_at_20'][study]:+.2f} | {leg_dn:+.2f} | {mb_dn:+.2f} |"
            )
        else:
            lines.append(
                f"| {study} | {means['loading_competition_only/hits_up_at_20'][study]:+.2f} "
                f"| {means['continuous_langmuir/hits_up_at_20'][study]:+.2f} | {mb_up:+.2f} "
                f"| {means['loading_competition_only/hits_down_at_20'][study]:+.2f} "
                f"| {means['continuous_langmuir/hits_down_at_20'][study]:+.2f} | {mb_dn:+.2f} |"
            )
    has_v124_ab = any(isinstance(c.get("paperPresetSensitivityV1_24_0"), dict) and "ablationByMode" in c["paperPresetSensitivityV1_24_0"] for c in cohorts)
    if has_v124_ab:
        lines.extend([
            "",
            f"## Held-Out Layer Ablation Ladder (`{DEFAULT_CANONICAL_PRESET_ID}` & Drop-One LOLO)",
            "",
            "| Cohort | `L2` Loading-Only (Up/Down Hits@20) | `L6` Uncal Raw (Up/Down Hits@20, Up >=1.5x Cands) | `L7` Canonical (Up/Down Hits@20, Up >=1.5x Cands) | `L7 - CDS` (Up/Down) | `L7 - S3` (Up/Down) | `L7 - S1` (Up/Down) | `L8` Ribosome Probe (Up/Down) | `L9` Lineage Stoich (Up/Down) |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        ])
        for c in cohorts:
            if c.get("cohortStatus") != "evaluated":
                continue
            ab_m = (c.get("paperPresetSensitivityV1_24_0") or {}).get("ablationByMode") or {}
            lc_m = (c.get("metrics") or {}).get("loading_competition_only") or {}
            l6_m = ab_m.get("L6_Plus_Nonconserved_Sponge_S1_Raw") or {}
            l7_m = (
                ab_m.get("continuous_langmuir_v1_25_6")
                or ab_m.get("continuous_langmuir_v1_25_3")
                or ab_m.get("continuous_langmuir_v1_25_2")
                or ab_m.get("continuous_langmuir_v1_25_1")
                or ab_m.get("continuous_langmuir_v1_25_0")
                or ab_m.get("continuous_langmuir_v1_24_1")
                or ab_m.get("continuous_langmuir_v1_24_0")
                or {}
            )
            no_cds = ab_m.get("L7_minus_CDS") or {}
            no_s3 = ab_m.get("L7_minus_S3") or {}
            no_s1 = ab_m.get("L7_minus_S1") or {}
            l8_m = ab_m.get("L8_Plus_Ribosome_Shielding_Probe") or {}
            l9_m = ab_m.get("L9_Plus_Lineage_Stoichiometry_Probe") or l7_m
            lines.append(
                f"| `{c['cohortId']}` ({c['studyAccession']}) "
                f"| {float(lc_m.get('hits_up_at_20') or 0):.2f} / {float(lc_m.get('hits_down_at_20') or 0):.2f} "
                f"| {float(l6_m.get('hits_up_at_20') or 0):.2f} / {float(l6_m.get('hits_down_at_20') or 0):.2f} (cands={int(l6_m.get('cand_count_up_1_5x') or 0)}) "
                f"| {float(l7_m.get('hits_up_at_20') or 0):.2f} / {float(l7_m.get('hits_down_at_20') or 0):.2f} (cands={int(l7_m.get('cand_count_up_1_5x') or 0)}) "
                f"| {float(no_cds.get('hits_up_at_20') or 0):.2f} / {float(no_cds.get('hits_down_at_20') or 0):.2f} "
                f"| {float(no_s3.get('hits_up_at_20') or 0):.2f} / {float(no_s3.get('hits_down_at_20') or 0):.2f} "
                f"| {float(no_s1.get('hits_up_at_20') or 0):.2f} / {float(no_s1.get('hits_down_at_20') or 0):.2f} "
                f"| {float(l8_m.get('hits_up_at_20') or 0):.2f} / {float(l8_m.get('hits_down_at_20') or 0):.2f} "
                f"| {float(l9_m.get('hits_up_at_20') or 0):.2f} / {float(l9_m.get('hits_down_at_20') or 0):.2f} |"
            )
        if str((doc.get("reproducibility_manifest") or {}).get("modelVersion") or "") >= "1.25.0":
            lines.extend([
                "",
                "## Continuous Average Precision (`AP_down` / `AP_up`) & ROC-AUC Across All Evaluated Genes",
                "",
                f"| Cohort | Calibrated Linear TS (`AP_down` / `AP_up`) | {mb_col_label} (`AP_down` / `AP_up`) | Loading-Only `L2` (`AP_down` / `AP_up`) | Full Canonical `L7` (`AP_down` / `AP_up`) | `L9` Lineage Stoich (`AP_down` / `AP_up`) |",
                "|---|---:|---:|---:|---:|---:|",
            ])
            for c in cohorts:
                if c.get("cohortStatus") != "evaluated":
                    continue
                ms = c.get("metrics") or {}
                ab_m = (c.get("paperPresetSensitivityV1_24_0") or {}).get("ablationByMode") or {}
                lin_m = ms.get(R.LINEAR) or {}
                mb_m = ms.get(mb_metric_key) or {}
                lc_m = ms.get("loading_competition_only") or {}
                l7_m = ms.get("continuous_langmuir") or {}
                l9_m = ab_m.get("L9_Plus_Lineage_Stoichiometry_Probe") or l7_m
                lines.append(
                    f"| `{c['cohortId']}` ({c['studyAccession']}) "
                    f"| {float(lin_m.get('ap_down_all') or 0):.4f} / {float(lin_m.get('ap_up_all') or 0):.4f} "
                    f"| {float(mb_m.get('ap_down_all') or 0):.4f} / {float(mb_m.get('ap_up_all') or 0):.4f} "
                    f"| {float(lc_m.get('ap_down_all') or 0):.4f} / {float(lc_m.get('ap_up_all') or 0):.4f} "
                    f"| {float(l7_m.get('ap_down_all') or 0):.4f} / {float(l7_m.get('ap_up_all') or 0):.4f} "
                    f"| {float(l9_m.get('ap_down_all') or 0):.4f} / {float(l9_m.get('ap_up_all') or 0):.4f} |"
                )
    return "\n".join(lines) + "\n"


def execute(db, bench, geo, out, hek_input=None, compare_with=None, table_out=None):
    import numpy as np
    sources = [geo / "GSE52530_HeLa.expData.txt.gz", geo / "GSE52530_family.soft.gz",
               bench / "hg19_refFlat.txt.gz", bench / "GSE303781_miR_counts.csv.gz"]
    hashes = {p.name:B._sha256_file(p) for p in sources}
    ver_slug = B.MODEL_VERSION.replace(".", "_")
    cand_protocol = ROOT / f"data/validation/v{ver_slug}_external_protocol.json"
    if not cand_protocol.is_file():
        cand_protocol = ROOT / "data/validation/v1_24_0_external_protocol.json"
    protocol_path = cand_protocol if cand_protocol.is_file() else (ROOT / "data/validation/v1_22_6_external_protocol.json")
    protocol = json.loads(protocol_path.read_text())
    required = {study["studyAccession"]: study for study in protocol["studies"]}
    sources_used = discover_provenance_source_files(
        ROOT,
        extra_files=(
            "server/analysis.py",
            "scripts/run_benchmark_evaluation.py",
            "scripts/replay_external_hela.py",
            "scripts/run_official_mirbooking_cli.py",
            "scripts/benchmark_rank_contrast.py",
            "scripts/prepare_geo_hek293t.py",
            f"data/sidecars/{SIDECAR_FILENAME}",
        ),
    )
    code_hashes = {p: B._sha256_file(resolve_provenance_single_file(p, ROOT) or (ROOT / p)) for p in sources_used}
    units = {}
    with gzip.open(sources[1], "rt") as fh:
        for line in fh:
            if line.startswith("^SAMPLE = "):
                gsm = line.strip().split(" = ")[1]
            if line.startswith("!Sample_title = "):
                match = re.fullmatch(r"(Mock|miR-124|miR-155) transfection to HeLa, replicate ([12])", line.strip().split(" = ")[1])
                if match:
                    if match.groups() in units:
                        raise ValueError("Duplicate biological sample in GEO SOFT")
                    units[match.groups()] = gsm
    groups = ("Mock", "miR-124", "miR-155")
    if set(units) != {(g,r) for g in groups for r in ("1","2")}:
        raise ValueError("Incomplete six-library design")
    mapping = {}
    coding_model_length = {}
    with gzip.open(sources[2], "rt") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            accession = row[1].split(".")[0]
            mapping.setdefault(accession, set()).add(row[0].upper())
            length = sum(int(end) - int(start) for start, end in
                         zip(row[9].rstrip(",").split(","), row[10].rstrip(",").split(",")))
            coding_model_length[accession] = max(coding_model_length.get(accession, 0), length)
    # Use a reference-annotation choice that depends on neither control nor treated expression.
    # The source has overlapping quantification models, so summing the RPKMs would count reads twice.
    selected = {}
    with gzip.open(sources[0], "rt") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            symbols = mapping.get(row[0], set())
            if len(symbols) != 1:
                continue
            gene, = symbols
            values = [float(v) for pair in row[2:] for v in pair.split(",")]
            if len(values) != 6 or not all(np.isfinite(values)) or min(values) < 0:
                raise ValueError("Invalid published RPKM row")
            key = (-coding_model_length[row[0]], row[0])
            if gene not in selected or key < selected[gene][0]:
                selected[gene] = (key, values)
    genes = sorted(selected)
    abundance = np.array([selected[g][1] for g in genes])
    abundance *= 1e6 / abundance.sum(axis=0)
    db = db.resolve()
    dbhash = B.compute_reference_db_content_hash(db)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for j, name in enumerate(groups):
            with (tmp / f"{name}.tsv").open("w") as fh:
                wr = csv.writer(fh, delimiter="\t", lineterminator="\n")
                wr.writerow(["gene",units[name,"1"],units[name,"2"]])
                wr.writerows((g,*abundance[i,2*j:2*j+2]) for i,g in enumerate(genes))
        with gzip.open(sources[3], "rt") as fh, (tmp/"small.csv").open("w") as dest:
            wr = csv.writer(dest, lineterminator="\n")
            wr.writerow(["miRNA","counts"])
            wr.writerows((r["mir_name"],r["HeLa"]) for r in csv.DictReader(fh))
        cohorts = [dict(cohortId="HeLa_"+name, cellLine="HeLa", studyAccession="GSE52530",
                     perturbedMirna=guide, perturbationModality="mimic", perturbationTimeframe="acute",
                     baselineSmallRnaCsv="small.csv", mockControlTsv="Mock.tsv", treatedTsv=name+".tsv",
                     mockUnits=[units["Mock",i] for i in ("1","2")], treatedUnits=[units[name,i] for i in ("1","2")])
                   for name,guide in (("miR-124","hsa-miR-124-3p.1"),("miR-155","hsa-miR-155-5p"))]
        # Rebuild from the deposited tracks on every release replay. A supplied
        # preparation directory is an additional cross-check, never an upstream source.
        source_manifest = prepare.quantify(geo, geo / "gencode.v29.annotation.gtf.gz",
                                          geo / "hsa_mirbase23.1.gff3", tmp)
        hashes.update(source_manifest)
        for accession in ("GSE197483", "GSE196460"):
            soft = geo / f"{accession}_family.soft.gz"
            with gzip.open(soft, "rt") as source:
                sample_ids = {line.strip().split(" = ", 1)[1] for line in source if line.startswith("^SAMPLE = ")}
            expected = required["GSE197483"]
            ids = (expected["mockSampleIds"] + [sample for c in expected["requiredCohorts"] for sample in c["treatedSampleIds"]]
                   if accession == "GSE197483" else expected["smallRnaSampleIds"])
            if not set(ids) <= sample_ids:
                raise ValueError(f"Incomplete frozen sample coverage in {accession}")
            hashes[soft.name] = B._sha256_file(soft)
        derived = ["HEK293T_Mock.tsv", "HEK293T_small.csv"] + [
            f'{entry["cohortId"]}.tsv' for entry in required["GSE197483"]["requiredCohorts"]
        ]
        if hek_input is not None:
            for filename in derived:
                if B._sha256_file(tmp / filename) != B._sha256_file(hek_input / filename):
                    raise ValueError(f"Independent coverage preparation disagrees for {filename}")
        if hashes != protocol["sourceFilesSha256"]:
            raise ValueError("Raw external inputs differ from the frozen release protocol")
        for entry in required["GSE197483"]["requiredCohorts"]:
            cohorts.append(dict(cohortId=entry["cohortId"], cellLine="HEK293T", studyAccession="GSE197483",
                                perturbedMirna=entry["guide"], perturbationModality="mimic", perturbationTimeframe="acute",
                                baselineSmallRnaCsv="HEK293T_small.csv",
                                mockControlTsv="HEK293T_Mock.tsv",
                                treatedTsv=f'{entry["cohortId"]}.tsv',
                                mockUnits=expected["mockSampleIds"], treatedUnits=entry["treatedSampleIds"]))
        for cohort in cohorts:
            study = required[cohort["studyAccession"]]
            entry = next(c for c in study["requiredCohorts"] if c["cohortId"] == cohort["cohortId"])
            if (cohort["mockUnits"] != study["mockSampleIds"] or cohort["treatedUnits"] != entry["treatedSampleIds"]
                    or cohort["perturbedMirna"] != entry["guide"]):
                raise ValueError("Frozen protocol does not match input metadata")
            cohort["perturbationEffect"] = protocol["perturbationEffect"]
        manifest = tmp/"manifest.json"
        manifest.write_text(json.dumps({
            "cohorts": cohorts,
            "emitFrozenTwoByTwoEvidence": True,
            "_retainPairedObservations": True,
            "fullModelPreset": DEFAULT_CANONICAL_PRESET_ID,
            "isoformCooccurrenceAssumption": protocol["isoformCooccurrenceAssumption"],
        }, sort_keys=True))
        with contextlib.closing(sqlite3.connect(db.as_uri()+"?mode=ro",uri=True)) as conn:
            conn.row_factory = sqlite3.Row
            result = B.evaluate_external_mock_validation_manifest(manifest,conn,db,tmp,dbhash)
        for cohort in result["cohortResults"]:
            observed_point = cohort.pop("_pairedObservedLog2FC", {})
            exp_mb_dir = cohort.pop("exportedIdenticalMirbookingInputs", None)
            if cohort["cohortStatus"] == "evaluated":
                mb_dir_p: Path | None = None
                if isinstance(exp_mb_dir, dict) and exp_mb_dir.get("exportDir"):
                    mb_dir_p = Path(str(exp_mb_dir["exportDir"]))
                elif isinstance(exp_mb_dir, (str, Path)):
                    mb_dir_p = Path(exp_mb_dir)
                if mb_dir_p is not None and mb_dir_p.is_dir():
                    ev_genes_c = set(observed_point)
                    c_mb_res = run_official_c_mirbooking_if_available(mb_dir_p, ev_genes_c)
                    exported_table_hashes = {
                        fn_mb: B._sha256_file(mb_dir_p / fn_mb)
                        for fn_mb in (
                            "mirbooking_control_mirna.tsv",
                            "mirbooking_perturbed_mirna.tsv",
                            "mirbooking_targets.tsv",
                        )
                        if (mb_dir_p / fn_mb).is_file()
                    }
                    if bool(c_mb_res.get("officialExecuted")) and isinstance(c_mb_res.get("predictions"), dict):
                        if not observed_point or not observed_point.keys() <= c_mb_res["predictions"].keys():
                            raise ValueError("Official comparator must cover the same point-estimate cohort")
                        cohort["metrics"]["Official_Upstream_C_miRBooking"] = B.evaluate_perturbation_metrics_v14(
                            observed_point, c_mb_res["predictions"], set(), set(), math.log2(1.5)
                        )
                    cohort["officialCMirbookingExecution"] = {
                        **{k: v for k, v in c_mb_res.items() if k != "predictions"},
                        "officialExecuted": bool(c_mb_res.get("officialExecuted")),
                        "exportedInputTablesSha256": exported_table_hashes,
                    }
                else:
                    cohort["officialCMirbookingExecution"] = {
                        "officialExecuted": False,
                        "status": "identical_input_tables_not_exported",
                        "exportedInputTablesSha256": {},
                    }
            if cohort["cohortStatus"] == "evaluated":
                study = required[cohort["studyAccession"]]
                cohort["controlType"] = study["controlType"]
                cohort["expressionQuantification"] = (
                    "longest_annotated_RefSeq_RPKM_per_gene" if cohort["studyAccession"] == "GSE52530"
                    else "strand_specific_unique_exonic_coverage_relative_density"
                )
    result["evaluationProtocol"] = protocol
    result.pop("frozenPreregisteredProtocol", None)
    atrial_res = atrial_input_audit(geo, db_path=db)
    report = {"reproducibility_manifest":dict(modelVersion=B.MODEL_VERSION, codeProvenanceVersion=B.CODE_PROVENANCE_VERSION,
                 analysisStateSchemaVersion=B.ANALYSIS_STATE_SCHEMA_VERSION, externalEvidenceSchemaVersion=B.EXTERNAL_EVIDENCE_SCHEMA_VERSION,
                 referenceDbContentHash=dbhash, geoBenchmarkInputsSha256=hashes,
                 externalProtocolSha256=B._sha256_file(protocol_path),
                 calibrationCoefficientProvenance=dict(CALIBRATION_COEFFICIENT_PROVENANCE),
                 codeFilesSha256=code_hashes),
              "designScope":"Retrospective evaluation with frozen criteria; each study shares two control libraries across its two contrasts. HeLa uses a separate same-cell-line small RNA proxy and GSE52530 has upstream TargetScan exposure. HEK293T uses within-study total small RNA coverage as a proxy for mature-guide abundance. Both studies use a common assumed exposure, not measured AGO2 loading (measured post-perturbation exposure is evaluated separately in EXT-04).",
              "externalMockControlledValidation":result}
    if atrial_res.get("status") != "metadata_not_supplied":
        report["atrialFibroblastIntake"] = atrial_res
    if compare_with is not None:
        prior = json.loads(compare_with.read_text())
        first, second = primary_result_digest(prior), primary_result_digest(report)
        if first != second:
            raise ValueError("Independent raw-to-endpoint replays disagree")
        report["independentReplay"] = {"firstResultSha256": first, "secondResultSha256": second}
    out.write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    if table_out is not None:
        table_out.write_text(render_study_table(report))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("db","bench-dir","library-dir","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--hek-input-dir",type=Path)
    parser.add_argument("--compare-with", type=Path)
    parser.add_argument("--table-out", type=Path)
    args=parser.parse_args()
    execute(args.db,args.bench_dir,args.library_dir,args.out,args.hek_input_dir,args.compare_with,args.table_out)
