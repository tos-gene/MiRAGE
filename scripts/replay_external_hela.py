"""Replay the frozen external comparison on GSE52530 and GSE197483."""
import argparse
import csv
import gzip
import json
import re
import sqlite3
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts import run_benchmark_evaluation as B
from scripts import benchmark_rank_contrast as R
from scripts import prepare_geo_hek293t as prepare


def atrial_input_audit(geo):
    """Verify published matrix columns and donor pairing without imputing a cardiac small-RNA profile."""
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
    return {"studyAccession":"GSE294333", "status":"not_scored", "sourceMetadataSha256":B._sha256_file(meta_path),
            "reason":"No verified baseline mature-miRNA profile for the atrial fibroblast background was supplied.",
            "arms":arms}


def primary_result_digest(doc):
    report = doc["externalMockControlledValidation"]
    fields = ("cohortId", "studyAccession", "controlType", "perturbedMirna", "mockSampleIds",
              "treatedSampleIds", "mockMatrixSha256", "treatedMatrixSha256", "baselineSmallRnaSha256",
              "evaluatedGeneSetSha256", "evaluatedGenes", "competitionBackgroundGeneCount",
              "effectSizeSummaryWith95Ci", "sampleEvidence", "frozenRankComparison", "metrics")
    payload = [{key: cohort[key] for key in fields} for cohort in report["cohortResults"]]
    return R.digest([doc["reproducibility_manifest"], report["manifestSha256"], payload])


def execute(db, bench, geo, out, hek_input=None, compare_with=None):
    import numpy as np
    sources = [geo / "GSE52530_HeLa.expData.txt.gz", geo / "GSE52530_family.soft.gz",
               bench / "hg19_refFlat.txt.gz", bench / "GSE303781_miR_counts.csv.gz"]
    hashes = {p.name:B._sha256_file(p) for p in sources}
    protocol_path = ROOT / "data/validation/v1_22_5_external_protocol.json"
    protocol = json.loads(protocol_path.read_text())
    required = {study["studyAccession"]: study for study in protocol["studies"]}
    sources_used = ("server/analysis.py", "scripts/run_benchmark_evaluation.py", "scripts/replay_external_hela.py",
                    "scripts/benchmark_rank_contrast.py", "scripts/prepare_geo_hek293t.py")
    code_hashes = {p: B._sha256_file(ROOT / p) for p in sources_used}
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
            "isoformCooccurrenceAssumption": protocol["isoformCooccurrenceAssumption"],
        }, sort_keys=True))
        with sqlite3.connect(db.as_uri()+"?mode=ro",uri=True) as conn:
            conn.row_factory = sqlite3.Row
            result = B.evaluate_external_mock_validation_manifest(manifest,conn,db,tmp,dbhash)
        for cohort in result["cohortResults"]:
            cohort.pop("exportedIdenticalMirbookingInputs",None)
            if cohort["cohortStatus"] == "evaluated":
                study = required[cohort["studyAccession"]]
                cohort["controlType"] = study["controlType"]
                cohort["expressionQuantification"] = (
                    "longest_annotated_RefSeq_RPKM_per_gene" if cohort["studyAccession"] == "GSE52530"
                    else "strand_specific_unique_exonic_coverage_relative_density"
                )
    result["evaluationProtocol"] = protocol
    result.pop("frozenPreregisteredProtocol", None)
    report = {"reproducibility_manifest":dict(modelVersion=B.MODEL_VERSION, codeProvenanceVersion=B.CODE_PROVENANCE_VERSION,
                 analysisStateSchemaVersion=B.ANALYSIS_STATE_SCHEMA_VERSION, externalEvidenceSchemaVersion=B.EXTERNAL_EVIDENCE_SCHEMA_VERSION,
                 referenceDbContentHash=dbhash, geoBenchmarkInputsSha256=hashes,
                 externalProtocolSha256=B._sha256_file(protocol_path),
                 codeFilesSha256=code_hashes),
              "designScope":"Retrospective evaluation with frozen criteria; each study shares two control libraries across its two contrasts. HeLa uses a separate same-cell-line small RNA proxy and GSE52530 has upstream TargetScan exposure. HEK293T uses within-study total small RNA coverage as a proxy for mature-guide abundance. Both studies use a common assumed exposure, not measured AGO2 loading.",
              "atrialFibroblastIntake":atrial_input_audit(geo),
              "externalMockControlledValidation":result}
    if compare_with is not None:
        prior = json.loads(compare_with.read_text())
        first, second = primary_result_digest(prior), primary_result_digest(report)
        if first != second:
            raise ValueError("Independent raw-to-endpoint replays disagree")
        report["independentReplay"] = {"firstResultSha256": first, "secondResultSha256": second}
    out.write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("db","bench-dir","library-dir","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--hek-input-dir",type=Path)
    parser.add_argument("--compare-with", type=Path)
    args=parser.parse_args()
    execute(args.db,args.bench_dir,args.library_dir,args.out,args.hek_input_dir,args.compare_with)
