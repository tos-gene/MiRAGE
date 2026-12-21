#!/usr/bin/env python3
"""Upstream C `major-lab/mirbooking` (Weill et al., NAR 2015) CLI execution wrapper (`D-04`).

Upstream `https://github.com/major-lab/mirbooking` is a C/Meson/GLib CLI binary (`mirbooking`),
not an R package. This runner executes the compiled C `mirbooking` binary on identical control
and perturbed miRNA/target input tables when the binary and required target/miRNA FASTA files
are available, and emits a strict machine-readable JSON manifest with `officialExecuted: bool`
so unexecuted runs are NEVER mislabeled as official `miRBooking` scores.
"""
from __future__ import annotations

import argparse
import csv
import math
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for blk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(blk)
    return h.hexdigest()


def _quantity_rows(path: Path, fasta: Path, kind: str) -> dict[str, float]:
    """Require one finite pM amount per indexed FASTA accession."""
    with fasta.open(encoding="utf-8") as fa:
        ids = [line[1:].strip().split()[0] for line in fa if line.startswith(">")]
    index = set(ids)
    if len(ids) != len(index):
        raise ValueError(f"Duplicate {kind} FASTA identifier")
    result: dict[str, float] = {}
    with path.open(encoding="utf-8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key = row[f"{kind}_accession"]
            amount = float(row[f"{kind}_quantity"])
            if key not in index or key in result or not math.isfinite(amount) or amount < 0:
                raise ValueError(f"Invalid, repeated or unmapped {kind} accession: {key}")
            result[key] = amount
    if not result:
        raise ValueError(f"No {kind} concentrations")
    return result


def run_upstream_c_mirbooking(
    *,
    control_mirna_tsv: Path,
    perturbed_mirna_tsv: Path,
    targets_tsv: Path,
    out_json: Path,
    mirbooking_bin: str | None = None,
    target_fasta: Path | None = None,
    mirna_fasta: Path | None = None,
) -> dict:
    bin_req = mirbooking_bin or os.environ.get("MIRBOOKING_BIN") or "mirbooking"
    exe = shutil.which(bin_req)
    out_dir = out_json.parent
    out_dir.mkdir(parents=True, exist_ok=True)
    if not exe:
        meta = {
            "officialExecuted": False,
            "upstreamRepository": "https://github.com/major-lab/mirbooking",
            "upstreamImplementationLanguage": "C_Meson_GLib_CLI",
            "status": "upstream_c_mirbooking_cli_not_installed",
            "hostBinaryAvailable": False,
            "reason": f"Upstream C CLI binary '{bin_req}' not found on PATH; falling back to explicitly labeled Internal Mass-Action Baseline (Weill 2015 eq.; upstream C CLI unexecuted).",
        }
        out_json.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
        return meta

    eff_target_fa = target_fasta or (Path(os.environ["MIRBOOKING_TARGET_FASTA"]) if os.environ.get("MIRBOOKING_TARGET_FASTA") else (control_mirna_tsv.parent / "targets_3utr.fa"))
    eff_mirna_fa = mirna_fasta or (Path(os.environ["MIRBOOKING_MIRNA_FASTA"]) if os.environ.get("MIRBOOKING_MIRNA_FASTA") else (control_mirna_tsv.parent / "mirbase_mature.fa"))
    if not (eff_target_fa.is_file() and eff_mirna_fa.is_file()):
        meta = {
            "officialExecuted": False,
            "upstreamRepository": "https://github.com/major-lab/mirbooking",
            "upstreamImplementationLanguage": "C_Meson_GLib_CLI",
            "status": "upstream_c_mirbooking_sequence_fasta_not_supplied",
            "hostBinaryAvailable": True,
            "reason": "Upstream C mirbooking CLI requires 3'UTR target FASTA (--targets-fa) and mature miRNA FASTA (--mirnas-fa).",
        }
        out_json.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
        return meta

    ver_proc = subprocess.run([exe, "--version"], capture_output=True, text=True, check=False)
    cli_version = (ver_proc.stdout or ver_proc.stderr or "unknown").strip().splitlines()[0] if (ver_proc.stdout or ver_proc.stderr) else "unknown"

    ctrl_out = out_dir / "official_c_mb.control.tsv"
    pert_out = out_dir / "official_c_mb.perturbed.tsv"
    # v2.3+ can resolve the installed seed score table automatically.
    seed_table = os.environ.get("MIRBOOKING_SEED_SCORES")
    targets = _quantity_rows(targets_tsv, eff_target_fa, "target")
    for mir_in, dst_out in ((control_mirna_tsv, ctrl_out), (perturbed_mirna_tsv, pert_out)):
        guides = _quantity_rows(mir_in, eff_mirna_fa, "mirna")
        if targets.keys() & guides.keys():
            raise ValueError("Overlapping target and guide accessions")
        combined = dst_out.with_suffix(".quantities.tsv")
        with combined.open("w", encoding="utf-8") as stream:
            for key, value in (targets | guides).items():
                stream.write(f"{key}\t{value:.17g}\n")
        cmd = [exe, "--targets", str(eff_target_fa), "--mirnas", str(eff_mirna_fa),
               "--input", str(combined), "--output-format", "tsv", "--output", str(dst_out)]
        if seed_table:
            cmd.extend(["--seed-scores", seed_table])
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode != 0 or not dst_out.is_file() or not dst_out.stat().st_size:
            meta = {
                "officialExecuted": False,
                "upstreamRepository": "https://github.com/major-lab/mirbooking",
                "upstreamImplementationLanguage": "C_Meson_GLib_CLI",
                "status": "upstream_c_mirbooking_cli_execution_failed",
                "hostBinaryAvailable": True,
                "reason": (proc.stderr or proc.stdout or f"mirbooking exited with {proc.returncode}").strip()[:300],
            }
            out_json.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
            return meta

    meta = {
        "officialExecuted": True,
        "upstreamRepository": "https://github.com/major-lab/mirbooking",
        "upstreamImplementationLanguage": "C_Meson_GLib_CLI",
        "status": "executed_official_c_mirbooking_cli",
        "mirbookingCliVersion": cli_version,
        "targetFastaSha256": _sha256_file(eff_target_fa),
        "mirnaFastaSha256": _sha256_file(eff_mirna_fa),
        "seedScoresSha256": _sha256_file(Path(seed_table)) if seed_table else None,
        "controlOutputTsvSha256": _sha256_file(ctrl_out),
        "perturbedOutputTsvSha256": _sha256_file(pert_out),
    }
    out_json.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return meta


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--control-mirna", type=Path, required=True)
    ap.add_argument("--perturbed-mirna", type=Path, required=True)
    ap.add_argument("--targets", type=Path, required=True)
    ap.add_argument("--out-json", type=Path, required=True)
    ap.add_argument("--mirbooking-bin", type=str, default=None)
    ap.add_argument("--target-fasta", type=Path, default=None)
    ap.add_argument("--mirna-fasta", type=Path, default=None)
    ns = ap.parse_args()
    run_upstream_c_mirbooking(
        control_mirna_tsv=ns.control_mirna,
        perturbed_mirna_tsv=ns.perturbed_mirna,
        targets_tsv=ns.targets,
        out_json=ns.out_json,
        mirbooking_bin=ns.mirbooking_bin,
        target_fasta=ns.target_fasta,
        mirna_fasta=ns.mirna_fasta,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
