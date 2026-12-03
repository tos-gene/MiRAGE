"""Quantify GSE197483 and GSE196460 strand coverage as relative expression proxies."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import shutil
import tarfile
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

MRNA = ("GSM5918350", "GSM5918351", "GSM5918352", "GSM5918353", "GSM5918354", "GSM5918355")
MIRNA = ("GSM5884617", "GSM5884618")


def file_sha(path):
    with path.open("rb") as handle:
        digest = hashlib.sha256()
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
        return digest.hexdigest()


def exclusive_intervals(features):
    """Union same-owner intervals and discard bases shared by different owners."""
    result = {}
    for key, intervals in features.items():
        events = sorted(event for start, end, owner in set(intervals)
                        for event in ((start, 1, owner), (end, -1, owner)))
        active = Counter()
        previous = events[0][0]
        selected = []
        for pos, direction, owner in events:
            if previous < pos and len(active) == 1:
                name = next(iter(active))
                if selected and selected[-1][1:] == (previous, name):
                    selected[-1] = (selected[-1][0], pos, name)
                else:
                    selected.append((previous, pos, name))
            active[owner] += direction
            if not active[owner]:
                del active[owner]
            previous = pos
        result[key] = selected
    return result


def annotations(gtf, gff):
    genes, mirnas = defaultdict(list), defaultdict(list)
    with gzip.open(gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            chrom, _, kind, start, end, _, strand, _, desc = line.rstrip().split("\t")
            if kind == "exon" and re.fullmatch(r"chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)", chrom):
                m = re.search(r'gene_name "([^"]+)"', desc)
                if m:
                    genes[chrom, strand].append((int(start) - 1, int(end), m[1].upper()))
    with gff.open() as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            chrom, _, kind, start, end, _, strand, _, desc = line.rstrip().split("\t")
            if kind == "miRNA":
                m = re.search(r"(?:^|;)Name=([^;]+)", desc)
                if m and m[1].startswith("hsa-"):
                    mirnas[chrom, strand].append((int(start) - 1, int(end), f"{m[1]}|{chrom}:{start}:{end}:{strand}"))
    return exclusive_intervals(genes), exclusive_intervals(mirnas)


def extract_tracks(archive, members, workspace):
    tracks = {}
    with tarfile.open(archive) as tar:
        for member in tar:
            name = Path(member.name).name
            match = re.match(r"(GSM\d+)_.+\.(pos|neg)\.bw$", name)
            if not match or match[1] not in members or not member.isfile():
                continue
            key = match[1], "+" if match[2] == "pos" else "-"
            if key in tracks:
                raise ValueError(f"Duplicate track for {key}")
            tracks[key] = workspace / name
            with tar.extractfile(member) as source, tracks[key].open("wb") as dest:
                shutil.copyfileobj(source, dest)
    if len(tracks) != 2 * len(members):
        raise ValueError(f"Incomplete strand coverage in {archive.name}")
    return tracks


def signal(tracks, segments, sample, *, sum_mature_loci=False):
    import pyBigWig

    integral, bases = defaultdict(float), Counter()
    for strand in ("+", "-"):
        with pyBigWig.open(str(tracks[sample, strand])) as bw:
            chromosomes = bw.chroms()
            for (chrom, direction), pieces in segments.items():
                if direction != strand or chrom not in chromosomes or not pieces:
                    continue
                track = iter(bw.intervals(chrom) or ())
                hit = next(track, None)
                for start, stop, owner in pieces:
                    bases[owner] += stop - start
                    while hit is not None and hit[1] <= start:
                        hit = next(track, None)
                    while hit is not None and hit[0] < stop:
                        overlap = min(stop, hit[1]) - max(start, hit[0])
                        integral[owner] += max(0, overlap) * abs(hit[2])
                        if hit[1] > stop:
                            break
                        hit = next(track, None)
    density = {owner: integral[owner] / length for owner, length in bases.items() if length > 0}
    if sum_mature_loci:
        by_mature = defaultdict(float)
        for owner, value in density.items():
            by_mature[owner.split("|", 1)[0]] += value
        density = by_mature
    norm = math.fsum(density.values())
    if norm <= 0:
        raise ValueError(f"No annotated signal for {sample}")
    return {owner: 1e6 * value / norm for owner, value in density.items()}


def quantify(geo, gtf, gff, folder):
    genes, guides = annotations(gtf, gff)
    mrna_tar = geo / "GSE197483_RAW.tar"
    mirna_tar = geo / "GSE196460_RAW.tar"
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        m_tracks = extract_tracks(mrna_tar, MRNA, root)
        s_tracks = extract_tracks(mirna_tar, MIRNA, root)
        expression = [signal(m_tracks, genes, sample) for sample in MRNA]
        small = [signal(s_tracks, guides, sample, sum_mature_loci=True) for sample in MIRNA]
    for name, start in (("HEK293T_Mock", 0), ("HEK293T_miR-1", 2), ("HEK293T_miR-124", 4)):
        with (folder / f"{name}.tsv").open("w") as fh:
            writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
            writer.writerow(["gene", *MRNA[start:start+2]])
            writer.writerows((g, expression[start].get(g, 0.0), expression[start+1].get(g, 0.0))
                             for g in sorted(set(expression[start]) | set(expression[start+1])))
    with (folder / "HEK293T_small.csv").open("w") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(["miRNA", "meanMockCoveragePpm"])
        writer.writerows((g, (small[0].get(g, 0.0) + small[1].get(g, 0.0)) / 2)
                         for g in sorted(set(small[0]) | set(small[1])))
    return {path.name: file_sha(path) for path in (mrna_tar, mirna_tar, gtf, gff)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("library-dir", "gencode-gtf", "mirbase-gff", "out-dir"):
        parser.add_argument("--" + arg, type=Path, required=True)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    provenance = quantify(args.library_dir, args.gencode_gtf, args.mirbase_gff, args.out_dir)
    (args.out_dir / "coverage_source_sha256.json").write_text(json.dumps(provenance, indent=2) + "\n")
