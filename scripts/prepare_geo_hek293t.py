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
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
import os
from pathlib import Path
from typing import Any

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


def index_tar_tracks(archive: Path, members) -> dict[tuple[str, str], Any]:
    """Index BigWig member offsets inside an uncompressed `.tar` without extracting `828 MB` to disk (`P2-6`)."""
    import sys as _sys
    _repo = Path(__file__).resolve().parents[1]
    if str(_repo) not in _sys.path:
        _sys.path.insert(0, str(_repo))
    from mirage_core.bigwig_pure import TarTrackSlice

    arch_resolved = Path(archive).resolve()
    tracks: dict[tuple[str, str], Any] = {}
    with tarfile.open(arch_resolved) as tar:
        for member in tar:
            name = Path(member.name).name
            match = re.match(r"(GSM\d+)_.+\.(pos|neg)\.bw$", name)
            if not match or match[1] not in members or not member.isfile():
                continue
            key = match[1], "+" if match[2] == "pos" else "-"
            if key in tracks:
                raise ValueError(f"Duplicate track for {key}")
            tracks[key] = TarTrackSlice(arch_resolved, int(member.offset_data), int(member.size), name)
    if len(tracks) != 2 * len(members):
        raise ValueError(f"Incomplete strand coverage in {archive.name}")
    return tracks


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
    import sys as _sys
    _repo = Path(__file__).resolve().parents[1]
    if str(_repo) not in _sys.path:
        _sys.path.insert(0, str(_repo))
    from mirage_core.bigwig_pure import open_bigwig_any_backend

    integral, bases = defaultdict(float), Counter()
    for strand in ("+", "-"):
        with open_bigwig_any_backend(tracks[sample, strand]) as bw:
            chromosomes = bw.chroms()
            for (chrom, direction), pieces in segments.items():
                if direction != strand or chrom not in chromosomes or not pieces:
                    continue
                iv_src = bw.iter_intervals(chrom) if hasattr(bw, "iter_intervals") else bw.intervals(chrom)
                track = iter(iv_src or ())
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


_COMMON_3P_ADAPTERS = (
    "TGGAATTCTCGGGTGCCAAGG",
    "TGGAATTCTCGG",
    "AGATCGGAAGAGCACACGTCT",
    "AGATCGGAAGAGC",
    "CTGTAGGCACCATCAAT",
)


def strip_small_rna_3p_adapter(read_dna: str, min_insert: int = 18) -> str:
    """Strip common Illumina TruSeq / NEBNext / NEXTflex 3' small-RNA adapters & poly-A tails (`P2-05`)."""
    seq = read_dna
    for adp in _COMMON_3P_ADAPTERS:
        # Exact full/8-mer adapter seed search starting at >= min_insert
        seed8 = adp[:8]
        pos = seq.find(seed8, min_insert)
        if pos >= min_insert:
            seq = seq[:pos]
            break
    # Trim trailing homopolymer poly-A tail (`>= 8` As) on long polyadenylated reads
    if len(seq) >= min_insert + 8 and seq.endswith("AAAAAAAA"):
        seq = seq.rstrip("A")
    return seq


def quantify_small_rna_fastq_5prime_exact(
    fastq_paths: list[Path],
    mirbase_mature_fa: Path,
    out_csv: Path,
) -> dict[str, Any]:
    """Quantify 5'-end exact mature miRNAs & `±1..2 nt` 5'-isomiRs directly from small-RNA FASTQ reads (`S-09`, `P2-05`).

    Upgrades over `v1.23.0`:
    1) Strips 3'-adapters before matching so raw SRA FASTQ reads (`36-50 nt`) match exact mature lengths cleanly.
    2) Uses **longest-prefix matching (`22 -> 18 nt`)** so paralogs differing at positions `19..22` (e.g. `hsa-let-7a-5p`
       vs `hsa-let-7c-5p` at nt 19) are resolved unambiguously instead of split 50:50 on an 18-nt prefix!
    3) Indexes `±1..2 nt` 5'-isomiR shifts separately (`out_csv.with_name(out_csv.stem + "_5p_isomirs.csv")`) so seed-shifted
       5'-isomiRs are tracked rather than discarded or misassigned.
    """
    seq_to_guides: dict[str, list[str]] = defaultdict(list)
    cur_name: str | None = None
    cur_chunks: list[str] = []
    with mirbase_mature_fa.open("r", encoding="utf-8") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_name and cur_chunks:
                    seq_dna = "".join(cur_chunks).upper().replace("U", "T")
                    seq_to_guides[seq_dna].append(cur_name)
                hdr = line[1:].split()[0]
                cur_name = hdr if hdr.startswith("hsa-") else None
                cur_chunks = []
            elif cur_name is not None:
                cur_chunks.append(line)
        if cur_name and cur_chunks:
            seq_dna = "".join(cur_chunks).upper().replace("U", "T")
            seq_to_guides[seq_dna].append(cur_name)

    for k_ex in list(seq_to_guides):
        seq_to_guides[k_ex] = sorted(set(seq_to_guides[k_ex]))

    # Longest-prefix dictionaries from 22 down to 18 nt to distinguish paralogs like `let-7a-5p` vs `let-7c-5p` (nt 19)!
    prefix_maps: dict[int, dict[str, list[str]]] = {plen: defaultdict(list) for plen in (22, 21, 20, 19, 18)}
    shifted_5p_index: dict[str, list[tuple[str, int]]] = defaultdict(list)
    for seq_dna, g_list in seq_to_guides.items():
        for plen in (22, 21, 20, 19, 18):
            if len(seq_dna) >= plen:
                prefix_maps[plen][seq_dna[:plen]].extend(g_list)
        # +1 / +2 downstream 5' cleavage (`seq_dna[1:19]`, `seq_dna[2:20]`)
        for sh_nt in (1, 2):
            if len(seq_dna) >= 18 + sh_nt:
                sub_s = seq_dna[sh_nt : sh_nt + 18]
                for g_nm in g_list:
                    shifted_5p_index[sub_s].append((g_nm, sh_nt))
    for plen, pmap in prefix_maps.items():
        for kp in list(pmap):
            pmap[kp] = sorted(set(pmap[kp]))
    for ks in list(shifted_5p_index):
        shifted_5p_index[ks] = sorted(set(shifted_5p_index[ks]))

    counts: Counter[str] = Counter()
    isomir_5p_counts: Counter[tuple[str, int]] = Counter()
    mapped_reads = 0
    isomir_5p_reads = 0
    total_reads = 0
    for fq_p in fastq_paths:
        opener = gzip.open if fq_p.name.endswith(".gz") else open
        with opener(fq_p, "rt", encoding="utf-8", errors="replace") as fh:
            for idx_line, line in enumerate(fh):
                if idx_line % 4 != 1:
                    continue
                total_reads += 1
                raw_seq = line.strip().upper().replace("U", "T")
                read_seq = strip_small_rna_3p_adapter(raw_seq)
                if len(read_seq) < 18:
                    continue
                exact_g = seq_to_guides.get(read_seq)
                if not exact_g:
                    for plen in (22, 21, 20, 19, 18):
                        if len(read_seq) >= plen:
                            cand_g = prefix_maps[plen].get(read_seq[:plen])
                            if cand_g:
                                exact_g = cand_g
                                break
                if exact_g:
                    mapped_reads += 1
                    w_split = 1.0 / len(exact_g)
                    for g_nm in exact_g:
                        counts[g_nm] += w_split
                    continue
                # Check ±1..2 nt 5'-isomiRs (`+1/+2` downstream cleavage or `-1/-2` upstream templated addition)
                sh_hits: list[tuple[str, int]] = list(shifted_5p_index.get(read_seq[:18], ()))
                if not sh_hits:
                    for up_sh in (1, 2):
                        if len(read_seq) >= 18 + up_sh:
                            up_g = prefix_maps[18].get(read_seq[up_sh : up_sh + 18])
                            if up_g:
                                sh_hits = [(g_nm, -up_sh) for g_nm in up_g]
                                break
                if sh_hits:
                    isomir_5p_reads += 1
                    w_iso = 1.0 / len(sh_hits)
                    for g_nm, sh_v in sh_hits:
                        isomir_5p_counts[(g_nm, sh_v)] += w_iso

    denom = max(1e-9, math.fsum(counts.values()))
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        wr = csv.writer(fh, lineterminator="\n")
        wr.writerow(["miRNA", "rpm5PrimeExact"])
        for g_nm in sorted(counts):
            wr.writerow([g_nm, round(1e6 * counts[g_nm] / denom, 6)])
    if isomir_5p_counts:
        iso_csv = out_csv.with_name(out_csv.stem + "_5p_isomirs.csv")
        iso_denom = max(1e-9, denom + math.fsum(isomir_5p_counts.values()))
        with iso_csv.open("w", encoding="utf-8", newline="") as fh_iso:
            wr_i = csv.writer(fh_iso, lineterminator="\n")
            wr_i.writerow(["miRNA", "shift5PrimeNt", "rpm5PrimeShifted"])
            for (g_nm, sh_v), cnt_v in sorted(isomir_5p_counts.items()):
                wr_i.writerow([g_nm, sh_v, round(1e6 * cnt_v / iso_denom, 6)])
    return {
        "quantificationMode": "5prime_longest_prefix_adapter_trimmed_fastq_isomir",
        "totalReads": total_reads,
        "mappedReads": mapped_reads,
        "shifted5PrimeIsomirReads": isomir_5p_reads,
        "mirbaseMatureSha256": file_sha(mirbase_mature_fa),
        "fastqSha256": {fq_p.name: file_sha(fq_p) for fq_p in fastq_paths},
    }


def _signal_worker(task: tuple[dict[tuple[str, str], Path], dict[Any, Any], str, bool]) -> dict[str, float]:
    tracks_map, segments_map, sample_id, sum_loci = task
    return signal(tracks_map, segments_map, sample_id, sum_mature_loci=sum_loci)


def quantify(
    geo,
    gtf,
    gff,
    folder,
    *,
    small_rna_fastq_dir: Path | None = None,
    mirbase_mature_fa: Path | None = None,
    workers: int | None = None,
    use_cache: bool = True,
):
    import sys as _sys
    _repo = Path(__file__).resolve().parents[1]
    if str(_repo) not in _sys.path:
        _sys.path.insert(0, str(_repo))
    from mirage_core.io_sqlite import get_secure_user_cache_dir

    mrna_tar = geo / "GSE197483_RAW.tar"
    mirna_tar = geo / "GSE196460_RAW.tar"
    fq_candidates = sorted(small_rna_fastq_dir.glob("*.fastq*")) if (small_rna_fastq_dir and small_rna_fastq_dir.is_dir()) else []
    use_fq_mode = bool(fq_candidates and mirbase_mature_fa and mirbase_mature_fa.is_file())

    input_shas = {path.name: file_sha(path) for path in (mrna_tar, mirna_tar, gtf, gff)}
    cache_dirs_to_probe: list[Path] = []
    for schema_ver in ("geo_hek293t_quant_v1_25_3", "geo_hek293t_quant_v1_25_2", "geo_hek293t_quant_v1_25_1"):
        ck_obj: dict[str, Any] = {
            "cacheSchema": schema_ver,
            "inputs": input_shas,
            "fastqMode": use_fq_mode,
        }
        if use_fq_mode and mirbase_mature_fa is not None:
            ck_obj["mirbaseMatureSha256"] = file_sha(mirbase_mature_fa)
            ck_obj["fastqSha256"] = {p.name: file_sha(p) for p in fq_candidates}
        cdig = hashlib.sha256(json.dumps(ck_obj, sort_keys=True).encode("utf-8")).hexdigest()[:28]
        cache_dirs_to_probe.append(get_secure_user_cache_dir() / "geo_hek293t_quant" / cdig)
    cache_dir = cache_dirs_to_probe[0]
    expected_files = ("HEK293T_Mock.tsv", "HEK293T_miR-1.tsv", "HEK293T_miR-124.tsv", "HEK293T_small.csv")

    folder.mkdir(parents=True, exist_ok=True)
    if use_cache:
        for probe_dir in cache_dirs_to_probe:
            if (probe_dir / "provenance.json").is_file() and all((probe_dir / fn).is_file() for fn in expected_files):
                try:
                    cached_prov = json.loads((probe_dir / "provenance.json").read_text(encoding="utf-8"))
                    if all(cached_prov.get(k) == v for k, v in input_shas.items()):
                        for fn in expected_files:
                            shutil.copy2(probe_dir / fn, folder / fn)
                        if (probe_dir / "HEK293T_small_5p_isomirs.csv").is_file():
                            shutil.copy2(probe_dir / "HEK293T_small_5p_isomirs.csv", folder / "HEK293T_small_5p_isomirs.csv")
                        return cached_prov
                except Exception:
                    pass

    genes, guides = annotations(gtf, gff)
    fq_meta = None
    eff_workers = min(4, max(1, int(workers if workers is not None else (os.cpu_count() or 4))))
    if mp.current_process().daemon:
        eff_workers = 1
    m_tracks = index_tar_tracks(mrna_tar, MRNA)
    s_tracks = None if use_fq_mode else index_tar_tracks(mirna_tar, MIRNA)
    if eff_workers > 1:
        all_tasks: list[tuple[dict[tuple[str, str], Any], dict[Any, Any], str, bool]] = [
            (m_tracks, genes, sample, False) for sample in MRNA
        ]
        if s_tracks is not None:
            all_tasks.extend((s_tracks, guides, sample, True) for sample in MIRNA)
        ctx = mp.get_context("spawn")
        with ProcessPoolExecutor(max_workers=min(eff_workers, len(all_tasks)), mp_context=ctx) as pool:
            results = list(pool.map(_signal_worker, all_tasks))
        expression = results[: len(MRNA)]
        small = results[len(MRNA) :] if s_tracks is not None else None
    else:
        expression = [signal(m_tracks, genes, sample) for sample in MRNA]
        small = [signal(s_tracks, guides, sample, sum_mature_loci=True) for sample in MIRNA] if s_tracks is not None else None

    if use_fq_mode and mirbase_mature_fa is not None:
        fq_meta = quantify_small_rna_fastq_5prime_exact(fq_candidates, mirbase_mature_fa, folder / "HEK293T_small.csv")
    for name, start in (("HEK293T_Mock", 0), ("HEK293T_miR-1", 2), ("HEK293T_miR-124", 4)):
        with (folder / f"{name}.tsv").open("w") as fh:
            writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
            writer.writerow(["gene", *MRNA[start:start+2]])
            writer.writerows((g, expression[start].get(g, 0.0), expression[start+1].get(g, 0.0))
                             for g in sorted(set(expression[start]) | set(expression[start+1])))
    if small is not None:
        with (folder / "HEK293T_small.csv").open("w") as fh:
            writer = csv.writer(fh, lineterminator="\n")
            writer.writerow(["miRNA", "meanMockCoveragePpm"])
            writer.writerows((g, (small[0].get(g, 0.0) + small[1].get(g, 0.0)) / 2)
                             for g in sorted(set(small[0]) | set(small[1])))
    prov_out: dict[str, Any] = dict(input_shas)
    if fq_meta is not None:
        prov_out["smallRnaFastqProvenance"] = fq_meta
    if use_cache:
        try:
            cache_dir.mkdir(parents=True, exist_ok=True)
            for fn in expected_files:
                if (folder / fn).is_file():
                    shutil.copy2(folder / fn, cache_dir / fn)
            if (folder / "HEK293T_small_5p_isomirs.csv").is_file():
                shutil.copy2(folder / "HEK293T_small_5p_isomirs.csv", cache_dir / "HEK293T_small_5p_isomirs.csv")
            (cache_dir / "provenance.json").write_text(json.dumps(prov_out, indent=2) + "\n", encoding="utf-8")
        except Exception:
            pass
    return prov_out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("library-dir", "gencode-gtf", "mirbase-gff", "out-dir"):
        parser.add_argument("--" + arg, type=Path, required=True)
    parser.add_argument("--small-rna-fastq-dir", type=Path)
    parser.add_argument("--mirbase-mature-fasta", type=Path)
    parser.add_argument("--workers", type=int, default=None, help="Parallel spawn workers for BigWig quantification")
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    provenance = quantify(
        args.library_dir,
        args.gencode_gtf,
        args.mirbase_gff,
        args.out_dir,
        small_rna_fastq_dir=args.small_rna_fastq_dir,
        mirbase_mature_fa=args.mirbase_mature_fasta,
        workers=args.workers,
    )
    (args.out_dir / "coverage_source_sha256.json").write_text(json.dumps(provenance, indent=2) + "\n")
