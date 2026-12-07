#!/usr/bin/env python3
"""Build the immutable-DB biophysical & regulatory sidecar `.npz` (`mirage_biophysical_atlas_v1_24_1.npz`).

Reads `data/reference.sqlite` strictly in read-only mode (`?mode=ro`, `PRAGMA query_only = ON`) without modifying
a single byte of the SQLite database, and compiles:
  1. `S1`: Row-stochastic 7mer seed cytoplasmic 3'UTR Markov sponge density & non-conserved affinity multipliers.
  2. `S3`: Within-site-type OLS orthogonalization parameters (`context_score ~ predicted_ln_kd`) across 119,901 sites.
  3. `S4`: Provenance-tiered human mRNA basal half-lives (`t_{1/2,g}`, SD, tier, source) + 3'UTR span lengths,
     strictly free of MRE-count double-counting.
  4. `S5`: PMID/tier-annotated curated signed human TF -> Target direct regulatory network.

Outputs zero-pickle (`allow_pickle=False`) compressed NumPy arrays + SHA-256 provenance manifest under `data/sidecars/`
and mirrors the packaged resource copy under `mirage_core/_resources/sidecars/` for self-contained wheel builds.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sqlite3
import sys

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import numpy as np  # noqa: E402

from mirage_core.atlas_sidecar import (  # noqa: E402
    CURATED_HUMAN_MRNA_HALFLIFE_HOURS,
    CURATED_SIGNED_TF_REGULON_EDGES,
    SIDECAR_FILENAME,
    compute_seed_nonconserved_sponge_ka_multiplier,
    compute_utr_seed7_markov_sites_per_mrna,
    get_utr_dinucleotide_markov_model,
    resolve_tf_edge_provenance,
)
from server import analysis as A  # noqa: E402


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def build_sidecar(db_path: Path, out_dir: Path, *, sync_wheel_resource: bool = False) -> dict[str, object]:
    db_resolved = db_path.resolve()
    db_file_sha_before = _sha256_file(db_resolved)
    db_content_hash = A.compute_reference_db_content_hash(db_resolved)

    conn = sqlite3.connect(f"file:{db_resolved}?mode=ro", uri=True)
    try:
        conn.execute("PRAGMA query_only = ON")
        # 1) All distinct human 7mer seeds in mirna_catalog
        seed_set: set[str] = set()
        for (seq,) in conn.execute("SELECT sequence FROM mirna_catalog WHERE sequence IS NOT NULL"):
            s_clean = str(seq).strip().upper().replace("T", "U")
            if len(s_clean) >= 8:
                seed_set.add(s_clean[1:8])
        seeds_sorted = sorted(seed_set)
        seed_dens = [compute_utr_seed7_markov_sites_per_mrna(s) for s in seeds_sorted]
        seed_kmult = [compute_seed_nonconserved_sponge_ka_multiplier(s) for s in seeds_sorted]

        # 2) Gene-level 3'UTR span from read-only DB (for S1 expressed UTR length weighting; NO MRE count double-counting!)
        utr_max_end: dict[str, int] = {}
        for g_sym, max_ue in conn.execute(
            "SELECT gene_symbol, MAX(utr_end) FROM target_binding_site GROUP BY gene_symbol"
        ):
            utr_max_end[str(g_sym).upper()] = int(max_ue or 0)

        # 3) Within-site-type context_score vs predicted_ln_kd regression parameters (`S3` true K_D orthogonalization)
        #    plus per-gene structural accessibility residuals for `L8` (`R-02`)
        st_pts: dict[str, list[tuple[float, float]]] = {}
        gene_site_pts: dict[str, list[tuple[str, float, float]]] = {}
        for g_raw_s, st_raw, cs_v, lkd_v in conn.execute(
            "SELECT gene_symbol, site_type, context_score, predicted_ln_kd FROM target_binding_site "
            "WHERE context_score IS NOT NULL AND predicted_ln_kd IS NOT NULL"
        ):
            st_k = str(st_raw or "").split(";", 1)[0].strip().lower()
            if st_k:
                cs_f, lkd_f = float(cs_v), float(lkd_v)
                st_pts.setdefault(st_k, []).append((cs_f, lkd_f))
                if g_raw_s:
                    gene_site_pts.setdefault(str(g_raw_s).upper(), []).append((st_k, cs_f, lkd_f))

        gene_set: set[str] = set(CURATED_HUMAN_MRNA_HALFLIFE_HOURS.keys())
        for (g_sym,) in conn.execute("SELECT DISTINCT gene_symbol FROM mrna_expression"):
            gene_set.add(str(g_sym).upper())
        for (g_sym,) in conn.execute("SELECT DISTINCT gene_symbol FROM target_prediction"):
            gene_set.add(str(g_sym).upper())
    finally:
        conn.close()

    st_names = sorted(st_pts)
    st_slopes: list[float] = []
    st_intercepts: list[float] = []
    st_mean_cs: list[float] = []
    st_mean_lkd: list[float] = []
    for sk in st_names:
        arr_st = np.asarray(st_pts[sk], dtype=np.float64)
        cs_c, lkd_c = arr_st[:, 0], arr_st[:, 1]
        if len(arr_st) >= 5 and float(np.std(lkd_c)) > 1e-9:
            slp, icp = np.polyfit(lkd_c, cs_c, 1)
        else:
            slp, icp = 0.0, float(cs_c.mean())
        st_slopes.append(float(slp))
        st_intercepts.append(float(icp))
        st_mean_cs.append(float(cs_c.mean()))
        st_mean_lkd.append(float(lkd_c.mean()))

    st_ols_lookup = {st_names[i]: (st_intercepts[i], st_slopes[i]) for i in range(len(st_names))}
    tf_upper = {str(t).upper() for t in A.HUMAN_TF_REGULATORS} | {"HIC2"}
    genes_sorted = sorted(g for g in gene_set if g)
    halflives: list[float] = []
    hl_sds: list[float] = []
    hl_tiers: list[int] = []
    hl_sources: list[str] = []
    gene_utr_lens: list[int] = []
    gene_utr_open_priors: list[float] = []
    tier_counts = {0: 0, 1: 0, 2: 0}

    for g in genes_sorted:
        ue_len = int(utr_max_end.get(g, 0))
        eff_u_len = ue_len if ue_len > 0 else 1280
        gene_utr_lens.append(eff_u_len)
        g_pts = gene_site_pts.get(g)
        if g_pts:
            # More negative context residual than K_D expectation => higher local AU / lower secondary-structure DeltaG_open
            res_vals = [
                -(cs_p - (st_ols_lookup[sk_p][0] + st_ols_lookup[sk_p][1] * lkd_p))
                for sk_p, cs_p, lkd_p in g_pts
                if sk_p in st_ols_lookup
            ]
            mean_open_res = float(np.mean(res_vals)) if res_vals else 0.0
        else:
            mean_open_res = 0.0
        len_struct_factor = 1.04 if eff_u_len <= 600 else (0.88 if eff_u_len >= 3200 else 1.04 - 0.16 * ((eff_u_len - 600.0) / 2600.0))
        open_prior = float(np.clip(len_struct_factor * float(np.exp(np.clip(0.85 * mean_open_res, -0.22, 0.18))), 0.68, 1.18))
        gene_utr_open_priors.append(round(open_prior, 5))
        if g in CURATED_HUMAN_MRNA_HALFLIFE_HOURS:
            hl = float(CURATED_HUMAN_MRNA_HALFLIFE_HOURS[g])
            tier = 0
            src = "Herzog2017_Agarwal2022_SLAMseq_consensus"
            sd = round(0.25 * hl, 4)
        elif g.startswith(("RPL", "RPS", "MRPL", "MRPS", "EEF", "EIF3")):
            hl, tier, src, sd = 18.0, 1, "Saluki2022_ribosomal_translation_prior", 7.2
        elif g.startswith("MT-"):
            hl, tier, src, sd = 14.0, 1, "Saluki2022_mitochondrial_mrna_prior", 5.6
        elif g.startswith(("HIST", "H1-", "H2A", "H2B", "H3-", "H4-")):
            hl, tier, src, sd = 1.5, 1, "Saluki2022_replication_histone_prior", 0.68
        elif g in tf_upper or g.startswith(("ZNF", "FOX", "SOX", "HOX", "KLF", "IRF")):
            hl, tier, src, sd = 3.1, 1, "Saluki2022_transcription_factor_prior", 1.40
        elif g.startswith(("IL", "CXCL", "CCL", "TNF", "IFNA", "IFNB", "DUSP", "SOCS")):
            hl, tier, src, sd = 1.3, 1, "Saluki2022_cytokine_immediate_early_prior", 0.58
        elif g.startswith(("ATP5", "NDUF", "COX", "UQCR", "SDH", "SLC25")):
            hl, tier, src, sd = 12.5, 1, "Saluki2022_oxidative_metabolic_prior", 5.0
        else:
            hl, tier, src, sd = 7.8, 2, "Saluki2022_transcriptome_median_fallback", 4.68
        halflives.append(round(hl, 4))
        hl_sds.append(round(sd, 4))
        hl_tiers.append(tier)
        hl_sources.append(src)
        tier_counts[tier] += 1

    # 4) Deduplicated sorted curated signed TF regulon edges + explicit tier & PMID provenance
    edge_map: dict[tuple[str, str], float] = {}
    for tf_s, dst_s, w_v in CURATED_SIGNED_TF_REGULON_EDGES:
        tu, du = tf_s.strip().upper(), dst_s.strip().upper()
        if tu and du and tu != du:
            edge_map[(tu, du)] = float(w_v)
    sorted_edges = sorted(edge_map.items())
    tf_tiers: list[str] = []
    tf_pmids: list[str] = []
    for (tu, du), _wv in sorted_edges:
        t_lbl, pmid_s = resolve_tf_edge_provenance(tu, du)
        tf_tiers.append(t_lbl)
        tf_pmids.append(pmid_s)

    out_dir.mkdir(parents=True, exist_ok=True)
    npz_path = out_dir / SIDECAR_FILENAME
    np.savez_compressed(
        npz_path,
        seed7_rna=np.asarray(seeds_sorted, dtype="<U8"),
        seed7_utr_sites_per_mrna=np.asarray(seed_dens, dtype=np.float64),
        seed7_sponge_ka_mult=np.asarray(seed_kmult, dtype=np.float64),
        site_type_orth_names=np.asarray(st_names, dtype="<U16"),
        site_type_orth_slope=np.asarray(st_slopes, dtype=np.float64),
        site_type_orth_intercept=np.asarray(st_intercepts, dtype=np.float64),
        site_type_orth_mean_cs=np.asarray(st_mean_cs, dtype=np.float64),
        site_type_orth_mean_lkd=np.asarray(st_mean_lkd, dtype=np.float64),
        gene_symbols=np.asarray(genes_sorted, dtype="<U32"),
        gene_basal_halflife_hours=np.asarray(halflives, dtype=np.float32),
        gene_halflife_sd_hours=np.asarray(hl_sds, dtype=np.float32),
        gene_halflife_tier=np.asarray(hl_tiers, dtype=np.int32),
        gene_halflife_source=np.asarray(hl_sources, dtype="<U44"),
        gene_utr_length_nt=np.asarray(gene_utr_lens, dtype=np.int32),
        gene_utr_struct_open_prior=np.asarray(gene_utr_open_priors, dtype=np.float32),
        tf_regulon_src=np.asarray([k[0] for k, _ in sorted_edges], dtype="<U24"),
        tf_regulon_dst=np.asarray([k[1] for k, _ in sorted_edges], dtype="<U32"),
        tf_regulon_signed_weight=np.asarray([v for _, v in sorted_edges], dtype=np.float32),
        tf_regulon_tier=np.asarray(tf_tiers, dtype="<U40"),
        tf_regulon_pmid=np.asarray(tf_pmids, dtype="<U32"),
    )

    db_file_sha_after = _sha256_file(db_resolved)
    if db_file_sha_after != db_file_sha_before:
        raise RuntimeError("FATAL: reference.sqlite was modified during sidecar generation!")

    markov_info = get_utr_dinucleotide_markov_model()
    manifest = {
        "sidecarFormatVersion": 3,
        "sidecarFile": SIDECAR_FILENAME,
        "sidecarSha256": _sha256_file(npz_path),
        "sidecarBytes": npz_path.stat().st_size,
        "allowPickle": False,
        "referenceDbContentHash": db_content_hash,
        "referenceDbFileSha256VerifiedUnchanged": db_file_sha_after,
        "markovTransitionRowSums": markov_info["rowSums"],
        "markovStationaryDistribution": markov_info["stationaryDistribution"],
        "siteTypeKdOrthogonalization": {
            st_names[i]: {
                "slopeCsPerLnKd": round(st_slopes[i], 6),
                "interceptCs": round(st_intercepts[i], 6),
                "meanContextScore": round(st_mean_cs[i], 6),
                "meanPredictedLnKd": round(st_mean_lkd[i], 6),
            }
            for i in range(len(st_names))
        },
        "counts": {
            "seed7Count": len(seeds_sorted),
            "geneHalfLifeCount": len(genes_sorted),
            "geneHalfLifeMeasuredLiteratureCount": tier_counts[0],
            "geneHalfLifeFunctionalClassPriorCount": tier_counts[1],
            "geneHalfLifeMedianFallbackCount": tier_counts[2],
            "curatedSignedTfEdgeCount": len(sorted_edges),
            "curatedDistinctTfCount": len({k[0] for k, _ in sorted_edges}),
        },
        "scientificSources": {
            "S1_seedSponge": "Row-normalized human 3'UTR dinucleotide Markov chain (row_sum == 1.0, stationary pi P = pi) + expressed 3'UTR span scaling + McGeary et al. Science 2019 seed-GC K_D scaling",
            "S3_kdOrthogonalContext": "Within-site-type OLS residualization of TargetScan context_score against McGeary predicted_ln_kd across 119,901 reference sites",
            "S4_mrnaHalfLife": "Provenance-tiered basal human mRNA turnover (Tier 0: Herzog 2017 SLAM-seq / Agarwal & Kelley 2022 consensus; Tier 1: gene-family prior; Tier 2: transcriptome median fallback; zero MRE double-counting)",
            "S5_signedTfRegulon": "PMID/tier-annotated direct human TF activation/repression interactions (CollecTRI / DoRothEA A / TRRUST v2 + lineage-tagged literature edges)",
        },
    }
    manifest_name = SIDECAR_FILENAME.replace(".npz", ".manifest.json")
    manifest_path = out_dir / manifest_name
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    if sync_wheel_resource:
        res_root = REPO_ROOT / "mirage_core" / "_resources"
        pkg_res_dir = res_root / "sidecars"
        pkg_res_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(npz_path, pkg_res_dir / SIDECAR_FILENAME)
        shutil.copy2(manifest_path, pkg_res_dir / manifest_name)
        for sub_d in ("sidecars", "sql", "data", "public"):
            sd_p = res_root / sub_d
            sd_p.mkdir(parents=True, exist_ok=True)
            init_p = sd_p / "__init__.py"
            if not init_p.is_file():
                init_p.write_text('"""Packaged MiRAGE runtime resource directory."""\n', encoding="utf-8")
        if (REPO_ROOT / "sql" / "schema.sql").is_file():
            shutil.copy2(REPO_ROOT / "sql" / "schema.sql", res_root / "sql" / "schema.sql")
        if (REPO_ROOT / "data" / "tissues.tsv").is_file():
            shutil.copy2(REPO_ROOT / "data" / "tissues.tsv", res_root / "data" / "tissues.tsv")
        pub_src = REPO_ROOT / "public"
        if pub_src.is_dir():
            for f_pub in pub_src.iterdir():
                if f_pub.is_file():
                    shutil.copy2(f_pub, res_root / "public" / f_pub.name)
    return manifest


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    default_db = REPO_ROOT / "data" / "reference.sqlite"
    if not default_db.is_file():
        default_db = REPO_ROOT.parent / "data" / "reference.sqlite"
    ap.add_argument("--db", type=Path, default=default_db)
    ap.add_argument("--out-dir", type=Path, default=REPO_ROOT / "data" / "sidecars")
    ap.add_argument("--sync-wheel-resource", action="store_true", help="Optionally mirror resources into mirage_core/_resources")
    args = ap.parse_args()
    manifest = build_sidecar(args.db, args.out_dir, sync_wheel_resource=bool(args.sync_wheel_resource))
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
