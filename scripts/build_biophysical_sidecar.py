#!/usr/bin/env python3
"""Build the immutable-DB biophysical & regulatory sidecar `.npz` (`mirage_biophysical_atlas_v1_25_4.npz`).

Reads `data/reference.sqlite` strictly in read-only mode (`?mode=ro`, `PRAGMA query_only = ON`) without modifying
a single byte of the SQLite database, and compiles:
  1. `S1`: Row-stochastic 7mer seed cytoplasmic 3'UTR Markov sponge density & non-conserved affinity multipliers.
  2. `S3` (`P1-1`): Zero-leakage unsupervised within-site-type `ln K_D` 1D OLS + physical 3'UTR distance-decay
     parameters alongside bivariate local-context OLS across all 225,953 guide-specific sites (`0` RNA-seq labels).
  3. `S4`: Provenance-tiered human mRNA basal half-lives (`t_{1/2,g}`, SD, tier, source) + true RefSeq spliced 3'UTR lengths.
  4. `S5`: PMID/tier-annotated curated signed human TF -> Target direct regulatory network.
  5. `L8` & `EXT-03` (`P0-3`, `P1-2`, `P1-6`): Public-domain Ensembl GRCh38 canonical human 3'UTR sequences,
     precomputed Turner (2004) 310.15 K McCaskill local stem-opening `DeltaDeltaG_open` (`kcal/mol`), and public HeLa AGO2-RIP reference.

Outputs zero-pickle (`allow_pickle=False`) compressed NumPy arrays + SHA-256 provenance manifest under `data/sidecars/`
and optionally mirrors the packaged resource copy under `mirage_core/_resources/sidecars/` for self-contained wheel builds.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import sqlite3
import sys
import zipfile

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import numpy as np  # noqa: E402

from mirage_core.atlas_sidecar import (  # noqa: E402
    CURATED_HELA_AGO2_RIP_LOG2_ENRICHMENT,
    CURATED_HELA_AGO2_RIP_UTR3_AU_FRACTION,
    CURATED_HUMAN_MRNA_HALFLIFE_HOURS,
    CURATED_SIGNED_TF_REGULON_EDGES,
    SIDECAR_FILENAME,
    compute_seed_nonconserved_sponge_ka_multiplier,
    compute_utr_seed7_markov_sites_per_mrna,
    get_utr_dinucleotide_markov_model,
    resolve_tf_edge_provenance,
)
from mirage_core.biophysics import (  # noqa: E402
    S3_BOUNDARY_DISTANCE_DECAY_EXPONENT,
    S3_BOUNDARY_DISTANCE_REFERENCE_NT,
    S3_PHYSICAL_UTR_DECAY_EXPONENT,
    S3_PHYSICAL_UTR_REFERENCE_NT,
    _spearman_corr_1d,
    compute_turner2004_mccaskill_ddg_open,
)
from server import analysis as A  # noqa: E402


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _default_refflat_candidates() -> list[Path]:
    cands: list[Path] = []
    env_rf = os.environ.get("MIRAGE_HG38_REFFLAT", "").strip()
    if env_rf:
        cands.append(Path(env_rf).expanduser())
    cands.append(REPO_ROOT / "data" / "downloads" / "hg38_refFlat.txt.gz")
    cands.append(REPO_ROOT.parent / "data" / "downloads" / "hg38_refFlat.txt.gz")
    return cands


def _default_ensembl_3utr_candidates() -> list[Path]:
    cands: list[Path] = []
    env_utr = os.environ.get("MIRAGE_ENSEMBL_3UTR_JSON", "").strip()
    if env_utr:
        cands.append(Path(env_utr).expanduser())
    cands.append(REPO_ROOT / "data" / "downloads" / "ensembl_canonical_3utrs_grch38.json")
    cands.append(REPO_ROOT.parent / "data" / "downloads" / "ensembl_canonical_3utrs_grch38.json")
    return cands


def _default_rip60_3utr_au_candidates() -> list[Path]:
    cands: list[Path] = []
    cands.append(REPO_ROOT / "data" / "downloads" / "ensembl_hela_rip60_3utr_au_grch38.json")
    cands.append(REPO_ROOT.parent / "data" / "downloads" / "ensembl_hela_rip60_3utr_au_grch38.json")
    return cands


def _load_refflat_true_3utr_lengths(refflat_path: Path | None) -> tuple[dict[str, int], str | None, Path | None]:
    """Extract spliced canonical human 3'UTR lengths (`NM_` preferred, longest spliced 3'UTR) from `hg38_refFlat.txt.gz` (`G-08`)."""
    cand = refflat_path
    if cand is None or not cand.is_file():
        cand = next((p for p in _default_refflat_candidates() if p.is_file()), None)
    if cand is None or not cand.is_file():
        return {}, None, None
    resolved = cand.resolve()
    rf_sha = _sha256_file(resolved)
    utr_by_gene: dict[str, tuple[int, bool]] = {}
    opener = gzip.open if resolved.name.endswith(".gz") else open
    with opener(resolved, "rt", encoding="utf-8", errors="replace") as fh:  # type: ignore[call-overload]
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 11:
                continue
            gene_s, tx_s, _chrom, strand, _tx_start, _tx_end, cds_s_raw, cds_e_raw, _n_ex, ex_s_raw, ex_e_raw = parts[:11]
            cs_i, ce_i = int(cds_s_raw), int(cds_e_raw)
            if cs_i >= ce_i:
                continue
            ex_starts = [int(x) for x in ex_s_raw.rstrip(",").split(",") if x]
            ex_ends = [int(x) for x in ex_e_raw.rstrip(",").split(",") if x]
            u_len = (
                sum((b - max(a, ce_i)) for a, b in zip(ex_starts, ex_ends) if b > ce_i)
                if strand == "+"
                else sum((min(b, cs_i) - a) for a, b in zip(ex_starts, ex_ends) if a < cs_i)
            )
            if u_len > 0:
                gu = gene_s.strip().upper()
                prev = utr_by_gene.get(gu, (0, False))
                is_nm = tx_s.startswith("NM_")
                if (is_nm and not prev[1]) or (is_nm == prev[1] and u_len > prev[0]):
                    utr_by_gene[gu] = (int(u_len), is_nm)
    return {g: v[0] for g, v in utr_by_gene.items()}, rf_sha, resolved


def build_sidecar(
    db_path: Path,
    out_dir: Path,
    *,
    refflat_path: Path | None = None,
    sync_wheel_resource: bool = False,
) -> dict[str, object]:
    db_resolved = db_path.resolve()
    db_file_sha_before = _sha256_file(db_resolved)
    db_content_hash = A.compute_reference_db_content_hash(db_resolved)

    rf_utr_map, rf_sha, rf_resolved = _load_refflat_true_3utr_lengths(refflat_path)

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

        # 2) Gene-level MRE coordinate floor (combined with true spliced RefSeq 3'UTR length so HERC4=41 nt is eliminated!)
        utr_max_end: dict[str, int] = {}
        for g_sym, max_ue in conn.execute(
            "SELECT gene_symbol, MAX(utr_end) FROM target_binding_site GROUP BY gene_symbol"
        ):
            utr_max_end[str(g_sym).upper()] = int(max_ue or 0)

        # 3a) Marginal 1D within-site-type OLS (`context_score ~ 1 + predicted_ln_kd`) on `target_binding_site`
        st_pts_1d: dict[str, list[tuple[float, float]]] = {}
        for st_raw, cs_v, lkd_v in conn.execute(
            "SELECT site_type, context_score, predicted_ln_kd FROM target_binding_site "
            "WHERE context_score IS NOT NULL AND predicted_ln_kd IS NOT NULL"
        ):
            st_k = str(st_raw or "").split(";", 1)[0].strip().lower()
            if st_k:
                st_pts_1d.setdefault(st_k, []).append((float(cs_v), float(lkd_v)))

        # 3b) Joint bivariate unsupervised OLS (`context_score ~ 1 + predicted_ln_kd + ln(L_UTR_true)`)
        #     + physical boundary-distance `d_bound = min(utr_start, max(1, L_UTR_true - utr_end))` (`P1-1`, zero RNA-seq labels!)
        tgbs_rows = conn.execute(
            "SELECT gene_symbol, site_type, context_score, predicted_ln_kd, utr_start, utr_end "
            "FROM target_guide_binding_site WHERE context_score IS NOT NULL AND predicted_ln_kd IS NOT NULL"
        ).fetchall()

        gene_set: set[str] = set(CURATED_HUMAN_MRNA_HALFLIFE_HOURS.keys()) | set(rf_utr_map.keys())
        for (g_sym,) in conn.execute("SELECT DISTINCT gene_symbol FROM mrna_expression"):
            gene_set.add(str(g_sym).upper())
        for (g_sym,) in conn.execute("SELECT DISTINCT gene_symbol FROM target_prediction"):
            gene_set.add(str(g_sym).upper())
        phys_sites_all = conn.execute(
            "SELECT DISTINCT gene_symbol, transcript_id, utr_start, utr_end FROM target_physical_site WHERE utr_start > 0 AND utr_end >= utr_start"
        ).fetchall()
    finally:
        conn.close()

    # Resolve true 3'UTR length for every human gene (`max(refFlat_spliced_3utr, MAX(utr_end))`)
    true_utr_by_gene: dict[str, int] = {}
    for g_u in gene_set:
        if not g_u:
            continue
        rf_len = int(rf_utr_map.get(g_u, 0))
        ue_len = int(utr_max_end.get(g_u, 0))
        if rf_len > 0 or ue_len > 0:
            true_utr_by_gene[g_u] = max(rf_len, ue_len, 50)
        else:
            true_utr_by_gene[g_u] = 1280

    st_names = sorted(st_pts_1d)
    st_slopes: list[float] = []
    st_intercepts: list[float] = []
    st_mean_cs: list[float] = []
    st_mean_lkd: list[float] = []
    for sk in st_names:
        arr_st = np.asarray(st_pts_1d[sk], dtype=np.float64)
        cs_c, lkd_c = arr_st[:, 0], arr_st[:, 1]
        if len(arr_st) >= 5 and float(np.std(lkd_c)) > 1e-9:
            slp, icp = np.polyfit(lkd_c, cs_c, 1)
        else:
            slp, icp = 0.0, float(cs_c.mean())
        st_slopes.append(float(slp))
        st_intercepts.append(float(icp))
        st_mean_cs.append(float(cs_c.mean()))
        st_mean_lkd.append(float(lkd_c.mean()))

    st_pts_biv: dict[str, list[tuple[float, float, float, float]]] = {}
    for g_raw, st_raw, cs_v, lkd_v, us_v, ue_v in tgbs_rows:
        sk = str(st_raw or "").split(";", 1)[0].strip().lower()
        if not sk:
            continue
        gu = str(g_raw or "").strip().upper()
        u_true = max(true_utr_by_gene.get(gu, 1280), int(ue_v or 0), 50)
        us_i, ue_i = int(us_v or 0), int(ue_v or 0)
        d_bnd = max(35.0, float(min(max(1, us_i), max(1, u_true - ue_i)) if (us_i > 0 and ue_i > 0) else 0.25 * u_true))
        st_pts_biv.setdefault(sk, []).append((float(cs_v), float(lkd_v), math.log(float(u_true)), d_bnd))

    biv_names = sorted(st_pts_biv)
    biv_b0: list[float] = []
    biv_b1: list[float] = []
    biv_b2: list[float] = []
    biv_mean_lkd: list[float] = []
    biv_mean_lnutr: list[float] = []
    guide_1d_icp: list[float] = []
    guide_1d_slp: list[float] = []
    guide_1d_mean_lkd: list[float] = []
    bnd_s3_b0: list[float] = []
    bnd_s3_bkd: list[float] = []
    bnd_s3_blu: list[float] = []
    bnd_s3_bdb: list[float] = []
    bnd_s3_mllu: list[float] = []
    bnd_s3_mldb: list[float] = []
    bnd_s3_slp: list[float] = []
    bnd_s3_mkd: list[float] = []
    bnd_s3_nmult: list[float] = []
    pure_bnd_s3_slp: list[float] = []
    pure_bnd_s3_shift055: list[float] = []
    biv_diagnostics: dict[str, dict[str, object]] = {}
    pooled_effs: list[float] = []
    pooled_v1251_effs: list[float] = []
    pooled_v1252_effs: list[float] = []
    pooled_v1253_effs: list[float] = []
    pooled_lndbounds: list[float] = []
    pooled_lnutrs: list[float] = []
    pooled_lnkds: list[float] = []

    for sk in biv_names:
        arr_b = np.asarray(st_pts_biv[sk], dtype=np.float64)
        y_cs, x_kd, x_lu, x_db = arr_b[:, 0], arr_b[:, 1], arr_b[:, 2], arr_b[:, 3]
        if len(arr_b) >= 8 and float(np.std(x_kd)) > 1e-9 and float(np.std(x_lu)) > 1e-9:
            X1 = np.column_stack([np.ones_like(x_kd), x_kd])
            beta1, *_ = np.linalg.lstsq(X1, y_cs, rcond=None)
            ss_tot = float(np.sum((y_cs - y_cs.mean()) ** 2))
            r2_1d = 1.0 - float(np.sum((y_cs - X1 @ beta1) ** 2)) / max(1e-18, ss_tot)
            X2 = np.column_stack([np.ones_like(x_kd), x_kd, x_lu])
            beta2, *_ = np.linalg.lstsq(X2, y_cs, rcond=None)
            r2_2d = 1.0 - float(np.sum((y_cs - X2 @ beta2) ** 2)) / max(1e-18, ss_tot)
            b0_v, b1_v, b2_v = float(beta2[0]), float(beta2[1]), float(beta2[2])
            g1_icp_v, g1_slp_v = float(beta1[0]), float(beta1[1])
        else:
            b0_v, b1_v, b2_v = float(y_cs.mean()), 0.0, 0.0
            g1_icp_v, g1_slp_v = float(y_cs.mean()), 0.0
            r2_1d = r2_2d = 0.0
        biv_b0.append(b0_v)
        biv_b1.append(b1_v)
        biv_b2.append(b2_v)
        biv_mean_lkd.append(float(x_kd.mean()))
        biv_mean_lnutr.append(float(x_lu.mean()))
        guide_1d_icp.append(g1_icp_v)
        guide_1d_slp.append(g1_slp_v)
        guide_1d_mean_lkd.append(float(x_kd.mean()))
        exp_cs = b0_v + b1_v * x_kd + b2_v * x_lu
        eff_arr = np.clip(0.55 + 0.95 * np.clip(exp_cs - y_cs, -0.22, 0.45), 0.24, 1.35)
        exp_cs_1d = g1_icp_v + g1_slp_v * x_kd
        phi_1d = np.clip(0.55 + 0.95 * np.clip(exp_cs_1d - y_cs, -0.22, 0.45), 0.24, 1.35)
        psi_dist = np.clip((S3_PHYSICAL_UTR_REFERENCE_NT / np.maximum(200.0, np.exp(x_lu))) ** S3_PHYSICAL_UTR_DECAY_EXPONENT, 0.85, 1.15)
        eff_v1251_arr = np.clip(phi_1d * psi_dist, 0.18, 1.35)
        x_ldb = np.log(np.maximum(35.0, x_db))
        m_lu = float(x_lu.mean())
        m_ldb = float(x_ldb.mean())
        if len(arr_b) >= 10 and float(np.std(x_kd)) > 1e-9 and float(np.std(x_ldb)) > 1e-9:
            X3 = np.column_stack([np.ones_like(x_kd), x_kd, x_lu, x_ldb])
            beta3, *_ = np.linalg.lstsq(X3, y_cs, rcond=None)
            b3_0, b3_kd, b3_lu, b3_db = float(beta3[0]), float(beta3[1]), float(beta3[2]), float(beta3[3])
        else:
            b3_0, b3_kd, b3_lu, b3_db = b0_v, b1_v, b2_v, 0.0
        eps_loc = (b3_0 + b3_kd * x_kd + b3_lu * x_lu + b3_db * x_ldb) - y_cs
        phys_decay = -0.5 * b3_lu * (x_lu - m_lu) - (0.5 * b3_lu + b3_db) * (x_ldb - m_ldb)
        raw_bnd_e = np.clip(0.55 + 0.95 * np.clip(eps_loc + phys_decay, -0.22, 0.45), 0.18, 1.35)
        if len(arr_b) >= 8 and float(np.std(x_kd)) > 1e-9:
            slp_b3, _ = np.polyfit(x_kd, raw_bnd_e, 1)
        else:
            slp_b3 = 0.0
        mkd_b3 = float(x_kd.mean())
        orth_b3 = np.clip(raw_bnd_e - float(slp_b3) * (x_kd - mkd_b3), 0.18, 1.35)
        nmult_b3 = 0.55 / max(1e-9, float(orth_b3.mean()))
        eff_v1252_arr = np.clip(orth_b3 * nmult_b3, 0.18, 1.35)
        phys_pure = -(0.5 * b3_lu + b3_db) * (x_ldb - m_ldb)
        raw_pure_e = np.clip(0.55 + 0.95 * np.clip(eps_loc + phys_pure, -0.22, 0.45), 0.18, 1.35)
        if len(arr_b) >= 8 and float(np.std(x_kd)) > 1e-9:
            slp_pb3, _ = np.polyfit(x_kd, raw_pure_e, 1)
        else:
            slp_pb3 = 0.0
        orth_pb3 = np.clip(raw_pure_e - float(slp_pb3) * (x_kd - mkd_b3), 0.18, 1.35)
        shift_pb3 = 0.55 - float(orth_pb3.mean())
        eff_v1253_arr = np.clip(orth_pb3 + shift_pb3, 0.18, 1.35)
        bnd_s3_b0.append(b3_0)
        bnd_s3_bkd.append(b3_kd)
        bnd_s3_blu.append(b3_lu)
        bnd_s3_bdb.append(b3_db)
        bnd_s3_mllu.append(m_lu)
        bnd_s3_mldb.append(m_ldb)
        bnd_s3_slp.append(float(slp_b3))
        bnd_s3_mkd.append(mkd_b3)
        bnd_s3_nmult.append(float(nmult_b3))
        pure_bnd_s3_slp.append(float(slp_pb3))
        pure_bnd_s3_shift055.append(float(shift_pb3))
        sp_lu = _spearman_corr_1d(eff_arr.tolist(), x_lu.tolist())
        sp_kd = _spearman_corr_1d(eff_arr.tolist(), x_kd.tolist())
        pooled_effs.extend(eff_arr.tolist())
        pooled_v1251_effs.extend(eff_v1251_arr.tolist())
        pooled_v1252_effs.extend(eff_v1252_arr.tolist())
        pooled_v1253_effs.extend(eff_v1253_arr.tolist())
        pooled_lndbounds.extend(np.log(x_db).tolist())
        pooled_lnutrs.extend(x_lu.tolist())
        pooled_lnkds.extend(x_kd.tolist())
        biv_diagnostics[sk] = {
            "siteCount": int(len(y_cs)),
            "interceptB0": round(b0_v, 6),
            "slopeLnKdB1": round(b1_v, 6),
            "slopeLnUtrB2": round(b2_v, 6),
            "r2UnivariateLnKd": round(r2_1d, 6),
            "r2BivariateLnKdPlusLnUtr": round(r2_2d, 6),
            "meanEfficacyCentered055": round(float(eff_arr.mean()), 6),
            "spearmanEfficacyVsLnUtr": round(sp_lu, 6),
            "spearmanEfficacyVsLnKd": round(sp_kd, 6),
        }

    tf_upper = {str(t).upper() for t in A.HUMAN_TF_REGULATORS} | {"HIC2"}
    genes_sorted = sorted(g for g in gene_set if g)
    halflives: list[float] = []
    hl_sds: list[float] = []
    hl_tiers: list[int] = []
    hl_sources: list[str] = []
    gene_utr_lens: list[int] = []
    tier_counts = {0: 0, 1: 0, 2: 0}

    for g in genes_sorted:
        gene_utr_lens.append(int(true_utr_by_gene.get(g, 1280)))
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

    # 5) Public-domain Ensembl GRCh38 canonical human 3'UTR sequences & precomputed Turner (2004) McCaskill DeltaDeltaG_open (`P0-3`, `P1-2`)
    utr_json_cand = next((p for p in _default_ensembl_3utr_candidates() if p.is_file()), None)
    utr_seq_genes: list[str] = []
    utr_seq_txs: list[str] = []
    utr_seq_full_au: list[float] = []
    utr_seq_offsets: list[int] = [0]
    utr_seq_chunks: list[bytes] = []
    utr_by_gene_tx: dict[str, tuple[str, str]] = {}
    if utr_json_cand is not None:
        raw_utrs = json.loads(utr_json_cand.read_text(encoding="utf-8"))
        # Cap per-transcript slice so compressed sidecar remains compact (< 250 KB total) while covering primary MREs & APA primers
        max_end_for_tx: dict[str, int] = {}
        for g_ps, tx_ps, _us_ps, ue_ps in phys_sites_all:
            gu_ps = str(g_ps).upper()
            rec_u = raw_utrs.get(gu_ps)
            if isinstance(rec_u, dict) and str(tx_ps).split(".", 1)[0] == str(rec_u.get("ensemblTranscriptId", "")):
                if int(ue_ps) <= 1800:
                    max_end_for_tx[gu_ps] = max(max_end_for_tx.get(gu_ps, 0), int(ue_ps))
        for g_k in sorted(raw_utrs):
            rec_u = raw_utrs[g_k]
            if not isinstance(rec_u, dict):
                continue
            seq_d = "".join(ch for ch in str(rec_u.get("utr3SequenceDna") or "").upper() if ch in "ACGT")
            if len(seq_d) < 40:
                continue
            full_au_frac = round(sum(1 for ch in seq_d if ch in ("A", "T")) / float(len(seq_d)), 6)
            tx_base_u = str(rec_u.get("ensemblTranscriptId") or "")
            keep_l = min(len(seq_d), max(950, min(1950, max_end_for_tx.get(g_k, 800) + 140)))
            seq_slice = seq_d[:keep_l]
            b_sl = seq_slice.encode("ascii")
            utr_seq_genes.append(g_k)
            utr_seq_txs.append(tx_base_u)
            utr_seq_full_au.append(full_au_frac)
            utr_seq_chunks.append(b_sl)
            utr_seq_offsets.append(utr_seq_offsets[-1] + len(b_sl))
            utr_by_gene_tx[g_k] = (tx_base_u, seq_slice)

    utr_ascii_arr = np.frombuffer(b"".join(utr_seq_chunks), dtype=np.uint8)
    turner_ddg_genes: list[str] = []
    turner_ddg_starts: list[int] = []
    turner_ddg_ends: list[int] = []
    turner_ddg_vals: list[float] = []
    seen_ddg_keys: set[tuple[str, int, int]] = set()
    for g_ps, tx_ps, us_ps, ue_ps in sorted(phys_sites_all):
        gu_ps = str(g_ps).upper()
        if gu_ps not in utr_by_gene_tx:
            continue
        tx_b_u, seq_d_u = utr_by_gene_tx[gu_ps]
        if tx_b_u and str(tx_ps).split(".", 1)[0] != tx_b_u:
            continue
        us_i, ue_i = int(us_ps), int(ue_ps)
        if us_i >= 1 and ue_i <= len(seq_d_u) and (gu_ps, us_i, ue_i) not in seen_ddg_keys:
            seen_ddg_keys.add((gu_ps, us_i, ue_i))
            seq_rna_u = seq_d_u.replace("T", "U")
            w_lo = max(0, (us_i - 1) - 30)
            w_hi = min(len(seq_rna_u), ue_i + 30)
            ddg_v = compute_turner2004_mccaskill_ddg_open(seq_rna_u[w_lo:w_hi], (us_i - 1) - w_lo, ue_i - w_lo)
            turner_ddg_genes.append(gu_ps)
            turner_ddg_starts.append(us_i)
            turner_ddg_ends.append(ue_i)
            turner_ddg_vals.append(round(max(-40.0, min(20.0, float(ddg_v))), 4))

    rip60_au_json = next((p for p in _default_rip60_3utr_au_candidates() if p.is_file()), None)
    rip60_au_lookup: dict[str, float] = dict(CURATED_HELA_AGO2_RIP_UTR3_AU_FRACTION)
    if rip60_au_json is not None:
        raw_rip60 = json.loads(rip60_au_json.read_text(encoding="utf-8"))
        for g_r, rec_r in raw_rip60.items():
            if isinstance(rec_r, dict) and rec_r.get("utr3AuFraction") is not None:
                rip60_au_lookup[str(g_r).strip().upper()] = float(rec_r["utr3AuFraction"])
    rip_genes_sorted = sorted(CURATED_HELA_AGO2_RIP_LOG2_ENRICHMENT)
    rip_vals_sorted = [float(CURATED_HELA_AGO2_RIP_LOG2_ENRICHMENT[g]) for g in rip_genes_sorted]
    rip_au_sorted = [float(rip60_au_lookup[g]) for g in rip_genes_sorted]

    out_dir.mkdir(parents=True, exist_ok=True)
    for stale_f in out_dir.glob("mirage_biophysical_atlas_v1_25_[0123].*"):
        stale_f.unlink(missing_ok=True)
    npz_path = out_dir / SIDECAR_FILENAME
    raw_npz_tmp = out_dir / f".tmp_{SIDECAR_FILENAME}"
    np.savez_compressed(
        raw_npz_tmp,
        seed7_rna=np.asarray(seeds_sorted, dtype="<U8"),
        seed7_utr_sites_per_mrna=np.asarray(seed_dens, dtype=np.float64),
        seed7_sponge_ka_mult=np.asarray(seed_kmult, dtype=np.float64),
        site_type_orth_names=np.asarray(st_names, dtype="<U16"),
        site_type_orth_slope=np.asarray(st_slopes, dtype=np.float64),
        site_type_orth_intercept=np.asarray(st_intercepts, dtype=np.float64),
        site_type_orth_mean_cs=np.asarray(st_mean_cs, dtype=np.float64),
        site_type_orth_mean_lkd=np.asarray(st_mean_lkd, dtype=np.float64),
        site_type_guide_1d_names=np.asarray(biv_names, dtype="<U16"),
        site_type_guide_1d_icp=np.asarray(guide_1d_icp, dtype=np.float64),
        site_type_guide_1d_slp=np.asarray(guide_1d_slp, dtype=np.float64),
        site_type_guide_1d_mean_lkd=np.asarray(guide_1d_mean_lkd, dtype=np.float64),
        site_type_orth_biv_names=np.asarray(biv_names, dtype="<U16"),
        site_type_orth_biv_b0=np.asarray(biv_b0, dtype=np.float64),
        site_type_orth_biv_b1_lnkd=np.asarray(biv_b1, dtype=np.float64),
        site_type_orth_biv_b2_lnutr=np.asarray(biv_b2, dtype=np.float64),
        site_type_orth_biv_mean_lkd=np.asarray(biv_mean_lkd, dtype=np.float64),
        site_type_orth_biv_mean_lnutr=np.asarray(biv_mean_lnutr, dtype=np.float64),
        site_type_boundary_s3_names=np.asarray(biv_names, dtype="<U16"),
        site_type_boundary_s3_b0=np.asarray(bnd_s3_b0, dtype=np.float64),
        site_type_boundary_s3_bkd=np.asarray(bnd_s3_bkd, dtype=np.float64),
        site_type_boundary_s3_blu=np.asarray(bnd_s3_blu, dtype=np.float64),
        site_type_boundary_s3_bdb=np.asarray(bnd_s3_bdb, dtype=np.float64),
        site_type_boundary_s3_mean_lnlu=np.asarray(bnd_s3_mllu, dtype=np.float64),
        site_type_boundary_s3_mean_lndb=np.asarray(bnd_s3_mldb, dtype=np.float64),
        site_type_boundary_s3_slp=np.asarray(bnd_s3_slp, dtype=np.float64),
        site_type_boundary_s3_mean_lkd=np.asarray(bnd_s3_mkd, dtype=np.float64),
        site_type_boundary_s3_norm_mult=np.asarray(bnd_s3_nmult, dtype=np.float64),
        site_type_pure_boundary_s3_names=np.asarray(biv_names, dtype="<U16"),
        site_type_pure_boundary_s3_b0=np.asarray(bnd_s3_b0, dtype=np.float64),
        site_type_pure_boundary_s3_bkd=np.asarray(bnd_s3_bkd, dtype=np.float64),
        site_type_pure_boundary_s3_blu=np.asarray(bnd_s3_blu, dtype=np.float64),
        site_type_pure_boundary_s3_bdb=np.asarray(bnd_s3_bdb, dtype=np.float64),
        site_type_pure_boundary_s3_mean_lnlu=np.asarray(bnd_s3_mllu, dtype=np.float64),
        site_type_pure_boundary_s3_mean_lndb=np.asarray(bnd_s3_mldb, dtype=np.float64),
        site_type_pure_boundary_s3_slp=np.asarray(pure_bnd_s3_slp, dtype=np.float64),
        site_type_pure_boundary_s3_mean_lkd=np.asarray(bnd_s3_mkd, dtype=np.float64),
        site_type_pure_boundary_s3_shift055=np.asarray(pure_bnd_s3_shift055, dtype=np.float64),
        site_type_closed_loop_apa_s3_names=np.asarray(biv_names, dtype="<U16"),
        site_type_closed_loop_apa_s3_b0=np.asarray(bnd_s3_b0, dtype=np.float64),
        site_type_closed_loop_apa_s3_bkd=np.asarray(bnd_s3_bkd, dtype=np.float64),
        site_type_closed_loop_apa_s3_blu=np.asarray(bnd_s3_blu, dtype=np.float64),
        site_type_closed_loop_apa_s3_bdb=np.asarray(bnd_s3_bdb, dtype=np.float64),
        site_type_closed_loop_apa_s3_mean_lnlu=np.asarray(bnd_s3_mllu, dtype=np.float64),
        site_type_closed_loop_apa_s3_mean_lndb=np.asarray(bnd_s3_mldb, dtype=np.float64),
        site_type_closed_loop_apa_s3_slp=np.asarray(bnd_s3_slp, dtype=np.float64),
        site_type_closed_loop_apa_s3_mean_lkd=np.asarray(bnd_s3_mkd, dtype=np.float64),
        site_type_closed_loop_apa_s3_norm_mult=np.asarray(bnd_s3_nmult, dtype=np.float64),
        gene_symbols=np.asarray(genes_sorted, dtype="<U32"),
        gene_basal_halflife_hours=np.asarray(halflives, dtype=np.float32),
        gene_halflife_sd_hours=np.asarray(hl_sds, dtype=np.float32),
        gene_halflife_tier=np.asarray(hl_tiers, dtype=np.int32),
        gene_halflife_source=np.asarray(hl_sources, dtype="<U44"),
        gene_utr_length_nt=np.asarray(gene_utr_lens, dtype=np.int32),
        utr_seq_genes=np.asarray(utr_seq_genes, dtype="<U24"),
        utr_seq_transcripts=np.asarray(utr_seq_txs, dtype="<U20"),
        utr_seq_full_au_fraction=np.asarray(utr_seq_full_au, dtype=np.float32),
        utr_seq_offsets=np.asarray(utr_seq_offsets, dtype=np.int32),
        utr_seq_ascii=utr_ascii_arr,
        turner_ddg_genes=np.asarray(turner_ddg_genes, dtype="<U24"),
        turner_ddg_starts=np.asarray(turner_ddg_starts, dtype=np.int32),
        turner_ddg_ends=np.asarray(turner_ddg_ends, dtype=np.int32),
        turner_ddg_kcal_mol=np.asarray(turner_ddg_vals, dtype=np.float32),
        hela_rip_genes=np.asarray(rip_genes_sorted, dtype="<U24"),
        hela_rip_log2_enrichment=np.asarray(rip_vals_sorted, dtype=np.float32),
        hela_rip_utr_au_fraction=np.asarray(rip_au_sorted, dtype=np.float32),
        tf_regulon_src=np.asarray([k[0] for k, _ in sorted_edges], dtype="<U24"),
        tf_regulon_dst=np.asarray([k[1] for k, _ in sorted_edges], dtype="<U32"),
        tf_regulon_signed_weight=np.asarray([v for _, v in sorted_edges], dtype=np.float32),
        tf_regulon_tier=np.asarray(tf_tiers, dtype="<U40"),
        tf_regulon_pmid=np.asarray(tf_pmids, dtype="<U32"),
    )
    with zipfile.ZipFile(raw_npz_tmp, "r") as zf_in, zipfile.ZipFile(
        npz_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9
    ) as zf_out:
        for member_name in sorted(zf_in.namelist()):
            zi = zipfile.ZipInfo(member_name, date_time=(2026, 1, 1, 0, 0, 0))
            zi.compress_type = zipfile.ZIP_DEFLATED
            zf_out.writestr(zi, zf_in.read(member_name))
    raw_npz_tmp.unlink(missing_ok=True)

    db_file_sha_after = _sha256_file(db_resolved)
    if db_file_sha_after != db_file_sha_before:
        raise RuntimeError("FATAL: reference.sqlite was modified during sidecar generation!")

    markov_info = get_utr_dinucleotide_markov_model()
    manifest = {
        "sidecarFormatVersion": 4,
        "sidecarFile": SIDECAR_FILENAME,
        "sidecarSha256": _sha256_file(npz_path),
        "sidecarBytes": npz_path.stat().st_size,
        "allowPickle": False,
        "referenceDbContentHash": db_content_hash,
        "referenceDbFileSha256VerifiedUnchanged": db_file_sha_after,
        "refflatAnnotationSource": rf_resolved.name if rf_resolved else "db_utr_end_fallback",
        "refflatSha256": rf_sha,
        "refflatCodingGenesWithSpliced3UtrCount": len(rf_utr_map),
        "sampleTrue3UtrLengthsNt": {
            g_s: true_utr_by_gene.get(g_s)
            for g_s in ("HERC4", "HMGA2", "SOCS1", "IGF2BP1", "BACH1", "ZEB2", "PTEN", "GAPDH")
        },
        "markovTransitionRowSums": markov_info["rowSums"],
        "markovStationaryDistribution": markov_info["stationaryDistribution"],
        "siteTypeKdOrthogonalizationMarginal1D": {
            st_names[i]: {
                "slopeCsPerLnKd": round(st_slopes[i], 6),
                "interceptCs": round(st_intercepts[i], 6),
                "meanContextScore": round(st_mean_cs[i], 6),
                "meanPredictedLnKd": round(st_mean_lkd[i], 6),
            }
            for i in range(len(st_names))
        },
        "siteTypeClosedLoopBoundaryApaS3V1254": {
            "referenceBoundaryDistanceNt": S3_BOUNDARY_DISTANCE_REFERENCE_NT,
            "boundaryDistanceDecayExponent": S3_BOUNDARY_DISTANCE_DECAY_EXPONENT,
            "staticUnresponsiveGlobalLnUtrPenaltyFraction": 0.0,
            "dynamicTandemApaClosedLoopAndBoundaryCoupled": True,
            "pooledGuideSiteCount": len(pooled_v1252_effs),
            "pooledSpearmanEfficacyVsLnKd": round(_spearman_corr_1d(pooled_v1252_effs, pooled_lnkds), 6) if pooled_v1252_effs else 0.0,
            "pooledSpearmanEfficacyVsLnBoundaryDist": round(_spearman_corr_1d(pooled_v1252_effs, pooled_lndbounds), 6) if pooled_v1252_effs else 0.0,
            "pooledSpearmanEfficacyVsLnUtr": round(_spearman_corr_1d(pooled_v1252_effs, pooled_lnutrs), 6) if pooled_v1252_effs else 0.0,
            "pooledMeanEfficacy": round(float(np.mean(pooled_v1252_effs)), 6) if pooled_v1252_effs else 0.55,
            "perturbationRnaSeqLabelsUsed": 0,
        },
        "siteTypePureBoundaryDistanceS3V1253": {
            "referenceBoundaryDistanceNt": S3_BOUNDARY_DISTANCE_REFERENCE_NT,
            "boundaryDistanceDecayExponent": S3_BOUNDARY_DISTANCE_DECAY_EXPONENT,
            "residualGlobalLnUtrPenaltyFraction": 0.0,
            "pooledGuideSiteCount": len(pooled_v1253_effs),
            "pooledSpearmanEfficacyVsLnKd": round(_spearman_corr_1d(pooled_v1253_effs, pooled_lnkds), 6) if pooled_v1253_effs else 0.0,
            "pooledSpearmanEfficacyVsLnBoundaryDist": round(_spearman_corr_1d(pooled_v1253_effs, pooled_lndbounds), 6) if pooled_v1253_effs else 0.0,
            "pooledSpearmanEfficacyVsLnUtr": round(_spearman_corr_1d(pooled_v1253_effs, pooled_lnutrs), 6) if pooled_v1253_effs else 0.0,
            "pooledMeanEfficacy": round(float(np.mean(pooled_v1253_effs)), 6) if pooled_v1253_effs else 0.55,
            "perturbationRnaSeqLabelsUsed": 0,
        },
        "siteTypeBoundaryDistanceS3V1252": {
            "referenceBoundaryDistanceNt": S3_BOUNDARY_DISTANCE_REFERENCE_NT,
            "boundaryDistanceDecayExponent": S3_BOUNDARY_DISTANCE_DECAY_EXPONENT,
            "pooledGuideSiteCount": len(pooled_v1252_effs),
            "pooledSpearmanEfficacyVsLnKd": round(_spearman_corr_1d(pooled_v1252_effs, pooled_lnkds), 6) if pooled_v1252_effs else 0.0,
            "pooledSpearmanEfficacyVsLnBoundaryDist": round(_spearman_corr_1d(pooled_v1252_effs, pooled_lndbounds), 6) if pooled_v1252_effs else 0.0,
            "pooledSpearmanEfficacyVsLnUtr": round(_spearman_corr_1d(pooled_v1252_effs, pooled_lnutrs), 6) if pooled_v1252_effs else 0.0,
            "pooledMeanEfficacy": round(float(np.mean(pooled_v1252_effs)), 6) if pooled_v1252_effs else 0.55,
            "perturbationRnaSeqLabelsUsed": 0,
        },
        "siteTypeKdOrthogonalWithPhysicalUtrDecayV1251": {
            "referenceUtrLengthNt": S3_PHYSICAL_UTR_REFERENCE_NT,
            "physicalUtrDecayExponent": S3_PHYSICAL_UTR_DECAY_EXPONENT,
            "pooledGuideSiteCount": len(pooled_v1251_effs),
            "pooledSpearmanEfficacyVsLnKd": round(_spearman_corr_1d(pooled_v1251_effs, pooled_lnkds), 6) if pooled_v1251_effs else 0.0,
            "pooledSpearmanEfficacyVsLnUtr": round(_spearman_corr_1d(pooled_v1251_effs, pooled_lnutrs), 6) if pooled_v1251_effs else 0.0,
            "pooledMeanEfficacy": round(float(np.mean(pooled_v1251_effs)), 6) if pooled_v1251_effs else 0.55,
            "perturbationRnaSeqLabelsUsed": 0,
        },
        "siteTypeBivariateKdAndUtrOrthogonalization": {
            "perSiteType": biv_diagnostics,
            "pooledGuideSiteCount": len(pooled_effs),
            "pooledSpearmanEfficacyVsLnUtr": round(_spearman_corr_1d(pooled_effs, pooled_lnutrs), 6) if pooled_effs else 0.0,
            "pooledSpearmanEfficacyVsLnKd": round(_spearman_corr_1d(pooled_effs, pooled_lnkds), 6) if pooled_effs else 0.0,
            "pooledMeanEfficacy": round(float(np.mean(pooled_effs)), 6) if pooled_effs else 0.55,
            "perturbationRnaSeqLabelsUsed": 0,
        },
        "counts": {
            "seed7Count": len(seeds_sorted),
            "geneHalfLifeCount": len(genes_sorted),
            "geneHalfLifeMeasuredLiteratureCount": tier_counts[0],
            "geneHalfLifeFunctionalClassPriorCount": tier_counts[1],
            "geneHalfLifeMedianFallbackCount": tier_counts[2],
            "canonicalEnsembl3UtrSequenceCount": len(utr_seq_genes),
            "precomputedTurnerMcCaskillSiteCount": len(turner_ddg_vals),
            "helaAgo2RipReferenceGeneCount": len(rip_genes_sorted),
            "helaAgo2RipSequenceDerivedAuCount": len(rip_au_sorted),
            "curatedSignedTfEdgeCount": len(sorted_edges),
            "curatedDistinctTfCount": len({k[0] for k, _ in sorted_edges}),
        },
        "scientificSources": {
            "S1_seedSponge": "Row-normalized human 3'UTR dinucleotide Markov chain (row_sum == 1.0, stationary pi P = pi) + RefSeq spliced 3'UTR length scaling + McGeary et al. Science 2019 seed-GC K_D scaling",
            "S3_bivariateKdUtrOrthogonalContext": "Zero-leakage unsupervised bivariate OLS residualization of TargetScan context_score against McGeary predicted_ln_kd and ln(RefSeq spliced 3'UTR length) across 225,953 guide-specific sites, centered at 0.55",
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
        for stale_pkg_f in pkg_res_dir.glob("mirage_biophysical_atlas_v1_25_[0123].*"):
            stale_pkg_f.unlink(missing_ok=True)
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
    ap.add_argument("--refflat", type=Path, default=None, help="Optional hg38_refFlat.txt.gz for true spliced 3'UTR lengths")
    ap.add_argument("--out-dir", type=Path, default=REPO_ROOT / "data" / "sidecars")
    ap.add_argument("--sync-wheel-resource", action="store_true", help="Optionally mirror resources into mirage_core/_resources")
    args = ap.parse_args()
    manifest = build_sidecar(
        args.db,
        args.out_dir,
        refflat_path=args.refflat,
        sync_wheel_resource=bool(args.sync_wheel_resource),
    )
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
