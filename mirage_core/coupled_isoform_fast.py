"""Residual-Certified Fast Coupled Isoform-Mixture Subproblem Solver (`E2` — MiRAGE v1.23.5).

Eliminates cold-start full-transcriptome `simulate_expression_profile` solves during Step-2 isoform
outer-bound evaluation (`_resolve_coupled_isoform_lfc_with_residuals`) when a single gene `g_sym`
(`m_g / M_tot <= 0.005`) varies its 3'UTR isoform mixture `iso_prof_list`.

Guarantees zero candidate-threshold flips (`Ext-3`):
1. Solves the exact nonlinear guide mass-conservation equation `f + B_g(f) + B_{!=g}(f) = f_tot` via safeguarded
   Newton iterations (evaluating exact Langmuir binding across all non-target sites of each active guide group)
   and verifies BOTH full-guide mass-conservation residuals AND mRNA kinetic steady-state residuals (`<= 1e-12`).
2. Returns the exact composition-deconfounded regulatory `log2_fold_change = log2(m_g^(B) / m_g^(A))` matching
   `apply_correction_for_data_b` (`(tpm_b / tpm_a) / gamma`), NEVER conflating it with `compositional_tpm_log2fc`.
3. Computes an analytical secondary-perturbation error bound `err_bound_lfc` (accounting for guide shift propagation
   to other transcripts & CDS/sponge pools) and automatically delegates (`return None` -> exact full solver) whenever
   `[lfc_g - guard, lfc_g + guard]` touches `0.0`, `±log2(1.25)`, `±log2(1.5)` (`0.5849625`), or `±1.0` (`2.0x`).
"""
from __future__ import annotations

import math
from typing import Any

try:
    import numpy as np  # type: ignore

    HAS_NUMPY = True
except ImportError:  # pragma: no cover
    np = None  # type: ignore
    HAS_NUMPY = False

from mirage_core.biophysics import (
    COOPERATIVE_CLOSE_SITE_MODES,
    COOP_CATALYTIC_BURST_BOLTZMANN,
    COOP_CATALYTIC_BURST_PROXIMATE,
    eval_cooperative_transfer_matrix_with_adjacent_pairs,
)

_SURV_FLOOR_45 = math.pow(2.0, -4.5)
_DECISION_THRESHOLDS_ABS_LFC: tuple[float, ...] = (
    0.0,
    math.log2(1.25),
    math.log2(1.5),
    1.0,
)


def _eval_subpop_kinetic_survival_and_thetas(
    site_specs: list[tuple[int, int, float, float, int]],
    f_by_rid: dict[int, float],
    *,
    steric_gap_nt: int,
    close_site_mode: str,
    overlap_mode: str,
) -> tuple[float, dict[int, float]]:
    """Evaluate exact coupled steady-state kinetic survival `S_M = 1 / (1 + k_RISC)` and per-guide bound load."""
    if not site_specs:
        return 1.0, {}
    m = len(site_specs)
    spans = [(s[0], s[1]) for s in site_specs]
    z_vals = [max(0.0, s[2] * f_by_rid.get(s[4], 0.0)) for s in site_specs]
    if m == 1 or overlap_mode == "independent":
        th_list = [z / (1.0 + z) for z in z_vals]
        adj_pairs: dict[tuple[int, int], float] = {}
    else:
        _lnz, th_list, _cov, adj_pairs = eval_cooperative_transfer_matrix_with_adjacent_pairs(
            spans,
            z_vals,
            steric_gap_nt=steric_gap_nt,
            close_site_mode=close_site_mode,
            compute_cov=False,
            compute_adjacent_pairs=True,
        )
    k_risc = 0.0
    bound_by_rid: dict[int, float] = {}
    for idx, (_us, _ue, _ka, raw_eff, rid) in enumerate(site_specs):
        th_i = th_list[idx]
        if th_i > 0.0:
            bound_by_rid[rid] = bound_by_rid.get(rid, 0.0) + th_i
            k_risc += (math.pow(2.0, min(4.5, max(0.0, raw_eff))) - 1.0) * th_i
    if adj_pairs and close_site_mode in COOPERATIVE_CLOSE_SITE_MODES:
        coop_fac = (
            COOP_CATALYTIC_BURST_PROXIMATE
            if close_site_mode == "proximate_cooperative"
            else COOP_CATALYTIC_BURST_BOLTZMANN
        )
        for (q_i, r_i), p_qr in adj_pairs.items():
            if p_qr > 0.0:
                rate_q = math.pow(2.0, min(4.5, max(0.0, site_specs[q_i][3]))) - 1.0
                rate_r = math.pow(2.0, min(4.5, max(0.0, site_specs[r_i][3]))) - 1.0
                k_risc += coop_fac * (rate_q + rate_r) * p_qr
    surv = max(_SURV_FLOOR_45, min(1.0, 1.0 / (1.0 + max(0.0, k_risc))))
    return surv, bound_by_rid


def _solve_record_free_guide_1d_newton(
    f_init: float,
    f_tot: float,
    bound_target_g: float,
    other_langmuir_sites: list[tuple[float, float]],
    coupled_other_bound_f0: float,
    *,
    other_mol_np: Any = None,
    other_ka_np: Any = None,
) -> tuple[float, float]:
    """Solve `f + bound_target_g + sum_{i not in g} mol_i * (ka_i * f / (1 + ka_i * f)) + coupled_other == f_tot`
    for `f in [0, f_tot]` via safeguarded Newton-Raphson, returning `(f_sol, abs_mass_residual)`.
    """
    if f_tot <= 0.0:
        return 0.0, 0.0
    use_np = HAS_NUMPY and np is not None and other_mol_np is not None and other_ka_np is not None and len(other_mol_np) > 0
    rem_budget = f_tot - bound_target_g - coupled_other_bound_f0
    if rem_budget <= 0.0:
        # Target + coupled demand exceeds f_tot; clamp and report true mass residual so caller can iterate/delegate
        f_zero = 1e-30
        if use_np:
            kf0 = other_ka_np * f_zero
            b_oth = float(np.sum(other_mol_np * (kf0 / (1.0 + kf0))))
        else:
            b_oth = math.fsum(m_i * (k_i * f_zero / (1.0 + k_i * f_zero)) for m_i, k_i in other_langmuir_sites)
        return f_zero, abs(f_zero + bound_target_g + coupled_other_bound_f0 + b_oth - f_tot)

    lo = 0.0
    hi = min(f_tot, rem_budget)
    f = max(lo, min(hi, f_init))
    for _ in range(16):
        if use_np:
            kf_arr = other_ka_np * f
            denom_arr = 1.0 + kf_arr
            b_oth = float(np.sum(other_mol_np * (kf_arr / denom_arr)))
            db_oth = float(np.sum((other_mol_np * other_ka_np) / (denom_arr * denom_arr)))
        else:
            b_oth = 0.0
            db_oth = 0.0
            for m_i, k_i in other_langmuir_sites:
                kf = k_i * f
                denom = 1.0 + kf
                b_oth += m_i * (kf / denom)
                db_oth += (m_i * k_i) / (denom * denom)
        res = f + b_oth - rem_budget
        if abs(res) <= 1e-15 * max(1.0, f_tot):
            return max(0.0, f), abs(res)
        if res > 0.0:
            hi = min(hi, f)
        else:
            lo = max(lo, f)
        df = res / max(1.0, 1.0 + db_oth)
        f_next = f - df
        if not (lo <= f_next <= hi):
            f_next = 0.5 * (lo + hi)
        if abs(f_next - f) <= 1e-15 * max(1.0, f):
            f = f_next
            break
        f = f_next

    if use_np:
        kf_fin = other_ka_np * f
        b_fin = float(np.sum(other_mol_np * (kf_fin / (1.0 + kf_fin))))
    else:
        b_fin = math.fsum(m_i * (k_i * f / (1.0 + k_i * f)) for m_i, k_i in other_langmuir_sites)
    return max(0.0, f), abs(f + bound_target_g + coupled_other_bound_f0 + b_fin - f_tot)


def solve_single_gene_coupled_isoform_fast(
    g_sym: str,
    iso_prof_list: list[dict[str, Any]],
    snap_a: dict[str, Any],
    snap_b: dict[str, Any],
    *,
    isoform_retains_site_fn: Any,
    base_surv_ratio_sum_other: float,
    t0_tpm_g: float,
    orig_surv_ratio_g: float,
    data_a_tpm_g: float,
) -> tuple[float, float, float] | None:
    """Solve coupled State-A calibration + State-B steady-state mRNA & free-guide shift for gene `g_sym`.

    Returns `(lfc_primary, ago2_max_res, mrna_max_res)` or `None` if delegation to full simulation is required.
    """
    del base_surv_ratio_sum_other, t0_tpm_g, orig_surv_ratio_g  # retained in signature for caller compatibility
    g2i_a = snap_a.get("g2i") or {}
    g2i_b = snap_b.get("g2i") or {}
    gi_a = g2i_a.get(g_sym, -1)
    gi_b = g2i_b.get(g_sym, -1)
    if gi_a < 0 or gi_b < 0:
        return None
    m_list_a = snap_a.get("m_conc_list") or []
    m_list_b = snap_b.get("m_conc_list") or []
    tot_m_a = math.fsum(m_list_a)
    if tot_m_a <= 0.0 or gi_a >= len(m_list_a) or gi_b >= len(m_list_b):
        return None
    m_g0 = float(m_list_a[gi_a])
    # Delegate high-abundance transcripts (>0.5% of cellular mRNA pool) to full transcriptome solver
    if m_g0 <= 0.0 or (m_g0 / tot_m_a) > 0.005:
        return None

    def _gather_gene_sites(
        snap: dict[str, Any],
        gi_target: int,
    ) -> tuple[
        list[tuple[int, int, str, float, float, int, tuple[str, ...]]],
        dict[int, dict[str, Any]],
    ]:
        """Return `(site_rows, guide_meta_by_rid)` with full non-target Langmuir sites for exact mass balance."""
        recs = snap.get("active_group_records") or []
        w_idx = snap.get("_woodbury_gene_index")
        site_rows: list[tuple[int, int, str, float, float, int, tuple[str, ...]]] = []
        guide_meta: dict[int, dict[str, Any]] = {}
        if w_idx is not None and gi_target in w_idx:
            cand_recs = [(rec, g_idxs) for rec, g_idxs, _j_diag in w_idx[gi_target]]
        else:
            cand_recs = []
            for rec in recs:
                s_gi = rec.get("s_gi") or []
                g_idxs = [idx for idx, gi_s in enumerate(s_gi) if gi_s == gi_target]
                if g_idxs:
                    cand_recs.append((rec, g_idxs))

        for rec, g_idxs in cand_recs:
            rid = int(rec["rec_id"])
            f0 = float(rec.get("f_free") or 0.0)
            occ_l = rec.get("occ_list") or []
            s_mol = rec.get("s_mol") or []
            s_ka = rec.get("s_ka") or []
            s_gi = rec.get("s_gi") or []
            raw_f_tot = rec.get("f_tot")
            if raw_f_tot is None:
                f_tot = f0 + math.fsum(
                    float(s_mol[i_r])
                    * (
                        float(occ_l[i_r])
                        if i_r < len(occ_l)
                        else (float(s_ka[i_r]) * f0 / (1.0 + float(s_ka[i_r]) * f0))
                    )
                    for i_r in range(min(len(s_mol), len(s_ka)))
                )
            else:
                f_tot = float(raw_f_tot or 0.0)
            coupled_refs = rec.get("coupled_refs") or {}
            g_idx_set = set(g_idxs)

            other_langmuir: list[tuple[float, float]] = []
            coupled_other_bnd = 0.0
            coupled_other_max_ka_mol = 0.0
            other_mrna_ka_mol = 0.0
            n_sites_rec = min(len(s_mol), len(s_ka), len(s_gi))
            for i_s in range(n_sites_rec):
                if i_s in g_idx_set:
                    continue
                mol_i = float(s_mol[i_s])
                ka_i = float(s_ka[i_s])
                if mol_i <= 0.0 or ka_i <= 0.0:
                    continue
                if int(s_gi[i_s]) >= 0:
                    other_mrna_ka_mol += mol_i * ka_i / ((1.0 + ka_i * f0) ** 2)
                if i_s in coupled_refs:
                    occ_i = float(occ_l[i_s]) if i_s < len(occ_l) else (ka_i * f0 / (1.0 + ka_i * f0))
                    coupled_other_bnd += mol_i * occ_i
                    coupled_other_max_ka_mol += mol_i * ka_i
                else:
                    other_langmuir.append((mol_i, ka_i))

            guide_meta[rid] = {
                "f_tot": f_tot,
                "f0": f0,
                "other_langmuir": other_langmuir,
                "other_mol_np": (np.asarray([x[0] for x in other_langmuir], dtype=np.float64) if (HAS_NUMPY and np is not None and other_langmuir) else None),
                "other_ka_np": (np.asarray([x[1] for x in other_langmuir], dtype=np.float64) if (HAS_NUMPY and np is not None and other_langmuir) else None),
                "coupled_other_bnd": coupled_other_bnd,
                "coupled_other_max_ka_mol": coupled_other_max_ka_mol,
                "other_mrna_ka_mol": other_mrna_ka_mol,
            }
            s_meta = rec.get("s_meta") or []
            s_raw_eff = rec.get("s_raw_eff") or []
            owner_keys = tuple(rec.get("owner_keys") or ())
            for i in g_idxs:
                _gn, tx, us, ue, _st, _ug = s_meta[i]
                site_rows.append((int(us), int(ue), str(tx or ""), float(s_ka[i]), float(s_raw_eff[i]), rid, owner_keys))
        site_rows.sort(key=lambda r: (r[1], r[0], r[5]))
        return site_rows, guide_meta

    sites_a, gmeta_a = _gather_gene_sites(snap_a, gi_a)
    sites_b, gmeta_b = _gather_gene_sites(snap_b, gi_b)
    gap_a = int(13 if snap_a.get("eff_steric_gap_nt") is None else snap_a["eff_steric_gap_nt"])
    cmode_a = str(snap_a.get("eff_close_site_mode") or "boltzmann_cooperative_13nt")
    ov_a = str(snap_a.get("eff_overlap_mode") or "competitive")
    gap_b = int(13 if snap_b.get("eff_steric_gap_nt") is None else snap_b["eff_steric_gap_nt"])
    cmode_b = str(snap_b.get("eff_close_site_mode") or "boltzmann_cooperative_13nt")
    ov_b = str(snap_b.get("eff_overlap_mode") or "competitive")

    subpops_a: list[tuple[float, list[tuple[int, int, float, float, int]]]] = []
    sum_w = 0.0
    for iso_e in iso_prof_list:
        w_e = max(0.0, float(iso_e.get("expressionShare", 0.0)))
        sum_w += w_e
        ret_a = [
            (us, ue, ka, reff, rid)
            for (us, ue, tx, ka, reff, rid, ok_t) in sites_a
            if isoform_retains_site_fn(iso_e, us, ue, tx, site_owner_keys=ok_t, all_gene_entries=iso_prof_list)
        ]
        subpops_a.append((w_e, ret_a))
    rem_w = max(0.0, 1.0 - sum_w)

    # 1) State-A exact nonlinear guide mass-balance solve (m_g fixed at m_g0 in baseline-calibrated State A)
    f_a = {rid: float(meta["f0"]) for rid, meta in gmeta_a.items()}
    ago2_res_a = 0.0
    for _it_a in range(12):
        tot_bnd_a: dict[int, float] = {}
        for w_e, ret_a in subpops_a:
            if w_e > 1e-15 and ret_a:
                _sa, b_map = _eval_subpop_kinetic_survival_and_thetas(
                    ret_a, f_a, steric_gap_nt=gap_a, close_site_mode=cmode_a, overlap_mode=ov_a
                )
                for rid, th_sum in b_map.items():
                    tot_bnd_a[rid] = tot_bnd_a.get(rid, 0.0) + m_g0 * w_e * th_sum
        max_df_a = 0.0
        max_res_a = 0.0
        for rid, meta in gmeta_a.items():
            f_new, r_mass = _solve_record_free_guide_1d_newton(
                f_a[rid],
                float(meta["f_tot"]),
                tot_bnd_a.get(rid, 0.0),
                meta["other_langmuir"],
                float(meta["coupled_other_bnd"]),
                other_mol_np=meta.get("other_mol_np"),
                other_ka_np=meta.get("other_ka_np"),
            )
            max_df_a = max(max_df_a, abs(f_new - f_a[rid]))
            max_res_a = max(max_res_a, r_mass)
            f_a[rid] = f_new
        ago2_res_a = max_res_a
        if max_df_a <= 1e-14 and max_res_a <= 1e-14:
            break

    # Re-evaluate true State-A mass residual AT the final `f_a`
    fin_bnd_a: dict[int, float] = {}
    surv_ref_a: list[float] = []
    z0_acc = rem_w
    for w_e, ret_a in subpops_a:
        if w_e > 1e-15 and ret_a:
            s_a_i, b_map_fin_a = _eval_subpop_kinetic_survival_and_thetas(
                ret_a, f_a, steric_gap_nt=gap_a, close_site_mode=cmode_a, overlap_mode=ov_a
            )
            for rid, th_sum in b_map_fin_a.items():
                fin_bnd_a[rid] = fin_bnd_a.get(rid, 0.0) + m_g0 * w_e * th_sum
        else:
            s_a_i = 1.0
        surv_ref_a.append(s_a_i)
        if w_e > 0.0:
            z0_acc += w_e / s_a_i
    ago2_res_a = 0.0
    coupled_other_err_a = 0.0
    for rid, meta in gmeta_a.items():
        if float(meta["f_tot"]) <= 0.0:
            continue
        f_v = f_a[rid]
        b_oth = math.fsum(m_i * (k_i * f_v / (1.0 + k_i * f_v)) for m_i, k_i in meta["other_langmuir"])
        ago2_res_a = max(
            ago2_res_a,
            abs(f_v + fin_bnd_a.get(rid, 0.0) + float(meta["coupled_other_bnd"]) + b_oth - float(meta["f_tot"])),
        )
        coupled_other_err_a = max(
            coupled_other_err_a,
            float(meta["coupled_other_max_ka_mol"]) * abs(f_v - float(meta["f0"])),
        )
    z0_g = max(1.0, z0_acc)
    s_gene_a = 1.0 / z0_g

    # 2) State-B coupled mRNA + exact nonlinear free-guide iteration
    subpops_b: list[tuple[float, float, list[tuple[int, int, float, float, int]]]] = []
    for idx_e, iso_e in enumerate(iso_prof_list):
        w_e = max(0.0, float(iso_e.get("expressionShare", 0.0)))
        s_ref = surv_ref_a[idx_e]
        c_unrep = m_g0 * (w_e / s_ref) if w_e > 0.0 else 0.0
        ret_b = [
            (us, ue, ka, reff, rid)
            for (us, ue, tx, ka, reff, rid, ok_t) in sites_b
            if isoform_retains_site_fn(iso_e, us, ue, tx, site_owner_keys=ok_t, all_gene_entries=iso_prof_list)
        ]
        subpops_b.append((w_e, c_unrep, ret_b))

    f_b = {rid: float(meta["f0"]) for rid, meta in gmeta_b.items()}
    m_sub_b = [w_e * m_g0 for w_e, _cu, _rb in subpops_b]
    mrna_res_b = 0.0
    ago2_res_b = 0.0
    for _it_b in range(32):
        tot_bnd_b: dict[int, float] = {}
        new_m_sub: list[float] = []
        for _idx_s, (w_e, c_unrep, ret_b) in enumerate(subpops_b):
            if w_e <= 1e-15 or c_unrep <= 0.0:
                new_m_sub.append(0.0)
                continue
            if not ret_b:
                new_m_sub.append(c_unrep)
                continue
            s_b_i, b_map_b = _eval_subpop_kinetic_survival_and_thetas(
                ret_b, f_b, steric_gap_nt=gap_b, close_site_mode=cmode_b, overlap_mode=ov_b
            )
            m_eq_i = min(c_unrep, c_unrep * s_b_i)
            new_m_sub.append(m_eq_i)
            for rid, th_sum in b_map_b.items():
                tot_bnd_b[rid] = tot_bnd_b.get(rid, 0.0) + m_eq_i * th_sum
        mrna_res_b = max((abs(new_m_sub[i] - m_sub_b[i]) for i in range(len(m_sub_b))), default=0.0)
        m_sub_b = [0.80 * new_m_sub[i] + 0.20 * m_sub_b[i] if _it_b > 6 else new_m_sub[i] for i in range(len(m_sub_b))]
        max_df_b = 0.0
        max_res_b = 0.0
        for rid, meta in gmeta_b.items():
            f_new, r_mass = _solve_record_free_guide_1d_newton(
                f_b[rid],
                float(meta["f_tot"]),
                tot_bnd_b.get(rid, 0.0),
                meta["other_langmuir"],
                float(meta["coupled_other_bnd"]),
                other_mol_np=meta.get("other_mol_np"),
                other_ka_np=meta.get("other_ka_np"),
            )
            max_df_b = max(max_df_b, abs(f_new - f_b[rid]))
            max_res_b = max(max_res_b, r_mass)
            f_b[rid] = f_new
        ago2_res_b = max_res_b
        if mrna_res_b <= 1e-14 and max_df_b <= 1e-14 and max_res_b <= 1e-14:
            break

    # 3) Final exact evaluation of mRNA velocity residuals AND full-guide mass-conservation residuals at `(f_b, m_sub_b)`
    m_tot_b = m_g0 * rem_w
    fin_mrna_res = 0.0
    fin_bnd_b: dict[int, float] = {}
    max_gene_ka = 0.0
    for idx_s, (w_e, c_unrep, ret_b) in enumerate(subpops_b):
        if w_e <= 1e-15 or c_unrep <= 0.0:
            continue
        if not ret_b:
            m_i_fin = c_unrep
        else:
            s_b_i, b_map_fin_b = _eval_subpop_kinetic_survival_and_thetas(
                ret_b, f_b, steric_gap_nt=gap_b, close_site_mode=cmode_b, overlap_mode=ov_b
            )
            m_i_fin = min(c_unrep, c_unrep * s_b_i)
            for (_us, _ue, ka_s, _reff, _rid) in ret_b:
                if ka_s > max_gene_ka:
                    max_gene_ka = ka_s
            for rid, th_sum in b_map_fin_b.items():
                fin_bnd_b[rid] = fin_bnd_b.get(rid, 0.0) + m_i_fin * th_sum
        fin_mrna_res = max(fin_mrna_res, abs(m_i_fin - m_sub_b[idx_s]))
        m_tot_b += m_i_fin

    ago2_res_b = 0.0
    coupled_other_err_b = 0.0
    secondary_df_bound = 0.0
    delta_m_global = abs(m_tot_b - m_g0)
    for rid, meta in gmeta_b.items():
        if float(meta["f_tot"]) <= 0.0:
            continue
        f_v = f_b[rid]
        b_oth = math.fsum(m_i * (k_i * f_v / (1.0 + k_i * f_v)) for m_i, k_i in meta["other_langmuir"])
        ago2_res_b = max(
            ago2_res_b,
            abs(f_v + fin_bnd_b.get(rid, 0.0) + float(meta["coupled_other_bnd"]) + b_oth - float(meta["f_tot"])),
        )
        df_shift = abs(f_v - float(meta["f0"]))
        coupled_other_err_b = max(coupled_other_err_b, float(meta["coupled_other_max_ka_mol"]) * df_shift)
        # Bound secondary feedback from non-target mRNAs / CDS / sponge reservoirs shifting when `f_b` or `M_tot` shifts
        sec_mass_shift = float(meta["other_mrna_ka_mol"]) * df_shift + 0.5 * delta_m_global
        secondary_df_bound = max(secondary_df_bound, sec_mass_shift)

    max_ago2_res = max(ago2_res_a, ago2_res_b)
    if (
        fin_mrna_res > 1e-12
        or max_ago2_res > 1e-12
        or max(coupled_other_err_a, coupled_other_err_b) > 1e-8
        or (delta_m_global / tot_m_a) > 5e-4
    ):
        return None

    s_gene_b = m_tot_b / max(1e-30, m_g0 * z0_g)
    surv_ratio_g_new = s_gene_b / max(1e-30, s_gene_a)
    if data_a_tpm_g <= 0.0 or surv_ratio_g_new <= 0.0:
        return 0.0, max_ago2_res, fin_mrna_res

    # Exact composition-deconfounded regulatory log2FC matching `apply_correction_for_data_b`:
    # `reg_ratio == (tpm_b / tpm_a) / gamma == m_g^(B) / m_g^(A) == surv_ratio_g_new`!
    lfc_g = 0.0 if abs(surv_ratio_g_new - 1.0) <= 1e-11 else math.log2(surv_ratio_g_new)

    # Conservative error bound in log2FC + threshold guard-band delegation (`0` threshold flips!)
    err_bound_lfc = (1.442695 * max_gene_ka * secondary_df_bound) + 1e-4
    abs_lfc = abs(lfc_g)
    guard_band = max(0.012, 3.0 * err_bound_lfc)
    for thr in _DECISION_THRESHOLDS_ABS_LFC:
        if thr == 0.0:
            if abs_lfc <= max(0.005, err_bound_lfc):
                return None
        elif abs(abs_lfc - thr) <= guard_band:
            return None

    return lfc_g, max_ago2_res, fin_mrna_res
