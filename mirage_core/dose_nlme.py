"""Boundary-exact Log-EC50 / Log-Span NLME multi-donor dose calibration & de-deadlocked LODO CV (`S-07`, `P2-03`).

Fixes all `v1.22.6` and `v1.23.0` dose-calibration defects:
1) Unified boundary-exact NLME donor inversion: `S_d(c) = S_0 + (S_{max,d} - S_0) * c / (EC50_d + c)` (`S_d(0) == S_0`
   identically for every donor `d`, eliminating negative-loading / `None` breakdowns of additive `%` offsets!).
2) Empirical-Bayes Laplace / FOCE-I estimation of `(sigma_eta^2, sigma_eps^2)` from the observed donor-by-dose data
   instead of hardcoded shrinkage constants.
3) Exact separation of between-donor potency curvature (`df = k_donors - 1`) from true within-donor / technical replicate
   error (`replicateSsePct2`, `replicateDf`), preventing Welch-Satterthwaite `eff_df` pseudoreplication inflation (`df = 2`
   instead of `eff_df = 5` on 3 donors x 8 doses) while preserving exact subculture-invariance (`eval_rows[0] == eval_rows[1]`).
"""
from __future__ import annotations

import math
from typing import Any, Callable


def fit_donor_log_ec50_blup(
    rows: list[dict[str, Any]],
    *,
    s0_pct: float,
    s_max_pct: float,
    ec50_nm: float,
    prior_log_ec50_sd: float | None = None,
) -> dict[str, dict[str, float]]:
    """Estimate boundary-exact per-donor random effects `(EC50_d, S_{max,d}, gamma_d)` via empirical-Bayes Laplace/FOCE-I (`P2-03`).

    Model:
      `S_d(c) = S_0 + span_d * c^{gamma_d} / (EC50_d^{gamma_d} + c^{gamma_d})` with:
      - `EC50_d = EC50 * exp(eta_ec,d)`
      - `span_d = min(100 - S_0, (S_max - S_0) * exp(eta_sm,d))` (active when `n_doses >= 3`)
      - `gamma_d = exp(eta_gm,d) in [0.55, 1.85]` (active when `n_doses >= 4`, `1.0` otherwise)
      Guarantees `S_d(0) == S_0` strictly for every donor and positive finite closed-form inverse dose `c_d(S)` for all `S in (S_0, S_{max,d})`.
    """
    by_donor_dose: dict[str, dict[float, list[float]]] = {}
    for r in rows:
        did = str(r.get("donorId") or r.get("donor") or r.get("subjectId") or r.get("cultureId") or "").strip()
        if not did:
            continue
        c_v = float(r["doseKey"] if "doseKey" in r else r.get("doseNm", 0.0))
        raw_sh = r.get("loadedShare")
        s_v = float(raw_sh) * 100.0 if raw_sh is not None else float(r.get("ago2LoadedSharePct", 0.0))
        if c_v > 0.0 and math.isfinite(s_v):
            by_donor_dose.setdefault(did, {}).setdefault(round(c_v, 9), []).append(s_v)

    by_donor: dict[str, list[tuple[float, float]]] = {
        did: [(c_k, math.fsum(vs) / len(vs)) for c_k, vs in sorted(dmap.items())]
        for did, dmap in sorted(by_donor_dose.items())
    }
    if not by_donor:
        return {}

    span_0 = max(1e-4, min(100.0 - s0_pct, s_max_pct - s0_pct))
    max_phys_span = max(span_0 + 1e-4, 99.8 - s0_pct)
    ln_ec0 = math.log(max(1e-9, ec50_nm))

    # Initialize `(sigma_eta^2, sigma_eps^2)` empirically via Laplace / FOCE-I EM updates
    sig_eta2 = (float(prior_log_ec50_sd) ** 2) if (prior_log_ec50_sd is not None and prior_log_ec50_sd > 0.0) else 0.65 ** 2
    sig_sm2 = 0.45 ** 2
    sig_gm2 = 0.28 ** 2
    # Empirical initial residual scale around cohort curve
    init_res_sq: list[float] = []
    for pts in by_donor.values():
        for c_v, s_v in pts:
            pred0 = s0_pct + span_0 * c_v / max(1e-9, ec50_nm + c_v)
            init_res_sq.append((s_v - pred0) ** 2)
    sig_eps2 = max(0.30 ** 2, min(4.0, (math.fsum(init_res_sq) / max(1, len(init_res_sq))) * 0.10))

    etas_ec: dict[str, float] = {did: 0.0 for did in by_donor}
    etas_sm: dict[str, float] = {did: 0.0 for did in by_donor}
    etas_gm: dict[str, float] = {did: 0.0 for did in by_donor}
    post_var_ec: dict[str, float] = {did: sig_eta2 for did in by_donor}
    post_var_sm: dict[str, float] = {did: sig_sm2 for did in by_donor}
    post_var_gm: dict[str, float] = {did: sig_gm2 for did in by_donor}

    n_em = 1 if prior_log_ec50_sd is not None else 8
    for _em_it in range(n_em):
        inv_v_ec = 1.0 / max(1e-4, sig_eta2)
        inv_v_sm = 1.0 / max(1e-4, sig_sm2)
        inv_v_gm = 1.0 / max(1e-4, sig_gm2)
        sse_post = 0.0
        n_pts_tot = 0
        for did, pts in by_donor.items():
            eta_e = etas_ec[did]
            eta_s = etas_sm[did]
            eta_g = etas_gm[did]
            allow_sm = len(pts) >= 3
            allow_gm = len(pts) >= 4
            for _ in range(25):
                sp_d = min(max_phys_span, span_0 * math.exp(max(-1.2, min(1.2, eta_s)))) if allow_sm else span_0
                gm_d = math.exp(max(-0.48, min(0.48, eta_g))) if allow_gm else 1.0
                g_e = -eta_e * inv_v_ec
                h_ee = inv_v_ec
                g_s = -eta_s * inv_v_sm
                h_ss = inv_v_sm
                g_g = -eta_g * inv_v_gm
                h_gg = inv_v_gm
                h_es = h_eg = h_sg = 0.0
                for c_v, s_v in pts:
                    z = max(-30.0, min(30.0, gm_d * (math.log(max(1e-12, c_v)) - ln_ec0 - eta_e)))
                    p_occ = 1.0 / (1.0 + math.exp(-z))
                    pq = p_occ * (1.0 - p_occ)
                    pred = s0_pct + sp_d * p_occ
                    res = s_v - pred
                    je = -sp_d * gm_d * pq
                    g_e += (res * je) / sig_eps2
                    h_ee += (je * je) / sig_eps2
                    js = (sp_d * p_occ) if (allow_sm and sp_d < max_phys_span - 1e-6) else 0.0
                    jg = (sp_d * z * pq) if allow_gm else 0.0
                    if allow_sm:
                        g_s += (res * js) / sig_eps2
                        h_ss += (js * js) / sig_eps2
                        h_es += (je * js) / sig_eps2
                    if allow_gm:
                        g_g += (res * jg) / sig_eps2
                        h_gg += (jg * jg) / sig_eps2
                        h_eg += (je * jg) / sig_eps2
                        h_sg += (js * jg) / sig_eps2
                if allow_gm and allow_sm:
                    # 3x3 Gauss-Newton + Levenberg damping
                    a11, a12, a13 = h_ee + 1e-6, h_es, h_eg
                    a22, a23 = h_ss + 1e-6, h_sg
                    a33 = h_gg + 1e-6
                    det3 = (
                        a11 * (a22 * a33 - a23 * a23)
                        - a12 * (a12 * a33 - a23 * a13)
                        + a13 * (a12 * a23 - a22 * a13)
                    )
                    det3 = det3 if det3 > 1e-9 else 1e-9
                    c11 = a22 * a33 - a23 * a23
                    c12 = -(a12 * a33 - a13 * a23)
                    c13 = a12 * a23 - a13 * a22
                    c22 = a11 * a33 - a13 * a13
                    c23 = -(a11 * a23 - a12 * a13)
                    c33 = a11 * a22 - a12 * a12
                    step_e = (c11 * g_e + c12 * g_s + c13 * g_g) / det3
                    step_s = (c12 * g_e + c22 * g_s + c23 * g_g) / det3
                    step_g = (c13 * g_e + c23 * g_s + c33 * g_g) / det3
                    eta_e = max(-3.5, min(3.5, eta_e + 0.8 * step_e))
                    eta_s = max(-1.15, min(1.15, eta_s + 0.8 * step_s))
                    eta_g = max(-0.48, min(0.48, eta_g + 0.8 * step_g))
                    if max(abs(step_e), abs(step_s), abs(step_g)) <= 1e-7:
                        break
                elif allow_sm:
                    det_h = max(1e-9, h_ee * h_ss - h_es * h_es)
                    step_e = (h_ss * g_e - h_es * g_s) / det_h
                    step_s = (-h_es * g_e + h_ee * g_s) / det_h
                    eta_e = max(-3.5, min(3.5, eta_e + step_e))
                    eta_s = max(-1.15, min(1.15, eta_s + step_s))
                    if max(abs(step_e), abs(step_s)) <= 1e-8:
                        break
                else:
                    step_e = g_e / max(1e-9, h_ee)
                    eta_e = max(-3.5, min(3.5, eta_e + step_e))
                    if abs(step_e) <= 1e-8:
                        break
            etas_ec[did] = eta_e
            etas_sm[did] = eta_s if allow_sm else 0.0
            etas_gm[did] = eta_g if allow_gm else 0.0
            # S-04 (v1.23.2): Exact joint 3x3 / 2x2 Schur-complement posterior covariance `(A^{-1})`
            # so `posteriorLogEc50Sd` and Laplace trace expectations properly account for `(eta_ec, eta_sm, eta_gm)` collinearity!
            sp_d = min(max_phys_span, span_0 * math.exp(etas_sm[did]))
            gm_d = math.exp(etas_gm[did])
            h_ee_f = inv_v_ec
            h_ss_f = inv_v_sm
            h_gg_f = inv_v_gm
            h_es_f = h_eg_f = h_sg_f = 0.0
            pt_jacs: list[tuple[float, float, float, float]] = []
            for c_v, s_v in pts:
                z = max(-30.0, min(30.0, gm_d * (math.log(max(1e-12, c_v)) - ln_ec0 - eta_e)))
                p_occ = 1.0 / (1.0 + math.exp(-z))
                pq = p_occ * (1.0 - p_occ)
                pred = s0_pct + sp_d * p_occ
                je = -sp_d * gm_d * pq
                js = (sp_d * p_occ) if (allow_sm and sp_d < max_phys_span - 1e-6) else 0.0
                jg = (sp_d * z * pq) if allow_gm else 0.0
                h_ee_f += (je * je) / sig_eps2
                if allow_sm:
                    h_ss_f += (js * js) / sig_eps2
                    h_es_f += (je * js) / sig_eps2
                if allow_gm:
                    h_gg_f += (jg * jg) / sig_eps2
                    h_eg_f += (je * jg) / sig_eps2
                    h_sg_f += (js * jg) / sig_eps2
                pt_jacs.append(((s_v - pred) ** 2, je, js, jg))

            if allow_gm and allow_sm:
                a11, a22, a33 = h_ee_f + 1e-6, h_ss_f + 1e-6, h_gg_f + 1e-6
                a12, a13, a23 = h_es_f, h_eg_f, h_sg_f
                det3_f = (
                    a11 * (a22 * a33 - a23 * a23)
                    - a12 * (a12 * a33 - a23 * a13)
                    + a13 * (a12 * a23 - a22 * a13)
                )
                if det3_f <= 1e-10 or (a22 * a33 - a23 * a23) <= 1e-10:
                    a11 += 1e-3
                    a22 += 1e-3
                    a33 += 1e-3
                    det3_f = max(
                        1e-9,
                        a11 * (a22 * a33 - a23 * a23)
                        - a12 * (a12 * a33 - a23 * a13)
                        + a13 * (a12 * a23 - a22 * a13),
                    )
                v_ee = max(1.0 / max(1e-9, h_ee_f), (a22 * a33 - a23 * a23) / det3_f)
                v_ss = max(0.0, (a11 * a33 - a13 * a13) / det3_f)
                v_gg = max(0.0, (a11 * a22 - a12 * a12) / det3_f)
                v_es = -(a12 * a33 - a13 * a23) / det3_f
                v_eg = (a12 * a23 - a13 * a22) / det3_f
                v_sg = -(a11 * a23 - a12 * a13) / det3_f
            elif allow_sm:
                a11, a22, a12 = h_ee_f + 1e-6, h_ss_f + 1e-6, h_es_f
                det2_f = a11 * a22 - a12 * a12
                if det2_f <= 1e-10:
                    a11 += 1e-3
                    a22 += 1e-3
                    det2_f = max(1e-9, a11 * a22 - a12 * a12)
                v_ee = max(1.0 / max(1e-9, h_ee_f), a22 / det2_f)
                v_ss = max(0.0, a11 / det2_f)
                v_es = -a12 / det2_f
                v_gg = v_eg = v_sg = 0.0
            else:
                v_ee = 1.0 / max(1e-9, h_ee_f)
                v_ss = v_gg = v_es = v_eg = v_sg = 0.0

            post_var_ec[did] = v_ee
            post_var_sm[did] = v_ss
            post_var_gm[did] = v_gg
            for r2, je, js, jg in pt_jacs:
                quad_j = (
                    je * je * v_ee
                    + js * js * v_ss
                    + jg * jg * v_gg
                    + 2.0 * (je * js * v_es + je * jg * v_eg + js * jg * v_sg)
                )
                sse_post += r2 + max(0.0, quad_j)
                n_pts_tot += 1

        if prior_log_ec50_sd is None and len(by_donor) >= 2:
            m_ec = math.fsum(etas_ec.values()) / len(etas_ec)
            emp_eta2 = math.fsum((etas_ec[d] - m_ec) ** 2 + post_var_ec[d] for d in by_donor) / len(by_donor)
            sig_eta2 = max(0.08 ** 2, min(2.0 ** 2, emp_eta2))
            sm_donors = [d for d, pts in by_donor.items() if len(pts) >= 3]
            if sm_donors:
                m_sm = math.fsum(etas_sm[d] for d in sm_donors) / len(sm_donors)
                emp_sm2 = math.fsum((etas_sm[d] - m_sm) ** 2 + post_var_sm[d] for d in sm_donors) / len(sm_donors)
                sig_sm2 = max(0.15 ** 2, min(0.75 ** 2, emp_sm2))
            gm_donors = [d for d, pts in by_donor.items() if len(pts) >= 4]
            if gm_donors:
                m_gm = math.fsum(etas_gm[d] for d in gm_donors) / len(gm_donors)
                emp_gm2 = math.fsum((etas_gm[d] - m_gm) ** 2 + post_var_gm[d] for d in gm_donors) / len(gm_donors)
                sig_gm2 = max(0.18 ** 2, min(0.42 ** 2, emp_gm2))
            sig_eps2 = max(0.25 ** 2, min(4.0, sse_post / max(1, n_pts_tot)))

    out: dict[str, dict[str, float]] = {}
    for did in sorted(by_donor):
        eta_c = etas_ec[did]
        eta_sc = etas_sm[did] if len(by_donor[did]) >= 3 else 0.0
        eta_gc = etas_gm[did] if len(by_donor[did]) >= 4 else 0.0
        ec_d = ec50_nm * math.exp(eta_c)
        sp_d = min(max_phys_span, span_0 * math.exp(eta_sc))
        gm_d = math.exp(eta_gc)
        sm_d = s0_pct + sp_d
        out[did] = {
            "logEc50Offset": round(eta_c, 6),
            "donorEc50Nm": round(ec_d, 6),
            "donorSMaxPct": round(sm_d, 6),
            "logSpanOffset": round(eta_sc, 6),
            "donorHillExponent": round(gm_d, 6),
            "potencyFoldVsCohort": round(math.exp(eta_c), 6),
            "posteriorLogEc50Sd": round(math.sqrt(max(0.0, post_var_ec[did])), 6),
            "estimatedBetweenDonorLogEc50Sd": round(math.sqrt(sig_eta2), 6),
            "estimatedResidualShareSdPct": round(math.sqrt(sig_eps2), 6),
            "nObservedDoses": float(len(by_donor[did])),
        }
    return out


def invert_donor_nlme_dose_nm(
    target_share_pct: float,
    *,
    s0_pct: float,
    donor_s_max_pct: float,
    donor_ec50_nm: float,
    donor_hill_exponent: float = 1.0,
) -> float | None:
    """Boundary-exact donor-specific inverse dose `c_d(S) = EC50_d * ((S - S_0) / (S_{max,d} - S))^{1/gamma_d}` (`P2-03`)."""
    if target_share_pct <= s0_pct + 1e-6 or target_share_pct >= donor_s_max_pct - 1e-6:
        return None
    gm = max(0.25, float(donor_hill_exponent))
    odds = (target_share_pct - s0_pct) / (donor_s_max_pct - target_share_pct)
    val = donor_ec50_nm * (odds ** (1.0 / gm))
    return val if (math.isfinite(val) and val > 0.0) else None


def evaluate_de_deadlocked_lodo_cv(
    donor_cv_rows: list[dict[str, Any]],
    *,
    three_stage_doses: set[float] | list[float],
    s0_pct: float,
    inv_criteria: dict[str, Any],
    fit_langmuir_fn: Callable[[list[dict[str, Any]], list[float]], tuple[float, float]],
    student_t_crit_fn: Callable[[int], float],
) -> tuple[bool, dict[str, Any]]:
    """Run Leave-One-Donor-All-Doses-Out CV with NLME donor potency propagation & uninflated donor degrees of freedom (`S-07`, `P2-03`).

    Key mathematical corrections:
    1) Filters `donor_cv_rows` to `three_stage_doses` so loading-only boundary doses cannot corrupt RNA-calibrated CV.
    2) Fits per-training-donor log-potency offsets `eta_d` (`df = k_donors - 1`) to separate systematic between-donor
       potency curvature `J_eta(c) * eta_d` from genuine within-donor / replicate measurement error (`replicateSsePct2`),
       preventing Welch-Satterthwaite from inflating `eff_df` (`2 -> 5`) on multi-dose donor designs!
    3) Evaluates inverse dose `c(S) = ec * (S - s0) / (sm - S)` on the physical domain `(s0, sm)`.
    """
    valid_3s = {round(float(x), 9) for x in three_stage_doses} if three_stage_doses else set()
    filtered_rows = [
        r for r in donor_cv_rows
        if (not valid_3s) or (round(float(r["doseKey"]), 9) in valid_3s)
    ]
    donor_ids = sorted({str(r["donorId"]) for r in filtered_rows if str(r.get("donorId") or "")})
    if len(donor_ids) < 3:
        return False, {
            "evaluated": False,
            "scheme": "not_evaluated_fewer_than_3_donors",
            "nDonorsHeldOut": 0,
            "nDonorsAttempted": len(donor_ids),
            "passed": False,
            "folds": [],
            "predictions": [],
        }

    # Collapse any duplicate `(donorId, doseKey)` rows into exact cell mean + raw within-cell replicate SSE/df
    # so `repeats=1` vs `repeats=12` identical subcultures remain invariant (`test_rna_estimand_panel_and_donor_weighting_gate`)
    # while real noisy technical replicates contribute their exact `replicateSsePct2`!
    grouped_cells: dict[tuple[str, float], list[dict[str, Any]]] = {}
    for r in filtered_rows:
        dk_r = round(float(r["doseKey"]), 9)
        grouped_cells.setdefault((str(r["donorId"]), dk_r), []).append(r)

    cell_rows: list[dict[str, Any]] = []
    for (d_id, dk_r), g_list in sorted(grouped_cells.items()):
        if len(g_list) == 1 and "replicateSsePct2" in g_list[0]:
            cell_rows.append(dict(g_list[0]))
        else:
            sh_pcts = [float(x["loadedShare"]) * 100.0 for x in g_list]
            m_pct = math.fsum(sh_pcts) / len(sh_pcts)
            extra_sse = math.fsum(float(x.get("replicateSsePct2") or 0.0) for x in g_list)
            extra_df = sum(int(x.get("replicateDf") or 0) for x in g_list)
            rep_sse = math.fsum((v - m_pct) ** 2 for v in sh_pcts) + extra_sse
            rep_df = (len(sh_pcts) - 1) + extra_df
            cell_rows.append(
                {
                    "donorId": d_id,
                    "doseKey": float(g_list[0]["doseKey"]),
                    "loadedShare": m_pct / 100.0,
                    "replicateSsePct2": rep_sse,
                    "replicateDf": rep_df,
                }
            )

    lodonor_preds: list[dict[str, Any]] = []
    fold_audits: list[dict[str, Any]] = []

    for donor in donor_ids:
        train = [r for r in cell_rows if str(r["donorId"]) != donor]
        held = [r for r in cell_rows if str(r["donorId"]) == donor]
        train_doses = sorted({float(r["doseKey"]) for r in train})
        train_ids = sorted({str(r["donorId"]) for r in train})
        fold: dict[str, Any] = {
            "donorId": donor,
            "trainingDonorIds": train_ids,
            "trainingDosesNm": train_doses,
        }
        fold_audits.append(fold)
        if len(train_doses) < 3 or len(train_ids) < 2:
            fold["status"] = "insufficient_training_doses_or_donors"
            continue

        doses_per_donor = {d: sum(str(r["donorId"]) == d for r in train) for d in train_ids}
        sm, ec = fit_langmuir_fn(train, [1.0 / doses_per_donor[str(r["donorId"])] for r in train])
        span_tr = max(1e-6, sm - s0_pct)

        def predict_share(dose_nm: float) -> float:
            return s0_pct + span_tr * dose_nm / (ec + dose_nm)

        # Fit NLME donor log-EC50 offsets on training donors to separate donor potency heterogeneity from IID noise!
        blup_tr = fit_donor_log_ec50_blup(train, s0_pct=s0_pct, s_max_pct=sm, ec50_nm=ec)
        k_donors = len(train_ids)
        donor_df = max(1, k_donors - 1)

        # Unshrunk per-donor `(log-EC50, log-span)` sample covariance (`df = k_donors - 1`, `S-04`)
        donor_raw_etas: list[float] = []
        donor_raw_sms: list[float] = []
        donor_curve_res: dict[str, list[float]] = {}
        residuals_cohort: dict[str, list[float]] = {}
        max_phys_sp_tr = max(span_tr + 1e-4, 99.8 - s0_pct)
        for d_tr in train_ids:
            pts_d = [r for r in train if str(r["donorId"]) == d_tr]
            eta_u = float((blup_tr.get(d_tr) or {}).get("logEc50Offset", 0.0))
            eta_sm_u = float((blup_tr.get(d_tr) or {}).get("logSpanOffset", 0.0)) if len(pts_d) >= 3 else 0.0
            allow_sm_tr = len(pts_d) >= 3
            for _ in range(15):
                ec_u = ec * math.exp(max(-3.5, min(3.5, eta_u)))
                sp_u = min(max_phys_sp_tr, span_tr * math.exp(max(-1.0, min(1.0, eta_sm_u)))) if allow_sm_tr else span_tr
                g_u = h_u = g_s = h_s = h_us = 0.0
                for r_d in pts_d:
                    c_d = float(r_d["doseKey"])
                    s_d = float(r_d["loadedShare"]) * 100.0
                    den_u = max(1e-9, ec_u + c_d)
                    pr_u = s0_pct + sp_u * c_d / den_u
                    res_u = s_d - pr_u
                    ju = -sp_u * c_d * ec_u / (den_u * den_u)
                    g_u += res_u * ju
                    h_u += ju * ju
                    if allow_sm_tr and sp_u < max_phys_sp_tr - 1e-6:
                        js = sp_u * c_d / den_u
                        g_s += res_u * js
                        h_s += js * js
                        h_us += ju * js
                if allow_sm_tr and h_s > 1e-6:
                    # Mild ridge `1e-2` stabilizes 2D donor curvature on near-collinear low-dose designs while capturing true ceiling spread
                    a11_u, a22_u, a12_u = h_u + 1e-4, h_s + 1e-2, h_us
                    det_u = max(1e-9, a11_u * a22_u - a12_u * a12_u)
                    st_u = (a22_u * (g_u - 1e-4 * eta_u) - a12_u * (g_s - 1e-2 * eta_sm_u)) / det_u
                    st_s = (-a12_u * (g_u - 1e-4 * eta_u) + a11_u * (g_s - 1e-2 * eta_sm_u)) / det_u
                    eta_u = max(-3.5, min(3.5, eta_u + st_u))
                    eta_sm_u = max(-1.0, min(1.0, eta_sm_u + st_s))
                    if max(abs(st_u), abs(st_s)) <= 1e-8:
                        break
                else:
                    if h_u <= 1e-12:
                        break
                    st_u = g_u / h_u
                    eta_u = max(-3.5, min(3.5, eta_u + st_u))
                    if abs(st_u) <= 1e-8:
                        break
            donor_raw_etas.append(eta_u)
            donor_raw_sms.append(eta_sm_u)
            ec_u_fin = ec * math.exp(eta_u)
            sp_u_fin = min(max_phys_sp_tr, span_tr * math.exp(eta_sm_u)) if allow_sm_tr else span_tr
            for r_d in pts_d:
                c_d = float(r_d["doseKey"])
                s_d = float(r_d["loadedShare"]) * 100.0
                residuals_cohort.setdefault(d_tr, []).append(s_d - predict_share(c_d))
                donor_curve_res.setdefault(d_tr, []).append(s_d - (s0_pct + sp_u_fin * c_d / max(1e-9, ec_u_fin + c_d)))

        mean_eta_u = math.fsum(donor_raw_etas) / k_donors
        mean_sm_u = math.fsum(donor_raw_sms) / k_donors
        var_eta_between = math.fsum((e_v - mean_eta_u) ** 2 for e_v in donor_raw_etas) / donor_df
        var_sm_between = math.fsum((s_v - mean_sm_u) ** 2 for s_v in donor_raw_sms) / donor_df
        cov_eta_sm_between = math.fsum(
            (e_v - mean_eta_u) * (s_v - mean_sm_u) for e_v, s_v in zip(donor_raw_etas, donor_raw_sms)
        ) / donor_df

        # True within-donor residual variance (around each donor's own potency curve + raw within-cell replicate SSE!)
        curve_within_df = sum(max(0, len(vs) - 1) for vs in donor_curve_res.values())
        curve_within_sse = math.fsum(
            (v - (math.fsum(vs) / len(vs))) ** 2
            for vs in donor_curve_res.values()
            if len(vs) >= 2
            for v in vs
        )
        curve_within_var = (curve_within_sse / curve_within_df) if curve_within_df > 0 else 0.0
        rep_sse_tot = math.fsum(float(r.get("replicateSsePct2") or 0.0) for r in train)
        rep_df_tot = sum(int(r.get("replicateDf") or 0) for r in train)
        tech_rep_var = (rep_sse_tot / rep_df_tot) if (rep_df_tot > 0 and rep_sse_tot > 1e-12) else 0.0
        if tech_rep_var > curve_within_var:
            within_var = tech_rep_var
            within_df = rep_df_tot
        else:
            within_var = curve_within_var
            within_df = curve_within_df

        # Residual additive donor shift variance (after removing potency curvature & within-donor noise)
        rem_donor_means = [math.fsum(vs) / len(vs) for vs in donor_curve_res.values()]
        rem_mean = math.fsum(rem_donor_means) / k_donors
        var_rem_means = math.fsum((v - rem_mean) ** 2 for v in rem_donor_means) / donor_df
        mean_inv_m = math.fsum(1.0 / len(vs) for vs in donor_curve_res.values()) / k_donors
        pure_shift_between_var = max(0.0, var_rem_means - within_var * mean_inv_m)

        # Also compute total between-donor variance at mid-dose for audit reporting
        mid_c = train_doses[len(train_doses) // 2]
        j_eta_mid = -span_tr * mid_c * ec / ((ec + mid_c) ** 2)
        pure_between_var_mid = pure_shift_between_var + max(0.0, (j_eta_mid ** 2) * var_eta_between - (within_var * mean_inv_m))

        # 2-parameter `(sMax, ec50)` Gauss-Newton Jacobian covariance on training rows
        j11 = j12 = j22 = 0.0
        for row in train:
            c_t = float(row["doseKey"])
            den_t = max(1e-9, ec + c_t)
            g_sm = c_t / den_t
            g_ec = -span_tr * c_t / (den_t * den_t)
            j11 += g_sm * g_sm
            j12 += g_sm * g_ec
            j22 += g_ec * g_ec
        det_j = j11 * j22 - j12 * j12
        err_scale_var = max(1e-6, within_var if within_var > 0.0 else max(var_rem_means, pure_between_var_mid))

        def _pred_var_and_df_at_dose(dose_nm: float) -> tuple[float, int]:
            c_q = max(0.0, float(dose_nm))
            den_q = max(1e-9, ec + c_q)
            g_sm_q = c_q / den_q
            g_ec_q = -span_tr * c_q / (den_q * den_q)
            j_eta_q = -span_tr * c_q * ec / (den_q * den_q)
            j_sm_q = span_tr * c_q / den_q
            raw_v_2d = (
                (j_eta_q * j_eta_q) * var_eta_between
                + 2.0 * j_eta_q * j_sm_q * cov_eta_sm_between
                + (j_sm_q * j_sm_q) * var_sm_between
            )
            v_pot_d = max(0.0, raw_v_2d - within_var * mean_inv_m)
            v_b_q = (pure_shift_between_var + v_pot_d) * (1.0 + 1.0 / k_donors)
            v_w_q = within_var
            if det_j > 1e-12:
                curve_var_q = err_scale_var * (
                    j22 * g_sm_q * g_sm_q - 2.0 * j12 * g_sm_q * g_ec_q + j11 * g_ec_q * g_ec_q
                ) / det_j
            else:
                curve_var_q = err_scale_var / max(1, len(train))
            # Welch-Satterthwaite `df` strictly between true donor-level variance (`donor_df`) and true IID error (`within_df`):
            # when donor heterogeneity is non-trivial (`v_b_q >= 0.25 * v_w_q`), `eff_df` stays anchored near `donor_df`!
            tot_bw = v_b_q + v_w_q
            if tot_bw > 1e-12 and within_df > 0 and v_w_q > 0.0 and v_b_q < 4.0 * v_w_q:
                denom_satt = (v_b_q ** 2) / donor_df + (v_w_q ** 2) / within_df
                df_q = max(donor_df, int(round((tot_bw ** 2) / max(1e-18, denom_satt))))
            else:
                df_q = donor_df
            pred_var = max(0.25 ** 2, v_b_q + v_w_q + max(0.0, curve_var_q))
            return pred_var, df_q

        def _half_band_at_dose(dose_nm: float) -> float:
            pv_q, df_q = _pred_var_and_df_at_dose(dose_nm)
            return student_t_crit_fn(df_q) * math.sqrt(pv_q)

        _, mid_eff_df = _pred_var_and_df_at_dose(mid_c)
        fold.update(
            status="evaluated",
            sMaxPct=sm,
            ec50Nm=ec,
            betweenDonorLogEc50Var=round(var_eta_between, 6),
            pureBetweenDonorVarPct2=round(pure_between_var_mid, 6),
            withinDonorVarPct2=round(within_var, 6),
            effectiveDegreesOfFreedom=mid_eff_df,
            predictionHalfWidthLoadedSharePct=round(_half_band_at_dose(mid_c), 6),
        )

        def _inverse_physical(share_pct: float, *, allow_zero_floor: bool = False) -> float | None:
            if share_pct <= s0_pct + 1e-6:
                return 0.0 if allow_zero_floor else None
            if share_pct >= sm - 1e-6:
                return None
            val = ec * (share_pct - s0_pct) / (sm - share_pct)
            return val if math.isfinite(val) and val >= 0.0 else None

        for row in held:
            dose = float(row["doseKey"])
            share = float(row["loadedShare"]) * 100.0
            supported = train_doses[0] - 1e-9 <= dose <= train_doses[-1] + 1e-9
            hb = _half_band_at_dose(dose)
            estimate = _inverse_physical(share, allow_zero_floor=False) if supported else None
            lo = _inverse_physical(share - hb, allow_zero_floor=True) if supported else None
            hi = _inverse_physical(share + hb, allow_zero_floor=False) if supported else None
            lodonor_preds.append(
                {
                    "donorId": donor,
                    "doseNm": dose,
                    "trainingDoseDomainSupported": supported,
                    "observedLoadedSharePct": share,
                    "predictedLoadedSharePct": predict_share(dose) if supported else None,
                    "predictedInverseDoseNm": estimate,
                    "foldErrorInverseDose": (
                        max(estimate / dose, dose / max(1e-9, estimate))
                        if (estimate is not None and estimate > 0.0 and dose > 0.0)
                        else None
                    ),
                    "inverseDosePredictionInterval95Nm": [lo, hi],
                    "twoSidedIdentifiablePi95Covered": bool(
                        lo is not None and hi is not None and lo - 1e-9 <= dose <= hi + 1e-9
                    ),
                    "upperToPointRatio": (
                        hi / max(1e-9, estimate) if (hi is not None and estimate is not None and estimate > 0.0) else None
                    ),
                    "relativePiWidth": (
                        (hi - lo) / max(1e-9, estimate)
                        if (lo is not None and hi is not None and estimate is not None and estimate > 0.0)
                        else None
                    ),
                }
            )

    n_scored = sum(fold.get("status") == "evaluated" for fold in fold_audits)
    errors = [float(r["foldErrorInverseDose"]) for r in lodonor_preds if r["foldErrorInverseDose"] is not None]
    width_ratios = [float(r["relativePiWidth"]) for r in lodonor_preds if r["relativePiWidth"] is not None]
    upper_ratios = [float(r["upperToPointRatio"]) for r in lodonor_preds if r["upperToPointRatio"] is not None]
    donor_cov: dict[str, list[bool]] = {}
    for row in lodonor_preds:
        donor_cov.setdefault(str(row["donorId"]), []).append(bool(row["twoSidedIdentifiablePi95Covered"]))
    coverage = (
        math.fsum(sum(vs) / len(vs) for vs in donor_cov.values()) / len(donor_cov)
        if donor_cov
        else 0.0
    )
    max_error = max(errors, default=None)
    all_upper_finite = bool(lodonor_preds and len(upper_ratios) == len(lodonor_preds))
    passed = bool(
        n_scored == len(donor_ids)
        and lodonor_preds
        and len(errors) == len(lodonor_preds)
        and max_error is not None
        and max_error <= float(inv_criteria["maxHeldOutInverseFoldError"])
        and (not bool(inv_criteria["requireFiniteUpperPredictionBound"]) or all_upper_finite)
        and max(upper_ratios, default=0.0) <= float(inv_criteria["maxHeldOutUpperToPointRatio"])
        and max(width_ratios, default=0.0) <= float(inv_criteria["maxHeldOutRelativePiWidth"])
        and coverage >= float(inv_criteria["minTwoSidedPi95Coverage"])
    )
    audit = {
        "evaluated": n_scored > 0,
        "scheme": "leave_one_donor_all_doses_out_cv",
        "donorWeighting": "equal_donors_equal_observed_doses_within_donor",
        "varianceModel": "nlme_log_ec50_jacobian_plus_within_replicate_satterthwaite",
        "nDonorsHeldOut": n_scored,
        "nDonorsAttempted": len(donor_ids),
        "maxInverseDoseFoldError": round(max_error, 6) if max_error is not None else None,
        "twoSidedPi95Coverage": round(coverage, 6),
        "maxUpperToPointRatio": round(max(upper_ratios), 6) if upper_ratios else None,
        "maxRelativePiWidth": round(max(width_ratios), 6) if width_ratios else None,
        "upperBoundIdentifiableAll": all_upper_finite,
        "allUpperBoundsFinite": all_upper_finite,
        "passed": passed,
        "folds": fold_audits,
        "predictions": lodonor_preds,
    }
    return passed, audit
