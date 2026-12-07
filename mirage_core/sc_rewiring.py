"""Exact 2^3 Shapley Competition Rewiring Decomposition (SCRD) Across Cell States (`P2-4`, `Proposal B`).

Quantifies WHY an identical miRNA perturbation rewires target responses—including paradoxical Tug-of-War
sign inversions (`D_g` direct repression vs. `C_g` endogenous RISC eviction derepression)—across two single-cell,
spatial, or bulk cell states `A` and `B`:
  - Restricts rewiring inference strictly to co-expressed genes `G_{A cap B}` (`TPM >= min_expressed_tpm` in BOTH states),
    eliminating the unexpressed-gene zero-imputation false-positive bug (`Reviewer B`).
  - Evaluates the exact `2^3 = 8` counterfactual equilibrium cube over:
      `M`: Endogenous competing miRNome composition
      `T`: Background mRNA sponge transcriptome pool
      `R`: Effective intracellular `AGO2:mRNA` stoichiometry ratio `rho` (Empirical-Bayes smoothed)
  - Computes closed-form Shapley attributions `phi_g^(M) + phi_g^(T) + phi_g^(R) == f_g(theta_B) - f_g(theta_A)`
    (exact zero additivity residual!), pairwise Shapley synergy interactions `I_g^(M,T), I_g^(M,R), I_g^(T,R)`,
    barycentric ternary coordinates, and a CSP-strict standalone SVG visualization (`render_cell_state_rewiring_svg`).
"""
from __future__ import annotations

import html
import math
from pathlib import Path
from typing import Any

from mirage_core import MODEL_VERSION
from mirage_core.pipeline import estimate_effects, solve_equilibrium
from mirage_core.presets import DEFAULT_CANONICAL_PRESET_ID, resolve_preset_options


def compute_empirical_bayes_ago2_stoichiometry(
    rna_tpm_by_state: dict[str, dict[str, float]],
    *,
    base_stoichiometry_ratio: float = 0.048,
    prior_strength_kappa: float = 0.25,
) -> dict[str, float]:
    """Smooth Empirical-Bayes shrinkage estimator of per-state `stoichiometryRatio` eliminating the `score == 0` jump (`Reviewer B`)."""
    raw_scores: dict[str, float] = {}
    for st, tpm_d in rna_tpm_by_state.items():
        sc = (
            max(0.0, float(tpm_d.get("AGO2", 0.0) or 0.0))
            + 0.4 * max(0.0, float(tpm_d.get("AGO1", 0.0) or 0.0))
            + 0.3 * max(0.0, float(tpm_d.get("TNRC6A", 0.0) or 0.0))
        )
        raw_scores[st] = sc
    pos_vals = sorted(v for v in raw_scores.values() if v > 0.0)
    ref_med = pos_vals[len(pos_vals) // 2] if pos_vals else 0.0
    if ref_med <= 0.0:
        return {st: round(float(base_stoichiometry_ratio), 6) for st in rna_tpm_by_state}
    kap = max(0.05, float(prior_strength_kappa))
    out: dict[str, float] = {}
    for st, sc in raw_scores.items():
        # Continuous monotone shrinkage: at `sc == 0`, shrinks smoothly to `kap / (1 + kap)` (clamped >= 0.35), NEVER jumping to 1.0!
        rel = (sc + kap * ref_med) / ((1.0 + kap) * ref_med)
        rel_clamped = max(0.35, min(2.50, rel))
        out[st] = round(float(base_stoichiometry_ratio) * rel_clamped, 6)
    return out


def _eval_counterfactual_corner(
    db_path: Path,
    *,
    mirna_profile: dict[str, float],
    baseline_rna: dict[str, float],
    stoichiometry_ratio: float,
    perturbed_mirna: str,
    effect: str,
    tissue: str,
    condition: str,
    preset: str,
    tf_cascade_mode: str,
) -> dict[str, dict[str, float]]:
    """Solve one vertex of the `2^3` counterfactual equilibrium cube completely in memory (`0` CSV bytes written)."""
    with solve_equilibrium(
        db_path,
        mirna_profile,
        baseline_rna=baseline_rna,
        tissue=tissue,
        condition=condition,
        preset=preset,
        extra_options={
            "stoichiometryRatio": float(stoichiometry_ratio),
            "_skipDiskCsv": True,
        },
    ) as ws:
        eff = estimate_effects(
            ws,
            mirna=perturbed_mirna,
            effect=effect,
            tf_cascade_mode=tf_cascade_mode,
            extra_options={"pointPredictionOnly": True, "_skipDiskCsv": True},
        )
    out: dict[str, dict[str, float]] = {}
    for r in eff.get("inMemoryDataBRows") or []:
        gs = str(r.get("Gene_Symbol") or "").strip().upper()
        tpm_a = float(r.get("dataA_tpm") or 0.0)
        if not gs or tpm_a <= 0.0:
            continue
        y_cal = float(
            r.get("calibrated_log2_fold_change")
            if r.get("calibrated_log2_fold_change") not in (None, "")
            else r.get("log2_fold_change", 0.0)
        )
        d_ch = float(r.get("calibrated_perturbed_mirna_log2fc") or r.get("perturbed_mirna_log2fc") or 0.0)
        c_ch = float(r.get("calibrated_sibling_family_log2fc") or 0.0) + float(
            r.get("calibrated_other_mirnas_log2fc") or 0.0
        ) + float(r.get("calibrated_nonlinear_interaction_log2fc") or 0.0)
        out[gs] = {"total": y_cal, "direct": d_ch, "competition": c_ch, "tpm": tpm_a}
    return out


def compare_cell_states(
    db_path: str | Path,
    *,
    state_a_name: str,
    state_b_name: str,
    rna_state_a: dict[str, float],
    rna_state_b: dict[str, float],
    mirna_state_a: dict[str, float],
    mirna_state_b: dict[str, float],
    perturbed_mirna: str,
    effect: str = "mimic_35pct",
    stoichiometry_ratio_a: float | None = None,
    stoichiometry_ratio_b: float | None = None,
    min_expressed_tpm: float = 1.0,
    sign_flip_min_margin: float = 0.10,
    preset: str = DEFAULT_CANONICAL_PRESET_ID,
    tissue: str = "liver",
    condition: str = "normal",
    tf_cascade_mode: str = "off",
    mirna_evidence_tier: str = "measured_matched_small_rna",
) -> dict[str, Any]:
    """Run Exact `2^3 = 8` Shapley Competition Rewiring Decomposition between cell states `A` and `B`."""
    db_p = Path(db_path).resolve()
    p_opts = resolve_preset_options(preset)
    base_rho = float(p_opts.get("stoichiometryRatio", 0.048))
    if stoichiometry_ratio_a is None or stoichiometry_ratio_b is None:
        eb_rhos = compute_empirical_bayes_ago2_stoichiometry(
            {state_a_name: rna_state_a, state_b_name: rna_state_b},
            base_stoichiometry_ratio=base_rho,
        )
        rho_a = float(stoichiometry_ratio_a if stoichiometry_ratio_a is not None else eb_rhos[state_a_name])
        rho_b = float(stoichiometry_ratio_b if stoichiometry_ratio_b is not None else eb_rhos[state_b_name])
    else:
        rho_a = float(stoichiometry_ratio_a)
        rho_b = float(stoichiometry_ratio_b)

    norm_rna_a = {str(k).strip().upper(): float(v) for k, v in rna_state_a.items() if str(k).strip()}
    norm_rna_b = {str(k).strip().upper(): float(v) for k, v in rna_state_b.items() if str(k).strip()}
    all_genes = sorted(set(norm_rna_a) | set(norm_rna_b))
    co_expressed: list[str] = []
    lineage_restricted: list[dict[str, Any]] = []
    tau = max(1e-6, float(min_expressed_tpm))
    for g in all_genes:
        ta = norm_rna_a.get(g, 0.0)
        tb = norm_rna_b.get(g, 0.0)
        if ta >= tau and tb >= tau:
            co_expressed.append(g)
        elif ta >= tau or tb >= tau:
            lineage_restricted.append(
                {
                    "geneSymbol": g,
                    "expressedInState": state_a_name if ta >= tau else state_b_name,
                    "tpmStateA": round(ta, 4),
                    "tpmStateB": round(tb, 4),
                    "exclusionReason": "lineage_restricted_expression",
                }
            )

    # Evaluate the 8 vertices `mask in 0..7` where bit0 = M (miRNA), bit1 = T (mRNA pool), bit2 = R (rho)
    # Deduplicate identical corners (e.g. if `rho_a == rho_b` or `mirna_a == mirna_b`) to save CPU!
    cube_cache: dict[tuple[bool, bool, bool], dict[str, dict[str, float]]] = {}
    same_m = mirna_state_a == mirna_state_b
    same_t = norm_rna_a == norm_rna_b
    same_r = abs(rho_a - rho_b) <= 1e-12
    corners: dict[int, dict[str, dict[str, float]]] = {}
    for mask in range(8):
        b_m = bool(mask & 1) and not same_m
        b_t = bool(mask & 2) and not same_t
        b_r = bool(mask & 4) and not same_r
        ck = (b_m, b_t, b_r)
        if ck not in cube_cache:
            cube_cache[ck] = _eval_counterfactual_corner(
                db_p,
                mirna_profile=mirna_state_b if b_m else mirna_state_a,
                baseline_rna=norm_rna_b if b_t else norm_rna_a,
                stoichiometry_ratio=rho_b if b_r else rho_a,
                perturbed_mirna=perturbed_mirna,
                effect=effect,
                tissue=tissue,
                condition=condition,
                preset=preset,
                tf_cascade_mode=tf_cascade_mode,
            )
        corners[mask] = cube_cache[ck]

    # Exact 3-player Shapley weights: `|S|!(2 - |S|)! / 6`: `|S|=0 -> 1/3`, `|S|=1 -> 1/6`, `|S|=2 -> 1/3`
    def _shapley_3(vals8: list[float]) -> tuple[float, float, float, float, float, float]:
        phis = [0.0, 0.0, 0.0]
        for i_bit in range(3):
            bit_v = 1 << i_bit
            acc = 0.0
            for s_mask in range(8):
                if s_mask & bit_v:
                    continue
                sz = (s_mask & 1) + ((s_mask >> 1) & 1) + ((s_mask >> 2) & 1)
                w_s = (1.0 / 3.0) if sz in (0, 2) else (1.0 / 6.0)
                acc += w_s * (vals8[s_mask | bit_v] - vals8[s_mask])
            phis[i_bit] = acc
        # Pairwise Grabisch-Roubens Shapley interaction indices `I(i, j)`
        def _inter(b1: int, b2: int, b3: int) -> float:
            d0 = vals8[b1 | b2] - vals8[b1] - vals8[b2] + vals8[0]
            d1 = vals8[b1 | b2 | b3] - vals8[b1 | b3] - vals8[b2 | b3] + vals8[b3]
            return 0.5 * (d0 + d1)

        return phis[0], phis[1], phis[2], _inter(1, 2, 4), _inter(1, 4, 2), _inter(2, 4, 1)

    gene_decompositions: list[dict[str, Any]] = []
    ternary_coords: list[dict[str, Any]] = []
    max_add_res = 0.0
    delta_min = max(0.02, float(sign_flip_min_margin))

    for g in co_expressed:
        if g not in corners[0] or g not in corners[7]:
            continue
        v_tot = [corners[m].get(g, {}).get("total", 0.0) for m in range(8)]
        v_dir = [corners[m].get(g, {}).get("direct", 0.0) for m in range(8)]
        v_cmp = [corners[m].get(g, {}).get("competition", 0.0) for m in range(8)]

        ya, yb = v_tot[0], v_tot[7]
        ddy = yb - ya
        phi_m, phi_t, phi_r, i_mt, i_mr, i_tr = _shapley_3(v_tot)
        phi_m_c, phi_t_c, phi_r_c, _, _, _ = _shapley_3(v_cmp)
        add_res = abs(ddy - (phi_m + phi_t + phi_r))
        if add_res > max_add_res:
            max_add_res = add_res

        abs_sum = abs(phi_m) + abs(phi_t) + abs(phi_r)
        if abs_sum > 1e-12:
            wm, wt, wr = abs(phi_m) / abs_sum, abs(phi_t) / abs_sum, abs(phi_r) / abs_sum
        else:
            wm, wt, wr = 1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0

        sign_inv = bool(ya * yb < 0.0 and min(abs(ya), abs(yb)) >= delta_min)
        sim_margin = min(abs(ya), abs(yb)) if sign_inv else 0.0
        tug_of_war = bool(
            sign_inv
            and ((v_dir[0] < -0.05 and v_cmp[7] > abs(v_dir[7])) or (v_dir[7] < -0.05 and v_cmp[0] > abs(v_dir[0])))
        )
        max_inter = max(abs(i_mt), abs(i_mr), abs(i_tr))
        if abs(ddy) > 0.05 and max_inter / max(1e-9, abs(ddy)) >= 0.35:
            rewire_cls = "nonlinear_synergy_transition"
        elif wm >= wt and wm >= wr:
            rewire_cls = "guide_composition_driven"
        elif wt >= wm and wt >= wr:
            rewire_cls = "mrna_sponge_pool_driven"
        else:
            rewire_cls = "stoichiometry_driven"

        rec_g = {
            "geneSymbol": g,
            "log2FCStateA": round(ya, 6),
            "log2FCStateB": round(yb, 6),
            "deltaDeltaLog2FC": round(ddy, 6),
            "shapleyMirnomeM": round(phi_m, 6),
            "shapleyTranscriptomePoolT": round(phi_t, 6),
            "shapleyStoichiometryR": round(phi_r, 6),
            "shapleyCompetitionChannelM": round(phi_m_c, 6),
            "shapleyCompetitionChannelT": round(phi_t_c, 6),
            "shapleyCompetitionChannelR": round(phi_r_c, 6),
            "interactionMT": round(i_mt, 6),
            "interactionMR": round(i_mr, 6),
            "interactionTR": round(i_tr, 6),
            "barycentricShares": {"M": round(wm, 5), "T": round(wt, 5), "R": round(wr, 5)},
            "signInversion": sign_inv,
            "tugOfWarDirectVsCompetitionFlip": tug_of_war,
            "signInversionMarginLog2FC": round(sim_margin, 6),
            "rewiringMechanismClass": rewire_cls,
        }
        gene_decompositions.append(rec_g)
        if abs(ddy) >= 0.15 or sign_inv:
            ternary_coords.append(
                {
                    "geneSymbol": g,
                    "wMirnomeM": round(wm, 5),
                    "wSpongePoolT": round(wt, 5),
                    "wStoichiometryR": round(wr, 5),
                    "absDeltaDeltaLog2FC": round(abs(ddy), 5),
                    "signInversion": sign_inv,
                    "rewiringMechanismClass": rewire_cls,
                }
            )

    gene_decompositions.sort(key=lambda r: (-int(r["signInversion"]), -abs(float(r["deltaDeltaLog2FC"])), r["geneSymbol"]))
    ternary_coords.sort(key=lambda r: (-int(r["signInversion"]), -float(r["absDeltaDeltaLog2FC"]), r["geneSymbol"]))
    rewired_sig = [r for r in gene_decompositions if abs(float(r["deltaDeltaLog2FC"])) >= 0.25 or r["signInversion"]]

    return {
        "schema": "mirage_shapley_cell_state_rewiring_v1_24_0",
        "modelVersion": MODEL_VERSION,
        "stateA": state_a_name,
        "stateB": state_b_name,
        "perturbedMirna": perturbed_mirna,
        "effect": effect,
        "mirnaEvidenceTier": mirna_evidence_tier,
        "effectiveStoichiometryRatio": {state_a_name: round(rho_a, 6), state_b_name: round(rho_b, 6)},
        "uniqueCubeVerticesSolved": len(cube_cache),
        "coExpressedGeneCount": len(gene_decompositions),
        "lineageRestrictedExcludedCount": len(lineage_restricted),
        "significantRewiredGeneCount": len(rewired_sig),
        "signInversionGeneCount": sum(1 for r in gene_decompositions if r["signInversion"]),
        "tugOfWarSignInversionCount": sum(1 for r in gene_decompositions if r["tugOfWarDirectVsCompetitionFlip"]),
        "maxAbsShapleyAdditivityResidual": round(max_add_res, 15),
        "topRewiredGenes": rewired_sig[:50],
        "allCoExpressedDecompositions": gene_decompositions,
        "ternaryCoordinates": ternary_coords[:100],
        "lineageRestrictedGenes": lineage_restricted[:100],
    }


def render_cell_state_rewiring_svg(scrd_result: dict[str, Any]) -> str:
    """Render a CSP-clean (zero inline `style=`) SVG Ternary Attribution & Sign-Inversion Atlas."""
    st_a = html.escape(str(scrd_result.get("stateA") or "State_A"))
    st_b = html.escape(str(scrd_result.get("stateB") or "State_B"))
    mir = html.escape(str(scrd_result.get("perturbedMirna") or ""))
    pts = list(scrd_result.get("ternaryCoordinates") or [])[:40]
    # Equilateral triangle vertices in 520x360 canvas: Top = M (260, 52), Bottom-Left = T (90, 312), Bottom-Right = R (430, 312)
    ax_m = (260.0, 52.0)
    ax_t = (90.0, 312.0)
    ax_r = (430.0, 312.0)
    elems = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 520 360" width="520" height="360" role="img">',
        f'<title>MiRAGE 2^3 Shapley Cell-State Rewiring: {st_a} vs {st_b} ({mir})</title>',
        '<rect x="0" y="0" width="520" height="360" fill="#f8fafc" rx="10"/>',
        f'<text x="260" y="24" text-anchor="middle" font-family="sans-serif" font-size="13" font-weight="bold" fill="#0f172a">'
        f'2^3 Shapley Competition Rewiring: {st_a} -&gt; {st_b} ({mir})</text>',
        '<polygon points="260,52 90,312 430,312" fill="#ffffff" stroke="#64748b" stroke-width="1.5"/>',
        '<text x="260" y="42" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#0369a1">miRNome (M)</text>',
        '<text x="78" y="332" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#0f766e">mRNA Sponge (T)</text>',
        '<text x="442" y="332" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#7c3aed">Stoichiometry (R)</text>',
    ]
    for p in pts:
        wm = float(p["wMirnomeM"])
        wt = float(p["wSpongePoolT"])
        wr = float(p["wStoichiometryR"])
        cx = wm * ax_m[0] + wt * ax_t[0] + wr * ax_r[0]
        cy = wm * ax_m[1] + wt * ax_t[1] + wr * ax_r[1]
        rad = min(9.0, max(3.5, 3.0 + 6.5 * float(p["absDeltaDeltaLog2FC"])))
        fill = "#dc2626" if p.get("signInversion") else "#0284c7"
        gs = html.escape(str(p["geneSymbol"]))
        elems.append(
            f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{rad:.1f}" fill="{fill}" fill-opacity="0.78" stroke="#0f172a" stroke-width="0.8">'
            f'<title>{gs}: |ddLog2FC|={p["absDeltaDeltaLog2FC"]}, M={wm:.2f}, T={wt:.2f}, R={wr:.2f}</title></circle>'
        )
    elems.append("</svg>")
    return "\n".join(elems)
