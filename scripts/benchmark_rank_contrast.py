"""Paired model comparisons with the biological sample as the resampling unit."""
from __future__ import annotations

import hashlib
import heapq
import itertools
import json
import math
import random
from collections import Counter

MODES = ("continuous_langmuir", "loading_competition_only")
LINEAR = "Endogenous_Calibrated_Linear_TS"
METRICS = ("hits_up_at_20", "hits_down_at_20")
MODEL_TAGS = dict(zip(MODES, ("CL", "LC")))


def cohort_differences(scores, direction):
    primary = METRICS[0] if direction == "loss_of_function" else METRICS[1]
    result = {"primaryHitMetric": primary}
    base = scores.get(LINEAR, {})
    for model, tag in MODEL_TAGS.items():
        for metric in (*METRICS, "ap_up_all", "ap_down_all"):
            observed, reference = scores.get(model, {}).get(metric), base.get(metric)
            result[f"{metric}_{tag}_minus_CalibratedLinear"] = (
                round(observed - reference, 4) if observed is not None and reference is not None else None
            )
        result[f"{model}_minus_CalibratedLinear"] = result[f"{primary}_{tag}_minus_CalibratedLinear"]
    return result


def study_summary(cohorts):
    summary = {}
    for direction in ("gain_of_function", "loss_of_function", "no_change"):
        rows = [r for r in cohorts if r.get("perturbationDirection") == direction]
        if not rows:
            continue
        means = {}
        for model, tag in MODEL_TAGS.items():
            for metric in METRICS:
                groups = {}
                for row in rows:
                    if row.get("cohortStatus") != "evaluated":
                        continue
                    diff = cohort_differences(row["metrics"], direction)[f"{metric}_{tag}_minus_CalibratedLinear"]
                    if diff is not None:
                        groups.setdefault(row.get("studyAccession") or "unknown", []).append(diff)
                means[f"{model}/{metric}"] = {k: math.fsum(v) / len(v) for k, v in sorted(groups.items())}
        summary[direction] = {
            "cohortCount": len(rows),
            "zeroCandidateCohortCount": sum(bool(row.get("zeroCandidateCondition")) for row in rows),
            "studyMeans": means,
            "predictiveSuperiorityStatus": "descriptive_study_means_shared_controls",
        }
    return summary


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                    allow_nan=False).encode()).hexdigest()


def top_weights(scores, genes, sign, k=20):
    """Fractional inclusion at a tied decision boundary."""
    # Only the boundary value is needed. Preserve every member of a tie,
    # including large zero blocks, without sorting all (score, gene) pairs.
    k = min(k, len(genes))
    if k <= 0:
        return {}
    values = [sign * scores.get(g, 0.0) for g in genes]
    if not all(map(math.isfinite, values)):
        raise ValueError("Non-finite top-k score")
    cut = heapq.nlargest(k, values)[-1]
    fraction = (k - sum(v > cut for v in values)) / values.count(cut)
    return {g: 1.0 if v > cut else fraction for g, v in zip(genes, values) if v >= cut}


def _draws(n, rng):
    if n <= 4:
        for idx in itertools.combinations_with_replacement(range(n), n):
            weight = math.factorial(n) // math.prod(math.factorial(c) for c in Counter(idx).values())
            yield idx, weight
    else:
        for _ in range(1000):
            yield tuple(rng.randrange(n) for _ in range(n)), 1


def _interval(counts):
    # Linear percentile interpolation across the integer multiplicities.
    ranked = sorted(counts.items())
    size = sum(counts.values())
    def value_at(i):
        for value, n in ranked:
            if i < n:
                return value
            i -= n
        raise IndexError(i)
    def quantile(p):
        index = (size - 1) * p
        lower, upper = math.floor(index), math.ceil(index)
        return value_at(lower) + (index - lower) * (value_at(upper) - value_at(lower))
    return [quantile(0.025), quantile(0.975)]


def compare(observed, predictions, control, treated, design, threshold=math.log2(1.5)):
    """Condition on fixed ranks and reuse the same draws for all predictions."""
    def unavailable(reason):
        return {"status": "not_estimable", "reason": reason}

    cells = design.get("collapsedCells") or []
    if not design.get("identifiable") or not design.get("ciEstimable") or not cells:
        return unavailable("insufficient_or_non_identifiable_biological_units")
    ids = {arm: {str(c["biologicalUnit"]) for c in cells if c["arm"] == arm}
           for arm in ("control", "treatment")}
    shared = ids["control"] & ids["treatment"]
    batches = {str(c.get("batch") or "unbatched") for c in cells}
    if shared and ids["control"] != ids["treatment"]:
        return unavailable("partially_paired_design")
    if len(batches) > 1 and not shared:
        return unavailable("unpaired_multi_batch_design_requires_block_resampling")
    if min(map(len, ids.values())) < 2 or len(observed) < 20:
        return unavailable("insufficient_biological_units_or_evaluation_genes")
    if shared and any(
        {str(c.get("batch")) for c in cells if c["arm"] == "control" and str(c["biologicalUnit"]) == unit}
        != {str(c.get("batch")) for c in cells if c["arm"] == "treatment" and str(c["biologicalUnit"]) == unit}
        for unit in shared
    ):
        return unavailable("paired_batches_do_not_match")

    # A compact full-rank fingerprint includes every nonzero weight at the Top-20 tie.
    weights = {key: {m: top_weights(predictions[m], observed, sign) for m in (*MODES, LINEAR)}
               for key, sign in zip(METRICS, (1, -1))}
    deltas = {}
    for metric, by_model in weights.items():
        for model in MODES:
            genes = by_model[model].keys() | by_model[LINEAR].keys()
            delta = {g: by_model[model].get(g, 0.0) - by_model[LINEAR].get(g, 0.0) for g in genes}
            deltas[model, metric] = {g: w for g, w in delta.items() if w}
    source = {"control": control, "treatment": treated}
    ranked_genes = {g for group in weights.values() for model in group.values() for g in model}
    if any(g not in rep or not math.isfinite(rep[g]) or rep[g] < 0
           for reps in source.values() for rep in reps for g in ranked_genes):
        return unavailable("missing_topk_expression_values")
    active = sorted({g for delta in deltas.values() for g in delta})
    unit_log = {arm: {} for arm in source}
    for arm, units in ids.items():
        for unit in sorted(units):
            terms = [c["armSampleIndices"] for c in cells if c["arm"] == arm and str(c["biologicalUnit"]) == unit]
            unit_log[arm][unit] = [math.fsum(math.log2(math.fsum(source[arm][i][g] for i in indices)
                                                  / len(indices) + 0.1) for indices in terms) / len(terms)
                                  for g in active]
    controls, treatments = [list(unit_log[arm].values()) for arm in ("control", "treatment")]
    pairs = [[t - c for t, c in zip(t_row, c_row)] for c_row, t_row in zip(controls, treatments)] if shared else []
    def avg(rows, g, indices):
        return math.fsum(rows[i][g] for i in indices) / len(indices)
    def lfc(ci, ti):
        return ([avg(pairs, g, ci) for g in range(len(active))] if pairs else
                [avg(treatments, g, ti) - avg(controls, g, ci) for g in range(len(active))])

    if any(abs(val - observed[g]) > 1e-8 for g, val in zip(active, lfc(range(len(controls)), range(len(treatments))))):
        return unavailable("resampling_estimand_disagrees_with_point_estimate")

    rng = random.Random(1224)
    exact = max(len(controls), len(treatments)) <= 4 and (bool(shared) or max(len(controls), len(treatments)) <= 3)
    if exact and pairs:
        draws = ((i, (), n) for i, n in _draws(len(controls), rng))
    elif exact:
        draws = ((i, j, ni * nj) for (i, ni), (j, nj) in
                 itertools.product(_draws(len(controls), rng), _draws(len(treatments), rng)))
    else:
        draws = (([rng.randrange(len(controls)) for _ in controls],
                  [rng.randrange(len(treatments)) for _ in treatments], 1) for _ in range(1000))

    positions = {g: i for i, g in enumerate(active)}
    weighted_positions = {k: [(positions[g], d[g]) for g in sorted(d)] for k, d in deltas.items()}
    def hits(key, values):
        sign = 1 if key[1] == METRICS[0] else -1
        return math.fsum(w for i, w in weighted_positions[key] if sign * values[i] >= threshold)
    patterns = ordered = 0
    counts = {key: Counter() for key in deltas}
    for ci, ti, n in draws:
        values = lfc(ci, ti)
        for key in deltas:
            counts[key][hits(key, values)] += n
        patterns += 1
        ordered += n
    observed_values = [observed[g] for g in active]
    loo = [lfc([i for i in range(len(controls)) if i != leave], ()) for leave in range(len(controls))] if pairs else []
    rows = {f"{k[0]}/{k[1]}": {"difference": hits(k, observed_values), "resamplingPercentileRange": _interval(counts[k]),
                                "leaveOneDonorOutDifference": [hits(k, v) for v in loo]} for k in deltas}
    return {"status": "evaluated", "method": "paired_donor_bootstrap" if shared else "independent_arm_bootstrap",
            "conditionalOnFixedRanks": True, "enumerated": exact,
            "resamplingQuantiles": [0.025, 0.975],
            "populationConfidenceIntervalStatus": "not_estimated_fixed_rank_resampling", "controlUnits": len(controls),
            "treatedUnits": len(treatments), "resamplePatterns": patterns,
            "orderedResamples": ordered, "rankWeightsSha256": digest(weights),
            "contrastsVsCalibratedLinear": rows}


def frozen_evidence(predictions, observed, controls, treatments, direct):
    """Sufficient statistics for the frozen two-by-two design with a fixed ranked list."""
    if len(controls) != 2 or len(treatments) != 2:
        raise ValueError("Frozen evidence requires two libraries in each arm")
    genes = set(observed)
    targets = sorted(genes & direct)
    background = sorted(genes - direct)
    if not targets or not background:
        raise ValueError("Both target and background genes are required")
    weights = {key: {m: top_weights(predictions[m], observed, sign) for m in (*MODES, LINEAR)}
               for key, sign in zip(METRICS, (1, -1))}
    selected = sorted({g for models in weights.values() for w in models.values() for g in w})
    rows = []
    for rep in (*controls, *treatments):
        def log_expression(g):
            return math.log2(rep[g] + 0.1)
        contrast = (math.fsum(map(log_expression, targets)) / len(targets)
                    - math.fsum(map(log_expression, background)) / len(background))
        rows.append(contrast)
    # Store classifications derived from the source matrices, without redistributing expression data.
    patterns = {}
    threshold = math.log2(1.5)
    logs = {g: [math.log2(rep[g] + 0.1) for rep in (*controls, *treatments)] for g in selected}
    for g, (c0, c1, t0, t1) in logs.items():
        calls = []
        for i in range(3):
            for j in range(3):
                delta = ((2-j)*t0 + j*t1)/2 - ((2-i)*c0 + i*c1)/2
                calls.append("+" if delta >= threshold else "-" if delta <= -threshold else "0")
        patterns[g] = "".join(calls)
    return {"rankWeights": weights, "observedDirectionsByDraw": patterns, "libraryTargetMinusBackground": rows}


def score_frozen_evidence(evidence):
    """Independently reconstruct both directional endpoints from sample-level decisions."""
    weights = evidence["rankWeights"]
    calls = evidence["observedDirectionsByDraw"]
    library = evidence["libraryTargetMinusBackground"]
    if len(library) != 4 or not all(math.isfinite(x) for x in library):
        raise ValueError("Invalid library target effects")
    if any(len(v) != 9 or set(v) - set("+-0") for v in calls.values()):
        raise ValueError("Invalid biological resampling outcomes")
    effects = [((2-j)*library[2] + j*library[3] - (2-i)*library[0] - i*library[1])/2
               for i in range(3) for j in range(3)]
    # The extremes describe resampling the observed libraries. With 2+2 IID
    # continuous observations under a true zero effect, they cover zero only
    # in four of the six exchangeable assignments.
    direct = {
        "meanDirectMinusBackgroundLog2FC": round(effects[4], 5),
        "observedLibraryResamplingRange": [round(min(effects), 5), round(max(effects), 5)],
        "ci95": [None, None],
        "ciEstimable": False,
        "populationConfidenceIntervalStatus": "not_estimated_two_libraries_per_arm",
    }
    points, differences = {}, {}
    multiplicities = (1, 2, 1, 2, 4, 2, 1, 2, 1)
    for metric, direction in zip(METRICS, "+-"):
        scores = {}
        for model in (*MODES, LINEAR):
            w = weights[metric][model]
            if not all(0 < x <= 1 for x in w.values()) or not math.isclose(math.fsum(w.values()), 20):
                raise ValueError("Invalid Top-20 inclusion weights")
            scores[model] = [math.fsum(v for g, v in w.items() if calls[g][i] == direction) for i in range(9)]
            points[model, metric] = scores[model][4]
        for model in MODES:
            delta = [x-y for x, y in zip(scores[model], scores[LINEAR])]
            counts = Counter()
            for value, n in zip(delta, multiplicities):
                counts[value] += n
            differences[model, metric] = (delta[4], _interval(counts))
    return points, differences, direct
