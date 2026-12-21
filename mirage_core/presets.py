"""Single Source of Truth for MiRAGE v1.25.6 presets, ablation ladder, scoring column, calibration provenance, and Discovery Showcases."""
from __future__ import annotations

from typing import Any

DEFAULT_CANONICAL_PRESET_ID = "paper_benchmark_v1_25_6"
CANONICAL_SCORING_EFFECT_COLUMN = "calibrated_log2_fold_change"
CANONICAL_RAW_EFFECT_COLUMN = "log2_fold_change"

_PRESET_METADATA_KEYS: frozenset[str] = frozenset(
    {
        "id",
        "label",
        "presetFidelityScope",
    }
)

# Explicit provenance separating LOO-calibrated development series from strictly held-out external cohorts (`Ext-4`, `R-20`, `G-13`)
CALIBRATION_COEFFICIENT_PROVENANCE: dict[str, Any] = {
    "calibrationVersion": "mirage_amplitude_calibration_v1_25_6",
    "primaryScoringColumn": CANONICAL_SCORING_EFFECT_COLUMN,
    "uncalibratedColumn": CANONICAL_RAW_EFFECT_COLUMN,
    "trainingCohortSeries": ["GSE140217_HeLa_acute16", "GSE140218_HEK293FT_acute12"],
    "trainingProtocol": "frozen_v1_24_1_global_slope_targeted_canonical_gains_retained_untouched_across_v1_25_x",
    "fixedParameters": {
        "freeAgo2ActivityScale": 3.0,
        "degradationGain": 1.84,
        "indirectDerepressionGain": 2.25,
    },
    "strictlyHeldOutExternalStudies": ["GSE52530_HeLa_mock", "GSE197483_HEK293T_mock", "GSE196460_HEK293T_ZSWIM8"],
    "reuseDisclosureNote": (
        "Global amplitude gains (1.84 direct / 2.25 indirect) were frozen in v1.24.1 on the GSE140217/GSE140218 acute "
        "transfection development series to achieve unit overall calibration slope (E[cal_slope_all] ≈ 1.0) and retained "
        "untouched across v1.25.0..v1.25.6 to prevent iterative hyperparameter refitting. Note that GSE140217/GSE140218 "
        "uses within-batch other-mimic LOO controls that also evict endogenous AGO2 guides (attenuating apparent LOO "
        "indirect contrast relative to mock-controlled GSE52530/GSE197483). GSE52530, GSE197483, and prospective EXT-03 "
        "cohorts are strictly out-of-study."
    ),
}

# Canonical v1.23 calibrated preset alongside v1.23.4 and v1.23.5 unified sidecar presets
V1_23_CALIBRATED_PRESET: dict[str, Any] = {
    "id": "paper_benchmark_v1_23",
    "label": "MiRAGE v1.23 校正済み単一ハミルトニアン競合場 (7nt立体衝突 + 8-35nt Boltzmann協調 + 低親和性CDSデコイ + ネストCV振幅校正)",
    "matchingMode": "continuous_langmuir",
    "maxMirnaMolecules": 12_000,
    "maxMrnaMolecules": 250_000,
    "stoichiometryRatio": 0.048,
    "activeMirnaFraction": 0.85,
    "ago2LoadingMode": "calibrated",
    "ago2PoolMode": "proportional",
    "repressionStrength": 0.8,
    "repressionMode": "cooperative",
    "rankCouplingBeta": 1.5,
    "siteOverlapMode": "competitive",
    "continuousSurvivalFormula": "coupled_steady_state_kinetic",
    "closeSiteInteractionMode": "boltzmann_cooperative_13nt",
    "stericExclusionGapNt": 13,
    "unindexedGuideBackgroundSinkCapacity": 0.35,
    "cdsDecoyDemandFraction": 0.30,
    "nonconservedSeedSpongeFraction": 0.0,
    "amplitudeCalibrationMode": "nested_cv_calibrated",
    "apoAgo2TurnoverRatio": 2.5,
}

V1_23_4_UNIFIED_SIDECAR_PRESET: dict[str, Any] = {
    **V1_23_CALIBRATED_PRESET,
    "id": "paper_benchmark_v1_23_4",
    "label": "MiRAGE v1.23.4 統合サイドカー競合場 (S1非保存シードスポンジ + S3文脈効率 + S4遺伝子別半減期 + S5符号付TFレギュロン)",
    "postBindingEfficacyMode": "pure_context_orthogonal_v1_24",
    "nonconservedSeedSpongeFraction": 0.25,
    "cdsSpongeOverlapMode": "additive_legacy",
}

V1_23_5_CANONICAL_PRESET: dict[str, Any] = {
    **V1_23_4_UNIFIED_SIDECAR_PRESET,
    "id": "paper_benchmark_v1_23_5",
    "label": "MiRAGE v1.23.5 統合競合場 [過去再現固定] (7nt立体衝突 + 正規化S1スポンジ + 部位型内1D KD直交S3 + 1.78/2.10加法緩衝)",
    "stericExclusionGapNt": 7,
    "postBindingEfficacyMode": "pure_context_orthogonal_v1_24",
    "nonconservedSeedSpongeFraction": 0.25,
    "stoichiometryMode": "fixed_canonical",
    "localAccessibilityMode": "off",
    "calibrationDirectGain": 1.78,
    "calibrationIndirectGain": 2.10,
    "cdsSpongeOverlapMode": "additive_legacy",
    "presetFidelityScope": "same_harness_exact_physics",
}

V1_24_0_CANONICAL_PRESET: dict[str, Any] = {
    **V1_23_5_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_24_0",
    "label": "MiRAGE v1.24.0 統合競合場 [過去再現固定] (13nt衝突 + 1D KD直交S3 + 1.78/2.10加法緩衝 + 2段階占有/効率分離監査)",
    "stericExclusionGapNt": 13,
    "postBindingEfficacyMode": "pure_context_orthogonal_v1_24",
    "nonconservedSeedSpongeFraction": 0.25,
    "stoichiometryMode": "fixed_canonical",
    "localAccessibilityMode": "off",
    "calibrationDirectGain": 1.78,
    "calibrationIndirectGain": 2.10,
    "cdsSpongeOverlapMode": "additive_legacy",
    "presetFidelityScope": "same_harness_exact_physics",
}

V1_24_1_CANONICAL_PRESET: dict[str, Any] = {
    **V1_24_0_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_24_1",
    "label": "MiRAGE v1.24.1 統合競合場 [過去再現固定] (非重複S1+CDS緩衝統合 + 13nt衝突 + 1D KD直交S3 + 1.84/2.25振幅校正)",
    "stericExclusionGapNt": 13,
    "postBindingEfficacyMode": "pure_context_orthogonal_v1_24",
    "nonconservedSeedSpongeFraction": 0.25,
    "stoichiometryMode": "fixed_canonical",
    "localAccessibilityMode": "off",
    "calibrationDirectGain": 1.84,
    "calibrationIndirectGain": 2.25,
    "cdsSpongeOverlapMode": "non_overlapping_r07",
    "presetFidelityScope": "same_harness_exact_physics",
}

V1_24_1_LINEAGE_STOICH_PRESET: dict[str, Any] = {
    **V1_24_1_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_24_1_lineage_stoich",
    "label": "MiRAGE v1.24.1 組織系統×AGO1-4/mRNA実測較正プリセット (lineage_and_ago_mrna_calibrated)",
    "stoichiometryMode": "lineage_and_ago_mrna_calibrated",
}

V1_25_0_CANONICAL_PRESET: dict[str, Any] = {
    **V1_24_1_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_25_0",
    "label": "MiRAGE v1.25.0 統合競合場・過去再現固定 (7nt立体排除 + 教師なし2変数平坦直交S3 + ゼロ自由度L8 + 3量脱抑制契約)",
    "stericExclusionGapNt": 7,
    "postBindingEfficacyMode": "pure_context_orthogonal_v1_25_0",
    "nonconservedSeedSpongeFraction": 0.25,
    "stoichiometryMode": "fixed_canonical",
    "localAccessibilityMode": "off",
    "presetFidelityScope": "same_harness_exact_physics",
}

V1_25_0_LINEAGE_STOICH_PRESET: dict[str, Any] = {
    **V1_25_0_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_25_0_lineage_stoich",
    "label": "MiRAGE v1.25.0 細胞株実測事前×経験ベイズAGO1-4/mRNA較正プリセット (lineage_and_ago_mrna_calibrated)",
    "stoichiometryMode": "lineage_and_ago_mrna_calibrated",
}

V1_25_1_CANONICAL_PRESET: dict[str, Any] = {
    **V1_25_0_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_25_1",
    "label": "MiRAGE v1.25.1 統合競合場・過去再現固定 (7nt立体排除 + 全長L_UTR距離減衰S3 + Turner/McCaskill L8)",
    "stericExclusionGapNt": 7,
    "postBindingEfficacyMode": "pure_context_orthogonal_v1_25_1",
    "nonconservedSeedSpongeFraction": 0.25,
    "stoichiometryMode": "fixed_canonical",
    "localAccessibilityMode": "off",
    "presetFidelityScope": "same_harness_exact_physics",
}

V1_25_1_LINEAGE_STOICH_PRESET: dict[str, Any] = {
    **V1_25_1_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_25_1_lineage_stoich",
    "label": "MiRAGE v1.25.1 細胞株実測事前×経験ベイズAGO1-4/mRNA較正プリセット (lineage_and_ago_mrna_calibrated)",
    "stoichiometryMode": "lineage_and_ago_mrna_calibrated",
}

V1_25_2_CANONICAL_PRESET: dict[str, Any] = {
    **V1_25_1_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_25_2",
    "label": "MiRAGE v1.25.2 統合競合場・過去再現固定 (7nt立体排除 + 幾何平均部位境界距離S3 + 線形ネストCV天井校正)",
    "stericExclusionGapNt": 7,
    "postBindingEfficacyMode": "pure_context_orthogonal_v1_25_2",
    "amplitudeCalibrationMode": "nested_cv_calibrated",
    "nonconservedSeedSpongeFraction": 0.25,
    "stoichiometryMode": "fixed_canonical",
    "localAccessibilityMode": "off",
    "presetFidelityScope": "same_harness_exact_physics",
}

V1_25_2_LINEAGE_STOICH_PRESET: dict[str, Any] = {
    **V1_25_2_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_25_2_lineage_stoich",
    "label": "MiRAGE v1.25.2 細胞株実測事前×経験ベイズAGO1-4/mRNA較正プリセット (lineage_and_ago_mrna_calibrated)",
    "stoichiometryMode": "lineage_and_ago_mrna_calibrated",
}

V1_25_3_CANONICAL_PRESET: dict[str, Any] = {
    **V1_25_2_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_25_3",
    "label": "MiRAGE v1.25.3 統合競合場・過去再現固定 (7nt厳密立体排除 + 純粋部位境界距離のみAPA減衰S3 + 速度空間合成天井校正)",
    "stericExclusionGapNt": 7,
    "postBindingEfficacyMode": "pure_context_orthogonal_v1_25_3",
    "amplitudeCalibrationMode": "rate_space_kinetic_calibrated",
    "nonconservedSeedSpongeFraction": 0.25,
    "stoichiometryMode": "fixed_canonical",
    "localAccessibilityMode": "off",
    "presetFidelityScope": "same_harness_exact_physics",
}

V1_25_3_LINEAGE_STOICH_PRESET: dict[str, Any] = {
    **V1_25_3_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_25_3_lineage_stoich",
    "label": "MiRAGE v1.25.3 細胞株実測事前×経験ベイズAGO1-4/mRNA較正プリセット (lineage_and_ago_mrna_calibrated)",
    "stoichiometryMode": "lineage_and_ago_mrna_calibrated",
}

V1_25_4_CANONICAL_PRESET: dict[str, Any] = {
    **V1_25_3_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_25_4",
    "label": "MiRAGE v1.25.4 統合競合場・旧設定 (7nt厳密立体排除 + タンデムAPA閉ループ×部位境界距離統合減衰S3 + 速度空間合成天井校正)",
    "stericExclusionGapNt": 7,
    "postBindingEfficacyMode": "pure_context_orthogonal",
    "amplitudeCalibrationMode": "rate_space_kinetic_calibrated",
    "nonconservedSeedSpongeFraction": 0.25,
    "stoichiometryMode": "fixed_canonical",
    "localAccessibilityMode": "off",
    "presetFidelityScope": "historical_options_current_solver",
}

V1_25_4_LINEAGE_STOICH_PRESET: dict[str, Any] = {
    **V1_25_4_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_25_4_lineage_stoich",
    "label": "MiRAGE v1.25.4 細胞株実測事前×経験ベイズAGO1-4/mRNA較正プリセット (lineage_and_ago_mrna_calibrated)",
    "stoichiometryMode": "lineage_and_ago_mrna_calibrated",
}

V1_25_5_CANONICAL_PRESET: dict[str, Any] = {
    **V1_25_4_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_25_5",
    "label": "MiRAGE v1.25.5 統合競合モデル（研究用標準・相殺を保存する振幅校正）",
    "presetFidelityScope": "historical_options_current_solver",
}

V1_25_5_LINEAGE_STOICH_PRESET: dict[str, Any] = {
    **V1_25_5_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_25_5_lineage_stoich",
    "label": "MiRAGE v1.25.5 細胞系譜別の実効量比を用いる感度解析",
    "stoichiometryMode": "lineage_and_ago_mrna_calibrated",
}

V1_25_6_CANONICAL_PRESET: dict[str, Any] = {
    **V1_25_5_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_25_6",
    "label": "MiRAGE v1.25.6 統合競合モデル（研究用標準・相殺を保存する振幅校正）",
    "presetFidelityScope": "canonical_current_release",
}

V1_25_6_LINEAGE_STOICH_PRESET: dict[str, Any] = {
    **V1_25_6_CANONICAL_PRESET,
    "id": "paper_benchmark_v1_25_6_lineage_stoich",
    "label": "MiRAGE v1.25.6 細胞系譜別の実効量比を用いる感度解析",
    "stoichiometryMode": "lineage_and_ago_mrna_calibrated",
}

PRESET_REGISTRY: dict[str, dict[str, Any]] = {
    "paper_benchmark": V1_25_6_CANONICAL_PRESET,
    "paper_benchmark_v1_25_6": V1_25_6_CANONICAL_PRESET,
    "paper_benchmark_v1_25_5": V1_25_5_CANONICAL_PRESET,
    "paper_benchmark_v1_25_6_lineage_stoich": V1_25_6_LINEAGE_STOICH_PRESET,
    "paper_benchmark_v1_25_5_lineage_stoich": V1_25_5_LINEAGE_STOICH_PRESET,
    "paper_benchmark_v1_25_4": V1_25_4_CANONICAL_PRESET,
    "paper_benchmark_v1_25_4_lineage_stoich": V1_25_4_LINEAGE_STOICH_PRESET,
    "paper_benchmark_v1_25_3": V1_25_3_CANONICAL_PRESET,
    "paper_benchmark_v1_25_3_lineage_stoich": V1_25_3_LINEAGE_STOICH_PRESET,
    "paper_benchmark_v1_25_2": V1_25_2_CANONICAL_PRESET,
    "paper_benchmark_v1_25_2_lineage_stoich": V1_25_2_LINEAGE_STOICH_PRESET,
    "paper_benchmark_v1_25_1": V1_25_1_CANONICAL_PRESET,
    "paper_benchmark_v1_25_1_lineage_stoich": V1_25_1_LINEAGE_STOICH_PRESET,
    "paper_benchmark_v1_25_0": V1_25_0_CANONICAL_PRESET,
    "paper_benchmark_v1_25_0_lineage_stoich": V1_25_0_LINEAGE_STOICH_PRESET,
    "paper_benchmark_v1_24_1": V1_24_1_CANONICAL_PRESET,
    "paper_benchmark_v1_24_1_lineage_stoich": V1_24_1_LINEAGE_STOICH_PRESET,
    "paper_benchmark_v1_24_0": V1_24_0_CANONICAL_PRESET,
    "paper_benchmark_v1_23_5": V1_23_5_CANONICAL_PRESET,
    "paper_benchmark_v1_23_4": V1_23_4_UNIFIED_SIDECAR_PRESET,
    "paper_benchmark_v1_23": V1_23_CALIBRATED_PRESET,
}

PAPER_SIDECAR_REQUIRED_PRESETS: frozenset[str] = frozenset(
    {
        "paper_benchmark",
        "paper_benchmark_v1_25_4",
        "paper_benchmark_v1_25_4_lineage_stoich",
        "paper_benchmark_v1_25_6",
        "paper_benchmark_v1_25_5",
        "paper_benchmark_v1_25_6_lineage_stoich",
        "paper_benchmark_v1_25_5_lineage_stoich",
        "paper_benchmark_v1_25_3",
        "paper_benchmark_v1_25_3_lineage_stoich",
        "paper_benchmark_v1_25_2",
        "paper_benchmark_v1_25_2_lineage_stoich",
        "paper_benchmark_v1_25_1",
        "paper_benchmark_v1_25_1_lineage_stoich",
        "paper_benchmark_v1_25_0",
        "paper_benchmark_v1_25_0_lineage_stoich",
        "paper_benchmark_v1_24_1",
        "paper_benchmark_v1_24_1_lineage_stoich",
        "paper_benchmark_v1_24_0",
        "paper_benchmark_v1_23_5",
        "paper_benchmark_v1_23_4",
    }
)

# Controlled 8-Layer Sequential + 4-Layer Drop-One (LOLO) Ablation Ladder (`R2-P7`, `P0-2`)
ABLATION_LADDER_V1_24: tuple[dict[str, Any], ...] = (
    {
        "layerId": "L2_Loading_Competition_Only",
        "stageOrder": 2,
        "role": "sequential",
        "label": "有限AGO2装填競合のみ (標的mRNA枯渇・近接協調OFF)",
        "options": {
            **{k: v for k, v in V1_24_0_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS},
            "matchingMode": "loading_competition_only",
            "cdsDecoyDemandFraction": 0.0,
            "postBindingEfficacyMode": "uniform_constant",
            "nonconservedSeedSpongeFraction": 0.0,
            "amplitudeCalibrationMode": "off",
        },
    },
    {
        "layerId": "L3_Hamiltonian_Base_Raw",
        "stageOrder": 3,
        "role": "sequential",
        "label": "単一ハミルトニアン基本 (7nt立体排除+8-35nt協調+結合定常動態, 未校正)",
        "options": {
            **{k: v for k, v in V1_25_6_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS},
            "cdsDecoyDemandFraction": 0.0,
            "postBindingEfficacyMode": "uniform_constant",
            "nonconservedSeedSpongeFraction": 0.0,
            "amplitudeCalibrationMode": "off",
        },
    },
    {
        "layerId": "L4_Plus_CDS_Sweep_Raw",
        "stageOrder": 4,
        "role": "sequential",
        "label": "+ 80Sリボソーム掃引CDS過渡デコイ (0.30, 0.35x Ka)",
        "options": {
            **{k: v for k, v in V1_25_6_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS},
            "cdsDecoyDemandFraction": 0.30,
            "postBindingEfficacyMode": "uniform_constant",
            "nonconservedSeedSpongeFraction": 0.0,
            "amplitudeCalibrationMode": "off",
        },
    },
    {
        "layerId": "L5_Plus_KD_Orthogonal_S3_Raw",
        "stageOrder": 5,
        "role": "sequential",
        "label": "+ 教師なしKD直交化×タンデムAPA閉ループ・部位境界距離減衰文脈効率 (S3: E_APA[ln L_p, ln d_bound,p], |ρ(eff,ln KD)|<0.005, 平均0.55)",
        "options": {
            **{k: v for k, v in V1_25_6_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS},
            "cdsDecoyDemandFraction": 0.30,
            "postBindingEfficacyMode": "pure_context_orthogonal",
            "nonconservedSeedSpongeFraction": 0.0,
            "amplitudeCalibrationMode": "off",
        },
    },
    {
        "layerId": "L6_Plus_Nonconserved_Sponge_S1_Raw",
        "stageOrder": 6,
        "role": "sequential",
        "label": "+ 行確率Markov非保存3'UTRシードスポンジ (S1=0.25, 未校正)",
        "options": {
            **{k: v for k, v in V1_25_6_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS},
            "cdsDecoyDemandFraction": 0.30,
            "postBindingEfficacyMode": "pure_context_orthogonal",
            "nonconservedSeedSpongeFraction": 0.25,
            "amplitudeCalibrationMode": "off",
        },
    },
    {
        "layerId": "L7_Full_Canonical_v1_24_0",
        "benchmarkModeKey": "continuous_langmuir_v1_25_6",
        "stageOrder": 7,
        "role": "sequential",
        "label": "+ 速度空間合成天井拘束×TNRC6飽和振幅校正 (paper_benchmark_v1_25_6)",
        "options": {k: v for k, v in V1_25_6_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS},
    },
    {
        "layerId": "L7_minus_CDS",
        "benchmarkModeKey": "L7_minus_CDS",
        "stageOrder": 101,
        "role": "drop_one_lolo",
        "droppedComponent": "cdsDecoyDemandFraction",
        "label": "Drop-One: フルモデルからCDSデコイのみ除去",
        "options": {
            **{k: v for k, v in V1_25_6_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS},
            "cdsDecoyDemandFraction": 0.0,
        },
    },
    {
        "layerId": "L7_minus_S3",
        "benchmarkModeKey": "L7_minus_S3",
        "stageOrder": 102,
        "role": "drop_one_lolo",
        "droppedComponent": "postBindingEfficacyMode",
        "label": "Drop-One: フルモデルからS3閉ループ・境界距離文脈効率のみ除去",
        "options": {
            **{k: v for k, v in V1_25_6_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS},
            "postBindingEfficacyMode": "uniform_constant",
        },
    },
    {
        "layerId": "L7_minus_S1",
        "benchmarkModeKey": "L7_minus_S1",
        "stageOrder": 103,
        "role": "drop_one_lolo",
        "droppedComponent": "nonconservedSeedSpongeFraction",
        "label": "Drop-One: フルモデルからS1非保存シードスポンジのみ除去",
        "options": {
            **{k: v for k, v in V1_25_6_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS},
            "nonconservedSeedSpongeFraction": 0.0,
        },
    },
    {
        "layerId": "L7_minus_Calibration",
        "benchmarkModeKey": "L7_minus_Calibration",
        "stageOrder": 104,
        "role": "drop_one_lolo",
        "droppedComponent": "amplitudeCalibrationMode",
        "label": "Drop-One: フルモデルから振幅校正のみ除去 (=L6)",
        "options": {
            **{k: v for k, v in V1_25_6_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS},
            "amplitudeCalibrationMode": "off",
        },
    },
    {
        "layerId": "L8_Plus_Ribosome_Shielding_Probe",
        "benchmarkModeKey": "L8_Plus_Ribosome_Shielding_Probe",
        "stageOrder": 201,
        "role": "sensitivity_probe",
        "label": "感度プローブ: ゼロ自由パラメータ80Sリボソームシャドウ + Turner ΔΔG_open (310.15 K)",
        "options": {
            **{k: v for k, v in V1_25_6_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS},
            "localAccessibilityMode": "ribosome_and_structure_shielded",
        },
    },
    {
        "layerId": "L9_Plus_Lineage_Stoichiometry_Probe",
        "benchmarkModeKey": "L9_Plus_Lineage_Stoichiometry_Probe",
        "stageOrder": 202,
        "role": "sensitivity_probe",
        "label": "感度プローブ: 細胞株実測事前×経験ベイズAGO1-4/mRNA化学量論 (lineage_and_ago_mrna_calibrated)",
        "options": {
            **{k: v for k, v in V1_25_6_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS},
            "stoichiometryMode": "lineage_and_ago_mrna_calibrated",
        },
    },
)

ABLATION_LADDER_V1_24_1 = ABLATION_LADDER_V1_24
ABLATION_LADDER_V1_25_0 = ABLATION_LADDER_V1_24
ABLATION_LADDER_V1_25_1 = ABLATION_LADDER_V1_24
ABLATION_LADDER_V1_25_2 = ABLATION_LADDER_V1_24
ABLATION_LADDER_V1_25_3 = ABLATION_LADDER_V1_24
ABLATION_LADDER_V1_25_5 = ABLATION_LADDER_V1_24
ABLATION_LADDER_V1_25_6 = ABLATION_LADDER_V1_24
ABLATION_LADDER_V1_25_4 = ABLATION_LADDER_V1_24


def build_ablation_solve_plan(_preset: dict[str, Any] | None = None) -> tuple[dict[str, Any], ...]:
    """Compile deduplicated equilibrium solve groups directly from `ABLATION_LADDER_V1_25_3` (SSOT `R-04`, `P1-4`).

    Layers sharing identical physical equilibrium parameters (differing only in `amplitudeCalibrationMode`
    `'off'` vs `'rate_space_kinetic_calibrated'`) share a single equilibrium solve and emit `rawTargets` vs `calTargets`.
    """
    _ = _preset
    groups: dict[tuple[Any, ...], dict[str, Any]] = {}
    for entry in ABLATION_LADDER_V1_24:
        lid = str(entry["layerId"])
        if lid == "L2_Loading_Competition_Only":
            continue
        opts = dict(entry["options"])
        mode_key = str(entry.get("benchmarkModeKey") or lid)
        amp_raw = str(opts.get("amplitudeCalibrationMode", "rate_space_kinetic_calibrated")).strip().lower()
        is_uncal = amp_raw in {"off", "none", "uncalibrated", "mechanistic_raw", "raw_biophysical"}
        eq_sig = (
            str(opts.get("matchingMode", "continuous_langmuir")),
            str(opts.get("siteOverlapMode", "competitive")),
            str(opts.get("closeSiteInteractionMode", "boltzmann_cooperative_13nt")),
            int(opts.get("stericExclusionGapNt", 7)),
            str(opts.get("continuousSurvivalFormula", "coupled_steady_state_kinetic")),
            round(float(opts.get("activeMirnaFraction", 0.85)), 8),
            round(float(opts.get("apoAgo2TurnoverRatio", 2.5)), 8),
            round(float(opts.get("cdsDecoyDemandFraction", 0.0)), 8),
            str(opts.get("postBindingEfficacyMode", "pure_context_orthogonal")),
            round(float(opts.get("nonconservedSeedSpongeFraction", 0.0)), 8),
            str(opts.get("localAccessibilityMode", "off")),
            str(opts.get("stoichiometryMode", "fixed_canonical")),
            str(opts.get("cdsSpongeOverlapMode", "non_overlapping_r07")),
            round(float(opts.get("calibrationDirectGain", 1.84)), 6),
            round(float(opts.get("calibrationIndirectGain", 2.25)), 6),
        )
        grp = groups.get(eq_sig)
        if grp is None:
            solve_opts = dict(opts)
            solve_opts["amplitudeCalibrationMode"] = "rate_space_kinetic_calibrated"
            grp = {
                "solveTag": f"ssot_{len(groups) + 1}_{lid}",
                "options": solve_opts,
                "rawTargets": [],
                "calTargets": [],
                "recordCanonicalOccupancy": False,
            }
            groups[eq_sig] = grp
        if is_uncal:
            grp["rawTargets"].append(mode_key)
        else:
            grp["calTargets"].append(mode_key)
        if lid == "L7_Full_Canonical_v1_24_0":
            grp["recordCanonicalOccupancy"] = True
    # Retain immutable historical presets with their true respective physics (`P2-5`, `P1-4` — strictly zero aliasing!)
    v1253_opts = {k: v for k, v in V1_25_3_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS}
    v1252_opts = {k: v for k, v in V1_25_2_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS}
    v1251_opts = {k: v for k, v in V1_25_1_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS}
    v1250_opts = {k: v for k, v in V1_25_0_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS}
    v1241_opts = {k: v for k, v in V1_24_1_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS}
    v1240_opts = {k: v for k, v in V1_24_0_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS}
    v1235_opts = {k: v for k, v in V1_23_5_CANONICAL_PRESET.items() if k not in _PRESET_METADATA_KEYS}
    v123_opts = {k: v for k, v in V1_23_CALIBRATED_PRESET.items() if k not in _PRESET_METADATA_KEYS}
    v123_opts.setdefault("postBindingEfficacyMode", "context_scaled")
    v123_opts.setdefault("localAccessibilityMode", "off")
    v123_opts.setdefault("stoichiometryMode", "fixed_canonical")
    out_list = list(groups.values())
    out_list.extend(
        [
            {
                "solveTag": "ssot_legacy_v1_25_3_calibrated",
                "options": v1253_opts,
                "rawTargets": ["continuous_langmuir_v1_25_3_raw"],
                "calTargets": ["continuous_langmuir_v1_25_3"],
                "recordCanonicalOccupancy": False,
            },
            {
                "solveTag": "ssot_legacy_v1_25_2_calibrated",
                "options": v1252_opts,
                "rawTargets": ["continuous_langmuir_v1_25_2_raw"],
                "calTargets": ["continuous_langmuir_v1_25_2"],
                "recordCanonicalOccupancy": False,
            },
            {
                "solveTag": "ssot_legacy_v1_25_1_calibrated",
                "options": v1251_opts,
                "rawTargets": ["continuous_langmuir_v1_25_1_raw"],
                "calTargets": ["continuous_langmuir_v1_25_1"],
                "recordCanonicalOccupancy": False,
            },
            {
                "solveTag": "ssot_legacy_v1_25_0_calibrated",
                "options": v1250_opts,
                "rawTargets": ["continuous_langmuir_v1_25_0_raw"],
                "calTargets": ["continuous_langmuir_v1_25_0"],
                "recordCanonicalOccupancy": False,
            },
            {
                "solveTag": "ssot_legacy_v1_24_1_calibrated",
                "options": v1241_opts,
                "rawTargets": ["continuous_langmuir_v1_24_1_raw"],
                "calTargets": ["continuous_langmuir_v1_24_1"],
                "recordCanonicalOccupancy": False,
            },
            {
                "solveTag": "ssot_legacy_v1_24_0_calibrated",
                "options": v1240_opts,
                "rawTargets": ["continuous_langmuir_v1_24_0_raw"],
                "calTargets": ["continuous_langmuir_v1_24_0"],
                "recordCanonicalOccupancy": False,
            },
            {
                "solveTag": "ssot_legacy_v1_23_5_calibrated",
                "options": v1235_opts,
                "rawTargets": ["continuous_langmuir_v1_23_5_raw"],
                "calTargets": ["continuous_langmuir_v1_23_5"],
                "recordCanonicalOccupancy": False,
            },
            {
                "solveTag": "ssot_legacy_v1_23_calibrated",
                "options": v123_opts,
                "rawTargets": [],
                "calTargets": ["continuous_langmuir_v1_23"],
                "recordCanonicalOccupancy": False,
            },
        ]
    )
    return tuple(out_list)


def resolve_preset_options(preset_id: str | None) -> dict[str, Any]:
    """Return engine option dictionary for `preset_id` from the canonical `PRESET_REGISTRY` (excluding UI/provenance metadata)."""
    pid = str(preset_id or "").strip()
    src = PRESET_REGISTRY.get(pid)
    if src is None:
        return {}
    return {k: v for k, v in src.items() if k not in _PRESET_METADATA_KEYS}

_SC1_LET7_TARGETS: tuple[str, ...] = ('HMGA2', 'IGF2BP1', 'LIN28B', 'DICER1', 'ARID3B', 'FIGN', 'TRIM71', 'NR6A1', 'VSTM5', 'IGDCC3', 'FAM222B', 'USP44', 'DTX2', 'YOD1', 'PTAFR')
_SC1_MIR155_TARGETS: tuple[str, ...] = ('SOCS1', 'CEBPB', 'BACH1', 'ACTA1', 'H3F3A', 'ARID2', 'ETS1', 'VMA21', 'ACTL7A', 'TM6SF1', 'WWC1', 'TMEM202', 'TSHZ3', 'ZIC3', 'FOS', 'FBXO33')
_SC1_BG_GENES: tuple[str, ...] = ('ALB', 'MT-ATP8', 'MT-ATP6', 'MT-CO2', 'MT-ND4', 'MT-CO1', 'MT-CO3', 'MT-ND4L', 'MT-ND3', 'MT-CYB', 'HP', 'SAA1', 'MT-ND2', 'MT-ND1', 'ORM1', 'APOA2', 'SERPINA1', 'SAA2', 'APOC3', 'APOA1', 'TTR', 'APOC1', 'FGA', 'APOH', 'FGB', 'MT2A', 'FGG', 'FTL', 'FABP1', 'RBP4', 'MT-ND6', 'ALDOB', 'AMBP', 'CYP2E1', 'MT-ND5', 'CLU', 'APOC2', 'CRP')

_SC3_ACTIVE_MIR15_GENES: tuple[str, ...] = ('FAM122A', 'CCND2', 'TNFSF13B', 'TMEM55B', 'BTF3', 'AKT3', 'ZNF423', 'ZNF622', 'MTMR11', 'PARD6B', 'AQP11', 'TMEM74B', 'CDCA4', 'CACNA1I', 'C1orf21', 'SMAD7', 'CDC37L1', 'ANLN', 'TMEM55A', 'SRPR', 'PAM', 'RSPO3', 'DYRK1B', 'SLC2A3', 'GAREM', 'DESI1', 'SYT3', 'WEE1', 'WIPI2', 'WNT3A', 'CXCL10', 'WNT7A', 'LRRC58', 'G2E3', 'KIAA0226L', 'PEX13', 'SMURF2', 'CRK', 'BTRC', 'KDSR', 'RNF138', 'DNAJA2', 'PI4K2B', 'CDC42SE2', 'NKD1', 'SLC2A14', 'SYDE2', 'N4BP1', 'IKBKB', 'DIXDC1', 'GNAI3', 'KIF23', 'MOB4', 'AC068987.1', 'EIF4E', 'BMPR1A', 'CHEK1', 'PDAP1', 'PNRC2', 'ARL2', 'RECK', 'PPM1D', 'RASGEF1B', 'SLC35G1', 'CCNYL1', 'CLDN12', 'PAPPA', 'HECTD1', 'SLIT2', 'FOSL1', 'FP15737', 'RAB9B', 'TSPYL2', 'C2orf72', 'GHR', 'THUMPD1', 'HSPE1-MOB4', 'IHH', 'VPS37C', 'WBP11', 'CHAC1', 'PTPN3', 'ANKS1A', 'ZNF449', 'CACUL1', 'CMPK1', 'TLL1', 'SPRED1', 'ACVR2B', 'ESRP1', 'FGF7', 'TFCP2L1', 'CYP26B1', 'NEK10', 'APLN', 'CCND3', 'TSC22D2', 'MYLK', 'FBXO21', 'RNF144B', 'BTLA', 'BZW1', 'RICTOR', 'ZC3H6', 'CD28', 'PLAGL1', 'CDK5R1', 'BTAF1', 'CASR', 'BCL2', 'CCNE1', 'PPAP2A', 'DNAJB4', 'ZBTB34', 'PDCD1', 'PTH', 'CCDC19', 'MAMSTR', 'TGIF2', 'BOLA3', 'MYB', 'PHF19', 'HMGA1', 'RBM6', 'OMG', 'TMEM100', 'EMC4', 'CDC42EP2', 'BCL2L2', 'C2orf42', 'NFS1', 'SIRT4', 'RNF217', 'RPS6KA3', 'ELL', 'ANO3', 'C17orf59', 'AP2B1', 'SLC25A22', 'CCND1', 'CHPT1', 'AXIN2', 'BTN1A1', 'SPTLC1', 'PPT2')
_SC3_INERT_GENES: tuple[str, ...] = ('RAD9A', 'JOSD2', 'USP2', 'PTK7', 'MAPK8IP2', 'CHPF', 'TLN1', 'KLHL3', 'MIEF1', 'PHOX2B', 'ALB', 'MT-ATP8', 'MT-ATP6', 'MT-CO2', 'MT-ND4', 'MT-CO1', 'MT-CO3', 'MT-ND4L', 'MT-ND3', 'MT-CYB', 'SAA1', 'MT-ND2', 'MT-ND1', 'SERPINA1', 'SAA2', 'APOA1', 'FABP1', 'MT-ND6', 'ALDOB', 'AMBP', 'CYP2E1', 'MT-ND5', 'GC', 'TF', 'APOE', 'SELENOP', 'HRG', 'C3', 'ADH4', 'MT1X', 'RPL41', 'FGL1', 'HAMP', 'RPS27', 'APCS', 'FTH1', 'RPS29', 'ADH1A', 'GSTA1', 'RPS18', 'CFB', 'RPS19', 'HPD', 'CES1', 'HMGCS2', 'RPL30', 'RARRES2', 'HBA2', 'RPL13', 'SAA4', 'RPL39', 'ITIH2', 'CYP2C8', 'RPS12', 'RPS11', 'RPL37A', 'CFHR1', 'ADH1C', 'GSTA2', 'RPS20', 'HBB', 'PLA2G2A', 'RPLP0', 'C4BPA', 'CP', 'ITIH4', 'RPL26', 'HSD17B6', 'RPL13A', 'CYP2C9', 'EPHX1', 'CFH', 'RPL21', 'TMEM176B', 'AGT', 'RPL17', 'SOD1', 'RPL27A', 'MT1M', 'CYP2A6', 'UGT2B7', 'RPS25', 'IGKC', 'RIDA', 'RPL19', 'ITIH1', 'ALDH1A1', 'CPB2', 'RPL7A', 'PPIA', 'RPS10', 'ECHS1', 'SERF2', 'RPS3A', 'TMEM176A', 'RPLP2', 'CFHR2', 'RPS8', 'RPS27A', 'RPL27', 'RPL32', 'AGXT', 'UGT2B4', 'RPL18A', 'SERPIND1', 'HSPA1A', 'RPL23', 'FAU', 'RPS7', 'RPL24', 'CD74', 'BHMT', 'RPL34', 'MT1F', 'DDT', 'SULT2A1', 'RPS23', 'SLC27A5', 'SDS', 'RPS5', 'RPL6', 'HBA1', 'CFI', 'RPSA', 'ACAT1', 'RPS26', 'AADAC', 'MST1', 'ATP5ME', 'CST3', 'RPL4', 'HPN', 'IL32', 'FBP1', 'RDH16', 'RPL10A', 'ITIH3', 'CYP4A11', 'RACK1', 'PRDX1', 'RPL5', 'TDO2', 'COX6A1', 'SERPINA6', 'PRAP1', 'ATP5PF', 'SPINK1', 'GPX4', 'AKR1C4', 'RPL8', 'ADH6', 'HSPB1', 'GLYAT', 'PCK1', 'FMO5', 'EDF1', 'ACAA1', 'LY6E', 'GSTO1', 'C8B', 'SLC22A1', 'C6', 'PROC', 'AKR1C1', 'PON3', 'CYP27A1', 'ATP5MF', 'GSTM1', 'ATP5F1B', 'ASGR2', 'IGFBP2', 'PTGR1', 'NDUFB1', 'ATP5MK', 'KRT18', 'REEP6', 'RPS4X', 'C8G', 'SERPINA4', 'GLYATL1', 'H3-3A', 'SLCO1B1', 'TIMP1', 'BCHE', 'ATF4', 'SPP2', 'CDO1', 'PFDN5', 'HLA-B', 'SERPINA11', 'C2', 'CSTB', 'NDUFA13', 'MASP2', 'TOMM7', 'HLA-C', 'ATP5MC2', 'APOM', 'AKR1C2', 'CTSD', 'DPYS', 'LECT2', 'C4BPB', 'EEF1D', 'DCN', 'CD14', 'ATP5PD', 'NDUFV2', 'NDUFA1', 'C5', 'UBL5', 'ATP5F1A', 'THRSP', 'SEM1', 'ANGPTL8', 'BHMT2', 'SLC10A1', 'HAO2', 'MRPL41', 'HLA-A')


def _build_sc1_baseline_rna_text() -> str:
    lines = ["Gene_Symbol,TPM"]
    for g in _SC1_LET7_TARGETS:
        lines.append(f"{g},80.0")
    for g in _SC1_MIR155_TARGETS:
        lines.append(f"{g},80.0")
    for g in _SC1_BG_GENES:
        lines.append(f"{g},500.0")
    lines.append("GAPDH,975000.0")
    return "\n".join(lines) + "\n"


def _build_sc3_effect_table_text() -> str:
    lines = ["Gene_Symbol,log2FC,SE"]
    for i, g in enumerate(_SC3_ACTIVE_MIR15_GENES):
        lines.append(f"{g},{-0.72 + ((i % 5) - 2) * 0.012:.3f},0.05")
    for i, g in enumerate(_SC3_INERT_GENES):
        lines.append(f"{g},{((i % 5) - 2) * 0.012:.3f},0.05")
    return "\n".join(lines) + "\n"


# Four 1-click Live Discovery Showcases (`4大非線形現象`) demonstrating capabilities impossible in static tools
SIGNATURE_DISCOVERY_SHOWCASES: tuple[dict[str, Any], ...] = (
    {
        "id": "showcase_indirect_derepression",
        "badge": "現象 1 · 有限AGO2装填競合",
        "title": "miR-155 Mimic導入による let-7 標的 HMGA2 の逆説的脱抑制上昇 (≥1.5×↑)",
        "subtitle": "静的予測=0（miR-155結合部位なし）の癌遺伝子群が、内因性let-7のAGO2追い出しにより ≥1.5× 上昇する機構を定量分解",
        "whyUnique": "TargetScan / miRDB はシード非保有遺伝子にスコア 0 しか返せませんが、MiRAGE は有限な細胞内 AGO2 枠の奪い合いから HMGA2・IGF2BP1 等の上昇遺伝子群と特異性スイートスポット濃度を定量予測します。",
        "step1": {
            "tissue": "ovary",
            "condition": "cancer",
            "inputType": "ngs",
            "pastedText": (
                "miRNA,expression\n"
                "hsa-let-7a-5p,75000\n"
                "hsa-let-7b-5p,20000\n"
                "hsa-miR-21-5p,5000\n"
                "hsa-miR-155-5p,20\n"
            ),
            "baselineRnaText": _build_sc1_baseline_rna_text(),
            "options": {
                "presetProfile": "paper_benchmark_v1_25_6",
                "matchingMode": "continuous_langmuir",
                "maxMirnaMolecules": 5_760,
                "maxMrnaMolecules": 120_000,
                "stoichiometryRatio": 0.048,
                "activeMirnaFraction": 0.92,
                "observedCellularAgo2OccupancyFraction": 0.92,
                "ago2LoadingMode": "calibrated",
                "continuousSurvivalFormula": "coupled_steady_state_kinetic",
                "closeSiteInteractionMode": "boltzmann_cooperative_13nt",
                "nonconservedSeedSpongeFraction": 0.0,
                "apoAgo2TurnoverRatio": 2.5,
            },
        },
        "step2Option": "mirna_perturbation",
        "step2Payload": {
            "mirna": "hsa-miR-155-5p",
            "effect": "mimic_50pct",
            "tfCascadeMode": "off",
            "evaluateDoseStability": False,
        },
    },
    {
        "id": "showcase_5p_isomir_rewiring",
        "badge": "現象 2 · 5′ isomiR シード再配線",
        "title": "同一前駆体 5′ 切断ずれ (+1 nt: miR-142-3p.1→.2) による MID 装填×標的スイッチ",
        "subtitle": "5′第1塩基 (5′-U→5′-G) のAGO2親和性差と g2–g8 シード移動を同一ヘアピン質量保存則で同時計算",
        "whyUnique": "標準成熟体のみを扱う静的DBとは異なり、5′ 末端 1 nt シフトによる PKN2・ZEB2・CFL2 の脱抑制と新生 MRE 獲得を、前駆体供給総量を保存したまま同時平衡計算します。",
        "step1": {
            "tissue": "bone_marrow",
            "condition": "normal",
            "inputType": "ngs",
            "pastedText": (
                "miRNA,expression\n"
                "hsa-miR-142-3p.1,55000\n"
                "hsa-let-7a-5p,18000\n"
                "hsa-miR-21-5p,12000\n"
            ),
            "options": {
                "presetProfile": "paper_benchmark_v1_25_6",
                "matchingMode": "continuous_langmuir",
                "maxMirnaMolecules": 5_760,
                "maxMrnaMolecules": 120_000,
                "stoichiometryRatio": 0.048,
                "activeMirnaFraction": 0.90,
                "observedCellularAgo2OccupancyFraction": 0.90,
                "ago2LoadingMode": "calibrated",
                "cdsDecoyDemandFraction": 0.06,
                "nonconservedSeedSpongeFraction": 0.0,
                "postBindingEfficacyMode": "context_scaled",
            },
        },
        "step2Option": "isomir",
        "step2Payload": {
            "originalMirna": "hsa-miR-142-3p.1",
            "isomirA": "hsa-miR-142-3p.2",
            "percentA": 50,
        },
    },
    {
        "id": "showcase_reverse_driver_vs_shadow",
        "badge": "現象 3 · 多ファミリー逆推定 (FWL)",
        "title": "miR-15/16 活性化と重複 miR-503 偽陽性の同時逆推定による条件付き分離",
        "subtitle": "375遺伝子効果表において、標的の90%超を共有する miR-503 を棄却し真の責任ドライバー miR-15/16 のみを特定",
        "whyUnique": "単独濃縮検定 (GSEA / camera) では共有標的に引きずられて miR-503 も強有意になりますが、Reverse MiRAGE はフルランク FWL 同時逆推論で真のドライバーのみを有意と判定します。",
        "step1": {
            "tissue": "liver",
            "condition": "normal",
            "inputType": "ngs",
            "pastedText": (
                "miRNA,expression\n"
                "hsa-miR-16-5p,15000\n"
                "hsa-miR-503-5p,1800\n"
                "hsa-let-7a-5p,25000\n"
                "hsa-miR-122-5p,35000\n"
            ),
            "options": {
                "matchingMode": "continuous_langmuir",
                "activeMirnaFraction": 0.85,
            },
        },
        "step2Option": "reverse_mirage",
        "step2Payload": {
            "reverseInputMode": "effect_table",
            "effectTableText": _build_sc3_effect_table_text(),
            "perturbationScope": "acute_single_perturbation",
        },
    },
    {
        "id": "showcase_saturation_and_apa_flip",
        "badge": "現象 4 · 用量相転移×治療窓",
        "title": "miR-155 Mimic 用量曲線 (5%–50%) における直接抑制プラトーと脱抑制毒性相転移",
        "subtitle": "低用量(10–15%)では直接標的のみを特異的抑制し、高用量(50%)でHMGA2脱抑制が立ち上がる非線形スイートスポットを可視化",
        "whyUnique": "用量概念を持たない静的TargetScanとは異なり、MiRAGEは5%〜50%装填シェア全域の非線形相転移を解き、オフターゲット脱抑制を最小化する至適治療窓を定量特定します。",
        "step1": {
            "tissue": "ovary",
            "condition": "cancer",
            "inputType": "ngs",
            "pastedText": (
                "miRNA,expression\n"
                "hsa-let-7a-5p,75000\n"
                "hsa-let-7b-5p,20000\n"
                "hsa-miR-21-5p,5000\n"
                "hsa-miR-155-5p,20\n"
            ),
            "baselineRnaText": _build_sc1_baseline_rna_text(),
            "options": {
                "presetProfile": "paper_benchmark_v1_25_6",
                "matchingMode": "continuous_langmuir",
                "maxMirnaMolecules": 5_760,
                "maxMrnaMolecules": 120_000,
                "stoichiometryRatio": 0.048,
                "activeMirnaFraction": 0.92,
                "observedCellularAgo2OccupancyFraction": 0.92,
                "ago2LoadingMode": "calibrated",
                "continuousSurvivalFormula": "coupled_steady_state_kinetic",
                "closeSiteInteractionMode": "boltzmann_cooperative_13nt",
                "nonconservedSeedSpongeFraction": 0.0,
                "apoAgo2TurnoverRatio": 2.5,
            },
        },
        "step2Option": "dose_response",
        "step2Payload": {
            "mirna": "hsa-miR-155-5p",
            "modality": "mimic",
            "tfCascadeMode": "off",
        },
    },
    {
        "id": "showcase_cell_context_shapley",
        "badge": "現象 5 · 細胞文脈パラドックス (2^3 Shapley)",
        "title": "同一 miR-155 Mimic 導入が細胞背景間で応答反転する理由の 2^3=8 Shapley 厳密分解",
        "subtitle": "内因性miRNome組成 (M)・背景mRNAスポンジ場 (T)・実効AGO2:mRNA量比 (R) への閉形式帰属 (加法残差=0)",
        "whyUnique": "同じmiRNA摂動でも細胞株間で標的応答が反転する細胞文脈パラドックスを、2^3=8反実仮想平衡キューブから miRNome・mRNAスポンジ・化学量論の3因子へ厳密Shapley分解します。",
        "step1": {
            "tissue": "ovary",
            "condition": "cancer",
            "inputType": "ngs",
            "pastedText": (
                "miRNA,expression\n"
                "hsa-let-7a-5p,75000\n"
                "hsa-let-7b-5p,20000\n"
                "hsa-miR-21-5p,5000\n"
                "hsa-miR-155-5p,20\n"
            ),
            "baselineRnaText": _build_sc1_baseline_rna_text(),
            "options": {
                "presetProfile": "paper_benchmark_v1_25_6",
                "matchingMode": "continuous_langmuir",
            },
        },
        "step2Option": "diff_rewire",
        "step2Payload": {
            "stateAName": "Epithelial_Low_Sponge",
            "stateBName": "Mesenchymal_High_Sponge",
            "mirna": "hsa-miR-155-5p",
            "effect": "mimic_35pct",
            "tissueA": "liver",
            "tissueB": "ovary",
            "condition": "cancer",
        },
    },
)
