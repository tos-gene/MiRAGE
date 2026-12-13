"""Shared pure-domain constants and structural configuration defaults for MiRAGE (`R-15`).

Leaf module with zero internal dependencies, allowing all `mirage_core` engines to share canonical
defaults and transcription-factor catalogs without circular imports or lazy proxy indirection.
"""
from __future__ import annotations

DEFAULT_MAX_MIRNA_MOLECULES = 12_000
DEFAULT_MAX_MRNA_MOLECULES = 250_000
DEFAULT_STOICHIOMETRY_RATIO = DEFAULT_MAX_MIRNA_MOLECULES / DEFAULT_MAX_MRNA_MOLECULES
DEFAULT_ACTIVE_MIRNA_FRACTION = 0.5
DEFAULT_AGO2_IP_REPLICATE_AGGREGATION_MODE = "biological_replicates"
DEFAULT_CLOSE_SITE_INTERACTION_MODE = "none"
DEFAULT_CONTINUOUS_SURVIVAL_FORMULA = "additive_log_efficacy"
DEFAULT_COUPLED_KINETIC_CALIBRATION_MODE = "baseline_calibrated"
DEFAULT_POST_BINDING_EFFICACY_MODE = "context_scaled"
DEFAULT_AMPLITUDE_CALIBRATION_MODE = "raw_biophysical"
DEFAULT_BACKGROUND_SINK_MODE = "isolated_per_guide"
DEFAULT_COUNTERFACTUAL_EQUILIBRIUM_MODE = "fixed_endpoint_activities"
DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY = 0.35
DEFAULT_APO_AGO2_TURNOVER_RATIO = 1.0
DEFAULT_REPRESSION_STRENGTH = 0.8
DEFAULT_REPRESSION_MODE = "cooperative"
DEFAULT_RANK_COUPLING_BETA = 1.5
DEFAULT_AGO2_LOADING_MODE = "calibrated"
DEFAULT_AGO2_POOL_MODE = "proportional"
DEFAULT_TF_CASCADE_MODE = "auto"
MAX_EXACT_ISOFORM_LFP_AMBIGUOUS_SITES = 8

AGO2_5P_NT_AFFINITY: dict[str, float] = {
    "U": 1.00,
    "A": 0.94,
    "C": 0.62,
    "G": 0.58,
}

POST_TRANSCRIPTIONAL_AND_CELL_CYCLE_COFACTORS: frozenset[str] = frozenset(
    {
        "AGO2", "DICER1", "DROSHA", "TNRC6A", "TNRC6B",
        "LIN28A", "LIN28B", "IGF2BP1", "IGF2BP2", "IGF2BP3", "YTHDF2", "ELAVL1", "QKI", "PTBP1", "RBFOX2",
        "MDM2", "CDKN1A", "CDKN1B", "CDKN2A",
    }
)

HUMAN_TF_REGULATORS: frozenset[str] = frozenset(
    {
        "MYC", "MYCN", "MYCL", "MAX", "MXI1", "HMGA1", "HMGA2",
        "ZEB1", "ZEB2", "SNAI1", "SNAI2", "TWIST1", "TWIST2",
        "E2F1", "E2F2", "E2F3", "E2F4", "E2F5", "E2F6", "E2F7", "E2F8", "RB1", "RBL1", "RBL2",
        "TP53", "TP63", "TP73",
        "STAT1", "STAT2", "STAT3", "STAT4", "STAT5A", "STAT5B", "STAT6",
        "IRF1", "IRF2", "IRF3", "IRF4", "IRF5", "IRF7", "IRF8", "IRF9",
        "FOXO1", "FOXO3", "FOXO4", "FOXM1", "FOXA1", "FOXA2", "FOXA3", "FOXP1", "FOXP2", "FOXP3", "FOXC1", "FOXC2", "FOXK1", "FOXK2",
        "HIF1A", "EPAS1", "ARNT",
        "JUN", "JUNB", "JUND", "FOS", "FOSB", "FOSL1", "FOSL2", "ATF1", "ATF2", "ATF3", "ATF4", "ATF6", "CREB1", "CREBBP", "EP300",
        "SP1", "SP2", "SP3", "SP4", "KLF2", "KLF4", "KLF5", "KLF6", "KLF9", "KLF10", "KLF11", "KLF12", "KLF13", "KLF15", "KLF17",
        "ETS1", "ETS2", "ERG", "FLI1", "ELK1", "ELK3", "ELK4", "ETV1", "ETV4", "ETV5", "ETV6", "SPI1", "GABPA",
        "GATA1", "GATA2", "GATA3", "GATA4", "GATA6", "TAL1", "LMO2", "RUNX1", "RUNX2", "RUNX3", "CBFB",
        "CEBPA", "CEBPB", "CEBPD", "CEBPE", "CEBPG",
        "RELA", "RELB", "REL", "NFKB1", "NFKB2",
        "SMAD1", "SMAD2", "SMAD3", "SMAD4", "SMAD5", "SMAD7",
        "CTNNB1", "TCF7", "TCF7L1", "TCF7L2", "LEF1",
        "YAP1", "WWTR1", "TEAD1", "TEAD2", "TEAD3", "TEAD4",
        "NOTCH1", "NOTCH2", "NOTCH3", "RBPJ", "HES1", "HEY1", "HEY2",
        "SOX2", "SOX4", "SOX9", "SOX10", "SOX11", "SOX17", "POU5F1", "NANOG", "PRDM1", "PRDM14", "BCL6", "BCL11A", "BCL11B", "HIC2",
        "PAX2", "PAX3", "PAX5", "PAX6", "PAX8",
        "HOXA5", "HOXA7", "HOXA9", "HOXA10", "HOXB4", "HOXB7", "HOXC6", "HOXC9", "HOXD9", "HOXD10", "MEIS1", "PBX1", "CDX2",
        "ESR1", "ESR2", "AR", "PGR", "NR3C1", "PPARG", "PPARA", "PPARD", "RARA", "RARB", "RARG", "RXRA", "RXRB", "VDR", "HNF4A", "HNF1A", "HNF1B", "NR1H2", "NR1H3", "NR1H4",
        "MITF", "TFEB", "TFE3", "USF1", "USF2", "SREBF1", "SREBF2", "MLXIP", "MLXIPL",
        "NFE2L2", "BACH1", "BACH2", "MAFF", "MAFG", "MAFK", "MAFB",
        "YY1", "CTCF", "REST", "SIN3A", "EZH2", "SUZ12", "EED", "BMI1", "DNMT1", "DNMT3A", "DNMT3B", "TET1", "TET2",
        "WT1", "EGR1", "EGR2", "EGR3", "GLI1", "GLI2", "GLI3",
        "MEF2A", "MEF2C", "MEF2D", "MYOD1", "MYOG", "NKX2-1", "NKX2-5", "NKX3-1", "TBX2", "TBX3", "TBX5", "TBX21", "EOMES",
    }
)
