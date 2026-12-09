"""MiRAGE v1.25.2 Modular Scientific & Systems Core (`mirage_core`).

Provides clean modular access to:
- `atlas_sidecar`: Zero-pickle (`allow_pickle=False`) dual-backend `.npz` biophysical sidecar atlas
  supplying row-stochastic human 3'UTR Markov non-conserved seed sponge capacities (`S1`),
  cell-lineage cytoplasmic `pM` stoichiometry (`S2`), `ln K_D`-orthogonalized post-binding decay efficacy
  with physical 3'UTR distance decay (`S3`), provenance-tiered human mRNA basal half-lives (`S4`),
  canonical Ensembl GRCh38 3'UTR sequences + precomputed Turner (2004) McCaskill opening energies (`L8`),
  and PMID/tier-annotated signed CollecTRI/DoRothEA/TRRUST TF->target regulons (`S5`) while keeping `reference.sqlite` immutable.
- `biophysics`: Unified single-Hamiltonian 1D Boltzmann transfer-matrix partition function with
  7-nt inter-seed hard-core steric clash (`<= 15-nt` AGO2 footprint), smooth 8-35 nt TNRC6 cooperativity in `ln Z`,
  unified non-overlapping `S1+CDS` decoy buffering, zero-parameter physical `L8` ribosome/stem-opening accessibility,
  ZSWIM8 TDMD trigger turnover coupling, and synthesis-ceiling calibration.
- `coupled_isoform_fast` & `site_store_csr`: Zero-tuple `MIRCSR02` `mmap` expressed-gene slice extraction (`E1`) and
  residual-certified single-gene coupled isoform fast solver (`E2`) with threshold guard-band delegation.
- `disambiguation`: Strict calibrated-column TargetScan Quadrant-II zero-site blind-spot summary (`D1`),
  Target Titration Index & discordant mechanism sensors (`D2`), three-way blinded experimental triage,
  unfabricated `EXT-03` preregistration & 4-arm mediation templates (`D5`), and SVD contrast-estimable
  Reverse MiRAGE D-optimal experimental disambiguation (`D6`).
- `pipeline`: Decoupled in-memory scientific stages (`solve_equilibrium`, `estimate_effects`, `classify_candidates`, `export_files`).
- `bigwig_pure`: Pure-Python kent BigWig v4 binary B+-tree + zlib R-tree interval coverage reader (`EXT-02`).
- `equilibrium`, `reverse_inference`, `dose_nlme`, `mediation`, `presets`, `protocol_card`, `sdk`, `cli`.
"""
from __future__ import annotations

MODEL_VERSION = "1.25.2"
CODE_PROVENANCE_VERSION = "MiRAGE-1.25.2"
ANALYSIS_STATE_SCHEMA_VERSION = 31

__version__ = MODEL_VERSION

__all__ = [
    "MODEL_VERSION",
    "CODE_PROVENANCE_VERSION",
    "ANALYSIS_STATE_SCHEMA_VERSION",
    "MirageEngine",
    "build_wetlab_protocol_card",
    "solve_equilibrium",
    "estimate_effects",
    "classify_candidates",
    "export_files",
    "extract_expression_from_anndata_grouped",
    "compare_cell_states",
    "__version__",
]


def __getattr__(name: str):
    if name in {"MirageEngine", "extract_expression_from_anndata_grouped"}:
        from mirage_core import sdk as _sdk

        return getattr(_sdk, name)
    if name == "build_wetlab_protocol_card":
        from mirage_core.protocol_card import build_wetlab_protocol_card

        return build_wetlab_protocol_card
    if name == "compare_cell_states":
        from mirage_core.sc_rewiring import compare_cell_states

        return compare_cell_states
    if name in {"solve_equilibrium", "estimate_effects", "classify_candidates", "export_files"}:
        from mirage_core import pipeline as _pipeline

        return getattr(_pipeline, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
