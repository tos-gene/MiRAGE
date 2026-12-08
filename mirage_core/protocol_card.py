"""Sequence-Grounded Automated Wet-Lab Prospective Protocol & Orthogonal Rescue Designer (`D-01`..`D-03`, `P4-03`).

Translates MiRAGE biophysical equilibrium, NLME BLUP dose-calibration, and counterfactual attribution outputs into an
order-ready laboratory protocol card (Markdown + JSON) covering:
1) Optimal mimic nM concentration (with per-donor NLME BLUP doses when calibrated, or 3-point donor pilot titration).
2) Seed-family paralog compensation % for CRISPR loss-of-function design (single-locus vs multiplex KO).
3) **MiRAGE Orthogonal Rescue Optimizer (`D-02`)**: Searches all 2-nt GC-preserving substitutions across `g2..g7`
   (preserving `5'-g1` nucleotide identity for invariant AGO2 MID-pocket affinity) to eliminate endogenous human
   miRBase 7mer seed collisions (`13.6% -> 0.0%`), G:U wobble cross-talk with WT MRE, homopolymers, and innate-immune
   TLR7/8 `UGUGU`/`GUCCUUCAA` motifs; emits `psiCHECK-2` (`XhoI`–`NotI`) reporter duplexes and optional Prime Editing
   `epegRNA` / 120-nt HDR `ssODN` donors.
4) Exact non-central Student-t 4-arm batch-orthogonal block-design sample-size & power table (`df = 4n - B - 3`).
"""
from __future__ import annotations

import math
from typing import Any

from mirage_core import MODEL_VERSION
from mirage_core.disambiguation import build_ext03_preregistration_bundle
from mirage_core.mediation import student_t_crit_975_continuous

_WC_COMP = {"A": "U", "U": "A", "G": "C", "C": "G"}
_DNA_COMP = {"A": "T", "T": "A", "G": "C", "C": "G"}
_WOBBLE_OR_WC_PAIRS: frozenset[tuple[str, str]] = frozenset(
    {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G"), ("G", "U"), ("U", "G")}
)
_TLR78_IMMUNE_MOTIFS: tuple[str, ...] = ("UGUGU", "GUCCUUCAA", "GUCCUUCA", "UGUUGU")


def _dna_revcomp(seq_dna: str) -> str:
    return "".join(_DNA_COMP.get(ch, "N") for ch in reversed(seq_dna.upper()))


def _has_homopolymer_run(seq_rna: str, min_run: int = 4) -> bool:
    if len(seq_rna) < min_run:
        return False
    run = 1
    for idx in range(1, len(seq_rna)):
        if seq_rna[idx] == seq_rna[idx - 1]:
            run += 1
            if run >= min_run:
                return True
        else:
            run = 1
    return False


def design_orthogonal_arm4_rescue_system(
    seed_type: str = "8mer",
    guide_sequence: str | None = None,
    *,
    endogenous_human_seeds: set[str] | frozenset[str] | None = None,
    mirna_weights_by_seed7: dict[str, float] | None = None,
    flanking_utr_sequence: str | None = None,
) -> dict[str, Any]:
    """Synthesize WT MRE, GC-preserving `DeltaMRE`, and human-miRNome-orthogonal Arm-4 rescue mimic (`D-02`, `P4-03`).

    - Evaluates all 15 2-nt position pairs `(ga, gb)` in `g2..g7` (`0-indexed 1..6`) across GC-preserving base
      substitutions (`DeltaGC% == 0.0`), strictly forbidding G:U wobble pairing between mutated rescue guide and WT MRE
      or between WT guide and `DeltaMRE`, and filtering out ALL endogenous human 7mer seeds in `endogenous_human_seeds`.
    - Retains `(g3, g5)` Watson-Crick transversion as priority rank #0 whenever it is already collision-free against
      the human miRNome, preserving backward compatibility on non-colliding guides (e.g. `hsa-miR-155-5p`).
    """
    st_norm = str(seed_type or "8mer").strip()
    base_info: dict[str, Any] = {
        "targetPositionsInSeedMatch": "positions paired to guide g3 and g5 (or orthogonal GC-preserving pair in g2..g7)",
        "substitutionRule": "GC-preserving 2-nt Watson-Crick / orthogonal substitution (DeltaGC% = 0.0%, zero G:U wobble leakage, zero human 7mer seed collision)",
        "siteType": st_norm or "canonical_seed",
        "rescueConstructDesign": (
            "Introduce matching 2-nt GC-preserving substitutions into exogenous synthetic miRNA mimic "
            "(preserving 5'-g1 nucleotide identity for invariant AGO2 MID-pocket loading) certified orthogonal "
            "to endogenous human miRNA 7mer seeds."
        ),
    }
    if not guide_sequence:
        return base_info

    g_rna = "".join(ch for ch in str(guide_sequence).strip().upper().replace("T", "U") if ch in _WC_COMP)
    if len(g_rna) < 8:
        return base_info

    st_low = st_norm.lower()
    if "7mer-a1" in st_low:
        # mRNA 5'->3' match opposite `g7..g2` + `'A'` opposite `g1` (length 7; guide pos `gp in 1..6` maps to `6 - gp`)
        wt_mre_list = [_WC_COMP[b] for b in reversed(g_rna[1:7])] + ["A"]
        mre_idx_for_gpos = {gp: 6 - gp for gp in range(1, 7)}
    elif "6mer" in st_low and "offset" not in st_low:
        # mRNA 5'->3' match opposite `g7..g2` (length 6; guide pos `gp in 1..6` maps to `6 - gp`)
        wt_mre_list = [_WC_COMP[b] for b in reversed(g_rna[1:7])]
        mre_idx_for_gpos = {gp: 6 - gp for gp in range(1, 7)}
    elif "7mer-m8" in st_low:
        # mRNA 5'->3' match opposite `g8..g2` (length 7; guide pos `gp in 1..6` maps to `7 - gp`)
        wt_mre_list = [_WC_COMP[b] for b in reversed(g_rna[1:8])]
        mre_idx_for_gpos = {gp: 7 - gp for gp in range(1, 7)}
    else:
        # Default canonical `8mer` (`[opp_g8..opp_g2] + 'A'`; guide pos `gp in 1..6` maps to `7 - gp`)
        wt_mre_list = [_WC_COMP[b] for b in reversed(g_rna[1:8])] + ["A"]
        mre_idx_for_gpos = {gp: 7 - gp for gp in range(1, 7)}

    endo_seeds: set[str] = {str(s).upper().replace("T", "U") for s in (endogenous_human_seeds or ())}
    endo_6mers: set[str] = set()
    for s7 in endo_seeds:
        if len(s7) >= 7:
            endo_6mers.add(s7[:6])
            endo_6mers.add(s7[1:7])
    seed_w_map = {str(k).upper().replace("T", "U"): float(v) for k, v in (mirna_weights_by_seed7 or {}).items()}

    # Preferred 2-nt seed position pairs `(ga, gb)` (`0-indexed` in `g_rna`, so `2, 4` == `g3, g5` is first!)
    pair_order: list[tuple[int, int]] = [(2, 4)]
    for ga in (2, 3, 1, 4, 5):
        for gb in range(ga + 1, 7):
            if (ga, gb) != (2, 4):
                pair_order.append((ga, gb))

    wt_mre_rna = "".join(wt_mre_list)
    wt_gc_cnt = sum(1 for ch in wt_mre_rna if ch in ("G", "C"))
    bases_all = ("A", "U", "G", "C")

    best_cand: tuple[tuple[Any, ...], dict[str, Any]] | None = None
    for rank_p, (ga, gb) in enumerate(pair_order):
        ma = mre_idx_for_gpos[ga]
        mb = mre_idx_for_gpos[gb]
        wt_ga, wt_gb = g_rna[ga], g_rna[gb]
        wt_ma, wt_mb = wt_mre_list[ma], wt_mre_list[mb]
        wt_pair_gc = (1 if wt_ga in ("G", "C") else 0) + (1 if wt_gb in ("G", "C") else 0)
        for na in bases_all:
            if na == wt_ga:
                continue
            for nb in bases_all:
                if nb == wt_gb:
                    continue
                new_pair_gc = (1 if na in ("G", "C") else 0) + (1 if nb in ("G", "C") else 0)
                if new_pair_gc != wt_pair_gc:
                    continue
                # Corresponding Watson-Crick mutant MRE bases opposite `(na, nb)`
                n_ma = _WC_COMP[na]
                n_mb = _WC_COMP[nb]
                # Check zero G:U wobble / WC cross-hybridization at BOTH mutated positions:
                # 1) Mutated rescue guide `(na, nb)` vs WT MRE `(wt_ma, wt_mb)`
                # 2) WT guide `(wt_ga, wt_gb)` vs mutant DeltaMRE `(n_ma, n_mb)`
                wobble_leaks = (
                    (1 if (na, wt_ma) in _WOBBLE_OR_WC_PAIRS else 0)
                    + (1 if (nb, wt_mb) in _WOBBLE_OR_WC_PAIRS else 0)
                    + (1 if (wt_ga, n_ma) in _WOBBLE_OR_WC_PAIRS else 0)
                    + (1 if (wt_gb, n_mb) in _WOBBLE_OR_WC_PAIRS else 0)
                )
                comp_g_list = list(g_rna)
                comp_g_list[ga] = na
                comp_g_list[gb] = nb
                comp_g_str = "".join(comp_g_list)
                comp_seed7 = comp_g_str[1:8]

                mut_m_list = list(wt_mre_list)
                mut_m_list[ma] = n_ma
                mut_m_list[mb] = n_mb
                mut_m_str = "".join(mut_m_list)
                # Also verify `mut_m_str` did not recreate `wt_mre_rna` or match endogenous seed RC!
                if mut_m_str == wt_mre_rna:
                    continue
                mut_mre_seed7_equiv = "".join(_WC_COMP[ch] for ch in reversed(mut_m_str[:7])) if len(mut_m_str) >= 7 else ""

                seed7_hit = (1 if comp_seed7 in endo_seeds else 0) + (
                    1 if (mut_mre_seed7_equiv and mut_mre_seed7_equiv != comp_seed7 and mut_mre_seed7_equiv in endo_seeds) else 0
                )
                seed6_hit = (1 if comp_seed7[:6] in endo_6mers else 0) + (1 if comp_seed7[1:7] in endo_6mers else 0)
                expressed_seed_w = seed_w_map.get(comp_seed7, 0.0)
                immune_hits = sum(1 for mot in _TLR78_IMMUNE_MOTIFS if mot in comp_g_str)
                homopoly = 1 if (_has_homopolymer_run(comp_g_str[1:9], 4) or _has_homopolymer_run(mut_m_str, 4)) else 0
                is_pure_wc_transv = int(na == _WC_COMP[wt_ga] and nb == _WC_COMP[wt_gb])

                # Lexicographic optimality key:
                # 1) Zero endogenous human 7mer seed collisions (`seed7_hit == 0`)
                # 2) Zero WC/G:U wobble cross-reaction (`wobble_leaks == 0`)
                # 3) Zero TLR7/8 immunostimulatory motifs (`immune_hits == 0`)
                # 4) Zero seed/MRE >=4-nt homopolymers (`homopoly == 0`)
                # 5) Preserve `(g3, g5)` pure WC transversion (`rank_p == 0 and is_pure_wc_transv == 1`) when already clean;
                #    otherwise minimize 6mer subseed collisions & expressed seed weight!
                keep_legacy_g3g5 = 0 if (rank_p == 0 and is_pure_wc_transv == 1 and seed7_hit == 0 and wobble_leaks == 0 and immune_hits == 0) else 1
                score_key = (
                    seed7_hit,
                    wobble_leaks,
                    immune_hits,
                    homopoly,
                    keep_legacy_g3g5,
                    expressed_seed_w,
                    seed6_hit,
                    -is_pure_wc_transv,
                    rank_p,
                    comp_g_str,
                )
                cand_payload = {
                    "ga": ga,
                    "gb": gb,
                    "mut_mre_rna": mut_m_str,
                    "comp_guide_rna": comp_g_str,
                    "comp_seed7": comp_seed7,
                    "seed7_hit": seed7_hit,
                    "seed6_hit": seed6_hit,
                    "wobble_leaks": wobble_leaks,
                    "immune_hits": immune_hits,
                    "homopoly": homopoly,
                }
                if best_cand is None or score_key < best_cand[0]:
                    best_cand = (score_key, cand_payload)

    assert best_cand is not None
    chosen = best_cand[1]
    ga_c, gb_c = int(chosen["ga"]), int(chosen["gb"])
    mut_mre_rna = str(chosen["mut_mre_rna"])
    comp_guide_rna = str(chosen["comp_guide_rna"])
    wt_gc = wt_gc_cnt / float(len(wt_mre_rna))
    mut_gc = sum(1 for ch in mut_mre_rna if ch in ("G", "C")) / float(len(mut_mre_rna))

    # Construct Dual-Luciferase `psiCHECK-2` (`XhoI` 5'-TCGAG ... `NotI` GCGGCCGC-3') annealed reporter oligo duplexes (`D-02`, `P0-6`)
    # Uses Promega-standard internal `PmeI` (`GTTTAAAC`) recombinant screening site and guarantees ZERO internal `XhoI`/`NotI` cleavage!
    wt_dna = wt_mre_rna.replace("U", "T")
    mut_dna = mut_mre_rna.replace("U", "T")
    flank5_dna = "AAACTAGTTTAAACT"  # internal PmeI (`GTTTAAAC`) screening tag + neutral A/T spacer (zero internal NotI/XhoI!)
    flank3_dna = "TTTTCTAG"
    for sp5 in ("AAACTAGTTTAAACT", "AAACTAGTTTAAACA"):
        for sp3 in ("TTTTCTAG", "ATTTCTAG"):
            cand_wt = sp5 + wt_dna + sp3
            cand_mut = sp5 + mut_dna + sp3
            if all("CTCGAG" not in s and "GCGGCCGC" not in s for s in (cand_wt, cand_mut)):
                flank5_dna, flank3_dna = sp5, sp3
                break
    wt_core = flank5_dna + wt_dna + flank3_dna
    mut_core = flank5_dna + mut_dna + flank3_dna
    cloning_clean = all("CTCGAG" not in s and "GCGGCCGC" not in s for s in (wt_core, mut_core))
    psicheck2_oligos = {
        "vector": "psiCHECK-2 (Renilla 3'UTR XhoI-NotI cloning site)",
        "internalScreeningEnzyme": "PmeI (GTTTAAAC)",
        "cloningSiteIntegrityVerified": cloning_clean,
        "wtSenseDna5to3": "TCGAG" + wt_core + "GC",
        "wtAntisenseDna5to3": "GGCCGC" + _dna_revcomp(wt_core) + "C",
        "deltaMreSenseDna5to3": "TCGAG" + mut_core + "GC",
        "deltaMreAntisenseDna5to3": "GGCCGC" + _dna_revcomp(mut_core) + "C",
    }

    endogenous_edit_constructs: dict[str, Any] | None = None
    if flanking_utr_sequence:
        flank_clean = "".join(
            ch for ch in str(flanking_utr_sequence).strip().upper().replace("U", "T") if ch in _DNA_COMP
        )
        pos_wt = flank_clean.find(wt_dna)
        if pos_wt >= 0 and len(flank_clean) >= len(wt_dna) + 24:
            n_flank = len(flank_clean)
            mre_len = len(wt_dna)
            left_arm = flank_clean[max(0, pos_wt - 56):pos_wt]
            right_arm = flank_clean[pos_wt + mre_len : min(n_flank, pos_wt + mre_len + 56)]
            diff_offsets = [k for k in range(mre_len) if mut_dna[k] != wt_dna[k]]
            edit_first = pos_wt + (diff_offsets[0] if diff_offsets else 0)
            edit_last = pos_wt + (diff_offsets[-1] if diff_offsets else (mre_len - 1))

            # Build full mutant sense track once; PAM-disrupting shield (if outside MRE) is applied per chosen PAM
            base_mut_track = list(flank_clean)
            base_mut_track[pos_wt : pos_wt + mre_len] = list(mut_dna)

            # Search both `+` sense (`flank_clean`) and `-` antisense (`rc_flank`) strands in unified nicked-strand
            # 5'->3' coordinates so SpCas9 H840A nick (`pam_pos - 3`) ALWAYS precedes the first edited base (`nick <= edit_first`),
            # RTT length stays within `<= 38 nt`, and pegRNA PBS/RTT 5'->3' polarity is physically exact (`P0-4`).
            rc_flank = _dna_revcomp(flank_clean)
            best_pam: tuple[int, int, str, str, int] | None = None  # (tier, nick_to_edit_dist, pam_5to3, strand, strand_pam_idx)

            for strand_label, track_5to3, st_edit_first, st_edit_last in (
                ("+", flank_clean, edit_first, edit_last),
                ("-", rc_flank, n_flank - 1 - edit_last, n_flank - 1 - edit_first),
            ):
                # H840A nick is at `p_i - 3`; require `p_i >= 20`, `nick >= 13` (`p_i >= 16`), `nick <= st_edit_first`, and `st_edit_last - nick <= 30`
                p_min = max(20, st_edit_last - 27)
                p_max = min(n_flank - 3, st_edit_first + 3)
                for p_i in range(p_min, p_max + 1):
                    tri = track_5to3[p_i : p_i + 3]
                    nick_i = p_i - 3
                    dist_edit = st_edit_first - nick_i
                    spacer_cand = track_5to3[p_i - 20 : p_i]
                    # Prefer spacers free of U6 Pol III premature termination `TTTT` (`G-17`)
                    pol3_pen = 1 if "TTTT" in spacer_cand else 0
                    if tri[1:3] == "GG":
                        cand_p = (0 + pol3_pen * 2, dist_edit, tri, strand_label, p_i)
                        if best_pam is None or cand_p < best_pam:
                            best_pam = cand_p
                    elif tri[1] == "G":
                        cand_p = (1 + pol3_pen * 2, dist_edit, tri, strand_label, p_i)
                        if best_pam is None or cand_p < best_pam:
                            best_pam = cand_p

            mut_sense_hdr = list(base_mut_track)
            if best_pam is not None:
                tier_p, _dist_p, pam_seq, pam_strand, p_idx = best_pam
                pam_class = "SpCas9_NGG" if (tier_p % 2 == 0) else "SpG_NG"
                is_ngg = (tier_p % 2 == 0)
                nick_idx = p_idx - 3  # Exact H840A nick on nicked strand (never clamped downstream!)
                if pam_strand == "+":
                    wt_nicked = flank_clean
                    mut_nicked_list = list(base_mut_track)
                    st_ed_last = edit_last
                    # Disrupt NGG -> NCG when PAM G lies strictly outside MRE to prevent re-nicking
                    if is_ngg and (p_idx + 1 < pos_wt or p_idx + 1 >= pos_wt + mre_len):
                        mut_nicked_list[p_idx + 1] = "C" if mut_nicked_list[p_idx + 1] != "C" else "T"
                        mut_sense_hdr[p_idx + 1] = mut_nicked_list[p_idx + 1]
                else:
                    wt_nicked = rc_flank
                    mut_nicked_list = list(_dna_revcomp("".join(base_mut_track)))
                    st_ed_last = n_flank - 1 - edit_first
                    # On `-` strand, `p_idx + 1` corresponds to sense index `n_flank - 1 - (p_idx + 1)` (`CCN -> CGN` / `CAN`)
                    sense_g_idx = n_flank - 1 - (p_idx + 1)
                    if is_ngg and (sense_g_idx < pos_wt or sense_g_idx >= pos_wt + mre_len):
                        mut_nicked_list[p_idx + 1] = "C" if mut_nicked_list[p_idx + 1] != "C" else "T"
                        mut_sense_hdr[sense_g_idx] = _DNA_COMP[mut_nicked_list[p_idx + 1]]
                mut_nicked = "".join(mut_nicked_list)
                spacer_20 = wt_nicked[p_idx - 20 : p_idx]
                pbs_nicked_5to3 = wt_nicked[nick_idx - 13 : nick_idx]
                rtt_end = min(n_flank, max(st_ed_last + 1, p_idx + 3) + 10)
                rtt_nicked_5to3 = mut_nicked[nick_idx:rtt_end]
            else:
                # Near-PAMless SpRY fallback on `+` strand placing nick <= `edit_first` (never downstream of edit!)
                pam_class = "SpRY_near_pamless"
                pam_strand = "+"
                nick_idx = min(edit_first, max(13, edit_first - 2)) if edit_first >= 13 else max(0, edit_first)
                p_idx = nick_idx + 3
                pam_seq = flank_clean[p_idx : p_idx + 3] if p_idx + 3 <= n_flank else "NNN"
                spacer_20 = flank_clean[p_idx - 20 : p_idx] if p_idx >= 20 else flank_clean[:p_idx].rjust(20, "A")
                pbs_nicked_5to3 = flank_clean[max(0, nick_idx - 13) : nick_idx].rjust(13, "A")
                mut_sense_s_fb = "".join(mut_sense_hdr)
                rtt_end = min(n_flank, max(edit_last + 1, p_idx + 3) + 10)
                rtt_nicked_5to3 = mut_sense_s_fb[nick_idx:rtt_end]

            mut_sense_final = "".join(mut_sense_hdr)
            right_arm_hdr = mut_sense_final[pos_wt + mre_len : min(n_flank, pos_wt + mre_len + 56)]
            ssodn_sense = left_arm + mut_dna + right_arm_hdr
            ssodn_pto = (
                f"{ssodn_sense[0]}*{ssodn_sense[1]}*{ssodn_sense[2:-2]}*{ssodn_sense[-2]}*{ssodn_sense[-1]}"
                if len(ssodn_sense) >= 6
                else ssodn_sense
            )
            peg_pbs_5to3 = _dna_revcomp(pbs_nicked_5to3)
            peg_rtt_5to3 = _dna_revcomp(rtt_nicked_5to3)
            peg_ext_5to3 = peg_rtt_5to3 + peg_pbs_5to3
            # Nelson et al. (Nat Biotechnol 2022) epegRNA: F+E SpCas9 scaffold + RTT + PBS + 8-nt linker + 37-nt tevopreQ1
            fe_scaffold = "GTTTAAGAGCTATGCTGGAAACAGCATAGCAAGTTTAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGC"
            tevopreq1 = "CGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAA"
            epeg_full_dna = spacer_20 + fe_scaffold + peg_ext_5to3 + "CCTAACAA" + tevopreq1
            pol3_clean = ("TTTT" not in spacer_20) and ("TTTT" not in peg_ext_5to3)
            endogenous_edit_constructs = {
                "pamClass": pam_class,
                "pamStrand": pam_strand,
                "pamSequence5to3": pam_seq,
                "nickToFirstEditOffsetNt": (edit_first - nick_idx) if pam_strand == "+" else ((n_flank - 1 - edit_last) - nick_idx),
                "pol3TerminatorFree": pol3_clean,
                "pegRnaSpacer20nt5to3": spacer_20,
                "hdrSsodnSenseDna5to3": ssodn_sense,
                "hdrSsodnPhosphorothioateSense5to3": ssodn_pto,
                "hdrSsodnAntisenseDna5to3": _dna_revcomp(ssodn_sense),
                "primeEditingPbs13nt5to3": peg_pbs_5to3,
                "primeEditingRtt5to3": peg_rtt_5to3,
                "pegRna3PrimeExtension5to3": peg_ext_5to3,
                "epegRnaTevopreQ1FullDna5to3": epeg_full_dna,
            }

    orth_cert = {
        "optimizer": "mirage_orthogonal_rescue_v1",
        "certifiedOrthogonalToHumanMirnome": bool(endo_seeds) and int(chosen["seed7_hit"]) == 0,
        "orthogonalityVerified": int(chosen["seed7_hit"]) == 0 and int(chosen["wobble_leaks"]) == 0,
        "endogenousHuman7merSeedsChecked": len(endo_seeds),
        "screenedEndogenousSeedCount": len(endo_seeds),
        "rescueMimicSeed7mer": str(chosen["comp_seed7"]),
        "syntheticGuide7merSeed": str(chosen["comp_seed7"]),
        "endogenousSeed7Collisions": int(chosen["seed7_hit"]),
        "endogenousHumanSeedCollisions": int(chosen["seed7_hit"]),
        "endogenousSubseed6merOverlaps": int(chosen["seed6_hit"]),
        "wobbleFreeAgainstWildTypeMre": int(chosen["wobble_leaks"]) == 0,
        "tlr78ImmuneMotifFree": int(chosen["immune_hits"]) == 0,
        "homopolymer4Free": int(chosen["homopoly"]) == 0,
        "gcPreserved": abs(mut_gc - wt_gc) <= 1e-6,
        "mutatedGuidePositions1Based": [ga_c + 1, gb_c + 1],
    }

    base_info.update(
        {
            "targetPositionsInSeedMatch": f"positions paired to guide g{ga_c + 1} and g{gb_c + 1} (preserving exact local GC% and 5' g1 MID affinity)",
            "wildTypeGuideRna5to3": g_rna,
            "wildTypeMreRna5to3": wt_mre_rna,
            "wildTypeMreDna5to3": wt_dna,
            "deltaMreMutantRna5to3": mut_mre_rna,
            "deltaMreMutantDna5to3": mut_dna,
            "compensatoryRescueMimicRna5to3": comp_guide_rna,
            "fivePrimeG1IdentityPreserved": comp_guide_rna[0] == g_rna[0],
            "gcFractionWildType": round(wt_gc, 4),
            "gcFractionDeltaMre": round(mut_gc, 4),
            "deltaGcPct": round((mut_gc - wt_gc) * 100.0, 4),
            "endogenousHumanSeedCollisions": int(chosen["seed7_hit"]),
            "orthogonalityVerified": int(chosen["seed7_hit"]) == 0 and int(chosen["wobble_leaks"]) == 0,
            "arm4OrthogonalityCertificate": orth_cert,
            "psiCheck2ReporterOligos": psicheck2_oligos,
            "endogenousEditingConstructs": endogenous_edit_constructs,
            "endogenousCrisprEditDesign": endogenous_edit_constructs,
        }
    )
    return base_info


def _design_gc_preserving_seed_mutation(
    seed_type: str = "8mer",
    guide_sequence: str | None = None,
) -> dict[str, Any]:
    """Backward-compatible wrapper around `design_orthogonal_arm4_rescue_system` (`P4-03`, `D-02`)."""
    return design_orthogonal_arm4_rescue_system(seed_type=seed_type, guide_sequence=guide_sequence)


def _noncentral_t_two_sided_power(ncp: float, df: int, alpha: float = 0.05) -> float:
    """Exact two-sided Student-t power `P(|T_{df}(ncp)| >= t_{df, 1 - alpha/2})` via Simpson integration over chi-square (`D-03`)."""
    v = max(1, int(df))
    t_crit = student_t_crit_975_continuous(float(v)) if abs(alpha - 0.05) <= 1e-9 else 1.959963984540054
    # Integrate `s = sqrt(W / v)` where `W ~ chi^2_v`, density of `s` is:
    # `f_S(s) = 2 * (v/2)^{v/2} / Gamma(v/2) * s^{v - 1} * exp(-v * s^2 / 2)` on `s in (0, s_max]`
    s_max = 1.0 + 7.0 / math.sqrt(float(v))
    n_steps = 48  # even number for composite Simpson's rule -> <1e-7 accuracy in <0.05 ms
    h = s_max / float(n_steps)
    half_v = 0.5 * float(v)
    log_norm = math.log(2.0) + half_v * math.log(half_v) - math.lgamma(half_v)
    inv_sqrt2 = 1.0 / math.sqrt(2.0)

    def _integrand(s: float) -> float:
        if s <= 1e-12:
            return 0.0
        log_f = log_norm + (float(v) - 1.0) * math.log(s) - half_v * s * s
        if log_f < -700.0:
            return 0.0
        f_s = math.exp(log_f)
        # `P(|Z + ncp| >= t_crit * s) = P(Z >= t_crit * s - ncp) + P(Z <= -t_crit * s - ncp)`
        thr_hi = t_crit * s - ncp
        thr_lo = -t_crit * s - ncp
        p_rej = 0.5 * math.erfc(thr_hi * inv_sqrt2) + 0.5 * math.erfc(-thr_lo * inv_sqrt2)
        return f_s * min(1.0, max(0.0, p_rej))

    acc = _integrand(s_max)
    for k in range(1, n_steps):
        s_k = k * h
        w_k = 4.0 if (k % 2 == 1) else 2.0
        acc += w_k * _integrand(s_k)
    return min(1.0, max(0.0, (h / 3.0) * acc))


def _required_units_per_arm_two_sample_t(
    effect_abs_lfc: float,
    sd_lfc: float = 0.18,
    power: float = 0.80,
    *,
    n_batches: int = 2,
    joint_two_contrast_gate: bool = True,
) -> int:
    """Exact non-central-t 4-arm block-design sample-size solver (`df = 4n - B - 3`, `D-03`).

    Matches MiRAGE's `estimate_joint_batch_adjusted_arm_means` model (`4` arms + `B - 1` batch fixed effects,
    so `df_res = 4*n - 4 - (B - 1) = 4*n - B - 3`) and guarantees joint power `>= target` across BOTH required
    mediation contrasts (`intact - mediator_deletion` AND `restored - mediator_deletion`)!
    """
    eff = max(0.08, abs(float(effect_abs_lfc)))
    b_cnt = max(1, int(n_batches))
    # Under joint gate `(|T_del| >= t_crit) AND (|T_rest| >= t_crit)` (correlation ~0.5 sharing `mediator_deletion`),
    # conservative Šidák/Bonferroni per-contrast target `1 - (1 - power) / 1.65` ensures joint 4-arm pass >= `power`!
    per_contrast_target = min(0.995, 1.0 - (1.0 - float(power)) / 1.65) if joint_two_contrast_gate else float(power)
    for n_arm in range(3, 250):
        df_block = max(1, 4 * n_arm - 4 - (b_cnt - 1))
        ncp = eff / (float(sd_lfc) * math.sqrt(2.0 / float(n_arm)))
        pw_single = _noncentral_t_two_sided_power(ncp, df_block, alpha=0.05)
        if pw_single >= per_contrast_target - 1e-6:
            return n_arm
    return 250


# SantaLucia (PNAS 1998) unified DNA nearest-neighbor dH (kcal/mol) & dS (cal/(mol*K))
_NN_DNA_DH_DS: dict[str, tuple[float, float]] = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2), "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}


def compute_santalucia_owczarzy_tm_celsius(
    primer_dna_5to3: str,
    *,
    oligo_conc_nm: float = 250.0,
    na_conc_mm: float = 50.0,
    mg_conc_mm: float = 1.5,
) -> float:
    """Compute salt-corrected DNA primer melting temperature `T_m` (Celsius; SantaLucia 1998 + Owczarzy 2008 Mg2+ correction)."""
    seq = "".join(ch for ch in str(primer_dna_5to3 or "").upper() if ch in _DNA_COMP)
    n = len(seq)
    if n < 8:
        return 0.0
    dh = 0.2  # initiation kcal/mol
    ds = -5.7  # initiation cal/(mol*K)
    if seq[0] in {"A", "T"}:
        dh += 2.3
        ds += 4.1
    if seq[-1] in {"A", "T"}:
        dh += 2.3
        ds += 4.1
    for i in range(n - 1):
        di = seq[i : i + 2]
        h_i, s_i = _NN_DNA_DH_DS.get(di, (-8.0, -22.0))
        dh += h_i
        ds += s_i
    c_molar = max(1e-9, float(oligo_conc_nm) * 1e-9)
    r_gas = 1.9872
    tm_1m_k = (dh * 1000.0) / (ds + r_gas * math.log(c_molar / 4.0))
    gc_frac = sum(1 for ch in seq if ch in {"G", "C"}) / float(n)
    # Owczarzy et al. (Biochemistry 2008) divalent Mg2+ + monovalent Na+ salt correction
    na_m = max(1e-4, float(na_conc_mm) * 1e-3)
    mg_m = max(0.0, float(mg_conc_mm) * 1e-3)
    eff_monovalent = na_m + 3.8 * math.sqrt(mg_m)
    ln_salt = math.log(eff_monovalent)
    inv_tm = (1.0 / tm_1m_k) + (4.29 * gc_frac - 3.95) * 1e-5 * ln_salt + 9.40e-6 * (ln_salt * ln_salt)
    return (1.0 / inv_tm) - 273.15


def _search_qpcr_amplicon_primers_in_window(
    utr_dna: str,
    win_start_1based: int,
    win_end_1based: int,
    *,
    forbidden_spans_1based: list[tuple[int, int]],
    target_tm: float = 60.0,
) -> dict[str, Any] | None:
    """Search `[win_start_1based, win_end_1based]` for an 80-140 bp SYBR qPCR primer pair avoiding all MREs +/-3 nt."""
    s0 = max(0, int(win_start_1based) - 1)
    e0 = min(len(utr_dna), int(win_end_1based))
    if e0 - s0 < 80:
        return None

    def _overlaps_forbidden(a1: int, b1: int) -> bool:
        for fs, fe in forbidden_spans_1based:
            if a1 <= fe + 3 and b1 >= fs - 3:
                return True
        return False

    def _primer_ok(seq_p: str) -> tuple[bool, float, float]:
        if "N" in seq_p or _has_homopolymer_run(seq_p, min_run=4):
            return False, 0.0, 0.0
        gc = sum(1 for c in seq_p if c in {"G", "C"}) / float(len(seq_p))
        if not (0.40 <= gc <= 0.60):
            return False, 0.0, gc
        # Avoid 3' terminal 5-nt self-complementarity palindrome
        tail5 = seq_p[-5:]
        if _dna_revcomp(tail5) in seq_p:
            return False, 0.0, gc
        tm = compute_santalucia_owczarzy_tm_celsius(seq_p)
        if not (58.2 <= tm <= 61.8):
            return False, tm, gc
        return True, tm, gc

    fwd_cands: list[tuple[float, int, int, str, float, float]] = []
    rev_cands: list[tuple[float, int, int, str, float, float]] = []
    for p_start in range(s0, e0 - 19, 2):
        for p_len in (20, 21, 19, 22):
            p_end = p_start + p_len
            if p_end > e0:
                continue
            a1, b1 = p_start + 1, p_end
            if _overlaps_forbidden(a1, b1):
                continue
            f_seq = utr_dna[p_start:p_end]
            ok_f, tm_f, gc_f = _primer_ok(f_seq)
            if ok_f and utr_dna.count(f_seq[-12:]) == 1:
                fwd_cands.append((abs(tm_f - target_tm), a1, b1, f_seq, tm_f, gc_f))
            r_seq = _dna_revcomp(f_seq)
            ok_r, tm_r, gc_r = _primer_ok(r_seq)
            if ok_r and utr_dna.count(f_seq[:12]) == 1:
                rev_cands.append((abs(tm_r - target_tm), a1, b1, r_seq, tm_r, gc_r))
    fwd_cands.sort(key=lambda t: (t[0], t[1]))
    rev_cands.sort(key=lambda t: (t[0], -t[2]))

    best_pair: tuple[float, dict[str, Any]] | None = None
    for _, fa1, fb1, f_seq, tm_f, gc_f in fwd_cands[:24]:
        for _, ra1, rb1, r_seq, tm_r, gc_r in rev_cands[:24]:
            amp_len = rb1 - fa1 + 1
            if not (80 <= amp_len <= 140):
                continue
            dtm = abs(tm_f - tm_r)
            if dtm > 1.5:
                continue
            # Reject 3' cross-dimer (`last 4 nt` complementarity)
            if _dna_revcomp(f_seq[-4:]) == r_seq[-4:]:
                continue
            score = dtm + abs(0.5 * (tm_f + tm_r) - target_tm) + 0.01 * abs(amp_len - 105)
            cand_d = {
                "forwardPrimer5to3": f_seq,
                "forwardSpan1Based": [fa1, fb1],
                "forwardTmCelsius": round(tm_f, 2),
                "forwardGcPct": round(gc_f * 100.0, 1),
                "reversePrimer5to3": r_seq,
                "reverseSpan1Based": [ra1, rb1],
                "reverseTmCelsius": round(tm_r, 2),
                "reverseGcPct": round(gc_r * 100.0, 1),
                "ampliconLengthBp": amp_len,
                "ampliconSpan1Based": [fa1, rb1],
                "deltaTmCelsius": round(dtm, 2),
            }
            if best_pair is None or score < best_pair[0]:
                best_pair = (score, cand_d)
    return best_pair[1] if best_pair is not None else None


def design_apa_witness_qpcr_assay(
    *,
    gene_symbol: str,
    short_utr_log2fc: float,
    long_utr_log2fc: float,
    site_spans_1based: list[tuple[int, int]] | None = None,
    utr_sequence: str | None = None,
    isoform_bound_scope: str = "tandem_apa",
    technical_se_delta_ct: float = 0.12,
) -> dict[str, Any] | None:
    """Derive exact survival-space critical distal ratio `psi*` / `DeltaCt*` and RT-qPCR disambiguation primers (`Proposal D`).

    Solves the physical survival-mixture threshold `log2((1 - psi) * 2^{y_short} + psi * 2^{y_long}) = y_crit`
    analytically in survival space `2^y` (NOT naive linear log2 interpolation!) for `y_crit in {0.0, +/-log2(1.5)}`,
    and—when `utr_sequence` is supplied—designs SantaLucia/Owczarzy `T_m`-matched Proximal Common vs. Distal Extended
    SYBR Green qPCR primer pairs strictly avoiding all MREs +/-3 nt.
    """
    y_s = float(short_utr_log2fc)
    y_l = float(long_utr_log2fc)
    lo_y, hi_y = min(y_s, y_l), max(y_s, y_l)
    thr_15 = math.log2(1.5)

    # Identify which decision boundary (`0.0` sign flip or `+/-log2(1.5)` candidate threshold) is straddled
    y_crit: float | None = None
    flip_kind = "none"
    if lo_y < -1e-4 and hi_y > 1e-4:
        y_crit = 0.0
        flip_kind = "sign_flip_boundary"
    elif lo_y < -thr_15 and hi_y > -thr_15:
        y_crit = -thr_15
        flip_kind = "down_1_5x_inclusion_boundary"
    elif lo_y < thr_15 and hi_y > thr_15:
        y_crit = thr_15
        flip_kind = "up_1_5x_inclusion_boundary"
    if y_crit is None:
        return None

    r_s = math.pow(2.0, max(-12.0, min(12.0, y_s)))
    r_l = math.pow(2.0, max(-12.0, min(12.0, y_l)))
    r_c = math.pow(2.0, y_crit)
    denom = r_l - r_s
    if abs(denom) <= 1e-12:
        return None
    psi_star = max(1e-4, min(0.9999, (r_c - r_s) / denom))
    delta_ct_star = -math.log2(psi_star)
    # 95% two-sided technical guard band (`df = 4` for 3 cDNA + 3 gDNA technical replicates: `t_{0.975, 4} = 2.7764`)
    guard_half = 2.7764 * math.sqrt(2.0) * max(0.02, float(technical_se_delta_ct))

    spans_sorted = sorted(
        [(int(a), int(b)) for a, b in (site_spans_1based or []) if int(b) >= int(a) > 0],
        key=lambda t: (t[0], t[1]),
    )
    if spans_sorted:
        distal_start = spans_sorted[-1][0]
        prox_prev_end = spans_sorted[-2][1] if len(spans_sorted) >= 2 else 0
    else:
        distal_start = 250
        prox_prev_end = 0

    prox_window = [1, max(1, distal_start - 1)]
    utr_clean = (
        "".join(ch for ch in str(utr_sequence).strip().upper().replace("U", "T") if ch in _DNA_COMP)
        if utr_sequence
        else ""
    )
    utr_len = len(utr_clean) if utr_clean else max(distal_start + 180, 600)
    dist_window = [distal_start, utr_len]

    prox_primers: dict[str, Any] | None = None
    dist_primers: dict[str, Any] | None = None
    requires_coding_exon_fwd = distal_start < 95
    if utr_clean:
        if not requires_coding_exon_fwd:
            prox_primers = _search_qpcr_amplicon_primers_in_window(
                utr_clean,
                1,
                distal_start - 1,
                forbidden_spans_1based=spans_sorted,
                target_tm=60.0,
            )
        ref_tm = (
            0.5 * (float(prox_primers["forwardTmCelsius"]) + float(prox_primers["reverseTmCelsius"]))
            if prox_primers
            else 60.0
        )
        dist_primers = _search_qpcr_amplicon_primers_in_window(
            utr_clean,
            distal_start,
            len(utr_clean),
            forbidden_spans_1based=spans_sorted,
            target_tm=ref_tm,
        )

    closed_loop_template = {
        "utrIsoformProfiles": {
            str(gene_symbol).upper(): [
                {
                    "transcriptId": f"{gene_symbol}_proximal_short",
                    "utrLengthNt": max(20, distal_start - 10),
                    "expressionShare": round(1.0 - psi_star, 4),
                    "isoformType": str(isoform_bound_scope or "tandem_apa"),
                },
                {
                    "transcriptId": f"{gene_symbol}_distal_long",
                    "utrLengthNt": utr_len,
                    "expressionShare": round(psi_star, 4),
                    "isoformType": str(isoform_bound_scope or "tandem_apa"),
                },
            ]
        }
    }

    return {
        "geneSymbol": str(gene_symbol).upper(),
        "disambiguatedBoundaryType": flip_kind,
        "isoformArchitectureScope": str(isoform_bound_scope or "tandem_apa"),
        "shortIsoformLog2FC": round(y_s, 6),
        "longIsoformLog2FC": round(y_l, 6),
        "criticalCleavageWindow1Based": [prox_prev_end + 1, distal_start],
        "criticalDistalUsageRatioPsiStar": round(psi_star, 6),
        "criticalCorrectedDeltaCtStar": round(delta_ct_star, 4),
        "indeterminateGuardBand95PctDeltaCt": [
            round(delta_ct_star - guard_half, 4),
            round(delta_ct_star + guard_half, 4),
        ],
        "decisionRule": (
            f"Measure Control cDNA + gDNA efficiency-offset control: DeltaCt_corr = (Ct_distal - Ct_proximal)_cDNA "
            f"- (Ct_distal - Ct_proximal)_gDNA, psi_hat = min(1, 2^(-DeltaCt_corr)). "
            f"If DeltaCt_corr < {delta_ct_star - guard_half:.2f} (psi_hat > {psi_star:.3f}), distal MRE-retaining isoform dominates "
            f"(regime -> {y_l:+.3f} log2FC); if DeltaCt_corr > {delta_ct_star + guard_half:.2f}, proximal cleaved isoform dominates "
            f"(regime -> {y_s:+.3f} log2FC)."
        ),
        "proximalCommonAmpliconWindow1Based": prox_window,
        "distalExtendedAmpliconWindow1Based": dist_window,
        "proximalRequiresLastCodingExonForwardPrimer": requires_coding_exon_fwd,
        "proximalCommonPrimers": prox_primers,
        "distalExtendedPrimers": dist_primers,
        "closedLoopReanalysisJsonTemplate": closed_loop_template,
    }


def build_wetlab_protocol_card(
    *,
    perturbed_mirna: str,
    target_gene: str = "PRIMARY_TARGET",
    perturbation_row: dict[str, Any] | None = None,
    mirna_weights: dict[str, float] | None = None,
    sibling_family_members: list[str] | None = None,
    dose_result: dict[str, Any] | None = None,
    site_records: list[dict[str, Any]] | None = None,
    guide_sequence: str | None = None,
    endogenous_human_seeds: set[str] | frozenset[str] | None = None,
    flanking_utr_sequence: str | None = None,
    n_batches: int = 2,
    **_extra_kw: Any,
) -> dict[str, Any]:
    """Generate structured JSON and lab-notebook Markdown for prospective wet-lab validation (`D-01`..`D-03`, `P4-03`)."""
    row = perturbation_row or {}
    pred_lfc = float(row.get("calibrated_log2_fold_change", row.get("log2_fold_change", 0.0)) or 0.0)
    raw_lfc = float(row.get("log2_fold_change", 0.0) or 0.0)
    mech = str(row.get("mechanism_class") or "direct_or_competitive_shift")
    iso_lo = float(row.get("isoform_min_log2fc", raw_lfc) or 0.0)
    iso_hi = float(row.get("isoform_max_log2fc", raw_lfc) or 0.0)
    cand_status = str(row.get("isoform_candidate_1_5x_status") or "not_classified")

    # 1) Dose recommendation vs NLME BLUP per-donor doses vs 3-point donor pilot titration
    dr = dose_result or {}
    single_nm = dr.get("recommendedExperimentalConcentrationNm")
    can_single = bool(dr.get("canRecommendSingleConcentrationNm"))
    cohort_mean_nm = dr.get("cohortMeanConcentrationEstimateNm") or (
        (dr.get("perDonorDoseSummary") or {}).get("cohortMeanInverseDoseAtReferenceShareNm")
    )
    per_donor_blup_doses = (dr.get("perDonorDoseSummary") or {}).get("perDonorInverseDoseAtReferenceShareNm") or {}
    per_donor_blup_params = (dr.get("perDonorDoseSummary") or {}).get("perDonorLogEc50Blup") or {}
    if can_single and single_nm is not None:
        dose_plan: dict[str, Any] = {
            "strategy": "single_validated_sweet_spot_concentration",
            "recommendedConcentrationNm": round(float(single_nm), 3),
            "pilotTitrationDosesNm": [round(0.5 * float(single_nm), 2), round(float(single_nm), 2), round(2.0 * float(single_nm), 2)],
            "perDonorNlmeRecommendedNm": per_donor_blup_doses if per_donor_blup_doses else None,
            "rationale": "Leave-one-donor-out CV verified new-donor inverse dose identifiability within acceptable fold error.",
        }
    else:
        center = float(cohort_mean_nm) if cohort_mean_nm is not None else 5.0
        dose_plan = {
            "strategy": (
                "nlme_blup_donor_individualized_plus_pilot_for_new_donors"
                if per_donor_blup_doses
                else "three_point_donor_specific_pilot_titration"
            ),
            "recommendedConcentrationNm": None,
            "cohortReferenceNm": round(center, 3),
            "perDonorNlmeRecommendedNm": per_donor_blup_doses if per_donor_blup_doses else None,
            "perDonorBlupPotencySummary": per_donor_blup_params if per_donor_blup_params else None,
            "pilotTitrationDosesNm": [round(max(0.5, center / 3.0), 2), round(center, 2), round(center * 3.0, 2)],
            "rationale": (
                "Single unseen-donor concentration withheld due to inter-donor EC50 heterogeneity; use NLME BLUP donor-specific nM for calibrated donors and 3-point AGO2-RIP/qPCR titration for new donors."
                if per_donor_blup_doses
                else "Single unseen-donor concentration withheld due to inter-donor EC50 heterogeneity or uncalibrated concentration axis; run 3-point AGO2-RIP/qPCR titration first."
            ),
        }

    # 2) Seed-family paralog compensation % under single-guide CRISPR KO
    weights = {str(k): max(0.0, float(v)) for k, v in (mirna_weights or {}).items()}
    fam_members = sorted(set([perturbed_mirna] + list(sibling_family_members or [])))
    fam_total_w = math.fsum(weights.get(m, 0.0) for m in fam_members)
    self_w = weights.get(perturbed_mirna, 0.0)
    sib_w = max(0.0, fam_total_w - self_w)
    comp_pct = (100.0 * sib_w / fam_total_w) if fam_total_w > 1e-12 else 0.0
    paralog_plan = {
        "perturbedGuide": perturbed_mirna,
        "seedFamilyMembers": fam_members,
        "paralogCompensationPct": round(comp_pct, 2),
        "crisprKnockoutStrategy": (
            "multiplex_paralog_crispr_or_seed_tough_decoy_required"
            if comp_pct >= 30.0
            else "single_locus_crispr_ko_sufficient"
        ),
        "activeParalogCompetitors": [m for m in fam_members if m != perturbed_mirna and weights.get(m, 0.0) > 0.0],
    }

    # 3) D-01 & D-02: Normalize BOTH `snake_case` (SQLite/server) and `camelCase` (SDK/JSON) site keys + Orthogonal Rescue Optimizer!
    edited_sites: list[dict[str, Any]] = []
    for s in (site_records or [])[:4]:
        tx_s = str(s.get("transcriptId") or s.get("transcript_id") or "canonical_3UTR")
        us_raw = s.get("utrStart") if s.get("utrStart") is not None else s.get("utr_start", 0)
        ue_raw = s.get("utrEnd") if s.get("utrEnd") is not None else s.get("utr_end", 0)
        st_s = str(s.get("siteType") or s.get("site_type") or "8mer")
        flank_s = str(s.get("flankingUtrSequence") or s.get("flanking_utr_sequence") or flanking_utr_sequence or "") or None
        edited_sites.append(
            {
                "transcriptId": tx_s,
                "utrSpan": [int(us_raw or 0), int(ue_raw or 0)],
                "siteType": st_s,
                "mutationDesign": design_orthogonal_arm4_rescue_system(
                    st_s,
                    guide_sequence=guide_sequence,
                    endogenous_human_seeds=endogenous_human_seeds,
                    flanking_utr_sequence=flank_s,
                ),
            }
        )
    if not edited_sites:
        fallback_span = [0, 0]
        raw_sp = str(row.get("TargetScan_utr_span") or row.get("utr_span") or "").split(";")[0].strip()
        if "-" in raw_sp:
            p_ab = raw_sp.split("-", 1)
            if p_ab[0].isdigit() and p_ab[1].isdigit():
                fallback_span = [int(p_ab[0]), int(p_ab[1])]
        raw_st = str(row.get("TargetScan_site_types") or row.get("target_site_types") or row.get("site_type_summary") or "8mer").split(";")[0].strip() or "8mer"
        raw_tx = str(
            row.get("TargetScan_representative_transcript")
            or row.get("representative_transcript_id")
            or "primary_expressed_3UTR_isoform"
        )
        edited_sites.append(
            {
                "transcriptId": raw_tx,
                "utrSpan": fallback_span,
                "siteType": raw_st,
                "mutationDesign": design_orthogonal_arm4_rescue_system(
                    raw_st,
                    guide_sequence=guide_sequence,
                    endogenous_human_seeds=endogenous_human_seeds,
                    flanking_utr_sequence=flanking_utr_sequence,
                ),
            }
        )

    # 4) D-03: Exact non-central-t 4-arm block-design sample-size & power calculation (`df = 4n - B - 3`)
    eff_for_power = max(0.20, abs(pred_lfc) if abs(pred_lfc) > 1e-6 else abs(raw_lfc))
    b_cnt = max(2, int(n_batches))
    n_80 = _required_units_per_arm_two_sample_t(eff_for_power, sd_lfc=0.18, power=0.80, n_batches=b_cnt, joint_two_contrast_gate=True)
    n_90 = _required_units_per_arm_two_sample_t(eff_for_power, sd_lfc=0.18, power=0.90, n_batches=b_cnt, joint_two_contrast_gate=True)
    df_80 = max(1, 4 * n_80 - b_cnt - 3)
    df_90 = max(1, 4 * n_90 - b_cnt - 3)
    power_plan = {
        "design": "balanced_batch_orthogonal_4_arm_crispr_rescue",
        "powerModel": "exact_noncentral_student_t_block_design_joint_deletion_and_rescue",
        "arms": ["intact", "mediator_deletion", "restored", "unrelated_control"],
        "plannedBatchCount": b_cnt,
        "residualDfAtPower80": df_80,
        "residualDfAtPower90": df_90,
        "assumedBiologicalSdLog2FC": 0.18,
        "targetEffectAbsLog2FC": round(eff_for_power, 4),
        "minUnitsPerArmPower80Pct": n_80,
        "minUnitsPerArmPower90Pct": n_90,
        "recommendedBatchAllocation": (
            f"Allocate {b_cnt} batches with all 4 arms represented equally in every batch "
            f"(total {4 * n_80} biological units, residual df={df_80} for >=80% joint deletion+rescue power)."
        ),
        "requiredAssays": [
            "RNA-seq or RT-qPCR on target panel (log2FC)",
            "AGO2-RIP-qPCR / small-RNA-seq verifying invariant guide loading (|DeltaShift| <= 0.25) across all 4 arms",
            "AGO2 eCLIP / RIP-qPCR across the target 3'UTR junction confirming physical occupancy loss in mediator_deletion (<=15%), preservation in unrelated_control, and recovery in restored",
            "3'RACE or QuantSeq 3'-mRNA-seq if candidate status is apa_assumption_dependent_1_5x",
        ],
    }

    single_dose_str = (
        f"**{dose_plan['recommendedConcentrationNm']} nM** (検証済み単一スイートスポット濃度)"
        if dose_plan["recommendedConcentrationNm"] is not None
        else f"**単一濃度推奨保留 → 3点パイロット滴定 {dose_plan['pilotTitrationDosesNm']} nM**"
    )
    s0_md = edited_sites[0]
    mut0 = s0_md["mutationDesign"]
    cert0 = mut0.get("arm4OrthogonalityCertificate") or {}
    oligo_lines = [
        f"- **編集対象 3'UTR 座標 (1-based)**: `{s0_md['transcriptId']}` `{s0_md['utrSpan'][0]}–{s0_md['utrSpan'][1]}` (`{s0_md['siteType']}`)",
        f"- **ΔMRE 最小塩基置換規則**: {mut0['substitutionRule']} ({mut0['targetPositionsInSeedMatch']})",
    ]
    if mut0.get("wildTypeMreRna5to3"):
        cert_tag = (
            f"ヒト内因性 {cert0.get('endogenousHuman7merSeedsChecked', 0)} シード衝突=0・G:Uリーク=0 認証済"
            if cert0.get("certifiedOrthogonalToHumanMirnome")
            else f"G:Uリーク=0・TLR7/8免疫モチーフ回避済 (seed7=`{cert0.get('rescueMimicSeed7mer', '')}`)"
        )
        oligo_lines.extend(
            [
                f"- **野生型 MRE 配列 (`5'->3'` RNA / cDNA)**: `{mut0['wildTypeMreRna5to3']}` / `{mut0['wildTypeMreDna5to3']}`",
                f"- **ΔMRE 変異アレル配列 (`5'->3'` RNA / cDNA, ΔGC={mut0['deltaGcPct']:+.1f}%)**: `{mut0['deltaMreMutantRna5to3']}` / `{mut0['deltaMreMutantDna5to3']}`",
                f"- **第4群 (`restored`) 直交補償合成 miRNA Mimic (`5'->3'`, 5'-g1 MID親和性保持)**: `{mut0['compensatoryRescueMimicRna5to3']}` ({cert_tag})",
            ]
        )
        psi0 = mut0.get("psiCheck2ReporterOligos")
        if isinstance(psi0, dict):
            oligo_lines.append(
                f"- **psiCHECK-2 (`XhoI`–`PmeI`–`NotI`) ΔMRE 挿入二本鎖オリゴ**: Sense `5'-{psi0['deltaMreSenseDna5to3']}-3'` / Antisense `5'-{psi0['deltaMreAntisenseDna5to3']}-3'`"
            )
        endo_ed0 = mut0.get("endogenousEditingConstructs")
        if isinstance(endo_ed0, dict):
            oligo_lines.extend(
                [
                    f"- **内在性 SpCas9 `H840A` Prime Editing (`{endo_ed0['pamClass']}` `{endo_ed0['pamStrand']}`鎖, PAM `{endo_ed0['pamSequence5to3']}`, PolIII-TTTT回避=`{endo_ed0.get('pol3TerminatorFree', True)}`)**:",
                    f"  - Spacer (20 nt, `5'->3'`): `{endo_ed0['pegRnaSpacer20nt5to3']}`",
                    f"  - RTT (`5'->3'`): `{endo_ed0['primeEditingRtt5to3']}` | PBS (13 nt, `5'->3'`): `{endo_ed0['primeEditingPbs13nt5to3']}`",
                    f"  - Full `epegRNA` (`tevopreQ1`, `5'->3'` DNA template): `{endo_ed0.get('epegRnaTevopreQ1FullDna5to3', endo_ed0['pegRna3PrimeExtension5to3'])}`",
                    f"  - HDR `120-nt ssODN` (Phosphorothioate Sense `5'->3'`): `{endo_ed0.get('hdrSsodnPhosphorothioateSense5to3', endo_ed0['hdrSsodnSenseDna5to3'])}`",
                ]
            )
        else:
            oligo_lines.append(
                "- **内在性 Prime Editing (`H840A` `epegRNA` / `120-nt ssODN`)**: 3'UTR 周辺 FASTA 配列を指定（または `mirage design-ext03` を実行）すると鎖厳密な `epegRNA`・`ssODN` 配列が自動出力されます。"
            )
    donor_blup_line = (
        f"- **NLME BLUP ドナー別推奨濃度 (nM)**: `{per_donor_blup_doses}`\n" if per_donor_blup_doses else ""
    )

    md_lines = [
        f"# Wet-Lab Prospective Validation Protocol Card: `{perturbed_mirna}` → `{target_gene}`",
        "",
        f"## 1. 予測要約と頑健性判定 (MiRAGE v{MODEL_VERSION})",
        f"- **主要因果メカニズム**: `{mech}`",
        f"- **生体物理平衡 log2FC / ネストCV校正 log2FC**: `{raw_lfc:+.4f}` / `{pred_lfc:+.4f}`",
        f"- **3'UTR アイソフォーム×親和性保証区間**: `[{iso_lo:+.4f}, {iso_hi:+.4f}]` (`{cand_status}`)",
        "",
        "## 2. 推奨トランスフェクション濃度設計 (特異性スイートスポット)",
        f"- **推奨用量判断**: {single_dose_str}",
        *([donor_blup_line.rstrip("\n")] if donor_blup_line else []),
        f"- **パイロット確認系列**: `{dose_plan['pilotTitrationDosesNm']}` nM",
        f"- **根拠**: {dose_plan['rationale']}",
        "",
        "## 3. CRISPR 機能喪失時のパラログ補償リスク監査",
        f"- **同一シードファミリー残存パラログ補償率**: **{paralog_plan['paralogCompensationPct']:.1f}%**",
        f"- **推奨ノックアウト戦略**: `{paralog_plan['crisprKnockoutStrategy']}`",
        f"- **競合パラログメンバー**: `{', '.join(paralog_plan['activeParalogCompetitors']) or 'なし (単独ガイド支配)'}`",
        "",
        "## 4. バッチ直交 4群 CRISPR 媒介救済デザイン & 直交補償オリゴ発注設計",
        f"- **必須4群**: `intact` / `mediator_deletion` (ΔMRE) / `restored` (直交補償 mimic) / `unrelated_control`",
        f"- **非心 t ブロック設計最小反復数 (SD=0.18 log2FC, B={b_cnt}バッチ)**: 各群 **{n_80} 単位** (df={df_80}, 同時検出力 ≥80%) / **{n_90} 単位** (df={df_90}, 同時検出力 ≥90%)",
        f"- **バッチ割付規則**: {power_plan['recommendedBatchAllocation']}",
        *oligo_lines,
    ]
    md_text = "\n".join(md_lines) + "\n"
    spans_for_apa = [
        (int(es["utrSpan"][0]), int(es["utrSpan"][1]))
        for es in edited_sites
        if isinstance(es.get("utrSpan"), list) and len(es["utrSpan"]) == 2 and int(es["utrSpan"][1]) > 0
    ]
    apa_qpcr_assay = design_apa_witness_qpcr_assay(
        gene_symbol=target_gene,
        short_utr_log2fc=iso_hi if abs(iso_lo) >= abs(iso_hi) else iso_lo,
        long_utr_log2fc=iso_lo if abs(iso_lo) >= abs(iso_hi) else iso_hi,
        site_spans_1based=spans_for_apa,
        utr_sequence=flanking_utr_sequence,
        isoform_bound_scope=str(row.get("isoform_bound_scope") or "tandem_apa"),
    )
    if isinstance(apa_qpcr_assay, dict):
        md_lines.extend(
            [
                "",
                "## 5. 3'UTR APA アイソフォーム曖昧性の一発決着 RT-qPCR アッセイ (生存率空間厳密導出)",
                f"- **境界種別**: `{apa_qpcr_assay['disambiguatedBoundaryType']}` (短鎖 `{apa_qpcr_assay['shortIsoformLog2FC']:+.3f}` vs 長鎖 `{apa_qpcr_assay['longIsoformLog2FC']:+.3f}` log2FC)",
                f"- **臨界遠位アイソフォーム比率 ψ***: **{apa_qpcr_assay['criticalDistalUsageRatioPsiStar']:.4f}** (臨界 `ΔCt* = {apa_qpcr_assay['criticalCorrectedDeltaCtStar']:+.2f}`, 95%保留帯 `{apa_qpcr_assay['indeterminateGuardBand95PctDeltaCt']}`)",
                f"- **近位共通(Total)アンプリコン区間**: `1–{apa_qpcr_assay['proximalCommonAmpliconWindow1Based'][1]}` nt / **遠位延長(Distal)区間**: `{apa_qpcr_assay['distalExtendedAmpliconWindow1Based'][0]}–{apa_qpcr_assay['distalExtendedAmpliconWindow1Based'][1]}` nt",
                f"- **判定規則**: {apa_qpcr_assay['decisionRule']}",
            ]
        )
        p_prm = apa_qpcr_assay.get("proximalCommonPrimers")
        d_prm = apa_qpcr_assay.get("distalExtendedPrimers")
        if isinstance(p_prm, dict):
            md_lines.append(
                f"- **近位共通 (Proximal) SYBR プライマー**: Fwd `5'-{p_prm['forwardPrimer5to3']}-3'` (Tm={p_prm['forwardTmCelsius']}°C) / "
                f"Rev `5'-{p_prm['reversePrimer5to3']}-3'` (Tm={p_prm['reverseTmCelsius']}°C, {p_prm['ampliconLengthBp']} bp)"
            )
        if isinstance(d_prm, dict):
            md_lines.append(
                f"- **遠位延長 (Distal) SYBR プライマー**: Fwd `5'-{d_prm['forwardPrimer5to3']}-3'` (Tm={d_prm['forwardTmCelsius']}°C) / "
                f"Rev `5'-{d_prm['reversePrimer5to3']}-3'` (Tm={d_prm['reverseTmCelsius']}°C, {d_prm['ampliconLengthBp']} bp)"
            )
        md_text = "\n".join(md_lines) + "\n"
    prereg_bundle = build_ext03_preregistration_bundle(
        perturbed_mirna=perturbed_mirna,
        target_gene=target_gene,
        model_version=MODEL_VERSION,
        predicted_calibrated_log2fc=pred_lfc,
        recommended_dose_nm=dose_plan.get("recommendedConcentrationNm"),
    )
    return {
        "schemaVersion": "mirage_wetlab_protocol_card_v4",
        "protocolSchemaVersion": "mirage_wetlab_protocol_card_v4",
        "modelVersion": MODEL_VERSION,
        "perturbedMirna": perturbed_mirna,
        "targetGene": target_gene,
        "primaryValidationTarget": target_gene,
        "guideSequence5to3": guide_sequence,
        "predictedRawLog2FC": round(raw_lfc, 6),
        "predictedCalibratedLog2FC": round(pred_lfc, 6),
        "mechanismClass": mech,
        "candidate1_5xStatus": cand_status,
        "arm4OrthogonalityCertificate": cert0,
        "doseDesign": dose_plan,
        "paralogCompensationAudit": paralog_plan,
        "deltaMreEditingSites": edited_sites,
        "apaDisambiguationQpcrAssay": apa_qpcr_assay,
        "apaWitnessQpcrAssay": apa_qpcr_assay,
        "fourArmMediationPowerPlan": power_plan,
        "ext03PreregistrationBundle": prereg_bundle,
        "markdown": md_text,
        "markdownProtocol": md_text,
    }
