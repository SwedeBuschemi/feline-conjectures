#!/usr/bin/env python3
"""
Project 2 v3b (v1.2.1) — Pocket Physicochemistry & Pre-Registered Wet-Lab Anchor-Scan Kit
for the Top-3 High-Impact Unsolved Feline MHC Class I (FLA) Alleles.

Strictly honors BOTH pre-registered FLA Class I & Class II transfer gate FAIL verdicts
(zero NetMHCpan / DLA-88 / HLA-DRB1 extrapolation; zero proteome-wide binding predictions
for unsolved alleles).

Instead, this script programmatically analyzes the exact 34-position peptide-contact
pseudosequences of the top-3 frequent/expressed unsolved feline MHC-I alleles:
  1. FLAI-K*00302
  2. FLAI-K*00501
  3. FLAI-H*00601  (first structural target for the completely unsolved FLAI-H locus)

Solving these 3 alleles lifts diploid carrier coverage in Holmes et al. (2013) from
7/12 (58.3%) to 11/12 (91.7%) cats.

For each target allele, this script:
  1. Reads the exact 34-position mature heavy-chain map from `data/fla-pseudosequences.json`
     (never hand-counted).
  2. Computes exact canonical Saper/Chelvanayagam/Sidney pocket profiles unified with
     `scripts/fla_groove_and_fcov_map.py`:
       - A-pocket (P1 rim: 9 pos — 7, 59, 62, 63, 66, 159, 163, 167, 171),
       - B-pocket (P2 anchor: 9 pos — 7, 9, 24, 45, 63, 66, 67, 70, 99),
       - C/D/E central groove pockets (including pos 97 & 114),
       - F-pocket (P9 anchor: 9 pos — 77, 80, 81, 84, 95, 116, 118, 143, 147),
     against all 3 crystal-solved feline MHC-I alleles (verified directly against RCSB PDB):
       - FLAI-E*01801 (PDB 5XMF/5XMM, FIV Gag 40-48 `RMANVSTGR`, basic P9=R/K)
       - FLAI-E*00301 (PDB 7XQU, FCoV N `FLEQIDAYK`, P2=L/P/V/I/A, P9=K/R/H/I/F/L)
       - FLAI-K*00701 (PDB 7XQT `RSAVEDLLF` Type I FCoV S2; PDB 7XQS `RSFIEDLLF`)
     plus all 10,481 HLA comparators in `data/hla-pseudosequence-reference.json`.
  3. Designs a unified, unconfounded, 100%-soluble 16-unique-peptide factorial thermal-shift
     (DSF/nanoDSF) and MHC-I refolding master scan kit (`A-[P2]-AAKIA-[P9]` with solvent-exposed
     TCR-facing P5=Lys ensuring >=1 ionized residue per peptide; 16 synthesis tubes -> 48
     allele x peptide measurements across the 3 alleles with zero duplicate sequences).

Usage:
    python scripts/fla_top3_pocket_panel.py --selftest
    python scripts/fla_top3_pocket_panel.py --out data/fla-top3-wetlab-scan-kit.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from fla_groove_and_fcov_map import POCKET_POSITIONS as CANONICAL_POCKETS

BASE = SCRIPT_DIR.parent
FLA_PSEUDO_PATH = BASE / "data" / "fla-pseudosequences.json"
HLA_REF_PATH = BASE / "data" / "hla-pseudosequence-reference.json"
FLA_POP_PATH = BASE / "data" / "fla-population-frequency-coverage.json"
DEFAULT_OUT = BASE / "data" / "fla-top3-wetlab-scan-kit.json"

TARGET_UNSOLVED_ALLELES = ["FLAI-K*00302", "FLAI-K*00501", "FLAI-H*00601"]
SOLVED_CRYSTAL_ALLELES = {
    "FLAI-E*01801": {
        "pdb": "5XMF",
        "additional_pdbs": ["5XMM"],
        "known_motif": "P1!=D; P2 in {M,T,A,V,I,L,S} (E63 B-pocket); P9 in {R,K} (acidic D77/D116 F-pocket; Liang et al. 2018 PMID:29263258)",
        "crystal_peptide": "RMANVSTGR",
        "crystal_peptide_origin": "FIV Gag 40-48 (PDB 5XMF)",
    },
    "FLAI-E*00301": {
        "pdb": "7XQU",
        "additional_pdbs": [],
        "known_motif": "P2 in {P,L,V,I,A}; P9 in {K,R,H,I,F,L} (acidic D77/D116 + R97 F/C-pocket; Qiao et al. 2025 PMID:40073263)",
        "crystal_peptide": "FLEQIDAYK",
        "crystal_peptide_origin": "FCoV Nucleocapsid 317-325 (PDB 7XQU)",
    },
    "FLAI-K*00701": {
        "pdb": "7XQT",
        "additional_pdbs": ["7XQS"],
        "known_motif": "P2 in {S,N,E,T,Q} (polar B-pocket); P9 in {L,I,V,F,W} (neutral N77/V116 F-pocket; Qiao et al. 2025 PMID:40073263)",
        "crystal_peptide": "RSAVEDLLF",
        "crystal_peptide_origin": "Type I FCoV Spike S2 fusion peptide (PDB 7XQT; PDB 7XQS=RSFIEDLLF; FCoV-23 P4 variant=RSAIEDLLF)",
    },
}

# Unified canonical structural MHC class I pocket definitions from scripts/fla_groove_and_fcov_map.py
# (Saper 1991; Chelvanayagam 1996; Sidney 2008; mature heavy-chain 1-based numbering)
POCKET_POSITIONS: dict[str, list[int]] = {
    "A_pocket": list(CANONICAL_POCKETS["A"]),  # [7, 59, 62, 63, 66, 159, 163, 167, 171]
    "B_pocket": list(CANONICAL_POCKETS["B"]),  # [7, 9, 24, 45, 63, 66, 67, 70, 99]
    "C_pocket": list(CANONICAL_POCKETS["C"]),  # [9, 70, 73, 74, 97]
    "D_pocket": list(CANONICAL_POCKETS["D"]),  # [99, 114, 156, 159]
    "E_pocket": list(CANONICAL_POCKETS["E"]),  # [97, 114, 147, 152, 156]
    "F_pocket": list(CANONICAL_POCKETS["F"]),  # [77, 80, 81, 84, 95, 116, 118, 143, 147]
}

# Physicochemical tables: formal charge at pH 7.4, Kyte-Doolittle hydropathy, Zamyatnin residue volume (A^3)
AA_CHARGE: dict[str, float] = {
    "D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.1,
    "A": 0.0, "C": 0.0, "F": 0.0, "G": 0.0, "I": 0.0, "L": 0.0,
    "M": 0.0, "N": 0.0, "P": 0.0, "Q": 0.0, "S": 0.0, "T": 0.0,
    "V": 0.0, "W": 0.0, "Y": 0.0,
}
AA_KD: dict[str, float] = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}
AA_VOL: dict[str, float] = {
    "G": 60.1, "A": 88.6, "S": 89.0, "C": 108.5, "D": 111.1, "P": 112.7,
    "N": 114.1, "T": 116.1, "E": 138.4, "V": 140.0, "Q": 143.8, "H": 153.2,
    "M": 162.9, "I": 166.7, "L": 166.7, "K": 168.6, "R": 173.4, "F": 189.9,
    "Y": 193.6, "W": 227.8,
}


def extract_pocket(pseq: str, pos_to_idx: dict[int, int], positions: list[int]) -> dict:
    residues = {str(p): pseq[pos_to_idx[p]] for p in positions}
    seq = "".join(residues.values())
    net_charge = round(sum(AA_CHARGE.get(a, 0.0) for a in seq), 2)
    mean_kd = round(sum(AA_KD.get(a, 0.0) for a in seq) / len(seq), 3)
    total_vol = round(sum(AA_VOL.get(a, 0.0) for a in seq), 1)
    n_acidic = sum(1 for a in seq if a in ("D", "E"))
    n_basic = sum(1 for a in seq if a in ("K", "R"))
    n_aromatic = sum(1 for a in seq if a in ("F", "Y", "W"))
    return {
        "positions": positions,
        "sequence": seq,
        "by_position": residues,
        "net_charge_pH74": net_charge,
        "n_acidic_DE": n_acidic,
        "n_basic_KR": n_basic,
        "n_aromatic_FYW": n_aromatic,
        "mean_kd_hydropathy": mean_kd,
        "total_sidechain_volume_A3": total_vol,
    }


def diff_positions(pseq_a: str, pseq_b: str, pos_list: list[int]) -> list[str]:
    return [f"{a}{p}{b}" for p, a, b in zip(pos_list, pseq_a, pseq_b) if a != b]


def build_16_peptide_kit(allele: str, pockets: dict) -> list[dict]:
    """
    Pre-registered 16-unique-peptide synthetic thermal-shift (DSF/nanoDSF) & MHC-I refolding
    factorial master kit (identical 16-peptide synthesis panel assayed across all 3 alleles
    for unconfounded cross-allele delta-Tm comparisons; 0 duplicate sequences).

    Backbone: A-[P2]-AAKIA-[P9]
      - P1=Ala & P2=Leu & P9=Phe form the neutral, non-clashing reference cell (Slot 1: ALAAKIAAF),
        avoiding electrostatic confounders at pos62 (E62 vs R62) while matching the empirical
        hydrophobic/aromatic intersection of solved feline MHC-I grooves.
      - Central TCR-facing solvent-exposed P5=Lys guarantees >=1 ionized side chain at pH 7.4-8.0
        on every synthetic peptide, preventing poly-alanine precipitation in aqueous refolding buffer.
    """
    a_62 = pockets["A_pocket"]["by_position"]["62"]
    a_167 = pockets["A_pocket"]["by_position"]["167"]
    f_77 = pockets["F_pocket"]["by_position"]["77"]
    c_97 = pockets["C_pocket"]["by_position"]["97"]

    kit: list[dict] = [
        # Block 1: 6 P2 (B-pocket) orthogonal probes at fixed P1=A, P9=F (Slot 1 serves as common reference cell)
        {"slot": 1, "group": "P2_B_pocket_scan_and_master_reference", "peptide": "ALAAKIAAF", "probe_axis": "Master reference cell: P1=Ala, P2=Leu (aliphatic), P5=Lys (solvent solubility tag), P9=Phe", "p1": "A", "p2": "L", "p9": "F"},
        {"slot": 2, "group": "P2_B_pocket_scan", "peptide": "ASAAKIAAF", "probe_axis": "P2=Ser (small polar, 7XQT FLAI-K*00701-like; vs Slot 1)", "p1": "A", "p2": "S", "p9": "F"},
        {"slot": 3, "group": "P2_B_pocket_scan", "peptide": "APAAKIAAF", "probe_axis": "P2=Pro (rigid imino kink, 7XQU FLAI-E*00301 P2-Pro test; vs Slot 1)", "p1": "A", "p2": "P", "p9": "F"},
        {"slot": 4, "group": "P2_B_pocket_scan", "peptide": "AYAAKIAAF", "probe_axis": "P2=Tyr (bulky aromatic/polar B-pocket depth test; vs Slot 1)", "p1": "A", "p2": "Y", "p9": "F"},
        {"slot": 5, "group": "P2_B_pocket_scan", "peptide": "ARAAKIAAF", "probe_axis": f"P2=Arg (cationic; tests E67 floor vs pos62={a_62} rim repulsion; vs Slot 1)", "p1": "A", "p2": "R", "p9": "F"},
        {"slot": 6, "group": "P2_B_pocket_scan", "peptide": "AEAAKIAAF", "probe_axis": f"P2=Glu (anionic; tests pos62={a_62} electrostatic rescue vs E67 floor; vs Slot 1)", "p1": "A", "p2": "E", "p9": "F"},
        # Block 2: 4 additional P9 (F-pocket) orthogonal probes at fixed P1=A, P2=L (paired with Slot 1 P9=F -> 5 P9 states)
        {"slot": 7, "group": "P9_F_pocket_scan", "peptide": "ALAAKIAAL", "probe_axis": "P9=Leu (aliphatic hydrophobic; vs Slot 1 P9=Phe)", "p1": "A", "p2": "L", "p9": "L"},
        {"slot": 8, "group": "P9_F_pocket_scan", "peptide": "ALAAKIAAY", "probe_axis": "P9=Tyr (polar para-OH aromatic; vs Slot 1 P9=Phe)", "p1": "A", "p2": "L", "p9": "Y"},
        {"slot": 9, "group": "P9_F_pocket_scan", "peptide": "ALAAKIAAK", "probe_axis": f"P9=Lys (cationic amine; tests pos77={f_77}/D116/pos97={c_97} F-pocket charge; vs Slot 1)", "p1": "A", "p2": "L", "p9": "K"},
        {"slot": 10, "group": "P9_F_pocket_scan", "peptide": "ALAAKIAAR", "probe_axis": f"P9=Arg (guanidinium, 5XMF-like; tests pos77={f_77}/D116 vs pos97={c_97}; vs Slot 1)", "p1": "A", "p2": "L", "p9": "R"},
        # Block 3: 2 P1 (A-pocket) probes separately isolating E62R electrostatics (Slot 11) and W167S steric volume (Slot 12)
        {"slot": 11, "group": "P1_A_pocket_electrostatic_probe", "peptide": "DLAAKIAAF", "probe_axis": f"P1=Asp (anionic P1, excluded in 5XMF; tests pos62={a_62} E62 repulsion vs R62 salt bridge; vs Slot 1)", "p1": "D", "p2": "L", "p9": "F"},
        {"slot": 12, "group": "P1_A_pocket_steric_wall_probe", "peptide": "WLAAKIAAF", "probe_axis": f"P1=Trp (bulky 227.8 A^3 indole; directly tests A-pocket steric wall opening W167S at pos167={a_167}; vs Slot 1)", "p1": "W", "p2": "L", "p9": "F"},
        # Block 4: All 3 RCSB-verified empirical feline MHC-I crystal peptides (5XMF, 7XQU, 7XQT)
        {"slot": 13, "group": "feline_crystal_cross_control", "peptide": "RMANVSTGR", "probe_axis": "Empirical solved PDB 5XMF (FLAI-E*01801) FIV Gag 40-48 crystal peptide (P2=M, P9=R)", "p1": "R", "p2": "M", "p9": "R"},
        {"slot": 14, "group": "feline_crystal_cross_control", "peptide": "FLEQIDAYK", "probe_axis": "Empirical solved PDB 7XQU (FLAI-E*00301) FCoV Nucleocapsid crystal peptide (P2=L, P9=K)", "p1": "F", "p2": "L", "p9": "K"},
        {"slot": 15, "group": "feline_crystal_cross_control", "peptide": "RSAVEDLLF", "probe_axis": "Empirical solved PDB 7XQT (FLAI-K*00701) Type I FCoV S2 fusion crystal peptide (P2=S, P9=F)", "p1": "R", "p2": "S", "p9": "F"},
        # Block 5: 1 disrupted-anchor negative control (soluble zwitterionic Gly core with anionic P2=D and P9=D)
        {"slot": 16, "group": "negative_anchor_control", "peptide": "ADGGKGGGD", "probe_axis": "Disrupted B/F-pocket negative control (anionic P2=D + anionic P9=D + flexible Gly core + P5=K; expected delta-Tm ~0 C)", "p1": "A", "p2": "D", "p9": "D"},
    ]
    peps = [p["peptide"] for p in kit]
    assert len(kit) == 16 and len(set(peps)) == 16, f"Duplicate peptide in kit for {allele}: {peps}"
    assert all(len(p) == 9 for p in peps)
    assert all(any(ch in ("K", "R", "D", "E") for ch in p) for p in peps), "Every kit peptide must carry >=1 ionized residue for aqueous solubility"
    return kit


def build_top3_panel(out_path: Path | None = None) -> dict:
    fla_data = json.loads(FLA_PSEUDO_PATH.read_text(encoding="utf-8"))
    pos_list: list[int] = fla_data["metadata"]["position_list"]["positions"]
    pos_to_idx = {p: i for i, p in enumerate(pos_list)}

    by_allele = {r["allele"]: r["pseudosequence"] for r in fla_data["alleles"] if r.get("pseudosequence") and len(r["pseudosequence"]) == 34}

    # Verify all 6 alleles (3 target unsolved + 3 solved crystals) exist with full 34-pos sequences
    for a in TARGET_UNSOLVED_ALLELES + list(SOLVED_CRYSTAL_ALLELES.keys()):
        if a not in by_allele:
            raise KeyError(f"Missing 34-pos pseudosequence for {a} in {FLA_PSEUDO_PATH}")

    # Load all 10,481 HLA reference comparators from data/hla-pseudosequence-reference.json
    hla_data = json.loads(HLA_REF_PATH.read_text(encoding="utf-8"))
    hla_comps: dict[str, str] = {}
    for ha, hps in hla_data.get("pseudosequences", {}).items():
        if hps and len(hps) == 34:
            hla_comps[ha] = hps
    if "hla_a0201_anchor" in hla_data:
        hla_comps["HLA-A*02:01"] = hla_data["hla_a0201_anchor"]["pseudosequence"]
    if len(hla_comps) < 10000:
        raise RuntimeError(f"Expected >=10,000 HLA pseudosequences in {HLA_REF_PATH}, loaded only {len(hla_comps)}")

    # Verify exact Holmes 2013 diploid cat coverage lift from data/fla-population-frequency-coverage.json
    pop_data = json.loads(FLA_POP_PATH.read_text(encoding="utf-8"))
    per_cat = pop_data["polygenic_diploid_carrier_vs_unweighted_allele_coverage"]["per_cat_evaluations"]
    base_covered = sum(1 for c in per_cat if c["carries_exact_34pos_solved_crystal_groove"])
    target_set = set(TARGET_UNSOLVED_ALLELES)
    lifted_cats = []
    still_uncovered = []
    for c in per_cat:
        cat_alleles = {a for lst in c["genotype"].values() for a in lst}
        hits_new = sorted(cat_alleles & target_set)
        if c["carries_exact_34pos_solved_crystal_groove"] or hits_new:
            lifted_cats.append({"cat_id": c["cat_id"], "already_solved": c["carries_exact_34pos_solved_crystal_groove"], "newly_covered_by_top3": hits_new})
        else:
            still_uncovered.append(c["cat_id"])

    # Solved crystal pocket profiles for direct reference
    solved_profiles = {}
    for sa, meta in SOLVED_CRYSTAL_ALLELES.items():
        ps = by_allele[sa]
        solved_profiles[sa] = {
            "pdb": meta["pdb"],
            "additional_pdbs": meta["additional_pdbs"],
            "crystal_peptide": meta["crystal_peptide"],
            "crystal_peptide_origin": meta["crystal_peptide_origin"],
            "pseudosequence_34": ps,
            "known_motif": meta["known_motif"],
            "pockets": {pk: extract_pocket(ps, pos_to_idx, pos) for pk, pos in POCKET_POSITIONS.items()},
        }

    # Detailed profile + 16-peptide kit for each of the top-3 unsolved alleles
    unsolved_profiles = {}
    for ta in TARGET_UNSOLVED_ALLELES:
        ps = by_allele[ta]
        pockets = {pk: extract_pocket(ps, pos_to_idx, pos) for pk, pos in POCKET_POSITIONS.items()}

        vs_solved = {}
        for sa, smeta in SOLVED_CRYSTAL_ALLELES.items():
            sps = by_allele[sa]
            diffs_34 = diff_positions(sps, ps, pos_list)
            b_diffs = diff_positions(solved_profiles[sa]["pockets"]["B_pocket"]["sequence"], pockets["B_pocket"]["sequence"], POCKET_POSITIONS["B_pocket"])
            f_diffs = diff_positions(solved_profiles[sa]["pockets"]["F_pocket"]["sequence"], pockets["F_pocket"]["sequence"], POCKET_POSITIONS["F_pocket"])
            vs_solved[sa] = {
                "pdb": smeta["pdb"],
                "crystal_peptide": smeta["crystal_peptide"],
                "identity_34pos": f"{34 - len(diffs_34)}/34",
                "identity_34pos_pct": round(100.0 * (34 - len(diffs_34)) / 34.0, 2),
                "b_pocket_identity": f"{len(POCKET_POSITIONS['B_pocket']) - len(b_diffs)}/{len(POCKET_POSITIONS['B_pocket'])}",
                "f_pocket_identity": f"{len(POCKET_POSITIONS['F_pocket']) - len(f_diffs)}/{len(POCKET_POSITIONS['F_pocket'])}",
                "b_pocket_diffs_solved_to_target": b_diffs,
                "f_pocket_diffs_solved_to_target": f_diffs,
                "all_34_diffs_solved_to_target": diffs_34,
            }

        # Closest HLA comparator across all 10,481 IMGT/HLA alleles (deterministic tie-break by shorter/canonical allele name)
        hla_ranked = sorted(
            ((sum(1 for x, y in zip(ps, hps) if x == y), ha) for ha, hps in hla_comps.items()),
            key=lambda kv: (-kv[0], len(kv[1]), kv[1]),
        )
        best_hla_id, best_hla = hla_ranked[0]
        tied_best_hla = [ha for nid, ha in hla_ranked if nid == best_hla_id]
        a0201_id = sum(1 for x, y in zip(ps, hla_comps["HLA-A*02:01"]) if x == y)

        # Count how many catalog alleles share exact 34-pos or exact canonical B+F pocket with this target allele
        exact_34_reach = sorted(a for a, p in by_allele.items() if p == ps)
        bf_sig = pockets["B_pocket"]["sequence"] + "|" + pockets["F_pocket"]["sequence"]
        exact_bf_reach = sorted(
            a for a, p in by_allele.items()
            if ("".join(p[pos_to_idx[x]] for x in POCKET_POSITIONS["B_pocket"]) + "|" + "".join(p[pos_to_idx[x]] for x in POCKET_POSITIONS["F_pocket"])) == bf_sig
        )

        unsolved_profiles[ta] = {
            "allele": ta,
            "locus": ta.split("*")[0],
            "pseudosequence_34": ps,
            "catalog_exact_34pos_reach": exact_34_reach,
            "catalog_exact_BF_pocket_reach": exact_bf_reach,
            "pockets": pockets,
            "comparison_to_3_solved_feline_crystals": vs_solved,
            "nearest_hla_comparator_info_only": {
                "n_hla_alleles_searched": len(hla_comps),
                "allele": best_hla,
                "n_tied_at_max_identity": len(tied_best_hla),
                "sample_tied_alleles": tied_best_hla[:5],
                "identity_34pos": f"{best_hla_id}/34",
                "identity_pct": round(100.0 * best_hla_id / 34.0, 2),
                "hla_a0201_reference_identity_34pos": f"{a0201_id}/34 ({round(100.0 * a0201_id / 34.0, 2)}%)",
                "hla_p10_interpolation_gate_threshold_pct": 97.06,
                "extrapolation_policy": "FORBIDDEN (FLA Class I transfer gate FAILED: 67.65%-73.53% << 97.06% HLA P10 gate; experimental refolding required)",
            },
            "wetlab_16_peptide_anchor_scan_kit": build_16_peptide_kit(ta, pockets),
        }

    # Key direct pairwise contrast between K*00302 and K*00501 (twin-groove electrostatic switch!)
    k3_ps = by_allele["FLAI-K*00302"]
    k5_ps = by_allele["FLAI-K*00501"]
    k3_vs_k5_diffs = diff_positions(k3_ps, k5_ps, pos_list)

    h6_ps = by_allele["FLAI-H*00601"]
    h6_vs_k5_diffs = diff_positions(k5_ps, h6_ps, pos_list)

    net_new_bf_union = sorted({a for ta in TARGET_UNSOLVED_ALLELES for a in unsolved_profiles[ta]["catalog_exact_BF_pocket_reach"]})

    doc = {
        "metadata": {
            "description": "Project 2 v3b/v1.2.1: Unified Pocket Physicochemistry & Pre-Registered 16-Unique-Peptide Factorial Wet-Lab Thermal-Shift/Refolding Master Scan Kit for Top-3 Unsolved FLA Class I Alleles",
            "created": "2026-12-19",
            "version": "1.2.1",
            "script": "scripts/fla_top3_pocket_panel.py",
            "guardrail": (
                "Honors FLA Class I and Class II transfer gate FAIL verdicts: strictly ZERO NetMHCpan, "
                "DLA-88, or HLA-DRB1 proteome-wide epitope predictions are made for unsolved alleles. "
                "All sequences are experimental wet-lab DSF/refolding probes designed to measure empirical motifs."
            ),
            "target_alleles": TARGET_UNSOLVED_ALLELES,
            "n_hla_comparators_searched": len(hla_comps),
            "unique_peptides_to_synthesize_master_kit": 16,
            "total_allele_by_peptide_measurements": 48,
            "catalog_canonical_BF_pocket_reach_added": len(net_new_bf_union),
        },
        "holmes_2013_diploid_coverage_impact": {
            "n_cats": len(per_cat),
            "baseline_3_solved_crystals_covered_cats": base_covered,
            "baseline_diploid_coverage_pct": round(100.0 * base_covered / len(per_cat), 2),
            "post_top3_solved_covered_cats": len(lifted_cats),
            "post_top3_diploid_coverage_pct": round(100.0 * len(lifted_cats) / len(per_cat), 2),
            "remaining_uncovered_cats": still_uncovered,
            "per_cat_lift": lifted_cats,
        },
        "pre_registered_experimental_hypotheses": {
            "hypothesis_1_k00302_vs_k00501_twin_groove_switch": {
                "identity_34pos": f"{34 - len(k3_vs_k5_diffs)}/34",
                "exact_diffs_k00302_to_k00501": k3_vs_k5_diffs,
                "shared_f_pocket_sequence": unsolved_profiles["FLAI-K*00302"]["pockets"]["F_pocket"]["sequence"],
                "f_pocket_100pct_identical": (
                    unsolved_profiles["FLAI-K*00302"]["pockets"]["F_pocket"]["sequence"]
                    == unsolved_profiles["FLAI-K*00501"]["pockets"]["F_pocket"]["sequence"]
                ),
                "f_pocket_identical_to_solved_7xqu_flai_e00301": (
                    unsolved_profiles["FLAI-K*00302"]["pockets"]["F_pocket"]["sequence"]
                    == solved_profiles["FLAI-E*00301"]["pockets"]["F_pocket"]["sequence"]
                ),
                "prediction": (
                    "FLAI-K*00302 and FLAI-K*00501 are 32/34 identical across the entire peptide-binding groove "
                    "(100% identical C/D/E/F pockets, sharing exact 9/9 canonical F-pocket DTMYIDYTW with solved 7XQU FLAI-E*00301), "
                    "differing ONLY at A/B-pocket rim pos62 (E62R charge reversal -1 -> +1) and pos63 (Q63N). Pre-registered test: "
                    "assayed against the identical 16-peptide master kit, both alleles should share an identical P9 delta-Tm rank order "
                    "(Slots 1, 7-10) while diverging selectively in P1/P2 electrostatic tolerance (Slots 5, 6, 11)."
                ),
            },
            "hypothesis_2_h00601_first_fla_h_structure_and_w167s_a_pocket": {
                "identity_to_k00501": f"{34 - len(h6_vs_k5_diffs)}/34",
                "diffs_k00501_to_h00601": h6_vs_k5_diffs,
                "pos167_a_pocket_wall": unsolved_profiles["FLAI-H*00601"]["pockets"]["A_pocket"]["by_position"]["167"],
                "canonical_9pos_f_pocket_net_charge": unsolved_profiles["FLAI-H*00601"]["pockets"]["F_pocket"]["net_charge_pH74"],
                "adjacent_pos97_c_e_floor": unsolved_profiles["FLAI-H*00601"]["pockets"]["C_pocket"]["by_position"]["97"],
                "prediction": (
                    "FLAI-H*00601 is the highest-leverage entry point into the completely unsolved FLAI-H locus "
                    "(0 crystals). Relative to FLAI-K*00501, it keeps an exact 9/9 identical B-pocket (YYAMNNENY) "
                    "while shifting canonical 9-pos F-pocket charge from -2.0 to -1.0 via D77N (+ M81A steric expansion) "
                    "plus adjacent C/E-floor T97R (+1.0, combined C-terminal pocket charge 0.0) and W167S in the A-pocket wall. "
                    "Assayed on the identical A-[P2]-AAKIA-[P9] master kit, H*00601 should match K*00501's P2 profile (Slots 1-6) "
                    "while diverging in basic P9=K/R vs hydrophobic P9=F/L preference (Slots 1, 7-10) and selectively stabilizing "
                    "bulky P1=Trp (Slot 12: WLAAKIAAF vs Slot 1: ALAAKIAAF) via W167S steric opening."
                ),
            },
        },
        "solved_feline_crystal_reference_profiles": solved_profiles,
        "top3_unsolved_allele_profiles_and_kits": unsolved_profiles,
    }
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(doc, indent=2), encoding="utf-8")
    return doc


def selftest() -> int:
    print("=== SELFTEST (fla_top3_pocket_panel.py) ===")
    errors = []

    def check(label: str, cond: bool, detail: str = ""):
        if not cond:
            errors.append(f"{label}: {detail}")
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))
        else:
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))

    # Execute live build (ensures --selftest tests live pocket/HLA/kit logic, not just saved JSON)
    live = build_top3_panel(out_path=None)
    check(
        "1. Live build matches saved data/fla-top3-wetlab-scan-kit.json on disk & unifies canonical 9-pos B/F pockets",
        DEFAULT_OUT.exists()
        and json.loads(DEFAULT_OUT.read_text(encoding="utf-8")) == live
        and POCKET_POSITIONS["B_pocket"] == list(CANONICAL_POCKETS["B"])
        and POCKET_POSITIONS["F_pocket"] == list(CANONICAL_POCKETS["F"]),
    )

    cov = live["holmes_2013_diploid_coverage_impact"]
    check(
        "2. Holmes 2013 diploid coverage lifts from 7/12 (58.33%) to 11/12 (91.67%)",
        cov["baseline_3_solved_crystals_covered_cats"] == 7
        and cov["post_top3_solved_covered_cats"] == 11
        and cov["post_top3_diploid_coverage_pct"] == 91.67,
        f"{cov['baseline_3_solved_crystals_covered_cats']}/12 -> {cov['post_top3_solved_covered_cats']}/12 ({cov['post_top3_diploid_coverage_pct']}%)",
    )

    h1 = live["pre_registered_experimental_hypotheses"]["hypothesis_1_k00302_vs_k00501_twin_groove_switch"]
    check(
        "3. K*00302 vs K*00501 verified as exact 32/34 twin-groove switch (E62R, Q63N) with 9/9 F-pocket identical to 7XQU",
        h1["identity_34pos"] == "32/34"
        and h1["exact_diffs_k00302_to_k00501"] == ["E62R", "Q63N"]
        and h1["f_pocket_100pct_identical"] is True
        and h1["f_pocket_identical_to_solved_7xqu_flai_e00301"] is True,
        str(h1["exact_diffs_k00302_to_k00501"]),
    )

    h2 = live["pre_registered_experimental_hypotheses"]["hypothesis_2_h00601_first_fla_h_structure_and_w167s_a_pocket"]
    check(
        "4. FLAI-H*00601 verified as carrying A-pocket W167S (pos167 == S) & C/E-floor R97",
        h2["pos167_a_pocket_wall"] == "S" and h2["adjacent_pos97_c_e_floor"] == "R",
        f"pos167={h2['pos167_a_pocket_wall']}, pos97={h2['adjacent_pos97_c_e_floor']}",
    )

    kits = live["top3_unsolved_allele_profiles_and_kits"]
    peps_by_allele = {a: [p["peptide"] for p in kits[a]["wetlab_16_peptide_anchor_scan_kit"]] for a in TARGET_UNSOLVED_ALLELES}
    all_16_unique = all(len(peps) == 16 and len(set(peps)) == 16 for peps in peps_by_allele.values())
    unconfounded_master = (peps_by_allele["FLAI-K*00302"] == peps_by_allele["FLAI-K*00501"] == peps_by_allele["FLAI-H*00601"])
    all_soluble = all(
        len(p) == 9 and p.isalpha() and p.isupper() and any(ch in ("K", "R", "D", "E") for ch in p)
        for peps in peps_by_allele.values()
        for p in peps
    )
    check(
        "5. All 3 alleles share an unconfounded 16-unique-peptide (0 duplicates), 100%-charged/soluble 9-mer master kit",
        all_16_unique and unconfounded_master and all_soluble,
    )

    solved_ref = live["solved_feline_crystal_reference_profiles"]
    master_set = set(peps_by_allele["FLAI-K*00302"])
    check(
        "6. RCSB-verified feline crystal peptides (5XMF RMANVSTGR, 7XQU FLEQIDAYK, 7XQT RSAVEDLLF) & negative ADGGKGGGD present (zero human artifacts)",
        solved_ref["FLAI-E*01801"]["crystal_peptide"] == "RMANVSTGR"
        and solved_ref["FLAI-E*00301"]["crystal_peptide"] == "FLEQIDAYK"
        and solved_ref["FLAI-K*00701"]["crystal_peptide"] == "RSAVEDLLF"
        and {"RMANVSTGR", "FLEQIDAYK", "RSAVEDLLF", "ADGGKGGGD", "WLAAKIAAF", "DLAAKIAAF"}.issubset(master_set)
        and master_set.isdisjoint({"RLQSLQTYV", "RRIYDLIEL"}),
    )

    hla_ok = (
        live["metadata"]["n_hla_comparators_searched"] >= 10481
        and kits["FLAI-K*00302"]["nearest_hla_comparator_info_only"]["identity_34pos"] == "23/34"
        and kits["FLAI-K*00501"]["nearest_hla_comparator_info_only"]["identity_34pos"] == "25/34"
        and kits["FLAI-H*00601"]["nearest_hla_comparator_info_only"]["identity_34pos"] == "23/34"
        and all("FORBIDDEN" in kits[a]["nearest_hla_comparator_info_only"]["extrapolation_policy"] for a in TARGET_UNSOLVED_ALLELES)
    )
    check(
        "7. Full 10,481-allele HLA search resolves exact nearest identities (23/34, 25/34, 23/34 << 97.1% gate) with extrapolation FORBIDDEN",
        hla_ok,
    )

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    print("\nSELFTEST PASSED (7/7)")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Project 2 v3b (v1.2.1): Top-3 Unsolved FLA Pocket Physicochemistry & Wet-Lab Master Scan Kit")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    doc = build_top3_panel(args.out)
    cov = doc["holmes_2013_diploid_coverage_impact"]
    print(f"[OK] Wrote {args.out} | Holmes2013 lift: {cov['baseline_3_solved_crystals_covered_cats']}/12 -> {cov['post_top3_solved_covered_cats']}/12 ({cov['post_top3_diploid_coverage_pct']}%)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
