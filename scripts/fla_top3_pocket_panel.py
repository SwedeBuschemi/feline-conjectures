#!/usr/bin/env python3
"""
Project 2 v3b — Pocket Physicochemistry & Pre-Registered Wet-Lab Anchor-Scan Kit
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
  2. Computes exact B-pocket (P2 anchor: pos 7, 9, 24, 45, 63, 66, 67, 70, 99),
     F-pocket (P9 anchor: pos 77, 80, 81, 84, 95, 97, 114, 116, 118, 143, 147),
     and A-pocket (P1 rim: pos 59, 62, 63, 159, 163, 167, 171) physicochemical profiles
     (formal charge at pH 7.4, Kyte-Doolittle hydropathy, side-chain volume A^3)
     against all 3 crystal-solved feline MHC-I alleles:
       - FLAI-E*01801 (PDB 5XMF)
       - FLAI-E*00301 (PDB 7XQU)
       - FLAI-K*00701 (PDB 7XQT)
     plus nearest HLA comparators in `data/hla-pseudosequence-reference.json`.
  3. Designs a pre-registered 16-peptide synthetic thermal-shift (DSF/nanoDSF) and
     refolding anchor-scan kit per allele (12 single-axis P2 & P9 physicochemical probes
     on a neutral poly-alanine scaffold + 2 solved-template cross-controls + 1 positive
     empirical feline reference + 1 disrupted-anchor negative control), with explicit
     pre-registered falsification predictions for each pocket difference.

Usage:
    python scripts/fla_top3_pocket_panel.py --selftest
    python scripts/fla_top3_pocket_panel.py --out data/fla-top3-wetlab-scan-kit.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
FLA_PSEUDO_PATH = BASE / "data" / "fla-pseudosequences.json"
HLA_REF_PATH = BASE / "data" / "hla-pseudosequence-reference.json"
FLA_POP_PATH = BASE / "data" / "fla-population-frequency-coverage.json"
DEFAULT_OUT = BASE / "data" / "fla-top3-wetlab-scan-kit.json"

TARGET_UNSOLVED_ALLELES = ["FLAI-K*00302", "FLAI-K*00501", "FLAI-H*00601"]
SOLVED_CRYSTAL_ALLELES = {
    "FLAI-E*01801": {"pdb": "5XMF", "known_motif": "P2=R/K/H (acidic B-pocket E63/D?), P9=Y/F/W/L (aromatic/hydrophobic F-pocket)", "crystal_peptide": "RRIYDLIEL (FIV/viral)"},
    "FLAI-E*00301": {"pdb": "7XQU", "known_motif": "P2=L/I/V/M, P9=K/R/Y/F (acidic F-pocket D116)", "crystal_peptide": "RLQSLQTYV"},
    "FLAI-K*00701": {"pdb": "7XQT", "known_motif": "P2=S/T/A/V (small/polar B-pocket), P9=F/Y/L/M (hydrophobic F-pocket V116)", "crystal_peptide": "RSAIEDLLF (FCoV S2)"},
}

# Standard mature MHC class I pocket definitions (subset of NetMHCpan 34 contact positions)
POCKET_POSITIONS: dict[str, list[int]] = {
    "A_pocket": [59, 62, 63, 159, 163, 167, 171],
    "B_pocket": [7, 9, 24, 45, 63, 66, 67, 70, 99],
    "F_pocket": [77, 80, 81, 84, 95, 97, 114, 116, 118, 143, 147],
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
    Pre-registered 16-peptide synthetic thermal-shift (DSF/nanoDSF) & MHC-I refolding
    anchor-scan kit per allele (all exact 9-mers).
    Scaffold: A-[P2]-AAAIA-[P9] (neutral alanine backbone with P6=I secondary stabilizer
    and minimal self-aggregation; isolates P2 B-pocket & P9 F-pocket binding energy cleanly).
    """
    # Select default P9 anchor for P2 scan & default P2 anchor for P9 scan from pocket chemistry
    f_charge = pockets["F_pocket"]["net_charge_pH74"]
    b_charge = pockets["B_pocket"]["net_charge_pH74"]
    a_62 = pockets["A_pocket"]["by_position"]["62"]
    a_167 = pockets["A_pocket"]["by_position"]["167"]

    # Default P9 probe: F (hydrophobic/aromatic universal) + explicit K/R basic probes for acidic F-pockets (D116!)
    p9_ref = "F" if f_charge >= -1.5 else "K"
    p2_ref = "L" if b_charge >= 0 else "R"

    kit: list[dict] = [
        # Block 1: 6 P2 (B-pocket) orthogonal physicochemical anchor probes (fixing P9=p9_ref)
        {"slot": 1, "group": "P2_B_pocket_scan", "peptide": f"ALAAAIAA{p9_ref}", "probe_axis": "P2=Leu (aliphatic hydrophobic)", "p2": "L", "p9": p9_ref},
        {"slot": 2, "group": "P2_B_pocket_scan", "peptide": f"AYAAAIAA{p9_ref}", "probe_axis": "P2=Tyr (bulky aromatic/polar)", "p2": "Y", "p9": p9_ref},
        {"slot": 3, "group": "P2_B_pocket_scan", "peptide": f"ASAAAIAA{p9_ref}", "probe_axis": "P2=Ser (small polar, 7XQT-like)", "p2": "S", "p9": p9_ref},
        {"slot": 4, "group": "P2_B_pocket_scan", "peptide": f"ARAAAIAA{p9_ref}", "probe_axis": "P2=Arg (cationic; tests acidic B-pocket / E62-E67)", "p2": "R", "p9": p9_ref},
        {"slot": 5, "group": "P2_B_pocket_scan", "peptide": f"AEAAAIAA{p9_ref}", "probe_axis": "P2=Glu (anionic; tests cationic R62 electrostatic switch)", "p2": "E", "p9": p9_ref},
        {"slot": 6, "group": "P2_B_pocket_scan", "peptide": f"APAAAIAA{p9_ref}", "probe_axis": "P2=Pro (rigid imino kink, HLA-B7-like test)", "p2": "P", "p9": p9_ref},
        # Block 2: 6 P9 (F-pocket) orthogonal physicochemical anchor probes (fixing P2=p2_ref)
        {"slot": 7, "group": "P9_F_pocket_scan", "peptide": f"A{p2_ref}AAAIAAF", "probe_axis": "P9=Phe (bulky aromatic)", "p2": p2_ref, "p9": "F"},
        {"slot": 8, "group": "P9_F_pocket_scan", "peptide": f"A{p2_ref}AAAIAAL", "probe_axis": "P9=Leu (aliphatic hydrophobic)", "p2": p2_ref, "p9": "L"},
        {"slot": 9, "group": "P9_F_pocket_scan", "peptide": f"A{p2_ref}AAAIAAY", "probe_axis": "P9=Tyr (polar aromatic)", "p2": p2_ref, "p9": "Y"},
        {"slot": 10, "group": "P9_F_pocket_scan", "peptide": f"A{p2_ref}AAAIAAK", "probe_axis": "P9=Lys (cationic; tests acidic D77/D116 F-pocket floor)", "p2": p2_ref, "p9": "K"},
        {"slot": 11, "group": "P9_F_pocket_scan", "peptide": f"A{p2_ref}AAAIAAR", "probe_axis": "P9=Arg (guanidinium; tests deep acidic F-pocket)", "p2": p2_ref, "p9": "R"},
        {"slot": 12, "group": "P9_F_pocket_scan", "peptide": f"A{p2_ref}AAAIAAV", "probe_axis": "P9=Val (compact beta-branched hydrophobic)", "p2": p2_ref, "p9": "V"},
        # Block 3: 1 A-pocket (P1) wall probe specifically testing E62/R62 & W167S polymorphism
        {
            "slot": 13,
            "group": "P1_A_pocket_wall_probe",
            "peptide": f"D{p2_ref}AAAIAA{p9_ref}" if a_62 == "R" else f"K{p2_ref}AAAIAA{p9_ref}",
            "probe_axis": f"P1 charge-complement probe for pos62={a_62} & pos167={a_167} (tests A-pocket wall steric/electrostatic tolerance)",
            "p2": p2_ref,
            "p9": p9_ref,
        },
        # Block 4: 2 crystal-solved feline cross-binding controls (tests motif sharing with 7XQT & 7XQU)
        {"slot": 14, "group": "feline_crystal_cross_control", "peptide": "RSAIEDLLF", "probe_axis": "Empirical FCoV-23 S2 fusion-peptide anchor (solved 7XQT FLAI-K*00701)", "p2": "S", "p9": "F"},
        {"slot": 15, "group": "feline_crystal_cross_control", "peptide": "RLQSLQTYV", "probe_axis": "Empirical solved 7XQU (FLAI-E*00301) reference peptide", "p2": "L", "p9": "V"},
        # Block 5: 1 disrupted-anchor negative control (poly-Gly/Asp incompatible at both P2 and P9)
        {"slot": 16, "group": "negative_anchor_control", "peptide": "ADGGGGGGD", "probe_axis": "Disrupted B/F-pocket negative control (anionic P2=D + anionic P9=D + flexible Gly core; expected delta-Tm ~0 C)", "p2": "D", "p9": "D"},
    ]
    assert len(kit) == 16
    assert all(len(p["peptide"]) == 9 for p in kit)
    return kit


def build_top3_panel(out_path: Path) -> dict:
    fla_data = json.loads(FLA_PSEUDO_PATH.read_text(encoding="utf-8"))
    pos_list: list[int] = fla_data["metadata"]["position_list"]["positions"]
    pos_to_idx = {p: i for i, p in enumerate(pos_list)}

    by_allele = {r["allele"]: r["pseudosequence"] for r in fla_data["alleles"] if r.get("pseudosequence") and len(r["pseudosequence"]) == 34}

    # Verify all 6 alleles (3 target unsolved + 3 solved crystals) exist with full 34-pos sequences
    for a in TARGET_UNSOLVED_ALLELES + list(SOLVED_CRYSTAL_ALLELES.keys()):
        if a not in by_allele:
            raise KeyError(f"Missing 34-pos pseudosequence for {a} in {FLA_PSEUDO_PATH}")

    # Load HLA reference comparators
    hla_data = json.loads(HLA_REF_PATH.read_text(encoding="utf-8"))
    hla_comps = {}
    for entry in hla_data.get("comparator_alleles", []):
        if entry.get("pseudosequence") and len(entry["pseudosequence"]) == 34:
            hla_comps[entry["allele"]] = entry["pseudosequence"]
    if "hla_a0201_anchor" in hla_data:
        hla_comps["HLA-A*02:01"] = hla_data["hla_a0201_anchor"]["pseudosequence"]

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
                "identity_34pos": f"{34 - len(diffs_34)}/34",
                "identity_34pos_pct": round(100.0 * (34 - len(diffs_34)) / 34.0, 2),
                "b_pocket_identity": f"{len(POCKET_POSITIONS['B_pocket']) - len(b_diffs)}/{len(POCKET_POSITIONS['B_pocket'])}",
                "f_pocket_identity": f"{len(POCKET_POSITIONS['F_pocket']) - len(f_diffs)}/{len(POCKET_POSITIONS['F_pocket'])}",
                "b_pocket_diffs_solved_to_target": b_diffs,
                "f_pocket_diffs_solved_to_target": f_diffs,
                "all_34_diffs_solved_to_target": diffs_34,
            }

        # Closest HLA comparator (for documenting sequence divergence / gate-FAIL transparency ONLY)
        best_hla = None
        best_hla_id = -1
        for ha, hps in hla_comps.items():
            nid = sum(1 for x, y in zip(ps, hps) if x == y)
            if nid > best_hla_id:
                best_hla_id = nid
                best_hla = ha

        # Count how many catalog alleles share exact 34-pos or exact B+F pocket with this target allele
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
                "allele": best_hla,
                "identity_34pos": f"{best_hla_id}/34" if best_hla else None,
                "identity_pct": round(100.0 * best_hla_id / 34.0, 2) if best_hla else None,
                "extrapolation_policy": "FORBIDDEN (FLA Class I transfer gate FAILED; experimental refolding required)",
            },
            "wetlab_16_peptide_anchor_scan_kit": build_16_peptide_kit(ta, pockets),
        }

    # Key direct pairwise contrast between K*00302 and K*00501 (twin-groove electrostatic switch!)
    k3_ps = by_allele["FLAI-K*00302"]
    k5_ps = by_allele["FLAI-K*00501"]
    k3_vs_k5_diffs = diff_positions(k3_ps, k5_ps, pos_list)

    h6_ps = by_allele["FLAI-H*00601"]
    h6_vs_k5_diffs = diff_positions(k5_ps, h6_ps, pos_list)

    doc = {
        "metadata": {
            "description": "Project 2 v3b: Pocket Physicochemistry & Pre-Registered 16-Peptide Wet-Lab Thermal-Shift/Refolding Scan Kit for Top-3 Unsolved FLA Class I Alleles",
            "created": "2026-12-19",
            "script": "scripts/fla_top3_pocket_panel.py",
            "guardrail": (
                "Honors FLA Class I and Class II transfer gate FAIL verdicts: strictly ZERO NetMHCpan, "
                "DLA-88, or HLA-DRB1 proteome-wide epitope predictions are made for unsolved alleles. "
                "All sequences are experimental wet-lab DSF/refolding probes designed to measure empirical motifs."
            ),
            "target_alleles": TARGET_UNSOLVED_ALLELES,
            "total_kit_peptides_3_alleles": 48,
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
                "prediction": (
                    "FLAI-K*00302 and FLAI-K*00501 are 32/34 identical across the entire peptide-binding groove "
                    "(100% identical C/D/E/F pockets, including acidic F-pocket D77/D116), differing ONLY at "
                    "A/B-pocket rim pos62 (E62R charge reversal -1 -> +1) and pos63 (Q63N). Pre-registered test: "
                    "both alleles should share an identical P9 anchor preference (Slots 7-12) while diverging in "
                    "P1/P2 electrostatic tolerance (Slots 4, 5, 13)."
                ),
            },
            "hypothesis_2_h00601_first_fla_h_structure_and_w167s_a_pocket": {
                "identity_to_k00501": f"{34 - len(h6_vs_k5_diffs)}/34",
                "diffs_k00501_to_h00601": h6_vs_k5_diffs,
                "pos167_a_pocket_wall": unsolved_profiles["FLAI-H*00601"]["pockets"]["A_pocket"]["by_position"]["167"],
                "f_pocket_net_charge": unsolved_profiles["FLAI-H*00601"]["pockets"]["F_pocket"]["net_charge_pH74"],
                "prediction": (
                    "FLAI-H*00601 is the highest-leverage entry point into the completely unsolved FLAI-H locus "
                    "(0 crystals). Relative to FLAI-K*00501, it keeps an exact 9/9 identical B-pocket (YYAMNNENY) "
                    "while flipping F-pocket net charge from -2.0 to 0.0 via D77N + T97R (plus M81A steric expansion) "
                    "and carrying W167S in the A-pocket wall -> natural 3-allele factorial contrast predicting shared P2 "
                    "anchor with K*00501 but divergent P9 specificity (Slots 7-12) and broadened P1 tolerance (Slot 13)."
                ),
            },
        },
        "solved_feline_crystal_reference_profiles": solved_profiles,
        "top3_unsolved_allele_profiles_and_kits": unsolved_profiles,
    }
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

    check("1. Stored fla-top3-wetlab-scan-kit.json exists on disk", DEFAULT_OUT.exists(), str(DEFAULT_OUT))
    if DEFAULT_OUT.exists():
        saved = json.loads(DEFAULT_OUT.read_text(encoding="utf-8"))
        cov = saved["holmes_2013_diploid_coverage_impact"]
        check(
            "2. Holmes 2013 diploid coverage lifts from 7/12 (58.33%) to 11/12 (91.67%)",
            cov["baseline_3_solved_crystals_covered_cats"] == 7
            and cov["post_top3_solved_covered_cats"] == 11
            and cov["post_top3_diploid_coverage_pct"] == 91.67,
            f"{cov['baseline_3_solved_crystals_covered_cats']}/12 -> {cov['post_top3_solved_covered_cats']}/12 ({cov['post_top3_diploid_coverage_pct']}%)",
        )
        h1 = saved["pre_registered_experimental_hypotheses"]["hypothesis_1_k00302_vs_k00501_twin_groove_switch"]
        check(
            "3. K*00302 vs K*00501 verified as exact 32/34 twin-groove switch (E62R, Q63N) with 100% identical F-pocket",
            h1["identity_34pos"] == "32/34"
            and h1["exact_diffs_k00302_to_k00501"] == ["E62R", "Q63N"]
            and h1["f_pocket_100pct_identical"] is True,
            str(h1["exact_diffs_k00302_to_k00501"]),
        )
        h2 = saved["pre_registered_experimental_hypotheses"]["hypothesis_2_h00601_first_fla_h_structure_and_w167s_a_pocket"]
        check(
            "4. FLAI-H*00601 verified as carrying A-pocket W167S (pos167 == S)",
            h2["pos167_a_pocket_wall"] == "S",
            f"pos167={h2['pos167_a_pocket_wall']}",
        )
        kits = saved["top3_unsolved_allele_profiles_and_kits"]
        all_16 = all(len(kits[a]["wetlab_16_peptide_anchor_scan_kit"]) == 16 for a in TARGET_UNSOLVED_ALLELES)
        all_9mer = all(
            len(p["peptide"]) == 9 and p["peptide"].isalpha() and p["peptide"].isupper()
            for a in TARGET_UNSOLVED_ALLELES
            for p in kits[a]["wetlab_16_peptide_anchor_scan_kit"]
        )
        check("5. All 3 alleles carry exact 16-peptide (48 total) valid 9-mer wet-lab scan kits", all_16 and all_9mer)
        check(
            "6. Every kit includes empirical feline positive controls (RSAIEDLLF, RLQSLQTYV) and negative control (ADGGGGGGD)",
            all(
                {"RSAIEDLLF", "RLQSLQTYV", "ADGGGGGGD"}.issubset({p["peptide"] for p in kits[a]["wetlab_16_peptide_anchor_scan_kit"]})
                for a in TARGET_UNSOLVED_ALLELES
            ),
        )
        check(
            "7. Transfer-gate guardrail enforced on all 3 alleles (zero NetMHCpan/HLA extrapolation)",
            all("FORBIDDEN" in kits[a]["nearest_hla_comparator_info_only"]["extrapolation_policy"] for a in TARGET_UNSOLVED_ALLELES),
        )

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    print("\nSELFTEST PASSED (7/7)")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Project 2 v3b: Top-3 Unsolved FLA Pocket Physicochemistry & Wet-Lab Scan Kit")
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
