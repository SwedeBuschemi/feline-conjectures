#!/usr/bin/env python3
"""
Post-gate feline FLA groove diversity, representative structural panel selection,
and empirically anchored FCoV Spike/Nucleocapsid candidate epitope mapping.

Context
-------
Per docs/fla-transfer-gate.md, pan-HLA transfer to FLA FAILED its pre-registered
interpolation gate (median FLA->HLA 34-position contact identity ~0.65 vs HLA P10
0.97). Extrapolated pan-HLA predictions (NetMHCpan / MHCflurry) are therefore NOT
used here.

Instead, this script builds two strictly non-extrapolated v0 immunoinformatics
resources from public experimental + sequence data:

1. data/fla-groove-supertypes.json
   - Decomposes all qualifying FLA class I alleles (coverage >= 90%) across
     structural MHC-I pockets A, B, C, D, E, F (Chelvanayagam 1996 / Sidney 2008
     mature HLA-I numbering).
   - Quantifies exact pocket coverage by the 3 experimentally solved FLA alleles
     (FLAI-E*01801 [5XMF], FLAI-E*00301 [7XQU], FLAI-K*00701 [7XQS/7XQT]).
   - Flags nomenclature collisions where distinct grooves share allele prefixes
     (e.g. FLAI-E*01801 vs Hess 4-field FLA-E*018:01:01:01).
   - Selects a 10-allele representative classical FLA panel (FLA-E/H/K) via
     deterministic greedy minimax (k-center) groove coverage, seeded with the
     3 solved crystal alleles, to make structure-based AlphaFold/Rosetta modeling
     and experimental refolding tractable.

2. data/fcov-conserved-epitope-candidates.json
   - Computes cross-strain 9-mer conservation across all cataloged FCoV/FIPV
     Spike (S) and Nucleocapsid (N) sequences (accounting for Type I vs Type II
     Spike divergence).
   - Filters conserved 9-mers strictly against the 3 experimentally solved FLA
     binding motifs (Liang 2018; Qiao 2025) and verifies recovery of the
     crystallized FCoV control peptides FLEQIDAYK (7XQU) and RSAVEDLLF (7XQT).
   - States plainly that candidates are unvalidated prioritization hypotheses
     restricted to those 3 alleles (+ pocket-identical sister alleles).

Usage:
    python scripts/fla_groove_and_fcov_map.py --selftest
    python scripts/fla_groove_and_fcov_map.py
"""
from __future__ import annotations

import json
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path(__file__).absolute().parent.parent
FLA_PATH = BASE / "data" / "fla-pseudosequences.json"
HLA_PATH = BASE / "data" / "hla-pseudosequence-reference.json"
PATHOGEN_PATH = BASE / "data" / "feline-pathogen-proteome-catalog.json"
GROOVE_OUT = BASE / "data" / "fla-groove-supertypes.json"
FCOV_OUT = BASE / "data" / "fcov-conserved-epitope-candidates.json"

# Standard structural MHC class I binding-pocket definitions intersected with
# the 34 NetMHCpan contact positions (1-based mature heavy-chain numbering;
# Saper et al. 1991; Chelvanayagam 1996; Sidney et al. 2008; Liang et al. 2018).
POCKET_POSITIONS = {
    "A": [7, 59, 62, 63, 66, 159, 163, 167, 171],
    "B": [7, 9, 24, 45, 63, 66, 67, 70, 99],
    "C": [9, 70, 73, 74, 97],
    "D": [99, 114, 156, 159],
    "E": [97, 114, 147, 152, 156],
    "F": [77, 80, 81, 84, 95, 116, 118, 143, 147],
}

# Empirically solved FLA class I alleles and their published peptide-binding motifs.
# ONLY experimentally determined motifs (X-ray crystallography + refolding / peptide
# elution) are included here; zero pan-HLA transfer is used.
SOLVED_FLA_ALLELES = {
    "FLAI-E*01801": {
        "locus": "FLA-E",
        "pdb_ids": ["5XMF", "5XMM"],
        "source": "Liang et al. 2018 (J Virol 92:e01631-17, PMID 29263258)",
        "evidence": "X-ray structure + in vitro refolding mutagenesis",
        "positive_control_peptide": "RMANVSTGR",
        "positive_control_origin": "FIV Gag 40-48",
        "p1_excluded": set(["D"]),
        "p2_allowed": set(["M", "T", "A", "V", "I", "L", "S"]),
        "p9_allowed": set(["R", "K"]),
    },
    "FLAI-E*00301": {
        "locus": "FLA-E",
        "pdb_ids": ["7XQU"],
        "source": "Qiao et al. 2025 (J Immunol 214:115-129, PMID 40073263)",
        "evidence": "X-ray structure + random-peptide refolding / MS eluted ligands",
        "positive_control_peptide": "FLEQIDAYK",
        "positive_control_origin": "FCoV Nucleocapsid 317-325 / 318-326",
        "p1_excluded": set(),
        "p2_allowed": set(["P", "L", "V", "I", "A"]),
        "p9_allowed": set(["K", "R", "H", "I", "F", "L"]),
    },
    "FLAI-K*00701": {
        "locus": "FLA-K",
        "pdb_ids": ["7XQS", "7XQT"],
        "source": "Qiao et al. 2025 (J Immunol 214:115-129, PMID 40073263)",
        "evidence": "X-ray structures + random-peptide refolding / MS eluted ligands",
        "positive_control_peptide": "RSAVEDLLF",
        "positive_control_origin": "Type I FCoV Spike S2 fusion peptide",
        "p1_excluded": set(),
        "p2_allowed": set(["S", "N", "E", "T", "Q"]),
        "p9_allowed": set(["L", "I", "V", "F", "W"]),
    },
}

CLASSICAL_LOCI = {"FLA-E", "FLA-H", "FLA-K"}
STANDARD_AAS = set("ACDEFGHIKLMNPQRSTVWY")


def extract_pocket_signature(pseudoseq: str, pos_index: dict[int, int], pocket_name: str) -> str:
    """Extract sub-string at the positions belonging to a named MHC-I pocket."""
    return "".join(pseudoseq[pos_index[p]] for p in POCKET_POSITIONS[pocket_name])


def seq_identity(a: str, b: str) -> tuple[float, int]:
    """Exact fraction of identical co-covered (non-'-') positions."""
    assert len(a) == len(b)
    comp = 0
    matches = 0
    for ca, cb in zip(a, b):
        if ca != "-" and cb != "-":
            comp += 1
            if ca == cb:
                matches += 1
    return (matches / comp if comp else 0.0), comp


def matches_solved_motif(peptide: str, motif_spec: dict) -> bool:
    """Test whether a 9-mer peptide satisfies an empirically determined FLA motif."""
    if len(peptide) != 9 or any(ch not in STANDARD_AAS for ch in peptide):
        return False
    if peptide[0] in motif_spec["p1_excluded"]:
        return False
    if peptide[1] not in motif_spec["p2_allowed"]:
        return False
    if peptide[8] not in motif_spec["p9_allowed"]:
        return False
    return True


def greedy_minimax_panel(
    groove_reps: list[dict],
    seed_alleles: list[str],
    target_size: int,
) -> list[dict]:
    """
    Deterministic k-center (greedy minimax) selection over unique grooves.
    Starts with `seed_alleles` (the 3 experimentally solved FLA crystal alleles),
    then iteratively adds the groove whose current nearest-panel-member identity
    is lowest (ties broken by larger allele cluster count, then lexicographically
    by allele name). Maximizes worst-case groove identity across the repertoire.
    """
    by_name = {g["representative_allele"]: g for g in groove_reps}
    selected: list[dict] = []
    selected_names: set[str] = set()

    for sname in seed_alleles:
        for g in groove_reps:
            if sname in g["member_alleles"] and g["representative_allele"] not in selected_names:
                g_copy = dict(g)
                g_copy["panel_role"] = f"seed_experimental_structure ({sname})"
                selected.append(g_copy)
                selected_names.add(g["representative_allele"])
                break

    while len(selected) < min(target_size, len(groove_reps)):
        worst_candidates = []
        for g in groove_reps:
            rname = g["representative_allele"]
            if rname in selected_names:
                continue
            max_id_to_selected = max(
                seq_identity(g["pseudosequence"], s["pseudosequence"])[0]
                for s in selected
            )
            # Sort key: smallest max_id first, then largest cluster size, then name
            worst_candidates.append((max_id_to_selected, -len(g["member_alleles"]), rname, g))
        worst_candidates.sort(key=lambda x: (round(x[0], 8), x[1], x[2]))
        min_cov, _, _, chosen = worst_candidates[0]
        c_copy = dict(chosen)
        c_copy["panel_role"] = f"greedy_minimax_addition (prior_panel_identity={min_cov:.4f})"
        selected.append(c_copy)
        selected_names.add(chosen["representative_allele"])

    return selected


def evaluate_panel_coverage(groove_reps: list[dict], panel: list[dict]) -> dict:
    """Compute min, P10, median, and mean identity of all grooves to nearest panel member."""
    best_ids = []
    allele_weighted_ids = []
    for g in groove_reps:
        best = max(
            seq_identity(g["pseudosequence"], p["pseudosequence"])[0]
            for p in panel
        )
        best_ids.append(best)
        allele_weighted_ids.extend([best] * len(g["member_alleles"]))
    s = sorted(best_ids)
    p10_idx = max(0, min(int(len(s) * 0.10), len(s) - 1))
    return {
        "panel_size": len(panel),
        "n_unique_grooves_evaluated": len(groove_reps),
        "n_alleles_evaluated": len(allele_weighted_ids),
        "worst_case_min_identity": round(min(best_ids), 4),
        "p10_unique_groove_identity": round(s[p10_idx], 4),
        "median_unique_groove_identity": round(statistics.median(best_ids), 4),
        "mean_allele_weighted_identity": round(statistics.mean(allele_weighted_ids), 4),
        "grooves_at_least_85pct_identical": sum(1 for x in best_ids if x >= 0.85),
        "grooves_at_least_90pct_identical": sum(1 for x in best_ids if x >= 0.90),
    }


def analyze_fla_grooves(fla_data: dict, positions: list[int]) -> dict:
    """Analyze pocket diversity across all qualifying FLA alleles and build representative panel."""
    pos_index = {p: idx for idx, p in enumerate(positions)}
    alleles = fla_data["alleles"]
    qualifying = [
        a for a in alleles
        if a["coverage_fraction"] >= 0.9 and len(a["pseudosequence"]) == len(positions)
    ]
    full_cov = [a for a in qualifying if a["n_covered"] == len(positions)]

    # Group full-coverage classical alleles and all qualifying alleles by unique groove
    groove_groups = defaultdict(list)
    for a in qualifying:
        groove_groups[a["pseudosequence"]].append(a)

    groove_reps = []
    for ps, members in sorted(groove_groups.items(), key=lambda kv: (-len(kv[1]), kv[1][0]["allele"])):
        loci = sorted({m["locus"] for m in members})
        # Prefer solved allele name as representative if present, else first
        rep_name = members[0]["allele"]
        for m in members:
            if m["allele"] in SOLVED_FLA_ALLELES:
                rep_name = m["allele"]
                break
        pockets = {
            pk: extract_pocket_signature(ps, pos_index, pk)
            for pk in ("A", "B", "C", "D", "E", "F")
        }
        groove_reps.append({
            "representative_allele": rep_name,
            "pseudosequence": ps,
            "n_covered": sum(1 for ch in ps if ch != "-"),
            "loci": loci,
            "is_classical_Ia": any(loc in CLASSICAL_LOCI for loc in loci),
            "member_count": len(members),
            "member_alleles": [m["allele"] for m in members],
            "pockets": pockets,
            "bf_anchor_signature": pockets["B"] + "|" + pockets["F"],
        })

    classical_grooves = [
        g for g in groove_reps
        if g["is_classical_Ia"] and g["n_covered"] == len(positions)
    ]

    # Solved allele pocket matching across repertoire
    solved_lookup = {}
    for sname in SOLVED_FLA_ALLELES:
        rec = next((a for a in full_cov if a["allele"] == sname), None)
        if rec is None:
            raise RuntimeError(f"Solved FLA allele {sname} missing from full-coverage set")
        ps = rec["pseudosequence"]
        solved_lookup[sname] = {
            "pseudosequence": ps,
            "B": extract_pocket_signature(ps, pos_index, "B"),
            "F": extract_pocket_signature(ps, pos_index, "F"),
            "A": extract_pocket_signature(ps, pos_index, "A"),
        }

    solved_coverage = {}
    exact_bf_covered_alleles = set()
    for sname, sinfo in solved_lookup.items():
        exact_34 = [a["allele"] for a in full_cov if a["pseudosequence"] == sinfo["pseudosequence"]]
        exact_bf = [
            a["allele"] for a in full_cov
            if extract_pocket_signature(a["pseudosequence"], pos_index, "B") == sinfo["B"]
            and extract_pocket_signature(a["pseudosequence"], pos_index, "F") == sinfo["F"]
        ]
        near_34 = [
            a["allele"] for a in full_cov
            if seq_identity(a["pseudosequence"], sinfo["pseudosequence"])[0] >= (31 / 34)
        ]
        exact_bf_covered_alleles.update(exact_bf)
        solved_coverage[sname] = {
            "pseudosequence": sinfo["pseudosequence"],
            "B_pocket_9aa": sinfo["B"],
            "F_pocket_9aa": sinfo["F"],
            "exact_34pos_match_alleles": exact_34,
            "exact_B_and_F_pocket_match_alleles": exact_bf,
            "near_groove_match_ge_31_of_34_alleles": near_34,
            "n_exact_34": len(exact_34),
            "n_exact_BF": len(exact_bf),
            "n_near_31_of_34": len(near_34),
        }

    # Check nomenclature trap: FLAI-E*01801 vs FLA-E*018:01:01:01
    e018_holmes = solved_lookup["FLAI-E*01801"]["pseudosequence"]
    e018_hess_rec = next((a for a in full_cov if a["allele"] == "FLA-E*018:01:01:01"), None)
    nomenclature_trap = None
    if e018_hess_rec:
        e018_hess = e018_hess_rec["pseudosequence"]
        id_val, nc = seq_identity(e018_holmes, e018_hess)
        diffs = [
            f"{ca}{pos}->{cb}{pos}"
            for pos, ca, cb in zip(positions, e018_holmes, e018_hess)
            if ca != cb
        ]
        nomenclature_trap = {
            "allele_a": "FLAI-E*01801 (Holmes 2013 / Liang 2018 PDB 5XMF)",
            "pseudoseq_a": e018_holmes,
            "allele_b": "FLA-E*018:01:01:01 (Hess 4-field GenBank submission)",
            "pseudoseq_b": e018_hess,
            "contact_identity": round(id_val, 4),
            "identical_of_34": int(round(id_val * nc)),
            "differing_positions_mature_numbering": diffs,
            "warning": (
                "Despite matching '018' allele-group digits, these two FLA-E alleles "
                f"differ at {len(diffs)} of {nc} peptide-contact positions "
                f"({', '.join(diffs)}), altering A, B, C, D, E, and F groove pockets. "
                "Never transfer FLA motifs by allele-number string without sequence verification."
            ),
        }

    # Conserved feline-specific anchor residues noted in Liang 2018 (F-pocket pos 116, etc.)
    pos116_counts = Counter(a["pseudosequence"][pos_index[116]] for a in full_cov)
    pos63_counts = Counter(a["pseudosequence"][pos_index[63]] for a in full_cov)
    pos167_counts = Counter(a["pseudosequence"][pos_index[167]] for a in full_cov)

    # Select 10-allele classical panel (and evaluate k = 3, 6, 10, 15)
    seeds = ["FLAI-E*01801", "FLAI-E*00301", "FLAI-K*00701"]
    panel_15 = greedy_minimax_panel(classical_grooves, seeds, 15)
    panel_10 = panel_15[:10]
    coverage_curve = {
        f"k={k}": evaluate_panel_coverage(classical_grooves, panel_15[:k])
        for k in (3, 6, 10, 15)
    }

    return {
        "metadata": {
            "description": (
                "Feline MHC class I (FLA) peptide-binding groove pocket diversity and "
                "greedy-minimax representative allele panel for structure-based modeling"
            ),
            "created": "2026-11-25",
            "script": "scripts/fla_groove_and_fcov_map.py",
            "caveat": (
                "Sequence-level groove clustering for prioritizing AlphaFold/Rosetta "
                "modeling and wet-lab MHC refolding panels. Does not predict binding "
                "affinities on uncharacterized grooves."
            ),
        },
        "repertoire_summary": {
            "total_qualifying_alleles": len(qualifying),
            "full_34pos_alleles": len(full_cov),
            "unique_34pos_grooves_all": len(groove_reps),
            "unique_34pos_grooves_classical_EHK": len(classical_grooves),
            "unique_BF_pocket_combinations_all": len({g["bf_anchor_signature"] for g in groove_reps}),
            "unique_BF_pocket_combinations_classical_EHK": len({g["bf_anchor_signature"] for g in classical_grooves}),
            "alleles_matching_any_solved_BF_pocket": len(exact_bf_covered_alleles),
            "fraction_full_alleles_covered_by_3_solved_BF_pockets": round(
                len(exact_bf_covered_alleles) / len(full_cov), 4
            ),
            "fla_h_solved_structures": 0,
            "key_pocket_residue_frequencies_across_410_alleles": {
                "pos63_A_B_pocket": dict(pos63_counts.most_common()),
                "pos116_F_pocket_floor": dict(pos116_counts.most_common()),
                "pos167_A_pocket_wall": dict(pos167_counts.most_common()),
            },
        },
        "nomenclature_collision_warning": nomenclature_trap,
        "solved_allele_groove_reach": solved_coverage,
        "panel_coverage_curve_classical_EHK": coverage_curve,
        "recommended_10_allele_classical_panel": [
            {
                "rank": idx + 1,
                "representative_allele": p["representative_allele"],
                "loci": p["loci"],
                "pseudosequence": p["pseudosequence"],
                "B_pocket": p["pockets"]["B"],
                "F_pocket": p["pockets"]["F"],
                "identical_groove_allele_count": p["member_count"],
                "member_alleles": p["member_alleles"],
                "panel_role": p["panel_role"],
            }
            for idx, p in enumerate(panel_10)
        ],
    }


def build_fcov_candidate_map(pathogen_data: dict, groove_summary: dict) -> dict:
    """
    Scan FCoV/FIPV Spike and Nucleocapsid sequences for cross-strain conserved
    9-mers matching the 3 experimentally solved FLA motifs.
    """
    fcov = pathogen_data["viruses"]["FCoV"]["proteins"]
    bf_reach = {
        k: v["exact_B_and_F_pocket_match_alleles"]
        for k, v in groove_summary["solved_allele_groove_reach"].items()
    }

    protein_maps = {}
    positive_controls_found = {}

    for prot_key in ("nucleocapsid", "spike"):
        entries = fcov[prot_key]["entries"]
        n_strains = len(entries)
        ref_entry = next((e for e in entries if e["is_refseq"]), entries[0])

        # Index all clean 9-mers per strain
        strain_kmers = []
        for e in entries:
            seq = e["sequence"]
            kmers = {}
            for i in range(len(seq) - 8):
                pep = seq[i : i + 9]
                if all(ch in STANDARD_AAS for ch in pep) and pep not in kmers:
                    kmers[pep] = i + 1  # 1-based start
            strain_kmers.append((e, kmers))

        all_peptides = sorted({pep for _, km in strain_kmers for pep in km})
        conserved_candidates = []
        n_exact_all_strains = 0

        for pep in all_peptides:
            present_in = [
                {"accession": e["accession"], "organism": e["organism"], "pos_1based": km[pep]}
                for e, km in strain_kmers
                if pep in km
            ]
            strain_frac = len(present_in) / n_strains
            if len(present_in) == n_strains:
                n_exact_all_strains += 1

            matched_alleles = [
                allele
                for allele, spec in SOLVED_FLA_ALLELES.items()
                if matches_solved_motif(pep, spec)
            ]

            # Track known crystallized FCoV peptides regardless of conservation cutoff
            if pep in ("FLEQIDAYK", "RSAVEDLLF", "GSAIEDLLF"):
                positive_controls_found[pep] = {
                    "protein": prot_key,
                    "strains_present": len(present_in),
                    "total_strains": n_strains,
                    "occurrences": present_in,
                    "matched_solved_alleles": matched_alleles,
                }

            # Keep candidates present in >=3/4 strains (covers both all-4 conserved
            # and Type-I-FCoV 3/3 Spike conserved peptides where Type-II 79-1146 has
            # CCoV-recombined Spike) AND matching >=1 experimentally solved FLA motif.
            if len(present_in) >= 3 and matched_alleles:
                ref_pos = next(
                    (x["pos_1based"] for x in present_in if x["accession"] == ref_entry["accession"]),
                    None,
                )
                conserved_candidates.append({
                    "peptide": pep,
                    "protein": prot_key,
                    "strains_present": len(present_in),
                    "total_strains": n_strains,
                    "conservation_fraction": round(strain_frac, 4),
                    "refseq_accession": ref_entry["accession"],
                    "refseq_pos_1based": ref_pos,
                    "first_occurrence": present_in[0],
                    "matched_experimental_fla_motifs": matched_alleles,
                    "n_matched_solved_alleles": len(matched_alleles),
                    "applicable_bf_identical_fla_alleles": sorted({
                        a for ma in matched_alleles for a in bf_reach[ma]
                    }),
                    "is_crystallized_positive_control": pep in ("FLEQIDAYK", "RSAVEDLLF"),
                })

        # Rank: crystallized controls noted, primary rank by (strains_present, n_matched_solved_alleles, pos)
        conserved_candidates.sort(
            key=lambda r: (
                -r["strains_present"],
                -r["n_matched_solved_alleles"],
                -len(r["applicable_bf_identical_fla_alleles"]),
                r["first_occurrence"]["pos_1based"],
                r["peptide"],
            )
        )

        protein_maps[prot_key] = {
            "protein_name": fcov[prot_key]["name"],
            "n_cataloged_strains": n_strains,
            "strain_accessions": [e["accession"] for e in entries],
            "serotype_note": (
                "Spike catalog contains 1 Type II FIPV RefSeq (YP_004070194, CCoV-derived S) "
                "and 3 Type I FCoV/FIPV isolates (YFT67571, YFI59270, YFI59259; Type I causes "
                "~80-95% of field infections). Requiring >=3/4 strains captures both pan-serotype "
                "(4/4) and conserved Type-I-specific (3/3 Type I) Spike 9-mers."
                if prot_key == "spike"
                else "Nucleocapsid is well-conserved across Type I and Type II FCoV/FIPV."
            ),
            "total_unique_clean_9mers": len(all_peptides),
            "exact_4_of_4_conserved_9mers": n_exact_all_strains,
            "conserved_ge3_matching_solved_fla_motifs": len(conserved_candidates),
            "conserved_4_of_4_matching_solved_fla_motifs": sum(
                1 for c in conserved_candidates if c["strains_present"] == n_strains
            ),
            "conserved_3_of_4_matching_solved_fla_motifs": sum(
                1 for c in conserved_candidates if c["strains_present"] == n_strains - 1
            ),
            "top_30_candidates": conserved_candidates[:30],
            "all_candidates": conserved_candidates,
        }

    return {
        "metadata": {
            "description": (
                "Empirically anchored v0 candidate 9-mer map for FCoV/FIPV Spike and "
                "Nucleocapsid restricted strictly to the 3 experimentally solved FLA "
                "class I binding motifs (FLAI-E*01801, FLAI-E*00301, FLAI-K*00701)"
            ),
            "created": "2026-11-25",
            "script": "scripts/fla_groove_and_fcov_map.py",
            "gate_compliance": (
                "COMPLIANT WITH docs/fla-transfer-gate.md FAIL RULING: zero pan-HLA "
                "transfer models (NetMHCpan / MHCflurry) were used. Motifs come solely "
                "from feline X-ray crystal structures + peptide-elution assays "
                "(Liang et al. 2018 PMID 29263258; Qiao et al. 2025 PMID 40073263)."
            ),
            "validation_caveats": [
                "Anchor-motif compatibility is a necessary filter, NOT sufficient proof of high-affinity MHC binding or T-cell immunogenicity.",
                (
                    "Coverage is strictly limited to FLAI-E*01801, FLAI-E*00301, FLAI-K*00701 "
                    "and their B+F-pocket-identical sister alleles "
                    f"({groove_summary['repertoire_summary']['alleles_matching_any_solved_BF_pocket']}/"
                    f"{groove_summary['repertoire_summary']['full_34pos_alleles']} = "
                    f"{groove_summary['repertoire_summary']['fraction_full_alleles_covered_by_3_solved_BF_pockets']*100:.1f}% "
                    "of full-coverage cataloged FLA alleles). Remaining FLA-E/H/K supertypes have zero solved motifs."
                ),
                "Proteasomal cleavage, feline TAP transport, and feline TCR repertoire recognition are unvalidated.",
                "Experimental MHC refolding / thermal-shift / IC50 binding assays and feline PBMC ELISPOT are required before any vaccine construct selection."
            ],
        },
        "crystallized_fcov_positive_controls": positive_controls_found,
        "proteins": protein_maps,
    }


def run(groove_out: Path = GROOVE_OUT, fcov_out: Path = FCOV_OUT) -> int:
    with open(FLA_PATH, encoding="utf-8") as fh:
        fla_data = json.load(fh)
    with open(HLA_PATH, encoding="utf-8") as fh:
        hla_data = json.load(fh)
    with open(PATHOGEN_PATH, encoding="utf-8") as fh:
        pathogen_data = json.load(fh)

    positions = hla_data["positions"]
    groove_summary = analyze_fla_grooves(fla_data, positions)
    fcov_map = build_fcov_candidate_map(pathogen_data, groove_summary)

    with open(groove_out, "w", encoding="utf-8") as fh:
        json.dump(groove_summary, fh, indent=2)
    with open(fcov_out, "w", encoding="utf-8") as fh:
        json.dump(fcov_map, fh, indent=2)

    rs = groove_summary["repertoire_summary"]
    print("=== FLA Groove Diversity & Representative Panel ===")
    print(f"Qualifying FLA alleles: {rs['total_qualifying_alleles']} (full 34/34: {rs['full_34pos_alleles']})")
    print(f"Unique 34-pos grooves: {rs['unique_34pos_grooves_all']} (classical E/H/K: {rs['unique_34pos_grooves_classical_EHK']})")
    print(f"Unique B+F pocket pairs (classical E/H/K): {rs['unique_BF_pocket_combinations_classical_EHK']}")
    print(f"Alleles matching B+F pockets of the 3 solved FLA structures: "
          f"{rs['alleles_matching_any_solved_BF_pocket']}/{rs['full_34pos_alleles']} "
          f"({rs['fraction_full_alleles_covered_by_3_solved_BF_pockets']*100:.1f}%)")
    for k, cov in groove_summary["panel_coverage_curve_classical_EHK"].items():
        print(f"  Classical panel {k}: min_id={cov['worst_case_min_identity']:.4f}, "
              f"P10={cov['p10_unique_groove_identity']:.4f}, "
              f"median={cov['median_unique_groove_identity']:.4f}, "
              f">=85% grooves={cov['grooves_at_least_85pct_identical']}/{cov['n_unique_grooves_evaluated']}")

    print("\n=== Empirically Anchored FCoV Candidate Epitope Map ===")
    for pk, pm in fcov_map["proteins"].items():
        print(f"  {pk}: {pm['total_unique_clean_9mers']} unique 9-mers, "
              f"{pm['exact_4_of_4_conserved_9mers']} 4/4 conserved, "
              f"{pm['conserved_ge3_matching_solved_fla_motifs']} >=3/4 conserved matching solved FLA motifs")
    print("  Positive controls recovered:", list(fcov_map["crystallized_fcov_positive_controls"].keys()))
    print(f"\nWrote {groove_out}\nWrote {fcov_out}")
    return 0


def selftest() -> int:
    print("=== SELFTEST (fla_groove_and_fcov_map.py) ===")
    errors = []
    n_checks = 0

    def check(label: str, cond: bool, detail: str = ""):
        nonlocal n_checks
        n_checks += 1
        if not cond:
            errors.append(f"{label}: {detail}")
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))
        else:
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))

    with open(HLA_PATH, encoding="utf-8") as fh:
        positions = json.load(fh)["positions"]
    with open(FLA_PATH, encoding="utf-8") as fh:
        fla_data = json.load(fh)
    with open(PATHOGEN_PATH, encoding="utf-8") as fh:
        pathogen_data = json.load(fh)

    # 1. Every pocket position is inside the 34 NetMHCpan contact positions
    pos_set = set(positions)
    missing_p = {pk: [p for p in p_list if p not in pos_set] for pk, p_list in POCKET_POSITIONS.items()}
    check("1. All A-F pocket positions belong to the 34 NetMHCpan positions",
          all(len(v) == 0 for v in missing_p.values()), str(missing_p))

    # 2. Union of A-F pockets covers key anchor residues 7, 9, 45, 63, 66, 67, 116, 167
    union_p = set().union(*POCKET_POSITIONS.values())
    req_p = {7, 9, 24, 45, 63, 66, 67, 70, 99, 116, 167, 171}
    check("2. Pocket definitions cover canonical MHC-I anchor residues",
          req_p.issubset(union_p))

    # 3. Positive-control crystal peptides satisfy their respective empirical motifs
    check("3a. RMANVSTGR (5XMF) matches FLAI-E*01801 motif",
          matches_solved_motif("RMANVSTGR", SOLVED_FLA_ALLELES["FLAI-E*01801"]))
    check("3b. P1-Asp peptide DMANVSTGR is excluded by FLAI-E*01801 A-pocket rule",
          not matches_solved_motif("DMANVSTGR", SOLVED_FLA_ALLELES["FLAI-E*01801"]))
    check("4. FLEQIDAYK (7XQU) matches FLAI-E*00301 motif",
          matches_solved_motif("FLEQIDAYK", SOLVED_FLA_ALLELES["FLAI-E*00301"]))
    check("5a. RSAVEDLLF (7XQT) matches FLAI-K*00701 motif",
          matches_solved_motif("RSAVEDLLF", SOLVED_FLA_ALLELES["FLAI-K*00701"]))
    check("5b. GSAIEDLLF (Type II FIPV homolog) also matches FLAI-K*00701 motif",
          matches_solved_motif("GSAIEDLLF", SOLVED_FLA_ALLELES["FLAI-K*00701"]))
    check("5c. Ambiguous 'X' 9-mer is rejected cleanly",
          not matches_solved_motif("FLEQXDAYK", SOLVED_FLA_ALLELES["FLAI-E*00301"]))

    # 6. Verify greedy minimax panel monotonicity: worst-case min identity strictly non-decreasing with k
    gs = analyze_fla_grooves(fla_data, positions)
    curve = gs["panel_coverage_curve_classical_EHK"]
    mins = [curve[f"k={k}"]["worst_case_min_identity"] for k in (3, 6, 10, 15)]
    check("6. Minimax panel worst-case identity increases monotonically with k",
          mins[0] <= mins[1] <= mins[2] <= mins[3] and mins[2] > mins[0],
          f"mins={mins}")

    # 7. Recommended 10-allele panel retains all 3 solved alleles as first 3 entries
    panel_reps = [p["representative_allele"] for p in gs["recommended_10_allele_classical_panel"]]
    check("7. 10-allele panel starts with the 3 experimentally solved FLA alleles",
          set(panel_reps[:3]) == {"FLAI-E*01801", "FLAI-E*00301", "FLAI-K*00701"},
          str(panel_reps[:3]))

    # 8. Panel includes FLA-H representation (closing the zero-structure FLA-H gap)
    panel_loci = {loc for p in gs["recommended_10_allele_classical_panel"] for loc in p["loci"]}
    check("8. 10-allele panel covers all 3 classical loci (FLA-E, FLA-H, FLA-K)",
          {"FLA-E", "FLA-H", "FLA-K"}.issubset(panel_loci), str(panel_loci))

    # 9. Nomenclature collision FLAI-E*01801 vs FLA-E*018:01:01:01 caught
    trap = gs["nomenclature_collision_warning"]
    check("9. Nomenclature collision between FLAI-E*01801 and FLA-E*018:01:01:01 detected",
          trap is not None and trap["identical_of_34"] < 30,
          f"identical={trap['identical_of_34']}/34" if trap else "missing")

    # 10. FCoV candidate map recovers both crystallized FCoV peptides (FLEQIDAYK 4/4, RSAVEDLLF 3/4)
    fc = build_fcov_candidate_map(pathogen_data, gs)
    pcs = fc["crystallized_fcov_positive_controls"]
    check("10a. Crystallized FCoV N peptide FLEQIDAYK recovered at 4/4 conservation",
          "FLEQIDAYK" in pcs and pcs["FLEQIDAYK"]["strains_present"] == 4)
    check("10b. Crystallized Type-I FCoV S peptide RSAVEDLLF recovered at 3/4 conservation",
          "RSAVEDLLF" in pcs and pcs["RSAVEDLLF"]["strains_present"] == 3)

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    print(f"\nSELFTEST PASSED ({n_checks}/{n_checks})")
    return 0


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        sys.exit(selftest())
    if "--out-dir" in sys.argv:
        od = Path(sys.argv[sys.argv.index("--out-dir") + 1])
        sys.exit(run(od / "fla-groove-supertypes.json", od / "fcov-conserved-epitope-candidates.json"))
    sys.exit(run())
