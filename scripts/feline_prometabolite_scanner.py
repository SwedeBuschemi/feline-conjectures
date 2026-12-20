#!/usr/bin/env python3
"""
Project 1 v3b — Systematic Feline Phase I Pro-Metabolite UGT1A6 / UGT2B31 / ACSM Trap Scanner.

Generalizes Conjecture FC-12 (`pimobendan -> O-desmethylpimobendan [UD-CG 212]`)
across the entire NioLiv curated compound library (v0 75 + v1 42 + v2 16 + Project 1b
16 + canonical pro-metabolite benchmarks) using deterministic OpenSMILES molecular-graph
Phase I biotransformation operators — generating chemically valid `MolGraph` metabolite
objects with exact recomputed implicit hydrogens and IUPAC Hill formulas, then scoring
each metabolite through `FelinePharmacologyEngine` (v2).

Tier 1 (High-Confidence Canonical Phase I Unmasking):
  1. `aryl_O_dealkylation` (CYP O-demethylation / O-deethylation: `Ar-O-Me` / `Ar-O-Et` -> `Ar-OH`)
     - Unmasks latent phenolic OH groups that hit the absent feline `UGT1A6` wall
       (e.g. `pimobendan -> UD-CG 212`, `tramadol -> O-desmethyltramadol M1`, `codeine -> morphine`).
  2. `acyclic_ester_hydrolysis` (CES1/CES2 hydrolysis: `R1-C(=O)-O-R2` -> `R1-COOH` + `HO-R2`)
     - Unmasks latent aryl/fibrate carboxylates or phenols (`aspirin -> salicylic acid`,
       `methyl salicylate -> salicylic acid`, `fenofibrate -> fenofibric acid`, `permethrin -> 3-PBA precursor`).
  3. `benzylic_alcohol_oxidation` (ADH/ALDH oxidation: `Ar-CH2OH` -> `Ar-COOH`)
     - Links benzyl alcohols and permethrin's 3-phenoxybenzyl alcohol directly to the feline
       `ACSM1/2A/2B` + `UGT2B31` aryl-carboxylate bottleneck (`benzyl alcohol -> benzoic acid`,
       `3-phenoxybenzyl alcohol -> 3-phenoxybenzoic acid`).

Tier 2 (Secondary Oxidative Watch — Reported Separately to Prevent False Alarms):
  4. `unblocked_phenyl_para_hydroxylation` (CYP hydroxylation of mono-substituted phenyl `Ph-R`
     at its open para carbon -> `p-HO-Ph-R`, e.g., `phenytoin -> p-HPPH`). Tracked separately
     because in vivo ring-hydroxylation fraction varies widely by hepatic CYP affinity.

Usage:
    python scripts/feline_prometabolite_scanner.py --selftest
    python scripts/feline_prometabolite_scanner.py --out data/feline-prometabolite-traps.json
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import deque
from pathlib import Path

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from feline_metabolic_classifier import (
    Atom,
    FEATURE_NAMES,
    MolGraph,
    extract_features,
    mechanistic_all_pathway_score,
    mechanistic_glucuronidation_score,
    parse_smiles,
)
from feline_pharmacology_cli import (
    FelinePharmacologyEngine,
    has_5_fluoropyrimidinedione_motif,
    has_6_deoxy_2_aminopurine_prodrug_motif,
    has_dithiolane_carboxylic_acid,
    has_fibrate_gem_dimethyl_carboxylic_acid,
)

BASE = SCRIPT_DIR.parent
DEFAULT_OUT = BASE / "data" / "feline-prometabolite-traps.json"

# Canonical clinical feline pro-metabolite validation benchmarks (exact IUPAC Hill formulas verified)
BENCHMARK_PRODRUGS: list[dict] = [
    {
        "id": "tramadol_benchmark",
        "name": "Tramadol (benchmark -> O-desmethyltramadol M1)",
        "smiles": "COc1cccc(C2(O)CCCCC2CN(C)C)c1",
        "formula": "C16H25NO2",
        "expected_metabolite_formula": "C15H23NO2",
        "clinical_note": "CYP2D6 O-demethylation yields active phenolic M1 (O-desmethyltramadol), whose feline t1/2 is prolonged vs dogs due to deficient feline UGT1A6/UGT2B glucuronidation (Pypendop & Ilkiw 2008).",
    },
    {
        "id": "codeine_benchmark",
        "name": "Codeine (benchmark -> Morphine)",
        "smiles": "COc1ccc2c3c1O[C@H]1[C@@H](O)C=C[C@H]4[C@@H](C2)N(C)CC[C@]314",
        "formula": "C18H21NO3",
        "expected_metabolite_formula": "C17H19NO3",
        "clinical_note": "O-demethylation converts aryl-methoxy codeine into phenolic morphine (C17H19NO3), exposing the phenolic OH limited by feline UGT deficiency.",
    },
    {
        "id": "fenofibrate_benchmark",
        "name": "Fenofibrate (benchmark -> Fenofibric acid)",
        "smiles": "CC(C)OC(=O)C(C)(C)Oc1ccc(C(=O)c2ccc(Cl)cc2)cc1",
        "formula": "C20H21ClO4",
        "expected_metabolite_formula": "C17H15ClO4",
        "clinical_note": "Isopropyl ester prodrug: parent has 0 -COOH and scores clean, yet rapid CES1 hydrolysis unmasks gem-dimethyl fenofibric acid (C17H15ClO4), hitting the absent feline UGT2B31 wall (FC-04).",
    },
    {
        "id": "phenytoin_benchmark",
        "name": "Phenytoin (Tier 2 benchmark -> p-HPPH)",
        "smiles": "O=C1NC(=O)C(c2ccccc2)(c2ccccc2)N1",
        "formula": "C15H12N2O2",
        "expected_metabolite_formula": "C15H12N2O3",
        "clinical_note": "Classic feline CYP para-hydroxylation + UGT trap: t1/2 in cats is ~40-108 h vs ~3-7 h in dogs due to slow CYP2C oxidation and UGT1A6-limited clearance of p-HPPH (Roye 1973).",
    },
]


def _rebuild_components(
    atoms_spec: list[tuple[str, bool, int, int, bool]],
    bonds_spec: list[tuple[int, int, float, bool]],
    min_heavy_atoms: int = 6,
) -> list[MolGraph]:
    """Split modified (atoms, bonds) into connected components and construct fresh MolGraphs."""
    n = len(atoms_spec)
    adj: list[list[int]] = [[] for _ in range(n)]
    for u, v, _, _ in bonds_spec:
        adj[u].append(v)
        adj[v].append(u)

    visited = [False] * n
    mols: list[MolGraph] = []
    for start in range(n):
        if visited[start]:
            continue
        comp = []
        q = deque([start])
        visited[start] = True
        while q:
            cur = q.popleft()
            comp.append(cur)
            for nb in adj[cur]:
                if not visited[nb]:
                    visited[nb] = True
                    q.append(nb)
        if len(comp) < min_heavy_atoms:
            continue
        comp_sorted = sorted(comp)
        idx_map = {old: new for new, old in enumerate(comp_sorted)}
        new_atoms = [
            Atom(
                idx=idx_map[old],
                elem=atoms_spec[old][0],
                is_aromatic=atoms_spec[old][1],
                charge=atoms_spec[old][2],
                explicit_h=atoms_spec[old][3],
                bracketed=atoms_spec[old][4],
            )
            for old in comp_sorted
        ]
        new_bonds = [
            (idx_map[u], idx_map[v], bo, exp)
            for u, v, bo, exp in bonds_spec
            if u in idx_map and v in idx_map
        ]
        mols.append(MolGraph(new_atoms, new_bonds))
    return mols


def _clone_graph_spec(mol: MolGraph) -> tuple[list[tuple[str, bool, int, int, bool]], list[tuple[int, int, float, bool]]]:
    atoms_spec = [(a.elem, a.is_aromatic, a.charge, a.explicit_h, a.bracketed) for a in mol.atoms]
    bonds_spec = list(mol.bonds)
    return atoms_spec, bonds_spec


def _bond_in_ring(mol: MolGraph, u: int, v: int) -> bool:
    return any(u in r and v in r for r in mol.rings)


def generate_aryl_o_dealkylation_metabolites(mol: MolGraph) -> list[dict]:
    """Transform acyclic aryl methyl/ethyl ethers (Ar-O-CH3 / Ar-O-CH2CH3) into phenolic Ar-OH."""
    out = []
    seen_formulas = set()
    atoms = mol.atoms
    adj = mol.adj
    for o_idx, a in enumerate(atoms):
        if a.elem != "O" or a.is_aromatic or len(adj[o_idx]) != 2:
            continue
        nbs = adj[o_idx]
        if any(bo != 1.0 for _, bo in nbs):
            continue
        nb_a, nb_b = nbs[0][0], nbs[1][0]
        # Identify aromatic C on one side and simple alkyl (Me or Et) on the other (exclude ring ethers & esters)
        ar_c, alk_c = None, None
        if atoms[nb_a].elem == "C" and atoms[nb_a].is_aromatic and atoms[nb_b].elem == "C" and not atoms[nb_b].is_aromatic:
            ar_c, alk_c = nb_a, nb_b
        elif atoms[nb_b].elem == "C" and atoms[nb_b].is_aromatic and atoms[nb_a].elem == "C" and not atoms[nb_a].is_aromatic:
            ar_c, alk_c = nb_b, nb_a
        else:
            continue
        if _bond_in_ring(mol, o_idx, alk_c):
            continue
        # Ensure alk_c is not a carbonyl C(=O) (that belongs to ester hydrolysis)
        if any(atoms[x].elem == "O" and bo == 2.0 for x, bo in adj[alk_c]):
            continue
        # Check methyl (-CH3: degree 1) or ethyl (-CH2-CH3: degree 2 with terminal CH3)
        alk_nbs = [x for x, _ in adj[alk_c] if x != o_idx]
        is_methyl = len(alk_nbs) == 0 and atoms[alk_c].total_h == 3
        is_ethyl = (
            len(alk_nbs) == 1
            and atoms[alk_c].total_h == 2
            and atoms[alk_nbs[0]].elem == "C"
            and not atoms[alk_nbs[0]].is_aromatic
            and len(adj[alk_nbs[0]]) == 1
            and atoms[alk_nbs[0]].total_h == 3
        )
        if not (is_methyl or is_ethyl):
            continue
        rxn_name = "aryl_O_demethylation" if is_methyl else "aryl_O_deethylation"
        atoms_spec, bonds_spec = _clone_graph_spec(mol)
        # Ensure phenolic O is unbracketed so MolGraph recomputes implicit_h=1
        atoms_spec[o_idx] = ("O", False, 0, 0, False)
        new_bonds = [b for b in bonds_spec if not ((b[0] == o_idx and b[1] == alk_c) or (b[0] == alk_c and b[1] == o_idx))]
        comps = _rebuild_components(atoms_spec, new_bonds, min_heavy_atoms=6)
        for cm in comps:
            f = cm.hill_formula()
            if (rxn_name, f) not in seen_formulas:
                seen_formulas.add((rxn_name, f))
                out.append({"reaction": rxn_name, "tier": "TIER1_CANONICAL_UNMASKING", "mol": cm, "formula": f})
    return out


def generate_ester_hydrolysis_metabolites(mol: MolGraph) -> list[dict]:
    """Hydrolyze acyclic esters R1-C(=O)-O-R2 -> R1-C(=O)OH + HO-R2 (CES1/CES2)."""
    out = []
    seen = set()
    atoms = mol.atoms
    adj = mol.adj
    for c_idx, a in enumerate(atoms):
        if a.elem != "C" or a.is_aromatic:
            continue
        has_co = any(atoms[nb].elem == "O" and bo == 2.0 for nb, bo in adj[c_idx])
        if not has_co:
            continue
        for o_idx, bo in adj[c_idx]:
            if bo != 1.0 or atoms[o_idx].elem != "O" or atoms[o_idx].is_aromatic or len(adj[o_idx]) != 2:
                continue
            if _bond_in_ring(mol, c_idx, o_idx):
                continue  # Exclude cyclic lactones from simple acyclic ester cleavage
            other_nb = next(x for x, _ in adj[o_idx] if x != c_idx)
            if atoms[other_nb].elem != "C":
                continue
            # Exclude carbonate/carbamate/anhydride if other_nb is carbonyl
            if any(atoms[x].elem == "O" and xbo == 2.0 for x, xbo in adj[other_nb]):
                continue
            atoms_spec, bonds_spec = _clone_graph_spec(mol)
            atoms_spec[o_idx] = ("O", False, 0, 0, False)
            new_bonds = [b for b in bonds_spec if not ((b[0] == c_idx and b[1] == o_idx) or (b[0] == o_idx and b[1] == c_idx))]
            # Add new hydroxyl O attached to carbonyl carbon c_idx to form -C(=O)OH
            oh_idx = len(atoms_spec)
            atoms_spec.append(("O", False, 0, 0, False))
            new_bonds.append((c_idx, oh_idx, 1.0, False))
            comps = _rebuild_components(atoms_spec, new_bonds, min_heavy_atoms=6)
            for cm in comps:
                f = cm.hill_formula()
                if ("ester_hydrolysis", f) not in seen:
                    seen.add(("ester_hydrolysis", f))
                    out.append({"reaction": "ester_hydrolysis", "tier": "TIER1_CANONICAL_UNMASKING", "mol": cm, "formula": f})
    return out


def generate_benzylic_alcohol_oxidation_metabolites(mol: MolGraph) -> list[dict]:
    """Oxidize primary benzylic alcohols Ar-CH2-OH -> Ar-C(=O)OH (ADH/ALDH)."""
    out = []
    seen = set()
    atoms = mol.atoms
    adj = mol.adj
    for c_idx, a in enumerate(atoms):
        if a.elem != "C" or a.is_aromatic or a.total_h != 2 or len(adj[c_idx]) != 2:
            continue
        nbs = adj[c_idx]
        if any(bo != 1.0 for _, bo in nbs):
            continue
        nb1, nb2 = nbs[0][0], nbs[1][0]
        ar_c, oh_o = None, None
        if atoms[nb1].elem == "C" and atoms[nb1].is_aromatic and atoms[nb2].elem == "O" and len(adj[nb2]) == 1:
            ar_c, oh_o = nb1, nb2
        elif atoms[nb2].elem == "C" and atoms[nb2].is_aromatic and atoms[nb1].elem == "O" and len(adj[nb1]) == 1:
            ar_c, oh_o = nb2, nb1
        else:
            continue
        atoms_spec, bonds_spec = _clone_graph_spec(mol)
        atoms_spec[c_idx] = ("C", False, 0, 0, False)
        atoms_spec[oh_o] = ("O", False, 0, 0, False)
        keto_idx = len(atoms_spec)
        atoms_spec.append(("O", False, 0, 0, False))
        bonds_spec.append((c_idx, keto_idx, 2.0, True))
        comps = _rebuild_components(atoms_spec, bonds_spec, min_heavy_atoms=6)
        for cm in comps:
            f = cm.hill_formula()
            if ("benzylic_alcohol_oxidation", f) not in seen:
                seen.add(("benzylic_alcohol_oxidation", f))
                out.append({"reaction": "benzylic_alcohol_oxidation", "tier": "TIER1_CANONICAL_UNMASKING", "mol": cm, "formula": f})
    return out


def generate_para_hydroxylation_metabolites(mol: MolGraph) -> list[dict]:
    """Tier 2 watch: hydroxylate open para carbon of mono-substituted phenyl rings (Ph-R -> p-HO-Ph-R)."""
    out = []
    seen = set()
    atoms = mol.atoms
    adj = mol.adj
    for ring in mol.rings:
        if len(ring) != 6:
            continue
        if not all(atoms[i].elem == "C" and atoms[i].is_aromatic for i in ring):
            continue
        # Check mono-substituted phenyl ring: exactly 1 ring atom has an exocyclic neighbor, 5 have degree 2 (cH)
        subs = [i for i in ring if len(adj[i]) > 2]
        if len(subs) != 1:
            continue
        sub_atom = subs[0]
        # Find para atom (shortest path distance 3 within the 6-ring)
        ring_set = set(ring)
        dist = {sub_atom: 0}
        q = deque([sub_atom])
        while q:
            cur = q.popleft()
            for nb, _ in adj[cur]:
                if nb in ring_set and nb not in dist:
                    dist[nb] = dist[cur] + 1
                    q.append(nb)
        para_atoms = [i for i, d in dist.items() if d == 3 and atoms[i].total_h == 1]
        if not para_atoms:
            continue
        p_idx = para_atoms[0]
        atoms_spec, bonds_spec = _clone_graph_spec(mol)
        oh_idx = len(atoms_spec)
        atoms_spec.append(("O", False, 0, 0, False))
        bonds_spec.append((p_idx, oh_idx, 1.0, False))
        comps = _rebuild_components(atoms_spec, bonds_spec, min_heavy_atoms=6)
        for cm in comps:
            f = cm.hill_formula()
            if ("phenyl_para_hydroxylation", f) not in seen:
                seen.add(("phenyl_para_hydroxylation", f))
                out.append({"reaction": "phenyl_para_hydroxylation", "tier": "TIER2_SECONDARY_OXIDATIVE_WATCH", "mol": cm, "formula": f})
    return out


def score_molgraph_mechanistic(mol: MolGraph, engine: FelinePharmacologyEngine) -> dict:
    """Score any MolGraph (parent or generated metabolite) through v2 mechanistic + ML rules."""
    fd = extract_features(mol)
    x_vec = np.array([[fd[k] for k in FEATURE_NAMES]], dtype=np.float64)
    ml_gluc = 0.5 * float(engine.lr_gluc.predict_proba(x_vec)[0, 1]) + 0.5 * float(engine.rf_gluc.predict_proba(x_vec)[0, 1])
    ml_all = 0.5 * float(engine.lr_all.predict_proba(x_vec)[0, 1]) + 0.5 * float(engine.rf_all.predict_proba(x_vec)[0, 1])
    h_gluc = mechanistic_glucuronidation_score(fd)
    h_all, flags = mechanistic_all_pathway_score(fd)
    flags = list(flags)
    if has_fibrate_gem_dimethyl_carboxylic_acid(mol):
        flags.append("UGT2B31_fibrate_gem_dimethyl_acyl_glucuronide_v2")
        h_gluc = max(h_gluc, 0.78)
        h_all = max(h_all, 0.78)
    if has_5_fluoropyrimidinedione_motif(mol):
        flags.append("DPYD_intact_fluoroacetate_catabolic_hazard_v2")
        h_all = max(h_all, 0.88)
    if has_dithiolane_carboxylic_acid(mol):
        flags.append("ACSM_UGT2B_exogenous_beta_ox_trap_v2")
        h_all = max(h_all, 0.85)
    if has_6_deoxy_2_aminopurine_prodrug_motif(mol):
        flags.append("AOX1P_hepatic_prodrug_bioactivation_defect_v2")

    if (ml_gluc >= 0.60 or ml_all >= 0.60) and h_all >= 0.50:
        tier = "HIGH_RISK_CONCORDANT_METABOLIC_TRAP"
    elif h_all >= 0.70:
        tier = "HIGH_RISK_MECHANISTIC_PATHWAY_ALERT"
    elif ml_gluc >= 0.60 or ml_all >= 0.60:
        tier = "MODERATE_HIGH_ML_STRUCTURAL_CAUTION"
    elif ml_gluc >= 0.35 or ml_all >= 0.35 or len(flags) > 0:
        tier = "MODERATE_METABOLIC_CAUTION"
    else:
        tier = "LOW_FELINE_CONJUGATION_DEFICIENCY_RISK"

    return {
        "formula": mol.hill_formula(),
        "mw": fd["mw"],
        "n_phenolic_oh": int(fd["n_phenolic_oh"]),
        "has_carboxylic_acid": bool(fd["has_carboxylic_acid"] > 0.5),
        "risk_tier": tier,
        "ml_glucuronidation_prob": round(ml_gluc, 4),
        "ml_all_pathway_prob": round(ml_all, 4),
        "heuristic_glucuronidation_score": round(h_gluc, 4),
        "heuristic_all_pathway_score": round(h_all, 4),
        "triggered_flags": flags,
    }


def scan_compound_prometabolites(
    smiles: str,
    name: str,
    engine: FelinePharmacologyEngine,
    include_tier2_para_hydroxylation: bool = True,
) -> dict:
    """Run deterministic Phase I metabolite generation & compare parent vs metabolite feline flags."""
    parent_mol = parse_smiles(smiles)
    parent_score = score_molgraph_mechanistic(parent_mol, engine)
    parent_flags = set(parent_score["triggered_flags"])

    # Tier 1: direct Phase I unmasking (+ two-step ester hydrolysis -> benzylic alcohol oxidation for permethrin!)
    raw_mets = (
        generate_aryl_o_dealkylation_metabolites(parent_mol)
        + generate_ester_hydrolysis_metabolites(parent_mol)
        + generate_benzylic_alcohol_oxidation_metabolites(parent_mol)
    )
    # Two-step cascade: if ester hydrolysis yields a benzylic alcohol (e.g., permethrin -> 3-phenoxybenzyl alcohol),
    # also oxidize it -> 3-phenoxybenzoic acid (3-PBA)!
    two_step = []
    for m in list(raw_mets):
        if m["reaction"] == "ester_hydrolysis":
            for ox in generate_benzylic_alcohol_oxidation_metabolites(m["mol"]):
                two_step.append({
                    "reaction": "ester_hydrolysis_then_benzylic_oxidation",
                    "tier": "TIER1_CANONICAL_UNMASKING",
                    "mol": ox["mol"],
                    "formula": ox["formula"],
                })
    raw_mets.extend(two_step)
    if include_tier2_para_hydroxylation:
        raw_mets.extend(generate_para_hydroxylation_metabolites(parent_mol))

    metabolite_reports = []
    tier1_newly_unmasked = []
    tier2_newly_unmasked = []
    seen_key = set()

    for m in raw_mets:
        key = (m["reaction"], m["formula"])
        if key in seen_key:
            continue
        seen_key.add(key)
        ms = score_molgraph_mechanistic(m["mol"], engine)
        new_flags = sorted(set(ms["triggered_flags"]) - parent_flags)
        unmasks_trap = bool(
            len(new_flags) > 0
            or (ms["n_phenolic_oh"] > parent_score["n_phenolic_oh"] and "UGT1A6_planar_or_polyphenol" in ms["triggered_flags"])
            or ("HIGH_RISK" in ms["risk_tier"] and "HIGH_RISK" not in parent_score["risk_tier"])
        )
        rec = {
            "reaction": m["reaction"],
            "tier": m["tier"],
            "metabolite_formula": ms["formula"],
            "metabolite_mw": ms["mw"],
            "metabolite_n_phenolic_oh": ms["n_phenolic_oh"],
            "metabolite_risk_tier": ms["risk_tier"],
            "metabolite_heuristic_gluc_score": ms["heuristic_glucuronidation_score"],
            "metabolite_triggered_flags": ms["triggered_flags"],
            "newly_unmasked_flags": new_flags,
            "unmasks_hidden_feline_trap": unmasks_trap,
        }
        metabolite_reports.append(rec)
        if unmasks_trap:
            if m["tier"] == "TIER1_CANONICAL_UNMASKING":
                tier1_newly_unmasked.append(rec)
            else:
                tier2_newly_unmasked.append(rec)

    parent_clean_hidden_tier1 = bool(
        "HIGH_RISK" not in parent_score["risk_tier"]
        and any(len(r["newly_unmasked_flags"]) > 0 for r in tier1_newly_unmasked)
    )

    return {
        "name": name,
        "parent_formula": parent_score["formula"],
        "parent_risk_tier": parent_score["risk_tier"],
        "parent_n_phenolic_oh": parent_score["n_phenolic_oh"],
        "parent_triggered_flags": parent_score["triggered_flags"],
        "n_metabolites_generated": len(metabolite_reports),
        "n_tier1_hidden_traps": len(tier1_newly_unmasked),
        "n_tier2_para_hydroxylation_watches": len(tier2_newly_unmasked),
        "parent_scored_non_high_risk_but_tier1_metabolite_unmasks_trap": parent_clean_hidden_tier1,
        "tier1_unmasked_metabolites": tier1_newly_unmasked,
        "tier2_oxidative_watch_metabolites": tier2_newly_unmasked,
        "all_metabolites": metabolite_reports,
    }


def load_all_repo_compounds() -> list[dict]:
    """Load deduplicated library across v0 (75), v1 (42), v2 CKD (16), Project 1b HCM (16), + 4 benchmarks."""
    items = []
    seen_smiles = set()
    seen_ids = set()

    def add_item(cid: str, name: str, smiles: str, formula: str, source: str):
        norm_id = cid.replace("_benchmark", "")
        if smiles in seen_smiles or norm_id in seen_ids:
            return
        seen_smiles.add(smiles)
        seen_ids.add(norm_id)
        items.append({"id": cid, "name": name, "smiles": smiles, "formula": formula, "source": source})

    v0 = json.loads((BASE / "data" / "feline-drug-structures-and-controls.json").read_text(encoding="utf-8"))
    for r in v0["ground_truth_compounds"]:
        add_item(r["id"], r["name"], r["smiles"], r["formula"], "v0_ground_truth")
    for r in v0["repurposing_candidates"]:
        add_item(r["id"], r["name"], r["smiles"], r["formula"], "v0_repurposing")

    v1 = json.loads((BASE / "data" / "feline-vet-otc-screening-panel.json").read_text(encoding="utf-8"))
    for r in v1["screening_compounds"]:
        add_item(r["id"], r["name"], r["smiles"], r["formula"], "v1_vet_otc")

    # Import v2 CKD 16-compound & Project 1b 16-compound panels directly so SMILES stay canonical
    from feline_ckd_omics_integration import COTRIAGE_COMPOUNDS
    for r in COTRIAGE_COMPOUNDS:
        add_item(r["id"], r["name"], r["smiles"], r["formula"], "v2_ckd_cotriage")

    from feline_hcm_cardiorenal_triage import HCM_CARDIORENAL_PANEL
    for r in HCM_CARDIORENAL_PANEL:
        add_item(r["id"], r["name"], r["smiles"], r["formula"], "p1b_hcm_cardiorenal")

    for r in BENCHMARK_PRODRUGS:
        add_item(r["id"], r["name"], r["smiles"], r["formula"], "v3b_prometabolite_benchmark")

    return items


def build_prometabolite_catalog(out_path: Path) -> dict:
    engine = FelinePharmacologyEngine()
    compounds = load_all_repo_compounds()

    tier1_hidden_blindspots = []
    tier1_amplified_known = []
    tier2_only_watches = []
    clean_no_trap = []

    for c in compounds:
        rep = scan_compound_prometabolites(c["smiles"], c["name"], engine, include_tier2_para_hydroxylation=True)
        summary_entry = {
            "id": c["id"],
            "name": c["name"],
            "source": c["source"],
            "parent_formula": rep["parent_formula"],
            "parent_risk_tier": rep["parent_risk_tier"],
            "parent_triggered_flags": rep["parent_triggered_flags"],
            "n_tier1_hidden_traps": rep["n_tier1_hidden_traps"],
            "n_tier2_para_hydroxylation_watches": rep["n_tier2_para_hydroxylation_watches"],
            "tier1_unmasked_metabolites": rep["tier1_unmasked_metabolites"],
            "tier2_oxidative_watch_metabolites": rep["tier2_oxidative_watch_metabolites"],
        }
        if rep["parent_scored_non_high_risk_but_tier1_metabolite_unmasks_trap"]:
            tier1_hidden_blindspots.append(summary_entry)
        elif rep["n_tier1_hidden_traps"] > 0:
            tier1_amplified_known.append(summary_entry)
        elif rep["n_tier2_para_hydroxylation_watches"] > 0:
            tier2_only_watches.append(summary_entry)
        else:
            clean_no_trap.append(c["id"])

    doc = {
        "metadata": {
            "description": "Project 1 v3b: Systematic Phase I Pro-Metabolite Feline UGT1A6/UGT2B31/ACSM Trap Audit across all deduplicated NioLiv compounds",
            "created": "2026-12-18",
            "script": "scripts/feline_prometabolite_scanner.py",
            "n_unique_compounds_scanned": len(compounds),
            "n_tier1_hidden_blindspots_parent_non_high_risk": len(tier1_hidden_blindspots),
            "n_tier1_amplified_on_already_high_risk_parent": len(tier1_amplified_known),
            "n_tier2_para_hydroxylation_watch_only": len(tier2_only_watches),
            "n_clean_parent_and_metabolites": len(clean_no_trap),
            "caveat": (
                "Graph-based Phase I rules identify structural metabolic *competence* (whether a canonical O-demethylation, "
                "ester hydrolysis, or benzylic oxidation unmasks a feline UGT1A6/UGT2B31/ACSM liability), NOT quantitative "
                "in vivo fraction metabolized (fm). A compound with an aryl-OMe group that is cleared mainly unchanged "
                "or via an orthogonal CYP3A/biliary route (e.g., apixaban, diltiazem, sildenafil) requires feline microsome "
                "metabolite-ID to quantify whether the phenolic metabolite accumulates at clinical doses."
            ),
        },
        "tier1_hidden_blindspots_missed_by_parent_only_screener": tier1_hidden_blindspots,
        "tier1_metabolite_amplifiers_on_already_flagged_parents": tier1_amplified_known,
        "tier2_secondary_para_hydroxylation_watches_summary": [
            {"id": x["id"], "name": x["name"], "source": x["source"], "parent_risk_tier": x["parent_risk_tier"], "n_tier2": x["n_tier2_para_hydroxylation_watches"]}
            for x in tier2_only_watches
        ],
        "clean_no_pro_metabolite_trap_ids": clean_no_trap,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc, indent=2), encoding="utf-8")
    return doc


def selftest() -> int:
    print("=== SELFTEST (feline_prometabolite_scanner.py) ===")
    errors = []

    def check(label: str, cond: bool, detail: str = ""):
        if not cond:
            errors.append(f"{label}: {detail}")
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))
        else:
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))

    engine = FelinePharmacologyEngine()

    # 1. Verify all 4 benchmark prodrug SMILES match exact IUPAC Hill formulas
    bad_f = [b["id"] for b in BENCHMARK_PRODRUGS if parse_smiles(b["smiles"]).hill_formula() != b["formula"]]
    check("1. All 4 clinical pro-metabolite benchmark SMILES match exact IUPAC Hill formulas", len(bad_f) == 0, str(bad_f))

    # 2. Pimobendan (C19H18N4O2) -> O-desmethylpimobendan UD-CG 212 (C18H16N4O2) unmasks UGT1A6 trap
    r_pimo = scan_compound_prometabolites("COc1ccc(-c2nc3ccc(C4=NNC(=O)CC4C)cc3[nH]2)cc1", "Pimobendan", engine)
    check("2. Pimobendan -> UD-CG 212 (C18H16N4O2) unmasks hidden Tier 1 UGT1A6 phenolic trap",
          r_pimo["parent_scored_non_high_risk_but_tier1_metabolite_unmasks_trap"]
          and any(m["metabolite_formula"] == "C18H16N4O2" and "UGT1A6_planar_or_polyphenol" in m["newly_unmasked_flags"]
                  for m in r_pimo["tier1_unmasked_metabolites"]))

    # 3. Tramadol (C16H25NO2) -> O-desmethyltramadol M1 (C15H23NO2) & Codeine (C18H21NO3) -> Morphine (C17H19NO3)
    r_tram = scan_compound_prometabolites(BENCHMARK_PRODRUGS[0]["smiles"], "Tramadol", engine)
    r_cod = scan_compound_prometabolites(BENCHMARK_PRODRUGS[1]["smiles"], "Codeine", engine)
    check("3. Tramadol -> M1 (C15H23NO2) & Codeine -> Morphine (C17H19NO3) unmask hidden Tier 1 UGT1A6 traps",
          any(m["metabolite_formula"] == "C15H23NO2" and "UGT1A6_planar_or_polyphenol" in m["newly_unmasked_flags"] for m in r_tram["tier1_unmasked_metabolites"])
          and any(m["metabolite_formula"] == "C17H19NO3" and "UGT1A6_planar_or_polyphenol" in m["newly_unmasked_flags"] for m in r_cod["tier1_unmasked_metabolites"]))

    # 4. Fenofibrate ester prodrug (C20H21ClO4) -> Fenofibric acid (C17H15ClO4) unmasks UGT2B31 gem-dimethyl fibrate trap!
    r_feno = scan_compound_prometabolites(BENCHMARK_PRODRUGS[2]["smiles"], "Fenofibrate", engine)
    check("4. Fenofibrate ester prodrug (C20H21ClO4) -> Fenofibric acid (C17H15ClO4) unmasks UGT2B31 gem-dimethyl trap",
          r_feno["parent_scored_non_high_risk_but_tier1_metabolite_unmasks_trap"]
          and any(m["metabolite_formula"] == "C17H15ClO4" and "UGT2B31_fibrate_gem_dimethyl_acyl_glucuronide_v2" in m["newly_unmasked_flags"]
                  for m in r_feno["tier1_unmasked_metabolites"]))

    # 5. Aspirin -> Salicylic acid (C7H6O3) unmasks phenolic OH + Permethrin -> 3-PBA (C13H10O3) unmasks aryl-COOH!
    r_asp = scan_compound_prometabolites("CC(=O)Oc1ccccc1C(=O)O", "Aspirin", engine)
    v0 = json.loads((BASE / "data" / "feline-drug-structures-and-controls.json").read_text(encoding="utf-8"))
    perm_sm = next(r["smiles"] for r in v0["ground_truth_compounds"] if r["id"] == "permethrin")
    r_perm = scan_compound_prometabolites(perm_sm, "Permethrin", engine)
    check("5. Aspirin -> Salicylic acid (C7H6O3) unmasks UGT1A6 phenol & Permethrin two-step -> 3-PBA (C13H10O3) unmasks aryl-COOH",
          any(m["metabolite_formula"] == "C7H6O3" and "UGT1A6_planar_or_polyphenol" in m["newly_unmasked_flags"] for m in r_asp["tier1_unmasked_metabolites"])
          and any(m["metabolite_formula"] == "C13H10O3" and "UGT2B31_acyl_or_glycine_carboxylate" in m["newly_unmasked_flags"] for m in r_perm["tier1_unmasked_metabolites"]))

    # 6. Phenytoin triggers Tier 2 para-hydroxylation watch (C15H12N2O3, p-HPPH) without false Tier 1 flag
    r_pheny = scan_compound_prometabolites(BENCHMARK_PRODRUGS[3]["smiles"], "Phenytoin", engine)
    check("6. Phenytoin triggers Tier 2 para-hydroxylation watch (C15H12N2O3) with 0 Tier 1 flags",
          r_pheny["n_tier1_hidden_traps"] == 0
          and any(m["metabolite_formula"] == "C15H12N2O3" for m in r_pheny["tier2_oxidative_watch_metabolites"]))

    # 7. Negative controls (gabapentin, ruxolitinib, aficamten, levetiracetam) produce ZERO Tier 1 traps
    neg_smiles = [
        ("Gabapentin", "NCC1(CC(=O)O)CCCCC1"),
        ("Ruxolitinib", "N#CC[C@H](C1CCCC1)n1cc(-c2ncnc3[nH]ccc23)cn1"),
        ("Aficamten", "CCC1=NC(=NO1)C2=CC3=C(C=C2)[C@@H](CC3)NC(=O)C4=CN(N=C4)C"),
        ("Levetiracetam", "CC[C@@H](C(N)=O)N1CCCC1=O"),
    ]
    bad_neg = [nm for nm, sm in neg_smiles if scan_compound_prometabolites(sm, nm, engine)["n_tier1_hidden_traps"] > 0]
    check("7. Clean negative controls (gabapentin, ruxolitinib, aficamten, levetiracetam) produce 0 Tier 1 traps",
          len(bad_neg) == 0, str(bad_neg))

    # 8. If catalog JSON exists on disk, verify >=130 unique compounds scanned with zero duplicate IDs
    if DEFAULT_OUT.exists():
        saved = json.loads(DEFAULT_OUT.read_text(encoding="utf-8"))
        hidden_ids = [x["id"] for x in saved["tier1_hidden_blindspots_missed_by_parent_only_screener"]]
        check("8. Saved feline-prometabolite-traps.json covers >=130 deduplicated compounds with unique IDs",
              saved["metadata"]["n_unique_compounds_scanned"] >= 130
              and len(hidden_ids) == len(set(hidden_ids)),
              f"n={saved['metadata']['n_unique_compounds_scanned']}, tier1_hidden={len(hidden_ids)}")

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    n_ok = 8 if DEFAULT_OUT.exists() else 7
    print(f"\nSELFTEST PASSED ({n_ok}/{n_ok})")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Systematic Feline Phase I Pro-Metabolite Trap Scanner (Project 1 v3b)")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()

    if args.selftest:
        return selftest()

    doc = build_prometabolite_catalog(args.out)
    m = doc["metadata"]
    print(
        f"[OK] Wrote {args.out} | scanned={m['n_unique_compounds_scanned']}, "
        f"tier1_hidden_blindspots={m['n_tier1_hidden_blindspots_parent_non_high_risk']}, "
        f"tier1_amplified={m['n_tier1_amplified_on_already_high_risk_parent']}, "
        f"tier2_watch_only={m['n_tier2_para_hydroxylation_watch_only']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
