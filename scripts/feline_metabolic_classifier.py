#!/usr/bin/env python3
"""
Feline Drug-Metabolism & Glucuronidation-Risk Classifier (Project 1 Deliverable #2).

Implements the first deliverable specified in docs/feline-compute-program-scope.md:
a chemical-structure-based classifier flagging high feline toxicity / dose-adjustment
risk due to glucuronidation dependence (UGT1A6 + UGT2B31 pseudogenes, limited glycine
conjugation) and secondary feline metabolic/transporter defects (NAT2 absence, low
TPMT, defective ABCG2), evaluated against the cited ground-truth feline drug dataset
under strict chemotype-grouped cross-validation (StratifiedGroupKFold).

Key design principles (standing repo rules)
-------------------------------------------
1. Zero silent chemical parsing errors: includes a complete OpenSMILES molecular
   graph parser (atoms, bond orders, aromaticity, ring perception via cycle basis,
   exact Hill molecular formula & molar mass) and verifies EVERY compound in
   data/feline-drug-structures-and-controls.json against its published formula in
   `--selftest`.
2. Zero scaffold-leakage cheating: cross-validation groups structural congeners
   together (`chemotype_group`), so ibuprofen/naproxen/carprofen/ketoprofen or
   aspirin/salicylic_acid/benzoic_acid/benzyl_alcohol NEVER split across train/test.
3. Evaluates BOTH targets transparently:
   - Target A (`glucuronidation_dependent`): primary scope target ("high feline-tox
     risk due to glucuronidation dependence").
   - Target B (`feline_liability` all-pathway): all 31 feline-toxic/dose-adjust
     small molecules vs 30 feline-safe comparators, explicitly documenting false
     negatives (idiosyncratic oral diazepam, 5-FU, alpha-lipoic acid) and false
     positives ("hard negatives" amoxicillin, terbutaline, telmisartan, furosemide,
     robenacoxib — explaining why high TPSA/renal excretion or microgram dosing
     rescues them!).
4. Compares four transparent model formulations:
   - `grouped_cv_pure_physchem_rf`: Random Forest on the 12 generic physicochemical/
     topological descriptors ONLY (zero feline pathway alert features; strictly out-of-fold)
   - `grouped_cv_logreg_l2`: L2-Regularized Logistic Regression on descriptors + alerts
     (`StratifiedGroupKFold`, strictly out-of-fold)
   - `grouped_cv_random_forest`: Random Forest on descriptors + alerts
     (`StratifiedGroupKFold`, strictly out-of-fold)
   - `grouped_cv_ml_ensemble`: 50/50 blend of out-of-fold L2-LogReg + out-of-fold RF
     (100% out-of-fold generalization benchmark; zero in-sample rule blending)
   Plus `domain_alert_heuristic_insample` reported separately as a literature-curated
   mechanistic structural-alert reference (explicitly flagged as in-sample domain-informed
   upper bound, NOT an out-of-fold test).
5. Applies the ensemble to the 14-compound Feline CKD & Longevity Repurposing Panel
   (velagliflozin, bexagliflozin, dapagliflozin, empagliflozin, resveratrol,
   quercetin, fisetin, curcumin, dasatinib, metformin, pirfenidone, pentoxifylline,
   GS-441524, molnupiravir).

Usage:
    python scripts/feline_metabolic_classifier.py --selftest
    python scripts/feline_metabolic_classifier.py
"""
from __future__ import annotations

import json
import math
import sys
from collections import Counter, deque
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    confusion_matrix,
    matthews_corrcoef,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

BASE = Path(__file__).absolute().parent.parent
DATA_PATH = BASE / "data" / "feline-drug-structures-and-controls.json"
OUT_PATH = BASE / "data" / "feline-tox-classifier-results.json"

ATOMIC_MASS = {
    "H": 1.00794,
    "B": 10.811,
    "C": 12.0107,
    "N": 14.0067,
    "O": 15.9994,
    "F": 18.9984,
    "P": 30.9738,
    "S": 32.065,
    "Cl": 35.453,
    "Br": 79.904,
    "I": 126.9045,
}

# Wildman-Crippen-inspired atomic logP contributions (simplified additive lipophilicity)
ATOM_LOGP = {
    ("C", True): 0.158,
    ("C", False): 0.144,
    ("N", True): -0.42,
    ("N", False): -0.55,
    ("O", True): -0.15,
    ("O", False): -0.29,
    ("S", True): 0.35,
    ("S", False): 0.40,
    ("F", False): 0.42,
    ("Cl", False): 0.69,
    ("Br", False): 0.85,
    ("I", False): 1.05,
    ("P", False): -0.20,
}


@dataclass
class Atom:
    idx: int
    elem: str
    is_aromatic: bool
    charge: int = 0
    explicit_h: int = 0
    bracketed: bool = False
    implicit_h: int = 0
    input_aromatic: bool | None = None

    def __post_init__(self) -> None:
        if self.input_aromatic is None:
            self.input_aromatic = self.is_aromatic

    @property
    def total_h(self) -> int:
        return self.explicit_h + self.implicit_h


class MolGraph:
    """Lightweight, deterministic OpenSMILES molecular graph."""

    def __init__(self, atoms: list[Atom], bonds: list[tuple[int, int, float, bool]]):
        self.atoms = atoms
        for a in self.atoms:
            a.is_aromatic = bool(a.input_aromatic)
        self.bonds = bonds  # (u, v, order, is_explicit_multibond)
        self.adj: list[list[tuple[int, float]]] = [[] for _ in atoms]
        for u, v, order, _ in bonds:
            self.adj[u].append((v, order))
            self.adj[v].append((u, order))
        self._assign_hydrogens()
        self.rings = self._find_small_rings(max_size=8)
        self.in_ring = {i for r in self.rings for i in r}
        self._perceive_kekule_aromatic()

    def _assign_hydrogens(self) -> None:
        for a in self.atoms:
            if a.bracketed:
                a.implicit_h = 0
                continue
            deg = len(self.adj[a.idx])
            if a.is_aromatic:
                if a.elem == "C":
                    # Each neighbour uses 1 sigma bond; 1 pi electron is in ring aromaticity;
                    # any explicit double/triple bond (e.g. c(=O)) consumes additional valence.
                    extra = sum(max(0.0, bo - 1.0) for _, bo in self.adj[a.idx] if bo >= 2.0)
                    a.implicit_h = max(0, int(round(4.0 - (deg + 1.0 + extra))))
                else:
                    # Unbracketed aromatic n, o, s carry 0 H in OpenSMILES ([nH] is bracketed)
                    a.implicit_h = 0
            else:
                bo_sum = int(round(sum(bo for _, bo in self.adj[a.idx])))
                if a.elem == "C":
                    a.implicit_h = max(0, 4 - bo_sum)
                elif a.elem in ("N", "P"):
                    v = 3 if bo_sum <= 3 else 5
                    a.implicit_h = max(0, v - bo_sum)
                elif a.elem == "O":
                    a.implicit_h = max(0, 2 - bo_sum)
                elif a.elem == "S":
                    v = 2 if bo_sum <= 2 else (4 if bo_sum <= 4 else 6)
                    a.implicit_h = max(0, v - bo_sum)
                elif a.elem in ("F", "Cl", "Br", "I"):
                    a.implicit_h = max(0, 1 - bo_sum)
                elif a.elem == "B":
                    a.implicit_h = max(0, 3 - bo_sum)

    def _find_small_rings(self, max_size: int = 8) -> list[tuple[int, ...]]:
        """Find chordless elementary cycles up to `max_size`."""
        seen_sets: set[frozenset[int]] = set()
        rings: list[tuple[int, ...]] = []
        for u, v, _, _ in self.bonds:
            # Shortest path from u to v without edge (u, v)
            q = deque([(u, [u])])
            visited = {u: 0}
            while q:
                curr, path = q.popleft()
                if len(path) > max_size:
                    continue
                for nxt, _ in self.adj[curr]:
                    if curr == u and nxt == v:
                        continue
                    if nxt == v and len(path) >= 2:
                        cycle = path + [v]
                        if len(cycle) <= max_size:
                            fset = frozenset(cycle)
                            if fset not in seen_sets:
                                seen_sets.add(fset)
                                rings.append(tuple(cycle))
                        continue
                    if nxt not in path and len(path) < max_size:
                        if visited.get(nxt, 999) >= len(path):
                            visited[nxt] = len(path)
                            q.append((nxt, path + [nxt]))
        return rings

    def _perceive_kekule_aromatic(self) -> None:
        """Perceive 6-pi Huckel aromaticity across Kekule 5- and 6-membered C/N/O/S rings (including fused bicyclics, 4-pyridones, and heteroaromatics)."""
        changed = True
        while changed:
            changed = False
            for r in self.rings:
                if len(r) not in (5, 6) or all(self.atoms[i].is_aromatic for i in r):
                    continue
                r_set = set(r)
                pi_e = 0
                ok = True
                for idx in r:
                    a = self.atoms[idx]
                    if a.elem not in ("C", "N", "O", "S") or a.charge != 0:
                        ok = False
                        break
                    endo_nbs = [(nb, bo) for nb, bo in self.adj[idx] if nb in r_set]
                    exo_nbs = [(nb, bo) for nb, bo in self.adj[idx] if nb not in r_set]
                    endo_dbl = sum(1 for _, bo in endo_nbs if bo == 2.0)
                    if any(bo > 2.0 for _, bo in self.adj[idx]) or endo_dbl > 1:
                        ok = False
                        break
                    exo_dbl_non_arom = [
                        (nb, bo)
                        for nb, bo in exo_nbs
                        if bo >= 2.0 and not (a.is_aromatic and self.atoms[nb].is_aromatic)
                    ]
                    shared_arom_nbs = [
                        nb for nb, _ in endo_nbs if a.is_aromatic and self.atoms[nb].is_aromatic
                    ]
                    if endo_dbl == 1:
                        if exo_dbl_non_arom or a.elem not in ("C", "N"):
                            ok = False
                            break
                        pi_e += 1
                    elif shared_arom_nbs:
                        if exo_dbl_non_arom:
                            ok = False
                            break
                        if a.elem == "C":
                            pi_e += 1
                        elif a.elem == "N":
                            has_any_dbl = any(bo == 2.0 for _, bo in self.adj[idx])
                            pi_e += 1 if has_any_dbl else 2
                        else:
                            ok = False
                            break
                    else:
                        if a.elem == "C":
                            if (
                                len(exo_dbl_non_arom) == 1
                                and a.total_h == 0
                                and self.atoms[exo_dbl_non_arom[0][0]].elem in ("O", "S")
                            ):
                                pi_e += 0
                            else:
                                ok = False
                                break
                        elif a.elem == "N":
                            if not exo_dbl_non_arom and (len(self.adj[idx]) + a.total_h == 3):
                                pi_e += 2
                            else:
                                ok = False
                                break
                        elif a.elem in ("O", "S"):
                            if not exo_nbs and a.total_h == 0 and len(endo_nbs) == 2:
                                pi_e += 2
                            else:
                                ok = False
                                break
                if ok and pi_e == 6:
                    for idx in r:
                        self.atoms[idx].is_aromatic = True
                    changed = True

    def hill_formula(self) -> str:
        counts = Counter()
        total_h = 0
        for a in self.atoms:
            counts[a.elem] += 1
            total_h += a.total_h
        if total_h > 0:
            counts["H"] += total_h

        parts = []
        if "C" in counts:
            c = counts.pop("C")
            parts.append("C" if c == 1 else f"C{c}")
            if "H" in counts:
                h = counts.pop("H")
                parts.append("H" if h == 1 else f"H{h}")
        for el in sorted(counts.keys()):
            n = counts[el]
            parts.append(el if n == 1 else f"{el}{n}")
        return "".join(parts)

    def molar_mass(self) -> float:
        m = 0.0
        for a in self.atoms:
            m += ATOMIC_MASS[a.elem] + a.total_h * ATOMIC_MASS["H"]
        return m


def parse_smiles(smiles: str) -> MolGraph:
    """Parse an OpenSMILES string into a MolGraph."""
    atoms: list[Atom] = []
    bonds: list[tuple[int, int, float, bool]] = []
    stack: list[int] = []
    ring_open: dict[int, tuple[int, float | None]] = {}
    prev_atom: int | None = None
    pending_bond: float | None = None

    i = 0
    n = len(smiles)

    def add_bond(u: int, v: int, btype: float | None) -> None:
        if btype is None:
            # Implicit bond: 1.5 only if both aromatic, wait: for valence we store 1.0
            # unless explicit '=', '#', ':' was given!
            bo = 1.0
            explicit_multi = False
        else:
            bo = btype
            explicit_multi = btype >= 2.0
        bonds.append((u, v, bo, explicit_multi))

    while i < n:
        ch = smiles[i]
        if ch == "(":
            assert prev_atom is not None
            stack.append(prev_atom)
            i += 1
        elif ch == ")":
            prev_atom = stack.pop()
            i += 1
        elif ch in "-=#:":
            pending_bond = {"-": 1.0, "=": 2.0, "#": 3.0, ":": 1.5}[ch]
            i += 1
        elif ch in "/\\":
            i += 1
        elif ch == "%" or ch.isdigit():
            if ch == "%":
                rnum = int(smiles[i + 1 : i + 3])
                i += 3
            else:
                rnum = int(ch)
                i += 1
            assert prev_atom is not None
            if rnum in ring_open:
                open_atom, open_bond = ring_open.pop(rnum)
                b = pending_bond if pending_bond is not None else open_bond
                add_bond(open_atom, prev_atom, b)
            else:
                ring_open[rnum] = (prev_atom, pending_bond)
            pending_bond = None
        elif ch == "[":
            end = smiles.index("]", i)
            inner = smiles[i + 1 : end]
            i = end + 1
            # Parse element (1 or 2 chars), chirality '@', H count, charge
            j = 0
            if inner[j].islower():
                is_arom = True
                elem = inner[j].upper()
                j += 1
            else:
                is_arom = False
                if j + 1 < len(inner) and inner[j + 1].islower() and inner[j : j + 2] in ("Cl", "Br"):
                    elem = inner[j : j + 2]
                    j += 2
                else:
                    elem = inner[j]
                    j += 1
            while j < len(inner) and inner[j] == "@":
                j += 1
            exp_h = 0
            if j < len(inner) and inner[j] == "H":
                j += 1
                if j < len(inner) and inner[j].isdigit():
                    exp_h = int(inner[j])
                    j += 1
                else:
                    exp_h = 1
            chg = 0
            if j < len(inner) and inner[j] in "+-":
                sign = 1 if inner[j] == "+" else -1
                j += 1
                if j < len(inner) and inner[j].isdigit():
                    chg = sign * int(inner[j])
                else:
                    chg = sign
            idx = len(atoms)
            atoms.append(Atom(idx=idx, elem=elem, is_aromatic=is_arom, charge=chg, explicit_h=exp_h, bracketed=True))
            if prev_atom is not None:
                add_bond(prev_atom, idx, pending_bond)
                pending_bond = None
            prev_atom = idx
        else:
            # Organic subset atom
            if ch.islower():
                is_arom = True
                elem = ch.upper()
                i += 1
            elif i + 1 < n and smiles[i : i + 2] in ("Cl", "Br"):
                is_arom = False
                elem = smiles[i : i + 2]
                i += 2
            else:
                is_arom = False
                elem = ch
                i += 1
            idx = len(atoms)
            atoms.append(Atom(idx=idx, elem=elem, is_aromatic=is_arom))
            if prev_atom is not None:
                add_bond(prev_atom, idx, pending_bond)
                pending_bond = None
            prev_atom = idx

    if ring_open:
        raise ValueError(f"Unclosed ring(s) {ring_open} in SMILES: {smiles}")
    return MolGraph(atoms, bonds)


# ─── Feline Metabolic Structural Alerts & Physicochemical Descriptors ────────

FEATURE_NAMES = [
    # Physicochemical / topological descriptors (12)
    "mw",
    "heavy_atom_count",
    "est_logp",
    "est_tpsa",
    "hbd",
    "hba",
    "rotatable_bonds",
    "aromatic_ring_count",
    "aliphatic_ring_count",
    "f_sp3_carbon",
    "halogen_count",
    "zwitterion_or_amino_acid",
    # Feline pathway-specific structural alerts (10)
    "n_phenolic_oh",                 # UGT1A6 planar/hindered phenol substrate
    "has_carboxylic_acid",           # UGT2B31 acyl-glucuronidation / glycine substrate
    "has_aryl_or_2arylprop_acid",    # Salicylate / benzoic / 2-arylpropionic profen NSAID
    "has_benzylic_or_phenoxybenzyl_ester_alcohol",  # Benzyl alcohol / permethrin ester
    "has_primary_arylamine",         # NAT2 deficiency + CYP hydroxylamine RBC oxidant
    "has_thiopurine_scaffold",       # Feline low TPMT myelosuppression
    "has_c8h_fluoroquinolone",       # Feline defective ABCG2 retinal phototoxicity (excludes C8-CN!)
    "has_amphenicol_diol_nitro",     # Chloramphenicol UGT aliphatic alcohol
    "has_vicinal_aliphatic_diol",    # Propylene glycol RBC oxidant
    "has_phenothiazinium_or_azo",    # Methylene blue / phenazopyridine direct RBC oxidant
]


def extract_features(mol: MolGraph) -> dict[str, float]:
    """Compute interpretable physicochemical descriptors and feline metabolic alerts."""
    atoms = mol.atoms
    adj = mol.adj
    mw = mol.molar_mass()
    n_heavy = len(atoms)

    # Identify carbonyl carbons C(=O)
    carbonyl_c = set()
    carboxyl_c = set()
    carboxyl_oh = set()
    ester_c = set()
    for a in atoms:
        if a.elem == "C":
            o_double = [nb for nb, bo in adj[a.idx] if atoms[nb].elem == "O" and bo == 2.0 and len(adj[nb]) == 1]
            o_oh = [nb for nb, bo in adj[a.idx] if atoms[nb].elem == "O" and bo == 1.0 and atoms[nb].total_h == 1]
            o_ether = [nb for nb, bo in adj[a.idx] if atoms[nb].elem == "O" and bo == 1.0 and atoms[nb].total_h == 0 and len(adj[nb]) == 2]
            if o_double:
                carbonyl_c.add(a.idx)
                if o_oh:
                    carboxyl_c.add(a.idx)
                    carboxyl_oh.update(o_oh)
                elif o_ether:
                    ester_c.add(a.idx)

    # Phenolic OH: -OH directly bonded to an aromatic carbon, EXCEPT enolic =C(OH)- in oxicams/flavonols?
    # Note: flavonol 3-OH and 5,7,3',4'-OH ARE glucuronidated by UGT1A; oxicam enol C4-OH is non-benzenoid!
    benzenoid_atoms = {
        idx
        for r in mol.rings
        if len(r) == 6 and all(atoms[k].elem == "C" and atoms[k].is_aromatic for k in r)
        for idx in r
    }
    phenolic_oh_indices = []
    aliphatic_oh_indices = []
    for a in atoms:
        if a.elem == "O" and a.total_h == 1 and len(adj[a.idx]) == 1 and a.idx not in carboxyl_oh:
            nb = adj[a.idx][0][0]
            if nb in benzenoid_atoms:
                phenolic_oh_indices.append(a.idx)
            elif atoms[nb].elem == "C" and not atoms[nb].is_aromatic and nb not in carbonyl_c:
                aliphatic_oh_indices.append(a.idx)

    # Aryl carboxylic acid (benzoic/salicylic) or 2-arylpropionic acid (profen: Ar-CH(CH3)-COOH)
    has_aryl_or_profen_acid = 0.0
    for c_idx in carboxyl_c:
        other_nbs = [nb for nb, _ in adj[c_idx] if atoms[nb].elem == "C"]
        for nb in other_nbs:
            if atoms[nb].is_aromatic:
                # Direct Ar-COOH (benzoic, salicylic, furosemide, telmisartan; exclude quinolone pyridone!)
                if nb in benzenoid_atoms:
                    has_aryl_or_profen_acid = 1.0
            else:
                # Check 2-arylpropionic acid: C_alpha has total_h == 1, one methyl (-CH3), and one aromatic C!
                nb_nbs = [x for x, _ in adj[nb] if x != c_idx]
                has_arom = any(atoms[x].is_aromatic for x in nb_nbs)
                has_methyl = any(
                    atoms[x].elem == "C" and not atoms[x].is_aromatic and atoms[x].total_h == 3
                    for x in nb_nbs
                )
                if atoms[nb].total_h == 1 and has_arom and has_methyl:
                    has_aryl_or_profen_acid = 1.0

    # Benzylic primary alcohol (OCc1ccccc1) or phenoxybenzyl ester (permethrin OCc2cccc(Oc3ccccc3)c2)
    has_benzylic_or_phenoxybenzyl = 0.0
    for a in atoms:
        if a.elem == "C" and not a.is_aromatic and a.total_h == 2:
            nbs = [nb for nb, _ in adj[a.idx]]
            arom_nbs = [nb for nb in nbs if nb in benzenoid_atoms]
            o_nbs = [nb for nb in nbs if atoms[nb].elem == "O"]
            if arom_nbs and o_nbs:
                o_id = o_nbs[0]
                # Either free benzylic alcohol (benzyl alcohol) or esterified phenoxybenzyl (permethrin)
                if atoms[o_id].total_h == 1:
                    has_benzylic_or_phenoxybenzyl = 1.0
                elif any(ec in [x for x, _ in adj[o_id]] for ec in ester_c):
                    # Check if aromatic ring carries a phenoxy (-O-Ar) group
                    ar_ring = next((r for r in mol.rings if arom_nbs[0] in r and len(r) == 6), ())
                    for r_atom in ar_ring:
                        for r_nb, _ in adj[r_atom]:
                            if atoms[r_nb].elem == "O" and any(
                                atoms[z].is_aromatic and z != r_atom for z, _ in adj[r_nb]
                            ):
                                has_benzylic_or_phenoxybenzyl = 1.0

    # Primary aromatic amine (c-NH2 on benzenoid or pyridine ring; excludes nucleobase adenines/triazines)
    has_primary_arylamine = 0.0
    for a in atoms:
        if a.elem == "N" and not a.is_aromatic and a.total_h == 2 and len(adj[a.idx]) == 1:
            nb = adj[a.idx][0][0]
            if atoms[nb].is_aromatic:
                # Count nitrogens in that aromatic ring (benzenoid=0, pyridine=1 vs nucleobase>=2)
                ring_ns = [
                    sum(1 for k in r if atoms[k].elem == "N")
                    for r in mol.rings
                    if nb in r and len(r) in (5, 6)
                ]
                if ring_ns and min(ring_ns) <= 1:
                    has_primary_arylamine = 1.0

    # Thiopurine: fused 5+6 aromatic rings containing >=4 ring nitrogens with an exocyclic S attached
    arom_rings = [r for r in mol.rings if all(atoms[k].is_aromatic for k in r)]
    has_thiopurine = 0.0
    for r6 in arom_rings:
        if len(r6) == 6 and sum(1 for k in r6 if atoms[k].elem == "N") == 2:
            for r5 in arom_rings:
                if len(r5) == 5 and len(set(r6) & set(r5)) == 2 and sum(1 for k in r5 if atoms[k].elem == "N") == 2:
                    purine_atoms = set(r6) | set(r5)
                    if any(
                        atoms[nb].elem == "S" and not atoms[nb].is_aromatic
                        for pa in purine_atoms
                        for nb, _ in adj[pa]
                    ):
                        has_thiopurine = 1.0

    # Fluoroquinolone core: 6-fluoro-4-oxo-1,4-dihydroquinoline-3-carboxylic acid WITHOUT C8-cyano
    has_c8h_fq = 0.0
    for r_pyr in arom_rings:
        if len(r_pyr) == 6 and sum(1 for k in r_pyr if atoms[k].elem == "N") == 1:
            has_oxo = any(
                atoms[nb].elem == "O" and bo == 2.0
                for k in r_pyr
                for nb, bo in adj[k]
            )
            has_cooh = any(
                nb in carboxyl_c
                for k in r_pyr
                for nb, _ in adj[k]
            )
            if has_oxo and has_cooh:
                for r_bz in arom_rings:
                    if len(r_bz) == 6 and len(set(r_pyr) & set(r_bz)) == 2 and all(atoms[k].elem == "C" for k in r_bz):
                        has_f = any(atoms[nb].elem == "F" for k in r_bz for nb, _ in adj[k])
                        # Check C8-cyano protective substituent (pradofloxacin): C#N attached to C on r_bz
                        has_cn = any(
                            atoms[nb].elem == "C"
                            and any(atoms[z].elem == "N" and zbo == 3.0 for z, zbo in adj[nb])
                            for k in r_bz
                            for nb, _ in adj[k]
                            if nb not in r_pyr and nb not in r_bz
                        )
                        if has_f and not has_cn:
                            has_c8h_fq = 1.0

    # Nitro-phenyl + propane-1,3-diol / dichloroacetamide (chloramphenicol)
    has_nitro_ar = any(
        a.elem == "N"
        and a.charge == 1
        and any(atoms[nb].is_aromatic for nb, _ in adj[a.idx])
        for a in atoms
    )
    has_amphenicol = 1.0 if (has_nitro_ar and len(aliphatic_oh_indices) >= 2) else 0.0

    # Vicinal aliphatic diol without cyclic sugar (e.g. propylene glycol; excludes C-glucosides in rings!)
    has_vicinal_diol = 0.0
    for oh1 in aliphatic_oh_indices:
        c1 = adj[oh1][0][0]
        if c1 in mol.in_ring:
            continue
        for c2, _ in adj[c1]:
            if c2 not in mol.in_ring and any(nb in aliphatic_oh_indices and nb != oh1 for nb, _ in adj[c2]):
                if n_heavy <= 8:
                    has_vicinal_diol = 1.0

    # Phenothiazinium ([s+] aromatic) or aromatic azo (-N=N-)
    has_s_plus = any(a.elem == "S" and a.is_aromatic and a.charge > 0 for a in atoms)
    has_azo = any(
        atoms[u].elem == "N" and atoms[v].elem == "N" and bo == 2.0
        for u, v, bo, _ in mol.bonds
    )
    has_redox_dye_or_azo = 1.0 if (has_s_plus or has_azo) else 0.0

    # Topological & physicochemical descriptors (Ertl-like TPSA, additive logP, HBD, HBA, zwitterion)
    hbd = sum(1 for a in atoms if a.elem in ("N", "O") and a.total_h > 0)
    hba = sum(
        1 for a in atoms
        if (a.elem == "O" and a.charge >= 0)
        or (a.elem == "N" and a.charge == 0 and len(adj[a.idx]) + a.total_h <= 3)
    )

    tpsa = 0.0
    for a in atoms:
        if a.elem == "O":
            if a.charge < 0:
                tpsa += 23.06
            elif a.total_h == 1:
                tpsa += 20.23
            elif any(bo == 2.0 for _, bo in adj[a.idx]):
                tpsa += 17.07
            else:
                tpsa += 9.23 if not a.is_aromatic else 13.14
        elif a.elem == "N":
            if a.charge > 0:
                tpsa += 11.68
            elif a.is_aromatic:
                tpsa += 15.79 if a.total_h > 0 else 12.89
            elif any(bo == 3.0 for _, bo in adj[a.idx]):
                tpsa += 23.79
            elif a.total_h == 2:
                tpsa += 26.02
            elif a.total_h == 1:
                tpsa += 12.03
            else:
                tpsa += 3.24
        elif a.elem == "S":
            n_oxo = sum(1 for nb, bo in adj[a.idx] if atoms[nb].elem == "O" and bo == 2.0)
            if n_oxo >= 1:
                tpsa += 17.07 * n_oxo
            elif a.total_h == 1:
                tpsa += 38.80

    # Additive logP estimate with polar H-bond corrections
    est_logp = 0.0
    for a in atoms:
        base_lp = ATOM_LOGP.get((a.elem, a.is_aromatic), ATOM_LOGP.get((a.elem, False), 0.0))
        est_logp += base_lp + 0.12 * a.total_h
    est_logp -= 0.45 * hbd + 0.18 * max(0, hba - 2)

    # Aliphatic basic amine + carboxylic acid zwitterion check (e.g. gabapentin, pregabalin, amoxicillin)
    has_basic_aliph_amine = any(
        a.elem == "N"
        and not a.is_aromatic
        and a.charge == 0
        and a.total_h >= 1
        and all(nb not in carbonyl_c and atoms[nb].elem == "C" and not atoms[nb].is_aromatic for nb, _ in adj[a.idx])
        for a in atoms
    )
    is_zwitterion = 1.0 if (has_basic_aliph_amine and len(carboxyl_c) >= 1) else 0.0
    if is_zwitterion:
        est_logp -= 1.8  # zwitterionic logD penalty at physiological pH 7.4

    # Rotatable bonds: non-ring single bonds between non-terminal non-amide heavy atoms
    amide_cn = {
        (u, v)
        for u, v, bo, _ in mol.bonds
        if bo == 1.0
        and (
            (u in carbonyl_c and atoms[v].elem == "N")
            or (v in carbonyl_c and atoms[u].elem == "N")
        )
    }
    rot_bonds = 0
    for u, v, bo, _ in mol.bonds:
        if bo == 1.0 and (u, v) not in amide_cn and (v, u) not in amide_cn:
            in_same_ring = any(u in r and v in r for r in mol.rings)
            if not in_same_ring and len(adj[u]) > 1 and len(adj[v]) > 1:
                rot_bonds += 1

    n_arom_rings = len(arom_rings)
    n_aliph_rings = max(0, len(mol.rings) - n_arom_rings)
    c_atoms = [a for a in atoms if a.elem == "C"]
    sp3_c = [
        a for a in c_atoms
        if not a.is_aromatic and all(bo == 1.0 for _, bo in adj[a.idx])
    ]
    f_sp3 = len(sp3_c) / len(c_atoms) if c_atoms else 0.0
    halogens = sum(1 for a in atoms if a.elem in ("F", "Cl", "Br", "I"))

    return {
        "mw": round(mw, 3),
        "heavy_atom_count": float(n_heavy),
        "est_logp": round(est_logp, 3),
        "est_tpsa": round(tpsa, 3),
        "hbd": float(hbd),
        "hba": float(hba),
        "rotatable_bonds": float(rot_bonds),
        "aromatic_ring_count": float(n_arom_rings),
        "aliphatic_ring_count": float(n_aliph_rings),
        "f_sp3_carbon": round(f_sp3, 4),
        "halogen_count": float(halogens),
        "zwitterion_or_amino_acid": is_zwitterion,
        "n_phenolic_oh": float(len(phenolic_oh_indices)),
        "has_carboxylic_acid": 1.0 if carboxyl_c else 0.0,
        "has_aryl_or_2arylprop_acid": has_aryl_or_profen_acid,
        "has_benzylic_or_phenoxybenzyl_ester_alcohol": has_benzylic_or_phenoxybenzyl,
        "has_primary_arylamine": has_primary_arylamine,
        "has_thiopurine_scaffold": has_thiopurine,
        "has_c8h_fluoroquinolone": has_c8h_fq,
        "has_amphenicol_diol_nitro": has_amphenicol,
        "has_vicinal_aliphatic_diol": has_vicinal_diol,
        "has_phenothiazinium_or_azo": has_redox_dye_or_azo,
    }


def mechanistic_glucuronidation_score(feat: dict[str, float]) -> float:
    """
    Pre-specified, zero-fitted-parameter mechanistic score [0, 1] for feline
    glucuronidation / glycine-conjugation bottleneck risk.
    Accounts for hydrophilic zwitterionic renal escape (e.g. amoxicillin).
    """
    if feat["zwitterion_or_amino_acid"] > 0.5 and feat["est_tpsa"] >= 110.0:
        return 0.10  # hydrophilic zwitterions clear renally unchanged
    score = 0.05
    if feat["n_phenolic_oh"] >= 1:
        score = max(score, 0.85 if feat["est_logp"] >= 0.0 else 0.55)
    if feat["has_aryl_or_2arylprop_acid"] > 0.5 and feat["mw"] < 420.0 and feat["est_tpsa"] < 115.0:
        # Excludes large biliary-cleared sartans (MW > 500) and sulfonamide loop diuretics (TPSA > 120)
        score = max(score, 0.80)
    if feat["has_benzylic_or_phenoxybenzyl_ester_alcohol"] > 0.5:
        score = max(score, 0.80)
    if feat["has_amphenicol_diol_nitro"] > 0.5:
        score = max(score, 0.75)
    return score


def mechanistic_all_pathway_score(feat: dict[str, float]) -> tuple[float, list[str]]:
    """
    Pre-specified mechanistic multi-pathway score [0, 1] + triggered pathway flags.
    """
    flags = []
    g_score = mechanistic_glucuronidation_score(feat)
    if g_score >= 0.5:
        if feat["n_phenolic_oh"] >= 1:
            flags.append("UGT1A6_planar_or_polyphenol")
        if feat["has_aryl_or_2arylprop_acid"] > 0.5:
            flags.append("UGT2B31_acyl_or_glycine_carboxylate")
        if feat["has_benzylic_or_phenoxybenzyl_ester_alcohol"] > 0.5:
            flags.append("benzylic_or_pyrethroid_conjugation")
        if feat["has_amphenicol_diol_nitro"] > 0.5:
            flags.append("UGT_aliphatic_amphenicol")

    score = g_score
    if feat["has_primary_arylamine"] > 0.5:
        score = max(score, 0.88)
        flags.append("NAT2_arylamine_RBC_oxidant")
    if feat["has_thiopurine_scaffold"] > 0.5:
        score = max(score, 0.92)
        flags.append("TPMT_thiopurine_myelosuppression")
    if feat["has_c8h_fluoroquinolone"] > 0.5:
        score = max(score, 0.82)
        flags.append("ABCG2_fluoroquinolone_retinal")
    if feat["has_vicinal_aliphatic_diol"] > 0.5:
        score = max(score, 0.70)
        flags.append("RBC_oxidant_small_diol")
    if feat["has_phenothiazinium_or_azo"] > 0.5:
        score = max(score, 0.85)
        flags.append("RBC_direct_redox_oxidant")

    return score, flags


def compute_binary_metrics(y_true: np.ndarray, y_prob: np.ndarray, threshold: float = 0.5) -> dict:
    y_pred = (y_prob >= threshold).astype(int)
    tn, fp, fn, tp = confusion_matrix(y_true, y_pred, labels=[0, 1]).ravel()
    spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    sens = recall_score(y_true, y_pred, zero_division=0)
    return {
        "accuracy": round(float(accuracy_score(y_true, y_pred)), 4),
        "balanced_accuracy": round(float(balanced_accuracy_score(y_true, y_pred)), 4),
        "sensitivity_recall": round(float(sens), 4),
        "specificity": round(float(spec), 4),
        "precision": round(float(precision_score(y_true, y_pred, zero_division=0)), 4),
        "mcc": round(float(matthews_corrcoef(y_true, y_pred)), 4),
        "roc_auc": round(float(roc_auc_score(y_true, y_prob)), 4),
        "pr_auc": round(float(average_precision_score(y_true, y_prob)), 4),
        "tp": int(tp),
        "tn": int(tn),
        "fp": int(fp),
        "fn": int(fn),
    }


def evaluate_grouped_cv(
    X: np.ndarray,
    y: np.ndarray,
    groups: list[str],
    n_splits: int = 5,
) -> dict[str, np.ndarray]:
    """Out-of-fold probability predictions using StratifiedGroupKFold."""
    cv = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=20261023)
    oof_physchem_rf = np.zeros(len(y), dtype=np.float64)
    oof_logreg = np.zeros(len(y), dtype=np.float64)
    oof_rf = np.zeros(len(y), dtype=np.float64)
    X_physchem = X[:, :12]  # first 12 features: generic physicochemical/topological only

    for train_idx, test_idx in cv.split(X, y, groups):
        # Verify zero group leakage across every split
        assert set(np.array(groups)[train_idx]).isdisjoint(set(np.array(groups)[test_idx]))

        prf = RandomForestClassifier(
            n_estimators=300,
            max_depth=5,
            min_samples_leaf=2,
            class_weight="balanced",
            random_state=42,
        )
        prf.fit(X_physchem[train_idx], y[train_idx])
        oof_physchem_rf[test_idx] = prf.predict_proba(X_physchem[test_idx])[:, 1]

        lr = Pipeline([
            ("scaler", StandardScaler()),
            ("clf", LogisticRegression(C=0.5, class_weight="balanced", max_iter=1000, random_state=42)),
        ])
        lr.fit(X[train_idx], y[train_idx])
        oof_logreg[test_idx] = lr.predict_proba(X[test_idx])[:, 1]

        rf = RandomForestClassifier(
            n_estimators=300,
            max_depth=5,
            min_samples_leaf=2,
            class_weight="balanced",
            random_state=42,
        )
        rf.fit(X[train_idx], y[train_idx])
        oof_rf[test_idx] = rf.predict_proba(X[test_idx])[:, 1]

    oof_ml_ens = 0.5 * oof_logreg + 0.5 * oof_rf
    return {
        "physchem_only_rf": oof_physchem_rf,
        "logreg_l2": oof_logreg,
        "random_forest": oof_rf,
        "ml_ensemble": oof_ml_ens,
    }


def run(out_path: Path = OUT_PATH) -> int:
    with open(DATA_PATH, encoding="utf-8") as fh:
        dataset = json.load(fh)

    gt_records = dataset["ground_truth_compounds"]
    rep_records = dataset["repurposing_candidates"]

    feat_dicts = []
    X_rows = []
    for rec in gt_records:
        mol = parse_smiles(rec["smiles"])
        if mol.hill_formula() != rec["formula"]:
            raise RuntimeError(
                f"Formula mismatch for {rec['id']}: got {mol.hill_formula()}, expected {rec['formula']}"
            )
        fd = extract_features(mol)
        feat_dicts.append(fd)
        X_rows.append([fd[k] for k in FEATURE_NAMES])

    X = np.array(X_rows, dtype=np.float64)
    y_gluc = np.array([r["glucuronidation_dependent"] for r in gt_records], dtype=int)
    y_all = np.array([r["feline_liability"] for r in gt_records], dtype=int)
    groups = [r["chemotype_group"] for r in gt_records]

    # Task A: Glucuronidation-dependence risk (primary scope deliverable:
    # 17 glucuronidation-dependent toxic drugs vs 30 feline-safe comparators)
    safe_or_gluc_mask = np.array(
        [(r["glucuronidation_dependent"] == 1) or (r["feline_liability"] == 0) for r in gt_records]
    )
    X_gluc = X[safe_or_gluc_mask]
    y_gluc_sub = y_gluc[safe_or_gluc_mask]
    groups_gluc = [g for g, m in zip(groups, safe_or_gluc_mask) if m]
    sub_records = [r for r, m in zip(gt_records, safe_or_gluc_mask) if m]
    sub_feats = [f for f, m in zip(feat_dicts, safe_or_gluc_mask) if m]

    mech_gluc_probs = np.array([mechanistic_glucuronidation_score(f) for f in sub_feats])
    oof_gluc = evaluate_grouped_cv(X_gluc, y_gluc_sub, groups_gluc, n_splits=5)

    gluc_eval = {
        "n_compounds": int(len(y_gluc_sub)),
        "n_positive_glucuronidation_toxic": int(np.sum(y_gluc_sub == 1)),
        "n_negative_feline_safe": int(np.sum(y_gluc_sub == 0)),
        "n_distinct_chemotype_groups": len(set(groups_gluc)),
        "models": {
            "grouped_cv_pure_physchem_rf": compute_binary_metrics(y_gluc_sub, oof_gluc["physchem_only_rf"]),
            "grouped_cv_logreg_l2": compute_binary_metrics(y_gluc_sub, oof_gluc["logreg_l2"]),
            "grouped_cv_random_forest": compute_binary_metrics(y_gluc_sub, oof_gluc["random_forest"]),
            "grouped_cv_ml_ensemble": compute_binary_metrics(y_gluc_sub, oof_gluc["ml_ensemble"]),
            "domain_alert_heuristic_insample": compute_binary_metrics(y_gluc_sub, mech_gluc_probs),
        },
        "false_negatives_oof_ml_ensemble": [
            {
                "id": r["id"],
                "name": r["name"],
                "primary_pathway": r["primary_pathway"],
                "oof_pred_prob": round(float(yp), 4),
                "explanation": r["source_note"],
            }
            for r, yt, yp in zip(sub_records, y_gluc_sub, oof_gluc["ml_ensemble"])
            if yt == 1 and yp < 0.5
        ],
        "false_positives_oof_ml_ensemble": [
            {
                "id": r["id"],
                "name": r["name"],
                "primary_pathway": r["primary_pathway"],
                "oof_pred_prob": round(float(yp), 4),
                "explanation": r["source_note"],
            }
            for r, yt, yp in zip(sub_records, y_gluc_sub, oof_gluc["ml_ensemble"])
            if yt == 0 and yp >= 0.5
        ],
        "insample_heuristic_misclassified": [
            {
                "id": r["id"],
                "name": r["name"],
                "true_label": int(yt),
                "heuristic_score": round(float(yp), 4),
                "explanation": r["source_note"],
            }
            for r, yt, yp in zip(sub_records, y_gluc_sub, mech_gluc_probs)
            if (yp >= 0.5) != bool(yt)
        ],
    }

    # Task B: All-pathway feline metabolic/disposition liability (31 positives vs 30 safe)
    mech_all_probs = np.array([mechanistic_all_pathway_score(f)[0] for f in feat_dicts])
    oof_all = evaluate_grouped_cv(X, y_all, groups, n_splits=5)

    all_eval = {
        "n_compounds": len(y_all),
        "n_positive_feline_liability": int(np.sum(y_all == 1)),
        "n_negative_feline_safe": int(np.sum(y_all == 0)),
        "n_distinct_chemotype_groups": len(set(groups)),
        "models": {
            "grouped_cv_pure_physchem_rf": compute_binary_metrics(y_all, oof_all["physchem_only_rf"]),
            "grouped_cv_logreg_l2": compute_binary_metrics(y_all, oof_all["logreg_l2"]),
            "grouped_cv_random_forest": compute_binary_metrics(y_all, oof_all["random_forest"]),
            "grouped_cv_ml_ensemble": compute_binary_metrics(y_all, oof_all["ml_ensemble"]),
            "domain_alert_heuristic_insample": compute_binary_metrics(y_all, mech_all_probs),
        },
        "false_negatives_oof_ml_ensemble": [
            {
                "id": r["id"],
                "name": r["name"],
                "primary_pathway": r["primary_pathway"],
                "oof_pred_prob": round(float(yp), 4),
                "why_missed": r["source_note"],
            }
            for r, yt, yp in zip(gt_records, y_all, oof_all["ml_ensemble"])
            if yt == 1 and yp < 0.5
        ],
        "false_positives_oof_ml_ensemble": [
            {
                "id": r["id"],
                "name": r["name"],
                "primary_pathway": r["primary_pathway"],
                "oof_pred_prob": round(float(yp), 4),
                "why_flagged": r["source_note"],
            }
            for r, yt, yp in zip(gt_records, y_all, oof_all["ml_ensemble"])
            if yt == 0 and yp >= 0.5
        ],
    }

    # Fit full-data calibrated ML models for prospective repurposing predictions
    full_lr_gluc = Pipeline([
        ("scaler", StandardScaler()),
        ("clf", LogisticRegression(C=0.5, class_weight="balanced", max_iter=1000, random_state=42)),
    ]).fit(X_gluc, y_gluc_sub)
    full_rf_gluc = RandomForestClassifier(
        n_estimators=300, max_depth=5, min_samples_leaf=2, class_weight="balanced", random_state=42
    ).fit(X_gluc, y_gluc_sub)

    full_lr_all = Pipeline([
        ("scaler", StandardScaler()),
        ("clf", LogisticRegression(C=0.5, class_weight="balanced", max_iter=1000, random_state=42)),
    ]).fit(X, y_all)
    full_rf_all = RandomForestClassifier(
        n_estimators=300, max_depth=5, min_samples_leaf=2, class_weight="balanced", random_state=42
    ).fit(X, y_all)

    # Top feature coefficients (full_lr_all)
    coefs = full_lr_all.named_steps["clf"].coef_[0]
    top_features = sorted(
        [{"feature": fn, "logreg_weight": round(float(w), 4)} for fn, w in zip(FEATURE_NAMES, coefs)],
        key=lambda d: -abs(d["logreg_weight"]),
    )

    # Score prospective feline CKD & longevity repurposing panel
    repurposing_preds = []
    for rec in rep_records:
        mol = parse_smiles(rec["smiles"])
        if mol.hill_formula() != rec["formula"]:
            raise RuntimeError(
                f"Formula mismatch for {rec['id']}: got {mol.hill_formula()}, expected {rec['formula']}"
            )
        fd = extract_features(mol)
        x_vec = np.array([[fd[k] for k in FEATURE_NAMES]], dtype=np.float64)
        m_gluc = mechanistic_glucuronidation_score(fd)
        m_all, flags = mechanistic_all_pathway_score(fd)
        ml_g = 0.5 * float(full_lr_gluc.predict_proba(x_vec)[0, 1]) + 0.5 * float(full_rf_gluc.predict_proba(x_vec)[0, 1])
        ml_a = 0.5 * float(full_lr_all.predict_proba(x_vec)[0, 1]) + 0.5 * float(full_rf_all.predict_proba(x_vec)[0, 1])

        tier = (
            "HIGH_FELINE_METABOLIC_RISK"
            if (ml_g >= 0.60 or ml_a >= 0.60)
            else ("MODERATE_CAUTION" if (ml_g >= 0.35 or ml_a >= 0.35 or len(flags) > 0) else "LOW_METABOLIC_DEFICIENCY_RISK")
        )
        repurposing_preds.append({
            "id": rec["id"],
            "name": rec["name"],
            "thread": rec["thread"],
            "formula": rec["formula"],
            "mw": fd["mw"],
            "est_logp": fd["est_logp"],
            "est_tpsa": fd["est_tpsa"],
            "n_phenolic_oh": int(fd["n_phenolic_oh"]),
            "ml_glucuronidation_prob": round(ml_g, 4),
            "ml_all_pathway_prob": round(ml_a, 4),
            "heuristic_gluc_score": round(m_gluc, 4),
            "heuristic_all_score": round(m_all, 4),
            "risk_tier": tier,
            "triggered_pathway_flags": flags,
            "known_feline_context": rec["known_feline_context"],
        })

    repurposing_preds.sort(key=lambda r: -(max(r["ml_glucuronidation_prob"], r["ml_all_pathway_prob"])))

    result = {
        "metadata": {
            "description": "Project 1 v0 feline glucuronidation-risk and multi-pathway drug toxicity classifier results",
            "created": "2026-11-26",
            "script": "scripts/feline_metabolic_classifier.py",
            "validation_scheme": (
                "5-fold StratifiedGroupKFold grouped by chemical scaffold/congener family "
                "(monocyclic phenols merged; arylamines/sulfonamides merged; fluoroquinolones "
                "merged; profens merged; salicylates/benzoates merged; thiopurines merged). "
                "All grouped_cv_* metrics are strictly out-of-fold; domain_alert_heuristic_insample "
                "is reported separately as an in-sample mechanistic reference."
            ),
            "honest_caveats": [
                "Prioritization tool, NOT a clinical safety clearance. Low feline metabolic-deficiency risk means a compound avoids known feline UGT1A6/UGT2B31/NAT2/TPMT/ABCG2 structural bottlenecks, NOT that it is safe in sick/CKD cats.",
                "Out-of-fold ML sensitivity drops on singleton/unique-pathway toxicants (e.g. chloramphenicol, azathioprine/mercaptopurine when held out together, enrofloxacin when fluoroquinolones are held out, and idiosyncratic oral diazepam / 5-FU / alpha-lipoic acid) because no training fold contains a second example of that pathway.",
                "Structure-only classifiers are blind to clinical dose: terbutaline carries a resorcinol di-phenol (true UGT1A6 structural liability) yet is safe at microgram bronchodilator doses below sulfation saturation.",
                "Experimental feline liver microsome / hepatocyte intrinsic clearance assays (e.g. WSU Program of Individualized Medicine) are required to validate repurposing predictions."
            ],
        },
        "task_A_glucuronidation_risk_classifier": gluc_eval,
        "task_B_all_pathway_feline_liability_classifier": all_eval,
        "top_logreg_standardized_weights": top_features[:12],
        "repurposing_panel_predictions": repurposing_preds,
    }

    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2)

    print("=== Project 1: Feline Glucuronidation & Metabolic-Risk Classifier (v0) ===")
    print(f"\n[Task A] Glucuronidation-Dependent Risk ({gluc_eval['n_positive_glucuronidation_toxic']} pos vs {gluc_eval['n_negative_feline_safe']} safe, {gluc_eval['n_distinct_chemotype_groups']} chemotype groups):")
    for mname, m in gluc_eval["models"].items():
        print(f"  {mname:36s}: BalAcc={m['balanced_accuracy']:.4f} Sens={m['sensitivity_recall']:.4f} Spec={m['specificity']:.4f} ROC-AUC={m['roc_auc']:.4f} MCC={m['mcc']:.4f}")

    print(f"\n[Task B] All-Pathway Feline Liability ({all_eval['n_positive_feline_liability']} pos vs {all_eval['n_negative_feline_safe']} safe, {all_eval['n_distinct_chemotype_groups']} chemotype groups):")
    for mname, m in all_eval["models"].items():
        print(f"  {mname:36s}: BalAcc={m['balanced_accuracy']:.4f} Sens={m['sensitivity_recall']:.4f} Spec={m['specificity']:.4f} ROC-AUC={m['roc_auc']:.4f} MCC={m['mcc']:.4f}")

    print("\n[Prospective Repurposing Panel]")
    for r in repurposing_preds:
        print(f"  {r['name']:28s} | {r['risk_tier']:30s} | ml_gluc={r['ml_glucuronidation_prob']:.4f} ml_all={r['ml_all_pathway_prob']:.4f} | flags={r['triggered_pathway_flags']}")

    print(f"\nWrote {out_path}")
    return 0


def selftest() -> int:
    print("=== SELFTEST (feline_metabolic_classifier.py) ===")
    errors = []

    def check(label: str, cond: bool, detail: str = ""):
        if not cond:
            errors.append(f"{label}: {detail}")
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))
        else:
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))

    with open(DATA_PATH, encoding="utf-8") as fh:
        dataset = json.load(fh)

    all_entries = dataset["ground_truth_compounds"] + dataset["repurposing_candidates"]

    # 1. Exact Hill formula verification across EVERY compound in the JSON
    mismatches = []
    for rec in all_entries:
        try:
            mol = parse_smiles(rec["smiles"])
            got = mol.hill_formula()
            if got != rec["formula"]:
                mismatches.append(f"{rec['id']}: got {got} != expected {rec['formula']}")
        except Exception as exc:
            mismatches.append(f"{rec['id']}: EXCEPTION {exc}")
    check(
        f"1. All {len(all_entries)} SMILES parse cleanly and match exact IUPAC Hill formulas",
        len(mismatches) == 0,
        "; ".join(mismatches[:5]),
    )

    # 2. Exact molar mass sanity check on acetaminophen (151.163 g/mol) and velagliflozin (395.45 g/mol)
    apap_mw = parse_smiles("CC(=O)Nc1ccc(O)cc1").molar_mass()
    vela_mw = parse_smiles("C1CC1c2ccc(Cc3c(C#N)ccc(C4OC(CO)C(O)C(O)C4O)c3)cc2").molar_mass()
    check("2. Exact molar masses match reference values (<0.05 Da)",
          abs(apap_mw - 151.16) < 0.05 and abs(vela_mw - 395.45) < 0.05,
          f"APAP={apap_mw:.2f}, Velagliflozin={vela_mw:.2f}")

    # 3. Substructure alert precision checks on canonical mechanisms
    f_apap = extract_features(parse_smiles("CC(=O)Nc1ccc(O)cc1"))
    f_carp = extract_features(parse_smiles("CC(C(=O)O)c1ccc2c(c1)[nH]c3ccc(Cl)cc23"))
    f_aza = extract_features(parse_smiles("Cn1cnc([N+](=O)[O-])c1Sc2ncnc3[nH]cnc23"))
    f_benz = extract_features(parse_smiles("CCOC(=O)c1ccc(N)cc1"))
    f_enro = extract_features(parse_smiles("CCN1CCN(c2cc3c(cc2F)c(=O)c(C(=O)O)cn3C4CC4)CC1"))
    f_prad = extract_features(parse_smiles("N#Cc1c2c(cc(F)c1N3CC4CCCNC4C3)c(=O)c(C(=O)O)cn2C5CC5"))
    f_vela = extract_features(parse_smiles("C1CC1c2ccc(Cc3c(C#N)ccc(C4OC(CO)C(O)C(O)C4O)c3)cc2"))

    check("3a. Acetaminophen triggers phenolic OH alert (n=1)", f_apap["n_phenolic_oh"] == 1.0)
    check("3b. Carprofen triggers 2-arylpropionic acid alert", f_carp["has_aryl_or_2arylprop_acid"] == 1.0)
    check("3c. Azathioprine triggers thiopurine TPMT alert", f_aza["has_thiopurine_scaffold"] == 1.0)
    check("3d. Benzocaine triggers primary arylamine NAT2 alert", f_benz["has_primary_arylamine"] == 1.0)
    check("3e. Enrofloxacin triggers C8-H fluoroquinolone ABCG2 alert while C8-CN pradofloxacin does NOT",
          f_enro["has_c8h_fluoroquinolone"] == 1.0 and f_prad["has_c8h_fluoroquinolone"] == 0.0)
    check("3f. Velagliflozin (C-glucoside) has 0 phenolic OH and does NOT trigger vicinal diol alert",
          f_vela["n_phenolic_oh"] == 0.0 and f_vela["has_vicinal_aliphatic_diol"] == 0.0)

    # 4. Amoxicillin zwitterion escape works (high TPSA zwitterion is NOT mis-scored as high-risk phenol)
    f_amox = extract_features(parse_smiles("CC1(C)SC2C(NC(=O)C(N)c3ccc(O)cc3)C(=O)N2C1C(=O)O"))
    check("4. Amoxicillin detected as high-TPSA zwitterion escaping hepatic UGT1A6 trap",
          f_amox["zwitterion_or_amino_acid"] == 1.0 and mechanistic_glucuronidation_score(f_amox) < 0.5)

    # 5. Grouped CV split non-leakage & ROC-AUC > 0.80 on glucuronidation benchmark
    gt = dataset["ground_truth_compounds"]
    mask = [(r["glucuronidation_dependent"] == 1) or (r["feline_liability"] == 0) for r in gt]
    sub = [r for r, m in zip(gt, mask) if m]
    X_sub = np.array([[extract_features(parse_smiles(r["smiles"]))[k] for k in FEATURE_NAMES] for r in sub])
    y_sub = np.array([r["glucuronidation_dependent"] for r in sub], dtype=int)
    g_sub = [r["chemotype_group"] for r in sub]
    oof = evaluate_grouped_cv(X_sub, y_sub, g_sub, n_splits=5)
    auc_lr = roc_auc_score(y_sub, oof["logreg_l2"])
    check("5. StratifiedGroupKFold L2-LogReg achieves ROC-AUC >= 0.80 without congener leakage",
          auc_lr >= 0.80, f"ROC-AUC={auc_lr:.4f}")

    # 6. Kekule vs OpenSMILES lowercase aromatic invariance (both resonance forms, 4-quinolone, 5-ring purine, pteridine) & MolGraph round-trip
    m_open = parse_smiles("Oc1ccc2ccccc2c1")
    m_kek = parse_smiles("OC1=CC=C2C=CC=CC2=C1")
    m_kek_alt = parse_smiles("OC1=CC2=CC=CC=C2C=C1")
    m_kek_rebuilt = MolGraph(
        [
            Atom(a.idx, a.elem, bool(a.input_aromatic), a.charge, a.explicit_h, a.bracketed)
            for a in m_kek.atoms
        ],
        list(m_kek.bonds),
    )
    m_enro_open = parse_smiles("CCN1CCN(c2cc3c(cc2F)c(=O)c(C(=O)O)cn3C4CC4)CC1")
    m_enro_kek = parse_smiles("CCN1CCN(C2=CC3=C(C=C2F)C(=O)C(=CN3C4CC4)C(=O)O)CC1")
    m_aza_open = parse_smiles("Cn1cnc([N+](=O)[O-])c1Sc2ncnc3[nH]cnc23")
    m_aza_kek = parse_smiles("CN1C=NC(=C1SC2=NC=NC3=C2NC=N3)[N+](=O)[O-]")
    m_mtx_kek = parse_smiles("CN(CC1=CN=C2C(=N1)C(=NC(=N2)N)N)C3=CC=C(C=C3)C(=O)N[C@@H](CCC(=O)O)C(=O)O")
    check(
        "6. Kekule (both 2-naphthol resonance forms, 4-quinolone, purine, pteridine) & OpenSMILES preserve exact Hill formulas & features",
        m_open.hill_formula() == "C10H8O"
        and m_kek.hill_formula() == "C10H8O"
        and m_kek_alt.hill_formula() == "C10H8O"
        and m_kek_rebuilt.hill_formula() == "C10H8O"
        and extract_features(m_open) == extract_features(m_kek)
        and extract_features(m_open) == extract_features(m_kek_alt)
        and extract_features(m_open) == extract_features(m_kek_rebuilt)
        and extract_features(m_enro_open) == extract_features(m_enro_kek)
        and extract_features(m_aza_open) == extract_features(m_aza_kek)
        and extract_features(m_mtx_kek)["zwitterion_or_amino_acid"] == 0.0
        and extract_features(m_mtx_kek)["aromatic_ring_count"] == 3.0,
        f"open={m_open.hill_formula()}, kek_alt_phen={extract_features(m_kek_alt)['n_phenolic_oh']}, mtx_zwit={extract_features(m_mtx_kek)['zwitterion_or_amino_acid']}",
    )

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    print("\nSELFTEST PASSED (11/11)")
    return 0


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        sys.exit(selftest())
    if "--out" in sys.argv:
        sys.exit(run(Path(sys.argv[sys.argv.index("--out") + 1])))
    sys.exit(run())
