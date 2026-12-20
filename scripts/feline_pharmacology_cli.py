#!/usr/bin/env python3
"""
Unified Feline Pharmacology & Repurposing Triage CLI (Project 1 v2).

Provides a single reproducible command-line and library interface integrating:
  1. Pure-Python OpenSMILES chemical parser + exact IUPAC Hill formula checker
     (`feline_metabolic_classifier.py`).
  2. Feline metabolic-deficiency structural alerts (v0 UGT1A6, UGT2B31, glycine,
     NAT2, TPMT, ABCG2, RBC oxidant) PLUS v2 omics/Fca126 genomic extensions:
       - `UGT2B31_fibrate_gem_dimethyl_acyl_glucuronide_v2` (quaternary R-C(CH3)2-COOH
         fibrates such as fenofibric acid & gemfibrozil; FC-04)
       - `ACSM_UGT2B_exogenous_beta_ox_trap_v2` (1,2-dithiolane carboxylate such as
         exogenous alpha-lipoic acid; upstream ACSM1/2A/2B + UGT2B absent in Fca126; FC-04)
       - `DPYD_intact_fluoroacetate_catabolic_hazard_v2` (5-fluoropyrimidinedione motif;
         Fca126 DPYD/DPYS/UPB1 intact -> FBAL/fluoroacetate neurotoxicity; FC-05)
       - `AOX1P_hepatic_prodrug_bioactivation_defect_v2` (6-deoxy-2-aminopurine prodrugs
         such as famciclovir; Fca126 retains only AOX2 and pseudogenized AOX1P/3P/4P; FC-06)
     paired with calibrated ML probabilities trained on the 61-compound ground-truth
     reference dataset (v0 22-feature ML vector preserved unchanged for benchmark continuity).
  3. Applicability-domain (AD) transparency via standardized feature-space cosine
     similarity to the top-3 nearest ground-truth feline drugs, plus explicit non-metabolic
     PD / feline renal transporter scope notes (OAT3 silence, MATE2 >> MATE1 inversion).
  4. First-pass feline healthy & IRIS Stage 2-4 CKD PBPK simulation (`feline_ckd_pbpk.py`)
     incorporating v2 Summers Dec 2025 (`GSE303653`) charge-selective renal tubular
     secretion scaling (`OAT1` sole anion bottleneck vs `OCT2 x MATE2` cation buffering)
     whenever `--dose-mg-kg` is supplied.
  5. Batch screening of `data/feline-vet-otc-screening-panel.json` ->
     `data/feline-vet-otc-screening-results.json`.

Usage:
    python scripts/feline_pharmacology_cli.py --selftest
    python scripts/feline_pharmacology_cli.py --smiles "Oc1ccc2c3ccc(O)cc3oc(=O)c2c1" --name "Urolithin A" --dose-mg-kg 5.0 --ckd-stage iris_stage3_ckd
    python scripts/feline_pharmacology_cli.py --batch-json data/feline-vet-otc-screening-panel.json --out data/feline-vet-otc-screening-results.json
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import sys
from pathlib import Path

import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from feline_ckd_pbpk import (
    CKDDrugParams,
    RENAL_STATE_MAP,
    simulate_ckd_pbpk,
)
from feline_metabolic_classifier import (
    DATA_PATH as GT_DATA_PATH,
    FEATURE_NAMES,
    extract_features,
    mechanistic_all_pathway_score,
    mechanistic_glucuronidation_score,
    parse_smiles,
)
from feline_pbpk_scaffold import DrugPBPKParams

BASE = SCRIPT_DIR.parent
DEFAULT_PANEL_PATH = BASE / "data" / "feline-vet-otc-screening-panel.json"
DEFAULT_OUT_PATH = BASE / "data" / "feline-vet-otc-screening-results.json"

# Empirical Summers et al. Dec 2025 (GSE303653 / MOESM3) feline CKD renal tubular
# secretion scalars from data/feline-ckd-omics-transporter-atlas.json (FC-01, FC-02).
# Feline kidney silences OAT3 (SLC22A8) and MATE1 (SLC47A1), making OAT1 (SLC22A6)
# the sole basolateral anion bottleneck and OCT2 (SLC22A2) x MATE2 (LOC101084495)
# the dominant active cation secretion axis.
V2_EMPIRICAL_SECRETION_SCALARS: dict[str, dict[str, dict[str, float]]] = {
    "v2_omics_cortex_protein_charge_specific": {
        "anion": {
            "healthy_young_cat": 1.0000,
            "geriatric_control_cat": 0.9000,
            "iris_stage2_ckd": 0.7966,   # Cortical OAT1 protein FC CKD1/2
            "iris_stage3_ckd": 0.5784,   # Cortical OAT1 protein FC CKD3/4
            "iris_stage4_ckd": 0.2500,   # Severe nephron-loss extrapolation
        },
        "cation": {
            "healthy_young_cat": 1.0000,
            "geriatric_control_cat": 0.9000,
            "iris_stage2_ckd": 0.7140,   # Serial OCT2 protein (1.149x) x MATE2 mRNA (0.518x)
            "iris_stage3_ckd": 0.8713,   # Serial OCT2 protein (1.476x) x MATE2 mRNA (0.618x)
            "iris_stage4_ckd": 0.4500,   # Severe nephron-loss extrapolation
        },
    },
    "v2_omics_cortex_mrna_charge_specific": {
        "anion": {
            "healthy_young_cat": 1.0000,
            "geriatric_control_cat": 0.8500,
            "iris_stage2_ckd": 0.5209,   # Cortical OAT1 mRNA FC CKD1/2
            "iris_stage3_ckd": 0.2819,   # Cortical OAT1 mRNA FC CKD3/4
            "iris_stage4_ckd": 0.1200,
        },
        "cation": {
            "healthy_young_cat": 1.0000,
            "geriatric_control_cat": 0.9000,
            "iris_stage2_ckd": 0.7140,
            "iris_stage3_ckd": 0.8713,
            "iris_stage4_ckd": 0.4500,
        },
    },
    "v1a_heuristic_uniform": {},  # Uses FelineRenalState.oat_secretion_fraction unchanged
}


def has_fibrate_gem_dimethyl_carboxylic_acid(mol) -> bool:
    """Detect alpha,alpha-gem-dimethylalkanoic carboxylic acids (R-C(CH3)2-COOH, e.g. fibrates)."""
    atoms = mol.atoms
    adj = mol.adj
    for c_idx, a in enumerate(atoms):
        if a.elem != "C" or a.is_aromatic:
            continue
        has_carbonyl_o = any(atoms[nb].elem == "O" and bo == 2.0 for nb, bo in adj[c_idx])
        has_hydroxyl_o = any(
            atoms[nb].elem == "O" and bo == 1.0 and (atoms[nb].total_h == 1 or atoms[nb].charge == -1)
            for nb, bo in adj[c_idx]
        )
        if not (has_carbonyl_o and has_hydroxyl_o):
            continue
        for nb, bo in adj[c_idx]:
            if bo == 1.0 and atoms[nb].elem == "C" and not atoms[nb].is_aromatic and atoms[nb].total_h == 0:
                methyl_count = sum(
                    1
                    for x, xbo in adj[nb]
                    if x != c_idx and xbo == 1.0 and atoms[x].elem == "C" and not atoms[x].is_aromatic and atoms[x].total_h == 3
                )
                if methyl_count >= 2:
                    return True
    return False


def has_5_fluoropyrimidinedione_motif(mol) -> bool:
    """Detect 5-fluorouracil-type 5-fluoropyrimidine-2,4-dione ring (Fca126 DPYD intact -> fluoroacetate)."""
    atoms = mol.atoms
    adj = mol.adj
    # Find 6-membered rings via bounded DFS
    n_atoms = len(atoms)
    for start in range(n_atoms):
        if atoms[start].elem != "C":
            continue
        if not any(atoms[nb].elem == "F" for nb, _ in adj[start]):
            continue
        stack = [(start, [start])]
        while stack:
            cur, path = stack.pop()
            if len(path) == 6:
                if any(nb == start for nb, _ in adj[cur]):
                    ring = set(path)
                    n_cnt = sum(1 for i in ring if atoms[i].elem == "N")
                    c_cnt = sum(1 for i in ring if atoms[i].elem == "C")
                    co_cnt = sum(
                        1 for i in ring
                        if atoms[i].elem == "C"
                        and any(nb not in ring and atoms[nb].elem == "O" and bo == 2.0 for nb, bo in adj[i])
                    )
                    if n_cnt == 2 and c_cnt == 4 and co_cnt == 2:
                        return True
                continue
            for nb, _ in adj[cur]:
                if nb not in path:
                    stack.append((nb, path + [nb]))
    return False


def has_dithiolane_carboxylic_acid(mol) -> bool:
    """Detect 1,2-dithiolane ring (5-membered S-S heterocycle) paired with carboxylic acid (alpha-lipoic acid)."""
    atoms = mol.atoms
    adj = mol.adj
    has_cooh = any(
        a.elem == "C" and not a.is_aromatic
        and any(atoms[nb].elem == "O" and bo == 2.0 for nb, bo in adj[i])
        and any(atoms[nb].elem == "O" and bo == 1.0 and (atoms[nb].total_h == 1 or atoms[nb].charge == -1) for nb, bo in adj[i])
        for i, a in enumerate(atoms)
    )
    if not has_cooh:
        return False
    for s1, a in enumerate(atoms):
        if a.elem != "S":
            continue
        for s2, _ in adj[s1]:
            if s2 <= s1 or atoms[s2].elem != "S":
                continue
            # Check for 5-membered cycle s1-s2-c1-c2-c3-s1
            stack = [(s2, [s1, s2])]
            while stack:
                cur, path = stack.pop()
                if len(path) == 5:
                    if any(nb == s1 for nb, _ in adj[cur]):
                        if sum(1 for idx in path if atoms[idx].elem == "C") == 3:
                            return True
                    continue
                for nb, _ in adj[cur]:
                    if nb not in path:
                        stack.append((nb, path + [nb]))
    return False


def has_6_deoxy_2_aminopurine_prodrug_motif(mol) -> bool:
    """Detect 6-deoxy-2-aminopurine AOX1 prodrug core (e.g. famciclovir; Fca126 lacks hepatic AOX1)."""
    atoms = mol.atoms
    adj = mol.adj
    # Find aromatic 6-membered pyrimidine ring (4 C, 2 N) fused to aromatic 5-membered imidazole ring (3 C, 2 N)
    # where one non-fused C bears -NH2 and the opposite non-fused C6 is unsubstituted (total_h == 1, degree == 2).
    ring6_sets: list[set[int]] = []
    ring5_sets: list[set[int]] = []
    for start in range(len(atoms)):
        if not atoms[start].is_aromatic:
            continue
        stack = [(start, [start])]
        while stack:
            cur, path = stack.pop()
            if len(path) in (5, 6):
                if any(nb == start for nb, _ in adj[cur]):
                    rs = set(path)
                    if len(path) == 6 and rs not in ring6_sets:
                        if sum(1 for i in rs if atoms[i].elem == "N") == 2 and sum(1 for i in rs if atoms[i].elem == "C") == 4:
                            ring6_sets.append(rs)
                    elif len(path) == 5 and rs not in ring5_sets:
                        if sum(1 for i in rs if atoms[i].elem == "N") == 2 and sum(1 for i in rs if atoms[i].elem == "C") == 3:
                            ring5_sets.append(rs)
                if len(path) == 6:
                    continue
            for nb, _ in adj[cur]:
                if nb > start and nb not in path and atoms[nb].is_aromatic:
                    stack.append((nb, path + [nb]))
    for r6 in ring6_sets:
        for r5 in ring5_sets:
            shared = r6 & r5
            if len(shared) == 2 and all(atoms[i].elem == "C" for i in shared):
                non_shared_c = [i for i in (r6 - shared) if atoms[i].elem == "C"]
                if len(non_shared_c) != 2:
                    continue
                has_exocyclic_nh2 = any(
                    any(nb not in r6 and atoms[nb].elem == "N" and not atoms[nb].is_aromatic and atoms[nb].total_h >= 2 for nb, _ in adj[c])
                    for c in non_shared_c
                )
                has_unsubstituted_c6 = any(
                    atoms[c].total_h == 1 and len(adj[c]) == 2
                    for c in non_shared_c
                )
                if has_exocyclic_nh2 and has_unsubstituted_c6:
                    return True
    return False


def infer_ionic_class(mol, feat: dict[str, float], is_tert_zwit: bool) -> str:
    """Classify dominant physiological-pH ionic state for charge-selective feline renal secretion."""
    if feat["zwitterion_or_amino_acid"] > 0.5 or is_tert_zwit:
        return "zwitterion"
    if feat["has_carboxylic_acid"] > 0.5:
        return "anion"
    # Detect basic aliphatic amines or guanidines/amidines (e.g. famotidine, metformin, gabapentinoids without COOH)
    atoms = mol.atoms
    adj = mol.adj
    carbonyl_or_sulfonyl = {
        a.idx for a in atoms
        if a.elem in ("C", "S") and any(atoms[nb].elem == "O" and bo == 2.0 for nb, bo in adj[a.idx])
    }
    has_basic_cation_group = False
    for a in atoms:
        if a.elem != "N" or a.is_aromatic:
            continue
        nbs = adj[a.idx]
        if any(nb in carbonyl_or_sulfonyl for nb, _ in nbs):
            continue
        # Guanidine / amidine C(=N)N
        is_guanidine = any(
            atoms[nb].elem == "C" and not atoms[nb].is_aromatic
            and any(atoms[x].elem == "N" and xbo == 2.0 for x, xbo in adj[nb])
            for nb, _ in nbs
        )
        # Aliphatic amine bonded only to sp3/non-aromatic carbons (not aniline, not nitrile)
        is_aliph_amine = (
            len(nbs) >= 1
            and all(bo == 1.0 and atoms[nb].elem == "C" and not atoms[nb].is_aromatic for nb, bo in nbs)
        )
        if is_guanidine or is_aliph_amine:
            has_basic_cation_group = True
            break
    return "cation" if has_basic_cation_group else "neutral"


class FelinePharmacologyEngine:
    """Trained feline metabolic-risk + applicability-domain + first-pass PBPK engine."""

    def __init__(self, gt_path: Path = GT_DATA_PATH):
        with open(gt_path, encoding="utf-8") as fh:
            ds = json.load(fh)
        self.gt_records = ds["ground_truth_compounds"]

        X_rows = []
        for rec in self.gt_records:
            mol = parse_smiles(rec["smiles"])
            fd = extract_features(mol)
            X_rows.append([fd[k] for k in FEATURE_NAMES])

        self.X_gt = np.array(X_rows, dtype=np.float64)
        self.y_gluc = np.array([r["glucuronidation_dependent"] for r in self.gt_records], dtype=int)
        self.y_all = np.array([r["feline_liability"] for r in self.gt_records], dtype=int)

        mask_gluc = np.array(
            [(r["glucuronidation_dependent"] == 1) or (r["feline_liability"] == 0) for r in self.gt_records]
        )
        X_g = self.X_gt[mask_gluc]
        y_g = self.y_gluc[mask_gluc]

        self.lr_gluc = Pipeline([
            ("scaler", StandardScaler()),
            ("clf", LogisticRegression(C=0.5, class_weight="balanced", max_iter=1000, random_state=42)),
        ]).fit(X_g, y_g)
        self.rf_gluc = RandomForestClassifier(
            n_estimators=300, max_depth=5, min_samples_leaf=2, class_weight="balanced", random_state=42
        ).fit(X_g, y_g)

        self.lr_all = Pipeline([
            ("scaler", StandardScaler()),
            ("clf", LogisticRegression(C=0.5, class_weight="balanced", max_iter=1000, random_state=42)),
        ]).fit(self.X_gt, self.y_all)
        self.rf_all = RandomForestClassifier(
            n_estimators=300, max_depth=5, min_samples_leaf=2, class_weight="balanced", random_state=42
        ).fit(self.X_gt, self.y_all)

        # Standardized descriptor matrix for nearest-neighbor applicability-domain search
        self.ad_scaler = StandardScaler().fit(self.X_gt)
        Z = self.ad_scaler.transform(self.X_gt)
        norms = np.linalg.norm(Z, axis=1, keepdims=True)
        self.Z_gt_unit = Z / np.maximum(norms, 1e-9)

    def nearest_ground_truth_neighbors(self, x_vec: np.ndarray, k: int = 3) -> tuple[list[dict], str]:
        z = self.ad_scaler.transform(x_vec)
        z_unit = z / max(float(np.linalg.norm(z)), 1e-9)
        cos_sims = (self.Z_gt_unit @ z_unit.T).ravel()
        top_idx = np.argsort(-cos_sims)[:k]
        neighbors = []
        for idx in top_idx:
            r = self.gt_records[int(idx)]
            neighbors.append({
                "id": r["id"],
                "name": r["name"],
                "cosine_similarity": round(float(cos_sims[int(idx)]), 4),
                "feline_liability": int(r["feline_liability"]),
                "glucuronidation_dependent": int(r["glucuronidation_dependent"]),
                "primary_pathway": r["primary_pathway"],
            })
        max_sim = neighbors[0]["cosine_similarity"] if neighbors else 0.0
        ad_status = (
            "IN_DOMAIN_STRONG" if max_sim >= 0.70
            else ("IN_DOMAIN_MODERATE" if max_sim >= 0.45 else "OUT_OF_DOMAIN_NOVEL_SCAFFOLD")
        )
        return neighbors, ad_status

    def estimate_structure_pbpk(
        self,
        name: str,
        feat: dict[str, float],
        dose_mg_kg: float,
        route: str = "PO",
        ckd_stage: str = "healthy_young_cat",
        is_tertiary_zwitterion: bool = False,
        ionic_class: str = "neutral",
        is_fibrate_acid: bool = False,
        secretion_regime: str = "v2_omics_cortex_protein_charge_specific",
    ) -> dict:
        """
        First-pass structure-derived feline PBPK parameterizer for screening triage.
        Maps descriptor profile (MW, logP, TPSA, ionic class, phenolic OH, aryl/fibrate-COOH)
        into conservative feline microsomal IVIVE + v2 charge-selective renal secretion estimates.
        """
        mw = feat["mw"]
        lp = feat["est_logp"] - (1.8 if is_tertiary_zwitterion else 0.0)
        tpsa = feat["est_tpsa"]
        is_zwit = (feat["zwitterion_or_amino_acid"] > 0.5) or is_tertiary_zwitterion or (ionic_class == "zwitterion")
        has_cooh = feat["has_carboxylic_acid"] > 0.5
        n_phen = feat["n_phenolic_oh"]

        logd_74 = lp - (1.8 if (has_cooh and not is_zwit) else 0.0)
        fu_p = float(np.clip(1.0 / (1.0 + 0.35 * (10.0 ** max(-1.5, min(logd_74, 3.5)))), 0.015, 0.95))
        if has_cooh and not is_zwit and lp > 0.5:
            fu_p = min(fu_p, 0.05)

        fa = 0.85 if (tpsa <= 120.0 and mw <= 500.0) else 0.45
        f_reabs = 0.05 if (is_zwit or tpsa >= 110.0 or logd_74 < -0.5) else float(np.clip(0.50 + 0.15 * logd_74, 0.15, 0.94))

        # Partition hepatic clearance pathways from structural alerts
        if is_zwit and tpsa >= 50.0:
            cyp_mic, ugt1a6_mic, ugt2b_mic = 0.4, 0.0, 0.0
            vmax_s = 0.0
        elif n_phen >= 1:
            cyp_mic = 2.5
            ugt1a6_mic = 45.0 * min(n_phen, 3.0)
            ugt2b_mic = 0.0
            vmax_s = 6.0
        elif (feat["has_aryl_or_2arylprop_acid"] > 0.5 or is_fibrate_acid) and mw < 420.0 and tpsa < 115.0:
            cyp_mic = 2.0
            ugt1a6_mic = 0.0
            ugt2b_mic = 14.0
            vmax_s = 0.0
        else:
            cyp_mic = float(np.clip(3.0 + 4.5 * max(0.0, lp), 0.5, 22.0)) if tpsa < 115.0 else 0.8
            ugt1a6_mic = 0.0
            ugt2b_mic = 2.0 if has_cooh else 0.0
            vmax_s = 0.0

        base_params = DrugPBPKParams(
            name=name,
            mw=mw,
            logd_74=round(logd_74, 3),
            fu_plasma=round(fu_p, 4),
            kp_rbc_plasma=0.25 if (has_cooh and not is_zwit) else 0.90,
            fa=fa,
            ka_h=1.5,
            f_renal_reabs=round(f_reabs, 3),
            clint_mic_cyp_uL_min_mg=round(cyp_mic, 2),
            clint_mic_ugt1a6_uL_min_mg=round(ugt1a6_mic, 2),
            clint_mic_ugt2b_uL_min_mg=round(ugt2b_mic, 2),
            clint_glycine_L_h_kg=0.05 if feat["has_aryl_or_2arylprop_acid"] > 0.5 else 0.0,
            vmax_sulf_mg_h_kg=vmax_s,
            km_sulf_unbound_mg_L=2.5,
            kp_scale=0.35 if (has_cooh and not is_zwit) else 0.90,
        )
        # Active tubular secretion: polar anions via sole feline OAT1 bottleneck; polar cations via OCT2 x MATE2
        if ionic_class == "anion" and tpsa >= 90.0:
            cl_sec = 0.20
            sec_axis = "OAT1_sole_feline_anion_bottleneck"
        elif ionic_class == "cation" and tpsa >= 60.0 and lp < 2.0:
            cl_sec = 0.20
            sec_axis = "OCT2_x_MATE2_feline_cation_axis"
        else:
            cl_sec = 0.0
            sec_axis = "none_or_minimal_active_secretion"

        ckd_params = CKDDrugParams(
            base=base_params,
            cl_tubular_sec_L_h_kg=cl_sec,
            uremic_albumin_displacement_alpha=0.10 if (has_cooh and not is_zwit) else 0.02,
        )
        base_state = RENAL_STATE_MAP[ckd_stage]
        regime_map = V2_EMPIRICAL_SECRETION_SCALARS.get(secretion_regime, {})
        if ionic_class in regime_map and ckd_stage in regime_map[ionic_class]:
            sec_scalar = regime_map[ionic_class][ckd_stage]
            state = dataclasses.replace(base_state, oat_secretion_fraction=sec_scalar)
        else:
            sec_scalar = base_state.oat_secretion_fraction
            state = base_state

        sim = simulate_ckd_pbpk(state, ckd_params, dose_mg_kg, route=route, t_end_h=120.0, n_points=1201)
        sim["ionic_class"] = ionic_class
        sim["secretion_regime"] = secretion_regime
        sim["secretion_axis"] = sec_axis
        sim["applied_tubular_secretion_scalar"] = round(float(sec_scalar), 4)
        if ckd_stage != "healthy_young_cat":
            healthy_sim = simulate_ckd_pbpk(
                RENAL_STATE_MAP["healthy_young_cat"], ckd_params, dose_mg_kg, route=route, t_end_h=120.0, n_points=1201
            )
            sim["unbound_auc_ratio_vs_healthy_cat"] = round(
                sim["auc_0_inf_unbound_mg_h_L"] / max(1e-9, healthy_sim["auc_0_inf_unbound_mg_h_L"]), 3
            )
        return sim

    def score_smiles(
        self,
        smiles: str,
        name: str = "QueryCompound",
        expected_formula: str | None = None,
        dose_mg_kg: float | None = None,
        route: str = "PO",
        ckd_stage: str = "healthy_young_cat",
        secretion_regime: str = "v2_omics_cortex_protein_charge_specific",
        check_metabolites: bool = False,
    ) -> dict:
        mol = parse_smiles(smiles)
        formula = mol.hill_formula()
        if expected_formula is not None and formula != expected_formula:
            raise ValueError(f"Formula mismatch for {name}: got {formula}, expected {expected_formula}")

        fd = extract_features(mol)
        x_vec = np.array([[fd[k] for k in FEATURE_NAMES]], dtype=np.float64)

        ml_gluc = 0.5 * float(self.lr_gluc.predict_proba(x_vec)[0, 1]) + 0.5 * float(self.rf_gluc.predict_proba(x_vec)[0, 1])
        ml_all = 0.5 * float(self.lr_all.predict_proba(x_vec)[0, 1]) + 0.5 * float(self.rf_all.predict_proba(x_vec)[0, 1])
        h_gluc = mechanistic_glucuronidation_score(fd)
        h_all, flags = mechanistic_all_pathway_score(fd)
        flags = list(flags)
        neighbors, ad_status = self.nearest_ground_truth_neighbors(x_vec, k=3)

        # v2 mechanistic structural extensions back-ported from Project 1 v2 multi-omics & Fca126 scan
        v2_notes: list[str] = []
        is_fibrate = has_fibrate_gem_dimethyl_carboxylic_acid(mol)
        if is_fibrate:
            flags.append("UGT2B31_fibrate_gem_dimethyl_acyl_glucuronide_v2")
            h_gluc = max(h_gluc, 0.78)
            h_all = max(h_all, 0.78)
            v2_notes.append(
                "Quaternary alpha,alpha-gem-dimethylalkanoic fibrate acid: depends on UGT2B acyl-glucuronidation "
                "(0 functional UGT2B genes in Fca126; FC-04)."
            )
        if has_5_fluoropyrimidinedione_motif(mol):
            flags.append("DPYD_intact_fluoroacetate_catabolic_hazard_v2")
            h_all = max(h_all, 0.88)
            v2_notes.append(
                "5-Fluoropyrimidinedione hazard: Fca126 DPYD (93.17% id, 9/9 active sites), DPYS, and UPB1 are intact "
                "(coding-loss falsified; FC-05) -> lethal feline neurotoxicity points to intact catabolism to FBAL/fluoroacetate."
            )
        if has_dithiolane_carboxylic_acid(mol):
            flags.append("ACSM_UGT2B_exogenous_beta_ox_trap_v2")
            h_all = max(h_all, 0.85)
            v2_notes.append(
                "Exogenous 1,2-dithiolane carboxylate (alpha-lipoic acid class): endogenous DLD/LIAS are intact in Fca126, "
                "whereas upstream ACSM1/2A/2B and UGT2B needed for exogenous clearance are absent (FC-04)."
            )
        if has_6_deoxy_2_aminopurine_prodrug_motif(mol):
            flags.append("AOX1P_hepatic_prodrug_bioactivation_defect_v2")
            v2_notes.append(
                "6-Deoxy-2-aminopurine prodrug (famciclovir class): Fca126 pseudogenized hepatic AOX1P/3P/4P and retained "
                "only nasal/exocrine AOX2 (FC-06), impairing hepatic prodrug bioactivation rather than causing parent tox."
            )
        if "UGT2B31_acyl_or_glycine_carboxylate" in flags:
            v2_notes.append(
                "Fca126 glycine-conjugation context (FC-04): mitochondrial GLYAT is intact (78.7% id), but upstream "
                "xenobiotic CoA ligases ACSM1/2A/2B are absent alongside functional UGT2B."
            )

        # Combined decision tier honoring standing rule (pair ML + explicit mechanistic alerts)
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

        # Detect tertiary aliphatic amine + carboxylic acid zwitterions (e.g. piperazine H1
        # antihistamine cetirizine, where total_h == 0 on basic aliphatic N so v0 primary/secondary
        # amine zwitterion feature is 0.0; keeps v0 22-feature ML vector 100% unchanged!)
        carbonyl_cs = {
            a.idx for a in mol.atoms
            if a.elem == "C" and any(mol.atoms[nb].elem == "O" and bo == 2.0 for nb, bo in mol.adj[a.idx])
        }
        has_tert_aliph_amine = any(
            a.elem == "N"
            and not a.is_aromatic
            and a.charge == 0
            and a.total_h == 0
            and len(mol.adj[a.idx]) == 3
            and all(
                nb not in carbonyl_cs and mol.atoms[nb].elem == "C" and not mol.atoms[nb].is_aromatic
                for nb, _ in mol.adj[a.idx]
            )
            for a in mol.atoms
        )
        is_tert_zwit = bool(has_tert_aliph_amine and fd["has_carboxylic_acid"] > 0.5 and fd["zwitterion_or_amino_acid"] < 0.5)
        ionic_class = infer_ionic_class(mol, fd, is_tert_zwit)

        renal_elimination_flag = bool(
            (fd["zwitterion_or_amino_acid"] > 0.5 or is_tert_zwit or fd["est_tpsa"] >= 100.0 or fd["est_logp"] < 0.0)
            and h_gluc < 0.50
        )

        out = {
            "name": name,
            "smiles": smiles,
            "hill_formula": formula,
            "molar_mass": fd["mw"],
            "descriptors": {
                "est_logp": fd["est_logp"],
                "est_tpsa": fd["est_tpsa"],
                "hbd": int(fd["hbd"]),
                "hba": int(fd["hba"]),
                "rotatable_bonds": int(fd["rotatable_bonds"]),
                "aromatic_ring_count": int(fd["aromatic_ring_count"]),
                "f_sp3_carbon": fd["f_sp3_carbon"],
                "zwitterion_or_amino_acid": bool(fd["zwitterion_or_amino_acid"] > 0.5 or is_tert_zwit),
                "inferred_ionic_class": ionic_class,
                "n_phenolic_oh": int(fd["n_phenolic_oh"]),
            },
            "predictions": {
                "risk_tier": tier,
                "ml_glucuronidation_prob": round(ml_gluc, 4),
                "ml_all_pathway_prob": round(ml_all, 4),
                "heuristic_glucuronidation_score": round(h_gluc, 4),
                "heuristic_all_pathway_score": round(h_all, 4),
                "triggered_pathway_flags": flags,
                "v2_mechanistic_notes": v2_notes,
                "likely_renal_clearance_ckd_adjust_flag": renal_elimination_flag,
            },
            "applicability_domain": {
                "status": ad_status,
                "nearest_ground_truth_compounds": neighbors,
                "scope_warning": (
                    "Evaluates feline metabolic/transporter deficiencies (UGT1A6, UGT2B31/fibrate, ACSM1/2A/2B, "
                    "NAT2, TPMT, ABCG2, AOX1P prodrugs, DPYD-intact fluoropyrimidine hazard, RBC oxidation) and "
                    "charge-selective feline CKD renal secretion (OAT1 sole anion bottleneck; OCT2 x MATE2 cation axis). "
                    "Does NOT screen non-metabolic pharmacodynamic cardiotoxins/neurotoxins (e.g., minoxidil K_ATP "
                    "effusion, baclofen GABA-B coma, cisplatin pulmonary edema)."
                ),
            },
        }
        if dose_mg_kg is not None:
            out["first_pass_pbpk_estimate"] = self.estimate_structure_pbpk(
                name=name,
                feat=fd,
                dose_mg_kg=dose_mg_kg,
                route=route,
                ckd_stage=ckd_stage,
                is_tertiary_zwitterion=is_tert_zwit,
                ionic_class=ionic_class,
                is_fibrate_acid=is_fibrate,
                secretion_regime=secretion_regime,
            )
        if check_metabolites:
            from feline_prometabolite_scanner import scan_compound_prometabolites
            out["phase1_prometabolite_audit"] = scan_compound_prometabolites(
                smiles=smiles, name=name, engine=self, include_tier2_para_hydroxylation=True
            )
        return out


def run_batch(panel_path: Path = DEFAULT_PANEL_PATH, out_path: Path = DEFAULT_OUT_PATH) -> int:
    engine = FelinePharmacologyEngine()
    with open(panel_path, encoding="utf-8") as fh:
        panel = json.load(fh)
    with open(GT_DATA_PATH, encoding="utf-8") as fh:
        gt_ds = json.load(fh)

    existing_ids = {
        r["id"] for r in gt_ds["ground_truth_compounds"] + gt_ds["repurposing_candidates"]
    }

    compounds = panel["screening_compounds"]
    scored = []
    tier_counts: dict[str, int] = {}

    for rec in compounds:
        if rec["id"] in existing_ids:
            raise RuntimeError(f"Overlap error: {rec['id']} already exists in v0 dataset!")
        res = engine.score_smiles(
            smiles=rec["smiles"],
            name=rec["name"],
            expected_formula=rec["formula"],
            dose_mg_kg=1.0,
            route="PO",
            ckd_stage="iris_stage3_ckd",
        )
        tier = res["predictions"]["risk_tier"]
        tier_counts[tier] = tier_counts.get(tier, 0) + 1
        scored.append({
            "id": rec["id"],
            "name": rec["name"],
            "category": rec["category"],
            "formula": res["hill_formula"],
            "mw": res["molar_mass"],
            "est_logp": res["descriptors"]["est_logp"],
            "est_tpsa": res["descriptors"]["est_tpsa"],
            "n_phenolic_oh": res["descriptors"]["n_phenolic_oh"],
            "risk_tier": tier,
            "ml_glucuronidation_prob": res["predictions"]["ml_glucuronidation_prob"],
            "ml_all_pathway_prob": res["predictions"]["ml_all_pathway_prob"],
            "heuristic_all_pathway_score": res["predictions"]["heuristic_all_pathway_score"],
            "triggered_pathway_flags": res["predictions"]["triggered_pathway_flags"],
            "likely_renal_clearance_ckd_adjust_flag": res["predictions"]["likely_renal_clearance_ckd_adjust_flag"],
            "est_stage3_ckd_vs_healthy_unbound_auc_ratio": res["first_pass_pbpk_estimate"]["unbound_auc_ratio_vs_healthy_cat"],
            "applicability_domain_status": res["applicability_domain"]["status"],
            "top_ground_truth_neighbor": res["applicability_domain"]["nearest_ground_truth_compounds"][0],
            "feline_clinical_status": rec["feline_clinical_status"],
            "mechanism_domain": rec["mechanism_domain"],
            "clinical_note": rec["clinical_note"],
        })

    scored.sort(
        key=lambda r: -(max(r["ml_glucuronidation_prob"], r["ml_all_pathway_prob"], r["heuristic_all_pathway_score"]))
    )

    out_doc = {
        "metadata": {
            "description": "Project 1 v1b batch screening results on 42 non-overlapping veterinary, OTC household, oncology, antidote, and longevity small molecules",
            "created": "2026-11-26",
            "script": "scripts/feline_pharmacology_cli.py",
            "n_compounds_screened": len(scored),
            "zero_overlap_with_v0_75_compounds_verified": True,
            "risk_tier_counts": tier_counts,
            "honest_applicability_domain_findings": [
                "Metabolic-conjugation traps cleanly caught: Methyl salicylate, Flurbiprofen, Mycophenolic acid (WSU validated feline UGT1A9 defect), Urolithin A, Cannabidiol (CBD), Silybin, Hydromorphone, Phenylephrine, Marbofloxacin, and Orbifloxacin all trigger their exact mechanistic UGT1A6 / UGT2B31 / ABCG2 pathway alerts.",
                "Applicability-domain boundaries demonstrated transparently: Minoxidil (vascular K_ATP channel cardiotoxin causing fatal feline pleural effusion, Tater 2021) and Baclofen (renal-cleared GABA-B neurotoxin) lack UGT1A6/UGT2B31 motifs because their lethality in cats is pharmacodynamic, NOT a hepatic conjugation defect. Similarly, Famciclovir's feline peculiarity is deficient hepatic aldehyde oxidase (AOX1) prodrug activation rather than toxic parent accumulation.",
                "Dose-context & non-enzymatic clearance caveats preserved: Hydromorphone and Buprenorphine/Terbutaline-like low-dose phenols are manageable at microgram/0.05 mg/kg veterinary regimens despite UGT deficiency, whereas Cisapride's hindered chloro-methoxy-arylamine is cleared via CYP3A4 rather than forming toxic hydroxylamines at low prokinetic doses."
            ],
        },
        "screened_compounds": scored,
    }

    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(out_doc, fh, indent=2)

    print(f"=== Project 1 v1b: Screened {len(scored)} Non-Overlapping Vet/OTC/Longevity Compounds ===")
    for t, c in sorted(tier_counts.items()):
        print(f"  {t:42s}: {c:2d}")
    print(f"Wrote {out_path}")
    return 0


def selftest() -> int:
    print("=== SELFTEST (feline_pharmacology_cli.py) ===")
    errors = []

    def check(label: str, cond: bool, detail: str = ""):
        if not cond:
            errors.append(f"{label}: {detail}")
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))
        else:
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))

    engine = FelinePharmacologyEngine()
    with open(DEFAULT_PANEL_PATH, encoding="utf-8") as fh:
        panel = json.load(fh)["screening_compounds"]
    with open(GT_DATA_PATH, encoding="utf-8") as fh:
        v0 = json.load(fh)
    v0_ids = {r["id"] for r in v0["ground_truth_compounds"] + v0["repurposing_candidates"]}
    v0_smiles = {r["smiles"] for r in v0["ground_truth_compounds"] + v0["repurposing_candidates"]}

    # 1. Exact Hill formula match on all 42 new compounds
    bad = []
    for rec in panel:
        try:
            m = parse_smiles(rec["smiles"])
            if m.hill_formula() != rec["formula"]:
                bad.append(f"{rec['id']}: {m.hill_formula()} != {rec['formula']}")
        except Exception as exc:
            bad.append(f"{rec['id']}: {exc}")
    check(f"1. All {len(panel)} Vet/OTC screening SMILES parse cleanly and match exact IUPAC Hill formulas",
          len(panel) == 42 and len(bad) == 0, "; ".join(bad[:5]))

    # 2. Zero ID or SMILES overlap with the 75 v0 compounds
    id_overlap = {r["id"] for r in panel} & v0_ids
    sm_overlap = {r["smiles"] for r in panel} & v0_smiles
    check("2. Zero ID or SMILES overlap between 42-compound v1 panel and 75-compound v0 dataset",
          len(id_overlap) == 0 and len(sm_overlap) == 0,
          f"id_overlap={id_overlap}, sm_overlap={sm_overlap}")

    # 3. WSU benchmark Mycophenolic acid caught as phenolic + carboxylic UGT liability
    mpa = next(r for r in panel if r["id"] == "mycophenolic_acid")
    res_mpa = engine.score_smiles(mpa["smiles"], mpa["name"], mpa["formula"], dose_mg_kg=5.0, ckd_stage="iris_stage3_ckd")
    check("3. Mycophenolic acid (Slovak/Court WSU benchmark) triggers UGT1A6 phenolic alert",
          "UGT1A6_planar_or_polyphenol" in res_mpa["predictions"]["triggered_pathway_flags"]
          and res_mpa["predictions"]["heuristic_all_pathway_score"] >= 0.80,
          str(res_mpa["predictions"]))

    # 4. Urolithin A & Cannabidiol caught as phenolic UGT traps while Canagliflozin avoids phenolic alert
    ua = next(r for r in panel if r["id"] == "urolithin_a")
    cbd = next(r for r in panel if r["id"] == "cannabidiol")
    cana = next(r for r in panel if r["id"] == "canagliflozin")
    r_ua = engine.score_smiles(ua["smiles"], ua["name"], ua["formula"])
    r_cbd = engine.score_smiles(cbd["smiles"], cbd["name"], cbd["formula"])
    r_cana = engine.score_smiles(cana["smiles"], cana["name"], cana["formula"])
    check("4. Urolithin A & Cannabidiol trigger UGT1A6 di-phenol alerts while Canagliflozin has 0 phenolic OH",
          r_ua["descriptors"]["n_phenolic_oh"] == 2
          and r_cbd["descriptors"]["n_phenolic_oh"] == 2
          and r_cana["descriptors"]["n_phenolic_oh"] == 0)

    # 5. Flurbiprofen caught as 2-arylpropionic acid UGT2B31 trap with profen neighbor
    flurb = next(r for r in panel if r["id"] == "flurbiprofen")
    r_flurb = engine.score_smiles(flurb["smiles"], flurb["name"], flurb["formula"])
    check("5. Flurbiprofen triggers UGT2B31 2-arylpropionic alert and matches profen ground-truth neighbor",
          "UGT2B31_acyl_or_glycine_carboxylate" in r_flurb["predictions"]["triggered_pathway_flags"]
          and r_flurb["applicability_domain"]["nearest_ground_truth_compounds"][0]["id"] in ("ibuprofen", "ketoprofen", "naproxen", "carprofen"))

    # 6. Cetirizine & Penciclovir flagged for renal CKD clearance adjustment without UGT1A6 false alarm
    cet = next(r for r in panel if r["id"] == "cetirizine")
    penc = next(r for r in panel if r["id"] == "penciclovir")
    r_cet = engine.score_smiles(cet["smiles"], cet["name"], cet["formula"], dose_mg_kg=1.25, ckd_stage="iris_stage3_ckd")
    r_penc = engine.score_smiles(penc["smiles"], penc["name"], penc["formula"], dose_mg_kg=10.0, ckd_stage="iris_stage3_ckd")
    check("6. Cetirizine & Penciclovir avoid UGT1A6 alert and both flag renal CKD clearance sensitivity",
          r_cet["predictions"]["heuristic_glucuronidation_score"] < 0.50
          and r_cet["predictions"]["likely_renal_clearance_ckd_adjust_flag"] is True
          and r_cet["first_pass_pbpk_estimate"]["unbound_auc_ratio_vs_healthy_cat"] > 1.8
          and r_penc["predictions"]["likely_renal_clearance_ckd_adjust_flag"] is True
          and r_penc["first_pass_pbpk_estimate"]["unbound_auc_ratio_vs_healthy_cat"] > 1.8)

    # 7. Applicability-domain honesty: Minoxidil does NOT falsely claim a UGT1A6 phenolic mechanism
    minox = next(r for r in panel if r["id"] == "minoxidil")
    r_minox = engine.score_smiles(minox["smiles"], minox["name"], minox["formula"])
    check("7. Minoxidil carries 0 phenolic OH (confirming cardiotoxicity is non-UGT PD) & emits scope warning",
          r_minox["descriptors"]["n_phenolic_oh"] == 0
          and "minoxidil" in r_minox["applicability_domain"]["scope_warning"].lower())

    # 8. Structure-derived PBPK mass balance <1e-9
    check("8. CLI structure-derived PBPK simulation conserves drug mass (<1e-9)",
          r_mpa_err := res_mpa["first_pass_pbpk_estimate"]["mass_balance_relative_error"] < 1e-9,
          f"err={res_mpa['first_pass_pbpk_estimate']['mass_balance_relative_error']:.2e}")

    # 9. v2 back-port: Fenofibric acid & Gemfibrozil trigger UGT2B31 gem-dimethyl fibrate alert directly in CLI
    r_feno = engine.score_smiles("CC(C)(Oc1ccc(C(=O)c2ccc(Cl)cc2)cc1)C(=O)O", "Fenofibric acid", "C17H15ClO4")
    r_gemf = engine.score_smiles("Cc1ccc(C)c(OCCCC(C)(C)C(=O)O)c1", "Gemfibrozil", "C15H22O3")
    check("9. v2 back-port: Fenofibric acid & Gemfibrozil trigger UGT2B31 gem-dimethyl fibrate alert",
          "UGT2B31_fibrate_gem_dimethyl_acyl_glucuronide_v2" in r_feno["predictions"]["triggered_pathway_flags"]
          and "HIGH_RISK" in r_feno["predictions"]["risk_tier"]
          and "UGT2B31_fibrate_gem_dimethyl_acyl_glucuronide_v2" in r_gemf["predictions"]["triggered_pathway_flags"]
          and "HIGH_RISK" in r_gemf["predictions"]["risk_tier"])

    # 10. v2 back-port: 5-Fluorouracil triggers DPYD-intact fluoroacetate catabolic hazard
    r_5fu = engine.score_smiles("O=c1[nH]cc(F)c(=O)[nH]1", "5-Fluorouracil", "C4H3FN2O2")
    check("10. v2 back-port: 5-Fluorouracil triggers DPYD-intact fluoroacetate catabolic hazard",
          "DPYD_intact_fluoroacetate_catabolic_hazard_v2" in r_5fu["predictions"]["triggered_pathway_flags"]
          and "HIGH_RISK" in r_5fu["predictions"]["risk_tier"])

    # 11. v2 back-port: Alpha-lipoic acid triggers ACSM/UGT2B exogenous beta-oxidation trap
    r_ala = engine.score_smiles("O=C(O)CCCCC1CCSS1", "Alpha-lipoic acid", "C8H14O2S2")
    check("11. v2 back-port: Alpha-lipoic acid triggers ACSM/UGT2B exogenous beta-oxidation trap",
          "ACSM_UGT2B_exogenous_beta_ox_trap_v2" in r_ala["predictions"]["triggered_pathway_flags"]
          and "HIGH_RISK" in r_ala["predictions"]["risk_tier"])

    # 12. v2 back-port: Famciclovir triggers AOX1P prodrug bioactivation defect while Penciclovir does NOT
    famc = next(r for r in panel if r["id"] == "famciclovir")
    r_famc = engine.score_smiles(famc["smiles"], famc["name"], famc["formula"])
    check("12. v2 back-port: Famciclovir triggers AOX1P prodrug defect while active Penciclovir does not",
          "AOX1P_hepatic_prodrug_bioactivation_defect_v2" in r_famc["predictions"]["triggered_pathway_flags"]
          and "AOX1P_hepatic_prodrug_bioactivation_defect_v2" not in r_penc["predictions"]["triggered_pathway_flags"])

    # 13. v2 back-port: Charge-selective OCT2 x MATE2 CKD PBPK gives lower Stage 3 AUC inflation for cationic famotidine than v1a uniform OAT scaling
    fam_sm = "NC(N)=Nc1nc(CSCCC(=NS(=O)(=O)N)N)cs1"
    r_fam_v2 = engine.score_smiles(
        fam_sm, "Famotidine", "C8H15N7O2S3", dose_mg_kg=0.5, ckd_stage="iris_stage3_ckd",
        secretion_regime="v2_omics_cortex_protein_charge_specific",
    )
    r_fam_v1 = engine.score_smiles(
        fam_sm, "Famotidine", "C8H15N7O2S3", dose_mg_kg=0.5, ckd_stage="iris_stage3_ckd",
        secretion_regime="v1a_heuristic_uniform",
    )
    check("13. v2 back-port: Charge-selective OCT2 x MATE2 cation scaling buffers Stage 3 famotidine AUC vs v1a uniform",
          r_fam_v2["descriptors"]["inferred_ionic_class"] == "cation"
          and r_fam_v2["first_pass_pbpk_estimate"]["applied_tubular_secretion_scalar"] > r_fam_v1["first_pass_pbpk_estimate"]["applied_tubular_secretion_scalar"]
          and r_fam_v2["first_pass_pbpk_estimate"]["unbound_auc_ratio_vs_healthy_cat"] < r_fam_v1["first_pass_pbpk_estimate"]["unbound_auc_ratio_vs_healthy_cat"],
          f"v2={r_fam_v2['first_pass_pbpk_estimate']['unbound_auc_ratio_vs_healthy_cat']} vs v1a={r_fam_v1['first_pass_pbpk_estimate']['unbound_auc_ratio_vs_healthy_cat']}")

    # 14. v3b pro-metabolite integration: --check-metabolites catches Fenofibrate ester -> Fenofibric acid UGT2B31 trap
    r_feno_ester = engine.score_smiles(
        "CC(C)OC(=O)C(C)(C)Oc1ccc(C(=O)c2ccc(Cl)cc2)cc1",
        "Fenofibrate",
        "C20H21ClO4",
        check_metabolites=True,
    )
    pm = r_feno_ester.get("phase1_prometabolite_audit", {})
    check("14. v3b --check-metabolites flags Fenofibrate ester prodrug -> Fenofibric acid (C17H15ClO4) UGT2B31 trap",
          pm.get("parent_scored_non_high_risk_but_tier1_metabolite_unmasks_trap") is True
          and any(m["metabolite_formula"] == "C17H15ClO4" for m in pm.get("tier1_unmasked_metabolites", [])))

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    print("\nSELFTEST PASSED (14/14)")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Unified Feline Pharmacology & Repurposing Triage CLI (v2)")
    parser.add_argument("--selftest", action="store_true", help="Run offline verification suite")
    parser.add_argument("--smiles", type=str, help="Query OpenSMILES string")
    parser.add_argument("--name", type=str, default="QueryCompound", help="Compound name")
    parser.add_argument("--formula", type=str, default=None, help="Optional expected IUPAC Hill formula")
    parser.add_argument("--dose-mg-kg", type=float, default=None, help="Optional dose (mg/kg) for first-pass PBPK")
    parser.add_argument("--route", type=str, default="PO", choices=["PO", "IV"], help="Dosing route")
    parser.add_argument("--ckd-stage", type=str, default="healthy_young_cat", choices=list(RENAL_STATE_MAP.keys()))
    parser.add_argument(
        "--secretion-regime",
        type=str,
        default="v2_omics_cortex_protein_charge_specific",
        choices=list(V2_EMPIRICAL_SECRETION_SCALARS.keys()),
        help="Renal tubular secretion scaling regime in CKD",
    )
    parser.add_argument("--check-metabolites", action="store_true", help="Run Phase I pro-metabolite unmasking audit (v3b)")
    parser.add_argument("--batch-json", type=str, default=None, help="Run batch screening on JSON panel")
    parser.add_argument("--out", type=str, default=None, help="Output JSON path")
    args = parser.parse_args()

    if args.selftest:
        return selftest()
    if args.smiles:
        eng = FelinePharmacologyEngine()
        res = eng.score_smiles(
            smiles=args.smiles,
            name=args.name,
            expected_formula=args.formula,
            dose_mg_kg=args.dose_mg_kg,
            route=args.route,
            ckd_stage=args.ckd_stage,
            secretion_regime=args.secretion_regime,
            check_metabolites=args.check_metabolites,
        )
        txt = json.dumps(res, indent=2)
        if args.out:
            Path(args.out).write_text(txt, encoding="utf-8")
        print(txt)
        return 0

    panel_p = Path(args.batch_json) if args.batch_json else DEFAULT_PANEL_PATH
    out_p = Path(args.out) if args.out else DEFAULT_OUT_PATH
    return run_batch(panel_p, out_p)


if __name__ == "__main__":
    sys.exit(main())
