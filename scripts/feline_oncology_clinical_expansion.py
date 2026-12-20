#!/usr/bin/env python3
"""
Project 1 v3d — Feline Oncology & High-Frequency Clinical Therapeutics Expansion Panel
(24 PubChem-Verified Compounds Screened Through v2 + v3b Pro-Metabolite + v3c CYP2C/DPYD Engine).

Expands the NioLiv feline pharmacology screening corpus with 24 additional high-priority
feline oncology (12) and clinical/analgesic/endocrine/urology/behavioral (12) drugs — all
with zero overlap against the v0 (75-compound) and v1 (42-compound) panels and 100% exact
PubChem CID & IUPAC Hill formula verification:
  - Oncology (12): cyclophosphamide, doxorubicin, vincristine, vinblastine, mitoxantrone,
    etoposide, capecitabine, imatinib, masitinib, methotrexate, melphalan, gemcitabine
  - Clinical (12): budesonide, capromorelin (Elura), doxycycline, clavulanic_acid,
    buprenorphine (Simbadol/Zorbium), butorphanol, fluconazole, itraconazole (Itrafungol),
    sildenafil, prazosin, amitriptyline, clomipramine

Integrates all Project 1 mechanistic layers:
  - v0/v2 parent-structure conjugation & transporter screener (`feline_pharmacology_cli.py`)
  - v3b deterministic Phase I pro-metabolite unmasking (`check_metabolites=True`)
  - v3c feline hepatic CYP2C21P/CYP2C41 collapse, hepatic CES1 -> DPYD/DPYS/UPB1 5-FU prodrug
    hazard (capecitabine!), and GSE303653 sole-OAT1 CKD anion bottleneck annotations.

Usage:
    python scripts/feline_oncology_clinical_expansion.py --selftest
    python scripts/feline_oncology_clinical_expansion.py --out data/feline-oncology-clinical-expansion.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from feline_metabolic_classifier import parse_smiles
from feline_pharmacology_cli import FelinePharmacologyEngine

BASE = SCRIPT_DIR.parent
DEFAULT_OUT = BASE / "data" / "feline-oncology-clinical-expansion.json"

EXPANSION_PANEL: list[dict] = [
    # --- Feline Oncology (12) ---
    {
        "id": "cyclophosphamide",
        "name": "Cyclophosphamide",
        "category": "oncology",
        "pubchem_cid": 2907,
        "formula": "C7H15Cl2N2O2P",
        "smiles": "C1CNP(=O)(OC1)N(CCCl)CCCl",
        "human_cyp2c_role": "bioactivation_partial",
        "feline_v3c_clinical_note": "Nitrogen mustard prodrug requiring hepatic CYP2B/CYP2C hydroxylation to 4-hydroxycyclophosphamide; feline CYP2C21P/CYP2C41 loss shifts activation onto CYP2B/CYP3A with variable feline exposure; hemorrhagic cystitis rare in cats vs dogs.",
    },
    {
        "id": "doxorubicin",
        "name": "Doxorubicin",
        "category": "oncology",
        "pubchem_cid": 31703,
        "formula": "C27H29NO11",
        "smiles": "CC1C(C(CC(O1)OC2CC(CC3=C2C(=C4C(=C3O)C(=O)C5=C(C4=O)C(=CC=C5)OC)O)(C(=O)CO)O)N)O",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "Anthracycline carrying di-phenolic OH (UGT1A6 alert) + aryl-OMe; unlike dogs (primarily cardiotoxic), cats experience unique dose-limiting NEPHROTOXICITY alongside myelosuppression (requires strict IRIS CKD renal monitoring).",
    },
    {
        "id": "vincristine",
        "name": "Vincristine",
        "category": "oncology",
        "pubchem_cid": 5978,
        "formula": "C46H56N4O10",
        "smiles": "CCC1(CC2CC(C3=C(CCN(C2)C1)C4=CC=CC=C4N3)(C5=C(C=C6C(=C5)C78CCN9C7C(C=CC9)(C(C(C8N6C=O)(C(=O)OC)O)OC(=O)C)CC)OC)C(=O)OC)O",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "CHOP lymphoma backbone; carries aryl-OMe & methyl ester (Tier 1 pro-metabolite competence), yet cleared predominantly unchanged/biliary via CYP3A & ABCB1 (P-gp) -> illustrates fm boundary; monitor constipation/neuropathy in cats.",
    },
    {
        "id": "vinblastine",
        "name": "Vinblastine",
        "category": "oncology",
        "pubchem_cid": 13342,
        "formula": "C46H58N4O9",
        "smiles": "CCC1(CC2CC(C3=C(CCN(C2)C1)C4=CC=CC=C4N3)(C5=C(C=C6C(=C5)C78CCN9C7C(C=CC9)(C(C(C8N6C)(C(=O)OC)O)OC(=O)C)CC)OC)C(=O)OC)O",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "Mast cell tumor / lymphoma vinca alkaloid; analogous to vincristine (CYP3A/ABCB1 biliary clearance dominant over ester/aryl-OMe unmasking in vivo).",
    },
    {
        "id": "mitoxantrone",
        "name": "Mitoxantrone",
        "category": "oncology",
        "pubchem_cid": 4212,
        "formula": "C22H28N4O6",
        "smiles": "C1=CC(=C2C(=C1NCCNCCO)C(=O)C3=C(C=CC(=C3C2=O)O)O)NCCNCCO",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "Anthracenedione used in feline OSCC/TCC; di-phenolic anthraquinone triggers UGT1A6 alert (biliary/fecal clearance + ABCG2 efflux substrate; lower nephrotoxicity than doxorubicin in cats).",
    },
    {
        "id": "etoposide",
        "name": "Etoposide",
        "category": "oncology",
        "pubchem_cid": 36462,
        "formula": "C29H32O13",
        "smiles": "CC1OCC2C(O1)C(C(C(O2)OC3C4COC(=O)C4C(C5=CC6=C(C=C35)OCO6)C7=CC(=C(C(=C7)OC)O)OC)O)O",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "Topoisomerase II inhibitor with free hindered phenol + 2x aryl-OMe (double UGT1A6 + catechol-forming O-demethylation alert; human clearance heavily UGT1A1-dependent -> feline glucuronidation caution).",
    },
    {
        "id": "capecitabine",
        "name": "Capecitabine (5-FU oral prodrug)",
        "category": "oncology",
        "pubchem_cid": 60953,
        "formula": "C15H22FN3O6",
        "smiles": "CCCCCOC(=O)NC1=NC(=O)N(C=C1F)C2C(C(C(O2)C)O)O",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "LETHAL FELINE CONTRAINDICATION (FC-05/v3/v3c): High primary feline hepatic CES1 (568/841 FPKM) hydrolyzes capecitabine -> 5'-DFCR -> 5'-DFUR -> 5-FU, which enters intact feline hepatic DPYD (Bgee 94.56 gold) -> DPYS (3.59x dog) -> UPB1 (2.83x dog) -> neurotoxic fluoroacetate!",
    },
    {
        "id": "imatinib",
        "name": "Imatinib (Gleevec)",
        "category": "oncology",
        "pubchem_cid": 5291,
        "formula": "C29H31N7O",
        "smiles": "CC1=C(C=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC=CC(=N4)C5=CN=CC=C5",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "KIT/PDGFR tyrosine kinase inhibitor used in feline mast cell tumors & FISS; 0 phenolic OH / 0 Tier-1 pro-metabolite traps; CYP3A/ABCB1/ABCG2 cleared (feline hepatotoxicity watch on chronic dosing).",
    },
    {
        "id": "masitinib",
        "name": "Masitinib (Kinavet)",
        "category": "oncology",
        "pubchem_cid": 10074640,
        "formula": "C28H30N6OS",
        "smiles": "CC1=C(C=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC(=CS4)C5=CN=CC=C5",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "Veterinary KIT/LYN TKI studied in feline mast cell tumor & asthma; 0 phenolic OH / 0 Tier-1 pro-metabolite traps; monitor feline proteinuria/nephropathy (IRIS CKD watch).",
    },
    {
        "id": "methotrexate",
        "name": "Methotrexate",
        "category": "oncology",
        "pubchem_cid": 126941,
        "formula": "C20H22N8O5",
        "smiles": "CN(CC1=CN=C2C(=N1)C(=NC(=N2)N)N)C3=CC=C(C=C3)C(=O)NC(CCC(=O)O)C(=O)O",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "Antifolate dicarboxylate organic anion: cleared predominantly unchanged via renal OAT1/OAT3 + ABCG2/ABCC2 efflux. Because cats silence OAT3 (FC-01) and carry defective ABCG2, IRIS Stage 2-4 CKD causes severe delayed myelotoxicity.",
    },
    {
        "id": "melphalan",
        "name": "Melphalan",
        "category": "oncology",
        "pubchem_cid": 460612,
        "formula": "C13H18Cl2N2O2",
        "smiles": "C1=CC(=CC=C1CC(C(=O)O)N)N(CCCl)CCCl",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "Phenylalanine-mustard alkylator for feline multiple myeloma; spontaneous aqueous hydrolysis + partial renal clearance; zwitterionic amino-acid scaffold avoids UGT1A6 trap.",
    },
    {
        "id": "gemcitabine",
        "name": "Gemcitabine",
        "category": "oncology",
        "pubchem_cid": 60750,
        "formula": "C9H11F2N3O4",
        "smiles": "C1=CN(C(=O)N=C1N)C2C(C(C(O2)CO)O)(F)F",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "Cytidine-deaminase-cleared nucleoside radiosensitizer for feline oral squamous cell carcinoma (OSCC); bypasses DPYD/5-FU fluoroacetate pathway AND UGT1A6/CYP2C traps (renal dFdU clearance in CKD).",
    },
    # --- High-Frequency Clinical Feline Drugs (12) ---
    {
        "id": "budesonide",
        "name": "Budesonide",
        "category": "clinical_gi_resp",
        "pubchem_cid": 5281004,
        "formula": "C25H34O6",
        "smiles": "CCCC1OC2CC3C4CCC5=CC(=O)C=CC5(C4C(CC3(C2(O1)C(=O)CO)C)O)C",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "Locally acting glucocorticoid for feline IBD & asthma; 0 phenolic OH / 0 Tier-1 pro-metabolite traps; high first-pass hepatic CYP3A inactivation minimizes systemic HPA suppression.",
    },
    {
        "id": "capromorelin",
        "name": "Capromorelin (Elura)",
        "category": "clinical_ckd_appetite",
        "pubchem_cid": 216208,
        "formula": "C28H35N5O4",
        "smiles": "CC(C)(C(=O)NC(COCC1=CC=CC=C1)C(=O)N2CCC3=NN(C(=O)C3(C2)CC4=CC=CC=C4)C)N",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "FDA-approved ghrelin-receptor agonist for feline CKD weight loss (Elura); 0 phenolic OH / 0 Tier-1 pro-metabolite traps (Tier 2 phenyl watch only); CYP3A4/5 hepatic clearance avoids CKD GFR/OAT1 trapping (note transient glycemic elevation in diabetic cats).",
    },
    {
        "id": "doxycycline",
        "name": "Doxycycline",
        "category": "clinical_antiinfective",
        "pubchem_cid": 54671203,
        "formula": "C22H24N2O8",
        "smiles": "CC1C2C(C3C(C(=O)C(=C(C3(C(=O)C2=C(C4=C1C=CC=C4O)O)O)O)C(=O)N)N(C)C)O",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "First-line feline URI/Mycoplasma/hemotropic tetracycline; carries phenolic OH (flags UGT1A6 structurally), yet cleared largely UNCHANGED via non-metabolic GI chelation/biliary excretion — clean example of non-conjugative bypass (physical esophageal stricture risk requires water chase in cats).",
    },
    {
        "id": "clavulanic_acid",
        "name": "Clavulanic acid (Clavamox partner)",
        "category": "clinical_antiinfective",
        "pubchem_cid": 5280980,
        "formula": "C8H9NO5",
        "smiles": "C1C2N(C1=O)C(C(=CCO)O2)C(=O)O",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "Beta-lactamase inhibitor paired with amoxicillin; aliphatic carboxylate cleared via hydrolysis + renal filtration (no planar phenol or aryl-COOH trap).",
    },
    {
        "id": "buprenorphine",
        "name": "Buprenorphine (Simbadol / Zorbium)",
        "category": "clinical_analgesic",
        "pubchem_cid": 644073,
        "formula": "C29H41NO4",
        "smiles": "CC(C)(C)C(C)(C1CC23CCC1(C4C25CCN(C3CC6=C5C(=C(C=C6)O)O4)CC7CC7)OC)O",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "Cornerstone feline opioid analgesic; carries FREE phenolic OH (triggers UGT1A6 alert) -> cats form minimal buprenorphine-3-glucuronide vs humans/dogs, relying instead on CYP3A N-dealkylation, biliary excretion, and intact feline sulfation (SULT1A1/E1), contributing to prolonged feline analgesia.",
    },
    {
        "id": "butorphanol",
        "name": "Butorphanol",
        "category": "clinical_analgesic",
        "pubchem_cid": 5361092,
        "formula": "C21H29NO2",
        "smiles": "C1CCC2(C3CC4=C(C2(C1)CCN3CC5CCC5)C=C(C=C4)O)O",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "Kappa-agonist/mu-antagonist feline sedative-analgesic; carries FREE phenolic OH (UGT1A6 alert), cleared in cats via hydroxylation/N-dealkylation and high-capacity feline sulfation.",
    },
    {
        "id": "fluconazole",
        "name": "Fluconazole",
        "category": "clinical_antifungal",
        "pubchem_cid": 3365,
        "formula": "C13H12F2N6O",
        "smiles": "C1=CC(=C(C=C1F)F)C(CN2C=NC=N2)(CN3C=NC=N3)O",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "First-line feline cryptococcosis triazole; 0 phenolic OH / 0 pro-metabolite traps; ~80% excreted unchanged renally -> directly requires IRIS Stage 2-4 CKD dose interval extension.",
    },
    {
        "id": "itraconazole",
        "name": "Itraconazole (Itrafungol)",
        "category": "clinical_antifungal",
        "pubchem_cid": 55283,
        "formula": "C35H38Cl2N8O4",
        "smiles": "CCC(C)N1C(=O)N(C=N1)C2=CC=C(C=C2)N3CCN(CC3)C4=CC=C(C=C4)OCC5COC(O5)(CN6C=NC=N6)C7=C(C=C(C=C7)Cl)Cl",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "FDA-approved feline dermatophytosis antifungal; 0 phenolic OH / 0 Tier-1 pro-metabolite traps; hepatic CYP3A4 clearance & potent CYP3A/P-gp inhibitor (major DDI hazard with cyclosporine, sirolimus/Felycin-CA1, amlodipine, apixaban).",
    },
    {
        "id": "sildenafil",
        "name": "Sildenafil",
        "category": "clinical_cardiopulm",
        "pubchem_cid": 135398744,
        "formula": "C22H30N6O4S",
        "smiles": "CCCC1=NN(C2=C1N=C(NC2=O)C3=C(C=CC(=C3)S(=O)(=O)N4CCN(CC4)C)OCC)C",
        "human_cyp2c_role": "minor_cyp2c9",
        "feline_v3c_clinical_note": "PDE5 inhibitor for feline pulmonary hypertension; parent scores LOW risk, yet Tier 1 aryl_O_deethylation unmasks a UGT1A6 phenol (C20H26N6O4S) while primary human clearance is CYP3A4 > CYP2C9 N-demethylation.",
    },
    {
        "id": "prazosin",
        "name": "Prazosin",
        "category": "clinical_urology_fic",
        "pubchem_cid": 4893,
        "formula": "C19H21N5O4",
        "smiles": "COC1=C(C=C2C(=C1)C(=NC(=N2)N3CCN(CC3)C(=O)C4=CC=CO4)N)OC",
        "human_cyp2c_role": "none",
        "feline_v3c_clinical_note": "Alpha-1 antagonist widely prescribed in feline urethral obstruction/FIC; parent scores LOW risk, yet Tier 1 aryl_O_demethylation of its 6,7-dimethoxyquinazoline core unmasks 6-O- and 7-O-desmethyl phenols (UGT1A6 substrates; cats must clear via biliary/sulfation).",
    },
    {
        "id": "amitriptyline",
        "name": "Amitriptyline",
        "category": "clinical_behavioral_fic",
        "pubchem_cid": 2160,
        "formula": "C20H23N",
        "smiles": "CN(C)CCC=C1C2=CC=CC=C2CCC3=CC=CC=C31",
        "human_cyp2c_role": "major_cyp2c19_clearance",
        "feline_v3c_clinical_note": "TCA used off-label in feline FIC/behavioral disorders; human N-demethylation to nortriptyline is heavily CYP2C19-mediated -> feline CYP2C21P/CYP2C41 collapse (v3c) predicts prolonged parent exposure & anticholinergic/sedation sensitivity.",
    },
    {
        "id": "clomipramine",
        "name": "Clomipramine (Clomicalm)",
        "category": "clinical_behavioral_fic",
        "pubchem_cid": 2801,
        "formula": "C19H23ClN2",
        "smiles": "CN(C)CCCN1C2=CC=CC=C2CCC3=C1C=C(C=C3)Cl",
        "human_cyp2c_role": "major_cyp2c19_clearance",
        "feline_v3c_clinical_note": "TCA used in feline urine-marking/anxiety; human demethylation to desmethylclomipramine relies on CYP2C19/CYP3A4 -> feline CYP2C21P/CYP2C41 collapse (v3c) warrants cautious titration & cardiac/anticholinergic monitoring.",
    },
]


def run_expansion_screen(out_path: Path | None = None) -> dict:
    # Verify zero overlap against v0 and v1 datasets
    v0 = json.loads((BASE / "data" / "feline-drug-structures-and-controls.json").read_text(encoding="utf-8"))
    v1 = json.loads((BASE / "data" / "feline-vet-otc-screening-panel.json").read_text(encoding="utf-8"))
    v0_ids = {c["id"] for c in v0["ground_truth_compounds"] + v0["repurposing_candidates"]}
    v1_ids = {c["id"] for c in v1["screening_compounds"]}
    exp_ids = {c["id"] for c in EXPANSION_PANEL}
    overlap = exp_ids & (v0_ids | v1_ids)
    if overlap:
        raise ValueError(f"Expansion panel overlaps existing v0/v1 IDs: {overlap}")

    engine = FelinePharmacologyEngine()
    records = []
    tier1_hidden = []
    parent_high_risk = []
    cyp2c_watch = []
    capecitabine_5fu_flag = False

    for c in EXPANSION_PANEL:
        mol = parse_smiles(c["smiles"])
        calc_f = mol.hill_formula()
        if calc_f != c["formula"]:
            raise ValueError(f"Formula mismatch for {c['id']}: got {calc_f}, expected {c['formula']}")

        scored = engine.score_smiles(c["smiles"], name=c["name"], check_metabolites=True)
        pm = scored["phase1_prometabolite_audit"]
        pred = scored["predictions"]
        parent_tier = pred["parent_only_risk_tier"]
        parent_flags = pred["parent_only_triggered_flags"]

        # Append v3c mechanistic annotations (CYP2C21P/CYP2C41 collapse, structural CES1->5-FU->DPYD, methotrexate OAT1/ABCG2)
        v3c_flags = []
        if c["human_cyp2c_role"] != "none":
            v3c_flags.append(f"v3c_feline_CYP2C_collapse ({c['human_cyp2c_role']})")
            cyp2c_watch.append(c["id"])
        if "CES1_5FU_DPYD_fluoroacetate_prodrug_hazard_v3" in parent_flags:
            v3c_flags.append("v3c_CES1_5FU_DPYD_intact_fluoroacetate_CONTRAINDICATED")
            capecitabine_5fu_flag = True
        if c["id"] == "methotrexate":
            v3c_flags.append("v3c_sole_OAT1_anion_plus_ABCG2_CKD_myelotoxicity_hazard")
        if c["id"] == "itraconazole":
            v3c_flags.append("v3c_strong_CYP3A_Pgp_DDI_inhibitor")

        if parent_tier.startswith("HIGH_RISK"):
            parent_high_risk.append(c["id"])
        if pm["parent_scored_non_high_risk_but_tier1_metabolite_unmasks_trap"]:
            tier1_hidden.append(c["id"])

        records.append({
            "id": c["id"],
            "name": c["name"],
            "category": c["category"],
            "pubchem_cid": c["pubchem_cid"],
            "formula": calc_f,
            "mw": round(mol.molar_mass(), 2),
            "smiles": c["smiles"],
            "parent_risk_tier": parent_tier,
            "parent_triggered_flags": parent_flags,
            "combined_risk_tier_with_phase1": pred["risk_tier"],
            "combined_triggered_flags_with_phase1": pred["triggered_pathway_flags"],
            "likely_renal_clearance_ckd_adjust_flag": pred["likely_renal_clearance_ckd_adjust_flag"],
            "n_phenolic_oh": scored["descriptors"]["n_phenolic_oh"],
            "tier1_hidden_prometabolite_blindspot": pm["parent_scored_non_high_risk_but_tier1_metabolite_unmasks_trap"],
            "tier1_unmasked_metabolites": [
                {
                    "reaction": m["reaction"],
                    "formula": m["metabolite_formula"],
                    "newly_unmasked_flags": m["newly_unmasked_flags"],
                }
                for m in pm["tier1_unmasked_metabolites"]
            ],
            "n_tier2_para_hydroxylation_watches": pm["n_tier2_para_hydroxylation_watches"],
            "v3c_mechanistic_flags": v3c_flags,
            "feline_v3c_clinical_note": c["feline_v3c_clinical_note"],
        })

    doc = {
        "metadata": {
            "description": "Project 1 v3d/v1.2.1: 24-Compound Feline Oncology & High-Frequency Clinical Therapeutics Expansion Panel (PubChem-Verified)",
            "created": "2026-12-19",
            "version": "1.2.1",
            "script": "scripts/feline_oncology_clinical_expansion.py",
            "n_compounds": len(records),
            "n_oncology": sum(1 for r in records if r["category"] == "oncology"),
            "n_clinical": sum(1 for r in records if r["category"] != "oncology"),
            "zero_overlap_with_v0_v1": True,
            "summary_counts": {
                "parent_high_risk_alerts": len(parent_high_risk),
                "tier1_hidden_prometabolite_blindspots": len(tier1_hidden),
                "v3c_cyp2c_collapse_watches": len(cyp2c_watch),
                "capecitabine_5fu_prodrug_flag": capecitabine_5fu_flag,
            },
        },
        "headline_alert_groups": {
            "parent_high_risk_ids": parent_high_risk,
            "tier1_hidden_prometabolite_blindspot_ids": tier1_hidden,
            "v3c_cyp2c_collapse_watch_ids": cyp2c_watch,
        },
        "compounds": records,
    }
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(doc, indent=2), encoding="utf-8")
    return doc


def selftest() -> int:
    print("=== SELFTEST (feline_oncology_clinical_expansion.py) ===")
    errors = []

    def check(label: str, cond: bool, detail: str = ""):
        if not cond:
            errors.append(f"{label}: {detail}")
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))
        else:
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))

    bad_f = [(c["id"], parse_smiles(c["smiles"]).hill_formula(), c["formula"]) for c in EXPANSION_PANEL if parse_smiles(c["smiles"]).hill_formula() != c["formula"]]
    check("1. All 24 PubChem oncology/clinical SMILES parse cleanly and match exact IUPAC Hill formulas", len(bad_f) == 0, str(bad_f))

    v0 = json.loads((BASE / "data" / "feline-drug-structures-and-controls.json").read_text(encoding="utf-8"))
    v1 = json.loads((BASE / "data" / "feline-vet-otc-screening-panel.json").read_text(encoding="utf-8"))
    existing_ids = {c["id"] for c in v0["ground_truth_compounds"] + v0["repurposing_candidates"] + v1["screening_compounds"]}
    overlap = {c["id"] for c in EXPANSION_PANEL} & existing_ids
    check("2. Zero ID overlap between 24-compound v3d expansion panel and existing 117 v0/v1 compounds", len(overlap) == 0, str(overlap))

    # Execute live build (ensures --selftest tests live chemistry & CLI code rather than only reading saved JSON)
    live = run_expansion_screen(out_path=None)
    by_id = {r["id"]: r for r in live["compounds"]}

    check("3. Live screen produces exact 24 compounds (12 oncology + 12 clinical) & matches saved JSON on disk",
          live["metadata"]["n_compounds"] == 24
          and live["metadata"]["n_oncology"] == 12
          and DEFAULT_OUT.exists()
          and json.loads(DEFAULT_OUT.read_text(encoding="utf-8"))["compounds"] == live["compounds"])

    check(
        "4. Phenolic oncology & opioid agents (doxorubicin, mitoxantrone, etoposide, buprenorphine, butorphanol) trigger UGT1A6 phenolic alert",
        all("UGT1A6_planar_or_polyphenol" in by_id[k]["parent_triggered_flags"] for k in ("doxorubicin", "mitoxantrone", "etoposide", "buprenorphine", "butorphanol")),
    )

    expected_met_formulas = {
        "doxorubicin": "C26H27NO11",
        "vincristine": "C45H54N4O10",
        "vinblastine": "C45H56N4O9",
        "etoposide": "C28H30O13",
        "sildenafil": "C20H26N6O4S",
        "prazosin": "C18H19N5O4",
    }
    met_ok = all(
        any(m["formula"] == exp_f for m in by_id[cid]["tier1_unmasked_metabolites"])
        for cid, exp_f in expected_met_formulas.items()
    )
    check(
        "5. All 6 Kekule Phase I metabolites match exact closed-shell stoichiometric formulas (zero H-stripping radicals)",
        met_ok,
        str({cid: [m["formula"] for m in by_id[cid]["tier1_unmasked_metabolites"]] for cid in expected_met_formulas}),
    )

    check(
        "6. Hidden Tier 1 pro-metabolite blindspots caught & escalated on sildenafil (C20H26N6O4S) & prazosin (C18H19N5O4)",
        by_id["sildenafil"]["tier1_hidden_prometabolite_blindspot"] is True
        and by_id["prazosin"]["tier1_hidden_prometabolite_blindspot"] is True
        and by_id["sildenafil"]["combined_risk_tier_with_phase1"] != "LOW_FELINE_CONJUGATION_DEFICIENCY_RISK"
        and by_id["prazosin"]["combined_risk_tier_with_phase1"] != "LOW_FELINE_CONJUGATION_DEFICIENCY_RISK",
    )

    check(
        "7. Capecitabine triggers structural CES1->5-FU->DPYD HIGH_RISK in parent screener & CYP2C watches resolve",
        "CES1_5FU_DPYD_fluoroacetate_prodrug_hazard_v3" in by_id["capecitabine"]["parent_triggered_flags"]
        and by_id["capecitabine"]["parent_risk_tier"].startswith("HIGH_RISK")
        and all(k in live["headline_alert_groups"]["v3c_cyp2c_collapse_watch_ids"] for k in ("amitriptyline", "clomipramine", "cyclophosphamide", "sildenafil")),
    )

    check(
        "8. Clean non-phenolic/non-CYP2C clinical controls (budesonide, capromorelin, fluconazole, gemcitabine) avoid parent HIGH_RISK & Tier 1 blindspots",
        all((not by_id[k]["parent_risk_tier"].startswith("HIGH_RISK")) and (not by_id[k]["tier1_hidden_prometabolite_blindspot"]) for k in ("budesonide", "capromorelin", "fluconazole", "gemcitabine"))
        and by_id["vincristine"]["likely_renal_clearance_ckd_adjust_flag"] is False
        and by_id["fluconazole"]["likely_renal_clearance_ckd_adjust_flag"] is True
        and by_id["methotrexate"]["likely_renal_clearance_ckd_adjust_flag"] is True,
    )

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    print("\nSELFTEST PASSED (8/8)")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Project 1 v3d: 24-Compound Feline Oncology & Clinical Expansion Panel")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    doc = run_expansion_screen(args.out)
    print(f"[OK] Wrote {args.out} | n={doc['metadata']['n_compounds']}, summary={doc['metadata']['summary_counts']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
