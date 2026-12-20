#!/usr/bin/env python3
"""
Project 1b v2b — Comorbid Feline Cardiorenal Syndrome (HCM/CHF + IRIS Stage 2-4 CKD) PBPK Module.

Couples the hemodynamic physiology of feline hypertrophic cardiomyopathy / congestive heart
failure (reduced cardiac output, hepatic blood flow Q_H, renal blood flow Q_R, and hepatic
congestion) with the empirical GSE303653 feline CKD charge-selective tubular secretion profile
(OAT1 sole-anion bottleneck vs. OCT2 x MATE2 cation axis) and the v3c Fca126 hepatic CYP2C
collapse (CYP2C21P pseudogenization + non-productive CYP2C41 splicing) to simulate 8 key
feline cardiorenal drugs across 6 clinical states:

  1. healthy_cat                  (CO 100%, GFR 2.50, OAT1 1.00, OCT2xMATE2 1.00)
  2. subclinical_hcm_b1           (ACVIM Stage B1/B2 HCM: CO 95%, GFR 2.20)
  3. chf_stage_c_normal_kidney    (ACVIM Stage C CHF alone: CO 65%, Q_H 68%, Q_R 68%, GFR 1.70)
  4. cardiorenal_chf_ckd_stage2   (Stage C CHF + IRIS Stage 2 CKD: CO 65%, GFR 1.10, OAT1 0.58, OCT2xMATE2 0.88)
  5. cardiorenal_chf_ckd_stage3   (Stage C CHF + IRIS Stage 3 CKD: CO 60%, GFR 0.60, OAT1 0.30, OCT2xMATE2 0.72)
  6. cardiorenal_chf_ckd_stage4   (Stage D CHF + IRIS Stage 4 CKD: CO 52%, GFR 0.30, OAT1 0.12, OCT2xMATE2 0.35)

Head-to-head clinical contrasts simulated (with <1e-9 mass-balance verification)
-------------------------------------------------------------------------------
  - Myosin inhibitors:       Mavacamten (CYP2C19/2C9 collapse) vs. Aficamten (non-CYP2C)
  - Loop diuretics:          Furosemide (sole-OAT1 luminal delivery collapse) vs. Torsemide
  - Oral anticoagulants:     Rivaroxaban vs. Apixaban (FATE thromboprophylaxis in CKD)
  - Beta-blocker cation:     Atenolol (OCT2 x MATE2 charge-selective buffering vs. uniform CKD)
  - Disease-modifying mTOR:  Sirolimus (Felycin-CA1; hepatobiliary, GFR-independent)

Usage:
    python scripts/feline_cardiorenal_pbpk.py --selftest
    python scripts/feline_cardiorenal_pbpk.py --out data/feline-cardiorenal-pbpk.json
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import math
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from feline_ckd_pbpk import uremic_adjusted_fu
from feline_metabolic_classifier import parse_smiles
from feline_pbpk_scaffold import (
    DrugPBPKParams,
    FELINE_PHYSIOLOGY,
    SpeciesPhysiology,
    estimate_tissue_kps,
    ivive_microsomal_to_whole_liver_L_h_kg,
    species_bp_ratio,
)

BASE = SCRIPT_DIR.parent
DEFAULT_OUT = BASE / "data" / "feline-cardiorenal-pbpk.json"


@dataclass(frozen=True)
class CardiorenalState:
    state_id: str
    label: str
    acvim_hcm_stage: str
    iris_ckd_stage: str
    cardiac_output_factor: float     # Fraction of healthy CO (affects Q_liver, Q_rapid, Q_slow)
    q_liver_factor: float            # Hepatic blood flow multiplier (portal + arterial congestion)
    q_kidney_L_h_kg: float           # Renal blood flow (L/h/kg; healthy cat = 1.50)
    gfr_mL_min_kg: float             # Glomerular filtration rate (mL/min/kg; healthy cat = 2.50)
    hematocrit: float
    oat1_anion_factor: float         # Empirical GSE303653 sole-OAT1 anion secretion scalar
    oct2_mate2_cation_factor: float  # Empirical GSE303653 OCT2 x MATE2 cation secretion scalar
    uremic_toxin_fold: float         # Indoxyl sulfate / p-cresol sulfate fold vs healthy
    hepatic_cyp_congestion_factor: float  # Combined CHF congestion + uremic suppression of hepatic CYP
    biliary_efflux_factor: float     # Less sensitive hepatobiliary / P-gp efflux scalar


CARDIORENAL_STATES: list[CardiorenalState] = [
    CardiorenalState(
        state_id="healthy_cat",
        label="Healthy adult cat (no HCM, no CKD)",
        acvim_hcm_stage="Normal",
        iris_ckd_stage="Non-CKD",
        cardiac_output_factor=1.00,
        q_liver_factor=1.00,
        q_kidney_L_h_kg=1.50,
        gfr_mL_min_kg=2.50,
        hematocrit=0.37,
        oat1_anion_factor=1.00,
        oct2_mate2_cation_factor=1.00,
        uremic_toxin_fold=1.0,
        hepatic_cyp_congestion_factor=1.00,
        biliary_efflux_factor=1.00,
    ),
    CardiorenalState(
        state_id="subclinical_hcm_b1",
        label="Subclinical feline HCM (ACVIM Stage B1/B2, normal kidney)",
        acvim_hcm_stage="Stage B1/B2",
        iris_ckd_stage="Non-CKD",
        cardiac_output_factor=0.95,
        q_liver_factor=0.95,
        q_kidney_L_h_kg=1.35,
        gfr_mL_min_kg=2.20,
        hematocrit=0.36,
        oat1_anion_factor=0.90,
        oct2_mate2_cation_factor=0.95,
        uremic_toxin_fold=1.1,
        hepatic_cyp_congestion_factor=0.95,
        biliary_efflux_factor=0.97,
    ),
    CardiorenalState(
        state_id="chf_stage_c_normal_kidney",
        label="Feline HCM with CHF (ACVIM Stage C, non-azotemic)",
        acvim_hcm_stage="Stage C (CHF)",
        iris_ckd_stage="Non-CKD",
        cardiac_output_factor=0.65,
        q_liver_factor=0.68,
        q_kidney_L_h_kg=1.02,
        gfr_mL_min_kg=1.70,
        hematocrit=0.35,
        oat1_anion_factor=0.85,
        oct2_mate2_cation_factor=0.90,
        uremic_toxin_fold=1.4,
        hepatic_cyp_congestion_factor=0.82,
        biliary_efflux_factor=0.88,
    ),
    CardiorenalState(
        state_id="cardiorenal_chf_ckd_stage2",
        label="Comorbid Cardiorenal Syndrome (Stage C CHF + IRIS Stage 2 CKD)",
        acvim_hcm_stage="Stage C (CHF)",
        iris_ckd_stage="IRIS Stage 2",
        cardiac_output_factor=0.65,
        q_liver_factor=0.65,
        q_kidney_L_h_kg=0.78,
        gfr_mL_min_kg=1.10,
        hematocrit=0.32,
        oat1_anion_factor=0.58,
        oct2_mate2_cation_factor=0.88,
        uremic_toxin_fold=2.5,
        hepatic_cyp_congestion_factor=0.68,
        biliary_efflux_factor=0.82,
    ),
    CardiorenalState(
        state_id="cardiorenal_chf_ckd_stage3",
        label="Comorbid Cardiorenal Syndrome (Stage C CHF + IRIS Stage 3 CKD)",
        acvim_hcm_stage="Stage C (CHF)",
        iris_ckd_stage="IRIS Stage 3",
        cardiac_output_factor=0.60,
        q_liver_factor=0.60,
        q_kidney_L_h_kg=0.57,
        gfr_mL_min_kg=0.60,
        hematocrit=0.27,
        oat1_anion_factor=0.30,
        oct2_mate2_cation_factor=0.72,  # Empirical GSE303653 OCT2 1.48x rise x MATE2 0.48x drop
        uremic_toxin_fold=5.5,
        hepatic_cyp_congestion_factor=0.56,
        biliary_efflux_factor=0.76,
    ),
    CardiorenalState(
        state_id="cardiorenal_chf_ckd_stage4",
        label="Refractory Cardiorenal Syndrome (Stage D CHF + IRIS Stage 4 CKD)",
        acvim_hcm_stage="Stage D (Refractory CHF)",
        iris_ckd_stage="IRIS Stage 4",
        cardiac_output_factor=0.52,
        q_liver_factor=0.52,
        q_kidney_L_h_kg=0.38,
        gfr_mL_min_kg=0.30,
        hematocrit=0.22,
        oat1_anion_factor=0.12,
        oct2_mate2_cation_factor=0.35,
        uremic_toxin_fold=11.0,
        hepatic_cyp_congestion_factor=0.45,
        biliary_efflux_factor=0.68,
    ),
]

STATE_MAP = {s.state_id: s for s in CARDIORENAL_STATES}

# Feline CYP2C functional activity multiplier from Project 1 v3c (CYP2C21P pseudogene + CYP2C41 v2/v3 splicing; Ono et al. 2019)
FELINE_CYP2C_COLLAPSE_FACTOR = 0.15


@dataclass(frozen=True)
class CardiorenalDrug:
    drug_id: str
    name: str
    drug_class: str
    smiles: str
    expected_formula: str
    dose_mg_kg: float
    dosing_interval_h: float
    base: DrugPBPKParams
    fm_cyp2c: float = 0.0                # Fraction of hepatic CYP CL dependent on CYP2C (hit by feline CYP2C collapse)
    cl_oat1_sec_L_h_kg: float = 0.0      # Unbound renal OAT1 organic-anion active secretion (L/h/kg)
    cl_oct2_mate2_sec_L_h_kg: float = 0.0  # Unbound renal OCT2 x MATE2 organic-cation active secretion (L/h/kg)
    cl_biliary_L_h_kg: float = 0.0       # Unbound hepatobiliary / P-gp / non-UGT1A6 clearance (L/h/kg)
    uremic_albumin_alpha: float = 0.0    # Competitive uremic albumin displacement coefficient
    track_luminal_delivery: bool = False  # True for loop diuretics whose PD site is the luminal thick ascending limb
    clinical_note: str = ""


CARDIORENAL_DRUGS: list[CardiorenalDrug] = [
    CardiorenalDrug(
        drug_id="mavacamten",
        name="Mavacamten (Camzyos)",
        drug_class="Cardiac myosin inhibitor (CYP2C19/2C9-cleared)",
        smiles="CC(C)N1C(=O)NC(=CC1=O)N[C@@H](C)c2ccccc2",
        expected_formula="C15H19N3O2",
        dose_mg_kg=0.15,
        dosing_interval_h=24.0,
        base=DrugPBPKParams(
            name="Mavacamten",
            mw=273.33,
            logd_74=2.3,
            fu_plasma=0.03,
            kp_rbc_plasma=0.90,
            fa=0.85,
            ka_h=1.2,
            f_renal_reabs=0.97,
            clint_mic_cyp_uL_min_mg=6.5,   # Low-CL human CYP2C19 (~74%) + CYP3A4 (~18%) + CYP2C9 (~8%)
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=0.0,
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
        ),
        fm_cyp2c=0.82,
        cl_biliary_L_h_kg=0.004,
        uremic_albumin_alpha=0.05,
        clinical_note="Human CL ~82% CYP2C19/2C9; feline CYP2C21P pseudogenization + CYP2C41 non-productive splicing (v3c) drives extreme slow elimination and systolic-dysfunction accumulation hazard.",
    ),
    CardiorenalDrug(
        drug_id="aficamten",
        name="Aficamten (next-gen myosin inhibitor)",
        drug_class="Cardiac myosin inhibitor (non-CYP2C multi-pathway)",
        smiles="CCC1=NC(=NO1)C2=CC3=C(C=C2)[C@@H](CC3)NC(=O)C4=CN(N=C4)C",
        expected_formula="C18H19N5O2",
        dose_mg_kg=0.15,
        dosing_interval_h=24.0,
        base=DrugPBPKParams(
            name="Aficamten",
            mw=337.38,
            logd_74=2.5,
            fu_plasma=0.10,
            kp_rbc_plasma=0.90,
            fa=0.85,
            ka_h=1.4,
            f_renal_reabs=0.95,
            clint_mic_cyp_uL_min_mg=8.0,   # Multi-CYP (CYP2D6/3A4/2C9 minor) -> avoids feline CYP2C collapse
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=0.0,
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
        ),
        fm_cyp2c=0.10,
        cl_biliary_L_h_kg=0.03,
        uremic_albumin_alpha=0.04,
        clinical_note="Avoids CYP2C19 bottleneck and carries 0 Tier-1/Tier-2 pro-metabolite traps (v3b), maintaining manageable half-life and predictable exposure across CHF+CKD.",
    ),
    CardiorenalDrug(
        drug_id="furosemide",
        name="Furosemide (Lasix)",
        drug_class="Loop diuretic (sole-OAT1 organic anion)",
        smiles="NS(=O)(=O)c1cc(C(=O)O)c(NCc2ccco2)cc1Cl",
        expected_formula="C12H11ClN2O5S",
        dose_mg_kg=2.0,
        dosing_interval_h=12.0,
        base=DrugPBPKParams(
            name="Furosemide",
            mw=330.74,
            logd_74=-0.8,
            fu_plasma=0.04,
            kp_rbc_plasma=0.15,
            fa=0.60,
            ka_h=1.5,
            f_renal_reabs=0.05,
            clint_mic_cyp_uL_min_mg=0.8,
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=4.0,  # Minor feline acyl glucuronidation (impaired)
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
        ),
        cl_oat1_sec_L_h_kg=4.2,             # Dominant basolateral OAT1 tubular secretion into loop lumen!
        cl_biliary_L_h_kg=0.04,
        uremic_albumin_alpha=0.14,          # Strong Sudlow-site-II uremic displacement
        track_luminal_delivery=True,
        clinical_note="Must enter proximal tubule lumen via OAT1 (since feline OAT3 is silent, FC-01) to inhibit NKCC2; Stage 3/4 CKD OAT1 collapse slashes luminal delivery -> diuretic resistance.",
    ),
    CardiorenalDrug(
        drug_id="torsemide",
        name="Torsemide (Torasemide)",
        drug_class="Loop diuretic (hepatic-dominant + OAT1 luminal delivery)",
        smiles="Cc1cccc(Nc2ccncc2S(=O)(=O)NC(=O)NC(C)C)c1",
        expected_formula="C16H20N4O3S",
        dose_mg_kg=0.2,
        dosing_interval_h=24.0,
        base=DrugPBPKParams(
            name="Torsemide",
            mw=348.42,
            logd_74=1.1,
            fu_plasma=0.02,
            kp_rbc_plasma=0.15,
            fa=0.85,
            ka_h=1.8,
            f_renal_reabs=0.20,
            clint_mic_cyp_uL_min_mg=22.0,   # Predominantly hepatic CYP clearance (~75%), partially CYP2C
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=0.0,
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
        ),
        fm_cyp2c=0.45,
        cl_oat1_sec_L_h_kg=1.8,             # Higher potency (~10x) & higher bioavailability preserve more luminal NKCC2 exposure
        cl_biliary_L_h_kg=0.06,
        uremic_albumin_alpha=0.12,
        track_luminal_delivery=True,
        clinical_note="Higher oral bioavailability (85%) and potency sustain luminal delivery better than furosemide in CHF+CKD, but partial CYP2C/hepatic dependence increases systemic exposure in congested CHF.",
    ),
    CardiorenalDrug(
        drug_id="rivaroxaban",
        name="Rivaroxaban (Xarelto)",
        drug_class="Factor Xa inhibitor (mixed renal efflux + CYP3A/2J2)",
        smiles="O=C(NC[C@H]1CN(c2ccc(N3CCOCC3=O)cc2)C(=O)O1)c4ccc(Cl)s4",
        expected_formula="C19H18ClN3O5S",
        dose_mg_kg=0.5,
        dosing_interval_h=24.0,
        base=DrugPBPKParams(
            name="Rivaroxaban",
            mw=435.88,
            logd_74=1.7,
            fu_plasma=0.08,
            kp_rbc_plasma=0.65,
            fa=0.80,
            ka_h=1.3,
            f_renal_reabs=0.10,
            clint_mic_cyp_uL_min_mg=14.0,   # CYP3A4/2J2 + hydrolysis
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=0.0,
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
        ),
        cl_oat1_sec_L_h_kg=0.90,            # ~36% active renal P-gp/OAT-like secretion sensitive to tubular decline
        cl_biliary_L_h_kg=0.04,
        uremic_albumin_alpha=0.06,
        clinical_note="Combined renal active secretion (~36%) + hepatic CYP3A/2J2 clearance yields steep exposure rise in comorbid CHF + Stage 3/4 CKD (bleeding watch).",
    ),
    CardiorenalDrug(
        drug_id="apixaban",
        name="Apixaban (Eliquis)",
        drug_class="Factor Xa inhibitor (CYP3A/biliary + SULT1A1; minor renal)",
        smiles="COc1ccc(-n2nc(C(N)=O)c3c2C(=O)N(c2ccc(N4CCCCC4=O)cc2)CC3)cc1",
        expected_formula="C25H25N5O4",
        dose_mg_kg=0.25,
        dosing_interval_h=12.0,
        base=DrugPBPKParams(
            name="Apixaban",
            mw=459.50,
            logd_74=2.2,
            fu_plasma=0.13,
            kp_rbc_plasma=0.70,
            fa=0.70,
            ka_h=1.1,
            f_renal_reabs=0.35,
            clint_mic_cyp_uL_min_mg=11.0,   # CYP3A4 + biliary + O-demethylation -> SULT1A1 sulfate
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=0.0,
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
        ),
        cl_oat1_sec_L_h_kg=0.25,            # Lower renal reliance (~25%) than rivaroxaban
        cl_biliary_L_h_kg=0.09,             # Higher fecal/biliary direct excretion
        uremic_albumin_alpha=0.05,
        clinical_note="Lower renal clearance share buffers Stage 3/4 CKD exposure vs. rivaroxaban; monitor high-dose O-demethyl apixaban sulfation saturation (v3b).",
    ),
    CardiorenalDrug(
        drug_id="atenolol",
        name="Atenolol",
        drug_class="Beta-1 blocker (hydrophilic OCT2 x MATE2 organic cation)",
        smiles="CC(C)NCC(O)COc1ccc(CC(N)=O)cc1",
        expected_formula="C14H22N2O3",
        dose_mg_kg=1.5,
        dosing_interval_h=12.0,
        base=DrugPBPKParams(
            name="Atenolol",
            mw=266.34,
            logd_74=-1.8,
            fu_plasma=0.95,
            kp_rbc_plasma=1.05,
            fa=0.65,
            ka_h=0.9,
            f_renal_reabs=0.05,
            clint_mic_cyp_uL_min_mg=0.5,    # <10% hepatic
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=0.0,
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
        ),
        cl_oct2_mate2_sec_L_h_kg=0.22,      # Active renal cation secretion buffered by GSE303653 OCT2 1.48x rise!
        cl_biliary_L_h_kg=0.01,
        uremic_albumin_alpha=0.0,
        clinical_note="Charge-selective OCT2 x MATE2 buffering (FC-01) moderates Stage 3 accumulation compared to naive OAT1/GFR scaling, yet Stage 3/4 still requires ~50% dose reduction to prevent bradycardia.",
    ),
    CardiorenalDrug(
        drug_id="sirolimus",
        name="Sirolimus (Felycin-CA1 / delayed-release rapamycin)",
        drug_class="mTORC1 inhibitor (hepatobiliary CYP3A4/P-gp, GFR-independent)",
        smiles="CO[C@@H]1C[C@H](C[C@@H](C)[C@@H]2CC(=O)[C@H](C)/C=C(\\C)[C@@H](O)[C@@H](OC)C(=O)[C@H](C)C[C@H](C)/C=C\\C=C\\C=C(/C)[C@@H](C[C@@H]3CC[C@@H](C)[C@@](O)(O3)C(=O)C(=O)N3CCCC[C@H]3C(=O)O2)OC)CC[C@H]1O",
        expected_formula="C51H79NO13",
        dose_mg_kg=0.30,
        dosing_interval_h=168.0,            # Weekly dosing (Felycin-CA1 label!)
        base=DrugPBPKParams(
            name="Sirolimus",
            mw=914.17,
            logd_74=4.3,
            fu_plasma=0.08,
            kp_rbc_plasma=30.0,             # Extensive RBC FKBP12 partitioning -> high BP ratio
            fa=0.20,
            ka_h=0.6,
            f_renal_reabs=0.98,
            clint_mic_cyp_uL_min_mg=18.0,   # CYP3A + intestinal/hepatic P-gp biliary
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=0.0,
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
        ),
        cl_biliary_L_h_kg=0.14,             # Dominant fecal/biliary elimination (~91%)
        uremic_albumin_alpha=0.02,
        clinical_note="GFR-independent hepatobiliary clearance + uniformly preserved MTOR/FKBP1A across all 5 cardiac lineages (v2a) -> cleanest cardiorenal PK profile (modest CHF congestion rise only).",
    ),
]


def build_cardiorenal_physiology(state: CardiorenalState) -> SpeciesPhysiology:
    return dataclasses.replace(
        FELINE_PHYSIOLOGY,
        species=f"Felis catus ({state.state_id})",
        gfr_L_h_kg=state.gfr_mL_min_kg * 60.0 / 1000.0,
        q_liver_per_kg=FELINE_PHYSIOLOGY.q_liver_per_kg * state.q_liver_factor,
        q_kidney_per_kg=state.q_kidney_L_h_kg,
        q_adipose_per_kg=FELINE_PHYSIOLOGY.q_adipose_per_kg * state.cardiac_output_factor,
        q_rapid_per_kg=FELINE_PHYSIOLOGY.q_rapid_per_kg * state.cardiac_output_factor,
        q_slow_per_kg=FELINE_PHYSIOLOGY.q_slow_per_kg * state.cardiac_output_factor,
        hematocrit=state.hematocrit,
    )


def simulate_cardiorenal_pbpk(
    state: CardiorenalState,
    cdrug: CardiorenalDrug,
    t_end_h: float | None = None,
    override_cation_with_oat1: bool = False,
) -> dict:
    """
    10-state mass-conserving feline cardiorenal PBPK ODE solver:
      y[0..6] = A_gut, A_blood, A_liver, A_kidney, A_adipose, A_rapid, A_slow (mg)
      y[7]    = A_elim_hepatic (mg)
      y[8]    = A_elim_renal_gfr (mg)
      y[9]    = A_elim_renal_tubular_secretion (mg)
    """
    phys = build_cardiorenal_physiology(state)
    fu_eff = uremic_adjusted_fu(cdrug.base.fu_plasma, state.uremic_toxin_fold, cdrug.uremic_albumin_alpha)
    drug = dataclasses.replace(cdrug.base, fu_plasma=fu_eff)

    bw = phys.body_weight_kg
    vb = phys.v_blood_per_kg * bw
    vl = phys.v_liver_per_kg * bw
    vk = phys.v_kidney_per_kg * bw
    va = phys.v_adipose_per_kg * bw
    vr = phys.v_rapid_per_kg * bw
    vs = phys.v_slow_per_kg * bw

    ql = phys.q_liver_per_kg * bw
    qk = phys.q_kidney_per_kg * bw
    qa = phys.q_adipose_per_kg * bw
    qr = phys.q_rapid_per_kg * bw
    qs = phys.q_slow_per_kg * bw

    bp = species_bp_ratio(phys, drug)
    kps = estimate_tissue_kps(phys, drug)
    fu_b = drug.fu_plasma / bp

    # Hepatic intrinsic clearance with feline CYP2C collapse (v3c) & CHF/uremic congestion
    cl_cyp_raw = ivive_microsomal_to_whole_liver_L_h_kg(phys, drug.clint_mic_cyp_uL_min_mg)
    cyp2c_effective_frac = (1.0 - cdrug.fm_cyp2c) + cdrug.fm_cyp2c * FELINE_CYP2C_COLLAPSE_FACTOR
    cl_cyp_cat = cl_cyp_raw * cyp2c_effective_frac * state.hepatic_cyp_congestion_factor
    cl_ugt2b_cat = (
        ivive_microsomal_to_whole_liver_L_h_kg(phys, drug.clint_mic_ugt2b_uL_min_mg)
        * phys.ugt2b_acyl_aliphatic_factor
        * state.hepatic_cyp_congestion_factor
    )
    cl_bil_cat = cdrug.cl_biliary_L_h_kg * state.biliary_efflux_factor
    clint_hep_total = bw * (cl_cyp_cat + cl_ugt2b_cat + cl_bil_cat)

    # Renal clearance split cleanly into GFR filtration + charge-selective tubular secretion
    cl_gfr = phys.gfr_L_h_kg * bw * (1.0 - drug.f_renal_reabs)
    cation_scalar = state.oat1_anion_factor if override_cation_with_oat1 else state.oct2_mate2_cation_factor
    cl_tub_int = bw * (
        cdrug.cl_oat1_sec_L_h_kg * state.oat1_anion_factor
        + cdrug.cl_oct2_mate2_sec_L_h_kg * cation_scalar
    )

    dose_mg = cdrug.dose_mg_kg * bw
    absorbed_dose_mg = dose_mg * drug.fa
    unabsorbed_mg = dose_mg - absorbed_dose_mg

    y0 = np.zeros(10, dtype=np.float64)
    y0[0] = absorbed_dose_mg

    if t_end_h is None:
        t_end_h = 336.0 if cdrug.drug_id in ("mavacamten", "aficamten", "sirolimus") else 96.0
    n_pts = int(t_end_h * 4) + 1
    t_eval = np.linspace(0.0, t_end_h, n_pts)

    kp_l, kp_k, kp_a, kp_r, kp_s = kps["liver"], kps["kidney"], kps["adipose"], kps["rapid"], kps["slow"]
    ka = drug.ka_h

    def rhs(_t: float, y: np.ndarray) -> np.ndarray:
        ag, ab, al, ak, aa, ar, asw = y[0], y[1], y[2], y[3], y[4], y[5], y[6]
        cb = ab / vb
        cl_b = al / (vl * kp_l)
        ck_b = ak / (vk * kp_k)
        ca_b = aa / (va * kp_a)
        cr_b = ar / (vr * kp_r)
        cs_b = asw / (vs * kp_s)

        cu_l = max(0.0, cl_b * fu_b)
        cu_k = max(0.0, ck_b * fu_b)

        rate_abs = ka * ag
        rate_hep = clint_hep_total * cu_l
        rate_gfr = cl_gfr * cu_k
        rate_tub = cl_tub_int * cu_k

        dy = np.zeros(10, dtype=np.float64)
        dy[0] = -rate_abs
        dy[1] = (
            ql * (cl_b - cb)
            + qk * (ck_b - cb)
            + qa * (ca_b - cb)
            + qr * (cr_b - cb)
            + qs * (cs_b - cb)
        )
        dy[2] = rate_abs + ql * (cb - cl_b) - rate_hep
        dy[3] = qk * (cb - ck_b) - rate_gfr - rate_tub
        dy[4] = qa * (cb - ca_b)
        dy[5] = qr * (cb - cr_b)
        dy[6] = qs * (cb - cs_b)
        dy[7] = rate_hep
        dy[8] = rate_gfr
        dy[9] = rate_tub
        return dy

    sol = solve_ivp(rhs, (0.0, t_end_h), y0, method="Radau", t_eval=t_eval, rtol=1e-10, atol=1e-12)
    if not sol.success:
        raise RuntimeError(f"ODE failed for {cdrug.drug_id} in {state.state_id}: {sol.message}")

    # Exact mass balance error across entire trajectory
    total_mass = sol.y[:10, :].sum(axis=0)
    max_mass_err = float(np.max(np.abs(total_mass - absorbed_dose_mg)) / max(absorbed_dose_mg, 1e-12))

    c_blood = np.maximum(0.0, sol.y[1, :] / vb)
    c_plasma = c_blood / bp
    c_unbound = c_plasma * fu_eff

    auc_total = float(np.trapezoid(c_plasma, sol.t))
    auc_unbound = float(np.trapezoid(c_unbound, sol.t))
    cmax_unbound = float(np.max(c_unbound))

    # Terminal half-life & AUC_inf extrapolation from last 25% of simulation window
    i1 = int(0.75 * len(sol.t))
    i2 = len(sol.t) - 1
    c1, c2 = c_plasma[i1], c_plasma[i2]
    if c1 > 1e-12 and c2 > 1e-12 and c1 > c2:
        ke = math.log(c1 / c2) / (sol.t[i2] - sol.t[i1])
        t_half_h = math.log(2.0) / ke
        auc_inf_unbound = auc_unbound + (c_unbound[i2] / ke)
        auc_inf_total = auc_total + (c_plasma[i2] / ke)
    else:
        ke = 0.0
        t_half_h = float("nan")
        auc_inf_unbound = auc_unbound
        auc_inf_total = auc_total

    # Steady-state accumulation index R_ac = 1 / (1 - exp(-ke * tau))
    rac = (1.0 / (1.0 - math.exp(-ke * cdrug.dosing_interval_h))) if ke > 1e-9 else float("nan")

    # 12h or 24h luminal renal delivery (cumulative mg AND peak luminal excretion rate mg/h for NKCC2 threshold!)
    tau_idx = min(len(sol.t) - 1, int(round(cdrug.dosing_interval_h * 4)))
    luminal_cum = sol.y[8, :] + sol.y[9, :]
    luminal_mg_tau = float(luminal_cum[tau_idx])
    luminal_pct_dose_tau = 100.0 * luminal_mg_tau / max(absorbed_dose_mg, 1e-12)
    luminal_rate_mg_h = np.gradient(luminal_cum, sol.t)
    peak_luminal_rate_mg_h = float(np.max(luminal_rate_mg_h))

    elim_tot = float(sol.y[7, -1] + sol.y[8, -1] + sol.y[9, -1])
    frac_hep = float(sol.y[7, -1] / max(elim_tot, 1e-12))
    frac_ren_gfr = float(sol.y[8, -1] / max(elim_tot, 1e-12))
    frac_ren_tub = float(sol.y[9, -1] / max(elim_tot, 1e-12))

    return {
        "state_id": state.state_id,
        "fu_effective": round(fu_eff, 5),
        "bp_ratio": round(bp, 3),
        "cmax_unbound_mg_L": round(cmax_unbound, 6),
        "auc_inf_total_mg_h_L": round(auc_inf_total, 4),
        "auc_inf_unbound_mg_h_L": round(auc_inf_unbound, 5),
        "t_half_h": round(t_half_h, 2) if not math.isnan(t_half_h) else None,
        "steady_state_accum_ratio_rac": round(rac, 2) if not math.isnan(rac) else None,
        "luminal_renal_delivery_mg_per_tau": round(luminal_mg_tau, 4),
        "luminal_renal_delivery_pct_absorbed_per_tau": round(luminal_pct_dose_tau, 2),
        "peak_luminal_excretion_rate_mg_h": round(peak_luminal_rate_mg_h, 4),
        "elim_fraction_hepatic": round(frac_hep, 3),
        "elim_fraction_renal_gfr": round(frac_ren_gfr, 3),
        "elim_fraction_renal_tubular": round(frac_ren_tub, 3),
        "max_mass_balance_rel_error": max_mass_err,
        "unabsorbed_gut_mg": round(unabsorbed_mg, 4),
    }


def run_cardiorenal_suite(out_path: Path) -> dict:
    # Verify exact IUPAC Hill formulas for every drug SMILES
    formula_checks = {}
    for d in CARDIORENAL_DRUGS:
        mol = parse_smiles(d.smiles)
        f_calc = mol.hill_formula()
        if f_calc != d.expected_formula:
            raise ValueError(f"SMILES formula mismatch for {d.drug_id}: got {f_calc}, expected {d.expected_formula}")
        formula_checks[d.drug_id] = {
            "formula": f_calc,
            "mw_from_smiles": round(mol.molar_mass(), 2),
            "verified": True,
        }

    drug_results = {}
    max_err_global = 0.0
    for d in CARDIORENAL_DRUGS:
        by_state = {}
        for st in CARDIORENAL_STATES:
            res = simulate_cardiorenal_pbpk(st, d)
            max_err_global = max(max_err_global, res["max_mass_balance_rel_error"])
            by_state[st.state_id] = res

        h0 = by_state["healthy_cat"]
        # Add fold changes relative to healthy_cat
        for sid, r in by_state.items():
            r["unbound_auc_fold_vs_healthy"] = round(
                r["auc_inf_unbound_mg_h_L"] / max(h0["auc_inf_unbound_mg_h_L"], 1e-12), 3
            )
            r["total_auc_fold_vs_healthy"] = round(
                r["auc_inf_total_mg_h_L"] / max(h0["auc_inf_total_mg_h_L"], 1e-12), 3
            )
            if d.track_luminal_delivery:
                r["luminal_delivery_pct_of_healthy"] = round(
                    100.0 * r["luminal_renal_delivery_mg_per_tau"] / max(h0["luminal_renal_delivery_mg_per_tau"], 1e-12), 1
                )
                r["peak_luminal_rate_pct_of_healthy"] = round(
                    100.0 * r["peak_luminal_excretion_rate_mg_h"] / max(h0["peak_luminal_excretion_rate_mg_h"], 1e-12), 1
                )

        # For atenolol, also compute naive uniform-OAT1-scaled Stage 3 comparison to quantify OCT2 x MATE2 buffering
        extra = {}
        if d.drug_id == "atenolol":
            st3_naive = simulate_cardiorenal_pbpk(STATE_MAP["cardiorenal_chf_ckd_stage3"], d, override_cation_with_oat1=True)
            extra["stage3_charge_selective_vs_naive_uniform_oat1"] = {
                "charge_selective_oct2_mate2_unbound_auc_fold": by_state["cardiorenal_chf_ckd_stage3"]["unbound_auc_fold_vs_healthy"],
                "naive_uniform_oat1_unbound_auc_fold": round(
                    st3_naive["auc_inf_unbound_mg_h_L"] / max(h0["auc_inf_unbound_mg_h_L"], 1e-12), 3
                ),
            }

        drug_results[d.drug_id] = {
            "name": d.name,
            "drug_class": d.drug_class,
            "formula": d.expected_formula,
            "dose_mg_kg": d.dose_mg_kg,
            "dosing_interval_h": d.dosing_interval_h,
            "fm_cyp2c": d.fm_cyp2c,
            "clinical_note": d.clinical_note,
            "by_state": by_state,
            **extra,
        }

    # Headline head-to-head quantitative contrasts
    mava = drug_results["mavacamten"]["by_state"]
    afi = drug_results["aficamten"]["by_state"]
    furo = drug_results["furosemide"]["by_state"]
    tors = drug_results["torsemide"]["by_state"]
    riva = drug_results["rivaroxaban"]["by_state"]
    apix = drug_results["apixaban"]["by_state"]
    aten = drug_results["atenolol"]
    siro = drug_results["sirolimus"]["by_state"]

    doc = {
        "metadata": {
            "description": "Project 1b v2b: Comorbid Feline Cardiorenal Syndrome (HCM/CHF + IRIS Stage 2-4 CKD) Multi-Compartment PBPK Projections",
            "created": "2026-12-19",
            "script": "scripts/feline_cardiorenal_pbpk.py",
            "n_states": len(CARDIORENAL_STATES),
            "n_drugs": len(CARDIORENAL_DRUGS),
            "feline_cyp2c_collapse_factor_v3c": FELINE_CYP2C_COLLAPSE_FACTOR,
            "global_max_mass_balance_rel_error": max_err_global,
            "caveat": (
                "Mechanistic translational PBPK integrating feline cardiac output/organ perfusion scaling, "
                "empirical GSE303653 charge-selective CKD tubular transport (OAT1 vs OCT2 x MATE2), and "
                "v3c feline CYP2C21P/CYP2C41 hepatic contraction. Projections are hypothesis-generating "
                "prior to prospective feline cardiorenal PK/PD sampling (especially for mavacamten & aficamten)."
            ),
        },
        "smiles_formula_audit": formula_checks,
        "physiological_states": [dataclasses.asdict(s) for s in CARDIORENAL_STATES],
        "headline_head_to_head_contrasts": {
            "myosin_inhibitors_mavacamten_vs_aficamten": {
                "mavacamten_stage_c_chf_ckd3_t_half_h": mava["cardiorenal_chf_ckd_stage3"]["t_half_h"],
                "mavacamten_stage_c_chf_ckd3_rac": mava["cardiorenal_chf_ckd_stage3"]["steady_state_accum_ratio_rac"],
                "aficamten_stage_c_chf_ckd3_t_half_h": afi["cardiorenal_chf_ckd_stage3"]["t_half_h"],
                "aficamten_stage_c_chf_ckd3_rac": afi["cardiorenal_chf_ckd_stage3"]["steady_state_accum_ratio_rac"],
            },
            "loop_diuretics_furosemide_vs_torsemide_luminal_delivery": {
                "furosemide_stage3_peak_rate_pct_of_healthy": furo["cardiorenal_chf_ckd_stage3"]["peak_luminal_rate_pct_of_healthy"],
                "furosemide_stage4_peak_rate_pct_of_healthy": furo["cardiorenal_chf_ckd_stage4"]["peak_luminal_rate_pct_of_healthy"],
                "furosemide_stage3_cum_tau_pct_of_healthy": furo["cardiorenal_chf_ckd_stage3"]["luminal_delivery_pct_of_healthy"],
                "furosemide_stage4_cum_tau_pct_of_healthy": furo["cardiorenal_chf_ckd_stage4"]["luminal_delivery_pct_of_healthy"],
                "torsemide_stage3_peak_rate_pct_of_healthy": tors["cardiorenal_chf_ckd_stage3"]["peak_luminal_rate_pct_of_healthy"],
                "torsemide_stage4_peak_rate_pct_of_healthy": tors["cardiorenal_chf_ckd_stage4"]["peak_luminal_rate_pct_of_healthy"],
            },
            "anticoagulants_rivaroxaban_vs_apixaban_stage3_stage4": {
                "rivaroxaban_stage3_unbound_auc_fold": riva["cardiorenal_chf_ckd_stage3"]["unbound_auc_fold_vs_healthy"],
                "apixaban_stage3_unbound_auc_fold": apix["cardiorenal_chf_ckd_stage3"]["unbound_auc_fold_vs_healthy"],
                "rivaroxaban_stage4_unbound_auc_fold": riva["cardiorenal_chf_ckd_stage4"]["unbound_auc_fold_vs_healthy"],
                "apixaban_stage4_unbound_auc_fold": apix["cardiorenal_chf_ckd_stage4"]["unbound_auc_fold_vs_healthy"],
            },
            "atenolol_oct2_mate2_charge_selective_buffering": aten["stage3_charge_selective_vs_naive_uniform_oat1"],
            "sirolimus_felycin_ca1_gfr_independence": {
                "chf_alone_unbound_auc_fold": siro["chf_stage_c_normal_kidney"]["unbound_auc_fold_vs_healthy"],
                "stage3_cardiorenal_unbound_auc_fold": siro["cardiorenal_chf_ckd_stage3"]["unbound_auc_fold_vs_healthy"],
                "stage4_cardiorenal_unbound_auc_fold": siro["cardiorenal_chf_ckd_stage4"]["unbound_auc_fold_vs_healthy"],
                "renal_elim_fraction_healthy": round(
                    siro["healthy_cat"]["elim_fraction_renal_gfr"] + siro["healthy_cat"]["elim_fraction_renal_tubular"], 4
                ),
            },
        },
        "drug_simulations": drug_results,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc, indent=2), encoding="utf-8")
    return doc


def selftest() -> int:
    print("=== SELFTEST (feline_cardiorenal_pbpk.py) ===")
    errors = []

    def check(label: str, cond: bool, detail: str = ""):
        if not cond:
            errors.append(f"{label}: {detail}")
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))
        else:
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))

    bad_f = [(d.drug_id, parse_smiles(d.smiles).hill_formula(), d.expected_formula) for d in CARDIORENAL_DRUGS if parse_smiles(d.smiles).hill_formula() != d.expected_formula]
    check("1. All 8 cardiorenal drug SMILES match exact IUPAC Hill formulas", len(bad_f) == 0, str(bad_f))

    # Live ODE mass-balance test on worst-case Stage 4 cardiorenal syndrome
    errs = []
    for d in CARDIORENAL_DRUGS:
        r = simulate_cardiorenal_pbpk(STATE_MAP["cardiorenal_chf_ckd_stage4"], d)
        errs.append((d.drug_id, r["max_mass_balance_rel_error"]))
    max_e = max(e for _, e in errs)
    check("2. All 8 drugs conserve exact ODE mass (<1e-9 rel err) in refractory Stage 4 cardiorenal syndrome", max_e < 1e-9, f"max_err={max_e:.2e}")

    check("3. Saved feline-cardiorenal-pbpk.json exists on disk", DEFAULT_OUT.exists(), str(DEFAULT_OUT))
    if DEFAULT_OUT.exists():
        saved = json.loads(DEFAULT_OUT.read_text(encoding="utf-8"))
        hd = saved["headline_head_to_head_contrasts"]
        m_v_a = hd["myosin_inhibitors_mavacamten_vs_aficamten"]
        check(
            "4. Mavacamten shows >3x longer half-life and >2.5x higher steady-state accumulation than aficamten in CHF+CKD3",
            m_v_a["mavacamten_stage_c_chf_ckd3_t_half_h"] > 3.0 * m_v_a["aficamten_stage_c_chf_ckd3_t_half_h"]
            and m_v_a["mavacamten_stage_c_chf_ckd3_rac"] > 2.5 * m_v_a["aficamten_stage_c_chf_ckd3_rac"],
            f"mava_t12={m_v_a['mavacamten_stage_c_chf_ckd3_t_half_h']}h (Rac={m_v_a['mavacamten_stage_c_chf_ckd3_rac']}) vs afi_t12={m_v_a['aficamten_stage_c_chf_ckd3_t_half_h']}h (Rac={m_v_a['aficamten_stage_c_chf_ckd3_rac']})",
        )
        ld = hd["loop_diuretics_furosemide_vs_torsemide_luminal_delivery"]
        check(
            "5. Both loop diuretics suffer severe peak luminal delivery rate collapse (<60% Stage 3, <40% Stage 4) despite rising unbound plasma AUC",
            ld["furosemide_stage3_peak_rate_pct_of_healthy"] < 60.0
            and ld["furosemide_stage4_peak_rate_pct_of_healthy"] < 40.0
            and ld["torsemide_stage3_peak_rate_pct_of_healthy"] < 60.0
            and ld["torsemide_stage4_peak_rate_pct_of_healthy"] < 40.0,
            f"furo peak Stage3={ld['furosemide_stage3_peak_rate_pct_of_healthy']}%, Stage4={ld['furosemide_stage4_peak_rate_pct_of_healthy']}%; tors Stage3={ld['torsemide_stage3_peak_rate_pct_of_healthy']}%, Stage4={ld['torsemide_stage4_peak_rate_pct_of_healthy']}%",
        )
        ac = hd["anticoagulants_rivaroxaban_vs_apixaban_stage3_stage4"]
        check(
            "6. Apixaban buffers unbound AUC accumulation better than rivaroxaban in CHF+CKD3 and CHF+CKD4",
            ac["apixaban_stage3_unbound_auc_fold"] < ac["rivaroxaban_stage3_unbound_auc_fold"]
            and ac["apixaban_stage4_unbound_auc_fold"] < ac["rivaroxaban_stage4_unbound_auc_fold"],
            f"Stage4 riva={ac['rivaroxaban_stage4_unbound_auc_fold']}x vs apix={ac['apixaban_stage4_unbound_auc_fold']}x",
        )
        at = hd["atenolol_oct2_mate2_charge_selective_buffering"]
        check(
            "7. Empirical GSE303653 OCT2 x MATE2 scaling buffers Stage 3 atenolol exposure vs naive uniform OAT1 scaling",
            at["charge_selective_oct2_mate2_unbound_auc_fold"] < at["naive_uniform_oat1_unbound_auc_fold"],
            f"OCT2xMATE2={at['charge_selective_oct2_mate2_unbound_auc_fold']}x vs naive={at['naive_uniform_oat1_unbound_auc_fold']}x",
        )
        si = hd["sirolimus_felycin_ca1_gfr_independence"]
        check(
            "8. Sirolimus (Felycin-CA1) has <5% renal elimination and <2.2x exposure rise even in Stage 4 cardiorenal syndrome",
            si["renal_elim_fraction_healthy"] < 0.05 and si["stage4_cardiorenal_unbound_auc_fold"] < 2.2,
            f"renal_frac={si['renal_elim_fraction_healthy']}, Stage4_fold={si['stage4_cardiorenal_unbound_auc_fold']}x",
        )

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    print("\nSELFTEST PASSED (8/8)")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Project 1b v2b: Comorbid Feline Cardiorenal Syndrome PBPK Module")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    doc = run_cardiorenal_suite(args.out)
    print(f"[OK] Wrote {args.out} | drugs={doc['metadata']['n_drugs']}, states={doc['metadata']['n_states']}, max_mass_err={doc['metadata']['global_max_mass_balance_rel_error']:.2e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
