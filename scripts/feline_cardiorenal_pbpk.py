#!/usr/bin/env python3
"""
Project 1b v2b (v1.2.1 Calibrated Edition) — Comorbid Feline Cardiorenal Syndrome
(HCM/CHF + IRIS Stage 2-4 CKD) Multi-Compartment PBPK Module.

Couples the hemodynamic physiology of feline hypertrophic cardiomyopathy / congestive heart
failure (reduced cardiac output, hepatic blood flow Q_H, renal blood flow Q_R, and hepatic
congestion) with the empirical GSE303653 feline CKD charge-selective tubular secretion profile
(OAT1 sole-anion bottleneck vs. serial harmonic OCT2 + MATE2 cation conductance vs. neutral
P-gp/nephron efflux) and the v3c Fca126 hepatic CYP2C collapse (CYP2C21P pseudogenization +
non-productive CYP2C41 splicing) to simulate 8 clinical feline cardiorenal drugs across 6
clinical states:

  1. healthy_cat                  (CO 100%, GFR 2.50, OAT1 1.00, neutral 1.00, OCT2+MATE2 1.000)
  2. subclinical_hcm_b1           (ACVIM Stage B1/B2 HCM: CO 95%, GFR 2.20)
  3. chf_stage_c_normal_kidney    (ACVIM Stage C CHF alone: CO 65%, Q_H 68%, Q_R 1.02, GFR 1.70)
  4. cardiorenal_chf_ckd_stage2   (Stage C CHF + IRIS Stage 2 CKD: GFR 1.10, OAT1 0.58, OCT2+MATE2 0.657)
  5. cardiorenal_chf_ckd_stage3   (Stage C CHF + IRIS Stage 3 CKD: GFR 0.60, OAT1 0.30, OCT2+MATE2 0.653)
  6. cardiorenal_chf_ckd_stage4   (Stage D CHF + IRIS Stage 4 CKD: GFR 0.30, OAT1 0.12, OCT2+MATE2 0.349)

Published feline PK calibration anchors (v1.2.1)
------------------------------------------------
  - Aficamten:   Sharpe AN, Oldach MS, Kaplan JL, Rivas V, Kovacs SL, Hwee DT, Morgan BP, Malik FI, Harris SP,
                 Stern JA 2023 (J Vet Pharmacol Ther 46(1):52-61, PMID:36382714, PMC10099566 Table 2,
                 doi:10.1111/jvp.13103): single 2.0 mg/kg PO in A31P MYBPC3 subclinical HCM cats -> 6h 0.408 uM,
                 24h 0.320 uM, 48h 0.233 uM (apparent t1/2 ~52.0 h; human fm_cyp2c ~0.57 [~54% CYP2C9 + ~3% CYP2C19]).
                 Simulated chronically at 0.30 mg/kg q24h (lower effective feline dose band).
  - Mavacamten:  Tested in cats only via acute IV ramp infusion (Stern JA et al. PLoS One 2016;11(12):e0168407,
                 PMID:27973580); chronic oral feline t1/2 unpublished -> explicitly modeled as an IVIVE
                 projection (fm_cyp2c = 0.82) paired with a CYP2C collapse sensitivity sweep [0.05..1.00].
  - Furosemide:  Published healthy feline PO/IV PK (t1/2 ~1.2-2.2 h, 2 mg/kg PO AUC ~7.0 ug*h/mL in PMC11132243;
                 >90% renal elimination via sole-OAT1 + GFR).
  - Torsemide:   Roche-Catholy M et al. 2022 (J Vet Intern Med 36(5):1608-1618, PMID:35906901, PMC9511087 Table 1,
                 doi:10.1111/jvim.16500): healthy cats 0.18 mg/kg actual mean PO (0.20 mg/kg nominal) -> IV t1/2 12.9 h,
                 PO t1/2 12.2 h, F = 88.1%, CL = 3.64 mL/h/kg, PO Cmax 2.38 ug/mL, PO AUC_inf 42.4 ug*h/mL, and
                 measured feline renal contribution to IV clearance = 36.5% (~63.5% hepatic / ~36.5% renal).
  - Rivaroxaban: Dixon-Jimenez AC et al. 2016 (J Vet Emerg Crit Care 26(5):619-629, PMID:27599304): feline PO
                 t1/2 ~7.7-8.4 h, ~35% renal (fitted from human/mammalian neutral P-gp/nephron efflux + GFR; NOT OAT1).
  - Apixaban:    Myers JA et al. 2015 (Am J Vet Res 76(7):732-738, PMID:26207972): feline PO t1/2 = 3.34 h;
                 ~20% renal split fitted from mammalian neutral P-gp/nephron efflux + GFR.
  - Atenolol:    Quinones M et al. 1996 (Am J Vet Res 57(7):1050-1053, PMID:8807020): feline PO t1/2 3.66 +/- 0.39 h
                 (IV 3.44 h), F ~90%, ~90% renal (GFR + serial OCT2/MATE2 cation transport).
  - Sirolimus:   FDA NADA 141-604 (Felycin-CA1 FOI Summary & DailyMed label): feline PO t1/2 71.8 +/- 42.0 h, >99%
                 hepatobiliary / <1% renal (single-dose perfusion-limited central-volume model; label notes
                 nonlinear repeated-dose Cmax saturation).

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

# Default feline CYP2C functional activity multiplier from Project 1 v3c
# (CYP2C21P pseudogene + CYP2C41 v2/v3 intron-1 splicing; Ono et al. 2019, PMID:29848168).
# Swept across [0.05, 0.15, 0.35, 1.00] in cyp2c_collapse_sensitivity_sweep.
FELINE_CYP2C_COLLAPSE_FACTOR = 0.15
CYP2C_SWEEP_GRID = [0.05, 0.15, 0.35, 1.00]


def harmonic_serial_conductance(basolateral_oct2_fold: float, apical_mate2_fold: float) -> float:
    """
    Serial two-membrane trans-epithelial cation conductance (basolateral OCT2 -> apical MATE2)
    normalized to healthy (= 1.0 when OCT2 = 1.0 and MATE2 = 1.0):
        G_serial = (2 * G_OCT2 * G_MATE2) / (G_OCT2 + G_MATE2)
    Satisfies G_serial <= 2 * min(G_OCT2, G_MATE2) so apical MATE2 downregulation cannot be
    unphysically cancelled out by multiplicative basolateral OCT2 upregulation.
    """
    denom = basolateral_oct2_fold + apical_mate2_fold
    if denom <= 0.0:
        return 0.0
    return (2.0 * basolateral_oct2_fold * apical_mate2_fold) / denom


@dataclass(frozen=True)
class CardiorenalState:
    state_id: str
    label: str
    acvim_hcm_stage: str
    iris_ckd_stage: str
    cardiac_output_factor: float          # Fraction of healthy CO (affects Q_adipose, Q_rapid, Q_slow)
    q_liver_factor: float                 # Hepatic blood flow multiplier (portal + arterial congestion)
    q_kidney_L_h_kg: float                # Renal blood flow (L/h/kg; healthy cat = 1.50)
    gfr_mL_min_kg: float                  # Glomerular filtration rate (mL/min/kg; healthy cat = 2.50)
    hematocrit: float
    oat1_anion_factor: float              # Empirical GSE303653 sole-OAT1 organic-anion secretion scalar
    renal_nephron_efflux_factor: float    # Functional tubular P-gp/BCRP efflux scalar for neutral drugs
    gse303653_oct2_cortical_fold: float   # Empirical GSE303653 renal cortex SLC22A2 (OCT2) protein fold
    gse303653_mate2_cortical_fold: float  # Empirical GSE303653 renal cortex SLC47A2 (MATE2) mRNA fold
    functional_cortical_mass_factor: float  # Surviving perfused cortical tubular mass fraction
    uremic_toxin_fold: float              # Indoxyl sulfate / p-cresol sulfate fold vs healthy
    hepatic_cyp_congestion_factor: float  # Combined CHF congestion + uremic suppression of hepatic CYP
    biliary_efflux_factor: float          # Hepatobiliary / canalicular P-gp efflux scalar

    @property
    def oct2_mate2_per_nephron_harmonic(self) -> float:
        return harmonic_serial_conductance(self.gse303653_oct2_cortical_fold, self.gse303653_mate2_cortical_fold)

    @property
    def oct2_mate2_cation_factor(self) -> float:
        return self.functional_cortical_mass_factor * self.oct2_mate2_per_nephron_harmonic

    @property
    def ptec_oct2_to_mate2_abundance_asymmetry_proxy(self) -> float:
        return self.gse303653_oct2_cortical_fold / max(self.gse303653_mate2_cortical_fold, 1e-9)

    def to_dict(self) -> dict:
        d = dataclasses.asdict(self)
        d["oct2_mate2_per_nephron_harmonic"] = round(self.oct2_mate2_per_nephron_harmonic, 4)
        d["oct2_mate2_cation_factor"] = round(self.oct2_mate2_cation_factor, 4)
        d["ptec_oct2_to_mate2_abundance_asymmetry_proxy"] = round(
            self.ptec_oct2_to_mate2_abundance_asymmetry_proxy, 3
        )
        return d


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
        renal_nephron_efflux_factor=1.00,
        gse303653_oct2_cortical_fold=1.0000,
        gse303653_mate2_cortical_fold=1.0000,
        functional_cortical_mass_factor=1.00,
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
        renal_nephron_efflux_factor=0.92,
        gse303653_oct2_cortical_fold=1.0000,
        gse303653_mate2_cortical_fold=1.0000,
        functional_cortical_mass_factor=0.95,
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
        renal_nephron_efflux_factor=0.85,
        gse303653_oct2_cortical_fold=1.0000,
        gse303653_mate2_cortical_fold=1.0000,
        functional_cortical_mass_factor=0.90,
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
        renal_nephron_efflux_factor=0.55,
        gse303653_oct2_cortical_fold=1.1494,  # GSE303653 Stage 1/2 cortical OCT2 protein fold
        gse303653_mate2_cortical_fold=0.5178,  # GSE303653 Stage 1/2 cortical MATE2 mRNA fold
        functional_cortical_mass_factor=0.92,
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
        renal_nephron_efflux_factor=0.32,
        gse303653_oct2_cortical_fold=1.4760,  # GSE303653 Stage 3/4 cortical OCT2 protein fold
        gse303653_mate2_cortical_fold=0.6181,  # GSE303653 Stage 3/4 cortical MATE2 mRNA fold (0.6181x)
        functional_cortical_mass_factor=0.75,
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
        renal_nephron_efflux_factor=0.15,
        gse303653_oct2_cortical_fold=1.4760,
        gse303653_mate2_cortical_fold=0.6181,
        functional_cortical_mass_factor=0.40,
        uremic_toxin_fold=11.0,
        hepatic_cyp_congestion_factor=0.45,
        biliary_efflux_factor=0.68,
    ),
]

STATE_MAP = {s.state_id: s for s in CARDIORENAL_STATES}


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
    fm_cyp2c: float = 0.0                    # Fraction of hepatic CYP CL dependent on CYP2C
    cl_oat1_sec_L_h_kg: float = 0.0          # Unbound renal OAT1 organic-anion active secretion (L/h/kg)
    cl_neutral_efflux_sec_L_h_kg: float = 0.0  # Unbound renal P-gp/BCRP neutral active efflux (L/h/kg)
    cl_oct2_mate2_sec_L_h_kg: float = 0.0    # Unbound renal serial OCT2+MATE2 organic-cation secretion (L/h/kg)
    cl_biliary_L_h_kg: float = 0.0           # Unbound hepatobiliary / P-gp / non-UGT1A6 clearance (L/h/kg)
    uremic_albumin_alpha: float = 0.0        # Competitive uremic albumin displacement coefficient
    kp_plasma_floor: float = 0.08            # Rodgers-Rowland extracellular-albumin Kp floor (<0.08 for >99% bound acids)
    track_luminal_delivery: bool = False     # True for loop diuretics acting on luminal NKCC2
    default_t_end_h: float = 96.0
    calibration_source: str = ""
    clinical_note: str = ""


CARDIORENAL_DRUGS: list[CardiorenalDrug] = [
    CardiorenalDrug(
        drug_id="mavacamten",
        name="Mavacamten (Camzyos / MYK-461)",
        drug_class="Cardiac myosin inhibitor (CYP2C19/2C9-dominant; IVIVE projection)",
        smiles="CC(C)N1C(=O)NC(=CC1=O)N[C@@H](C)c2ccccc2",
        expected_formula="C15H19N3O2",
        dose_mg_kg=0.15,
        dosing_interval_h=24.0,
        base=DrugPBPKParams(
            name="Mavacamten",
            mw=273.33,
            logd_74=2.3,
            fu_plasma=0.07,
            kp_rbc_plasma=0.90,
            fa=0.85,
            ka_h=1.2,
            f_renal_reabs=0.97,
            clint_mic_cyp_uL_min_mg=29.5,  # Human CL ~74% CYP2C19 + ~8% CYP2C9 + ~18% CYP3A4
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=0.0,
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
            kp_scale=3.4,
        ),
        fm_cyp2c=0.82,
        cl_biliary_L_h_kg=0.003,
        uremic_albumin_alpha=0.05,
        default_t_end_h=1680.0,
        calibration_source=(
            "UNPUBLISHED_ORAL_FELINE_PK_IVIVE_PROJECTION: Stern JA et al. PLoS One 2016;11(12):e0168407 (PMID:27973580) "
            "tested acute IV MYK-461 infusion only; chronic oral feline t1/2 projected from human fm_cyp2c=0.82 "
            "under feline CYP2C collapse (swept across [0.05, 0.15, 0.35, 1.00])."
        ),
        clinical_note=(
            "Human CL ~82% CYP2C19/2C9 (only ~18% CYP3A4 escape); feline CYP2C21P pseudogenization + CYP2C41 "
            "intron-1 splicing (v3c) projects ~4.1x longer half-life and ~2.6x higher multi-compartment repeated-dose "
            "steady-state AUC_tau accumulation than empirically calibrated aficamten."
        ),
    ),
    CardiorenalDrug(
        drug_id="aficamten",
        name="Aficamten (CK-274)",
        drug_class="Cardiac myosin inhibitor (partial CYP2C9 + ~43% CYP2D6/3A4 escape; empirically calibrated)",
        smiles="CCC1=NC(=NO1)C2=CC3=C(C=C2)[C@@H](CC3)NC(=O)C4=CN(N=C4)C",
        expected_formula="C18H19N5O2",
        dose_mg_kg=0.30,
        dosing_interval_h=24.0,
        base=DrugPBPKParams(
            name="Aficamten",
            mw=337.38,
            logd_74=1.85,
            fu_plasma=0.10,
            kp_rbc_plasma=0.90,
            fa=0.59,
            ka_h=0.135,
            f_renal_reabs=0.96,
            clint_mic_cyp_uL_min_mg=57.5,  # Human ~54% CYP2C9 + ~3% CYP2C19 (fm_cyp2c=0.57) + ~43% CYP2D6/3A4
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=0.0,
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
            kp_scale=5.25,
        ),
        fm_cyp2c=0.57,
        cl_biliary_L_h_kg=0.012,
        uremic_albumin_alpha=0.04,
        default_t_end_h=720.0,
        calibration_source=(
            "Sharpe AN, Oldach MS, Kaplan JL, Rivas V, Kovacs SL, Hwee DT, Morgan BP, Malik FI, Harris SP, Stern JA "
            "(J Vet Pharmacol Ther 2023;46(1):52-61, PMID:36382714, PMC10099566 Table 2, doi:10.1111/jvp.13103): "
            "single 2.0 mg/kg PO in n=5 A31P MYBPC3 HCM cats -> 6h 0.408 +/- 0.046 uM, 24h 0.320 +/- 0.015 uM, "
            "48h 0.233 +/- 0.015 uM (empirical t1/2 ~52.0 h)."
        ),
        clinical_note=(
            "Directly anchored to Sharpe/Stern 2023 empirical feline plasma PK: feline t1/2 (~52 h) is ~5x longer "
            "than dog/rat (~8-12 h) because human fm_cyp2c ~0.57 (CYP2C9) hits feline CYP2C contraction, yet its "
            "~43% CYP2D6/3A4 escape + 0 pro-metabolite traps (v3b) keeps half-life ~4.1x shorter than mavacamten."
        ),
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
            ka_h=1.8,
            f_renal_reabs=0.05,
            clint_mic_cyp_uL_min_mg=1.8,
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=6.5,  # Minor feline acyl glucuronidation
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
            kp_scale=0.68,
        ),
        cl_oat1_sec_L_h_kg=5.1,             # Dominant basolateral OAT1 tubular secretion into loop lumen
        cl_biliary_L_h_kg=0.025,
        uremic_albumin_alpha=0.14,          # Strong Sudlow-site-II uremic displacement
        track_luminal_delivery=True,
        default_t_end_h=48.0,
        calibration_source=(
            "Veterinary feline furosemide PK reference (incl. 2.0 mg/kg PO AUC ~7.00 ug*h/mL in PMC11132243 vs "
            "simulated 6.58 ug*h/mL; healthy feline t1/2 ~1.2-2.2 h, >90% renal excretion; perfusion-limited Vss "
            "predicts Cmax 1.73 vs 3.37 ug/mL)."
        ),
        clinical_note=(
            "Must enter proximal tubule lumen via OAT1 (since feline OAT3 is silent, FC-01) to inhibit NKCC2; "
            "Stage 3/4 CKD OAT1 collapse slashes peak luminal delivery rate by 45%-65% -> diuretic resistance."
        ),
    ),
    CardiorenalDrug(
        drug_id="torsemide",
        name="Torsemide (Torasemide)",
        drug_class="Loop diuretic (measured feline ~63.5% hepatic + ~36.5% renal OAT1/GFR; Roche-Catholy 2022)",
        smiles="Cc1cccc(Nc2ccncc2S(=O)(=O)NC(=O)NC(C)C)c1",
        expected_formula="C16H20N4O3S",
        dose_mg_kg=0.20,
        dosing_interval_h=24.0,
        base=DrugPBPKParams(
            name="Torsemide",
            mw=348.42,
            logd_74=1.1,
            fu_plasma=0.010,
            kp_rbc_plasma=0.05,
            fa=0.881,
            ka_h=3.0,
            f_renal_reabs=0.20,
            clint_mic_cyp_uL_min_mg=10.35,  # Calibrated to Roche-Catholy 2022 CL = 3.64 mL/h/kg (~63% hepatic)
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=0.0,
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
            kp_scale=0.032,
        ),
        fm_cyp2c=0.45,
        cl_oat1_sec_L_h_kg=0.0165,          # Calibrated to Roche-Catholy 2022 measured 36.5% feline renal CL
        cl_biliary_L_h_kg=0.002,
        uremic_albumin_alpha=0.12,
        kp_plasma_floor=0.025,              # Rodgers-Rowland extracellular albumin restriction (Vss ~0.066 L/kg)
        track_luminal_delivery=True,
        default_t_end_h=144.0,
        calibration_source=(
            "Roche-Catholy M et al. 2022 (J Vet Intern Med 36(5):1608-1618, PMID:35906901, PMC9511087 Table 1, "
            "doi:10.1111/jvim.16500): healthy cats 0.18 mg/kg actual mean PO (0.20 mg/kg nominal) -> IV t1/2 12.9 h, "
            "PO t1/2 12.2 h, F = 88.1%, CL = 3.64 mL/h/kg, PO Cmax 2.38 ug/mL, PO AUC_inf 42.4 ug*h/mL, and measured "
            "feline renal contribution to IV clearance = 36.5% (39.5% oral dose unchanged in urine)."
        ),
        clinical_note=(
            "Directly calibrated to Roche-Catholy 2022 feline exposure and elimination split (0.18 mg/kg PO pred "
            "Cmax 2.30 vs 2.38 ug/mL, AUC 43.2 vs 42.4 ug*h/mL, t1/2 12.0 vs 12.2 h, renal 37.1% vs 36.5%): cats "
            "route a higher share of torsemide renally (~37%) than humans (~20%), consistent with feline CYP2C collapse."
        ),
    ),
    CardiorenalDrug(
        drug_id="rivaroxaban",
        name="Rivaroxaban (Xarelto)",
        drug_class="Factor Xa inhibitor (fitted ~35% neutral P-gp/nephron efflux + ~65% hepatic CYP3A/2J2)",
        smiles="O=C(NC[C@H]1CN(c2ccc(N3CCOCC3=O)cc2)C(=O)O1)c4ccc(Cl)s4",
        expected_formula="C19H18ClN3O5S",
        dose_mg_kg=0.50,
        dosing_interval_h=24.0,
        base=DrugPBPKParams(
            name="Rivaroxaban",
            mw=435.88,
            logd_74=1.5,
            fu_plasma=0.08,
            kp_rbc_plasma=0.65,
            fa=0.80,
            ka_h=1.3,
            f_renal_reabs=0.20,
            clint_mic_cyp_uL_min_mg=28.0,   # CYP3A/2J2 + amide hydrolysis
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=0.0,
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
            kp_scale=1.48,
        ),
        cl_neutral_efflux_sec_L_h_kg=0.47,  # Neutral P-gp/BCRP tubular efflux (~35% total renal), NOT OAT1
        cl_biliary_L_h_kg=0.05,
        uremic_albumin_alpha=0.06,
        default_t_end_h=120.0,
        calibration_source=(
            "Dixon-Jimenez AC et al. 2016 (J Vet Emerg Crit Care 26(5):619-629, PMID:27599304): healthy feline PO "
            "t1/2 ~7.7-8.4 h (~35% renal split extrapolated from mammalian P-gp/GFR balance)."
        ),
        clinical_note=(
            "Neutral oxazolidinone routed via renal P-gp/BCRP tubular efflux + GFR (~35% fitted renal) and hepatic "
            "CYP3A/2J2 (~65%); combined CHF hepatic congestion + Stage 3/4 nephron loss yields steeper unbound "
            "AUC rise than apixaban."
        ),
    ),
    CardiorenalDrug(
        drug_id="apixaban",
        name="Apixaban (Eliquis)",
        drug_class="Factor Xa inhibitor (fitted ~80% hepatic CYP3A/biliary + ~20% neutral P-gp renal)",
        smiles="COc1ccc(-n2nc(C(N)=O)c3c2C(=O)N(c2ccc(N4CCCCC4=O)cc2)CC3)cc1",
        expected_formula="C25H25N5O4",
        dose_mg_kg=0.25,
        dosing_interval_h=12.0,
        base=DrugPBPKParams(
            name="Apixaban",
            mw=459.50,
            logd_74=1.6,
            fu_plasma=0.13,
            kp_rbc_plasma=0.70,
            fa=0.50,
            ka_h=1.4,
            f_renal_reabs=0.25,
            clint_mic_cyp_uL_min_mg=58.0,   # Rapid feline CYP3A + biliary clearance (Myers 2015 PO t1/2 ~3.34 h)
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=0.0,
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
            kp_scale=1.04,
        ),
        cl_neutral_efflux_sec_L_h_kg=0.54,  # Neutral P-gp/BCRP renal secretion (~20% total renal), NOT OAT1
        cl_biliary_L_h_kg=0.25,
        uremic_albumin_alpha=0.05,
        default_t_end_h=72.0,
        calibration_source=(
            "Myers JA et al. 2015 (Am J Vet Res 76(7):732-738, PMID:26207972): healthy feline PO (0.2 mg/kg) "
            "t1/2 = 3.34 h (~20% renal split extrapolated from mammalian P-gp/GFR balance)."
        ),
        clinical_note=(
            "Calibrated to Myers 2015 feline PO t1/2 ~3.34 h (~80% fitted hepatic/biliary, ~20% neutral renal efflux + GFR): "
            "lower renal share buffers Stage 3/4 CKD accumulation vs. rivaroxaban, while requiring q12h dosing and "
            "high-dose O-demethyl-apixaban sulfation awareness (v3b)."
        ),
    ),
    CardiorenalDrug(
        drug_id="atenolol",
        name="Atenolol",
        drug_class="Beta-1 blocker (hydrophilic serial OCT2 + MATE2 organic cation)",
        smiles="CC(C)NCC(O)COc1ccc(CC(N)=O)cc1",
        expected_formula="C14H22N2O3",
        dose_mg_kg=1.50,
        dosing_interval_h=12.0,
        base=DrugPBPKParams(
            name="Atenolol",
            mw=266.34,
            logd_74=-1.8,
            fu_plasma=0.95,
            kp_rbc_plasma=1.05,
            fa=0.90,
            ka_h=1.1,
            f_renal_reabs=0.05,
            clint_mic_cyp_uL_min_mg=0.45,   # <8% hepatic
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=0.0,
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
            kp_scale=2.39,
        ),
        cl_oct2_mate2_sec_L_h_kg=0.21,      # Serial harmonic OCT2 (1.476x) + MATE2 (0.6181x) renal cation transport
        cl_biliary_L_h_kg=0.005,
        uremic_albumin_alpha=0.0,
        default_t_end_h=96.0,
        calibration_source=(
            "Quinones M et al. 1996 (Am J Vet Res 57(7):1050-1053, PMID:8807020): healthy feline PO t1/2 = "
            "3.66 +/- 0.39 h (IV 3.44 h), F ~90%."
        ),
        clinical_note=(
            "Calibrated to Quinones 1996 feline PO t1/2 ~3.66 h (~92% fitted renal): serial harmonic GSE303653 "
            "OCT2+MATE2 conductance (0.871 per nephron x 0.75 cortical mass = 0.654 in Stage 3) buffers Stage 3 "
            "exposure (2.12x) relative to naive OAT1 scaling (3.22x), while Stage 3/4 retention (2.12x-3.68x) "
            "motivates prospective feline CKD PK sampling and notes a 2.39x OCT2/MATE2 transporter-abundance asymmetry proxy."
        ),
    ),
    CardiorenalDrug(
        drug_id="sirolimus",
        name="Sirolimus (Felycin-CA1 / delayed-release rapamycin)",
        drug_class="mTORC1 inhibitor (hepatobiliary CYP3A4/P-gp, GFR-independent)",
        smiles="CO[C@@H]1C[C@H](C[C@@H](C)[C@@H]2CC(=O)[C@H](C)/C=C(\\C)[C@@H](O)[C@@H](OC)C(=O)[C@H](C)C[C@H](C)/C=C\\C=C\\C=C(/C)[C@@H](C[C@@H]3CC[C@@H](C)[C@@](O)(O3)C(=O)C(=O)N3CCCC[C@H]3C(=O)O2)OC)CC[C@H]1O",
        expected_formula="C51H79NO13",
        dose_mg_kg=0.30,
        dosing_interval_h=168.0,            # Weekly dosing (Felycin-CA1 label)
        base=DrugPBPKParams(
            name="Sirolimus",
            mw=914.17,
            logd_74=4.3,
            fu_plasma=0.08,
            kp_rbc_plasma=30.0,             # Extensive RBC FKBP12 partitioning -> high BP ratio
            fa=0.20,
            ka_h=0.6,
            f_renal_reabs=0.985,
            clint_mic_cyp_uL_min_mg=34.0,   # CYP3A + intestinal/hepatic P-gp biliary
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=0.0,
            clint_glycine_L_h_kg=0.0,
            vmax_sulf_mg_h_kg=0.0,
            km_sulf_unbound_mg_L=10.0,
            kp_scale=0.805,
        ),
        cl_biliary_L_h_kg=0.328,            # Dominant fecal/biliary elimination (>99% non-renal)
        uremic_albumin_alpha=0.02,
        default_t_end_h=1008.0,
        calibration_source=(
            "FDA NADA 141-604 Freedom of Information Summary & Felycin-CA1 DailyMed label (2025): healthy feline PO "
            "t1/2 = 71.8 +/- 42.0 h at 0.38 mg/kg (single-dose perfusion-limited central model; label notes nonlinear "
            "repeated-dose Cmax saturation vs 22.0 +/- 15.8 ng/mL single-dose blood Cmax)."
        ),
        clinical_note=(
            "Calibrated to FDA NADA 141-604 feline t1/2 ~71.8 h (<0.5% renal): GFR-independent hepatobiliary "
            "clearance + uniformly preserved MTOR/FKBP1A across all 5 cardiac lineages (v2a) yields minimal "
            "additional renal penalty beyond CHF hepatic congestion."
        ),
    ),
]

DRUG_MAP = {d.drug_id: d for d in CARDIORENAL_DRUGS}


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


def compute_disposition_eigen_ke(
    vb: float,
    vl: float,
    vk: float,
    va: float,
    vr: float,
    vs: float,
    ql: float,
    qk: float,
    qa: float,
    qr: float,
    qs: float,
    kp_l: float,
    kp_k: float,
    kp_a: float,
    kp_r: float,
    kp_s: float,
    fu_b: float,
    clint_hep_total: float,
    cl_renal_total: float,
) -> float:
    """
    Exact slowest relaxation rate (-lambda_min) of the 6-tissue linear disposition Jacobian
    [blood, liver, kidney, adipose, rapid, slow], providing a mathematically guaranteed,
    never-NaN asymptotic disposition elimination rate constant.
    """
    j_mat = np.zeros((6, 6), dtype=np.float64)
    q_sum = ql + qk + qa + qr + qs
    j_mat[0, :] = [
        -q_sum / vb,
        ql / (vl * kp_l),
        qk / (vk * kp_k),
        qa / (va * kp_a),
        qr / (vr * kp_r),
        qs / (vs * kp_s),
    ]
    j_mat[1, 0], j_mat[1, 1] = ql / vb, -(ql + clint_hep_total * fu_b) / (vl * kp_l)
    j_mat[2, 0], j_mat[2, 2] = qk / vb, -(qk + cl_renal_total * fu_b) / (vk * kp_k)
    j_mat[3, 0], j_mat[3, 3] = qa / vb, -qa / (va * kp_a)
    j_mat[4, 0], j_mat[4, 4] = qr / vb, -qr / (vr * kp_r)
    j_mat[5, 0], j_mat[5, 5] = qs / vb, -qs / (vs * kp_s)
    eigs = np.linalg.eigvals(j_mat)
    return float(np.min(-np.real(eigs)))


def simulate_cardiorenal_pbpk(
    state: CardiorenalState,
    cdrug: CardiorenalDrug,
    t_end_h: float | None = None,
    override_cation_with_oat1: bool = False,
    cyp2c_collapse_factor: float | None = None,
    dose_mg_kg_override: float | None = None,
    sample_times_h: tuple[float, ...] = (),
) -> dict:
    """
    10-state mass-conserving feline cardiorenal PBPK ODE solver:
      y[0..6] = A_gut, A_blood, A_liver, A_kidney, A_adipose, A_rapid, A_slow (mg)
      y[7]    = A_elim_hepatic (mg)
      y[8]    = A_elim_renal_gfr (mg)
      y[9]    = A_elim_renal_tubular_secretion (mg)
    """
    if cyp2c_collapse_factor is None:
        cyp2c_collapse_factor = FELINE_CYP2C_COLLAPSE_FACTOR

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
    if cdrug.kp_plasma_floor != 0.08:
        p_lip = 10.0 ** max(-2.0, min(drug.logd_74, 5.0))
        def _kp_org(f_nl: float, f_ew: float, f_iw: float) -> float:
            kp_p = ((f_ew + f_iw) + f_nl * p_lip * drug.fu_plasma) / (0.94 + 0.007 * p_lip * drug.fu_plasma)
            return max(cdrug.kp_plasma_floor, kp_p * drug.kp_scale) / bp
        kps = {
            "liver": _kp_org(0.035, 0.16, 0.57),
            "kidney": _kp_org(0.020, 0.28, 0.50),
            "adipose": _kp_org(0.790, 0.14, 0.03),
            "rapid": _kp_org(0.030, 0.20, 0.55),
            "slow": _kp_org(0.020, 0.12, 0.60),
        }
    else:
        kps = estimate_tissue_kps(phys, drug)
    fu_b = drug.fu_plasma / bp

    # Hepatic intrinsic clearance with feline CYP2C collapse (v3c) & CHF/uremic congestion
    cl_cyp_raw = ivive_microsomal_to_whole_liver_L_h_kg(phys, drug.clint_mic_cyp_uL_min_mg)
    cyp2c_effective_frac = (1.0 - cdrug.fm_cyp2c) + cdrug.fm_cyp2c * cyp2c_collapse_factor
    cl_cyp_cat = cl_cyp_raw * cyp2c_effective_frac * state.hepatic_cyp_congestion_factor
    cl_ugt2b_cat = (
        ivive_microsomal_to_whole_liver_L_h_kg(phys, drug.clint_mic_ugt2b_uL_min_mg)
        * phys.ugt2b_acyl_aliphatic_factor
        * state.hepatic_cyp_congestion_factor
    )
    cl_bil_cat = cdrug.cl_biliary_L_h_kg * state.biliary_efflux_factor
    clint_hep_total = bw * (cl_cyp_cat + cl_ugt2b_cat + cl_bil_cat)

    # Renal clearance split cleanly into GFR + anionic OAT1 + neutral P-gp efflux + serial harmonic OCT2/MATE2 cation
    cl_gfr = phys.gfr_L_h_kg * bw * (1.0 - drug.f_renal_reabs)
    cation_scalar = state.oat1_anion_factor if override_cation_with_oat1 else state.oct2_mate2_cation_factor
    cl_tub_int = bw * (
        cdrug.cl_oat1_sec_L_h_kg * state.oat1_anion_factor
        + cdrug.cl_neutral_efflux_sec_L_h_kg * state.renal_nephron_efflux_factor
        + cdrug.cl_oct2_mate2_sec_L_h_kg * cation_scalar
    )

    kp_l, kp_k, kp_a, kp_r, kp_s = kps["liver"], kps["kidney"], kps["adipose"], kps["rapid"], kps["slow"]
    ka = drug.ka_h

    ke_disp = compute_disposition_eigen_ke(
        vb, vl, vk, va, vr, vs, ql, qk, qa, qr, qs,
        kp_l, kp_k, kp_a, kp_r, kp_s, fu_b, clint_hep_total, cl_gfr + cl_tub_int,
    )
    ke_asym = min(ke_disp, ka)
    t_half_eigen_h = math.log(2.0) / ke_asym

    eff_dose_mg_kg = dose_mg_kg_override if dose_mg_kg_override is not None else cdrug.dose_mg_kg
    dose_mg = eff_dose_mg_kg * bw
    absorbed_dose_mg = dose_mg * drug.fa
    unabsorbed_mg = dose_mg - absorbed_dose_mg

    y0 = np.zeros(10, dtype=np.float64)
    y0[0] = absorbed_dose_mg

    # Guarantee simulation spans >= 8.5 asymptotic half-lives so extrapolated AUC tail is < 0.5%
    if t_end_h is None:
        t_end_h = max(cdrug.default_t_end_h, 8.5 * t_half_eigen_h)
    n_pts = max(801, int(min(8000, round(t_end_h * 4.0))) + 1)
    t_grid = np.linspace(0.0, t_end_h, n_pts)
    if sample_times_h:
        extra = [t for t in sample_times_h if 0.0 <= t <= t_end_h]
        t_eval = np.unique(np.concatenate([t_grid, np.array(extra, dtype=np.float64)]))
    else:
        t_eval = t_grid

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

    total_mass = sol.y[:10, :].sum(axis=0)
    max_mass_err = float(np.max(np.abs(total_mass - absorbed_dose_mg)) / max(absorbed_dose_mg, 1e-12))

    c_blood = np.maximum(0.0, sol.y[1, :] / vb)
    c_plasma = c_blood / bp
    c_unbound = c_plasma * fu_eff

    auc_total = float(np.trapezoid(c_plasma, sol.t))
    auc_unbound = float(np.trapezoid(c_unbound, sol.t))
    cmax_total = float(np.max(c_plasma))
    cmax_unbound = float(np.max(c_unbound))
    imax = int(np.argmax(c_plasma))

    # Adaptive post-distribution log-linear terminal fit over [1e-3 * Cmax, 0.35 * Cmax] after Tmax,
    # cross-checked against analytical disposition Jacobian eigenvalue ke_asym.
    post_mask = (
        (np.arange(len(sol.t)) > imax)
        & (c_plasma <= 0.35 * cmax_total)
        & (c_plasma >= 1.0e-3 * cmax_total)
    )
    if int(np.sum(post_mask)) >= 6:
        slope, _ = np.polyfit(sol.t[post_mask], np.log(c_plasma[post_mask]), 1)
        ke = float(-slope) if slope < -1.0e-12 else ke_asym
    else:
        ke = ke_asym

    t_half_h = math.log(2.0) / ke
    auc_tail_total = float(c_plasma[-1] / ke)
    auc_tail_unbound = float(c_unbound[-1] / ke)
    auc_inf_total = auc_total + auc_tail_total
    auc_inf_unbound = auc_unbound + auc_tail_unbound
    auc_extrap_pct = 100.0 * auc_tail_total / max(auc_inf_total, 1.0e-15)

    # Multi-compartment repeated-dose steady-state accumulation via linear superposition over tau = dosing_interval_h,
    # paired with the analytical single-exponential terminal-rate index 1 / (1 - exp(-ke * tau)) explicitly distinguished.
    tau = cdrug.dosing_interval_h
    terminal_rate_index = 1.0 / (1.0 - math.exp(-ke * tau))
    t_tau = np.linspace(0.0, tau, 401)
    c_tau_1 = np.interp(t_tau, sol.t, c_plasma)
    auc_tau_1 = float(np.trapezoid(c_tau_1, t_tau))
    rac_auc_tau = auc_inf_total / max(auc_tau_1, 1.0e-15)

    c_ss_tau = np.zeros_like(t_tau)
    n_explicit = int(math.floor(t_end_h / tau)) + 2
    denom_tail = max(1.0 - math.exp(-ke * tau), 1.0e-12)
    c_end = float(c_plasma[-1])
    for m in range(n_explicit):
        tm = t_tau + m * tau
        in_sim = tm <= t_end_h
        if np.any(in_sim):
            c_ss_tau[in_sim] += np.interp(tm[in_sim], sol.t, c_plasma)
        out_sim = ~in_sim
        if np.any(out_sim):
            c_ss_tau[out_sim] += c_end * np.exp(-ke * (tm[out_sim] - t_end_h))
    # Add geometric series remainder for m >= n_explicit (all guaranteed > t_end_h)
    tm_rem = t_tau + n_explicit * tau
    c_ss_tau += c_end * np.exp(-ke * (tm_rem - t_end_h)) / denom_tail
    cmax_ss_total = float(np.max(c_ss_tau))
    rac_cmax = cmax_ss_total / max(cmax_total, 1.0e-15)

    # Dosing-interval (tau) luminal renal delivery (cumulative mg AND peak luminal excretion rate mg/h)
    luminal_cum = sol.y[8, :] + sol.y[9, :]
    luminal_mg_tau = float(np.interp(cdrug.dosing_interval_h, sol.t, luminal_cum))
    luminal_pct_dose_tau = 100.0 * luminal_mg_tau / max(absorbed_dose_mg, 1e-12)
    luminal_rate_mg_h = np.gradient(luminal_cum, sol.t)
    peak_luminal_rate_mg_h = float(np.max(luminal_rate_mg_h))

    elim_tot = float(sol.y[7, -1] + sol.y[8, -1] + sol.y[9, -1])
    frac_hep = float(sol.y[7, -1] / max(elim_tot, 1e-12))
    frac_ren_gfr = float(sol.y[8, -1] / max(elim_tot, 1e-12))
    frac_ren_tub = float(sol.y[9, -1] / max(elim_tot, 1e-12))

    out = {
        "state_id": state.state_id,
        "fu_effective": round(fu_eff, 5),
        "bp_ratio": round(bp, 3),
        "cmax_total_mg_L": round(cmax_total, 6),
        "cmax_unbound_mg_L": round(cmax_unbound, 6),
        "auc_0_tau_single_dose_mg_h_L": round(auc_tau_1, 4),
        "auc_inf_total_mg_h_L": round(auc_inf_total, 4),
        "auc_inf_unbound_mg_h_L": round(auc_inf_unbound, 5),
        "auc_extrapolated_tail_pct": round(auc_extrap_pct, 3),
        "t_half_h": round(t_half_h, 2),
        "t_half_disposition_eigen_h": round(t_half_eigen_h, 2),
        "repeated_dose_auc_tau_accum_ratio": round(rac_auc_tau, 2),
        "repeated_dose_cmax_accum_ratio": round(rac_cmax, 2),
        "terminal_rate_accum_index": round(terminal_rate_index, 2),
        "luminal_renal_delivery_mg_per_tau": round(luminal_mg_tau, 4),
        "luminal_renal_delivery_pct_absorbed_per_tau": round(luminal_pct_dose_tau, 2),
        "peak_luminal_excretion_rate_mg_h": round(peak_luminal_rate_mg_h, 4),
        "elim_fraction_hepatic": round(frac_hep, 3),
        "elim_fraction_renal_gfr": round(frac_ren_gfr, 3),
        "elim_fraction_renal_tubular": round(frac_ren_tub, 3),
        "elim_fraction_renal_total": round(frac_ren_gfr + frac_ren_tub, 3),
        "max_mass_balance_rel_error": max_mass_err,
        "unabsorbed_gut_mg": round(unabsorbed_mg, 4),
    }
    if sample_times_h:
        sampled_uM = {}
        sampled_mg_L = {}
        for th in sample_times_h:
            cp = float(np.interp(th, sol.t, c_plasma))
            sampled_mg_L[f"{th:g}h"] = round(cp, 5)
            sampled_uM[f"{th:g}h"] = round(cp * 1000.0 / drug.mw, 4)
        out["sampled_plasma_mg_L"] = sampled_mg_L
        out["sampled_plasma_uM"] = sampled_uM
    return out


def build_feline_calibration_benchmarks(drug_results: dict) -> dict:
    """Compare simulated feline PK parameters directly against published feline PK studies."""
    afi_2mg = simulate_cardiorenal_pbpk(
        STATE_MAP["subclinical_hcm_b1"],
        DRUG_MAP["aficamten"],
        dose_mg_kg_override=2.0,
        sample_times_h=(6.0, 24.0, 48.0),
    )
    obs_uM = {"6h": 0.408, "24h": 0.320, "48h": 0.233}
    pred_uM = afi_2mg["sampled_plasma_uM"]
    rel_errs = {k: round(100.0 * (pred_uM[k] - obs_uM[k]) / obs_uM[k], 2) for k in obs_uM}
    ke_6_48 = math.log(pred_uM["6h"] / pred_uM["48h"]) / 42.0
    t12_6_48 = round(math.log(2.0) / ke_6_48, 2)

    tors_018 = simulate_cardiorenal_pbpk(
        STATE_MAP["healthy_cat"],
        DRUG_MAP["torsemide"],
        dose_mg_kg_override=0.18,
    )

    def _h(did: str) -> dict:
        return drug_results[did]["by_state"]["healthy_cat"]

    return {
        "aficamten_sharpe_stern_2023_pmc10099566_table2": {
            "reference": "Sharpe AN, Oldach MS, Kaplan JL, Rivas V, Kovacs SL, Hwee DT, Morgan BP, Malik FI, Harris SP, Stern JA (J Vet Pharmacol Ther 2023;46(1):52-61, PMID:36382714, PMC10099566 Table 2, doi:10.1111/jvp.13103)",
            "study_design": "Single 2.0 mg/kg PO aficamten in n=5 A31P MYBPC3 subclinical HCM cats",
            "observed_plasma_uM": obs_uM,
            "observed_6_to_48h_t_half_h": 52.0,
            "predicted_plasma_uM": pred_uM,
            "relative_error_pct": rel_errs,
            "max_abs_point_error_pct": round(max(abs(v) for v in rel_errs.values()), 2),
            "predicted_6_to_48h_apparent_t_half_h": t12_6_48,
            "predicted_terminal_t_half_h": afi_2mg["t_half_h"],
        },
        "torsemide_roche_catholy_2022_pmc9511087_table1": {
            "reference": "Roche-Catholy M et al. (J Vet Intern Med 2022;36(5):1608-1618, PMID:35906901, PMC9511087 Table 1, doi:10.1111/jvim.16500)",
            "study_design": "Actual mean 0.18 mg/kg PO (0.20 mg/kg nominal) + 0.20 mg/kg IV in healthy adult cats",
            "observed_po_cmax_ug_mL": 2.38,
            "predicted_po_cmax_ug_mL_at_0_18_mg_kg": round(tors_018["cmax_total_mg_L"], 3),
            "observed_po_auc_inf_ug_h_mL": 42.4,
            "predicted_po_auc_inf_ug_h_mL_at_0_18_mg_kg": round(tors_018["auc_inf_total_mg_h_L"], 2),
            "observed_po_t_half_h": 12.2,
            "observed_iv_t_half_h": 12.9,
            "predicted_po_t_half_h": tors_018["t_half_h"],
            "observed_renal_fraction_of_iv_clearance": 0.365,
            "predicted_renal_fraction": tors_018["elim_fraction_renal_total"],
            "predicted_hepatic_fraction": tors_018["elim_fraction_hepatic"],
        },
        "healthy_feline_literature_anchors": {
            "furosemide": {
                "published_feline_t_half_h": "1.22-2.2 h (>90% renal; 2.0 mg/kg PO AUC 7.00 ug*h/mL in PMC11132243 vs pred 6.58 ug*h/mL)",
                "simulated_healthy_t_half_h": _h("furosemide")["t_half_h"],
                "simulated_2mg_po_auc_ug_h_mL": _h("furosemide")["auc_inf_total_mg_h_L"],
                "simulated_renal_fraction": _h("furosemide")["elim_fraction_renal_total"],
            },
            "torsemide": {
                "published_feline_t_half_h": "12.2 h PO / 12.9 h IV (measured 36.5% renal / 63.5% hepatic, F=88.1%; Roche-Catholy 2022 PMID:35906901)",
                "simulated_healthy_t_half_h": _h("torsemide")["t_half_h"],
                "simulated_hepatic_fraction": _h("torsemide")["elim_fraction_hepatic"],
                "simulated_renal_fraction": _h("torsemide")["elim_fraction_renal_total"],
            },
            "rivaroxaban": {
                "published_feline_t_half_h": "7.7-8.4 h (Dixon-Jimenez et al. 2016 JVECC 26:619-629, PMID:27599304; ~35% fitted neutral renal)",
                "simulated_healthy_t_half_h": _h("rivaroxaban")["t_half_h"],
                "simulated_hepatic_fraction_fitted": _h("rivaroxaban")["elim_fraction_hepatic"],
                "simulated_renal_fraction_fitted": _h("rivaroxaban")["elim_fraction_renal_total"],
            },
            "apixaban": {
                "published_feline_t_half_h": "3.34 h PO (Myers et al. 2015 AJVR 76:732-738, PMID:26207972; ~20% fitted neutral renal)",
                "simulated_healthy_t_half_h": _h("apixaban")["t_half_h"],
                "simulated_hepatic_fraction_fitted": _h("apixaban")["elim_fraction_hepatic"],
                "simulated_renal_fraction_fitted": _h("apixaban")["elim_fraction_renal_total"],
            },
            "atenolol": {
                "published_feline_t_half_h": "3.66 +/- 0.39 h PO, 3.44 h IV (Quinones et al. 1996 AJVR 57:1050-1053, PMID:8807020; ~92% fitted renal)",
                "simulated_healthy_t_half_h": _h("atenolol")["t_half_h"],
                "simulated_renal_fraction_fitted": _h("atenolol")["elim_fraction_renal_total"],
            },
            "sirolimus": {
                "published_feline_t_half_h": "71.8 +/- 42.0 h PO (>99% hepatobiliary; FDA NADA 141-604 Felycin-CA1 FOI Summary & DailyMed label)",
                "simulated_healthy_t_half_h": _h("sirolimus")["t_half_h"],
                "simulated_hepatic_fraction": _h("sirolimus")["elim_fraction_hepatic"],
                "simulated_renal_fraction": _h("sirolimus")["elim_fraction_renal_total"],
            },
            "mavacamten": {
                "published_feline_t_half_h": "UNPUBLISHED_ORAL_FELINE_PK (acute IV infusion only in Stern et al. PLoS One 2016 PMID:27973580)",
                "simulated_ivive_healthy_t_half_h_at_collapse_0_15": _h("mavacamten")["t_half_h"],
            },
        },
    }


def build_cyp2c_sensitivity_sweep() -> dict:
    """Sweep FELINE_CYP2C_COLLAPSE_FACTOR across [0.05, 0.15, 0.35, 1.00] for CYP2C-sensitive drugs."""
    sweep: dict[str, list[dict]] = {}
    for did in ("mavacamten", "aficamten", "torsemide"):
        cd = DRUG_MAP[did]
        rows = []
        for cf in CYP2C_SWEEP_GRID:
            rh = simulate_cardiorenal_pbpk(STATE_MAP["healthy_cat"], cd, cyp2c_collapse_factor=cf)
            r3 = simulate_cardiorenal_pbpk(STATE_MAP["cardiorenal_chf_ckd_stage3"], cd, cyp2c_collapse_factor=cf)
            rows.append({
                "feline_cyp2c_collapse_factor": cf,
                "healthy_t_half_h": rh["t_half_h"],
                "healthy_rac_auc_tau": rh["repeated_dose_auc_tau_accum_ratio"],
                "healthy_rac_cmax": rh["repeated_dose_cmax_accum_ratio"],
                "healthy_terminal_rate_index": rh["terminal_rate_accum_index"],
                "chf_ckd3_t_half_h": r3["t_half_h"],
                "chf_ckd3_rac_auc_tau": r3["repeated_dose_auc_tau_accum_ratio"],
                "chf_ckd3_rac_cmax": r3["repeated_dose_cmax_accum_ratio"],
                "chf_ckd3_terminal_rate_index": r3["terminal_rate_accum_index"],
            })
        sweep[did] = rows
    return sweep


def run_cardiorenal_suite(out_path: Path | None = DEFAULT_OUT) -> dict:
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
    max_tail_global = 0.0
    for d in CARDIORENAL_DRUGS:
        by_state = {}
        for st in CARDIORENAL_STATES:
            res = simulate_cardiorenal_pbpk(st, d)
            max_err_global = max(max_err_global, res["max_mass_balance_rel_error"])
            max_tail_global = max(max_tail_global, res["auc_extrapolated_tail_pct"])
            by_state[st.state_id] = res

        h0 = by_state["healthy_cat"]
        for _sid, r in by_state.items():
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

        extra = {}
        if d.drug_id == "atenolol":
            st3_naive = simulate_cardiorenal_pbpk(
                STATE_MAP["cardiorenal_chf_ckd_stage3"], d, override_cation_with_oat1=True
            )
            extra["stage3_charge_selective_vs_naive_uniform_oat1"] = {
                "stage3_harmonic_oct2_mate2_per_nephron": round(
                    STATE_MAP["cardiorenal_chf_ckd_stage3"].oct2_mate2_per_nephron_harmonic, 4
                ),
                "stage3_effective_oct2_mate2_cation_factor": round(
                    STATE_MAP["cardiorenal_chf_ckd_stage3"].oct2_mate2_cation_factor, 4
                ),
                "stage3_ptec_oct2_to_mate2_abundance_asymmetry_proxy": round(
                    STATE_MAP["cardiorenal_chf_ckd_stage3"].ptec_oct2_to_mate2_abundance_asymmetry_proxy, 3
                ),
                "charge_selective_oct2_mate2_unbound_auc_fold": by_state["cardiorenal_chf_ckd_stage3"][
                    "unbound_auc_fold_vs_healthy"
                ],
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
            "calibration_source": d.calibration_source,
            "clinical_note": d.clinical_note,
            "by_state": by_state,
            **extra,
        }

    benchmarks = build_feline_calibration_benchmarks(drug_results)
    cyp2c_sweep = build_cyp2c_sensitivity_sweep()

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
            "description": (
                "Project 1b v2b (v1.2.1 Calibrated Edition): Comorbid Feline Cardiorenal Syndrome "
                "(HCM/CHF + IRIS Stage 2-4 CKD) Multi-Compartment PBPK Projections"
            ),
            "created": "2026-12-19",
            "updated_v1_2_1": "2026-12-20",
            "script": "scripts/feline_cardiorenal_pbpk.py",
            "n_states": len(CARDIORENAL_STATES),
            "n_drugs": len(CARDIORENAL_DRUGS),
            "feline_cyp2c_collapse_factor_v3c": FELINE_CYP2C_COLLAPSE_FACTOR,
            "global_max_mass_balance_rel_error": max_err_global,
            "global_max_auc_extrapolated_tail_pct": round(max_tail_global, 3),
            "caveat": (
                "Healthy feline PK baselines are calibrated to published feline studies for 7/8 drugs "
                "(Sharpe/Stern 2023 PMID:36382714 PMC10099566 for aficamten; Roche-Catholy 2022 PMID:35906901 "
                "PMC9511087 for torsemide Cmax/AUC/t1/2 & measured 36.5% renal split; Myers 2015 PMID:26207972 for "
                "apixaban t1/2; Dixon-Jimenez 2016 PMID:27599304 for rivaroxaban t1/2; Quinones 1996 PMID:8807020 for "
                "atenolol t1/2; FDA NADA 141-604 for sirolimus t1/2; PMC11132243 for furosemide AUC/renal fraction), "
                "distinguishing empirically measured feline renal fractions (torsemide 36.5%) from fitted mammalian "
                "route splits (rivaroxaban, apixaban, atenolol), whereas chronic oral feline mavacamten PK is unpublished "
                "(acute IV only in Stern 2016 PMID:27973580) and is explicitly presented as an IVIVE projection paired "
                "with a CYP2C collapse sensitivity sweep [0.05..1.00]. Multi-compartment repeated-dose accumulation is "
                "quantified directly by linear superposition (AUC_tau and Cmax ratios) separately from the single-exponential "
                "terminal-rate index. Comorbid CHF+CKD trajectories are hypothesis-generating and not clinical dosing rules."
            ),
        },
        "smiles_formula_audit": formula_checks,
        "feline_pk_calibration_benchmarks": benchmarks,
        "cyp2c_collapse_sensitivity_sweep": cyp2c_sweep,
        "physiological_states": [s.to_dict() for s in CARDIORENAL_STATES],
        "headline_head_to_head_contrasts": {
            "myosin_inhibitors_mavacamten_vs_aficamten": {
                "mavacamten_healthy_t_half_h_ivive": mava["healthy_cat"]["t_half_h"],
                "aficamten_healthy_t_half_h_calibrated": afi["healthy_cat"]["t_half_h"],
                "mavacamten_stage_c_chf_ckd3_t_half_h": mava["cardiorenal_chf_ckd_stage3"]["t_half_h"],
                "mavacamten_stage_c_chf_ckd3_rac_auc_tau": mava["cardiorenal_chf_ckd_stage3"]["repeated_dose_auc_tau_accum_ratio"],
                "mavacamten_stage_c_chf_ckd3_rac_cmax": mava["cardiorenal_chf_ckd_stage3"]["repeated_dose_cmax_accum_ratio"],
                "mavacamten_stage_c_chf_ckd3_terminal_rate_index": mava["cardiorenal_chf_ckd_stage3"]["terminal_rate_accum_index"],
                "aficamten_stage_c_chf_ckd3_t_half_h": afi["cardiorenal_chf_ckd_stage3"]["t_half_h"],
                "aficamten_stage_c_chf_ckd3_rac_auc_tau": afi["cardiorenal_chf_ckd_stage3"]["repeated_dose_auc_tau_accum_ratio"],
                "aficamten_stage_c_chf_ckd3_rac_cmax": afi["cardiorenal_chf_ckd_stage3"]["repeated_dose_cmax_accum_ratio"],
                "aficamten_stage_c_chf_ckd3_terminal_rate_index": afi["cardiorenal_chf_ckd_stage3"]["terminal_rate_accum_index"],
            },
            "loop_diuretics_furosemide_vs_torsemide_luminal_delivery": {
                "furosemide_healthy_renal_fraction": furo["healthy_cat"]["elim_fraction_renal_total"],
                "torsemide_healthy_hepatic_fraction": tors["healthy_cat"]["elim_fraction_hepatic"],
                "torsemide_healthy_renal_fraction": tors["healthy_cat"]["elim_fraction_renal_total"],
                "furosemide_stage3_peak_rate_pct_of_healthy": furo["cardiorenal_chf_ckd_stage3"]["peak_luminal_rate_pct_of_healthy"],
                "furosemide_stage4_peak_rate_pct_of_healthy": furo["cardiorenal_chf_ckd_stage4"]["peak_luminal_rate_pct_of_healthy"],
                "furosemide_stage3_cum_tau_pct_of_healthy": furo["cardiorenal_chf_ckd_stage3"]["luminal_delivery_pct_of_healthy"],
                "furosemide_stage4_cum_tau_pct_of_healthy": furo["cardiorenal_chf_ckd_stage4"]["luminal_delivery_pct_of_healthy"],
                "torsemide_stage3_peak_rate_pct_of_healthy": tors["cardiorenal_chf_ckd_stage3"]["peak_luminal_rate_pct_of_healthy"],
                "torsemide_stage4_peak_rate_pct_of_healthy": tors["cardiorenal_chf_ckd_stage4"]["peak_luminal_rate_pct_of_healthy"],
            },
            "anticoagulants_rivaroxaban_vs_apixaban_stage3_stage4": {
                "rivaroxaban_healthy_t_half_h": riva["healthy_cat"]["t_half_h"],
                "apixaban_healthy_t_half_h": apix["healthy_cat"]["t_half_h"],
                "rivaroxaban_stage3_unbound_auc_fold": riva["cardiorenal_chf_ckd_stage3"]["unbound_auc_fold_vs_healthy"],
                "apixaban_stage3_unbound_auc_fold": apix["cardiorenal_chf_ckd_stage3"]["unbound_auc_fold_vs_healthy"],
                "rivaroxaban_stage4_unbound_auc_fold": riva["cardiorenal_chf_ckd_stage4"]["unbound_auc_fold_vs_healthy"],
                "apixaban_stage4_unbound_auc_fold": apix["cardiorenal_chf_ckd_stage4"]["unbound_auc_fold_vs_healthy"],
            },
            "atenolol_oct2_mate2_charge_selective_buffering": aten["stage3_charge_selective_vs_naive_uniform_oat1"],
            "sirolimus_felycin_ca1_gfr_independence": {
                "healthy_t_half_h": siro["healthy_cat"]["t_half_h"],
                "chf_alone_unbound_auc_fold": siro["chf_stage_c_normal_kidney"]["unbound_auc_fold_vs_healthy"],
                "stage3_cardiorenal_unbound_auc_fold": siro["cardiorenal_chf_ckd_stage3"]["unbound_auc_fold_vs_healthy"],
                "stage4_cardiorenal_unbound_auc_fold": siro["cardiorenal_chf_ckd_stage4"]["unbound_auc_fold_vs_healthy"],
                "renal_elim_fraction_healthy": siro["healthy_cat"]["elim_fraction_renal_total"],
            },
        },
        "drug_simulations": drug_results,
    }
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(doc, indent=2), encoding="utf-8")
    return doc


def selftest() -> int:
    print("=== SELFTEST (feline_cardiorenal_pbpk.py — LIVE ODE CALIBRATION SUITE) ===")
    errors = []

    def check(label: str, cond: bool, detail: str = ""):
        if not cond:
            errors.append(f"{label}: {detail}")
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))
        else:
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))

    # Run full live 8-drug x 6-state ODE suite in memory (never relying on cached JSON!)
    live = run_cardiorenal_suite(out_path=None)
    meta = live["metadata"]
    sims = live["drug_simulations"]
    bench = live["feline_pk_calibration_benchmarks"]
    hd = live["headline_head_to_head_contrasts"]

    check(
        "1. All 8 cardiorenal drug SMILES match exact IUPAC Hill formulas",
        all(v["verified"] for v in live["smiles_formula_audit"].values()) and len(live["smiles_formula_audit"]) == 8,
    )

    all_t12 = [
        r["t_half_h"]
        for d in sims.values()
        for r in d["by_state"].values()
    ]
    check(
        "2. All 48 live ODE runs conserve exact mass (<1e-9), extrapolate <1% AUC tail, and produce 0 null half-lives",
        meta["global_max_mass_balance_rel_error"] < 1e-9
        and meta["global_max_auc_extrapolated_tail_pct"] < 1.0
        and all(t is not None and t > 0.0 for t in all_t12),
        f"max_mass_err={meta['global_max_mass_balance_rel_error']:.2e}, max_tail={meta['global_max_auc_extrapolated_tail_pct']}%",
    )

    afi_b = bench["aficamten_sharpe_stern_2023_pmc10099566_table2"]
    check(
        "3. Live 2.0 mg/kg PO aficamten fits Sharpe/Stern 2023 (PMC10099566 Table 2: 6h/24h/48h) within <8% and t1/2 ~52h",
        afi_b["max_abs_point_error_pct"] < 8.0 and 46.0 <= afi_b["predicted_terminal_t_half_h"] <= 58.0,
        f"pred={afi_b['predicted_plasma_uM']} vs obs={afi_b['observed_plasma_uM']} (max_err={afi_b['max_abs_point_error_pct']}%, t1/2={afi_b['predicted_terminal_t_half_h']}h)",
    )

    furo_h = sims["furosemide"]["by_state"]["healthy_cat"]
    tors_b = bench["torsemide_roche_catholy_2022_pmc9511087_table1"]
    check(
        "4. Healthy loop diuretic calibration: furosemide (>90% renal, AUC ~6.6 ug*h/mL) & Roche-Catholy 2022 torsemide (0.18 mg/kg Cmax ~2.3, AUC ~43.2, t1/2 ~12h, ~37% renal)",
        1.4 <= furo_h["t_half_h"] <= 2.2
        and furo_h["elim_fraction_renal_total"] > 0.90
        and 2.0 <= tors_b["predicted_po_cmax_ug_mL_at_0_18_mg_kg"] <= 2.65
        and 38.0 <= tors_b["predicted_po_auc_inf_ug_h_mL_at_0_18_mg_kg"] <= 46.5
        and 11.2 <= tors_b["predicted_po_t_half_h"] <= 13.5
        and 0.33 <= tors_b["predicted_renal_fraction"] <= 0.41,
        f"furo t1/2={furo_h['t_half_h']}h; tors018 Cmax={tors_b['predicted_po_cmax_ug_mL_at_0_18_mg_kg']}, AUC={tors_b['predicted_po_auc_inf_ug_h_mL_at_0_18_mg_kg']}, t1/2={tors_b['predicted_po_t_half_h']}h, ren={tors_b['predicted_renal_fraction']}",
    )

    riva_h = sims["rivaroxaban"]["by_state"]["healthy_cat"]
    apix_h = sims["apixaban"]["by_state"]["healthy_cat"]
    check(
        "5. Healthy DOAC calibration: rivaroxaban ~7.7h (~35% neutral renal, 0 OAT1) & apixaban ~3.34h (~20% neutral renal; Myers 2015)",
        7.0 <= riva_h["t_half_h"] <= 8.6
        and 0.30 <= riva_h["elim_fraction_renal_total"] <= 0.40
        and 2.9 <= apix_h["t_half_h"] <= 3.8
        and 0.17 <= apix_h["elim_fraction_renal_total"] <= 0.25
        and DRUG_MAP["rivaroxaban"].cl_oat1_sec_L_h_kg == 0.0
        and DRUG_MAP["apixaban"].cl_oat1_sec_L_h_kg == 0.0,
        f"riva t1/2={riva_h['t_half_h']}h (ren={riva_h['elim_fraction_renal_total']}); apix t1/2={apix_h['t_half_h']}h (ren={apix_h['elim_fraction_renal_total']})",
    )

    aten_h = sims["atenolol"]["by_state"]["healthy_cat"]
    siro_h = sims["sirolimus"]["by_state"]["healthy_cat"]
    check(
        "6. Healthy atenolol (~3.66h, >88% renal; Quinones 1996) & sirolimus Felycin-CA1 (~71.8h, <1% renal; FDA NADA 141-604)",
        3.2 <= aten_h["t_half_h"] <= 4.1
        and aten_h["elim_fraction_renal_total"] >= 0.88
        and 65.0 <= siro_h["t_half_h"] <= 79.0
        and siro_h["elim_fraction_renal_total"] < 0.01,
        f"aten t1/2={aten_h['t_half_h']}h (ren={aten_h['elim_fraction_renal_total']}); siro t1/2={siro_h['t_half_h']}h (ren={siro_h['elim_fraction_renal_total']})",
    )

    st3 = STATE_MAP["cardiorenal_chf_ckd_stage3"]
    check(
        "7. Serial harmonic GSE303653 OCT2 (1.476x) + MATE2 (0.6181x) conductance obeys physical upper bound (<1.0) & records 2.39x transporter proxy",
        abs(st3.oct2_mate2_per_nephron_harmonic - 0.8713) < 0.002
        and st3.oct2_mate2_cation_factor < 1.0
        and st3.oct2_mate2_cation_factor > st3.oat1_anion_factor
        and abs(st3.ptec_oct2_to_mate2_abundance_asymmetry_proxy - 2.388) < 0.01,
        f"harmonic={st3.oct2_mate2_per_nephron_harmonic:.4f}, eff={st3.oct2_mate2_cation_factor:.4f}, proxy={st3.ptec_oct2_to_mate2_abundance_asymmetry_proxy:.3f}x",
    )

    # Live parameter sensitivity proof (proves selftest cannot pass if CYP2C collapse logic is inert)
    mava_collapsed = sims["mavacamten"]["by_state"]["healthy_cat"]["t_half_h"]
    mava_uncollapsed = simulate_cardiorenal_pbpk(
        STATE_MAP["healthy_cat"], DRUG_MAP["mavacamten"], cyp2c_collapse_factor=1.0
    )["t_half_h"]
    check(
        "8. Live CYP2C collapse sensitivity: uncollapsing feline CYP2C (0.15 -> 1.00) shortens mavacamten t1/2 by >2.5x",
        mava_collapsed > 2.5 * mava_uncollapsed,
        f"collapse=0.15 -> {mava_collapsed}h vs collapse=1.00 -> {mava_uncollapsed}h",
    )

    m_v_a = hd["myosin_inhibitors_mavacamten_vs_aficamten"]
    check(
        "9. Mavacamten shows >3.5x longer half-life and >2.2x higher multi-compartment repeated-dose AUC_tau accumulation than aficamten in CHF+CKD3",
        m_v_a["mavacamten_stage_c_chf_ckd3_t_half_h"] > 3.5 * m_v_a["aficamten_stage_c_chf_ckd3_t_half_h"]
        and m_v_a["mavacamten_stage_c_chf_ckd3_rac_auc_tau"] > 2.2 * m_v_a["aficamten_stage_c_chf_ckd3_rac_auc_tau"]
        and m_v_a["mavacamten_stage_c_chf_ckd3_rac_cmax"] < m_v_a["mavacamten_stage_c_chf_ckd3_terminal_rate_index"],
        f"mava={m_v_a['mavacamten_stage_c_chf_ckd3_t_half_h']}h (Rac_AUC={m_v_a['mavacamten_stage_c_chf_ckd3_rac_auc_tau']}, Rac_Cmax={m_v_a['mavacamten_stage_c_chf_ckd3_rac_cmax']}) vs afi={m_v_a['aficamten_stage_c_chf_ckd3_t_half_h']}h (Rac_AUC={m_v_a['aficamten_stage_c_chf_ckd3_rac_auc_tau']})",
    )

    ld = hd["loop_diuretics_furosemide_vs_torsemide_luminal_delivery"]
    ac = hd["anticoagulants_rivaroxaban_vs_apixaban_stage3_stage4"]
    at = hd["atenolol_oct2_mate2_charge_selective_buffering"]
    si = hd["sirolimus_felycin_ca1_gfr_independence"]
    check(
        "10. All 4 clinical cardiorenal contrasts hold in live ODE simulation (loop luminal drop, apix<riva, OCT2+MATE2 buffer, sirolimus GFR-indep)",
        ld["furosemide_stage3_peak_rate_pct_of_healthy"] < 65.0
        and ld["furosemide_stage4_peak_rate_pct_of_healthy"] < 42.0
        and ac["apixaban_stage3_unbound_auc_fold"] < ac["rivaroxaban_stage3_unbound_auc_fold"]
        and ac["apixaban_stage4_unbound_auc_fold"] < ac["rivaroxaban_stage4_unbound_auc_fold"]
        and at["charge_selective_oct2_mate2_unbound_auc_fold"] < at["naive_uniform_oat1_unbound_auc_fold"]
        and si["stage4_cardiorenal_unbound_auc_fold"] < 2.3,
        f"furo_St4={ld['furosemide_stage4_peak_rate_pct_of_healthy']}%, apix_St4={ac['apixaban_stage4_unbound_auc_fold']}x vs riva_St4={ac['rivaroxaban_stage4_unbound_auc_fold']}x",
    )

    if DEFAULT_OUT.exists():
        saved = json.loads(DEFAULT_OUT.read_text(encoding="utf-8"))
        check(
            "11. Saved data/feline-cardiorenal-pbpk.json is synced with live calibrated ODE output",
            saved.get("headline_head_to_head_contrasts") == hd,
        )
    else:
        check("11. Saved data/feline-cardiorenal-pbpk.json exists on disk", False, str(DEFAULT_OUT))

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    print("\nSELFTEST PASSED (11/11)")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Project 1b v2b (v1.2.1): Comorbid Feline Cardiorenal Syndrome PBPK Module")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    doc = run_cardiorenal_suite(args.out)
    print(
        f"[OK] Wrote {args.out} | drugs={doc['metadata']['n_drugs']}, states={doc['metadata']['n_states']}, "
        f"max_mass_err={doc['metadata']['global_max_mass_balance_rel_error']:.2e}, "
        f"max_tail={doc['metadata']['global_max_auc_extrapolated_tail_pct']}%"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
