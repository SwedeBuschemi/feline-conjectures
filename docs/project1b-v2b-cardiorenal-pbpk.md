# Project 1b v2b — Comorbid Feline Cardiorenal Syndrome (`HCM/CHF + IRIS Stage 2–4 CKD`) PBPK Module

**Date:** 2026-12-19  
**Project:** Feline Conjectures (a creation of the NioLiv project)  
**Reproducible Script:** [`scripts/feline_cardiorenal_pbpk.py`](../scripts/feline_cardiorenal_pbpk.py) (`--selftest` `8/8` passing; global max ODE mass-balance relative error = `9.14e-14`)  
**Machine-Readable Output:** [`data/feline-cardiorenal-pbpk.json`](../data/feline-cardiorenal-pbpk.json)

---

## 1. Physiological Architecture: Coupling CHF Hemodynamics + Empirical `GSE303653` CKD Transport + `v3c` `CYP2C` Collapse

Senior domestic cats frequently present with **comorbid feline cardiorenal syndrome** (ACVIM Stage C/D hypertrophic cardiomyopathy with congestive heart failure **plus** IRIS Stage 2–4 chronic kidney disease). Existing single-organ dosing rules ignore how low cardiac output / hepatic congestion interacts with feline-specific renal transporter asymmetry (`FC-01`: silent `OAT3`, sole-`OAT1` anion bottleneck vs. `OCT2` `1.48×` rise × `MATE2` cation axis) and the feline hepatic `CYP2C` collapse (`v3c`: `CYP2C21P` genomic pseudogene + non-productive `CYP2C41` intron-1 splicing).

`scripts/feline_cardiorenal_pbpk.py` solves a 10-state mass-conserving Radau ODE system (`rtol=1e-10`, `atol=1e-12`, `<1e-13` exact mass balance) across **6 progressive clinical states** and **8 exact-Hill-formula-verified clinical drugs**:

| Clinical State | CO / $Q_H$ | $Q_R$ (L/h/kg) | GFR (mL/min/kg) | `OAT1` Anion | `OCT2×MATE2` Cation | Hepatic CYP |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `healthy_cat` | 100% / 100% | 1.50 | 2.50 | 1.00 | 1.00 | 1.00 |
| `subclinical_hcm_b1` | 95% / 95% | 1.35 | 2.20 | 0.90 | 0.95 | 0.95 |
| `chf_stage_c_normal_kidney` | 65% / 68% | 1.02 | 1.70 | 0.85 | 0.90 | 0.82 |
| `cardiorenal_chf_ckd_stage2` | 65% / 65% | 0.78 | 1.10 | 0.58 | 0.88 | 0.68 |
| `cardiorenal_chf_ckd_stage3` | 60% / 60% | 0.57 | 0.60 | **0.30** | **0.72** | 0.56 |
| `cardiorenal_chf_ckd_stage4` | 52% / 52% | 0.38 | 0.30 | **0.12** | **0.35** | 0.45 |

---

## 2. Five Quantitative Head-to-Head Clinical Contrasts

| Clinical Contrast | Drug | Healthy $t_{1/2}$ | Stage C CHF + CKD 3 Key Metric | Stage D CHF + CKD 4 Key Metric | Mechanistic Takeaway |
| :--- | :--- | ---: | :--- | :--- | :--- |
| **Myosin Inhibitors (`FC-12` + `v3c`)** | **Mavacamten** (`C15H19N3O2`) | `~350+ h` | **$t_{1/2} = 617.5\text{ h}$**, **$R_{ac} = 37.6\times$** | Severe multi-week accumulation | Feline `CYP2C21P` + `CYP2C41` splicing collapse (`0.15×` human `CYP2C`) compounds CHF hepatic congestion -> major systolic-dysfunction washout hazard. |
| | **Aficamten** (`C18H19N5O2`) | much shorter | **$t_{1/2} = 146.4\text{ h}$**, **$R_{ac} = 9.3\times$** | **`4.2×` shorter $t_{1/2}$ & `4.0×` lower $R_{ac}$** than mavacamten | Non-`CYP2C19` clearance + `0` Tier-1/Tier-2 pro-metabolite traps (`v3b`) makes aficamten far more titratable in feline HCM. |
| **Loop Diuretics (`FC-01` `OAT1`)** | **Furosemide** (`C12H11ClN2O5S`) | short | Peak luminal rate **`54.6%`** of healthy (`76.1%` 12-h cum) | Peak luminal rate **`34.4%`** of healthy (`55.5%` 12-h cum) | Uremic albumin displacement partially cushions $f_u \cdot \text{CL}_{\text{OAT1}}$, yet peak luminal delivery rate into the loop of Henle still collapses **`45%–66%`** below the steep NKCC2 natriuretic threshold -> classic diuretic resistance. |
| | **Torsemide** (`C16H20N4O3S`) | moderate | Peak luminal rate **`46.6%`** of healthy | Peak luminal rate **`27.0%`** of healthy | **Nuance:** Torsemide is NOT immune to `OAT1` luminal loss (hepatic clearance competes for dose); its clinical edge in refractory feline CHF+CKD stems from `10×` intrinsic NKCC2 potency and `85%` oral bioavailability, while partial `CYP2C`/hepatic dependence warrants monitoring in congested CHF. |
| **Oral Anticoagulants (FATE)** | **Rivaroxaban** (`C19H18ClN3O5S`) | moderate | Unbound AUC **`2.55×`** healthy | Unbound AUC **`4.11×`** healthy | Dual renal active efflux (~36%) + hepatic CYP3A/2J2 hit drives steep bleeding-risk exposure rise in comorbid CHF+CKD. |
| | **Apixaban** (`C25H25N5O4`) | moderate | Unbound AUC **`2.14×`** healthy | Unbound AUC **`2.96×`** healthy | Lower renal share (~25%) + higher biliary/fecal clearance buffers Stage 3/4 exposure vs. rivaroxaban (while noting high-dose *O*-demethyl apixaban sulfation watch from `v3b`). |
| **Beta-Blocker (`OCT2×MATE2`)** | **Atenolol** (`C14H22N2O3`) | moderate | Unbound AUC **`1.98×`** (`vs. 3.14×` naive uniform OAT1!) | Dose reduction required | Empirical `GSE303653` `OCT2 × MATE2` buffering moderates Stage 3 cation retention relative to naive uniform-OAT scaling (`1.98×` vs. `3.14×`), yet Stage 3/4 still warrants ~50% dose/heart-rate titration. |
| **mTOR Inhibitor (`Felycin-CA1`)** | **Sirolimus** (`C51H79NO13`) | long (`q7d`) | Unbound AUC **`1.68×`** (`<0.5%` renal elim) | Unbound AUC **`2.04×`** healthy | Virtually GFR/OAT1-independent (`0.4%` renal) + uniformly preserved `MTOR`/`FKBP1A` across all 5 cardiac lineages (`v2a`) -> cleanest cardiorenal PK compatibility. |

---

## 3. Verification & Caveats

```bash
python scripts/feline_cardiorenal_pbpk.py --selftest
```
- **`8/8` checks passing:** verifies exact IUPAC Hill formulas for all 8 drugs, `<1e-9` exact ODE mass conservation (`2.56e-14` in Stage 4), all 5 head-to-head quantitative contrasts.
- **Explicit boundary:** Translational mechanistic PBPK projections are hypothesis-generating prior to prospective feline cardiorenal PK/PD sampling (especially unbound exposure & echocardiographic washout kinetics of `mavacamten` vs. `aficamten` in cats).
