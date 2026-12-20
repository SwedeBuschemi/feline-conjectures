# Project 1b v2b (`v1.2.1` Calibrated Edition) — Comorbid Feline Cardiorenal Syndrome (`HCM/CHF + IRIS Stage 2–4 CKD`) PBPK Module

**Date:** 2026-12-19 (`v1.2.1` calibration & biophysical errata update: `2026-12-20`)  
**Project:** Feline Conjectures (a creation of the NioLiv project)  
**Reproducible Script:** [`scripts/feline_cardiorenal_pbpk.py`](../scripts/feline_cardiorenal_pbpk.py) (live ODE `--selftest` `11/11` passing; global max ODE mass-balance relative error = `9.03e-14`; max extrapolated $\text{AUC}_\infty$ tail = `0.28%`; `0` null half-lives across all 48 trajectories)  
**Machine-Readable Output:** [`data/feline-cardiorenal-pbpk.json`](../data/feline-cardiorenal-pbpk.json)

> **`v1.2.1` Calibration & Biophysical Errata Summary:**
> 1. **Published Feline PK Calibration (`7/8` drugs anchored to feline literature; measured vs. fitted route splits distinguished):** Calibrated healthy feline PK directly against **Sharpe, Oldach, Kaplan, Rivas, Kovacs, Hwee, Morgan, Malik, Harris & Stern 2023** (*J Vet Pharmacol Ther* 46(1):52–61, `PMID:36382714`, `PMC10099566` Table 2, `doi:10.1111/jvp.13103`: single `2.0 mg/kg` PO **aficamten** in `n=5` `A31P MYBPC3` HCM cats -> `6 h 0.408 µM`, `24 h 0.320 µM`, `48 h 0.233 µM`, empirical $t_{1/2} \approx 52.0\text{ h}$; model reproduces all 3 points within `6.28%` max error and $t_{1/2} = 52.7\text{--}55.4\text{ h}$ at `fm_cyp2c = 0.57`), **Roche-Catholy et al. 2022** (*J Vet Intern Med* 36(5):1608–1618, `PMID:35906901`, `PMC9511087` Table 1: actual mean `0.18 mg/kg` PO **torsemide** -> pred $C_{\max} = 2.30\text{ vs. }2.38\ \mu\text{g/mL}$, $\text{AUC}_\infty = 43.16\text{ vs. }42.4\ \mu\text{g}\cdot\text{h/mL}$, $t_{1/2} = 12.03\text{ vs. }12.2\text{ h}$ PO / `12.9 h` IV, and **`37.1%` renal / `62.9%` hepatic** matching the measured **`36.5%`** feline renal clearance contribution), **Myers et al. 2015** (*Am J Vet Res* 76:732–738, `PMID:26207972`: feline PO **apixaban** $t_{1/2} = 3.34\text{ h}$; `20.2%` fitted neutral renal), **Dixon-Jimenez et al. 2016** (*J Vet Emerg Crit Care* 26:619–629, `PMID:27599304`: feline PO **rivaroxaban** $t_{1/2} = 7.71\text{ h}$; `34.6%` fitted neutral renal), **Quiñones et al. 1996** (*Am J Vet Res* 57:1050–1053, `PMID:8807020`: feline PO **atenolol** $t_{1/2} = 3.66\text{ h}$; `92.4%` fitted renal), **FDA NADA 141-604 (`Felycin-CA1`)** (**sirolimus** $t_{1/2} = 71.82\text{ h}$, `99.9%` hepatobiliary; single-dose perfusion-limited model), and **furosemide** (`2.0 mg/kg` PO $t_{1/2} = 1.77\text{ h}$, $\text{AUC}_\infty = 6.58\text{ vs. }7.00\ \mu\text{g}\cdot\text{h/mL}$ in `PMC11132243`, `95.5%` renal).
> 2. **Multi-Compartment Repeated-Dose Accumulation via Linear Superposition:** Computed steady-state dosing-interval exposure ($R_{\text{ac},\text{AUC}_\tau} = \text{AUC}_{\tau,\text{ss}} / \text{AUC}_{0-\tau,1}$) and peak ($R_{\text{ac},C_{\max}} = C_{\max,\text{ss}} / C_{\max,1}$) accumulation directly from the 7-compartment disposition trajectories via linear superposition, separating them explicitly from the single-exponential terminal-rate index $1/(1 - e^{-k_e \tau})$.
> 3. **Neutral DOAC Tubular Efflux & Serial Harmonic `OCT2 + MATE2` Cation Conductance:** Reserved anionic `OAT1` secretion strictly for organic-anion loop diuretics (`furosemide`, `torsemide`) while routing neutral DOACs (`rivaroxaban`, `apixaban`) via `P-gp`/`BCRP` tubular efflux + GFR, and modeled cationic `atenolol` via serial harmonic `GSE303653` `OCT2 (1.476×) + MATE2 (0.6181×)` conductance (`0.8713`/nephron -> `0.6535` effective Stage 3; recording $\text{OCT2}/\text{MATE2} = \mathbf{2.388\times}$ as a transporter-abundance asymmetry proxy).
> 4. **Explicit IVIVE Boundary & `CYP2C` Sensitivity Sweep for Mavacamten:** Because chronic oral feline `mavacamten` (`MYK-461`) PK is unpublished (acute IV ramp infusion only in Stern JA et al. *PLoS One* 2016 `PMID:27973580`), `mavacamten` is explicitly labeled an IVIVE projection (`fm_cyp2c = 0.82`) swept across `[0.05, 0.15, 0.35, 1.00]`.

---

## 1. Physiological Architecture: Coupling CHF Hemodynamics + Empirical `GSE303653` CKD Transport + `v3c` `CYP2C` Collapse

`scripts/feline_cardiorenal_pbpk.py` solves a 10-state mass-conserving Radau ODE system (`rtol=1e-10`, `atol=1e-12`, `9.03e-14` max mass-balance error, analytical 6-tissue disposition Jacobian cross-check) across **6 progressive clinical states** and **8 exact-Hill-formula-verified clinical drugs**:

| Clinical State | CO / $Q_H$ | $Q_R$ (L/h/kg) | GFR (mL/min/kg) | `OAT1` Anion | Neutral Efflux | Serial `OCT2+MATE2` Cation (`OCT2/MATE2` Proxy) | Hepatic CYP |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `healthy_cat` | 100% / 100% | 1.50 | 2.50 | 1.00 | 1.00 | 1.000 (`1.00×`) | 1.00 |
| `subclinical_hcm_b1` | 95% / 95% | 1.35 | 2.20 | 0.90 | 0.92 | 0.950 (`1.00×`) | 0.95 |
| `chf_stage_c_normal_kidney` | 65% / 68% | 1.02 | 1.70 | 0.85 | 0.85 | 0.900 (`1.00×`) | 0.82 |
| `cardiorenal_chf_ckd_stage2` | 65% / 65% | 0.78 | 1.10 | 0.58 | 0.55 | **0.657** (`2.22×`) | 0.68 |
| `cardiorenal_chf_ckd_stage3` | 60% / 60% | 0.57 | 0.60 | **0.30** | **0.32** | **0.654** (`2.39×`) | 0.56 |
| `cardiorenal_chf_ckd_stage4` | 52% / 52% | 0.38 | 0.30 | **0.12** | **0.15** | **0.349** (`2.39×`) | 0.45 |

---

## 2. Published Feline PK Calibration Benchmarks (`v1.2.1`)

| Drug | Published Feline PK Reference | Published Feline Value | Calibrated Model Output (`healthy_cat` / HCM B1) |
| :--- | :--- | :--- | :--- |
| **Aficamten** (`2.0 mg/kg` PO) | Sharpe, Oldach, Kaplan, ... Stern 2023 (*JVPT* 46:52–61, `PMID:36382714`, `PMC10099566` Table 2) | `6h: 0.408 µM`, `24h: 0.320 µM`, `48h: 0.233 µM` ($t_{1/2} \approx 52.0\text{ h}$) | `6h: 0.403 µM (-1.3%)`, `24h: 0.340 µM (+6.3%)`, `48h: 0.232 µM (-0.5%)`; `6->48h` $t_{1/2} = 52.7\text{ h}$ (`healthy` $52.68\text{ h}$) |
| **Torsemide** (`0.18 mg/kg` actual / `0.20` nom PO) | Roche-Catholy et al. 2022 (*JVIM* 36:1608–1618, `PMID:35906901`, `PMC9511087` Table 1) | PO $t_{1/2} = 12.2\text{ h}$ (IV `12.9 h`), $C_{\max} = 2.38\ \mu\text{g/mL}$, $\text{AUC}_\infty = 42.4\ \mu\text{g}\cdot\text{h/mL}$, **measured `36.5%` renal CL** (`F = 88.1%`) | At `0.18 mg/kg` PO: $C_{\max} = \mathbf{2.30\ \mu\text{g/mL}}$, $\text{AUC}_\infty = \mathbf{43.16\ \mu\text{g}\cdot\text{h/mL}}$, $t_{1/2} = \mathbf{12.03\text{ h}}$, **`37.1%` renal / `62.9%` hepatic** |
| **Furosemide** (`2.0 mg/kg` PO) | Veterinary feline PK (`PMC11132243` `2 mg/kg` PO) | $t_{1/2} \approx 1.22\text{--}2.2\text{ h}$, $\text{AUC}_\infty = 7.00\ \mu\text{g}\cdot\text{h/mL}$, `>90%` renal (`Cmax 3.37 µg/mL`) | $t_{1/2} = \mathbf{1.77\text{ h}}$, $\text{AUC}_\infty = \mathbf{6.58\ \mu\text{g}\cdot\text{h/mL}}$, **`95.5%` renal** (`Cmax 1.73 µg/mL` perfusion-limited $V_{ss}$) |
| **Rivaroxaban** (`0.50 mg/kg` PO) | Dixon-Jimenez et al. 2016 (*JVECC* 26:619–629, `PMID:27599304`) | $t_{1/2} \approx 7.7\text{--}8.4\text{ h}$ (`~35%` renal extrapolated from mammalian P-gp/GFR) | $t_{1/2} = \mathbf{7.71\text{ h}}$, **`65.4%` hepatic / `34.6%` fitted neutral renal** |
| **Apixaban** (`0.25 mg/kg` PO) | Myers et al. 2015 (*AJVR* 76:732–738, `PMID:26207972`) | $t_{1/2} = 3.34\text{ h}$ PO (`~20%` renal extrapolated from mammalian P-gp/GFR) | $t_{1/2} = \mathbf{3.34\text{ h}}$, **`79.8%` hepatic / `20.2%` fitted neutral renal** |
| **Atenolol** (`1.50 mg/kg` PO) | Quiñones et al. 1996 (*AJVR* 57:1050–1053, `PMID:8807020`) | $t_{1/2} = 3.66 \pm 0.39\text{ h}$ PO (`3.44 h` IV), `F ~ 90%` (`~90%` mammalian renal) | $t_{1/2} = \mathbf{3.66\text{ h}}$, **`92.4%` fitted renal** (`7.6%` hepatic) |
| **Sirolimus** (`0.30 mg/kg` `q7d`) | FDA NADA 141-604 (*Felycin-CA1* FOI Summary & DailyMed label, 2025) | $t_{1/2} = 71.8 \pm 42.0\text{ h}$, `>99%` hepatobiliary (label notes nonlinear repeated-dose $C_{\max}$) | $t_{1/2} = \mathbf{71.82\text{ h}}$, **`99.9%` hepatobiliary / `0.1%` renal** (linear single-dose disposition fit) |
| **Mavacamten** (`0.15 mg/kg` `q24h`) | Stern et al. 2016 (*PLoS One* 11:e0168407, `PMID:27973580`: acute IV only; **oral feline PK unpublished**) | *Unpublished oral feline $t_{1/2}$* (human `fm_cyp2c = 0.82`) | IVIVE projection: **`216.34 h`** at `0.15×` `CYP2C` (sweep `[0.05..1.00]` -> `290.8 h .. 73.1 h`) |

---

## 3. Five Quantitative Head-to-Head Clinical Contrasts & `CYP2C` Sensitivity Sweep

*(Note: Repeated-dose steady-state accumulation ratios $R_{\text{ac},\text{AUC}_\tau}$ and $R_{\text{ac},C_{\max}}$ are computed by direct multi-compartment linear superposition over dosing interval $\tau$, alongside the single-exponential terminal-rate index $R_{\text{term}} = 1/(1 - e^{-k_e \tau})$.)*

| Clinical Contrast | Drug | Healthy $t_{1/2}$ | Stage C CHF + CKD 3 Key Metric | Stage D CHF + CKD 4 Key Metric | Mechanistic Takeaway |
| :--- | :--- | ---: | :--- | :--- | :--- |
| **Myosin Inhibitors (`FC-11` + `v3c`)** | **Mavacamten** (`C15H19N3O2`, *IVIVE*) | `216.3 h` | **$t_{1/2} = 365.9\text{ h}$**, **$R_{\text{ac},\text{AUC}} = 12.98\times$** ($R_{\text{ac},C_{\max}} = 6.37\times$; $R_{\text{term}} = 22.5\times$) | **$t_{1/2} = 431.8\text{ h}$**, **$R_{\text{ac},\text{AUC}} = 13.38\times$** ($R_{\text{ac},C_{\max}} = 6.37\times$; $R_{\text{term}} = 26.5\times$) | Even if feline `CYP2C` retains `35%` (`245.2 h`) or `100%` (`124.8 h`) activity, `82%` `CYP2C19/2C9` reliance projects multi-week washout hazard in CHF+CKD. |
| | **Aficamten** (`C18H19N5O2`, *calibrated*) | **`52.7 h`** | **$t_{1/2} = 89.9\text{ h}$**, **$R_{\text{ac},\text{AUC}} = 4.88\times$** ($R_{\text{ac},C_{\max}} = 4.59\times$; $R_{\text{term}} = 5.92\times$) | **$t_{1/2} = 107.4\text{ h}$**, **$R_{\text{ac},\text{AUC}} = 5.13\times$** ($R_{\text{ac},C_{\max}} = 4.83\times$; $R_{\text{term}} = 6.97\times$) | Empirical `52 h` feline $t_{1/2}$ (`~5×` dog/rat due to `fm_cyp2c = 0.57`) retains ~43% `CYP2D6/3A4` escape + `0` pro-metabolite traps -> **`4.1×` shorter $t_{1/2}$ & `2.7×` lower repeated-dose $\text{AUC}_\tau$ accumulation** than mavacamten. |
| **Loop Diuretics (`FC-01` `OAT1`)** | **Furosemide** (`C12H11ClN2O5S`) | `1.77 h` | Peak luminal rate **`55.3%`** of healthy (`86.6%` 12-h cum) | Peak luminal rate **`35.3%`** of healthy (`68.8%` 12-h cum) | Uremic albumin displacement partially cushions $f_u \cdot \text{CL}_{\text{OAT1}}$, yet peak luminal delivery rate into the loop of Henle collapses **`45%–65%`** below the steep NKCC2 natriuretic threshold. |
| | **Torsemide** (`C16H20N4O3S`, *calibrated*) | `12.03 h` | Peak luminal rate **`35.3%`** of healthy ($t_{1/2} = 19.4\text{ h}$) | Peak luminal rate **`23.0%`** of healthy ($t_{1/2} = 19.4\text{ h}$) | Cats excrete **`~37%` renally / `~63%` hepatically** (Roche-Catholy 2022, higher renal share than human `~20%`); `88.1%` oral bioavailability, sustained `12–19 h` $t_{1/2}$, and `~10×` NKCC2 potency support refractory CHF diuresis despite reduced peak luminal rate. |
| **Oral Anticoagulants (FATE)** | **Rivaroxaban** (`C19H18ClN3O5S`) | `7.71 h` | Unbound AUC **`2.11×`** healthy ($t_{1/2} = 14.2\text{ h}$) | Unbound AUC **`2.88×`** healthy ($t_{1/2} = 17.4\text{ h}$) | Combined `34.6%` fitted neutral `P-gp`/nephron efflux + `65.4%` hepatic CYP3A/2J2 hit drives steeper azotemic accumulation than apixaban. |
| | **Apixaban** (`C25H25N5O4`) | `3.34 h` | Unbound AUC **`1.93×`** healthy ($t_{1/2} = 6.1\text{ h}$) | Unbound AUC **`2.51×`** healthy ($t_{1/2} = 7.7\text{ h}$) | Lower fitted renal share (`20.2%`) + rapid feline hepatobiliary clearance buffers Stage 3/4 exposure vs. rivaroxaban (monitor `q12h` adherence & high-dose *O*-demethyl sulfation). |
| **Beta-Blocker (`OCT2+MATE2`)** | **Atenolol** (`C14H22N2O3`) | `3.66 h` | Unbound AUC **`2.12×`** (`vs. 3.22×` naive uniform OAT1!) | Unbound AUC **`3.68×`** ($t_{1/2} = 12.9\text{ h}$) | Serial harmonic `GSE303653` `OCT2 + MATE2` buffering (`0.654` vs `0.30` OAT1) moderates Stage 3 retention (`2.12×` vs `3.22×`), motivating prospective feline CKD PK sampling alongside the `2.39×` `OCT2/MATE2` transporter-abundance asymmetry proxy. |
| **mTOR Inhibitor (`Felycin-CA1`)** | **Sirolimus** (`C51H79NO13`) | `71.82 h` | Unbound AUC **`1.66×`** (`0.1%` renal elim) | Unbound AUC **`2.01×`** ($t_{1/2} = 123.4\text{ h}$) | GFR-independent hepatobiliary clearance (`99.9%`) + preserved cardiac `MTOR`/`FKBP1A` (`v2a`) yields minimal renal penalty beyond CHF hepatic congestion (within linear disposition assumptions). |

---

## 4. Verification & Caveats

```bash
python scripts/feline_cardiorenal_pbpk.py --selftest
```
- **`11/11` live ODE checks passing:** executes all 48 ODE simulations live in memory, verifies exact IUPAC Hill formulas, `<1e-9` ODE mass conservation (`9.03e-14`), `<1%` extrapolated AUC tail (`0.28%`), all 7 published feline PK calibration anchors (including Sharpe/Stern 2023 `2.0 mg/kg` PO aficamten Table 2 and Roche-Catholy 2022 `0.18 mg/kg` PO torsemide Table 1), physical upper-bound compliance of serial harmonic `OCT2 + MATE2` conductance, multi-compartment repeated-dose superposition, live parameter sensitivity to `FELINE_CYP2C_COLLAPSE_FACTOR`, and disk sync with `data/feline-cardiorenal-pbpk.json`.
- **Epistemic boundary:** Simulated comorbid CHF + IRIS Stage 2–4 CKD trajectories generate quantitative hypotheses for prospective veterinary PK/PD studies and must not be used as clinical prescribing or dose-adjustment rules.
