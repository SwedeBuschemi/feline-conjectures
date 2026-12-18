# Project 1 — Feline Pharmacology & Drug-Tox Modeling: v0 Summary (2026-11-26)

**Status: v0 COMPLETE.** Delivers all three components scoped in
`docs/feline-compute-program-scope.md` (cited knowledge base, chemotype-grouped
glucuronidation/metabolic-risk classifier, and feline-parameterized PBPK + IVIVE
scaffold), evaluated against published feline toxicology and pharmacokinetic
benchmarks.

---

## 1. Cited knowledge base & structural dataset

- **`data/feline-drug-metabolism-reference.json` (v0.2.0):** **8** feline
  disposition/enzyme defects — adding the **Felidae *UGT2B31* nonsense pseudogene**
  (Kondo et al. 2017, *Toxicol Sci* 158:39–48) alongside *UGT1A6*, absent *NAT2*
  (Trepanier et al. 1998), altered CYP complement, low *TPMT*, defective retinal
  *ABCG2*, polymorphic *ABCB1*, and 8-sulfhydryl feline hemoglobin oxidative
  susceptibility — plus **30** toxic/dose-adjusted compounds and **13** feline PK
  entries.
- **`data/feline-drug-structures-and-controls.json`:** **61** ground-truth organic
  small molecules (**31** feline liability positives; **30** routine feline-safe
  veterinary comparator drugs including deliberate "hard negatives" such as
  amoxicillin, telmisartan, furosemide, robenacoxib, pradofloxacin, and
  terbutaline) + **14** prospective feline CKD & longevity repurposing candidates.
  Every SMILES string is verified against its exact IUPAC Hill formula in
  `scripts/feline_metabolic_classifier.py --selftest` (**75/75 exact matches**).

---

## 2. Glucuronidation & multi-pathway classifier (`scripts/feline_metabolic_classifier.py`)

To prevent structural congener leakage across folds, out-of-fold ML evaluation uses
**5-fold `StratifiedGroupKFold` grouped by merged `chemotype_group` scaffolds**
(all monocyclic alkyl/alkoxy/terpene phenols merged into `monocyclic_phenol`; all
primary arylamines and sulfonamides merged into `arylamine_oxidant`; C8-H and C8-CN
fluoroquinolones merged into `fluoroquinolone`; 2-arylpropionic profens merged;
salicylates/benzoates merged; thiopurines merged).

### Measured performance (`data/feline-tox-classifier-results.json`, exact 4-decimal parity)

All `grouped_cv_*` models below are **strictly out-of-fold** (`StratifiedGroupKFold`).
`domain_alert_heuristic_insample` is reported separately at the bottom of each block
as a literature-curated mechanistic structural-alert reference (its MW/TPSA cutoffs
were specified with awareness of the dataset domain, so it represents an optimistic
in-sample reference, **not** an out-of-sample generalization estimate).

| Benchmark | Model | Accuracy | Balanced Acc | Sensitivity | Specificity | Precision | ROC-AUC | PR-AUC | MCC | TP / TN / FP / FN |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| **Task A: Glucuronidation risk** (17 pos vs 30 safe; 34 groups) | `grouped_cv_pure_physchem_rf` (12 generic descriptors only) | 0.7234 | 0.6814 | 0.5294 | 0.8333 | 0.6429 | 0.7706 | 0.7565 | 0.3811 | 9 / 25 / 5 / 8 |
| **Task A: Glucuronidation risk** | `grouped_cv_logreg_l2` (descriptors + alerts) | **0.8298** | **0.8284** | **0.8235** | 0.8333 | 0.7368 | **0.8824** | 0.8264 | **0.6431** | 14 / 25 / 5 / 3 |
| **Task A: Glucuronidation risk** | `grouped_cv_random_forest` (descriptors + alerts) | 0.7872 | 0.7314 | 0.5294 | **0.9333** | **0.8182** | 0.7980 | 0.7943 | 0.5251 | 9 / 28 / 2 / 8 |
| **Task A: Glucuronidation risk** | `grouped_cv_ml_ensemble` (50/50 out-of-fold LR + RF) | **0.8298** | **0.8284** | **0.8235** | 0.8333 | 0.7368 | 0.8510 | **0.8325** | **0.6431** | 14 / 25 / 5 / 3 |
| *Task A (in-sample reference)* | *`domain_alert_heuristic_insample`* | *0.9787* | *0.9833* | *1.0000* | *0.9667* | *0.9444* | *0.9735* | *0.9141* | *0.9555* | *17 / 29 / 1 / 0* |
| **Task B: All-pathway liability** (31 pos vs 30 safe; 43 groups) | `grouped_cv_pure_physchem_rf` (12 generic descriptors only) | 0.7541 | 0.7527 | **0.8387** | 0.6667 | 0.7222 | **0.8366** | **0.8885** | 0.5137 | 26 / 20 / 10 / 5 |
| **Task B: All-pathway liability** | `grouped_cv_logreg_l2` (descriptors + alerts) | 0.7377 | 0.7387 | 0.6774 | 0.8000 | 0.7778 | 0.7925 | 0.8104 | 0.4805 | 21 / 24 / 6 / 10 |
| **Task B: All-pathway liability** | `grouped_cv_random_forest` (descriptors + alerts) | 0.7377 | 0.7366 | 0.8065 | 0.6667 | 0.7143 | 0.8312 | 0.8812 | 0.4783 | 25 / 20 / 10 / 6 |
| **Task B: All-pathway liability** | `grouped_cv_ml_ensemble` (50/50 out-of-fold LR + RF) | **0.7869** | **0.7876** | 0.7419 | **0.8333** | **0.8214** | 0.8172 | 0.8481 | **0.5771** | 23 / 25 / 5 / 8 |
| *Task B (in-sample reference)* | *`domain_alert_heuristic_insample`* | *0.9016* | *0.9027* | *0.8387* | *0.9667* | *0.9630* | *0.8941* | *0.8874* | *0.8106* | *26 / 29 / 1 / 5* |

### Complete, unvarnished out-of-fold error audit (`grouped_cv_ml_ensemble`)

- **Task A False Negatives (`3/17`):**
  1. **Morphine** (`oof_pred_prob = 0.2047`): complex polycyclic morphinan (`f_sp3 = 0.5294`, basic amine) looks topologically closer to safe CNS amines (`tramadol`, `mirtazapine`) than to planar monocyclic phenols when held out.
  2. **Permethrin** (`0.1508`): parent pyrethroid ester lacks a free phenol prior to carboxylesterase cleavage; when its singleton group is held out, no training fold teaches the phenoxybenzyl-ester rule.
  3. **Chloramphenicol** (`0.0522`): singleton aliphatic-diol nitrobenzene glucuronidation substrate; zero training analogs exist when its group is held out.
- **Task A False Positives (`5/30`):** **Methimazole** (`0.6735`, small low-$f_{sp^3}$ heterocycle), **Robenacoxib** (`0.6443`, arylacetic NSAID carrying `-COOH` + `Ar-NH-Ar`, safe in cats via rapid biliary clearance), **Terbutaline** (`0.6043`, carries a resorcinol di-phenol; safe clinically only because microgram bronchodilator doses sit far below sulfation saturation), **Fluoxetine** (`0.5372`), and **Mirtazapine** (`0.5246`).
- **Task B False Negatives (`8/31`):**
  - *Singleton pathway groups held out altogether during grouped CV (zero positive analogs in training split):* **Chloramphenicol** (`0.1080`), **Enrofloxacin** (`0.1391`, held out together with C8-CN safe pradofloxacin), **Permethrin** (`0.1687`), **Azathioprine** (`0.3413`, held out together with 6-mercaptopurine), and **Morphine** (`0.3624`). This proves why a 61-drug dataset is too small for pure ML to learn singleton pathway alerts out-of-fold without explicit mechanistic rules alongside it.
  - *Non-conjugation / unknown-mechanism feline sensitivities:* **Meloxicam** (`0.1884`, CYP-cleared narrow renal COX TI), **Alpha-lipoic acid** (`0.4377`, unknown hepatotoxic mechanism), and **Propylene glycol** (`0.4476`, high-g/kg dietary RBC oxidant). (Note: in the in-sample mechanistic reference, the 5 false negatives are `meloxicam`, `lidocaine`, `diazepam`, `fluorouracil`, and `alpha_lipoic_acid`.)
- **Task B False Positives (`5/30`):** **Methimazole** (`0.8000`), **Terbutaline** (`0.7647`), **Mirtazapine** (`0.6076`), **Furosemide** (`0.5558`, aryl-`COOH` loop diuretic cleared via renal organic-anion secretion), and **Levetiracetam** (`0.5010`).

---

## 3. Feline PBPK & bottom-up IVIVE scaffold (`scripts/feline_pbpk_scaffold.py`)

7-compartment + dynamic hepatic PAPS cofactor ODE model (`scipy.integrate.solve_ivp`,
maximum drug mass-balance relative error across all 15 simulations = **`1.75e-11`**;
`--selftest` 10/10). Microsomal CYP/UGT pathways are scaled bottom-up via species
`MPPGL` (`21.3 mg/g` cat vs `39.0 mg/g` dog) and liver mass (`28 g/kg` vs `32 g/kg`),
blood-to-plasma ratio is modulated by species `hematocrit` (`0.37` vs `0.45`), and
phenolic sulfation is coupled stoichiometrically to a depletable hepatic PAPS pool
(`data/feline-pbpk-validation.json`):

| Validation Benchmark | Published Feline $t_{1/2}$ | Predicted Feline $t_{1/2}$ | Predicted Canine $t_{1/2}$ (Lit.) | Feline / Canine $t_{1/2}$ Ratio | Mechanistic Driver |
| --- | --- | ---: | ---: | ---: | --- |
| **Gabapentin** 4 mg/kg IV | ~3.0 h (Siao 2010) | **2.85 h** | **2.08 h** (~3–4 h) | 1.37× | 99.72% unchanged renal GFR filtration |
| **Salicylate** 25 mg/kg IV | ~27–38 h (Davis 1972) | **30.51 h** | **5.52 h** (~8 h) | **5.53×** | *UGT1A6*/*UGT2B31* + glycine conjugation deficit |
| **Acetaminophen** 20 $\to$ 60 $\to$ 120 mg/kg PO | ~0.6 $\to$ 4.8 h (Savides 1984) | **0.76 $\to$ 1.22 $\to$ 3.98 h** | **0.75 h** at 100 mg/kg (~1.2 h) | — (5.24× dose escalation) | *UGT1A6* absent + hepatic PAPS depletion (`min PAPS`: `0.592 -> 0.253 -> 0.188`) |
| **Carprofen** 4 mg/kg IV | ~20 h, range 9–49 h (Taylor 1996) | **30.24 h** | **7.68 h** (~8 h) | **3.94×** | *UGT2B31* pseudogene + lower feline MPPGL |

---

## 4. Repurposing & longevity candidate de-risking readout

All 14 prospective feline CKD, FIP, and longevity candidates scored by both the
full-data ML ensemble (`ml_glucuronidation_prob`, `ml_all_pathway_prob`) and the
mechanistic structural-alert heuristic (`heuristic_all_score`), plus 240-hour
complete-elimination ($\ge 99.97\%$ absorbed dose eliminated) PBPK projections:

| Candidate | Thread | `ml_gluc_prob` | `ml_all_prob` | `heuristic_score` | Triggered Pathway Flags | Risk Tier & Interpretation |
| --- | --- | ---: | ---: | ---: | --- | --- |
| **Pirfenidone** | CKD antifibrotic | 0.7162 | 0.8505 | 0.0500 | `[]` | **HIGH (ML) / Discordant:** Lacks phenolic OH (heuristic `0.0500`), but ML flags its small flat low-$f_{sp^3}$ aromatic scaffold; oxidized by CYP1A2 to 5-carboxypirfenidone — feline PK unstudied. |
| **Resveratrol** | Geroprotector (SIRT1) | 0.8110 | 0.8489 | 0.8500 | `['UGT1A6_planar_or_polyphenol']` | **HIGH RISK:** Concordant ML + heuristic hit; PBPK predicts **6.23×** higher unconjugated oral $\text{AUC}_{0\text{–}\infty}$ in cats vs dogs (`49.96` vs `8.02 mg*h/L`). Do not scale rodent/canine doses to cats. |
| **Fisetin** | Senolytic flavonol | 0.5802 | 0.6732 | 0.5500 | `['UGT1A6_planar_or_polyphenol']` | **HIGH RISK:** Planar tri-phenolic flavonol; high-dose intermittent senolytic pulses risk saturating feline sulfation. |
| **Quercetin** | Senolytic (D+Q) | 0.6147 | 0.6331 | 0.5500 | `['UGT1A6_planar_or_polyphenol']` | **HIGH RISK:** Planar tetra-phenolic flavonol reliant on UGT1A/sulfation/COMT. |
| **Curcumin** | Nutraceutical | 0.2821 | 0.3233 | 0.8500 | `['UGT1A6_planar_or_polyphenol']` | **MODERATE CAUTION:** Bis-methoxyphenol triggers *UGT1A6* alert (`0.8500`), moderated in ML by higher MW (`368.4`) and rotatable chain. |
| **Metformin** | AMPK geroprotector | 0.1699 | 0.3445 | 0.0500 | `[]` | **LOW METABOLIC-DEFICIENCY RISK:** 100% renal unchanged excretion, **but** contraindicated in feline CKD due to lactic acidosis risk. |
| **Pentoxifylline** | FIP anti-TNF adjunct | 0.0709 | 0.1754 | 0.0500 | `[]` | **LOW METABOLIC-DEFICIENCY RISK:** Methylxanthine cleared via ketone reduction / CYP (like theophylline). |
| **GS-441524** | FIP antiviral | 0.0407 | 0.1373 | 0.0500 | `[]` | **LOW METABOLIC-DEFICIENCY RISK:** Hydrophilic C-nucleoside; PBPK plasma $t_{1/2} = 3.89\,\text{h}$, renal clearance without UGT dependence. |
| **Velagliflozin** | SGLT2i (Senvelgo) | 0.0356 | 0.1026 | 0.0500 | `[]` | **LOW METABOLIC-DEFICIENCY RISK:** C-aryl glucoside avoids *UGT1A6* (PBPK cat/dog $\text{AUC}_{0\text{–}\infty}$ ratio `2.26x` from MPPGL difference); CKD risk is **pharmacodynamic** (euglycemic DKA, downregulated SGLT2). |
| **Dapagliflozin** | SGLT2i | 0.0380 | 0.0979 | 0.0500 | `[]` | **LOW METABOLIC-DEFICIENCY RISK:** Same C-aryl glucoside class; paradoxical GFR increase in healthy cats (Krol 2019). |
| **Empagliflozin** | SGLT2i | 0.0300 | 0.0973 | 0.0500 | `[]` | **LOW METABOLIC-DEFICIENCY RISK:** Same C-aryl glucoside class; unstudied in feline CKD. |
| **Molnupiravir** | Oral FIP antiviral | 0.0299 | 0.0892 | 0.0500 | `[]` | **LOW METABOLIC-DEFICIENCY RISK:** Non-UGT nucleoside ester prodrug; monitor dose-dependent marrow toxicity. |
| **Bexagliflozin** | SGLT2i (Bexacat) | 0.0319 | 0.0780 | 0.0500 | `[]` | **LOW METABOLIC-DEFICIENCY RISK:** FDA-approved in diabetic cats; same pharmacodynamic DKA/CKD caveats as velagliflozin. |
| **Dasatinib** | Senolytic (D+Q TKI) | 0.0354 | 0.0564 | 0.0500 | `[]` | **LOW METABOLIC-DEFICIENCY RISK:** CYP3A-cleared scaffold without UGT1A6 alert, **but** narrow cytotoxic oncology therapeutic index. |

---

## 5. Honest caveats & wet-lab partner path

Compute here prioritizes chemical liabilities; it does not establish clinical safety.
Because singleton metabolic pathways (`TPMT`, `ABCG2`, aliphatic `UGT`) cannot be
learned out-of-fold from a 61-drug table without pairing ML probabilities alongside
explicit mechanistic alerts, both readouts should always be inspected together. The
natural validation step is **paired feline vs canine hepatic microsome ($CL_{\text{int,UGT}}$,
$CL_{\text{int,SULT}}$, $CL_{\text{int,CYP}}$) profiling** on high-interest
candidates (`resveratrol`, `quercetin`, `fisetin`, `pirfenidone`) — directly aligned
with the **WSU Program of Individualized Medicine (Court / Mealey / Villarino)**.
