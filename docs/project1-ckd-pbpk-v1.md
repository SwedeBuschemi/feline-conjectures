# Project 1 — Feline Pharmacology & Drug-Tox Modeling: v1 Summary (2026-11-26)

**Status: v1 COMPLETE (`v1a` Virtual CKD Cat PBPK + `v1b` Unified Pharmacology CLI &
42-Compound Vet/OTC Screen).** Extends the Project 1 v0 deliverables
(`docs/project1-feline-pharmacology-v0.md`) from healthy-cat static risk flagging to
disease-state chronic kidney disease (CKD) pharmacokinetics and unified command-line
compound triage across **117 total verified small-molecule structures** (`75` in v0 +
`42` non-overlapping compounds in v1).

---

## 1. Track v1a — "Virtual CKD Cat" Disease-State PBPK Module (`scripts/feline_ckd_pbpk.py`)

Geriatric cats with spontaneous chronic tubulointerstitial nephritis represent the
primary target population for feline longevity and renal therapeutics, yet altered
renal filtration, tubular secretion, anemia, and uremia dramatically shift drug
disposition relative to young healthy cats. `scripts/feline_ckd_pbpk.py` (`--selftest`
10/10; maximum drug mass-balance relative error across all **47** ODE simulations =
**`3.35e-11`**) extends `scripts/feline_pbpk_scaffold.py` across **5 progressive
feline renal states** (`data/feline-ckd-pbpk-projections.json`):

| Renal State | Serum Creatinine | GFR (`mL/min/kg`) | Renal Blood Flow (`L/h/kg`) | Hematocrit | Uremic Toxin Fold | Proximal `OAT1/4` Secretion | Hepatic Uremic Factor |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `healthy_young_cat` | `<1.6 mg/dL` | 2.50 | 1.50 | 0.37 | 1.00× | 1.00 | 1.00 |
| `geriatric_control_cat` | `<1.6 mg/dL` ($\ge 10\text{ y}$) | 2.00 | 1.30 | 0.35 | 1.15× | 0.85 | 0.82 |
| `iris_stage2_ckd` | `1.6–2.8 mg/dL` | 1.35 | 1.05 | 0.33 | 2.50× | 0.55 | 0.74 |
| `iris_stage3_ckd` | `2.9–5.0 mg/dL` | 0.75 | 0.72 | 0.28 | 5.50× | 0.28 | 0.64 |
| `iris_stage4_ckd` | `>5.0 mg/dL` | 0.35 | 0.45 | 0.23 | 11.00× | 0.10 | 0.52 |

### Mechanistic disease-state couplings grounded in feline CKD multi-omics

1. **Proximal-tubular organic anion transporter (`OAT1`/`OAT4`/`ABCC2`) loss:**
   Incorporates renal cortical/medullary transporter downregulation documented in
   spontaneous feline CKD by Li et al. (2024, *Aging* 16:13588–13607) and Li, …,
   Summers et al. (2025, *Commun Biol* 8:1794), separating glomerular filtration from
   active tubular secretion (`y[8]` vs `y[9]`).
2. **Uremic retention solute albumin displacement:** Competitive Sudlow-site-II
   albumin displacement by indoxyl sulfate and *p*-cresol sulfate (documented in
   feline CKD by Summers et al. 2025) elevates unbound plasma fraction ($f_{u,p}$)
   for highly bound acidic drugs (`furosemide`: `0.0300 -> 0.0797`; `telmisartan`:
   `0.0100 -> 0.0217`), capturing why *total* plasma concentrations can understate
   *unbound* tissue exposure in uremic cats.
3. **CKD anemia & hepatic uremic suppression:** Progressive normocytic anemia
   (`Hct 0.37 -> 0.23`) shifts blood-to-plasma partitioning, while uremic cytokine /
   solute suppression of hepatic CYP clearance (`hepatic_uremic_factor`) captures
   non-renal clearance slowing in azotemic cats.

### Clinical validation against published feline CKD pharmacokinetic trials

1. **Mirtazapine `1.88 mg/cat` (`0.47 mg/kg`) PO — Quimby et al. 2011 (*JVPT*
   34:388–396 & *JVIM* 25:985–989):**
   - **Elimination $t_{1/2}$:** Young healthy cat (`8–24 h` sampling protocol of
     *JVPT* 2011) predicted **`9.51 h`** (full terminal `10.85 h`) vs published
     **`9.2 h`**; age-matched geriatric control (AMC) predicted **`12.01 h`** vs
     published **`12.1 ± 1.1 h`**; IRIS Stage 3 CKD predicted **`15.79 h`** (Stage 2:
     `13.50 h`) vs published **`15.2 ± 4.2 h`**.
   - **Systemic $\text{AUC}_{0\text{–}\infty}$ & `q48h` accumulation:** AMC predicted
     **`543.9 ng·h/mL`** vs published **`555.5 ± 175.4 ng·h/mL`**; IRIS Stage 3 CKD
     predicted **`732.8 ng·h/mL`** vs published **`770.6 ± 225.5 ng·h/mL`** (CKD/AMC
     ratio **`1.347×`** vs published **`1.387×`**), with predicted 48-hour
     accumulation factor **`1.138`** vs published **`1.15`** (mechanistically
     reproducing the clinical `q24h -> q48h` dosing shift).
2. **Gabapentin `10 mg/kg` PO in CKD vs `20 mg/kg` PO in healthy cats — Quimby et al.
   2022 (*JFMS* 24:1260–1266):**
   - Dose-normalized 3-hour plasma concentration rises from **`0.9021`** (healthy
     `20 mg/kg`) to **`1.1871`** (Stage 2 `10 mg/kg`) and **`1.3823 mg/L per mg/kg`**
     (Stage 3 `10 mg/kg`).
   - Dose-normalized 8-hour plasma concentration rises from **`0.2725`** (healthy) to
     **`0.6094`** (Stage 2) and **`0.9503 mg/L per mg/kg`** (Stage 3) — with absolute
     8-hour serum concentration in Stage 3 cats given half the dose (`9.5027 mg/L` at
     `10 mg/kg`) exceeding healthy cats given `20 mg/kg` (`5.4495 mg/L`).

### 9-drug exposure projections across IRIS CKD stages (`data/feline-ckd-pbpk-projections.json`)

| Regimen | Healthy $t_{1/2}$ | Stage 2 $t_{1/2}$ | Stage 3 $t_{1/2}$ | Stage 4 $t_{1/2}$ | Unbound $\text{AUC}_{0\text{–}\infty}$ Ratio (S2 / S3 / S4 vs Healthy) | Stage 3 Total $\text{AUC}$ Ratio | Mechanistic & Dosing Readout |
| --- | ---: | ---: | ---: | ---: | --- | ---: | --- |
| **Gabapentin** `10 mg/kg` PO | 2.86 h | 5.10 h | 8.98 h | 18.86 h | **1.815× / 3.225× / 6.812×** | 3.225× | Pure GFR filtration marker; requires $\ge 50\text{–}75\%$ dose reduction or interval extension in Stage 3–4. |
| **Mirtazapine** `0.47 mg/kg` PO | 10.85 h (`9.51 h` 24h) | 13.50 h | 15.79 h | 18.28 h | **1.474× / 1.882× / 2.531×** | 1.638× | Mixed hepatic uremic suppression + renal loss; supports `q48h` interval in Stage 3–4 CKD. |
| **Telmisartan** `1.0 mg/kg` PO | 2.47 h | 2.57 h | 2.58 h | 2.71 h | **1.097× / 1.141× / 1.199×** | **0.747×** | Hepatobiliary escape via feline *UGT1A7/8/9* (Ebner 2013): unbound exposure barely shifts (`1.141x`), while uremic albumin displacement lowers *total* AUC (`0.747x`). |
| **Furosemide** `2.0 mg/kg` PO | 0.63 h | 0.83 h | 1.13 h | 1.95 h | **1.792× / 3.481× / 9.161×** | 1.970× | **Tubular `OAT1` bottleneck:** unbound plasma AUC surges `9.161x` in Stage 4, yet peak proximal-tubular secretion into the lumen drops **56.3%** (`2.6132 -> 1.1413 mg/h`), explaining loop-diuretic resistance. |
| **Enrofloxacin** `5.0 mg/kg` PO | 6.81 h | 10.58 h | 15.62 h | 25.04 h | **1.649× / 2.538× / 4.259×** | 2.471× | Stage 3–4 CKD drives a `5 mg/kg` label dose into `>12–20 mg/kg` equivalent exposure across the defective feline *ABCG2* blood-retinal barrier (acute blindness hazard). |
| **Famciclovir** `40 mg/kg` PO (as penciclovir) | 2.24 h | 3.88 h | 6.98 h | 16.06 h | **1.783× / 3.260× / 7.571×** | 3.260× | Deficient feline hepatic `AOX1` forces high oral dosing (`40–90 mg/kg`), but renally cleared penciclovir accumulates `3.260x–7.571x` in Stage 3–4 CKD. |
| **GS-441524** `5.0 mg/kg` PO | 3.30 h | 5.73 h | 9.77 h | 19.39 h | **1.772× / 3.050× / 6.090×** | 3.050× | Predominantly GFR-cleared nucleoside; 3–6× plasma elevation in Stage 3–4 or renal granulomatous FIP. |
| **Velagliflozin-like SGLT2i** `1.0 mg/kg` PO | 21.00 h | 26.84 h | 29.22 h | 33.18 h | **1.361× / 1.583× / 1.959×** | 1.136× | Modest PK rise confirms IRIS Stage 3–4 caution is **pharmacodynamic** (euglycemic DKA + downregulated renal `SLC5A2` target per Summers 2025), not parent accumulation. |
| **Resveratrol** `10.0 mg/kg` PO | 14.81 h | 15.83 h | 16.25 h | 16.86 h | **1.109× / 1.171× / 1.261×** | 0.841× | Already bottlenecked by absent feline *UGT1A6* + PAPS saturation in healthy cats (`6.23x` vs dog); uremia adds further unbound elevation. |

---

## 2. Track v1b — Unified Pharmacology CLI & 42-Compound Vet/OTC Screen (`scripts/feline_pharmacology_cli.py`)

`scripts/feline_pharmacology_cli.py` (`--selftest` 8/8) provides a single zero-RDKit
command-line tool accepting `--smiles`, `--name`, `--formula`, `--dose-mg-kg`,
`--route`, `--ckd-stage`, or `--batch-json`, returning:
1. Exact IUPAC Hill formula + 22 topological/pathway descriptors,
2. Calibrated ML probabilities (`ml_glucuronidation_prob`, `ml_all_pathway_prob`) +
   mechanistic pathway flags,
3. **Applicability-domain transparency:** standardized cosine similarity to the top-3
   nearest ground-truth feline drugs + explicit non-metabolic PD scope warnings,
4. Structure-derived healthy vs CKD first-pass PBPK exposure ratios.

### Batch triage of 42 non-overlapping veterinary, OTC, oncology & longevity compounds

All **42** structures in `data/feline-vet-otc-screening-panel.json` passed exact Hill
formula verification with zero ID or SMILES overlap against the 75 v0 compounds
(`data/feline-vet-otc-screening-results.json`):

- **Tier distribution across 42 compounds:**
  - `HIGH_RISK_CONCORDANT_METABOLIC_TRAP`: **5** (`methyl_salicylate` [`ml_all = 0.9002`, `h = 0.8500`], `flurbiprofen` [`0.8960`, `0.8000`, top neighbor `naproxen` `0.9076`], `urolithin_a` [`0.8267`, `0.8500`], `phenylephrine` [`0.6635`, `0.8500`], `cannabidiol` [`ml_gluc = 0.6109`, `h = 0.8500`])
  - `HIGH_RISK_MECHANISTIC_PATHWAY_ALERT`: **5** (`cisapride` [`h = 0.8800`, hindered `NAT2` alert], `hydromorphone` [`ml_gluc = 0.5665`, `h = 0.8500`, top neighbor `morphine` `0.9752`], `mycophenolic_acid` [`h = 0.8500`], `marbofloxacin` [`ml_all = 0.5614`, `h = 0.8200`, `ABCG2`, top neighbor `enrofloxacin` `0.9818`], `orbifloxacin` [`ml_all = 0.2638`, `h = 0.8200`, `ABCG2`, top neighbor `enrofloxacin` `0.8894`] — note the fluoroquinolone alert excludes C8-CN `pradofloxacin` while flagging C8-H `enrofloxacin`, C8-O-oxadiazine `marbofloxacin`, and 5,6,8-trifluoro `orbifloxacin`)
  - `MODERATE_HIGH_ML_STRUCTURAL_CAUTION`: **2** (`nicotinamide` [`ml_all = 0.8557`, `h = 0.0500`], `diclofenac` [`ml_all = 0.6723`, `h = 0.0500`, top neighbor `robenacoxib` `0.9178`])
  - `MODERATE_METABOLIC_CAUTION`: **8** (`silybin` [`h = 0.5500`, `UGT1A6_planar_or_polyphenol`], `diphenhydramine`, `leflunomide`, `terbinafine`, `fenbendazole`, `acetylcysteine`, `piroxicam` [top neighbor `meloxicam` `0.9928`], `guaifenesin`)
  - `LOW_FELINE_CONJUGATION_DEFICIENCY_RISK`: **22** (including routine feline drugs `maropitant`, `cetirizine` [tertiary-amine zwitterion flagged for CKD renal adjustment, `est_stage3_ckd_vs_healthy_unbound_auc_ratio = 3.019`], `loratadine`, `fentanyl`, `clindamycin`, `praziquantel`, `sotalol`, `torasemide`, `ursodiol`, `toceranib`, `oclacitinib`, `canagliflozin`, `irbesartan`, `propentofylline`, `spermidine`)

### Honest applicability-domain & error audit on the v1 external screen

1. **WSU pharmacogenomic validation hit — Mycophenolic acid (`C17H20O6`):** Slovak,
   Mealey & Court (2017) demonstrated experimentally that cats have severely deficient
   phenolic glucuronidation of mycophenolic acid, causing hemorrhagic enterocolitis.
   Pure ML misses it (`ml_gluc = 0.1710`, `ml_all = 0.2607`) because its lactone +
   hexenoic acid tail lowers topological similarity to simple phenols, **whereas the
   paired mechanistic alert catches it cleanly (`heuristic = 0.8500`,
   `UGT1A6_planar_or_polyphenol`)** — confirming our v0 rule that ML and mechanistic
   alerts must always be evaluated together.
2. **Real-world supplement & longevity warnings — Urolithin A (`C13H8O4`) and
   Cannabidiol / CBD (`C21H30O2`):** Both carry rigid planar di-phenol / resorcinol
   cores and score in `HIGH_RISK_CONCORDANT_METABOLIC_TRAP` (`ml_gluc = 0.7024` and
   `0.6109`; `heuristic = 0.8500`), consistent with clinical feline ALT elevations
   reported for oral CBD (Kulpa et al. 2021) and warning against scaling rodent/human
   urolithin A doses to cats.
3. **Applicability-domain boundary controls — Minoxidil (`C9H15N5O`) & Baclofen
   (`C10H12ClNO2`):** Both score `LOW_FELINE_CONJUGATION_DEFICIENCY_RISK` (`ml_all =
   0.2743` and `0.2889`; `0` phenolic OH) **because neither is a UGT conjugation
   substrate** — minoxidil's extreme lethality in cats (DeClementi 2004; Tater 2021)
   is pharmacodynamic vascular $K_{\text{ATP}}$-channel vasodilation + myocardial
   ischemia/pleural effusion (bioactivated by sulfotransferase), and baclofen is a
   renally cleared GABA-B neurotoxin. Similarly, **Famciclovir** (`ml_all = 0.1179`)
   is limited by feline hepatic **aldehyde oxidase (`AOX1`) deficiency** (poor
   prodrug conversion to penciclovir) rather than toxic parent retention. Every CLI
   output embeds this scope boundary explicitly so "low conjugation-deficiency risk"
   is never misread as blanket clinical safety.
4. **Heuristic false-positive note — Cisapride (`C23H29ClFN3O4`):** Triggers
   `NAT2_arylamine_RBC_oxidant` (`h = 0.8800`) due to its 4-amino-5-chloro-2-methoxybenzamide
   ring while ML correctly scores it low (`ml_all = 0.1704`): steric/electronic
   ortho-substitution and rapid CYP3A4 N-dealkylation prevent methemoglobinemic
   hydroxylamine shunting at clinical feline megacolon doses (`2.5–5 mg/cat`).

---

## 3. Standing caveat

All classifier scores, applicability-domain neighbors, and healthy/CKD PBPK simulations
are **computational prioritization and hypothesis-generation tools**, not clinical
dosing recommendations or safety clearances. Experimental feline hepatic microsome /
hepatocyte intrinsic clearance assays and veterinary clinical trials are required for
validation.
