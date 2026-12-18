# Project 1b (Front 3 v0) — Feline Hypertrophic Cardiomyopathy (HCM) & Cardiorenal Comorbidity: Target-Pocket Genomics, `CYP2C` Contraction, & Drug Triage (2026-12-17)

**Status: v0 COMPLETE (`scripts/feline_hcm_cardiorenal_triage.py`, `--selftest` 7/7; `data/feline-hcm-cardiorenal-triage.json`).** Extends the Project 1 feline pharmacology framework to **feline hypertrophic cardiomyopathy (HCM)** and **comorbid feline cardiorenal syndrome (HCM + CKD)** via global BLOSUM62 RefSeq alignments of 10 cardiac/renal drug targets (`Fca126` vs. human and dog), a comparative `CYP2C` gene-family audit, and 15-compound `v2` pharmacology + charge-selective Stage 3 CKD PBPK triage.

> **Scope & validation caveat:** Intact target-pocket sequence conservation does not guarantee identical *in vivo* cardiac hemodynamics (such as dynamic left ventricular outflow tract obstruction, LVOTO), and feline hepatic `CYP2C` clearance of mavacamten, clopidogrel, or torsemide requires direct feline liver microsome/hepatocyte intrinsic-clearance kinetics.

---

## 1. Core Discovery — The Feline HCM PD-vs.-PK Asymmetry

Across all **10 major HCM and cardiorenal drug targets**, **67/67 (`100%`)** verified catalytic, orthosteric, and allosteric drug-binding pocket residues are conserved in *Felis catus* (`Fca126`) — even in `F10` (Factor Xa), where whole-protein identity is only `72.54%` (`78.35%` protease domain) yet all `8/8` catalytic triad and S1/S4 rivaroxaban/apixaban binding residues are identical:

| Target Gene | Clinical Drug Class | Human vs. Cat Full ID | Functional Domain ID | Verified Pocket Sites (`Cat`) | Domain Cat-Unique (`H==D!=C`) |
| --- | --- | ---: | ---: | :---: | ---: |
| `MYH7` | Cardiac myosin inhibitors (`mavacamten`, `aficamten`) | **98.09%** | **96.55%** (S1 motor) | **10 / 10** | 4 |
| `MYBPC3` | Primary feline HCM susceptibility (`A31P`, `R820W`) | **91.37%** | 91.37% (C0–C10) | **5 / 5** | 34 |
| `FKBP1A` | Delayed-release rapamycin (`Felycin-CA1`) presenter | **99.07%** | **99.07%** | **10 / 10** | **0** |
| `MTOR` | Delayed-release rapamycin (`Felycin-CA1`) kinase | **99.29%** | **100.00%** (FRB) | **9 / 9** | **0** |
| `P2RY12` | Antiplatelet ADP receptor (`clopidogrel`) | **94.44%** | 94.44% | **7 / 7** | 5 |
| `F10` | Coagulation Factor Xa (`rivaroxaban`, `apixaban`) | **72.54%** | 78.35% (protease) | **8 / 8** | 11 |
| `ADRB1` | $\beta_1$-adrenergic receptor (`atenolol`) | **90.57%** | 93.75% (7TM core) | **7 / 7** | 2 |
| `PDE3A` | Phosphodiesterase 3A (`pimobendan` / `UD-CG 212`) | **92.13%** | **96.31%** (catalytic) | **5 / 5** | 4 |
| `NR3C2` | Mineralocorticoid receptor (`spironolactone`) | **95.45%** | **97.64%** (LBD) | **4 / 4** | 3 |
| `SLC12A1` | Thick ascending limb `NKCC2` (`furosemide`, `torsemide`) | **96.27%** | **98.35%** (TM core) | **4 / 4** | **0** |

**Consequence:** Species-specific feline clinical traps in HCM therapy are driven primarily by **feline PK/ADME bottlenecks**, not target-binding loss.

---

## 2. Three Actionable Feline HCM & Cardiorenal PK Conjectures

1. **`Fca126` `CYP2C` contraction flags `mavacamten` (`74%` human `CYP2C19`) and `torsemide` (`~80%` human `CYP2C9`) as feline accumulation hazards (`FC-11`):**
   - Humans carry **4 functional `CYP2C` genes** (`CYP2C8`, `CYP2C9`, `CYP2C18`, `CYP2C19` + 9 pseudogenes).
   - *Felis catus* (`Fca126`, Chr D2) lacks `CYP2C19` and `CYP2C9` orthologs completely, retaining only **`CYP2C41`** (`XP_044896383.1`, `420` aa — missing **70 N-terminal ER membrane-anchor residues `aa 4–73`** relative to human `CYP2C19`, `62.86%` identity) and **`LOC101089804` (`CYP2C21`)** (`65.56%` identity, carrying SRS-6 `F476V` and SRS-2 `I205L`), consistent with published minimal feline hepatic `CYP2C` capacity.
   - Because human `CYP2C19` poor metabolizers experience a jump in mavacamten $t_{1/2}$ from `6–9` days to **`23` days** (FDA REMS systolic-failure hazard), cats represent a high-risk species for chronic mavacamten accumulation despite `10/10` `MYH7` pocket conservation—making multi-CYP next-generation myosin inhibitors (`aficamten`) a sharper feline candidate for head-to-head feline hepatocyte clearance testing.
   - Likewise, **clopidogrel** faces ~85% inactivation by intact feline `CES1` (`1,881` CPM in kidney) with no `CYP2C19` (forcing activation onto alternative feline CYPs and explaining inter-cat response variability), and **torsemide**'s `CYP2C9` dependence aligns with strict low-dose (`0.1–0.2 mg/kg`) feline CHF titration.
2. **Pro-metabolite `UGT1A6` trapping on `pimobendan` $\to$ `O-desmethylpimobendan (UD-CG 212)` (`FC-12`):**
   - Screening parent **pimobendan** (`C19H18N4O2`, methoxy-substituted, `0` phenolic OH) produces a clean parent profile, whereas screening its active hepatic *O*-demethylated metabolite **`UD-CG 212`** (`C18H16N4O2`, `1` phenolic OH) immediately triggers **`UGT1A6_planar_or_polyphenol`**—mechanistically matching the published ~`3–4×` prolonged feline active-metabolite exposure vs. dogs and proving why feline ADME pipelines must screen Phase I phenolic metabolites, not parent drugs alone.
3. **Comorbid HCM + CKD charge-selective renal dosing:**
   - **Positive clinical anchors verified:** Delayed-release **sirolimus** (`Felycin-CA1`, FDA conditionally approved 2025 for subclinical feline HCM: `10/10` `FKBP1A`, `9/9` `MTOR` FRB, `0` conjugation alerts), **apixaban** / **rivaroxaban** (`8/8` `F10` S1/S4 pocket), **diltiazem**, and **telmisartan** avoid feline conjugation traps, whereas **aspirin** hits both absent `UGT1A6` and absent upstream `ACSM1/2A/2B`.
   - In comorbid feline CHF + IRIS Stage 3 CKD, hydrophilic cationic **atenolol** routes via the `OCT2 × MATE2` axis (`Stage 3` unbound AUC `1.472×` vs. `OAT1`-dependent anionic **furosemide** `2.002×` with collapsed medullary `OAT1` delivery).
