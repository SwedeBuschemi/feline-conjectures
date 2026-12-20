# Project 1b (Front 3 v1) — Feline Hypertrophic Cardiomyopathy (HCM) & Cardiorenal Comorbidity: Target-Pocket Genomics, `CYP2C` Contraction, Clinical Myocardial Omics (`GSE275971` + `GSE296746`), & 16-Drug Triage (2026-12-17)

**Status: v1 COMPLETE (`scripts/feline_hcm_cardiorenal_triage.py`, `--selftest` 9/9; `data/feline-hcm-cardiorenal-triage.json`).** Extends Project 1 to **feline hypertrophic cardiomyopathy (HCM)** and **comorbid feline cardiorenal syndrome (HCM + CKD)** via global BLOSUM62 RefSeq alignments of 10 cardiac/renal drug targets (`Fca126` vs. human and dog), a comparative `CYP2C` gene-family audit, full 4-cohort sex- & chamber-stratified clinical feline HCM myocardial RNA-seq (**`GSE275971`** + **`GSE296746`** PromethION cross-check), and a 16-compound `v2` pharmacology + charge-selective Stage 3 CKD PBPK triage (including PubChem-verified **`aficamten`** `CID 139331495` head-to-head against **`mavacamten`**).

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
   - Because human `CYP2C19` poor metabolizers experience a jump in mavacamten $t_{1/2}$ from `6–9` days to **`23` days** (FDA REMS systolic-failure hazard), cats represent a high-risk species for chronic mavacamten accumulation (`fm_cyp2c = 0.82`, only `~18%` `CYP3A4` escape) despite `10/10` `MYH7` pocket conservation. Notably, **aficamten** (`fm_cyp2c ~ 0.57` `CYP2C9/2C19` + `~43%` `CYP2D6/3A4` escape) already exhibits a `~5×` longer empirical feline oral $t_{1/2}$ (`~52 h` in Sharpe, Oldach, Kaplan, Stern et al. *JVPT* 2023, `PMC10099566` Table 2) than dog/rat (`~8–12 h`), yet its `43%` non-`CYP2C` escape keeps its projected feline half-life **`~4×` shorter** than `mavacamten` (`docs/project1b-v2b-cardiorenal-pbpk.md`). *(See `docs/project1-v3-feline-liver-adme.md` for `v3c` resolution proving `CYP2C21` is pseudogene `CYP2C21P` and `CYP2C41` `420-aa` reflects `+425 bp` hepatic intron-1 retention alongside full-length `490-aa` `v1`/`X1`.)*
   - Likewise, **clopidogrel** faces ~85% inactivation by intact feline `CES1` (`1,881` CPM in kidney) with no `CYP2C19` (forcing activation onto alternative feline CYPs and explaining inter-cat response variability), and **torsemide**'s `CYP2C9` dependence aligns with strict low-dose (`0.1–0.2 mg/kg`) feline CHF titration.
2. **Pro-metabolite `UGT1A6` trapping on `pimobendan` $\to$ `O-desmethylpimobendan (UD-CG 212)` (`FC-12`):**
   - Screening parent **pimobendan** (`C19H18N4O2`, methoxy-substituted, `0` phenolic OH) produces a clean parent profile, whereas screening its active hepatic *O*-demethylated metabolite **`UD-CG 212`** (`C18H16N4O2`, `1` phenolic OH) immediately triggers **`UGT1A6_planar_or_polyphenol`**—mechanistically matching the published ~`3–4×` prolonged feline active-metabolite exposure vs. dogs and proving why feline ADME pipelines must screen Phase I phenolic metabolites, not parent drugs alone.
3. **Comorbid HCM + CKD charge-selective renal dosing:**
   - **Positive clinical anchors verified:** Delayed-release **sirolimus** (`Felycin-CA1`, FDA conditionally approved 2025 for subclinical feline HCM: `10/10` `FKBP1A`, `9/9` `MTOR` FRB, `0` conjugation alerts), **apixaban** / **rivaroxaban** (`8/8` `F10` S1/S4 pocket), **diltiazem**, and **telmisartan** avoid feline conjugation traps, whereas **aspirin** hits both absent `UGT1A6` and absent upstream `ACSM1/2A/2B`.
   - In comorbid feline CHF + IRIS Stage 3 CKD, hydrophilic cationic **atenolol** routes via the `OCT2 × MATE2` axis (`Stage 3` unbound AUC `1.472×` vs. `OAT1`-dependent anionic **furosemide** `2.002×` with collapsed medullary `OAT1` delivery).
   - **Head-to-head cardiac myosin inhibitors:** Both **mavacamten** (`C15H19N3O2`) and PubChem-verified **aficamten** (`CID 139331495`, `C18H19N5O2`) share `10/10` conserved `MYH7` binding-pocket residues and `0` phenolic/`-COOH` alerts, while aficamten mitigates mavacamten's `82%` human `CYP2C19/2C9` clearance bottleneck via `~43%` `CYP2D6/3A4` escape (consistent with its `~52 h` empirical feline PO $t_{1/2}$ in Sharpe/Stern 2023 `PMC10099566` vs. IVIVE-projected `~216 h` for mavacamten under `Fca126` `CYP2C21P` pseudogenization + `CYP2C41` splicing collapse).

---

## 3. Clinical Feline HCM Myocardial Multi-Cohort RNA-seq (`GSE275971` + `GSE296746` — `FC-14`)

Integrating all four sex- and chamber-stratified clinical feline HCM vs. adult healthy cohorts in **`GSE275971`** (`Male LV n=12`, `Female LV n=10`, `Male LA n=12`, `Female LA n=10` — **`729`** concordant Male+Female LV DEGs and **`1,925`** concordant Male+Female LA DEGs at `FDR < 0.05`) reveals a direct molecular bridge between **feline HCM** and **feline CKD (`GSE303653`)** plus stark drug-target erosion:

| Gene / Pathway | Male HCM LV | Female HCM LV | Male HCM LA | Female HCM LA | Feline CKD Kidney (`GSE303653`) | Pharmacological / Biological Meaning |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| **`IL11`** | **6.80×*** | **7.00×*** | **3.55×*** | **13.14×*** | **6.16×** | **Shared cross-organ feline cardiorenal profibrotic senescence hub** (`FDR < 0.05` in 4/4 HCM cohorts + CKD!). |
| **`CDKN1A` (p21)** | **8.97×*** | **10.70×*** | — | — | — | Concordant LV cellular senescence (`FDR <= 1.3e-6`). |
| **`THBS4`** | **88.03×*** | **32.82×*** | **67.84×*** | **38.75×*** | — | Pan-chamber HCM extracellular-matrix stress marker. |
| **`NPPB` (BNP)** | **33.85×*** | **35.45×*** | 1.35× | 1.66× | — | Classic LV wall-stress positive control (`2,336.5` mean counts in `GSE296746` LV). |
| **`POSTN`** | **4.71×*** | 2.68× | **11.87×*** | **10.80×*** | — | Atrial-dominant myofibroblast fibrosis. |
| **`PPARA`** | **0.48×*** | **0.35×*** | 0.62× | 0.58× | **0.38×** (`0.22×` med) | **Shared HCM + CKD fatty-acid oxidation collapse** (yet fibrate agonists hit feline `UGT2B31`, `FC-04`). |
| **`PDE3A`** *(pimobendan)* | **0.34×*** | **0.36×*** | **0.53×*** | **0.13×*** | — | **Concordant 4/4-cohort target erosion (`47%–87%` loss).** |
| **`CACNA1C`** *(diltiazem)* | **0.33×*** | **0.38×*** | **0.35×*** | **0.36×*** | — | **Concordant 4/4-cohort target erosion (`62%–67%` loss).** |
| **`NR3C2`** *(spironolactone)* | **0.48×*** | **0.33×*** | **0.44×*** | **0.20×*** | — | **Concordant 4/4-cohort target erosion (`52%–80%` loss).** |
| **`MTOR`** *(`Felycin-CA1`)* | **1.00×** | **0.88×** | **1.26×** | **1.26×** | — | **Preserved target across all 4 HCM chambers/sexes** (supporting delayed-release rapamycin `Felycin-CA1`). |
| **`ACE2` / `EDN1`** | 1.07× / 1.32× | 1.70× / 0.83× | **3.08×* / 2.50×*** | **5.54×* / 3.98×*** | — | Left-atrium-specific remodeling alongside `EDNRA` (`0.22×`/`0.13×`) & `ATP2A2` (`0.39×`/`0.28×`) loss. |

*(Asterisk `*` indicates `FDR < 0.05` in `GSE275971`.)*
