# Project 1 v3d — Feline Oncology & High-Frequency Clinical Therapeutics Expansion Panel (`n = 24`)

**Date:** 2026-12-19  
**Project:** Feline Conjectures (a creation of the NioLiv project)  
**Reproducible Script:** [`scripts/feline_oncology_clinical_expansion.py`](../scripts/feline_oncology_clinical_expansion.py) (`--selftest` `8/8` passing)  
**Machine-Readable Output:** [`data/feline-oncology-clinical-expansion.json`](../data/feline-oncology-clinical-expansion.json)

---

## 1. Scope & Verification

Expands the NioLiv feline pharmacology corpus by **24 PubChem-verified, non-overlapping compounds** (`0` ID overlap against the `v0` 75-compound and `v1` 42-compound panels; `100%` exact IUPAC Hill formula verification), bringing the total vetted screening library beyond **158 unique compounds** across **12 feline oncology agents** and **12 high-frequency clinical feline drugs**, screened jointly through:
1. `v0/v2` parent conjugation & CKD renal-clearance screener (`feline_pharmacology_cli.py`),
2. `v3b` deterministic Phase I pro-metabolite trap scanner (`--check-metabolites`), and
3. `v3c` feline hepatic `CYP2C21P`/`CYP2C41` collapse, `CES1 -> 5-FU -> DPYD/DPYS/UPB1` prodrug hazard, and `GSE303653` sole-`OAT1` CKD anion bottleneck rules.

---

## 2. Headline Mechanistic Findings Across the 24-Compound Panel

1. **Lethal Feline Prodrug Catch — `Capecitabine` (`CID 60953`, `C15H22FN3O6`):**
   - Caught structurally directly in `feline_pharmacology_cli.py` via its 5-fluorocytosine $N^4$-carbamate motif (`CES1_5FU_DPYD_fluoroacetate_prodrug_hazard_v3`, **`HIGH_RISK_MECHANISTIC_PATHWAY_ALERT`**, cleanly sparing ribose-fluorinated `gemcitabine`): primary feline liver expresses abundant **`CES1` (`568.0` / `840.8`)** (hydrolyzing capecitabine -> 5'-DFCR -> 5'-DFUR -> **5-FU**), which then enters intact feline hepatic **`DPYD`** (`Bgee 94.56` gold) -> **`DPYS`** (`3.59×` dog) -> **`UPB1`** (`2.83×` dog) -> **neurotoxic fluoroacetate**.
2. **Phenolic Opioids & Oncology Agents (`6` Parent `UGT1A6` Alerts):**
   - **High-risk phenolic alerts (`3`):** **`buprenorphine`** (*Simbadol*/*Zorbium*, `C29H41NO4`), **`butorphanol`** (`C21H29NO2`), and **`etoposide`** (`C29H32O13`, free phenol + 2× aryl-OMe). Directly aligns with known feline PK: cats generate minimal buprenorphine-3-glucuronide compared to dogs/humans, shifting clearance to CYP3A *N*-dealkylation, biliary excretion, and intact feline sulfation (`SULT1A1`/`SULT1E1`).
   - **Moderate phenolic alerts (`3`):** **`doxorubicin`** (`C27H29NO11`, plus unique feline dose-limiting nephrotoxicity), **`mitoxantrone`** (`C22H28N4O6`), and **`doxycycline`** (`C22H24N2O8`, clinical non-conjugative bypass example cleared largely unchanged via GI chelation/biliary excretion).
3. **Hidden Tier 1 Pro-Metabolite Blindspots (`4` Compounds, Stoichiometrically Verified):**
   - **`sildenafil`** (`C22H30N6O4S`, `aryl_O_deethylation -> C20H26N6O4S` `UGT1A6` phenol) and **`prazosin`** (`C19H21N5O4`, 6,7-dimethoxyquinazoline `aryl_O_demethylation -> C18H19N5O4` `UGT1A6` phenol; both automatically escalated above `LOW` under `--check-metabolites`), plus **`vincristine`** (`-> C45H54N4O10`) and **`vinblastine`** (`-> C45H56N4O9`, structural ester/aryl-OMe competence illustrating the *fm* boundary since vinca alkaloids clear mainly unchanged/biliary via CYP3A/ABCB1 and are excluded from the ECCS renal CKD flag).
4. **`v3c` Feline `CYP2C21P`/`CYP2C41` Collapse Watches (`4` Compounds):**
   - **`amitriptyline`** (`C20H23N`) and **`clomipramine`** (`C19H23ClN2`) (human `CYP2C19`-dependent *N*-demethylation -> prolonged feline exposure/sedation watch), **`cyclophosphamide`** (`C7H15Cl2N2O2P`, partial `CYP2C` bioactivation shifted onto `CYP2B`/`CYP3A`), and **`sildenafil`** (minor `CYP2C9`).
5. **Renal Sole-`OAT1` / CKD Retention & CYP3A DDI Watches:**
   - **`methotrexate`** (`C20H22N8O5`): dicarboxylate organic anion reliant on sole-`OAT1` + `ABCG2` -> severe delayed myelotoxicity in IRIS Stage 2–4 CKD.
   - **`fluconazole`** (`C13H12F2N6O`): ~80% unchanged renal clearance -> direct CKD interval extension.
   - **`itraconazole`** (*Itrafungol*, `C35H38Cl2N8O4`): clean parent conjugation profile (`0` Tier 1 traps; `1` Tier 2 phenyl watch), flagged as a potent CYP3A/P-gp DDI perpetrator with `Felycin-CA1` (sirolimus), cyclosporine, amlodipine, and apixaban.
   - **Clean clinical controls:** **`budesonide`**, **`capromorelin`** (*Elura*, Tier 2 phenyl watch only), **`gemcitabine`** (OSCC radiosensitizer bypassing `DPYD`/5-FU!), **`imatinib`**, and **`masitinib`**.

---

## 3. Complete 24-Compound Triage Table

| Compound | Class | CID | Formula | Parent Tier (`Flags`) | Tier 1 Hidden? | `v3c` Mechanistic Watch |
| :--- | :--- | ---: | :--- | :--- | :---: | :--- |
| **Capecitabine** | Oncology | 60953 | `C15H22FN3O6` | **`HIGH_RISK`** (`CES1_5FU_DPYD_v3`) | No | **`CES1->5-FU->DPYD` CONTRAINDICATED** |
| **Etoposide** | Oncology | 36462 | `C29H32O13` | `HIGH_RISK` (`UGT1A6`) | No | Phenol + 2× `Ar-OMe` |
| **Doxorubicin** | Oncology | 31703 | `C27H29NO11` | `MODERATE` (`UGT1A6`) | No | Feline nephrotoxicity watch |
| **Mitoxantrone** | Oncology | 4212 | `C22H28N4O6` | `MODERATE` (`UGT1A6`) | No | Di-phenol / `ABCG2` substrate |
| **Methotrexate** | Oncology | 126941 | `C20H22N8O5` | `LOW` (renal) | No | **Sole-`OAT1` + `ABCG2` CKD myelotoxicity** |
| **Cyclophosphamide** | Oncology | 2907 | `C7H15Cl2N2O2P` | `LOW` | No | `v3c CYP2C` partial bioactivation |
| **Vincristine** | Oncology | 5978 | `C46H56N4O10` | `LOW` | **Yes** (*fm* biliary) | CYP3A/ABCB1 dominant |
| **Vinblastine** | Oncology | 13342 | `C46H58N4O9` | `LOW` | **Yes** (*fm* biliary) | CYP3A/ABCB1 dominant |
| **Imatinib** | Oncology | 5291 | `C29H31N7O` | `LOW` | No | Clean conjugation; CYP3A/ABCG2 |
| **Masitinib** | Oncology | 10074640 | `C28H30N6OS` | `LOW` | No | Clean conjugation; CKD proteinuria watch |
| **Melphalan** | Oncology | 460612 | `C13H18Cl2N2O2` | `LOW` (renal) | No | Zwitterion; spontaneous hydrolysis |
| **Gemcitabine** | Oncology | 60750 | `C9H11F2N3O4` | `LOW` (renal) | No | Bypasses 5-FU/`DPYD` & `UGT1A6` |
| **Buprenorphine** | Analgesic | 644073 | `C29H41NO4` | `HIGH_RISK` (`UGT1A6`) | No | Low glucuronide; CYP3A/sulfation/biliary |
| **Butorphanol** | Analgesic | 5361092 | `C21H29NO2` | `HIGH_RISK` (`UGT1A6`) | No | Phenolic; CYP/sulfation rescue |
| **Sildenafil** | Cardiopulm | 135398744 | `C22H30N6O4S` | `LOW` | **Yes** (`Ar-O-Et`) | Minor `CYP2C9` + `O`-deethyl phenol |
| **Prazosin** | Urology/FIC | 4893 | `C19H21N5O4` | `LOW` | **Yes** (`Ar-O-Me`) | 6,7-dimethoxy -> phenol (`UGT1A6`) |
| **Amitriptyline** | Behavioral/FIC | 2160 | `C20H23N` | `MODERATE` | No | **`v3c CYP2C19` collapse watch** |
| **Clomipramine** | Behavioral/FIC | 2801 | `C19H23ClN2` | `LOW` | No | **`v3c CYP2C19` collapse watch** |
| **Itraconazole** | Antifungal | 55283 | `C35H38Cl2N8O4` | `LOW` (Tier 2) | No | **Potent CYP3A/P-gp DDI inhibitor** |
| **Fluconazole** | Antifungal | 3365 | `C13H12F2N6O` | `LOW` (renal) | No | ~80% renal unchanged -> CKD adjust |
| **Doxycycline** | Antibiotic | 54671203 | `C22H24N2O8` | `MODERATE` (`UGT1A6`) | No | Non-conjugative GI chelation bypass |
| **Clavulanic acid** | Antibiotic | 5280980 | `C8H9NO5` | `MODERATE` (renal) | No | Aliphatic; hydrolysis + renal |
| **Capromorelin** | CKD Appetite | 216208 | `C28H35N5O4` | `LOW` (Tier 2) | No | CYP3A hepatic; avoids CKD GFR trap |
| **Budesonide** | GI / Asthma | 5281004 | `C25H34O6` | `LOW` | No | Clean; high first-pass hepatic CYP3A |
