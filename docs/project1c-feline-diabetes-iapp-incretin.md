# Project 1c — Feline Diabetes Mellitus Comparative Genomics & Antidiabetic Drug Triage (`IAPP`, `GLP1R`, `GIPR`, `DPP4`, `SLC5A2`, `INSR`)

**Date:** 2026-12-19  
**Project:** Feline Conjectures (a creation of the NioLiv project)  
**Reproducible Script:** [`scripts/feline_diabetes_iapp_incretin.py`](../scripts/feline_diabetes_iapp_incretin.py) (`--selftest` `8/8` passing)  
**Machine-Readable Output:** [`data/feline-diabetes-comparative-map.json`](../data/feline-diabetes-comparative-map.json)

---

## 1. Headline Translational Discoveries (`Fca126` vs. Human, Dog & Mouse RefSeq)

### 1. Oral Small-Molecule GLP-1R Agonist Gate (`GLP1R` `W33S`) — Verified in `Fca126` for Feline Translational Triage
- Human `GLP1R` (`NP_002053.3`) carries primate-specific **`Trp33` (`W33`)**, which forms the essential ECD aromatic latch required by `W33`-dependent oral non-peptide small-molecule GLP-1R agonists (**orforglipron**, **danuglipron** / `PF-06882961`), whereas non-primates carrying `Ser33` (`S33`) are insensitive without humanized `W33` knock-in (Kawai et al., *PNAS* 2020, `PMID:33177239`; Griffith et al., *J Med Chem* 2022, `PMID:35647711`).
- Direct alignment of `Fca126` *Felis catus* `GLP1R` (`XP_023109706.1`, `92.22%` identity to human) verifies **cats carry `Ser33` (`W33S`, matching dog and mouse)** alongside a conservative TM2 substitution (`K197R`), while conserving **`7/8`** canonical peptide-agonist contacts (`Y69`, `R121`, `E128`, `Y152`, `R299`, `E364`, `R380`; `7/9` overall across the 9 audited residues).
- **Falsifiable translational prediction:** Human-`W33`-dependent oral non-peptide GLP-1R agonists (orforglipron/danuglipron class) are predicted to **fail or suffer orders-of-magnitude potency loss at feline `GLP1R`**, whereas **peptide incretin agonists** (`exenatide`, `semaglutide`, dual-agonist `tirzepatide` — with `GIPR` `8/8` conserved!) retain orthosteric peptide engagement.

### 2. Mature 37-aa `IAPP` (Amylin) Core Across 4 Species — Precision Refutation of Shorthand Myths
| Species | RefSeq Accession | Mature 37-aa `IAPP` (`aa 1–37`) | Core `aa 20–29` | Prolines in `aa 20–29` |
| :--- | :--- | :--- | :---: | :---: |
| **Human** | `NP_000406.1` | `KCNTATCATQRLANFLVHSSNNFGAILSSTNVGSNTY` | **`SNNFGAILSS`** | **0** |
| **Cat** | `NP_001036803.1` | `KCNTATCATQRLANFLIRSSNNLGAILSPTNVGSNTY` | **`SNNLGAILSP`** | **1** *(distal `P29` only)* |
| **Dog** | `NP_001003233.1` | `KCNTATCATQRLANFLVRTSNNLGAILSPTNVGSNTY` | **`SNNLGAILSP`** | **1** *(distal `P29` only)* |
| **Mouse** | `NP_034621.1` | `KCNTATCATQRLANFLVRSSNNLGPVLPPTNVGSNTY` | **`SNNLGPVLPP`** | **3** *(`A25P`, `S28P`, `S29P`)* |

- **Key nuance:** Cats do **not** literally carry human `NFGAIL` — feline `IAPP` carries **`NLGAILSP`** (`F23L` + distal `S29P`, with **0 beta-sheet-breaking prolines inside core `aa 22–28`** vs. 3 core-disrupting prolines in mouse). Strikingly, **dogs share the exact same `SNNLGAILSP` core** (differing from cat only at mature `I17V` and `S19T`), confirming that spontaneous feline islet amyloidosis requires **both** a fibril-permissive core **and** feline Type 2 insulin-resistant hyperamylinemia (whereas canine diabetes is predominantly Type 1 autoimmune beta-cell loss).

### 3. Complete Active-Site Conservation Across `SLC5A2`, `DPP4`, `GIPR`, and `INSR`

| Target | Cat `Fca126` RefSeq | Human vs. Cat Identity | Key Pocket / Catalytic Sites Conserved | Therapeutic Relevance |
| :--- | :--- | ---: | :---: | :--- |
| **`SLC5A2`** (`SGLT2`) | `XP_003998677.1` | 91.98% | **`8/8`** (`N75`, `H80`, `F98`, `E99`, `S287`, `K321`, `F453`, `Q457`) | Confirms exact pocket fidelity for FDA-approved feline `velagliflozin` (*Senvelgo*) & `bexagliflozin` (*Bexacat*). |
| **`DPP4`** | `NP_001009838.1` | 87.99% | **`6/6`** (`E205`, `E206`, `S630`, `Y662`, `D708`, `H740`) | Exact catalytic triad & double-Glu anchor conservation (`linagliptin` / `sitagliptin`). |
| **`GIPR`** | `XP_023101572.1` | 85.44% | **`8/8`** (`W39`, `Y68`, `R113`, `R183`, `R190`, `R289`, `E362`, `R370`) | Supports feline target compatibility for dual GLP-1R/GIPR peptide agonists (`tirzepatide`). |
| **`GLP1R`** | `XP_023109706.1` | 92.22% | **`7/9`** *(diffs: **`W33S`**, `K197R`)* | Peptide agonists compatible; human-`W33` oral small molecules predicted to lose potency. |
| **`INSR`** | `XP_023100560.2` | 96.02% | **`5/5`** (`K1057`, `D1177`, `Y1185`, `Y1189`, `Y1190`) | Fully conserved catalytic/activation-loop signaling. |

---

## 2. Feline Antidiabetic Drug ADME & Comorbid-CKD Triage (`n = 6` PubChem-Verified)

| Drug | CID | Formula | Parent / Pro-Metabolite Status | Feline ADME & Comorbid CKD Verdict |
| :--- | ---: | :--- | :--- | :--- |
| **Velagliflozin** (*Senvelgo*) | 24862817 | `C23H25NO5` | Clean (`0` phenolic OH, `0` Tier-1 traps) | Cleanest feline SGLT2i scaffold (avoids dapagliflozin `Ar-O-Et` phenol); monitor euglycemic DKA & Stage 3–4 CKD `SLC5A2` loss (`FC-03`). |
| **Bexagliflozin** (*Bexacat*) | 25195624 | `C24H29ClO7` | Clean parent (`0` Tier-1 traps; `1` Tier-2 ether watch) | FDA-approved feline SGLT2i; carries 2-cyclopropyloxyethoxy aryl-ether side chain (`v1.2.1` Tier 2 `O`-dealkylation watch; empirical feline metabolite-ID prudent). |
| **Linagliptin** | 10096344 | `C25H28N8O2` | Clean (`0` phenolic OH, `0` Tier-1 traps; `CKD_adj=False`) | **`>80%` hepatobiliary/fecal (`<5%` renal)** -> highest-priority predicted oral DPP-4i candidate for comorbid feline diabetes + IRIS Stage 2–4 CKD (pending feline PK/PD validation). |
| **Sitagliptin** | 4369359 | `C16H15F6N5O` | Clean conjugation (**renal `CKD_adj=True`**) | ~79% unchanged renal clearance (human `OAT3` + P-gp + GFR) -> silent feline `OAT3` (`FC-01`) + CKD retention hazard vs. linagliptin. |
| **Metformin** | 4091 | `C4H11N5` | Clean conjugation (**renal `OCT2+MATE2` `CKD_adj=True`**) | 100% renal organic cation (`GSE303653` cortical `OCT2` `1.48×`, `MATE2` `0.62×`, PTEC ratio `2.39×`); Stage 3–4 CKD lactic-acidosis hazard & poor feline clinical utility. |
| **Glipizide** | 3478 | `C21H27N5O4S` | Clean conjugation (`CKD_adj=False`; **`v3c CYP2C` flag!**) | **Human `>85%` `CYP2C9` clearance** directly hits feline `CYP2C21P` pseudogenization + `CYP2C41` splicing collapse (`v3c`), compounding poor remission (`<15%`) and hypoglycemia/hepatotoxicity risks. |
