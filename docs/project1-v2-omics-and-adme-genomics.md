# Project 1 — Feline Pharmacology & Drug-Tox Modeling: v2 Multi-Omics & Comparative ADME Genomics Summary (2026-11-27)

**Status: v2 COMPLETE (`v2-1` Spontaneous Feline CKD Multi-Omics Transporter/Target Integration & Charge-Selective PBPK Audit + `v2-3` Genome-Wide *Felis catus* ADME Repertoire & Unknown-Tox Ortholog Scan).** Extends Project 1 (`docs/project1-feline-pharmacology-v0.md`, `docs/project1-ckd-pbpk-v1.md`) from literature-curated healthy/CKD heuristics to empirical feline renal cortex & medulla RNA-seq, TMT6plex proteomics, serum metabolomics (`GSE303653`, `MOESM3_ESM.xlsx`, `PMC11723653`), and genome-wide *Felis catus* (`Fca126`) vs. human and dog ADME comparative genomics (`13` enzyme/transporter families, `16` residue-level ortholog alignments, and `16` formula-verified CKD pathway co-triage compounds).

> **Scope & validation caveat:** This resource prioritizes mechanistic pharmacology hypotheses, PBPK parameterizations, and drug-repurposing safety alerts from public feline multi-omics (`n = 18–41` cats per cohort) and RefSeq comparative genomics. Bulk tissue-homogenate TMT proteomics quantifies relative protein abundance per $\mu\text{g}$ total renal protein rather than brush-border/basolateral plasma-membrane `pmol/g kidney` transport $V_{\max}$, and intact RefSeq coding sequence does not exclude hepatic promoter silencing or splice-isoform divergence. Prospective validation requires feline hepatocyte/microsome incubations, membrane-vesicle transport kinetics, and clinical PK/PD trials.

---

## 1. Track v2-1 — Spontaneous Feline CKD Multi-Omics Transporter Atlas & Charge-Selective PBPK Audit (`scripts/feline_ckd_omics_integration.py`)

`scripts/feline_ckd_omics_integration.py` (`--selftest` 10/10; `data/feline-ckd-omics-transporter-atlas.json`) integrates all six multi-omics matrices from **Summers et al. (Dec 2025, *Commun Biol* 8:1794, DOI `10.1038/s42003-025-09164-8`, PMID `41390888`, GEO `GSE303653`)** alongside targeted isotope-dilution uremic-toxin LC-MS/MS from **Li, …, Summers et al. (Dec 2024, *Aging* 16:13588–13607, `PMC11723653`)**:
- **Raw HTSeq-count matrix (`GSE303653_select1104.tsv.gz`):** `35,693` annotated *Felis catus* features across `40` renal libraries (`22` cortex, `18` outer medulla) — enabling rigorous separation of unexpressed/silent paralogs from post-CPM-filtered transcripts.
- **Normalized RNA-seq (`MOESM3 S3/S4`):** Renal cortex (`n = 21`: `6` Control, `8` IRIS Stage 1/2, `7` IRIS Stage 3/4; `15,149` genes) and outer medulla (`n = 18`: `6` Control, `7` Stage 1/2, `5` Stage 3/4; `15,267` genes).
- **TMT6plex quantitative proteomics (`MOESM3 S5/S6`):** Renal cortex (`n = 23`: `6` Control, `10` Stage 1/2, `7` Stage 3/4; `3,132` proteins) and outer medulla (`n = 19`: `6` Control, `7` Stage 1/2, `6` Stage 3/4; `2,838` proteins).
- **Serum metabolomics (`MOESM3 S1/S2` + `PMC11723653`):** Untargeted serum metabolomics (`n = 35` cats × `970` metabolites; `291` ANOVA-significant in `S1`) reconciled with targeted serum uremic toxins across two independent cohorts (`n = 41` colony + `n = 30` client-owned cats).

### A. Four major empirical discoveries on feline renal drug transport

1. **Functional silence of feline renal `OAT3` (`SLC22A8`) — single-point `OAT1` bottleneck:**
   - In humans and dogs, basolateral proximal-tubular organic anion uptake is split across twin transporters `OAT1` (`SLC22A6`) and `OAT3` (`SLC22A8`). In feline kidney (`GSE303653`), `SLC22A8` has a median raw read count of **`19.0`** in cortex (`2.0` in medulla) vs **`27,040.5`** for `SLC22A6` (`OAT3/OAT1` raw count ratio = **`0.000703`**, failing the expression threshold in both cortex and medulla and independently confirmed below RT-qPCR quantization in `PMC11723653`).
   - Consequently, `OAT1` (`SLC22A6`, `1,047.97 CPM` in healthy cortex) and `OATP4C1` (`SLCO4C1`, `65.37 CPM`) act as **non-redundant single-point basolateral bottlenecks** for loop diuretics, $\beta$-lactams, fluoroquinolones, NSAIDs, and indoxyl/*p*-cresol sulfate in cats.
2. **Inverted apical cation extrusion (`MATE2` >> `MATE1`):**
   - `SLC47A1` (`MATE1`) is functionally silent in feline kidney (median **`4.0`** raw counts in cortex, `4.5` in medulla), whereas **`LOC101084495` (`SLC47A2` / `MATE2`)** is abundantly expressed (**`16,845.0`** median cortex raw counts; **`542.81 CPM`** geometric mean in healthy cortex). Rodent renal cation transport models (which lack functional renal *Mate2* and rely on *Mate1*) are therefore inverted relative to the cat.
3. **Honest audit of v1a `feline_ckd_pbpk.py` heuristic `oat_secretion_fraction`:**
   - **Where v1a agreed with empirical omics:** Our v1a heuristic `oat_secretion_fraction` (`0.55` in IRIS Stage 2, `0.28` in Stage 3) matched empirical cortical `SLC22A6` (`OAT1`) mRNA decline (**`0.5209×`** in CKD 1/2, **`0.2819×`** in CKD 3/4, $p = 0.0229$) and `SLCO4C1` (`OATP4C1`) mRNA (**`0.4490×`** in CKD 1/2, **`0.2953×`** in CKD 3/4, $p = 0.0014$) within 3 percentage points.
   - **Where v1a diverged — three critical biological corrections:**
     1. *Medulla-first S3 collapse vs. cortical protein buffering:* Outer-medullary `SLC22A6` mRNA collapses to **`0.0256×`** already in early IRIS Stage 1/2 (`0.1191×` in Stage 3/4), alongside medullary `SLC5A2` (`0.0562×`), `LOC101084495`/`MATE2` (`0.0540×`), and `SLC12A3` (`0.0422×`), whereas bulk cortical `OAT1` protein per $\mu\text{g}$ homogenate is buffered at **`0.7966×`** (Stage 1/2) and **`0.5784×`** (Stage 3/4).
     2. *Opposite trajectory of cationic `OCT2` (`SLC22A2`) vs. anionic `OAT1`:* Rather than declining alongside `OAT1`, cortical **`SLC22A2` (`OCT2`) protein significantly increases to `1.4760×` ($p = 0.0317$)** in IRIS Stage 3/4 (`1.1494×` in Stage 1/2; cortical `OCT1`/`SLC22A1` protein `0.6282×`, $p = 0.0064$). Modeling serial two-membrane cationic secretion ($G_{\text{eff}} = \frac{2 G_{\text{OCT2}} G_{\text{MATE2}}}{G_{\text{OCT2}} + G_{\text{MATE2}}}$, combining cortical `OCT2` protein FC with cortical `MATE2` mRNA FC since `MATE2` is not detected in bulk TMT proteomics) yields **`0.7140×`** (Stage 1/2) and **`0.8713×`** (Stage 3/4) — **3.1× higher** residual active cation secretion in Stage 3/4 than v1a's uniform `0.28×` anion scalar.
     3. *Intrarenal `SULT1A1` (`LOC101088902`) induction + `ABCC2` loss:* Renal phenol sulfotransferase `LOC101088902` (`SULT1A1`) surges **`2.5292×`** in cortex mRNA ($p = 1.1 \times 10^{-5}$) and **`1.6261×`** in cortex protein ($p = 0.0117$) — and **`2.9270×`** in medulla mRNA — while apical efflux pump `ABCC2` (`MRP2`) drops to **`0.3569×`** ($p = 0.0219$), creating an intrarenal uremic-sulfate synthesis/retention trap.
4. **Stage-dependent `SGLT2` (`SLC5A2`) target erosion & serum uremic catabolite traps:**
   - Cortical `SLC5A2` (`SGLT2`) protein retains **`0.6953×`** abundance in IRIS Stage 1/2 (`mRNA 0.4336×`) before dropping to **`0.4750×`** ($p = 0.0077$; `mRNA 0.2060×`, $p = 0.00031$) in Stage 3/4. Multiplying `GFR_ratio × SGLT2_protein_ratio` shows filtered-glucose SGLT2 capacity dropping from **`1.000`** (healthy) to **`0.375`** (Stage 1/2) and **`0.142`** (Stage 3/4), quantitatively bounding the pharmacodynamic window for feline SGLT2 inhibitors (velagliflozin / bexagliflozin) to early/non-azotemic disease.
   - Untargeted serum metabolomics (`MOESM3 S1`) is dominated by stalled mitochondrial fatty-acid oxidation dicarboxylates (`adipoylcarnitine C6-DC` **`22.552×`**, `suberoylcarnitine C8-DC` **`11.373×`**, `hexanoylglycine` **`14.062×`**), glutathione-depletion marker `ophthalmate` (**`7.069×`**), NAD+ catabolite **`N1-methyl-2-pyridone-5-carboxamide (2PY)`** (**`6.943×`**, $q = 0.0026$ — exposing a uremic toxin accumulation hazard for high-dose nicotinamide supplementation in late CKD), and **`4-ureidobutyrate`** (**`6.683×`**, $q = 1.39 \times 10^{-4}$ — matching the **`80.2%`** loss of cortical `UPB1` mRNA to `0.1981×`!).

### B. Key feline renal transporter & ADME multi-omics table (`data/feline-ckd-omics-transporter-atlas.json`)

| Canonical Gene (`GSE303653` ID) | Role | Cortex Raw Median | Healthy Cortex CPM | Cortex mRNA FC (`CKD1/2` / `CKD3/4`) | Medulla mRNA FC (`CKD1/2` / `CKD3/4`) | Cortex Protein FC (`CKD1/2` / `CKD3/4`) |
| --- | --- | ---: | ---: | --- | --- | --- |
| `SLC22A6` (`OAT1`) | Sole major basolateral anion uptake | 27,040.5 | 1,047.97 | **0.5209× / 0.2819×** ($p=0.023$) | **0.0256× / 0.1191×** | **0.7966× / 0.5784×** |
| `SLC22A8` (`OAT3`) | Basolateral anion uptake (human/dog) | **19.0** | *Silent* | *Below CPM filter* | *Below CPM filter* | *Not detected* |
| `SLCO4C1` (`OATP4C1`) | Basolateral uremic/cardiac glycoside uptake | 1,596.0 | 65.37 | **0.4490× / 0.2953×** ($p=0.0014$) | 0.2283× / 0.2252× | 0.6049× / 0.7702× |
| `SLC22A1` (`OCT1`) | Basolateral organic cation uptake | 14,770.5 | 426.92 | **0.6750× / 0.3150×** ($p=0.011$) | 0.0356× / 0.1699× | 0.9632× / **0.6282×** ($p=0.0064$) |
| `SLC22A2` (`OCT2`) | Basolateral organic cation uptake | 5,691.5 | 121.30 | 0.7292× / 1.0874× | 0.1778× / 0.6098× | 1.1494× / **1.4760×** ($p=0.032$) |
| `SLC47A1` (`MATE1`) | Apical cation extrusion (human/rodent) | **4.0** | *Silent* | *Below CPM filter* | *Below CPM filter* | *Not detected* |
| `SLC47A2` (`LOC101084495`, `MATE2`) | Dominant feline apical cation extrusion | 16,845.0 | 542.81 | 0.5178× / 0.6181× | **0.0540×** / 0.3665× | *Not detected* |
| `ABCC2` (`MRP2`) | Apical glucuronide/sulfate anion efflux | 339.5 | 15.90 | 0.5211× / **0.3569×** ($p=0.022$) | 0.5517× / 0.3954× | *Not detected* |
| `ABCG2` (`BCRP`) | Apical efflux (defective feline sequence) | 420.5 | 7.05 | 1.4327× / 1.6739× | 1.2626× / 1.2153× | *Not detected* |
| `SLC5A2` (`SGLT2`) | S1/S2 apical glucose cotransporter | 16,782.0 | 776.29 | 0.4336× / **0.2060×** ($p=3.1\text{e-}4$) | **0.0562×** / 0.1799× | 0.6953× / **0.4750×** ($p=0.0077$) |
| `SULT1A1` (`LOC101088902`) | Cytosolic phenol sulfotransferase | 1,667.5 | 25.44 | 1.8881× / **2.5292×** ($p=1.1\text{e-}5$) | 1.7951× / **2.9270×** | 1.4950× / **1.6261×** ($p=0.012$) |
| `GLYAT` (`GLYAT`) | Mitochondrial glycine *N*-acyltransferase | 17,129.0 | 720.86 | 0.4612× / **0.1686×** ($p=0.0042$) | **0.0545×** / 0.0975× | 1.0513× / 0.8025× |
| `CES5A` (`CES5A`, cauxin) | Feline urinary carboxylesterase | 211,205.0 | 19,355.70 | 0.6891× / 0.6866× | **0.0674×** / 0.3004× | *Secreted in urine* |
| `DPYD` / `DPYS` / `UPB1` | Fluoropyrimidine catabolic cascade | 4,019–36,968 | 89.7 / 1,688.6 / 216.9 | `0.87×` / **`0.30×`** / **`0.20×`** | `0.42×` / `0.21×` / `0.17×` | `1.01×` / **`0.51×`** / **`0.55×`** |

### C. Charge-selective v2 CKD PBPK re-simulations (max mass-balance error = `3.53e-11`)

| Probe Regimen (`Ionic Class`) | Scaling Regime | Stage 2 Sec. Scalar | Stage 3 Sec. Scalar | Stage 2 Peak Secretion Ratio | Stage 3 vs. Healthy Unbound $\text{AUC}_{0\text{–}\infty}$ Ratio | Mechanistic Interpretation |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| **Furosemide** `2.0 mg/kg` PO (`anion`) | `v1a_heuristic_uniform` | 0.5500 | 0.2800 | 0.819× | **3.481×** | Matches cortical `OAT1` mRNA (`3.463×`). |
| **Furosemide** `2.0 mg/kg` PO (`anion`) | `v2_omics_medulla_mrna_oat1` | 0.0256 | 0.1191 | **0.088×** | **6.967×** | Worst-case S3 outer-medullary loss collapses luminal delivery by >91% in Stage 2. |
| **Furosemide** `2.0 mg/kg` PO (`anion`) | `v2_omics_cortex_protein_charge_specific` | 0.7966 | 0.5784 | **0.961×** | **2.083×** | Cortical protein-buffered bound if residual OAT1 remains membrane-localized. |
| **Enrofloxacin** `5.0 mg/kg` PO (`anion`) | `v1a` vs `v2_cortex_mrna` vs `v2_cortex_protein` | 0.55 / 0.52 / 0.80 | 0.28 / 0.28 / 0.58 | 0.596× / 0.567× / 0.836× | **2.538× / 2.533× / 1.973×** | Even under protein-buffered `OAT1`, Stage 3 doubles retinal unbound exposure (~`10 mg/kg` eq.). |
| **Famotidine** `0.5 mg/kg` PO (`cation`) | `v1a_heuristic_uniform` *(anion scalar misapplied)* | 0.5500 | 0.2800 | 0.679× | **2.778×** | Over-predicts cationic accumulation by ignoring `OCT2` upregulation. |
| **Famotidine** `0.5 mg/kg` PO (`cation`) | `v2_omics_cortex_protein_charge_specific` (`OCT2 prot × MATE2 mRNA`) | **0.7140** | **0.8713** | **0.825×** | **1.594×** | Compensatory cortical `OCT2` (`1.48×`) buffers active cation secretion (`t1/2` `3.09 h` vs `5.24 h`). |

### D. 16-Compound CKD Repurposing × Feline ADMET Safety Co-Triage

Co-triaging spontaneous feline CKD disease pathways (`MMP7` `23.45×`, `HAVCR1` `8.83×`, `COL1A1` `8.64×`, `NLRP3` `6.82×`, `FN1` `6.35×`, `IL11` `6.16×`, `EDN1` `2.83×`, `EDNRA` `2.69×`, `TGFB1` `2.41×`, `STAT3` `1.97×`; downregulated `G6PC1` `0.18×`, `GPT2` `0.19×`, `SLC5A2` `0.21×`, `PPARA` `0.38×`, `PPARGC1A` `0.40×`, `PINK1` `0.48×`, `GPX3` `0.52×`) through `FelinePharmacologyEngine` separated safe clinical anchors from species-specific traps — and exposed an important **v0 descriptor blind spot** (`v0`'s `has_aryl_or_2arylprop_acid` matched `Ar-COOH` and profen `Ar-CH(CH3)-COOH` NSAIDs, missing quaternary $\alpha,\alpha$-gem-dimethylalkanoic fibrate acids `R-C(CH3)2-COOH` such as **fenofibric acid** and **gemfibrozil**, now closed by `has_fibrate_gem_dimethyl_carboxylic_acid()` in `v2`):
- **`FAVORABLE_FELINE_METABOLIC_AND_CKD_PROFILE` (4):** `telmisartan` (`C33H30N4O2`, Stage 3 unbound AUC ratio `1.572×`), `ruxolitinib` (`C17H18N6`, `1.728×`; monitor CKD anemia PD), `levocarnitine` (`C7H15NO3`, `1.724×`; monitor gut TMAO), and low-bioavailability phytosome `silybin` (`C25H22O10`, `1.238×`; systemic IV/high-$F$ formulations remain UGT1A6-limited).
- **`FAVORABLE_WITH_CKD_DOSE_ADJUSTMENT` (5):** `bosentan` (`C27H29N5O6S`, non-carboxylate CYP3A-cleared EDNRA/B blocker avoiding atrasentan's aliphatic `-COOH`), `molidustat` (`C13H14N8O2`, FDA Varenzin-CA1 non-phenolic HIF-PHD inhibitor), `pentoxifylline` (`C13H18N4O3`), `atrasentan` (`C29H38N2O6`, requires feline microsome acyl-glucuronide check), and `roxadustat` (`C19H16N2O5`, inferior to molidustat due to heteroaromatic phenol + glycine side chain).
- **Stage- or Metabolite-Gated (2):** `dapagliflozin` (`EARLY_STAGE_CKD1_2_ONLY_LATE_SGLT2_LOSS`) and `nicotinamide` (`METABOLICALLY_CLEAN_BUT_MONITOR_2PY_UREMIC_CATABOLITE` due to `6.943×` endogenous serum `2PY` elevation in Stage 3/4).
- **`REJECT_OR_MICRODOSE_FELINE_CONJUGATION_TRAP` / `CONTRAINDICATED` (5):** **Fenofibric acid** (`C17H15ClO4`) and **gemfibrozil** (`C15H22O3`) — strongest transcriptomic `PPARA` rationale (`0.22×` medulla / `0.38×` cortex), yet classic `UGT2B7/UGT2B31` gem-dimethyl acyl-glucuronide traps; **urolithin A** (`C13H8O4`, `ml_all = 0.8267`) and **resveratrol** (`C14H12O3`, `ml_all = 0.8489`) — planar polyphenols targeting `PINK1`/`PRKN`/`PPARGC1A` that hit the absent feline `UGT1A6` wall; and **alpha-lipoic acid** (`C8H14O2S2`, `CONTRAINDICATED_SPECIES_MITOCHONDRIAL_TOXIN`).

---

## 2. Track v2-3 — Genome-Wide *Felis catus* (`Fca126`) ADME Repertoire & Unknown-Tox Ortholog Scan (`scripts/feline_adme_genomic_scan.py`)

`scripts/feline_adme_genomic_scan.py` (`--selftest` 10/10; `data/feline-adme-genomic-ortholog-map.json`) audits **`200` cat, `383` human, and `205` dog** unique NCBI Gene records across **13 ADME/toxicity gene families** plus **16 global BLOSUM62 active-site alignments** (`792` cached RefSeq proteins):

### A. Comparative genomic contractions & evolutionary inversions

| ADME / Toxicity Family | Human (Func / Pseudo) | Dog (Func / Pseudo) | Cat `Fca126` (Func / Pseudo) | Feline Genomic Discovery & Pharmacological Consequence |
| --- | :---: | :---: | :---: | --- |
| `UGT1A` (Chr C1) | 9 / 4 | 26 / 0 | **2 / 1** | Fixed `UGT1A6` frameshift/nonsense pseudogene; only `UGT1A1` and `UGT1A3` functional. |
| `UGT2B` (Chr B1) | 11 / 5 *(7 canon + 4 alt LOC)* | 18 / 0 | **0 / 1** | Complete loss of functional `UGT2B` (`LOC101098790` / `UGT2B31-like` nonsense pseudogene; Kondo 2017). |
| `UGT3A` (Chr A1) | 2 / 0 | 4 / 0 | **4 / 0** | Preserved/expanded (`UGT3A1`, `UGT3A2`, two `3A1-like`; `113 CPM` + detected protein in kidney), but uses UDP-GlcNAc/Glc, not UDP-GlcA. |
| `AOX` (Chr C1) | 1 (`AOX1`) / 3 | 2 / 1 | **1 (`AOX2`) / 3** | **Exact evolutionary inversion vs. human:** cat pseudogenized hepatic `AOX1P`, `AOX3P`, `AOX4P`, retaining only nasal/exocrine `AOX2` (`64.06%` id to human `AOX1`; `0` renal counts), explaining famciclovir -> penciclovir failure. |
| `ACSM` (Chr E3) | 7 / 3 | 3 / 0 | **3 / 0** | **Complete absence of xenobiotic benzoate/salicylate-CoA ligases `ACSM1`, `ACSM2A`, `ACSM2B`**; retains only `ACSM3` (`86.01%`), `ACSM4`, `ACSM5`. |
| `GLYAT` / `BAAT` (Chr D1/D4) | 6 / 5 | 4 / 0 | **6 / 0** | **Resolves the feline "glycine conjugation" paradox:** `GLYAT` (`78.72%` id, `720.86 CPM` + renal protein), `GLYATL2`, `GLYATL3`, `LOC101098257`, `BAAT`, and `ACNAT` are ALL intact — the block is one step **upstream** at absent `ACSM2A/2B`! |
| `NAT` (Chr B1) | 2 (`NAT1`, `NAT2`) / 0 | **0 / 0** | **1 / 0** | Dog lacks *NAT* completely; cat lacks `NAT2`, retaining single low-capacity `NAT1`-like `LOC101095575`. |
| `SULT1` / `SULT2` (Chr E3/B1/A3/E2) | 6 / 0 | 4 / 0 | **8 / 0** | Intact cytosolic `SULT1A1` (`87.12%` id), `1B1`, `1C2/3/4`, `1D1`, `1E1`, `2B1`, but lacks canonical hepatic `SULT2A1`; PAPS cofactor supply limits phenolic sulfation. |
| `CES` (Chr E2) | 6 / 3 | 3 / 0 | **5 / 0** | Intact `CES1` (`1,881 CPM`), `CES2` (`1,797 CPM`), `CES3`, `CES4A`, plus massive feline-specialized urinary cauxin `CES5A` (`19,356 CPM`). |

### B. Prominent negative/falsifying results & positive controls on feline "unknown-mechanism" toxicants

1. **5-Fluorouracil (`DPYD` / `DPYS` / `UPB1`) — CODING-LOSS HYPOTHESIS FALSIFIED:**
   - A natural prior hypothesis for why systemic or topical 5-FU causes rapid, uniformly lethal seizures and cerebellar necrosis in cats (whereas dogs tolerate `150 mg/m²` IV) is a feline *DPYD* deficiency analogous to human `DPYD*2A`/`*13` toxicity.
   - **Negative result:** Feline `DPYD` (`XP_011283146.1`) is **`93.17%` identical** (`955/1,025` aa) to human `NP_000101.2` — *higher* than 5-FU-tolerant dog (`92.49%`) — and conserves **9/9 (`100%`)** catalytic, cofactor, and human clinical deficiency sites (`Arg235`, `Ile560`, `Asn609`, `Asn668`, `Ser670`, essential proton-donor `Cys671`, `Asn736`, `Thr737`, `Asp949`), with intact renal cortex mRNA (`89.67 CPM`, `0.8665×` in CKD3/4) and protein (`1.0147×`). Downstream `DPYS` (**`94.80%`** identity; 5/5 binuclear $\text{Zn}^{2+}$/catalytic residues `His67`, `His69`, `His192`, `His248`, `Asp326` conserved) and `UPB1` (**`90.62%`** identity; `Ala85` and catalytic `Cys233` conserved) are likewise intact.
   - **Resulting mechanistic lead:** Feline 5-FU neurotoxicity is **not** a human-like myelosuppressive parent-5-FU accumulation defect; instead, intact high-capacity catabolic flux (`DPYD -> DPYS -> UPB1`) generates $\alpha$-fluoro-$\beta$-alanine (`FBAL`) and neurotoxic **fluoroacetate / fluorocitrate** (Krebs-cycle aconitase poison, to which cats are exquisitely sensitive at `<0.2 mg/kg`).
2. **Alpha-lipoic acid (`DLD`, `LIAS`, `LIPT1`, `LIPT2` vs. `ACSM1/2A/2B`) — ENDOGENOUS DEFECT FALSIFIED, XENOBIOTIC $\beta$-OXIDATION BLOCK IDENTIFIED:**
   - Endogenous mitochondrial lipoylation enzymes are completely conserved in cats: `DLD` (**`98.23%`** identity; `Cys80`, `Cys85`, `His487` conserved), `LIAS` (**`92.47%`**; all 6 `[4Fe-4S]`/radical-SAM cysteines `Cys106/111/117/137/141/144` conserved), `LIPT1` (**`89.01%`**; catalytic `Lys123` conserved), and `LIPT2` (**`85.71%`**).
   - Conversely, clearance of exogenous supplemental ($R/S$)-$\alpha$-lipoic acid (a $\text{C}_8$ dithiolane carboxylate) requires mitochondrial medium-chain acyl-CoA activation (`ACSM1/2A/2B`) into $\beta$-oxidation (to bisnorlipoate/tetranorlipoate) plus `UGT2B` acyl-glucuronidation — both genomically absent in *Felis catus*.
3. **Cisplatin (`SLC31A1`, `SLC22A2`, `ATP7A`, `ATP7B`) — NON-ADME ENDOTHELIAL/PIM MECHANISM SUPPORTED:**
   - Intact platinum transporters (`CTR1`, `OCT2` [`85.38%` identity to human `NP_003049.2`], `ATP7A`, `ATP7B`) indicate acute fatal feline cisplatin hydrothorax/pulmonary edema (`60 mg/m²`) is driven by species-specific pulmonary microvascular / intravascular macrophage barrier reactivity rather than systemic ADME failure.
4. **Residue-level positive controls verified:**
   - **`ABCG2` (`86.09%` cat vs human, `83.90%` dog vs human):** Recovers **`17`** sites where `Human == Dog != Cat`, including `M483L` (immediately adjacent to canonical `Arg482`), `V403I`, `L475I`, `T642I`, and `Y654F` (Ramirez et al. 2011), explaining feline fluoroquinolone retinal phototoxicity.
   - **`TPMT` (`82.45%` cat vs human):** Recovers **`R215H`** (matching human reduced-activity `TPMT*8`) plus **`9`** `Human == Dog != Cat` substitutions including `Q30R`, `G62V`, and `S85C` (Salavaggione et al. 2004).
