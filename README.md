# Feline Conjectures — Open Feline Pharmacology, Cardiology Genomics & Immunoinformatics

[![DOI](https://zenodo.org/badge/github/1501360450.svg)](https://doi.org/10.5281/zenodo.25363276)

*A creation of the **NioLiv** project (*nio liv* — Swedish for "nine lives"), started as an independent citizen-science effort to bring open, reproducible computational synthesis to under-resourced feline medicine.*

**Status:** Project 1 (`v0`–`v3d` + `1d` + `1e` + `1f` + `1g`: CKD omics, liver `v3`/`v3c` `DPYD` & `CYP2C21P` audit, 161-compound pro-metabolite scanner, oncology/clinical panel, feline `OSCC` genomics & `GSE287276` primary tumor RNA-seq, feline `FIC`/`FLUTD` neuro-urothelial genomics, two-cohort carnivore hepatic nutrient-metabolism atlas & FHL triage, feline `IBD` vs. `LGITL` genomics & `82.39x`/`91.63x` hepatic `HSD11B1` bioactivation deficit [`187` total unique compounds]), Project 1b (`v1`–`v2b`: HCM target genomics, 4-cohort clinical RNA-seq, `84,352`-nucleus SoupX `GSE255296` snRNA-seq deconvolution with 160-test BH-FDR, literature-calibrated comorbid CHF+CKD PBPK), Project 1c (Feline Diabetes `IAPP`/`GLP1R` `W33S`/incretin/SGLT2), and Project 2 (`v0`–`v4`: 6-pathogen `1,015`-record / `657`-unique-variant exact sequential `HiGHS` MILP set-cover benchmark + top-3 `FLA` 16-unique-peptide factorial wet-lab scan kit) complete and verified (`v1.3.0` Phase 2 Multi-Disease, Carnivore Metabolism, `v4` MILP & Explorer Edition, `2026-12-20`, **25 structured conjectures `FC-01`–`FC-25`**).  
**Scope:** Reproducible, lab-independent computational synthesis, falsification audits, and prioritization tooling for *Felis catus* pharmacology, chronic kidney disease (CKD) pharmacokinetics, hypertrophic cardiomyopathy (HCM) target/CYP2C genomics, and defensive veterinary vaccine immunoinformatics.

> **Epistemic boundary:** Compute here generates, audits, and prioritizes hypotheses; it does **not** prove clinical efficacy or safety. Every claim below is paired with its exact source dataset, reproduction command, negative/falsifying checks, and the wet-lab experiment required to confirm or refute it.

---

## Why this project exists

Domestic cats are physiological and genomic outliers where human, mouse, and canine models routinely mislead—from feline glucuronidation loss (*UGT1A6* / *UGT2B* pseudogenization) and renal transporter inversions to divergent feline MHC (*FLA*) peptide-binding grooves. At the same time, feline medicine is severely under-resourced relative to human biotech.

This repository packages two reusable computational resources built exclusively from public multi-omics, RefSeq genomes, viral field isolates, and deposited crystal structures—plus an honest record of **pre-registered hypotheses that failed** so future researchers and AI agents do not repeat dead ends.

- **For AI agents / automated pipelines:** start at [`llms.txt`](llms.txt) and [`data/feline-conjectures-catalog.json`](data/feline-conjectures-catalog.json).
- **For veterinary & immunology researchers:** open the self-contained zero-backend browser explorer [`docs/explorer.html`](docs/explorer.html), or start at [`docs/feline-conjectures-catalog.md`](docs/feline-conjectures-catalog.md), [`docs/project1-v2-omics-and-adme-genomics.md`](docs/project1-v2-omics-and-adme-genomics.md), and [`docs/project2-v2-fcov23-and-fla-population.md`](docs/project2-v2-fcov23-and-fla-population.md).

---

## Headline Conjectures & Falsifications

Full structured catalog in [`docs/feline-conjectures-catalog.md`](docs/feline-conjectures-catalog.md) and [`data/feline-conjectures-catalog.json`](data/feline-conjectures-catalog.json).

### Project 1 — Feline Pharmacology, Spontaneous CKD Multi-Omics & ADME Genomics
1. **Single-point renal organic-anion bottleneck (`OAT3` silence) & inverted cation extrusion (`MATE2 >> MATE1`):** In spontaneous feline CKD multi-omics (`GSE303653` / Summers et al. Dec 2025), renal `SLC22A8` (`OAT3`) is functionally silent (median `19.0` cortex raw counts vs. `27,040.5` for `SLC22A6`/`OAT1`; ratio `0.000703`), and `SLC47A1` (`MATE1`, median `4.0`) is replaced by `LOC101084495` (`SLC47A2`/`MATE2`, `16,845.0` counts; `542.81` CPM)—inverting rodent renal cation models.
2. **Charge-selective CKD transporter divergence (`OCT2` up `1.48x` vs. `OAT1` down):** Cortical `SLC22A2` (`OCT2`) protein increases to `1.476x` ($p = 0.0317$) in IRIS Stage 3/4 CKD while `OAT1` mRNA falls to `0.282x` (`0.0256x` in early Stage 1/2 outer medulla). Charge-selective PBPK predicts substantially lower Stage 3 unbound AUC inflation for `OCT2`/`MATE2` cations (famotidine `1.594x` vs. `2.778x` under uniform anion scaling), while intrarenal `SULT1A1` (`LOC101088902`) surges `2.53x` mRNA / `1.63x` protein alongside `ABCC2` loss (`0.357x`).
3. **Quantified `SGLT2` therapeutic window & `2PY` nicotinamide hazard in late CKD:** Multiplying `GFR_ratio × SGLT2_protein_ratio` lowers filtered-glucose SGLT2 capacity from `1.000` (healthy) to `0.375` (Stage 1/2) and `0.142` (Stage 3/4). Meanwhile, serum `N1-methyl-2-pyridone-5-carboxamide (2PY)` rises `6.943x` ($q = 0.0026$) and `4-ureidobutyrate` rises `6.683x` alongside `80.2%` cortical `UPB1` mRNA loss.
4. **Resolution of the feline glycine-conjugation paradox (`ACSM1/2A/2B` absent upstream of intact `GLYAT`) & `UGT2B31` fibrate trap:** Across 13 ADME families in *Felis catus* (`Fca126`), `GLYAT` is intact (`78.72%` identity to human, `720.86` CPM + renal protein), whereas upstream xenobiotic CoA ligases `ACSM1`, `ACSM2A`, and `ACSM2B` are absent. Together with complete `UGT2B` loss, this flags quaternary gem-dimethyl fibrates (`fenofibric acid`, `gemfibrozil`) and exogenous `alpha-lipoic acid` despite intact endogenous mitochondrial lipoylation (`DLD`/`LIAS`/`LIPT1`/`LIPT2`).
5. **Falsification of *DPYD* coding loss in feline 5-fluorouracil neurotoxicity:** Feline `DPYD` (`93.17%` identity to human, `9/9` catalytic/deficiency sites conserved, `89.67` CPM + `1.01x` CKD protein), `DPYS` (`94.80%`), and `UPB1` (`90.62%`) are intact—ruling out human-like parent-5-FU coding deficiency and pointing instead to intact catabolism generating neurotoxic `FBAL`/fluoroacetate/fluorocitrate.
6. **Evolutionary `AOX` inversion (`AOX2` retained; hepatic `AOX1P/3P/4P` pseudogenized):** Explains poor feline hepatic bioactivation of `famciclovir -> penciclovir`.
13. **Primary feline liver & 7-organ Cat vs. Dog ADME audit (`FC-13` & `FC-16`, [`docs/project1-v3-feline-liver-adme.md`](docs/project1-v3-feline-liver-adme.md); `v1.3.0` self-corrected in [`docs/project1f-feline-hepatic-lipidosis.md`](docs/project1f-feline-hepatic-lipidosis.md)):** Across two independent primary feline liver/kidney cohorts (`GSE162142` matched 3-cat vs. 3-dog atlas + `GSE43013` 3-cat replication) plus Bgee `Felis_catus_9.0` RNA-Seq and cloned liver cDNAs (`LC184273.1`–`LC184276.1`): feline liver robustly expresses `GLYAT` (`49.52` vs `42.57` raw TPM; `72.30` vs `170.13 pcTPM` [`0.425x`], closing `FC-04`), `DPYS` (`478.19` vs `352.93 pcTPM` [`1.35x`]; `315.3` vs `87.8` raw TPM), and `UPB1` (`206.37` vs `196.07 pcTPM` [`1.05x` parity]; `140.1` vs `49.5` raw TPM), silences `AOX2` (`0.05` raw / `0.07 pcTPM` & `0` Bgee liver calls, closing `FC-06`), proves gold-quality hepatic **`DPYD`** (`Bgee 94.56`, $p = 7.55\times10^{-7}$, `#1` organ, closing `FC-05`'s liver caveat), confirms **`24.09x` lower `CYP2C21P` `pcTPM`** (`31.00` vs `746.93`; `XM_019813570.3` frameshift + codon-237 stop -> `4 -> 1` feline `CYP2C` collapse) and real `+425 bp` intron-1 retention in `CYP2C41v2`/`X2`–`X11` (while `[v1.3.0 Project 1f self-correction]` resolves `CanFam3.1`'s `59.37%` hepatic `Rfam` ncRNA dilution and Chr 28 tandem `CYP2E1`, showing canonical canine `ENSCAFG00000013318` [`3,640.68 pcTPM`] matches feline `CYP2E1` [`3,478.13 pcTPM`, `0.955x` high carnivore parity]), and proves renal `OAT3` silence is uniquely feline (`648.46x` paired within-animal / `632.73x` unrounded group-mean vs dog; `628x` historical v3 approximation) while `MATE2 >> MATE1` is carnivore-shared.
15. **Systematic Phase I Pro-Metabolite `UGT1A6`/`UGT2B31` Scanner & 24-Drug Oncology/Clinical Panel (`FC-15`, [`docs/project1-v3b-prometabolite-traps.md`](docs/project1-v3b-prometabolite-traps.md), [`docs/project1-v3d-oncology-clinical-panel.md`](docs/project1-v3d-oncology-clinical-panel.md)):** Deterministic SMILES-graph Phase I audit with closed-shell stoichiometry & nitrogen-rule invariants across all `161` deduplicated compounds (`158` unique drugs + `3` prodrug benchmarks) surfaces `17` hidden Tier 1 pro-metabolite blindspots (`pimobendan -> UD-CG 212`, `tramadol -> M1`, `fenofibrate -> fenofibric acid`, `dapagliflozin` vs clean `velagliflozin`/`canagliflozin`, `bosentan`, `atrasentan`, `sildenafil`, `prazosin`, `vincristine`, `vinblastine`), `13` Tier 1 amplifiers, `22` Tier 2 watches (`empagliflozin`/`bexagliflozin` cyclic/branched aryl-ethers), `50` parent-flagged compounds, `59` truly clean low-risk compounds (`0` toxic parents), and structurally flags oral 5-FU prodrug **`capecitabine`** (`CES1_5FU_DPYD_fluoroacetate_prodrug_hazard_v3`).

### Project 1b — Feline Hypertrophic Cardiomyopathy (HCM) & Cardiorenal Comorbidity (`v1`–`v2b`)
11. **Feline HCM PD-vs.-PK asymmetry & `Fca126` `CYP2C` collapse (`FC-11` / `FC-16`, [`docs/project1b-feline-hcm-cardiorenal.md`](docs/project1b-feline-hcm-cardiorenal.md)):** Across 10 core HCM/cardiorenal targets, `67/67` (`100%`) verified binding-pocket residues are conserved in cats, whereas *Felis catus* retains only **`1` intact `CYP2C` gene (`CYP2C41`, with non-productive `+425 bp` intron-1 liver splicing) plus pseudogene `CYP2C21P`** (vs. 4 human `CYP2C8/9/18/19`), explaining why empirically calibrated **aficamten** (`CID 139331495`, `C18H19N5O2`, human `fm_cyp2c ~ 0.57` + `~43%` `CYP2D6/3A4` escape; feline PO $t_{1/2} \approx 52\text{ h}$ in Sharpe/Stern 2023 `PMC10099566`) runs `~5x` slower than dog/rat yet `~4x` faster than `CYP2C19`-dominant **mavacamten** (`fm_cyp2c = 0.82`).
12. **Hidden Phase I phenolic pro-metabolite `UGT1A6` trap (`FC-12`):** Parent **pimobendan** (`0` phenolic OH) scores clean in parent-only screeners, while active **`O-desmethylpimobendan (UD-CG 212)`** triggers `UGT1A6_planar_or_polyphenol` (generalized across 161 compounds with automatic CLI tier escalation under `--check-metabolites` in `FC-15`).
14. **Clinical 4-cohort feline HCM bulk RNA-seq (`FC-14`, `GSE275971` + `GSE296746`) & `84,352`-Nucleus SoupX-Inspired Single-Nuclei `MYBPC3`-HCM Deconvolution (`FC-17`, `GSE255296`, [`docs/project1b-v2a-hcm-snrna-deconvolution.md`](docs/project1b-v2a-hcm-snrna-deconvolution.md)):** Clinical bulk HCM shows 4/4-cohort `IL11` surge (`3.55x–13.14x`, shared with CKD `6.16x`), `PPARA` collapse, and `52%–87%` `PDE3A`/`CACNA1C`/`NR3C2` erosion vs preserved `MTOR`. SoupX-inspired count subtraction across `10` primary feline `MYBPC3`-HCM hearts (`7 HOM` vs `3 WT`, `84,352` assigned nuclei, `0` marker/probe/DE overlap, 160-test BH-FDR: `0/160` at `q < 0.10`, `min q = 0.705`, retracting `v1.2.0`'s ambient `EC AGTR1` signal) shows intact colony cardiomyocyte/vascular `PDE3A` & `CACNA1C` vs late clinical bulk erosion, peak macrophage `NR3C2` (`562.0 CPM`) & endothelial/myeloid `FKBP1A` (`136.3/52.2 CPM` vs CM `9.9 CPM`, `Felycin-CA1` expressed across all 5 lineages), very low nuclear cardiac `SLC5A2` (`1.03 CPM` in CM), and exploratory fibroblast `THBS4` localization (`86.7%` FB UMI share, `21.38 vs 6.07 CPM`, `3.52x` FB nominal $p_U = 0.033$).
18. **Literature-Calibrated Comorbid Feline Cardiorenal Syndrome (`CHF + IRIS Stage 2–4 CKD`) PBPK (`FC-18`, [`docs/project1b-v2b-cardiorenal-pbpk.md`](docs/project1b-v2b-cardiorenal-pbpk.md)):** 10-state ODE PBPK (`9.03e-14` mass balance, `0.28%` max AUC tail, `7/8` healthy feline baselines calibrated to published feline PK) quantifies IVIVE-projected `mavacamten` (`t1/2 365.9 h`, multi-compartment repeated-dose `Rac_AUC 12.98x`, `Rac_Cmax 6.37x`, swept across `[0.05..1.00]`) vs. Sharpe/Stern-2023-calibrated `aficamten` (`89.9 h`, `Rac_AUC 4.88x`, `Rac_Cmax 4.59x`), `45%–77%` peak loop-diuretic luminal NKCC2 rate collapse (`furosemide` `55.3%`/`35.3%`; Roche-Catholy-2022-calibrated `torsemide` `12.03 h`, `37.1%` renal / `62.9%` hepatic -> `35.3%`/`23.0%`), neutral-efflux `apixaban` (`3.34 h` Myers 2015 -> `2.51x` Stage 4) vs. `rivaroxaban` (`7.71 h` Dixon-Jimenez 2016 -> `2.88x`), serial harmonic `OCT2+MATE2` `atenolol` buffering (`3.66 h` Quiñones 1996 -> `2.12x` vs `3.22x` naive; `2.39x` OCT2/MATE2 proxy), and GFR-independent `sirolimus` (`Felycin-CA1`, `71.82 h` FDA NADA 141-604, `0.1%` renal).

### Project 1c — Feline Diabetes Mellitus Comparative Genomics & Drug Triage (`FC-20`, [`docs/project1c-feline-diabetes-iapp-incretin.md`](docs/project1c-feline-diabetes-iapp-incretin.md))
20. **Feline `GLP1R` `W33S` Oral Small-Molecule Agonist Gate & 4-Species `IAPP` Core Audit (`FC-20`):** Grounding the primate `Trp33` vs. non-primate `Ser33` small-molecule sensitivity gate (Kawai 2020 `PMID:33177239`; Griffith 2022 `PMID:35647711`) directly in *Felis catus* `Fca126` `GLP1R` (`XP_023109706.1`) verifies cats carry **`Ser33` (`W33S`, matching dog & mouse)**, predicting potency loss for human-`W33`-dependent oral non-peptide GLP-1R agonists (**orforglipron**, **danuglipron**) while peptide incretins (`semaglutide`, `exenatide`, `tirzepatide`) retain `7/8` `GLP1R` (`+K197R`) + `8/8` `GIPR` conserved contacts. Mature 37-aa `IAPP` verifies `cat/dog SNNLGAILSP` (`0` internal core prolines) vs. `human SNNFGAILSS` and `mouse SNNLGPVLPP` (`3` prolines); `SLC5A2` (`8/8`), `DPP4` (`6/6`), `GIPR` (`8/8`), and `INSR` (`5/5`) pockets are 100% conserved; and clearance-based triage prioritizes hepatobiliary `linagliptin` (`CKD_adj=False`) over renal `sitagliptin` (`CKD_adj=True`) and `CYP2C9`-cleared `glipizide` (pending feline PK/PD validation).

### Project 1d–1g — Feline Oncology (`OSCC`), Urinary (`FIC`/`FLUTD`), Carnivore Liver (`FHL`) & Enteric (`IBD` vs. `LGITL`) Synthesis (`FC-21`, `FC-23`–`FC-25`)
21. **Two-Cohort Carnivore Constitutive Hepatic Nutrient-Metabolism Atlas & `Fca126` `GCKR`/`GCK` Audit (`FC-21`, [`docs/project1f-feline-hepatic-lipidosis.md`](docs/project1f-feline-hepatic-lipidosis.md)):** Resolving a `59.37%` `CanFam3.1` hepatic `Rfam` small-ncRNA compositional dilution (`2.705x`) across `13,751` (`GSE162142`) and `8,768` (`GSE43013`) candidate 1:1 nuclear protein-coding orthologs via 4 normalization arms + filtered Smyth empirical Bayes (`68/73` strict 4-arm, `73/73` allowing $|\log_2\text{FC}|<0.10$; `13/13` core two-cohort replication) verifies `Fca126` `GCKR` disruptive coding lesions (`XM_023250920.2`: `2` frameshifts, `2` internal `TGA` stops `X223`/`X325`, `-151 aa` C-term) alongside an intact-ORF/hepatically silent `GCK` (`0.10` vs `61.76` in `GSE162142` & `0.00` vs `530.35 o_pcTPM` in `GSE43013`, `0/6` cats $\ge 1$), two-cohort `CSAD` (`11.21` vs `205.17` in `GSE162142` [`log2FC -4.51`] & `9.47` vs `471.59` in `GSE43013`), `FADS1` (`0.78` vs `98.59` [`-6.27`] & `1.10` vs `113.96`), `ASS1-ASL-ARG1`, and `MAT1A` reductions (plus single-cohort `GSE162142` `FADS2` `0.14` vs `271.50 o_pcTPM` [`-8.70`; cat Ens62 N/A in `GSE43013`]; `PEMT/MAT1A` `18.30x`, $p = 0.0122$; preserved renal `ASS1` `0.74x`), elevated `ACMSD` (`53.0x` `ACMSD/HAAO` branch ratio) and `DGAT1`/`DGAT2`, non-deficient baseline `APOB`/`MTTP`/`CPT1A`/`SLC22A5`, `0` clinical FHL RNA-seq series in GEO, and `8` non-overlapping FHL compounds (`161 -> 169`).
23. **Feline `OSCC` Pocket (`56/56`) vs. Ectodomain (`15/19`) Dichotomy, `GSE287276` Pretreatment Tumor RNA-seq & `Gefitinib` Hidden `UGT1A6` Trap (`FC-23`, [`docs/project1d-feline-oscc.md`](docs/project1d-feline-oscc.md)):** Across `7` OSCC targets (`28` 4-species RefSeq proteins; retracted `PMID:30998743` excluded), `56/56` (`100.0%`) intracellular TKI/COX-2 pocket sites are conserved in `Fca126` whereas ectodomain biologic epitopes reach `15/19 = 78.95%` conservation (`4/19 = 21.05%` divergence: `EGFR` `1YY9` `K467Q`/`S492N` [`PMID:22270724`], `CD274` `4ZQK` `R113C`/`M115L`). In `GSE287276` (`n = 19` spontaneous feline OSCC pretreatment biopsies, `PMC12404672`), `7/7` targets pass $\ge 10$ counts in `19/19` tumors (`PDGFRB` `74.94` & `ERBB2` `58.12` > `EGFR` `20.30` & `KDR` `16.26 TPM`), and adding `6` oncology compounds (`169 -> 175`) exposes **`gefitinib`** (`M523595` `C21H22ClFN4O3`) as a hidden Tier-1 `UGT1A6` trap vs. **`erlotinib`** (`0` Tier-1 traps — major human aliphatic `OSI-420/OSI-413` `C21H21N3O4` is non-phenolic — with `2` modeled Tier-2 aryl-ether cleavage watches `C19H17N3O3`) and **`afatinib`**/`toceranib` (`0` Tier-1).
24. **Feline `FIC`/`FLUTD` Neuro-Urothelial Genomics, `TRPV1 L547M`, Null Clinical RCTs & Off-Label $\alpha_1$-Antagonist `UGT1A6` Traps (`FC-24`, [`docs/project1e-feline-fic.md`](docs/project1e-feline-fic.md)):** `ADRA1A`/`ADRA1D`/`TACR1`/`P2RX3` (`5YVE` `V61`, `N190`)/`NR3C1`/`SLC6A4` pockets are `100%` conserved alongside sensory **`TRPV1 L547M`** (`Met549`), `0` public feline bladder RNA-seq series exist in GEO, and adding `6` urinary compounds (`175 -> 181`) uncovers double hidden Tier-1 phenolic `UGT1A6` traps in **`tamsulosin`** (`M-1`/`M-4`, `PMID:9849639`, `PMID:8810034`) and **`alfuzosin`** (plus `dantrolene` `aminodantrolene -> NAT2`, `PMID:29522712`), contrasted transparently against null placebo-controlled feline RCTs (`prazosin`, `NAG`, `PPS`, acute `amitriptyline`).
25. **Feline `IBD` vs. `LGITL` Hepatic `HSD11B1` `82.39x`/`91.63x` `Prednisone` Bioactivation Deficit Hypothesis, `3KQ4` `CUBN` Asymmetry, 2-Cohort `TPMT` & Triple-Pathway Salicylate Traps (`FC-25`, [`docs/project1g-feline-ibd-lymphoma.md`](docs/project1g-feline-ibd-lymphoma.md)):** Primary feline liver expresses **`82.39-fold` lower `HSD11B1` `all_pcTPM` (`7.0821` vs `583.4686`)** and **`91.63-fold` lower `o_pcTPM` (`10.12` vs `927.62`, $q = 2.65\times10^{-8}$; `49.07x` Kd/Lv)** than dog despite `8/8` cat–dog `1XU7` active-site identity and preserved `H6PD` (`PMID:15280030`) — offering a testable first-pass hepatic hypothesis for `~4x` lower oral `prednisone -> prednisolone` AUC (`PMID:23473553`). Coordinate measurement of `PDB 3KQ4` `CUBN` (`PMID:20237569`) proves `15/15` conservation across `9/9` `CUB8` contacts, `P1297`, and `5` `CUB6` sites vs `6` divergent `CUB6` IF/$\text{Ca}^{2+}$-loop positions (`N1101E..D1149G`) alongside `100%` conserved `PPP3CA` (`1MF8` `14/14` incl. `V314`), `PPIA` (`10/10`), `NR3C1` (`9/9`), `AMN` (`8/8`), `ABCB1` (`11/11`, `c.1930_1931delTC` mechanistic P-gp extrapolation from `PMID:25660379`), and germline `STAT5B` (`6/6`; somatic `N642H` `7/42` & `5/17` `ARMS-qPCR` [`PMID:34680385`] vs `30/41` [`~73%`] `ddPCR` [`PMID:43210927`]), two-cohort lower feline `TPMT`, and triple-pathway traps on **`mesalamine`** and **`sulfasalazine`** (`181 -> 187` total compounds).

### Project 2 — Feline Immunoinformatics & Defensive Vaccine Design (`v0`–`v4`)
7. **Pre-registered pan-HLA Transfer Gate FAIL on both feline MHC Class I and Class II:** Using `NetMHCpan`-style contact pseudosequences, feline `FLA` lies far outside the HLA interpolation manifold: Class I `median(D_FLA) = 0.6618 < P10(D_HLA) = 0.9706` (`0/108` unique grooves pass); Class II `FLA-DRB` `median = 0.6000 < P10(HLA-DRB) = 0.9524` despite `18/18` Stern-groove conservation in `FLA-DRA`.
8. **Quantitative failure audit of ungated 2023–2026 feline *in silico* vaccine papers:** Auditing three recent studies shows `0/11` `FLAI-E*01801` P9 basic anchor match in Chawla et al. 2023 (`DLA-88` surrogate), a hallucinated `>80% Pro@P2` motif on `FLA-K` in Buonocore et al. 2024 (directly contradicted by Qiao et al. 2025 `7XQS`/`7XQT` elution), and `2/50` (`4%`) FIV Gag field conservation in Michalka et al. Mar 2026.
9. **`FCoV-23` Cyprus outbreak S1 wipeout vs. three-way S2 fusion-peptide switch (`RSAVEDLLF` / `GSAIEDLLF` / `RSAIEDLLF`) & 6-Pathogen (`689`-Seq) Empirical Atlas (`FC-09` & `FC-19`, [`docs/project2-v3-fhv-fpv-atlas.md`](docs/project2-v3-fhv-fpv-atlas.md)):** Across 20 `FCoV-23` genomes, `0/59` S1/Domain-0 candidates survive whereas `RSAIEDLLF` (`20/20`) preserves `FLAI-K*00701` (`7XQT`) anchors. Expanded to **6 feline pathogens / `689` field sequences** including `322` QC-passed `FHV-1` (`gB`/`gD`/`gC`) and `FPV` (`VP2`/`NS1`) sequences yielding `530` ultra-conserved ($\ge 95\%$) and `451` strictly `100%`-conserved crystal-anchored 9-mers.
10. **Diploid polygenic `FLA` coverage (`58.3% -> 91.7%`) & Natural 3-Allele Factorial Wet-Lab Master Scan Kit (`FC-10` & `FC-19`, [`docs/project2-v3b-fla-top3-pocket-panel.md`](docs/project2-v3b-fla-top3-pocket-panel.md)):** Solving **`FLAI-K*00302`**, **`FLAI-K*00501`**, and **`FLAI-H*00601`** (`<=73.53%` max identity across all `10,481` IMGT/HLA alleles) lifts Holmes 2013 diploid cat coverage from `7/12` (`58.3%`) to `11/12` (`91.7%`) (`+31` canonical B+F catalog alleles) and forms a natural 3-allele factorial contrast (`K*00302`/`K*00501` `32/34` `E62R`/`Q63N` twin switch sharing exact `9/9` `DTMYIDYTW` F-pocket with solved `7XQU`; `H*00601` identical `9/9` B-pocket + `D77N`/`M81A`/`T97R` F-pocket charge flip + `W167S`) packaged as an unconfounded, 100%-soluble **16-unique-peptide factorial master kit** (`48` allele×peptide measurements, RCSB-verified `RMANVSTGR`/`FLEQIDAYK`/`RSAVEDLLF` controls; zero extrapolation).
22. **6-Pathogen (`1,015`-Record / `657`-Unique-Variant) Exact Sequential `HiGHS` MILP Set-Cover Benchmark (`FC-22`, [`docs/project2-v4-cassette-optimizer.md`](docs/project2-v4-cassette-optimizer.md)):** Expands the 12-antigen corpus from `683` (`689` raw) to **`1,015` QC-passed NCBI antigen records (`996` accession bases; `657` unique protein variants; `FeLV_gag` lifted `12.4x` from `9 -> 112` records / `80` unique `Pr65gag` variants)** and solves a 3-stage sequential lexicographic `HiGHS` MILP (`mip_rel_gap = 0.0`, zero `NetMHCpan`/HLA extrapolation), delivering compact `18`-peptide (`B = 3`/pathogen: `657/657 = 100.00%` pooled `>=1`-hit vs naive top-`B` `33.33%–50.00%` coverage / `50.00%–66.67%` failure rate on `FCoV`/`FIV`/`FHV-1`/`FPV`; `49.88%` equal-pathogen [`52.05%`, `342/657` pooled; `41.55%` equal-12-antigen] distinct-locus `>=2`-hit; `20/20` `FCoV-23` dual `S+N`) and buffered `36`-peptide (`B = 6`: `100.00%` `>=1`-hit & `100.00%` distinct-locus `>=2`-hit) empirical 3-crystal reference panels while explicitly bounding single-groove `FLAI-K*00701` sequence coverage (`363/657 = 55.25%`) and Holmes 2013 observed diploid carrier frequency (`7/12 = 58.33%`).

### Archived / Parked Thread — Feline AIM (`CD5L`)–IgM Sequestration
- Disproved the widely cited ~1,000x feline-vs.-mouse IgM affinity gap and domestic-cat-unique `SRCR3` cluster ([`Context.md`](Context.md)); identified the `C191` antioxidative collision (Kudo 2026); and recorded a pre-registered **GATE FAIL** on the 5-system `6×150 ns` glycan-wedge MD campaign ([`docs/md-glycan-wedge-plan.md`](docs/md-glycan-wedge-plan.md)). Parked pending wet-lab SPR/serum ELISA experiments ([`docs/experiments.md`](docs/experiments.md)).

---

## Quickstart & Offline Verification

All core pipelines ship with deterministic `--selftest` verification suites (Python 3.10+, `numpy`, `scipy`, `scikit-learn`, `biopython`; no external API keys or GPUs required for selftests):

```bash
# Project 1 / 1b / 1c / 1d / 1e / 1f / 1g: Feline pharmacology, CKD/cardiorenal PBPK, liver v3c/1f, HCM snRNA-seq, diabetes, OSCC, FIC & IBD/LGITL (17 suites)
python scripts/feline_metabolic_classifier.py --selftest
python scripts/feline_pbpk_scaffold.py --selftest
python scripts/feline_ckd_pbpk.py --selftest
python scripts/feline_pharmacology_cli.py --selftest
python scripts/feline_ckd_omics_integration.py --selftest
python scripts/feline_adme_genomic_scan.py --selftest
python scripts/feline_liver_adme_audit.py --selftest
python scripts/feline_prometabolite_scanner.py --selftest
python scripts/feline_oncology_clinical_expansion.py --selftest
python scripts/feline_hcm_cardiorenal_triage.py --selftest
python scripts/feline_hcm_snrna_audit.py --selftest
python scripts/feline_cardiorenal_pbpk.py --selftest
python scripts/feline_diabetes_iapp_incretin.py --selftest
python scripts/feline_oscc_genomics_triage.py --selftest
python scripts/feline_fic_neurogenic_triage.py --selftest
python scripts/feline_obligate_carnivore_liver_atlas.py --selftest
python scripts/feline_ibd_lymphoma_triage.py --selftest

# Project 2 & Explorer: FLA Class I/II transfer gates, 6-pathogen atlas, top-3 FLA wet-lab scan kit, MILP cassette benchmark, unified CLI & zero-backend HTML5 explorer (10 suites; 27 total)
python scripts/fla_transfer_gate.py --selftest
python scripts/fla_groove_and_fcov_map.py --selftest
python scripts/fla_class2_pseudoseq_and_gate.py --selftest
python scripts/feline_multipathogen_epitope_atlas.py --selftest
python scripts/feline_v2_fcov23_and_fla_pop.py --selftest
python scripts/feline_fhv_fpv_atlas.py --selftest
python scripts/fla_top3_pocket_panel.py --selftest
python scripts/feline_cassette_optimizer.py --selftest
python scripts/feline_vaccine_cli.py --selftest
python scripts/build_feline_conjectures_explorer.py --selftest
```

Example single-compound pharmacology triage (`v2`, including charge-selective CKD PBPK & `Fca126` alerts):

```bash
python scripts/feline_pharmacology_cli.py \
  --smiles "CC(C)(Oc1ccc(C(=O)c2ccc(Cl)cc2)cc1)C(=O)O" \
  --name "Fenofibric acid" \
  --dose-mg-kg 2.0 \
  --ckd-stage iris_stage3_ckd
```

Example Project 2 vaccine-cassette & ungated-surrogate audit:

```bash
python scripts/feline_vaccine_cli.py \
  --peptides RSAVEDLLF,RSAIEDLLF,YVALQTDVL,LVANGNAAK
```

---

## Repository Map

| Path | Role |
| --- | --- |
| `llms.txt` | Concise AI-agent orientation manifest, schemas, and guardrail rules |
| `data/feline-conjectures-catalog.json` | Machine-readable catalog of 25 falsifiable conjectures & negative results (`FC-01`–`FC-25`) |
| `docs/feline-conjectures-catalog.md` | Human-readable conjectures table with evidence, caveats, and wet-lab tests |
| `docs/explorer.html` | Self-contained zero-backend offline HTML5 explorer (conjectures, 187 compounds, carnivore liver atlas & empirical `FLA` checker) |
| `docs/feline-compute-program-scope.md` | Master program scope and status ledger |
| `docs/project1-v2-omics-and-adme-genomics.md` | Project 1 v2 technical report (CKD multi-omics + `Fca126` ADME scan) |
| `docs/project1-v3-feline-liver-adme.md` | Project 1 v3/v3c technical report (Cat vs. Dog liver audit + Bgee `DPYD` + `CYP2C21P`/`CYP2C41` splicing) |
| `docs/project1-v3b-prometabolite-traps.md` | Project 1 v3b technical report (161-compound deterministic Phase I pro-metabolite trap audit) |
| `docs/project1-v3d-oncology-clinical-panel.md` | Project 1 v3d technical report (24-compound PubChem-verified oncology & clinical expansion panel) |
| `docs/project1b-feline-hcm-cardiorenal.md` | Project 1b v1 technical report (HCM target-pocket genomics, `CYP2C` audit, `GSE275971` clinical omics) |
| `docs/project1b-v2a-hcm-snrna-deconvolution.md` | Project 1b v2a technical report (`GSE255296` `84,352`-nucleus SoupX `MYBPC3`-HCM cell-type deconvolution + BH-FDR) |
| `docs/project1b-v2b-cardiorenal-pbpk.md` | Project 1b v2b technical report (Literature-calibrated comorbid CHF + IRIS Stage 2–4 CKD PBPK) |
| `docs/project1c-feline-diabetes-iapp-incretin.md` | Project 1c technical report (Feline Diabetes `GLP1R` `W33S`, 4-species `IAPP` core & antidiabetic triage) |
| `docs/project1d-feline-oscc.md` | Project 1d technical report (Feline `OSCC` 4-species target genomics, `GSE287276`/`GSE277930` primary tumor RNA-seq & 6-compound oncology triage) |
| `docs/project1e-feline-fic.md` | Project 1e technical report (Feline `FIC`/`FLUTD` neuro-urothelial target genomics, `TRPV1` `L547M`, GEO bladder audit & 6-compound urinary triage) |
| `docs/project1f-feline-hepatic-lipidosis.md` | Project 1f technical report (Two-cohort carnivore hepatic nutrient-metabolism atlas, `Fca126` `GCKR`/`GCK` audit & 8-compound FHL triage) |
| `docs/project1g-feline-ibd-lymphoma.md` | Project 1g technical report (Feline `IBD` vs. `LGITL` 4-species target genomics, `82.39x`/`91.63x` hepatic `HSD11B1` bioactivation deficit, `CUBN` `3KQ4` audit & 6-compound enteric triage) |
| `docs/project2-v2-fcov23-and-fla-population.md` | Project 2 v2 technical report (`FCoV-23`, 367-seq atlas, literature audit, diploid `FLA`) |
| `docs/project2-v3-fhv-fpv-atlas.md` | Project 2 v3a technical report (`FHV-1` & `FPV` 322-seq empirical conservation & 451 100%-conserved 9-mers) |
| `docs/project2-v3b-fla-top3-pocket-panel.md` | Project 2 v3b technical report (Top-3 unsolved `FLA` factorial pocket analysis & 16-unique-peptide wet-lab scan kit) |
| `docs/project2-v4-cassette-optimizer.md` | Project 2 v4 technical report (6-pathogen `1,015`-sequence / `657`-unique-variant exact sequential `HiGHS` MILP set-cover benchmark) |
| `scripts/feline_pharmacology_cli.py` | Unified Project 1 v3b/v1.2.1 pharmacology triage, `--check-metabolites` escalation, ECCS renal CKD & PBPK CLI (`19/19` selftest) |
| `scripts/feline_vaccine_cli.py` | Unified Project 2 v4 6-pathogen (`1,015`-seq / `657`-variant) empirical `FLA` motif, reference-panel & diploid-coverage CLI (`11/11` selftest) |
| `scripts/` | Self-contained, `--selftest`-verified Python analysis and modeling scripts |
| `data/` | Formula-verified compound panels, omics/genomic atlases, and epitope/FLA JSON artifacts |

---

## Known Limitations & Validation Boundaries

- **Validation boundaries:** Bulk tissue TMT proteomics reports relative abundance per $\mu\text{g}$ homogenate protein rather than plasma-membrane transport $V_{\max}$; intact RefSeq coding sequence does not exclude hepatic promoter silencing; and crystal-motif compatibility does not prove *in vivo* immunogenicity or rule out FIP antibody-dependent enhancement (ADE).
- **Small typed `FLA` cohorts:** Diploid carrier estimates (`7/12 = 58.3%`, Wilson 95% CI `32.0%–80.7%`) reflect the largest published multi-locus sequence-typed cat cohorts (`n = 12–25`) and need larger random-bred typing cohorts (`n >= 100`).

---

## Author, Branding & Collaboration

**Feline Conjectures** is a creation of the **NioLiv** project (*nio liv* — Swedish for *"nine lives"*), maintained by **Jonathan Balsvik** (Portland, OR). Feedback, critiques, falsifications, and wet-lab collaborations from veterinary pharmacology, nephrology, cardiology, and feline immunology groups are warmly welcome via GitHub Issues or email (`jonathan.balsvik@gmail.com`). Code is licensed under **MIT**; datasets and documentation under **CC BY 4.0** (see [`LICENSE`](LICENSE) and [`CITATION.cff`](CITATION.cff)).
