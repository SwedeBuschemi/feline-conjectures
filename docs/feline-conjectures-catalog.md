# Feline Pharmacology & Immunoinformatics Conjectures Catalog

**Updated:** 2026-12-19 (`v1.2.0` — 20 structured conjectures `FC-01`–`FC-20`)  
**Machine-readable mirror:** [`data/feline-conjectures-catalog.json`](../data/feline-conjectures-catalog.json)  
**Agent manifest:** [`llms.txt`](../llms.txt)

> **How to read this catalog:** Every entry below is a specific, falsifiable computational conjecture, empirical reanalysis, or methodological gate failure derived from public datasets. None is presented as proven biology or clinical dosing guidance. Each entry lists the exact numbers, reproduction command, key caveats, and the wet-lab experiment that would settle it.

---

## Summary Table

| ID | Project | Status | Core Conjecture / Finding | Headline Quantitative Signal | Primary Wet-Lab Test |
| --- | --- | --- | --- | --- | --- |
| **FC-01** | P1 (CKD Omics) | `TESTABLE_CONJECTURE` | Renal `OAT3` (`SLC22A8`) silence + `MATE2 >> MATE1` inversion | `OAT3/OAT1` raw count ratio `0.000703` (`19` vs `27,040.5`); `MATE2` `16,845` vs `MATE1` `4` | Targeted feline membrane proteomics + OAT1/OAT3/MATE2 vesicle kinetics |
| **FC-02** | P1 (CKD PBPK) | `TESTABLE_CONJECTURE` | Charge-selective CKD divergence (`OCT2` up vs `OAT1` down) + renal `SULT1A1` surge | Stage 3/4 `OCT2` protein `1.476x` ($p=0.032$); early medullary `OAT1` `0.0256x`; `SULT1A1` `2.53x` mRNA; famotidine AUC `1.594x` vs `2.778x` | Paired feline CKD PK of OCT2/MATE2 cation vs OAT1 anion + transporter IHC |
| **FC-03** | P1 (CKD Repurposing) | `TESTABLE_CONJECTURE` | `SGLT2` PD capacity collapse + late-CKD serum `2PY` / `UPB1` trap | `GFR × SGLT2` capacity `1.000 -> 0.375` (St 1/2) `-> 0.142` (St 3/4); serum `2PY` `6.943x` ($q=0.0026$) | IRIS-stratified SGLT2i glycosuria PD + isotope-dilution `2PY` assay |
| **FC-04** | P1 (ADME Genomics) | `TESTABLE_CONJECTURE` | Glycine-conjugation block is upstream `ACSM1/2A/2B` loss (intact `GLYAT`), plus `UGT2B` loss trapping fibrates & exogenous ALA | `GLYAT` `78.72%` id (`720.86` CPM); `ACSM1/2A/2B` & `UGT2B` absent; `DLD` `98.23%`, `LIAS` `92.47%` intact | Feline liver mitochondrial benzoate/ALA CoA-ligase assay + microsome fibrate UGT assay |
| **FC-05** | P1 (ADME Genomics) | `FALSIFIED_PRIOR_HYPOTHESIS` | `DPYD` coding loss falsified for feline 5-FU neurotoxicity; points to intact fluoroacetate flux | Feline `DPYD` `93.17%` id (`9/9` active sites) > dog `92.49%`; `DPYS` `94.80%`, `UPB1` `90.62%` intact | Feline vs canine hepatocyte 5-FU $\to$ `FBAL` $\to$ fluoroacetate flux + hepatic `DPYD` protein |
| **FC-06** | P1 (ADME Genomics) | `TESTABLE_CONJECTURE` | Exact evolutionary `AOX` inversion (`AOX2` retained; hepatic `AOX1P/3P/4P` pseudogenized) | Cat `1` (`AOX2`, `64.06%` id to human `AOX1`) / `3` pseudo vs human `1` (`AOX1`) / `3` pseudo | Feline vs dog liver cytosol screen across `AOX1` prodrugs (famciclovir, zoniporide) |
| **FC-07** | P2 (FLA Gates) | `METHODOLOGICAL_GATE_FAIL` | Pan-HLA transfer fails pre-registered gates on both feline MHC Class I and Class II | Class I median `0.6618 < 0.9706` (`0/108` pass); Class II `DRB` median `0.6000 < 0.9524` | Eluted-ligand LC-MS/MS benchmark across 10-allele `FLA-I` & 8-allele `FLA-DRB` minimax panels |
| **FC-08** | P2 (Lit Audit) | `FALSIFIED_PRIOR_HYPOTHESIS` | Published 2023–2026 ungated feline *in silico* vaccine picks fail empirical crystal anchors & field breadth | Chawla 2023: `0/11` `5XMF` P9 anchor; Buonocore 2024: `>80% Pro@P2` artifact; Michalka 2026: `2/50` FIV Gag | Head-to-head `FLAI-E*01801` / `K*00701` refolding of published picks vs crystal-anchored candidates |
| **FC-09** | P2 (`FCoV-23` Atlas) | `TESTABLE_CONJECTURE` | `FCoV-23` wipes out S1/Domain-0 (`0/59`) but preserves S2/N cores + 3-way S2 fusion-peptide switch (`RSAIEDLLF`) | `19/20` Cyprus genomes Domain-0-deleted; `RSAIEDLLF` `20/20` preserves `S@P2`/`F@P9`; `YVALQTDVL` & `LVANGNAAK` `20/20` + `50/50` | `FLAI-K*00701` refolding + PBMC ELISPOT cross-reactivity (`RSAVEDLLF` vs `RSAIEDLLF`) |
| **FC-10** | P2 (FLA Population) | `TESTABLE_CONJECTURE` | Diploid `FLA` coverage is `58.3%` (`10x` unweighted allele fraction); 3 structures (`K*00302`, `K*00501`, `H*00601`) reach `91.7%` | `7/12` diploid cats covered (95% CI `32%–81%`); `78.3x` classical/non-classical expression; `K*00401` `0/5` parenchymal | Crystal/elution on `K*00302`, `K*00501`, `H*00601` + larger multi-locus DSH typing cohort (`n >= 100`) |
| **FC-11** | P1b (Feline HCM) | `TESTABLE_CONJECTURE` | HCM PD-vs.-PK asymmetry: `67/67` cardiac drug-pocket sites conserved vs. severe `Fca126` `CYP2C` contraction (`CYP2C19`/`2C9` absent) | `MYH7` `98.09%`, `MTOR` FRB `100%`, `F10` `8/8` pocket; cat has only `CYP2C41` (70-aa N-term gap) + `CYP2C21` (`F476V`) | Feline vs. canine hepatocyte `CLint` comparing `mavacamten` vs. `aficamten` & `torsemide` |
| **FC-12** | P1b (Feline HCM) | `TESTABLE_CONJECTURE` | Parent-only ADME screeners miss Phase I phenolic pro-metabolite `UGT1A6` traps (`pimobendan` $\to$ `UD-CG 212`) | Parent `0` phenolic OH vs. active `UD-CG 212` `1` phenolic OH (`UGT1A6` alert); cardiorenal `atenolol` `1.47x` vs `furosemide` `2.00x` | Feline hepatocyte Phase I $\to$ II conjugation screen of *O*-methylated cardiac drugs |
| **FC-13** | P1 v3 (Liver Omics) | `TESTABLE_CONJECTURE` | Primary feline liver RNA-seq closes `GLYAT`/`AOX2` caveats, shows `22.8x` `CYP2E1` & `9.0x` lower `CYP2C21`, and proves `OAT3` silence is uniquely feline (`628x` vs dog) while `MATE2 >> MATE1` is carnivore-shared | Cat liver `GLYAT` `1.16x` dog; `AOX2` `0.05`; `CYP2E1` `22.8x` dog; `CYP2C21` `0.11x` dog; kidney `OAT3/OAT1` `628x` lower than dog | `Fca126`-aligned primary feline liver RNA-seq (for `DPYD`) + `CYP2E1` NAPQI kinetics |
| **FC-14** | P1b v1 (HCM Omics) | `TESTABLE_CONJECTURE` | Clinical 4-cohort feline HCM RNA-seq (`GSE275971`) uncovers shared `IL11`/`PPARA` cardiorenal axis + 4/4-cohort `PDE3A`/`CACNA1C`/`NR3C2` erosion vs preserved `MTOR` (`Felycin-CA1`) + `aficamten` contrast | `IL11` `3.55x–13.14x` (4/4 HCM + `6.16x` CKD); `PDE3A`/`CACNA1C`/`NR3C2` down `52%–87%`; `MTOR` `0.88x–1.26x`; `aficamten` `C18H19N5O2` clean | Staged feline HCM proteomics/IHC (`IL11`, `PDE3A`, `CACNA1C`) + `aficamten` vs `mavacamten` hepatocyte `CLint` |
| **FC-15** | P1 `v3b`/`v3d` (Pro-Metab + Onc) | `TESTABLE_CONJECTURE` | Systematic SMILES-graph Phase I audit (`158` unique drugs) flags `17` hidden Tier 1 `UGT1A6`/`UGT2B31` pro-metabolite blindspots + `capecitabine` lethal `CES1->5-FU->DPYD` contraindication | `13/134` core + `4/24` oncology/clinical Tier 1 blindspots (`dapagliflozin` vs `velagliflozin`, `bosentan`, `sildenafil`, `prazosin`); `6` phenolic alerts (`buprenorphine`, `etoposide`) | Feline microsome LC-MS/MS metabolite-ID (`UDPGA`+`PAPS`) measuring *in vivo* $f_m$ |
| **FC-16** | P1 `v3c` (Liver `v3c` Self-Audit) | `TESTABLE_CONJECTURE` | `Fca126` `CYP2C21` is a genomic pseudogene (`CYP2C21P`, `4->1` `CYP2C` collapse) + real `CYP2C41` `+425 bp` intron-1 retention (`v2`/`X2–X11`) + Bgee `Felis_catus_9.0` confirms hepatic `DPYD` (`94.56` gold) | Bgee liver `DPYD` `94.56` ($p=7.55\times10^{-7}$, `AOX2` absent); `CYP2C21P` codon-237 stop (`LC184274.1` `TAG`); `CYP2C41` `v1` `489/490` intact vs `v2` `+425 bp` `420 aa` | Long-read feline liver Iso-Seq + targeted `CYP2C41v1` proteomics |
| **FC-17** | P1b `v2a` (HCM snRNA-seq) | `TESTABLE_CONJECTURE` | Ambient-corrected `GSE255296` snRNA-seq (`77,274` nuclei, `7 HOM` vs `3 WT` cats): fibroblast `THBS4` surge (`3.74x`), early pan-lineage `PPARA`/`CPT1B` decline, EC `AGTR1` loss, peak MP `NR3C2`/EC `FKBP1A`, absent cardiac `SLC5A2`, and genetic-vs-clinical stage contrast on `PDE3A`/`CACNA1C` | FB `THBS4` `3.74x` ($p_U=0.033$); EC `AGTR1` `-0.96` ($p_t=0.0053$); MP `NR3C2` `375 CPM`; EC `FKBP1A` `102 CPM`; cardiac `SLC5A2` `0.91 CPM` | Staged feline HCM spatial transcriptomics / multiplex IHC (`B1` vs `C/D`) |
| **FC-18** | P1b `v2b` (Cardiorenal PBPK) | `TESTABLE_CONJECTURE` | Coupled CHF + IRIS Stage 2–4 CKD PBPK (`9.14e-14` mass balance): `mavacamten` vs `aficamten`, loop-diuretic peak luminal rate collapse, `apixaban` vs `rivaroxaban`, `atenolol` `OCT2×MATE2`, GFR-independent `Felycin-CA1` | `Mava` $t_{1/2}$ `617.5 h` (`Rac 37.6x`) vs `Afi` `146.4 h` (`9.3x`); `Furo` peak luminal `54.6%`/`34.4%`; `Apix` `2.96x` vs `Riva` `4.11x`; `Siro` `0.4%` renal | Prospective feline cardiorenal PK/PD + urinary loop-diuretic excretion-rate sampling |
| **FC-19** | P2 `v3a`/`v3b` (6-Pathogen + Top-3 FLA) | `TESTABLE_CONJECTURE` | 6-pathogen empirical atlas (`689` field seqs -> `451` 100%-conserved `FHV-1`/`FPV` 9-mers) + natural 3-allele factorial `FLA` design (`K*00302`/`K*00501`/`H*00601`) & 48-peptide wet-lab scan kit (`91.7%` diploid cat coverage; zero extrapolation) | `322` `FHV-1`/`FPV` seqs (`451` 100%-conserved 9-mers); `K*00302`/`K*00501` `32/34` `E62R`/`Q63N` switch; `H*00601` `9/9` shared B-pocket + `D77N`/`M81A`/`T97R` + `W167S` | 16-peptide/allele nanoDSF & refolding screen on `K*00302`, `K*00501`, `H*00601` |
| **FC-20** | P1c (Feline Diabetes) | `TESTABLE_CONJECTURE` | Feline `GLP1R` carries `W33S` (predicting potency loss of oral non-peptide GLP-1R agonists like `orforglipron`/`danuglipron` while peptide incretins remain compatible), cat/dog share `SNNLGAILSP` `IAPP` core, and `linagliptin` outperforms `sitagliptin`/`glipizide` in diabetic CKD | `GLP1R` pos33: human `W33` vs cat/dog/mouse `S33`; `IAPP` core `SNNLGAILSP` vs mouse `SNNLGPVLPP` (`3` P); `SLC5A2`/`DPP4`/`GIPR`/`INSR` `100%` conserved | Cloned feline `GLP1R` (`S33` vs `S33W` mutant) cAMP $\text{EC}_{50}$ comparing `semaglutide` vs `orforglipron`/`danuglipron` |

---

## Archived Negative Result (Prior Thread)

- **AIM (`CD5L`)–IgM glycan-wedge MD campaign (`GATE FAIL`, Oct 2026):** Pre-registered 5-system `6×150 ns` MD campaign failed to reduce `CD5L C191`–`IgM C291` encounter frequency by the required $\ge 50\%$ vs. WT; earlier literature claims of a ~1,000x feline-vs.-mouse affinity gap and cat-unique `SRCR3` cluster also failed verification. Full record in [`Context.md`](../Context.md) and [`docs/md-glycan-wedge-plan.md`](md-glycan-wedge-plan.md).

---

## Reproducing All 20 Entries Locally

```bash
python scripts/feline_ckd_omics_integration.py --selftest
python scripts/feline_adme_genomic_scan.py --selftest
python scripts/feline_liver_adme_audit.py --selftest
python scripts/feline_prometabolite_scanner.py --selftest
python scripts/feline_oncology_clinical_expansion.py --selftest
python scripts/feline_ckd_pbpk.py --selftest
python scripts/feline_pharmacology_cli.py --selftest
python scripts/feline_hcm_cardiorenal_triage.py --selftest
python scripts/feline_hcm_snrna_audit.py --selftest
python scripts/feline_cardiorenal_pbpk.py --selftest
python scripts/feline_diabetes_iapp_incretin.py --selftest
python scripts/fla_transfer_gate.py --selftest
python scripts/fla_class2_pseudoseq_and_gate.py --selftest
python scripts/feline_multipathogen_epitope_atlas.py --selftest
python scripts/feline_v2_fcov23_and_fla_pop.py --selftest
python scripts/feline_fhv_fpv_atlas.py --selftest
python scripts/fla_top3_pocket_panel.py --selftest
python scripts/feline_vaccine_cli.py --selftest
```
