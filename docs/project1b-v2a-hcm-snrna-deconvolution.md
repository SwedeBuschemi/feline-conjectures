# Project 1b v2a — Single-Nuclei `MYBPC3`-HCM Cell-Type Deconvolution (`GSE255296`)

**Date:** 2026-12-19  
**Project:** Feline Conjectures (a creation of the NioLiv project)  
**Reproducible Script:** [`scripts/feline_hcm_snrna_audit.py`](../scripts/feline_hcm_snrna_audit.py) (`--selftest` `8/8` passing)  
**Machine-Readable Output:** [`data/feline-hcm-celltype-drivers.json`](../data/feline-hcm-celltype-drivers.json)  
**Primary Source Cohort:** **`GSE255296`** (Ali SA, Rivas VN, Stern JA, Chin MT et al., *J Am Heart Assoc* 2025; 14(1):e035780, `PMID:39719426`) — **10 primary *Felis catus* interventricular septal (IVS) single-nuclei RNA-seq hearts**: `7` homozygous `MYBPC3`-mutant HCM cats (`GSM8068513`–`GSM8068519`) vs. `3` wild-type control cats (`GSM8068520`–`GSM8068522`).

---

## 1. Key Methodological Catch: Ambient Cardiomyocyte Soup Requires `SoupX`-Style Correction

Inspection of the raw `CellRanger 6.0.1` feline 10x matrices (`263,310` total barcodes across 10 cats) revealed heavy ambient cardiomyocyte RNA contamination in low-UMI droplets (bottom-20% droplets carry `10,200–12,570 CPM` of `TTN` and `6,000–7,080 CPM` of `MYH7`). A naive log-normalized marker scorer misclassifies `>90%` of wild-type nuclei as cardiomyocytes due to ambient `TTN`/`MYH7` spillover.

By estimating each cat's sample-specific ambient soup vector from bottom-20% droplets, restricting to high-confidence nuclei (`1,500 <= UMIs <= 25,000`, `800 <= genes <= 6,000`), and scoring each nucleus by its mean positive $\log_2$ fold-enrichment **over ambient expectation** across 7 orthogonal canonical lineages (excluding ambiguity/doublet margins `< 0.30`), we recover **`77,274` high-confidence primary feline cardiac nuclei** (`178,128` QC-passed) with textbook mammalian heart composition and **7/7 orthogonal marker specificity** (`RYR2` `87.1%` CM, `PDGFRA` `65.3%` FB, `PECAM1` `73.7%` EC, `CD163` `87.4%` MP, `PDGFRB` `65.2%` PC/SMC).

All `HOM` vs. `WT` differential statistics below are computed strictly on **cat-level pseudobulk CPM (`n = 7 HOM` vs. `n = 3 WT` biological replicates)** using Welch's $t$-test on $\log_2(\text{CPM} + 1)$ and two-sided Mann-Whitney $U$ — completely eliminating single-cell pseudoreplication.

---

## 2. Cardiac Lineage Composition (`7 MYBPC3-HOM` vs. `3 WT` Cats)

| Cardiac Lineage | `MYBPC3-HOM` (`n=7`) Mean ± SD | `WT` (`n=3`) Mean ± SD | $\Delta$ (pp) | Fold Change | Welch $p$ | Mann-Whitney $p$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Cardiomyocyte (`CM`)** | 36.81% ± 10.64% | 38.26% ± 2.17% | -1.45 | 0.96× | 0.741 | 1.000 |
| **Endothelial (`EC`)** | 20.41% ± 7.46% | 22.06% ± 1.68% | -1.65 | 0.93× | 0.597 | 0.267 |
| **Fibroblast (`FB`)** | 16.36% ± 2.17% | 19.02% ± 3.00% | -2.66 | 0.86× | 0.260 | 0.183 |
| **Pericyte / Vascular SMC (`PC_SMC`)** | **13.80% ± 3.97%** | 10.86% ± 0.93% | **+2.94** | **1.27×** | 0.106 | 0.267 |
| **Macrophage / Myeloid (`MP`)** | **7.28% ± 1.97%** | 5.36% ± 1.10% | **+1.92** | **1.36×** | 0.091 | 0.183 |
| **Schwann / Neuronal (`NEU`)** | 4.92% ± 3.45% | 4.14% ± 2.11% | +0.79 | 1.19× | 0.674 | 1.000 |
| **Lymphoid (`LYM`)** | 0.43% ± 0.35% | 0.31% ± 0.04% | +0.11 | 1.36× | 0.433 | 0.909 |

---

## 3. Five Major Cell-Type Deconvolution Findings (Resolving `FC-14` Bulk Signals)

### 1. Fibroblast `THBS4` Induction (`3.7×`, $p_U = 0.033$) & Stromal/Myeloid `SERPINE1` (PAI-1) Surge
- **`THBS4`** (`56.3%` of whole-heart UMI in Fibroblasts): significantly induced **`3.74×` specifically in `MYBPC3`-HOM cardiac fibroblasts** (`16.20` vs. `4.33 CPM`, $\log_2\text{FC} = +1.79$, `2.9%` vs. `0.7%` of FB nuclei, Mann-Whitney $p = 0.0333$).
- **`POSTN`** (activated myofibroblasts): localizes jointly to **Pericyte/SMC (`32.9%`, `11.92` vs. `9.12 CPM`) and Fibroblasts (`30.8%`, `9.51` vs. `5.70 CPM`, $\log_2\text{FC} = +0.69$, Welch $p = 0.094$)**.
- **`SERPINE1` (`PAI-1`)**: elevated **`2.3×–3.1×`** across Fibroblasts (`62.8` vs. `20.6 CPM`, $\log_2\text{FC} = +1.59$), Macrophages (`26.6` vs. `8.8 CPM`, $+1.54$), Pericytes/SMC (`48.6` vs. `21.1 CPM`, $+1.18$), and Endothelial cells (`70.2` vs. `43.7 CPM`, $+0.68$) — connecting myofibroblast/vascular remodeling to feline prothrombotic (ATE) biology.
- **Honest nuance on `IL11`:** Unlike its dramatic 4/4-cohort bulk surge in end-stage/clinical `GSE275971`, **`IL11` is sparse in `GSE255296` single nuclei (`97` total UMIs across 7 HOM cats)**, localizing predominantly to stromal cells (**Pericyte/SMC `34.0%`, `1.55` vs. `1.36 CPM`; Fibroblasts `21.6%`, `0.79` vs. `0.44 CPM`, $1.80\times$, $p_U = 0.183$**). Meanwhile, its cognate receptor **`IL11RA` is abundantly and ubiquitously expressed across ALL 5 major lineages** (`CM` `37.8`, `FB` `33.3`, `PC/SMC` `32.5`, `EC` `29.7`, `MP` `29.1 CPM`). This suggests `IL11` cytokine transcription either suffers nuclear snRNA-seq dropout or accelerates predominantly during late clinical decompensation (`GSE275971`).

### 2. Early Pan-Lineage Fatty-Acid Metabolic Collapse (`PPARA`, `PPARGC1A`, `CPT1B`)
- **`PPARA`** (`75.1%` Cardiomyocyte) is downregulated across **all 5 major lineages** (`CM`: `113.1` vs. `154.1 CPM`, $\log_2\text{FC} = -0.44$; `PC/SMC`: `37.3` vs. `65.5 CPM`, $-0.81$, Welch $p = 0.0413$; `EC`: $-0.61$; `MP`: $-0.48$; `FB`: $-0.34$).
- **`PPARGC1A` (`PGC-1α`, `78.6%` Cardiomyocyte)** declines **`1.6×–2.5×` across all 5 lineages** (`CM`: `712.2` vs. `1,153.4 CPM`, $-0.69$; `EC`: $-1.30$; `FB`: $-1.07$; `MP`: $-1.05$; `PC/SMC`: $-1.04$).
- **`CPT1B`** (`57.4%` Cardiomyocyte) declines **`1.4×–1.7×` across all 5 lineages** (`CM`: `61.9` vs. `92.0 CPM`, $-0.57$, $p_t = 0.066$; `PC/SMC`: $-0.78$, $p_t = 0.0263$; `EC`: $-0.69$, $p_t = 0.0440$).
- **Takeaway:** Bioenergetic fatty-acid oxidation decline is an **early, intrinsic cardiomyocyte + microvascular feature of `MYBPC3`-HCM**, independent of cardiomyocyte loss or end-stage heart failure.

### 3. Druggable Feline HCM Target Atlas & Stage-Dependent Contrast (`GSE255296` vs. `GSE275971`)

| Drug Target | Feline Clinical Drug(s) | Dominant Lineage (`% HOM UMI`) | Peak CPM Lineage (`HOM` vs. `WT`) | CM `HOM` vs. `WT` (`log2FC`) | Key Non-Myocyte Insight |
| :--- | :--- | :--- | :--- | ---: | :--- |
| **`MYH7`** | Mavacamten / Aficamten | Cardiomyocyte (`41.2%`*) | CM (`2,541` vs. `4,301`) | `-0.76` ($p_t = 0.012$) | *Heavy cytoplasmic `MYH7` ambient soup raises non-CM baseline; nuclear `RYR2` (`87.1%`) & `TTN` (`74.2%`) confirm CM localization |
| **`MYBPC3`** | Causal HCM locus | Cardiomyocyte (`66.3%`) | CM (`925` vs. `917`) | `+0.01` | Preserved CM nuclear transcript (`96.8%` of CM nuclei) |
| **`PDE3A`** | Pimobendan | **Cardiomyocyte (`81.4%`)** | CM (`4,146` vs. `3,597`) | **`+0.20`** *(preserved!)* | Also high in `PC/SMC` (`1,727 CPM`, `89.3%` nuclei — vasodilator axis); trends down in `EC` (`-0.67`) |
| **`CACNA1C`** | Diltiazem | **Cardiomyocyte (`82.4%`)** | CM (`4,267` vs. `3,581`) | **`+0.25`** *(preserved!)* | Also high in `PC/SMC` (`2,024 CPM`, `89.3%` nuclei); trends down in `EC`/`FB` (`-0.65`/`-0.63`) |
| **`ADRB1`** | Atenolol | **Cardiomyocyte (`74.7%`)** | CM (low-copy GPCR) | sparse nuclear | Predominantly CM-restricted |
| **`NR3C2`** | Spironolactone | **Cardiomyocyte (`58.5%`)** | **Macrophage (`374.9` vs. `410.7`)** | **`+0.32`** *(preserved!)* | **Highest CPM in cardiac Macrophages (`375 CPM`, `57.9%` nuclei)** + `CM` (`301`), `EC` (`245`), `PC/SMC` (`245`), `FB` (`206`) |
| **`MTOR`** | **Felycin-CA1** (rapamycin) | Cardiomyocyte (`47.9%`) | Macrophage (`57.1` vs. `59.9`) | **`-0.14`** *(preserved!)* | Uniformly preserved across ALL 5 lineages (`log2FC` `-0.14` to `+0.14`) |
| **`FKBP1A`** | **Felycin-CA1** presenter | **Endothelial (`37.6%`)** | **Endothelial (`101.7` vs. `109.4`)** | **`-0.21`** *(preserved!)* | **Peaks in Endothelial (`101.7 CPM`) & Macrophages (`61.7 CPM`)** — microvascular + immune target axis in addition to CM |
| **`EDNRA`** | Atrasentan / Bosentan | **Cardiomyocyte (`79.6%`)** | CM (`403.5` vs. `352.8`) | `+0.19` | High in CM (`74.0%` nuclei) & `PC/SMC` (`156.2 CPM`) |
| **`AGTR1`** | Telmisartan | **Cardiomyocyte (`81.9%`)** | CM (`88.2` vs. `90.9`) | `-0.04` | **Significantly downregulated in `EC` (`13.4` vs. `26.5 CPM`, $-0.96$, $p_t = 0.0053$, $p_U = 0.0167$) and `FB` ($-0.80$, $p_t = 0.0338$)** |
| **`SLC5A2`** | Velagliflozin / Bexagliflozin | Effectively absent (`260` UMIs) | All `< 2.0 CPM` | `0.91` vs. `0.63 CPM` | **Directly confirms feline cardiac `SLC5A2` absence (`<0.7%` CM nuclei)** — any cardioprotection is systemic/renal, not direct cardiac SGLT2 blockade |

### 4. Critical Stage-Dependent Refinement of `FC-14` (`PDE3A` / `CACNA1C` / `NR3C2`)
- In bulk clinical/client-owned feline HCM (`GSE275971`), `PDE3A`, `CACNA1C`, and `NR3C2` dropped `52%–87%`.
- In `GSE255296` genetic `MYBPC3`-HOM septal cardiomyocytes, **cardiomyocyte `PDE3A` (`+0.20`), `CACNA1C` (`+0.25`), and `NR3C2` (`+0.32`) are NOT yet eroded** — whereas microvascular/stromal downregulation (`EC`/`FB` `AGTR1` $p = 0.0053$, `PDE3A`, `CACNA1C`) and pan-lineage `PPARA`/`PPARGC1A`/`CPT1B` metabolic decline already appear.
- **Refined clinical hypothesis:** Cardiomyocyte `PDE3A`/`CACNA1C`/`NR3C2` collapse is a **late-stage/decompensated clinical HCM feature** rather than an immediate genetic `MYBPC3` effect, whereas `MTOR`/`FKBP1A` (`Felycin-CA1`) remain preserved across **both** early genetic (`GSE255296`) and late clinical (`GSE275971`) feline HCM cohorts.

---

## 4. Verification & Reproducibility

```bash
python scripts/feline_hcm_snrna_audit.py --selftest
```
- **`8/8` offline checks passing:** verifies all 10 cats (`7 HOM` vs. `3 WT`), `77,274` ambient-corrected nuclei, `7/7` orthogonal marker specificity, physiological WT composition (`CM 38.3%`, `FB 19.0%`, `EC 22.1%`), clean `>5×–20×` lineage separation, and cardiac `SLC5A2` absence.
