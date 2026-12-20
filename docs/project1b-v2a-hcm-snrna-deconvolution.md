# Project 1b v2a — Single-Nuclei `MYBPC3`-HCM Cell-Type Deconvolution (`GSE255296`) with SoupX-Inspired Count Subtraction & BH-FDR Control

**Date:** 2026-12-19 (`v1.2.1` SoupX-inspired count decontamination, zero-overlap marker/probe panels & BH-FDR edition: `2026-12-20`)  
**Project:** Feline Conjectures (a creation of the NioLiv project)  
**Reproducible Script:** [`scripts/feline_hcm_snrna_audit.py`](../scripts/feline_hcm_snrna_audit.py) (`--selftest` `8/8` passing, live synthetic `.mtx.gz` count-subtraction & BH-FDR verification)  
**Machine-Readable Output:** [`data/feline-hcm-celltype-drivers.json`](../data/feline-hcm-celltype-drivers.json)  
**Primary Source Cohort:** **`GSE255296`** (Ali SA, Rivas VN, Stern JA, Chin MT et al., *J Am Heart Assoc* 2025; 14(1):e035780, `PMID:39719426`) — **10 primary *Felis catus* interventricular septal (IVS) single-nuclei RNA-seq hearts**: `7` homozygous `MYBPC3`-mutant HCM cats (`GSM8068513`–`GSM8068519`) vs. `3` wild-type control cats (`GSM8068520`–`GSM8068522`).

---

## 1. Methodological Hardening & `v1.2.1` Self-Correction: SoupX-Inspired Count Subtraction

Inspection of the 10 deposited `CellRanger 6.0.1` feline 10x filtered matrices (`263,310` called barcodes across 10 cats; raw unfiltered empty-droplet matrices are not deposited in GEO) revealed two single-nuclei artifacts requiring count-level decontamination in `v1.2.1`:
1. **Heavy, genotype-asymmetric cardiomyocyte ambient RNA:** Low-UMI barcodes carry substantial sarcomeric cardiomyocyte transcripts (`TTN`, `RYR2`, `MYH7`), and raw unsubtracted pseudobulk in `v1.2.0` left `2,782.8 CPM` of `MYH7` and `5,270 CPM` of `TTN` inside Endothelial nuclei — with higher background sarcomeric counts in `WT` libraries than in `HOM` libraries.
2. **Two high-ambient libraries exceeding the `1,500`-UMI baseline (`GSM8068516` HOM & `GSM8068521` WT):** `GSM8068516` (`72,880` barcodes, `p20 = 2,511`, mean major non-myocyte $\hat{\rho} = 0.906$) and `GSM8068521` (`24,499` barcodes, `p20 = 1,674`, mean $\hat{\rho} = 0.654$) both exceed `p20 > 1,500`.

In `v1.2.1`, [`scripts/feline_hcm_snrna_audit.py`](../scripts/feline_hcm_snrna_audit.py) enforces four statistical and biophysical safeguards:
- **Disjoint low-UMI reference & adaptive UMI floor:** Because raw empty-droplet matrices are absent from `GSE255296`, each cat's background profile $s_{c,g}$ is estimated from bottom-quintile called barcodes (`umis <= p20`, a low-UMI called-barcode approximation rather than true empty droplets), while candidate nuclei require `umis >= max(1500, floor(p20) + 1)` (`<= 25,000` UMIs, `800 <= genes <= 6,000`), ensuring `0` barcode overlap (`164,395` QC nuclei -> **`84,352` high-confidence assigned nuclei**).
- **Zero circular marker or probe overlap:** Both `LINEAGE_IDENTITY_MARKERS` and the negative-marker contamination probes (`CM_EXCLUSIVE_SOUP_PROBES = ["TTN", "RYR2", "ACTN2", "TNNT2"]`, `NONCM_EXCLUSIVE_SOUP_PROBES`) have **`0` gene overlap** with all `32` disease, metabolic, and drug-target hypothesis genes (`HYPOTHESIS_GENES`, including `MYH7`).
- **SoupX-inspired negative-marker count subtraction (adapted from Young & Behjati 2020):** Per-cat, per-lineage contamination $\hat{\rho}_{c,\ell}$ is estimated from the 4 non-hypothesis sarcomeric probes (`TTN`, `RYR2`, `ACTN2`, `TNNT2`) in non-myocytes, and expected background counts $\tilde{O}_{c,\ell,g} = \max(0, O_{c,\ell,g} - \hat{\rho}_{c,\ell} U_{c,\ell} s_{c,g})$ are subtracted **before** computing pseudobulk CPM — collapsing Endothelial `MYH7` (held out from $\hat{\rho}$ estimation!) from `2,782.8 -> 81.5 CPM` (`>97%` removal; equal-weighted per-cat `TTN` **`99.7%` CM**, `MYH7` **`97.8%` CM**, `RYR2` **`98.6%` CM**).
- **Benjamini-Hochberg FDR & dual outlier sensitivity (`excl. GSM8068516` and `excl. both p20>1500 libraries`):** Across `n = 7 HOM` vs. `n = 3 WT` cats, the minimum exact two-sided Mann-Whitney $U$ $p$-value is $\frac{2}{\binom{10}{3}} = 0.01667$. Consequently, **`0 / 160` (`32` genes × `5` major lineages) tests pass BH-FDR `q < 0.10`** (`min Welch q = 0.705`, `min Mann-Whitney q = 0.970`). Every `p < 0.05` contrast is reported transparently as **nominal / exploratory** alongside both `6 HOM vs. 3 WT` (`excl. GSM8068516`) and `6 HOM vs. 2 WT` (`excl. GSM8068516 + GSM8068521`) Welch sensitivity $p$-values.

> **Transparent `v1.2.1` Self-Correction:** Count-level background subtraction eliminated `v1.2.0`'s apparent Endothelial `AGTR1` difference (`raw 11.8 vs 25.1 CPM, p = 0.0053` -> **`subtracted 2.5 vs 6.6 CPM, p = 0.874; excl. GSM8068516 p = 0.965; excl. both p = 0.777`**) and apparent non-myocyte `CPT1B`/`PDE3A`/`CACNA1C` differences (`CPT1B` is **`99.1%` Cardiomyocyte-restricted** after subtraction), indicating those `v1.2.0` signals were consistent with ambient cardiomyocyte carryover and retracting them here.

---

## 2. Cardiac Lineage Composition (`7 MYBPC3-HOM` vs. `3 WT` Cats)

| Cardiac Lineage | `MYBPC3-HOM` (`n=7`) Mean ± SD | `WT` (`n=3`) Mean ± SD | $\Delta$ (pp) | Fold Change | Welch $p$ (`BH q`) | Mann-Whitney $p$ (`BH q`) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Cardiomyocyte (`CM`)** | 42.18% ± 7.75% | 47.08% ± 5.84% | -4.91 | 0.90× | 0.320 (`0.654`) | 0.667 (`0.933`) |
| **Endothelial (`EC`)** | 17.96% ± 4.31% | 18.11% ± 2.73% | -0.15 | 0.99× | 0.948 (`0.948`) | 1.000 (`1.000`) |
| **Fibroblast (`FB`)** | 16.30% ± 2.66% | 17.60% ± 3.31% | -1.30 | 0.93× | 0.587 (`0.743`) | 0.517 (`0.933`) |
| **Pericyte / Vascular SMC (`PC_SMC`)** | **12.42% ± 3.67%** | 9.11% ± 1.44% | **+3.31** | **1.36×** | 0.075 (`0.262`) | 0.183 (`0.642`) |
| **Macrophage / Myeloid (`MP`)** | **6.62% ± 1.99%** | 4.42% ± 0.54% | **+2.21** | **1.50×** | *0.028* (`0.197`) | 0.117 (`0.642`) |
| **Schwann / Neuronal (`NEU`)** | 4.14% ± 2.38% | 3.41% ± 1.98% | +0.73 | 1.22× | 0.637 (`0.743`) | 0.667 (`0.933`) |
| **Lymphoid (`LYM`)** | 0.38% ± 0.33% | 0.26% ± 0.05% | +0.12 | 1.47× | 0.374 (`0.654`) | 1.000 (`1.000`) |

---

## 3. Core Decontaminated Findings (Pseudobulk, Equal-Weighted Per-Cat Attribution)

*(Note: $\log_2\text{FC}$ values use a `+0.5 CPM` pseudocount, $\log_2[(\overline{\text{HOM}} + 0.5)/(\overline{\text{WT}} + 0.5)]$, to stabilize near-zero non-myocyte denominators.)*

### 1. Druggable Feline HCM Target Architecture & Cross-Cohort Stage Hypothesis (`GSE255296` Colony vs. `GSE275971`)

| Drug Target | Feline Clinical Drug(s) | Equal-Cat Lineage Share (`HOM`) | Peak Decontaminated CPM (`HOM` vs. `WT`) | CM `HOM` vs. `WT` (`log2FC`, $p_t$) | Decontaminated Multi-Lineage Insight |
| :--- | :--- | :--- | :--- | ---: | :--- |
| **`MYH7`** | Mavacamten / Aficamten | **Cardiomyocyte (`97.8%`)** | CM (`1,831.7` vs. `3,050.3`) | `-0.74` (*p* = 0.017; `no-amb` *p* = 0.094; *q* = 0.71) | Held-out `MYH7` drops `>97%` in `EC` (`2,782.8 -> 81.5 CPM`, `MP` `0.0 CPM`); nominal lower CM `MYH7` attenuates to `p = 0.094` excluding both high-ambient libraries |
| **`MYBPC3`** | Causal HCM locus | **Cardiomyocyte (`99.3%`)** | CM (`912.0` vs. `815.1`) | `+0.16` (*p* = 0.557) | `99.3%` CM-restricted across the 5 major lineages (`< 12 CPM` in major non-myocytes `EC`, `FB`, `PC/SMC`, `MP`) |
| **`PDE3A`** | Pimobendan | **Cardiomyocyte (`90.3%`)** | CM (`4,766.7` vs. `4,149.3`) | **`+0.20`** (*p* = 0.593) | High baseline expression in CM + **`PC/SMC` (`2,355.6 CPM`)** & `FB` (`1,089.0 CPM`) without significant genotype loss |
| **`CACNA1C`** | Diltiazem | **Cardiomyocyte (`93.1%`)** | CM (`4,916.6` vs. `4,117.3`) | **`+0.26`** (*p* = 0.455) | High baseline expression in CM + **`PC/SMC` (`2,799.2 CPM`, vascular smooth-muscle L-type channel)** |
| **`ADRB1`** | Atenolol | **Cardiomyocyte (`90.7%`)** | CM (`0.98` vs. `1.01`) | `-0.03` (*p* = 0.856) | Low-copy nuclear GPCR transcript, `90.7%` CM-localized |
| **`NR3C2`** | Spironolactone | Cardiomyocyte (`69.1%`) | **Macrophage (`562.0` vs. `709.3`)** | **`+0.30`** (*p* = 0.499) | **Highest cellular density in cardiac Macrophages (`562.0 CPM`)** + `EC` (`361.5`), `CM` (`338.3`), `PC/SMC` (`334.5`), `FB` (`248.4`) |
| **`MTOR`** | **Felycin-CA1** (sirolimus) | Cardiomyocyte (`59.7%`) | Macrophage (`78.5` vs. `80.5`) | **`-0.11`** (*p* = 0.613) | Broadly expressed across all 5 major lineages (`37.2–78.5 CPM`, `log2FC` `-0.14` to `+0.22`) |
| **`FKBP1A`** | **Felycin-CA1** presenter | **Endothelial (`44.8%`)** | **Endothelial (`136.3` vs. `169.9`)** | **`-0.17`** (*p* = 0.644) | **Enriched `13.8×` in Endothelial (`136.3 CPM`) & `5.3×` in Macrophages (`52.2 CPM`) over CM (`9.9 CPM`)** |
| **`EDNRA`** | Atrasentan / Bosentan | **Cardiomyocyte (`95.9%`)** | CM (`456.0` vs. `391.9`) | `+0.22` (*p* = 0.491) | High in CM (`456.0 CPM`) and vascular `PC/SMC` (`141.0 CPM`) |
| **`AGTR1`** | Telmisartan | **Cardiomyocyte (`92.5%`)** | CM (`100.3` vs. `104.0`) | `-0.05` (*p* = 0.654) | Localized to CM (`100.3 CPM`) & `PC/SMC` (`67.9 CPM`); minimal in decontaminated `EC` (`2.5 CPM`, *p* = 0.874) |
| **`SLC5A2`** | Velagliflozin / Bexagliflozin | Very low nuclear counts (`402` UMIs / 10 cats) | All 5 major lineages `< 3.5 CPM` HOM (`< 4.5` WT) | `1.03` vs. `0.82 CPM` | Very low myocardial nuclear expression (`7.3 CPM` minor Lymphoid) — supports extra-cardiac/renal primary SGLT2i site of action (subject to snRNA-seq dropout limits) |

- **Cross-cohort stage hypothesis (`FC-14` vs. `FC-17`):** Whereas 4 bulk cohorts of client-owned clinical feline HCM (`GSE275971`) showed `52%–87%` lower `PDE3A`, `CACNA1C`, and `NR3C2` (`FDR <= 0.04`), `GSE255296` genetic colony `MYBPC3`-HOM cardiomyocytes show no significant reduction in `PDE3A` (`+0.20`), `CACNA1C` (`+0.26`), or `NR3C2` (`+0.30`). Because comparing two cross-sectional cohorts (septal nuclei from a research colony vs. LV/LA bulk tissue from client-owned cats) cannot by itself prove longitudinal causality, this motivates staged clinical myocardial proteomics (ACVIM Stage B1/B2 vs. C/D) to test whether target erosion emerges during late decompensated remodeling.

### 2. Exploratory Remodeling & Bioenergetic Trends (Strictly Nominal, `0/160` Passing `q < 0.10`)
- **Fibroblast & Perivascular `THBS4` Localization (`86.7%` Fibroblast UMI share):** Decontaminated `THBS4` localizes strongly to cardiac Fibroblasts (`21.38` vs. `6.07 CPM`, `3.52×` raw ratio, $\log_2\text{FC}_{(+0.5)} = +1.74$, nominal Mann-Whitney $p_U = 0.0333$, Mann-Whitney $q_U = 0.970$; Welch $p_t = 0.110$, `excl. GSM8068516` $p_t = 0.135$, `excl. both p20>1500` $p_t = 0.375$, Welch $q_t = 0.705$) alongside a nominal vascular trend in `Pericyte/SMC` (`1.96` vs. `0.13 CPM`, nominal Welch $p_t = 0.0234$, `excl. GSM8068516` $p_t = 0.0331$, `excl. both` $p_t = 0.1056$, Welch $q_t = 0.705$). While underpowered for standalone snRNA-seq discovery at `n = 7 vs 3`, `86.7%` fibroblast attribution identifies cardiac fibroblasts as the primary cellular source of the `32.8×–88.0×` bulk `THBS4` elevation (`FDR <= 0.007`) in `GSE275971`.
- **Sparse Nuclear `IL11` vs. Cardiomyocyte/Stromal `IL11RA`:** Across all 10 cats, `IL11` has only `134` total raw UMIs (`97` in `7 HOM`, `37` in `3 WT`; `< 3 CPM` in every lineage), whereas `IL11RA` (`16,759` raw UMIs) is expressed across all 5 major lineages (`HOM` `3.4–33.1 CPM`: `CM` `33.1`, `FB` `22.2`, `PC/SMC` `10.4`, `EC` `4.8`, `MP` `3.4 CPM`; `86.1%` Cardiomyocyte equal-cat UMI share).
- **Lineage-Resolved Fatty-Acid Oxidation (`CPT1B` `99.1%` CM; `PPARGC1A` `95.0%` CM; `PPARA` `91.9%` CM):** `CPT1B` is almost exclusively cardiomyocyte-expressed (`57.0` vs. `84.2 CPM`, $\log_2\text{FC} = -0.56$, non-significant $p_t = 0.192$), and cardiomyocyte `PPARA` (`127.8` vs. `173.8 CPM`, $-0.44$, $p_t = 0.235$) and `PPARGC1A` (`856.1` vs. `1,327.1 CPM`, $-0.63$, $p_t = 0.779$) are not significantly altered, whereas `Pericyte/SMC` `PPARA` shows a nominal lower mean across all sensitivity cuts (`32.0` vs. `66.5 CPM`, $-1.04$, nominal $p_t = 0.0209$, `excl. GSM8068516` $p_t = 0.0139$, `excl. both` $p_t = 0.0215$, Welch $q_t = 0.705$).

---

## 4. Verification & Reproducibility

```bash
python scripts/feline_hcm_snrna_audit.py --selftest
```
- **`8/8` live checks passing:** executes `_run_deconvolution` end-to-end on a synthetic sparse `.mtx.gz` fixture (`>90%` held-out `MYH7` soup removal), verifies `0` overlap between `32` `HYPOTHESIS_GENES` and both `LINEAGE_IDENTITY_MARKERS` and `SOUP_PROBES`, verifies `9/9` real `GSE255296` specificity & decontamination assertions, flags high-ambient libraries (`GSM8068516`, `GSM8068521`), and verifies exact 160-test BH-FDR reporting.
