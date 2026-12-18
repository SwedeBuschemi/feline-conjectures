# Front 3 Scoping Brief: Next Feline Cross-Domain Synthesis Target

**Date:** 2026-12-17  
**Purpose:** Evaluate candidate neglected feline diseases for a future independent synthesis track (using our established *falsifiable conjecture + `--selftest` + honest negative result* workflow) **after** Front 1 (public release + Zenodo DOI) and Front 2 (human outreach on Projects 1 & 2) are live.

---

## Candidate Comparison Matrix

| Criterion | **1. Feline Hypertrophic Cardiomyopathy (HCM)** *(Recommended #1)* | **2. Feline Oral Squamous Cell Carcinoma (OSCC)** | **3. Feline Idiopathic Cystitis (FIC / FLUTD)** |
| --- | --- | --- | --- |
| **Clinical burden in domestic cats** | Leading feline cardiac disease (~15% prevalence in adult cats; sudden death, CHF, arterial thromboembolism). | Most common feline oral malignancy; ~10% 1-year survival; poor chemotherapy response. | Very high clinical morbidity & euthanasia risk in indoor male cats; chronic recurrent pain. |
| **Public multi-omics data readiness** | **HIGH:** Cross-species `MYBPC3` single-nuclei RNA-seq (feline vs. human vs. mouse), LV/LA chamber-specific bulk RNA-seq (`THBS4`, `KLHL33`, `FAM177B`), and feline HCM plasma SWATH-MS/DIA proteomics are published. | **MODERATE / SPARSE:** Whole-exome sequencing and small targeted/viral transcriptomic cohorts exist; fewer standardized GEO count matrices. | **LOW / SPARSE:** Dominated by clinical/neuroendocrine/microbiome and small miRNA studies; lacks deep public feline urothelial multi-omics matrices. |
| **Synergy with existing NioLiv assets** | **DIRECT:** Plugs straight into `scripts/feline_pharmacology_cli.py` (v2) to audit emerging cardiac/repurposing drugs (`mavacamten`, `aficamten`, delayed-release `rapamycin` [`Felycin-CA1`], `SGLT2i`, `clopidogrel`, `rivaroxaban`, `pimobendan`, `atenolol`) against feline cardiac/renal ADME liabilities and comorbid HCM+CKD PBPK! | **MODERATE:** Connects to Project 1 oncology tox (`5-FU`, `cisplatin`, `NSAIDs`, `toceranib`) and Project 2 `FLA` neoantigen/papillomavirus motifs, but lacks large somatic neoantigen cohorts. | **LOW:** Largely neuroendocrine/stress/glycosaminoglycan physiology rather than hepatic/renal ADME or viral MHC. |
| **Where structural tools (e.g., `VIA-align`) could actually help** | Comparing feline vs. human/mouse sarcomeric protein domains (`MYBPC3` A31P / R820W, `MYH7`, `TNNI3`, `ALMS1`) and drug-binding pocket divergence in `MYH7` (myosin inhibitors) or `FKBP12`/`mTOR`. | Comparing feline papillomavirus (`FcaPV-2` E6/E7) or `TP53`/`EGFR` structural interfaces vs. human HPV+ HNSCC. | Limited structural-alignment leverage. |
| **Natural academic partners** | **UC Davis Feline Cardiology (Joshua Stern — moved to NC State)**, **Royal Veterinary College (Virginia Luis Fuentes)**, **Cornell / OSU Cardiology**. | **Ohio State / Colorado State / UC Davis Veterinary Oncology**. | **Ohio State (Tony Buffington — emeritus/UC Davis)**, **Cornell Feline Health Center**. |

---

## Recommended Scoping Rule (Do Not Slip Back Into Private Compute Too Early)

1. **Wait until Front 1 (public GitHub + Zenodo DOI) and Front 2 (first outreach wave to Summers, Court, Tait-Burkard) are actually out the door.** If a partner replies with clinical data or a concrete benchmark question, prioritize that live collaboration (Project 3) over starting an unprompted new disease track.
2. **If starting Front 3 independently, pick Feline HCM (`Project 1b / HCM–CKD Comorbidity & Cardiac Drug Repurposing`):**
   - **Pre-registered first deliverable:** Re-analyze public feline vs. human/mouse HCM transcriptomics & plasma proteomics alongside `Fca126` ortholog alignments of key cardiac drug targets (`MYH7`, `MYBPC3`, `MTOR`, `P2RY12`, `F10`, `ADRB1`) and run a formula-verified feline HCM + comorbid-CKD pharmacology/PBPK triage across standard and emerging HCM agents (`mavacamten`, `aficamten`, `sirolimus`, `clopidogrel`, `rivaroxaban`, `apixaban`, `atenolol`, `diltiazem`, `pimobendan`, `furosemide`, `torsemide`, `spironolactone`).
   - **Built-in falsification check:** Explicitly test whether human-to-cat target binding-site identity or feline ADME defects (e.g., `CYP2C`/`CES1` clopidogrel activation, `UGT` liabilities, `OAT1` furosemide vs. torsemide in cardiorenal syndrome) separate safe vs. hazardous human HCM drugs in cats.
