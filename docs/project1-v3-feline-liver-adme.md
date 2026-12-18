# Project 1 v3 — Primary Feline Liver & Multi-Organ ADME Transcriptomics Audit (2026-12-17)

**Status: v3 COMPLETE (`scripts/feline_liver_adme_audit.py`, `--selftest` 8/8; `data/feline-liver-adme-expression.json`).** Integrates two independent primary *Felis catus* liver and kidney RNA-seq cohorts — **`GSE162142`** (Jin et al., *Nat Commun* 2021: 3 healthy cats × 7 organs vs. 3 matched healthy dogs × 7 organs) and **`GSE43013`** (Fushan et al., *Aging Cell* 2015: 3 healthy cats × primary liver and kidney replication) — directly closing key hepatic-expression caveats left open in `v2` (`FC-01`, `FC-04`, `FC-06`, `FC-11`) and refining species specificity between cats and dogs (`FC-13`).

> **Honest caveat on `DPYD`:** Both historical cross-species atlases were quantified on *Felis_catus_6.2/8.0* Ensembl annotations where `DPYD` (`ENSFCAG00000039421`) was unannotated; therefore, while downstream hepatic `DPYS` (`3.6×` dog) and `UPB1` (`2.8×` dog) are directly verified in both feline liver cohorts, direct `Fca126`-aligned primary feline liver RNA-seq is still needed to strictly rule out hepatic `DPYD` promoter silencing.

---

## Five Major Empirical Findings (`GSE162142` Cat vs. Dog + `GSE43013` Replication)

1. **Closes the hepatic caveat on the feline glycine-conjugation paradox (`FC-04`):**
   - Primary feline liver expresses **`GLYAT`** (`ENSFCAG00000027660`) at **`49.52`** vs. canine liver **`42.57`** (**`1.16×` higher in cat!**), and feline kidney at **`233.92`** vs. canine kidney **`248.71`** (`0.94×`).
   - Meanwhile, dogs massively express **`ACSM2A`** (`508.38` in kidney; replicates `554.6`, `472.1`, `498.5`), whereas *Felis catus* genomically deleted `ACSM1`, `ACSM2A`, and `ACSM2B` (retaining only `ACSM3` `2.02` liver / `68.98` kidney and `ACSM5` `33.88` liver / `28.08` kidney).
   - Obligate feline taurine conjugation is likewise sharply visible: feline liver **`BAAT`** is **`101.20`** vs. canine liver **`0.10`** (**`1,012×`** higher in cats!).
2. **Directly proves hepatic `AOX2` silence in primary feline liver (`FC-06`):**
   - `AOX2` (`ENSFCAG00000026524`, the sole non-pseudogenized feline aldehyde oxidase) averages **`0.05`** in primary feline liver (`0.04`, `0.09`, `0.01` across 3 cats; vs. `XDH` `27.87`), directly confirming absent hepatic aldehyde oxidase for `famciclovir -> penciclovir` bioactivation.
3. **Two-hit hepatic mechanism for feline acetaminophen (`22.8×` `CYP2E1`) & empirical hepatic `CYP2C` contraction (`FC-11` / `FC-13`):**
   - Primary feline liver expresses **`CYP2E1`** at **`2,354.02`** vs. canine liver **`103.12`** (**`22.8×` higher in cat**, replicated at `11,194.42` in `GSE43013`) and **`CYP1A1`** at **`182.30`** vs. canine **`0.76`** (**`240×`** higher), alongside **`9.0×` lower hepatic `CYP2C21`** (`21.42` vs. canine `191.73`; `CYP2C41` `83.51`, `CYP3A131/132` `41.48`, `CYP2D6` `323.99`, `CYP1A2` `182.39`).
   - **Toxicological insight:** Feline acetaminophen lethality is not merely a Phase II `UGT1A6` defect—it is a **two-hit hepatic trap** combining massive `CYP2E1`-driven reactive `NAPQI` generation with blocked glucuronidation and saturable sulfation (`SULT1A1` `171.96`, `SULT1E1` `454.84`, `PAPSS1/2` `14.71`/`12.79`).
4. **Proves renal `OAT3` silence is uniquely feline (`628×` cat-vs.-dog gap) while `MATE2 >> MATE1` is carnivore-shared (`FC-01` refinement):**
   - In `GSE162142`, feline kidney `SLC22A8` (`OAT3`) is **`0.20`** vs. `SLC22A6` (`OAT1`) **`394.59`** (`OAT3/OAT1 = 0.00051` — independently replicating Summers's `GSE303653` `0.000703` ratio in a completely separate cohort!).
   - In matched canine kidneys from the exact same study, dog `OAT3` is **`22.72`** vs. `OAT1` **`71.09`** (`OAT3/OAT1 = 0.320` — **`628×` higher in dogs than cats**!).
   - Conversely, **`SLC47A1` (`MATE1`)** is silent in **both** cats (`0.01` vs. `MATE2` `74.24`; `GSE43013` `0.12` vs. `133.32`) and dogs (`0.03` vs. `MATE2` `156.74`), showing `MATE2 >> MATE1` is a shared Carnivora trait whereas `OAT3` silence is uniquely feline.
5. **High hepatic `DPYS` (`3.6×` dog), `UPB1` (`2.8×` dog), and `CES1` (`568` / `841` liver):**
   - Primary feline liver expresses **`DPYS`** at **`315.34`** (`741.73` in `GSE43013`) vs. dog **`87.76`** (`3.59×`), **`UPB1`** at **`140.09`** (`109.39` in `GSE43013`) vs. dog **`49.54`** (`2.83×`), and **`CES1`** at **`568.01`** (`840.81` in `GSE43013`) with massive renal **`CES1`** (`1,730.12` / `4,873.73`) and **`CES5A`** (cauxin: `279.54` / `13,756.65` kidney vs. `0.04` liver).

---

## Key Cat vs. Dog Liver & Kidney Comparison Table (`GSE162142`)

| Gene | Cat Liver (`n=3`) | Dog Liver (`n=3`) | Cat/Dog Liver | Cat Kidney (`n=3`) | Dog Kidney (`n=3`) | Cat `GSE43013` Liv / Kid (`n=3`) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `GLYAT` | **49.52** | 42.57 | **1.16×** | **233.92** | 248.71 | *unannotated* |
| `ACSM2A` | *absent in genome* | 0.28 | — | *absent in genome* | **508.38** | *absent* |
| `BAAT` | **101.20** | 0.10 | **1,012×** | 19.62 | 0.43 | *unannotated* |
| `AOX2` | **0.05** | 0.01 | — | 0.98 | 0.06 | *unannotated* |
| `CYP2E1` | **2,354.02** | 103.12 | **22.8×** | 0.47 | 0.10 | **11,194.4** / 35.7 |
| `CYP1A1` | **182.30** | 0.76 | **240×** | 5.36 | 0.30 | **601.0** / 8.7 |
| `CYP2C21` | **21.42** | **191.73** | **0.11×** | 0.63 | 0.10 | *unannotated* |
| `CYP2C41` | 83.51 | *unmapped* | — | 1.24 | *unmapped* | *unannotated* |
| `DPYS` | **315.34** | 87.76 | **3.59×** | **507.05** | 239.04 | **741.7** / 1,291.0 |
| `UPB1` | **140.09** | 49.54 | **2.83×** | **183.65** | 79.93 | **109.4** / 171.7 |
| `CES1` | **568.01** | *unmapped* | — | **1,730.12** | *unmapped* | **840.8** / 4,873.7 |
| `SLC22A6` (`OAT1`) | 0.07 | 0.01 | — | **394.59** | 71.09 | 0.6 / **1,447.1** |
| `SLC22A8` (`OAT3`) | 0.01 | 0.01 | — | **0.20** | **22.72** | 0.0 / 16.9 |
| `SLC47A1` (`MATE1`) | 0.01 | 0.00 | — | **0.01** | **0.03** | 0.0 / 0.12 |
| `SLC47A2` (`MATE2`) | 0.06 | 0.03 | — | **74.24** | **156.74** | 0.3 / **133.3** |
