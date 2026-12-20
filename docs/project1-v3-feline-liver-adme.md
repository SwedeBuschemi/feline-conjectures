# Project 1 v3 / v3c — Primary Feline Liver & Multi-Organ ADME Transcriptomics Audit (2026-12-17; v3c update 2026-12-19)

**Status: v3 + v3c COMPLETE (`scripts/feline_liver_adme_audit.py`, `--selftest` 13/13 standalone / 14/14 with local GenBank cache; `data/feline-liver-adme-expression.json`).** Integrates two independent primary *Felis catus* liver and kidney RNA-seq cohorts — **`GSE162142`** (Jin et al., *Nat Commun* 2021: 3 healthy cats × 7 organs vs. 3 matched healthy dogs × 7 organs) and **`GSE43013`** (Fushan et al., *Aging Cell* 2015: 3 healthy cats × primary liver and kidney replication) — plus **`v3c`** modern-assembly verification from **Bgee (`Felis_catus_9.0` RNA-Seq re-quantification)**, **`Fca126` RefSeq isoform auditing**, and **primary cloned feline liver `CYP2C` cDNAs (`LC184273.1`–`LC184276.1`)** to resolve both open `v3`/`FC-12` caveats (`DPYD` hepatic expression and `CYP2C41` exon-1 / `CYP2C21P` status).

> **v3c Resolution & Honest GEO Data-Gap Verdict (`2026-12-19`):** Across 15 *Felis catus* liver-matching NCBI GEO Series and NCBI BioProjects (`PRJNA184055`, `PRJNA144085`), **0 public `Fca126`-quantified primary feline liver RNA-seq count matrices** currently exist in GEO. However, **Bgee (`Felis_catus_9.0` RNA-Seq re-quantification, taxon `9685`)** properly annotates `DPYD` (`ENSFCAG00000039421`) and directly proves **gold-quality hepatic expression (`score 94.56 / 100`, `p = 7.55e-7`, liver = #1 tissue)** — closing the *Felis_catus_6.2* annotation gap. Simultaneously, direct nucleotide auditing of `Fca126` RefSeq models and cloned primary feline liver cDNAs (`LC184273.1`–`LC184276.1`) **self-corrects** our earlier `CYP2C41` exon-1 note while revealing that **`CYP2C21` is a genomic pseudogene (`CYP2C21P`)**, reducing functional feline `CYP2C` loci from `2` to **`1` (`CYP2C41`)**.

---

## Five Major Empirical Findings (`GSE162142` Cat vs. Dog + `GSE43013` Replication)

1. **Closes the hepatic caveat on the feline glycine-conjugation paradox (`FC-04`):**
   - Primary feline liver expresses **`GLYAT`** (`ENSFCAG00000027660`) at **`49.52`** vs. canine liver **`42.57`** (**`1.16×` higher in cat!**), and feline kidney at **`233.92`** vs. canine kidney **`248.71`** (`0.94×`).
   - Meanwhile, dogs massively express **`ACSM2A`** (`508.38` in kidney; replicates `554.6`, `472.1`, `498.5`), whereas *Felis catus* genomically deleted `ACSM1`, `ACSM2A`, and `ACSM2B` (retaining only `ACSM3` `2.02` liver / `68.98` kidney and `ACSM5` `33.88` liver / `28.08` kidney).
   - Obligate feline taurine conjugation is consistent with robust feline hepatic **`BAAT`** expression (**`101.20`** across 3 cats vs. `0.10` mapped at canine `ENSCAFG00000023863` in `GSE162142`; *ortholog-mapping caveat:* dogs also predominantly tauro-conjugate bile acids in vivo, so near-zero `CanFam3.1` `ENSCAFG00000023863` counts partly reflect incomplete `CanFam3.1` gene-model capture rather than absent canine bile acid amidation).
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

---

## Project 1 `v3c` Audit (2026-12-19): `DPYD` Hepatic Expression, `CYP2C21P` Pseudogenization & `CYP2C41` Exon-1 Splicing

### 1. Exhaustive GEO / BioProject Search & Bgee `Felis_catus_9.0` Resolution of Hepatic `DPYD`
- **GEO / BioProject audit (`data-gap` transparency):** Systematic querying of NCBI GEO (`15` *Felis catus* liver-related series: `GSE282965`, `GSE223748`, `GSE195869`, `GSE167581`, `GSE167580`, `GSE167579`, `GSE183300`, `GSE182952`, `GSE162148`, `GSE162142`, `GSE152676`, `GSE109806`, `GSE94773`, `GSE43013`, `GSE30040`) and NCBI BioProject (`PRJNA184055`, `PRJNA144085`) confirms **`0` public `Fca126`-quantified primary feline liver RNA-seq count matrices** currently exist in GEO.
- **Direct modern-assembly resolution via Bgee (`taxon 9685`, `Felis_catus_9.0` RNA-Seq re-quantification):** Unlike *Felis_catus_6.2*, `Felis_catus_9.0` annotates `DPYD` (`ENSFCAG00000039421`; `Fca126` `GeneID:101084380`, `NC_058375.1:82574454-83443628`, `XM_011284844.4` -> `XP_011283146.1`, `1,026 aa`). In Bgee's re-quantified primary *Felis catus* RNA-Seq atlas:

| Gene | Ensembl ID (`Felis_catus_9.0`) | Bgee Liver (`UBERON:0002107`) | Expression Score (0–100) | $p$-value | Quality | Top Organ = Liver? |
| :--- | :--- | :--- | ---: | ---: | :--- | :--- |
| **`DPYD`** | `ENSFCAG00000039421` | **Expressed** | **94.56** | `7.55e-7` | **gold** | **Yes** (`#1` of 15 tissues) |
| **`DPYS`** | `ENSFCAG00000008985` | **Expressed** | **98.89** | `1.43e-10` | **gold** | **No** *(kidney `#1`, liver `#2` of 5)* |
| **`UPB1`** | `ENSFCAG00000001510` | **Expressed** | **91.58** | `1.43e-9` | **gold** | **No** *(kidney `#1`, liver `#2` of 2)* |
| **`CYP2E1`** | `ENSFCAG00000013762` | **Expressed** | **99.83** | `6.67e-15` | **gold** | **Yes** (`#1` of 4 tissues) |
| **`CYP2C41`** | `ENSFCAG00000028217` | Expressed *(bulk incl. v2/v3)* | 96.96 | `8.18e-8` | gold | Yes |
| **`CYP2C21P`** | `ENSFCAG00000031987` | Expressed *(pseudogene RNA)* | 85.57 | `1.43e-5` | gold | Yes |
| **`AOX2`** *(neg. ctrl)* | `ENSFCAG00000026524` | **Absent (`0` liver calls)** | — | — | — | No (uterus / cortex only) |

- **Clinical & biochemical nuance:** All three steps of the hepatic 5-FU catabolic pathway (`DPYD -> DPYS -> UPB1 -> FBAL -> neurotoxic fluoroacetate`, Okeda et al., *Acta Pathol Jpn* 1988, `PMID:3218507`) are confirmed gold-quality expressed in primary feline liver. This aligns with Saba et al. (*Vet Comp Oncol* 2013, `PMID:24007333`), who found intact systemic DPD activity (`plasma U:UH2 <= 2`) in **77% (56/73)** of healthy cats (mean `1.66 ± 0.11`, median `1.53`), while `23%` (`17/73`) showed `U:UH2 > 2` — demonstrating inter-individual DPD variability rather than species-wide feline `DPYD` silencing.

### 2. Major Discovery & Self-Correction: `CYP2C21P` Pseudogenization + `CYP2C41` Exon-1 Splicing
Direct inspection of `Fca126` RefSeq annotations (`XM_019813570.3`, `XM_019813568.3`–`XM_045040448.1`) and primary cloned feline liver cDNAs (`LC184273.1`–`LC184276.1`; Ono et al., *Xenobiotica* 2019, `PMID:29848168`) resolves two critical questions for `FC-12`:

1. **`Fca126` `CYP2C21` (`LOC101089804`) is a genomic pseudogene (`CYP2C21P`), NOT a second functional feline `CYP2C`:**
   - RefSeq `XM_019813570.3` (`XP_019669129.3`) carries explicit `/product="LOW QUALITY PROTEIN: cytochrome P450 2C21"` and `##RefSeq-Attributes##`: **`frameshifts :: corrected 1 indel`** and **`internal stop codons :: corrected 1 genomic stop codon`** (`/transl_except=(pos:2119..2121,aa:OTHER)` = **CDS codon 237**).
   - Cloned primary feline liver cDNA **`LC184274.1`** (`CYP2C21P`, `1,575 bp`) independently confirms transcribed pseudogenization with an in-frame premature **`TAG` stop codon at nt `741..743`**.
   - **Impact:** Domestic cats possess **`1` intact `CYP2C` gene (`CYP2C41`)** in the entire genome (a **`4 -> 1`** contraction vs. human `CYP2C8/9/18/19`, steeper than our initial `4 -> 2` count in Project 1b).
2. **Self-correction + splicing discovery on `CYP2C41` exon 1 (`aa 4–73`):**
   - In Project 1b (`FC-12`), our initial `Fca126` fetch retrieved transcript variant **`X11` (`XP_044896383.1`, `420 aa`, starting at `Met71`)** and flagged a 70-aa N-terminal gap (`aa 4–73`) for liver cDNA verification.
   - **Self-correction:** Canonical `Fca126` transcript variant **`X1` (`XM_019813568.3` -> `XP_019669127.3`, `490 aa`)** DOES retain a **100% intact N-terminal ER membrane anchor (`MDPLVILVLCLSCWLLLSLWKQNVG...`)** and matches cloned primary feline liver cDNA **`LC184273.1` (`CYP2C41v1`, `BBC69681.1`, `490 aa`)** at **`489/490 aa` (`99.80%`; single coding SNP `H466D`)**.
   - **Why the 70-aa truncation is still biologically real:** Cloned primary feline liver cDNA **`LC184275.1` (`CYP2C41v2`, `1,903 bp`)** retains an exact **`+425 bp` intron-1 insertion (`GTAAGTATGCTTTAT...`)** at `v1` nt `183`, disrupting exon 1 and forcing downstream re-initiation at **`Met71` (`420 aa`, `MKPAVVLHGYKAVKEALIDL...`, `419/420 aa` match to `Fca126` `X2`–`X11` / `XP_044896383.1`; single coding SNP `H161R` in `Met71`-initiated coordinates, distinct from `v1 vs X1` `H466D`)** lacking the entire ER transmembrane anchor. A third liver cDNA **`LC184276.1` (`CYP2C41v3`, `1,414 bp`)** inserts `+35 bp` at `v1` nt `183` and deletes `94 bp` (`v1` nt `655..749`).
   - **Functional consequence (why bulk RNA-seq overestimates feline CYP2C capacity):** Although bulk liver RNA-seq assigns gene-level reads to `CYP2C41` (`83.51` in `GSE162142`; `96.96` in Bgee) and `CYP2C21P` (`21.42`; `85.57`), Ono et al. (`PMID:29848168`) proved `CYP2C21P` is non-coding, hepatic `CYP2C41v1` transcript levels are minimal, and anti-human CYP2C immunoblot detects recombinant `CYP2C41v1` **but no CYP2C protein in feline liver** — while Lee, Faus & Court (*J Vet Pharmacol Ther* 2019, `PMID:30251376`) showed feline `CYP2C` polymorphism drives inter-individual variability in clopidogrel active metabolite generation. This substantially reinforces our `FC-12` metabolic caution against `CYP2C19`/`CYP2C9`-cleared drugs (`mavacamten`, `warfarin`, `celecoxib`) in cats.
