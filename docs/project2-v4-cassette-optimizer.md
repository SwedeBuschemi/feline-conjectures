# Project 2 `v4` — Pan-Feline 6-Pathogen Retrospective Sequence-Conservation & Empirical Crystal-Groove Set-Cover Benchmark

> **Altruistic Feline Health Care & Animal Welfare Purpose Context:**  
> *Feline Conjectures* (a creation of the **NioLiv** project — Swedish *"nio liv"*, "nine lives") is an open, non-commercial veterinary health care and animal-welfare computational synthesis resource for domestic cats (*Felis catus*). This report documents a strictly retrospective public sequence-conservation and published X-ray crystal-anchor set-cover benchmark over public NCBI viral protein records across six standard preventive veterinary feline viral targets (`FCoV`/`FIPV`, `FeLV`, `FIV`, `FCV`, `FHV-1`, and `FPV`). All numbers in this report are programmatically generated from [`data/feline-empirical-cassette-designs.json`](../data/feline-empirical-cassette-designs.json) via [`scripts/feline_cassette_optimizer.py`](../scripts/feline_cassette_optimizer.py).

---

## 1. Executive Summary & Standing Methodological Guardrails

- **Strict Transfer-Gate Compliance (`0` Extrapolated Predictors):** Upholds both pre-registered pan-HLA Transfer Gate **`FAIL`** verdicts ([`docs/fla-transfer-gate.md`](fla-transfer-gate.md), median 34-position Class I identity `0.6618` vs. HLA P10 `0.9706`; and [`docs/fla-class2-transfer-gate.md`](fla-class2-transfer-gate.md), Class II `FLA-DRB` verdict `FAIL`). Candidate pools are restricted **exclusively** to 9-mers matching the three experimentally crystal-solved feline MHC Class I (`FLA`) motifs: `FLAI-E*01801` (PDB `5XMF`/`5XMM`), `FLAI-E*00301` (PDB `7XQU`; exact `34/34` contact-residue match to `FLAI-E*00302` and `FLAI-E*00303`), and `FLAI-K*00701` (PDB `7XQS`/`7XQT`).
- **Expanded 6-Pathogen (`12`-Antigen) Public Sequence Corpus (`FeLV` & `FIV` Depth Expansion):** Expands the Project 2 reference-span QC-passed sequence denominator from `683` (`689` historical `v2`+`v3a` raw records: `367` in `v2` [`361` full-span] + `322` in `v3a`) to **`1015` QC-passed antigen sequence records (`996` distinct accession-base identifiers; `657` distinct per-antigen protein variants)** across `12` antigens. This includes a **`12.4x` expansion of `FeLV_gag`** (`9` -> `112` QC-passed records / `80` distinct `Pr65gag`-aligned variants spanning `459–518 aa` against the `506-aa` `P10262` reference, extracted from `Pr65gag`, `580–586 aa` `gPr80gag` leader-Gag, and `Gag-Pro-Pol` polyproteins while automatically rejecting `gag:akt` oncogene chimeras and *Feline sarcoma virus*).
- **Exact 3-Stage Sequential Lexicographic `HiGHS` MILP (`scipy 1.17.0`, `numpy 2.3.5`, `biopython 1.88`, `mip_rel_gap=0.0`):** Rather than heuristic scalar weight ratios, each `(pathogen, budget B, non-overlap mode)` problem is solved sequentially in three exact linear stages: **Stage 1** maximizes an exact integer equal-antigen-weighted `>=1`-hit unique-variant coverage objective $Z_1$ (locked via $Z_1 \ge Z_1^* - 0.1$), **Stage 2** maximizes an exact integer equal-antigen-weighted distinct-locus `>=2`-hit co-coverage objective $Z_2$ (locked via $Z_2 \ge Z_2^* - 0.1$), and **Stage 3** optimizes an integer-scaled per-peptide descriptive tie-breaker score without sacrificing a single covered variant. Upper-bounded auxiliary locus/variant hit indicators ($h_{s,l}, y_{s,1} \in [0, 1]$) are relaxed to continuous `[0, 1]` while $x_p$, multi-peptide locus indicators $u_l$, and $y_{s,2}$ are strictly binary (`integrality=1`), preserving exact integer lexicographic optima $Z_1^*$ and $Z_2^*$.
- **Headline Reference Panel Coverage (`B = 3` -> `18` peptides; `B = 6` -> `36` peptides):**
  - **Compact `18`-Peptide Panel (`B = 3`/pathogen, Mode A `strict_locus_disjoint`):** Selected cardinality **`18/18`** peptides covering all `12` antigens (including all `3` `FHV-1` glycoproteins `gB`, `gD`, `gC`) and all `3` solved crystal grooves on every pathogen; achieves **`100.00%`** pooled-groove `>=1`-hit unique-variant coverage (`657/657` pooled unique variants; `1015/1015` raw NCBI records) and **`49.88%`** distinct-locus `>=2`-hit co-coverage under equal-pathogen mean of within-pathogen equal-antigen means (`41.55%` equal mean across all `12` antigens; `52.05%` [`342/657`] pooled unique variants).
  - **Multi-Locus `36`-Peptide Panel (`B = 6`/pathogen, Mode A `strict_locus_disjoint`):** Selected cardinality **`36/36`** peptides; achieves **`100.00%`** pooled-groove `>=1`-hit unique-variant coverage (`657/657` unique variants; `1015/1015` raw records) and lifts distinct-locus `>=2`-hit co-coverage to **`100.00%`** across all three aggregation weightings (`657/657` unique variants).
  - **Allelic-Toggle Comparison (`B = 6`/pathogen, Mode B `allelic_toggle_allowed`):** Allowing bivalent allelic variants at the same reference coordinate while counting `>=2`-hit co-coverage strictly across distinct non-overlapping loci yields **`100.00%`** `>=1`-hit and **`100.00%`** distinct-locus `>=2`-hit unique-variant coverage (`657/657` and `657/657`).

### Explicit Evidence Boundaries & Cohort Caveats

1. **Pooled Panel Sequence Coverage vs. Single-Groove Sequence Coverage vs. Holmes 2013 (`n = 12`) Carrier Frequency:** Across the `12` multi-locus typed cats in Holmes et al. 2013 (`PMC3777221`), **`7/12` (`58.33%`, Wilson 95% CI `31.95%–80.67%`)** carry an exact 34-position match to at least one of today's three solved crystal grooves (`DSH2, DSH5, DSH7, Himalayan, Persian, Savannah, Siamese`), while **`5/12` cats (`DSH1, DSH3, DSH4, DLH, Tonkinese`)** carry zero crystal-solved grooves (`0/12` carry `FLAI-E*01801`, and `0` crystal structures exist for `FLAI-H`). Furthermore, `100%` pooled sequence coverage across all grooves in a panel does **not** mean every covered cat receives `100%` variant coverage through its own carried groove(s): for example, `DSH7` matches only `FLAI-K*00701`, whose motif-compatible peptides cover `363/657` (`55.25%`) of pooled unique variants in the `18`-peptide panel and `363/657` (`55.25%`) in the `36`-peptide Mode A panel (Section 4.0). None of these metrics establishes vaccine efficacy or clinical protection.
2. **IEDB Feline T-Cell Assay Granularity (`0/73` Positive Peptides Are 9-mers):** Direct audit of [`data/iedb-feline-tcell-peptides.json`](../data/iedb-feline-tcell-peptides.json) (`306` raw assay rows, `211` unique peptides, `73` feline-positive records excluding mouse `H-2`, assayed peptide length range `10–32 aa`) confirms that **`0/73`** positive peptides are 9-mers and **`72/73`** have empty MHC allele annotations. Accordingly, IEDB overlap is reported strictly as *9-mer substring containment within a longer assayed feline T-cell peptide region* (with exact assayed region lengths), never as confirmed 9-mer MHC-I binding.
3. **Raw Substring Membership vs. Canonical Reference Coordinates:** Literal contiguous 9-mer presence in unmodified NCBI sequences (`raw_accessions_matching`) and pairwise-aligned canonical reference start coordinates (`ref_pos_1based`) are distinct properties reported separately on every candidate peptide (across the `2316` candidate 9-mers, `164` have `<100%` intact ungapped alignment across all matching variants, `43` involve terminal-overhang fallback coordinate votes, and `15` have at least one unmapped terminal occurrence).

---

## 2. Expanded 6-Pathogen (`1,015`-Record / `657`-Unique-Variant) Cohort & Homology QC

| Pathogen | Antigen | Ref Accession (`Len`) | Prev QC (`v2`/`v3a`) | `v4` QC-Passed Records | `v4` Unique Variants (`Len Range`) | Rejected | Mean Entropy (bits) | Candidate 9-mers | Homology QC & Taxon Gate |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `FCoV` | `FCoV_spike` | `YP_004070194` (`1452`) | 71 | **97** | **92** (`1183–1482`) | 0 | 0.7084 | 582 | >=75% ref span, >=45% aligned identity (retains 19 Domain-0-deleted FCoV-23 S-shorts + Type I/II FCoV Spike). |
| `FCoV` | `FCoV_nucleocapsid` | `YP_004070199` (`377`) | 71 | **100** | **92** (`376–382`) | 1 | 0.1495 | 104 | >=85% ref span, >=70% aligned identity. |
| `FeLV` | `FeLV_envelope` | `P11261` (`662`) | 53 | **115** | **104** (`600–671`) | 8 | 0.2385 | 242 | >=85% ref span, >=70% aligned identity; excludes Feline sarcoma virus & short fragments. |
| `FeLV` | `FeLV_gag` | `P10262` (`506`) | 9 | **112** | **80** (`459–518`) | 16 | 0.0502 | 120 | >=85% ref span, >=70% aligned identity to 506-aa P10262 Pr65gag reference; extracts aligned Pr65gag span (observed 459-518 aa) from gPr80gag (580-586 aa) and Gag-Pro-Pol (~1,786 aa) while rejecting gag:akt oncogene chimeras, Pol/Env mishits, and Feline sarcoma virus. |
| `FIV` | `FIV_envelope` | `NP_040976` (`856`) | 51 | **104** | **71** (`848–860`) | 19 | 0.2709 | 289 | >=85% ref span, >=65% aligned identity (excludes divergent wild-felid Puma/Lion lentiviruses at ~30% Env identity). |
| `FIV` | `FIV_gag` | `NP_040972` (`450`) | 52 | **81** | **65** (`429–457`) | 77 | 0.1810 | 118 | >=85% ref span, >=70% aligned identity (excludes divergent wild-felid Puma/Lion lentiviruses at ~58% Gag identity). |
| `FCV` | `FCV_capsid` | `NP_783197` (`668`) | 54 | **84** | **72** (`632–671`) | 0 | 0.3988 | 252 | >=85% ref span, >=70% aligned identity. |
| `FHV-1` | `FHV1_gB` | `YP_003331552.2` (`948`) | 65 | **65** | **4** (`844–948`) | 0 | 0.0018 | 180 | >=85% ref span, >=70% aligned identity. |
| `FHV-1` | `FHV1_gD` | `YP_003331589.1` (`374`) | 64 | **64** | **3** (`374`) | 1 | 0.0049 | 81 | >=85% ref span, >=70% aligned identity (1 misannotated gI record XCO51810.1 excluded; includes records labeled partial that span >=85% of reference). |
| `FHV-1` | `FHV1_gC` | `YP_003331535.1` (`534`) | 65 | **65** | **6** (`529–560`) | 0 | 0.0037 | 101 | >=85% ref span, >=70% aligned identity. |
| `FPV` | `FPV_VP2` | `BHZ29628.1` (`584`) | 65 | **65** | **28** (`584`) | 0 | 0.0200 | 105 | >=85% ref span, >=70% aligned identity. |
| `FPV` | `FPV_NS1` | `BHZ29625.1` (`668`) | 63 | **63** | **40** (`668`) | 0 | 0.0198 | 142 | >=85% ref span, >=70% aligned identity. |
| **Total** | **`12` Antigens (`6` Pathogens)** | — | **683** (`689` raw) | **1015** (`996` acc) | **657** | — | — | **2316** | Primary MILP denominator = distinct per-antigen variants (`657`); raw record substring membership (`1,015`) verified alongside. |

---

## 3. Exact Sequential Lexicographic MILP vs. Baselines Across Budgets (`B = 3, 6, 9`)

In Mode A (`strict_locus_disjoint`), any two selected peptides on the same antigen must be separated by $\ge 9\text{ aa}$ on both canonical reference coordinates and every co-covered raw/variant sequence. In Mode B (`allelic_toggle_allowed`), up to 2 allelic sequence variants may share an identical `(antigen, ref_pos_1based)` locus $l$, but active loci remain separated by $\ge 9\text{ aa}$ and `>=2`-hit co-coverage requires hits at $\ge 2$ **distinct** non-overlapping loci in both the MILP and the independent evaluator (`max_distinct_locus_disjoint_hits`).

| Pathogen | Budget (`Selected/B`) | Mode A `>=1`-Hit (Uniq) | Mode A `>=2`-Hit Disjoint | Mode B `>=1`-Hit (Uniq) | Mode B `>=2`-Hit Disjoint | Mode A Cys-Free `>=1`-Hit | Naive Top-`B` `>=1`-Hit (`Motifs`, `Holmes`) | Greedy `>=1`-Hit (`Motifs`, `Holmes`) | Stage 1 / Stage 2 Exact `mip_gap` |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | :--- | :--- | :---: |
| `FCoV` | `3/3` | **100.00%** | **50.00%** | 100.00% | 50.00% | 100.00% | 50.00% (`3/3`, `7/12`) | 100.00% (`2/3`, `6/12`) | `0.0e+00` / `0.0e+00` |
| `FCoV` | `6/6` | **100.00%** | **100.00%** | 100.00% | 100.00% | 100.00% | 100.00% (`3/3`, `7/12`) | 100.00% (`3/3`, `7/12`) | `0.0e+00` / `0.0e+00` |
| `FCoV` | `9/9` | **100.00%** | **100.00%** | 100.00% | 100.00% | 100.00% | 100.00% (`3/3`, `7/12`) | 100.00% (`3/3`, `7/12`) | `0.0e+00` / `0.0e+00` |
| `FeLV` | `3/3` | **100.00%** | **50.00%** | 100.00% | 50.00% | 100.00% | 100.00% (`2/3`, `1/12`) | 100.00% (`3/3`, `7/12`) | `0.0e+00` / `0.0e+00` |
| `FeLV` | `6/6` | **100.00%** | **100.00%** | 100.00% | 100.00% | 100.00% | 100.00% (`3/3`, `7/12`) | 100.00% (`3/3`, `7/12`) | `0.0e+00` / `0.0e+00` |
| `FeLV` | `9/9` | **100.00%** | **100.00%** | 100.00% | 100.00% | 100.00% | 100.00% (`3/3`, `7/12`) | 100.00% (`3/3`, `7/12`) | `0.0e+00` / `0.0e+00` |
| `FIV` | `3/3` | **100.00%** | **49.30%** | 100.00% | 49.30% | 100.00% | 50.00% (`1/3`, `6/12`) | 100.00% (`2/3`, `7/12`) | `0.0e+00` / `0.0e+00` |
| `FIV` | `6/6` | **100.00%** | **100.00%** | 100.00% | 100.00% | 100.00% | 100.00% (`2/3`, `7/12`) | 100.00% (`2/3`, `7/12`) | `0.0e+00` / `0.0e+00` |
| `FIV` | `9/9` | **100.00%** | **100.00%** | 100.00% | 100.00% | 100.00% | 100.00% (`3/3`, `7/12`) | 100.00% (`3/3`, `7/12`) | `0.0e+00` / `0.0e+00` |
| `FCV` | `3/3` | **100.00%** | **100.00%** | 100.00% | 100.00% | 100.00% | 100.00% (`2/3`, `7/12`) | 100.00% (`2/3`, `7/12`) | `0.0e+00` / `0.0e+00` |
| `FCV` | `6/6` | **100.00%** | **100.00%** | 100.00% | 100.00% | 100.00% | 100.00% (`3/3`, `7/12`) | 100.00% (`3/3`, `7/12`) | `0.0e+00` / `0.0e+00` |
| `FCV` | `9/9` | **100.00%** | **100.00%** | 100.00% | 100.00% | 100.00% | 100.00% (`3/3`, `7/12`) | 100.00% (`3/3`, `7/12`) | `0.0e+00` / `0.0e+00` |
| `FHV-1` | `3/3` | **100.00%** | **0.00%** | 100.00% | 0.00% | 100.00% | 33.33% (`3/3`, `7/12`) | 100.00% (`2/3`, `6/12`) | `0.0e+00` / `0.0e+00` |
| `FHV-1` | `6/6` | **100.00%** | **100.00%** | 100.00% | 100.00% | 100.00% | 33.33% (`3/3`, `7/12`) | 100.00% (`3/3`, `7/12`) | `0.0e+00` / `0.0e+00` |
| `FHV-1` | `9/9` | **100.00%** | **100.00%** | 100.00% | 100.00% | 100.00% | 33.33% (`3/3`, `7/12`) | 100.00% (`3/3`, `7/12`) | `0.0e+00` / `0.0e+00` |
| `FPV` | `3/3` | **100.00%** | **50.00%** | 100.00% | 50.00% | 100.00% | 50.00% (`3/3`, `7/12`) | 100.00% (`2/3`, `7/12`) | `0.0e+00` / `0.0e+00` |
| `FPV` | `6/6` | **100.00%** | **100.00%** | 100.00% | 100.00% | 100.00% | 50.00% (`3/3`, `7/12`) | 100.00% (`3/3`, `7/12`) | `0.0e+00` / `0.0e+00` |
| `FPV` | `9/9` | **100.00%** | **100.00%** | 100.00% | 100.00% | 100.00% | 50.00% (`3/3`, `7/12`) | 100.00% (`3/3`, `7/12`) | `0.0e+00` / `0.0e+00` |

- **Paired `FCoV-23` Cyprus Outbreak CDS Verification (`20` clinical GenBank records `PQ133176`–`PQ133195`, including `10` partial-genome records with complete `S` and/or `N` CDS annotations; `19/20` contribute paired `S+N`):** At `B = 3` (Mode A), **`20/20`** clinical `FCoV-23` records have `>=1` exact hit, **`20/20`** have `>=2` distinct-locus disjoint hits, and **`20/20`** are hit simultaneously on both Spike and Nucleocapsid (`B = 6` Mode A: `20/20` `>=1`-hit, `20/20` `>=2`-hit, `20/20` dual `S+N`; `B = 6` Mode B: `20/20` `>=1`-hit, `20/20` `>=2`-hit, `20/20` dual `S+N`).

---

## 4. Compact `18`-Peptide (`B = 3`/Pathogen) & Multi-Locus `36`-Peptide (`B = 6`/Pathogen) Reference Panels

### 4.0 Pooled Multi-Groove vs. Groove-Restricted Sequence Coverage (Holmes 2013 Single-Groove Carrier Distinction)

Because an individual cat presents peptides only through the `FLA` alleles it actually carries, single-groove sequence coverage across the `657` unique variants is reported explicitly alongside pooled multi-groove panel coverage:

| Solved Crystal Groove (`PDB`) | Holmes 2013 Observed Carriers (`n = 12`) | Compact `18`-Peptide `>=1`-Hit (`657` Uniq) | Buffered `36`-Peptide Mode A `>=1`-Hit (`657` Uniq) | Buffered `36`-Peptide Mode B `>=1`-Hit (`657` Uniq) |
| :--- | :--- | ---: | ---: | ---: |
| `FLAI-E*01801` (`5XMF`) | `0/12` (`none in n=12`) | `387/657` (`58.90%`) | `642/657` (`97.72%`) | `642/657` (`97.72%`) |
| `FLAI-E*00301` + `34/34` equivalents `*00302/*00303` (`7XQU`) | `6/12` (`DSH2, DSH5, Himalayan, Persian, Savannah, Siamese`) | `483/657` (`73.52%`) | `657/657` (`100.00%`) | `657/657` (`100.00%`) |
| `FLAI-K*00701` (`7XQT`) | `1/12` (`DSH7`) | `363/657` (`55.25%`) | `363/657` (`55.25%`) | `366/657` (`55.71%`) |
| **Pooled Across All 3 Solved Grooves** | **`7/12` (`58.33%`; `5/12` uncovered)** | **`657/657` (`100.00%`)** | **`657/657` (`100.00%`)** | **`657/657` (`100.00%`)** |

### 4.1 Compact `18`-Peptide Pan-Feline Reference Panel (`B = 3`/Pathogen, Mode A `strict_locus_disjoint`)

| Pathogen | Antigen | Peptide | Aligned `ref_pos` (`Vote%`) | Solved `FLA` Crystal Motifs | Uniq Variants (`%`) | Raw NCBI Records (`%`) | Window `H` (bits) | `Cys` / `N-Gln` / `GRAVY` | Assayed IEDB Longer-Peptide Containment |
| :--- | :--- | :--- | ---: | :--- | ---: | ---: | ---: | :---: | :--- |
| `FCoV` | `FCoV_nucleocapsid` | `HADAKFKDK` | `100` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `92/92` (`100.0%`) | `100/100` (`100.0%`) | 0.0000 | `0` / `N` / `-1.72` | none |
| `FCoV` | `FCoV_nucleocapsid` | `TQVEMIDEV` | `367` (`100%`) | `FLAI-K*00701` | `92/92` (`100.0%`) | `100/100` (`100.0%`) | 0.0000 | `0` / `N` / `+0.01` | none |
| `FCoV` | `FCoV_spike` | `YVALQTDVL` | `1052` (`100%`) | `FLAI-E*00301` | `92/92` (`100.0%`) | `97/97` (`100.0%`) | 0.0000 | `0` / `N` / `+0.98` | 1 region(s) (20aa; PMID 21216312) |
| `FeLV` | `FeLV_envelope` | `WTSDFCVLI` | `431` (`100%`) | `FLAI-K*00701` | `104/104` (`100.0%`) | `115/115` (`100.0%`) | 0.0000 | `1` / `N` / `+1.32` | none |
| `FeLV` | `FeLV_gag` | `PLREGPNNR` | `198` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `80/80` (`100.0%`) | `112/112` (`100.0%`) | 0.0000 | `0` / `N` / `-2.14` | none |
| `FeLV` | `FeLV_gag` | `EAEKIYNKR` | `408` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `80/80` (`100.0%`) | `112/112` (`100.0%`) | 0.0000 | `0` / `N` / `-1.98` | none |
| `FIV` | `FIV_envelope` | `RVDTWLQGK` | `288` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `70/71` (`98.6%`) | `103/104` (`99.0%`) | 0.0119 | `0` / `N` / `-1.04` | none |
| `FIV` | `FIV_envelope` | `TLEHQVLVI` | `669` (`100%`) | `FLAI-E*00301` | `71/71` (`100.0%`) | `104/104` (`100.0%`) | 0.0000 | `0` / `N` / `+1.07` | none |
| `FIV` | `FIV_gag` | `DQEQNTAEV` | `300` (`100%`) | `FLAI-K*00701` | `65/65` (`100.0%`) | `81/81` (`100.0%`) | 0.0000 | `0` / `N` / `-1.74` | 1 region(s) (15aa; PMID 15182995) |
| `FCV` | `FCV_capsid` | `ESILGDDEW` | `64` (`100%`) | `FLAI-K*00701` | `70/72` (`97.2%`) | `82/84` (`97.6%`) | 0.0235 | `0` / `N` / `-0.87` | none |
| `FCV` | `FCV_capsid` | `MLQYPHVLF` | `248` (`100%`) | `FLAI-E*00301` | `71/72` (`98.6%`) | `83/84` (`98.8%`) | 0.0117 | `0` / `N` / `+0.77` | none |
| `FCV` | `FCV_capsid` | `NSQILHTSR` | `584` (`100%`) | `FLAI-E*01801` | `68/72` (`94.4%`) | `79/84` (`94.0%`) | 0.0406 | `0` / `N` / `-0.97` | none |
| `FHV-1` | `FHV1_gB` | `IQAHVNEML` | `551` (`100%`) | `FLAI-K*00701` | `4/4` (`100.0%`) | `65/65` (`100.0%`) | 0.0000 | `0` / `N` / `+0.28` | none |
| `FHV-1` | `FHV1_gC` | `CLYYSHPRR` | `525` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `6/6` (`100.0%`) | `65/65` (`100.0%`) | 0.0000 | `1` / `N` / `-1.21` | none |
| `FHV-1` | `FHV1_gD` | `YILRVKRSR` | `350` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `3/3` (`100.0%`) | `64/64` (`100.0%`) | 0.0000 | `0` / `N` / `-0.78` | none |
| `FPV` | `FPV_NS1` | `MLNIKLVCK` | `511` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `40/40` (`100.0%`) | `63/63` (`100.0%`) | 0.0000 | `1` / `N` / `+1.04` | none |
| `FPV` | `FPV_VP2` | `HTWQTNRAL` | `277` (`100%`) | `FLAI-K*00701` | `28/28` (`100.0%`) | `65/65` (`100.0%`) | 0.0000 | `0` / `N` / `-1.27` | none |
| `FPV` | `FPV_VP2` | `EASTQGPFK` | `346` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `28/28` (`100.0%`) | `65/65` (`100.0%`) | 0.0000 | `0` / `N` / `-1.09` | none |

### 4.2 Multi-Locus `36`-Peptide Pan-Feline Reference Panel (`B = 6`/Pathogen, Mode A `strict_locus_disjoint`)

| Pathogen | Antigen | Peptide | Aligned `ref_pos` (`Vote%`) | Solved `FLA` Crystal Motifs | Uniq Variants (`%`) | Raw NCBI Records (`%`) | Window `H` (bits) | `Cys` / `N-Gln` / `GRAVY` | Assayed IEDB Longer-Peptide Containment |
| :--- | :--- | :--- | ---: | :--- | ---: | ---: | ---: | :---: | :--- |
| `FCoV` | `FCoV_nucleocapsid` | `HADAKFKDK` | `100` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `92/92` (`100.0%`) | `100/100` (`100.0%`) | 0.0000 | `0` / `N` / `-1.72` | none |
| `FCoV` | `FCoV_nucleocapsid` | `GARSASANF` | `247` (`100%`) | `FLAI-E*00301` | `90/92` (`97.8%`) | `97/100` (`97.0%`) | 0.0168 | `0` / `N` / `-0.20` | 1 region(s) (20aa; PMID 21216312) |
| `FCoV` | `FCoV_nucleocapsid` | `LVANGNAAK` | `260` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `91/92` (`98.9%`) | `98/100` (`98.0%`) | 0.0096 | `0` / `N` / `+0.23` | none |
| `FCoV` | `FCoV_spike` | `YVALQTDVL` | `1052` (`100%`) | `FLAI-E*00301` | `92/92` (`100.0%`) | `97/97` (`100.0%`) | 0.0000 | `0` / `N` / `+0.98` | 1 region(s) (20aa; PMID 21216312) |
| `FCoV` | `FCoV_spike` | `QVDRLITGR` | `1150` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `85/92` (`92.4%`) | `90/97` (`92.8%`) | 0.0530 | `0` / `Y` / `-0.51` | none |
| `FCoV` | `FCoV_spike` | `GNGTHLFSL` | `1202` (`100%`) | `FLAI-K*00701` | `91/92` (`98.9%`) | `96/97` (`99.0%`) | 0.0000 | `0` / `N` / `+0.16` | none |
| `FeLV` | `FeLV_envelope` | `CVLIELWPR` | `436` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `103/104` (`99.0%`) | `114/115` (`99.1%`) | 0.0087 | `1` / `N` / `+0.92` | none |
| `FeLV` | `FeLV_envelope` | `QNRRGLDIL` | `535` (`100%`) | `FLAI-K*00701` | `104/104` (`100.0%`) | `115/115` (`100.0%`) | 0.0000 | `0` / `Y` / `-0.87` | none |
| `FeLV` | `FeLV_envelope` | `YADHTGLVR` | `561` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `103/104` (`99.0%`) | `114/115` (`99.1%`) | 0.0087 | `0` / `N` / `-0.42` | none |
| `FeLV` | `FeLV_gag` | `PLREGPNNR` | `198` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `80/80` (`100.0%`) | `112/112` (`100.0%`) | 0.0000 | `0` / `N` / `-2.14` | none |
| `FeLV` | `FeLV_gag` | `EAEKIYNKR` | `408` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `80/80` (`100.0%`) | `112/112` (`100.0%`) | 0.0000 | `0` / `N` / `-1.98` | none |
| `FeLV` | `FeLV_gag` | `RLWQRQEER` | `425` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `79/80` (`98.8%`) | `111/112` (`99.1%`) | 0.0000 | `0` / `N` / `-2.73` | none |
| `FIV` | `FIV_envelope` | `RVDTWLQGK` | `288` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `70/71` (`98.6%`) | `103/104` (`99.0%`) | 0.0119 | `0` / `N` / `-1.04` | none |
| `FIV` | `FIV_envelope` | `QIPLINYTF` | `325` (`100%`) | `FLAI-E*00301` | `71/71` (`100.0%`) | `104/104` (`100.0%`) | 0.0000 | `0` / `Y` / `+0.56` | none |
| `FIV` | `FIV_envelope` | `GAGTGATAI` | `628` (`100%`) | `FLAI-E*00301` | `71/71` (`100.0%`) | `104/104` (`100.0%`) | 0.0000 | `0` / `N` / `+0.81` | none |
| `FIV` | `FIV_gag` | `FAPARMQCR` | `249` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `64/65` (`98.5%`) | `80/81` (`98.8%`) | 0.0127 | `1` / `N` / `-0.37` | none |
| `FIV` | `FIV_gag` | `AAIKAKSPR` | `268` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `64/65` (`98.5%`) | `80/81` (`98.8%`) | 0.0127 | `0` / `N` / `-0.53` | 1 region(s) (15aa; PMID 15182995) |
| `FIV` | `FIV_gag` | `DQEQNTAEV` | `300` (`100%`) | `FLAI-K*00701` | `65/65` (`100.0%`) | `81/81` (`100.0%`) | 0.0000 | `0` / `N` / `-1.74` | 1 region(s) (15aa; PMID 15182995) |
| `FCV` | `FCV_capsid` | `ESILGDDEW` | `64` (`100%`) | `FLAI-K*00701` | `70/72` (`97.2%`) | `82/84` (`97.6%`) | 0.0235 | `0` / `N` / `-0.87` | none |
| `FCV` | `FCV_capsid` | `QPHPGVLMH` | `96` (`100%`) | `FLAI-E*00301` | `65/72` (`90.3%`) | `75/84` (`89.3%`) | 0.0813 | `0` / `Y` / `-0.40` | none |
| `FCV` | `FCV_capsid` | `FSFHTSVNW` | `170` (`100%`) | `FLAI-K*00701` | `68/72` (`94.4%`) | `80/84` (`95.2%`) | 0.0395 | `0` / `N` / `-0.01` | none |
| `FCV` | `FCV_capsid` | `MLQYPHVLF` | `248` (`100%`) | `FLAI-E*00301` | `71/72` (`98.6%`) | `83/84` (`98.8%`) | 0.0117 | `0` / `N` / `+0.77` | none |
| `FCV` | `FCV_capsid` | `ETAGWSTPR` | `379` (`100%`) | `FLAI-E*01801` | `65/72` (`90.3%`) | `76/84` (`90.5%`) | 0.0683 | `0` / `N` / `-1.26` | none |
| `FCV` | `FCV_capsid` | `DVFNSQILH` | `581` (`100%`) | `FLAI-E*00301` | `72/72` (`100.0%`) | `84/84` (`100.0%`) | 0.0000 | `0` / `N` / `+0.09` | none |
| `FHV-1` | `FHV1_gB` | `TVAWNWTPK` | `363` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `4/4` (`100.0%`) | `65/65` (`100.0%`) | 0.0000 | `0` / `N` / `-0.69` | none |
| `FHV-1` | `FHV1_gB` | `KLYINELAR` | `474` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `4/4` (`100.0%`) | `65/65` (`100.0%`) | 0.0000 | `0` / `N` / `-0.31` | none |
| `FHV-1` | `FHV1_gC` | `KIGNYHLPK` | `426` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `6/6` (`100.0%`) | `65/65` (`100.0%`) | 0.0000 | `0` / `N` / `-1.06` | none |
| `FHV-1` | `FHV1_gC` | `CLYYSHPRR` | `525` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `6/6` (`100.0%`) | `65/65` (`100.0%`) | 0.0000 | `1` / `N` / `-1.21` | none |
| `FHV-1` | `FHV1_gD` | `PVRFQEAIR` | `259` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `3/3` (`100.0%`) | `64/64` (`100.0%`) | 0.0000 | `0` / `N` / `-0.48` | none |
| `FHV-1` | `FHV1_gD` | `ENYTPKNNV` | `299` (`100%`) | `FLAI-K*00701` | `3/3` (`100.0%`) | `64/64` (`100.0%`) | 0.0000 | `0` / `N` / `-1.92` | none |
| `FPV` | `FPV_NS1` | `QATGKWLRR` | `141` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `40/40` (`100.0%`) | `63/63` (`100.0%`) | 0.0000 | `0` / `Y` / `-1.42` | none |
| `FPV` | `FPV_NS1` | `TIRIDQKGK` | `464` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `40/40` (`100.0%`) | `63/63` (`100.0%`) | 0.0000 | `0` / `N` / `-1.27` | none |
| `FPV` | `FPV_NS1` | `IVRIGCEER` | `492` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `40/40` (`100.0%`) | `63/63` (`100.0%`) | 0.0000 | `1` / `N` / `-0.08` | none |
| `FPV` | `FPV_NS1` | `MLNIKLVCK` | `511` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `40/40` (`100.0%`) | `63/63` (`100.0%`) | 0.0000 | `1` / `N` / `+1.04` | none |
| `FPV` | `FPV_VP2` | `EASTQGPFK` | `346` (`100%`) | `FLAI-E*01801, FLAI-E*00301` | `28/28` (`100.0%`) | `65/65` (`100.0%`) | 0.0000 | `0` / `N` / `-1.09` | none |
| `FPV` | `FPV_VP2` | `ETPERFTYI` | `393` (`100%`) | `FLAI-K*00701` | `28/28` (`100.0%`) | `65/65` (`100.0%`) | 0.0000 | `0` / `N` / `-0.94` | none |

---

## 5. Retrospective Benchmark Comparison With Published 2023–2026 Ungated Feline Epitope Sets

Evaluating the repository's stored 2023–2026 ungated `NetMHCpan`/`DLA-88` peptide sets on identical `v4` unique-variant, crystal-anchor, `FCoV-23`, and Holmes 2013 metrics — reporting denominator-symmetric **crystal-motif-gated** coverage alongside **raw ungated** substring hits across both single-antigen (`Spike`) and full-pathogen (`S+N` or `Gag+Env`) cohorts — illustrates how empirical crystal-motif filtering and multi-antigen representation alter retrospective set-cover metrics:

| Study / Panel | Evaluated Peptide Set (`Cohort`) | Crystal-Motif Matching Peptides | Represented Solved Grooves | Crystal-Gated `>=1`-Hit (`Raw Ungated`) | Crystal-Gated `>=2`-Hit Disjoint (`Raw Ungated`) | Holmes 2013 Observed Carriers | Key Retrospective Observation |
| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :--- |
| `Chawla et al. 2023` (`PMC10773687`) | `11` FCoV `S` 9-mers (`Spike` & `S+N`) | `8/11` (`0/11` match claimed `FLAI-E*01801`) | `FLAI-E*00301` | `Spike`: 29.35% (`29.35%`); `S+N`: 14.67% (`14.67%`) | `Spike`: 29.35% (`29.35%`); `S+N`: 14.67% (`14.67%`) | `6/12` | `0/11` peptides carry the basic P9 (`R`/`K`) required by `FLAI-E*01801` (`5XMF`); `20/20` `FCoV-23` records hit on `Spike` (`0/20` Nucleocapsid). |
| `Buonocore et al. 2024` (`PMC10971392`) | `3` FCoV `S` 9-mers (`Spike` & `S+N`) | `1/3` | `FLAI-E*00301` | `Spike`: 6.52% (`29.35%`); `S+N`: 3.26% (`14.67%`) | `Spike`: 0.00% (`28.26%`); `S+N`: 0.00% (`14.13%`) | `6/12` | Only `1/3` (`RPNWTVPEF`, `FLAI-E*00301`) matches a solved crystal motif; crystal-gated `FCoV-23` survival is `4/20` (`0/20` `>=2`-hit). |
| **`Project 2 v4` MILP (`B = 3` / `B = 6`, Mode A)** | `3` / `6` FCoV `S+N` 9-mers (`Spike` & `S+N`) | **`3/3` / `6/6`** | **All `3` solved grooves** | **`Spike`: 100.00% / 100.00%; `S+N`: 100.00% / 100.00%** | **`Spike`: 0.00% / 100.00%; `S+N`: 50.00% / 100.00%** | **`7/12` / `7/12`** | **`20/20` clinical `FCoV-23` records hit on `S+N` (`20/20` `>=2`-hit at `B = 6`).** |
| `Michalka et al. 2026` (`PMC13029239`) | `4` `Gag+Env` 9-mers (`+2 Pol` = `6` total; `FIV Gag+Env` cohort) | `4/4` on `Gag+Env` (`5/6` incl. `Pol`) | `Gag+Env (4)`: `FLAI-E*01801, FLAI-E*00301, FLAI-K*00701` (`All 6`: `FLAI-E*01801, FLAI-E*00301, FLAI-K*00701`) | `Gag+Env (4)`: 64.62% (`64.62%`); `All 6`: 64.62% (`64.62%`) | `Gag+Env (4)`: 35.55% (`35.55%`); `All 6`: 35.55% (`35.55%`) | `7/12` (`Gag+Env 4`; `7/12` incl. `Pol`) | `2/6` target `Pol` (outside modeled `Gag+Env`); among the `4` `Gag+Env` peptides, `2` match `FLAI-K*00701` (`7/12` vs. `v4` `B = 6` **100.00%** `>=1`-hit, **100.00%** `>=2`-hit, **`7/12`** Holmes carriers). |

---

## 6. Reproducibility & Verification Levels

- **Level 1 — Standalone Exported Artifact-Consistency & Algebraic Invariant Audit (`--selftest` without `cache/`, 12 checks):** Runs offline using exported `data/` and `docs/` files alone. Verifies JSON schema (`2.4.1`), Transfer Gate `FAIL` provenance (`verdict`), denominator arithmetic (`1,015` QC-passed records, `996` distinct accession bases, `657` unique variants across `12` antigens; historical `689` raw / `683` QC counts), Holmes 2013 carrier identities (`7/12` covered; `DSH1, DSH3, DSH4, DLH, Tonkinese` uncovered; `0/12` `FLAI-E*01801`), IEDB evidence boundaries (`0/73` positive 9-mers; `72/73` unannotated MHC), empirical crystal-motif rules, reference-window non-overlap, **algebraic equivalence between stored Stage 1/Stage 2 integer optima ($Z_1^*/D, Z_2^*/D$) and reported `>=1`/`>=2` variant coverage across all 54 stored MILP solutions**, unit regression tests of `max_distinct_locus_disjoint_hits` (repeat & same-locus toggle rejection), and byte-exact LF Markdown-to-JSON synchronization. *(Note: without unexported `cache/` sequence files, Level 1 validates internal artifact invariants rather than re-running raw sequence alignments or MILP solves.)*
- **Level 2 — Cached 12-Antigen Sequence-Cohort & Panel Recount (`--selftest` when local `cache/` is present, Check 13):** Re-aligns and QC-filters all `12` antigens from `cache/ncbi_p2_v4/` and `cache/ncbi_fhv_fpv/fhv_fpv_sequences.json` (`1,015` records / `657` unique variants) and independently recounts raw substring matches and distinct-locus `>=1`/`>=2` coverage for the stored reference panels and `20` paired `FCoV-23` Cyprus records.
- **Level 3 — Full End-to-End Sequence-to-MILP Reconstruction (`--rebuild`):** Re-executes all `12` antigen alignments, candidate pool extractions, all `162` sequential `HiGHS` MILP stages (`54` 3-stage problems), baseline & literature evaluations, JSON/Markdown generation, and Level 1 + Level 2 verification.

