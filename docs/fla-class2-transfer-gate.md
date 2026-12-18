# GATE — is pan-HLA-DR / NetMHCIIpan transfer to feline FLA Class II (`DRA/DRB`) defensible? (pre-registered 2026-11-26; **FAIL 2026-11-26**)

**Status: EVALUATED — GATE FAIL (2026-11-26).** Thresholds below were pre-registered
prior to fetching any `FLA-DRB` / `FLA-DRA` or `HLA-DRB` sequences from NCBI/IMGT or
computing any distance distribution, mirroring `docs/fla-transfer-gate.md`. Evaluated
by `scripts/fla_class2_pseudoseq_and_gate.py` -> `data/fla-class2-transfer-gate-result.json`.
Standing rule honored: thresholds untouched, FAIL recorded in place.

## Why evaluate FLA Class II separately after Class I FAILED?

In `docs/fla-transfer-gate.md`, pan-HLA Class I transfer to feline `FLA-E/H/K`
FAILED decisively (`median(D_FLA) = 0.6618 < P10(D_HLA) = 0.9706`, and `< 0.8235`
even against the 127-allele multi-species MHCflurry training set). However, MHC
Class II in domestic cats (*Felis catus*) differs structurally and evolutionarily
from Class I in three ways that warrant an independent, pre-registered test rather
than assuming the Class I result carries over:

1. **Simplified feline Class II locus architecture (`DRA/DRB` only):** Domestic cats
   lack functional *DQ* genes entirely and retain only *DP* pseudogenes, leaving
   **`FLA-DRA` + `FLA-DRB`** as the sole classical functional antigen-presenting
   Class II heterodimer (Yuhki & O'Brien 1997, PMID 9058818; Yuhki et al. 2003;
   Plasil et al. 2022).
2. **Conserved $\alpha_1$ half-groove (`DRA`):** As in humans (`HLA-DRA`), feline
   `FLA-DRA` exhibits minimal polymorphism (`3` cataloged alleles in
   `data/fla-allele-catalog.json`: `DRA*0101`–`DRA*0103`), meaning ~half of the
   open-ended MHC-II peptide-binding groove ($\alpha_1$ helix + floor) is anchored
   by an orthologous `DRA` chain, and allele specificity is driven primarily by the
   polymorphic $\beta_1$ domain encoded by exon 2 of `FLA-DRB` (`81` cataloged
   alleles across lineages `DRB*01`–`DRB*05`).
3. **Existing feline CD4+ Th1 experimental peptide data:** Unlike Class I (where
   IEDB contains zero minimal feline CTL epitopes with allele data, though 3 X-ray
   structures exist), `data/feline-epitope-literature.json` documents **229
   overlapping 20-mer FCoV/FIPV Th1 IFN-$\gamma$ PBMC assay records** (`61`
   positive, `168` negative across Satoh et al. 2011, PMID 21216312, and Takano et
   al. 2014, PMID 24530149).

Just as with NetMHCpan-4.1 for Class I, **NetMHCIIpan-4.x** and **MixMHC2pred-2.0**
mechanically accept custom user-supplied `FLA-DRA` + `FLA-DRB` sequences and emit
binding ranks without error. Whether those numbers represent **interpolation**
within the `HLA-DR` (+ `BoLA-DRB3`) training manifold or **unfounded extrapolation**
must be tested before any Class II predictor is run on feline pathogens.

---

## The measurement

### Authoritative Class II $\beta_1$ peptide-contact positions

Per **Nielsen et al. (2008, *PLoS Comput Biol* 4(7):e1000107, Table S6)**, the
canonical pan-specific `HLA-DR` beta-chain pseudosequence comprises **21 polymorphic
positions** within $4.0\,\text{\AA}$ of the bound peptide core in `HLA-DR` crystal
structures, in 1-based mature `HLA-DRB1` numbering (where position 1 follows the
29-aa leader peptide, starting `GDTRPRFL...` in `HLA-DRB1*01:01`):

`[9, 11, 13, 14, 26, 28, 30, 47, 56, 57, 60, 67, 70, 71, 74, 77, 78, 81, 85, 86, 89]`

All 21 positions lie strictly inside exon 2 ($\beta_1$ domain, mature residues
5–94), which is the exact domain sequenced in feline `FLA-DRB` genotyping studies
(Yuhki & O'Brien 1997; Kennedy et al. 2002; Okano et al. 2020).

*(Supplementary $\alpha_1$ check: `FLA-DRA` mature $\alpha_1$ alignment to
`HLA-DRA*01:01` at both the 18 crystallographic HLA-DR1 groove-lining positions of
Stern et al. 1994 [PDB `1DLH`] and the 15 Karosiene et al. 2013 `NetMHCIIpan-3.0`
$\alpha$-chain contact positions will also be reported to verify whether the
"monomorphic conserved `DRA`" assumption holds at actual peptide-contacting
residues!)*

### Null vs target distributions

1. **Within-HLA-DR null ($D_{\text{HLA-DRB}}$):** Leave-one-out nearest-neighbour
   distance across unique 21-position pseudosequences extracted from IMGT/HLA
   `DRB` (`HLA-DRB1`, `DRB3`, `DRB4`, `DRB5` functional alleles).
2. **FLA-to-HLA-DR distance ($D_{\text{FLA-DRB}}$):** Nearest-neighbour distance
   from each qualifying unique `FLA-DRB` 21-position pseudosequence to the full
   `HLA-DRB` reference panel.
3. **Both metrics reported:** Exact **identity** (primary) and normalized
   **BLOSUM62 similarity** (supplementary), computed strictly over co-covered
   positions with covered-position counts reported alongside every value.
4. **Non-gating sensitivity checks (reported regardless of verdict, never used to
   overturn the primary gate):**
   - Leave-one-2-digit-`HLA-DRB`-lineage-out (e.g. holding out all `HLA-DRB1*01:*`
     when scoring `DRB1*01:01`) to control for IMGT clinical-subtype density.
   - Comparison against cattle **`BoLA-DRB3`** (IPD-MHC ruminants, included in
     `NetMHCIIpan-4.3` training per Reynisson et al. / DTU release notes) to test
     whether ruminant `DRB3` bridges the gap to carnivore `FLA-DRB`.

---

## Pre-registered thresholds

### Stage 1 — Coverage pre-condition

- Evaluate only non-pseudogene `FLA-DRB` alleles with **$\ge 90\%$ coverage** of the
  21 contact positions (**$\ge 19/21$** positions covered).
- If **fewer than 20 distinct `FLA-DRB` alleles** clear $\ge 19/21$ coverage,
  return **INSUFFICIENT DATA** and stop.

### Stage 2 — Primary sequence-space interpolation gate

Let $D_{\text{HLA-DRB}}$ be the exact leave-one-out NN identity distribution across
unique `HLA-DRB` 21-aa pseudosequences, and $D_{\text{FLA-DRB}}$ be the NN identity
distribution of unique qualifying `FLA-DRB` 21-aa pseudosequences against the full
`HLA-DRB` panel:

- **PASS (Stage 2)** if $\text{median}(D_{\text{FLA-DRB}}) \ge P_{10}(D_{\text{HLA-DRB}})$.
- **FAIL (Stage 2)** if $\text{median}(D_{\text{FLA-DRB}}) < P_{10}(D_{\text{HLA-DRB}})$.

### Stage 3 — Secondary empirical benchmark gate (conditional on Stage 2 PASS)

Even if `FLA-DRB` cleared sequence-space proximity, untyped outbred cat PBMC Th1
screens require empirical discrimination proof before trusting predicted Class II
epitope rankings:
- **If Stage 2 PASSES:** Evaluate nearest-HLA-DR motif transfer on the IEDB
  Satoh 2011 + Takano 2014 FCoV 20-mer Th1 dataset; require **$\text{ROC-AUC} \ge 0.65$**
  and one-sided Mann–Whitney $p < 0.01$ separating Th1-positive from Th1-negative
  FCoV 20-mers to declare **FULL PASS**. Otherwise record **EMPIRICAL BENCHMARK FAIL**.
- **If Stage 2 FAILS:** Record **GATE FAIL** immediately in this document with a
  dated amendment. Per standing rule, pan-HLA Class II binding predictors
  (`NetMHCIIpan`, `MixMHC2pred`) are **rejected** for generating feline `FLA-DRB`
  epitope predictions; instead, report `FLA-DRA`/`FLA-DRB` pocket divergence,
  trans-species polymorphism structure across `DRB*01`–`DRB*05`, and a deterministic
  minimax `FLA-DRB` representative allele panel for future experimental/structural
  work, while using the empirical Satoh/Takano IEDB Th1 regions directly as
  **experimentally measured CD4+ immunogenic regions** without extrapolated MHC-II
  core deconvolution.

---

## GATE RESULT: FAIL — asymmetric Class II divergence (`FLA-DRA` 100% conserved at groove contacts, `FLA-DRB` outside HLA-DR interpolation manifold) (2026-11-26)

**Verdict: FAIL (`median(D_FLA_DRB) = 0.6000 < P10(D_HLA_DRB) = 0.9524`).** Pan-HLA
Class II predictors (`NetMHCIIpan-4.x`, `MixMHC2pred-2.0`) cannot be defensibly
transferred to feline `FLA-DRB` alleles to predict minimal CD4+ binding cores. Per the
pre-registered Stage 2 -> Stage 3 rule, Stage 3 empirical `NetMHCIIpan` scoring on the
Satoh/Takano FCoV 20-mers is not invoked to rescue a failed sequence-space gate.

### 1. Stage 1 coverage pre-condition (CLEARED — 81/81 alleles)

- Cataloged `FLA-DRB` alleles in `data/fla-allele-catalog.json`: **81** (`0`
  pseudogenes)
- Qualifying `FLA-DRB` alleles ($\ge 19/21$ contact positions covered): **81 / 81
  (100%)** — **14** full-length/extended cDNA records cover **21/21** contact
  positions, and **67** exon-2 amplicons (79 aa, mature positions 9–87, Yuhki &
  O'Brien 1997 / Kennedy et al. 2002) align colinearly across **20/21** positions
  (`9..86`, missing only $\beta 89$).
- Distinct qualifying `FLA-DRB` contact grooves: **51** (well above the 20-allele
  pre-condition).
- Functional 2-field IMGT `HLA-DRB` comparator panel (`HLA-DRB1`, `DRB3`, `DRB4`,
  `DRB5` with full 21/21 exon-2 coverage): **2,793** 2-field alleles collapsing to
  **920** unique 21-position grooves.

### 2. Asymmetric $\alpha_1$ vs $\beta_1$ groove finding (`data/fla-class2-transfer-gate-result.json`)

- **`FLA-DRA` $\alpha_1$ half-groove is highly conserved with human `HLA-DRA*01:01` at
  peptide-contacting sites:**
  - Across all **18** crystallographic `HLA-DR1` $\alpha$-chain groove-lining
    positions (`7, 9, 11, 22, 24, 31, 32, 43, 51, 53, 54, 55, 62, 65, 66, 69, 72,
    76`, Stern et al. 1994, PDB `1DLH`), feline `DRA*0101` (`18/18` covered),
    `DRA*0102` (`15/18` covered, 5'-partial), and `DRA*0103` (`18/18` covered) match
    `HLA-DRA*01:01` at **100.0% (`1.0000`, `IQEFFIFWFSFENVDNIR`, zero substitutions)**.
  - Across the **15** Karosiene et al. (2013) `NetMHCIIpan-3.0` $\alpha$-chain
    pseudosequence positions (`9, 11, 22, 24, 31, 52, 53, 58, 59, 61, 65, 66, 68, 72,
    73`), `DRA*0101` and `DRA*0103` match `14/15` (**`0.9333`**; `DRA*0102` matches
    `12/13 = 0.9231`), differing at only a single conservative P9-pocket $\alpha$-helix
    substitution **`Met73 -> Leu73` (`M73L`)** (out of 8 total $\alpha_1$ domain
    `1..84` substitutions: `N15K, Q18S, A37E, E71D, M73L, T74I, Y79N, I82N`; overall
    $\alpha_1$ domain identity `0.8947` on `DRA*0101`/`0103`).
- **`FLA-DRB` $\beta_1$ half-groove fails interpolation across every metric:**

| Metric | Distribution | $n$ | Min | P10 | Q1 | Median | Q3 | P90 | Max | Gate (`med(FLA) >= P10(HLA)`) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| **Identity** (primary) | $D_{\text{HLA-DRB}}$ (exact LOO, unique) | 920 | 0.8095 | **0.9524** | 0.9524 | 0.9524 | 0.9524 | 0.9524 | 0.9524 | — |
| **Identity** (primary) | $D_{\text{FLA-DRB}}$ (unique grooves → full HLA) | 51 | 0.4500 | 0.5500 | 0.5500 | **0.6000** | 0.6667 | 0.7000 | 0.7619 | **FAIL** |
| **Identity** (all qualifying) | $D_{\text{FLA-DRB}}$ (all 81 alleles → full HLA) | 81 | 0.4500 | 0.5500 | 0.5500 | **0.6000** | 0.6667 | 0.7000 | 0.7619 | **FAIL** |
| **BLOSUM62** (supplementary) | $D_{\text{HLA-DRB}}$ (exact LOO, unique) | 920 | 0.8226 | **0.9392** | 0.9536 | 0.9660 | 0.9719 | 0.9829 | 0.9924 | — |
| **BLOSUM62** (supplementary) | $D_{\text{FLA-DRB}}$ (unique grooves → full HLA) | 51 | 0.4103 | 0.4753 | 0.5405 | **0.5773** | 0.6217 | 0.6845 | 0.7257 | **FAIL** |

- **Magnitude of $\beta_1$ pocket divergence:** A median identity of **`0.6000`**
  (`12/20` co-covered positions) means the typical feline `FLA-DRB` $\beta_1$ domain
  differs from its *single closest human `HLA-DRB` allele* at **8 of 20–21
  peptide-contacting residues** spanning pockets P4, P6, P7, and P9. **0 of 51**
  unique `FLA-DRB` grooves enter the `HLA-DRB` IQR or reach `P10(D_HLA_DRB) = 0.9524`.
- **Non-gating sensitivity checks confirm the FAIL:**
  1. *Leave-one-2-digit-`HLA-DRB`-family-out* ($n = 920$): `P10 = 0.7619`,
     `median = 0.9048` vs `FLA-DRB` median `0.6000`. Only a single feline groove in
     the entire catalog (`FLA-DRB_002 -> HLA-DRB1*11:353`, `16/21 = 0.7619`) even
     touches the 10th percentile (`0.7619`) of cross-family human `HLA-DRB`
     generalization.
  2. *Exact 20-position matched comparison (`positions 9..86`, $n = 45$ unique
     20-mer `FLA-DRB` prefixes vs $n = 918$ `HLA-DRB` prefixes):* `median = 0.6000`
     (`max = 0.7500`) vs `P10(D_HLA_20) = 0.9500`, ruling out any 20-vs-21 coverage
     artifact.
  *(Note on `BoLA-DRB3`: public EBI/GitHub IPD-MHC flat-file endpoints for
  `BoLA_prot.fasta` returned HTTP 404 during automated retrieval; because the
  primary gate evaluates `FLA-DRB` against `HLA-DRB` and `NetMHCIIpan` includes only
  a handful of `BoLA-DRB3` alleles vs thousands of `HLA-DR` datapoints, this omitted
  non-gating check cannot alter the pre-registered FAIL verdict.)*

### 3. Consequence for Project 2 (per pre-registered rule)

1. **Pan-HLA Class II binding extrapolation is rejected:** Neither `NetMHCIIpan` nor
   `MixMHC2pred` is used to impute minimal feline Class II 9-mer binding cores.
2. **8-allele minimax `FLA-DRB` structural panel (`data/fla-class2-transfer-gate-result.json`):**
   Deterministic k-center selection compresses all 51 unique `FLA-DRB` grooves across
   lineages `DRB*01`–`DRB*05` (`DRB*0107`, `DRB*n04`, `DRB*040101`, `DRB*0306`,
   `DRB*020501`, `DRB*0509`, `DRB*0213`, `DRB*0218`) paired with monomorphic
   `FLA-DRA*0101` for future structure-based (`AlphaFold-Multimer`) or wet-lab
   peptide-binding characterization.
3. **Direct empirical use of IEDB feline Th1 regions:** In `scripts/feline_multipathogen_epitope_atlas.py`,
   the experimental FCoV and FIV 15–20mer PBMC T-cell regions from Satoh 2011, Takano
   2014, Dean 2004, and Flynn 1994/1995 are mapped **directly onto viral reference
   proteomes as measured feline T-cell immunogenic regions**, without extrapolated
   Class II core deconvolution.
