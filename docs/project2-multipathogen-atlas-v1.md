# Project 2 — Feline Immunoinformatics for Vaccines: v1 Multi-Pathogen & Class II Summary (2026-11-26)

**Status: v1 COMPLETE (with pre-registered Class II Transfer Gate FAIL honored +
4-Pathogen Conserved Epitope & Escape-Entropy Atlas delivered).** Defensive veterinary
vaccine bioinformatics resource covering domestic cat (*Felis catus*) MHC Class I & II
(`FLA`) and four major feline viral pathogens (`FCoV`, `FeLV`, `FIV`, `FCV`). Zero
pan-HLA extrapolation (`NetMHCpan` / `MHCflurry` / `NetMHCIIpan` / `MixMHC2pred`) is
used anywhere in this pipeline.

---

## 1. Track v1a — Pre-Registered FLA Class II (`DRA/DRB`) Gate (`docs/fla-class2-transfer-gate.md`)

Following the Class I pan-HLA transfer gate FAIL (`docs/fla-transfer-gate.md`),
`docs/fla-class2-transfer-gate.md` pre-registered an independent sequence-space
interpolation test for feline MHC Class II (`FLA-DRA` + `FLA-DRB`; cats lack *DQ*
entirely) at the 21 polymorphic $\beta_1$ peptide-contact positions of Nielsen et al.
(2008, *PLoS Comput Biol* 4:e1000107), evaluated alongside both the 18 crystallographic
$\alpha_1$ groove positions of Stern et al. (1994, PDB `1DLH`) and the 15 `NetMHCIIpan-3.0`
$\alpha$-chain positions of Karosiene et al. (2013) by
`scripts/fla_class2_pseudoseq_and_gate.py` (`--selftest` 7/7;
`data/fla-class2-pseudosequences.json`, `data/fla-class2-transfer-gate-result.json`):

1. **Asymmetric Class II groove evolution discovered:**
   - **Conserved $\alpha_1$ wall (`FLA-DRA`):** All three cataloged feline `FLA-DRA`
     alleles (`DRA*0101` `18/18`, `DRA*0102` `15/18`, `DRA*0103` `18/18`) are
     **100.0% (`1.0000`) identical** to human `HLA-DRA*01:01` (`IQEFFIFWFSFENVDNIR`)
     across the 18 Stern et al. (1994) crystallographic groove positions, and
     **`14/15` (`0.9333`)** identical (`12/13 = 0.9231` on 5'-partial `DRA*0102`)
     across the 15 Karosiene et al. (2013) `NetMHCIIpan-3.0` $\alpha$-chain positions,
     differing only by a single conservative P9-pocket substitution **`Met73 -> Leu73`
     (`M73L`)** ($\alpha_1$ domain identity `0.8947` on full-length `DRA*0101`/`0103`).
   - **Divergent $\beta_1$ pockets (`FLA-DRB` — GATE FAIL):** All **81 / 81**
     cataloged `FLA-DRB` alleles clear $\ge 19/21$ contact coverage (**14** at 21/21,
     **67** exon-2 sequences at 20/21 ungapped across `9..86`), forming **51** unique
     grooves vs **920** unique `HLA-DRB` grooves (`2,793` 2-field functional alleles).
     `median(D_FLA_DRB) = 0.6000` (`max = 0.7619`) falls **35.24 percentage points**
     below `P10(D_HLA_DRB) = 0.9524` (**FAIL**; BLOSUM62 `0.5773 < 0.9392` **FAIL**;
     **0/51** grooves in `HLA-DRB` IQR; leave-one-2-digit-`HLA-DRB`-family-out
     `P10 = 0.7619`, `median = 0.9048`; exact 20-position matched check `0.6000` vs
     `0.9500`).
2. **8-allele minimax `FLA-DRB` panel selected:** `DRB*0107`, `DRB*n04`, `DRB*040101`,
   `DRB*0306`, `DRB*020501`, `DRB*0509`, `DRB*0213`, and `DRB*0218` (paired with
   monomorphic `FLA-DRA*0101`) span all 5 feline `DRB` lineages (`*01`–`*05`) for
   future structure-based heterodimer modeling and wet-lab peptide binding.

---

## 2. Track v1b — Multi-Pathogen Conserved Epitope & Escape-Entropy Atlas (`scripts/feline_multipathogen_epitope_atlas.py`)

`scripts/feline_multipathogen_epitope_atlas.py` (`--selftest` 11/11) scans all **7**
core/structural vaccine target proteomes across **4** feline viruses in
`data/feline-pathogen-proteome-catalog.json`, combining:
- Semi-global alignment onto full-length reference proteomes with **majority-offset
  homolog anchoring** (co-localizing indel-boundary homologs such as Type I
  `RSAVEDLLF` and Type II `GSAIEDLLF` at exact `FCoV_spike` pos `961`) and
  **span-corrected multi-strain conservation (`strains_covering_window >= 2`
  required)** so single-sequence regions outside partial fragments (`132` motif hits in
  `FIV_envelope`, `3` in `FeLV_gag`) are excluded rather than inflating zero-entropy
  counts,
- Per-residue and 9-mer window **Shannon entropy** ($H = -\sum p_a \log_2 p_a$ bits)
  computed strictly across multi-strain covered columns (`>=2` aligned strains),
- Strict filtering by the **3 experimentally solved feline MHC-I crystal/elution
  motifs** (`FLAI-E*01801` [Liang 2018, `5XMF`], `FLAI-E*00301` [Qiao 2025, `7XQU`],
  `FLAI-K*00701` [Qiao 2025, `7XQS`/`7XQT`]), and
- Direct cross-annotation against all **306** experimental *Felis catus* IEDB T-cell
  records distilled in `data/iedb-feline-tcell-peptides.json` (**211** unique peptides;
  **73** positive in cat responder cells after non-vacuously excluding mouse-MHC-only
  `"mouse"`/`H-2` records; **44/169** positive in the Satoh 2011 + Takano 2014 FCoV
  Th1 20-mer screens).

### Summary across all 7 feline viral vaccine targets (`data/feline-multipathogen-epitope-atlas.json`)

| Target (`Virus_Protein`) | Reference (`Length` / Multi-Strain Pos) | Full-Length / Total Entries | Multi-Strain Mean Entropy (bits) | Multi-Strain `H = 0` Fraction | Mapped IEDB Cat-Positive Regions | Conserved FLA-Motif 9-mers ($\ge 2$ str) | `H = 0` Conserved 9-mers | Conserved $\ge 3$ Strains | **Dual-Evidence 9-mers** (FLA Motif + IEDB Cat Region) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `FCoV_spike` | `YP_004070194` (1,452 / 1,400 aa) | 4 / 4 | 0.5209 | 0.4700 | 16 | 135 | 6 | 135 | **36** |
| `FCoV_nucleocapsid` | `YP_004070199` (377 / 377 aa) | 4 / 4 | 0.0987 | 0.8966 | 8 | 37 | 24 | 37 | **14** |
| `FeLV_envelope` | `P11261` (662 / 640 aa) | 3 / 3 | 0.1838 | 0.8172 | 0 | 62 | 62 | 62 | 0 *(0 IEDB)* |
| `FeLV_gag` | `P10262` (506 / 459 aa) | 2 / 4 | 0.1191 | 0.8824 | 0 | 59 | 57 | 0 *(2/2 full)* | 0 *(0 IEDB)* |
| `FIV_envelope` | `NP_040976` (856 / 211 aa) | 1 / 4 | 0.3058 | 0.6967 | 8 | 7 | 1 | 7 | **1** |
| `FIV_gag` | `NP_040972` (450 / 450 aa) | 3 / 4 | 0.0474 | 0.9467 | 9 | 53 | 46 | 53 | **10** |
| `FCV_capsid` | `NP_783197` (668 / 668 aa) | 4 / 4 | 0.2004 | 0.8054 | 0 | 63 | 36 | 61 | 0 *(0 IEDB)* |
| **Total (7 targets)** | — | **21 / 27** | — | — | **41** | **416** | **232** | **355** | **61** |

### Key cross-pathogen findings & positive-control verification

1. **100% recovery & exact structural co-registration of all crystallized viral FLA peptides:**
   - **`RMANVSTGR`** (`FIV_gag` pos 40, `3/3` covering strains, `H = 0.0000` bits,
     `FLAI-E*01801` PDB `5XMF`).
   - **`FLEQIDAYK`** (`FCoV_nucleocapsid` pos 318, `4/4` strains, `H = 0.0000` bits,
     dual `FLAI-E*01801` + `FLAI-E*00301` PDB `7XQU`) — **and independently overlaps a
     positive feline PBMC IFN-$\gamma$ 20-mer from Satoh et al. (2011, PMID 21216312)**,
     providing convergent experimental PBMC + X-ray crystallographic support.
   - **`RSAVEDLLF`** (Type I FCoV `3/4` strains, `FLAI-K*00701` PDB `7XQT`) and its
     Type II homolog **`GSAIEDLLF`** (`1/4` RefSeq) both co-localized at exact
     `FCoV_spike` **`pos 961`** (`H = 0.0901` bits).
2. **61 "Dual-Evidence" FCoV & FIV candidates prioritized first for wet-lab testing:**
   - *FCoV Spike (`36` dual-evidence):* led by pan-serotype `4/4` zero-entropy S2
     heptad-repeat peptide **`YVALQTDVL`** (`pos 1052`, `FLAI-E*00301`, inside Satoh
     2011 Th1 region) and Type-I-conserved `3/4` dual-motif **`LVDLEWLNR`** (`pos 1377`,
     `FLAI-E*01801` + `FLAI-E*00301`) and **`NQKILANAF`** (`pos 1063`, `FLAI-K*00701`).
   - *FCoV Nucleocapsid (`14` dual-evidence):* led by **`FLEQIDAYK`** (`pos 318`,
     `4/4`, `H = 0.0000`), **`SANFGDSDL`** (`pos 252`, `4/4`, `H = 0.0000`),
     **`ANFGDSDLV`** (`pos 253`, `4/4`, `H = 0.0000`), and **`KTSQFLEQI`** (`pos 314`,
     `4/4`, `H = 0.0000`).
   - *FIV Gag (`10` dual-evidence) & FIV Env (`1` multi-strain dual-evidence):* led by
     `4/4` zero-entropy dual-motif Gag p24 candidates **`ALGKLAAIK`** (`pos 263`),
     **`AAIKAKSPR`** (`pos 268`), and **`TAEVKLYLK`** (`pos 305`) inside Dean et al.
     (2004) ELISPOT-positive 15-mers, plus `4/4` zero-entropy Env V3/C3 peptide
     **`GAWIEFGCH`** (`pos 438`, `FLAI-E*00301`).
3. **De novo conserved candidates for unmapped FeLV & FCV:** Because IEDB contains
   **zero** feline T-cell epitope records for `FeLV` or `FCV` (despite Flynn et al.
   2000 proving CTL-mediated vaccine protection against FeLV), the atlas surfaces:
   - *FeLV-A/B/C Env (`3/3` full-length strains, `H = 0.0000`):* dual-motif candidates
     **`CVLIELWPR`** (`pos 436`), **`AAGVGTGTK`** (`pos 485`), **`YADHTGLVR`**
     (`pos 561`), and **`GLVRDNMAK`** (`pos 566`).
   - *FeLV Gag (`2/2` full-length strains, `H = 0.0000`):* dual-motif candidates
     **`TLDHWSEVR`** (`pos 12`) and **`QVPYITTWR`** (`pos 79`; note `strains_covering_window = 2`
     outside the two short 44/69-aa GenBank fragments).
   - *FCV VP1 capsid (`4/4` full-length strains, `H = 0.0000`):* dual-motif candidate
     **`KIRLASNIR`** (`pos 654`, `FLAI-E*01801` + `FLAI-E*00301`) alongside single-motif
     `4/4` candidates **`SVDSEWEAF`** (`pos 161`, `FLAI-E*00301`) and **`SEWEAFFSF`**
     (`pos 164`, `FLAI-K*00701`).

---

## 3. Honest caveats & validation ceiling

1. **Prioritization atlas, not validated vaccine antigens:** Motif compatibility on
   3 crystal-solved FLA-I alleles (`24/410 = 5.9%` exact B+F pocket coverage across
   full-length cataloged FLA-I alleles) + viral conservation + overlap with 15–20mer
   PBMC regions generates high-prior experimental hypotheses; it does **not** prove
   quantitative $K_d$, endogenous proteasomal/TAP processing, or protective efficacy
   (cf. Flynn et al. 1997, where an immunogenic FIV peptide failed to protect against
   challenge).
2. **Partial-fragment coverage limits in FIV Env & FeLV Gag:** Requiring
   `strains_covering_window >= 2` excluded `132` single-sequence motif hits in
   `FIV_envelope` (outside the 211-aa V3–V5 multi-strain region) and `3` in
   `FeLV_gag`; expanding full-length field genome alignments for `FIV_envelope` and
   `FeLV_gag` is a clean future data enrichment step.
