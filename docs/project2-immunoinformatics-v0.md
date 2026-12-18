# Project 2 — Feline Immunoinformatics for Vaccines: v0 Summary (2026-11-25)

**Status: v0 COMPLETE (with pre-registered Transfer Gate FAIL honored).** Defensive
veterinary vaccine bioinformatics resource for domestic cat (*Felis catus*) MHC
class I (FLA). Zero pan-HLA extrapolation used.

## 1. Headline outcome: Pan-HLA transfer gate FAILED (`docs/fla-transfer-gate.md`)

Before building any sequence-based peptide–FLA predictor, `docs/fla-transfer-gate.md`
pre-registered a quantitative test of whether feline FLA class I pseudosequences
(34 NetMHCpan peptide-contact positions) fall inside the human HLA interpolation
manifold (`median(D_FLA) >= P10(D_HLA)`).

- **Coverage cleared:** 411 of 432 non-pseudogene FLA class I alleles clear $\ge 90\%$
  contact-position coverage (410 at full 34/34), collapsing to **108 unique 34-aa
  grooves** (104 classical `FLA-E/H/K` grooves).
- **Gate verdict — FAIL:**
  - **Identity (primary):** `median(D_FLA) = 0.6618` (~22.5/34 residues) vs
    `P10(D_HLA) = 0.9706` (33/34). **0 of 108** unique FLA grooves reach `P10(D_HLA)`
    or enter the HLA IQR. Even the closest FLA–HLA pairs in the entire catalog top
    out at **27/34 (`0.7941`)**.
  - **BLOSUM62 (supplementary):** `median(D_FLA) = 0.6633` vs `P10(D_HLA) = 0.9514`
    (**FAIL**).
  - **Non-gating sensitivity checks (`data/fla-transfer-gate-result.json`):** Even
    after removing IMGT 4-digit clinical subtype density via leave-one-2-digit-HLA-group-out
    (`P10 = 0.8529`) or evaluating directly against the 127-allele MHCflurry training
    set (`P10 = 0.8235`), **not a single FLA allele reaches the 10th percentile of
    the training distribution (`max = 0.7941`)**. Across the 13,008-row (`12,997`
    distinct allele keys; `4,143` unique grooves) multi-species NetMHCpan panel,
    FLA grooves match cattle `BoLA` (56/108) more often than human `HLA` (28/108).

**Decision:** Per the pre-registered rule, pan-HLA transfer tools (NetMHCpan,
MHCflurry) are **not** used to generate an FLA epitope map. Emitting extrapolated
IC50 rankings would produce confident-looking, unfounded predictions.

---

## 2. What v0 delivers without pan-HLA extrapolation (`scripts/fla_groove_and_fcov_map.py`)

### A. Closure of the 2025 experimental FLA motif gap (`data/feline-epitope-literature.json`)

Incorporating **Qiao et al. (2025, *J Immunol* 214:115–129, PMID 40073263)** alongside
**Liang et al. (2018, *J Virol* 92:e01631-17, PMID 29263258)** triples the number of
experimentally solved feline MHC-I alleles with crystal structures and empirical
anchor motifs:

| Allele | PDB IDs | Crystallized Viral Peptide(s) | Empirical P2 (B-pocket) | Empirical P$\Omega$ (F-pocket) | Other Restrictions |
| --- | --- | --- | --- | --- | --- |
| `FLAI-E*01801` | `5XMF`, `5XMM` | FIV Gag `RMANVSTGR` | `M, T, A, V, I, L, S` | `R, K` | `P1 != D` (Glu63 + Trp167) |
| `FLAI-E*00301` | `7XQU` | FCoV N `FLEQIDAYK` | `P, L, V, I, A` | `K, R, H, I, F, L` | — |
| `FLAI-K*00701` | `7XQS`, `7XQT` | SARS-CoV-2 `RSFIEDLLF`; FCoV S `RSAVEDLLF` | `S, N, E, T, Q` (hydrophilic) | `L, I, V, F, W` (hydrophobic; Val116) | — |

### B. FLA groove pocket diversity & 10-allele representative panel (`data/fla-groove-supertypes.json`)

1. **Cross-locus groove sharing discovered:** Although `FLA-H` has zero named crystal
   structures in the PDB, **13 cataloged `FLA-H*011/*014` alleles share an exact
   34/34 identical peptide-binding groove with `FLAI-K*00701`** (`YHSMYEENADNNFVNTVYLRYSVYTWAVENYTWY`),
   reflecting interlocus gene conversion. In total, **24/410 full-coverage FLA
   alleles (5.9%)** share exact B+F primary anchor pockets with the 3 solved structures.
2. **Nomenclature trap flagged:** Holmes/Liang `FLAI-E*01801` (`5XMF`) and Hess
   4-field `FLA-E*018:01:01:01` share only **26/34 (`0.7647`)** contact residues,
   differing at 8 groove positions (`R62->Q62`, `K66->N66`, `V67->E67`, `T70->N70`,
   `L81->M81`, `N114->S114`, `E152->V152`, `W156->L156` across A, B, C, D, E, and F
   pockets, while retaining `E63` and `W167`). Because cats lack an IPD-MHC
   nomenclature committee, motifs must **never** be transferred by allele-number
   prefix without sequence verification.
3. **10-allele classical minimax panel (`FLA-E/H/K`):** Deterministic greedy k-center
   selection seeded with the 3 solved alleles (`FLAI-E*01801`, `FLAI-E*00301`,
   `FLAI-K*00701`) plus 7 maximally distant grooves (`FLA-E*037:01:01:03`,
   `FLAI-H*00501`, `FLAI-E*01601`, `FLA-E*040:01:01:01`, `FLA-K*010:01:01:01`,
   `FLAI-E*01301`, `FLA-E*055:01:01:01`) raises median classical-groove identity
   to the nearest panel member to **0.8235** (worst-case floor **0.6765**, 36/104
   grooves $\ge 85\%$ identical). This compresses 516 GenBank records into a
   tractable 10-allele panel for future AlphaFold/Rosetta modeling or wet-lab
   peptide-elution experiments.

### C. Empirically anchored FCoV Spike & Nucleocapsid candidate map (`data/fcov-conserved-epitope-candidates.json`)

Scanning the 4 cataloged FCoV/FIPV Nucleocapsid and 4 Spike sequences strictly
against the 3 experimental FLA motifs (`>=3/4` strain conservation):

- **Positive-control recovery verified (`--selftest` 12/12):**
  - **`FLEQIDAYK`** (Nucleocapsid pos 318 in RefSeq `YP_004070199`; PDB `7XQU` on
    `FLAI-E*00301`): **4/4 (100%) conserved** across Type I and Type II FCoV/FIPV,
    compatible with both `FLAI-E*00301` and `FLAI-E*01801`.
  - **`RSAVEDLLF`** (Spike S2 fusion peptide; PDB `7XQT` on `FLAI-K*00701`):
    **3/3 conserved across Type I FCoV/FIPV isolates** (which cause ~80–95% of field
    infections), while Type II FIPV RefSeq `YP_004070194` (CCoV-recombined Spike)
    carries **`GSAIEDLLF`** at pos 961 — preserving `FLAI-K*00701`'s `P2=S` and `P9=F`
    anchors across both serotypes.
- **Candidate totals (`>=3/4` strain conservation):** **37** conserved Nucleocapsid
  9-mers (**24** at 4/4 strain conservation — including dual-motif candidates
  `HADAKFKDK`, `KLGVTDKQR`, and `FLEQIDAYK` — plus **13** at 3/4 conservation) and
  **144** conserved Spike 9-mers (**6** pan-serotype at 4/4 conservation plus **138**
  Type-I-conserved at 3/4 conservation) match at least one solved FLA motif.

## 3. Honest caveats & validation ceiling

- **Prioritization filter, not a binding predictor:** Anchor-motif compatibility is a
  necessary structural filter, not a quantitative affinity ($K_d$ / $\text{IC}_{50}$)
  prediction, and applies strictly to the 3 solved alleles and their 24 B+F-identical
  sister alleles (**5.9%** of full-length cataloged alleles; **94.1%** of cataloged
  alleles remain uncharacterized).
- **No feline allele-frequency data:** Population coverage in domestic cats cannot be
  computed until large-scale NGS/PacBio FLA typing cohorts are published.
- **Wet-lab bridge:** Refolding / thermal-shift assays + MS eluted-ligand profiling
  on the remaining 7 alleles of the 10-allele panel (`FLAI-H*00501` first, as `FLA-H`
  has zero solved structures) is the highest-leverage experimental next step.
