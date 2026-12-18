# GATE — is pan-HLA transfer to FLA defensible? (pre-registered 2026-10-22; **FAIL 2026-11-25**)

**Status: EVALUATED — GATE FAIL (2026-11-25).** Pre-registered thresholds fixed on
2026-10-22 before any numbers were computed (`ec2bdae`). Evaluated by
`scripts/fla_transfer_gate.py` -> `data/fla-transfer-gate-result.json`. Standing
rule honored: thresholds untouched, FAIL recorded in place.

## Why this gate exists

`docs/feline-compute-program-scope.md` Project 2 deliverable #3 is "a ranked
epitope map across a target proteome". That deliverable sits on top of
deliverable #2, a peptide–FLA binding predictor. There is essentially **no
experimental feline peptide-MHC binding data** to train such a predictor on.
The only route to a v0 is therefore transfer from pan-specific human models
(NetMHCpan and relatives).

Pan-specific models do not look up an allele by name; they encode it as a
**pseudosequence** — the residues at the fixed set of positions in the class I
alpha-1/alpha-2 domains that contact the bound peptide (34 positions for class I,
per Nielsen et al. 2007). The model learned a mapping from
(peptide, pseudosequence) → binding. It generalizes to an allele it never saw
**by interpolating within the region of pseudosequence space the training
alleles span.**

NetMHCpan-4.1 will accept an arbitrary user-supplied MHC sequence. It will
return numbers for FLA without complaint. That is a mechanical fact and it
proves nothing. The question this gate answers is whether those numbers are
interpolation or extrapolation.

**If FLA pseudosequences lie inside the HLA training distribution**, transfer is
interpolation — the same operation the model already does for unseen HLA
alleles, which is validated behaviour. Defensible as a v0.

**If FLA pseudosequences lie systematically outside it**, the model is being
asked about a region of sequence space it has no evidence about. The outputs
would be confident-looking and unfounded, which is worse than no predictor,
because an epitope map built on them would look exactly like a real one.

## The measurement

Inputs: `data/fla-pseudosequences.json` (FLA class I, extracted at the
authoritative positions) and `data/hla-pseudosequence-reference.json` (HLA
comparator panel + the sourced position list).

For comparison to be meaningful it needs a **null distribution**, not a bare
cutoff. An absolute identity threshold would be arbitrary — I have no principled
basis for declaring "60% identity is enough". But the HLA panel supplies its own
yardstick:

1. **Within-HLA null.** For each HLA allele in the panel, leave it out and find
   its nearest neighbour among the remaining HLA alleles. Record the
   nearest-neighbour distance. This distribution is *the distance scale at which
   pan-HLA interpolation is known to work*, because generalizing across exactly
   these gaps is what the published method does successfully.
2. **FLA-to-HLA distance.** For each FLA allele with sufficient coverage, find
   its nearest neighbour in the full HLA panel and record that distance.
3. Compare distribution (2) against distribution (1).

Distance metrics — report **both**, because they can disagree and the
disagreement is informative:
- **Identity**: fraction of covered positions with an identical residue.
- **BLOSUM62 similarity**: scored over covered positions, normalized to self-score.
  This matters because a conservative substitution at a groove position may
  preserve binding chemistry where raw identity says "different".

Only positions covered in both sequences are compared, and the covered-position
count is reported alongside every distance. A distance computed over 17 of 34
positions is not the same claim as one computed over 34, and must never be
presented as if it were.

## Pre-registered thresholds

**Coverage pre-condition.** The distance analysis runs only on FLA alleles with
≥ 90% of the 34 positions covered (≥ 31/34). Alleles below that are reported as
coverage-limited and excluded from the gate decision. If **fewer than 20 distinct
FLA alleles** clear the coverage pre-condition, the gate returns
**INSUFFICIENT DATA** — not PASS or FAIL, because there isn't enough
sequence to evaluate. That itself is a Project 2 finding (FLA records too
fragmentary for this approach) and would be recorded as such.

### Distance gate (applied only if ≥ 20 FLA alleles clear coverage)

Let **D_HLA** = the distribution of within-HLA nearest-neighbour identity
distances (leave-one-out, identity metric), and let **D_FLA** = the
distribution of FLA-to-HLA nearest-neighbour identity distances.

- **PASS** if the median of D_FLA is ≥ the 10th percentile of D_HLA. In plain
  language: the typical FLA allele is at least as close to an HLA allele as the
  most distant pairs that pan-HLA models already handle successfully.
- **FAIL** if the median of D_FLA is < the 10th percentile of D_HLA.
- Report additionally: whether any individual FLA allele falls inside the
  interquartile range of D_HLA (strongest case for transfer), and whether the
  BLOSUM62-similarity metric tells a different story from raw identity (it may —
  that's why we compute both).

### What happens on each outcome

- **PASS**: proceed to deliverable #2 (adapt NetMHCpan or MHCflurry to FLA
  pseudosequences) with the caveat that transfer is interpolation-plausible but
  experimentally unvalidated. The v0 predictor carries that caveat permanently
  until wet-lab binding data arrive.
- **FAIL**: record in this document with a dated marker. Deliverable #2 is not
  buildable via transfer learning. Remaining options: (a) structure-based
  docking (slow, expensive, but doesn't need training data — FLA structures from
  AlphaFold + peptide docking); (b) de novo training on synthetic binding data
  from FLA-peptide molecular dynamics. Both are months of compute, not days.
  Report that honestly in the scope doc and reconsider whether Project 2 has a
  viable v0.
- **INSUFFICIENT DATA**: the FLA allele records are too fragmentary to extract
  enough pseudosequences. The path forward is to obtain full-length FLA cDNA
  sequences — which means a lab partner, not more compute. Report that in the
  scope doc as a hard blocker.

---

## Execution plan

1. Produce `data/hla-pseudosequence-reference.json` — the HLA position list +
   comparator panel. Source from MHCflurry's published allele-sequence data
   (verifiable provenance).
2. Produce `data/fla-pseudosequences.json` — extract FLA pseudosequences by
   aligning each FLA protein to HLA-A*02:01 and reading off the contact
   positions.
3. Run `scripts/fla_transfer_gate.py` — computes D_HLA and D_FLA, applies the
   thresholds above, and writes the result back into this document as a dated
   amendment.

All three steps are computable from public host-immune-receptor sequences with
no pathogen data involved.

---

## GATE RESULT: FAIL — pan-HLA transfer to FLA is extrapolation, not interpolation (2026-11-25)

**Verdict: FAIL (`median(D_FLA) = 0.6618 < P10(D_HLA) = 0.9706`).** Pan-HLA
sequence-based binding predictors (NetMHCpan, MHCflurry, MixMHCpred) cannot be
defensibly transferred to feline FLA class I alleles as a v0 predictor.

### 1. Coverage pre-condition (CLEARED)

- Cataloged FLA class I entries in `data/fla-pseudosequences.json` (after excluding
  84 pseudogenes): **432**
- Qualifying FLA alleles ($\ge 90\%$ of 34 positions covered, i.e. $\ge 31/34$):
  **411** (**410** at full 34/34 coverage, **1** at 31–33/34; **21** excluded for
  coverage $< 0.90$)
- Distinct qualifying FLA 34-position pseudosequences: **108** (way above the 20-allele minimum)
- Valid 34-position HLA alleles in `data/hla-pseudosequence-reference.json`:
  **10,481** (**3,593** unique 34-position pseudosequences)

### 2. Pre-registered distance comparison (`data/fla-transfer-gate-result.json`)

| Metric | Distribution | $n$ | Min | P10 | Q1 | Median | Q3 | P90 | Max | Gate (`med(FLA) >= P10(HLA)`) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| **Identity** (primary) | $D_{\text{HLA}}$ (exact LOO, unique) | 3,593 | 0.5882 | **0.9706** | 0.9706 | 0.9706 | 0.9706 | 0.9706 | 0.9706 | — |
| **Identity** (primary) | $D_{\text{FLA}}$ (unique grooves → full HLA) | 108 | 0.5000 | 0.5882 | 0.6176 | **0.6618** | 0.7059 | 0.7353 | 0.7941 | **FAIL** |
| **Identity** (all qualifying) | $D_{\text{FLA}}$ (all 411 alleles → full HLA) | 411 | 0.5000 | 0.5000 | 0.5882 | **0.6471** | 0.6765 | 0.7059 | 0.7941 | **FAIL** |
| **BLOSUM62** (supplementary) | $D_{\text{HLA}}$ (exact LOO, unique) | 3,593 | 0.5501 | **0.9514** | 0.9662 | 0.9733 | 0.9811 | 0.9848 | 0.9952 | — |
| **BLOSUM62** (supplementary) | $D_{\text{FLA}}$ (unique grooves → full HLA) | 108 | 0.5468 | 0.6127 | 0.6329 | **0.6633** | 0.7005 | 0.7339 | 0.7742 | **FAIL** |

- **Typical FLA groove gap:** A median identity of `0.6618` means the typical feline
  FLA binding groove differs from its *single closest human HLA neighbour* at
  **11 to 12 of the 34 peptide-contacting positions**.
- **Zero overlap with HLA interpolation core:** **0 of 108** unique FLA grooves fall
  within the HLA interquartile range (`[0.9706, 0.9706]`), and **0 of 108** reach
  `P10(D_HLA) = 0.9706`. Even the single closest FLA–HLA pairs in the entire
  repertoire (`FLAI-E*01801 -> HLA-A*34:01`, `FLA-K*012:01:01:01 -> HLA-A*31:123`,
  `FLA-K*020:01:01:01 -> HLA-A*68:04`) top out at **27/34 (`0.7941`)** — still 7
  contact substitutions away.
- **BLOSUM62 tells the exact same story:** Conservative-substitution scoring yields
  `median(D_FLA) = 0.6633` against `P10(D_HLA) = 0.9514` (**FAIL**). The divergence
  is chemical, not merely conservative residue swaps (consistent with Liang et al.
  2018 showing FLA-specific Glu63+Trp167 A-pocket occlusion and Qiao et al. 2025
  showing hydrophilic B-pocket preferences in `FLAI-K*00701`).
- **By FLA locus (all 411 qualifying alleles):**
  - Classical `FLA-K` ($n=56$, 25 unique grooves): median unique NN identity `0.7059`, max `0.7941`
  - Classical `FLA-E` ($n=124$, 59 unique grooves): median unique NN identity `0.6471`, max `0.7941`
  - Classical `FLA-H` ($n=90$, 22 unique grooves): median unique NN identity `0.6471`, max `0.7353`
  - Non-classical `FLA-L` ($n=64$, 2 unique grooves): median unique NN identity `0.6300`, max `0.6471`
  - Non-classical `FLA-J` ($n=77$, 3 unique grooves): median unique NN identity `0.5294`, max `0.5588`

### 3. Non-gating sensitivity checks — ruling out IMGT clinical-subtype density

Because IMGT/HLA contains thousands of single-SNP clinical subtypes (`A*02:01`,
`A*02:02`, …), within-HLA leave-one-out NN sits at 33/34 (`0.9706`). Three
explicitly non-gating checks confirm the FAIL is **not** an artifact of IMGT
subtype density:

1. **Leave-one-2-digit-HLA-family-out** (excluding all `HLA-A*02:*` when scoring
   `A*02:01`, etc., $n = 3,593$): `P10 = 0.8529`, `median = 0.9118` vs FLA median
   `0.6618` — FLA still sits ~19 percentage points (~6.5 contact residues) below
   cross-family HLA interpolation.
2. **Actual MHCflurry 127-allele pan-allele training panel** (`121` unique grooves
   spanning HLA + Mamu + SLA + DLA + H-2): `P10(D_train) = 0.8235`,
   `median(D_train) = 0.9412` vs `median(D_FLA -> train) = 0.6471` (`max = 0.7941`).
   **Even the single closest FLA allele in existence (`0.7941`) fails to reach the
   10th percentile (`0.8235`) of the actual training panel.**
3. **Multi-species NetMHCpan 13,008-row reference** (`12,997` distinct allele keys,
   `4,143` unique grooves across HLA, Mamu, BoLA, Patr, SLA, Eqca, DLA, H-2, Gogo):
   `median(D_FLA -> multispecies) = 0.7059` (`max = 0.7941`). Notably, 56 of 108
   unique FLA grooves find their nearest neighbour in cattle (`BoLA`), 8 in dog
   (`DLA`), 8 in macaque (`Mamu`), 4 in mouse (`H-2`), and 4 in swine (`SLA`) rather
   than human `HLA` (28), confirming systematic divergence from human MHC-I.

### 4. Consequence for Project 2 (per pre-registered rule)

- **Closed route:** Pan-HLA transfer learning (running NetMHCpan / MHCflurry on FLA
  sequences to emit ranked proteome-wide IC50 maps) is **rejected**. Doing so would
  generate confident-looking, scientifically unfounded numbers (consistent with
  Rossi et al. 2011 observing only a 1/8 = 12.5% hit rate when human-MHC tools were
  applied to FCoV nucleocapsid in cats).
- **What survives as an honest, zero-compute-waste v0 (`scripts/fla_groove_and_fcov_map.py`):**
  1. **Empirical FLA motif anchor map (`data/fcov-conserved-epitope-candidates.json`):**
     Three classical FLA alleles now have X-ray crystal structures + empirical
     peptide-binding motifs (`FLAI-E*01801` [Liang et al. 2018, PDB `5XMF`],
     `FLAI-E*00301` [Qiao et al. 2025, PDB `7XQU`], and `FLAI-K*00701` [Qiao et al.
     2025, PDB `7XQS`/`7XQT`]). Exact B+F pocket matching extends these 3 motifs to
     24/410 full-coverage alleles (5.9%, including 13 `FLA-H*011/*014` alleles that
     share a 34/34 identical groove with `FLAI-K*00701`). Conserved FCoV Spike and
     Nucleocapsid 9-mers are filtered strictly against these 3 empirical motifs,
     with explicit validation caveats.
  2. **10-allele minimax classical FLA structural panel (`data/fla-groove-supertypes.json`):**
     Reduces 410 full-coverage alleles (104 unique classical `FLA-E/H/K` grooves)
     to a 10-allele representative panel for future structure-based modeling
     (when compute priority allows) and wet-lab MHC refolding / peptide-elution
     collaborations.
