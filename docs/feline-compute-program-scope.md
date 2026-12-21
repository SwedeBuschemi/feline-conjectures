# Feline-health compute program — scope (2026-10-23)

**Status: `v1.3.0` DELIVERED ACROSS PROJECTS 1 (`v0`–`v3d`, `1b`–`1g`), PROJECT 2 (`v0`–`v4`), AND ZERO-BACKEND EXPLORER (`25` CONJECTURES `FC-01`–`FC-25`, `187` VERIFIED COMPOUNDS, `1,015` VIRAL ANTIGEN RECORDS; updated 2026-12-20; v2 milestone logged 2026-11-27; scoped 2026-10-23).** See [`README.md`](../README.md) and [`docs/feline-conjectures-catalog.md`](feline-conjectures-catalog.md) for the complete `v1.3.0` release ledger; original `v0`–`v2` scoping history is preserved below. Pivot from the
AIM molecular-engineering thread (now parked — lab-blocked; see
`docs/md-glycan-wedge-plan.md` GATE FAIL and the feline-SRCR3 literature note)
toward foundational, reusable, **lab-independent** compute resources for feline
health.
- **Project 1 v0 + v1 + v2 complete (2026-11-27):**
  - *v0:* `docs/project1-feline-pharmacology-v0.md`, `scripts/feline_metabolic_classifier.py`,
    `scripts/feline_pbpk_scaffold.py`, `data/feline-tox-classifier-results.json`, and
    `data/feline-pbpk-validation.json` (75 verified small-molecule structures).
  - *v1:* `docs/project1-ckd-pbpk-v1.md`, `scripts/feline_ckd_pbpk.py` ("Virtual CKD
    Cat" IRIS Stage 2–4 disease-state PBPK validated against Quimby 2011 mirtazapine &
    Quimby 2022 gabapentin feline CKD trials -> `data/feline-ckd-pbpk-projections.json`),
    and `scripts/feline_pharmacology_cli.py` + `data/feline-vet-otc-screening-panel.json`
    (unified CLI + 42 non-overlapping vet/OTC/oncology/longevity compounds ->
    `data/feline-vet-otc-screening-results.json`; 117 verified structures).
  - *v2:* `docs/project1-v2-omics-and-adme-genomics.md`,
    `scripts/feline_ckd_omics_integration.py` + `data/feline-ckd-omics-transporter-atlas.json`
    (integrating Summers et al. Dec 2025 `GSE303653` + `MOESM3` cortex/medulla RNA-seq,
    TMT6plex proteomics, and serum metabolomics + Li & Summers 2024 `PMC11723653`:
    discovering feline renal `OAT3`/`SLC22A8` silence, `MATE2` >> `MATE1` inversion,
    opposing `OCT2` `1.48x` upregulation vs `OAT1` loss, charge-selective PBPK
    re-simulations, and 16-compound CKD pathway × feline ADMET co-triage closing the
    gem-dimethyl fibrate `R-C(CH3)2-COOH` `UGT2B31` chemotype gap), and
    `scripts/feline_adme_genomic_scan.py` + `data/feline-adme-genomic-ortholog-map.json`
    (13-family `Fca126` vs human/dog ADME census + 16 active-site alignments: resolving
    the feline glycine-conjugation paradox to absent upstream `ACSM1/2A/2B` upstream of
    intact `GLYAT`, quantifying `AOX2` vs `AOX1P/3P/4P` inversion, and **falsifying**
    *DPYD* coding loss [`93.17%` identity, `9/9` active sites conserved] as the cause of
    feline 5-fluorouracil neurotoxicity).
- **Project 2 v0 + v1 + v2 complete with BOTH Class I and Class II Transfer Gate FAILs strictly honored (2026-11-25 – 2026-11-27):**
  - *v0:* Pan-HLA Class I transfer FAILED its pre-registered gate (`median(D_FLA) = 0.6618 < P10(D_HLA) = 0.9706`;
    `docs/fla-transfer-gate.md`, `data/fla-transfer-gate-result.json`), pivoting to an
    empirically anchored 3-crystal-motif FCoV map and 10-allele classical FLA-I minimax
    panel (`docs/project2-immunoinformatics-v0.md`, `scripts/fla_groove_and_fcov_map.py`).
  - *v1:* Pre-registered pan-HLA Class II (`DRA/DRB`) transfer gate ALSO FAILED
    (`median(D_FLA_DRB) = 0.6000 < P10(D_HLA_DRB) = 0.9524` despite `18/18` = 100%
    Stern-groove and `14/15` = 93.33% `NetMHCIIpan-3.0` [`M73L`] `FLA-DRA` $\alpha_1$
    conservation; `docs/fla-class2-transfer-gate.md`,
    `scripts/fla_class2_pseudoseq_and_gate.py`, `data/fla-class2-transfer-gate-result.json`).
    Delivered 8-allele `FLA-DRB` minimax panel + strictly non-extrapolated 4-pathogen
    (`FCoV`, `FeLV`, `FIV`, `FCV`; 7 proteins, 416 multi-strain conserved candidates,
    61 dual-evidence IEDB feline T-cell region overlaps) conserved epitope & Shannon
    escape-entropy atlas (`docs/project2-multipathogen-atlas-v1.md`,
    `scripts/feline_multipathogen_epitope_atlas.py`,
    `data/feline-multipathogen-epitope-atlas.json`, `data/iedb-feline-tcell-peptides.json`).
  - *v2:* `docs/project2-v2-fcov23-and-fla-population.md` and
    `scripts/feline_v2_fcov23_and_fla_pop.py`:
    - `data/fcov23-and-field-epitope-survival.json`: audited `20` `FCoV-23` Cyprus
      outbreak clinical genomes (`PQ133176`–`PQ133195`; `19` Domain-0-deleted S-shorts),
      identifying complete S1/Domain-0 candidate wipeout alongside `20/20` S2/N survival
      (`YVALQTDVL`, `QVDRLITGR`, `LVANGNAAK`) and a three-way S2 fusion-peptide switch
      (`RSAVEDLLF` / `GSAIEDLLF` / `RSAIEDLLF`) preserving `FLAI-K*00701` anchors;
      expanded all 7 viral targets to **`367` field sequences** (`FIV_envelope` `1 -> 51`
      full-length, `FeLV_gag` `2 -> 9`); and quantitatively audited published ungated
      2023–2026 feline vaccine papers (Chawla 2023 `0/11` matching `FLAI-E*01801` P9
      anchor; Buonocore 2024 `NetMHCpan` `>80% Pro@P2` artifact on `FLA-K`; Michalka
      Mar 2026 `DLA-88`/`HLA-DRB1` surrogate failure).
    - `data/fla-population-frequency-coverage.json`: integrated Holmes 2013 (`PMC3777221`,
      `n = 12` typed cats + 8-organ RT-PCR) and Okano 2020 (`PMC7375346`, `n = 25` cats
      NGS cDNA), demonstrating **`58.3%` (`7/12`)** diploid per-cat phenotypic carrier
      coverage (`10x` higher than `5.85%` unweighted allele fraction), a `78.3x`
      classical vs non-classical expression hierarchy, parenchymal `FLAI-K*00401`
      silence, and a 3-allele wet-lab crystal priority ranking (`K*00302`, `K*00501`,
      `H*00601`) lifting carrier coverage to **`91.7%` (`11/12`)**.

## The decision

- **Do now:** Project 1 (feline pharmacology / drug-tox modeling) and Project 2
  (feline immunoinformatics for vaccines).
- **Hold:** Project 3 (early-detection / clinical-progression ML) until 1 and 2
  show traction — then approach Summers / WSU et al. about **getting or sharing
  feline clinical data to train on**. The v0 resources from 1 and 2 are the
  "traction" that makes that outreach concrete rather than hand-wavy.
- **Execution model:** start on **Opus 5.5** (Jonathan's call). Implementation
  tasks delegate to fresh Fable seats per the standing workflow; Opus drives
  reasoning/design. This doc is the planning runway, authored on Opus 4.8.

## Guiding principle

With compute and **no wet lab**, the highest-ROI work is building durable,
feline-specific resources that multiply the value of whatever limited wet-lab
exists. The feline field's bottleneck is feline-specific *data and tools*, not
human/mouse knowledge. Both projects below are chosen because they (a) are
feline-specific where human/mouse models actively mislead, (b) start from public
data + ML/structure, and (c) hit a validation ceiling that defines exactly where
a wet-lab partner is needed — the bridge to Project 3.

---

## Project 1 — Feline pharmacology / drug-tox modeling

**Objective.** A feline-specific ADMET/PK resource that flags drug-toxicity risk
and informs safe dosing, for the cases where human/mouse models mislead.

**Why feline-specific (the real hook).** Cats are metabolic outliers:
deficient glucuronidation (the *UGT1A6* pseudogene + reduced UGT1A/2B complement),
absent N-acetyltransferase, and a distinct CYP450 complement. This is *why*
acetaminophen, aspirin, and others are toxic to cats at doses other species
tolerate. Human/dog ADMET predictions are not just imprecise here — they can be
directionally wrong. A feline-aware model de-risks **every** repurposing and
dosing decision downstream (SGLT2i, geroprotectors, etc.).

**Data that exists (public).** Scattered published feline PK studies; curated
feline toxic-drug lists (veterinary pharmacology texts, ASPCA APCC literature);
the annotated *Felis catus* genome (enzyme pseudogene status); comparative CYP/UGT
substrate data; ChEMBL/DrugBank chemical structures.

**Buildable solo (v0 → v1).**
1. A structured, cited **feline drug-metabolism/toxicity knowledge base**
   (compound → feline-relevant enzyme pathway → known tox/PK outcome).
2. A **classifier** flagging "high feline-tox risk due to glucuronidation
   dependence" (and other feline-deficient pathways) from chemical descriptors,
   validated against the known toxic-drug list as ground truth.
3. A **feline PBPK scaffold** parameterized with feline physiology for first-pass
   dosing estimates.

**First deliverable.** The cited dataset + the glucuronidation-risk classifier,
reporting measured accuracy against the known-toxic list. Immediately useful to
the repurposing threads.

**Validation ceiling / partner.** Experimental feline microsome/hepatocyte
metabolism assays. Natural partner: **WSU Program of Individualized Medicine
(Mealey / Court / Villarino)** — a feline pharmacogenomics group, and also the
authors of the JVIM 2025 feline-AIM-variant paper.

---

## Project 2 — Feline immunoinformatics for vaccines

**Objective.** Feline MHC (FLA) epitope-prediction tooling to support vaccine
design against feline pathogens. This is **defensive veterinary vaccine design**
against animal pathogens — no human pathogen, no enhancement of any agent.

**Why feline-specific.** Mature human HLA predictors (NetMHCpan et al.) don't
cover feline FLA alleles, and feline MHC class I/II allele + epitope data are
sparse. The tooling essentially doesn't exist as a usable resource.

**Target to start with.** **FIP / feline coronavirus (FCoV).** High interest:
antivirals (GS-441524) turned acute FIP from a death sentence into a treatable
disease, but there is still no good vaccine. Spike and nucleocapsid are the
natural first proteomes to map. (FeLV, FIV, calicivirus as later targets.)

**Data that exists (public).** FLA allele sequences (IPD-MHC + literature);
feline pathogen proteomes (FCoV/FeLV/FIV genomes, all public); limited
experimental feline epitope data; AlphaFold for FLA structure modeling.

**Buildable solo (v0 → v1).**
1. Compile the **FLA allele set** and model structures (AlphaFold).
2. A **peptide–FLA binding predictor** — structure-based (docking/energy) and/or
   transfer-learned from pan-HLA models adapted to FLA.
3. A **ranked epitope map** across a target proteome (start: FCoV spike +
   nucleocapsid), with honest confidence/validation caveats.

**First deliverable.** A v0 FLA-binding predictor + a ranked FCoV epitope map,
stated with its validation limits.

**Validation ceiling / partner.** Experimental MHC-binding assays and
immunogenicity testing in cats — an immunology/vaccinology lab.

---

## Cross-cutting

- Both are "foundational reusable resource" builds; both have a clean v0 from
  public data; both reach a wet-lab validation ceiling. Hitting a demonstrable v0
  on each **is** the traction gate for Project 3 and for approaching Summers/WSU
  about shared feline data.
- Standing rules still apply: compute quantitative claims (script + selftest +
  Fable review before relaying a number as actionable); never flatter a result;
  record decisions in place with dated markers; explicit-path commits.
- **Honest caveat carried from the AIM thread:** compute here generates and
  prioritizes; it does not validate. The deliverables are prioritization tools and
  candidate maps, not conclusions — say so plainly in every output.
