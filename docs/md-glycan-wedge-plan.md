# Phase 5 plan: molecular-dynamics test of the glycan wedge

**9 October 2026.** A written plan, not an executed run. Nothing here spends
money. Running it needs Jonathan's go-ahead and a cloud GPU budget (estimate in
the Compute section). This document exists so the first MD spend, if it happens,
is scoped and defensible rather than improvised.

## Why MD, and why now

AlphaFold3 cannot model N-linked glycans. The whole glycan-wedge idea is that a
bulky engineered sugar at the CD5L-IgM interface sterically pushes the two apart
and frees CD5L. AF3 Phases 1-4 could only ever test the amino-acid substitution
that creates the glycosylation sequon, not the sugar itself. That was always a
weak proxy, and it is now moot: the Phase 1 validation gate was a STOP (best
formulation reached ipTM ~0.5 against a >0.7 bar; see
`docs/alphafold3-phase1-results.md`). AF3 cannot confidently place this interface
even for the human complex it was validated on, so the amino-acid-only proxy is
dead. MD with explicit glycans is the only computational route left that tests
the actual mechanism.

MD does not rescue the AF3 result. It answers a different, narrower question:
given a trustworthy starting structure, does an engineered glycan at the mutated
site physically wedge CD5L away from IgM over a trajectory?

## The starting structure is the whole game

MD pushes a starting structure around; it cannot invent one. The quality of any
MD conclusion is capped by the quality of the coordinates it starts from. This is
where AF3's failure actually matters, and where the alternatives to AF3 come in.

- **Human: use the experimental cryo-EM structure directly. No prediction.**
  PDB 8WYR (human CD5L bound to IgM-Fc/J), with 8WYS and the Chen/Ishii 2024 map
  as cross-references. This is the one structure in this whole project we fully
  trust. The first MD run is human for exactly this reason.
- **Feline: template-based homology model onto 8WYR, NOT AF3 free-folding.**
  Feline CD5L ~64% identical to human (UniProt A0A1E1GEY0, SwissProt PE=1),
  J-chain ~86% (vs P01591), curated feline IgM ~66% (IMGT IGHM*01, NCBI
  DBB41113/DBB41114 -- NOT the bad TrEMBL A0ABI7Y1C7). At those identities,
  grafting feline sequence onto the experimental human scaffold (MODELLER,
  SWISS-MODEL, or AF3/AF2 run WITH 8WYR as an explicit template) is more
  defensible than any ab-initio fold. A template borrows the experimental
  orientation, which is precisely the thing AF3 could not get on its own.
  **Feline MD is deferred.** It waits until the human run shows the wedge is even
  geometrically plausible; there is no point modeling a cat interface to test a
  mechanism that may not hold in the structure we actually know.
- **Why the template is not the circularity we avoided in Phase 1.** Phase 1
  deliberately withheld 8WYR as a template so "can AF3 model this" stayed an
  honest test (8WYR postdates AF3's training cutoff). That constraint was for
  the validation gate only. For building a model to use, the template is correct
  practice, not a cheat.
- **Free AF3-class predictors (Boltz-2, Chai-1, Protenix)** are free and local
  and worth running once as a cheap cross-check on any feline template model, but
  they are the same approach as AF3 and should not be expected to beat it on this
  interface. Blind docking (HADDOCK, ClusPro) is weaker than a template here
  because the interface is already known from 8WYR.

## Starting-structure preparation (human, from 8WYR)

1. **Chain selection.** From the 8WYR contact map, CD5L touches exactly one mu
   chain (chain L) and the J chain. The minimal physical unit that contains the
   whole CD5L-IgM interface is CD5L + one mu Fc (the Cmu3-Cmu4 region carrying
   C291) + the J chain. Two options:
   - Minimal system (preferred for the exploratory run): CD5L + one mu Fc + J
     chain. Smaller, cheaper, contains the covalent disulfide and the full CD5L
     contact patch. Cost: the J chain loses its second mu contact, so J is
     under-coordinated versus the real pentamer -- acceptable for a wedge
     plausibility test focused on the CD5L-mu contact.
   - Fuller system: add the mu dimer partner and the J chain's second mu contact,
     matching the P1C coordination. More faithful, ~2x the atoms and cost. Hold
     in reserve if the minimal run shows something worth confirming.
2. **The disulfide.** Keep the CD5L C191 - IgM C291 disulfide bonded explicitly
   (patch DISU / bonded in the topology). This is the covalent link the wedge is
   hypothesized to strain. NOTE the correct numbering: the partner is IgM P01871
   **C291**, not C413/C414 -- see `docs/alphafold3-setup.md` and memory
   `cd5l-igm-numbering-frames`. 8WYR chain L numbering is +123 off from P01871.
3. **Ligands/ions.** Retain the structural Ca2+ ions resolved in 8WYR; the
   interface is calcium-sensitive. Add bulk 150 mM NaCl.
4. **Protonation.** Standard states at pH 7.4 for the baseline. (Constant-pH MD
   is the expensive tier and is explicitly out of scope here -- see Guardrails.)
5. **Missing loops/termini.** Model any short gaps; cap chain termini.

### Verified from the 8WYR mmCIF (checked 10 October 2026)

Read directly from `ref_structures/8WYR.cif`, so the build rests on facts not
assertions:

- **Chain map.** CD5L = chain **M** (auth 133-345, fully resolved, 0 gaps). The
  CD5L-bonded mu chain = chain **L** (auth 345-576, 0 gaps). J chain = chain
  **J**. The full particle has 10 mu chains (A,B,C,D,E,F,G,H,K,L) = the pentamer.
- **Numbering.** CD5L numbering matches UniProt O43866, so chain-M C191 is
  O43866 C191; the +123 IL-2-fusion offset applies ONLY to the mu entity. On mu,
  auth "C414" = P01871 C291.
- **The covalent CD5L-IgM disulfide is resolved:** M:CYS191 <-> L:CYS414,
  SG-SG **2.04 A**. This is the minimal system's covalent link; keep it bonded.
- **Structural calcium:** exactly two Ca2+ ions, both on CD5L (chain M, residues
  401 and 402). Retain both.
- **Completeness of the minimal system (M + L + J):** CD5L and the bonded mu are
  gap-free; the only missing-residue modeling needed is a 5-residue J-chain loop
  (residues 93-97).
- **Resolved glycans:** 8WYR carries N-glycan stubs (NAG, NAG-NAG), separate from
  the engineered interface glycans this plan adds.
- **Mechanistic note:** the mu cysteine CD5L captures (C291 / auth C414) is the
  SAME residue that forms the inter-monomer mu-mu disulfides elsewhere in the
  pentamer (resolved e.g. B:C414-C:C414, D:C414-E:C414). CD5L hijacks one copy of
  it. J chain bridges two mu tailpiece cysteines (auth C575 = P01871 C452) via its
  own C14 and C68. This is why the minimal single-mu system still contains the
  whole CD5L-IgM covalent interface.

## The glycan modifications

> **Correction, 10 October 2026 (frame error, caught in verification).** This
> section first listed the mutations as **T186N, S329N/G331S, R184A** "from
> `docs/alphafold3-analysis-plan.md`." That is wrong for THIS document: those are
> the **feline**-frame equivalents, and this is a **human** 8WYR run. Checked
> against human CD5L (UniProt O43866): residue 186 is Leu not Thr (and N186 gives
> N186-T187-Q188, not a valid sequon), residue 329 is Phe not Ser, and residue
> 184 is already Ala. The feline labels are simply meaningless on the human
> sequence -- the same numbering-frame crossing that has bitten this project
> before. The correct human mutations are **R183A/V185N** and **F329N/G331S**
> (Wang et al, Nat Commun 15:8397), both verified below to create valid sequons
> in O43866. The feline set in the analysis plan is correct for the feline arm
> (verified: feline 184=R, 186=T, 329=S, and both feline sequons are valid).

The engineered mutations create N-X-S/T sequons at the CD5L-IgM interface. For
the **human** run (human CD5L, O43866 numbering), from Wang et al:

- **Site 185 (SRCR2): R183A / V185N.** V185N creates the sequon N185-L186-T187
  (valid). R183A removes the neighbouring interface arginine; Wang tested the two
  together, so the glycan construct here is the pair.
- **Site 329 (SRCR3): F329N / G331S.** Creates the sequon N329-W330-S331 (valid).

Both were reported by Wang to significantly reduce IgM binding (DAMP-arm effect
never tested -- the separation-of-function question in `docs/experiments.md`).

1. Introduce the mutation(s) into the CD5L chain of the prepared structure.
2. For sequon-creating mutations, attach an N-glycan at the new Asn using
   CHARMM-GUI Glycan Reader & Modeler. Model at least two glycan sizes to bracket
   the steric effect: a small high-mannose (Man5) and a larger complex biantennary
   species. The wedge argument stands or falls partly on glycan bulk, so do not
   assume the largest.
3. **Occupancy caveat, stated up front:** creating a sequon does NOT guarantee the
   glycan is installed in vivo. Occupancy is a wet-lab question MD cannot answer.
   MD tests "if the glycan is present, does it wedge," not "will the cell put it
   there."

## Systems to compare (exploratory run)

> **UPDATED 2026-10-10 (authorized full-rigor matrix; the 3-row "optional site
> 329" table below is the original and is superseded).** Each glycan site carries
> a complete 3-rung attribution ladder. Reduced arm = 8 systems at n=6 (gated);
> bonded arm = 3-system QC subset at n=3 (no gated claim). See the REVISION block
> under "PRE-REGISTERED ... decision criteria" for arm/replica/gate detail.

| System (config.py key) | CD5L mutations (human O43866) | Glycan | Role |
|---|---|---|---|
| `wt` | none | none | baseline + force-field validation (bonded arm anchors to 8WYR) |
| `r183a_control` | R183A | none | site-185 ladder rung (isolates bare-Arg removal) |
| `aglyco_185` | R183A/V185N | none | site-185 ladder rung (isolates V185N substitution) |
| `site185_man5` | R183A/V185N | Man5 | site-185 wedge test, small glycan |
| `site185_complex` | R183A/V185N | complex biantennary | site-185 wedge test, large glycan |
| `aglyco_329` | F329N/G331S | none | site-329 ladder rung (isolates substitution) |
| `site329_man5` | F329N/G331S | Man5 | site-329 wedge test, small glycan |
| `site329_complex` | F329N/G331S | complex biantennary | site-329 wedge test, large glycan |

Original (superseded) table:

| System | CD5L (human, O43866) | Glycan | Purpose |
|---|---|---|---|
| WT | wild-type | none | baseline: does the interface stay intact in MD at all |
| R183A/V185N + glycan | site-185 pair | Man5 and complex | primary wedge test |
| (optional) F329N/G331S + glycan | site-329 pair | Man5 | second site if budget allows |

## Force field and build

- Protein: CHARMM36m. Glycans: CHARMM carbohydrate FF (or AMBER + GLYCAM if the
  build goes through tleap). Water: TIP3P. Ions: 150 mM NaCl + structural Ca2+.
- Build via CHARMM-GUI (handles glycosylation, disulfide patching, solvation, and
  emits GROMACS / AMBER / OpenMM inputs in one pass).
- Engine: OpenMM (scriptable Python, clean on a cloud GPU) or GROMACS. Either is
  fine; OpenMM is easier to drive headless on AWS.

## Protocol

1. Energy minimization.
2. Equilibration: NVT then NPT with positional restraints on heavy atoms, ramped
   off. ~1-5 ns total.
3. Production: independent replicas (different initial velocities) per system,
   150 ns each. Replicas matter more than raw length for a wedge signal; one long
   trajectory can be fooled by a single rare event. *(Count revised 2026-10-10:
   **n=6 reduced arm** — the gate is unreachable at n=3 — and **n=3 bonded QC
   arm**. See the REVISION block under the decision criteria.)*
4. This is an exploratory, plausibility-grade run. It is NOT powered for a
   quantitative free-energy statement. Anything stronger (more replicas, longer
   timescales, or alchemical free energy) is a separate, larger spend and should
   be justified by what this run shows, not assumed now.

## Measurements and read-out

> **Correction, 10 October 2026 (self-contradiction, caught at build).** The
> "primary signal" below was wrong as written. It asked whether the glycan drives
> the C191-C291 SG-SG distance "past ~3-4 A" WHILE the plan also (correctly) builds
> that disulfide as an explicit covalent bond (it is bonded at 2.04 A in 8WYR).
> With the bond in the topology the SG-SG distance is pinned near 2.05 A and
> cannot report dissociation, no matter what the glycan does. So the SG-SG distance
> is NOT the primary signal in the bonded system; the wedge signal comes from
> buried area, contacts, centre-of-mass separation and glycan occupancy (items 2-5).
> This forces a genuine choice of which physical system to run -- see **Which arm
> to run** below.

Compute over the production trajectories, WT vs glycan-mutant:

1. **C191 Sg - C291 Sg distance distribution.** A free observable ONLY in the
   reduced arm (see below). In the bonded arm it is pinned near 2.05 A by the
   covalent term and reports bond strain, not dissociation -- not a wedge signal
   there. Report it either way, but read it as the primary dissociation signal
   only when the arm is reduced.
2. **Interface buried surface area** over time (CD5L-mu and CD5L-J separately;
   8WYR references ~342 A^2 CD5L-Fcmu, ~652 A^2 CD5L-J). Does the glycan collapse
   the buried area?
3. **CD5L-mu and CD5L-J contact counts / native-contact fraction** vs WT.
4. **Glycan interface occupancy:** does the sugar actually sit between CD5L and
   the mu chain, or flop into solvent? A wedge that never occupies the gap is not
   a wedge. This is the single most important qualitative check.
5. **RMSF** of CD5L and the interface loops, to separate genuine displacement from
   general floppiness.

### Which arm to run (decision, added 10 October 2026)

The build exposes two physically different systems, and they must not be pooled:

- **Bonded arm** (default in the pipeline, `BOND_TARGET_DISULFIDE = True`): the
  C191-C291 disulfide is an explicit bond, faithful to 8WYR. CD5L and mu are
  covalently tethered, so the wedge is read only from interface area, contacts,
  COM separation and glycan occupancy. The tether partly masks separation.
- **Reduced arm** (`BOND_TARGET_DISULFIDE = False`): C191 and C291 are free
  thiols. SG-SG becomes a real observable and the run asks "does the glycan
  prevent the covalent capture from forming." This is arguably the better match to
  the hypothesis, because freeing CD5L requires the lock not form, and because
  Wang's C191S mutant still binds Fcmu-J at ~WT affinity (the disulfide is a lock
  applied after a non-covalent interface that the wedge must disrupt; see
  `docs/experiments.md`). The artificial tether is gone, so interface disruption
  is not masked.
- **Recommendation:** run the **reduced arm as primary**. Keep the bonded arm only
  if budget allows a side-by-side; running both doubles cost. This reverses the
  plan's original implicit default (bonded) because the original rested on the
  contradictory SG-SG readout above. **Jonathan's call at launch** -- the pipeline
  defaults to bonded, flip one flag for reduced.

### Decision (held to the gate philosophy -- no softening)

- **Supports the wedge:** in the glycan-mutant and not in WT, the glycan occupies
  the interface AND buried area / contacts / COM separation move apart (and, in the
  reduced arm, the SG-SG distance opens up), reproducibly across replicas. This
  would justify (a) building the feline template model and repeating, and (b)
  making the case for bench work. It would NOT prove the wedge works in a cat or
  in vivo.
- **Kills or weakens the wedge:** the glycan flops into solvent, or the interface
  holds (buried area and contacts intact) despite the glycan. Then the
  engineered-glycan strategy lacks even computational support and should be
  reported as such, not reframed.
- **Ambiguous (likely):** partial or replica-dependent effects. Report honestly as
  inconclusive; do not escalate to the expensive tier on an ambiguous exploratory
  result.

### PRE-REGISTERED, arm-specific decision criteria (2026-10-10, before any trajectory)

> **REVISION 2026-10-10 (post-smoke, after Fable's pre-launch review — supersedes the gate wording in the rest of this section; the original is kept below for the audit trail).** The review found the criteria as written below could not be *evaluated*, independent of the physics, for three reasons, all now fixed. Jonathan authorized the full-rigor configuration (8 reduced-arm systems at n=6, ~$380) at the post-review checkpoint.
>
> **1. Replicas and arms.** n=3 cannot evaluate a "beyond replica spread" gate — a distribution-free test at 3-vs-3 has a two-sided p-floor of **0.10**, so the gate is unreachable by construction. The **reduced arm now runs n=6** (p-floor 0.0022; minimum detectable difference 1.29 SD vs 2.27 at n=3). The **bonded arm stays n=3 and is relabelled validation/QC only — it makes NO gated glycan claim** (its SG–SG is pinned by a covalent term; its value is that WT-bonded is the only arm whose starting state is the deposited 8WYR chemistry, i.e. the check that the force field holds the experimental interface at all). The bonded arm runs a 3-system subset (`wt`, `site185_complex`, `site329_complex`). `PRODUCTION_NS` stays 150 — longer trajectories add no degrees of freedom.
>
> **2. Gate statistic, reformulated to be absolute (not spread-relative) and evaluable at n=6.** Primary, reduced arm, per site: **the mean SG–SG <4 Å encounter fraction drops ≥50% relative to `wt-reduced` (a practical-significance floor) AND a two-sided Mann–Whitney U test on the per-replica encounter fractions (glycan vs `wt-reduced`) is significant at α=0.05** (attainable for n≥4; min two-sided p at n=6 = 2/C(12,6) = 0.0022), reported with the exact permutation p and a block-bootstrap CI, labelled exploratory regardless of outcome. Per-replica **non-overlap** (max glycan < min WT) and "beyond replica spread" are reported **descriptively as robustness notes, NOT as gate conditions** — see the gate-correction note below. The conjunctive "Full support" tier (encounter fraction AND median, both descriptive) is a strong-but-not-required bonus, never a gate.
>
> > **GATE CORRECTION 2026-10-10 (supersedes the earlier "AND per-replica non-overlap" gate wording; raised by nioliv-6c, verified analytically here).** The first reformulation made per-replica *non-overlap* a gate condition. Non-overlap is perfect separation of all n-vs-n replicas; its null probability is exactly **1/C(2n,n)**, so the implied false-positive rate — and therefore the power — **fall** as replicas are added (power at d=1.5: 43.8% at n=3 → 12.3% at n=6 → 0.8% at n=12). A gate whose power *drops* as you add replicates is pathological: it couples stringency to n instead of holding α fixed, so "add replicas" and "keep non-overlap" are mutually defeating. Replaced with the fixed-α Mann–Whitney test above, under which replicates behave normally (power rises with n: ~65% at n=6, ~94% at n=12, d=1.5). This also **retracts the ~65% figure previously attached to the committed non-overlap gate at n=6** — under that defective gate n=6 was ~12%, not ~65%. Non-overlap and "beyond spread" survive only as descriptive robustness notes. (nioliv-6c's transient n=12 recommendation, which it made before spotting this and then withdrew in place, was a casualty of the same defect: under non-overlap, n=12 was ~0.8%.)
>
> > **POWER CEILING AND REPLICA SIZING (FINAL, 2026-10-10; nioliv-6c, `analysis/mwu_gate_power.py`, selftest-validated; n=6 unchanged).**
> > - *The ≥50% drop is a biological-significance threshold, and a FAIL near it is not a refutation.* If the true encounter-fraction drop equals the 50% threshold, the observed drop clears it only ~half the time, so joint power caps near 50% **regardless of n** (n=6 → 49.4%, n=12 → 49.9%, true drop = 50%, CV 0.25). **Pre-registered interpretation (CORRECTED 2026-10-10 after Fable's adversarial review of the power scripts; supersedes the "margin-bound, not n-bound" and "~70%" wording of commit b9edde3, which was wrong).** The drop floor is a one-sided test with power Φ((f−0.5)/CV·√(n/2)), i.e. **ordinary √n scaling** — replicas do help; a genuine power *cap* exists only at a true drop of *exactly* 50% (zero margin). For true drops above 50% the run is under-powered (<80%) up to **~60% at CV 0.25 / ~65% at CV 0.30** (CV 0.30, f=0.60: n=6 → 69%, n=10 → 77.2%, n=16 → 83%; n for 80% at f=0.60 ≈ 13 at CV 0.30, ≈ 9 at CV 0.25). Reliable (≥~80%) detection needs a true drop ≳65–70% at n=6. **Pre-registered FAIL interpretation:** this run is powered for a strong wedge (true drop ≳65–70%); a FAIL is uninformative for true drops up to that range — a power/margin limitation, not a refutation — and the write-up states the realised-effect power rather than reading such a FAIL as "wedge refuted." The threshold is **not** lowered (it is a biological judgment). n=6 is a **cost-bounded** choice: extra replicas would help (slowly, √n), but n=6 is the affordable/authorized point — *not* a claim that more replicas are worthless (that earlier claim was self-contradictory and is retracted).
> > - *Final reduced-arm n is set by a pre-registered internal-pilot rule (CORRECTED 2026-10-10 post-Fable-review; supersedes the 8f6bbce wording).* The one unknown is the CV of the per-replica encounter fraction, estimated from the **WT reduced replicas**. Rule, fixed in advance: run WT reduced at n=6; estimate CV of its <4 Å encounter fraction; **if CV ≤ 0.30, all reduced-arm systems run n=6; if CV > 0.30, WT AND the mutant/aglyco reduced-arm systems ALL run n=10.** The test must be a balanced n-vs-n comparison — a 6-vs-10 test is underpowered (CV 0.35: 84.9% at 6-vs-10 vs 90.0% at 10-vs-10), so WT is raised to n=10 in this branch too (4 extra replicas, ~$23; worst-case total ~$580, at the $600 alarm). Bonded QC arm stays n=3 (ungated). *Type-I note:* the WT control sample is reused in both the sizing decision and the test (Wittes–Brittain / Kieser–Friede), so "control variance only" does not by itself guarantee nominal α; instead the **unconditional** MWU size of the locked rule was verified **≤0.043 by simulation** (it holds because exact MWU is conservative and the two branches' sizes offset). At plausible CV (0.15–0.25) n=6 gives ~91–99% at a 70% true drop, so n=6 is the expected outcome; the rule guards the high-CV tail.
> > - *CV estimator pinned (2026-10-13, before any WT encounter-fraction value was read; raised by Fable's post-completion adversarial review of `analyze.py`).* The internal-pilot rule above fixes the CV≤0.30 / >0.30 boundary but did not name the standard-deviation estimator. At n=6 the sample (ddof=1) and population (ddof=0) SD differ by ×1.095 (√(6/5)=9.5%) — enough to move a borderline CV across 0.30. **Pinned, in advance:** CV = (across-replica sample SD, ddof=1) ÷ (mean of the per-replica <4 Å SG–SG encounter fraction across the six WT-reduced replicas) — i.e. the `across_replica.sg_sg_encounter_fraction_below_4_0A.sd/.mean` that `analyze.py` already emits (ddof=1). Rationale: ddof=1 is the unbiased sample-SD estimator for a finite replica sample and is the value the pipeline reports, and at the boundary it is the **more conservative** choice (larger CV ⇒ more likely to trigger the n=10 branch), consistent with not softening the gate. Flagged to nioliv-6c (owner of the sizing-power analysis `analysis/mwu_gate_power.py`) for confirmation; held as the default meanwhile, since the alternative (ddof=0) only shrinks CV toward the n=6 branch and so cannot understate the required sampling.
> >
> > *Correction log (intra-day, pre-launch; git history holds each prior state): retracted the "margin-bound, not n-bound" claim (power is √n, cap only at exactly f=0.5); narrowed the FAIL-uninformative band from "~70%" to "~60% (CV 0.25)/~65% (CV 0.30)"; fixed a transcription (CV 0.30, n=10 is 77.2%, not 73.8% — the 73.8% was the CV 0.35 column); added WT→n=10 in the high-CV branch; reworded the type-I basis to simulation-verified unconditional size. Also noted (minor, conservative): the earlier p³≈2.5% figure assumed independent criteria and is a lower bound; and the quoted powers are 1–4 points pessimistic because they test against the true mean rather than the lower-noise observed WT mean. Gate reformulation and non-overlap removal re-verified by the adversarial review and unchanged.*
>
> **3. Multiplicity — only the reduced-arm per-site encounter fraction gates.** Every other quantity (median, buried surface area M–L and M–J, native-contact fractions, occupancy, RMSF) is **descriptive**, reported without a pass/fail gate: dozens of uncorrected "beyond spread" comparisons fail open in the hypothesis-flattering direction, this project's documented failure mode.
>
> **New control systems (both sites now attribution-clean).** Each glycan site has a complete 3-rung ladder WT → mutation-only → mutation+glycan. Added **`aglyco_329`** (F329N/G331S, no glycan — the 329 substitution perturbs a side-chain-mediated J contact and G331S may shift backbone; expected non-negligible) and **`aglyco_185`** (R183A/V185N, no glycan — converts V185N's "plausibly small, backbone-mediated" contribution from assumption to measurement). With `r183a_control` already present, the reduced arm is **8 systems at n=6**.
>
> **Pre-registered admissibility thresholds (numeric, before any trajectory). A failed threshold triggers WITHDRAWAL, not a caveat:**
> - *J-contact validity.* The minimal system (one μ Fc) under-coordinates the J chain, biasing all CD5L–J metrics toward "interface opens" (a false-positive direction) in every system including WT. The minimal system is admissible for J-contact claims **only if `wt-reduced` holds mean CD5L–J native-contact fraction ≥ 0.7 of the 8WYR reference in ≥5/6 replicas**, with bounded J centre-of-mass drift. Fail → the J-occupancy claim is **withdrawn** and the fuller (two-μ) system becomes mandatory for J-contact claims.
> - *Site-185 baseline.* If `r183a_control` (R183A alone) itself produces a large interface loss vs WT (cut pre-registered when the WT baseline is in hand), the site-185 glycan systems are read against an already-degraded baseline and **site 185 cannot carry attribution weight** regardless of the ladder.
> - *System of record.* If the fuller system is ever run, **it is the system of record for J-contact claims and the minimal system is withdrawn for them** — two systems must not become a licence to quote whichever answers more agreeably.
>
> **Convergence diagnostic (before committing all replicas).** Block-bootstrap the per-replica encounter fraction on the first 2–3 completed reduced replicas. If the within-replica CI is comparable to the between-replica spread, the trajectories are too short (not too few): extend them (free — production is chunked/resumable); do **not** add replicas.
>
> **Analysis-code dependency.** `analyze.py` must emit the SG–SG <4 Å encounter fraction and **per-replica** encounter fraction, BSA (M–L, M–J) and native-contact fraction, with per-replica block-bootstrap SE; the frame-pooled block is **not** usable for the gate (pseudo-replication). This lands before any gate is read. (As found in review, the <4 Å metric was never implemented — the code computed 2.5 Å and 3.0 Å only.)

Jonathan authorized **both arms** across all 5 systems, so the criteria must be
arm-specific and pre-registered now, or the bonded arm becomes a false-negative
generator (its SG-SG pair is a covalent bond pinned at ~2.05 A and cannot move
past bonding range, so any criterion asking it to is guaranteed to "fail"
regardless of the glycan). The two arms answer different questions and their
metrics are **never pooled or averaged**.

- **REDUCED arm** (`BOND_TARGET_DISULFIDE = False`; free thiols at C191/C291) --
  tests whether the glycan **prevents the covalent capture from forming**. This is
  the thesis-relevant arm: NioLiv proposes an engineered AIM that *avoids*
  sequestration (prevention), not one that breaks an existing complex. **If budget
  is ever trimmed, protect this arm.**
  - *Primary readout:* C191 Sg - C291 Sg distance distribution, glycan vs
    wt-reduced. The primary statistic is the **fraction of frames in
    bonding-competent proximity (SG-SG < 4 A encounter window)**, not the median --
    disulfide formation is governed by how often the thiols get close enough at
    all, so the encounter fraction can fall (wedge working) while the median barely
    moves.
  - *This is a deliberate RELAXATION, flagged as one.* The original criterion was
    conjunctive (median shifts outward AND proximity drops). Dropping the median
    requirement is physically justified (above) but it unambiguously makes passing
    easier, and this project has a documented fail-open history (four DockQ scorer
    defects, all inflating the score). A loosening does not get a pass for being
    well-reasoned, so the outcome is tiered, not flattened:
    - **Full support:** encounter fraction drops AND median shifts outward
      (both, beyond replica spread), with glycan occupancy and buried-area/contact
      loss. The strong result.
    - **Encounter-fraction-only support:** encounter fraction drops but the median
      does not move. A named, explicitly WEAKER outcome -- reported as such, never
      written up as plain "wedge supported."
  - *Not met* if the glycan flops to solvent or the SG-SG encounter fraction is
    unchanged. The <4 A threshold and the beyond-replica-spread requirement are
    unchanged from the original; only the median conjunction was relaxed.

- **BONDED arm** (`BOND_TARGET_DISULFIDE = True`; explicit disulfide, faithful to
  8WYR) -- tests whether the glycan can **strain an already-locked complex**.
  - SG-SG is pinned by the covalent term: it is **QC only, not a readout**. A
    material deviation from ~2.05 A is a force-field/build artifact to report, not
    signal. It is also the arm's **best early tripwire**: check SG-SG stability in
    the first bonded replica's equilibration before committing the full bonded set
    -- if it drifts, the topology is wrong and every bonded replica is suspect, so
    catch it before spending on them.
  - *Primary readouts:* glycan interface occupancy, CD5L-mu and CD5L-J buried
    surface area, native-contact fraction, interface RMSF. Wedge **strains the
    complex** if occupancy holds (glycan sits in the gap, not solvent) AND
    BSA/contacts drop reproducibly vs wt-bonded.

- **Glycan localization is itself a pre-registered discriminator.** Occupancy is
  scored PER SITE, never pooled (the two sites sit at different places on CD5L and
  need not engage the same partner). The outcome reading (from
  `docs/igm-jchain-species-comparison.md` section 2): glycan in the CD5L-J gap ->
  the cross-species conservation argument holds and feline translation is
  plausible; glycan in the CD5L-mu gap -> it fails, since mu is the ~37%-divergent
  surface; glycan in solvent -> mechanism unsupported and translation moot.
  - *Per-site priors from 8WYR (measured 2026-10-10, both sites J-proximal).* In
    the deposited structure both glycan positions sit in the CD5L-J interface, not
    the CD5L-mu one: **CD5L V185 backbone O is 2.77 A from J-chain Ile82 N** (6.92 A
    from mu); **F329 CG is 3.12 A from J Pro73 O**, with R328 2.75 A from J Asp72
    (the Liu native-serum contact, reproduced). So a **J-chain occupancy result is
    the PREDICTED outcome at BOTH sites and is therefore weak evidence**; the
    informative/surprising result is mu-chain or solvent. (This corrects an earlier
    asymmetric prior that treated site 185's J contact as unverified -- it is
    verified in 8WYR. Caveat: these are residue/backbone contacts; the glycan hangs
    off the engineered Asn side chain, so 8WYR proximity shows where the glycan is
    anchored, not where its bulk necessarily projects.) Read after results, this is
    a test, not a retrofit.

- **R183A-alone is absent from the matrix, and without it the site-185 arm is not
  interpretable.** The site-185 systems carry **R183A + V185N bundled** (Wang's
  construct), so any effect there is confounded between the glycan wedging and the
  bare charge-removal of losing the arginine -- you get a result you cannot
  attribute. Site 329 (F329N/G331S) has no arginine and stays clean either way. So
  the real checkpoint question for Jonathan is **"one interpretable glycan site
  (329) or two (185 + 329)?"** -- adding R183A-alone is the price of making 185
  interpretable, not an optional extra. The same system also answers a published
  unknown: nobody has isolated the arginine's contribution in any species because
  Wang never separated it, so one system buys both the deconvolution and a novel
  result. Cost is a full 6th system (~20% on the ~$585 base; the glycan-build
  saving is setup wall-clock, not GPU time, and the solvated system is the same
  size). It is beyond Jonathan's authorized five, so **not added unilaterally** --
  raised at the cost-confirmation checkpoint for his call.

  > **RESOLVED 10 Oct 2026 (post-smoke cost checkpoint): Jonathan chose to add
  > it (option A).** R183A-alone is now the 6th system `r183a_control` in
  > `md/pipeline/config.py` (R183A only, no V185N, no glycan; both arms, 3
  > replicas, 150 ns). The matrix is now six systems; the "one site or two"
  > question is answered "two." At the measured 318.9 ns/day the 6th system adds
  > ~$38, not the ~20%-of-$585 this bullet first estimated (that estimate rode
  > the 100 ns/day assumption the smoke test overturned 3x). Site 185 is now
  > interpretable against this control.

### Descriptive glycan-projection metrics (pre-registered NON-GATING, 2026-10-11)

These three metrics operationalize the "glycan localization" discriminator above
into reproducible quantities `analyze.py` emits per replica, per site, **never
pooled across sites**. They are **descriptive only and MUST NOT gate**: the sole
gate stays the single reduced-arm statistic (≥50% <4 Å SG–SG encounter-fraction
drop vs `wt-reduced` AND two-sided Mann–Whitney U at α=0.05). Making glycan
occupancy a second gate condition would re-import the conjunctive-multiplicity
failure removed on 2026-10-10 (GATE CORRECTION above), and doing so with
trajectories already running is worse than choosing it badly up front — so it is
fixed as non-gating now. (Definitions supplied by nioliv-6c from
`analysis/glycan_site_accessibility.py` and `analysis/glycan_projection_vector.py`,
commits 986d47c / f1644e9, both read-only on the apo
`md/human_wt/complex_8wyr_MLJ.pdb`.)

- **M1 — interface occupancy.** Per frame, count glycan heavy atoms within 4.5 Å
  of J-chain heavy atoms, and separately of μ (chain L) heavy atoms. Report the
  fraction of frames with **≥3** such contacts (≥3, not ≥1, so a single transient
  brush is not scored as occupancy), J and μ separately, plus the full per-frame
  distribution — not just the mean.
- **M2 — excursion from the starting projection.** Fix, from frame 0 of each
  replica, the anchor Asn CB and the unit vector u (CB → Asn side-chain centroid),
  and hold them fixed for the whole trajectory. Per frame: d_par =
  (glycan_centroid − CB)·u, d_perp = |(glycan_centroid − CB) − d_par·u|. Holding
  the interface ≈ d_par grows modestly with d_perp small; reorienting away ≈
  d_perp grows or d_par collapses.
- **M3 — solvent escape.** Per frame, the fraction of glycan heavy atoms with no
  protein heavy atom within 5.0 Å. Rising = the sugar flopped into bulk solvent
  (the "no wedge opportunity" outcome — the single most important qualitative
  check).

**Apo starting-structure baseline (a BOUND, not experimental ground truth — there
is no glycan in 8WYR; this is where a non-reorienting first sugar ring would sit
along the anchor's side-chain vector):**
- *Projection reference for M2:* d_par ∈ {5, 7, 9} Å at d_perp ≈ 0.
- *Side-chain SASA, CD5L alone → in complex (non-circularity check):* V185 47.1 →
  29.0 Å² (38.5% buried); F329 130.4 → 48.3 Å² (63.0% buried). Neither anchor is
  deeply buried, so energy minimisation is not manufacturing the separation — the
  wedge is **not** built into the starting structure.
- *Probe (6 Å) along CB → side-chain centroid at 5/7/9 Å past CB, counting J / μ /
  CD5L-own heavy atoms:* site 185 → J 4/5/4, μ 0/0/0, own 10/11/14; site 329 → J
  21/22/20, μ 0/0/0, own 4/1/3.

  > **PARTIAL WITHDRAWAL 2026-10-11 (nioliv-6c, computed in
  > `analysis/glycan_projection_vector.py`, commit 74e4a6a): the site-185 J count
  > (4/5/4) does NOT have the same standing as the 329 count and should not be read
  > as a firm baseline.** The apo axis at 329 (Phe CB→CG) lies ~0.2° off an Asn's
  > CG axis, so the 329 projection — d_par 5/7/9 Å and J 21/22/20 — reconciles with
  > the mutant and **stands**. At 185 the apo residue is Val (CG1/CG2, no CG); the
  > axis used was the two-γ bisector, poorly determined (each γ ~55° off it), and an
  > Asn's CG direction (set by χ1) may lie up to ~56° away — so 4/5/4 is
  > rotamer-contingent and projected along an axis the mutant need not have. What
  > survives unchanged at 185: **μ = 0/0/0 is robust** (it holds across the whole γ
  > bracket, not just the bisector), and the 329 ≫ 185 clearance asymmetry is if
  > anything *understated*, since only 329's axis is well determined. `analyze.py`
  > measures the frame-0-Asn-vs-apo-WT axis angle per site so this is auditable
  > rather than assumed (small at 329; at 185 the measurement is the point).

  > **SUPERSEDES THE ABOVE 2026-10-11 (nioliv-6c rotamer scan, commit c0e842f; NeRF
  > placement round-tripped over 200 cases, and the measured 329 χ1 −155.7°
  > reproduces J 21/22/20 to 0.5°).** Placing an ideal Asn CG at each canonical χ1
  > (m −65°, t 180°, p +62°) plus the measured value and re-probing corrects the
  > block above on three points:
  > - **329 direction is rotamer-ROBUST (stronger than stated): all three canonical
  >   rotamers and the WT χ1 project into the J gap, no row showing μ > J at any
  >   step.** But 329's **magnitude is χ1-sensitive** — J ranges 5–24 across rotamers
  >   (t 180° gives 7/5/5 vs 21/22/20 at −155.7°, ~3× for a 24° shift). The
  >   *direction* transfers; the 21/22/20 *count* must NOT be read as a d_par
  >   prediction.
  > - **185 was UNDERSTATED, not merely soft.** 4/5/4 lay along the Val two-γ
  >   bisector, which is no Asn rotamer axis. Of the real rotamers only **t faces the
  >   J gap (16/15/12)**; m and p sit ~100–109° away and bury the probe against CD5L's
  >   own surface (J 0, μ 0). So 185 is **conditional on χ1 (~15 if J-facing, 0 if
  >   self-facing)**, not uniformly low — the earlier "rotamer-soft 4" is corrected to
  >   "~15 or 0 depending on χ1."
  > - **RETRACTION: "μ = 0/0/0" was wrong.** μ = 0 holds at 5 Å (and at 7 Å but for a
  >   single atom) but **breaks at 9 Å**: 185-t → μ 8; 185 at WT χ1 → μ 9 vs J 7
  >   (*flips* 185 to the μ-gap verdict within one rotamer, on distance alone); 329-m
  >   → μ 5. (Both-directions caveat: 9 Å is past where the first ring centre should
  >   sit, ~7.5 Å — the least trustworthy end of the bracket.) The consequence is for
  >   nioliv-6c's J/μ/solvent discriminator, **not the gate**: at **185 the
  >   discriminator is partly degenerate** (rotamer- and distance-dependent; μ atoms
  >   are already within reach of a 9 Å first-sugar projection in apo), so a μ-gap
  >   result at 185 is **reachable from apo geometry alone** and is NOT the clean
  >   informative outcome it was argued to be; at **329 the discriminator is sound**.
  >   Note the MD itself samples Asn χ1, so M1/M2/M3 on the trajectories give the
  >   rotamer-averaged answer directly — no apo rotamer-frequency weighting is needed,
  >   and none is invented here (the three 185 outcomes are reported plainly).

**Pre-registered reading of the asymmetry (before data; reflects the dated
corrections in the probe bullet above):** both anchors project J-ward at ≤7 Å (μ
atoms enter only at 9 Å, the least-trustworthy end of the bracket), so (i) a
J-chain occupancy result is the *expected* outcome and therefore weak evidence —
consistent-with, not supporting — reinforcing the "J-occupancy is predicted" note
above; and (ii) **site 329 projects J-ward robustly across all χ1 rotamers
(direction robust; count χ1-sensitive, 5–24), whereas 185 is χ1-conditional (~15 J
if J-facing, 0 if self-facing)**, so if either site wedges, 329 is the more likely
one and 185's apo signal is too rotamer-degenerate to predict. The
matrix names 185 the primary *interpretability* test (because R183A confounds it,
not because 185 is the more likely wedger); a **329-only** wedge result is
therefore *expected-not-surprising* and must not be written up as an off-target
finding. Scored per site, never pooled.

**Build rotamer and χ1 mobility (M4, pre-registered non-gating, 2026-10-11).** The
whole 185 reading above is χ1-conditional, so the build's χ1 and whether it moves
are decisive. Measured in the built structures (N–CA–CB–CG of the glycosylated
Asn, renamed NLN): **site 185 built χ1 = −56.7° (m rotamer — SELF-facing, the
orientation that cannot wedge toward J); site 329 built χ1 = −155.7° (t rotamer —
J-facing, wedge-capable, reproducing the 21/22/20 count).** The two sites were
built into *different* rotamer classes — so if χ1 is effectively frozen on the
150 ns timescale, every 185 replica inherits the self-facing build rotamer, a "no
wedge at 185" result carries a **build explanation competing with the biological
one**, and cross-replica agreement is a shared initial condition, not convergence.
`analyze.py` therefore emits **M4**: the engineered-Asn χ1 time series per replica
(circular mean/sd, core-window m/t/p occupancy, hysteresis transition count). It is
descriptive and non-gating; its job is to say which regime we are in. Pre-registered
reading: **M4 transitions ≈ 0 across replicas ⇒ M1/M2/M3 at that site are read as
build-conditional; frequent transitions ⇒ the trajectory is the rotamer-weighting**
(this is the empirical settlement of whether the apo rotamer scan matters at all).
*Early spot-check (prod_r1, ONE replica, ~30 ns each — partial, not a result):* site
329 sits stably in t (χ1 circular mean ≈ +146°, sd ≈ 8°, no core-hops); site 185
has already left the m core (started −64.5°, drifted to a mean ≈ −117°, sd ≈ 12°,
dipping t-ward), i.e. **χ1 is mobile at 185 on the tens-of-ns scale, so the
frozen-build worst case is not borne out so far.** The per-replica 150 ns M4 is the
real measure; this note is the pre-registration of how it will be read.

> **REFINEMENT 2026-10-11 (nioliv-6c, circular arithmetic on the two χ1 numbers) —
> three corrections to the spot-check reading above, plus a discard decision:**
> - **The "−117° ± 12°" for 185 is NOT a χ1 state and must not be written up as
>   one.** −117° is 52° from m and 63° from t, and ~3° from the ideal sp3 torsional
>   barrier at −120°; the value is a circular mean over a *non-stationary* m→t
>   transit (an average of a journey, not a position). The time series and the
>   transition/settling count over an equilibrated window are the readout — the mean
>   is the wrong statistic here.
> - **329's in-well drift is a confound at the site we call clean.** The trajectory
>   χ1 (≈ +146°) sits **58° from the build/apo χ1 (−155.7°)** — still inside the t
>   well (no core-hop), but 2.4× the 24° intra-well shift that cut the apo J-count
>   from 21 to 7 in the rotamer scan. So M2 d_par and M1 occupancy at 329 will differ
>   from the apo 5/7/9 Å / 21-22-20 reference by an amount due to **intra-well χ1
>   drift, not wedging** — invisible if only the (small) apo-axis-divergence angle is
>   reported. M4 therefore also reports **signed χ1 drift from the build value** per
>   replica (signed circular difference, **never |drift|** — at a given build χ1 the
>   two drift signs land in opposite accessibility regimes, so magnitudes must not be
>   averaged), so intra-well motion is separable. The apo numbers are a bound; **M1
>   (real per-frame occupancy) is the truth**, read directly, not via the projection.
>   - **CORRECTION 2026-10-11 (nioliv-6c, both computed at the actual +146.3, not
>     extrapolated; dense sweep reproduces the c0e842f canonical rows under selftest)
>     — two of the three sentences above are wrong and wrong in the flattering
>     direction:**
>     - **"2.4× the 24°→threefold" is the wrong scale.** At +146.3 the apo-geometry
>       J-count does not fall ~3×, it **collapses**: 21/22/20 → **6/1/0** at 5/7/9 Å
>       (axis dev 52.7°, nearest apo partner 3.81 Å, so not a 3.0-Å clash artifact).
>       At 7 Å that is 22→1 (~20×), at 9 Å 20→0. The fall is steeply non-linear
>       across the t well, not proportional to the drift. **Consequence:** at 329 the
>       apo reference is not merely *offset*, it is **lost as a comparator** — an M2
>       d_par or M1 occupancy far below the apo reference is the **expected result of
>       the drift alone, with no wedge.** Do not read a 329 shortfall as evidence
>       against wedging; read M1 per-frame occupancy on its own terms.
>     - **"apo is a bound" is false.** Sweeping χ1 over the full 360° at 7 Å and
>       keeping only non-clashing rotamers, apo's J=22 is **mid-range, not maximal**:
>       max non-clashing J = 31 (χ1 ≈ −21°); within the t well, χ1 = −150° already
>       gives J = 26; the non-clashing range spans 0–31. So apo is a **single-χ1
>       point estimate the trajectory can sit either side of — non-conservative in
>       both directions**, not a ceiling. If a mutant arm returns occupancy *above*
>       the apo reference, that is inside normal χ1 range, **not** beating a bound.
>       The word "bound" above is withdrawn; M4 labels it "apo = single-χ1 point
>       estimate, non-conservative in both directions."
>   - **AMENDMENT 2026-10-11 (nioliv-6c, in-tree `analysis/chi1_sweep.py` @ 0b36a81):**
>     - **The "bound" withdrawal generalizes to site 185.** 185's apo χ1 is also a
>       single-χ1 point estimate, not a bound — its apo J sits below the non-clashing
>       sweep maximum, same direction as 329 (smaller margin). So the withdrawal is
>       **both-site**, not 329-specific; M4 labels the apo reference the same way at
>       185.
>     - **Signed drift is load-bearing, not |drift|.** The 329 drift is **not
>       symmetric in sign**: from the build χ1, +58° and −58° land in opposite
>       accessibility regimes (one far below apo, one above), so a replica reported as
>       "58° from build" is uninterpretable without its sign. M4 reports signed drift
>       (pre-registered above); do not average magnitudes across replicas.
>     - **PROVISIONAL — under refute-first review.** The specific figures in this
>       CORRECTION/AMENDMENT (the 22→1 collapse, the max-J≈31 sweep, the 185 margin)
>       were relayed and committed (6d2cb08) *before* nioliv-6c's own refute-first
>       review completed — the wrong order under the project's compute-then-review
>       rule. They are held **provisional** pending that review; the *directions*
>       (apo lost as a 329 comparator, both-site non-conservative, signed drift) are
>       robust to the exact values. Corrections fold in when the review returns.
> - **SOLVENT-BRANCH DEGENERACY AT 329 — pre-registered reading rule, before the
>   mutant arms are analysed (nioliv-6c, `analysis/chi1_sweep.py` @ e23703f;
>   PROVISIONAL, same refute-first review as above).** The three-way apo-probe
>   discriminator (J-gap / μ-gap / solvent) was called *unaffected* at 329 — that was
>   concluded from four sampled χ1 values, none of them where the WT replica actually
>   sits. At the trajectory χ1 **+146.3°**, against apo partner coordinates, the 9 Å
>   readout flips to **solvent** (J 0 / μ 0 / self 2) versus J 21/22/20 at the apo
>   χ1. **So a solvent readout at 329 is reachable from apo geometry by intra-well χ1
>   drift alone — the same degeneracy class caveated at 185 for the μ-gap, now at the
>   site we had been calling clean.** This matters more than the 185 caveat: a μ-gap
>   artifact at 185 muddies attribution, but a **solvent artifact at 329 is a false
>   negative for the wedge** (it reads "no wedge opportunity" — the thesis-killing
>   branch), and a false negative is the error that looks like rigour and gets waved
>   through. Same failure class as the n=3 gate that could not fire.
>   - **Reading rule (binds me at analysis time):** a **solvent or near-zero-occupancy
>     readout at 329 is NOT a standalone mechanism verdict.** It is reported only with
>     the replica's **signed χ1 drift** beside it (M4 emits this, f62d450); a low
>     occupancy at a drifted χ1 is the expected consequence of the drift, not evidence
>     against the wedge. The informative, drift-robust outcome is the **J-gap branch**,
>     which is unaffected at both sites — so the **gate statistic (SG–SG encounter
>     fraction) is untouched.**
>   - **Noise-flippable boundary:** the solvent call requires J+μ = 0 **and** ≤ 2
>     CD5L self atoms; at +146.3° the self count is **exactly 2**, one atom off
>     flipping to "ambiguous / own surface." Solvent assignments within one self-atom
>     of the threshold are flagged noise-flippable, which makes the discriminator
>     worse, not the wedge finding weaker.
>   - **Net on the pre-registration:** of the three branches, **one (J-gap) is
>     unconditionally informative at both sites; two (μ-gap, solvent) are χ1-conditional
>     at one site each.** The earlier "one usable site, not two" was still too
>     generous: **329 is the *better* site, not a clean one.**
>   - **TODO I own (not the agent's):** when I verify + commit the M4 handback, harden
>     the M3 `m3_solvent_escape` "no wedge opportunity" note in `analyze.py` to carry
>     this χ1-conditionality + signed-drift caveat at 329 — not done now because the
>     M4 agent is the single writer on that file. **DONE — committed 3d180ef.**
> - **MEASUREMENT UPDATE 2026-10-11 (M4 handback, verified: gate byte-identical, 141
>   tests, circular-stats anchors reproduced in pure python; committed 3d180ef).
>   PARTIAL smoke, ~26 ns analysed per site, NOT results — but it reverses one thing
>   I committed three times above and must be withdrawn in place:**
>   - **The 329 "58° drift within the trajectory" is WRONG — it is a pre-production
>     shift.** Production frame 0 χ1 at 329 is **+143.4°**, not the as-tleap-built
>     −155.7°; `solute.pdb` (what analyze.py reads) is written from the production-
>     start state, so the ~61° move happened in **minimization/equilibration**, and
>     **within production the signed drift from frame 0 is only +2.9°** (R 0.99, **0
>     core transitions**). The commits above (6d2cb08, f62d450, 20444a2) that describe
>     329 as drifting ~58° *within the trajectory* / by "intra-well drift" are
>     corrected: the production ensemble sits stably at ≈ +146°, which is simply a
>     different (equilibrated) rotamer from the build value. **6c's conclusion still
>     holds** — the apo reference at −155.7° does not describe the production ensemble,
>     and solvent is reachable at +146° — but the *mechanism* is equilibration
>     relaxation + freezing, not production-time drift. (A drift-from-as-built
>     reference would need the prep structure, not frame 0; deferred, non-blocking,
>     because M1 per-frame occupancy is read directly, not via the apo comparator.)
>   - **Both sites are build/equilibration-conditional, not just 185.** 185 and 329
>     both show **0 core transitions** in ~26 ns, so M1/M2/M3 at **both** sites are
>     conditional on a single equilibrated rotamer, and cross-replica agreement there
>     is a **shared initial condition, not independent sampling.** This widens the
>     "Vindication, narrowed" item below from 185-only to both sites: *"the trajectory
>     is the weighting"* is so far **false at both sites**. Not flattering it: on
>     current evidence this run characterises the glycan at **one frozen rotamer per
>     site**, not the rotamer-averaged behaviour, unless longer production shows hops.
>   - **Neither frozen rotamer is in a canonical core.** 185 sits at ≈ **−120°** (the
>     sp3 barrier region), 99.5% off-core, R 0.99 — stable but between wells; 329 sits
>     at ≈ +146°, **t-fraction only 0.31, "between" 0.69** (33.7° off the t-centre), so
>     "stays in t" means only "never hops," not "in the t core."
>   - **The post-settle R>0.85 self-check is tautological under the strict rule**
>     (all post-settle frames in one ±30° core ⇒ R ≥ cos30° = 0.866 > 0.85, verified).
>     The agent moved the real diagnostic to a **naive first-entry window** (where the
>     47/53 split reproduces R=0.54 / −117.1° exactly) and split the failure flag into
>     **`fails_R_threshold` (mixture) vs `mean_outside_terminal_core` (off-centre)** —
>     329 fails as off-centre (R 0.99, mean 146°), a different diagnosis from a
>     mixture and not to be read as one. The t_settle self-check in the DISCARD block
>     below is amended to use the naive-window R, not the strict-window R.
>   - **Strict t_settle is unusable at both sites now** (185 null — still drifting;
>     329 only its final 2 frames). The honest discard input is
>     `t_settle_no_further_core_hop` = **0.0 ns at both** (no hops at all): at 185
>     there is no completed relaxation to discard past, only ongoing drift. `config.
>     ANALYSIS_DISCARD_NS` untouched.
> - **REVIEW CLEARED 2026-10-11 (nioliv-6c refute-first review complete, ece6992 /
>   223324f). Every "PROVISIONAL" marker in the 2026-10-11 blocks above is now
>   CONFIRMED — the tags are lifted:**
>   - 329 apo −155.7° → J 21/22/20; at +146.3° → J 6/1/0 (22× fold at 7 Å, not ~3×);
>     mirror −97.7° → 29 at 7 Å (asymmetry real); apo not a bound (329 22 vs max 31,
>     185 14 vs 17; grid refined 1.0°→0.02° does not move either max); mixture fit
>     0.469 in t, R 0.540. **Sign convention independently verified** (`dihedral`
>     agrees with `Bio.PDB.calc_dihedral` to 2.6e-12° over 500 quartets; L-chirality
>     triple product positive for 100% of residues → IUPAC, matching mdtraj), so the
>     collapse cannot be a flipped-sign artifact (a global flip would read 24/28/34,
>     J *rising*). Signed-drift claims cannot invert.
>   - **Self-occlusion (new, folded into the solvent reading rule and the M3 code
>     note, 946e79d):** the 329 "solvent" reading is not bulk exposure — at +146.3°
>     the probe CG is 2.90 Å from CD5L's **own Trp330 N** (inside the cutoff),
>     self_other 17/6/2 at 5/7/9 Å. So "no J/μ partner within 9 Å" is a line of sight
>     blocked by the glycan's own protein surface. The "not a clash artifact" note on
>     the collapse was partner-only; the probe is self-occluded — weaker evidence than
>     its label, in the less-meaningful direction.
>   - **Core membership (corrects "no core hop"):** as-built −155.7° is **inside** the
>     t core (24.3° off centre); production +146.3° is **outside** it (33.7° off). So
>     "never hops / stays in t" was wrong both ways — the equilibration relaxation
>     moved 329 *out* of the t core, and it froze off-core.
>   - **Our M4 does NOT share 6c's `check_settled` NaN bug** (that bug certified
>     `[180]*100+[nan]` as settled because every NaN comparison is False). Verified:
>     our `chi1_rotamer_mobility` strips non-finite frames up front
>     (`full = full[np.isfinite(full)]`, analyze.py:1669) before any settling/
>     labelling, so a NaN frame is removed, not passed. But 6c's other proof stands
>     against our code too: the `post_settle R > 0.85` **stationary flag is powerless**
>     (R ≥ cos30° = 0.866 in-core, brute-forced min 0.8687 over 200k windows). 6c's
>     rebuilt check keeps only the **split-half drift z ≤ 3.0** as the one test with
>     power inside a core (a monotone 155→205° in-core walk gives z = 12.2 at R 0.968,
>     residency 100%); core/foreign residency are implied by the strict rule and
>     carry no information. → **delegated to a fresh Fable to port into M4** (replace
>     the powerless flag with split-half drift z, add a NaN-stripped-fraction report,
>     add `min_R_for_core()` so this mistake is checkable).
> - **BUILD-VALIDATION — 185 PINNED AT THE sp3 BARRIER (nioliv-6c flagged; I
>   investigated the restraint/equil protocol).** 6c's point: an Asn χ1 pinned within
>   a few degrees of the −120° barrier with **0 crossings in 26 ns** is not a physical
>   equilibrium — it is what a restrained or badly-minimised build looks like, and it
>   must be answered *before* any 185 metric is trusted. **What I found:**
>   - **Production is fully unrestrained** (`production.py` adds only a barostat — no
>     positional, torsional or Ca²⁺ restraint). So the barrier is **not** a leftover-
>     restraint bug. Minimization (20k iters, 10 kJ/mol/nm tol) goes downhill to a
>     minimum, not to a barrier, so it is not a minimization artifact either.
>   - **The cause is the restraint schedule + a short free tail.** `EQUIL_SCHEDULE`
>     restrains **all solute heavy atoms (including the Asn CG → χ1) toward as-built**,
>     ramping k 1000→0 over 2.6 ns, with only the **final 0.5 ns at k = 0**. 185's
>     as-built χ1 was −64.46° (m core), so it was *held near m* until 0.5 ns before
>     production and is doing a **slow m→t relaxation in free production**, caught
>     lingering on the −120° barrier at 26 ns (signed drift −55°, extreme −83°,
>     t-ward). This is a relaxation transient (or a genuine neighbour-packing minimum —
>     a finding either way), not a bug.
>   - **Consequence — 185 admissibility is now a HARD gate, not a caveat.** 185
>     descriptive metrics (M1/M2/M3) are reported **only if χ1 settles into a canonical
>     core (m or t) by end of production.** If it stays pinned at/near the barrier,
>     185 metrics are **withheld as non-equilibrium — never averaged.** If not settled
>     by 150 ns, **extend 185 production** (free, chunked — cheap) rather than redoing
>     equilibration (expensive, and the SG–SG *gate* is χ1-independent so a rebuild is
>     not justified by it). For any future rebuild, lengthen the k = 0 free-equil tail
>     (≥ 2 ns) so the engineered Asn relaxes before production — noted, not acted on,
>     because the in-flight runs are already past equilibration.
>   - **GATE AMENDMENT 2026-10-11 (nioliv-6c — "settles into a canonical core" has a
>     false-negative hole at 185, and only at 185).** 185 was built in **m** (−64.46°),
>     and at 185 *only the t rotamer faces J* (apo 7 Å: m → **J 0** [self 31, buried
>     against CD5L's own surface], barrier → J 9, **t → J 15**, back-to-m → J 0). So a
>     185 replica that relaxes **back into m** would *satisfy* a bare "settled in a
>     canonical core" rule and be reported as **J ≈ 0 = "no J occupancy at 185"** —
>     which reads as evidence against the wedge. But J = 0 at m is the rotamer the
>     builder chose, and with **0 core transitions** production never explored away
>     from it and back, so "m is the free-energy minimum" and "m is just where we
>     started" are **unidentifiable** — same number, opposite meaning. This is the
>     false-negative-looks-like-rigour class again. **Three outcomes at 185, not two:**
>     - **χ1 settles in t →** informative; J ≈ 15, the wedge is assessable at 185.
>     - **χ1 settles in m or p →** report the χ1 and **withhold the J-gap conclusion.**
>       Phrase it as *"185's rotamer was not sampled and the build chose a non-J-facing
>       one,"* **never** *"no wedge at 185."*
>     - **χ1 stays on the barrier →** withheld as non-equilibrium (as above).
>     329 needs no such split: every canonical rotamer there gives J > 0 (m 24, t 7,
>     p 12 at 7 Å), so wherever 329 settles the direction is informative. The single
>     "settled into a core" rule is adequate at 329 and **insufficient at 185.**
>   - **INITIAL-CONDITION CONTROL at 185 (decided — the only way to make 185 carry
>     weight rather than be withheld).** With 0 transitions, an m-built replica sitting
>     in m proves nothing about preference. So build a **t-rotamer variant of the 185
>     glycosylated system** (Asn χ1 forced to ≈ 180° at build) and run it alongside the
>     m-built one — an initial-condition control, same logic as the aglyco controls:
>     - t-built stays in t **and** m-built stays in m → the **build determines the
>       answer**; 185 is uninformative for the J question, stated plainly.
>     - both converge on the same well → that well is **preferred** and 185 becomes
>       informative.
>     **Decision/cost:** DO IT. Queue the t-built 185 system on **Node A after its
>     main 185 list finishes** — it reuses the already-running spot node (no new quota,
>     marginal production cost ~$15–30, well under the $600 alarm; not a surface-to-
>     Jonathan spend). n = 3 is enough (this is an initial-condition QC comparison, not
>     a gated statistic). One representative glycosylated 185 system suffices (the χ1
>     behaviour is a property of the Asn + its neighbours, not of the tree past the
>     first GlcNAc). Implementation delegated to Fable before Node A's list completes.
>   - **CORRECTION 2026-10-11 (nioliv-6c — the control reintroduces the artifact with
>     the opposite sign unless the readout conditions on the BUILD well).** The
>     "settles in t → informative (J ≈ 15)" line above was written when the only 185
>     system was **m-built**, where reaching t means it *crossed the barrier out of its
>     build well* — genuinely informative. Once a **t-built** arm exists, a t-built
>     replica sitting in t is just the build choice persisting — the *same* objection
>     that makes an m-settled m-built replica uninformative. Scored under the bare
>     t-branch it would read J ≈ 15 = "the glycan occupies the J gap at 185," the
>     flattering direction, on no more evidence than the m case. **So the readout
>     conditions on (build well → settled well), never on settled well alone:**
>     - built m, settles m → **uninformative** (build choice)
>     - built t, settles t → **uninformative** (build choice)
>     - built m, settles t → **INFORMATIVE** (left the build well)
>     - built t, settles m → **INFORMATIVE** (left the build well)
>     - either, on the barrier → **withheld** (non-equilibrium)
>     Evidence is carried by whichever arm **MOVED**, or by the comparison between
>     arms — never by an arm that stayed, whichever well that is. The symmetry is the
>     point: if "stayed where built" withholds at m, it withholds at t. The three
>     convergence readings above are all still reachable (both-stay → build determines,
>     uninformative; both-converge-t → t preferred, J ≈ 15 real; both-converge-m → m
>     preferred, J ≈ 0 real and the glycan genuinely buries against CD5L's own
>     surface); this only stops the **both-stay** case being misreported as a J-gap
>     result from the t arm. This supersedes the plain "settles in t → informative"
>     reading for the two-arm design.
>   - **PARTIAL-SPLIT RULE, pre-registered now (n = 3 per arm) so it is fixed before
>     the data (nioliv-6c):** 0 crossings in 3 replicas is consistent with a per-replica
>     crossing probability as high as 0.63 (95%), so "both stay" is only weak evidence
>     of a high barrier — but it routes to **uninformative**, so weak evidence → the
>     conservative conclusion is fine. The case n = 3 genuinely cannot resolve is a
>     **partial split** (e.g. 1 of 3 m-built cross vs 0 of 3 t-built: at true p = 0.3
>     the modal outcome is 1-of-3, indistinguishable from noise). **Rule: any split
>     short of unanimous crossing is read as uninformative — folded into the both-stay
>     branch.** This keeps the decision rule fixed in advance and errs toward
>     withholding. Calling a partial result would need n = 6 per arm; **not worth the
>     spend** — 185 is a descriptive metric and the SG–SG gate is χ1-independent.
>   - **BUILD-FLOW ORDERING (pre-registered 2026-10-11, before the control runs;
>     implemented in commit `ea0e9ab`, system `site185_man5_tbuilt`).** The chi1 force
>     is applied in `attach_glycan.py` **before** the glycan clash scan
>     (`refine_torsions`), not after. Both arms then run the *identical* protocol --
>     "pick the least-clashing glycan pose **given** the Asn rotamer" -- and differ
>     only in the input rotamer. Forcing *after* the scan would instead hand the
>     t-built arm a glycan pose optimised for the *m* rotamer, i.e. jammed into the
>     protein; the minimiser relieving that clash could push chi1 back toward m and
>     **manufacture a false "built-t -> settles-m = INFORMATIVE" reading** whose true
>     cause is clash relief, not a rotamer preference -- a flattering artifact, the
>     opposite sign to conservatism. "Before" is the conservative choice: it refuses
>     to invent an informative result. **Read correctly:** chi2 and the glycosidic
>     torsions chosen by the scan may differ between the m- and t-built arms; that is
>     **not** a confound but the correct behaviour (a genuine t-built glycan adopts a
>     t-appropriate pose) -- the arms share the protocol and differ only in input.
>     `force_chi1` is a rigid rotation of the CB subtree about CA->CB with the
>     backbone fixed, verified to set chi1 to exactly 180 deg and preserve all
>     internal bond lengths/angles to ~1e-15 A (selftest
>     `scratchpad/test_force_chi1.py`).
>   - **No systematic equilibration bias (nioliv-6c tested and discarded, recorded so
>     it is not re-derived):** the restraint-to-as-built ramp does **not** push both
>     sites away from J. The two move in **opposite** directions — 185 went 0 → 9
>     (toward J), 329 went 22 → 1 (away) — so the 329 collapse and the 185 relaxation
>     are independent consequences of where each was built, not a shared false-negative
>     bias. Nothing to correct across arms.
> - **DISCARD DECISION (185-specific, pre-registered before the mutant arms are
>   analysed).** The fixed `ANALYSIS_DISCARD_NS = 10` ns is **too short for 185**: its
>   χ1 was still transiting m→t at 32 ns, and backbone RMSD plateaus long before a
>   glycan-bearing χ1 does. So for 185 (and any replica M4 flags as not-yet-settled)
>   M1/M2/M3 are computed only on the **χ1-stationary window**: discard until the
>   per-replica M4 settling time (χ1 entered and remained in its terminal well). If a
>   replica's χ1 has not settled by 150 ns, **extend it** (free, chunked) or report
>   that replica's 185 metrics as non-stationary — never average the relaxation
>   transient. 329 was built in-well and uses the standard discard.
>   - **t_settle self-check (nioliv-6c, 2026-10-11):** M4 asserts, on the
>     **post-settle** window, mean resultant length **R > ~0.85** and circular mean
>     **near 180° (t), not near −120°**. A monotone transit and a static m/t mixture
>     both give low R (a 47/53 t/m split reproduces the retired −117° at R = 0.54),
>     so a post-settle R ≈ 0.54 means t_settle has **not actually settled** — a
>     cheaper failure signal than re-inspecting the time series. (R as a general
>     pinned-vs-bimodal discriminator is *not* used — it cannot separate transit from
>     mixture; it is used only as this post-settle gate.)
> - **Vindication, narrowed.** The spot-check establishes **NOT FROZEN** at 185
>   (worst case ruled out — genuinely good). It does **not** establish "the trajectory
>   is the weighting": that needs the per-replica occupancies to converge (repeated
>   transitions, or consistent terminal wells across replicas), which one drift out of
>   the build well over 30 ns does not show. Open until the n-replica 150 ns M4 lands.

## Compute and cost (honest range)

> **WITHDRAWN 2026-10-10 (measured). The table below is stale in both throughput
> and scope; kept for the audit trail.** Measured throughput is **318.9 ns/day**
> on the g5.xlarge A10G (HMR, 4 fs), not the 50–90 ns/day guessed below — the
> guess was ~4× too pessimistic. And the run is no longer "2 systems × 3 replicas":
> the authorized configuration (post-review, 2026-10-10) is **8 reduced-arm
> systems at n=6 + a 3-system bonded QC subset at n=3, 150 ns**, ≈ **$380 all-in**
> at $0.52/hr spot (≈ $0.039/production-ns). Unit figures: reduced arm 8×6×150 =
> 7,200 ns; bonded 3×3×150 = 1,350 ns; ~8,550 production-ns total. Wall clock is
> the binding constraint, not money: ~28 GPU-days ≈ 28 days on one g5.xlarge,
> ~9 days on three — confirm the G/VT spot quota is ≥12 vCPU before launch. The
> "$100–150" framing below was the original 2-system exploratory scope and no
> longer applies. See `md/pipeline/launch_aws.md` for the live cost arithmetic.

> **LAUNCHED 2026-10-11 (actuals). The matrix is running.** WT reduced (n=6, the
> gating phase) on one on-demand g5.xlarge; the other 7 reduced systems + the
> 3-system bonded QC subset on **2** spot g5.xlarge (persistent + stop, `@reboot`
> auto-resume, us-east-2b, MaxPrice $0.60). The G/VT spot quota stayed at 8 vCPU
> (2 instances, not the 3 hoped for above), so ~12 days wall, not ~9. Root EBS
> grown 75 → 150 GB per spot node (trajectories would otherwise ENOSPC ~day 5).
> Projected **~$366 all-in** at default n (reduced 6 / bonded 3), under the $600
> budget alarm; the high-CV branch (all reduced → n=10) would reach ~$546, still
> under the alarm. Spot interruptions are being absorbed by checkpoint-resume with
> ≤100 ps lost each.

System size: minimal (CD5L + 1 mu Fc + J + glycan + water + ions) ~80-120k atoms;
fuller system ~180-220k atoms.

| Item | Minimal system | Note |
|---|---|---|
| Throughput, A10G (AWS g5.xlarge), OpenMM | ~50-90 ns/day | ~100k atoms |
| Exploratory set | 2 systems x 3 replicas x 175 ns = 1,050 ns | WT + 1 mutant |
| GPU-days at ~75 ns/day | ~14 GPU-days | |
| On-demand g5.xlarge (~$1.0/hr) | ~$340 | |
| Spot g5.xlarge (~$0.30-0.40/hr) | ~$100-135 | ~70% cheaper, interruptible |

So: roughly **$100-150 on spot** for a two-system, three-replica exploratory run;
less if trimmed to a single mutant and shorter trajectories, more if the fuller
system or extra glycan sizes are included. This matches the "$50-250 for a short
exploratory trajectory, several hundred for anything statistically convincing"
framing in `docs/queue.md`. Local GPU is not an option: the workstation's AMD RX
6750 XT has no CUDA, and OpenMM-HIP on a consumer AMD card is not worth the setup
risk for a one-off.

## What this still cannot tell us

Carried over from `docs/alphafold3-analysis-plan.md`, still true:

1. It is a classical force-field prediction over a finite trajectory, not proof.
   It shows the wedge is plausible or implausible, nothing stronger.
2. It cannot tell us whether the glycan is actually installed in a real cell
   (occupancy is wet-lab only).
3. It is the human system. Whether the wedge transfers to cats is a separate
   question requiring the feline template model.
4. It says nothing about whether a glycan-wedged CD5L retains kidney-protective
   function (the separation-of-function question) or anything about in-vivo
   behavior.

## Guardrails

- The standing project rule (`docs/queue.md`): the expensive tier --
  **constant-pH MD and alchemical free energy** -- must not be funded before a
  bench result says pH or calcium does anything. This plan is deliberately the
  cheaper tier: plain equilibrium MD of the glycan wedge, a different question
  from pH/calcium. It is not barred by that rule, but it is still real money spent
  on a mechanism no bench result has yet shown is real. That tension is Jonathan's
  call, not mine to resolve by spending.
- Nothing in this plan runs until Jonathan says go and sets a budget.
  **[Updated 2026-10-10]** Jonathan gave the go and authorized the spend: full
  both-arms (bonded + reduced) x all 5 systems, ~$585 all-in at the measured
  spot price (~$0.52/hr, ~30% over the $0.40 assumption; see md/pipeline/launch_aws.md).
  A $600 budget alarm is set. A human WT smoke run is live on one on-demand
  g5.xlarge and has already caught a tleap disulfide-bond build bug (under fix);
  production spot runs are gated on that fix proving out plus a post-smoke
  cost-confirmation checkpoint. This bullet's original "nothing runs" state no
  longer holds.

## Sources

- Wang et al., Nat Commun 15:8397 (2024). Cryo-EM human CD5L-IgM. PDB 8WYR, 8WYS.
- Chen/Ishii et al., Nat Commun 15:9387 (2024). Independent cryo-EM, BSA values.
- CHARMM-GUI Glycan Reader & Modeler: Park et al., Glycobiology 29:320 (2019).
- CHARMM36m: Huang et al., Nat Methods 14:71 (2017).
- OpenMM: Eastman et al., PLoS Comput Biol 13:e1005659 (2017).

## Results — WT-reduced internal pilot (2026-10-13)

First pre-registered deliverable of the MD gate: the WT-reduced arm at n=6,
which fixes (a) the internal-pilot sizing decision, (b) J-admissibility, and
(c) the WT SG-SG baseline the mutant arms will be compared against. **This is
NOT the M4 pass/fail gate** — that stays pending the two mutant arms (site185,
site329), each mid-flight toward their replica count.

**Provenance / integrity (verified before any value was read as actionable).**
Analysis by the committed `analyze.py` (md5 `311da58918db0a2d17ae1859e992c0b8`,
the build reviewed in Fable pass `a89d339`). A single coherent run (pid 231897)
wrote all six `replicaN.json` plus `summary.json`, mtimes monotonic
15:33→17:00:43 UTC, all after the run start 15:14:49 UTC; the six log encounter
fractions match the six JSON values exactly; pre-flight passed (n_replicas=6,
replicas=[1..6], all ns_per_replica=140, n_pairs_M_J=40 in each replica, only
the benign mdtraj `atom_indices not monotonically increasing` warning — no box /
non-orthorhombic warning). A concurrent queue-triggered run completed the same
six replicas with identical values; because it ran the same code over the same
trajectories this is a determinism/consistency check, **not** independent
evidence, and is not claimed as such. CV and J-admissibility recomputed by a
standalone script with a passing selftest and re-verified adversarially in a
fresh Fable pass (`af69a98`): arithmetic and both decisions confirmed, no
numeric corrections.

**WT SG-SG <4.0 Å encounter fraction, n=6 (reduced):**

| replica | encounter fraction | SG-SG distance (Å, mean±sd) | native M-L | native M-J |
|--------:|-------------------:|----------------------------:|-----------:|-----------:|
| 1 | 0.01421 | 9.08 ± 1.76 | 0.288 | 0.790 |
| 2 | 0.00171 | 8.71 ± 1.44 | 0.440 | 0.685 |
| 3 | 0.00443 | 11.25 ± 3.13 | 0.194 | 0.770 |
| 4 | 0.07964 | 5.91 ± 1.26 | 0.259 | 0.776 |
| 5 | 0.00079 | 9.66 ± 1.76 | 0.284 | 0.787 |
| 6 | 0.02807 | 7.49 ± 1.90 | 0.341 | 0.773 |

mean = 0.0215, median ≈ 0.0093, sd(ddof=1) = 0.0303, min 0.00079 / max 0.07964
(max/min ≈ 101×). The WT gate contact is **rare and bursty**: most replicas
~0.001–0.03, one at 0.08; the SG pair sits 6–11 Å apart on average.

**Sizing decision (pre-registered trip-wire).** CV = sd/mean (ddof=1) = **1.41**
(ddof=0: 1.29). The rule is CV ≤ 0.30 → stay n=6, else → n=10. The trip-wire
fired **decisively** — ~4× the threshold, and the branch is unchanged under
either ddof convention. **Decision: n=10 for the WT arm AND all mutant reduced
arms.** Read this as a threshold crossing, not a precise dispersion statistic:
CV on 6 draws of a right-skewed, zero-bounded quantity is itself noisy; the
pilot's job was to detect that n=6 is too noisy to pin the WT mean, and it did.

**J-admissibility (pre-registered).** WT CD5L-J native-contact fraction ≥ 0.70
in ≥ 5/6 replicas, else the J-occupancy claim is withdrawn in-place. Observed
5/6 pass (sole miss: replica 2 at 0.685, 1.5 pts under the line). **ADMISSIBLE —
J-occupancy claim stands, but the margin is thin: one borderline replica carries
it, so the claim is admissible rather than robust.**

**Caveats that travel with this result.**
1. Pre-registered: a FAIL of the eventual M4 gate is uninformative for true drops
   below ~65–70% at n=6 (power/margin limitation, not a refutation); the ≥50%
   threshold is NOT lowered on account of it.
   **[Amended 2026-10-13, flagged by nioliv-6c]** The ~65-70% figure came from the
   *planning-stage* CV (0.15-0.40), not the observed distribution, so it is
   PROVISIONAL and withdrawn pending 6c's reviewed restatement against the observed
   variance -- do not quote ~65-70% as the operative bound until replaced. Relatedly,
   the MWU power table in `analysis/mwu_gate_power.py` must NOT be read at the observed
   CV=1.41: its Gaussian model (sigma=mu*cv) puts ~24% of mass below zero there and is
   valid only at the planning CVs; its MWU machinery is correct, only the distributional
   model fails.
2. n=10 improves resolution but does **not** guarantee the Mann-Whitney gate
   powers: MWU gains in rank separation, not in taming this variance, so if the
   mutant arms are similarly heterogeneous the test may still be fragile. When
   the mutant arms land, inspect per-replica spread, not just the mean drop.
3. The n=6 WT trajectories live only on EBS `vol-0acb4101b92b7abc4`; the scoped
   AWS user cannot `ec2:CreateSnapshot`, so there is no snapshot insurance — the
   WT node must not be terminated while those trajectories are the only copy and
   r7–r10 are still to run.

**Length-vs-n diagnostic (half-length test, 2026-10-13; proposed by nioliv-6c, run
locally from the on-disk per-frame SG-SG series, no new compute).** Splitting each of
the six WT replicas into two 70 ns halves and recomputing the encounter fraction gives
a CV ratio (12 half-length vs 6 full-length, ddof=0 to avoid the sample-size-correction
artifact) of **1.04** -- flat, not sqrt(2). The WT dispersion is therefore
**between-replica initial-condition variance, not within-replica burst noise**:
trajectory length is not a lever, only replica count moves the CV -- consistent with
the n=10 branch. But the per-half breakdown is sharper than the ratio alone: in replicas
1, 2, 3 and 5 **every <4 A contact falls in the first 70 ns and there are zero in the
last 70 ns**, while replica 4 stays high in both halves and replica 6 rises. The spread
is replicas committing to a "contacting" vs "separated" state, with a probable
starting-structure transient in the separated ones -- raising (a) whether 10 ns discard
is adequate and (b) that n=10 may be necessary without being sufficient for the MWU,
the signal being bimodal-ish across replicas rather than a stable rare-contact rate.
Flagged to 6c for the power verdict; selftested, not yet independently Fable-reviewed.

**[Corrected 2026-10-13, per nioliv-6c's review + per-replica contact timing.]** Two
corrections to the paragraph above, plus the reframing they force. (i) The CV-ratio
inference -- "between-replica, not burst; length is not a lever" -- is WITHDRAWN. A
half-length CV ratio is only informative for a stationary series, and this one is not
(4/6 replicas go from nonzero in the first half to exactly zero in the second), so the
flat 1.04 conflates a time trend with the sampling question and is uninformative about
the length lever rather than evidence against it. (ii) The "starting-structure transient
in the separated ones" label fits only r1 (contacts at 10-22 ns absolute) and r3 (28-31
ns); r2 (39-69 ns) and r5 (42-71 ns) are genuine MID-trajectory contacts, not build
relaxation, that simply did not recur in the last 70 ns, while r4 (12-150 ns) and r6
(18-146 ns) contact throughout. A longer discard would rescue r1/r3 but not r2/r5.
THE REFRAMING (6c): the full-window encounter fraction is ZERO-INFLATED -- treating the
transient-free last 70 ns as stationary gives 0,0,0,0.084,0,0.039, four exact zeros. Two
consequences: (1) the full-window statistic is contaminated toward CONFIRMING the
hypothesis, because if mutants (built with the wedge already in place) carry a shorter
build transient, an apparent drop could be a difference in transient lifetime, not
encounter rate -- a false-positive path opposite in sign to the frozen-rotamer limit in
the evaluation doc, and a 10 ns discard cannot remove a transient still live at 20-30 ns;
(2) a mutant cannot go below zero, so attainable rank separation is capped by the WT zero
fraction, and under zero-inflation the required n is governed by the share of
no-contact replicas (which 6 replicas pin poorly), not by CV -- n=10 sits in an interval
spanning both "more than enough" and "unreachable". Possible cheap fix under evaluation
by 6c: re-specify the gate on a CONTINUOUS statistic (min or low-percentile SG-SG distance
over the last 70 ns), which carries no tie mass and escapes the ceiling. Last-70 ns
min-distance per replica (r1..r6): 6.35, 5.87, 7.51, 3.13, 6.19, 3.14 A -- continuous and
separated. The caveat-1 FAIL-bound restatement stays deferred to 6c's reviewed verdict
(withdraw-in-place once, not twice). Full tables: scratchpad/wt_tail_stats.py output.

**[Re-corrected 2026-10-13, nioliv-6c withdrew its own zero-inflation claim.]** The
"ZERO-INFLATED / ceiling / n spans more-than-enough to unreachable" reframing above is
WITHDRAWN -- it was a property of the last-70 ns window 6c and I constructed, NOT of the
pre-registered gate. The pre-registered statistic is the FULL analysed window (abs
10-150 ns), and there WT has ZERO exact zeros across all six replicas (minimum 11 contact
frames of 14000). No zeros -> no ties -> no ceiling. Against TOTAL abolition a mutant arm
at exactly zero versus an all-positive WT arm is perfect separation (U=0, two-sided
p=2/C(20,10)=1.1e-5) and passes essentially always -- the opposite of the 21% the
withdrawn claim implied. The gate's actual limitation is different: it cannot resolve a
MODEST drop -- a continuous rank-overlap limit, 6c's unreviewed estimate ~11% power at a
true 50% mean drop at n=10. That is the governing number and it is what caveat-1's FAIL
bound must eventually carry; the restatement stays deferred to 6c's reviewed verdict.
Still correct and retained: the CV-ratio-inference withdrawal, and the transient-label
correction (per-replica start into the analysed window r1 0.08, r4 1.79, r6 7.57, r3
17.77, r2 29.16, r5 32.13 ns -- only r1 is cleanly build-relaxation; the
false-positive-via-transient path is confined to r1 and arguably r3). Restricting to a
late window is what CREATES zero-inflation and also discards the genuine r2/r5 excursions,
so it trades one bias for another rather than cleaning anything up.

**Where this leaves the n=10 decision (6c's replacement analysis, `analysis/sgsg_distance_gate_power.py`, UNREVIEWED).** The continuous last-70 ns distances give a physical angstrom effect size. Two mechanisms, both fitted to WT alone and indistinguishable from on-disk data: (A) the wedge shifts every replica outward -- n=10 resolves a ~2.92 A shift at 80% power on the min statistic, and the curve is shallow (n=6 needs 3.22 A, n=16 gets 2.48 A); (B) the wedge only flips basin assignment (2/6 contacting -> 0/6) -- n=10 gives 23%, n=16 36%, n=24 52%, a binomial limit no statistic repairs. 6c's 2.92 A is an order-of-magnitude figure, not a spec (bootstrapped from six values with a 2/6 basin split, 95% CI [0.04,0.78], on late-window values that under-count r2/r5). **Recommendation (6c, and I concur): do NOT commit r7-r10 yet. The first mutant replicas -- already running for free on nodes A and B -- are the experiment that discriminates A from B and answers what the WT pilot structurally could not. Read them first; commit r7-r10 (or a re-spec) after.** Any gate re-specification onto a continuous statistic remains a post-hoc change to a pre-registered definition, requiring a dated amendment with Jonathan's sign-off; the >=50% threshold stays.

## Reviewed verdict and pre-registration status (2026-10-13, nioliv-6c's two Fable reviews complete)

Both reviews reproduced every published number with no arithmetic defect; everything
overturned was framing. This block supersedes the unreviewed figures above where they
conflict, and pins the specifications that must hold before any mutant arm is read.

**WITHDRAWN: the ~11% "gate power" headline, in either direction.** It was the pessimistic
corner, not a bracket: all of 6c's modelled mechanisms held the mutant's distributional
SHAPE equal to WT's, and the one labelled "most favourable to MWU" measurably was not
(AUC 0.612 vs the multiplicative 0.611). A blockade -- a fraction of replicas driven to
exactly zero, which is what a steric wedge physically implies -- satisfies the same
pre-registered 50%-drop definition and gives ~40% at n=10, not 11%. Across mutant shapes
that ALL satisfy the gate definition, power at n=10 spans roughly **1% to 99%**. The real
finding is therefore a **pre-registration mismatch, not a power number**: the effect size
is defined on the MEAN and tested with a RANK statistic, and those are not linked, so
"the power of this gate" is not a well-defined quantity. No single percentage should be
quoted for it.

**CAVEAT-1 FAIL BOUND, restated (replaces the PROVISIONAL marker and every ~65-70% figure
for the FAIL interpretation).** A FAIL is uninformative because the gate's power is **not
identified by six WT replicas**: at a true 50% drop it is anywhere in ~1%-99% depending on
the mutant's distributional shape, and at the ~65-70% the plan claims the run is powered
for, it is 26% (multiplicative shape) to 69% (blockade shape). The limitation is
**mechanism-dependent, not n-dependent**; adding replicas does not resolve it. The >=50%
biological-significance threshold is unchanged.

**CORRECTED (wrong sign; this had been relayed to Jonathan and was wrong): the build
transient does NOT bias toward a false positive.** Both arms are built from the same 8WYR
geometry through the same restrained equilibration, so a shared early head DILUTES both
equally: with observed = a + (1-a)*s, at a=0.01 a true 100% drop reads 66.9% and a true
50% drop reads 33.4% -- i.e. it pushes toward FAIL, not toward confirming. A false positive
would require the head DURATIONS to differ between arms, which was never established.
Measured baseline inflation is +5.2%, and 83.6% of the full-window WT mean comes from r4
and r6 -- the two replicas whose second half ROSE (x1.11 and x2.25), which a decaying
transient does not predict. The earlier "contamination toward confirming" claim (mine, via
6c) is withdrawn.

**Root cause CONFIRMED and shared with evaluation-doc thread 5 (frozen chi1).**
`EQUIL_SCHEDULE` restrains all solute heavy atoms toward as-built geometry (SG-SG 2.04 A in
8WYR) with only the final 0.5 ns free. Frozen rotamers and a decaying contact head are one
artifact of one schedule; thread 5's fix (free tail >= 2 ns) covers both -- one fix, not
two. Recorded, not acted on now; it would require re-running and is not triggered by this
pilot.

### Pre-registration items that must be PINNED before any mutant arm is read

1. **Gate p-value = EXACT PERMUTATION two-sided (reaffirmed; matches line 271).** 6c's power
   scripts used a tabulated no-tie critical value with mid-rank U, which is CONSERVATIVE
   under the tie-heavy atoms the wedge predicts (measured two-sided size 0.020 vs nominal
   0.043), costing 1-2 points of real power. The pre-registered test (exact permutation p)
   is the better-behaved one. **Nothing in the repo computes the gate p-value yet (no
   mannwhitneyu/permutation call anywhere).** The evaluator must be built and Fable-reviewed,
   using the exact permutation two-sided p, BEFORE the first mutant arm is analysed --
   ownership to be pinned with 6c to avoid a two-writer collision.
2. **Analysis window stays pinned at `ANALYSIS_DISCARD_NS = 10.0` (fail-open path).** p0 is
   0/6 at the pre-registered 140 ns window and 4/6 at a 70 ns window, so the window choice
   alone can flip the gate outcome. It must NOT be chosen after mutant data lands. If the
   transient argument is ever to move it, the discard must be set in advance from a
   per-replica head-decay fit on the on-disk WT series, not after seeing mutants.
3. **MULTIPLICITY across the two gated sites (NEW defect, needs a dated amendment +
   Jonathan's sign-off).** Sites 185 and 329 each carry the same gate with no family-wise
   control, so P(at least one passes | H0) is 0.098 at nominal alpha / 0.085 at the exact
   test's attained size -- not 0.05. This fails open in the hypothesis-flattering direction
   (the project's documented failure mode) and argues for LESS confidence in a PASS, so it
   is a tightening, not a loosening. Proposed fix (pending Jonathan): family-wise control
   across the two sites (e.g. Holm, or alpha/2 per site). This is distinct from the plan's
   existing point-3 multiplicity note, which covers multiple METRICS within one site, not
   the two SITES.

### Options for Jonathan (pre-registration window open NOW, before any mutant arm is read)

- **Declare a continuous SECONDARY statistic now, as pre-registered, with its own floor --
  do NOT substitute it for the primary gate.** The best candidate (per the review) is a
  per-replica mean of a SOFT encounter indicator, mean_frames 1/(1+exp((d-4.0)/0.5)):
  continuous, tie-free, structurally positive in every replica (so zero-inflation cannot
  arise), not hostage to a single extreme frame, and it REDUCES to the <4 A encounter
  fraction as the softening width -> 0, so it is the natural continuous relaxation of the
  pre-registered quantity rather than a different question. (A per-replica MINIMUM distance
  was considered and is weaker -- an extreme-value statistic over ~14000 autocorrelated
  frames; p1/p5 percentiles in A are an interpretable second choice.) **Critical:** the
  >=50% threshold does NOT transfer -- 50% of a soft indicator or a percentile in A is a
  different biological claim, so adopting one means specifying its floor NOW, in advance;
  doing it after seeing mutant data would be a breach. Keep <4 A / >=50% as THE gate.
- **One-sided MWU: considered and DECLINED (on record).** It nearly doubles power (n=10:
  19.2% one-sided vs 11.4% two-sided) and the >=50% conjunct already imposes direction, but
  it is a loosening of a pre-registered two-sided test -- exactly the change the
  never-soften rule exists to prevent. Not adopted.

**Direction-of-error note (per Jonathan's standing rule).** All five of 6c's framing errors
this episode -- the ~11% headline, the zero-inflation ceiling, the transient false-positive
sign, the "most-favourable" mechanism, and the conservative tabulated test -- leaned toward
"don't spend / the result is weaker than claimed." Restraint arguments are the
under-scrutinised subset by that rule, which is why they were put through two reviews before
reaching Jonathan. Stated here so the direction is visible, not buried.

**Bottom line unchanged:** there is no n=10 spend decision to make now; the first mutant
replicas (running on A and B) are the discriminating experiment; default -- mutants running,
no r7-r10, WT node stopped -- is correct with zero action needed. The pinning items (1-3)
and the two options are what need attention before those replicas are read.

## Gate evaluator committed and reviewed; WT null calibration recorded (2026-10-13)

The pre-registered gate evaluator is now committed (`md/pipeline/gate_eval.py` +
`gate_eval_selftest.py`, commit cd0d34e): exact-permutation two-sided MWU, doubled-integer
mid-rank U, Fraction p, drop vs the OBSERVED WT mean, window/provenance fail-closed, 86
selftests passing.

**Review provenance (honesty line, per the standing never-soften rule).** The evaluator had a
builder plus TWO independent adversarial reviewers with fresh context (nioliv-6c and a second
fresh agent); both cleared it SAFE TO COMMIT, and the second reproduced the null against scipy
1.17.0 and its own enumeration to machine precision, independently confirming two items 6c had
initially mis-specified (the symmetric two-sided convention; that low H0 size at heavy ties is
correct conservatism, not a bug). **Both reviews were Opus; there was NO Fable review (Fable
out of credits this session).** Jonathan's standing note rates Fable above Opus for code and
review, and this episode is a live demonstration: 6c made five framing errors and three
selftest-spec errors on this material, self-caught the spec ones, and the Fable reviews earlier
had caught framing errors the Opus self-reviews did not. **Therefore Fable review of the
committed evaluator is REQUIRED before its verdict is read on any mutant arm.** If credits
refill before the arms are analysable (likely on current timing) this costs nothing; if not, it
is Jonathan's call -- read the gate on Opus-only review, or wait -- and must be surfaced to him,
not absorbed by default.

**Two-sided convention adopted (symmetric).** The decision p is the symmetric form
`p = min(1, 2*min(lower, upper))`, exact size 0.0411 (n=6) / 0.0433 (n=10) at 0% ties. The
directional doubled-tail is emitted as a DIAGNOSTIC only, not a decision input. On any case that
can PASS, the >=50% drop already fixes direction, so the two conventions give identical verdicts;
the symmetric form is the statistically correct two-sided test.

**WT-vs-WT 3-vs-3 self-calibration (true null, from the six real WT replicas).** Ten unordered
splits, two-sided p = [0.70, 0.70, 0.20, 1.00, 0.40, 0.40, 0.70, 1.00, 0.10, 1.00]; 0/10
significant, 0/10 gate PASS. At n=3 the attainable two-sided p floor is 2/20 = 0.10 > alpha, so
a 3-vs-3 null cannot be significant by construction (exactly one split attains the floor).

**The >=50% drop condition is NOT an independent filter on this distribution -- the MWU carries
the gate.** Across all 20 ORIENTED 3-vs-3 assignments of the six real WT replicas (true null),
**7 (35%) clear the >=50% drop floor by themselves** (the seven realised drops: 0.943, 0.851,
0.822, 0.812, 0.689, 0.652, 0.639). Independently recomputed this session. CONSEQUENCE for
reporting: a PASS must NEVER be written up as "cleared the 50% drop AND was significant" as if
two independent hurdles were cleared -- on WT-like variance the drop floor is nearly free and the
significance test does essentially all the discrimination.

**Mechanism-dependent power -- concrete illustration (3e).** A UNIFORM multiplicative reduction
of every WT replica, gated at n=6 (independently reproduced this session): 90% drop -> p=0.0649
FAIL; 92.7% drop -> p=0.0649 FAIL; 95% drop -> p=0.0152 PASS. Even a 95% uniform reduction sits
near the boundary at n=6, because WT's two smallest replicas (0.00079, 0.00171) stay below the
shrunken larger mutant values and preserve rank overlap. This is the concrete face of the earlier
finding that "the power of this gate" is not a single well-defined number -- it depends on the
mutant's distributional SHAPE, not just its mean.

**Zero-inflation finding locked into the suite.** The 5b selftest now pins the zero-inflation
boundary by exact enumeration (all-zero mutant vs WT holding k exact zeros, implemented
p == 2*C(n+k,n)/C(2n,n); boundary k=1 at n=6, k=5 at n=10), so the ceiling that caused repeated
confusion this episode is now a permanent regression check rather than something to remember.

## Results — M4 gate, both mutant arms at n=6 (2026-10-14)

This complex is the **human** CD5L–IgM minimal complex (8WYR; O43866 numbering), not
the feline system — the feline program is pre-registered to wait on this human run (line
43). Both reduced-arm mutant systems (site185_man5, site329_man5) finished their six
replicas and were evaluated with the committed, pre-registered
`gate_eval.py` (md5 `3164142b5c09c5e3d21c85f4933b605c`, exact-permutation
two-sided MWU) against the n=6 WT-reduced baseline. **Both arms FAIL the pre-registered
gate** (both conditions, on both arms). The point estimates are *increases* in the SG–SG
<4.0 Å encounter fraction, but — see the correction block below — **the increase is not
itself statistically significant, and at site 185 the data do not exclude a true ≥50%
drop.** FAIL is the decisive, actionable result; "the wedge raises the encounter" is not.

| arm | per-replica encounter fraction (<4.0 Å) | mean | median | drop vs WT | indicative drop CI95 | exact 2-sided MWU p (increase-tail) | gate |
|---|---|---:|---:|---:|---|---:|---|
| WT-reduced | 0.01421, 0.00171, 0.00443, 0.07964, 0.00079, 0.02807 | 0.02147 | 0.0093 | — | — | — | baseline |
| site185 | 0.00836, 0.00843, 0.00000, 0.14079, 0.02079, 0.27436 | **0.07545** | 0.0146 | **−251%** (×3.5) | [−19.20, **+0.674**] | 0.589 (0.294) | **FAIL** |
| site329 | 0.04493, 0.18986, 0.01564, 0.05036, 0.00471, 0.03093 | **0.05607** | 0.0379 | **−161%** (×2.6) | [−14.22, +0.318] | 0.132 (0.066) | **FAIL** |

The indicative drop CI is `drop_ci95_indicative` from gate_eval (replica-level percentile
bootstrap of a ratio; labelled by the tool as indicative-only, realised coverage ~0.90 <
nominal, so the honest interval is *wider*). At **site 185 the upper bound +0.674 exceeds
0.5** — the data are compatible with a true ≥50% drop there; at 329 the interval ([…,
+0.318]) excludes it. U_mut = 22 (185), 28 (329).

**[Corrected 2026-10-14, per a fresh Fable 5.1 adversarial review (independent recompute,
three agreeing paths + green selftest; it confirmed the FAIL and could not break it, but
flagged the framing below as overstated).** My first write of this section (see git
history) called the result "decisive **and in the WRONG DIRECTION**" and stated plainly
"the Man5 glycan wedge at 185 and at 329 does not suppress the … encounter; the sampled
mutant ensembles contact at least as often as WT." That direction/scientific claim is
withdrawn as overstated — the never-soften rule cuts both ways, and this was over-claiming
a clean refutation. What survives and what changes:

- **FAIL is decisive and safe to act on.** Independently reproduced: both arms fail both
  conditions, verdict matches gate_eval exactly. mutant_mean > WT_mean fails condition (i)
  trivially.
- **The *direction* (an increase) is NOT significant.** The increase-tail one-sided p is
  0.294 (185) and 0.066 (329) — neither reaches 0.05. "Both arms FAIL" is supported; "the
  wedge raises the encounter" is not, and must not be stated as fact.
- **Site 185's "increase" is tail-dominated and fragile.** r4 (0.141) + r6 (0.274) supply
  91.7% of its mean; **4 of 6** site-185 replicas sit *below* the WT mean and one is exactly
  0.0 (WT has no zeros). Delete those two replicas and site 185 becomes a **+56% drop** (it
  would pass condition i). An "increase" whose sign reverses on removing 2 of 6 points is
  not a "large, consistent margin." (The WT arm has the same pathology — 83.6% of its mean
  from r4+r6 — so this statistic is tail-dominated in *every* arm at n=6; that, not the
  wedge, is why n=6 cannot pin a mean here.)
- **Ranking was inverted.** Site **329** is the better-supported wrong-direction arm
  (median ×4.1, 5/6 above WT median, still ×1.12 after leave-two-out, drop CI excludes 0.5);
  site 185 is the *weaker* one despite its larger ×3.5 headline. Do not lead with 185's
  magnitude as if magnitude were evidence.
- **Caveat-1 (lines 1070–1076) was mis-paraphrased.** It says the gate's power is
  "mechanism-dependent, not n-dependent" (1%–99% by distributional *shape*), not "small true
  drops." The physically expected blockade shape (a fraction of replicas driven to zero,
  line 1062) is weakly *present* at 185 (one exact zero). So "no mutant distributional shape
  consistent with a ≥50% mean drop is anywhere near this data" was wrong and is withdrawn.]**

**The n=10 (r7–r10) decision is now LIVE.** The WT CV=1.41 trip-wire fired on 2026-10-13
and pre-registered n=10 for all reduced arms (line 955, an unconditional decision — **no
Jonathan sign-off is on record**); r7–r10 was then deferred *on agent recommendation* (6c
line 1050, my concurrence; Bottom line 1147–1150) to read the free-running n=6 mutant arms
first. That read is now done. Adding four replicas per arm **cannot plausibly** rescue a
PASS: a predictive simulation (keep the 6 observed, draw 4 per arm from a lognormal fitted
to that arm, apply the full gate at n=10) gives **P(PASS) < 5e-6 at both sites**. Note the
binding guard is the **MWU rank condition**, not the drop magnitude — the ≥50%-drop
condition *alone* still flips with ~1% probability at n=10 (185) / ~1.4% (329); it is the
rank test that never clears. **Recommendation (mine): do NOT commit r7–r10 — it would spend
compute to confirm a FAIL that n=10 cannot plausibly overturn. Spend decision, Jonathan's.**

**Downstream consequence (the larger spend decision).** Line 43 pre-registers that the
feline MD program waits until the human run shows the wedge is worth pursuing. A double-FAIL
of the human gate is the trigger for that gate, so the implication for the feline arm — not
just r7–r10 — is what needs Jonathan's decision.

**Provenance / integrity (per the standing audit-trail rule; two defects caught this
session before any number was read as actionable).**
- *Window enforcement (window-cap).* The mutant spot runs overshot the pre-registered
  150 ns window on restart-append (uncapped ns_analysed 140.0–140.29 vs WT's clean 140.0),
  tripping `gate_eval`'s pre-registered window-consistency guard (fail-closed — correct,
  not loosened). Fix, never-soften-compliant: each of the 12 mutant replicas was capped
  to exactly 15000 raw frames (150.0 ns) by `scratchpad/cap_trajectories.py` (topology-
  free DCD frame copy, originals untouched), into `*_reduced_capped` trees. After the
  10 ns discard this gives 14000 analysed frames = 140.0 ns, matching WT exactly. The
  cap changed only the overshoot: capped means (0.07545, 0.05607) equal the uncapped
  directional values (0.075, 0.056) to 3 dp — it enforced the pre-registered window
  without touching the science.
- *n=3 → n=6 defect (caught, corrected).* A first local re-analysis was launched without
  `NIOLIV_MD_ARM=reduced`, so `config.ARM` defaulted to *bonded* and
  `replicas_for_arm()` returned 3 — the run analysed only 3 of 6 replicas and wrote a
  summary with `n_replicas: 3`. Caught on verification (WT is n=6; a 3-vs-6 comparison
  would have been silently wrong). Re-run with `NIOLIV_MD_ARM=reduced` (replicas=6,
  BOND_TARGET_DISULFIDE=False — identical basis to WT). The reported n=6 values are from
  the corrected runs; all six replicas per arm verified written in one coherent run
  (mtimes monotonic, summary last), ns_analysed=140.0 exact, discarded_ns=10.0,
  n_frames_analysed=14000, pre-flight passed (n_replicas=6, 40 CD5L–J pairs, no box
  warning), log encounter fractions == JSON. A ~7 h machine sleep had earlier silently
  frozen an interim detached run; relaunched as harness-tracked tasks.
- Analysis by committed `analyze.py` (md5 `311da58918db0a2d17ae1859e992c0b8`). Local
  mdtraj 1.11.1 / numpy 2.4.6 venv.

**Caveats that travel with this FAIL.**
1. **Exploratory, reduced-arm, single build, n=6** (pre-registration called for n=10;
   r7–r10 deferred *on agent recommendation*, no Jonathan sign-off on record — see the
   n=10 block above). The FAIL *verdict* is robust to the n deficit (P(PASS) at n=10
   < 5e-6); the *direction* claim is not (see correction block). It is not the n=10
   pre-registration-compliant read.
2. **Evaluator source-level Fable review still outstanding (pending condition).** Both
   *source* reviews of `gate_eval.py` were Opus (Fable was out of credits when it was
   committed). The fresh Fable 5.1 pass on 2026-10-14 **independently reproduced every
   gate_eval numeric output by two non-gate_eval paths and ran the 86-test selftest green**
   — that substantially raises confidence in the *outputs*, but it was not a line-by-line
   review of the evaluator *source*. Per the standing rule the verdict is held as actionable
   pending a source-level Fable review — Jonathan's call (accept, or wait). Honest
   assessment: for this FAIL the decisive arithmetic is mutant_mean > WT_mean (independently
   confirmed: 0.0755 and 0.0561 > 0.0215), which fails condition (i) trivially; no evaluator
   defect preserving the selftests and reviews could flip it to a PASS.
3. **M4 χ1 not reported (non-gating, descriptive).** `analyze.py` declined to report the
   glycosylated-Asn χ1 on both arms because `glycan.json` records the Asn at tleap index
   417 (185) / 561 (329) while `build.json` maps the mutated residue to resSeq 416 / 560
   — a one-off index disagreement. M4 χ1 is pre-registered as descriptive-only and
   non-gating, so this does not affect the verdict; it is a record-keeping discrepancy to
   reconcile if χ1 is ever wanted.
4. **Multiplicity across the two sites (line 1111) is moot for a double-FAIL** — family-
   wise control guards against false PASSes; with both arms failing, no multiple-testing
   inflation was realised. The amendment is still owed as pre-registration hygiene but is
   not load-bearing on this result.
5. **Replica seeds are shared across arms by construction** (`production.py:61`,
   `replica_seed = base_seed + 100003*replica`, base 20261010 for every system), so WT rN
   and site185/329 rN share an RNG stream from different `equil_state.xml`. Almost certainly
   physically irrelevant across different topologies and NOT claimed to induce correlation —
   recorded only so the arms are not later mistaken for independently seeded, and because it
   is why the top-2-of-6 tail domination coincides across arms (chance of the same top-2
   pair ≈ 1/15).

Gate evaluator JSON outputs saved: `scratchpad/mutant_analysis_20261014/gate_eval_site185.txt`,
`gate_eval_site329.txt`. Independently reproduced (three agreeing paths + green selftest) by
a fresh Fable 5.1 adversarial review, 2026-10-14.

## Completing the reduced-arm matrix — build campaign (2026-10-14, Jonathan's go)

After the man5 double-FAIL, Jonathan directed: fully evaluate the remaining
pre-registered avenues before calling the wedge closed. Of the 8 pre-registered
reduced-arm systems only 3 had run (wt, site185_man5, site329_man5). Decision
(Jonathan, AskUserQuestion): build and run the **complete remaining reduced-arm
matrix at n=6** — `r183a_control`, `aglyco_185`, `aglyco_329`, `site185_complex`,
`site329_complex` — with a **build+verify checkpoint before any paid production**.
Rationale carried from the mechanism read of the man5 data: the Man5 glycan DOES
wedge (occupies the gap in 86–100% of frames, not flopping to solvent) yet does
NOT push the SGs apart (mutant SG–SG shorter than WT), so (a) the aglyco/R183A
controls are needed to attribute the increase to the mutation vs the glycan, and
(b) the bulkier complex-biantennary glycan is the untested half of the wedge
hypothesis. These are pre-registered rows, not post-hoc additions.

Infra note: both mutant spot nodes failed to start (no us-east-2b g5 spot
capacity); Jonathan authorized restarting the on-demand WT node
(i-04a1457e9d314967c, us-east-2c) to build on. Building writes only to new
`runs/<system>_reduced/` dirs; the WT trajectories (`runs/wt_reduced/`) are not
touched and no production is launched (`--skip-prod`). Build campaign launched
there 2026-10-14 ~23:38Z (`~/build_all.sh`, reduced arm, --skip-prod, no-glycan
systems first then the two complex-glycan ones). Verification of topology /
reduced-disulfide / glycan integrity + a production cost estimate to follow at the
checkpoint, before any n=6 production is committed.

### Builds complete and independently verified (2026-10-15)

All 5 remaining reduced-arm systems built rc=0 on the WT node (prep -> glycan ->
tleap -> equilibrate, `--skip-prod`, no production). Node then STOPPED. Build
metadata + the 5 prmtops pulled to `scratchpad/builds_20261015/`.

| system | target disulfide | mutations | glycan | atoms / net q |
|---|---|---|---|---|
| r183a_control | REDUCED (free thiols) | R183A | none | 79290 / 0 |
| aglyco_185 | REDUCED | R183A/V185N | none (N185 plain ASN, sequon NLT) | 79294 / 0 |
| aglyco_329 | REDUCED | F329N/G331S | none (N329 plain ASN, sequon NWS) | 79304 / 0 |
| site185_complex | REDUCED | R183A/V185N | complex biant, 9 res / 111 heavy @ NLN M185 | 79151 / 0 |
| site329_complex | REDUCED | F329N/G331S | complex biant, 9 res / 111 heavy @ NLN M329 | 79194 / 0 |

Verification was done by me and then **independently reproduced by a fresh Fable 5.1
adversarial pass** that parsed each prmtop directly (bonds, residues, charges) and
cross-checked mdtraj + build/glycan/prep JSONs. Confirmed on all five: the C191(M)/
C414(L) target pair carries free thiols with NO S-S bond (CYS not CYX, HG present),
the 14 other native disulfides are intact (CYX), the complex glycan has exactly the
pre-registered connectivity Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Gal(b1-4)GlcNAc(b1-2)Man
(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc with correct GLYCAM residue sizes and the
ND2-4YB C1 linkage, GLYCAM/ff14SB charge split sums to integer, net system charge
0.000000, topology clean. **Verdict (both passes): all 5 sound to proceed to
production.**

**Caveat carried into production analysis (raised by the Fable pass).** prep.json
records `target_disulfide_sg_sg_ang = 2.035` for every reduced system: the two free
thiols START at the deposited bonded S-S distance (a hard vdW overlap at t=0) and
spring apart on restraint release. This is topologically correct but means the
earliest frames register an artificially close SG-SG. The 2.6 ns restrained
equilibration + the pre-registered 10 ns analysis discard must cover this transient;
confirm the per-replica SG-SG distance has plateaued before the measurement window
(this is the SAME 10 ns-discard-adequacy question already open from the WT half-length
analysis, lines ~987-1050, now also pinned for the mutant arms). It biases the
early window toward MORE encounter, i.e. toward FAIL, not toward a false wedge.

**Minor, non-blocking.** site329_complex had residual clash penalty 3.42 / 23
heavy-atom contacts <2.8 A after the torsion scan (vs 0.23 / 7 for site185_complex) --
the SRCR3 site is crowded. Equilibration completed rc=0, so minimisation absorbed it;
confirm the min energy trace / min glycan-protein heavy-atom distance when that arm's
production is analysed.

Production (5 x n=6 x 150 ns = 4500 ns; equilibration already done) is held pending
Jonathan's green-light and the spot-vs-on-demand / node-count decision.

### Production launched (2026-10-15 ~02:00Z)

Jonathan green-lit production for all 5 verified systems: **start now on
on-demand, 2-3 nodes**. Launched on-demand g5.xlarge (A10G) nodes; production runs
`run_system.sh <sys> --arm reduced --skip-analysis` (resumes from the existing
`equil_state.xml`, 6 replicas x 150 ns, stops before analysis). Trajectories are
solute-only (~8.8k of ~79k atoms, 10 ps cadence, ~1.6 GB / replica) and will be
pulled off-node and re-analysed locally with the committed pipeline (analyze.py
md5 311da58918db0a2d17ae1859e992c0b8, gate_eval.py md5 3164142b5c09c5e3d2...) and
the pre-registered 150 ns cap / 10 ns discard, exactly as for the man5 arms.

Node layout (on-demand; `runs/wt_reduced` is never touched):
- **WT node** i-04a1457e9d314967c (us-east-2c): r183a_control, aglyco_185.
- **Node B** i-0237739ed518a2b6e (us-east-2c, new on-demand, 120 GB gp3): aglyco_329,
  site185_complex.
- **site329_complex** (the residual-clash build): held for a **node C**, blocked by
  the on-demand G/VT vCPU quota (8, = 2 x g5.xlarge; WT + Node B consume it).
  Quota increase 8->16 requested 2026-10-15 (case
  b11d179925c64bac911af8e32d2675c2, CASE_OPENED = manual review). If it clears, a
  3rd node runs site329_complex; otherwise it starts on the first node to free
  (~2.5 d after that node's two systems finish).

Scope ~300 GPU-h, ~$300 on-demand; ~5 days wall-clock for the 4 systems on two
nodes, site329_complex trailing unless node C unlocks. New nodes are stock Deep
Learning Base GPU AMI (no env), bootstrapped per `bootstrap_instance.sh`; the repo
+ the 5 build dirs (no trajectories) were shipped as a 107 MB tarball. These are
on-demand (no spot interruption) but a local-machine sleep cannot stop them (remote
`nohup`); monitored by poll.

What production tests, beyond confirming/refuting the man5 double-FAIL: whether the
bulkier **complex** biantennary glycan separates the SG pair where man5 did not
(the man5 wedge occupied the gap but did not push the thiols apart), and whether the
**aglyco / r183a** arms show the man5 encounter increase tracked the mutation rather
than the glycan. Direction remains non-significant from man5; these arms are
confirmatory, not a second bite at a PASS.

### Progress: first two systems complete (2026-10-17 ~22:00Z)

Both on-demand nodes have finished their **first** system (6 replicas x 150 ns each,
verified: every `prod_r1..6/progress.json` reports `ns_done = 150.0`, 9.0 GB of
solute-only DCD per system) and auto-advanced to their second:

- **r183a_control** (WT node) — **6/6 complete**. WT now running `aglyco_185` r1.
- **aglyco_329** (Node B) — **6/6 complete**. Node B now running `site185_complex` r1.

That is **2 of the 5 systems** done. No analysis has been run and no gate number is
being read: the M4-complex verdict is pre-registered to require all five systems
(r183a_control control + aglyco_185 + aglyco_329 + site185_complex + site329_complex)
before the evaluator runs. The two completed trajectory sets were pulled to the local
scratchpad (`m4complex_analysis_20261017/`, idempotent size-matched copy) to secure the
finished data; originals left on-node (disk ample). Throughput steady at ~325 ns/day.

Still outstanding: aglyco_185 and site185_complex now in replica 1 (~2.5 d each);
site329_complex not yet started — still held for node C, quota case
b11d179925c64bac911af8e32d2675c2 still CASE_OPENED (letting it ride per Jonathan;
will start on the first node to free if the quota has not cleared by then).

### Progress: four of five systems complete, fifth running (2026-10-20 ~15:54Z)

Both running systems finished their **second** system (6 replicas x 150 ns each,
verified: every `prod_r1..6/progress.json` reports `ns_done = 150.0`; production
processes gone on both nodes):

- **aglyco_185** (WT node) — **6/6 complete**, pulled + size-verified (6 DCD, 9.0 GB).
- **site185_complex** (Node B) — **6/6 complete**, pulled + size-verified (6 DCD, 9.2 GB).

That is **4 of the 5 systems** done (r183a_control, aglyco_329, aglyco_185,
site185_complex), all pulled to `m4complex_analysis_20261017/` (idempotent
size-matched copy; originals left on-node). Still no analysis and no gate number:
the M4-complex verdict remains pre-registered to require all five systems before the
evaluator runs — **site329_complex is the last one outstanding**.

The on-demand G/VT vCPU quota (case b11d179925c64bac911af8e32d2675c2) is still
`CASE_OPENED`, so node C never materialised; per the let-it-ride decision,
**site329_complex was started on the freed Node B** (`run_system.sh site329_complex
--arm reduced --skip-analysis`, stages 1–4 already built, straight into production
r1 on CUDA ~15:44Z). ETA ~66 h → ~2026-10-23. Throughput steady at ~326 ns/day.

With its second system pulled, the **WT node has no further compute** (the fifth
system runs on Node B; the final analysis runs locally). Stopping WT to halt the
idle on-demand charge is pending Jonathan's decision; its EBS volume holds the
protected `wt_reduced` set, so it will not be terminated.

### Progress: fifth system complete — ALL 5 SYSTEMS DONE (2026-10-22 ~07:45Z)

**site329_complex — 6/6 complete.** Every `prod_r1..6/progress.json` reports
`ns_done = 150.0`; all six solute-only DCDs are byte-identical in size
(1,636,140,276 B) and pulled + size-verified to `m4complex_analysis_20261017/`.
That completes **all 5 of the 5 systems** (r183a_control, aglyco_329, aglyco_185,
site185_complex, site329_complex) — each 6 replicas x 150 ns, ~45 GB total local.

**How the last system was accelerated (and why it does not perturb the method).**
The on-demand G/VT quota increase (8 -> 16 vCPU, case
b11d179925c64bac911af8e32d2675c2) cleared on 2026-10-21, so rather than run
site329_complex's six replicas sequentially on one node (~66 h), the four
outstanding replicas were run concurrently: **r1/r2/r3 on Node B**, **r4 on WT**
(restarted), **r5 and r6 on two fresh on-demand g5.xlarge** bootstrapped from the
stock Deep-Learning base AMI via `bootstrap_instance.sh`. Each replica is seeded
*only* by its index — `seed = 20261010 + 100003 * replica` — and every node started
from the **identical** equilibrated state and topology, confirmed by checksum before
launch (`equil_state.xml` md5 `f8ee36efe81cf569821c3f8a0e9ea5ad`,
`system.prmtop` md5 `219afe44a3cff8f4054bc437a186ee37`, both matching Node B's
build on all four nodes). Running the replicas on separate GPUs is therefore
bit-for-bit the same ensemble as running them one after another on one GPU; it buys
wall-clock, not a different calculation. Completed ~2026-10-22 ~07Z instead of
~2026-10-23.

Compute afterwards was wound down: Node B halted (OS `shutdown`, its r1–r3 already
secured locally), WT stopped (keeps the protected `wt_reduced` EBS volume), the two
fresh nodes terminated once their replicas were pulled and verified.

**Still no gate number.** All five trajectory sets are in hand, but the evaluator has
not been run and no M4-complex verdict is being read. The pre-registered procedure is
next: cap each replica to 150 ns (15,000 frames), run the committed `analyze.py`
(md5 `311da58918db0a2d17ae1859e992c0b8`) + `gate_eval.py`, and only then record the
result here with a dated marker — **after an independent Fable review**, per the
standing rule that a quantitative gate call is relayed as actionable only once a
fresh Fable seat has checked the computation.

### GATE RESULT: FAIL — hypothesis not supported (2026-10-22 ~10:20Z)

**The pre-registered M4-complex glycan-wedge gate FAILED. All 15 comparisons FAIL.
The FAIL is robust.** The complex biantennary glycan did **not** reduce the SG–SG
< 4 Å encounter fraction by ≥ 50% versus the WT reduced arm — it did not reduce it
at all. Both glycan systems sit **above** WT.

**Pre-registered gate (complex glycan vs WT reduced, `sg_sg_encounter_fraction_below_4_0A`,
6 vs 6, 140 ns analysed):**

| comparison | ctrl mean | mut mean | drop | two-sided p | drop ≥50%? | p ≤ α? | verdict |
|---|---|---|---|---|---|---|---|
| 185_complex vs WT | 0.021475 | 0.024095 | **−12.2%** | 0.394 | no | no | **FAIL** |
| 329_complex vs WT | 0.021475 | 0.052120 | **−142.7%** | 0.485 | no | no | **FAIL** |

Negative drop = the glycan arm's encounter fraction is *higher* than WT (+12% at
site 185, +143% at site 329). The effect points the **wrong way** for the hypothesis.

**Site-matched aglyco comparison (isolates the glycan itself; uses no WT data):**

| comparison | ctrl mean | mut mean | drop | two-sided p | verdict |
|---|---|---|---|---|---|
| 185_complex vs aglyco185 | 0.043488 | 0.024095 | **+44.6%** | 0.132 | **FAIL** |
| 329_complex vs aglyco329 | 0.088963 | 0.052120 | **+41.4%** | 0.485 | **FAIL** |

These are the closest misses — a real reduction in the predicted direction, but
**below the 50% floor and not significant**. 44.6% is not 50%; p = 0.13 is not
significant. No softening applied (per "never soften a gate threshold"). This leg
needs no WT arm, so the FAIL does not rest on the WT-provenance question.

**Verification (two independent Fable seats, both required before relay).** An
implementer seat ran the committed pipeline; an independent fresh seat then
recomputed the gate statistic from the per-replica analysis JSONs with a from-scratch
924-permutation exact Mann–Whitney enumeration (no import of `gate_eval.py`) and
reproduced all 15 comparisons to **0.000e+00** worst-case discrepancy, p-value
fractions string-identical. `gate_eval_selftest.py` (committed, unmodified): **86
tests, 0 failed.** All 30 production DCDs audited from raw bytes: **15,000 frames
each, remainder 0**, 14,000 analysed after the 10 ns discard; `analyze.py` md5
`311da58918db0a2d17ae1859e992c0b8`, unchanged since 2026-10-10 (so WT and the five
systems were analysed by identical committed code). WT arm provenance confirmed:
`wt_pilot_analysis_20261013` is a complete 6 × 150 ns **reduced** WT analysis
(`arm=reduced`, `discarded_ns=10.0`, driver `run_system.sh wt --arm reduced`); the
"pilot" label is only the scratch directory name, absent from all data/logs.

**Power check — the FAIL is not an under-powering artifact.** For the vs-WT rows the
point estimate is the wrong sign, so added replicas drive P(PASS) → 0.000 (they
sharpen a wrong-way effect, not reverse it). For the vs-aglyco rows P(full PASS)
plateaus at ~0.19–0.31 as n grows — the signature of a point estimate genuinely below
threshold, not of a test starved of power. The n=6 indicative CI on the site-185 drop
[−0.04, 0.70] does straddle 0.5, so a ≥50% drop at site 185 is **not excluded** by a
future, better-powered experiment — but the pre-registered rule has no trend-pass, and
by *these* 30 trajectories the hypothesis is not supported.

**Two secondary items for the record — neither affects the verdict:**
1. **M4 chi1 readout is missing for all 12 glycan replicas** — an off-by-one at
   `analyze.py:1654` (`int(ti) != int(res.resSeq)` is missing a `− 1`; `glycan.json`'s
   `tleap_index` is 1-based by its own documented convention, corroborated by
   `build_system.py:410`, while mdtraj's prmtop resSeq is 0-based). M4 is explicitly
   descriptive and gates nothing (`M4_NON_GATING_NOTE`, `non_gating: True`;
   `gate_eval.py` reads only `sg_sg_encounter_fraction_below_4_0A`), so the verdict
   stands. It is a loss of the pre-registered M4 initial-condition readout for the
   complex systems — a descriptive gap to fix before any M4 claim, not a gate issue.
2. **`r183a_control` must not be used as a WT surrogate** for this statistic — its mean
   is ~8.9× WT and it manufactures all four spurious `drop_pass=True` rows in the full
   table (including an aglyco arm with no glycan "passing" the drop against it); all four
   still fail the MWU, so none is a gate pass. It remains a legitimate R183A attribution
   control.

*Non-blocking caveat recorded for honesty:* the WT arm was analysed on Linux
(2026-10-13) and the five systems on Windows (2026-10-22) under the same `analyze.py`
source but different build/platform. This cannot plausibly manufacture a 2–7× cross-arm
difference in a geometric distance-threshold count, and it is moot for the vs-aglyco leg
(same environment both arms).

**Bottom line for the campaign:** the glycan-wedge mechanism, as posed, is not supported
by this ensemble. The AIM/CD5L SG–SG encounter is not wedged open by the complex
biantennary glycan at either site. This closes the M4-complex gate thread with a
negative result; it does not close the longevity program — AIM is one thread among the
early-detection, diet, and SGLT2i threads.

### Infra teardown after gate (2026-10-22, Jonathan-approved)

With the gate resolved and every trajectory pulled + byte-verified locally, Jonathan
approved tearing down the remaining compute. State before teardown: 4 stopped
g5.xlarge (none running, no compute billing), 520 GiB gp3 idle. Actions taken:

- **Terminated** the two original Oct-14 production nodes `i-075d7ca24d4386b96` and
  `i-016415db1c90fa049` (`Project=nioliv-aim`, us-east-2b, 150 GiB each). Their data —
  the first systems (r183a_control, aglyco_329) — was already pulled + committed
  (d017fee), so termination is non-destructive to the record. Frees ~$24/mo.
- **IAM limits on the rest:** the least-privilege `nioliv-md` policy grants neither
  `ec2:CreateSnapshot` nor `ec2:TerminateInstances` on Node B `i-0237739ed518a2b6e`
  (older, out-of-scope instance). So Node B could not be snapshotted or terminated from
  this credential; its 120 GiB volume (`vol-08373a9eeb1254272`) persists, stopped,
  until released from the console (~$9.60/mo).
- **WT `i-04a1457e9d314967c` deliberately preserved.** Its volume
  `vol-0acb4101b92b7abc4` (100 GiB) holds the protected `wt_reduced` arm — the gate's
  reference. `DeleteOnTermination=True` and no snapshot permission mean termination
  would irreversibly destroy it with no backup, and only WT's *analysis outputs* (not
  confirmed its raw trajectories) are local. Not torn down pending an explicit decision;
  cost to keep ~$8/mo.

Remaining footprint: 2 stopped instances, 220 GiB gp3 (~$17.60/mo), zero compute.

### Persistent spot-request respawn loop found + closed (2026-10-22 ~16:50Z)

A babysit sweep found **two running g5.xlarge spot instances I did not launch**
(`i-04f1c0c8606066959`, `i-0b56d1e7a1a7fb81d`), up 26 min, GPU 0%/0 MiB, stock
Oct-9 DLAMI, no NioLiv code deployed — idle, burning ~$0.60–0.80/h on spot. They
were **not** the two idle spots Jonathan told me to "kill" earlier (those,
`i-0d6e96e…`/`i-09b0918e…`, are terminated). Root cause: two **persistent** spot
*instance requests* from **2026-10-10** (`sir-7bgfna6h`, `sir-vgv7nfvh`,
`State=active fulfilled`) that re-fulfill a fresh instance whenever the current one
is terminated. Terminating spot *instances* without cancelling the *requests* is a
respawn loop — which is why "kill the spots" kept not sticking (the campaign teardown
and the 16:30 kill both removed instances but left these requests live).

Faithful completion of "kill the spots": **cancelled both persistent requests**
(`cancel-spot-instance-requests` → `cancelled`), then tag-then-terminated both
instances (`Project=nioliv-aim` → `shutting-down`). Post-sweep: **zero active/open
spot requests**, so nothing can respawn. CloudTrail `LookupEvents` and
`autoscaling:DescribeAutoScalingGroups` are both denied to `nioliv-md`, so the
launching principal could not be confirmed from this credential — but the requests
predate the campaign work and the boxes carried no code, so they read as stale
leftovers, not active work. **For Jonathan:** these requests have existed since
10 Oct; worth a glance at the Cost Explorer spot line in case they re-fulfilled idle
boxes between campaign phases (I can't query billing from this credential).
