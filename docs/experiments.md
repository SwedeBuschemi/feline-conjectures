# NioLiv — the experiments that would actually decide this

**7 October 2026 · spend to date ~$0.70 · one GPU job submitted (Stage 0 gate, failed)**

Written after six adversarial reviews. The project's computational phase has
produced four corrections and no surviving cat-specific hypothesis. What follows
is the shortest path to knowing whether there is anything here, in priority
order. **The first experiment can kill the project, which is why it is first.**

Jonathan is an LCA engineer, not a biologist, and has no lab. So each experiment
below states what it decides, what it costs, and who could run it, on the
assumption that it gets contracted out or collaborated on rather than done at
home.

---

## Experiment 1 — Separation of function. Do this or do nothing.

### The question

Can IgM binding be reduced **without** losing the debris binding that AIM exists
to do?

### Why it comes first

Two papers mutagenised this interface. Chen et al (*Nat Commun* 15:9387) tested
their constructs on **both** arms; Wang et al (*Nat Commun* 15:8397) tested theirs
on the IgM arm **only**, and that asymmetry is where this experiment lives.

| mutant | IgM binding | DAMP binding | source |
| --- | --- | --- | --- |
| D50A, D51A (SRCR1 calcium site) | no effect | not involved | Chen, Wang |
| E118A (SRCR1) | no effect | **never tested** | Wang |
| **D270A, D271A** (calcium site 1, SRCR3) | reduced even at raised Ca²⁺; abolished | **abrogated, all six** | Chen, Wang |
| E339A / D270A+D271A+E339A | abolished | **never tested** | Wang |
| **C191S** (the disulfide) | **Kd 13.2 ± 2.2 nM, ~unchanged** | **diminished, varying by ligand** | Wang (SPR), Chen |
| D311A, N312A, D334A (calcium site 2) | significantly diminished | **never tested** | Chen |
| **R183A / V185N** (glycan at 185, SRCR2) | **significantly reduced** | **never tested** | Wang |
| **F329N / G331S** (glycan at 329, SRCR3) | **significantly reduced** | **never tested** | Wang |

In Chen's words, D270A/D271A "abrogates the binding for all the cases", and C191S
"diminished the binding between AIM and DAMPs to different levels".

### The C191S row is corrected, and it changes the conclusion

**This table previously recorded C191S as abolishing IgM binding, on the authority
of US11866471B2. Wang measured it and that is wrong.** Verbatim: "To our surprise,
the mutation of C191 to Ser (C191S) in CD5L did not significantly impact the
binding between CD5L and Fcμ–J… SPR analyses indicated that C191S binds to Fcμ–J
with a Kd of 13.2 ± 2.2 nM… a value similar to that of the wild-type CD5L", and
C191S co-elutes with Fcμ–J on size-exclusion chromatography like wild type.

A quantitative SPR Kd beats a patent assertion. **The disulfide is not required
for the non-covalent complex** — it is a lock applied after binding, not the
binding itself. Two consequences, pulling in opposite directions:

- **Good for the project.** The non-covalent interface can be perturbed without
  touching Cys191, which is the residue *Cell Death Discov* 12:311 shows is needed
  for the antioxidant and Nrf2-activating function, and which is the residue the
  patent covers. The two functions are attached to different parts of the molecule.
- **C191S is now strictly a bad variant.** It does not reduce IgM binding and it
  does lose DAMP binding and renal protection. It is a pure loss, not a trade-off.
  Any remaining temptation to treat the cysteine as the affinity lever is gone.

This conflict should be carried into `docs/prior-art.md`: if US11866471B2 rests on
C191S reducing IgM binding, a peer-reviewed SPR measurement says it does not. The
patent claim text has **not** been read independently here (Google Patents returns
503 to this session), so this is flagged as a conflict, not as a finding about the
patent's validity.

### The untested gap that matters is no longer calcium site 2

Wang's two glycan-insertion mutants — "mutations (R183A/V185N and F329N/G331S)
that introduced N-linked glycans at positions 185 (in SRCR2) and 329 (in SRCR3) in
CD5L also significantly reduced the interaction with Fcμ–J… since the presence of
these bulky glycans would interfere with the interaction between CD5L and the J
chain β5–β6 hairpin" — **reduce IgM binding and have never been tested against
DAMPs.** Wang tests no ligand other than IgM/Fcμ–J, FcμR, pIgR and complement for
any mutant.

These are a better separation-of-function probe than calcium site 2, for a
mechanistic reason. Chen's own explanation for why site 2 mutants reduce IgM
binding is that they **destabilise site 1**, and site 1 is the site whose loss
abrogates all six DAMP interactions — so site 2 mutants are expected to lose
debris binding too, and the prior there is unfavourable. The glycan wedges work by
**steric occlusion of the J-chain β5–β6 hairpin**, a mechanism with no proposed
coupling to either calcium site or to the DAMP-binding surface. If separation of
function exists anywhere in the published mutant set, it is here.

So calcium site 2 drops to the secondary probe, and it keeps its unfavourable
prior, stated plainly rather than dressed up.

### Three honest caveats on the glycan mutants

**"Significantly reduced" is qualitative.** It is a StrepTactin pull-down (Fig. 3c)
with no Kd and no band quantification. An earlier note in this repo called these a
"published graded affinity-reduction tool" aimed at the 10–100× window; **that is
withdrawn.** The direction is right and the magnitude is unmeasured, so nothing can
be said about which window they hit. Measuring their Kd by SPR is itself a cheap,
worthwhile experiment and a prerequisite to calling them tunable.

**A glycan wedge is a good tool and a poor product.** Introducing an N-glycosylation
sequon changes glycosylation and potentially immunogenicity, and its "tunability"
would come from glycan occupancy heterogeneity, which is not a design parameter
anyone controls. These mutants are for answering the separation-of-function
question, not for becoming the molecule.

**R183A/V185N conflates two changes and nobody has separated them.** V185N makes
the sequon; R183A removes an interface arginine. **R183A alone has never been
tested** — and a single point mutation that weakens the non-covalent interface
without adding a glycan and without touching Cys191 is the exact shape of lever
this project needs. It is the cheapest unexplored variant in the literature.

**The C191 collision reinforces this priority.** Kudo et al., *Cell Death Discov*
12:311 (2026), show that the renal-protective effect — antioxidation, Nrf2
activation — depends on the reactive SRCR2 cysteine, which is C191. C191 is also
the atom that forms the 2.07 Å interchain disulfide to IgM μ C414. Mutating C191
fails on **both** sides: it does not reduce IgM binding (Wang, Kd 13.2 nM ≈ WT)
and it destroys the therapeutic mechanism (Kudo, C191S loses ALL antioxidative
activity). The covalent attachment point is the cysteine the therapy needs; the
non-covalent interface is both where the affinity lives and where the
debris-binding site sits. **A campaign optimising only for reduced IgM binding may
still produce inactive protein** — the glycan mutants are the test of whether it
must. R184A, which perturbs the non-covalent interface without touching C191 or
adding a glycan, is the cleanest probe.

### Design

Recombinant feline AIM, expressed in a mammalian system so the glycans and
disulfides are right (HEK293 or CHO; *E. coli* will not fold three SRCR domains).
Chen used ExpiCHO with a pCAGGS vector, which is a published, working recipe worth
copying rather than reinventing.

**Every feline residue number below is derived, not transposed.** Wang's and
Chen's mutants are in human numbering, cat is 355 residues to human's 347, and at
four of the fourteen published positions the cat residue is not the human one. Run
`analysis/wang_mutant_mapping.py` to regenerate the table; it asserts all fourteen
human positions against the FASTA before mapping, so a sequence swap cannot move
them silently.

| construct (feline numbering) | human equivalent | purpose |
| --- | --- | --- |
| feline AIM wild type | — | reference |
| **R184A** | half of Wang's R183A/V185N | **the priority, and the cheapest unexplored variant in the literature.** A single point mutation that weakens the non-covalent interface, adds no glycan, and does not touch the cysteine. Never tested alone — see below |
| **R328A** | R328 — same number | **the other plain point mutation, and the one with native-serum evidence.** Liu et al (bioRxiv 2026) resolve R328(CD5L)–D72(J chain) as a **2.9 Å salt bridge** in CD5L–IgM taken from patient serum at 2.8 Å. Conserved in all seventeen sequences in `sequences/`, so it is species-neutral and **not** a cat-specific target |
| **T186N** | V185N | the SRCR2 glycan wedge. **One mutation in cat**, because cat already carries T at the third sequon position |
| **R184A / T186N** | R183A/V185N | Wang's actual double, for comparability with the published result |
| **S329N / G331S** | F329N/G331S | the SRCR3 glycan wedge. Cat has S329 where human has F329, so the mutation differs but the sequon is the same |
| feline **N334D** | D334A region | calcium site 2, reduces IgM binding in human, DAMP arm never measured, and it converts cat to the residue every non-carnivore carries |
| feline **D311A** or **D312A** | D311A / N312A | the rest of calcium site 2, same untested gap. Note cat carries **D**312, not human's N312 |
| feline **R338A** | human Q338 — no equivalent | the felid-specific arginine, which Sugisawa only ever tested inside a triple mutant |
| feline **D271A** | D271A | **negative control that must fail.** Calcium site 1. If this does not abrogate DAMP binding, the assay is not working |
| feline **C192S** | C191S | control for the disulfide. **Not a positive control for abolished IgM binding** — see the correction above; Wang measures Kd 13.2 nM, unchanged. It controls the DAMP arm, where Chen saw loss |

**R184A is untested for a reason worth spelling out.** In human, `V185N` *alone*
already completes the sequon, because T187 is naturally there — so `R183A` was
never needed to install the glycan. Wang bundled an interface arginine substitution
and a glycan insertion into one construct and reported them together, which means
the arginine's own contribution has never been measured, in any species. It is one
residue, conserved in cat, on the J-chain contacting surface, and it is the only
published lever that is a plain point mutation.

Then measure **both arms on every construct**:

**Arm A, IgM binding.** Surface plasmon resonance or biolayer interferometry
against feline IgM pentamer. **Report a Kd for every construct.** Wang's wedges
were scored by pull-down only, which is why nobody knows how far they reduce
binding; repeating that mistake would waste the experiment.

**Arm B, debris binding.** The same DAMP panel Chen used (his Fig. 4a–f), by
ELISA or SPR. **This is the arm that has never been run on any Wang mutant** and
it is the whole point of the experiment.

**Arm C, and do not skip it.** Calcium occupancy and fold, by thermal shift or
circular dichroism. Chen states calcium site 1 is bridged by **D270, D271 and
E339**, and **R338 sits immediately beside E339**. So an R338 substitution is one
residue from the site whose disruption kills all debris binding. A construct that
loses IgM affinity because its calcium site is damaged looks exactly like success
and is worthless. Without Arm C the whole experiment is uninterpretable.

**Arm C matters less for the glycan wedges and the arginine, which is part of
their appeal.** Steric occlusion of the J-chain hairpin has no proposed route to
the calcium sites, so a wedge that loses IgM binding while keeping fold and
calcium is interpretable in a way a site-2 mutant is not. Run Arm C on them
anyway — "no proposed route" is not a measurement.

### Conditions that must not be got wrong

These are the conditions that invalidated the 2016 dataset, and they are the whole
reason this project exists in its current form:

- **Calcium in the running buffer.** Sugisawa et al ran in D-PBS(−), which is
  calcium-free, and both 2024 structures establish the interaction is strictly
  calcium-dependent. Use HBS with 1–2 mM CaCl₂. Run a calcium-free arm
  deliberately, as a reproduction of 2016, because that comparison is itself
  publishable.
- **Detergent**, 0.005% P20 or equivalent. The 2016 run had none.
- **A ligand-free reference surface**, not BSA. Feline AIM is the basic species
  and a carboxymethyl dextran chip is negatively charged, so non-specific
  adsorption would inflate the feline signal specifically. **A ligand-free dextran
  surface run with each species in calcium-free, detergent-free buffer is the
  single control that would explain 2016 outright**, and nobody has published it.
- **Low ligand density**, to avoid mass transport and rebinding artefacts.
- **Reducing agent controlled and reported.** The interaction has a covalent
  component. A kinetic constant measured on a covalent adduct is not a
  dissociation constant, which is an error this project made itself and conceded.
- **n ≥ 3 with error bars.** The 2016 figure reports a physically impossible
  association rate of 9.519 M⁻¹s⁻¹ in one row, interpreted rather than questioned.

### What each outcome means

| result | conclusion |
| --- | --- |
| any construct loses IgM affinity, keeps DAMP binding, passes Arm C | **the project has a target.** Publishable on its own, whichever residue it is. |
| both arms fall together on every construct | **the strategy is dead.** Equally worth knowing and worth publishing, and it closes a question the field has left open. |
| a construct loses IgM affinity but fails Arm C | the calcium site is damaged. Not a result, an artefact, and the one most likely to be mistaken for success. |
| R338A moves neither arm | R338 contributes nothing in isolation; the 2016 triple-mutant effect was carried by R299 or was a calcium-free-buffer artefact |
| D271A fails to abrogate DAMP binding | **the assay is broken.** Stop and fix it before reading anything else. |
| a glycan wedge or R184A loses IgM affinity and keeps DAMP binding | **the best available outcome.** The mechanism is steric occlusion of the J-chain hairpin, so there is no calcium-site confound to explain it away, and it is already published in human as an IgM-arm effect. |
| the wedges lose both arms | the J-chain contacting surface and the debris site overlap, and separation of function is not available anywhere in the published mutant set. The strategy is dead by the cleanest route rather than the murkiest. |

### Cost and who

Contract SPR is roughly €2,000–5,000 for a panel this size at a CRO, plus protein
production, which dominates: budget €10,000–25,000 for four constructs expressed
and purified. A collaborating academic lab with a Biacore and a mammalian
expression line would do it for consumables. This is the realistic route and it
needs a named partner, not money.

---

## Experiment 2 — Free-ranging versus captive cheetah serum. The best test available, and it needs no engineering.

**This replaces the felid serum test as previously written here, after the
literature came back.**

### The question

Is impaired AIM release a **germline** property of felid CD5L, or a **consequence of
captivity**?

### Why this specific comparison

Munson et al 2005 (PMID 16244064) necropsied 49 **free-ranging** Namibian cheetahs
against 227 captive animals, age-matched, and found the free-ranging population "in
robust health with only mild lesions present". Captive animals carry high
prevalences of glomerulosclerosis, amyloidosis and gastritis. Gastritis runs 3% wild
against 64% captive.

The decisive detail: **free-ranging Namibian cheetahs are as genetically
impoverished as the captive population.** Same gene pool, same CD5L, opposite renal
outcomes. A germline coding substitution cannot be switched off by releasing the
animal.

So the comparison separates the two hypotheses cleanly in a way no engineered
protein can.

### The samples exist

The **Cheetah Conservation Fund** genome resource bank in Namibia has collected
whole blood, serum and plasma on every cheetah worked up since 1991, **over 1,000
individuals, including free-ranging animals**, with backups at the Smithsonian. The
Zoological Pathology Program at Illinois holds the Cheetah SSP archive of 198
captive animals. Both have external request routes.

### Design

Free-to-IgM-bound AIM ratio by size exclusion or IgM pull-down followed by
immunoblot, as in PMID 39794503. Groups: free-ranging cheetah, captive cheetah,
domestic cat, dog, mouse. Stratify the captive cheetahs by renal status where the
pathology record allows.

### What each outcome means

| result | conclusion |
| --- | --- |
| ratio identical in free-ranging and captive cheetahs | **sequestration is not the driver.** It is a species trait with no disease consequence, and the project premise fails at the top. |
| captives more sequestered than free-ranging | sequestration is **downstream** of captivity, not germline. Interesting, but it makes CD5L a biomarker rather than a target. |
| both cheetah groups more sequestered than dog and mouse, captives diseased | **the best outcome for the project.** A felid germline trait that becomes pathogenic only under insult, which is what the Sugisawa model actually predicts. |
| no group shows sequestration on a clean assay | the phenomenon itself needs re-establishing before anything else |

### Before any of it: an antibody that works across felids

Nobody has measured AIM or CD5L in **any** non-domestic felid. No cloned cDNA, no
serum concentration, no binding assay. Every non-cat felid sequence in the databases
is a predicted gene model. So the antibody epitope has to be chosen in a region
conserved across felids, which the sequences in `sequences/` can be used to pick.
That is a free, hour-long piece of work and it gates everything else here.

### Caveats that must be stated in any write-up

- Captive cheetah renal disease is **heterogeneous and mostly not domestic-cat
  CKD**: glomerulosclerosis with advanced glycation end-products, medullary AA
  amyloidosis, oxalate nephrosis. Only two published series describe cat-like
  tubulointerstitial disease in felids.
- The Vienna group report a **diet dose-response** in captive felids. Diet, stress
  and infection are confounded with captivity and cannot be separated by this design.
- Banked serum was not collected for this purpose. Freeze-thaw history and storage
  time will differ systematically between wild-caught and zoo samples, and a
  covalent complex assay is exactly the kind that cares.
## Experiment 3 — Does the non-covalent complex gate the disulfide?

### The question

The load-bearing assumption of the entire engineering thesis, never stated in this
project until now: **does weakening the non-covalent interface actually prevent the
covalent bond from forming?**

If two reactive thiols find each other in serum over hours at micromolar IgM
without needing the interface, then every arginine in SRCR3 is irrelevant, and an
affinity-detuned variant reaches the same captured equilibrium, just more slowly.
A covalent reaction with a slow on-rate still goes to completion over a
circulating lifetime.

### What Wang already settled, and it is the converse

Wang tested the other direction and answered it: **removing the disulfide does not
prevent the non-covalent complex.** C191S binds Fcμ–J with a Kd of 13.2 ± 2.2 nM,
"a value similar to that of the wild-type CD5L", and co-elutes with Fcμ–J on
size-exclusion chromatography. So the non-covalent interface is self-sufficient and
the bond is a lock applied after binding, not the thing that holds the complex
together.

That is encouraging but it is **not** this experiment. The question here runs the
other way — whether the interface is required for the *bond* — and the two are
logically independent. A bond that needs no interface and an interface that needs
no bond can both be true at once, which is the worst case for this project. Wang's
result removes one way the thesis could have been trivially wrong and leaves the
load-bearing assumption untested.

It does sharpen the design. The construct to test is now one with a **measured**
Kd loss and intact fold — a glycan wedge or R184A — rather than a calcium-site
mutant whose affinity loss is confounded with structural damage. And C191S itself
is the control that makes the readout interpretable: it cannot form the adduct at
all, so it bounds the assay's zero.

### Why the structures raise the worry rather than settling it

Buried surface area by domain, from `analysis/interface_decomposition.py`:

| domain | vs J chain | vs μ chain |
| --- | --- | --- |
| SRCR1 | 0 | 0 |
| SRCR2 | 279–316 Å² | **338–375 Å²** |
| SRCR3 | **347–421 Å²** | **0** |

**SRCR3 never touches μ.** Every candidate is in SRCR3. And **SRCR2 alone buries
617–691 Å² across both partners**, within the range of a self-sufficient
interface, while carrying Cys191. Remove the SRCR3 contact and a credible SRCR2
interface is still positioned on μ.

### Design

Take whichever construct from Experiment 1 shows the largest non-covalent
affinity loss while retaining function. Incubate with feline IgM pentamer at
physiological concentration, under non-reducing conditions, and follow **covalent
adduct formation over time** by non-reducing SDS-PAGE or mass spectrometry.
Compare against wild type.

Controls are built into the particle, which is a gift from the structures: **two μ
Cys414 are unpaired**, on the two chains the J chain anchors. AIM bonds one; the
other stays free and highly exposed, 30–73 Å² at the sulfur. So a thiol-labelling
experiment carries its own positive and negative control inside one complex. The
free cysteine should label fast and the AIM-bonded pair should not label at all.

### What it decides

If the detuned variant still forms the adduct at a comparable rate, the entire
non-covalent engineering approach is misaimed. (**CORRECTED 8 October 2026:**
previous version said "the only route left is the cysteine route, which is
patented." That was wrong on two counts. First, the cysteine route never worked
for affinity — Wang's C191S has Kd 13.2 nM, unchanged from wild type, so
mutating C191 does not reduce IgM binding. Second, Kudo 2026 shows C191 is
required for the antioxidative function, so the cysteine route is closed on the
function side as well. If Experiment 3 also closes the interface route, there is
**no route** — that is the existential risk, and it should be flagged at the same
level as the C191 collision itself.) If adduct formation is slowed in proportion
to the non-covalent affinity loss, the thesis survives.

---

## Experiment 4 — What the felinized-mouse phenotype actually is

**Priority: this ranks second, ahead of Experiment 2.** It is numbered 4 because
Experiments 1 and 2 are referred to by number elsewhere in the repo and
renumbering would silently break those references. It is the cheapest experiment
in the project, it may already exist unpublished, and it gates the interpretation
of two published papers.

### The question

AIM-felinized mice — feline AIM cDNA under a ~7 kb murine *Cd5l* promoter on an
AIM-knockout background, so feline protein and mouse everything else, including
mouse IgM — develop fibrosis **indistinguishable from mice with no AIM at all**,
and far worse than mice with mouse AIM:

| group | obstruction + CaOx | obstruction alone |
| --- | --- | --- |
| mouse AIM | 44.36 ± 1.50 % | 35.94 ± 2.75 % |
| **feline AIM** | **70.56 ± 2.38 %** | **58.42 ± 0.58 %** |
| AIM-knockout | 61.25 ± 1.00 % | 56.47 ± 0.29 % |

Masson's trichrome fibrotic area by ImageJ, **± SD**, n = 6 per group, 3 fields
per sample, Kruskal–Wallis followed by pairwise Steel–Dwass. *IJMS* 26(18):9117
(Iwai group); model from Sugisawa et al, *Sci Rep* 2018.

**An earlier reading of this paper in this repo said feline AIM is worse than no
AIM at all. That overstated it and is withdrawn.** Verified against the published
text: **no significant difference between feline AIM and knockout is reported
anywhere**, in either arm. The only significant fibrosis comparison reported is
fA-C versus mA-U at p = 0.0333, and the authors' own ordering sentence reads
koA-C ≥ fA-C > mA-C — which puts knockout at least equal to felinized, not below
it. In the obstruction-alone arm the two are 58.42 against 56.47, essentially the
same number.

So the defensible statement is **feline AIM behaves like a knockout in a mouse**.
That is weaker than "worse than a knockout" and it is also a better fit to the
premise, because "worse than absent" needed a gain-of-function story that nobody
has proposed, whereas "functionally absent" is exactly what sequestration
predicts. **Why** feline AIM is functionally absent is the question, and four
explanations are live. The published work distinguishes none of them.

### Why this matters more than its cost suggests

This is NioLiv's premise tested *in vivo*, in a controlled single-gene
background, by someone else, before this project existed. The repo had been
treating the premise as weakened by the felid sequence collapse; this is better
evidence for it than anything the repo has generated. Which is exactly why the
reason for the phenotype cannot be left to assertion — and, as the withdrawal
above shows, why the phenotype itself has to be read off the paper rather than
off a summary of it.

### The three explanations

**(a) Sequestration by IgM.** What both papers assert. Sugisawa reports that
IgM-free AIM is not detected during ischaemia/reperfusion AKI in these mice,
similar to observations in cats, so efficient repair is not facilitated — the
sequestration phenotype itself, observed *in vivo*. But the IgM-bound versus free
fraction was never quantified in felinized mice. Note the structural problem with
this explanation as a claim about cats: **it is being tested against mouse IgM**,
which is the wrong partner. And both papers attribute the effect to the 1000-fold
affinity difference from the 2016 SPR measurement (Kd 5.97 × 10⁻⁹ M feline against
5.82 × 10⁻⁶ M mouse). (**WITHDRAWN 8 October 2026:** this line previously said
"a figure this repo established is about 2.5-fold once calcium is in the running
buffer." That ratio came from Kd fits Reviewer #1 of Wang 2024 called "really
weird" and said "cannot be used to make quantitative statements," at ~4×
physiological calcium. The defensible claim is qualitative: Wang finds all
species in the low-tens-of-nM range with calcium, so the large gap does not
replicate, but the exact ratio is not computable from the available data.)

**(b) There is simply less feline AIM.** (**CORRECTED 8 October 2026:** the
previous version said "neither paper measures serum AIM." That was wrong.
Sugisawa 2016 Supp Fig 2c reports ~2 µg/mL by immunoblot with PAC-11, described
as "comparable to wild-type mouse AIM." But that figure is now quantifiably
sub-physiological: Sugisawa 2016 itself reports cat clinical serum AIM at
**21.2 µg/mL** (range 8.48–36.39, n > 30 cats) — roughly **10× higher** than the
felinized line. The transgene under a murine promoter produces mouse-level
protein, not cat-level. Neither the 2018 nor the 2025 paper repeats the
measurement, and neither reports copy number.) A cDNA under a heterologous
promoter on a knockout background has no reason to match endogenous expression,
and a three-SRCR-domain protein folding in a foreign ER is a real secretion risk.
**"Feline AIM works worse" and "there is less feline AIM" are separated only by
one unquantified immunoblot showing ~10% of feline physiological concentration.**

**(c) Expression mismatch, now quantified.** Cat serum AIM is 21.2 µg/mL
(Sugisawa 2016, n > 30); the felinized line runs at ~2 µg/mL — roughly 10% of
feline physiological. Whether the phenotype scales with dose, or saturates well
below 21 µg/mL, is unknown. This explanation is now testable with the reference
value from the same paper.

**(d) Effector mismatch — the explanation nobody has raised.** *Cell Death Discov*
12:311 (2026) shows renal protection requires the reactive SRCR2 cysteine for
direct antioxidant activity and for Nrf2 activation via sphingomyelinase and
ceramide suppression, and that the 2CS mutant loses all of it. So a feline AIM
that underperforms in a mouse need not be sequestered at all: it could engage the
mouse Nrf2/sphingomyelinase axis less well. Under (c) the protein is present,
free, and still ineffective.

### Design

**Step 0 — DONE.** (**8 October 2026:** Both letters sent 7 October 2026 — to
Iwai at Kitasato and to Miyazaki at IAM (cc Arai). Both ask whether a
*quantitative* version of Supp Fig 2c exists, and whether banked serum/plasma
aliquots survive. The question is sharper than the original framing here: it is
no longer "does any measurement exist" but "is there a version with n and error
bars." Waiting for responses. See `docs/letter-iwai-draft.md`.)

**Step 1 — total serum AIM.** Felinized versus wild-type versus knockout, n ≥ 6,
ELISA or quantitative immunoblot against a recombinant feline AIM standard curve,
with knockout serum as the zero.

This needs a reagent that can see feline AIM, and the authors state their own
limitation that theirs cannot be relied on to — the antibody used is not
validated for feline AIM and its cross-reactivity is unconfirmed. **Cat 72–90,
`KTMSGTVYGPVTPKDQKVF`** from `docs/epitope.md` is the right immunogen, and here
its 27–33 % identity to mouse is a **feature** rather than the trade-off it is in
Experiment 2: an antibody that cannot see mouse AIM measures the transgene product
cleanly against a wild-type background containing only mouse AIM. The same reagent
serves both experiments.

**Step 2 — free versus IgM-bound fraction.** Separate before detecting: size
exclusion resolves the IgM pentamer complex (~900 kDa) from free AIM (~40 kDa), or
use a native gel. The detection epitope **must lie outside the CD5L–IgM
interface**, or the bound pool is undercounted and the apparent free fraction is
inflated — in precisely the direction that would look like this project's
hypothesis confirmed. That is the trap `docs/epitope.md` was written to avoid, and
the SRCR1 epitope satisfies it, since SRCR1 buries zero area against both J chain
and μ in all four depositions.

**Step 3 — mRNA and copy number.** Transgene qPCR and copy number separate
"secreted less" from "transcribed less". The distinction matters: a cDNA can be
transcribed normally and still fold or secrete badly, and the two failures have
different implications for whether feline AIM is intrinsically worse or merely
under-delivered in this model.

**Step 4 — only if (a) and (c) are excluded.** If expression is matched at
feline physiological levels (~21 µg/mL) and the bound fraction turns out
**low** — feline AIM present, free, and still failing — then (a) and (c) are
dead and (d) is the live explanation. Test it directly: renal Nrf2 target
induction (*Hmox1*, *Nqo1*) plus sphingomyelinase activity and ceramide in
felinized versus mouse-AIM versus knockout. If tissue blocks from the published
cohorts were kept, this needs no new animals.

### What each outcome means

| result | meaning for NioLiv |
| --- | --- |
| expression matched, bound fraction high | **(a) stands.** The premise has *in vivo* support in a clean background, and the detuning thesis gains its best evidence. Still against mouse IgM. |
| expression low (~2 µg/mL, as currently measured) | **(b)/(c).** The phenotype may reflect sub-physiological expression rather than sequestration. The published interpretation weakens but does not collapse — it depends on whether the sequestration phenotype (Sugisawa 2018, IgM-free AIM undetectable) also reflects expression level. |
| expression matched (~21 µg/mL), bound fraction high | **(a) stands at full strength.** Sequestration demonstrated at physiological concentration. |
| expression matched, bound fraction low | **(d).** The detuning thesis is attacking the wrong variable — a detuned feline AIM would still underperform here — and it warns that AIM function may be species-matched to its effector pathway, which bears directly on whether a human-structure-informed design transfers to cat at all. |

### Caveats that must be stated in any write-up

**Do not cite the AIM-at-lesion immunostaining.** The feline signal, 11.3 %, is
indistinguishable from the AIM-knockout background of 12.71 %, and a knockout
contains no AIM, so 12.71 % is what non-specific staining looks like in this
assay. "Feline AIM is not at the lesion" and "the antibody cannot see feline AIM"
are indistinguishable on that data. The fibrosis result does not depend on the
antibody — Masson's trichrome stains collagen — so that one stands.

**The study is underpowered for any pairwise claim, and this is the caveat that
matters most.** Six groups means fifteen Steel–Dwass pairwise comparisons at n = 6
each, and only **one** of the fifteen reached significance on fibrotic area:
fA-C versus mA-U, p = 0.0333. Even the 26-point gap between feline AIM and mouse
AIM in the same arm (70.56 against 44.36) is not reported as a significant
pairwise result. So no ordering among these groups should be treated as
established, in either direction — including the one this experiment is built to
explain. The experiment is worth running **because** the phenotype is soft, not
because it is solid.

**The unit of analysis is ambiguous.** "n = 6 per group, 3 fields per sample"
leaves open whether the SDs of 0.29–2.75 % are computed across six animals or
across eighteen fields. If across fields, they are pseudo-replicated and too
small, which would make the apparent separation between groups look tighter than
the animal-to-animal variation justifies. An SD of 0.29 % for a fibrotic area
measurement across six individual mice would be remarkable.

**These values were read out of the published text via an automated extraction,
not by reading the figures.** The numbers, the SD attribution, the test and the
single p-value were each confirmed on two independent passes, but anyone building
on them should open the paper. The statement "fA exhibited more severe fibrosis
than mA mice (p < 0.05)" appears alongside the single pairwise result and may be
a summary rather than a pairwise test outcome; that distinction has not been
resolved here.

**A matched expression result does not confirm (a); it only removes (b).** Step 4
exists because (a) and (c) both survive Step 1.

### Cost and who

The cheapest experiment in the project. No new animals if archived serum exists;
the antibody is the only real cost and it is shared with Experiment 2. The groups
who could run it are the ones who built the mice.

---

## What not to spend money on yet

**Molecular dynamics and free-energy calculations on the calcium sites.** This is
the one place real GPU budget could legitimately go, and it should wait. Calcium
parameterisation is the weakest part of any force field and the ion leaving is
exactly the quantity of interest. The two depositions disagree about the second
calcium site's coordination shell, and neither models a single water, so any
absolute affinity would be computing the free energy of someone's model-building
choices. Only relative free energies between mutants are defensible, and they
are worth computing **after** Experiment 1 says there is a target.

**Further co-folding.** The corrected Boltz-2 run on the human complex costs about
a dollar and is a legitimate held-out benchmark, since the structures were
released after the training cut-off. It is worth doing for method validation. It
will not produce a candidate, and the feline co-fold will not either: a rigid
model of a disorder-to-order interface is what produced the clashes this project
has just spent a day retracting.

> **Update 7 October 2026.** The human benchmark was run and failed its pre-registered threshold, minimum DockQ 0.444 against 0.49. The feline co-fold is withdrawn, as is any further co-folding, by `docs/gate-ruling.md` section 8 and the filled report in section 10. Experiments 1 to 3 never depended on co-folding and stand.

**Any sequence design campaign.** Premature until separation of function is
established.

---

## The honest summary

Six reviews in, the computational phase has delivered: a pre-registered gate that
fails 0 of 4 against ground truth, a candidate list demolished by a dog, a second
demolished by a lion, and a set of headline distances that were steric overlaps.
The arithmetic held up under independent recomputation every single time. What
failed was always the interpretation.

The method keeps catching its own errors, which is the system working. But the
error rate says deposited coordinates cannot carry a species hypothesis this fine,
and the four experiments above are all bench work. **None of them needs a GPU, the
first one can end the project in a fortnight, and the fourth may already exist in
someone else’s drawer.**

That is a good position to be in. It cost about $0.70.
