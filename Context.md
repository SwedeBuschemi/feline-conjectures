# Context

> **REVISED 7 October 2026. Read this first.**
>
> This document was written before the 2024 cryo-EM structures of the CD5L–IgM
> complex were found, and before this project ran a species panel. Two claims it
> originally made as established fact have since been **disproved by work in this
> repo**, and both were load-bearing:
>
> 1. **The ~1,000-fold feline-versus-mouse affinity gap does not replicate.** The
>    original 2016 SPR measurement used random amine coupling in a calcium-free,
>    detergent-free buffer. Wang et al. 2024, using oriented capture with calcium,
>    find all three species (human, cat, mouse) in the **low-tens-of-nM range**.
>    (**WITHDRAWN 7 October 2026:** previous version said "~2.5-fold." That ratio
>    came from Kd fits Reviewer #1 of Wang 2024 called "really weird" and said
>    "cannot be used to make quantitative statements," at ~4× physiological
>    calcium. The defensible claim is qualitative: the large gap does not
>    replicate.) See `NOTES.md`.
> 2. **There is no positively-charged cluster unique to the feline sequence.**
>    Across fifteen CD5L sequences from thirteen species, **zero positions are
>    specific to the domestic cat**. The SRCR3 window is byte-identical across
>    all eight Felidae examined, and the residues once nominated as cat-specific
>    are **carnivore-shared** — the dog carries them too.
>
> The paragraphs below are corrected. The original text is in version control.
> The remaining sections on prior art, economics and strategy are substantially
> unaffected and have not been rewritten.

## The problem

Chronic kidney disease is the leading cause of death in domestic cats. Per the International Society of Feline Medicine, 30–40% of cats over 10 are affected; other sources put it at 80% of cats over 15. There is no cure and no disease-modifying treatment — current care is renal diets, subcutaneous fluids and phosphate binders, all of which manage symptoms.

The mechanism, as far as it is established: AIM (apoptosis inhibitor of macrophage, gene *Cd5l*) circulates bound to IgM and normally dissociates during kidney injury, translocating into urine to clear necrotic debris obstructing the proximal tubules. In cats, release is impaired, debris accumulates, acute injury fails to resolve, and the cat progresses to CKD. That part is supported.

**What is not supported is the quantitative story that made it look like an easy drug target.** The widely repeated figure is that feline AIM binds IgM ~1,000-fold more tightly than mouse AIM, owing to a positively-charged cluster unique to the feline sequence. Neither half survives scrutiny: the large affinity gap does not replicate under buffer conditions that include calcium (all species bind in the low-tens-of-nM range), and no position in feline CD5L is specific to the domestic cat — the nominated residues are shared with every other felid examined and with the dog.

**Why cats and not dogs is therefore still an open question**, and the epidemiological gap is smaller than this document originally implied. On matched primary-care surveillance, diagnosed CKD prevalence is **1.2% in cats against 0.21–0.37% in dogs** — three- to six-fold, not orders of magnitude. The 30–40% figure above is cats over ten from necropsy and screening series and has no canine equivalent to compare against.

The mechanism is still a plausible drug target. It is no longer a mechanistic fact with a number attached, and anything written for an outside reader should say so.

**The in vivo model has an expression mismatch.** Sugisawa's AIM-felinized
mice — the only controlled in vivo model — express feline AIM at ~2 µg/mL
(Sugisawa 2016 Supp Fig 2c), which is mouse-level. Real cat serum AIM is
**21.2 µg/mL** (same paper, n > 30 cats) — roughly 10× higher. The transgene
under a murine promoter produces mouse-level protein. Whether the fibrosis and
AKI phenotypes in this model reflect sequestration, sub-physiological
expression, or both is an open question that no published experiment separates.
See `Beyond Stage 0.md` §"The expression mismatch" and Experiment 4 in
`docs/experiments.md`.

## Prior art

Toru Miyazaki (formerly University of Tokyo, now the Institute for AIM Medicine) discovered the mechanism and is commercialising it through IAM CAT. Their drug, **FeliAIM**, is injectable recombinant AIM — a CHO-expressed glycoprotein, not a small molecule and not mRNA.

**Status as of October 2026:** filed with Japan's Ministry of Agriculture, Forestry and Fisheries in April 2026, still under review, not approved anywhere. A 26-hospital trial ran in Japan. IAM CAT has stated it will supply Japan first given limited initial volumes, so even Korea expects a long lag. No public evidence of a US licensing deal or FDA filing.

**The published evidence is thin, and this matters.** Tezuka et al., Vet J 315:106545 (2026) screened 216 CKD cats and enrolled 26 with elevated indoxyl sulfate: 6 received mouse rAIM, 5 feline rAIM, 15 untreated controls. Survival at 360 days was \~0.83 and \~0.8 for the treated arms against 0.20 for controls. Median control survival was 167 days. Eleven treated cats total. It is explicitly labelled exploratory and non-pivotal.

Two things to carry forward from it. First, mouse AIM worked in cats — relevant to how much immunogenicity actually bites over a treatment course. Second, the 9 enrolled cats with *lower* indoxyl sulfate showed 100% survival untreated, which means patient selection is doing real work in that survival gap.

**The "cats will live to 30" claims** trace to Miyazaki's own framing in a Jiji interview — the reasoning being that CKD is what kills cats, so fixing it roughly doubles lifespan. The figure has since been laundered through content farms that add fabricated senolytic studies. Treat the 30-year number as promotional, not predictive.

## The engineering thesis

> **REVISED 7 October 2026.** The thesis has been narrowed by the C191
> collision. See `NOTES.md` §"Kudo 2026: the C191 collision."

FeliAIM works around the sequestration problem by brute force: inject enough recombinant AIM that some fraction stays free. The alternative is to fix the protein so it resists sequestration in the first place.

**The C191 collision** closes a route that was already dead on the binding
side. Kudo et al. 2026 (PMC13377098) showed that CD5L's kidney-protective
antioxidative effect depends on "the solitary cysteine residue in SRCR2" —
which is C191, the same atom that forms the 2.07 Å interchain disulfide to
IgM μ C414. Mutant C191S loses ALL antioxidative activity. But Wang's SPR
also showed C191S does **not** reduce IgM binding (Kd 13.2 ± 2.2 nM,
unchanged from wild type) — the disulfide is a post-binding lock, not the
binding itself. So C191 mutation fails on **both** sides: it does not escape
sequestration (Wang) and it destroys the therapeutic mechanism (Kudo).

**The narrowed question: can the C191–C414 disulfide be prevented without
mutating C191?** Engineering the IgM side or the interface geometry, not the
cysteine itself.

Wang 2024's peer review file confirms this is viable in principle: the
authors admit the disulfide "may not be a rapid process and does not seem to
occur efficiently during the SPR experiment." The ~60-second non-covalent
off-rate means CD5L docks to IgM reversibly; the disulfide forms later and
locks it permanently. If the disulfide can be blocked, the non-covalent
complex turns over in ~60 seconds — free AIM cycles on and off IgM instead
of being permanently trapped. The authors also state that release requires
**two keys**: breaking the disulfide AND reducing calcium. Blocking either
one alone may suffice.

**Routes that survive the collision:**

1. **Block the disulfide without touching C191.** Modify the IgM-side partner
   (μ C414), engineer steric bulk at the interface to prevent the cysteine
   pair from approaching, or use a small molecule to cap C414 selectively.
   All require understanding the interface geometry, which the cryo-EM
   structures (8WYR, 8WYS) provide.
2. **Exploit the calcium dependence.** Calcium does not change CD5L's global
   fold (Wang Supp Fig 5, CD spectroscopy); it stabilises the SRCR3 binding
   face locally. A variant with reduced calcium-binding in SRCR3 would dock
   less tightly without affecting C191's antioxidative chemistry in SRCR2.
3. **Rescue half-life.** Still the trap. IgM binding is probably what maintains
   the circulating reservoir; free AIM is \~40 kDa, below the glomerular
   filtration cutoff. A successful intervention may need a half-life module.

**The old levers ("reduce affinity 10-100×, target a tuned reduction") are
withdrawn.** They assumed mutating the binding interface was the path, which
requires touching C191. The new question is binary: can the disulfide be
blocked? If yes, the non-covalent complex is transient by default.

## IP position

**Not legal advice. A freedom-to-operate opinion is needed before any spend beyond compute.**

Miyazaki holds US10349640B2, *Preventive or therapeutic agent for kidney disease*, assigned care of the Institute for AIM Medicine. Designing around the sequence claims with an engineered variant is plausible. The harder problem is method-of-use: a claim covering administration of AIM to treat feline renal disease could reach a variant regardless of how different the sequence is.

Any licensing route runs through Miyazaki personally, and the Japan-first posture suggests he intends to control the rollout.

**What this means practically:** the computational work is cheap and uncontested, so doing it costs little even if FTO later proves restrictive. But the order matters — get an FTO read before committing to wet lab, not after. A dated record of independently developed work also matters if university IP policy enters the picture via a sponsored research agreement.

An engineered variant in which the C191–C414 disulfide is blocked without
mutating C191 is a composition the existing patent does not describe. Whether
that is enough is a lawyer's call.
