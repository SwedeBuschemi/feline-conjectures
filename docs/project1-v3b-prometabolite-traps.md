# Project 1 v3b — Systematic Phase I Pro-Metabolite Feline `UGT1A6`/`UGT2B31`/`ACSM` Trap Audit

**Date:** 2026-12-19 (`v1.2.1` unified full-corpus rescan & stoichiometric verification)  
**Project:** Feline Conjectures (a creation of the NioLiv project)  
**Reproducible Script:** [`scripts/feline_prometabolite_scanner.py`](../scripts/feline_prometabolite_scanner.py) (`--selftest` `9/9` passing, live code & stoichiometric parity verified)  
**CLI Integration:** [`scripts/feline_pharmacology_cli.py`](../scripts/feline_pharmacology_cli.py) (`--check-metabolites` mode; `--selftest` `17/17` passing)  
**Machine-Readable Output:** [`data/feline-prometabolite-traps.json`](../data/feline-prometabolite-traps.json)

---

## 1. Motivation: Generalizing the `FC-12` Pro-Metabolite Blindspot

Parent-structure drug screeners miss **pro-metabolite conjugation traps**: drugs whose administered parent structure lacks a free phenolic hydroxyl or carboxylic acid, yet whose canonical Phase I bioactivation or hydrolysis unmasks a high-affinity substrate for feline-deficient conjugation pathways (`UGT1A6` planar phenols, `UGT2B31` acyl/fibrate carboxylates, or hepatic `ACSM`/glycine conjugation).

In Project 1b (`FC-12`), we highlighted the canonical cardiology example: **pimobendan** (`C19H18N4O2`, aryl-methoxy parent) passes parent-only phenolic screening cleanly, yet CYP-mediated *O*-demethylation converts it to its active inodilator metabolite **UD-CG 212** (`C18H16N4O2`, free phenolic `-OH`), triggering a feline `UGT1A6` glucuronidation bottleneck (explaining feline plasma accumulation of UD-CG 212 relative to dogs).

**Project 1 v3b (`v1.2.1` full-corpus edition)** generalizes this check deterministically across **all 161 deduplicated compounds** curated across the entire NioLiv pharmacology library (`v0` ground-truth and repurposing sets, `v1` Vet/OTC panel, `v2` CKD co-triage panel, `p1b` HCM/cardiorenal panel, `v3d` 24-drug oncology/clinical panel, `p1c` diabetes panel, plus 3 non-overlapping clinical pro-metabolite benchmarks: `codeine`, `fenofibrate`, and `phenytoin`), enforcing element-by-element mass conservation and closed-shell nitrogen-rule valence parity on every generated metabolite (for both Kekulé PubChem SMILES and lowercase OpenSMILES).

---

## 2. Deterministic SMILES-Graph Phase I Rule Engine (Zero External Dependencies)

Implemented in `scripts/feline_prometabolite_scanner.py` using pure-Python molecular graph parsing (matching the zero-dependency architecture of `feline_metabolic_classifier.py`) and partitioned strictly into two evidentiary tiers so low-fraction oxidative watches never inflate high-confidence alerts:

| Tier | Rule | Graph Transformation | Clinical / Mechanistic Prototype |
| :--- | :--- | :--- | :--- |
| **Tier 1 (Canonical Unmasking)** | `aryl_O_demethylation` | `Ar-O-CH3` -> `Ar-OH` | Pimobendan -> UD-CG 212 (`C18H16N4O2`); Tramadol -> M1 (`C15H23NO2`); Codeine -> Morphine (`C17H19NO3`) |
| **Tier 1 (Canonical Unmasking)** | `aryl_O_deethylation` | `Ar-O-CH2CH3` -> `Ar-OH` | Dapagliflozin -> *O*-deethylated phenol (`C19H21ClO6`) |
| **Tier 1 (Canonical Unmasking)** | `ester_hydrolysis` | `R-C(=O)-O-R'` -> `R-COOH` + `HO-R'` | Fenofibrate (`C20H21ClO4`) -> Fenofibric acid (`C17H15ClO4`, `UGT2B31`); Aspirin -> Salicylic acid (`C7H6O3`); Methyl salicylate -> Salicylic acid (`C7H6O3`) |
| **Tier 1 (Canonical Unmasking)** | `benzylic_alcohol_oxidation` | `Ar-CH2OH` -> `Ar-COOH` | Benzyl alcohol (`C7H8O`) -> Benzoic acid (`C7H6O2`) |
| **Tier 1 (Two-Step Unmasking)** | `ester_hydrolysis_then_benzylic_oxidation` | `Ar-CH2-O-C(=O)-R` -> `Ar-CH2OH` -> `Ar-COOH` | Permethrin (`C21H20Cl2O3`) -> 3-phenoxybenzoic acid (`3-PBA`, `C13H10O3`) |
| **Tier 2 (Secondary Oxidative Watch)** | `phenyl_para_hydroxylation` | Unsubstituted monosubstituted phenyl ring -> *p*-hydroxyphenyl (`Ar-OH`) | Phenytoin (`C15H12N2O2`) -> *p*-HPPH (`C15H12N2O3`, feline half-life >40–100 h) |
| **Tier 2 (Secondary Oxidative Watch)** | `aryl_O_cyclic_or_branched_ether_dealkylation` | Exocyclic non-Me/Et `Ar-O-CH(R1)(R2)` / `Ar-O-THF` -> `Ar-OH` | Empagliflozin (`C23H27ClO7`, `Ar-O-THF`) & Bexagliflozin (`C24H29ClO7`) -> `C19H21ClO6` phenolic aglycone watch |

Every generated metabolite graph is scored through the full `v2` feline mechanistic pathway classifier (`score_smiles`), and a Tier 1 hidden blindspot is called **only** when:
1. The parent compound scored non-high-risk (`LOW` or `MODERATE` tier), **and**
2. A Tier 1 canonical metabolite unmasks **at least one newly triggered feline conjugation trap flag** (`len(newly_unmasked_flags) > 0`) that was absent on the parent.

---

## 3. Corpus-Wide Audit Results (`n = 161` Unique Deduplicated Compounds)

| Category | Count | Share of Corpus | Interpretation |
| :--- | ---: | ---: | :--- |
| **Tier 1 Hidden Blindspots (parent non-high-risk -> newly unmasked flag)** | **17** | 10.6% | Missed by parent-only screening (`13` core + `4` `v3d`: `sildenafil`, `prazosin`, `vincristine`, `vinblastine`); escalates `--check-metabolites` tier |
| **Tier 1 Amplifiers on Already-Flagged Parents** | **13** | 8.1% | Parent already flagged; Phase I adds a second defective pathway or extra phenolic `-OH` (incl. `doxorubicin`, `etoposide`) |
| **Tier 2 Secondary Oxidative Watch Only** | **22** | 13.7% | Unsubstituted phenyl *para*-hydroxylation or non-Me/Et cyclic/branched aryl-ether watch (e.g., `phenytoin`, `mavacamten`, `empagliflozin`, `bexagliflozin`) |
| **No Additional Phase I Unmasking — Parent Already Flagged** | **50** | 31.1% | Parent structure already triggers `HIGH`/`MODERATE` feline alert (e.g., `acetaminophen`, `salicylic_acid`, `ibuprofen`, `fluorouracil`, `capecitabine`) — separated cleanly from truly low-risk compounds |
| **Truly Clean (`LOW` Parent Risk & `0` Tier 1/Tier 2 Traps)** | **59** | 36.6% | Includes negative controls (`gabapentin`, `levetiracetam`, `ruxolitinib`, `velagliflozin`, `canagliflozin`, `gemcitabine`, `fluconazole`, `linagliptin`) |
| **Total Deduplicated Compounds Scanned** | **161** | 100.0% | `158` unique clinical/repurposing drugs + `3` non-overlapping prodrug benchmarks (`0` duplicate IDs or SMILES; `100%` stoichiometry verified) |

---

## 4. The 17 Tier 1 Hidden Blindspots (Missed by Parent-Only Screening)

| Compound | Source Panel | Parent Formula (`Tier`) | Tier 1 Reaction | Metabolite Formula | Newly Unmasked Feline Flag | Clinical / Literature Context |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Pimobendan** | `v0_ground_truth` | `C19H18N4O2` (`LOW`) | `aryl_O_demethylation` | `C18H16N4O2` (`UD-CG 212`) | `UGT1A6_planar_or_polyphenol` | **Validated (`FC-12`):** Active phenolic metabolite accumulates in cats vs. dogs due to `UGT1A6` pseudogenization. |
| **Tramadol** | `v0_ground_truth` | `C16H25NO2` (`LOW`) | `aryl_O_demethylation` | `C15H23NO2` (`M1` / *O*-desmethyltramadol) | `UGT1A6_planar_or_polyphenol` | **Validated:** Cats produce and accumulate higher `M1` levels than dogs specifically because cats cannot glucuronidate `M1` efficiently (explaining stronger feline opioid analgesia and dysphoria). |
| **Codeine** *(benchmark)* | `v3b_benchmark` | `C18H21NO3` (`MODERATE`) | `aryl_O_demethylation` | `C17H19NO3` (`Morphine`) | `UGT1A6_planar_or_polyphenol` | **Validated:** CYP2D *O*-demethylation yields phenolic morphine, which cats clear slowly via impaired `UGT1A6`/glucuronidation. |
| **Fenofibrate** *(benchmark)* | `v3b_benchmark` | `C20H21ClO4` (`LOW`) | `ester_hydrolysis` | `C17H15ClO4` (`Fenofibric acid`) | `UGT2B31_fibrate_gem_dimethyl_acyl_glucuronide_v2` | **Validated (`FC-04`):** Ester prodrug hides the gem-dimethyl fibric acid until plasma/hepatic esterases release fenofibric acid (`UGT2B31` substrate). |
| **Dapagliflozin** | `v0_repurposing` | `C21H25ClO6` (`LOW`) | `aryl_O_deethylation` | `C19H21ClO6` | `UGT1A6_planar_or_polyphenol` | **Actionable class contrast:** `dapagliflozin` carries a linear aryl-ethoxy group (Tier 1 *O*-deethylation -> `C19H21ClO6`), `empagliflozin` (`Ar-O-THF`) and `bexagliflozin` (`Ar-O-CH2CH2O-cPr`) trigger Tier 2 secondary aryl-ether watches (`-> C19H21ClO6`), whereas `velagliflozin` (*Senvelgo*) and `canagliflozin` lack aryl ethers altogether (`0` Tier 1 and `0` Tier 2 traps). |
| **Bosentan** | `v2_ckd_cotriage` | `C27H29N5O6S` (`LOW`) | `aryl_O_demethylation` | `C26H27N5O6S` (`Ro 47-8634`) | `UGT1A6_planar_or_polyphenol` | **New CKD-repurposing caveat:** In `v2`, non-carboxylate `bosentan` avoided `OAT1` CKD retention, but CYP2C9/3A4 *O*-demethylation produces phenolic `Ro 47-8634` (pharmacologically active). Feline `CYP2C` contraction (`FC-12`) + `UGT1A6` loss make feline hepatobiliary clearance of `Ro 47-8634` unpredictable without feline microsomes. |
| **Atrasentan** | `v2_ckd_cotriage` | `C29H38N2O6` (`LOW`) | `aryl_O_demethylation` | `C28H36N2O6` | `UGT1A6_planar_or_polyphenol` | **New CKD-repurposing caveat:** Selective `EDNRA` antagonist carries an aryl-methoxy group (*O*-demethylation is a major human clearance pathway alongside acyl glucuronidation). |
| **Apixaban** | `p1b_hcm_cardiorenal` | `C25H25N5O4` (`LOW`) | `aryl_O_demethylation` | `C24H23N5O4` (*O*-demethyl apixaban) | `UGT1A6_planar_or_polyphenol` | **Important sulfation-rescue nuance:** *O*-demethyl apixaban is a major human metabolite cleared predominantly as **O-demethyl apixaban sulfate** via `SULT1A1` (intact in cats, saturable at high dose) alongside unchanged biliary/renal excretion. Illustrates why Tier 1 flags structural competence and must be paired with *fm* / sulfation kinetics. |
| **Diltiazem** | `v0_ground_truth` | `C22H26N2O4S` (`LOW`) | `aryl_O_demethylation` | `C21H24N2O4S` (*O*-desmethyl diltiazem) | `UGT1A6_planar_or_polyphenol` | Used routinely in feline HCM, yet exhibits highly variable, saturable feline first-pass hepatic clearance; *O*-demethylation of its *p*-methoxyphenyl ring yields a phenolic metabolite alongside deacetyl-diltiazem. |
| **Omeprazole** | `v0_ground_truth` | `C17H19N3O3S` (`LOW`) | `aryl_O_demethylation` | `C16H17N3O3S` (5-*O*-desmethylomeprazole) | `UGT1A6_planar_or_polyphenol` | Widely used safely in cats (`q12h`), illustrating the **fm caveat**: sulfoxidation and pyridine-methyl hydroxylation dominate over benzimidazole *O*-demethylation in vivo. |
| **Maropitant** *(Cerenia)* | `v1_vet_otc` | `C32H40N2O` (`LOW`) | `aryl_O_demethylation` | `C31H38N2O` | `UGT1A6_planar_or_polyphenol` | Approved feline antiemetic cleared mainly by CYP3A/2D6 aliphatic *tert*-butyl hydroxylation (with nonlinear feline PK above label doses); also carries a Tier 2 phenyl ring. |
| **Guaifenesin** | `v1_vet_otc` | `C10H14O4` (`MODERATE`) | `aryl_O_demethylation` | `C9H12O4` (catechol ether) | `UGT1A6_planar_or_polyphenol` | Veterinary muscle relaxant/expectorant; *O*-demethylation exposes a catechol-like phenol, though primary feline/mammalian clearance is alcohol oxidation to $\beta$-(2-methoxyphenoxy)lactic acid. |
| **Trimethoprim** | `v1_vet_otc` | `C14H18N4O3` (`LOW`) | `aryl_O_demethylation` | `C13H16N4O3` | `UGT1A6_planar_or_polyphenol` | Trimethoxyphenyl ring can *O*-demethylate (3'- and 4'-*O*-demethyl metabolites are glucuronidated/sulfated in mammals), though renal clearance of unchanged drug is substantial. |
| **Sildenafil** | `v3d_oncology_clinical` | `C22H30N6O4S` (`LOW`) | `aryl_O_deethylation` | `C20H26N6O4S` | `UGT1A6_planar_or_polyphenol` | *O*-deethylation of the ethoxyphenyl sulfonamide ring unmasks a phenolic `UGT1A6` substrate (`C20H26N6O4S`), whereas primary human clearance is hepatic CYP3A4 > CYP2C9 *N*-demethylation. |
| **Prazosin** | `v3d_oncology_clinical` | `C19H21N5O4` (`LOW`) | `aryl_O_demethylation` | `C18H19N5O4` | `UGT1A6_planar_or_polyphenol` | Widely used off-label in feline urethral obstruction/FIC; 6-*O*- and 7-*O*-demethylation of its dimethoxyquinazoline core yield phenolic `C18H19N5O4` (`UGT1A6` substrates requiring feline sulfation/biliary clearance). |
| **Vincristine** | `v3d_oncology_clinical` | `C46H56N4O10` (`LOW`) | `aryl_O_demethylation` | `C45H54N4O10` | `UGT1A6_planar_or_polyphenol` | Illustrates the *fm* boundary: structurally carries an aryl-OMe (`-> C45H54N4O10`) and methyl ester, yet clears predominantly unchanged/biliary via CYP3A & ABCB1 (`P-gp`). |
| **Vinblastine** | `v3d_oncology_clinical` | `C46H58N4O9` (`LOW`) | `aryl_O_demethylation` | `C45H56N4O9` | `UGT1A6_planar_or_polyphenol` | Same Vinca alkaloid *fm* boundary as vincristine (`-> C45H56N4O9`; hepatobiliary CYP3A/ABCB1 dominant). |

---

## 5. Tier 1 Amplifiers on Already-Flagged Parents (`n = 13`)

These 13 compounds already triggered a feline mechanistic flag on the parent structure, and Phase I transformation either **adds a second defective feline pathway** (true dual-hit amplification) or increases phenolic `-OH` load:

- **Dual-pathway amplifiers (`len(newly_unmasked_flags) > 0`, 7 compounds):**
  - **Aspirin** (`C9H8O4`, parent `UGT2B31`) --[`ester_hydrolysis`]--> **Salicylic acid** (`C7H6O3`, adds `UGT1A6_planar_or_polyphenol`)
  - **Methyl salicylate** (`C8H8O3`, parent `UGT1A6`) --[`ester_hydrolysis`]--> **Salicylic acid** (`C7H6O3`, adds `UGT2B31_acyl_or_glycine_carboxylate`)
  - **Naproxen** (`C14H14O3`, parent `UGT2B31`) --[`aryl_O_demethylation`]--> **6-*O*-desmethylnaproxen** (`C13H12O3`, adds `UGT1A6_planar_or_polyphenol`; matches naproxen's extreme feline half-life ~35–74 h)
  - **Benzyl alcohol** (`C7H8O`, parent `benzylic`) --[`benzylic_alcohol_oxidation`]--> **Benzoic acid** (`C7H6O2`, adds `UGT2B31_acyl_or_glycine_carboxylate` / glycine exhaustion)
  - **Permethrin** (`C21H20Cl2O3`, parent `benzylic`) --[`ester_hydrolysis_then_benzylic_oxidation`]--> **3-phenoxybenzoic acid (`3-PBA`, `C13H10O3`)** (adds `UGT2B31_acyl_or_glycine_carboxylate`)
  - **Benzocaine** (`C9H11NO2`, parent `NAT2_arylamine`) --[`ester_hydrolysis`]--> ***p*-aminobenzoic acid (`PABA`, `C7H7NO2`)** (adds `UGT2B31_acyl_or_glycine_carboxylate`)
  - **Cisapride** (`C23H29ClFN3O4`, parent `NAT2_arylamine`) --[`aryl_O_demethylation`]--> `C22H27ClFN3O4` (adds `UGT1A6_planar_or_polyphenol`)
- **Additional phenolic `-OH` unmasking on already-phenolic parents (`6` compounds):** `eugenol` (`1 -> 2` phenolic OH), `curcumin` (`2 -> 3`), `mycophenolic_acid` (`1 -> 2`), `silybin` (`3 -> 4`), `doxorubicin` (`C27H29NO11 -> C26H27NO11`), and `etoposide` (`C29H32O13 -> C28H30O13`).

---

## 6. Tier 2 Secondary Oxidative Watch (`n = 22`) & Myosin-Inhibitor Contrast

Twenty-two additional compounds carry either an unsubstituted phenyl ring (`phenyl_para_hydroxylation`) or a secondary cyclic/branched aryl-alkyl ether (`aryl_O_cyclic_or_branched_ether_dealkylation`) without any Tier 1 hidden trap:
- **Positive benchmark:** **Phenytoin** (`C15H12N2O2`) -> ***p*-HPPH** (`C15H12N2O3`, `UGT1A6` substrate; classic feline toxicity with $t_{1/2} \approx 40\text{--}108\text{ h}$).
- **SGLT2 inhibitor secondary aryl-ether contrast:** **Empagliflozin** (`Ar-O-THF`) and **bexagliflozin** (`Ar-O-CH2CH2O-cPr`) trigger Tier 2 oxidative O-dealkylation watches (`-> C19H21ClO6`), cleanly distinguishing them from `C`-aryl `velagliflozin` (*Senvelgo*) and `canagliflozin` (`0` Tier 1 and `0` Tier 2 traps).
- **Cardiology conjugation contrast (`Project 1b`):** **Mavacamten** (*Camzyos*) triggers the Tier 2 `phenyl_para_hydroxylation` conjugation watch on top of its primary `CYP2C19`/`CYP2C9` oxidative hazard (`~82%` human CYP2C), whereas **aficamten** carries `0` Tier 1 and `0` Tier 2 *conjugation* traps (note: in human clinical PK, aficamten still relies ~57% on CYP2C9/2C19 alongside CYP3A/2D6 — see `Project 1b v2b` calibrated PBPK).
- Other Tier 2 watches (`18` additional compounds, e.g., `ketoprofen`, `diazepam`, `fluoxetine`, `phenobarbital`, `pirfenidone`, `flurbiprofen`, `cetirizine`, `diphenhydramine`, `fentanyl`, `fenbendazole`, `roxadustat`, `phenol`, `benzoic_acid`, `phenazopyridine`, `atenolol`, `gemfibrozil`, `capromorelin`, `itraconazole`) are intentionally separated from Tier 1 because many are cleared primarily unchanged (`cetirizine`, `atenolol`), via N-dealkylation/CYP3A (`fentanyl`, `fluoxetine`, `itraconazole`), or via sulfoxidation (`fenbendazole`) rather than *para*-hydroxylation.

---

## 7. CLI Usage & Verification

Pro-metabolite screening is now wired directly into `scripts/feline_pharmacology_cli.py`:

```bash
python scripts/feline_pharmacology_cli.py \
  --smiles "CC(C)OC(=O)C(C)(C)Oc1ccc(C(=O)c2ccc(Cl)cc2)cc1" \
  --name "Fenofibrate" \
  --check-metabolites
```

Verification suite (all passing offline with live code & stoichiometric parity assertions):
- `python scripts/feline_prometabolite_scanner.py --selftest` -> **`10/10` PASSED** (exact IUPAC Hill formulas, Weisfeiler-Lehman constitutional regioisomer preservation & SMILES atom-order invariance on `omeprazole`, Kekulé vs. OpenSMILES equivalence, reaction-graph element balance & even-electron nitrogen-rule parity across all `161` compounds, `empagliflozin` Tier 2 `Ar-O-THF -> C19H21ClO6`, and clean separation of parent-flagged toxins from truly low-risk compounds).
- `python scripts/feline_pharmacology_cli.py --selftest` -> **`19/19` PASSED** (including conjugated 1,2,4,5 `capecitabine` 5-fluorocytosine carbamate `HIGH_RISK` rule, SMILES atom-order invariance under `--check-metabolites`, Kekulé `sildenafil -> C20H26N6O4S` & `prazosin -> C18H19N5O4` tier escalation, PubChem Kekulé 4-quinolone/purine parity, and ECCS renal CKD clearance rules).
- Downstream regression checks: `feline_ckd_omics_integration.py --selftest` (`10/10`) and `feline_hcm_cardiorenal_triage.py --selftest` (`9/9`).

---

## 8. Explicit Scientific Boundaries & Limitations

1. **Structural competence $\neq$ quantitative *in vivo* fraction metabolized ($f_m$):** As `omeprazole`, `diltiazem`, `maropitant`, and `apixaban` demonstrate, carrying an `Ar-O-Me` substituent proves a drug *can* yield a `UGT1A6`-dependent phenol, not that *O*-demethylation dominates feline clearance or overwhelms intact `SULT1A1` sulfation. Tier 1 hits are triage prompts for feline hepatic microsome metabolite-ID (`LC-MS/MS` with UDPGA + PAPS cofactors), not clinical contraindications on their own.
2. **Reaction scope boundaries:** The deterministic graph engine covers five canonical Tier 1 Phase I unmasking transformations (`Ar-O-Me`, `Ar-O-Et`, acyclic carboxylic/aryl ester hydrolysis excluding carbamates, benzylic alcohol oxidation, and two-step pyrethroid ester->3-PBA unmasking) plus two Tier 2 secondary oxidative watch rules (`phenyl_para_hydroxylation` and cyclic/branched aryl-alkyl ether O-dealkylation such as `empagliflozin` and `bexagliflozin`). It does not yet model oxidative *N*-dealkylation to reactive quinone-imines, epoxide-diol pathways, or stereo-selective CYP isoform regioselectivity.
