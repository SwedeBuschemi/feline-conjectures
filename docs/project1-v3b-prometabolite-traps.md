# Project 1 v3b — Systematic Phase I Pro-Metabolite Feline `UGT1A6`/`UGT2B31`/`ACSM` Trap Audit

**Date:** 2026-12-18  
**Project:** Feline Conjectures (a creation of the NioLiv project)  
**Reproducible Script:** [`scripts/feline_prometabolite_scanner.py`](../scripts/feline_prometabolite_scanner.py) (`--selftest` `8/8` passing)  
**CLI Integration:** [`scripts/feline_pharmacology_cli.py`](../scripts/feline_pharmacology_cli.py) (`--check-metabolites` mode; `--selftest` `14/14` passing)  
**Machine-Readable Output:** [`data/feline-prometabolite-traps.json`](../data/feline-prometabolite-traps.json)

---

## 1. Motivation: Generalizing the `FC-12` Pro-Metabolite Blindspot

Parent-structure drug screeners miss **pro-metabolite conjugation traps**: drugs whose administered parent structure lacks a free phenolic hydroxyl or carboxylic acid, yet whose canonical Phase I bioactivation or hydrolysis unmasks a high-affinity substrate for feline-deficient conjugation pathways (`UGT1A6` planar phenols, `UGT2B31` acyl/fibrate carboxylates, or hepatic `ACSM`/glycine conjugation).

In Project 1b (`FC-12`), we highlighted the canonical cardiology example: **pimobendan** (`C19H18N4O2`, aryl-methoxy parent) passes parent-only phenolic screening cleanly, yet CYP-mediated *O*-demethylation converts it to its active inodilator metabolite **UD-CG 212** (`C18H16N4O2`, free phenolic `-OH`), triggering a feline `UGT1A6` glucuronidation bottleneck (explaining feline plasma accumulation of UD-CG 212 relative to dogs).

**Project 1 v3b** generalizes this check deterministically across **all 134 deduplicated compounds** curated across the NioLiv pharmacology panels (`v0` ground-truth and repurposing sets, `v1` Vet/OTC panel, `v2` CKD co-triage panel, `p1b` HCM/cardiorenal panel, plus 3 clinical pro-metabolite benchmarks: `codeine`, `fenofibrate`, and `phenytoin`).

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

Every generated metabolite graph is scored through the full `v2` feline mechanistic pathway classifier (`score_smiles`), and a Tier 1 hidden blindspot is called **only** when:
1. The parent compound scored non-high-risk (`LOW` or `MODERATE` tier), **and**
2. A Tier 1 canonical metabolite unmasks **at least one newly triggered feline conjugation trap flag** (`len(newly_unmasked_flags) > 0`) that was absent on the parent.

---

## 3. Corpus-Wide Audit Results (`n = 134` Unique Compounds)

| Category | Count | Share of Corpus | Interpretation |
| :--- | ---: | ---: | :--- |
| **Tier 1 Hidden Blindspots (parent non-high-risk -> newly unmasked flag)** | **13** | 9.7% | Missed by parent-only screening; requires feline metabolite-ID / *fm* check |
| **Tier 1 Amplifiers on Already-Flagged Parents** | **11** | 8.2% | Parent already flagged; Phase I adds a second defective pathway or extra phenolic `-OH` |
| **Tier 2 *para*-Hydroxylation Watch Only** | **16** | 11.9% | Unsubstituted phenyl ring; secondary CYP oxidation watch (e.g., phenytoin, mavacamten) |
| **Clean (No Tier 1 or Tier 2 Unmasked Traps)** | **94** | 70.1% | Includes negative controls (`gabapentin`, `levetiracetam`, `ruxolitinib`, `aficamten`, `velagliflozin`, `canagliflozin`) |
| **Total Deduplicated Compounds Scanned** | **134** | 100.0% | 0 duplicate IDs or SMILES across all 6 source panels |

---

## 4. The 13 Tier 1 Hidden Blindspots (Missed by Parent-Only Screening)

| Compound | Source Panel | Parent Formula (`Tier`) | Tier 1 Reaction | Metabolite Formula | Newly Unmasked Feline Flag | Clinical / Literature Context |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Pimobendan** | `v0_ground_truth` | `C19H18N4O2` (`LOW`) | `aryl_O_demethylation` | `C18H16N4O2` (`UD-CG 212`) | `UGT1A6_planar_or_polyphenol` | **Validated (`FC-12`):** Active phenolic metabolite accumulates in cats vs. dogs due to `UGT1A6` pseudogenization. |
| **Tramadol** | `v0_ground_truth` | `C16H25NO2` (`LOW`) | `aryl_O_demethylation` | `C15H23NO2` (`M1` / *O*-desmethyltramadol) | `UGT1A6_planar_or_polyphenol` | **Validated:** Cats produce and accumulate higher `M1` levels than dogs specifically because cats cannot glucuronidate `M1` efficiently (explaining stronger feline opioid analgesia and dysphoria). |
| **Codeine** *(benchmark)* | `v3b_benchmark` | `C18H21NO3` (`MODERATE`) | `aryl_O_demethylation` | `C17H19NO3` (`Morphine`) | `UGT1A6_planar_or_polyphenol` | **Validated:** CYP2D *O*-demethylation yields phenolic morphine, which cats clear slowly via impaired `UGT1A6`/glucuronidation. |
| **Fenofibrate** *(benchmark)* | `v3b_benchmark` | `C20H21ClO4` (`LOW`) | `ester_hydrolysis` | `C17H15ClO4` (`Fenofibric acid`) | `UGT2B31_fibrate_gem_dimethyl_acyl_glucuronide_v2` | **Validated (`FC-05`):** Ester prodrug hides the gem-dimethyl fibric acid until plasma/hepatic esterases release fenofibric acid (`UGT2B31` substrate). |
| **Dapagliflozin** | `v0_repurposing` | `C21H25ClO6` (`LOW`) | `aryl_O_deethylation` | `C19H21ClO6` | `UGT1A6_planar_or_polyphenol` | **Actionable class contrast:** Among SGLT2 inhibitors, `dapagliflozin` carries an aryl-ethoxy substituent capable of *O*-deethylation to a phenol, whereas `velagliflozin` (*Senvelgo*), `canagliflozin`, and `empagliflozin` stay clean. *(Note: `bexagliflozin` carries a cyclopropyloxy ether not covered by linear `O`-Me/`O`-Et rules and still warrants empirical feline metabolite check.)* |
| **Bosentan** | `v2_ckd_cotriage` | `C27H29N5O6S` (`LOW`) | `aryl_O_demethylation` | `C26H27N5O6S` (`Ro 47-8634`) | `UGT1A6_planar_or_polyphenol` | **New CKD-repurposing caveat:** In `v2`, non-carboxylate `bosentan` avoided `OAT1` CKD retention, but CYP2C9/3A4 *O*-demethylation produces phenolic `Ro 47-8634` (pharmacologically active). Feline `CYP2C` contraction (`FC-12`) + `UGT1A6` loss make feline hepatobiliary clearance of `Ro 47-8634` unpredictable without feline microsomes. |
| **Atrasentan** | `v2_ckd_cotriage` | `C29H38N2O6` (`LOW`) | `aryl_O_demethylation` | `C28H36N2O6` | `UGT1A6_planar_or_polyphenol` | **New CKD-repurposing caveat:** Selective `EDNRA` antagonist carries an aryl-methoxy group (*O*-demethylation is a major human clearance pathway alongside acyl glucuronidation). |
| **Apixaban** | `p1b_hcm_cardiorenal` | `C25H25N5O4` (`LOW`) | `aryl_O_demethylation` | `C24H23N5O4` (*O*-demethyl apixaban) | `UGT1A6_planar_or_polyphenol` | **Important sulfation-rescue nuance:** *O*-demethyl apixaban is a major human metabolite cleared predominantly as **O-demethyl apixaban sulfate** via `SULT1A1` (intact in cats, saturable at high dose) alongside unchanged biliary/renal excretion. Illustrates why Tier 1 flags structural competence and must be paired with *fm* / sulfation kinetics. |
| **Diltiazem** | `v0_ground_truth` | `C22H26N2O4S` (`LOW`) | `aryl_O_demethylation` | `C21H24N2O4S` (*O*-desmethyl diltiazem) | `UGT1A6_planar_or_polyphenol` | Used routinely in feline HCM, yet exhibits highly variable, saturable feline first-pass hepatic clearance; *O*-demethylation of its *p*-methoxyphenyl ring yields a phenolic metabolite alongside deacetyl-diltiazem. |
| **Omeprazole** | `v0_ground_truth` | `C17H19N3O3S` (`LOW`) | `aryl_O_demethylation` | `C16H17N3O3S` (5-*O*-desmethylomeprazole) | `UGT1A6_planar_or_polyphenol` | Widely used safely in cats (`q12h`), illustrating the **fm caveat**: sulfoxidation and pyridine-methyl hydroxylation dominate over benzimidazole *O*-demethylation in vivo. |
| **Maropitant** *(Cerenia)* | `v1_vet_otc` | `C32H40N2O` (`LOW`) | `aryl_O_demethylation` | `C31H38N2O` | `UGT1A6_planar_or_polyphenol` | Approved feline antiemetic cleared mainly by CYP3A/2D6 aliphatic *tert*-butyl hydroxylation (with nonlinear feline PK above label doses); also carries a Tier 2 phenyl ring. |
| **Guaifenesin** | `v1_vet_otc` | `C10H14O4` (`MODERATE`) | `aryl_O_demethylation` | `C9H12O4` (catechol ether) | `UGT1A6_planar_or_polyphenol` | Veterinary muscle relaxant/expectorant; *O*-demethylation exposes a catechol-like phenol, though primary feline/mammalian clearance is alcohol oxidation to $\beta$-(2-methoxyphenoxy)lactic acid. |
| **Trimethoprim** | `v1_vet_otc` | `C14H18N4O3` (`LOW`) | `aryl_O_demethylation` | `C13H16N4O3` | `UGT1A6_planar_or_polyphenol` | Trimethoxyphenyl ring can *O*-demethylate (3'- and 4'-*O*-demethyl metabolites are glucuronidated/sulfated in mammals), though renal clearance of unchanged drug is substantial. |

---

## 5. Tier 1 Amplifiers on Already-Flagged Parents (`n = 11`)

These 11 compounds already triggered a feline mechanistic flag on the parent structure, and Phase I transformation either **adds a second defective feline pathway** (true dual-hit amplification) or increases phenolic `-OH` load:

- **Dual-pathway amplifiers (`len(newly_unmasked_flags) > 0`, 7 compounds):**
  - **Aspirin** (`C9H8O4`, parent `UGT2B31`) --[`ester_hydrolysis`]--> **Salicylic acid** (`C7H6O3`, adds `UGT1A6_planar_or_polyphenol`)
  - **Methyl salicylate** (`C8H8O3`, parent `UGT1A6`) --[`ester_hydrolysis`]--> **Salicylic acid** (`C7H6O3`, adds `UGT2B31_acyl_or_glycine_carboxylate`)
  - **Naproxen** (`C14H14O3`, parent `UGT2B31`) --[`aryl_O_demethylation`]--> **6-*O*-desmethylnaproxen** (`C13H12O3`, adds `UGT1A6_planar_or_polyphenol`; matches naproxen's extreme feline half-life ~35–74 h)
  - **Benzyl alcohol** (`C7H8O`, parent `benzylic`) --[`benzylic_alcohol_oxidation`]--> **Benzoic acid** (`C7H6O2`, adds `UGT2B31_acyl_or_glycine_carboxylate` / glycine exhaustion)
  - **Permethrin** (`C21H20Cl2O3`, parent `benzylic`) --[`ester_hydrolysis_then_benzylic_oxidation`]--> **3-phenoxybenzoic acid (`3-PBA`, `C13H10O3`)** (adds `UGT2B31_acyl_or_glycine_carboxylate`)
  - **Benzocaine** (`C9H11NO2`, parent `NAT2_arylamine`) --[`ester_hydrolysis`]--> ***p*-aminobenzoic acid (`PABA`, `C7H7NO2`)** (adds `UGT2B31_acyl_or_glycine_carboxylate`)
  - **Cisapride** (`C23H29ClFN3O4`, parent `NAT2_arylamine`) --[`aryl_O_demethylation`]--> `C22H27ClFN3O4` (adds `UGT1A6_planar_or_polyphenol`)
- **Additional phenolic `-OH` unmasking on already-phenolic parents (`4` compounds):** `eugenol` (`1 -> 2` phenolic OH), `curcumin` (`2 -> 3`), `mycophenolic_acid` (`1 -> 2`), and `silybin` (`3 -> 4`).

---

## 6. Tier 2 Secondary *para*-Hydroxylation Watch (`n = 16`) & Myosin-Inhibitor Contrast

Sixteen additional compounds carry an unsubstituted phenyl ring susceptible to CYP *para*-hydroxylation (`TIER2_SECONDARY_OXIDATIVE_WATCH`) without any Tier 1 hidden trap:
- **Positive benchmark:** **Phenytoin** (`C15H12N2O2`) -> ***p*-HPPH** (`C15H12N2O3`, `UGT1A6` substrate; classic feline toxicity with $t_{1/2} \approx 40\text{--}108\text{ h}$).
- **Cardiology contrast (`Project 1b`):** **Mavacamten** (`Camzyos`) triggers the Tier 2 `phenyl_para_hydroxylation` watch (on top of its primary `CYP2C19`/`CYP2C9` contraction hazard in `FC-12`), whereas **aficamten** (non-CYP2C, non-aryl-methoxy, no unsubstituted phenyl ring) lands in the **94-compound clean set** with `0` Tier 1 and `0` Tier 2 traps.
- Other Tier 2 watches (`ketoprofen`, `diazepam`, `fluoxetine`, `phenobarbital`, `pirfenidone`, `flurbiprofen`, `cetirizine`, `diphenhydramine`, `fentanyl`, `fenbendazole`, `roxadustat`, `phenol`, `benzoic_acid`, `phenazopyridine`) are intentionally separated from Tier 1 because many are cleared primarily unchanged (`cetirizine`), via N-dealkylation (`fentanyl`, `fluoxetine`), or via sulfoxidation (`fenbendazole`) rather than *para*-hydroxylation.

---

## 7. CLI Usage & Verification

Pro-metabolite screening is now wired directly into `scripts/feline_pharmacology_cli.py`:

```bash
python scripts/feline_pharmacology_cli.py \
  --smiles "CC(C)OC(=O)C(C)(C)Oc1ccc(C(=O)c2ccc(Cl)cc2)cc1" \
  --name "Fenofibrate" \
  --check-metabolites
```

Verification suite (all passing offline):
- `python scripts/feline_prometabolite_scanner.py --selftest` -> **`8/8` PASSED** (exact IUPAC Hill formulas for all benchmarks, `pimobendan -> UD-CG 212`, `tramadol -> M1`, `codeine -> morphine`, `fenofibrate -> fenofibric acid`, `aspirin -> salicylic acid`, two-step `permethrin -> 3-PBA`, Tier 2 `phenytoin -> p-HPPH`, 4 clean negative controls, and JSON deduplication check).
- `python scripts/feline_pharmacology_cli.py --selftest` -> **`14/14` PASSED** (including check #14 validating `--check-metabolites` on `Fenofibrate`).
- Downstream regression checks: `feline_ckd_omics_integration.py --selftest` (`10/10`) and `feline_hcm_cardiorenal_triage.py --selftest` (`9/9`).

---

## 8. Explicit Scientific Boundaries & Limitations

1. **Structural competence $\neq$ quantitative *in vivo* fraction metabolized ($f_m$):** As `omeprazole`, `diltiazem`, `maropitant`, and `apixaban` demonstrate, carrying an `Ar-O-Me` substituent proves a drug *can* yield a `UGT1A6`-dependent phenol, not that *O*-demethylation dominates feline clearance or overwhelms intact `SULT1A1` sulfation. Tier 1 hits are triage prompts for feline hepatic microsome metabolite-ID (`LC-MS/MS` with UDPGA + PAPS cofactors), not clinical contraindications on their own.
2. **Reaction scope boundaries:** The deterministic graph engine covers the five highest-yield feline Phase I unmasking transformations (`Ar-O-Me`, `Ar-O-Et`, carboxylic/aryl esters, benzylic alcohols, and unsubstituted phenyl *para*-hydroxylation). It does not yet model cycloalkyl aryl ethers (e.g., `bexagliflozin`), oxidative *N*-dealkylation to reactive quinone-imines, epoxide-diol pathways, or stereo-selective CYP isoform regioselectivity.
