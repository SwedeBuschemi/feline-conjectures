# Feline Conjectures — Open Feline Pharmacology, Cardiology Genomics & Immunoinformatics

[![DOI](https://zenodo.org/badge/github/1501360450.svg)](https://doi.org/10.5281/zenodo.25363276)

*A creation of the **NioLiv** project (*nio liv* — Swedish for "nine lives"), started as an independent citizen-science effort to bring open, reproducible computational synthesis to under-resourced feline medicine.*

**Status:** Project 1 (`v0`–`v3` incl. primary feline liver audit), Project 1b (`v1` Feline HCM genomics + clinical 4-cohort myocardial RNA-seq), and Project 2 (`v0`–`v2`) complete and locally verified (`2026-12-17`, 14 structured conjectures `FC-01`–`FC-14`).  
**Scope:** Reproducible, lab-independent computational synthesis, falsification audits, and prioritization tooling for *Felis catus* pharmacology, chronic kidney disease (CKD) pharmacokinetics, hypertrophic cardiomyopathy (HCM) target/CYP2C genomics, and defensive veterinary vaccine immunoinformatics.

> **Epistemic boundary:** Compute here generates, audits, and prioritizes hypotheses; it does **not** prove clinical efficacy or safety. Every claim below is paired with its exact source dataset, reproduction command, negative/falsifying checks, and the wet-lab experiment required to confirm or refute it.

---

## Why this project exists

Domestic cats are physiological and genomic outliers where human, mouse, and canine models routinely mislead—from feline glucuronidation loss (*UGT1A6* / *UGT2B* pseudogenization) and renal transporter inversions to divergent feline MHC (*FLA*) peptide-binding grooves. At the same time, feline medicine is severely under-resourced relative to human biotech.

This repository packages two reusable computational resources built exclusively from public multi-omics, RefSeq genomes, viral field isolates, and deposited crystal structures—plus an honest record of **pre-registered hypotheses that failed** so future researchers and AI agents do not repeat dead ends.

- **For AI agents / automated pipelines:** start at [`llms.txt`](llms.txt) and [`data/feline-conjectures-catalog.json`](data/feline-conjectures-catalog.json).
- **For veterinary & immunology researchers:** start at [`docs/feline-conjectures-catalog.md`](docs/feline-conjectures-catalog.md), [`docs/project1-v2-omics-and-adme-genomics.md`](docs/project1-v2-omics-and-adme-genomics.md), and [`docs/project2-v2-fcov23-and-fla-population.md`](docs/project2-v2-fcov23-and-fla-population.md).

---

## Headline Conjectures & Falsifications

Full structured catalog in [`docs/feline-conjectures-catalog.md`](docs/feline-conjectures-catalog.md) and [`data/feline-conjectures-catalog.json`](data/feline-conjectures-catalog.json).

### Project 1 — Feline Pharmacology, Spontaneous CKD Multi-Omics & ADME Genomics
1. **Single-point renal organic-anion bottleneck (`OAT3` silence) & inverted cation extrusion (`MATE2 >> MATE1`):** In spontaneous feline CKD multi-omics (`GSE303653` / Summers et al. Dec 2025), renal `SLC22A8` (`OAT3`) is functionally silent (median `19.0` cortex raw counts vs. `27,040.5` for `SLC22A6`/`OAT1`; ratio `0.000703`), and `SLC47A1` (`MATE1`, median `4.0`) is replaced by `LOC101084495` (`SLC47A2`/`MATE2`, `16,845.0` counts; `542.81` CPM)—inverting rodent renal cation models.
2. **Charge-selective CKD transporter divergence (`OCT2` up `1.48x` vs. `OAT1` down):** Cortical `SLC22A2` (`OCT2`) protein increases to `1.476x` ($p = 0.0317$) in IRIS Stage 3/4 CKD while `OAT1` mRNA falls to `0.282x` (`0.0256x` in early Stage 1/2 outer medulla). Charge-selective PBPK predicts substantially lower Stage 3 unbound AUC inflation for `OCT2`/`MATE2` cations (famotidine `1.594x` vs. `2.778x` under uniform anion scaling), while intrarenal `SULT1A1` (`LOC101088902`) surges `2.53x` mRNA / `1.63x` protein alongside `ABCC2` loss (`0.357x`).
3. **Quantified `SGLT2` therapeutic window & `2PY` nicotinamide hazard in late CKD:** Multiplying `GFR_ratio × SGLT2_protein_ratio` lowers filtered-glucose SGLT2 capacity from `1.000` (healthy) to `0.375` (Stage 1/2) and `0.142` (Stage 3/4). Meanwhile, serum `N1-methyl-2-pyridone-5-carboxamide (2PY)` rises `6.943x` ($q = 0.0026$) and `4-ureidobutyrate` rises `6.683x` alongside `80.2%` cortical `UPB1` mRNA loss.
4. **Resolution of the feline glycine-conjugation paradox (`ACSM1/2A/2B` absent upstream of intact `GLYAT`) & `UGT2B31` fibrate trap:** Across 13 ADME families in *Felis catus* (`Fca126`), `GLYAT` is intact (`78.72%` identity to human, `720.86` CPM + renal protein), whereas upstream xenobiotic CoA ligases `ACSM1`, `ACSM2A`, and `ACSM2B` are absent. Together with complete `UGT2B` loss, this flags quaternary gem-dimethyl fibrates (`fenofibric acid`, `gemfibrozil`) and exogenous `alpha-lipoic acid` despite intact endogenous mitochondrial lipoylation (`DLD`/`LIAS`/`LIPT1`/`LIPT2`).
5. **Falsification of *DPYD* coding loss in feline 5-fluorouracil neurotoxicity:** Feline `DPYD` (`93.17%` identity to human, `9/9` catalytic/deficiency sites conserved, `89.67` CPM + `1.01x` CKD protein), `DPYS` (`94.80%`), and `UPB1` (`90.62%`) are intact—ruling out human-like parent-5-FU coding deficiency and pointing instead to intact catabolism generating neurotoxic `FBAL`/fluoroacetate/fluorocitrate.
6. **Evolutionary `AOX` inversion (`AOX2` retained; hepatic `AOX1P/3P/4P` pseudogenized):** Explains poor feline hepatic bioactivation of `famciclovir -> penciclovir`.
13. **Primary feline liver & 7-organ Cat vs. Dog ADME audit (`FC-13`, [`docs/project1-v3-feline-liver-adme.md`](docs/project1-v3-feline-liver-adme.md)):** Across two independent primary feline liver/kidney cohorts (`GSE162142` matched 3-cat vs. 3-dog atlas + `GSE43013` 3-cat replication), feline liver expresses `GLYAT` at `1.16x` canine liver (`49.52` vs `42.57`, closing `FC-04`'s liver caveat), silences `AOX2` (`0.05`, closing `FC-06`), combines **`22.8x` higher `CYP2E1`** (`2,354` vs `103` — a two-hit `NAPQI`+`UGT1A6` acetaminophen trap) with **`9.0x` lower `CYP2C21`** (`21.4` vs `191.7`), and proves renal `OAT3` silence is uniquely feline (`628x` lower `OAT3/OAT1` ratio than dog) while `MATE2 >> MATE1` is carnivore-shared.

### Project 1b — Feline Hypertrophic Cardiomyopathy (HCM) & Cardiorenal Comorbidity (`v1`, [`docs/project1b-feline-hcm-cardiorenal.md`](docs/project1b-feline-hcm-cardiorenal.md))
11. **Feline HCM PD-vs.-PK asymmetry & `Fca126` `CYP2C` contraction (`FC-11`):** Across 10 core HCM/cardiorenal drug targets (`MYH7` `98.09%`, `FKBP1A` `99.07%`, `MTOR` FRB `100%`, `P2RY12` `94.44%`, `F10` S1/S4 `8/8` despite `72.54%` full-length identity, `ADRB1`, `PDE3A`, `NR3C2`, `SLC12A1`), `67/67` (`100%`) verified binding-pocket residues are conserved in cats. Conversely, *Felis catus* (`Fca126`, Chr D2) lacks `CYP2C19` and `CYP2C9` entirely (retaining only `420`-aa `CYP2C41` with a 70-aa N-terminal ER-anchor gap and `CYP2C21` carrying SRS-6 `F476V`, expressed `9.0x` lower than dog in liver), flagging `CYP2C19`-cleared **mavacamten** (`74%` in humans) and `CYP2C9`-cleared **torsemide** as feline accumulation hazards vs. multi-CYP **aficamten** (`CID 139331495`, `C18H19N5O2`).
12. **Hidden Phase I phenolic pro-metabolite `UGT1A6` trap (`FC-12`):** Parent **pimobendan** (`0` phenolic OH) scores clean in parent-only screeners, while its active *O*-demethylated metabolite **`O-desmethylpimobendan (UD-CG 212)`** immediately triggers `UGT1A6_planar_or_polyphenol`—matching its ~3–4× prolonged feline half-life vs. dogs.
14. **Clinical 4-cohort feline HCM myocardial RNA-seq (`FC-14`, `GSE275971` + `GSE296746`):** Across male/female LV and LA cohorts (`729` concordant LV & `1,925` LA DEGs at `FDR < 0.05`), **`IL11`** surges in all 4/4 HCM cohorts (`3.55x–13.14x`) AND `6.16x` in feline CKD kidneys alongside `CDKN1A` senescence (`8.97x`/`10.70x` LV) and concordant **`PPARA` collapse** (`0.48x`/`0.35x` LV vs `0.38x` CKD). Simultaneously, **`PDE3A`**, **`CACNA1C`**, and **`NR3C2`** drop `52%–87%` across all 4/4 HCM cohorts (`FDR < 0.05`) while **`MTOR`** (`Felycin-CA1` target: `0.88x–1.26x`) and LV **`ADRB1`** remain preserved.

### Project 2 — Feline Immunoinformatics & Defensive Vaccine Design
7. **Pre-registered pan-HLA Transfer Gate FAIL on both feline MHC Class I and Class II:** Using `NetMHCpan`-style contact pseudosequences, feline `FLA` lies far outside the HLA interpolation manifold: Class I `median(D_FLA) = 0.6618 < P10(D_HLA) = 0.9706` (`0/108` unique grooves pass); Class II `FLA-DRB` `median = 0.6000 < P10(HLA-DRB) = 0.9524` despite `18/18` Stern-groove conservation in `FLA-DRA`.
8. **Quantitative failure audit of ungated 2023–2026 feline *in silico* vaccine papers:** Auditing three recent studies shows `0/11` `FLAI-E*01801` P9 basic anchor match in Chawla et al. 2023 (`DLA-88` surrogate), a hallucinated `>80% Pro@P2` motif on `FLA-K` in Buonocore et al. 2024 (directly contradicted by Qiao et al. 2025 `7XQS`/`7XQT` elution), and `2/50` (`4%`) FIV Gag field conservation in Michalka et al. Mar 2026.
9. **`FCoV-23` Cyprus outbreak S1 wipeout vs. three-way S2 fusion-peptide switch (`RSAVEDLLF` / `GSAIEDLLF` / `RSAIEDLLF`):** Across 20 clinical `FCoV-23` genomes (`PQ133176`–`PQ133195`), `0/59` S1/Domain-0 candidates survive unchanged, whereas S2/N cores (`YVALQTDVL`, `QVDRLITGR`, `LVANGNAAK`) survive `20/20`, and `FCoV-23`'s `V964I` S2 fusion-peptide switch (`RSAIEDLLF`, `20/20`) preserves both crystallographic `FLAI-K*00701` (`7XQT`) primary anchors (`Ser@P2`, `Phe@P9`). Expanded across `367` viral field sequences (`FCoV`, `FeLV`, `FIV`, `FCV`).
10. **Diploid polygenic `FLA` carrier coverage (`58.3% -> 91.7%` with 3 structures):** Integrating Holmes 2013 (`n = 12` cats, 8-organ RT-PCR) and Okano 2020 (`n = 25` cats NGS cDNA) lifts empirical crystal-motif coverage from `5.85%` unweighted alleles to `58.3%` (`7/12`) diploid cats (`78.3x` classical vs. non-classical expression), with a parenchymal silence warning on `FLAI-K*00401`. Solving just **`FLAI-K*00302`**, **`FLAI-K*00501`**, and **`FLAI-H*00601`** raises diploid coverage to `91.7%` (`11/12`).

### Archived / Parked Thread — Feline AIM (`CD5L`)–IgM Sequestration
- Disproved the widely cited ~1,000x feline-vs.-mouse IgM affinity gap and domestic-cat-unique `SRCR3` cluster ([`Context.md`](Context.md)); identified the `C191` antioxidative collision (Kudo 2026); and recorded a pre-registered **GATE FAIL** on the 5-system `6×150 ns` glycan-wedge MD campaign ([`docs/md-glycan-wedge-plan.md`](docs/md-glycan-wedge-plan.md)). Parked pending wet-lab SPR/serum ELISA experiments ([`docs/experiments.md`](docs/experiments.md)).

---

## Quickstart & Offline Verification

All core pipelines ship with deterministic `--selftest` verification suites (Python 3.10+, `numpy`, `scipy`, `scikit-learn`; no external API keys or GPUs required for selftests):

```bash
# Project 1: Feline metabolic classifier, CKD PBPK, unified CLI, multi-omics & ADME genomics
python scripts/feline_metabolic_classifier.py --selftest
python scripts/feline_pbpk_scaffold.py --selftest
python scripts/feline_ckd_pbpk.py --selftest
python scripts/feline_pharmacology_cli.py --selftest
python scripts/feline_ckd_omics_integration.py --selftest
python scripts/feline_adme_genomic_scan.py --selftest
python scripts/feline_liver_adme_audit.py --selftest
python scripts/feline_hcm_cardiorenal_triage.py --selftest

# Project 2: FLA Class I/II transfer gates, 4-pathogen atlas, FCoV-23, diploid FLA & unified audit CLI
python scripts/fla_transfer_gate.py --selftest
python scripts/fla_groove_and_fcov_map.py --selftest
python scripts/fla_class2_pseudoseq_and_gate.py --selftest
python scripts/feline_multipathogen_epitope_atlas.py --selftest
python scripts/feline_v2_fcov23_and_fla_pop.py --selftest
python scripts/feline_vaccine_cli.py --selftest
```

Example single-compound pharmacology triage (`v2`, including charge-selective CKD PBPK & `Fca126` alerts):

```bash
python scripts/feline_pharmacology_cli.py \
  --smiles "CC(C)(Oc1ccc(C(=O)c2ccc(Cl)cc2)cc1)C(=O)O" \
  --name "Fenofibric acid" \
  --dose-mg-kg 2.0 \
  --ckd-stage iris_stage3_ckd
```

Example Project 2 vaccine-cassette & ungated-surrogate audit:

```bash
python scripts/feline_vaccine_cli.py \
  --peptides RSAVEDLLF,RSAIEDLLF,YVALQTDVL,LVANGNAAK
```

---

## Repository Map

| Path | Role |
| --- | --- |
| `llms.txt` | Concise AI-agent orientation manifest, schemas, and guardrail rules |
| `data/feline-conjectures-catalog.json` | Machine-readable catalog of 10 falsifiable conjectures & negative results |
| `docs/feline-conjectures-catalog.md` | Human-readable conjectures table with evidence, caveats, and wet-lab tests |
| `docs/feline-compute-program-scope.md` | Master program scope and status ledger (`v0`–`v2`) |
| `docs/project1-v2-omics-and-adme-genomics.md` | Project 1 v2 technical report (CKD multi-omics + `Fca126` ADME scan) |
| `docs/project1-v3-feline-liver-adme.md` | Project 1 v3 technical report (Primary feline liver & 7-organ Cat vs. Dog ADME audit: `GSE162142` + `GSE43013`) |
| `docs/project1b-feline-hcm-cardiorenal.md` | Project 1b v1 technical report (Feline HCM target-pocket genomics, `CYP2C` audit, `GSE275971` clinical omics & 16-drug triage) |
| `docs/project2-v2-fcov23-and-fla-population.md` | Project 2 v2 technical report (`FCoV-23`, 367-seq atlas, literature audit, diploid `FLA`) |
| `docs/feline-next-target-scoping.md` | Scoping matrix for a potential 3rd synthesis track (HCM vs. FIC vs. OSCC) |
| `scripts/feline_pharmacology_cli.py` | Unified Project 1 v2 pharmacology triage & charge-selective CKD PBPK CLI (`13/13` selftest) |
| `scripts/feline_vaccine_cli.py` | Unified Project 2 v2 empirical `FLA` motif, `FCoV-23` & diploid-coverage audit CLI (`9/9` selftest) |
| `scripts/` | Self-contained, `--selftest`-verified Python analysis and modeling scripts |
| `data/` | Formula-verified compound panels, omics/genomic atlases, and epitope/FLA JSON artifacts |

---

## Known Limitations & Validation Boundaries

- **Validation boundaries:** Bulk tissue TMT proteomics reports relative abundance per $\mu\text{g}$ homogenate protein rather than plasma-membrane transport $V_{\max}$; intact RefSeq coding sequence does not exclude hepatic promoter silencing; and crystal-motif compatibility does not prove *in vivo* immunogenicity or rule out FIP antibody-dependent enhancement (ADE).
- **Small typed `FLA` cohorts:** Diploid carrier estimates (`7/12 = 58.3%`, Wilson 95% CI `32.0%–80.7%`) reflect the largest published multi-locus sequence-typed cat cohorts (`n = 12–25`) and need larger random-bred typing cohorts (`n >= 100`).

---

## Author, Branding & Collaboration

**Feline Conjectures** is a creation of the **NioLiv** project (*nio liv* — Swedish for *"nine lives"*), maintained by **Jonathan Balsvik** (Portland, OR). Feedback, critiques, falsifications, and wet-lab collaborations from veterinary pharmacology, nephrology, cardiology, and feline immunology groups are warmly welcome via GitHub Issues or email (`jonathan.balsvik@gmail.com`). Code is licensed under **MIT**; datasets and documentation under **CC BY 4.0** (see [`LICENSE`](LICENSE) and [`CITATION.cff`](CITATION.cff)).
