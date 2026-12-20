# Project 2 v3b — Pocket Physicochemistry & Pre-Registered Wet-Lab Anchor-Scan Kit for Top-3 Unsolved `FLA` Alleles

**Date:** 2026-12-19  
**Project:** Feline Conjectures (a creation of the NioLiv project)  
**Reproducible Script:** [`scripts/fla_top3_pocket_panel.py`](../scripts/fla_top3_pocket_panel.py) (`--selftest` `7/7` passing)  
**Machine-Readable Output:** [`data/fla-top3-wetlab-scan-kit.json`](../data/fla-top3-wetlab-scan-kit.json)

> **Strict Transfer-Gate Guardrail:** Both pre-registered feline MHC transfer gates (`FLA` Class I & Class II) **FAILED** (nearest HLA identity for these three alleles is only `16–18 / 34` contact residues, `47%–53%`). Accordingly, this report makes **zero** `NetMHCpan`, `DLA-88`, or `HLA-DRB1` proteome-wide binding predictions. Instead, it delivers a minimal, pre-registered **16-peptide synthetic thermal-shift (DSF/nanoDSF) & MHC-I refolding anchor-scan kit per allele (`48` peptides total)** so a structural/immunology lab can empirically solve the top 3 feline alleles.

---

## 1. Population Coverage Leverage: `58.3%` -> `91.7%` Diploid Cat Coverage

Solving just these three frequent, expressed feline MHC-I alleles (`FLAI-K*00302`, `FLAI-K*00501`, and `FLAI-H*00601`):
- Lifts **Holmes et al. (2013) diploid carrier coverage** from **`7/12` (`58.33%`)** to **`11/12` (`91.67%`)** cats (leaving only 1 cat uncovered).
- Doubles empirical B+F pocket reach across the 410-allele `FLA` catalog (`+25` exact B+F pocket-matched catalog alleles: `10` for `K*00302`, `5` for `K*00501`, `10` for `H*00601`).
- Breaks open the **completely unsolved `FLAI-H` locus** (`0` crystal structures currently exist across all `FLAI-H` alleles).

---

## 2. Structural Discovery: A Natural 3-Allele Factorial Groove Experiment

Exact programmatic mapping of all 34 NetMHCpan mature-chain peptide-contact positions reveals that `FLAI-K*00302`, `FLAI-K*00501`, and `FLAI-H*00601` form an extraordinary **natural 3-allele factorial design** isolating A/B-pocket and F-pocket electrostatics cleanly:

| Allele | 34-Pos Pseudosequence | B-Pocket (`9` pos, `q`) | F-Pocket (`11` pos, `q`) | Pos `62` / `167` (A-wall) | Catalog B+F Reach | Nearest HLA (Info Only) |
| :--- | :--- | :--- | :--- | :---: | ---: | :--- |
| **`FLAI-K*00302`** | `YYAMYEQNENNIFVDTMYITYSDYTWAVENYTWY` | `YYAMQNENY` (`-1.0`) | `DTMYITSDYTW` (`-2.0`) | **`E62`** / `W167` | **10** | `HLA-A*02:01` (`18/34`) |
| **`FLAI-K*00501`** | `YYAMYRNNENNIFVDTMYITYSDYTWAVENYTWY` | `YYAMNNENY` (`-1.0`) | `DTMYITSDYTW` (`-2.0`) | **`R62`** / `W167` | **5** | `HLA-A*02:01` (`18/34`) |
| **`FLAI-H*00601`** | `YYAMYRNNENNIFLNTAYIRYSDYTWAVINYTSY` | `YYAMNNENY` (`-1.0`) | `NTAYIRSDYTW` (`0.0`) | **`R62`** / **`S167`** | **10** | `HLA-A*02:01` (`16/34`) |

### Two Pre-Registered Wet-Lab Falsification Hypotheses
1. **`K*00302` vs. `K*00501` Twin-Groove Switch (`32/34` identical; diffs: `E62R`, `Q63N`):**
   - Both alleles share **`100%` identical C, D, E, and F pockets** (`DTMYITSDYTW`, acidic `D77`/`D116`, net charge `-2.0`), differing **solely** at the A/B-pocket rim (`E62R` charge reversal `-1 -> +1`) and B-pocket `Q63N`.
   - **Pre-registered test:** Both alleles should exhibit an **identical `P9` anchor preference** across Slots 7–12 (with strong basic `P9=K/R` or aromatic `F/Y` stabilization at acidic `D77/D116`), while diverging selectively in `P1`/`P2` electrostatic tolerance (Slots 4, 5, 13).
2. **`K*00501` vs. `H*00601` F-Pocket Charge Flip + `W167S` A-Wall Opening (`28/34` identical; diffs: `V76L`, `D77N`, `M81A`, `T97R`, `E156I`, `W167S`):**
   - `FLAI-H*00601` keeps an **exact `9/9` identical B-pocket** (`YYAMNNENY`) to `K*00501`, while shifting F-pocket net charge by **`+2.0` (`-2.0 -> 0.0` via `D77N + T97R` + steric opening `M81A`)** and removing the bulky `Trp167` A-pocket steric wall (`W167S`).
   - **Pre-registered test:** `H*00601` should share `K*00501`'s `P2` preference (Slots 1–6) while **diverging sharply in `P9` specificity** (Slots 7–12) and tolerating bulkier/charged `P1` residues (Slot 13).

---

## 3. Pre-Registered 16-Peptide Synthetic Thermal-Shift / Refolding Scan Kit (Per Allele)

Each allele receives an exact 16-peptide 9-mer panel built on a neutral, aggregation-resistant `A-[P2]-AAAIA-[P9]` scaffold (full per-allele sequences in [`data/fla-top3-wetlab-scan-kit.json`](../data/fla-top3-wetlab-scan-kit.json)):
- **Slots 1–6 (`P2` B-pocket scan):** `L` (aliphatic), `Y` (aromatic/polar), `S` (small polar, `7XQT`-like), `R` (cationic), `E` (anionic), `P` (rigid imino kink).
- **Slots 7–12 (`P9` F-pocket scan):** `F` (bulky aromatic), `L` (aliphatic), `Y` (polar aromatic), `K` (cationic, acidic `D77/D116` probe), `R` (guanidinium), `V` (compact beta-branched).
- **Slot 13 (`P1` A-pocket wall probe):** `D` or `K` charge-complement probe matched to `pos62` (`E62` vs. `R62`) and `pos167` (`W167` vs. `S167`).
- **Slots 14–15 (Empirical feline crystal cross-controls):** `RSAIEDLLF` (`FCoV-23` S2 fusion peptide, solved `7XQT` `FLAI-K*00701`) and `RLQSLQTYV` (solved `7XQU` `FLAI-E*00301`).
- **Slot 16 (Disrupted-anchor negative control):** `ADGGGGGGD` (expected $\Delta T_m \approx 0\,^\circ\text{C}$).
