# Project 2 v3b — Unified Pocket Physicochemistry & Pre-Registered 16-Unique-Peptide Factorial Wet-Lab Scan Kit for Top-3 Unsolved `FLA` Alleles

**Date:** 2026-12-19 (`v1.2.1` unified canonical pocket & RCSB crystal-peptide edition)  
**Project:** Feline Conjectures (a creation of the NioLiv project)  
**Reproducible Script:** [`scripts/fla_top3_pocket_panel.py`](../scripts/fla_top3_pocket_panel.py) (`--selftest` `7/7` passing, live builder & 10,481-allele HLA verification)  
**Machine-Readable Output:** [`data/fla-top3-wetlab-scan-kit.json`](../data/fla-top3-wetlab-scan-kit.json)

> **Strict Transfer-Gate Guardrail:** Both pre-registered feline MHC transfer gates (`FLA` Class I & Class II) **FAILED**. Across all **`10,481` IMGT/HLA** 34-mer pseudosequences in [`data/hla-pseudosequence-reference.json`](../data/hla-pseudosequence-reference.json), the nearest human alleles reach only **`23–25 / 34` (`67.65%–73.53%`)** peptide-contact identity (`16–18 / 34` or `47.1%–52.9%` against `HLA-A*02:01`) — far below the pre-registered **`HLA P10 = 97.06%`** interpolation threshold ([`docs/fla-transfer-gate.md`](fla-transfer-gate.md)). Accordingly, this report makes **zero** `NetMHCpan`, `DLA-88`, or `HLA-DRB1` proteome-wide binding predictions. Instead, it delivers a single unconfounded, aqueous-soluble **16-unique-peptide factorial synthetic thermal-shift (DSF/nanoDSF) & MHC-I refolding master kit** (`16` synthesis tubes -> `48` allele × peptide $\Delta T_m$ measurements across the 3 alleles, `0` duplicate sequences) so a structural immunology lab can empirically solve the top 3 feline alleles.

---

## 1. Population Coverage Leverage: `58.3%` -> `91.7%` Diploid Cat Coverage

Solving just these three frequent, expressed feline MHC-I alleles (`FLAI-K*00302`, `FLAI-K*00501`, and `FLAI-H*00601`):
- Lifts **Holmes et al. (2013) diploid carrier coverage** from **`7/12` (`58.33%`)** to **`11/12` (`91.67%`)** cats (leaving only 1 cat uncovered).
- Expands empirical canonical 9-position B+F pocket reach across the 432-allele `FLA` 34-mer catalog by **`+31` net new exact B+F pocket-matched alleles** (`15` for `K*00302`, `6` for `K*00501`, `10` for `H*00601`, on top of `24` already covered by the 3 crystal-solved alleles).
- Breaks open the **completely unsolved `FLAI-H` locus** (`0` crystal structures currently exist across all `FLAI-H` alleles).

---

## 2. Structural Discovery: A Natural 3-Allele Factorial Groove Experiment

Exact programmatic mapping using canonical Saper/Chelvanayagam/Sidney pocket definitions unified with [`scripts/fla_groove_and_fcov_map.py`](../scripts/fla_groove_and_fcov_map.py) (`B`: 9 pos `[7,9,24,45,63,66,67,70,99]`; `F`: 9 pos `[77,80,81,84,95,116,118,143,147]`; `A`: 9 pos `[7,59,62,63,66,159,163,167,171]`) reveals that `FLAI-K*00302`, `FLAI-K*00501`, and `FLAI-H*00601` form an unconfounded **natural 3-allele factorial design**:

| Allele | 34-Pos Pseudosequence | B-Pocket (`9` pos, `q`) | Canonical F-Pocket (`9` pos, `q`) | Pos `97` (`C/E` floor) | Pos `62` / `167` (`A`-wall) | Catalog B+F Reach | Nearest of `10,481` HLA (`A*02:01`) |
| :--- | :--- | :--- | :--- | :---: | :---: | ---: | :--- |
| **`FLAI-K*00302`** | `YYAMYEQNENNIFVDTMYITYSDYTWAVENYTWY` | `YYAMQNENY` (`-1.0`) | `DTMYIDYTW` (`-2.0`) | `T97` (`0.0`) | **`E62`** / `W167` | **15** | `HLA-A*68:10` **`23/34` (`67.65%`)** (`18/34`) |
| **`FLAI-K*00501`** | `YYAMYRNNENNIFVDTMYITYSDYTWAVENYTWY` | `YYAMNNENY` (`-1.0`) | `DTMYIDYTW` (`-2.0`) | `T97` (`0.0`) | **`R62`** / `W167` | **6** | `HLA-A*68:04` **`25/34` (`73.53%`)** (`18/34`) |
| **`FLAI-H*00601`** | `YYAMYRNNENNIFLNTAYIRYSDYTWAVINYTSY` | `YYAMNNENY` (`-1.0`) | `NTAYIDYTW` (`-1.0`) | **`R97`** (`+1.0`) | **`R62`** / **`S167`** | **10** | `HLA-A*26:91` **`23/34` (`67.65%`)** (`16/34`) |

*(Note: Multiple IMGT/HLA alleles tie at the maximum identity — `8` alleles tie at `23/34` including `HLA-A*29:39` & `HLA-A*68:10` for `FLAI-K*00302`, `3` tie at `25/34` including `HLA-A*33:51` & `HLA-A*68:04` for `FLAI-K*00501`, and `11` tie at `23/34` including `HLA-A*26:91` for `FLAI-H*00601`; all tied sample alleles are recorded in [`data/fla-top3-wetlab-scan-kit.json`](../data/fla-top3-wetlab-scan-kit.json).)*

### Reference Comparison Against All 3 RCSB-Verified Feline Crystal Structures
- **`FLAI-E*01801` (`PDB 5XMF`/`5XMM`, Liang et al. 2018 `PMID:29263258`):** Crystallized with FIV Gag 40–48 **`RMANVSTGR`** (`P1!=D`; `P2 in {M,T,A,V,I,L,S}`; basic **`P9 in {R,K}`** anchored in acidic `D77/D116` F-pocket `DTLYIDYTW`).
- **`FLAI-E*00301` (`PDB 7XQU`, Qiao et al. 2025 `PMID:40073263`):** Crystallized with FCoV Nucleocapsid **`FLEQIDAYK`** (`P2 in {P,L,V,I,A}`; `P9 in {K,R,H,I,F,L}`). Notably shares an **exact `9/9` identical canonical F-pocket (`DTMYIDYTW`)** with `FLAI-K*00302` and `FLAI-K*00501` while carrying `R97` at the adjacent C/E-pocket floor.
- **`FLAI-K*00701` (`PDB 7XQT`/`7XQS`, Qiao et al. 2025 `PMID:40073263`):** Crystallized with Type I FCoV S2 fusion peptide **`RSAVEDLLF`** in `7XQT` (and `RSFIEDLLF` in `7XQS`; `FCoV-23` outbreak carries P4 variant `RSAIEDLLF`; `P2 in {S,N,E,T,Q}`, hydrophobic/aromatic `P9 in {L,I,V,F,W}` in neutral `N77/V116` F-pocket `NTVYIVYTW`).

### Two Pre-Registered Wet-Lab Falsification Hypotheses
1. **`K*00302` vs. `K*00501` Twin-Groove Switch (`32/34` identical; diffs: `E62R`, `Q63N`):**
   - Both alleles share **`100%` identical C, D, E, and F pockets** (`DTMYIDYTW`, matching solved `7XQU` `FLAI-E*00301` `9/9` across canonical F-pocket residues `D77`/`D116`), differing **solely** at the A/B-pocket rim (`E62R` charge reversal `-1 -> +1`) and B-pocket `Q63N`.
   - **Pre-registered test:** Assayed on the identical 16-peptide master kit, both alleles should exhibit an **identical `P9` $\Delta T_m$ rank order** across Slots 1 & 7–10, while diverging selectively in `P1`/`P2` electrostatic tolerance (Slots 5, 6, and 11).
2. **`K*00501` vs. `H*00601` F/C-Pocket Charge Shift + `W167S` A-Wall Opening (`28/34` identical; diffs: `V76L`, `D77N`, `M81A`, `T97R`, `E156I`, `W167S`):**
   - `FLAI-H*00601` keeps an **exact `9/9` identical B-pocket** (`YYAMNNENY`) to `K*00501`, while neutralizing the C-terminal groove (`D77N` shifting canonical F-pocket charge `-2.0 -> -1.0`, `M81A` opening F-pocket volume, and `T97R` adding `+1.0` at the adjacent C/E-floor for combined net charge `0.0`) and removing the bulky `Trp167` A-pocket steric wall (`W167S`, `227.8 -> 89.0` $\text{\AA}^3$).
   - **Pre-registered test:** `H*00601` should match `K*00501`'s `P2` profile (Slots 1–6) while diverging sharply in basic `P9=K/R` vs. aromatic/aliphatic `P9=F/L` preference (Slots 1 & 7–10) and selectively stabilizing bulky **`P1=Trp` (Slot 12: `WLAAKIAAF` vs. Slot 1: `ALAAKIAAF`)** via `W167S` steric opening.

---

## 3. Unified 16-Unique-Peptide Factorial Master Scan Kit (`A-[P2]-AAKIA-[P9]`)

To eliminate cross-allele reference confounding, duplicate synthesis slots, and hydrophobic poly-alanine precipitation in aqueous refolding buffer (`100 mM Tris-HCl, 400 mM L-Arg, pH 8.0`), all three alleles are assayed against the **same 16 strictly unique 9-mer peptides** carrying a solvent-exposed, TCR-facing `P5=Lys` solubility tag (`>= 1` ionized side chain on `16/16` peptides):

| Slot | Experimental Block | Peptide (`9`-mer) | `P1` / `P2` / `P9` | Mechanistic Axis Tested |
| ---: | :--- | :--- | :---: | :--- |
| **1** | Master reference & `P2` scan | `ALAAKIAAF` | `A` / **`L`** / `F` | Common neutral reference cell (`P2=Leu`, `P5=Lys` solvent tag, `P9=Phe`) |
| **2** | `P2` (`B`-pocket) scan | `ASAAKIAAF` | `A` / **`S`** / `F` | Small polar `P2=Ser` (`7XQT`-like; vs. Slot 1) |
| **3** | `P2` (`B`-pocket) scan | `APAAKIAAF` | `A` / **`P`** / `F` | Rigid imino kink `P2=Pro` (`7XQU`-like; vs. Slot 1) |
| **4** | `P2` (`B`-pocket) scan | `AYAAKIAAF` | `A` / **`Y`** / `F` | Bulky aromatic/polar `P2=Tyr` steric depth test (vs. Slot 1) |
| **5** | `P2` (`B`-pocket) scan | `ARAAKIAAF` | `A` / **`R`** / `F` | Cationic `P2=Arg` (`E67` floor attraction vs. `E62R` rim clash; vs. Slot 1) |
| **6** | `P2` (`B`-pocket) scan | `AEAAKIAAF` | `A` / **`E`** / `F` | Anionic `P2=Glu` (`R62` rim rescue vs. `E62`/`E67` repulsion; vs. Slot 1) |
| **7** | `P9` (`F`-pocket) scan | `ALAAKIAAL` | `A` / `L` / **`L`** | Aliphatic `P9=Leu` (vs. Slot 1 `P9=Phe`) |
| **8** | `P9` (`F`-pocket) scan | `ALAAKIAAY` | `A` / `L` / **`Y`** | Polar aromatic `P9=Tyr` (vs. Slot 1 `P9=Phe`) |
| **9** | `P9` (`F`-pocket) scan | `ALAAKIAAK` | `A` / `L` / **`K`** | Cationic `P9=Lys` (`D77/D116` acidic floor vs. `D77N`/`T97R` flip; vs. Slot 1) |
| **10** | `P9` (`F`-pocket) scan | `ALAAKIAAR` | `A` / `L` / **`R`** | Guanidinium `P9=Arg` (`5XMF`-like basic `P9`; vs. Slot 1) |
| **11** | `P1` (`A`-pocket) electrostatic | `DLAAKIAAF` | **`D`** / `L` / `F` | Anionic `P1=Asp` (`5XMF` exclusion; `E62` clash in `K*00302` vs. `R62` rescue in `K*00501`/`H*00601`) |
| **12** | `P1` (`A`-pocket) steric wall | `WLAAKIAAF` | **`W`** / `L` / `F` | Bulky `P1=Trp` (`227.8` $\text{\AA}^3$ indole testing `W167S` steric opening in `H*00601`; vs. Slot 1) |
| **13** | Empirical feline crystal control | `RMANVSTGR` | `R` / `M` / `R` | Solved **PDB `5XMF`** (`FLAI-E*01801`) FIV Gag 40–48 crystal peptide |
| **14** | Empirical feline crystal control | `FLEQIDAYK` | `F` / `L` / `K` | Solved **PDB `7XQU`** (`FLAI-E*00301`) FCoV Nucleocapsid crystal peptide |
| **15** | Empirical feline crystal control | `RSAVEDLLF` | `R` / `S` / `F` | Solved **PDB `7XQT`** (`FLAI-K*00701`) Type I FCoV S2 fusion crystal peptide |
| **16** | Disrupted-anchor negative control | `ADGGKGGGD` | `A` / `D` / `D` | Anionic `P2=D` + anionic `P9=D` + flexible Gly core + `P5=K` (expected $\Delta T_m \approx 0\,^\circ\text{C}$) |
