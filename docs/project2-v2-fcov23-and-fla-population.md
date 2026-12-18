# Project 2 — Feline Immunoinformatics for Vaccines: v2 `FCoV-23` Outbreak, 367-Sequence Field Atlas, Literature Audit, & Diploid FLA Coverage Summary (2026-11-27)

**Status: v2 COMPLETE (`v2-2` `FCoV-23` Cyprus Hypervirulent Outbreak Escape Audit, 367-Sequence 4-Pathogen Field Atlas, & Quantitative Audit of 2023–2026 Ungated Feline Immunoinformatics Literature + `v2-4` Population-Frequency, Diploid Polygenic Carrier, & Expression-Weighted FLA Coverage).** Extends Project 2 (`docs/project2-immunoinformatics-v0.md`, `docs/project2-multipathogen-atlas-v1.md`) while remaining **100% compliant** with both pre-registered Transfer Gate **FAIL** verdicts (`docs/fla-transfer-gate.md`, `docs/fla-class2-transfer-gate.md`: zero pan-HLA `NetMHCpan`, `DLA-88`, or `HLA-DRB1` binding extrapolation used anywhere in candidate generation).

> **Scope & validation caveat:** This defensive veterinary vaccine bioinformatics resource prioritizes sequence-conserved, crystal-motif-compatible *Felis catus* MHC (`FLA`) T-cell candidates for wet-lab `FLA` refolding, peptide elution, and feline PBMC ELISPOT testing. Sequence conservation and crystal anchor compatibility do **not** prove *in vivo* protective immunity or exclude antibody-dependent enhancement (ADE) of feline infectious peritonitis (FIP). Multi-locus sequence-typed feline `FLA` cohorts remain small globally (`n = 12–25` cats per study); exact Wilson 95% confidence intervals are reported throughout.

---

## 1. Track v2-2 — `FCoV-23` Cyprus Outbreak Survival, 367-Sequence Field Atlas, & Literature Benchmark Audit (`scripts/feline_v2_fcov23_and_fla_pop.py`)

`scripts/feline_v2_fcov23_and_fla_pop.py` (`--selftest` 12/12; `data/fcov23-and-field-epitope-survival.json`) evaluates our v1 FCoV epitope candidates against **20 complete clinical `FCoV-23` genomes** from the hypervirulent Cyprus FIP outbreak (`PQ133176.1`–`PQ133195.1`; Attipa et al. 2023 / Terret et al. 2024), expands all **7** target proteomes across **4** feline viruses from `27` RefSeq/UniProt entries (`21` full-length) to **`367` unique viral protein sequences (`361` full-length $\ge 80\%$)**, and quantitatively audits three published 2023–2026 feline *in silico* vaccine papers.

### A. `FCoV-23` Cyprus pantropic-CCoV recombination & clinical Domain-0 deletion audit (`n = 20` genomes)

1. **Complete S1 & Domain-0 candidate wipeout (`0%` survival across clinical S-short isolates):**
   - `FCoV-23` replaced its Spike ectodomain via homologous recombination with hypervirulent pantropic canine coronavirus (`CCoV`), and **19 of the 20** clinical Cyprus genomes carry massive *in vivo* N-terminal **Domain-0 mucin-binding deletions** (`202` to `247` aa deleted relative to `1,454`-aa S-long reference `PQ133182.1`; S-short lengths `1,209`–`1,252` aa).
   - **Domain-stratified survival of our `135` v1 `FCoV_spike` candidates:**
     - `S1_Domain0` (`1` candidate), `S1_NTD_CTD` (`46` candidates), and `S2_protease_cleavage_and_fusion_peptide` (`12` exact-string Type I candidates): **`0 / 59` (`0.0%`)** survive identically across `FCoV-23`!
     - `S2_HR1_and_central_helix` (`28` candidates): **`3 / 28`** survive unchanged across **`20 / 20` (`100%`)** `FCoV-23` genomes (`QARLNYVAL` pos `1047`, **`YVALQTDVL`** pos `1052`, and dual-motif **`QVDRLITGR`** pos `1150`).
     - `S2_HR2_stem_and_transmembrane` (`48` candidates): **`4 / 48`** survive across **`20 / 20` (`100%`)** `FCoV-23` genomes (`GNGTHLFSL` pos `1202`, `IETYVKWPW` pos `1386`, `WPWYVWLLI` pos `1392`, `LSTGCCGCF` pos `1416`) — `7 / 135` (`5.2%`) total Spike candidates surviving `20/20` unchanged.
   - **Nucleocapsid (`N`) resilience:** Because `FCoV-23` retained an endemic FCoV backbone outside Spike, **`10 / 37` (`27.0%`)** v1 `FCoV_nucleocapsid` candidates survive unchanged in **`20 / 20` (`100%`)** `FCoV-23` genomes (`23 / 37 = 62.2%` in $\ge 18/20$), led by dual-motif **`LVANGNAAK`** (pos `260`, `20/20` `FCoV-23` and `50/50` global field N) and **`FVPKGIGNK`** (pos `55`, `20/20` `FCoV-23`).
2. **Discovery of a three-way S2 fusion-peptide switch (`RSAVEDLLF` / `GSAIEDLLF` / `RSAIEDLLF`) preserving `FLAI-K*00701` (`7XQT`) anchors:**
   - Exact-string matching alone appears to lose the crystallized `FLAI-K*00701` S2 fusion-peptide ligand `RSAVEDLLF` (`7XQT`, pos `961`; `31/50` global field Spike, `0/20` `FCoV-23`) and its classical Type II `79-1146` homolog `GSAIEDLLF` (`3/50` field Spike, `0/20` `FCoV-23`).
   - Inspection of the aligned `FCoV-23` fusion peptide reveals a **third variant, `RSAIEDLLF`** (`V964I` at P4 vs. Type I `RSAVEDLLF`), present in **`20 / 20` (`100%`)** `FCoV-23` Cyprus genomes and `12/50` global field Spikes — **preserving both crystallographic `FLAI-K*00701` primary anchors (`Ser@P2` and `Phe@P9`) across all three coronavirus lineages**! A trivalent or chimeric S2/N T-cell cassette (`RSAVEDLLF` + `RSAIEDLLF` + `GSAIEDLLF`, paired with `YVALQTDVL`, `QVDRLITGR`, `LVANGNAAK`, and `FLEQIDAYK`/`FLGQIDAYK`) spans endemic Type I, classical Type II, and `FCoV-23` simultaneously.

| Spotlight Epitope | Target (`Ref Pos`) | Solved `FLA` Motif(s) | `FCoV-23` Cyprus (`n = 20`) | Global Field (`n = 50`) | Evolutionary & Structural Role |
| --- | --- | --- | ---: | ---: | --- |
| `RSAVEDLLF` | `Spike` (`961`) | `FLAI-K*00701` (`7XQT`) | 0 / 20 (0%) | 31 / 50 (62%) | Endemic Type I S2 fusion peptide crystal ligand. |
| `GSAIEDLLF` | `Spike` (`961`) | `FLAI-K*00701` | 0 / 20 (0%) | 3 / 50 (6%) | Classical Type II (`79-1146`) S2 fusion peptide homolog. |
| **`RSAIEDLLF`** | `Spike` (`961`) | **`FLAI-K*00701`** | **20 / 20 (100%)** | 12 / 50 (24%) | **`FCoV-23` recombinant S2 fusion peptide (`V964I` preserves `S@P2` + `F@P9`!).** |
| **`YVALQTDVL`** | `Spike` (`1052`) | **`FLAI-E*00301`** | **20 / 20 (100%)** | **50 / 50 (100%)** | **Pan-coronavirus S2 HR1 core + Satoh 2011 feline Th1 20-mer.** |
| `FLEQIDAYK` | `Nucleocapsid` (`318`) | `FLAI-E*01801`, `E*00301` (`7XQU`) | 0 / 20 (0%) | **46 / 50 (92%)** | Endemic FCoV crystallized `7XQU` ligand + Satoh 2011 Th1 region. |
| **`FLGQIDAYK`** | `Nucleocapsid` (`318`) | **`FLAI-E*01801`, `E*00301`** | **18 / 20 (90%)** | 0 / 50 (0%) | **`FCoV-23` `E319G` homolog preserving `L@P2` + `K@P9` anchors!** |
| **`LVANGNAAK`** | `Nucleocapsid` (`260`) | **`FLAI-E*01801`, `E*00301`** | **20 / 20 (100%)** | **50 / 50 (100%)** | **Strictly invariant dual-motif Nucleocapsid core.** |

### B. Closing v1's partial-fragment blind spots: 367-sequence 4-pathogen field atlas

| Target (`Virus_Protein`) | v1 Full / Total | **v2 Full / Total** | v1 Mean $H$ (bits) | **v2 Field Mean $H$ ($\ge 5$ str)** | v2 `H = 0` Fraction | **v2 Pan-Conserved ($\ge 80\%$) FLA-Motif 9-mers** | **v2 Ultra-Conserved ($\ge 95\%$) 9-mers** |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `FCoV_spike` | 4 / 4 | **71 / 71** | 0.5209 | **0.7207** | 0.3065 | **7** | **3** |
| `FCoV_nucleocapsid` | 4 / 4 | **71 / 71** | 0.0987 | **0.1513** | 0.6631 | **28** | **12** |
| `FeLV_envelope` | 3 / 3 | **53 / 53** | 0.1838 | **0.1789** | 0.6631 | **71** | **33** |
| `FeLV_gag` | **2 / 4** | **9 / 11** | 0.1191 | **0.5030** | 0.4989 | **10** | **9** |
| `FIV_envelope` | **1 / 4** | **51 / 54** | 0.3058 | **0.2186** | 0.6145 | **83** | **24** |
| `FIV_gag` | 3 / 4 | **52 / 53** | 0.0474 | **0.1070** | 0.7756 | **55** | **28** |
| `FCV_capsid` | 4 / 4 | **54 / 54** | 0.2004 | **0.3908** | 0.5374 | **27** | **6** |
| **Total (7 targets)** | **21 / 27** | **361 / 367** | — | — | — | **281** | **115** |

- **Honest retrospective test of v1's `FIV_envelope` blind spot:** In v1, only `1/4` `FIV_envelope` entries was full-length, limiting multi-strain coverage to a `211`-aa fragment (`7` candidates). Expanding to **`51` full-length field `FIV_envelope` isolates** reveals **83** pan-conserved ($\ge 80\%$) FLA-motif 9-mers (`24` at $\ge 95\%$) across the full `856`-aa glycoprotein — while auditing v1's 7 partial-fragment candidates shows **only `1 / 7` (`ESEKVKISL`, `41/51 = 80.4%`)** cleared $\ge 80\%$ field conservation (`GAWIEFGCH` `56.9%`, and 5 surface-loop candidates `0%–9.8%`), proving why full-length field cohorts were essential!

### C. Quantitative audit of published 2023–2026 ungated feline *in silico* vaccine papers

1. **Chawla et al. 2023 (*Front Immunol* `PMC10773687` — 11 FIPV Spike CTL epitopes):**
   - *Authors' pipeline:* Predicted peptides using `NetMHCpan 4.1` on canine **`DLA-88*03401` / `*50101` / `*50801`** surrogates, then docked them into feline **`FLAI-E*01801` (`5XMF`)** via AutoDock Vina.
   - *Empirical audit:* **`0 / 11` (`0.0%`)** of Chawla et al.'s selected CTL 9-mers carry the basic **P9 `Arg`/`Lys` anchor** biochemically required by `FLAI-E*01801`'s acidic `Asp116`/`Glu114` F-pocket (Liang et al. 2018 `5XMF` — every single peptide terminates in hydrophobic `L`, `F`, `Y`, or `V`!), and **`0 / 11` (`0.0%`)** match $\ge 25/50$ global field FCoV Spikes (all 11 were picked on a Type II Spike and match only `3/50` or `7/50` circulating field strains).
2. **Buonocore et al. 2024 (*Heliyon* `PMC10971392` — raw `FLA` sequences uploaded to `NetMHCpan 4.1`):**
   - *Authors' pipeline:* Fed raw `FLA-E/H/K` sequences directly into `NetMHCpan 4.1` without an out-of-distribution gate.
   - *Empirical audit:* `NetMHCpan 4.1` hallucinated a **`>80% Pro@P2`** binding motif onto `FLA-K` — directly contradicted by Qiao et al. (2025)'s experimental `FLAI-K*00701` crystal structures and random-library LC-MS/MS elution (`7XQS`/`7XQT`, where P2 prefers polar `S/N/E/T/Q` and **excludes `Pro`**) — and falsely concluded endemic Type I FeCV Spike contains zero `EL > 0.8` CTL epitopes (missing crystallized `RSAVEDLLF`!). Their 3 top FIPV picks match only `1/50` (`RPNWTVPEF`) to `7/50` (`TTTPNFYYY`, `TAYETVTAW`) global field Spikes.
3. **Michalka et al. Mar 2026 (*Animals* `PMC13029239` — FIV multi-epitope design via `DLA-88` & `HLA-DRB1`):**
   - *Authors' pipeline:* Used canine `DLA-88*03401` (`MHC-I`) and 5 human `HLA-DRB1` alleles (`MHC-II`), arguing `72–78%` whole-domain BLASTp identity justifies cross-species substitution.
   - *Empirical audit:* Whole-domain BLASTp identity (`72–78%`, dominated by conserved $\beta$-sheet/framework scaffolding) masks the severe **peptide-contact** divergence proven by our pre-registered gates (`Class I` 34-pos median `0.6618 < 0.9706`; `Class II` 21-pos median `0.6000 < 0.9524`). Five of their six `DLA-88*03401` CTL picks carry hydrophobic/aromatic P9 (`F/L/W`) incompatible with `FLAI-E*01801`, and both Gag picks (`DLQERREKF`, `RMANVSTGR`) match only **`2 / 50` (`4.0%`)** circulating domestic-cat FIV Gag field strains (`Env RTQSQPGSW` `37/50 = 74.0%`; `Env YTAFAMQEL` `50/50 = 100%`).

---

## 2. Track v2-4 — Diploid Polygenic Carrier & Expression-Weighted FLA Coverage (`data/fla-population-frequency-coverage.json`)

In v0, unweighted counting across `410` full-coverage 34-position Class I alleles (`24 / 410`, `data/fla-groove-supertypes.json`) suggested our 3 crystal-solved motifs covered only **`5.85%`** of alleles. Integrating **Holmes et al. 2013 (*Immunogenetics* 65:675–689, `PMC3777221`; `12` cats typed across `FLAI-E/H/K` + 8-organ RT-PCR clone counts)** and **Okano et al. 2020 (*Front Genet* 11:750, `PMC7375346`, `LC534228`–`LC534248`; `25` cats NGS cDNA read-depth hierarchy)** reveals a **10× higher** biological per-cat reality:

1. **`58.3%` diploid cat phenotypic carrier coverage (`7 / 12` cats; Wilson 95% CI `[32.0%, 80.7%]`):**
   - Because each cat expresses up to **6** classical `FLA-E/H/K` alleles across two polygenic haplotypes (`4–6` distinct alleles/cat in Holmes 2013; `2–4` classical loci/haplotype in Okano 2020) and `FLAI-E*00302` / `FLAI-E*00303` (both **exact `34/34` (`100%`) groove matches** to crystal `FLAI-E*00301` [`7XQU`]) occur in **`6 / 12` (`50.0%`)** of typed cats — plus `FLAI-K*00701` (`7XQT`) in `DSH7` — **`7 / 12` (`58.3%`)** of typed cats (`3/7 = 42.9%` random-bred DSH/DLH; `4/5 = 80.0%` pedigree) already carry at least one exact crystal-solved groove (`8/12 = 66.7%` carry an exact groove in our v0 10-allele panel).
   - Furthermore, all **`7 / 7`** novel `FLA-DRB` cDNA alleles discovered in Japanese cats by Okano et al. 2020 (`LC534242.1`–`LC534248.1`) map (`21/21` positions covered) to existing 21-position grooves already captured in our v1 `FLA-DRB` catalog (`0` out-of-catalog grooves).
2. **`78.3×` classical vs. non-classical NGS transcription hierarchy & parenchymal `K*00401` warning:**
   - Okano et al. 2020's amplicon NGS read depths prove classical `FLA-E/H/K` (`16,444` mean reads) and recombinant `FLA-E/H/K_Rec` (`11,820` reads) out-express non-classical `FLA-J` (`5,069`), `FLA-O` (`878`, frameshift splice variants), `FLA-L` (`248`, truncated exon 7), and `FLA-A` (`210`, truncated exon 5) by **`3.2×` to `78.3×`**, empirically validating our v0 restriction of the 10-allele minimax vaccine panel to classical `FLA-E/H/K`.
   - Within classical alleles, Holmes et al. 2013's 8-organ transcript table reveals **`FLAI-K*00401`** was recovered only in PBMC/lymph node (`3` clones across `2/8` organs; **`0 / 5` non-lymphoid parenchymal/mucosal organs** Heart, Kidney, Lung, Ovary, Jejunum), whereas `FLAI-K*00701`, `FLAI-E*00501`, and `FLAI-E*01401` were transcribed across **`8 / 8` (`100%`)** organs (`FLAI-H*003012` in `7 / 8`).
3. **Frequency × expression wet-lab crystal/elution priority list (`58.3% -> 91.7%` jump with 3 structures):**
   - Currently, **`0 / 12` (`0.0%`)** cats have solved structural/motif coverage at the **`FLAI-H`** locus. Solving just the top three high-frequency, ubiquitously expressed alleles — **`FLAI-K*00302`** (`4/12` cats, priority score `0.2157`), **`FLAI-K*00501`** (`4/12` cats, `0.2108`), and **`FLAI-H*00601`** (`3/12` cats, `0.1654`, tied with `FLAI-K*00801`) — raises exact diploid cat carrier coverage in the Holmes 2013 cohort from **`7 / 12` (`58.3%`) to `11 / 12` (`91.7%`)**.
