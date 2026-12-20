# Project 2 v3a — FHV-1 & FPV Multi-Strain Conservation & Empirical 3-Crystal FLA Class I Epitope Atlas (2026-12-17)

**Status: v3a COMPLETE (`scripts/feline_fhv_fpv_atlas.py`, `--selftest` 7/7; `data/feline-fhv-fpv-epitope-atlas.json`, integrated into `scripts/feline_vaccine_cli.py`).** Expands Project 2 from `4` to **`6` major feline viral pathogens** (`FCoV`, `FeLV`, `FIV`, `FCV` + **`FHV-1`** & **`FPV`**; **`689`** total field sequences across `12` viral proteins) while remaining **100% compliant** with both pre-registered pan-HLA Transfer Gate **FAIL** verdicts (`0` `NetMHCpan`, `DLA-88`, or `HLA-DRB1` predictions).

> **Scope & validation caveat:** dsDNA `FHV-1` exhibits extreme clonal conservation (`3–6` unique protein variants across `64–65` GenBank entries per glycoprotein), which reflects both herpesvirus proofreading and sampling of closely related clinical/vaccine clades; unique-variant entropy is reported alongside all-isolate entropy. Crystal-motif compatibility prioritizes peptides for *in vitro* `FLA` refolding and feline PBMC ELISPOT testing and does not prove *in vivo* protection.

---

## 1. Multi-Strain Conservation & Viral Escape-Entropy Hierarchy (`322` QC-Passed Field Sequences)

A strict `<70%` global sequence-identity QC filter automatically caught and excluded one misannotated GenBank contaminant (`XCO51810.1`, `envelope glycoprotein I` returned under an `FHV-1 gD` search). Across all `322` QC-passed field sequences:

| Target (`Virus_Protein`) | Genome Class | RefSeq / Ref (`Len`) | QC Field Seqs (`Unique`) | Mean $H$ All Isolates (bits) | Mean $H$ Unique (bits) | Ultra-Conserved ($\ge 95\%$) FLA 9-mers | Strictly `100%` Conserved FLA 9-mers | Sample 3-Motif Cassette Picks (`E*01801`, `E*00301`, `K*00701`) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| `FHV1_gB` | dsDNA | `YP_003331552.2` (`948`) | **65** (`4`) | **0.0003** | 0.0018 | **165** | **161** | `TVVRLEPPR`, `EITDLIDRR`, `CLSKADYVR` |
| `FHV1_gD` | dsDNA | `YP_003331589.1` (`374`) | **64** (`3`) | **0.0016** | 0.0036 | **70** | **70** | `KIPQAMDPK`, `KAVLLYWYR`, `PVRFQEAIR` |
| `FHV1_gC` | dsDNA | `YP_003331535.1` (`534`) | **65** (`6`) | **0.0021** | 0.0037 | **100** | **97** | `LLKTTKKPK`, `PIDFEIWFK`, `EIWFKPRTR` |
| `FPV_VP2` | ssDNA | `BHZ29628.1` (`584`) | **65** (`28`) | **0.0148** | 0.0200 | **95** | **59** | `EASTQGPFK`, `YIAHQDTGR`, `KLVFKAKLR` |
| `FPV_NS1` | ssDNA | `BHZ29625.1` (`668`) | **63** (`40`) | **0.0186** | 0.0198 | **100** | **64** | `CLFEVFVSK`, `QATGKWLRR`, `MIAYYFLTK` |
| **Total (5 targets)** | DNA | — | **322** | — | — | **530** | **451** | — |

### Genome-Architecture Escape Hierarchy Across All 6 Feline Pathogens (`689` Field Sequences)
- **dsDNA alphaherpesvirus (`FHV-1`):** mean **`0.00133` bits** — virtually zero antigenic drift across global clinical isolates.
- **ssDNA protoparvovirus (`FPV`):** mean **`0.01670` bits** (`12.5×` higher than `FHV-1`, yet `6×–43×` lower than feline RNA/retroviruses).
- **Retroviruses & ssRNA viruses (`v2`):** `FIV_gag` (`0.1070`), `FCoV_N` (`0.1513`), `FeLV_env` (`0.1789`), `FIV_env` (`0.2186`), `FCV_capsid` (`0.3908`), `FeLV_gag` (`0.5030`), and `FCoV_spike` (`0.7207` bits).

---

## 2. Diploid Cat Coverage & CLI Integration
- Every one of the 5 `FHV-1` and `FPV` targets yields a strictly `100%`-conserved 6-peptide cassette spanning all three empirically crystal-solved `FLA` Class I motifs (`FLAI-E*01801` [`5XMF`], `FLAI-E*00301` [`7XQU`], and `FLAI-K*00701` [`7XQS`/`7XQT`]) — immediately covering **`7 / 12` (`58.3%`; Wilson 95% CI `32.0%–80.7%`)** diploid typed cats in Holmes et al. 2013 (`feline_vaccine_cli.py`).
- Integrated directly into `scripts/feline_vaccine_cli.py`, so querying any `FHV-1` or `FPV` peptide or FASTA sequence automatically cross-references this 322-sequence DNA-virus atlas alongside the 367-sequence RNA/retrovirus atlas (`689` sequences total).
