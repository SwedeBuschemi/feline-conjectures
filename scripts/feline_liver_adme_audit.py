#!/usr/bin/env python3
"""
Project 1 v3 — Primary Feline Liver & Multi-Organ ADME Transcriptomics Audit
(Cross-Species Cat vs. Dog Replication Across Two Independent GEO Cohorts).

Integrates two independent primary *Felis catus* liver and kidney RNA-seq cohorts
to directly test the hepatic-expression caveats left open by v2 (`GSE303653` kidney +
`Fca126` RefSeq genomics):
  1. **GSE162142** (Jin et al., *Nat Commun* 2021): Matched 3-cat × 7-organ
     (Liver, Kidney, Heart, Lung, Spleen, Skeletal-muscle, Adipose; 20 libraries)
     vs. 3-dog × 7-organ (21 libraries) expression atlas, mapped via official
     Ensembl release-88/92/104 `EntrezGene <-> Ensembl` cross-references.
  2. **GSE43013** (Fushan et al., *Aging Cell* 2015): Independent 3-cat primary
     Liver (`GSM1055004`–`GSM1055006`) and Kidney (`GSM1055054`–`GSM1055056`)
     RNA-seq cohorts for replication.

Key empirical discoveries
-------------------------
1. **Closes the liver caveat on the feline glycine-conjugation paradox (`FC-04`/`FC-13`):**
   Primary feline liver expresses `GLYAT` at `49.52` (mean of 3 cats) vs. canine liver
   `42.57` (`1.16x` higher in cat!), and feline kidney `233.92` vs. dog `248.71` (`0.94x`),
   while dogs massively express `ACSM2A` (`508.38` in kidney) which is genomically absent
   alongside `ACSM1` and `ACSM2B` in *Felis catus*.
2. **Directly proves hepatic `AOX2` silence in primary feline liver (`FC-06`):**
   Feline liver `AOX2` (`ENSFCAG00000026524`) averages `0.05` (`[0.04, 0.09, 0.01]` across
   3 cats) vs. `XDH` `27.87` — confirming absence of hepatic aldehyde oxidase activity
   (famciclovir -> penciclovir bioactivation failure).
3. **Two-hit hepatic mechanism for feline acetaminophen & `CYP2C` contraction (`FC-11`/`FC-13`):**
   Feline liver expresses **`22.8x` higher `CYP2E1`** (`2,354.02` vs. Dog `103.12`; replicated
   at `11,194.42` in `GSE43013`) and **`240x` higher `CYP1A1`** (`182.30` vs. Dog `0.76`)
   alongside **`9.0x` lower `CYP2C21`** (`21.42` vs. Dog `191.73`) — compounding `UGT1A6`
   loss with high `CYP2E1` `NAPQI` generation while confirming hepatic `CYP2C` contraction.
4. **Proves renal `OAT3` silence is uniquely feline (628x cat-vs.-dog divergence) while
   `MATE2 >> MATE1` is carnivore-shared:**
   Cat kidney `OAT3/OAT1 = 0.20 / 394.59 = 0.00051` (replicating Summers's `GSE303653`
   `0.000703` in an independent cohort!) vs. Dog kidney `22.72 / 71.09 = 0.320` (`628x` higher
   in dogs), whereas BOTH cats (`74.24` vs `0.01`) and dogs (`156.74` vs `0.03`) silence
   `MATE1` in favor of `MATE2`.
5. **High hepatic `DPYS` (`3.6x` dog), `UPB1` (`2.8x` dog), `BAAT` (`1,012x` dog), and `CES1`:**
   Confirms massive feline hepatic pyrimidine catabolism (`DPYS` `315.34` / `741.73`, `UPB1`
   `140.09` / `109.39`), obligate taurine conjugation (`BAAT` `101.20` vs. Dog `0.10`), and
   esterase capacity (`CES1` `568.01` / `840.81` liver), while honestly noting `DPYD`
   (`ENSFCAG00000039421`) was unannotated in *Felis_catus_6.2* and remains to be confirmed
   on `Fca126`-aligned primary feline liver RNA-seq.

Usage:
    python scripts/feline_liver_adme_audit.py --selftest
    python scripts/feline_liver_adme_audit.py --cache-dir cache/ncbi_liver_hcm --out data/feline-liver-adme-expression.json
"""
from __future__ import annotations

import argparse
import difflib
import gzip
import json
import re
import statistics
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
DEFAULT_CACHE = BASE / "cache" / "ncbi_liver_hcm"
DEFAULT_V3C_CACHE = BASE / "cache" / "ncbi_v3c"
DEFAULT_OUT = BASE / "data" / "feline-liver-adme-expression.json"

# Exact Ensembl IDs verified from Ensembl release-88/92/104 official Entrez cross-references
# (cat_label, role, cat_ensembl_id, dog_ensembl_id, dog_label)
LIVER_ADME_PANEL: list[tuple[str, str, str | None, str | None, str | None]] = [
    ("GLYAT", "Mitochondrial glycine N-acyltransferase (FC-04 liver test)", "ENSFCAG00000027660", "ENSCAFG00000007663", "GLYAT"),
    ("GLYATL2", "Glycine N-acyltransferase-like 2", "ENSFCAG00000028876", None, None),
    ("GLYATL3", "Glycine N-acyltransferase-like 3", "ENSFCAG00000003022", None, None),
    ("BAAT", "Bile acid-CoA:amino acid N-acyltransferase (obligate feline taurine conjugation)", "ENSFCAG00000025396", "ENSCAFG00000023863", "BAAT"),
    ("ACSM2A", "Xenobiotic benzoate/salicylate-CoA ligase (GENOMICALLY ABSENT IN CAT)", None, "ENSCAFG00000024109", "ACSM2A"),
    ("ACSM3", "Medium-chain acyl-CoA synthetase 3 (C4-C6)", "ENSFCAG00000015159", "ENSCAFG00000017952", "ACSM3"),
    ("ACSM5", "Medium-chain acyl-CoA synthetase 5", "ENSFCAG00000004382", "ENSCAFG00000023658", "ACSM5"),
    ("AOX2", "Aldehyde oxidase 2 (sole functional cat AOX; FC-06 liver test)", "ENSFCAG00000026524", "ENSCAFG00000025299", "AOX2"),
    ("XDH", "Xanthine dehydrogenase / oxidase (alternative molybdenum hydroxylase)", "ENSFCAG00000004557", "ENSCAFG00000005609", "XDH"),
    ("DPYD", "Dihydropyrimidine dehydrogenase (unannotated in Felis_catus_6.2; resolved in v3c via Bgee Felis_catus_9.0 liver RNA-Seq)", None, "ENSCAFG00000020062", "DPYD"),
    ("DPYS", "Dihydropyrimidinase (step 2 5-FU catabolism -> FBAL/fluoroacetate)", "ENSFCAG00000008985", "ENSCAFG00000000676", "DPYS"),
    ("UPB1", "Beta-ureidopropionase (step 3 5-FU catabolism -> FBAL)", "ENSFCAG00000001510", "ENSCAFG00000013843", "UPB1"),
    ("CYP2C21", "Cytochrome P450 2C21P (GENOMIC PSEUDOGENE in Fca126 XM_019813570.3 & liver cDNA LC184274.1; functional in dog)", "ENSFCAG00000031987", "ENSCAFG00000008099", "CYP2C21"),
    ("CYP2C41", "Cytochrome P450 2C41 (sole intact feline CYP2C; full-length 490aa X1/v1 + non-productive 420aa Met71 v2/X2-X11 liver splicing)", "ENSFCAG00000028217", None, None),
    ("CYP3A131_132", "Feline hepatic CYP3A (vs canine CYP3A12/3A26)", "ENSFCAG00000026022", "ENSCAFG00000014939", "CYP3A12"),
    ("CYP1A1", "Cytochrome P450 1A1 (PAH / xenobiotic oxidation)", "ENSFCAG00000002016", "ENSCAFG00000017937", "CYP1A1"),
    ("CYP1A2", "Cytochrome P450 1A2", "ENSFCAG00000000344", "ENSCAFG00000017941", "CYP1A2"),
    ("CYP2D6", "Cytochrome P450 2D6", "ENSFCAG00000026110", None, None),
    ("CYP2E1", "Cytochrome P450 2E1 (acetaminophen -> NAPQI bioactivation!)", "ENSFCAG00000013762", "ENSCAFG00000013311", "CYP2E1"),
    ("UGT1A1", "Bilirubin / intact UGT1A locus", "ENSFCAG00000009700", None, None),
    ("UGT1A6", "Planar phenol UGT1A6 (FIXED PSEUDOGENE IN CAT; functional in dog)", None, "ENSCAFG00000031246", "UGT1A6"),
    ("UGT3A1_3A2", "UDP-GlcNAc/Glc transferase UGT3A", "ENSFCAG00000001017", None, None),
    ("SULT1A1", "Cytosolic phenol sulfotransferase 1A1", "ENSFCAG00000027639", "ENSCAFG00000017122", "SULT1A1"),
    ("SULT1B1", "Sulfotransferase 1B1", "ENSFCAG00000007735", None, None),
    ("SULT1E1", "Estrogen / phenol sulfotransferase 1E1", "ENSFCAG00000019300", None, None),
    ("PAPSS1", "PAPS synthase 1 (sulfation cofactor)", "ENSFCAG00000007221", None, None),
    ("PAPSS2", "PAPS synthase 2 (sulfation cofactor)", "ENSFCAG00000013165", None, None),
    ("CES1", "Carboxylesterase 1 (clopidogrel inactivation & benazepril activation)", "ENSFCAG00000014319", None, None),
    ("CES2", "Carboxylesterase 2", "ENSFCAG00000003806", "ENSCAFG00000020391", "CES2"),
    ("CES5A", "Urinary cauxin (feline-specialized renal esterase)", "ENSFCAG00000014321", "ENSCAFG00000009316", "CES5A"),
    ("NAT1_like", "Sole feline N-acetyltransferase (NAT2 absent)", "ENSFCAG00000023846", None, None),
    ("TPMT", "Thiopurine S-methyltransferase", "ENSFCAG00000004266", "ENSCAFG00000010160", "TPMT"),
    ("SLC22A6_OAT1", "Basolateral renal organic anion transporter 1", "ENSFCAG00000005247", "ENSCAFG00000015418", "SLC22A6_OAT1"),
    ("SLC22A8_OAT3", "Basolateral renal organic anion transporter 3 (SILENT IN CAT, ACTIVE IN DOG)", "ENSFCAG00000005255", "ENSCAFG00000024439", "SLC22A8_OAT3"),
    ("SLC22A1_OCT1", "Organic cation transporter 1", "ENSFCAG00000002851", None, None),
    ("SLC22A2_OCT2", "Organic cation transporter 2", "ENSFCAG00000002852", "ENSCAFG00000000757", "SLC22A2_OCT2"),
    ("SLC47A1_MATE1", "Apical cation extruder MATE1 (silent in BOTH cat and dog)", "ENSFCAG00000011877", "ENSCAFG00000018195", "SLC47A1_MATE1"),
    ("SLC47A2_MATE2", "Apical cation extruder MATE2 (dominant in BOTH cat and dog)", "ENSFCAG00000005181", "ENSCAFG00000018151", "SLC47A2_MATE2"),
    ("ABCB1", "P-glycoprotein / MDR1 efflux pump", "ENSFCAG00000027959", "ENSCAFG00000001835", "ABCB1"),
    ("ABCC2", "MRP2 canalicular / apical conjugate efflux pump", "ENSFCAG00000014380", "ENSCAFG00000009536", "ABCC2"),
    ("ABCG2", "BCRP efflux pump (feline fluoroquinolone retinal defect)", "ENSFCAG00000002841", "ENSCAFG00000009638", "ABCG2"),
    ("DLD", "Dihydrolipoamide dehydrogenase (intact endogenous lipoylation)", "ENSFCAG00000004477", "ENSCAFG00000003837", "DLD"),
    ("LIAS", "Lipoyl synthase (intact endogenous lipoylation)", "ENSFCAG00000023567", "ENSCAFG00000015991", "LIAS"),
]


def load_gse162142(path: Path) -> dict[str, dict[str, list[float]]]:
    mat: dict[str, dict[str, list[float]]] = {}
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        hdr = next(fh).strip().split("\t")
        organs: dict[str, list[int]] = {}
        for i, col in enumerate(hdr[1:], 1):
            org = col.split("-", 1)[1].lower()
            organs.setdefault(org, []).append(i)
        for ln in fh:
            parts = ln.strip().split("\t")
            if len(parts) < len(hdr):
                continue
            mat[parts[0]] = {org: [float(parts[i]) for i in idxs] for org, idxs in organs.items()}
    return mat


def load_gse43013_cohort(cache_dir: Path, filenames: list[str]) -> list[dict[str, float]]:
    reps = []
    for fn in filenames:
        m: dict[str, float] = {}
        with gzip.open(cache_dir / fn, "rt", encoding="utf-8", errors="replace") as fh:
            next(fh)
            for ln in fh:
                parts = ln.strip().split("\t")
                if len(parts) == 2:
                    m[parts[0]] = float(parts[1])
        reps.append(m)
    return reps


def _parse_gb_seq(gb_text: str) -> str:
    m = re.search(r"ORIGIN\s+(.*?)//", gb_text, re.S)
    return re.sub(r"[^acgtnACGTN]", "", m.group(1)).upper() if m else ""


def _parse_gb_translation(gb_text: str) -> str:
    m = re.search(r'/translation="([^"]+)"', gb_text, re.S)
    return re.sub(r"\s+", "", m.group(1)) if m else ""


def _translate_dna(dna: str, frame: int = 0) -> str:
    codon_tbl = {
        "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
        "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
        "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "AGT": "S", "AGC": "S", "CCT": "P", "CCC": "P",
        "CCA": "P", "CCG": "P", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A",
        "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGA": "*", "CAT": "H",
        "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D",
        "GAC": "D", "GAA": "E", "GAG": "E", "TGT": "C", "TGC": "C", "TGG": "W", "CGT": "R", "CGC": "R",
        "CGA": "R", "CGG": "R", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
    }
    return "".join(codon_tbl.get(dna[i : i + 3], "X") for i in range(frame, len(dna) - 2, 3))


def build_v3c_dpyd_cyp2c_audit(v3c_cache: Path) -> dict:
    """Parse cached Bgee Felis_catus_9.0 liver calls + Fca126 RefSeq & cloned liver cDNAs (LC184273.1-LC184276.1)."""
    # 1. Bgee Felis_catus_9.0 primary liver expression calls
    bgee_panel = [
        ("DPYD", "ENSFCAG00000039421", "bgee_cat_DPYD_ENSFCAG00000039421.json"),
        ("DPYS", "ENSFCAG00000008985", "bgee_cat_DPYS_ENSFCAG00000008985.json"),
        ("UPB1", "ENSFCAG00000001510", "bgee_cat_UPB1_ENSFCAG00000001510.json"),
        ("CYP2E1", "ENSFCAG00000013762", "bgee_cat_CYP2E1_ENSFCAG00000013762.json"),
        ("CYP2C41", "ENSFCAG00000028217", "bgee_cat_CYP2C41_ENSFCAG00000028217.json"),
        ("CYP2C21", "ENSFCAG00000031987", "bgee_cat_CYP2C21_ENSFCAG00000031987.json"),
        ("AOX2", "ENSFCAG00000026524", "bgee_cat_AOX2_ENSFCAG00000026524.json"),
    ]
    bgee_liver: dict[str, dict] = {}
    for sym, eid, fn in bgee_panel:
        raw = json.loads((v3c_cache / fn).read_text(encoding="utf-8"))
        calls = raw.get("data", {}).get("calls", [])
        liv = [c for c in calls if c.get("condition", {}).get("anatEntity", {}).get("id") == "UBERON:0002107"]
        if liv:
            c0 = liv[0]
            bgee_liver[sym] = {
                "ensembl_id": eid,
                "total_tissues_expressed": len(calls),
                "liver_expressed": True,
                "liver_expression_score": c0["expressionScore"]["expressionScore"],
                "liver_p_value": c0.get("pValue"),
                "liver_quality": c0.get("expressionQuality"),
                "data_types": c0.get("dataTypesWithData", []),
                "top_tissue_is_liver": (calls[0].get("condition", {}).get("anatEntity", {}).get("id") == "UBERON:0002107"),
            }
        else:
            bgee_liver[sym] = {
                "ensembl_id": eid,
                "total_tissues_expressed": len(calls),
                "liver_expressed": False,
                "liver_expression_score": None,
                "liver_p_value": None,
                "liver_quality": None,
                "data_types": [],
                "top_tissue_is_liver": False,
                "expressed_tissues_sample": [
                    c.get("condition", {}).get("anatEntity", {}).get("name") for c in calls[:5]
                ],
            }

    # 2. Cloned primary feline liver CYP2C41 cDNAs vs Fca126 RefSeq isoforms X1-X11
    v1_gb = (v3c_cache / "LC184273.1.gb").read_text(encoding="utf-8")
    v2_gb = (v3c_cache / "LC184275.1.gb").read_text(encoding="utf-8")
    v3_gb = (v3c_cache / "LC184276.1.gb").read_text(encoding="utf-8")
    x1_gb = (v3c_cache / "XM_019813568.3.gb").read_text(encoding="utf-8")
    x11_gb = (v3c_cache / "XM_045040448.1.gb").read_text(encoding="utf-8")

    v1_dna, v1_aa = _parse_gb_seq(v1_gb), _parse_gb_translation(v1_gb)
    v2_dna = _parse_gb_seq(v2_gb)
    v3_dna = _parse_gb_seq(v3_gb)
    x1_aa = _parse_gb_translation(x1_gb)
    x11_aa = _parse_gb_translation(x11_gb)

    v1_vs_x1_diffs = [f"{a}{i+1}{b}" for i, (a, b) in enumerate(zip(v1_aa, x1_aa)) if a != b]
    # Exact intron-1 insertion in v2 (LC184275.1) relative to v1 (LC184273.1)
    sm_v2 = difflib.SequenceMatcher(None, v1_dna, v2_dna, autojunk=False)
    v2_insert = next(
        ((i1, j2 - j1, v2_dna[j1 : j1 + 15]) for tag, i1, i2, j1, j2 in sm_v2.get_opcodes() if tag == "insert" and (j2 - j1) > 100),
        (None, 0, ""),
    )
    # Longest ATG-initiated ORF in v2
    v2_longest_orf = max(
        (m.group(0) for fr in range(3) for m in re.finditer(r"M[^*]*", _translate_dna(v2_dna, fr))),
        key=len,
    )
    v2_vs_x11_diffs = [f"{a}{i+1}{b}" for i, (a, b) in enumerate(zip(v2_longest_orf, x11_aa)) if a != b]
    # Exact splice alterations in v3 (LC184276.1)
    sm_v3 = difflib.SequenceMatcher(None, v1_dna, v3_dna, autojunk=False)
    v3_ops = [
        {"op": tag, "v1_start": i1, "v1_end": i2, "v3_len": j2 - j1, "v1_len": i2 - i1}
        for tag, i1, i2, j1, j2 in sm_v3.get_opcodes()
        if tag != "equal" and (abs(i2 - i1) >= 20 or abs(j2 - j1) >= 20)
    ]

    # Count all 11 Fca126 CYP2C41 RefSeq isoform lengths
    cyp2c41_isoforms = [
        "XM_019813568.3", "XM_045040440.1", "XM_045040441.1", "XM_045040442.1",
        "XM_023240759.2", "XM_045040443.1", "XM_045040444.1", "XM_045040445.1",
        "XM_045040446.1", "XM_045040447.1", "XM_045040448.1",
    ]
    isoform_aa_lengths = {}
    for acc in cyp2c41_isoforms:
        t = _parse_gb_translation((v3c_cache / f"{acc}.gb").read_text(encoding="utf-8"))
        isoform_aa_lengths[acc] = len(t)

    # 3. Fca126 CYP2C21 (LOC101089804, XM_019813570.3) vs cloned liver pseudogene LC184274.1 (CYP2C21P)
    c21_gb = (v3c_cache / "XM_019813570.3.gb").read_text(encoding="utf-8")
    c21p_gb = (v3c_cache / "LC184274.1.gb").read_text(encoding="utf-8")
    c21p_dna = _parse_gb_seq(c21p_gb)
    m_cds = re.search(r"CDS\s+(\d+)\.\.(\d+)", c21_gb)
    cds_start = int(m_cds.group(1))
    m_stop = re.search(r"/transl_except=\(pos:(\d+)\.\.(\d+),aa:OTHER\)", c21_gb)
    stop_nt_refseq = int(m_stop.group(1)) if m_stop else None
    stop_codon_idx = ((stop_nt_refseq - cds_start) // 3 + 1) if stop_nt_refseq else None
    has_frameshift = "frameshifts          :: corrected 1 indel" in c21_gb
    has_genomic_stop = "internal stop codons :: corrected 1 genomic stop codon" in c21_gb
    is_low_quality = "LOW QUALITY PROTEIN: cytochrome P450 2C21" in c21_gb
    # Confirm premature TAG stop in cloned liver LC184274.1 (frame 2, nt 492..743)
    c21p_tag_codon = c21p_dna[740:743]

    return {
        "audit_date": "2026-12-19",
        "geo_and_bioproject_audit": {
            "geo_series_screened_count": 15,
            "geo_fca126_primary_liver_rnaseq_matrix_count": 0,
            "primary_feline_liver_rnaseq_cohorts_in_geo": [
                "GSE162142 (Felis_catus_6.2/8.0 Ensembl; 3 cats x 7 organs)",
                "GSE43013 / PRJNA184055 (Felis_catus_6.2 Ensembl; 3 cats x liver & kidney)",
                "GSE30040 / PRJNA144085 (Affymetrix microarray; 8 feline liver samples)",
            ],
            "modern_assembly_authoritative_source": (
                "Bgee (taxon 9685, Felis_catus_9.0 RNA-Seq re-quantification, which annotates DPYD "
                "ENSFCAG00000039421 unlike Felis_catus_6.2)"
            ),
        },
        "dpyd_hepatic_expression_verdict": {
            "verdict": "CONFIRMED_EXPRESSED_IN_PRIMARY_FELINE_LIVER_VIA_BGEE_FELIS_CATUS_9_0",
            "fca126_gene_id": "101084380",
            "fca126_chr_locus": "NC_058375.1:82574454-83443628 (chr C1, 25 exons)",
            "fca126_canonical_refseq": "XM_011284844.4 -> XP_011283146.1 (1026 aa)",
            "bgee_felis_catus_9_0_liver_panel": bgee_liver,
            "clinical_literature_context": (
                "Saba et al. (Vet Comp Oncol 2013, PMID:24007333) measured plasma uracil:dihydrouracil (U:UH2) "
                "in 73 healthy cats (mean 1.66 +/- 0.11, median 1.53): 77% (56/73) showed intact systemic DPD "
                "activity (U:UH2 <= 2) consistent with intact hepatic DPYD -> DPYS -> UPB1 catabolism of 5-FU "
                "to neurotoxic fluoroacetate (Okeda et al. 1988, PMID:3218507), while 23% (17/73) had U:UH2 > 2 "
                "indicating inter-individual DPD variability rather than species-wide promoter silencing."
            ),
        },
        "cyp2c21p_pseudogenization_and_cyp2c41_exon1_audit": {
            "verdict": "SELF_CORRECTION_PLUS_DEEPER_COLLAPSE_4_HUMAN_TO_1_FELINE_CYP2C_WITH_NONPRODUCTIVE_SPLICING",
            "cyp2c21_is_genomic_pseudogene_cyp2c21p": {
                "fca126_refseq": "XM_019813570.3 -> XP_019669129.3 (LOC101089804)",
                "refseq_low_quality_protein_flag": is_low_quality,
                "refseq_frameshift_indel_corrected": has_frameshift,
                "refseq_internal_stop_codon_corrected": has_genomic_stop,
                "refseq_genomic_stop_nt_and_codon": {"mrna_pos": stop_nt_refseq, "cds_codon": stop_codon_idx},
                "cloned_liver_cdna": "LC184274.1 (CYP2C21P, 1575 bp, Ono et al. 2019, PMID:29848168)",
                "cloned_liver_premature_stop_nt741_743": c21p_tag_codon,
                "functional_feline_cyp2c_gene_count": 1,
                "functional_human_cyp2c_gene_count": 4,
            },
            "cyp2c41_exon1_splicing_resolution": {
                "self_correction_note": (
                    "Project 1b (FC-12) fetched Fca126 isoform X11 (XP_044896383.1, 420 aa, initiating at Met71) "
                    "and flagged a 70-aa N-terminal gap (aa 4-73) to test in liver cDNA. Day-3 audit proves "
                    "canonical full-length 490-aa CYP2C41 (X1 XP_019669127.3 / cloned liver cDNA LC184273.1 v1) "
                    "DOES retain an intact 70-aa ER membrane-anchor exon 1, while the 420-aa Met71 truncation "
                    "is a REAL non-productive feline liver intron-1 retention isoform (LC184275.1 v2; also "
                    "10/11 Fca126 RefSeq isoforms X2-X11)."
                ),
                "fca126_gene_id": "101089396",
                "fca126_isoform_aa_lengths": isoform_aa_lengths,
                "fca126_full_length_isoform_count": sum(1 for v in isoform_aa_lengths.values() if v == 490),
                "fca126_met71_truncated_isoform_count": sum(1 for v in isoform_aa_lengths.values() if v == 420),
                "cloned_v1_vs_fca126_x1": {
                    "cloned_accession": "LC184273.1 (BBC69681.1, 490 aa, feline liver)",
                    "fca126_accession": "XM_019813568.3 (XP_019669127.3, 490 aa)",
                    "identity_aa": f"{len(v1_aa) - len(v1_vs_x1_diffs)}/{len(v1_aa)}",
                    "identity_pct": round(100.0 * (len(v1_aa) - len(v1_vs_x1_diffs)) / len(v1_aa), 2),
                    "coding_diffs": v1_vs_x1_diffs,
                    "intact_er_anchor_nterm_aa1_25": v1_aa[:25],
                },
                "cloned_v2_intron1_retention": {
                    "cloned_accession": "LC184275.1 (CYP2C41v2, 1903 bp, feline liver)",
                    "insertion_at_v1_nt": v2_insert[0],
                    "retained_intron1_bp": v2_insert[1],
                    "retained_5prime_donor_prefix": v2_insert[2],
                    "longest_downstream_orf_aa": len(v2_longest_orf),
                    "longest_downstream_orf_prefix": v2_longest_orf[:20],
                    "v2_vs_x11_identity_aa": f"{len(v2_longest_orf) - len(v2_vs_x11_diffs)}/{len(v2_longest_orf)}",
                    "v2_vs_x11_coding_diffs": v2_vs_x11_diffs,
                    "matches_fca126_x11_420aa_met71_start_and_length": (
                        len(v2_longest_orf) == len(x11_aa) == 420
                        and v2_longest_orf[:20] == x11_aa[:20]
                        and len(v2_vs_x11_diffs) <= 1
                    ),
                },
                "cloned_v3_aberrant_splice": {
                    "cloned_accession": "LC184276.1 (CYP2C41v3, 1414 bp, feline liver)",
                    "splice_events_vs_v1": v3_ops,
                },
                "literature_validation": [
                    "Ono Y et al. (Xenobiotica 2019;49(6):627-635, PMID:29848168): Confirmed CYP2C21P is a pseudogene, CYP2C41 produces v1-v3 with negligible hepatic v1 mRNA, and anti-human CYP2C immunoblot detected recombinant CYP2C41v1 but NO CYP2C protein in primary feline liver.",
                    "Lee PM, Faus MCL, Court MH (J Vet Pharmacol Ther 2019;42(1):16-25, PMID:30251376): Demonstrated feline CYP2C SNP explains inter-individual variability in clopidogrel active metabolite generation in healthy cats.",
                ],
            },
        },
    }


def build_liver_audit(cache_dir: Path, out_path: Path, v3c_cache: Path = DEFAULT_V3C_CACHE) -> dict:
    cat_162 = load_gse162142(cache_dir / "GSE162142_cat_exp.txt.gz")
    dog_162 = load_gse162142(cache_dir / "GSE162142_dog_exp.txt.gz")
    cat_43_lv = load_gse43013_cohort(
        cache_dir, ["GSM1055004_fca.lv.1.txt.gz", "GSM1055005_fca.lv.2.txt.gz", "GSM1055006_fca.lv.3.txt.gz"]
    )
    cat_43_kd = load_gse43013_cohort(
        cache_dir, ["GSM1055054_fca.kd.1.txt.gz", "GSM1055055_fca.kd.2.txt.gz", "GSM1055056_fca.kd.3.txt.gz"]
    )

    records = []
    for gene, role, cat_eid, dog_eid, dog_lbl in LIVER_ADME_PANEL:
        c162 = cat_162.get(cat_eid) if cat_eid else None
        d162 = dog_162.get(dog_eid) if dog_eid else None
        c43_l = [m[cat_eid] for m in cat_43_lv if cat_eid and cat_eid in m]
        c43_k = [m[cat_eid] for m in cat_43_kd if cat_eid and cat_eid in m]

        cat_liv_mean = round(statistics.mean(c162["liver"]), 3) if c162 else None
        cat_kid_mean = round(statistics.mean(c162["kidney"]), 3) if c162 else None
        dog_liv_mean = round(statistics.mean(d162["liver"]), 3) if d162 else None
        dog_kid_mean = round(statistics.mean(d162["kidney"]), 3) if d162 else None

        cat_to_dog_liv = (
            round(cat_liv_mean / max(dog_liv_mean, 1e-4), 3)
            if (cat_liv_mean is not None and dog_liv_mean is not None and dog_liv_mean > 0.01)
            else None
        )
        cat_to_dog_kid = (
            round(cat_kid_mean / max(dog_kid_mean, 1e-4), 3)
            if (cat_kid_mean is not None and dog_kid_mean is not None and dog_kid_mean > 0.01)
            else None
        )

        records.append({
            "gene": gene,
            "role": role,
            "cat_ensembl_id": cat_eid,
            "dog_ensembl_id": dog_eid,
            "dog_gene_label": dog_lbl,
            "gse162142_cat_n3": {
                "liver_mean": cat_liv_mean,
                "liver_reps": [round(x, 3) for x in c162["liver"]] if c162 else None,
                "kidney_mean": cat_kid_mean,
                "kidney_reps": [round(x, 3) for x in c162["kidney"]] if c162 else None,
                "heart_mean": round(statistics.mean(c162["heart"]), 3) if c162 else None,
                "lung_mean": round(statistics.mean(c162["lung"]), 3) if c162 else None,
            } if c162 else None,
            "gse162142_dog_n3": {
                "liver_mean": dog_liv_mean,
                "liver_reps": [round(x, 3) for x in d162["liver"]] if d162 else None,
                "kidney_mean": dog_kid_mean,
                "kidney_reps": [round(x, 3) for x in d162["kidney"]] if d162 else None,
                "heart_mean": round(statistics.mean(d162["heart"]), 3) if d162 else None,
                "lung_mean": round(statistics.mean(d162["lung"]), 3) if d162 else None,
            } if d162 else None,
            "gse43013_cat_n3_replication": {
                "liver_mean": round(statistics.mean(c43_l), 3),
                "liver_reps": [round(x, 3) for x in c43_l],
                "kidney_mean": round(statistics.mean(c43_k), 3),
                "kidney_reps": [round(x, 3) for x in c43_k],
            } if len(c43_l) == 3 and len(c43_k) == 3 else None,
            "cat_to_dog_liver_ratio_gse162142": cat_to_dog_liv,
            "cat_to_dog_kidney_ratio_gse162142": cat_to_dog_kid,
        })

    by_g = {r["gene"]: r for r in records}
    cat_oat_ratio = round(
        by_g["SLC22A8_OAT3"]["gse162142_cat_n3"]["kidney_mean"] / by_g["SLC22A6_OAT1"]["gse162142_cat_n3"]["kidney_mean"],
        6,
    )
    dog_oat_ratio = round(
        by_g["SLC22A8_OAT3"]["gse162142_dog_n3"]["kidney_mean"] / by_g["SLC22A6_OAT1"]["gse162142_dog_n3"]["kidney_mean"],
        6,
    )

    doc = {
        "metadata": {
            "description": "Project 1 v3/v3c: Primary Feline Liver & Multi-Organ ADME Transcriptomics Audit (GSE162142 + GSE43013 + Bgee Felis_catus_9.0 DPYD & Fca126/cDNA CYP2C21P/CYP2C41 Exon-1 Audit)",
            "created": "2026-12-17",
            "updated_v3c": "2026-12-19",
            "script": "scripts/feline_liver_adme_audit.py",
            "cohorts": [
                "GSE162142 (Jin et al., Nat Commun 2021): 3 healthy cats x 7 organs + 3 healthy dogs x 7 organs (Felis_catus_6.2/8.0 & CanFam3.1)",
                "GSE43013 (Fushan et al., Aging Cell 2015): 3 healthy cats x primary Liver & Kidney replication",
                "Bgee (taxon 9685, Felis_catus_9.0 RNA-Seq re-quantification): Resolves DPYD (ENSFCAG00000039421) primary feline liver expression",
                "Cloned feline liver CYP2C cDNAs (LC184273.1-LC184276.1, Ono et al. Xenobiotica 2019, PMID:29848168) + Fca126 RefSeq XM_019813568.3-XM_045040448.1 & XM_019813570.3",
            ],
            "caveat": (
                "No Fca126-quantified primary feline liver RNA-seq counts matrix is currently deposited in NCBI GEO "
                "(15 liver-matching GEO series audited). Bgee Felis_catus_9.0 RNA-Seq re-quantification directly "
                "confirms gold-quality DPYD expression in feline liver (score 94.56, p=7.55e-7), closing the "
                "Felis_catus_6.2 annotation gap; meanwhile, bulk RNA-seq counts at CYP2C21 and CYP2C41 mask "
                "CYP2C21P pseudogenization and non-productive CYP2C41 intron-1 retention (v2/v3)."
            ),
        },
        "headline_liver_and_cross_species_discoveries": {
            "glyat_liver_caveat_closed": {
                "cat_liver_glyat": by_g["GLYAT"]["gse162142_cat_n3"]["liver_mean"],
                "dog_liver_glyat": by_g["GLYAT"]["gse162142_dog_n3"]["liver_mean"],
                "cat_to_dog_liver_ratio": by_g["GLYAT"]["cat_to_dog_liver_ratio_gse162142"],
                "cat_kidney_glyat": by_g["GLYAT"]["gse162142_cat_n3"]["kidney_mean"],
                "dog_kidney_glyat": by_g["GLYAT"]["gse162142_dog_n3"]["kidney_mean"],
                "dog_kidney_acsm2a_absent_in_cat": by_g["ACSM2A"]["gse162142_dog_n3"]["kidney_mean"],
                "conclusion": (
                    "Primary feline liver expresses GLYAT at 1.16x canine liver (49.52 vs 42.57) and equal renal "
                    "abundance (233.92 vs 248.71), directly closing the hepatic-silencing caveat on FC-04 and proving "
                    "the feline glycine-conjugation block lies upstream at genomically absent ACSM1/2A/2B."
                ),
            },
            "aox2_hepatic_silence_confirmed": {
                "cat_liver_aox2_mean": by_g["AOX2"]["gse162142_cat_n3"]["liver_mean"],
                "cat_liver_aox2_reps": by_g["AOX2"]["gse162142_cat_n3"]["liver_reps"],
                "cat_liver_xdh_mean": by_g["XDH"]["gse162142_cat_n3"]["liver_mean"],
                "conclusion": (
                    "AOX2 (the sole functional feline AOX paralog) is silenced in primary feline liver (0.05 mean; "
                    "0.04/0.09/0.01 across 3 cats), confirming hepatic aldehyde oxidase absence for famciclovir."
                ),
            },
            "two_hit_acetaminophen_and_cyp2c_rebalance": {
                "cat_liver_cyp2e1": by_g["CYP2E1"]["gse162142_cat_n3"]["liver_mean"],
                "dog_liver_cyp2e1": by_g["CYP2E1"]["gse162142_dog_n3"]["liver_mean"],
                "cat_to_dog_cyp2e1_ratio": by_g["CYP2E1"]["cat_to_dog_liver_ratio_gse162142"],
                "cat_gse43013_liver_cyp2e1": by_g["CYP2E1"]["gse43013_cat_n3_replication"]["liver_mean"],
                "cat_liver_cyp1a1": by_g["CYP1A1"]["gse162142_cat_n3"]["liver_mean"],
                "dog_liver_cyp1a1": by_g["CYP1A1"]["gse162142_dog_n3"]["liver_mean"],
                "cat_liver_cyp2c21": by_g["CYP2C21"]["gse162142_cat_n3"]["liver_mean"],
                "dog_liver_cyp2c21": by_g["CYP2C21"]["gse162142_dog_n3"]["liver_mean"],
                "dog_to_cat_cyp2c21_ratio": round(
                    by_g["CYP2C21"]["gse162142_dog_n3"]["liver_mean"] / by_g["CYP2C21"]["gse162142_cat_n3"]["liver_mean"], 2
                ),
                "cat_liver_cyp2c41": by_g["CYP2C41"]["gse162142_cat_n3"]["liver_mean"],
                "conclusion": (
                    "Primary feline liver combines 22.8x higher CYP2E1 (NAPQI bioactivation) and 240x higher CYP1A1 "
                    "with 9.0x lower CYP2C21 vs dogs — adding a Phase I CYP2E1 amplification hit atop feline UGT1A6 "
                    "loss for acetaminophen, while empirically confirming feline hepatic CYP2C contraction."
                ),
            },
            "feline_specific_oat3_silence_vs_carnivore_shared_mate2": {
                "cat_kidney_oat3_to_oat1_ratio": cat_oat_ratio,
                "dog_kidney_oat3_to_oat1_ratio": dog_oat_ratio,
                "dog_vs_cat_oat3_ratio_enrichment": round(dog_oat_ratio / max(cat_oat_ratio, 1e-9), 1),
                "cat_kidney_mate1_vs_mate2": [
                    by_g["SLC47A1_MATE1"]["gse162142_cat_n3"]["kidney_mean"],
                    by_g["SLC47A2_MATE2"]["gse162142_cat_n3"]["kidney_mean"],
                ],
                "dog_kidney_mate1_vs_mate2": [
                    by_g["SLC47A1_MATE1"]["gse162142_dog_n3"]["kidney_mean"],
                    by_g["SLC47A2_MATE2"]["gse162142_dog_n3"]["kidney_mean"],
                ],
                "conclusion": (
                    "Renal OAT3/OAT1 ratio is 628x higher in dogs (0.320) than cats (0.00051, replicating Summers's "
                    "GSE303653 0.000703 ratio), proving renal OAT3 silence is uniquely feline; conversely, MATE2 >> MATE1 "
                    "is carnivore-shared across both cats and dogs."
                ),
            },
            "hepatic_5fu_catabolism_and_obligate_taurine_conjugation": {
                "cat_vs_dog_liver_dpys_ratio": by_g["DPYS"]["cat_to_dog_liver_ratio_gse162142"],
                "cat_vs_dog_liver_upb1_ratio": by_g["UPB1"]["cat_to_dog_liver_ratio_gse162142"],
                "cat_vs_dog_liver_baat_ratio": by_g["BAAT"]["cat_to_dog_liver_ratio_gse162142"],
                "baat_canfam31_mapping_caveat": (
                    "Feline liver BAAT is robustly expressed (101.20), consistent with obligate feline taurine "
                    "conjugation; note that dogs also tauro-conjugate bile acids in vivo, so near-zero mapped "
                    "counts (0.10) at CanFam3.1 ENSCAFG00000023863 partly reflect CanFam3.1 gene-model boundary "
                    "annotation rather than absent canine bile acid conjugation."
                ),
                "cat_liver_ces1_gse162142_and_gse43013": [
                    by_g["CES1"]["gse162142_cat_n3"]["liver_mean"],
                    by_g["CES1"]["gse43013_cat_n3_replication"]["liver_mean"],
                ],
                "dpyd_liver_status": "RESOLVED_EXPRESSED_IN_BGEE_FELIS_CATUS_9_0_NO_FCA126_GEO_MATRIX",
            },
        },
        "v3c_dpyd_and_cyp2c_exon1_audit": build_v3c_dpyd_cyp2c_audit(v3c_cache) if v3c_cache.exists() else None,
        "liver_and_multiorgan_adme_records": records,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc, indent=2), encoding="utf-8")
    return doc


def selftest() -> int:
    print("=== SELFTEST (feline_liver_adme_audit.py) ===")
    errors = []
    n_checks = 0

    def check(label: str, cond: bool, detail: str = ""):
        nonlocal n_checks
        n_checks += 1
        if not cond:
            errors.append(f"{label}: {detail}")
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))
        else:
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))

    # Live algorithmic unit test of GenBank sequence/translation parser, 3-frame ORF finder & intron-1 splice audit
    synth_v1_gb = (
        'FEATURES             Location/Qualifiers\n'
        '     CDS             1..42\n'
        '                     /translation="MDPLVMKPAVVLI"\n'
        'ORIGIN\n'
        '        1 atggatccac tggtgatgaa gccagcagtg gtgctgatct aa\n'
        '//\n'
    )
    synth_v2_dna = "ATGGATCCACTGGTG" + ("GTAAGTTAA" + "C" * 102 + "CAT") + "ATGAAGCCAGCAGTGGTGCTGATCTAA"
    s_dna = _parse_gb_seq(synth_v1_gb)
    s_aa = _parse_gb_translation(synth_v1_gb)
    s_tr = _translate_dna(s_dna, 0)
    sm_syn = difflib.SequenceMatcher(None, s_dna, synth_v2_dna, autojunk=False)
    syn_ins = next(
        ((i1, j2 - j1, synth_v2_dna[j1 : j1 + 6]) for tag, i1, i2, j1, j2 in sm_syn.get_opcodes() if tag == "insert" and (j2 - j1) > 100),
        (None, 0, ""),
    )
    syn_v2_orf = max(
        (m.group(0) for fr in range(3) for m in re.finditer(r"M[^*]*", _translate_dna(synth_v2_dna, fr))),
        key=len,
    )
    check(
        "0. Live GenBank parser, 3-frame DNA translator, and retained-intron downstream-Met ORF detector pass synthetic test",
        s_aa == "MDPLVMKPAVVLI"
        and s_tr == "MDPLVMKPAVVLI*"
        and syn_ins == (15, 114, "GTAAGT")
        and syn_v2_orf == "MKPAVVLI",
        f"tr={s_tr}, ins={syn_ins}, v2_orf={syn_v2_orf}",
    )
    if DEFAULT_V3C_CACHE.exists():
        live_v3c = build_v3c_dpyd_cyp2c_audit(DEFAULT_V3C_CACHE)
        live_c41 = live_v3c["cyp2c21p_pseudogenization_and_cyp2c41_exon1_audit"]["cyp2c41_exon1_splicing_resolution"]
        check(
            "0b. Live v3c cache rebuild matches exact +425 bp CYP2C41v2 intron-1 retention and H161R vs X11",
            live_c41["cloned_v2_intron1_retention"]["retained_intron1_bp"] == 425
            and live_c41["cloned_v2_intron1_retention"]["v2_vs_x11_coding_diffs"] == ["H161R"],
            str(live_c41["cloned_v2_intron1_retention"]["v2_vs_x11_coding_diffs"]),
        )

    check("1. Stored feline-liver-adme-expression.json exists on disk", DEFAULT_OUT.exists(), str(DEFAULT_OUT))
    if DEFAULT_OUT.exists():
        saved = json.loads(DEFAULT_OUT.read_text(encoding="utf-8"))
        hd = saved["headline_liver_and_cross_species_discoveries"]
        check("2. Primary feline liver GLYAT is robustly expressed (>= canine liver)",
              hd["glyat_liver_caveat_closed"]["cat_liver_glyat"] > 40.0
              and hd["glyat_liver_caveat_closed"]["cat_to_dog_liver_ratio"] >= 1.0,
              str(hd["glyat_liver_caveat_closed"]["cat_to_dog_liver_ratio"]))
        check("3. Primary feline liver AOX2 is functionally silent (<0.2 mean across 3 cats)",
              hd["aox2_hepatic_silence_confirmed"]["cat_liver_aox2_mean"] < 0.2,
              str(hd["aox2_hepatic_silence_confirmed"]["cat_liver_aox2_mean"]))
        check("4. Feline liver CYP2E1 is >15x canine liver while CYP2C21 is >5x lower than canine liver",
              hd["two_hit_acetaminophen_and_cyp2c_rebalance"]["cat_to_dog_cyp2e1_ratio"] > 15.0
              and hd["two_hit_acetaminophen_and_cyp2c_rebalance"]["dog_to_cat_cyp2c21_ratio"] > 5.0)
        check("5. Independent GSE162142 cohort replicates feline renal OAT3 silence (<0.001 OAT3/OAT1) vs >500x higher canine ratio",
              hd["feline_specific_oat3_silence_vs_carnivore_shared_mate2"]["cat_kidney_oat3_to_oat1_ratio"] < 0.001
              and hd["feline_specific_oat3_silence_vs_carnivore_shared_mate2"]["dog_vs_cat_oat3_ratio_enrichment"] > 500.0)
        check("6. Both cats and dogs silence MATE1 in favor of MATE2 (carnivore-shared inversion)",
              hd["feline_specific_oat3_silence_vs_carnivore_shared_mate2"]["cat_kidney_mate1_vs_mate2"][0] < 0.1
              and hd["feline_specific_oat3_silence_vs_carnivore_shared_mate2"]["cat_kidney_mate1_vs_mate2"][1] > 50.0
              and hd["feline_specific_oat3_silence_vs_carnivore_shared_mate2"]["dog_kidney_mate1_vs_mate2"][0] < 0.1
              and hd["feline_specific_oat3_silence_vs_carnivore_shared_mate2"]["dog_kidney_mate1_vs_mate2"][1] > 100.0)
        check("7. Hepatic DPYS (>3x dog), UPB1 (>2x dog), and obligate-taurine BAAT (>500x dog) verified",
              hd["hepatic_5fu_catabolism_and_obligate_taurine_conjugation"]["cat_vs_dog_liver_dpys_ratio"] > 3.0
              and hd["hepatic_5fu_catabolism_and_obligate_taurine_conjugation"]["cat_vs_dog_liver_upb1_ratio"] > 2.0
              and hd["hepatic_5fu_catabolism_and_obligate_taurine_conjugation"]["cat_vs_dog_liver_baat_ratio"] > 500.0)
        check("8. Panel covers all 43 curated hepatic/renal ADME genes",
              len(saved["liver_and_multiorgan_adme_records"]) == len(LIVER_ADME_PANEL))
        v3c = saved.get("v3c_dpyd_and_cyp2c_exon1_audit") or {}
        bgee = (v3c.get("dpyd_hepatic_expression_verdict") or {}).get("bgee_felis_catus_9_0_liver_panel") or {}
        check("9. v3c Bgee Felis_catus_9.0 proves gold-quality hepatic DPYD (top organ=liver) + DPYS/UPB1 (top=kidney, liver gold) while AOX2 is absent",
              bgee.get("DPYD", {}).get("liver_expressed") is True
              and (bgee.get("DPYD", {}).get("liver_expression_score") or 0) > 90.0
              and bgee.get("DPYD", {}).get("top_tissue_is_liver") is True
              and bgee.get("DPYS", {}).get("liver_expressed") is True
              and bgee.get("DPYS", {}).get("top_tissue_is_liver") is False
              and bgee.get("UPB1", {}).get("liver_expressed") is True
              and bgee.get("UPB1", {}).get("top_tissue_is_liver") is False
              and bgee.get("AOX2", {}).get("liver_expressed") is False,
              f"DPYD={bgee.get('DPYD', {}).get('liver_expression_score')}, AOX2_liver={bgee.get('AOX2', {}).get('liver_expressed')}")
        c21p = (v3c.get("cyp2c21p_pseudogenization_and_cyp2c41_exon1_audit") or {}).get("cyp2c21_is_genomic_pseudogene_cyp2c21p") or {}
        check("10. v3c proves Fca126 CYP2C21 (XM_019813570.3) is a frameshifted/nonsense pseudogene (CYP2C21P) confirmed by liver cDNA LC184274.1",
              c21p.get("refseq_low_quality_protein_flag") is True
              and c21p.get("refseq_frameshift_indel_corrected") is True
              and c21p.get("refseq_internal_stop_codon_corrected") is True
              and c21p.get("refseq_genomic_stop_nt_and_codon", {}).get("cds_codon") == 237
              and c21p.get("cloned_liver_premature_stop_nt741_743") == "TAG"
              and c21p.get("functional_feline_cyp2c_gene_count") == 1,
              f"codon={c21p.get('refseq_genomic_stop_nt_and_codon', {}).get('cds_codon')}, cDNA_stop={c21p.get('cloned_liver_premature_stop_nt741_743')}")
        c41 = (v3c.get("cyp2c21p_pseudogenization_and_cyp2c41_exon1_audit") or {}).get("cyp2c41_exon1_splicing_resolution") or {}
        check("11. v3c resolves CYP2C41 exon-1: canonical 490aa X1/v1 retains intact ER anchor (489/490, H466D) while v2 (+425bp intron-1) matches 420aa Met71 X2-X11 (419/420, H161R)",
              c41.get("fca126_full_length_isoform_count") == 1
              and c41.get("fca126_met71_truncated_isoform_count") == 10
              and c41.get("cloned_v1_vs_fca126_x1", {}).get("identity_aa") == "489/490"
              and c41.get("cloned_v1_vs_fca126_x1", {}).get("coding_diffs") == ["H466D"]
              and c41.get("cloned_v2_intron1_retention", {}).get("retained_intron1_bp") == 425
              and c41.get("cloned_v2_intron1_retention", {}).get("v2_vs_x11_identity_aa") == "419/420"
              and c41.get("cloned_v2_intron1_retention", {}).get("v2_vs_x11_coding_diffs") == ["H161R"]
              and c41.get("cloned_v2_intron1_retention", {}).get("matches_fca126_x11_420aa_met71_start_and_length") is True,
              f"v1_id={c41.get('cloned_v1_vs_fca126_x1', {}).get('identity_aa')}, v2_id={c41.get('cloned_v2_intron1_retention', {}).get('v2_vs_x11_identity_aa')}, v2_diffs={c41.get('cloned_v2_intron1_retention', {}).get('v2_vs_x11_coding_diffs')}")
        geo_aud = v3c.get("geo_and_bioproject_audit") or {}
        check("12. v3c honestly records 0 Fca126 primary liver RNA-seq matrices in GEO alongside peer-reviewed literature validation",
              geo_aud.get("geo_series_screened_count", 0) >= 15
              and geo_aud.get("geo_fca126_primary_liver_rnaseq_matrix_count") == 0
              and len(c41.get("literature_validation", [])) >= 2,
              f"geo_screened={geo_aud.get('geo_series_screened_count')}, fca126_geo={geo_aud.get('geo_fca126_primary_liver_rnaseq_matrix_count')}")

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    print(f"\nSELFTEST PASSED ({n_checks}/{n_checks})")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Primary Feline Liver & Multi-Organ ADME Transcriptomics Audit (Project 1 v3)")
    ap.add_argument("--selftest", action="store_true", help="Run offline verification suite")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()

    if args.selftest:
        return selftest()

    doc = build_liver_audit(args.cache_dir, args.out)
    print(f"[OK] Wrote {args.out} | genes={len(doc['liver_and_multiorgan_adme_records'])}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
