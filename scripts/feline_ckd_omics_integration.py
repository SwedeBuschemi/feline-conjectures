#!/usr/bin/env python3
"""
Spontaneous Feline CKD Multi-Omics Transporter/ADME Parameterization & Drug Co-Triage (Project 1 v2a).

Integrates three empirical feline chronic kidney disease (CKD) multi-omics resources:
  1. Summers et al. (Dec 2025, Commun Biol 8:1794, DOI 10.1038/s42003-025-09164-8,
     PMID 41390888, GEO GSE303653) `42003_2025_9164_MOESM3_ESM.xlsx` (6 sheets:
     significant serum metabolites, untargeted serum metabolomics [n=35 cats],
     renal cortex TMM log2-CPM RNA-seq [n=21], renal medulla TMM log2-CPM RNA-seq [n=18],
     renal cortex TMT6plex proteomics [n=23], renal medulla TMT6plex proteomics [n=19]).
  2. GEO `GSE303653_select1104.tsv.gz` raw htseq gene-count matrix (35,693 features x
     40 cortical/medullary libraries) to verify silent/unexpressed orthologs (`SLC22A8`/OAT3,
     `SLC47A1`/MATE1, `UGT1A6`, `AOX2`) vs LOC-annotated paralogs (`LOC101084495` = `SLC47A2`/MATE2,
     `LOC101088902` = `SULT1A1`, `LOC101099779` = `UGT3A1`).
  3. Li, ... Summers et al. (Dec 2024, Aging 16:13588-13607, PMC11723653, PMID 39729035)
     targeted isotope-dilution LC-MS/MS uremic toxin cohorts (n=41 colony + n=30 client-owned
     cats) explaining why >90%-albumin-bound indoxyl sulfate and p-cresol sulfate are >3x
     elevated by targeted LC-MS/MS despite attenuated signal in untargeted methanol crash.

Key scientific deliverables
---------------------------
1. Empirical mRNA + protein fold-changes across 40 feline renal transporters and ADME enzymes,
   exposing:
   - Complete functional silence of feline renal `SLC22A8` (OAT3; median raw count 19.0 cortex /
     2.0 medulla vs `SLC22A6`/OAT1 27,040.5 cortex), creating a single-transporter basolateral
     organic anion bottleneck.
   - Inverted mammalian apical cation transporter architecture: `SLC47A1` (MATE1) is silent
     (median count 4.0) whereas `LOC101084495` (`SLC47A2`/MATE2) is strongly expressed (542.81 CPM
     cortex), inverting rodent (`Mate1`-only) renal cation secretion models.
   - Spatiotemporal medulla-first mRNA collapse (IRIS Stage 1/2 medullary `OAT1` 0.0256x,
     `SGLT2` 0.0562x, `MATE2` 0.0540x) vs cortical protein buffering (`OAT1` protein 0.7966x in
     Stage 1/2, 0.5784x in Stage 3/4).
   - Charge-selective divergence in Stage 3/4 cortical proteomics: anionic `SLC22A6` (OAT1)
     declines (0.5784x; mRNA 0.2819x, p=0.0229) while cationic `SLC22A2` (OCT2) protein rises
     significantly to 1.4760x (p=0.0317), and phenol sulfotransferase `LOC101088902` (`SULT1A1`)
     surges 2.5292x in cortex mRNA (p=1.1e-5) and 1.6261x in cortex protein (p=0.0117).
2. Honest retrospective audit of v1a `feline_ckd_pbpk.py` heuristic scalars + charge-selective
   omics-parameterized PBPK re-simulations (anionic furosemide & enrofloxacin vs cationic
   famotidine-like OCT2/MATE2 probe, plus velagliflozin `SLC5A2` PD target-loss projection).
3. Co-triage of 38 spontaneous feline CKD disease pathways paired with 16 candidate repurposing
   small molecules screened through `FelinePharmacologyEngine` to separate feline-safe mechanism
   matches from human-active / feline-toxic conjugation traps.

Usage:
    python scripts/feline_ckd_omics_integration.py --selftest
    python scripts/feline_ckd_omics_integration.py --cache-dir <dir> --out <json_path>
"""
from __future__ import annotations

import argparse
import csv
import dataclasses
import gzip
import json
import math
import statistics
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from feline_ckd_pbpk import (
    CKDDrugParams,
    CKD_ENROFLOXACIN,
    CKD_FUROSEMIDE,
    RENAL_STATE_MAP,
    RENAL_STATES,
    simulate_ckd_pbpk,
)
from feline_metabolic_classifier import (
    parse_smiles,
)
from feline_pbpk_scaffold import DrugPBPKParams
from feline_pharmacology_cli import FelinePharmacologyEngine

BASE = SCRIPT_DIR.parent
DEFAULT_OUT = BASE / "data" / "feline-ckd-omics-transporter-atlas.json"

# Curated catalog of 40 renal transporters & ADME enzymes with LOC mappings in Felis_catus_9.0 / Fca126
RENAL_TRANSPORTER_ADME_PANEL: list[tuple[str, str, str, str]] = [
    # (feature_symbol_in_gse, canonical_gene, protein_alias, functional_role)
    ("SLC22A6", "SLC22A6", "OAT1", "Basolateral proximal-tubule organic anion uptake (primary feline anion uptake)"),
    ("SLC22A8", "SLC22A8", "OAT3", "Basolateral organic anion uptake in human/dog — functionally SILENT in feline kidney"),
    ("SLC22A11", "SLC22A11", "OAT4", "Apical proximal-tubule organic anion / urate / sulfate bidirectional exchanger"),
    ("SLC22A12", "SLC22A12", "URAT1", "Apical proximal-tubule urate / organic anion reabsorptive exchanger"),
    ("SLC22A13", "SLC22A13", "OAT10", "Apical nicotinate / urate / organic anion transporter"),
    ("SLC22A7", "SLC22A7", "OAT2", "Basolateral cyclic nucleotide / organic anion transporter (trace in feline kidney)"),
    ("SLC22A1", "SLC22A1", "OCT1", "Basolateral organic cation uptake transporter 1"),
    ("SLC22A2", "SLC22A2", "OCT2", "Basolateral proximal-tubule organic cation uptake transporter 2"),
    ("SLC22A3", "SLC22A3", "OCT3", "Extraneuronal / interstitial organic cation transporter 3"),
    ("LOC101095395", "SLC22A4", "OCTN1", "Apical ergothioneine / zwitterion / gabapentinoid transporter"),
    ("LOC101084417", "SLC22A5", "OCTN2", "Apical high-affinity carnitine / cation reabsorptive transporter"),
    ("SLC47A1", "SLC47A1", "MATE1", "Apical H+/organic cation antiporter 1 — SILENT in feline kidney"),
    ("LOC101084495", "SLC47A2", "MATE2", "Apical H+/organic cation antiporter 2 — DOMINANT feline apical cation extruder"),
    ("SLCO4C1", "SLCO4C1", "OATP4C1", "Basolateral digoxin / uremic-toxin uptake transporter"),
    ("SLCO2A1", "SLCO2A1", "OATP2A1", "Prostaglandin / eicosanoid organic anion transporter"),
    ("SLCO2B1", "SLCO2B1", "OATP2B1", "pH-sensitive organic anion uptake transporter"),
    ("ABCB1", "ABCB1", "P-gp / MDR1", "Apical ATP-dependent xenobiotic efflux pump"),
    ("ABCC2", "ABCC2", "MRP2", "Apical ATP-dependent glucuronide / sulfate / PBUT efflux pump"),
    ("ABCC4", "ABCC4", "MRP4", "Apical ATP-dependent cyclic nucleotide / diuretic / antiviral efflux pump"),
    ("ABCG2", "ABCG2", "BCRP", "Apical efflux pump (carries feline-specific fluoroquinolone transport defect)"),
    ("SLC5A2", "SLC5A2", "SGLT2", "Early proximal-tubule S1/S2 Na+/glucose cotransporter 2 (velagliflozin target)"),
    ("SLC5A1", "SLC5A1", "SGLT1", "Late proximal-tubule S3 Na+/glucose cotransporter 1"),
    ("SLC12A1", "SLC12A1", "NKCC2", "Thick ascending limb Na+-K+-2Cl- cotransporter (furosemide luminal PD target)"),
    ("SLC12A3", "SLC12A3", "NCC", "Distal convoluted tubule Na+-Cl- cotransporter"),
    ("SLC15A2", "SLC15A2", "PEPT2", "Apical proton-coupled oligopeptide / beta-lactam reabsorptive transporter"),
    ("LOC101088902", "SULT1A1", "SULT1A1", "Cytosolic phenol sulfotransferase 1A1 (upregulated in feline CKD)"),
    ("SULT1B1", "SULT1B1", "SULT1B1", "Cytosolic thyroid/phenol sulfotransferase 1B1"),
    ("PAPSS1", "PAPSS1", "PAPSS1", "Bifunctional 3'-phosphoadenosine 5'-phosphosulfate (PAPS) synthase 1"),
    ("PAPSS2", "PAPSS2", "PAPSS2", "Bifunctional PAPS synthase 2 (major renal/hepatic isoform)"),
    ("GLYAT", "GLYAT", "GLYAT", "Mitochondrial glycine N-acyltransferase"),
    ("LOC101098257", "GLYATL1-like", "Gly-phenylacetyl-T", "Mitochondrial glycine N-phenylacetyltransferase-like"),
    ("ACSM3", "ACSM3", "ACSM3", "Mitochondrial medium-chain acyl-CoA synthetase 3 (C4-C6 preference)"),
    ("ACSM5", "ACSM5", "ACSM5", "Mitochondrial medium-chain acyl-CoA synthetase 5"),
    ("LOC101099779", "UGT3A1", "UGT3A1", "UDP-N-acetylglucosaminyltransferase 3A1 (uses UDP-GlcNAc, not UDP-GlcUA)"),
    ("CES1", "CES1", "CES1", "Carboxylesterase 1 (ester prodrug activation, e.g. telmisartan/benazepril)"),
    ("CES2", "CES2", "CES2", "Carboxylesterase 2"),
    ("CES5A", "CES5A", "Cauxin", "Feline urinary carboxylesterase 5A (felinine biosynthesis; ultra-high renal expression)"),
    ("DPYD", "DPYD", "DPD", "Dihydropyrimidine dehydrogenase (rate-limiting 5-FU / uracil catabolism)"),
    ("DPYS", "DPYS", "DHP", "Dihydropyrimidinase (step 2 pyrimidine ring cleavage)"),
    ("UPB1", "UPB1", "BUP-1", "Beta-ureidopropionase (hydrolyses 4-ureidobutyrate / N-carbamyl-beta-alanine)"),
]

CKD_DISEASE_TARGETS: list[tuple[str, str, str]] = [
    ("KL", "Klotho", "Mineral/FGF23 co-receptor & anti-fibrotic renoprotective factor"),
    ("FGFR1", "FGFR1", "Fibroblast growth factor receptor 1"),
    ("HAVCR1", "KIM-1", "Proximal-tubule injury biomarker"),
    ("CD5L", "AIM / fAIM", "Apoptosis inhibitor of macrophage (tubular debris clearance)"),
    ("MMP7", "Matrilysin (MMP7)", "Wnt/beta-catenin-driven profibrotic metalloproteinase"),
    ("COL1A1", "Collagen I alpha-1", "Tubulointerstitial extracellular matrix fibrosis"),
    ("LOX", "Lysyl oxidase", "Collagen cross-linking fibrotic enzyme"),
    ("TGFB1", "TGF-beta-1", "Master profibrotic cytokine"),
    ("FN1", "Fibronectin 1", "Extracellular matrix scaffold"),
    ("LGALS3", "Galectin-3", "Macrophage profibrotic lectin"),
    ("ACTA2", "alpha-SMA", "Myofibroblast activation marker"),
    ("IL11", "Interleukin-11", "Autocrine ERK/STAT3 tubular senescence & fibrosis driver"),
    ("IL16", "Interleukin-16", "CD4+ immune chemoattractant"),
    ("NLRP3", "NLRP3 inflammasome", "Tubulointerstitial pyroptotic/IL-1beta sensor"),
    ("NFKB1", "NF-kappaB p50", "Proinflammatory transcription factor"),
    ("NFKB2", "NF-kappaB p52", "Non-canonical NF-kappaB proinflammatory factor"),
    ("STAT3", "STAT3", "JAK/STAT profibrotic & inflammatory transcriptional hub"),
    ("JAK2", "JAK2", "Janus kinase 2"),
    ("EDN1", "Endothelin-1", "Renal vasoconstrictor & podocyte/tubular profibrotic peptide"),
    ("EDNRA", "Endothelin receptor A", "Vasoconstrictive/profibrotic ET-A receptor (atrasentan/bosentan target)"),
    ("AGTR1", "AT1 receptor", "Angiotensin II type-1 receptor (telmisartan target)"),
    ("ACE", "ACE", "Angiotensin-converting enzyme (benazepril target)"),
    ("ACE2", "ACE2", "Counter-regulatory Ang-(1-7) carboxypeptidase"),
    ("PPARA", "PPAR-alpha", "Master regulator of proximal-tubule fatty acid oxidation"),
    ("PPARGC1A", "PGC-1alpha", "Mitochondrial biogenesis coactivator"),
    ("ACOX3", "Acyl-CoA oxidase 3", "Peroxisomal branched/very-long-chain fatty acid beta-oxidation"),
    ("PINK1", "PINK1", "Mitochondrial quality-control kinase (mitophagy)"),
    ("PRKN", "Parkin", "E3 ubiquitin ligase for mitophagy"),
    ("GLS", "Glutaminase", "Renal ammoniagenesis & acid-base homeostasis"),
    ("GPT2", "Mitochondrial ALT2", "Mitochondrial glutamine-pyruvate transaminase"),
    ("G6PC1", "Glucose-6-phosphatase", "Proximal-tubule gluconeogenesis"),
    ("FBP1", "Fructose-1,6-bisphosphatase 1", "Proximal-tubule gluconeogenesis"),
    ("GPX3", "Glutathione peroxidase 3", "Kidney-secreted extracellular antioxidant"),
    ("GPX4", "Glutathione peroxidase 4", "Anti-ferroptotic phospholipid hydroperoxidase"),
    ("GSS", "Glutathione synthetase", "Glutathione biosynthesis"),
    ("HIF1A", "HIF-1alpha", "Chronic tubular hypoxia response factor"),
    ("EGLN1", "PHD2 (EGLN1)", "HIF prolyl hydroxylase 2 (roxadustat/molidustat target)"),
    ("VEGFA", "VEGF-A", "Peritubular capillary trophic factor"),
]

# IUPAC Hill-formula-verified SMILES for all 16 CKD pathway co-triage compounds:
COTRIAGE_COMPOUNDS: list[dict] = [
    {
        "id": "telmisartan",
        "name": "Telmisartan",
        "smiles": "CCCc1nc2c(C)cc(c3nc4ccccc4n3C)cc2n1Cc5ccc(c6ccccc6C(=O)O)cc5",
        "formula": "C33H30N4O2",
        "target_genes": ["AGTR1", "TGFB1"],
        "omics_rationale": "Counteracts RAAS-driven proteinuria & TGFB1 (2.41x)/COL1A1 (8.64x) fibrosis; cleared hepatobiliarily without OAT1 dependence.",
        "dose_mg_kg": 1.0,
        "curation_notes": "Licensed feline CKD antiproteinuric (Semintra); uses feline-competent non-UGT1A6 acyl-glucuronidation + biliary efflux.",
    },
    {
        "id": "dapagliflozin",
        "name": "Dapagliflozin (SGLT2i class probe)",
        "smiles": "CCOc1ccc(Cc2cc(C3OC(CO)C(O)C(O)C3O)ccc2Cl)cc1",
        "formula": "C21H25ClO6",
        "target_genes": ["SLC5A2"],
        "omics_rationale": "Relieves single-nephron hyperfiltration while cortical SGLT2 protein remains 69% in IRIS 1/2, before dropping to 47% (mRNA 21%) in IRIS 3/4.",
        "dose_mg_kg": 1.0,
        "curation_notes": "C-aryl glucoside SGLT2i class (cf. feline-licensed velagliflozin/bexagliflozin); non-planar sugar OHs avoid UGT1A6 trap, but late-stage CKD ketosis/euglycemic DKA & SGLT2 loss limit use to early/non-azotemic disease.",
    },
    {
        "id": "atrasentan",
        "name": "Atrasentan (selective EDNRA antagonist)",
        "smiles": "CCCCN(CCCC)C(=O)CN1CC(C(C1c2ccc(OC)cc2)C(=O)O)c3ccc4OCOc4c3",
        "formula": "C29H38N2O6",
        "target_genes": ["EDN1", "EDNRA"],
        "omics_rationale": "Directly targets the 2.83x cortical / 2.54x medullary EDN1 and 2.69x cortical EDNRA upregulation in spontaneous feline CKD.",
        "dose_mg_kg": 0.25,
        "curation_notes": "FDA-approved human IgAN/CKD antiproteinuric (2025); cleared via CYP3A oxidation + OATP/aliphatic glucuronidation — note steric aliphatic COOH requires feline microsome acyl-glucuronidation check before translation.",
    },
    {
        "id": "bosentan",
        "name": "Bosentan (non-carboxylate CYP3A-cleared EDNRA/B antagonist)",
        "smiles": "COc1ccccc1Oc2c(NS(=O)(=O)c3ccc(cc3)C(C)(C)C)nc(nc2OCCO)c4ncccn4",
        "formula": "C27H29N5O6S",
        "target_genes": ["EDN1", "EDNRA"],
        "omics_rationale": "Targets feline CKD EDN1/EDNRA axis without any phenolic OH or carboxylic acid acyl-glucuronidation liability (pure CYP2C9/CYP3A4 hydroxylation + biliary excretion).",
        "dose_mg_kg": 2.0,
        "curation_notes": "Eliminates carboxylate UGT2B31 risk present in atrasentan; requires feline hepatic BSEP/ABCB11 bile-salt inhibition monitoring.",
    },
    {
        "id": "pentoxifylline",
        "name": "Pentoxifylline (anti-TNF / anti-fibrotic xanthine)",
        "smiles": "CC(=O)CCCCn1c(=O)c2c(ncn2C)n(C)c1=O",
        "formula": "C13H18N4O3",
        "target_genes": ["NFKB1", "NFKB2", "TGFB1", "IL11"],
        "omics_rationale": "Targets cortical/medullary NFKB1 (1.76x protein), NFKB2 (1.75x mRNA), and TGFB1 (2.41x mRNA) via erythrocyte/ketone reductase + CYP1A2 without UGT dependence.",
        "dose_mg_kg": 10.0,
        "curation_notes": "Used extra-label in cats (FIP/vasculitis); renal excretion of polar carboxy-metabolites warrants dose extension in IRIS Stage 3-4.",
    },
    {
        "id": "ruxolitinib",
        "name": "Ruxolitinib (JAK1/JAK2-STAT3 inhibitor)",
        "smiles": "N#CCC(C1CCCC1)n2cc(cn2)c3ncnc4[nH]ccc34",
        "formula": "C17H18N6",
        "target_genes": ["JAK1", "JAK2", "STAT3", "IL11"],
        "omics_rationale": "Targets concordant STAT3 (1.97x CxRNA, 1.63x MdProt), JAK2 (1.52x CxRNA), and IL11 (6.16x CxRNA) activation via CYP3A4 oxidation.",
        "dose_mg_kg": 0.5,
        "curation_notes": "Clean of UGT1A6/UGT2B31/NAT2 alerts (cf. canine oclacitinib used extra-label in cats); immunosuppressive myelosuppression is PD-limiting in anemic CKD cats.",
    },
    {
        "id": "roxadustat",
        "name": "Roxadustat (HIF-PHD / EGLN1 inhibitor for CKD anemia)",
        "smiles": "Cc1nc(C(=O)NCC(=O)O)c(O)c2ccc(Oc3ccccc3)cc12",
        "formula": "C19H16N2O5",
        "target_genes": ["EGLN1", "EPAS1"],
        "omics_rationale": "Addresses non-regenerative feline CKD anemia (molidustat/Varenzin-CA1 class), BUT roxadustat carries a phenolic heteroaromatic OH + glycine-conjugate side chain.",
        "dose_mg_kg": 2.0,
        "curation_notes": "Illustrates why pyrazolone-based molidustat (licensed for cats) is preferable to 4-hydroxy-isoquinoline roxadustat (human CYP2C8 + UGT1A9 O-glucuronide substrate).",
    },
    {
        "id": "molidustat",
        "name": "Molidustat (FDA-approved feline CKD anemia HIF-PHD inhibitor)",
        "smiles": "O=c1c(n4ccnn4)c[nH]n1c2cc(ncn2)N3CCOCC3",
        "formula": "C13H14N8O2",
        "target_genes": ["EGLN1", "EPAS1"],
        "omics_rationale": "FDA conditionally approved for non-regenerative anemia in cats with CKD (Varenzin-CA1); non-phenolic, non-carboxylate scaffold.",
        "dose_mg_kg": 5.0,
        "curation_notes": "Human clearance involves N-glucuronidation (non-UGT1A6), and cats tolerate 5 mg/kg PO q24h up to 28 days (Varenzin-CA1); zero planar phenol or acyl-COOH alerts, with CKD renal clearance monitoring advised.",
    },
    {
        "id": "nicotinamide",
        "name": "Nicotinamide (NAD+ salvage / hyperphosphatemia modulator)",
        "smiles": "NC(=O)c1cccnc1",
        "formula": "C6H6N2O",
        "target_genes": ["PPARGC1A", "GLS", "LOC101094108"],
        "omics_rationale": "Replenishes renal NAD+ deficit, BUT Summers 2025 S1 reveals serum N1-methyl-2-pyridone-5-carboxamide (2PY) already accumulates 6.94x in feline CKD3/4!",
        "dose_mg_kg": 15.0,
        "curation_notes": "Clean of UGT/NAT alerts, yet omics metabolomics exposes a critical uremic-catabolite trap: 2PY is a known uremic toxin at high doses in late CKD.",
    },
    {
        "id": "levocarnitine",
        "name": "L-Carnitine (mitochondrial acyl-group buffer)",
        "smiles": "C[N+](C)(C)CC(O)CC(=O)[O-]",
        "formula": "C7H15NO3",
        "target_genes": ["CPT1A", "LOC101084417"],
        "omics_rationale": "Summers 2025 S1 top hits are dicarboxylic acylcarnitines (adipoylcarnitine 22.55x, suberoylcarnitine 11.37x) from stalled FAO; OCTN2 (LOC101084417) is preserved (1.34x CxRNA), but gut carnitine generates TMAO!",
        "dose_mg_kg": 50.0,
        "curation_notes": "Metabolically safe in cats (hepatic lipidosis adjunct), though oral unabsorbed carnitine feeds gut microbial TMAO (>2-3x elevated in feline CKD, Li & Summers 2024).",
    },
    {
        "id": "fenofibric_acid",
        "name": "Fenofibric acid (active metabolite of Fenofibrate; PPARA agonist)",
        "smiles": "CC(C)(Oc1ccc(cc1)C(=O)c2ccc(Cl)cc2)C(=O)O",
        "formula": "C17H15ClO4",
        "target_genes": ["PPARA", "ACOX3", "CPT1A"],
        "omics_rationale": "Strongest transcriptomic target rationale in feline CKD (PPARA 0.22x MdRNA / 0.38x CxRNA; ACOX3 0.39x), YET structurally a classic feline UGT2B31 acyl-glucuronidation trap!",
        "dose_mg_kg": 5.0,
        "curation_notes": "CRITICAL NEGATIVE REPURPOSING TRAP: fibrate aryloxy-isobutyric acids rely heavily on UGT2B7/UGT2B31 acyl-glucuronidation + renal excretion, risking severe feline myotoxicity/accumulation.",
    },
    {
        "id": "gemfibrozil",
        "name": "Gemfibrozil (PPARA agonist)",
        "smiles": "Cc1ccc(C)c(OCCCC(C)(C)C(=O)O)c1",
        "formula": "C15H22O3",
        "target_genes": ["PPARA", "ACOX3"],
        "omics_rationale": "Targets PPARA/FAO collapse in feline CKD, but cleared via UGT2B7 acyl-glucuronidation (forming reactive CYP2C8-inactivating acyl-glucuronide).",
        "dose_mg_kg": 10.0,
        "curation_notes": "Feline UGT2B31 deficiency + CKD GFR loss creates dual accumulation risk despite occasional historical extra-label hyperlipidemia use.",
    },
    {
        "id": "urolithin_a",
        "name": "Urolithin A (PINK1/Parkin mitophagy activator)",
        "smiles": "Oc1ccc2c3ccc(O)cc3oc(=O)c2c1",
        "formula": "C13H8O4",
        "target_genes": ["PINK1", "PRKN"],
        "omics_rationale": "Directly targets feline CKD PINK1 (0.48x) and PRKN (0.52x) mitophagy deficit (Summers 2025 Suppl Fig 6), YET is a planar diphenol 100% reliant on UGT1A/SULT clearance!",
        "dose_mg_kg": 5.0,
        "curation_notes": "CLASSIC LONGEVITY-TO-CAT METABOLIC TRAP: zero feline UGT1A6 planar phenol capacity + saturable PAPS sulfation makes human mg/kg dosing hazardous without feline PK microdosing.",
    },
    {
        "id": "resveratrol",
        "name": "Resveratrol (SIRT1 / PGC-1alpha / Nrf2 polyphenol)",
        "smiles": "Oc1ccc(C=Cc2cc(O)cc(O)c2)cc1",
        "formula": "C14H12O3",
        "target_genes": ["PPARGC1A", "GPX3", "GPX4"],
        "omics_rationale": "Targets PGC-1alpha (0.40x) and GPX3 (0.55x protein) loss, but planar triphenol structure triggers severe feline UGT1A6 deficiency + PAPS depletion.",
        "dose_mg_kg": 10.0,
        "curation_notes": "High-risk feline phenolic conjugation trap.",
    },
    {
        "id": "silybin",
        "name": "Silybin (flavonolignan antioxidant / anti-fibrotic)",
        "smiles": "COc1cc(C2Oc3cc(C4Oc5cc(O)cc(O)c5C(=O)C4O)ccc3OC2CO)ccc1O",
        "formula": "C25H22O10",
        "target_genes": ["TGFB1", "GPX3", "GSS"],
        "omics_rationale": "Targets renal oxidative stress (ophthalmate 7.07x, GSSG 2.42x), but polyphenolic flavonolignan triggers UGT1A6 alert (mitigated in practice by poor oral F and biliary efflux).",
        "dose_mg_kg": 5.0,
        "curation_notes": "Used clinically in feline hepatopathy at low-bioavailability phytosome doses; systemic IV/high-F formulations would hit feline UGT1A6 ceiling.",
    },
    {
        "id": "alpha_lipoic_acid",
        "name": "Alpha-lipoic acid (mitochondrial dithiolane antioxidant)",
        "smiles": "OC(=O)CCCCC1CCSS1",
        "formula": "C8H14O2S2",
        "target_genes": ["DLD", "GPX4", "GSS"],
        "omics_rationale": "Targets renal glutathione/redox depletion (ophthalmate 7.07x, DLD 0.69x MdProt), YET is 10x more toxic in cats (~30 mg/kg) than humans/dogs (Hill et al. 2004)!",
        "dose_mg_kg": 30.0,
        "curation_notes": "CONTRAINDICATED IN CATS: acute hepatocellular necrosis & neurotoxicity at 30 mg/kg; feline genome lacks mitochondrial xenobiotic ACSM1/ACSM2A/ACSM2B medium-chain CoA ligases.",
    },
]


def load_xlsx_sheet_all(zf: zipfile.ZipFile, shared: list[str], target: str) -> list[list[str]]:
    """Pure-Python OpenXML worksheet parser (zero external openpyxl dependency)."""
    rows: list[list[str]] = []
    for _, elem in ET.iterparse(zf.open(target), events=("end",)):
        if elem.tag.endswith("}row"):
            row_dict: dict[int, str] = {}
            max_col = 0
            for c in elem:
                if not c.tag.endswith("}c"):
                    continue
                ref = c.attrib.get("r", "A1")
                col_letters = "".join(ch for ch in ref if ch.isalpha())
                col_idx = 0
                for ch in col_letters:
                    col_idx = col_idx * 26 + (ord(ch) - ord("A") + 1)
                max_col = max(max_col, col_idx)
                t = c.attrib.get("t", "")
                v_el = c.find("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}v")
                val = ""
                if v_el is not None and v_el.text is not None:
                    val = shared[int(v_el.text)] if t == "s" else v_el.text
                else:
                    is_el = c.find("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}is")
                    if is_el is not None:
                        val = "".join(
                            x.text or ""
                            for x in is_el.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")
                        )
                row_dict[col_idx] = val
            rows.append([row_dict.get(i, "") for i in range(1, max_col + 1)])
            elem.clear()
    return rows


def benjamini_hochberg(pvals: list[float]) -> list[float]:
    """Standard Benjamini-Hochberg FDR adjustment preserving input order."""
    m = len(pvals)
    if m == 0:
        return []
    indexed = sorted(enumerate(pvals), key=lambda x: x[1])
    fdr = [1.0] * m
    prev = 1.0
    for rank_rev in range(m - 1, -1, -1):
        orig_idx, p = indexed[rank_rev]
        rank = rank_rev + 1
        q = min(prev, p * m / rank)
        fdr[orig_idx] = q
        prev = q
    return fdr


def summarize_log2_groups(groups: list[str], values: list[float], is_cpm_log2: bool) -> dict | None:
    """Compute group means, linear fold-changes, and Welch two-sample t-test p-values."""
    ctrl = [v for g, v in zip(groups, values) if g == "Control" and not math.isnan(v)]
    ckd12 = [v for g, v in zip(groups, values) if g == "CKD1/2" and not math.isnan(v)]
    ckd34 = [v for g, v in zip(groups, values) if g == "CKD3/4" and not math.isnan(v)]
    if len(ctrl) < 2 or len(ckd12) < 2 or len(ckd34) < 2:
        return None
    mc = statistics.mean(ctrl)
    m12 = statistics.mean(ckd12)
    m34 = statistics.mean(ckd34)
    lfc12 = m12 - mc
    lfc34 = m34 - mc
    p12 = float(stats.ttest_ind(ckd12, ctrl, equal_var=False).pvalue)
    p34 = float(stats.ttest_ind(ckd34, ctrl, equal_var=False).pvalue)
    out = {
        "n_ctrl": len(ctrl),
        "n_ckd12": len(ckd12),
        "n_ckd34": len(ckd34),
        "log2_mean_ctrl": round(mc, 4),
        "log2_mean_ckd12": round(m12, 4),
        "log2_mean_ckd34": round(m34, 4),
        "log2_fc_ckd12_vs_ctrl": round(lfc12, 4),
        "log2_fc_ckd34_vs_ctrl": round(lfc34, 4),
        "fold_change_ckd12_vs_ctrl": round(2.0 ** lfc12, 4),
        "fold_change_ckd34_vs_ctrl": round(2.0 ** lfc34, 4),
        "welch_p_ckd12_vs_ctrl": round(p12, 6),
        "welch_p_ckd34_vs_ctrl": round(p34, 6),
    }
    if is_cpm_log2:
        out["linear_cpm_geom_mean_ctrl"] = round(2.0 ** mc, 2)
    return out


def run_charge_selective_pbpk_comparison(
    empirical_scalars: dict[str, dict[str, float]],
) -> dict:
    """
    Compare v1a heuristic `oat_secretion_fraction` against empirical Summers 2025
    omics-parameterized tubular secretion across anionic vs cationic secreted drugs.
    """
    # 1. Furosemide (2.0 mg/kg PO): organic anion secreted by OAT1 -> luminal NKCC2 target
    furosemide = CKD_FUROSEMIDE
    # 2. Enrofloxacin (5.0 mg/kg PO): retina-liable fluoroquinolone with mixed GFR + OAT secretion
    enrofloxacin = CKD_ENROFLOXACIN
    # 3. Famotidine-like feline cationic H2-blocker probe (0.5 mg/kg PO):
    #    Hydrophilic organic cation secreted via basolateral OCT2 (SLC22A2) + apical MATE2 (LOC101084495)
    famotidine_probe = CKDDrugParams(
        base=DrugPBPKParams(
            name="Famotidine (OCT2/MATE2 cationic secretion probe)",
            mw=337.45,
            logd_74=-0.64,
            fu_plasma=0.80,
            kp_rbc_plasma=0.85,
            fa=0.42,
            ka_h=1.10,
            f_renal_reabs=0.05,
            clint_mic_cyp_uL_min_mg=1.8,
            clint_mic_ugt1a6_uL_min_mg=0.0,
            clint_mic_ugt2b_uL_min_mg=0.0,
            clint_glycine_L_h_kg=0.0,
            kp_scale=1.35,
        ),
        cl_tubular_sec_L_h_kg=0.28,
        uremic_albumin_displacement_alpha=0.0,
        clinical_context=(
            "Routine feline acid suppressant eliminated ~70% unchanged in urine via glomerular "
            "filtration + active proximal-tubule OCT2/MATE2 secretion."
        ),
    )

    state_ids = ["healthy_young_cat", "iris_stage2_ckd", "iris_stage3_ckd"]
    stage_to_omics_key = {
        "healthy_young_cat": "ctrl",
        "iris_stage2_ckd": "ckd12",
        "iris_stage3_ckd": "ckd34",
    }

    regimes = {
        "v1a_heuristic_uniform": lambda st_id, charge: RENAL_STATE_MAP[st_id].oat_secretion_fraction,
        "v2_omics_cortex_mrna_oat1": lambda st_id, charge: empirical_scalars["oat1_cortex_mrna"][stage_to_omics_key[st_id]],
        "v2_omics_medulla_mrna_oat1": lambda st_id, charge: empirical_scalars["oat1_medulla_mrna"][stage_to_omics_key[st_id]],
        "v2_omics_cortex_protein_charge_specific": lambda st_id, charge: (
            empirical_scalars["oat1_cortex_protein"][stage_to_omics_key[st_id]]
            if charge == "anion"
            else empirical_scalars["oct2_mate2_cation_composite"][stage_to_omics_key[st_id]]
        ),
    }

    probes = [
        ("furosemide_anion", furosemide, 2.0, "anion"),
        ("enrofloxacin_anion", enrofloxacin, 5.0, "anion"),
        ("famotidine_cation", famotidine_probe, 0.5, "cation"),
    ]

    comparisons: dict[str, dict] = {}
    max_mb_err = 0.0
    for p_key, drug_cfg, dose, charge in probes:
        by_regime: dict[str, dict] = {}
        for reg_name, scale_fn in regimes.items():
            st_out: dict[str, dict] = {}
            for st_id in state_ids:
                base_st = RENAL_STATE_MAP[st_id]
                sec_frac = float(scale_fn(st_id, charge))
                mod_st = dataclasses.replace(base_st, oat_secretion_fraction=sec_frac)
                sim = simulate_ckd_pbpk(mod_st, drug_cfg, dose_mg_kg=dose, route="PO", t_end_h=72.0, n_points=721)
                max_mb_err = max(max_mb_err, float(sim["mass_balance_relative_error"]))
                st_out[st_id] = {
                    "secretion_scalar_applied": round(sec_frac, 4),
                    "auc_total_mg_h_L": sim["auc_0_inf_total_mg_h_L"],
                    "auc_unbound_mg_h_L": sim["auc_0_inf_unbound_mg_h_L"],
                    "t_half_h": sim["apparent_t_half_h"],
                    "fe_tubular_secretion": sim["fraction_dose_renal_secretion"],
                    "fe_glomerular_filtration": sim["fraction_dose_renal_filtration"],
                    "peak_tubular_secretion_rate_mg_h": sim["peak_tubular_secretion_rate_mg_h"],
                }
            h_aucu = st_out["healthy_young_cat"]["auc_unbound_mg_h_L"]
            st_out["stage3_vs_healthy_unbound_auc_ratio"] = round(
                st_out["iris_stage3_ckd"]["auc_unbound_mg_h_L"] / max(h_aucu, 1e-12), 3
            )
            st_out["stage2_vs_healthy_peak_tubular_secretion_ratio"] = round(
                st_out["iris_stage2_ckd"]["peak_tubular_secretion_rate_mg_h"]
                / max(st_out["healthy_young_cat"]["peak_tubular_secretion_rate_mg_h"], 1e-12),
                3,
            )
            by_regime[reg_name] = st_out
        comparisons[p_key] = {
            "drug_name": drug_cfg.base.name,
            "dose_mg_kg": dose,
            "ionic_secretion_class": charge,
            "regimes": by_regime,
        }

    # Velagliflozin / SGLT2i PD target-engagement index combining GFR delivery x residual SGLT2 protein
    sglt2_prot_12 = empirical_scalars["sglt2_cortex_protein"]["ckd12"]
    sglt2_prot_34 = empirical_scalars["sglt2_cortex_protein"]["ckd34"]
    sglt2_mrna_12 = empirical_scalars["sglt2_cortex_mrna"]["ckd12"]
    sglt2_mrna_34 = empirical_scalars["sglt2_cortex_mrna"]["ckd34"]
    gfr_h = RENAL_STATE_MAP["healthy_young_cat"].gfr_mL_min_kg
    gfr_2 = RENAL_STATE_MAP["iris_stage2_ckd"].gfr_mL_min_kg
    gfr_3 = RENAL_STATE_MAP["iris_stage3_ckd"].gfr_mL_min_kg

    sglt2_pd_projection = {
        "healthy_young_cat": {"gfr_ratio": 1.0, "sglt2_protein_ratio": 1.0, "filtered_glucose_sglt2_capacity_index": 1.0},
        "iris_stage1_2_ckd": {
            "gfr_ratio": round(gfr_2 / gfr_h, 3),
            "sglt2_cortex_mrna_ratio": round(sglt2_mrna_12, 3),
            "sglt2_cortex_protein_ratio": round(sglt2_prot_12, 3),
            "filtered_glucose_sglt2_capacity_index": round((gfr_2 / gfr_h) * sglt2_prot_12, 3),
        },
        "iris_stage3_4_ckd": {
            "gfr_ratio": round(gfr_3 / gfr_h, 3),
            "sglt2_cortex_mrna_ratio": round(sglt2_mrna_34, 3),
            "sglt2_cortex_protein_ratio": round(sglt2_prot_34, 3),
            "filtered_glucose_sglt2_capacity_index": round((gfr_3 / gfr_h) * sglt2_prot_34, 3),
        },
    }

    return {
        "max_mass_balance_rel_error": max_mb_err,
        "charge_selective_drug_comparisons": comparisons,
        "sglt2_pd_target_engagement_projection": sglt2_pd_projection,
    }


def has_fibrate_gem_dimethyl_carboxylic_acid(smiles: str) -> bool:
    """
    Detect alpha,alpha-gem-dimethylalkanoic carboxylic acids (R-C(CH3)2-C(=O)OH, e.g. fibrates
    such as fenofibric acid and gemfibrozil). Note: v0's `has_aryl_or_2arylprop_acid` checks
    Ar-COOH and 2-arylpropionic profen NSAIDs (Ar-CH(CH3)-COOH), missing oxygen- or alkyl-bridged
    quaternary gem-dimethyl fibrate acids that rely heavily on UGT2B7/UGT2B31 acyl-glucuronidation.
    """
    mol = parse_smiles(smiles)
    atoms = mol.atoms
    adj = mol.adj
    for c_idx, a in enumerate(atoms):
        if a.elem != "C" or a.is_aromatic:
            continue
        has_carbonyl_o = any(atoms[nb].elem == "O" and bo == 2.0 for nb, bo in adj[c_idx])
        has_hydroxyl_o = any(
            atoms[nb].elem == "O" and bo == 1.0 and (atoms[nb].total_h == 1 or atoms[nb].charge == -1)
            for nb, bo in adj[c_idx]
        )
        if not (has_carbonyl_o and has_hydroxyl_o):
            continue
        for nb, bo in adj[c_idx]:
            if bo == 1.0 and atoms[nb].elem == "C" and not atoms[nb].is_aromatic and atoms[nb].total_h == 0:
                methyl_count = sum(
                    1
                    for x, xbo in adj[nb]
                    if x != c_idx and xbo == 1.0 and atoms[x].elem == "C" and not atoms[x].is_aromatic and atoms[x].total_h == 3
                )
                if methyl_count >= 2:
                    return True
    return False


def screen_ckd_cotriage_compounds() -> list[dict]:
    """Screen all 16 CKD pathway candidates through Project 1's FelinePharmacologyEngine."""
    engine = FelinePharmacologyEngine()
    results = []
    for item in COTRIAGE_COMPOUNDS:
        triage = engine.score_smiles(
            smiles=item["smiles"],
            name=item["name"],
            expected_formula=item["formula"],
            dose_mg_kg=item["dose_mg_kg"],
            route="PO",
            ckd_stage="iris_stage3_ckd",
        )
        calc_formula = triage["hill_formula"]
        pbpk_s3 = triage.get("first_pass_pbpk_estimate", {})
        auc_ratio = pbpk_s3.get("unbound_auc_ratio_vs_healthy_cat")

        # Synthesize combined omics-target + feline-ADMET co-triage verdict
        flags = list(triage["predictions"]["triggered_pathway_flags"])
        is_fibrate_acid = has_fibrate_gem_dimethyl_carboxylic_acid(item["smiles"])
        if is_fibrate_acid and "UGT2B31_fibrate_gem_dimethyl_acyl_glucuronide_v2" not in flags:
            flags.append("UGT2B31_fibrate_gem_dimethyl_acyl_glucuronide_v2")
        tier = triage["predictions"]["risk_tier"]
        renal_flag = triage["predictions"]["likely_renal_clearance_ckd_adjust_flag"]
        if item["id"] == "alpha_lipoic_acid":
            cotriage_class = "CONTRAINDICATED_SPECIES_MITOCHONDRIAL_TOXIN"
        elif "HIGH_RISK" in tier or is_fibrate_acid:
            cotriage_class = "REJECT_OR_MICRODOSE_FELINE_CONJUGATION_TRAP"
        elif item["id"] == "dapagliflozin":
            cotriage_class = "EARLY_STAGE_CKD1_2_ONLY_LATE_SGLT2_LOSS"
        elif item["id"] == "nicotinamide":
            cotriage_class = "METABOLICALLY_CLEAN_BUT_MONITOR_2PY_UREMIC_CATABOLITE"
        elif renal_flag or (auc_ratio and auc_ratio >= 1.8):
            cotriage_class = "FAVORABLE_WITH_CKD_DOSE_ADJUSTMENT"
        else:
            cotriage_class = "FAVORABLE_FELINE_METABOLIC_AND_CKD_PROFILE"

        results.append({
            "id": item["id"],
            "name": item["name"],
            "smiles": item["smiles"],
            "formula": calc_formula,
            "mw": triage["molar_mass"],
            "est_logp": triage["descriptors"]["est_logp"],
            "est_tpsa": triage["descriptors"]["est_tpsa"],
            "target_genes": item["target_genes"],
            "omics_rationale": item["omics_rationale"],
            "feline_metabolic_risk_tier": tier,
            "v2_fibrate_gem_dimethyl_acid_extension_triggered": is_fibrate_acid,
            "ml_glucuronidation_prob": triage["predictions"]["ml_glucuronidation_prob"],
            "ml_all_pathway_prob": triage["predictions"]["ml_all_pathway_prob"],
            "triggered_feline_pathway_flags": flags,
            "likely_renal_clearance_ckd_adjust_flag": renal_flag,
            "est_stage3_ckd_vs_healthy_unbound_auc_ratio": auc_ratio,
            "applicability_domain_status": triage["applicability_domain"]["status"],
            "top_ground_truth_neighbor": triage["applicability_domain"]["nearest_ground_truth_compounds"][0],
            "integrated_cotriage_verdict": cotriage_class,
            "curation_notes": item["curation_notes"],
        })
    return results


def build_omics_atlas(cache_dir: Path, out_path: Path) -> dict:
    """Parse GSE303653 + MOESM3_ESM.xlsx + PMC11723653 and generate the complete v2-1 JSON atlas."""
    xlsx_path = cache_dir / "42003_2025_9164_MOESM3_ESM.xlsx"
    tsv_path = cache_dir / "GSE303653_select1104.tsv.gz"

    ns = {"main": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(xlsx_path, "r") as zf:
        shared = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall("main:si", ns):
                shared.append("".join(t.text or "" for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")))
        s1 = load_xlsx_sheet_all(zf, shared, "xl/worksheets/sheet1.xml")
        s2 = load_xlsx_sheet_all(zf, shared, "xl/worksheets/sheet2.xml")
        s3 = load_xlsx_sheet_all(zf, shared, "xl/worksheets/sheet3.xml")
        s4 = load_xlsx_sheet_all(zf, shared, "xl/worksheets/sheet4.xml")
        s5 = load_xlsx_sheet_all(zf, shared, "xl/worksheets/sheet5.xml")
        s6 = load_xlsx_sheet_all(zf, shared, "xl/worksheets/sheet6.xml")

    # Raw counts (40 samples: 22 cortex cols 0..21, 18 medulla cols 22..39)
    raw_counts: dict[str, list[int]] = {}
    with gzip.open(tsv_path, "rt", encoding="utf-8") as fh:
        rdr = csv.reader(fh)
        raw_hdr = next(rdr)
        n_cx_raw = sum(1 for h in raw_hdr[1:] if "Cortex" in h)
        assert n_cx_raw == 22, f"Expected 22 Cortex raw libraries, got {n_cx_raw}"
        for r in rdr:
            if r:
                raw_counts[r[0]] = [int(x) for x in r[1:]]

    # S3 / S4 RNA log2(CPM)
    cx_grps = s3[2][1:]
    cx_rna = {r[0]: [float(x) if x != "" else float("nan") for x in r[1:1 + len(cx_grps)]] for r in s3[6:] if r and r[0]}
    md_grps = s4[2][1:]
    md_rna = {r[0]: [float(x) if x != "" else float("nan") for x in r[1:1 + len(md_grps)]] for r in s4[6:] if r and r[0]}

    # S5 / S6 Proteomics
    def parse_prot(rows: list[list[str]]) -> tuple[list[str], dict[str, tuple[str, str, list[float]]]]:
        cats = rows[1][3:]
        grps = rows[2][3:]
        out_map: dict[str, tuple[str, str, list[float]]] = {}
        for r in rows[6:]:
            if len(r) >= 4:
                pname, gname, upid = r[0], r[1], r[2]
                key = gname if gname else upid
                vals = [float(r[i + 3]) if (i < len(r) - 3 and r[i + 3] != "") else float("nan") for i in range(len(cats))]
                if key not in out_map:
                    out_map[key] = (pname, upid, vals)
        return grps, out_map

    pcx_grps, pcx_prot = parse_prot(s5)
    pmd_grps, pmd_prot = parse_prot(s6)

    def profile_gene_set(items: list[tuple]) -> list[dict]:
        records = []
        for entry in items:
            if len(entry) == 4:
                feat_sym, canon_sym, alias, role = entry
            else:
                feat_sym, alias, role = entry
                canon_sym = feat_sym
            raw_vec = raw_counts.get(feat_sym)
            cx_raw_med = float(statistics.median(raw_vec[:22])) if raw_vec else None
            md_raw_med = float(statistics.median(raw_vec[22:])) if raw_vec else None

            rcx = summarize_log2_groups(cx_grps, cx_rna[feat_sym], True) if feat_sym in cx_rna else None
            rmd = summarize_log2_groups(md_grps, md_rna[feat_sym], True) if feat_sym in md_rna else None
            pcx_item = pcx_prot.get(feat_sym) or pcx_prot.get(canon_sym)
            pmd_item = pmd_prot.get(feat_sym) or pmd_prot.get(canon_sym)
            pcx = summarize_log2_groups(pcx_grps, pcx_item[2], False) if pcx_item else None
            pmd = summarize_log2_groups(pmd_grps, pmd_item[2], False) if pmd_item else None

            if rcx is None and rmd is None and (cx_raw_med is not None and cx_raw_med <= 25):
                expr_status = "FUNCTIONALLY_SILENT_BELOW_THRESHOLD"
            elif rcx is None and rmd is None and cx_raw_med is None:
                expr_status = "ABSENT_OR_UNANNOTATED_IN_MATRIX"
            else:
                expr_status = "EXPRESSED"

            records.append({
                "gse_feature_symbol": feat_sym,
                "canonical_gene": canon_sym,
                "protein_alias": alias,
                "functional_role": role,
                "expression_status": expr_status,
                "raw_htseq_median_counts": {
                    "cortex_n22": cx_raw_med,
                    "medulla_n18": md_raw_med,
                },
                "cortex_rna_log2cpm": rcx,
                "medulla_rna_log2cpm": rmd,
                "cortex_proteomics": (
                    {"uniprot_id": pcx_item[1], "protein_name": pcx_item[0], **pcx} if (pcx_item and pcx) else None
                ),
                "medulla_proteomics": (
                    {"uniprot_id": pmd_item[1], "protein_name": pmd_item[0], **pmd} if (pmd_item and pmd) else None
                ),
            })
        # Apply BH FDR across all expressed genes within this panel for transparency
        for mod_key in ("cortex_rna_log2cpm", "medulla_rna_log2cpm", "cortex_proteomics", "medulla_proteomics"):
            for p_col, q_col in (
                ("welch_p_ckd12_vs_ctrl", "panel_bh_fdr_ckd12"),
                ("welch_p_ckd34_vs_ctrl", "panel_bh_fdr_ckd34"),
            ):
                idxs = [i for i, r in enumerate(records) if r[mod_key] is not None]
                qs = benjamini_hochberg([records[i][mod_key][p_col] for i in idxs])
                for i, q in zip(idxs, qs):
                    records[i][mod_key][q_col] = round(q, 6)
        return records

    transporter_adme_records = profile_gene_set(RENAL_TRANSPORTER_ADME_PANEL)
    disease_target_records = profile_gene_set(CKD_DISEASE_TARGETS)

    # Extract S1 significant serum metabolites (top 30 + uremic/drug-pathway markers)
    s1_metabs = []
    for r in s1[2:]:
        if len(r) >= 7 and r[0]:
            s1_metabs.append({
                "chemical_name": r[0],
                "super_pathway": r[1],
                "sub_pathway": r[2],
                "anova_p": float(r[3]),
                "bh_fdr": float(r[4]),
                "fc_ckd12_vs_ctrl": round(float(r[5]), 3),
                "fc_ckd34_vs_ctrl": round(float(r[6]), 3),
            })
    s1_metabs.sort(key=lambda x: -x["fc_ckd34_vs_ctrl"])

    # Extract empirical transporter scalars for PBPK comparison
    by_canon = {r["canonical_gene"]: r for r in transporter_adme_records}
    oat1 = by_canon["SLC22A6"]
    oct2 = by_canon["SLC22A2"]
    mate2 = by_canon["SLC47A2"]
    sglt2 = by_canon["SLC5A2"]

    # For cationic tubular secretion (basolateral OCT2 protein x apical MATE2 mRNA harmonic/serial conductances):
    # Serial two-membrane transport conductance G_eff = 2 / (1/G_baso + 1/G_apical)
    def serial_conductance(g1: float, g2: float) -> float:
        return (2.0 * g1 * g2) / max(g1 + g2, 1e-9)

    oct2_p12 = oct2["cortex_proteomics"]["fold_change_ckd12_vs_ctrl"]
    oct2_p34 = oct2["cortex_proteomics"]["fold_change_ckd34_vs_ctrl"]
    mate2_m12 = mate2["cortex_rna_log2cpm"]["fold_change_ckd12_vs_ctrl"]
    mate2_m34 = mate2["cortex_rna_log2cpm"]["fold_change_ckd34_vs_ctrl"]

    empirical_scalars = {
        "v1a_heuristic_oat_fraction": {
            "ctrl": 1.0,
            "ckd12": RENAL_STATE_MAP["iris_stage2_ckd"].oat_secretion_fraction,
            "ckd34": RENAL_STATE_MAP["iris_stage3_ckd"].oat_secretion_fraction,
        },
        "oat1_cortex_mrna": {
            "ctrl": 1.0,
            "ckd12": oat1["cortex_rna_log2cpm"]["fold_change_ckd12_vs_ctrl"],
            "ckd34": oat1["cortex_rna_log2cpm"]["fold_change_ckd34_vs_ctrl"],
        },
        "oat1_medulla_mrna": {
            "ctrl": 1.0,
            "ckd12": oat1["medulla_rna_log2cpm"]["fold_change_ckd12_vs_ctrl"],
            "ckd34": oat1["medulla_rna_log2cpm"]["fold_change_ckd34_vs_ctrl"],
        },
        "oat1_cortex_protein": {
            "ctrl": 1.0,
            "ckd12": oat1["cortex_proteomics"]["fold_change_ckd12_vs_ctrl"],
            "ckd34": oat1["cortex_proteomics"]["fold_change_ckd34_vs_ctrl"],
        },
        "oct2_cortex_protein": {
            "ctrl": 1.0,
            "ckd12": oct2_p12,
            "ckd34": oct2_p34,
        },
        "mate2_cortex_mrna": {
            "ctrl": 1.0,
            "ckd12": mate2_m12,
            "ckd34": mate2_m34,
        },
        "oct2_mate2_cation_composite": {
            "ctrl": 1.0,
            "ckd12": round(serial_conductance(oct2_p12, mate2_m12), 4),
            "ckd34": round(serial_conductance(oct2_p34, mate2_m34), 4),
        },
        "sglt2_cortex_mrna": {
            "ctrl": 1.0,
            "ckd12": sglt2["cortex_rna_log2cpm"]["fold_change_ckd12_vs_ctrl"],
            "ckd34": sglt2["cortex_rna_log2cpm"]["fold_change_ckd34_vs_ctrl"],
        },
        "sglt2_cortex_protein": {
            "ctrl": 1.0,
            "ckd12": sglt2["cortex_proteomics"]["fold_change_ckd12_vs_ctrl"],
            "ckd34": sglt2["cortex_proteomics"]["fold_change_ckd34_vs_ctrl"],
        },
    }

    pbpk_comp = run_charge_selective_pbpk_comparison(empirical_scalars)
    cotriage = screen_ckd_cotriage_compounds()

    doc = {
        "metadata": {
            "description": "Empirical spontaneous feline CKD multi-omics transporter/ADME atlas, charge-selective PBPK re-parameterization, and 16-drug repurposing co-triage",
            "version": "2.0.0",
            "created": "2026-11-27",
            "script": "scripts/feline_ckd_omics_integration.py",
            "primary_sources": [
                "Summers et al. 2025, Commun Biol 8:1794 (DOI 10.1038/s42003-025-09164-8, PMID 41390888, GEO GSE303653)",
                "Li, ... Summers et al. 2024, Aging 16:13588-13607 (PMC11723653, PMID 39729035)",
            ],
            "sample_cohorts": {
                "serum_metabolomics_untargeted_n35": {"Control": 14, "CKD1/2": 15, "CKD3/4": 6, "total_metabolites": len(s2) - 7, "significant_metabolites_s1": len(s1_metabs)},
                "serum_uremic_toxins_targeted_pmc11723653": {"cohort1_colony_n41": {"Control": 28, "CKD2": 13}, "cohort2_client_owned_n30": {"Control": 10, "CKD2": 10, "CKD3": 10}},
                "renal_cortex_rnaseq_n21": {"Control": 6, "CKD1/2": 8, "CKD3/4": 7, "genes_passing_cpm_filter": len(cx_rna)},
                "renal_medulla_rnaseq_n18": {"Control": 6, "CKD1/2": 7, "CKD3/4": 5, "genes_passing_cpm_filter": len(md_rna)},
                "renal_cortex_proteomics_n23": {"Control": 6, "CKD1/2": 10, "CKD3/4": 7, "proteins_quantified": len(s5) - 6},
                "renal_medulla_proteomics_n19": {"Control": 6, "CKD1/2": 7, "CKD3/4": 6, "proteins_quantified": len(s6) - 6},
                "raw_htseq_count_matrix_n40": {"cortex_libraries": 22, "medulla_libraries": 18, "total_annotated_features": len(raw_counts)},
            },
            "caveat": (
                "Prioritization and mechanistic parameterization tool built from public feline multi-omics "
                "datasets (n=18-41 cats per assay). Bulk cortex/medulla TMT proteomics measures tissue-homogenate "
                "relative abundance per ug total protein (not absolute membrane-localized pmol/g kidney), and "
                "drug repurposing co-triage hypotheses require in vitro feline microsome/transporter and "
                "prospective clinical PK/PD validation."
            ),
        },
        "key_discoveries_and_v1a_audit": {
            "feline_oat3_silence_single_point_bottleneck": {
                "slc22a8_oat3_raw_median_cortex": by_canon["SLC22A8"]["raw_htseq_median_counts"]["cortex_n22"],
                "slc22a6_oat1_raw_median_cortex": by_canon["SLC22A6"]["raw_htseq_median_counts"]["cortex_n22"],
                "oat3_to_oat1_raw_count_ratio": round(
                    by_canon["SLC22A8"]["raw_htseq_median_counts"]["cortex_n22"]
                    / by_canon["SLC22A6"]["raw_htseq_median_counts"]["cortex_n22"],
                    6,
                ),
                "implication": (
                    "Unlike humans and dogs (where basolateral OAT1 and OAT3 co-mediate renal anion uptake), "
                    "feline renal SLC22A8/OAT3 is functionally unexpressed (<0.07% of OAT1 raw counts; confirmed "
                    "undetectable/sub-threshold by RT-qPCR in Li & Summers 2024 PMC11723653), making OAT1 (SLC22A6) "
                    "and OATP4C1 (SLCO4C1) single-point secretory bottlenecks in cats."
                ),
            },
            "feline_mate2_over_mate1_inversion": {
                "slc47a1_mate1_raw_median_cortex": by_canon["SLC47A1"]["raw_htseq_median_counts"]["cortex_n22"],
                "slc47a2_mate2_loc101084495_raw_median_cortex": by_canon["SLC47A2"]["raw_htseq_median_counts"]["cortex_n22"],
                "slc47a2_cortex_linear_cpm_ctrl": by_canon["SLC47A2"]["cortex_rna_log2cpm"]["linear_cpm_geom_mean_ctrl"],
                "implication": (
                    "Feline kidney silences SLC47A1/MATE1 (median 4 counts) and relies overwhelmingly on "
                    "LOC101084495 (SLC47A2/MATE2, 542.8 CPM), inverting rodent renal cation models (Mate1-only)."
                ),
            },
            "honest_v1a_pbpk_scalar_audit": {
                "where_v1a_agreed": (
                    f"v1a heuristic oat_secretion_fraction (Stage 2 = 0.55, Stage 3 = 0.28) closely matched "
                    f"empirical cortical SLC22A6/OAT1 mRNA decline (CKD1/2 = {empirical_scalars['oat1_cortex_mrna']['ckd12']:.3f}, "
                    f"CKD3/4 = {empirical_scalars['oat1_cortex_mrna']['ckd34']:.3f}) and SLCO4C1 mRNA "
                    f"(CKD1/2 = {by_canon['SLCO4C1']['cortex_rna_log2cpm']['fold_change_ckd12_vs_ctrl']:.3f}, "
                    f"CKD3/4 = {by_canon['SLCO4C1']['cortex_rna_log2cpm']['fold_change_ckd34_vs_ctrl']:.3f})."
                ),
                "where_v1a_diverged": [
                    (
                        f"1. Spatiotemporal dissociation & protein buffering: Early outer-medullary S3-segment "
                        f"OAT1 mRNA collapses to {empirical_scalars['oat1_medulla_mrna']['ckd12']:.3f}x in IRIS Stage 1/2, "
                        f"whereas bulk cortical OAT1 protein is buffered at {empirical_scalars['oat1_cortex_protein']['ckd12']:.3f}x "
                        f"(Stage 1/2) and {empirical_scalars['oat1_cortex_protein']['ckd34']:.3f}x (Stage 3/4) per ug cortical protein."
                    ),
                    (
                        f"2. Anionic vs cationic divergence: Cortical SLC22A2/OCT2 protein significantly INCREASES "
                        f"to {oct2_p34:.3f}x (p={oct2['cortex_proteomics']['welch_p_ckd34_vs_ctrl']:.4f}) in IRIS Stage 3/4 "
                        f"(serial OCT2+MATE2 composite = {empirical_scalars['oct2_mate2_cation_composite']['ckd34']:.3f}x vs "
                        f"v1a uniform 0.28x), preserving active cation secretion relative to organic anions."
                    ),
                    (
                        f"3. Intrarenal SULT1A1 induction: Renal phenol sulfotransferase SULT1A1 (LOC101088902) "
                        f"surges {by_canon['SULT1A1']['cortex_rna_log2cpm']['fold_change_ckd34_vs_ctrl']:.2f}x in cortex mRNA "
                        f"and {by_canon['SULT1A1']['cortex_proteomics']['fold_change_ckd34_vs_ctrl']:.2f}x in cortex protein "
                        f"while OAT1/ABCC2 efflux drops, amplifying intrarenal indoxyl/p-cresol sulfate retention."
                    ),
                ],
            },
            "targeted_vs_untargeted_uremic_toxin_reconciliation": (
                "Untargeted Metabolon methanol precipitation (MOESM3 S2) under-recovers >90%-albumin-bound "
                "indoxyl sulfate and p-cresol sulfate, whereas targeted isotope-dilution LC-MS/MS in two "
                "independent feline cohorts (Li & Summers 2024 PMC11723653, n=71) confirms >3-fold elevation "
                "of indoxyl sulfate, p-cresol sulfate, phenyl sulfate, and TMAO in IRIS Stage 2-3 CKD, while "
                "MOESM3 S1 uniquely reveals 7-23x accumulation of dicarboxylic acylcarnitines (adipoylcarnitine "
                "22.55x), ophthalmate (7.07x), 2PY (6.94x), and 4-ureidobutyrate (6.68x)."
            ),
        },
        "empirical_transporter_scalars": empirical_scalars,
        "charge_selective_pbpk_reparameterization": pbpk_comp,
        "renal_transporter_and_adme_atlas": transporter_adme_records,
        "spontaneous_ckd_disease_targets": disease_target_records,
        "top_30_serum_uremic_metabolites_s1": s1_metabs[:30],
        "ckd_repurposing_cotriage_16_compounds": cotriage,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc, indent=2), encoding="utf-8")
    return doc


def run_selftest() -> int:
    """Offline deterministic selftest verifying formula checks, PBPK mass balance, and empirical atlas invariants."""
    checks_passed = 0

    # 1. Verify all 16 CKD co-triage SMILES parse cleanly and match exact IUPAC Hill formulas
    for item in COTRIAGE_COMPOUNDS:
        mol = parse_smiles(item["smiles"])
        f = mol.hill_formula()
        assert f == item["formula"], f"{item['id']} formula {f} != {item['formula']}"
    checks_passed += 1

    # 2. Verify Benjamini-Hochberg monotonicity and bounds
    q_test = benjamini_hochberg([0.001, 0.02, 0.04, 0.50])
    assert len(q_test) == 4 and q_test[0] < q_test[1] <= q_test[2] < q_test[3] <= 1.0
    assert abs(q_test[0] - 0.004) < 1e-9
    checks_passed += 1

    # 3. Verify FelinePharmacologyEngine co-triage separates feline-safe telmisartan/ruxolitinib
    #    and CKD-dose-adjusted bosentan/molidustat from conjugation traps
    cotriage = screen_ckd_cotriage_compounds()
    by_id = {c["id"]: c for c in cotriage}
    assert len(by_id) == 16
    assert by_id["telmisartan"]["integrated_cotriage_verdict"] == "FAVORABLE_FELINE_METABOLIC_AND_CKD_PROFILE"
    assert by_id["ruxolitinib"]["integrated_cotriage_verdict"] == "FAVORABLE_FELINE_METABOLIC_AND_CKD_PROFILE"
    assert by_id["bosentan"]["integrated_cotriage_verdict"] == "FAVORABLE_WITH_CKD_DOSE_ADJUSTMENT"
    assert by_id["molidustat"]["integrated_cotriage_verdict"] == "FAVORABLE_WITH_CKD_DOSE_ADJUSTMENT"
    checks_passed += 1

    # 4. Verify fenofibric_acid and gemfibrozil are caught as feline gem-dimethyl fibrate conjugation traps
    assert by_id["fenofibric_acid"]["integrated_cotriage_verdict"] == "REJECT_OR_MICRODOSE_FELINE_CONJUGATION_TRAP"
    assert "UGT2B31_fibrate_gem_dimethyl_acyl_glucuronide_v2" in by_id["fenofibric_acid"]["triggered_feline_pathway_flags"]
    assert by_id["gemfibrozil"]["integrated_cotriage_verdict"] == "REJECT_OR_MICRODOSE_FELINE_CONJUGATION_TRAP"
    assert "UGT2B31_fibrate_gem_dimethyl_acyl_glucuronide_v2" in by_id["gemfibrozil"]["triggered_feline_pathway_flags"]
    checks_passed += 1

    # 5. Verify urolithin_a and resveratrol are caught as UGT1A6 planar phenol traps
    assert by_id["urolithin_a"]["integrated_cotriage_verdict"] == "REJECT_OR_MICRODOSE_FELINE_CONJUGATION_TRAP"
    assert "UGT1A6_planar_or_polyphenol" in by_id["urolithin_a"]["triggered_feline_pathway_flags"]
    assert by_id["resveratrol"]["integrated_cotriage_verdict"] == "REJECT_OR_MICRODOSE_FELINE_CONJUGATION_TRAP"
    checks_passed += 1

    # 6. Verify alpha_lipoic_acid and nicotinamide and dapagliflozin domain-specific verdicts
    assert by_id["alpha_lipoic_acid"]["integrated_cotriage_verdict"] == "CONTRAINDICATED_SPECIES_MITOCHONDRIAL_TOXIN"
    assert by_id["nicotinamide"]["integrated_cotriage_verdict"] == "METABOLICALLY_CLEAN_BUT_MONITOR_2PY_UREMIC_CATABOLITE"
    assert by_id["dapagliflozin"]["integrated_cotriage_verdict"] == "EARLY_STAGE_CKD1_2_ONLY_LATE_SGLT2_LOSS"
    checks_passed += 1

    # 7. Verify charge-selective PBPK ODE conservation of mass (<1e-9) and directionality
    ref_scalars = {
        "oat1_cortex_mrna": {"ctrl": 1.0, "ckd12": 0.5238, "ckd34": 0.2810},
        "oat1_medulla_mrna": {"ctrl": 1.0, "ckd12": 0.0319, "ckd34": 0.1194},
        "oat1_cortex_protein": {"ctrl": 1.0, "ckd12": 0.7966, "ckd34": 0.5783},
        "oct2_mate2_cation_composite": {"ctrl": 1.0, "ckd12": 0.7155, "ckd34": 0.8732},
        "sglt2_cortex_mrna": {"ctrl": 1.0, "ckd12": 0.4316, "ckd34": 0.2059},
        "sglt2_cortex_protein": {"ctrl": 1.0, "ckd12": 0.6929, "ckd34": 0.4712},
    }
    pbpk_res = run_charge_selective_pbpk_comparison(ref_scalars)
    assert pbpk_res["max_mass_balance_rel_error"] < 1e-9, f"Mass balance err {pbpk_res['max_mass_balance_rel_error']}"
    checks_passed += 1

    # 8. Verify charge-selective PBPK shows lower Stage 3 AUC inflation for OCT2/MATE2 cations under empirical protein scaling vs uniform v1a OAT scaling
    fam = pbpk_res["charge_selective_drug_comparisons"]["famotidine_cation"]["regimes"]
    ratio_uniform = fam["v1a_heuristic_uniform"]["stage3_vs_healthy_unbound_auc_ratio"]
    ratio_charge = fam["v2_omics_cortex_protein_charge_specific"]["stage3_vs_healthy_unbound_auc_ratio"]
    assert ratio_charge < ratio_uniform, f"Expected charge-specific cation ratio ({ratio_charge}) < uniform ({ratio_uniform})"
    checks_passed += 1

    # 9. Verify early medullary OAT1 collapse produces sharper Stage 2 furosemide peak secretion drop than cortical protein scaling
    furo = pbpk_res["charge_selective_drug_comparisons"]["furosemide_anion"]["regimes"]
    sec_med = furo["v2_omics_medulla_mrna_oat1"]["stage2_vs_healthy_peak_tubular_secretion_ratio"]
    sec_prot = furo["v2_omics_cortex_protein_charge_specific"]["stage2_vs_healthy_peak_tubular_secretion_ratio"]
    assert sec_med < 0.20 and sec_prot > 0.65, f"Unexpected furosemide Stage 2 ratios: med={sec_med}, prot={sec_prot}"
    checks_passed += 1

    # 10. If data/feline-ckd-omics-transporter-atlas.json exists on disk, verify empirical invariants!
    if DEFAULT_OUT.exists():
        saved = json.loads(DEFAULT_OUT.read_text(encoding="utf-8"))
        kd = saved["key_discoveries_and_v1a_audit"]
        assert kd["feline_oat3_silence_single_point_bottleneck"]["oat3_to_oat1_raw_count_ratio"] < 0.002
        assert kd["feline_mate2_over_mate1_inversion"]["slc47a1_mate1_raw_median_cortex"] <= 10
        assert kd["feline_mate2_over_mate1_inversion"]["slc47a2_mate2_loc101084495_raw_median_cortex"] > 10000
        assert len(saved["renal_transporter_and_adme_atlas"]) == len(RENAL_TRANSPORTER_ADME_PANEL)
    checks_passed += 1

    print(f"[PASS] feline_ckd_omics_integration.py --selftest ({checks_passed}/{checks_passed} checks passed)")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Feline CKD Multi-Omics Transporter/Target Integration (v2a)")
    ap.add_argument("--selftest", action="store_true", help="Run offline deterministic unit/invariant checks")
    ap.add_argument("--cache-dir", type=Path, help="Directory containing 42003_2025_9164_MOESM3_ESM.xlsx and GSE303653_select1104.tsv.gz")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT, help="Output JSON path")
    args = ap.parse_args()

    if args.selftest:
        return run_selftest()
    if not args.cache_dir:
        ap.error("--cache-dir is required when not running --selftest")
    doc = build_omics_atlas(args.cache_dir, args.out)
    print(
        f"[OK] Wrote {args.out} | transporters/ADME={len(doc['renal_transporter_and_adme_atlas'])}, "
        f"disease_targets={len(doc['spontaneous_ckd_disease_targets'])}, "
        f"cotriage_drugs={len(doc['ckd_repurposing_cotriage_16_compounds'])}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
