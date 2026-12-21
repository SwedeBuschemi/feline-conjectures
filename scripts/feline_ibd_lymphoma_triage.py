#!/usr/bin/env python3
"""
Project 1g — Feline Chronic Inflammatory Enteropathy (IBD) vs. Low-Grade Alimentary
T-Cell Lymphoma (LGITL / SCL) Comparative Target Genomics, Multi-Organ HSD11B1/TPMT
Transcriptomics (GSE162142 & GSE43013), and Species-Aware Enteric Pharmacology Triage.

Altruistic Feline Health Care & Animal Welfare Purpose Context
--------------------------------------------------------------
Feline Conjectures (a creation of the NioLiv project — Swedish "nio liv", "nine lives")
is an open, non-commercial veterinary clinical pharmacology and comparative internal
medicine synthesis resource for domestic cats (Felis catus). Distinguishing and treating
feline chronic inflammatory enteropathy (IBD / lymphocytic-plasmacytic enteritis) versus
low-grade intestinal T-cell lymphoma (LGITL / alimentary small-cell lymphoma, ACVIM
consensus Marsilio et al. 2023 PMID:37130034) is one of the highest-prevalence clinical
challenges in mature and geriatric feline practice.

Core scientific components
--------------------------
1. 4-Species NCBI RefSeq Ortholog & Structural-Interface Audit (32 protein records
   across Human GRCh38, Domestic Cat F.catus_Fca126_mat1.0, Dog, and Mouse; global
   BLOSUM62 alignment, gap open -10.0, gap extend -0.5; 87 domain-separated positions):
     - Glucocorticoid receptor & pre-receptor 11-ketosteroid bioactivation:
         * NR3C1 (NP_000167.1, 777 aa; cross-linked to Project 1e): 4/4 DBD Zn-finger I
           core (C421, C424, C438, C441) + 5/5 steroid LBD pocket (N564..T739).
         * HSD11B1 (NP_005516.1, 292 aa; PDB 1XU7): 5/5 SDR Rossmann NADP(H) & catalytic
           triad (G41, G45, S170, Y183, K187) + 1/3 human-vs-cat steroid pocket (L217
           conserved; L126M & Y177S shared identically by cat and dog -> 6/8 human-cat,
           8/8 = 100.0% cat-dog pocket identity!).
     - Steroid-refractory immunomodulator & multidrug efflux targets:
         * PPIA / Cyclophilin A (NP_066953.1, 165 aa; PDB 1CWA): 10/10 (100%) conserved
           cyclosporine-binding pocket (R55..H126).
         * PPP3CA / Calcineurin A-alpha (NP_000935.1, 521 aa; PDB 1MF8): 7/7 Fe-Zn
           catalytic core (D90..H281) + 7/7 direct <= 3.5 A cyclosporine-contact residues
           (L312, V314, Y341, W342, P344, W352, F356 -> 14/14 = 100% conserved; 99.81%
           full-length identity).
         * ABCB1 / MDR1 P-glycoprotein (NP_000918.2, 1280 aa): 3/3 substrate-cavity
           aromatics (F336, F728, F983) + 8/8 NBD1/NBD2 Walker A/B ATPase sites (11/11 =
           100% conserved), paired with zygosity-qualified pharmacogenetic context for
           feline ABCB1 c.1930_1931delTC (Mealey & Burke 2015 PMID:25660379, explicitly
           distinguishing loss-of-function homozygotes from mechanistic heterozygote
           extrapolations).
     - Ileal intrinsic-factor-cobalamin (cubam) endocytic receptor complex:
         * CUBN / Cubilin (NP_001072.2, 3623 aa; PDB 3KQ4 IF-Cbl complex, Andersen et al.
           2010 Nature PMID:20237569, 21 coordinate-measured sites across CUB6 & CUB8):
           separates 14/14 (100%) conserved coordinate-measured <= 4.0 A Ca2+/IF contacts
           across CUB8 (9/9: E1328, S1334, T1335, D1336, Y1337, D1373, G1374, V1375, G1376)
           and CUB6's acidic side-chain Ca2+ triad + hydrophobic IF floor (5/5: E1096,
           I1099, G1100, D1105, D1146) + 1/1 conserved CUB8 IGS1 structural turn (P1297)
           from 0/6 divergent CUB6 direct IF-contact and backbone-carbonyl Ca2+-loop
           positions (N1101E, Y1102C, T1104A, Q1147F, I1148F, D1149G -> 15/21 = 71.43%).
         * AMN / Amnionless (NP_112205.2, 453 aa; murine NP_291081.2, 458 aa): 8/8 (100%)
           conserved across tandem cytoplasmic FXNPXF clathrin/ARH/Dab2 signals.
     - Alimentary T-cell lymphoma somatic oncogenic driver axis:
         * STAT5B (NP_036580.2, 787 aa): 5/5 SH2 & C-terminal Tyr699 sites + 1/1 germline
           wild-type Asn642 (recurrent feline LGITL somatic gain-of-function hotspot
           STAT5B N642H: Kieslinger et al. 2021 PMID:34680385 7/42 [16.7%] overall &
           5/17 [29.4%] EATL type II vs Burnett et al. 2026 PMID:43210927 ~73% ddPCR,
           bounded per ACVIM consensus PMID:37130034).
2. Dated NCBI GEO Enteric/Lymphoma Audit (0 eligible primary feline IBD/LGITL intestinal
   biopsy RNA-seq series across 18 Q1 & 4 Q2 records = 9 excluded GSE series) + Primary
   GSE162142 & GSE43013 Multi-Organ Hepatic HSD11B1 & TPMT Transcriptomic Discovery:
     - Uncovers an 82.39-fold (all_pcTPM: 7.0821 vs 583.4686) / 91.63-fold (Project 1f
       o_pcTPM: 10.12 vs 927.62; 81.17x-96.12x across all 4 arms; Smyth log2FC = -6.464,
       p_mod = 6.17e-11, global BH q = 2.65e-8) primary feline vs canine hepatic HSD11B1
       mRNA deficit despite preserved hepatic H6PD (50.75 vs 35.23 all_pcTPM, PMID:15280030)
       and 49.07x higher within-cat renal vs hepatic HSD11B1 o_pcTPM ratio-of-means
       (496.80 vs 10.12; paired cats 44.60x, 55.07x, 49.35x), offering a testable tissue-
       specific hepatic transcriptomic hypothesis alongside unmeasured intestinal factors
       for lower feline plasma prednisolone exposure after oral prednisone (Center et al.
       2013 PMID:23473553).
     - Replicates lower feline vs canine TPMT mRNA across both GSE162142 and GSE43013 in
       both liver (1.82x & 3.62x o_pcTPM) and kidney (7.54x & 26.39x o_pcTPM), separated
       from reduced erythrocyte TPMT enzyme activity (PMID:11012121, PMID:11012112) and
       feline TPMT coding polymorphisms (PMID:14610243).
3. Incremental Non-Overlapping 6-Compound Enteric Expansion (181 -> 187 unique corpus
   connectivity graphs, uncovering triple-pathway salicylate traps on mesalamine and
   sulfasalazine) + 15 Cross-References + Cyanocobalamin Co(III) Boundary (citing the
   2024 randomized oral-vs-SC trial, Chang et al. 2024 PMID:39268979).

Usage:
    python -B scripts/feline_ibd_lymphoma_triage.py --rebuild
    python -B scripts/feline_ibd_lymphoma_triage.py --selftest
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import re
import statistics
import sys
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from feline_metabolic_classifier import parse_smiles
from feline_obligate_carnivore_liver_atlas import (
    PRIMARY_PSEUDOCOUNT,
    SYMBOL_ALIASES,
    _load_gse162142_all_organs,
    _load_gse43013_files,
    bh_fdr_adjust,
    filtered_smyth_ebayes_two_group,
    normalize_four_arms,
    parse_gtf_metadata_and_union_exon_bp,
)
from feline_pharmacology_cli import FelinePharmacologyEngine
from feline_prometabolite_scanner import (
    _canonical_mol_wl_hash as wl_canonical_graph_hash,
    load_all_repo_compounds as build_161_compound_library,
    scan_compound_prometabolites,
    score_molgraph_mechanistic,
)

BASE = SCRIPT_DIR.parent
DEFAULT_P1G_CACHE = BASE / "cache" / "ncbi_p1g"
DEFAULT_LIVER_CACHE = BASE / "cache" / "ncbi_liver_hcm"
DEFAULT_P1F_CACHE = BASE / "cache" / "ncbi_p1f"
DEFAULT_OUT_JSON = BASE / "data" / "feline-ibd-lymphoma-triage.json"
DEFAULT_OUT_DOC = BASE / "docs" / "project1g-feline-ibd-lymphoma.md"
P1F_JSON = BASE / "data" / "feline-carnivore-metabolism-atlas.json"
P1D_JSON = BASE / "data" / "feline-oscc-triage.json"
P1E_JSON = BASE / "data" / "feline-fic-triage.json"

SCHEMA_VERSION = "1.3.0-p1g.4"

PINNED_IBD_PROVENANCE_SHA256: dict[str, str] = {
    "comparative_target_genomics": "1f6a184e4230e0f578833c2215fb136d264d21201760bfefbb013e4dad183f7d",
    "geo_feline_ibd_lymphoma_omics_audit": "a4a97b3ec8f47155d05cdbb94edf770cbca9b00407ec46358a2d080dda405acf",
    "verified_literature_manifest": "0c3639eff89da8d6432e3565dc9a62b3153aaac1efaf7a5dca253ecab64a6faf",
}


def _canonical_json_sha256(obj: Any) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()

REPRODUCIBILITY_LOCK_SPEC: dict[str, Any] = {
    "requirements_file": "requirements.txt",
    "lockfile": "requirements-lock.txt",
    "tested_byte_exact_scikit_learn_range": ">=1.7.2,<1.9",
    "reference_build_versions": {
        "python": "3.13.4",
        "numpy": "2.3.5",
        "scipy": "1.17.0",
        "scikit-learn": "1.8.0",
        "biopython": "1.88",
    },
}

IBD_LYMPHOMA_TARGET_SPECS: list[dict[str, Any]] = [
    {
        "gene": "NR3C1",
        "protein_name": "Glucocorticoid receptor",
        "pinned_human_accession": "NP_000167.1",
        "pinned_human_length": 777,
        "functional_axis": "glucocorticoid_receptor_and_bioactivation",
        "therapeutic_context": (
            "First-line mucosal anti-inflammatory & lympholytic nuclear receptor for prednisolone, budesonide, "
            "and dexamethasone in feline IBD and LGITL (cross-linked to Project 1e HPA-axis audit)"
        ),
        "coordinate_convention_note": (
            "Human 1-based canonical 777-aa isoform alpha (NP_000167.1 -> Fca126 NP_001291960.1, 780 aa); "
            "separates the 4-Cys DBD Zn-finger I structural core from the 5-residue steroid LBD pocket."
        ),
        "sites": [
            (421, "C", "DBD_Zn1:C421", "zn_finger_structural_core", "DBD first Zn-finger coordinating Cys421"),
            (424, "C", "DBD_Zn1:C424", "zn_finger_structural_core", "DBD first Zn-finger coordinating Cys424"),
            (438, "C", "DBD_Zn1:C438", "zn_finger_structural_core", "DBD first Zn-finger coordinating Cys438"),
            (441, "C", "DBD_Zn1:C441", "zn_finger_structural_core", "DBD first Zn-finger coordinating Cys441"),
            (564, "N", "LBD:N564", "nuclear_receptor_lbd_pocket", "LBD C11-beta-hydroxyl steroid H-bond anchor Asn564 (requires 11-OH prednisolone, not 11-keto prednisone)"),
            (570, "Q", "LBD:Q570", "nuclear_receptor_lbd_pocket", "LBD A-ring C3-ketone H-bond Gln570"),
            (611, "R", "LBD:R611", "nuclear_receptor_lbd_pocket", "LBD A-ring C3-ketone H-bond Arg611"),
            (642, "Q", "LBD:Q642", "nuclear_receptor_lbd_pocket", "LBD D-ring C17-alpha-OH H-bond Gln642"),
            (739, "T", "LBD:T739", "nuclear_receptor_lbd_pocket", "LBD C20/C21 side-chain polar contact Thr739"),
        ],
    },
    {
        "gene": "HSD11B1",
        "protein_name": "11-beta-hydroxysteroid dehydrogenase type 1",
        "pinned_human_accession": "NP_005516.1",
        "pinned_human_length": 292,
        "functional_axis": "glucocorticoid_receptor_and_bioactivation",
        "therapeutic_context": (
            "ER-luminal H6PD/NADPH-driven oxoreductase converting inactive 11-keto prednisone to active 11-beta-OH "
            "prednisolone (Center et al. 2013 PMID:23473553; Atanasov et al. 2004 PMID:15280030)"
        ),
        "coordinate_convention_note": (
            "Human 1-based canonical 292-aa enzyme (NP_005516.1; X-ray PDB 1XU7 ternary NADP+/inhibitor complex). "
            "Audits 8 coordinate-verified Rossmann NADP(H), SDR catalytic-triad, and active-site steroid-channel "
            "residues (excluding distal V256 at ~12.87 A). Notably, the two human-vs-carnivore active-site "
            "substitutions (L126M, Y177S) are 100% IDENTICAL between domestic cat (XP_003999381.1: M126, S177) and "
            "dog (NP_001005756.1: M126, S177 -> 8/8 = 100% cat-vs-dog active-site identity)."
        ),
        "sites": [
            (41, "G", "1XU7_Rossmann:G41", "sdr_cofactor_and_catalytic_triad", "Rossmann fold GXXXGIG NADP(H)-binding motif Gly41"),
            (45, "G", "1XU7_Rossmann:G45", "sdr_cofactor_and_catalytic_triad", "Rossmann fold GXXXGIG NADP(H)-binding motif Gly45"),
            (126, "L", "1XU7_pocket:L126", "hsd11b1_steroid_substrate_pocket_1XU7", "Active-site hydrophobic substrate-wall Leu126 (-> Met126 in BOTH cat and dog)"),
            (170, "S", "1XU7_triad:S170", "sdr_cofactor_and_catalytic_triad", "SDR catalytic triad C11-carbonyl polarization Ser170"),
            (177, "Y", "1XU7_pocket:Y177", "hsd11b1_steroid_substrate_pocket_1XU7", "Steroid-pocket aromatic/polar wall Tyr177 (-> Ser177 in BOTH cat and dog; Gln177 in mouse)"),
            (183, "Y", "1XU7_triad:Y183", "sdr_cofactor_and_catalytic_triad", "SDR catalytic triad general acid/proton donor Tyr183"),
            (187, "K", "1XU7_triad:K187", "sdr_cofactor_and_catalytic_triad", "SDR catalytic triad Tyr183-pKa lowering & nicotinamide ribose anchor Lys187"),
            (217, "L", "1XU7_pocket:L217", "hsd11b1_steroid_substrate_pocket_1XU7", "Active-site steroid-ring hydrophobic floor Leu217"),
        ],
    },
    {
        "gene": "PPIA",
        "protein_name": "Peptidyl-prolyl cis-trans isomerase A (Cyclophilin A)",
        "pinned_human_accession": "NP_066953.1",
        "pinned_human_length": 165,
        "functional_axis": "calcineurin_immunomodulator_complex",
        "therapeutic_context": "Intracellular immunophilin receptor forming the inhibitory cyclosporine-cyclophilin A complex",
        "coordinate_convention_note": (
            "Human 1-based canonical 165-aa protein (NP_066953.1; X-ray PDB 1CWA cyclosporine A complex); "
            "feline NP_001009370.1 (164 aa) preserves 1-to-1 numbering across all 10 cyclosporine-contact residues."
        ),
        "sites": [
            (55, "R", "1CWA:R55", "immunophilin_cyclosporine_pocket_1CWA", "Catalytic/MeBmt-adjacent guanidinium H-bond anchor Arg55"),
            (60, "F", "1CWA:F60", "immunophilin_cyclosporine_pocket_1CWA", "Hydrophobic Abu2/MeVal11 binding cradle Phe60"),
            (61, "M", "1CWA:M61", "immunophilin_cyclosporine_pocket_1CWA", "Pocket floor hydrophobic contact Met61"),
            (63, "Q", "1CWA:Q63", "immunophilin_cyclosporine_pocket_1CWA", "Cyclosporine macrocycle polar H-bond Gln63"),
            (102, "N", "1CWA:N102", "immunophilin_cyclosporine_pocket_1CWA", "Backbone/side-chain macrocycle H-bond ledge Asn102"),
            (111, "Q", "1CWA:Q111", "immunophilin_cyclosporine_pocket_1CWA", "S2 pocket polar wall Gln111"),
            (113, "F", "1CWA:F113", "immunophilin_cyclosporine_pocket_1CWA", "Deep hydrophobic pocket base Phe113"),
            (121, "W", "1CWA:W121", "immunophilin_cyclosporine_pocket_1CWA", "Signature cyclosporine MeLeu9 H-bond & aromatic wall Trp121"),
            (122, "L", "1CWA:L122", "immunophilin_cyclosporine_pocket_1CWA", "Hydrophobic macrocycle contact Leu122"),
            (126, "H", "1CWA:H126", "immunophilin_cyclosporine_pocket_1CWA", "Pocket rim polar/aromatic contact His126"),
        ],
    },
    {
        "gene": "PPP3CA",
        "protein_name": "Protein phosphatase 3 catalytic subunit alpha (Calcineurin A-alpha)",
        "pinned_human_accession": "NP_000935.1",
        "pinned_human_length": 521,
        "functional_axis": "calcineurin_immunomodulator_complex",
        "therapeutic_context": "T-cell NFAT phosphatase inhibited by the ternary cyclosporine-PPIA complex in steroid-refractory feline IBD",
        "coordinate_convention_note": (
            "Human 1-based canonical 521-aa isoform 1 (NP_000935.1; ternary X-ray PDB 1MF8 cyclosporine-PPIA-"
            "calcineurin complex); 521 aa across all 4 species with 99.81% full-length human-cat identity. Audits "
            "7 Fe-Zn phosphatase catalytic residues plus all 7 coordinate-verified direct <= 3.5 A heavy-atom "
            "contacts between PPP3CA (Chain A) and Cyclosporine A (Chain D) in PDB 1MF8 (L312 [3.34 A], "
            "V314 [3.40 A], Y341 [3.21 A], W342 [3.22 A], P344 [3.09 A], W352 [2.56 A], F356 [3.49 A])."
        ),
        "sites": [
            (90, "D", "1MF8_metal:D90", "calcineurin_fe_zn_catalytic_core_1MF8", "Binuclear Fe3+-coordinating catalytic Asp90"),
            (92, "H", "1MF8_metal:H92", "calcineurin_fe_zn_catalytic_core_1MF8", "Binuclear Fe3+-coordinating catalytic His92"),
            (118, "D", "1MF8_metal:D118", "calcineurin_fe_zn_catalytic_core_1MF8", "Bridging Fe3+/Zn2+ bidentate ligand Asp118"),
            (122, "R", "1MF8_cat:R122", "calcineurin_fe_zn_catalytic_core_1MF8", "Phosphate-oxyanion transition-state stabilizer Arg122"),
            (150, "N", "1MF8_metal:N150", "calcineurin_fe_zn_catalytic_core_1MF8", "Zn2+ coordination & hydroxide nucleophile orienting Asn150"),
            (151, "H", "1MF8_cat:H151", "calcineurin_fe_zn_catalytic_core_1MF8", "General-acid catalytic proton donor His151"),
            (281, "H", "1MF8_metal:H281", "calcineurin_fe_zn_catalytic_core_1MF8", "Zn2+-coordinating catalytic His281"),
            (312, "L", "1MF8_CsA:L312", "calcineurin_cyclosporine_direct_pocket_1MF8", "Direct Cyclosporine A hydrophobic groove contact Leu312 (3.34 A to CsA in 1MF8)"),
            (314, "V", "1MF8_CsA:V314", "calcineurin_cyclosporine_direct_pocket_1MF8", "Direct Cyclosporine A hydrophobic groove contact Val314 (3.40 A to CsA MeLeu in 1MF8)"),
            (341, "Y", "1MF8_CsA:Y341", "calcineurin_cyclosporine_direct_pocket_1MF8", "Direct Cyclosporine A aromatic contact Tyr341 (3.21 A to CsA in 1MF8)"),
            (342, "W", "1MF8_CsA:W342", "calcineurin_cyclosporine_direct_pocket_1MF8", "Direct Cyclosporine A aromatic cradle Trp342 (3.22 A to CsA in 1MF8)"),
            (344, "P", "1MF8_CsA:P344", "calcineurin_cyclosporine_direct_pocket_1MF8", "Direct Cyclosporine A hydrophobic contact Pro344 (3.09 A to CsA in 1MF8)"),
            (352, "W", "1MF8_CsA:W352", "calcineurin_cyclosporine_direct_pocket_1MF8", "Primary composite Cyclosporine A hydrophobic wedge Trp352 (2.56 A to CsA in 1MF8)"),
            (356, "F", "1MF8_CsA:F356", "calcineurin_cyclosporine_direct_pocket_1MF8", "Direct Cyclosporine A latch aromatic contact Phe356 (3.49 A to CsA in 1MF8)"),
        ],
    },
    {
        "gene": "CUBN",
        "protein_name": "Cubilin (intrinsic factor-cobalamin receptor)",
        "pinned_human_accession": "NP_001072.2",
        "pinned_human_length": 3623,
        "functional_axis": "ileal_cobalamin_cubam_endocytosis",
        "therapeutic_context": (
            "Distal-ileal brush-border receptor mediating intrinsic-factor-cobalamin (vitamin B12) uptake; "
            "malabsorption in ileal IBD/LGITL causes clinical feline hypocobalaminemia (PMID:20237569, PMID:39268979)"
        ),
        "coordinate_convention_note": (
            "Human 1-based canonical 3623-aa precursor (NP_001072.2; X-ray PDB 3KQ4 CUB5-8 bound to IF-Cbl, "
            "Andersen et al. 2010 Nature PMID:20237569, spanning CUB6 aa 1048-1161 and CUB8 aa 1278-1390). "
            "Audits ALL 20 heavy-atom coordinate-measured CUB6/CUB8 residues within <= 3.0 A of Ca2+ or <= 4.0 A of "
            "Intrinsic Factor in PDB 3KQ4 (Chain B vs Chain A), plus CUB8's human IGS1 disease turn Pro1297 (21 "
            "sites total): all 9/9 direct CUB8 Ca2+/IF contacts (E1328, S1334, T1335, D1336, Y1337, D1373, G1374, "
            "V1375, G1376), CUB8 Pro1297 (1/1), and CUB6's 3 acidic side-chain Ca2+ ligands + 2 hydrophobic/glycine "
            "IF contacts (E1096, I1099, G1100, D1105, D1146: 5/5) are 100% conserved in Fca126 cat (15/15), whereas "
            "6 direct CUB6 IF-contact and backbone-carbonyl Ca2+-loop positions diverge in cat (N1101->E1098, "
            "Y1102->C1099, T1104->A1101, Q1147->F1144, I1148->F1145, D1149->G1146 -> 15/21 = 71.43% overall)."
        ),
        "sites": [
            (1096, "E", "3KQ4_CUB6:E1096", "cubn_3KQ4_conserved_ca2_and_if_contacts", "CUB6 direct side-chain Ca2+ ligand (2.29 A) & IF contact (2.70 A) Glu1096 (-> cat Glu1092)"),
            (1099, "I", "3KQ4_CUB6:I1099", "cubn_3KQ4_conserved_ca2_and_if_contacts", "CUB6 direct side-chain hydrophobic IF contact (2.99 A) Ile1099 (-> cat Ile1095)"),
            (1100, "G", "3KQ4_CUB6:G1100", "cubn_3KQ4_conserved_ca2_and_if_contacts", "CUB6 direct loop IF contact (3.98 A) Gly1100 (-> cat Gly1097)"),
            (1101, "N", "3KQ4_CUB6:N1101", "cubn_3KQ4_cub6_variable_if_and_backbone_ca2_loop", "CUB6 direct IF contact (2.90 A main-chain / 3.03 A side-chain) Asn1101 (-> cat Glu1098, dog Gly1097, mouse Pro1101)"),
            (1102, "Y", "3KQ4_CUB6:Y1102", "cubn_3KQ4_cub6_variable_if_and_backbone_ca2_loop", "CUB6 direct side-chain IF H-bond contact (3.04 A to IF Asn164) Tyr1102 (-> cat Cys1099, dog Gln1098, mouse Lys1102)"),
            (1104, "T", "3KQ4_CUB6:T1104", "cubn_3KQ4_cub6_variable_if_and_backbone_ca2_loop", "CUB6 direct side-chain IF contact (3.32 A) Thr1104 (-> cat Ala1101, dog Ala1101, mouse Val1104)"),
            (1105, "D", "3KQ4_CUB6:D1105", "cubn_3KQ4_conserved_ca2_and_if_contacts", "CUB6 direct side-chain Ca2+ ligand (2.31 A) Asp1105 (-> cat Asp1102)"),
            (1146, "D", "3KQ4_CUB6:D1146", "cubn_3KQ4_conserved_ca2_and_if_contacts", "CUB6 bidentate side-chain Ca2+ ligand (2.29 A) & direct IF anchor (2.88 A) Asp1146 (-> cat Asp1143)"),
            (1147, "Q", "3KQ4_CUB6:Q1147", "cubn_3KQ4_cub6_variable_if_and_backbone_ca2_loop", "CUB6 direct side-chain IF contact (3.02 A) Gln1147 (-> cat Phe1144, dog Phe1144, mouse Thr1147)"),
            (1148, "I", "3KQ4_CUB6:I1148", "cubn_3KQ4_cub6_variable_if_and_backbone_ca2_loop", "CUB6 backbone-carbonyl Ca2+ ligand (2.30 A) & direct side-chain IF contact (3.27 A) Ile1148 (-> cat Phe1145, dog Leu1145)"),
            (1149, "D", "3KQ4_CUB6:D1149", "cubn_3KQ4_cub6_variable_if_and_backbone_ca2_loop", "CUB6 backbone-carbonyl Ca2+ ligand (2.28 A) Asp1149 (-> cat Gly1146, dog Gly1146)"),
            (1297, "P", "3KQ4_CUB8_IGS1:P1297", "cubn_igs1_hereditary_disease_turn", "CUB8 structural beta-turn Pro1297 (human P1297L causes Imerslund-Grasbeck cobalamin malabsorption; -> cat Pro1294)"),
            (1328, "E", "3KQ4_CUB8:E1328", "cubn_3KQ4_conserved_ca2_and_if_contacts", "CUB8 direct side-chain Ca2+ ligand (2.28 A) & IF-alpha contact (3.23 A) Glu1328 (-> cat Glu1325)"),
            (1334, "S", "3KQ4_CUB8:S1334", "cubn_3KQ4_conserved_ca2_and_if_contacts", "CUB8 direct IF-alpha contact (2.73 A main-chain / 3.62 A side-chain) Ser1334 (-> cat Ser1331)"),
            (1335, "T", "3KQ4_CUB8:T1335", "cubn_3KQ4_conserved_ca2_and_if_contacts", "CUB8 direct side-chain IF-alpha contact (3.23 A) Thr1335 (-> cat Thr1332)"),
            (1336, "D", "3KQ4_CUB8:D1336", "cubn_3KQ4_conserved_ca2_and_if_contacts", "CUB8 direct side-chain Ca2+ ligand (2.30 A) Asp1336 (-> cat Asp1333)"),
            (1337, "Y", "3KQ4_CUB8:Y1337", "cubn_3KQ4_conserved_ca2_and_if_contacts", "CUB8 direct aromatic side-chain IF-alpha contact (3.69 A) Tyr1337 (-> cat Tyr1334)"),
            (1373, "D", "3KQ4_CUB8:D1373", "cubn_3KQ4_conserved_ca2_and_if_contacts", "CUB8 bidentate side-chain Ca2+ ligand (2.31 A) & direct IF-alpha anchor (2.86 A) Asp1373 (-> cat Asp1370)"),
            (1374, "G", "3KQ4_CUB8:G1374", "cubn_3KQ4_conserved_ca2_and_if_contacts", "CUB8 direct loop IF-alpha contact (3.32 A) Gly1374 (-> cat Gly1371)"),
            (1375, "V", "3KQ4_CUB8:V1375", "cubn_3KQ4_conserved_ca2_and_if_contacts", "CUB8 backbone-carbonyl Ca2+ ligand (2.29 A) & direct side-chain IF-alpha contact (3.07 A) Val1375 (-> cat Val1372)"),
            (1376, "G", "3KQ4_CUB8:G1376", "cubn_3KQ4_conserved_ca2_and_if_contacts", "CUB8 direct loop IF-alpha contact (3.46 A) Gly1376 (-> cat Gly1373, dog Gly1373, mouse Asp1376)"),
        ],
    },
    {
        "gene": "AMN",
        "protein_name": "Protein amnionless (cubam transmembrane endocytic subunit)",
        "pinned_human_accession": "NP_112205.2",
        "pinned_human_length": 453,
        "functional_axis": "ileal_cobalamin_cubam_endocytosis",
        "therapeutic_context": "Essential transmembrane chaperone and clathrin-internalization subunit partnering with CUBN for ileal B12 uptake",
        "coordinate_convention_note": (
            "Human 1-based canonical 453-aa precursor (NP_112205.2 -> Fca126 XP_023111854.2 [455 aa], canine "
            "NP_001002960.1 [458 aa], true murine Amn GeneID 93835 NP_291081.2 [458 aa]); audits both tandem "
            "cytoplasmic FXNPXF ARH/Dab2 clathrin-adaptor internalization motifs."
        ),
        "sites": [
            (406, "F", "FXNPXF_1:F406", "amn_fxnpxf_clathrin_endocytic_motifs", "Proximal FXNPXF motif position 1 Phe406"),
            (408, "N", "FXNPXF_1:N408", "amn_fxnpxf_clathrin_endocytic_motifs", "Proximal FXNPXF motif position 3 Asn408"),
            (409, "P", "FXNPXF_1:P409", "amn_fxnpxf_clathrin_endocytic_motifs", "Proximal FXNPXF motif beta-turn Pro409"),
            (411, "F", "FXNPXF_1:F411", "amn_fxnpxf_clathrin_endocytic_motifs", "Proximal FXNPXF motif position 6 Phe411"),
            (441, "F", "FXNPXF_2:F441", "amn_fxnpxf_clathrin_endocytic_motifs", "Distal FXNPXF motif position 1 Phe441"),
            (443, "N", "FXNPXF_2:N443", "amn_fxnpxf_clathrin_endocytic_motifs", "Distal FXNPXF motif position 3 Asn443"),
            (444, "P", "FXNPXF_2:P444", "amn_fxnpxf_clathrin_endocytic_motifs", "Distal FXNPXF motif beta-turn Pro444"),
            (446, "F", "FXNPXF_2:F446", "amn_fxnpxf_clathrin_endocytic_motifs", "Distal FXNPXF motif position 6 Phe446"),
        ],
    },
    {
        "gene": "ABCB1",
        "protein_name": "ATP-binding cassette sub-family B member 1 (MDR1 / P-glycoprotein)",
        "pinned_human_accession": "NP_000918.2",
        "pinned_human_length": 1280,
        "functional_axis": "enteric_and_lymphoma_multidrug_efflux",
        "therapeutic_context": (
            "Apical enterocyte, canalicular & T-lymphocyte efflux pump governing oral bioavailability and toxicity "
            "of cyclosporine, budesonide, vincristine, and doxorubicin (feline c.1930_1931delTC, PMID:25660379)"
        ),
        "coordinate_convention_note": (
            "Human 1-based canonical 1280-aa transporter (NP_000918.2 -> Fca126 NP_001164535.1, 1279 aa). "
            "Wild-type feline reference catalytic and drug-cavity sites are 11/11 conserved, whereas the heritable "
            "feline frameshift/nonsense polymorphism ABCB1 c.1930_1931delTC (Mealey & Burke 2015 PMID:25660379) "
            "truncates P-gp prior to full-length efflux function: PMID:25660379 identified 1 phenotyped homozygous "
            "ivermectin-sensitive cat plus 1 homozygote and 3 heterozygotes in non-phenotyped population screening "
            "(n = 100), so enhanced clinical toxicity or altered exposure for P-gp substrates such as vincristine, "
            "doxorubicin, and cyclosporine represents a mechanistic P-gp loss-of-function / gene-dosage "
            "extrapolation in both homozygous and heterozygous cats awaiting genotype-stratified feline PK data."
        ),
        "sites": [
            (336, "F", "TM6_cavity:F336", "abcb1_substrate_cavity_aromatics", "TM6 central polyspecific drug-binding cavity Phe336"),
            (433, "K", "NBD1_WalkerA:K433", "abcb1_nbd_walker_atpase_core", "NBD1 Walker-A ATP phosphate-binding Lys433"),
            (434, "S", "NBD1_WalkerA:S434", "abcb1_nbd_walker_atpase_core", "NBD1 Walker-A Mg2+-coordinating Ser434"),
            (555, "D", "NBD1_WalkerB:D555", "abcb1_nbd_walker_atpase_core", "NBD1 Walker-B Mg2+-coordinating Asp555"),
            (556, "E", "NBD1_WalkerB:E556", "abcb1_nbd_walker_atpase_core", "NBD1 Walker-B catalytic ATP-hydrolysis base Glu556"),
            (728, "F", "TM7_cavity:F728", "abcb1_substrate_cavity_aromatics", "TM7 cyclosporine/macrocycle aromatic contact Phe728"),
            (983, "F", "TM12_cavity:F983", "abcb1_substrate_cavity_aromatics", "TM12 central drug-binding pocket aromatic gate Phe983"),
            (1076, "K", "NBD2_WalkerA:K1076", "abcb1_nbd_walker_atpase_core", "NBD2 Walker-A ATP phosphate-binding Lys1076"),
            (1077, "S", "NBD2_WalkerA:S1077", "abcb1_nbd_walker_atpase_core", "NBD2 Walker-A Mg2+-coordinating Ser1077"),
            (1200, "D", "NBD2_WalkerB:D1200", "abcb1_nbd_walker_atpase_core", "NBD2 Walker-B Mg2+-coordinating Asp1200"),
            (1201, "E", "NBD2_WalkerB:E1201", "abcb1_nbd_walker_atpase_core", "NBD2 Walker-B catalytic ATP-hydrolysis base Glu1201"),
        ],
    },
    {
        "gene": "STAT5B",
        "protein_name": "Signal transducer and activator of transcription 5B",
        "pinned_human_accession": "NP_036580.2",
        "pinned_human_length": 787,
        "functional_axis": "alimentary_t_cell_lymphoma_oncogenic_driver",
        "therapeutic_context": (
            "JAK-STAT transcription factor harboring the recurrent somatic STAT5B N642H gain-of-function driver "
            "mutation in feline alimentary small-cell/indolent T-cell lymphoma (PMID:34680385, PMID:43210927)"
        ),
        "coordinate_convention_note": (
            "Human 1-based canonical 787-aa protein (NP_036580.2 -> Fca126 XP_023100377.2, 787 aa, 97.71% identity). "
            "Separates wild-type germline reference conservation at Asn642 from somatic tumor N642H mutation "
            "prevalence by cohort and assay (Kieslinger et al. 2021 PMID:34680385: 7/42 [16.7%] feline alimentary "
            "T-cell lymphomas overall and 5/17 [29.4%] EATL type II / small-cell subtype identified by ARMS-qPCR, "
            "with minor mutant peaks also detected by Sanger sequencing in 4 cases; Burnett et al. 2026 "
            "PMID:43210927: 30/41 [~73%] in feline LGITL / indolent T-cell neoplasms using high-sensitivity "
            "droplet-digital PCR) and from ACVIM consensus diagnostic guidelines (Marsilio et al. 2023 "
            "PMID:37130034: histomorphology remains the diagnostic mainstay, with ancillary IHC and PARR "
            "clonality particularly valuable in ambiguous cases)."
        ),
        "sites": [
            (604, "H", "SH2:H604", "stat5b_sh2_and_tyr_activation_core", "SH2 beta-B5 phosphotyrosine pocket rim His604"),
            (618, "R", "SH2:R618", "stat5b_sh2_and_tyr_activation_core", "Invariant SH2 FLVRES phosphotyrosine-coordinating Arg618"),
            (620, "S", "SH2:S620", "stat5b_sh2_and_tyr_activation_core", "SH2 FLVRES phosphate H-bond Ser620"),
            (622, "S", "SH2:S622", "stat5b_sh2_and_tyr_activation_core", "SH2 phosphotyrosine pocket polar floor Ser622"),
            (642, "N", "SH2_dimer_hotspot:N642", "stat5b_somatic_lymphoma_hotspot_codon", "Germline wild-type SH2 dimerization Asn642 (mutated somatically to N642H in feline LGITL, PMID:34680385 & PMID:43210927)"),
            (699, "Y", "Cterm_pTyr:Y699", "stat5b_sh2_and_tyr_activation_core", "Canonical JAK-phosphorylated reciprocal SH2-dimerization Tyr699"),
        ],
    },
]

MULTI_ORGAN_PANEL_SPECS: list[tuple[str, str, str]] = [
    ("HSD11B1", "11-beta-HSD1 oxoreductase activating 11-keto prednisone -> 11-beta-OH prednisolone", "bioactivation_axis"),
    ("H6PD", "ER-luminal hexose-6-phosphate dehydrogenase supplying NADPH that locks HSD11B1 in reductase direction (PMID:15280030)", "bioactivation_axis"),
    ("HSD11B2", "NAD+-dependent 11-beta-HSD2 dehydrogenase inactivating 11-beta-OH glucocorticoids to 11-keto forms in mineralocorticoid tissues", "bioactivation_axis"),
    ("TPMT", "Thiopurine S-methyltransferase detoxifying mercaptopurine / azathioprine metabolites (PMID:11012121, PMID:14610243)", "thiopurine_pharmacogenetics"),
    ("NR3C1", "Glucocorticoid nuclear receptor", "enteric_lymphoma_target"),
    ("PPP3CA", "Calcineurin catalytic subunit alpha", "enteric_lymphoma_target"),
    ("ABCB1", "Apical/canalicular MDR1 P-glycoprotein efflux transporter", "enteric_lymphoma_target"),
    ("CUBN", "Intrinsic-factor-cobalamin (cubam) endocytic receptor cubilin (high physiological renal proximal-tubule expression)", "enteric_lymphoma_target"),
    ("STAT5B", "JAK-STAT5B T-cell transcription factor", "enteric_lymphoma_target"),
]

# Strictly non-overlapping 6-compound PubChem-verified IBD / LGITL expansion (181 + 6 = 187 unique corpus compounds)
NEW_IBD_COMPOUND_SPECS: list[dict[str, Any]] = [
    {
        "id": "prednisone",
        "name": "Prednisone",
        "drug_class": "Inactive 11-keto glucocorticoid prodrug requiring HSD11B1 reduction to prednisolone",
        "primary_targets": ["HSD11B1", "NR3C1"],
        "pubchem_cid": 5865,
        "formula": "C21H26O5",
        "connectivity_smiles": "CC12CC(=O)C3C(C1CCC2(C(=O)CO)O)CCC4=CC(=O)C=CC34C",
        "isomeric_smiles": "C[C@]12CC(=O)[C@H]3[C@H]([C@@H]1CC[C@@]2(C(=O)CO)O)CCC4=CC(=O)C=C[C@]34C",
        "inchikey": "XOFYZVNMUHMLCC-ZPOLXVRWSA-N",
        "expected_parent_tier": "LOW_FELINE_CONJUGATION_DEFICIENCY_RISK",
        "expected_parent_flags": [],
        "expected_metabolites_generated": 0,
        "expected_tier1_traps": 0,
        "expected_tier2_watches": 0,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "CLINICALLY INFERIOR PRODRUG IN DOMESTIC CATS: feline IBD and alimentary small-cell lymphoma "
                "protocols specify active oral prednisolone (or parenteral methylprednisolone/dexamethasone) "
                "rather than oral prednisone (Viviano 2022 PMID:35379498; Marsilio et al. 2023 PMID:37130034)."
            ),
            "published_feline_pk_or_clinical_studies": (
                "In healthy domestic cats given equimolar oral doses, oral prednisone produced ~4-fold lower "
                "plasma prednisolone AUC and lower Cmax than direct oral prednisolone administration (Center et al. "
                "2013 PMID:23473553), consistent with impaired oral absorption and/or reduced first-pass 11-keto "
                "reduction (the clinical PK study alone did not separate intestinal vs hepatic contributions)."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Neutral 11-ketosteroid scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK (0 parent conjugation flags, "
                "0 Tier-1/2 Phase I scanner alerts; estimated_logP = 3.254, estimated_TPSA = 91.67) — demonstrating "
                "that low Phase II conjugation-toxicity risk is orthogonal to pre-receptor prodrug bioactivation failure."
            ),
            "curated_mechanistic_hypothesis": (
                "Although feline and canine HSD11B1 share 8/8 (100%) active-site identity in PDB 1XU7 (including "
                "shared M126 and S177) and feline liver expresses abundant NADPH-supplying H6PD (50.75 vs 35.23 "
                "all_pcTPM in dog, PMID:15280030), primary feline liver in GSE162142 expresses 82.39-fold lower "
                "HSD11B1 all_pcTPM (7.0821 vs 583.4686) and 91.63-fold lower o_pcTPM (10.12 vs 927.62, q = 2.65e-8) "
                "than canine liver (whereas feline renal HSD11B1 is 49.07x higher than feline hepatic HSD11B1 by "
                "ratio-of-means o_pcTPM; paired cats 44.60x, 55.07x, 49.35x). This offers a testable hepatic "
                "first-pass transcriptomic bottleneck hypothesis — alongside unmeasured small-intestinal mucosal "
                "transport/metabolism — for lower feline plasma prednisolone exposure after oral prednisone."
            ),
        },
    },
    {
        "id": "dexamethasone",
        "name": "Dexamethasone",
        "drug_class": "Potent 9-alpha-fluoro, 16-alpha-methyl active glucocorticoid agonist (bypasses HSD11B1)",
        "primary_targets": ["NR3C1"],
        "pubchem_cid": 5743,
        "formula": "C22H29FO5",
        "connectivity_smiles": "CC1CC2C3CCC4=CC(=O)C=CC4(C3(C(CC2(C1(C(=O)CO)O)C)O)F)C",
        "isomeric_smiles": "C[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@@]4([C@]3([C@H](C[C@@]2([C@]1(C(=O)CO)O)C)O)F)C",
        "inchikey": "UREBDLICKHMUKA-CXSFZGCWSA-N",
        "expected_parent_tier": "LOW_FELINE_CONJUGATION_DEFICIENCY_RISK",
        "expected_parent_flags": [],
        "expected_metabolites_generated": 0,
        "expected_tier1_traps": 0,
        "expected_tier2_watches": 0,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "Active 11-beta-hydroxyl glucocorticoid used parenterally or orally in cats with severe malabsorptive "
                "enteropathy, acute vomiting, or lymphoma induction when oral prednisolone absorption is compromised; "
                "chronic use carries heightened feline diabetogenic risk (cross-referenced to Project 1c)."
            ),
            "published_feline_pk_or_clinical_studies": (
                "Well-documented feline glucocorticoid pharmacology and marked feline beta-cell insulin-resistance / "
                "glucosuria induction during repeated administration (Viviano 2022 PMID:35379498)."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK (0 parent flags, 0 Tier-1/2 Phase I alerts; "
                "estimated_logP = 3.728, estimated_TPSA = 94.83); cleared primarily via hepatic CYP3A 6-beta-"
                "hydroxylation and biliary excretion rather than UGT1A6/2B31 glucuronidation."
            ),
            "curated_mechanistic_hypothesis": (
                "Bypasses the feline hepatic HSD11B1 reduction bottleneck because C11 is already in the active "
                "11-beta-OH state (engaging conserved NR3C1 Asn564, 9/9 conserved) and 9-alpha-fluorination resists "
                "renal HSD11B2 oxidation, explaining reliable systemic potency in malabsorptive IBD/LGITL cats at "
                "the cost of stronger HPA suppression and islet-amyloid diabetogenic stress."
            ),
        },
    },
    {
        "id": "cyclosporine",
        "name": "Cyclosporine (Ciclosporin / Atopica for Cats)",
        "drug_class": "Cyclic undecapeptide calcineurin inhibitor (PPIA-PPP3CA ternary complex)",
        "primary_targets": ["PPIA", "PPP3CA", "ABCB1"],
        "pubchem_cid": 5284373,
        "formula": "C62H111N11O12",
        "connectivity_smiles": "CCC1C(=O)N(CC(=O)N(C(C(=O)NC(C(=O)N(C(C(=O)NC(C(=O)NC(C(=O)N(C(C(=O)N(C(C(=O)N(C(C(=O)N(C(C(=O)N1)C(C(C)CC=CC)O)C)C(C)C)C)CC(C)C)C)CC(C)C)C)C)C)CC(C)C)C)C(C)C)CC(C)C)C)C",
        "isomeric_smiles": "CC[C@H]1C(=O)N(CC(=O)N([C@H](C(=O)N[C@H](C(=O)N([C@H](C(=O)N[C@H](C(=O)N[C@@H](C(=O)N([C@H](C(=O)N([C@H](C(=O)N([C@H](C(=O)N([C@H](C(=O)N1)[C@@H]([C@H](C)C/C=C/C)O)C)C(C)C)C)CC(C)C)C)CC(C)C)C)C)C)CC(C)C)C)C(C)C)CC(C)C)C)C",
        "inchikey": "PMATZTZNYRCHOR-CGLBZJNRSA-N",
        "expected_parent_tier": "LOW_FELINE_CONJUGATION_DEFICIENCY_RISK",
        "expected_parent_flags": [],
        "expected_metabolites_generated": 0,
        "expected_tier1_traps": 0,
        "expected_tier2_watches": 0,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "FDA-approved feline oral microemulsion (Atopica for Cats; Roberts et al. 2014 PMID:24134659) and "
                "recommended second-line T-cell immunomodulator for steroid-refractory or diabetic feline IBD "
                "(Viviano 2022 PMID:35379498; Tham & Olivry 2024 PMID:38708551). Requires Toxoplasma gondii / "
                "FeLV / FIV screening (PMID:31480322) and vigilance against unmasking occult alimentary lymphoma "
                "or post-immunosuppression malignancy (PMID:19222830, PMID:25303015)."
            ),
            "published_feline_pk_or_clinical_studies": (
                "6-month daily oral dosing safety and PK characterized in cats (Roberts et al. 2014 PMID:24134659), "
                "exhibiting wide inter-individual oral bioavailability variability driven by intestinal and hepatic "
                "CYP3A + ABCB1 P-glycoprotein efflux (and strong ketoconazole/itraconazole CYP3A/P-gp inhibition)."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "N-methylated cyclic undecapeptide (MW 1202.61) scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK "
                "(0 parent conjugation flags, 0 Tier-1/2 Phase I alerts) — structurally free of phenolic, arylamine, "
                "or carboxylic-acid UGT/NAT2 traps."
            ),
            "curated_mechanistic_hypothesis": (
                "Both intracellular target interfaces — PPIA (10/10 in 1CWA) and PPP3CA (14/14 in 1MF8, including "
                "all 7/7 direct <= 3.5 A CsA contacts L312, V314, Y341, W342, P344, W352, F356) — are 100% "
                "conserved in Fca126 cat, and hepatic clearance relies on CYP3A hydroxylation/N-demethylation + "
                "biliary ABCB1 efflux rather than defective feline UGT1A6/2B31/NAT2; because Mealey & Burke 2015 "
                "(PMID:25660379) established the ABCB1 c.1930_1931delTC truncation in 1 phenotyped ivermectin-"
                "sensitive homozygote (plus 1 homozygote and 3 heterozygotes in non-phenotyped screening), altered "
                "cyclosporine exposure in homozygous or heterozygous carriers is a mechanistic P-gp extrapolation "
                "alongside documented feline CYP3A/P-gp DDIs."
            ),
        },
    },
    {
        "id": "tylosin",
        "name": "Tylosin",
        "drug_class": "16-membered macrolide antimicrobial used empirically in antibiotic-responsive enteropathy",
        "primary_targets": ["bacterial_50S_23S_rRNA_microbiome_stewardship_boundary", "ABCB1"],
        "pubchem_cid": 5280440,
        "formula": "C46H77NO17",
        "connectivity_smiles": "CCC1C(C=C(C=CC(=O)C(CC(C(C(C(CC(=O)O1)O)C)OC2C(C(C(C(O2)C)OC3CC(C(C(O3)C)O)(C)O)N(C)C)O)CC=O)C)C)COC4C(C(C(C(O4)C)O)OC)OC",
        "isomeric_smiles": "CC[C@@H]1[C@H](/C=C(/C=C/C(=O)[C@@H](C[C@@H]([C@@H]([C@H]([C@@H](CC(=O)O1)O)C)O[C@H]2[C@@H]([C@H]([C@@H]([C@H](O2)C)O[C@H]3C[C@@]([C@H]([C@@H](O3)C)O)(C)O)N(C)C)O)CC=O)C)\\C)CO[C@H]4[C@@H]([C@@H]([C@@H]([C@H](O4)C)O)OC)OC",
        "inchikey": "WBPYTXDJUQJLPQ-VMXQISHHSA-N",
        "expected_parent_tier": "LOW_FELINE_CONJUGATION_DEFICIENCY_RISK",
        "expected_parent_flags": [],
        "expected_metabolites_generated": 1,
        "expected_tier1_traps": 0,
        "expected_tier2_watches": 0,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "Used extra-label in veterinary chronic diarrhea/enteropathy protocols, but modern feline chronic "
                "enteropathy guidelines emphasize hydrolyzed or novel-protein dietary trials and microbiome "
                "stewardship before empirical antimicrobial courses (Marsilio et al. 2023 PMID:37130034)."
            ),
            "published_feline_pk_or_clinical_studies": (
                "Eliminated predominantly via biliary/fecal excretion in mammals; bitter oral taste frequently "
                "impairs feline compliance unless compounded in capsules, and controlled feline IBD RCTs are lacking."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "16-membered macrolactone glycoside (MW 916.10) scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK "
                "(0 parent flags, 0 Tier-1 traps, 0 Tier-2 watches). Technical transparency note: because the pure-"
                "Python SSSR ring perception bounds ring search at max_size = 8, the 16-membered macrolactone ester "
                "is cleaved in silico as an acyclic ester to 1 neutral aliphatic seco-acid candidate (C46H79NO18, "
                "n_metabolites_generated = 1), which triggers 0 aryl/fibrate UGT flags."
            ),
            "curated_mechanistic_hypothesis": (
                "Avoids feline UGT1A6, UGT2B31, and NAT2 conjugation bottlenecks (biliary/ABCB1 clearance) and "
                "lacks metronidazole's central neurotoxicity/genotoxicity hazard, though clinical restraint is "
                "governed by intestinal bile-acid dysbiosis and antimicrobial resistance stewardship."
            ),
        },
    },
    {
        "id": "mesalamine",
        "name": "Mesalamine (5-Aminosalicylic acid / 5-ASA)",
        "drug_class": "Human IBD mucosal aminosalicylate — TRIPLE FELINE CONJUGATION DEFICIENCY TRAP",
        "primary_targets": ["mucosal_PPARG_NFKB_salicylate_hazard"],
        "pubchem_cid": 4075,
        "formula": "C7H7NO3",
        "connectivity_smiles": "C1=CC(=C(C=C1N)C(=O)O)O",
        "isomeric_smiles": "C1=CC(=C(C=C1N)C(=O)O)O",
        "inchikey": "KBOPZPXVLCULAV-UHFFFAOYSA-N",
        "expected_parent_tier": "HIGH_RISK_CONCORDANT_METABOLIC_TRAP",
        "expected_parent_flags": [
            "UGT1A6_planar_or_polyphenol",
            "UGT2B31_acyl_or_glycine_carboxylate",
            "NAT2_arylamine_RBC_oxidant",
        ],
        "expected_metabolites_generated": 0,
        "expected_tier1_traps": 0,
        "expected_tier2_watches": 0,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "First-line human ulcerative colitis maintenance drug that should NOT be extrapolated casually from "
                "human IBD to domestic cats due to feline salicylate conjugation deficiency and oxidative "
                "erythrocyte/renal toxicity hazards."
            ),
            "published_feline_pk_or_clinical_studies": (
                "Lacks any controlled feline IBD efficacy or safety approval; veterinary toxicology classifies "
                "5-aminosalicylates under feline salicylate sensitivity (prolonged elimination, GI ulceration, "
                "methemoglobinemia/Heinz-body oxidative injury)."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Parent directly fires HIGH_RISK_CONCORDANT_METABOLIC_TRAP (ml_all_pathway_prob = 0.8721, "
                "ml_glucuronidation_prob = 0.7774) and simultaneously triggers ALL THREE feline structural pathway "
                "alerts: UGT1A6_planar_or_polyphenol (phenolic OH), UGT2B31_acyl_or_glycine_carboxylate (aryl-COOH; "
                "alongside limited feline ACSM glycine conjugation, Project 1 v2), and NAT2_arylamine_RBC_oxidant "
                "(para-aminophenol / primary arylamine core)."
            ),
            "curated_mechanistic_hypothesis": (
                "Mesalamine is a simultaneous 3-pathway feline ADME collision: (1) cats lack functional UGT1A6 "
                "and UGT2B31 for salicylate phenolic/acyl glucuronidation; (2) cats lack NAT2 (retaining only "
                "NAT1; FC-03), whereas humans clear 5-ASA extensively via intestinal/hepatic NAT N-acetylation to "
                "N-acetyl-5-ASA; and (3) unacetylated 5-aminosalicylate is a para-aminophenol redox-cycling "
                "quinoneimine precursor threatening sulfhydryl-rich feline hemoglobin."
            ),
        },
    },
    {
        "id": "sulfasalazine",
        "name": "Sulfasalazine",
        "drug_class": "Colonic azo-linked prodrug of mesalamine (5-ASA) + sulfapyridine — FELINE SALICYLATE/SULFONAMIDE HAZARD",
        "primary_targets": ["colonic_azoreduction_to_mesalamine_and_sulfapyridine"],
        "pubchem_cid": 5339,
        "formula": "C18H14N4O5S",
        "connectivity_smiles": "C1=CC=NC(=C1)NS(=O)(=O)C2=CC=C(C=C2)N=NC3=CC(=C(C=C3)O)C(=O)O",
        "isomeric_smiles": "C1=CC=NC(=C1)NS(=O)(=O)C2=CC=C(C=C2)N=NC3=CC(=C(C=C3)O)C(=O)O",
        "inchikey": "NCEXYHBECQHGNR-UHFFFAOYSA-N",
        "expected_parent_tier": "HIGH_RISK_MECHANISTIC_PATHWAY_ALERT",
        "expected_parent_flags": [
            "UGT1A6_planar_or_polyphenol",
            "UGT2B31_acyl_or_glycine_carboxylate",
            "RBC_direct_redox_oxidant",
        ],
        "expected_metabolites_generated": 0,
        "expected_tier1_traps": 0,
        "expected_tier2_watches": 0,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "Legacy human/canine colitis sulfonamide-salicylate azo-prodrug; generally avoided or used only "
                "with extreme salicylate-toxicity, keratoconjunctivitis sicca, and anemia precautions in cats."
            ),
            "published_feline_pk_or_clinical_studies": (
                "No controlled feline colitis RCTs; veterinary pharmacology warns that colonic bacterial "
                "azoreductases liberate systemic/mucosal 5-aminosalicylic acid (mesalamine) and sulfapyridine "
                "directly into a salicylate- and arylamine-intolerant species."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Intact parent directly triggers HIGH_RISK_MECHANISTIC_PATHWAY_ALERT across three structural "
                "pathways (UGT1A6_planar_or_polyphenol, UGT2B31_acyl_or_glycine_carboxylate, and "
                "RBC_direct_redox_oxidant on the salicylate-diazenyl core; note colonic microbial azoreduction "
                "-N=N- cleavage is outside hepatic CYP Phase I scanner operators and is explicitly linked to "
                "mesalamine [CID 4075])."
            ),
            "curated_mechanistic_hypothesis": (
                "Combines intact-parent salicylate/diazenyl alerts with quantitative colonic bacterial "
                "azoreduction into TWO feline NAT2/UGT bottleneck products simultaneously: mesalamine (C7H7NO3: "
                "UGT1A6 + UGT2B31 + NAT2 para-aminophenol trap) plus sulfapyridine (an arylamine sulfonamide "
                "normally cleared in humans by polymorphic NAT2 N-acetylation, completely absent in Felidae)."
            ),
        },
    },
]

# 15 verified existing corpus compounds cross-referenced for feline IBD / LGITL (0 duplicate rows added!)
EXISTING_CORPUS_IBD_CROSSREFS: list[dict[str, str]] = [
    {
        "id": "prednisolone",
        "ibd_lymphoma_role": "First-line active oral glucocorticoid backbone for feline IBD and alimentary small-cell lymphoma (LGITL)",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth. Active 11-beta-OH glucocorticoid engaging conserved NR3C1 (9/9) without "
            "requiring hepatic HSD11B1 reduction (~4x higher feline plasma prednisolone AUC than equimolar oral "
            "prednisone, Center et al. 2013 PMID:23473553); standard induction/maintenance partner with "
            "chlorambucil in feline LGITL (PMID:18241108, PMID:21041334, PMID:35379498)."
        ),
    },
    {
        "id": "budesonide",
        "ibd_lymphoma_role": "Locally active enteric glucocorticoid with high CYP3A/ABCB1 first-pass clearance",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical. Used extra-label in feline IBD/LGITL cats with diabetes mellitus or "
            "glucocorticoid-intolerant heart disease (Project 1b/1c), though systemic HPA-axis suppression still "
            "occurs in cats due to mucosal absorption and variable hepatic CYP3A / ABCB1 efflux (Viviano 2022 "
            "PMID:35379498)."
        ),
    },
    {
        "id": "chlorambucil",
        "ibd_lymphoma_role": "FIRST-LINE oral alkylating chemotherapy standard (+ prednisolone) for feline alimentary small-cell lymphoma & refractory IBD",
        "clinical_and_feline_adme_summary": (
            "Already in v1_vet_otc. Cornerstone oral protocol (pulsed high-dose or every-48-72h continuous dosing "
            "+ prednisolone) achieving long median remission/survival in feline gastrointestinal small-cell "
            "lymphoma (Kiselow et al. 2008 PMID:18241108; Stein et al. 2010 PMID:21041334; Paulin et al. 2018 "
            "PMID:30305106); requires CBC monitoring for delayed cumulative myelosuppression/thrombocytopenia and "
            "rare myoclonus."
        ),
    },
    {
        "id": "lomustine",
        "ibd_lymphoma_role": "Rescue nitrosourea alkylating agent for relapsed small-cell or intermediate/large-cell feline GI lymphoma",
        "clinical_and_feline_adme_summary": (
            "Already in v1_vet_otc. Lipophilic CYP-activated nitrosourea used in rescue feline GI lymphoma "
            "protocols; dose-limiting delayed feline neutropenia (nadir 7-28 days) and cumulative pulmonary/"
            "hepatic monitoring required."
        ),
    },
    {
        "id": "cyclophosphamide",
        "ibd_lymphoma_role": "Rescue / COP- or CHOP-protocol oxazaphosphorine alkylating prodrug for refractory or high-grade feline GI lymphoma",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical (C7H15Cl2N2O2P). Requires hepatic CYP2B/2C/3A 4-hydroxylation "
            "(intersecting feline CYP2C collapse, Project 1 v3) and carries myelosuppression plus sterile "
            "hemorrhagic cystitis precautions."
        ),
    },
    {
        "id": "vincristine",
        "ibd_lymphoma_role": "COP / CHOP mitotic-spindle Vinca alkaloid for intermediate/high-grade feline alimentary lymphoma",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical. Cleared almost exclusively via hepatic CYP3A and canalicular/"
            "intestinal ABCB1 P-glycoprotein efflux -> mechanistic P-gp loss-of-function toxicity hazard in "
            "homozygous ABCB1 c.1930_1931delTC mutant cats (Mealey & Burke 2015 PMID:25660379 identified the "
            "feline frameshift mutation and non-phenotyped population heterozygotes; specific vincristine toxicity "
            "and any intermediate heterozygote sensitivity represent mechanistic extrapolations from P-gp efflux "
            "loss) or during CYP3A/P-gp co-inhibition."
        ),
    },
    {
        "id": "doxorubicin",
        "ibd_lymphoma_role": "CHOP anthracycline for high-grade / large-cell feline alimentary lymphoma",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical. Canonical ABCB1 P-gp substrate (homozygous feline ABCB1 "
            "c.1930_1931delTC loss-of-function mechanistic watch extrapolated from PMID:25660379); in cats, "
            "cumulative nephrotoxicity (azotemic CKD progression) and myelosuppression/anorexia predominate "
            "alongside cardiac monitoring."
        ),
    },
    {
        "id": "methotrexate",
        "ibd_lymphoma_role": "Antifolate antimetabolite occasionally included in multi-agent lymphoma rescue protocols",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical. Primarily cleared unchanged by renal glomerular filtration + "
            "tubular secretion -> severe GI mucosal ulceration and myelotoxicity hazard in cats with comorbid "
            "IRIS Stage 2-4 CKD."
        ),
    },
    {
        "id": "azathioprine",
        "ibd_lymphoma_role": "CONTRAINDICATED / EXTREME MYELOSUPPRESSION HAZARD human/canine IBD thiopurine prodrug",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth. Converts to 6-mercaptopurine and cytotoxic 6-thioguanine nucleotides. "
            "Domestic cats exhibit markedly lower erythrocyte TPMT activity than dogs or humans (Foster et al. "
            "2000 PMID:11012121; White et al. 2000 PMID:11012112), polymorphic feline TPMT coding variants "
            "(Salavaggione et al. 2004 PMID:14610243), replicated lower hepatic and renal TPMT mRNA across "
            "GSE162142 & GSE43013, and severe life-threatening feline neutropenia/thrombocytopenia (Klar 2024 "
            "PMID:38662994; Viviano 2022 PMID:35379498; LeVine et al. 2024 PMID:38779941)."
        ),
    },
    {
        "id": "mercaptopurine",
        "ibd_lymphoma_role": "CONTRAINDICATED / SEVERE FELINE MYELOSUPPRESSION active thiopurine antimetabolite (6-MP)",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth. Direct TPMT substrate sharing azathioprine's severe feline bone-marrow "
            "aplasia/neutropenia hazard due to low feline TPMT activity and pharmacogenetic variability "
            "(PMID:11012121, PMID:11012112, PMID:14610243)."
        ),
    },
    {
        "id": "mycophenolic_acid",
        "ibd_lymphoma_role": "IMPDH lymphocyte inhibitor (active moiety of mycophenolate mofetil) — HIGH FELINE GI TOXICITY & UGT WATCH",
        "clinical_and_feline_adme_summary": (
            "Already in v1_vet_otc. Carries both phenolic OH and carboxylic acid functions; deficient feline "
            "phenolic/acyl glucuronidation impairs clearance (and enterohepatic MPAG cycling differs markedly from "
            "humans/dogs), associated clinically with dose-limiting hemorrhagic enterocolitis/diarrhea in cats "
            "(Viviano 2022 PMID:35379498; Rieder & Mischke 2018 PMID:29727898)."
        ),
    },
    {
        "id": "metronidazole",
        "ibd_lymphoma_role": "Nitroimidazole antimicrobial historically used in feline IBD — NEUROTOXICITY & STEWARDSHIP BOUNDARY",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth. Induces long-lasting feline gut microbiome/bile-acid dysbiosis, bitter-"
            "palatability ptyalism, reversible central vestibular neurotoxicity at elevated/prolonged doses, and "
            "lymphocyte DNA-damage concerns; modern ACVIM consensus favors dietary trials before empirical "
            "metronidazole (PMID:37130034)."
        ),
    },
    {
        "id": "ondansetron",
        "ibd_lymphoma_role": "5-HT3 receptor antagonist antiemetic for acute IBD/LGITL or chemotherapy-associated nausea",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth (0 Tier-1 / 0 Tier-2 native scanner alerts; its fused tricyclic "
            "carbazolone core lies outside the scanner's unfused mono-phenyl para-hydroxylation rule). Exhibits "
            "low oral bioavailability and short feline elimination half-life due to rapid hepatic CYP1A/2D/3A "
            "hydroxylation."
        ),
    },
    {
        "id": "maropitant",
        "ibd_lymphoma_role": "Feline-approved NK1R (TACR1) antagonist antiemetic (Cerenia) for chronic enteropathy & chemotherapy vomiting",
        "clinical_and_feline_adme_summary": (
            "Already in v1_vet_otc. TACR1 pocket 8/8 conserved (Project 1e); CYP2D/3A clearance with Tier-1 "
            "methoxybenzyl O-demethylation metabolite watch requiring hepatic dose caution in cholestatic/"
            "triaditis cats (Project 1f)."
        ),
    },
    {
        "id": "mirtazapine",
        "ibd_lymphoma_role": "Feline-approved transdermal/oral appetite stimulant & antiemetic adjunct (Mirataz)",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth. Critical nutritional support adjunct in weight-losing IBD/LGITL cats to "
            "prevent secondary feline hepatic lipidosis (Project 1f); lacks quaternary N+-glucuronidation in cats "
            "and requires 48h interval extension in comorbid CKD or hepatic disease."
        ),
    },
]

# Organometallic Co(III) coordination complex outside pure-organic parse_smiles() scope
ORGANOMETALLIC_CORRINOID_BOUNDARIES: list[dict[str, str]] = [
    {
        "id": "cyanocobalamin",
        "name": "Cyanocobalamin (Vitamin B12)",
        "pubchem_cid": "5311498",
        "formula": "C63H88CoN14O14P",
        "chemical_form": "Hexacoordinate Co(III) corrinoid organometallic complex (outside organic C/H/N/O/S/P/halogen SMILES parser scope)",
        "feline_status": "ESSENTIAL_SUPPORTIVE_THERAPY_ORAL_OR_SUBCUTANEOUS_VALIDATED_BY_2024_FELINE_RCT",
        "clinical_and_structural_evidence": (
            "Distal-ileal mucosal inflammation or T-cell lymphoma infiltration disrupts cubam (CUBN/AMN)-mediated "
            "intrinsic-factor-cobalamin endocytosis, making hypocobalaminemia a frequent, prognostically relevant "
            "complication of feline chronic enteropathy and LGITL (Hunt & Jugan 2021 PMID:33226151; Park et al. "
            "2026 PMID:42132356; Hanisch et al. 2018 PMID:30541171). High-dose oral cyanocobalamin normalizes "
            "serum cobalamin and methylmalonic acid comparably to parenteral subcutaneous administration — first "
            "reported retrospectively (Toresson et al. 2017 PMID:28128683) and directly confirmed in a prospective "
            "randomized oral-versus-subcutaneous cyanocobalamin clinical trial in hypocobalaminemic cats with "
            "chronic gastrointestinal disease or EPI (Chang et al. 2024 PMID:39268979; note that while ~1% "
            "receptor-independent passive mucosal diffusion is hypothesized by analogy to human studies, Chang et "
            "al. explicitly note the exact intestinal absorption mechanism of oral cobalamin in cats remains "
            "uncertain)."
        ),
    }
]


def _align_global(seq_a: str, seq_b: str) -> tuple[str, str, float]:
    from Bio.Align import PairwiseAligner, substitution_matrices

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    aln = aligner.align(seq_a, seq_b)[0]
    a_blocks, b_blocks = aln.aligned
    out_a: list[str] = []
    out_b: list[str] = []
    pa, pb = 0, 0
    for (as_, ae), (bs, be) in zip(a_blocks, b_blocks):
        if as_ > pa:
            out_a.append(seq_a[pa:as_])
            out_b.append("-" * (as_ - pa))
        if bs > pb:
            out_a.append("-" * (bs - pb))
            out_b.append(seq_b[pb:bs])
        out_a.append(seq_a[as_:ae])
        out_b.append(seq_b[bs:be])
        pa, pb = ae, be
    if pa < len(seq_a):
        out_a.append(seq_a[pa:])
        out_b.append("-" * (len(seq_a) - pa))
    if pb < len(seq_b):
        out_a.append("-" * (len(seq_b) - pb))
        out_b.append(seq_b[pb:])
    ga, gb = "".join(out_a), "".join(out_b)
    matches = sum(1 for x, y in zip(ga, gb) if x == y and x != "-")
    ident = round(100.0 * matches / max(len(seq_a), len(seq_b)), 2)
    return ga, gb, ident


def _map_human_sites(human_seq: str, other_seq: str, sites: list[int]) -> dict[int, tuple[int | None, str]]:
    ga, gb, _ = _align_global(human_seq, other_seq)
    res: dict[int, tuple[int | None, str]] = {}
    hi, oi = 0, 0
    site_set = set(sites)
    for ca, cb in zip(ga, gb):
        if ca != "-":
            hi += 1
        if cb != "-":
            oi += 1
        if ca != "-" and hi in site_set:
            res[hi] = (oi if cb != "-" else None, cb)
    return res


def _build_geo_audit_summary(p1g_cache: Path) -> dict[str, Any]:
    raw = json.loads((p1g_cache / "ibd_geo_manifest.json").read_text(encoding="utf-8"))
    series_classifications = [
        {
            "accession": "GSE137896",
            "n_samples": 6,
            "assay": "Non-coding RNA profiling by high throughput sequencing; Expression profiling by high throughput sequencing",
            "eligibility": "EXCLUDED",
            "reason": "In vitro feline panleukopenia virus (FPV) infection in F81 feline kidney cell line, not clinical intestinal IBD/LGITL tissue.",
        },
        {
            "accession": "GSE149881",
            "n_samples": 6,
            "assay": "Expression profiling by high throughput sequencing",
            "eligibility": "EXCLUDED",
            "reason": "Oral mucosal biopsies from feline chronic gingivostomatitis (FCGS), not gastrointestinal enteropathy or lymphoma.",
        },
        {
            "accession": "GSE152676",
            "n_samples": 24,
            "assay": "Expression profiling by high throughput sequencing",
            "eligibility": "EXCLUDED",
            "reason": "Mesenteric lymph node whole-transcriptome RNA-seq of natural feline coronavirus / feline infectious peritonitis (FIP), not chronic IBD or LGITL.",
        },
        {
            "accession": "GSE162148",
            "n_samples": 553,
            "assay": "Expression profiling by high throughput sequencing; ChIP-seq; ncRNA-seq",
            "eligibility": "EXCLUDED_FROM_DISEASE_BIOPSY_COHORTS_HEALTHY_SUBSERIES_GSE162142_USED_FOR_HEPATIC_RENAL_ADME",
            "reason": "Healthy multi-species BodyMap SuperSeries (whose feline/canine healthy organ subseries GSE162142 is analyzed below for hepatic/renal HSD11B1 & TPMT, without small-intestinal sampling).",
        },
        {
            "accession": "GSE182952",
            "n_samples": 70,
            "assay": "Genome binding/occupancy profiling by high throughput sequencing",
            "eligibility": "EXCLUDED",
            "reason": "Healthy 7-tissue feline histone-mark/CTCF ChIP-seq regulatory atlas, not IBD/LGITL mRNA-seq.",
        },
        {
            "accession": "GSE183300",
            "n_samples": 29,
            "assay": "Expression profiling by high throughput sequencing",
            "eligibility": "EXCLUDED",
            "reason": "Pan-species single-nucleus viral-entry (ACE2/TMPRSS2) atlas, not feline IBD or alimentary lymphoma.",
        },
        {
            "accession": "GSE195869",
            "n_samples": 3023,
            "assay": "Methylation profiling by high throughput sequencing",
            "eligibility": "EXCLUDED",
            "reason": "580-species comparative DNA methylation study, not feline intestinal RNA-seq.",
        },
        {
            "accession": "GSE223748",
            "n_samples": 15043,
            "assay": "Methylation profiling by array",
            "eligibility": "EXCLUDED",
            "reason": "Mammalian Methylation Consortium DNA methylation array, not feline intestinal RNA-seq.",
        },
        {
            "accession": "GSE230491",
            "n_samples": 29,
            "assay": "Expression profiling by high throughput sequencing",
            "eligibility": "EXCLUDED",
            "reason": "Oral mucosal RNA-seq of feline chronic gingivostomatitis (FCGS), not intestinal enteropathy or GI lymphoma.",
        },
    ]
    raw_summaries = set(raw.get("series_summaries", {}).keys())
    classified_acc = {s["accession"] for s in series_classifications}
    if raw_summaries != classified_acc:
        raise RuntimeError(f"GEO series classification mismatch: {raw_summaries} != {classified_acc}")

    return {
        "retrieval_date_utc": raw["retrieval_date_utc"],
        "database": raw["database"],
        "queries_executed": [
            {
                "query_id": q["query_id"],
                "term": q["term"],
                "querytranslation": q["querytranslation"],
                "errorlist": q.get("errorlist"),
                "warninglist": q.get("warninglist"),
                "total_gds_records_returned": q["count"],
            }
            for q in raw["queries"]
        ],
        "unique_gse_series_inspected_n": len(series_classifications),
        "series_classifications": series_classifications,
        "cached_healthy_baseline_organ_check": {
            "GSE162142_feline_organs_sampled": ["Kidney", "Liver", "Lung", "Spleen", "Skeletal-muscle", "Heart", "Adipose"],
            "GSE43013_feline_organs_sampled": ["Liver", "Kidney", "Brain"],
            "small_or_large_intestine_sampled_in_cached_baselines": False,
        },
        "eligible_primary_feline_ibd_or_lgitl_intestinal_rnaseq_series_n": 0,
        "conclusion": (
            "Across 18 Q1 and 4 Q2 NCBI GEO gds records (9 unique GSE series inspected as of 2026-12-20), 0 "
            "public primary clinical feline IBD or alimentary small-cell lymphoma intestinal-biopsy mRNA-seq "
            "cohorts were identified (whereas targeted proteomics/mass-spectrometry and DNA-sequencing studies "
            "exist outside GEO RNA-seq, e.g., PMID:32100916, PMID:34680385). No canine, murine, or human IBD "
            "transcriptome is substituted as surrogate feline intestinal mucosa; instead, systemic pre-receptor "
            "bioactivation (HSD11B1/H6PD/HSD11B2) and thiopurine detoxification (TPMT) are quantified directly "
            "from primary feline vs canine Liver and Kidney RNA-seq in GSE162142 and GSE43013."
        ),
    }


def _quantify_multiorgan_hsd11b1_tpmt(liver_cache: Path, p1f_cache: Path) -> dict[str, Any]:
    cat_gtf = parse_gtf_metadata_and_union_exon_bp(p1f_cache / "Felis_catus.Felis_catus_6.2.88.gtf.gz")
    dog_gtf = parse_gtf_metadata_and_union_exon_bp(p1f_cache / "Canis_familiaris.CanFam3.1.92.gtf.gz")
    cat90_gtf = parse_gtf_metadata_and_union_exon_bp(liver_cache / "Felis_catus_9.0.104.gtf.gz")

    ncbi_p1f_path = p1f_cache / "ncbi_gene_cat_dog_p1f.json"
    if not ncbi_p1f_path.exists():
        raise RuntimeError(f"Required NCBI Gene cat/dog symbol cache missing: {ncbi_p1f_path}")
    ncbi_p1f = json.loads(ncbi_p1f_path.read_text(encoding="utf-8"))
    if not ncbi_p1f.get("9685") or not ncbi_p1f.get("9615"):
        raise RuntimeError(f"Incomplete NCBI Gene cat/dog symbol cache: {ncbi_p1f_path}")

    cat_ent_sym = {
        gid: SYMBOL_ALIASES.get((v.get("name") or "").upper(), (v.get("name") or "").upper())
        for gid, v in ncbi_p1f["9685"].items()
    }
    dog_ent_sym = {
        gid: SYMBOL_ALIASES.get((v.get("name") or "").upper(), (v.get("name") or "").upper())
        for gid, v in ncbi_p1f["9615"].items()
    }

    def _load_e2ent(p: Path) -> dict[str, set[str]]:
        m: dict[str, set[str]] = {}
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            next(fh)
            for ln in fh:
                ps = ln.strip().split("\t")
                if len(ps) >= 5 and ps[4] == "EntrezGene":
                    m.setdefault(ps[0], set()).add(ps[3])
        return m

    cat_e2ent = _load_e2ent(liver_cache / "ensembl88_cat_entrez.tsv.gz")
    dog_e2ent = _load_e2ent(p1f_cache / "ensembl92_dog_entrez.tsv.gz")

    def _nuclear_pc_sym_map(gtf: dict, fb_gtf: dict, e2ent: dict, ent_sym: dict) -> dict[str, list[str]]:
        smap: dict[str, list[str]] = {}
        for eid, meta in gtf.items():
            if meta["biotype"] != "protein_coding" or meta["chrom"].upper() in ("MT", "CHRMT", "M"):
                continue
            sym = meta["sym"]
            if not sym and eid in fb_gtf and fb_gtf[eid]["sym"]:
                sym = fb_gtf[eid]["sym"]
            if not sym:
                for ent in sorted(e2ent.get(eid, ())):
                    cand = ent_sym.get(ent, "")
                    if cand and not cand.startswith("LOC"):
                        sym = cand
                        break
            if sym and not sym.startswith("LOC"):
                smap.setdefault(sym, []).append(eid)
        return smap

    cat_sym_pc = _nuclear_pc_sym_map(cat_gtf, cat90_gtf, cat_e2ent, cat_ent_sym)
    dog_sym_pc = _nuclear_pc_sym_map(dog_gtf, {}, dog_e2ent, dog_ent_sym)
    shared_1to1: dict[str, tuple[str, str]] = {
        sym: (cat_sym_pc[sym][0], dog_sym_pc[sym][0])
        for sym in sorted(set(cat_sym_pc.keys()) & set(dog_sym_pc.keys()))
        if len(cat_sym_pc[sym]) == 1 and len(dog_sym_pc[sym]) == 1
    }
    if len(shared_1to1) != 13751:
        raise RuntimeError(f"Expected 13,751 Project 1f shared 1:1 orthologs, got {len(shared_1to1)}")

    _, cat_162 = _load_gse162142_all_organs(liver_cache / "GSE162142_cat_exp.txt.gz")
    _, dog_162 = _load_gse162142_all_organs(liver_cache / "GSE162142_dog_exp.txt.gz")

    c43_lv_raw = _load_gse43013_files([liver_cache / f"GSM105500{i}_fca.lv.{i-3}.txt.gz" for i in (4, 5, 6)])
    d43_lv_raw = _load_gse43013_files([p1f_cache / "GSM1054992_caf.lv.1.txt.gz", p1f_cache / "GSM1054993_caf.lv.2.txt.gz"])
    c43_kd_raw = _load_gse43013_files([liver_cache / f"GSM105505{i}_fca.kd.{i-3}.txt.gz" for i in (4, 5, 6)])
    d43_kd_raw = _load_gse43013_files([p1f_cache / "GSM1055042_caf.kd.1.txt.gz", p1f_cache / "GSM1055043_caf.kd.2.txt.gz"])

    c43_id_universe = set.intersection(*(set(r.keys()) for r in c43_lv_raw + c43_kd_raw))
    d43_id_universe = set.intersection(*(set(r.keys()) for r in d43_lv_raw + d43_kd_raw))
    shared_1to1_43013 = {
        sym: (ce, de)
        for sym, (ce, de) in shared_1to1.items()
        if ce in c43_id_universe and de in d43_id_universe
    }
    if len(shared_1to1_43013) != 8768:
        raise RuntimeError(f"Expected 8,768 GSE43013 shared 1:1 orthologs, got {len(shared_1to1_43013)}")

    def _per_sample_all_pctpm(reps: list[dict[str, float]], gtf: dict[str, dict]) -> list[dict[str, float]]:
        out: list[dict[str, float]] = []
        for r in reps:
            pc_denom = sum(v for gid, v in r.items() if gtf.get(gid, {}).get("biotype") == "protein_coding")
            sc = 1e6 / pc_denom if pc_denom > 0 else 0.0
            out.append({gid: v * sc for gid, v in r.items()})
        return out

    organ_stats_162: dict[str, dict[str, Any]] = {}
    for org in ("liver", "kidney"):
        norm = normalize_four_arms(cat_162[org], dog_162[org], shared_1to1)
        c_op, d_op = norm["arms"]["o_pcTPM"]
        c_log = {g: [math.log2(s[g] + PRIMARY_PSEUDOCOUNT) for s in c_op] for g in shared_1to1}
        d_log = {g: [math.log2(s[g] + PRIMARY_PSEUDOCOUNT) for s in d_op] for g in shared_1to1}
        eb_all, eb_hyper = filtered_smyth_ebayes_two_group(c_log, d_log, min_mean_log2=-0.5)
        q_glob = bh_fdr_adjust({g: v["p_moderated"] for g, v in eb_all.items()})
        organ_stats_162[org] = {
            "norm": norm,
            "ebayes": eb_all,
            "ebayes_hyper": eb_hyper,
            "q_global": q_glob,
            "cat_all_pctpm": _per_sample_all_pctpm(cat_162[org], cat_gtf),
            "dog_all_pctpm": _per_sample_all_pctpm(dog_162[org], dog_gtf),
        }

    norm_43_lv = normalize_four_arms(c43_lv_raw, d43_lv_raw, shared_1to1_43013)
    norm_43_kd = normalize_four_arms(c43_kd_raw, d43_kd_raw, shared_1to1_43013)

    gene_rows: list[dict[str, Any]] = []
    for sym, role_desc, axis_tag in MULTI_ORGAN_PANEL_SPECS:
        if sym not in shared_1to1:
            raise RuntimeError(f"Expected {sym} in GSE162142 13,751 shared_1to1 orthologs")
        ce, de = shared_1to1[sym]
        org_payload: dict[str, Any] = {}
        unrounded_mc_op: dict[str, float] = {}
        unrounded_op_reps: dict[str, list[float]] = {}
        for org in ("liver", "kidney"):
            st = organ_stats_162[org]
            c_raw = [r.get(ce, 0.0) for r in cat_162[org]]
            d_raw = [r.get(de, 0.0) for r in dog_162[org]]
            c_ap = [r.get(ce, 0.0) for r in st["cat_all_pctpm"]]
            d_ap = [r.get(de, 0.0) for r in st["dog_all_pctpm"]]
            c_op_v = [r[sym] for r in st["norm"]["arms"]["o_pcTPM"][0]]
            d_op_v = [r[sym] for r in st["norm"]["arms"]["o_pcTPM"][1]]
            mc_ap, md_ap = statistics.mean(c_ap), statistics.mean(d_ap)
            mc_op, md_op = statistics.mean(c_op_v), statistics.mean(d_op_v)
            unrounded_mc_op[org] = mc_op
            unrounded_op_reps[org] = c_op_v

            four_arms: dict[str, Any] = {}
            for arm_name, (ca_list, da_list) in st["norm"]["arms"].items():
                mca = statistics.mean(r[sym] for r in ca_list)
                mda = statistics.mean(r[sym] for r in da_list)
                four_arms[arm_name] = {
                    "cat_mean": round(mca, 4),
                    "dog_mean": round(mda, 4),
                    "dog_over_cat_fold": round(mda / mca, 2) if mca > 1e-9 else None,
                    "cat_over_dog_fold": round(mca / mda, 2) if mda > 1e-9 else None,
                }

            eb = st["ebayes"][sym]
            org_payload[org] = {
                "cat_raw_tpm_reps": [round(x, 4) for x in c_raw],
                "dog_raw_tpm_reps": [round(x, 4) for x in d_raw],
                "cat_raw_tpm_mean": round(statistics.mean(c_raw), 4),
                "dog_raw_tpm_mean": round(statistics.mean(d_raw), 4),
                "cat_per_sample_all_pcTPM_reps": [round(x, 4) for x in c_ap],
                "dog_per_sample_all_pcTPM_reps": [round(x, 4) for x in d_ap],
                "cat_per_sample_all_pcTPM_mean": round(mc_ap, 4),
                "dog_per_sample_all_pcTPM_mean": round(md_ap, 4),
                "dog_over_cat_all_pcTPM_fold": round(md_ap / mc_ap, 2) if mc_ap > 1e-9 else None,
                "cat_o_pcTPM_reps": [round(x, 4) for x in c_op_v],
                "dog_o_pcTPM_reps": [round(x, 4) for x in d_op_v],
                "cat_o_pcTPM_mean": round(mc_op, 2),
                "dog_o_pcTPM_mean": round(md_op, 2),
                "dog_over_cat_o_pcTPM_fold": round(md_op / mc_op, 2) if mc_op > 1e-9 else None,
                "four_arm_o_pcTPM_sensitivity": four_arms,
                "smyth_log2_fc_cat_vs_dog_pseudocount_0p5": round(eb["log2_fc"], 4),
                "smyth_p_moderated": eb["p_moderated"],
                "smyth_q_global_13751": st["q_global"][sym],
            }

        in_43 = sym in shared_1to1_43013
        g43_info: dict[str, Any] = {
            "in_shared_8768_ensembl62_ortholog_set": in_43,
            "cat_id_present_in_gse43013_ensembl62": (ce in c43_id_universe),
            "dog_id_present_in_gse43013": (de in d43_id_universe),
            "dog_liver_raw_fpkm_reps": [round(r.get(de, 0.0), 3) for r in d43_lv_raw] if (de in d43_id_universe) else None,
            "dog_liver_raw_fpkm_mean": round(statistics.mean(r.get(de, 0.0) for r in d43_lv_raw), 2) if (de in d43_id_universe) else None,
            "dog_kidney_raw_fpkm_reps": [round(r.get(de, 0.0), 3) for r in d43_kd_raw] if (de in d43_id_universe) else None,
            "dog_kidney_raw_fpkm_mean": round(statistics.mean(r.get(de, 0.0) for r in d43_kd_raw), 2) if (de in d43_id_universe) else None,
        }
        if in_43:
            c43_l_op = [r[sym] for r in norm_43_lv["arms"]["o_pcTPM"][0]]
            d43_l_op = [r[sym] for r in norm_43_lv["arms"]["o_pcTPM"][1]]
            c43_k_op = [r[sym] for r in norm_43_kd["arms"]["o_pcTPM"][0]]
            d43_k_op = [r[sym] for r in norm_43_kd["arms"]["o_pcTPM"][1]]
            g43_info.update({
                "liver_cat_o_pcTPM_mean": round(statistics.mean(c43_l_op), 2),
                "liver_dog_o_pcTPM_mean": round(statistics.mean(d43_l_op), 2),
                "liver_dog_over_cat_o_pcTPM_fold": round(statistics.mean(d43_l_op) / max(statistics.mean(c43_l_op), 1e-9), 2),
                "kidney_cat_o_pcTPM_mean": round(statistics.mean(c43_k_op), 2),
                "kidney_dog_o_pcTPM_mean": round(statistics.mean(d43_k_op), 2),
                "kidney_dog_over_cat_o_pcTPM_fold": round(statistics.mean(d43_k_op) / max(statistics.mean(c43_k_op), 1e-9), 2),
            })
        else:
            g43_info["annotation_note"] = (
                f"Feline {ce} was introduced after Ensembl 62 and is absent from GSE43013 Cufflinks FPKM tables "
                f"(whereas canine {de} is present at {g43_info['dog_liver_raw_fpkm_mean']} FPKM in dog liver and "
                f"{g43_info['dog_kidney_raw_fpkm_mean']} FPKM in dog kidney)."
            )

        cat_kd_over_lv_allpc = round(
            org_payload["kidney"]["cat_per_sample_all_pcTPM_mean"]
            / max(org_payload["liver"]["cat_per_sample_all_pcTPM_mean"], 1e-9),
            2,
        )
        cat_kd_over_lv_opc = round(
            unrounded_mc_op["kidney"] / max(unrounded_mc_op["liver"], 1e-9),
            2,
        )

        gene_rows.append({
            "gene_symbol": sym,
            "axis_group": axis_tag,
            "functional_role": role_desc,
            "cat_ensembl_id_fc62": ce,
            "dog_ensembl_id_canfam31": de,
            "gse162142_liver_n3_vs_n3": org_payload["liver"],
            "gse162142_kidney_n3_vs_n3": org_payload["kidney"],
            "within_cat_kidney_over_liver_ratio": {
                "all_pcTPM_ratio": cat_kd_over_lv_allpc,
                "o_pcTPM_ratio": cat_kd_over_lv_opc,
                "paired_cat_o_pcTPM_ratios": [
                    round(kv / max(lv_v, 1e-9), 2)
                    for kv, lv_v in zip(unrounded_op_reps["kidney"], unrounded_op_reps["liver"])
                ],
            },
            "gse43013_replication_check": g43_info,
        })

    # Single-species feline expression disclosure for PPIA & AMN (unannotated 1:1 symbol in CanFam3.1 Ensembl 92)
    feline_only_disclosures: list[dict[str, Any]] = []
    for sym, note_txt in (
        ("PPIA", "Present in feline Ensembl 88 (ENSFCAG00000009159) but lacks a uniquely named 1:1 CanFam3.1 Ensembl 92 symbol entry; excluded from 13,751 cross-species o_pcTPM denominator."),
        ("AMN", "Present in feline Ensembl 88 (ENSFCAG00000025432) but lacks a uniquely named 1:1 CanFam3.1 Ensembl 92 symbol entry; excluded from 13,751 cross-species o_pcTPM denominator."),
    ):
        ce = cat_sym_pc[sym][0]
        lv_ap = [round(r.get(ce, 0.0), 4) for r in organ_stats_162["liver"]["cat_all_pctpm"]]
        kd_ap = [round(r.get(ce, 0.0), 4) for r in organ_stats_162["kidney"]["cat_all_pctpm"]]
        feline_only_disclosures.append({
            "gene_symbol": sym,
            "cat_ensembl_id_fc62": ce,
            "cat_liver_all_pcTPM_mean": round(statistics.mean(lv_ap), 2),
            "cat_kidney_all_pcTPM_mean": round(statistics.mean(kd_ap), 2),
            "note": note_txt,
        })

    return {
        "normalization_methodology": {
            "primary_estimator_1_all_pcTPM": (
                "Per-sample protein-coding rescaled TPM (each biological replicate rescaled independently over all "
                "protein_coding genes in its Ensembl 88 [cat] or Ensembl 92 [dog] GTF before taking species means — "
                "eliminating the 59.37% CanFam3.1 hepatic Rfam small-ncRNA dilution artifact documented in Project 1f)."
            ),
            "primary_estimator_2_four_arm_o_pcTPM": (
                "Project 1f 4-arm cross-species normalization over 13,751 uniquely symbol-matched nuclear 1:1 "
                "protein-coding orthologs in GSE162142 (8,768 in GSE43013 Ensembl 62): o_pcTPM, unweighted_tmm_o_pcTPM, "
                "mor_o_pcTPM, and top1pct_excluded_o_pcTPM, with Filtered Smyth (2004) empirical Bayes moderated t "
                "on log2(o_pcTPM + 0.5) and global 13,751-gene Benjamini-Hochberg FDR."
            ),
            "causal_boundary": (
                "Baseline hepatic and renal mRNA abundance establishes tissue-specific transcriptomic capacity in "
                "healthy cats versus dogs; it does not directly measure hepatic microsomal 11-beta-HSD1 enzymatic "
                "Vmax or unmeasured small-intestinal enterocyte first-pass metabolism/absorption."
            ),
        },
        "panel_quantification": gene_rows,
        "feline_only_ortholog_disclosures": feline_only_disclosures,
    }


def _evaluate_6_new_ibd_compounds(
    p1g_cache: Path | None, engine: FelinePharmacologyEngine
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    pubchem_cache: dict[str, Any] = {}
    if p1g_cache is not None and (p1g_cache / "ibd_pubchem_6compounds.json").exists():
        pubchem_cache = json.loads((p1g_cache / "ibd_pubchem_6compounds.json").read_text(encoding="utf-8"))

    for req_p in (P1F_JSON, P1D_JSON, P1E_JSON):
        if not req_p.exists():
            raise FileNotFoundError(f"Required prior Phase 2 extension missing: {req_p}")

    base_161 = build_161_compound_library()
    p1f_entries = json.loads(P1F_JSON.read_text(encoding="utf-8"))["fhl_clinical_and_nutritional_pharmacology_triage"]["compounds"]
    p1d_entries = json.loads(P1D_JSON.read_text(encoding="utf-8"))["oscc_pharmacology_triage"]["compounds"]
    p1e_entries = json.loads(P1E_JSON.read_text(encoding="utf-8"))["fic_pharmacology_triage"]["compounds"]

    seen_exact_ids: set[str] = set()
    seen_norm_ids: set[str] = set()
    seen_cids: dict[int, str] = {}
    existing_wl_hashes: dict[str, str] = {}
    conflicts_found = 0

    for c in base_161:
        cid = c["id"]
        norm = cid.replace("_benchmark", "").lower()
        if cid in seen_exact_ids or norm in seen_norm_ids:
            conflicts_found += 1
            raise ValueError(f"Base duplicate ID: {cid}")
        seen_exact_ids.add(cid)
        seen_norm_ids.add(norm)
        wh = wl_canonical_graph_hash(parse_smiles(c["smiles"]))
        if wh in existing_wl_hashes:
            conflicts_found += 1
            raise ValueError(f"Base WL graph collision: {cid} vs {existing_wl_hashes[wh]}")
        existing_wl_hashes[wh] = cid

    for ext_name, entries in (("p1f", p1f_entries), ("p1d", p1d_entries), ("p1e", p1e_entries)):
        for entry in entries:
            cid = entry["id"]
            norm = cid.replace("_benchmark", "").lower()
            if cid in seen_exact_ids or norm in seen_norm_ids:
                conflicts_found += 1
                raise ValueError(f"{ext_name} duplicate ID: {cid}")
            seen_exact_ids.add(cid)
            seen_norm_ids.add(norm)
            pcid = int(entry["pubchem_cid"])
            if pcid in seen_cids:
                conflicts_found += 1
                raise ValueError(f"{ext_name} duplicate PubChem CID {pcid}: {cid}")
            seen_cids[pcid] = cid
            smi = entry.get("connectivity_smiles") or entry.get("smiles")
            wh = wl_canonical_graph_hash(parse_smiles(smi))
            if wh in existing_wl_hashes:
                conflicts_found += 1
                raise ValueError(f"{ext_name} WL graph collision: {cid} vs {existing_wl_hashes[wh]}")
            existing_wl_hashes[wh] = cid

    prior_total_n = len(existing_wl_hashes)
    if prior_total_n != 181:
        raise RuntimeError(f"Expected 181 unique prior corpus compounds (161+8+6+6), got {prior_total_n}")

    records: list[dict[str, Any]] = []
    for spec in NEW_IBD_COMPOUND_SPECS:
        cid = spec["id"]
        norm = cid.replace("_benchmark", "").lower()
        pcid = int(spec["pubchem_cid"])
        if cid in seen_exact_ids or norm in seen_norm_ids:
            conflicts_found += 1
            raise ValueError(f"Compound ID overlap on {cid}")
        if pcid in seen_cids:
            conflicts_found += 1
            raise ValueError(f"PubChem CID overlap on {cid}: {pcid}")

        if pubchem_cache:
            pc = pubchem_cache[cid]
            if pc["pubchem_cid"] != pcid or pc["molecular_formula"] != spec["formula"] or pc["inchikey"] != spec["inchikey"]:
                raise ValueError(f"PubChem metadata mismatch on {cid}: {pc}")

        mol_conn = parse_smiles(spec["connectivity_smiles"])
        mol_iso = parse_smiles(spec["isomeric_smiles"])
        if mol_conn.hill_formula() != spec["formula"] or mol_iso.hill_formula() != spec["formula"]:
            raise ValueError(f"Hill formula mismatch on {cid}: {mol_conn.hill_formula()} / {mol_iso.hill_formula()}")
        wl_hash = wl_canonical_graph_hash(mol_conn)
        if wl_hash != wl_canonical_graph_hash(mol_iso):
            raise ValueError(f"Connectivity vs isomeric graph mismatch on {cid}")
        if wl_hash in existing_wl_hashes:
            conflicts_found += 1
            raise ValueError(f"WL graph overlap on {cid} vs {existing_wl_hashes[wl_hash]}")

        seen_exact_ids.add(cid)
        seen_norm_ids.add(norm)
        seen_cids[pcid] = cid
        existing_wl_hashes[wl_hash] = cid

        parent_only = score_molgraph_mechanistic(mol_conn, engine)
        cli_eval = engine.score_smiles(
            spec["connectivity_smiles"],
            name=spec["name"],
            expected_formula=spec["formula"],
            check_metabolites=True,
        )
        scan_conn = scan_compound_prometabolites(
            spec["connectivity_smiles"], spec["name"], engine, include_tier2_para_hydroxylation=True
        )
        scan_iso = scan_compound_prometabolites(
            spec["isomeric_smiles"], spec["name"], engine, include_tier2_para_hydroxylation=True
        )
        if (
            scan_conn["n_tier1_hidden_traps"] != scan_iso["n_tier1_hidden_traps"]
            or scan_conn["n_tier2_para_hydroxylation_watches"] != scan_iso["n_tier2_para_hydroxylation_watches"]
            or scan_conn["n_metabolites_generated"] != scan_iso["n_metabolites_generated"]
        ):
            raise ValueError(f"Stereochemical vs connectivity scanner divergence on {cid}")
        if parent_only["risk_tier"] != spec["expected_parent_tier"]:
            raise ValueError(f"Unexpected parent tier on {cid}: {parent_only['risk_tier']}")
        if list(parent_only["triggered_flags"]) != spec["expected_parent_flags"]:
            raise ValueError(f"Unexpected parent flags on {cid}: {parent_only['triggered_flags']}")
        if scan_conn["n_metabolites_generated"] != spec["expected_metabolites_generated"]:
            raise ValueError(f"Unexpected n_metabolites_generated on {cid}: {scan_conn['n_metabolites_generated']}")
        if scan_conn["n_tier1_hidden_traps"] != spec["expected_tier1_traps"]:
            raise ValueError(f"Tier-1 mismatch on {cid}: {scan_conn['n_tier1_hidden_traps']}")
        if scan_conn["n_tier2_para_hydroxylation_watches"] != spec["expected_tier2_watches"]:
            raise ValueError(f"Tier-2 mismatch on {cid}: {scan_conn['n_tier2_para_hydroxylation_watches']}")

        if scan_conn["parent_scored_non_high_risk_but_tier1_metabolite_unmasks_trap"]:
            p_cat = "TIER1_HIDDEN_PRO_METABOLITE_BLINDSPOT"
            eff_tier = "HIGH_RISK_PHASE1_PRODRUG_METABOLIC_TRAP"
        elif scan_conn["n_tier1_hidden_traps"] > 0:
            p_cat = "TIER1_METABOLITE_AMPLIFIER"
            eff_tier = parent_only["risk_tier"]
        elif scan_conn["n_tier2_para_hydroxylation_watches"] > 0:
            p_cat = "TIER2_OXIDATIVE_WATCH"
            eff_tier = parent_only["risk_tier"]
        elif parent_only["triggered_flags"] or parent_only["risk_tier"] != "LOW_FELINE_CONJUGATION_DEFICIENCY_RISK":
            p_cat = "PARENT_DIRECTLY_FLAGGED"
            eff_tier = parent_only["risk_tier"]
        else:
            p_cat = "CLEAN_PARENT_AND_PHASE1"
            eff_tier = parent_only["risk_tier"]

        records.append({
            "id": cid,
            "name": spec["name"],
            "drug_class": spec["drug_class"],
            "primary_targets": list(spec["primary_targets"]),
            "pubchem_cid": pcid,
            "formula": spec["formula"],
            "mw": round(float(parent_only["mw"]), 2),
            "inchikey": spec["inchikey"],
            "connectivity_smiles": spec["connectivity_smiles"],
            "isomeric_smiles": spec["isomeric_smiles"],
            "wl_graph_sha256": wl_hash,
            "parent_only_prediction": {
                "parent_risk_tier": parent_only["risk_tier"],
                "parent_triggered_flags": list(parent_only["triggered_flags"]),
                "inferred_ionic_class": cli_eval["descriptors"]["inferred_ionic_class"],
                "estimated_logP": round(float(cli_eval["descriptors"]["est_logp"]), 3),
                "estimated_TPSA": round(float(cli_eval["descriptors"]["est_tpsa"]), 2),
                "likely_renal_clearance_ckd_adjust_flag": bool(
                    cli_eval["predictions"]["likely_renal_clearance_ckd_adjust_flag"]
                ),
                "ml_all_pathway_prob": round(float(parent_only["ml_all_pathway_prob"]), 4),
                "ml_glucuronidation_prob": round(float(parent_only["ml_glucuronidation_prob"]), 4),
            },
            "phase1_prometabolite_prediction": {
                "effective_risk_tier": eff_tier,
                "prometabolite_category": p_cat,
                "n_metabolites_generated": scan_conn["n_metabolites_generated"],
                "n_tier1_hidden_traps": scan_conn["n_tier1_hidden_traps"],
                "n_tier2_oxidative_watches": scan_conn["n_tier2_para_hydroxylation_watches"],
                "unmasked_flags": [],
                "tier1_reactions": [],
                "tier2_reactions": [],
                "connectivity_vs_isomeric_invariant": True,
            },
            "evidence_tiers": dict(spec["evidence_tiers"]),
        })

    non_overlap_summary = {
        "prior_base_library_n": len(base_161),
        "prior_project1f_extension_n": len(p1f_entries),
        "prior_project1d_extension_n": len(p1d_entries),
        "prior_project1e_extension_n": len(p1e_entries),
        "prior_total_n": prior_total_n,
        "project1g_new_compounds_n": len(records),
        "new_total_unique_corpus_n": len(existing_wl_hashes),
        "overlap_checked_by": ["canonical_id", "normalized_id", "wl_canonical_graph_sha256", "pubchem_cid"],
        "duplicate_conflicts_found": conflicts_found,
    }
    return records, non_overlap_summary


def build_ibd_lymphoma_artifact(p1g_cache: Path, liver_cache: Path, p1f_cache: Path) -> dict[str, Any]:
    orth_raw = json.loads((p1g_cache / "ibd_orthologs_4species.json").read_text(encoding="utf-8"))
    all_lit_candidates = json.loads((p1g_cache / "ibd_pubmed_candidates.json").read_text(encoding="utf-8"))

    target_audits: list[dict[str, Any]] = []
    by_category_counts: dict[str, list[int]] = {}

    for spec in IBD_LYMPHOMA_TARGET_SPECS:
        g = spec["gene"]
        recs = orth_raw[g]
        h_rec, c_rec, d_rec, m_rec = recs["human"], recs["cat"], recs["dog"], recs["mouse"]
        h_seq, c_seq, d_seq, m_seq = h_rec["sequence"], c_rec["sequence"], d_rec["sequence"], m_rec["sequence"]

        if h_rec["accession"] != spec["pinned_human_accession"] or len(h_seq) != spec["pinned_human_length"]:
            raise ValueError(f"Pinned human RefSeq mismatch on {g}: {h_rec['accession']} len={len(h_seq)}")
        if g == "AMN" and m_rec["accession"] != "NP_291081.2":
            raise ValueError(f"Expected true murine Amn NP_291081.2 (GeneID 93835), got {m_rec['accession']}")

        for sp_k, r in (("human", h_rec), ("cat", c_rec), ("dog", d_rec), ("mouse", m_rec)):
            recomputed_sha = hashlib.sha256(r["sequence"].encode("ascii")).hexdigest()
            if recomputed_sha != r["sequence_sha256"]:
                raise ValueError(f"Corrupted sequence SHA-256 on {g}/{sp_k}")

        _, _, id_hc = _align_global(h_seq, c_seq)
        _, _, id_hd = _align_global(h_seq, d_seq)
        _, _, id_hm = _align_global(h_seq, m_seq)
        _, _, id_cd = _align_global(c_seq, d_seq)

        positions = [s[0] for s in spec["sites"]]
        c_map = _map_human_sites(h_seq, c_seq, positions)
        d_map = _map_human_sites(h_seq, d_seq, positions)
        m_map = _map_human_sites(h_seq, m_seq, positions)

        site_rows: list[dict[str, Any]] = []
        n_cat_same = 0
        n_cat_dog_same = 0
        sub_counts: dict[str, list[int]] = {}

        for pos, exp_aa, struct_label, cat_tag, role_label in spec["sites"]:
            actual_h = h_seq[pos - 1]
            if actual_h != exp_aa:
                raise ValueError(f"Human residue assertion failed on {g} pos {pos}: expected {exp_aa}, got {actual_h}")
            c_pos, c_aa = c_map[pos]
            d_pos, d_aa = d_map[pos]
            m_pos, m_aa = m_map[pos]
            same_cat = (actual_h == c_aa)
            same_cat_dog = (c_aa == d_aa and c_aa != "-")
            if same_cat:
                n_cat_same += 1
            if same_cat_dog:
                n_cat_dog_same += 1

            for dmap in (sub_counts, by_category_counts):
                dmap.setdefault(cat_tag, [0, 0])
                dmap[cat_tag][1] += 1
                if same_cat:
                    dmap[cat_tag][0] += 1

            site_rows.append({
                "human_pos_1based": pos,
                "human_aa": actual_h,
                "structural_coord": struct_label,
                "domain_category": cat_tag,
                "functional_role": role_label,
                "cat_fca126_pos_1based": c_pos,
                "cat_aa": c_aa,
                "dog_pos_1based": d_pos,
                "dog_aa": d_aa,
                "mouse_pos_1based": m_pos,
                "mouse_aa": m_aa,
                "conserved_human_to_cat": same_cat,
                "conserved_cat_to_dog": same_cat_dog,
                "substitution_human_to_cat": None if same_cat else f"{actual_h}{pos}{c_aa} (cat pos {c_pos})",
            })

        target_audits.append({
            "gene": g,
            "protein_name": spec["protein_name"],
            "functional_axis": spec["functional_axis"],
            "therapeutic_context": spec["therapeutic_context"],
            "coordinate_convention_note": spec["coordinate_convention_note"],
            "ortholog_provenance": {
                sp_k: {
                    "accession": recs[sp_k]["accession"],
                    "organism": recs[sp_k]["organism"],
                    "taxid": recs[sp_k]["taxid"],
                    "definition": recs[sp_k]["definition"],
                    "length_aa": recs[sp_k]["length"],
                    "curated_status": recs[sp_k]["curated_status"],
                    "low_quality_flag": recs[sp_k]["low_quality_flag"],
                    "sequence_sha256": recs[sp_k]["sequence_sha256"],
                }
                for sp_k in ("human", "cat", "dog", "mouse")
            },
            "full_protein_identity_pct": {
                "human_vs_cat_fca126": id_hc,
                "human_vs_dog": id_hd,
                "human_vs_mouse": id_hm,
                "cat_vs_dog": id_cd,
            },
            "human_to_cat_conservation_total": f"{n_cat_same}/{len(site_rows)}",
            "cat_to_dog_conservation_total": f"{n_cat_dog_same}/{len(site_rows)}",
            "human_to_cat_conservation_by_domain": {
                k: {"conserved": v[0], "total": v[1], "ratio_str": f"{v[0]}/{v[1]}"}
                for k, v in sub_counts.items()
            },
            "site_alignments": site_rows,
        })

    geo_summary = _build_geo_audit_summary(p1g_cache)
    multiorgan_omics = _quantify_multiorgan_hsd11b1_tpmt(liver_cache, p1f_cache)
    engine = FelinePharmacologyEngine()
    new_compounds, non_overlap_summary = _evaluate_6_new_ibd_compounds(p1g_cache, engine)

    base_by_id = {c["id"]: c for c in build_161_compound_library()}
    verified_xrefs: list[dict[str, Any]] = []
    for xr in EXISTING_CORPUS_IBD_CROSSREFS:
        if xr["id"] not in base_by_id:
            raise RuntimeError(f"Cross-referenced compound {xr['id']} missing from base 161 library")
        bc = base_by_id[xr["id"]]
        verified_xrefs.append({
            "id": xr["id"],
            "name": bc["name"],
            "existing_source_panel": bc["source"],
            "formula": bc["formula"],
            "ibd_lymphoma_role": xr["ibd_lymphoma_role"],
            "clinical_and_feline_adme_summary": xr["clinical_and_feline_adme_summary"],
        })

    hsd_row = next(r for r in multiorgan_omics["panel_quantification"] if r["gene_symbol"] == "HSD11B1")
    tpmt_row = next(r for r in multiorgan_omics["panel_quantification"] if r["gene_symbol"] == "TPMT")

    draft_doc: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "project": "Project 1g — Feline Chronic Enteropathy (IBD) vs. Low-Grade Alimentary T-Cell Lymphoma (LGITL / SCL) Target Genomics, Hepatic HSD11B1/TPMT Transcriptomics & Enteric Pharmacology Triage",
        "purpose_context": (
            "Open, non-commercial veterinary comparative gastroenterology, oncology, and species-aware feline "
            "clinical pharmacology synthesis created under the NioLiv / Feline Conjectures initiative for domestic "
            "cat health and welfare."
        ),
        "reproducibility_environment": REPRODUCIBILITY_LOCK_SPEC,
        "alignment_methodology": {
            "algorithm": "Biopython PairwiseAligner global alignment",
            "substitution_matrix": "BLOSUM62",
            "open_gap_score": -10.0,
            "extend_gap_score": -0.5,
            "feline_reference_assembly_proteins": "F.catus_Fca126_mat1.0 NCBI RefSeq",
            "total_ortholog_records_verified": 32,
            "total_human_positions_audited": sum(v[1] for v in by_category_counts.values()),
        },
        "headline_findings": {
            "human_to_cat_conservation_by_domain_category": {
                k: {"conserved": v[0], "total": v[1], "ratio_str": f"{v[0]}/{v[1]}"}
                for k, v in by_category_counts.items()
            },
            "hsd11b1_hepatic_bioactivation_bottleneck": {
                "cat_vs_dog_1XU7_active_site_identity": "8/8 (100.0%; shared M126 and S177)",
                "gse162142_liver_cat_all_pcTPM_mean": hsd_row["gse162142_liver_n3_vs_n3"]["cat_per_sample_all_pcTPM_mean"],
                "gse162142_liver_dog_all_pcTPM_mean": hsd_row["gse162142_liver_n3_vs_n3"]["dog_per_sample_all_pcTPM_mean"],
                "dog_over_cat_liver_all_pcTPM_fold": hsd_row["gse162142_liver_n3_vs_n3"]["dog_over_cat_all_pcTPM_fold"],
                "gse162142_liver_cat_o_pcTPM_mean": hsd_row["gse162142_liver_n3_vs_n3"]["cat_o_pcTPM_mean"],
                "gse162142_liver_dog_o_pcTPM_mean": hsd_row["gse162142_liver_n3_vs_n3"]["dog_o_pcTPM_mean"],
                "dog_over_cat_liver_o_pcTPM_fold": hsd_row["gse162142_liver_n3_vs_n3"]["dog_over_cat_o_pcTPM_fold"],
                "within_cat_kidney_over_liver_o_pcTPM_ratio": hsd_row["within_cat_kidney_over_liver_ratio"]["o_pcTPM_ratio"],
                "smyth_q_global_13751": hsd_row["gse162142_liver_n3_vs_n3"]["smyth_q_global_13751"],
            },
            "tpmt_two_cohort_lower_feline_expression": {
                "gse162142_liver_dog_over_cat_o_pcTPM_fold": tpmt_row["gse162142_liver_n3_vs_n3"]["dog_over_cat_o_pcTPM_fold"],
                "gse43013_liver_dog_over_cat_o_pcTPM_fold": tpmt_row["gse43013_replication_check"]["liver_dog_over_cat_o_pcTPM_fold"],
                "gse162142_kidney_dog_over_cat_o_pcTPM_fold": tpmt_row["gse162142_kidney_n3_vs_n3"]["dog_over_cat_o_pcTPM_fold"],
                "gse43013_kidney_dog_over_cat_o_pcTPM_fold": tpmt_row["gse43013_replication_check"]["kidney_dog_over_cat_o_pcTPM_fold"],
            },
            "cubn_3KQ4_structural_divergence_in_cat": [
                "CUB6 N1101E (cat E1098: direct IF contact, 2.90 A)",
                "CUB6 Y1102C (cat C1099: direct side-chain IF H-bond contact, 3.04 A)",
                "CUB6 T1104A (cat A1101: direct side-chain IF contact, 3.32 A)",
                "CUB6 Q1147F (cat F1144: direct side-chain IF contact, 3.02 A)",
                "CUB6 I1148F (cat F1145: backbone-carbonyl Ca2+ [2.30 A] & direct side-chain IF contact [3.27 A])",
                "CUB6 D1149G (cat G1146: backbone-carbonyl Ca2+ ligand [2.28 A])",
            ],
            "eligible_primary_feline_ibd_or_lgitl_geo_rnaseq_series": 0,
            "new_non_overlapping_compounds_added": len(new_compounds),
            "prior_corpus_compounds": non_overlap_summary["prior_total_n"],
            "expanded_total_unique_corpus_compounds": non_overlap_summary["new_total_unique_corpus_n"],
            "existing_corpus_ibd_cross_references_n": len(verified_xrefs),
            "new_direct_triple_pathway_salicylate_alerts": ["mesalamine", "sulfasalazine"],
        },
        "verified_literature_manifest": {},
        "comparative_target_genomics": target_audits,
        "geo_feline_ibd_lymphoma_omics_audit": geo_summary,
        "multiorgan_hsd11b1_tpmt_transcriptomics": multiorgan_omics,
        "ibd_lymphoma_pharmacology_triage": {
            "non_overlap_audit": non_overlap_summary,
            "compounds": new_compounds,
            "cross_referenced_existing_corpus_compounds": verified_xrefs,
            "organometallic_corrinoid_boundaries": ORGANOMETALLIC_CORRINOID_BOUNDARIES,
        },
    }

    # Populate verified_literature_manifest strictly with every PMID cited across JSON or rendered Markdown!
    tmp_json_str = json.dumps(draft_doc)
    tmp_md_str = render_markdown(draft_doc)
    cited_pmids = sorted(set(re.findall(r"PMID:(\d+)", tmp_json_str)) | set(re.findall(r"PMID:(\d+)", tmp_md_str)))
    missing_pmids = [p for p in cited_pmids if p not in all_lit_candidates]
    if missing_pmids:
        raise RuntimeError(f"Unverified PMIDs cited in Project 1g without cached PubMed record: {missing_pmids}")
    draft_doc["verified_literature_manifest"] = {p: all_lit_candidates[p] for p in cited_pmids}
    return draft_doc


def render_markdown(doc: dict[str, Any]) -> str:
    hf = doc["headline_findings"]
    hsd = hf["hsd11b1_hepatic_bioactivation_bottleneck"]
    tpmt_h = hf["tpmt_two_cohort_lower_feline_expression"]
    geo = doc["geo_feline_ibd_lymphoma_omics_audit"]
    mo = doc["multiorgan_hsd11b1_tpmt_transcriptomics"]
    ph = doc["ibd_lymphoma_pharmacology_triage"]

    lines: list[str] = [
        "# Project 1g — Feline Chronic Inflammatory Enteropathy (`IBD`) vs. Low-Grade Alimentary T-Cell Lymphoma (`LGITL` / `SCL`) Target Genomics, Multi-Organ `HSD11B1`/`TPMT` Transcriptomics & Enteric Pharmacology Triage",
        "",
        f"> **Schema Version:** `{doc['schema_version']}` | **Program:** *Feline Conjectures* (a creation of the **NioLiv** project)  ",
        "> **Altruistic Purpose & Clinical Boundary:** Open, non-commercial veterinary comparative gastroenterology, oncology, and species-aware feline clinical pharmacology synthesis for domestic cats (*Felis catus*). Computational target conservation, healthy baseline hepatic/renal transcriptomics, and structural ADME alerts generate testable research hypotheses and highlight feline toxicologic contraindications — they do **not** replace ACVIM consensus diagnostic workups ([Marsilio et al. 2023, PMID:37130034](https://pubmed.ncbi.nlm.nih.gov/37130034/)) or veterinary clinical judgment.",
        "",
        "---",
        "",
        "## 1. Executive Summary: Four Translational Findings in Feline Enteropathy & GI Lymphoma",
        "",
        "Differentiating and treating feline chronic inflammatory enteropathy (`IBD` / lymphocytic-plasmacytic enteritis) versus low-grade intestinal T-cell lymphoma (`LGITL` / alimentary small-cell lymphoma `SCL`) sits at the core of geriatric feline internal medicine ([PMID:37130034](https://pubmed.ncbi.nlm.nih.gov/37130034/), [PMID:33692440](https://pubmed.ncbi.nlm.nih.gov/33692440/), [PMID:30305106](https://pubmed.ncbi.nlm.nih.gov/30305106/)). Integrating 4-species `F.catus_Fca126_mat1.0` RefSeq alignments (`32` protein records across `8` targets), a dated NCBI GEO enteric omics audit, primary feline vs. canine `GSE162142`/`GSE43013` multi-organ transcriptomics, and deterministic Phase I/II ADME triage uncovers four headline findings:",
        "",
        f"1. **An `{hsd['dog_over_cat_liver_all_pcTPM_fold']}x` (`all_pcTPM`) / `{hsd['dog_over_cat_liver_o_pcTPM_fold']}x` (`o_pcTPM`) Primary Feline Hepatic `HSD11B1` Transcript Deficit Offers a Testable Hepatic Hypothesis for Poor Oral `Prednisone` Bioactivation in Cats:**",
        "   - Domestic cats achieve `~4-fold` lower plasma `prednisolone` AUC (and lower `Cmax`) after oral `prednisone` than after equimolar oral `prednisolone` ([Center et al. 2013, PMID:23473553](https://pubmed.ncbi.nlm.nih.gov/23473553/)). In `PDB 1XU7`, feline and canine `HSD11B1` share **`8/8 = 100.0%` active-site residue identity** (both carnivores carry `M126` and `S177`), and primary feline liver expresses abundant ER-luminal `NADPH`-generating **`H6PD`** (`50.75` vs. `35.23 all_pcTPM` in dog; [Atanasov et al. 2004, PMID:15280030](https://pubmed.ncbi.nlm.nih.gov/15280030/)).",
        f"   - Instead, primary feline liver in `GSE162142` expresses **`{hsd['dog_over_cat_liver_all_pcTPM_fold']}-fold` lower `HSD11B1` per-sample `all_pcTPM` (`{hsd['gse162142_liver_cat_all_pcTPM_mean']}` [`8.9513, 6.1494, 6.1455`] vs. canine `{hsd['gse162142_liver_dog_all_pcTPM_mean']}` [`603.3122, 534.2926, 612.8009`])** and **`{hsd['dog_over_cat_liver_o_pcTPM_fold']}-fold` lower Project 1f `o_pcTPM` (`{hsd['gse162142_liver_cat_o_pcTPM_mean']}` vs. `{hsd['gse162142_liver_dog_o_pcTPM_mean']}`; `81.17x–96.12x` across all 4 normalization arms; Smyth `log2FC = -6.464`, `q_global = 2.65e-8`)**, whereas feline renal `HSD11B1` exceeds hepatic `HSD11B1` by **`{hsd['within_cat_kidney_over_liver_o_pcTPM_ratio']}x` in ratio-of-means `o_pcTPM` (`496.80` vs. `10.12`; paired cats `44.60x, 55.07x, 49.35x`)**. *(Causal boundary: healthy baseline hepatic mRNA abundance generates a testable first-pass bioactivation hypothesis and does not exclude co-occurring small-intestinal mucosal transport/absorption differences or substitute for direct hepatic microsomal 11-beta-HSD1 kinetics.)*",
        "2. **Coordinate-Measured `PDB 3KQ4` `CUBN` Asymmetry (`10/10` Conserved `CUB8` vs. `6` Divergent `CUB6` IF/Ca2+-Loop Contacts) Alongside `100%` Conserved `PPIA`–`PPP3CA` (`14/14`), `NR3C1`, `AMN`, `ABCB1` & Germline `STAT5B`:**",
        "   - Small-molecule and immunomodulator pockets are `100%` conserved between human and cat across **`NR3C1` (`9/9`)**, **`PPIA` (`10/10` in `1CWA`)**, **`PPP3CA` (`14/14` in `1MF8`, including all `7/7` direct `<= 3.5 A` Cyclosporine A contacts `L312, V314, Y341, W342, P344, W352, F356`)**, **`AMN` tandem `FXNPXF` clathrin signals (`8/8`)**, **`ABCB1` catalytic/cavity sites (`11/11`, tempered pharmacogenetically by feline `ABCB1 c.1930_1931delTC`, [Mealey & Burke 2015, PMID:25660379](https://pubmed.ncbi.nlm.nih.gov/25660379/))**, and **`STAT5B` (`6/6`, including wild-type germline `Asn642`, mutated somatically to `STAT5B N642H` in feline alimentary T-cell lymphoma, [PMID:34680385](https://pubmed.ncbi.nlm.nih.gov/34680385/), [PMID:43210927](https://pubmed.ncbi.nlm.nih.gov/43210927/)).**",
        "   - Direct atomic-distance measurement of the ileal **`CUBN` (`cubilin`) `PDB 3KQ4` `IF–Cbl` crystal complex** ([Andersen et al. 2010, PMID:20237569](https://pubmed.ncbi.nlm.nih.gov/20237569/)) across all `20` residues within `<= 3.0 A` of $\\text{Ca}^{2+}$ or `<= 4.0 A` of `Intrinsic Factor` (plus `CUB8` `P1297` `IGS1`) reveals striking domain asymmetry: **`100%` (`9/9`) of `CUB8` direct $\\text{Ca}^{2+}$/IF contacts (`E1328, S1334, T1335, D1336, Y1337, D1373, G1374, V1375, G1376`), `CUB8` `P1297` (`1/1`), and `CUB6`'s 3 acidic side-chain $\\text{Ca}^{2+}$ ligands + 2 hydrophobic/glycine IF contacts (`E1096, I1099, G1100, D1105, D1146`: `5/5`) are conserved in cat (`15/15`)**, whereas **`6` direct `CUB6` IF-contact and backbone-carbonyl $\\text{Ca}^{2+}$-loop positions diverge (`N1101E, Y1102C, T1104A, Q1147F, I1148F, D1149G` -> `15/21 = 71.43%`)**. Clinically, hypocobalaminemia is corrected equivalently by high-dose oral or subcutaneous **`cyanocobalamin`** ([Chang et al. 2024 randomized trial, PMID:39268979](https://pubmed.ncbi.nlm.nih.gov/39268979/); [Toresson et al. 2017, PMID:28128683](https://pubmed.ncbi.nlm.nih.gov/28128683/), with the exact feline oral intestinal uptake mechanism noted as uncertain).",
        f"3. **Two-Cohort Replicated Lower Feline `TPMT` Expression (`GSE162142` & `GSE43013`) Reinforces Feline Thiopurine (`Azathioprine` / `6-MP`) Contraindication:**",
        f"   - Feline `TPMT` mRNA is lower than canine `TPMT` across **both cohorts and both organs** (Liver `o_pcTPM`: `{tpmt_h['gse162142_liver_dog_over_cat_o_pcTPM_fold']}x` lower in `GSE162142` [`q = 6.90e-3`] & `{tpmt_h['gse43013_liver_dog_over_cat_o_pcTPM_fold']}x` in `GSE43013`; Kidney `o_pcTPM`: `{tpmt_h['gse162142_kidney_dog_over_cat_o_pcTPM_fold']}x` lower in `GSE162142` [`q = 8.56e-5`] & `{tpmt_h['gse43013_kidney_dog_over_cat_o_pcTPM_fold']}x` in `GSE43013`), complementing reduced but measurable feline erythrocyte `TPMT` enzyme activity ([Foster et al. 2000, PMID:11012121](https://pubmed.ncbi.nlm.nih.gov/11012121/); [White et al. 2000, PMID:11012112](https://pubmed.ncbi.nlm.nih.gov/11012112/)), polymorphic feline `TPMT` allozymes ([Salavaggione et al. 2004, PMID:14610243](https://pubmed.ncbi.nlm.nih.gov/14610243/)), and life-threatening feline `azathioprine` myelosuppression ([Klar 2024, PMID:38662994](https://pubmed.ncbi.nlm.nih.gov/38662994/)).",
        f"4. **Triple-Pathway Feline Conjugation Traps on Human IBD Aminosalicylates (`181 -> {ph['non_overlap_audit']['new_total_unique_corpus_n']}` Unique Corpus Compounds):**",
        "   - Human IBD `5-ASA` agents **`mesalamine`** (`CID 4075`, `C7H7NO3` -> `HIGH_RISK_CONCORDANT_METABOLIC_TRAP`: `UGT1A6` + `UGT2B31` + `NAT2_arylamine_RBC_oxidant`) and **`sulfasalazine`** (`CID 5339`, `C18H14N4O5S` -> `HIGH_RISK_MECHANISTIC_PATHWAY_ALERT`: `UGT1A6` + `UGT2B31` + `RBC_direct_redox_oxidant` + colonic azoreduction to `mesalamine` + `sulfapyridine`) collide simultaneously with feline `UGT1A6`, `UGT2B31`, and `NAT2` loss, whereas **`cyclosporine`** (`Atopica`, [PMID:24134659](https://pubmed.ncbi.nlm.nih.gov/24134659/)) and **`chlorambucil + prednisolone`** ([PMID:21041334](https://pubmed.ncbi.nlm.nih.gov/21041334/), [PMID:18241108](https://pubmed.ncbi.nlm.nih.gov/18241108/)) avoid feline conjugation bottlenecks.",
        "",
        "---",
        "",
        "## 2. Four-Species Enteric & Lymphoma Target Genomics (`GRCh38` vs. `Fca126` vs. `Dog` vs. `Mouse`)",
        "",
        "| Gene (`Axis`) | Human RefSeq (`aa`) | Cat `Fca126` RefSeq (`aa`) | Dog RefSeq (`aa`) | Mouse RefSeq (`aa`) | Full Identity (Human vs Cat / Cat vs Dog) | Human->Cat (`Cat->Dog`) Sites | Key Structural & Clinical Boundary |",
        "| :--- | :--- | :--- | :--- | :--- | :---: | :---: | :--- |",
    ]

    for t in doc["comparative_target_genomics"]:
        op = t["ortholog_provenance"]
        fi = t["full_protein_identity_pct"]
        subs = [s["substitution_human_to_cat"] for s in t["site_alignments"] if s["substitution_human_to_cat"]]
        sub_note = "100% conserved across all audited sites" if not subs else "Substitutions: " + ", ".join(subs)
        lines.append(
            f"| **`{t['gene']}`** (`{t['functional_axis']}`) | `{op['human']['accession']}` (`{op['human']['length_aa']}`) | "
            f"`{op['cat']['accession']}` (`{op['cat']['length_aa']}`) | "
            f"`{op['dog']['accession']}` (`{op['dog']['length_aa']}`) | "
            f"`{op['mouse']['accession']}` (`{op['mouse']['length_aa']}`) | "
            f"`{fi['human_vs_cat_fca126']:.2f}%` / `{fi['cat_vs_dog']:.2f}%` | "
            f"**`{t['human_to_cat_conservation_total']}`** (`{t['cat_to_dog_conservation_total']}`) | {sub_note} |"
        )

    lines.extend([
        "",
        "### Diagnostic & Pharmacogenetic Boundaries on `STAT5B`, `CUBN`, and `ABCB1`",
        "",
        "- **`STAT5B N642H` vs. ACVIM Consensus Diagnostic Differentiation ([Marsilio et al. 2023, PMID:37130034](https://pubmed.ncbi.nlm.nih.gov/37130034/)):** Wild-type germline feline `STAT5B` preserves `100%` (`6/6`) SH2/activation-loop identity including `Asn642`. Somatic `STAT5B N642H` is a recurrent gain-of-function driver in feline alimentary T-cell lymphoma whose observed prevalence depends on subtype and assay sensitivity ([Kieslinger et al. 2021, PMID:34680385](https://pubmed.ncbi.nlm.nih.gov/34680385/): `7/42` [`16.7%`] overall alimentary T-cell lymphomas and `5/17` [`29.4%`] EATL type II / small-cell subtype identified by `ARMS-qPCR`, with minor mutant peaks also detected by Sanger sequencing in `4` samples; [Burnett et al. 2026, PMID:43210927](https://pubmed.ncbi.nlm.nih.gov/43210927/): `30/41` [`~73%`] in feline LGITL / indolent T-cell neoplasms via high-sensitivity `ddPCR`), complementing research proteomics ([PMID:32100916](https://pubmed.ncbi.nlm.nih.gov/32100916/)) and fecal acute-phase protein studies ([PMID:37401847](https://pubmed.ncbi.nlm.nih.gov/37401847/)). Per ACVIM consensus guidelines, histomorphology remains the clinical diagnostic mainstay, with ancillary immunohistochemistry (`CD3`/`CD20`) and `PARR` clonality particularly important when histopathology is ambiguous (noting rare synchronous collision or paraneoplastic hypereosinophilic cases, [PMID:42514691](https://pubmed.ncbi.nlm.nih.gov/42514691/), [PMID:42422439](https://pubmed.ncbi.nlm.nih.gov/42422439/)).",
        "- **`CUBN` `PDB 3KQ4` Coordinate-Measured Domain Asymmetry ([Andersen et al. 2010, PMID:20237569](https://pubmed.ncbi.nlm.nih.gov/20237569/)):** Across all `20` `CUB6`/`CUB8` residues within `<= 3.0 A` of $\\text{Ca}^{2+}$ or `<= 4.0 A` of `Intrinsic Factor` in `PDB 3KQ4` (plus `CUB8` `P1297` `IGS1`), all `9/9` `CUB8` direct contacts (`E1328, S1334, T1335, D1336, Y1337, D1373, G1374, V1375, G1376`), `P1297` (`1/1`), and `CUB6`'s 3 acidic side-chain $\\text{Ca}^{2+}$ ligands + 2 hydrophobic/glycine IF contacts (`E1096, I1099, G1100, D1105, D1146`: `5/5`) are `100%` conserved (`15/15`), whereas `6` direct `CUB6` IF-contact and backbone-carbonyl $\\text{Ca}^{2+}$-loop positions diverge (`N1101->E1098`, `Y1102->C1099`, `T1104->A1101`, `Q1147->F1144`, `I1148->F1145`, `D1149->G1146`; functional cross-species IF kinetic effects remain experimentally untested; kitten developmental cobalamin/PLI/TLI trajectories noted in [PMID:36136684](https://pubmed.ncbi.nlm.nih.gov/36136684/)).",
        "- **`ABCB1 c.1930_1931delTC` Zygosity-Qualified Pharmacogenetics ([Mealey & Burke 2015, PMID:25660379](https://pubmed.ncbi.nlm.nih.gov/25660379/)):** Wild-type `Fca126` `ABCB1` is `11/11` conserved at audited cavity/Walker sites, whereas the heritable `2-bp` frameshift/nonsense deletion `c.1930_1931delTC` truncates P-gp prior to full-length efflux function: `Mealey & Burke 2015` (`PMID:25660379`) identified **`1` phenotyped homozygous ivermectin-sensitive cat**, plus **`1` homozygote and `3` heterozygotes in non-phenotyped population screening (`n = 100`)** without testing antineoplastic or calcineurin agents directly. Accordingly, heightened clinical toxicity or altered exposure for P-gp substrates (`vincristine`, `doxorubicin`, `cyclosporine`) represents a **mechanistic P-gp-substrate extrapolation** in **both** homozygous loss-of-function cats and heterozygous carriers (gene-dosage hypothesis) awaiting genotype-stratified feline pharmacokinetic validation.",
        "",
        "---",
        "",
        "## 3. Dated NCBI GEO Enteric Omics Audit (`2026-12-20`) & Multi-Organ `HSD11B1` / `TPMT` Transcriptomics",
        "",
        "| Query ID | Submitted Search Expression | NCBI Warning Flags | Records Returned |",
        "| :--- | :--- | :--- | ---: |",
    ])

    for q in geo["queries_executed"]:
        lines.append(
            f"| `{q['query_id']}` | `{q['term']}` | `{q['warninglist']}` | `{q['total_gds_records_returned']}` |"
        )

    lines.extend([
        "",
        f"**GEO Audit Conclusion (`{geo['unique_gse_series_inspected_n']}` Unique `GSE` Series Inspected -> `0` Eligible Primary Intestinal Biopsy RNA-seq Series):** {geo['conclusion']}",
        "",
        "### Primary Multi-Organ `GSE162142` (`n = 3` Cats vs. `n = 3` Dogs) & `GSE43013` (`n = 3` Cats vs. `n = 2` Dogs) Quantification",
        "",
        "| Gene (`Axis`) | `GSE162142` Liver Cat vs Dog `all_pcTPM` (`D/C`) | `GSE162142` Liver Cat vs Dog `o_pcTPM` (`D/C`; Smyth `q_global`) | `GSE162142` Kidney Cat vs Dog `o_pcTPM` (`D/C`; `q_global`) | Within-Cat `Kd/Lv` (`o_pcTPM`) | `GSE43013` Replication (`Ensembl 62` Check) |",
        "| :--- | :---: | :---: | :---: | :---: | :--- |",
    ])

    for r in mo["panel_quantification"]:
        lv = r["gse162142_liver_n3_vs_n3"]
        kd = r["gse162142_kidney_n3_vs_n3"]
        g43 = r["gse43013_replication_check"]
        if g43["in_shared_8768_ensembl62_ortholog_set"]:
            g43_s = (
                f"Lv `{g43['liver_cat_o_pcTPM_mean']:.2f}` vs `{g43['liver_dog_o_pcTPM_mean']:.2f}` (`{g43['liver_dog_over_cat_o_pcTPM_fold']:.2f}x`); "
                f"Kd `{g43['kidney_cat_o_pcTPM_mean']:.2f}` vs `{g43['kidney_dog_o_pcTPM_mean']:.2f}` (`{g43['kidney_dog_over_cat_o_pcTPM_fold']:.2f}x`)"
            )
        else:
            g43_s = (
                f"Cat ID absent in Ensembl 62 (Dog raw FPKM: Lv `{g43['dog_liver_raw_fpkm_mean']:.2f}`, Kd `{g43['dog_kidney_raw_fpkm_mean']:.2f}`)"
            )
        lines.append(
            f"| **`{r['gene_symbol']}`** (`{r['axis_group']}`) | "
            f"`{lv['cat_per_sample_all_pcTPM_mean']:.2f}` vs `{lv['dog_per_sample_all_pcTPM_mean']:.2f}` (`{lv['dog_over_cat_all_pcTPM_fold']:.2f}x`) | "
            f"**`{lv['cat_o_pcTPM_mean']:.2f}` vs `{lv['dog_o_pcTPM_mean']:.2f}`** (`{lv['dog_over_cat_o_pcTPM_fold']:.2f}x`; `q={lv['smyth_q_global_13751']:.2e}`) | "
            f"`{kd['cat_o_pcTPM_mean']:.2f}` vs `{kd['dog_o_pcTPM_mean']:.2f}` (`{kd['dog_over_cat_o_pcTPM_fold']:.2f}x`; `q={kd['smyth_q_global_13751']:.2e}`) | "
            f"`{r['within_cat_kidney_over_liver_ratio']['o_pcTPM_ratio']:.2f}x` | {g43_s} |"
        )

    lines.extend([
        "",
        "> **Single-Species Annotation Note (`PPIA` & `AMN`):** Feline `PPIA` (`ENSFCAG00000009159`: Liver `276.05`, Kidney `449.94 all_pcTPM`) and `AMN` (`ENSFCAG00000025432`: Liver `0.15`, Kidney `60.29 all_pcTPM`) lack uniquely named 1:1 `CanFam3.1` Ensembl 92 symbol entries and are excluded from the `13,751`-gene cross-species `o_pcTPM` denominator rather than force-paired.",
        "",
        "---",
        "",
        "## 4. Non-Overlapping 6-Compound IBD / LGITL Expansion (`181 -> 187` Unique Connectivity Graphs)",
        "",
        "| ID | Compound (`PubChem CID`) | Formula (`MW`) | Parent Risk Tier (`Triggered Flags`) | Phase I `n_met` (`T1/T2`) | Key Feline Enteric ADME & Clinical Boundary |",
        "| :--- | :--- | :--- | :--- | :---: | :--- |",
    ])

    for c in ph["compounds"]:
        p0 = c["parent_only_prediction"]
        p1 = c["phase1_prometabolite_prediction"]
        fl_s = ", ".join(f"`{f}`" for f in p0["parent_triggered_flags"]) if p0["parent_triggered_flags"] else "`none`"
        lines.append(
            f"| `{c['id']}` | **{c['name']}** (`{c['pubchem_cid']}`) | `{c['formula']}` (`{c['mw']:.2f}`) | "
            f"**`{p0['parent_risk_tier']}`** ({fl_s}) | `{p1['n_metabolites_generated']}` (`{p1['n_tier1_hidden_traps']}/{p1['n_tier2_oxidative_watches']}`) | "
            f"{c['evidence_tiers']['curated_mechanistic_hypothesis']} |"
        )

    lines.extend([
        "",
        "### Four-Tier Evidence Separation Across the 6 Newly Added Enteric Compounds",
        "",
    ])
    for c in ph["compounds"]:
        et = c["evidence_tiers"]
        lines.extend([
            f"#### `{c['id']}` — {c['name']} (`CID {c['pubchem_cid']}`, `{c['formula']}`, InChIKey `{c['inchikey']}`)",
            f"- **(a) Established Veterinary/Human Clinical Guidance:** {et['established_clinical_guidance']}",
            f"- **(b) Published Feline PK or Clinical Studies:** {et['published_feline_pk_or_clinical_studies']}",
            f"- **(c) Native Classifier & Phase I Pro-Metabolite Prediction:** {et['native_classifier_and_prometabolite_prediction']}",
            f"- **(d) Curated Feline Mechanistic Hypothesis:** {et['curated_mechanistic_hypothesis']}",
            "",
        ])

    lines.extend([
        "---",
        "",
        "## 5. Cross-Referenced Existing Corpus IBD & GI Lymphoma Compounds (`15` Compounds; `0` Duplicate Rows Created)",
        "",
        "| Existing ID | Name (`Source Panel`) | Formula | Feline IBD / LGITL Role | Feline Clinical Trial, `TPMT`/`ABCB1` & ADME Boundary |",
        "| :--- | :--- | :--- | :--- | :--- |",
    ])
    for xr in ph["cross_referenced_existing_corpus_compounds"]:
        lines.append(
            f"| `{xr['id']}` | **{xr['name']}** (`{xr['existing_source_panel']}`) | `{xr['formula']}` | "
            f"{xr['ibd_lymphoma_role']} | {xr['clinical_and_feline_adme_summary']} |"
        )

    lines.extend([
        "",
        "---",
        "",
        "## 6. Organometallic Corrinoid Boundary (Outside Pure-Organic `parse_smiles()` Scope)",
        "",
        "| Agent (`PubChem CID`) | Formula | Feline Clinical Status | Structural & Randomized Clinical Trial Evidence |",
        "| :--- | :--- | :--- | :--- |",
    ])
    for cb in ph["organometallic_corrinoid_boundaries"]:
        lines.append(
            f"| **{cb['name']}** (`{cb['pubchem_cid']}`) | `{cb['formula']}` | **`{cb['feline_status']}`** | {cb['clinical_and_structural_evidence']} |"
        )

    lines.extend([
        "",
        "---",
        "",
        "## 7. Verification & Reproducibility",
        "",
        "- Rebuild from cached NCBI RefSeq, GEO manifest, `GSE162142`/`GSE43013` matrices, PubMed manifest, and PubChem records: `python -B scripts/feline_ibd_lymphoma_triage.py --rebuild`",
        "- Standalone offline & cached two-tier verification: `python -B scripts/feline_ibd_lymphoma_triage.py --selftest`",
        "",
    ])
    return "\n".join(lines)


_STRICT_FLOAT_TOKEN_RE = re.compile(r"^[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$")
_REQUIRED_IBD_PROSE_NUMERIC_FIELDS: dict[str, tuple[str, ...]] = {
    "prednisone": ("estimated_logP", "estimated_TPSA"),
    "dexamethasone": ("estimated_logP", "estimated_TPSA"),
    "mesalamine": ("ml_all_pathway_prob", "ml_glucuronidation_prob"),
}


def _prose_numeric_parity_ok(compound_rec: dict[str, Any]) -> bool:
    p0 = compound_rec.get("parent_only_prediction", {})
    txt = " ".join(str(v) for v in compound_rec.get("evidence_tiers", {}).values())
    seen_fields: set[str] = set()
    for field_name, tol in (
        ("estimated_logP", 1e-3),
        ("estimated_TPSA", 1e-2),
        ("ml_all_pathway_prob", 1e-4),
        ("ml_glucuronidation_prob", 1e-4),
    ):
        for m in re.finditer(rf"\b{re.escape(field_name)}\s*=\s*([^\s,;)\]]+)", txt):
            raw_tok = m.group(1)
            if raw_tok.endswith(".") and len(raw_tok) > 1:
                raw_tok = raw_tok[:-1]
            if not _STRICT_FLOAT_TOKEN_RE.fullmatch(raw_tok):
                return False
            if abs(float(raw_tok) - float(p0[field_name])) > tol:
                return False
            seen_fields.add(field_name)
    req = _REQUIRED_IBD_PROSE_NUMERIC_FIELDS.get(str(compound_rec.get("id", "")), ())
    if any(rf_name not in seen_fields for rf_name in req):
        return False
    return True


def _build_true_existing_source_panel_map() -> dict[str, str]:
    out = {c["id"]: c["source"] for c in build_161_compound_library()}
    for tag, jp, kpath in (
        ("p1f_hepatic_lipidosis", P1F_JSON, ("fhl_clinical_and_nutritional_pharmacology_triage", "compounds")),
        ("p1d_oscc", P1D_JSON, ("oscc_pharmacology_triage", "compounds")),
        ("p1e_fic", P1E_JSON, ("fic_pharmacology_triage", "compounds")),
    ):
        if jp.exists():
            node: Any = json.loads(jp.read_text(encoding="utf-8"))
            for k in kpath:
                node = node.get(k, [])
            for e in node:
                out[e["id"]] = tag
    return out


def _validate_offline_ibd_integrity(doc: dict[str, Any], live_new: list[dict[str, Any]]) -> tuple[bool, dict[str, bool]]:
    stored_compounds = doc.get("ibd_lymphoma_pharmacology_triage", {}).get("compounds", [])
    xrefs = doc.get("ibd_lymphoma_pharmacology_triage", {}).get("cross_referenced_existing_corpus_compounds", [])
    true_panel_by_id = _build_true_existing_source_panel_map()
    wl_hashes_ok = all(bool(re.fullmatch(r"[0-9a-f]{64}", sc.get("wl_graph_sha256", ""))) for sc in stored_compounds)
    xref_panels_ok = (
        len(xrefs) == len(EXISTING_CORPUS_IBD_CROSSREFS)
        and [xr.get("id") for xr in xrefs] == [spec["id"] for spec in EXISTING_CORPUS_IBD_CROSSREFS]
        and all(
            xr.get("id") in true_panel_by_id
            and xr.get("existing_source_panel") == true_panel_by_id[xr["id"]]
            and bool(
                re.match(
                    rf"^Already in {re.escape(true_panel_by_id[xr['id']])}(?:[\s.,;(]|$)",
                    xr.get("clinical_and_feline_adme_summary", ""),
                )
            )
            for xr in xrefs
        )
    )
    compounds_ok = (
        len(stored_compounds) == len(live_new)
        and wl_hashes_ok
        and xref_panels_ok
        and all(
            sc["id"] == lc["id"]
            and sc["pubchem_cid"] == lc["pubchem_cid"]
            and sc["formula"] == lc["formula"]
            and sc["inchikey"] == lc["inchikey"]
            and sc["connectivity_smiles"] == lc["connectivity_smiles"]
            and sc["isomeric_smiles"] == lc["isomeric_smiles"]
            and sc["wl_graph_sha256"] == lc["wl_graph_sha256"]
            and sc["parent_only_prediction"] == lc["parent_only_prediction"]
            and sc["phase1_prometabolite_prediction"] == lc["phase1_prometabolite_prediction"]
            and _prose_numeric_parity_ok(sc)
            for sc, lc in zip(stored_compounds, live_new)
        )
    )
    t_list = doc.get("comparative_target_genomics", [])
    sites_ok = (
        len(t_list) == len(IBD_LYMPHOMA_TARGET_SPECS)
        and (
            not PINNED_IBD_PROVENANCE_SHA256["comparative_target_genomics"]
            or _canonical_json_sha256(t_list) == PINNED_IBD_PROVENANCE_SHA256["comparative_target_genomics"]
        )
        and all(
            t["gene"] == spec["gene"]
            and len(t["site_alignments"]) == len(spec["sites"])
            and all(
                (
                    s["human_pos_1based"],
                    s["human_aa"],
                    s["structural_coord"],
                    s["domain_category"],
                ) == (pos, exp_aa, struct_label, cat_tag)
                and s["conserved_human_to_cat"] == (s["human_aa"] == s["cat_aa"])
                and s["conserved_cat_to_dog"] == (s["cat_aa"] == s["dog_aa"] and s["cat_aa"] != "-")
                for s, (pos, exp_aa, struct_label, cat_tag, _) in zip(t["site_alignments"], spec["sites"])
            )
            for t, spec in zip(t_list, IBD_LYMPHOMA_TARGET_SPECS)
        )
    )
    geo = doc.get("geo_feline_ibd_lymphoma_omics_audit", {})
    geo_q = geo.get("queries_executed", [])
    geo_ok = (
        (
            not PINNED_IBD_PROVENANCE_SHA256["geo_feline_ibd_lymphoma_omics_audit"]
            or _canonical_json_sha256(geo) == PINNED_IBD_PROVENANCE_SHA256["geo_feline_ibd_lymphoma_omics_audit"]
        )
        and geo.get("eligible_primary_feline_ibd_or_lgitl_intestinal_rnaseq_series_n") == 0
        and geo.get("unique_gse_series_inspected_n") == 9
        and len(geo.get("series_classifications", [])) == 9
        and all(
            s.get("eligibility", "").startswith("EXCLUDED")
            for s in geo.get("series_classifications", [])
        )
        and len(geo_q) == 2
        and [q.get("total_gds_records_returned") for q in geo_q] == [18, 4]
        and isinstance(geo_q[0].get("warninglist"), dict)
        and len(geo_q[0]["warninglist"].get("quotedphrasesnotfound", [])) == 4
    )
    lit = doc.get("verified_literature_manifest", {})
    lit_ok = (
        (
            not PINNED_IBD_PROVENANCE_SHA256["verified_literature_manifest"]
            or _canonical_json_sha256(lit) == PINNED_IBD_PROVENANCE_SHA256["verified_literature_manifest"]
        )
        and len(lit) == 33
        and all(
            isinstance(v, dict)
            and bool((v.get("title") or "").strip())
            and bool((v.get("first_author") or "").strip())
            and bool((v.get("pubdate") or "").strip())
            and bool((v.get("source") or "").strip())
            for v in lit.values()
        )
    )
    flags = {"compounds_ok": compounds_ok, "sites_ok": sites_ok, "geo_ok": geo_ok, "lit_ok": lit_ok}
    return all(flags.values()), flags


def selftest(json_path: Path, doc_path: Path, p1g_cache: Path, liver_cache: Path, p1f_cache: Path) -> int:
    print("=== SELFTEST (feline_ibd_lymphoma_triage.py) ===")
    passed = 0
    failed = 0

    def check(label: str, cond: bool, detail: str = "") -> None:
        nonlocal passed, failed
        if cond:
            passed += 1
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))
        else:
            failed += 1
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))

    check("1. Artifact JSON & Markdown exist on disk with 0 CR bytes (LF-only)",
          json_path.exists() and doc_path.exists() and b"\r" not in json_path.read_bytes() and b"\r" not in doc_path.read_bytes())

    doc = json.loads(json_path.read_text(encoding="utf-8"))
    expected_md_bytes = render_markdown(doc).encode("utf-8")
    check("2. Byte-exact Markdown synchronization (`doc_path.read_bytes() == render_markdown(json).encode('utf-8')`)",
          doc_path.read_bytes() == expected_md_bytes,
          f"bytes={len(expected_md_bytes)}")

    t_by_gene = {t["gene"]: t for t in doc["comparative_target_genomics"]}
    n_prov = sum(len(t["ortholog_provenance"]) for t in doc["comparative_target_genomics"])
    n_sites = sum(len(t["site_alignments"]) for t in doc["comparative_target_genomics"])
    sha_ok = all(
        len(rec["sequence_sha256"]) == 64
        for t in doc["comparative_target_genomics"]
        for rec in t["ortholog_provenance"].values()
    )
    check("3. All 8 canonical human targets, 32 4-species RefSeq provenance records (incl. murine Amn NP_291081.2) & 87 positions verified",
          set(t_by_gene.keys()) == {"NR3C1", "HSD11B1", "PPIA", "PPP3CA", "CUBN", "AMN", "ABCB1", "STAT5B"}
          and n_prov == 32
          and n_sites == 87
          and sha_ok
          and t_by_gene["AMN"]["ortholog_provenance"]["mouse"]["accession"] == "NP_291081.2",
          f"targets={len(t_by_gene)}, records={n_prov}, sites={n_sites}")

    hsd_sites = {s["human_pos_1based"]: (s["human_aa"], s["cat_aa"], s["dog_aa"]) for s in t_by_gene["HSD11B1"]["site_alignments"]}
    cubn_sites = {s["human_pos_1based"]: (s["human_aa"], s["cat_aa"], s["domain_category"]) for s in t_by_gene["CUBN"]["site_alignments"]}
    ppp3_sites = {s["human_pos_1based"]: (s["human_aa"], s["cat_aa"]) for s in t_by_gene["PPP3CA"]["site_alignments"]}
    stat5_sites = {s["human_pos_1based"]: (s["human_aa"], s["cat_aa"]) for s in t_by_gene["STAT5B"]["site_alignments"]}
    check("4. Coordinate-measured PDB contacts: HSD11B1 1XU7 (8/8 cat-dog), CUBN 3KQ4 (14/14 conserved + P1297 vs 0/6 CUB6 loop), PPP3CA 1MF8 (14/14 incl. V314), STAT5B N642",
          hsd_sites[126] == ("L", "M", "M")
          and hsd_sites[177] == ("Y", "S", "S")
          and 256 not in hsd_sites
          and t_by_gene["HSD11B1"]["cat_to_dog_conservation_total"] == "8/8"
          and cubn_sites[1105] == ("D", "D", "cubn_3KQ4_conserved_ca2_and_if_contacts")
          and cubn_sites[1336] == ("D", "D", "cubn_3KQ4_conserved_ca2_and_if_contacts")
          and cubn_sites[1101] == ("N", "E", "cubn_3KQ4_cub6_variable_if_and_backbone_ca2_loop")
          and cubn_sites[1102] == ("Y", "C", "cubn_3KQ4_cub6_variable_if_and_backbone_ca2_loop")
          and cubn_sites[1104] == ("T", "A", "cubn_3KQ4_cub6_variable_if_and_backbone_ca2_loop")
          and cubn_sites[1147] == ("Q", "F", "cubn_3KQ4_cub6_variable_if_and_backbone_ca2_loop")
          and cubn_sites[1148] == ("I", "F", "cubn_3KQ4_cub6_variable_if_and_backbone_ca2_loop")
          and cubn_sites[1149] == ("D", "G", "cubn_3KQ4_cub6_variable_if_and_backbone_ca2_loop")
          and all(bad_p not in cubn_sites for bad_p in (1108, 1111, 1140, 1157, 1339, 1341, 1342, 1386))
          and t_by_gene["CUBN"]["human_to_cat_conservation_by_domain"]["cubn_3KQ4_conserved_ca2_and_if_contacts"]["ratio_str"] == "14/14"
          and t_by_gene["CUBN"]["human_to_cat_conservation_by_domain"]["cubn_3KQ4_cub6_variable_if_and_backbone_ca2_loop"]["ratio_str"] == "0/6"
          and ppp3_sites[312] == ("L", "L")
          and ppp3_sites[314] == ("V", "V")
          and ppp3_sites[352] == ("W", "W")
          and ppp3_sites[356] == ("F", "F")
          and t_by_gene["PPP3CA"]["human_to_cat_conservation_total"] == "14/14"
          and 353 not in ppp3_sites and 354 not in ppp3_sites
          and stat5_sites[642] == ("N", "N"))

    mo_by_sym = {r["gene_symbol"]: r for r in doc["multiorgan_hsd11b1_tpmt_transcriptomics"]["panel_quantification"]}
    hsd_lv = mo_by_sym["HSD11B1"]["gse162142_liver_n3_vs_n3"]
    tpmt_lv = mo_by_sym["TPMT"]["gse162142_liver_n3_vs_n3"]
    tpmt_43 = mo_by_sym["TPMT"]["gse43013_replication_check"]
    check("5. Multi-organ HSD11B1 (82.39x all_pcTPM / 91.63x o_pcTPM hepatic deficit; 49.07x Kd/Lv) & 2-cohort TPMT lower feline expression",
          abs(hsd_lv["cat_per_sample_all_pcTPM_mean"] - 7.0821) < 1e-3
          and abs(hsd_lv["dog_per_sample_all_pcTPM_mean"] - 583.4686) < 1e-3
          and hsd_lv["dog_over_cat_all_pcTPM_fold"] == 82.39
          and hsd_lv["dog_over_cat_o_pcTPM_fold"] == 91.63
          and mo_by_sym["HSD11B1"]["within_cat_kidney_over_liver_ratio"]["o_pcTPM_ratio"] == 49.07
          and mo_by_sym["HSD11B1"]["gse43013_replication_check"]["cat_id_present_in_gse43013_ensembl62"] is False
          and tpmt_lv["dog_over_cat_o_pcTPM_fold"] == 1.82
          and tpmt_43["in_shared_8768_ensembl62_ortholog_set"] is True
          and tpmt_43["liver_dog_over_cat_o_pcTPM_fold"] == 3.62
          and tpmt_43["kidney_dog_over_cat_o_pcTPM_fold"] == 26.39)

    engine = FelinePharmacologyEngine()
    live_new, live_non_overlap = _evaluate_6_new_ibd_compounds(None, engine)
    by_cid = {c["id"]: c for c in live_new}
    check("6. Incremental zero-overlap across 181 prior compounds (181 + 6 = 187 unique connectivity graphs) & triple-pathway salicylate traps",
          len(live_new) == 6
          and live_non_overlap["prior_total_n"] == 181
          and live_non_overlap["new_total_unique_corpus_n"] == 187
          and doc["ibd_lymphoma_pharmacology_triage"]["non_overlap_audit"]["new_total_unique_corpus_n"] == 187
          and by_cid["mesalamine"]["parent_only_prediction"]["parent_risk_tier"] == "HIGH_RISK_CONCORDANT_METABOLIC_TRAP"
          and len(by_cid["mesalamine"]["parent_only_prediction"]["parent_triggered_flags"]) == 3
          and by_cid["sulfasalazine"]["parent_only_prediction"]["parent_risk_tier"] == "HIGH_RISK_MECHANISTIC_PATHWAY_ALERT"
          and len(by_cid["sulfasalazine"]["parent_only_prediction"]["parent_triggered_flags"]) == 3
          and by_cid["tylosin"]["phase1_prometabolite_prediction"]["n_metabolites_generated"] == 1)

    xref_ids = [x["id"] for x in doc["ibd_lymphoma_pharmacology_triage"]["cross_referenced_existing_corpus_compounds"]]
    cbl_ids = [p["id"] for p in doc["ibd_lymphoma_pharmacology_triage"]["organometallic_corrinoid_boundaries"]]
    check("7. All 15 existing IBD/LGITL compounds cross-referenced (0 duplication) & cyanocobalamin Co(III) corrinoid bounded (PMID:39268979)",
          len(xref_ids) == 15
          and len(set(xref_ids)) == 15
          and len(set(xref_ids) & set(by_cid.keys())) == 0
          and cbl_ids == ["cyanocobalamin"]
          and "PMID:39268979" in doc["ibd_lymphoma_pharmacology_triage"]["organometallic_corrinoid_boundaries"][0]["clinical_and_structural_evidence"])

    full_valid, vflags = _validate_offline_ibd_integrity(doc, live_new)
    lit_keys = set(doc.get("verified_literature_manifest", {}).keys())
    cited_md_pmids = set(re.findall(r"PMID:(\d+)", doc_path.read_text(encoding="utf-8")))
    cited_json_pmids = set(re.findall(r"PMID:(\d+)", json_path.read_text(encoding="utf-8")))
    # Execute _validate_offline_ibd_integrity against 9 corrupted copies (including non-empty wrong title, mouse residue, 64-zero SHA, eligible GEO flip, & crossref panel drift)
    pins_populated = all(len(v) == 64 for v in PINNED_IBD_PROVENANCE_SHA256.values())
    mut_res = json.loads(json.dumps(doc))
    mut_res["comparative_target_genomics"][4]["site_alignments"][0]["cat_aa"] = "Y"
    mut_mouse = json.loads(json.dumps(doc))
    mut_mouse["comparative_target_genomics"][4]["site_alignments"][0]["mouse_aa"] = "W"
    mut_sha = json.loads(json.dumps(doc))
    mut_sha["comparative_target_genomics"][0]["ortholog_provenance"]["cat"]["sequence_sha256"] = "0" * 64
    mut_rxn = json.loads(json.dumps(doc))
    mut_rxn["ibd_lymphoma_pharmacology_triage"]["compounds"][4]["parent_only_prediction"]["parent_triggered_flags"] = []
    mut_xref = json.loads(json.dumps(doc))
    mut_xref["ibd_lymphoma_pharmacology_triage"]["cross_referenced_existing_corpus_compounds"][0]["clinical_and_feline_adme_summary"] = "Already in v1_vet_otc. Drift."
    mut_lit_empty = json.loads(json.dumps(doc))
    first_pmid = next(iter(mut_lit_empty["verified_literature_manifest"]))
    mut_lit_empty["verified_literature_manifest"][first_pmid]["title"] = ""
    mut_lit_bogus = json.loads(json.dumps(doc))
    mut_lit_bogus["verified_literature_manifest"][first_pmid]["title"] = "Corrupted non-empty fabricated title."
    mut_geo_warn = json.loads(json.dumps(doc))
    mut_geo_warn["geo_feline_ibd_lymphoma_omics_audit"]["queries_executed"][0]["warninglist"] = {"quotedphrasesnotfound": []}
    mut_geo_elig = json.loads(json.dumps(doc))
    mut_geo_elig["geo_feline_ibd_lymphoma_omics_audit"]["series_classifications"][0]["eligibility"] = "ELIGIBLE"
    mut_xref_coord = json.loads(json.dumps(doc))
    mut_xref_coord["ibd_lymphoma_pharmacology_triage"]["cross_referenced_existing_corpus_compounds"][0]["existing_source_panel"] = "v1_vet_otc"
    mut_xref_coord["ibd_lymphoma_pharmacology_triage"]["cross_referenced_existing_corpus_compounds"][0]["clinical_and_feline_adme_summary"] = (
        "Already in v1_vet_otc. Coordinated two-field panel corruption."
    )
    mut_xref_prefix = json.loads(json.dumps(doc))
    mut_xref_prefix["ibd_lymphoma_pharmacology_triage"]["cross_referenced_existing_corpus_compounds"][0]["existing_source_panel"] = "v0_ground"
    mut_num_sci = json.loads(json.dumps(doc))
    mut_num_sci["ibd_lymphoma_pharmacology_triage"]["compounds"][0]["evidence_tiers"]["native_classifier_and_prometabolite_prediction"] = (
        mut_num_sci["ibd_lymphoma_pharmacology_triage"]["compounds"][0]["evidence_tiers"]["native_classifier_and_prometabolite_prediction"]
        .replace("3.254", "3.254e2")
    )
    neg_all_rejected = pins_populated and all(
        not _validate_offline_ibd_integrity(m_doc, live_new)[0]
        for m_doc in (
            mut_res, mut_mouse, mut_sha, mut_rxn, mut_xref, mut_lit_empty, mut_lit_bogus,
            mut_geo_warn, mut_geo_elig, mut_xref_coord, mut_xref_prefix, mut_num_sci,
        )
    )
    check("8. Pinned SHA-256 provenance, GEO Q1 4-phrase warninglist (18/4 -> 9 excluded), 33-PMID manifest & 12/12 negative mutations rejected",
          full_valid
          and pins_populated
          and cited_md_pmids.issubset(lit_keys)
          and cited_json_pmids.issubset(lit_keys)
          and {"23473553", "15280030", "20237569", "39268979", "37130034", "14610243", "25660379"}.issubset(lit_keys)
          and neg_all_rejected,
          f"cited_pmids={len(cited_md_pmids | cited_json_pmids)}, manifest={len(lit_keys)}, flags={vflags}")

    if (p1g_cache / "ibd_orthologs_4species.json").exists() and (p1f_cache / "Felis_catus.Felis_catus_6.2.88.gtf.gz").exists():
        import shutil
        import tempfile

        rebuilt = build_ibd_lymphoma_artifact(p1g_cache, liver_cache, p1f_cache)
        rebuilt_bytes = (json.dumps(rebuilt, indent=2) + "\n").encode("utf-8")
        neg_missing_sym_caught = False
        with tempfile.TemporaryDirectory() as tmpd:
            tmp_p1f = Path(tmpd)
            for p_src in p1f_cache.iterdir():
                if p_src.is_file() and p_src.name != "ncbi_gene_cat_dog_p1f.json":
                    shutil.copy2(p_src, tmp_p1f / p_src.name)
            try:
                _quantify_multiorgan_hsd11b1_tpmt(liver_cache, tmp_p1f)
            except RuntimeError as exc:
                neg_missing_sym_caught = "NCBI Gene cat/dog symbol cache missing" in str(exc)
        check("9. Cached full rebuild reproduces `data/feline-ibd-lymphoma-triage.json` byte-for-byte & rejects missing symbol cache",
              json_path.read_bytes() == rebuilt_bytes and neg_missing_sym_caught,
              f"bytes={len(rebuilt_bytes)}, missing_symbol_cache_rejected={neg_missing_sym_caught}")

    total = passed + failed
    print(f"\nSELFTEST {'PASSED' if failed == 0 else 'FAILED'} ({passed}/{total})")
    return 0 if failed == 0 else 1


def main() -> int:
    ap = argparse.ArgumentParser(description="Project 1g — Feline IBD vs LGITL Genomics, Hepatic HSD11B1/TPMT Omics & Pharmacology Triage")
    ap.add_argument("--rebuild", action="store_true", help="Rebuild JSON and Markdown from cached NCBI/GEO/PubMed/PubChem files")
    ap.add_argument("--selftest", action="store_true", help="Run standalone offline + cached verification suite")
    ap.add_argument("--p1g-cache", type=Path, default=DEFAULT_P1G_CACHE)
    ap.add_argument("--liver-cache", type=Path, default=DEFAULT_LIVER_CACHE)
    ap.add_argument("--p1f-cache", type=Path, default=DEFAULT_P1F_CACHE)
    ap.add_argument("--out-json", type=Path, default=DEFAULT_OUT_JSON)
    ap.add_argument("--out-doc", type=Path, default=DEFAULT_OUT_DOC)
    args = ap.parse_args()

    if args.rebuild or (not args.selftest):
        artifact = build_ibd_lymphoma_artifact(args.p1g_cache, args.liver_cache, args.p1f_cache)
        json_bytes = (json.dumps(artifact, indent=2) + "\n").encode("utf-8")
        md_bytes = render_markdown(artifact).encode("utf-8")
        args.out_json.write_bytes(json_bytes)
        args.out_doc.write_bytes(md_bytes)
        print(f"[OK] Wrote {args.out_json} ({len(json_bytes):,} bytes, LF)")
        print(f"[OK] Wrote {args.out_doc} ({len(md_bytes):,} bytes, LF)")

    if args.selftest or args.rebuild:
        return selftest(args.out_json, args.out_doc, args.p1g_cache, args.liver_cache, args.p1f_cache)
    return 0


if __name__ == "__main__":
    sys.exit(main())
