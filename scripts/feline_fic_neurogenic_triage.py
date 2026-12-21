#!/usr/bin/env python3
"""
Project 1e — Feline Idiopathic Cystitis (FIC / FLUTD) Neuro-Urothelial Target Genomics,
Dated NCBI GEO Bladder Omics Audit, and Species-Aware Urinary Pharmacology Triage.

Altruistic Feline Health Care & Animal Welfare Purpose Context
--------------------------------------------------------------
Feline Conjectures (a creation of the NioLiv project — Swedish "nio liv", "nine lives")
is an open, non-commercial veterinary clinical pharmacology and translational animal-
health synthesis resource for domestic cats (Felis catus). Feline idiopathic/interstitial
cystitis (FIC, ~55-65% of non-obstructive lower urinary tract disease in cats <10 years)
is a spontaneous neuro-urothelial pain, sympathetic-outflow, and urethral-spasm syndrome
with high morbidity and euthanasia risk from recurrent urethral obstruction (UO).

Core scientific components
--------------------------
1. 4-Species NCBI RefSeq Ortholog & Functional-Site Audit (28 protein records across
   Human GRCh38, Domestic Cat F.catus_Fca126_mat1.0, Dog, and Mouse; global BLOSUM62
   alignment, gap open -10.0, gap extend -0.5; 63 positions separated by mechanistic
   domain rather than pooled across heterogeneous structural classes):
     - Sensory nociceptor gating & vanilloid/purinergic pockets:
         * TRPV1 (NP_542437.2, 839 aa): 7/8 conserved in Fca126 cat (Y511, S512, T550,
           N551, E570 vanilloid pocket + E600, E649 [rat E648] outer-pore proton sensor),
           diverging solely at L547M (human Leu547 -> feline Met549, canine/murine
           Met548), the classic vanilloid-pocket species switch. Cites primary feline FIC
           DRG capsaicin hyperexcitability (Sculptoreanu et al. 2005 PMID:15869946,
           PMID:15882787).
         * P2RX3 (NP_002550.2, 397 aa): 9/9 (100%) conserved across orthosteric ATP
           contacts (K63, K65, T172, F174, N279, R281, K299; PDB 5SVK) and coordinate-
           verified biological-trimer allosteric antagonist contacts (V61, N190; PDB 5YVE).
     - Smooth-muscle adrenergic, neurokinin & central stress/monoamine pockets:
         * ADRA1A (NP_000671.2, 466 aa): 10/10 (100%) conserved (D106..F312, including
           cryo-EM 7YMJ alpha-1A/1D subtype-selectivity gate Phe308 [F7.35]).
         * ADRA1D (NP_000669.1, 572 aa): 10/10 (100%) conserved across verified human
           +76 TM6/TM7 CWFPFF coordinates (D176, V177, C180, S258, S262, W361, F364,
           F365, F384 [F7.35], F388 [F7.39]; feline XP_023107195.2 D179..F395).
         * TACR1 / NK1R (NP_001049.1, 407 aa): 8/8 (100%) conserved maropitant pocket
           (97.54% full-length human-cat identity).
         * NR3C1 (NP_000167.1, 777 aa): 4/4 DBD Zn-finger core (C421, C424, C438, C441)
           + 5/5 glucocorticoid LBD pocket (N564, Q570, R611, Q642, T739).
         * SLC6A4 / SERT (NP_001036.1, 630 aa): 9/9 (100%) conserved central S1
           antidepressant pocket (Y95..T497, including Ile172 across all 4 species).
2. Dated, Search-Bounded NCBI GEO Feline FIC / Urinary Bladder Omics Audit (2026-12-20):
     - Preserves exact submitted queries, NCBI translations, errorlists, warninglists,
       and series classifications across primary (Q1, Q2: 0 records) and expanded
       sensitivity (Q3: 5 records = 3 excluded non-bladder/non-FIC GSE series + 2 GSMs)
       searches, confirming 0 eligible primary feline FIC or bladder-urothelial RNA-seq
       series within recorded GEO search boundaries (and documenting urinary-bladder
       absence in cached GSE162142 and GSE43013 baselines).
3. Incremental Non-Overlapping 6-Compound FIC Expansion (175 -> 181 unique corpus
   connectivity graphs) + 15 Cross-Referenced Existing Corpus FIC Compounds +
   Pentosan Polysulfate Polymer Boundary + 24-PMID Machine-Verified Literature Manifest.

Usage:
    python -B scripts/feline_fic_neurogenic_triage.py --rebuild
    python -B scripts/feline_fic_neurogenic_triage.py --selftest
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from feline_metabolic_classifier import parse_smiles
from feline_pharmacology_cli import FelinePharmacologyEngine
from feline_prometabolite_scanner import (
    _canonical_mol_wl_hash as wl_canonical_graph_hash,
    load_all_repo_compounds as build_161_compound_library,
    scan_compound_prometabolites,
    score_molgraph_mechanistic,
)

BASE = SCRIPT_DIR.parent
DEFAULT_P1E_CACHE = BASE / "cache" / "ncbi_p1e"
DEFAULT_OUT_JSON = BASE / "data" / "feline-fic-triage.json"
DEFAULT_OUT_DOC = BASE / "docs" / "project1e-feline-fic.md"
P1F_JSON = BASE / "data" / "feline-carnivore-metabolism-atlas.json"
P1D_JSON = BASE / "data" / "feline-oscc-triage.json"

SCHEMA_VERSION = "1.3.0-p1e.4"

PINNED_FIC_PROVENANCE_SHA256: dict[str, str] = {
    "comparative_target_genomics": "4123fbe249f9178f74298c2d0035b81a82cac075d40702c7f6d5b9a5e67af4c2",
    "geo_feline_fic_bladder_omics_audit": "7dfc4aa72c7bf87167f5f1be5461a045d0ad6b6b6044e27bce5e9f8b44f85749",
    "verified_literature_manifest": "a7670d71857b29d1176ff3ce51d50e9bd0654bb11ac57fe256c0885f2aed204d",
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

FIC_TARGET_SPECS: list[dict[str, Any]] = [
    {
        "gene": "TRPV1",
        "protein_name": "Transient receptor potential cation channel subfamily V member 1",
        "pinned_human_accession": "NP_542437.2",
        "pinned_human_length": 839,
        "functional_axis": "sensory_afferent_nociceptor",
        "therapeutic_context": (
            "Capsaicin/proton/heat C-fiber bladder nociceptor hyperexcitable in feline FIC dorsal root ganglia "
            "(Sculptoreanu et al. 2005 PMID:15869946, PMID:15882787)"
        ),
        "coordinate_convention_note": (
            "Human 1-based canonical 839-aa protein (NP_542437.2). Human Glu649 corresponds to rat 838-aa Glu648 "
            "(MGDLEFT outer-pore proton sensor; human L648 precedes E649). Feline XP_003996439.1 (841 aa) carries "
            "Met549 at human Leu547 (matching canine/murine Met548), the classic vanilloid-pocket species switch."
        ),
        "sites": [
            (511, "Y", "S3:Y511", "sensory_vanilloid_pocket", "Vanilloid aromatic ring pi-stacking/flip switch Tyr511"),
            (512, "S", "S3:S512", "sensory_vanilloid_pocket", "Vanilloid neck H-bond Ser512"),
            (547, "L", "S4:L547_rat_M547", "sensory_vanilloid_pocket", "Species-variable vanilloid hydrophobicity gate Leu547 (-> Met549 in cat, Met548 in dog/mouse)"),
            (550, "T", "S4:T550", "sensory_vanilloid_pocket", "Vanilloid amide H-bond anchor Thr550"),
            (551, "N", "S4:N551", "sensory_vanilloid_pocket", "S4 vanilloid pocket polar floor Asn551"),
            (570, "E", "S4-S5:E570", "sensory_vanilloid_pocket", "S4-S5 linker vanilloid headgroup H-bond/gating transducer Glu570"),
            (600, "E", "pore:E600", "sensory_proton_gating", "Extracellular acid-sensitization proton sensor Glu600"),
            (649, "E", "pore:E649_rat_E648", "sensory_proton_gating", "Outer-pore direct proton-activation sensor Glu649 (rat Glu648)"),
        ],
    },
    {
        "gene": "P2RX3",
        "protein_name": "P2X purinoceptor 3",
        "pinned_human_accession": "NP_002550.2",
        "pinned_human_length": 397,
        "functional_axis": "sensory_afferent_nociceptor",
        "therapeutic_context": "Suburothelial ATP-gated mechanosensory nociceptor activated by urothelial stretch-evoked ATP release",
        "coordinate_convention_note": (
            "Human 1-based canonical 397-aa protein (NP_002550.2; PDB 5SVK ATP-bound & 5YVE AF-219/gefapixant "
            "biological trimer, auditing coordinate-supported allosteric contacts Val61 and Asn190); all 4 species "
            "share identical 397-aa length and 1-to-1 coordinates."
        ),
        "sites": [
            (61, "V", "5YVE:V61", "allosteric_antagonist_cleft", "Negative allosteric antagonist (AF-219) inner-portal hydrophobic contact Val61"),
            (63, "K", "5SVK:K63", "orthosteric_atp_pocket", "ATP gamma-phosphate salt-bridge Lys63"),
            (65, "K", "5SVK:K65", "orthosteric_atp_pocket", "Shared ATP triphosphate & allosteric-cleft anchor Lys65"),
            (172, "T", "5SVK:T172", "orthosteric_atp_pocket", "Adenine N1/N6 specific H-bond recognition Thr172"),
            (174, "F", "5SVK:F174", "orthosteric_atp_pocket", "Adenine purine ring pi-stacking Phe174"),
            (190, "N", "5YVE:N190", "allosteric_antagonist_cleft", "Lower-body / left-flipper allosteric antagonist H-bond contact Asn190"),
            (279, "N", "5SVK:N279", "orthosteric_atp_pocket", "Conserved NFR motif beta-phosphate H-bond Asn279"),
            (281, "R", "5SVK:R281", "orthosteric_atp_pocket", "Conserved NFR motif alpha/gamma-phosphate coordinator Arg281"),
            (299, "K", "5SVK:K299", "orthosteric_atp_pocket", "Pre-TM2 conserved ATP phosphate salt-bridge Lys299"),
        ],
    },
    {
        "gene": "ADRA1A",
        "protein_name": "Alpha-1A adrenergic receptor",
        "pinned_human_accession": "NP_000671.2",
        "pinned_human_length": 466,
        "functional_axis": "urethral_smooth_muscle_gpcr",
        "therapeutic_context": "Primary pre-prostatic/urethral smooth-muscle alpha-1A target of tamsulosin, prazosin, alfuzosin, and phenoxybenzamine",
        "coordinate_convention_note": (
            "Human 1-based canonical 466-aa isoform 1 (NP_000671.2; cryo-EM PDB 7YMJ tamsulosin complex). "
            "Separates Phe308 (Ballesteros-Weinstein F7.35, Phe in alpha-1A/1D vs Leu in alpha-1B — direct "
            "tamsulosin ethoxybenzene subtype-selectivity gate) from conserved amine-lid Phe312 (F7.39)."
        ),
        "sites": [
            (106, "D", "BW:D3.32", "orthosteric_gpcr_pocket", "TM3 protonated-amine salt-bridge anchor Asp106"),
            (107, "V", "BW:V3.33", "orthosteric_gpcr_pocket", "TM3 orthosteric hydrophobic wall Val107"),
            (110, "C", "BW:C3.36", "orthosteric_gpcr_pocket", "TM3 deep pocket floor Cys110"),
            (188, "S", "BW:S5.42", "orthosteric_gpcr_pocket", "TM5 catechol/methoxy H-bond donor Ser188"),
            (192, "S", "BW:S5.46", "orthosteric_gpcr_pocket", "TM5 polar H-bond network Ser192"),
            (285, "W", "BW:W6.48", "orthosteric_gpcr_pocket", "TM6 CWLPFF toggle-switch Trp285"),
            (288, "F", "BW:F6.51", "orthosteric_gpcr_pocket", "TM6 aromatic pi-stacking Phe288"),
            (289, "F", "BW:F6.52", "orthosteric_gpcr_pocket", "TM6 aromatic pocket wall Phe289"),
            (308, "F", "7YMJ_BW:F7.35", "orthosteric_gpcr_pocket", "TM7 alpha-1A/1D vs alpha-1B tamsulosin ethoxybenzene selectivity gate Phe308"),
            (312, "F", "7YMJ_BW:F7.39", "orthosteric_gpcr_pocket", "TM7 conserved amine-lid aromatic gate Phe312"),
        ],
    },
    {
        "gene": "ADRA1D",
        "protein_name": "Alpha-1D adrenergic receptor",
        "pinned_human_accession": "NP_000669.1",
        "pinned_human_length": 572,
        "functional_axis": "urethral_smooth_muscle_gpcr",
        "therapeutic_context": "Detrusor, intramural distal ureteral & spinal afferent alpha-1D co-target of tamsulosin, prazosin, and alfuzosin",
        "coordinate_convention_note": (
            "Human 1-based canonical 572-aa protein (NP_000669.1). Relative to ADRA1A, N-terminal extension shifts "
            "TM3/TM5 by +70 aa (D176, S258, S262), while a 6-aa longer ICL3 shifts TM6 (CWFPFF motif C360..F365) "
            "and TM7 by +76 aa (W361, F364, F365, F384 [F7.35], F388 [F7.39]; murine NP_038488.4 is 6 aa shorter in "
            "ICL3/N-term, placing those murine residues at W355..F382). Marked as homologous GPCR pocket positions."
        ),
        "sites": [
            (176, "D", "homolog_BW:D3.32", "orthosteric_gpcr_pocket", "Homologous TM3 amine salt-bridge Asp176"),
            (177, "V", "homolog_BW:V3.33", "orthosteric_gpcr_pocket", "Homologous TM3 hydrophobic wall Val177"),
            (180, "C", "homolog_BW:C3.36", "orthosteric_gpcr_pocket", "Homologous TM3 deep pocket Cys180"),
            (258, "S", "homolog_BW:S5.42", "orthosteric_gpcr_pocket", "Homologous TM5 H-bond Ser258"),
            (262, "S", "homolog_BW:S5.46", "orthosteric_gpcr_pocket", "Homologous TM5 polar Ser262"),
            (361, "W", "homolog_BW:W6.48", "orthosteric_gpcr_pocket", "Homologous TM6 CWFPFF toggle-switch Trp361"),
            (364, "F", "homolog_BW:F6.51", "orthosteric_gpcr_pocket", "Homologous TM6 CWFPFF aromatic Phe364"),
            (365, "F", "homolog_BW:F6.52", "orthosteric_gpcr_pocket", "Homologous TM6 CWFPFF aromatic Phe365"),
            (384, "F", "homolog_BW:F7.35", "orthosteric_gpcr_pocket", "Homologous TM7 alpha-1A/1D subtype-selectivity Phe384"),
            (388, "F", "homolog_BW:F7.39", "orthosteric_gpcr_pocket", "Homologous TM7 amine-lid aromatic Phe388"),
        ],
    },
    {
        "gene": "TACR1",
        "protein_name": "Substance-P / neurokinin-1 receptor (NK1R)",
        "pinned_human_accession": "NP_001049.1",
        "pinned_human_length": 407,
        "functional_axis": "neurogenic_inflammation_gpcr",
        "therapeutic_context": "Neurogenic bladder inflammation & central pain receptor targeted by feline-approved maropitant (Cerenia)",
        "coordinate_convention_note": "Human 1-based canonical 407-aa long isoform (NP_001049.1; PDB 6J20/6HLP); 407 aa across all 4 species.",
        "sites": [
            (89, "N", "6J20_BW:N2.61", "orthosteric_gpcr_pocket", "TM2 polar H-bond pocket Asn89"),
            (109, "N", "6J20_BW:N3.29", "orthosteric_gpcr_pocket", "TM3 antagonist H-bond Asn109"),
            (165, "Q", "6J20_BW:Q4.60", "orthosteric_gpcr_pocket", "TM4 key maropitant/aprepitant H-bond anchor Gln165"),
            (197, "H", "6J20_BW:H5.39", "orthosteric_gpcr_pocket", "TM5 benzhydryl/quinuclidine aromatic His197"),
            (264, "F", "6J20_BW:F6.51", "orthosteric_gpcr_pocket", "TM6 deep hydrophobic stacking Phe264"),
            (268, "F", "6J20_BW:F6.55", "orthosteric_gpcr_pocket", "TM6 upper antagonist wall Phe268"),
            (271, "P", "6J20_ECL3:P271", "orthosteric_gpcr_pocket", "TM6/ECL3 turn Pro271"),
            (287, "Y", "6J20_BW:Y7.35", "orthosteric_gpcr_pocket", "TM7 orthosteric lid Tyr287"),
        ],
    },
    {
        "gene": "NR3C1",
        "protein_name": "Glucocorticoid receptor",
        "pinned_human_accession": "NP_000167.1",
        "pinned_human_length": 777,
        "functional_axis": "hpa_stress_nuclear_receptor",
        "therapeutic_context": "HPA-axis / adrenal cortical stress-response receptor dysregulated in feline FIC (Westropp et al. 2019 PMID:30736893)",
        "coordinate_convention_note": (
            "Human 1-based canonical 777-aa isoform alpha (NP_000167.1); separates the 4-Cys Zn-finger I DNA-binding "
            "structural core from the 5-residue C-terminal steroid ligand-binding domain (LBD) pocket."
        ),
        "sites": [
            (421, "C", "DBD_Zn1:C421", "zn_finger_structural_core", "DBD first Zn-finger coordinating Cys421"),
            (424, "C", "DBD_Zn1:C424", "zn_finger_structural_core", "DBD first Zn-finger coordinating Cys424"),
            (438, "C", "DBD_Zn1:C438", "zn_finger_structural_core", "DBD first Zn-finger coordinating Cys438"),
            (441, "C", "DBD_Zn1:C441", "zn_finger_structural_core", "DBD first Zn-finger coordinating Cys441"),
            (564, "N", "LBD:N564", "nuclear_receptor_lbd_pocket", "LBD C11-hydroxyl steroid H-bond anchor Asn564"),
            (570, "Q", "LBD:Q570", "nuclear_receptor_lbd_pocket", "LBD A-ring C3-ketone H-bond Gln570"),
            (611, "R", "LBD:R611", "nuclear_receptor_lbd_pocket", "LBD A-ring C3-ketone H-bond Arg611"),
            (642, "Q", "LBD:Q642", "nuclear_receptor_lbd_pocket", "LBD D-ring C17-alpha-OH H-bond Gln642"),
            (739, "T", "LBD:T739", "nuclear_receptor_lbd_pocket", "LBD C20/C21 side-chain polar contact Thr739"),
        ],
    },
    {
        "gene": "SLC6A4",
        "protein_name": "Sodium-dependent serotonin transporter (SERT)",
        "pinned_human_accession": "NP_001036.1",
        "pinned_human_length": 630,
        "functional_axis": "central_monoamine_transporter",
        "therapeutic_context": "Central S1 antidepressant binding site targeted by fluoxetine, amitriptyline, clomipramine, and trazodone",
        "coordinate_convention_note": (
            "Human 1-based canonical 630-aa transporter (NP_001036.1; cryo-EM/X-ray PDB 5I6X/5I71); identical 630-aa "
            "length across all 4 species, with Ile172 conserved in human, cat, dog, and mouse."
        ),
        "sites": [
            (95, "Y", "5I6X_S1:Y95", "transporter_s1_orthosteric_pocket", "TM1 S1 floor gating Tyr95"),
            (98, "D", "5I6X_S1:D98", "transporter_s1_orthosteric_pocket", "TM1 protonated-amine salt-bridge Asp98"),
            (172, "I", "5I6X_S1:I172", "transporter_s1_orthosteric_pocket", "TM3 central hydrophobic SSRI potency gate Ile172 (conserved Ile172 across human/cat/dog/mouse)"),
            (176, "Y", "5I6X_S1:Y176", "transporter_s1_orthosteric_pocket", "TM3 aromatic extracellular-gate lid Tyr176"),
            (335, "F", "5I6X_S1:F335", "transporter_s1_orthosteric_pocket", "TM6a S1 extracellular gate Phe335"),
            (336, "S", "5I6X_S1:S336", "transporter_s1_orthosteric_pocket", "TM6 Na1/Cl- coupling Ser336"),
            (341, "F", "5I6X_S1:F341", "transporter_s1_orthosteric_pocket", "TM6b S1 aromatic cradle Phe341"),
            (438, "S", "5I6X_S1:S438", "transporter_s1_orthosteric_pocket", "TM8 S1 subsite B polar contact Ser438"),
            (497, "T", "5I6X_S1:T497", "transporter_s1_orthosteric_pocket", "TM10 halogen/trifluoromethyl pocket Thr497"),
        ],
    },
]

# Strictly non-overlapping 6-compound PubChem-verified FIC expansion (175 + 6 = 181 total unique corpus compounds)
NEW_FIC_COMPOUND_SPECS: list[dict[str, Any]] = [
    {
        "id": "tamsulosin",
        "name": "Tamsulosin (Flomax)",
        "drug_class": "Uroselective alpha-1A / alpha-1D adrenergic receptor antagonist",
        "primary_targets": ["ADRA1A", "ADRA1D"],
        "pubchem_cid": 129211,
        "formula": "C20H28N2O5S",
        "connectivity_smiles": "CCOC1=CC=CC=C1OCCNC(C)CC2=CC(=C(C=C2)OC)S(=O)(=O)N",
        "isomeric_smiles": "CCOC1=CC=CC=C1OCCN[C@H](C)CC2=CC(=C(C=C2)OC)S(=O)(=O)N",
        "inchikey": "DRHKJLXJIQTDTD-OAHLLOKOSA-N",
        "expected_tier1_traps": 2,
        "expected_tier2_watches": 1,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "Human uroselective alpha-1A/1D antagonist; used extra-label in cats for ureteral calculi and "
                "occasionally urethral spasm, with no FDA-approved feline veterinary label or randomized FIC/UO "
                "recurrence efficacy clearance."
            ),
            "published_feline_pk_or_clinical_studies": (
                "In a prospective urodynamic study of 5 healthy male cats, oral tamsulosin did not produce a "
                "consistent reduction in urethral pressure profile parameters (Wang et al. 2024 PMID:38381462; "
                "physiological healthy-cat urodynamics kept distinct from clinical FIC/urethral obstruction or "
                "ureteral calculi cohorts)."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Parent scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK (0 parent flags), BUT Phase I scanning "
                "unmasks 2 Tier-1 hidden phenolic traps (aryl_O_deethylation -> C18H24N2O5S and aryl_O_demethylation "
                "-> C19H26N2O5S, both flagging UGT1A6_planar_or_polyphenol and escalating effective tier to "
                "HIGH_RISK_PHASE1_PRODRUG_METABOLIC_TRAP — note tamsulosin is an active parent drug, not a "
                "pharmacological prodrug, under this inherited alert enum) plus 1 Tier-2 2-ethoxyphenol ether-"
                "cleavage watch (C8H10O2)."
            ),
            "curated_mechanistic_hypothesis": (
                "Although feline ADRA1A (10/10, including Phe308 [F7.35]) and ADRA1D (10/10, Phe384) pockets are "
                "100% conserved, human CYP3A4/CYP2D6 clearance of tamsulosin (Kamimura et al. 1998 PMID:9849639; "
                "Soeishi et al. 1996 PMID:8810034) generates O-deethylated (M-1, C18H24N2O5S) and O-demethylated "
                "(M-4, C19H26N2O5S; distinct from AM-1 o-ethoxyphenoxyacetic acid) phenolic metabolites that "
                "undergo extensive Phase II glucuronide and sulfate conjugation prior to renal excretion — "
                "predicting potential feline phenolic-metabolite accumulation and hypotension risk under UGT1A6 "
                "loss and sulfation saturation."
            ),
        },
    },
    {
        "id": "alfuzosin",
        "name": "Alfuzosin (Uroxatral)",
        "drug_class": "Quinazoline alpha-1 adrenergic receptor antagonist",
        "primary_targets": ["ADRA1A", "ADRA1D"],
        "pubchem_cid": 2092,
        "formula": "C19H27N5O4",
        "connectivity_smiles": "CN(CCCNC(=O)C1CCCO1)C2=NC3=CC(=C(C=C3C(=N2)N)OC)OC",
        "isomeric_smiles": "CN(CCCNC(=O)C1CCCO1)C2=NC3=CC(=C(C=C3C(=N2)N)OC)OC",
        "inchikey": "WNMJYKCGWZFFKR-UHFFFAOYSA-N",
        "expected_tier1_traps": 2,
        "expected_tier2_watches": 0,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "Human 6,7-dimethoxyquinazoline alpha-1 antagonist used off-label in limited veterinary urethral-"
                "spasm protocols; no feline regulatory approval or randomized feline recurrent-UO trial demonstrating "
                "efficacy."
            ),
            "published_feline_pk_or_clinical_studies": (
                "Limited observational/experimental feline urethral pressure reports exist without published feline "
                "Phase I/II metabolite pharmacokinetics or controlled FIC recurrence trials."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Parent scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK (0 parent flags), BUT Phase I scanning "
                "unmasks 2 regioisomeric Tier-1 hidden phenolic traps (C6- and C7-aryl_O_demethylation -> "
                "C18H25N5O4, flagging UGT1A6_planar_or_polyphenol and escalating effective tier to "
                "HIGH_RISK_PHASE1_PRODRUG_METABOLIC_TRAP on an active parent drug) with 0 Tier-2 watches."
            ),
            "curated_mechanistic_hypothesis": (
                "Alfuzosin shares the exact 6,7-dimethoxyquinazoline core of prazosin: hepatic CYP3A4 "
                "O-demethylation unmasks catechol/guaiacol-like phenolic quinazolines (C18H25N5O4) normally "
                "cleared via glucuronidation/sulfation, representing the same computational feline UGT1A6 metabolic "
                "watch as prazosin."
            ),
        },
    },
    {
        "id": "phenoxybenzamine",
        "name": "Phenoxybenzamine (Dibenzyline)",
        "drug_class": "Irreversible covalent haloalkylamine alpha-1 / alpha-2 adrenergic antagonist",
        "primary_targets": ["ADRA1A", "ADRA1D"],
        "pubchem_cid": 4768,
        "formula": "C18H22ClNO",
        "connectivity_smiles": "CC(COC1=CC=CC=C1)N(CCCl)CC2=CC=CC=C2",
        "isomeric_smiles": "CC(COC1=CC=CC=C1)N(CCCl)CC2=CC=CC=C2",
        "inchikey": "QZVCTJOXCFMACW-UHFFFAOYSA-N",
        "expected_tier1_traps": 0,
        "expected_tier2_watches": 3,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "Legacy extra-label veterinary irreversible alpha-antagonist used for feline post-obstructive "
                "internal urethral sphincter spasm (3-5 day onset to peak irreversible blockade; reflex tachycardia "
                "and systemic hypotension precautions)."
            ),
            "published_feline_pk_or_clinical_studies": (
                "Evaluated in classic experimental feline urethral pressure studies alongside striated-sphincter "
                "relaxants, but lacks placebo-controlled feline clinical trials demonstrating reduced UO recurrence."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Parent scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK with 0 Tier-1 traps and 3 Tier-2 oxidative "
                "watches (1 branched aryl-ether cleavage -> phenol C6H6O + 2 unblocked phenyl para-hydroxylation "
                "regioisomers -> C18H22ClNO2 on the phenoxy and N-benzyl rings)."
            ),
            "curated_mechanistic_hypothesis": (
                "Avoids immediate Tier-1 aryl-methoxy O-demethylation (unlike prazosin, alfuzosin, and tamsulosin), "
                "acting primarily via non-enzymatic intramolecular cyclization to a covalent ethylenimonium/"
                "aziridinium species, though CYP aryl hydroxylation and ether cleavage to phenol (captured by the "
                "3 Tier-2 watches) plus prolonged irreversible vascular alpha-blockade require clinical caution in "
                "hypovolemic post-obstructive cats."
            ),
        },
    },
    {
        "id": "dantrolene",
        "name": "Dantrolene (Dantrium)",
        "drug_class": "Sarcoplasmic reticulum RYR1 skeletal muscle relaxant (external striated urethral sphincter)",
        "primary_targets": ["RYR1_striated_external_urethral_sphincter"],
        "pubchem_cid": 6914273,
        "formula": "C14H10N4O5",
        "connectivity_smiles": "C1C(=O)NC(=O)N1N=CC2=CC=C(O2)C3=CC=C(C=C3)[N+](=O)[O-]",
        "isomeric_smiles": "C1C(=O)NC(=O)N1/N=C/C2=CC=C(O2)C3=CC=C(C=C3)[N+](=O)[O-]",
        "inchikey": "OZOMQRBLCMDCEG-VIZOYTHASA-N",
        "expected_tier1_traps": 0,
        "expected_tier2_watches": 0,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "Skeletal muscle relaxant carrying a human FDA boxed warning for idiosyncratic/dose-related "
                "hepatotoxicity; historically used extra-label in cats to relax the distal striated external "
                "urethral sphincter while avoiding oral diazepam, though feline hepatic monitoring is advised."
            ),
            "published_feline_pk_or_clinical_studies": (
                "Demonstrated striated distal-urethral pressure reduction in experimental feline urodynamic models, "
                "without modern randomized feline post-UO recurrence trials."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Neutral (E)-dantrolene (CID 6914273, C14H10N4O5; distinct from dantrolene anion CID 2951 "
                "[C14H9N4O5-] and sodium salt CID 6604100) scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK with 0 "
                "parent flags, 0 Tier-1 traps, and 0 Tier-2 watches (4-nitrophenyl-substituted furan + hydantoin "
                "has no aryl-alkyl ether, ester, or unblocked mono-phenyl ring; zero scanner flags reflect only "
                "absence of those modeled operators, NOT clearance of reductive hepatic liabilities)."
            ),
            "curated_mechanistic_hypothesis": (
                "Dantrolene features a 4-nitrophenyl-substituted furan linked via an acylhydrazone-like =N-N< "
                "hydantoin bridge (not a direct 5-nitrofuran). In human liver, alongside 5-hydroxydantrolene "
                "oxidation, nitroreduction generates aminodantrolene (a primary arylamine Ar-NH2) detoxified by "
                "NAT2 N-acetylation to acetamidodantrolene (Amano et al. 2018 PMID:29522712) — directly colliding "
                "with complete feline NAT2 loss (cats retain only NAT1; FC-03), providing a mechanistic rationale "
                "for feline hepatic/oxidative caution despite 0 UGT-scanner alerts."
            ),
        },
    },
    {
        "id": "oxybutynin",
        "name": "Oxybutynin (Ditropan)",
        "drug_class": "Antimuscarinic (CHRM3 / CHRM2) detrusor smooth-muscle antispasmodic",
        "primary_targets": ["CHRM3_detrusor_antimuscarinic"],
        "pubchem_cid": 4634,
        "formula": "C22H31NO3",
        "connectivity_smiles": "CCN(CC)CC#CCOC(=O)C(C1CCCCC1)(C2=CC=CC=C2)O",
        "isomeric_smiles": "CCN(CC)CC#CCOC(=O)C(C1CCCCC1)(C2=CC=CC=C2)O",
        "inchikey": "XIQVNETUBQGFHX-UHFFFAOYSA-N",
        "expected_tier1_traps": 0,
        "expected_tier2_watches": 1,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "Human antimuscarinic bladder antispasmodic; STRICTLY CONTRAINDICATED in cats with active or "
                "suspected urethral obstruction, post-obstructive detrusor atony, glaucoma, or ileus due to "
                "anticholinergic urinary-retention hazard."
            ),
            "published_feline_pk_or_clinical_studies": (
                "Occasionally cited empirically for refractory non-obstructive detrusor hyperreflexia; lacks "
                "controlled feline FIC clinical trials or feline pharmacokinetic validation."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Parent scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK with 0 Tier-1 hidden traps and 1 Tier-2 "
                "phenyl_para_hydroxylation watch (-> phenolic C22H31NO4, unmasking UGT1A6_planar_or_polyphenol). "
                "Note: ester hydrolysis generates quaternary 2-cyclohexyl-2-hydroxy-2-phenylacetic acid (C14H18O3), "
                "which does not match Tier-1 aryl-COOH or gem-dimethyl fibrate-COOH rules."
            ),
            "curated_mechanistic_hypothesis": (
                "Undergoes extensive first-pass CYP3A4 N-deethylation to active N-desethyloxybutynin (high "
                "antimuscarinic burden) plus esterase cleavage and phenyl ring hydroxylation; clinically, "
                "antimuscarinic urinary retention in a male cat at risk for urethral plug/spasm obstruction poses "
                "a far greater acute hazard than detrusor urgency."
            ),
        },
    },
    {
        "id": "n_acetylglucosamine",
        "name": "N-Acetyl-D-glucosamine (NAG)",
        "drug_class": "Oral aminosugar urothelial glycosaminoglycan (GAG) precursor nutraceutical",
        "primary_targets": ["urothelial_GAG_barrier_substrate"],
        "pubchem_cid": 439174,
        "formula": "C8H15NO6",
        "connectivity_smiles": "CC(=O)NC1C(C(C(OC1O)CO)O)O",
        "isomeric_smiles": "CC(=O)N[C@@H]1[C@H]([C@@H]([C@H](OC1O)CO)O)O",
        "inchikey": "OVRNDRQMDRJTHS-RTRLPJTCSA-N",
        "expected_tier1_traps": 0,
        "expected_tier2_watches": 0,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "Widely marketed veterinary OTC oral urinary supplement for feline FIC; well tolerated orally, "
                "but clinical guidelines prioritize Multimodal Environmental Modification (MEMO, PMID:16616567; "
                "PMID:30736893), canned/wet-diet urinary dilution, and adequate analgesia over GAG nutraceuticals."
            ),
            "published_feline_pk_or_clinical_studies": (
                "In a 40-cat randomized double-blind placebo-controlled 6-month FIC clinical trial, oral NAG "
                "showed no significant clinical advantage over placebo (Gunn-Moore & Shenoy 2004 PMID:15265477). "
                "A subsequent 19-cat FIC biomarker study demonstrated increased plasma GAG concentrations during "
                "high-dose oral NAG administration without establishing clinical recurrence prevention "
                "(Panchaphanpong et al. 2011 PMID:21627533)."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Endogenous hexosamine scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK (0 parent flags, 0 Tier-1/2 "
                "metabolites; hydrophilic sugar triggers likely_renal_clearance_ckd_adjust_flag = True, "
                "estimated_logP = -2.488, estimated_TPSA = 119.25)."
            ),
            "curated_mechanistic_hypothesis": (
                "Serves as an endogenous UDP-GlcNAc metabolic control: zero modeled feline Phase I/II scanner "
                "alerts, illustrating the core NioLiv principle that metabolic benignity does not imply clinical "
                "efficacy when randomized feline FIC outcome trials are null (PMID:15265477)."
            ),
        },
    },
]

# 15 verified existing corpus compounds cross-referenced for FIC / FLUTD (0 duplicate rows added!)
EXISTING_CORPUS_FIC_CROSSREFS: list[dict[str, str]] = [
    {
        "id": "prazosin",
        "fic_role": "Quinazoline alpha-1 antagonist (historical post-UO urethral spasm standard — NULL feline RCTs)",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical (Tier-1 hidden aryl_O_demethylation trap). Two randomized placebo-"
            "controlled feline post-UO trials found no statistically significant reduction in recurrent urethral "
            "obstruction versus placebo (Reineke et al. 2017 PMID:28510274 [n=47, underpowered null]; Hanson et al. "
            "2021 PMID:33749375 [n=65 completers, 11/37 prazosin vs 5/28 placebo, P=0.27]), and a separate 388-case "
            "retrospective observational cohort associated prazosin use with higher recurrence (Conway et al. 2022 "
            "PMID:35290210)."
        ),
    },
    {
        "id": "amitriptyline",
        "fic_role": "Tricyclic antidepressant / neuropathic analgesic (NULL short-term acute FIC RCTs vs chronic refractory use)",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical (SLC6A4 9/9 conserved; 0 Tier-1 / 0 Tier-2 native scanner alerts, "
            "with literature hepatic CYP2C19 N-demethylation + CYP2D6 benzylic/aromatic hydroxylation intersecting "
            "feline CYP2C21P/CYP2C41 collapse [v3c]). Two controlled short-term acute idiopathic FLUTD/FIC trials "
            "showed no clinical benefit over placebo (Kraijer et al. 2003 PMID:12765630; Kruger et al. 2003 "
            "PMID:12675297, noting faster sign recurrence after abrupt withdrawal); anticholinergic urinary "
            "retention is hazardous in obstructed cats."
        ),
    },
    {
        "id": "clomipramine",
        "fic_role": "Tricyclic antidepressant (behavioral stress / urine-spraying adjunct)",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical. SLC6A4 9/9 conserved; human CYP2C19 N-demethylation + CYP2D6 ring "
            "hydroxylation intersect feline CYP2C21P/CYP2C41 collapse (v3c) and UGT1A6 phenolic-metabolite limits, "
            "with anticholinergic urinary-retention caution."
        ),
    },
    {
        "id": "fluoxetine",
        "fic_role": "Selective serotonin reuptake inhibitor (chronic environmental/behavioral stress adjunct alongside MEMO)",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth. SLC6A4 S1 pocket 9/9 conserved (including Ile172). N-demethylated to "
            "active long-half-life norfluoxetine (CYP2C/CYP2D saturation prolongs feline steady-state "
            "accumulation); lacks tricyclic antimuscarinic affinity, though reversible feline fluoxetine-"
            "associated urinary retention has been reported clinically in a cat (2022 2-author case report, "
            "PMID:35966899)."
        ),
    },
    {
        "id": "trazodone",
        "fic_role": "Serotonin antagonist/reuptake inhibitor (acute hospital/vet-visit anxiolysis in FIC cats)",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth (0 Tier-1 / 0 Tier-2 native scanner alerts). Hepatic CYP3A4 cleavage "
            "generates active m-chlorophenylpiperazine (mCPP) alongside aromatic hydroxylation; sedative/"
            "hypotensive caution in azotemic post-UO cats."
        ),
    },
    {
        "id": "buprenorphine",
        "fic_role": "First-line feline FIC visceral analgesic (partial mu-opioid agonist)",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical. Essential acute FIC analgesic standard alongside MEMO (PMID:30736893); "
            "carries a free phenolic OH flagged for feline UGT1A6 deficiency (cleared via retained feline UGT1A1/2B-"
            "independent biliary & CYP3A4 N-dealkylation pathways at slower rates than in dogs)."
        ),
    },
    {
        "id": "butorphanol",
        "fic_role": "Short-acting kappa-agonist / mu-antagonist opioid analgesic",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical. Direct phenolic UGT1A6 alert; short duration (~1-2 h visceral "
            "analgesia in cats) often makes buprenorphine preferred for sustained FIC pain control."
        ),
    },
    {
        "id": "gabapentin",
        "fic_role": "Alpha-2-delta calcium-channel neuromodulator / hospital-stress anxiolytic",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth (Project 1 CKD PBPK projection under a 100%-unchanged renal GFR-"
            "filtration model assumption: IRIS Stage 3 AUCu 3.225x, Stage 4 6.812x; exclusive unchanged renal "
            "elimination is established in humans whereas dogs convert ~34% of a dose to N-methylgabapentin "
            "alongside renal excretion [Radulovic et al. 1995 PMID:7600909] and direct feline metabolic mass-"
            "balance remains uncertain; elevated sampled serum gabapentin concentrations were documented "
            "clinically in cats with IRIS Stage 2-3 CKD by Quimby et al. 2022 PMID:35195476 without directly "
            "validating the Stage 4 AUCu point projection) -> warrants dose/interval reduction in post-"
            "obstructive azotemic AKI or comorbid CKD cats to avoid profound ataxia/obtundation."
        ),
    },
    {
        "id": "pregabalin",
        "fic_role": "Alpha-2-delta neuromodulator / feline transport-anxiolytic (Bonqat)",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth. Like gabapentin, modeled as predominantly cleared by renal glomerular "
            "filtration with minimal hepatic conjugation -> post-obstructive AKI / IRIS Stage 3-4 CKD dose "
            "adjustment caution."
        ),
    },
    {
        "id": "maropitant",
        "fic_role": "Feline-approved NK1R (TACR1) antagonist (anti-emetic; exploratory neurogenic bladder inflammation target)",
        "clinical_and_feline_adme_summary": (
            "Already in v1_vet_otc. TACR1 pocket 8/8 (100%) conserved (97.54% full-protein identity); Phase I "
            "scanner flags Tier-1 methoxybenzyl aryl_O_demethylation unmasking, and controlled clinical proof of "
            "feline FIC pain/recurrence efficacy remains unestablished."
        ),
    },
    {
        "id": "meloxicam",
        "fic_role": "Oxicam NSAID — STRICT POST-OBSTRUCTIVE AKI & US FDA REPEATED-DOSE BOXED WARNING",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth. Carries US FDA boxed warning stating repeated use of meloxicam in cats "
            "has been associated with acute renal failure and death, AND NSAIDs are strictly contraindicated in "
            "dehydrated or post-obstructive azotemic FLUTD/UO cats (moreover randomized feline post-UO NSAID trials "
            "have not demonstrated reduced recurrent obstruction)."
        ),
    },
    {
        "id": "robenacoxib",
        "fic_role": "Feline-approved COX-2-selective NSAID (Onsior) — STRICT POST-OBSTRUCTIVE AKI PRECAUTION",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth. Short blood half-life COX-2-selective arylacetic NSAID; must be withheld "
            "in dehydrated, hypotensive, or post-renal azotemic obstructed FLUTD cats until normovolemia and renal "
            "function are confirmed."
        ),
    },
    {
        "id": "diazepam",
        "fic_role": "Benzodiazepine striated-sphincter relaxant — ROUTE-SPECIFIC ORAL FULMINANT HEPATIC FAILURE HAZARD",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth. Repeated ORAL diazepam administration in domestic cats is associated with "
            "idiosyncratic, rapidly fatal fulminant hepatic necrosis (11-cat clinical case series, Center et al. "
            "1996 PMID:8755982); oral diazepam should be avoided for outpatient feline urethral-spasm management "
            "(keeping this route-specific oral hepatotoxicity distinct from single-dose IV emergency seizure use)."
        ),
    },
    {
        "id": "phenazopyridine",
        "fic_role": "STRICTLY CONTRAINDICATED human OTC urinary tract analgesic (AZO / Pyridium)",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth. Severe owner-medication hazard: causes rapidly progressive feline "
            "methemoglobinemia, Heinz-body oxidative hemolytic anemia, icterus, and death in cats (Harvey & "
            "Kornick 1976 PMID:956020) due to reactive azo/arylamine metabolites + absent feline UGT1A6/NAT2 and "
            "oxidant-vulnerable feline hemoglobin (8-10 reactive sulfhydryls per tetramer)."
        ),
    },
    {
        "id": "methylene_blue",
        "fic_role": "CONTRAINDICATED in human urinary antiseptic combinations (Heinz-body hemolytic anemia hazard)",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth (phenothiazinium cation composition C16H18N3S+; stored in frozen-v0 table "
            "without formal '+' suffix). Urinary antiseptics containing methylene blue cause severe, potentially "
            "fatal Heinz-body hemolytic anemia in cats (Schechter et al. 1973 PMID:4683541). Toxicologic nuance: "
            "controlled single IV dose reversal of experimental nitrite-induced methemoglobinemia without acute "
            "Heinz-body crisis has been reported (Rumbeiha & Oehme 1992 PMID:1509670), underscoring dose/regimen-"
            "dependent cumulative erythrocyte oxidative toxicity that strictly contraindicates urinary-antiseptic use."
        ),
    },
]

# Polymeric macromolecule documented outside fixed-MW small-molecule parse_smiles() scope
MACROMOLECULAR_POLYMER_BOUNDARIES: list[dict[str, str]] = [
    {
        "id": "pentosan_polysulfate",
        "name": "Pentosan polysulfate sodium (PPS / Elmiron / Cartrophen)",
        "chemical_form": "Semisynthetic sulfated beta-D-xylopyranose polysaccharide polymer (MW 4,000-6,000 Da per human DailyMed ELMIRON label)",
        "feline_status": "POLYMER_OUTSIDE_SMALL_MOLECULE_SMILES_SCOPE_AND_NULL_FELINE_CLINICAL_TRIALS",
        "route_specific_feline_evidence": (
            "Excluded from organic single-molecule SMILES scoring due to polydisperse 4,000-6,000 Da sulfated "
            "xylan chain distribution. Route-specific controlled feline trials have not demonstrated clinical "
            "superiority over placebo: (1) subcutaneous PPS vs placebo in 18 cats with non-obstructive idiopathic "
            "FLUTD showed no significant difference between groups (Wallius & Tidholm 2009 PMID:18996037); and "
            "(2) intravesical PPS instillation vs placebo in cats with obstructive FLUTD yielded statistically "
            "indistinguishable recurrent urethral obstruction rates (3/18 [16.7%] PPS vs 3/17 [17.6%] placebo, "
            "P = 1.000; Delille et al. 2016 PMID:26116618). Evidence-based FIC management instead centers on "
            "Multimodal Environmental Modification (MEMO, Buffington et al. 2006 PMID:16616567; Westropp et al. "
            "2019 PMID:30736893), wet-diet urinary dilution, and opioid analgesia."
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


def _build_geo_audit_summary(p1e_cache: Path) -> dict[str, Any]:
    raw = json.loads((p1e_cache / "fic_geo_manifest.json").read_text(encoding="utf-8"))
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
        "sensitivity_series_classifications": [
            {
                "accession": "GSE121156",
                "n_samples": 4,
                "assay": "Non-coding RNA profiling by high throughput sequencing",
                "eligibility": "EXCLUDED_FROM_PRIMARY_FIC_UROTHELIAL_TRANSCRIPTOMICS",
                "reason": "Profiles urinary exosomal miRNAs associated with feline/canine renal disease rather than FIC bladder/urothelial mRNA expression.",
            },
            {
                "accession": "GSE223748",
                "n_samples": 15043,
                "assay": "Methylation profiling by array",
                "eligibility": "EXCLUDED",
                "reason": "Mammalian Methylation Consortium DNA methylation array (feline blood/liver samples), not bladder/FIC RNA-seq.",
            },
            {
                "accession": "GSE255296",
                "n_samples": 29,
                "assay": "Expression profiling by high throughput sequencing",
                "eligibility": "EXCLUDED",
                "reason": "Feline MYBPC3-associated hypertrophic cardiomyopathy interventricular septum snRNA-seq (matched on generic word 'obstruction' in LVOT obstruction).",
            },
        ],
        "cached_healthy_baseline_organ_check": {
            "GSE162142_feline_organs_sampled": ["Kidney", "Liver", "Lung", "Spleen", "Skeletal-muscle", "Heart", "Adipose"],
            "GSE43013_feline_organs_sampled": ["Liver", "Kidney", "Brain"],
            "urinary_bladder_sampled_in_cached_baselines": False,
        },
        "eligible_primary_feline_fic_or_bladder_rnaseq_series_n": 0,
        "conclusion": (
            "No eligible primary feline FIC or urinary-bladder/urothelial transcriptomic RNA-seq series was "
            "identified within the recorded NCBI GEO search boundaries as of 2026-12-20 (and neither GSE162142 "
            "nor GSE43013 sampled feline urinary bladder). In accordance with NioLiv epistemic guardrails, no "
            "renal, rodent, or human interstitial-cystitis matrix is substituted as surrogate feline bladder data."
        ),
    }


def _evaluate_6_new_fic_compounds(
    p1e_cache: Path | None, engine: FelinePharmacologyEngine
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    pubchem_cache: dict[str, Any] = {}
    if p1e_cache is not None and (p1e_cache / "fic_pubchem_6compounds.json").exists():
        pubchem_cache = json.loads((p1e_cache / "fic_pubchem_6compounds.json").read_text(encoding="utf-8"))

    if not P1F_JSON.exists() or not P1D_JSON.exists():
        raise FileNotFoundError(f"Required prior Phase 2 extensions missing: {P1F_JSON}, {P1D_JSON}")

    base_161 = build_161_compound_library()
    p1f_entries = json.loads(P1F_JSON.read_text(encoding="utf-8"))["fhl_clinical_and_nutritional_pharmacology_triage"]["compounds"]
    p1d_entries = json.loads(P1D_JSON.read_text(encoding="utf-8"))["oscc_pharmacology_triage"]["compounds"]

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

    for ext_name, entries in (("p1f", p1f_entries), ("p1d", p1d_entries)):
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
    records: list[dict[str, Any]] = []

    for spec in NEW_FIC_COMPOUND_SPECS:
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
        ):
            raise ValueError(f"Stereochemical vs connectivity scanner divergence on {cid}")
        if scan_conn["n_tier1_hidden_traps"] != spec["expected_tier1_traps"]:
            raise ValueError(f"Tier-1 mismatch on {cid}: got {scan_conn['n_tier1_hidden_traps']}")
        if scan_conn["n_tier2_para_hydroxylation_watches"] != spec["expected_tier2_watches"]:
            raise ValueError(f"Tier-2 mismatch on {cid}: got {scan_conn['n_tier2_para_hydroxylation_watches']}")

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

        t1_rxns = [
            {
                "reaction": m["reaction"],
                "metabolite_formula": m["metabolite_formula"],
                "metabolite_graph_wl_hash": m["metabolite_graph_wl_hash"],
                "newly_unmasked_flags": list(m.get("newly_unmasked_flags", [])),
            }
            for m in scan_conn["tier1_unmasked_metabolites"]
        ]
        t2_rxns = [
            {
                "reaction": m["reaction"],
                "metabolite_formula": m["metabolite_formula"],
                "metabolite_graph_wl_hash": m["metabolite_graph_wl_hash"],
                "newly_unmasked_flags": list(m.get("newly_unmasked_flags", [])),
            }
            for m in scan_conn["tier2_oxidative_watch_metabolites"]
        ]
        unmasked_flags = sorted({fl for m in (t1_rxns + t2_rxns) for fl in m["newly_unmasked_flags"]})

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
                "n_tier1_hidden_traps": scan_conn["n_tier1_hidden_traps"],
                "n_tier2_oxidative_watches": scan_conn["n_tier2_para_hydroxylation_watches"],
                "unmasked_flags": unmasked_flags,
                "tier1_reactions": t1_rxns,
                "tier2_reactions": t2_rxns,
                "connectivity_vs_isomeric_invariant": True,
            },
            "evidence_tiers": dict(spec["evidence_tiers"]),
        })

    non_overlap_summary = {
        "prior_base_library_n": len(base_161),
        "prior_project1f_extension_n": len(p1f_entries),
        "prior_project1d_extension_n": len(p1d_entries),
        "prior_total_n": prior_total_n,
        "project1e_new_compounds_n": len(records),
        "new_total_unique_corpus_n": len(existing_wl_hashes),
        "overlap_checked_by": ["canonical_id", "normalized_id", "wl_canonical_graph_sha256", "pubchem_cid"],
        "duplicate_conflicts_found": conflicts_found,
    }
    return records, non_overlap_summary


def build_fic_artifact(p1e_cache: Path) -> dict[str, Any]:
    orth_raw = json.loads((p1e_cache / "fic_orthologs_4species.json").read_text(encoding="utf-8"))
    lit_manifest = json.loads((p1e_cache / "fic_pubmed_manifest.json").read_text(encoding="utf-8"))

    target_audits: list[dict[str, Any]] = []
    by_category_counts: dict[str, list[int]] = {}

    for spec in FIC_TARGET_SPECS:
        g = spec["gene"]
        recs = orth_raw[g]
        h_rec, c_rec, d_rec, m_rec = recs["human"], recs["cat"], recs["dog"], recs["mouse"]
        h_seq, c_seq, d_seq, m_seq = h_rec["sequence"], c_rec["sequence"], d_rec["sequence"], m_rec["sequence"]

        if h_rec["accession"] != spec["pinned_human_accession"] or len(h_seq) != spec["pinned_human_length"]:
            raise ValueError(f"Pinned human RefSeq mismatch on {g}: {h_rec['accession']} len={len(h_seq)}")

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
        sub_counts: dict[str, list[int]] = {}

        for pos, exp_aa, struct_label, cat_tag, role_label in spec["sites"]:
            actual_h = h_seq[pos - 1]
            if actual_h != exp_aa:
                raise ValueError(f"Human residue assertion failed on {g} pos {pos}: expected {exp_aa}, got {actual_h}")
            c_pos, c_aa = c_map[pos]
            d_pos, d_aa = d_map[pos]
            m_pos, m_aa = m_map[pos]
            same_cat = (actual_h == c_aa)
            if same_cat:
                n_cat_same += 1

            for dmap in (sub_counts, by_category_counts):
                dmap.setdefault(cat_tag, [0, 0])
                dmap[cat_tag][1] += 1
                if same_cat:
                    dmap[cat_tag][0] += 1

            site_rows.append({
                "human_pos_1based": pos,
                "human_aa": actual_h,
                "structural_or_bw_coord": struct_label,
                "domain_category": cat_tag,
                "functional_role": role_label,
                "cat_fca126_pos_1based": c_pos,
                "cat_aa": c_aa,
                "dog_pos_1based": d_pos,
                "dog_aa": d_aa,
                "mouse_pos_1based": m_pos,
                "mouse_aa": m_aa,
                "conserved_in_cat": same_cat,
                "substitution_in_cat": None if same_cat else f"{actual_h}{pos}{c_aa} (cat pos {c_pos})",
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
            "cat_conservation_total": f"{n_cat_same}/{len(site_rows)}",
            "cat_conservation_by_domain": {
                k: {"conserved": v[0], "total": v[1], "ratio_str": f"{v[0]}/{v[1]}"}
                for k, v in sub_counts.items()
            },
            "site_alignments": site_rows,
        })

    geo_summary = _build_geo_audit_summary(p1e_cache)
    engine = FelinePharmacologyEngine()
    new_compounds, non_overlap_summary = _evaluate_6_new_fic_compounds(p1e_cache, engine)

    # Verify all 15 cross-referenced existing corpus compounds exist in base 161 library
    base_by_id = {c["id"]: c for c in build_161_compound_library()}
    verified_xrefs: list[dict[str, Any]] = []
    for xr in EXISTING_CORPUS_FIC_CROSSREFS:
        if xr["id"] not in base_by_id:
            raise RuntimeError(f"Cross-referenced compound {xr['id']} missing from base 161 library")
        bc = base_by_id[xr["id"]]
        verified_xrefs.append({
            "id": xr["id"],
            "name": bc["name"],
            "existing_source_panel": bc["source"],
            "formula": bc["formula"],
            "fic_role": xr["fic_role"],
            "clinical_and_feline_adme_summary": xr["clinical_and_feline_adme_summary"],
        })

    return {
        "schema_version": SCHEMA_VERSION,
        "project": "Project 1e — Feline Idiopathic Cystitis (FIC / FLUTD) Neuro-Urothelial Target Genomics, GEO Bladder Omics Audit & Pharmacology Triage",
        "purpose_context": (
            "Open, non-commercial veterinary clinical pharmacology and translational urinary/neuro-urothelial "
            "health synthesis created under the NioLiv / Feline Conjectures initiative for domestic cat welfare."
        ),
        "reproducibility_environment": REPRODUCIBILITY_LOCK_SPEC,
        "alignment_methodology": {
            "algorithm": "Biopython PairwiseAligner global alignment",
            "substitution_matrix": "BLOSUM62",
            "open_gap_score": -10.0,
            "extend_gap_score": -0.5,
            "feline_reference_assembly_proteins": "F.catus_Fca126_mat1.0 NCBI RefSeq",
            "total_ortholog_records_verified": 28,
            "total_human_positions_audited": sum(v[1] for v in by_category_counts.values()),
        },
        "headline_findings": {
            "cat_conservation_by_domain_category": {
                k: {"conserved": v[0], "total": v[1], "ratio_str": f"{v[0]}/{v[1]}"}
                for k, v in by_category_counts.items()
            },
            "sole_feline_target_pocket_substitution": "TRPV1 L547M (human Leu547 -> feline Met549, canine/murine Met548)",
            "eligible_primary_feline_fic_or_bladder_geo_rnaseq_series": 0,
            "new_non_overlapping_compounds_added": len(new_compounds),
            "prior_corpus_compounds": non_overlap_summary["prior_total_n"],
            "expanded_total_unique_corpus_compounds": non_overlap_summary["new_total_unique_corpus_n"],
            "existing_corpus_fic_cross_references_n": len(verified_xrefs),
            "new_tier1_hidden_prometabolite_traps_uncovered": [
                c["id"]
                for c in new_compounds
                if c["phase1_prometabolite_prediction"]["prometabolite_category"] == "TIER1_HIDDEN_PRO_METABOLITE_BLINDSPOT"
            ],
        },
        "verified_literature_manifest": lit_manifest,
        "comparative_target_genomics": target_audits,
        "geo_feline_fic_bladder_omics_audit": geo_summary,
        "fic_pharmacology_triage": {
            "non_overlap_audit": non_overlap_summary,
            "compounds": new_compounds,
            "cross_referenced_existing_corpus_compounds": verified_xrefs,
            "macromolecular_polymer_boundaries": MACROMOLECULAR_POLYMER_BOUNDARIES,
        },
    }


def render_markdown(doc: dict[str, Any]) -> str:
    hf = doc["headline_findings"]
    dc = hf["cat_conservation_by_domain_category"]
    geo = doc["geo_feline_fic_bladder_omics_audit"]
    ph = doc["fic_pharmacology_triage"]

    lines: list[str] = [
        "# Project 1e — Feline Idiopathic Cystitis (`FIC` / `FLUTD`) Neuro-Urothelial Target Genomics, GEO Bladder Omics Audit & Urinary Pharmacology Triage",
        "",
        f"> **Schema Version:** `{doc['schema_version']}` | **Program:** *Feline Conjectures* (a creation of the **NioLiv** project)  ",
        "> **Altruistic Purpose & Clinical Boundary:** Open, non-commercial veterinary clinical pharmacology and translational urinary-tract synthesis for domestic cats (*Felis catus*). Computational target conservation and Phase I/II metabolic flags generate testable veterinary pharmacology hypotheses and highlight adverse-event contraindications — they do **not** establish clinical drug efficacy or veterinary prescribing instructions.",
        "",
        "---",
        "",
        "## 1. Executive Summary: Pocket Conservation vs. Null Clinical RCTs & Hidden Feline Metabolic Traps",
        "",
        "Feline idiopathic/interstitial cystitis (`FIC`) accounts for `~55–65%` of non-obstructive feline lower urinary tract disease (`FLUTD`) in cats `<10` years of age and drives severe pain, owner distress, and life-threatening recurrent urethral obstruction (`UO`). Combining 4-species `F.catus_Fca126_mat1.0` RefSeq alignments (`28` full-length proteins across `7` neuro-urothelial targets), a dated NCBI GEO bladder omics availability audit, and Phase I/II feline ADME triage reveals three core findings:",
        "",
        "1. **Domain-Separated Neuro-Urothelial Pocket Conservation & the `TRPV1 L547M` Vanilloid Switch:**",
        f"   - Orthosteric GPCR pockets (**`ADRA1A` `10/10`**, **`ADRA1D` `10/10`**, **`TACR1`/`NK1R` `8/8`** -> `{dc['orthosteric_gpcr_pocket']['ratio_str']}`), purinergic **`P2RX3` ATP (`{dc['orthosteric_atp_pocket']['ratio_str']}`) & allosteric (`{dc['allosteric_antagonist_cleft']['ratio_str']}`)** sites, central **`SLC6A4`/`SERT` S1 (`{dc['transporter_s1_orthosteric_pocket']['ratio_str']}`, including `Ile172`)**, and **`NR3C1` Zn-finger (`{dc['zn_finger_structural_core']['ratio_str']}`) + glucocorticoid LBD (`{dc['nuclear_receptor_lbd_pocket']['ratio_str']}`)** are **`100%` conserved** between human and domestic cat (`Fca126`).",
        f"   - Across sensory **`TRPV1`** (`{dc['sensory_vanilloid_pocket']['ratio_str']}` vanilloid pocket; `{dc['sensory_proton_gating']['ratio_str']}` proton sensor `E600`/`E649` [rat `E648`]), domestic cat carries **`L547M` (`human Leu547 -> feline Met549`, matching canine/murine `Met548`)** alongside documented capsaicin hyperexcitability in primary feline FIC dorsal root ganglion neurons ([Sculptoreanu et al. 2005, PMID:15869946](https://pubmed.ncbi.nlm.nih.gov/15869946/); [PMID:15882787](https://pubmed.ncbi.nlm.nih.gov/15882787/)).",
        "2. **Transparent Negative GEO Audit (`0` Eligible Primary Feline FIC / Urinary-Bladder RNA-seq Series):**",
        "   - Dated NCBI GEO queries (`2026-12-20`) across primary (`Q1`, `Q2`: `0` records) and expanded sensitivity (`Q3`: `5` records = `3` excluded non-bladder/non-FIC `GSE` series `GSE121156`, `GSE223748`, `GSE255296` + `2` `GSM` records) identify **`0` public primary feline FIC or bladder-urothelial mRNA-seq datasets** within recorded search boundaries (and cached `GSE162142` / `GSE43013` multi-organ baselines did not sample urinary bladder).",
        f"3. **Double Hidden Tier-1 Phenolic Unmasking in Off-Label $\\alpha_1$-Antagonists (`tamsulosin` & `alfuzosin`) + Null RCT Honesty (`175 -> {ph['non_overlap_audit']['new_total_unique_corpus_n']}` Unique Compounds):**",
        "   - Both **`tamsulosin`** (`Low` parent -> `2` Tier-1 traps: `aryl_O_deethylation` `C18H24N2O5S` [`M-1`] + `aryl_O_demethylation` `C19H26N2O5S` [`M-4`, distinct from `AM-1` *o*-ethoxyphenoxyacetic acid; [PMID:9849639](https://pubmed.ncbi.nlm.nih.gov/9849639/), [PMID:8810034](https://pubmed.ncbi.nlm.nih.gov/8810034/)] + `1` Tier-2 watch `C8H10O2`) and **`alfuzosin`** (`Low` parent -> `2` regioisomeric Tier-1 `aryl_O_demethylation` traps `C18H25N5O4`) share **`prazosin`'s** Phase I phenolic unmasking collision with absent feline `UGT1A6`, while **`dantrolene`** (`CID 6914273`, `C14H10N4O5`, `0` UGT-scanner alerts) carries a distinct reductive **`aminodantrolene` -> absent feline `NAT2`** hepatic caution ([PMID:29522712](https://pubmed.ncbi.nlm.nih.gov/29522712/)).",
        "   - Critically, **target pocket conservation and metabolic cleanliness do not imply clinical FIC/UO efficacy**: placebo-controlled feline randomized clinical trials are null or non-superior to placebo across **`prazosin`** ([PMID:28510274](https://pubmed.ncbi.nlm.nih.gov/28510274/), [PMID:33749375](https://pubmed.ncbi.nlm.nih.gov/33749375/)), oral **`N-acetyl-D-glucosamine`** clinical signs ([PMID:15265477](https://pubmed.ncbi.nlm.nih.gov/15265477/) vs. plasma GAG biomarker rise [PMID:21627533](https://pubmed.ncbi.nlm.nih.gov/21627533/)), subcutaneous/intravesical **`pentosan polysulfate`** ([PMID:18996037](https://pubmed.ncbi.nlm.nih.gov/18996037/), [PMID:26116618](https://pubmed.ncbi.nlm.nih.gov/26116618/)), and short-term acute **`amitriptyline`** ([PMID:12765630](https://pubmed.ncbi.nlm.nih.gov/12765630/), [PMID:12675297](https://pubmed.ncbi.nlm.nih.gov/12675297/)), while a separate longitudinal physiological urodynamic study in 5 healthy male cats without a placebo arm likewise found no consistent urethral pressure reduction with **`tamsulosin`** ([PMID:38381462](https://pubmed.ncbi.nlm.nih.gov/38381462/)) — anchoring clinical management on **Multimodal Environmental Modification (`MEMO`, [PMID:16616567](https://pubmed.ncbi.nlm.nih.gov/16616567/); [PMID:30736893](https://pubmed.ncbi.nlm.nih.gov/30736893/)) + wet-diet urinary dilution + opioid analgesia (`buprenorphine`)**.",
        "",
        "---",
        "",
        "## 2. Four-Species Neuro-Urothelial Target Genomics (`GRCh38` vs. `Fca126` vs. `Dog` vs. `Mouse`)",
        "",
        "| Gene (`Axis`) | Human RefSeq (`aa`) | Cat `Fca126` RefSeq (`aa`) | Dog RefSeq (`aa`) | Mouse RefSeq (`aa`) | Full Identity (Human vs Cat / Dog / Mouse) | Domain-Separated Cat Conservation | Key Residue Finding |",
        "| :--- | :--- | :--- | :--- | :--- | :---: | :--- | :--- |",
    ]

    for t in doc["comparative_target_genomics"]:
        op = t["ortholog_provenance"]
        fi = t["full_protein_identity_pct"]
        dom_s = "; ".join(f"`{k}` `{v['ratio_str']}`" for k, v in t["cat_conservation_by_domain"].items())
        subs = [s["substitution_in_cat"] for s in t["site_alignments"] if s["substitution_in_cat"]]
        sub_note = "100% conserved across all audited sites" if not subs else "Switch: " + ", ".join(subs)
        lines.append(
            f"| **`{t['gene']}`** (`{t['functional_axis']}`) | `{op['human']['accession']}` (`{op['human']['length_aa']}`) | "
            f"`{op['cat']['accession']}` (`{op['cat']['length_aa']}`) | "
            f"`{op['dog']['accession']}` (`{op['dog']['length_aa']}`) | "
            f"`{op['mouse']['accession']}` (`{op['mouse']['length_aa']}`) | "
            f"`{fi['human_vs_cat_fca126']:.2f}%` / `{fi['human_vs_dog']:.2f}%` / `{fi['human_vs_mouse']:.2f}%` | "
            f"{dom_s} | {sub_note} |"
        )

    lines.extend([
        "",
        "---",
        "",
        "## 3. Dated NCBI GEO Feline FIC / Urinary Bladder Omics Audit (`2026-12-20`)",
        "",
        "| Query ID | Submitted Search Expression | NCBI Error / Warning Flags | Records Returned |",
        "| :--- | :--- | :--- | ---: |",
    ])
    for q in geo["queries_executed"]:
        ew = f"errors=`{q['errorlist']}`, warnings=`{q['warninglist']}`"
        lines.append(f"| `{q['query_id']}` | `{q['term']}` | {ew} | `{q['total_gds_records_returned']}` |")

    lines.extend([
        "",
        f"**Conclusion:** {geo['conclusion']}",
        "",
        "---",
        "",
        "## 4. Non-Overlapping 6-Compound FIC Expansion (`175 -> 181` Unique Connectivity Graphs)",
        "",
        "| ID | Compound (`PubChem CID`) | Formula (`MW`) | Targets | Parent-Only Tier | Effective Tier (`Phase I Category`) | Tier-1 / Tier-2 | Key Feline ADME & Clinical Boundary |",
        "| :--- | :--- | :--- | :--- | :--- | :--- | :---: | :--- |",
    ])

    for c in ph["compounds"]:
        p0 = c["parent_only_prediction"]
        p1 = c["phase1_prometabolite_prediction"]
        tgts = ", ".join(f"`{x}`" for x in c["primary_targets"])
        lines.append(
            f"| `{c['id']}` | **{c['name']}** (`{c['pubchem_cid']}`) | `{c['formula']}` (`{c['mw']:.2f}`) | {tgts} | "
            f"`{p0['parent_risk_tier']}` | **`{p1['effective_risk_tier']}`** (`{p1['prometabolite_category']}`) | "
            f"`{p1['n_tier1_hidden_traps']}` / `{p1['n_tier2_oxidative_watches']}` | "
            f"{c['evidence_tiers']['curated_mechanistic_hypothesis']} |"
        )

    lines.extend([
        "",
        "### Four-Tier Evidence Separation Across the 6 Newly Added FIC Compounds",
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
        "## 5. Cross-Referenced Existing Corpus FIC / FLUTD Compounds (`15` Compounds; `0` Duplicate Rows Created)",
        "",
        "| Existing ID | Name (`Source Panel`) | Formula | FIC / FLUTD Role | Feline RCT, Post-Obstructive AKI & Toxicology Boundary |",
        "| :--- | :--- | :--- | :--- | :--- |",
    ])
    for xr in ph["cross_referenced_existing_corpus_compounds"]:
        lines.append(
            f"| `{xr['id']}` | **{xr['name']}** (`{xr['existing_source_panel']}`) | `{xr['formula']}` | "
            f"{xr['fic_role']} | {xr['clinical_and_feline_adme_summary']} |"
        )

    lines.extend([
        "",
        "---",
        "",
        "## 6. Macromolecular Polymer Boundary (Outside Fixed-MW Small-Molecule `parse_smiles()` Scope)",
        "",
        "| Agent | Chemical Form | Feline Status | Route-Specific Feline Clinical Trial Evidence |",
        "| :--- | :--- | :--- | :--- |",
    ])
    for pm in ph["macromolecular_polymer_boundaries"]:
        lines.append(
            f"| **{pm['name']}** (`{pm['id']}`) | {pm['chemical_form']} | **`{pm['feline_status']}`** | {pm['route_specific_feline_evidence']} |"
        )

    lines.extend([
        "",
        "---",
        "",
        "## 7. Verification & Reproducibility",
        "",
        "- Rebuild from cached NCBI RefSeq, GEO manifest, PubMed manifest, and PubChem records: `python -B scripts/feline_fic_neurogenic_triage.py --rebuild`",
        "- Standalone offline & cached two-tier verification: `python -B scripts/feline_fic_neurogenic_triage.py --selftest`",
        "",
    ])
    return "\n".join(lines)


_STRICT_FLOAT_TOKEN_RE = re.compile(r"^[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$")
_REQUIRED_FIC_PROSE_NUMERIC_FIELDS: dict[str, tuple[str, ...]] = {
    "n_acetylglucosamine": ("estimated_logP", "estimated_TPSA"),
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
    req = _REQUIRED_FIC_PROSE_NUMERIC_FIELDS.get(str(compound_rec.get("id", "")), ())
    if any(rf_name not in seen_fields for rf_name in req):
        return False
    return True


def _build_true_existing_source_panel_map() -> dict[str, str]:
    out = {c["id"]: c["source"] for c in build_161_compound_library()}
    if P1F_JSON.exists():
        for e in json.loads(P1F_JSON.read_text(encoding="utf-8"))["fhl_clinical_and_nutritional_pharmacology_triage"]["compounds"]:
            out[e["id"]] = "p1f_hepatic_lipidosis"
    if P1D_JSON.exists():
        for e in json.loads(P1D_JSON.read_text(encoding="utf-8"))["oscc_pharmacology_triage"]["compounds"]:
            out[e["id"]] = "p1d_oscc"
    return out


def _validate_offline_fic_integrity(doc: dict[str, Any], live_new: list[dict[str, Any]]) -> tuple[bool, dict[str, bool]]:
    stored_compounds = doc.get("fic_pharmacology_triage", {}).get("compounds", [])
    xrefs = doc.get("fic_pharmacology_triage", {}).get("cross_referenced_existing_corpus_compounds", [])
    true_panel_by_id = _build_true_existing_source_panel_map()
    rxn_hashes_ok = all(
        bool(re.fullmatch(r"[0-9a-f]{64}", sc.get("wl_graph_sha256", "")))
        and all(
            bool(re.fullmatch(r"[0-9a-f]{64}", rxn.get("metabolite_graph_wl_hash", "")))
            and "metabolite_wl_hash" not in rxn
            for rxn in (
                sc.get("phase1_prometabolite_prediction", {}).get("tier1_reactions", [])
                + sc.get("phase1_prometabolite_prediction", {}).get("tier2_reactions", [])
            )
        )
        for sc in stored_compounds
    )
    xref_panels_ok = (
        len(xrefs) == len(EXISTING_CORPUS_FIC_CROSSREFS)
        and [xr.get("id") for xr in xrefs] == [spec["id"] for spec in EXISTING_CORPUS_FIC_CROSSREFS]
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
        and rxn_hashes_ok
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
        len(t_list) == len(FIC_TARGET_SPECS)
        and (
            not PINNED_FIC_PROVENANCE_SHA256["comparative_target_genomics"]
            or _canonical_json_sha256(t_list) == PINNED_FIC_PROVENANCE_SHA256["comparative_target_genomics"]
        )
        and all(
            t["gene"] == spec["gene"]
            and len(t["site_alignments"]) == len(spec["sites"])
            and all(
                (
                    s["human_pos_1based"],
                    s["human_aa"],
                    s["structural_or_bw_coord"],
                    s["domain_category"],
                ) == (pos, exp_aa, struct_label, cat_tag)
                and s["conserved_in_cat"] == (s["human_aa"] == s["cat_aa"])
                for s, (pos, exp_aa, struct_label, cat_tag, _) in zip(t["site_alignments"], spec["sites"])
            )
            for t, spec in zip(t_list, FIC_TARGET_SPECS)
        )
    )
    geo = doc.get("geo_feline_fic_bladder_omics_audit", {})
    geo_q = geo.get("queries_executed", [])
    geo_ok = (
        (
            not PINNED_FIC_PROVENANCE_SHA256["geo_feline_fic_bladder_omics_audit"]
            or _canonical_json_sha256(geo) == PINNED_FIC_PROVENANCE_SHA256["geo_feline_fic_bladder_omics_audit"]
        )
        and geo.get("eligible_primary_feline_fic_or_bladder_rnaseq_series_n") == 0
        and len(geo_q) == 3
        and [q.get("total_gds_records_returned") for q in geo_q] == [0, 0, 5]
        and geo_q[0].get("errorlist") == {"phrasesnotfound": ["FLUTD"], "fieldsnotfound": []}
        and geo_q[0].get("warninglist") == {
            "phrasesignored": [],
            "quotedphrasesnotfound": ['"FLUTD"'],
            "outputmessages": [],
        }
        and geo_q[1].get("errorlist") == {}
        and geo_q[1].get("warninglist") == {}
        and geo_q[2].get("errorlist") == {}
        and geo_q[2].get("warninglist") == {}
        and len(geo.get("sensitivity_series_classifications", [])) == 3
        and all(
            s.get("eligibility", "").startswith("EXCLUDED")
            for s in geo.get("sensitivity_series_classifications", [])
        )
    )
    lit = doc.get("verified_literature_manifest", {})
    lit_ok = (
        (
            not PINNED_FIC_PROVENANCE_SHA256["verified_literature_manifest"]
            or _canonical_json_sha256(lit) == PINNED_FIC_PROVENANCE_SHA256["verified_literature_manifest"]
        )
        and len(lit) == 24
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


def selftest(json_path: Path, doc_path: Path, p1e_cache: Path) -> int:
    print("=== SELFTEST (feline_fic_neurogenic_triage.py) ===")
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
    check("3. All 7 canonical human targets, 28 4-species RefSeq provenance records & 63 domain-categorized positions verified",
          set(t_by_gene.keys()) == {"TRPV1", "P2RX3", "ADRA1A", "ADRA1D", "TACR1", "NR3C1", "SLC6A4"}
          and n_prov == 28 and n_sites == 63 and sha_ok,
          f"targets={len(t_by_gene)}, records={n_prov}, sites={n_sites}")

    trpv1_map = {s["human_pos_1based"]: (s["human_aa"], s["cat_aa"]) for s in t_by_gene["TRPV1"]["site_alignments"]}
    p2rx3_map = {s["human_pos_1based"]: (s["human_aa"], s["cat_aa"], s["domain_category"]) for s in t_by_gene["P2RX3"]["site_alignments"]}
    adra1d_map = {s["human_pos_1based"]: (s["human_aa"], s["cat_aa"]) for s in t_by_gene["ADRA1D"]["site_alignments"]}
    sert_map = {s["human_pos_1based"]: (s["human_aa"], s["cat_aa"], s["mouse_aa"]) for s in t_by_gene["SLC6A4"]["site_alignments"]}
    target_sites_exact_ok = len(doc["comparative_target_genomics"]) == len(FIC_TARGET_SPECS) and all(
        t["gene"] == spec["gene"]
        and len(t["site_alignments"]) == len(spec["sites"])
        and all(
            (
                s["human_pos_1based"],
                s["human_aa"],
                s["structural_or_bw_coord"],
                s["domain_category"],
            ) == (pos, exp_aa, struct_label, cat_tag)
            and s["conserved_in_cat"] == (s["human_aa"] == s["cat_aa"])
            for s, (pos, exp_aa, struct_label, cat_tag, _) in zip(t["site_alignments"], spec["sites"])
        )
        for t, spec in zip(doc["comparative_target_genomics"], FIC_TARGET_SPECS)
    )
    check("4. Complete site tuple parity & corrected coordinates: TRPV1 (L547M & E649), P2RX3 5YVE (V61 & N190), ADRA1D (+76 CWFPFF), SLC6A4 (I172)",
          target_sites_exact_ok
          and trpv1_map[547] == ("L", "M")
          and trpv1_map[649] == ("E", "E")
          and p2rx3_map[61] == ("V", "V", "allosteric_antagonist_cleft")
          and p2rx3_map[190] == ("N", "N", "allosteric_antagonist_cleft")
          and 60 not in p2rx3_map
          and 215 not in p2rx3_map
          and adra1d_map[361] == ("W", "W")
          and adra1d_map[364] == ("F", "F")
          and adra1d_map[365] == ("F", "F")
          and adra1d_map[384] == ("F", "F")
          and adra1d_map[388] == ("F", "F")
          and sert_map[172] == ("I", "I", "I"))

    engine = FelinePharmacologyEngine()
    live_new, live_non_overlap = _evaluate_6_new_fic_compounds(None, engine)
    by_cid = {c["id"]: c for c in live_new}
    stored_compounds = doc["fic_pharmacology_triage"]["compounds"]
    stored_vs_live_ok = len(stored_compounds) == len(live_new) and all(
        sc["id"] == lc["id"]
        and sc["pubchem_cid"] == lc["pubchem_cid"]
        and sc["formula"] == lc["formula"]
        and sc["inchikey"] == lc["inchikey"]
        and sc["connectivity_smiles"] == lc["connectivity_smiles"]
        and sc["isomeric_smiles"] == lc["isomeric_smiles"]
        and sc["wl_graph_sha256"] == lc["wl_graph_sha256"]
        and sc["parent_only_prediction"] == lc["parent_only_prediction"]
        and sc["phase1_prometabolite_prediction"] == lc["phase1_prometabolite_prediction"]
        for sc, lc in zip(stored_compounds, live_new)
    )
    check("5. Incremental zero-overlap (175 + 6 = 181), exact stored-vs-live compound parity & neutral dantrolene CID 6914273",
          len(live_new) == 6
          and stored_vs_live_ok
          and live_non_overlap["prior_total_n"] == 175
          and live_non_overlap["new_total_unique_corpus_n"] == 181
          and doc["fic_pharmacology_triage"]["non_overlap_audit"]["new_total_unique_corpus_n"] == 181
          and by_cid["dantrolene"]["pubchem_cid"] == 6914273
          and by_cid["dantrolene"]["formula"] == "C14H10N4O5")

    t1_vec = [c["phase1_prometabolite_prediction"]["n_tier1_hidden_traps"] for c in live_new]
    t2_vec = [c["phase1_prometabolite_prediction"]["n_tier2_oxidative_watches"] for c in live_new]
    stored_t1_vec = [c["phase1_prometabolite_prediction"]["n_tier1_hidden_traps"] for c in stored_compounds]
    stored_t2_vec = [c["phase1_prometabolite_prediction"]["n_tier2_oxidative_watches"] for c in stored_compounds]
    alf_hashes = {r["metabolite_graph_wl_hash"] for r in by_cid["alfuzosin"]["phase1_prometabolite_prediction"]["tier1_reactions"]}
    pbz_hashes = {r["metabolite_graph_wl_hash"] for r in by_cid["phenoxybenzamine"]["phase1_prometabolite_prediction"]["tier2_reactions"]}
    check("6. Exact Phase-I reaction vectors & distinct 64-hex regioisomer metabolite_graph_wl_hash digests (alfuzosin 2, phenoxybenzamine 3)",
          t1_vec == [2, 2, 0, 0, 0, 0]
          and t2_vec == [1, 0, 3, 0, 1, 0]
          and stored_t1_vec == t1_vec
          and stored_t2_vec == t2_vec
          and len(alf_hashes) == 2 and all(bool(re.fullmatch(r"[0-9a-f]{64}", h)) for h in alf_hashes)
          and len(pbz_hashes) == 3 and all(bool(re.fullmatch(r"[0-9a-f]{64}", h)) for h in pbz_hashes)
          and by_cid["tamsulosin"]["phase1_prometabolite_prediction"]["effective_risk_tier"] == "HIGH_RISK_PHASE1_PRODRUG_METABOLIC_TRAP"
          and by_cid["alfuzosin"]["phase1_prometabolite_prediction"]["effective_risk_tier"] == "HIGH_RISK_PHASE1_PRODRUG_METABOLIC_TRAP")

    xref_ids = [x["id"] for x in doc["fic_pharmacology_triage"]["cross_referenced_existing_corpus_compounds"]]
    poly_ids = [p["id"] for p in doc["fic_pharmacology_triage"]["macromolecular_polymer_boundaries"]]
    check("7. All 15 existing FIC compounds cross-referenced (0 duplication) & pentosan polysulfate polymer bounded",
          len(xref_ids) == 15
          and len(set(xref_ids)) == 15
          and len(set(xref_ids) & set(by_cid.keys())) == 0
          and poly_ids == ["pentosan_polysulfate"])

    full_valid, vflags = _validate_offline_fic_integrity(doc, live_new)
    lit_keys = set(doc.get("verified_literature_manifest", {}).keys())
    cited_md_pmids = set(re.findall(r"PMID:(\d+)", doc_path.read_text(encoding="utf-8")))
    cited_json_pmids = set(re.findall(r"PMID:(\d+)", json_path.read_text(encoding="utf-8")))
    bad_pmids = {"35506253", "15135355", "21672189", "8827802", "21143305", "12675296", "12675295", "16611212"}
    # Execute _validate_offline_fic_integrity against 8 corrupted copies (including non-empty wrong title, mouse residue, 64-zero SHA, & eligible GEO flip)
    pins_populated = all(len(v) == 64 for v in PINNED_FIC_PROVENANCE_SHA256.values())
    mut_res = json.loads(json.dumps(doc))
    mut_res["comparative_target_genomics"][0]["site_alignments"][0]["human_aa"] = "A"
    mut_mouse = json.loads(json.dumps(doc))
    mut_mouse["comparative_target_genomics"][0]["site_alignments"][0]["mouse_aa"] = "W"
    mut_sha = json.loads(json.dumps(doc))
    mut_sha["comparative_target_genomics"][0]["ortholog_provenance"]["cat"]["sequence_sha256"] = "0" * 64
    mut_rxn = json.loads(json.dumps(doc))
    mut_rxn["fic_pharmacology_triage"]["compounds"][0]["phase1_prometabolite_prediction"]["n_tier1_hidden_traps"] = 99
    mut_lit_empty = json.loads(json.dumps(doc))
    first_pmid = next(iter(mut_lit_empty["verified_literature_manifest"]))
    mut_lit_empty["verified_literature_manifest"][first_pmid]["title"] = "   "
    mut_lit_bogus = json.loads(json.dumps(doc))
    mut_lit_bogus["verified_literature_manifest"][first_pmid]["title"] = "Corrupted non-empty fabricated title."
    mut_geo_warn = json.loads(json.dumps(doc))
    mut_geo_warn["geo_feline_fic_bladder_omics_audit"]["queries_executed"][0]["warninglist"] = {"quotedphrasesnotfound": []}
    mut_geo_elig = json.loads(json.dumps(doc))
    mut_geo_elig["geo_feline_fic_bladder_omics_audit"]["sensitivity_series_classifications"][0]["eligibility"] = "ELIGIBLE"
    mut_num_sci = json.loads(json.dumps(doc))
    mut_num_sci["fic_pharmacology_triage"]["compounds"][5]["evidence_tiers"]["native_classifier_and_prometabolite_prediction"] = (
        mut_num_sci["fic_pharmacology_triage"]["compounds"][5]["evidence_tiers"]["native_classifier_and_prometabolite_prediction"]
        .replace("-2.488", "-2.488e2")
    )
    mut_num_na = json.loads(json.dumps(doc))
    mut_num_na["fic_pharmacology_triage"]["compounds"][5]["evidence_tiers"]["native_classifier_and_prometabolite_prediction"] = (
        mut_num_na["fic_pharmacology_triage"]["compounds"][5]["evidence_tiers"]["native_classifier_and_prometabolite_prediction"]
        .replace("-2.488", "N/A")
    )
    mut_xref_coord = json.loads(json.dumps(doc))
    mut_xref_coord["fic_pharmacology_triage"]["cross_referenced_existing_corpus_compounds"][0]["existing_source_panel"] = "v0_ground_truth"
    mut_xref_coord["fic_pharmacology_triage"]["cross_referenced_existing_corpus_compounds"][0]["clinical_and_feline_adme_summary"] = (
        "Already in v0_ground_truth. Coordinated two-field panel corruption."
    )
    neg_all_rejected = pins_populated and all(
        not _validate_offline_fic_integrity(m_doc, live_new)[0]
        for m_doc in (
            mut_res, mut_mouse, mut_sha, mut_rxn, mut_lit_empty, mut_lit_bogus,
            mut_geo_warn, mut_geo_elig, mut_num_sci, mut_num_na, mut_xref_coord,
        )
    )
    check("8. Pinned SHA-256 provenance, GEO errorlist/warninglist (0/0/5), 24-PMID manifest & 11/11 negative corruption probes rejected",
          full_valid
          and pins_populated
          and cited_md_pmids.issubset(lit_keys)
          and cited_json_pmids.issubset(lit_keys)
          and "7600909" in lit_keys
          and len((cited_md_pmids | cited_json_pmids) & bad_pmids) == 0
          and neg_all_rejected,
          f"cited_pmids={len(cited_md_pmids | cited_json_pmids)}, manifest={len(lit_keys)}, flags={vflags}")

    if (p1e_cache / "fic_orthologs_4species.json").exists():
        rebuilt = build_fic_artifact(p1e_cache)
        rebuilt_bytes = (json.dumps(rebuilt, indent=2) + "\n").encode("utf-8")
        check("9. Cached full rebuild reproduces `data/feline-fic-triage.json` byte-for-byte",
              json_path.read_bytes() == rebuilt_bytes,
              f"bytes={len(rebuilt_bytes)}")

    total = passed + failed
    print(f"\nSELFTEST {'PASSED' if failed == 0 else 'FAILED'} ({passed}/{total})")
    return 0 if failed == 0 else 1


def main() -> int:
    ap = argparse.ArgumentParser(description="Project 1e — Feline FIC/FLUTD Neuro-Urothelial Genomics & Pharmacology Triage")
    ap.add_argument("--rebuild", action="store_true", help="Rebuild JSON and Markdown from cached NCBI/GEO/PubMed/PubChem files")
    ap.add_argument("--selftest", action="store_true", help="Run standalone offline + cached verification suite")
    ap.add_argument("--p1e-cache", type=Path, default=DEFAULT_P1E_CACHE)
    ap.add_argument("--out-json", type=Path, default=DEFAULT_OUT_JSON)
    ap.add_argument("--out-doc", type=Path, default=DEFAULT_OUT_DOC)
    args = ap.parse_args()

    if args.rebuild or (not args.selftest):
        artifact = build_fic_artifact(args.p1e_cache)
        json_bytes = (json.dumps(artifact, indent=2) + "\n").encode("utf-8")
        md_bytes = render_markdown(artifact).encode("utf-8")
        args.out_json.write_bytes(json_bytes)
        args.out_doc.write_bytes(md_bytes)
        print(f"[OK] Wrote {args.out_json} ({len(json_bytes):,} bytes, LF)")
        print(f"[OK] Wrote {args.out_doc} ({len(md_bytes):,} bytes, LF)")

    if args.selftest or args.rebuild:
        return selftest(args.out_json, args.out_doc, args.p1e_cache)
    return 0


if __name__ == "__main__":
    sys.exit(main())
