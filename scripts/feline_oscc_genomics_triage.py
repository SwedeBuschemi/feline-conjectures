#!/usr/bin/env python3
"""
Project 1d — Feline Oral Squamous Cell Carcinoma (OSCC) Comparative Target Genomics,
Primary Clinical Tumor Transcriptomics (GSE287276 & GSE277930), and Species-Aware
Oncology Pharmacology Triage.

Altruistic Feline Health Care & Animal Welfare Purpose Context
--------------------------------------------------------------
Feline Conjectures (a creation of the NioLiv project — Swedish "nio liv", "nine lives")
is an open, non-commercial veterinary clinical pharmacology and comparative oncology
synthesis resource for domestic cats (Felis catus). Oral squamous cell carcinoma (OSCC)
accounts for ~60-70% of malignant oral tumors in domestic cats with <10% 1-year survival
and severe unmet palliative and therapeutic need.

Core scientific components
--------------------------
1. 4-Species NCBI RefSeq Ortholog & Pocket/Epitope Audit (28 protein records across
   Human GRCh38, Domestic Cat F.catus_Fca126_mat1.0, Dog, and Mouse; global BLOSUM62
   alignment, gap open -10.0, gap extend -0.5):
     - TP53 (NP_000537.3, 393 aa -> Fca126 NP_001009294.1, 386 aa): 11/11 conserved
       across Zn-coordinating tetrad (C176, H179, C238, C242) and comparative human
       cancer hotspot positions (R175, Y220, G245, R248, R249, R273, R282). Cites
       gene-level feline OSCC TP53 somatic sequencing (PMC10229771) without extrapolating
       human codon frequencies, and explicitly excludes retracted PMID:30998743
       (retracted in PMID:42044066).
     - Intracellular Small-Molecule Kinase & COX-2 Pockets (56/56 = 100.0% conserved in
       Fca126 cat): EGFR kinase (18/18 incl. T790 gatekeeper & C797 covalent anchor),
       ERBB2 kinase (13/13 incl. T798 & C805), PTGS2/COX-2 active site & coxib side
       pocket (7/7: H75 [ovine H90], R106 [R120], Y341 [Y355], Y371 [Y385], R499 [R513],
       V509 [V523], S516 [S530]), KDR/VEGFR2 kinase (8/8), and PDGFRB kinase (10/10
       incl. D826 HRD & true D844-F845-G846 DFG motif).
     - Extracellular Biologic / mAb Surface Divergence: EGFR Domain III 1YY9 cetuximab
       epitope is 6/8 (75.0%) conserved in cat due to K467Q (mature K443Q) and S492N
       (mature S468N; human S492R abolishes cetuximab binding, PMID:22270724); CD274
       (PD-L1) 4ZQK PD-1 contact surface is 9/11 (81.8%) conserved in cat (R113C, M115L;
       73.54% full-length identity).
2. Dated NCBI GEO Feline OSCC Transcriptomics Audit & Primary Clinical Tumor Baseline
   Quantification (retrieved 2026-12-20):
     - Broad query returns 27 records (4 GSE series + 23 GSM sample records), identifying
       two eligible primary feline OSCC RNA-seq cohorts and excluding two non-OSCC/non-RNA
       series (GSE149881 FCGS gingivostomatitis; GSE157436 multispecies DNA methylation):
         * GSE287276 (PRJNA1212010, PMC12404672): 38 primary clinical feline oral tumor
           biopsies from 19 paired cats (19 Day-1 pretreatment + 19 Day-8 biopsies; raw
           counts on Felis_catus_9.0). All 7 OSCC molecular targets are detected (>=10
           counts) in 19/19 (100%) Day-1 pretreatment tumors, led among RTKs by PDGFRB
           (median 74.94 TPM) and ERBB2 (58.12 TPM), followed by EGFR (20.30 TPM) and
           KDR (16.26 TPM, paired with VEGFA 128.46 TPM), alongside intratumoral efflux
           transporters ABCB1 (19/19) and ABCG2 (19/19). Explicitly framed as baseline
           pretreatment presence (no matched healthy oral mucosa control cohort).
         * GSE277930: 6 tongue OSCC RNA-seq libraries from n = 1 biological feline
           subject (3 Vehicle vs 3 SP2577 replicates; descriptive n = 1 corroboration).
3. Strictly Non-Overlapping 6-Compound OSCC Small-Molecule Expansion (169 -> 175 total
   corpus compounds) + 12 Cross-Referenced Existing Corpus OSCC Drugs + 2 Inorganic
   Platinum Clinical Boundaries, structured across four separated evidence tiers.

Usage:
    python -B scripts/feline_oscc_genomics_triage.py --rebuild
    python -B scripts/feline_oscc_genomics_triage.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import statistics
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
DEFAULT_P1D_CACHE = BASE / "cache" / "ncbi_p1d"
DEFAULT_LIVER_CACHE = BASE / "cache" / "ncbi_liver_hcm"
DEFAULT_OUT_JSON = BASE / "data" / "feline-oscc-triage.json"
DEFAULT_OUT_DOC = BASE / "docs" / "project1d-feline-oscc.md"
P1F_JSON = BASE / "data" / "feline-carnivore-metabolism-atlas.json"

SCHEMA_VERSION = "1.3.0-p1d.3"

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
    "policy": (
        "ML ensemble probabilities (ml_all_prob, ml_glucuronidation_prob) are verified byte-identical across "
        "scikit-learn 1.7.2 and 1.8.0; migrations to scikit-learn >= 1.9 alter solver/tree internals and must "
        "be executed as explicit versioned scientific updates."
    ),
}

# Explicitly excluded retracted feline TP53 literature record (P0.7 quality gate)
EXCLUDED_RETRACTED_LITERATURE: list[dict[str, str]] = [
    {
        "retracted_pmid": "30998743",
        "retraction_notice_pmid": "42044066",
        "topic": "Retracted feline oral squamous cell carcinoma p53 report",
        "policy": "Strictly excluded from all target-genomics and somatic-mutation evidence syntheses in Project 1d.",
    }
]

# Pre-registered 7 OSCC molecular targets with verified 1-based canonical human precursor coordinates
# and dual literature/mature coordinate annotations where applicable (EGFR -24 signal peptide;
# PTGS2 ovine COX-1 -15 at His75 / -14 at Arg106..Ser516; TP53 feline -8/-7; PDGFRB HRD vs DFG).
OSCC_TARGET_SPECS: list[dict[str, Any]] = [
    {
        "gene": "TP53",
        "protein_name": "Cellular tumor antigen p53",
        "pinned_human_accession": "NP_000537.3",
        "pinned_human_length": 393,
        "structural_class": "intracellular_dna_binding_domain",
        "therapeutic_context": "Core OSCC tumor suppressor (Zn-coordinating DNA-binding domain & comparative cancer mutation hotspots; PMC10229771)",
        "coordinate_convention_note": (
            "Human 1-based canonical isoform a (NP_000537.3, 393 aa). Feline NP_001009294.1 (386 aa) aligns at "
            "-8 aa across residues 175-179 (feline R167, C168, H171) and -7 aa across residues 220-282 "
            "(feline Y213, C231, C235, G238, R241, R242, R266, R275) due to N-terminal length differences and a "
            "1-residue gap between human H179 and Y220. Gene-level feline OSCC TP53 somatic alterations are "
            "supported by targeted sequencing (PMC10229771); human codon hotspot frequencies are NOT asserted as "
            "feline-proven frequencies, and retracted PMID:30998743 (PMID:42044066) is excluded."
        ),
        "sites": [
            (175, "R", "R175", "structural_hotspot", "Comparative cancer hotspot Arg175 (L2 loop adjacent to Zn finger)"),
            (176, "C", "C176", "zn_coordination", "Zn2+-coordinating tetrad Cys176 (site 1)"),
            (179, "H", "H179", "zn_coordination", "Zn2+-coordinating tetrad His179 (site 2)"),
            (220, "Y", "Y220", "structural_hotspot", "Comparative cancer pocket hotspot Tyr220 (beta-sandwich crevice)"),
            (238, "C", "C238", "zn_coordination", "Zn2+-coordinating tetrad Cys238 (site 3)"),
            (242, "C", "C242", "zn_coordination", "Zn2+-coordinating tetrad Cys242 (site 4)"),
            (245, "G", "G245", "structural_hotspot", "Comparative cancer L3-loop hotspot Gly245"),
            (248, "R", "R248", "dna_minor_groove_contact", "Direct minor-groove DNA contact Arg248"),
            (249, "R", "R249", "structural_hotspot", "Comparative L3-loop stabilizing Arg249"),
            (273, "R", "R273", "dna_backbone_contact", "Direct DNA phosphate-backbone contact Arg273"),
            (282, "R", "R282", "structural_hotspot", "H2-helix packing hotspot Arg282"),
        ],
    },
    {
        "gene": "EGFR",
        "protein_name": "Epidermal growth factor receptor",
        "pinned_human_accession": "NP_005219.2",
        "pinned_human_length": 1210,
        "structural_class": "dual_intracellular_kinase_and_ectodomain_epitope",
        "therapeutic_context": (
            "Primary OSCC driver RTK: intracellular ATP/TKI pocket (gefitinib, erlotinib, afatinib, lapatinib) "
            "vs extracellular Domain III 1YY9 cetuximab Fab epitope"
        ),
        "coordinate_convention_note": (
            "Human 1-based canonical 1210-aa precursor (NP_005219.2; 24-aa N-terminal signal peptide). "
            "Small-molecule TKI literature universally uses 1210-aa precursor numbering (T790, C797, L858), "
            "whereas the PDB 1YY9 cetuximab crystal structure uses mature (-24 aa) ectodomain numbering "
            "(mature Q384..N469 = precursor Q408..N493). Both coordinate systems are stored explicitly."
        ),
        "sites": [
            # Extracellular Domain III 1YY9 cetuximab contact epitope (8 sites; precursor - 24 = mature 1YY9)
            (408, "Q", "mature_1YY9:Q384", "ectodomain_cetuximab_1YY9", "Domain III cetuximab Fab contact Gln408 (mature Gln384)"),
            (432, "Q", "mature_1YY9:Q408", "ectodomain_cetuximab_1YY9", "Domain III cetuximab Fab H-bond Gln432 (mature Gln408)"),
            (433, "H", "mature_1YY9:H409", "ectodomain_cetuximab_1YY9", "Domain III cetuximab Fab contact His433 (mature His409)"),
            (467, "K", "mature_1YY9:K443", "ectodomain_cetuximab_1YY9", "Domain III cetuximab salt-bridge/H-bond Lys467 (mature Lys443 -> feline Gln467)"),
            (489, "K", "mature_1YY9:K465", "ectodomain_cetuximab_1YY9", "Domain III cetuximab CDR contact Lys489 (mature Lys465)"),
            (491, "I", "mature_1YY9:I467", "ectodomain_cetuximab_1YY9", "Domain III cetuximab hydrophobic contact Ile491 (mature Ile467)"),
            (492, "S", "mature_1YY9:S468", "ectodomain_cetuximab_1YY9", "Domain III cetuximab resistance gate Ser492 (mature Ser468 -> feline Asn492; human S492R blocks cetuximab [PMID:22270724], feline S492N binding unverified)"),
            (493, "N", "mature_1YY9:N469", "ectodomain_cetuximab_1YY9", "Domain III cetuximab H-bond Asn493 (mature Asn469)"),
            # Intracellular tyrosine kinase ATP / TKI pocket (18 sites)
            (718, "L", "L718", "intracellular_small_molecule_pocket", "P-loop hydrophobic TKI ceiling Leu718"),
            (726, "V", "V726", "intracellular_small_molecule_pocket", "Beta-2 strand ATP/quinazoline contact Val726"),
            (743, "A", "A743", "intracellular_small_molecule_pocket", "VAIK motif hydrophobic ceiling Ala743"),
            (745, "K", "K745", "intracellular_small_molecule_pocket", "Catalytic beta-3 ATP-anchoring Lys745"),
            (790, "T", "T790", "intracellular_small_molecule_pocket", "Gatekeeper Thr790 (reversible TKI specificity gate)"),
            (791, "Q", "Q791", "intracellular_small_molecule_pocket", "Hinge N-anchor Gln791"),
            (792, "L", "L792", "intracellular_small_molecule_pocket", "Hinge central Leu792"),
            (793, "M", "M793", "intracellular_small_molecule_pocket", "Hinge quinazoline N1 H-bond donor Met793"),
            (794, "P", "P794", "intracellular_small_molecule_pocket", "Post-hinge linker Pro794"),
            (795, "F", "F795", "intracellular_small_molecule_pocket", "Solvent-front Phe795"),
            (796, "G", "G796", "intracellular_small_molecule_pocket", "Solvent-front turn Gly796"),
            (797, "C", "C797", "intracellular_small_molecule_pocket", "Covalent acrylamido Michael-acceptor anchor Cys797 (afatinib)"),
            (841, "R", "R841", "intracellular_small_molecule_pocket", "Catalytic-loop HRD+4 Arg841"),
            (844, "L", "L844", "intracellular_small_molecule_pocket", "C-lobe ATP floor Leu844"),
            (854, "T", "T854", "intracellular_small_molecule_pocket", "Pre-DFG TKI contact Thr854"),
            (855, "D", "D855", "intracellular_small_molecule_pocket", "DFG Mg2+-coordinating Asp855"),
            (856, "F", "F856", "intracellular_small_molecule_pocket", "DFG spine Phe856"),
            (857, "G", "G857", "intracellular_small_molecule_pocket", "DFG hinge Gly857"),
        ],
    },
    {
        "gene": "ERBB2",
        "protein_name": "Receptor tyrosine-protein kinase erbB-2 (HER2)",
        "pinned_human_accession": "NP_004439.2",
        "pinned_human_length": 1255,
        "structural_class": "intracellular_small_molecule_pocket",
        "therapeutic_context": "ErbB heterodimer partner targeted by dual/pan-ErbB TKIs lapatinib and afatinib",
        "coordinate_convention_note": "Human 1-based canonical isoform a precursor (NP_004439.2, 1255 aa).",
        "sites": [
            (726, "L", "L726", "intracellular_small_molecule_pocket", "P-loop hydrophobic ceiling Leu726"),
            (734, "V", "V734", "intracellular_small_molecule_pocket", "Beta-2 ATP/TKI contact Val734"),
            (751, "A", "A751", "intracellular_small_molecule_pocket", "VAIK pocket ceiling Ala751"),
            (753, "K", "K753", "intracellular_small_molecule_pocket", "Catalytic ATP-anchoring Lys753"),
            (798, "T", "T798", "intracellular_small_molecule_pocket", "Gatekeeper Thr798"),
            (799, "Q", "Q799", "intracellular_small_molecule_pocket", "Hinge Gln799"),
            (800, "L", "L800", "intracellular_small_molecule_pocket", "Hinge Leu800"),
            (801, "M", "M801", "intracellular_small_molecule_pocket", "Hinge quinazoline H-bond donor Met801"),
            (805, "C", "C805", "intracellular_small_molecule_pocket", "Covalent irreversible pan-ErbB TKI nucleophile Cys805 (afatinib)"),
            (862, "T", "T862", "intracellular_small_molecule_pocket", "Pre-DFG pocket Thr862"),
            (863, "D", "D863", "intracellular_small_molecule_pocket", "DFG Mg2+-binding Asp863"),
            (864, "F", "F864", "intracellular_small_molecule_pocket", "DFG Phe864"),
            (865, "G", "G865", "intracellular_small_molecule_pocket", "DFG Gly865"),
        ],
    },
    {
        "gene": "PTGS2",
        "protein_name": "Prostaglandin G/H synthase 2 (COX-2)",
        "pinned_human_accession": "NP_000954.1",
        "pinned_human_length": 604,
        "structural_class": "intracellular_small_molecule_pocket",
        "therapeutic_context": "Palliative feline OSCC NSAID/coxib target (piroxicam, meloxicam, robenacoxib)",
        "coordinate_convention_note": (
            "Human 1-based canonical 604-aa precursor (NP_000954.1). Classical structural COX literature uses "
            "ovine COX-1 numbering, which shifts by +15 at human His75 (ovine His90) due to an N-terminal gap "
            "and by +14 across human Arg106..Ser516 (ovine Arg120, Tyr355, Tyr385, Arg513, Val523, Ser530). "
            "All 4 species (human, Fca126 cat, dog, mouse) have identical 604-aa precursor coordinates."
        ),
        "sites": [
            (75, "H", "ovine_COX1_lit:H90", "intracellular_small_molecule_pocket", "Coxib selectivity side-pocket entrance His75 (classical COX-1 numbering His90)"),
            (106, "R", "ovine_COX1_lit:R120", "intracellular_small_molecule_pocket", "Substrate/acidic-NSAID carboxylate gate Arg106 (classical Arg120)"),
            (341, "Y", "ovine_COX1_lit:Y355", "intracellular_small_molecule_pocket", "Channel constriction H-bond gate Tyr341 (classical Tyr355)"),
            (371, "Y", "ovine_COX1_lit:Y385", "intracellular_small_molecule_pocket", "Catalytic radical-transfer Tyr371 (classical Tyr385)"),
            (499, "R", "ovine_COX1_lit:R513", "intracellular_small_molecule_pocket", "Coxib sulfonamide/sulfone side-pocket H-bond Arg499 (classical Arg513)"),
            (509, "V", "ovine_COX1_lit:V523", "intracellular_small_molecule_pocket", "Critical COX-2 side-pocket steric gate Val509 (classical Val523; Ile in COX-1)"),
            (516, "S", "ovine_COX1_lit:S530", "intracellular_small_molecule_pocket", "Active-site channel Ser516 (classical aspirin-acetylation site Ser530)"),
        ],
    },
    {
        "gene": "KDR",
        "protein_name": "Vascular endothelial growth factor receptor 2 (VEGFR2)",
        "pinned_human_accession": "NP_002244.1",
        "pinned_human_length": 1356,
        "structural_class": "intracellular_small_molecule_pocket",
        "therapeutic_context": "Angiogenic RTK targeted by veterinary toceranib (Palladia) and human sorafenib",
        "coordinate_convention_note": "Human 1-based canonical 1356-aa precursor (NP_002244.1); feline XP_011280181.3 is also 1356 aa with identical pocket coordinates.",
        "sites": [
            (868, "K", "K868", "intracellular_small_molecule_pocket", "Catalytic beta-3 ATP-binding Lys868"),
            (885, "E", "E885", "intracellular_small_molecule_pocket", "Alpha-C helix salt-bridge/urea-TKI H-bond Glu885 (sorafenib)"),
            (916, "V", "V916", "intracellular_small_molecule_pocket", "Gatekeeper Val916"),
            (919, "C", "C919", "intracellular_small_molecule_pocket", "Hinge H-bond anchor Cys919 (toceranib / sorafenib)"),
            (1028, "D", "D1028", "intracellular_small_molecule_pocket", "Catalytic-loop HRD Asp1028"),
            (1046, "D", "D1046", "intracellular_small_molecule_pocket", "DFG Mg2+-binding Asp1046 (DFG-out pocket for sorafenib)"),
            (1047, "F", "F1047", "intracellular_small_molecule_pocket", "DFG Phe1047"),
            (1048, "G", "G1048", "intracellular_small_molecule_pocket", "DFG Gly1048"),
        ],
    },
    {
        "gene": "PDGFRB",
        "protein_name": "Platelet-derived growth factor receptor beta",
        "pinned_human_accession": "NP_002600.1",
        "pinned_human_length": 1106,
        "structural_class": "intracellular_small_molecule_pocket",
        "therapeutic_context": "Desmoplastic stromal/tumor RTK targeted by toceranib (Palladia), masitinib, imatinib, and sorafenib",
        "coordinate_convention_note": (
            "Human 1-based canonical 1106-aa precursor (NP_002600.1). Asp826 is the HRD catalytic-loop aspartate "
            "(HRDLAARN), whereas the true DFG magnesium-binding motif is Asp844-Phe845-Gly846. Feline XP_011284405.3 "
            "(1096 aa) shifts by -6 aa across the kinase domain (feline K628..D838-F839-G840)."
        ),
        "sites": [
            (634, "K", "K634", "intracellular_small_molecule_pocket", "Catalytic beta-3 ATP-binding Lys634"),
            (651, "E", "E651", "intracellular_small_molecule_pocket", "Alpha-C helix salt-bridge Glu651"),
            (681, "T", "T681", "intracellular_small_molecule_pocket", "Gatekeeper Thr681"),
            (682, "E", "E682", "intracellular_small_molecule_pocket", "Hinge N-anchor Glu682"),
            (683, "Y", "Y683", "intracellular_small_molecule_pocket", "Hinge central Tyr683"),
            (684, "C", "C684", "intracellular_small_molecule_pocket", "Hinge H-bond backbone Cys684"),
            (826, "D", "HRD:D826", "intracellular_small_molecule_pocket", "Catalytic-loop HRD motif Asp826"),
            (844, "D", "DFG:D844", "intracellular_small_molecule_pocket", "True DFG motif Mg2+-binding Asp844"),
            (845, "F", "DFG:F845", "intracellular_small_molecule_pocket", "True DFG motif Phe845"),
            (846, "G", "DFG:G846", "intracellular_small_molecule_pocket", "True DFG motif Gly846"),
        ],
    },
    {
        "gene": "CD274",
        "protein_name": "Programmed cell death 1 ligand 1 (PD-L1)",
        "pinned_human_accession": "NP_054862.1",
        "pinned_human_length": 290,
        "structural_class": "ectodomain_pd1_4ZQK_surface",
        "therapeutic_context": "Immune checkpoint IgV ectodomain (PDB 4ZQK endogenous PD-1 interaction face; felinized vs human anti-PD-L1 mAb context)",
        "coordinate_convention_note": (
            "Human 1-based canonical 290-aa isoform a precursor (NP_054862.1); all 11 listed residues lie within "
            "3.9 A of human PD-1 in PDB 4ZQK. Distinguishes endogenous PD-1 interface conservation (9/11; feline "
            "R113C & M115L) from therapeutic mAb epitope conservation (e.g., atezolizumab/avelumab/durvalumab "
            "bind broader IgV loops across a 73.54%-identical ectodomain and carry feline anti-human antibody "
            "[FAHA] immunogenicity risk unless felinized and empirically validated)."
        ),
        "sites": [
            (54, "I", "4ZQK:I54", "ectodomain_pd1_4ZQK_surface", "IgV C-strand hydrophobic contact Ile54"),
            (56, "Y", "4ZQK:Y56", "ectodomain_pd1_4ZQK_surface", "IgV C-strand central aromatic anchor Tyr56"),
            (58, "E", "4ZQK:E58", "ectodomain_pd1_4ZQK_surface", "IgV C-strand polar contact Glu58"),
            (66, "Q", "4ZQK:Q66", "ectodomain_pd1_4ZQK_surface", "IgV C'-strand H-bond Gln66"),
            (113, "R", "4ZQK:R113", "ectodomain_pd1_4ZQK_surface", "IgV F-strand cationic contact Arg113 (-> Cys113 in cat/dog/mouse)"),
            (115, "M", "4ZQK:M115", "ectodomain_pd1_4ZQK_surface", "IgV F-strand central hydrophobic Met115 (-> Leu115 in cat/dog)"),
            (121, "A", "4ZQK:A121", "ectodomain_pd1_4ZQK_surface", "IgV G-strand core pocket Ala121"),
            (122, "D", "4ZQK:D122", "ectodomain_pd1_4ZQK_surface", "IgV G-strand H-bond Asp122"),
            (123, "Y", "4ZQK:Y123", "ectodomain_pd1_4ZQK_surface", "IgV G-strand aromatic anchor Tyr123"),
            (124, "K", "4ZQK:K124", "ectodomain_pd1_4ZQK_surface", "IgV G-strand polar contact Lys124"),
            (125, "R", "4ZQK:R125", "ectodomain_pd1_4ZQK_surface", "IgV G-strand PD-1 interface contact Arg125 (backbone contact in 4ZQK; terminal guanidinium atoms unresolved beyond CD)"),
        ],
    },
]

# Pre-registered gene panel for descriptive baseline quantification in GSE287276 (n=19 primary feline oral tumors)
# and GSE277930 (n=1 cat tongue OSCC). Verified against Ensembl Felis_catus_9.0.104 GTF & Entrez Gene.
OSCC_TRANSCRIPTOMIC_PANEL: list[tuple[str, str, str, str]] = [
    # (role_group, symbol, ensfcag_id, functional_role)
    ("1_OSCC_Core_Target", "TP53", "ENSFCAG00000009623", "Tumor suppressor p53 (DNA-binding checkpoint)"),
    ("1_OSCC_Core_Target", "EGFR", "ENSFCAG00000015468", "Epidermal growth factor receptor (gefitinib/erlotinib/afatinib/lapatinib target)"),
    ("1_OSCC_Core_Target", "ERBB2", "ENSFCAG00000009903", "ErbB2 / HER2 receptor tyrosine kinase (afatinib/lapatinib heterodimer target)"),
    ("1_OSCC_Core_Target", "PTGS2", "ENSFCAG00000023081", "Inducible COX-2 (piroxicam/meloxicam/robenacoxib target)"),
    ("1_OSCC_Core_Target", "KDR", "ENSFCAG00000009679", "VEGFR2 angiogenic RTK (toceranib/sorafenib target)"),
    ("1_OSCC_Core_Target", "PDGFRB", "ENSFCAG00000003634", "PDGFR-beta stromal/pericyte & tumor RTK (toceranib/masitinib/imatinib/sorafenib target)"),
    ("1_OSCC_Core_Target", "CD274", "ENSFCAG00000009047", "PD-L1 immune checkpoint ligand"),
    ("2_Companion_OSCC_Pathway", "STAT3", "ENSFCAG00000002154", "Oncogenic transcription factor STAT3 (clinical trial target of CS3D decoy in GSE287276, PMC12404672)"),
    ("2_Companion_OSCC_Pathway", "KDM1A", "ENSFCAG00000013801", "Lysine-specific demethylase 1 / LSD1 (target of SP2577 in GSE277930)"),
    ("2_Companion_OSCC_Pathway", "PTGS1", "ENSFCAG00000011194", "Constitutive COX-1 (gastrointestinal/renal selectivity comparator vs PTGS2)"),
    ("2_Companion_OSCC_Pathway", "VEGFA", "ENSFCAG00000026462", "Vascular endothelial growth factor A (endogenous KDR ligand)"),
    ("2_Companion_OSCC_Pathway", "PDCD1", "ENSFCAG00000014287", "Infiltrating T-cell PD-1 receptor (endogenous CD274 partner)"),
    ("3_Intratumoral_ADME_Efflux", "TYMS", "ENSFCAG00000009230", "Thymidylate synthase (5-FU pharmacodynamic target; systemic 5-FU remains strictly contraindicated in cats)"),
    ("3_Intratumoral_ADME_Efflux", "DPYD", "ENSFCAG00000039421", "Dihydropyrimidine dehydrogenase (rate-limiting pyrimidine catabolism step 1)"),
    ("3_Intratumoral_ADME_Efflux", "DPYS", "ENSFCAG00000008985", "Dihydropyrimidinase (pyrimidine catabolism step 2)"),
    ("3_Intratumoral_ADME_Efflux", "UPB1", "ENSFCAG00000001510", "Beta-ureidopropionase (pyrimidine catabolism step 3; near-absent intratumorally)"),
    ("3_Intratumoral_ADME_Efflux", "UGT1A1", "ENSFCAG00000009700", "Retained feline UGT1A1 locus (bilirubin/bulky-phenol glucuronidation; UGT1A6 is pseudogenized)"),
    ("3_Intratumoral_ADME_Efflux", "ABCB1", "ENSFCAG00000027959", "P-glycoprotein / MDR1 efflux pump (exports gefitinib, erlotinib, afatinib, lapatinib, sorafenib)"),
    ("3_Intratumoral_ADME_Efflux", "ABCG2", "ENSFCAG00000002841", "BCRP multidrug efflux pump (exports quinazoline EGFR TKIs & mitoxantrone)"),
    ("3_Intratumoral_ADME_Efflux", "CYP1B1", "ENSFCAG00000043102", "Extrahepatic squamous-tumor aryl-hydrocarbon monooxygenase CYP1B1"),
    ("3_Intratumoral_ADME_Efflux", "GSTP1", "ENSFCAG00000001755", "Glutathione S-transferase pi-1 (electrophile/quinoneimine detoxification)"),
]

# Strictly non-overlapping 6-compound PubChem-verified OSCC expansion (169 + 6 = 175 total corpus compounds)
NEW_OSCC_COMPOUND_SPECS: list[dict[str, Any]] = [
    {
        "id": "gefitinib",
        "name": "Gefitinib (Iressa)",
        "drug_class": "Reversible quinazoline EGFR tyrosine kinase inhibitor",
        "primary_targets": ["EGFR"],
        "pubchem_cid": 123631,
        "formula": "C22H24ClFN4O3",
        "connectivity_smiles": "COC1=C(C=C2C(=C1)N=CN=C2NC3=CC(=C(C=C3)F)Cl)OCCCN4CCOCC4",
        "isomeric_smiles": "COC1=C(C=C2C(=C1)N=CN=C2NC3=CC(=C(C=C3)F)Cl)OCCCN4CCOCC4",
        "inchikey": "XGALLCVXEZPNRQ-UHFFFAOYSA-N",
        "expected_tier1_traps": 1,
        "expected_tier2_watches": 1,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "Human oncology reversible EGFR TKI; no FDA-approved feline veterinary label and no established "
                "safe feline clinical dosing regimen."
            ),
            "published_feline_pk_or_clinical_studies": (
                "Preclinical feline OSCC cell-line studies demonstrate in vitro EGFR phosphorylation inhibition and "
                "anti-proliferative activity at micromolar concentrations, but prospective feline clinical PK and "
                "in vivo metabolite-accumulation trials remain absent."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Parent scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK (0 direct parent flags), BUT Phase I "
                "pro-metabolite scanning unmasks 1 Tier-1 hidden trap (aryl_O_demethylation at the C7 methoxy group "
                "-> phenolic C21H22ClFN4O3, triggering UGT1A6_planar_or_polyphenol and escalating effective tier to "
                "HIGH_RISK_PHASE1_PRODRUG_METABOLIC_TRAP) plus 1 Tier-2 morpholinopropoxy aryl-ether cleavage watch "
                "(C15H11ClFN3O2)."
            ),
            "curated_mechanistic_hypothesis": (
                "Despite 18/18 (100%) feline EGFR kinase-pocket conservation and 19/19 pretreatment tumor expression "
                "in GSE287276, gefitinib's major human CYP2D6 pathway generates O-desmethyl-gefitinib (M523595, "
                "exact formula C21H22ClFN4O3), which in humans undergoes extensive phenolic glucuronidation and "
                "fecal elimination. Feline UGT1A6 pseudogenization creates a plausible phenolic-metabolite clearance "
                "bottleneck (and hepatic/GI toxicity watch) relative to non-aryl-methoxy EGFR TKIs."
            ),
        },
    },
    {
        "id": "erlotinib",
        "name": "Erlotinib (Tarceva)",
        "drug_class": "Reversible quinazoline EGFR tyrosine kinase inhibitor",
        "primary_targets": ["EGFR"],
        "pubchem_cid": 176870,
        "formula": "C22H23N3O4",
        "connectivity_smiles": "COCCOC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC=CC(=C3)C#C)OCCOC",
        "isomeric_smiles": "COCCOC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC=CC(=C3)C#C)OCCOC",
        "inchikey": "AAKJLRGGTJKAMG-UHFFFAOYSA-N",
        "expected_tier1_traps": 0,
        "expected_tier2_watches": 2,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "Human oncology reversible EGFR TKI; no veterinary feline approval or established feline PK dosing."
            ),
            "published_feline_pk_or_clinical_studies": (
                "Evaluated in vitro in feline SCC cell models; no published primary feline in vivo pharmacokinetic "
                "or metabolite-profiling study."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Parent scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK with 0 Tier-1 hidden traps and 2 hypothetical "
                "Tier-2 aryl-ether cleavage watches (removal of either 2-methoxyethyl group -> phenolic C19H17N3O3, "
                "flagging UGT1A6_planar_or_polyphenol as a secondary oxidative watch)."
            ),
            "curated_mechanistic_hypothesis": (
                "Chemically distinct from gefitinib: in humans (FDA NDA 21-743; PMID:33540147), CYP3A4/CYP1A2 "
                "O-desmethylation occurs at a terminal aliphatic methyl (Ar-O-CH2CH2OCH3 -> Ar-O-CH2CH2OH, "
                "isomeric metabolites OSI-420/OSI-413, C21H21N3O4), yielding an aliphatic alcohol rather than a "
                "phenol. However, minor CYP3A4 oxidation of the ethynylphenyl ring to reactive ketene/oxirene or "
                "p-aminophenol species and full O-dealkylation (captured by the 2 Tier-2 watches) still warrant "
                "feline hepatic microsome verification prior to clinical exploration."
            ),
        },
    },
    {
        "id": "afatinib",
        "name": "Afatinib (Gilotrif)",
        "drug_class": "Irreversible covalent pan-ErbB (EGFR C797 / ERBB2 C805) tyrosine kinase inhibitor",
        "primary_targets": ["EGFR", "ERBB2"],
        "pubchem_cid": 10184653,
        "formula": "C24H25ClFN5O3",
        "connectivity_smiles": "CN(C)CC=CC(=O)NC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC(=C(C=C3)F)Cl)OC4CCOC4",
        "isomeric_smiles": "CN(C)C/C=C/C(=O)NC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC(=C(C=C3)F)Cl)O[C@H]4CCOC4",
        "inchikey": "ULXXDDBFHOBEHA-CWDCEQMOSA-N",
        "expected_tier1_traps": 0,
        "expected_tier2_watches": 1,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "Human irreversible pan-ErbB TKI (approved in human NSCLC and evaluated in recurrent/metastatic "
                "HNSCC); unapproved in cats, with class-typical ErbB diarrhea/mucositis dose-limiting toxicity."
            ),
            "published_feline_pk_or_clinical_studies": (
                "No published feline in vivo PK trial; both covalent target cysteines (EGFR Cys797 and ERBB2 Cys805) "
                "are 100% conserved in Fca126 and both transcripts are expressed in 19/19 pretreatment feline OSCC "
                "biopsies in GSE287276 (ERBB2 median 58.12 TPM; EGFR median 20.30 TPM)."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Parent scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK with 0 Tier-1 hidden traps and 1 Tier-2 "
                "cyclic tetrahydrofuran-3-yloxy aryl-ether cleavage watch (C20H19ClFN5O2), verified identically on "
                "both connectivity SMILES and chiral [C@H] isomeric SMILES."
            ),
            "curated_mechanistic_hypothesis": (
                "Among human ErbB TKIs, afatinib exhibits minimal oxidative CYP450 or UGT glucuronidation clearance "
                "in mammals (~85% excreted unchanged in feces via P-gp/ABCB1 plus non-enzymatic covalent Michael "
                "adducts to plasma/cellular proteins), making it structurally the least dependent on feline UGT1A6/2B "
                "conjugation — though intratumoral ABCB1/ABCG2 expression (19/19 GSE287276 tumors) and feline GI "
                "epithelial tolerability require cautious dose-finding."
            ),
        },
    },
    {
        "id": "lapatinib",
        "name": "Lapatinib (Tykerb)",
        "drug_class": "Reversible dual EGFR / ERBB2 tyrosine kinase inhibitor",
        "primary_targets": ["EGFR", "ERBB2"],
        "pubchem_cid": 208908,
        "formula": "C29H26ClFN4O4S",
        "connectivity_smiles": "CS(=O)(=O)CCNCC1=CC=C(O1)C2=CC3=C(C=C2)N=CN=C3NC4=CC(=C(C=C4)OCC5=CC(=CC=C5)F)Cl",
        "isomeric_smiles": "CS(=O)(=O)CCNCC1=CC=C(O1)C2=CC3=C(C=C2)N=CN=C3NC4=CC(=C(C=C4)OCC5=CC(=CC=C5)F)Cl",
        "inchikey": "BCFGMOOMADDAQU-UHFFFAOYSA-N",
        "expected_tier1_traps": 0,
        "expected_tier2_watches": 1,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "Human dual EGFR/HER2 TKI carrying an FDA boxed warning for idiosyncratic hepatotoxicity; "
                "investigational in canine urothelial carcinoma, with no established feline safety or dosing."
            ),
            "published_feline_pk_or_clinical_studies": (
                "Studied in canine HER2-expressing tumors; no published feline clinical PK/safety study."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Parent scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK with 0 Tier-1 traps and 1 Tier-2 benzylic "
                "3-fluorobenzyl aryl-ether O-dealkylation watch (-> p-aminophenol metabolite C22H21ClN4O4S, "
                "unmasking UGT1A6_planar_or_polyphenol)."
            ),
            "curated_mechanistic_hypothesis": (
                "The scanner's Tier-2 O-debenzylated product (C22H21ClN4O4S) matches the known human CYP3A4 "
                "phenolic metabolite GW690006, which can undergo further bioactivation to a hepatotoxic "
                "quinoneimine intermediate unless detoxified by phenolic O-glucuronidation (primarily human UGT1A1) "
                "and glutathione/GSTP1 conjugation. Given feline sensitivity to p-aminophenol/quinoneimine toxicity "
                "(analogous to acetaminophen) and absence of UGT1A6/UGT2B backup isoforms, lapatinib carries a "
                "mechanistic feline hepatotoxicity watch."
            ),
        },
    },
    {
        "id": "sorafenib",
        "name": "Sorafenib (Nexavar)",
        "drug_class": "Multi-kinase VEGFR2 (KDR) / PDGFRB / RAF biaryl-urea inhibitor",
        "primary_targets": ["KDR", "PDGFRB"],
        "pubchem_cid": 216239,
        "formula": "C21H16ClF3N4O3",
        "connectivity_smiles": "CNC(=O)C1=NC=CC(=C1)OC2=CC=C(C=C2)NC(=O)NC3=CC(=C(C=C3)Cl)C(F)(F)F",
        "isomeric_smiles": "CNC(=O)C1=NC=CC(=C1)OC2=CC=C(C=C2)NC(=O)NC3=CC(=C(C=C3)Cl)C(F)(F)F",
        "inchikey": "MLDQJTXFUGDVEO-UHFFFAOYSA-N",
        "expected_tier1_traps": 0,
        "expected_tier2_watches": 0,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "Human multi-kinase angiogenic/RAF inhibitor; evaluated in small canine oncology cohorts, "
                "not established or approved for domestic cats."
            ),
            "published_feline_pk_or_clinical_studies": (
                "No published feline OSCC clinical trial; veterinary clinical use on the KDR/PDGFRB angiogenic "
                "axis currently relies primarily on off-label toceranib (Palladia)."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Parent scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK with 0 direct parent flags, 0 Tier-1 traps, "
                "and 0 Tier-2 watches (diaryl ether Ar-O-Ar linkage resists single-step aliphatic O-dealkylation)."
            ),
            "curated_mechanistic_hypothesis": (
                "Both KDR (8/8) and PDGFRB (10/10, including DFG-out Asp844) binding pockets are 100% conserved in "
                "Fca126. However, ~15% of a human sorafenib dose is cleared via UGT1A9-mediated glucuronidation "
                "(alongside CYP3A4 pyridine N-oxidation): while cats lack functional UGT1A6 and UGT2B31, they "
                "retain UGT1A1 and a single UGT1A7/8/9-cluster isoform whose activity toward sorafenib remains "
                "uncharacterized, making off-label toceranib better-grounded clinically until feline sorafenib PK "
                "is measured."
            ),
        },
    },
    {
        "id": "zoledronic_acid",
        "name": "Zoledronic acid (Zoledronate / Zometa)",
        "drug_class": "Nitrogen-containing imidazole bisphosphonate (osteoclast bone-resorption inhibitor)",
        "primary_targets": ["FDPS_osteoclast_bone_invasion_supportive"],
        "pubchem_cid": 68740,
        "formula": "C5H10N2O7P2",
        "connectivity_smiles": "C1=CN(C=N1)CC(O)(P(=O)(O)O)P(=O)(O)O",
        "isomeric_smiles": "C1=CN(C=N1)CC(O)(P(=O)(O)O)P(=O)(O)O",
        "inchikey": "XRASPMIURGNCCH-UHFFFAOYSA-N",
        "expected_tier1_traps": 0,
        "expected_tier2_watches": 0,
        "evidence_tiers": {
            "established_clinical_guidance": (
                "Human IV nitrogen-containing bisphosphonate carrying human FDA renal-toxicity warnings (serum "
                "creatinine monitoring, hydration, and contraindication in severe renal impairment); used off-label "
                "in veterinary oncology for malignant osteolysis including bone-invasive feline OSCC."
            ),
            "published_feline_pk_or_clinical_studies": (
                "Evaluated directly in bone-invasive feline OSCC cohorts demonstrating anti-osteolytic biomarker "
                "(serum C-telopeptide) reduction and tolerability in short-term protocols (Wypij et al. 2008 "
                "PMID:18289304; Lundberg et al. 2022 accelerated radiation + zoledronate PMID:35561080)."
            ),
            "native_classifier_and_prometabolite_prediction": (
                "Parent scores LOW_FELINE_CONJUGATION_DEFICIENCY_RISK (0 hepatic conjugation flags, 0 Tier-1/2 "
                "metabolites; zero hepatic metabolism) and triggers likely_renal_clearance_ckd_adjust_flag = True "
                "(estimated_logP = -4.818, estimated_TPSA = 161.07). Classifier limitation disclosed: frozen-v0 "
                "organic valence rules assign inferred_ionic_class = 'neutral' rather than physiological "
                "bisphosphonate polyanion ionization."
            ),
            "curated_mechanistic_hypothesis": (
                "Zoledronate undergoes zero hepatic metabolism and exhibits a triphasic plasma concentration "
                "decline governed by two principal disposition pathways: rapid skeletal hydroxyapatite binding/"
                "retention paired with renal elimination of unbound unchanged drug (~39 +/- 16% recovered in "
                "human urine within 24 h per human DailyMed Section 12.3). Because feline OSCC predominantly "
                "affects geriatric cats with high comorbid IRIS Stage 2-4 CKD prevalence, baseline GFR/creatinine/"
                "SDMA staging, IV hydration, and caution with concurrent COX-2 NSAIDs (meloxicam/piroxicam/"
                "robenacoxib) are critical to mitigate additive renal injury."
            ),
        },
    },
]

# Cross-referenced existing corpus compounds (already in the 161-compound base library -> 0 duplicate rows added!)
EXISTING_CORPUS_OSCC_CROSSREFS: list[dict[str, str]] = [
    {
        "id": "toceranib",
        "oscc_role": "Off-label veterinary multi-RTKI (PDGFRB / KDR / KIT; Palladia)",
        "clinical_and_feline_adme_summary": (
            "Already in v1_vet_otc (CID 5329106, C22H25FN4O2; Low parent, 0 Tier-1, 0 Tier-2). Targets the two "
            "consistently expressed angiogenic/stromal RTKs in GSE287276 feline OSCC (PDGFRB median 74.94 TPM & "
            "KDR 16.26 TPM, >=10 counts in 19/19 tumors; 100% pocket conservation). Retrospective feline OSCC "
            "cohorts report biological activity and clinical tolerability (Wiles et al. 2017 PMID:26755491; "
            "Olmsted et al. 2017 PMID:26951557), though concurrent NSAID co-administration and retrospective "
            "treatment selection confound attribution of single-agent efficacy."
        ),
    },
    {
        "id": "piroxicam",
        "oscc_role": "Legacy palliative COX-1/COX-2 oxicam NSAID",
        "clinical_and_feline_adme_summary": (
            "Already in v1_vet_otc (PTGS2 7/7 conserved; GSE287276 PTGS2 3.69 TPM & PTGS1 46.93 TPM in 19/19 "
            "tumors). Human CYP2C9 clearance pathway intersects feline CYP2C21P/CYP2C41 loss (v3c); renal papillary "
            "& GI ulceration risk in geriatric/CKD cats."
        ),
    },
    {
        "id": "meloxicam",
        "oscc_role": "COX-2-preferential oxicam NSAID (extra-label veterinary oncology use vs US FDA repeated-dose boxed warning)",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth. Predominantly oxidative CYP clearance in cats (~24 h t1/2). Carries a US "
            "FDA boxed warning stating that repeated use of meloxicam in cats has been associated with acute renal "
            "failure and death ('Do not administer additional injectable or oral meloxicam to cats' on US FDA "
            "labeling, which does not approve oral meloxicam for cats); any extra-label multi-day palliative "
            "protocols reported in non-US jurisdictions or veterinary oncology literature carry explicit acute/"
            "chronic renal-injury risk and require strict hydration and renal monitoring."
        ),
    },
    {
        "id": "robenacoxib",
        "oscc_role": "Feline-approved COX-2-selective arylacetic NSAID (Onsior)",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth (0 native classifier parent flags; curated caution notes arylacetic "
            "acyl-glucuronidation pathway context alongside CYP oxidation). Short blood half-life with rapid "
            "inflammatory-exudate concentration improves COX-1 sparing relative to non-selective NSAIDs, though "
            "dehydration and comorbid CKD remain strict feline NSAID precautions."
        ),
    },
    {
        "id": "fluorouracil",
        "oscc_role": "STRICTLY CONTRAINDICATED in cats (standard human HNSCC first-line backbone with platinum, KEYNOTE-048 PMID:31679945)",
        "clinical_and_feline_adme_summary": (
            "Already in v0_ground_truth (C4H3FN2O2). Causes rapidly fatal feline neurotoxicosis, seizures, and "
            "cerebellar/brainstem lesions across both systemic administration (Harvey et al. 1977 PMID:893213; "
            "Okeda et al. 1988 PMID:3218507) and accidental topical 5-FU cream ingestion/exposure (Snavely et al. "
            "2010 PMID:20956676), despite measurable indirect feline DPD activity (Saba et al. 2013 PMID:24007333; "
            "FC-05). Critical comparative oncology trap: although TYMS is expressed in 19/19 feline OSCC biopsies "
            "(median 56.19 TPM) and platinum + 5-FU is standard in human HNSCC, 5-FU must NEVER be given to cats."
        ),
    },
    {
        "id": "capecitabine",
        "oscc_role": "STRICTLY CONTRAINDICATED in cats (oral 5-FU triple-enzyme prodrug hazard, FC-15)",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical (C15H22FN3O6). Mechanistic triple-enzyme prodrug hazard: oral "
            "carbamate nucleoside designed for sequential CES -> CDA -> TYMP conversion directly into systemic and "
            "intratumoral 5-fluorouracil, which is an established lethal feline neurotoxin (PMID:893213; "
            "PMID:3218507; PMID:20956676)."
        ),
    },
    {
        "id": "mitoxantrone",
        "oscc_role": "Cytotoxic anthracenedione (used with radiation in feline OSCC)",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical. Polyphenolic anthraquinone parent flagged for UGT/biliary watch; "
            "intratumoral ABCG2 (BCRP) efflux transporter is expressed in 19/19 GSE287276 feline OSCC tumors."
        ),
    },
    {
        "id": "gemcitabine",
        "oscc_role": "Deoxycytidine nucleoside radiosensitizer evaluated in feline OSCC",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical. Cleared primarily by cytidine deaminase (CDA -> dFdU) and renal "
            "excretion; low feline hepatic conjugation dependency, though radiosensitized feline oral mucositis and "
            "hematologic toxicity limit dose intensity."
        ),
    },
    {
        "id": "masitinib",
        "oscc_role": "Veterinary KIT / PDGFRB tyrosine kinase inhibitor",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical. PDGFRB pocket 10/10 conserved (median 74.94 TPM in 19/19 tumors); "
            "requires feline proteinuria / nephrotic-syndrome and hypoalbuminemia monitoring."
        ),
    },
    {
        "id": "imatinib",
        "oscc_role": "KIT / PDGFRB / ABL tyrosine kinase inhibitor",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical. Clean on feline UGT1A6/2B rules (CYP3A N-demethylation + fecal "
            "biliary excretion), targeting conserved PDGFRB."
        ),
    },
    {
        "id": "doxorubicin",
        "oscc_role": "Anthracycline cytotoxic antibiotic",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical. Limited single-agent feline OSCC efficacy and documented feline "
            "cumulative nephrotoxicity watch in geriatric/CKD patients."
        ),
    },
    {
        "id": "methotrexate",
        "oscc_role": "Antifolate cytotoxic (human HNSCC palliative option)",
        "clinical_and_feline_adme_summary": (
            "Already in v3d_oncology_clinical. Predominantly renal unchanged clearance via glomerular filtration "
            "and active organic-anion tubular transport -> severe accumulation hazard in feline OAT3 silencing "
            "(FC-01) and comorbid IRIS Stage 2-4 CKD."
        ),
    },
]

# Inorganic platinum coordination complexes documented outside organic parse_smiles()
INORGANIC_PLATINUM_BOUNDARIES: list[dict[str, str]] = [
    {
        "id": "cisplatin",
        "name": "Cisplatin (cis-diamminedichloroplatinum(II))",
        "pubchem_cid": "5702198",
        "formula": "Cl2H6N2Pt",
        "feline_status": "STRICTLY_CONTRAINDICATED_FATAL_FELINE_PULMONARY_EDEMA",
        "evidence_summary": (
            "Inorganic square-planar Pt(II) complex (outside organic SMILES graph scope). Standard human HNSCC "
            "first-line radiosensitizer and systemic backbone (often paired with 5-FU, PMID:31679945), but causes "
            "species-specific, rapidly fatal acute pulmonary edema, severe dyspnea, and hydrothorax in domestic "
            "cats at therapeutic doses (Knapp et al. 1987 PMID:3506619 — ' Cisplatin splats cats')."
        ),
    },
    {
        "id": "carboplatin",
        "name": "Carboplatin",
        "pubchem_cid": "426756",
        "formula": "C6H12N2O4Pt",
        "feline_status": "FELINE_TOLERABLE_PLATINUM_REQUIRES_GFR_INDIVIDUALIZED_DOSING",
        "evidence_summary": (
            "Second-generation Pt(II) cyclobutanedicarboxylate complex (outside organic SMILES graph scope). "
            "Does NOT induce cisplatin-type fatal feline pulmonary edema and is used as a feline OSCC radiation "
            "sensitizer; however, clearance is governed almost entirely by glomerular filtration rate (GFR), "
            "requiring feline GFR-based dosing to prevent severe neutropenia/thrombocytopenia in geriatric cats "
            "with reduced renal function (Bailey et al. 2004 PMID:15566088)."
        ),
    },
]


def _align_global(seq_a: str, seq_b: str) -> tuple[str, str, float]:
    """Global BLOSUM62 pairwise alignment matching Project 1c convention (-10.0 / -0.5)."""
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


def _union_exon_length(intervals: list[tuple[int, int]]) -> int:
    if not intervals:
        return 0
    ivs = sorted(intervals)
    tot = 0
    cs, ce = ivs[0]
    for s, e in ivs[1:]:
        if s <= ce + 1:
            if e > ce:
                ce = e
        else:
            tot += ce - cs + 1
            cs, ce = s, e
    return tot + (ce - cs + 1)


def _quantify_cached_oscc_transcriptomics(p1d_cache: Path, liver_cache: Path) -> dict[str, Any]:
    gtf_path = liver_cache / "Felis_catus_9.0.104.gtf.gz"
    entrez_path = liver_cache / "ensembl104_cat_entrez.tsv.gz"
    geo_manifest_path = p1d_cache / "oscc_geo_manifest.json"
    gse287_counts_path = p1d_cache / "GSE287276_counts.csv.gz"
    gse287_meta_path = p1d_cache / "GSE287276_series_matrix.txt.gz"
    gse277_fpkm_path = p1d_cache / "GSE277930_Feline_Vehicle_SP2577_FPKM.txt.gz"

    re_gid = re.compile(r'gene_id "([^"]+)"')
    re_gnm = re.compile(r'gene_name "([^"]+)"')
    re_gbt = re.compile(r'gene_biotype "([^"]+)"')

    by_id: dict[str, tuple[str, str]] = {}
    exon_iv: dict[str, list[tuple[int, int]]] = {}
    with gzip.open(gtf_path, "rt", encoding="utf-8") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            ps = line.split("\t")
            if len(ps) < 9:
                continue
            feat, attr = ps[2], ps[8]
            mg = re_gid.search(attr)
            if not mg:
                continue
            gid = mg.group(1)
            if feat == "gene":
                mn = re_gnm.search(attr)
                mb = re_gbt.search(attr)
                by_id[gid] = (mn.group(1) if mn else "", mb.group(1) if mb else "")
            elif feat == "exon":
                exon_iv.setdefault(gid, []).append((int(ps[3]), int(ps[4])))

    entrez_by_gid: dict[str, set[str]] = {}
    with gzip.open(entrez_path, "rt", encoding="utf-8") as f:
        for i, line in enumerate(f):
            if i == 0:
                continue
            ps = line.strip().split("\t")
            if len(ps) >= 5 and ps[0].startswith("ENSFCAG") and ps[4] == "EntrezGene":
                entrez_by_gid.setdefault(ps[0], set()).add(ps[3])

    # Parse GSE287276 batch metadata from series matrix
    sample_batches: dict[str, str] = {}
    titles: list[str] = []
    batches: list[str] = []
    with gzip.open(gse287_meta_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_title\t"):
                titles = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1\t") and "batch:" in line:
                batches = [x.strip('"').replace("batch:", "").strip() for x in line.rstrip("\r\n").split("\t")[1:]]
    if len(titles) == len(batches):
        sample_batches = dict(zip(titles, batches))

    with gzip.open(gse287_counts_path, "rt", encoding="utf-8-sig") as f:
        reader = csv.reader(f)
        hdr = next(reader)
        sample_cols = hdr[1:]
        d1_cols = [i for i, c in enumerate(sample_cols) if c.startswith("FSTD1_")]
        d8_cols = [i for i, c in enumerate(sample_cols) if c.startswith("FSTD8_")]
        rows_287 = {row[0]: [int(x) for x in row[1:]] for row in reader}

    d1_names = [sample_cols[i] for i in d1_cols]
    d8_names = [sample_cols[i] for i in d8_cols]
    d1_subjects = [c.split("_", 1)[1] for c in d1_names]
    d8_subjects = [c.split("_", 1)[1] for c in d8_names]
    if d1_subjects != d8_subjects or len(d1_subjects) != 19:
        raise RuntimeError(f"Unexpected GSE287276 pairing structure: D1={d1_subjects}, D8={d8_subjects}")

    ncbi_gene_xrefs_path = p1d_cache / "oscc_ncbi_gene_xrefs.json"
    if not ncbi_gene_xrefs_path.exists():
        raise RuntimeError(
            f"Required NCBI Gene symbol verification manifest missing during OSCC rebuild: {ncbi_gene_xrefs_path}"
        )
    ncbi_gene_xrefs: dict[str, Any] = json.loads(ncbi_gene_xrefs_path.read_text(encoding="utf-8"))
    if not isinstance(ncbi_gene_xrefs, dict) or not ncbi_gene_xrefs:
        raise RuntimeError(f"Empty or malformed NCBI Gene symbol verification manifest: {ncbi_gene_xrefs_path}")

    gene_ulens = {gid: _union_exon_length(exon_iv.get(gid, [])) for gid in rows_287}
    matched_gtf_genes_n = sum(1 for ul in gene_ulens.values() if ul > 0)
    matched_pc_genes_n = sum(
        1 for gid, ul in gene_ulens.items()
        if ul > 0 and by_id.get(gid, ("", ""))[1] == "protein_coding"
    )
    d1_lib_sizes = [sum(vals[i] for vals in rows_287.values()) for i in d1_cols]
    d1_unmatched_count_shares = [
        100.0 * sum(vals[i] for gid, vals in rows_287.items() if gene_ulens.get(gid, 0) <= 0) / d1_lib_sizes[k]
        for k, i in enumerate(d1_cols)
    ]
    d1_rpk_totals: list[float] = []
    d1_pcrpk_totals: list[float] = []
    for i in d1_cols:
        rpk_sum = 0.0
        pcrpk_sum = 0.0
        for gid, vals in rows_287.items():
            ul = gene_ulens.get(gid, 0)
            if ul > 0:
                rpk = vals[i] / (ul / 1000.0)
                rpk_sum += rpk
                if by_id.get(gid, ("", ""))[1] == "protein_coding":
                    pcrpk_sum += rpk
        d1_rpk_totals.append(rpk_sum)
        d1_pcrpk_totals.append(pcrpk_sum)

    with gzip.open(gse277_fpkm_path, "rt", encoding="utf-8-sig") as f:
        _ = f.readline()
        rows_277: dict[str, list[float]] = {}
        for line in f:
            ps = line.strip().split("\t")
            if len(ps) >= 7:
                rows_277[ps[0]] = [float(x) for x in ps[1:7]]

    panel_records: list[dict[str, Any]] = []
    for role_group, sym, gid, role_desc in OSCC_TRANSCRIPTOMIC_PANEL:
        gtf_sym, biotype = by_id.get(gid, ("", ""))
        if gtf_sym.upper() != sym.upper():
            raise RuntimeError(f"GTF symbol mismatch for {gid}: expected {sym}, got {gtf_sym}")
        ul = gene_ulens.get(gid, 0)
        if gid not in rows_287 or gid not in rows_277 or ul <= 0:
            raise RuntimeError(f"Gene {sym} ({gid}) missing from GSE287276/GSE277930 or has zero exon length")

        d1_cts = [rows_287[gid][i] for i in d1_cols]
        cpms = [1e6 * d1_cts[k] / d1_lib_sizes[k] for k in range(len(d1_cols))]
        tpms = [1e6 * (d1_cts[k] / (ul / 1000.0)) / d1_rpk_totals[k] for k in range(len(d1_cols))]
        pctpms = [1e6 * (d1_cts[k] / (ul / 1000.0)) / d1_pcrpk_totals[k] for k in range(len(d1_cols))]
        s_tpm = sorted(tpms)
        q25_tpm = 0.5 * (s_tpm[4] + s_tpm[5])
        q75_tpm = 0.5 * (s_tpm[13] + s_tpm[14])

        veh_vals = rows_277[gid][:3]
        sp_vals = rows_277[gid][3:6]

        raw_xrefs = sorted(entrez_by_gid.get(gid, set()))
        verified_entrez: list[str] = []
        discordant_xrefs: list[dict[str, str]] = []
        for eid in raw_xrefs:
            ginfo = ncbi_gene_xrefs.get(eid)
            off_sym = (ginfo.get("official_symbol") or "").strip() if isinstance(ginfo, dict) else ""
            if not off_sym:
                raise RuntimeError(
                    f"Missing NCBI Gene symbol verification record for raw Ensembl-104 Entrez xref {eid} on {sym} ({gid})"
                )
            if off_sym.upper() == sym.upper():
                verified_entrez.append(eid)
            else:
                discordant_xrefs.append({
                    "entrez_id": eid,
                    "current_ncbi_symbol": off_sym,
                    "description": ginfo.get("description", ""),
                })

        locus_note = None
        if sym == "UGT1A1":
            locus_note = (
                "Ensembl Felis_catus_9.0 ENSFCAG00000009700 spans shared UGT1A constant exons 2-5 (cross-referencing "
                "both UGT1A1 [493955] and UGT1A3 [494146]); gene-level counts reflect combined retained UGT1A-cluster "
                "transcription rather than exon-1 isoform-resolved UGT1A1 alone."
            )
        elif discordant_xrefs:
            others = ", ".join(f"{d['entrez_id']} ({d['current_ncbi_symbol']})" for d in discordant_xrefs)
            locus_note = f"Historical Ensembl 104 xref table also listed adjacent/paralogous NCBI GeneID(s): {others}."

        tpm_med_val = float(statistics.median(tpms))
        panel_records.append({
            "role_group": role_group,
            "gene_symbol": sym,
            "ensembl_gene_id_felis_catus_9_0": gid,
            "entrez_gene_ids": verified_entrez,
            "raw_ensembl104_entrez_xrefs": raw_xrefs,
            "additional_non_matching_ensembl104_xrefs": discordant_xrefs,
            "locus_mapping_note": locus_note,
            "biotype": biotype,
            "union_exon_bp": ul,
            "functional_role": role_desc,
            "gse287276_day1_pretreatment_n19_cats": {
                "detected_ge10_counts_n": sum(1 for c in d1_cts if c >= 10),
                "detected_ge1_tpm_n": sum(1 for t in tpms if t >= 1.0),
                "raw_count_median": int(statistics.median(d1_cts)),
                "cpm_median": round(float(statistics.median(cpms)), 4),
                "cpm_mean": round(float(statistics.mean(cpms)), 4),
                "tpm_median": round(tpm_med_val, 4),
                "tpm_iqr_q25_q75": [round(float(q25_tpm), 4), round(float(q75_tpm), 4)],
                "tpm_min_max": [round(float(min(tpms)), 4), round(float(max(tpms)), 4)],
                "pctpm_median": round(float(statistics.median(pctpms)), 4),
            },
            "gse277930_tongue_oscc_n1_cat_6libs": {
                "vehicle_3rep_mean_fpkm": round(float(statistics.mean(veh_vals)), 3),
                "vehicle_3rep_min_max_fpkm": [round(float(min(veh_vals)), 3), round(float(max(veh_vals)), 3)],
                "sp2577_3rep_mean_fpkm": round(float(statistics.mean(sp_vals)), 3),
            },
        })

    geo_manifest = json.loads(geo_manifest_path.read_text(encoding="utf-8"))
    b1_d1 = sum(1 for n in d1_names if sample_batches.get(n) == "1")
    b2_d1 = sum(1 for n in d1_names if sample_batches.get(n) == "2")

    return {
        "retrieval_date_utc": geo_manifest["retrieval_date_utc"],
        "database": geo_manifest["database"],
        "queries_executed": [
            {
                "query_id": q["query_id"],
                "term": q["term"],
                "querytranslation": q["querytranslation"],
                "warninglist": q["warninglist"],
                "total_gds_records_returned": q["count"],
            }
            for q in geo_manifest["queries"]
        ],
        "q1_record_breakdown": {
            "total_gds_records": 27,
            "gse_series_records": 4,
            "gsm_sample_records": 23,
            "eligible_primary_feline_oscc_rnaseq_series": ["GSE287276", "GSE277930"],
            "excluded_series": [
                {
                    "accession": "GSE149881",
                    "n_samples": 6,
                    "assay": "Expression profiling by high throughput sequencing",
                    "exclusion_reason": "Feline chronic gingivostomatitis (FCGS) inflammatory mucosal biopsies, not oral squamous cell carcinoma.",
                },
                {
                    "accession": "GSE157436",
                    "n_samples": 120,
                    "assay": "Methylation profiling by high throughput sequencing",
                    "exclusion_reason": "Multispecies evolutionary cancer DNA methylation study (RRBS), not feline OSCC transcriptomic RNA-seq.",
                },
            ],
        },
        "eligible_series_provenance": {
            "GSE287276": {
                "accession": "GSE287276",
                "bioproject": "PRJNA1212010",
                "publication_pmcid": "PMC12404672",
                "title": geo_manifest["series_summaries"]["GSE287276"]["title"],
                "n_libraries_total": 38,
                "n_biological_cats": 19,
                "paired_subject_ids": d1_subjects,
                "note_on_subject_numbering": "Subject IDs span 1..5 and 7..20 (subject 6 absent; 19 paired cats total, each with Day-1 pretreatment and Day-8 biopsy).",
                "day1_pretreatment_batch_counts": {"batch_1": b1_d1, "batch_2": b2_d1},
                "day1_library_size_reads": {
                    "min": int(min(d1_lib_sizes)),
                    "median": int(statistics.median(d1_lib_sizes)),
                    "max": int(max(d1_lib_sizes)),
                },
                "reference_annotation": (
                    f"Source matrix aligned to Felis_catus_9.0 ({len(rows_287):,} Ensembl gene rows; point release not "
                    f"specified in GSE287276 metadata). Downstream union-exon TPM/pcTPM denominator uses our local "
                    f"Ensembl 104 Felis_catus_9.0.104 GTF ({matched_gtf_genes_n:,} length-matched genes; "
                    f"{matched_pc_genes_n:,} protein-coding; the {len(rows_287) - matched_gtf_genes_n:,} unmatched rows "
                    f"account for {min(d1_unmatched_count_shares):.2f}%-{max(d1_unmatched_count_shares):.2f}% of Day-1 assigned reads)."
                ),
                "tpm_denominator_matched_genes_n": matched_gtf_genes_n,
                "pctpm_denominator_matched_protein_coding_genes_n": matched_pc_genes_n,
                "day1_unmatched_assigned_reads_pct_min_max": [
                    round(float(min(d1_unmatched_count_shares)), 2),
                    round(float(max(d1_unmatched_count_shares)), 2),
                ],
                "supplementary_file": geo_manifest["downloaded_supplementary_files"]["GSE287276_counts.csv.gz"],
            },
            "GSE277930": {
                "accession": "GSE277930",
                "bioproject": "PRJNA1164193",
                "title": geo_manifest["series_summaries"]["GSE277930"]["title"],
                "n_libraries_total": 6,
                "n_biological_cats": 1,
                "experimental_design": "Single feline tongue OSCC patient: 3 Vehicle technical/condition replicates vs 3 SP2577 (LSD1/KDM1A inhibitor) replicates.",
                "reference_annotation": "Source processed FPKM matrix aligned to Felis_catus_9.0 (Ensembl release 93 per GSM8534818 processing metadata; 26,681 rows).",
                "supplementary_file": geo_manifest["downloaded_supplementary_files"]["GSE277930_Feline_Vehicle_SP2577_FPKM.txt.gz"],
            },
        },
        "methodological_constraints": [
            "Neither GSE287276 nor GSE277930 includes an independent healthy feline oral mucosa control cohort; Day-1 pretreatment CPM/TPM/pcTPM establishes baseline transcript presence in spontaneous feline oral tumors, NOT tumor-versus-normal differential overexpression.",
            "GSE287276 Day-8 samples reflect longitudinal post-biopsy/treatment-protocol observations and are excluded from baseline pretreatment summaries.",
            "GSE277930 comprises 6 RNA-seq libraries derived from 1 single biological feline patient and is reported strictly as n = 1 descriptive corroboration, never as n = 6 independent animals.",
            f"Source GEO matrices use Felis_catus_9.0 ENSFCAG identifiers (Ensembl 93 in GSE277930; release unspecified in GSE287276), quantified downstream for union-exon TPM/pcTPM across {matched_gtf_genes_n:,}/{len(rows_287):,} genes matched in Ensembl 104 Felis_catus_9.0.104 GTF ({min(d1_unmatched_count_shares):.2f}%-{max(d1_unmatched_count_shares):.2f}% of Day-1 assigned reads fall in the {len(rows_287) - matched_gtf_genes_n:,} unmatched rows), whereas 4-species pocket alignments use current F.catus_Fca126_mat1.0 NCBI RefSeq proteins; symbol-verified NCBI Entrez GeneIDs are separated from historical multi-gene Ensembl 104 xrefs (and ENSFCAG00000009700 spans shared UGT1A constant exons).",
            "Bulk biopsy mRNA abundance reflects mixed tumor-cell, stromal CAF/pericyte, endothelial, and immune-infiltrate compartments and cannot by itself establish protein phosphorylation state or clinical drug efficacy.",
        ],
        "baseline_expression_panel": panel_records,
    }


def _evaluate_6_new_compounds(p1d_cache: Path | None, engine: FelinePharmacologyEngine) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    pubchem_cache: dict[str, Any] = {}
    if p1d_cache is not None and (p1d_cache / "oscc_pubchem_6compounds.json").exists():
        pubchem_cache = json.loads((p1d_cache / "oscc_pubchem_6compounds.json").read_text(encoding="utf-8"))

    # Require Project 1f artifact unconditionally and enforce incremental corpus-wide uniqueness
    if not P1F_JSON.exists():
        raise FileNotFoundError(f"Required prior Phase 2 extension missing: {P1F_JSON}")

    base_161 = build_161_compound_library()
    p1f_doc = json.loads(P1F_JSON.read_text(encoding="utf-8"))
    p1f_entries = p1f_doc["fhl_clinical_and_nutritional_pharmacology_triage"]["compounds"]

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
            raise ValueError(f"Base corpus duplicate ID: {cid}")
        seen_exact_ids.add(cid)
        seen_norm_ids.add(norm)
        wh = wl_canonical_graph_hash(parse_smiles(c["smiles"]))
        if wh in existing_wl_hashes:
            conflicts_found += 1
            raise ValueError(f"Base corpus WL graph collision: {cid} vs {existing_wl_hashes[wh]}")
        existing_wl_hashes[wh] = cid

    for entry in p1f_entries:
        cid = entry["id"]
        norm = cid.replace("_benchmark", "").lower()
        if cid in seen_exact_ids or norm in seen_norm_ids:
            conflicts_found += 1
            raise ValueError(f"Project 1f duplicate ID: {cid}")
        seen_exact_ids.add(cid)
        seen_norm_ids.add(norm)
        pcid = int(entry["pubchem_cid"])
        if pcid in seen_cids:
            conflicts_found += 1
            raise ValueError(f"Project 1f duplicate PubChem CID {pcid}: {cid} vs {seen_cids[pcid]}")
        seen_cids[pcid] = cid
        smi = entry.get("connectivity_smiles") or entry.get("smiles")
        wh = wl_canonical_graph_hash(parse_smiles(smi))
        if wh in existing_wl_hashes:
            conflicts_found += 1
            raise ValueError(f"Project 1f WL graph collision: {cid} vs {existing_wl_hashes[wh]}")
        existing_wl_hashes[wh] = cid

    prior_base_n = len(base_161)
    prior_p1f_n = len(p1f_entries)
    prior_total_n = len(existing_wl_hashes)

    records: list[dict[str, Any]] = []
    for spec in NEW_OSCC_COMPOUND_SPECS:
        cid = spec["id"]
        norm = cid.replace("_benchmark", "").lower()
        if cid in seen_exact_ids or norm in seen_norm_ids:
            conflicts_found += 1
            raise ValueError(f"Compound ID overlap detected on {cid}")
        pcid = int(spec["pubchem_cid"])
        if pcid in seen_cids:
            conflicts_found += 1
            raise ValueError(f"PubChem CID overlap on {cid} ({pcid}) vs {seen_cids[pcid]}")

        if pubchem_cache:
            pc = pubchem_cache[cid]
            if pc["pubchem_cid"] != spec["pubchem_cid"] or pc["molecular_formula"] != spec["formula"]:
                raise ValueError(f"PubChem metadata mismatch on {cid}: {pc}")
            if pc["inchikey"] != spec["inchikey"]:
                raise ValueError(f"PubChem InChIKey mismatch on {cid}: {pc['inchikey']} != {spec['inchikey']}")

        mol_conn = parse_smiles(spec["connectivity_smiles"])
        mol_iso = parse_smiles(spec["isomeric_smiles"])
        if mol_conn.hill_formula() != spec["formula"] or mol_iso.hill_formula() != spec["formula"]:
            raise ValueError(
                f"Formula mismatch on {cid}: conn={mol_conn.hill_formula()}, iso={mol_iso.hill_formula()}, expected={spec['formula']}"
            )
        wl_hash = wl_canonical_graph_hash(mol_conn)
        if wl_hash != wl_canonical_graph_hash(mol_iso):
            raise ValueError(f"Connectivity vs isomeric connectivity-graph mismatch on {cid}")
        if wl_hash in existing_wl_hashes:
            conflicts_found += 1
            raise ValueError(f"Structural graph overlap: {cid} matches existing compound {existing_wl_hashes[wl_hash]}")

        # Register accepted compound incrementally so intra-panel duplicates are also caught!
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
            raise ValueError(f"Stereochemical vs connectivity Phase-I scanner divergence on {cid}")
        if scan_conn["n_tier1_hidden_traps"] != spec["expected_tier1_traps"]:
            raise ValueError(f"Unexpected Tier-1 count on {cid}: {scan_conn['n_tier1_hidden_traps']}")
        if scan_conn["n_tier2_para_hydroxylation_watches"] != spec["expected_tier2_watches"]:
            raise ValueError(f"Unexpected Tier-2 count on {cid}: {scan_conn['n_tier2_para_hydroxylation_watches']}")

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
                "newly_unmasked_flags": list(m.get("newly_unmasked_flags", [])),
            }
            for m in scan_conn["tier1_unmasked_metabolites"]
        ]
        t2_rxns = [
            {
                "reaction": m["reaction"],
                "metabolite_formula": m["metabolite_formula"],
                "newly_unmasked_flags": list(m.get("newly_unmasked_flags", [])),
            }
            for m in scan_conn["tier2_oxidative_watch_metabolites"]
        ]
        unmasked_flags = sorted({
            fl
            for m in (t1_rxns + t2_rxns)
            for fl in m["newly_unmasked_flags"]
        })

        records.append({
            "id": cid,
            "name": spec["name"],
            "drug_class": spec["drug_class"],
            "primary_targets": list(spec["primary_targets"]),
            "pubchem_cid": spec["pubchem_cid"],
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
        "prior_base_library_n": prior_base_n,
        "prior_project1f_extension_n": prior_p1f_n,
        "prior_total_n": prior_total_n,
        "project1d_new_compounds_n": len(records),
        "new_total_unique_corpus_n": len(existing_wl_hashes),
        "overlap_checked_by": ["canonical_id", "normalized_id", "wl_canonical_graph_sha256", "pubchem_cid"],
        "duplicate_conflicts_found": conflicts_found,
    }
    return records, non_overlap_summary


def build_oscc_artifact(p1d_cache: Path, liver_cache: Path) -> dict[str, Any]:
    orth_path = p1d_cache / "oscc_orthologs_4species.json"
    orth_raw = json.loads(orth_path.read_text(encoding="utf-8"))

    target_audits: list[dict[str, Any]] = []
    intracellular_pocket_conserved = 0
    intracellular_pocket_total = 0
    ectodomain_conserved = 0
    ectodomain_total = 0

    for spec in OSCC_TARGET_SPECS:
        g = spec["gene"]
        recs = orth_raw[g]
        h_rec, c_rec, d_rec, m_rec = recs["human"], recs["cat"], recs["dog"], recs["mouse"]
        h_seq, c_seq, d_seq, m_seq = h_rec["sequence"], c_rec["sequence"], d_rec["sequence"], m_rec["sequence"]

        if h_rec["accession"] != spec["pinned_human_accession"] or len(h_seq) != spec["pinned_human_length"]:
            raise ValueError(f"Pinned human RefSeq mismatch on {g}: {h_rec['accession']} len={len(h_seq)}")

        for sp_k, r in (("human", h_rec), ("cat", c_rec), ("dog", d_rec), ("mouse", m_rec)):
            if hashlib.sha256(r["sequence"].encode("ascii")).hexdigest() != r["sequence_sha256"]:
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
        for pos, exp_aa, alt_coord, region_tag, role_label in spec["sites"]:
            actual_h = h_seq[pos - 1]
            if actual_h != exp_aa:
                raise ValueError(f"Human canonical residue assertion failed on {g} pos {pos}: expected {exp_aa}, got {actual_h}")
            c_pos, c_aa = c_map[pos]
            d_pos, d_aa = d_map[pos]
            m_pos, m_aa = m_map[pos]
            same_cat = (actual_h == c_aa)
            if same_cat:
                n_cat_same += 1

            sub_counts.setdefault(region_tag, [0, 0])
            sub_counts[region_tag][1] += 1
            if same_cat:
                sub_counts[region_tag][0] += 1

            if region_tag == "intracellular_small_molecule_pocket":
                intracellular_pocket_total += 1
                if same_cat:
                    intracellular_pocket_conserved += 1
            elif region_tag.startswith("ectodomain_"):
                ectodomain_total += 1
                if same_cat:
                    ectodomain_conserved += 1

            site_rows.append({
                "human_precursor_pos_1based": pos,
                "human_aa": actual_h,
                "literature_or_mature_coord": alt_coord,
                "region_category": region_tag,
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

        provenance_4sp = {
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
        }

        target_audits.append({
            "gene": g,
            "protein_name": spec["protein_name"],
            "structural_class": spec["structural_class"],
            "therapeutic_context": spec["therapeutic_context"],
            "coordinate_convention_note": spec["coordinate_convention_note"],
            "ortholog_provenance": provenance_4sp,
            "full_protein_identity_pct": {
                "human_vs_cat_fca126": id_hc,
                "human_vs_dog": id_hd,
                "human_vs_mouse": id_hm,
                "cat_vs_dog": id_cd,
            },
            "cat_conservation_total": f"{n_cat_same}/{len(site_rows)}",
            "cat_conservation_by_region": {
                reg: {"conserved": cnt[0], "total": cnt[1], "ratio_str": f"{cnt[0]}/{cnt[1]}"}
                for reg, cnt in sub_counts.items()
            },
            "site_alignments": site_rows,
        })

    transcriptomics = _quantify_cached_oscc_transcriptomics(p1d_cache, liver_cache)
    engine = FelinePharmacologyEngine()
    new_compounds, non_overlap_summary = _evaluate_6_new_compounds(p1d_cache, engine)
    lit_manifest = json.loads((p1d_cache / "oscc_pubmed_manifest.json").read_text(encoding="utf-8"))

    # Verify all 12 cross-referenced existing corpus compounds exist in base 161 library
    base_by_id = {c["id"]: c for c in build_161_compound_library()}
    verified_xrefs: list[dict[str, Any]] = []
    for xr in EXISTING_CORPUS_OSCC_CROSSREFS:
        if xr["id"] not in base_by_id:
            raise RuntimeError(f"Cross-referenced compound {xr['id']} missing from base 161 library")
        bc = base_by_id[xr["id"]]
        verified_xrefs.append({
            "id": xr["id"],
            "name": bc["name"],
            "existing_source_panel": bc["source"],
            "formula": bc["formula"],
            "oscc_role": xr["oscc_role"],
            "clinical_and_feline_adme_summary": xr["clinical_and_feline_adme_summary"],
        })

    return {
        "schema_version": SCHEMA_VERSION,
        "project": "Project 1d — Feline Oral Squamous Cell Carcinoma (OSCC) Target Genomics, Primary Clinical Tumor RNA-seq & Oncology Pharmacology Triage",
        "purpose_context": (
            "Open, non-commercial veterinary comparative oncology and species-aware feline clinical pharmacology "
            "synthesis created under the NioLiv / Feline Conjectures initiative for domestic cat health and welfare."
        ),
        "reproducibility_environment": REPRODUCIBILITY_LOCK_SPEC,
        "alignment_methodology": {
            "algorithm": "Biopython PairwiseAligner global alignment",
            "substitution_matrix": "BLOSUM62",
            "open_gap_score": -10.0,
            "extend_gap_score": -0.5,
            "feline_reference_assembly_proteins": "F.catus_Fca126_mat1.0 NCBI RefSeq",
            "total_ortholog_records_verified": 28,
        },
        "headline_findings": {
            "intracellular_small_molecule_pocket_conservation_in_cat": {
                "conserved": intracellular_pocket_conserved,
                "total": intracellular_pocket_total,
                "pct": round(100.0 * intracellular_pocket_conserved / intracellular_pocket_total, 2),
                "breakdown": "EGFR kinase 18/18, ERBB2 kinase 13/13, PTGS2 active/side-pocket 7/7, KDR kinase 8/8, PDGFRB kinase 10/10",
            },
            "ectodomain_biologic_surface_conservation_in_cat": {
                "conserved": ectodomain_conserved,
                "total": ectodomain_total,
                "pct": round(100.0 * ectodomain_conserved / ectodomain_total, 2),
                "breakdown": "EGFR Domain III 1YY9 cetuximab epitope 6/8 (K467Q [mature K443Q], S492N [mature S468N]); CD274 4ZQK PD-1 face 9/11 (R113C, M115L)",
            },
            "tp53_dna_binding_and_comparative_hotspots_in_cat": "11/11 (100.0%)",
            "primary_feline_oscc_geo_rnaseq_series_identified": 2,
            "gse287276_day1_pretreatment_targets_detected_ge10_counts_19_of_19_cats": 7,
            "gse287276_day1_pretreatment_targets_detected_ge1_tpm_19_of_19_cats": 6,
            "new_non_overlapping_compounds_added": len(new_compounds),
            "prior_corpus_compounds": non_overlap_summary["prior_total_n"],
            "expanded_total_unique_corpus_compounds": non_overlap_summary["new_total_unique_corpus_n"],
            "new_tier1_hidden_prometabolite_traps_uncovered": [
                c["id"]
                for c in new_compounds
                if c["phase1_prometabolite_prediction"]["prometabolite_category"] == "TIER1_HIDDEN_PRO_METABOLITE_BLINDSPOT"
            ],
        },
        "excluded_retracted_literature": EXCLUDED_RETRACTED_LITERATURE,
        "verified_literature_manifest": lit_manifest,
        "comparative_target_genomics": target_audits,
        "geo_feline_oscc_transcriptomics": transcriptomics,
        "oscc_pharmacology_triage": {
            "non_overlap_audit": non_overlap_summary,
            "compounds": new_compounds,
            "cross_referenced_existing_corpus_compounds": verified_xrefs,
            "inorganic_platinum_clinical_boundaries": INORGANIC_PLATINUM_BOUNDARIES,
        },
    }


def render_markdown(doc: dict[str, Any]) -> str:
    hf = doc["headline_findings"]
    ic = hf["intracellular_small_molecule_pocket_conservation_in_cat"]
    ec = hf["ectodomain_biologic_surface_conservation_in_cat"]
    tr = doc["geo_feline_oscc_transcriptomics"]
    ph = doc["oscc_pharmacology_triage"]

    lines: list[str] = [
        "# Project 1d — Feline Oral Squamous Cell Carcinoma (`OSCC`) Target Genomics, Primary Clinical Tumor RNA-seq (`GSE287276` & `GSE277930`) & Oncology Drug Triage",
        "",
        f"> **Schema Version:** `{doc['schema_version']}` | **Program:** *Feline Conjectures* (a creation of the **NioLiv** project)  ",
        "> **Altruistic Purpose & Clinical Boundary:** Open, non-commercial veterinary comparative oncology and species-aware feline clinical pharmacology synthesis for domestic cats (*Felis catus*). Computational target-pocket conservation, bulk pretreatment tumor transcript abundance, and metabolic-classifier flags generate testable research hypotheses and contraindication warnings — they do **not** establish veterinary clinical efficacy or dosing instructions.",
        "",
        "---",
        "",
        "## 1. Executive Summary & Structural-Metabolic Dichotomy",
        "",
        "Feline oral squamous cell carcinoma (`OSCC`) accounts for `~60–70%` of malignant oral tumors in domestic cats, carrying a `<10%` 1-year survival rate and severe unmet palliative and therapeutic need. Integrating 4-species `F.catus_Fca126_mat1.0` RefSeq alignments (`28` full-length protein records), primary spontaneous feline oral tumor RNA-seq (`GSE287276`, `n = 19` pretreatment tumors; `GSE277930`, `n = 1` feline patient), and deterministic Phase I/II feline ADME triage uncovers a three-layer translational filter:",
        "",
        f"1. **Intracellular Small-Molecule Pockets Are `100.0%` Conserved (`{ic['conserved']}/{ic['total']}`), Whereas Ectodomain Biologic Surfaces Diverge (`{ec['conserved']}/{ec['total']} = {ec['pct']:.2f}%`):**",
        "   - Every aligned ATP/inhibitor contact residue across **`EGFR` kinase (`18/18`, including `T790` gatekeeper & `C797` covalent acrylamido anchor)**, **`ERBB2` kinase (`13/13`, including `T798` & `C805`)**, **`PTGS2` / `COX-2` (`7/7`, including `H75`, `R106`, `V509` coxib side-pocket gate, `S516`)**, **`KDR` / `VEGFR2` (`8/8`)**, and **`PDGFRB` (`10/10`, including `D826` HRD & `D844-F845-G846` DFG)** is `100%` identical between human (`GRCh38`) and domestic cat (`Fca126`).",
        "   - Conversely, the extracellular **`EGFR` Domain III `1YY9` cetuximab epitope is only `6/8` (`75.0%`) conserved** in cat due to **`K467Q` (`mature K443Q` salt-bridge loss)** and **`S492N` (`mature S468N`)** — at the exact codon where human `EGFR S492R` abolishes cetuximab binding ([Montagut et al. 2012, PMID:22270724](https://pubmed.ncbi.nlm.nih.gov/22270724/); feline `S492N` antibody binding remains experimentally untested) — and **`CD274` (`PD-L1`) is `73.54%` identical overall with `9/11` (`81.82%`) `4ZQK` PD-1 contact conservation (`R113C`, `M115L`)**, explaining why small-molecule kinase pockets transfer structurally while human monoclonal antibodies require felinization and direct cross-reactivity verification.",
        "2. **All `7/7` Molecular Targets Pass `>=10` Raw Counts Across `19/19` (`100%`) Pretreatment Spontaneous Feline Oral Tumors (`GSE287276`):**",
        "   - Dated NCBI GEO auditing (`2026-12-20`, `27` `gds` records = `4` `GSE` series + `23` `GSM` records) identifies **two positive primary feline OSCC RNA-seq datasets**: **`GSE287276`** (`38` clinical oral tumor biopsies = `19` paired cats Day 1 & Day 8; [PMC12404672](https://pmc.ncbi.nlm.nih.gov/articles/PMC12404672/)) and **`GSE277930`** (`6` tongue OSCC libraries from `n = 1` feline subject, processed against Ensembl 93 `Felis_catus_9.0`).",
        "   - Across the `19` Day-1 pretreatment spontaneous tumors in `GSE287276` (`TPM`/`pcTPM` quantified over `22,482 / 26,681` Ensembl 104 `Felis_catus_9.0.104` GTF-matched genes; `3.86%–11.21%` of Day-1 assigned reads fall in `4,199` unmatched rows), all `7/7` targets reach `>=10` counts in `19/19` tumors (`6/7` reach `>=1 TPM` in `19/19`; `CD274` in `18/19`): receptor tyrosine kinase abundance is led by stromal/tumor **`PDGFRB` (`median 74.94 TPM`)** and **`ERBB2` (`58.12 TPM`)**, followed by **`EGFR` (`20.30 TPM`)** and **`KDR` (`16.26 TPM`, paired with `VEGFA` `128.46 TPM`)**, alongside **`TP53` (`58.09 TPM`)**, **`PTGS2` (`3.69 TPM` vs. `PTGS1` `46.93 TPM`)**, **`CD274` (`4.00 TPM` + `PDCD1` `11.61 TPM`)**, and multidrug efflux pumps **`ABCB1` (`19/19`)** and **`ABCG2` (`19/19`)**. *(Caveat: Neither GEO cohort contains healthy oral mucosa controls; pretreatment TPM establishes baseline target transcript presence, not tumor-vs-normal overexpression.)*",
        "3. **Species-Specific Feline ADME & Toxicology Override `100%` Pocket Conservation:**",
        "   - Standard human HNSCC systemic backbones (**`cisplatin` + `5-fluorouracil`**, [KEYNOTE-048 PMID:31679945](https://pubmed.ncbi.nlm.nih.gov/31679945/), and oral **`capecitabine`**) are **lethally contraindicated in domestic cats** (`cisplatin` fatal acute pulmonary edema, [PMID:3506619](https://pubmed.ncbi.nlm.nih.gov/3506619); systemic and topical `5-FU` fatal feline neurotoxicosis, [PMID:893213](https://pubmed.ncbi.nlm.nih.gov/893213/), [PMID:3218507](https://pubmed.ncbi.nlm.nih.gov/3218507/), [PMID:20956676](https://pubmed.ncbi.nlm.nih.gov/20956676/), despite measurable indirect feline DPD activity [PMID:24007333](https://pubmed.ncbi.nlm.nih.gov/24007333/), `FC-05`/`FC-15`).",
        f"   - Expanding the corpus by **`{ph['non_overlap_audit']['project1d_new_compounds_n']}` strictly non-overlapping PubChem-verified OSCC compounds (`169 -> {ph['non_overlap_audit']['new_total_unique_corpus_n']}` unique compounds; `0` duplicate IDs or molecular graphs)** uncovers **`gefitinib`** as a **hidden Tier-1 Phase I pro-metabolite trap**: its `Low`-risk parent undergoes `CYP2D6` C7 aryl O-demethylation to phenolic `O-desmethyl-gefitinib` (`M523595`, `C21H22ClFN4O3`), colliding directly with feline `UGT1A6` pseudogenization, whereas **`afatinib`** (minimal CYP/UGT clearance; covalent `C797`/`C805` + fecal excretion) and cross-referenced **`toceranib`** (`v1_vet_otc`, `0` Tier-1/2 flags) avoid Tier-1 phenolic unmasking.",
        "",
        "---",
        "",
        "## 2. Four-Species Comparative Target Genomics (`GRCh38` vs. `Fca126` vs. `Dog` vs. `Mouse`)",
        "",
        "| Gene | Human RefSeq (`aa`) | Cat `Fca126` RefSeq (`aa`) | Dog RefSeq (`aa`) | Mouse RefSeq (`aa`) | Full Identity (Human vs Cat / Dog / Mouse) | Cat Site Conservation | Key Structural Finding |",
        "| :--- | :--- | :--- | :--- | :--- | :---: | :---: | :--- |",
    ]

    for t in doc["comparative_target_genomics"]:
        op = t["ortholog_provenance"]
        fi = t["full_protein_identity_pct"]
        subs = [s["substitution_in_cat"] for s in t["site_alignments"] if s["substitution_in_cat"]]
        sub_note = "100% conserved across all audited sites" if not subs else "Divergent: " + ", ".join(subs)
        lines.append(
            f"| `{t['gene']}` | `{op['human']['accession']}` (`{op['human']['length_aa']}`) | "
            f"`{op['cat']['accession']}` (`{op['cat']['length_aa']}`) | "
            f"`{op['dog']['accession']}` (`{op['dog']['length_aa']}`) | "
            f"`{op['mouse']['accession']}` (`{op['mouse']['length_aa']}`) | "
            f"`{fi['human_vs_cat_fca126']:.2f}%` / `{fi['human_vs_dog']:.2f}%` / `{fi['human_vs_mouse']:.2f}%` | "
            f"**`{t['cat_conservation_total']}`** | {sub_note} |"
        )

    lines.extend([
        "",
        "### Residue-Level Dual-Coordinate Audit & Literature Quality Gate",
        "",
        "- **Literature Exclusion Quality Gate (`TP53`):** Gene-level somatic `TP53` alterations in feline OSCC are cited from targeted sequencing ([PMC10229771](https://pmc.ncbi.nlm.nih.gov/articles/PMC10229771/)). Retracted `PMID:30998743` (retracted in `PMID:42044066`) is **explicitly excluded**, and the 7 human cancer hotspot codons (`R175, Y220, G245, R248, R249, R273, R282` -> feline `R167, Y213, G238, R241, R242, R266, R275`) are audited strictly as conserved structural positions rather than asserted feline mutation-frequency hotspots.",
        "- **Dual Precursor vs. Mature/Classical Numbering:**",
        "  - **`EGFR` (`NP_005219.2`, `1210 aa` precursor; `24-aa` signal peptide):** Intracellular TKI sites (`L718..G857`) are `18/18` (`100%`) conserved in `Fca126`. Extracellular Domain III `1YY9` cetuximab contacts (`Q408..N493` precursor = `Q384..N469` mature `-24`) show **`K467Q` (`mature K443Q`)** and **`S492N` (`mature S468N`)** substitutions in cat.",
        "  - **`PTGS2` (`NP_000954.1`, `604 aa` precursor):** All `7/7` active-site and coxib side-pocket sites are conserved across human, cat, dog, and mouse (`H75` = ovine `COX-1` `H90` [`-15`]; `R106, Y341, Y371, R499, V509, S516` = ovine `R120, Y355, Y385, R513, V523, S530` [`-14`]).",
        "  - **`PDGFRB` (`NP_002600.1`, `1106 aa` -> feline `XP_011284405.3`, `1096 aa`, `-6` kinase shift):** Separates the `HRD` catalytic-loop aspartate (`D826` -> feline `D820`) from the true `DFG` magnesium-binding motif (`D844-F845-G846` -> feline `D838-F839-G840`; `10/10` conserved).",
        "",
        "---",
        "",
        "## 3. Dated NCBI GEO Feline OSCC Transcriptomics Audit & Pretreatment Tumor Expression",
        "",
        f"**Retrieval Date:** `{tr['retrieval_date_utc']}` (`{tr['database']}`)  ",
        f"- **Query `Q1_broad_oral_oscc`:** `{tr['queries_executed'][0]['term']}` -> **`27` records (`4` `GSE` series + `23` `GSM` sample records)**.",
        f"- **Query `Q2_targeted_feline_scc_rnaseq`:** `{tr['queries_executed'][1]['term']}` -> **`2` `GSE` series (`GSE287276`, `GSE277930`)**.",
        "- **Series Eligibility Classification:**",
        "  1. **`GSE287276` (`ELIGIBLE — Paired Clinical Cohort`, `PRJNA1212010`, [PMC12404672](https://pmc.ncbi.nlm.nih.gov/articles/PMC12404672/)):** `38` oral tumor biopsy RNA-seq libraries from **`19` spontaneous feline OSCC patients** (`19` Day-1 pretreatment + `19` Day-8 biopsies; raw gene counts on `Felis_catus_9.0`, Day-1 library depth `10.60M–22.56M` reads, median `17.91M`).",
        "  2. **`GSE277930` (`ELIGIBLE — Single Biological Subject`, `PRJNA1164193`):** `6` tongue OSCC RNA-seq libraries (`FPKM`) from **`n = 1` feline OSCC patient** (`3` Vehicle vs. `3` SP2577 replicates; reported strictly as `n = 1` descriptive corroboration).",
        "  3. **`GSE149881` (`EXCLUDED`):** `6` feline chronic gingivostomatitis (`FCGS`) mucosal biopsies (non-neoplastic inflammatory disease).",
        "  4. **`GSE157436` (`EXCLUDED`):** `120` multispecies evolutionary DNA methylation (`RRBS`) samples (not feline OSCC RNA-seq).",
        "",
        "### Descriptive Pretreatment Transcript Abundance (`GSE287276` Day-1 `n = 19` Cats & `GSE277930` `n = 1` Cat)",
        "",
        "> **Annotation & Denominator Note:** `GSE277930` specifies Ensembl 93 (`Felis_catus_9.0`); `GSE287276` provides `Felis_catus_9.0` counts without a stated Ensembl point release. Union-exon `TPM` (`22,482` matched genes) and `pcTPM` (`18,365` protein-coding genes) are computed using local Ensembl 104 `Felis_catus_9.0.104` GTF lengths (`4,199` unmatched rows carry `3.86%–11.21%` of Day-1 assigned counts). Symbol-verified NCBI Entrez GeneIDs are shown (`ENSFCAG00000009700` spans shared `UGT1A` constant exons 2–5; historical Ensembl 104 multi-gene xrefs such as `MRRF` [`101092304`], `UGT1A3` [`494146`], and `ABCB4` [`109497287`] are separated in the JSON provenance fields).",
        "",
        "| Group | Symbol | `Felis_catus_9.0` ID | Symbol-Verified Entrez ID | Exon `bp` | `GSE287276` Det (`>=10` cts / `>=1 TPM`) | Day-1 Median `CPM` | Day-1 Median `TPM` (`IQR`) | Day-1 Median `pcTPM` | `GSE277930` (`n=1`) Veh / SP2577 `FPKM` |",
        "| :--- | :--- | :--- | :--- | ---: | :---: | ---: | :---: | ---: | :---: |",
    ])

    for g in tr["baseline_expression_panel"]:
        d1 = g["gse287276_day1_pretreatment_n19_cats"]
        g277 = g["gse277930_tongue_oscc_n1_cat_6libs"]
        ent = ",".join(g["entrez_gene_ids"]) if g["entrez_gene_ids"] else "—"
        iqr_s = f"{d1['tpm_iqr_q25_q75'][0]:.2f}–{d1['tpm_iqr_q25_q75'][1]:.2f}"
        lines.append(
            f"| `{g['role_group']}` | **`{g['gene_symbol']}`** | `{g['ensembl_gene_id_felis_catus_9_0']}` | `{ent}` | "
            f"`{g['union_exon_bp']}` | `{d1['detected_ge10_counts_n']}/19` (`{d1['detected_ge1_tpm_n']}/19`) | `{d1['cpm_median']:.2f}` | "
            f"**`{d1['tpm_median']:.2f}`** (`{iqr_s}`) | `{d1['pctpm_median']:.2f}` | "
            f"`{g277['vehicle_3rep_mean_fpkm']:.2f}` / `{g277['sp2577_3rep_mean_fpkm']:.2f}` |"
        )

    lines.extend([
        "",
        "---",
        "",
        "## 4. Non-Overlapping 6-Compound OSCC Expansion (`169 -> 175` Total Unique Compounds)",
        "",
        "| ID | Compound (`PubChem CID`) | Formula (`MW`) | Targets | Parent-Only Tier | Effective Tier (`Phase I Category`) | Tier-1 / Tier-2 | Key Feline ADME & Evidence Summary |",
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
        "### Four-Tier Evidence Separation Across the 6 Newly Added OSCC Compounds",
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
        "## 5. Cross-Referenced Existing Corpus OSCC Drugs (`12` Compounds; `0` Duplicate Rows Created)",
        "",
        "| Existing ID | Name (`Source Panel`) | Formula | OSCC Clinical Role | Feline Clinical & ADME Boundary |",
        "| :--- | :--- | :--- | :--- | :--- |",
    ])
    for xr in ph["cross_referenced_existing_corpus_compounds"]:
        lines.append(
            f"| `{xr['id']}` | **{xr['name']}** (`{xr['existing_source_panel']}`) | `{xr['formula']}` | "
            f"{xr['oscc_role']} | {xr['clinical_and_feline_adme_summary']} |"
        )

    lines.extend([
        "",
        "---",
        "",
        "## 6. Inorganic Platinum Coordination Complex Boundaries (Outside Organic `parse_smiles()` Scope)",
        "",
        "| Agent (`PubChem CID`) | Formula | Feline Clinical Status | Primary Feline Evidence & Comparative HNSCC Warning |",
        "| :--- | :--- | :--- | :--- |",
    ])
    for pt in ph["inorganic_platinum_clinical_boundaries"]:
        lines.append(
            f"| **{pt['name']}** (`{pt['pubchem_cid']}`) | `{pt['formula']}` | **`{pt['feline_status']}`** | {pt['evidence_summary']} |"
        )

    lines.extend([
        "",
        "---",
        "",
        "## 7. Verification & Reproducibility",
        "",
        "- Rebuild from cached NCBI RefSeq, GEO matrices, Ensembl 104 GTF, and PubChem records: `python -B scripts/feline_oscc_genomics_triage.py --rebuild`",
        "- Standalone offline & cached two-tier verification: `python -B scripts/feline_oscc_genomics_triage.py --selftest`",
        "",
    ])
    return "\n".join(lines)


def selftest(json_path: Path, doc_path: Path, p1d_cache: Path, liver_cache: Path) -> int:
    print("=== SELFTEST (feline_oscc_genomics_triage.py) ===")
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
    sha_ok = all(
        len(rec["sequence_sha256"]) == 64
        for t in doc["comparative_target_genomics"]
        for rec in t["ortholog_provenance"].values()
    )
    check("3. All 7 canonical human targets & 28 4-species RefSeq provenance records present with SHA-256 digests",
          set(t_by_gene.keys()) == {"TP53", "EGFR", "ERBB2", "PTGS2", "KDR", "PDGFRB", "CD274"} and n_prov == 28 and sha_ok,
          f"targets={len(t_by_gene)}, records={n_prov}")

    ptgs2_pos = [(s["human_precursor_pos_1based"], s["human_aa"], s["cat_aa"]) for s in t_by_gene["PTGS2"]["site_alignments"]]
    pdgfrb_dfg = [
        (s["human_precursor_pos_1based"], s["human_aa"], s["literature_or_mature_coord"], s["cat_aa"])
        for s in t_by_gene["PDGFRB"]["site_alignments"]
        if s["human_precursor_pos_1based"] in (826, 844, 845, 846)
    ]
    egfr_ecto = [s for s in t_by_gene["EGFR"]["site_alignments"] if s["region_category"] == "ectodomain_cetuximab_1YY9"]
    egfr_mature_ok = len(egfr_ecto) == 8 and all(
        int(s["literature_or_mature_coord"].split(":")[1][1:]) == s["human_precursor_pos_1based"] - 24
        for s in egfr_ecto
    )
    check("4. Exact PTGS2 (H75..S516), PDGFRB (HRD D826 vs DFG D844-F845-G846), & EGFR mature (-24) 1YY9 coordinates",
          ptgs2_pos == [(75, "H", "H"), (106, "R", "R"), (341, "Y", "Y"), (371, "Y", "Y"), (499, "R", "R"), (509, "V", "V"), (516, "S", "S")]
          and pdgfrb_dfg == [(826, "D", "HRD:D826", "D"), (844, "D", "DFG:D844", "D"), (845, "F", "DFG:F845", "F"), (846, "G", "DFG:G846", "G")]
          and egfr_mature_ok)

    ic = doc["headline_findings"]["intracellular_small_molecule_pocket_conservation_in_cat"]
    ec = doc["headline_findings"]["ectodomain_biologic_surface_conservation_in_cat"]
    retracted_ok = any(r["retracted_pmid"] == "30998743" and r["retraction_notice_pmid"] == "42044066" for r in doc["excluded_retracted_literature"])
    check("5. Intracellular small-molecule pockets 56/56 (100%) vs ectodomain 15/19 (78.95%) & retracted PMID:30998743 excluded",
          ic["conserved"] == 56 and ic["total"] == 56 and ec["conserved"] == 15 and ec["total"] == 19 and retracted_ok)

    # Live standalone SMILES, phosphorus, non-overlap & Phase-I pro-metabolite verification + stored-vs-recomputed parity
    engine = FelinePharmacologyEngine()
    live_new, live_non_overlap = _evaluate_6_new_compounds(None, engine)
    by_cid = {c["id"]: c for c in live_new}
    stored_compounds = doc["oscc_pharmacology_triage"]["compounds"]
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
    target_sites_ok = len(doc["comparative_target_genomics"]) == len(OSCC_TARGET_SPECS) and all(
        t["gene"] == spec["gene"]
        and len(t["site_alignments"]) == len(spec["sites"])
        and all(
            (
                s["human_precursor_pos_1based"],
                s["human_aa"],
                s["literature_or_mature_coord"],
                s["region_category"],
            ) == (pos, exp_aa, alt_coord, region_tag)
            and s["conserved_in_cat"] == (s["human_aa"] == s["cat_aa"])
            for s, (pos, exp_aa, alt_coord, region_tag, _) in zip(t["site_alignments"], spec["sites"])
        )
        for t, spec in zip(doc["comparative_target_genomics"], OSCC_TARGET_SPECS)
    )
    cyclo_mol = parse_smiles("C1CNP(=O)(OC1)N(CCCl)CCCl")
    zole_mol = parse_smiles(by_cid["zoledronic_acid"]["connectivity_smiles"])
    check("6. Incremental zero-overlap (169 + 6 = 175), exact stored-vs-live compound/site parity & phosphorus regression",
          len(live_new) == 6
          and stored_vs_live_ok
          and target_sites_ok
          and live_non_overlap["new_total_unique_corpus_n"] == 175
          and doc["oscc_pharmacology_triage"]["non_overlap_audit"]["new_total_unique_corpus_n"] == 175
          and cyclo_mol.hill_formula() == "C7H15Cl2N2O2P"
          and zole_mol.hill_formula() == "C5H10N2O7P2"
          and by_cid["zoledronic_acid"]["parent_only_prediction"]["likely_renal_clearance_ckd_adjust_flag"] is True
          and by_cid["zoledronic_acid"]["parent_only_prediction"]["inferred_ionic_class"] == "neutral")

    check("7. Live Phase-I scanner: gefitinib (1 T1 hidden trap + 1 T2), erlotinib (0 T1 + 2 T2), afatinib [C@H] invariant (0 T1 + 1 T2), lapatinib (0 T1 + 1 T2)",
          by_cid["gefitinib"]["phase1_prometabolite_prediction"]["n_tier1_hidden_traps"] == 1
          and by_cid["gefitinib"]["phase1_prometabolite_prediction"]["n_tier2_oxidative_watches"] == 1
          and by_cid["gefitinib"]["phase1_prometabolite_prediction"]["effective_risk_tier"] == "HIGH_RISK_PHASE1_PRODRUG_METABOLIC_TRAP"
          and by_cid["erlotinib"]["phase1_prometabolite_prediction"]["n_tier1_hidden_traps"] == 0
          and by_cid["erlotinib"]["phase1_prometabolite_prediction"]["n_tier2_oxidative_watches"] == 2
          and by_cid["afatinib"]["phase1_prometabolite_prediction"]["n_tier1_hidden_traps"] == 0
          and by_cid["afatinib"]["phase1_prometabolite_prediction"]["n_tier2_oxidative_watches"] == 1
          and by_cid["afatinib"]["phase1_prometabolite_prediction"]["connectivity_vs_isomeric_invariant"] is True
          and by_cid["lapatinib"]["phase1_prometabolite_prediction"]["n_tier2_oxidative_watches"] == 1
          and by_cid["sorafenib"]["phase1_prometabolite_prediction"]["n_tier1_hidden_traps"] == 0)

    xref_ids = {x["id"] for x in doc["oscc_pharmacology_triage"]["cross_referenced_existing_corpus_compounds"]}
    pt_ids = {p["id"] for p in doc["oscc_pharmacology_triage"]["inorganic_platinum_clinical_boundaries"]}
    check("8. Existing OSCC drugs (incl. toceranib, fluorouracil, capecitabine) cross-referenced (0 duplication) & cisplatin/carboplatin bounded",
          {"toceranib", "fluorouracil", "capecitabine", "piroxicam", "meloxicam", "robenacoxib"}.issubset(xref_ids)
          and len(xref_ids & set(by_cid.keys())) == 0
          and pt_ids == {"cisplatin", "carboplatin"})

    tr = doc["geo_feline_oscc_transcriptomics"]
    core_expr = [g for g in tr["baseline_expression_panel"] if g["role_group"] == "1_OSCC_Core_Target"]
    lit_manifest_doc = doc.get("verified_literature_manifest", {})
    lit_keys = set(lit_manifest_doc.keys())
    lit_meta_ok = all(
        isinstance(v, dict)
        and bool((v.get("title") or "").strip())
        and bool((v.get("first_author") or "").strip())
        and bool((v.get("pubdate") or "").strip())
        and bool((v.get("source") or "").strip())
        for v in lit_manifest_doc.values()
    )
    geo_queries = tr.get("queries_executed", [])
    geo_meta_ok = (
        len(geo_queries) == 2
        and geo_queries[0]["total_gds_records_returned"] == 27
        and geo_queries[1]["total_gds_records_returned"] == 2
        and isinstance(geo_queries[0].get("warninglist"), dict)
        and bool(geo_queries[0].get("querytranslation"))
    )
    cited_md_pmids = set(re.findall(r"PMID:(\d+)", doc_path.read_text(encoding="utf-8")))
    cited_json_pmids = set(re.findall(r"PMID:(\d+)", json_path.read_text(encoding="utf-8")))
    pmids_verified_ok = (
        len(lit_keys) == 15
        and lit_meta_ok
        and cited_md_pmids.issubset(lit_keys)
        and cited_json_pmids.issubset(lit_keys)
        and "22270301" not in lit_keys
    )
    check("9. GEO audit (27 Q1 records, GSE287276 n=19 & GSE277930 n=1, 7/7 >=10 cts in 19/19) & 100% PubMed citation manifest verification",
          geo_meta_ok
          and tr["q1_record_breakdown"]["total_gds_records"] == 27
          and tr["eligible_series_provenance"]["GSE287276"]["n_biological_cats"] == 19
          and tr["eligible_series_provenance"]["GSE277930"]["n_biological_cats"] == 1
          and len(core_expr) == 7
          and all(g["gse287276_day1_pretreatment_n19_cats"]["detected_ge10_counts_n"] == 19 for g in core_expr)
          and pmids_verified_ok,
          f"cited_pmids={len(cited_md_pmids | cited_json_pmids)}, manifest={len(lit_keys)}")

    if (p1d_cache / "oscc_orthologs_4species.json").exists() and (liver_cache / "Felis_catus_9.0.104.gtf.gz").exists():
        import shutil
        import tempfile

        rebuilt = build_oscc_artifact(p1d_cache, liver_cache)
        rebuilt_bytes = (json.dumps(rebuilt, indent=2) + "\n").encode("utf-8")
        neg_missing_xref_caught = False
        neg_partial_xref_caught = False
        with tempfile.TemporaryDirectory() as tmpd:
            tmp_cache = Path(tmpd)
            for p_src in p1d_cache.iterdir():
                if p_src.is_file() and p_src.name != "oscc_ncbi_gene_xrefs.json":
                    shutil.copy2(p_src, tmp_cache / p_src.name)
            try:
                _quantify_cached_oscc_transcriptomics(tmp_cache, liver_cache)
            except RuntimeError as exc:
                neg_missing_xref_caught = "NCBI Gene symbol verification" in str(exc)
            partial = json.loads((p1d_cache / "oscc_ncbi_gene_xrefs.json").read_text(encoding="utf-8"))
            partial.pop("101092304", None)
            (tmp_cache / "oscc_ncbi_gene_xrefs.json").write_text(json.dumps(partial), encoding="utf-8")
            try:
                _quantify_cached_oscc_transcriptomics(tmp_cache, liver_cache)
            except RuntimeError as exc:
                neg_partial_xref_caught = "Missing NCBI Gene symbol verification record" in str(exc)
        check("10. Cached full rebuild reproduces `data/feline-oscc-triage.json` byte-for-byte & rejects missing/partial Entrez xrefs",
              json_path.read_bytes() == rebuilt_bytes and neg_missing_xref_caught and neg_partial_xref_caught,
              f"bytes={len(rebuilt_bytes)}, missing_rejected={neg_missing_xref_caught}, partial_rejected={neg_partial_xref_caught}")

    total = passed + failed
    print(f"\nSELFTEST {'PASSED' if failed == 0 else 'FAILED'} ({passed}/{total})")
    return 0 if failed == 0 else 1


def main() -> int:
    ap = argparse.ArgumentParser(description="Project 1d — Feline OSCC Target Genomics, Primary RNA-seq & Oncology Triage")
    ap.add_argument("--rebuild", action="store_true", help="Rebuild JSON and Markdown from cached NCBI/GEO/PubChem files")
    ap.add_argument("--selftest", action="store_true", help="Run standalone offline + cached verification suite")
    ap.add_argument("--p1d-cache", type=Path, default=DEFAULT_P1D_CACHE)
    ap.add_argument("--liver-cache", type=Path, default=DEFAULT_LIVER_CACHE)
    ap.add_argument("--out-json", type=Path, default=DEFAULT_OUT_JSON)
    ap.add_argument("--out-doc", type=Path, default=DEFAULT_OUT_DOC)
    args = ap.parse_args()

    if args.rebuild or (not args.selftest):
        artifact = build_oscc_artifact(args.p1d_cache, args.liver_cache)
        json_bytes = (json.dumps(artifact, indent=2) + "\n").encode("utf-8")
        md_bytes = render_markdown(artifact).encode("utf-8")
        args.out_json.write_bytes(json_bytes)
        args.out_doc.write_bytes(md_bytes)
        print(f"[OK] Wrote {args.out_json} ({len(json_bytes):,} bytes, LF)")
        print(f"[OK] Wrote {args.out_doc} ({len(md_bytes):,} bytes, LF)")

    if args.selftest or args.rebuild:
        return selftest(args.out_json, args.out_doc, args.p1d_cache, args.liver_cache)
    return 0


if __name__ == "__main__":
    sys.exit(main())
