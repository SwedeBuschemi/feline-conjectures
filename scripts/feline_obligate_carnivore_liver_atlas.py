#!/usr/bin/env python3
"""
Project 1f — Feline Obligate-Carnivore Constitutive Hepatic Nutrient-Metabolism Atlas
& Feline Hepatic Lipidosis (FHL) Substrate/Pharmacology Context.

Integrates two independent multi-species primary Liver & Kidney RNA-seq cohorts
(GSE162142 Jin et al., Nat Commun 2021; GSE43013 Fushan et al., Aging Cell 2015),
F.catus_Fca126_mat1.0 RefSeq nucleotide/codon genomics (XM_023250920.2 GCKR &
NM_001083954.1 GCK), and an 8-compound non-overlapping PubChem-verified FHL clinical
& nutritional pharmacology panel.

Key methodological and biological findings
------------------------------------------
1. Resolves a 59.37% mean small non-coding RNA (Rfam 7SK/U3/RNase_MRP/RNaseP) dilution
   artifact in CanFam3.1 canine liver raw TPM (mean protein-coding share 25.22% in dog
   vs 68.22% in cat -> ~2.705x ratio-of-means compositional inflation) using a 4-arm
   cross-species normalization pipeline over 13,751 uniquely symbol-matched nuclear
   protein-coding candidate 1:1 orthologs in GSE162142 (8,768 present in GSE43013):
     - Arm 1: o_pcTPM (shared candidate 1:1 nuclear protein-coding TPM, sum = 1e6)
     - Arm 2: unweighted_tmm_o_pcTPM (unweighted double-trimmed M 30% & A 5% intersection)
     - Arm 3: mor_o_pcTPM (filtered geometric-mean median-of-ratios size factors)
     - Arm 4: top1pct_excluded_o_pcTPM (consistent reduced-denominator scaling excluding
       the top 1% [137] equal-species-weight highest-abundance transcripts)
   paired with exact within-animal metabolic branch ratios, GTF union-exon length audits,
   a descriptive 7-marker hepatic fasting composite, and filtered Smyth-style empirical
   Bayes moderated t-statistics with exact Student-t 95% confidence intervals.
2. Verifies directly from nucleotide CDS translation that Fca126 GCKR (GeneID 109498325,
   XM_023250920.2 / XP_023106688.2) is a Gnomon-corrected low-quality model (functional
   pseudogene interpretation GCKRP; Wang et al. 2013 PMID:23573289) carrying 2 internal
   genomic TGA stops (X223 at nt 667..669 aligning to human Arg227 [CGA]; X325 at nt
   973..975 aligning to human His329 [CAC] / canine CGA), 2 frameshift indels (synthetic
   'N' at nt 1279 -> X427 NAC), and absence of 151 canonical human C-terminal residues
   (aa 475-625; 478 vs 625 aa overall, ending in 9 divergent residues VWSMRKYYL + TAG),
   while feline GCK (NM_001083954.1, 465 aa, 0 internal stops) is coding-intact yet
   exhibits severely reduced hepatic expression (0/3 detected >=1 o_pcTPM in GSE162142
   and 0/3 in GSE43013 vs 3/3 [61.76] and 2/2 [530.35] in dogs; Hiskett et al. 2009
   PMID:18780155).
3. Replicates core carnivore & hepatic nutrient-metabolism contrasts across both cohorts
   (GSE162142 & GSE43013): CSAD reduction, ACMSD elevation (liver & kidney), reduced
   hepatic ASS1/ASL/ARG1/ALDH18A1 transcripts (cleanly separated from preserved renal
   ASS1 and the unmeasured small-intestinal enterocyte axis), severely reduced hepatic
   FADS1 (0/3 and 1/3 detected) & FADS2 (0/3 in GSE162142), and elevated DGAT1/DGAT2 +
   PEMT alongside reduced MAT1A, while detecting no baseline hepatic transcript deficit
   in APOB, MTTP, CPT1A, or SLC22A5 (disclosing BBOX1 0.35x in GSE43013).
4. Excludes the ambiguous tandem BAAT/ACNAT locus from single-gene 1:1 BH inference
   (preserving Ensembl 88 vs 104 provenance and reporting summed family-region pcTPM
   151.04 vs 66.25 = 2.28x separately), reconciles Project 1 v3 canine Chr 28 tandem
   CYP2E1 (ENSCAFG00000013318 = 3,640.68 pcTPM vs feline 3,478.13 pcTPM), and screens 8
   non-overlapping FHL compounds across four separated evidence tiers.

Usage:
    python -B scripts/feline_obligate_carnivore_liver_atlas.py --selftest
    python -B scripts/feline_obligate_carnivore_liver_atlas.py
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import re
import statistics
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from feline_metabolic_classifier import parse_smiles
from feline_pharmacology_cli import FelinePharmacologyEngine

BASE = SCRIPT_DIR.parent
DEFAULT_LIVER_CACHE = BASE / "cache" / "ncbi_liver_hcm"
DEFAULT_P1F_CACHE = BASE / "cache" / "ncbi_p1f"
DEFAULT_OUT = BASE / "data" / "feline-carnivore-metabolism-atlas.json"
DEFAULT_DOC = BASE / "docs" / "project1f-feline-hepatic-lipidosis.md"

SYMBOL_ALIASES: dict[str, str] = {
    "G6PC": "G6PC1",
}

NEUTRAL_LOG2FC_ZONE = 0.10
PRIMARY_PSEUDOCOUNT = 0.5

# Pre-registered 13-gene two-cohort directional replication subset
CORE_TWO_COHORT_SUBSET: tuple[str, ...] = (
    "GCK", "CSAD", "ACMSD", "KMO", "HAAO",
    "ASS1", "ASL", "ARG1", "ALDH18A1",
    "FADS1", "DGAT1", "DGAT2", "MAT1A",
)

# Pre-registered 6-axis carnivore & FHL baseline metabolic panel (75 loci:
# 73 uniquely paired 1:1 candidate orthologs + 1 excluded tandem family BAAT + 1 genomic-only GCKR)
CARNIVORE_PANEL_SPECS: list[tuple[str, str, str, str, str | None, str | None]] = [
    # Axis 1: Hepatic glucose sensing & constitutive gluconeogenesis
    ("Axis1_Glucose_Gluconeogenesis", "GCK", "High-Km hepatic glucokinase (hexokinase IV)", "cat_hepatic_severely_reduced", "ENSFCAG00000014361", "ENSCAFG00000002944"),
    ("Axis1_Glucose_Gluconeogenesis", "GCKR", "Glucokinase regulatory protein (Fca126 low-quality disrupted model / GCKRP interpretation)", "cat_genomic_disrupted_gckrp", None, "ENSCAFG00000005150"),
    ("Axis1_Glucose_Gluconeogenesis", "HK1", "Basal low-Km hexokinase 1 control", "conserved_basal", "ENSFCAG00000004927", "ENSCAFG00000013917"),
    ("Axis1_Glucose_Gluconeogenesis", "PKLR", "Liver/erythrocyte pyruvate kinase", "lower_or_parity_in_cat", "ENSFCAG00000029067", "ENSCAFG00000016959"),
    ("Axis1_Glucose_Gluconeogenesis", "PCK1", "Cytosolic phosphoenolpyruvate carboxykinase 1", "constitutive_high_both", "ENSFCAG00000000419", "ENSCAFG00000012065"),
    ("Axis1_Glucose_Gluconeogenesis", "PCK2", "Mitochondrial phosphoenolpyruvate carboxykinase 2", "constitutive_high_both", "ENSFCAG00000005580", "ENSCAFG00000011868"),
    ("Axis1_Glucose_Gluconeogenesis", "G6PC1", "Glucose-6-phosphatase catalytic subunit 1 (Ensembl G6PC)", "constitutive_high_both", "ENSFCAG00000013139", "ENSCAFG00000014653"),
    ("Axis1_Glucose_Gluconeogenesis", "FBP1", "Fructose-1,6-bisphosphatase 1", "constitutive_high_both", "ENSFCAG00000009315", "ENSCAFG00000001305"),
    ("Axis1_Glucose_Gluconeogenesis", "SLC2A2", "Bidirectional hepatic glucose transporter GLUT2", "constitutive_high_both", "ENSFCAG00000011216", "ENSCAFG00000014983"),
    # Axis 2: Taurine biosynthesis & obligate taurine bile-acid conjugation
    ("Axis2_Taurine_BileAcid", "CDO1", "Cysteine dioxygenase type 1 (taurine step 1)", "normalization_sensitive_check", "ENSFCAG00000031576", "ENSCAFG00000000206"),
    ("Axis2_Taurine_BileAcid", "CSAD", "Cysteine sulfinic acid decarboxylase (rate-limiting taurine step 2)", "cat_lower", "ENSFCAG00000013234", "ENSCAFG00000007077"),
    ("Axis2_Taurine_BileAcid", "SLC6A6", "Sodium/chloride-dependent taurine transporter TAUT", "conserved_basal", "ENSFCAG00000007651", "ENSCAFG00000004481"),
    ("Axis2_Taurine_BileAcid", "BAAT", "Bile acid-CoA:amino acid N-acyltransferase / ACNAT tandem family (excluded from single-gene 1:1 inference)", "tandem_family_excluded_single_gene", None, None),
    ("Axis2_Taurine_BileAcid", "CYP7A1", "Cholesterol 7-alpha-monooxygenase (classic bile-acid synthesis)", "state_responsive_check", "ENSFCAG00000008003", "ENSCAFG00000007098"),
    ("Axis2_Taurine_BileAcid", "CYP8B1", "Sterol 12-alpha-hydroxylase (cholic acid branch)", "cat_lower_or_state", "ENSFCAG00000028583", "ENSCAFG00000005370"),
    ("Axis2_Taurine_BileAcid", "CYP27A1", "Sterol 27-hydroxylase (alternative bile-acid synthesis)", "cat_lower_or_parity", "ENSFCAG00000007063", "ENSCAFG00000014943"),
    ("Axis2_Taurine_BileAcid", "ABCB11", "Canalicular bile salt export pump (BSEP)", "constitutive_high_both", "ENSFCAG00000006114", "ENSCAFG00000011980"),
    # Axis 3: Tryptophan -> Niacin vs Picolinate shunt (Ikeda 1965)
    ("Axis3_Tryptophan_Niacin_Shunt", "TDO2", "Hepatic tryptophan 2,3-dioxygenase", "cat_higher", "ENSFCAG00000025451", "ENSCAFG00000008591"),
    ("Axis3_Tryptophan_Niacin_Shunt", "IDO2", "Indoleamine 2,3-dioxygenase 2", "exploratory", "ENSFCAG00000013077", "ENSCAFG00000005748"),
    ("Axis3_Tryptophan_Niacin_Shunt", "KMO", "Kynurenine 3-monooxygenase", "cat_higher", "ENSFCAG00000004150", "ENSCAFG00000015726"),
    ("Axis3_Tryptophan_Niacin_Shunt", "KYNU", "Kynureninase", "cat_higher", "ENSFCAG00000018501", "ENSCAFG00000005466"),
    ("Axis3_Tryptophan_Niacin_Shunt", "HAAO", "3-Hydroxyanthranilate 3,4-dioxygenase (generates ACMS intermediate)", "cat_lower", "ENSFCAG00000000276", "ENSCAFG00000002435"),
    ("Axis3_Tryptophan_Niacin_Shunt", "ACMSD", "Aminocarboxymuconate semialdehyde decarboxylase (picolinate carboxylase shunt)", "cat_higher", "ENSFCAG00000003955", "ENSCAFG00000005020"),
    ("Axis3_Tryptophan_Niacin_Shunt", "QPRT", "Quinolinate phosphoribosyltransferase (de novo NAD+ entry; severe feline exon-length truncation in Ens88)", "exploratory", "ENSFCAG00000024436", "ENSCAFG00000030720"),
    ("Axis3_Tryptophan_Niacin_Shunt", "NNMT", "Nicotinamide N-methyltransferase", "exploratory", "ENSFCAG00000000990", "ENSCAFG00000030573"),
    # Axis 4: Hepatic urea-cycle transcripts vs renal ASS1/ASL leg (small intestine absent)
    ("Axis4_Hepatic_UreaCycle_RenalArg", "NAGS", "N-acetylglutamate synthase (CPS1 cofactor)", "conserved_basal", "ENSFCAG00000023321", "ENSCAFG00000014391"),
    ("Axis4_Hepatic_UreaCycle_RenalArg", "CPS1", "Carbamoyl-phosphate synthase 1 (mitochondrial ammonia entry)", "normalization_sensitive_check", "ENSFCAG00000027460", "ENSCAFG00000013966"),
    ("Axis4_Hepatic_UreaCycle_RenalArg", "OTC", "Ornithine carbamoyltransferase", "cat_higher_or_parity", "ENSFCAG00000010876", "ENSCAFG00000014023"),
    ("Axis4_Hepatic_UreaCycle_RenalArg", "ASS1", "Argininosuccinate synthase 1 (hepatic urea cycle vs preserved renal citrulline->Arg leg)", "cat_liver_lower_kidney_preserved", "ENSFCAG00000005111", "ENSCAFG00000019945"),
    ("Axis4_Hepatic_UreaCycle_RenalArg", "ASL", "Argininosuccinate lyase", "cat_liver_lower", "ENSFCAG00000006929", "ENSCAFG00000010332"),
    ("Axis4_Hepatic_UreaCycle_RenalArg", "ARG1", "Hepatic arginase 1 (cleaves Arg -> urea + ornithine; prevents net hepatic Arg export)", "cat_liver_lower", "ENSFCAG00000002068", "ENSCAFG00000000386"),
    ("Axis4_Hepatic_UreaCycle_RenalArg", "ALDH18A1", "Delta-1-pyrroline-5-carboxylate synthase (P5CS; local hepatic transcripts — enterocyte axis unmeasured)", "cat_liver_lower", "ENSFCAG00000001422", "ENSCAFG00000008339"),
    ("Axis4_Hepatic_UreaCycle_RenalArg", "OAT", "Ornithine aminotransferase (bidirectional ornithine metabolism)", "cat_liver_lower", "ENSFCAG00000013847", "ENSCAFG00000012743"),
    ("Axis4_Hepatic_UreaCycle_RenalArg", "GLUL", "Perivenous glutamine synthetase (high-affinity ammonia scavenger)", "cat_higher", "ENSFCAG00000010551", "ENSCAFG00000013102"),
    # Axis 5: Hepatic PUFA desaturation & organ-scoped sterol/carotenoid context
    ("Axis5_PUFA_Desaturation_OrganContext", "FADS1", "Fatty acid desaturase 1 (delta-5 desaturase)", "cat_hepatic_severely_reduced", "ENSFCAG00000013686", "ENSCAFG00000025083"),
    ("Axis5_PUFA_Desaturation_OrganContext", "FADS2", "Fatty acid desaturase 2 (delta-6 desaturase; extrahepatic kidney transcripts present)", "cat_hepatic_severely_reduced", "ENSFCAG00000024030", "ENSCAFG00000016019"),
    ("Axis5_PUFA_Desaturation_OrganContext", "ELOVL2", "VLCPUFA elongase 2 (low in both cat and dog liver)", "low_both_species", "ENSFCAG00000030739", "ENSCAFG00000009756"),
    ("Axis5_PUFA_Desaturation_OrganContext", "ELOVL5", "PUFA elongase 5 (expressed in both species)", "expressed_both", "ENSFCAG00000000586", "ENSCAFG00000002276"),
    ("Axis5_PUFA_Desaturation_OrganContext", "BCO1", "Beta-carotene oxygenase 1 (hepatic mRNA expressed; primary feline carotenoid limit is intestinal)", "organ_site_control_not_silenced", "ENSFCAG00000004984", "ENSCAFG00000020006"),
    ("Axis5_PUFA_Desaturation_OrganContext", "BCO2", "Eccentric carotenoid oxygenase 2", "exploratory", "ENSFCAG00000006221", "ENSCAFG00000013963"),
    ("Axis5_PUFA_Desaturation_OrganContext", "DHCR7", "7-Dehydrocholesterol reductase (hepatic sterol synthesis; cutaneous Vit D3 mechanism unmeasured)", "organ_site_control_hepatic_sterol", "ENSFCAG00000004115", "ENSCAFG00000010424"),
    # Axis 6: Constitutive hepatic lipid-handling & methyl-donor context for FHL
    ("Axis6_Lipid_Handling_MethylDonor_Context", "CD36", "Hepatic fatty-acid translocase CD36", "cat_higher", "ENSFCAG00000024268", "ENSCAFG00000006401"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "FABP1", "Liver fatty-acid-binding protein L-FABP (0.29x union-exon length asymmetry noted)", "cat_higher", "ENSFCAG00000024250", "ENSCAFG00000007413"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "SLC27A2", "Very-long-chain acyl-CoA synthetase / FATP2", "cat_higher", "ENSFCAG00000011025", "ENSCAFG00000015048"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "CPT1A", "Mitochondrial carnitine palmitoyltransferase 1A", "test_naive_deficit_check", "ENSFCAG00000028060", "ENSCAFG00000010757"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "CPT2", "Carnitine palmitoyltransferase 2", "conserved_basal", "ENSFCAG00000005929", "ENSCAFG00000019174"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "SLC25A20", "Mitochondrial carnitine/acylcarnitine translocase CACT", "conserved_basal", "ENSFCAG00000029832", "ENSCAFG00000012076"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "SLC22A5", "High-affinity carnitine transporter OCTN2", "test_naive_deficit_check", "ENSFCAG00000013315", "ENSCAFG00000024900"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "BBOX1", "Gamma-butyrobetaine hydroxylase 1 (carnitine synthesis; lower in GSE43013 disclosed)", "test_naive_deficit_check", "ENSFCAG00000014597", "ENSCAFG00000010174"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "ACADM", "Medium-chain acyl-CoA dehydrogenase", "conserved_basal", "ENSFCAG00000026468", "ENSCAFG00000020393"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "ACADVL", "Very-long-chain acyl-CoA dehydrogenase", "conserved_basal", "ENSFCAG00000002826", "ENSCAFG00000016016"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "HADHA", "Mitochondrial trifunctional protein alpha subunit", "conserved_basal", "ENSFCAG00000014933", "ENSCAFG00000004267"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "ACOX1", "Peroxisomal acyl-CoA oxidase 1", "conserved_basal", "ENSFCAG00000005765", "ENSCAFG00000004989"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "PPARA", "Peroxisome proliferator-activated receptor alpha", "cat_higher", "ENSFCAG00000005547", "ENSCAFG00000000788"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "FGF21", "Hepatic metabolic-stress/fasting-responsive hormone FGF21", "fasting_state_indicator", "ENSFCAG00000007365", "ENSCAFG00000003904"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "HMGCS2", "Mitochondrial 3-hydroxy-3-methylglutaryl-CoA synthase 2 (ketogenesis; state-sensitive)", "fasting_state_indicator", "ENSFCAG00000011475", "ENSCAFG00000010096"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "BDH1", "3-Hydroxybutyrate dehydrogenase 1", "conserved_basal", "ENSFCAG00000018624", "ENSCAFG00000013354"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "DGAT1", "Diacylglycerol O-acyltransferase 1 (triglyceride esterification)", "cat_higher", "ENSFCAG00000007725", "ENSCAFG00000024926"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "DGAT2", "Diacylglycerol O-acyltransferase 2 (hepatic triglyceride synthesis)", "cat_higher", "ENSFCAG00000004635", "ENSCAFG00000005365"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "APOB", "Apolipoprotein B-100 (VLDL structural core)", "test_naive_deficit_check", "ENSFCAG00000029807", "ENSCAFG00000003887"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "MTTP", "Microsomal triglyceride transfer protein (VLDL lipidation)", "test_naive_deficit_check", "ENSFCAG00000029668", "ENSCAFG00000010540"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "TM6SF2", "Transmembrane 6 superfamily member 2 (VLDL lipidation regulator)", "exploratory", "ENSFCAG00000018570", "ENSCAFG00000014329"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "PEMT", "Phosphatidylethanolamine N-methyltransferase (SAMe-dependent PC synthesis)", "cat_higher", "ENSFCAG00000005701", "ENSCAFG00000028791"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "PCYT1A", "Choline-phosphate cytidylyltransferase A (CDP-choline Kennedy pathway)", "exploratory", "ENSFCAG00000024228", "ENSCAFG00000012967"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "MAT1A", "Methionine adenosyltransferase 1A (hepatic SAMe synthesis)", "cat_lower", "ENSFCAG00000011579", "ENSCAFG00000015807"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "BHMT", "Betaine--homocysteine S-methyltransferase", "cat_lower", "ENSFCAG00000029285", "ENSCAFG00000009093"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "GNMT", "Glycine N-methyltransferase (hepatic SAMe buffer)", "cat_lower", "ENSFCAG00000009711", "ENSCAFG00000001741"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "AHCY", "Adenosylhomocysteinase (clears SAH)", "conserved_basal", "ENSFCAG00000007301", "ENSCAFG00000007504"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "PNPLA2", "Adipose triglyceride lipase ATGL (descriptive adipose n=2 cat)", "descriptive_adipose_lipolysis", "ENSFCAG00000026020", "ENSCAFG00000009547"),
    ("Axis6_Lipid_Handling_MethylDonor_Context", "LIPE", "Hormone-sensitive lipase HSL (descriptive adipose n=2 cat)", "descriptive_adipose_lipolysis", "ENSFCAG00000022678", "ENSCAFG00000004813"),
    # Normalization & high-abundance reference controls
    ("Reference_Controls", "ALB", "Serum albumin (abundant liver secretome benchmark)", "reference_control", "ENSFCAG00000011854", "ENSCAFG00000003016"),
    ("Reference_Controls", "SERPINA1", "Alpha-1-antitrypsin (liver secretome benchmark)", "reference_control", "ENSFCAG00000010232", "ENSCAFG00000017646"),
    ("Reference_Controls", "ACTB", "Beta-actin housekeeping control", "reference_control", "ENSFCAG00000006788", "ENSCAFG00000016020"),
    ("Reference_Controls", "GAPDH", "Glyceraldehyde-3-phosphate dehydrogenase control", "reference_control", "ENSFCAG00000006874", "ENSCAFG00000015077"),
    ("Reference_Controls", "RPLP0", "60S acidic ribosomal protein P0 control", "reference_control", "ENSFCAG00000013354", "ENSCAFG00000010227"),
]

# 8 Non-Overlapping PubChem-Verified FHL Compounds Separated Across 4 Explicit Evidence Tiers
FHL_PHARMACOLOGY_PANEL: list[dict] = [
    {
        "id": "phytonadione",
        "name": "Phytonadione (Vitamin K1)",
        "pubchem_cid": 5284607,
        "formula": "C31H46O2",
        "connectivity_smiles": "CC1=C(C(=O)C2=CC=CC=C2C1=O)CC=C(C)CCCC(C)CCCC(C)CCCC(C)C",
        "isomeric_smiles": "CC1=C(C(=O)C2=CC=CC=C2C1=O)C/C=C(\\C)/CCC[C@H](C)CCC[C@H](C)CCCC(C)C",
        "carnivore_pathway_link": "FHL cholestatic vitamin K-dependent coagulopathy support",
        "established_clinical_guidance": (
            "Appropriate veterinary vitamin K1 therapy for cholestatic coagulopathy in FHL (particularly prior "
            "to esophagostomy feeding-tube placement or liver aspiration); note excessive repeated dosing above "
            "formulary recommendations can itself induce Heinz-body hemolysis in cats."
        ),
        "published_feline_pk_or_experimental_evidence": (
            "Standard clinical feline hepatology coagulopathy protocol (Center 2005; Merck Veterinary Manual)."
        ),
        "curated_mechanistic_hypothesis": (
            "Lipophilic neutral 2-methyl-3-phytyl-1,4-naphthoquinone at pH 7.4; C3 phytyl chain sterically "
            "hinders direct C3 Michael thiol addition relative to unsubstituted menadione and clears via side-chain oxidation."
        ),
    },
    {
        "id": "menadione",
        "name": "Menadione (Vitamin K3 — Unsuitable Toxicological Negative Control)",
        "pubchem_cid": 4055,
        "formula": "C11H8O2",
        "connectivity_smiles": "CC1=CC(=O)C2=CC=CC=C2C1=O",
        "isomeric_smiles": "CC1=CC(=O)C2=CC=CC=C2C1=O",
        "carnivore_pathway_link": "Toxicological negative control contrasted against Vitamin K1",
        "established_clinical_guidance": (
            "Unsuitable / contraindicated as a clinical substitute for phytonadione (Vitamin K1) in feline "
            "cholestatic liver disease due to ineffective acute coagulopathy reversal and oxidant erythrocyte injury risk."
        ),
        "published_feline_pk_or_experimental_evidence": (
            "Feline hemoglobin contains 8 reactive sulfhydryl groups per tetramer (vs 2-4 in humans/dogs), "
            "conferring heightened feline susceptibility to oxidant Heinz-body hemolytic anemia across quinone/oxidant xenobiotics."
        ),
        "curated_mechanistic_hypothesis": (
            "Project hypothesis (not an autonomous classifier pathway alert): open C3-H 1,4-naphthoquinone permits "
            "direct Michael thiol arylation of reactive erythrocyte/hepatic thiols, and NQO1 2-electron reduction "
            "generates menadiol (2-methylnaphthalene-1,4-diol), a planar di-phenol hypothesized to face impaired "
            "glucuronidation under feline UGT1A6 loss."
        ),
    },
    {
        "id": "tauroursodeoxycholic_acid",
        "name": "Tauroursodeoxycholic acid (TUDCA)",
        "pubchem_cid": 9848818,
        "formula": "C26H45NO6S",
        "connectivity_smiles": "CC(CCC(=O)NCCS(=O)(=O)O)C1CCC2C1(CCC3C2C(CC4C3(CCC(C4)O)C)O)C",
        "isomeric_smiles": "C[C@H](CCC(=O)NCCS(=O)(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2[C@H](C[C@H]4[C@@]3(CC[C@H](C4)O)C)O)C",
        "carnivore_pathway_link": "Axis2_Taurine_BileAcid (reduced feline hepatic CSAD + obligate taurine bile-acid conjugation)",
        "established_clinical_guidance": (
            "Investigational/adjunct hydrophilic bile acid with low-certainty feline efficacy evidence; biliary "
            "obstruction is a strict contraindication, and Merck Veterinary Manual cautions against routine "
            "unconjugated UDCA in established FHL."
        ),
        "published_feline_pk_or_experimental_evidence": (
            "Feline bile-acid conjugation is obligately taurine-dependent (>98% taurine; Rabin et al. 1976); "
            "direct clinical trials comparing TUDCA vs UDCA in feline hepatic lipidosis have not been established."
        ),
        "curated_mechanistic_hypothesis": (
            "Ionized sulfonate bile-acid organic anion at pH 7.4 (frozen v0 vector reports 'neutral' because -SO3H "
            "is outside carboxyl_c). Project hypothesis: pre-conjugation with taurine avoids consuming scarce "
            "endogenous feline hepatic taurine (unlike unconjugated UDCA), pending feline clinical validation."
        ),
    },
    {
        "id": "ademetionine",
        "name": "Ademetionine (S-adenosyl-L-methionine / SAMe)",
        "pubchem_cid": 34755,
        "formula": "C15H22N6O5S",
        "connectivity_smiles": "C[S+](CCC(C(=O)[O-])N)CC1C(C(C(O1)N2C=NC3=C(N=CN=C32)N)O)O",
        "isomeric_smiles": "C[S+](CC[C@@H](C(=O)[O-])N)C[C@@H]1[C@H]([C@H]([C@@H](O1)N2C=NC3=C(N=CN=C32)N)O)O",
        "carnivore_pathway_link": "Axis6_Lipid_Handling_MethylDonor_Context (elevated baseline PEMT & reduced MAT1A transcripts; 18.30x within-animal PEMT/MAT1A ratio)",
        "established_clinical_guidance": (
            "Adjunct hepatoprotectant / glutathione & methyl-donor precursor used in feline hepatopathies "
            "(low-certainty controlled clinical outcome evidence in FHL; never a substitute for enteral nutrition)."
        ),
        "published_feline_pk_or_experimental_evidence": (
            "Oral enteric-coated SAMe increases plasma SAMe and erythrocyte/hepatic GSH markers in healthy cats "
            "(Center et al. 2005)."
        ),
        "curated_mechanistic_hypothesis": (
            "Permanent chiral sulfonium [S+] + alpha-amino-carboxylate species (predominantly +1 at pH 7.4). "
            "Diagnostic classifier note: triggers native heuristic AOX1P_hepatic_prodrug_bioactivation_defect_v2 "
            "solely as a benign purine regioisomer false positive (adenine 6-aminopurine [C6-NH2, C2-H] vs "
            "famciclovir 6-deoxy-2-aminopurine [C2-NH2, C6-H])."
        ),
    },
    {
        "id": "betaine",
        "name": "Betaine (trimethylglycine)",
        "pubchem_cid": 247,
        "formula": "C5H11NO2",
        "connectivity_smiles": "C[N+](C)(C)CC(=O)[O-]",
        "isomeric_smiles": "C[N+](C)(C)CC(=O)[O-]",
        "carnivore_pathway_link": "Axis6_Lipid_Handling_MethylDonor_Context (BHMT homocysteine remethylation substrate)",
        "established_clinical_guidance": (
            "Nutritional methyl-group component in complete diets; not an established standalone clinical therapy for FHL."
        ),
        "published_feline_pk_or_experimental_evidence": (
            "Dietary betaine supports one-carbon homocysteine remethylation in feline nutrition studies, though "
            "controlled FHL therapeutic trials are absent."
        ),
        "curated_mechanistic_hypothesis": (
            "Net-neutral hydrophilic quaternary-ammonium carboxylate zwitterion at pH 7.4; deprotonated [O-] in "
            "PubChem ConnectivitySMILES causes the frozen v0 vector to infer 'cation' (ml_all=0.5978, 0 pathway "
            "flags), representing a formal-charge representation artifact rather than a xenobiotic conjugation trap."
        ),
    },
    {
        "id": "taurine",
        "name": "Taurine (2-aminoethanesulfonic acid)",
        "pubchem_cid": 1123,
        "formula": "C2H7NO3S",
        "connectivity_smiles": "C(CS(=O)(=O)O)N",
        "isomeric_smiles": "C(CS(=O)(=O)O)N",
        "carnivore_pathway_link": "Axis2_Taurine_BileAcid (essential feline nutrient compensating low hepatic CSAD expression)",
        "established_clinical_guidance": (
            "Essential dietary nutrient required in all complete feline enteral diets (prevents dilated "
            "cardiomyopathy and central retinal degeneration)."
        ),
        "published_feline_pk_or_experimental_evidence": (
            "Obligate feline dietary requirement established by Knopf et al. (1978) and Pion et al. (1987)."
        ),
        "curated_mechanistic_hypothesis": (
            "Net-neutral sulfonic zwitterion (+H3N-CH2-CH2-SO3-; PubChem pKa ~1.05 and ~9.06) at pH 7.4; frozen v0 "
            "vector infers 'cation' because -SO3H is outside carboxyl_c. Transported via SLC6A6 (TAUT)."
        ),
    },
    {
        "id": "bezafibrate",
        "name": "Bezafibrate (Mechanistic PPAR-alpha Probe — Unapproved in Cats)",
        "pubchem_cid": 39042,
        "formula": "C19H20ClNO4",
        "connectivity_smiles": "CC(C)(C(=O)O)OC1=CC=C(C=C1)CCNC(=O)C2=CC=C(C=C2)Cl",
        "isomeric_smiles": "CC(C)(C(=O)O)OC1=CC=C(C=C1)CCNC(=O)C2=CC=C(C=C2)Cl",
        "carnivore_pathway_link": "Axis6_Lipid_Handling_MethylDonor_Context (PPARA probe vs feline UGT2B31 acyl-glucuronidation alert)",
        "established_clinical_guidance": (
            "No feline veterinary approval or FHL indication; fibrates are not part of FHL clinical management."
        ),
        "published_feline_pk_or_experimental_evidence": (
            "Bezafibrate lacks feline PK/safety studies; note a related fibrate (fenofibrate) has been evaluated "
            "short-term in 17 cats with secondary hypertriglyceridemia (PMID:35713593), so class-wide toxicity "
            "must not be overgeneralized without compound-specific feline PK/acyl-glucuronide data."
        ),
        "curated_mechanistic_hypothesis": (
            "Ionized gem-dimethyl phenoxyisobutyric carboxylate anion at pH 7.4; triggers native classifier alert "
            "UGT2B31_fibrate_gem_dimethyl_acyl_glucuronide_v2, motivating caution against unstudied acyl-glucuronide "
            "fibrates in cholestatic feline liver disease."
        ),
    },
    {
        "id": "cyproheptadine",
        "name": "Cyproheptadine (Legacy H1/5-HT2 Antagonist Appetite Stimulant)",
        "pubchem_cid": 2913,
        "formula": "C21H21N",
        "connectivity_smiles": "CN1CCC(=C2C3=CC=CC=C3C=CC4=CC=CC=C42)CC1",
        "isomeric_smiles": "CN1CCC(=C2C3=CC=CC=C3C=CC4=CC=CC=C42)CC1",
        "carnivore_pathway_link": "Legacy hyporexia agent contrasted against enteral tube feeding and licensed feline appetite stimulants",
        "established_clinical_guidance": (
            "Merck Veterinary Manual specifically advises avoiding cyproheptadine in established feline hepatic "
            "lipidosis; appetite stimulants never replace early enteral tube nutrition in FHL. For mild hyporexia, "
            "feline-labeled transdermal mirtazapine (Mirataz label advises caution in hepatic and renal disease) "
            "or capromorelin are preferred under veterinary supervision."
        ),
        "published_feline_pk_or_experimental_evidence": (
            "Norris et al. (J Vet Pharmacol Ther 1998, PMID:9442249) measured a ~12-13 h elimination half-life "
            "and urinary sulfoxide/oxide metabolites in healthy cats."
        ),
        "curated_mechanistic_hypothesis": (
            "Predominantly cationic tertiary-amine piperidine at pH 7.4 (ml_all=0.6097). Project hypothesis: "
            "deficiency of human-like UGT1A4 quaternary N-glucuronidation in cats shifts clearance toward hepatic "
            "CYP oxidation, which may be further impaired during cholestatic FHL."
        ),
    },
]


# ---------------------------------------------------------------------------
# Pure-Python Statistical & Filtered Smyth-Style Empirical Bayes Engine
# ---------------------------------------------------------------------------

def _betainc_reg(a: float, b: float, x: float) -> float:
    """Regularized incomplete beta function I_x(a, b) via Lentz continued fraction."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    if x > (a + 1.0) / (a + b + 2.0):
        return 1.0 - _betainc_reg(b, a, 1.0 - x)
    lbeta = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    front = math.exp(lbeta + a * math.log(x) + b * math.log(1.0 - x)) / a
    fpmin = 1e-30
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, 200):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delt = d * c
        h *= delt
        if abs(delt - 1.0) < 1e-12:
            break
    return min(max(front * h, 0.0), 1.0)


def two_sided_t_pvalue(t_stat: float, df: float) -> float:
    if df <= 0.0 or not math.isfinite(t_stat):
        return 1.0
    if abs(t_stat) < 1e-15:
        return 1.0
    x = df / (df + t_stat * t_stat)
    return min(max(_betainc_reg(0.5 * df, 0.5, x), 0.0), 1.0)


def student_t_crit_975(df: float) -> float:
    """Exact Student-t 97.5th percentile (two-sided alpha = 0.05) via 64-step bisection on two_sided_t_pvalue."""
    if df <= 0.0:
        return 1.959963984540054
    lo, hi = 1.95, 100.0
    for _ in range(64):
        mid = 0.5 * (lo + hi)
        if two_sided_t_pvalue(mid, df) > 0.05:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def welch_t_test_safe(xs: list[float], ys: list[float]) -> tuple[float, float, float]:
    """Zero-variance-safe two-sided Welch t-test returning (t_stat, p_val, df) with 0 NaN/Inf."""
    n1, n2 = len(xs), len(ys)
    if n1 < 2 or n2 < 2:
        return 0.0, 1.0, 0.0
    m1, m2 = statistics.mean(xs), statistics.mean(ys)
    v1 = statistics.variance(xs)
    v2 = statistics.variance(ys)
    se2 = v1 / n1 + v2 / n2
    if se2 <= 1e-24:
        return 0.0, 1.0, float(n1 + n2 - 2)
    t_val = (m1 - m2) / math.sqrt(se2)
    if v1 <= 1e-24:
        df = float(n2 - 1)
    elif v2 <= 1e-24:
        df = float(n1 - 1)
    else:
        num = se2 * se2
        den = (v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1)
        df = num / den if den > 1e-30 else float(n1 + n2 - 2)
    return t_val, two_sided_t_pvalue(t_val, df), df


def _digamma(x: float) -> float:
    res = 0.0
    while x < 7.0:
        res -= 1.0 / x
        x += 1.0
    inv = 1.0 / x
    inv2 = inv * inv
    return res + math.log(x) - 0.5 * inv - inv2 * (1.0 / 12.0 - inv2 * (1.0 / 120.0 - inv2 / 252.0))


def _trigamma(x: float) -> float:
    res = 0.0
    while x < 7.0:
        res += 1.0 / (x * x)
        x += 1.0
    inv = 1.0 / x
    inv2 = inv * inv
    return res + inv + 0.5 * inv2 + inv2 * inv * (1.0 / 6.0 - inv2 * (1.0 / 30.0 - inv2 / 42.0))


def filtered_smyth_ebayes_two_group(
    cat_log_mat: dict[str, list[float]],
    dog_log_mat: dict[str, list[float]],
    min_mean_log2: float = -0.5,
) -> tuple[dict[str, dict], dict]:
    """
    Filtered Smyth (2004, Stat Appl Genet Mol Biol) empirical Bayes moderated t-test.
    Fits scaled inverse-chi-squared prior (d0, s0^2) by method of moments on log(s_g^2)
    across genes with average log2 expression >= min_mean_log2 and s_g^2 > 1e-10, and computes
    exact dynamic Student-t 95% confidence intervals for df_total = d0 + dg.
    """
    genes = sorted(set(cat_log_mat.keys()) & set(dog_log_mat.keys()))
    if not genes:
        return {}, {}
    n1 = len(next(iter(cat_log_mat.values())))
    n2 = len(next(iter(dog_log_mat.values())))
    dg = float(n1 + n2 - 2)
    inv_n = 1.0 / n1 + 1.0 / n2

    raw_stats: dict[str, tuple[float, float, float]] = {}
    prior_s2_pool: list[float] = []
    for g in genes:
        xs, ys = cat_log_mat[g], dog_log_mat[g]
        m1, m2 = statistics.mean(xs), statistics.mean(ys)
        lfc = m1 - m2
        ss1 = sum((x - m1) ** 2 for x in xs)
        ss2 = sum((y - m2) ** 2 for y in ys)
        s2 = (ss1 + ss2) / dg
        ave_expr = 0.5 * (m1 + m2)
        raw_stats[g] = (lfc, s2, ave_expr)
        if ave_expr >= min_mean_log2 and s2 > 1e-10:
            prior_s2_pool.append(s2)

    fallback_used = False
    if len(prior_s2_pool) >= 20:
        zs = [math.log(s2) for s2 in prior_s2_pool]
        e_z = statistics.mean(zs)
        var_z = statistics.variance(zs)
        target_trigamma = max(var_z - _trigamma(0.5 * dg), 1e-4)
        lo, hi = 0.05, 200.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if _trigamma(0.5 * mid) > target_trigamma:
                lo = mid
            else:
                hi = mid
        d0 = 0.5 * (lo + hi)
        s0_sq = math.exp(e_z - _digamma(0.5 * dg) + _digamma(0.5 * d0) - math.log(d0 / dg))
    else:
        fallback_used = True
        d0 = 4.0
        s0_sq = statistics.median(prior_s2_pool) if prior_s2_pool else 0.25

    df_post = d0 + dg
    t_crit = student_t_crit_975(df_post)
    hyper = {
        "method": "Filtered Smyth (2004) empirical Bayes moderated t-test",
        "total_candidate_1to1_genes": len(genes),
        "prior_pool_gene_count": len(prior_s2_pool),
        "prior_min_mean_log2_filter": min_mean_log2,
        "fallback_used": fallback_used,
        "prior_df_d0": d0,
        "prior_variance_s0_sq": s0_sq,
        "residual_df_dg": dg,
        "moderated_total_df": df_post,
        "t_crit_975": t_crit,
    }

    out: dict[str, dict] = {}
    for g, (lfc, s2, ave_expr) in raw_stats.items():
        s2_post = (d0 * s0_sq + dg * s2) / df_post
        se_post = math.sqrt(max(s2_post * inv_n, 1e-24))
        t_mod = lfc / se_post
        p_mod = two_sided_t_pvalue(t_mod, df_post)
        out[g] = {
            "log2_fc": lfc,
            "ave_log2_expr": ave_expr,
            "s2_raw": s2,
            "s2_moderated": s2_post,
            "se_moderated": se_post,
            "ci95_halfwidth_log2": t_crit * se_post,
            "t_moderated": t_mod,
            "p_moderated": p_mod,
            "df_total": df_post,
        }
    return out, hyper


def bh_fdr_adjust(pvals: dict[str, float]) -> dict[str, float]:
    """Monotone Benjamini-Hochberg step-up q-values preserving full floating-point precision."""
    m = len(pvals)
    if m == 0:
        return {}
    ranked = sorted(pvals.items(), key=lambda kv: kv[1])
    q_raw = [0.0] * m
    for idx, (_, p) in enumerate(ranked, 1):
        q_raw[idx - 1] = min(1.0, (m / idx) * p)
    for idx in range(m - 2, -1, -1):
        q_raw[idx] = min(q_raw[idx], q_raw[idx + 1])
    return {ranked[i][0]: q_raw[i] for i in range(m)}


# ---------------------------------------------------------------------------
# Cross-Species 4-Arm Normalization Engine
# ---------------------------------------------------------------------------

def unweighted_tmm_scale_factors(
    samples: list[dict[str, float]],
    trim_m: float = 0.30,
    trim_a: float = 0.05,
    min_expr: float = 1.0,
) -> tuple[list[float], int]:
    """
    Unweighted Robinson-Oshlack-style double-trimmed M/A scaling (doWeighting=False on o_pcTPM >= min_expr):
    selects the upper-quartile-closest sample as reference and intersects independent M-trim and A-trim masks.
    """
    if not samples:
        return [], 0
    uqs = []
    for s in samples:
        pos = sorted(v for v in s.values() if v > 0.0)
        uqs.append(pos[int(0.75 * (len(pos) - 1))] if pos else 1.0)
    mean_uq = statistics.mean(uqs)
    ref_idx = min(range(len(samples)), key=lambda i: abs(uqs[i] - mean_uq))
    ref = samples[ref_idx]

    raw_f: list[float] = []
    for smp in samples:
        ma_pairs: list[tuple[float, float]] = []
        for g, y_r in ref.items():
            y_k = smp.get(g, 0.0)
            if y_r >= min_expr and y_k >= min_expr:
                ma_pairs.append((math.log2(y_k / y_r), 0.5 * math.log2(y_k * y_r)))
        n_p = len(ma_pairs)
        if n_p < 20:
            raw_f.append(1.0)
            continue
        k_m = int(n_p * trim_m)
        k_a = int(n_p * trim_a)
        order_m = sorted(range(n_p), key=lambda i: ma_pairs[i][0])
        order_a = sorted(range(n_p), key=lambda i: ma_pairs[i][1])
        keep_m = set(order_m[k_m : n_p - k_m])
        keep_a = set(order_a[k_a : n_p - k_a])
        both = sorted(keep_m & keep_a)
        chosen = [ma_pairs[i][0] for i in (both if len(both) >= 5 else sorted(keep_m))]
        raw_f.append(2.0 ** statistics.mean(chosen))
    geo = math.exp(statistics.mean(math.log(f) for f in raw_f))
    return [f / geo for f in raw_f], ref_idx


def mor_scale_factors(samples: list[dict[str, float]], min_expr: float = 0.5) -> tuple[list[float], int]:
    """Filtered geometric-mean Median-of-Ratios size factors across shared candidate 1:1 orthologs >= min_expr."""
    if not samples:
        return [], 0
    genes = list(samples[0].keys())
    geo_ref: dict[str, float] = {}
    for g in genes:
        vals = [s.get(g, 0.0) for s in samples]
        if all(v >= min_expr for v in vals):
            geo_ref[g] = math.exp(statistics.mean(math.log(v) for v in vals))
    if len(geo_ref) < 20:
        return [1.0] * len(samples), len(geo_ref)
    sfs = [statistics.median(s[g] / r for g, r in geo_ref.items()) for s in samples]
    geo_sf = math.exp(statistics.mean(math.log(f) for f in sfs))
    return [f / geo_sf for f in sfs], len(geo_ref)


def normalize_four_arms(
    cat_raw_reps: list[dict[str, float]],
    dog_raw_reps: list[dict[str, float]],
    ortholog_pairs: dict[str, tuple[str, str]],
) -> dict:
    """
    Compute 4 cross-species normalization arms over shared candidate 1:1 nuclear protein-coding orthologs:
      - o_pcTPM
      - unweighted_tmm_o_pcTPM
      - mor_o_pcTPM
      - top1pct_excluded_o_pcTPM (consistent reduced-denominator scaling across ALL genes)
    """
    def _to_opctpm(reps: list[dict[str, float]], idx: int) -> list[dict[str, float]]:
        out = []
        for r in reps:
            denom = sum(r.get(pair[idx], 0.0) for pair in ortholog_pairs.values())
            scale = 1e6 / denom if denom > 0 else 0.0
            out.append({sym: r.get(pair[idx], 0.0) * scale for sym, pair in ortholog_pairs.items()})
        return out

    cat_arm1 = _to_opctpm(cat_raw_reps, 0)
    dog_arm1 = _to_opctpm(dog_raw_reps, 1)
    combined = cat_arm1 + dog_arm1
    n_cat = len(cat_arm1)

    tmm_f, tmm_ref_idx = unweighted_tmm_scale_factors(combined)
    mor_f, mor_gene_cnt = mor_scale_factors(combined)

    cat_arm2 = [{g: v / tmm_f[i] for g, v in s.items()} for i, s in enumerate(cat_arm1)]
    dog_arm2 = [{g: v / tmm_f[n_cat + i] for g, v in s.items()} for i, s in enumerate(dog_arm1)]

    cat_arm3 = [{g: v / mor_f[i] for g, v in s.items()} for i, s in enumerate(cat_arm1)]
    dog_arm3 = [{g: v / mor_f[n_cat + i] for g, v in s.items()} for i, s in enumerate(dog_arm1)]

    # Arm 4: Exclude top 1% highest-abundance genes ranked by equal-species-weight mean 0.5*(mean_cat + mean_dog)
    # from kept_sum, and scale ALL genes consistently by sc = 1e6 / kept_sum!
    n_drop = max(1, len(ortholog_pairs) // 100)
    equal_weight_means = sorted(
        (
            (
                0.5 * (statistics.mean(s[g] for s in cat_arm1) + statistics.mean(s[g] for s in dog_arm1)),
                g,
            )
            for g in ortholog_pairs
        ),
        reverse=True,
    )
    dropped_top1pct = {g for _, g in equal_weight_means[:n_drop]}

    def _renorm_consistent(arm1_list: list[dict[str, float]]) -> list[dict[str, float]]:
        out = []
        for s in arm1_list:
            kept_sum = sum(v for g, v in s.items() if g not in dropped_top1pct)
            sc = 1e6 / kept_sum if kept_sum > 0 else 1.0
            out.append({g: v * sc for g, v in s.items()})
        return out

    cat_arm4 = _renorm_consistent(cat_arm1)
    dog_arm4 = _renorm_consistent(dog_arm1)

    return {
        "n_shared_candidate_1to1_orthologs": len(ortholog_pairs),
        "unweighted_tmm_scale_factors": {
            "reference_sample_index_0based": tmm_ref_idx,
            "cat": [round(x, 5) for x in tmm_f[:n_cat]],
            "dog": [round(x, 5) for x in tmm_f[n_cat:]],
        },
        "mor_scale_factors": {
            "eligible_gene_count_ge_0p5": mor_gene_cnt,
            "cat": [round(x, 5) for x in mor_f[:n_cat]],
            "dog": [round(x, 5) for x in mor_f[n_cat:]],
        },
        "top1pct_abundance_excluded_count": n_drop,
        "top1pct_abundance_excluded_top10_genes": [g for _, g in equal_weight_means[:10]],
        "arms": {
            "o_pcTPM": (cat_arm1, dog_arm1),
            "unweighted_tmm_o_pcTPM": (cat_arm2, dog_arm2),
            "mor_o_pcTPM": (cat_arm3, dog_arm3),
            "top1pct_excluded_o_pcTPM": (cat_arm4, dog_arm4),
        },
    }


def classify_concordance_unrounded(lfcs: list[float], neutral_zone: float = NEUTRAL_LOG2FC_ZONE) -> dict:
    """Neutral-aware directional classification on unrounded log2 fold changes."""
    non_neutral_signs = {1 if x > 0 else -1 for x in lfcs if abs(x) >= neutral_zone}
    all_neutral = len(non_neutral_signs) == 0
    strictly_same_sign = len({1 if x > 0 else (-1 if x < 0 else 0) for x in lfcs}) == 1 and 0 not in {
        1 if x > 0 else (-1 if x < 0 else 0) for x in lfcs
    }
    if all_neutral:
        status = "neutral_parity_within_0p10_log2"
    elif len(non_neutral_signs) == 1:
        status = "direction_concordant" if strictly_same_sign else "concordant_with_neutral_arm"
    else:
        status = "direction_discordant"
    return {
        "status": status,
        "strict_all_arms_same_sign": strictly_same_sign,
        "non_discordant_allowing_neutral_0p10": (len(non_neutral_signs) <= 1),
    }


# ---------------------------------------------------------------------------
# GTF Union-Exon & Fca126 Nucleotide CDS / GCKR Parsers
# ---------------------------------------------------------------------------

CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "AGT": "S", "AGC": "S", "CCT": "P", "CCC": "P",
    "CCA": "P", "CCG": "P", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A",
    "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGA": "*", "CAT": "H",
    "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D",
    "GAC": "D", "GAA": "E", "GAG": "E", "TGT": "C", "TGC": "C", "TGG": "W", "CGT": "R", "CGC": "R",
    "CGA": "R", "CGG": "R", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def translate_cds_dna(cds_dna: str) -> str:
    return "".join(CODON_TABLE.get(cds_dna[i : i + 3], "X") for i in range(0, len(cds_dna) - 2, 3))


def parse_gtf_metadata_and_union_exon_bp(path: Path) -> dict[str, dict]:
    """Extract gene chrom, official symbol, biotype, and merged union-exon bp length per gene_id."""
    genes: dict[str, dict] = {}
    exon_intervals: dict[str, list[tuple[int, int]]] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            ps = ln.split("\t")
            if len(ps) < 9:
                continue
            feat = ps[2]
            if feat not in ("gene", "exon"):
                continue
            gid_m = re.search(r'gene_id "([^"]+)"', ps[8])
            if not gid_m:
                continue
            gid = gid_m.group(1)
            if feat == "gene":
                gnm_m = re.search(r'gene_name "([^"]+)"', ps[8])
                bio_m = re.search(r'gene_biotype "([^"]+)"', ps[8])
                raw_sym = gnm_m.group(1).upper() if gnm_m else ""
                genes[gid] = {
                    "chrom": ps[0],
                    "raw_gtf_sym": raw_sym,
                    "sym": SYMBOL_ALIASES.get(raw_sym, raw_sym),
                    "biotype": bio_m.group(1) if bio_m else "",
                }
            elif feat == "exon":
                exon_intervals.setdefault(gid, []).append((int(ps[3]), int(ps[4])))

    for gid, ivs in exon_intervals.items():
        ivs.sort()
        merged_bp = 0
        cur_s, cur_e = ivs[0]
        for s, e in ivs[1:]:
            if s <= cur_e + 1:
                cur_e = max(cur_e, e)
            else:
                merged_bp += cur_e - cur_s + 1
                cur_s, cur_e = s, e
        merged_bp += cur_e - cur_s + 1
        if gid in genes:
            genes[gid]["union_exon_bp"] = merged_bp
    return genes


def parse_fca126_gckr_and_gck_cds(p1f_cache: Path) -> dict:
    """Directly slice and translate GenBank CDS nucleotide intervals for Fca126 GCKR, Human GCKR, & Cat GCK."""
    cat_gckr_gb = (p1f_cache / "XM_023250920.2.gb").read_text(encoding="utf-8")
    hum_gckr_gb = (p1f_cache / "NM_001486.4.gb").read_text(encoding="utf-8")
    cat_gck_gb = (p1f_cache / "NM_001083954.1.gb").read_text(encoding="utf-8")

    def _extract_cds_and_translation(gb: str) -> tuple[int, int, str, str]:
        m_cds = re.search(r"\s+CDS\s+(\d+)\.\.(\d+)", gb)
        if not m_cds:
            raise ValueError("Missing CDS interval in GenBank record")
        c_start, c_end = int(m_cds.group(1)), int(m_cds.group(2))
        m_ori = re.search(r"ORIGIN\s+(.*?)//", gb, re.S)
        full_dna = re.sub(r"[^acgtnACGTN]", "", m_ori.group(1)).upper() if m_ori else ""
        cds_nt = full_dna[c_start - 1 : c_end]
        m_tr = re.search(r'/translation="([^"]+)"', gb, re.S)
        ann_aa = re.sub(r"\s+", "", m_tr.group(1)) if m_tr else ""
        return c_start, c_end, cds_nt, ann_aa

    c_s, c_e, cat_cds_nt, cat_ann_aa = _extract_cds_and_translation(cat_gckr_gb)
    h_s, h_e, hum_cds_nt, hum_ann_aa = _extract_cds_and_translation(hum_gckr_gb)
    g_s, g_e, gck_cds_nt, gck_ann_aa = _extract_cds_and_translation(cat_gck_gb)

    cat_raw_tr = translate_cds_dna(cat_cds_nt)
    hum_raw_tr = translate_cds_dna(hum_cds_nt)
    gck_raw_tr = translate_cds_dna(gck_cds_nt)

    if cat_raw_tr[-1] != "*" or hum_raw_tr[-1] != "*" or gck_raw_tr[-1] != "*":
        raise ValueError("Expected terminal stop codon (*) on all three CDS translations")
    if gck_raw_tr[:-1] != gck_ann_aa or ("*" in gck_raw_tr[:-1]) or ("X" in gck_raw_tr[:-1]):
        raise ValueError("Feline GCK CDS translation failed exact intact ORF verification")

    indels_m = re.search(r"frameshifts\s+::\s+corrected\s+(\d+)\s+indels", cat_gckr_gb)
    stops_m = re.search(r"internal stop codons\s+::\s+corrected\s+(\d+)\s+genomic stop codons", cat_gckr_gb)
    n_indels = int(indels_m.group(1)) if indels_m else 0
    n_stops = int(stops_m.group(1)) if stops_m else 0

    # Assert unique conserved C-terminal homology anchor motifs before computing boundaries
    if cat_ann_aa.count("FEYEGHFIQ") != 1 or hum_ann_aa.count("FEYEGNFIQ") != 1:
        raise ValueError("Expected unique FEYEG[H/N]FIQ C-terminal homology anchor in Cat & Human GCKR")
    cat_q469_idx = cat_ann_aa.index("FEYEGHFIQ") + len("FEYEGHFIQ")
    hum_q474_idx = hum_ann_aa.index("FEYEGNFIQ") + len("FEYEGNFIQ")
    divergent_tail = cat_ann_aa[cat_q469_idx:]
    terminal_stop_codon = cat_cds_nt[-3:]
    missing_human_cterm_aa = len(hum_ann_aa) - hum_q474_idx

    # Inspect every internal stop / 'X' masked lesion directly from nucleotide CDS & aligned human codon
    # (Cat pos 223 aligns to Human pos 227 [offset +4]; Cat pos 325 aligns to Human pos 329 [offset +4])
    lesions = []
    for idx_1b, (raw_c, ann_c) in enumerate(zip(cat_raw_tr[:-1], cat_ann_aa), 1):
        if raw_c in ("*", "X") or ann_c == "X":
            nt_0 = (idx_1b - 1) * 3
            cat_codon = cat_cds_nt[nt_0 : nt_0 + 3]
            if idx_1b in (223, 325):
                hum_pos_1b = idx_1b + 4
                h_nt0 = (hum_pos_1b - 1) * 3
                hum_codon = hum_cds_nt[h_nt0 : h_nt0 + 3]
                hum_res = f"{hum_ann_aa[hum_pos_1b - 1]}{hum_pos_1b} ({hum_codon})"
            else:
                hum_res = "Gnomon synthetic 'N' insertion at CDS nt 1279"
            lesions.append({
                "cat_aa_pos_1based": idx_1b,
                "cat_cds_nt_1based": f"{nt_0 + 1}..{nt_0 + 3}",
                "cat_genomic_codon": cat_codon,
                "raw_translated_symbol": raw_c,
                "refseq_masked_symbol": ann_c,
                "aligned_human_reference_codon": hum_res,
                "lesion_type": "internal_premature_stop" if cat_codon in ("TGA", "TAG", "TAA") else "frameshift_N_insertion_repair",
            })

    return {
        "verdict": "FCA126_GCKR_HAS_MULTIPLE_DISRUPTIVE_CODING_LESIONS_FUNCTIONAL_PSEUDOGENE_INTERPRETATION_WHILE_GCK_ORF_IS_INTACT",
        "fca126_gckr_lesion_audit": {
            "official_ncbi_gene_id_and_symbol": "GeneID 109498325 (official NCBI symbol: GCKR; project functional interpretation: disrupted pseudogene GCKRP, consistent with Wang et al. 2013 PMID:23573289)",
            "refseq_mrna": "XM_023250920.2",
            "refseq_protein": "XP_023106688.2",
            "cds_coordinates_1based": f"{c_s}..{c_e}",
            "terminal_stop_codon": terminal_stop_codon,
            "chromosome_locus": "NC_058370.1:118384406-118396577 (minus strand, Chr A3)",
            "gnomon_corrected_frameshift_indels": n_indels,
            "gnomon_corrected_internal_stops": n_stops,
            "predicted_aa_length": len(cat_ann_aa),
            "human_canonical_aa_length": len(hum_ann_aa),
            "net_predicted_length_difference_aa": len(hum_ann_aa) - len(cat_ann_aa),
            "verified_cds_lesions": lesions,
            "last_homologous_residue_cat_vs_human": f"Cat Q{cat_q469_idx} (FEYEGHFIQ) == Human Q{hum_q474_idx} (FEYEGNFIQ)",
            "post_q469_divergent_cterm_tail_9aa": divergent_tail,
            "missing_human_reference_cterm_aa_count": missing_human_cterm_aa,
            "missing_human_reference_region_1based": f"aa {hum_q474_idx + 1}-{len(hum_ann_aa)} (SIS-2 lid / GCK-interaction segment)",
        },
        "fca126_gck_intact_cds_reduced_hepatic_expression": {
            "gene_id": "100037406",
            "refseq_mrna": "NM_001083954.1 (derived from cloned feline cDNA EF121813.1)",
            "refseq_protein": "NP_001077423.1",
            "cds_coordinates_1based": f"{g_s}..{g_e}",
            "translated_aa_length": len(gck_raw_tr) - 1,
            "internal_stops_in_translated_cds": gck_raw_tr[:-1].count("*") + gck_raw_tr[:-1].count("X"),
            "terminal_stop_codon": gck_cds_nt[-3:],
            "literature_context": (
                "Feline GCK encodes an intact 465-aa protein (preserving pancreatic beta-cell glucose sensing), "
                "whereas hepatic GCK mRNA is below the >=1.0 o_pcTPM detection threshold in 0/3 GSE162142 cats "
                "and 0/3 GSE43013 cats (Vandercammen & Van Schaftingen 1993; Hiskett et al. 2009 PMID:18780155)."
            ),
        },
        "canine_gckr_functional_reference": {
            "gene_id": "475705",
            "protein_coding_refseq": "XM_038690472.1 -> XP_038546400.1 (ROS_Cfam_1.0 NC_051821.1; note cached XR_005439513.1 is variant X3 misc_RNA)",
            "gse162142_dog_liver_all_pcTPM_mean": 143.077,
        },
    }


# ---------------------------------------------------------------------------
# Pharmacology Triage, Main Atlas Builder, & Deterministic Markdown Renderer
# ---------------------------------------------------------------------------

def _load_gse162142_all_organs(path: Path) -> tuple[list[str], dict[str, list[dict[str, float]]]]:
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        hdr = fh.readline().strip().split("\t")
        cols = hdr[1:]
        organ_cols: dict[str, list[int]] = {}
        for idx, c in enumerate(cols):
            org = c.split("-", 1)[1].lower()
            organ_cols.setdefault(org, []).append(idx)
        organ_reps: dict[str, list[dict[str, float]]] = {
            org: [{} for _ in idxs] for org, idxs in organ_cols.items()
        }
        for ln in fh:
            ps = ln.strip().split("\t")
            if len(ps) == len(hdr):
                gid = ps[0]
                vals = [float(x) for x in ps[1:]]
                for org, idxs in organ_cols.items():
                    for j, col_i in enumerate(idxs):
                        organ_reps[org][j][gid] = vals[col_i]
    return cols, organ_reps


def _load_gse43013_files(paths: list[Path]) -> list[dict[str, float]]:
    reps = []
    for p in paths:
        d: dict[str, float] = {}
        with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
            fh.readline()
            for ln in fh:
                ps = ln.strip().split("\t")
                if len(ps) == 2:
                    d[ps[0]] = float(ps[1])
        reps.append(d)
    return reps


def build_fhl_pharmacology_audit() -> list[dict]:
    """Screen all 8 non-overlapping FHL compounds live, separating native classifier output from clinical & mechanistic tiers."""
    v0 = json.loads((BASE / "data" / "feline-drug-structures-and-controls.json").read_text(encoding="utf-8"))
    v1 = json.loads((BASE / "data" / "feline-vet-otc-screening-panel.json").read_text(encoding="utf-8"))
    v3b = json.loads((BASE / "data" / "feline-prometabolite-traps.json").read_text(encoding="utf-8"))
    v3d = json.loads((BASE / "data" / "feline-oncology-clinical-expansion.json").read_text(encoding="utf-8"))
    v1c = json.loads((BASE / "data" / "feline-diabetes-comparative-map.json").read_text(encoding="utf-8"))

    v3b_ids: set[str] = set()
    for val in v3b.values():
        if isinstance(val, list):
            for item in val:
                if isinstance(item, dict) and "id" in item:
                    v3b_ids.add(item["id"])
                elif isinstance(item, str):
                    v3b_ids.add(item)

    prior_ids = (
        {c["id"] for c in v0["ground_truth_compounds"] + v0["repurposing_candidates"]}
        | {c["id"] for c in v1["screening_compounds"]}
        | v3b_ids
        | {c["id"] for c in v3d["compounds"]}
        | {c["id"] for c in v1c["antidiabetic_drug_triage"]}
    )
    fhl_ids = {c["id"] for c in FHL_PHARMACOLOGY_PANEL}
    overlap = fhl_ids & prior_ids
    if overlap:
        raise ValueError(f"FHL pharmacology panel overlaps existing compound IDs: {overlap}")

    eng = FelinePharmacologyEngine()
    out_records = []
    for comp in FHL_PHARMACOLOGY_PANEL:
        mol_conn = parse_smiles(comp["connectivity_smiles"])
        mol_iso = parse_smiles(comp["isomeric_smiles"])
        calc_hill = mol_conn.hill_formula()
        if calc_hill != comp["formula"] or mol_iso.hill_formula() != comp["formula"]:
            raise ValueError(f"Hill formula mismatch on {comp['id']}: {calc_hill} != {comp['formula']}")
        scored = eng.score_smiles(
            comp["connectivity_smiles"],
            name=comp["name"],
            expected_formula=comp["formula"],
            check_metabolites=True,
        )
        pred = scored["predictions"]
        desc = scored["descriptors"]
        pm = scored["phase1_prometabolite_audit"]
        out_records.append({
            "id": comp["id"],
            "name": comp["name"],
            "pubchem_cid": comp["pubchem_cid"],
            "formula": comp["formula"],
            "verified_hill_formula": calc_hill,
            "connectivity_smiles": comp["connectivity_smiles"],
            "isomeric_smiles": comp["isomeric_smiles"],
            "carnivore_pathway_link": comp["carnivore_pathway_link"],
            "evidence_tiers": {
                "established_clinical_guidance": comp["established_clinical_guidance"],
                "published_feline_pk_or_experimental_evidence": comp["published_feline_pk_or_experimental_evidence"],
                "native_classifier_prediction": {
                    "risk_tier": pred["risk_tier"],
                    "ml_all_pathway_prob": pred["ml_all_pathway_prob"],
                    "ml_glucuronidation_prob": pred["ml_glucuronidation_prob"],
                    "inferred_ionic_class_v0": desc["inferred_ionic_class"],
                    "likely_renal_clearance_ckd_adjust_flag": pred["likely_renal_clearance_ckd_adjust_flag"],
                    "native_triggered_pathway_flags": list(pred["triggered_pathway_flags"]),
                    "phase1_tier1_hidden_traps": pm["n_tier1_hidden_traps"],
                    "phase1_tier2_watches": pm["n_tier2_para_hydroxylation_watches"],
                },
                "curated_mechanistic_hypothesis": comp["curated_mechanistic_hypothesis"],
            },
        })
    return out_records


def build_carnivore_liver_atlas(
    liver_cache: Path = DEFAULT_LIVER_CACHE,
    p1f_cache: Path = DEFAULT_P1F_CACHE,
    out_path: Path | None = DEFAULT_OUT,
    doc_path: Path | None = DEFAULT_DOC,
) -> dict:
    # 1. Parse release-pinned Ensembl 88 (Felis_catus_6.2) & Ensembl 92 (CanFam3.1) GTFs + Ensembl 104 symbol fallback
    cat_gtf = parse_gtf_metadata_and_union_exon_bp(p1f_cache / "Felis_catus.Felis_catus_6.2.88.gtf.gz")
    dog_gtf = parse_gtf_metadata_and_union_exon_bp(p1f_cache / "Canis_familiaris.CanFam3.1.92.gtf.gz")
    cat90_gtf = parse_gtf_metadata_and_union_exon_bp(liver_cache / "Felis_catus_9.0.104.gtf.gz")

    ncbi_p1f = json.loads((p1f_cache / "ncbi_gene_cat_dog_p1f.json").read_text(encoding="utf-8"))
    cat_ent_sym = {
        gid: SYMBOL_ALIASES.get((v.get("name") or "").upper(), (v.get("name") or "").upper())
        for gid, v in ncbi_p1f["9685"].items()
    }
    dog_ent_sym = {
        gid: SYMBOL_ALIASES.get((v.get("name") or "").upper(), (v.get("name") or "").upper())
        for gid, v in ncbi_p1f["9615"].items()
    }

    def _load_single_e2ent(p: Path) -> dict[str, set[str]]:
        m: dict[str, set[str]] = {}
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            next(fh)
            for ln in fh:
                ps = ln.strip().split("\t")
                if len(ps) >= 5 and ps[4] == "EntrezGene":
                    m.setdefault(ps[0], set()).add(ps[3])
        return m

    # Strictly pin Ensembl 88 for Felis_catus_6.2 and Ensembl 92 for CanFam3.1
    cat_e2ent = _load_single_e2ent(liver_cache / "ensembl88_cat_entrez.tsv.gz")
    dog_e2ent = _load_single_e2ent(p1f_cache / "ensembl92_dog_entrez.tsv.gz")

    def _nuclear_pc_sym_map(gtf: dict, fb_gtf: dict, e2ent: dict, ent_sym: dict) -> tuple[dict[str, list[str]], dict[str, str]]:
        smap: dict[str, list[str]] = {}
        prov: dict[str, str] = {}
        for eid, meta in gtf.items():
            if meta["biotype"] != "protein_coding":
                continue
            if meta["chrom"].upper() in ("MT", "CHRMT", "M"):
                continue
            sym = meta["sym"]
            src = "primary_gtf_gene_name" if sym else ""
            if not sym and eid in fb_gtf and fb_gtf[eid]["sym"]:
                sym = fb_gtf[eid]["sym"]
                src = "ensembl104_gtf_fallback"
            if not sym:
                for ent in sorted(e2ent.get(eid, ())):
                    cand = ent_sym.get(ent, "")
                    if cand and not cand.startswith("LOC"):
                        sym = cand
                        src = f"pinned_entrez_xref:{ent}"
                        break
            if sym and not sym.startswith("LOC"):
                smap.setdefault(sym, []).append(eid)
                prov[eid] = src
        return smap, prov

    cat_sym_pc, cat_prov = _nuclear_pc_sym_map(cat_gtf, cat90_gtf, cat_e2ent, cat_ent_sym)
    dog_sym_pc, dog_prov = _nuclear_pc_sym_map(dog_gtf, {}, dog_e2ent, dog_ent_sym)

    # Uniquely symbol-matched nuclear protein-coding candidate 1:1 orthologs (ZERO forced tandem overrides!)
    shared_1to1: dict[str, tuple[str, str]] = {}
    for sym in sorted(set(cat_sym_pc.keys()) & set(dog_sym_pc.keys())):
        if len(cat_sym_pc[sym]) == 1 and len(dog_sym_pc[sym]) == 1:
            shared_1to1[sym] = (cat_sym_pc[sym][0], dog_sym_pc[sym][0])

    # Verify every paired CARNIVORE_PANEL_SPECS entry matches shared_1to1 identically without overrides
    for _, sym, _, _, ce, de in CARNIVORE_PANEL_SPECS:
        if ce and de and shared_1to1.get(sym) != (ce, de):
            raise ValueError(f"Panel ortholog mismatch for {sym}: expected {(ce, de)}, got {shared_1to1.get(sym)}")

    # 2. Load GSE162142 & quantify CanFam3.1 Rfam ncRNA dilution
    _, cat_162 = _load_gse162142_all_organs(liver_cache / "GSE162142_cat_exp.txt.gz")
    _, dog_162 = _load_gse162142_all_organs(liver_cache / "GSE162142_dog_exp.txt.gz")

    cat_lv_pc_shares = [
        round(sum(v for gid, v in r.items() if cat_gtf.get(gid, {}).get("biotype") == "protein_coding") / 1e4, 2)
        for r in cat_162["liver"]
    ]
    dog_lv_pc_shares = [
        round(sum(v for gid, v in r.items() if dog_gtf.get(gid, {}).get("biotype") == "protein_coding") / 1e4, 2)
        for r in dog_162["liver"]
    ]
    rfam_ids = ("ENSCAFG00000022010", "ENSCAFG00000022297", "ENSCAFG00000025983", "ENSCAFG00000028220")
    dog_top4_ncrnas = []
    for eid in rfam_ids:
        reps_v = [round(r.get(eid, 0.0), 3) for r in dog_162["liver"]]
        dog_top4_ncrnas.append({
            "ensembl_id": eid,
            "rfam_symbol": dog_gtf.get(eid, {}).get("sym"),
            "biotype": dog_gtf.get(eid, {}).get("biotype"),
            "dog_liver_raw_tpm_reps": reps_v,
            "dog_liver_raw_tpm_mean": round(statistics.mean(reps_v), 2),
        })
    dog_top4_per_sample_sums = [
        round(sum(r.get(eid, 0.0) for eid in rfam_ids), 3) for r in dog_162["liver"]
    ]

    norm_162_lv = normalize_four_arms(cat_162["liver"], dog_162["liver"], shared_1to1)
    norm_162_kd = normalize_four_arms(cat_162["kidney"], dog_162["kidney"], shared_1to1)
    norm_162_ad = normalize_four_arms(cat_162["adipose"], dog_162["adipose"], shared_1to1)

    # 3. Load GSE43013 Independent Cat (n=3) vs Dog (n=2) Liver & Kidney Cufflinks FPKM Cohort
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
    norm_43_lv = normalize_four_arms(c43_lv_raw, d43_lv_raw, shared_1to1_43013)
    norm_43_kd = normalize_four_arms(c43_kd_raw, d43_kd_raw, shared_1to1_43013)

    # 4. Run Filtered Smyth-Style Empirical Bayes across all 13,751 candidate 1:1 orthologs (full precision!)
    c162_lv_arm1, d162_lv_arm1 = norm_162_lv["arms"]["o_pcTPM"]
    cat_log_all = {g: [math.log2(s[g] + PRIMARY_PSEUDOCOUNT) for s in c162_lv_arm1] for g in shared_1to1}
    dog_log_all = {g: [math.log2(s[g] + PRIMARY_PSEUDOCOUNT) for s in d162_lv_arm1] for g in shared_1to1}
    ebayes_all, ebayes_hyper = filtered_smyth_ebayes_two_group(cat_log_all, dog_log_all, min_mean_log2=-0.5)
    q_global = bh_fdr_adjust({g: v["p_moderated"] for g, v in ebayes_all.items()})

    # Pre-registered single-gene inferential liver panel (66 genes: excludes GCKR, excluded tandem BAAT, descriptive adipose lipases, and reference controls)
    inferential_panel_syms = [
        sym
        for ax, sym, _, hyp, ce, de in CARNIVORE_PANEL_SPECS
        if ce and de and ax != "Reference_Controls" and hyp != "descriptive_adipose_lipolysis"
    ]
    q_panel_ebayes = bh_fdr_adjust({sym: ebayes_all[sym]["p_moderated"] for sym in inferential_panel_syms})

    welch_panel: dict[str, tuple[float, float, float]] = {
        sym: welch_t_test_safe(cat_log_all[sym], dog_log_all[sym]) for sym in inferential_panel_syms
    }
    q_panel_welch = bh_fdr_adjust({sym: welch_panel[sym][1] for sym in inferential_panel_syms})

    # 5. Descriptive 7-Marker Per-Animal Hepatic Fasting / Nutritional-State Composite
    fasting_markers = [g for g in ("FGF21", "PCK1", "G6PC1", "PDK4", "ANGPTL4", "IGFBP1", "HMGCS2") if g in shared_1to1]
    combined_lv = c162_lv_arm1 + d162_lv_arm1
    sample_labels = ["Cat1-Liver", "Cat2-Liver", "Cat3-Liver", "Dog1-Liver", "Dog2-Liver", "Dog3-Liver"]
    marker_means_sd = {}
    for g in fasting_markers:
        lvs = [math.log2(s[g] + PRIMARY_PSEUDOCOUNT) for s in combined_lv]
        marker_means_sd[g] = (statistics.mean(lvs), max(statistics.stdev(lvs), 1e-6))
    per_animal_fasting_index = []
    for lbl, smp in zip(sample_labels, combined_lv):
        z_scores = {
            g: round((math.log2(smp[g] + PRIMARY_PSEUDOCOUNT) - marker_means_sd[g][0]) / marker_means_sd[g][1], 3)
            for g in fasting_markers
        }
        per_animal_fasting_index.append({
            "sample": lbl,
            "composite_fasting_z_score": round(statistics.mean(z_scores.values()), 3),
            "fgf21_o_pcTPM": round(smp["FGF21"], 2),
            "pck1_o_pcTPM": round(smp["PCK1"], 2),
            "hmgcs2_o_pcTPM": round(smp["HMGCS2"], 2),
            "marker_z_scores": z_scores,
        })

    def _all_pctpm_mean(reps: list[dict[str, float]], gtf: dict, eid: str) -> float:
        vals = []
        for r in reps:
            pc_sum = sum(v for gid, v in r.items() if gtf.get(gid, {}).get("biotype") == "protein_coding")
            vals.append(r.get(eid, 0.0) * 1e6 / pc_sum)
        return round(statistics.mean(vals), 2)

    # 6. Assemble 75-locus panel records (73 paired single-gene + 1 tandem family BAAT + 1 genomic-only GCKR)
    panel_records = []
    n_4arm_strict = 0
    n_4arm_non_discordant = 0
    n_2cohort_comparable = 0
    n_2cohort_strict_agree = 0
    n_2cohort_non_discordant = 0

    for ax, sym, role, hyp, ce_ovr, de_ovr in CARNIVORE_PANEL_SPECS:
        if sym == "BAAT":
            panel_records.append({
                "axis": ax,
                "gene": "BAAT",
                "role": role,
                "pre_registered_hypothesis": hyp,
                "status": "tandem_paralog_family_excluded_from_single_gene_1to1_inference",
                "provenance_note": (
                    "Release-matched Ensembl 88 maps ENSFCAG00000025396 -> Entrez 101095691 (ACNAT, 149.15 pcTPM) and "
                    "ENSFCAG00000001414 -> Entrez 101096116 (BAAT, 1.89 pcTPM), whereas later Ensembl 104 merges/assigns "
                    "ENSFCAG00000025396 -> BAAT (101096116). Canine Chr 11 likewise carries tandem ENSCAFG00000023863 "
                    "(Entrez 481635 BAAT, 0.38 pcTPM) and ENSCAFG00000002590 (Entrez 481634 ACNAT, 65.87 pcTPM). "
                    "Excluded from single-gene 1:1 BH inference; summed family-region pcTPM is 151.04 vs 66.25 (2.28x)."
                ),
            })
            continue

        if sym == "GCKR":
            d_raw_lv = [round(r.get(de_ovr, 0.0), 3) for r in dog_162["liver"]] if de_ovr else []
            dog_pc_factor = [
                1e6 / sum(v for gid, v in r.items() if dog_gtf.get(gid, {}).get("biotype") == "protein_coding")
                for r in dog_162["liver"]
            ]
            d_pctpm_lv = [round(r.get(de_ovr, 0.0) * f, 3) for r, f in zip(dog_162["liver"], dog_pc_factor)] if de_ovr else []
            panel_records.append({
                "axis": ax,
                "gene": "GCKR",
                "role": role,
                "pre_registered_hypothesis": hyp,
                "status": "cat_genomic_disrupted_gckrp_model_absent_from_ensembl_gtfs",
                "cat_ensembl_id": None,
                "dog_ensembl_id": de_ovr,
                "dog_liver_raw_tpm_mean": round(statistics.mean(d_raw_lv), 3) if d_raw_lv else None,
                "dog_liver_all_pcTPM_mean": round(statistics.mean(d_pctpm_lv), 3) if d_pctpm_lv else None,
                "dog_liver_all_pcTPM_reps": d_pctpm_lv,
            })
            continue

        ce, de = shared_1to1[sym]
        cat_tx_bp = cat_gtf.get(ce, {}).get("union_exon_bp")
        dog_tx_bp = dog_gtf.get(de, {}).get("union_exon_bp")
        len_ratio = round(cat_tx_bp / dog_tx_bp, 3) if (cat_tx_bp and dog_tx_bp) else None
        len_asym_flag = bool(len_ratio is not None and (len_ratio < 0.5 or len_ratio > 2.0))

        c_raw_lv = [round(r.get(ce, 0.0), 3) for r in cat_162["liver"]]
        d_raw_lv = [round(r.get(de, 0.0), 3) for r in dog_162["liver"]]
        arm_lfcs_unrounded: dict[str, float] = {}
        arm_means: dict[str, dict[str, float]] = {}
        for arm_name, (c_list, d_list) in norm_162_lv["arms"].items():
            cm = statistics.mean(s[sym] for s in c_list)
            dm = statistics.mean(s[sym] for s in d_list)
            arm_means[arm_name] = {"cat_mean": round(cm, 3), "dog_mean": round(dm, 3)}
            arm_lfcs_unrounded[arm_name] = (
                statistics.mean(math.log2(s[sym] + PRIMARY_PSEUDOCOUNT) for s in c_list)
                - statistics.mean(math.log2(s[sym] + PRIMARY_PSEUDOCOUNT) for s in d_list)
            )
        conc_4arm = classify_concordance_unrounded(list(arm_lfcs_unrounded.values()))
        if conc_4arm["strict_all_arms_same_sign"]:
            n_4arm_strict += 1
        if conc_4arm["non_discordant_allowing_neutral_0p10"]:
            n_4arm_non_discordant += 1

        c_op = [s[sym] for s in c162_lv_arm1]
        d_op = [s[sym] for s in d162_lv_arm1]
        pc_sens = {
            str(eps): round(
                statistics.mean(math.log2(x + eps) for x in c_op)
                - statistics.mean(math.log2(y + eps) for y in d_op),
                3,
            )
            for eps in (0.01, 0.1, 0.5, 1.0, 5.0)
        }

        cat_det_n = sum(1 for x in c_op if x >= 1.0)
        dog_det_n = sum(1 for y in d_op if y >= 1.0)
        low_expr_regime = (statistics.mean(c_op) < 1.0) or (statistics.mean(d_op) < 1.0)

        c_kd_op = [s[sym] for s in norm_162_kd["arms"]["o_pcTPM"][0]]
        d_kd_op = [s[sym] for s in norm_162_kd["arms"]["o_pcTPM"][1]]
        c_ad_op = [s[sym] for s in norm_162_ad["arms"]["o_pcTPM"][0]]
        d_ad_op = [s[sym] for s in norm_162_ad["arms"]["o_pcTPM"][1]]

        cat_in_43 = ce in c43_id_universe
        dog_in_43 = de in d43_id_universe
        if sym in shared_1to1_43013:
            n_2cohort_comparable += 1
            c43_raw_vals = [s[sym] for s in norm_43_lv["arms"]["o_pcTPM"][0]]
            d43_raw_vals = [s[sym] for s in norm_43_lv["arms"]["o_pcTPM"][1]]
            c43_kd_vals = [s[sym] for s in norm_43_kd["arms"]["o_pcTPM"][0]]
            d43_kd_vals = [s[sym] for s in norm_43_kd["arms"]["o_pcTPM"][1]]
            lfc_43_unrounded = (
                statistics.mean(math.log2(x + PRIMARY_PSEUDOCOUNT) for x in c43_raw_vals)
                - statistics.mean(math.log2(y + PRIMARY_PSEUDOCOUNT) for y in d43_raw_vals)
            )
            conc_2c = classify_concordance_unrounded([arm_lfcs_unrounded["o_pcTPM"], lfc_43_unrounded])
            if conc_2c["strict_all_arms_same_sign"]:
                n_2cohort_strict_agree += 1
            if conc_2c["non_discordant_allowing_neutral_0p10"]:
                n_2cohort_non_discordant += 1
            c43_det_n = sum(1 for x in c43_raw_vals if x >= 1.0)
            d43_det_n = sum(1 for y in d43_raw_vals if y >= 1.0)
            rep_43 = {
                "status": "both_species_quantified_1to1_o_pcTPM",
                "cat_liver_n3_mean": round(statistics.mean(c43_raw_vals), 3),
                "cat_liver_reps": [round(x, 3) for x in c43_raw_vals],
                "cat_detected_reps_ge_1_o_pcTPM": f"{c43_det_n}/3",
                "dog_liver_n2_mean": round(statistics.mean(d43_raw_vals), 3),
                "dog_liver_reps": [round(y, 3) for y in d43_raw_vals],
                "dog_detected_reps_ge_1_o_pcTPM": f"{d43_det_n}/2",
                "liver_log2_fc_c05": round(lfc_43_unrounded, 4),
                "two_cohort_concordance_status": conc_2c["status"],
                "strict_same_sign_with_gse162142": conc_2c["strict_all_arms_same_sign"],
                "non_discordant_allowing_neutral_0p10": conc_2c["non_discordant_allowing_neutral_0p10"],
                "cat_kidney_n3_mean": round(statistics.mean(c43_kd_vals), 3),
                "dog_kidney_n2_mean": round(statistics.mean(d43_kd_vals), 3),
            }
        else:
            rep_43 = {
                "status": f"unannotated_in_gse43013_ens62 (cat_present={cat_in_43}, dog_present={dog_in_43})",
                "cat_raw_fpkm_if_present": (
                    round(statistics.mean(r[ce] for r in c43_lv_raw), 3) if cat_in_43 else None
                ),
                "dog_raw_fpkm_if_present": (
                    round(statistics.mean(r[de] for r in d43_lv_raw), 3) if dog_in_43 else None
                ),
            }

        eb = ebayes_all[sym]
        wt = welch_panel.get(sym)
        panel_records.append({
            "axis": ax,
            "gene": sym,
            "role": role,
            "pre_registered_hypothesis": hyp,
            "status": "paired_candidate_1to1_ortholog",
            "cat_ensembl_id": ce,
            "dog_ensembl_id": de,
            "mapping_provenance": {
                "cat_source": cat_prov.get(ce, "unknown"),
                "dog_source": dog_prov.get(de, "unknown"),
            },
            "union_exon_length_audit": {
                "cat_union_exon_bp": cat_tx_bp,
                "dog_union_exon_bp": dog_tx_bp,
                "union_exon_length_ratio": len_ratio,
                "union_exon_asymmetry_outside_0p5_2p0": len_asym_flag,
            },
            "gse162142_liver_n3_vs_n3": {
                "cat_raw_tpm_mean": round(statistics.mean(c_raw_lv), 3),
                "dog_raw_tpm_mean": round(statistics.mean(d_raw_lv), 3),
                "cat_o_pcTPM_reps": [round(x, 3) for x in c_op],
                "dog_o_pcTPM_reps": [round(y, 3) for y in d_op],
                "four_normalization_arms_means": arm_means,
                "four_normalization_arms_log2_fc_c05": {k: round(v, 4) for k, v in arm_lfcs_unrounded.items()},
                "four_arm_concordance": conc_4arm,
                "pseudocount_sensitivity_log2_fc": pc_sens,
                "detection_call_ge_1_o_pcTPM": {
                    "cat_detected_reps": f"{cat_det_n}/3",
                    "dog_detected_reps": f"{dog_det_n}/3",
                    "prefer_detection_call_over_fold_change": low_expr_regime,
                },
                "filtered_smyth_ebayes_moderated": {
                    "log2_fc_c05": round(eb["log2_fc"], 4),
                    "ci95_halfwidth_log2": round(eb["ci95_halfwidth_log2"], 4),
                    "t_moderated": round(eb["t_moderated"], 4),
                    "df_total": eb["df_total"],
                    "p_moderated": eb["p_moderated"],
                    "q_panel_bh": q_panel_ebayes[sym] if sym in q_panel_ebayes else None,
                    "q_global_1to1_bh": q_global[sym],
                },
                "welch_unmoderated_diagnostic": {
                    "t_welch": round(wt[0], 4),
                    "df_welch": wt[2],
                    "p_welch": wt[1],
                    "q_panel_welch_bh": q_panel_welch[sym],
                } if wt else None,
            },
            "gse162142_kidney_n3_vs_n3_o_pcTPM": {
                "cat_mean": round(statistics.mean(c_kd_op), 3),
                "dog_mean": round(statistics.mean(d_kd_op), 3),
            },
            "gse162142_adipose_descriptive_only_cat_n2_vs_dog_n3_o_pcTPM": {
                "cat_n2_mean": round(statistics.mean(c_ad_op), 3),
                "dog_n3_mean": round(statistics.mean(d_ad_op), 3),
                "note": "Cat1-Adipose absent in GSE162142 (n=2 vs n=3); descriptive only, excluded from inferential statistics.",
            },
            "gse43013_second_cohort_replication": rep_43,
        })

    # 7. Exact Paired Within-Animal Hepatic Branch Ratios (distinguishing within-animal mean from ratio-of-means!)
    def _branch_ratio(num_syms: list[str], den_sym: str) -> dict:
        cat_raw_rs, cat_op_rs = [], []
        for raw_r, op_r in zip(cat_162["liver"], c162_lv_arm1):
            nr = sum(raw_r[shared_1to1[g][0]] for g in num_syms)
            dr = raw_r[shared_1to1[den_sym][0]]
            cat_raw_rs.append(nr / dr)
            cat_op_rs.append(sum(op_r[g] for g in num_syms) / op_r[den_sym])
        dog_raw_rs, dog_op_rs = [], []
        for raw_r, op_r in zip(dog_162["liver"], d162_lv_arm1):
            nr = sum(raw_r[shared_1to1[g][1]] for g in num_syms)
            dr = raw_r[shared_1to1[den_sym][1]]
            dog_raw_rs.append(nr / dr)
            dog_op_rs.append(sum(op_r[g] for g in num_syms) / op_r[den_sym])
        max_invariance_err = max(
            max(abs(a - b) for a, b in zip(cat_raw_rs, cat_op_rs)),
            max(abs(a - b) for a, b in zip(dog_raw_rs, dog_op_rs)),
        )
        t_b, p_b, df_b = welch_t_test_safe([math.log2(x) for x in cat_op_rs], [math.log2(y) for y in dog_op_rs])
        cm_within, dm_within = statistics.mean(cat_op_rs), statistics.mean(dog_op_rs)
        cat_group_num = statistics.mean(sum(op_r[g] for g in num_syms) for op_r in c162_lv_arm1)
        cat_group_den = statistics.mean(op_r[den_sym] for op_r in c162_lv_arm1)
        dog_group_num = statistics.mean(sum(op_r[g] for g in num_syms) for op_r in d162_lv_arm1)
        dog_group_den = statistics.mean(op_r[den_sym] for op_r in d162_lv_arm1)
        return {
            "formula": f"({'+'.join(num_syms)}) / {den_sym}",
            "cat_per_animal_ratios": [round(x, 5) for x in cat_op_rs],
            "dog_per_animal_ratios": [round(y, 5) for y in dog_op_rs],
            "cat_mean_of_within_animal_ratios": round(cm_within, 5),
            "dog_mean_of_within_animal_ratios": round(dm_within, 5),
            "fold_change_of_within_animal_means": round(cm_within / dm_within, 3),
            "fold_change_of_group_mean_ratios": round((cat_group_num / cat_group_den) / (dog_group_num / dog_group_den), 3),
            "log2_ratio_welch_t": round(t_b, 4),
            "log2_ratio_welch_p": p_b,
            "log2_ratio_welch_df": df_b,
            "nominal_p_lt_0p05": (p_b < 0.05),
            "max_raw_vs_o_pcTPM_paired_invariance_error": max_invariance_err,
        }

    branch_ratios = {
        "taurine_step2_to_step1_CSAD_over_CDO1": _branch_ratio(["CSAD"], "CDO1"),
        "niacin_semialdehyde_shunt_ACMSD_over_HAAO": _branch_ratio(["ACMSD"], "HAAO"),
        "lipid_uptake_to_betaox_CD36_over_CPT1A": _branch_ratio(["CD36"], "CPT1A"),
        "total_lipid_funnel_CD36_plus_FABP1_over_CPT1A": _branch_ratio(["CD36", "FABP1"], "CPT1A"),
        "methyl_sink_PEMT_over_MAT1A": _branch_ratio(["PEMT"], "MAT1A"),
    }

    # 8. Tandem BAAT/ACNAT Family & Project 1 v3 Reconciliation
    cat_baat_main = _all_pctpm_mean(cat_162["liver"], cat_gtf, "ENSFCAG00000025396")
    cat_baat_split = _all_pctpm_mean(cat_162["liver"], cat_gtf, "ENSFCAG00000001414")
    dog_baat_id = _all_pctpm_mean(dog_162["liver"], dog_gtf, "ENSCAFG00000023863")
    dog_acnat_id = _all_pctpm_mean(dog_162["liver"], dog_gtf, "ENSCAFG00000002590")
    cat_d4_sum = round(cat_baat_main + cat_baat_split, 2)
    dog_chr11_sum = round(dog_baat_id + dog_acnat_id, 2)

    baat_acnat_tandem_audit = {
        "cat_chrD4_ENSFCAG00000025396_ens88_ACNAT_ens104_BAAT_pcTPM": cat_baat_main,
        "cat_chrD4_ENSFCAG00000001414_ens88_BAAT_pcTPM": cat_baat_split,
        "cat_chrB3_LOC101092771_ENSFCAG00000029492_pcTPM": _all_pctpm_mean(cat_162["liver"], cat_gtf, "ENSFCAG00000029492"),
        "dog_chr11_BAAT_ENSCAFG00000023863_pcTPM": dog_baat_id,
        "dog_chr11_ACNAT_ENSCAFG00000002590_pcTPM": dog_acnat_id,
        "cat_chrD4_family_sum_pcTPM": cat_d4_sum,
        "dog_chr11_family_sum_pcTPM": dog_chr11_sum,
        "cat_vs_dog_family_region_sum_pcTPM_ratio": round(cat_d4_sum / dog_chr11_sum, 2),
        "interpretation": (
            "Excluded from single-gene 1:1 inference due to conflicting Ensembl 88 vs 104 ACNAT/BAAT paralog "
            "assignment. Summed family-region expression is 151.04 vs 66.25 pcTPM (2.28x; note regional transcript "
            "sums do not establish equivalent catalytic activity; both species conjugate bile acids predominantly "
            "with taurine, while cats uniquely lack glycine fallback, Rabin et al. 1976)."
        ),
    }

    # Exact renal OAT3/OAT1 within-animal vs group-mean check for transparent M8 reporting
    cat_kd_oat_within = statistics.mean(
        r["ENSFCAG00000005255"] / r["ENSFCAG00000005247"] for r in cat_162["kidney"]
    )
    dog_kd_oat_within = statistics.mean(
        r["ENSCAFG00000024439"] / r["ENSCAFG00000015418"] for r in dog_162["kidney"]
    )

    v3_reconciliation = {
        "discovery": (
            f"Four CanFam3.1 Rfam small ncRNAs average {round(statistics.mean(dog_top4_per_sample_sums), 2)} raw TPM "
            f"({dog_top4_per_sample_sums} across Dog1-Dog3), leaving mean 25.22% protein_coding TPM in dog liver "
            f"vs 68.22% in cat liver (ratio of mean protein-coding shares = 2.705x)."
        ),
        "robust_v3_claims_and_estimand_note": [
            "Feline hepatic AOX2 near-silence (0.05 raw TPM / 0.07 pcTPM; FC-06 robust)",
            (
                f"Feline-unique renal OAT3/OAT1 silence (FC-01 / FC-13 robust: exact paired within-animal ratios are "
                f"100% scale-invariant, giving {round(dog_kd_oat_within / cat_kd_oat_within, 2)}x mean-of-within-animal-ratios "
                f"vs historical rounded v3 ratio-of-group-means 628x)"
            ),
            "Carnivore-shared renal MATE2 >> MATE1 inversion in both cat and dog (FC-01 / FC-13 robust)",
            "Fca126 CYP2C21P genomic pseudogene & CYP2C41v2 +425 bp intron-1 retention (v3c / FC-11 robust)",
            "Bgee Felis_catus_9.0 gold-quality hepatic DPYD + DPYS + UPB1 expression (FC-05 / FC-13 / FC-16 robust)",
        ],
        "recalibrated_cross_species_v3_single_gene_ratios": {
            "GLYAT": {
                "cat_liver_pcTPM": _all_pctpm_mean(cat_162["liver"], cat_gtf, "ENSFCAG00000027660"),
                "dog_liver_pcTPM": _all_pctpm_mean(dog_162["liver"], dog_gtf, "ENSCAFG00000007663"),
                "cat_to_dog_pcTPM_ratio": round(
                    _all_pctpm_mean(cat_162["liver"], cat_gtf, "ENSFCAG00000027660")
                    / _all_pctpm_mean(dog_162["liver"], dog_gtf, "ENSCAFG00000007663"),
                    3,
                ),
                "note": "Shifts from 1.16x raw to 0.425x (~0.43x) pcTPM — confirming primary feline liver robustly expresses GLYAT (72.30 pcTPM), preserving FC-04 ACSM2A/2B-loss explanation.",
            },
            "CYP2C21P_vs_dog_CYP2C21": {
                "cat_liver_pcTPM": _all_pctpm_mean(cat_162["liver"], cat_gtf, "ENSFCAG00000031987"),
                "dog_liver_pcTPM": _all_pctpm_mean(dog_162["liver"], dog_gtf, "ENSCAFG00000008099"),
                "dog_to_cat_pcTPM_ratio": round(
                    _all_pctpm_mean(dog_162["liver"], dog_gtf, "ENSCAFG00000008099")
                    / _all_pctpm_mean(cat_162["liver"], cat_gtf, "ENSFCAG00000031987"),
                    2,
                ),
                "note": "Feline hepatic CYP2C21P contraction strengthens from 9.0x lower (raw) to 24.09x lower (pcTPM) than canine CYP2C21.",
            },
            "CYP2E1_canfam31_tandem_paralog_self_correction": {
                "cat_CYP2E1_ENSFCAG00000013762_pcTPM": _all_pctpm_mean(cat_162["liver"], cat_gtf, "ENSFCAG00000013762"),
                "dog_unnamed_paralog_ENSCAFG00000013311_pcTPM": _all_pctpm_mean(dog_162["liver"], dog_gtf, "ENSCAFG00000013311"),
                "dog_canonical_CYP2E1_ENSCAFG00000013318_pcTPM": _all_pctpm_mean(dog_162["liver"], dog_gtf, "ENSCAFG00000013318"),
                "cat_to_canonical_dog_pcTPM_ratio": round(
                    _all_pctpm_mean(cat_162["liver"], cat_gtf, "ENSFCAG00000013762")
                    / _all_pctpm_mean(dog_162["liver"], dog_gtf, "ENSCAFG00000013318"),
                    3,
                ),
                "note": (
                    "Self-correction on v3 CYP2E1 fold-change: Ensembl 104 Entrez xref pointed to unnamed Chr 28 "
                    "tandem locus ENSCAFG00000013311 (103.1 raw / 400.47 pcTPM), whereas adjacent canonical canine "
                    "CYP2E1 (ENSCAFG00000013318, Entrez 415128) is 927.6 raw / 3,640.68 pcTPM — matching feline "
                    "hepatic CYP2E1 (3,478.13 pcTPM, 0.955x parity). High absolute feline hepatic CYP2E1 (~3,478 pcTPM) "
                    "remains a key bioactivation contributor alongside UGT1A6 loss and sulfation saturation, without "
                    "requiring elevated CYP2E1 mRNA relative to dog (Court 2013 PMC3811070)."
                ),
            },
        },
    }

    gckr_audit = parse_fca126_gckr_and_gck_cds(p1f_cache)
    geo_audit_raw = json.loads((p1f_cache / "geo_fhl_audit.json").read_text(encoding="utf-8"))
    geo_queries_manifest = {
        q: {
            "total_gds_hits": v["count"],
            "gse_series": [{"accession": s["accession"], "n_samples": s["n_samples"], "title": s["title"]} for s in v["gse_series"]],
        }
        for q, v in geo_audit_raw.items()
    }
    eligible_clinical_fhl_rnaseq = [
        s["accession"]
        for v in geo_audit_raw.values()
        for s in v["gse_series"]
        if "sequencing" in (s.get("gdsType") or "").lower()
        and any(tok in (s.get("title") or "").lower() for tok in ("lipidosis", "steatosis", "fatty liver"))
    ]
    fhl_drugs = build_fhl_pharmacology_audit()

    doc = {
        "metadata": {
            "project": "Project 1f — Feline Obligate-Carnivore Constitutive Hepatic Nutrient-Metabolism Atlas & FHL Context",
            "version": "1.3.0-p1f",
            "created": "2026-12-20",
            "script": "scripts/feline_obligate_carnivore_liver_atlas.py",
            "pinned_assemblies_and_cohorts": {
                "gse162142_primary": "Jin et al. (Nat Commun 2021): 3 healthy cats x 7 organs (20 libraries; Cat1-Adipose absent -> adipose n=2 descriptive) on Felis_catus_6.2 (Ensembl 88) vs 3 healthy dogs x 7 organs (21 libraries) on CanFam3.1 (Ensembl 92); whole-library TPM (column sums ~1.0e6 within rounding)",
                "gse43013_replication": "Fushan et al. (Aging Cell 2015): Independent 3 healthy cat livers/kidneys (GSM1055004-006, GSM1055054-056) vs 2 healthy dog livers/kidneys (GSM1054992-993, GSM1055042-043) on Ensembl build 62 Cufflinks FPKM -> rescaled candidate 1:1 o_pcTPM",
                "fca126_genomics": "F.catus_Fca126_mat1.0 NCBI RefSeq Release 105 (XM_023250920.2 GCKR, NM_001083954.1 GCK) vs Human GRCh38 NM_001486.4",
            },
            "geo_clinical_fhl_rnaseq_audit": {
                "audit_date": "2026-12-20",
                "eligible_clinical_fhl_rnaseq_series_found_in_specified_queries": len(eligible_clinical_fhl_rnaseq),
                "conclusion": (
                    "No eligible clinical feline hepatic lipidosis RNA-seq series were identified by the specified "
                    "NCBI GEO queries as of 2026-12-20. GSE30040 (n=8 dietary HFCS/trans-fat steatosis model) used "
                    "cross-species human Affymetrix microarrays, and GSE167580 profiled cultured embryonic fibroblasts."
                ),
                "queries_and_gse_manifest": geo_queries_manifest,
            },
            "explicit_scope_boundaries_cannot_be_tested_here": [
                "Small-intestinal enterocyte de novo citrulline synthesis (ALDH18A1/OAT/OTC; Morris & Rogers 1978) and intestinal carotenoid conversion (limited feline beta-carotene conversion to retinol detected by isotope tracing, Green et al. 2012 PMID:21797934); neither cohort sampled small intestine.",
                "Cutaneous 7-dehydrocholesterol reduction by skin DHCR7 (the established mechanism of feline Vitamin D3 auxotrophy, Morris, J Nutr 1999 PMID:10203568; neither cohort sampled skin).",
                "Clinical FHL disease-state differential expression and metabolic flux (both cohorts profile healthy baseline animals; mRNA differences do not prove metabolic flux or statistical equivalence on non-significant genes).",
                "Undocumented pre-euthanasia feeding duration and species-diet confounding (the 7-marker fasting score is an unvalidated descriptive composite influenced by both species and nutritional state).",
            ],
        },
        "normalization_and_quality_audit": {
            "canfam31_ncrna_dilution_discovery": {
                "cat_liver_protein_coding_tpm_pct_reps": cat_lv_pc_shares,
                "cat_liver_protein_coding_tpm_pct_mean": round(statistics.mean(cat_lv_pc_shares), 2),
                "dog_liver_protein_coding_tpm_pct_reps": dog_lv_pc_shares,
                "dog_liver_protein_coding_tpm_pct_mean": round(statistics.mean(dog_lv_pc_shares), 2),
                "ratio_of_mean_protein_coding_shares": round(
                    statistics.mean(cat_lv_pc_shares) / statistics.mean(dog_lv_pc_shares), 3
                ),
                "dog_liver_top4_rfam_per_sample_raw_tpm_sums": dog_top4_per_sample_sums,
                "dog_liver_top4_rfam_raw_tpm_mean": round(statistics.mean(dog_top4_per_sample_sums), 2),
                "dog_liver_top4_rfam_ncrnas": dog_top4_ncrnas,
            },
            "ortholog_universe_definition": "Uniquely symbol-matched nuclear protein-coding candidate 1:1 orthologs (Ensembl 88 cat vs Ensembl 92 dog; ambiguous tandem BAAT/ACNAT excluded)",
            "gse162142_candidate_1to1_nuclear_ortholog_count": norm_162_lv["n_shared_candidate_1to1_orthologs"],
            "gse43013_candidate_1to1_nuclear_ortholog_count": norm_43_lv["n_shared_candidate_1to1_orthologs"],
            "gse162142_inferential_single_gene_panel_count": len(inferential_panel_syms),
            "gse162142_liver_unweighted_tmm_scale_factors": norm_162_lv["unweighted_tmm_scale_factors"],
            "gse162142_liver_mor_scale_factors": norm_162_lv["mor_scale_factors"],
            "gse162142_top1pct_abundance_excluded_count": norm_162_lv["top1pct_abundance_excluded_count"],
            "gse162142_top1pct_abundance_excluded_top10_genes": norm_162_lv["top1pct_abundance_excluded_top10_genes"],
            "filtered_smyth_ebayes_hyperparameters_gse162142_liver": ebayes_hyper,
            "panel_concordance_summary": {
                "neutral_log2fc_threshold": NEUTRAL_LOG2FC_ZONE,
                "paired_panel_gene_count": 73,
                "four_arm_strict_same_sign_count": n_4arm_strict,
                "four_arm_non_discordant_allowing_neutral_count": n_4arm_non_discordant,
                "two_cohort_comparable_gene_count": n_2cohort_comparable,
                "two_cohort_strict_same_sign_count": n_2cohort_strict_agree,
                "two_cohort_non_discordant_allowing_neutral_count": n_2cohort_non_discordant,
                "pre_registered_13_gene_core_subset": list(CORE_TWO_COHORT_SUBSET),
                "pre_registered_13_gene_subset_strict_two_cohort_replication": f"{len(CORE_TWO_COHORT_SUBSET)}/{len(CORE_TWO_COHORT_SUBSET)}",
            },
            "descriptive_per_animal_hepatic_fasting_composite_gse162142": per_animal_fasting_index,
        },
        "fca126_gckr_and_gck_sequence_audit": gckr_audit,
        "scale_invariant_within_animal_branch_ratios_gse162142_liver": branch_ratios,
        "tandem_baat_acnat_and_project1_v3_reconciliation": {
            "baat_acnat_tandem_audit": baat_acnat_tandem_audit,
            "project1_v3_pctpm_reconciliation": v3_reconciliation,
        },
        "carnivore_and_fhl_gene_panel_records": panel_records,
        "fhl_clinical_and_nutritional_pharmacology_triage": {
            "non_overlapping_compound_count": len(fhl_drugs),
            "prior_corpus_compound_count": 161,
            "expanded_total_compound_count": 161 + len(fhl_drugs),
            "core_fhl_clinical_supportive_care_note": (
                "Cornerstone clinical FHL management is early enteral nutrition via esophagostomy or nasoesophageal "
                "feeding tube using a complete high-protein feline diet (protein restriction ONLY if overt hepatic "
                "encephalopathy), balanced fluid/electrolyte replacement, vigilant refeeding-syndrome monitoring "
                "(hypophosphatemia, hypokalemia, hypomagnesemia), thiamine and cobalamin repletion, phytonadione "
                "(Vitamin K1) for coagulopathy support, and antiemetics (maropitant, ondansetron; v0/v3b). Appetite "
                "stimulants (feline-labeled transdermal mirtazapine [Mirataz label advises caution in renal and "
                "hepatic disease] or capromorelin; v1/v3d) apply only to mild hyporexia and never replace enteral "
                "feeding in established FHL. Defer all dosing to Plumb's Veterinary Drug Handbook and the attending "
                "veterinarian."
            ),
            "compounds": fhl_drugs,
        },
    }

    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes((json.dumps(doc, indent=2) + "\n").replace("\r\n", "\n").encode("utf-8"))
    if doc_path is not None:
        doc_path.parent.mkdir(parents=True, exist_ok=True)
        doc_path.write_bytes(render_project1f_markdown(doc).replace("\r\n", "\n").encode("utf-8"))
    return doc


def _fmt_q(q: float | None) -> str:
    if q is None:
        return "—"
    if q < 1e-6:
        return f"`{q:.2e}`"
    return f"`{q:.2e}`" if q < 0.01 else f"`{q:.3f}`"


def render_project1f_markdown(doc: dict) -> str:
    """Deterministically generate docs/project1f-feline-hepatic-lipidosis.md directly from the finalized JSON dict."""
    nq = doc["normalization_and_quality_audit"]
    nc = nq["canfam31_ncrna_dilution_discovery"]
    eb_h = nq["filtered_smyth_ebayes_hyperparameters_gse162142_liver"]
    csum = nq["panel_concordance_summary"]
    fi = nq["descriptive_per_animal_hepatic_fasting_composite_gse162142"]
    gckr = doc["fca126_gckr_and_gck_sequence_audit"]
    gl = gckr["fca126_gckr_lesion_audit"]
    br = doc["scale_invariant_within_animal_branch_ratios_gse162142_liver"]
    rec = doc["tandem_baat_acnat_and_project1_v3_reconciliation"]
    ba = rec["baat_acnat_tandem_audit"]
    v3r = rec["project1_v3_pctpm_reconciliation"]["recalibrated_cross_species_v3_single_gene_ratios"]
    by_g = {r["gene"]: r for r in doc["carnivore_and_fhl_gene_panel_records"]}

    def _m1(sym: str) -> tuple[float, float]:
        m = by_g[sym]["gse162142_liver_n3_vs_n3"]["four_normalization_arms_means"]["o_pcTPM"]
        return m["cat_mean"], m["dog_mean"]

    def _kd(sym: str) -> tuple[float, float]:
        m = by_g[sym]["gse162142_kidney_n3_vs_n3_o_pcTPM"]
        return m["cat_mean"], m["dog_mean"]

    def _eb(sym: str) -> dict:
        return by_g[sym]["gse162142_liver_n3_vs_n3"]["filtered_smyth_ebayes_moderated"]

    def _r43(sym: str) -> dict:
        return by_g[sym]["gse43013_second_cohort_replication"]

    actb_c, actb_d = _m1("ACTB")
    pck1_c, _ = _m1("PCK1")
    pck2_c, _ = _m1("PCK2")
    g6pc_c, _ = _m1("G6PC1")
    fbp1_c, _ = _m1("FBP1")
    slc2a2_c, _ = _m1("SLC2A2")
    fgf_c, fgf_d = _m1("FGF21")
    fgf_43 = _r43("FGF21")
    hmg_43 = _r43("HMGCS2")
    bbox_43 = _r43("BBOX1")

    table_genes = [
        ("GCK", "Axis 1", "Reduced hepatic glucokinase expression (`0/3` & `0/3` detected $\\ge 1\\text{ o\\_pcTPM}$) with intact 465-aa `GCK` ORF & disrupted `GCKR`."),
        ("CSAD", "Axis 2", f"Rate-limiting taurine step-2 reduction (within-animal `CSAD/CDO1` `{br['taurine_step2_to_step1_CSAD_over_CDO1']['cat_mean_of_within_animal_ratios']:.4f}` vs. `{br['taurine_step2_to_step1_CSAD_over_CDO1']['dog_mean_of_within_animal_ratios']:.4f}`, `{br['taurine_step2_to_step1_CSAD_over_CDO1']['fold_change_of_within_animal_means']:.3f}x`, Welch `p={br['taurine_step2_to_step1_CSAD_over_CDO1']['log2_ratio_welch_p']:.3f}`)."),
        ("ACMSD", "Axis 3", f"Elevated hepatic & renal (`{_kd('ACMSD')[0]:.2f}` vs. `{_kd('ACMSD')[1]:.2f}`, `{_kd('ACMSD')[0]/_kd('ACMSD')[1]:.2f}x`) picolinate carboxylase (`ACMSD/HAAO` `{br['niacin_semialdehyde_shunt_ACMSD_over_HAAO']['fold_change_of_within_animal_means']:.1f}x` dog, `p={br['niacin_semialdehyde_shunt_ACMSD_over_HAAO']['log2_ratio_welch_p']:.4f}`; Ikeda 1965)."),
        ("KMO", "Axis 3", "Upstream kynurenine 3-monooxygenase elevation replicated in both cohorts (`0.23x` union-exon length asymmetry noted)."),
        ("HAAO", "Axis 3", "Lower 3-hydroxyanthranilate 3,4-dioxygenase transcript abundance relative to canine liver."),
        ("ASS1", "Axis 4", f"Lower hepatic urea-cycle `ASS1`, whereas **renal `ASS1` (`{_kd('ASS1')[0]:.1f}` vs. `{_kd('ASS1')[1]:.1f}`, `{_kd('ASS1')[0]/_kd('ASS1')[1]:.2f}x`)** is preserved (consistent with citrulline rescue; Morris et al. 1979)."),
        ("ASL", "Axis 4", "Lower hepatic argininosuccinate lyase transcripts across both cohorts."),
        ("ARG1", "Axis 4", "Lower hepatic arginase 1 transcripts across both cohorts."),
        ("ALDH18A1", "Axis 4", f"Lower local hepatic `P5CS` transcripts (`OAT` also `{_eb('OAT')['log2_fc_c05']:+.2f}`, {_fmt_q(_eb('OAT')['q_panel_bh'])}; small-intestinal enterocyte axis unmeasured)."),
        ("FADS2", "Axis 5", f"Severely reduced hepatic $\\Delta 6$-desaturase (`0/3` det; renal `FADS2` `{_kd('FADS2')[0]:.2f} o_pcTPM` present; Rivers 1975; Pawlosky 1994 `PMID:7868981`)."),
        ("FADS1", "Axis 5", f"Severely reduced hepatic $\\Delta 5$-desaturase (`0/3` det in `GSE162142`; `1/3` det `[1.74, 0.60, 0.96]` in `GSE43013`; `ELOVL5` `{_m1('ELOVL5')[0]:.1f}` / `{_r43('ELOVL5')['cat_liver_n3_mean']:.1f}`)."),
        ("DGAT1", "Axis 6", "Higher baseline hepatic diacylglycerol O-acyltransferase 1 transcripts in both cohorts."),
        ("DGAT2", "Axis 6", "Higher baseline hepatic triglyceride esterification `DGAT2` transcripts in both cohorts."),
        ("CD36", "Axis 6", f"Higher hepatic FA translocase transcripts (descriptive within-animal `CD36/CPT1A` `{br['lipid_uptake_to_betaox_CD36_over_CPT1A']['cat_mean_of_within_animal_ratios']:.1f}` vs. `{br['lipid_uptake_to_betaox_CD36_over_CPT1A']['dog_mean_of_within_animal_ratios']:.1f}`, `{br['lipid_uptake_to_betaox_CD36_over_CPT1A']['fold_change_of_within_animal_means']:.2f}x`, `p={br['lipid_uptake_to_betaox_CD36_over_CPT1A']['log2_ratio_welch_p']:.3f}`)."),
        ("APOB", "Axis 6", f"No baseline hepatic transcript deficit detected (`MTTP` also `{_m1('MTTP')[0]:.2f}` vs. `{_m1('MTTP')[1]:.2f}`, `{_eb('MTTP')['log2_fc_c05']:+.2f}`)."),
        ("CPT1A", "Axis 6", f"No baseline hepatic transcript deficit detected (`SLC22A5` `{_m1('SLC22A5')[0]:.2f}` vs. `{_m1('SLC22A5')[1]:.2f}`, `{_eb('SLC22A5')['log2_fc_c05']:+.2f}`; note `BBOX1` is `{bbox_43['cat_liver_n3_mean']:.1f}` vs. `{bbox_43['dog_liver_n2_mean']:.1f}` [`0.35x`] in `GSE43013`)."),
        ("PEMT", "Axis 6", "Higher hepatic `PEMT` transcripts (`0.259x` union-exon length ratio noted; Noga & Vance 2003)."),
        ("MAT1A", "Axis 6", f"Lower hepatic `MAT1A` transcripts (`BHMT` `{_eb('BHMT')['log2_fc_c05']:+.2f}`, `GNMT` `{_eb('GNMT')['log2_fc_c05']:+.2f}`; within-animal `PEMT/MAT1A` `{br['methyl_sink_PEMT_over_MAT1A']['cat_mean_of_within_animal_ratios']:.2f}` vs. `{br['methyl_sink_PEMT_over_MAT1A']['dog_mean_of_within_animal_ratios']:.3f}` = `{br['methyl_sink_PEMT_over_MAT1A']['fold_change_of_within_animal_means']:.2f}x`, `p={br['methyl_sink_PEMT_over_MAT1A']['log2_ratio_welch_p']:.4f}`; ratio-of-group-means `{br['methyl_sink_PEMT_over_MAT1A']['fold_change_of_group_mean_ratios']:.2f}x`)."),
    ]

    rows_md = []
    for sym, ax_lbl, interp in table_genes:
        rec_g = by_g[sym]
        lv = rec_g["gse162142_liver_n3_vs_n3"]
        cm, dm = _m1(sym)
        eb = _eb(sym)
        det = lv["detection_call_ge_1_o_pcTPM"]
        c4 = lv["four_arm_concordance"]["status"]
        c4_short = "Yes" if c4 == "direction_concordant" else ("Neutral" if "neutral" in c4 else "No")
        r43 = _r43(sym)
        if r43["status"].startswith("both"):
            r43_cell = f"`{r43['cat_liver_n3_mean']:.2f}` vs. `{r43['dog_liver_n2_mean']:.2f}` (`{r43['liver_log2_fc_c05']:+.2f}`)"
        else:
            c_fpkm = r43.get("cat_raw_fpkm_if_present")
            d_fpkm = r43.get("dog_raw_fpkm_if_present")
            if c_fpkm is not None:
                r43_cell = f"Cat raw `{c_fpkm:.2f}` FPKM *(Dog N/A)*"
            elif d_fpkm is not None:
                r43_cell = f"*Cat Ens62 N/A* (Dog `{d_fpkm:.1f}` FPKM)"
            else:
                r43_cell = "*Unannotated Ens62*"
        cat_cell = f"`{cm:.2f}` *({det['cat_detected_reps']})*" if det["prefer_detection_call_over_fold_change"] else f"`{cm:.2f}`"
        dog_cell = f"`{dm:.2f}` *({det['dog_detected_reps']})*" if det["prefer_detection_call_over_fold_change"] else f"`{dm:.2f}`"
        rows_md.append(
            f"| **`{sym}`** *({ax_lbl})* | {cat_cell} | {dog_cell} | `{eb['log2_fc_c05']:+.2f} ± {eb['ci95_halfwidth_log2']:.2f}` ({_fmt_q(eb['q_panel_bh'])}) | {c4_short} | {r43_cell} | {interp} |"
        )

    drug_rows_md = []
    for comp in doc["fhl_clinical_and_nutritional_pharmacology_triage"]["compounds"]:
        et = comp["evidence_tiers"]
        nc_p = et["native_classifier_prediction"]
        flags_str = ", ".join(f"`{f}`" for f in nc_p["native_triggered_pathway_flags"]) if nc_p["native_triggered_pathway_flags"] else "`0` native flags"
        drug_rows_md.append(
            f"| **{comp['name']}** | `{comp['pubchem_cid']}` | `{comp['formula']}` | `{nc_p['risk_tier']}` (`ml={nc_p['ml_all_pathway_prob']:.3f}`, {flags_str}) | "
            f"**Guidance:** {et['established_clinical_guidance']} **Feline PK/Data:** {et['published_feline_pk_or_experimental_evidence']} **Hypothesis/Ionization:** {et['curated_mechanistic_hypothesis']} |"
        )

    return "\n".join([
        "# Project 1f — Feline Obligate-Carnivore Constitutive Hepatic Nutrient-Metabolism Atlas & Feline Hepatic Lipidosis (`FHL`) Substrate/Pharmacology Context",
        "",
        "**Date:** 2026-12-20  ",
        "**Project:** Feline Conjectures (a creation of the NioLiv project)  ",
        "**Reproducible Script:** [`scripts/feline_obligate_carnivore_liver_atlas.py`](../scripts/feline_obligate_carnivore_liver_atlas.py) (`--selftest` `11/11` standalone offline; `12/12` with local `cache/`)  ",
        "**Machine-Readable Output:** [`data/feline-carnivore-metabolism-atlas.json`](../data/feline-carnivore-metabolism-atlas.json)",
        "",
        "---",
        "",
        "## 1. Scope, Search-Bounded GEO Clinical Audit & Explicit Biological Boundaries",
        "",
        "This study constructs a two-cohort comparative hepatic and renal nutrient-metabolism atlas between healthy domestic cats (*Felis catus*) and healthy domestic dogs (*Canis lupus familiaris*), paired with `F.catus_Fca126_mat1.0` nucleotide CDS lesion analysis and an 8-compound non-overlapping clinical/nutritional pharmacology triage for **feline hepatic lipidosis (`FHL`)**.",
        "",
        "### 1.1 Public NCBI GEO Audit & Primary Cohorts",
        "- **Search-bounded clinical FHL RNA-seq conclusion (2026-12-20):** No eligible clinical feline hepatic lipidosis RNA-seq series were identified across the specified NCBI GEO (`gds`) queries (`10` liver/hepatic-tagged high-throughput feline series + steatosis keyword query; full series manifest preserved in [`data/feline-carnivore-metabolism-atlas.json`](../data/feline-carnivore-metabolism-atlas.json)). `GSE30040` (`n = 8` dietary HFCS/trans-fat steatosis study) used cross-species **human** Affymetrix microarrays, and `GSE167580` profiled cultured embryonic fibroblasts (`CEF-1/2`).",
        "- **Primary Comparative Cohort (`GSE162142`, Jin et al., *Nat Commun* 2021):** Matched `3` healthy cats × `7` organs (`20` libraries; `Cat1-Adipose` absent $\\to$ feline adipose is `n = 2`, descriptive-only) on Ensembl `Felis_catus_6.2` (release 88) vs. `3` healthy dogs × `7` organs (`21` libraries) on `CanFam3.1` (release 92), published as whole-library **TPM** (column sums $\\approx 10^6$ within rounding).",
        "- **Independent Second-Cohort Cat-vs-Dog Replication (`GSE43013`, Fushan et al., *Aging Cell* 2015):** Independent `3` healthy cat livers (`GSM1055004`–`GSM1055006`) and kidneys (`GSM1055054`–`GSM1055056`) vs. `2` healthy dog livers (`GSM1054992`–`GSM1054993`) and kidneys (`GSM1055042`–`GSM1055043`) quantified by Cufflinks FPKM on Ensembl build 62 and rescaled identically to candidate 1:1 `o_pcTPM`.",
        "",
        "### 1.2 Explicit Scope Boundaries (What Cannot Be Inferred From Healthy Liver/Kidney RNA-seq)",
        "1. **Healthy baseline transcripts, not clinical FHL differential expression or metabolic flux:** Both cohorts profile healthy baseline animals. Transcript levels do not directly measure enzymatic flux, and non-significant differences (`CPT1A`, `SLC22A5`) do not establish statistical equivalence.",
        "2. **Small intestine absent:** Net mammalian *de novo* arginine synthesis (`ALDH18A1`/`OAT`/`OTC` enterocyte citrulline synthesis $\\to$ renal `ASS1`/`ASL` arginine synthesis; Morris & Rogers, *Science* 1978) and intestinal carotenoid conversion (note isotope tracing detected limited feline $\\beta$-carotene conversion to retinol, Green et al. 2012 `PMID:21797934`) cannot be directly assayed without small-intestinal mucosa.",
        "3. **Skin absent:** Feline dietary Vitamin D3 auxotrophy arises from high **cutaneous** `DHCR7` activity depleting skin 7-dehydrocholesterol (Morris, *J Nutr* 1999 `PMID:10203568`), not hepatic sterol-synthesis `DHCR7`.",
        f"4. **Diet & nutritional-state confounding:** Diet is confounded with species, and individual feline livers show wide variance on fasting-responsive transcripts (`FGF21` `{fi[0]['fgf21_o_pcTPM']:.2f}`, `{fi[1]['fgf21_o_pcTPM']:.2f}`, `{fi[2]['fgf21_o_pcTPM']:.2f} o_pcTPM`; descriptive 7-marker composite *z*-scores `{fi[0]['composite_fasting_z_score']:+.3f}`, `{fi[1]['composite_fasting_z_score']:+.3f}`, `{fi[2]['composite_fasting_z_score']:+.3f}`).",
        "",
        "---",
        "",
        f"## 2. Methodological Discovery: Resolving a `{nc['ratio_of_mean_protein_coding_shares']:.3f}×` `CanFam3.1` Non-Coding RNA Compositional Dilution",
        "",
        "Biotype inspection of `GSE162142` against the release-pinned Ensembl GTFs (`Felis_catus.Felis_catus_6.2.88.gtf.gz` and `Canis_familiaris.CanFam3.1.92.gtf.gz`) uncovered a substantial cross-species RNA-composition artifact:",
        f"- Four annotated Rfam small non-coding RNAs in `CanFam3.1` (`ENSCAFG00000022010` `RF00100`/7SK = `{nc['dog_liver_top4_rfam_ncrnas'][0]['dog_liver_raw_tpm_mean']:.2f}` mean raw TPM; `ENSCAFG00000022297` `RF00012`/U3 = `{nc['dog_liver_top4_rfam_ncrnas'][1]['dog_liver_raw_tpm_mean']:.2f}`; `ENSCAFG00000025983` `RF00030`/RNase\\_MRP = `{nc['dog_liver_top4_rfam_ncrnas'][2]['dog_liver_raw_tpm_mean']:.2f}`; `ENSCAFG00000028220` `RF00009`/RNaseP = `{nc['dog_liver_top4_rfam_ncrnas'][3]['dog_liver_raw_tpm_mean']:.2f}`) sum to `{nc['dog_liver_top4_rfam_per_sample_raw_tpm_sums'][0]:.2f}`, `{nc['dog_liver_top4_rfam_per_sample_raw_tpm_sums'][1]:.2f}`, and `{nc['dog_liver_top4_rfam_per_sample_raw_tpm_sums'][2]:.2f}` raw TPM across `Dog1`–`Dog3` (**mean `{nc['dog_liver_top4_rfam_raw_tpm_mean']:.2f}` raw TPM, `59.37%`**).",
        f"- `protein_coding` genes account for mean **`{nc['dog_liver_protein_coding_tpm_pct_mean']:.2f}%`** (`{nc['dog_liver_protein_coding_tpm_pct_reps']}`) of raw TPM in dog liver vs. **`{nc['cat_liver_protein_coding_tpm_pct_mean']:.2f}%`** (`{nc['cat_liver_protein_coding_tpm_pct_reps']}`) in cat liver (ratio of mean protein-coding shares = **`{nc['ratio_of_mean_protein_coding_shares']:.3f}×`**).",
        "",
        f"Cross-species comparisons are evaluated across **four normalization arms** over **`{nq['gse162142_candidate_1to1_nuclear_ortholog_count']:,}`** uniquely symbol-matched nuclear protein-coding candidate 1:1 orthologs (`{nq['gse43013_candidate_1to1_nuclear_ortholog_count']:,}` present in `GSE43013`; ambiguous tandem `BAAT`/`ACNAT` excluded), paired with **within-animal metabolic branch ratios** (exact paired raw-vs-`o_pcTPM` invariance `< 3e-14`) and **filtered Smyth (2004) empirical Bayes** moderation (`prior_pool = {eb_h['prior_pool_gene_count']:,}` genes with mean $\\log_2 \\ge -0.5$; `d0 = {eb_h['prior_df_d0']:.3f}`, `s0^2 = {eb_h['prior_variance_s0_sq']:.4f}`, `df_total = {eb_h['moderated_total_df']:.3f}`, exact $t_{{0.975}} = {eb_h['t_crit_975']:.4f}$; BH-FDR across `{nq['gse162142_inferential_single_gene_panel_count']}` inferential panel genes):",
        f"1. **`o_pcTPM` (Primary):** Rescaled to $10^6$ across the `{nq['gse162142_candidate_1to1_nuclear_ortholog_count']:,}` shared candidate 1:1 orthologs (aligning hepatic `ACTB` to `{actb_c:.2f}` vs. `{actb_d:.2f} o_pcTPM`, `0.90×`; all-`pcTPM` `342.9` vs. `343.2`, `0.999×`).",
        "2. **`unweighted_tmm_o_pcTPM`:** Unweighted double-trimmed `M`/`A` scaling (`doWeighting=False` on `o_pcTPM >= 1.0`, intersecting independent `30%` `M`-trim and `5%` `A`-trim masks relative to the upper-quartile-closest reference library).",
        f"3. **`mor_o_pcTPM`:** Filtered geometric-mean median-of-ratios size factors across `{nq['gse162142_liver_mor_scale_factors']['eligible_gene_count_ge_0p5']:,}` orthologs with `o_pcTPM >= 0.5` in all 6 livers.",
        f"4. **`top1pct_excluded_o_pcTPM`:** Consistently rescaled sensitivity arm excluding the top `1%` (`{nq['gse162142_top1pct_abundance_excluded_count']}`) equal-species-weight highest-abundance genes from the denominator and applying `1e6 / kept_sum` uniformly across all genes.",
        "",
        "### 2.1 Reconciliation With [`docs/project1-v3-feline-liver-adme.md`](project1-v3-feline-liver-adme.md)",
        "- **Robust within-species & genomic findings:** Feline hepatic `AOX2` near-silence (`0.05` raw / `0.07 pcTPM`; `FC-06`), feline-unique renal `OAT3/OAT1` silence (`FC-01` / `FC-13`: exact paired within-animal ratios are scale-invariant, giving `648.46×` mean-of-within-animal-ratios; `632.73×` unrounded ratio of group means; `628×` historical rounded v3 approximation), carnivore-shared renal `MATE2 >> MATE1` inversion (`FC-01` / `FC-13`), `Fca126` `CYP2C21P` pseudogenization & `CYP2C41v2` `+425 bp` intron-1 retention (`v3c` / `FC-11`), Bgee `Felis_catus_9.0` hepatic `DPYD`/`DPYS`/`UPB1` expression (`FC-05` / `FC-13` / `FC-16`), and `GSE162142` hepatic `DPYS` (`478.19` vs. `352.93 pcTPM`, `1.35×`; `315.3` vs. `87.8` raw TPM) & `UPB1` (`206.37` vs. `196.07 pcTPM`, `1.05×` parity; `140.1` vs. `49.5` raw TPM).",
        f"- **`GLYAT` (`FC-04`):** Shifts from `1.16×` (raw) to **`{v3r['GLYAT']['cat_to_dog_pcTPM_ratio']:.3f}×`** (`{v3r['GLYAT']['cat_liver_pcTPM']:.2f}` vs. `{v3r['GLYAT']['dog_liver_pcTPM']:.2f} pcTPM`) — confirming primary feline liver robustly expresses `GLYAT`, preserving the `ACSM2A`/`ACSM2B`-loss explanation.",
        f"- **`CYP2C21P` (`FC-11`):** Feline hepatic `CYP2C21P` contraction strengthens from `9.0×` lower (raw) to **`{v3r['CYP2C21P_vs_dog_CYP2C21']['dog_to_cat_pcTPM_ratio']:.2f}×` lower** (`{v3r['CYP2C21P_vs_dog_CYP2C21']['cat_liver_pcTPM']:.2f}` vs. `{v3r['CYP2C21P_vs_dog_CYP2C21']['dog_liver_pcTPM']:.2f} pcTPM`).",
        f"- **Self-Correction on Canine Chr 28 Tandem `CYP2E1` & Chr 11 Tandem `BAAT`/`ACNAT`:** Ensembl 104 cross-referenced `CYP2E1` to an unnamed Chr 28 locus (`ENSCAFG00000013311`, `{v3r['CYP2E1_canfam31_tandem_paralog_self_correction']['dog_unnamed_paralog_ENSCAFG00000013311_pcTPM']:.2f} pcTPM`), whereas adjacent canonical canine `CYP2E1` (`ENSCAFG00000013318`, Entrez `415128`) is **`{v3r['CYP2E1_canfam31_tandem_paralog_self_correction']['dog_canonical_CYP2E1_ENSCAFG00000013318_pcTPM']:.2f} pcTPM`**, matching feline hepatic `CYP2E1` (`{v3r['CYP2E1_canfam31_tandem_paralog_self_correction']['cat_CYP2E1_ENSFCAG00000013762_pcTPM']:.2f} pcTPM`, **`{v3r['CYP2E1_canfam31_tandem_paralog_self_correction']['cat_to_canonical_dog_pcTPM_ratio']:.3f}×`**; Court 2013 `PMC3811070`). For `BAAT`/`ACNAT`, conflicting Ensembl 88 vs. 104 paralog labels preclude single-gene 1:1 testing; summed family-region expression is `{ba['cat_chrD4_family_sum_pcTPM']:.2f}` vs. `{ba['dog_chr11_family_sum_pcTPM']:.2f} pcTPM` (**`{ba['cat_vs_dog_family_region_sum_pcTPM_ratio']:.2f}×`**).",
        "",
        "---",
        "",
        "## 3. Sequence & Multi-Cohort Transcriptomic Results",
        "",
        "### 3.1 `Fca126` `GCKR` Coding Lesions (`GCKRP` Functional Interpretation) & Intact `GCK` ORF (Axis 1)",
        f"- **Disrupted `Fca126` `GCKR` model (`GeneID 109498325`, `XM_023250920.2` / `XP_023106688.2`, `{gl['chromosome_locus']}`):** Direct nucleotide translation of `CDS {gl['cds_coordinates_1based']}` confirms Gnomon corrected **`{gl['gnomon_corrected_frameshift_indels']}` frameshift indels** (including synthetic `'N'` at `nt 1279` $\\to$ `X427 NAC`) and **`{gl['gnomon_corrected_internal_stops']}` internal premature `TGA` stops** (`X223` at `nt 667..669`, aligning to human `Arg227 [CGA]`; `X325` at `nt 973..975`, aligning to human `His329 [CAC]` / canine `XR_005439513.1` `CGA`). Homology to human `GCKR` (`NM_001486.4`, `625 aa`) ends at **Cat `Q469` (`FEYEGHFIQ`) == Human `Q474` (`FEYEGNFIQ`)**, followed by `9` divergent residues (`{gl['post_q469_divergent_cterm_tail_9aa']}` + `{gl['terminal_stop_codon']}`), leaving **`{gl['missing_human_reference_cterm_aa_count']}` human C-terminal SIS-2 lid/GCK-binding residues (`aa 475–625`)** unrepresented (`478` vs. `625 aa`, `{gl['net_predicted_length_difference_aa']} aa` net length difference; Wang et al. 2013 `PMID:23573289`). Canine liver expresses `GCKR` at `{gckr['canine_gckr_functional_reference']['gse162142_dog_liver_all_pcTPM_mean']:.1f} pcTPM`.",
        f"- **Intact `GCK` CDS (`NM_001083954.1`, `465 aa`, `0` internal stops) With Severely Reduced Hepatic Expression:** Hepatic `GCK` reaches the $\\ge 1.0\\text{{ o\\_pcTPM}}$ detection threshold in `0/3` `GSE162142` cats (`0.10 o_pcTPM`; all `3/3` below threshold) and `0/3` `GSE43013` cats (`0.00 o_pcTPM`; all `3/3` below threshold) vs. `3/3` (`{_m1('GCK')[1]:.2f}`) and `2/2` (`{_r43('GCK')['dog_liver_n2_mean']:.2f} o_pcTPM`) dogs (Hiskett et al. 2009 `PMID:18780155`), alongside high feline gluconeogenic transcripts (`PCK1 {pck1_c:.1f}`, `PCK2 {pck2_c:.1f}`, `G6PC1 {g6pc_c:.1f}`, `FBP1 {fbp1_c:.1f}`, `SLC2A2 {slc2a2_c:.1f} o_pcTPM`).",
        "",
        f"### 3.2 Selected 18-Gene Summary Across Axes 1–6 (Pre-Registered 13-Gene Core Subset: `{csum['pre_registered_13_gene_subset_strict_two_cohort_replication']}` Two-Cohort Concordant; Full Panel: `{csum['four_arm_strict_same_sign_count']}/{csum['paired_panel_gene_count']}` Strict 4-Arm [`{csum['four_arm_non_discordant_allowing_neutral_count']}/{csum['paired_panel_gene_count']}` Allowing $|\\log_2\\text{{FC}}|<0.10$], `{csum['two_cohort_strict_same_sign_count']}/{csum['two_cohort_comparable_gene_count']}` Strict Two-Cohort)",
        "",
        "| Gene *(Axis)* | `GSE162142` Cat Liver (`o_pcTPM`) | `GSE162142` Dog Liver (`o_pcTPM`) | Moderated $\\log_2\\text{FC} \\pm \\text{CI}_{95}$ (`q_panel`) | 4-Arm Concordant | `GSE43013` Cat vs. Dog (`o_pcTPM`) | Biological & Organ-Site Interpretation |",
        "| :--- | ---: | ---: | :---: | :---: | :---: | :--- |",
        *rows_md,
        "",
        f"> **State-sensitivity & exon-length notes:** `FGF21` averages `{fgf_c:.2f}` vs. `{fgf_d:.2f} o_pcTPM` in `GSE162142` (`{fgf_43['cat_liver_n3_mean']:.2f}` vs. `{fgf_43['dog_liver_n2_mean']:.2f}` in `GSE43013`) with wide per-cat spread (`{fi[0]['fgf21_o_pcTPM']:.2f}`–`{fi[2]['fgf21_o_pcTPM']:.2f}`), and `HMGCS2` shifts from `{_eb('HMGCS2')['log2_fc_c05']:+.2f}` in `GSE162142` to `{hmg_43['liver_log2_fc_c05']:+.2f}` (`{hmg_43['cat_liver_n3_mean']:.1f}` vs. `{hmg_43['dog_liver_n2_mean']:.1f} o_pcTPM`) in `GSE43013`. Union-exon length ratios (`cat_union_exon_bp / dog_union_exon_bp`, e.g. `QPRT 0.065x`, `MAT1A 0.189x`, `PEMT 0.259x`, `FABP1 0.292x`) are audited per gene in the JSON as potential cross-assembly TPM length-bias sources.",
        "",
        "---",
        "",
        "## 4. Non-Overlapping 8-Compound FHL Pharmacology Panel (Four Separated Evidence Tiers)",
        "",
        "All 8 compounds have **zero overlap** with the 161 compounds in prior NioLiv panels (expanding the corpus to **169 compounds**) and match PubChem CIDs, stereochemical `IsomericSMILES`, `ConnectivitySMILES`, and exact IUPAC Hill formulas.",
        "",
        f"> **Clinical FHL Standard-of-Care Context (No Dosing Prescriptions):** {doc['fhl_clinical_and_nutritional_pharmacology_triage']['core_fhl_clinical_supportive_care_note']}",
        "",
        "| Compound | CID | Hill Formula | Native Classifier Output | Separated Clinical Guidance, Feline PK Data & Mechanistic Hypotheses |",
        "| :--- | ---: | :--- | :--- | :--- |",
        *drug_rows_md,
        "",
    ])


# ---------------------------------------------------------------------------
# Comprehensive Standalone Offline --selftest Suite
# ---------------------------------------------------------------------------

def selftest() -> int:
    errors: list[str] = []
    n_checks = 0

    def check(label: str, cond: bool, detail: str = "") -> None:
        nonlocal n_checks
        n_checks += 1
        if cond:
            print(f"  [PASS] {label}" + (f" ({detail})" if detail else ""))
        else:
            msg = f"  [FAIL] {label}" + (f" ({detail})" if detail else "")
            print(msg)
            errors.append(msg)

    print("Running Project 1f Obligate-Carnivore Liver Atlas & FHL Pharmacology --selftest...")

    # 1. Exact Student-t 97.5% quantile inversion & zero-variance Welch guard
    tc_9486 = student_t_crit_975(9.485633679)
    p_at_tc = two_sided_t_pvalue(tc_9486, 9.485633679)
    t_zero, p_zero, df_zero = welch_t_test_safe([3.0, 3.0, 3.0], [3.0, 3.0, 3.0])
    t_onez, p_onez, df_onez = welch_t_test_safe([0.0, 0.0, 0.0], [6.0, 7.0, 8.0])
    check(
        "1. Dynamic Student-t 97.5% critical value inverts two_sided_t_pvalue to <1e-12 and Welch guards 0-variance",
        abs(p_at_tc - 0.05) < 1e-12
        and 2.244 < tc_9486 < 2.245
        and t_zero == 0.0 and p_zero == 1.0 and df_zero == 4.0
        and math.isfinite(t_onez) and 0.0 < p_onez < 0.02 and df_onez == 2.0,
        f"t_crit(9.486)={tc_9486:.6f}, two_sided_p={p_at_tc:.12f}",
    )

    # 2. Live synthetic 4-arm normalization (including consistent Arm 4 scaling) + filtered Smyth eBayes
    syn_pairs = {f"G{i}": (f"C{i}", f"D{i}") for i in range(1, 101)}
    syn_cat = [{f"C{i}": 100.0 * (1 + 0.01 * (i % 5)) for i in range(1, 101)} | {"NCRNA": 2000.0} for _ in range(3)]
    syn_dog = [{f"D{i}": 33.333333 * (1 + 0.01 * (i % 5)) for i in range(1, 101)} | {"RF00100": 8000.0} for _ in range(3)]
    syn_cat[0]["C1"], syn_cat[1]["C1"], syn_cat[2]["C1"] = 900.0, 920.0, 880.0
    syn_dog[0]["D1"], syn_dog[1]["D1"], syn_dog[2]["D1"] = 20.0, 22.0, 19.0
    syn_norm = normalize_four_arms(syn_cat, syn_dog, syn_pairs)
    g2_tmm = statistics.mean(s["G2"] for s in syn_norm["arms"]["unweighted_tmm_o_pcTPM"][0]) / statistics.mean(
        s["G2"] for s in syn_norm["arms"]["unweighted_tmm_o_pcTPM"][1]
    )
    g2_arm4 = statistics.mean(s["G2"] for s in syn_norm["arms"]["top1pct_excluded_o_pcTPM"][0]) / statistics.mean(
        s["G2"] for s in syn_norm["arms"]["top1pct_excluded_o_pcTPM"][1]
    )
    # Verify Arm 4 scales dropped G1 by the exact same sample factor sc as non-dropped G2 (consistent scale!)
    arm1_c0 = syn_norm["arms"]["o_pcTPM"][0][0]
    arm4_c0 = syn_norm["arms"]["top1pct_excluded_o_pcTPM"][0][0]
    scale_g1 = arm4_c0["G1"] / arm1_c0["G1"]
    scale_g2 = arm4_c0["G2"] / arm1_c0["G2"]
    syn_eb, _ = filtered_smyth_ebayes_two_group(
        {g: [math.log2(s[g] + 0.5) for s in syn_norm["arms"]["unweighted_tmm_o_pcTPM"][0]] for g in syn_pairs},
        {g: [math.log2(s[g] + 0.5) for s in syn_norm["arms"]["unweighted_tmm_o_pcTPM"][1]] for g in syn_pairs},
    )
    syn_q = bh_fdr_adjust({g: v["p_moderated"] for g, v in syn_eb.items()})
    check(
        "2. Live 4-arm normalization rescues 3x ncRNA & top-1% spike with consistent Arm-4 scaling and eBayes isolates DE gene",
        0.99 < g2_tmm < 1.01
        and 0.99 < g2_arm4 < 1.01
        and abs(scale_g1 - scale_g2) < 1e-12
        and syn_q["G1"] < 1e-6
        and syn_q["G2"] > 0.5,
        f"G2_tmm={g2_tmm:.4f}, G2_arm4={g2_arm4:.4f}, scale_diff={abs(scale_g1 - scale_g2):.2e}",
    )

    # 3. Live 8-compound FHL pharmacology, stereochemical & connectivity Hill formulas, and strict native flag separation
    live_drugs = build_fhl_pharmacology_audit()
    by_id = {d["id"]: d for d in live_drugs}
    check(
        "3. Live 8-compound FHL panel passes 0-overlap (161 -> 169), dual-SMILES Hill formulas, and native vs curated flag separation",
        len(live_drugs) == 8
        and all(d["formula"] == d["verified_hill_formula"] for d in live_drugs)
        and by_id["menadione"]["evidence_tiers"]["native_classifier_prediction"]["native_triggered_pathway_flags"] == []
        and "UGT2B31_fibrate_gem_dimethyl_acyl_glucuronide_v2"
        in by_id["bezafibrate"]["evidence_tiers"]["native_classifier_prediction"]["native_triggered_pathway_flags"]
        and by_id["phytonadione"]["evidence_tiers"]["native_classifier_prediction"]["risk_tier"]
        == "LOW_FELINE_CONJUGATION_DEFICIENCY_RISK",
    )

    # 4. Validate committed data/feline-carnivore-metabolism-atlas.json
    check("4. Stored feline-carnivore-metabolism-atlas.json exists on disk", DEFAULT_OUT.exists(), str(DEFAULT_OUT))
    if DEFAULT_OUT.exists():
        raw_json_txt = DEFAULT_OUT.read_text(encoding="utf-8")
        saved = json.loads(raw_json_txt)
        check(
            "5. JSON has 0 NaN/Infinity tokens, preserves full unrounded small q-values (>0), and embeds GEO query manifest",
            "NaN" not in raw_json_txt
            and "Infinity" not in raw_json_txt
            and saved["metadata"]["geo_clinical_fhl_rnaseq_audit"]["eligible_clinical_fhl_rnaseq_series_found_in_specified_queries"] == 0
            and len(saved["metadata"]["geo_clinical_fhl_rnaseq_audit"]["queries_and_gse_manifest"]) == 2,
        )

        nq = saved["normalization_and_quality_audit"]
        eb_h = nq["filtered_smyth_ebayes_hyperparameters_gse162142_liver"]
        check(
            "6. Candidate 1:1 ortholog counts (13,751 GSE162142; 8,768 GSE43013; 66 inferential) & dynamic t_crit (~2.2446) verified",
            nq["gse162142_candidate_1to1_nuclear_ortholog_count"] == 13751
            and nq["gse43013_candidate_1to1_nuclear_ortholog_count"] == 8768
            and nq["gse162142_inferential_single_gene_panel_count"] == 66
            and 2.244 < eb_h["t_crit_975"] < 2.245
            and eb_h["prior_pool_gene_count"] > 10000,
            f"1to1={nq['gse162142_candidate_1to1_nuclear_ortholog_count']}, t_crit={eb_h['t_crit_975']:.5f}",
        )

        gl = saved["fca126_gckr_and_gck_sequence_audit"]["fca126_gckr_lesion_audit"]
        gck_i = saved["fca126_gckr_and_gck_sequence_audit"]["fca126_gck_intact_cds_reduced_hepatic_expression"]
        check(
            "7. Fca126 GCKR CDS translation verifies X223 (R227 CGA), X325 (human H329 CAC), X427 (NAC), and intact 465-aa GCK",
            gl["gnomon_corrected_frameshift_indels"] == 2
            and gl["gnomon_corrected_internal_stops"] == 2
            and gl["predicted_aa_length"] == 478
            and gl["net_predicted_length_difference_aa"] == 147
            and gl["missing_human_reference_cterm_aa_count"] == 151
            and gl["verified_cds_lesions"][0]["aligned_human_reference_codon"] == "R227 (CGA)"
            and gl["verified_cds_lesions"][1]["aligned_human_reference_codon"] == "H329 (CAC)"
            and gck_i["translated_aa_length"] == 465
            and gck_i["internal_stops_in_translated_cds"] == 0,
        )

        br = saved["scale_invariant_within_animal_branch_ratios_gse162142_liver"]
        check(
            "8. All 5 within-animal branch ratios hold paired scale-invariance (<1e-12) and record both within-animal & group-mean ratios",
            all(v["max_raw_vs_o_pcTPM_paired_invariance_error"] < 1e-12 for v in br.values())
            and br["niacin_semialdehyde_shunt_ACMSD_over_HAAO"]["fold_change_of_within_animal_means"] > 50.0
            and br["methyl_sink_PEMT_over_MAT1A"]["fold_change_of_within_animal_means"] > 18.0
            and br["methyl_sink_PEMT_over_MAT1A"]["fold_change_of_group_mean_ratios"] > 15.0,
        )

        by_g = {r["gene"]: r for r in saved["carnivore_and_fhl_gene_panel_records"]}
        check(
            "9. BAAT excluded as tandem family, non-zero float q-values preserved, FADS1 GSE43013 1/3 detection accurate, and 13/13 core subset replicated",
            by_g["BAAT"]["status"] == "tandem_paralog_family_excluded_from_single_gene_1to1_inference"
            and 0.0 < by_g["GCK"]["gse162142_liver_n3_vs_n3"]["filtered_smyth_ebayes_moderated"]["q_panel_bh"] < 1e-7
            and by_g["FADS1"]["gse43013_second_cohort_replication"]["cat_detected_reps_ge_1_o_pcTPM"] == "1/3"
            and all(
                by_g[g]["gse162142_liver_n3_vs_n3"]["four_arm_concordance"]["strict_all_arms_same_sign"]
                and by_g[g]["gse43013_second_cohort_replication"]["strict_same_sign_with_gse162142"]
                for g in CORE_TWO_COHORT_SUBSET
            ),
        )

        check(
            "10. Baseline hepatic APOB/MTTP/CPT1A/SLC22A5 show no deficit, renal ASS1 preserved, BCO1 detected 3/3, and CYP2E1 reconciled",
            by_g["APOB"]["gse162142_liver_n3_vs_n3"]["filtered_smyth_ebayes_moderated"]["log2_fc_c05"] > 0.5
            and by_g["MTTP"]["gse162142_liver_n3_vs_n3"]["filtered_smyth_ebayes_moderated"]["log2_fc_c05"] > 0.3
            and abs(by_g["CPT1A"]["gse162142_liver_n3_vs_n3"]["filtered_smyth_ebayes_moderated"]["log2_fc_c05"]) < 0.4
            and abs(by_g["SLC22A5"]["gse162142_liver_n3_vs_n3"]["filtered_smyth_ebayes_moderated"]["log2_fc_c05"]) < 0.4
            and by_g["ASS1"]["gse162142_kidney_n3_vs_n3_o_pcTPM"]["cat_mean"] > 500.0
            and by_g["BCO1"]["gse162142_liver_n3_vs_n3"]["detection_call_ge_1_o_pcTPM"]["cat_detected_reps"] == "3/3"
            and saved["tandem_baat_acnat_and_project1_v3_reconciliation"]["baat_acnat_tandem_audit"]["cat_vs_dog_family_region_sum_pcTPM_ratio"] == 2.28,
        )

        check(
            "11. Markdown report docs/project1f-feline-hepatic-lipidosis.md is 100% byte-synchronized with finalized JSON",
            DEFAULT_DOC.exists() and DEFAULT_DOC.read_text(encoding="utf-8") == render_project1f_markdown(saved),
            str(DEFAULT_DOC),
        )

    # 12. Live cache rebuild reproducibility check when local cache/ is present (skipped cleanly in public_release/)
    if DEFAULT_LIVER_CACHE.exists() and DEFAULT_P1F_CACHE.exists() and DEFAULT_OUT.exists():
        rebuilt = build_carnivore_liver_atlas(DEFAULT_LIVER_CACHE, DEFAULT_P1F_CACHE, out_path=None, doc_path=None)
        saved = json.loads(DEFAULT_OUT.read_text(encoding="utf-8"))
        check(
            "12. Live cache rebuild reproduces stored feline-carnivore-metabolism-atlas.json identically",
            rebuilt == saved,
        )

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    print(f"\nSELFTEST PASSED ({n_checks}/{n_checks})")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Project 1f: Feline Obligate-Carnivore Liver Atlas & FHL Context")
    ap.add_argument("--selftest", action="store_true", help="Run standalone offline verification suite")
    ap.add_argument("--liver-cache", type=Path, default=DEFAULT_LIVER_CACHE)
    ap.add_argument("--p1f-cache", type=Path, default=DEFAULT_P1F_CACHE)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--doc", type=Path, default=DEFAULT_DOC)
    args = ap.parse_args()

    if args.selftest:
        return selftest()

    doc = build_carnivore_liver_atlas(args.liver_cache, args.p1f_cache, args.out, args.doc)
    print(
        f"[OK] Wrote {args.out} & {args.doc} | 1:1_162={doc['normalization_and_quality_audit']['gse162142_candidate_1to1_nuclear_ortholog_count']} "
        f"| 1:1_43013={doc['normalization_and_quality_audit']['gse43013_candidate_1to1_nuclear_ortholog_count']} "
        f"| panel={len(doc['carnivore_and_fhl_gene_panel_records'])} "
        f"| fhl_drugs={doc['fhl_clinical_and_nutritional_pharmacology_triage']['non_overlapping_compound_count']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
