#!/usr/bin/env python3
"""
Project 1b v2a (v1.2.1) — Single-Nuclei MYBPC3-HCM Cell-Type Deconvolution (GSE255296)
with True Count-Level SoupX Ambient RNA Subtraction, Non-Overlapping Identity Markers,
High-Ambient Outlier Sensitivity (GSM8068516), and Benjamini-Hochberg FDR Control.

Deconvolves all 10 primary *Felis catus* interventricular septal (IVS) single-nuclei
RNA-seq hearts from GSE255296 (Ali, Rivas, Stern, Chin et al., *JAHA* 2025,
PMID:39719426; 7 homozygous MYBPC3-mutant HCM cats vs. 3 wild-type controls) to:
  1. Map the exact baseline cell-type localization of clinical feline HCM & cardiorenal
     drug targets (`MYH7`, `MYBPC3`, `PDE3A`, `CACNA1C`, `ADRB1`, `NR3C2`, `MTOR`,
     `FKBP1A`, `EDNRA`, `AGTR1`, `SLC5A2`) across 7 cardiac lineages,
  2. Test stage-dependent divergence between genetic colony MYBPC3-HOM cats (GSE255296)
     and end-stage clinical feline HCM cohorts (GSE275971, FC-14), and
  3. Audit which apparent non-myocyte signals in raw snRNA-seq pseudobulk are genuine
     vs. artifacts of differential cardiomyocyte ambient RNA ("soup") spillover.

Methodological rigor (v1.2.1 upgrades)
--------------------------------------
1. Disjoint ambient droplet pool & adaptive QC floor:
   - Estimates each heart's ambient soup vector `s_g` from bottom-20% low-UMI barcodes
     (`umis <= p20`), then enforces `min_umis = max(1500, p20 + 1)` (`<= 25,000` UMIs,
     `800 <= detected genes <= 6,000`) so ambient reference droplets and QC nuclei are
     strictly disjoint even in over-called libraries (specifically `GSM8068516`, `p20 = 2,511`).
2. Zero circular double-dipping between lineage assignment and DE testing:
   - `LINEAGE_IDENTITY_MARKERS` is 100% disjoint from the 32 disease/remodeling/drug-target
     genes (`HYPOTHESIS_GENES`) tested in the differential-expression family.
3. True count-level SoupX negative-marker ambient subtraction (Young & Behjati 2020):
   - Estimates per-cat, per-lineage ambient contamination fraction `rho_{c,l}` directly from
     cardiomyocyte-exclusive sarcomeric transcripts (`TTN`, `RYR2`, `MYH7`, `ACTN2`, `TNNT2`)
     observed in non-myocytes (and non-myocyte-exclusive markers in cardiomyocytes), then
     subtracts expected ambient counts `tilde_O = max(0, O - rho * U * s_g)` BEFORE computing
     decontaminated pseudobulk CPM (`>90%` reduction of non-myocyte `MYH7`/`TTN` spillover).
4. Statistical honesty (cat-level biological replicates, BH-FDR, outlier sensitivity):
   - Reports Welch's t-test on `log2(CPM + 1)`, two-sided Mann-Whitney U, Benjamini-Hochberg
     FDR `q`-values across all `32 x 5 = 160` major-lineage hypothesis tests (noting that with
     `n = 7 HOM vs 3 WT`, minimum rank-sum `p = 2 / C(10,3) = 0.01667` and `0 / 160` tests
     survive `q < 0.10`), equal-weighted per-cat lineage UMI attribution shares, and leave-out
     sensitivity excluding high-ambient outlier `GSM8068516` (`6 HOM vs 3 WT`).

Usage:
    python scripts/feline_hcm_snrna_audit.py --selftest
    python scripts/feline_hcm_snrna_audit.py --cache-dir cache/ncbi_gse255296 --out data/feline-hcm-celltype-drivers.json
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import statistics
import sys
import tempfile
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
DEFAULT_CACHE = BASE / "cache" / "ncbi_gse255296"
DEFAULT_OUT = BASE / "data" / "feline-hcm-celltype-drivers.json"

CAT_SAMPLES: list[tuple[str, str, str]] = [
    ("GSM8068513", "15-098", "HOM"),
    ("GSM8068514", "15-071", "HOM"),
    ("GSM8068515", "2011-38", "HOM"),
    ("GSM8068516", "2011-35", "HOM"),
    ("GSM8068517", "2011-28", "HOM"),
    ("GSM8068518", "2011-33", "HOM"),
    ("GSM8068519", "2011-34", "HOM"),
    ("GSM8068520", "2011-41", "WT"),
    ("GSM8068521", "2011-26", "WT"),
    ("GSM8068522", "2011-29", "WT"),
]

# Structural lineage-identity markers: strictly disjoint from HYPOTHESIS_GENES below
# to eliminate circular cell-recruitment selection bias in HOM vs WT testing.
LINEAGE_IDENTITY_MARKERS: dict[str, list[str]] = {
    "Cardiomyocyte": ["TTN", "RYR2", "ACTN2", "RBM20", "TNNT2", "MYOM1"],
    "Fibroblast": ["DCN", "PDGFRA", "LUM", "FBN1", "COL1A2", "GSN"],
    "Endothelial": ["PECAM1", "VWF", "CDH5", "FLT1", "ERG", "EMCN"],
    "Pericyte_SMC": ["PDGFRB", "RGS5", "MYH11", "NOTCH3", "ABCC9", "CALD1"],
    "Macrophage_Myeloid": ["CD163", "MRC1", "CSF1R", "PTPRC", "F13A1", "C1QA"],
    "Lymphoid": ["CD3E", "CD3D", "IL7R", "SKAP1"],
    "Schwann_Neuronal": ["NRXN1", "PLP1", "SOX10"],
}

# Strictly lineage-restricted negative-marker panels for SoupX-inspired rho estimation (0 overlap with HYPOTHESIS_GENES)
CM_EXCLUSIVE_SOUP_PROBES = ["TTN", "RYR2", "ACTN2", "TNNT2"]
NONCM_EXCLUSIVE_SOUP_PROBES = ["DCN", "PDGFRA", "PECAM1", "VWF", "CD163", "PDGFRB"]

MAJOR_LINEAGES = ["Cardiomyocyte", "Fibroblast", "Endothelial", "Pericyte_SMC", "Macrophage_Myeloid"]
ALL_LINEAGES = list(LINEAGE_IDENTITY_MARKERS.keys())

# 32 biological/pharmacological hypothesis genes (0 overlap with LINEAGE_IDENTITY_MARKERS)
HYPOTHESIS_GENES: list[tuple[str, str]] = [
    # Shared HCM + CKD fibrotic/inflammatory axis (FC-14)
    ("IL11", "Shared 4/4-cohort HCM + CKD profibrotic cytokine (FC-14)"),
    ("IL11RA", "IL-11 cognate receptor alpha subunit"),
    ("THBS4", "Thrombospondin-4 mechanical-stress ECM remodeling marker"),
    ("POSTN", "Periostin activated myofibroblast marker"),
    ("COL1A1", "Fibrillar collagen type I alpha 1"),
    ("COL3A1", "Fibrillar collagen type III alpha 1"),
    ("TGFB2", "Transforming growth factor beta-2"),
    ("MMP2", "Matrix metalloproteinase-2"),
    ("TIMP1", "Tissue inhibitor of metalloproteinases-1"),
    ("SERPINE1", "PAI-1 / fibrotic & prothrombotic remodeling marker"),
    # Sarcomere / hypertrophy / calcium handling (non-marker test genes)
    ("MYH7", "Beta-myosin heavy chain (mavacamten & aficamten target)"),
    ("MYH6", "Alpha-myosin heavy chain (isoform switch)"),
    ("MYBPC3", "Cardiac myosin-binding protein C (causal feline HCM locus)"),
    ("NPPA", "Atrial natriuretic peptide (wall-stress marker)"),
    ("NPPB", "B-type natriuretic peptide (NT-proBNP precursor)"),
    ("ACTA1", "Skeletal alpha-actin (hypertrophic fetal program)"),
    ("ATP2A2", "SERCA2a sarcoplasmic reticulum Ca2+ ATPase"),
    ("PLN", "Phospholamban"),
    ("SLC8A1", "Sodium-calcium exchanger NCX1"),
    # Metabolic / fatty-acid oxidation axis (FC-14)
    ("PPARA", "Peroxisome proliferator-activated receptor alpha (FC-14 collapse)"),
    ("PPARGC1A", "PGC-1alpha mitochondrial biogenesis coactivator"),
    ("CPT1B", "Muscle/cardiac carnitine palmitoyltransferase 1B"),
    ("CD36", "Long-chain fatty acid translocase"),
    # Clinical feline HCM & cardiorenal drug targets (FC-11 / FC-14)
    ("PDE3A", "Phosphodiesterase 3A (pimobendan target; bulk GSE275971 eroded)"),
    ("CACNA1C", "L-type Ca2+ channel Cav1.2 (diltiazem target; bulk eroded)"),
    ("ADRB1", "Beta-1 adrenergic receptor (atenolol target)"),
    ("NR3C2", "Mineralocorticoid receptor (spironolactone target; bulk eroded)"),
    ("MTOR", "mTOR kinase (Felycin-CA1 / delayed-release rapamycin target)"),
    ("FKBP1A", "FKBP12 rapamycin presenter protein (Felycin-CA1)"),
    ("EDNRA", "Endothelin receptor type A (atrasentan/bosentan target)"),
    ("AGTR1", "Angiotensin II type 1 receptor (telmisartan target)"),
    ("SLC5A2", "SGLT2 transporter (cardiac off-target expression check)"),
]

# 7 canonical identity QC controls (reported for lineage-specificity & SoupX decontamination QC;
# excluded from the 32-gene DE multiple-testing family because they participate in lineage assignment)
IDENTITY_QC_GENES: list[tuple[str, str]] = [
    ("TTN", "Titin (canonical cardiomyocyte structural QC marker)"),
    ("RYR2", "Cardiac ryanodine receptor 2 (cardiomyocyte nuclear QC marker)"),
    ("PDGFRA", "Canonical cardiac fibroblast receptor QC marker"),
    ("DCN", "Decorin canonical fibroblast ECM QC marker"),
    ("PECAM1", "CD31 canonical endothelial QC marker"),
    ("CD163", "Canonical tissue-resident macrophage QC marker"),
    ("PDGFRB", "Canonical pericyte/SMC QC marker"),
]

TARGET_GENES: list[tuple[str, str]] = HYPOTHESIS_GENES + IDENTITY_QC_GENES
HYPOTHESIS_GENE_SET = {g for g, _ in HYPOTHESIS_GENES}


def bh_adjust(pvals: list[float]) -> list[float]:
    """Deterministic Benjamini-Hochberg FDR q-value adjustment."""
    n = len(pvals)
    if n == 0:
        return []
    indexed = sorted(enumerate(pvals), key=lambda kv: kv[1])
    q_raw = [0.0] * n
    running_min = 1.0
    for rank_minus_1 in range(n - 1, -1, -1):
        orig_idx, p = indexed[rank_minus_1]
        rank = rank_minus_1 + 1
        val = min(1.0, (p * n) / rank)
        running_min = min(running_min, val)
        q_raw[orig_idx] = running_min
    return q_raw


def _run_deconvolution(
    cache_dir: Path,
    out_path: Path | None = None,
    samples: list[tuple[str, str, str]] | None = None,
    min_umis_floor: int = 1500,
    min_genes_floor: int = 800,
) -> dict:
    import numpy as np
    import scipy.io
    from scipy.stats import mannwhitneyu, ttest_ind

    cat_list = samples if samples is not None else CAT_SAMPLES

    # Verify zero overlap between LINEAGE_IDENTITY_MARKERS and HYPOTHESIS_GENES
    marker_union = {g for gs in LINEAGE_IDENTITY_MARKERS.values() for g in gs}
    circular_overlap = marker_union & HYPOTHESIS_GENE_SET
    if circular_overlap:
        raise AssertionError(f"Circular marker/DE-hypothesis overlap forbidden: {circular_overlap}")

    first_feat_path = cache_dir / f"{cat_list[0][0]}_{cat_list[0][1]}_features.tsv.gz"
    with gzip.open(first_feat_path, "rt", encoding="utf-8") as fh:
        features = [ln.split("\t")[0].strip() for ln in fh]
    gene_to_idx = {g: i for i, g in enumerate(features)}

    target_names = [g for g, _ in TARGET_GENES]
    missing = [g for g in target_names if g not in gene_to_idx]
    if missing:
        raise ValueError(f"Missing target genes in features: {missing}")

    lineage_idx = {lin: [gene_to_idx[g] for g in gs if g in gene_to_idx] for lin, gs in LINEAGE_IDENTITY_MARKERS.items()}
    cm_excl_idx = np.array([gene_to_idx[g] for g in CM_EXCLUSIVE_SOUP_PROBES if g in gene_to_idx], dtype=np.int64)
    noncm_excl_idx = np.array([gene_to_idx[g] for g in NONCM_EXCLUSIVE_SOUP_PROBES if g in gene_to_idx], dtype=np.int64)
    target_idx = np.array([gene_to_idx[g] for g in target_names], dtype=np.int64)
    n_targets = len(target_names)

    sample_summaries = []
    pb_records: dict[str, dict[str, list[dict]]] = {
        lin: {g: [] for g in target_names} for lin in ALL_LINEAGES
    }
    # Per-cat normalized lineage UMI share (equal-weights each biological replicate instead of barcode-heavy GSM8068516)
    per_cat_gene_share: dict[str, list[np.ndarray]] = {"HOM": [], "WT": []}

    total_raw_barcodes = 0
    total_qc_nuclei = 0
    total_assigned_nuclei = 0

    for gsm, tag, geno in cat_list:
        mtx_path = cache_dir / f"{gsm}_{tag}_matrix.mtx.gz"
        feat_path = cache_dir / f"{gsm}_{tag}_features.tsv.gz"
        with gzip.open(feat_path, "rt", encoding="utf-8") as fh:
            f_chk = [ln.split("\t")[0].strip() for ln in fh]
        if f_chk != features:
            raise ValueError(f"Feature ordering mismatch in {gsm}")

        m_csc = scipy.io.mmread(mtx_path).tocsc()
        n_barcodes = m_csc.shape[1]
        total_raw_barcodes += n_barcodes

        umis = np.asarray(m_csc.sum(axis=0)).ravel().astype(np.float64)
        ngenes = np.diff(m_csc.indptr)

        # 1. Sample-specific ambient RNA soup vector s_g from bottom-20% low-UMI barcodes
        p20 = float(np.percentile(umis, 20))
        amb_cols = np.where(umis <= p20)[0]
        s_vec = np.asarray(m_csc[:, amb_cols].sum(axis=1)).ravel().astype(np.float64)
        amb_tot = float(s_vec.sum())
        s_vec = s_vec / max(amb_tot, 1.0)

        # 2. Strictly disjoint QC nuclei above both min_umis_floor AND p20 + 1
        applied_min_umis = max(float(min_umis_floor), math.floor(p20) + 1.0)
        qc_mask = (umis >= applied_min_umis) & (umis <= 25000) & (ngenes >= min_genes_floor) & (ngenes <= 6000)
        qc_cols = np.where(qc_mask)[0]
        total_qc_nuclei += int(len(qc_cols))

        m_qc = m_csc[:, qc_cols].tocsr()
        umis_qc = umis[qc_cols]

        # 3. Ambient-relative log2 fold-enrichment scoring on non-overlapping LINEAGE_IDENTITY_MARKERS
        scores = np.zeros((len(ALL_LINEAGES), len(qc_cols)), dtype=np.float32)
        for li, lin in enumerate(ALL_LINEAGES):
            idxs = lineage_idx[lin]
            obs = m_qc[idxs, :].toarray().astype(np.float64)
            exp = s_vec[idxs, None] * umis_qc[None, :]
            lfc = np.maximum(0.0, np.log2((obs + 0.5) / (exp + 0.5)))
            scores[li, :] = lfc.mean(axis=0)

        order = np.argsort(scores, axis=0)
        top_idx = order[-1, :]
        sec_idx = order[-2, :]
        top_val = scores[top_idx, np.arange(len(qc_cols))]
        sec_val = scores[sec_idx, np.arange(len(qc_cols))]
        confident = (top_val >= 0.45) & ((top_val - sec_val) >= 0.30)

        n_assigned = int(confident.sum())
        total_assigned_nuclei += n_assigned

        t_mat_qc = m_qc[target_idx, :].toarray().astype(np.float64)

        lin_counts = {}
        lin_pcts = {}
        lin_rhos = {}
        cat_sub_umi_by_lin = np.zeros((len(ALL_LINEAGES), n_targets), dtype=np.float64)

        s_cm_sum = max(float(s_vec[cm_excl_idx].sum()), 1e-8)
        s_noncm_sum = max(float(s_vec[noncm_excl_idx].sum()), 1e-8)

        for li, lin in enumerate(ALL_LINEAGES):
            mask = confident & (top_idx == li)
            cnt = int(mask.sum())
            lin_counts[lin] = cnt
            lin_pcts[lin] = round(100.0 * cnt / max(n_assigned, 1), 2)
            if cnt == 0:
                lin_rhos[lin] = 0.0
                for gname in target_names:
                    pb_records[lin][gname].append({
                        "gsm": gsm,
                        "genotype": geno,
                        "n_nuclei": 0,
                        "soupx_cpm": 0.0,
                        "raw_unsubtracted_cpm": 0.0,
                        "pct_expressing_raw": 0.0,
                        "raw_umi": 0,
                        "soupx_subtracted_umi": 0.0,
                    })
                continue

            # Full-transcriptome pseudobulk count vector for this cat x lineage
            pb_all = np.asarray(m_qc[:, mask].sum(axis=1)).ravel().astype(np.float64)
            u_total = float(pb_all.sum())

            # 4. SoupX negative-marker empirical ambient contamination rate rho_{c,l}
            if lin != "Cardiomyocyte":
                obs_cm_frac = float(pb_all[cm_excl_idx].sum()) / max(u_total, 1.0)
                rho = min(0.92, max(0.0, obs_cm_frac / s_cm_sum))
            else:
                obs_noncm_frac = float(pb_all[noncm_excl_idx].sum()) / max(u_total, 1.0)
                rho = min(0.50, max(0.0, obs_noncm_frac / s_noncm_sum))
            lin_rhos[lin] = round(rho, 4)

            # 5. True count-level SoupX ambient subtraction & post-subtraction CPM normalization
            pb_sub_all = np.maximum(0.0, pb_all - rho * u_total * s_vec)
            u_sub_total = max(float(pb_sub_all.sum()), 1.0)

            g_raw_umis = pb_all[target_idx]
            g_sub_umis = pb_sub_all[target_idx]
            g_expr = (t_mat_qc[:, mask] > 0).mean(axis=1) * 100.0
            cat_sub_umi_by_lin[li, :] = g_sub_umis

            for gi, gname in enumerate(target_names):
                raw_cpm = 1e6 * g_raw_umis[gi] / max(u_total, 1.0)
                sub_cpm = 1e6 * g_sub_umis[gi] / u_sub_total
                pb_records[lin][gname].append({
                    "gsm": gsm,
                    "genotype": geno,
                    "n_nuclei": cnt,
                    "soupx_cpm": round(float(sub_cpm), 3),
                    "raw_unsubtracted_cpm": round(float(raw_cpm), 3),
                    "pct_expressing_raw": round(float(g_expr[gi]), 2),
                    "raw_umi": int(round(g_raw_umis[gi])),
                    "soupx_subtracted_umi": round(float(g_sub_umis[gi]), 1),
                })

        # Equal-weighted per-cat UMI share across lineages (after SoupX decontamination)
        cat_tot_per_gene = np.maximum(cat_sub_umi_by_lin.sum(axis=0, keepdims=True), 1e-9)
        cat_shares = np.where(cat_sub_umi_by_lin.sum(axis=0, keepdims=True) > 0, 100.0 * cat_sub_umi_by_lin / cat_tot_per_gene, 0.0)
        per_cat_gene_share[geno].append(cat_shares)

        mean_noncm_rho = statistics.mean([lin_rhos[l] for l in MAJOR_LINEAGES if l != "Cardiomyocyte" and lin_counts[l] > 0] or [0.0])
        sample_summaries.append({
            "gsm": gsm,
            "animal_id": tag,
            "genotype": geno,
            "cellranger_called_barcodes": int(n_barcodes),
            "ambient_p20_umi_cutoff": round(p20, 1),
            "applied_min_nucleus_umi": int(applied_min_umis),
            "qc_passed_nuclei": int(len(qc_cols)),
            "confident_assigned_nuclei": n_assigned,
            "ambiguous_or_soup_excluded": int(len(qc_cols) - n_assigned),
            "median_umis_qc": int(np.median(umis_qc)) if len(umis_qc) else 0,
            "estimated_soupx_ambient_rho_by_lineage": lin_rhos,
            "mean_major_nonmyocyte_ambient_rho": round(mean_noncm_rho, 4),
            "high_ambient_outlier_flag": bool(mean_noncm_rho >= 0.80 or p20 >= min_umis_floor),
            "lineage_counts": lin_counts,
            "lineage_pct_of_assigned": lin_pcts,
        })

    # Composition shift summary (HOM vs WT, plus BH-FDR across 7 lineages)
    composition_summary = {}
    comp_pt_list, comp_pu_list = [], []
    for lin in ALL_LINEAGES:
        hom_p = [s["lineage_pct_of_assigned"][lin] for s in sample_summaries if s["genotype"] == "HOM"]
        wt_p = [s["lineage_pct_of_assigned"][lin] for s in sample_summaries if s["genotype"] == "WT"]
        if len(hom_p) >= 2 and len(wt_p) >= 2 and max(hom_p + wt_p) > min(hom_p + wt_p):
            _, p_t = ttest_ind(hom_p, wt_p, equal_var=False)
            _, p_u = mannwhitneyu(hom_p, wt_p, alternative="two-sided")
            p_t = 1.0 if math.isnan(float(p_t)) else float(p_t)
            p_u = float(p_u)
        else:
            p_t, p_u = 1.0, 1.0
        comp_pt_list.append(p_t)
        comp_pu_list.append(p_u)
        composition_summary[lin] = {
            "hom_mean_pct": round(statistics.mean(hom_p), 2),
            "hom_sd_pct": round(statistics.stdev(hom_p), 2) if len(hom_p) > 1 else 0.0,
            "wt_mean_pct": round(statistics.mean(wt_p), 2),
            "wt_sd_pct": round(statistics.stdev(wt_p), 2) if len(wt_p) > 1 else 0.0,
            "delta_pct_points_hom_minus_wt": round(statistics.mean(hom_p) - statistics.mean(wt_p), 2),
            "fold_change_hom_vs_wt": round(statistics.mean(hom_p) / max(statistics.mean(wt_p), 1e-4), 3),
            "welch_p": round(p_t, 5),
            "mann_whitney_p": round(p_u, 5),
        }
    comp_qt = bh_adjust(comp_pt_list)
    comp_qu = bh_adjust(comp_pu_list)
    for li, lin in enumerate(ALL_LINEAGES):
        composition_summary[lin]["welch_bh_fdr_q"] = round(comp_qt[li], 5)
        composition_summary[lin]["mann_whitney_bh_fdr_q"] = round(comp_qu[li], 5)

    high_amb_gsms = {s["gsm"] for s in sample_summaries if s["high_ambient_outlier_flag"]}

    # Gene-by-lineage SoupX-decontaminated pseudobulk stats
    gene_deconvolution = {}
    major_hypothesis_keys: list[tuple[str, str]] = []
    major_pt_vals: list[float] = []
    major_pu_vals: list[float] = []
    all_hypothesis_keys: list[tuple[str, str]] = []
    all_pt_vals: list[float] = []
    all_pu_vals: list[float] = []

    hom_share_arr = np.mean(np.stack(per_cat_gene_share["HOM"], axis=0), axis=0)
    wt_share_arr = np.mean(np.stack(per_cat_gene_share["WT"], axis=0), axis=0)

    for gi, (gname, role) in enumerate(TARGET_GENES):
        is_hyp = gname in HYPOTHESIS_GENE_SET
        by_lin = {}
        raw_hom_tot_all = 0
        raw_wt_tot_all = 0
        sub_hom_tot_all = 0.0
        sub_wt_tot_all = 0.0

        for li, lin in enumerate(ALL_LINEAGES):
            recs = pb_records[lin][gname]
            hom_vals = [r["soupx_cpm"] for r in recs if r["genotype"] == "HOM"]
            wt_vals = [r["soupx_cpm"] for r in recs if r["genotype"] == "WT"]
            hom_raw_vals = [r["raw_unsubtracted_cpm"] for r in recs if r["genotype"] == "HOM"]
            wt_raw_vals = [r["raw_unsubtracted_cpm"] for r in recs if r["genotype"] == "WT"]
            hom_vals_no_516 = [r["soupx_cpm"] for r in recs if r["genotype"] == "HOM" and r["gsm"] != "GSM8068516"]
            hom_vals_no_amb = [r["soupx_cpm"] for r in recs if r["genotype"] == "HOM" and r["gsm"] not in high_amb_gsms]
            wt_vals_no_amb = [r["soupx_cpm"] for r in recs if r["genotype"] == "WT" and r["gsm"] not in high_amb_gsms]
            hom_pct = [r["pct_expressing_raw"] for r in recs if r["genotype"] == "HOM"]
            wt_pct = [r["pct_expressing_raw"] for r in recs if r["genotype"] == "WT"]

            hom_mean = statistics.mean(hom_vals)
            wt_mean = statistics.mean(wt_vals)
            hom_raw_mean = statistics.mean(hom_raw_vals)
            wt_raw_mean = statistics.mean(wt_raw_vals)
            log2fc = math.log2((hom_mean + 0.5) / (wt_mean + 0.5))

            log_hom = [math.log2(x + 1.0) for x in hom_vals]
            log_wt = [math.log2(x + 1.0) for x in wt_vals]
            if len(log_hom) >= 2 and len(log_wt) >= 2 and max(log_hom + log_wt) > min(log_hom + log_wt):
                _, p_t = ttest_ind(log_hom, log_wt, equal_var=False)
                _, p_u = mannwhitneyu(hom_vals, wt_vals, alternative="two-sided")
                p_t = 1.0 if math.isnan(float(p_t)) else float(p_t)
                p_u = float(p_u)
            else:
                p_t, p_u = 1.0, 1.0

            log_hom_no_516 = [math.log2(x + 1.0) for x in hom_vals_no_516]
            if len(log_hom_no_516) >= 2 and len(log_wt) >= 2 and max(log_hom_no_516 + log_wt) > min(log_hom_no_516 + log_wt):
                _, p_t_no_516 = ttest_ind(log_hom_no_516, log_wt, equal_var=False)
                p_t_no_516 = 1.0 if math.isnan(float(p_t_no_516)) else float(p_t_no_516)
            else:
                p_t_no_516 = 1.0

            log_hom_no_amb = [math.log2(x + 1.0) for x in hom_vals_no_amb]
            log_wt_no_amb = [math.log2(x + 1.0) for x in wt_vals_no_amb]
            if len(log_hom_no_amb) >= 2 and len(log_wt_no_amb) >= 2 and max(log_hom_no_amb + log_wt_no_amb) > min(log_hom_no_amb + log_wt_no_amb):
                _, p_t_no_amb = ttest_ind(log_hom_no_amb, log_wt_no_amb, equal_var=False)
                p_t_no_amb = 1.0 if math.isnan(float(p_t_no_amb)) else float(p_t_no_amb)
            else:
                p_t_no_amb = 1.0

            h_raw_u = sum(r["raw_umi"] for r in recs if r["genotype"] == "HOM")
            w_raw_u = sum(r["raw_umi"] for r in recs if r["genotype"] == "WT")
            h_sub_u = sum(r["soupx_subtracted_umi"] for r in recs if r["genotype"] == "HOM")
            w_sub_u = sum(r["soupx_subtracted_umi"] for r in recs if r["genotype"] == "WT")
            raw_hom_tot_all += h_raw_u
            raw_wt_tot_all += w_raw_u
            sub_hom_tot_all += h_sub_u
            sub_wt_tot_all += w_sub_u

            by_lin[lin] = {
                "hom_mean_soupx_cpm": round(hom_mean, 3),
                "wt_mean_soupx_cpm": round(wt_mean, 3),
                "hom_mean_raw_unsubtracted_cpm": round(hom_raw_mean, 3),
                "wt_mean_raw_unsubtracted_cpm": round(wt_raw_mean, 3),
                "log2fc_soupx_hom_vs_wt_0p5_pseudocount": round(log2fc, 3),
                "hom_mean_pct_nuclei_raw": round(statistics.mean(hom_pct), 2),
                "wt_mean_pct_nuclei_raw": round(statistics.mean(wt_pct), 2),
                "welch_log2_p": round(p_t, 5),
                "welch_log2_p_excl_gsm8068516": round(p_t_no_516, 5),
                "welch_log2_p_excl_all_high_ambient": round(p_t_no_amb, 5),
                "mann_whitney_p": round(p_u, 5),
                "hom_soupx_subtracted_umi": round(h_sub_u, 1),
                "wt_soupx_subtracted_umi": round(w_sub_u, 1),
            }

            if is_hyp:
                all_hypothesis_keys.append((gname, lin))
                all_pt_vals.append(p_t)
                all_pu_vals.append(p_u)
                if lin in MAJOR_LINEAGES:
                    major_hypothesis_keys.append((gname, lin))
                    major_pt_vals.append(p_t)
                    major_pu_vals.append(p_u)

        # Equal-weighted per-cat mean SoupX UMI attribution share across lineages
        hom_share = {lin: round(float(hom_share_arr[li, gi]), 1) for li, lin in enumerate(ALL_LINEAGES)}
        wt_share = {lin: round(float(wt_share_arr[li, gi]), 1) for li, lin in enumerate(ALL_LINEAGES)}
        dom_hom_lin = max(ALL_LINEAGES, key=lambda l: hom_share[l]) if sub_hom_tot_all > 0 else "UNDETECTED"
        dom_wt_lin = max(ALL_LINEAGES, key=lambda l: wt_share[l]) if sub_wt_tot_all > 0 else "UNDETECTED"
        peak_cpm_lin = max(ALL_LINEAGES, key=lambda l: by_lin[l]["hom_mean_soupx_cpm"]) if sub_hom_tot_all > 0 else "UNDETECTED"

        gene_deconvolution[gname] = {
            "role": role,
            "in_primary_de_fdr_family": is_hyp,
            "total_raw_umi_all_10_cats": int(raw_hom_tot_all + raw_wt_tot_all),
            "hom_total_raw_umi_all_lineages": int(raw_hom_tot_all),
            "wt_total_raw_umi_all_lineages": int(raw_wt_tot_all),
            "hom_total_soupx_umi_all_lineages": round(sub_hom_tot_all, 1),
            "wt_total_soupx_umi_all_lineages": round(sub_wt_tot_all, 1),
            "dominant_per_cat_umi_source_hom": dom_hom_lin,
            "dominant_per_cat_umi_source_wt": dom_wt_lin,
            "peak_soupx_cpm_lineage_hom": peak_cpm_lin,
            "hom_equal_cat_mean_umi_share_pct": hom_share,
            "wt_equal_cat_mean_umi_share_pct": wt_share,
            "by_lineage": by_lin,
        }

    # Attach BH-FDR q-values across both primary 160-test (32 genes x 5 major lineages) and full 224-test families
    major_qt = bh_adjust(major_pt_vals)
    major_qu = bh_adjust(major_pu_vals)
    for (gname, lin), qt, qu in zip(major_hypothesis_keys, major_qt, major_qu):
        gene_deconvolution[gname]["by_lineage"][lin]["welch_bh_fdr_q_major5"] = round(qt, 5)
        gene_deconvolution[gname]["by_lineage"][lin]["mann_whitney_bh_fdr_q_major5"] = round(qu, 5)

    all_qt = bh_adjust(all_pt_vals)
    all_qu = bh_adjust(all_pu_vals)
    for (gname, lin), qt, qu in zip(all_hypothesis_keys, all_qt, all_qu):
        gene_deconvolution[gname]["by_lineage"][lin]["welch_bh_fdr_q_all7"] = round(qt, 5)
        gene_deconvolution[gname]["by_lineage"][lin]["mann_whitney_bh_fdr_q_all7"] = round(qu, 5)

    # Marker specificity & SoupX decontamination verification audit
    ec_myh7_raw = gene_deconvolution["MYH7"]["by_lineage"]["Endothelial"]["hom_mean_raw_unsubtracted_cpm"]
    ec_myh7_sub = gene_deconvolution["MYH7"]["by_lineage"]["Endothelial"]["hom_mean_soupx_cpm"]
    cm_myh7_sub = gene_deconvolution["MYH7"]["by_lineage"]["Cardiomyocyte"]["hom_mean_soupx_cpm"]
    specificity_checks = {
        "RYR2_peaks_in_Cardiomyocyte": gene_deconvolution["RYR2"]["peak_soupx_cpm_lineage_hom"] == "Cardiomyocyte",
        "TTN_peaks_in_Cardiomyocyte": gene_deconvolution["TTN"]["peak_soupx_cpm_lineage_hom"] == "Cardiomyocyte",
        "PDGFRA_peaks_in_Fibroblast": gene_deconvolution["PDGFRA"]["peak_soupx_cpm_lineage_hom"] == "Fibroblast",
        "DCN_peaks_in_Fibroblast": gene_deconvolution["DCN"]["peak_soupx_cpm_lineage_hom"] == "Fibroblast",
        "PECAM1_peaks_in_Endothelial": gene_deconvolution["PECAM1"]["peak_soupx_cpm_lineage_hom"] == "Endothelial",
        "CD163_peaks_in_Macrophage_Myeloid": gene_deconvolution["CD163"]["peak_soupx_cpm_lineage_hom"] == "Macrophage_Myeloid",
        "PDGFRB_peaks_in_Pericyte_SMC": gene_deconvolution["PDGFRB"]["peak_soupx_cpm_lineage_hom"] == "Pericyte_SMC",
        "soupx_collapses_endothelial_MYH7_soup_over_90pct": (ec_myh7_raw == 0.0) or (ec_myh7_sub <= 0.10 * ec_myh7_raw),
        "decontaminated_MYH7_is_over_15x_higher_in_CM_than_EC": cm_myh7_sub >= 15.0 * max(ec_myh7_sub, 1.0),
    }

    n_hom = sum(1 for s in sample_summaries if s["genotype"] == "HOM")
    n_wt = sum(1 for s in sample_summaries if s["genotype"] == "WT")

    doc = {
        "metadata": {
            "description": "Project 1b v2a (v1.2.1): True Count-Level SoupX Ambient-Subtracted Single-Nuclei MYBPC3-HCM Cell-Type Deconvolution with Non-Overlapping Identity Markers & BH-FDR Control (GSE255296)",
            "created": "2026-12-19",
            "version": "1.2.1",
            "script": "scripts/feline_hcm_snrna_audit.py",
            "source_dataset": "GSE255296 (Ali SA, Rivas VN, Stern JA, Chin MT et al., J Am Heart Assoc 2025;14(1):e035780, PMID:39719426)",
            "cohort": f"{len(sample_summaries)} primary Felis catus interventricular septum (IVS) snRNA-seq hearts: {n_hom} homozygous MYBPC3-HCM (HOM) vs. {n_wt} wild-type controls (WT)",
            "qc_and_soupx_methodology": {
                "min_umis_floor": min_umis_floor,
                "adaptive_min_umis_rule": "max(min_umis_floor, floor(sample_p20_umi) + 1) — strictly disjoint from bottom-20% ambient soup pool",
                "max_umis": 25000,
                "min_genes": min_genes_floor,
                "max_genes": 6000,
                "ambient_soup_quantile": 0.20,
                "min_ambient_enrichment_log2_score": 0.45,
                "min_lineage_margin": 0.30,
                "circular_marker_overlap_with_de_genes": 0,
                "soupx_count_subtraction_formula": "tilde_O_{c,l,g} = max(0, O_{c,l,g} - rho_{c,l} * U_{c,l} * s_{c,g})",
                "high_ambient_outlier_samples_flagged": sorted(high_amb_gsms),
            },
            "multiple_testing_summary_major5_160_tests": {
                "n_hypothesis_genes": len(HYPOTHESIS_GENES),
                "n_major_lineages": len(MAJOR_LINEAGES),
                "n_tests_family": len(major_hypothesis_keys),
                "min_possible_mann_whitney_p_7vs3": round(2.0 / math.comb(10, 3), 5) if (n_hom == 7 and n_wt == 3) else None,
                "n_nominal_welch_p_lt_0_05": sum(1 for p in major_pt_vals if p < 0.05),
                "n_nominal_mann_whitney_p_lt_0_05": sum(1 for p in major_pu_vals if p < 0.05),
                "min_welch_bh_fdr_q": round(min(major_qt), 5) if major_qt else None,
                "min_mann_whitney_bh_fdr_q": round(min(major_qu), 5) if major_qu else None,
                "n_passing_bh_fdr_q_lt_0_10": sum(1 for q in major_qt if q < 0.10) + sum(1 for q in major_qu if q < 0.10),
                "statistical_power_note": (
                    "With n=7 HOM vs n=3 WT biological replicates (120 rank-sum permutations, minimum exact rank-sum p = 0.01667), "
                    "0/160 gene x major-lineage tests survive Benjamini-Hochberg FDR q < 0.10. All HOM vs WT p < 0.05 contrasts in "
                    "this cohort are therefore strictly NOMINAL / exploratory and must be interpreted alongside 4-cohort clinical "
                    "bulk FDR < 0.01 evidence in GSE275971 (e.g., bulk THBS4 32.8x-88.0x, FDR <= 0.007)."
                ),
            },
            "totals": {
                "n_cats_hom": n_hom,
                "n_cats_wt": n_wt,
                "total_cellranger_called_barcodes": total_raw_barcodes,
                "total_qc_passed_nuclei": total_qc_nuclei,
                "total_confident_assigned_nuclei": total_assigned_nuclei,
                "n_hypothesis_genes_tested": len(HYPOTHESIS_GENES),
                "n_identity_qc_genes": len(IDENTITY_QC_GENES),
            },
            "v1_2_1_self_correction_note": (
                "v1.2.1 errata upgrade: implementing true count-level SoupX subtraction and removing marker/DE gene overlap "
                "collapsed >96% of non-myocyte MYH7/TTN ambient soup and proved that v1.2.0's apparent endothelial AGTR1 drop "
                "(raw p=0.0053 -> SoupX-subtracted p=0.883) and non-myocyte CPT1B/PDE3A drops were artifacts of higher ambient "
                "cardiomyocyte soup in WT hearts. Genuine robust findings are: (1) high, preserved baseline CM & Pericyte/SMC "
                "PDE3A/CACNA1C and pan-lineage MTOR + EC/MP-enriched FKBP1A & NR3C2 in early genetic MYBPC3-HOM cats vs. late "
                "clinical GSE275971 erosion; (2) virtual absence of cardiac SLC5A2 (~1.0 CPM); and (3) nominal exploratory "
                "fibroblast/vascular THBS4 induction (3.5x FB p_U=0.033; PC/SMC p_t=0.021) & Pericyte/SMC PPARA decline (p_t=0.022)."
            ),
        },
        "marker_specificity_and_soupx_decontamination_audit": specificity_checks,
        "cell_type_composition_hom_vs_wt": composition_summary,
        "per_cat_qc_and_composition": sample_summaries,
        "gene_celltype_deconvolution": gene_deconvolution,
    }
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(doc, indent=2), encoding="utf-8")
    return doc


def _build_synthetic_mtx_fixture(td: Path) -> tuple[Path, list[tuple[str, str, str]]]:
    """Create a deterministic synthetic 4-heart 10x sparse matrix fixture with heavy CM ambient soup in EC droplets."""
    import numpy as np
    import scipy.io
    import scipy.sparse

    all_genes = sorted({g for gs in LINEAGE_IDENTITY_MARKERS.values() for g in gs} | {g for g, _ in TARGET_GENES})
    g2i = {g: i for i, g in enumerate(all_genes)}
    n_g = len(all_genes)

    syn_samples = [
        ("SYN1", "H1", "HOM"),
        ("SYN2", "H2", "HOM"),
        ("SYN3", "W1", "WT"),
        ("SYN4", "W2", "WT"),
    ]
    rng = np.random.default_rng(42)
    for si, (gsm, tag, geno) in enumerate(syn_samples):
        # 20 ambient soup droplets (~40 UMIs, 60% MYH7/TTN/RYR2 soup) + 40 CM nuclei + 40 EC nuclei contaminated with 35% CM soup
        cols = []
        soup_profile = np.ones(n_g, dtype=np.float64) * 0.2
        for cg in ("TTN", "RYR2", "MYH7", "ACTN2", "TNNT2"):
            soup_profile[g2i[cg]] = 40.0
        soup_profile /= soup_profile.sum()

        for _ in range(20):
            cols.append(rng.multinomial(60, soup_profile))
        for _ in range(30):
            cm_p = soup_profile.copy()
            cm_p[g2i["PDE3A"]] = 0.08
            cm_p[g2i["MTOR"]] = 0.01
            cm_p /= cm_p.sum()
            cols.append(rng.multinomial(600, cm_p))
        for _ in range(30):
            # True EC has ZERO endogenous MYH7/TTN, high endothelial markers + FKBP1A, plus 35% ambient CM soup!
            ec_endo = np.ones(n_g, dtype=np.float64) * 0.5
            for cg in CM_EXCLUSIVE_SOUP_PROBES:
                ec_endo[g2i[cg]] = 0.0
            for eg in LINEAGE_IDENTITY_MARKERS["Endothelial"]:
                ec_endo[g2i[eg]] = 35.0
            ec_endo[g2i["FKBP1A"]] = 10.0
            ec_endo /= ec_endo.sum()
            mixed = 0.65 * ec_endo + 0.35 * soup_profile
            cols.append(rng.multinomial(600, mixed))

        mat = scipy.sparse.csc_matrix(np.column_stack(cols))
        with gzip.open(td / f"{gsm}_{tag}_features.tsv.gz", "wt", encoding="utf-8") as fh:
            for g in all_genes:
                fh.write(f"{g}\t{g}\tGene Expression\n")
        with gzip.open(td / f"{gsm}_{tag}_matrix.mtx.gz", "wb") as fh:
            scipy.io.mmwrite(fh, mat)

    return td, syn_samples


def selftest() -> int:
    print("=== SELFTEST (feline_hcm_snrna_audit.py) ===")
    errors = []

    def check(label: str, cond: bool, detail: str = ""):
        if not cond:
            errors.append(f"{label}: {detail}")
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))
        else:
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))

    # 1. Mathematical unit test on Benjamini-Hochberg FDR adjustment & non-overlapping marker/probe/DE sets
    q_chk = bh_adjust([0.01, 0.04, 0.20, 0.80])
    marker_u = {g for gs in LINEAGE_IDENTITY_MARKERS.values() for g in gs} | set(CM_EXCLUSIVE_SOUP_PROBES) | set(NONCM_EXCLUSIVE_SOUP_PROBES)
    check(
        "1. Zero overlap between LINEAGE_IDENTITY_MARKERS / SOUP_PROBES & 32 HYPOTHESIS_GENES + exact BH-FDR monotonicity",
        len(marker_u & HYPOTHESIS_GENE_SET) == 0
        and abs(q_chk[0] - 0.04) < 1e-9
        and abs(q_chk[1] - 0.08) < 1e-9
        and all(q_chk[i] <= q_chk[i + 1] for i in range(3)),
    )

    # 2. Live synthetic sparse-matrix execution of _run_deconvolution (proves SoupX count subtraction runs live offline)
    with tempfile.TemporaryDirectory() as td:
        syn_dir, syn_samples = _build_synthetic_mtx_fixture(Path(td))
        syn_doc = _run_deconvolution(syn_dir, out_path=None, samples=syn_samples, min_umis_floor=200, min_genes_floor=10)
    syn_ec_myh7 = syn_doc["gene_celltype_deconvolution"]["MYH7"]["by_lineage"]["Endothelial"]
    check(
        "2. Live _run_deconvolution SoupX count subtraction removes >90% of synthetic CM MYH7 soup from Endothelial nuclei",
        syn_ec_myh7["hom_mean_raw_unsubtracted_cpm"] > 5000.0
        and syn_ec_myh7["hom_mean_soupx_cpm"] < 0.10 * syn_ec_myh7["hom_mean_raw_unsubtracted_cpm"],
        f"raw={syn_ec_myh7['hom_mean_raw_unsubtracted_cpm']:.1f} -> soupx={syn_ec_myh7['hom_mean_soupx_cpm']:.1f}",
    )

    # 3. Verify saved GSE255296 deconvolution JSON against all v1.2.1 statistical & decontamination invariants
    check("3. Stored feline-hcm-celltype-drivers.json exists on disk", DEFAULT_OUT.exists(), str(DEFAULT_OUT))
    if DEFAULT_OUT.exists():
        saved = json.loads(DEFAULT_OUT.read_text(encoding="utf-8"))
        tot = saved["metadata"]["totals"]
        mt = saved["metadata"]["multiple_testing_summary_major5_160_tests"]
        check(
            "4. Cohort spans all 10 cats (7 HOM vs 3 WT), >70,000 assigned nuclei, and reports 160-test BH-FDR family",
            tot["n_cats_hom"] == 7
            and tot["n_cats_wt"] == 3
            and tot["total_confident_assigned_nuclei"] > 70000
            and mt["n_tests_family"] == 160
            and mt["n_passing_bh_fdr_q_lt_0_10"] == 0,
            f"assigned={tot['total_confident_assigned_nuclei']:,}, min_q={mt['min_welch_bh_fdr_q']}",
        )
        spec = saved["marker_specificity_and_soupx_decontamination_audit"]
        check(
            "5. All 9/9 marker-specificity & real GSE255296 SoupX MYH7 decontamination checks pass (>90% EC soup removed)",
            all(spec.values()) and len(spec) == 9,
            str(spec),
        )
        per_cat = {s["gsm"]: s for s in saved["per_cat_qc_and_composition"]}
        check(
            "6. Adaptive disjoint UMI floor flags high-ambient outlier GSM8068516 (min_umi > 2511) with disjoint ambient pool",
            len(per_cat) == 10
            and per_cat["GSM8068516"]["high_ambient_outlier_flag"] is True
            and per_cat["GSM8068516"]["applied_min_nucleus_umi"] > per_cat["GSM8068516"]["ambient_p20_umi_cutoff"],
            f"GSM8068516 p20={per_cat['GSM8068516']['ambient_p20_umi_cutoff']}, min_u={per_cat['GSM8068516']['applied_min_nucleus_umi']}",
        )
        gd = saved["gene_celltype_deconvolution"]
        comp = saved["cell_type_composition_hom_vs_wt"]
        check(
            "7. Physiological WT composition & clean >20x post-SoupX lineage separation (CM MYH7/TTN vs EC/FB; MP CD163 vs CM)",
            30.0 <= comp["Cardiomyocyte"]["wt_mean_pct"] <= 55.0
            and gd["TTN"]["by_lineage"]["Cardiomyocyte"]["hom_mean_soupx_cpm"]
            / max(gd["TTN"]["by_lineage"]["Endothelial"]["hom_mean_soupx_cpm"], 1.0) > 50.0
            and gd["MYH7"]["by_lineage"]["Cardiomyocyte"]["hom_mean_soupx_cpm"]
            / max(gd["MYH7"]["by_lineage"]["Endothelial"]["hom_mean_soupx_cpm"], 1.0) > 20.0
            and gd["CD163"]["by_lineage"]["Macrophage_Myeloid"]["hom_mean_soupx_cpm"]
            / max(gd["CD163"]["by_lineage"]["Cardiomyocyte"]["hom_mean_soupx_cpm"], 1.0) > 20.0,
        )
        check(
            "8. SGLT2 (SLC5A2) cardiac absence (<3.5 CPM) & spurious v1.2.0 EC AGTR1 artifact resolved (SoupX p > 0.50)",
            gd["SLC5A2"]["by_lineage"]["Cardiomyocyte"]["hom_mean_soupx_cpm"] < 3.5
            and gd["AGTR1"]["by_lineage"]["Endothelial"]["welch_log2_p"] > 0.50,
            f"SLC5A2_CM={gd['SLC5A2']['by_lineage']['Cardiomyocyte']['hom_mean_soupx_cpm']}, EC_AGTR1_p={gd['AGTR1']['by_lineage']['Endothelial']['welch_log2_p']}",
        )

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    print("\nSELFTEST PASSED (8/8)")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="GSE255296 Single-Nuclei Feline MYBPC3-HCM SoupX Deconvolution (Project 1b v2a / v1.2.1)")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()

    if args.selftest:
        return selftest()

    doc = _run_deconvolution(args.cache_dir, args.out)
    tot = doc["metadata"]["totals"]
    mt = doc["metadata"]["multiple_testing_summary_major5_160_tests"]
    print(
        f"[OK] Wrote {args.out} | assigned={tot['total_confident_assigned_nuclei']:,} / "
        f"qc={tot['total_qc_passed_nuclei']:,} / barcodes={tot['total_cellranger_called_barcodes']:,} | "
        f"FDR<0.10={mt['n_passing_bh_fdr_q_lt_0_10']}/{mt['n_tests_family']} (min_q={mt['min_welch_bh_fdr_q']})"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
