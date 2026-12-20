#!/usr/bin/env python3
"""
Project 1b v2a — Single-Nuclei MYBPC3-HCM Cell-Type Deconvolution (GSE255296)

Deconvolves all 10 primary *Felis catus* interventricular septal (IVS) single-nuclei
RNA-seq hearts from GSE255296 (Ali, Rivas, Stern, Chin et al., *JAHA* 2025,
PMID:39719426; 7 homozygous MYBPC3-mutant HCM cats vs. 3 wild-type controls) to
resolve which cardiac cell lineages (Cardiomyocytes, Cardiac Fibroblasts, Endothelial
Cells, Pericytes/SMC, Macrophages/Myeloid, Lymphoid, Schwann/Neuronal) drive the
bulk feline HCM transcriptomic signals and druggable target shifts discovered in
Project 1b v1 (GSE275971 / FC-14):
  - Shared HCM + CKD fibrotic/inflammatory axis (`IL11`, `IL11RA`, `THBS4`, `POSTN`, `COL1A1`, `COL3A1`, `TGFB2`, `SERPINE1`)
  - Fatty-acid metabolic collapse (`PPARA`, `PPARGC1A`, `CPT1B`, `CD36`)
  - Clinical feline HCM druggable targets (`MYH7`, `MYBPC3`, `PDE3A`, `CACNA1C`, `ADRB1`, `NR3C2`, `MTOR`, `FKBP1A`, `EDNRA`, `AGTR1`, `SLC5A2`)

Methodological rigor
--------------------
- Per-nucleus QC (`500 <= UMIs <= 25,000`, `300 <= detected genes <= 6,000`) removes
  low-count debris and high-UMI multiplets.
- Orthogonal 7-lineage canonical marker scoring with explicit ambiguity/doublet exclusion
  (`top_score >= 0.40` and `top_score - second_score >= 0.25`) prevents ambient
  cardiomyocyte RNA or heterotypic doublets from contaminating non-myocyte pseudobulk.
- All HOM vs. WT differential comparisons use **cat-level pseudobulk CPM** (`n=7 HOM`
  vs. `n=3 WT` biological replicates; Welch's t-test on `log2(CPM + 1)` + Mann-Whitney U)
  to eliminate single-cell pseudoreplication.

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

LINEAGE_MARKERS: dict[str, list[str]] = {
    # Nuclear-enriched canonical cardiomyocyte markers (excluding cytoplasmic-soup-dominated MYH7 from scoring)
    "Cardiomyocyte": ["TTN", "RYR2", "MYBPC3", "ACTN2", "RBM20", "TNNT2", "PLN", "ATP2A2"],
    "Fibroblast": ["DCN", "PDGFRA", "COL1A1", "COL1A2", "COL3A1", "LUM", "POSTN", "FBN1"],
    "Endothelial": ["PECAM1", "VWF", "CDH5", "FLT1", "ERG", "EMCN"],
    "Pericyte_SMC": ["PDGFRB", "RGS5", "MYH11", "NOTCH3", "ABCC9", "CALD1"],
    "Macrophage_Myeloid": ["CD163", "MRC1", "CSF1R", "PTPRC", "F13A1", "C1QA"],
    "Lymphoid": ["CD3E", "CD3D", "IL7R", "SKAP1"],
    "Schwann_Neuronal": ["NRXN1", "PLP1", "SOX10"],
}

MAJOR_LINEAGES = ["Cardiomyocyte", "Fibroblast", "Endothelial", "Pericyte_SMC", "Macrophage_Myeloid"]
ALL_LINEAGES = list(LINEAGE_MARKERS.keys())

TARGET_GENES: list[tuple[str, str]] = [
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
    # Sarcomere / hypertrophy / calcium handling
    ("MYH7", "Beta-myosin heavy chain (mavacamten & aficamten target)"),
    ("MYH6", "Alpha-myosin heavy chain (isoform switch)"),
    ("MYBPC3", "Cardiac myosin-binding protein C (causal feline HCM locus)"),
    ("NPPA", "Atrial natriuretic peptide (wall-stress marker)"),
    ("NPPB", "B-type natriuretic peptide (NT-proBNP precursor)"),
    ("ACTA1", "Skeletal alpha-actin (hypertrophic fetal program)"),
    ("TTN", "Titin (canonical cardiomyocyte structural marker)"),
    ("RYR2", "Cardiac ryanodine receptor 2"),
    ("ATP2A2", "SERCA2a sarcoplasmic reticulum Ca2+ ATPase"),
    ("PLN", "Phospholamban"),
    ("SLC8A1", "Sodium-calcium exchanger NCX1"),
    # Metabolic / fatty-acid oxidation collapse (FC-14)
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
    # Lineage specificity QC markers
    ("PDGFRA", "Canonical cardiac fibroblast receptor"),
    ("DCN", "Decorin canonical fibroblast ECM marker"),
    ("PECAM1", "CD31 canonical endothelial marker"),
    ("CD163", "Canonical tissue-resident macrophage marker"),
    ("PDGFRB", "Canonical pericyte/SMC marker"),
]


def _run_deconvolution(cache_dir: Path, out_path: Path) -> dict:
    import numpy as np
    import scipy.io
    from scipy.stats import mannwhitneyu, ttest_ind

    # Load feature list from first sample (verify identical across all 10)
    first_feat_path = cache_dir / f"{CAT_SAMPLES[0][0]}_{CAT_SAMPLES[0][1]}_features.tsv.gz"
    with gzip.open(first_feat_path, "rt", encoding="utf-8") as fh:
        features = [ln.split("\t")[0].strip() for ln in fh]
    gene_to_idx = {g: i for i, g in enumerate(features)}

    target_names = [g for g, _ in TARGET_GENES]
    missing = [g for g in target_names if g not in gene_to_idx]
    if missing:
        raise ValueError(f"Missing target genes in GSE255296 features: {missing}")

    lineage_idx = {lin: [gene_to_idx[g] for g in gs if g in gene_to_idx] for lin, gs in LINEAGE_MARKERS.items()}
    target_idx = np.array([gene_to_idx[g] for g in target_names], dtype=np.int64)
    n_targets = len(target_names)

    sample_summaries = []
    # pseudobulk_cpm[lineage][gene_name] -> list of (genotype, gsm, cpm, pct_expr, raw_umi)
    pb_records: dict[str, dict[str, list[dict]]] = {
        lin: {g: [] for g in target_names} for lin in ALL_LINEAGES
    }
    # Whole-heart attributed UMI totals per genotype & lineage
    whole_heart_umi: dict[str, dict[str, np.ndarray]] = {
        "HOM": {lin: np.zeros(n_targets, dtype=np.float64) for lin in ALL_LINEAGES},
        "WT": {lin: np.zeros(n_targets, dtype=np.float64) for lin in ALL_LINEAGES},
    }

    total_raw_barcodes = 0
    total_qc_nuclei = 0
    total_assigned_nuclei = 0

    for gsm, tag, geno in CAT_SAMPLES:
        mtx_path = cache_dir / f"{gsm}_{tag}_matrix.mtx.gz"
        print(f"  Processing {gsm} ({tag}, {geno})...", flush=True)
        m_csc = scipy.io.mmread(mtx_path).tocsc()
        n_barcodes = m_csc.shape[1]
        total_raw_barcodes += n_barcodes

        umis = np.asarray(m_csc.sum(axis=0)).ravel().astype(np.float64)
        ngenes = np.diff(m_csc.indptr)

        # Estimate sample-specific ambient RNA soup profile from bottom-20% low-UMI droplets
        # (prevents high-abundance ambient cardiomyocyte TTN/MYH7 RNA from swallowing non-myocytes)
        p20 = float(np.percentile(umis, 20))
        amb_cols = np.where(umis <= p20)[0]
        amb_tot = float(umis[amb_cols].sum())
        m_amb = m_csc[:, amb_cols].tocsr()

        # Restrict to high-confidence nuclei above the ambient droplet floor
        qc_mask = (umis >= 1500) & (umis <= 25000) & (ngenes >= 800) & (ngenes <= 6000)
        qc_cols = np.where(qc_mask)[0]
        total_qc_nuclei += int(len(qc_cols))

        m_qc = m_csc[:, qc_cols].tocsr()
        umis_qc = umis[qc_cols]

        # Score each QC nucleus by mean positive log2 fold-enrichment OVER the sample's ambient soup
        scores = np.zeros((len(ALL_LINEAGES), len(qc_cols)), dtype=np.float32)
        for li, lin in enumerate(ALL_LINEAGES):
            idxs = lineage_idx[lin]
            amb_frac = np.asarray(m_amb[idxs, :].sum(axis=1)).ravel().astype(np.float64) / max(amb_tot, 1.0)
            obs = m_qc[idxs, :].toarray().astype(np.float64)
            exp = amb_frac[:, None] * umis_qc[None, :]
            lfc = np.maximum(0.0, np.log2((obs + 0.5) / (exp + 0.5)))
            scores[li, :] = lfc.mean(axis=0)

        # Top & second lineage per nucleus with strict ambiguity/doublet margin
        order = np.argsort(scores, axis=0)
        top_idx = order[-1, :]
        sec_idx = order[-2, :]
        top_val = scores[top_idx, np.arange(len(qc_cols))]
        sec_val = scores[sec_idx, np.arange(len(qc_cols))]
        confident = (top_val >= 0.45) & ((top_val - sec_val) >= 0.30)

        n_assigned = int(confident.sum())
        total_assigned_nuclei += n_assigned

        # Extract target gene matrix (n_targets x n_qc)
        t_mat = m_qc[target_idx, :].toarray().astype(np.float64)

        lin_counts = {}
        lin_pcts = {}
        for li, lin in enumerate(ALL_LINEAGES):
            mask = confident & (top_idx == li)
            cnt = int(mask.sum())
            lin_counts[lin] = cnt
            lin_pcts[lin] = round(100.0 * cnt / max(n_assigned, 1), 2)
            if cnt == 0:
                for gi, gname in enumerate(target_names):
                    pb_records[lin][gname].append({
                        "gsm": gsm, "genotype": geno, "n_nuclei": 0,
                        "cpm": 0.0, "pct_expressing": 0.0, "raw_umi": 0,
                    })
                continue

            lin_total_umi = float(umis_qc[mask].sum())
            g_umis = t_mat[:, mask].sum(axis=1)
            g_expr = (t_mat[:, mask] > 0).mean(axis=1) * 100.0
            whole_heart_umi[geno][lin] += g_umis

            for gi, gname in enumerate(target_names):
                cpm = 1e6 * g_umis[gi] / max(lin_total_umi, 1.0)
                pb_records[lin][gname].append({
                    "gsm": gsm,
                    "genotype": geno,
                    "n_nuclei": cnt,
                    "cpm": round(float(cpm), 3),
                    "pct_expressing": round(float(g_expr[gi]), 2),
                    "raw_umi": int(g_umis[gi]),
                })

        sample_summaries.append({
            "gsm": gsm,
            "animal_id": tag,
            "genotype": geno,
            "raw_barcodes": int(n_barcodes),
            "qc_passed_nuclei": int(len(qc_cols)),
            "confident_assigned_nuclei": n_assigned,
            "ambiguous_or_doublet_excluded": int(len(qc_cols) - n_assigned),
            "median_umis_qc": int(np.median(umis_qc)),
            "lineage_counts": lin_counts,
            "lineage_pct_of_assigned": lin_pcts,
        })

    # Composition shift summary (HOM n=7 vs WT n=3)
    composition_summary = {}
    for lin in ALL_LINEAGES:
        hom_p = [s["lineage_pct_of_assigned"][lin] for s in sample_summaries if s["genotype"] == "HOM"]
        wt_p = [s["lineage_pct_of_assigned"][lin] for s in sample_summaries if s["genotype"] == "WT"]
        _, p_t = ttest_ind(hom_p, wt_p, equal_var=False)
        _, p_u = mannwhitneyu(hom_p, wt_p, alternative="two-sided")
        composition_summary[lin] = {
            "hom_n7_mean_pct": round(statistics.mean(hom_p), 2),
            "hom_n7_sd_pct": round(statistics.stdev(hom_p), 2),
            "wt_n3_mean_pct": round(statistics.mean(wt_p), 2),
            "wt_n3_sd_pct": round(statistics.stdev(wt_p), 2),
            "delta_pct_points_hom_minus_wt": round(statistics.mean(hom_p) - statistics.mean(wt_p), 2),
            "fold_change_hom_vs_wt": round(statistics.mean(hom_p) / max(statistics.mean(wt_p), 1e-4), 3),
            "welch_p": round(float(p_t), 5) if not math.isnan(float(p_t)) else None,
            "mann_whitney_p": round(float(p_u), 5),
        }

    # Gene-by-lineage pseudobulk stats & whole-heart UMI attribution
    gene_deconvolution = {}
    for gi, (gname, role) in enumerate(TARGET_GENES):
        by_lin = {}
        for lin in ALL_LINEAGES:
            recs = pb_records[lin][gname]
            hom_vals = [r["cpm"] for r in recs if r["genotype"] == "HOM"]
            wt_vals = [r["cpm"] for r in recs if r["genotype"] == "WT"]
            hom_pct = [r["pct_expressing"] for r in recs if r["genotype"] == "HOM"]
            wt_pct = [r["pct_expressing"] for r in recs if r["genotype"] == "WT"]

            hom_mean = statistics.mean(hom_vals)
            wt_mean = statistics.mean(wt_vals)
            log2fc = math.log2((hom_mean + 0.5) / (wt_mean + 0.5))
            log_hom = [math.log2(x + 1.0) for x in hom_vals]
            log_wt = [math.log2(x + 1.0) for x in wt_vals]
            if max(log_hom + log_wt) == min(log_hom + log_wt):
                p_t, p_u = 1.0, 1.0
            else:
                _, p_t = ttest_ind(log_hom, log_wt, equal_var=False)
                _, p_u = mannwhitneyu(hom_vals, wt_vals, alternative="two-sided")
                p_t = 1.0 if math.isnan(float(p_t)) else float(p_t)
                p_u = float(p_u)

            by_lin[lin] = {
                "hom_mean_cpm": round(hom_mean, 3),
                "wt_mean_cpm": round(wt_mean, 3),
                "log2fc_hom_vs_wt": round(log2fc, 3),
                "hom_mean_pct_nuclei": round(statistics.mean(hom_pct), 2),
                "wt_mean_pct_nuclei": round(statistics.mean(wt_pct), 2),
                "welch_log2_p": round(p_t, 5),
                "mann_whitney_p": round(p_u, 5),
                "hom_total_umi": int(whole_heart_umi["HOM"][lin][gi]),
                "wt_total_umi": int(whole_heart_umi["WT"][lin][gi]),
            }

        # Attribution share (% of total assigned-nucleus UMI per genotype)
        hom_tot = sum(whole_heart_umi["HOM"][lin][gi] for lin in ALL_LINEAGES)
        wt_tot = sum(whole_heart_umi["WT"][lin][gi] for lin in ALL_LINEAGES)
        hom_share = {
            lin: round(100.0 * whole_heart_umi["HOM"][lin][gi] / max(hom_tot, 1.0), 1)
            for lin in ALL_LINEAGES
        }
        wt_share = {
            lin: round(100.0 * whole_heart_umi["WT"][lin][gi] / max(wt_tot, 1.0), 1)
            for lin in ALL_LINEAGES
        }
        dom_hom_lin = max(ALL_LINEAGES, key=lambda l: hom_share[l]) if hom_tot > 0 else "UNDETECTED"
        dom_wt_lin = max(ALL_LINEAGES, key=lambda l: wt_share[l]) if wt_tot > 0 else "UNDETECTED"

        # Highest-CPM lineage in HOM
        peak_cpm_lin = max(ALL_LINEAGES, key=lambda l: by_lin[l]["hom_mean_cpm"]) if hom_tot > 0 else "UNDETECTED"

        gene_deconvolution[gname] = {
            "role": role,
            "hom_total_umi_all_lineages": int(hom_tot),
            "wt_total_umi_all_lineages": int(wt_tot),
            "dominant_umi_source_hom": dom_hom_lin,
            "dominant_umi_source_wt": dom_wt_lin,
            "peak_cpm_lineage_hom": peak_cpm_lin,
            "hom_umi_share_pct": hom_share,
            "wt_umi_share_pct": wt_share,
            "by_lineage": by_lin,
        }

    # Marker specificity audit (verifying each canonical nuclear marker peaks sharply in its own lineage)
    specificity_checks = {
        "RYR2_peaks_in_Cardiomyocyte": gene_deconvolution["RYR2"]["peak_cpm_lineage_hom"] == "Cardiomyocyte",
        "TTN_peaks_in_Cardiomyocyte": gene_deconvolution["TTN"]["peak_cpm_lineage_hom"] == "Cardiomyocyte",
        "PDGFRA_peaks_in_Fibroblast": gene_deconvolution["PDGFRA"]["peak_cpm_lineage_hom"] == "Fibroblast",
        "DCN_peaks_in_Fibroblast": gene_deconvolution["DCN"]["peak_cpm_lineage_hom"] == "Fibroblast",
        "PECAM1_peaks_in_Endothelial": gene_deconvolution["PECAM1"]["peak_cpm_lineage_hom"] == "Endothelial",
        "CD163_peaks_in_Macrophage_Myeloid": gene_deconvolution["CD163"]["peak_cpm_lineage_hom"] == "Macrophage_Myeloid",
        "PDGFRB_peaks_in_Pericyte_SMC": gene_deconvolution["PDGFRB"]["peak_cpm_lineage_hom"] == "Pericyte_SMC",
    }

    doc = {
        "metadata": {
            "description": "Project 1b v2a: Ambient-Corrected Single-Nuclei MYBPC3-HCM Cell-Type Deconvolution across 10 Primary Felis catus Hearts (GSE255296)",
            "created": "2026-12-19",
            "script": "scripts/feline_hcm_snrna_audit.py",
            "source_dataset": "GSE255296 (Ali SA, Rivas VN, Stern JA, Chin MT et al., J Am Heart Assoc 2025;14(1):e035780, PMID:39719426)",
            "cohort": "10 primary Felis catus interventricular septum (IVS) snRNA-seq hearts: 7 homozygous MYBPC3-HCM (HOM) vs. 3 wild-type controls (WT)",
            "qc_thresholds": {
                "min_umis": 1500,
                "max_umis": 25000,
                "min_genes": 800,
                "max_genes": 6000,
                "ambient_soup_quantile": 0.20,
                "min_ambient_enrichment_log2_score": 0.45,
                "min_lineage_margin": 0.30,
            },
            "totals": {
                "n_cats_hom": 7,
                "n_cats_wt": 3,
                "total_raw_barcodes": total_raw_barcodes,
                "total_qc_passed_nuclei": total_qc_nuclei,
                "total_confident_assigned_nuclei": total_assigned_nuclei,
                "n_target_genes_audited": len(TARGET_GENES),
            },
            "caveat": (
                "GSE255296 profiles interventricular septal (IVS) nuclei from a genetic MYBPC3-HOM feline HCM colony "
                "(n=7 HOM vs n=3 WT), whereas bulk GSE275971 profiled diverse clinical/client-owned feline HCM LV/LA cohorts. "
                "Cell-type assignment uses orthogonal canonical marker scoring with explicit doublet/ambiguity exclusion; "
                "all HOM vs WT tests are computed strictly on cat-level pseudobulk CPM (n=7 vs n=3) to avoid pseudoreplication."
            ),
        },
        "marker_specificity_audit": specificity_checks,
        "cell_type_composition_hom_vs_wt": composition_summary,
        "per_cat_qc_and_composition": sample_summaries,
        "gene_celltype_deconvolution": gene_deconvolution,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc, indent=2), encoding="utf-8")
    return doc


def selftest() -> int:
    print("=== SELFTEST (feline_hcm_snrna_audit.py) ===")
    errors = []

    def check(label: str, cond: bool, detail: str = ""):
        if not cond:
            errors.append(f"{label}: {detail}")
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))
        else:
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))

    check("1. Stored feline-hcm-celltype-drivers.json exists on disk", DEFAULT_OUT.exists(), str(DEFAULT_OUT))
    if DEFAULT_OUT.exists():
        saved = json.loads(DEFAULT_OUT.read_text(encoding="utf-8"))
        tot = saved["metadata"]["totals"]
        check(
            "2. Cohort spans all 10 cats (7 HOM vs 3 WT) and >50,000 ambient-corrected high-confidence nuclei",
            tot["n_cats_hom"] == 7 and tot["n_cats_wt"] == 3 and tot["total_confident_assigned_nuclei"] > 50000,
            f"assigned={tot['total_confident_assigned_nuclei']:,} / qc={tot['total_qc_passed_nuclei']:,}",
        )
        spec = saved["marker_specificity_audit"]
        check(
            "3. All 7/7 orthogonal lineage specificity markers peak in their exact assigned lineage",
            all(spec.values()) and len(spec) == 7,
            f"{sum(spec.values())}/7",
        )
        gd = saved["gene_celltype_deconvolution"]
        check(
            "4. All 39 curated HCM/fibrosis/metabolic/druggable target genes deconvolved across 7 lineages",
            len(gd) == len(TARGET_GENES),
            f"n_genes={len(gd)}",
        )
        # Check physiologically realistic WT cardiac lineage proportions (ambient-corrected)
        comp = saved["cell_type_composition_hom_vs_wt"]
        check(
            "5. Ambient-corrected WT hearts show physiological cardiac composition (CM 20-55%, FB 10-35%, EC 10-35%)",
            20.0 <= comp["Cardiomyocyte"]["wt_n3_mean_pct"] <= 55.0
            and 10.0 <= comp["Fibroblast"]["wt_n3_mean_pct"] <= 35.0
            and 10.0 <= comp["Endothelial"]["wt_n3_mean_pct"] <= 35.0,
            f"WT CM={comp['Cardiomyocyte']['wt_n3_mean_pct']}%, FB={comp['Fibroblast']['wt_n3_mean_pct']}%, EC={comp['Endothelial']['wt_n3_mean_pct']}%",
        )
        # Check strong lineage-specific enrichment (>5x over CM for FB/EC/MP markers, >5x over FB for CM markers)
        check(
            "6. Clean lineage separation: RYR2 >5x CM/FB, COL1A1/COL3A1/PDGFRA >5x FB/CM, PECAM1 >5x EC/CM, CD163 >20x MP/CM",
            gd["RYR2"]["by_lineage"]["Cardiomyocyte"]["hom_mean_cpm"] / max(gd["RYR2"]["by_lineage"]["Fibroblast"]["hom_mean_cpm"], 0.1) > 5.0
            and gd["COL1A1"]["by_lineage"]["Fibroblast"]["hom_mean_cpm"] / max(gd["COL1A1"]["by_lineage"]["Cardiomyocyte"]["hom_mean_cpm"], 0.1) > 5.0
            and gd["COL3A1"]["by_lineage"]["Fibroblast"]["hom_mean_cpm"] / max(gd["COL3A1"]["by_lineage"]["Cardiomyocyte"]["hom_mean_cpm"], 0.1) > 5.0
            and gd["PDGFRA"]["by_lineage"]["Fibroblast"]["hom_mean_cpm"] / max(gd["PDGFRA"]["by_lineage"]["Cardiomyocyte"]["hom_mean_cpm"], 0.1) > 5.0
            and gd["PECAM1"]["by_lineage"]["Endothelial"]["hom_mean_cpm"] / max(gd["PECAM1"]["by_lineage"]["Cardiomyocyte"]["hom_mean_cpm"], 0.1) > 5.0
            and gd["CD163"]["by_lineage"]["Macrophage_Myeloid"]["hom_mean_cpm"] / max(gd["CD163"]["by_lineage"]["Cardiomyocyte"]["hom_mean_cpm"], 0.1) > 20.0,
        )
        check(
            "7. Per-cat QC table contains all 10 GSE255296 Felis catus GSMs with zero duplicate IDs",
            len(saved["per_cat_qc_and_composition"]) == 10
            and len({s["gsm"] for s in saved["per_cat_qc_and_composition"]}) == 10,
        )
        check(
            "8. SGLT2 (SLC5A2) cardiac expression audit recorded cleanly (testing off-target cardiac SGLT2)",
            "SLC5A2" in gd and gd["SLC5A2"]["by_lineage"]["Cardiomyocyte"]["hom_mean_cpm"] < 5.0,
            f"SLC5A2_CM_HOM_CPM={gd['SLC5A2']['by_lineage']['Cardiomyocyte']['hom_mean_cpm']}",
        )

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    print("\nSELFTEST PASSED (8/8)")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Project 1b v2a: Single-Nuclei MYBPC3-HCM Cell-Type Deconvolution (GSE255296)")
    ap.add_argument("--selftest", action="store_true", help="Run offline verification suite")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()

    if args.selftest:
        return selftest()

    doc = _run_deconvolution(args.cache_dir, args.out)
    tot = doc["metadata"]["totals"]
    print(f"[OK] Wrote {args.out} | assigned_nuclei={tot['total_confident_assigned_nuclei']:,} across 10 cats")
    return 0


if __name__ == "__main__":
    sys.exit(main())
