#!/usr/bin/env python3
"""
Project 2 v4 — Pan-Feline 6-Pathogen Retrospective Sequence-Conservation &
Empirical Crystal-Groove Set-Cover Benchmark (`FeLV` & `FIV` Depth Expansion).

Altruistic Feline Health Care & Animal Welfare Purpose Context:
  Feline Conjectures (a creation of the NioLiv project — "nine lives") is an open,
  non-commercial veterinary health care and animal-welfare computational synthesis
  resource for domestic cats (Felis catus). This module performs strictly
  retrospective descriptive sequence-conservation and published X-ray crystal-anchor
  set-cover benchmarking over public NCBI viral protein sequences across six standard
  preventive veterinary cat vaccine targets (FCoV/FIPV, FeLV, FIV, FCV, FHV-1, FPV).

Methodological & Scientific Guardrails:
  1. Upholds BOTH pre-registered pan-HLA Transfer Gate FAIL verdicts:
       - Class I FLA-E/H/K gate FAIL (median 34-pos identity 0.6618 < HLA P10 0.9706)
       - Class II FLA-DRB gate FAIL (median 21-pos identity 0.6000 < HLA-DRB P10 0.9524)
     Operates EXCLUSIVELY on the 3 experimentally crystal-solved feline MHC Class I
     grooves: FLAI-E*01801 (5XMF/5XMM), FLAI-E*00301 (7XQU; exact 34/34 contact-residue
     match to FLAI-E*00302 and FLAI-E*00303), and FLAI-K*00701 (7XQS/7XQT).
     ZERO NetMHCpan, MHCflurry, DLA-88, or HLA-DRB1 extrapolation.
  2. Exact 3-Stage Sequential Lexicographic MILP via SciPy HiGHS (`mip_rel_gap=0.0`):
       - Stage 1 maximizes an exact integer equal-antigen-weighted >=1-hit unique-variant
         coverage objective Z1, then locks Z1 >= Z1* - 0.1.
       - Stage 2 maximizes an exact integer equal-antigen-weighted >=2-hit distinct-locus
         co-coverage objective Z2, then locks Z2 >= Z2* - 0.1.
       - Stage 3 maximizes an integer-scaled descriptive per-peptide tie-breaker score
         subject to locked Z1* and Z2*, recording SciPy/NumPy/Biopython versions, binary
         vs. continuous variable counts, status, objective value, dual bound, and
         optimality gap at every stage. Auxiliary upper-bounded variables h_{s,l} and
         y1_s are relaxed to continuous [0, 1] (binary upper bounds at fixed binary x
         preserve exact integer lexicographic optima Z1* and Z2*).
  3. Explicit Evidence Boundaries:
       - Distinguishes raw contiguous substring membership (`pep in raw_ncbi_seq`),
         distinct-locus non-overlapping (`>=9 aa`) dual-hit accounting, and pairwise-
         aligned canonical reference start coordinates (`ref_pos_1based`).
       - Distinguishes pooled multi-groove sequence coverage across a panel from
         single-groove sequence coverage (e.g., DSH7 carries only FLAI-K*00701) and
         observed genotype-carrier frequency in Holmes et al. 2013 (n = 12 typed cats:
         7/12 = 58.33% covered [DSH2, DSH5, DSH7, Himalayan, Persian, Savannah, Siamese];
         5/12 = 41.67% uncovered [DSH1, DSH3, DSH4, DLH, Tonkinese]; 0/12 carry
         FLAI-E*01801). None establishes vaccine efficacy or clinical protection.
       - Labels IEDB overlaps strictly as 9-mer substring containment within longer
         assayed feline T-cell peptide regions (0/73 positive peptides are 9-mers;
         72/73 lack MHC allele annotations).

Usage:
    python scripts/feline_cassette_optimizer.py --rebuild
    python scripts/feline_cassette_optimizer.py --selftest
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import Bio
import numpy as np
import scipy
import scipy.sparse as sp_sparse
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from scipy.optimize import Bounds, LinearConstraint, milp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from feline_v2_fcov23_and_fla_pop import (
    BUONOCORE_2024_PMC10971392_FIPV_S_CTL,
    CHAWLA_2023_PMC10773687_FIPV_S_CTL,
    MICHALKA_2026_PMC13029239_FIV_EPITOPES,
)
from feline_vaccine_cli import CRYSTAL_GROOVE_EQUIVALENTS, match_empirical_fla_motifs, wilson_95ci
from fla_groove_and_fcov_map import SOLVED_FLA_ALLELES, STANDARD_AAS

BASE = SCRIPT_DIR.parent
DATA_DIR = BASE / "data"
DOCS_DIR = BASE / "docs"
CACHE_P2_V4 = BASE / "cache" / "ncbi_p2_v4"
CACHE_FHV_FPV = BASE / "cache" / "ncbi_fhv_fpv" / "fhv_fpv_sequences.json"

PATHOGEN_CAT_PATH = DATA_DIR / "feline-pathogen-proteome-catalog.json"
GATE1_PATH = DATA_DIR / "fla-transfer-gate-result.json"
GATE2_PATH = DATA_DIR / "fla-class2-transfer-gate-result.json"
FLAPOP_PATH = DATA_DIR / "fla-population-frequency-coverage.json"
IEDB_PATH = DATA_DIR / "iedb-feline-tcell-peptides.json"

DEFAULT_JSON_OUT = DATA_DIR / "feline-empirical-cassette-designs.json"
DEFAULT_MD_OUT = DOCS_DIR / "project2-v4-cassette-optimizer.md"

SCHEMA_VERSION = "2.4.1"
SOLVED_ALLELE_ORDER = ("FLAI-E*01801", "FLAI-E*00301", "FLAI-K*00701")
PATHOGEN_ORDER = ("FCoV", "FeLV", "FIV", "FCV", "FHV-1", "FPV")
BUDGETS = (3, 6, 9)

# Kyte-Doolittle hydropathy values for descriptive GRAVY reporting
KYTE_DOOLITTLE: dict[str, float] = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5,
    "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7, "S": -0.8,
    "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
    "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

ANTIGEN_SPECS: list[dict[str, Any]] = [
    {
        "antigen_id": "FCoV_spike",
        "pathogen": "FCoV",
        "protein_label": "Spike (S1+S2, incl. 20 clinical FCoV-23 Cyprus records)",
        "source_kind": "catalog_plus_p2v4_cache",
        "cat_virus_key": "FCoV",
        "cat_protein_key": "spike",
        "fasta_files": ["fcov_spike_field.fasta"],
        "include_fcov23": "spike",
        "min_ref_span": 0.75,
        "min_aligned_identity": 0.45,
        "crop_variant_to_ref_span": False,
        "prev_v2_v3a_qc_count": 71,
        "qc_note": ">=75% ref span, >=45% aligned identity (retains 19 Domain-0-deleted FCoV-23 S-shorts + Type I/II FCoV Spike).",
    },
    {
        "antigen_id": "FCoV_nucleocapsid",
        "pathogen": "FCoV",
        "protein_label": "Nucleocapsid (N, incl. 20 clinical FCoV-23 Cyprus records)",
        "source_kind": "catalog_plus_p2v4_cache",
        "cat_virus_key": "FCoV",
        "cat_protein_key": "nucleocapsid",
        "fasta_files": ["fcov_nuc_field.fasta"],
        "include_fcov23": "nucleocapsid",
        "min_ref_span": 0.85,
        "min_aligned_identity": 0.70,
        "crop_variant_to_ref_span": False,
        "prev_v2_v3a_qc_count": 71,
        "qc_note": ">=85% ref span, >=70% aligned identity.",
    },
    {
        "antigen_id": "FeLV_envelope",
        "pathogen": "FeLV",
        "protein_label": "Envelope (gp70SU + p15ETM, Subgroups A/B/C)",
        "source_kind": "catalog_plus_p2v4_cache",
        "cat_virus_key": "FeLV",
        "cat_protein_key": "envelope",
        "fasta_files": ["felv_env_field.fasta"],
        "include_fcov23": None,
        "min_ref_span": 0.85,
        "min_aligned_identity": 0.70,
        "crop_variant_to_ref_span": False,
        "prev_v2_v3a_qc_count": 53,
        "qc_note": ">=85% ref span, >=70% aligned identity; excludes Feline sarcoma virus & short fragments.",
    },
    {
        "antigen_id": "FeLV_gag",
        "pathogen": "FeLV",
        "protein_label": "Gag (Pr65gag-aligned spans [459-518 aa] across Pr65, gPr80gag & Gag-Pro-Pol)",
        "source_kind": "catalog_plus_p2v4_cache",
        "cat_virus_key": "FeLV",
        "cat_protein_key": "gag",
        "fasta_files": [
            "felv_gag_standalone.fasta",
            "felv_gagpol_poly.fasta",
            "felv_gag_broad_400_1900.fasta",
        ],
        "include_fcov23": None,
        "min_ref_span": 0.85,
        "min_aligned_identity": 0.70,
        "crop_variant_to_ref_span": True,
        "prev_v2_v3a_qc_count": 9,
        "qc_note": (
            ">=85% ref span, >=70% aligned identity to 506-aa P10262 Pr65gag reference; extracts aligned "
            "Pr65gag span (observed 459-518 aa) from gPr80gag (580-586 aa) and Gag-Pro-Pol (~1,786 aa) while "
            "rejecting gag:akt oncogene chimeras, Pol/Env mishits, and Feline sarcoma virus."
        ),
    },
    {
        "antigen_id": "FIV_envelope",
        "pathogen": "FIV",
        "protein_label": "Envelope (gp120SU + gp41TM, domestic cat FIV clades)",
        "source_kind": "catalog_plus_p2v4_cache",
        "cat_virus_key": "FIV",
        "cat_protein_key": "envelope",
        "fasta_files": ["fiv_env_field.fasta"],
        "include_fcov23": None,
        "min_ref_span": 0.85,
        "min_aligned_identity": 0.65,
        "crop_variant_to_ref_span": False,
        "prev_v2_v3a_qc_count": 51,
        "qc_note": ">=85% ref span, >=65% aligned identity (excludes divergent wild-felid Puma/Lion lentiviruses at ~30% Env identity).",
    },
    {
        "antigen_id": "FIV_gag",
        "pathogen": "FIV",
        "protein_label": "Gag (p15MA + p24CA + p10NC, domestic cat FIV clades)",
        "source_kind": "catalog_plus_p2v4_cache",
        "cat_virus_key": "FIV",
        "cat_protein_key": "gag",
        "fasta_files": ["fiv_gag_field.fasta"],
        "include_fcov23": None,
        "min_ref_span": 0.85,
        "min_aligned_identity": 0.70,
        "crop_variant_to_ref_span": False,
        "prev_v2_v3a_qc_count": 52,
        "qc_note": ">=85% ref span, >=70% aligned identity (excludes divergent wild-felid Puma/Lion lentiviruses at ~58% Gag identity).",
    },
    {
        "antigen_id": "FCV_capsid",
        "pathogen": "FCV",
        "protein_label": "Major Capsid Precursor VP1",
        "source_kind": "catalog_plus_p2v4_cache",
        "cat_virus_key": "FCV",
        "cat_protein_key": "capsid",
        "fasta_files": ["fcv_vp1_field.fasta"],
        "include_fcov23": None,
        "min_ref_span": 0.85,
        "min_aligned_identity": 0.70,
        "crop_variant_to_ref_span": False,
        "prev_v2_v3a_qc_count": 54,
        "qc_note": ">=85% ref span, >=70% aligned identity.",
    },
    {
        "antigen_id": "FHV1_gB",
        "pathogen": "FHV-1",
        "protein_label": "Glycoprotein B (UL27)",
        "source_kind": "fhv_fpv_cache",
        "cache_key": "FHV1_gB",
        "min_ref_span": 0.85,
        "min_aligned_identity": 0.70,
        "crop_variant_to_ref_span": False,
        "prev_v2_v3a_qc_count": 65,
        "qc_note": ">=85% ref span, >=70% aligned identity.",
    },
    {
        "antigen_id": "FHV1_gD",
        "pathogen": "FHV-1",
        "protein_label": "Glycoprotein D (US6)",
        "source_kind": "fhv_fpv_cache",
        "cache_key": "FHV1_gD",
        "min_ref_span": 0.85,
        "min_aligned_identity": 0.70,
        "crop_variant_to_ref_span": False,
        "prev_v2_v3a_qc_count": 64,
        "qc_note": ">=85% ref span, >=70% aligned identity (1 misannotated gI record XCO51810.1 excluded; includes records labeled partial that span >=85% of reference).",
    },
    {
        "antigen_id": "FHV1_gC",
        "pathogen": "FHV-1",
        "protein_label": "Glycoprotein C (UL44)",
        "source_kind": "fhv_fpv_cache",
        "cache_key": "FHV1_gC",
        "min_ref_span": 0.85,
        "min_aligned_identity": 0.70,
        "crop_variant_to_ref_span": False,
        "prev_v2_v3a_qc_count": 65,
        "qc_note": ">=85% ref span, >=70% aligned identity.",
    },
    {
        "antigen_id": "FPV_VP2",
        "pathogen": "FPV",
        "protein_label": "Capsid Protein VP2",
        "source_kind": "fhv_fpv_cache",
        "cache_key": "FPV_VP2",
        "min_ref_span": 0.85,
        "min_aligned_identity": 0.70,
        "crop_variant_to_ref_span": False,
        "prev_v2_v3a_qc_count": 65,
        "qc_note": ">=85% ref span, >=70% aligned identity.",
    },
    {
        "antigen_id": "FPV_NS1",
        "pathogen": "FPV",
        "protein_label": "Nonstructural Protein NS1",
        "source_kind": "fhv_fpv_cache",
        "cache_key": "FPV_NS1",
        "min_ref_span": 0.85,
        "min_aligned_identity": 0.70,
        "crop_variant_to_ref_span": False,
        "prev_v2_v3a_qc_count": 63,
        "qc_note": ">=85% ref span, >=70% aligned identity.",
    },
]


def write_lf_text(path: Path, text: str) -> None:
    """Write UTF-8 text with deterministic LF line endings and single trailing newline."""
    norm = text.replace("\r\n", "\n").replace("\r", "\n")
    if not norm.endswith("\n"):
        norm += "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(norm)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def make_qc_aligner() -> Align.PairwiseAligner:
    """Semi-global BLOSUM62 protein aligner with free terminal overhangs."""
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    aligner.end_insertion_score = 0.0
    aligner.end_deletion_score = 0.0
    return aligner


def shannon_entropy_bits(residues: list[str]) -> float:
    clean = [r for r in residues if r in STANDARD_AAS]
    n = len(clean)
    if n <= 1:
        return 0.0
    counts = collections.Counter(clean)
    h = 0.0
    for c in counts.values():
        p = c / n
        if p > 0.0:
            h -= p * math.log2(p)
    return round(h, 6)


def align_and_project(
    aligner: Align.PairwiseAligner,
    ref_seq: str,
    query_seq: str,
) -> tuple[float, float, str, int, int, str, list[int]]:
    """
    Align query_seq to ref_seq while preserving exact 1-to-1 residue indexing
    for IUPAC ambiguity letters (e.g. 'J', 'B', 'Z', 'X') by mapping any
    non-standard alphabetic amino-acid code to 'X' in-place rather than deleting it.

    Returns:
        ref_cov: aligned columns / len(ref_seq)
        aligned_identity: exact matches / aligned columns
        raw_alpha: uppercase alphabetic sequence preserving original ambiguity letters
        q_min: start index in raw_alpha of aligned reference span
        q_max: end index (exclusive) in raw_alpha of aligned reference span
        projected_ref_str: length-len(ref_seq) projection ('-' at reference deletions)
        query_to_ref_pos0: list of length len(raw_alpha) mapping each residue index
                           to 0-based ref index (-1 if query insertion / unaligned overhang)
    """
    raw_alpha = "".join(c for c in query_seq.strip().upper() if c.isalpha())
    clean_q = "".join((c if c in STANDARD_AAS else "X") for c in raw_alpha)
    ref_len = len(ref_seq)
    if not clean_q:
        return 0.0, 0.0, "", 0, 0, "-" * ref_len, []

    if clean_q == ref_seq:
        return 1.0, 1.0, raw_alpha, 0, ref_len, raw_alpha, list(range(ref_len))

    if len(clean_q) == ref_len:
        matches = sum(1 for a, b in zip(ref_seq, clean_q) if a == b)
        if (ref_len - matches) / ref_len <= 0.12:
            return 1.0, matches / ref_len, raw_alpha, 0, ref_len, raw_alpha, list(range(ref_len))

    aln = aligner.align(ref_seq, clean_q)[0]
    m = 0
    cols = 0
    q_min = len(clean_q)
    q_max = 0
    proj = ["-"] * ref_len
    q2r = [-1] * len(clean_q)
    for (r0, r1), (q0, q1) in zip(*aln.aligned):
        span = int(r1 - r0)
        cols += span
        q_min = min(q_min, int(q0))
        q_max = max(q_max, int(q1))
        for k in range(span):
            ri = int(r0) + k
            qi = int(q0) + k
            ch = clean_q[qi]
            proj[ri] = raw_alpha[qi]
            q2r[qi] = ri
            if ref_seq[ri] == ch:
                m += 1

    if q_max <= q_min:
        q_min, q_max = 0, 0
    return cols / ref_len, m / max(cols, 1), raw_alpha, q_min, q_max, "".join(proj), q2r


def max_distinct_locus_disjoint_hits(
    seq: str,
    locus_groups: list[tuple[Any, list[str]]],
) -> int:
    """
    Exact distinct-locus, non-overlapping (>=9 aa separated) hit counter.

    Each element of `locus_groups` is `(locus_id, peptides_at_locus)`:
      - At most ONE 9-mer occurrence `[idx, idx + 9)` in `seq` may be credited per
        `locus_id` (preventing both single-peptide tandem repeats in `seq` and
        same-locus allelic toggle pairs from ever counting as >=2 hits).
      - All credited occurrence intervals across distinct loci must be pairwise
        non-overlapping (`|idx_a - idx_b| >= 9`).
    """
    active_group_intervals: list[list[int]] = []
    seen_loci: set[Any] = set()
    for locus_id, peps in locus_groups:
        if locus_id in seen_loci:
            continue
        seen_loci.add(locus_id)
        starts: set[int] = set()
        for p in set(peps):
            if len(p) != 9:
                continue
            st = 0
            while True:
                ix = seq.find(p, st)
                if ix == -1:
                    break
                starts.add(ix)
                st = ix + 1
        if starts:
            active_group_intervals.append(sorted(starts))

    k = len(active_group_intervals)
    if k <= 1:
        return k

    # Sort locus groups by fewest occurrences first for fast branch-and-bound pruning
    active_group_intervals.sort(key=len)
    best = 0

    def dfs(g_idx: int, chosen_starts: list[int]) -> None:
        nonlocal best
        cur = len(chosen_starts)
        if cur > best:
            best = cur
        if g_idx == k or cur + (k - g_idx) <= best:
            return
        # Try choosing one non-overlapping occurrence from group g_idx
        for s0 in active_group_intervals[g_idx]:
            if all(abs(s0 - cs) >= 9 for cs in chosen_starts):
                chosen_starts.append(s0)
                dfs(g_idx + 1, chosen_starts)
                chosen_starts.pop()
                if best == k:
                    return
        # Or skip group g_idx
        if cur + (k - g_idx - 1) > best:
            dfs(g_idx + 1, chosen_starts)

    dfs(0, [])
    return best


def peptide_physicochemical_annotations(pep: str) -> dict[str, Any]:
    """Descriptive physicochemical properties of a 9-mer peptide (non-prescriptive)."""
    cys_n = pep.count("C")
    nterm_q = pep[0] == "Q"
    has_dp = "DP" in pep
    gravy = round(sum(KYTE_DOOLITTLE[ch] for ch in pep) / len(pep), 4)
    net_charge_ph7 = round(
        pep.count("K") + pep.count("R") + 0.1 * pep.count("H") - pep.count("D") - pep.count("E"),
        2,
    )
    return {
        "free_cys_count": cys_n,
        "nterm_gln": nterm_q,
        "contains_asp_pro": has_dp,
        "gravy_kyte_doolittle": gravy,
        "net_charge_ph7_est": net_charge_ph7,
    }


def load_holmes2013_summary(flapop_doc: dict[str, Any]) -> dict[str, Any]:
    """Recompute exact Holmes et al. 2013 (n=12) carrier accounting directly from stored genotypes."""
    cats = flapop_doc["polygenic_diploid_carrier_vs_unweighted_allele_coverage"]["per_cat_evaluations"]

    covered_ids: list[str] = []
    uncovered_ids: list[str] = []
    per_motif_carriers: dict[str, list[str]] = {m: [] for m in SOLVED_ALLELE_ORDER}
    per_cat_rows: list[dict[str, Any]] = []

    for cat in cats:
        cid = cat["cat_id"]
        cat_alleles: set[str] = set()
        for loc_list in cat["genotype"].values():
            cat_alleles.update(loc_list)
        matched_motifs: list[str] = []
        matched_alleles_union: set[str] = set()
        for m in SOLVED_ALLELE_ORDER:
            hit = cat_alleles & CRYSTAL_GROOVE_EQUIVALENTS[m]
            if hit:
                matched_motifs.append(m)
                per_motif_carriers[m].append(cid)
                matched_alleles_union |= hit
        if matched_motifs:
            covered_ids.append(cid)
        else:
            uncovered_ids.append(cid)
        per_cat_rows.append({
            "cat_id": cid,
            "breed_group": cat["breed_group"],
            "covered_by_3_crystal_grooves": bool(matched_motifs),
            "matched_crystal_motifs": matched_motifs,
            "matched_cat_alleles": sorted(matched_alleles_union),
        })

    n = len(cats)
    k = len(covered_ids)
    lo, hi = wilson_95ci(k, n)
    return {
        "cohort": "Holmes et al. 2013 (Immunogenetics 65:675-689, PMC3777221)",
        "typed_cats_n": n,
        "covered_cats_n": k,
        "uncovered_cats_n": n - k,
        "observed_carrier_fraction": round(k / n, 4),
        "wilson_95ci": [lo, hi],
        "covered_cat_ids": covered_ids,
        "uncovered_cat_ids": uncovered_ids,
        "per_crystal_motif_carrier_cat_ids": per_motif_carriers,
        "per_cat_evaluations": per_cat_rows,
        "evidence_limitation": (
            "Observed diploid genotype-carrier coverage in a small n=12 typed cohort; "
            "0/12 cats in Holmes 2013 carry FLAI-E*01801 and 0 solved crystal structures exist "
            "for the FLAI-H locus. Does not establish vaccine efficacy or population-wide protection."
        ),
    }


def load_iedb_index(iedb_doc: dict[str, Any]) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Summarize IEDB feline T-cell dataset with exact length range and MHC-annotation audit."""
    peps = iedb_doc["peptides"]
    pos_peps = [r for r in peps if r.get("has_cat_positive_excluding_mouse_h2")]
    pos_9mers = [r for r in pos_peps if len(r["peptide"]) == 9]
    pos_empty_mhc = [r for r in pos_peps if not r.get("mhc_annotations")]
    pos_lengths = [len(r["peptide"]) for r in pos_peps]
    min_len = min(pos_lengths) if pos_lengths else 0
    max_len = max(pos_lengths) if pos_lengths else 0

    summary = {
        "source_file": "data/iedb-feline-tcell-peptides.json",
        "total_raw_iedb_records": int(iedb_doc["metadata"]["total_raw_iedb_records"]),
        "unique_clean_peptides": len(peps),
        "positive_peptides_excluding_mouse_h2": len(pos_peps),
        "positive_peptides_of_length_9aa": len(pos_9mers),
        "positive_peptide_min_length_aa": min_len,
        "positive_peptide_max_length_aa": max_len,
        "positive_peptides_with_empty_mhc_annotations": len(pos_empty_mhc),
        "positive_peptides_with_nonempty_mhc_annotations": len(pos_peps) - len(pos_empty_mhc),
        "evidence_label": (
            f"9-mer substring contained within a longer assayed feline T-cell peptide region "
            f"({min_len}-{max_len} aa across positive records; 0/{len(pos_peps)} positive peptides are 9-mers; "
            f"{len(pos_empty_mhc)}/{len(pos_peps)} lack MHC allele annotations — "
            f"NOT experimentally confirmed 9-mer MHC-I binding)."
        ),
    }
    return summary, pos_peps


def parse_fcov23_paired_genomes(gb_path: Path) -> list[dict[str, str]]:
    """Parse all 20 clinical FCoV-23 Cyprus GenBank records with paired Spike and Nucleocapsid CDS translations."""
    paired: list[dict[str, str]] = []
    for rec in SeqIO.parse(str(gb_path), "genbank"):
        acc_base = rec.id.split(".")[0]
        s_seq = ""
        n_seq = ""
        for feat in rec.features:
            if feat.type != "CDS":
                continue
            prod = feat.qualifiers.get("product", [""])[0].lower()
            tr = feat.qualifiers.get("translation", [""])[0].strip().upper()
            if "spike" in prod and tr and not s_seq:
                s_seq = "".join(c for c in tr if c.isalpha())
            elif "nucleocapsid" in prod and tr and not n_seq:
                n_seq = "".join(c for c in tr if c.isalpha())
        paired.append({
            "genome_accession": rec.id,
            "accession_base": acc_base,
            "description": rec.description,
            "spike_seq": s_seq,
            "nucleocapsid_seq": n_seq,
        })
    return paired


def build_antigen_cohort_and_candidates(
    spec: dict[str, Any],
    aligner: Align.PairwiseAligner,
    cat_doc: dict[str, Any],
    fcov23_genomes: list[dict[str, str]],
    fhv_fpv_raw: dict[str, Any],
    iedb_pos_peptides: list[dict[str, Any]],
) -> dict[str, Any]:
    """
    QC-filter sequences for one antigen, deduplicate unique variants, and extract
    empirically FLA-motif-matched candidate 9-mers with BOTH raw substring membership
    and aligned reference coordinate diagnostics.
    """
    aid = spec["antigen_id"]
    min_cov = float(spec["min_ref_span"])
    min_pid = float(spec["min_aligned_identity"])
    crop_to_ref = bool(spec["crop_variant_to_ref_span"])

    raw_inputs: list[tuple[str, str, str, bool]] = []
    if spec["source_kind"] == "catalog_plus_p2v4_cache":
        entries = cat_doc["viruses"][spec["cat_virus_key"]]["proteins"][spec["cat_protein_key"]]["entries"]
        ref_acc = entries[0]["accession"]
        ref_seq = "".join(c for c in entries[0]["sequence"].strip().upper() if c.isalpha())
        for e in entries:
            org = (e.get("organism") or "").lower()
            raw_inputs.append((
                e["accession"].split(".")[0],
                f"{e['accession']} {e.get('title', '')}",
                e["sequence"].strip().upper(),
                "sarcoma" in org,
            ))
        if spec.get("include_fcov23") == "spike":
            for g in fcov23_genomes:
                if g["spike_seq"]:
                    raw_inputs.append((g["accession_base"], f"FCoV-23 {g['genome_accession']} spike", g["spike_seq"], False))
        elif spec.get("include_fcov23") == "nucleocapsid":
            for g in fcov23_genomes:
                if g["nucleocapsid_seq"]:
                    raw_inputs.append((g["accession_base"], f"FCoV-23 {g['genome_accession']} nucleocapsid", g["nucleocapsid_seq"], False))
        for fn in spec["fasta_files"]:
            for rec in SeqIO.parse(str(CACHE_P2_V4 / fn), "fasta"):
                ab = rec.id.split("|")[-2].split(".")[0] if "|" in rec.id else rec.id.split(".")[0]
                raw_inputs.append((
                    ab,
                    rec.description,
                    str(rec.seq).strip().upper(),
                    "sarcoma" in rec.description.lower(),
                ))
    else:
        tdata = fhv_fpv_raw[spec["cache_key"]]
        recs = tdata["records"] if isinstance(tdata, dict) and "records" in tdata else tdata
        ref_acc = recs[0]["accession"]
        ref_seq = "".join(c for c in recs[0]["sequence"].strip().upper() if c.isalpha())
        for idx, r in enumerate(recs):
            ab = f"{r['accession'].split('.')[0]}__row{idx}" if not r.get("accession") else r["accession"].split(".")[0]
            raw_inputs.append((ab, r.get("header", r["accession"]), r["sequence"].strip().upper(), False))

    ref_len = len(ref_seq)
    seen_acc: set[str] = set()
    qc_records: list[dict[str, Any]] = []
    rejected_count = 0

    for ab, desc, raw_sq, is_sarcoma in raw_inputs:
        if is_sarcoma:
            rejected_count += 1
            continue
        if spec["source_kind"] == "catalog_plus_p2v4_cache":
            if ab in seen_acc:
                continue
            seen_acc.add(ab)
        cov, pid, raw_alpha, q_min, q_max, proj_str, q2r = align_and_project(aligner, ref_seq, raw_sq)
        if cov >= min_cov and pid >= min_pid:
            if crop_to_ref:
                variant_sq = raw_alpha[q_min:q_max]
                var_q2r = q2r[q_min:q_max]
            else:
                variant_sq = raw_alpha
                var_q2r = q2r
            if len(var_q2r) != len(variant_sq):
                raise RuntimeError(f"Coordinate map length mismatch on {aid} {ab}: {len(var_q2r)} != {len(variant_sq)}")
            qc_records.append({
                "accession_base": ab,
                "header": desc,
                "raw_seq": raw_alpha,
                "variant_seq": variant_sq,
                "projected_ref_str": proj_str,
                "var_q2r": var_q2r,
                "ref_cov": cov,
                "aligned_identity": pid,
            })
        else:
            rejected_count += 1

    # Deduplicate by variant_seq
    variant_groups: dict[str, dict[str, Any]] = {}
    for r in qc_records:
        vsq = r["variant_seq"]
        if vsq not in variant_groups:
            variant_groups[vsq] = {
                "variant_seq": vsq,
                "projected_ref_str": r["projected_ref_str"],
                "var_q2r": r["var_q2r"],
                "accession_count": 1,
                "sample_accession": r["accession_base"],
            }
        else:
            variant_groups[vsq]["accession_count"] += 1

    unique_variants = list(variant_groups.values())
    n_raw = len(qc_records)
    n_uniq = len(unique_variants)
    var_lengths = [len(v["variant_seq"]) for v in unique_variants]

    col_entropy_uniq = [
        shannon_entropy_bits([v["projected_ref_str"][i] for v in unique_variants])
        for i in range(ref_len)
    ]
    mean_protein_entropy_uniq = round(sum(col_entropy_uniq) / ref_len, 4)

    # Enumerate candidate 9-mers across unique variants
    pep_ref_votes: dict[str, collections.Counter[int]] = collections.defaultdict(collections.Counter)
    pep_intact_aligned_occ: collections.Counter[str] = collections.Counter()
    pep_fallback_vote_occ: collections.Counter[str] = collections.Counter()
    pep_unmapped_occ: collections.Counter[str] = collections.Counter()
    pep_total_occ: collections.Counter[str] = collections.Counter()
    pep_variant_hits: dict[str, list[int]] = collections.defaultdict(list)
    pep_variant_pos0: dict[tuple[str, int], list[int]] = {}

    for v_idx, v in enumerate(unique_variants):
        vsq = v["variant_seq"]
        vq2r = v["var_q2r"]
        seen_in_var: dict[str, list[int]] = collections.defaultdict(list)
        for i in range(max(0, len(vsq) - 8)):
            pep = vsq[i:i + 9]
            if not match_empirical_fla_motifs(pep):
                continue
            seen_in_var[pep].append(i)
            pep_total_occ[pep] += 1
            r_start = vq2r[i]
            r_end = vq2r[i + 8]
            if r_start >= 0 and r_end == r_start + 8:
                pep_ref_votes[pep][r_start + 1] += 1
                pep_intact_aligned_occ[pep] += 1
            elif r_start >= 0:
                pep_ref_votes[pep][r_start + 1] += 1
            else:
                mapped_fb = False
                for k in range(1, 9):
                    if vq2r[i + k] >= k:
                        pep_ref_votes[pep][vq2r[i + k] - k + 1] += 1
                        pep_fallback_vote_occ[pep] += 1
                        mapped_fb = True
                        break
                if not mapped_fb:
                    pep_unmapped_occ[pep] += 1
        for pep, pos_list in seen_in_var.items():
            pep_variant_hits[pep].append(v_idx)
            pep_variant_pos0[(pep, v_idx)] = pos_list

    min_var_hits = 1 if n_uniq <= 5 else max(2, math.ceil(0.10 * n_uniq))

    fcov23_seqs: list[str] = []
    if spec.get("include_fcov23") == "spike":
        fcov23_seqs = [g["spike_seq"] for g in fcov23_genomes if g["spike_seq"]]
    elif spec.get("include_fcov23") == "nucleocapsid":
        fcov23_seqs = [g["nucleocapsid_seq"] for g in fcov23_genomes if g["nucleocapsid_seq"]]

    candidates: list[dict[str, Any]] = []
    for pep, v_indices in pep_variant_hits.items():
        if len(v_indices) < min_var_hits:
            continue
        if not pep_ref_votes[pep]:
            continue
        ref_pos_1based, top_vote_count = sorted(
            pep_ref_votes[pep].items(),
            key=lambda kv: (-kv[1], kv[0]),
        )[0]
        if ref_pos_1based < 1 or ref_pos_1based > ref_len - 8:
            ref_pos_1based = max(1, min(ref_len - 8, ref_pos_1based))

        motifs = match_empirical_fla_motifs(pep)
        raw_hits = sum(1 for r in qc_records if pep in r["raw_seq"])
        var_span_acc_hits = sum(unique_variants[vi]["accession_count"] for vi in v_indices)
        tot_occ = max(1, pep_total_occ[pep])

        win_h = round(
            sum(col_entropy_uniq[ref_pos_1based - 1:ref_pos_1based + 8]) / 9.0,
            5,
        )

        iedb_matches = []
        for ir in iedb_pos_peptides:
            if pep in ir["peptide"]:
                iedb_matches.append({
                    "assayed_peptide": ir["peptide"],
                    "assayed_length_aa": len(ir["peptide"]),
                    "pmids": ir.get("pmids", []),
                    "mhc_annotations": ir.get("mhc_annotations", []),
                })

        fcov23_hit_n = sum(1 for sq in fcov23_seqs if pep in sq) if fcov23_seqs else None
        phys = peptide_physicochemical_annotations(pep)

        candidates.append({
            "peptide": pep,
            "antigen_id": aid,
            "pathogen": spec["pathogen"],
            "ref_accession": ref_acc,
            "ref_pos_1based": int(ref_pos_1based),
            "ref_pos_majority_vote_fraction": round(top_vote_count / tot_occ, 4),
            "intact_ungapped_ref_alignment_fraction": round(pep_intact_aligned_occ[pep] / tot_occ, 4),
            "fallback_vote_occurrences_n": int(pep_fallback_vote_occ[pep]),
            "unmapped_occurrences_n": int(pep_unmapped_occ[pep]),
            "matched_crystal_motifs": motifs,
            "unique_variants_matching": len(v_indices),
            "unique_variants_total": n_uniq,
            "unique_variant_conservation": round(len(v_indices) / n_uniq, 4),
            "raw_accessions_matching": raw_hits,
            "variant_span_accessions_matching": var_span_acc_hits,
            "raw_accessions_total": n_raw,
            "raw_accession_conservation": round(raw_hits / n_raw, 4),
            "fcov23_genomes_matching_of_20": fcov23_hit_n,
            "window_shannon_entropy_bits": win_h,
            "iedb_assayed_region_containment": iedb_matches,
            "physicochemical": phys,
            "_variant_indices": v_indices,
        })

    candidates.sort(
        key=lambda c: (
            -c["unique_variants_matching"],
            -c["raw_accessions_matching"],
            c["window_shannon_entropy_bits"],
            c["ref_pos_1based"],
            c["peptide"],
        )
    )

    # Precompute pairwise <9 aa sequence-overlap conflicts across BOTH deduplicated variant_seq
    # AND every uncropped raw_seq record (covering full gPr80gag / Gag-Pro-Pol records on FeLV_gag!)
    pep_to_cidx = {c["peptide"]: idx for idx, c in enumerate(candidates)}
    raw_overlap_pairs: set[tuple[int, int]] = set()

    def sweep_seq_for_overlaps(sq: str) -> None:
        pos_cands: list[tuple[int, int]] = []
        for i in range(max(0, len(sq) - 8)):
            cidx = pep_to_cidx.get(sq[i:i + 9])
            if cidx is not None:
                pos_cands.append((i, cidx))
        n_pc = len(pos_cands)
        for a in range(n_pc):
            pa, ia = pos_cands[a]
            for b in range(a + 1, n_pc):
                pb, ib = pos_cands[b]
                if pb - pa >= 9:
                    break
                if ia != ib:
                    raw_overlap_pairs.add((min(ia, ib), max(ia, ib)))

    for uv in unique_variants:
        sweep_seq_for_overlaps(uv["variant_seq"])
    if crop_to_ref:
        for qr in qc_records:
            sweep_seq_for_overlaps(qr["raw_seq"])

    return {
        "spec": spec,
        "ref_accession": ref_acc,
        "ref_seq": ref_seq,
        "ref_length_aa": ref_len,
        "qc_passed_sequences": n_raw,
        "unique_variants": n_uniq,
        "variant_length_min_aa": min(var_lengths),
        "variant_length_max_aa": max(var_lengths),
        "rejected_records": rejected_count,
        "mean_protein_shannon_entropy_bits": mean_protein_entropy_uniq,
        "min_variant_hits_for_pool": min_var_hits,
        "candidates": candidates,
        "unique_variant_records": unique_variants,
        "qc_records": qc_records,
        "pep_variant_pos0": pep_variant_pos0,
        "raw_overlap_pairs": raw_overlap_pairs,
    }


def compute_tie_breaker_scores(
    cands: list[dict[str, Any]],
    holmes_summary: dict[str, Any],
) -> np.ndarray:
    """
    Explicit, documented Stage-3 per-peptide integer-scaled descriptive tie-breaker score
    (strictly subordinate to locked exact integer Stage-1 Z1* and Stage-2 Z2*).
    """
    scores = np.zeros(len(cands), dtype=float)
    for idx, c in enumerate(cands):
        cats_for_pep: set[str] = set()
        for m in c["matched_crystal_motifs"]:
            cats_for_pep.update(holmes_summary["per_crystal_motif_carrier_cat_ids"][m])
        holmes_frac = len(cats_for_pep) / max(1, holmes_summary["typed_cats_n"])
        fcov23_frac = (c["fcov23_genomes_matching_of_20"] / 20.0) if c["fcov23_genomes_matching_of_20"] is not None else 0.0
        iedb_flag = 1.0 if c["iedb_assayed_region_containment"] else 0.0
        raw_score = (
            10.0 * c["unique_variant_conservation"]
            + 4.0 * c["raw_accession_conservation"]
            + 3.0 * fcov23_frac
            + 2.0 * holmes_frac
            + 0.5 * len(c["matched_crystal_motifs"])
            + 0.5 * iedb_flag
            - 0.5 * c["window_shannon_entropy_bits"]
        )
        scores[idx] = float(int(round(1000.0 * raw_score)))
    return scores


def solve_lexicographic_milp_for_pathogen(
    pathogen: str,
    antigen_bundles: list[dict[str, Any]],
    budget_B: int,
    mode: str,
    cys_free_only: bool,
    holmes_summary: dict[str, Any],
    fcov23_genomes: list[dict[str, str]],
) -> dict[str, Any]:
    """
    Solve exact 3-stage sequential lexicographic HiGHS MILP for a pathogen:
      mode in {"strict_locus_disjoint", "allelic_toggle_allowed"}.
    """
    assert mode in ("strict_locus_disjoint", "allelic_toggle_allowed")

    flat_cands: list[dict[str, Any]] = []
    cand_antigen_idx: list[int] = []
    cand_local_idx: list[int] = []
    for a_idx, abun in enumerate(antigen_bundles):
        for l_idx, c in enumerate(abun["candidates"]):
            if cys_free_only and c["physicochemical"]["free_cys_count"] > 0:
                continue
            flat_cands.append(c)
            cand_antigen_idx.append(a_idx)
            cand_local_idx.append(l_idx)

    n_antigens = len(antigen_bundles)
    n_peps = len(flat_cands)

    var_counts = [abun["unique_variants"] for abun in antigen_bundles]
    lcm_vars = 1
    for vc in var_counts:
        lcm_vars = math.lcm(lcm_vars, vc)
    antigen_int_weights = [lcm_vars // vc for vc in var_counts]
    total_int_denom = lcm_vars * n_antigens

    var_offsets: list[int] = []
    cur = 0
    for vc in var_counts:
        var_offsets.append(cur)
        cur += vc
    n_total_vars = cur

    if n_peps < budget_B:
        return {
            "feasible": False,
            "reason": f"Candidate pool ({n_peps}) smaller than exact budget B={budget_B}.",
        }

    loci_list: list[tuple[int, int]] = []
    locus_to_peps: dict[tuple[int, int], list[int]] = collections.defaultdict(list)
    for p_idx, c in enumerate(flat_cands):
        key = (cand_antigen_idx[p_idx], int(c["ref_pos_1based"]))
        if key not in locus_to_peps:
            loci_list.append(key)
        locus_to_peps[key].append(p_idx)

    off_x = 0
    multi_loci_indices: list[int] = []
    locus_to_u_col: dict[int, int] = {}
    hl_pairs: list[tuple[int, int, list[int]]] = []
    if mode == "strict_locus_disjoint":
        off_y1 = n_peps
        off_y2 = off_y1 + n_total_vars
        n_cols = off_y2 + n_total_vars
        off_u = -1
        off_h = -1
    else:
        off_u = n_peps
        for l_idx, key in enumerate(loci_list):
            peps_l = locus_to_peps[key]
            if len(peps_l) == 1:
                locus_to_u_col[l_idx] = off_x + peps_l[0]
            else:
                locus_to_u_col[l_idx] = off_u + len(multi_loci_indices)
                multi_loci_indices.append(l_idx)
        off_h = off_u + len(multi_loci_indices)
        var_locus_hit_cols: list[list[int]] = [[] for _ in range(n_total_vars)]
        for l_idx, key in enumerate(loci_list):
            a_idx = key[0]
            v_off = var_offsets[a_idx]
            peps_at_l = locus_to_peps[key]
            var_to_matching_at_l: dict[int, list[int]] = collections.defaultdict(list)
            for p_idx in peps_at_l:
                for vi in flat_cands[p_idx]["_variant_indices"]:
                    var_to_matching_at_l[v_off + vi].append(p_idx)
            for gs, m_peps in sorted(var_to_matching_at_l.items()):
                if len(m_peps) == 1:
                    var_locus_hit_cols[gs].append(off_x + m_peps[0])
                else:
                    h_col = off_h + len(hl_pairs)
                    hl_pairs.append((gs, l_idx, m_peps))
                    var_locus_hit_cols[gs].append(h_col)
        off_y1 = off_h + len(hl_pairs)
        off_y2 = off_y1 + n_total_vars
        n_cols = off_y2 + n_total_vars

    coo_rows: list[int] = []
    coo_cols: list[int] = []
    coo_vals: list[float] = []
    lbs: list[float] = []
    ubs: list[float] = []

    def add_row(coeffs: list[tuple[int, float]], lb: float, ub: float) -> None:
        r_idx = len(lbs)
        for col, val in coeffs:
            coo_rows.append(r_idx)
            coo_cols.append(col)
            coo_vals.append(val)
        lbs.append(lb)
        ubs.append(ub)

    # 1. Exact peptide cardinality: sum_p x_p == budget_B
    add_row([(off_x + p, 1.0) for p in range(n_peps)], float(budget_B), float(budget_B))

    # 2. All-3 empirically crystal-solved FLA groove representation (for B >= 3)
    if budget_B >= 3:
        for motif in SOLVED_ALLELE_ORDER:
            matching_p = [p for p, c in enumerate(flat_cands) if motif in c["matched_crystal_motifs"]]
            if not matching_p:
                return {
                    "feasible": False,
                    "reason": f"Zero candidate peptides match solved crystal motif {motif} (cys_free_only={cys_free_only}).",
                }
            add_row([(off_x + p, 1.0) for p in matching_p], 1.0, np.inf)

    # 3. Multi-antigen breadth constraint: >=1 peptide from EVERY antigen of pathogen whenever B >= |A_v|
    if budget_B >= n_antigens:
        for a_idx in range(n_antigens):
            peps_a = [p for p in range(n_peps) if cand_antigen_idx[p] == a_idx]
            if not peps_a:
                return {
                    "feasible": False,
                    "reason": f"Antigen {antigen_bundles[a_idx]['spec']['antigen_id']} has 0 candidates.",
                }
            add_row([(off_x + p, 1.0) for p in peps_a], 1.0, np.inf)

    # 4. Non-overlap constraints (reference coordinate windows + raw-isolate <9 aa overlap conflicts)
    if mode == "strict_locus_disjoint":
        for a_idx, abun in enumerate(antigen_bundles):
            ref_len = abun["ref_length_aa"]
            peps_a = [p for p in range(n_peps) if cand_antigen_idx[p] == a_idx]
            for t in range(1, max(2, ref_len - 7)):
                win_p = [p for p in peps_a if t <= flat_cands[p]["ref_pos_1based"] <= t + 8]
                if len(win_p) > 1:
                    add_row([(off_x + p, 1.0) for p in win_p], -np.inf, 1.0)
            local_to_global = {cand_local_idx[p]: p for p in peps_a}
            for li, lj in abun["raw_overlap_pairs"]:
                if li in local_to_global and lj in local_to_global:
                    gp, gq = local_to_global[li], local_to_global[lj]
                    if abs(flat_cands[gp]["ref_pos_1based"] - flat_cands[gq]["ref_pos_1based"]) > 8:
                        add_row([(off_x + gp, 1.0), (off_x + gq, 1.0)], -np.inf, 1.0)
    else:
        for l_idx in multi_loci_indices:
            peps_l = locus_to_peps[loci_list[l_idx]]
            u_col = locus_to_u_col[l_idx]
            add_row([(off_x + p, 1.0) for p in peps_l] + [(u_col, -2.0)], -np.inf, 0.0)
            add_row([(u_col, 1.0)] + [(off_x + p, -1.0) for p in peps_l], -np.inf, 0.0)
        for a_idx, abun in enumerate(antigen_bundles):
            ref_len = abun["ref_length_aa"]
            loci_a = [l_idx for l_idx, key in enumerate(loci_list) if key[0] == a_idx]
            for t in range(1, max(2, ref_len - 7)):
                win_l = [l_idx for l_idx in loci_a if t <= loci_list[l_idx][1] <= t + 8]
                if len(win_l) > 1:
                    add_row([(locus_to_u_col[l_idx], 1.0) for l_idx in win_l], -np.inf, 1.0)
            peps_a = [p for p in range(n_peps) if cand_antigen_idx[p] == a_idx]
            local_to_global = {cand_local_idx[p]: p for p in peps_a}
            for li, lj in abun["raw_overlap_pairs"]:
                if li in local_to_global and lj in local_to_global:
                    gp, gq = local_to_global[li], local_to_global[lj]
                    add_row([(off_x + gp, 1.0), (off_x + gq, 1.0)], -np.inf, 1.0)

    # 5. Per-variant >=1-hit (y1_s) and distinct-locus >=2-hit (y2_s) indicator constraints
    if mode == "strict_locus_disjoint":
        var_to_peps: list[list[int]] = [[] for _ in range(n_total_vars)]
        for p_idx, c in enumerate(flat_cands):
            v_off = var_offsets[cand_antigen_idx[p_idx]]
            for vi in c["_variant_indices"]:
                var_to_peps[v_off + vi].append(p_idx)
        for gs in range(n_total_vars):
            mps = var_to_peps[gs]
            add_row([(off_y1 + gs, 1.0)] + [(off_x + p, -1.0) for p in mps], -np.inf, 0.0)
            add_row([(off_y2 + gs, 2.0)] + [(off_x + p, -1.0) for p in mps], -np.inf, 0.0)
    else:
        for h_idx, (gs, l_idx, m_peps) in enumerate(hl_pairs):
            add_row([(off_h + h_idx, 1.0)] + [(off_x + p, -1.0) for p in m_peps], -np.inf, 0.0)
        for gs in range(n_total_vars):
            hit_cols = var_locus_hit_cols[gs]
            add_row([(off_y1 + gs, 1.0)] + [(col, -1.0) for col in hit_cols], -np.inf, 0.0)
            add_row([(off_y2 + gs, 2.0)] + [(col, -1.0) for col in hit_cols], -np.inf, 0.0)

    A_base = sp_sparse.coo_matrix(
        (coo_vals, (coo_rows, coo_cols)),
        shape=(len(lbs), n_cols),
        dtype=float,
    ).tocsc()
    lb_base = np.array(lbs, dtype=float)
    ub_base = np.array(ubs, dtype=float)
    # Auxiliary upper-bounded variables h_{s,l} and y1_s are relaxed to continuous [0,1];
    # at any fixed binary x, their attainable maxima are binary ({0,1}), preserving exact
    # integer lexicographic optima Z1* and Z2* (slack auxiliary components may take fractional
    # values once Z1 >= Z1* - 0.1 is locked in Stages 2/3). Binary integrality=1 is enforced
    # on x_p, multi-peptide locus indicators u_l, and y2_s.
    integrality = np.ones(n_cols, dtype=int)
    if mode == "allelic_toggle_allowed" and len(hl_pairs) > 0:
        integrality[off_h:off_h + len(hl_pairs)] = 0
    integrality[off_y1:off_y1 + n_total_vars] = 0

    n_binary_vars = int(np.sum(integrality == 1))
    n_continuous_vars = int(np.sum(integrality == 0))

    bounds = Bounds(np.zeros(n_cols), np.ones(n_cols))
    milp_opts = {"mip_rel_gap": 0.0}

    z1_vec = np.zeros(n_cols, dtype=float)
    z2_vec = np.zeros(n_cols, dtype=float)
    for a_idx, vc in enumerate(var_counts):
        w_a = float(antigen_int_weights[a_idx])
        v_off = var_offsets[a_idx]
        for vi in range(vc):
            z1_vec[off_y1 + v_off + vi] = w_a
            z2_vec[off_y2 + v_off + vi] = w_a

    # STAGE 1: Maximize exact integer Z1
    t_s1 = time.perf_counter()
    res1 = milp(
        c=-z1_vec,
        integrality=integrality,
        bounds=bounds,
        constraints=LinearConstraint(A_base, lb_base, ub_base),
        options=milp_opts,
    )
    dt_s1 = time.perf_counter() - t_s1
    if not res1.success or res1.x is None:
        return {
            "feasible": False,
            "reason": f"Stage 1 infeasible/unsolved (status={res1.status}: {res1.message}).",
        }
    z1_star = int(round(-float(res1.fun)))

    A_s2 = sp_sparse.vstack([A_base, sp_sparse.csc_matrix(z1_vec.reshape(1, -1))], format="csc")
    lb_s2 = np.append(lb_base, float(z1_star) - 0.1)
    ub_s2 = np.append(ub_base, np.inf)

    # STAGE 2: Maximize exact integer Z2 subject to locked Z1*
    t_s2 = time.perf_counter()
    res2 = milp(
        c=-z2_vec,
        integrality=integrality,
        bounds=bounds,
        constraints=LinearConstraint(A_s2, lb_s2, ub_s2),
        options=milp_opts,
    )
    dt_s2 = time.perf_counter() - t_s2
    if not res2.success or res2.x is None:
        return {
            "feasible": False,
            "reason": f"Stage 2 failed (status={res2.status}: {res2.message}).",
        }
    z2_star = int(round(-float(res2.fun)))

    A_s3 = sp_sparse.vstack([A_s2, sp_sparse.csc_matrix(z2_vec.reshape(1, -1))], format="csc")
    lb_s3 = np.append(lb_s2, float(z2_star) - 0.1)
    ub_s3 = np.append(ub_s2, np.inf)

    # STAGE 3: Maximize integer-scaled per-peptide descriptive tie-breaker score subject to locked Z1* and Z2*
    tie_scores = compute_tie_breaker_scores(flat_cands, holmes_summary)
    z3_vec = np.zeros(n_cols, dtype=float)
    z3_vec[off_x:off_x + n_peps] = tie_scores

    t_s3 = time.perf_counter()
    res3 = milp(
        c=-z3_vec,
        integrality=integrality,
        bounds=bounds,
        constraints=LinearConstraint(A_s3, lb_s3, ub_s3),
        options=milp_opts,
    )
    dt_s3 = time.perf_counter() - t_s3
    if not res3.success or res3.x is None:
        return {
            "feasible": False,
            "reason": f"Stage 3 failed (status={res3.status}: {res3.message}).",
        }

    x_sol = res3.x[off_x:off_x + n_peps]
    sel_indices = [p for p in range(n_peps) if x_sol[p] > 0.5]
    selected_peptides = [flat_cands[p]["peptide"] for p in sel_indices]

    eval_metrics = evaluate_peptide_panel_on_pathogen(
        selected_peptides=selected_peptides,
        antigen_bundles=antigen_bundles,
        holmes_summary=holmes_summary,
        fcov23_genomes=fcov23_genomes,
    )

    def stage_diag(res_obj: Any, dt: float, int_star: int | None = None) -> dict[str, Any]:
        dual = getattr(res_obj, "mip_dual_bound", None)
        gap = getattr(res_obj, "mip_gap", None)
        nodes = getattr(res_obj, "mip_node_count", None)
        out = {
            "status": int(res_obj.status),
            "message": str(res_obj.message),
            "maximization_objective_value": round(-float(res_obj.fun), 8),
            "mip_dual_bound_max": (round(-float(dual), 8) if dual is not None and np.isfinite(dual) else None),
            "mip_gap": (round(float(gap), 10) if gap is not None and np.isfinite(gap) else None),
            "mip_node_count": (int(nodes) if nodes is not None else None),
            "solve_seconds": round(dt, 4),
        }
        if int_star is not None:
            out["exact_integer_optimum"] = int_star
        return out

    selected_records = []
    for p in sel_indices:
        rec = {k: v for k, v in flat_cands[p].items() if not k.startswith("_")}
        selected_records.append(rec)
    selected_records.sort(key=lambda r: (r["antigen_id"], r["ref_pos_1based"], r["peptide"]))

    return {
        "feasible": True,
        "pathogen": pathogen,
        "mode": mode,
        "cys_free_only": cys_free_only,
        "budget_B": budget_B,
        "selected_peptide_count": len(selected_records),
        "candidate_pool_size": n_peps,
        "milp_dimensions": {
            "n_total_variables": n_cols,
            "n_binary_variables": n_binary_vars,
            "n_continuous_variables": n_continuous_vars,
            "n_stage3_linear_constraints": int(A_s3.shape[0]),
            "integer_antigen_weights": {
                antigen_bundles[i]["spec"]["antigen_id"]: antigen_int_weights[i]
                for i in range(n_antigens)
            },
            "integer_objective_denominator": total_int_denom,
        },
        "solver_diagnostics": {
            "solver": "scipy.optimize.milp (HiGHS)",
            "scipy_version": scipy.__version__,
            "options_passed": milp_opts,
            "stage1_primary_ge1hit_unique_variants": stage_diag(res1, dt_s1, int_star=z1_star),
            "stage2_secondary_ge2hit_distinct_loci": stage_diag(res2, dt_s2, int_star=z2_star),
            "stage3_tertiary_descriptive_tiebreaker": stage_diag(res3, dt_s3),
        },
        "selected_peptides": selected_records,
        "evaluation": eval_metrics,
    }


def build_antigen_locus_groups_for_panel(
    clean_peps: list[str],
    abun: dict[str, Any],
) -> list[tuple[Any, list[str]]]:
    """
    Group evaluated peptides by canonical reference locus `(antigen_id, ref_pos_1based)`
    for `max_distinct_locus_disjoint_hits`, resolving both candidate-pool peptides and
    external literature peptides (via majority-vote aligned `var_q2r` coordinates across
    unique variants) so neither same-locus allelic toggles nor repeated occurrences of a
    single peptide can ever be double-counted as >=2 distinct-locus hits.
    """
    aid = abun["spec"]["antigen_id"]
    cand_ref_map = {c["peptide"]: int(c["ref_pos_1based"]) for c in abun["candidates"]}
    grouped: dict[Any, list[str]] = collections.defaultdict(list)

    for p in dict.fromkeys(clean_peps):
        if p in cand_ref_map:
            loc_key: Any = ("ref_locus", aid, cand_ref_map[p])
        else:
            votes: collections.Counter[int] = collections.Counter()
            for uv in abun["unique_variant_records"]:
                vsq = uv["variant_seq"]
                vq2r = uv["var_q2r"]
                st = 0
                while True:
                    ix = vsq.find(p, st)
                    if ix == -1:
                        break
                    if ix < len(vq2r) and vq2r[ix] >= 0:
                        votes[vq2r[ix] + 1] += 1
                    st = ix + 1
            if votes:
                top_pos = sorted(votes.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
                loc_key = ("ref_locus", aid, int(top_pos))
            else:
                loc_key = ("unmapped_peptide", aid, p)
        grouped[loc_key].append(p)
    return list(grouped.items())


def evaluate_peptide_panel_on_pathogen(
    selected_peptides: list[str],
    antigen_bundles: list[dict[str, Any]],
    holmes_summary: dict[str, Any],
    fcov23_genomes: list[dict[str, str]],
) -> dict[str, Any]:
    """
    Independently evaluate ANY peptide panel (MILP solution, baseline, or published literature set)
    using exact distinct-locus, non-overlapping (>=9 aa separated) hit accounting.
    """
    clean_peps = [p.strip().upper() for p in selected_peptides if p.strip()]
    union_motifs: set[str] = set()
    per_motif_peps: dict[str, int] = {m: 0 for m in SOLVED_ALLELE_ORDER}
    for p in clean_peps:
        ms = match_empirical_fla_motifs(p)
        union_motifs.update(ms)
        for m in ms:
            per_motif_peps[m] += 1

    covered_cats = [
        r["cat_id"]
        for r in holmes_summary["per_cat_evaluations"]
        if set(r["matched_crystal_motifs"]) & union_motifs
    ]
    uncovered_cats = [
        r["cat_id"]
        for r in holmes_summary["per_cat_evaluations"]
        if not (set(r["matched_crystal_motifs"]) & union_motifs)
    ]
    n_cats = holmes_summary["typed_cats_n"]
    lo, hi = wilson_95ci(len(covered_cats), n_cats)

    per_antigen_eval: dict[str, Any] = {}
    antigen_locus_groups: dict[str, list[tuple[Any, list[str]]]] = {}
    eq_ge1_fracs: list[float] = []
    eq_ge2_fracs: list[float] = []
    tot_uniq_hit1 = 0
    tot_uniq_hit2 = 0
    tot_uniq_n = 0
    tot_raw_hit1 = 0
    tot_raw_hit2 = 0
    tot_raw_n = 0

    for abun in antigen_bundles:
        aid = abun["spec"]["antigen_id"]
        u_vars = abun["unique_variant_records"]
        q_recs = abun["qc_records"]
        lgroups = build_antigen_locus_groups_for_panel(clean_peps, abun)
        antigen_locus_groups[aid] = lgroups

        u_h1 = 0
        u_h2 = 0
        for uv in u_vars:
            dh = max_distinct_locus_disjoint_hits(uv["variant_seq"], lgroups)
            if dh >= 1:
                u_h1 += 1
            if dh >= 2:
                u_h2 += 1

        r_h1 = 0
        r_h2 = 0
        for qr in q_recs:
            dh = max_distinct_locus_disjoint_hits(qr["raw_seq"], lgroups)
            if dh >= 1:
                r_h1 += 1
            if dh >= 2:
                r_h2 += 1

        n_u = len(u_vars)
        n_r = len(q_recs)
        f1 = u_h1 / n_u
        f2 = u_h2 / n_u
        eq_ge1_fracs.append(f1)
        eq_ge2_fracs.append(f2)
        tot_uniq_hit1 += u_h1
        tot_uniq_hit2 += u_h2
        tot_uniq_n += n_u
        tot_raw_hit1 += r_h1
        tot_raw_hit2 += r_h2
        tot_raw_n += n_r

        peps_hitting_antigen = [
            p for p in clean_peps
            if any(p in uv["variant_seq"] for uv in u_vars)
        ]

        per_antigen_eval[aid] = {
            "peptides_matching_antigen_n": len(peps_hitting_antigen),
            "unique_variants_ge1_hit": u_h1,
            "unique_variants_ge2_disjoint_hits": u_h2,
            "unique_variants_total": n_u,
            "unique_variant_ge1_fraction": round(f1, 4),
            "unique_variant_ge2_disjoint_fraction": round(f2, 4),
            "raw_accessions_ge1_hit": r_h1,
            "raw_accessions_ge2_disjoint_hits": r_h2,
            "raw_accessions_total": n_r,
            "raw_accession_ge1_fraction": round(r_h1 / n_r, 4),
            "raw_accession_ge2_disjoint_fraction": round(r_h2 / n_r, 4),
        }

    fcov23_paired_eval = None
    if antigen_bundles and antigen_bundles[0]["spec"]["pathogen"] == "FCoV":
        s_abun = next((b for b in antigen_bundles if b["spec"]["antigen_id"] == "FCoV_spike"), None)
        n_abun = next((b for b in antigen_bundles if b["spec"]["antigen_id"] == "FCoV_nucleocapsid"), None)
        s_groups = build_antigen_locus_groups_for_panel(clean_peps, s_abun) if s_abun else []
        n_groups = build_antigen_locus_groups_for_panel(clean_peps, n_abun) if n_abun else []
        g_ge1 = 0
        g_ge2 = 0
        g_both_s_and_n = 0
        for g in fcov23_genomes:
            hs = max_distinct_locus_disjoint_hits(g["spike_seq"], s_groups) if s_groups else 0
            hn = max_distinct_locus_disjoint_hits(g["nucleocapsid_seq"], n_groups) if n_groups else 0
            if (hs + hn) >= 1:
                g_ge1 += 1
            if (hs + hn) >= 2:
                g_ge2 += 1
            if hs >= 1 and hn >= 1:
                g_both_s_and_n += 1
        fcov23_paired_eval = {
            "clinical_genomes_total": len(fcov23_genomes),
            "genomes_ge1_hit": g_ge1,
            "genomes_ge2_disjoint_hits": g_ge2,
            "genomes_hitting_both_spike_and_nucleocapsid": g_both_s_and_n,
        }

    cys_containing_n = sum(1 for p in clean_peps if "C" in p)

    per_motif_pooled_uniq_ge1: dict[str, dict[str, Any]] = {}
    for motif in SOLVED_ALLELE_ORDER:
        m_peps = [p for p in clean_peps if motif in match_empirical_fla_motifs(p)]
        m_hit = 0
        for abun in antigen_bundles:
            for uv in abun["unique_variant_records"]:
                if any(p in uv["variant_seq"] for p in m_peps):
                    m_hit += 1
        per_motif_pooled_uniq_ge1[motif] = {
            "matching_peptides_n": len(m_peps),
            "pooled_unique_variants_ge1_hit": m_hit,
            "pooled_unique_variants_total": tot_uniq_n,
            "pooled_unique_variant_ge1_fraction": round(m_hit / max(1, tot_uniq_n), 4),
        }

    return {
        "n_peptides_evaluated": len(clean_peps),
        "n_peptides_matching_crystal_motif": sum(1 for p in clean_peps if match_empirical_fla_motifs(p)),
        "crystal_motifs_represented": [m for m in SOLVED_ALLELE_ORDER if m in union_motifs],
        "peptides_per_crystal_motif": per_motif_peps,
        "per_crystal_motif_pooled_unique_variant_coverage": per_motif_pooled_uniq_ge1,
        "equal_antigen_mean_unique_variant_ge1_fraction": round(sum(eq_ge1_fracs) / max(1, len(eq_ge1_fracs)), 4),
        "equal_antigen_mean_unique_variant_ge2_disjoint_fraction": round(sum(eq_ge2_fracs) / max(1, len(eq_ge2_fracs)), 4),
        "pooled_unique_variants_ge1_hit": tot_uniq_hit1,
        "pooled_unique_variants_ge2_disjoint_hits": tot_uniq_hit2,
        "pooled_unique_variants_total": tot_uniq_n,
        "pooled_raw_accessions_ge1_hit": tot_raw_hit1,
        "pooled_raw_accessions_ge2_disjoint_hits": tot_raw_hit2,
        "pooled_raw_accessions_total": tot_raw_n,
        "cys_containing_peptides_n": cys_containing_n,
        "holmes2013_observed_carrier_coverage": {
            "covered_cats_n": len(covered_cats),
            "typed_cats_n": n_cats,
            "observed_carrier_fraction": round(len(covered_cats) / n_cats, 4),
            "wilson_95ci": [lo, hi],
            "covered_cat_ids": covered_cats,
            "uncovered_cat_ids": uncovered_cats,
        },
        "fcov23_paired_20genome_evaluation": fcov23_paired_eval,
        "per_antigen": per_antigen_eval,
    }


def build_naive_and_greedy_baselines(
    antigen_bundles: list[dict[str, Any]],
    budget_B: int,
    holmes_summary: dict[str, Any],
    fcov23_genomes: list[dict[str, str]],
) -> dict[str, Any]:
    """Compare exact sequential MILP against Mode-A naive marginal top-B and greedy set-cover baselines."""
    flat_cands: list[tuple[int, int, dict[str, Any]]] = []
    for a_idx, abun in enumerate(antigen_bundles):
        for l_idx, c in enumerate(abun["candidates"]):
            flat_cands.append((a_idx, l_idx, c))

    def compatible_with_selected(
        cand_tuple: tuple[int, int, dict[str, Any]],
        chosen: list[tuple[int, int, dict[str, Any]]],
    ) -> bool:
        a1, l1, c1 = cand_tuple
        for a2, l2, c2 in chosen:
            if a1 != a2:
                continue
            if abs(c1["ref_pos_1based"] - c2["ref_pos_1based"]) <= 8:
                return False
            pair = (min(l1, l2), max(l1, l2))
            if pair in antigen_bundles[a1]["raw_overlap_pairs"]:
                return False
        return True

    ranked_marginal = sorted(
        flat_cands,
        key=lambda t: (
            -t[2]["unique_variant_conservation"],
            -t[2]["raw_accession_conservation"],
            t[2]["window_shannon_entropy_bits"],
            t[2]["antigen_id"],
            t[2]["ref_pos_1based"],
            t[2]["peptide"],
        ),
    )
    naive_chosen: list[tuple[int, int, dict[str, Any]]] = []
    for ct in ranked_marginal:
        if len(naive_chosen) >= budget_B:
            break
        if compatible_with_selected(ct, naive_chosen):
            naive_chosen.append(ct)
    naive_peps = [t[2]["peptide"] for t in naive_chosen]

    greedy_chosen: list[tuple[int, int, dict[str, Any]]] = []
    hit_counts = [
        np.zeros(abun["unique_variants"], dtype=int)
        for abun in antigen_bundles
    ]
    for _ in range(budget_B):
        best_ct = None
        best_key = None
        for ct in ranked_marginal:
            if ct in greedy_chosen or not compatible_with_selected(ct, greedy_chosen):
                continue
            a_idx, _, c = ct
            vc = antigen_bundles[a_idx]["unique_variants"]
            cur_hc = hit_counts[a_idx]
            gain1 = sum(1 for vi in c["_variant_indices"] if cur_hc[vi] == 0) / vc
            gain2 = sum(1 for vi in c["_variant_indices"] if cur_hc[vi] == 1) / vc
            key = (
                round(gain1, 8),
                round(gain2, 8),
                round(c["unique_variant_conservation"], 6),
                -c["window_shannon_entropy_bits"],
                -c["ref_pos_1based"],
            )
            if best_key is None or key > best_key:
                best_key = key
                best_ct = ct
        if best_ct is None:
            break
        greedy_chosen.append(best_ct)
        for vi in best_ct[2]["_variant_indices"]:
            hit_counts[best_ct[0]][vi] += 1
    greedy_peps = [t[2]["peptide"] for t in greedy_chosen]

    return {
        "naive_marginal_topB": {
            "selected_peptides": naive_peps,
            "evaluation": evaluate_peptide_panel_on_pathogen(
                naive_peps, antigen_bundles, holmes_summary, fcov23_genomes
            ),
        },
        "greedy_set_cover": {
            "selected_peptides": greedy_peps,
            "evaluation": evaluate_peptide_panel_on_pathogen(
                greedy_peps, antigen_bundles, holmes_summary, fcov23_genomes
            ),
        },
    }


def evaluate_published_literature_benchmarks(
    pathogen_to_bundles: dict[str, list[dict[str, Any]]],
    holmes_summary: dict[str, Any],
    fcov23_genomes: list[dict[str, str]],
) -> list[dict[str, Any]]:
    """Benchmark published 2023-2026 ungated NetMHCpan/DLA-88 feline epitope sets with symmetric denominators."""
    fcov_spike_only = [b for b in pathogen_to_bundles["FCoV"] if b["spec"]["antigen_id"] == "FCoV_spike"]
    fcov_all = pathogen_to_bundles["FCoV"]
    fiv_all = pathogen_to_bundles["FIV"]

    buono_peps = [p for p, _ in BUONOCORE_2024_PMC10971392_FIPV_S_CTL]
    michalka_all_6 = [p for _, p, _ in MICHALKA_2026_PMC13029239_FIV_EPITOPES["ctl_9mers_via_canine_dla8803401"]]
    michalka_gag_env_4 = [
        p for prot, p, _ in MICHALKA_2026_PMC13029239_FIV_EPITOPES["ctl_9mers_via_canine_dla8803401"]
        if prot in ("Gag", "Env")
    ]

    chawla_all = list(CHAWLA_2023_PMC10773687_FIPV_S_CTL)
    chawla_e01801_matches = [
        p for p in chawla_all
        if "FLAI-E*01801" in match_empirical_fla_motifs(p)
    ]
    chawla_gated = [p for p in chawla_all if match_empirical_fla_motifs(p)]
    buono_gated = [p for p in buono_peps if match_empirical_fla_motifs(p)]
    michalka_all_6_gated = [p for p in michalka_all_6 if match_empirical_fla_motifs(p)]
    michalka_gag_env_4_gated = [p for p in michalka_gag_env_4 if match_empirical_fla_motifs(p)]

    return [
        {
            "study_id": "Chawla_2023_PMC10773687",
            "citation": "Chawla et al. 2023 (PMC10773687) — 11 FCoV Spike 9-mers predicted via canine DLA-88 surrogates in NetMHCpan 4.1 and docked into FLAI-E*01801 (5XMF)",
            "pathogen": "FCoV",
            "claimed_method": "NetMHCpan 4.1 canine DLA-88*03401/*50101/*50801 surrogate -> docked to FLAI-E*01801",
            "peptides": chawla_all,
            "crystal_motif_gated_peptides": chawla_gated,
            "claimed_flai_e01801_compatible_n": len(chawla_e01801_matches),
            "spike_only_evaluation": evaluate_peptide_panel_on_pathogen(
                chawla_all, fcov_spike_only, holmes_summary, fcov23_genomes
            ),
            "crystal_gated_spike_only_evaluation": evaluate_peptide_panel_on_pathogen(
                chawla_gated, fcov_spike_only, holmes_summary, fcov23_genomes
            ),
            "full_fcov_s_plus_n_evaluation": evaluate_peptide_panel_on_pathogen(
                chawla_all, fcov_all, holmes_summary, fcov23_genomes
            ),
            "crystal_gated_full_fcov_s_plus_n_evaluation": evaluate_peptide_panel_on_pathogen(
                chawla_gated, fcov_all, holmes_summary, fcov23_genomes
            ),
        },
        {
            "study_id": "Buonocore_2024_PMC10971392",
            "citation": "Buonocore et al. 2024 (PMC10971392) — 3 FCoV Spike 9-mers predicted via ungated NetMHCpan 4.1 FLA upload",
            "pathogen": "FCoV",
            "claimed_method": "Ungated NetMHCpan 4.1 custom FLA sequence upload",
            "peptides": buono_peps,
            "crystal_motif_gated_peptides": buono_gated,
            "spike_only_evaluation": evaluate_peptide_panel_on_pathogen(
                buono_peps, fcov_spike_only, holmes_summary, fcov23_genomes
            ),
            "crystal_gated_spike_only_evaluation": evaluate_peptide_panel_on_pathogen(
                buono_gated, fcov_spike_only, holmes_summary, fcov23_genomes
            ),
            "full_fcov_s_plus_n_evaluation": evaluate_peptide_panel_on_pathogen(
                buono_peps, fcov_all, holmes_summary, fcov23_genomes
            ),
            "crystal_gated_full_fcov_s_plus_n_evaluation": evaluate_peptide_panel_on_pathogen(
                buono_gated, fcov_all, holmes_summary, fcov23_genomes
            ),
        },
        {
            "study_id": "Michalka_2026_PMC13029239",
            "citation": "Michalka et al. 2026 (PMC13029239) — 6 FIV CTL 9-mers (2 Gag, 2 Pol, 2 Env) predicted via canine DLA-88*03401 surrogate",
            "pathogen": "FIV",
            "claimed_method": "NetMHCpan canine DLA-88*03401 surrogate (note: 2/6 peptides target Pol, outside modeled Gag+Env)",
            "peptides_all_6": michalka_all_6,
            "crystal_gated_peptides_all_6": michalka_all_6_gated,
            "peptides_gag_env_4": michalka_gag_env_4,
            "crystal_gated_peptides_gag_env_4": michalka_gag_env_4_gated,
            "fiv_gag_plus_env_evaluation_all6_ungated": evaluate_peptide_panel_on_pathogen(
                michalka_all_6, fiv_all, holmes_summary, fcov23_genomes
            ),
            "fiv_gag_plus_env_evaluation_all6_crystal_gated": evaluate_peptide_panel_on_pathogen(
                michalka_all_6_gated, fiv_all, holmes_summary, fcov23_genomes
            ),
            "fiv_gag_plus_env_evaluation_gag_env_4_ungated": evaluate_peptide_panel_on_pathogen(
                michalka_gag_env_4, fiv_all, holmes_summary, fcov23_genomes
            ),
            "fiv_gag_plus_env_evaluation_gag_env_4_crystal_gated": evaluate_peptide_panel_on_pathogen(
                michalka_gag_env_4_gated, fiv_all, holmes_summary, fcov23_genomes
            ),
        },
    ]


def build_project2_v4_dataset() -> dict[str, Any]:
    """Run full sequence QC, candidate extraction, and exact sequential MILP benchmarking."""
    t0 = time.perf_counter()
    cat_doc = json.loads(PATHOGEN_CAT_PATH.read_text(encoding="utf-8"))
    gate1_doc = json.loads(GATE1_PATH.read_text(encoding="utf-8"))
    gate2_doc = json.loads(GATE2_PATH.read_text(encoding="utf-8"))
    flapop_doc = json.loads(FLAPOP_PATH.read_text(encoding="utf-8"))
    iedb_doc = json.loads(IEDB_PATH.read_text(encoding="utf-8"))
    fhv_fpv_raw = json.loads(CACHE_FHV_FPV.read_text(encoding="utf-8"))

    holmes_summary = load_holmes2013_summary(flapop_doc)
    iedb_summary, iedb_pos_peps = load_iedb_index(iedb_doc)
    fcov23_genomes = parse_fcov23_paired_genomes(CACHE_P2_V4 / "fcov23_cyprus_PQ133176_195.gb")

    aligner = make_qc_aligner()
    antigen_bundles: list[dict[str, Any]] = []
    pathogen_to_bundles: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for spec in ANTIGEN_SPECS:
        ta = time.perf_counter()
        abun = build_antigen_cohort_and_candidates(
            spec=spec,
            aligner=aligner,
            cat_doc=cat_doc,
            fcov23_genomes=fcov23_genomes,
            fhv_fpv_raw=fhv_fpv_raw,
            iedb_pos_peptides=iedb_pos_peps,
        )
        print(
            f"[QC] {spec['antigen_id']:18s}: {abun['qc_passed_sequences']:3d} recs -> "
            f"{abun['unique_variants']:3d} uniq ({abun['variant_length_min_aa']}-{abun['variant_length_max_aa']} aa) | "
            f"{len(abun['candidates']):4d} cands ({time.perf_counter() - ta:.2f}s)",
            flush=True,
        )
        antigen_bundles.append(abun)
        pathogen_to_bundles[spec["pathogen"]].append(abun)

    distinct_acc_bases = {
        qr["accession_base"]
        for abun in antigen_bundles
        for qr in abun["qc_records"]
    }

    antigen_cohort_rows = []
    n_cands_lt_100_ungapped = 0
    n_cands_with_fallback_vote = 0
    n_cands_with_unmapped_occ = 0
    n_cands_iedb_gt20aa = 0
    for abun in antigen_bundles:
        sp = abun["spec"]
        for c in abun["candidates"]:
            if c["intact_ungapped_ref_alignment_fraction"] < 1.0:
                n_cands_lt_100_ungapped += 1
            if c["fallback_vote_occurrences_n"] > 0:
                n_cands_with_fallback_vote += 1
            if c["unmapped_occurrences_n"] > 0:
                n_cands_with_unmapped_occ += 1
            if any(m["assayed_length_aa"] > 20 for m in c["iedb_assayed_region_containment"]):
                n_cands_iedb_gt20aa += 1
        antigen_cohort_rows.append({
            "antigen_id": sp["antigen_id"],
            "pathogen": sp["pathogen"],
            "protein_label": sp["protein_label"],
            "ref_accession": abun["ref_accession"],
            "ref_length_aa": abun["ref_length_aa"],
            "prev_v2_v3a_qc_sequences": sp["prev_v2_v3a_qc_count"],
            "v4_qc_passed_sequences": abun["qc_passed_sequences"],
            "v4_unique_variants": abun["unique_variants"],
            "variant_length_min_aa": abun["variant_length_min_aa"],
            "variant_length_max_aa": abun["variant_length_max_aa"],
            "rejected_contaminants_wild_or_partials": abun["rejected_records"],
            "mean_protein_shannon_entropy_bits": abun["mean_protein_shannon_entropy_bits"],
            "min_variant_hits_for_pool": abun["min_variant_hits_for_pool"],
            "empirical_fla_candidate_9mers": len(abun["candidates"]),
            "qc_criteria_note": sp["qc_note"],
        })

    tot_prev_qc = sum(r["prev_v2_v3a_qc_sequences"] for r in antigen_cohort_rows)
    tot_qc = sum(r["v4_qc_passed_sequences"] for r in antigen_cohort_rows)
    tot_uniq = sum(r["v4_unique_variants"] for r in antigen_cohort_rows)
    tot_cands = sum(r["empirical_fla_candidate_9mers"] for r in antigen_cohort_rows)

    per_pathogen_results: dict[str, Any] = {}
    for pathogen in PATHOGEN_ORDER:
        tp = time.perf_counter()
        bundles = pathogen_to_bundles[pathogen]
        by_budget: dict[str, Any] = {}
        for B in BUDGETS:
            mode_a = solve_lexicographic_milp_for_pathogen(
                pathogen=pathogen,
                antigen_bundles=bundles,
                budget_B=B,
                mode="strict_locus_disjoint",
                cys_free_only=False,
                holmes_summary=holmes_summary,
                fcov23_genomes=fcov23_genomes,
            )
            mode_b = solve_lexicographic_milp_for_pathogen(
                pathogen=pathogen,
                antigen_bundles=bundles,
                budget_B=B,
                mode="allelic_toggle_allowed",
                cys_free_only=False,
                holmes_summary=holmes_summary,
                fcov23_genomes=fcov23_genomes,
            )
            mode_a_cysfree = solve_lexicographic_milp_for_pathogen(
                pathogen=pathogen,
                antigen_bundles=bundles,
                budget_B=B,
                mode="strict_locus_disjoint",
                cys_free_only=True,
                holmes_summary=holmes_summary,
                fcov23_genomes=fcov23_genomes,
            )
            baselines = build_naive_and_greedy_baselines(
                antigen_bundles=bundles,
                budget_B=B,
                holmes_summary=holmes_summary,
                fcov23_genomes=fcov23_genomes,
            )
            by_budget[f"B{B}"] = {
                "budget_B": B,
                "mode_a_strict_locus_disjoint": mode_a,
                "mode_b_allelic_toggle_allowed": mode_b,
                "mode_a_cys_free_sensitivity": mode_a_cysfree,
                "baselines_strict_locus_disjoint": baselines,
            }
        per_pathogen_results[pathogen] = {
            "pathogen": pathogen,
            "antigens": [b["spec"]["antigen_id"] for b in bundles],
            "total_qc_passed_sequences": sum(b["qc_passed_sequences"] for b in bundles),
            "total_unique_variants": sum(b["unique_variants"] for b in bundles),
            "designs_by_budget": by_budget,
        }
        print(f"[MILP] {pathogen:6s} solved (B=3,6,9 x 3 arms) in {time.perf_counter() - tp:.2f}s", flush=True)

    def assemble_pan6_panel(budget_per_pathogen: int, mode_key: str) -> dict[str, Any]:
        all_peps: list[dict[str, Any]] = []
        per_path_summary: list[dict[str, Any]] = []
        all_12_ant_ge1: list[float] = []
        all_12_ant_ge2: list[float] = []
        per_groove_pooled_hits: dict[str, int] = {m: 0 for m in SOLVED_ALLELE_ORDER}

        for pathogen in PATHOGEN_ORDER:
            sol = per_pathogen_results[pathogen]["designs_by_budget"][f"B{budget_per_pathogen}"][mode_key]
            assert sol["feasible"], f"Infeasible {pathogen} B={budget_per_pathogen} {mode_key}: {sol}"
            all_peps.extend(sol["selected_peptides"])
            ev = sol["evaluation"]
            for pa in ev["per_antigen"].values():
                all_12_ant_ge1.append(pa["unique_variant_ge1_fraction"])
                all_12_ant_ge2.append(pa["unique_variant_ge2_disjoint_fraction"])
            for m in SOLVED_ALLELE_ORDER:
                per_groove_pooled_hits[m] += ev["per_crystal_motif_pooled_unique_variant_coverage"][m]["pooled_unique_variants_ge1_hit"]
            per_path_summary.append({
                "pathogen": pathogen,
                "budget_B": budget_per_pathogen,
                "selected_peptide_count": sol["selected_peptide_count"],
                "equal_antigen_mean_unique_variant_ge1_fraction": ev["equal_antigen_mean_unique_variant_ge1_fraction"],
                "equal_antigen_mean_unique_variant_ge2_disjoint_fraction": ev["equal_antigen_mean_unique_variant_ge2_disjoint_fraction"],
                "pooled_unique_variants_ge1_hit": ev["pooled_unique_variants_ge1_hit"],
                "pooled_unique_variants_ge2_disjoint_hits": ev["pooled_unique_variants_ge2_disjoint_hits"],
                "pooled_unique_variants_total": ev["pooled_unique_variants_total"],
                "pooled_raw_accessions_ge1_hit": ev["pooled_raw_accessions_ge1_hit"],
                "pooled_raw_accessions_ge2_disjoint_hits": ev["pooled_raw_accessions_ge2_disjoint_hits"],
                "pooled_raw_accessions_total": ev["pooled_raw_accessions_total"],
                "crystal_motifs_represented": ev["crystal_motifs_represented"],
                "holmes2013_covered_cats_of_12": ev["holmes2013_observed_carrier_coverage"]["covered_cats_n"],
            })

        pooled_u_tot = sum(r["pooled_unique_variants_total"] for r in per_path_summary)
        pooled_u_ge1 = sum(r["pooled_unique_variants_ge1_hit"] for r in per_path_summary)
        pooled_u_ge2 = sum(r["pooled_unique_variants_ge2_disjoint_hits"] for r in per_path_summary)
        mean_eq_path_ge1 = round(
            sum(r["equal_antigen_mean_unique_variant_ge1_fraction"] for r in per_path_summary) / len(per_path_summary),
            4,
        )
        mean_eq_path_ge2 = round(
            sum(r["equal_antigen_mean_unique_variant_ge2_disjoint_fraction"] for r in per_path_summary) / len(per_path_summary),
            4,
        )
        mean_12ant_ge1 = round(sum(all_12_ant_ge1) / len(all_12_ant_ge1), 4)
        mean_12ant_ge2 = round(sum(all_12_ant_ge2) / len(all_12_ant_ge2), 4)

        per_groove_summary = {}
        for m in SOLVED_ALLELE_ORDER:
            per_groove_summary[m] = {
                "holmes2013_carrier_cats_n": len(holmes_summary["per_crystal_motif_carrier_cat_ids"][m]),
                "holmes2013_carrier_cat_ids": holmes_summary["per_crystal_motif_carrier_cat_ids"][m],
                "pooled_unique_variants_ge1_hit": per_groove_pooled_hits[m],
                "pooled_unique_variants_total": pooled_u_tot,
                "pooled_unique_variant_ge1_fraction": round(per_groove_pooled_hits[m] / max(1, pooled_u_tot), 4),
            }

        return {
            "panel_id": f"pan6_B{budget_per_pathogen}_{mode_key}",
            "budget_per_pathogen": budget_per_pathogen,
            "max_budget_total": budget_per_pathogen * len(PATHOGEN_ORDER),
            "selected_peptide_count_total": len(all_peps),
            "distinct_peptide_sequences_n": len({r["peptide"] for r in all_peps}),
            "mode": mode_key,
            "mean_across_6_pathogens_equal_antigen_ge1_fraction": mean_eq_path_ge1,
            "mean_across_6_pathogens_equal_antigen_ge2_disjoint_fraction": mean_eq_path_ge2,
            "equal_12antigen_mean_unique_variant_ge1_fraction": mean_12ant_ge1,
            "equal_12antigen_mean_unique_variant_ge2_disjoint_fraction": mean_12ant_ge2,
            "pooled_unique_variants_ge1_hit": pooled_u_ge1,
            "pooled_unique_variants_ge2_disjoint_hits": pooled_u_ge2,
            "pooled_unique_variants_total": pooled_u_tot,
            "pooled_unique_variant_ge1_fraction": round(pooled_u_ge1 / max(1, pooled_u_tot), 4),
            "pooled_unique_variant_ge2_disjoint_fraction": round(pooled_u_ge2 / max(1, pooled_u_tot), 4),
            "pooled_raw_accessions_ge1_hit": sum(r["pooled_raw_accessions_ge1_hit"] for r in per_path_summary),
            "pooled_raw_accessions_ge2_disjoint_hits": sum(r["pooled_raw_accessions_ge2_disjoint_hits"] for r in per_path_summary),
            "pooled_raw_accessions_total": sum(r["pooled_raw_accessions_total"] for r in per_path_summary),
            "per_crystal_groove_pooled_unique_variant_coverage": per_groove_summary,
            "holmes2013_observed_carrier_ceiling_cats_of_12": holmes_summary["covered_cats_n"],
            "holmes2013_uncovered_cat_ids": holmes_summary["uncovered_cat_ids"],
            "per_pathogen_summary": per_path_summary,
            "peptides": all_peps,
        }

    pan6_b3_strict = assemble_pan6_panel(3, "mode_a_strict_locus_disjoint")
    pan6_b6_strict = assemble_pan6_panel(6, "mode_a_strict_locus_disjoint")
    pan6_b6_allelic = assemble_pan6_panel(6, "mode_b_allelic_toggle_allowed")

    lit_benchmarks = evaluate_published_literature_benchmarks(
        pathogen_to_bundles=pathogen_to_bundles,
        holmes_summary=holmes_summary,
        fcov23_genomes=fcov23_genomes,
    )

    # Record input file SHA-256 checksums for exact provenance reproducibility
    input_sha256: dict[str, str] = {}
    for p in (
        PATHOGEN_CAT_PATH,
        GATE1_PATH,
        GATE2_PATH,
        FLAPOP_PATH,
        IEDB_PATH,
        CACHE_FHV_FPV,
    ):
        rel = str(p.relative_to(BASE)).replace("\\", "/")
        input_sha256[rel] = sha256_file(p)
    for cf in sorted(CACHE_P2_V4.glob("*")):
        if cf.is_file():
            rel = str(cf.relative_to(BASE)).replace("\\", "/")
            input_sha256[rel] = sha256_file(cf)

    elapsed = round(time.perf_counter() - t0, 2)

    return {
        "schema_version": SCHEMA_VERSION,
        "metadata": {
            "project": "Feline Conjectures (a creation of the NioLiv project)",
            "milestone": "Project 2 v4 — Pan-Feline 6-Pathogen Retrospective Sequence-Conservation & Empirical Crystal-Groove Set-Cover Benchmark",
            "script": "scripts/feline_cassette_optimizer.py",
            "report_doc": "docs/project2-v4-cassette-optimizer.md",
            "purpose_context": (
                "Altruistic, non-commercial veterinary animal-health computational synthesis for domestic cats "
                "(Felis catus): retrospective public sequence-conservation and published X-ray crystal-anchor "
                "set-cover benchmarking across standard preventive feline viral vaccine antigens."
            ),
            "scipy_version": scipy.__version__,
            "numpy_version": np.__version__,
            "biopython_version": Bio.__version__,
            "runtime_seconds": elapsed,
            "input_provenance": {
                "pathogen_catalog": "data/feline-pathogen-proteome-catalog.json",
                "class1_transfer_gate": "data/fla-transfer-gate-result.json",
                "class2_transfer_gate": "data/fla-class2-transfer-gate-result.json",
                "holmes2013_population_coverage": "data/fla-population-frequency-coverage.json",
                "iedb_feline_tcell_peptides": "data/iedb-feline-tcell-peptides.json",
                "ncbi_p2_v4_cache": "cache/ncbi_p2_v4/ (FCoV-23 PQ133176-PQ133195 GenBank + expanded FCoV, FeLV, FIV, FCV field FASTAs)",
                "ncbi_fhv_fpv_cache": "cache/ncbi_fhv_fpv/fhv_fpv_sequences.json (322 QC-passed FHV-1 & FPV sequences)",
                "input_file_sha256": input_sha256,
            },
            "denominator_definitions": {
                "v4_unique_variants_657": (
                    "Primary optimization denominator: 657 deduplicated distinct per-antigen protein sequences after "
                    "homology reference-span QC (for FeLV_gag, deduplicated across the extracted span aligned to the "
                    "506-aa P10262 Pr65gag reference [observed extracted variant lengths 459-518 aa] so same-strain "
                    "Pr65gag, gPr80gag, and Gag-Pro-Pol records are not double-counted)."
                ),
                "v4_qc_passed_sequences_1015": (
                    "Per-antigen record denominator: 1,015 QC-passed public NCBI antigen sequence records across the "
                    "12 antigens (996 distinct accession-base identifiers, as 19 clinical FCoV-23 Cyprus genomes "
                    "contribute paired Spike and Nucleocapsid CDS records; includes GenBank entries labeled 'partial' "
                    "in source headers when their aligned sequence covers >=75%/85% of the reference antigen). "
                    "raw_accessions_matching tests literal contiguous substring presence (`pep in raw_ncbi_seq`) in "
                    "the unmodified alphabetic NCBI protein sequence."
                ),
                "historical_v2_v3a_689_vs_683": (
                    "Historical Project 2 v2+v3a corpus comprised 689 raw records (367 in 4-pathogen v2 + 322 QC-passed "
                    "in FHV-1/FPV v3a), of which 683 passed the historical >=80%/85% span filter (361 + 322)."
                ),
                "dual_hit_aggregation_weightings": (
                    "Three distinct >=2-hit summaries are reported for multi-pathogen panels: (1) equal-pathogen mean "
                    "of within-pathogen equal-antigen means (primary headline matching the per-pathogen MILP objective), "
                    "(2) equal mean across all 12 antigens, and (3) pooled unique-variant count out of 657."
                ),
            },
            "transfer_gate_compliance": {
                "class1_fla_to_hla_34pos_verdict": gate1_doc["result"],
                "class1_fla_median_identity": gate1_doc["identity"]["d_fla_unique"]["median"],
                "class1_hla_p10_threshold": gate1_doc["identity"]["d_hla"]["p10"],
                "class2_fla_drb_to_hla_21pos_verdict": gate2_doc["verdict"],
                "solved_crystal_alleles_allowed": list(SOLVED_ALLELE_ORDER),
                "extrapolated_predictors_used": [],
            },
            "explicit_evidence_limitations": [
                "Crystal-anchor compatibility (5XMF, 7XQU, 7XQT) and public sequence conservation are necessary prioritization filters for in vitro FLA refolding and feline PBMC ELISPOT testing; they do NOT prove intracellular processing, TAP transport, TCR recognition, in vivo immunogenicity, or clinical vaccine protection.",
                "Pooled multi-groove sequence coverage across a panel (e.g., 657/657 unique variants hit by >=1 panel peptide) must NOT be conflated with single-groove sequence coverage for an individual cat carrying only one solved groove (e.g., DSH7 carries only FLAI-K*00701, whose motif-matched peptides cover 363/657 = 55.25% of pooled unique variants in both displayed Mode A panels).",
                "Observed carrier coverage in Holmes et al. 2013 (7/12 = 58.33%, Wilson 95% CI 31.95%-80.67%) reflects a small n=12 typed cohort; 5/12 cats (DSH1, DSH3, DSH4, DLH, Tonkinese) carry zero crystal-solved FLA grooves and 0 solved structures exist for the FLAI-H locus.",
                f"In IEDB (data/iedb-feline-tcell-peptides.json), 0/{iedb_summary['positive_peptides_excluding_mouse_h2']} positive feline peptides are 9-mers (length range {iedb_summary['positive_peptide_min_length_aa']}-{iedb_summary['positive_peptide_max_length_aa']} aa) and {iedb_summary['positive_peptides_with_empty_mhc_annotations']}/{iedb_summary['positive_peptides_excluding_mouse_h2']} lack MHC allele annotations; substring containment marks location inside an assayed longer region rather than confirmed 9-mer MHC-I binding.",
                "Raw substring membership (`pep in raw_seq`) and pairwise-aligned reference start coordinates (`ref_pos_1based`) are distinct assertions and are reported separately on every selected peptide.",
                "For FCoV/FIPV, humoral Spike antibodies carry documented antibody-dependent enhancement (ADE) risk; conserved S2/N T-cell candidate benchmarks require experimental safety evaluation.",
                "Stage-3 tie-breaker optimality is certified up to solver tolerance (`mip_rel_gap=0.0`); alternative symmetric tie-breaker weights could select different equally conserved peptides at identical exact integer Stage-1 (Z1*) and Stage-2 (Z2*) coverage optima.",
            ],
        },
        "holmes2013_carrier_accounting": holmes_summary,
        "iedb_evidence_audit": iedb_summary,
        "expanded_6pathogen_cohort": {
            "total_pathogens": len(PATHOGEN_ORDER),
            "total_antigens": len(antigen_cohort_rows),
            "historical_v2_v3a_raw_records_total": 689,
            "prev_v2_v3a_qc_sequences_total": tot_prev_qc,
            "v4_qc_passed_sequences_total": tot_qc,
            "v4_distinct_accession_bases_total": len(distinct_acc_bases),
            "v4_unique_variants_total": tot_uniq,
            "total_candidate_9mers_in_pools": tot_cands,
            "fcov23_paired_clinical_genomes_n": len(fcov23_genomes),
            "candidate_coordinate_alignment_diagnostics": {
                "candidates_with_lt_100pct_intact_ungapped_alignment": n_cands_lt_100_ungapped,
                "candidates_with_fallback_overhang_votes": n_cands_with_fallback_vote,
                "candidates_with_unmapped_overhang_occurrences": n_cands_with_unmapped_occ,
                "candidates_overlapping_iedb_regions_gt_20aa": n_cands_iedb_gt20aa,
            },
            "per_antigen": antigen_cohort_rows,
        },
        "pathogen_milp_benchmarks": per_pathogen_results,
        "pan_feline_6pathogen_reference_panels": {
            "compact_18peptide_B3_strict_locus_disjoint": pan6_b3_strict,
            "buffered_36peptide_B6_strict_locus_disjoint": pan6_b6_strict,
            "buffered_36peptide_B6_allelic_toggle_allowed": pan6_b6_allelic,
        },
        "published_literature_benchmarks": lit_benchmarks,
    }


def render_project2_v4_markdown(doc: dict[str, Any]) -> str:
    """Programmatically render docs/project2-v4-cassette-optimizer.md from finalized JSON."""
    meta = doc["metadata"]
    coh = doc["expanded_6pathogen_cohort"]
    hol = doc["holmes2013_carrier_accounting"]
    iedb = doc["iedb_evidence_audit"]
    pan18 = doc["pan_feline_6pathogen_reference_panels"]["compact_18peptide_B3_strict_locus_disjoint"]
    pan36_a = doc["pan_feline_6pathogen_reference_panels"]["buffered_36peptide_B6_strict_locus_disjoint"]
    pan36_b = doc["pan_feline_6pathogen_reference_panels"]["buffered_36peptide_B6_allelic_toggle_allowed"]
    felv_gag_row = next(r for r in coh["per_antigen"] if r["antigen_id"] == "FeLV_gag")

    lines: list[str] = []
    lines.append("# Project 2 `v4` — Pan-Feline 6-Pathogen Retrospective Sequence-Conservation & Empirical Crystal-Groove Set-Cover Benchmark")
    lines.append("")
    lines.append("> **Altruistic Feline Health Care & Animal Welfare Purpose Context:**  ")
    lines.append("> *Feline Conjectures* (a creation of the **NioLiv** project — Swedish *\"nio liv\"*, \"nine lives\") is an open, non-commercial veterinary health care and animal-welfare computational synthesis resource for domestic cats (*Felis catus*). This report documents a strictly retrospective public sequence-conservation and published X-ray crystal-anchor set-cover benchmark over public NCBI viral protein records across six standard preventive veterinary feline viral targets (`FCoV`/`FIPV`, `FeLV`, `FIV`, `FCV`, `FHV-1`, and `FPV`). All numbers in this report are programmatically generated from [`data/feline-empirical-cassette-designs.json`](../data/feline-empirical-cassette-designs.json) via [`scripts/feline_cassette_optimizer.py`](../scripts/feline_cassette_optimizer.py).")
    lines.append("")
    lines.append("---")
    lines.append("")
    lines.append("## 1. Executive Summary & Standing Methodological Guardrails")
    lines.append("")
    lines.append(f"- **Strict Transfer-Gate Compliance (`0` Extrapolated Predictors):** Upholds both pre-registered pan-HLA Transfer Gate **`FAIL`** verdicts ([`docs/fla-transfer-gate.md`](fla-transfer-gate.md), median 34-position Class I identity `{meta['transfer_gate_compliance']['class1_fla_median_identity']}` vs. HLA P10 `{meta['transfer_gate_compliance']['class1_hla_p10_threshold']}`; and [`docs/fla-class2-transfer-gate.md`](fla-class2-transfer-gate.md), Class II `FLA-DRB` verdict `{meta['transfer_gate_compliance']['class2_fla_drb_to_hla_21pos_verdict']}`). Candidate pools are restricted **exclusively** to 9-mers matching the three experimentally crystal-solved feline MHC Class I (`FLA`) motifs: `FLAI-E*01801` (PDB `5XMF`/`5XMM`), `FLAI-E*00301` (PDB `7XQU`; exact `34/34` contact-residue match to `FLAI-E*00302` and `FLAI-E*00303`), and `FLAI-K*00701` (PDB `7XQS`/`7XQT`).")
    lines.append(f"- **Expanded 6-Pathogen (`12`-Antigen) Public Sequence Corpus (`FeLV` & `FIV` Depth Expansion):** Expands the Project 2 reference-span QC-passed sequence denominator from `{coh['prev_v2_v3a_qc_sequences_total']}` (`{coh['historical_v2_v3a_raw_records_total']}` historical `v2`+`v3a` raw records: `367` in `v2` [`361` full-span] + `322` in `v3a`) to **`{coh['v4_qc_passed_sequences_total']}` QC-passed antigen sequence records (`{coh['v4_distinct_accession_bases_total']}` distinct accession-base identifiers; `{coh['v4_unique_variants_total']}` distinct per-antigen protein variants)** across `{coh['total_antigens']}` antigens. This includes a **`12.4x` expansion of `FeLV_gag`** (`9` -> `{felv_gag_row['v4_qc_passed_sequences']}` QC-passed records / `{felv_gag_row['v4_unique_variants']}` distinct `Pr65gag`-aligned variants spanning `{felv_gag_row['variant_length_min_aa']}–{felv_gag_row['variant_length_max_aa']} aa` against the `{felv_gag_row['ref_length_aa']}-aa` `P10262` reference, extracted from `Pr65gag`, `580–586 aa` `gPr80gag` leader-Gag, and `Gag-Pro-Pol` polyproteins while automatically rejecting `gag:akt` oncogene chimeras and *Feline sarcoma virus*).")
    lines.append(f"- **Exact 3-Stage Sequential Lexicographic `HiGHS` MILP (`scipy {meta['scipy_version']}`, `numpy {meta['numpy_version']}`, `biopython {meta['biopython_version']}`, `mip_rel_gap=0.0`):** Rather than heuristic scalar weight ratios, each `(pathogen, budget B, non-overlap mode)` problem is solved sequentially in three exact linear stages: **Stage 1** maximizes an exact integer equal-antigen-weighted `>=1`-hit unique-variant coverage objective $Z_1$ (locked via $Z_1 \\ge Z_1^* - 0.1$), **Stage 2** maximizes an exact integer equal-antigen-weighted distinct-locus `>=2`-hit co-coverage objective $Z_2$ (locked via $Z_2 \\ge Z_2^* - 0.1$), and **Stage 3** optimizes an integer-scaled per-peptide descriptive tie-breaker score without sacrificing a single covered variant. Upper-bounded auxiliary locus/variant hit indicators ($h_{{s,l}}, y_{{s,1}} \\in [0, 1]$) are relaxed to continuous `[0, 1]` while $x_p$, multi-peptide locus indicators $u_l$, and $y_{{s,2}}$ are strictly binary (`integrality=1`), preserving exact integer lexicographic optima $Z_1^*$ and $Z_2^*$.")
    lines.append(f"- **Headline Reference Panel Coverage (`B = 3` -> `{pan18['selected_peptide_count_total']}` peptides; `B = 6` -> `{pan36_a['selected_peptide_count_total']}` peptides):**")
    lines.append(f"  - **Compact `18`-Peptide Panel (`B = 3`/pathogen, Mode A `strict_locus_disjoint`):** Selected cardinality **`{pan18['selected_peptide_count_total']}/{pan18['max_budget_total']}`** peptides covering all `12` antigens (including all `3` `FHV-1` glycoproteins `gB`, `gD`, `gC`) and all `3` solved crystal grooves on every pathogen; achieves **`{pan18['mean_across_6_pathogens_equal_antigen_ge1_fraction']*100:.2f}%`** pooled-groove `>=1`-hit unique-variant coverage (`{pan18['pooled_unique_variants_ge1_hit']}/{pan18['pooled_unique_variants_total']}` pooled unique variants; `{pan18['pooled_raw_accessions_ge1_hit']}/{pan18['pooled_raw_accessions_total']}` raw NCBI records) and **`{pan18['mean_across_6_pathogens_equal_antigen_ge2_disjoint_fraction']*100:.2f}%`** distinct-locus `>=2`-hit co-coverage under equal-pathogen mean of within-pathogen equal-antigen means (`{pan18['equal_12antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}%` equal mean across all `12` antigens; `{pan18['pooled_unique_variant_ge2_disjoint_fraction']*100:.2f}%` [`{pan18['pooled_unique_variants_ge2_disjoint_hits']}/{pan18['pooled_unique_variants_total']}`] pooled unique variants).")
    lines.append(f"  - **Multi-Locus `36`-Peptide Panel (`B = 6`/pathogen, Mode A `strict_locus_disjoint`):** Selected cardinality **`{pan36_a['selected_peptide_count_total']}/{pan36_a['max_budget_total']}`** peptides; achieves **`{pan36_a['mean_across_6_pathogens_equal_antigen_ge1_fraction']*100:.2f}%`** pooled-groove `>=1`-hit unique-variant coverage (`{pan36_a['pooled_unique_variants_ge1_hit']}/{pan36_a['pooled_unique_variants_total']}` unique variants; `{pan36_a['pooled_raw_accessions_ge1_hit']}/{pan36_a['pooled_raw_accessions_total']}` raw records) and lifts distinct-locus `>=2`-hit co-coverage to **`{pan36_a['mean_across_6_pathogens_equal_antigen_ge2_disjoint_fraction']*100:.2f}%`** across all three aggregation weightings (`{pan36_a['pooled_unique_variants_ge2_disjoint_hits']}/{pan36_a['pooled_unique_variants_total']}` unique variants).")
    lines.append(f"  - **Allelic-Toggle Comparison (`B = 6`/pathogen, Mode B `allelic_toggle_allowed`):** Allowing bivalent allelic variants at the same reference coordinate while counting `>=2`-hit co-coverage strictly across distinct non-overlapping loci yields **`{pan36_b['mean_across_6_pathogens_equal_antigen_ge1_fraction']*100:.2f}%`** `>=1`-hit and **`{pan36_b['mean_across_6_pathogens_equal_antigen_ge2_disjoint_fraction']*100:.2f}%`** distinct-locus `>=2`-hit unique-variant coverage (`{pan36_b['pooled_unique_variants_ge1_hit']}/{pan36_b['pooled_unique_variants_total']}` and `{pan36_b['pooled_unique_variants_ge2_disjoint_hits']}/{pan36_b['pooled_unique_variants_total']}`).")
    lines.append("")
    lines.append("### Explicit Evidence Boundaries & Cohort Caveats")
    lines.append("")
    lines.append(f"1. **Pooled Panel Sequence Coverage vs. Single-Groove Sequence Coverage vs. Holmes 2013 (`n = {hol['typed_cats_n']}`) Carrier Frequency:** Across the `{hol['typed_cats_n']}` multi-locus typed cats in Holmes et al. 2013 (`PMC3777221`), **`{hol['covered_cats_n']}/{hol['typed_cats_n']}` (`{hol['observed_carrier_fraction']*100:.2f}%`, Wilson 95% CI `{hol['wilson_95ci'][0]*100:.2f}%–{hol['wilson_95ci'][1]*100:.2f}%`)** carry an exact 34-position match to at least one of today's three solved crystal grooves (`{', '.join(hol['covered_cat_ids'])}`), while **`{hol['uncovered_cats_n']}/{hol['typed_cats_n']}` cats (`{', '.join(hol['uncovered_cat_ids'])}`)** carry zero crystal-solved grooves (`0/12` carry `FLAI-E*01801`, and `0` crystal structures exist for `FLAI-H`). Furthermore, `100%` pooled sequence coverage across all grooves in a panel does **not** mean every covered cat receives `100%` variant coverage through its own carried groove(s): for example, `DSH7` matches only `FLAI-K*00701`, whose motif-compatible peptides cover `{pan18['per_crystal_groove_pooled_unique_variant_coverage']['FLAI-K*00701']['pooled_unique_variants_ge1_hit']}/{pan18['pooled_unique_variants_total']}` (`{pan18['per_crystal_groove_pooled_unique_variant_coverage']['FLAI-K*00701']['pooled_unique_variant_ge1_fraction']*100:.2f}%`) of pooled unique variants in the `18`-peptide panel and `{pan36_a['per_crystal_groove_pooled_unique_variant_coverage']['FLAI-K*00701']['pooled_unique_variants_ge1_hit']}/{pan36_a['pooled_unique_variants_total']}` (`{pan36_a['per_crystal_groove_pooled_unique_variant_coverage']['FLAI-K*00701']['pooled_unique_variant_ge1_fraction']*100:.2f}%`) in the `36`-peptide Mode A panel (Section 4.0). None of these metrics establishes vaccine efficacy or clinical protection.")
    lines.append(f"2. **IEDB Feline T-Cell Assay Granularity (`0/{iedb['positive_peptides_excluding_mouse_h2']}` Positive Peptides Are 9-mers):** Direct audit of [`data/iedb-feline-tcell-peptides.json`](../data/iedb-feline-tcell-peptides.json) (`{iedb['total_raw_iedb_records']}` raw assay rows, `{iedb['unique_clean_peptides']}` unique peptides, `{iedb['positive_peptides_excluding_mouse_h2']}` feline-positive records excluding mouse `H-2`, assayed peptide length range `{iedb['positive_peptide_min_length_aa']}–{iedb['positive_peptide_max_length_aa']} aa`) confirms that **`{iedb['positive_peptides_of_length_9aa']}/{iedb['positive_peptides_excluding_mouse_h2']}`** positive peptides are 9-mers and **`{iedb['positive_peptides_with_empty_mhc_annotations']}/{iedb['positive_peptides_excluding_mouse_h2']}`** have empty MHC allele annotations. Accordingly, IEDB overlap is reported strictly as *9-mer substring containment within a longer assayed feline T-cell peptide region* (with exact assayed region lengths), never as confirmed 9-mer MHC-I binding.")
    diag = coh["candidate_coordinate_alignment_diagnostics"]
    lines.append(f"3. **Raw Substring Membership vs. Canonical Reference Coordinates:** Literal contiguous 9-mer presence in unmodified NCBI sequences (`raw_accessions_matching`) and pairwise-aligned canonical reference start coordinates (`ref_pos_1based`) are distinct properties reported separately on every candidate peptide (across the `{coh['total_candidate_9mers_in_pools']}` candidate 9-mers, `{diag['candidates_with_lt_100pct_intact_ungapped_alignment']}` have `<100%` intact ungapped alignment across all matching variants, `{diag['candidates_with_fallback_overhang_votes']}` involve terminal-overhang fallback coordinate votes, and `{diag['candidates_with_unmapped_overhang_occurrences']}` have at least one unmapped terminal occurrence).")
    lines.append("")
    lines.append("---")
    lines.append("")
    lines.append("## 2. Expanded 6-Pathogen (`1,015`-Record / `657`-Unique-Variant) Cohort & Homology QC")
    lines.append("")
    lines.append("| Pathogen | Antigen | Ref Accession (`Len`) | Prev QC (`v2`/`v3a`) | `v4` QC-Passed Records | `v4` Unique Variants (`Len Range`) | Rejected | Mean Entropy (bits) | Candidate 9-mers | Homology QC & Taxon Gate |")
    lines.append("| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |")
    for r in coh["per_antigen"]:
        lrange = (
            f"{r['variant_length_min_aa']}"
            if r["variant_length_min_aa"] == r["variant_length_max_aa"]
            else f"{r['variant_length_min_aa']}–{r['variant_length_max_aa']}"
        )
        lines.append(
            f"| `{r['pathogen']}` | `{r['antigen_id']}` | `{r['ref_accession']}` (`{r['ref_length_aa']}`) | "
            f"{r['prev_v2_v3a_qc_sequences']} | **{r['v4_qc_passed_sequences']}** | **{r['v4_unique_variants']}** (`{lrange}`) | "
            f"{r['rejected_contaminants_wild_or_partials']} | {r['mean_protein_shannon_entropy_bits']:.4f} | "
            f"{r['empirical_fla_candidate_9mers']} | {r['qc_criteria_note']} |"
        )
    lines.append(
        f"| **Total** | **`{coh['total_antigens']}` Antigens (`{coh['total_pathogens']}` Pathogens)** | — | "
        f"**{coh['prev_v2_v3a_qc_sequences_total']}** (`{coh['historical_v2_v3a_raw_records_total']}` raw) | "
        f"**{coh['v4_qc_passed_sequences_total']}** (`{coh['v4_distinct_accession_bases_total']}` acc) | "
        f"**{coh['v4_unique_variants_total']}** | — | — | **{coh['total_candidate_9mers_in_pools']}** | "
        "Primary MILP denominator = distinct per-antigen variants (`657`); raw record substring membership (`1,015`) verified alongside. |"
    )
    lines.append("")
    lines.append("---")
    lines.append("")
    lines.append("## 3. Exact Sequential Lexicographic MILP vs. Baselines Across Budgets (`B = 3, 6, 9`)")
    lines.append("")
    lines.append("In Mode A (`strict_locus_disjoint`), any two selected peptides on the same antigen must be separated by $\\ge 9\\text{ aa}$ on both canonical reference coordinates and every co-covered raw/variant sequence. In Mode B (`allelic_toggle_allowed`), up to 2 allelic sequence variants may share an identical `(antigen, ref_pos_1based)` locus $l$, but active loci remain separated by $\\ge 9\\text{ aa}$ and `>=2`-hit co-coverage requires hits at $\\ge 2$ **distinct** non-overlapping loci in both the MILP and the independent evaluator (`max_distinct_locus_disjoint_hits`).")
    lines.append("")
    lines.append("| Pathogen | Budget (`Selected/B`) | Mode A `>=1`-Hit (Uniq) | Mode A `>=2`-Hit Disjoint | Mode B `>=1`-Hit (Uniq) | Mode B `>=2`-Hit Disjoint | Mode A Cys-Free `>=1`-Hit | Naive Top-`B` `>=1`-Hit (`Motifs`, `Holmes`) | Greedy `>=1`-Hit (`Motifs`, `Holmes`) | Stage 1 / Stage 2 Exact `mip_gap` |")
    lines.append("| :--- | :---: | ---: | ---: | ---: | ---: | ---: | :--- | :--- | :---: |")
    for pathogen in PATHOGEN_ORDER:
        pres = doc["pathogen_milp_benchmarks"][pathogen]["designs_by_budget"]
        for B in BUDGETS:
            bdoc = pres[f"B{B}"]
            ma = bdoc["mode_a_strict_locus_disjoint"]
            mb = bdoc["mode_b_allelic_toggle_allowed"]
            mc = bdoc["mode_a_cys_free_sensitivity"]
            nv = bdoc["baselines_strict_locus_disjoint"]["naive_marginal_topB"]["evaluation"]
            gr = bdoc["baselines_strict_locus_disjoint"]["greedy_set_cover"]["evaluation"]

            ma_ev = ma["evaluation"]
            mb_ev = mb["evaluation"]
            mc_str = (
                f"{mc['evaluation']['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}%"
                if mc["feasible"] else "infeasible"
            )
            g1 = ma["solver_diagnostics"]["stage1_primary_ge1hit_unique_variants"]["mip_gap"]
            g2 = ma["solver_diagnostics"]["stage2_secondary_ge2hit_distinct_loci"]["mip_gap"]
            g1_str = f"{g1:.1e}" if g1 is not None else "n/a"
            g2_str = f"{g2:.1e}" if g2 is not None else "n/a"
            lines.append(
                f"| `{pathogen}` | `{ma['selected_peptide_count']}/{B}` | "
                f"**{ma_ev['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}%** | "
                f"**{ma_ev['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}%** | "
                f"{mb_ev['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}% | "
                f"{mb_ev['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}% | "
                f"{mc_str} | "
                f"{nv['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}% (`{len(nv['crystal_motifs_represented'])}/3`, `{nv['holmes2013_observed_carrier_coverage']['covered_cats_n']}/12`) | "
                f"{gr['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}% (`{len(gr['crystal_motifs_represented'])}/3`, `{gr['holmes2013_observed_carrier_coverage']['covered_cats_n']}/12`) | "
                f"`{g1_str}` / `{g2_str}` |"
            )
    lines.append("")
    fcov_b3_ma = doc["pathogen_milp_benchmarks"]["FCoV"]["designs_by_budget"]["B3"]["mode_a_strict_locus_disjoint"]["evaluation"]["fcov23_paired_20genome_evaluation"]
    fcov_b6_ma = doc["pathogen_milp_benchmarks"]["FCoV"]["designs_by_budget"]["B6"]["mode_a_strict_locus_disjoint"]["evaluation"]["fcov23_paired_20genome_evaluation"]
    fcov_b6_mb = doc["pathogen_milp_benchmarks"]["FCoV"]["designs_by_budget"]["B6"]["mode_b_allelic_toggle_allowed"]["evaluation"]["fcov23_paired_20genome_evaluation"]
    lines.append(
        f"- **Paired `FCoV-23` Cyprus Outbreak CDS Verification (`20` clinical GenBank records `PQ133176`–`PQ133195`, including `10` partial-genome records with complete `S` and/or `N` CDS annotations; `19/20` contribute paired `S+N`):** "
        f"At `B = 3` (Mode A), **`{fcov_b3_ma['genomes_ge1_hit']}/20`** clinical `FCoV-23` records have `>=1` exact hit, "
        f"**`{fcov_b3_ma['genomes_ge2_disjoint_hits']}/20`** have `>=2` distinct-locus disjoint hits, and **`{fcov_b3_ma['genomes_hitting_both_spike_and_nucleocapsid']}/20`** "
        f"are hit simultaneously on both Spike and Nucleocapsid (`B = 6` Mode A: `{fcov_b6_ma['genomes_ge1_hit']}/20` `>=1`-hit, "
        f"`{fcov_b6_ma['genomes_ge2_disjoint_hits']}/20` `>=2`-hit, `{fcov_b6_ma['genomes_hitting_both_spike_and_nucleocapsid']}/20` dual `S+N`; "
        f"`B = 6` Mode B: `{fcov_b6_mb['genomes_ge1_hit']}/20` `>=1`-hit, `{fcov_b6_mb['genomes_ge2_disjoint_hits']}/20` `>=2`-hit, "
        f"`{fcov_b6_mb['genomes_hitting_both_spike_and_nucleocapsid']}/20` dual `S+N`)."
    )
    lines.append("")
    lines.append("---")
    lines.append("")
    lines.append("## 4. Compact `18`-Peptide (`B = 3`/Pathogen) & Multi-Locus `36`-Peptide (`B = 6`/Pathogen) Reference Panels")
    lines.append("")
    lines.append("### 4.0 Pooled Multi-Groove vs. Groove-Restricted Sequence Coverage (Holmes 2013 Single-Groove Carrier Distinction)")
    lines.append("")
    lines.append("Because an individual cat presents peptides only through the `FLA` alleles it actually carries, single-groove sequence coverage across the `657` unique variants is reported explicitly alongside pooled multi-groove panel coverage:")
    lines.append("")
    lines.append("| Solved Crystal Groove (`PDB`) | Holmes 2013 Observed Carriers (`n = 12`) | Compact `18`-Peptide `>=1`-Hit (`657` Uniq) | Buffered `36`-Peptide Mode A `>=1`-Hit (`657` Uniq) | Buffered `36`-Peptide Mode B `>=1`-Hit (`657` Uniq) |")
    lines.append("| :--- | :--- | ---: | ---: | ---: |")
    groove_labels = {
        "FLAI-E*01801": "`FLAI-E*01801` (`5XMF`)",
        "FLAI-E*00301": "`FLAI-E*00301` + `34/34` equivalents `*00302/*00303` (`7XQU`)",
        "FLAI-K*00701": "`FLAI-K*00701` (`7XQT`)",
    }
    for m in SOLVED_ALLELE_ORDER:
        g18 = pan18["per_crystal_groove_pooled_unique_variant_coverage"][m]
        g36a = pan36_a["per_crystal_groove_pooled_unique_variant_coverage"][m]
        g36b = pan36_b["per_crystal_groove_pooled_unique_variant_coverage"][m]
        c_ids = ", ".join(g18["holmes2013_carrier_cat_ids"]) if g18["holmes2013_carrier_cat_ids"] else "none in n=12"
        lines.append(
            f"| {groove_labels[m]} | `{g18['holmes2013_carrier_cats_n']}/12` (`{c_ids}`) | "
            f"`{g18['pooled_unique_variants_ge1_hit']}/{g18['pooled_unique_variants_total']}` (`{g18['pooled_unique_variant_ge1_fraction']*100:.2f}%`) | "
            f"`{g36a['pooled_unique_variants_ge1_hit']}/{g36a['pooled_unique_variants_total']}` (`{g36a['pooled_unique_variant_ge1_fraction']*100:.2f}%`) | "
            f"`{g36b['pooled_unique_variants_ge1_hit']}/{g36b['pooled_unique_variants_total']}` (`{g36b['pooled_unique_variant_ge1_fraction']*100:.2f}%`) |"
        )
    lines.append(
        f"| **Pooled Across All 3 Solved Grooves** | **`{hol['covered_cats_n']}/12` (`{hol['observed_carrier_fraction']*100:.2f}%`; `5/12` uncovered)** | "
        f"**`{pan18['pooled_unique_variants_ge1_hit']}/{pan18['pooled_unique_variants_total']}` (`{pan18['pooled_unique_variant_ge1_fraction']*100:.2f}%`)** | "
        f"**`{pan36_a['pooled_unique_variants_ge1_hit']}/{pan36_a['pooled_unique_variants_total']}` (`{pan36_a['pooled_unique_variant_ge1_fraction']*100:.2f}%`)** | "
        f"**`{pan36_b['pooled_unique_variants_ge1_hit']}/{pan36_b['pooled_unique_variants_total']}` (`{pan36_b['pooled_unique_variant_ge1_fraction']*100:.2f}%`)** |"
    )
    lines.append("")

    def format_iedb_cell(matches: list[dict[str, Any]]) -> str:
        if not matches:
            return "none"
        lens = sorted({m["assayed_length_aa"] for m in matches})
        len_str = f"{lens[0]}aa" if len(lens) == 1 else f"{lens[0]}–{lens[-1]}aa"
        pmids = ",".join(sorted({pm for m in matches for pm in m["pmids"]}))
        return f"{len(matches)} region(s) ({len_str}; PMID {pmids})"

    lines.append("### 4.1 Compact `18`-Peptide Pan-Feline Reference Panel (`B = 3`/Pathogen, Mode A `strict_locus_disjoint`)")
    lines.append("")
    lines.append("| Pathogen | Antigen | Peptide | Aligned `ref_pos` (`Vote%`) | Solved `FLA` Crystal Motifs | Uniq Variants (`%`) | Raw NCBI Records (`%`) | Window `H` (bits) | `Cys` / `N-Gln` / `GRAVY` | Assayed IEDB Longer-Peptide Containment |")
    lines.append("| :--- | :--- | :--- | ---: | :--- | ---: | ---: | ---: | :---: | :--- |")
    for r in pan18["peptides"]:
        phys = r["physicochemical"]
        lines.append(
            f"| `{r['pathogen']}` | `{r['antigen_id']}` | `{r['peptide']}` | "
            f"`{r['ref_pos_1based']}` (`{r['ref_pos_majority_vote_fraction']*100:.0f}%`) | "
            f"`{', '.join(r['matched_crystal_motifs'])}` | "
            f"`{r['unique_variants_matching']}/{r['unique_variants_total']}` (`{r['unique_variant_conservation']*100:.1f}%`) | "
            f"`{r['raw_accessions_matching']}/{r['raw_accessions_total']}` (`{r['raw_accession_conservation']*100:.1f}%`) | "
            f"{r['window_shannon_entropy_bits']:.4f} | "
            f"`{phys['free_cys_count']}` / `{'Y' if phys['nterm_gln'] else 'N'}` / `{phys['gravy_kyte_doolittle']:+.2f}` | "
            f"{format_iedb_cell(r['iedb_assayed_region_containment'])} |"
        )
    lines.append("")
    lines.append("### 4.2 Multi-Locus `36`-Peptide Pan-Feline Reference Panel (`B = 6`/Pathogen, Mode A `strict_locus_disjoint`)")
    lines.append("")
    lines.append("| Pathogen | Antigen | Peptide | Aligned `ref_pos` (`Vote%`) | Solved `FLA` Crystal Motifs | Uniq Variants (`%`) | Raw NCBI Records (`%`) | Window `H` (bits) | `Cys` / `N-Gln` / `GRAVY` | Assayed IEDB Longer-Peptide Containment |")
    lines.append("| :--- | :--- | :--- | ---: | :--- | ---: | ---: | ---: | :---: | :--- |")
    for r in pan36_a["peptides"]:
        phys = r["physicochemical"]
        lines.append(
            f"| `{r['pathogen']}` | `{r['antigen_id']}` | `{r['peptide']}` | "
            f"`{r['ref_pos_1based']}` (`{r['ref_pos_majority_vote_fraction']*100:.0f}%`) | "
            f"`{', '.join(r['matched_crystal_motifs'])}` | "
            f"`{r['unique_variants_matching']}/{r['unique_variants_total']}` (`{r['unique_variant_conservation']*100:.1f}%`) | "
            f"`{r['raw_accessions_matching']}/{r['raw_accessions_total']}` (`{r['raw_accession_conservation']*100:.1f}%`) | "
            f"{r['window_shannon_entropy_bits']:.4f} | "
            f"`{phys['free_cys_count']}` / `{'Y' if phys['nterm_gln'] else 'N'}` / `{phys['gravy_kyte_doolittle']:+.2f}` | "
            f"{format_iedb_cell(r['iedb_assayed_region_containment'])} |"
        )
    lines.append("")
    lines.append("---")
    lines.append("")
    lines.append("## 5. Retrospective Benchmark Comparison With Published 2023–2026 Ungated Feline Epitope Sets")
    lines.append("")
    lines.append("Evaluating the repository's stored 2023–2026 ungated `NetMHCpan`/`DLA-88` peptide sets on identical `v4` unique-variant, crystal-anchor, `FCoV-23`, and Holmes 2013 metrics — reporting denominator-symmetric **crystal-motif-gated** coverage alongside **raw ungated** substring hits across both single-antigen (`Spike`) and full-pathogen (`S+N` or `Gag+Env`) cohorts — illustrates how empirical crystal-motif filtering and multi-antigen representation alter retrospective set-cover metrics:")
    lines.append("")
    lines.append("| Study / Panel | Evaluated Peptide Set (`Cohort`) | Crystal-Motif Matching Peptides | Represented Solved Grooves | Crystal-Gated `>=1`-Hit (`Raw Ungated`) | Crystal-Gated `>=2`-Hit Disjoint (`Raw Ungated`) | Holmes 2013 Observed Carriers | Key Retrospective Observation |")
    lines.append("| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :--- |")

    chawla = doc["published_literature_benchmarks"][0]
    ch_s_raw = chawla["spike_only_evaluation"]
    ch_s_gat = chawla["crystal_gated_spike_only_evaluation"]
    ch_sn_raw = chawla["full_fcov_s_plus_n_evaluation"]
    ch_sn_gat = chawla["crystal_gated_full_fcov_s_plus_n_evaluation"]
    ch_fc23 = ch_s_gat["fcov23_paired_20genome_evaluation"]
    lines.append(
        f"| `Chawla et al. 2023` (`PMC10773687`) | `11` FCoV `S` 9-mers (`Spike` & `S+N`) | "
        f"`{ch_s_raw['n_peptides_matching_crystal_motif']}/11` (`{chawla['claimed_flai_e01801_compatible_n']}/11` match claimed `FLAI-E*01801`) | "
        f"`{', '.join(ch_s_gat['crystal_motifs_represented']) or 'none'}` | "
        f"`Spike`: {ch_s_gat['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}% (`{ch_s_raw['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}%`); `S+N`: {ch_sn_gat['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}% (`{ch_sn_raw['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}%`) | "
        f"`Spike`: {ch_s_gat['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}% (`{ch_s_raw['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}%`); `S+N`: {ch_sn_gat['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}% (`{ch_sn_raw['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}%`) | "
        f"`{ch_s_gat['holmes2013_observed_carrier_coverage']['covered_cats_n']}/12` | "
        f"`0/11` peptides carry the basic P9 (`R`/`K`) required by `FLAI-E*01801` (`5XMF`); `{ch_fc23['genomes_ge1_hit']}/20` `FCoV-23` records hit on `Spike` (`0/20` Nucleocapsid). |"
    )

    buono = doc["published_literature_benchmarks"][1]
    bu_s_raw = buono["spike_only_evaluation"]
    bu_s_gat = buono["crystal_gated_spike_only_evaluation"]
    bu_sn_raw = buono["full_fcov_s_plus_n_evaluation"]
    bu_sn_gat = buono["crystal_gated_full_fcov_s_plus_n_evaluation"]
    bu_fc23 = bu_s_gat["fcov23_paired_20genome_evaluation"]
    lines.append(
        f"| `Buonocore et al. 2024` (`PMC10971392`) | `3` FCoV `S` 9-mers (`Spike` & `S+N`) | "
        f"`{bu_s_raw['n_peptides_matching_crystal_motif']}/3` | "
        f"`{', '.join(bu_s_gat['crystal_motifs_represented']) or 'none'}` | "
        f"`Spike`: {bu_s_gat['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}% (`{bu_s_raw['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}%`); `S+N`: {bu_sn_gat['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}% (`{bu_sn_raw['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}%`) | "
        f"`Spike`: {bu_s_gat['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}% (`{bu_s_raw['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}%`); `S+N`: {bu_sn_gat['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}% (`{bu_sn_raw['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}%`) | "
        f"`{bu_s_gat['holmes2013_observed_carrier_coverage']['covered_cats_n']}/12` | "
        f"Only `1/3` (`{', '.join(buono['crystal_motif_gated_peptides'])}`, `FLAI-E*00301`) matches a solved crystal motif; crystal-gated `FCoV-23` survival is `{bu_fc23['genomes_ge1_hit']}/20` (`{bu_fc23['genomes_ge2_disjoint_hits']}/20` `>=2`-hit). |"
    )

    fcov_m3 = doc["pathogen_milp_benchmarks"]["FCoV"]["designs_by_budget"]["B3"]["mode_a_strict_locus_disjoint"]["evaluation"]
    fcov_m6 = doc["pathogen_milp_benchmarks"]["FCoV"]["designs_by_budget"]["B6"]["mode_a_strict_locus_disjoint"]["evaluation"]
    fcov_m3_s = fcov_m3["per_antigen"]["FCoV_spike"]
    fcov_m6_s = fcov_m6["per_antigen"]["FCoV_spike"]
    lines.append(
        f"| **`Project 2 v4` MILP (`B = 3` / `B = 6`, Mode A)** | `3` / `6` FCoV `S+N` 9-mers (`Spike` & `S+N`) | "
        f"**`3/3` / `6/6`** | "
        f"**All `3` solved grooves** | "
        f"**`Spike`: {fcov_m3_s['unique_variant_ge1_fraction']*100:.2f}% / {fcov_m6_s['unique_variant_ge1_fraction']*100:.2f}%; `S+N`: {fcov_m3['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}% / {fcov_m6['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}%** | "
        f"**`Spike`: {fcov_m3_s['unique_variant_ge2_disjoint_fraction']*100:.2f}% / {fcov_m6_s['unique_variant_ge2_disjoint_fraction']*100:.2f}%; `S+N`: {fcov_m3['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}% / {fcov_m6['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}%** | "
        f"**`7/12` / `7/12`** | "
        f"**`20/20` clinical `FCoV-23` records hit on `S+N` (`{fcov_m6['fcov23_paired_20genome_evaluation']['genomes_ge2_disjoint_hits']}/20` `>=2`-hit at `B = 6`).** |"
    )

    mich = doc["published_literature_benchmarks"][2]
    mi_ge_gat = mich["fiv_gag_plus_env_evaluation_gag_env_4_crystal_gated"]
    mi_ge_raw = mich["fiv_gag_plus_env_evaluation_gag_env_4_ungated"]
    mi_all_gat = mich["fiv_gag_plus_env_evaluation_all6_crystal_gated"]
    mi_all_raw = mich["fiv_gag_plus_env_evaluation_all6_ungated"]
    fiv_m6 = doc["pathogen_milp_benchmarks"]["FIV"]["designs_by_budget"]["B6"]["mode_a_strict_locus_disjoint"]["evaluation"]
    lines.append(
        f"| `Michalka et al. 2026` (`PMC13029239`) | `4` `Gag+Env` 9-mers (`+2 Pol` = `6` total; `FIV Gag+Env` cohort) | "
        f"`{len(mich['crystal_gated_peptides_gag_env_4'])}/4` on `Gag+Env` (`{len(mich['crystal_gated_peptides_all_6'])}/6` incl. `Pol`) | "
        f"`Gag+Env (4)`: `{', '.join(mi_ge_gat['crystal_motifs_represented']) or 'none'}` (`All 6`: `{', '.join(mi_all_gat['crystal_motifs_represented'])}`) | "
        f"`Gag+Env (4)`: {mi_ge_gat['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}% (`{mi_ge_raw['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}%`); `All 6`: {mi_all_gat['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}% (`{mi_all_raw['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}%`) | "
        f"`Gag+Env (4)`: {mi_ge_gat['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}% (`{mi_ge_raw['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}%`); `All 6`: {mi_all_gat['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}% (`{mi_all_raw['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}%`) | "
        f"`{mi_ge_gat['holmes2013_observed_carrier_coverage']['covered_cats_n']}/12` (`Gag+Env 4`; `{mi_all_gat['holmes2013_observed_carrier_coverage']['covered_cats_n']}/12` incl. `Pol`) | "
        f"`2/6` target `Pol` (outside modeled `Gag+Env`); among the `4` `Gag+Env` peptides, `{mi_ge_gat['peptides_per_crystal_motif']['FLAI-K*00701']}` match `FLAI-K*00701` (`{mi_ge_gat['holmes2013_observed_carrier_coverage']['covered_cats_n']}/12` vs. `v4` `B = 6` **{fiv_m6['equal_antigen_mean_unique_variant_ge1_fraction']*100:.2f}%** `>=1`-hit, **{fiv_m6['equal_antigen_mean_unique_variant_ge2_disjoint_fraction']*100:.2f}%** `>=2`-hit, **`7/12`** Holmes carriers). |"
    )
    lines.append("")
    lines.append("---")
    lines.append("")
    lines.append("## 6. Reproducibility & Verification Levels")
    lines.append("")
    lines.append("- **Level 1 — Standalone Exported Artifact-Consistency & Algebraic Invariant Audit (`--selftest` without `cache/`, 12 checks):** Runs offline using exported `data/` and `docs/` files alone. Verifies JSON schema (`2.4.1`), Transfer Gate `FAIL` provenance (`verdict`), denominator arithmetic (`1,015` QC-passed records, `996` distinct accession bases, `657` unique variants across `12` antigens; historical `689` raw / `683` QC counts), Holmes 2013 carrier identities (`7/12` covered; `DSH1, DSH3, DSH4, DLH, Tonkinese` uncovered; `0/12` `FLAI-E*01801`), IEDB evidence boundaries (`0/73` positive 9-mers; `72/73` unannotated MHC), empirical crystal-motif rules, reference-window non-overlap, **algebraic equivalence between stored Stage 1/Stage 2 integer optima ($Z_1^*/D, Z_2^*/D$) and reported `>=1`/`>=2` variant coverage across all 54 stored MILP solutions**, unit regression tests of `max_distinct_locus_disjoint_hits` (repeat & same-locus toggle rejection), and byte-exact LF Markdown-to-JSON synchronization. *(Note: without unexported `cache/` sequence files, Level 1 validates internal artifact invariants rather than re-running raw sequence alignments or MILP solves.)*")
    lines.append("- **Level 2 — Cached 12-Antigen Sequence-Cohort & Panel Recount (`--selftest` when local `cache/` is present, Check 13):** Re-aligns and QC-filters all `12` antigens from `cache/ncbi_p2_v4/` and `cache/ncbi_fhv_fpv/fhv_fpv_sequences.json` (`1,015` records / `657` unique variants) and independently recounts raw substring matches and distinct-locus `>=1`/`>=2` coverage for the stored reference panels and `20` paired `FCoV-23` Cyprus records.")
    lines.append("- **Level 3 — Full End-to-End Sequence-to-MILP Reconstruction (`--rebuild`):** Re-executes all `12` antigen alignments, candidate pool extractions, all `162` sequential `HiGHS` MILP stages (`54` 3-stage problems), baseline & literature evaluations, JSON/Markdown generation, and Level 1 + Level 2 verification.")
    lines.append("")
    return "\n".join(lines) + "\n"


def selftest(json_path: Path = DEFAULT_JSON_OUT, md_path: Path = DEFAULT_MD_OUT) -> int:
    """
    Two-tier standalone verification suite:
      - Checks 1-12 run 100% offline from exported data/ and docs/ artifacts alone.
      - Check 13 (when local cache/ directories exist) re-loads all 12 antigen cohorts
        from cache/ and independently recounts raw & distinct-locus panel coverage.
    """
    print("=== SELFTEST (feline_cassette_optimizer.py) ===")
    errors: list[str] = []

    def check(label: str, cond: bool, detail: str = "") -> None:
        if not cond:
            errors.append(f"{label}: {detail}")
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))
        else:
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))

    check("1. Artifact files exist on disk", json_path.exists() and md_path.exists(), f"{json_path}, {md_path}")
    if errors:
        return 1

    doc = json.loads(json_path.read_text(encoding="utf-8"))
    gate1_doc = json.loads(GATE1_PATH.read_text(encoding="utf-8"))
    gate2_doc = json.loads(GATE2_PATH.read_text(encoding="utf-8"))
    flapop_doc = json.loads(FLAPOP_PATH.read_text(encoding="utf-8"))
    iedb_doc = json.loads(IEDB_PATH.read_text(encoding="utf-8"))

    # 2. Schema, live transfer-gate provenance (`result` & `verdict`), exported input SHA-256 checksums & zero extrapolated predictors
    tgc = doc.get("metadata", {}).get("transfer_gate_compliance", {})
    sha_map = doc.get("metadata", {}).get("input_provenance", {}).get("input_file_sha256", {})
    exported_inputs = (PATHOGEN_CAT_PATH, GATE1_PATH, GATE2_PATH, FLAPOP_PATH, IEDB_PATH)
    checksums_ok = all(
        sha_map.get(str(p.relative_to(BASE)).replace("\\", "/")) == sha256_file(p)
        for p in exported_inputs
    )
    check(
        "2. Schema v2.4.1, live FLA Class I/II Transfer Gate FAIL provenance & byte-exact input SHA-256 checksums",
        doc.get("schema_version") == SCHEMA_VERSION
        and gate1_doc["result"] == "FAIL"
        and gate2_doc["verdict"] == "FAIL"
        and tgc.get("class1_fla_to_hla_34pos_verdict") == gate1_doc["result"]
        and tgc.get("class2_fla_drb_to_hla_21pos_verdict") == gate2_doc["verdict"]
        and tgc.get("solved_crystal_alleles_allowed") == list(SOLVED_ALLELE_ORDER)
        and tgc.get("extrapolated_predictors_used") == []
        and checksums_ok,
    )

    # 3. Cohort arithmetic & historical FHV-1 counts (65, 64, 65 -> 683 QC / 689 raw; 1,015 v4 records / 657 unique)
    coh = doc["expanded_6pathogen_cohort"]
    per_ant = {r["antigen_id"]: r for r in coh["per_antigen"]}
    sum_prev = sum(r["prev_v2_v3a_qc_sequences"] for r in coh["per_antigen"])
    sum_qc = sum(r["v4_qc_passed_sequences"] for r in coh["per_antigen"])
    sum_uniq = sum(r["v4_unique_variants"] for r in coh["per_antigen"])
    felv_gag_row = per_ant.get("FeLV_gag", {})
    check(
        "3. Cohort arithmetic & FHV-1 historical provenance exact (683 prev QC / 689 raw -> 1,015 records / 996 acc / 657 unique)",
        len(coh["per_antigen"]) == 12
        and sum_prev == 683
        and coh["prev_v2_v3a_qc_sequences_total"] == 683
        and coh["historical_v2_v3a_raw_records_total"] == 689
        and per_ant["FHV1_gB"]["prev_v2_v3a_qc_sequences"] == 65
        and per_ant["FHV1_gD"]["prev_v2_v3a_qc_sequences"] == 64
        and per_ant["FHV1_gC"]["prev_v2_v3a_qc_sequences"] == 65
        and sum_qc == 1015
        and coh["v4_qc_passed_sequences_total"] == 1015
        and coh["v4_distinct_accession_bases_total"] == 996
        and sum_uniq == 657
        and coh["v4_unique_variants_total"] == 657
        and felv_gag_row.get("v4_qc_passed_sequences") == 112
        and felv_gag_row.get("v4_unique_variants") == 80
        and felv_gag_row.get("variant_length_min_aa") == 459
        and felv_gag_row.get("variant_length_max_aa") == 518,
        f"sum_qc={sum_qc}, sum_uniq={sum_uniq}",
    )

    # 4. Holmes 2013 (n=12) exact carrier & uncovered cat identities
    live_holmes = load_holmes2013_summary(flapop_doc)
    stored_holmes = doc["holmes2013_carrier_accounting"]
    check(
        "4. Holmes 2013 (n=12) carrier identities exact (7/12 covered; uncovered = DSH1, DSH3, DSH4, DLH, Tonkinese; 0/12 FLAI-E*01801)",
        stored_holmes["covered_cat_ids"] == ["DSH2", "DSH5", "DSH7", "Himalayan", "Persian", "Savannah", "Siamese"]
        and stored_holmes["uncovered_cat_ids"] == ["DSH1", "DSH3", "DSH4", "DLH", "Tonkinese"]
        and stored_holmes["per_crystal_motif_carrier_cat_ids"]["FLAI-E*01801"] == []
        and stored_holmes["wilson_95ci"] == [0.3195, 0.8067]
        and stored_holmes["covered_cat_ids"] == live_holmes["covered_cat_ids"]
        and stored_holmes["uncovered_cat_ids"] == live_holmes["uncovered_cat_ids"],
        str(stored_holmes["uncovered_cat_ids"]),
    )

    # 5. IEDB evidence audit recomputed from iedb-feline-tcell-peptides.json
    live_iedb, _ = load_iedb_index(iedb_doc)
    stored_iedb = doc["iedb_evidence_audit"]
    check(
        "5. IEDB evidence boundaries exact (306 raw, 211 unique, 73 positive, 0/73 positive 9-mers, 72/73 empty MHC annotations)",
        stored_iedb["total_raw_iedb_records"] == 306
        and stored_iedb["unique_clean_peptides"] == 211
        and stored_iedb["positive_peptides_excluding_mouse_h2"] == 73
        and stored_iedb["positive_peptides_of_length_9aa"] == 0
        and stored_iedb["positive_peptides_with_empty_mhc_annotations"] == 72
        and stored_iedb == live_iedb,
        str(stored_iedb),
    )

    # 6. Exact panel cardinalities, all-12 antigens, all-3 crystal grooves, & FPV_VP2 100% coordinate vote fix
    pan18 = doc["pan_feline_6pathogen_reference_panels"]["compact_18peptide_B3_strict_locus_disjoint"]
    pan36 = doc["pan_feline_6pathogen_reference_panels"]["buffered_36peptide_B6_strict_locus_disjoint"]
    pan36_b = doc["pan_feline_6pathogen_reference_panels"]["buffered_36peptide_B6_allelic_toggle_allowed"]
    all_12_antigens = set(per_ant.keys())
    pan18_antigens = {r["antigen_id"] for r in pan18["peptides"]}
    pan36_antigens = {r["antigen_id"] for r in pan36["peptides"]}
    motifs_valid = all(
        match_empirical_fla_motifs(r["peptide"]) == r["matched_crystal_motifs"] and len(r["matched_crystal_motifs"]) >= 1
        for panel in (pan18, pan36, pan36_b)
        for r in panel["peptides"]
    )
    fpv_vp2_votes_100 = all(
        r["ref_pos_majority_vote_fraction"] == 1.0
        for panel in (pan18, pan36)
        for r in panel["peptides"]
        if r["antigen_id"] == "FPV_VP2"
    )
    grooves_per_path_ok = all(
        set(r["crystal_motifs_represented"]) == set(SOLVED_ALLELE_ORDER)
        and r["holmes2013_covered_cats_of_12"] == 7
        for panel in (pan18, pan36, pan36_b)
        for r in panel["per_pathogen_summary"]
    )
    check(
        "6. Exact panel cardinalities (18/18, 36/36), all 12 antigens, all 3 grooves, and FPV_VP2 100% coordinate vote alignment verified",
        pan18["selected_peptide_count_total"] == 18
        and len(pan18["peptides"]) == 18
        and pan36["selected_peptide_count_total"] == 36
        and len(pan36["peptides"]) == 36
        and pan36_b["selected_peptide_count_total"] == 36
        and len(pan36_b["peptides"]) == 36
        and pan18_antigens == all_12_antigens
        and pan36_antigens == all_12_antigens
        and motifs_valid
        and fpv_vp2_votes_100
        and grooves_per_path_ok,
    )

    # 7. Mode A reference non-overlap (>=9 aa separation) & Mode B locus disjointness across all 54 stored solutions
    nonoverlap_ok = True
    nonoverlap_msg = ""
    for pathogen in PATHOGEN_ORDER:
        for B in BUDGETS:
            bdoc = doc["pathogen_milp_benchmarks"][pathogen]["designs_by_budget"][f"B{B}"]
            for arm_key in ("mode_a_strict_locus_disjoint", "mode_b_allelic_toggle_allowed", "mode_a_cys_free_sensitivity"):
                sol = bdoc[arm_key]
                if not sol["feasible"]:
                    nonoverlap_ok = False
                    nonoverlap_msg = f"Infeasible {pathogen} B={B} {arm_key}"
                    break
                if len(sol["selected_peptides"]) != B or sol["selected_peptide_count"] != B:
                    nonoverlap_ok = False
                    nonoverlap_msg = f"Cardinality mismatch on {pathogen} B={B} {arm_key}: len={len(sol['selected_peptides'])}, count={sol['selected_peptide_count']}"
                    break
                if sol.get("mode") == "strict_locus_disjoint":
                    by_ant_a: dict[str, list[int]] = collections.defaultdict(list)
                    for r in sol["selected_peptides"]:
                        by_ant_a[r["antigen_id"]].append(r["ref_pos_1based"])
                    for aid, pos_list in by_ant_a.items():
                        sp = sorted(pos_list)
                        if any(sp[i + 1] - sp[i] < 9 for i in range(len(sp) - 1)):
                            nonoverlap_ok = False
                            nonoverlap_msg = f"Mode A overlap on {aid} B={B} {arm_key}: {sp}"
                else:
                    by_ant_b: dict[str, collections.Counter[int]] = collections.defaultdict(collections.Counter)
                    for r in sol["selected_peptides"]:
                        by_ant_b[r["antigen_id"]][r["ref_pos_1based"]] += 1
                    for aid, cnts in by_ant_b.items():
                        if any(v > 2 for v in cnts.values()):
                            nonoverlap_ok = False
                            nonoverlap_msg = f"Mode B >2 alleles at locus on {aid} B={B}"
                        loci_sorted = sorted(cnts.keys())
                        if any(loci_sorted[i + 1] - loci_sorted[i] < 9 for i in range(len(loci_sorted) - 1)):
                            nonoverlap_ok = False
                            nonoverlap_msg = f"Mode B shifted-locus overlap on {aid} B={B}: {loci_sorted}"
    check("7. Non-overlap & exact list-length cardinality verified across all 54 stored MILP solutions", nonoverlap_ok, nonoverlap_msg)

    # 8. Solver diagnostics, binary vs continuous variable accounting, & algebraic Z1*/Z2* <-> evaluation equivalence across all 54 solutions
    solver_ok = True
    solver_msg = ""
    for pathogen in PATHOGEN_ORDER:
        for B in BUDGETS:
            bdoc = doc["pathogen_milp_benchmarks"][pathogen]["designs_by_budget"][f"B{B}"]
            ma = bdoc["mode_a_strict_locus_disjoint"]
            mb = bdoc["mode_b_allelic_toggle_allowed"]
            mc = bdoc["mode_a_cys_free_sensitivity"]
            for label, sol in (("ModeA", ma), ("ModeB", mb), ("ModeACysFree", mc)):
                mdim = sol["milp_dimensions"]
                if (
                    mdim["n_binary_variables"] + mdim["n_continuous_variables"] != mdim["n_total_variables"]
                    or mdim["n_continuous_variables"] <= 0
                    or mdim["n_binary_variables"] <= 0
                ):
                    solver_ok = False
                    solver_msg = f"Variable accounting mismatch on {pathogen} B={B} {label}: {mdim}"
                    break
                sd = sol["solver_diagnostics"]
                if sd["options_passed"] != {"mip_rel_gap": 0.0}:
                    solver_ok = False
                    solver_msg = f"Invalid options {sd['options_passed']}"
                for st_key in ("stage1_primary_ge1hit_unique_variants", "stage2_secondary_ge2hit_distinct_loci", "stage3_tertiary_descriptive_tiebreaker"):
                    st = sd[st_key]
                    if (
                        st["status"] != 0
                        or st["mip_gap"] is None
                        or st["mip_dual_bound_max"] is None
                        or st["mip_gap"] > 1e-6
                        or abs(st["mip_dual_bound_max"] - st["maximization_objective_value"]) > 1e-4
                    ):
                        solver_ok = False
                        solver_msg = f"{pathogen} B={B} {label} {st_key} invalid diag: {st}"
                denom = float(mdim["integer_objective_denominator"])
                s1 = sd["stage1_primary_ge1hit_unique_variants"]
                s2 = sd["stage2_secondary_ge2hit_distinct_loci"]
                ev = sol["evaluation"]
                if (
                    s1["exact_integer_optimum"] < 0
                    or s2["exact_integer_optimum"] < 0
                    or abs(s1["maximization_objective_value"] - s1["exact_integer_optimum"]) > 1e-5
                    or abs(s2["maximization_objective_value"] - s2["exact_integer_optimum"]) > 1e-5
                    or abs((s1["exact_integer_optimum"] / denom) - ev["equal_antigen_mean_unique_variant_ge1_fraction"]) > 1.5e-4
                    or abs((s2["exact_integer_optimum"] / denom) - ev["equal_antigen_mean_unique_variant_ge2_disjoint_fraction"]) > 1.5e-4
                ):
                    solver_ok = False
                    solver_msg = f"Algebraic Z*/denom mismatch on {pathogen} B={B} {label}"
                # Verify per-antigen -> pooled sum & monotonicity invariants (0 <= ge2 <= ge1 <= total)
                pa_list = list(ev["per_antigen"].values())
                if (
                    sum(pa["unique_variants_ge1_hit"] for pa in pa_list) != ev["pooled_unique_variants_ge1_hit"]
                    or sum(pa["unique_variants_ge2_disjoint_hits"] for pa in pa_list) != ev["pooled_unique_variants_ge2_disjoint_hits"]
                    or sum(pa["raw_accessions_ge1_hit"] for pa in pa_list) != ev["pooled_raw_accessions_ge1_hit"]
                    or sum(pa["raw_accessions_ge2_disjoint_hits"] for pa in pa_list) != ev["pooled_raw_accessions_ge2_disjoint_hits"]
                    or any(
                        not (0 <= pa["unique_variants_ge2_disjoint_hits"] <= pa["unique_variants_ge1_hit"] <= pa["unique_variants_total"])
                        or not (0 <= pa["raw_accessions_ge2_disjoint_hits"] <= pa["raw_accessions_ge1_hit"] <= pa["raw_accessions_total"])
                        for pa in pa_list
                    )
                ):
                    solver_ok = False
                    solver_msg = f"Pooled/per-antigen evaluation tampered or inconsistent on {pathogen} B={B} {label}"
            z1_a = ma["solver_diagnostics"]["stage1_primary_ge1hit_unique_variants"]["exact_integer_optimum"]
            z1_b = mb["solver_diagnostics"]["stage1_primary_ge1hit_unique_variants"]["exact_integer_optimum"]
            z1_c = mc["solver_diagnostics"]["stage1_primary_ge1hit_unique_variants"]["exact_integer_optimum"]
            if not (z1_b >= z1_a >= z1_c):
                solver_ok = False
                solver_msg = f"{pathogen} B={B}: Z1* hierarchy violated ({z1_b}, {z1_a}, {z1_c})"
    check("8. All 54 MILP solutions pass variable accounting, null-safe gap=0, Z*/denom equivalence, and monotonicity checks", solver_ok, solver_msg)

    # 9. Cys-free sensitivity arm strictly contains 0 Cys residues
    cys_ok = all(
        "C" not in r["peptide"] and r["physicochemical"]["free_cys_count"] == 0
        for pathogen in PATHOGEN_ORDER
        for B in BUDGETS
        for r in doc["pathogen_milp_benchmarks"][pathogen]["designs_by_budget"][f"B{B}"]["mode_a_cys_free_sensitivity"]["selected_peptides"]
    )
    check("9. Cys-free sensitivity arm contains 0 free-Cys peptides across all 18 feasible solutions", cys_ok)

    # 10. Literature benchmark consistency & symmetric denominators
    lit = {r["study_id"]: r for r in doc["published_literature_benchmarks"]}
    check(
        "10. Published literature benchmarks verified with symmetric gated/ungated denominators (Chawla 2023: 0/11 FLAI-E*01801)",
        lit["Chawla_2023_PMC10773687"]["claimed_flai_e01801_compatible_n"] == 0
        and len(lit["Chawla_2023_PMC10773687"]["peptides"]) == 11
        and len(lit["Buonocore_2024_PMC10971392"]["peptides"]) == 3
        and "fiv_gag_plus_env_evaluation_gag_env_4_ungated" in lit["Michalka_2026_PMC13029239"]
        and "fiv_gag_plus_env_evaluation_gag_env_4_crystal_gated" in lit["Michalka_2026_PMC13029239"],
    )

    # 11. Unit regression tests for max_distinct_locus_disjoint_hits & align_and_project IUPAC ambiguity preservation
    rep_seq = "AAAAYVALQTDVLGGGGGGGGGGGGYVALQTDVLTTTT"
    same_locus_seq = "AAAARSAVEDLLFGGGGGGGGGGGGRSAIEDLLFTTTT"
    ov_seq = "AAAARSAVEDLLFIEDLLFTTTT"
    disj_seq = "AAAAYVALQTDVLGGGGGGGGGGLVANGNAAKTTTT"
    aln_test = make_qc_aligner()
    _, _, r_alpha, q0, q1, _, q2r_j = align_and_project(aln_test, "MKRSVJYVALQTDVL".replace("J", "L"), "MKRSVJYVALQTDVL")
    check(
        "11. Distinct-locus evaluator rejects single-peptide repeats & same-locus allelic pairs, and aligner preserves 'J' index 1:1",
        max_distinct_locus_disjoint_hits(rep_seq, [("loc1", ["YVALQTDVL"])]) == 1
        and max_distinct_locus_disjoint_hits(same_locus_seq, [("loc_fp", ["RSAVEDLLF", "RSAIEDLLF"])]) == 1
        and max_distinct_locus_disjoint_hits(ov_seq, [("locA", ["RSAVEDLLF"]), ("locB", ["AVEDLLFIE"])]) == 1
        and max_distinct_locus_disjoint_hits(disj_seq, [("locA", ["YVALQTDVL"]), ("locB", ["LVANGNAAK"])]) == 2
        and len(r_alpha) == 15
        and len(q2r_j) == 15
        and (q1 - q0) == 15,
    )

    # 12. Deterministic normalized LF Markdown-to-JSON synchronization check + null-safe gap renderer check
    expected_md = render_project2_v4_markdown(doc).replace("\r\n", "\n")
    actual_md = md_path.read_text(encoding="utf-8").replace("\r\n", "\n")
    doc_null_gap = json.loads(json.dumps(doc))
    doc_null_gap["pathogen_milp_benchmarks"]["FCoV"]["designs_by_budget"]["B3"]["mode_a_strict_locus_disjoint"]["solver_diagnostics"]["stage1_primary_ge1hit_unique_variants"]["mip_gap"] = None
    null_gap_md = render_project2_v4_markdown(doc_null_gap)
    check(
        "12. Programmatic Markdown report synchronized byte-for-byte (LF-normalized) with JSON & null-safe on missing mip_gap",
        actual_md == expected_md and "`n/a`" in null_gap_md,
        f"actual_len={len(actual_md)}, expected_len={len(expected_md)}",
    )

    # 13. Level-2 Cached 12-Antigen Sequence-Cohort & Full 54-Solution + Literature Evaluation Recount (when local cache/ exists)
    if CACHE_P2_V4.exists() and CACHE_FHV_FPV.exists():
        cat_doc = json.loads(PATHOGEN_CAT_PATH.read_text(encoding="utf-8"))
        fhv_fpv_raw = json.loads(CACHE_FHV_FPV.read_text(encoding="utf-8"))
        _, iedb_pos = load_iedb_index(iedb_doc)
        fcov23_g = parse_fcov23_paired_genomes(CACHE_P2_V4 / "fcov23_cyprus_PQ133176_195.gb")
        aligner = make_qc_aligner()
        by_path: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
        cand_lookup: dict[tuple[str, str], dict[str, Any]] = {}
        recount_qc_tot = 0
        recount_uniq_tot = 0
        for sp in ANTIGEN_SPECS:
            ab = build_antigen_cohort_and_candidates(sp, aligner, cat_doc, fcov23_g, fhv_fpv_raw, iedb_pos)
            recount_qc_tot += ab["qc_passed_sequences"]
            recount_uniq_tot += ab["unique_variants"]
            by_path[sp["pathogen"]].append(ab)
            for c in ab["candidates"]:
                cand_lookup[(sp["antigen_id"], c["peptide"])] = {k: v for k, v in c.items() if not k.startswith("_")}
        panel_recount_ok = (recount_qc_tot == 1015 and recount_uniq_tot == 657)
        recount_detail = ""
        for pkey in PATHOGEN_ORDER:
            for B in BUDGETS:
                bdoc = doc["pathogen_milp_benchmarks"][pkey]["designs_by_budget"][f"B{B}"]
                for arm_key in ("mode_a_strict_locus_disjoint", "mode_b_allelic_toggle_allowed", "mode_a_cys_free_sensitivity"):
                    sol = bdoc[arm_key]
                    peps = [r["peptide"] for r in sol["selected_peptides"]]
                    live_ev = evaluate_peptide_panel_on_pathogen(peps, by_path[pkey], live_holmes, fcov23_g)
                    if live_ev != sol["evaluation"]:
                        panel_recount_ok = False
                        recount_detail = f"Evaluation mismatch on {pkey} B={B} {arm_key}"
                        break
                    for r in sol["selected_peptides"]:
                        if cand_lookup.get((r["antigen_id"], r["peptide"])) != r:
                            panel_recount_ok = False
                            recount_detail = f"Peptide record mismatch on {r['antigen_id']} {r['peptide']}"
                            break
                if not panel_recount_ok:
                    break
            if not panel_recount_ok:
                break
        if panel_recount_ok:
            live_lit = evaluate_published_literature_benchmarks(by_path, live_holmes, fcov23_g)
            if live_lit != doc["published_literature_benchmarks"]:
                panel_recount_ok = False
                recount_detail = "Literature benchmark recount mismatch"
        check(
            "13. [Level-2 Cache Recount] All 12 cached antigen cohorts, all 54 MILP evaluations, per-peptide records, FCoV-23 & literature benchmarks match JSON byte-for-byte",
            panel_recount_ok,
            recount_detail or f"recount_qc={recount_qc_tot}, recount_uniq={recount_uniq_tot}",
        )

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    n_checks = 13 if (CACHE_P2_V4.exists() and CACHE_FHV_FPV.exists()) else 12
    print(f"\nSELFTEST PASSED ({n_checks}/{n_checks})")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Project 2 v4 — Pan-Feline 6-Pathogen Retrospective Sequence-Conservation & Empirical Crystal-Groove Set-Cover Benchmark"
    )
    ap.add_argument("--rebuild", action="store_true", help="Rebuild JSON dataset and Markdown report from local caches")
    ap.add_argument("--selftest", action="store_true", help="Run standalone offline/cached verification suite")
    ap.add_argument("--json-out", type=Path, default=DEFAULT_JSON_OUT)
    ap.add_argument("--md-out", type=Path, default=DEFAULT_MD_OUT)
    args = ap.parse_args()

    if args.rebuild:
        doc = build_project2_v4_dataset()
        write_lf_text(args.json_out, json.dumps(doc, indent=2))
        write_lf_text(args.md_out, render_project2_v4_markdown(doc))
        print(f"[OK] Wrote {args.json_out} and {args.md_out} in {doc['metadata']['runtime_seconds']:.2f}s")
        return selftest(args.json_out, args.md_out)

    if args.selftest:
        return selftest(args.json_out, args.md_out)

    ap.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
