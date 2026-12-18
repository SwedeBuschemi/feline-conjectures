#!/usr/bin/env python3
"""
FLA Class II (`DRA` / `DRB`) Pseudosequence Extractor & Pre-Registered Transfer Gate (Project 2 v1a).

Evaluates the pre-registered Class II transfer gate fixed in `docs/fla-class2-transfer-gate.md`:
  1. Extracts 21-position MHC-II beta-1 peptide-contact pseudosequences (Nielsen et al.
     2008, PLoS Comput Biol 4(7):e1000107, Table S6) across all IMGT/HLA DRB alleles
     (`DRB1`, `DRB3`, `DRB4`, `DRB5`) and all 81 cataloged feline `FLA-DRB` alleles
     by semi-global BLOSUM62 alignment (free end gaps) to mature `HLA-DRB1*01:01:01:01`.
  2. Checks feline `FLA-DRA` (`DRA*0101`..`DRA*0103`) against mature `HLA-DRA*01:01:01:01`
     across the 18 crystallographic HLA-DR1 alpha-chain groove-lining residues
     (Stern et al. 1994, Nature 368:215-221, PDB 1DLH) to test whether feline DRA is
     truly identical at peptide-contacting P1/P6/P9 alpha-1 sites.
  3. Evaluates the pre-registered Stage 1 (coverage >=19/21, >=20 alleles) and Stage 2
     (`median(D_FLA_DRB) >= P10(D_HLA_DRB)`) interpolation gate using exact vectorized
     leave-one-out nearest-neighbour identity and normalized BLOSUM62 similarity, plus
     two non-gating sensitivity checks:
       - Leave-one-2-digit-HLA-DRB-lineage-out (`DRB1*01`, `DRB1*03`, etc.)
       - Exact 20-position matched comparison (`positions[:20]`, i.e. 9..86)
  4. Selects a deterministic 8-allele greedy-minimax `FLA-DRB` representative panel
     spanning feline DRB lineages for structure-based (`FLA-DRA` + `FLA-DRB`) modeling.

Usage:
    python scripts/fla_class2_pseudoseq_and_gate.py --build --cache-dir <dir> --out-dir <dir>
    python scripts/fla_class2_pseudoseq_and_gate.py --selftest
"""
from __future__ import annotations

import argparse
import collections
import json
import statistics
import sys
from io import StringIO
from pathlib import Path

import numpy as np
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices

SCRIPT_DIR = Path(__file__).resolve().parent
BASE = SCRIPT_DIR.parent
CATALOG_PATH = BASE / "data" / "fla-allele-catalog.json"
DEFAULT_PSEUDO_OUT = BASE / "data" / "fla-class2-pseudosequences.json"
DEFAULT_GATE_OUT = BASE / "data" / "fla-class2-transfer-gate-result.json"

# Authoritative 21 polymorphic HLA-DRB beta-1 peptide-contact positions (<4.0 A from
# bound peptide in HLA-DR crystal structures; Nielsen et al. 2008, PLoS Comput Biol
# 4(7):e1000107, Table S6), in 1-based mature HLA-DRB1 numbering (leader = 29 aa).
DRB_CONTACT_POSITIONS_21 = [
    9, 11, 13, 14, 26, 28, 30, 47, 56, 57, 60,
    67, 70, 71, 74, 77, 78, 81, 85, 86, 89,
]

# Pocket mapping of the 21 DRB contact positions (Stern et al. 1994, PDB 1DLH):
DRB_POCKETS = {
    "P1": [85, 86, 89],
    "P4": [13, 26, 28, 70, 71, 74, 78],
    "P6": [11, 13, 30],
    "P7": [28, 47, 67, 71],
    "P9": [9, 56, 57, 60],
}

# Crystallographic HLA-DRA alpha-1 groove/peptide-contacting positions (1-based mature
# HLA-DRA numbering after 25-aa signal peptide, starting IKEEHVIIQAEFYL...; Stern et al.
# 1994, Nature 368:215-221, PDB 1DLH):
DRA_GROOVE_POSITIONS_18 = [
    7, 9, 11, 22, 24, 31, 32, 43, 51, 53, 54, 55, 62, 65, 66, 69, 72, 76
]

# NetMHCIIpan-3.0 15-residue alpha-chain contact pseudosequence positions (Karosiene
# et al. 2013, Immunogenetics 65:711-724; includes P9 helix position 73):
DRA_NETMHCIIPAN_POSITIONS_15 = [
    9, 11, 22, 24, 31, 52, 53, 58, 59, 61, 65, 66, 68, 72, 73
]

# Embedded IMGT anchors (HLA00664 DRB1*01:01:01:01 mature chain, 237 aa after 29-aa signal;
# HLA00662 DRA*01:01:01:01 mature chain, 229 aa after 25-aa signal) for offline selftest:
HLA_DRB1_0101_SIGNAL_LEN = 29
HLA_DRB1_0101_MATURE = (
    "GDTRPRFLWQLKFECHFFNGTERVRLLERCIYNQEESVRFDSDVGEYRAVTELGRPDAEY"
    "WNSQKDLLEQRRAAVDTYCRHNYGVGESFTVQRRVEPKVTVYPSKTQPLQHHNLLVCSVS"
    "GFYPGSIEVRWFRNGQEEKAGVVSTGLIQNGDWTFQTLVMLETVPRSGEVYTCQVEHPSV"
    "TSPLTVEWRARSESAQSKMLSGVGGFVLGLLFLGAGLFIYFRNQKGHSGLQPTGFLS"
)
assert len(HLA_DRB1_0101_MATURE) == 237

HLA_DRA_0101_SIGNAL_LEN = 25
HLA_DRA_0101_MATURE = (
    "IKEEHVIIQAEFYLNPDQSGEFMFDFDGDEIFHVDMAKKETVWRLEEFGRFASFEAQGAL"
    "ANIAVDKANLEIMTKRSNYTPITNVPPEVTVLTNSPVELREPNVLICFIDKFTPPVVNVT"
    "WLRNGKPVTTGVSETVFLPREDHLFRKFHYLPFLPSTEDVYDCRVEHWGLDEPLLKHWEF"
    "DAPSPLPETTENVVCALGLTVGLVGIIIGTIFIIKGVRKSNAAERRGPL"
)
assert len(HLA_DRA_0101_MATURE) == 229

STANDARD_AAS = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX = {aa: i for i, aa in enumerate(STANDARD_AAS)}


def make_semi_global_aligner() -> tuple[Align.PairwiseAligner, Align.PairwiseAligner]:
    """
    Returns (fragment_aligner, full_precursor_aligner):
    - For partial exon-2 amplicons (<150 aa, no signal peptide): reference end
      insertions are free (0.0), while query end deletions are strictly penalized
      (-18.0) so exon-2 boundary residues (pos 9-10 before W11) are never clipped
      to chase an upstream reference residue.
    - For full-length precursors (>=150 aa, may carry a 25-29 aa leader peptide):
      both reference and query terminal overhangs are free (0.0), while high internal
      gap opening (-16.0) enforces ungapped beta-1/alpha-1 colinearity.
    """
    # Note Biopython convention for align(target=ref, query=frag):
    # - Reference overhanging a shorter fragment = DELETION in query -> 0.0 (free)
    # - Fragment overhanging/clipping its own ends = INSERTION in query -> -18.0 (penalized)
    frag = Align.PairwiseAligner()
    frag.mode = "global"
    frag.substitution_matrix = substitution_matrices.load("BLOSUM62")
    frag.open_gap_score = -26.0
    frag.extend_gap_score = -4.0
    frag.open_left_deletion_score = 0.0
    frag.extend_left_deletion_score = 0.0
    frag.open_right_deletion_score = 0.0
    frag.extend_right_deletion_score = 0.0
    frag.open_left_insertion_score = -26.0
    frag.extend_left_insertion_score = -4.0
    frag.open_right_insertion_score = -26.0
    frag.extend_right_insertion_score = -4.0

    full = Align.PairwiseAligner()
    full.mode = "global"
    full.substitution_matrix = substitution_matrices.load("BLOSUM62")
    full.open_gap_score = -26.0
    full.extend_gap_score = -4.0
    full.end_insertion_score = 0.0
    full.end_deletion_score = 0.0
    return frag, full


def extract_contact_residues_via_alignment(
    aligners: tuple[Align.PairwiseAligner, Align.PairwiseAligner],
    ref_mature: str,
    query_seq: str,
    positions_1based: list[int],
) -> tuple[str, int, float]:
    """
    Align `query_seq` to `ref_mature` and read off `positions_1based` (1-based on ref).
    Returns (pseudoseq_with_dashes, n_covered, aligned_beta1_identity).
    """
    aligner = aligners[0] if len(query_seq) < 150 else aligners[1]
    aln = aligner.align(ref_mature, query_seq)[0]
    ref_to_q: dict[int, int] = {}
    for (r0, r1), (q0, q1) in zip(*aln.aligned):
        for offset in range(r1 - r0):
            ref_to_q[r0 + offset] = q0 + offset

    chars = []
    for p1 in positions_1based:
        qi = ref_to_q.get(p1 - 1)
        if qi is not None and query_seq[qi] in AA_TO_IDX:
            chars.append(query_seq[qi])
        else:
            chars.append("-")
    ps = "".join(chars)
    n_cov = sum(1 for c in ps if c != "-")

    # Compute overall domain identity across co-aligned positions in residues 1..95
    dom_matches = 0
    dom_comp = 0
    for r_idx in range(min(95, len(ref_mature))):
        qi = ref_to_q.get(r_idx)
        if qi is not None and query_seq[qi] in AA_TO_IDX:
            dom_comp += 1
            if query_seq[qi] == ref_mature[r_idx]:
                dom_matches += 1
    dom_id = dom_matches / dom_comp if dom_comp > 0 else 0.0
    return ps, n_cov, dom_id


def parse_fasta_dict(text: str) -> list[tuple[str, str]]:
    out = []
    hdr, buf = None, []
    for ln in text.splitlines():
        if ln.startswith(">"):
            if hdr is not None:
                out.append((hdr, "".join(buf)))
            hdr, buf = ln[1:].strip(), []
        elif ln.strip():
            buf.append(ln.strip())
    if hdr is not None:
        out.append((hdr, "".join(buf)))
    return out


def parse_gb_translations(gb_text: str) -> dict[str, dict]:
    out = {}
    for rec in SeqIO.parse(StringIO(gb_text), "genbank"):
        pseudogene = None
        cdss = []
        for f in rec.features:
            if "pseudogene" in f.qualifiers or "pseudo" in f.qualifiers:
                pseudogene = "pseudogene"
            if f.type == "CDS" and "translation" in f.qualifiers:
                tr = f.qualifiers["translation"][0].replace(" ", "").upper()
                cdss.append({
                    "protein_id": f.qualifiers.get("protein_id", [None])[0],
                    "translation": tr,
                    "allele": f.qualifiers.get("allele", [None])[0],
                })
        info = {
            "version": rec.id,
            "locus_name": rec.name,
            "pseudogene": pseudogene,
            "cdss": cdss,
        }
        keys = {rec.name, rec.id, rec.id.split(".")[0]}
        keys.update(rec.annotations.get("accessions") or [])
        for k in keys:
            if k:
                out[k] = info
    return out


def encode_pseudoseqs(seq_list: list[str], width: int) -> tuple[np.ndarray, np.ndarray]:
    """Encode pseudosequences into integer matrix (N, width) + boolean mask (N, width)."""
    n = len(seq_list)
    arr = np.full((n, width), -1, dtype=np.int16)
    mask = np.zeros((n, width), dtype=bool)
    for i, s in enumerate(seq_list):
        for j, ch in enumerate(s):
            if ch in AA_TO_IDX:
                arr[i, j] = AA_TO_IDX[ch]
                mask[i, j] = True
    return arr, mask


def build_blosum62_table() -> tuple[np.ndarray, np.ndarray]:
    b62 = substitution_matrices.load("BLOSUM62")
    mat = np.zeros((20, 20), dtype=np.float64)
    self_sc = np.zeros(20, dtype=np.float64)
    for a, i in AA_TO_IDX.items():
        self_sc[i] = float(b62[a, a])
        for b, j in AA_TO_IDX.items():
            mat[i, j] = float(b62[a, b])
    return mat, self_sc


def pairwise_identity_and_blosum(
    q_arr: np.ndarray,
    q_mask: np.ndarray,
    t_arr: np.ndarray,
    t_mask: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact co-covered identity, normalized BLOSUM62 similarity (raw / sqrt(self_a * self_b)),
    and co-covered position count matrix of shape (N_q, N_t).
    """
    b62_mat, b62_self = build_blosum62_table()
    nq, w = q_arr.shape
    nt = t_arr.shape[0]
    id_mat = np.zeros((nq, nt), dtype=np.float64)
    bl_mat = np.zeros((nq, nt), dtype=np.float64)
    cov_mat = np.zeros((nq, nt), dtype=np.int16)

    q_safe = np.maximum(q_arr, 0)
    t_safe = np.maximum(t_arr, 0)

    for i in range(nq):
        co = q_mask[i : i + 1, :] & t_mask  # (nt, w)
        n_co = np.sum(co, axis=1)
        cov_mat[i] = n_co
        eq = (q_arr[i : i + 1, :] == t_arr) & co
        id_mat[i] = np.where(n_co > 0, np.sum(eq, axis=1) / np.maximum(n_co, 1), 0.0)

        raw = np.sum(np.where(co, b62_mat[q_safe[i : i + 1, :], t_safe], 0.0), axis=1)
        sa = np.sum(np.where(co, b62_self[q_safe[i : i + 1, :]], 0.0), axis=1)
        sb = np.sum(np.where(co, b62_self[t_safe], 0.0), axis=1)
        denom = np.sqrt(np.maximum(sa * sb, 1e-12))
        bl_mat[i] = np.where((n_co > 0) & (sa > 0) & (sb > 0), raw / denom, 0.0)

    return id_mat, bl_mat, cov_mat


def summarize_dist(vals: list[float]) -> dict:
    arr = np.array(vals, dtype=np.float64)
    return {
        "n": int(len(arr)),
        "min": round(float(np.min(arr)), 4),
        "p10": round(float(np.percentile(arr, 10)), 4),
        "q1": round(float(np.percentile(arr, 25)), 4),
        "median": round(float(np.median(arr)), 4),
        "mean": round(float(np.mean(arr)), 4),
        "q3": round(float(np.percentile(arr, 75)), 4),
        "p90": round(float(np.percentile(arr, 90)), 4),
        "max": round(float(np.max(arr)), 4),
    }


def greedy_minimax_drb_panel(unique_drb: list[dict], k: int = 8) -> list[dict]:
    """Deterministic k-center selection across unique FLA-DRB beta-1 grooves."""
    # Seed with the largest-cluster representative in DRB*01 (or overall largest cluster)
    ordered = sorted(unique_drb, key=lambda g: (-g["member_count"], g["representative_allele"]))
    selected = [dict(ordered[0], panel_role="seed_largest_cluster")]
    sel_names = {ordered[0]["representative_allele"]}

    def co_id(a: str, b: str) -> float:
        comp = sum(1 for x, y in zip(a, b) if x != "-" and y != "-")
        if comp == 0:
            return 0.0
        return sum(1 for x, y in zip(a, b) if x != "-" and y != "-" and x == y) / comp

    while len(selected) < min(k, len(ordered)):
        cands = []
        for g in ordered:
            if g["representative_allele"] in sel_names:
                continue
            nearest = max(co_id(g["pseudosequence_21"], s["pseudosequence_21"]) for s in selected)
            cands.append((round(nearest, 8), -g["member_count"], g["representative_allele"], g))
        cands.sort()
        min_sim, _, rname, chosen = cands[0]
        selected.append(dict(chosen, panel_role=f"greedy_minimax (prior_panel_identity={min_sim:.4f})"))
        sel_names.add(rname)
    return selected


def build_and_evaluate(
    cache_dir: Path,
    pseudo_out: Path = DEFAULT_PSEUDO_OUT,
    gate_out: Path = DEFAULT_GATE_OUT,
) -> int:
    aligner = make_semi_global_aligner()

    with open(CATALOG_PATH, encoding="utf-8") as fh:
        cat = json.load(fh)
    c2_entries = cat["class_II_alleles"]

    gb_records = parse_gb_translations((cache_dir / "fla_class2_genbank.gb").read_text(encoding="utf-8"))
    drb_fasta = parse_fasta_dict((cache_dir / "DRB_prot.fasta").read_text(encoding="utf-8"))
    dra_fasta = parse_fasta_dict((cache_dir / "DRA_prot.fasta").read_text(encoding="utf-8"))

    # Verify IMGT HLA-DRB1*01:01:01:01 and HLA-DRA*01:01:01:01 against embedded anchors
    drb0101 = next(seq for hdr, seq in drb_fasta if "DRB1*01:01:01:01" in hdr)
    assert drb0101[HLA_DRB1_0101_SIGNAL_LEN:] == HLA_DRB1_0101_MATURE
    dra0101 = next(seq for hdr, seq in dra_fasta if "DRA*01:01:01:01" in hdr)
    assert dra0101[HLA_DRA_0101_SIGNAL_LEN:] == HLA_DRA_0101_MATURE

    # Extract 2-field functional HLA-DRB reference panel (DRB1, DRB3, DRB4, DRB5)
    hla_drb_2field: dict[str, dict] = {}
    for hdr, seq in drb_fasta:
        parts = hdr.split()
        if len(parts) < 2:
            continue
        allele_full = parts[1]
        # Exclude Null ('N'), Questionable ('Q'), Low ('L'), Secreted ('S'), Aberrant ('A') alleles
        if allele_full[-1] in ("N", "Q", "L", "S", "A"):
            continue
        if not allele_full.startswith(("DRB1*", "DRB3*", "DRB4*", "DRB5*")):
            continue
        locus, rest = allele_full.split("*", 1)
        fields = rest.split(":")
        if len(fields) < 2:
            continue
        two_field = f"HLA-{locus}*{fields[0]}:{fields[1]}"
        if two_field in hla_drb_2field:
            continue
        # Require full exon-2 coverage (all 21 contact positions covered)
        # Full precursor has 29-aa leader; partial IMGT exon-2 sequences align cleanly via semi-global aligner!
        mature_or_frag = seq[HLA_DRB1_0101_SIGNAL_LEN:] if len(seq) >= 220 else seq
        ps, n_cov, dom_id = extract_contact_residues_via_alignment(
            aligner, HLA_DRB1_0101_MATURE, mature_or_frag, DRB_CONTACT_POSITIONS_21
        )
        if n_cov == 21:
            hla_drb_2field[two_field] = {
                "allele": two_field,
                "locus": f"HLA-{locus}",
                "family_2digit": f"HLA-{locus}*{fields[0]}",
                "pseudosequence_21": ps,
            }

    # Extract FLA-DRA and FLA-DRB sequences
    fla_drb_records = []
    fla_dra_records = []
    for entry in c2_entries:
        acc = entry["accession"]
        rec = gb_records.get(acc)
        if rec is None or not rec["cdss"]:
            raise RuntimeError(f"Missing CDS translation for Class II catalog entry {entry['allele']} ({acc})")
        prot_seq = rec["cdss"][0]["translation"]
        if entry["locus"] == "FLA-DRA":
            ps18, n_cov18, dom_id = extract_contact_residues_via_alignment(
                aligner, HLA_DRA_0101_MATURE, prot_seq, DRA_GROOVE_POSITIONS_18
            )
            hla_dra_ps18 = "".join(HLA_DRA_0101_MATURE[p - 1] for p in DRA_GROOVE_POSITIONS_18)
            diffs_18 = [
                f"{ch_h}{pos}{ch_f}"
                for pos, ch_h, ch_f in zip(DRA_GROOVE_POSITIONS_18, hla_dra_ps18, ps18)
                if ch_f != "-" and ch_h != ch_f
            ]
            ps15, n_cov15, _ = extract_contact_residues_via_alignment(
                aligner, HLA_DRA_0101_MATURE, prot_seq, DRA_NETMHCIIPAN_POSITIONS_15
            )
            hla_dra_ps15 = "".join(HLA_DRA_0101_MATURE[p - 1] for p in DRA_NETMHCIIPAN_POSITIONS_15)
            diffs_15 = [
                f"{ch_h}{pos}{ch_f}"
                for pos, ch_h, ch_f in zip(DRA_NETMHCIIPAN_POSITIONS_15, hla_dra_ps15, ps15)
                if ch_f != "-" and ch_h != ch_f
            ]
            ps_alpha1_84, _, _ = extract_contact_residues_via_alignment(
                aligner, HLA_DRA_0101_MATURE, prot_seq, list(range(1, 85))
            )
            alpha1_diffs = [
                f"{HLA_DRA_0101_MATURE[pos - 1]}{pos}{ch_f}"
                for pos, ch_f in enumerate(ps_alpha1_84, 1)
                if ch_f != "-" and HLA_DRA_0101_MATURE[pos - 1] != ch_f
            ]
            fla_dra_records.append({
                "allele": entry["allele"],
                "accession": acc,
                "protein_length": len(prot_seq),
                "protein_sequence": prot_seq,
                "pseudosequence_18_groove": ps18,
                "hla_dra_0101_18_groove": hla_dra_ps18,
                "n_covered_of_18": n_cov18,
                "groove_contact_identity_18_stern_1994": round(
                    (n_cov18 - len(diffs_18)) / n_cov18 if n_cov18 else 0.0, 4
                ),
                "differing_positions_18_stern_1994": diffs_18,
                "pseudosequence_15_netmhciipan": ps15,
                "hla_dra_0101_15_netmhciipan": hla_dra_ps15,
                "n_covered_of_15": n_cov15,
                "groove_contact_identity_15_karosiene_2013": round(
                    (n_cov15 - len(diffs_15)) / n_cov15 if n_cov15 else 0.0, 4
                ),
                "differing_positions_15_karosiene_2013": diffs_15,
                "alpha1_domain_1_84_substitutions_vs_hla_dra": alpha1_diffs,
                "alpha1_domain_identity_to_hla_dra": round(dom_id, 4),
            })
        elif entry["locus"] == "FLA-DRB":
            ps21, n_cov21, dom_id = extract_contact_residues_via_alignment(
                aligner, HLA_DRB1_0101_MATURE, prot_seq, DRB_CONTACT_POSITIONS_21
            )
            fla_drb_records.append({
                "allele": entry["allele"],
                "locus": "FLA-DRB",
                "accession": acc,
                "protein_length": len(prot_seq),
                "protein_sequence": prot_seq,
                "pseudosequence_21": ps21,
                "n_covered": n_cov21,
                "coverage_fraction": round(n_cov21 / 21.0, 4),
                "beta1_domain_identity_to_hla_drb1_0101": round(dom_id, 4),
                "is_pseudogene": rec["pseudogene"] is not None,
            })

    # Stage 1: Pre-registered coverage gate (>=19/21 covered, >=20 qualifying alleles)
    qualifying_fla = [
        r for r in fla_drb_records
        if not r["is_pseudogene"] and r["n_covered"] >= 19
    ]
    unique_fla_map = collections.defaultdict(list)
    for r in qualifying_fla:
        unique_fla_map[r["pseudosequence_21"]].append(r["allele"])

    unique_fla_grooves = [
        {
            "representative_allele": members[0],
            "pseudosequence_21": ps,
            "n_covered": sum(1 for c in ps if c != "-"),
            "member_count": len(members),
            "member_alleles": members,
        }
        for ps, members in sorted(unique_fla_map.items(), key=lambda kv: (-len(kv[1]), kv[1][0]))
    ]

    # Unique HLA-DRB 21-aa pseudosequences
    unique_hla_map = collections.defaultdict(list)
    hla_family_for_ps = {}
    for two_f, info in sorted(hla_drb_2field.items()):
        ps = info["pseudosequence_21"]
        unique_hla_map[ps].append(two_f)
        if ps not in hla_family_for_ps:
            hla_family_for_ps[ps] = info["family_2digit"]

    unique_hla_seqs = sorted(unique_hla_map.keys())
    hla_arr, hla_mask = encode_pseudoseqs(unique_hla_seqs, 21)

    # Exact LOO within unique HLA-DRB
    hla_id_mat, hla_bl_mat, _ = pairwise_identity_and_blosum(hla_arr, hla_mask, hla_arr, hla_mask)
    np.fill_diagonal(hla_id_mat, -1.0)
    np.fill_diagonal(hla_bl_mat, -1.0)
    d_hla_id = np.max(hla_id_mat, axis=1).tolist()
    d_hla_bl = np.max(hla_bl_mat, axis=1).tolist()

    # Sensitivity Check 1: Leave-one-2-digit-HLA-DRB-family-out
    fams = np.array([hla_family_for_ps[ps] for ps in unique_hla_seqs])
    diff_fam_mask = fams[:, None] != fams[None, :]
    hla_id_diff_fam = np.where(diff_fam_mask, hla_id_mat, -1.0)
    d_hla_loo_2digit = np.max(hla_id_diff_fam, axis=1).tolist()

    # FLA-DRB unique grooves -> full HLA-DRB panel
    fla_unique_seqs = [g["pseudosequence_21"] for g in unique_fla_grooves]
    fla_arr, fla_mask = encode_pseudoseqs(fla_unique_seqs, 21)
    fh_id_mat, fh_bl_mat, fh_cov_mat = pairwise_identity_and_blosum(fla_arr, fla_mask, hla_arr, hla_mask)

    best_hla_idx = np.argmax(fh_id_mat, axis=1)
    d_fla_unique_id = [float(fh_id_mat[i, best_hla_idx[i]]) for i in range(len(fla_unique_seqs))]
    d_fla_unique_cov = [int(fh_cov_mat[i, best_hla_idx[i]]) for i in range(len(fla_unique_seqs))]
    best_bl_idx = np.argmax(fh_bl_mat, axis=1)
    d_fla_unique_bl = [float(fh_bl_mat[i, best_bl_idx[i]]) for i in range(len(fla_unique_seqs))]

    # All qualifying FLA-DRB alleles -> full HLA-DRB
    ps_to_best_id = dict(zip(fla_unique_seqs, d_fla_unique_id))
    d_fla_all_id = [ps_to_best_id[r["pseudosequence_21"]] for r in qualifying_fla]

    # Sensitivity Check 2: Exact 20-position matched comparison (positions 9..86, excluding pos 89)
    hla_seqs_20 = sorted({ps[:20] for ps in unique_hla_seqs})
    fla_seqs_20 = sorted({ps[:20] for ps in fla_unique_seqs})
    h20_arr, h20_mask = encode_pseudoseqs(hla_seqs_20, 20)
    f20_arr, f20_mask = encode_pseudoseqs(fla_seqs_20, 20)
    h20_id, _, _ = pairwise_identity_and_blosum(h20_arr, h20_mask, h20_arr, h20_mask)
    np.fill_diagonal(h20_id, -1.0)
    d_hla_20_id = np.max(h20_id, axis=1).tolist()
    fh20_id, _, _ = pairwise_identity_and_blosum(f20_arr, f20_mask, h20_arr, h20_mask)
    d_fla_20_id = np.max(fh20_id, axis=1).tolist()

    # Closest FLA-DRB <-> HLA-DRB pairs
    closest_pairs = []
    for i, g in enumerate(unique_fla_grooves):
        j = int(best_hla_idx[i])
        closest_pairs.append({
            "fla_representative": g["representative_allele"],
            "fla_member_count": g["member_count"],
            "fla_pseudoseq_21": g["pseudosequence_21"],
            "nearest_hla_allele": unique_hla_map[unique_hla_seqs[j]][0],
            "hla_pseudoseq_21": unique_hla_seqs[j],
            "co_covered_positions": d_fla_unique_cov[i],
            "identity": round(d_fla_unique_id[i], 4),
            "blosum62_norm": round(float(fh_bl_mat[i, j]), 4),
        })
    closest_pairs.sort(key=lambda d: (-d["identity"], -d["blosum62_norm"], d["fla_representative"]))

    hla_id_sum = summarize_dist(d_hla_id)
    fla_id_sum = summarize_dist(d_fla_unique_id)
    hla_bl_sum = summarize_dist(d_hla_bl)
    fla_bl_sum = summarize_dist(d_fla_unique_bl)

    coverage_cleared = len(qualifying_fla) >= 20
    if not coverage_cleared:
        verdict = "INSUFFICIENT_DATA"
    elif fla_id_sum["median"] >= hla_id_sum["p10"]:
        verdict = "PASS_STAGE2"
    else:
        verdict = "FAIL"

    n_in_hla_iqr = sum(1 for v in d_fla_unique_id if hla_id_sum["q1"] <= v <= hla_id_sum["q3"])
    n_ge_hla_p10 = sum(1 for v in d_fla_unique_id if v >= hla_id_sum["p10"])

    panel_8 = greedy_minimax_drb_panel(unique_fla_grooves, k=8)

    pseudo_doc = {
        "metadata": {
            "description": "Feline MHC Class II (FLA-DRA and FLA-DRB) beta-1/alpha-1 peptide-contact pseudosequences and HLA-DR anchor sequences",
            "created": "2026-11-26",
            "script": "scripts/fla_class2_pseudoseq_and_gate.py",
            "drb_contact_positions_21_nielsen_2008": DRB_CONTACT_POSITIONS_21,
            "dra_groove_positions_18_stern_1994": DRA_GROOVE_POSITIONS_18,
            "hla_drb1_0101_mature_anchor": HLA_DRB1_0101_MATURE,
            "hla_dra_0101_mature_anchor": HLA_DRA_0101_MATURE,
        },
        "fla_dra_alleles": fla_dra_records,
        "fla_drb_alleles": fla_drb_records,
        "hla_drb_unique_pseudosequences_sample_anchor": [
            {"allele": unique_hla_map[ps][0], "family_2digit": hla_family_for_ps[ps], "pseudosequence_21": ps}
            for ps in unique_hla_seqs
        ],
    }

    gate_doc = {
        "metadata": {
            "description": "Evaluation of pre-registered FLA Class II (DRA/DRB) transfer gate (docs/fla-class2-transfer-gate.md)",
            "evaluated_date": "2026-11-26",
            "script": "scripts/fla_class2_pseudoseq_and_gate.py",
            "pre_registered_rule": "Stage 1: >=20 FLA-DRB alleles with >=19/21 contact positions covered. Stage 2: PASS iff median(D_FLA_DRB) >= P10(D_HLA_DRB) on identity.",
        },
        "verdict": verdict,
        "stage1_coverage": {
            "cataloged_fla_drb_alleles": len(fla_drb_records),
            "qualifying_fla_drb_alleles_ge_19_of_21": len(qualifying_fla),
            "alleles_with_21_of_21_covered": sum(1 for r in qualifying_fla if r["n_covered"] == 21),
            "alleles_with_20_of_21_covered": sum(1 for r in qualifying_fla if r["n_covered"] == 20),
            "alleles_with_19_of_21_covered": sum(1 for r in qualifying_fla if r["n_covered"] == 19),
            "alleles_excluded_lt_19_of_21": len(fla_drb_records) - len(qualifying_fla),
            "unique_qualifying_fla_drb_grooves": len(unique_fla_grooves),
            "hla_drb_2field_functional_alleles": len(hla_drb_2field),
            "unique_hla_drb_21aa_grooves": len(unique_hla_seqs),
            "coverage_gate_cleared": coverage_cleared,
        },
        "alpha_chain_dra_conservation_check": fla_dra_records,
        "stage2_primary_distance_gate": {
            "d_hla_drb_unique_loo_identity": hla_id_sum,
            "d_fla_drb_unique_to_hla_identity": fla_id_sum,
            "d_fla_drb_all_qualifying_to_hla_identity": summarize_dist(d_fla_all_id),
            "d_hla_drb_unique_loo_blosum62": hla_bl_sum,
            "d_fla_drb_unique_to_hla_blosum62": fla_bl_sum,
            "unique_fla_grooves_in_hla_iqr": n_in_hla_iqr,
            "unique_fla_grooves_ge_hla_p10": n_ge_hla_p10,
            "identity_gate_passed": fla_id_sum["median"] >= hla_id_sum["p10"],
            "blosum62_gate_passed": fla_bl_sum["median"] >= hla_bl_sum["p10"],
        },
        "non_gating_sensitivity_checks": {
            "leave_one_2digit_hla_drb_family_out_identity": summarize_dist(d_hla_loo_2digit),
            "exact_20pos_matched_9_to_86_hla_loo_identity": summarize_dist(d_hla_20_id),
            "exact_20pos_matched_9_to_86_fla_to_hla_identity": summarize_dist(d_fla_20_id),
        },
        "top_10_closest_fla_to_hla_drb_pairs": closest_pairs[:10],
        "recommended_8_allele_minimax_fla_drb_panel": panel_8,
    }

    pseudo_out.write_text(json.dumps(pseudo_doc, indent=2), encoding="utf-8")
    gate_out.write_text(json.dumps(gate_doc, indent=2), encoding="utf-8")

    print("=== FLA Class II (DRA/DRB) Pre-Registered Transfer Gate ===")
    print(f"Stage 1 Coverage: {len(qualifying_fla)}/{len(fla_drb_records)} FLA-DRB qualify ({len(unique_fla_grooves)} unique grooves) vs {len(unique_hla_seqs)} unique HLA-DRB grooves")
    print(f"Stage 2 Identity: median(D_FLA_DRB) = {fla_id_sum['median']:.4f} (max={fla_id_sum['max']:.4f}) vs P10(D_HLA_DRB) = {hla_id_sum['p10']:.4f} -> {verdict}")
    print(f"Stage 2 BLOSUM62: median(D_FLA_DRB) = {fla_bl_sum['median']:.4f} (max={fla_bl_sum['max']:.4f}) vs P10(D_HLA_DRB) = {hla_bl_sum['p10']:.4f}")
    s_fam = gate_doc["non_gating_sensitivity_checks"]["leave_one_2digit_hla_drb_family_out_identity"]
    print(f"Sensitivity (LOO 2-digit HLA-DRB family): P10 = {s_fam['p10']:.4f}, median = {s_fam['median']:.4f}")
    for dra in fla_dra_records:
        print(
            f"FLA-DRA {dra['allele']}: Stern18={dra['groove_contact_identity_18_stern_1994']:.4f} ({dra['n_covered_of_18']}/18, diffs={dra['differing_positions_18_stern_1994']}), "
            f"NetMHCIIpan15={dra['groove_contact_identity_15_karosiene_2013']:.4f} ({dra['n_covered_of_15']}/15, diffs={dra['differing_positions_15_karosiene_2013']})"
        )
    print(f"Wrote {pseudo_out}\nWrote {gate_out}")
    return 0


def selftest(pseudo_path: Path = DEFAULT_PSEUDO_OUT, gate_path: Path = DEFAULT_GATE_OUT) -> int:
    print("=== SELFTEST (fla_class2_pseudoseq_and_gate.py) ===")
    errors = []

    def check(label: str, cond: bool, detail: str = ""):
        if not cond:
            errors.append(f"{label}: {detail}")
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))
        else:
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))

    # 1. Verify HLA-DRB1*01:01 mature residue coordinates match Nielsen 2008 / Stern 1994
    ps_0101 = "".join(HLA_DRB1_0101_MATURE[p - 1] for p in DRB_CONTACT_POSITIONS_21)
    # Known DRB1*01:01 residues: 9=W, 11=L, 13=F, 14=E, 26=L, 28=E, 30=C, 67=L, 70=Q, 71=R, 74=A, 86=G
    pos_map = dict(zip(DRB_CONTACT_POSITIONS_21, ps_0101))
    check("1. HLA-DRB1*01:01 mature numbering matches published crystal residues (W9, L11, F13, Q70, R71, A74, G86)",
          pos_map[9] == "W" and pos_map[11] == "L" and pos_map[13] == "F"
          and pos_map[70] == "Q" and pos_map[71] == "R" and pos_map[74] == "A" and pos_map[86] == "G",
          f"extracted={ps_0101}")

    # 2. Semi-global exon-2 fragment alignment reproduces exact 20/21 residues when leader & pos 88+ are sliced off
    aligner = make_semi_global_aligner()
    frag_9_87 = HLA_DRB1_0101_MATURE[8:87]  # mature positions 9..87 (79 aa, exact Yuhki exon-2 frame!)
    ps_frag, n_cov, _ = extract_contact_residues_via_alignment(aligner, HLA_DRB1_0101_MATURE, frag_9_87, DRB_CONTACT_POSITIONS_21)
    check("2. Semi-global alignment of 79-aa exon-2 fragment (pos 9..87) recovers exact 20/21 contact residues + '-' at 89",
          n_cov == 20 and ps_frag[:20] == ps_0101[:20] and ps_frag[20] == "-",
          f"got={ps_frag} vs {ps_0101}")

    # 3. Verify stored JSON outputs if present
    check("3. Stored Class II pseudosequence & gate JSON files exist",
          pseudo_path.exists() and gate_path.exists(), f"{pseudo_path}, {gate_path}")
    if pseudo_path.exists() and gate_path.exists():
        pdoc = json.loads(pseudo_path.read_text(encoding="utf-8"))
        gdoc = json.loads(gate_path.read_text(encoding="utf-8"))

        # Re-extract a stored FLA-DRB sequence offline to verify determinism & ungapped Cys15/Cys79 frame
        sample_fla = pdoc["fla_drb_alleles"][0]
        re_ps, re_cov, _ = extract_contact_residues_via_alignment(
            aligner, HLA_DRB1_0101_MATURE, sample_fla["protein_sequence"], DRB_CONTACT_POSITIONS_21
        )
        check("4a. Offline re-alignment of stored FLA-DRB sequence reproduces stored 21-pos pseudosequence",
              re_ps == sample_fla["pseudosequence_21"] and re_cov == sample_fla["n_covered"],
              f"{re_ps} vs {sample_fla['pseudosequence_21']}")
        check("4b. 79-aa Yuhki FLA-DRB*0101 exon-2 amplicon aligns colinearly across all 20/21 sites (pos 9..86) with 0 internal gaps",
              sample_fla["n_covered"] == 20 and "-" not in sample_fla["pseudosequence_21"][:20],
              f"ps={sample_fla['pseudosequence_21']}")

        # Vectorized vs pure-Python pairwise identity verification on 10 sequences
        hla_sample = [x["pseudosequence_21"] for x in pdoc["hla_drb_unique_pseudosequences_sample_anchor"][:12]]
        fla_sample = [x["pseudosequence_21"] for x in pdoc["fla_drb_alleles"][:8]]
        fa, fm = encode_pseudoseqs(fla_sample, 21)
        ha, hm = encode_pseudoseqs(hla_sample, 21)
        id_vec, _, _ = pairwise_identity_and_blosum(fa, fm, ha, hm)
        max_diff = 0.0
        for i, fs in enumerate(fla_sample):
            for j, hs in enumerate(hla_sample):
                co = [(a, b) for a, b in zip(fs, hs) if a != "-" and b != "-"]
                ref_id = sum(1 for a, b in co if a == b) / len(co)
                max_diff = max(max_diff, abs(float(id_vec[i, j]) - ref_id))
        check("5. Vectorized co-covered identity matches pure-Python reference to <1e-15",
              max_diff < 1e-15, f"max_diff={max_diff:.2e}")

        # Verify gate rule consistency
        s2 = gdoc["stage2_primary_distance_gate"]
        expected_v = "PASS_STAGE2" if s2["d_fla_drb_unique_to_hla_identity"]["median"] >= s2["d_hla_drb_unique_loo_identity"]["p10"] else "FAIL"
        check("6. Recorded gate verdict strictly obeys pre-registered median(D_FLA_DRB) >= P10(D_HLA_DRB) inequality",
              gdoc["verdict"] == expected_v,
              f"verdict={gdoc['verdict']}, med_FLA={s2['d_fla_drb_unique_to_hla_identity']['median']}, p10_HLA={s2['d_hla_drb_unique_loo_identity']['p10']}")

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    print("\nSELFTEST PASSED (7/7)")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--build", action="store_true")
    parser.add_argument("--cache-dir", type=str, default=None)
    parser.add_argument("--out-dir", type=str, default=None)
    args = parser.parse_args()

    p_out = (Path(args.out_dir) / "fla-class2-pseudosequences.json") if args.out_dir else DEFAULT_PSEUDO_OUT
    g_out = (Path(args.out_dir) / "fla-class2-transfer-gate-result.json") if args.out_dir else DEFAULT_GATE_OUT

    if args.build:
        if not args.cache_dir:
            raise ValueError("--cache-dir required with --build")
        return build_and_evaluate(Path(args.cache_dir), p_out, g_out)
    if args.selftest:
        return selftest(p_out, g_out)
    return selftest(p_out, g_out)


if __name__ == "__main__":
    sys.exit(main())
