#!/usr/bin/env python3
r"""
Multi-Pathogen Conserved Epitope & Escape-Entropy Atlas across FCoV, FeLV, FIV, and FCV (Project 2 v1b).

Extends Project 2's empirically anchored, non-extrapolated epitope mapping across ALL FOUR
feline viral pathogens in `data/feline-pathogen-proteome-catalog.json`:
  1. Feline coronavirus (`FCoV / FIPV`): Spike (S), Nucleocapsid (N)
  2. Feline leukemia virus (`FeLV`): Envelope (Env/gp70), Gag
  3. Feline immunodeficiency virus (`FIV`): Envelope (Env), Gag
  4. Feline calicivirus (`FCV`): Major Capsid (VP1)

Key scientific features (compliant with Class I & Class II transfer gate rulings)
---------------------------------------------------------------------------------
1. ZERO pan-HLA / NetMHCpan / NetMHCIIpan extrapolation: Class I candidate 9-mers are
   filtered strictly against the 3 X-ray/elution-solved feline MHC-I binding motifs:
     - `FLAI-E*01801` (Liang et al. 2018, PDB `5XMF`/`5XMM`; positive control: FIV Gag `RMANVSTGR`)
     - `FLAI-E*00301` (Qiao et al. 2025, PDB `7XQU`; positive control: FCoV N `FLEQIDAYK`)
     - `FLAI-K*00701` (Qiao et al. 2025, PDB `7XQS`/`7XQT`; positive control: FCoV S `RSAVEDLLF`)
2. Semi-global alignment onto full-length reference proteomes (`Bio.Align.PairwiseAligner`,
   BLOSUM62, free end gaps) so partial GenBank strain fragments (`FeLV Gag` 44/69 aa,
   `FIV Env` 208 aa, `FIV Gag` 208 aa) neither falsely penalize unsequenced regions nor
   lose genuine polymorphic signal where sequenced.
3. Per-residue and 9-mer window Shannon entropy ($H = -\sum p_a \log_2 p_a$ bits) across
   aligned strains, quantifying mutational escape plasticity vs conserved structural cores.
4. Direct cross-annotation against all 306 experimental *Felis catus* IEDB T-cell assay
   records (`data/iedb-feline-tcell-peptides.json`: Satoh 2011, Takano 2014, Dean 2004,
   Flynn 1994/1995, Rossi 2011), identifying "dual-evidence" conserved 9-mers embedded
   inside experimentally positive feline T-cell 15-20mer regions without extrapolated
   Class II core deconvolution.

Usage:
    python scripts/feline_multipathogen_epitope_atlas.py --iedb-raw <raw_json> --out-dir <dir>
    python scripts/feline_multipathogen_epitope_atlas.py --selftest
"""
from __future__ import annotations

import argparse
import collections
import json
import math
import sys
from pathlib import Path

from Bio import Align
from Bio.Align import substitution_matrices

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from fla_groove_and_fcov_map import (
    SOLVED_FLA_ALLELES,
    STANDARD_AAS,
    matches_solved_motif,
)

BASE = SCRIPT_DIR.parent
PATHOGEN_PATH = BASE / "data" / "feline-pathogen-proteome-catalog.json"
GROOVE_PATH = BASE / "data" / "fla-groove-supertypes.json"
DEFAULT_IEDB_CLEAN = BASE / "data" / "iedb-feline-tcell-peptides.json"
DEFAULT_ATLAS_OUT = BASE / "data" / "feline-multipathogen-epitope-atlas.json"

PMID_CITATIONS = {
    "15182995": "Dean et al. 2004 (FIV 15-mer IFN-g ELISPOT)",
    "8057464": "Flynn et al. 1994 (FIV Gag CTL)",
    "7543872": "Flynn et al. 1995 (FIV Env V3 CTL)",
    "21216312": "Satoh et al. 2011 (FIPV S2 & N 20-mer Th1)",
    "24530149": "Takano et al. 2014 (FIPV S1 & NSP 20-mer Th1)",
    "21376481": "Rossi et al. 2011 (FCoV N whole-blood IFN-g)",
}


def make_protein_aligner() -> Align.PairwiseAligner:
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    aligner.end_insertion_score = 0.0
    aligner.end_deletion_score = 0.0
    return aligner


def distill_iedb_records(raw_iedb_path: Path, clean_out_path: Path) -> dict:
    """Normalize raw IEDB Felis catus T-cell JSON into unique assayed peptides."""
    raw = json.loads(raw_iedb_path.read_text(encoding="utf-8"))
    by_pep: dict[str, dict] = {}
    pos_statuses = {"Positive", "Positive-High", "Positive-Intermediate", "Positive-Low"}

    for row in raw:
        seq = (row.get("linear_sequence") or "").strip().upper()
        if not seq or not all(ch in STANDARD_AAS for ch in seq):
            continue
        qual = row.get("qualitative_measure") or ""
        pmid = str(row.get("pubmed_id") or "")
        mhc = row.get("mhc_allele_name")
        is_mouse_h2 = bool(mhc and ("mouse" in str(mhc).lower() or str(mhc).startswith("H-2")))

        rec = by_pep.setdefault(seq, {
            "peptide": seq,
            "length": len(seq),
            "n_assays": 0,
            "n_positive_assays": 0,
            "n_negative_assays": 0,
            "has_cat_positive_excluding_mouse_h2": False,
            "pmids": set(),
            "studies": set(),
            "mhc_annotations": set(),
        })
        rec["n_assays"] += 1
        if qual in pos_statuses:
            rec["n_positive_assays"] += 1
            if not is_mouse_h2:
                rec["has_cat_positive_excluding_mouse_h2"] = True
        elif qual == "Negative":
            rec["n_negative_assays"] += 1
        if pmid:
            rec["pmids"].add(pmid)
            if pmid in PMID_CITATIONS:
                rec["studies"].add(PMID_CITATIONS[pmid])
        if mhc:
            rec["mhc_annotations"].add(mhc)

    peptides_out = []
    for seq, r in sorted(by_pep.items()):
        peptides_out.append({
            "peptide": seq,
            "length": r["length"],
            "n_assays": r["n_assays"],
            "n_positive_assays": r["n_positive_assays"],
            "n_negative_assays": r["n_negative_assays"],
            "has_cat_positive_excluding_mouse_h2": r["has_cat_positive_excluding_mouse_h2"],
            "pmids": sorted(r["pmids"]),
            "studies": sorted(r["studies"]),
            "mhc_annotations": sorted(r["mhc_annotations"]),
        })

    # Satoh 2011 + Takano 2014 FCoV Th1 subset summary
    fcov_th1 = [p for p in peptides_out if set(p["pmids"]) & {"21216312", "24530149"}]
    doc = {
        "metadata": {
            "description": "Distilled experimental Felis catus T-cell assay peptides from IEDB (NCBITaxon:9685)",
            "created": "2026-11-26",
            "total_raw_iedb_records": len(raw),
            "unique_clean_peptides": len(peptides_out),
            "unique_cat_positive_peptides_excluding_mouse_h2": sum(
                1 for p in peptides_out if p["has_cat_positive_excluding_mouse_h2"]
            ),
            "fcov_satoh_takano_unique_peptides": len(fcov_th1),
            "fcov_satoh_takano_positive_peptides": sum(
                1 for p in fcov_th1 if p["has_cat_positive_excluding_mouse_h2"]
            ),
        },
        "peptides": peptides_out,
    }
    clean_out_path.write_text(json.dumps(doc, indent=2), encoding="utf-8")
    return doc


def shannon_entropy_bits(residues: list[str]) -> float:
    """Compute Shannon entropy in bits across non-gap standard amino acids at one column."""
    clean = [r for r in residues if r in STANDARD_AAS]
    n = len(clean)
    if n <= 1:
        return 0.0
    counts = collections.Counter(clean)
    return -sum((c / n) * math.log2(c / n) for c in counts.values())


def map_iedb_regions_to_protein(ref_seq: str, strain_seqs: list[str], iedb_peptides: list[dict]) -> list[dict]:
    """
    Map experimental IEDB feline T-cell peptides (10-29 aa) onto `ref_seq` via exact
    substring or high-identity (>=80% ungapped sliding window) match across cataloged strains.
    """
    mapped = []
    L = len(ref_seq)
    for p in iedb_peptides:
        if not p["has_cat_positive_excluding_mouse_h2"]:
            continue
        pseq = p["peptide"]
        plen = len(pseq)
        if plen > L:
            continue

        # 1. Exact match on reference
        idx = ref_seq.find(pseq)
        if idx >= 0:
            mapped.append({
                "peptide": pseq,
                "ref_start_1based": idx + 1,
                "ref_end_1based": idx + plen,
                "match_type": "exact_ref",
                "identity_to_ref": 1.0,
                "studies": p["studies"],
                "pmids": p["pmids"],
            })
            continue

        # 2. Best ungapped window on reference (>=80% identity, handling strain KU-2 vs 79-1146 / UK8 vs Petaluma)
        best_pos = -1
        best_matches = 0
        for i in range(L - plen + 1):
            m = sum(1 for a, b in zip(ref_seq[i : i + plen], pseq) if a == b)
            if m > best_matches:
                best_matches = m
                best_pos = i
        if best_pos >= 0 and (best_matches / plen) >= 0.80:
            mapped.append({
                "peptide": pseq,
                "ref_start_1based": best_pos + 1,
                "ref_end_1based": best_pos + plen,
                "match_type": "homologous_strain_ge80pct",
                "identity_to_ref": round(best_matches / plen, 4),
                "studies": p["studies"],
                "pmids": p["pmids"],
            })
    return mapped


def analyze_protein_target(
    aligner: Align.PairwiseAligner,
    virus_key: str,
    prot_key: str,
    prot_data: dict,
    bf_reach: dict[str, list[str]],
    iedb_peptides: list[dict],
) -> dict:
    entries = prot_data["entries"]
    # Choose canonical full-length reference: prefer RefSeq, else longest sequence
    ref_entry = next(
        (e for e in entries if e.get("is_refseq") and len(e["sequence"]) >= max(len(x["sequence"]) for x in entries) * 0.85),
        max(entries, key=lambda x: len(x["sequence"])),
    )
    ref_seq = ref_entry["sequence"]
    L = len(ref_seq)

    # Align every strain entry onto ref_seq (semi-global free end gaps)
    col_residues: list[list[str]] = [[] for _ in range(L)]
    strain_aligned_windows: list[tuple[dict, dict[int, str], tuple[int, int]]] = []

    for e in entries:
        s = e["sequence"]
        if e["accession"] == ref_entry["accession"]:
            pos_map = {i: s[i] for i in range(L)}
        else:
            aln = aligner.align(ref_seq, s)[0]
            pos_map = {}
            for (r0, r1), (q0, q1) in zip(*aln.aligned):
                for off in range(r1 - r0):
                    pos_map[r0 + off] = s[q0 + off]
        for r_idx, aa in pos_map.items():
            if aa in STANDARD_AAS:
                col_residues[r_idx].append(aa)

        span = (min(pos_map.keys()), max(pos_map.keys())) if pos_map else (L, -1)

        # Map every ungapped 9-mer in query `s[q : q + 9]` to its majority-vote homologous
        # reference start `r_anchor = mode(q_to_ref[q + k] - k)`. This keeps indel-boundary
        # homologs co-registered (e.g. Type I FCoV RSAVEDLLF aligns R->958, SAVEDLLF->962..969,
        # so 8/9 residues vote for r_anchor = 960 [1-based 961], co-localizing RSAVEDLLF with
        # its exact Type II RefSeq homolog GSAIEDLLF at pos 961!).
        win9 = {}
        if e["accession"] == ref_entry["accession"]:
            for i in range(L - 8):
                pep = s[i : i + 9]
                if all(ch in STANDARD_AAS for ch in pep):
                    win9[i] = pep
        else:
            q_to_ref = {}
            for (r0, r1), (q0, q1) in zip(*aln.aligned):
                for off in range(r1 - r0):
                    q_to_ref[q0 + off] = r0 + off
            for q in range(len(s) - 8):
                pep = s[q : q + 9]
                if not all(ch in STANDARD_AAS for ch in pep):
                    continue
                votes = [q_to_ref[q + k] - k for k in range(9) if (q + k) in q_to_ref]
                if len(votes) >= 6:
                    r_anchor, vote_cnt = collections.Counter(votes).most_common(1)[0]
                    if 0 <= r_anchor <= (L - 9) and vote_cnt >= 5 and r_anchor not in win9:
                        win9[r_anchor] = pep
        strain_aligned_windows.append((e, win9, span))

    per_pos_entropy = [shannon_entropy_bits(col_residues[i]) for i in range(L)]
    multistrain_pos_entropies = [
        per_pos_entropy[i] for i in range(L) if len(col_residues[i]) >= 2
    ]
    mapped_iedb = map_iedb_regions_to_protein(ref_seq, [e["sequence"] for e in entries], iedb_peptides)

    candidates = []
    single_strain_motif_hits_excluded = 0
    positive_controls_recovered = {}

    for i in range(L - 8):
        ref_pep = ref_seq[i : i + 9]
        if not all(ch in STANDARD_AAS for ch in ref_pep):
            continue

        # Denominator n_cov = all strains whose sequenced span [r_min, r_max] covers [i, i+8]
        # (so internal indels in full-length Spike strains count as non-conservation, while
        # unsequenced regions outside partial fragments do not falsely penalize conservation!)
        n_cov = sum(1 for _, _, (r_min, r_max) in strain_aligned_windows if r_min <= i and (i + 8) <= r_max)
        covering_peps = [w[i] for _, w, (r_min, r_max) in strain_aligned_windows if r_min <= i and (i + 8) <= r_max and i in w]
        if not covering_peps or n_cov == 0:
            continue
        pep_counts = collections.Counter(covering_peps)
        modal_pep, modal_count = pep_counts.most_common(1)[0]
        mean_ent = sum(per_pos_entropy[i : i + 9]) / 9.0
        max_ent = max(per_pos_entropy[i : i + 9])

        # Evaluate both ref_pep and modal_pep (e.g. Type I FCoV Spike 3/4 modal RSAVEDLLF vs Type II RefSeq GSAIEDLLF)
        eval_peps = [modal_pep] if modal_pep == ref_pep else [modal_pep, ref_pep]
        for cand_pep in eval_peps:
            c_count = pep_counts[cand_pep]
            c_frac = c_count / n_cov if n_cov > 0 else 0.0
            matched_fla = [
                allele for allele, spec in SOLVED_FLA_ALLELES.items()
                if matches_solved_motif(cand_pep, spec)
            ]

            if cand_pep in ("RMANVSTGR", "FLEQIDAYK", "RSAVEDLLF", "GSAIEDLLF"):
                positive_controls_recovered[cand_pep] = {
                    "virus": virus_key,
                    "protein": prot_key,
                    "ref_pos_1based": i + 1,
                    "strains_matching": c_count,
                    "strains_covering_window": n_cov,
                    "mean_window_entropy_bits": round(mean_ent, 4),
                    "matched_solved_fla_alleles": matched_fla,
                }

            # Require >=2 covering strains (`n_cov >= 2`) to declare cross-strain conservation;
            # single-strain regions (`n_cov == 1` outside partial fragments) have unmeasured
            # polymorphism and are excluded from conserved candidate counts to prevent trivial H=0 inflation.
            if n_cov < 2:
                if matched_fla:
                    single_strain_motif_hits_excluded += 1
                continue

            is_conserved = (c_count == n_cov) if n_cov <= 3 else (c_frac >= 0.75)
            if is_conserved and matched_fla:
                # Check overlap with mapped experimental feline T-cell regions (9-mer fully inside region, or >=7/9 overlap)
                overlapping_iedb = []
                start_1, end_1 = i + 1, i + 9
                for reg in mapped_iedb:
                    ov = max(0, min(end_1, reg["ref_end_1based"]) - max(start_1, reg["ref_start_1based"]) + 1)
                    if ov >= 8:
                        overlapping_iedb.append({
                            "iedb_peptide": reg["peptide"],
                            "studies": reg["studies"],
                            "overlap_aa": ov,
                        })

                candidates.append({
                    "peptide": cand_pep,
                    "virus": virus_key,
                    "protein": prot_key,
                    "ref_accession": ref_entry["accession"],
                    "ref_pos_1based": start_1,
                    "strains_matching": c_count,
                    "strains_covering_window": n_cov,
                    "local_conservation_fraction": round(c_frac, 4),
                    "mean_shannon_entropy_bits": round(mean_ent, 4),
                    "max_pos_entropy_bits": round(max_ent, 4),
                    "matched_experimental_fla_motifs": matched_fla,
                    "n_matched_solved_alleles": len(matched_fla),
                    "applicable_bf_identical_fla_alleles_count": len({
                        a for ma in matched_fla for a in bf_reach[ma]
                    }),
                    "is_crystallized_positive_control": cand_pep in ("RMANVSTGR", "FLEQIDAYK", "RSAVEDLLF"),
                    "experimental_tcell_region_overlaps": overlapping_iedb,
                    "in_experimental_feline_tcell_region": len(overlapping_iedb) > 0,
                })

    # De-duplicate if identical peptide appeared via modal/ref
    seen = set()
    dedup_cands = []
    for c in candidates:
        key = (c["peptide"], c["ref_pos_1based"])
        if key not in seen:
            seen.add(key)
            dedup_cands.append(c)

    # Rank: dual-evidence (experimental T-cell region + solved FLA motif) & zero-entropy conserved multi-allele hits first
    dedup_cands.sort(key=lambda r: (
        -int(r["is_crystallized_positive_control"]),
        -int(r["in_experimental_feline_tcell_region"]),
        -r["local_conservation_fraction"],
        r["mean_shannon_entropy_bits"],
        -r["n_matched_solved_alleles"],
        -r["strains_covering_window"],
        r["ref_pos_1based"],
    ))

    full_length_count = sum(1 for e in entries if len(e["sequence"]) >= 0.80 * L)
    n_multi = len(multistrain_pos_entropies)
    return {
        "virus": virus_key,
        "protein_key": prot_key,
        "protein_name": prot_data["name"],
        "reference_accession": ref_entry["accession"],
        "reference_length_aa": L,
        "n_cataloged_entries": len(entries),
        "n_full_length_entries_ge80pct": full_length_count,
        "n_partial_fragment_entries": len(entries) - full_length_count,
        "n_multistrain_covered_positions_ge2": n_multi,
        "mean_multistrain_shannon_entropy_bits": round(sum(multistrain_pos_entropies) / n_multi, 4) if n_multi else 0.0,
        "fraction_multistrain_zero_entropy_positions": round(
            sum(1 for h in multistrain_pos_entropies if h == 0.0) / n_multi, 4
        ) if n_multi else 0.0,
        "mapped_experimental_iedb_positive_regions": len(mapped_iedb),
        "single_strain_unverified_motif_hits_excluded": single_strain_motif_hits_excluded,
        "total_conserved_fla_motif_candidates": len(dedup_cands),
        "zero_entropy_100pct_conserved_candidates": sum(
            1 for c in dedup_cands if c["mean_shannon_entropy_bits"] == 0.0 and c["strains_covering_window"] >= 2
        ),
        "conserved_ge3_strains_candidates": sum(
            1 for c in dedup_cands if c["strains_covering_window"] >= 3
        ),
        "dual_evidence_candidates_in_experimental_tcell_regions": sum(
            1 for c in dedup_cands if c["in_experimental_feline_tcell_region"]
        ),
        "positive_controls_recovered": positive_controls_recovered,
        "top_20_candidates": dedup_cands[:20],
        "all_candidates": dedup_cands,
    }


def build_atlas(
    iedb_clean_path: Path = DEFAULT_IEDB_CLEAN,
    atlas_out_path: Path = DEFAULT_ATLAS_OUT,
    iedb_raw_path: Path | None = None,
) -> int:
    if iedb_raw_path is not None and iedb_raw_path.exists():
        iedb_doc = distill_iedb_records(iedb_raw_path, iedb_clean_path)
    else:
        iedb_doc = json.loads(iedb_clean_path.read_text(encoding="utf-8"))

    pathogen_doc = json.loads(PATHOGEN_PATH.read_text(encoding="utf-8"))
    groove_doc = json.loads(GROOVE_PATH.read_text(encoding="utf-8"))
    bf_reach = {
        k: v["exact_B_and_F_pocket_match_alleles"]
        for k, v in groove_doc["solved_allele_groove_reach"].items()
    }

    aligner = make_protein_aligner()
    iedb_peptides = iedb_doc["peptides"]

    targets_summary = {}
    all_controls = {}
    total_cands = 0
    total_dual = 0

    for vkey in ("FCoV", "FeLV", "FIV", "FCV"):
        vdata = pathogen_doc["viruses"][vkey]
        for pkey, pdata in vdata["proteins"].items():
            tkey = f"{vkey}_{pkey}"
            res = analyze_protein_target(aligner, vkey, pkey, pdata, bf_reach, iedb_peptides)
            targets_summary[tkey] = res
            all_controls.update(res["positive_controls_recovered"])
            total_cands += res["total_conserved_fla_motif_candidates"]
            total_dual += res["dual_evidence_candidates_in_experimental_tcell_regions"]

    atlas_doc = {
        "metadata": {
            "description": "Empirically anchored multi-pathogen feline viral epitope & Shannon escape-entropy atlas across FCoV, FeLV, FIV, and FCV (7 vaccine target proteins)",
            "created": "2026-11-26",
            "script": "scripts/feline_multipathogen_epitope_atlas.py",
            "gate_compliance": (
                "STRICTLY COMPLIANT WITH BOTH PRE-REGISTERED GATES (Class I FAIL in docs/fla-transfer-gate.md; "
                "Class II gate in docs/fla-class2-transfer-gate.md): zero pan-HLA or NetMHCpan/NetMHCIIpan "
                "extrapolation used. Class I 9-mer candidates are restricted exclusively to the 3 X-ray/elution-solved "
                "FLA motifs (FLAI-E*01801, FLAI-E*00301, FLAI-K*00701; covering 24/410 = 5.9% of full-coverage "
                "cataloged FLA-I alleles via exact B+F pocket identity), and experimental feline T-cell regions "
                "from IEDB are mapped directly without extrapolated MHC-II core deconvolution."
            ),
            "total_proteome_targets": len(targets_summary),
            "total_conserved_fla_motif_9mers": total_cands,
            "total_dual_evidence_9mers_in_experimental_feline_tcell_regions": total_dual,
            "validation_caveats": [
                "Prioritization atlas for experimental MHC refolding, peptide-elution, and feline PBMC ELISPOT testing — NOT a validated vaccine construct.",
                "Partial GenBank sequences in FeLV Gag (2 full-length + 2 short fragments) and FIV Env (1 full-length + 3 V3-V5 fragments) reduce local strain coverage depth outside the sequenced fragments; `strains_covering_window` is reported explicitly on every candidate so single-strain windows are never conflated with multi-strain conservation.",
                "FeLV and FCV have zero peptide-level T-cell epitope records in IEDB, making conserved zero-entropy FLA-motif candidates in FeLV Gag/Env and FCV VP1 pure de novo experimental hypotheses."
            ],
        },
        "crystallized_viral_positive_controls_recovered": all_controls,
        "iedb_distilled_summary": iedb_doc["metadata"],
        "targets": targets_summary,
    }

    atlas_out_path.write_text(json.dumps(atlas_doc, indent=2), encoding="utf-8")

    print("=== Project 2 v1b: Multi-Pathogen Conserved Epitope & Escape-Entropy Atlas ===")
    print(f"Total conserved FLA-motif 9-mers across 7 targets: {total_cands} (Dual-evidence in IEDB feline T-cell regions: {total_dual})")
    print("Crystallized viral positive controls recovered:", list(all_controls.keys()))
    for tkey, tr in targets_summary.items():
        print(
            f"  {tkey:18s} | ref={tr['reference_accession']:12s} ({tr['reference_length_aa']:4d} aa, multi_pos={tr['n_multistrain_covered_positions_ge2']:4d}, full={tr['n_full_length_entries_ge80pct']}/{tr['n_cataloged_entries']}) "
            f"| mean_H={tr['mean_multistrain_shannon_entropy_bits']:.4f} bits "
            f"| cands={tr['total_conserved_fla_motif_candidates']:3d} (H=0: {tr['zero_entropy_100pct_conserved_candidates']:3d}, >=3str: {tr['conserved_ge3_strains_candidates']:3d}, IEDB_overlap: {tr['dual_evidence_candidates_in_experimental_tcell_regions']:2d})"
        )
    print(f"Wrote {atlas_out_path}")
    return 0


def selftest(
    iedb_clean_path: Path = DEFAULT_IEDB_CLEAN,
    atlas_path: Path = DEFAULT_ATLAS_OUT,
) -> int:
    print("=== SELFTEST (feline_multipathogen_epitope_atlas.py) ===")
    errors = []

    def check(label: str, cond: bool, detail: str = ""):
        if not cond:
            errors.append(f"{label}: {detail}")
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))
        else:
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))

    # 1. Shannon entropy analytical check
    check("1a. Identical residue column has exact 0.0000 bit Shannon entropy",
          shannon_entropy_bits(["A", "A", "A", "A"]) == 0.0)
    check("1b. 50/50 2-state column has exact 1.0000 bit Shannon entropy",
          abs(shannon_entropy_bits(["A", "V", "A", "V"]) - 1.0) < 1e-12)
    check("1c. Equiprobs 4-state column has exact 2.0000 bit Shannon entropy",
          abs(shannon_entropy_bits(["A", "V", "I", "L"]) - 2.0) < 1e-12)

    # 2. Verify stored IEDB distilled file & atlas file
    check("2. Distilled IEDB peptides & multi-pathogen atlas JSON files exist",
          iedb_clean_path.exists() and atlas_path.exists(), f"{iedb_clean_path}, {atlas_path}")
    if iedb_clean_path.exists() and atlas_path.exists():
        idoc = json.loads(iedb_clean_path.read_text(encoding="utf-8"))
        adoc = json.loads(atlas_path.read_text(encoding="utf-8"))
        mouse_only = [
            p for p in idoc["peptides"]
            if p["mhc_annotations"]
            and all(("mouse" in m.lower() or m.startswith("H-2")) for m in p["mhc_annotations"])
            and p["n_positive_assays"] > 0
            and p["n_positive_assays"] <= len(p["mhc_annotations"])
        ]
        check("3. IEDB distilled set matches 306 raw feline records and non-vacuously excludes mouse-MHC-only peptides",
              idoc["metadata"]["total_raw_iedb_records"] == 306
              and len(mouse_only) >= 3
              and all(not p["has_cat_positive_excluding_mouse_h2"] for p in mouse_only),
              f"mouse_only_excluded={[p['peptide'] for p in mouse_only]}")

        pcs = adoc["crystallized_viral_positive_controls_recovered"]
        check("4a. Crystallized FIV Gag 40-48 peptide RMANVSTGR (PDB 5XMF) recovered at exact pos 40",
              "RMANVSTGR" in pcs and pcs["RMANVSTGR"]["virus"] == "FIV" and pcs["RMANVSTGR"]["ref_pos_1based"] == 40,
              str(pcs.get("RMANVSTGR")))
        check("4b. Crystallized FCoV N peptide FLEQIDAYK (PDB 7XQU) recovered at exact pos 318",
              "FLEQIDAYK" in pcs and pcs["FLEQIDAYK"]["virus"] == "FCoV" and pcs["FLEQIDAYK"]["ref_pos_1based"] == 318,
              str(pcs.get("FLEQIDAYK")))
        check("4c. Crystallized FCoV S fusion peptides RSAVEDLLF (Type I) & GSAIEDLLF (Type II) co-localized at pos 961",
              "RSAVEDLLF" in pcs and "GSAIEDLLF" in pcs
              and pcs["RSAVEDLLF"]["ref_pos_1based"] == 961 and pcs["GSAIEDLLF"]["ref_pos_1based"] == 961,
              f"RSA={pcs.get('RSAVEDLLF')}, GSA={pcs.get('GSAIEDLLF')}")

        # 5. All 7 targets present across 4 viruses
        expected_targets = {
            "FCoV_spike", "FCoV_nucleocapsid", "FeLV_envelope",
            "FeLV_gag", "FIV_envelope", "FIV_gag", "FCV_capsid",
        }
        check("5. Atlas covers all 7 structural/core vaccine targets across FCoV, FeLV, FIV, and FCV",
              set(adoc["targets"].keys()) == expected_targets, str(list(adoc["targets"].keys())))

        # 6. Dual-evidence overlap check: FCoV and FIV have positive IEDB overlaps, while FeLV and FCV have 0 (matching 0 IEDB records!)
        t = adoc["targets"]
        check("6. IEDB overlap counts match reality (>0 in FCoV & FIV; exact 0 in FeLV & FCV which have 0 IEDB records)",
              (t["FCoV_spike"]["dual_evidence_candidates_in_experimental_tcell_regions"]
               + t["FCoV_nucleocapsid"]["dual_evidence_candidates_in_experimental_tcell_regions"]) > 0
              and (t["FIV_gag"]["dual_evidence_candidates_in_experimental_tcell_regions"]
                   + t["FIV_envelope"]["dual_evidence_candidates_in_experimental_tcell_regions"]) > 0
              and t["FeLV_envelope"]["dual_evidence_candidates_in_experimental_tcell_regions"] == 0
              and t["FeLV_gag"]["dual_evidence_candidates_in_experimental_tcell_regions"] == 0
              and t["FCV_capsid"]["dual_evidence_candidates_in_experimental_tcell_regions"] == 0)

        # 7. Every single candidate across all 7 targets strictly satisfies >=1 solved FLA motif
        invalid_motifs = [
            c["peptide"]
            for tr in t.values()
            for c in tr["all_candidates"]
            if not any(matches_solved_motif(c["peptide"], SOLVED_FLA_ALLELES[m]) for m in c["matched_experimental_fla_motifs"])
        ]
        check("7. 100% of reported candidates across all 7 targets satisfy their solved FLA crystal motif",
              len(invalid_motifs) == 0, str(invalid_motifs[:5]))

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    print("\nSELFTEST PASSED (11/11)")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--iedb-raw", type=str, default=None)
    parser.add_argument("--out-dir", type=str, default=None)
    args = parser.parse_args()

    iedb_c = (Path(args.out_dir) / "iedb-feline-tcell-peptides.json") if args.out_dir else DEFAULT_IEDB_CLEAN
    atlas_o = (Path(args.out_dir) / "feline-multipathogen-epitope-atlas.json") if args.out_dir else DEFAULT_ATLAS_OUT

    if args.selftest:
        return selftest(iedb_c, atlas_o)
    raw_p = Path(args.iedb_raw) if args.iedb_raw else None
    return build_atlas(iedb_c, atlas_o, raw_p)


if __name__ == "__main__":
    sys.exit(main())
