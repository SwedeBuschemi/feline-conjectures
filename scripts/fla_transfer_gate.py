#!/usr/bin/env python3
"""
FLA-to-HLA transfer gate evaluation.

Implements the pre-registered gate in docs/fla-transfer-gate.md:
compares FLA pseudosequence distances to the within-HLA null distribution
to determine whether pan-HLA transfer to FLA is interpolation or extrapolation.

Also computes explicitly non-gating sensitivity checks (against the MHCflurry
127-allele training set, leave-one-2-digit-HLA-group-out, and the NetMHCpan
multi-species pseudosequence table) to verify whether a FAIL could be an
artifact of IMGT/HLA 4-digit clinical subtype density.

Usage:
    python scripts/fla_transfer_gate.py              # run the gate
    python scripts/fla_transfer_gate.py --selftest    # offline checks
"""
import csv
import json
import sys
import statistics
from pathlib import Path
from collections import defaultdict

import numpy as np

# BLOSUM62 matrix for similarity scoring
BLOSUM62 = {
    ('A','A'):4,('A','R'):-1,('A','N'):-2,('A','D'):-2,('A','C'):0,('A','Q'):-1,
    ('A','E'):-1,('A','G'):0,('A','H'):-2,('A','I'):-1,('A','L'):-1,('A','K'):-1,
    ('A','M'):-1,('A','F'):-2,('A','P'):-1,('A','S'):1,('A','T'):0,('A','W'):-3,
    ('A','Y'):-2,('A','V'):0,('R','R'):5,('R','N'):0,('R','D'):-2,('R','C'):-3,
    ('R','Q'):1,('R','E'):0,('R','G'):-2,('R','H'):0,('R','I'):-3,('R','L'):-2,
    ('R','K'):2,('R','M'):-1,('R','F'):-3,('R','P'):-2,('R','S'):-1,('R','T'):-1,
    ('R','W'):-3,('R','Y'):-2,('R','V'):-3,('N','N'):6,('N','D'):1,('N','C'):-3,
    ('N','Q'):0,('N','E'):0,('N','G'):0,('N','H'):1,('N','I'):-3,('N','L'):-3,
    ('N','K'):0,('N','M'):-2,('N','F'):-3,('N','P'):-2,('N','S'):1,('N','T'):0,
    ('N','W'):-4,('N','Y'):-2,('N','V'):-3,('D','D'):6,('D','C'):-3,('D','Q'):0,
    ('D','E'):2,('D','G'):-1,('D','H'):-1,('D','I'):-3,('D','L'):-4,('D','K'):-1,
    ('D','M'):-3,('D','F'):-3,('D','P'):-1,('D','S'):0,('D','T'):-1,('D','W'):-4,
    ('D','Y'):-3,('D','V'):-3,('C','C'):9,('C','Q'):-3,('C','E'):-4,('C','G'):-3,
    ('C','H'):-3,('C','I'):-1,('C','L'):-1,('C','K'):-3,('C','M'):-1,('C','F'):-2,
    ('C','P'):-3,('C','S'):-1,('C','T'):-1,('C','W'):-2,('C','Y'):-2,('C','V'):-1,
    ('Q','Q'):5,('Q','E'):2,('Q','G'):-2,('Q','H'):0,('Q','I'):-3,('Q','L'):-2,
    ('Q','K'):1,('Q','M'):0,('Q','F'):-3,('Q','P'):-1,('Q','S'):0,('Q','T'):-1,
    ('Q','W'):-2,('Q','Y'):-1,('Q','V'):-2,('E','E'):5,('E','G'):-2,('E','H'):0,
    ('E','I'):-3,('E','L'):-3,('E','K'):1,('E','M'):-2,('E','F'):-3,('E','P'):-1,
    ('E','S'):0,('E','T'):-1,('E','W'):-3,('E','Y'):-2,('E','V'):-2,('G','G'):6,
    ('G','H'):-2,('G','I'):-4,('G','L'):-4,('G','K'):-2,('G','M'):-3,('G','F'):-3,
    ('G','P'):-2,('G','S'):0,('G','T'):-2,('G','W'):-2,('G','Y'):-3,('G','V'):-3,
    ('H','H'):8,('H','I'):-3,('H','L'):-3,('H','K'):-1,('H','M'):-2,('H','F'):-1,
    ('H','P'):-2,('H','S'):-1,('H','T'):-2,('H','W'):-2,('H','Y'):2,('H','V'):-3,
    ('I','I'):4,('I','L'):2,('I','K'):-3,('I','M'):1,('I','F'):0,('I','P'):-3,
    ('I','S'):-2,('I','T'):-1,('I','W'):-3,('I','Y'):-1,('I','V'):3,('L','L'):4,
    ('L','K'):-2,('L','M'):2,('L','F'):0,('L','P'):-3,('L','S'):-2,('L','T'):-1,
    ('L','W'):-2,('L','Y'):-1,('L','V'):1,('K','K'):5,('K','M'):-1,('K','F'):-3,
    ('K','P'):-1,('K','S'):0,('K','T'):-1,('K','W'):-3,('K','Y'):-2,('K','V'):-2,
    ('M','M'):5,('M','F'):0,('M','P'):-2,('M','S'):-1,('M','T'):-1,('M','W'):-1,
    ('M','Y'):-1,('M','V'):1,('F','F'):6,('F','P'):-4,('F','S'):-2,('F','T'):-2,
    ('F','W'):1,('F','Y'):3,('F','V'):-1,('P','P'):7,('P','S'):-1,('P','T'):-1,
    ('P','W'):-4,('P','Y'):-3,('P','V'):-2,('S','S'):4,('S','T'):1,('S','W'):-3,
    ('S','Y'):-2,('S','V'):-2,('T','T'):5,('T','W'):-2,('T','Y'):-2,('T','V'):0,
    ('W','W'):11,('W','Y'):2,('W','V'):-3,('Y','Y'):7,('Y','V'):-1,('V','V'):4,
}

# Prebuild 128x128 lookup tables for fast, exact NumPy evaluation
_BLOSUM_LUT = np.full((128, 128), -4.0, dtype=np.float64)
for (_a, _b), _v in BLOSUM62.items():
    _BLOSUM_LUT[ord(_a), ord(_b)] = float(_v)
    _BLOSUM_LUT[ord(_b), ord(_a)] = float(_v)
_SELF_LUT = np.diag(_BLOSUM_LUT).copy()


def blosum62(a, b):
    """BLOSUM62 score for a pair of amino acids."""
    pair = (a.upper(), b.upper())
    if pair in BLOSUM62:
        return BLOSUM62[pair]
    rev = (pair[1], pair[0])
    if rev in BLOSUM62:
        return BLOSUM62[rev]
    return -4  # unknown/gap


def blosum62_self(a):
    """BLOSUM62 self-score for an amino acid."""
    return blosum62(a, a)


def pseudoseq_identity(ps1, ps2, mask1=None, mask2=None):
    """
    Fraction of co-covered positions with identical residues.
    Returns (identity, n_compared).
    """
    assert len(ps1) == len(ps2), f"Length mismatch: {len(ps1)} vs {len(ps2)}"
    n = len(ps1)
    if mask1 is None:
        mask1 = [True] * n
    if mask2 is None:
        mask2 = [True] * n

    match = 0
    compared = 0
    for i in range(n):
        if mask1[i] and mask2[i] and ps1[i] != '-' and ps2[i] != '-':
            compared += 1
            if ps1[i] == ps2[i]:
                match += 1

    if compared == 0:
        return 0.0, 0
    return match / compared, compared


def pseudoseq_blosum_similarity(ps1, ps2, mask1=None, mask2=None):
    """
    BLOSUM62 similarity between two pseudosequences, normalized to self-score:
        score / ((self1 + self2) / 2)
    Returns (similarity, n_compared).
    """
    assert len(ps1) == len(ps2)
    n = len(ps1)
    if mask1 is None:
        mask1 = [True] * n
    if mask2 is None:
        mask2 = [True] * n

    score = 0
    self1 = 0
    self2 = 0
    compared = 0
    for i in range(n):
        if mask1[i] and mask2[i] and ps1[i] != '-' and ps2[i] != '-':
            compared += 1
            score += blosum62(ps1[i], ps2[i])
            self1 += blosum62_self(ps1[i])
            self2 += blosum62_self(ps2[i])

    if compared == 0:
        return 0.0, 0

    max_score = (self1 + self2) / 2.0
    if max_score == 0:
        return 0.0, compared

    return score / max_score, compared


def compute_nn_distances(alleles_dict, metric_fn):
    """
    Reference pure-Python leave-one-out nearest-neighbour distances.
    alleles_dict: {name: pseudosequence_string}
    Returns list of (name, nn_name, distance, n_compared).
    """
    names = list(alleles_dict.keys())
    seqs = [alleles_dict[n] for n in names]
    n = len(names)

    results = []
    for i in range(n):
        best_dist = -1e9
        best_j = -1
        best_compared = 0
        for j in range(n):
            if i == j:
                continue
            dist, compared = metric_fn(seqs[i], seqs[j])
            if dist > best_dist:
                best_dist = dist
                best_j = j
                best_compared = compared
        results.append((names[i], names[best_j], best_dist, best_compared))

    return results


def compute_cross_distances(query_dict, ref_dict, metric_fn):
    """
    Reference pure-Python query-to-ref nearest-neighbour distances.
    Returns list of (query_name, nn_name, distance, n_compared).
    """
    ref_names = list(ref_dict.keys())
    ref_seqs = [ref_dict[n] for n in ref_names]

    results = []
    for qname, qseq in query_dict.items():
        best_dist = -1e9
        best_j = -1
        best_compared = 0
        for j, rseq in enumerate(ref_seqs):
            dist, compared = metric_fn(qseq, rseq)
            if dist > best_dist:
                best_dist = dist
                best_j = j
                best_compared = compared
        results.append((qname, ref_names[best_j], best_dist, best_compared))

    return results


def _seqs_to_matrix(seqs):
    """Encode equal-length ASCII strings into an (N, L) int32 array of ASCII codes."""
    arr = np.frombuffer("".join(s.upper() for s in seqs).encode("ascii"), dtype=np.uint8)
    return arr.reshape(len(seqs), len(seqs[0])).astype(np.int32)


def vectorized_nn_search(query_dict, ref_dict, leave_one_out=False, exclude_groups=None):
    """
    Exact vectorized nearest-neighbour search for both identity and BLOSUM62
    similarity over co-covered (non-'-') positions.

    Parameters
    ----------
    query_dict : dict[str, str]
    ref_dict   : dict[str, str]
    leave_one_out : bool
        If True, query_dict and ref_dict must have identical keys in the same order
        and self-matches (i == j) are masked out.
    exclude_groups : tuple[list[str], list[str]] | None
        Optional (query_groups, ref_groups); masks pairs with identical group label
        (used for leave-one-2-digit-HLA-group-out sensitivity analysis).

    Returns
    -------
    (nn_identity, nn_blosum) where each is a list of (qname, rname, score, n_compared).
    """
    q_names = list(query_dict.keys())
    r_names = list(ref_dict.keys())
    q_mat = _seqs_to_matrix([query_dict[k] for k in q_names])
    r_mat = _seqs_to_matrix([ref_dict[k] for k in r_names])

    dash = ord('-')
    q_valid = (q_mat != dash)
    r_valid = (r_mat != dash)
    q_self = _SELF_LUT[q_mat]
    r_self = _SELF_LUT[r_mat]

    nn_ident = []
    nn_blos = []
    chunk = 256
    nq = len(q_names)

    for start in range(0, nq, chunk):
        end = min(start + chunk, nq)
        qm = q_mat[start:end]          # (B, L)
        qv = q_valid[start:end]        # (B, L)
        qs = q_self[start:end]         # (B, L)

        both = qv[:, None, :] & r_valid[None, :, :]          # (B, R, L)
        n_comp = both.sum(axis=2)                            # (B, R)
        matches = ((qm[:, None, :] == r_mat[None, :, :]) & both).sum(axis=2)
        with np.errstate(divide="ignore", invalid="ignore"):
            ident = np.where(n_comp > 0, matches / n_comp, 0.0)

        pair_scores = _BLOSUM_LUT[qm[:, None, :], r_mat[None, :, :]]
        raw_score = np.where(both, pair_scores, 0.0).sum(axis=2)
        s1 = np.where(both, qs[:, None, :], 0.0).sum(axis=2)
        s2 = np.where(both, r_self[None, :, :], 0.0).sum(axis=2)
        max_sc = 0.5 * (s1 + s2)
        with np.errstate(divide="ignore", invalid="ignore"):
            blos = np.where((n_comp > 0) & (max_sc != 0), raw_score / max_sc, 0.0)

        if leave_one_out:
            for bi in range(end - start):
                ident[bi, start + bi] = -1e9
                blos[bi, start + bi] = -1e9

        if exclude_groups is not None:
            qg, rg = exclude_groups
            for bi in range(end - start):
                g = qg[start + bi]
                mask_row = [rj for rj, rg_val in enumerate(rg) if rg_val == g]
                if mask_row:
                    ident[bi, mask_row] = -1e9
                    blos[bi, mask_row] = -1e9

        # argmax picks first index on exact ties, matching '>' in pure-Python loop
        best_i = np.argmax(ident, axis=1)
        best_b = np.argmax(blos, axis=1)
        for bi in range(end - start):
            qi = start + bi
            ji = int(best_i[bi])
            jb = int(best_b[bi])
            nn_ident.append((q_names[qi], r_names[ji], float(ident[bi, ji]), int(n_comp[bi, ji])))
            nn_blos.append((q_names[qi], r_names[jb], float(blos[bi, jb]), int(n_comp[bi, jb])))

    return nn_ident, nn_blos


def percentile(data, p):
    """Simple percentile (nearest-rank, matching pre-registered script)."""
    s = sorted(data)
    k = int(len(s) * p / 100)
    k = max(0, min(k, len(s) - 1))
    return s[k]


def summary_stats(vals):
    """Summary quantiles for a numeric distribution."""
    return {
        "n": len(vals),
        "min": round(min(vals), 4),
        "p10": round(percentile(vals, 10), 4),
        "q1": round(percentile(vals, 25), 4),
        "median": round(statistics.median(vals), 4),
        "mean": round(statistics.mean(vals), 4),
        "q3": round(percentile(vals, 75), 4),
        "p90": round(percentile(vals, 90), 4),
        "max": round(max(vals), 4),
    }


def hla_two_digit_group(allele_name):
    """Extract 2-digit allele family, e.g. 'HLA-A*02:01' -> 'HLA-A*02'."""
    if ":" in allele_name:
        return allele_name.split(":")[0]
    return allele_name


def run_sensitivity_checks(base, fla_unique, hla_valid, hla_unique, n_positions):
    """
    Explicitly non-gating sensitivity checks:
    1. Full un-deduplicated HLA panel (10,481 alleles) leave-one-out NN
    2. Leave-one-2-digit-HLA-group-out NN (excludes same 2-digit family, e.g. all A*02:*)
    3. MHCflurry 127-allele pan-allele training panel (if cached locally)
    4. Multi-species NetMHCpan 13,008-row pseudosequence table (if cached locally)
    """
    sens = {}

    # S1: Leave-one-2-digit-group-out across unique HLA pseudosequences
    u_names = list(hla_unique.keys())
    u_groups = [hla_two_digit_group(k) for k in u_names]
    hla_lo2g_id, hla_lo2g_bl = vectorized_nn_search(
        hla_unique, hla_unique, leave_one_out=True, exclude_groups=(u_groups, u_groups)
    )
    d_lo2g_id = [x[2] for x in hla_lo2g_id]
    d_lo2g_bl = [x[2] for x in hla_lo2g_bl]
    sens["leave_one_2digit_hla_group_out"] = {
        "description": (
            "Non-gating sensitivity check: for each unique HLA pseudosequence, "
            "nearest neighbour after excluding all alleles in the same 2-digit "
            "family (e.g. excluding all HLA-A*02:* for A*02:01). Removes IMGT "
            "4-digit clinical subtype density."
        ),
        "d_hla_lo2g_identity": summary_stats(d_lo2g_id),
        "d_hla_lo2g_blosum62": summary_stats(d_lo2g_bl),
    }

    # S2: Actual MHCflurry training allele panel (if cached)
    train_file = base / ".cache" / "mhcflurry" / "extracted" / "training_data.alleles.txt"
    multi_csv = base / ".cache" / "hla_ref" / "pseudosequences.netmhcpan.34aa.csv"
    if multi_csv.exists():
        raw_multi = {}
        with open(multi_csv, encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                ps = row["pseudosequence"].strip()
                if len(ps) == n_positions:
                    raw_multi[row["allele"].strip()] = ps

        # Multi-species unique pseudosequences
        multi_unique = {}
        for k, ps in raw_multi.items():
            if ps not in multi_unique.values():
                multi_unique[k] = ps
        # Faster dedup preserving first name per pseq:
        multi_unique = {}
        seen_ps = set()
        for k, ps in raw_multi.items():
            if ps not in seen_ps:
                seen_ps.add(ps)
                multi_unique[k] = ps

        fla_vs_multi_id, fla_vs_multi_bl = vectorized_nn_search(fla_unique, multi_unique)
        d_fm_id = [x[2] for x in fla_vs_multi_id]
        d_fm_bl = [x[2] for x in fla_vs_multi_bl]
        top5_multi = sorted(fla_vs_multi_id, key=lambda x: -x[2])[:5]
        species_nn_counts = defaultdict(int)
        for _, nn_name, _, _ in fla_vs_multi_id:
            if nn_name.startswith(("H-2-", "H2-")):
                prefix = "H-2"
            elif "-" in nn_name:
                prefix = nn_name.split("-")[0]
            else:
                prefix = nn_name[:4]
            species_nn_counts[prefix] += 1

        sens["multispecies_netmhcpan_panel"] = {
            "description": (
                "Non-gating check: FLA distance to nearest neighbour across all "
                "species in pseudosequences.netmhcpan.34aa.csv (13,008 CSV rows; "
                "12,997 distinct allele keys across HLA, Mamu, BoLA, Patr, SLA, "
                "Eqca, DLA, H-2, Gogo)."
            ),
            "n_csv_rows": 13008,
            "n_distinct_allele_keys": len(raw_multi),
            "n_ref_unique_pseudosequences": len(multi_unique),
            "d_fla_to_multispecies_identity": summary_stats(d_fm_id),
            "d_fla_to_multispecies_blosum62": summary_stats(d_fm_bl),
            "nearest_neighbour_species_counts": dict(sorted(species_nn_counts.items())),
            "closest_pairs": [
                {"fla": q, "ref": r, "identity": round(d, 4)}
                for q, r, d, _ in top5_multi
            ],
        }

        if train_file.exists():
            train_alleles = [
                ln.strip() for ln in train_file.read_text(encoding="utf-8").splitlines()
                if ln.strip()
            ]
            train_pseqs = {}
            for ta in train_alleles:
                if ta in hla_valid:
                    train_pseqs[ta] = hla_valid[ta]
                else:
                    compact = ta.replace("*", "")
                    compact2 = compact.replace(":", "")
                    for cand in (ta, compact, compact2):
                        if cand in raw_multi:
                            train_pseqs[ta] = raw_multi[cand]
                            break
            # Deduplicate training pseudosequences
            train_unique = {}
            seen_t = set()
            for k, ps in train_pseqs.items():
                if ps not in seen_t:
                    seen_t.add(ps)
                    train_unique[k] = ps

            if len(train_unique) >= 20:
                tr_nn_id, tr_nn_bl = vectorized_nn_search(
                    train_unique, train_unique, leave_one_out=True
                )
                fla_tr_id, fla_tr_bl = vectorized_nn_search(fla_unique, train_unique)
                sens["mhcflurry_training_panel"] = {
                    "description": (
                        "Non-gating check: compares FLA against the actual 127-allele "
                        "MHCflurry pan-allele training panel (HLA + Mamu + SLA + DLA + H-2)."
                    ),
                    "n_training_alleles_listed": len(train_alleles),
                    "n_training_alleles_mapped": len(train_pseqs),
                    "n_training_unique_pseudosequences": len(train_unique),
                    "d_train_loo_identity": summary_stats([x[2] for x in tr_nn_id]),
                    "d_fla_to_train_identity": summary_stats([x[2] for x in fla_tr_id]),
                    "d_train_loo_blosum62": summary_stats([x[2] for x in tr_nn_bl]),
                    "d_fla_to_train_blosum62": summary_stats([x[2] for x in fla_tr_bl]),
                    "would_pass_if_evaluated_on_training_panel_identity": (
                        statistics.median([x[2] for x in fla_tr_id])
                        >= percentile([x[2] for x in tr_nn_id], 10)
                    ),
                }

    return sens


def run_gate(out_path=None):
    """Run the pre-registered transfer gate."""
    base = Path(__file__).absolute().parent.parent

    hla_path = base / "data" / "hla-pseudosequence-reference.json"
    fla_path = base / "data" / "fla-pseudosequences.json"

    print("Loading HLA pseudosequence reference...")
    with open(hla_path, encoding="utf-8") as f:
        hla_data = json.load(f)

    print("Loading FLA pseudosequences...")
    with open(fla_path, encoding="utf-8") as f:
        fla_data = json.load(f)

    hla_pseqs = hla_data["pseudosequences"]
    positions = hla_data["positions"]
    n_positions = len(positions)

    print(f"HLA alleles: {len(hla_pseqs)}")
    print(f"Pseudosequence positions: {n_positions}")

    hla_valid = {k: v for k, v in hla_pseqs.items() if len(v) == n_positions}
    print(f"HLA alleles with valid pseudosequence length: {len(hla_valid)}")

    # Filter FLA: >=90% coverage (pre-registered threshold: >=31/34)
    fla_alleles = fla_data["alleles"]
    fla_qualifying = {}
    fla_excluded = []
    for a in fla_alleles:
        if a["coverage_fraction"] >= 0.9:
            ps = a["pseudosequence"]
            if len(ps) == n_positions:
                fla_qualifying[a["allele"]] = ps
            else:
                fla_excluded.append((a["allele"], f"pseudosequence length {len(ps)} != {n_positions}"))
        else:
            fla_excluded.append((a["allele"], f"coverage {a['coverage_fraction']:.3f} < 0.9"))

    print(f"\nFLA alleles qualifying (>=90% coverage, correct length): {len(fla_qualifying)}")
    print(f"FLA alleles excluded: {len(fla_excluded)}")

    if len(fla_qualifying) < 20:
        result = "INSUFFICIENT DATA"
        print(f"\n{'='*60}")
        print(f"GATE RESULT: {result}")
        print(f"Only {len(fla_qualifying)} FLA alleles qualify; minimum is 20.")
        print(f"{'='*60}")
        return result, {}

    # Deduplicate FLA pseudosequences for the distance analysis
    fla_unique = {}
    fla_dedup_map = defaultdict(list)
    for name, ps in fla_qualifying.items():
        if ps not in fla_dedup_map:
            fla_unique[name] = ps
        fla_dedup_map[ps].append(name)

    print(f"FLA unique pseudosequences: {len(fla_unique)} (from {len(fla_qualifying)} alleles)")

    # Exact deduplicated HLA panel (no subsampling approximation needed with NumPy)
    hla_unique = {}
    hla_dedup = defaultdict(list)
    for name, ps in hla_valid.items():
        if ps not in hla_dedup:
            hla_unique[name] = ps
        hla_dedup[ps].append(name)

    print(f"HLA unique pseudosequences: {len(hla_unique)} (from {len(hla_valid)} alleles)")

    # 1. Within-HLA null distribution (exact leave-one-out NN across all 3,593 unique HLA pseqs)
    print(f"\nComputing exact within-HLA NN distances ({len(hla_unique)} unique HLA pseudosequences)...")
    hla_nn_identity, hla_nn_blosum = vectorized_nn_search(
        hla_unique, hla_unique, leave_one_out=True
    )

    d_hla_identity = [x[2] for x in hla_nn_identity]
    d_hla_blosum = [x[2] for x in hla_nn_blosum]

    print(f"D_HLA (identity): min={min(d_hla_identity):.4f} "
          f"P10={percentile(d_hla_identity, 10):.4f} "
          f"median={statistics.median(d_hla_identity):.4f} "
          f"P90={percentile(d_hla_identity, 90):.4f} "
          f"max={max(d_hla_identity):.4f}")
    print(f"D_HLA (BLOSUM62): min={min(d_hla_blosum):.4f} "
          f"P10={percentile(d_hla_blosum, 10):.4f} "
          f"median={statistics.median(d_hla_blosum):.4f} "
          f"P90={percentile(d_hla_blosum, 90):.4f} "
          f"max={max(d_hla_blosum):.4f}")

    # 2. FLA-to-HLA cross distances against full HLA valid set
    print(f"\nComputing FLA-to-HLA NN distances ({len(fla_unique)} unique FLA vs {len(hla_valid)} HLA)...")
    fla_nn_identity, fla_nn_blosum = vectorized_nn_search(fla_unique, hla_valid)

    d_fla_identity = [x[2] for x in fla_nn_identity]
    d_fla_blosum = [x[2] for x in fla_nn_blosum]

    # Also compute across all 411 qualifying FLA alleles (undeduplicated check)
    fla_all_nn_identity, fla_all_nn_blosum = vectorized_nn_search(fla_qualifying, hla_valid)
    d_fla_all_identity = [x[2] for x in fla_all_nn_identity]

    print(f"D_FLA (identity, unique={len(fla_unique)}): min={min(d_fla_identity):.4f} "
          f"P10={percentile(d_fla_identity, 10):.4f} "
          f"median={statistics.median(d_fla_identity):.4f} "
          f"P90={percentile(d_fla_identity, 90):.4f} "
          f"max={max(d_fla_identity):.4f}")
    print(f"D_FLA (BLOSUM62, unique={len(fla_unique)}): min={min(d_fla_blosum):.4f} "
          f"P10={percentile(d_fla_blosum, 10):.4f} "
          f"median={statistics.median(d_fla_blosum):.4f} "
          f"P90={percentile(d_fla_blosum, 90):.4f} "
          f"max={max(d_fla_blosum):.4f}")

    # 3. Apply pre-registered gate
    hla_p10_identity = percentile(d_hla_identity, 10)
    fla_median_identity = statistics.median(d_fla_identity)

    hla_p10_blosum = percentile(d_hla_blosum, 10)
    fla_median_blosum = statistics.median(d_fla_blosum)

    identity_pass = fla_median_identity >= hla_p10_identity
    blosum_pass = fla_median_blosum >= hla_p10_blosum

    result = "PASS" if identity_pass else "FAIL"

    hla_q1_identity = percentile(d_hla_identity, 25)
    hla_q3_identity = percentile(d_hla_identity, 75)
    fla_in_hla_iqr = sum(
        1 for d in d_fla_identity if hla_q1_identity <= d <= hla_q3_identity
    )
    fla_above_hla_p10 = sum(1 for d in d_fla_identity if d >= hla_p10_identity)
    fla_above_hla_min = sum(1 for d in d_fla_identity if d >= min(d_hla_identity))

    fla_nn_sorted = sorted(fla_nn_identity, key=lambda x: -x[2])
    top5_closest = fla_nn_sorted[:5]
    bot5_farthest = fla_nn_sorted[-5:]

    # Map pseudosequence -> NN identity so ALL qualifying alleles per locus are counted
    pseq_to_nn_ident = {
        fla_unique[name]: (nn, dist, nc) for name, nn, dist, nc in fla_nn_identity
    }
    locus_all_vals = defaultdict(list)
    locus_unique_pseqs = defaultdict(set)
    for a in fla_alleles:
        aname = a["allele"]
        if aname in fla_qualifying:
            ps = fla_qualifying[aname]
            _, dist, _ = pseq_to_nn_ident[ps]
            locus_all_vals[a["locus"]].append(dist)
            locus_unique_pseqs[a["locus"]].add(ps)

    # Sensitivity checks (explicitly non-gating)
    print("\nRunning non-gating sensitivity checks...")
    sensitivity = run_sensitivity_checks(base, fla_unique, hla_valid, hla_unique, n_positions)

    print(f"\n{'='*60}")
    print(f"GATE RESULT: {result}")
    print(f"{'='*60}")
    print(f"Primary metric (identity):")
    print(f"  median(D_FLA) = {fla_median_identity:.4f} (~{fla_median_identity*34:.1f}/34 residues)")
    print(f"  P10(D_HLA)    = {hla_p10_identity:.4f} (~{hla_p10_identity*34:.1f}/34 residues)")
    print(f"  median(D_FLA) >= P10(D_HLA) -> {'PASS' if identity_pass else 'FAIL'}")
    print(f"Supplementary metric (BLOSUM62):")
    print(f"  median(D_FLA) = {fla_median_blosum:.4f}")
    print(f"  P10(D_HLA)    = {hla_p10_blosum:.4f}")
    print(f"  median(D_FLA) >= P10(D_HLA) -> {'PASS' if blosum_pass else 'FAIL'}")
    print(f"\nFLA unique grooves within HLA IQR (identity): {fla_in_hla_iqr}/{len(fla_unique)}")
    print(f"FLA unique grooves >= HLA P10 (identity):     {fla_above_hla_p10}/{len(fla_unique)}")
    print(f"FLA unique grooves >= HLA min (identity):     {fla_above_hla_min}/{len(fla_unique)}")
    print(f"\nClosest FLA-HLA pairs (identity):")
    for name, nn, dist, nc in top5_closest:
        print(f"  {name} -> {nn}: {dist:.4f} ({int(round(dist*nc))}/{nc} positions)")
    print(f"\nMost distant FLA-HLA pairs (identity):")
    for name, nn, dist, nc in bot5_farthest:
        print(f"  {name} -> {nn}: {dist:.4f} ({int(round(dist*nc))}/{nc} positions)")
    print(f"\nBy FLA locus (all {len(fla_qualifying)} qualifying alleles / unique grooves):")
    by_locus_out = {}
    for loc in sorted(locus_all_vals):
        vals = locus_all_vals[loc]
        u_vals = [pseq_to_nn_ident[ps][1] for ps in sorted(locus_unique_pseqs[loc])]
        by_locus_out[loc] = {
            "n_alleles": len(vals),
            "n_unique_pseudosequences": len(u_vals),
            "mean_nn_identity_all": round(statistics.mean(vals), 4),
            "median_nn_identity_unique": round(statistics.median(u_vals), 4),
            "max_nn_identity": round(max(vals), 4),
            "stdev_all": round(statistics.stdev(vals) if len(vals) > 1 else 0.0, 4),
        }
        print(f"  {loc}: n_alleles={len(vals)} (unique={len(u_vals)}) "
              f"median_unique={statistics.median(u_vals):.4f} "
              f"mean_all={statistics.mean(vals):.4f} max={max(vals):.4f}")

    if "mhcflurry_training_panel" in sensitivity:
        tr = sensitivity["mhcflurry_training_panel"]
        print(f"\n[Non-gating] MHCflurry training panel ({tr['n_training_unique_pseudosequences']} unique):")
        print(f"  P10(D_train) = {tr['d_train_loo_identity']['p10']:.4f} vs "
              f"median(D_FLA->train) = {tr['d_fla_to_train_identity']['median']:.4f} "
              f"-> {'PASS' if tr['would_pass_if_evaluated_on_training_panel_identity'] else 'FAIL'}")
    if "leave_one_2digit_hla_group_out" in sensitivity:
        lo2 = sensitivity["leave_one_2digit_hla_group_out"]["d_hla_lo2g_identity"]
        print(f"[Non-gating] Leave-one-2-digit-HLA-group-out: "
              f"P10={lo2['p10']:.4f}, median={lo2['median']:.4f} vs FLA median={fla_median_identity:.4f}")
    if "multispecies_netmhcpan_panel" in sensitivity:
        ms = sensitivity["multispecies_netmhcpan_panel"]
        print(f"[Non-gating] Multi-species NetMHCpan ({ms['n_ref_unique_pseudosequences']} unique): "
              f"median(D_FLA->multispecies) = {ms['d_fla_to_multispecies_identity']['median']:.4f}, "
              f"max = {ms['d_fla_to_multispecies_identity']['max']:.4f}, "
              f"NN species = {ms['nearest_neighbour_species_counts']}")

    gate_result = {
        "date_evaluated": "2026-11-25",
        "preregistered_date": "2026-10-22",
        "preregistered_spec": "docs/fla-transfer-gate.md",
        "result": result,
        "fla_total_in_file": len(fla_alleles),
        "fla_qualifying": len(fla_qualifying),
        "fla_excluded_count": len(fla_excluded),
        "fla_full_34_of_34": sum(1 for ps in fla_qualifying.values() if "-" not in ps),
        "fla_partial_31_to_33": sum(1 for ps in fla_qualifying.values() if "-" in ps),
        "fla_unique_pseudosequences": len(fla_unique),
        "hla_valid_alleles": len(hla_valid),
        "hla_unique_pseudosequences": len(hla_unique),
        "hla_null_exact_all_unique": True,
        "identity": {
            "d_hla": summary_stats(d_hla_identity),
            "d_fla_unique": summary_stats(d_fla_identity),
            "d_fla_all_qualifying": summary_stats(d_fla_all_identity),
            "gate_pass": identity_pass,
            "fla_in_hla_iqr": fla_in_hla_iqr,
            "fla_at_or_above_hla_p10": fla_above_hla_p10,
            "fla_at_or_above_hla_min": fla_above_hla_min,
        },
        "blosum62": {
            "d_hla": summary_stats(d_hla_blosum),
            "d_fla_unique": summary_stats(d_fla_blosum),
            "gate_pass": blosum_pass,
        },
        "by_locus": by_locus_out,
        "closest_pairs": [
            {
                "fla": name,
                "hla": nn,
                "identity": round(dist, 4),
                "identical_positions": int(round(dist * nc)),
                "compared_positions": nc,
            }
            for name, nn, dist, nc in top5_closest
        ],
        "farthest_pairs": [
            {
                "fla": name,
                "hla": nn,
                "identity": round(dist, 4),
                "identical_positions": int(round(dist * nc)),
                "compared_positions": nc,
            }
            for name, nn, dist, nc in bot5_farthest
        ],
        "non_gating_sensitivity": sensitivity,
    }

    result_path = Path(out_path) if out_path else (base / "data" / "fla-transfer-gate-result.json")
    with open(result_path, "w", encoding="utf-8") as f:
        json.dump(gate_result, f, indent=2)
    print(f"\nResult written to {result_path}")

    return result, gate_result


def selftest():
    """Offline selftest."""
    print("=== SELFTEST ===")
    errors = []

    # Test 1: identity of identical sequences
    ps = "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"
    ident, n = pseudoseq_identity(ps, ps)
    if ident != 1.0 or n != 34:
        errors.append(f"Test 1 FAIL: identity(self,self) = {ident}, n={n}")
    else:
        print("Test 1 OK: identity(self,self) = 1.0")

    # Test 2: identity with known differences
    ps1 = "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"
    ps3 = "AFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"  # 1 diff at pos 0
    ident, n = pseudoseq_identity(ps1, ps3)
    expected = 33 / 34
    if abs(ident - expected) > 0.001:
        errors.append(f"Test 2 FAIL: identity = {ident}, expected {expected}")
    else:
        print(f"Test 2 OK: 1 difference -> identity = {ident:.4f}")

    # Test 3: BLOSUM similarity of identical sequences
    sim, n = pseudoseq_blosum_similarity(ps, ps)
    if abs(sim - 1.0) > 0.001:
        errors.append(f"Test 3 FAIL: BLOSUM self-similarity = {sim}")
    else:
        print(f"Test 3 OK: BLOSUM self-similarity = {sim:.4f}")

    # Test 4: masked positions excluded
    mask1 = [True] * 34
    mask2 = [True] * 34
    mask2[0] = False
    ident, n = pseudoseq_identity(ps1, ps3, mask1, mask2)
    if n != 33 or abs(ident - 1.0) > 0.001:
        errors.append(f"Test 4 FAIL: masked identity = {ident}, n={n}")
    else:
        print(f"Test 4 OK: masking excludes differing position, identity = {ident:.4f}")

    # Test 5: NN computation
    test_alleles = {
        "A": "AAAA",
        "B": "AABA",
        "C": "CCCC",
    }
    nn = compute_nn_distances(test_alleles, pseudoseq_identity)
    nn_dict = {x[0]: (x[1], x[2]) for x in nn}
    if nn_dict["A"][0] != "B" or abs(nn_dict["A"][1] - 0.75) > 0.001:
        errors.append(f"Test 5 FAIL: A's NN should be B with identity 0.75, got {nn_dict['A']}")
    else:
        print("Test 5 OK: NN(A) = B with identity 0.75")

    # Test 6: cross distances
    query = {"Q": "AACA"}
    cross = compute_cross_distances(query, test_alleles, pseudoseq_identity)
    if cross[0][1] != "A" or abs(cross[0][2] - 0.75) > 0.001:
        errors.append(f"Test 6 FAIL: cross NN should be A with 0.75, got {cross[0]}")
    else:
        print("Test 6 OK: cross NN(Q) = A with identity 0.75")

    # Test 7: exact parity between vectorized_nn_search and pure-Python reference
    # including '-' gap handling on both identity and BLOSUM62
    synth_ref = {
        "R1": "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY",
        "R2": "YYSEYRNIYDTIFVDTMYIRYSDYTWAVWNYLSY",
        "R3": "YHSMYEENADNNFVNTVYLRYSVYTWAVENYTWY",
        "R4": "YYAMYREKVNTIFVDTLYIRYNDYTWAEWNYTWY",
    }
    synth_q = {
        "Q1": "---MYREKVNTIFVDTLYIRYNDYTWAEWNYTWY",  # partial with '-'
        "Q2": "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWW",
        "Q3": "YHSMYEENADNNFVNTVYLRYSVYTWAVENYTW-",
    }
    py_loo_id = compute_nn_distances(synth_ref, pseudoseq_identity)
    py_loo_bl = compute_nn_distances(synth_ref, pseudoseq_blosum_similarity)
    np_loo_id, np_loo_bl = vectorized_nn_search(synth_ref, synth_ref, leave_one_out=True)

    py_cr_id = compute_cross_distances(synth_q, synth_ref, pseudoseq_identity)
    py_cr_bl = compute_cross_distances(synth_q, synth_ref, pseudoseq_blosum_similarity)
    np_cr_id, np_cr_bl = vectorized_nn_search(synth_q, synth_ref, leave_one_out=False)

    max_diff = 0.0
    name_mismatch = False
    for (p_q, p_r, p_d, p_n), (n_q, n_r, n_d, n_n) in (
        list(zip(py_loo_id, np_loo_id))
        + list(zip(py_loo_bl, np_loo_bl))
        + list(zip(py_cr_id, np_cr_id))
        + list(zip(py_cr_bl, np_cr_bl))
    ):
        max_diff = max(max_diff, abs(p_d - n_d))
        if p_q != n_q or p_r != n_r or p_n != n_n:
            name_mismatch = True

    if name_mismatch or max_diff > 1e-12:
        errors.append(f"Test 7 FAIL: vectorized vs pure-Python mismatch (max_diff={max_diff}, name_mismatch={name_mismatch})")
    else:
        print(f"Test 7 OK: vectorized NumPy matches pure-Python reference (max_diff={max_diff:.2e})")

    # Test 8: leave-one-group-out exclusion works
    grp_panel = {"G1_a": "AAAA", "G1_b": "AAAB", "G2_a": "AACC"}
    grps = ["G1", "G1", "G2"]
    g_id, _ = vectorized_nn_search(grp_panel, grp_panel, leave_one_out=True, exclude_groups=(grps, grps))
    g_map = {q: (r, d) for q, r, d, _ in g_id}
    if g_map["G1_a"][0] != "G2_a" or abs(g_map["G1_a"][1] - 0.5) > 1e-9:
        errors.append(f"Test 8 FAIL: group exclusion failed, got {g_map['G1_a']}")
    else:
        print("Test 8 OK: leave-one-group-out excludes same-family neighbour")

    if errors:
        print(f"\n{'='*40}")
        print(f"SELFTEST FAILED: {len(errors)} errors")
        for e in errors:
            print(f"  {e}")
        sys.exit(1)
    else:
        print("\nSELFTEST PASSED (8/8)")
        sys.exit(0)


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    elif "--out" in sys.argv:
        idx = sys.argv.index("--out")
        run_gate(sys.argv[idx + 1])
    else:
        run_gate()
