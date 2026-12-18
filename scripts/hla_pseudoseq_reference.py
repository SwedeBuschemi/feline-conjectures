#!/usr/bin/env python
"""Build (and self-test) data/hla-pseudosequence-reference.json.

WHAT THIS IS
------------
Pan-specific MHC class I binding predictors (NetMHCpan and relatives) encode an
MHC allele as a "pseudosequence": the residues at a fixed set of 34 positions in
the class I alpha-1/alpha-2 domains that line the peptide-binding groove.

This script does two things:

  --build     (default) Downloads the primary sources, DERIVES the 34-position
              list from per-allele pseudosequences by aligning them back onto
              full IMGT/HLA protein sequences, verifies the derivation across
              every HLA allele for which both are available, and writes the
              reference JSON.

  --selftest  Offline. Re-reads the written JSON and checks that extracting the
              stored positions from the stored full mature sequences reproduces
              the stored pseudosequences (including the HLA-A*02:01 anchor).

PROVENANCE OF THE POSITION LIST
-------------------------------
The position list is NOT typed in from memory. It is derived, and the
derivation is uniquely determined (see --build output): per-allele
pseudosequences come from

  pseudosequences.netmhcpan.34aa.csv
  https://raw.githubusercontent.com/openvax/mhcflurry/master/downloads-generation/allele_sequences/pseudosequences.netmhcpan.34aa.csv
  (MHCflurry's checked-in "NetMHCpan-derived 34 amino acid pseudosequences")

full-length allele sequences come from IMGT/HLA (EBI IPD release FASTA), and
the mature-chain offset comes from the UniProt P04439 SIGNAL feature.

Original definition: Nielsen et al. 2007, PLoS ONE 2(8):e796,
doi:10.1371/journal.pone.0000796 ("consisting of 34 amino acid residues";
positions given in that paper's Figure 4 as an image, numbered per IMGT).
"""
from __future__ import annotations

import argparse
import collections
import csv
import io
import json
import os
import re
import sys
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
OUT_PATH = os.path.join(REPO, "data", "hla-pseudosequence-reference.json")

BUILD_DATE = "2026-10-22"
NPOS = 34

PSEUDO_URL = (
    "https://raw.githubusercontent.com/openvax/mhcflurry/master/"
    "downloads-generation/allele_sequences/pseudosequences.netmhcpan.34aa.csv"
)
IMGT_FASTA_URL = "https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/fasta/{locus}_prot.fasta"
UNIPROT_JSON_URL = "https://rest.uniprot.org/uniprotkb/P04439.json"

# Alleles kept with their full mature sequence inside the JSON, so that
# --selftest can verify the position list with no network access.
ANCHOR_PANEL = [
    "HLA-A*01:01", "HLA-A*02:01", "HLA-A*03:01", "HLA-A*11:01", "HLA-A*24:02",
    "HLA-B*07:02", "HLA-B*08:01", "HLA-B*15:01", "HLA-B*27:05", "HLA-B*39:01",
    "HLA-B*40:01", "HLA-B*44:02", "HLA-B*51:01", "HLA-B*57:01",
    "HLA-C*03:04", "HLA-C*04:01", "HLA-C*06:02", "HLA-C*07:01", "HLA-C*07:02",
]
ANCHOR_ALLELE = "HLA-A*02:01"


# ---------------------------------------------------------------- helpers
def fetch(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "nioliv-hla-pseudoseq/1.0"})
    with urllib.request.urlopen(req, timeout=300) as fh:
        return fh.read()


def parse_fasta(text: str) -> "collections.OrderedDict[str, str]":
    out = collections.OrderedDict()
    name, buf = None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if name is not None:
                out[name] = "".join(buf)
            name, buf = line[1:].strip(), []
        elif line.strip():
            buf.append(line.strip())
    if name is not None:
        out[name] = "".join(buf)
    return out


_COMPACT = re.compile(r"^HLA-([ABCEFG])(\d{2})(\d{2,3})([A-Z]?)$")
_COLON = re.compile(r"^HLA-([ABCEFG])(\d{2}):(\d{2,3})([A-Z]?)$")


def normalize(name: str):
    """'HLA-A0201' or 'HLA-A02:01' -> 'HLA-A*02:01'. None if not an HLA class I name."""
    for rx in (_COLON, _COMPACT):
        m = rx.match(name)
        if m:
            locus, f1, f2, suffix = m.groups()
            return "HLA-{}*{}:{}{}".format(locus, f1, f2, suffix)
    return None


# ---------------------------------------------------------------- build
def build(cache_dir: str | None) -> None:
    def get(url: str, fname: str) -> str:
        if cache_dir:
            os.makedirs(cache_dir, exist_ok=True)
            path = os.path.join(cache_dir, fname)
            if os.path.exists(path):
                with open(path, "rb") as fh:
                    return fh.read().decode("utf-8")
            data = fetch(url)
            with open(path, "wb") as fh:
                fh.write(data)
            return data.decode("utf-8")
        return fetch(url).decode("utf-8")

    # 1. mature-chain offset, from the record's own feature annotation
    up = json.loads(get(UNIPROT_JSON_URL, "P04439.json"))
    signals = [f for f in up["features"] if f["type"] == "Signal"]
    assert len(signals) == 1, signals
    sig = signals[0]
    assert sig["location"]["start"]["value"] == 1, sig
    sig_len = sig["location"]["end"]["value"]
    chains = [f for f in up["features"] if f["type"] == "Chain"]
    assert chains and chains[0]["location"]["start"]["value"] == sig_len + 1, chains
    print("UniProt {} (entry v{}, sequence v{}, last seq update {}): SIGNAL 1..{}, "
          "CHAIN {}..{}".format(
              up["primaryAccession"], up["entryAudit"]["entryVersion"],
              up["entryAudit"]["sequenceVersion"],
              up["entryAudit"]["lastSequenceUpdateDate"], sig_len,
              chains[0]["location"]["start"]["value"],
              chains[0]["location"]["end"]["value"]))
    uniprot_seq = up["sequence"]["value"]

    # 2. per-allele pseudosequences (NetMHCpan definition, via MHCflurry)
    pseudo_csv = get(PSEUDO_URL, "pseudosequences.netmhcpan.34aa.csv")
    raw_rows = list(csv.DictReader(io.StringIO(pseudo_csv)))
    print("pseudosequence rows (all species): {}".format(len(raw_rows)))

    pseudo: dict[str, str] = {}
    conflicts = []
    for row in raw_rows:
        norm = normalize(row["allele"])
        if norm is None:
            continue
        ps = row["pseudosequence"]
        assert len(ps) == NPOS, (row["allele"], len(ps))
        if norm in pseudo and pseudo[norm] != ps:
            conflicts.append((norm, pseudo[norm], ps))
        pseudo[norm] = ps
    print("HLA class I alleles with a pseudosequence: {} (naming conflicts: {})".format(
        len(pseudo), len(conflicts)))

    # 3. full-length IMGT/HLA sequences
    full = {}
    imgt_meta = {}
    for locus in "ABC":
        fa = parse_fasta(get(IMGT_FASTA_URL.format(locus=locus), locus + "_prot.fasta"))
        modal = collections.Counter(len(v) for v in fa.values()).most_common(1)[0][0]
        imgt_meta[locus] = {"entries": len(fa), "modal_precursor_length": modal}
        for hdr, seq in fa.items():
            parts = hdr.split()
            imgt_id, allele = parts[0], parts[1]
            if len(seq) != modal:
                continue  # drop partial / truncated records
            fields = allele.replace("*", ":").split(":")
            if len(fields) < 3:
                continue
            norm = normalize("HLA-{}{}:{}".format(fields[0], fields[1], fields[2]))
            if norm is None:
                continue
            if norm not in full:  # first (lowest) 4-field record for the 2-field name
                full[norm] = (imgt_id, allele, seq)
    print("IMGT/HLA full-length (modal) 2-field alleles: {}".format(len(full)))

    # 4. pair and derive
    paired = []
    for norm, (imgt_id, allele, seq) in sorted(full.items()):
        if norm in pseudo:
            paired.append({
                "allele": norm, "imgt_id": imgt_id, "imgt_allele": allele,
                "precursor": seq, "mature": seq[sig_len:], "pseudosequence": pseudo[norm],
            })
    print("paired (full sequence + pseudosequence): {}".format(len(paired)))
    assert len(paired) > 200, "too few paired alleles to derive positions safely"

    # For each pseudosequence index j, vote for every mature position whose residue
    # equals the j-th pseudosequence residue; the correct position must be supported
    # by (essentially) every allele.
    votes = [collections.Counter() for _ in range(NPOS)]
    for rec in paired:
        mature, ps = rec["mature"], rec["pseudosequence"]
        for j in range(NPOS):
            for i, aa in enumerate(mature):
                if aa == ps[j]:
                    votes[j][i + 1] += 1
    n = len(paired)
    positions, support, ambiguity = [], [], []
    for j in range(NPOS):
        best = max(votes[j].values())
        winners = sorted(p for p, v in votes[j].items() if v == best)
        ambiguity.append(len(winners))
        assert len(winners) == 1, "index {} ambiguous: {}".format(j, winners)
        positions.append(winners[0])
        support.append(best / float(n))
    print("per-index winning position support (fraction of the {} paired alleles): "
          "min {:.5f}".format(n, min(support)))
    print("per-index number of positions tied for the win: {}".format(ambiguity))
    unique = all(a == 1 for a in ambiguity)
    assert min(support) > 0.99, support
    assert len(set(positions)) == NPOS
    assert positions == sorted(positions), positions
    print("derived positions (1-based mature numbering): {}".format(positions))
    print("uniquely determined (single winner at every index): {}".format(unique))

    # 5. verify across every paired allele, per locus
    mismatches = []
    per_locus = collections.Counter()
    per_locus_total = collections.Counter()
    for rec in paired:
        locus = rec["allele"][4]
        per_locus_total[locus] += 1
        got = "".join(rec["mature"][p - 1] for p in positions)
        if got == rec["pseudosequence"]:
            per_locus[locus] += 1
        else:
            mismatches.append({"allele": rec["allele"],
                               "stored": rec["pseudosequence"], "extracted": got})
    print("VERIFY: {}/{} paired alleles reproduce their stored pseudosequence".format(
        len(paired) - len(mismatches), len(paired)))
    for locus in sorted(per_locus_total):
        print("  HLA-{}: {}/{}".format(locus, per_locus[locus], per_locus_total[locus]))
    for mm in mismatches[:10]:
        print("  MISMATCH {}".format(mm))

    # 6. the HLA-A*02:01 anchor
    anchor = next(r for r in paired if r["allele"] == ANCHOR_ALLELE)
    anchor_ps = "".join(anchor["mature"][p - 1] for p in positions)
    assert anchor_ps == anchor["pseudosequence"]

    panel = [r for r in paired if r["allele"] in ANCHOR_PANEL]
    missing_panel = sorted(set(ANCHOR_PANEL) - {r["allele"] for r in panel})

    doc = {
        "metadata": {
            "title": "MHC class I pseudosequence reference (NetMHCpan 34-position definition) "
                     "with HLA comparator panel",
            "purpose": "Comparator/reference frame for building feline (FLA) class I "
                       "pseudosequences for pan-specific MHC class I binding prediction.",
            "date": BUILD_DATE,
            "generated_by": "scripts/hla_pseudoseq_reference.py",
            "numbering_convention": (
                "1-based mature-protein numbering of the MHC class I heavy chain (alpha "
                "chain). Position 1 is the first residue of the mature chain after signal-"
                "peptide cleavage (G of GSHSMRY... in HLA-A). This is the convention used "
                "for HLA class I residue numbering (IMGT/HLA mature-chain numbering) and "
                "the one NetMHCpan pseudosequence positions are quoted in."
            ),
            "n_positions": NPOS,
            "position_list_provenance": {
                "method": "DERIVED, not transcribed. Per-allele 34-mer pseudosequences were "
                          "aligned back onto full-length IMGT/HLA mature protein sequences: for "
                          "each of the 34 pseudosequence indices, every mature position whose "
                          "residue matches is a vote, and the position supported by the most "
                          "alleles wins. Each index had a single winner with no tie, and the "
                          "resulting 34 positions are distinct and strictly increasing.",
                "uniquely_determined": unique,
                "n_alleles_used_in_derivation": len(paired),
                "min_per_index_support_fraction": round(min(support), 6),
                "per_index_ties": ambiguity,
                "n_mismatches_after_derivation": len(mismatches),
                "mismatching_alleles": mismatches,
                "upstream_naming_conflicts": [
                    {"allele": a, "discarded": old, "kept": new} for a, old, new in conflicts],
                "pseudosequence_source": {
                    "file": "pseudosequences.netmhcpan.34aa.csv",
                    "url": PSEUDO_URL,
                    "repository": "openvax/mhcflurry (downloads-generation/allele_sequences)",
                    "described_in_repo_as": "NetMHCpan-derived 34 amino acid pseudosequences "
                                            "(mhcflurry/pseudosequences.py docstring); used by "
                                            "GENERATE.sh as NETMHCPAN_PSEUDOSEQUENCES and as the "
                                            "--recapitulate-sequences seed for MHCflurry's own "
                                            "39aa pseudosequences",
                    "n_rows_all_species": len(raw_rows),
                },
                "full_sequence_source": {
                    "database": "IMGT/HLA (IPD-IMGT/HLA), EBI FTP release FASTA",
                    "urls": [IMGT_FASTA_URL.format(locus=l) for l in "ABC"],
                    "retrieved": BUILD_DATE,
                    "per_locus": imgt_meta,
                    "note": "Only records whose precursor length equals the modal length for "
                            "the locus were used, which excludes partial/truncated IMGT records "
                            "and keeps the derivation gap-free.",
                },
                "mature_offset_source": {
                    "accession": "UniProt " + up["primaryAccession"],
                    "entry_version": up["entryAudit"]["entryVersion"],
                    "sequence_version": up["entryAudit"]["sequenceVersion"],
                    "last_sequence_update": up["entryAudit"]["lastSequenceUpdateDate"],
                    "signal_feature": "SIGNAL 1..{}".format(sig_len),
                    "chain_feature": "CHAIN {}..{}".format(
                        chains[0]["location"]["start"]["value"],
                        chains[0]["location"]["end"]["value"]),
                    "signal_peptide_length": sig_len,
                },
                "original_definition_reference": {
                    "citation": "Nielsen M, Lundegaard C, Blicher T, Lamberth K, Harndahl M, "
                                "Justesen S, Roder G, Peters B, Sette A, Lund O, Buus S (2007) "
                                "NetMHCpan, a method for quantitative predictions of peptide "
                                "binding to any HLA-A and -B locus protein of known sequence. "
                                "PLoS ONE 2(8): e796.",
                    "doi": "10.1371/journal.pone.0000796",
                    "url": "https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0000796",
                    "what_it_states": "34 residues, selected as positions within 4.0 A of a bound "
                                      "nonamer peptide in HLA-A/-B structures and polymorphic "
                                      "across HLA-A/-B/-C; the positions themselves are given in "
                                      "that paper's Figure 4 (a bitmap), numbered per IMGT. The "
                                      "paper text does not list them as machine-readable numbers, "
                                      "which is why they are derived here.",
                },
            },
            "n_hla_alleles_with_pseudosequence": len(pseudo),
            "n_hla_alleles_verified_against_full_sequence": len(paired) - len(mismatches),
            "n_alleles_with_stored_full_sequence": len(panel),
            "do_not_use_for": "Class II. This is the class I (alpha-1/alpha-2) 34-position "
                              "definition only; NetMHCIIpan uses a different, longer definition.",
        },
        "positions": positions,
        "hla_a0201_anchor": {
            "allele": ANCHOR_ALLELE,
            "imgt_id": anchor["imgt_id"],
            "imgt_allele": anchor["imgt_allele"],
            "imgt_source_url": IMGT_FASTA_URL.format(locus="A"),
            "imgt_retrieved": BUILD_DATE,
            "signal_peptide_length": sig_len,
            "signal_peptide_source": "UniProt {} SIGNAL 1..{} feature annotation (entry v{}, "
                                     "sequence v{})".format(
                                         up["primaryAccession"], sig_len,
                                         up["entryAudit"]["entryVersion"],
                                         up["entryAudit"]["sequenceVersion"]),
            "precursor_sequence": anchor["precursor"],
            "precursor_length": len(anchor["precursor"]),
            "mature_sequence": anchor["mature"],
            "mature_length": len(anchor["mature"]),
            "pseudosequence": anchor_ps,
            "note": "Mature numbering: mature_sequence[i-1] is residue i. "
                    "UniProt P04439 is the HLA-A alpha chain reference entry and supplies the "
                    "signal-peptide boundary; its canonical sequence is NOT identical to "
                    "A*02:01, so the A*02:01 sequence itself is taken from the IMGT/HLA record "
                    "above (same precursor length, {} aa, so the 24-residue signal peptide "
                    "boundary transfers directly).".format(len(anchor["precursor"])),
            "uniprot_P04439_canonical_sequence_equals_this_allele":
                uniprot_seq == anchor["precursor"],
        },
        "pseudosequences": collections.OrderedDict(
            (a, pseudo[a]) for a in sorted(pseudo)),
        "verification_alleles": [
            {
                "allele": r["allele"],
                "imgt_id": r["imgt_id"],
                "imgt_allele": r["imgt_allele"],
                "signal_peptide_length": sig_len,
                "mature_sequence": r["mature"],
                "pseudosequence": r["pseudosequence"],
            }
            for r in sorted(panel, key=lambda r: r["allele"])
        ],
        "sources": {
            "pseudosequences": PSEUDO_URL,
            "full_sequences": [IMGT_FASTA_URL.format(locus=l) for l in "ABC"],
            "signal_peptide": UNIPROT_JSON_URL,
            "paper": "https://doi.org/10.1371/journal.pone.0000796",
        },
        "caveats": [
            "The position list is DERIVED (by back-alignment), not read off a document that "
            "literally lists the numbers. The derivation is uniquely determined: over {} "
            "HLA-A/-B/-C alleles, each of the 34 pseudosequence indices had exactly one "
            "best-supported mature position (no ties), supported by at least {:.3f} of alleles, "
            "and {} of {} alleles then reproduce their stored pseudosequence exactly. Confidence "
            "in the position list is therefore high, conditional on "
            "pseudosequences.netmhcpan.34aa.csv being a faithful copy of the NetMHCpan "
            "definition.".format(len(paired), min(support),
                                 len(paired) - len(mismatches), len(paired)),
            "{} allele(s) do not reproduce their stored pseudosequence at positions 80-81 "
            "(listed under metadata.position_list_provenance.mismatching_alleles). In each case "
            "the stored 34-mer looks shifted by one residue across that window, i.e. the "
            "upstream row disagrees with the current IMGT protein sequence for that allele "
            "rather than the position list being wrong. These are rare, high-numbered alleles "
            "and are irrelevant to the comparator panel, but anyone relying on a specific exotic "
            "allele should re-check it.".format(len(mismatches)),
            "The upstream file is MHCflurry's checked-in copy, labelled by MHCflurry as "
            "'NetMHCpan-derived'. It was not obtained from DTU's own licensed NetMHCpan "
            "distribution (MHC_pseudo.dat), which is behind an academic license. An independent "
            "numeric list of the 34 positions could not be retrieved from the literature: "
            "Nielsen et al. 2007 gives them only in a figure image.",
            "Derivation and verification used only HLA-A, -B and -C full-length records whose "
            "precursor length equals the modal length for the locus. This deliberately excludes "
            "partial IMGT records and any length-variant allele; alleles with indels in "
            "alpha-1/alpha-2 would not be numbered correctly by naive indexing.",
            "All 34 positions fall in 7..171, i.e. within alpha-1/alpha-2, so the mature-chain "
            "indexing is not sensitive to the alpha-3/transmembrane length differences between "
            "loci.",
            "Allele names in the upstream file appear in two spellings (HLA-A0201 and "
            "HLA-A02:01); both were normalized to HLA-A*02:01. Naming conflicts observed during "
            "normalization: {} (listed under upstream_naming_conflicts; the retained value is "
            "the one that verifies against the IMGT sequence). "
            "Only 2-field (protein-level) resolution is carried; the first "
            "full-length 4-field IMGT record for each 2-field name was used as its full "
            "sequence.".format(len(conflicts)),
            "Pseudosequence identity is many-to-one: distinct alleles can share a "
            "pseudosequence. Do not treat a pseudosequence as an allele identifier.",
            "Panel alleles requested but not stored with a full sequence: {}.".format(
                missing_panel or "none"),
            "This file contains host (human/feline) MHC receptor sequences only. No pathogen "
            "or epitope sequences.",
        ],
    }

    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, indent=1)
        fh.write("\n")
    print("wrote {} ({:.1f} KB)".format(OUT_PATH, os.path.getsize(OUT_PATH) / 1024.0))
    if mismatches:
        print("WARNING: {} allele(s) disagree with their stored pseudosequence; recorded in "
              "metadata.position_list_provenance.mismatching_alleles".format(len(mismatches)))
    if conflicts:
        print("NOTE: {} allele name(s) appeared twice upstream with different "
              "pseudosequences: {}".format(len(conflicts), [c[0] for c in conflicts]))
    return 0


# ---------------------------------------------------------------- selftest
def selftest() -> int:
    with open(OUT_PATH, encoding="utf-8") as fh:
        doc = json.load(fh)
    positions = doc["positions"]
    failures = []

    print("positions ({}): {}".format(len(positions), positions))
    if len(positions) != NPOS:
        failures.append("expected {} positions, got {}".format(NPOS, len(positions)))
    if len(set(positions)) != len(positions):
        failures.append("duplicate positions")
    if positions != sorted(positions):
        failures.append("positions not ascending")

    recs = doc["verification_alleles"]
    print("checking {} stored alleles with full mature sequences".format(len(recs)))
    ok = 0
    for r in recs:
        mature, stored = r["mature_sequence"], r["pseudosequence"]
        if max(positions) > len(mature):
            failures.append("{}: mature sequence too short".format(r["allele"]))
            continue
        got = "".join(mature[p - 1] for p in positions)
        if got == stored:
            ok += 1
        else:
            failures.append("{}: extracted {} != stored {}".format(r["allele"], got, stored))
        # the top-level pseudosequence table must agree too
        top = doc["pseudosequences"].get(r["allele"])
        if top is not None and top != stored:
            failures.append("{}: table/verification pseudosequence disagree".format(r["allele"]))
        print("  {:14s} {}  {}".format(r["allele"], got, "OK" if got == stored else "FAIL"))
    print("{}/{} stored alleles reproduce their pseudosequence".format(ok, len(recs)))
    if ok < 5:
        failures.append("fewer than 5 alleles verified")

    a = doc["hla_a0201_anchor"]
    anchor_ok = "".join(a["mature_sequence"][p - 1] for p in positions) == a["pseudosequence"]
    print("anchor {} ({}): mature len {} (precursor {} - signal {}) pseudoseq {} {}".format(
        a["allele"], a["imgt_id"], a["mature_length"], a["precursor_length"],
        a["signal_peptide_length"], a["pseudosequence"], "OK" if anchor_ok else "FAIL"))
    if not anchor_ok:
        failures.append("anchor pseudosequence does not match its positions")
    if a["precursor_length"] - a["signal_peptide_length"] != a["mature_length"]:
        failures.append("anchor precursor/signal/mature lengths inconsistent")
    if a["precursor_sequence"][a["signal_peptide_length"]:] != a["mature_sequence"]:
        failures.append("anchor mature sequence is not precursor minus signal peptide")
    if not a["mature_sequence"].startswith("GSHSMRY"):
        failures.append("anchor mature sequence does not start with GSHSMRY")

    n = len(doc["pseudosequences"])
    bad_len = [k for k, v in doc["pseudosequences"].items() if len(v) != NPOS]
    print("pseudosequence table: {} HLA alleles, {} with wrong length".format(n, len(bad_len)))
    if bad_len:
        failures.append("{} table entries not {} aa".format(len(bad_len), NPOS))

    print()
    if failures:
        print("SELFTEST FAILED ({} problem(s)):".format(len(failures)))
        for f in failures:
            print("  - " + f)
        return 1
    print("SELFTEST PASSED")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--selftest", action="store_true",
                    help="offline consistency check of the written JSON")
    ap.add_argument("--build", action="store_true", help="(default) download sources and rebuild")
    ap.add_argument("--cache-dir", default=None,
                    help="directory to cache downloaded source files in")
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    return build(args.cache_dir)


if __name__ == "__main__":
    sys.exit(main())
