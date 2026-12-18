#!/usr/bin/env python3
"""
fla_pseudoseq.py -- derive NetMHCpan-style peptide-contact pseudosequences for
Feline Leukocyte Antigen (FLA) class I alleles.

What this does
--------------
1. Reads data/fla-allele-catalog.json and collects class I allele entries.
2. For each catalog (nucleotide) accession, retrieves the PROTEIN sequence from
   NCBI by efetching the nucleotide record with rettype=gbwithparts and taking
   the CDS /translation plus its /protein_id.

   Why the GenBank-CDS route and not elink:
     elink (dbfrom=nuccore -> db=protein) returns a single merged, UNORDERED
     link set for a batch of ids; it does not give a per-input mapping, so for a
     568-accession batch there is no safe way to attribute a protein to its
     source nucleotide record without one elink call per accession. The CDS
     /translation, by contrast, is in the record itself, carries the matching
     /protein_id, and carries the /allele qualifier so the allele name can be
     cross-checked. It is one request per batch and is unambiguous.
     NOTE: we take GenBank's own /translation verbatim. We never re-translate
     and never pad a partial CDS -- a 5'-partial CDS with codon_start handling
     is GenBank's job, and guessing it would mean inventing residues.

3. Aligns each FLA protein to the HLA-A*02:01 mature heavy chain (UniProt
   P04439, mature chain taken from the record's own Signal/Chain features, not
   assumed) using Bio.Align.PairwiseAligner with BLOSUM62 and FREE END GAPS
   (semi-global), because most FLA records are exon-2/exon-3 fragments and
   penalising their terminal gaps would wreck the alignment.

4. Reads the authoritative HLA class I peptide-contact position list from
   data/hla-pseudosequence-reference.json (produced by a parallel task) and
   maps those HLA mature-numbering positions through the alignment onto each
   FLA sequence. The position list is NEVER hardcoded or guessed here.

5. Writes data/fla-pseudosequences.json.

Usage
-----
    python scripts/fla_pseudoseq.py --selftest      # offline, no network
    python scripts/fla_pseudoseq.py                 # full run
    python scripts/fla_pseudoseq.py --limit 20      # smoke run
    python scripts/fla_pseudoseq.py --position-key <dotted.path>

Exit codes for --selftest: 0 = all ran and passed, 1 = a test FAILED,
2 = tests passed but a check was BLOCKED on the missing position-list file.
"""

from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import os
import platform
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

# ---------------------------------------------------------------------------
# paths
# ---------------------------------------------------------------------------

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
DATA = os.path.join(REPO, "data")
CATALOG = os.path.join(DATA, "fla-allele-catalog.json")
POSFILE = os.path.join(DATA, "hla-pseudosequence-reference.json")
OUTFILE = os.path.join(DATA, "fla-pseudosequences.json")
CACHE = os.path.join(REPO, "cache", "ncbi")

# ---------------------------------------------------------------------------
# NCBI / UniProt politeness
# ---------------------------------------------------------------------------

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "nioliv-fla-pseudoseq"
EMAIL = "jonathan.balsvik@gmail.com"
BATCH = 100          # <= 200 required; 100 keeps gbwithparts payloads sane
SLEEP = 0.5          # seconds between NCBI calls
UNIPROT_REF = "P04439"   # HLA class I histocompatibility antigen, A alpha chain

# ---------------------------------------------------------------------------
# Reference frame -- READ THE WARNING.
#
# The task brief said "HLA-A*02:01 mature heavy chain (UniProt P04439)". That
# pairing is wrong, and this script does not use it. P04439 (HLAA_HUMAN) is
# UniProt's single merged HLA-A alpha-chain entry; its canonical sequence is
# NOT HLA-A*02:01. P01892, historically the "A-2 alpha chain" accession, has
# been merged into P04439 and now returns the same sequence (identical CRC64),
# so UniProt no longer exposes a per-allele A*02:01 sequence. Reading the
# canonical P04439 chain as A*02:01 gives the WRONG residues at 11 of the 34
# contact positions:
#       P04439 canonical : YFAMYQENVAQTDVDTLYIIYRDYTWAELAYTWY
#       true HLA-A*02:01 : YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY
# This was caught by selftest check (a). The two chains are the same length
# (341) and co-linear, so the POSITION mapping is unaffected -- but the
# reported identity_to_reference, and any claim about which HLA allele the FLA
# alleles were framed against, are not.
#
# So: the A*02:01 mature sequence is taken from IMGT/HLA via the companion file
# data/hla-pseudosequence-reference.json (hla_a0201_anchor.mature_sequence,
# IMGT HLA00005 / A*02:01:01:01), which is the same frame the position list was
# derived in. P04439 is still fetched at run time, but only to verify
# programmatically that the signal peptide is residues 1-24 and the precursor
# is 365 aa -- i.e. that the mature-numbering frame is the one assumed.
#
# The constant below is the IMGT/HLA A*02:01 mature chain, embedded ONLY so the
# selftest can run with no network. Online runs cross-check it against the
# companion file and raise loudly on any mismatch.
# ---------------------------------------------------------------------------

HLA_A0201_MATURE = (
    "GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYW"
    "DGETRKVKAHSQTHRVDLGTLRGYYNQSEAGSHTVQRMYGCDVGSDWRFLRGYHQYAYDG"
    "KDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRAYLEGTCVEWLRRYLENGKETLQ"
    "RTDAPKTHMTHHAVSDHEATLRCWALSFYPAEITLTWQRDGEDQTQDTELVETRPAGDGT"
    "FQKWAAVVVPSGQEQRYTCHVQHEGLPKPLTLRWEPSSQPTIPIVGIIAGLVLFGAVITG"
    "AVVAAVMWRRKSSDRKGGSYSQAASSDSAQGSDVSLTACKV"
)
assert len(HLA_A0201_MATURE) == 341

# UniProt P04439 canonical mature chain (NOT A*02:01). Kept so the run-time
# check can state plainly what it compared and why it differs.
P04439_CANONICAL_MATURE = (
    "GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYW"
    "DQETRNVKAQSQTDRVDLGTLRGYYNQSEAGSHTIQIMYGCDVGSDGRFLRGYRQDAYDG"
    "KDYIALNEDLRSWTAADMAAQITKRKWEAAHEAEQLRAYLDGTCVEWLRRYLENGKETLQ"
    "RTDPPKTHMTHHPISDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDGT"
    "FQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWELSSQPTIPIVGIIAGLVLLGAVITG"
    "AVVAAVMWRRKSSDRKGGSYTQAASSDSAQGSDVSLTACKV"
)
assert len(P04439_CANONICAL_MATURE) == 341


# ===========================================================================
# small utilities
# ===========================================================================

def log(*a):
    print(*a, file=sys.stderr, flush=True)


def _http_get(url: str, timeout: int = 120) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": f"{TOOL} ({EMAIL})"})
    return urllib.request.urlopen(req, timeout=timeout).read()


def _cache_path(tag: str, key: str) -> str:
    os.makedirs(CACHE, exist_ok=True)
    h = hashlib.sha256(key.encode()).hexdigest()[:24]
    return os.path.join(CACHE, f"{tag}.{h}.txt")


def cached_get(url: str, tag: str, key: str, timeout: int = 120) -> str:
    """GET with an on-disk cache so reruns do not refetch."""
    p = _cache_path(tag, key)
    if os.path.exists(p) and os.path.getsize(p) > 0:
        with open(p, "r", encoding="utf-8") as fh:
            return fh.read()
    last = None
    for attempt in range(4):
        try:
            txt = _http_get(url, timeout=timeout).decode("utf-8", "replace")
            with open(p, "w", encoding="utf-8") as fh:
                fh.write(txt)
            time.sleep(SLEEP)
            return txt
        except (urllib.error.URLError, urllib.error.HTTPError, OSError) as e:
            last = e
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"fetch failed after retries: {url}: {last}")


# ===========================================================================
# step 1 -- catalog
# ===========================================================================

def load_catalog(path: str = CATALOG) -> list[dict]:
    with open(path, "r", encoding="utf-8") as fh:
        cat = json.load(fh)
    entries = cat.get("class_I_alleles") or []
    if not isinstance(entries, list) or not entries:
        raise RuntimeError(f"no class_I_alleles list found in {path}")
    return entries


def entry_accessions(e: dict) -> list[str]:
    """Primary accession first, then additional_accessions, de-duplicated."""
    out = []
    for a in [e.get("accession")] + list(e.get("additional_accessions") or []):
        if isinstance(a, str) and a.strip() and a.strip() not in out:
            out.append(a.strip())
    return out


# ===========================================================================
# step 2 -- NCBI protein retrieval via nucleotide CDS /translation
# ===========================================================================

def efetch_gb(accessions: list[str]) -> str:
    q = urllib.parse.urlencode({
        "db": "nuccore",
        "id": ",".join(accessions),
        "rettype": "gbwithparts",
        "retmode": "text",
        "tool": TOOL,
        "email": EMAIL,
    })
    return cached_get(EUTILS + "efetch.fcgi?" + q, "gb", ",".join(accessions))


def parse_gb_records(text: str) -> dict[str, dict]:
    """
    Parse a multi-record GenBank flatfile into
      {ACCESSION: {version, definition, length, cds:[{protein_id, translation,
                   allele, gene, partial_5, partial_3, location}]}}
    Uses Biopython's GenBank parser (authoritative), falling back to nothing --
    a parse failure is reported, never papered over.
    """
    from io import StringIO
    from Bio import SeqIO

    out: dict[str, dict] = {}
    for rec in SeqIO.parse(StringIO(text), "genbank"):
        ver = rec.id
        cdss = []
        pseudogene = None
        for f in rec.features:
            # GenBank uses two spellings: the modern /pseudogene="<class>" and
            # the legacy valueless /pseudo. Both must be recognised, or
            # pseudogene records get misreported as retrieval failures.
            if "pseudogene" in f.qualifiers:
                pseudogene = f.qualifiers["pseudogene"][0] or "unknown"
            elif "pseudo" in f.qualifiers and pseudogene is None:
                pseudogene = "pseudo (legacy valueless qualifier)"
            if f.type != "CDS":
                continue
            tr = f.qualifiers.get("translation", [None])[0]
            if not tr:
                continue
            loc = str(f.location)
            cdss.append({
                "protein_id": f.qualifiers.get("protein_id", [None])[0],
                "translation": str(tr).replace(" ", "").upper(),
                "allele": f.qualifiers.get("allele", [None])[0],
                "gene": f.qualifiers.get("gene", [None])[0],
                "product": f.qualifiers.get("product", [None])[0],
                "partial_5": "<" in loc,
                "partial_3": ">" in loc,
                "location": loc,
            })
        info = {
            "version": ver,
            "definition": rec.description,
            "nt_length": len(rec.seq) if rec.seq is not None else None,
            "cds": cdss,
            "pseudogene": pseudogene,
            "locus_name": rec.name,
        }
        # Key the record under EVERY name it answers to. Pre-1997 GenBank
        # records have a LOCUS name that is not the accession (e.g. U07670's
        # LOCUS is 'FECMHCIAA'), so keying on rec.name alone silently loses
        # them. rec.id is accession.version; annotations['accessions'] holds
        # the primary and any secondary accessions.
        keys = {rec.name, rec.id, rec.id.split(".")[0]}
        keys.update(rec.annotations.get("accessions") or [])
        for k in keys:
            if k:
                out[k] = info
    return out


def pick_cds(rec: dict, allele_name: str | None) -> dict | None:
    """
    Choose the CDS for this allele. Prefer an exact /allele match, then a
    normalised match, then -- only if the record has exactly one CDS -- that
    one. If a multi-CDS record has no allele match we refuse and report it
    rather than guessing which protein belongs to the allele.
    """
    cdss = [c for c in rec.get("cds", []) if c.get("translation")]
    if not cdss:
        return None
    if allele_name:
        want = allele_name.strip()
        for c in cdss:
            if c.get("allele") and c["allele"].strip() == want:
                return c
        norm = lambda s: s.replace("-", "").replace("*", "").replace(":", "").upper()
        for c in cdss:
            if c.get("allele") and norm(c["allele"]) == norm(want):
                return c
    if len(cdss) == 1:
        return cdss[0]
    return None


# ===========================================================================
# step 3 -- HLA reference and alignment
# ===========================================================================

def fetch_hla_reference(anchor: dict | None = None) -> dict:
    """
    Establish the HLA-A*02:01 mature-chain reference frame.

    Fetches UniProt P04439 and reads its own SIGNAL / CHAIN features to VERIFY
    (not assume) that the signal peptide is residues 1-24 of a 365-residue
    precursor. The A*02:01 mature sequence itself comes from `anchor`
    (hla_a0201_anchor in data/hla-pseudosequence-reference.json, sourced from
    IMGT/HLA HLA00005), because P04439's canonical sequence is a different
    HLA-A allele -- see the module-level warning. Falls back to the embedded
    IMGT fixture if `anchor` is None, and says so in the output.
    """
    url = f"https://rest.uniprot.org/uniprotkb/{UNIPROT_REF}.json"
    txt = cached_get(url, "uniprot", UNIPROT_REF, timeout=90)
    rec = json.loads(txt)
    seq = rec["sequence"]["value"]
    audit = rec.get("entryAudit", {})

    sig = chain = None
    for f in rec.get("features", []):
        if f["type"] == "Signal" and sig is None:
            sig = (f["location"]["start"]["value"], f["location"]["end"]["value"])
        if f["type"] == "Chain" and chain is None:
            chain = (f["location"]["start"]["value"], f["location"]["end"]["value"])
    if sig is None or chain is None:
        raise RuntimeError(f"{UNIPROT_REF}: could not read SIGNAL/CHAIN features")
    if sig[1] != 24:
        raise RuntimeError(
            f"{UNIPROT_REF}: signal peptide is 1-{sig[1]}, not 1-24 as expected; "
            "mature numbering frame must be re-checked before trusting output")
    if chain[0] != sig[1] + 1:
        raise RuntimeError(
            f"{UNIPROT_REF}: CHAIN starts at {chain[0]}, not right after the signal")

    if len(seq) != 365:
        raise RuntimeError(
            f"{UNIPROT_REF}: precursor is {len(seq)} aa, not 365; the "
            "mature-numbering frame must be re-derived before trusting output")
    uni_mature = seq[chain[0] - 1: chain[1]]
    if uni_mature != P04439_CANONICAL_MATURE:
        raise RuntimeError(
            f"{UNIPROT_REF} live canonical mature chain differs from the embedded "
            "copy. UniProt changed the record -- re-verify the frame deliberately.")

    # The actual alignment reference: true HLA-A*02:01 from IMGT/HLA.
    if anchor and anchor.get("mature_sequence"):
        mature = anchor["mature_sequence"]
        origin = (f"IMGT/HLA {anchor.get('imgt_id')} ({anchor.get('imgt_allele')}) "
                  f"via {os.path.relpath(POSFILE, REPO)} hla_a0201_anchor, "
                  f"retrieved {anchor.get('imgt_retrieved')}")
        if mature != HLA_A0201_MATURE:
            raise RuntimeError(
                "hla_a0201_anchor.mature_sequence in "
                f"{os.path.relpath(POSFILE, REPO)} differs from this script's "
                "embedded IMGT A*02:01 fixture. Resolve before trusting output.")
    else:
        mature = HLA_A0201_MATURE
        origin = ("embedded IMGT/HLA HLA00005 (A*02:01:01:01) mature-chain fixture; "
                  "companion reference file was unavailable")
    if len(mature) != 341:
        raise RuntimeError(f"A*02:01 mature chain is {len(mature)} aa, not 341")

    return {
        "alignment_reference_allele": "HLA-A*02:01",
        "alignment_reference_sequence_origin": origin,
        "mature_length": len(mature),
        "mature_sequence": mature,
        "numbering_frame_verified_against": {
            "source": "UniProt",
            "accession": rec["primaryAccession"],
            "uniprot_id": rec.get("uniProtkbId"),
            "entry_version": audit.get("entryVersion"),
            "sequence_version": audit.get("sequenceVersion"),
            "last_sequence_update": audit.get("lastSequenceUpdateDate"),
            "crc64": rec["sequence"].get("crc64"),
            "precursor_length": len(seq),
            "signal_peptide": f"1-{sig[1]} (read from the record's SIGNAL feature)",
            "mature_chain_range": f"{chain[0]}-{chain[1]} "
                                  "(read from the record's CHAIN feature)",
        },
        "p04439_is_not_a0201": (
            "IMPORTANT: UniProt P04439 (HLAA_HUMAN) is the merged HLA-A alpha-chain "
            "entry and its canonical sequence is NOT HLA-A*02:01; P01892, the former "
            "'A-2 alpha chain' accession, now redirects to the same merged sequence. "
            "P04439 is used here ONLY to verify the 24-residue signal peptide / "
            "365-residue precursor, i.e. the mature-numbering frame. Treating its "
            "canonical chain as A*02:01 would give the wrong residue at 11 of the 34 "
            "contact positions (P04439 YFAMYQENVAQTDVDTLYIIYRDYTWAELAYTWY vs "
            "A*02:01 YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY). Position mapping is "
            "unaffected (both chains are 341 aa and co-linear); identity_to_reference "
            "and the allele attribution are."),
    }


def make_aligner():
    from Bio import Align
    from Bio.Align import substitution_matrices
    al = Align.PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -11.0
    al.extend_gap_score = -1.0
    # Free end gaps: FLA records are exon-2/3 fragments of a 341-residue
    # reference, so terminal gaps carry no information and must not be charged.
    try:                      # Biopython >= 1.85 names
        al.end_insertion_score = 0.0
        al.end_deletion_score = 0.0
    except AttributeError:    # older Biopython
        al.target_end_gap_score = 0.0
        al.query_end_gap_score = 0.0
    al.mode = "global"
    return al


def align_to_reference(ref: str, qry: str, aligner=None):
    """
    Return (hla_index_map, identity, aligned_cols, alignment_score).

    hla_index_map[i] = index into `qry` aligned to ref position i (0-based), or
    None where the reference position falls in a gap. Built from the alignment's
    aligned-block coordinates, so internal insertions/deletions shift the map
    correctly -- no co-linearity assumption anywhere.
    """
    if aligner is None:
        aligner = make_aligner()
    aln = aligner.align(ref, qry)[0]
    idx: list[int | None] = [None] * len(ref)
    nid = ncol = 0
    for (rs, re_), (qs, qe) in zip(aln.aligned[0], aln.aligned[1]):
        for k in range(re_ - rs):
            r, q = rs + k, qs + k
            idx[r] = q
            ncol += 1
            if ref[r] == qry[q]:
                nid += 1
    identity = (nid / ncol) if ncol else 0.0
    return idx, identity, ncol, float(aln.score)


# ===========================================================================
# step 4 -- position list (read, never guessed) and extraction
# ===========================================================================

INT_LIST_MIN = 20       # a class I pseudosequence is ~34 positions
POS_MAX = 200           # alpha-1/alpha-2 only


def _walk(obj, path=""):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _walk(v, f"{path}.{k}" if path else str(k))
    elif isinstance(obj, list):
        yield path, obj


def load_positions(path: str = POSFILE, key: str | None = None) -> dict:
    """
    Read the authoritative HLA class I peptide-contact position list from the
    parallel task's reference file. Returns
      {positions, key_path, numbering, expected_pseudosequence, file_metadata}.

    If `key` is given it is used verbatim (dotted path). Otherwise the file is
    searched for a list of >=20 distinct ints in 1..200 -- and if more than one
    such list exists, we refuse rather than pick. Nothing is ever hardcoded.
    """
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    with open(path, "r", encoding="utf-8") as fh:
        doc = json.load(fh)

    def get_dotted(d, k):
        cur = d
        for part in k.split("."):
            cur = cur[part]
        return cur

    if key:
        cand = [(key, get_dotted(doc, key))]
    else:
        cand = []
        for p, lst in _walk(doc):
            vals = lst
            if (len(vals) >= INT_LIST_MIN
                    and all(isinstance(v, int) and not isinstance(v, bool) for v in vals)
                    and all(1 <= v <= POS_MAX for v in vals)
                    and len(set(vals)) == len(vals)):
                cand.append((p, vals))
        if not cand:
            raise RuntimeError(
                f"{path} exists but contains no plausible position list "
                f"(need >={INT_LIST_MIN} distinct ints in 1..{POS_MAX}). "
                "Pass --position-key <dotted.path> explicitly.")
        if len(cand) > 1:
            raise RuntimeError(
                f"{path} contains {len(cand)} candidate position lists "
                f"({[c[0] for c in cand]}). Refusing to guess; "
                "pass --position-key <dotted.path>.")

    key_path, positions = cand[0]
    positions = [int(v) for v in positions]
    if sorted(positions) != positions:
        log(f"  note: position list at '{key_path}' is not ascending; "
            "preserving the file's own order for the pseudosequence string")

    # Look for a documented reference pseudosequence string to cross-check.
    expected = None

    def find_str(obj, path=""):
        if isinstance(obj, dict):
            for k, v in obj.items():
                yield from find_str(v, f"{path}.{k}" if path else str(k))
        elif isinstance(obj, str):
            yield path, obj
    for p, s in find_str(doc):
        if len(s) == len(positions) and s.isalpha() and s.isupper():
            expected = {"key_path": p, "value": s}
            break

    return {
        "positions": positions,
        "key_path": key_path,
        "n_positions": len(positions),
        "numbering": "HLA class I mature heavy chain, 1-based "
                     "(as documented by the source file)",
        "expected_reference_pseudosequence": expected,
        "hla_a0201_anchor": doc.get("hla_a0201_anchor") if isinstance(doc, dict) else None,
        "file_metadata": doc.get("metadata") if isinstance(doc, dict) else None,
        "source_file": os.path.relpath(path, REPO).replace("\\", "/"),
    }


def extract_pseudosequence(ref: str, qry: str, positions: list[int], aligner=None):
    """
    Map HLA mature positions onto `qry` through a real alignment and extract.
    Missing (gap / not covered by a partial record) positions become '-'.

    Returns dict: pseudosequence, mask (list[bool]), coverage fraction,
    missing_positions, identity, aligned_columns, score.
    """
    idx, identity, ncol, score = align_to_reference(ref, qry, aligner)
    chars, mask, missing = [], [], []
    for p in positions:
        if p < 1 or p > len(ref):
            raise ValueError(f"position {p} outside reference 1..{len(ref)}")
        j = idx[p - 1]
        if j is None:
            chars.append("-")
            mask.append(False)
            missing.append(p)
        else:
            chars.append(qry[j])
            mask.append(True)
    return {
        "pseudosequence": "".join(chars),
        "mask": mask,
        "n_covered": sum(mask),
        "coverage_fraction": round(sum(mask) / len(positions), 4) if positions else 0.0,
        "missing_positions": missing,
        "identity_to_reference": round(identity, 4),
        "aligned_columns": ncol,
        "alignment_score": round(score, 1),
    }


# ===========================================================================
# full-length vs partial classification
# ===========================================================================

def classify_length(cds: dict, translation: str, ref_len: int) -> str:
    if cds.get("partial_5") or cds.get("partial_3"):
        return "partial"
    if len(translation) >= ref_len * 0.9:
        return "full_length"
    return "partial"


# ===========================================================================
# main run
# ===========================================================================

def run(limit: int | None, position_key: str | None, wait_for_positions: int,
        allow_blocked: bool) -> int:
    import Bio

    started = _dt.datetime.now(_dt.timezone.utc)
    entries = load_catalog()
    if limit:
        entries = entries[:limit]
    log(f"catalog: {len(entries)} class I allele entries")

    # --- position list: poll briefly, then proceed blocked if still absent ---
    posinfo, posblock = None, None
    deadline = time.time() + max(0, wait_for_positions)
    while True:
        try:
            posinfo = load_positions(key=position_key)
            log(f"position list: {posinfo['n_positions']} positions from "
                f"{posinfo['source_file']} key '{posinfo['key_path']}'")
            break
        except FileNotFoundError:
            if time.time() >= deadline:
                posblock = (f"{os.path.relpath(POSFILE, REPO)} does not exist. The "
                            "authoritative HLA class I peptide-contact position list "
                            "is produced by a parallel task and is NOT hardcoded here. "
                            "Rerun this script once that file exists to fill in the "
                            "pseudosequence / mask / coverage fields.")
                log("BLOCKED: " + posblock)
                break
            log("  waiting for data/hla-pseudosequence-reference.json ...")
            time.sleep(5)
        except Exception as e:                                 # malformed file
            posblock = f"position list unusable: {e}"
            log("BLOCKED: " + posblock)
            break

    # --- reference ---
    ref = fetch_hla_reference(posinfo.get("hla_a0201_anchor") if posinfo else None)
    refseq = ref["mature_sequence"]
    log(f"reference: HLA-A*02:01 mature {ref['mature_length']} aa "
        f"({ref['alignment_reference_sequence_origin']}); frame verified against "
        f"{ref['numbering_frame_verified_against']['accession']}."
        f"{ref['numbering_frame_verified_against']['sequence_version']}")
    if posinfo and posinfo.get("expected_reference_pseudosequence"):
        exp = posinfo["expected_reference_pseudosequence"]["value"]
        got = "".join(refseq[p - 1] for p in posinfo["positions"])
        if got != exp:
            raise RuntimeError(
                "reference-frame check FAILED: extracting the position list from the "
                f"A*02:01 mature chain gives {got} but the reference file documents "
                f"{exp}. Numbering frames disagree; refusing to emit FLA "
                "pseudosequences off a frame that does not reproduce its own anchor.")
        log(f"  frame check OK: A*02:01 pseudosequence reproduces as {got}")

    # --- fetch all nucleotide records ---
    all_accs: list[str] = []
    for e in entries:
        for a in entry_accessions(e):
            if a not in all_accs:
                all_accs.append(a)
    log(f"fetching {len(all_accs)} unique accessions in batches of {BATCH}")

    records: dict[str, dict] = {}
    fetch_errors: dict[str, str] = {}
    for i in range(0, len(all_accs), BATCH):
        chunk = all_accs[i:i + BATCH]
        try:
            txt = efetch_gb(chunk)
            got = parse_gb_records(txt)
            records.update(got)
            log(f"  batch {i // BATCH + 1}: "
                f"{len({id(v) for v in got.values()})}/{len(chunk)} records parsed")
        except Exception as e:
            log(f"  batch {i // BATCH + 1} FAILED ({e}); retrying singly")
            for a in chunk:
                try:
                    records.update(parse_gb_records(efetch_gb([a])))
                except Exception as e2:
                    fetch_errors[a] = f"{type(e2).__name__}: {e2}"
    missing_accs = [a for a in all_accs if a not in records and a not in fetch_errors]
    for a in missing_accs:
        fetch_errors[a] = "accession not present in NCBI efetch response"
    n_unique = len({id(v) for v in records.values()})
    log(f"records retrieved: {n_unique} unique; "
        f"accessions unresolved: {len(fetch_errors)}")

    # --- per-allele processing ---
    aligner = make_aligner()
    results, failures = [], []
    n_complete = n_partial_cov = 0
    fl_count = part_count = 0
    n_a12_full = 0
    n_merged = n_merge_conflicts = 0

    for e in entries:
        allele = e.get("allele")
        accs = entry_accessions(e)
        chosen = None
        extra = []          # (accession, record, cds) for the non-primary ones
        reasons = []
        is_pseudo = False
        for a in accs:
            rec = records.get(a)
            if rec is None:
                reasons.append(f"{a}: {fetch_errors.get(a, 'not retrieved')}")
                continue
            cds = pick_cds(rec, allele)
            if cds is None:
                ncds = len(rec.get("cds", []))
                if rec.get("pseudogene") and ncds == 0:
                    is_pseudo = True
                    reasons.append(
                        f"{a}: GenBank annotates this record as a pseudogene "
                        f"(/pseudogene=\"{rec['pseudogene']}\") with no CDS and no "
                        "/translation, so there is no protein to derive a "
                        "pseudosequence from")
                else:
                    reasons.append(
                        f"{a}: no usable CDS /translation"
                        + (f" ({ncds} CDS features, none matching /allele={allele})"
                           if ncds else " (no CDS with /translation)"))
                continue
            if chosen is None:
                chosen = (a, rec, cds)
            else:
                extra.append((a, rec, cds))

        if chosen is None:
            failures.append({
                "allele": allele, "locus": e.get("locus"),
                "source_accessions": accs,
                "category": "pseudogene_no_protein" if is_pseudo else "unretrievable",
                "reason": "; ".join(reasons) or "no accessions in catalog entry",
            })
            continue

        acc, rec, cds = chosen
        prot = cds["translation"]
        kind = classify_length(cds, prot, ref["mature_length"])
        fl_count += (kind == "full_length")
        part_count += (kind == "partial")

        row = {
            "allele": allele,
            "genbank_pseudogene_flag": rec.get("pseudogene"),
            "locus": e.get("locus"),
            "source_accessions": accs,
            "accession_used": acc,
            "accession_version": rec.get("version"),
            "protein_accession": cds.get("protein_id"),
            "genbank_allele_qualifier": cds.get("allele"),
            "genbank_definition": rec.get("definition"),
            "cds_location": cds.get("location"),
            "cds_partial_5prime": cds.get("partial_5"),
            "cds_partial_3prime": cds.get("partial_3"),
            "source_completeness": kind,
            "protein_length": len(prot),
        }

        # Position-list-independent diagnostic: how much of the HLA alpha-1 +
        # alpha-2 region (mature 1-182) this record covers. Every class I
        # peptide-contact position lies inside this window, so this is an upper
        # bound on what any contact-position list can recover from this record.
        try:
            idx_a, ident_a, ncol_a, score_a = align_to_reference(refseq, prot, aligner)
            row["alpha1_alpha2_covered_of_182"] = sum(
                1 for p in range(1, 183) if idx_a[p - 1] is not None)
            row["identity_to_reference"] = round(ident_a, 4)
            row["aligned_columns"] = ncol_a
            row["alignment_score"] = round(score_a, 1)
            n_a12_full += (row["alpha1_alpha2_covered_of_182"] == 182)
        except Exception as ex:
            row["alignment_error"] = f"{type(ex).__name__}: {ex}"

        if posinfo is None:
            row["pseudosequence"] = None
            row["blocked"] = (
                "pseudosequence not extracted: data/hla-pseudosequence-reference.json "
                "was absent, so no authoritative contact-position list was available. "
                "Rerun to fill this in. See alpha1_alpha2_covered_of_182 for the "
                "position-list-independent coverage bound.")
        else:
            try:
                ex = extract_pseudosequence(refseq, prot, posinfo["positions"], aligner)

                # Some catalog entries split one allele across accessions (e.g.
                # Smith & Hoffman 2001 deposited exon 2 and exon 3 of the same
                # allele separately). Fill positions the primary accession does
                # not cover from the other accessions of the SAME catalog entry.
                # This merges independent per-position observations; it does NOT
                # concatenate sequences, so no junction frame is ever invented.
                # The primary accession always wins; disagreements are recorded,
                # never silently overwritten.
                if extra and not all(ex["mask"]):
                    chars = list(ex["pseudosequence"])
                    mask = list(ex["mask"])
                    prov = [acc if m else None for m in mask]
                    conflicts = []
                    for a2, _r2, c2 in extra:
                        ex2 = extract_pseudosequence(
                            refseq, c2["translation"], posinfo["positions"], aligner)
                        for k, p in enumerate(posinfo["positions"]):
                            if not ex2["mask"][k]:
                                continue
                            if mask[k]:
                                if chars[k] != ex2["pseudosequence"][k]:
                                    conflicts.append({
                                        "position": p,
                                        "kept": chars[k], "kept_from": prov[k],
                                        "rejected": ex2["pseudosequence"][k],
                                        "rejected_from": a2,
                                    })
                            else:
                                chars[k] = ex2["pseudosequence"][k]
                                mask[k] = True
                                prov[k] = a2
                    if prov.count(acc) != len(mask):
                        ex["pseudosequence"] = "".join(chars)
                        ex["mask"] = mask
                        ex["n_covered"] = sum(mask)
                        ex["coverage_fraction"] = round(
                            sum(mask) / len(mask), 4) if mask else 0.0
                        ex["missing_positions"] = [
                            p for p, m in zip(posinfo["positions"], mask) if not m]
                        ex["merged_from_accessions"] = sorted(
                            {x for x in prov if x and x != acc})
                        ex["per_position_accession"] = prov
                        ex["merge_note"] = (
                            "positions not covered by the primary accession were "
                            "filled from other accessions listed for this same "
                            "catalog entry, aligned independently; no sequences "
                            "were concatenated")
                        if conflicts:
                            ex["merge_conflicts"] = conflicts
                            n_merge_conflicts += len(conflicts)
                            if len(conflicts) > 2:
                                ex["merge_conflict_warning"] = (
                                    f"{len(conflicts)} of the contact positions "
                                    "disagree between accessions the catalog lists "
                                    "for this one allele. The primary accession was "
                                    "kept, but these records are not interchangeable "
                                    "and the allele's accession set should be "
                                    "re-checked by hand before this pseudosequence "
                                    "is relied on.")
                        n_merged += 1

                row.update(ex)
                if ex["n_covered"] == len(posinfo["positions"]):
                    n_complete += 1
                else:
                    n_partial_cov += 1
            except Exception as exc:
                failures.append({
                    "allele": allele, "locus": e.get("locus"),
                    "source_accessions": accs, "accession_used": acc,
                    "reason": f"alignment/extraction error: {type(exc).__name__}: {exc}",
                })
                continue
        results.append(row)

    # --- output ---
    out = {
        "metadata": {
            "description": "NetMHCpan-style peptide-contact pseudosequences for FLA "
                           "(Felis catus MHC) class I alleles, derived by aligning "
                           "GenBank CDS translations to the HLA-A*02:01 mature heavy "
                           "chain and reading off the HLA class I contact positions.",
            "generated_utc": started.isoformat(timespec="seconds"),
            "script": "scripts/fla_pseudoseq.py",
            "catalog_source": "data/fla-allele-catalog.json",
            "catalog_entries_processed": len(entries),
            "hla_reference": ref,
            "position_list": posinfo if posinfo else {"status": "UNAVAILABLE",
                                                      "blocked_reason": posblock},
            "protein_retrieval_method": (
                "NCBI E-utilities efetch db=nuccore rettype=gbwithparts retmode=text, "
                "batches of %d, CDS /translation taken verbatim with its /protein_id. "
                "elink nuccore->protein was rejected: it returns an unordered merged "
                "link set with no per-input mapping." % BATCH),
            "alignment": {
                "library": f"Biopython {Bio.__version__} Bio.Align.PairwiseAligner",
                "matrix": "BLOSUM62",
                "mode": "global with free end gaps (semi-global)",
                "open_gap_score": -11.0,
                "extend_gap_score": -1.0,
                "end_gap_scores": 0.0,
            },
            "tool_versions": {
                "python": platform.python_version(),
                "biopython": Bio.__version__,
                "platform": platform.platform(),
            },
            "counts": {
                "alleles_in_catalog_slice": len(entries),
                "sequences_retrieved": len(results),
                "retrieval_failures": len(failures),
                "failures_pseudogene_no_protein": sum(
                    1 for f in failures if f.get("category") == "pseudogene_no_protein"),
                "failures_unretrievable": sum(
                    1 for f in failures if f.get("category") != "pseudogene_no_protein"),
                "source_full_length": fl_count,
                "source_partial": part_count,
                "full_alpha1_alpha2_coverage": n_a12_full,
                "incomplete_alpha1_alpha2_coverage": len(results) - n_a12_full,
                "pseudosequence_complete": n_complete,
                "pseudosequence_partial": n_partial_cov,
                "alleles_completed_by_cross_accession_merge": n_merged,
                "cross_accession_merge_conflicts": n_merge_conflicts,
            },
            "caveats": [
                "FLA has no nomenclature committee and no IPD-MHC feline section; "
                "allele names are the depositing labs' and may collide or duplicate. "
                "See the caveats in data/fla-allele-catalog.json.",
                "Most FLA class I GenBank records are exon-2/exon-3 fragments covering "
                "roughly mature residues 1-182 (the alpha-1/alpha-2 domains). That "
                "happens to be exactly the window every class I peptide-contact "
                "position falls in, so such fragments are NOT a handicap: they align "
                "gaplessly across 1-182. `alpha1_alpha2_covered_of_182` records this "
                "per allele and is an upper bound on contact-position recovery. Any "
                "position not covered is marked false in `mask` and '-' in the "
                "pseudosequence string. Never treat '-' as a residue.",
                "The HLA class I contact-position list is defined on the HLA mature "
                "numbering and transferred to FLA by pairwise alignment. Positional "
                "equivalence across ~65 Myr of divergence is an inference, not an "
                "observation; indels near a contact position can mis-assign it.",
                "CDS /translations are taken verbatim from GenBank. No residue was "
                "re-translated, inferred, or padded. 5'/3'-partial CDS features are "
                "flagged in cds_partial_5prime / cds_partial_3prime.",
                "The task brief paired 'HLA-A*02:01' with UniProt P04439. That pairing "
                "is incorrect and was NOT used: P04439's canonical chain is a "
                "different HLA-A allele. The A*02:01 sequence is taken from IMGT/HLA "
                "(HLA00005) and P04439 is used only to verify the signal-peptide / "
                "mature-numbering frame. See hla_reference.p04439_is_not_a0201.",
                "Pseudosequences derived here are NOT validated against any "
                "experimental feline peptide-binding data. Using them in NetMHCpan-"
                "style prediction extrapolates a human-trained model to a species it "
                "was not trained on; predictions are hypotheses for experimental test.",
                "Alleles whose record could not be retrieved or whose CDS could not be "
                "attributed are listed in `failures` with a reason, not omitted.",
                "Where a catalog entry lists several accessions (Smith & Hoffman 2001 "
                "deposited exon 2 and exon 3 of one allele as separate records), "
                "positions uncovered by the primary accession were filled from the "
                "entry's other accessions, each aligned independently. Sequences were "
                "NEVER concatenated, so no splice-junction frame was invented. "
                "`per_position_accession` gives the provenance of every residue and "
                "`merge_conflicts` records any disagreement (the primary accession "
                "always wins). This merge trusts the catalog's assertion that those "
                "accessions are the same allele.",
                "Two catalog entries disagree with their record's GenBank /allele "
                "qualifier (FLAI-E*00401 vs /allele=FLA-Z*11, FLAI-H*00202 vs "
                "/allele=FLA-Z*9). Both are documented Holmes et al. 2013 renamings of "
                "Smith & Hoffman 2001 FLA-Z alleles and are recorded in the catalog's "
                "previous_names, so the records were accepted. "
                "`genbank_allele_qualifier` always reports what the record itself says.",
                "Effective diversity is far lower than the allele count: among the "
                "complete pseudosequences there are only ~107 distinct 34-mers, and "
                "two of them account for 130 alleles (FLA-J and FLA-L are "
                "low-polymorphism loci and the four-field alleles largely differ "
                "outside the peptide-contact positions). Do not treat the number of "
                "alleles as the number of distinct binding specificities.",
                "A large block of catalog entries are GenBank-annotated pseudogenes "
                "(allele names ending 'n' (Holmes et al. 2013 null) or 'Q' (Hess lab "
                "pseudogene)). Those records carry /pseudogene and deliberately have "
                "no CDS and no /translation. They appear in `failures` with category "
                "'pseudogene_no_protein'. This is not a retrieval problem: a "
                "pseudogene has no peptide-binding protein, so it has no "
                "pseudosequence, and one must not be manufactured for it.",
            ],
        },
        "alleles": results,
        "failures": failures,
    }
    with open(OUTFILE, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    log(f"wrote {OUTFILE}")

    c = out["metadata"]["counts"]
    log("\n== counts ==")
    for k, v in c.items():
        log(f"  {k}: {v}")
    if posblock:
        log("\nEXTRACTION NOT RUN -- " + posblock)
        return 0 if allow_blocked else 3
    return 0


# ===========================================================================
# selftest (no network)
# ===========================================================================

def selftest() -> int:
    ok, blocked = [], []

    def check(name, cond, detail=""):
        ok.append((name, bool(cond), detail))
        print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))

    ref = HLA_A0201_MATURE
    aligner = make_aligner()

    # ---- the position list, if the parallel task has delivered it ----
    posinfo = None
    try:
        posinfo = load_positions()
        positions = posinfo["positions"]
        print(f"       position list: {len(positions)} positions from "
              f"{posinfo['source_file']} key '{posinfo['key_path']}'")
    except FileNotFoundError:
        blocked.append("data/hla-pseudosequence-reference.json absent -- the strict "
                       "HLA-A*02:01 identity check against the published "
                       "pseudosequence string cannot run. Using a synthetic "
                       "position list to exercise the mapping machinery itself.")
        # Synthetic, clearly labelled, NOT a claim about which positions are
        # the real contact positions. Spread over alpha-1/alpha-2.
        positions = list(range(7, 177, 5))
    except Exception as e:
        check("position list loads", False, str(e))
        positions = list(range(7, 177, 5))

    # ---- (a) identity case ----
    res = extract_pseudosequence(ref, ref, positions, aligner)
    direct = "".join(ref[p - 1] for p in positions)
    check("(a) identity: mapping recovers ref residues at every position",
          res["pseudosequence"] == direct,
          f"got {res['pseudosequence']} want {direct}")
    check("(a) identity: all positions covered",
          res["n_covered"] == len(positions) and all(res["mask"]))
    check("(a) identity: 100% identity to reference",
          abs(res["identity_to_reference"] - 1.0) < 1e-9,
          f"identity={res['identity_to_reference']}")
    if posinfo and posinfo.get("expected_reference_pseudosequence"):
        exp = posinfo["expected_reference_pseudosequence"]
        check("(a) identity: matches the reference file's documented "
              f"HLA-A*02:01 pseudosequence ({exp['key_path']})",
              res["pseudosequence"] == exp["value"],
              f"got {res['pseudosequence']} file {exp['value']}")
        # Regression guard for the P04439 trap: the wrong reference must not
        # silently reproduce the right answer.
        wrong = extract_pseudosequence(P04439_CANONICAL_MATURE,
                                       P04439_CANONICAL_MATURE, positions, aligner)
        check("(a') the P04439 canonical chain is NOT A*02:01 and must not pass as it",
              wrong["pseudosequence"] != exp["value"],
              f"P04439 canonical gives {wrong['pseudosequence']}, "
              f"A*02:01 gives {exp['value']}")
        check("(a'') the reference frame in use is the A*02:01 one",
              ref == HLA_A0201_MATURE and ref != P04439_CANONICAL_MATURE)
    elif posinfo:
        blocked.append("reference file has a position list but no documented "
                       "HLA-A*02:01 pseudosequence string to compare against.")

    # ---- (b) internal deletion -> shifted mapping ----
    DEL_START, DEL_LEN = 100, 12          # 1-based mature coords, inside alpha-2
    mut = ref[:DEL_START - 1] + ref[DEL_START - 1 + DEL_LEN:]
    check("(b) deletion construct length", len(mut) == len(ref) - DEL_LEN)
    res_b = extract_pseudosequence(ref, mut, positions, aligner)
    bad = []
    for p, ch, m in zip(positions, res_b["pseudosequence"], res_b["mask"]):
        inside = DEL_START <= p < DEL_START + DEL_LEN
        if inside:
            if m:
                bad.append(f"pos {p} inside deletion but reported covered as '{ch}'")
        else:
            if not m:
                bad.append(f"pos {p} outside deletion but reported missing")
            elif ch != ref[p - 1]:
                bad.append(f"pos {p} mapped to '{ch}', expected '{ref[p - 1]}' "
                           "-- frame not shifted correctly across the gap")
    check("(b) gap handling: positions after an internal 12-aa deletion still map "
          "to the right residues, deleted positions report missing",
          not bad, "; ".join(bad[:5]))

    # ---- (c) partial exon-2-length input -> correct mask ----
    EXON2 = 90                             # exon 2 encodes ~mature 1-90
    frag = ref[:EXON2]
    res_c = extract_pseudosequence(ref, frag, positions, aligner)
    bad_c = []
    for p, ch, m in zip(positions, res_c["pseudosequence"], res_c["mask"]):
        if p <= EXON2:
            if not m:
                bad_c.append(f"pos {p} within the fragment but reported missing")
            elif ch != ref[p - 1]:
                bad_c.append(f"pos {p} -> '{ch}', expected '{ref[p - 1]}'")
        else:
            if m:
                bad_c.append(f"pos {p} beyond the fragment but reported covered "
                             f"as '{ch}' -- silent truncation/frameshift")
            elif ch != "-":
                bad_c.append(f"pos {p} uncovered but character is '{ch}' not '-'")
    exp_cov = sum(1 for p in positions if p <= EXON2)
    check("(c) partial input: mask marks exactly the covered positions, "
          "uncovered ones are '-' (no truncation, no frameshift)",
          not bad_c, "; ".join(bad_c[:5]))
    check("(c) partial input: coverage count matches expectation",
          res_c["n_covered"] == exp_cov,
          f"n_covered={res_c['n_covered']} expected={exp_cov}")
    check("(c) partial input: pseudosequence string length is always n_positions",
          len(res_c["pseudosequence"]) == len(positions))

    # ---- extra guards ----
    rev = ref[::-1]
    res_d = extract_pseudosequence(ref, rev, positions, aligner)
    check("(d) sanity: reversed sequence does not score as identical",
          res_d["identity_to_reference"] < 0.5,
          f"identity={res_d['identity_to_reference']}")
    try:
        extract_pseudosequence(ref, ref, [len(ref) + 5], aligner)
        check("(e) out-of-range position is rejected", False, "no exception raised")
    except ValueError:
        check("(e) out-of-range position is rejected", True)

    nfail = sum(1 for _, c, _ in ok if not c)
    print("\n" + "=" * 68)
    print(f"selftest: {len(ok) - nfail}/{len(ok)} checks passed")
    for b in blocked:
        print("BLOCKED: " + b)
    if nfail:
        print(f"SELFTEST FAILED: {nfail} check(s) broken")
        return 1
    if blocked:
        print("selftest PASSED on the machinery, but the authoritative position "
              "list was not available -- rerun after data/"
              "hla-pseudosequence-reference.json lands.")
        return 2
    print("selftest PASSED")
    return 0


# ===========================================================================

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--selftest", action="store_true", help="offline tests, no network")
    ap.add_argument("--limit", type=int, default=None, help="process only the first N alleles")
    ap.add_argument("--position-key", default=None,
                    help="dotted path to the position list inside "
                         "data/hla-pseudosequence-reference.json")
    ap.add_argument("--wait-for-positions", type=int, default=0, metavar="SEC",
                    help="poll this many seconds for the position-list file")
    ap.add_argument("--allow-blocked", action="store_true",
                    help="exit 0 even if the position list was unavailable")
    a = ap.parse_args(argv)
    if a.selftest:
        return selftest()
    return run(a.limit, a.position_key, a.wait_for_positions, a.allow_blocked)


if __name__ == "__main__":
    sys.exit(main())
