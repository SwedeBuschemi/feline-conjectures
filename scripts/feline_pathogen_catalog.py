#!/usr/bin/env python3
"""
Feline pathogen proteome catalog builder.

Retrieves reference protein sequences for common feline viral pathogens from
NCBI GenBank/RefSeq via E-utilities. These are publicly available sequences
used for computational epitope scanning in a veterinary vaccine research context.

Target pathogens and proteins:
  - Feline coronavirus (FCoV/FIPV): Spike (S), Nucleocapsid (N)
  - Feline leukemia virus (FeLV): Envelope (Env/gp70), Gag
  - Feline immunodeficiency virus (FIV): Envelope (Env), Gag
  - Feline calicivirus (FCV): Capsid (VP1)

Usage:
  python scripts/feline_pathogen_catalog.py           # fetch and build catalog
  python scripts/feline_pathogen_catalog.py --selftest # offline structural checks
"""

import argparse
import json
import os
import re
import sys
import time
import urllib.request
import urllib.parse
import urllib.error
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_DIR = SCRIPT_DIR.parent
DATA_DIR = PROJECT_DIR / "data"
CACHE_DIR = PROJECT_DIR / "data" / ".ncbi_cache_pathogen"
OUTPUT_FILE = DATA_DIR / "feline-pathogen-proteome-catalog.json"

NCBI_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = "nioliv"
EMAIL = "jonathan.balsvik@gmail.com"
SLEEP_SEC = 0.4  # polite delay between NCBI requests

# ─── Target definitions ───────────────────────────────────────────────────
# Each entry: (virus_key, virus_name, taxid, proteins_of_interest)
# proteins_of_interest: list of (protein_key, search_terms_for_protein, description)
#
# We search by taxid + protein name keywords to find relevant records.
# For viruses with well-known RefSeq genomes we also list known RefSeq protein
# accessions directly to ensure we capture the reference.

TARGETS = [
    {
        "virus_key": "FCoV",
        "virus_name": "Feline coronavirus (FCoV / FIPV)",
        "description": "Feline coronavirus, including feline infectious peritonitis virus biotypes",
        "taxids": [12663, 180973],  # Alphacoronavirus 1 and Feline coronavirus
        "proteins": [
            {
                "key": "spike",
                "name": "Spike glycoprotein (S)",
                "search_terms": ["spike", "S protein", "surface glycoprotein"],
                "known_accessions": ["YP_004070194.1"],  # RefSeq from NC_007025 (FIPV)
            },
            {
                "key": "nucleocapsid",
                "name": "Nucleocapsid protein (N)",
                "search_terms": ["nucleocapsid"],
                "known_accessions": ["YP_004070199.1"],  # RefSeq from NC_007025 (FIPV)
            },
        ],
    },
    {
        "virus_key": "FeLV",
        "virus_name": "Feline leukemia virus (FeLV)",
        "description": "Feline leukemia virus, a gammaretrovirus",
        "taxids": [11923],
        "organism_search": "feline leukemia virus",  # taxid search yields 0; use organism name
        "proteins": [
            {
                "key": "envelope",
                "name": "Envelope glycoprotein (Env/gp70)",
                "search_terms": ["Envelope glycoprotein", "Env polyprotein"],
                "known_accessions": ["P11261", "P06752", "P08359"],  # SwissProt reviewed: FeLV-A/Glasgow-1, FeLV-B/Gardner-Arnstein, FeLV-A/61E
            },
            {
                "key": "gag",
                "name": "Gag polyprotein",
                "search_terms": ["Gag polyprotein"],
                "known_accessions": ["P10262", "P03340"],  # SwissProt reviewed: FeLV-A/Glasgow-1, FeLV-B/Gardner-Arnstein
            },
        ],
    },
    {
        "virus_key": "FIV",
        "virus_name": "Feline immunodeficiency virus (FIV)",
        "description": "Feline immunodeficiency virus, a lentivirus",
        "taxids": [11673],
        "proteins": [
            {
                "key": "envelope",
                "name": "Envelope polyprotein (Env)",
                "search_terms": ["envelope polyprotein", "envelope glycoprotein"],
                "known_accessions": ["NP_040976.1"],  # RefSeq from NC_001482 (Petaluma strain), 856 aa full-length
            },
            {
                "key": "gag",
                "name": "Gag polyprotein",
                "search_terms": ["gag protein", "Gag polyprotein"],
                "known_accessions": ["NP_040972.1", "P16087"],  # RefSeq Petaluma + SwissProt reviewed
            },
        ],
    },
    {
        "virus_key": "FCV",
        "virus_name": "Feline calicivirus (FCV)",
        "description": "Feline calicivirus, a vesivirus",
        "taxids": [11978],
        "proteins": [
            {
                "key": "capsid",
                "name": "Capsid protein (VP1)",
                "search_terms": ["capsid", "VP1", "major capsid"],
                "known_accessions": ["NP_783197.1", "NP_040971.1"],  # RefSeq capsid precursor from NC_001481 and NC_013615
            },
        ],
    },
]


def ncbi_url(endpoint, params):
    """Build an NCBI E-utilities URL with standard tool/email params."""
    params["tool"] = TOOL
    params["email"] = EMAIL
    params["retmode"] = "json" if endpoint != "efetch" else params.get("retmode", "text")
    return f"{NCBI_BASE}/{endpoint}.fcgi?{urllib.parse.urlencode(params)}"


def fetch_cached(url, cache_key):
    """Fetch URL with local file cache."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    safe_key = re.sub(r'[^a-zA-Z0-9_.-]', '_', cache_key)[:200]
    cache_file = CACHE_DIR / safe_key
    if cache_file.exists():
        return cache_file.read_text(encoding="utf-8")
    time.sleep(SLEEP_SEC)
    try:
        req = urllib.request.Request(url, headers={"User-Agent": f"{TOOL}/1.0 ({EMAIL})"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            data = resp.read().decode("utf-8")
        cache_file.write_text(data, encoding="utf-8")
        return data
    except urllib.error.HTTPError as e:
        print(f"  HTTP error {e.code} fetching {cache_key}: {e.reason}", file=sys.stderr)
        return None
    except Exception as e:
        print(f"  Error fetching {cache_key}: {e}", file=sys.stderr)
        return None


def esearch_protein(query, retmax=20):
    """Search NCBI protein database, return list of protein GI/accession IDs."""
    url = ncbi_url("esearch", {"db": "protein", "term": query, "retmax": str(retmax)})
    raw = fetch_cached(url, f"esearch_protein_{hash(query)}")
    if not raw:
        return []
    try:
        data = json.loads(raw)
        return data.get("esearchresult", {}).get("idlist", [])
    except json.JSONDecodeError:
        return []


def efetch_protein_summary(id_list):
    """Fetch protein summaries (esummary) for a list of IDs."""
    if not id_list:
        return []
    ids_str = ",".join(id_list[:50])
    url = ncbi_url("esummary", {"db": "protein", "id": ids_str})
    raw = fetch_cached(url, f"esummary_protein_{ids_str[:80]}")
    if not raw:
        return []
    try:
        data = json.loads(raw)
        results = data.get("result", {})
        uids = results.get("uids", [])
        summaries = []
        for uid in uids:
            rec = results.get(str(uid), {})
            summaries.append({
                "uid": uid,
                "accession": rec.get("caption", ""),
                "title": rec.get("title", ""),
                "length": rec.get("slen", 0),
                "organism": rec.get("organism", ""),
                "extra": rec.get("extra", ""),
            })
        return summaries
    except json.JSONDecodeError:
        return []


def efetch_protein_fasta(accession):
    """Fetch protein FASTA for a single accession."""
    url = ncbi_url("efetch", {
        "db": "protein",
        "id": accession,
        "rettype": "fasta",
        "retmode": "text",
    })
    raw = fetch_cached(url, f"efetch_fasta_{accession}")
    if not raw:
        return None, None
    lines = raw.strip().split("\n")
    if not lines or not lines[0].startswith(">"):
        return None, None
    header = lines[0]
    sequence = "".join(l.strip() for l in lines[1:])
    return header, sequence


def search_virus_protein(taxids, protein_search_terms, known_accessions, max_results=5, organism_search=None):
    """
    Search for protein records matching a virus taxid and protein name keywords.
    Returns a list of candidate records (summaries).
    """
    candidates = []
    seen_acc = set()

    # First, fetch known accessions directly
    for acc in known_accessions:
        summaries = efetch_protein_summary([acc])
        for s in summaries:
            key = s.get("accession", acc)
            if key not in seen_acc:
                seen_acc.add(key)
                s["source"] = "known_refseq_accession"
                candidates.append(s)

    # Then search by taxid + protein terms
    for taxid in taxids:
        for term in protein_search_terms:
            query = f'txid{taxid}[Organism] AND {term}[Title]'
            ids = esearch_protein(query, retmax=10)
            if ids:
                summaries = efetch_protein_summary(ids)
                for s in summaries:
                    acc = s.get("accession", "")
                    if acc and acc not in seen_acc:
                        seen_acc.add(acc)
                        s["source"] = f"esearch: {query}"
                        candidates.append(s)

    # Fallback: search by organism name if provided (for viruses where taxid search fails)
    if organism_search and len(candidates) < 3:
        for term in protein_search_terms:
            query = f'{organism_search}[Organism] AND {term}[Title]'
            ids = esearch_protein(query, retmax=10)
            if ids:
                summaries = efetch_protein_summary(ids)
                for s in summaries:
                    acc = s.get("accession", "")
                    if acc and acc not in seen_acc:
                        seen_acc.add(acc)
                        s["source"] = f"esearch: {query}"
                        candidates.append(s)

    return candidates


def score_candidate(summary, protein_search_terms):
    """Score a protein record for relevance. Higher = better."""
    score = 0
    title = summary.get("title", "").lower()
    acc = summary.get("accession", "")

    # Prefer RefSeq
    if acc.startswith("NP_") or acc.startswith("YP_"):
        score += 100

    # Prefer records whose title matches the protein keywords
    for term in protein_search_terms:
        if term.lower() in title:
            score += 50

    # Prefer longer sequences (more likely full-length)
    length = summary.get("length", 0)
    if isinstance(length, str):
        try:
            length = int(length)
        except ValueError:
            length = 0
    if length > 500:
        score += 20
    elif length > 200:
        score += 10

    # Prefer records explicitly mentioning the virus
    for kw in ["feline", "fipv", "felv", "fiv", "calicivirus"]:
        if kw in title:
            score += 10

    # Prefer known accessions
    if summary.get("source", "").startswith("known_refseq"):
        score += 200

    return score


def select_best(candidates, protein_search_terms, max_select=4):
    """Select the best candidates: 1 reference + up to 3 variants."""
    if not candidates:
        return []

    scored = [(score_candidate(c, protein_search_terms), c) for c in candidates]
    scored.sort(key=lambda x: -x[0])

    selected = []
    for _score, c in scored[:max_select]:
        selected.append(c)

    return selected


def build_catalog():
    """Main catalog builder."""
    catalog = {
        "metadata": {
            "description": (
                "Reference protein sequences for common feline viral pathogens, "
                "compiled from NCBI GenBank/RefSeq for computational epitope "
                "scanning in veterinary vaccine research."
            ),
            "version": "0.1.0",
            "created": "2026-10-22",
            "source": "NCBI E-utilities (esearch, esummary, efetch on protein database)",
            "tool_params": f"tool={TOOL}, email={EMAIL}",
            "caveat": (
                "These are reference sequences for computational epitope scanning. "
                "They are not validated constructs and do not represent any "
                "specific isolate used in experimental work. Strain diversity "
                "within each virus is extensive; the variants included here are "
                "a small representative sample for initial computational analysis."
            ),
        },
        "viruses": {},
    }

    total_proteins = 0
    total_failures = 0

    for target in TARGETS:
        virus_key = target["virus_key"]
        print(f"\n{'='*60}")
        print(f"Processing: {target['virus_name']}")
        print(f"{'='*60}")

        virus_entry = {
            "name": target["virus_name"],
            "description": target["description"],
            "taxids": target["taxids"],
            "proteins": {},
        }

        for prot in target["proteins"]:
            prot_key = prot["key"]
            print(f"\n  Searching: {prot['name']}...")

            candidates = search_virus_protein(
                target["taxids"],
                prot["search_terms"],
                prot.get("known_accessions", []),
                organism_search=target.get("organism_search"),
            )
            print(f"    Found {len(candidates)} candidate records")

            selected = select_best(candidates, prot["search_terms"], max_select=4)
            print(f"    Selected {len(selected)} records")

            entries = []
            for sel in selected:
                acc = sel.get("accession", "")
                header, sequence = efetch_protein_fasta(acc)

                entry = {
                    "accession": acc,
                    "title": sel.get("title", ""),
                    "organism": sel.get("organism", ""),
                    "length": len(sequence) if sequence else sel.get("length", 0),
                    "is_refseq": acc.startswith("NP_") or acc.startswith("YP_"),
                    "sequence_retrieved": sequence is not None,
                }

                if sequence:
                    entry["sequence"] = sequence
                    total_proteins += 1
                    print(f"    OK {acc}: {sel.get('title', '')[:60]}... ({len(sequence)} aa)")
                else:
                    entry["retrieval_error"] = "Failed to fetch FASTA"
                    total_failures += 1
                    print(f"    FAIL {acc}: FASTA retrieval failed")

                entries.append(entry)

            if not entries:
                total_failures += 1
                print(f"    FAIL No records found for {prot['name']}")

            virus_entry["proteins"][prot_key] = {
                "name": prot["name"],
                "entries": entries,
                "entry_count": len(entries),
            }

        catalog["viruses"][virus_key] = virus_entry

    catalog["metadata"]["total_protein_sequences_retrieved"] = total_proteins
    catalog["metadata"]["total_retrieval_failures"] = total_failures

    return catalog


def run_selftest():
    """Offline structural checks on an existing catalog file."""
    print("Running selftest (offline structural checks)...\n")
    errors = []

    # Check output file exists
    if not OUTPUT_FILE.exists():
        # Create a minimal synthetic catalog for structure testing
        print("  No catalog file found — testing with synthetic data...")
        test_catalog = {
            "metadata": {
                "description": "test",
                "version": "0.1.0",
                "created": "2026-10-22",
                "source": "test",
                "caveat": "test",
                "total_protein_sequences_retrieved": 2,
                "total_retrieval_failures": 0,
            },
            "viruses": {
                "FCoV": {
                    "name": "Feline coronavirus",
                    "description": "test",
                    "taxids": [12663],
                    "proteins": {
                        "spike": {
                            "name": "Spike glycoprotein (S)",
                            "entries": [
                                {
                                    "accession": "NP_007442.1",
                                    "title": "spike glycoprotein [Feline coronavirus]",
                                    "organism": "Feline infectious peritonitis virus",
                                    "length": 1452,
                                    "is_refseq": True,
                                    "sequence_retrieved": True,
                                    "sequence": "M" * 1452,
                                }
                            ],
                            "entry_count": 1,
                        }
                    },
                }
            },
        }
    else:
        with open(OUTPUT_FILE, "r", encoding="utf-8") as f:
            test_catalog = json.load(f)
        print(f"  Loaded catalog from {OUTPUT_FILE}")

    # 1. Top-level structure
    for key in ["metadata", "viruses"]:
        if key not in test_catalog:
            errors.append(f"Missing top-level key: {key}")
    print(f"  [{'PASS' if not errors else 'FAIL'}] Top-level structure")

    # 2. Metadata fields
    meta_keys = ["description", "version", "created", "source", "caveat"]
    for mk in meta_keys:
        if mk not in test_catalog.get("metadata", {}):
            errors.append(f"Missing metadata key: {mk}")
    print(f"  [{'PASS' if not errors else 'FAIL'}] Metadata fields")

    # 3. Virus entries structure
    for vkey, vdata in test_catalog.get("viruses", {}).items():
        if "name" not in vdata:
            errors.append(f"Virus {vkey} missing 'name'")
        if "proteins" not in vdata:
            errors.append(f"Virus {vkey} missing 'proteins'")
        for pkey, pdata in vdata.get("proteins", {}).items():
            if "entries" not in pdata:
                errors.append(f"Virus {vkey} protein {pkey} missing 'entries'")
            for i, entry in enumerate(pdata.get("entries", [])):
                acc = entry.get("accession", "")
                if not acc:
                    errors.append(f"Virus {vkey} protein {pkey} entry {i} missing accession")
                # Accession format: should look like a GenBank/RefSeq protein accession
                if acc and not re.match(r'^[A-Z]{1,3}[_]?\d+(\.\d+)?$', acc):
                    errors.append(f"Suspicious accession format: {acc}")
                if "length" not in entry:
                    errors.append(f"Virus {vkey} protein {pkey} entry {i} missing length")
    print(f"  [{'PASS' if not errors else 'FAIL'}] Virus/protein entry structure")

    # 4. Expected viruses present
    expected_viruses = {"FCoV", "FeLV", "FIV", "FCV"}
    found_viruses = set(test_catalog.get("viruses", {}).keys())
    if OUTPUT_FILE.exists():
        missing = expected_viruses - found_viruses
        if missing:
            errors.append(f"Missing expected viruses: {missing}")
        print(f"  [{'PASS' if not missing else 'FAIL'}] Expected viruses present: {found_viruses}")
    else:
        print(f"  [SKIP] Virus completeness check (synthetic data)")

    # 5. Accession format spot-checks
    accession_pattern = re.compile(r'^[A-Z]{1,3}[_]?\d{4,}(\.\d+)?$')
    bad_accessions = []
    for vkey, vdata in test_catalog.get("viruses", {}).items():
        for pkey, pdata in vdata.get("proteins", {}).items():
            for entry in pdata.get("entries", []):
                acc = entry.get("accession", "")
                if acc and not accession_pattern.match(acc):
                    bad_accessions.append(acc)
    if bad_accessions:
        errors.append(f"Bad accession formats: {bad_accessions}")
    print(f"  [{'PASS' if not bad_accessions else 'FAIL'}] Accession format validation")

    # Summary
    print(f"\n  Selftest complete: {len(errors)} errors")
    if errors:
        for e in errors:
            print(f"    ERROR: {e}")
        return False
    else:
        print("  All checks passed.")
        return True


def main():
    parser = argparse.ArgumentParser(description="Feline pathogen proteome catalog builder")
    parser.add_argument("--selftest", action="store_true", help="Run offline structural checks")
    args = parser.parse_args()

    if args.selftest:
        ok = run_selftest()
        sys.exit(0 if ok else 1)

    print("Building feline pathogen proteome catalog...")
    print(f"Output: {OUTPUT_FILE}")
    print(f"Cache:  {CACHE_DIR}")

    catalog = build_catalog()

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    with open(OUTPUT_FILE, "w", encoding="utf-8") as f:
        json.dump(catalog, f, indent=2, ensure_ascii=False)

    print(f"\n{'='*60}")
    print(f"Catalog written to {OUTPUT_FILE}")
    print(f"Total protein sequences retrieved: {catalog['metadata']['total_protein_sequences_retrieved']}")
    print(f"Total retrieval failures: {catalog['metadata']['total_retrieval_failures']}")

    # Summary table
    print(f"\nSummary:")
    for vkey, vdata in catalog["viruses"].items():
        print(f"  {vdata['name']}:")
        for pkey, pdata in vdata["proteins"].items():
            n = len([e for e in pdata["entries"] if e.get("sequence_retrieved")])
            print(f"    {pdata['name']}: {n} sequences")


if __name__ == "__main__":
    main()
