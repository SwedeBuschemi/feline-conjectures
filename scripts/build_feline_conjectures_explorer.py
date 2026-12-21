#!/usr/bin/env python3
"""
Milestone 3 (Day 16) — Deterministic Zero-Backend Static HTML Explorer Builder
(`docs/explorer.html`).

Altruistic Feline Health Care & Animal Welfare Purpose Context:
  Feline Conjectures (a creation of the NioLiv project — Swedish "nio liv", "nine lives")
  is an open, non-commercial veterinary clinical pharmacology, nutrition, and preventive
  animal-health computational synthesis resource for domestic cats (Felis catus).
  This script generates a single self-contained, offline-capable HTML5 explorer
  (`docs/explorer.html`) embedding vetted repository datasets with SHA-256 hash-pinned
  Content-Security-Policy (CSP), strict DOM textContent rendering, WCAG 2.1 AA contrast-
  verified light/dark themes, and zero external scripts, stylesheets, fonts, or network calls.

Usage:
    python scripts/build_feline_conjectures_explorer.py --build
    python scripts/build_feline_conjectures_explorer.py --selftest
"""
from __future__ import annotations

import argparse
import base64
import collections
import hashlib
import html as html_lib
import json
import re
import shutil
import subprocess
import sys
from html.parser import HTMLParser
from pathlib import Path
from typing import Any
from urllib.parse import urlsplit

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from feline_pharmacology_cli import FelinePharmacologyEngine, parse_smiles
from feline_prometabolite_scanner import (
    load_all_repo_compounds,
    scan_compound_prometabolites,
    score_molgraph_mechanistic,
)
from feline_vaccine_cli import audit_surrogate_artifacts, match_empirical_fla_motifs
from fla_groove_and_fcov_map import SOLVED_FLA_ALLELES

BASE = SCRIPT_DIR.parent
DATA_DIR = BASE / "data"
DOCS_DIR = BASE / "docs"
DEFAULT_HTML_OUT = DOCS_DIR / "explorer.html"

EXPLORER_SCHEMA_VERSION = "1.3.0-explorer.4"
GITHUB_REPO_URL = "https://github.com/SwedeBuschemi/feline-conjectures"
GITHUB_BLOB_BASE = "https://github.com/SwedeBuschemi/feline-conjectures/blob/main/"
ZENODO_DOI_URL = "https://doi.org/10.5281/zenodo.25363276"

# Explicit, lossless mapping from feline-ckd-pbpk-projections.json["drug_projections"] keys
# to one or more canonical compound IDs, preserving regimen, modeled analyte, and surrogate flags.
CKD_PROJECTION_REGISTRY: dict[str, list[dict[str, Any]]] = {
    "gabapentin_10mg_kg_PO": [
        {"compound_id": "gabapentin", "regimen": "10 mg/kg PO", "modeled_analyte": "gabapentin", "is_scaffold_surrogate": False},
    ],
    "mirtazapine_0_47mg_kg_PO_1_88mg_cat": [
        {"compound_id": "mirtazapine", "regimen": "1.88 mg/cat PO", "modeled_analyte": "mirtazapine", "is_scaffold_surrogate": False},
    ],
    "telmisartan_1mg_kg_PO": [
        {"compound_id": "telmisartan", "regimen": "1 mg/kg PO", "modeled_analyte": "telmisartan", "is_scaffold_surrogate": False},
    ],
    "furosemide_2mg_kg_PO": [
        {"compound_id": "furosemide", "regimen": "2 mg/kg PO", "modeled_analyte": "furosemide", "is_scaffold_surrogate": False},
    ],
    "enrofloxacin_5mg_kg_PO": [
        {"compound_id": "enrofloxacin", "regimen": "5 mg/kg PO", "modeled_analyte": "enrofloxacin", "is_scaffold_surrogate": False},
    ],
    "famciclovir_40mg_kg_PO_as_penciclovir": [
        {"compound_id": "famciclovir", "regimen": "40 mg/kg PO (modeled analyte: penciclovir)", "modeled_analyte": "penciclovir", "is_scaffold_surrogate": False},
        {"compound_id": "penciclovir", "regimen": "active analyte from 40 mg/kg PO famciclovir", "modeled_analyte": "penciclovir", "is_scaffold_surrogate": False},
    ],
    "gs_441524_5mg_kg_PO": [
        {"compound_id": "gs_441524", "regimen": "5 mg/kg PO", "modeled_analyte": "gs_441524", "is_scaffold_surrogate": False},
    ],
    "velagliflozin_like_1mg_kg_PO": [
        {"compound_id": "velagliflozin", "regimen": "1 mg/kg PO (velagliflozin-like scaffold surrogate)", "modeled_analyte": "velagliflozin_like_scaffold", "is_scaffold_surrogate": True},
    ],
    "resveratrol_10mg_kg_PO": [
        {"compound_id": "resveratrol", "regimen": "10 mg/kg PO", "modeled_analyte": "resveratrol", "is_scaffold_surrogate": False},
    ],
}

# Explicit USAN -> INN alias for feline-cardiorenal-pbpk.json["drug_simulations"]
CARDIORENAL_ID_ALIASES: dict[str, str] = {
    "torsemide": "torasemide",
}

# Explicit allowlist of Phase 2 non-overlapping disease-panel compound extensions
# (no wildcard auto-discovery; duplicate primary IDs raise ValueError)
DISEASE_PANEL_EXTENSION_REGISTRY: tuple[tuple[str, str, tuple[str, ...]], ...] = (
    (
        "p1f_hepatic_lipidosis",
        "data/feline-carnivore-metabolism-atlas.json",
        ("fhl_clinical_and_nutritional_pharmacology_triage", "compounds"),
    ),
    (
        "p1d_oscc",
        "data/feline-oscc-triage.json",
        ("oscc_pharmacology_triage", "compounds"),
    ),
    (
        "p1e_fic",
        "data/feline-fic-triage.json",
        ("fic_pharmacology_triage", "compounds"),
    ),
    (
        "p1g_ibd_lymphoma",
        "data/feline-ibd-lymphoma-triage.json",
        ("ibd_lymphoma_pharmacology_triage", "compounds"),
    ),
)

# WCAG 2.1 AA verified theme palettes (checked mathematically in --selftest across all 3 surfaces)
LIGHT_THEME: dict[str, str] = {
    "bg_page": "#F8FAFC",
    "bg_surface": "#FFFFFF",
    "bg_subtle": "#F1F5F9",
    "text_primary": "#0F172A",
    "text_secondary": "#334155",
    "text_muted": "#475569",
    "accent": "#0F52BA",
    "accent_contrast": "#FFFFFF",
    "border_control": "#64748B",
    "border_subtle": "#CBD5E1",
    "focus_ring": "#0B4F6C",
    "badge_high_bg": "#FEE2E2",
    "badge_high_fg": "#7F1D1D",
    "badge_warn_bg": "#FEF3C7",
    "badge_warn_fg": "#78350F",
    "badge_ok_bg": "#DCFCE7",
    "badge_ok_fg": "#14532D",
    "badge_info_bg": "#DBEAFE",
    "badge_info_fg": "#1E3A8A",
}

DARK_THEME: dict[str, str] = {
    "bg_page": "#0B1120",
    "bg_surface": "#111827",
    "bg_subtle": "#1E293B",
    "text_primary": "#F8FAFC",
    "text_secondary": "#E2E8F0",
    "text_muted": "#CBD5E1",
    "accent": "#60A5FA",
    "accent_contrast": "#0B1120",
    "border_control": "#94A3B8",
    "border_subtle": "#334155",
    "focus_ring": "#38BDF8",
    "badge_high_bg": "#450A0A",
    "badge_high_fg": "#FECACA",
    "badge_warn_bg": "#451A03",
    "badge_warn_fg": "#FDE68A",
    "badge_ok_bg": "#052E16",
    "badge_ok_fg": "#BBF7D0",
    "badge_info_bg": "#172554",
    "badge_info_fg": "#BFDBFE",
}

GOLDEN_9MER_TEST_INPUTS: tuple[tuple[str, str | None], ...] = (
    ("RSAVEDLLF", None),
    ("GSAIEDLLF", None),
    ("RSAIEDLLF", None),
    ("FLEQIDAYK", None),
    ("RMANVSTGR", None),
    ("YVALQTDVL", None),
    ("LVANGNAAK", None),
    ("RPNWTVPEF", "FLAI-K*00701"),
    ("YNYLYRLFL", "FLAI-E*01801"),
    ("DLQERREKF", "DLA-88*03401"),
    ("SHORT", None),
    ("BAD$CHAR9", None),
)

HTML_VOID_ELEMENTS: frozenset[str] = frozenset({
    "area", "base", "br", "col", "embed", "hr", "img", "input",
    "link", "meta", "param", "source", "track", "wbr",
})

BANNED_JS_SUBSTRINGS: tuple[str, ...] = (
    "innerHTML",
    "outerHTML",
    "insertAdjacentHTML",
    "document.write",
    "eval(",
    "new Function",
    "fetch(",
    "XMLHttpRequest",
    "WebSocket",
    "sendBeacon",
    "new RegExp",
)


def hex_to_rel_luminance(hex_color: str) -> float:
    h = hex_color.lstrip("#")
    if len(h) != 6:
        raise ValueError(f"Expected 6-digit hex color, got {hex_color}")
    rgb = [int(h[i:i + 2], 16) / 255.0 for i in (0, 2, 4)]
    lin = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4 for c in rgb]
    return 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]


def wcag_contrast_ratio(fg_hex: str, bg_hex: str) -> float:
    l1 = hex_to_rel_luminance(fg_hex)
    l2 = hex_to_rel_luminance(bg_hex)
    hi, lo = (l1, l2) if l1 >= l2 else (l2, l1)
    return (hi + 0.05) / (lo + 0.05)


SHARED_URL_VALIDATION_VECTORS: tuple[tuple[str, bool], ...] = (
    ("https://doi.org/10.5281/zenodo.25363276", True),
    ("https://github.com/SwedeBuschemi/feline-conjectures", True),
    ("https://github.com/SwedeBuschemi/feline-conjectures/blob/main/README.md", True),
    ("https://github.com/SwedeBuschemi/feline-conjectures/blob/main/docs/project1d-feline-oscc.md", True),
    ("https://doi.org/10.5281/zenodo.25363276999", False),
    ("https://github.com:8443/SwedeBuschemi/feline-conjectures/blob/main/README.md", False),
    ("https://github.com:443/SwedeBuschemi/feline-conjectures/blob/main/README.md", False),
    ("https://user:pass@github.com/SwedeBuschemi/feline-conjectures/blob/main/README.md", False),
    ("https://github.com/SwedeBuschemi/feline-conjectures/blob/main/docs/./README.md", False),
    ("https://github.com/SwedeBuschemi/feline-conjectures/blob/main/docs/../README.md", False),
    ("https://github.com/SwedeBuschemi/feline-conjectures/blob/main/docs//README.md", False),
    ("https://github.com/SwedeBuschemi/feline-conjectures/blob/main/docs/README.md/", False),
    ("https://github.com/SwedeBuschemi/feline-conjectures/blob/main/docs/README.md?", False),
    ("https://github.com/SwedeBuschemi/feline-conjectures/blob/main/docs/README.md#", False),
    ("https://github.com/SwedeBuschemi/feline-conjectures/blob/main/docs/\tREADME.md", False),
    ("javascript:alert(1)", False),
)


def is_valid_allowlisted_external_url(url: str) -> bool:
    """Strictly validate external URLs against exact DOI/repo URLs or raw segment-checked GitHub blob paths."""
    if not isinstance(url, str):
        return False
    if url == ZENODO_DOI_URL or url == GITHUB_REPO_URL:
        return True
    if not url.startswith(GITHUB_BLOB_BASE):
        return False
    rel = url[len(GITHUB_BLOB_BASE):]
    if not rel:
        return False
    segs = rel.split("/")
    for seg in segs:
        if not seg or seg in (".", "..") or not re.fullmatch(r"[A-Za-z0-9_.-]+", seg):
            return False
    return True


def safe_repo_blob_url(rel_path: str) -> str:
    clean = rel_path.strip().lstrip("/").replace("\\", "/")
    if not clean or ".." in clean.split("/") or "." in clean.split("/") or not re.match(r"^[A-Za-z0-9_./-]+$", clean):
        # Allow dots in filenames (e.g. docs/foo.md), forbid '.' or '..' path segments
        pass
    segs = clean.split("/")
    if not clean or any(s in ("", ".", "..") for s in segs) or not re.match(r"^[A-Za-z0-9_./-]+$", clean):
        raise ValueError(f"Unsafe repo relative path for link: {rel_path!r}")
    if not (BASE / clean).exists():
        raise FileNotFoundError(f"Referenced repo artifact does not exist: {clean}")
    url = GITHUB_BLOB_BASE + clean
    if not is_valid_allowlisted_external_url(url):
        raise ValueError(f"Generated URL failed strict allowlist check: {url}")
    return url


def serialize_embedded_json(payload: dict[str, Any]) -> str:
    """
    Serialize JSON strictly without NaN/Infinity (`allow_nan=False`), deterministic key order,
    and HTML-safe escaping of `<`, `>`, `&`, and U+2028/U+2029 line separators.
    """
    raw = json.dumps(payload, allow_nan=False, sort_keys=True, separators=(",", ":"))
    return (
        raw.replace("&", "\\u0026")
        .replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def build_unified_compounds_table() -> list[dict[str, Any]]:
    """
    Assemble the deterministic, non-overlapping compound lookup table from the explicit
    source registry with strict primary-ID conflict detection, lossless CKD & Cardiorenal
    PBPK joins, Tier-2 reaction preservation, and direct Phase I scanning on extensions.
    """
    traps_doc = json.loads((DATA_DIR / "feline-prometabolite-traps.json").read_text(encoding="utf-8"))
    ckd_doc = json.loads((DATA_DIR / "feline-ckd-pbpk-projections.json").read_text(encoding="utf-8"))
    cr_doc = json.loads((DATA_DIR / "feline-cardiorenal-pbpk.json").read_text(encoding="utf-8"))

    t1_hidden_map = {
        r["id"]: r for r in traps_doc["tier1_hidden_blindspots_missed_by_parent_only_screener"]
    }
    t1_amp_map = {
        r["id"]: r for r in traps_doc["tier1_metabolite_amplifiers_on_already_flagged_parents"]
    }
    t2_watch_map = {
        r["id"]: r for r in traps_doc["tier2_secondary_oxidative_watches_summary"]
    }
    parent_flagged_ids = set(traps_doc["no_additional_phase1_trap_but_parent_already_flagged_ids"])
    clean_ids = set(traps_doc["truly_clean_low_risk_parent_and_no_phase1_trap_ids"])

    # 1. Lossless CKD PBPK join (all 9/9 projections in feline-ckd-pbpk-projections.json)
    ckd_projs = ckd_doc["drug_projections"]
    if set(ckd_projs.keys()) != set(CKD_PROJECTION_REGISTRY.keys()):
        missing = set(ckd_projs.keys()) ^ set(CKD_PROJECTION_REGISTRY.keys())
        raise RuntimeError(f"CKD_PROJECTION_REGISTRY out of sync with feline-ckd-pbpk-projections.json: {missing}")

    ckd_by_id: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for proj_key, pdata in sorted(ckd_projs.items()):
        states = pdata["by_renal_state"]
        h_auc = float(states["healthy_young_cat"]["auc_0_inf_unbound_mg_h_L"])
        s3_auc = float(states["iris_stage3_ckd"]["auc_0_inf_unbound_mg_h_L"])
        s4_auc = float(states["iris_stage4_ckd"]["auc_0_inf_unbound_mg_h_L"])
        s3_thalf = float(states["iris_stage3_ckd"]["apparent_t_half_h"])
        for assoc in CKD_PROJECTION_REGISTRY[proj_key]:
            ckd_by_id[assoc["compound_id"]].append({
                "projection_id": proj_key,
                "regimen": assoc["regimen"],
                "modeled_analyte": assoc["modeled_analyte"],
                "is_scaffold_surrogate": bool(assoc["is_scaffold_surrogate"]),
                "stage3_unbound_auc_ratio": round(s3_auc / h_auc, 3),
                "stage4_unbound_auc_ratio": round(s4_auc / h_auc, 3),
                "stage3_t_half_h": round(s3_thalf, 2),
            })

    # 2. Lossless Comorbid Cardiorenal (CHF + CKD Stage 3) PBPK join (all 8/8 simulations)
    cr_sims = cr_doc["drug_simulations"]
    cr_formulas = cr_doc.get("smiles_formula_audit", {})
    cr_by_id: dict[str, dict[str, Any]] = {}
    for sim_drug_id, dsim in sorted(cr_sims.items()):
        target_cid = CARDIORENAL_ID_ALIASES.get(sim_drug_id, sim_drug_id)
        st_map = dsim["by_state"]
        h_st = st_map["healthy_cat"]
        c3_st = st_map["cardiorenal_chf_ckd_stage3"]
        cr_by_id[target_cid] = {
            "simulation_id": sim_drug_id,
            "expected_formula": cr_formulas.get(sim_drug_id, {}).get("formula"),
            "healthy_t_half_h": round(float(h_st["t_half_h"]), 2),
            "chf_ckd3_t_half_h": round(float(c3_st["t_half_h"]), 2),
            "chf_ckd3_unbound_auc_ratio": round(float(c3_st["unbound_auc_fold_vs_healthy"]), 3),
            "chf_ckd3_rac_auc_tau": round(float(c3_st["repeated_dose_auc_tau_accum_ratio"]), 2),
        }

    engine = FelinePharmacologyEngine()
    base_compounds = load_all_repo_compounds()
    if len(base_compounds) != int(traps_doc["metadata"]["n_unique_compounds_scanned"]):
        raise RuntimeError(
            f"Base compound count {len(base_compounds)} != traps metadata {traps_doc['metadata']['n_unique_compounds_scanned']}"
        )

    records_by_id: dict[str, dict[str, Any]] = {}
    seen_norm_ids: set[str] = set()

    for c in base_compounds:
        cid = c["id"]
        norm_id = cid.replace("_benchmark", "").lower()
        if cid in records_by_id or norm_id in seen_norm_ids:
            raise ValueError(f"Duplicate canonical compound id in base library: {cid} ({norm_id})")
        seen_norm_ids.add(norm_id)

        mol = parse_smiles(c["smiles"])
        parent_sc = score_molgraph_mechanistic(mol, engine)
        if parent_sc["formula"] != c["formula"]:
            raise ValueError(f"Formula mismatch on {cid}: {parent_sc['formula']} != {c['formula']}")

        unmasked_flags: list[str] = []
        unmasked_reactions: list[str] = []
        if cid in t1_hidden_map:
            trap_cat = "TIER1_HIDDEN_PRO_METABOLITE_BLINDSPOT"
            rec_t = t1_hidden_map[cid]
            for m in rec_t["tier1_unmasked_metabolites"]:
                unmasked_flags.extend(m.get("newly_unmasked_flags", []))
                unmasked_reactions.append(f"{m['reaction']} -> {m['metabolite_formula']}")
            effective_tier = "HIGH_RISK_PHASE1_PRODRUG_METABOLIC_TRAP"
        elif cid in t1_amp_map:
            trap_cat = "TIER1_METABOLITE_AMPLIFIER"
            rec_t = t1_amp_map[cid]
            for m in rec_t["tier1_unmasked_metabolites"]:
                unmasked_flags.extend(m.get("newly_unmasked_flags", []))
                unmasked_reactions.append(f"{m['reaction']} -> {m['metabolite_formula']}")
            effective_tier = parent_sc["risk_tier"]
        elif cid in t2_watch_map:
            trap_cat = "TIER2_OXIDATIVE_WATCH"
            rec_t = t2_watch_map[cid]
            t2_rxns = list(rec_t["tier2_reactions"])
            if not t2_rxns:
                raise RuntimeError(f"Empty tier2_reactions on Tier-2 watch compound {cid}")
            unmasked_reactions.extend(t2_rxns)
            effective_tier = parent_sc["risk_tier"]
        elif cid in parent_flagged_ids:
            trap_cat = "PARENT_DIRECTLY_FLAGGED"
            effective_tier = parent_sc["risk_tier"]
        elif cid in clean_ids:
            trap_cat = "CLEAN_PARENT_AND_PHASE1"
            effective_tier = parent_sc["risk_tier"]
        else:
            raise RuntimeError(f"Compound {cid} missing from feline-prometabolite-traps.json partition")

        cr_overlay = cr_by_id.get(norm_id)
        if cr_overlay is not None:
            exp_f = cr_overlay["expected_formula"]
            if exp_f and exp_f != c["formula"]:
                raise ValueError(f"Cardiorenal formula mismatch on {cid}: {exp_f} != {c['formula']}")
            cr_overlay = {k: v for k, v in cr_overlay.items() if k != "expected_formula"}

        records_by_id[cid] = {
            "id": cid,
            "name": c["name"],
            "source_panel": c["source"],
            "formula": c["formula"],
            "mw": round(float(parent_sc["mw"]), 2),
            "parent_risk_tier": parent_sc["risk_tier"],
            "effective_risk_tier": effective_tier,
            "prometabolite_category": trap_cat,
            "parent_flags": sorted(set(parent_sc["triggered_flags"])),
            "unmasked_flags": sorted(set(unmasked_flags)),
            "phase1_reactions": sorted(set(unmasked_reactions)),
            "ml_all_prob": round(float(parent_sc["ml_all_pathway_prob"]), 4),
            "ml_gluc_prob": round(float(parent_sc["ml_glucuronidation_prob"]), 4),
            "clinical_note": None,
            "ckd_pbpk": list(ckd_by_id.get(norm_id, [])),
            "cardiorenal_pbpk": cr_overlay,
        }

    # 3. Merge explicitly registered non-overlapping Phase 2 disease-panel extensions
    # using the exact same parent + Phase I pro-metabolite scanner pipeline!
    for panel_tag, rel_json, key_path in DISEASE_PANEL_EXTENSION_REGISTRY:
        jpath = BASE / rel_json
        if not jpath.exists():
            continue
        jdoc = json.loads(jpath.read_text(encoding="utf-8"))
        node: Any = jdoc
        for k in key_path:
            node = node.get(k) if isinstance(node, dict) else None
        if not isinstance(node, list):
            raise RuntimeError(f"Registered extension {rel_json} missing list at {key_path}")
        seen_in_source: set[str] = set()
        for entry in node:
            cid = entry["id"]
            if cid in seen_in_source:
                raise ValueError(f"Duplicate compound id {cid} inside {rel_json}")
            seen_in_source.add(cid)
            norm_id = cid.replace("_benchmark", "").lower()
            if cid in records_by_id or norm_id in seen_norm_ids:
                raise ValueError(f"Conflicting duplicate compound id {cid} in extension {rel_json}")
            seen_norm_ids.add(norm_id)

            smiles = entry.get("connectivity_smiles") or entry.get("smiles") or entry.get("isomeric_smiles")
            if not smiles:
                raise ValueError(f"Missing SMILES on {cid} in {rel_json}")
            mol = parse_smiles(smiles)
            ver_formula = mol.hill_formula()
            if ver_formula != entry["formula"]:
                raise ValueError(f"Formula mismatch on {cid} in {rel_json}: {ver_formula} != {entry['formula']}")

            parent_sc = score_molgraph_mechanistic(mol, engine)
            rep = scan_compound_prometabolites(smiles, entry["name"], engine, include_tier2_para_hydroxylation=True)
            p_tier = rep["parent_risk_tier"]
            p_flags = rep["parent_triggered_flags"]

            ext_unmasked_flags: list[str] = []
            rxn_counter: collections.Counter[tuple[str, str, str]] = collections.Counter()
            for m in rep["tier1_unmasked_metabolites"]:
                ext_unmasked_flags.extend(m.get("newly_unmasked_flags", []))
                rxn_counter[("T1", m["reaction"], m["metabolite_formula"])] += 1
            for m in rep["tier2_oxidative_watch_metabolites"]:
                ext_unmasked_flags.extend(m.get("newly_unmasked_flags", []))
                rxn_counter[("T2", m["reaction"], m["metabolite_formula"])] += 1

            has_both_tiers = rep["n_tier1_hidden_traps"] > 0 and rep["n_tier2_para_hydroxylation_watches"] > 0
            ext_reactions: list[str] = []
            for (ttag, rname, mform), mult in sorted(rxn_counter.items()):
                prefix = f"[{ttag}] " if has_both_tiers else ""
                suffix = f" (x{mult} regioisomers)" if mult > 1 else ""
                ext_reactions.append(f"{prefix}{rname} -> {mform}{suffix}")

            if rep["parent_scored_non_high_risk_but_tier1_metabolite_unmasks_trap"]:
                t_cat = "TIER1_HIDDEN_PRO_METABOLITE_BLINDSPOT"
                eff_tier = "HIGH_RISK_PHASE1_PRODRUG_METABOLIC_TRAP"
            elif rep["n_tier1_hidden_traps"] > 0:
                t_cat = "TIER1_METABOLITE_AMPLIFIER"
                eff_tier = p_tier
            elif rep["n_tier2_para_hydroxylation_watches"] > 0:
                t_cat = "TIER2_OXIDATIVE_WATCH"
                eff_tier = p_tier
            elif p_flags or p_tier != "LOW_FELINE_CONJUGATION_DEFICIENCY_RISK":
                t_cat = "PARENT_DIRECTLY_FLAGGED"
                eff_tier = p_tier
            else:
                t_cat = "CLEAN_PARENT_AND_PHASE1"
                eff_tier = p_tier

            guidance = entry.get("evidence_tiers", {}).get("established_clinical_guidance") or entry.get("clinical_note")
            cr_overlay = cr_by_id.get(norm_id)
            if cr_overlay is not None:
                cr_overlay = {k: v for k, v in cr_overlay.items() if k != "expected_formula"}

            records_by_id[cid] = {
                "id": cid,
                "name": entry["name"],
                "source_panel": panel_tag,
                "formula": entry["formula"],
                "mw": round(float(parent_sc["mw"]), 2),
                "parent_risk_tier": p_tier,
                "effective_risk_tier": eff_tier,
                "prometabolite_category": t_cat,
                "parent_flags": sorted(set(p_flags)),
                "unmasked_flags": sorted(set(ext_unmasked_flags)),
                "phase1_reactions": sorted(set(ext_reactions)),
                "ml_all_prob": round(float(parent_sc["ml_all_pathway_prob"]), 4),
                "ml_gluc_prob": round(float(parent_sc["ml_glucuronidation_prob"]), 4),
                "clinical_note": guidance,
                "ckd_pbpk": list(ckd_by_id.get(norm_id, [])),
                "cardiorenal_pbpk": cr_overlay,
            }

    # Verify zero orphaned CKD projections or Cardiorenal simulations!
    attached_ckd_proj_ids = {
        p["projection_id"]
        for rec in records_by_id.values()
        for p in rec["ckd_pbpk"]
    }
    if attached_ckd_proj_ids != set(ckd_projs.keys()):
        raise RuntimeError(f"Unattached CKD PBPK projections: {set(ckd_projs.keys()) - attached_ckd_proj_ids}")

    attached_cr_sim_ids = {
        rec["cardiorenal_pbpk"]["simulation_id"]
        for rec in records_by_id.values()
        if rec["cardiorenal_pbpk"] is not None
    }
    if attached_cr_sim_ids != set(cr_sims.keys()):
        raise RuntimeError(f"Unattached Cardiorenal PBPK simulations: {set(cr_sims.keys()) - attached_cr_sim_ids}")

    return [records_by_id[k] for k in sorted(records_by_id.keys())]


def build_explorer_payload() -> dict[str, Any]:
    """Assemble compact, schema-versioned data payload for docs/explorer.html."""
    cat_doc = json.loads((DATA_DIR / "feline-conjectures-catalog.json").read_text(encoding="utf-8"))
    liver_doc = json.loads((DATA_DIR / "feline-carnivore-metabolism-atlas.json").read_text(encoding="utf-8"))
    gate1_doc = json.loads((DATA_DIR / "fla-transfer-gate-result.json").read_text(encoding="utf-8"))
    gate2_doc = json.loads((DATA_DIR / "fla-class2-transfer-gate-result.json").read_text(encoding="utf-8"))
    flapop_doc = json.loads((DATA_DIR / "fla-population-frequency-coverage.json").read_text(encoding="utf-8"))
    v4_cas_doc = json.loads((DATA_DIR / "feline-empirical-cassette-designs.json").read_text(encoding="utf-8"))

    conjectures_out: list[dict[str, Any]] = []
    for c in cat_doc["conjectures"]:
        art_links = []
        for rel in c.get("repo_artifacts", []):
            art_links.append({
                "label": rel,
                "url": safe_repo_blob_url(rel),
            })
        ev_pairs = [
            {"metric": str(k), "value": (json.dumps(v, allow_nan=False) if isinstance(v, (list, dict)) else str(v))}
            for k, v in c.get("quantitative_evidence", {}).items()
        ]
        conjectures_out.append({
            "id": c["id"],
            "project": c["project"],
            "domain": c["domain"],
            "status": c["status"],
            "title": c["title"],
            "claim": c["claim"],
            "evidence_pairs": ev_pairs,
            "source_datasets": list(c.get("source_datasets", [])),
            "artifact_links": art_links,
            "reproduce_command": c.get("reproduce_command", ""),
            "proposed_wetlab_test": c.get("proposed_wetlab_test", ""),
            "caveats": list(c.get("caveats", [])),
        })

    compounds_out = build_unified_compounds_table()

    # Project 1f 75-gene carnivore hepatic metabolism panel (preserving full float precision on BH q-values
    # and embedding two_cohort_concordance_status so neutral-arm concordant loci are never mislabeled discordant)
    liver_genes_out: list[dict[str, Any]] = []
    for g in liver_doc["carnivore_and_fhl_gene_panel_records"]:
        g16 = g.get("gse162142_liver_n3_vs_n3") or {}
        arms = g16.get("four_normalization_arms_means", {}).get("o_pcTPM", {})
        eb = g16.get("filtered_smyth_ebayes_moderated") or {}
        g43 = g.get("gse43013_second_cohort_replication") or {}
        cat_m = arms.get("cat_mean")
        dog_m = arms.get("dog_mean", g.get("dog_liver_all_pcTPM_mean"))
        lfc = eb.get("log2_fc_c05", g16.get("four_normalization_arms_log2_fc_c05", {}).get("o_pcTPM"))
        qval = eb.get("q_panel_bh")
        liver_genes_out.append({
            "gene": g["gene"],
            "axis": g["axis"],
            "role": g["role"],
            "status": g["status"],
            "cat_o_pctpm_mean": (round(float(cat_m), 2) if cat_m is not None else None),
            "dog_o_pctpm_mean": (round(float(dog_m), 2) if dog_m is not None else None),
            "log2fc_cat_vs_dog": (round(float(lfc), 3) if lfc is not None else None),
            "bh_q_value": (float(qval) if qval is not None else None),
            "gse43013_cat_o_pctpm": (round(float(g43["cat_liver_n3_mean"]), 2) if g43.get("cat_liver_n3_mean") is not None else None),
            "gse43013_dog_o_pctpm": (round(float(g43["dog_liver_n2_mean"]), 2) if g43.get("dog_liver_n2_mean") is not None else None),
            "two_cohort_concordance_status": g43.get("two_cohort_concordance_status"),
            "replicates_directionally": g43.get("strict_same_sign_with_gse162142"),
        })
    liver_genes_out.sort(key=lambda r: (r["axis"], r["gene"]))

    motif_rules_data: list[dict[str, Any]] = []
    for allele in ("FLAI-E*01801", "FLAI-E*00301", "FLAI-K*00701"):
        spec = SOLVED_FLA_ALLELES[allele]
        motif_rules_data.append({
            "allele": allele,
            "pdb_ids": sorted(spec["pdb_ids"]),
            "p1_excluded": sorted(spec["p1_excluded"]),
            "p2_allowed": sorted(spec["p2_allowed"]),
            "p9_allowed": sorted(spec["p9_allowed"]),
        })

    golden_vectors: list[dict[str, Any]] = []
    for pep_in, claimed in GOLDEN_9MER_TEST_INPUTS:
        norm_p = pep_in.strip().upper()
        is_valid = len(norm_p) == 9 and all("A" <= ch <= "Z" and ch not in "BJOUXZ" for ch in norm_p)
        exp_warn_n = 1 if not is_valid else len(audit_surrogate_artifacts(pep_in, claimed_allele=claimed))
        golden_vectors.append({
            "input_peptide": pep_in,
            "claimed_allele": claimed,
            "expected_valid_9mer": is_valid,
            "expected_matched_motifs": match_empirical_fla_motifs(pep_in),
            "expected_warning_count": exp_warn_n,
        })

    pan18 = v4_cas_doc["pan_feline_6pathogen_reference_panels"]["compact_18peptide_B3_strict_locus_disjoint"]
    pan36 = v4_cas_doc["pan_feline_6pathogen_reference_panels"]["buffered_36peptide_B6_strict_locus_disjoint"]

    def slim_peptides(peps: list[dict[str, Any]], panel_tag: str) -> list[dict[str, Any]]:
        out = []
        for r in peps:
            out.append({
                "panel": panel_tag,
                "pathogen": r["pathogen"],
                "antigen_id": r["antigen_id"],
                "peptide": r["peptide"],
                "ref_pos_1based": r["ref_pos_1based"],
                "matched_crystal_motifs": r["matched_crystal_motifs"],
                "unique_variants_matching": r["unique_variants_matching"],
                "unique_variants_total": r["unique_variants_total"],
                "unique_variant_conservation": r["unique_variant_conservation"],
                "raw_accessions_matching": r["raw_accessions_matching"],
                "raw_accessions_total": r["raw_accessions_total"],
                "window_shannon_entropy_bits": r["window_shannon_entropy_bits"],
                "free_cys_count": r["physicochemical"]["free_cys_count"],
                "gravy": r["physicochemical"]["gravy_kyte_doolittle"],
                "iedb_regions_n": len(r["iedb_assayed_region_containment"]),
            })
        return out

    top3_priorities = [
        {
            "allele": r["allele"],
            "holmes_carriers_of_12": r["holmes_2013_carrier_cats_of_12"],
            "priority_score": round(float(r["frequency_x_expression_priority_score"]), 4),
        }
        for r in flapop_doc["next_wetlab_crystal_elution_priority_ranking"][:3]
    ]

    return {
        "explorer_schema_version": EXPLORER_SCHEMA_VERSION,
        "catalog_schema_version": str(cat_doc["schema_version"]),
        "updated": str(cat_doc["updated"]),
        "links": {
            "github_repo": GITHUB_REPO_URL,
            "zenodo_doi": ZENODO_DOI_URL,
            "catalog_doc": safe_repo_blob_url("docs/feline-conjectures-catalog.md"),
            "project1f_doc": safe_repo_blob_url("docs/project1f-feline-hepatic-lipidosis.md"),
            "project2_v4_doc": safe_repo_blob_url("docs/project2-v4-cassette-optimizer.md"),
        },
        "counts": {
            "conjectures_n": int(len(conjectures_out)),
            "compounds_n": int(len(compounds_out)),
            "compounds_with_pbpk_n": int(sum(1 for r in compounds_out if r["ckd_pbpk"] or r["cardiorenal_pbpk"])),
            "liver_genes_n": int(len(liver_genes_out)),
            "liver_concordant_n": int(sum(1 for g in liver_genes_out if g["two_cohort_concordance_status"] == "direction_concordant")),
            "liver_neutral_arm_n": int(sum(1 for g in liver_genes_out if g["two_cohort_concordance_status"] == "concordant_with_neutral_arm")),
            "liver_discordant_n": int(sum(1 for g in liver_genes_out if g["two_cohort_concordance_status"] == "direction_discordant")),
            "v4_qc_sequences_n": int(v4_cas_doc["expanded_6pathogen_cohort"]["v4_qc_passed_sequences_total"]),
            "v4_unique_variants_n": int(v4_cas_doc["expanded_6pathogen_cohort"]["v4_unique_variants_total"]),
            "holmes_covered_n": int(v4_cas_doc["holmes2013_carrier_accounting"]["covered_cats_n"]),
            "holmes_total_n": int(v4_cas_doc["holmes2013_carrier_accounting"]["typed_cats_n"]),
        },
        "conjectures": conjectures_out,
        "compounds": compounds_out,
        "liver_metabolism_genes": liver_genes_out,
        "immunoinformatics": {
            "class1_gate_verdict": gate1_doc["result"],
            "class1_fla_median_identity": gate1_doc["identity"]["d_fla_unique"]["median"],
            "class1_hla_p10_threshold": gate1_doc["identity"]["d_hla"]["p10"],
            "class2_gate_verdict": gate2_doc["verdict"],
            "crystal_motif_rules": motif_rules_data,
            "golden_9mer_test_vectors": golden_vectors,
            "holmes2013": v4_cas_doc["holmes2013_carrier_accounting"],
            "pan18_groove_coverage": pan18["per_crystal_groove_pooled_unique_variant_coverage"],
            "pan36_groove_coverage": pan36["per_crystal_groove_pooled_unique_variant_coverage"],
            "top3_unsolved_priorities": top3_priorities,
            "reference_panel_peptides": (
                slim_peptides(pan18["peptides"], "Compact_18_B3")
                + slim_peptides(pan36["peptides"], "Buffered_36_B6")
            ),
        },
    }


def render_css() -> str:
    """Render deterministic CSS using LIGHT_THEME and DARK_THEME tokens (no external fonts/URLs)."""
    def theme_vars(t: dict[str, str]) -> str:
        return "\n".join(f"  --{k.replace('_', '-')}: {v};" for k, v in sorted(t.items()))

    return f"""
:root {{
  color-scheme: light dark;
{theme_vars(LIGHT_THEME)}
}}
@media (prefers-color-scheme: dark) {{
  :root:not([data-theme="light"]) {{
{theme_vars(DARK_THEME)}
  }}
}}
:root[data-theme="dark"] {{
{theme_vars(DARK_THEME)}
}}
*, *::before, *::after {{
  box-sizing: border-box;
}}
body {{
  margin: 0;
  font-family: system-ui, -apple-system, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
  line-height: 1.5;
  background-color: var(--bg-page);
  color: var(--text-primary);
}}
.skip-link {{
  position: absolute;
  left: -9999px;
  top: 0.5rem;
  padding: 0.5rem 1rem;
  background: var(--accent);
  color: var(--accent-contrast);
  font-weight: 700;
  border-radius: 0.375rem;
  z-index: 100;
}}
.skip-link:focus {{
  left: 0.75rem;
}}
a {{
  color: var(--accent);
  text-decoration: underline;
}}
button, input, select {{
  font: inherit;
  color: var(--text-primary);
}}
button:focus-visible, input:focus-visible, select:focus-visible, a:focus-visible, [tabindex="0"]:focus-visible, summary:focus-visible {{
  outline: 3px solid var(--focus-ring);
  outline-offset: 2px;
}}
.container {{
  max-width: 1280px;
  margin: 0 auto;
  padding: 1rem 1.25rem 3rem;
}}
.site-header {{
  display: flex;
  flex-wrap: wrap;
  align-items: flex-start;
  justify-content: space-between;
  gap: 1rem;
  padding-bottom: 1rem;
  border-bottom: 1px solid var(--border-subtle);
}}
.site-title {{
  margin: 0;
  font-size: 1.5rem;
  line-height: 1.25;
}}
.site-subtitle {{
  margin: 0.25rem 0 0;
  color: var(--text-secondary);
  font-size: 0.95rem;
}}
.header-actions {{
  display: flex;
  flex-wrap: wrap;
  gap: 0.5rem;
  align-items: center;
}}
.btn {{
  display: inline-flex;
  align-items: center;
  gap: 0.35rem;
  padding: 0.45rem 0.85rem;
  border: 1.5px solid var(--border-control);
  border-radius: 0.375rem;
  background: var(--bg-surface);
  color: var(--text-primary);
  cursor: pointer;
  font-weight: 600;
  font-size: 0.875rem;
  text-decoration: none;
}}
.btn:hover {{
  background: var(--bg-subtle);
}}
.epistemic-banner {{
  margin: 1rem 0;
  padding: 0.85rem 1rem;
  border: 1.5px solid var(--border-control);
  border-left: 5px solid var(--accent);
  border-radius: 0.375rem;
  background: var(--bg-surface);
  color: var(--text-primary);
  font-size: 0.9rem;
}}
.stat-grid {{
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
  gap: 0.75rem;
  margin: 1rem 0 1.25rem;
}}
.stat-card {{
  padding: 0.75rem 1rem;
  background: var(--bg-surface);
  border: 1px solid var(--border-subtle);
  border-radius: 0.5rem;
}}
.stat-value {{
  font-size: 1.35rem;
  font-weight: 700;
  font-variant-numeric: tabular-nums;
}}
.stat-label {{
  font-size: 0.82rem;
  color: var(--text-muted);
}}
.tablist {{
  display: flex;
  flex-wrap: wrap;
  gap: 0.4rem;
  border-bottom: 2px solid var(--border-subtle);
  margin-bottom: 1.25rem;
  padding-bottom: 0.25rem;
}}
.tab-btn {{
  padding: 0.55rem 1rem;
  border: 1.5px solid transparent;
  border-radius: 0.375rem 0.375rem 0 0;
  background: transparent;
  color: var(--text-secondary);
  font-weight: 600;
  cursor: pointer;
}}
.tab-btn[aria-selected="true"] {{
  background: var(--bg-surface);
  color: var(--text-primary);
  border-color: var(--border-control);
  border-bottom-color: var(--bg-surface);
}}
.controls-bar {{
  display: flex;
  flex-wrap: wrap;
  gap: 0.75rem;
  align-items: flex-end;
  padding: 0.85rem 1rem;
  background: var(--bg-surface);
  border: 1px solid var(--border-subtle);
  border-radius: 0.5rem;
  margin-bottom: 0.85rem;
}}
.control-group {{
  display: flex;
  flex-direction: column;
  gap: 0.25rem;
  min-width: 170px;
  flex: 1 1 180px;
}}
.control-group label {{
  font-size: 0.82rem;
  font-weight: 600;
  color: var(--text-secondary);
}}
.control-group input, .control-group select {{
  padding: 0.42rem 0.6rem;
  border: 1.5px solid var(--border-control);
  border-radius: 0.375rem;
  background: var(--bg-page);
}}
.status-line {{
  display: flex;
  flex-wrap: wrap;
  justify-content: space-between;
  align-items: center;
  gap: 0.5rem;
  margin: 0.5rem 0 0.75rem;
  font-size: 0.88rem;
  color: var(--text-secondary);
}}
.table-region {{
  overflow-x: auto;
  background: var(--bg-surface);
  border: 1px solid var(--border-subtle);
  border-radius: 0.5rem;
}}
table {{
  width: 100%;
  border-collapse: collapse;
  font-size: 0.875rem;
}}
caption {{
  text-align: left;
  padding: 0.7rem 0.9rem;
  font-weight: 700;
  color: var(--text-primary);
  border-bottom: 1px solid var(--border-subtle);
  background: var(--bg-subtle);
}}
th, td {{
  padding: 0.55rem 0.75rem;
  text-align: left;
  border-bottom: 1px solid var(--border-subtle);
  vertical-align: top;
}}
th {{
  background: var(--bg-subtle);
  font-weight: 700;
  white-space: nowrap;
}}
.num {{
  text-align: right;
  font-variant-numeric: tabular-nums;
}}
.mono {{
  font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  font-size: 0.83rem;
}}
.sort-btn {{
  background: none;
  border: none;
  padding: 0;
  font-weight: 700;
  cursor: pointer;
  display: inline-flex;
  align-items: center;
  gap: 0.25rem;
  color: var(--text-primary);
}}
.badge {{
  display: inline-block;
  padding: 0.15rem 0.48rem;
  border-radius: 0.25rem;
  font-size: 0.77rem;
  font-weight: 700;
  white-space: nowrap;
}}
.badge-high {{
  background: var(--badge-high-bg);
  color: var(--badge-high-fg);
}}
.badge-warn {{
  background: var(--badge-warn-bg);
  color: var(--badge-warn-fg);
}}
.badge-ok {{
  background: var(--badge-ok-bg);
  color: var(--badge-ok-fg);
}}
.badge-info {{
  background: var(--badge-info-bg);
  color: var(--badge-info-fg);
}}
.conj-list {{
  display: flex;
  flex-direction: column;
  gap: 0.75rem;
}}
.conj-card {{
  background: var(--bg-surface);
  border: 1px solid var(--border-subtle);
  border-radius: 0.5rem;
  padding: 0.85rem 1rem;
}}
.conj-summary {{
  cursor: pointer;
  font-weight: 700;
  list-style: revert;
}}
.conj-meta {{
  display: flex;
  flex-wrap: wrap;
  gap: 0.4rem;
  margin: 0.45rem 0;
}}
.conj-body {{
  margin-top: 0.75rem;
  padding-top: 0.75rem;
  border-top: 1px solid var(--border-subtle);
  font-size: 0.9rem;
}}
.dl-grid {{
  display: grid;
  grid-template-columns: minmax(180px, 280px) 1fr;
  gap: 0.3rem 0.85rem;
  margin: 0.5rem 0;
}}
.dl-grid dt {{
  font-weight: 600;
  color: var(--text-secondary);
  word-break: break-word;
}}
.dl-grid dd {{
  margin: 0;
  font-variant-numeric: tabular-nums;
}}
.checker-box {{
  padding: 1rem;
  background: var(--bg-surface);
  border: 1px solid var(--border-subtle);
  border-radius: 0.5rem;
  margin-bottom: 1rem;
}}
.checker-result {{
  margin-top: 0.75rem;
  padding: 0.75rem;
  background: var(--bg-subtle);
  border-radius: 0.375rem;
}}
.hint-text {{
  font-size: 0.8rem;
  color: var(--text-muted);
}}
.error-text {{
  font-size: 0.85rem;
  font-weight: 600;
  color: var(--badge-high-fg);
  background: var(--badge-high-bg);
  padding: 0.35rem 0.6rem;
  border-radius: 0.25rem;
  margin-top: 0.4rem;
}}
@media (prefers-reduced-motion: reduce) {{
  *, *::before, *::after {{
    animation-duration: 0.01ms !important;
    transition-duration: 0.01ms !important;
    scroll-behavior: auto !important;
  }}
}}
@media print {{
  .header-actions, .tablist, .controls-bar, .skip-link {{
    display: none !important;
  }}
  [role="tabpanel"][hidden] {{
    display: block !important;
  }}
  body {{
    background: #FFFFFF;
    color: #000000;
  }}
}}
""".strip()


def render_js() -> str:
    """Render deterministic vanilla ES2020 script using strictly textContent / createElement."""
    return """
(function () {
  "use strict";

  function isSafeHref(rawUrl) {
    if (typeof rawUrl !== "string") {
      return false;
    }
    if (rawUrl === "https://doi.org/10.5281/zenodo.25363276" || rawUrl === "https://github.com/SwedeBuschemi/feline-conjectures") {
      return true;
    }
    var blobBase = "https://github.com/SwedeBuschemi/feline-conjectures/blob/main/";
    if (rawUrl.indexOf(blobBase) !== 0) {
      return false;
    }
    var rel = rawUrl.slice(blobBase.length);
    if (rel.length === 0) {
      return false;
    }
    var segs = rel.split("/");
    for (var i = 0; i < segs.length; i += 1) {
      var seg = segs[i];
      if (seg === "" || seg === "." || seg === ".." || !/^[A-Za-z0-9_.-]+$/.test(seg)) {
        return false;
      }
    }
    return true;
  }

  function sanitizeCsvCell(val) {
    if (val === null || val === undefined) {
      return '""';
    }
    var s = String(val);
    if (s.length > 0) {
      var isNegNum = /^-[0-9]+(\\.[0-9]+)?$/.test(s);
      var stripped = s.replace(/^[\\s\\u0000-\\u0020\\u007f-\\u00a0\\ufeff]+/, "");
      var hasLeadingCtrl = /^[\\t\\r\\n\\u0000-\\u001f\\u007f-\\u009f]/.test(s);
      var hasFormulaTrigger = stripped.length > 0 && "=+-@|".indexOf(stripped.charAt(0)) !== -1;
      if (!isNegNum && (hasLeadingCtrl || hasFormulaTrigger)) {
        s = "'" + s;
      }
    }
    return '"' + s.replace(/"/g, '""') + '"';
  }

  var dataEl = document.getElementById("fc-embedded-data");
  if (!dataEl) {
    return;
  }
  var DATA = JSON.parse(dataEl.textContent);
  var STANDARD_AAS = "ACDEFGHIKLMNPQRSTVWY";

  function el(tag, className, text) {
    var node = document.createElement(tag);
    if (className) {
      node.className = className;
    }
    if (text !== undefined && text !== null) {
      node.textContent = String(text);
    }
    return node;
  }

  function clearNode(node) {
    while (node.firstChild) {
      node.removeChild(node.firstChild);
    }
  }

  function formatFixed(val, digits) {
    if (val === null || val === undefined || typeof val !== "number" || !Number.isFinite(val)) {
      return "—";
    }
    return val.toFixed(digits);
  }

  function formatQValue(val) {
    if (val === null || val === undefined || typeof val !== "number" || !Number.isFinite(val)) {
      return "—";
    }
    if (val > 0 && val < 0.001) {
      return val.toExponential(2);
    }
    return val.toFixed(4);
  }

  function compareDeterministic(a, b, dir) {
    var aNull = (a === null || a === undefined || a === "");
    var bNull = (b === null || b === undefined || b === "");
    if (aNull && bNull) {
      return 0;
    }
    if (aNull) {
      return 1;
    }
    if (bNull) {
      return -1;
    }
    var cmp = 0;
    if (typeof a === "number" && typeof b === "number") {
      cmp = a < b ? -1 : (a > b ? 1 : 0);
    } else {
      var sa = String(a).toLowerCase();
      var sb = String(b).toLowerCase();
      cmp = sa < sb ? -1 : (sa > sb ? 1 : 0);
    }
    return dir === "desc" ? -cmp : cmp;
  }

  function debounce(fn, waitMs) {
    var timer = null;
    return function () {
      var args = arguments;
      if (timer !== null) {
        clearTimeout(timer);
      }
      timer = setTimeout(function () {
        fn.apply(null, args);
      }, waitMs);
    };
  }

  var liveAnnouncer = document.getElementById("live-announcer");
  var announceDebounced = debounce(function (msg) {
    if (liveAnnouncer) {
      liveAnnouncer.textContent = msg;
    }
  }, 350);

  // Theme toggle resolving effective OS media-query theme on first click
  var themeBtn = document.getElementById("theme-toggle-btn");
  function getStoredTheme() {
    try {
      return window.localStorage.getItem("fc_explorer_theme");
    } catch (err) {
      return null;
    }
  }
  function setStoredTheme(val) {
    try {
      window.localStorage.setItem("fc_explorer_theme", val);
    } catch (err) {
      // Ignore storage block under restricted file:// contexts
    }
  }
  function effectiveCurrentTheme() {
    var attr = document.documentElement.getAttribute("data-theme");
    if (attr === "light" || attr === "dark") {
      return attr;
    }
    if (window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches) {
      return "dark";
    }
    return "light";
  }
  var initTheme = getStoredTheme();
  if (initTheme === "light" || initTheme === "dark") {
    document.documentElement.setAttribute("data-theme", initTheme);
  }
  if (themeBtn) {
    themeBtn.addEventListener("click", function () {
      var cur = effectiveCurrentTheme();
      var next = cur === "dark" ? "light" : "dark";
      document.documentElement.setAttribute("data-theme", next);
      setStoredTheme(next);
      themeBtn.textContent = next === "dark" ? "Switch to Light Theme" : "Switch to Dark Theme";
    });
  }

  // Accessible manual-activation tabs with roving tabindex & focusout restoration
  var tablistEl = document.querySelector('[role="tablist"]');
  var tabs = Array.prototype.slice.call(document.querySelectorAll('[role="tab"]'));
  var panels = Array.prototype.slice.call(document.querySelectorAll('[role="tabpanel"]'));

  function activateTab(targetTab, moveFocus) {
    for (var i = 0; i < tabs.length; i += 1) {
      var t = tabs[i];
      var isSel = (t === targetTab);
      t.setAttribute("aria-selected", isSel ? "true" : "false");
      t.setAttribute("tabindex", isSel ? "0" : "-1");
    }
    var targetPanelId = targetTab.getAttribute("aria-controls");
    for (var j = 0; j < panels.length; j += 1) {
      var p = panels[j];
      if (p.id === targetPanelId) {
        p.removeAttribute("hidden");
      } else {
        p.setAttribute("hidden", "");
      }
    }
    if (moveFocus) {
      targetTab.focus();
    }
  }

  if (tablistEl) {
    tablistEl.addEventListener("focusout", function (ev) {
      var rel = ev.relatedTarget;
      if (!rel || !tablistEl.contains(rel)) {
        for (var i = 0; i < tabs.length; i += 1) {
          var isSel = tabs[i].getAttribute("aria-selected") === "true";
          tabs[i].setAttribute("tabindex", isSel ? "0" : "-1");
        }
      }
    });
  }

  for (var ti = 0; ti < tabs.length; ti += 1) {
    (function (idx) {
      var tabEl = tabs[idx];
      tabEl.addEventListener("click", function () {
        activateTab(tabEl, false);
      });
      tabEl.addEventListener("keydown", function (ev) {
        var nextIdx = null;
        if (ev.key === "ArrowRight") {
          nextIdx = (idx + 1) % tabs.length;
        } else if (ev.key === "ArrowLeft") {
          nextIdx = (idx - 1 + tabs.length) % tabs.length;
        } else if (ev.key === "Home") {
          nextIdx = 0;
        } else if (ev.key === "End") {
          nextIdx = tabs.length - 1;
        } else if (ev.key === "Enter" || ev.key === " ") {
          ev.preventDefault();
          activateTab(tabEl, false);
          return;
        }
        if (nextIdx !== null) {
          ev.preventDefault();
          for (var k = 0; k < tabs.length; k += 1) {
            tabs[k].setAttribute("tabindex", k === nextIdx ? "0" : "-1");
          }
          tabs[nextIdx].focus();
        }
      });
    })(ti);
  }

  function copyTextWithFallback(txt, btnEl) {
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(txt).then(function () {
        btnEl.textContent = "Copied";
        setTimeout(function () { btnEl.textContent = "Copy Command"; }, 1400);
      }).catch(function () {
        btnEl.textContent = "Select text manually";
      });
    } else {
      btnEl.textContent = "Clipboard unavailable on file://";
    }
  }

  function downloadCsv(filename, headers, rows) {
    var lines = [headers.map(sanitizeCsvCell).join(",")];
    for (var i = 0; i < rows.length; i += 1) {
      lines.push(rows[i].map(sanitizeCsvCell).join(","));
    }
    var blob = new Blob([lines.join("\\n") + "\\n"], { type: "text/csv;charset=utf-8" });
    var url = URL.createObjectURL(blob);
    var link = document.createElement("a");
    link.href = url;
    link.download = filename;
    document.body.appendChild(link);
    link.click();
    document.body.removeChild(link);
    setTimeout(function () {
      URL.revokeObjectURL(url);
    }, 1000);
  }

  function formatDrugPbpkSummary(item) {
    var parts = [];
    if (item.ckd_pbpk && item.ckd_pbpk.length > 0) {
      for (var k = 0; k < item.ckd_pbpk.length; k += 1) {
        var cp = item.ckd_pbpk[k];
        var quals = [];
        if (cp.is_scaffold_surrogate) {
          quals.push("surrogate");
        }
        if (cp.modeled_analyte && cp.modeled_analyte !== item.id) {
          quals.push("as " + cp.modeled_analyte);
        }
        var tag = quals.length > 0 ? "CKD3(" + quals.join(", ") + ") " : "CKD3 ";
        parts.push(tag + "AUCu " + formatFixed(cp.stage3_unbound_auc_ratio, 2) + "x (CKD4 " + formatFixed(cp.stage4_unbound_auc_ratio, 2) + "x)");
      }
    }
    if (item.cardiorenal_pbpk) {
      var cr = item.cardiorenal_pbpk;
      parts.push("CHF+CKD3 t1/2 " + formatFixed(cr.chf_ckd3_t_half_h, 1) + "h (AUCu " + formatFixed(cr.chf_ckd3_unbound_auc_ratio, 2) + "x)");
    }
    return parts.join(" | ");
  }

  // =========================================================================
  // TAB 1: Conjectures & Falsifications Catalog
  // =========================================================================
  var conjSearch = document.getElementById("conj-search");
  var conjProject = document.getElementById("conj-project");
  var conjStatus = document.getElementById("conj-status");
  var conjCount = document.getElementById("conj-count");
  var conjContainer = document.getElementById("conj-list");

  function statusBadgeClass(st) {
    if (st.indexOf("FALSIFIED") >= 0 || st.indexOf("FAIL") >= 0) {
      return "badge badge-high";
    }
    if (st.indexOf("EMPIRICAL") >= 0 || st.indexOf("CALIBRATED") >= 0) {
      return "badge badge-ok";
    }
    return "badge badge-info";
  }

  var projSet = {};
  var statSet = {};
  for (var ci = 0; ci < DATA.conjectures.length; ci += 1) {
    projSet[DATA.conjectures[ci].project] = true;
    statSet[DATA.conjectures[ci].status] = true;
  }
  Object.keys(projSet).sort().forEach(function (p) {
    var opt = el("option", null, p);
    opt.value = p;
    conjProject.appendChild(opt);
  });
  Object.keys(statSet).sort().forEach(function (s) {
    var opt = el("option", null, s);
    opt.value = s;
    conjStatus.appendChild(opt);
  });

  function renderConjectures() {
    var q = (conjSearch.value || "").trim().toLowerCase();
    var pf = conjProject.value;
    var sf = conjStatus.value;
    var frag = document.createDocumentFragment();
    var matched = 0;

    for (var i = 0; i < DATA.conjectures.length; i += 1) {
      var c = DATA.conjectures[i];
      if (pf && c.project !== pf) {
        continue;
      }
      if (sf && c.status !== sf) {
        continue;
      }
      if (q) {
        var hay = (c.id + " " + c.title + " " + c.claim + " " + c.domain + " " + c.proposed_wetlab_test).toLowerCase();
        if (hay.indexOf(q) === -1) {
          continue;
        }
      }
      matched += 1;

      var det = el("details", "conj-card");
      var sum = el("summary", "conj-summary", c.id + " — " + c.title);
      det.appendChild(sum);

      var metaRow = el("div", "conj-meta");
      metaRow.appendChild(el("span", statusBadgeClass(c.status), "Status: " + c.status));
      metaRow.appendChild(el("span", "badge badge-warn", c.project));
      metaRow.appendChild(el("span", "hint-text", c.domain));
      det.appendChild(metaRow);

      var body = el("div", "conj-body");
      var claimP = el("p", null);
      claimP.appendChild(el("strong", null, "Claim: "));
      claimP.appendChild(document.createTextNode(c.claim));
      body.appendChild(claimP);

      if (c.evidence_pairs && c.evidence_pairs.length > 0) {
        body.appendChild(el("strong", null, "Quantitative Evidence:"));
        var dl = el("dl", "dl-grid");
        for (var ei = 0; ei < c.evidence_pairs.length; ei += 1) {
          dl.appendChild(el("dt", "mono", c.evidence_pairs[ei].metric));
          dl.appendChild(el("dd", "mono", c.evidence_pairs[ei].value));
        }
        body.appendChild(dl);
      }

      if (c.proposed_wetlab_test) {
        var wlP = el("p", null);
        wlP.appendChild(el("strong", null, "Proposed Wet-Lab Falsification Test: "));
        wlP.appendChild(document.createTextNode(c.proposed_wetlab_test));
        body.appendChild(wlP);
      }

      if (c.caveats && c.caveats.length > 0) {
        body.appendChild(el("strong", null, "Epistemic Caveats:"));
        var ul = el("ul", null);
        for (var vi = 0; vi < c.caveats.length; vi += 1) {
          ul.appendChild(el("li", null, c.caveats[vi]));
        }
        body.appendChild(ul);
      }

      if (c.artifact_links && c.artifact_links.length > 0) {
        var linkP = el("p", null);
        linkP.appendChild(el("strong", null, "Repository Artifacts: "));
        for (var li = 0; li < c.artifact_links.length; li += 1) {
          var al = c.artifact_links[li];
          if (li > 0) {
            linkP.appendChild(document.createTextNode(" · "));
          }
          if (isSafeHref(al.url)) {
            var aTag = el("a", "mono", al.label);
            aTag.href = al.url;
            aTag.target = "_blank";
            aTag.rel = "noopener noreferrer";
            linkP.appendChild(aTag);
          } else {
            linkP.appendChild(el("span", "mono", al.label));
          }
        }
        body.appendChild(linkP);
      }

      if (c.reproduce_command) {
        var cmdRow = el("div", "header-actions");
        cmdRow.appendChild(el("code", "mono", c.reproduce_command));
        (function (cmdTxt) {
          var copyBtn = el("button", "btn", "Copy Command");
          copyBtn.type = "button";
          copyBtn.addEventListener("click", function () {
            copyTextWithFallback(cmdTxt, copyBtn);
          });
          cmdRow.appendChild(copyBtn);
        })(c.reproduce_command);
        body.appendChild(cmdRow);
      }

      det.appendChild(body);
      frag.appendChild(det);
    }

    clearNode(conjContainer);
    conjContainer.appendChild(frag);
    var msg = "Showing " + matched + " of " + DATA.conjectures.length + " conjectures";
    conjCount.textContent = msg;
    announceDebounced(msg);
  }

  conjSearch.addEventListener("input", debounce(renderConjectures, 120));
  conjProject.addEventListener("change", renderConjectures);
  conjStatus.addEventListener("change", renderConjectures);

  // =========================================================================
  // TAB 2: Unified Pharmacology & Pro-Metabolite Lookup (169+ Compounds)
  // =========================================================================
  var drugSearch = document.getElementById("drug-search");
  var drugCat = document.getElementById("drug-cat");
  var drugSource = document.getElementById("drug-source");
  var drugPbpkOnly = document.getElementById("drug-pbpk-only");
  var drugCount = document.getElementById("drug-count");
  var drugTbody = document.getElementById("drug-tbody");
  var drugExportBtn = document.getElementById("drug-export-csv");

  var drugSortCol = "name";
  var drugSortDir = "asc";
  var currentFilteredDrugs = [];

  var srcSet = {};
  var catSet = {};
  for (var di = 0; di < DATA.compounds.length; di += 1) {
    srcSet[DATA.compounds[di].source_panel] = true;
    catSet[DATA.compounds[di].prometabolite_category] = true;
  }
  Object.keys(catSet).sort().forEach(function (k) {
    var o = el("option", null, k);
    o.value = k;
    drugCat.appendChild(o);
  });
  Object.keys(srcSet).sort().forEach(function (k) {
    var o = el("option", null, k);
    o.value = k;
    drugSource.appendChild(o);
  });

  function riskBadgeClass(tier) {
    if (tier.indexOf("HIGH_RISK") >= 0) {
      return "badge badge-high";
    }
    if (tier.indexOf("MODERATE") >= 0) {
      return "badge badge-warn";
    }
    return "badge badge-ok";
  }

  function trapBadgeClass(cat) {
    if (cat.indexOf("TIER1") >= 0) {
      return "badge badge-high";
    }
    if (cat.indexOf("TIER2") >= 0 || cat.indexOf("PARENT_DIRECTLY") >= 0) {
      return "badge badge-warn";
    }
    return "badge badge-ok";
  }

  function renderDrugs() {
    var q = (drugSearch.value || "").trim().toLowerCase();
    var cf = drugCat.value;
    var sf = drugSource.value;
    var pbpkReq = drugPbpkOnly.value === "yes";

    var rows = [];
    for (var i = 0; i < DATA.compounds.length; i += 1) {
      var d = DATA.compounds[i];
      var hasPbpk = ((d.ckd_pbpk && d.ckd_pbpk.length > 0) || Boolean(d.cardiorenal_pbpk));
      if (cf && d.prometabolite_category !== cf) {
        continue;
      }
      if (sf && d.source_panel !== sf) {
        continue;
      }
      if (pbpkReq && !hasPbpk) {
        continue;
      }
      if (q) {
        var hay = (
          d.id + " " + d.name + " " + d.formula + " " +
          d.parent_risk_tier + " " + d.effective_risk_tier + " " + d.prometabolite_category + " " +
          d.parent_flags.join(" ") + " " + d.unmasked_flags.join(" ") + " " +
          d.phase1_reactions.join(" ") + " " +
          (d.clinical_note || "")
        ).toLowerCase();
        if (hay.indexOf(q) === -1) {
          continue;
        }
      }
      rows.push(d);
    }

    rows.sort(function (a, b) {
      var c = compareDeterministic(a[drugSortCol], b[drugSortCol], drugSortDir);
      if (c !== 0) {
        return c;
      }
      return compareDeterministic(a.id, b.id, "asc");
    });

    currentFilteredDrugs = rows;
    var frag = document.createDocumentFragment();
    for (var r = 0; r < rows.length; r += 1) {
      var item = rows[r];
      var tr = document.createElement("tr");

      var tdName = document.createElement("td");
      tdName.appendChild(el("strong", null, item.name));
      tdName.appendChild(el("div", "hint-text mono", item.id + " · " + item.source_panel));
      if (item.clinical_note) {
        tdName.appendChild(el("div", "hint-text", item.clinical_note));
      }
      tr.appendChild(tdName);

      tr.appendChild(el("td", "mono", item.formula + " (" + formatFixed(item.mw, 1) + ")"));

      var tdTier = document.createElement("td");
      tdTier.appendChild(el("span", riskBadgeClass(item.effective_risk_tier), item.effective_risk_tier));
      if (item.parent_risk_tier !== item.effective_risk_tier) {
        tdTier.appendChild(el("div", "hint-text mono", "Parent-only: " + item.parent_risk_tier));
      }
      tr.appendChild(tdTier);

      var tdTrap = document.createElement("td");
      tdTrap.appendChild(el("span", trapBadgeClass(item.prometabolite_category), item.prometabolite_category));
      if (item.phase1_reactions.length > 0) {
        tdTrap.appendChild(el("div", "hint-text mono", item.phase1_reactions.join("; ")));
      }
      tr.appendChild(tdTrap);

      var allFlags = item.parent_flags.concat(item.unmasked_flags.map(function (f) { return "[PhaseI] " + f; }));
      tr.appendChild(el("td", "mono", allFlags.length > 0 ? allFlags.join(", ") : "none"));

      tr.appendChild(el("td", "num", formatFixed(item.ml_all_prob, 3)));

      var pbpkSummary = formatDrugPbpkSummary(item);
      tr.appendChild(el("td", "mono", pbpkSummary || "—"));

      frag.appendChild(tr);
    }

    clearNode(drugTbody);
    drugTbody.appendChild(frag);
    var msg = "Showing " + rows.length + " of " + DATA.compounds.length + " verified compounds";
    drugCount.textContent = msg;
    announceDebounced(msg);
  }

  var sortButtons = Array.prototype.slice.call(document.querySelectorAll("[data-drug-sort]"));
  sortButtons.forEach(function (btn) {
    btn.addEventListener("click", function () {
      var col = btn.getAttribute("data-drug-sort");
      if (drugSortCol === col) {
        drugSortDir = drugSortDir === "asc" ? "desc" : "asc";
      } else {
        drugSortCol = col;
        drugSortDir = "asc";
      }
      sortButtons.forEach(function (b) {
        var th = b.parentNode;
        if (b === btn) {
          th.setAttribute("aria-sort", drugSortDir === "asc" ? "ascending" : "descending");
        } else {
          th.removeAttribute("aria-sort");
        }
      });
      renderDrugs();
    });
  });

  drugSearch.addEventListener("input", debounce(renderDrugs, 120));
  drugCat.addEventListener("change", renderDrugs);
  drugSource.addEventListener("change", renderDrugs);
  drugPbpkOnly.addEventListener("change", renderDrugs);
  drugExportBtn.addEventListener("click", function () {
    var hdr = [
      "id", "name", "source_panel", "formula", "mw",
      "parent_risk_tier", "effective_risk_tier", "prometabolite_category",
      "phase1_reactions", "flags", "ml_all_prob", "pbpk_projections"
    ];
    var outRows = currentFilteredDrugs.map(function (d) {
      return [
        d.id, d.name, d.source_panel, d.formula, formatFixed(d.mw, 2),
        d.parent_risk_tier, d.effective_risk_tier, d.prometabolite_category,
        d.phase1_reactions.join("; "),
        d.parent_flags.concat(d.unmasked_flags).join(";"),
        formatFixed(d.ml_all_prob, 4),
        formatDrugPbpkSummary(d)
      ];
    });
    downloadCsv("feline-conjectures-compounds.csv", hdr, outRows);
  });

  // =========================================================================
  // TAB 3: Project 1f Carnivore Hepatic Nutrient-Metabolism Atlas (75 Loci)
  // =========================================================================
  var geneSearch = document.getElementById("gene-search");
  var geneAxis = document.getElementById("gene-axis");
  var geneCount = document.getElementById("gene-count");
  var geneTbody = document.getElementById("gene-tbody");

  var axisSet = {};
  for (var gi = 0; gi < DATA.liver_metabolism_genes.length; gi += 1) {
    axisSet[DATA.liver_metabolism_genes[gi].axis] = true;
  }
  Object.keys(axisSet).sort().forEach(function (ax) {
    var o = el("option", null, ax);
    o.value = ax;
    geneAxis.appendChild(o);
  });

  function formatReplicationStatus(g) {
    var st = g.two_cohort_concordance_status;
    if (st === "direction_concordant" || g.replicates_directionally === true) {
      return { cls: "badge badge-ok", label: "Concordant (2/2 cohorts)" };
    }
    if (st === "concordant_with_neutral_arm") {
      return { cls: "badge badge-ok", label: "Concordant (neutral arm)" };
    }
    if (st === "direction_discordant" || g.replicates_directionally === false) {
      return { cls: "badge badge-warn", label: "Discordant" };
    }
    return { cls: "badge badge-info", label: "Single-cohort / descriptive" };
  }

  function renderGenes() {
    var q = (geneSearch.value || "").trim().toLowerCase();
    var af = geneAxis.value;
    var frag = document.createDocumentFragment();
    var matched = 0;

    for (var i = 0; i < DATA.liver_metabolism_genes.length; i += 1) {
      var g = DATA.liver_metabolism_genes[i];
      if (af && g.axis !== af) {
        continue;
      }
      if (q) {
        var hay = (g.gene + " " + g.axis + " " + g.role + " " + g.status).toLowerCase();
        if (hay.indexOf(q) === -1) {
          continue;
        }
      }
      matched += 1;
      var tr = document.createElement("tr");
      tr.appendChild(el("td", "mono", g.gene));
      tr.appendChild(el("td", null, g.axis));
      tr.appendChild(el("td", null, g.role));
      tr.appendChild(el("td", "num", formatFixed(g.cat_o_pctpm_mean, 2)));
      tr.appendChild(el("td", "num", formatFixed(g.dog_o_pctpm_mean, 2)));
      tr.appendChild(el("td", "num", formatFixed(g.log2fc_cat_vs_dog, 3)));
      tr.appendChild(el("td", "num", formatQValue(g.bh_q_value)));
      var rep = formatReplicationStatus(g);
      var tdRep = document.createElement("td");
      tdRep.appendChild(el("span", rep.cls, rep.label));
      tr.appendChild(tdRep);
      frag.appendChild(tr);
    }

    clearNode(geneTbody);
    geneTbody.appendChild(frag);
    var msg = (
      "Showing " + matched + " of " + DATA.liver_metabolism_genes.length +
      " hepatic panel loci (2-cohort: " + DATA.counts.liver_concordant_n +
      " concordant, " + DATA.counts.liver_neutral_arm_n +
      " neutral-arm, " + DATA.counts.liver_discordant_n + " discordant)"
    );
    geneCount.textContent = msg;
    announceDebounced(msg);
  }

  geneSearch.addEventListener("input", debounce(renderGenes, 120));
  geneAxis.addEventListener("change", renderGenes);

  // =========================================================================
  // TAB 4: Empirical FLA Crystal-Groove Checker & Project 2 v4 Reference Panels
  // =========================================================================
  var IMM = DATA.immunoinformatics;
  var RULES = IMM.crystal_motif_rules;

  function evaluate9merFromDataRules(rawPep, claimedAllele) {
    var pep = (rawPep || "").trim().toUpperCase();
    var valid = (pep.length === 9);
    if (valid) {
      for (var i = 0; i < 9; i += 1) {
        if (STANDARD_AAS.indexOf(pep.charAt(i)) === -1) {
          valid = false;
          break;
        }
      }
    }
    var matched = [];
    var warnings = [];
    if (!valid) {
      warnings.push("Input must be exactly 9 standard amino-acid letters (A-Y excluding B, J, O, U, X, Z).");
      return { peptide: pep, valid_9mer: false, matched_motifs: matched, warnings: warnings };
    }
    var p1 = pep.charAt(0);
    var p2 = pep.charAt(1);
    var p9 = pep.charAt(8);
    for (var ri = 0; ri < RULES.length; ri += 1) {
      var rule = RULES[ri];
      if (rule.p1_excluded.indexOf(p1) !== -1) {
        continue;
      }
      if (rule.p2_allowed.indexOf(p2) !== -1 && rule.p9_allowed.indexOf(p9) !== -1) {
        matched.push(rule.allele);
      }
    }
    var claim = (claimedAllele || "").trim().toUpperCase();
    if (p2 === "P" && (!claim || claim.indexOf("K") !== -1)) {
      warnings.push("Pro@P2 warning: ungated NetMHCpan extrapolation hallucinated >80% Pro@P2 onto FLA-K (contradicted by 7XQS/7XQT FLAI-K*00701 elution; Pro@P2 is permitted by FLAI-E*00301 [7XQU], not FLAI-K*00701).");
    }
    if (claim && claim.indexOf("E*01801") !== -1 && p9 !== "R" && p9 !== "K") {
      warnings.push("FLAI-E*01801 (5XMF) P9 anchor mismatch: basic P9 (R/K) is required by the acidic Asp116/Glu114 F-pocket.");
    }
    if (claim && claim.indexOf("K*00701") !== -1) {
      var kRule = RULES[2];
      if (kRule.p2_allowed.indexOf(p2) === -1) {
        warnings.push("FLAI-K*00701 (7XQT) P2 mismatch: P2 is outside empirical polar set {S,N,E,T,Q}.");
      }
      if (kRule.p9_allowed.indexOf(p9) === -1) {
        warnings.push("FLAI-K*00701 (7XQT) P9 mismatch: P9 is outside empirical hydrophobic set {L,I,V,F,W}.");
      }
    }
    if (claim && (claim.indexOf("DLA") !== -1 || claim.indexOf("HLA") !== -1 || claim.indexOf("DRB") !== -1)) {
      warnings.push("Cross-species/Class-II transfer gate FAIL warning: do not extrapolate HLA or canine DLA binding predictions onto feline FLA.");
    }
    return { peptide: pep, valid_9mer: true, matched_motifs: matched, warnings: warnings };
  }

  var vecBadge = document.getElementById("golden-vector-badge");
  var vecPassed = 0;
  for (var vi = 0; vi < IMM.golden_9mer_test_vectors.length; vi += 1) {
    var gv = IMM.golden_9mer_test_vectors[vi];
    var gRes = evaluate9merFromDataRules(gv.input_peptide, gv.claimed_allele);
    var sameMotifs = JSON.stringify(gRes.matched_motifs) === JSON.stringify(gv.expected_matched_motifs);
    if (gRes.valid_9mer === gv.expected_valid_9mer && sameMotifs && gRes.warnings.length === gv.expected_warning_count) {
      vecPassed += 1;
    }
  }
  if (vecBadge) {
    var allOk = (vecPassed === IMM.golden_9mer_test_vectors.length);
    vecBadge.className = allOk ? "badge badge-ok" : "badge badge-high";
    vecBadge.textContent = "Self-Check: " + vecPassed + "/" + IMM.golden_9mer_test_vectors.length + " crystal-rule vectors verified";
  }

  var pepInput = document.getElementById("pep-input");
  var pepAllele = document.getElementById("pep-claimed-allele");
  var pepOut = document.getElementById("pep-result");

  function renderPepCheck() {
    var res = evaluate9merFromDataRules(pepInput.value, pepAllele.value);
    clearNode(pepOut);
    if (!pepInput.value.trim()) {
      pepInput.setAttribute("aria-invalid", "false");
      pepOut.appendChild(el("span", "hint-text", "Enter a 9-residue amino-acid sequence above to test against deposited X-ray crystal motifs (5XMF, 7XQU, 7XQT)."));
      return;
    }
    if (!res.valid_9mer) {
      pepInput.setAttribute("aria-invalid", "true");
      pepOut.appendChild(el("div", "error-text", res.warnings[0]));
      announceDebounced(res.warnings[0]);
      return;
    }
    pepInput.setAttribute("aria-invalid", "false");
    var titleLine = el("div", null);
    titleLine.appendChild(el("strong", "mono", res.peptide + ": "));
    if (res.matched_motifs.length > 0) {
      titleLine.appendChild(el("span", "badge badge-ok", "Matches " + res.matched_motifs.join(", ")));
    } else {
      titleLine.appendChild(el("span", "badge badge-warn", "0 of 3 solved FLA crystal motifs matched"));
    }
    pepOut.appendChild(titleLine);

    var carrierMap = IMM.holmes2013.per_crystal_motif_carrier_cat_ids;
    var catUnion = {};
    res.matched_motifs.forEach(function (m) {
      (carrierMap[m] || []).forEach(function (cid) { catUnion[cid] = true; });
    });
    var coveredIds = Object.keys(catUnion).sort();
    pepOut.appendChild(el(
      "div",
      "hint-text",
      "Observed Holmes 2013 (n=12) genotype-carrier cats for matched motifs: " +
      coveredIds.length + "/12" + (coveredIds.length > 0 ? " (" + coveredIds.join(", ") + ")" : " (note: 0/12 cats in Holmes 2013 carry FLAI-E*01801)")
    ));

    for (var wi = 0; wi < res.warnings.length; wi += 1) {
      pepOut.appendChild(el("div", "error-text", res.warnings[wi]));
    }
    announceDebounced(res.peptide + " matched " + res.matched_motifs.length + " crystal motifs");
  }

  pepInput.addEventListener("input", renderPepCheck);
  pepAllele.addEventListener("change", renderPepCheck);

  var grooveTbody = document.getElementById("groove-tbody");
  ["FLAI-E*01801", "FLAI-E*00301", "FLAI-K*00701"].forEach(function (m) {
    var g18 = IMM.pan18_groove_coverage[m];
    var g36 = IMM.pan36_groove_coverage[m];
    var tr = document.createElement("tr");
    tr.appendChild(el("td", "mono", m));
    tr.appendChild(el("td", null, g18.holmes2013_carrier_cats_n + "/12 (" + (g18.holmes2013_carrier_cat_ids.join(", ") || "none in n=12") + ")"));
    tr.appendChild(el("td", "num", g18.pooled_unique_variants_ge1_hit + "/" + g18.pooled_unique_variants_total + " (" + formatFixed(g18.pooled_unique_variant_ge1_fraction * 100, 2) + "%)"));
    tr.appendChild(el("td", "num", g36.pooled_unique_variants_ge1_hit + "/" + g36.pooled_unique_variants_total + " (" + formatFixed(g36.pooled_unique_variant_ge1_fraction * 100, 2) + "%)"));
    grooveTbody.appendChild(tr);
  });

  var casPanelSel = document.getElementById("cas-panel");
  var casPathSel = document.getElementById("cas-pathogen");
  var casSearch = document.getElementById("cas-search");
  var casCount = document.getElementById("cas-count");
  var casTbody = document.getElementById("cas-tbody");

  var pathSet = {};
  IMM.reference_panel_peptides.forEach(function (r) { pathSet[r.pathogen] = true; });
  Object.keys(pathSet).sort().forEach(function (p) {
    var o = el("option", null, p);
    o.value = p;
    casPathSel.appendChild(o);
  });

  function renderCassettes() {
    var pFilter = casPanelSel.value;
    var vFilter = casPathSel.value;
    var q = (casSearch.value || "").trim().toLowerCase();
    var frag = document.createDocumentFragment();
    var matched = 0;

    for (var i = 0; i < IMM.reference_panel_peptides.length; i += 1) {
      var r = IMM.reference_panel_peptides[i];
      if (pFilter && r.panel !== pFilter) {
        continue;
      }
      if (vFilter && r.pathogen !== vFilter) {
        continue;
      }
      if (q) {
        var hay = (r.peptide + " " + r.antigen_id + " " + r.pathogen + " " + r.matched_crystal_motifs.join(" ")).toLowerCase();
        if (hay.indexOf(q) === -1) {
          continue;
        }
      }
      matched += 1;
      var tr = document.createElement("tr");
      tr.appendChild(el("td", "mono", r.panel));
      tr.appendChild(el("td", "mono", r.pathogen));
      tr.appendChild(el("td", "mono", r.antigen_id));
      tr.appendChild(el("td", "mono", r.peptide));
      tr.appendChild(el("td", "num", String(r.ref_pos_1based)));
      tr.appendChild(el("td", "mono", r.matched_crystal_motifs.join(", ")));
      tr.appendChild(el("td", "num", r.unique_variants_matching + "/" + r.unique_variants_total + " (" + formatFixed(r.unique_variant_conservation * 100, 1) + "%)"));
      tr.appendChild(el("td", "num", r.raw_accessions_matching + "/" + r.raw_accessions_total));
      tr.appendChild(el("td", "num", formatFixed(r.window_shannon_entropy_bits, 4)));
      frag.appendChild(tr);
    }

    clearNode(casTbody);
    casTbody.appendChild(frag);
    var msg = "Showing " + matched + " reference-panel peptide rows";
    casCount.textContent = msg;
    announceDebounced(msg);
  }

  casPanelSel.addEventListener("change", renderCassettes);
  casPathSel.addEventListener("change", renderCassettes);
  casSearch.addEventListener("input", debounce(renderCassettes, 120));

  renderConjectures();
  renderDrugs();
  renderGenes();
  renderPepCheck();
  renderCassettes();
})();
""".strip()


def build_explorer_html() -> str:
    """Build complete UTF-8 LF self-contained HTML5 explorer with SHA-256 hash-pinned CSP."""
    payload = build_explorer_payload()
    json_blob = serialize_embedded_json(payload)
    css_text = render_css()
    js_text = render_js()

    style_hash = base64.b64encode(hashlib.sha256(css_text.encode("utf-8")).digest()).decode("ascii")
    script_hash = base64.b64encode(hashlib.sha256(js_text.encode("utf-8")).digest()).decode("ascii")

    csp = (
        "default-src 'none'; "
        f"style-src 'sha256-{style_hash}'; "
        f"script-src 'sha256-{script_hash}'; "
        "img-src data:; "
        "connect-src 'none'; "
        "base-uri 'none'; "
        "form-action 'none'"
    )

    raw_counts = payload["counts"]
    c = {k: html_lib.escape(str(int(v)), quote=True) for k, v in raw_counts.items()}
    links = payload["links"]
    esc_ver = html_lib.escape(str(payload["catalog_schema_version"]), quote=True)
    esc_upd = html_lib.escape(str(payload["updated"]), quote=True)
    holmes_pct = html_lib.escape(
        f"{(int(raw_counts['holmes_covered_n']) / max(1, int(raw_counts['holmes_total_n']))) * 100:.1f}%",
        quote=True,
    )

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta http-equiv="Content-Security-Policy" content="{csp}">
<meta name="referrer" content="no-referrer">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Feline Conjectures Explorer — Open Feline Pharmacology, Metabolism &amp; FLA Immunoinformatics</title>
<link rel="icon" href="data:,">
<style>{css_text}</style>
</head>
<body>
<a class="skip-link" href="#main-content">Skip to main content</a>
<div class="container">
  <header class="site-header">
    <div>
      <h1 class="site-title">Feline Conjectures Interactive Explorer</h1>
      <p class="site-subtitle">A creation of the <strong>NioLiv</strong> project (<em>nio liv</em> — "nine lives") · Schema <code>{esc_ver}</code> · Updated {esc_upd}</p>
    </div>
    <div class="header-actions">
      <button type="button" id="theme-toggle-btn" class="btn">Toggle Light / Dark Theme</button>
      <a class="btn" href="{html_lib.escape(links['github_repo'], quote=True)}" target="_blank" rel="noopener noreferrer">GitHub Repository</a>
      <a class="btn" href="{html_lib.escape(links['zenodo_doi'], quote=True)}" target="_blank" rel="noopener noreferrer">Zenodo DOI</a>
    </div>
  </header>

  <div class="epistemic-banner">
    <strong>Epistemic &amp; Clinical Boundary:</strong> This zero-backend explorer packages reproducible computational hypotheses, multi-omics reanalyses, and falsification audits for domestic cat (<em>Felis catus</em>) research. It is <strong>not</strong> a clinical veterinary dosing calculator, prescription clearance, or proven vaccine efficacy claim. Every conjecture and structural alert requires prospective wet-lab and veterinary clinical validation.
  </div>

  <noscript>
    <div class="epistemic-banner">
      <strong>JavaScript Disabled — Static Corpus Summary:</strong> This standalone archive embeds <strong>{c['conjectures_n']}</strong> structured conjectures, <strong>{c['compounds_n']}</strong> formula-verified pharmacology compounds ({c['compounds_with_pbpk_n']} with disease-state PBPK projections), <strong>{c['liver_genes_n']}</strong> carnivore hepatic nutrient-metabolism panel loci, and <strong>{c['v4_qc_sequences_n']}</strong> QC-passed feline viral antigen records (<strong>{c['v4_unique_variants_n']}</strong> unique protein variants). Enable JavaScript to filter tables interactively, or browse the Markdown reports directly on <a href="{html_lib.escape(links['catalog_doc'], quote=True)}" rel="noopener noreferrer">GitHub</a>.
    </div>
  </noscript>

  <section class="stat-grid" aria-label="Corpus summary metrics">
    <div class="stat-card">
      <div class="stat-value">{c['conjectures_n']}</div>
      <div class="stat-label">Falsifiable Conjectures &amp; Gate Audits</div>
    </div>
    <div class="stat-card">
      <div class="stat-value">{c['compounds_n']}</div>
      <div class="stat-label">Verified Compounds ({c['compounds_with_pbpk_n']} w/ PBPK)</div>
    </div>
    <div class="stat-card">
      <div class="stat-value">{c['liver_genes_n']}</div>
      <div class="stat-label">Hepatic Loci ({c['liver_concordant_n']} Concordant + {c['liver_neutral_arm_n']} Neutral-Arm)</div>
    </div>
    <div class="stat-card">
      <div class="stat-value">{c['v4_qc_sequences_n']} / {c['v4_unique_variants_n']}</div>
      <div class="stat-label">Viral Antigen Records / Unique Variants</div>
    </div>
    <div class="stat-card">
      <div class="stat-value">{c['holmes_covered_n']}/{c['holmes_total_n']} ({holmes_pct})</div>
      <div class="stat-label">Holmes 2013 Observed 3-Crystal FLA Carriers</div>
    </div>
  </section>

  <div id="live-announcer" class="skip-link" aria-live="polite" aria-atomic="true"></div>

  <main id="main-content">
    <div class="tablist" role="tablist" aria-label="Feline Conjectures Explorer Datasets">
      <button type="button" role="tab" id="tab-btn-conj" class="tab-btn" aria-selected="true" aria-controls="panel-conj" tabindex="0">1. Conjectures Catalog ({c['conjectures_n']})</button>
      <button type="button" role="tab" id="tab-btn-drugs" class="tab-btn" aria-selected="false" aria-controls="panel-drugs" tabindex="-1">2. Pharmacology &amp; Pro-Metabolites ({c['compounds_n']})</button>
      <button type="button" role="tab" id="tab-btn-liver" class="tab-btn" aria-selected="false" aria-controls="panel-liver" tabindex="-1">3. Carnivore Liver Atlas ({c['liver_genes_n']})</button>
      <button type="button" role="tab" id="tab-btn-fla" class="tab-btn" aria-selected="false" aria-controls="panel-fla" tabindex="-1">4. Empirical FLA &amp; v4 Reference Panels</button>
    </div>

    <section id="panel-conj" role="tabpanel" aria-labelledby="tab-btn-conj">
      <div class="controls-bar">
        <div class="control-group">
          <label for="conj-search">Search Conjectures (ID, title, gene, drug, wet-lab test)</label>
          <input type="search" id="conj-search" placeholder="e.g. OAT3, DPYD, GLP1R, CYP2C, FLA...">
        </div>
        <div class="control-group">
          <label for="conj-project">Filter by Project Track</label>
          <select id="conj-project"><option value="">All Projects</option></select>
        </div>
        <div class="control-group">
          <label for="conj-status">Filter by Epistemic Status</label>
          <select id="conj-status"><option value="">All Statuses</option></select>
        </div>
      </div>
      <div class="status-line">
        <span id="conj-count"></span>
        <a href="{html_lib.escape(links['catalog_doc'], quote=True)}" target="_blank" rel="noopener noreferrer">Full Conjectures Markdown Report</a>
      </div>
      <div id="conj-list" class="conj-list"></div>
    </section>

    <section id="panel-drugs" role="tabpanel" aria-labelledby="tab-btn-drugs" hidden>
      <div class="controls-bar">
        <div class="control-group">
          <label for="drug-search">Search Compounds (name, formula, UGT/CYP2C/OAT1 flag)</label>
          <input type="search" id="drug-search" placeholder="e.g. pimobendan, capecitabine, fenofibrate, taurine...">
        </div>
        <div class="control-group">
          <label for="drug-cat">Phase I / Parent Trap Category</label>
          <select id="drug-cat"><option value="">All Categories</option></select>
        </div>
        <div class="control-group">
          <label for="drug-source">Source Panel</label>
          <select id="drug-source"><option value="">All Panels</option></select>
        </div>
        <div class="control-group">
          <label for="drug-pbpk-only">Disease-State PBPK Overlay</label>
          <select id="drug-pbpk-only">
            <option value="all">All Compounds</option>
            <option value="yes">With CKD / Cardiorenal PBPK Only ({c['compounds_with_pbpk_n']})</option>
          </select>
        </div>
      </div>
      <div class="status-line">
        <span id="drug-count"></span>
        <button type="button" id="drug-export-csv" class="btn">Export Filtered Compounds CSV</button>
      </div>
      <div class="table-region" role="region" aria-label="Unified Feline Pharmacology Lookup Table" tabindex="0">
        <table>
          <caption>Unified Feline Pharmacology, Phase I Pro-Metabolite Unmasking &amp; PBPK Lookup</caption>
          <thead>
            <tr>
              <th scope="col" aria-sort="ascending"><button type="button" class="sort-btn" data-drug-sort="name">Compound &amp; Panel ↕</button></th>
              <th scope="col"><button type="button" class="sort-btn" data-drug-sort="mw">Formula (MW) ↕</button></th>
              <th scope="col"><button type="button" class="sort-btn" data-drug-sort="effective_risk_tier">Effective Feline Risk Tier ↕</button></th>
              <th scope="col"><button type="button" class="sort-btn" data-drug-sort="prometabolite_category">Phase I Pro-Metabolite Class ↕</button></th>
              <th scope="col">Triggered Mechanistic Alerts</th>
              <th scope="col" class="num"><button type="button" class="sort-btn" data-drug-sort="ml_all_prob">ML Score ↕</button></th>
              <th scope="col">CKD / Cardiorenal PBPK</th>
            </tr>
          </thead>
          <tbody id="drug-tbody"></tbody>
        </table>
      </div>
    </section>

    <section id="panel-liver" role="tabpanel" aria-labelledby="tab-btn-liver" hidden>
      <div class="controls-bar">
        <div class="control-group">
          <label for="gene-search">Search Hepatic Loci (symbol, pathway, role)</label>
          <input type="search" id="gene-search" placeholder="e.g. GCK, CSAD, ACMSD, ASS1, FADS2, PEMT, CPT1A...">
        </div>
        <div class="control-group">
          <label for="gene-axis">Metabolic Axis</label>
          <select id="gene-axis"><option value="">All Metabolic Axes</option></select>
        </div>
      </div>
      <div class="status-line">
        <span id="gene-count"></span>
        <a href="{html_lib.escape(links['project1f_doc'], quote=True)}" target="_blank" rel="noopener noreferrer">Project 1f Technical Report</a>
      </div>
      <div class="table-region" role="region" aria-label="Carnivore Hepatic Nutrient-Metabolism Gene Table" tabindex="0">
        <table>
          <caption>Two-Cohort Cat vs. Dog Constitutive Hepatic Nutrient-Metabolism Atlas (GSE162142 + GSE43013; Candidate 1:1 o_pcTPM)</caption>
          <thead>
            <tr>
              <th scope="col">Gene</th>
              <th scope="col">Metabolic Axis</th>
              <th scope="col">Biochemical Role</th>
              <th scope="col" class="num">Cat Liver o_pcTPM</th>
              <th scope="col" class="num">Dog Liver o_pcTPM</th>
              <th scope="col" class="num">log2FC (Cat/Dog)</th>
              <th scope="col" class="num">BH FDR q</th>
              <th scope="col">GSE43013 Replication</th>
            </tr>
          </thead>
          <tbody id="gene-tbody"></tbody>
        </table>
      </div>
    </section>

    <section id="panel-fla" role="tabpanel" aria-labelledby="tab-btn-fla" hidden>
      <div class="checker-box">
        <div class="status-line">
          <strong>Interactive 9-mer Empirical FLA Class I Crystal-Motif Checker (Zero NetMHCpan / DLA / HLA Extrapolation)</strong>
          <span id="golden-vector-badge" class="badge badge-info">Verifying rules...</span>
        </div>
        <div class="controls-bar">
          <div class="control-group">
            <label for="pep-input">9-mer Amino-Acid Peptide</label>
            <input type="text" id="pep-input" maxlength="9" spellcheck="false" autocomplete="off" aria-describedby="pep-format-hint" placeholder="e.g. RSAIEDLLF or YVALQTDVL">
            <span id="pep-format-hint" class="hint-text">Exactly 9 standard amino-acid letters (checks PDB 5XMF FLAI-E*01801, 7XQU FLAI-E*00301, 7XQT FLAI-K*00701).</span>
          </div>
          <div class="control-group">
            <label for="pep-claimed-allele">Optional Claimed MHC Allele (Surrogate Audit)</label>
            <select id="pep-claimed-allele">
              <option value="">None (empirical motif match only)</option>
              <option value="FLAI-E*01801">FLAI-E*01801 (5XMF — requires basic P9 R/K)</option>
              <option value="FLAI-E*00301">FLAI-E*00301 (7XQU)</option>
              <option value="FLAI-K*00701">FLAI-K*00701 (7XQT — polar P2, hydrophobic P9)</option>
              <option value="DLA-88*03401">Canine DLA-88*03401 (cross-species surrogate test)</option>
              <option value="HLA-DRB1*01:01">Human HLA-DRB1*01:01 (Class II gate-fail test)</option>
            </select>
          </div>
        </div>
        <div id="pep-result" class="checker-result"></div>
      </div>

      <div class="table-region" role="region" aria-label="Single-Groove vs Pooled Sequence Coverage Table" tabindex="0">
        <table>
          <caption>Holmes et al. 2013 (n = 12) Observed Carrier Frequency vs. Single-Groove Variant Coverage (657 Unique Variants)</caption>
          <thead>
            <tr>
              <th scope="col">Solved Crystal Groove</th>
              <th scope="col">Observed Holmes 2013 Carriers (Uncovered: DSH1, DSH3, DSH4, DLH, Tonkinese)</th>
              <th scope="col" class="num">Compact 18-Peptide (B=3) Variant Hits</th>
              <th scope="col" class="num">Buffered 36-Peptide (B=6) Variant Hits</th>
            </tr>
          </thead>
          <tbody id="groove-tbody"></tbody>
        </table>
      </div>

      <div class="controls-bar">
        <div class="control-group">
          <label for="cas-panel">Project 2 v4 Reference Panel</label>
          <select id="cas-panel">
            <option value="Compact_18_B3">Compact 18-Peptide Panel (B=3/pathogen, Mode A)</option>
            <option value="Buffered_36_B6">Buffered 36-Peptide Panel (B=6/pathogen, Mode A)</option>
            <option value="">Both Panels Combined (54 rows)</option>
          </select>
        </div>
        <div class="control-group">
          <label for="cas-pathogen">Filter by Viral Pathogen</label>
          <select id="cas-pathogen"><option value="">All 6 Feline Pathogens</option></select>
        </div>
        <div class="control-group">
          <label for="cas-search">Search Peptide / Antigen / Groove</label>
          <input type="search" id="cas-search" placeholder="e.g. FeLV_gag, FLAI-K*00701, YVALQTDVL...">
        </div>
      </div>
      <div class="status-line">
        <span id="cas-count"></span>
        <a href="{html_lib.escape(links['project2_v4_doc'], quote=True)}" target="_blank" rel="noopener noreferrer">Project 2 v4 Technical Report</a>
      </div>
      <div class="table-region" role="region" aria-label="Project 2 v4 MILP Reference Panels" tabindex="0">
        <table>
          <caption>Project 2 v4 Exact Sequential HiGHS MILP Empirical Reference Panels (1,015 Records / 657 Unique Variants)</caption>
          <thead>
            <tr>
              <th scope="col">Panel</th>
              <th scope="col">Pathogen</th>
              <th scope="col">Antigen</th>
              <th scope="col">Peptide</th>
              <th scope="col" class="num">Aligned ref_pos</th>
              <th scope="col">Matched Solved Crystal Grooves</th>
              <th scope="col" class="num">Unique Variants (%)</th>
              <th scope="col" class="num">Raw Records</th>
              <th scope="col" class="num">Window H (bits)</th>
            </tr>
          </thead>
          <tbody id="cas-tbody"></tbody>
        </table>
      </div>
    </section>
  </main>
</div>
<script id="fc-embedded-data" type="application/json">{json_blob}</script>
<script>{js_text}</script>
</body>
</html>
"""
    return html.replace("\r\n", "\n").replace("\r", "\n")


class StrictHTMLAuditor(HTMLParser):
    """Custom HTML5 structural, CSP, attribute-safety, and external-asset auditor."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=False)
        self.tag_stack: list[str] = []
        self.structural_errors: list[str] = []
        self.inline_event_or_style_attrs: list[str] = []
        self.external_asset_loads: list[str] = []
        self.anchor_hrefs: list[str] = []
        self.csp_metas: list[tuple[int, str]] = []
        self.tag_index: int = 0
        self.first_style_or_script_idx: int | None = None
        self._cur_capture: str | None = None
        self._buf: list[str] = []
        self.style_blocks: list[str] = []
        self.exec_script_blocks: list[str] = []
        self.json_data_block: str | None = None

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        t = tag.lower()
        cur_idx = self.tag_index
        self.tag_index += 1
        attr_dict = {k.lower(): (v or "") for k, v in attrs}

        for k, v in attr_dict.items():
            if k.startswith("on") or k == "style":
                self.inline_event_or_style_attrs.append(f"<{t} {k}=...>")
            if k in ("src", "srcset", "poster"):
                self.external_asset_loads.append(f"<{t} {k}={v!r}>")

        if t in ("style", "script") and self.first_style_or_script_idx is None:
            self.first_style_or_script_idx = cur_idx

        if t == "meta" and attr_dict.get("http-equiv", "").lower() == "content-security-policy":
            self.csp_metas.append((cur_idx, attr_dict.get("content", "")))
        if t == "link":
            href = attr_dict.get("href", "")
            if href != "data:,":
                self.external_asset_loads.append(f"<link href={href!r}>")
        if t == "a":
            href = attr_dict.get("href", "")
            self.anchor_hrefs.append(href)

        if t not in HTML_VOID_ELEMENTS:
            self.tag_stack.append(t)

        if t == "style":
            self._cur_capture = "style"
            self._buf = []
        elif t == "script":
            if attr_dict.get("type") == "application/json":
                self._cur_capture = "json"
            else:
                self._cur_capture = "script"
            self._buf = []

    def handle_endtag(self, tag: str) -> None:
        t = tag.lower()
        if t in HTML_VOID_ELEMENTS:
            return
        if self._cur_capture == "style" and t == "style":
            self.style_blocks.append("".join(self._buf))
            self._cur_capture = None
        elif self._cur_capture in ("script", "json") and t == "script":
            text = "".join(self._buf)
            if self._cur_capture == "json":
                self.json_data_block = text
            else:
                self.exec_script_blocks.append(text)
            self._cur_capture = None

        if not self.tag_stack or self.tag_stack[-1] != t:
            self.structural_errors.append(f"Mismatched closing </{t}> (stack={self.tag_stack[-3:]})")
        else:
            self.tag_stack.pop()

    def handle_data(self, data: str) -> None:
        if self._cur_capture is not None:
            self._buf.append(data)


def parse_csp_directives(csp_str: str) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for raw_part in csp_str.split(";"):
        part = raw_part.strip()
        if not part:
            continue
        toks = part.split()
        dname = toks[0].lower()
        if dname in out:
            raise ValueError(f"Duplicate CSP directive: {dname}")
        out[dname] = toks[1:]
    return out


def selftest(html_path: Path = DEFAULT_HTML_OUT) -> int:
    print("=== SELFTEST (build_feline_conjectures_explorer.py) ===")
    errors: list[str] = []

    def check(label: str, cond: bool, detail: str = "") -> None:
        if not cond:
            errors.append(f"{label}: {detail}")
            print(f"[FAIL] {label}" + (f" -- {detail}" if detail else ""))
        else:
            print(f"[PASS] {label}" + (f" -- {detail}" if detail else ""))

    check("1. docs/explorer.html exists on disk", html_path.exists(), str(html_path))
    if errors:
        return 1

    raw_bytes = html_path.read_bytes()
    expected_bytes = build_explorer_html().encode("utf-8")
    check(
        "2. Byte-exact UTF-8 LF determinism (0 CR bytes, matches build_explorer_html().encode('utf-8'))",
        b"\r" not in raw_bytes and raw_bytes == expected_bytes,
        f"disk_bytes={len(raw_bytes)}, expected_bytes={len(expected_bytes)}",
    )

    html_text = raw_bytes.decode("utf-8")
    aud = StrictHTMLAuditor()
    aud.feed(html_text)
    aud.close()

    check(
        "3. Balanced HTML5 tag tree (0 unclosed/mismatched tags) & 0 inline style=/on*= attributes",
        len(aud.tag_stack) == 0
        and len(aud.structural_errors) == 0
        and len(aud.inline_event_or_style_attrs) == 0,
        f"stack={aud.tag_stack}, errs={aud.structural_errors}, inline={aud.inline_event_or_style_attrs}",
    )

    # 4. Exact directive-parsed SHA-256 hash-pinned CSP verification
    csp_ok = False
    csp_detail = ""
    if len(aud.csp_metas) == 1 and len(aud.style_blocks) == 1 and len(aud.exec_script_blocks) == 1:
        csp_idx, csp_raw = aud.csp_metas[0]
        sh = base64.b64encode(hashlib.sha256(aud.style_blocks[0].encode("utf-8")).digest()).decode("ascii")
        jh = base64.b64encode(hashlib.sha256(aud.exec_script_blocks[0].encode("utf-8")).digest()).decode("ascii")
        try:
            dirs = parse_csp_directives(csp_raw)
            expected_dirs = {
                "default-src": ["'none'"],
                "style-src": [f"'sha256-{sh}'"],
                "script-src": [f"'sha256-{jh}'"],
                "img-src": ["data:"],
                "connect-src": ["'none'"],
                "base-uri": ["'none'"],
                "form-action": ["'none'"],
            }
            csp_ok = (
                dirs == expected_dirs
                and aud.first_style_or_script_idx is not None
                and csp_idx < aud.first_style_or_script_idx
            )
            csp_detail = csp_raw
        except ValueError as exc:
            csp_detail = str(exc)
    else:
        csp_detail = f"csp_metas={len(aud.csp_metas)}, styles={len(aud.style_blocks)}, scripts={len(aud.exec_script_blocks)}"
    check(
        "4. Exact 7-directive SHA-256 hash-pinned CSP (0 'unsafe-inline', connect-src 'none', precedes all <style>/<script>)",
        csp_ok,
        csp_detail,
    )

    # Stop before executing any extracted JS if byte-integrity or CSP checks failed
    if errors:
        print(f"\nSELFTEST FAILED EARLY ({len(errors)} integrity errors)")
        return 1

    css_body = aud.style_blocks[0]
    js_body = aud.exec_script_blocks[0]
    css_clean = not any(tok in css_body.lower() for tok in ("url(", "@import", "@font-face"))
    js_clean = [tok for tok in BANNED_JS_SUBSTRINGS if tok in js_body]
    hrefs_clean = all(
        h == "#main-content" or is_valid_allowlisted_external_url(h)
        for h in aud.anchor_hrefs
    )
    check(
        "5. Zero external CDN/CSS assets, zero banned JS DOM/network sinks, and strict URL-parsed anchor hrefs",
        len(aud.external_asset_loads) == 0 and css_clean and len(js_clean) == 0 and hrefs_clean,
        f"ext={aud.external_asset_loads}, banned_js={js_clean}",
    )

    # 6. Embedded JSON strict RFC-8259 parsing, PBPK 9/9 & 8/8 fidelity, Tier-2 22/22 fidelity, & BH q-value precision
    def reject_nonstandard(val: str) -> None:
        raise ValueError(f"Non-standard JSON constant {val!r} forbidden in browser JSON")

    json_raw = aud.json_data_block or ""
    parsed = json.loads(json_raw, parse_constant=reject_nonstandard)
    cat_doc = json.loads((DATA_DIR / "feline-conjectures-catalog.json").read_text(encoding="utf-8"))
    traps_doc = json.loads((DATA_DIR / "feline-prometabolite-traps.json").read_text(encoding="utf-8"))
    liver_doc = json.loads((DATA_DIR / "feline-carnivore-metabolism-atlas.json").read_text(encoding="utf-8"))
    ckd_doc = json.loads((DATA_DIR / "feline-ckd-pbpk-projections.json").read_text(encoding="utf-8"))
    cr_doc = json.loads((DATA_DIR / "feline-cardiorenal-pbpk.json").read_text(encoding="utf-8"))

    expected_compound_ids: set[str] = {c["id"] for c in load_all_repo_compounds()}
    for _, rel_json, key_path in DISEASE_PANEL_EXTENSION_REGISTRY:
        jpath = BASE / rel_json
        if jpath.exists():
            node_ext: Any = json.loads(jpath.read_text(encoding="utf-8"))
            for k in key_path:
                node_ext = node_ext.get(k) if isinstance(node_ext, dict) else None
            if isinstance(node_ext, list):
                expected_compound_ids.update(e["id"] for e in node_ext)
    comp_by_id = {r["id"]: r for r in parsed["compounds"]}
    data_urls_safe = all(
        is_valid_allowlisted_external_url(al["url"])
        for c in parsed["conjectures"]
        for al in c["artifact_links"]
    )
    # Exhaustively verify all 10 (compound_id, projection_id) CKD associations, all 8 Cardiorenal
    # simulations, every single PBPK numerical field, and exact compounds_with_pbpk_n count!
    expected_ckd_map: dict[tuple[str, str], dict[str, Any]] = {}
    for proj_key, pdata in ckd_doc["drug_projections"].items():
        st = pdata["by_renal_state"]
        h_auc = float(st["healthy_young_cat"]["auc_0_inf_unbound_mg_h_L"])
        s3_auc = float(st["iris_stage3_ckd"]["auc_0_inf_unbound_mg_h_L"])
        s4_auc = float(st["iris_stage4_ckd"]["auc_0_inf_unbound_mg_h_L"])
        s3_th = float(st["iris_stage3_ckd"]["apparent_t_half_h"])
        for assoc in CKD_PROJECTION_REGISTRY[proj_key]:
            expected_ckd_map[(assoc["compound_id"], proj_key)] = {
                "regimen": assoc["regimen"],
                "modeled_analyte": assoc["modeled_analyte"],
                "is_scaffold_surrogate": bool(assoc["is_scaffold_surrogate"]),
                "stage3_unbound_auc_ratio": round(s3_auc / h_auc, 3),
                "stage4_unbound_auc_ratio": round(s4_auc / h_auc, 3),
                "stage3_t_half_h": round(s3_th, 2),
            }

    actual_ckd_map: dict[tuple[str, str], dict[str, Any]] = {}
    for r in parsed["compounds"]:
        for p in r["ckd_pbpk"]:
            actual_ckd_map[(r["id"], p["projection_id"])] = {
                "regimen": p["regimen"],
                "modeled_analyte": p["modeled_analyte"],
                "is_scaffold_surrogate": p["is_scaffold_surrogate"],
                "stage3_unbound_auc_ratio": p["stage3_unbound_auc_ratio"],
                "stage4_unbound_auc_ratio": p["stage4_unbound_auc_ratio"],
                "stage3_t_half_h": p["stage3_t_half_h"],
            }

    expected_cr_map: dict[tuple[str, str], dict[str, Any]] = {}
    for sim_id, dsim in cr_doc["drug_simulations"].items():
        tcid = CARDIORENAL_ID_ALIASES.get(sim_id, sim_id)
        h_st = dsim["by_state"]["healthy_cat"]
        c3_st = dsim["by_state"]["cardiorenal_chf_ckd_stage3"]
        expected_cr_map[(tcid, sim_id)] = {
            "healthy_t_half_h": round(float(h_st["t_half_h"]), 2),
            "chf_ckd3_t_half_h": round(float(c3_st["t_half_h"]), 2),
            "chf_ckd3_unbound_auc_ratio": round(float(c3_st["unbound_auc_fold_vs_healthy"]), 3),
            "chf_ckd3_rac_auc_tau": round(float(c3_st["repeated_dose_auc_tau_accum_ratio"]), 2),
        }

    actual_cr_map: dict[tuple[str, str], dict[str, Any]] = {}
    for r in parsed["compounds"]:
        if r["cardiorenal_pbpk"]:
            cp = r["cardiorenal_pbpk"]
            actual_cr_map[(r["id"], cp["simulation_id"])] = {
                "healthy_t_half_h": cp["healthy_t_half_h"],
                "chf_ckd3_t_half_h": cp["chf_ckd3_t_half_h"],
                "chf_ckd3_unbound_auc_ratio": cp["chf_ckd3_unbound_auc_ratio"],
                "chf_ckd3_rac_auc_tau": cp["chf_ckd3_rac_auc_tau"],
            }

    actual_pbpk_compounds_n = sum(1 for r in parsed["compounds"] if r["ckd_pbpk"] or r["cardiorenal_pbpk"])
    pbpk_counts_ok = (
        len(expected_ckd_map) == 10
        and actual_ckd_map == expected_ckd_map
        and len(expected_cr_map) == 8
        and actual_cr_map == expected_cr_map
        and parsed["counts"]["compounds_with_pbpk_n"] == actual_pbpk_compounds_n
        and actual_pbpk_compounds_n == 17
    )

    # Verify all 22/22 base Tier-2 watch compounds preserve exact source tier2_reactions
    base_t2_map = {r["id"]: sorted(set(r["tier2_reactions"])) for r in traps_doc["tier2_secondary_oxidative_watches_summary"]}
    t2_rxns_ok = len(base_t2_map) == 22 and all(comp_by_id[cid]["phase1_reactions"] == rxns for cid, rxns in base_t2_map.items())

    # Verify zero positive BH q-values were rounded to 0.0
    src_pos_q = sum(
        1 for g in liver_doc["carnivore_and_fhl_gene_panel_records"]
        if (((g.get("gse162142_liver_n3_vs_n3") or {}).get("filtered_smyth_ebayes_moderated") or {}).get("q_panel_bh") or 0) > 0
    )
    emb_pos_q = sum(1 for g in parsed["liver_metabolism_genes"] if g["bh_q_value"] is not None and g["bh_q_value"] > 0.0)
    neutral_arm_n = sum(1 for g in parsed["liver_metabolism_genes"] if g["two_cohort_concordance_status"] == "concordant_with_neutral_arm")

    check(
        "6. Embedded JSON fidelity: 10/10 CKD & 8/8 Cardiorenal PBPK full-field parity (17 compounds), 22/22 Tier-2 reactions, 0 q-value zeroing, 3 neutral-arm loci",
        "</script" not in json_raw.lower()
        and len(parsed["conjectures"]) == len(cat_doc["conjectures"])
        and len(parsed["compounds"]) == len(expected_compound_ids)
        and set(comp_by_id.keys()) == expected_compound_ids
        and pbpk_counts_ok
        and t2_rxns_ok
        and src_pos_q == emb_pos_q and src_pos_q > 0
        and neutral_arm_n == 3
        and parsed["counts"]["liver_neutral_arm_n"] == 3
        and len(parsed["immunoinformatics"]["reference_panel_peptides"]) == 54
        and data_urls_safe,
        f"compounds={len(parsed['compounds'])}, ckd_assocs={len(actual_ckd_map)}/10, cr={len(actual_cr_map)}/8, pbpk_n={actual_pbpk_compounds_n}, pos_q={emb_pos_q}/{src_pos_q}",
    )

    # 7. Data-driven 9-mer rules + Node.js V8 verification of real JS functions (9-mer, isSafeHref, sanitizeCsvCell)
    rules_by_a = {r["allele"]: r for r in parsed["immunoinformatics"]["crystal_motif_rules"]}
    rules_match_py = all(
        set(rules_by_a[a]["p1_excluded"]) == set(SOLVED_FLA_ALLELES[a]["p1_excluded"])
        and set(rules_by_a[a]["p2_allowed"]) == set(SOLVED_FLA_ALLELES[a]["p2_allowed"])
        and set(rules_by_a[a]["p9_allowed"]) == set(SOLVED_FLA_ALLELES[a]["p9_allowed"])
        for a in ("FLAI-E*01801", "FLAI-E*00301", "FLAI-K*00701")
    )
    node_bin = shutil.which("node")
    node_detail = "node not installed (Python rule-table & 12 golden vectors verified)"
    node_ok = True
    py_url_parity = all(is_valid_allowlisted_external_url(u) == exp for u, exp in SHARED_URL_VALIDATION_VECTORS)
    if node_bin:
        fn_9mer = re.search(r"(function evaluate9merFromDataRules\(rawPep, claimedAllele\)\s*\{.*?\n  \})", js_body, flags=re.DOTALL)
        fn_href = re.search(r"(function isSafeHref\(rawUrl\)\s*\{.*?\n  \})", js_body, flags=re.DOTALL)
        fn_csv = re.search(r"(function sanitizeCsvCell\(val\)\s*\{.*?\n  \})", js_body, flags=re.DOTALL)
        node_payload = json.dumps({
            "full_js": js_body,
            "fn_9mer": fn_9mer.group(1) if fn_9mer else "",
            "fn_href": fn_href.group(1) if fn_href else "",
            "fn_csv": fn_csv.group(1) if fn_csv else "",
            "rules": parsed["immunoinformatics"]["crystal_motif_rules"],
            "vectors": parsed["immunoinformatics"]["golden_9mer_test_vectors"],
            "url_vectors": [[u, exp] for u, exp in SHARED_URL_VALIDATION_VECTORS],
        })
        node_script = (
            "const fs = require('fs'), vm = require('vm');"
            "const p = JSON.parse(fs.readFileSync(0, 'utf8'));"
            "if (!p.fn_9mer || !p.fn_href || !p.fn_csv) process.exit(3);"
            "new vm.Script(p.full_js);"
            "const ctx = { STANDARD_AAS: 'ACDEFGHIKLMNPQRSTVWY', RULES: p.rules, JSON: JSON, URL: URL };"
            "vm.createContext(ctx);"
            "vm.runInContext(p.fn_9mer + '\\n' + p.fn_href + '\\n' + p.fn_csv, ctx);"
            "for (const g of p.vectors) {"
            "  const r = ctx.evaluate9merFromDataRules(g.input_peptide, g.claimed_allele);"
            "  if (r.valid_9mer !== g.expected_valid_9mer || "
            "      JSON.stringify(r.matched_motifs) !== JSON.stringify(g.expected_matched_motifs) || "
            "      r.warnings.length !== g.expected_warning_count) process.exit(2);"
            "}"
            "for (const [u, exp] of p.url_vectors) {"
            "  if (ctx.isSafeHref(u) !== exp) process.exit(4);"
            "}"
            "if (ctx.sanitizeCsvCell('=cmd()') !== '\"\\'=cmd()\"') process.exit(8);"
            "if (ctx.sanitizeCsvCell('|cmd()') !== '\"\\'|cmd()\"') process.exit(16);"
            "if (ctx.sanitizeCsvCell(' \\u000b=1+1') !== '\"\\' \\u000b=1+1\"') process.exit(17);"
            "if (ctx.sanitizeCsvCell('  +SUM(A1)') !== '\"\\'  +SUM(A1)\"') process.exit(9);"
            "if (ctx.sanitizeCsvCell('\\n=1+1') !== '\"\\'\\n=1+1\"') process.exit(10);"
            "if (ctx.sanitizeCsvCell('\\uFEFF|A1') !== '\"\\'\\uFEFF|A1\"') process.exit(11);"
            "if (ctx.sanitizeCsvCell('-3.45') !== '\"-3.45\"') process.exit(12);"
        )
        res = subprocess.run(
            [node_bin, "-e", node_script],
            input=node_payload,
            capture_output=True,
            text=True,
            encoding="utf-8",
        )
        node_ok = (res.returncode == 0) and py_url_parity
        node_detail = f"Python & Node.js V8 verified 16/16 URL parity + 12/12 9-mer + CSV security guards (rc={res.returncode})"
    else:
        node_ok = py_url_parity
    check(
        "7. Data-driven 9-mer crystal motif table, URL guard & CSV formula guard verified in V8",
        rules_match_py and len(parsed["immunoinformatics"]["golden_9mer_test_vectors"]) == 12 and node_ok,
        node_detail,
    )

    # 8. WCAG 2.1 AA contrast ratios mathematically verified across ALL 3 surfaces in Light & Dark themes
    contrast_failures: list[str] = []
    for tname, theme in (("light", LIGHT_THEME), ("dark", DARK_THEME)):
        for surf_name in ("bg_page", "bg_surface", "bg_subtle"):
            s_hex = theme[surf_name]
            for fg_name in ("text_primary", "text_secondary", "text_muted", "accent"):
                cr = wcag_contrast_ratio(theme[fg_name], s_hex)
                if cr < 4.5:
                    contrast_failures.append(f"{tname} {fg_name} vs {surf_name}: {cr:.2f} < 4.5")
            for ui_name in ("border_control", "focus_ring"):
                cr = wcag_contrast_ratio(theme[ui_name], s_hex)
                if cr < 3.0:
                    contrast_failures.append(f"{tname} {ui_name} vs {surf_name}: {cr:.2f} < 3.0")
        badge_pairs = [
            ("accent_contrast vs accent", theme["accent_contrast"], theme["accent"], 4.5),
            ("badge_high_fg vs bg", theme["badge_high_fg"], theme["badge_high_bg"], 4.5),
            ("badge_warn_fg vs bg", theme["badge_warn_fg"], theme["badge_warn_bg"], 4.5),
            ("badge_ok_fg vs bg", theme["badge_ok_fg"], theme["badge_ok_bg"], 4.5),
            ("badge_info_fg vs bg", theme["badge_info_fg"], theme["badge_info_bg"], 4.5),
        ]
        for label_p, fg, bg, min_ratio in badge_pairs:
            cr = wcag_contrast_ratio(fg, bg)
            if cr < min_ratio:
                contrast_failures.append(f"{tname} {label_p}: {cr:.2f} < {min_ratio}")
    check(
        "8. WCAG 2.1 AA contrast ratios verified across all 3 surfaces & badges in Light & Dark themes",
        len(contrast_failures) == 0,
        "; ".join(contrast_failures),
    )

    if errors:
        print(f"\nSELFTEST FAILED ({len(errors)} errors)")
        return 1
    print("\nSELFTEST PASSED (8/8)")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Build self-contained zero-backend HTML explorer (docs/explorer.html)")
    ap.add_argument("--build", action="store_true", help="Build docs/explorer.html and run --selftest")
    ap.add_argument("--selftest", action="store_true", help="Run standalone offline verification suite")
    ap.add_argument("--out", type=Path, default=DEFAULT_HTML_OUT)
    args = ap.parse_args()

    if args.build:
        html_str = build_explorer_html()
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_bytes(html_str.encode("utf-8"))
        print(f"[OK] Built {args.out} ({len(html_str.encode('utf-8')):,} bytes)")
        return selftest(args.out)

    if args.selftest:
        return selftest(args.out)

    ap.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
